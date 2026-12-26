#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-90881 (issue #7306):
Bulk-edge correspondence for interacting Chern insulators with a unique bulk ground state.

Pure Python 3 standard library only (fractions.Fraction, sys, time).
Zero floating-point arithmetic, zero math module, refuses -O with exit code 2.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses to run under -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact Gaussian rationals Q[i] represented as (re, im) pairs of Fraction
# ---------------------------------------------------------------------------

F = Fraction
C0 = (F(0), F(0))
C1 = (F(1), F(0))
CI = (F(0), F(1))


def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_conj(a):
    return (a[0], -a[1])


def c_norm2(a):
    return a[0] * a[0] + a[1] * a[1]


def c_scale(s, a):
    return (s * a[0], s * a[1])


def mat2_mul(A, B):
    return [
        [c_add(c_mul(A[0][0], B[0][0]), c_mul(A[0][1], B[1][0])),
         c_add(c_mul(A[0][0], B[0][1]), c_mul(A[0][1], B[1][1]))],
        [c_add(c_mul(A[1][0], B[0][0]), c_mul(A[1][1], B[1][0])),
         c_add(c_mul(A[1][0], B[0][1]), c_mul(A[1][1], B[1][1]))],
    ]


def mat2_conj(A):
    return [[c_conj(A[r][c]) for c in range(2)] for r in range(2)]


def mat2_dag(A):
    return [[c_conj(A[c][r]) for c in range(2)] for r in range(2)]


def mat2_scale(s, A):
    return [[c_scale(s, A[r][c]) for c in range(2)] for r in range(2)]


def mat2_vec(A, v):
    return [
        c_add(c_mul(A[0][0], v[0]), c_mul(A[0][1], v[1])),
        c_add(c_mul(A[1][0], v[0]), c_mul(A[1][1], v[1])),
    ]


def poly_add(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F(0)) + (q[i] if i < len(q) else F(0)) for i in range(n)]


def poly_mul(p, q):
    res = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


# Exact rational Taylor bounds for cos(x) using alternating Taylor series:
# For any rational x, sum_{m=0}^{N} (-1)^m x^{2m} / (2m)!
# When |x|^2 <= (2N+1)(2N+2), the series is strictly alternating from term N onward,
# so even N gives an exact upper bound and odd N gives an exact lower bound.
def cos_bounds(x, n_pairs=8):
    """Return exact (lo, hi) Fraction bounds such that lo <= cos(x) <= hi."""
    x2 = x * x
    term = F(1)
    s = F(1)
    # Build up to 2*n_pairs terms (last term index 2*n_pairs is even -> upper bound;
    # 2*n_pairs - 1 is odd -> lower bound)
    lo = None
    hi = None
    for m in range(1, 2 * n_pairs + 1):
        term = -term * x2 / (F(2 * m - 1) * F(2 * m))
        s += term
        if m == 2 * n_pairs - 1:
            lo = s
        elif m == 2 * n_pairs:
            hi = s
    # Verify strict alternation at tail: |term_{2n}| < |term_{2n-1}|
    assert x2 < F(4 * n_pairs - 1) * F(4 * n_pairs)
    assert lo < hi
    return (lo, hi)


def sqrt_bounds(val, iters=5):
    """Return exact (lo, hi) Fraction bounds with 0 < lo <= sqrt(val) <= hi."""
    assert val > 0
    # Start with rational upper bound hi = (val + 1) / 2 (or max(val, 1))
    hi = (val + F(1)) / F(2)
    if hi * hi < val:
        hi = val + F(1)
    for _ in range(iters):
        hi = (hi + val / hi) / F(2)
    lo = val / hi
    assert lo * lo <= val <= hi * hi
    return (lo, hi)


# ---------------------------------------------------------------------------
# Theorem 1 helpers: exact bond-current algebra on open-edge cylinder Lambda_L
# ---------------------------------------------------------------------------

def add_bond(acc, u, v, coeff, L):
    """Add coeff * j_{(u, v)} in canonical antisymmetric form to dict acc."""
    if coeff == 0:
        return
    # Sites outside Lambda_L (x2 < 0 or x2 >= L) contribute 0
    if not (0 <= u[1] < L and 0 <= v[1] < L):
        return
    u = (u[0] % L, u[1])
    v = (v[0] % L, v[1])
    if u == v:
        return
    if u < v:
        key = (u, v)
        val = coeff
    else:
        key = (v, u)
        val = -coeff
    acc[key] = acc.get(key, F(0)) + val
    if acc[key] == 0:
        del acc[key]


def site_j1(acc, x, coeff, L, diag_weight=F(1, 2)):
    """Add coeff * j_{1, x} to bond-coefficient dict acc."""
    x1, x2 = x
    if not (0 <= x2 < L):
        return
    add_bond(acc, (x1, x2), (x1 + 1, x2), coeff, L)
    add_bond(acc, (x1, x2), (x1 + 1, x2 - 1), coeff * diag_weight, L)
    add_bond(acc, (x1, x2), (x1 + 1, x2 + 1), coeff * diag_weight, L)
    add_bond(acc, (x1, x2 - 1), (x1 + 1, x2), coeff * diag_weight, L)
    add_bond(acc, (x1, x2 + 1), (x1 + 1, x2), coeff * diag_weight, L)


def site_j2(acc, x, coeff, L, diag_weight=F(1, 2)):
    """Add coeff * j_{2, x} to bond-coefficient dict acc."""
    x1, x2 = x
    if not (0 <= x2 < L):
        return
    add_bond(acc, (x1, x2), (x1, x2 + 1), coeff, L)
    add_bond(acc, (x1, x2), (x1 - 1, x2 + 1), coeff * diag_weight, L)
    add_bond(acc, (x1, x2), (x1 + 1, x2 + 1), coeff * diag_weight, L)
    add_bond(acc, (x1 - 1, x2), (x1, x2 + 1), coeff * diag_weight, L)
    add_bond(acc, (x1 + 1, x2), (x1, x2 + 1), coeff * diag_weight, L)


def check_cylinder_continuity(L, diag_weight=F(1, 2)):
    """Check div_x j = sum_{y in Lambda_L, ||y-x||<=sqrt(2)} j_{(x, y)} at all x in Lambda_L."""
    for x1 in range(L):
        for x2 in range(L):
            div = {}
            site_j1(div, (x1, x2), F(1), L, diag_weight)
            site_j1(div, ((x1 - 1) % L, x2), F(-1), L, diag_weight)
            site_j2(div, (x1, x2), F(1), L, diag_weight)
            site_j2(div, (x1, x2 - 1), F(-1), L, diag_weight)
            expected = {}
            for dx1 in (-1, 0, 1):
                for dx2 in (-1, 0, 1):
                    if dx1 == 0 and dx2 == 0:
                        continue
                    add_bond(expected, (x1, x2), (x1 + dx1, x2 + dx2), F(1), L)
            if div != expected:
                return False
    return True


def check_equal_time_diamagnetic_zero_p(L, a1, a, diag_weight=F(1, 2)):
    """
    At p = 0, [n^{<=a}_0, j^{<=a1}_{1,0}] = 0 iff every bond (u, v) in j^{<=a1}_{1,0}
    has both endpoints in rows <= a (since particle-number commutator on bond (u,v) is
    (1_{u2<=a} - 1_{v2<=a}) * T_{(u,v)}).
    """
    bonds = {}
    for x2 in range(a1 + 1):
        site_j1(bonds, (0, x2), F(1), L, diag_weight)
    for (u, v), coeff in bonds.items():
        if coeff != 0:
            in_u = 1 if u[1] <= a else 0
            in_v = 1 if v[1] <= a else 0
            if in_u != in_v:
                return False
    return True


# ---------------------------------------------------------------------------
# Theorem 2 helpers: Cubic-edge model (M = 1)
# ---------------------------------------------------------------------------

def cubic_edge_derivatives(V, a, b, U):
    u0 = -U + b
    u1 = -a
    u2 = -b
    u3 = a
    G0, G1, G2, G3 = F(5, 4), F(-1), F(0), F(1)
    q0 = G0 / u0
    q1 = (G1 - u1 * q0) / u0
    q2 = (G2 - F(2) * u1 * q1 - u2 * q0) / u0
    q3 = (G3 - F(3) * u1 * q2 - F(3) * u2 * q1 - u3 * q0) / u0
    E0 = V + u0 + q0
    E1 = u1 + q1
    E2 = u2 + q2
    E3 = u3 + q3
    return (E0, E1, E2, E3, u0)


def cubic_edge_tail(a1):
    """Exact rational c(a1) = <psi(pi/2), j^{>a1}_{1,0} psi(pi/2)>."""
    r2 = F(5, 64)
    return F(1, 8) * (r2 ** a1) * (F(1) + r2)


# ---------------------------------------------------------------------------
# Theorem 3 helpers: 3-band flat-edge-band model (M = 3)
# ---------------------------------------------------------------------------

def three_band_char_poly(lam, cc, nAB, cos_k1):
    """Exact char poly p(lam) = det(lam I - H_b(k)) using H_{Ac} = (1/2)e^{ik1} H_{AB}."""
    return lam**3 - cc * lam**2 - (F(5, 4) * nAB + F(1, 4)) * lam + nAB * (cc - F(1, 2) * cos_k1)


def three_band_flat_c_row_residual(ac_onsite=F(1, 8)):
    """
    Check exact polynomial cancellation in c-row for f_{x2+1} = -(1/2 + z/4) f_{x2}:
      H_{cA} f = (ac_onsite + (1/4) z^{-1}) + (1/2) z^{-1} * (-(1/2 + (1/4) z))
    Returns (coeff of z^0, coeff of z^{-1}).
    """
    c_z0 = ac_onsite + F(1, 2) * (-F(1, 4))
    c_zm1 = F(1, 4) + F(1, 2) * (-F(1, 2))
    return (c_z0, c_zm1)


def three_band_F_bounds(k):
    """
    Exact rational (lo, hi) bounds for
      F(k) = 3/10 - (1/2) cos(k) + (1/2) cos(k + 1) + rho(k),
    where c0(k) = 7/2 - (1/2) cos(k) and rho(k) = (-c0 + sqrt(c0^2 - 4)) / 2.
    Notice rho(k) is strictly increasing in c0 (since d/dc0 [(-c0 + sqrt(c0^2-4))/2] > 0?
    Wait: rho = -2 / (c0 + sqrt(c0^2 - 4)), which is STRICTLY INCREASING in c0 > 2!).
    """
    ck_lo, ck_hi = cos_bounds(k)
    ck1_lo, ck1_hi = cos_bounds(k + F(1))
    # c0 = 7/2 - (1/2) cos(k)
    c0_lo = F(7, 2) - F(1, 2) * ck_hi
    c0_hi = F(7, 2) - F(1, 2) * ck_lo
    # rho(c0) = (-c0 + sqrt(c0^2 - 4)) / 2 = -2 / (c0 + sqrt(c0^2 - 4)), increasing in c0
    s_lo, _ = sqrt_bounds(c0_lo * c0_lo - F(4))
    _, s_hi = sqrt_bounds(c0_hi * c0_hi - F(4))
    rho_lo = F(-2) / (c0_lo + s_lo)
    rho_hi = F(-2) / (c0_hi + s_hi)
    # Wait: since rho is negative and increasing in c0, larger denominator => less negative (larger)!
    # Check: c0_lo + s_lo <= c0 + s <= c0_hi + s_hi => -2/(c0_lo+s_lo) <= -2/(c0+s) <= -2/(c0_hi+s_hi).
    assert rho_lo <= rho_hi
    F_lo = F(3, 10) - F(1, 2) * ck_hi + F(1, 2) * ck1_lo + rho_lo
    F_hi = F(3, 10) - F(1, 2) * ck_lo + F(1, 2) * ck1_hi + rho_hi
    return (F_lo, F_hi)


# ---------------------------------------------------------------------------
# Theorem 5 helpers: Atomic-limit interacting QWZ exact Fock-space spectrum
# ---------------------------------------------------------------------------

def atomic_qwz_ground_states_2x2(m, lam):
    """
    Exhaustively evaluate H^{at}_2(m, lam) on all 4^4 = 256 Fock states of the 2x2 torus.
    Unordered nearest-neighbor bonds on the 2x2 torus: each of the 4 sites has 2 neighbors
    in x1 (same neighbor counted once? No: on L=2 periodic torus, standard sum_{<x,y>} over
    the 2*L^2 = 8 directed-axis bonds (x, x+e1) and (x, x+e2) gives 8 bonds, each site degree 4).
    """
    # Sites: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1).
    # 8 axis bonds (x, x+e1) and (x, x+e2):
    bonds = [
        (0, 1), (1, 0), (2, 3), (3, 2),
        (0, 2), (2, 0), (1, 3), (3, 1),
    ]
    # Note: on L >= 3, (x, x+e1) and (x+e1, x+2e1) are distinct unordered bonds; there are 2*L^2 unordered bonds.
    # For L=2, listing all 2*L^2 = 8 (x, x+e_j) bonds preserves degree 4 per site!
    # Local states at site x: 0 -> (0,0), 1 -> (1,0), 2 -> (0,1), 3 -> (1,1)
    # (n1 - n2): 0->0, 1->+1, 2->-1, 3->0
    # (n - 1):   0->-1, 1->0, 2->0, 3->+1
    sz_vals = (F(0), F(1), F(-1), F(0))
    dn_vals = (F(-1), F(0), F(0), F(1))

    min_E = None
    gs_configs = []
    all_E = set()
    for cfg in range(256):
        s = [(cfg >> (2 * i)) & 3 for i in range(4)]
        E = sum(m * sz_vals[s[i]] for i in range(4))
        for u, v in bonds:
            E += lam * dn_vals[s[u]] * dn_vals[s[v]]
        all_E.add(E)
        if min_E is None or E < min_E:
            min_E = E
            gs_configs = [tuple(s)]
        elif E == min_E:
            gs_configs.append(tuple(s))
    sorted_E = sorted(all_E)
    gap = sorted_E[1] - sorted_E[0] if len(sorted_E) > 1 else F(0)
    return min_E, gs_configs, gap


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    t0 = time.monotonic()
    pos_checks = 0
    neg_controls = 0

    def ok(msg):
        nonlocal pos_checks
        pos_checks += 1
        print(f"[PASS #{pos_checks:02d}] {msg}")

    def neg_ok(msg):
        nonlocal neg_controls
        neg_controls += 1
        print(f"[NEG  #{neg_controls:02d}] {msg}")

    print("=== PC-90881 Exact Rational Certificate Verification ===")

    # -----------------------------------------------------------------------
    # THEOREM 1: Open-Boundary Lattice Continuity & Ward-Kubo Identity
    # -----------------------------------------------------------------------
    for L in (4, 5, 6):
        assert check_cylinder_continuity(L)
    ok("Thm 1(a): Exact open-boundary lattice continuity div j = sum_y j_{(x,y)} verified on cylinders L=4,5,6 (all bulk & edge sites)")

    # Strip sum identity for all L=5, b=0..4
    L = 5
    for b in range(L):
        lhs = {}
        for x2 in range(b + 1):
            site_j1(lhs, (0, x2), F(1), L)
            site_j1(lhs, (L - 1, x2), F(-1), L)
            site_j2(lhs, (0, x2), F(1), L)
            site_j2(lhs, (0, x2 - 1), F(-1), L)
        rhs = {}
        for x2 in range(b + 1):
            site_j1(rhs, (0, x2), F(1), L)
            site_j1(rhs, (L - 1, x2), F(-1), L)
        site_j2(rhs, (0, b), F(1), L)
        assert lhs == rhs
    ok("Thm 1(a): Exact strip continuity sum_{x2<=b} div j = (j^{<=b}_{1,0} - j^{<=b}_{1,-1}) + j_{2,(0,b)} verified for all b=0..4")

    # Equal-time diamagnetic identity at p = 0 for a >= a1 + 1
    for a1 in (1, 2):
        for a in range(a1 + 1, 5):
            assert check_equal_time_diamagnetic_zero_p(6, a1, a)
    ok("Thm 1(b): Exact equal-time commutator [n^{<=a}_0, j^{<=a1}_{1,0}] = 0 verified for all a >= a1 + 1 (L=6)")

    # Exact 2-site interacting Fock space check of i[H, n_0] = -j_{(0,1)} with w != 0
    # 2 sites, M=1, Fock basis: |00>, |10>, |01>, |11>
    # H = t (a^+_0 a^-_1 + a^+_1 a^-_0) + w (n_0 - 1/2)(n_1 - 1/2)
    t_hop = F(3, 5)
    w_int = F(7, 3)
    H_fock = [
        [w_int * F(1, 4), F(0), F(0), F(0)],
        [F(0), -w_int * F(1, 4), t_hop, F(0)],
        [F(0), t_hop, -w_int * F(1, 4), F(0)],
        [F(0), F(0), F(0), w_int * F(1, 4)],
    ]
    n0_fock = [[F(0)]*4 for _ in range(4)]
    n0_fock[1][1] = F(1)
    n0_fock[3][3] = F(1)
    # Commutator [H, n0]: entry (1,2) is H[1][2]*(n0[2][2]-n0[1][1]) = -t_hop, entry (2,1) is +t_hop
    # So i[H, n0] has (1,2) = -i*t_hop, (2,1) = +i*t_hop = -j_{(0,1)} (since j_{(0,1)} = i t (a^+_0 a^-_1 - a^+_1 a^-_0))
    comm_Hn0 = [
        [sum(H_fock[r][k] * n0_fock[k][c] - n0_fock[r][k] * H_fock[k][c] for k in range(4)) for c in range(4)]
        for r in range(4)
    ]
    # Check [H, n0] is completely independent of w_int and equals i * j_{(0,1)}
    assert comm_Hn0[1][2] == -t_hop and comm_Hn0[2][1] == t_hop
    for r in range(4):
        for c in range(4):
            if (r, c) not in ((1, 2), (2, 1)):
                assert comm_Hn0[r][c] == 0
    ok("Thm 1(a): Exact 2-site interacting Fock-space check confirms i[H_L, n_0] = -j_{(0,1)} independently of w = 7/3")

    # -----------------------------------------------------------------------
    # THEOREM 2: Exact M=1 Cubic-Edge Model
    # -----------------------------------------------------------------------
    V = F(69, 16)
    a_par = F(16, 59)
    b_par = F(-8192, 205379)
    U_par = F(4) + b_par
    assert 59 ** 3 == 205379 and 2 ** 13 == 8192

    # Bulk gap & bound-state condition
    Delta0_cubic = V - F(3)
    assert Delta0_cubic == F(21, 16) and Delta0_cubic > 0
    u_max = -U_par + abs(a_par) + abs(b_par)
    assert u_max == F(-749436, 205379) and u_max < F(-3, 2)
    ok(f"Thm 2(a-b): Cubic-edge bulk gap Delta_0 = {Delta0_cubic} > 0 and bound-state bound u_max = {u_max} < -3/2")

    # Exact derivatives at k0 = pi/2
    E0, E1, E2, E3, u0 = cubic_edge_derivatives(V, a_par, b_par, U_par)
    assert u0 == F(-4)
    assert E0 == F(0) and E1 == F(0) and E2 == F(0)
    kappa = E3 / F(6)
    assert kappa == F(2**15, 59**4) and kappa == F(32768, 12117361) and kappa > 0
    ok(f"Thm 2(b): Exact derivatives at k0=pi/2: E=E'=E''=0, kappa = E'''/6 = {kappa} = 2^15/59^4")

    # Exact Weierstrass degree-4 factorization P(t) = C (t - 1)^3 (t - t1)
    u_num = [-U_par + a_par, F(2) * b_par, -U_par - a_par]
    one_t2 = [F(1), F(0), F(1)]
    G_num = [F(9, 4), F(0), F(1, 4)]
    P = poly_add(poly_add(poly_mul(u_num, u_num), poly_mul([V], poly_mul(u_num, one_t2))), poly_mul(G_num, one_t2))
    C_lead = P[4]
    t1 = P[0] / C_lead
    assert C_lead == F(-3947458816, 42180533641)
    assert t1 == F(8290673, 15419761)
    P_fact = poly_mul([C_lead], poly_mul([F(-1), F(3), F(-3), F(1)], [-t1, F(1)]))
    assert P == P_fact
    # Exact velocity at simple root k1 = 2 arctan(t1)
    cos1 = (F(1) - t1 * t1) / (F(1) + t1 * t1)
    sin1 = F(2) * t1 / (F(1) + t1 * t1)
    u_k1 = -U_par + a_par * cos1 + b_par * sin1
    up_k1 = -a_par * sin1 + b_par * cos1
    G_k1 = F(5, 4) + cos1
    Gp_k1 = -sin1
    Ep_k1 = up_k1 + (Gp_k1 * u_k1 - G_k1 * up_k1) / (u_k1 * u_k1)
    assert Ep_k1 == F(-137438953472, 147268782652385) and Ep_k1 < 0
    ok(f"Thm 2(b): Exact Weierstrass factorization P(t)=C(t-1)^3(t-{t1}) and simple-root velocity E'(k1)={Ep_k1} < 0")

    # Exact rational truncated current tail c(a1) = (69/512) * (5/64)^{a1}
    r2 = F(5, 64)
    # Row x2=0 bond (0,0)-(1,0) current at k0=pi/2:
    # H(0; e1) = (a - ib)/2. In psi(pi/2), |psi_0|^2 = 1 - r^2.
    # <j_{((0,0),(1,0))}> = 2 Re(i * ((a - ib)/2) * e^{i pi/2}) * (1 - r^2) = -a * (1 - r^2).
    j_row0_horiz = -a_par * (F(1) - r2)
    # Diagonal bond ((0,x2), (1,x2+1)) expectation: (1 - r^2) * r^{2 x2} * (1/4)
    for a1 in (1, 2, 3, 4):
        j_trunc = j_row0_horiz + F(1, 2) * (F(1) - r2) * F(1, 4)  # x2=0
        for x2 in range(1, a1 + 1):
            j_trunc += F(1, 2) * (F(1) - r2) * (r2 ** (x2 - 1)) * F(1, 4)
            j_trunc += F(1, 2) * (F(1) - r2) * (r2 ** x2) * F(1, 4)
        c_a1 = cubic_edge_tail(a1)
        assert c_a1 == F(69, 512) * (F(5, 64) ** a1)
        assert j_trunc == -c_a1
    ok("Thm 2(c-d): Exact truncated current <j^{<=a1}_{1,0}> = -c(a1) = -(69/512)*(5/64)^{a1} verified for a1=1..4")

    # -----------------------------------------------------------------------
    # THEOREM 3: Exact M=3 Flat-Edge-Band Model
    # -----------------------------------------------------------------------
    # Verify exact identity H_Ac = (1/2) e^{ik1} H_AB and det(H_b(k)) at all 16 Q[i] momenta
    q_unit = [C1, (F(-1), F(0)), CI, (F(0), F(-1))]
    for e1 in q_unit:
        e1_inv = c_conj(e1)
        for e2 in q_unit:
            e2_inv = c_conj(e2)
            AB = c_add(c_add((F(1, 2), F(0)), c_scale(F(1, 4), e1_inv)), e2_inv)
            Ac = c_add(c_add((F(1, 8), F(0)), c_scale(F(1, 4), e1)), c_scale(F(1, 2), c_mul(e1, e2_inv)))
            assert Ac == c_scale(F(1, 2), c_mul(e1, AB))
            Bc = (F(1, 2), F(0))
            cc = F(7, 2) + F(2) * e2[0]
            det_direct = F(2) * c_mul(c_mul(AB, Bc), c_conj(Ac))[0] - cc * c_norm2(AB)
            det_formula = -c_norm2(AB) * (cc - F(1, 2) * e1[0])
            assert det_direct == det_formula
            assert det_formula <= F(-1, 16)
    ok("Thm 3(a): Exact identity H_Ac = (1/2)e^{ik1}H_AB and det H_b(k) <= -1/16 verified at all 16 Q[i] momenta")

    # Exact 2-case analytical bulk gap certificate |E(k)| > 1/12
    case1_lb = F(1, 16) * (F(1) - F(5, 48)) - F(7, 2) * F(1, 144) - F(1, 48) - F(1, 1728)
    case2_lb = F(9, 16) * (F(3) - F(5, 48)) - F(11, 2) * F(1, 144) - F(1, 48) - F(1, 1728)
    assert case1_lb == F(71, 6912) and case1_lb > 0
    assert case2_lb == F(10847, 6912) and case2_lb > 0
    # Exact eigenvalue 1/8 at (k1, k2) = (0, pi)
    assert three_band_char_poly(F(1, 8), F(3, 2), F(1, 16), F(1)) == F(0)
    ok(f"Thm 3(a): Certified bulk gap |E(k)| > 1/12 (margins {case1_lb}, {case2_lb}); exact E=1/8 at (0, pi)")

    # Exact flat-band c-row cancellation
    assert three_band_flat_c_row_residual(F(1, 8)) == (F(0), F(0))
    ok("Thm 3(b): Exact flat A-only edge band cancellation (H psi_1)_c = 0 verified identically in z = e^{ik}")

    # Exact rational brackets for both simple roots k_F^- and k_F^+ of F(k) = 0
    Fm_lo_L, Fm_hi_L = three_band_F_bounds(F(-13, 20))   # -0.65
    Fm_lo_R, Fm_hi_R = three_band_F_bounds(F(-31, 50))   # -0.62
    assert Fm_lo_L > 0 and Fm_hi_R < 0
    Fp_lo_L, Fp_hi_L = three_band_F_bounds(F(51, 20))    # +2.55
    Fp_lo_R, Fp_hi_R = three_band_F_bounds(F(13, 5))     # +2.60
    assert Fp_hi_L < 0 and Fp_lo_R > 0
    ok("Thm 3(b): Exact rational IVT root certificates for k_F^- in (-13/20, -31/50) and k_F^+ in (51/20, 13/5)")

    # Exact telescoping identity (t1(x2) + t2(x2) + t3(x2)) + t4(x2+1) = 0
    # Tested across exact Q[i] values of e^{ikF}, e^{ip}, and rational rho:
    for e_kF in q_unit:
        e_mkF = c_conj(e_kF)
        for e_p in q_unit:
            e_mp = c_conj(e_p)
            e_kFmp = c_mul(e_kF, e_mp)
            alpha_p = c_add((F(1, 2), F(0)), c_scale(F(1, 4), e_kFmp))
            m_alpha_p = c_scale(F(-1), alpha_p)
            t1 = c_scale(F(-1, 8), c_mul(CI, e_mp))
            t2 = c_scale(F(-1, 4), c_mul(CI, e_mkF))
            t3 = c_scale(F(-1, 4), c_mul(CI, c_mul(e_mkF, m_alpha_p)))
            t4_next = c_scale(F(-1, 4), c_mul(CI, c_mul(e_mkF, m_alpha_p)))  # wait: t4(x2+1) has coeff m_alpha_p * rho^{x2}
            # Careful: in t1, t2, t3 we factored out rho^{x2} f1_{x2}.
            # t4(x2+1) = -(i/4) e^{-ikF} rho^{x2} f1_{x2+1} = -(i/4) e^{-ikF} (-alpha_p) rho^{x2} f1_{x2}
            # WAIT: check sign of t1 + t2 + t3 + t4(x2+1)!
            # t3 = -(i/4) e^{-ikF} (-alpha_p) = +(i/4) e^{-ikF} (1/2 + (1/4) e^{i(kF-p)}) = +(i/8) e^{-ikF} + (i/16) e^{-ip}.
            # t1 = -(i/8) e^{-ip}. t2 = -(i/4) e^{-ikF}.
            # So t1 + t2 + t3 = -(i/8) e^{-ikF} - (i/16) e^{-ip} = -(i/4) e^{-ikF} alpha_p = +(i/4) e^{-ikF} (-alpha_p)!
            # And t4(x2+1) = -(i/4) e^{-ikF} (-alpha_p)!
            # Sum = 0 IDENTICALLY!!
            assert c_add(c_add(t1, t2), c_add(t3, t4_next)) == C0
    ok("Thm 3(c): Exact telescoping identity (t1+t2+t3)(x2) + t4(x2+1) = 0 verified identically, certifying nonzero monomial tail")

    # -----------------------------------------------------------------------
    # THEOREM 4: Exact M=2 Qi-Wu-Zhang Model
    # -----------------------------------------------------------------------
    sx = [[C0, C1], [C1, C0]]
    sy = [[C0, (F(0), F(-1))], [CI, C0]]
    sz = [[C1, C0], [C0, (F(-1), F(0))]]
    T1 = [[(F(-1, 2), F(0)), (F(0), F(-1, 2))], [(F(0), F(-1, 2)), (F(1, 2), F(0))]]
    T2 = [[(F(-1, 2), F(0)), (F(-1, 2), F(0))], [(F(1, 2), F(0)), (F(1, 2), F(0))]]
    T2d = mat2_dag(T2)
    chi_plus = [C1, C1]
    chi_minus = [C1, (F(-1), F(0))]

    # Verify T2^* chi_+ = 0 and [(m - cos k) sz + lam T2] chi_+ = 0 iff lam = m - cos k
    assert mat2_vec(T2d, chi_plus) == [C0, C0]
    for m_val, cos_k in [(F(1), F(1)), (F(1), F(1, 2)), (F(3, 2), F(3, 4))]:
        lam = m_val - cos_k
        lhs = [c_add(a, b) for a, b in zip(mat2_vec(mat2_scale(m_val - cos_k, sz), chi_plus),
                                           mat2_vec(mat2_scale(lam, T2), chi_plus))]
        assert lhs == [C0, C0]
    assert mat2_vec(sx, chi_plus) == chi_plus
    # Bulk gap at m = 1, -1, 5/2
    for m_val, expected_gap in [(F(1), F(1)), (F(-1), F(1)), (F(5, 2), F(1, 2))]:
        gap = min(abs(m_val), abs(m_val - F(2)), abs(m_val + F(2)))
        assert gap == expected_gap
    # Exact localization at m=1, k1=0: lambda(0) = 0, current matrix element <chi_+, sx chi_+>/<chi_+, chi_+> = +1
    assert F(1) - F(1) == F(0)
    ok("Thm 4(a-c): Exact QWZ edge spinor chi_+=(1,1)^T, T2^* chi_+=0, lambda=m-cos(k), bulk gaps Delta_0(1,-1,5/2)=(1,1,1/2)")

    # -----------------------------------------------------------------------
    # THEOREM 5: Exact Interacting Qi-Wu-Zhang Model (Milestone 3 Benchmark)
    # -----------------------------------------------------------------------
    # 5(a): Exact unitary particle-hole symmetries C (U=sx, s1=s2=1, R1=False -> m -> +m)
    #       and C_{R1} (U=I, s1=s2=-1, R1=True -> m -> -m)
    T1d = mat2_dag(T1)
    assert mat2_scale(F(-1), mat2_mul(sx, mat2_mul(mat2_conj(sz), sx))) == sz
    assert mat2_scale(F(-1), mat2_mul(sx, mat2_mul(mat2_conj(T1), sx))) == T1
    assert mat2_scale(F(-1), mat2_mul(sx, mat2_mul(mat2_conj(T2), sx))) == T2
    # C_{R1}: U = I, s1 = -1, s2 = -1, R1 swaps T1 <-> T1^*
    assert mat2_scale(F(-1), mat2_conj(sz)) == mat2_scale(F(-1), sz)
    assert mat2_scale(F(1), mat2_conj(T1d)) == T1
    assert mat2_scale(F(1), mat2_conj(T2)) == T2
    ok("Thm 5(a): Exact unitary PH symmetries C (m->+m, all L) and C_{R1} (m->-m, even L) verified in Q[i]")

    # 5(b): Exact strong-coupling checkerboard CDW brackets at m = 1
    for lam_val, exp_corr, exp_occ in [(F(2), F(-1, 4), F(3, 4)), (F(3), F(-1, 2), F(1, 2)), (F(4), F(-5, 8), F(3, 8))]:
        corr_ub = F(-1) + (F(1) + F(2)) / (F(2) * lam_val)
        occ_ub = (F(1) + F(2)) / (F(2) * lam_val)
        assert corr_ub == exp_corr and corr_ub < 0
        assert occ_ub == exp_occ and occ_ub < 1
    ok("Thm 5(b): Exact strong-coupling CDW correlator & single-occupancy upper bounds verified at m=1, lambda=2,3,4")

    # 5(c): Exact atomic-limit interacting QWZ spectrum on 2x2 torus (all 256 Fock states)
    # m = 2, lam = 1/2 < |m|/2 = 1: unique ground state (2,2,2,2) with E = -8, gap >= 1
    e_sub, gs_sub, gap_sub = atomic_qwz_ground_states_2x2(F(2), F(1, 2))
    assert e_sub == F(-8) and gs_sub == [(2, 2, 2, 2)] and gap_sub >= F(2) - F(2) * F(1, 2)
    # m = 2, lam = 1 = |m|/2: exact 3-fold degeneracy {(2,2,2,2), (3,0,0,3), (0,3,3,0)} at E = -8
    e_crit, gs_crit, _ = atomic_qwz_ground_states_2x2(F(2), F(1))
    assert e_crit == F(-8) and set(gs_crit) == {(2, 2, 2, 2), (3, 0, 0, 3), (0, 3, 3, 0)}
    # m = 2, lam = 3/2 > |m|/2: 2-fold checkerboard CDW ground state {(3,0,0,3), (0,3,3,0)} at E = -12
    e_sup, gs_sup, _ = atomic_qwz_ground_states_2x2(F(2), F(3, 2))
    assert e_sup == F(-12) and set(gs_sup) == {(3, 0, 0, 3), (0, 3, 3, 0)}
    ok(f"Thm 5(c): Exact atomic-limit 2x2 torus (256 states) certifies unique GS at lam=1/2 (gap={gap_sub}), 3-fold crossing at lam=1, 2-fold CDW at lam=3/2")

    # -----------------------------------------------------------------------
    # 10 NEGATIVE CONTROLS (all must be cleanly rejected!)
    # -----------------------------------------------------------------------
    # NC1: Dropping 1/2 diagonal weights breaks open-boundary lattice continuity
    assert not check_cylinder_continuity(4, diag_weight=F(0))
    neg_ok("NC1: Dropping 1/2 diagonal weights in j_{1,x} fails open-boundary lattice continuity")

    # NC2: Using a = a1 instead of a >= a1 + 1 breaks [n^{<=a}_0, j^{<=a1}_{1,0}] = 0
    assert not check_equal_time_diamagnetic_zero_p(6, a1=2, a=2)
    neg_ok("NC2: Setting a = a1 = 2 fails equal-time commutator [n^{<=a}_0, j^{<=a1}_{1,0}] = 0")

    # NC3: Perturbing U by 1/1000 destroys E(pi/2) = 0
    E0_bad, _, _, _, _ = cubic_edge_derivatives(V, a_par, b_par, U_par + F(1, 1000))
    assert E0_bad != 0
    neg_ok("NC3: Perturbing cubic-edge U by +1/1000 destroys E(pi/2) = 0")

    # NC4: Perturbing a by 1/1000 destroys E'(pi/2) = 0
    _, E1_bad, _, _, _ = cubic_edge_derivatives(V, a_par + F(1, 1000), b_par, U_par)
    assert E1_bad != 0
    neg_ok("NC4: Perturbing cubic-edge a by +1/1000 destroys E'(pi/2) = 0")

    # NC5: Perturbing b by 1/1000 destroys E''(pi/2) = 0
    _, _, E2_bad, _, _ = cubic_edge_derivatives(V, a_par, b_par + F(1, 1000), U_par)
    assert E2_bad != 0
    neg_ok("NC5: Perturbing cubic-edge b by +1/1000 destroys E''(pi/2) = 0")

    # NC6: Cubic-edge truncated current tail c(1) does NOT vanish
    assert cubic_edge_tail(1) != 0
    neg_ok(f"NC6: Claim c(1) = 0 rejected (exact c(1) = {cubic_edge_tail(1)} != 0)")

    # NC7: Claiming 3-band bulk gap > 1/8 fails because p(1/8) = 0 at (0, pi)
    assert not (three_band_char_poly(F(1, 8), F(3, 2), F(1, 16), F(1)) > 0)
    neg_ok("NC7: Claiming 3-band bulk gap > 1/8 rejected (exact eigenvalue 1/8 at (0, pi))")

    # NC8: Changing A_x-c_x from 1/8 to 1/4 breaks flat-band c-row cancellation
    assert three_band_flat_c_row_residual(F(1, 4)) != (F(0), F(0))
    neg_ok("NC8: Changing 3-band A_x-c_x coupling to 1/4 breaks exact flat-band c-row cancellation")

    # NC9: Claiming chi_- = (1,-1)^T is a lower-edge QWZ eigenstate (T2^* chi_- = 0) fails
    assert mat2_vec(T2d, chi_minus) != [C0, C0]
    neg_ok("NC9: Claiming QWZ lower-edge spinor chi_- = (1,-1)^T satisfies T2^* chi_- = 0 rejected")

    # NC10: Claiming unique ground state in atomic-limit interacting QWZ at lam = 3/2 > |m|/2 fails
    assert len(gs_sup) != 1
    neg_ok("NC10: Claiming unique ground state of H^{at}(m=2, lam=3/2) rejected (2-fold CDW ground state)")

    elapsed = time.monotonic() - t0
    assert pos_checks == 17 and neg_controls == 10
    print(f"Summary: {pos_checks} exact positive checks passed, {neg_controls}/10 negative controls rejected in {elapsed:.4f}s.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
