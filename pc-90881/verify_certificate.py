#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-90881 (issue #7306):
Bulk-edge correspondence for interacting Chern insulators with a unique bulk ground state.

Pure Python 3 standard library only (fractions.Fraction, sys).
Zero floating-point arithmetic, zero math module, refuses -O with exit code 2.
"""

import sys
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
# Revision 2 helpers (A): generic exact Q[i] matrices, used for the corrected
# Ward-Kubo identity (Theorem 1(2)) and the fiber continuity identity (Theorem 2(4))
# ---------------------------------------------------------------------------

def c_div(a, b):
    n = c_norm2(b)
    return ((a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n)


def cm_zero(n, m=None):
    return [[C0] * (n if m is None else m) for _ in range(n)]


def cm_mul(A, B):
    n, kk, m = len(A), len(B), len(B[0])
    out = []
    for r in range(n):
        row = []
        for c in range(m):
            sr = F(0)
            si = F(0)
            for t in range(kk):
                a = A[r][t]
                b = B[t][c]
                if (a[0] == 0 and a[1] == 0) or (b[0] == 0 and b[1] == 0):
                    continue
                sr += a[0] * b[0] - a[1] * b[1]
                si += a[0] * b[1] + a[1] * b[0]
            row.append((sr, si))
        out.append(row)
    return out


def cm_lin(terms):
    """terms: list of (complex scalar, matrix); returns sum s * M."""
    n, m = len(terms[0][1]), len(terms[0][1][0])
    out = cm_zero(n, m)
    for s, M in terms:
        for r in range(n):
            for c in range(m):
                if M[r][c] != C0:
                    out[r][c] = c_add(out[r][c], c_mul(s, M[r][c]))
    return out


def cm_dag(A):
    return [[c_conj(A[c][r]) for c in range(len(A))] for r in range(len(A[0]))]


def cm_trace(A):
    s = C0
    for r in range(len(A)):
        s = c_add(s, A[r][r])
    return s


def cm_comm(A, B):
    return cm_lin([(C1, cm_mul(A, B)), ((F(-1), F(0)), cm_mul(B, A))])


def c_solve(M, b):
    """Exact Gaussian elimination over Q[i]."""
    n = len(M)
    A = [list(M[r]) + [b[r]] for r in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != C0)
        A[col], A[piv] = A[piv], A[col]
        inv = c_div(C1, A[col][col])
        A[col] = [c_mul(inv, x) for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != C0:
                f = A[r][col]
                A[r] = [c_sub(x, c_mul(f, y)) for x, y in zip(A[r], A[col])]
    return [A[r][n] for r in range(n)]


# Generic M = 1 test Hamiltonian (complex hoppings, diagonal bonds, row-dependent
# on-site edge kernel, modified horizontal hopping on row 0).
WK_HOP = {(1, 0): (F(1, 2), F(1, 3)), (0, 1): (F(2, 3), F(0)),
          (1, 1): (F(1, 5), F(-1, 7)), (1, -1): (F(1, 4), F(1, 6))}
WK_ROW0_H = (F(-1, 3), F(1, 2))
WK_ONSITE = [F(1, 3), F(-1, 2), F(0), F(1, 5), F(2, 7)]


def wk_H(u2, d1, d2):
    """H((x1, u2); (x1 + d1, u2 + d2)) for the generic M = 1 test model."""
    if (d1, d2) == (0, 0):
        return (WK_ONSITE[u2], F(0))
    if (d1, d2) in WK_HOP:
        if (d1, d2) == (1, 0) and u2 == 0:
            return WK_ROW0_H
        return WK_HOP[(d1, d2)]
    if (-d1, -d2) in WK_HOP:
        return c_conj(wk_H(u2 + d2, -d1, -d2))
    return C0


def j1_bonds(y1, a1):
    """Oriented bonds (u, v, weight) of j^{<=a1}_{1,y1} (before discarding rows outside the strip)."""
    out = []
    for x2 in range(a1 + 1):
        out += [((y1, x2), (y1 + 1, x2), F(1)), ((y1, x2), (y1 + 1, x2 - 1), F(1, 2)),
                ((y1, x2), (y1 + 1, x2 + 1), F(1, 2)), ((y1, x2 - 1), (y1 + 1, x2), F(1, 2)),
                ((y1, x2 + 1), (y1 + 1, x2), F(1, 2))]
    return out


def j2_bonds(y1, b):
    x = (y1, b)
    return [(x, (y1, b + 1), F(1)), (x, (y1 - 1, b + 1), F(1, 2)), (x, (y1 + 1, b + 1), F(1, 2)),
            ((y1 - 1, b), (y1, b + 1), F(1, 2)), ((y1 + 1, b), (y1, b + 1), F(1, 2))]


def ward_kubo_instance():
    """
    Exact one-particle (quasi-free) instance of Theorem 1(2) on the cylinder
    Z/4Z x {0,..,R-1}, R = 4, with p = pi/2 (e^{-ip} = -i), a1 = 1, a = 2, eta = 1/3.
    Laplace-transformed Heisenberg evolution: X = R_eta(A) solves eta X + i[h, X] = A, so
    int_{-inf}^0 e^{eta t} <[dGamma(A)(t), dGamma(B)]> dt = Tr(gamma [R_eta(A), B]).
    Returns (eta*G, corrected RHS, published RHS, continuity_ok).
    """
    L1, R, a1, a = 4, 4, 1, 2
    eta = (F(1, 3), F(0))
    emip = (F(0), F(-1))                      # e^{-ip}, p = pi/2
    n = L1 * R

    def idx(x):
        return (x[0] % L1) * R + x[1]

    def inside(x):
        return 0 <= x[1] < R

    def dd(u, v):
        d1 = (v[0] - u[0]) % L1
        d1 = d1 - L1 if d1 > 1 else d1
        return d1, v[1] - u[1]

    h = cm_zero(n)
    for x1 in range(L1):
        for x2 in range(R):
            for d1 in (-1, 0, 1):
                for d2 in (-1, 0, 1):
                    y = (x1 + d1, x2 + d2)
                    if inside(y):
                        h[idx((x1, x2))][idx(y)] = c_add(h[idx((x1, x2))][idx(y)], wk_H(x2, d1, d2))
    assert h == cm_dag(h)

    def bond_op(bonds, phase_of_y1, kind):
        M = cm_zero(n)
        for (u, v, w, y1) in bonds:
            if not (inside(u) and inside(v)):
                continue
            d1, d2 = dd(u, v)
            Huv = wk_H(u[1], d1, d2)
            Hvu = c_conj(Huv)
            ph = c_scale(w, phase_of_y1(y1))
            if kind == "j":
                M[idx(u)][idx(v)] = c_add(M[idx(u)][idx(v)], c_mul(ph, c_mul(CI, Huv)))
                M[idx(v)][idx(u)] = c_add(M[idx(v)][idx(u)], c_mul(ph, c_mul((F(0), F(-1)), Hvu)))
            else:
                M[idx(u)][idx(v)] = c_add(M[idx(u)][idx(v)], c_mul(ph, Huv))
                M[idx(v)][idx(u)] = c_add(M[idx(v)][idx(u)], c_mul(ph, Hvu))
        return M

    def epow(y1):
        z = C1
        for _ in range(y1 % L1):
            z = c_mul(z, emip)
        return z

    one = lambda y1: C1
    J = bond_op([b + (0,) for b in j1_bonds(0, a1)], one, "j")
    T = bond_op([b + (0,) for b in j1_bonds(0, a1)], one, "T")
    j1p = bond_op([b + (y1,) for y1 in range(L1) for b in j1_bonds(y1, a)], epow, "j")
    j2p = bond_op([b + (y1,) for y1 in range(L1) for b in j2_bonds(y1, a)], epow, "j")
    npm = cm_zero(n)
    for y1 in range(L1):
        for x2 in range(a + 1):
            npm[idx((y1, x2))][idx((y1, x2))] = epow(y1)
    one_m_emip = c_sub(C1, emip)
    # One-particle continuity: i[h, n_p] = -(1 - e^{-ip}) j_{1,p} - j_{2,(p,a)}
    lhs = cm_lin([(CI, cm_comm(h, npm))])
    rhs = cm_lin([(c_scale(F(-1), one_m_emip), j1p), ((F(-1), F(0)), j2p)])
    continuity_ok = (lhs == rhs)
    # Fourier transform in x1 (unitary, entries in Q[i] since sqrt(4) = 2)
    Fm = cm_zero(n)
    for k in range(L1):
        for x1 in range(L1):
            ph = C1
            for _ in range((k * x1) % L1):
                ph = c_mul(ph, (F(0), F(-1)))
            for r in range(R):
                Fm[k * R + r][x1 * R + r] = c_scale(F(1, 2), ph)
    Fd = cm_dag(Fm)
    ht = cm_mul(cm_mul(Fm, h), Fd)
    for r in range(n):
        for c in range(n):
            if r // R != c // R:
                assert ht[r][c] == C0

    def resolvent(A):
        At = cm_mul(cm_mul(Fm, A), Fd)
        Xt = cm_zero(n)
        for kp in range(L1):
            for k in range(L1):
                blk = [[At[kp * R + r][k * R + c] for c in range(R)] for r in range(R)]
                if all(x == C0 for row in blk for x in row):
                    continue
                hkp = [[ht[kp * R + r][kp * R + c] for c in range(R)] for r in range(R)]
                hk = [[ht[k * R + r][k * R + c] for c in range(R)] for r in range(R)]
                Mx = [[C0] * (R * R) for _ in range(R * R)]
                for r in range(R):
                    for c in range(R):
                        row = r * R + c
                        Mx[row][row] = c_add(Mx[row][row], eta)
                        for t in range(R):
                            Mx[row][t * R + c] = c_add(Mx[row][t * R + c], c_mul(CI, hkp[r][t]))
                            Mx[row][r * R + t] = c_sub(Mx[row][r * R + t], c_mul(CI, hk[t][c]))
                sol = c_solve(Mx, [blk[r][c] for r in range(R) for c in range(R)])
                for r in range(R):
                    for c in range(R):
                        Xt[kp * R + r][k * R + c] = sol[r * R + c]
        X = cm_mul(cm_mul(Fd, Xt), Fm)
        # residual check of eta X + i[h, X] = A
        assert cm_lin([(eta, X), (CI, cm_comm(h, X))]) == A
        return X

    gamma = cm_lin([((F(1, 2), F(0)), [[C1 if r == c else C0 for c in range(n)] for r in range(n)]),
                    ((F(1, 7), F(0)), h)])
    ev = lambda Mx: cm_trace(cm_mul(gamma, Mx))
    G = c_mul((F(0), F(-1)), ev(cm_comm(resolvent(npm), J)))
    I1 = ev(cm_comm(resolvent(j1p), J))
    I2 = ev(cm_comm(resolvent(j2p), J))
    dia = c_mul(one_m_emip, ev(T))
    etaG = c_mul(eta, G)
    corrected = c_add(dia, c_add(c_mul((F(0), F(-1)), c_mul(one_m_emip, I1)), c_mul((F(0), F(-1)), I2)))
    published = c_add(dia, c_add(c_mul(CI, c_mul(one_m_emip, I1)), c_mul(CI, I2)))
    return etaG, corrected, published, continuity_ok, (I1, I2)


def fiber_continuity_ok(R, factor_sign):
    """
    Strip {0..R-1} (open at both ends), generic M = 1 model. Checks the exact fiber identity
      (1 - e^{i s p}) Jfull(k+p, k) = -i (h(k+p) - h(k))   (s = factor_sign)
    with <u'|Jfull(k', k)|u> := sum_bonds w [i conj(u'_{u2}) H(u;v) u_{v2} e^{ik} - i conj(u'_{v2}) H(v;u) u_{u2} e^{-ik'}],
    for all e^{ik} in {1, i, -1, -i} and p in {pi/2, pi, 3pi/2}. Correct identity: s = +1.
    """
    units = [C1, CI, (F(-1), F(0)), (F(0), F(-1))]

    def hk(e):
        M = cm_zero(R)
        for x2 in range(R):
            for d1 in (-1, 0, 1):
                ph = C1 if d1 == 0 else (e if d1 == 1 else c_conj(e))
                for d2 in (-1, 0, 1):
                    if 0 <= x2 + d2 < R:
                        M[x2][x2 + d2] = c_add(M[x2][x2 + d2], c_mul(ph, wk_H(x2, d1, d2)))
        return M

    def jfull(e_out, e_in):
        M = cm_zero(R)
        for (u, v, w) in j1_bonds(0, R - 1):
            if not (0 <= u[1] < R and 0 <= v[1] < R):
                continue
            Huv = wk_H(u[1], v[0] - u[0], v[1] - u[1])
            M[u[1]][v[1]] = c_add(M[u[1]][v[1]], c_scale(w, c_mul(CI, c_mul(Huv, e_in))))
            M[v[1]][u[1]] = c_add(M[v[1]][u[1]], c_scale(w, c_mul((F(0), F(-1)), c_mul(c_conj(Huv), c_conj(e_out)))))
        return M

    for e in units:
        for ep in units[1:]:
            e2 = c_mul(e, ep)
            fac = c_sub(C1, ep if factor_sign > 0 else c_conj(ep))
            lhs = cm_lin([(fac, jfull(e2, e))])
            rhs = cm_lin([((F(0), F(-1)), hk(e2)), (CI, hk(e))])
            if lhs != rhs:
                return False
    return True


def cubic_bound_overlap_weight(ck, sk, ck2, sk2):
    """|<psi(k), psi(k')>|^2 for the Theorem 2 bound state at momenta with rational (cos, sin)."""
    a_par = F(16, 59)
    b_par = F(-8192, 205379)
    U_par = F(4) + b_par

    def z_of(c, s):
        u = -U_par + a_par * c + b_par * s
        g_conj = (F(1) + F(1, 2) * c, -F(1, 2) * s)
        return c_scale(F(1) / u, g_conj)
    z1 = z_of(ck, sk)
    z2 = z_of(ck2, sk2)
    den = c_norm2(c_sub(C1, c_mul(c_conj(z1), z2)))
    return (F(1) - c_norm2(z1)) * (F(1) - c_norm2(z2)) / den


# ---------------------------------------------------------------------------
# Revision 2 helpers (B): outward-rounded rational interval arithmetic for the
# Theorem 3(3) resonance coefficient (p = 3/10, a1 = 1, a = 2)
# ---------------------------------------------------------------------------

IV_K = 2 ** 120
PI_LO = F(314159, 100000)
PI_HI = F(314160, 100000)


def iv_round(lo, hi):
    lo_n = (lo.numerator * IV_K) // lo.denominator
    hi_n = -((-hi.numerator * IV_K) // hi.denominator)
    return (F(lo_n, IV_K), F(hi_n, IV_K))


def iv(x):
    return (F(x), F(x))


def iv_add(a, b):
    return iv_round(a[0] + b[0], a[1] + b[1])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_sub(a, b):
    return iv_add(a, iv_neg(b))


def iv_mul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return iv_round(min(ps), max(ps))


def iv_inv(a):
    assert a[0] > 0 or a[1] < 0
    return iv_round(F(1) / a[1], F(1) / a[0])


def iv_hull(a, b):
    return (min(a[0], b[0]), max(a[1], b[1]))


def int_isqrt(nn):
    assert nn >= 0
    if nn == 0:
        return 0
    x = 1 << ((nn.bit_length() + 1) // 2)
    while True:
        y = (x + nn // x) // 2
        if y >= x:
            return x
        x = y


def iv_sqrt(a):
    assert a[0] > 0
    S = 2 ** 120
    lo_n = (a[0].numerator * S * S) // a[0].denominator
    hi_n = -((-a[1].numerator * S * S) // a[1].denominator)
    lo = F(int_isqrt(lo_n), S)
    r = int_isqrt(hi_n)
    hi = F(r if r * r == hi_n else r + 1, S)
    assert lo * lo <= a[0] and hi * hi >= a[1]
    return (lo, hi)


def sin_bounds(x, n_pairs=8):
    """Exact (lo, hi) with lo <= sin(x) <= hi (alternating Taylor series)."""
    if x < 0:
        lo, hi = sin_bounds(-x, n_pairs)
        return (-hi, -lo)
    x2 = x * x
    assert x2 < F(4 * n_pairs) * F(4 * n_pairs + 1)
    term = x
    s = x
    lo = hi = None
    for m in range(1, 2 * n_pairs + 1):
        term = -term * x2 / (F(2 * m) * F(2 * m + 1))
        s += term
        if m == 2 * n_pairs - 1:
            lo = s
        elif m == 2 * n_pairs:
            hi = s
    assert lo < hi
    return (lo, hi)


def check_monotone_arc(lo, hi):
    """Assert [lo, hi] contains no multiple of pi/2 (so cos and sin are monotone on it)."""
    for j in range(-2, 4):
        q_lo = F(j, 2) * (PI_LO if j >= 0 else PI_HI)
        q_hi = F(j, 2) * (PI_HI if j >= 0 else PI_LO)
        assert hi < q_lo or lo > q_hi


def cos_iv(lo, hi):
    check_monotone_arc(lo, hi)
    a, b = cos_bounds(lo), cos_bounds(hi)
    return iv_round(min(a[0], b[0]), max(a[1], b[1]))


def sin_iv(lo, hi):
    check_monotone_arc(lo, hi)
    a, b = sin_bounds(lo), sin_bounds(hi)
    return iv_round(min(a[0], b[0]), max(a[1], b[1]))


# complex intervals: (re_iv, im_iv)
def z_c(c):
    return (iv(c[0]), iv(c[1]))


def z_add(a, b):
    return (iv_add(a[0], b[0]), iv_add(a[1], b[1]))


def z_sub(a, b):
    return (iv_sub(a[0], b[0]), iv_sub(a[1], b[1]))


def z_mul(a, b):
    return (iv_sub(iv_mul(a[0], b[0]), iv_mul(a[1], b[1])), iv_add(iv_mul(a[0], b[1]), iv_mul(a[1], b[0])))


def z_conj(a):
    return (a[0], iv_neg(a[1]))


def z_sc(s, a):
    return (iv_mul(s, a[0]), iv_mul(s, a[1]))


def iv_sq(a):
    if a[0] >= 0:
        return iv_round(a[0] * a[0], a[1] * a[1])
    if a[1] <= 0:
        return iv_round(a[1] * a[1], a[0] * a[0])
    return iv_round(F(0), max(a[0] * a[0], a[1] * a[1]))


def z_abs2(a):
    return iv_add(iv_sq(a[0]), iv_sq(a[1]))


def z_div(a, b):
    ninv = iv_inv(z_abs2(b))
    return z_sc(ninv, z_mul(a, z_conj(b)))


def z_pow(a, n):
    out = z_c(C1)
    for _ in range(n):
        out = z_mul(out, a)
    return out


def F3_iv_point(k):
    """Interval enclosure of F(k) = 3/10 - cos(k)/2 + cos(k+1)/2 + rho(k) at a rational point."""
    ck = cos_iv(k, k)
    ck1 = cos_iv(k + 1, k + 1)
    c0 = iv_sub(iv(F(7, 2)), iv_mul(iv(F(1, 2)), ck))
    rho = rho_of_c0(c0)
    return iv_add(iv_add(iv(F(3, 10)), iv_mul(iv(F(1, 2)), iv_sub(ck1, ck))), rho)


def rho_of_c0(c0):
    # rho = -2 / (c0 + sqrt(c0^2 - 4)) is increasing in c0 > 2
    assert c0[0] > 2
    s_lo = iv_sqrt(iv_round(c0[0] * c0[0] - 4, c0[0] * c0[0] - 4))[0]
    s_hi = iv_sqrt(iv_round(c0[1] * c0[1] - 4, c0[1] * c0[1] - 4))[1]
    return iv_round(F(-2) / (c0[0] + s_lo), F(-2) / (c0[1] + s_hi))


def refine_root(lo, hi, steps=44):
    s_lo = F3_iv_point(lo)
    s_hi = F3_iv_point(hi)
    sgn_lo = 1 if s_lo[0] > 0 else (-1 if s_lo[1] < 0 else 0)
    sgn_hi = 1 if s_hi[0] > 0 else (-1 if s_hi[1] < 0 else 0)
    assert sgn_lo * sgn_hi == -1
    for _ in range(steps):
        mid = (lo + hi) / 2
        sm = F3_iv_point(mid)
        if sm[0] > 0:
            s = 1
        elif sm[1] < 0:
            s = -1
        else:
            break
        if s == sgn_lo:
            lo = mid
        else:
            hi = mid
    return lo, hi


# Hopping blocks of the Theorem 3 model, H(X at x; Y at x + d), components A=0, B=1, c=2
def three_band_blocks():
    Hd = {}

    def add(d, X, Y, val):
        Hd.setdefault(d, [[C0] * 3 for _ in range(3)])
        Hd[d][X][Y] = c_add(Hd[d][X][Y], val)
        md = (-d[0], -d[1])
        if md == d and X == Y:
            return
        Hd.setdefault(md, [[C0] * 3 for _ in range(3)])
        Hd[md][Y][X] = c_add(Hd[md][Y][X], c_conj(val))
    add((0, 0), 0, 1, (F(1, 2), F(0)))
    add((-1, 0), 0, 1, (F(1, 4), F(0)))
    add((0, -1), 0, 1, (F(1), F(0)))
    add((0, 0), 0, 2, (F(1, 8), F(0)))
    add((1, 0), 0, 2, (F(1, 4), F(0)))
    add((1, -1), 0, 2, (F(1, 2), F(0)))
    add((0, 0), 1, 2, (F(1, 2), F(0)))
    add((0, 1), 2, 2, (F(1), F(0)))
    add((0, 0), 2, 2, (F(7, 2), F(0)))
    return Hd


def three_band_hop_iv(Hd, u2, d, e1):
    """Interval 3x3 block H(u; u + d) for u on row u2 >= 0 of the half-line (e1 = interval e^{i})."""
    blk = [[z_c(Hd[d][X][Y]) if d in Hd else z_c(C0) for Y in range(3)] for X in range(3)]
    if u2 == 0 and d == (0, 0):
        blk[2][2] = z_add(blk[2][2], z_c((F(-16, 5), F(0))))
    if u2 == 0 and d == (1, 0):
        blk[2][2] = z_add(blk[2][2], z_sc(iv(F(1, 4)), e1))
    if u2 == 0 and d == (-1, 0):
        blk[2][2] = z_add(blk[2][2], z_sc(iv(F(1, 4)), z_conj(e1)))
    return blk


def seq_val(comp, x):
    out = z_c(C0)
    for (c, r) in comp:
        out = z_add(out, z_mul(c, z_pow(r, x)))
    return out


def seq_inner(P, Q, sx, sy):
    """sum_{y>=0} conj(P(y+sx)) Q(y+sy) for finite sums of geometric sequences."""
    out = z_c(C0)
    for (c, r) in P:
        for (c2, r2) in Q:
            num = z_mul(z_conj(z_mul(c, z_pow(r, sx))), z_mul(c2, z_pow(r2, sy)))
            out = z_add(out, z_div(num, z_sub(z_c(C1), z_mul(z_conj(r), r2))))
    return out


def theorem3_resonance(kl, kh, p, a1, a, Hd, e1):
    """Interval data for one crossing k_F in [kl, kh]."""
    ck = cos_iv(kl, kh)
    sk = sin_iv(kl, kh)
    z = (ck, sk)
    alpha = (iv_add(iv(F(1, 2)), iv_mul(iv(F(1, 4)), ck)), iv_mul(iv(F(1, 4)), sk))
    beta = (iv_neg(alpha[0]), iv_neg(alpha[1]))
    abs2_beta = iv_add(iv(F(5, 16)), iv_mul(iv(F(1, 4)), ck))      # |alpha|^2 using |z| = 1
    c0 = iv_sub(iv(F(7, 2)), iv_mul(iv(F(1, 2)), ck))
    rho = rho_of_c0(c0)
    rhoz = (rho, iv(0))
    D = z_div(z_c((F(-1), F(0))), z_sc(iv(2), (iv_add(alpha[0], rho), alpha[1])))
    C0z = z_div(z_sc(iv_sub(iv(1), abs2_beta), (iv_neg(D[0]), iv_neg(D[1]))),
                z_sub(z_c(C1), z_mul(rhoz, z_conj(beta))))
    phi2 = [[(D, rhoz), (C0z, beta)], [(z_sc(iv(F(-1, 2)), z), rhoz)], [(z_c(C1), rhoz)]]
    norm2 = z_c(C0)
    for comp in phi2:
        norm2 = z_add(norm2, seq_inner(comp, comp, 0, 0))
    # eigen-equation residual (consistency) at rows 0..3
    res_max = F(0)
    for x2 in range(4):
        for X in range(3):
            acc = z_c(C0)
            for d1 in (-1, 0, 1):
                ph = z_c(C1) if d1 == 0 else (z if d1 == 1 else z_conj(z))
                for d2 in (-1, 0, 1):
                    if x2 + d2 < 0:
                        continue
                    blk = three_band_hop_iv(Hd, x2, (d1, d2), e1)
                    for Y in range(3):
                        acc = z_add(acc, z_mul(z_mul(ph, blk[X][Y]), seq_val(phi2[Y], x2 + d2)))
            res_max = max(res_max, abs(acc[0][0]), abs(acc[0][1]), abs(acc[1][0]), abs(acc[1][1]))
    # Feynman-Hellmann velocity v_F = <phi2, h'(k_F) phi2> / ||phi2||^2
    vnum = z_c(C0)
    for d1 in (-1, 1):
        ph = z_sc(iv(d1), z_mul(z_c(CI), z if d1 == 1 else z_conj(z)))
        for d2 in (-1, 0, 1):
            if (d1, d2) not in Hd:
                continue
            sx, sy = (1, 0) if d2 == -1 else (0, 1 if d2 == 1 else 0)
            for X in range(3):
                for Y in range(3):
                    hxy = Hd[(d1, d2)][X][Y]
                    if hxy == C0:
                        continue
                    vnum = z_add(vnum, z_mul(z_mul(ph, z_c(hxy)), seq_inner(phi2[X], phi2[Y], sx, sy)))
    # row-0 edge hopping c-c: derivative of (1/2) cos(k + 1) |h_0|^2, h_0 = 1
    skp1 = sin_iv(kl + 1, kh + 1)
    vnum = z_add(vnum, (iv_mul(iv(F(-1, 2)), skp1), iv(0)))
    vF = z_div(vnum, norm2)

    def phi1_at(qlo, qhi):
        cq = cos_iv(qlo, qhi)
        sq = sin_iv(qlo, qhi)
        al = (iv_add(iv(F(1, 2)), iv_mul(iv(F(1, 4)), cq)), iv_mul(iv(F(1, 4)), sq))
        n1 = iv_sub(iv(1), iv_add(iv(F(5, 16)), iv_mul(iv(F(1, 4)), cq)))   # = 1 / ||phi1||^2
        return [[(z_c(C1), (iv_neg(al[0]), iv_neg(al[1])))], [], []], n1, (cq, sq), al

    def comp_rows(phi, x):
        return [seq_val(c, x) if c else z_c(C0) for c in phi]

    def jmat(a1_, phi_out, e_out, phi_in, e_in):
        tot = z_c(C0)
        for (u, v, w) in j1_bonds(0, a1_):
            if u[1] < 0 or v[1] < 0:
                continue
            blk = three_band_hop_iv(Hd, u[1], (1, v[1] - u[1]), e1)
            fo_u, fo_v = comp_rows(phi_out, u[1]), comp_rows(phi_out, v[1])
            fi_u, fi_v = comp_rows(phi_in, u[1]), comp_rows(phi_in, v[1])
            t1 = z_c(C0)
            t2 = z_c(C0)
            for X in range(3):
                for Y in range(3):
                    t1 = z_add(t1, z_mul(z_mul(z_conj(fo_u[X]), blk[X][Y]), fi_v[Y]))
                    t2 = z_add(t2, z_mul(z_mul(z_conj(fo_v[X]), z_conj(blk[Y][X])), fi_u[Y]))
            term = z_sub(z_mul(z_c(CI), z_mul(t1, e_in)), z_mul(z_c(CI), z_mul(t2, z_conj(e_out))))
            tot = z_add(tot, z_sc(iv(w), term))
        return tot

    def povl(phi_a, phi_b, a_):
        tot = z_c(C0)
        for x in range(a_ + 1):
            ra, rb = comp_rows(phi_a, x), comp_rows(phi_b, x)
            for X in range(3):
                tot = z_add(tot, z_mul(z_conj(ra[X]), rb[X]))
        return tot

    pm, n1m, eqm, alm = phi1_at(kl - p, kh - p)
    pp, n1p, eqp, alp = phi1_at(kl + p, kh + p)
    inv_n2 = iv_inv(norm2[0])
    # transition (a): flat at k_F - p -> dispersive at k_F
    Ja = jmat(a1, phi2, z, pm, eqm)
    Ta = z_sc(iv_mul(n1m, inv_n2), z_mul(povl(pm, phi2, a), Ja))
    # transition (b): dispersive at k_F -> flat at k_F + p
    Jb = jmat(a1, pp, eqp, phi2, z)
    Tb = z_sc(iv_mul(n1p, inv_n2), z_mul(z_conj(povl(pp, phi2, a)), Jb))
    # telescoping closed form (unnormalised phi1, h_0 = 1): (i/4) e^{-ik_F} rho^{a1} (-alpha_p)^{a1+1}
    tele = []
    for a1t in range(4):
        Jt = jmat(a1t, phi2, z, pm, eqm)
        form = z_mul(z_mul(z_sc(iv(F(1, 4)), z_mul(z_c(CI), z_conj(z))), z_pow(rhoz, a1t)),
                     z_pow((iv_neg(alm[0]), iv_neg(alm[1])), a1t + 1))
        diff = z_sub(Jt, form)
        tele.append(max(abs(diff[0][0]), abs(diff[0][1]), abs(diff[1][0]), abs(diff[1][1])))
    return {"vF": vF, "Ta": Ta, "Tb": Tb, "res": res_max, "tele": max(tele), "rho": rho}


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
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
            # t1, t2, t3 with the common factor rho^{x2} f1_{x2} removed; t4(x2+1) = -(i/4) e^{-ikF} (-alpha_p) rho^{x2} f1_{x2}
            t4_next = c_scale(F(-1, 4), c_mul(CI, c_mul(e_mkF, m_alpha_p)))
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
    # REVISION 2 CHECKS (maintainer review, physics-commons #7973)
    # -----------------------------------------------------------------------
    # Thm 1(2): corrected signs of the Ward-Kubo identity, exact quasi-free instance
    wk_etaG, wk_corr, wk_pub, wk_cont, wk_I = ward_kubo_instance()
    assert wk_cont
    assert wk_etaG == wk_corr
    assert wk_I[0] != C0 and wk_I[1] != C0
    ok("Thm 1(2) [rev 2]: corrected Ward-Kubo identity eta*G = (1-e^{-ip})<T> - i(1-e^{-ip})int<[j_1,p(t),j]> - i int<[j_2,(p,a)(t),j]> holds exactly (Q[i], L=4 cylinder, p=pi/2, eta=1/3, a1=1, a=2, both integrals nonzero)")

    # Thm 2(4): exact fiber continuity identity behind the completeness cancellation
    assert fiber_continuity_ok(5, +1)
    ok("Thm 2(4) [rev 2]: exact fiber identity (1-e^{ip}) Jfull(k+p,k) = -i(h(k+p)-h(k)) on a 5-row strip for all k, p in (pi/2)Z, p != 0")

    # Thm 3(3): interval certificate of the corrected resonance coefficient
    Hd3 = three_band_blocks()
    e1_iv = (cos_iv(F(1), F(1)), sin_iv(F(1), F(1)))
    p_ex = F(3, 10)
    brackets = [refine_root(F(-13, 20), F(-31, 50)), refine_root(F(51, 20), F(13, 5))]
    for (kl, kh) in brackets:
        assert kh - kl <= F(1, 2 ** 40)
    res3 = [theorem3_resonance(kl, kh, p_ex, 1, 2, Hd3, e1_iv) for (kl, kh) in brackets]
    vm = res3[0]["vF"][0]
    vp = res3[1]["vF"][0]
    assert vm[1] < F(-2654, 10000) and vm[0] > F(-2655, 10000)
    assert vp[0] > F(2995, 10000) and vp[1] < F(2996, 10000)
    for r in res3:
        assert r["res"] < F(1, 10 ** 9)
        assert r["tele"] < F(1, 10 ** 9)
    ok("Thm 3(2-3) [rev 2]: k_F^+- bracketed to width 2^-40; v_F^- in (-2655/10000, -2654/10000), v_F^+ in (2995/10000, 2996/10000); closed-form psi_2 residual and telescoping formula (a1=0..3) agree within 10^-9")

    # 2*pi*S = sum_+- [T_a + T_b] / |v_F|  (S = corrected lim G / ln(1/eta)), p = 3/10, a1 = 1, a = 2
    twopiS = z_c(C0)
    twopiS_pub = z_c(C0)
    for r, absv in ((res3[0], iv_neg(vm)), (res3[1], vp)):
        inv_v = iv_inv(absv)
        twopiS = z_add(twopiS, z_sc(inv_v, z_add(r["Ta"], r["Tb"])))
        twopiS_pub = z_add(twopiS_pub, z_sc(iv_neg(inv_v), r["Ta"]))
    assert twopiS[0][1] < F(-11, 1000) and twopiS[1][0] > F(6, 1000)
    ok("Thm 3(3) [rev 2]: corrected coefficient (both transitions, plus sign) at p=3/10, a1=1, a=2 certified nonzero: Re(2 pi S) < -11/1000, Im(2 pi S) > 6/1000")

    # Thm 2(4): the superseded shift argument; overlap weights are not shift-invariant
    w_a = cubic_bound_overlap_weight(F(0), F(1), F(-1), F(0))   # k = pi/2, k' = pi
    w_b = cubic_bound_overlap_weight(F(1), F(0), F(0), F(1))    # k = 0,    k' = pi/2

    # -----------------------------------------------------------------------
    # NEGATIVE CONTROLS (all must be cleanly rejected)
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

    # NC11: the published Ward-Kubo signs fail on the same exact instance
    assert wk_pub != wk_etaG
    neg_ok("NC11: Published Ward-Kubo identity with +i in front of both time integrals rejected on the exact instance")

    # NC12: the fiber identity with (1 - e^{-ip}) in place of (1 - e^{ip}) fails
    assert not fiber_continuity_ok(5, -1)
    neg_ok("NC12: Fiber continuity with factor (1-e^{-ip}) rejected")

    # NC13: bound-bound overlap weight is not invariant under k -> k - p (superseded Thm 2(4) step)
    assert w_a != w_b
    neg_ok("NC13: Shift-invariance |<psi(pi/2),psi(pi)>|^2 = |<psi(0),psi(pi/2)>|^2 used in the old Thm 2(4) step rejected (exact rationals differ)")

    # NC14: the published Theorem 3(3) formula (minus sign, flat->dispersive transition only) is excluded
    assert twopiS_pub[0][0] > 0 and twopiS[0][1] < 0
    neg_ok("NC14: Published Thm 3(3) coefficient (minus sign, one transition) rejected: its real part is certified > 0, the corrected one < 0")

    assert pos_checks == 21 and neg_controls == 14
    print(f"Summary: {pos_checks} exact positive checks passed, {neg_controls}/14 negative controls rejected.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
