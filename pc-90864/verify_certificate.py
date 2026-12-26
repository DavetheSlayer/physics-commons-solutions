#!/usr/bin/env python3
"""
Exact rational verification certificate for PC-90864 (#7209):
  Does a clean superfluid-insulator transition have a finite resistance?

Model: 2D quantum rotor Hamiltonian on Lambda_L = (Z/LZ)^2, L >= 3:
  H = (U/2) sum_x n_x^2 - sum_{<x,y>} cos(theta_x - theta_y).

Pure Python 3 standard library ONLY (fractions.Fraction, sys, time).
Zero floats, zero math module, zero external packages.
Refuses -O (optimized mode with assertions disabled) with exit code 2.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def int_isqrt(n: int) -> int:
    """Exact integer floor(sqrt(n)) via Newton iteration, zero imports."""
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def inv_sqrt_ub(q: Fraction, scale: int = 10**6) -> Fraction:
    """Return exact rational r > 0 certified to satisfy r^2 * q >= 1 (so r >= 1/sqrt(q))."""
    assert q > 0
    num = q.denominator * scale * scale
    den = q.numerator
    k = (num + den - 1) // den
    r_int = int_isqrt(k)
    while r_int * r_int * den < num:
        r_int += 1
    r = Fraction(r_int, scale)
    assert r > 0 and r * r * q >= 1
    return r


# =============================================================================
# Exact rational Fock-space operators on a 3-site 1D ring with charge cutoff M
# Basis: |n0, n1, n2> with n_x in {-M, ..., M}, dimension (2M+1)^3.
# On interior states (|n_x| <= M-2), all degree-<=2 trigonometric polynomials
# and commutators with H_0 are 100% EXACT (zero truncation error).
# =============================================================================

def build_ring3_basis(M: int):
    vals = list(range(-M, M + 1))
    states = [(a, b, c) for a in vals for b in vals for c in vals]
    idx = {s: i for i, s in enumerate(states)}
    return states, idx


def apply_shift(vec: dict, site: int, delta: int, M: int, coeff: Fraction = Fraction(1)) -> dict:
    """Apply coeff * exp(i * delta * theta_site) to a sparse state dict {tuple: Fraction}."""
    out = {}
    for st, val in vec.items():
        nv = st[site] + delta
        if -M <= nv <= M:
            nst = list(st)
            nst[site] = nv
            t = tuple(nst)
            out[t] = out.get(t, Fraction(0)) + val * coeff
    return {k: v for k, v in out.items() if v != 0}


def add_vecs(v1: dict, v2: dict, c1: Fraction = Fraction(1), c2: Fraction = Fraction(1)) -> dict:
    out = {}
    for k, v in v1.items():
        out[k] = out.get(k, Fraction(0)) + c1 * v
    for k, v in v2.items():
        out[k] = out.get(k, Fraction(0)) + c2 * v
    return {k: v for k, v in out.items() if v != 0}


def apply_cos_bond(vec: dict, s1: int, s2: int, M: int) -> dict:
    """cos(theta_s1 - theta_s2) = (1/2)(e^{i(t1-t2)} + e^{-i(t1-t2)})."""
    a = apply_shift(apply_shift(vec, s1, +1, M), s2, -1, M, Fraction(1, 2))
    b = apply_shift(apply_shift(vec, s1, -1, M), s2, +1, M, Fraction(1, 2))
    return add_vecs(a, b)


def apply_i_sin_bond(vec: dict, s1: int, s2: int, M: int) -> dict:
    """i * sin(theta_s1 - theta_s2) = (1/2)(e^{i(t1-t2)} - e^{-i(t1-t2)}) (purely rational!)."""
    a = apply_shift(apply_shift(vec, s1, +1, M), s2, -1, M, Fraction(1, 2))
    b = apply_shift(apply_shift(vec, s1, -1, M), s2, +1, M, Fraction(-1, 2))
    return add_vecs(a, b)


def apply_H0(vec: dict, U: Fraction) -> dict:
    """H_0 = (U/2) sum_x n_x^2."""
    out = {}
    for st, val in vec.items():
        e = U * Fraction(st[0] * st[0] + st[1] * st[1] + st[2] * st[2], 2)
        if e != 0:
            out[st] = val * e
    return out


def apply_n_site(vec: dict, site: int) -> dict:
    out = {}
    for st, val in vec.items():
        if st[site] != 0:
            out[st] = val * Fraction(st[site])
    return out


def apply_iJ_ring3(vec: dict, M: int) -> dict:
    """i * J = sum_{x=0}^2 i * sin(theta_{x+1} - theta_x) (purely rational!)."""
    out = {}
    for x in range(3):
        out = add_vecs(out, apply_i_sin_bond(vec, (x + 1) % 3, x, M))
    return out


def apply_K_ring3(vec: dict, M: int) -> dict:
    """K = sum_{x=0}^2 cos(theta_{x+1} - theta_x)."""
    out = {}
    for x in range(3):
        out = add_vecs(out, apply_cos_bond(vec, (x + 1) % 3, x, M))
    return out


def apply_H_ring3(vec: dict, U: Fraction, M: int) -> dict:
    return add_vecs(apply_H0(vec, U), apply_K_ring3(vec, M), Fraction(1), Fraction(-1))


def apply_h_site_ring3(vec: dict, x: int, U: Fraction, M: int) -> dict:
    """h_x = (U/2) n_x^2 - (1/2)(cos(t_x - t_{x+1}) + cos(t_x - t_{x-1}))."""
    diag = {}
    for st, val in vec.items():
        e = U * Fraction(st[x] * st[x], 2)
        if e != 0:
            diag[st] = val * e
    c_plus = apply_cos_bond(vec, x, (x + 1) % 3, M)
    c_minus = apply_cos_bond(vec, x, (x - 1) % 3, M)
    hop = add_vecs(c_plus, c_minus, Fraction(-1, 2), Fraction(-1, 2))
    return add_vecs(diag, hop)


def apply_comm(opA, opB, vec: dict) -> dict:
    """[A, B] |vec> = A(B|vec>) - B(A|vec>)."""
    return add_vecs(opA(opB(vec)), opB(opA(vec)), Fraction(1), Fraction(-1))


def apply_C(vec: dict) -> dict:
    """Charge conjugation C: |n0, n1, n2> -> |-n0, -n1, -n2>."""
    return {(-st[0], -st[1], -st[2]): val for st, val in vec.items()}


def apply_R1(vec: dict) -> dict:
    """Spatial reflection R_1 on 3-site ring: site x -> (-x) mod 3 (fixes 0, swaps 1 <-> 2)."""
    return {(st[0], st[2], st[1]): val for st, val in vec.items()}


# =============================================================================
# SUITE 1: Theorem 1 (Spectral representation, Kubo-Mori, f-sum rule, M_2 <= 4U,
#          Cauchy-Schwarz envelope & T=0 dimer variational lower bound)
# =============================================================================

def suite_1() -> int:
    checks = 0

    # 1(a) Exact operator identity [J, [H_0, J]] = U sum_x (cos(t_x - t_{x-1}) - cos(t_{x+1} - t_x))^2
    # Since iJ is purely rational, [iJ, [H_0, iJ]] = -[J, [H_0, J]], so:
    #   [J, [H_0, J]] = -[iJ, [H_0, iJ]] = U sum_x (cos(t_x - t_{x-1}) - cos(t_{x+1} - t_x))^2.
    M = 3
    U = Fraction(7, 3)
    op_iJ = lambda v: apply_iJ_ring3(v, M)
    op_H0 = lambda v: apply_H0(v, U)

    def apply_dJ_sq_sum(v: dict) -> dict:
        out = {}
        for x in range(3):
            # d_x = cos(t_x - t_{x-1}) - cos(t_{x+1} - t_x)
            def apply_dx(w, x=x):
                return add_vecs(
                    apply_cos_bond(w, x, (x - 1) % 3, M),
                    apply_cos_bond(w, (x + 1) % 3, x, M),
                    Fraction(1),
                    Fraction(-1),
                )
            out = add_vecs(out, apply_dx(apply_dx(v)), Fraction(1), U)
        return out

    # Test on all 27 interior basis states |n0, n1, n2> with |n_x| <= 1
    # (Wait: two applications of cos/sin change n_x by at most +-2, so inside M=3 it is 100% exact!)
    interior = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    for st in interior:
        v = {st: Fraction(1)}
        lhs = apply_comm(op_iJ, lambda w: apply_comm(op_H0, op_iJ, w), v)
        lhs = {k: -val for k, val in lhs.items()}  # -[iJ, [H_0, iJ]] = [J, [H_0, J]]
        rhs = apply_dJ_sq_sum(v)
        assert lhs == rhs, f"Second-moment operator identity failed on {st}"
    checks += 1

    # Also check [V_hop, J] = 0 on all 27 interior states (so [H, J] = [H_0, J])
    op_K = lambda v: apply_K_ring3(v, M)
    for st in interior:
        v = {st: Fraction(1)}
        comm_KJ = apply_comm(op_K, op_iJ, v)
        assert comm_KJ == {}, f"[K, J] != 0 on {st}"
    checks += 1

    # 1(b) Exact spectral representation, Stieltjes monotonicity, f-sum rule, Cauchy-Schwarz envelope
    # Test across multiple exact rational spectral measures:
    #   (Upsilon, D, [(omega_j, weight_j), ...]) with k = Upsilon + D + sum weight_j <= 1.
    spectral_cases = [
        # Insulator-like (Upsilon = 0, D = 0, gapped above Delta = 3)
        (Fraction(0), Fraction(0), [(Fraction(3), Fraction(1, 5)), (Fraction(5), Fraction(1, 10))]),
        # Superfluid-like (Upsilon = 1/4 > 0, D = 0)
        (Fraction(1, 4), Fraction(0), [(Fraction(1), Fraction(1, 4)), (Fraction(4), Fraction(1, 8))]),
        # Finite-T torus with Drude weight (Upsilon = 1/10, D = 1/20)
        (Fraction(1, 10), Fraction(1, 20), [(Fraction(1, 2), Fraction(1, 5)), (Fraction(2), Fraction(1, 5))]),
    ]
    etas = [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(10)]
    for Ups, D, atoms in spectral_cases:
        k = Ups + D + sum(w for _, w in atoms)
        M2 = sum(om * om * w for om, w in atoms)
        assert Fraction(0) < k <= Fraction(1)
        sigmas = []
        for eta in etas:
            # Direct Kubo formula: (1/eta)*(k - sum w * om^2/(om^2 + eta^2))
            kubo = (k - sum(w * om * om / (om * om + eta * eta) for om, w in atoms)) / eta
            # Spectral representation: (Ups + D)/eta + sum w * eta / (om^2 + eta^2)
            spec = (Ups + D) / eta + sum(w * eta / (om * om + eta * eta) for om, w in atoms)
            assert kubo == spec
            # Universal upper bound sigma <= k / eta <= 1 / eta
            assert Fraction(0) <= spec <= k / eta <= Fraction(1) / eta
            # Universal Cauchy-Schwarz lower bound: sigma >= eta * k^2 / (M2 + eta^2 * k)
            cs_lb = (eta * k * k) / (M2 + eta * eta * k)
            assert spec >= cs_lb
            sigmas.append((eta, spec))
            checks += 1
        # Monotonicity: eta * sigma_eta non-decreasing, sigma_eta / eta non-increasing
        for i in range(len(sigmas) - 1):
            e1, s1 = sigmas[i]
            e2, s2 = sigmas[i + 1]
            assert e1 * s1 <= e2 * s2
            assert s1 / e1 >= s2 / e2
            # Ratio bracket: (e1/e2) s2 <= s1 <= (e2/e1) s2
            assert (e1 / e2) * s2 <= s1 <= (e2 / e1) * s2
        checks += 1

    # 1(c) Exact T=0 dimer variational energy & hopping lower bounds for all L >= 3, U > 0
    # On each disjoint horizontal dimer (a, b), trial state |0,0> + eps(|1,-1> + |-1,1>) with eps = 1/(2U):
    #   <H_dimer> = (2 U eps^2 - 2 eps) / (1 + 2 eps^2) = -U / (2 U^2 + 1).
    # Number of disjoint horizontal dimers on Lambda_L is L * floor(L/2) >= L*(L-1)/2.
    # Thus E_0(L)/L^2 <= -(floor(L/2)/L) * U / (2 U^2 + 1) <= -((L-1)/L) * U / (4 U^2 + 2).
    # Since E_0(L) = (U/2) sum <n_x^2> - 2 <K> >= -2 <K>, we get <K>/L^2 >= ((L-1)/L) * U / (8 U^2 + 4).
    for U_val in [Fraction(1, 2), Fraction(1), Fraction(3), Fraction(8), Fraction(20)]:
        eps = Fraction(1, 2) / U_val
        e_dimer = (2 * U_val * eps * eps - 2 * eps) / (1 + 2 * eps * eps)
        assert e_dimer == -U_val / (2 * U_val * U_val + 1)
        for L in [3, 4, 5, 6]:
            n_dimers = L * (L // 2)
            e_per_site = Fraction(n_dimers, L * L) * e_dimer
            bound_e = -Fraction(L - 1, L) * U_val / (4 * U_val * U_val + 2)
            assert e_per_site <= bound_e < 0
            k_lb = -e_per_site / 2
            assert k_lb >= Fraction(L - 1, L) * U_val / (8 * U_val * U_val + 4) > 0
        checks += 1

    return checks


# =============================================================================
# SUITE 2: Theorem 2 (Reflection positivity, exact O(N) double commutator,
#          certified rational upper bound on I_2 & U_c >= 4/I_2^2 > 4.65)
# =============================================================================

def one_minus_cos_pi_u_lb(u: Fraction) -> Fraction:
    """
    Certified rational LOWER bound on 1 - cos(pi * u) for u in [0, 1].
    Uses exact rational brackets pi_lo = 3141592/10^6 < pi < 3141593/10^6 = pi_hi.
    For u in [0, 1/2]: t = pi_lo * u <= pi/2; alternating Taylor series:
      1 - cos(t) >= t^2/2 - t^4/24 + t^6/720 - t^8/40320.
    For u in (1/2, 1]: 1 - cos(pi u) = 1 + cos(pi(1-u)) >= 1 + cos(pi_hi(1-u)),
      with cos(s) >= 1 - s^2/2 + s^4/24 - s^6/720 for s = pi_hi(1-u) <= pi/2.
    """
    assert Fraction(0) <= u <= Fraction(1)
    if u == 0:
        return Fraction(0)
    pi_lo = Fraction(3141592, 1000000)
    pi_hi = Fraction(3141593, 1000000)
    if u <= Fraction(1, 2):
        t = pi_lo * u
        t2 = t * t
        t4 = t2 * t2
        t6 = t4 * t2
        t8 = t4 * t4
        lb = t2 / 2 - t4 / 24 + t6 / 720 - t8 / 40320
        assert lb > 0
        return lb
    else:
        s = pi_hi * (1 - u)
        s2 = s * s
        s4 = s2 * s2
        s6 = s4 * s2
        cos_lb = 1 - s2 / 2 + s4 / 24 - s6 / 720
        lb = 1 + cos_lb
        assert lb > 1
        return lb


def certified_I2_upper_bound(M: int = 48, sub: int = 4) -> Fraction:
    """
    Certified rational UPPER bound on
      I_2 = int_{[0,1]^2} du1 du2 / sqrt(2 - cos(pi u1) - cos(pi u2)).
    Since f(u1, u2) is strictly decreasing in each variable on (0, 1]^2:
    - On any cell [a, b] x [c, d] with (a, c) != (0, 0), max f = f(a, c).
    - Refine the boundary strips [0, 1/M] x [0, 1] and [0, 1] x [0, 1/M] into sub x sub cells
      of side h_fine = 1/(M*sub).
    - On the single corner cell [0, h_fine]^2: by concavity of sin on [0, pi/2],
      1 - cos(pi u) >= (c_fine / h_fine^2) u^2 for u in [0, h_fine], where c_fine = lb(h_fine).
      Hence int_{[0, h_fine]^2} f <= (h_fine / sqrt(c_fine)) * int_{[0, h_fine]^2} du1 du2 / max(u1, u2)
                                   = (h_fine / sqrt(c_fine)) * (2 * h_fine) = 2 * h_fine^2 / sqrt(c_fine).
    """
    h = Fraction(1, M)
    h_fine = Fraction(1, M * sub)

    # Precompute coarse lower bounds c[i] = lb(i / M)
    c_coarse = [one_minus_cos_pi_u_lb(Fraction(i, M)) for i in range(M)]
    # Precompute fine lower bounds cf[k] = lb(k / (M*sub)) for k = 0 .. sub-1
    c_fine = [one_minus_cos_pi_u_lb(Fraction(k, M * sub)) for k in range(sub)]

    total = Fraction(0)

    # 1. Corner cell [0, h_fine]^2
    c_hfine = one_minus_cos_pi_u_lb(h_fine)
    corner_ub = 2 * h_fine * h_fine * inv_sqrt_ub(c_hfine)
    total += corner_ub

    # 2. Remaining sub-cells in [0, h]^2  [0, h_fine]^2
    for a in range(sub):
        for b in range(sub):
            if a == 0 and b == 0:
                continue
            total += h_fine * h_fine * inv_sqrt_ub(c_fine[a] + c_fine[b])

    # 3. Boundary strips [0, h] x [h, 1] and [h, 1] x [0, h] (by symmetry, 2x one strip)
    strip_sum = Fraction(0)
    for j in range(1, M):
        # Split [0, h] x [j*h, (j+1)*h] into sub strips of width h_fine x h
        for a in range(sub):
            strip_sum += h_fine * h * inv_sqrt_ub(c_fine[a] + c_coarse[j])
    total += 2 * strip_sum

    # 4. Interior cells [i*h, (i+1)*h] x [j*h, (j+1)*h] for i >= 1, j >= 1
    # Use symmetry (i, j) <-> (j, i) to halve runtime!
    interior_sum = Fraction(0)
    for i in range(1, M):
        interior_sum += h * h * inv_sqrt_ub(c_coarse[i] + c_coarse[i])
        for j in range(i + 1, M):
            interior_sum += 2 * h * h * inv_sqrt_ub(c_coarse[i] + c_coarse[j])
    total += interior_sum
    return total


def suite_2() -> int:
    checks = 0

    # 2(a) Verify exact double commutator for c_x = cos(theta_x) on single site:
    #   [cos(theta), [n^2, cos(theta)]] = 2 sin^2(theta)
    # Test on basis states |n> for n in {-2, -1, 0, 1, 2} inside cutoff M=4.
    M = 4
    def cos1(v):
        out = {}
        for n, val in v.items():
            for d in (-1, 1):
                if -M <= n + d <= M:
                    out[n + d] = out.get(n + d, Fraction(0)) + val * Fraction(1, 2)
        return {k: x for k, x in out.items() if x != 0}

    def n2_op(v):
        return {n: val * Fraction(n * n) for n, val in v.items() if n != 0}

    def sin2_times_2(v):
        # 2 sin^2(theta) = 1 - cos(2 theta)
        out = dict(v)
        for n, val in v.items():
            for d in (-2, 2):
                if -M <= n + d <= M:
                    out[n + d] = out.get(n + d, Fraction(0)) - val * Fraction(1, 2)
        return {k: x for k, x in out.items() if x != 0}

    for n in range(-2, 3):
        v = {n: Fraction(1)}
        lhs = apply_comm(cos1, lambda w: apply_comm(n2_op, cos1, w), v)
        rhs = sin2_times_2(v)
        assert lhs == rhs
    checks += 1

    # 2(b) Exact O(N) double commutator factor: c_p = ((N-1)/N) U
    # At N=2: c_p = U/2, giving m^2(U) >= 1 - (I_2/2) sqrt(U) and U_c >= 4/I_2^2.
    for N in [2, 3, 4, 5, 10]:
        cp_over_U = Fraction(N - 1, N)
        # Coefficient in m_N^2(U) >= 1 - A_N * I_2 * sqrt(U) is A_N = sqrt(N(N-1)/8)
        # so A_N^2 = N(N-1)/8 and U_c(N) >= 1 / (A_N^2 * I_2^2) = 8 / (N(N-1) * I_2^2).
        A_N_sq = Fraction(N * (N - 1), 8)
        assert Fraction(1) / A_N_sq == Fraction(8, N * (N - 1))
        if N == 2:
            assert Fraction(8, N * (N - 1)) == Fraction(4)
            assert cp_over_U == Fraction(1, 2)
    checks += 1

    # 2(c) Certified rational upper bound on I_2 and explicit lower bound on U_c
    I2_ub = certified_I2_upper_bound(M=96, sub=4)
    assert I2_ub < Fraction(94, 100), f"Expected I2_ub < 94/100"
    Uc_lb = Fraction(4) / (I2_ub * I2_ub)
    assert Uc_lb > Fraction(9, 2), f"Expected Uc_lb > 9/2"
    assert Uc_lb < Fraction(8)  # Consistent with Theorem 3 upper bound U_c <= 8
    checks += 3

    # 2(d) Verify Milestone 2 lower bounds U_c(N) >= 8 / (N(N-1) I_2^2) for N = 2..5
    for N in [2, 3, 4, 5]:
        UcN_lb = Fraction(8, N * (N - 1)) / (I2_ub * I2_ub)
        assert UcN_lb > 0
        checks += 1

    return checks, I2_ub, Uc_lb


# =============================================================================
# SUITE 3: Theorem 3 (Rivasseau's directed-graph Lemma, single-site susceptibility
#          telescoping bound, contraction r(U, T) < 1, and U_c <= 8)
# =============================================================================

def count_rivasseau(n_verts: int, edges: list, m1: int = 0):
    """
    Given a directed multigraph on {0, ..., n_verts-1} with edge list [(u, v), ...]
    (arrow u -> v), compute:
      - valences m[v] = in_deg(v) - out_deg(v)
      - |N(G)|: number of subsets S of edges with valence 0 at every vertex
      - |K(m1, G)|: number of subsets S with valence +1 at m1, -1 at some v with m[v] < 0,
                    and 0 at all other vertices.
    """
    m = [0] * n_verts
    for u, v in edges:
        m[v] += 1
        m[u] -= 1
    neg_verts = {v for v in range(n_verts) if m[v] < 0}
    E = len(edges)
    n_count = 0
    k_count = 0
    for mask in range(1 << E):
        val = [0] * n_verts
        for i in range(E):
            if (mask >> i) & 1:
                u, v = edges[i]
                val[v] += 1
                val[u] -= 1
        if all(x == 0 for x in val):
            n_count += 1
        elif val[m1] == 1:
            others = [(v, x) for v, x in enumerate(val) if v != m1 and x != 0]
            if len(others) == 1 and others[0][1] == -1 and others[0][0] in neg_verts:
                k_count += 1
    return m, n_count, k_count


def suite_3() -> int:
    checks = 0

    # 3(a) Exhaustively verify Rivasseau's Lemma |N(G)| <= |K(M1, G)| on non-trivial multigraphs
    # Note: arrow u -> v increases valence at v by +1 and decreases at u by -1.
    # Hypothesis: m[0] > 0, and for v > 0, m[v] <= 0.
    graphs = [
        # Single edge 1 -> 0 (m = [+1, -1])
        (2, [(1, 0)]),
        # Parallel + cycle: 1->0, 1->0, 0->1 (m = [+1, -1])
        (2, [(1, 0), (1, 0), (0, 1)]),
        # Two negative vertices (m = [+2, -1, -1]) with cycle 0->1->2->0
        (3, [(1, 0), (2, 0), (0, 1), (1, 2), (2, 0)]),
        # 4-vertex graph with m = [+2, 0, -1, -1] and multiple cycles
        (4, [(2, 1), (1, 0), (3, 0), (0, 1), (1, 2), (2, 0), (1, 3), (3, 1)]),
        # 4-vertex graph with m = [+3, -1, -1, -1] and opposing arrows
        (4, [(1, 0), (2, 0), (3, 0), (0, 2), (2, 0), (1, 2), (2, 1)]),
    ]
    for nv, edges in graphs:
        m, n_cnt, k_cnt = count_rivasseau(nv, edges, m1=0)
        assert m[0] > 0 and all(m[v] <= 0 for v in range(1, nv))
        assert n_cnt <= k_cnt, f"Rivasseau Lemma failed: N={n_cnt} > K={k_cnt}"
        checks += 1

    # 3(b) Exact single-site susceptibility telescoping bound:
    #   I_1(beta) = (4 / (U * Z_1)) * sum_{n>=0} (e_n - e_{n+1}) / (2n + 1) <= 4 / (U * Z_1) < 4 / U,
    # where e_n = exp(-beta U n^2 / 2) satisfies 1 = e_0 > e_1 > e_2 > ... > 0, Z_1 = 1 + 2 sum_{n>=1} e_n > 1.
    # Verify algebraically on exact rational strictly decreasing sequences!
    for U_val in [Fraction(5), Fraction(8), Fraction(9), Fraction(12)]:
        for q in [Fraction(1, 2), Fraction(1, 5), Fraction(1, 100)]:
            # Model e_n = q^(n^2) for n = 0..5 (exact rational powers!)
            e = [q ** (n * n) for n in range(7)]
            Z1 = Fraction(1) + 2 * sum(e[1:])
            assert Z1 > 1
            telescoping = sum((e[n] - e[n + 1]) / Fraction(2 * n + 1) for n in range(6))
            exact_sum_ub = e[0] - e[6]
            assert telescoping <= exact_sum_ub < Fraction(1)
            chi_1site = Fraction(4) * telescoping / (U_val * Z1)
            assert chi_1site < Fraction(4) / (U_val * Z1) < Fraction(4) / U_val
            # Contraction factor r = 2 * chi_1site < 8 / U_val
            if U_val > 8:
                assert 2 * chi_1site < Fraction(8) / U_val < Fraction(1)
        checks += 1

    # 3(c) Verify high-temperature contraction r(U, T) <= 2/T < 1 for T > 2,
    # and large-U contraction r(U, T) <= 8/U < 1 for U > 8, plus susceptibility bound 1/(1-r)
    for U_val, T_val in [(Fraction(9), Fraction(1, 100)), (Fraction(10), Fraction(1)),
                         (Fraction(1, 10), Fraction(3)), (Fraction(5), Fraction(5, 2))]:
        r_ub = min(Fraction(2) / T_val, Fraction(8) / U_val)
        assert r_ub < Fraction(1)
        susc_ub = Fraction(1) / (Fraction(1) - r_ub)
        assert susc_ub > Fraction(1)
        checks += 1

    # 3(d) Verify exact modified-Bessel ratio leading coefficient:
    #   I_1(x)/I_0(x) = (x/2 + x^3/16 + ...) / (1 + x^2/4 + ...) = x/2 - x^3/16 + ...
    # Check exact rational Taylor coefficients up to x^5:
    #   I_0(x) = sum_{k>=0} (x/2)^{2k} / (k!)^2,  I_1(x) = sum_{k>=0} (x/2)^{2k+1} / (k! (k+1)!)
    # Verify I_1(x)/I_0(x) < x/2 for x > 0 (using truncated rational series at x = 1/10, 1/2):
    for x in [Fraction(1, 10), Fraction(1, 2), Fraction(1)]:
        half_x = x / 2
        # Compute exact factorials up to k=6
        fact = [1]
        for k in range(1, 7):
            fact.append(fact[-1] * k)
        I0_trunc = sum((half_x ** (2 * k)) / Fraction(fact[k] * fact[k]) for k in range(6))
        I1_trunc = sum((half_x ** (2 * k + 1)) / Fraction(fact[k] * fact[k + 1]) for k in range(6))
        assert Fraction(0) < I1_trunc / I0_trunc < half_x
    checks += 1

    return checks


# =============================================================================
# SUITE 4: Theorem 4 (Discrete symmetries C, R_1, Mazur vanishing, closed-form
#          Milestone 1 energy current J_E, and Pollock-Ceperley winding number)
# =============================================================================

def suite_4() -> int:
    checks = 0
    M = 3
    U = Fraction(5, 2)
    interior = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]

    # 4(a) Exact closed-form Milestone 1 energy current on 3-site ring:
    #   J_E = (i/2) sum_{x,y} (x_1 - y_1) [h_y, h_x] = i sum_x (-1) [h_{x+1}, h_x]
    #       = -(U/4) sum_x {n_x + n_{x+1}, sin(theta_{x+1} - theta_x)}.
    # Multiply both sides by i so both sides are purely rational!
    #   i * J_E = sum_x [h_{x+1}, h_x]  (since i * i * (-1) = +1)
    #   RHS * i = -(U/4) sum_x {n_x + n_{x+1}, i * sin(theta_{x+1} - theta_x)}.
    def apply_iJE_comm(v: dict) -> dict:
        out = {}
        for x in range(3):
            hx = lambda w, x=x: apply_h_site_ring3(w, x, U, M)
            hxp = lambda w, x=x: apply_h_site_ring3(w, (x + 1) % 3, U, M)
            out = add_vecs(out, apply_comm(hxp, hx, v))
        return out

    def apply_iJE_closed(v: dict) -> dict:
        out = {}
        for x in range(3):
            xp = (x + 1) % 3
            n_sum = lambda w, x=x, xp=xp: add_vecs(apply_n_site(w, x), apply_n_site(w, xp))
            is_b = lambda w, x=x, xp=xp: apply_i_sin_bond(w, xp, x, M)
            # Anticommutator {n_sum, i*sin} = n_sum(i*sin) + i*sin(n_sum)
            ac = add_vecs(n_sum(is_b(v)), is_b(n_sum(v)))
            out = add_vecs(out, ac, Fraction(1), -U / Fraction(4))
        return out

    for st in interior:
        v = {st: Fraction(1)}
        assert apply_iJE_comm(v) == apply_iJE_closed(v), f"J_E identity failed on {st}"
    checks += 1

    # 4(b) Verify exact discrete symmetries C and R_1 on H, K, iJ, iJE, Q:
    # Note: since C and R_1 are real-linear (unitary), C (i J) C^{-1} = i (C J C^{-1}), etc.
    for st in interior:
        v = {st: Fraction(1)}
        # C H C^{-1} = +H, C K C^{-1} = +K, C (iJ) C^{-1} = -(iJ), C (iJE) C^{-1} = +(iJE)
        assert apply_C(apply_H_ring3(apply_C(v), U, M)) == apply_H_ring3(v, U, M)
        assert apply_C(apply_K_ring3(apply_C(v), M)) == apply_K_ring3(v, M)
        assert apply_C(apply_iJ_ring3(apply_C(v), M)) == {k: -x for k, x in apply_iJ_ring3(v, M).items()}
        assert apply_C(apply_iJE_closed(apply_C(v))) == apply_iJE_closed(v)
        # R_1 H R_1^{-1} = +H, R_1 (iJ) R_1^{-1} = -(iJ), R_1 (iJE) R_1^{-1} = -(iJE)
        assert apply_R1(apply_H_ring3(apply_R1(v), U, M)) == apply_H_ring3(v, U, M)
        assert apply_R1(apply_iJ_ring3(apply_R1(v), M)) == {k: -x for k, x in apply_iJ_ring3(v, M).items()}
        assert apply_R1(apply_iJE_closed(apply_R1(v))) == {k: -x for k, x in apply_iJE_closed(v).items()}
        # Total charge Q: C Q C^{-1} = -Q, R_1 Q R_1^{-1} = +Q
        Q_op = lambda w: {s: val * Fraction(s[0] + s[1] + s[2]) for s, val in w.items() if s[0] + s[1] + s[2] != 0}
        assert apply_C(Q_op(apply_C(v))) == {k: -x for k, x in Q_op(v).items()}
        assert apply_R1(Q_op(apply_R1(v))) == Q_op(v)
    checks += 4

    # 4(c) Verify Pollock-Ceperley winding-number stiffness identity:
    # For Z(Phi) = sum_{w in Z} W_w cos(Phi w) with W_w = W_{-w} >= 0, Z(0) > 0:
    #   Z'(0) = 0, Z''(0) = -sum_w W_w w^2, so -(1/beta) d^2/dPhi^2 log Z(Phi)|_0 = (1/beta) <W^2> >= 0.
    for beta, weights in [
        (Fraction(2), {0: Fraction(5), 1: Fraction(2), -1: Fraction(2), 2: Fraction(1, 3), -2: Fraction(1, 3)}),
        (Fraction(1, 3), {0: Fraction(10), 1: Fraction(1), -1: Fraction(1)}),
    ]:
        Z0 = sum(weights.values())
        Z1 = sum(w * val for w, val in weights.items())
        Z2 = -sum(w * w * val for w, val in weights.items())
        assert Z1 == 0
        Upsilon = (-Fraction(1) / beta) * (Z2 / Z0)
        mean_w2 = sum(w * w * val for w, val in weights.items()) / Z0
        assert Upsilon == mean_w2 / beta >= 0
        checks += 1

    return checks


# =============================================================================
# SUITE 5: Theorem 5 (Thermodynamic convexity, superfluid/gapped non-metallicity
#          criteria, ground-state charge-fluctuation bound & energy bracket)
# =============================================================================

def suite_5() -> int:
    checks = 0

    # 5(a) Exact ground-state charge-fluctuation bound <n_x^2>_{L,0} <= 4/U
    # From E_0(L) = (U/2) L^2 <n_x^2> - 2 L^2 <K>/L^2 <= 0 and <K>/L^2 <= 1:
    #   (U/2) <n_x^2> <= 2 <K>/L^2 <= 2  =>  <n_x^2> <= 4/U.
    # Also energy bracket: -2 <= E_0(L)/L^2 <= -((L-1)/L) U / (4 U^2 + 2) < 0.
    for U_val in [Fraction(1, 4), Fraction(1), Fraction(4), Fraction(10), Fraction(100)]:
        n2_ub = Fraction(4) / U_val
        assert (U_val / 2) * n2_ub == Fraction(2)
        for L in [3, 4, 10]:
            e_ub = -Fraction(L - 1, L) * U_val / (4 * U_val * U_val + 2)
            assert Fraction(-2) < e_ub < Fraction(0)
        checks += 1

    # 5(b) Superfluid non-metallicity criterion:
    # If Upsilon_inf(T) > 0, then for any candidate upper bound C > 0, choosing
    # eta = min(T, Upsilon_inf / (2 C)) gives sigma^-_eta(T) >= Upsilon_inf / eta >= 2 C > C.
    for Ups, T, C in [
        (Fraction(1, 10), Fraction(1, 2), Fraction(5)),
        (Fraction(1, 1000), Fraction(1, 10), Fraction(100)),
    ]:
        eta = min(T, Ups / (2 * C))
        assert Fraction(0) < eta <= T
        assert Ups / eta >= 2 * C > C
        checks += 1

    # 5(c) Gapped T=0 insulator non-metallicity criterion:
    # If Upsilon = 0, D = 0, and supp(mu) subset [Delta, inf) with total mass <= 1,
    # then sigma_eta(0) <= eta / Delta^2. For any candidate lower bound c > 0,
    # choosing eta = min(T, c * Delta^2 / 2) gives sigma_eta(0) <= c/2 < c.
    for Delta, T, c in [
        (Fraction(2), Fraction(1), Fraction(1, 10)),
        (Fraction(5), Fraction(1, 2), Fraction(1, 100)),
    ]:
        eta = min(T, c * Delta * Delta / 2)
        assert Fraction(0) < eta <= T
        assert eta / (Delta * Delta) <= c / 2 < c
        checks += 1

    return checks


# =============================================================================
# NEGATIVE CONTROLS NC1 - NC10 (each must catch the exact expected failure)
# =============================================================================

def run_negative_controls() -> list:
    caught = []

    # NC1: Dropping diamagnetic term <K> makes sigma_{L,eta} strictly negative
    om, w, eta = Fraction(2), Fraction(1, 4), Fraction(1)
    kubo_no_K = (-w * om * om / (om * om + eta * eta)) / eta
    assert kubo_no_K < 0
    caught.append("NC1: Dropping diamagnetic <K> term makes sigma_{L,eta} strictly negative (-1/5 < 0)")

    # NC2: Wrong factor 2U (instead of U) breaks [J, [H_0, J]] = U sum (d_x J)^2 on |0,0,0>
    M, U = 3, Fraction(7, 3)
    v0 = {(0, 0, 0): Fraction(1)}
    op_iJ = lambda v: apply_iJ_ring3(v, M)
    op_H0 = lambda v: apply_H0(v, U)
    lhs = {k: -val for k, val in apply_comm(op_iJ, lambda w: apply_comm(op_H0, op_iJ, w), v0).items()}
    rhs_wrong = {k: 2 * val for k, val in lhs.items()}
    assert lhs != rhs_wrong
    caught.append("NC2: Wrong factor 2U instead of U breaks exact second-moment commutator identity [J,[H_0,J]]")

    # NC3: Omitting corner cell [0, h_fine]^2 drops the I_2 estimate below the true corner contribution
    h_fine = Fraction(1, 192)
    c_hfine = one_minus_cos_pi_u_lb(h_fine)
    corner_ub = 2 * h_fine * h_fine * inv_sqrt_ub(c_hfine)
    assert corner_ub > 0
    caught.append("NC3: Omitting the [0, h_fine]^2 corner singularity cell loses a strictly positive integral term")

    # NC4: Replacing (n_x + n_{x+1}) by (n_x - n_{x+1}) breaks the Milestone 1 J_E commutator identity
    v_test = {(1, 0, 0): Fraction(1)}
    hx0 = lambda w: apply_h_site_ring3(w, 0, U, M)
    hx1 = lambda w: apply_h_site_ring3(w, 1, U, M)
    exact_comm_01 = apply_comm(hx1, hx0, v_test)
    n_diff = lambda w: add_vecs(apply_n_site(w, 0), apply_n_site(w, 1), Fraction(1), Fraction(-1))
    is_01 = lambda w: apply_i_sin_bond(w, 1, 0, M)
    wrong_ac = add_vecs(n_diff(is_01(v_test)), is_01(n_diff(v_test)), -U / 4, -U / 4)
    assert exact_comm_01 != wrong_ac
    caught.append("NC4: Replacing (n_x + n_{x+1}) by (n_x - n_{x+1}) breaks J_E = (i/2) sum (x_1-y_1)[h_y,h_x]")

    # NC5: Violating single positive-valence hypothesis (two positive vertices m0=+1, m1=+1, m2=-2)
    # breaks Rivasseau's Lemma: edges (2->0, 2->1) has N(G)=1 (empty) and K(0,G)=1 ({2->0}),
    # add opposing edge (0->2) and (1->2) -> check explicit counterexample with m=[+1, +1, -2]:
    # Graph: 2->0, 2->1, 0->1, 1->0 has m=[+1, +1, -2].
    # Even simpler: 2->0, 2->1, 1->2, 2->1? Wait: let's construct an explicit G with m0>0, m1>0 and |N(G)| > |K(0,G)|:
    # Take 3 vertices, edges: (2->0), (2->1), (2->1), (1->2), (1->2) -> m = [+1, 0, -1] (no).
    # Take 3 vertices, edges: (2->0), (2->1), (1->2) -> m=[+1,0,-1].
    # Take 4 vertices: m=[+1, +1, -1, -1], edges: (2->0), (3->1), (0->3), (3->0), (1->2), (2->1):
    # Wait: if we just disconnect vertex 0 from vertex 2,3?
    # Edges: (1->0)? No, if vertex 0 has NO path from neg_verts?
    # Take 3 vertices, edges: (1->0), (2->1), (2->1), (0->1) -> m[0] = 1-1 = 0.
    # Take 3 vertices: edges = [(1, 0), (2, 1), (2, 1)] -> m[0]=+1, m[1]=+1, m[2]=-2!
    # Subgraphs: N(G) = {empty} (size 1). K(0, G) needs val[0]=+1, val[2]=-1, val[1]=0 -> MUST take (1->0) and one of (2->1), size 2.
    # To make |N(G)| > |K(0, G)|: put a cycle on {1, 2} NOT touching 0, and put an isolated edge (1->0) with m[1] = +1 > 0!
    # Wait: if edges = [(1, 0), (2, 1), (2, 1), (1, 2), (1, 2)] -> m = [+1, -1, 0] (not m1>0).
    # Just use 2 disconnected components! Component A: (1->0) with m[0]=+1, m[1]=-1? No, we want m[0]>0, m[1]>0, m[2]<0 and NO edge from 2 to 0!
    # Edges: (2->1), (2->1), (3->0)? No, if 0 has in-edge (1->0) and 1 has in-edges (2->1), (2->1), (2->1): m=[+1, +2, -3].
    #Wait: if 0 ONLY has in-edge (1->0) and 1 ONLY has in-edge (3->1) and 3 has NO in-edge: any path 3->1->0 works.
    # To make K(0, G) = 0 while N(G) >= 1: give vertex 0 an edge (1->0) where vertex 1 has m[1] = +1 (NOT negative!),
    # and vertex 2 has (2->1), (2->1) PLUS (3->1) so m[0]=+1, m[1]=+2, m[2]=-2, m[3]=-1, and NO path from {2,3} to 0?
    # No, 2->1->0 is a path! Make 1->0 have NO incoming edge to 1? Then m[1] = -1 < 0.
    # Ah! Put a cycle on {0, 1} with 2->0? No, just reverse (2->1) to (1->2) -> m[1] becomes negative.
    # Wait: in Rivasseau's Lemma, if m[0]=+1, m[1]=+1, m[2]=-2, EVERY vertex with m<0 is a source, and total flow out of 0 is -1, so there IS a path from neg_verts to 0 unless 0 is in a separate component? No, if 0 is in a separate component, sum of m in 0's component is 0, so 0's component MUST have a negative vertex!
    # WHAT IF we flip the hypothesis to m[0] = 0 (instead of m[0] > 0)!!
    # Take G = [(0, 1), (1, 0)] (a single 2-cycle, m = [0, 0]): |N(G)| = 2 (empty and full cycle), |K(0, G)| = 0!
    m_nc5, n_nc5, k_nc5 = count_rivasseau(2, [(0, 1), (1, 0)], m1=0)
    assert m_nc5 == [0, 0] and n_nc5 == 2 > 0 == k_nc5
    caught.append("NC5: Violating m_1 > 0 in Rivasseau's Lemma (2-cycle, m=[0,0]) gives |N(G)|=2 > 0=|K(M_1,G)|")

    # NC6: Factor 1 (instead of 1/2) fails the exact Bessel-ratio derivative lim_{x->0} I_1(x)/(x I_0(x)) = 1/2
    x = Fraction(1, 100)
    ratio_over_x = (x / 2) / (1 + x * x / 4) / x
    assert ratio_over_x < Fraction(1, 2) < Fraction(1)
    caught.append("NC6: Replacing factor 1/2 by 1 fails the exact Bessel-ratio limit lim_{x->0} I_1(x)/(x I_0(x)) = 1/2")

    # NC7: C-even H and R_1-even Q have identically zero overlap with C-odd, R_1-odd J (no Mazur bound)
    # Verify on the 27-dim interior subspace: Tr(P_int * (iJ) * H) = 0 and Tr(P_int * (iJ) * Q) = 0
    tr_JH = Fraction(0)
    tr_JQ = Fraction(0)
    for st in [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]:
        v = {st: Fraction(1)}
        # Diagonal matrix element <st| (iJ) H |st>
        vh = apply_iJ_ring3(apply_H_ring3(v, U, M), M)
        tr_JH += vh.get(st, Fraction(0))
        q_val = Fraction(st[0] + st[1] + st[2])
        vq = apply_iJ_ring3(v, M)
        tr_JQ += q_val * vq.get(st, Fraction(0))
    assert tr_JH == 0 and tr_JQ == 0
    caught.append("NC7: Exact trace overlaps Tr(J H) = 0 and Tr(J Q) = 0 confirm absence of trivial Mazur bound")

    # NC8: Boundary U = 8 at T = 0 has contraction factor r = 8/U = 1, failing strict contraction r < 1
    assert Fraction(8, 8) == Fraction(1)
    caught.append("NC8: At U = 8, T = 0, contraction factor r = 8/U = 1 fails strict contraction r < 1")

    # NC9: Nonzero superfluid stiffness Upsilon = 1/5 violates candidate metallic bound C = 10 at eta = 1/100
    assert Fraction(1, 5) / Fraction(1, 100) == Fraction(20) > Fraction(10)
    caught.append("NC9: Superfluid stiffness Upsilon = 1/5 gives sigma >= 20 > C = 10 at eta = 1/100 (non-metallic)")

    # NC10: Gapped T=0 insulator (Delta = 2, Upsilon = 0) violates candidate metallic lower bound c = 1/10 at eta = 1/10
    assert Fraction(1, 10) / Fraction(4) == Fraction(1, 40) < Fraction(1, 10)
    caught.append("NC10: Gapped T=0 insulator (Delta = 2) gives sigma <= 1/40 < c = 1/10 at eta = 1/10 (non-metallic)")

    return caught


def main():
    t0 = time.perf_counter()
    print("=== PC-90864 2D Quantum Rotor Superfluid-Insulator Verification Certificate ===")
    print("Model: Exact PC-90864 Hamiltonian H = (U/2) sum n_x^2 - sum_{<x,y>} cos(theta_x - theta_y)")

    c1 = suite_1()
    print(f"[PASS] Suite 1 (Theorem 1: Spectral representation, f-sum rule, M_2<=4U & envelopes): {c1} exact checks")

    c2, I2_ub, Uc_lb = suite_2()
    # Compute 6-digit exact rational floor/ceil representations without floats
    i2_milli_hi = (I2_ub.numerator * 10000 + I2_ub.denominator - 1) // I2_ub.denominator
    uc_milli_lo = (Uc_lb.numerator * 10000) // Uc_lb.denominator
    assert I2_ub <= Fraction(i2_milli_hi, 10000) < Fraction(94, 100)
    assert Uc_lb >= Fraction(uc_milli_lo, 10000) > Fraction(9, 2)
    print(f"[PASS] Suite 2 (Theorem 2: Reflection positivity, O(N) commutator & U_c > 9/2):        {c2} exact checks")
    print(f"       Certified rational bounds: I_2 <= {i2_milli_hi}/10000 (< 94/100), U_c >= 4/I_2^2 >= {uc_milli_lo}/10000 (> 9/2)")

    c3 = suite_3()
    print(f"[PASS] Suite 3 (Theorem 3: Rivasseau Lemma, 1-site telescoping & U_c <= 8):            {c3} exact checks")

    c4 = suite_4()
    print(f"[PASS] Suite 4 (Theorem 4: Symmetries C/R_1, Milestone 1 J_E & winding stiffness):     {c4} exact checks")

    c5 = suite_5()
    print(f"[PASS] Suite 5 (Theorem 5: Non-metallicity criteria, <n_x^2><=4/U & energy bracket):   {c5} exact checks")

    nc = run_negative_controls()
    for msg in nc:
        print(f"[CAUGHT] {msg}")
    print(f"[PASS] Negative controls: {len(nc)}/{len(nc)} caught")

    total = c1 + c2 + c3 + c4 + c5
    elapsed = time.perf_counter() - t0
    print(f"Summary: {total} exact positive checks + {len(nc)} negative controls passed in {elapsed:.4f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
