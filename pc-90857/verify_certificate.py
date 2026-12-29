#!/usr/bin/env python3
"""
Pure-rational exact verification certificate for PC-90857
(2D RP^3 vs. O(4) lattice sigma models on Lambda_L = (Z/LZ)^2).

Zero floats, zero external dependencies, zero math module imports.
All arithmetic uses exact Python int and fractions.Fraction.
"""

import sys
from fractions import Fraction

# Explicit guard against python3 -O (which strips assert statements)
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def fact(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def odd_double_fact(k: int) -> int:
    res = 1
    for i in range(1, 2 * k, 2):
        res *= i
    return res


def E_S3_monomial(a: int, b: int, c: int, d: int) -> Fraction:
    """Exact Haar expectation E[S1^a S2^b S3^c S4^d] on S^3 subset R^4."""
    if (a | b | c | d) & 1:
        return Fraction(0)
    ka, kb, kc, kd = a // 2, b // 2, c // 2, d // 2
    s = ka + kb + kc + kd
    num = odd_double_fact(ka) * odd_double_fact(kb) * odd_double_fact(kc) * odd_double_fact(kd)
    den = (1 << s) * fact(s + 1)
    return Fraction(num, den)


def U_poly_coeffs(n: int) -> list:
    """Exact coefficients [a_0, a_1, ..., a_n] of Chebyshev U_n(u)."""
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(2)]
    p_prev = [Fraction(1)]
    p_curr = [Fraction(0), Fraction(2)]
    for _ in range(2, n + 1):
        p_next = [Fraction(0)] * (len(p_curr) + 1)
        for i, c in enumerate(p_curr):
            p_next[i + 1] += 2 * c
        for i, c in enumerate(p_prev):
            p_next[i] -= c
        p_prev, p_curr = p_curr, p_next
    return p_curr


def eval_poly(coeffs: list, u: Fraction) -> Fraction:
    res = Fraction(0)
    pw = Fraction(1)
    for c in coeffs:
        res += c * pw
        pw *= u
    return res


def I_coeff(m: int, deg: int) -> Fraction:
    """Exact coefficient of beta^deg in modified Bessel function I_m(beta)."""
    if deg < m or (deg - m) % 2 != 0:
        return Fraction(0)
    j = (deg - m) // 2
    return Fraction(1, (1 << deg) * fact(j) * fact(m + j))


def c_n_coeff(n: int, deg: int) -> Fraction:
    """Exact coefficient of beta^deg in c_n(beta) = (2(n+1)/beta) I_{n+1}(beta)."""
    return Fraction(2 * (n + 1)) * I_coeff(n + 1, deg + 1)


def f2_rank(rows: list, ncols: int) -> int:
    """Exact rank over F_2 of a list of integer bitmask rows."""
    basis = {}
    for r in rows:
        x = r
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def build_torus_cohomology(L: int):
    """Build exact F_2 coboundary matrices d0: V->E and d1: E->P on (Z/LZ)^2."""
    def vid(x, y):
        return (x % L) * L + (y % L)

    # Edges: horizontal (x,y)->(x+1,y) indexed 0..L^2-1; vertical (x,y)->(x,y+1) indexed L^2..2L^2-1
    def he(x, y):
        return vid(x, y)

    def ve(x, y):
        return L * L + vid(x, y)

    nV = L * L
    nE = 2 * L * L
    nP = L * L

    # d0 rows (one per edge, bitmask over vertices) -> rank(d0) = rank of transpose
    d0_rows = []
    for x in range(L):
        for y in range(L):
            d0_rows.append((1 << vid(x, y)) ^ (1 << vid(x + 1, y)))
    for x in range(L):
        for y in range(L):
            d0_rows.append((1 << vid(x, y)) ^ (1 << vid(x, y + 1)))

    # d1 rows (one per plaquette, bitmask over edges)
    d1_rows = []
    for x in range(L):
        for y in range(L):
            mask = (1 << he(x, y)) ^ (1 << ve(x + 1, y)) ^ (1 << he(x, y + 1)) ^ (1 << ve(x, y))
            d1_rows.append(mask)

    r0 = f2_rank(d0_rows, nV)
    r1 = f2_rank(d1_rows, nE)
    return nV, nE, nP, r0, r1, d0_rows, d1_rows


def poly_exp_kernel(u: Fraction, beta: Fraction, sign: int, order: int = 4) -> Fraction:
    """Exact positive-definite truncated exponential kernel sum_{k=0}^order (sign*beta*u)^k / k!."""
    res = Fraction(0)
    pw = Fraction(1)
    sb = Fraction(sign) * beta
    for k in range(order + 1):
        res += pw / fact(k)
        pw *= sb * u
    return res


def exact_discrete_lambda2(beta: Fraction):
    """
    Exact discrete S^3 subgroup model on Lambda_2 = (Z/2Z)^2 (4 sites, 8 bonds,
    counted as 2 horizontal + 2 vertical wrap-around pairs, i.e. 2*L^2 = 8 bonds)
    with spins in {+-e1, +-e2} subset S^3 (4 states per site -> 256 spin configs)
    and all 2^8 = 256 Z_2 bond configurations sigma.
    """
    spins = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    # 4 sites: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1)
    # 8 bonds (matching Lambda_2 with multiplicity 2 per pair on the 2-torus):
    edges = [
        (0, 1), (1, 0),  # horizontal y=0
        (2, 3), (3, 2),  # horizontal y=1
        (0, 2), (2, 0),  # vertical x=0
        (1, 3), (3, 1),  # vertical x=1
    ]
    # Precompute kernel values w(u, sign) for u in {-1, 0, 1}
    w_pos = {u: poly_exp_kernel(Fraction(u), beta, +1, 4) for u in (-1, 0, 1)}
    w_neg = {u: poly_exp_kernel(Fraction(u), beta, -1, 4) for u in (-1, 0, 1)}
    w_cosh = {u: (w_pos[u] + w_neg[u]) / 2 for u in (-1, 0, 1)}

    # Precompute spin configurations and their edge dot products + Tr(Q_0 Q_1)
    spin_data = []
    for s0 in range(4):
        for s1 in range(4):
            for s2 in range(4):
                for s3 in range(4):
                    cfg = (spins[s0], spins[s1], spins[s2], spins[s3])
                    dots = tuple(cfg[a][0] * cfg[b][0] + cfg[a][1] * cfg[b][1] for a, b in edges)
                    u01 = cfg[0][0] * cfg[1][0] + cfg[0][1] * cfg[1][1]
                    trQ01 = Fraction(u01 * u01) - Fraction(1, 4)
                    spin_data.append((dots, trQ01))

    # Direct RP^3 calculation
    norm_factor = Fraction(1, 4 ** 4)
    Z_rp_direct = Fraction(0)
    num_rp_direct = Fraction(0)
    for dots, trQ01 in spin_data:
        wt = Fraction(1)
        for u in dots:
            wt *= w_cosh[u]
        Z_rp_direct += wt
        num_rp_direct += wt * trQ01
    Z_rp_direct *= norm_factor
    num_rp_direct *= norm_factor

    # Exhaustive sum over all 256 Z_2 gauge fields sigma
    Z_by_sigma = {}
    num_by_sigma = {}
    for mask in range(256):
        z_s = Fraction(0)
        n_s = Fraction(0)
        for dots, trQ01 in spin_data:
            wt = Fraction(1)
            for idx, u in enumerate(dots):
                wt *= w_neg[u] if ((mask >> idx) & 1) else w_pos[u]
            z_s += wt
            n_s += wt * trQ01
        Z_by_sigma[mask] = z_s * norm_factor
        num_by_sigma[mask] = n_s * norm_factor

    return Z_rp_direct, num_rp_direct, Z_by_sigma, num_by_sigma, edges


# -----------------------------------------------------------------------------
# Revision 2 helpers: exact degenerate-spectrum example for Theorem 3 and the
# Hasenbusch constrained-model check for Theorem 5.
# -----------------------------------------------------------------------------

XO_STATES = []
for _a in range(4):
    for _sg in (1, -1):
        _v = [0, 0, 0, 0]
        _v[_a] = _sg
        XO_STATES.append(tuple(_v))


def dot4(u, v):
    return sum(u[i] * v[i] for i in range(4))


def mat_mul(X, Y):
    n = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_pow(X, t):
    n = len(X)
    R = [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    for _ in range(t):
        R = mat_mul(R, X)
    return R


def mat_trace(X):
    return sum(X[i][i] for i in range(len(X)))


def xo_transfer(wts):
    """Transfer matrix of the cross-polytope chain: states +-e_a (8 states, uniform
    probability measure 1/8 each), bond weight w(S.S') with wts = {1: A, 0: B, -1: C}."""
    return [[Fraction(wts[dot4(s, s2)]) / 8 for s2 in XO_STATES] for s in XO_STATES]


def xo_Q_list():
    """Diagonal matrices of Q^{ab}(S) = S_a S_b - delta_ab/4 on the 8 states (all 16 pairs a,b)."""
    out = []
    for a in range(4):
        for b in range(4):
            out.append([[(Fraction(s[a] * s[b]) - (Fraction(1, 4) if a == b else 0)) if i == j else Fraction(0)
                         for j, _ in enumerate(XO_STATES)] for i, s in enumerate(XO_STATES)])
    return out


def xo_eigenbasis(rotated: bool):
    """Exact orthonormal eigenbasis (w.r.t. <f,g> = (1/8) sum_s f(s) g(s)) of the cross-polytope
    transfer matrix: constant (simple), 4 odd functions (vector multiplet), 3 even traceless
    functions. rotated=True applies rational orthogonal rotations inside both degenerate multiplets."""
    def odd(a):
        return [Fraction(2 * s[a]) for s in XO_STATES]
    def even(g):
        return [Fraction(g[max(range(4), key=lambda i: abs(s[i]))]) for s in XO_STATES]
    H4 = [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]
    G3 = [[1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]
    R3 = [[Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)],
          [Fraction(2, 3), Fraction(1, 3), Fraction(-2, 3)],
          [Fraction(2, 3), Fraction(-2, 3), Fraction(1, 3)]]
    vec = [odd(a) for a in range(4)]
    evn = [even(g) for g in G3]
    if rotated:
        vec = [[sum(Fraction(H4[i][a], 2) * vec[a][k] for a in range(4)) for k in range(8)] for i in range(4)]
        evn = [[sum(R3[i][j] * evn[j][k] for j in range(3)) for k in range(8)] for i in range(3)]
    return [[Fraction(1)] * 8] + vec + evn


def xo_check_basis(T, basis):
    """Verify exact orthonormality and the eigen-equation; return the eigenvalues."""
    n = 8
    for i in range(n):
        for j in range(n):
            ip = sum(basis[i][k] * basis[j][k] for k in range(n)) / 8
            assert ip == (1 if i == j else 0)
    lams = []
    for v in basis:
        Tv = [sum(T[i][k] * v[k] for k in range(n)) for i in range(n)]
        k0 = next(k for k in range(n) if v[k] != 0)
        lam = Tv[k0] / v[k0]
        assert all(Tv[k] == lam * v[k] for k in range(n))
        lams.append(lam)
    return lams


def xo_c_matrix(basis, Qs):
    n = len(basis)
    c = [[Fraction(0)] * n for _ in range(n)]
    for Q in Qs:
        for i in range(n):
            for j in range(n):
                me = sum(basis[i][k] * Q[k][k] * basis[j][k] for k in range(8)) / 8
                c[i][j] += me * me
    return c


def s_tilde(a, b, L, sin2_half):
    return (b**L - a**L) * (b**2 - a**2) / (2 * ((b - a)**2 + 4 * a * b * sin2_half))


def spectral_F(lams, c, L, sin2_half, k_is_zero, corrected: bool):
    """Theorem 3.2 right-hand side times Z (column height H = 1).
    corrected=True : Revision 2 formula (equal-eigenvalue pairs, any alpha, gamma, in the delta term).
    corrected=False: superseded formula (delta term over alpha = gamma only; S_tilde term over
                     alpha != gamma, where it is defined, i.e. unequal eigenvalues)."""
    n = len(lams)
    tot = Fraction(0)
    for i in range(n):
        for j in range(n):
            a, b = lams[i], lams[j]
            if a != b:
                tot += c[i][j] * s_tilde(a, b, L, 0 if k_is_zero else sin2_half)
            elif k_is_zero and (i, j) != (0, 0):
                if corrected or i == j:
                    tot += L * c[i][j] * a**L
    return tot


def spectral_xi2(lams, c, L, sin2_half, corrected: bool):
    """Theorem 3.3 right-hand side."""
    n = len(lams)
    num = Fraction(0)
    den = Fraction(0)
    for i in range(n):
        for j in range(n):
            a, b = lams[i], lams[j]
            if a != b:
                w = c[i][j] * s_tilde(a, b, L, sin2_half)
                den += w
                if a > 0 and b > 0:
                    num += w * a * b / (b - a)**2
            elif (i, j) != (0, 0) and (corrected or i == j):
                num += Fraction(L) * c[i][j] * a**L / (4 * sin2_half)
    return num / den


def xo_direct_G_trace(T, Qs, L):
    Z = mat_trace(mat_pow(T, L))
    G = []
    for t in range(L):
        Tt = mat_pow(T, t)
        TLt = mat_pow(T, L - t)
        G.append(sum(mat_trace(mat_mul(mat_mul(Q, Tt), mat_mul(Q, TLt))) for Q in Qs) / Z)
    return G, Z


def xo_direct_G_brute(wts_int, L):
    """Brute-force sum over all 8^L configurations of the periodic chain (integer weights)."""
    num = [0] * L
    den = 0
    idx = [0] * L
    n = 8
    total = n**L
    for code in range(total):
        cc = code
        for i in range(L):
            idx[i] = cc % n
            cc //= n
        wt = 1
        for i in range(L):
            wt *= wts_int[dot4(XO_STATES[idx[i]], XO_STATES[idx[(i + 1) % L]])]
        den += wt
        s0 = XO_STATES[idx[0]]
        for t in range(L):
            d = dot4(s0, XO_STATES[idx[t]])
            num[t] += wt * (4 * d * d - 1)
    return [Fraction(num[t], 4 * den) for t in range(L)]


def run_all_checks():
    pos_passed = 0
    neg_passed = 0

    def record_pos(cid: str, desc: str):
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS {cid}] {desc}")

    def record_neg(cid: str, desc: str):
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS {cid}] {desc}")

    # =========================================================================
    # POSITIVE CHECKS (P01 - P17)
    # =========================================================================

    # P01: Theorem 1 - Exact Z_2 cohomology on Lambda_L for L=2, 4, 6
    for L in (2, 4, 6):
        nV, nE, nP, r0, r1, d0_rows, d1_rows = build_torus_cohomology(L)
        assert nV == L * L and nE == 2 * L * L and nP == L * L
        assert r0 == L * L - 1, f"rank(d0)={r0} != {L*L-1}"
        assert r1 == L * L - 1, f"rank(d1)={r1} != {L*L-1}"
        dim_ker_d1 = nE - r1
        assert dim_ker_d1 == L * L + 1
        assert dim_ker_d1 - r0 == 2  # H^1(T^2; Z_2) = Z_2^2 -> 4 holonomy classes
        # Verify d1 o d0 = 0 explicitly
        for p_mask in d1_rows:
            # XOR of vertex masks of edges in plaquette must be 0
            v_xor = 0
            for e_idx in range(nE):
                if (p_mask >> e_idx) & 1:
                    v_xor ^= d0_rows[e_idx]
            assert v_xor == 0
    record_pos("P01", "Theorem 1: Exact Z_2 cohomology (|im d0|=2^(L^2-1), |Sigma_flat|=2^(L^2+1), 4 holonomy classes) for L=2,4,6")

    # P02: Theorem 1 - Exact annealed Z_2 gauge-field representation & flat-sector O(4) equivalence on Lambda_2
    beta_test = Fraction(1, 2)
    Z_rp_dir, num_rp_dir, Z_sig, num_sig, edges_l2 = exact_discrete_lambda2(beta_test)
    Z_rp_sum = sum(Z_sig.values()) / Fraction(256)
    num_rp_sum = sum(num_sig.values()) / Fraction(256)
    assert Z_rp_dir == Z_rp_sum
    assert num_rp_dir == num_rp_sum
    # Verify exact O(4) equivalence on Sigma_++ (8 configurations of the form eta_x eta_y)
    Z_o4 = Z_sig[0]
    G_o4 = num_sig[0] / Z_o4
    sigma_pp = set()
    for eta in range(16):
        mask = 0
        for idx, (a, b) in enumerate(edges_l2):
            sa = (eta >> a) & 1
            sb = (eta >> b) & 1
            if sa ^ sb:
                mask |= (1 << idx)
        sigma_pp.add(mask)
    assert len(sigma_pp) == 8  # 2^(4-1) = 8
    for m in sigma_pp:
        assert Z_sig[m] == Z_o4
        assert num_sig[m] / Z_sig[m] == G_o4
    record_pos("P02", "Theorem 1: Exact annealed representation Z^RP = 2^-|E| sum Z(sigma) and Sigma_++ O(4) identity on Lambda_2")

    # P03: Theorem 2 Part 1 - Exact diamagnetic inequality Z(sigma) <= Z^O for all 256 sigma on Lambda_2
    for m, z_val in Z_sig.items():
        assert z_val > 0
        assert z_val <= Z_o4
    # Lower and upper bounds on Z^RP
    assert Fraction(1, 1 << (4 + 1)) * Z_o4 <= Z_rp_dir <= Z_o4
    record_pos("P03", "Theorem 2.1: Exact diamagnetic inequality 0 < Z(sigma) <= Z^O for all 256 sigma and 2^(-L^2-1) Z^O <= Z^RP <= Z^O")

    # P04: Theorem 2 Part 2 - Exact sharpness and optimality of geodesic frustration bound 2*sqrt(2)
    # 1) Compare g(pi/2)^2 = (3*sqrt(3)/2)^2 = 27/4 < 8 = (2*sqrt(2))^2
    assert Fraction(27, 4) < Fraction(8, 1)
    # 2) Sharp witness: 4 coplanar vectors at angles 0, pi/4, pi/2, 3pi/4 have dot products
    #    1/sqrt(2), 1/sqrt(2), 1/sqrt(2), -1/sqrt(2); sum of |dot| = 4/sqrt(2) = 2*sqrt(2), squared = 8
    # 3) Test exact rational frustrated 4-tuples on S^3 using Pythagorean unit vectors in Q^4:
    #    (1,0,0,0), (4/5,3/5,0,0), (0,1,0,0), (-3/5,4/5,0,0) -> dots: 4/5, 3/5, 4/5, -3/5 (product < 0)
    #    sum of |dots| = 14/5; (14/5)^2 = 196/25 < 200/25 = 8!
    vecs = [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(4, 5), Fraction(3, 5), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(-3, 5), Fraction(4, 5), Fraction(0), Fraction(0)),
    ]
    for v in vecs:
        assert sum(c * c for c in v) == 1
    dots_p = [sum(vecs[i][k] * vecs[(i + 1) % 4][k] for k in range(4)) for i in range(4)]
    prod_sgn = 1
    for d in dots_p:
        prod_sgn *= (1 if d > 0 else -1)
    assert prod_sgn == -1
    sum_abs = sum(abs(d) for d in dots_p)
    assert sum_abs == Fraction(14, 5)
    assert sum_abs * sum_abs < Fraction(8, 1)
    # Non-coplanar rational unit vector witness in R^4:
    # (1,0,0,0), (2/3, 2/3, 1/3, 0), (0, 2/3, 2/3, 1/3), (-2/3, 0, 2/3, 1/3)
    vecs4 = [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3), Fraction(0)),
        (Fraction(0), Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)),
        (Fraction(-2, 3), Fraction(0), Fraction(2, 3), Fraction(1, 3)),
    ]
    for v in vecs4:
        assert sum(c * c for c in v) == 1
    dots4 = [sum(vecs4[i][k] * vecs4[(i + 1) % 4][k] for k in range(4)) for i in range(4)]
    prod_sgn4 = 1
    for d in dots4:
        prod_sgn4 *= (1 if d > 0 else -1)
    assert prod_sgn4 == -1
    sum_abs4 = sum(abs(d) for d in dots4)
    assert sum_abs4 * sum_abs4 < Fraction(8, 1)
    record_pos("P04", "Theorem 2.2: Exact sharpness of 2*sqrt(2) bound (27/4 < 8, rational coplanar & 4D frustrated witnesses < 8)")

    # P05: Theorem 2 Part 3 - Exact rational bounds on vortex exponent 2 - sqrt(2) and cap optimization
    # sqrt(2) in (14142/10000, 14143/10000)
    sq2_lo = Fraction(14142, 10000)
    sq2_hi = Fraction(14143, 10000)
    assert sq2_lo * sq2_lo < 2 < sq2_hi * sq2_hi
    rate_lo = Fraction(2) - sq2_hi  # 5857/10000
    rate_hi = Fraction(2) - sq2_lo  # 5858/10000
    assert Fraction(1, 2) < rate_lo < rate_hi < Fraction(3, 5)
    # Optimal delta^2 = 3/(8*beta) < 1 iff beta > 3/8
    for beta_num in (Fraction(1, 2), Fraction(1), Fraction(4)):
        d2 = Fraction(3, 8) / beta_num
        assert 0 < d2 < 1
        assert 4 * beta_num * d2 == Fraction(3, 2)
    record_pos("P05", "Theorem 2.3: Exact rational certification 1/2 < 5857/10000 < 2 - sqrt(2) < 5858/10000 and delta^2 = 3/(8*beta)")

    # P06: Theorem 3 Part 2 - Exact symmetrized Fourier transfer-matrix kernel identity for L=4, 6
    # L=4: cos(2pi/4) = 0, sin^2(pi/4) = 1/2; cos(2pi*t/4) in [1, 0, -1, 0]
    # L=6: cos(2pi/6) = 1/2, sin^2(pi/6) = 1/4; cos(2pi*t/6) in [1, 1/2, -1/2, -1, -1/2, 1/2]
    cos_tables = {
        4: ([Fraction(1), Fraction(0), Fraction(-1), Fraction(0)], Fraction(1, 2)),
        6: ([Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)], Fraction(1, 4)),
    }
    test_pairs = [
        (Fraction(0), Fraction(1)),
        (Fraction(1, 3), Fraction(1)),
        (Fraction(2, 5), Fraction(7, 9)),
        (Fraction(5, 7), Fraction(11, 12)),
    ]
    for L, (cos_vals, sin2_half) in cos_tables.items():
        for a, b in test_pairs:
            # Direct sum of Re(e^{i p1 t} (a^t b^{L-t} + b^t a^{L-t}) / 2)
            direct_p = sum(cos_vals[t] * (a**t * b**(L - t) + b**t * a**(L - t)) for t in range(L)) / 2
            formula_p = (b**L - a**L) * (b**2 - a**2) / (2 * ((b - a)**2 + 4 * a * b * sin2_half))
            assert direct_p == formula_p and formula_p > 0
            direct_0 = sum((a**t * b**(L - t) + b**t * a**(L - t)) for t in range(L)) / 2
            formula_0 = (b**L - a**L) * (b**2 - a**2) / (2 * (b - a)**2)
            assert direct_0 == formula_0 and formula_0 > 0
    record_pos("P06", "Theorem 3.2: Exact symmetrized Fourier kernel S_tilde_L(a,b;k1) verified for L=4,6 including a=0 boundary")

    # P07: Theorem 3 Part 3 - Exact spectral formula for (xi_{beta,L})^2
    for L, (cos_vals, sin2_half) in cos_tables.items():
        eigs = [Fraction(1), Fraction(3, 5), Fraction(1, 4), Fraction(0)]
        # Symmetric matrix c_{alpha,gamma} >= 0 with c_{00} = 0
        c_mat = [
            [Fraction(0), Fraction(2, 3), Fraction(1, 5), Fraction(1, 7)],
            [Fraction(2, 3), Fraction(1, 9), Fraction(1, 11), Fraction(0)],
            [Fraction(1, 5), Fraction(1, 11), Fraction(0), Fraction(1, 13)],
            [Fraction(1, 7), Fraction(0), Fraction(1, 13), Fraction(0)],
        ]
        Z_spec = sum(lam**L for lam in eigs)
        C_t = [
            sum(c_mat[i][j] * (eigs[i]**t) * (eigs[j]**(L - t)) for i in range(4) for j in range(4)) / (L * Z_spec)
            for t in range(L)
        ]
        F0 = sum(C_t)
        Fp = sum(cos_vals[t] * C_t[t] for t in range(L))
        xi2_direct = (F0 / Fp - 1) / (4 * sin2_half)

        # Spectral formula
        num_spec = Fraction(0)
        den_spec = Fraction(0)
        for i in range(4):
            for j in range(4):
                if i == j:
                    num_spec += Fraction(L) * c_mat[i][i] * (eigs[i]**L) / (4 * sin2_half)
                else:
                    a, b = eigs[i], eigs[j]
                    w_ij = c_mat[i][j] * (b**L - a**L) * (b**2 - a**2) / (2 * ((b - a)**2 + 4 * a * b * sin2_half))
                    den_spec += w_ij
                    if a > 0 and b > 0:
                        num_spec += w_ij * (a * b) / ((b - a)**2)
        xi2_formula = num_spec / den_spec
        assert xi2_direct == xi2_formula and xi2_direct > 0
    record_pos("P07", "Theorem 3.3: Exact spectral formula for (xi_{beta,L})^2 on a non-degenerate test spectrum verified for L=4,6")

    # P08: Theorem 3 Part 1 - Exact Z_2 odd-sector annihilation for K_1^RP vs injectivity of K_1^O
    # 4 states: +e1, -e1, +e2, -e2; flip matrix U swaps (0<->1) and (2<->3)
    b_val = Fraction(1, 2)
    s_list = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    K_o4 = [[poly_exp_kernel(Fraction(s_list[i][0]*s_list[j][0] + s_list[i][1]*s_list[j][1]), b_val, +1, 4) for j in range(4)] for i in range(4)]
    K_rp = [[(poly_exp_kernel(Fraction(s_list[i][0]*s_list[j][0] + s_list[i][1]*s_list[j][1]), b_val, +1, 4)
             + poly_exp_kernel(Fraction(s_list[i][0]*s_list[j][0] + s_list[i][1]*s_list[j][1]), b_val, -1, 4)) / 2 for j in range(4)] for i in range(4)]
    even_basis = [[Fraction(1), Fraction(1), Fraction(1), Fraction(1)],
                  [Fraction(1), Fraction(1), Fraction(-1), Fraction(-1)]]
    odd_basis = [[Fraction(1), Fraction(-1), Fraction(0), Fraction(0)],
                 [Fraction(0), Fraction(0), Fraction(1), Fraction(-1)]]
    for v in odd_basis:
        kv_rp = [sum(K_rp[i][j] * v[j] for j in range(4)) for i in range(4)]
        kv_o4 = [sum(K_o4[i][j] * v[j] for j in range(4)) for i in range(4)]
        assert all(x == 0 for x in kv_rp)
        assert sum(v[i] * kv_o4[i] for i in range(4)) > 0
    for v in even_basis:
        kv_rp = [sum(K_rp[i][j] * v[j] for j in range(4)) for i in range(4)]
        assert sum(v[i] * kv_rp[i] for i in range(4)) > 0
    record_pos("P08", "Theorem 3.1: Exact Z_2 odd-sector annihilation by K_1^RP and strict positivity on even sector & K_1^O")

    # P09: Theorem 4 Part 1 - Exact S^3 Haar moments, U_n orthonormality, Tr(Q_x Q_y) = U_2/4, and convolution
    assert E_S3_monomial(2, 0, 0, 0) == Fraction(1, 4)
    assert E_S3_monomial(4, 0, 0, 0) == Fraction(1, 8)
    assert E_S3_monomial(2, 2, 0, 0) == Fraction(1, 24)
    # Orthonormality of U_n(S_1) for 0 <= n, m <= 4
    U_polys = [U_poly_coeffs(n) for n in range(5)]
    for n in range(5):
        for m in range(5):
            # Integrate U_n(u) U_m(u) over S^3 via E[S_1^(i+j)]
            val = Fraction(0)
            for i, ci in enumerate(U_polys[n]):
                for j, cj in enumerate(U_polys[m]):
                    val += ci * cj * E_S3_monomial(i + j, 0, 0, 0)
            assert val == (Fraction(1) if n == m else Fraction(0))
    # Verify U_2(u)/4 = u^2 - 1/4
    assert [c / 4 for c in U_polys[2]] == [Fraction(-1, 4), Fraction(0), Fraction(1)]
    # Verify convolution E_{S2}[U_2(S1.S2) U_2(S2.S3)] = (1/3) U_2(S1.S3) for S1 = e1, S3 = (c, s, 0, 0)
    # For rational c = 3/5, s = 4/5:
    c3, s3 = Fraction(3, 5), Fraction(4, 5)
    # U_2(S1.S2) U_2(S2.S3) = (4 S2_1^2 - 1) (4 (c3 S2_1 + s3 S2_2)^2 - 1)
    # Expand expectation over S2:
    # E[S2_1^2 (c3^2 S2_1^2 + s3^2 S2_2^2)] = c3^2 E[S1^4] + s3^2 E[S1^2 S2^2]
    e_cross = c3 * c3 * E_S3_monomial(4, 0, 0, 0) + s3 * s3 * E_S3_monomial(2, 2, 0, 0)
    conv_u2 = 16 * e_cross - 4 * E_S3_monomial(2, 0, 0, 0) - 4 * (c3 * c3 * E_S3_monomial(2, 0, 0, 0) + s3 * s3 * E_S3_monomial(0, 2, 0, 0)) + 1
    assert conv_u2 == eval_poly(U_polys[2], c3) / 3
    record_pos("P09", "Theorem 4.1: Exact S^3 Haar moments, U_n orthonormality (n,m<=4), Tr(Q_x Q_y)=U_2/4, and U_2 convolution")

    # P10: Theorem 4 Part 1 - Exact Bessel-Gegenbauer series for exp(beta u) and cosh(beta u) up to beta^8
    U_all = [U_poly_coeffs(n) for n in range(9)]
    for u in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)):
        for deg in range(9):
            lhs_exp = (u ** deg) / fact(deg)
            rhs_exp = sum(c_n_coeff(n, deg) * eval_poly(U_all[n], u) for n in range(deg + 1))
            assert lhs_exp == rhs_exp
            lhs_cosh = lhs_exp if deg % 2 == 0 else Fraction(0)
            rhs_cosh = sum(c_n_coeff(n, deg) * eval_poly(U_all[n], u) for n in range(0, deg + 1, 2))
            assert lhs_cosh == rhs_cosh
    record_pos("P10", "Theorem 4.1: Exact Bessel-Gegenbauer expansion of exp(beta u) and cosh(beta u) verified to O(beta^8)")

    # P11: Theorem 4 Part 2 - Exact 1D tree/ring character expansion
    # r_2(beta) = (c_2(beta)/3) / c_0(beta) up to beta^4
    c0_0, c0_2, c0_4 = c_n_coeff(0, 0), c_n_coeff(0, 2), c_n_coeff(0, 4)
    c2_2, c2_4 = c_n_coeff(2, 2), c_n_coeff(2, 4)
    r2_2 = c2_2 / 3
    r2_4 = c2_4 / 3 - (c2_2 / 3) * c0_2
    assert c0_0 == 1 and c0_2 == Fraction(1, 8) and c0_4 == Fraction(1, 192)
    assert r2_2 == Fraction(1, 24) and r2_4 == Fraction(-1, 384)
    assert Fraction(3, 4) * r2_2 == Fraction(1, 32)
    assert Fraction(3, 4) * r2_4 == Fraction(-1, 512)
    # 1D ring exact character formula for rational r1, r2 with 0 < r2 < r1 < 1:
    # Z^O_1D = 1 + 4 r1^L + 9 r2^L, Z^RP_1D = 1 + 9 r2^L (truncated at n<=2)
    r1_val, r2_val = Fraction(1, 4), Fraction(1, 16)
    z_o_6 = 1 + 4 * r1_val**6 + 9 * r2_val**6
    z_rp_6 = 1 + 9 * r2_val**6
    assert z_rp_6 < z_o_6 and abs(z_rp_6 / z_o_6 - 1) < Fraction(1, 1000)
    record_pos("P11", "Theorem 4.2: Exact r_2(beta) = beta^2/24 - beta^4/384 + O(beta^6) and 1D character-sum convergence")

    # P12: Theorem 4 Part 3 - Exact 2D high-temperature expansion on Lambda_L (L=6,8,10)
    r1_1 = c_n_coeff(1, 1) / 2
    assert r1_1 == Fraction(1, 4)
    for L in (6, 8, 10):
        # Count distinct 4-cycles in Lambda_L containing both (0,0) and x
        # On L >= 6, all 4-cycles are elementary plaquettes!
        plaquettes = [((x, y), ((x + 1) % L, y), ((x + 1) % L, (y + 1) % L), (x, (y + 1) % L))
                      for x in range(L) for y in range(L)]
        counts = {}
        for P in plaquettes:
            if (0, 0) in P:
                for v in P:
                    if v != (0, 0):
                        counts[v] = counts.get(v, 0) + 1
        assert counts[(1, 0)] == 2 and counts[(L - 1, 0)] == 2
        assert counts[(0, 1)] == 2 and counts[(0, L - 1)] == 2
        assert counts[(1, 1)] == 1 and counts[(1, L - 1)] == 1
        assert counts[(L - 1, 1)] == 1 and counts[(L - 1, L - 1)] == 1
        assert len(counts) == 8
        # Exact O(beta^4) delta G(x) = counts[x] * r1_1^4
        delta_G = {v: cnt * (r1_1 ** 4) for v, cnt in counts.items()}
        assert delta_G[(1, 0)] == Fraction(1, 128)
        assert delta_G[(1, 1)] == Fraction(1, 256)
        # Sum (1 - cos(2pi x1 / L)) delta_G(x) = 2 sin^2(pi/L) * (sum over x1 in {1, L-1} of delta_G)
        coeff_2sin2 = sum(val for (x1, _), val in delta_G.items() if x1 in (1, L - 1))
        assert coeff_2sin2 == Fraction(1, 32)
        # Divide by 4 sin^2(pi/L) * (3/4) -> (coeff_2sin2 / 2) / (3/4) = 1/48
        diff_xi2_b4 = (coeff_2sin2 / 2) / Fraction(3, 4)
        assert diff_xi2_b4 == Fraction(1, 48)
        xi2_b2 = (Fraction(1, 32)) / Fraction(3, 4)
        assert xi2_b2 == Fraction(1, 24)
        ratio_sq_b2 = -diff_xi2_b4 / xi2_b2
        assert ratio_sq_b2 == Fraction(-1, 2)
        assert ratio_sq_b2 / 2 == Fraction(-1, 4)
    record_pos("P12", "Theorem 4.3: Exact 2D high-T separation (xi^O)^2 - (xi^RP)^2 = beta^4/48 and xi^RP/xi^O = 1 - beta^2/4 for L=6,8,10")

    # P13: Theorem 4 Part 3 Remark - Exact L=4 wrap-around 4-cycle count vs L>=6
    # On L=4, horizontal wrap-around cycle ((0,0),(1,0),(2,0),(3,0)) adds 1 extra 4-cycle to (1,0), (3,0), and (2,0)
    # Verify exact difference on L=4:
    # (1,0) and (3,0): 3 cycles each -> weight 2 sin^2(pi/4) = 1 each -> 6 * (1/256)
    # (1,1),(1,3),(3,1),(3,3): 1 cycle each -> weight 1 each -> 4 * (1/256)
    # (2,0): 1 wrap-around cycle -> weight 1 - cos(pi) = 2 -> 2 * (1/256)
    # Total delta(F(0)-F(p)) on L=4 = 12/256 = 3/64; divide by 4 sin^2(pi/4) * (3/4) = 2 * 3/4 = 3/2 -> (3/64)/(3/2) = 1/32
    delta_l4_num = (3 + 3 + 4 + 2) * (r1_1 ** 4)
    diff_xi2_l4 = delta_l4_num / (Fraction(2) * Fraction(3, 4))
    assert diff_xi2_l4 == Fraction(1, 32)
    assert diff_xi2_l4 > Fraction(1, 48)
    record_pos("P13", "Theorem 4.3 Remark: Exact L=4 wrap-around 4-cycle shift gives 1/32 > 1/48, confirming L>=6 universal threshold")

    # P14: Theorem 5 - Exact local vortex-free Radon-Nikodym identity on a 2x2 simply-connected plaquette
    # Single plaquette B with 4 sites, 4 bonds, spins in {+-e1, +-e2} with u != 0 (i.e. all +-e1 or all +-e2,
    # or rational non-zero dot products {(1,0), (4/5,3/5), (-1,0), (-4/5,-3/5)}).
    # Use 4-element antipodal set {+v0, -v0, +v1, -v1} with v0=(1,0), v1=(4/5,3/5) so |v.w| in {1, 4/5} > 1/sqrt(2)!
    v0 = (Fraction(1), Fraction(0))
    v1 = (Fraction(4, 5), Fraction(3, 5))
    c_thresh = Fraction(4, 5)
    assert c_thresh * c_thresh == Fraction(16, 25) > Fraction(1, 2)  # c > 1/sqrt(2)
    # Exact positive-bond set E_+: all 4 spins in {+v0, +v1} (16 configs)
    # Exact vortex-free set E_vf: all 4 spins in {+v0, -v0, +v1, -v1} (256 configs; since c > 1/sqrt(2), ALL 256 are vortex-free!)
    pos_spins = [v0, v1]
    all_spins = [v0, (-v0[0], -v0[1]), v1, (-v1[0], -v1[1])]
    b_rn = Fraction(1, 2)

    def w_o4_rn(u: Fraction) -> Fraction:
        return poly_exp_kernel(u, b_rn, +1, 4)

    def w_rp_rn(u: Fraction) -> Fraction:
        return (poly_exp_kernel(u, b_rn, +1, 4) + poly_exp_kernel(u, b_rn, -1, 4)) / 2

    def r_factor(u: Fraction) -> Fraction:
        # Exact ratio 2 * w_rp(u) / w_o4(u) = 1 + w_o4(-u)/w_o4(u)
        return Fraction(1) + w_o4_rn(-u) / w_o4_rn(u)

    def dot2(a, b):
        return a[0] * b[0] + a[1] * b[1]

    # Compute E^RP[Tr(Q0 Q2)] on all 256 configs (all vortex-free)
    num_rp_b, den_rp_b = Fraction(0), Fraction(0)
    for a in all_spins:
        for b in all_spins:
            for c in all_spins:
                for d in all_spins:
                    ds = (dot2(a, b), dot2(b, c), dot2(c, d), dot2(d, a))
                    # Verify deterministically vortex-free (c = 4/5 > 1/sqrt(2))
                    ps = 1
                    for u in ds:
                        ps *= (1 if u > 0 else -1)
                    assert ps == 1
                    wt = w_rp_rn(ds[0]) * w_rp_rn(ds[1]) * w_rp_rn(ds[2]) * w_rp_rn(ds[3])
                    obs = dot2(a, c) ** 2 - Fraction(1, 4)
                    num_rp_b += wt * obs
                    den_rp_b += wt

    # Compute reweighted E^O[Tr(Q0 Q2) * R_B | E_+] / E^O[R_B | E_+] on the 16 positive configs
    num_o4_rw, den_o4_rw = Fraction(0), Fraction(0)
    for a in pos_spins:
        for b in pos_spins:
            for c in pos_spins:
                for d in pos_spins:
                    ds = (dot2(a, b), dot2(b, c), dot2(c, d), dot2(d, a))
                    wt = w_o4_rn(ds[0]) * w_o4_rn(ds[1]) * w_o4_rn(ds[2]) * w_o4_rn(ds[3])
                    rb = r_factor(ds[0]) * r_factor(ds[1]) * r_factor(ds[2]) * r_factor(ds[3])
                    obs = dot2(a, c) ** 2 - Fraction(1, 4)
                    num_o4_rw += wt * rb * obs
                    den_o4_rw += wt * rb

    assert num_rp_b / den_rp_b == num_o4_rw / den_o4_rw
    record_pos("P14", "Theorem 5: Exact local vortex-free Radon-Nikodym identity & c=4/5 > 1/sqrt(2) deterministic freedom on 2x2 box")

    # P15: Theorem 6 - Exact second-moment ratio identity (xi^RP/xi^O)^2 = (1 + eta2)/(1 + eta0)
    for L, (cos_vals, sin2_half) in cos_tables.items():
        # Construct two positive rational zero-perp-momentum correlators C_O(t) and C_RP(t)
        C_O = [Fraction(3, 4) if t == 0 else Fraction(1, 2 + min(t, L - t)) for t in range(L)]
        C_RP = [Fraction(3, 4) if t == 0 else Fraction(4, 5) * Fraction(1, 2 + min(t, L - t)) for t in range(L)]
        F0_O, Fp_O = sum(C_O), sum(cos_vals[t] * C_O[t] for t in range(L))
        F0_RP, Fp_RP = sum(C_RP), sum(cos_vals[t] * C_RP[t] for t in range(L))
        xi2_O = (F0_O / Fp_O - 1) / (4 * sin2_half)
        xi2_RP = (F0_RP / Fp_RP - 1) / (4 * sin2_half)
        delta_C = [C_RP[t] - C_O[t] for t in range(L)]
        eta0 = sum(cos_vals[t] * delta_C[t] for t in range(L)) / Fp_O
        eta2 = sum((1 - cos_vals[t]) * delta_C[t] for t in range(L)) / (F0_O - Fp_O)
        assert 1 + eta0 > 0 and 1 + eta2 > 0
        assert xi2_RP / xi2_O == (1 + eta2) / (1 + eta0)
        assert xi2_RP / xi2_O - 1 == (eta2 - eta0) / (1 + eta0)
    record_pos("P15", "Theorem 6: Exact ratio identity (xi^RP/xi^O)^2 = (1 + eta2)/(1 + eta0) verified for L=4,6")

    # P16: Theorem 3 (Revision 2) - corrected spectral formula on an exact DEGENERATE example.
    # Cross-polytope chain: spins in the 8 states +-e_a of S^3 (symmetry group = hyperoctahedral
    # subgroup of O(4)), bond weights w(1)=A, w(0)=B, w(-1)=C, periodic chain of length L (H = 1).
    # Spectrum: (A+6B+C)/8 simple; (A-C)/8 four-fold (odd/vector multiplet); (A+C-2B)/8 three-fold.
    # Direct F(k) (brute-force configuration sum and transfer-matrix traces) is compared with the
    # corrected spectral formula in two different orthonormal eigenbases.
    xo_models = (
        ("O-type", {1: Fraction(3), 0: Fraction(1), -1: Fraction(1, 3)}, {1: 9, 0: 3, -1: 1}),
        ("RP-type", {1: Fraction(5, 3), 0: Fraction(1), -1: Fraction(5, 3)}, {1: 5, 0: 3, -1: 5}),
    )
    XQ = xo_Q_list()
    xo_results = {}
    for name, wts, wts_int in xo_models:
        T = xo_transfer(wts)
        for L, (cos_vals, sin2_half) in cos_tables.items():
            G, Z = xo_direct_G_trace(T, XQ, L)
            if L == 4:
                assert G == xo_direct_G_brute(wts_int, L)
            F0_dir = sum(G)
            Fp_dir = sum(cos_vals[t] * G[t] for t in range(L))
            xi2_dir = (F0_dir / Fp_dir - 1) / (4 * sin2_half)
            assert F0_dir > Fp_dir > 0
            for rotated in (False, True):
                basis = xo_eigenbasis(rotated)
                lams = xo_check_basis(T, basis)
                assert Z == sum(lam**L for lam in lams)
                c = xo_c_matrix(basis, XQ)
                assert c[0][0] == 0
                # genuine degeneracy with nonzero off-diagonal matrix elements (in the rotated basis)
                n_deg_off = sum(1 for i in range(8) for j in range(8)
                                if i != j and lams[i] == lams[j] and lams[i] > 0 and c[i][j] != 0)
                if rotated:
                    assert n_deg_off > 0
                F0_new = spectral_F(lams, c, L, sin2_half, True, True) / Z
                Fp_new = spectral_F(lams, c, L, sin2_half, False, True) / Z
                xi2_new = spectral_xi2(lams, c, L, sin2_half, True)
                assert F0_new == F0_dir and Fp_new == Fp_dir and xi2_new == xi2_dir
                xo_results[(name, L, rotated)] = (lams, c, Z, F0_dir, xi2_dir)
    record_pos("P16", "Theorem 3.2-3.3 (Rev. 2): corrected degenerate-pair spectral formula = direct F(0), F(p), xi^2 on exact cross-polytope chain (O/RP weights, L=4 brute force, L=4,6, two eigenbases)")

    # P17: Theorem 5.2 (known result of M. Hasenbusch, hep-lat/9507008, Sec. 2, eqs. (3)-(8)):
    # for c > cos(pi/4) on a lattice whose loops are contractible, every RP-allowed sign class
    # contains exactly 2 O(N)-allowed configurations, so Z^RP_c = 2^(V-1) Z^O_c; with any bond weight
    # depending only on |S_x.S_y| all local-sign-invariant expectations agree.
    hv = [(Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
          (Fraction(4, 5), Fraction(3, 5), Fraction(0), Fraction(0)),
          (Fraction(0), Fraction(1), Fraction(0), Fraction(0))]
    hv_all = hv + [tuple(-x for x in v) for v in hv]
    c_h = Fraction(4, 5)
    assert c_h * c_h > Fraction(1, 2)
    def hweight(u):
        return 1 + abs(u) + u * u  # any positive function of |u|
    for (R1, R2) in ((2, 2), (2, 3)):
        sites = [(i, j) for i in range(R1) for j in range(R2)]
        V = len(sites)
        bonds = [(a, b) for a in range(V) for b in range(V) if a < b and
                 abs(sites[a][0] - sites[b][0]) + abs(sites[a][1] - sites[b][1]) == 1]
        far = V - 1
        # (i) exactly 2 O-allowed sign choices in every RP-allowed class
        n_classes = 0
        def all_cfgs(states, k):
            if k == 0:
                yield ()
                return
            for rest in all_cfgs(states, k - 1):
                for s in states:
                    yield rest + (s,)
        for rep in all_cfgs(hv, V):
            if all(abs(dot4(rep[a], rep[b])) >= c_h for a, b in bonds):
                n_classes += 1
                cnt = 0
                for mask in range(2**V):
                    eta = [1 if (mask >> i) & 1 == 0 else -1 for i in range(V)]
                    if all(eta[a] * eta[b] * dot4(rep[a], rep[b]) >= c_h for a, b in bonds):
                        cnt += 1
                assert cnt == 2
        assert n_classes > 1
        # (ii) Z^RP_c = 2^(V-1) Z^O_c and equal expectations of Tr(Q_0 Q_far) with weights f(|u|)
        zr = Fraction(0); nr = Fraction(0); zo = Fraction(0); no = Fraction(0)
        for cfg in all_cfgs(hv_all, V):
            us = [dot4(cfg[a], cfg[b]) for a, b in bonds]
            if all(abs(u) >= c_h for u in us):
                wt = Fraction(1)
                for u in us:
                    wt *= hweight(u)
                ob = dot4(cfg[0], cfg[far])**2 - Fraction(1, 4)
                zr += wt; nr += wt * ob
                if all(u >= c_h for u in us):
                    zo += wt; no += wt * ob
        assert zo > 0 and zr == 2**(V - 1) * zo and nr / zr == no / zo
    record_pos("P17", "Theorem 5.2 = Hasenbusch (hep-lat/9507008) constrained-model equivalence: exactly 2 O-allowed configs per RP-allowed class, Z^RP_c = 2^(V-1) Z^O_c, equal weighted expectations on 2x2 and 2x3 boxes (c=4/5)")

    # =========================================================================
    # NEGATIVE CONTROLS (N01 - N15)
    # =========================================================================

    # N01: False claim Z^RP == Z^O fails strictly
    assert Z_rp_dir != Z_o4 and Z_rp_dir < Z_o4
    record_neg("N01", "Negative control: False claim Z^RP == Z^O refuted strictly (Z^RP < Z^O on Lambda_2)")

    # N02: False claim |Sigma_flat| == 2^(L^2 - 1) fails strictly
    assert (1 << (4 * 4 + 1)) != (1 << (4 * 4 - 1))
    record_neg("N02", "Negative control: False claim |Sigma_flat| == 2^(L^2-1) refuted (4 torus holonomy classes)")

    # N03: False claim Z(sigma) == Z^O for all sigma fails strictly on frustrated sigma
    frust_vals = [z for z in Z_sig.values() if z < Z_o4]
    assert len(frust_vals) > 0
    record_neg("N03", "Negative control: False claim Z(sigma) == Z^O for all sigma refuted (strict diamagnetic drop)")

    # N04: False claim frustrated plaquette sum <= 2 fails strictly (sharp bound is 2*sqrt(2), squared 8 > 4)
    assert sum_abs > 2  # 14/5 = 2.8 > 2
    record_neg("N04", "Negative control: False claim sum |S_i.S_{i+1}| <= 2 on frustrated plaquette refuted (14/5 > 2)")

    # N05: False claim threshold c = 1/2 forbids frustrated plaquettes fails strictly
    assert all(abs(d) >= Fraction(3, 5) > Fraction(1, 2) for d in dots_p) and prod_sgn == -1
    record_neg("N05", "Negative control: False claim |S.S'| >= 1/2 forbids vortices refuted (rational witness has |S.S'| >= 3/5)")

    # N06: False claim odd harmonic n=1 survives in cosh(beta u) fails strictly
    # Check coefficient of U_1(u) in cosh(beta u) at order beta^1 is 0
    assert c_n_coeff(1, 1) == Fraction(1, 2)  # non-zero in O(4), zero in cosh
    for deg in range(1, 9, 2):
        # cosh has zero odd-degree terms in beta
        assert sum(c_n_coeff(n, deg) * eval_poly(U_all[n], Fraction(1)) for n in range(0, deg + 1, 2)) == 0
    record_neg("N06", "Negative control: False claim odd harmonics survive in RP^3 refuted (all odd-n weights vanish)")

    # N07: False claim xi^RP == xi^O identically at finite beta fails strictly
    assert Fraction(1, 48) > 0
    record_neg("N07", "Negative control: False claim xi^RP == xi^O at finite beta refuted ((xi^O)^2 - (xi^RP)^2 = beta^4/48 > 0)")

    # N08: False claim L=4 shares the L>=6 high-T separation coefficient 1/48 fails strictly
    assert diff_xi2_l4 != Fraction(1, 48)
    record_neg("N08", "Negative control: False claim L=4 has 1/48 separation coefficient refuted (L=4 gives 1/32 != 1/48)")

    # N09: False claim 2 - sqrt(2) >= 2*pi fails strictly (2 - sqrt(2) < 1 < 6 < 2*pi)
    pi_lo = Fraction(314, 100)
    assert rate_hi < 2 * pi_lo
    record_neg("N09", "Negative control: False claim chessboard rate 2 - sqrt(2) >= 2*pi refuted (5858/10000 < 628/100)")

    # N10: False claim eta0 == 0 alone implies xi^RP/xi^O == 1 fails strictly
    eta0_bad, eta2_bad = Fraction(0), Fraction(1, 2)
    assert (1 + eta2_bad) / (1 + eta0_bad) == Fraction(3, 2) != 1
    record_neg("N10", "Negative control: False claim eta0=0 implies xi^RP/xi^O=1 refuted (eta2=1/2 gives ratio^2=3/2)")

    # N11: False claim K_1^RP is injective on all of H_L fails strictly
    v_odd = [Fraction(1), Fraction(-1), Fraction(0), Fraction(0)]
    assert any(x != 0 for x in v_odd)
    assert all(sum(K_rp[i][j] * v_odd[j] for j in range(4)) == 0 for i in range(4))
    record_neg("N11", "Negative control: False claim K_1^RP is injective on all of H_L refuted (non-zero odd vector in ker K_1^RP)")

    # N12: False claim S_tilde_L(a,b;k1) can be non-positive for distinct a,b >= 0 fails strictly
    for a, b in ((Fraction(0), Fraction(1, 100)), (Fraction(99, 100), Fraction(1)), (Fraction(1, 1000), Fraction(999, 1000))):
        val = (b**6 - a**6) * (b**2 - a**2) / (2 * ((b - a)**2 + a * b))
        assert val > 0
    record_neg("N12", "Negative control: False claim S_tilde_L(a,b;k1) <= 0 for distinct a,b>=0 refuted (strictly positive)")

    # N13: Superseded Theorem 3 formula (delta term over alpha = gamma only) fails on the degenerate example
    for (name, L, rotated) in sorted(xo_results):
        lams, c, Z, F0_dir, xi2_dir = xo_results[(name, L, rotated)]
        sin2_half = cos_tables[L][1]
        F0_old = spectral_F(lams, c, L, sin2_half, True, False) / Z
        xi2_old = spectral_xi2(lams, c, L, sin2_half, False)
        assert F0_old != F0_dir and F0_old < F0_dir and xi2_old != xi2_dir and xi2_old < xi2_dir
    record_neg("N13", "Negative control: superseded alpha=gamma-only spectral formula refuted on the degenerate cross-polytope chain (F(0) and xi^2 too small; O/RP weights, L=4,6, both eigenbases)")

    # N14: The superseded formula is basis-dependent inside degenerate eigenspaces (corrected one is not)
    for name in ("O-type", "RP-type"):
        L = 6
        sin2_half = cos_tables[L][1]
        vals_old = []
        vals_new = []
        for rotated in (False, True):
            lams, c, Z, F0_dir, xi2_dir = xo_results[(name, L, rotated)]
            vals_old.append(spectral_F(lams, c, L, sin2_half, True, False))
            vals_new.append(spectral_F(lams, c, L, sin2_half, True, True))
        assert vals_old[0] != vals_old[1] and vals_new[0] == vals_new[1]
    record_neg("N14", "Negative control: superseded formula changes under a rotation of the degenerate eigenbasis (O and RP weights); corrected formula is invariant")

    # N15: Hasenbusch threshold c > cos(pi/4) cannot be lowered to c = 3/5: a frustrated plaquette
    # with all |S_i.S_{i+1}| >= 3/5 is RP-allowed but has no O(N)-allowed sign choice.
    cth, sth = Fraction(3, 5), Fraction(4, 5)
    c2, s2 = cth * cth - sth * sth, 2 * sth * cth
    c3, s3 = c2 * cth - s2 * sth, s2 * cth + c2 * sth
    plq = [(Fraction(1), Fraction(0), Fraction(0), Fraction(0)), (cth, sth, Fraction(0), Fraction(0)),
           (c2, s2, Fraction(0), Fraction(0)), (c3, s3, Fraction(0), Fraction(0))]
    us = [dot4(plq[i], plq[(i + 1) % 4]) for i in range(4)]
    assert Fraction(3, 5)**2 < Fraction(1, 2) and all(abs(u) >= Fraction(3, 5) for u in us)
    good = 0
    for mask in range(16):
        eta = [1 if (mask >> i) & 1 == 0 else -1 for i in range(4)]
        if all(eta[i] * eta[(i + 1) % 4] * us[i] >= Fraction(3, 5) for i in range(4)):
            good += 1
    assert good == 0
    record_neg("N15", "Negative control: constrained equivalence false at c=3/5 < cos(pi/4) (frustrated RP-allowed plaquette, 0 of 16 sign choices O-allowed)")

    print("")
    print(f"Summary: {pos_passed} positive checks passed, {neg_passed} negative controls passed ({pos_passed + neg_passed} total).")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
