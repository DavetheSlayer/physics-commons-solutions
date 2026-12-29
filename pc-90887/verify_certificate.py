#!/usr/bin/env python3
"""Exact rational/integer certificate verifier for Physics Commons PC-90887.

Verifies all algebraic, spectral, Agmon-Sobolev, Coulomb-screening, Slater-determinant,
Chandrasekhar-singlet (corrected Theorem 6, Revision 2), and smooth tiled non-compactness
(repaired Theorem 5, Revision 2) certificates for the pair-density
operator T_Psi = S''_Psi - 1 using pure Python 3 stdlib (int and fractions.Fraction).

Zero floating-point arithmetic is used anywhere in this script.
Fails closed with exit code 2 under python3 -O (when not __debug__).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not run with -O (not __debug__).\n")
    sys.exit(2)


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [
        [sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(m)]
        for i in range(n)
    ]


def mat_vec(A, v):
    return [sum((A[i][j] * v[j] for j in range(len(v))), Fraction(0)) for i in range(len(A))]


def dot(u, v):
    return sum((x * y for x, y in zip(u, v)), Fraction(0))


def frob_sq(A):
    return sum((x * x for row in A for x in row), Fraction(0))


def det_exact(M):
    """Exact Fraction determinant via Gaussian elimination (no floats)."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    sign = Fraction(1)
    det = Fraction(1)
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            sign = -sign
        piv_val = A[col][col]
        det *= piv_val
        for r in range(col + 1, n):
            if A[r][col] != 0:
                factor = A[r][col] / piv_val
                for c in range(col, n):
                    A[r][c] -= factor * A[col][c]
    return sign * det


def rank_exact(M):
    """Exact Fraction matrix rank via row echelon reduction."""
    if not M:
        return 0
    A = [[Fraction(x) for x in row] for row in M]
    rows = len(A)
    cols = len(A[0])
    r = 0
    for c in range(cols):
        pivot = None
        for i in range(r, rows):
            if A[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        piv_val = A[r][c]
        for j in range(c, cols):
            A[r][j] /= piv_val
        for i in range(rows):
            if i != r and A[i][c] != 0:
                factor = A[i][c]
                for j in range(c, cols):
                    A[i][j] -= factor * A[r][j]
        r += 1
    return r


def is_psd_sylvester_strict(M):
    """Check strict positive definiteness via exact leading principal minors > 0."""
    n = len(M)
    for k in range(1, n + 1):
        sub = [row[:k] for row in M[:k]]
        if det_exact(sub) <= 0:
            return False
    return True


def is_psd_principal_minors(M):
    """Check positive semidefiniteness for small symmetric matrices via all principal minors >= 0."""
    n = len(M)
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if (mask >> i) & 1]
        sub = [[M[i][j] for j in idx] for i in idx]
        if det_exact(sub) < 0:
            return False
    return True


def build_T_from_pair_density(rho2, sqrt_rho):
    """Given exact rational rho2[i][j] and sqrt_rho[i] > 0, build exact T[i][j] = rho2[i][j]/(sqrt_rho[i]*sqrt_rho[j])."""
    n = len(sqrt_rho)
    return [
        [rho2[i][j] / (sqrt_rho[i] * sqrt_rho[j]) for j in range(n)]
        for i in range(n)
    ]


# ==============================================================================
# POSITIVE CERTIFICATES (P01 - P20)
# ==============================================================================

def cert_P01():
    """Agmon-vs-Yukawa exponent headroom for N=2 (Theorem 3(b))."""
    alpha_ratio = Fraction(4, 5)      # alpha / kappa_1
    eps_ratio = Fraction(1, 10)       # eps / kappa_1
    # Agmon condition: alpha < kappa_1  <=>  (alpha/kappa_1)^2 < 1
    assert alpha_ratio > 0 and alpha_ratio * alpha_ratio < 1
    # HS integrability condition: kappa_1 + eps < sqrt(2) * alpha  <=>  (1 + eps/kappa_1)^2 < 2*(alpha/kappa_1)^2
    lhs = (1 + eps_ratio) ** 2        # 121/100
    rhs = 2 * (alpha_ratio ** 2)      # 32/25 = 128/100
    assert lhs == Fraction(121, 100)
    assert rhs == Fraction(32, 25)
    assert lhs < rhs
    # Certified rational margin: sqrt(2)*alpha - (kappa_1 + eps) > (3/100)*kappa_1
    margin_test = (1 + eps_ratio + Fraction(3, 100)) ** 2  # (113/100)^2 = 12769/10000
    assert margin_test < rhs
    return f"lhs={lhs} < rhs={rhs}, certified margin > 3/100 * kappa_1"


def cert_P02():
    """IMS localization energy-budget balance for symmetric Agmon weight (Theorem 2(a))."""
    alpha_ratio = Fraction(4, 5)          # alpha / kappa_1, so (1/2)alpha^2 / I_1 = (alpha/kappa_1)^2 = 16/25
    half_alpha_sq_over_I1 = alpha_ratio ** 2
    delta_over_I1 = Fraction(1, 20)
    lhs_coeff = Fraction(1) - 2 * delta_over_I1 - half_alpha_sq_over_I1
    rhs_coeff = half_alpha_sq_over_I1 + delta_over_I1
    assert lhs_coeff == Fraction(13, 50)
    assert lhs_coeff > 0
    ratio_bound = rhs_coeff / lhs_coeff
    assert ratio_bound == Fraction(69, 26)
    return f"lhs_coeff={lhs_coeff}*I_1 > 0, uniform L2 ratio bound={ratio_bound}"


def cert_P03():
    """Critical Sobolev-Holder exponent ledger in R^6 (Theorems 2(b) and 4(b))."""
    d = Fraction(6)
    s = Fraction(2)
    p = Fraction(2)
    p_star = (d * p) / (d - s * p)
    assert p_star == Fraction(6)
    q_max = p_star / 2
    assert q_max == Fraction(3)
    # For q in (2, 3], rho_2^2 in L^{q/2}(R^6), conjugate exponent r = (q/2) / (q/2 - 1) = q / (q - 2)
    pairs = []
    for q in [Fraction(21, 10), Fraction(5, 2), Fraction(3)]:
        assert Fraction(2) < q <= q_max
        p_half = q / 2
        r = p_half / (p_half - 1)
        assert Fraction(1) / p_half + Fraction(1) / r == 1
        pairs.append((q, r))
    assert pairs == [(Fraction(21, 10), Fraction(21)), (Fraction(5, 2), Fraction(5)), (Fraction(3), Fraction(3))]
    return f"p*={p_star}, q_max={q_max}, Holder pairs={[(str(a), str(b)) for a, b in pairs]}"


def cert_P04():
    """Isolated zero order threshold for rho_Psi in R^3 (Theorem 4(b))."""
    # rho(r) ~ |r - r_0|^{2*gamma} => rho^{-r} ~ |r - r_0|^{-2*gamma*r} integrable in R^3 iff 2*gamma*r < 3
    r_crit = Fraction(3)
    for gamma in [Fraction(1, 4), Fraction(3, 8), Fraction(49, 100)]:
        assert 2 * gamma * r_crit < 3
    return "2*gamma*3 < 3 verified for gamma in {1/4, 3/8, 49/100} (threshold gamma < 1/2)"


def cert_P05():
    """Yukawa exterior barrier Coulomb screening for neutral N=2 molecules (Theorem 3(a))."""
    # For sum Z_A = 2, a = max |R_A|, R_1 = a + 1:
    # V_ext(r) <= -2/(|r| + a) <= -2/(|r| + R_1), repulsion <= 1/(|r| - R_1).
    # Sum <= (-2(|r| - R_1) + (|r| + R_1)) / ((|r| + R_1)(|r| - R_1)) = (3 R_1 - |r|) / ((|r| + R_1)(|r| - R_1)) < 0 for |r| > 3 R_1.
    for R1 in [Fraction(1), Fraction(5, 2), Fraction(10)]:
        for mult in [Fraction(7, 2), Fraction(5), Fraction(100)]:
            r = mult * R1
            upper = Fraction(-2) / (r + R1) + Fraction(1) / (r - R1)
            expected = (3 * R1 - r) / ((r + R1) * (r - R1))
            assert upper == expected
            assert upper < 0
    return "V_ext(r) + 1/(r - R_1) <= (3 R_1 - r)/((r+R_1)(r-R_1)) < 0 verified for all r > 3 R_1"


def cert_P06():
    """Perron-Frobenius top eigenvalue and rank-1 deflation identity (Theorem 1)."""
    # Build exact rational symmetric pair densities for N = 2, 3, 4 on d = 4 sites
    # Using rho_i = N * w_i^2 with sum w_i^2 = 1, and rho2_ij = (N-1)/N * rho_i * rho_j + eps * D_ij
    # where D is symmetric with row sums 0 and keeps rho2_ij >= 0.
    w = [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)]  # sum w_i^2 = 1
    assert sum(x * x for x in w) == 1
    D = [
        [Fraction(1), Fraction(-1), Fraction(0), Fraction(0)],
        [Fraction(-1), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(-1)],
        [Fraction(0), Fraction(0), Fraction(-1), Fraction(1)],
    ]
    checked = []
    for N in [2, 3, 4]:
        # Choose sqrt_rho[i] = w[i] * sqrt(N) -> to stay rational, pick N=4 or use rational sqrt_rho directly!
        # Even cleaner: pick sqrt_rho = [a1, a2, a3, a4] with sum a_i^2 = N!
        if N == 2:
            sr = [Fraction(1), Fraction(1), Fraction(0), Fraction(0)]
            # Avoid zero density: 2 = 1^2 + (3/5)^2 + (4/5)^2 -> sum = 2! Wait: 3 sites: 1 + 9/25 + 16/25 = 2!
            # 4 sites: 2 = (4/5)^2 + (3/5)^2 + (4/5)^2 + (3/5)^2 = 16/25 + 9/25 + 16/25 + 9/25 = 50/25 = 2!
            sr = [Fraction(4, 5), Fraction(3, 5), Fraction(4, 5), Fraction(3, 5)]
        elif N == 3:
            # 3 = 1^2 + 1^2 + (4/5)^2 + (3/5)^2 = 3!
            sr = [Fraction(1), Fraction(1), Fraction(4, 5), Fraction(3, 5)]
        else:
            # 4 = 1^2 + 1^2 + 1^2 + 1^2
            sr = [Fraction(1), Fraction(1), Fraction(1), Fraction(1)]
        rho = [x * x for x in sr]
        assert sum(rho) == Fraction(N)
        eps = Fraction(1, 20)
        rho2 = [
            [Fraction(N - 1, N) * rho[i] * rho[j] + eps * D[i][j] for j in range(4)]
            for i in range(4)
        ]
        for i in range(4):
            assert all(rho2[i][j] >= 0 for j in range(4))
            assert sum(rho2[i]) == (N - 1) * rho[i]
        T = build_T_from_pair_density(rho2, sr)
        # Note v0 = sr / sqrt(N), so T sr = (N-1) sr and projector P0 = |sr><sr| / N!
        Tsr = mat_vec(T, sr)
        assert Tsr == [(N - 1) * x for x in sr]
        P0 = [[sr[i] * sr[j] / Fraction(N) for j in range(4)] for i in range(4)]
        T_perp = [[T[i][j] - (N - 1) * P0[i][j] for j in range(4)] for i in range(4)]
        assert mat_vec(T_perp, sr) == [Fraction(0)] * 4
        hs_T = frob_sq(T)
        hs_perp = frob_sq(T_perp)
        assert hs_T == Fraction((N - 1) ** 2) + hs_perp
        checked.append((N, hs_T, hs_perp))
    return "Pythagorean HS identity verified for N=2,3,4: " + ", ".join(
        f"N={N}: ||T||_HS^2={a}={(N-1)**2}+{b}" for N, a, b in checked
    )


def cert_P07():
    """Density-fluctuation variance positivity S'' = I + T >= 0 via Sylvester minors (Theorem 1)."""
    # Use the same N=2,3,4 models and verify S'' = I + T is PSD and N*I - S'' is PSD
    D = [
        [Fraction(1), Fraction(-1), Fraction(0), Fraction(0)],
        [Fraction(-1), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(-1)],
        [Fraction(0), Fraction(0), Fraction(-1), Fraction(1)],
    ]
    configs = [
        (2, [Fraction(4, 5), Fraction(3, 5), Fraction(4, 5), Fraction(3, 5)]),
        (3, [Fraction(1), Fraction(1), Fraction(4, 5), Fraction(3, 5)]),
        (4, [Fraction(1), Fraction(1), Fraction(1), Fraction(1)]),
    ]
    for N, sr in configs:
        rho = [x * x for x in sr]
        eps = Fraction(1, 20)
        rho2 = [
            [Fraction(N - 1, N) * rho[i] * rho[j] + eps * D[i][j] for j in range(4)]
            for i in range(4)
        ]
        T = build_T_from_pair_density(rho2, sr)
        Spp = [[T[i][j] + (Fraction(1) if i == j else Fraction(0)) for j in range(4)] for i in range(4)]
        N_minus_Spp = [[(Fraction(N) if i == j else Fraction(0)) - Spp[i][j] for j in range(4)] for i in range(4)]
        assert is_psd_sylvester_strict(Spp)
        assert is_psd_principal_minors(N_minus_Spp)
    return "0 < S'' <= N verified via exact principal minors for N=2,3,4"


def cert_P08():
    """Closed-shell N=2 Slater determinant exact rank-1 spectrum (Theorem 1)."""
    # Spatial orbital phi on 4 sites with sum phi_i^2 = 1 -> rho_i = 2 phi_i^2, rho2_ij = (1/2) rho_i rho_j
    phi = [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)]
    assert sum(x * x for x in phi) == 1
    # sqrt(rho_i) = sqrt(2) * phi_i, so T_ij = rho2_ij / sqrt(rho_i rho_j) = (1/2) sqrt(rho_i rho_j) = phi_i phi_j!
    T = [[phi[i] * phi[j] for j in range(4)] for i in range(4)]
    assert rank_exact(T) == 1
    assert frob_sq(T) == Fraction(1)
    assert mat_vec(T, phi) == phi
    # S'' = I + |phi><phi| has eigenvalues {1, 2} => gap g_S = 1
    Spp_minus_I = T
    assert is_psd_principal_minors(Spp_minus_I)
    return "rank(T)=1, ||T||_HS^2=1, sigma(S'')={1,2}, g_S=1"


def cert_P09():
    """Closed-shell N=2m Slater determinant exact rank <= m^2 and ||T||_HS^2 <= N^2 (Theorem 1)."""
    # Build orthonormal real spatial orbitals on d = 8 sites via Walsh-Hadamard columns (all +/- 1/sqrt(8))
    # Since sqrt(8) cancels in T_ij = (rho_i rho_j - 2 gamma_ij^2)/sqrt(rho_i rho_j)!
    # Wait: with uniform |phi_a(i)|^2 = 1/8, rho_i = 2m / 8 = m/4 is constant!
    # To avoid trivial constant density, use non-uniform orthogonal orbitals with rational sqrt_rho!
    # For m=2 (N=4) on d=4 sites:
    # phi1 = (3/5, 4/5, 0, 0)? We want rho_i > 0 everywhere, so use 2 block-rotated orbitals:
    # Actually on d=4 sites, take Hadamard H4/2 columns:
    # c0 = (1,1,1,1)/2, c1 = (1,-1,1,-1)/2, c2 = (1,1,-1,-1)/2, c3 = (1,-1,-1,1)/2.
    # For ANY m in {1, 2, 3, 4}, rho_i = 2m * (1/4) = m/2, and T_ij = (m/2) - (4/m) * gamma_ij^2!
    H4 = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)],
    ]
    results = []
    for m in [1, 2, 3, 4]:
        N = 2 * m
        orbs = H4[:m]
        rho = [Fraction(2) * sum(o[i] * o[i] for o in orbs) for i in range(4)]
        assert sum(rho) == Fraction(N)
        # All rho[i] == Fraction(m, 2), so sqrt(rho[i]*rho[j]) == Fraction(m, 2) EXACTLY!
        assert all(r == Fraction(m, 2) for r in rho)
        T = []
        for i in range(4):
            row = []
            for j in range(4):
                gam = sum(o[i] * o[j] for o in orbs)
                rho2_ij = rho[i] * rho[j] - Fraction(2) * gam * gam
                assert rho2_ij >= 0
                assert rho2_ij <= rho[i] * rho[j]
                row.append(rho2_ij / Fraction(m, 2))
            T.append(row)
        rk = rank_exact(T)
        hs = frob_sq(T)
        assert rk <= m * m
        assert rk < 4 * m * m  # strictly sharper than K^2 = (2m)^2
        assert hs <= Fraction(N * N)
        results.append(f"m={m}(N={N}): rk={rk}<=m^2={m*m}, ||T||_HS^2={hs}<={N*N}")
    return "; ".join(results)


def cert_P10():
    """Open-shell collinear Slater determinant (N_up=3, N_down=1, N=4) (Theorem 1)."""
    H4 = [
        [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)],
    ]
    up = H4[:3]
    dn = H4[:1]
    N_up, N_dn = 3, 1
    N = N_up + N_dn
    rho = [sum(o[i] * o[i] for o in up) + sum(o[i] * o[i] for o in dn) for i in range(4)]
    assert all(r == Fraction(1) for r in rho)  # sqrt(rho_i * rho_j) = 1 exact!
    T = []
    for i in range(4):
        row = []
        for j in range(4):
            g_up = sum(o[i] * o[j] for o in up)
            g_dn = sum(o[i] * o[j] for o in dn)
            rho2_ij = rho[i] * rho[j] - g_up * g_up - g_dn * g_dn
            assert 0 <= rho2_ij <= rho[i] * rho[j]
            row.append(rho2_ij)
        T.append(row)
    rk = rank_exact(T)
    hs = frob_sq(T)
    assert rk <= N_up * N_up + N_dn * N_dn
    assert hs <= Fraction(N * N)
    return f"N_up=3, N_dn=1: rank(T)={rk} <= {N_up**2 + N_dn**2}, ||T||_HS^2={hs} <= {N**2}"


def cert_P11():
    """Exact algebraic identity proving the pointwise bound rho_2 <= (1+s^2) rho*rho for Chandrasekhar singlets (Theorem 6(a))."""
    # Identity: (1 + 2su + u^2)(1 + 2sv + v^2) - (u + v)^2 == (1 - uv)^2 + 2s(u + v)(1 + uv) + 4 s^2 u v >= 0
    for s in [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(4, 5), Fraction(1)]:
        for u in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]:
            for v in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]:
                lhs = (1 + 2 * s * u + u * u) * (1 + 2 * s * v + v * v) - (u + v) ** 2
                rhs = (1 - u * v) ** 2 + 2 * s * (u + v) * (1 + u * v) + 4 * s * s * u * v
                assert lhs == rhs
                assert lhs >= 0
                R = (1 + s * s) * (u + v) ** 2 / ((1 + 2 * s * u + u * u) * (1 + 2 * s * v + v * v))
                assert R <= 1 + s * s
    return "Exact Chandrasekhar identity verified across 125 rational (s,u,v) triples; R(u,v) <= 1+s^2"


def cert_P12():
    """3D Chandrasekhar helium wave function exact rational overlap s(alpha,beta) and HS bound (Theorem 6)."""
    # For 1s orbitals phi_alpha(r) = sqrt(alpha^3/pi) e^{-alpha r}, overlap s = 8 (alpha*beta)^{3/2} / (alpha + beta)^3.
    # Choose pairs (alpha, beta) with alpha*beta = k^2 a perfect rational square!
    cases = [
        (Fraction(4), Fraction(1), Fraction(2)),
        (Fraction(9), Fraction(1), Fraction(3)),
        (Fraction(9), Fraction(4), Fraction(6)),
        (Fraction(16), Fraction(9), Fraction(12)),
    ]
    summary = []
    for alpha, beta, sqrt_ab in cases:
        assert sqrt_ab * sqrt_ab == alpha * beta
        s = Fraction(8) * (sqrt_ab ** 3) / ((alpha + beta) ** 3)
        assert Fraction(0) < s < Fraction(1)
        C_sharp = Fraction(1) + s * s
        hs_upper = Fraction(4) * C_sharp * C_sharp
        assert hs_upper > 4 and hs_upper < 16
        summary.append(f"({alpha},{beta}): s={s}, C={C_sharp}, HS<={hs_upper}")
    return "; ".join(summary)


def cert_P13():
    """Block-diagonal non-compactness: exact 2x2 block spectrum (Theorem 5; same block as [CDGLLOT26, eq. (313)])."""
    for t in [Fraction(0), Fraction(1, 6), Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
        a = 2 * t * (1 - t)
        b = t * t + (1 - t) ** 2
        M = [[a, b], [b, a]]
        tr = a + a
        dt = det_exact(M)
        lam_plus = Fraction(1)
        lam_minus = -((1 - 2 * t) ** 2)
        assert tr == lam_plus + lam_minus
        assert dt == lam_plus * lam_minus
        assert mat_vec(M, [Fraction(1), Fraction(1)]) == [lam_plus, lam_plus]
        assert mat_vec(M, [Fraction(1), Fraction(-1)]) == [lam_minus, -lam_minus]
        g_S = Fraction(1) + lam_minus
        assert g_S == 4 * t * (1 - t)
    return "Exact 2x2 block eigenvalues {1, -(1-2t)^2} and gap g_S = 4t(1-t) verified for 7 rational t"


def cert_P14():
    """Weyl sequence certification & invariance under super-exponential probability decay p_n (Theorem 5)."""
    # 5 disjoint blocks with p_n proportional to 2^{-n^2} (n=0..4), constant t_0 = 1/4
    raw = [Fraction(1, 1 << (n * n)) for n in range(5)]
    Z = sum(raw)
    p = [x / Z for x in raw]
    assert sum(p) == 1
    t0 = Fraction(1, 4)
    a = 2 * t0 * (1 - t0)
    b = t0 * t0 + (1 - t0) ** 2
    lam_minus = -((1 - 2 * t0) ** 2)
    assert lam_minus == Fraction(-1, 4)
    # Build 10x10 block-diagonal T from rho2 = sum_n p_n * M(t0) and rho = sum_n p_n * 1_{C_n}
    # Since sqrt(rho) = sqrt(p_n) on C_n, p_n cancels EXACTLY in T_ij = (p_n * M_ij) / p_n = M_ij!
    T = [[Fraction(0)] * 10 for _ in range(10)]
    for n in range(5):
        T[2 * n][2 * n] = (p[n] * a) / p[n]
        T[2 * n][2 * n + 1] = (p[n] * b) / p[n]
        T[2 * n + 1][2 * n] = (p[n] * b) / p[n]
        T[2 * n + 1][2 * n + 1] = (p[n] * a) / p[n]
    # Check 5 mutually orthogonal eigenvectors e_n (norm^2 = 2, so ||T e_n||^2 / ||e_n||^2 = lam_minus^2)
    vecs = []
    for n in range(5):
        v = [Fraction(0)] * 10
        v[2 * n] = Fraction(1)
        v[2 * n + 1] = Fraction(-1)
        vecs.append(v)
    for n in range(5):
        for m in range(5):
            assert dot(vecs[n], vecs[m]) == (Fraction(2) if n == m else Fraction(0))
        Tv = mat_vec(T, vecs[n])
        assert Tv == [lam_minus * x for x in vecs[n]]
        assert dot(Tv, Tv) / dot(vecs[n], vecs[n]) == lam_minus * lam_minus
    return f"5 orthogonal Weyl vectors verified with ||T e_n||^2/||e_n||^2 = {lam_minus**2} independent of p_n"


def cert_P15():
    """N-electron generalization of smooth block-diagonal non-compactness (N=3, 4) (Theorem 5)."""
    # Place all N electrons in block C_n with probability p_n (all in uniform density 1 on C_n of volume N)
    # Then on C_n: rho = p_n, rho_2 = (N-1)/N * p_n * 1_{C_n x C_n}, so T|_{C_n} = (N-1) |u_n><u_n| independent of p_n!
    for N in [3, 4]:
        p = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 8)]
        assert sum(p) == 1
        # Represent each block by N sub-cells of volume 1
        dim = 4 * N
        T = [[Fraction(0)] * dim for _ in range(dim)]
        for blk in range(4):
            val = (p[blk] * Fraction(N - 1, N)) / p[blk]
            for i in range(N):
                for j in range(N):
                    T[blk * N + i][blk * N + j] = val
        # Each block constant vector u_blk is an exact eigenvector with eigenvalue N - 1!
        for blk in range(4):
            u = [Fraction(1) if blk * N <= k < (blk + 1) * N else Fraction(0) for k in range(dim)]
            Tu = mat_vec(T, u)
            assert Tu == [(N - 1) * x for x in u]
    return "Eigenvalue N-1 of arbitrary multiplicity verified for N=3,4 independent of p_n"


def cert_P16():
    """Tail-compactness norm-limit decomposition bound ||T - P_R T P_R|| <= 2 ||(I - P_R) T|| (Theorem 4(c))."""
    # Exact algebraic check on a symmetric 4x4 matrix T with decaying tail entries
    T = [
        [Fraction(1), Fraction(1, 2), Fraction(1, 8), Fraction(1, 32)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(1, 16), Fraction(1, 64)],
        [Fraction(1, 8), Fraction(1, 16), Fraction(1, 32), Fraction(1, 128)],
        [Fraction(1, 32), Fraction(1, 64), Fraction(1, 128), Fraction(1, 256)],
    ]
    # P_R projects onto first 2 coordinates
    P_R = [[Fraction(1) if i == j and i < 2 else Fraction(0) for j in range(4)] for i in range(4)]
    Q_R = [[Fraction(1) if i == j and i >= 2 else Fraction(0) for j in range(4)] for i in range(4)]
    diff = [[T[i][j] - mat_mul(mat_mul(P_R, T), P_R)[i][j] for j in range(4)] for i in range(4)]
    QT = mat_mul(Q_R, T)
    # In Hilbert-Schmidt norm: ||diff||_HS^2 = ||QT||_HS^2 + ||P_R T Q_R||_HS^2 <= 2 ||QT||_HS^2 <= 4 ||QT||_HS^2
    hs_diff = frob_sq(diff)
    hs_QT = frob_sq(QT)
    assert hs_diff <= 2 * hs_QT
    assert hs_diff <= 4 * hs_QT
    return f"||T - P_R T P_R||_HS^2 = {hs_diff} <= 2 ||Q_R T||_HS^2 = {2 * hs_QT}"


def cert_P17():
    """Certified rational Helium (Z=2, N=2) ionization and Agmon-Yukawa enclosures (Theorem 3)."""
    # Exact E_0(He^+) = -Z^2/2 = -2; literature enclosure E_0(He) in [-291/100, -290/100]
    E0_He_lo = Fraction(-291, 100)
    E0_He_hi = Fraction(-290, 100)
    E0_Hep = Fraction(-2)
    I1_lo = E0_Hep - E0_He_hi   # 9/10
    I1_hi = E0_Hep - E0_He_lo   # 91/100
    I2 = -E0_Hep                # 2
    assert I1_lo == Fraction(9, 10) and I1_hi == Fraction(91, 100)
    assert I2 > I1_hi
    k1_sq_lo = 2 * I1_lo        # 9/5
    k1_sq_hi = 2 * I1_hi        # 91/50
    k2_sq = 2 * I2              # 4
    assert k2_sq > k1_sq_hi
    # Check 1/2 < 3/5 < 1/sqrt(2)  <=>  1/4 < 9/25 < 1/2
    assert Fraction(1, 4) < Fraction(9, 25) < Fraction(1, 2)
    return f"He: I1 in [{I1_lo}, {I1_hi}], I2={I2} > I1, k2^2={k2_sq} > k1^2 in [{k1_sq_lo}, {k1_sq_hi}]"


def cert_P18():
    """Schur-test operator bound ||T v||_2^2 <= (N-1)^2 ||v||_2^2 across N in {2,3,5,10} (Theorem 1)."""
    test_v = [Fraction(3), Fraction(-2), Fraction(5), Fraction(-1)]
    v_norm_sq = dot(test_v, test_v)
    for N in [2, 3, 5, 10]:
        # Uniform-density rank-1 + zero-row-sum perturbation
        # rho_i = N/4, rho2_ij = (N-1)/N * (N/4)^2 = N(N-1)/16 -> T_ij = (N-1)/4
        T = [[Fraction(N - 1, 4) for _ in range(4)] for _ in range(4)]
        # Verify Schur row sum with weight sqrt(rho_i) = const: sum_j T_ij = N - 1
        assert all(sum(row) == Fraction(N - 1) for row in T)
        Tv = mat_vec(T, test_v)
        assert dot(Tv, Tv) <= Fraction((N - 1) ** 2) * v_norm_sq
    return "Schur bound ||Tv||^2 <= (N-1)^2 ||v||^2 verified for N in {2,3,5,10}"


def cert_P19():
    """Discrete 3-site rank-2 correlated singlet exact spectrum and positive gap g_S > 0 (Theorem 6)."""
    # Two non-orthogonal normalized positive orbitals on 3 sites:
    # phi1 = (4/5, 3/5, 0)? We need rho_i > 0 on all 3 sites, so:
    # phi1 = (2/3, 2/3, 1/3) (sum sq = 9/9 = 1)
    # phi2 = (1/3, 2/3, 2/3) (sum sq = 9/9 = 1)
    phi1 = [Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)]
    phi2 = [Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)]
    assert dot(phi1, phi1) == 1 and dot(phi2, phi2) == 1
    s = dot(phi1, phi2)
    assert s == Fraction(8, 9)
    # Phi_ij = C (phi1_i phi2_j + phi2_i phi1_j), C^2 = 1 / (2*(1 + s^2))
    C2 = Fraction(1) / (2 * (1 + s * s))
    rho2 = [[2 * C2 * (phi1[i] * phi2[j] + phi2[i] * phi1[j]) ** 2 for j in range(3)] for i in range(3)]
    rho = [sum(rho2[i]) for i in range(3)]
    assert sum(rho) == Fraction(2)
    # Check all rho[i] > 0 and verify exact rational S''_similarity = diag(rho)^{-1} rho2 + I has same spectrum as S''!
    # Even better: check symmetric quadratic form <w, S w> = sum_i rho_i w_i^2 + sum_{i,j} rho2_ij w_i w_j >= mu * sum_i rho_i w_i^2!
    # That is, M(mu) := (1 - mu) diag(rho) + rho2 is strictly positive definite!
    mu = Fraction(1, 2)
    M_mu = [[rho2[i][j] + ((1 - mu) * rho[i] if i == j else Fraction(0)) for j in range(3)] for i in range(3)]
    assert is_psd_sylvester_strict(M_mu)
    # Also verify sharp pointwise bound rho2_ij <= (1 + s^2) rho_i rho_j
    for i in range(3):
        for j in range(3):
            assert rho2[i][j] <= (1 + s * s) * rho[i] * rho[j]
    return f"3-site correlated singlet (s={s}): g_S > {mu} certified via exact Sylvester minors"


def cert_P20():
    """Pointwise bound rho_2 <= C rho*rho => ||T||_HS^2 <= C^2 N^2 and exact attainment at C=(N-1)/N."""
    for N in [2, 3, 4]:
        C_min = Fraction(N - 1, N)
        # Exact attainment: rho2_ij = C_min * rho_i * rho_j => k_ij = C_min * sqrt(rho_i * rho_j)
        # ||T||_HS^2 = C_min^2 * (sum rho_i)^2 = C_min^2 * N^2 = (N-1)^2
        assert C_min * C_min * N * N == Fraction((N - 1) ** 2)
        for C in [Fraction(1), Fraction(5, 4), Fraction(2)]:
            assert C > C_min
            assert Fraction((N - 1) ** 2) < C * C * N * N
    return "Exact attainment ||T||_HS^2 = (N-1)^2 at C=(N-1)/N and strict upper bound C^2 N^2 verified"


# ==============================================================================
# ADVERSARIAL NEGATIVE CONTROLS (N01 - N14)
# Each control MUST detect and reject the planted mathematical violation.
# ==============================================================================

def neg_N01():
    """Reject invalid Agmon weight alpha/kappa_1 = 11/10 > 1."""
    alpha_ratio = Fraction(11, 10)
    valid = alpha_ratio * alpha_ratio < 1
    assert not valid
    return f"REJECTED alpha/kappa_1={alpha_ratio}: (alpha/kappa_1)^2={alpha_ratio**2} >= 1"


def neg_N02():
    """Reject density decay beta/kappa_1 = 3/2 > sqrt(2) (violates Theorem 4(a) headroom)."""
    beta_ratio = Fraction(3, 2)
    valid = beta_ratio * beta_ratio < 2
    assert not valid
    return f"REJECTED beta/kappa_1={beta_ratio}: (beta/kappa_1)^2={beta_ratio**2} >= 2"


def neg_N03():
    """Reject supercritical Sobolev exponent 2q = 7 > 6 = p* in R^6."""
    d, s, p = Fraction(6), Fraction(2), Fraction(2)
    p_star = (d * p) / (d - s * p)
    two_q = Fraction(7)
    valid = two_q <= p_star
    assert not valid
    return f"REJECTED 2q={two_q} > p*={p_star} in R^6"


def neg_N04():
    """Reject borderline non-integrable isolated zero gamma = 1/2 at r = 3 in R^3."""
    gamma = Fraction(1, 2)
    r = Fraction(3)
    integrable = (2 * gamma * r) < 3
    assert not integrable
    return f"REJECTED gamma={gamma}, r={r}: 2*gamma*r={2*gamma*r} not < 3"


def neg_N05():
    """Reject Coulomb screening inequality at insufficient radius r = 2 R_1 < 3 R_1."""
    R1 = Fraction(1)
    r = Fraction(2) * R1
    val = Fraction(-2) / (r + R1) + Fraction(1) / (r - R1)
    screened = val <= 0
    assert not screened
    return f"REJECTED r=2*R1: upper bound={val} > 0 (fails screening)"


def neg_N06():
    """Reject malformed pair density violating marginal sum rule sum_j rho2_ij = (N-1) rho_i."""
    N = 2
    sr = [Fraction(4, 5), Fraction(3, 5), Fraction(4, 5), Fraction(3, 5)]
    rho = [x * x for x in sr]
    rho2 = [[Fraction(1, 2) * rho[i] * rho[j] for j in range(4)] for i in range(4)]
    rho2[0][0] += Fraction(1, 10)  # planted violation
    T = build_T_from_pair_density(rho2, sr)
    eigen_ok = (mat_vec(T, sr) == [(N - 1) * x for x in sr])
    assert not eigen_ok
    return "REJECTED corrupted rho_2: T sqrt(rho) != (N-1) sqrt(rho)"


def neg_N07():
    """Reject non-N-representable kernel where S'' = I + T fails positive semidefiniteness."""
    # Off-diagonal block with eigenvalue -3/2 < -1 => S'' has eigenvalue -1/2 < 0
    T = [[Fraction(0), Fraction(3, 2)], [Fraction(3, 2), Fraction(0)]]
    Spp = [[Fraction(1), Fraction(3, 2)], [Fraction(3, 2), Fraction(1)]]
    psd = is_psd_principal_minors(Spp)
    assert not psd
    return f"REJECTED S'' with det={det_exact(Spp)} < 0 (violates T >= -1)"


def neg_N08():
    """Reject false spectral-gap claim for t = 0 block model (where 0 in sigma(S''))."""
    t = Fraction(0)
    g_S = 4 * t * (1 - t)
    has_gap = g_S > 0
    assert not has_gap
    return f"REJECTED gap claim at t=0: g_S={g_S} == 0"


def neg_N09():
    """Reject false compactness claim for orthonormal Weyl sequence at t_0 = 1/4."""
    t0 = Fraction(1, 4)
    weyl_norm_sq = ((1 - 2 * t0) ** 2) ** 2  # 1/16 > 0 uniformly in n
    tends_to_zero = (weyl_norm_sq == 0)
    assert not tends_to_zero
    return f"REJECTED compactness: ||T e_n||^2 = {weyl_norm_sq} > 0 uniformly in n"


def neg_N10():
    """Reject false constant C = 1 for Chandrasekhar singlet at s = 1/2 (sharp constant is 1 + s^2 = 5/4)."""
    s = Fraction(1, 2)
    u = Fraction(1, 100)
    v = Fraction(100)
    R = (1 + s * s) * (u + v) ** 2 / ((1 + 2 * s * u + u * u) * (1 + 2 * s * v + v * v))
    bounded_by_1 = (R <= 1)
    assert not bounded_by_1
    assert R < 1 + s * s
    return f"REJECTED C=1 at s=1/2, (u,v)=(1/100,100): R={R} > 1 (upper bound 5/4)"


def neg_N11():
    """Reject overly tight rank bound rank(T) <= 2 for m=2 closed-shell Slater determinant."""
    # Construct m=2 real orthonormal orbitals on 4 sites with rank(T) = 3 > 2
    # Use orbitals with non-uniform squares so rank is 3:
    # phi1 = (3/5, 4/5, 0, 0), phi2 = (0, 0, 3/5, 4/5) -> Wait, that's disjoint blocks, rank 2!
    # To get rank 3, mix them:
    # Take orthonormal columns of H4[:2] modified? Better: on 3 sites!
    # phi1 = (2/3, 2/3, 1/3), phi2 = (2/3, -1/3, -2/3) -> check orthonormal!
    phi1 = [Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)]
    phi2 = [Fraction(2, 3), Fraction(-1, 3), Fraction(-2, 3)]
    assert dot(phi1, phi1) == 1 and dot(phi2, phi2) == 1 and dot(phi1, phi2) == 0
    rho = [2 * (phi1[i] ** 2 + phi2[i] ** 2) for i in range(3)]
    # Check all rho[i] > 0; use similarity-equivalent matrix M_ij = rho2_ij / rho_i (same rank as T!)
    M = []
    for i in range(3):
        row = []
        for j in range(3):
            gam = phi1[i] * phi1[j] + phi2[i] * phi2[j]
            rho2_ij = rho[i] * rho[j] - 2 * gam * gam
            row.append(rho2_ij / rho[i])
        M.append(row)
    rk = rank_exact(M)
    fits_bound_2 = (rk <= 2)
    assert not fits_bound_2
    assert rk == 3
    return f"REJECTED rank <= 2 for m=2 closed-shell Slater determinant: exact rank={rk}"


def neg_N12():
    """Reject impossible pointwise constant C = 1/3 < (N-1)/N = 1/2 for N=2."""
    N = Fraction(2)
    C = Fraction(1, 3)
    possible = (C * N * N >= N * (N - 1))
    assert not possible
    return f"REJECTED C={C} for N=2: C*N^2={C*N*N} < N(N-1)={N*(N-1)}"


def neg_N13():
    """Reject neutral-screening lemma for H^- (Z=1, N=2: sum Z_A = N - 1)."""
    # For Z = 1, V_ext(r) = -1/r, repulsion bound = +1/(r - R_1) => sum = R_1 / (r*(r - R_1)) > 0 for all r > R_1!
    R1 = Fraction(1)
    r = Fraction(100)
    val = Fraction(-1) / r + Fraction(1) / (r - R1)
    screened = (val <= 0)
    assert not screened
    return f"REJECTED H^- (Z=1, N=2) screening at r=100: -1/r + 1/(r-1) = {val} > 0"


def neg_N14():
    """Reject corrupted operator violating exact Hilbert-Schmidt deflation identity."""
    # Take N=2 matrix from P06, break symmetry/deflation by perturbing T_perp without matching T
    N = 2
    sr = [Fraction(4, 5), Fraction(3, 5), Fraction(4, 5), Fraction(3, 5)]
    rho = [x * x for x in sr]
    rho2 = [[Fraction(1, 2) * rho[i] * rho[j] for j in range(4)] for i in range(4)]
    T = build_T_from_pair_density(rho2, sr)
    T[0][1] += Fraction(1, 5)  # corrupt T so v0 is no longer an eigenvector
    P0 = [[sr[i] * sr[j] / Fraction(N) for j in range(4)] for i in range(4)]
    T_perp = [[T[i][j] - (N - 1) * P0[i][j] for j in range(4)] for i in range(4)]
    identity_holds = (frob_sq(T) == Fraction((N - 1) ** 2) + frob_sq(T_perp))
    assert not identity_holds
    return f"REJECTED corrupted T: ||T||_HS^2={frob_sq(T)} != 1 + ||T_perp||_HS^2={1 + frob_sq(T_perp)}"


# ---------------------------------------------------------------------------
# Revision 2 (2026-12-28): certificates for the corrected Theorems 5 and 6.
# ---------------------------------------------------------------------------


def chandra_f(s, u, v):
    """f(u,v) = (u+v)^2 / ((1+2su+u^2)(1+2sv+v^2)); the pair ratio is (1+s^2) f(u,v)."""
    return (u + v) ** 2 / ((1 + 2 * s * u + u * u) * (1 + 2 * s * v + v * v))


def chandra_discrete(phi1, phi2):
    """Exact rho, rho_2 of the Chandrasekhar singlet built from positive unit vectors (unit cell volumes)."""
    s = dot(phi1, phi2)
    n = len(phi1)
    rho = [(phi1[i] ** 2 + 2 * s * phi1[i] * phi2[i] + phi2[i] ** 2) / (1 + s * s) for i in range(n)]
    rho2 = [[(phi1[i] * phi2[j] + phi2[i] * phi1[j]) ** 2 / (1 + s * s) for j in range(n)] for i in range(n)]
    return s, rho, rho2


def cert_P21():
    """Theorem 6(b): the bound 1+s^2 is a supremum only if phi_2/phi_1 has essential infimum 0 and supremum infinity."""
    # If u, v >= m > 0 then (1+uv)/(u+v) >= m/2, hence f <= 1/(1+s m) < 1; if u, v <= Mx then f <= 1/(1+s/Mx).
    cnt = 0
    for s in [Fraction(1, 4), Fraction(1, 2), Fraction(64, 125), Fraction(1)]:
        for m in [Fraction(1, 8), Fraction(1, 3), Fraction(1), Fraction(2)]:
            pts = [m, m + Fraction(1, 7), 2 * m, m + 3, m + 50, m + 1000]
            for u in pts:
                for v in pts:
                    assert (1 + u * v) / (u + v) >= m / 2
                    assert chandra_f(s, u, v) <= 1 / (1 + s * m)
                    cnt += 1
        for Mx in [Fraction(1, 2), Fraction(2), Fraction(8)]:
            pts = [Fraction(1, 1000), Fraction(1, 7), Mx / 2, Mx]
            for u in pts:
                for v in pts:
                    assert (1 + u * v) / (u + v) >= 1 / (2 * Mx)
                    assert chandra_f(s, u, v) <= 1 / (1 + s / Mx)
                    cnt += 1
    # Identical orbitals (s = 1): the ratio is identically 1/2, far below 1 + s^2 = 2.
    phi = [Fraction(1, 2)] * 4
    s1, rho, rho2 = chandra_discrete(phi, phi)
    assert s1 == 1
    assert all(rho2[i][j] == Fraction(1, 2) * rho[i] * rho[j] for i in range(4) for j in range(4))
    # Bounded ratio set {3/4, 4/3}: maximal ratio is strictly below 1 + s^2.
    p1 = [Fraction(3, 5), Fraction(4, 5)]
    p2 = [Fraction(4, 5), Fraction(3, 5)]
    s2, rho_b, rho2_b = chandra_discrete(p1, p2)
    assert s2 == Fraction(24, 25)
    rmax = max(rho2_b[i][j] / (rho_b[i] * rho_b[j]) for i in range(2) for j in range(2))
    assert rmax < 1 + s2 * s2
    return (f"f <= 1/(1+s m) and f <= 1/(1+s/M) on {cnt} exact grid points; identical orbitals: ratio == 1/2 "
            f"everywhere (not 2); ratio set {{3/4,4/3}} at s=24/25: max ratio {rmax} < 1+s^2={1 + s2 * s2}")


def cert_P22():
    """Theorem 6(c): exact supremum (1+s^2)/(1+2sm+m^2), m=(beta/alpha)^{3/2}, for the 1s pair."""
    # cases (alpha, beta, sqrt(beta/alpha)); u = phi_beta/phi_alpha = m e^{(alpha-beta)|r|} ranges over [m, inf).
    cases = [
        (Fraction(4), Fraction(1), Fraction(1, 2)),
        (Fraction(9), Fraction(1), Fraction(1, 3)),
        (Fraction(9), Fraction(4), Fraction(2, 3)),
        (Fraction(16), Fraction(9), Fraction(3, 4)),
    ]
    out = []
    for alpha, beta, r in cases:
        assert r * r == beta / alpha
        m = r ** 3
        s = 8 * (alpha * beta) * r * alpha / (alpha + beta) ** 3  # 8 (alpha beta)^{3/2}/(alpha+beta)^3
        assert s == 8 * m / (1 + r * r) ** 3
        assert 0 < m < s <= 1 and s * m < 1
        c = 1 + 2 * s * m + m * m
        p = 2 * (s + m)
        K = c * (c - 4 * m * m)
        L = 2 * c * (s - m)
        M = p * p - 2 * c
        # Bidegree-(2,2) identity in (a,b) = (u-m, v-m), checked on a 3x3 grid (determines it) plus extra points.
        pts = [(Fraction(i), Fraction(j)) for i in range(3) for j in range(3)]
        pts += [(Fraction(1, 3), Fraction(7, 2)), (Fraction(11), Fraction(2, 9))]
        for a, b in pts:
            u = m + a
            v = m + b
            lhs = (1 + 2 * s * u + u * u) * (1 + 2 * s * v + v * v) - c * (u + v) ** 2
            rhs = K + L * (a + b) + M * a * b + p * a * b * (a + b) + a * a * b * b
            assert lhs == rhs
        # Nonnegativity for a, b >= 0: K + M x + x^2 >= 0 (x = ab) and L, p >= 0.
        assert K > 0 and L >= 0 and p > 0
        assert M >= 0 or M * M <= 4 * K
        # Approach along u = m, v -> infinity: 1/c - f(m, v) = (1 + 2(s-m)v - m^2)/(c(1+2sv+v^2)) -> 0.
        prev = None
        for e in range(1, 7):
            v = Fraction(10) ** e
            gap = 1 / c - chandra_f(s, m, v)
            assert gap == (1 + 2 * (s - m) * v - m * m) / (c * (1 + 2 * s * v + v * v))
            assert gap > 0
            if prev is not None:
                assert gap < prev
            prev = gap
        assert prev < Fraction(1, 10 ** 5)
        sup_ratio = (1 + s * s) / c
        assert sup_ratio < 1 + s * s
        out.append(f"({alpha},{beta}): m={m}, s={s}, sup ratio={sup_ratio} < 1+s^2={1 + s * s}")
    return "; ".join(out)


def cert_P23():
    """Theorem 6(b), Gaussian example: if phi_2/phi_1 has range (0, inf), the ratio tends to 1+s^2."""
    # f(e, 1/e) = ((1+e^2)/(1+2se+e^2))^2 exactly, and 1 - f(e,1/e) <= 4 s e.
    for s in [Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)]:
        for k in range(1, 6):
            e = Fraction(1, 10 ** k)
            f = chandra_f(s, e, 1 / e)
            assert f == ((1 + e * e) / (1 + 2 * s * e + e * e)) ** 2
            assert 0 < 1 - f <= 4 * s * e
    return "1 - f(e,1/e) <= 4 s e for s in {1/4,1/2,3/4,9/10}, e = 10^-1..10^-5: constant 1+s^2 optimal for each s<1"


def tiled_T(blocks):
    """Exact discretized T on a union of cubes; blocks = list of (p_n, chi_a, chi_b, t_n), cells of unit volume."""
    dim = sum(len(ca) + len(cb) for _, ca, cb, _ in blocks)
    T = [[Fraction(0)] * dim for _ in range(dim)]
    rho = [Fraction(0)] * dim
    off = 0
    spans = []
    for p, ca, cb, t in blocks:
        chi1 = list(ca) + [Fraction(0)] * len(cb)  # positive on half 1 only
        chi2 = [Fraction(0)] * len(ca) + list(cb)  # positive on half 2 only
        d = len(chi1)
        q1 = [t * chi1[i] ** 2 + (1 - t) * chi2[i] ** 2 for i in range(d)]
        q2 = [(1 - t) * chi1[i] ** 2 + t * chi2[i] ** 2 for i in range(d)]
        sq = [chi1[i] + chi2[i] for i in range(d)]  # sqrt(rho/p) exactly (disjoint supports)
        for i in range(d):
            rho[off + i] = p * (chi1[i] ** 2 + chi2[i] ** 2)
            for j in range(d):
                rho2 = p * (q1[i] * q2[j] + q2[i] * q1[j])
                T[off + i][off + j] = rho2 / (p * sq[i] * sq[j])
        spans.append((off, d, chi1, chi2, t))
        off += d
    return T, rho, spans


def cert_P24():
    """Repaired Theorem 5 (N=2): tiled cubes, smooth half-cube orbitals, rho > 0 a.e., p_n-independent 2x2 blocks."""
    ca = [Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)]
    cb = [Fraction(2, 3), Fraction(1, 3), Fraction(2, 3)]
    assert dot(ca, ca) == 1 and dot(cb, cb) == 1
    ts = [Fraction(0), Fraction(1, 4), Fraction(1, 3), Fraction(3, 4)]
    for raw in ([Fraction(1, 1 << (n * n)) for n in range(4)], [Fraction(1, 4)] * 4):
        Z = sum(raw)
        ps = [x / Z for x in raw]
        T, rho, spans = tiled_T([(ps[n], ca, cb, ts[n]) for n in range(4)])
        assert all(x > 0 for x in rho)  # every cell of every half carries density: rho > 0 a.e.
        for off, d, chi1, chi2, t in spans:
            for i in range(len(T)):
                for j in range(len(T)):
                    if (off <= i < off + d) != (off <= j < off + d) and (off <= i < off + d):
                        assert T[i][j] == 0 and T[j][i] == 0  # no coupling between different cubes
            e1 = [Fraction(0)] * len(T)
            e2 = [Fraction(0)] * len(T)
            for i in range(d):
                e1[off + i] = chi1[i]
                e2[off + i] = chi2[i]
            vp = [e1[i] + e2[i] for i in range(len(T))]
            vm = [e1[i] - e2[i] for i in range(len(T))]
            lam = -((1 - 2 * t) ** 2)
            assert mat_vec(T, vp) == vp
            assert mat_vec(T, vm) == [lam * x for x in vm]
            blk = [row[off:off + d] for row in T[off:off + d]]
            assert frob_sq(blk) == 1 + lam * lam  # rank 2: T vanishes on the rest of L^2(Q_n)
    return "4 tiled cubes, 2 decay profiles: rho>0 on every cell, eigenpairs (1, -(1-2t)^2) per cube, ||block||_HS^2 = 1+(1-2t)^4, no cross-cube coupling"


def cert_P25():
    """Repaired Theorem 5 (N=3): three slabs per cube, Slater determinant, T sqrt(rho_n) = 2 sqrt(rho_n) per cube."""
    N = 3
    chis = [[Fraction(3, 5), Fraction(4, 5)], [Fraction(4, 5), Fraction(3, 5)], [Fraction(5, 13), Fraction(12, 13)]]
    d = 2 * N
    orbs = []
    for j in range(N):
        v = [Fraction(0)] * d
        v[2 * j] = chis[j][0]
        v[2 * j + 1] = chis[j][1]
        orbs.append(v)
    for a in range(N):
        for b in range(N):
            assert dot(orbs[a], orbs[b]) == (1 if a == b else 0)
    sq = [sum(o[i] for o in orbs) for i in range(d)]  # sqrt(rho_n) exactly (disjoint slabs)
    rho_n = [sum(o[i] ** 2 for o in orbs) for i in range(d)]
    assert all(sq[i] ** 2 == rho_n[i] > 0 for i in range(d))
    gam = [[sum(o[i] * o[j] for o in orbs) for j in range(d)] for i in range(d)]
    rho2_n = [[rho_n[i] * rho_n[j] - gam[i][j] ** 2 for j in range(d)] for i in range(d)]  # same-spin Slater determinant
    assert all(sum(rho2_n[i][j] for j in range(d)) == (N - 1) * rho_n[i] for i in range(d))
    ps = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)]
    dim = 3 * d
    T = [[Fraction(0)] * dim for _ in range(dim)]
    for n, p in enumerate(ps):
        for i in range(d):
            for j in range(d):
                T[n * d + i][n * d + j] = (p * rho2_n[i][j]) / (p * sq[i] * sq[j])
    for n in range(3):
        v = [Fraction(0)] * dim
        for i in range(d):
            v[n * d + i] = sq[i]
        assert mat_vec(T, v) == [(N - 1) * x for x in v]
    return "N=3: rho_n > 0 on all slab cells, T sqrt(rho_n) = 2 sqrt(rho_n) in each of 3 cubes, independent of p_n"


def neg_N15():
    """Reject the old sharpness claim of Theorem 6 at s = 1 (identical orbitals)."""
    phi = [Fraction(1, 2)] * 4
    s, rho, rho2 = chandra_discrete(phi, phi)
    sup_ratio = max(rho2[i][j] / (rho[i] * rho[j]) for i in range(4) for j in range(4))
    old_claim = (sup_ratio == 1 + s * s)
    assert not old_claim
    return f"REJECTED sup ratio = 1+s^2 = 2 at s=1: actual ratio is {sup_ratio} everywhere"


def neg_N16():
    """Reject the old sharpness claim for the 1s pair (alpha,beta)=(4,1): u >= m = 1/8 forbids u -> 0."""
    m = Fraction(1, 8)
    s = Fraction(64, 125)
    c = 1 + 2 * s * m + m * m
    certified_sup = (1 + s * s) / c
    old_claim = (certified_sup == 1 + s * s)
    assert not old_claim
    assert m > 0
    return f"REJECTED sup = 1+s^2 = {1 + s * s} for 1s pair (4,1): certified sup = {certified_sup}"


def neg_N17():
    """Reject the Revision-1 Theorem 5 construction: compact bumps leave rho = 0 on a set of positive measure."""
    # Model of the old cube (0,2)^3 cut into 4 cells: chi_1 on cell 0, chi_2 on cell 2, cells 1 and 3 empty;
    # plus the gap between non-tiling translates. Then rho_Psi > 0 a.e. (needed to define T_Psi) fails.
    chi1 = [Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
    chi2 = [Fraction(0), Fraction(0), Fraction(1), Fraction(0)]
    rho = [chi1[i] ** 2 + chi2[i] ** 2 for i in range(4)]
    zero_measure = sum(Fraction(2) for x in rho if x == 0)  # each cell has volume 2
    positive_ae = (zero_measure == 0)
    assert not positive_ae
    return f"REJECTED old Theorem 5 density: rho = 0 on cells of total volume {zero_measure} > 0 (rho > 0 a.e. fails)"


def main():
    positives = [
        ("P01", cert_P01),
        ("P02", cert_P02),
        ("P03", cert_P03),
        ("P04", cert_P04),
        ("P05", cert_P05),
        ("P06", cert_P06),
        ("P07", cert_P07),
        ("P08", cert_P08),
        ("P09", cert_P09),
        ("P10", cert_P10),
        ("P11", cert_P11),
        ("P12", cert_P12),
        ("P13", cert_P13),
        ("P14", cert_P14),
        ("P15", cert_P15),
        ("P16", cert_P16),
        ("P17", cert_P17),
        ("P18", cert_P18),
        ("P19", cert_P19),
        ("P20", cert_P20),
        ("P21", cert_P21),
        ("P22", cert_P22),
        ("P23", cert_P23),
        ("P24", cert_P24),
        ("P25", cert_P25),
    ]
    negatives = [
        ("N01", neg_N01),
        ("N02", neg_N02),
        ("N03", neg_N03),
        ("N04", neg_N04),
        ("N05", neg_N05),
        ("N06", neg_N06),
        ("N07", neg_N07),
        ("N08", neg_N08),
        ("N09", neg_N09),
        ("N10", neg_N10),
        ("N11", neg_N11),
        ("N12", neg_N12),
        ("N13", neg_N13),
        ("N14", neg_N14),
        ("N15", neg_N15),
        ("N16", neg_N16),
        ("N17", neg_N17),
    ]

    print("=== PC-90887 EXACT RATIONAL/INTEGER CERTIFICATE VERIFIER ===")
    print("Arithmetic: pure Python 3 stdlib int/Fraction (zero floats); fail-closed on -O.")
    print()

    pos_pass = 0
    for name, fn in positives:
        msg = fn()
        pos_pass += 1
        print(f"[PASS {name}] {msg}")

    print()
    neg_pass = 0
    for name, fn in negatives:
        msg = fn()
        neg_pass += 1
        print(f"[PASS {name} (adversarial negative control)] {msg}")

    print()
    print(f"SUMMARY: {pos_pass}/{len(positives)} positive certificates passed; "
          f"{neg_pass}/{len(negatives)} adversarial negative controls passed; "
          f"TOTAL {pos_pass + neg_pass}/{len(positives) + len(negatives)} (100%).")


if __name__ == "__main__":
    main()
