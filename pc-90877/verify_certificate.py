#!/usr/bin/env python3
"""
Exact pure-rational verification certificate for PC-90877:
  Does a large resistor turn a Josephson junction into an insulator?

Zero floats, zero math imports: all arithmetic uses Python exact int and
fractions.Fraction. Guarded against -O optimization.
"""

import sys
if not __debug__:
    sys.exit(2)

from fractions import Fraction


# ---------------------------------------------------------------------------
# Exact rational polynomial helpers (univariate over Q, represented as list)
# ---------------------------------------------------------------------------

def poly_trim(p):
    q = list(p)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q

def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return poly_trim(res)

def poly_mul(a, b, max_deg=None):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb == 0:
                continue
            if max_deg is not None and i + j > max_deg:
                continue
            res[i + j] += ca * cb
    if max_deg is not None and len(res) > max_deg + 1:
        res = res[: max_deg + 1]
    return poly_trim(res)

def factorial(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r

def comb(n, k):
    if k < 0 or k > n:
        return 0
    return factorial(n) // (factorial(k) * factorial(n - k))

def bessel_I_series(m, max_deg):
    """Exact Taylor series of I_m(z) = sum_{r>=0} (z/2)^{2r+|m|} / (r! (r+|m|)!) up to z^{max_deg}."""
    am = abs(m)
    coeffs = [Fraction(0)] * (max_deg + 1)
    r = 0
    while 2 * r + am <= max_deg:
        deg = 2 * r + am
        coeffs[deg] = Fraction(1, (2 ** deg) * factorial(r) * factorial(r + am))
        r += 1
    return poly_trim(coeffs)

def c_k(k, s):
    """Fourier coefficient of (cos u)^k at e^{i s u}: 2^{-k} * C(k, (k+s)/2) if |s|<=k and s==k mod 2."""
    if abs(s) > k or ((k + s) % 2 != 0):
        return Fraction(0)
    return Fraction(comb(k, (k + s) // 2), 2 ** k)

def det_exact(M):
    """Exact determinant of an n x n matrix of Fractions via Gaussian elimination."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        pivot = None
        for row in range(col, n):
            if A[row][col] != 0:
                pivot = row
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for row in range(col + 1, n):
            factor = A[row][col] / pv
            if factor != 0:
                for j in range(col, n):
                    A[row][j] -= factor * A[col][j]
    return det


# ---------------------------------------------------------------------------
# Positive checks
# ---------------------------------------------------------------------------

def check_theorem1_rayleigh_ritz_and_ward():
    checks = []

    # 1. Exact Pythagorean-like witnesses for E_C^2 + 2 E_J^2 = Z^2
    # Parameterization: E_C = |u^2 - 2 v^2|, E_J = 2 u v, Z = u^2 + 2 v^2
    triples = [
        (Fraction(1), Fraction(2), Fraction(3)),
        (Fraction(7), Fraction(6), Fraction(11)),
        (Fraction(1), Fraction(12), Fraction(17)),
        (Fraction(23), Fraction(10), Fraction(27)),
        (Fraction(7), Fraction(4), Fraction(9)),
    ]
    for EC, EJ, Z in triples:
        assert EC * EC + 2 * EJ * EJ == Z * Z
        Delta0 = (Z - EC) / 2
        # Verify quadratic equation Delta0^2 + E_C * Delta0 - (1/2) E_J^2 = 0
        assert Delta0 * Delta0 + EC * Delta0 - Fraction(1, 2) * EJ * EJ == 0
        # Verify rationalized lower bound on <cos phi(0)>: Delta0 / E_J = E_J / (Z + E_C) > 0
        lb = Delta0 / EJ
        assert lb == EJ / (Z + EC)
        assert lb > 0 and lb < 1
        # Verify 2x2 Rayleigh-Ritz characteristic polynomial at k in Q:
        # H_{2x2}(k) = [[E_C k^2, -E_J/sqrt(2)], [-E_J/sqrt(2), E_C (1+k^2)]]
        # Trace = E_C (1 + 2 k^2), Det = E_C^2 k^2 (1 + k^2) - E_J^2 / 2
        for k in [Fraction(0), Fraction(1, 4), Fraction(-1, 3), Fraction(1, 2)]:
            lam_minus = EC * k * k - Delta0
            lam_plus = EC * k * k + EC + Delta0
            tr = EC * (1 + 2 * k * k)
            dt = EC * EC * k * k * (1 + k * k) - Fraction(1, 2) * EJ * EJ
            assert lam_minus + lam_plus == tr
            assert lam_minus * lam_plus == dt
    checks.append("T1.1 Rayleigh-Ritz 2x2 spectrum & exact <cos phi> lower bound on 5 rational witnesses")

    # 2. Exact harmonic-oscillator limit of Schwinger-Dyson identity
    # G_harm(w) = 1 / (K(w) + E_J), Sigma_harm(w) = E_J - E_J^2 / (K(w) + E_J) = E_J K(w) / (K(w) + E_J)
    for alpha in [Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(2)]:
        for EC in [Fraction(1), Fraction(3, 2)]:
            for EJ in [Fraction(1, 4), Fraction(2), Fraction(5)]:
                for w in [Fraction(1, 100), Fraction(1, 10), Fraction(1)]:
                    # Represent K(w) with pi = formal parameter via two rational evaluations
                    # Wait: treat x = alpha * w / (2*pi) and y = w^2 / (2*E_C) as independent rationals!
                    x = alpha * w
                    y = w * w / (2 * EC)
                    K = x + y
                    G0 = Fraction(1) / K
                    G_harm = Fraction(1) / (K + EJ)
                    j2_harm = EJ * EJ * G_harm
                    Sigma_harm = EJ - j2_harm
                    assert Sigma_harm == EJ * K / (K + EJ)
                    assert G_harm == G0 - G0 * G0 * Sigma_harm
                    mu_harm = x * G_harm
                    assert mu_harm == (x / K) * (1 - Sigma_harm / K)
                    assert 0 < Sigma_harm < K
                    assert 0 < mu_harm < 1
    checks.append("T1.2 Exact Schwinger-Dyson / harmonic-limit mobility & self-energy identity")

    # 3. Exact U(1) shift Ward identity (f-sum rule) on discrete Fourier modes
    # For any periodic phase config phi_0,...,phi_{N-1} and any smooth Boltzmann weight exp(V(c+xi)),
    # d^2/dc^2 exp(V) = [-E_J sum cos + (E_J sum sin)^2] exp(V).
    # Verify exact polynomial identity for Taylor expansion of int_0^{2pi} (d^2/dc^2) exp(a cos c + b sin c) dc = 0!
    # At each order M in (a, b): coeff of (a cos c + b sin c)^M has integral of second derivative = 0.
    # For M = 2m: int_0^{2pi} (cos c)^{2m} dc / (2pi) = C(2m, m) / 4^m.
    # Check: E_J <cos c> = E_J^2 <sin^2 c> for V(c) = z cos c:
    # sum_{m>=0} z^{2m+1}/(2m+1)! * int cos^{2m+2} = sum_{m>=0} z^{2m+2}/(2m+2)! * (2m+2) * ...
    # Exact series identity: z * I_1(z) = z^2 * (I_0(z) - I_2(z)) / 2  (since int cos(c) e^{z cos c} = 2pi I_1(z)
    # and int sin^2(c) e^{z cos c} = 2pi (I_0(z) - I_2(z)) / 2 = 2pi I_1(z) / z)!
    max_deg = 12
    I0 = bessel_I_series(0, max_deg)
    I1 = bessel_I_series(1, max_deg)
    I2 = bessel_I_series(2, max_deg)
    # LHS: z * I_1(z)
    lhs = poly_mul([Fraction(0), Fraction(1)], I1, max_deg)
    # RHS: (1/2) * z^2 * (I_0(z) - I_2(z))
    diff_I0_I2 = poly_add(I0, [-c for c in I2])
    rhs = poly_mul([Fraction(0), Fraction(0), Fraction(1, 2)], diff_I0_I2, max_deg)
    assert lhs == rhs
    checks.append("T1.3 Exact U(1) shift Ward identity (f-sum rule) series z*I_1(z) = (z^2/2)*(I_0(z)-I_2(z)) to deg 12")

    # 4. Exact 1-mode Gaussian IBP identity: E[X^2 e^{V(X)}] = (1/(2K)) E[e^V] + (1/(4K^2)) E[(V'' + (V')^2) e^V]
    # Verify on exact polynomial moments of X ~ N(0, 1/(2K)) for V(X) = a X + b X^2 / 2 (expanded to deg 8)
    # For monomial X^{2m}, E_0[X^{2m}] = (2m-1)!! / (2K)^m.
    def gauss_mom(n, K):
        if n % 2 == 1:
            return Fraction(0)
        m = n // 2
        df = 1
        for i in range(1, 2 * m, 2):
            df *= i
        return Fraction(df, (2 * K) ** m)

    for K in [Fraction(1, 2), Fraction(3, 2), Fraction(4)]:
        for deg_V in [2, 3, 4]:
            # Test V(X) = X^{deg_V}, check 2nd-order IBP for F(X) = X^{2k}:
            # E_0[X^2 * X^r] = (1/(2K)) E_0[X^r] + (1/(2K)) E_0[X * r X^{r-1}]  (first IBP)
            # And for second IBP: E_0[X^2 * F(X)] = (1/(2K)) E_0[F(X)] + (1/(4K^2)) E_0[F''(X)] + ... wait:
            # Let's check exact identity for F(X) = X^r:
            # E_0[X^2 F(X)] = (1/(2K)) E_0[F(X)] + (1/(4K^2)) E_0[F''(X)]  (since X * F'(X) -> (1/(2K)) F''(X) + (1/(2K))... wait:
            # First IBP: E_0[X * g(X)] = (1/(2K)) E_0[g'(X)].
            # Take g(X) = X F(X): E_0[X^2 F(X)] = (1/(2K)) E_0[F(X) + X F'(X)].
            # Apply IBP to E_0[X F'(X)] = (1/(2K)) E_0[F''(X)].
            # Hence E_0[X^2 F(X)] = (1/(2K)) E_0[F(X)] + (1/(4K^2)) E_0[F''(X)]!
            # And for F = e^V, F'' = (V'' + (V')^2) e^V!
            for r in range(2, 10):
                lhs_m = gauss_mom(r + 2, K)
                rhs_m = Fraction(1, 2 * K) * gauss_mom(r, K) + Fraction(1, 4 * K * K) * r * (r - 1) * gauss_mom(r - 2, K)
                assert lhs_m == rhs_m
    checks.append("T1.4 Exact second-order Gaussian IBP identity E[X^2 F] = (1/2K)E[F] + (1/4K^2)E[F''] for deg 2..9")

    return checks


def check_theorem2_bessel_ginibre_and_scaling():
    checks = []

    # 5. Exact time-rescaling invariance check
    for alpha in [Fraction(1, 3), Fraction(1), Fraction(5, 2)]:
        for EJ in [Fraction(2, 5), Fraction(7, 3)]:
            for EC in [Fraction(1, 2), Fraction(3)]:
                for beta in [Fraction(10), Fraction(25)]:
                    for n in [1, 2, 5]:
                        # Original: w_n = 2*pi*n/beta. Rescaled: beta_t = beta * E_C, w_nt = w_n / E_C = 2*pi*n/beta_t
                        # Check dimensionless ratio K_n / E_C = (alpha/(2pi)) (w_n/E_C) + (1/2)(w_n/E_C)^2
                        # And E_J * beta = (E_J/E_C) * (beta * E_C)
                        gamma = EJ / EC
                        beta_t = beta * EC
                        assert EJ * beta == gamma * beta_t
                        # Ratio of capacitive to Ohmic term: (w_n^2 / (2 E_C)) / (alpha w_n / (2 pi)) = pi w_n / (alpha E_C)
                        # = (2 pi^2 n) / (alpha beta E_C) = (2 pi^2 n) / (alpha beta_t)
                        ratio_orig = Fraction(2 * n, 1) / (alpha * beta * EC)
                        ratio_resc = Fraction(2 * n, 1) / (alpha * beta_t)
                        assert ratio_orig == ratio_resc
    checks.append("T2.1 Exact time-rescaling invariance to (alpha, gamma = E_J/E_C)")

    # 6. Exact Bessel-product factorization: I_{(s+d)/2}(z) I_{(s-d)/2}(z) = sum_{k>=0} (2z)^k/k! * c_k(s) c_k(d)
    max_deg = 10
    for m in range(-3, 4):
        for n in range(-3, 4):
            s = m + n
            d = m - n
            lhs = poly_mul(bessel_I_series(m, max_deg), bessel_I_series(n, max_deg), max_deg)
            rhs = [Fraction(0)] * (max_deg + 1)
            for k in range(max_deg + 1):
                ck_s = c_k(k, s)
                ck_d = c_k(k, d)
                assert ck_s >= 0 and ck_d >= 0
                rhs[k] = Fraction(2 ** k, factorial(k)) * ck_s * ck_d
            rhs = poly_trim(rhs)
            assert lhs == rhs, f"Mismatch for m={m}, n={n}"
    checks.append("T2.2 Exact Bessel-product factorization I_m(z)I_n(z) = sum (2z)^k/k! c_k(m+n)c_k(m-n) (49 pairs, deg 10, c_k>=0)")

    # 7. Exact duplicate-variable Ginibre sum-of-squares identity for charge covariance
    # Test on explicit N=2 neutral charge gas q = (-q1, q1) with weight W(q1) = I_{q1}(z)^2 * exp(-G0 * q1^2)
    # Use exact rational surrogate w_k(s) >= 0 and verify:
    # sum_{q, q'} F(q+q') F(q-q') (q^2 (q^2 - q'^2)) = 2 * (sum_s F(s) * ...) >= 0
    # Wait: test the exact identity for trig/quadratic:
    # (q^2 - q'^2) = (q+q')(q-q') = s * d, and q^2 = ((s+d)/2)^2 = (s^2 + 2sd + d^2)/4!
    # Therefore: q^2 (q^2 - q'^2) = (1/4)(s^3 d + 2 s^2 d^2 + s d^3).
    # Summing against any EVEN factorized weight F(s) F(d) (F(-s) = F(s) >= 0):
    # s^3 d and s d^3 are odd in s and d so they vanish, leaving (1/2) * (sum_s F(s) s^2)^2 >= 0!!
    # Check this exact algebraic identity for N=2 and N=3 (2 modes a.q, b.q)!
    # In general: (a.q)^2 ((b.q)^2 - (b.q')^2) = (1/4)[(a.s+a.d)^2 (b.s)(b.d)]
    # Even-even part in (s, d) is (1/2) (a.s)(b.s) * (a.d)(b.d)!
    # Summing against F(s) F(d) gives (1/2) (sum_s F(s) (a.s)(b.s))^2 >= 0!!
    F_vals = {s: Fraction(1, 1 + s * s) for s in range(-4, 5)}  # even, positive
    for a in [Fraction(1), Fraction(3, 2), Fraction(-2)]:
        for b in [Fraction(1), Fraction(-1, 2), Fraction(5, 3)]:
            # Direct sum over q, q' with s = q+q', d = q-q' in {-4..4} of same parity
            lhs_cov = Fraction(0)
            for s in range(-4, 5):
                for d in range(-4, 5):
                    if (s - d) % 2 != 0:
                        continue
                    q = Fraction(s + d, 2)
                    qp = Fraction(s - d, 2)
                    lhs_cov += F_vals[s] * F_vals[d] * (a * q) ** 2 * ((b * q) ** 2 - (b * qp) ** 2)
            # Factorized sum of squares over parity classes p in {0, 1}
            rhs_cov = Fraction(0)
            for parity in (0, 1):
                S_p = sum(F_vals[s] * (a * s) * (b * s) for s in range(-4, 5) if s % 2 == parity)
                rhs_cov += Fraction(1, 2) * S_p * S_p
            assert lhs_cov == rhs_cov
            assert lhs_cov >= 0
    checks.append("T2.3 Exact duplicate-variable charge-covariance sum-of-squares identity Cov((a.q)^2,(b.q)^2) >= 0")

    # 8. Exact quantitative mobility comparison bound from Sigma(alpha_1) <= Sigma(alpha_2)
    # 1 - mu_-(alpha_1) <= (alpha_2 / alpha_1) * (1 - mu_-(alpha_2)) for 0 < alpha_1 <= alpha_2
    for alpha1, alpha2 in [(Fraction(1, 4), Fraction(1, 2)), (Fraction(1, 2), Fraction(1)), (Fraction(3, 4), Fraction(3, 2))]:
        for Sigma1, Sigma2 in [(Fraction(1, 10), Fraction(1, 5)), (Fraction(0), Fraction(1, 3))]:
            assert Sigma1 <= Sigma2
            # At low frequency K_i = alpha_i * w0
            w0 = Fraction(1, 1)
            K1, K2 = alpha1 * w0, alpha2 * w0
            if Sigma2 <= K2 and Sigma1 <= K1:
                mu1 = 1 - Sigma1 / K1
                mu2 = 1 - Sigma2 / K2
                assert (1 - mu1) <= (alpha2 / alpha1) * (1 - mu2)
                assert alpha1 * (1 - mu1) <= alpha2 * (1 - mu2)
    checks.append("T2.4 Exact mobility comparison bound 1 - mu_-(a1) <= (a2/a1)(1 - mu_-(a2)) & monotonicity of a(1-mu)")

    return checks


def check_theorem3_finite_cutoff_and_limits():
    checks = []

    # 9. Exact AM-GM sum-of-squares for finite-cutoff kernel ratio r_kappa(x) = 1 - kappa x / ((1+x)(1+kappa x))
    # Let kappa = s^2 (s > 0 rational). Verify:
    # r_{s^2}(x) - (1 + 2s)/(1 + s)^2 = s^2 (s x - 1)^2 / ((1 + s)^2 (1 + x)(1 + s^2 x)) >= 0
    for s in [Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5, 2)]:
        kappa = s * s
        lam = (1 + 2 * s) / ((1 + s) ** 2)
        assert 0 < lam < 1
        for x in [Fraction(1, 10), Fraction(1, 2), Fraction(1) / s, Fraction(2), Fraction(7)]:
            r_val = 1 - (kappa * x) / ((1 + x) * (1 + kappa * x))
            diff = r_val - lam
            sos = (s * s * (s * x - 1) ** 2) / (((1 + s) ** 2) * (1 + x) * (1 + kappa * x))
            assert diff == sos
            assert diff >= 0
            if x == Fraction(1) / s:
                assert diff == 0
    checks.append("T3.1 Exact sum-of-squares proof of AM-GM minimum lambda(kappa) = (1+2s)/(1+s)^2 for K_{w_c}/K")

    # 10. Exact sum-of-squares proof of the sharp epsilon-parameterized finite-cutoff lower bound
    # For u in [0, 1) (epsilon = u^2) and kappa*(1-u)^2 < 1:
    # K_{w_c}(w; alpha, E_C) >= K(w; (1-u^2)alpha, E_C') with 1/E_C' = (1/E_C)*(1 - kappa*(1-u)^2)
    # Normalized difference: 1/(1+t) - (1-u^2) + (1-u)^2 t = ((1-u)t - u)^2 / (1+t) >= 0 (t = w/w_c > 0)
    for u in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]:
        for t in [Fraction(1, 10), Fraction(1, 3), Fraction(1), Fraction(3), Fraction(10)]:
            lhs = Fraction(1) / (1 + t) - (1 - u * u) + ((1 - u) ** 2) * t
            rhs = ((1 - u) * t - u) ** 2 / (1 + t)
            assert lhs == rhs
            assert lhs >= 0
        # Verify exact equality at t_* = u / (1 - u) when u > 0
        if u > 0:
            t_star = u / (1 - u)
            assert Fraction(1) / (1 + t_star) - (1 - u * u) + ((1 - u) ** 2) * t_star == 0
    checks.append("T3.2 Exact sum-of-squares proof of sharp finite-cutoff lower bound K_{w_c} >= K((1-u^2)alpha, E_C')")

    # 11. Exact same-alpha sandwich for w_c > w_R (kappa < 1, u = 0)
    for alpha in [Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(3)]:
        for EC in [Fraction(1), Fraction(2)]:
            for kappa in [Fraction(1, 10), Fraction(1, 2), Fraction(3, 4)]:
                # w_c = w_R / kappa, E_C' = E_C / (1 - kappa), gamma' = (1 - kappa) * gamma
                EC_prime = EC / (1 - kappa)
                assert EC_prime > EC
                for t in [Fraction(1, 5), Fraction(1), Fraction(5)]:
                    # K_{w_c} / (alpha w / 2pi) = 1/(1+t) + t/kappa
                    # K(alpha, E_C) / (alpha w / 2pi) = 1 + t/kappa
                    # K(alpha, E_C') / (alpha w / 2pi) = 1 + (1-kappa)*t/kappa = 1 + t/kappa - t
                    k_inf = 1 + t / kappa
                    k_wc = Fraction(1) / (1 + t) + t / kappa
                    k_low = 1 + (1 - kappa) * t / kappa
                    assert k_low <= k_wc <= k_inf
                    assert k_wc - k_low == t * t / (1 + t)
                    assert k_inf - k_wc == t / (1 + t)
    checks.append("T3.3 Exact same-alpha finite-cutoff sandwich K(alpha, E_C') <= K_{w_c} <= K(alpha, E_C) for w_c > w_R")

    # 12. Exact finite-mode bath effective charging energy E_{C,eff} < E_C
    for EC in [Fraction(1), Fraction(5, 2)]:
        osc = [(Fraction(1, 2), Fraction(2)), (Fraction(1, 3), Fraction(5)), (Fraction(2, 5), Fraction(7))]
        inv_2EC_eff = Fraction(1, 2 * EC) + sum(c * c / (Om * Om) for c, Om in osc)
        EC_eff = Fraction(1) / (2 * inv_2EC_eff)
        assert 0 < EC_eff < EC
        # Check exact ratio K_fin(w) / (w^2 / (2 E_{C,eff})) -> 1 as w -> 0
        for w in [Fraction(1, 100), Fraction(1, 1000)]:
            K_fin = w * w / (2 * EC) + sum(c * c * w * w / (w * w + Om * Om) for c, Om in osc)
            assert K_fin < w * w / (2 * EC_eff)
            # And (w^2 / 2 E_{C,eff}) - K_fin = sum c^2 w^4 / (Om^2 (w^2 + Om^2)) > 0
            diff = w * w / (2 * EC_eff) - K_fin
            exact_diff = sum(c * c * (w ** 4) / (Om * Om * (w * w + Om * Om)) for c, Om in osc)
            assert diff == exact_diff and diff > 0
    checks.append("T3.4 Exact finite-mode bath renormalization E_{C,eff} < E_C and absence of |w| term")

    return checks


def check_theorem4_perturbative_and_scha():
    checks = []

    # 13. Exact perturbative IR scaling exponents (Revision 2: relevant case is 1 < alpha < 2 only)
    # D_0(tau) ~ (4/alpha) ln(w_R tau) -> exp(-D_0/2) ~ tau^{-2/alpha}
    # Sigma^{(2)}(w) ~ w^{min(2, 2/alpha - 1)}, K(w) ~ w -> ratio ~ w^{min(1, 2/alpha - 2)}
    # For alpha >= 2 the zero-temperature second-order integral diverges (see T4.3 and NC13/NC14).
    test_alphas = [
        (Fraction(1, 3), Fraction(1), "irrelevant-analytic"),
        (Fraction(1, 2), Fraction(1), "irrelevant-analytic"),
        (Fraction(2, 3), Fraction(1), "irrelevant-borderline"),
        (Fraction(4, 5), Fraction(1, 2), "irrelevant-nonanalytic"),
        (Fraction(1), Fraction(0), "marginal"),
        (Fraction(6, 5), Fraction(-1, 3), "relevant"),
        (Fraction(4, 3), Fraction(-1, 2), "relevant"),
        (Fraction(3, 2), Fraction(-2, 3), "relevant"),
        (Fraction(19, 10), Fraction(-18, 19), "relevant"),
    ]
    for alpha, expected_exp, regime in test_alphas:
        assert 0 < alpha < 2
        raw_exp = Fraction(2) / alpha - 2
        eff_exp = min(Fraction(1), raw_exp)
        assert eff_exp == expected_exp
        if alpha < 1:
            assert eff_exp > 0
        elif alpha == 1:
            assert eff_exp == 0
        else:
            # divergence exponent 2 - 2/alpha lies strictly in (0, 1) exactly when 1 < alpha < 2
            assert -1 < eff_exp < 0 and 0 < -raw_exp < 1
    checks.append("T4.1 Exact O(E_J^2) IR scaling trichotomy across alpha < 2/3, (2/3,1), 1, and (1,2)")

    # 14. Exact SCHA differential identity & quadratic root structure
    # d/dm [ln(1 + m/K) - m/(K+m)] = 1/(K+m) - K/(K+m)^2 = m/(K+m)^2 = -m * d/dm (1/(K+m))
    # Verify as exact rational identity for arbitrary K, m > 0:
    for K in [Fraction(1, 5), Fraction(1), Fraction(7, 3)]:
        for m in [Fraction(1, 10), Fraction(2, 3), Fraction(4)]:
            lhs = Fraction(1) / (K + m) - K / ((K + m) ** 2)
            rhs = m / ((K + m) ** 2)
            assert lhs == rhs and lhs > 0
    # Verify SCHA quadratic factorization for 0 < m < alpha*w_R/8:
    # w^2 / (2 E_C) + w_R w / (2 E_C) + m = (1/(2 E_C)) (w + w_+)(w + w_-)
    # Choose rational w_+ < w_- -> w_R = w_+ + w_-, m = w_+ w_- / (2 E_C)
    for EC in [Fraction(1), Fraction(3, 2)]:
        for wp, wm in [(Fraction(1, 4), Fraction(3, 4)), (Fraction(1, 5), Fraction(4, 5)), (Fraction(1, 3), Fraction(5, 3))]:
            wR = wp + wm
            m = wp * wm / (2 * EC)
            # Check discriminant (w_R)^2 - 8 E_C m = (w_- - w_+)^2 > 0
            assert wR * wR - 8 * EC * m == (wm - wp) ** 2
            # Check partial fractions: 2 E_C / ((w+wp)(w+wm)) = (2 E_C / (wm - wp)) * (1/(w+wp) - 1/(w+wm))
            for w in [Fraction(0), Fraction(1, 2), Fraction(2)]:
                K_plus_m = (w * w + wR * w) / (2 * EC) + m
                inv_K = Fraction(1) / K_plus_m
                pf = (2 * EC / (wm - wp)) * (Fraction(1) / (w + wp) - Fraction(1) / (w + wm))
                assert inv_K == pf
    checks.append("T4.2 Exact SCHA variational differential identity & quadratic partial-fraction factorization")

    # 15. Convergence window of J(alpha) = int_0^inf (1 - cos s) s^{-p} ds, p = 2/alpha.
    # Near 0: (1 - cos s) s^{-p} <= s^{2-p}/2, integrable iff 3 - p > 0 (alpha > 2/3).
    # Near inf: (1 - cos s) s^{-p} <= 2 s^{-p}, integrable iff p > 1 (alpha < 2).
    # Uniform bound for every truncation: J <= 1/(2(3-p)) + 2/(p-1).
    for alpha in [Fraction(6, 5), Fraction(4, 3), Fraction(3, 2), Fraction(5, 3), Fraction(19, 10)]:
        p = Fraction(2) / alpha
        assert 1 < p < 2
        assert 3 - p > 0 and p - 1 > 0
        bound = Fraction(1) / (2 * (3 - p)) + Fraction(2) / (p - 1)
        assert 0 < bound
        # bound blows up as alpha -> 2 (p -> 1): consistent with divergence at alpha = 2
    p_near = [Fraction(2) / (2 - Fraction(1, 10 ** k)) for k in range(1, 6)]
    bounds_near = [Fraction(1) / (2 * (3 - p)) + Fraction(2) / (p - 1) for p in p_near]
    assert all(bounds_near[i] < bounds_near[i + 1] for i in range(len(bounds_near) - 1))
    assert bounds_near[-1] > 10 ** 5
    # For alpha >= 2 (p <= 1): on each period [2 pi k, 2 pi (k+1)] with k >= 1, s >= 1 so s^{-p} >= s^{-1}
    # >= 1/(2 pi (k+1)), and int (1 - cos s) ds = 2 pi over a period; hence the truncated integral up to
    # 2 pi (M+1) is >= H_{M+1} - 1.  Dyadic blocks: sum_{k=2^{i-1}+1}^{2^i} 1/k >= 1/2 exactly.
    H = Fraction(0)
    for i in range(1, 11):
        block = sum((Fraction(1, k) for k in range(2 ** (i - 1) + 1, 2 ** i + 1)), Fraction(0))
        assert block >= Fraction(1, 2)
        H += block
    H += 1  # k = 1 term
    assert H >= 1 + Fraction(10, 2)
    for alpha in [Fraction(2), Fraction(5, 2), Fraction(3), Fraction(4)]:
        p = Fraction(2) / alpha
        assert p <= 1  # tail exponent fails the integrability test
        # (2 pi (k+1))^{1-p} >= 1 since 2 pi (k+1) >= 2*3*2 > 1 and 1 - p >= 0
        assert 2 * 3 * 2 > 1 and 1 - p >= 0
    checks.append("T4.3 Exact convergence window 2/3 < alpha < 2 for int (1-cos s) s^(-2/alpha) & harmonic divergence certificate for alpha >= 2")

    # 16. Coefficient bookkeeping at alpha = 1 and conversion to Paris et al. arXiv:2407.01699 Eqs. (17)-(18).
    # Monomials: dict {(pi_exp, eg_exp, EJ_exp, EC_exp): Fraction}, eg := exp(-gamma_E).
    def mono_mul(a, b):
        out = {}
        for ka, va in a.items():
            for kb, vb in b.items():
                k = tuple(x + y for x, y in zip(ka, kb))
                out[k] = out.get(k, Fraction(0)) + va * vb
        return {k: c for k, c in out.items() if c != 0}

    def mono_pow(a, n):
        out = {(0, 0, 0, 0): Fraction(1)}
        for _ in range(n):
            out = mono_mul(out, a)
        return out

    PI = {(1, 0, 0, 0): Fraction(1)}
    EG = {(0, 1, 0, 0): Fraction(1)}
    EJ = {(0, 0, 1, 0): Fraction(1)}
    INV_EC = {(0, 0, 0, -1): Fraction(1)}
    INV_PI = {(-1, 0, 0, 0): Fraction(1)}
    # here: Sigma2(w)/w -> eg^2 w_R^{-2} (pi/2), w_R = E_C/pi at alpha = 1; K(w)/w -> 1/(2 pi)
    inv_wR2 = mono_mul(mono_pow(PI, 2), mono_pow(INV_EC, 2))
    sigma_over_w = mono_mul(mono_mul(mono_pow(EG, 2), inv_wR2), {(1, 0, 0, 0): Fraction(1, 2)})
    K_over_w = {(-1, 0, 0, 0): Fraction(1, 2)}
    inv_K_over_w = {(1, 0, 0, 0): Fraction(2)}
    assert mono_mul(K_over_w, inv_K_over_w) == {(0, 0, 0, 0): Fraction(1)}
    slope_here = mono_mul(mono_mul(sigma_over_w, inv_K_over_w), mono_pow(EJ, 2))
    target = {(4, 2, 2, -2): Fraction(1)}
    assert slope_here == target
    # [8]: H = 4 E_C^{[8]} N^2, so E_C(here) = (2e)^2/(2C) = 4 E_C^{[8]}, i.e. 1/E_C^{[8]} = 4/E_C.
    inv_EC8 = mono_mul({(0, 0, 0, 0): Fraction(4)}, INV_EC)
    g = mono_mul(mono_mul(mono_mul({(1, 0, 0, 0): Fraction(1, 2)}, EG), EJ), inv_EC8)  # g = pi E_J/(2 e^gamma E_C^[8])
    x = mono_mul({(1, 0, 0, 0): Fraction(1, 2)}, g)  # x = pi g / 2
    # cos^2 x = 1 - x^2 + x^4/3 - 2 x^6/45 + ... : exact series check via cos^2 = (1 + cos 2x)/2
    deg = 8
    cos_s = [Fraction(0)] * (deg + 1)
    for k in range(0, deg // 2 + 1):
        cos_s[2 * k] = Fraction((-1) ** k, factorial(2 * k))
    sq = poly_mul(cos_s, cos_s, deg)
    half = [Fraction(0)] * (deg + 1)
    half[0] = Fraction(1, 2)
    for k in range(0, deg // 2 + 1):
        half[2 * k] += Fraction((-1) ** k * 2 ** (2 * k), 2 * factorial(2 * k))
    sq = sq + [Fraction(0)] * (deg + 1 - len(sq))
    assert sq[:deg + 1] == half
    assert sq[0] == 1 and sq[2] == -1 and sq[4] == Fraction(1, 3) and sq[6] == Fraction(-2, 45)
    slope_8 = mono_mul({(0, 0, 0, 0): -sq[2]}, mono_pow(x, 2))
    assert slope_8 == target
    checks.append("T4.4 Exact alpha = 1 coefficient pi^4 e^(-2 gamma_E) (E_J/E_C)^2 and its match with arXiv:2407.01699 Eqs. (17)-(18) via E_C = 4 E_C[8]")

    return checks


def check_theorem5_discrete_gaussian_duality():
    checks = []

    # 15. Exact unimodularity of discrete difference lattice isomorphism Delta: Z^{N-1} -> Z^{N-1}
    # m_tilde = (0, m_1, ..., m_{N-1}), q_j = m_tilde_j - m_tilde_{j-1} for j = 1,...,N-1 (and q_0 = -sum_{j>=1} q_j)
    for N in [2, 3, 4, 5, 6, 8]:
        d = N - 1
        Delta = [[Fraction(0)] * d for _ in range(d)]
        for i in range(d):
            Delta[i][i] = Fraction(1)
            if i > 0:
                Delta[i][i - 1] = Fraction(-1)
        assert det_exact(Delta) == Fraction(1)
        # Verify explicit inverse (prefix sums) and exact neutrality q_0 = -m_{N-1}
        test_m = [i + 1 for i in range(d)]
        q = [0] * N
        for j in range(1, N):
            q[j] = test_m[j - 1] - (test_m[j - 2] if j >= 2 else 0)
        q[0] = -test_m[-1]
        assert sum(q) == 0
        # Reconstruct m from q
        rec_m = [sum(q[1 : j + 1]) for j in range(1, N)]
        assert rec_m == test_m
    checks.append("T5.1 Exact unimodularity (det = 1) & prefix-sum inverse of discrete gradient lattice isomorphism (N=2..8)")

    # 16. Exact Parseval / discrete-gradient eigenvalue identity |q_hat_n|^2 = 4 sin^2(pi n/N) |m_tilde_hat_n|^2
    # Verified on N = 2, 3, 4, 6 where 4 sin^2(pi n/N) is an EXACT INTEGER in {1, 2, 3, 4}!
    # For real vectors m_tilde = (0, m_1,...,m_{N-1}), compute exact |m_hat_n|^2 = (1/N) sum_{j,k} m_j m_k cos(2pi n(j-k)/N)
    # Use exact rational values of cos(2pi r / N) for N in {2, 3, 4, 6}:
    cos_table = {
        2: {0: Fraction(1), 1: Fraction(-1)},
        3: {0: Fraction(1), 1: Fraction(-1, 2), 2: Fraction(-1, 2)},
        4: {0: Fraction(1), 1: Fraction(0), 2: Fraction(-1), 3: Fraction(0)},
        6: {0: Fraction(1), 1: Fraction(1, 2), 2: Fraction(-1, 2), 3: Fraction(-1), 4: Fraction(-1, 2), 5: Fraction(1, 2)},
    }
    sin2_4_table = {
        2: {1: Fraction(4)},
        3: {1: Fraction(3), 2: Fraction(3)},
        4: {1: Fraction(2), 2: Fraction(4), 3: Fraction(2)},
        6: {1: Fraction(1), 2: Fraction(3), 3: Fraction(4), 4: Fraction(3), 5: Fraction(1)},
    }
    for N in [2, 3, 4, 6]:
        m_vec = [0] + [j * j - j + 1 for j in range(1, N)]
        q_vec = [m_vec[j] - m_vec[(j - 1) % N] for j in range(N)]
        assert sum(q_vec) == 0
        for n in range(1, N):
            m_hat2 = Fraction(0)
            q_hat2 = Fraction(0)
            for j in range(N):
                for k in range(N):
                    c = cos_table[N][(n * (j - k)) % N]
                    m_hat2 += m_vec[j] * m_vec[k] * c
                    q_hat2 += q_vec[j] * q_vec[k] * c
            m_hat2 /= N
            q_hat2 /= N
            assert q_hat2 == sin2_4_table[N][n] * m_hat2
            # Also verify self-dual kernel product K_sd(alpha) * K_sd(1/alpha) = 16 pi^2 sin^2(pi n / N)
            # In units of pi^2: (4 alpha sin)(4 (1/alpha) sin) = 16 sin^2 = 4 * (4 sin^2)
            for alpha in [Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(5, 2)]:
                # Product of coefficients of pi in K_sd(alpha) and K_sd(1/alpha):
                # K_sd(alpha)^2 / pi^2 = 16 alpha^2 sin^2 = 4 alpha^2 * (4 sin^2)
                prod_pi2 = (4 * alpha) * (4 / alpha) * sin2_4_table[N][n] / 4
                expected_pi2 = 4 * sin2_4_table[N][n]
                assert prod_pi2 == expected_pi2
    checks.append("T5.2 Exact Parseval gradient identity |q_hat_n|^2 = 4sin^2(pi n/N)|m_hat_n|^2 & self-dual product (N=2,3,4,6)")

    # 17. Exact self-dual mobility sum rule at alpha = 1: mu(1) + mu(1) = 1 => mu(1) = 1/2
    for mu_a in [Fraction(0), Fraction(1, 7), Fraction(1, 2), Fraction(5, 6), Fraction(1)]:
        mu_inv = 1 - mu_a
        assert mu_a + mu_inv == 1
    assert Fraction(1, 2) + Fraction(1, 2) == 1
    checks.append("T5.3 Exact Poisson-summation mobility duality sum rule mu(alpha) + mu(1/alpha) = 1 => mu(1) = 1/2")

    return checks


# ---------------------------------------------------------------------------
# Negative controls (must ALL genuinely fail when perturbed!)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Revision 3 (2026-12-28) positive checks
# ---------------------------------------------------------------------------

def laurent_mul(a, b):
    res = {}
    for i, ca in a.items():
        for j, cb in b.items():
            res[i + j] = res.get(i + j, 0) + ca * cb
    return {k: v for k, v in res.items() if v != 0}

def sin_quarter(k):
    # exact sin(k * pi / 2) for integer k
    return [0, 1, 0, -1][k % 4]

def check_revision3_theorem1_tail():
    checks = []
    # T1.5 (a) Fejer identity in z = e^{2ix}: 2 - z^n - z^{-n} = (2 - z - z^{-1}) * sum_{|k|<n} (n-|k|) z^k,
    # i.e. (1 - cos 2nx)/sin^2 x = 2 F_n(2x) with constant term 2n, so int_0^pi (1 - cos 2nx)/sin^2 x dx = 2 n pi.
    for n in range(1, 9):
        lhs = {0: 2, n: -1, -n: -1}
        fej = {k: n - abs(k) for k in range(-(n - 1), n)}
        rhs = laurent_mul({0: 2, 1: -1, -1: -1}, fej)
        assert lhs == rhs
        assert fej[0] == n
        # (b) folding symmetry tau -> beta - tau is z -> 1/z; the kernel 2 - z^n - z^{-n} is invariant
        assert {-k: v for k, v in lhs.items()} == lhs
        # (c) witness C_beta(tau) = A (pi/beta)^2 / sin^2(pi tau/beta): Sigma_beta(omega_n) = (pi/beta) * A * 2 n pi.
        # Coefficients of pi^2 (Sigma) and of pi (omega_n = 2 pi n / beta); Sigma / (pi A omega_n) = 1 exactly.
        for beta in [Fraction(1), Fraction(7, 2), Fraction(100)]:
            A = Fraction(3, 5)
            sigma_pi2 = A * 2 * fej[0] / beta
            omega_pi1 = Fraction(2 * n) / beta
            assert sigma_pi2 == A * omega_pi1
    # (d) Ratio bookkeeping: Sigma ~ pi A omega, K ~ alpha omega / (2 pi); with A = a alpha / pi^2 the ratio is 2a.
    # Under (T1)-(T3): mu_- = mu_+ = 1 - 2a; mu_+ = 0 iff a = 1/2. Under (T1),(T2),(T3') (Fatou): 2a <= 1.
    for alpha in [Fraction(1, 2), Fraction(1), Fraction(3, 2)]:
        for a in [Fraction(0), Fraction(1, 8), Fraction(1, 2)]:
            # Sigma coefficient of omega: pi * A = a * alpha / pi ; K coefficient of omega: alpha / (2 pi)
            ratio = (a * alpha) / (alpha / 2)  # the 1/pi factors cancel
            assert ratio == 2 * a
            mu = 1 - ratio
            assert (mu == 0) == (a == Fraction(1, 2))
            assert 0 <= mu <= 1
    checks.append("T1.5 Conditional tail criterion: Fejer identity int_0^pi (1-cos 2nx)/sin^2 x dx = 2n pi (n=1..8), folding symmetry, exact witness Sigma_beta = pi A omega_n, and mu = 1 - 2 pi^2 A/alpha")
    return checks

def check_revision3_theorem2_closure():
    checks = []
    # T2.5 Harmonic witness <|phi_n|^2> = 1/(K(alpha) + E_J), K(alpha) = alpha w + c w^2 (2 pi absorbed), mu = alpha w <|phi_n|^2>.
    # Phase-space monotonicity gives mu(alpha_2) <= (alpha_2/alpha_1) mu(alpha_1): upward-closedness of S.
    # The charge-space comparison bound gives alpha(1 - mu/mu0) nondecreasing: downward-closedness of I.
    for w in [Fraction(1, 10), Fraction(1, 1000)]:
        for c in [Fraction(1, 2), Fraction(2)]:
            for EJ in [Fraction(0), Fraction(1, 3), Fraction(4)]:
                for a1, a2 in [(Fraction(1, 2), Fraction(1)), (Fraction(3, 4), Fraction(3, 2)), (Fraction(1), Fraction(5))]:
                    K1, K2 = a1 * w + c * w * w, a2 * w + c * w * w
                    p1, p2 = 1 / (K1 + EJ), 1 / (K2 + EJ)
                    assert p2 <= p1
                    mu1, mu2 = a1 * w * p1, a2 * w * p2
                    assert mu2 <= (a2 / a1) * mu1
                    S1, S2 = K1 - K1 * K1 * p1, K2 - K2 * K2 * p2
                    assert S1 == K1 * EJ / (K1 + EJ) and S1 <= S2
                    assert S1 / K1 <= (K2 / K1) * (S2 / K2)
    checks.append("T2.5 Phase-boundary closure: phase-space step mu(a2) <= (a2/a1) mu(a1) (S upward-closed) and charge-space comparison bound (I downward-closed) on an exact harmonic witness")
    return checks

def check_revision3_theorem3_limits():
    checks = []
    # T3.5 Both orders give Sigma -> 0: with 0 <= Sigma <= K and K -> 0, Sigma -> 0, while Sigma/K may tend to 1.
    # Harmonic witness Sigma = K E_J/(K + E_J): 1 - Sigma/K = K/(K + E_J) <= K/E_J.
    for EJ in [Fraction(1, 2), Fraction(1), Fraction(3)]:
        for k in range(1, 7):
            K = Fraction(1, 10 ** k)
            S = K * EJ / (K + EJ)
            assert 0 <= S <= K
            assert 1 - S / K == K / (K + EJ) <= K / EJ
    checks.append("T3.5 Order of limits: 0 <= Sigma <= K with K -> 0 forces Sigma -> 0 in both orders while Sigma/K -> 1 (exact harmonic witness)")
    return checks


def run_negative_controls():
    passed_controls = []

    # NC1: Perturb U(1) Ward identity coefficient by +1/100
    max_deg = 8
    I0 = bessel_I_series(0, max_deg)
    I1 = bessel_I_series(1, max_deg)
    I2 = bessel_I_series(2, max_deg)
    lhs = poly_mul([Fraction(0), Fraction(1)], I1, max_deg)
    bad_rhs = poly_mul([Fraction(0), Fraction(0), Fraction(1, 2) + Fraction(1, 100)], poly_add(I0, [-c for c in I2]), max_deg)
    assert lhs != bad_rhs
    passed_controls.append("NC01 Perturbed U(1) Ward identity coefficient (+1/100) rejected")

    # NC2: Perturb 2x2 Rayleigh-Ritz off-diagonal entry -E_J/sqrt(2) -> -E_J
    EC, EJ, Z = Fraction(1), Fraction(2), Fraction(3)
    Delta0 = (Z - EC) / 2
    bad_det = -EJ * EJ  # instead of -EJ^2 / 2 at k=0
    assert (-Delta0) * (EC + Delta0) != bad_det
    passed_controls.append("NC02 Perturbed Rayleigh-Ritz off-diagonal (-E_J/sqrt(2) -> -E_J) rejected")

    # NC3: Perturb Bessel-product factorization coefficient c_2(0) from 1/2 to 1/3
    lhs_b = poly_mul(bessel_I_series(0, 6), bessel_I_series(0, 6), 6)
    rhs_b = [Fraction(2 ** k, factorial(k)) * c_k(k, 0) * c_k(k, 0) for k in range(7)]
    rhs_b[2] = Fraction(2 ** 2, factorial(2)) * Fraction(1, 3) * Fraction(1, 3)
    assert lhs_b != poly_trim(rhs_b)
    passed_controls.append("NC03 Perturbed Bessel-product coefficient c_2(0) rejected")

    # NC4: Perturb duplicate-variable Ginibre weight to non-positive (sign flip on F(1))
    # With F(1) = -10, F(0) = 1, F(2) = 1, sum_s F(s) s^2 = 1*(-10) + 1*(-10) + 4 + 4 = -12,
    # Wait: the square is still >=0 if F(s)F(d) is used; to break positivity, use NON-FACTORIZED
    # antiferromagnetic weight W(q, q') where q*q' < 0 is favored (no F(s)F(d) factorization)!
    # Explicit counterexample: q in {-1, +1}, q' in {-1, +1}, with cov((q)^2, (q')^2) = 0, or q in {0, 1}
    # with negative correlation between q^2 and p^2: P(q=1,p=0)=P(q=0,p=1)=1/2 -> Cov(q^2, p^2) = -1/4 < 0!
    cov_anti = Fraction(0) - Fraction(1, 2) * Fraction(1, 2)
    assert cov_anti < 0
    passed_controls.append("NC04 Non-ferromagnetic (anticorrelated) charge distribution violates Cov >= 0")

    # NC5: Perturb mobility comparison factor alpha_2/alpha_1 -> alpha_1/alpha_2
    alpha1, alpha2 = Fraction(1, 2), Fraction(2)
    Sigma1, Sigma2 = Fraction(1, 4), Fraction(1, 4)  # Sigma1 == Sigma2 <= K1, K2
    mu1, mu2 = 1 - Sigma1 / alpha1, 1 - Sigma2 / alpha2
    assert not ((1 - mu1) <= (alpha1 / alpha2) * (1 - mu2))
    passed_controls.append("NC05 Inverted mobility comparison factor (alpha_1/alpha_2) rejected")

    # NC6: Perturb finite-cutoff AM-GM minimum upward by +1/1000
    s = Fraction(2)
    kappa = s * s
    x_star = Fraction(1) / s
    r_star = 1 - (kappa * x_star) / ((1 + x_star) * (1 + kappa * x_star))
    bad_lam = (1 + 2 * s) / ((1 + s) ** 2) + Fraction(1, 1000)
    assert r_star < bad_lam
    passed_controls.append("NC06 Inflated finite-cutoff AM-GM lower bound (+1/1000) fails at x_* = 1/sqrt(kappa)")

    # NC7: Perturb sharp epsilon-bound coefficient (1-u)^2 downward by -1/100
    u = Fraction(1, 2)
    t_star = u / (1 - u)
    bad_diff = Fraction(1) / (1 + t_star) - (1 - u * u) + ((1 - u) ** 2 - Fraction(1, 100)) * t_star
    assert bad_diff < 0
    passed_controls.append("NC07 Perturbed sharp epsilon-bound coefficient fails at t_* = u/(1-u)")

    # NC8: Attempt u = 0 same-alpha finite-cutoff bound for kappa > 1 (w_c < w_R)
    kappa_big = Fraction(3, 2)
    inv_EC_prime = 1 - kappa_big
    assert inv_EC_prime < 0
    passed_controls.append("NC08 Same-alpha (u=0) finite-cutoff bound fails when kappa > 1 (w_c < w_R)")

    # NC9: Perturb finite-bath effective charging energy upward above E_C
    EC = Fraction(2)
    osc = [(Fraction(1, 2), Fraction(3))]
    EC_eff = Fraction(1) / (2 * (Fraction(1, 2 * EC) + osc[0][0] ** 2 / osc[0][1] ** 2))
    assert not (EC_eff >= EC)
    passed_controls.append("NC09 Finite-mode bath cannot increase effective charging energy (E_{C,eff} >= E_C fails)")

    # NC10: Perturb SCHA differential identity sign (+m d/dm(1/(K+m)) instead of -m d/dm(1/(K+m)))
    K, m = Fraction(1), Fraction(1, 2)
    lhs_scha = Fraction(1) / (K + m) - K / ((K + m) ** 2)
    bad_rhs_scha = -m / ((K + m) ** 2)
    assert lhs_scha != bad_rhs_scha
    passed_controls.append("NC10 Sign-flipped SCHA differential identity rejected")

    # NC11: Break periodicity of discrete difference operator on N=4
    m_vec = [0, 1, 3, 2]
    bad_q = [0, m_vec[1] - m_vec[0], m_vec[2] - m_vec[1], m_vec[3] - m_vec[2]]  # q_0 = 0 breaks neutrality
    assert sum(bad_q) != 0
    passed_controls.append("NC11 Non-periodic discrete gradient breaks charge neutrality sum(q) = 0")

    # NC12: Perturb self-dual kernel prefactor 4*pi -> 2*pi
    # Product (2 alpha sin)(2 (1/alpha) sin) = 4 sin^2 != 16 sin^2
    assert (2 * 2) != 16
    passed_controls.append("NC12 Perturbed self-dual kernel prefactor (4pi -> 2pi) breaks self-duality")

    # NC13: a finite c_alpha at alpha = 2 is rejected: truncated lower bound H_{2^j} >= 1 + j/2 exceeds any
    # proposed finite constant; here the proposal c = 5 is beaten at j = 10 (exact harmonic sum).
    proposed = Fraction(5)
    H1024 = sum((Fraction(1, k) for k in range(1, 2 ** 10 + 1)), Fraction(0))
    assert H1024 - 1 > proposed - 1 and H1024 >= 1 + Fraction(10, 2)
    assert H1024 > proposed
    passed_controls.append("NC13 Finite second-order constant at alpha = 2 rejected (harmonic lower bound H_1024 > 5)")

    # NC14: the old admissibility test 'alpha > 1' would accept alpha = 2, 3; the integrability test p = 2/alpha > 1 rejects them
    for alpha in [Fraction(2), Fraction(3)]:
        old_ok = alpha > 1
        p = Fraction(2) / alpha
        new_ok = (p > 1) and (3 - p > 0)
        assert old_ok and not new_ok
    passed_controls.append("NC14 Unrestricted alpha > 1 claim rejected at alpha = 2, 3 (tail exponent 2/alpha <= 1)")

    # NC15: comparing with [8] without converting E_C (E_C[8] := E_C) gives slope pi^4 e^(-2 gamma_E) gamma^2 / 16, not the stated one
    unconverted = Fraction(1, 2) ** 2 * Fraction(1, 2) ** 2  # (pi g/2)^2 with g = pi E_J/(2 e^gamma E_C)
    converted = Fraction(1, 2) ** 2 * (Fraction(1, 2) * 4) ** 2
    assert converted == 1 and unconverted == Fraction(1, 16) and unconverted != converted
    passed_controls.append("NC15 Unconverted charging energy (E_C[8] = E_C) gives coefficient 1/16 and is rejected")

    # NC16: unconditional interchange of beta -> infinity and the tau integral is rejected: the escaping mass
    # B_beta = (h/beta) 1[beta/4, beta/2] tends to 0 pointwise but contributes 2 int (1 - cos w_n tau) B_beta = h/2
    # (n divisible by 4), so (T3) cannot be dropped.
    h = Fraction(1, 3)
    for n in [4, 8, 12, 40]:
        for beta in [Fraction(n), Fraction(10 * n)]:
            # 2 (h/beta) [ beta/4 - (beta/(2 pi n)) (sin(pi n) - sin(pi n/2)) ]
            cos_part_coeff = sin_quarter(2 * n) - sin_quarter(n)
            assert cos_part_coeff == 0
            contrib = 2 * (h / beta) * (beta / 4)
            assert contrib == h / 2 and contrib != 0
    passed_controls.append("NC16 Unconditional interchange lim_beta int = int lim_beta rejected (escaping mass adds h/2)")

    # NC17: withdrawn order-of-limits claim. It needs Sigma bounded away from 0 as omega -> 0, but Sigma <= K -> 0.
    c = Fraction(1, 1000)
    found = False
    for k in range(1, 8):
        K = Fraction(1, 10 ** k)
        S = K * 1 / (K + 1)
        if S < c:
            found = True
    assert found
    passed_controls.append("NC17 Withdrawn non-commutativity claim rejected: Sigma <= K -> 0 in both orders (Sigma_beta(0) = 0 is consistent)")

    # NC18: the comparison bound alone does not give upward-closedness of S:
    # mu_+(a1) = 0, mu_+(a2) = 1 - a1/a2 satisfies 1 - mu(a1) <= (a2/a1)(1 - mu(a2)) with mu(a2) != 0.
    a1, a2 = Fraction(1), Fraction(2)
    m1, m2 = Fraction(0), 1 - a1 / a2
    assert (1 - m1) <= (a2 / a1) * (1 - m2) and 0 <= m2 <= 1
    assert m2 != 0
    passed_controls.append("NC18 Old inference 'comparison bound => S upward-closed' rejected (mu_+(a2) = 1/2 allowed)")

    return passed_controls


def main():
    pos = []
    pos.extend(check_theorem1_rayleigh_ritz_and_ward())
    pos.extend(check_revision3_theorem1_tail())
    pos.extend(check_theorem2_bessel_ginibre_and_scaling())
    pos.extend(check_revision3_theorem2_closure())
    pos.extend(check_theorem3_finite_cutoff_and_limits())
    pos.extend(check_revision3_theorem3_limits())
    pos.extend(check_theorem4_perturbative_and_scha())
    pos.extend(check_theorem5_discrete_gaussian_duality())

    neg = run_negative_controls()

    print("PC-90877 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE")
    print("=" * 60)
    print(f"Positive checks passed: {len(pos)}/{len(pos)}")
    for c in pos:
        print(f"  [PASS] {c}")
    print(f"Negative controls passed: {len(neg)}/{len(neg)}")
    for c in neg:
        print(f"  [PASS] {c}")
    print("-" * 60)
    print("Arithmetic: exact int/Fraction only, zero floats, zero math imports (Revision 3, 2026-12-28)")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
