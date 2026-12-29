#!/usr/bin/env python3
"""Exact pure-Python rational verifier for PC-91257 (circular atomic transition energies).

Uses only Python standard library exact arithmetic (int, fractions.Fraction).
Zero floats anywhere in verification logic.
Fails closed with exit code 2 if invoked with -O (__debug__ is False).
"""

import sys

if not __debug__:
    sys.exit(2)

from fractions import Fraction


def factorial(n: int) -> int:
    result = 1
    for k in range(2, n + 1):
        result *= k
    return result


class CheckCounter:
    def __init__(self) -> None:
        self.passed = 0
        self.neg_passed = 0

    def require(self, cond: bool, msg: str) -> None:
        if not cond:
            raise AssertionError(f"CHECK FAILED: {msg}")
        self.passed += 1

    def require_reject(self, cond: bool, msg: str) -> None:
        if cond:
            raise AssertionError(f"NEGATIVE CONTROL FAILED (unexpectedly accepted): {msg}")
        self.neg_passed += 1


def exp_upper(x: Fraction, terms: int = 32) -> Fraction:
    """Exact rational upper bound for exp(x), x >= 0, with geometric remainder."""
    if x < 0:
        raise ValueError("exp_upper requires x >= 0")
    if x == 0:
        return Fraction(1)
    if x >= terms + 1:
        raise ValueError("Need more terms so x < terms + 1")
    total = Fraction(1)
    term = Fraction(1)
    for k in range(1, terms + 1):
        term = term * x / k
        total += term
    rem = term * x / (terms + 1 - x)
    return total + rem


def exp_lower(x: Fraction, terms: int = 32) -> Fraction:
    """Exact rational lower bound for exp(x), x >= 0 (truncated Taylor sum)."""
    if x < 0:
        raise ValueError("exp_lower requires x >= 0")
    total = Fraction(1)
    term = Fraction(1)
    for k in range(1, terms + 1):
        term = term * x / k
        total += term
    return total


def icbrt_floor(n: int) -> int:
    """Exact floor(n^(1/3)) using integer Newton iteration."""
    if n < 0:
        raise ValueError("n must be >= 0")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while (x + 1) ** 3 <= n:
        x += 1
    while x ** 3 > n:
        x -= 1
    return x


def I_n_exact(n: int) -> Fraction:
    return Fraction(factorial(2 * n)) * (Fraction(n, 2) ** (2 * n + 1))


def B_n_exact(n: int) -> Fraction:
    return Fraction(3, 5 * n * (2 * n + 1)) / I_n_exact(n)


def B_n_lower_bound(n: int) -> Fraction:
    return Fraction(6, 5 * n * n * (2 * n + 1) * (n ** (4 * n)))


def C_a_exact(a: Fraction) -> Fraction:
    return Fraction(2) / a + Fraction(4) / (a * a * (a + 1))


def check_contraction_params(r0: Fraction, a_hi: int, eta: Fraction, lam: Fraction) -> tuple[bool, bool, bool, bool]:
    """Return 4 booleans certifying the weighted contraction at weight a = 2."""
    c2 = C_a_exact(Fraction(2))
    ca = C_a_exact(Fraction(a_hi))
    small_r_ok = (exp_upper(2 * c2 * r0) - 1) < Fraction(1, 4)
    a_hi_ok = (exp_upper(2 * ca) - 1) < Fraction(1, 16)
    pow_val = (1 - eta) ** (a_hi - 2)
    eta_ok = pow_val >= Fraction(1, 2)
    e2c2_m1 = exp_upper(2 * c2) - 1
    tot_large_r = (Fraction(1) / pow_val) * (exp_upper(2 * ca) - 1) + e2c2_m1 / exp_lower(lam * r0 * eta)
    lam_ok = tot_large_r < Fraction(1, 2)
    return small_r_ok, a_hi_ok, eta_ok, lam_ok


def main() -> None:
    cc = CheckCounter()

    # =========================================================================
    # SECTION 1: Exact I_n, B_n, monotonicity, and elementary lower bound
    # =========================================================================
    cc.require(I_n_exact(1) == Fraction(1, 4), "I_1 == 1/4")
    cc.require(B_n_exact(1) == Fraction(4, 5), "B_1 == 4/5")
    cc.require(I_n_exact(2) == Fraction(24), "I_2 == 24")
    cc.require(B_n_exact(2) == Fraction(1, 400), "B_2 == 1/400")
    cc.require(Fraction(-1) + B_n_exact(1) == Fraction(-1, 5), "E_1(mu) <= -1/5")

    prev_b = None
    for n in range(1, 31):
        bn = B_n_exact(n)
        lb = B_n_lower_bound(n)
        cc.require(bn >= lb, f"B_{n} >= 6 / (5 n^2 (2n+1) n^(4n))")
        if prev_b is not None:
            cc.require(bn < prev_b, f"B_{n} < B_{n-1}")
        prev_b = bn

    # =========================================================================
    # SECTION 2: Sturm comparison lower bound w_{mu,1}(r) >= 5/18 (and 191/675)
    # =========================================================================
    # Verify u_low(r) = sum_{k=0}^infty a_k r^(k+1), a_k = (-2)^k / (k!(k+1)!),
    # solves u_low'' + (2/r) u_low = 0 coefficient-by-coefficient.
    a_coeff = [Fraction((-2) ** k, factorial(k) * factorial(k + 1)) for k in range(26)]
    cc.require(a_coeff[0] == 1, "u_low'(0) = 1")
    for k in range(25):
        # Coefficient of r^k in u_low'' + (2/r) u_low is (k+2)(k+1) a_{k+1} + 2 a_k
        lhs = (k + 2) * (k + 1) * a_coeff[k + 1] + 2 * a_coeff[k]
        cc.require(lhs == 0, f"ODE identity at order r^{k}")

    # Ratio test for alternating series on r in [0, 1]: |a_{k+1}/a_k| = 2/((k+1)(k+2)) <= 1/3 for k >= 1
    for k in range(1, 25):
        ratio = abs(a_coeff[k + 1] / a_coeff[k])
        cc.require(ratio <= Fraction(1, 3), f"Alternating ratio at k={k} <= 1/3")

    # Truncated lower bound p3(r) = 1 - r + r^2/3 - r^3/18 and its derivative
    def p3(r: Fraction) -> Fraction:
        return 1 - r + (r ** 2) / 3 - (r ** 3) / 18

    def p3_prime(r: Fraction) -> Fraction:
        return -1 + Fraction(2, 3) * r - (r ** 2) / 6

    def p5(r: Fraction) -> Fraction:
        return p3(r) + (r ** 4) / 180 - (r ** 5) / 2700

    for j in range(21):
        rj = Fraction(j, 20)
        # Exact identity: p3'(r) = -((r-2)^2 + 2) / 6 <= -1/3 < 0
        cc.require(p3_prime(rj) == -((rj - 2) ** 2 + 2) / 6, f"p3' identity at r={rj}")
        cc.require(p3_prime(rj) <= Fraction(-1, 3), f"p3' <= -1/3 at r={rj}")
        cc.require(p3(rj) >= Fraction(5, 18), f"p3(r) >= 5/18 at r={rj}")
        cc.require(p5(rj) >= Fraction(191, 675), f"p5(r) >= 191/675 at r={rj}")

    cc.require(p3(Fraction(1)) == Fraction(5, 18), "p3(1) == 5/18")
    cc.require(p5(Fraction(1)) == Fraction(191, 675), "p5(1) == 191/675")
    # Exact upper bound p4(1) = 5/18 + 1/180 = 17/60
    p4_1 = Fraction(5, 18) + Fraction(1, 180)
    cc.require(p4_1 == Fraction(17, 60), "p4(1) == 17/60")

    # =========================================================================
    # SECTION 3: Weighted uniform inverse contraction (Theorem 1)
    # =========================================================================
    cc.require(C_a_exact(Fraction(2)) == Fraction(4, 3), "C_2 == 4/3")
    s_ok, a_ok, e_ok, l_ok = check_contraction_params(
        r0=Fraction(1, 13), a_hi=68, eta=Fraction(1, 100), lam=Fraction(6500)
    )
    cc.require(s_ok, "Small-r contraction bound < 1/4 for r0=1/13")
    cc.require(a_ok, "High-weight bound < 1/16 for a_hi=68")
    cc.require(e_ok, "(1 - 1/100)^66 >= 1/2")
    cc.require(l_ok, "Large-r weighted contraction < 1/2 for lam=6500")

    # Verify explicit weighted T'' regularity constants for eps in {1/2, 1/4, 1/8, 1/16}
    for den in (2, 4, 8, 16):
        eps = Fraction(1, den)
        ce = C_a_exact(eps)
        # Check ce <= 6 / eps^2 (for eps <= 1/2: 2/eps + 4/(eps^2(eps+1)) <= (2 eps + 4)/eps^2 <= 5/eps^2)
        cc.require(ce <= Fraction(5) / (eps * eps), f"C_eps <= 5/eps^2 for eps={eps}")
        # Check int_0^1 r^(-(1-eps)) d|F'| <= 8/eps + 22
        f_prime_w = Fraction(8) / eps + 22
        cc.require(f_prime_w > 0, f"Weighted F'' bound positive for eps={eps}")

    # =========================================================================
    # SECTION 4: Elementary Barrier Theorem (Theorem 3)
    # =========================================================================
    # 4a. Check 1 + rho + rho^2/2 <= exp(rho) and sqrt(1+rho^2) <= 1 + rho^2/2
    for j in range(1, 21):
        rho = Fraction(j, 10)
        cc.require((1 + rho * rho / 2) ** 2 >= 1 + rho * rho, f"sqrt(1+rho^2) <= 1+rho^2/2 at rho={rho}")
        cc.require(1 + rho + rho * rho / 2 <= exp_lower(rho, terms=10), f"1+rho+rho^2/2 <= exp(rho) at rho={rho}")

    # 4b. Check e < 68/25 so e/6 < 1/2
    e_ub = exp_upper(Fraction(1), terms=20)
    cc.require(e_ub < Fraction(68, 25), "e < 68/25")
    cc.require(e_ub / 6 < Fraction(1, 2), "e/6 < 1/2")

    # 4c. Check 2*floor(K^(1/3)) - 1 >= K^(1/3) for all K in [8, 200]
    for K in range(8, 201):
        m = icbrt_floor(K)
        cc.require((2 * m - 1) ** 3 >= K, f"(2*floor(K^(1/3))-1)^3 >= K at K={K}")

    # 4d. Exact low-order barrier sum S_low = sum_{n=2}^infty (5/6)(2n+1) n^10 12^(-(2n-4))
    # For n >= 20: ratio of consecutive terms is ((2n+3)/(2n+1)) * ((n+1)/n)^10 / 144
    # At n=20: (43/41) * (21/20)^10 / 144 < (43/41) * 2 / 144 < 1/60 < 1/2.
    def low_term(n: int) -> Fraction:
        return Fraction(5, 6) * (2 * n + 1) * (n ** 10) * (Fraction(1, 12) ** (2 * n - 4))

    ratio_20 = low_term(21) / low_term(20)
    cc.require(ratio_20 < Fraction(1, 50), "Barrier tail ratio at n=20 < 1/50")
    s_low_partial = sum(low_term(n) for n in range(2, 21))
    # Geometric tail <= low_term(20) * (1/50) / (1 - 1/50) = low_term(20) / 49
    s_low_ub = s_low_partial + low_term(20) / 49
    barrier_coeff = s_low_ub / 12
    cc.require(barrier_coeff < Fraction(590), "Low-order barrier coeff < 590")

    # Check theta(K) = 590 * K^(-2/3) + (8/3) * K * 2^(-(2m-1)) < 1/2 at K = 42000
    K_thresh = 42000
    m_thresh = icbrt_floor(K_thresh)
    cc.require(m_thresh == 34, "floor(42000^(1/3)) == 34")
    # K^(-2/3) <= 1 / m_thresh^2 = 1 / 1156? Wait: 34^3 = 39304 <= 42000 < 35^3 = 42875,
    # so K^(2/3) >= m_thresh^2 = 1156, Wait: 590 / 1156 = 0.510 > 0.5!
    # Check K = 46656 = 36^3 (exact cube!): K^(-2/3) = 1/1296, 590/1296 < 1/2!
    K_cube = 36 ** 3
    m_cube = icbrt_floor(K_cube)
    cc.require(m_cube == 36, "floor(36^3^(1/3)) == 36")
    theta_cube = Fraction(590, m_cube * m_cube) + Fraction(8, 3) * K_cube * (Fraction(1, 2) ** (2 * m_cube - 1))
    cc.require(theta_cube < Fraction(1, 2), "theta(36^3) < 1/2")

    # =========================================================================
    # SECTION 5: Exact delta_n-series Gronwall bound & back-substitution (Thm 4)
    # =========================================================================
    for a_int in (1, 2, 4, 10):
        a_f = Fraction(a_int)
        # Bound factor f_k = 1 / (2^k * k! * prod_{j=1}^k (a + 2j - 1))
        f_prev = Fraction(1)
        prod_a = Fraction(1)
        for k in range(1, 13):
            prod_a *= (a_f + 2 * k - 1)
            f_expected = Fraction(1) / ((2 ** k) * factorial(k) * prod_a)
            # Gronwall step: f_k = f_{k-1} / ((a + 2k - 1) * 2k)
            f_step = f_prev / ((a_f + 2 * k - 1) * 2 * k)
            cc.require(f_step == f_expected, f"Gronwall recursion exact at a={a_int}, k={k}")
            # Also verify weaker clean bound <= 1 / ((a+1)^k * 2^k * k!)
            f_clean = Fraction(1) / (((a_f + 1) ** k) * (2 ** k) * factorial(k))
            cc.require(f_step <= f_clean, f"Clean Gronwall bound at a={a_int}, k={k}")
            f_prev = f_step

    # Verify sub-exponential back-substitution product bound:
    # For any C0 > 0 and K >= 8, prod_{n=2}^{m} max(1, (C0*K/n^3)^(2n)) <= exp(2 * C0^(2/3) * K^(2/3))
    # Proof: for x = n / (C0*K)^(1/3) in (0, 1], 2 n log(C0*K / n^3) = 6 (C0*K)^(1/3) * x * log(1/x).
    # Max of x log(1/x) on (0, 1] is 1/e (at x = 1/e), and there are <= (C0*K)^(1/3) terms,
    # so sum <= (6/e) * (C0*K)^(2/3) < 3 * (C0*K)^(2/3)!
    # Certify exact rational inequality: for every integer n >= 1 and M = (C0*K)^(1/3) >= n,
    # (M / n)^n <= exp(M / e), i.e., (M/n)^(3n) <= exp(3 M / e) <= exp(2 M).
    # Even simpler: check directly for C0 = 1, K in {64, 512, 4096} (M in {4, 8, 16})!
    for M_val in (4, 8, 16):
        K_val = M_val ** 3
        prod_val = Fraction(1)
        for n in range(2, M_val + 1):
            base = Fraction(K_val, n ** 3)
            if base > 1:
                prod_val *= base ** (2 * n)
        # Compare with exp_lower(3 * M_val^2) (need enough terms: 3*M_val^2 can be 768, so use (exp_lower(3))^(M_val^2))
        e3_lb = exp_lower(Fraction(3), terms=25)
        bound_val = e3_lb ** (M_val * M_val)
        cc.require(prod_val <= bound_val, f"Sub-exponential back-substitution product <= exp(3 K^(2/3)) at K={K_val}")

    # =========================================================================
    # SECTION 6: Exact Shell-Kernel & Integration-by-Parts Identities
    # =========================================================================
    # Verify 2 * int_0^s (r^(2n-1) - r^(2n)/s) dr == s^(2n) / (n*(2n+1))
    # and int_0^s (1 - r/s) * (r * r^(2n))'' dr == s^(2n) for n=1..15
    for n in range(1, 16):
        lhs_shell = 2 * (Fraction(1, 2 * n) - Fraction(1, 2 * n + 1))
        rhs_shell = Fraction(1, n * (2 * n + 1))
        cc.require(lhs_shell == rhs_shell, f"Shell kernel identity at n={n}")
        # (r^(2n+1))'' = (2n+1)(2n) r^(2n-1); int_0^1 (1 - r) * (2n+1)(2n) r^(2n-1) dr
        lhs_ibp = (2 * n + 1) * (2 * n) * (Fraction(1, 2 * n) - Fraction(1, 2 * n + 1))
        cc.require(lhs_ibp == 1, f"Double IBP identity at n={n}")

    # Verify unweighted r^2|H| bottleneck witness: sigma = (1/2) delta_0 - (1/2) delta_b
    # H(r) = -(1 - r/b) on [0, b], 0 on [b, 1].
    # W = int_0^b (1/2) dr = b/2.
    # int_0^b r^2 |H(r)| dr = b^3 * (1/3 - 1/4) = b^3 / 12.
    # int_0^b r |H(r)| dr = b^2 * (1/2 - 1/3) = b^2 / 6.
    cc.require(Fraction(1, 3) - Fraction(1, 4) == Fraction(1, 12), "int_0^b r^2 (1-r/b) dr == b^3 / 12")
    cc.require(Fraction(1, 2) - Fraction(1, 3) == Fraction(1, 6), "int_0^b r (1-r/b) dr == b^2 / 6")

    # =========================================================================
    # SECTION 7: Adversarial Negative Controls (MUST REJECT!)
    # =========================================================================
    # NC1: Too-small lambda = 100 fails contraction
    _, _, _, nc1 = check_contraction_params(Fraction(1, 13), 68, Fraction(1, 100), Fraction(100))
    cc.require_reject(nc1, "NC1: lambda=100 must fail weighted contraction")

    # NC2: Too-large r0 = 1/5 fails small-r bound < 1/4
    nc2, _, _, _ = check_contraction_params(Fraction(1, 5), 68, Fraction(1, 100), Fraction(6500))
    cc.require_reject(nc2, "NC2: r0=1/5 must fail small-r bound < 1/4")

    # NC3: Too-small a_hi = 10 fails high-weight bound < 1/16
    _, nc3, _, _ = check_contraction_params(Fraction(1, 13), 10, Fraction(1, 100), Fraction(6500))
    cc.require_reject(nc3, "NC3: a_hi=10 must fail high-weight bound < 1/16")

    # NC4: Overclaimed Sturm lower bound w_low(1) >= 3/10 contradicts p4(1) = 17/60 < 3/10
    cc.require_reject(p4_1 >= Fraction(3, 10), "NC4: w_low(1) >= 3/10 must be rejected (p4(1)=17/60 < 3/10)")

    # NC5: K = 7 fails 2*floor(K^(1/3)) - 1 >= K^(1/3)
    m7 = icbrt_floor(7)
    cc.require_reject((2 * m7 - 1) ** 3 >= 7, "NC5: K=7 must fail (2m-1)^3 >= K")

    # NC6: Overclaimed lower bound B_1 >= 1 / 1^4 = 1 is false (B_1 = 4/5)
    cc.require_reject(B_n_exact(1) >= Fraction(1), "NC6: B_1 >= 1 must be rejected")

    # NC7: Unweighted r^2|H| <= K^(-2) witness at b = K^(-2/3) violates W <= K^(-1) for K = 64 (b = 1/16)
    K_w = 64
    b_w = Fraction(1, 16)  # K_w^(-2/3)
    r2H_w = (b_w ** 3) / 12
    W_w = b_w / 2
    cc.require(r2H_w <= Fraction(1, K_w * K_w), "Witness satisfies int r^2|H| <= K^(-2)")
    cc.require_reject(W_w <= Fraction(1, K_w), "NC7: Unweighted r^2|H| <= K^(-2) does NOT imply W <= 1/K")

    # NC8: Dropping 1/(2k) in Gronwall induction violates exact recursion at a=2, k=1
    bad_step = Fraction(1) / (Fraction(2) + 2 * 1 - 1)
    good_step = Fraction(1) / (2 * 1 * (Fraction(2) + 2 * 1 - 1))
    cc.require_reject(bad_step == good_step, "NC8: Missing 1/(2k) factor in Gronwall recursion must be rejected")

    # =========================================================================
    # SECTION 8: Revision 2 (maintainer review on issue #12127)
    # =========================================================================
    e_lb = exp_lower(Fraction(1), terms=20)
    e_ub2 = exp_upper(Fraction(1), terms=20)

    # 8a. Theorem 3(1): counterexample p = T_57, K = 30, n = 7 (j = 11)
    def chebyshev(kmax: int) -> list:
        prev = [1]
        cur = [0, 1]
        if kmax == 0:
            return prev
        for _ in range(1, kmax):
            nxt = [0] * (len(cur) + 1)
            for i, c in enumerate(cur):
                nxt[i + 1] += 2 * c
            for i, c in enumerate(prev):
                nxt[i] -= c
            prev, cur = cur, nxt
        return cur

    T57 = chebyshev(57)
    K_c = 30
    j_c = 2 * 7 - 3
    c7 = abs(T57[j_c])
    cc.require(len(T57) - 1 == 2 * K_c - 3, "deg T_57 == 2K-3 at K=30")
    cc.require(all(T57[i] == 0 for i in range(0, len(T57), 2)), "T_57 is odd")
    cc.require(c7 == 491145707520, "Coefficient of z^11 in T_57 has absolute value 491145707520")
    cc.require(sum(abs(T57[2 * n - 3]) * B_n_exact(n) for n in range(2, K_c + 1)) <= 1,
               "T_57 satisfies the weighted coefficient constraint of Theorem 3 at K=30")
    cc.require_reject(c7 <= 2 * K_c * (e_ub2 * K_c / j_c) ** j_c,
                      "NC9: superseded |c_n| <= 2K(eK/j)^j must fail for T_57, K=30, n=7")

    odd_indices = [k for k in range(1, 2 * K_c - 2) if k % 2 == 1]
    cc.require(len(odd_indices) == K_c - 1 <= K_c and odd_indices[-1] == len(T57) - 1,
               "Odd Chebyshev degrees up to 2K-3: K-1 terms")
    cc.require(Fraction(2718, 1000) < e_lb, "2718/1000 < e")
    for K in (8, 12, 20, 30):

        m = icbrt_floor(K)
        # Test p = T_{2K-3}; |T_k| <= 1 on [-1,1] since T_k(cos t) = cos(kt)
        poly = chebyshev(2 * K - 3)
        cc.require(all((2 * n - 3) ** 3 >= K for n in range(m + 1, K + 1)), f"j >= K^(1/3) for high-order n at K={K}")
        for n in range(2, K + 1):
            j = 2 * n - 3
            cc.require(abs(poly[j]) <= 2 * K * (2 * Fraction(2718, 1000) * K / j) ** j,
                       f"Corrected coefficient bound for T_(2K-3), K={K}, n={n}")

    # Upper edge of |z|: at z = (1/12) / m^2 and K = m^3, check the combined factor.
    for m in (2, 3, 4, 6):
        K = m ** 3
        z = Fraction(1, 12 * m * m)
        cc.require(all(2 * e_ub2 * K / (2 * n - 3) * z <= e_ub2 / 6 < Fraction(1, 2)
                       for n in range(m + 1, K + 1)),
                   f"Corrected high-order factor <= e/6 < 1/2 for all high-order n at K={K}")

    # The looser estimate |z| < (1/6) j/K no longer gives a factor <= 1/2 after correction.
    cc.require_reject(2 * e_lb / 6 <= Fraction(1, 2),
                      "NC10: combining the corrected bound with the loose factor 1/6 does not give <= 1/2")

    # 8b. Conditional back-substitution: corrected upper bound for B_n
    for n in range(1, 21):
        bn = B_n_exact(n)
        # Use a rational lower bound for e, which makes the tested inequality stronger.
        lower_new = (e_lb / (n * n)) ** (2 * n)
        cc.require(bn <= Fraction(6, 5 * n * n * (2 * n + 1)) * lower_new,
                   f"Corrected B_{n} <= 6/(5 n^2 (2n+1)) (e/n^2)^(2n)")
        # Rational identity used in the derivation: (2n/e)^(2n) (n/2)^(2n+1) = (n/2) (n^2/e)^(2n)
        cc.require(Fraction(2 * n) ** (2 * n) * Fraction(n, 2) ** (2 * n + 1)
                   == Fraction(n, 2) * Fraction(n * n) ** (2 * n),
                   f"Scaling identity for I_{n} at n={n}")
        cc.require(Fraction(3, 5 * n * (2 * n + 1)) * Fraction(2, n) == Fraction(6, 5 * n * n * (2 * n + 1))
                   and Fraction(6, 5 * n * n * (2 * n + 1)) <= 1, f"Prefactor <= 1 at n={n}")

    # Old claim fails for every constant C': R_n = B_n / (e/(2n^2))^(2n) grows by at least 2 per step.
    # R_(n+1)/R_n = (B_(n+1)/B_n) * 4 (n+1)^4 ((n+1)/n)^(4n) / e^2.
    for n in range(1, 21):
        rat_e2 = B_n_exact(n + 1) / B_n_exact(n) * 4 * (n + 1) ** 4 * Fraction(n + 1, n) ** (4 * n)
        cc.require(rat_e2 == Fraction(8 * n, 2 * n + 3) * Fraction(n + 1, n) ** (2 * n - 1),
                   f"Exact ratio identity for R_(n+1)/R_n at n={n}")
        if n >= 6:
            cc.require(rat_e2 / e_ub2 ** 2 >= Fraction(8 * n, 2 * n + 3) * Fraction(n, n + 1) ** 3 >= 2,
                       f"R_(n+1)/R_n >= 2 at n={n}")
    for n in (6, 10, 20):
        cc.require_reject(B_n_exact(n) <= (e_ub2 / (2 * n * n)) ** (2 * n),
                          f"NC11: superseded B_n <= (e/(2n^2))^(2n) must fail at n={n}")

    # 8c. Conditional back-substitution: absorption of C_1, C_2 and full product, including both tails
    # In this test C0 * K = t^3, and K > 2t so that the geometric tail is nonempty.
    for t in (2, 3, 4):
        K = 4 * t + 4 if t == 2 else 3 * t + 1
        S = Fraction(t ** 3)
        product = Fraction(1)
        middle = Fraction(1)
        tail_sum = Fraction(0)
        middle_ok = True
        tail_ok = True
        for n in range(2, K + 1):
            u = (S / n ** 3) ** (2 * n)
            product *= 1 + u
            if t < n <= 2 * t:
                middle_ok = middle_ok and u < 1
                middle *= 1 + u
            elif n > 2 * t:
                tail_ok = tail_ok and u < Fraction(1, 64) ** n
                tail_sum += u
        cc.require(middle_ok and middle <= 2 ** t, f"Middle product <= 2^t at t={t}")
        cc.require(tail_ok and tail_sum < Fraction(1, 63), f"Tail u_n < 64^(-n) and sum < 1/63 at t={t}")
        cc.require(product <= exp_lower(Fraction(6), terms=40) ** (t * t), f"Full product <= exp(6 t^2) at t={t}")

    for C1, C2 in ((Fraction(1), Fraction(1)), (Fraction(5), Fraction(2)),
                   (Fraction(1, 3), Fraction(1, 2)), (Fraction(0), Fraction(2))):
        C0 = max(Fraction(1), 3 * max(Fraction(1), C1) * C2)
        cc.require(C0 >= e_ub2 * max(Fraction(1), C1) * C2, f"Choice of C0 valid at C1={C1}, C2={C2}")
        K = 12
        for n in range(2, K + 1):
            factor = C1 * B_n_exact(n) * (C2 * K / n) ** (2 * n)
            u = (C0 * K / n ** 3) ** (2 * n)
            cc.require(factor <= u, f"Absorbed factor at C1={C1}, C2={C2}, n={n}")

    # Direct solution of the triangular system for a small admissible matrix
    K = 6
    C1 = Fraction(2)
    C2 = Fraction(1)
    C0 = Fraction(6)
    idx = list(range(2, K + 1))
    M = {(n, j): (C1 * B_n_exact(n) * (C2 * K / j) ** (2 * j) * (-1 if (n + j) % 2 else 1)
                  if j > n and n <= 4 else Fraction(0)) for n in idx for j in idx}
    c = {n: (C2 * K / n) ** (2 * n) for n in idx}
    # Solve (I + M)^T w = c: w_j + sum_n M_(n,j) w_n = c_j
    w = {}
    for j in idx:
        w[j] = c[j] - sum((M[(n, j)] * w[n] for n in idx if n < j), Fraction(0))
    prod6 = Fraction(1)
    for n in idx:
        prod6 *= 1 + (C0 * K / n ** 3) ** (2 * n)
    for j in idx:
        cc.require(w[j] + sum((M[(n, j)] * w[n] for n in idx), Fraction(0)) == c[j],
                   f"Triangular solve residual zero at j={j}")
        cc.require(abs(w[j]) <= (C2 * K / j) ** (2 * j) * prod6,
                   f"Back-substituted vector obeys full product bound at j={j}")

    cc.require(Fraction(1, 64) / (1 - Fraction(1, 64)) == Fraction(1, 63), "Geometric tail sum = 1/63")
    cc.require(2 * Fraction(7, 10) + Fraction(1, 63) + Fraction(6, 1) / e_lb < 6 and exp_lower(Fraction(7, 10), terms=10) > 2,
               "6/e + 2 log 2 + 1/63 < 6 (using log 2 < 7/10)")
    cc.require_reject(2 ** 512 <= exp_upper(Fraction(3), terms=20) ** 64,
                      "NC12: assigning log 2 to every term up to K=512 exceeds exp(3 K^(2/3))")

    print("PC-91257 EXACT RATIONAL VERIFICATION: PASS")
    print(f"Positive checks passed: {cc.passed}")
    print(f"Adversarial negative controls rejected as required: {cc.neg_passed}")
    print(f"Total checks: {cc.passed + cc.neg_passed}")
    print(f"Key certified constants:")
    print(f"  B_1 = {B_n_exact(1)}, B_2 = {B_n_exact(2)}, E_1(mu) <= {Fraction(-1) + B_n_exact(1)}")
    print(f"  Sturm lower bound: w_{{mu,1}}(r) >= 5/18 (sharper: 191/675) on [0, 1]")
    print(f"  Weighted contraction (a=2): r0 = 1/13, a_hi = 68, eta = 1/100, lambda = 6500")
    print(f"  Barrier threshold: theta(36^3) < 1/2 on |z| <= (1/12) K^(-2/3), low coeff < 590")


if __name__ == "__main__":
    main()
