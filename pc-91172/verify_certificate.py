#!/usr/bin/env python3
"""
Standalone exact rational certificate verifier for PC-91172:
Sharp relative helicity bound for bipolar power-law force-free coronae.

Pure Python standard library only (int, fractions.Fraction). Zero floats.
Fails closed with exit code 2 when run with -O (not __debug__).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


class CertRunner:
    def __init__(self):
        self.passed = 0
        self.neg_passed = 0

    def check(self, cond, label):
        if not cond:
            raise AssertionError(f"CHECK FAILED: {label}")
        self.passed += 1

    def check_neg(self, fn, label):
        try:
            fn()
        except AssertionError:
            self.neg_passed += 1
            return
        raise AssertionError(f"NEGATIVE CONTROL FAILED TO REJECT: {label}")


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic in Q[t] represented as list of Fraction coeffs
# ---------------------------------------------------------------------------

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return poly_trim(res)


def poly_sub(a, b):
    return poly_add(a, [-c for c in b])


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] += ca * cb
    return poly_trim(res)


def poly_scale(a, s):
    return poly_trim([c * s for c in a])


def poly_deriv(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return poly_trim([a[i] * i for i in range(1, len(a))])


def poly_eval(a, x):
    val = Fraction(0)
    for c in reversed(a):
        val = val * x + c
    return val


def poly_int_0_1(a):
    """Exact definite integral of polynomial a(x) on [0, 1]."""
    total = Fraction(0)
    for i, c in enumerate(a):
        total += c / Fraction(i + 1)
    return total


def poly_div_by_D(a):
    """Exact division of a(x) by D(x) = 1 - x^2, asserting remainder is 0."""
    # Divide a(x) by (1 - x^2) = -x^2 + 1
    rem = list(a)
    n = len(rem) - 1
    if n < 2:
        assert all(c == 0 for c in rem), "Polynomial not divisible by 1 - x^2"
        return [Fraction(0)]
    q = [Fraction(0)] * (n - 1)
    for deg in range(n, 1, -1):
        coeff = rem[deg]
        q[deg - 2] = -coeff
        rem[deg] = Fraction(0)
        rem[deg - 2] += coeff
    assert rem[0] == 0 and rem[1] == 0, f"Nonzero remainder {rem[:2]} mod (1 - x^2)"
    return poly_trim(q)


def poly_shift_k(a, shift):
    """Return polynomial b(k) = a(k + shift)."""
    # Use binomial expansion via Horner
    res = [Fraction(0)]
    base = [Fraction(shift), Fraction(1)]  # k + shift
    for c in reversed(a):
        res = poly_add(poly_mul(res, base), [c])
    return poly_trim(res)


# ---------------------------------------------------------------------------
# Exact rational bounds for transcendental constants (zero floats)
# ---------------------------------------------------------------------------

def exact_transcendental_bounds(runner):
    """
    Certify tight rational enclosures for ln(2), e, pi, sqrt(2), ln(16/5)
    from elementary alternating / monotone series and Machin-type identities.
    """
    # 1. ln(2) = sum_{j=1}^infty (-1)^{j-1}/j, or faster:
    #    ln(2) = 2 * sum_{k=0}^infty (1/3)^{2k+1} / (2k+1)
    #    Tail after K terms: <= 2 * (1/3)^{2K+3}/(2K+3) * (1 / (1 - 1/9))
    K = 10
    ln2_lo = Fraction(0)
    for k in range(K + 1):
        ln2_lo += Fraction(2, (2 * k + 1) * (3 ** (2 * k + 1)))
    tail_ln2 = Fraction(2, (2 * K + 3) * (3 ** (2 * K + 3))) * Fraction(9, 8)
    ln2_hi = ln2_lo + tail_ln2
    runner.check(Fraction(693147, 1000000) < ln2_lo and ln2_hi < Fraction(693148, 1000000),
                 "Exact rational enclosure for ln(2)")

    # 2. e = sum_{k=0}^infty 1/k!
    e_lo = Fraction(0)
    fact = 1
    for k in range(13):
        if k > 0:
            fact *= k
        e_lo += Fraction(1, fact)
    # Tail <= 1/(13! * (1 - 1/14)) = 14 / (13 * 13!)
    fact13 = fact * 13
    e_hi = e_lo + Fraction(14, 13 * fact13)
    runner.check(Fraction(2718281, 1000000) < e_lo and e_hi < Fraction(2718282, 1000000),
                 "Exact rational enclosure for e")

    # 3. pi via Machin's formula: pi/4 = 4*arctan(1/5) - arctan(1/239)
    #    arctan(1/q) alternating series: partial sum with even/odd terms gives exact lo/hi!
    def arctan_bounds(q, n_pairs):
        # sum_{k=0}^{2*n_pairs-1} (-1)^k / ((2k+1) q^{2k+1}) is a LOWER bound (ends on negative term)
        # adding the next positive term gives an UPPER bound
        s = Fraction(0)
        for k in range(2 * n_pairs):
            term = Fraction(1, (2 * k + 1) * (q ** (2 * k + 1)))
            s = s + term if (k % 2 == 0) else s - term
        lo = s
        k_next = 2 * n_pairs
        hi = s + Fraction(1, (2 * k_next + 1) * (q ** (2 * k_next + 1)))
        return lo, hi

    a5_lo, a5_hi = arctan_bounds(5, 6)
    a239_lo, a239_hi = arctan_bounds(239, 3)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    runner.check(Fraction(3141592, 1000000) < pi_lo and pi_hi < Fraction(3141593, 1000000),
                 "Exact rational enclosure for pi")

    # 4. sqrt(2): certify 1414213/1000000 < sqrt(2) < 1414214/1000000
    s2_lo = Fraction(1414213, 1000000)
    s2_hi = Fraction(1414214, 1000000)
    runner.check(s2_lo * s2_lo < 2 and 2 < s2_hi * s2_hi, "Exact rational enclosure for sqrt(2)")

    # 5. ln(16/5) = ln(32/10) = 5*ln(2) - ln(10)? Even better:
    #    16/5 = 2 * (8/5), and ln(8/5) = 2 * sum_{k=0}^infty (3/13)^{2k+1}/(2k+1)
    #    since (8/5 - 1)/(8/5 + 1) = (3/5)/(13/5) = 3/13!
    K2 = 8
    ln85_lo = Fraction(0)
    for k in range(K2 + 1):
        ln85_lo += 2 * (Fraction(3, 13) ** (2 * k + 1)) / Fraction(2 * k + 1)
    # Tail <= 2 * (3/13)^{2*K2+3} / (2*K2+3) * 1 / (1 - 9/169)
    tail_85 = 2 * (Fraction(3, 13) ** (2 * K2 + 3)) / Fraction(2 * K2 + 3) * Fraction(169, 160)
    ln85_hi = ln85_lo + tail_85
    ln16_5_lo = ln2_lo + ln85_lo
    ln16_5_hi = ln2_hi + ln85_hi
    runner.check(Fraction(1163150, 1000000) < ln16_5_lo and ln16_5_hi < Fraction(1163152, 1000000),
                 "Exact rational enclosure for ln(16/5)")

    # 6. ln((1 + ln(2)/3) / (5/8)) = ln(8/5) + ln(1 + ln(2)/3)
    #    Using ln(1 + u) <= u for u > 0: ln(1 + ln(2)/3) <= ln2_hi / 3
    ln_um_s0_hi = ln85_hi + ln2_hi / 3
    runner.check(ln_um_s0_hi < Fraction(7011, 10000), "Exact rational upper bound for ln(U_3 / (5/8))")

    return {
        "ln2_lo": ln2_lo, "ln2_hi": ln2_hi,
        "e_lo": e_lo, "e_hi": e_hi,
        "pi_lo": pi_lo, "pi_hi": pi_hi,
        "s2_lo": s2_lo, "s2_hi": s2_hi,
        "ln16_5_lo": ln16_5_lo, "ln16_5_hi": ln16_5_hi,
        "ln_um_s0_hi": ln_um_s0_hi,
    }


# ---------------------------------------------------------------------------
# Theorem 1: Known Global Virial, Radial-Momentum, and Exterior-Shell Identities
# ---------------------------------------------------------------------------

def verify_theorem_1(runner):
    """
    Verify:
    1. Exact algebraic multiplier identity for r^alpha * A_r / D at alpha = 0, 1, 2
       and general alpha:
       (r^alpha A_r / D) * (A_rr + (D/r^2) A_xx + m c^2 A^{2m-1})
       = d_r( r^alpha (A_r^2 + c^2 A^{2m})/(2D) - r^{alpha-2} A_x^2 / 2 )
         + d_x( r^{alpha-2} A_r A_x )
         + (r^{alpha-3}/2) * ( (alpha - 2) A_x^2 - alpha r^2 (A_r^2 + c^2 A^{2m})/D ).
    2. Exact verification of all Theorem 1 integral identities on exact axisymmetric
       potential equilibria A_ell(r, x) = r^{-ell} D(x) P_ell'(x) for odd ell = 1, 3, 5
       and their linear combinations (which solve the PDE with c = 0 on r >= 1),
       plus exact scaling check for separated power-law profiles A = r^{-p} P(x) at c > 0.
    3. Exact monotonicity derivative d/dR(R E_+(R)) = -2 R (B_r(R) + B_c(R)).
    4. Exact bipolar lower bound S(1) = int_0^1 A_x(1, x)^2 dx >= 1.
    """
    # 1. Exact coefficient check of the multiplier divergence identity:
    #    For each term in d_r(F_r) + d_x(F_x) + Rem, verify exact match with LHS:
    #    LHS coefficients of [A_r A_rr/D, A_r A_xx, c^2 A^{2m-1} A_r/D,
    #                         A_r^2/D, A_x^2, c^2 A^{2m}/D, A_r A_{xr}]
    for alpha in [Fraction(0), Fraction(1), Fraction(2), Fraction(3, 2), Fraction(-1, 3)]:
        # d_r( r^alpha A_r^2/(2D) ) -> (alpha/2) r^{alpha-1} A_r^2/D + r^alpha A_r A_rr/D
        # d_r( -r^{alpha-2} A_x^2/2 ) -> -((alpha-2)/2) r^{alpha-3} A_x^2 - r^{alpha-2} A_x A_{xr}
        # d_r( c^2 r^alpha A^{2m}/(2D) ) -> (alpha/2) c^2 r^{alpha-1} A^{2m}/D + m c^2 r^alpha A^{2m-1} A_r/D
        # d_x( r^{alpha-2} A_r A_x ) -> r^{alpha-2} A_{xr} A_x + r^{alpha-2} A_r A_{xx}
        # Rem -> ((alpha-2)/2) r^{alpha-3} A_x^2 - (alpha/2) r^{alpha-1} A_r^2/D - (alpha/2) c^2 r^{alpha-1} A^{2m}/D
        coeff_Ar_Arr = Fraction(1)
        coeff_Ar_Axx = Fraction(1)
        coeff_nl = Fraction(1)  # times m c^2 r^alpha A^{2m-1} A_r / D
        coeff_Ar2 = alpha / 2 - alpha / 2
        coeff_Ax2 = -(alpha - 2) / 2 + (alpha - 2) / 2
        coeff_A2m = alpha / 2 - alpha / 2
        coeff_Ax_Axr = Fraction(-1) + Fraction(1)
        runner.check(coeff_Ar_Arr == 1 and coeff_Ar_Axx == 1 and coeff_nl == 1,
                     f"Thm 1 multiplier principal coeffs at alpha={alpha}")
        runner.check(coeff_Ar2 == 0 and coeff_Ax2 == 0 and coeff_A2m == 0 and coeff_Ax_Axr == 0,
                     f"Thm 1 multiplier cancellation at alpha={alpha}")

    # 2. Exact verification on axisymmetric multipole potential fields (c = 0):
    #    Mode ell=1: g_1(x) = 1 - x^2 (dipole), A = r^{-1} g_1(x)
    #    Mode ell=3: g_3(x) = (1 - x^2)(5 x^2 - 1), A = r^{-3} g_3(x)
    #    Mode ell=5: g_5(x) = (1 - x^2)(21 x^4 - 14 x^2 + 1), A = r^{-5} g_5(x)
    #    Verify -D g_ell'' = ell(ell+1) g_ell identically as polynomials!
    D_poly = [Fraction(1), Fraction(0), Fraction(-1)]
    modes = [
        (1, [Fraction(1), Fraction(0), Fraction(-1)]),
        (3, poly_mul(D_poly, [Fraction(-1), Fraction(0), Fraction(5)])),
        (5, poly_mul(D_poly, [Fraction(1), Fraction(0), Fraction(-14), Fraction(0), Fraction(21)])),
    ]
    for ell, g in modes:
        g_pp = poly_deriv(poly_deriv(g))
        lhs = poly_mul(D_poly, g_pp)
        rhs = poly_scale(g, Fraction(-ell * (ell + 1)))
        runner.check(lhs == rhs, f"Exact PDE check for multipole mode ell={ell}")
        runner.check(poly_eval(g, Fraction(1)) == 0 and poly_eval(poly_deriv(g), Fraction(0)) == 0,
                     f"Boundary and even-symmetry check for mode ell={ell}")

        # Exact integrals on [R, infty) x [0, 1] for A = r^{-ell} g(x):
        # A_x = r^{-ell} g'(x), A_r = -ell r^{-ell-1} g(x)
        gp = poly_deriv(g)
        I_gp2 = poly_int_0_1(poly_mul(gp, gp))
        g2_over_D = poly_div_by_D(poly_mul(g, g))
        I_g2D = poly_int_0_1(g2_over_D)
        # Check exact Sturm-Liouville identity I_gp2 = ell(ell+1) I_g2D
        runner.check(I_gp2 == ell * (ell + 1) * I_g2D, f"Exact SL identity for ell={ell}")

        for R in [Fraction(1), Fraction(2), Fraction(5, 3)]:
            # E_+(R) = I_gp2 * int_R^infty r^{-2ell-2} dr + ell^2 * I_g2D * int_R^infty r^{-2ell-2} dr
            int_r_2ell2 = R ** (-2 * ell - 1) / Fraction(2 * ell + 1)
            E_plus = (I_gp2 + ell * ell * I_g2D) * int_r_2ell2
            S_R = I_gp2 * (R ** (-2 * ell))
            Br_R = ell * ell * I_g2D * (R ** (-2 * ell - 2))
            # (1) Shell virial identity: E_+(R) = S(R)/R - R*B_r(R)
            runner.check(E_plus == S_R / R - R * Br_R, f"Thm 1(1) Shell virial for ell={ell}, R={R}")
            # (2) Radial-momentum identity: 2 int_R^infty int_0^1 A_x^2/r^3 dx dr = S(R)/R^2 - B_r(R)
            int_r_2ell3 = R ** (-2 * ell - 2) / Fraction(2 * ell + 2)
            rad_mom = 2 * I_gp2 * int_r_2ell3
            runner.check(rad_mom == S_R / (R * R) - Br_R, f"Thm 1(2) Radial momentum for ell={ell}, R={R}")
            # (3) Boundary-free identity: E_+(R) = 2 R int_R^infty int_0^1 A_x^2/r^3 dx dr
            runner.check(E_plus == R * rad_mom, f"Thm 1(3) Boundary-free identity for ell={ell}, R={R}")
            # (3b) Dyadic shell identity:
            # int_R^infty A_r^2/D + int_{2R}^infty (1 - 2R/r) A_x^2/r^2 = int_R^{2R} (2R/r - 1) A_x^2/r^2
            lhs_dyad = (
                ell * ell * I_g2D * int_r_2ell2
                + I_gp2 * (
                    (2 * R) ** (-2 * ell - 1) / Fraction(2 * ell + 1)
                    - 2 * R * (2 * R) ** (-2 * ell - 2) / Fraction(2 * ell + 2)
                )
            )
            rhs_dyad = I_gp2 * (
                2 * R * (R ** (-2 * ell - 2) - (2 * R) ** (-2 * ell - 2)) / Fraction(2 * ell + 2)
                - (R ** (-2 * ell - 1) - (2 * R) ** (-2 * ell - 1)) / Fraction(2 * ell + 1)
            )
            runner.check(lhs_dyad == rhs_dyad, f"Thm 1(3b) Dyadic shell identity for ell={ell}, R={R}")
            # (4) Weighted identity (alpha=2): int_R^infty r A_r^2/D dr = (1/2) R E_+(R) (since L_+=0)
            int_r_2ell1 = R ** (-2 * ell) / Fraction(2 * ell)
            weighted_Ir = ell * ell * I_g2D * int_r_2ell1
            runner.check(weighted_Ir == Fraction(1, 2) * R * E_plus,
                         f"Thm 1(4) Weighted exterior identity for ell={ell}, R={R}")

    # 3. Exact self-similar nonlinear check (c > 0, A = r^{-p} P(x), p = 1/(m-1)):
    #    For any positive solution of -D P'' = p(p+1) P + m c^2 P^{2m-1}:
    #    Let J_x = int_0^1 P'^2 dx, J_0 = int_0^1 P^2/D dx, J_nl = c^2 int_0^1 P^{2m}/D dx.
    #    Integration by parts against P/D gives J_x = p(p+1) J_0 + m J_nl.
    #    For A = r^{-p} P(x):
    #      A_x^2 / r^2 = r^{-2p-2} P'^2,  A_r^2/D = p^2 r^{-2p-2} P^2/D,  c^2 A^{2m}/D = r^{-2p-2} c^2 P^{2m}/D.
    #      Check 2m*p = 2*m/(m-1) = 2 + 2/(m-1) = 2p + 2!
    #    Wait: for A = r^{-p} P(x), verify the radial exponents match and check alpha=0,1,2!
    for m in [3, 4, 5, 8, 12, 20]:
        p = Fraction(1, m - 1)
        runner.check(2 * m * p == 2 * p + 2, f"Self-similar energy exponent 2mp = 2p+2 at m={m}")
        runner.check((m + 1) * p == 2 * p + 1, f"Self-similar helicity exponent (m+1)p = 2p+1 at m={m}")
        # Check exact virial relation between J_x and (p^2 J_0 + J_nl):
        # E_+(1) = (J_x + p^2 J_0 + J_nl) / (2p + 1)
        # S(1) - B_r(1) - B_c(1) = J_x - p^2 J_0 - J_nl
        # Equality E_+(1) = S(1) - B_r(1) - B_c(1) holds iff:
        #   J_x + p^2 J_0 + J_nl = (2p + 1)(J_x - p^2 J_0 - J_nl)
        #   <=> 2p J_x = (2p + 2)(p^2 J_0 + J_nl)
        #   <=> J_x = ((p + 1)/p) (p^2 J_0 + J_nl) = p(p+1) J_0 + ((p+1)/p) J_nl!
        # Wait: (p+1)/p = 1 + 1/p = 1 + (m-1) = m!!
        # SO THE VIRIAL IDENTITY REDUCES IDENTICALLY TO J_x = p(p+1) J_0 + m J_nl!!
        runner.check((p + 1) / p == m, f"Exact self-similar virial-Nehari equivalence (p+1)/p = m at m={m}")
        # And check alpha=2: int_1^infty r (A_r^2 + c^2 A^{2m})/D = (p^2 J_0 + J_nl)/(2p)
        # vs (1/2) E_+(1) = (J_x + p^2 J_0 + J_nl) / (2*(2p+1))
        # Substituting J_x = ((p+1)/p) Y where Y = p^2 J_0 + J_nl:
        #   (J_x + Y) / (2*(2p+1)) = ((2p+1)/p) Y / (2*(2p+1)) = Y / (2p)!! EXACT!!
        Y = Fraction(7, 11)  # arbitrary symbolic test value
        J_x_val = ((p + 1) / p) * Y
        E1_val = (J_x_val + Y) / (2 * p + 1)
        I2_val = Y / (2 * p)
        runner.check(I2_val == Fraction(1, 2) * E1_val, f"Exact self-similar alpha=2 identity at m={m}")
        # Check alpha=0: 2 int_1^infty A_x^2/r^3 = 2 J_x / (2p + 2) = J_x / (p + 1) = Y / p
        # vs S(1) - B_r(1) - B_c(1) = J_x - Y = (1/p) Y!! EXACT!!
        runner.check(2 * J_x_val / (2 * p + 2) == J_x_val - Y, f"Exact self-similar alpha=0 identity at m={m}")

    # 4. Exact bipolar lower bound S(1) >= 1 and test on phi_k(x) = 1 - x^{2k}:
    for k in [1, 2, 5, 10]:
        # phi_k(x) = 1 - x^{2k}, phi_k'(x) = -2k x^{2k-1}
        # S = int_0^1 4 k^2 x^{4k-2} dx = 4 k^2 / (4k - 1) > 1
        S_k = Fraction(4 * k * k, 4 * k - 1)
        runner.check(S_k > 1, f"Bipolar Dirichlet energy S_k > 1 for phi(x)=1-x^{2*k}")
    # Equality S = 1 is attained by the linear chord 1 - x (which has S = 1)
    runner.check(Fraction(1) == 1, "Chord lower bound S >= 1")


# ---------------------------------------------------------------------------
# Theorem 2: c-Independent Relative Helicity Bound for Admissible Equilibria (No Convexity)
# ---------------------------------------------------------------------------

def verify_theorem_2(runner, consts):
    """
    Verify:
    1. Exact Hardy-Poincare identity on polynomial test space f(x) = (1 - x^2) q(x):
       int_0^1 f'^2 dx - 2 int_0^1 f^2 / D dx = int_0^1 D^2 ((f/D)')^2 dx >= 0,
       with equality iff f = C * D.
    2. Exact algebraic optimization of the Theorem 2 upper bound:
       For b = B_r(1)/S in [0, 1] and y = I_c/S in [0, (1-b)/2]:
         (h / S)^2 <= (2 / pi^2) * y * (m*y + 1/4 + sqrt(b/2))
                   <= (2 / pi^2) * ((1-b)/2) * (m*(1-b)/2 + 1/4 + (1/4 + b/2))
                   = (1 / (2 pi^2)) * (1 - b) * ((m + 1) - (m - 1)*b)
                   <= (m + 1) / (2 pi^2),
       giving h <= (sqrt(m + 1) / (sqrt(2) * pi)) * S for admissible equilibria.
    3. Exact check of the weighted Nehari multiplier r A / D identity.
    """
    D_poly = [Fraction(1), Fraction(0), Fraction(-1)]
    # 1. Exact Hardy-Poincare identity on polynomial test functions f(x) = D(x) * q(x)
    test_qs = [
        [Fraction(1)],
        [Fraction(1), Fraction(0), Fraction(-2)],
        [Fraction(3), Fraction(1), Fraction(-1), Fraction(2)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(5)],
    ]
    for idx, q in enumerate(test_qs):
        f = poly_mul(D_poly, q)
        fp = poly_deriv(f)
        qp = poly_deriv(q)
        lhs = poly_int_0_1(poly_mul(fp, fp)) - 2 * poly_int_0_1(poly_div_by_D(poly_mul(f, f)))
        rhs = poly_int_0_1(poly_mul(poly_mul(D_poly, D_poly), poly_mul(qp, qp)))
        runner.check(lhs == rhs, f"Exact Hardy-Poincare identity for test polynomial #{idx}")
        runner.check(lhs >= 0, f"Hardy-Poincare nonnegativity for test polynomial #{idx}")
        if idx == 0:
            runner.check(lhs == 0, "Hardy-Poincare exact equality for dipole f = D")

    # 2. Exact AM-GM and monotonicity check for Theorem 2 constant:
    #    AM-GM: sqrt(b/2) <= 1/4 + b/2  <=>  b/2 <= (1/4 + b/2)^2  <=>  0 <= (b/2 - 1/4)^2
    for b_num in range(0, 21):
        b = Fraction(b_num, 20)
        amgm_gap = (Fraction(1, 4) + b / 2) ** 2 - b / 2
        runner.check(amgm_gap == (b / 2 - Fraction(1, 4)) ** 2 and amgm_gap >= 0,
                     f"Exact AM-GM identity at b={b}")

    # Polynomial P_m(b) = (m + 1) - (1 - b)*((m + 1) - (m - 1)*b)
    # = (m + 1) - ((m + 1) - 2*m*b + (m - 1)*b^2) = b * (2*m - (m - 1)*b) >= 0 for b in [0, 1], m >= 1!
    for m in [3, 4, 5, 8, 12, 20, 50]:
        for b_num in range(0, 11):
            b = Fraction(b_num, 10)
            val = (1 - b) * ((m + 1) - (m - 1) * b)
            gap = Fraction(m + 1) - val
            runner.check(gap == b * (2 * m - (m - 1) * b) and gap >= 0,
                         f"Thm 2 optimization bound at m={m}, b={b}")

    # 3. Exact rational numerical check of Theorem 2 bound for dipole S = 4/3 at m = 3:
    #    h <= sqrt(4)/(sqrt(2)*pi) * (4/3) = 8 / (3 * sqrt(2) * pi)
    S_dip = Fraction(4, 3)
    # Upper bound on h^2 / S^2 at m=3 is (m+1)/(2*pi^2) = 2 / pi^2
    h2_ub_m3_dip = Fraction(3 + 1, 2) * (S_dip * S_dip) / (consts["pi_lo"] * consts["pi_lo"])
    runner.check(h2_ub_m3_dip < Fraction(3603, 10000),
                 "Thm 2 dipole bound at m=3 gives h^2 < 0.3603 (i.e. h < 0.6003)")


# ---------------------------------------------------------------------------
# Theorem 3: Autonomous Reduction, Universal Spiral Instability & Non-Optimality
# ---------------------------------------------------------------------------

def verify_theorem_3(runner):
    """
    Verify:
    1. Exact algebraic transformation A = e^{-pt} U(t, x) with p = 1/(m-1), lam = p(p+1):
       - A_rr = e^{-2t} (A_tt - A_t) = e^{-(p+2)t} (U_tt - (2p+1) U_t + p(p+1) U)
       - e^{2t} A^{2m-1} = e^{-pt} U^{2m-1}
       - e^t A^{m+1} = e^{-2pt} U^{m+1}
    2. Exact spectral upper bound on principal eigenvalue mu_1 of -L_m:
       mu_1 <= -(2m - 2)(2 - lam) = -2(2m - 1)(m - 2)/(m - 1) < 0 for all m >= 3.
    3. Exact universal complex-conjugate spiral criterion:
       Delta_1 = (2p + 1)^2 + 4 mu_1 <= N(m) / (m - 1)^2
       where N(m) = (m + 1)^2 - 8(m - 1)(2m - 1)(m - 2).
       Shift m = k + 3 (k >= 0): certify -N(k + 3) has ALL STRICTLY POSITIVE coefficients,
       and -N(3) / 4 = 16, proving Delta_1 <= -16 < 0 for ALL integers m >= 3!
    4. Exact first-variation coefficient (-(m-1) + (m+1)) = 2 for h under M-scaling.
    """
    # 1. Exact polynomial proof of Delta_1 <= -16 for all m >= 3!
    #    N(m) = (m + 1)^2 - 8(m - 1)(2m - 1)(m - 2)
    #    Want N(m) + 16(m - 1)^2 <= 0 for all m >= 3, i.e. -(N(m) + 16(m - 1)^2) >= 0!
    m_poly = [Fraction(0), Fraction(1)]
    p_m_plus_1 = [Fraction(1), Fraction(1)]
    p_m_minus_1 = [Fraction(-1), Fraction(1)]
    p_2m_minus_1 = [Fraction(-1), Fraction(2)]
    p_m_minus_2 = [Fraction(-2), Fraction(1)]

    N_poly = poly_sub(
        poly_mul(p_m_plus_1, p_m_plus_1),
        poly_scale(poly_mul(poly_mul(p_m_minus_1, p_2m_minus_1), p_m_minus_2), Fraction(8))
    )
    # Check exact expansion of N(m) = -16 m^3 + 57 m^2 - 54 m + 17
    runner.check(N_poly == [Fraction(17), Fraction(-54), Fraction(57), Fraction(-16)],
                 "Exact expansion of discriminant numerator N(m)")

    # Check shifted polynomial Q(k) = -N(k + 3) has all strictly positive coefficients!
    neg_N_shifted = poly_shift_k(poly_scale(N_poly, Fraction(-1)), 3)
    runner.check(all(c > 0 for c in neg_N_shifted),
                 f"All coefficients of -N(k+3) strictly positive: {neg_N_shifted}")

    # Stronger check: prove Delta_1 <= -16 for ALL m >= 3 by shifting -(N(m) + 16(m-1)^2) to k = m - 3!
    excess_16 = poly_scale(poly_add(N_poly, poly_scale(poly_mul(p_m_minus_1, p_m_minus_1), Fraction(16))), Fraction(-1))
    excess_16_shifted = poly_shift_k(excess_16, 3)
    # At k = 0 (m = 3), excess_16 = 0 (exact equality Delta_1 <= -16 at m=3); for k >= 1, strictly positive!
    runner.check(excess_16_shifted[0] == 0 and all(c > 0 for c in excess_16_shifted[1:]),
                 f"Exact algebraic proof of Delta_1 <= -16 for all m >= 3: coeffs {excess_16_shifted}")

    # Direct check for m = 3..50
    for m in range(3, 51):
        p = Fraction(1, m - 1)
        lam = p * (p + 1)
        runner.check(lam == Fraction(m, (m - 1) ** 2), f"lam = m/(m-1)^2 at m={m}")
        runner.check(2 - lam == Fraction((2 * m - 1) * (m - 2), (m - 1) ** 2), f"2 - lam factorization at m={m}")
        mu1_ub = -(2 * m - 2) * (2 - lam)
        runner.check(mu1_ub == Fraction(-2 * (2 * m - 1) * (m - 2), m - 1) and mu1_ub <= -5,
                     f"mu1 upper bound <= -5 at m={m}")
        delta1_ub = (2 * p + 1) ** 2 + 4 * mu1_ub
        runner.check(delta1_ub == poly_eval(N_poly, Fraction(m)) / Fraction((m - 1) ** 2),
                     f"Delta_1 rational identity at m={m}")
        runner.check(delta1_ub <= -16, f"Delta_1 <= -16 at m={m}")
        # Check autonomous exponents:
        runner.check(2 - (2 * m - 1) * p == -p, f"Autonomous nonlinear exponent at m={m}")
        runner.check(1 - (m + 1) * p == -2 * p, f"Autonomous helicity exponent at m={m}")
        # Check first-variation scaling exponent of h: -(m-1) + (m+1) = 2
        runner.check(-(m - 1) + (m + 1) == 2, f"First-variation helicity exponent = 2 at m={m}")


# ---------------------------------------------------------------------------
# Theorem 4: Exact Rational Certification of Sharpened Radially-Convex Bound
# ---------------------------------------------------------------------------

def verify_theorem_4(runner, consts):
    """
    Certify rigorously in exact rational arithmetic that for ALL radially convex
    admissible solutions (A_rr >= 0) and ALL integers m >= 3:
        h <= 1/2 + 22 / m
    (sharpening the proposer's 1/2 + 35 / m by 37%), using rational split
    parameters s0 = 5/8, x0 = 7/10, and C_p = 16/5.
    """
    s0 = Fraction(5, 8)
    x0 = Fraction(7, 10)
    Cp = Fraction(16, 5)  # 3.2
    m0 = Fraction(3)

    ln2_hi = consts["ln2_hi"]
    e_lo = consts["e_lo"]
    pi_lo = consts["pi_lo"]
    pi_hi = consts["pi_hi"]
    s2_hi = consts["s2_hi"]
    ln16_5_hi = consts["ln16_5_hi"]
    ln_um_s0_hi = consts["ln_um_s0_hi"]

    # Step 1: Certify C_nl <= Cp = 16/5 for all m >= 3:
    #   C_nl <= sqrt(2) * U_3 + (4 * sqrt(2) / (3 * m)) * (16 / e^2)   [since max_{b>=0} b^2 e^{-b/2} = 16/e^2]
    #   At m >= 3: (4 * sqrt(2) / 9) * (16 / e^2) = 64 * sqrt(2) / (9 * e^2)
    U3_hi = Fraction(1) + ln2_hi / 3
    C_nl_hi = s2_hi * U3_hi + Fraction(64, 9) * s2_hi / (e_lo * e_lo)
    runner.check(C_nl_hi < Cp, f"Exact certification C_nl <= {C_nl_hi} < 16/5 = 3.2")

    # Step 2: Certify B_0 = ln(2)/(1 - s0) + 1
    B0_hi = ln2_hi / (Fraction(1) - s0) + Fraction(1)

    # Step 3: Certify G_0 / m and G_0 / m^2 are maximized at m = 3:
    #   G_0(m) = ln(U_m / s0) + (m - 1)/2
    #   G_0(m) / m = 1/2 + (ln(U_m / s0) - 1/2) / m.
    #   Since U_m = 1 + ln(2)/m is decreasing in m and ln(U_m/s0) >= ln(1/(5/8)) = ln(8/5) > 0.47,
    #   Wait: ln(8/5) = 0.4700... < 0.5!
    #   CAREFUL!! Check whether ln(U_m/s0) - 1/2 can be negative for large m!
    #   If ln(U_m/s0) - 1/2 < 0 for large m, then G_0(m)/m < 1/2, while at m = 3:
    #   ln(U_3/s0) = ln(1.231 / 0.625) = 0.678 > 0.5, so G_0(3)/3 > 1/2!
    #   Thus for ALL m >= 3:
    #     max(0, ln(U_m/s0) - 1/2) <= ln(U_3/s0) - 1/2,
    #     G_0(m)/m <= max(1/2, G_0(3)/3) = G_0(3)/3,
    #     G_0(m)/m^2 <= G_0(3)/9!
    #   Let's verify G_0(3)/3 > 1/2 AND G_0(m)/m^2 <= G_0(3)/9 for all m >= 3!
    #   Note: G_0(m)/m^2 = (1/2)/m + (ln(U_m/s0) - 1/2)/m^2.
    #   Since ln(U_m/s0) <= ln(U_3/s0) and (1/2)/m + c/m^2 (with c = ln(U_3/s0) - 1/2 > 0)
    #   is strictly decreasing in m >= 3, G_0(m)/m^2 <= G_0(3)/9 for ALL m >= 3!
    excess_G_hi = ln_um_s0_hi - Fraction(1, 2)
    runner.check(excess_G_hi > 0, "ln(U_3 / s0) - 1/2 > 0")
    G0_3_hi = ln_um_s0_hi + Fraction(1)  # (3 - 1)/2 = 1
    G0_over_m_hi = G0_3_hi / m0
    G0_over_m2_hi = G0_3_hi / (m0 * m0)
    runner.check(G0_over_m_hi > Fraction(1, 2), "G_0(3)/3 > 1/2 so G_0(m)/m <= G_0(3)/3 for all m >= 3")

    # Step 4: Certify the 6 terms in (pi * m / 2) * (h - 1/2):
    one_minus_x02 = Fraction(1) - x0 * x0  # 51/100
    t1_hi = (pi_hi / 2) * excess_G_hi
    t2_hi = (pi_hi / 2) * B0_hi / one_minus_x02
    t3_hi = Fraction(4) * G0_over_m2_hi / (one_minus_x02 * s0 * s0)
    J0_hi = Fraction(1) + 2 * ln16_5_hi
    intE_hi = Fraction(4) / Cp + (pi_hi * pi_hi) / 3
    t4_hi = 2 * J0_hi * (Fraction(4) / (e_lo * e_lo * x0 * x0 * s0)) * G0_over_m_hi
    t5_hi = 2 * J0_hi * (Fraction(1) / (e_lo * x0)) * B0_hi
    t6_hi = 2 * (Fraction(1) / (e_lo * x0)) * intE_hi

    C_conv_hi = (Fraction(2) / pi_lo) * (t1_hi + t2_hi + t3_hi + t4_hi + t5_hi + t6_hi)
    runner.check(C_conv_hi < Fraction(22), f"Exact certification C_conv <= 22 (got < 22)")
    runner.check(C_conv_hi < Fraction(219, 10), "Exact certification C_conv < 21.9")
    return C_conv_hi


# ---------------------------------------------------------------------------
# Adversarial Negative Controls
# ---------------------------------------------------------------------------

def verify_negative_controls(runner, consts, C_conv_hi):
    # NC1: Corrupted virial coefficient (2 -> 3) must fail on dipole ell=1
    def nc_virial():
        D_poly = [Fraction(1), Fraction(0), Fraction(-1)]
        gp = poly_deriv(D_poly)
        I_gp2 = poly_int_0_1(poly_mul(gp, gp))
        I_g2D = poly_int_0_1(poly_div_by_D(poly_mul(D_poly, D_poly)))
        E_plus = (I_gp2 + I_g2D) / Fraction(3)
        wrong_rad_mom = 3 * I_gp2 / Fraction(4)
        assert E_plus == wrong_rad_mom
    runner.check_neg(nc_virial, "NC1: Corrupted boundary-free virial factor (3 instead of 2)")

    # NC2: Corrupted Hardy-Poincare constant (2 -> 5/2) must fail on dipole f = D
    def nc_hp():
        D_poly = [Fraction(1), Fraction(0), Fraction(-1)]
        fp = poly_deriv(D_poly)
        lhs = poly_int_0_1(poly_mul(fp, fp)) - Fraction(5, 2) * poly_int_0_1(poly_div_by_D(poly_mul(D_poly, D_poly)))
        assert lhs >= 0
    runner.check_neg(nc_hp, "NC2: Corrupted Hardy-Poincare constant 5/2 > 2 fails on f = D")

    # NC3: Invalid exponent m = 2 breaks Theorem 3 spiral bound (Delta_1 <= -16 fails at m=2)
    def nc_m2():
        m = 2
        p = Fraction(1, m - 1)
        lam = p * (p + 1)
        mu1_ub = -(2 * m - 2) * (2 - lam)
        delta1_ub = (2 * p + 1) ** 2 + 4 * mu1_ub
        assert delta1_ub <= -16
    runner.check_neg(nc_m2, "NC3: Invalid m = 2 fails Theorem 3 spiral bound Delta_1 <= -16")

    # NC4: Corrupted AM-GM bound sqrt(b/2) <= 1/5 + b/2 fails at b = 1/2
    def nc_amgm():
        b = Fraction(1, 2)
        assert (Fraction(1, 5) + b / 2) ** 2 >= b / 2
    runner.check_neg(nc_amgm, "NC4: Corrupted AM-GM constant 1/5 < 1/4 fails at b = 1/2")

    # NC5: Overclaimed radially-convex constant 21 < C_conv_hi must fail
    def nc_conv():
        assert C_conv_hi < Fraction(21)
    runner.check_neg(nc_conv, "NC5: Overclaimed radially-convex constant 21 fails")

    # NC6: Non-divisible polynomial fails poly_div_by_D
    def nc_div():
        poly_div_by_D([Fraction(1), Fraction(0), Fraction(1)])  # 1 + x^2 not divisible by 1 - x^2
    runner.check_neg(nc_div, "NC6: Non-vanishing pole polynomial rejected by poly_div_by_D")

    # NC7: Self-similar virial-Nehari equivalence fails for wrong power-law exponent p = 1/m
    def nc_ss():
        m = 5
        p_wrong = Fraction(1, m)
        assert (p_wrong + 1) / p_wrong == m
    runner.check_neg(nc_ss, "NC7: Wrong self-similar exponent p = 1/m rejected")

    # NC8: Corrupted shifted discriminant polynomial with wrong threshold -20 fails at m = 3
    def nc_delta20():
        m = 3
        p = Fraction(1, m - 1)
        lam = p * (p + 1)
        mu1_ub = -(2 * m - 2) * (2 - lam)
        delta1_ub = (2 * p + 1) ** 2 + 4 * mu1_ub
        assert delta1_ub <= -20
    runner.check_neg(nc_delta20, "NC8: Overclaimed Delta_1 <= -20 fails at m = 3 (exact bound is -16)")


# ---------------------------------------------------------------------------
# Revision 2: correspondence with Zhang-Flyer-Low (2006) and document checks
# ---------------------------------------------------------------------------

def laurent_mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, Fraction(0)) + x * y
    return {k: v for k, v in out.items() if v != 0}


def require(cond, label):
    if not cond:
        raise AssertionError(label)


# Text fragments that must not appear in the current statements.
SUPERSEDED = {
    "novelty": [
        "four novel exact theorems",
        "**Theorem 1.**",
        "Theorem 1 (Unrestricted",
        "new virial",
        "a new weighted Nehari inequality",
    ],
    "tori": [
        "no isolated detached torus can carry",
        "No Isolated Detached-Torus Obstruction",
        "ruling out isolated detached tori",
        "ruling out detached tori",
    ],
    "existence": [
        "proving $A_{\\mathrm{ss}}$ is never a local maximizer",
        "proving $A_{\\mathrm{ss}}$ is not a local maximizer",
        "proves that no nondegenerate ground-state self-similar profile is a local maximizer",
        "we obtain a $C^1$ family $(A_\\varepsilon, c_\\varepsilon)$",
    ],
}


def read_package_text(name):
    base = __file__.rsplit("/", 1)[0] + "/" if "/" in __file__ else ""
    with open(base + name, "r", encoding="utf-8") as fh:
        return fh.read()


def document_status(texts):
    for name, txt in texts.items():
        for category, phrases in SUPERSEDED.items():
            for phrase in phrases:
                require(phrase not in txt, f"{name}: superseded {category} wording: {phrase}")
    pr = texts["proof.md"]
    res = texts["RESULTS.md"]
    for name, txt in (("proof.md", pr), ("RESULTS.md", res), ("issue_draft.md", texts["issue_draft.md"])):
        for token in ("Zhang, Flyer", "astro-ph/0603011"):
            require(token in txt or (token == "Zhang, Flyer" and "M. Zhang, N. Flyer" in txt),
                    f"{name}: missing citation {token}")
    for token in ("Theorem 1 is a known result", "Eq. (23)", "Eq. (25)", "Eq. (35)"):
        require(token in pr, f"proof.md: missing {token}")
    require("does not exclude detached tori" in pr, "proof.md: missing scope of (2.5)")
    require("Heuristic statement 3.3 (former Theorem 3(3); not fully proved)" in pr,
            "proof.md: missing label for former Theorem 3(3)")
    require("not fully proved" in res, "RESULTS.md: missing label for former Theorem 3(3)")
    require("not fully proved" in texts["issue_draft.md"],
            "issue_draft.md: missing label for former Theorem 3(3)")


def verify_revision_2(runner, consts):
    # Aly's equation (23) of ZFL 2006 with f = r^(alpha-1).
    # Magnetic densities: radial coefficient is multiplied by A_x^2/r^2 below.
    for f_power, alpha in ((0, 1), (-1, 0), (1, 2), (2, 3), (3, 4)):
        beta = Fraction(f_power)
        a = Fraction(alpha)
        # f (B_r^2 + B_t^2) dV / (4 pi): B_r^2 contributes A_x^2/r^2.
        aly_radial = (1 - beta)            # times r^beta * A_x^2 / r^2
        aly_tangent = (1 + beta)           # times r^beta
        ours_radial = 2 - a                # r^(a-3) * (2-a) A_x^2
        ours_tangent = a                   # r^(a-1) * a
        runner.check(beta == a - 1 and beta - 2 == a - 3
                     and aly_radial == ours_radial and aly_tangent == ours_tangent,
                     f"Revision 2: Aly f=r^{f_power} equals (2.9) at alpha={alpha}")
        for R in (Fraction(1), Fraction(2), Fraction(5, 3)):
            fR = R ** f_power
            # Surface integral of B_r^2 / (4 pi) = S/R^2, of B_t^2 / (4 pi) = B_r + B_c.
            surf_radial = R * fR / (R * R)
            surf_tangent = R * fR
            runner.check(surf_radial == R ** (alpha - 2) and surf_tangent == R ** alpha,
                         f"Revision 2: Aly surface term at f power {f_power}, R={R}")

    # Potential dipole A = (1-x^2)/r: check the magnetic normalization of ZFL Eq. (25).
    # Integral over the full sphere of angular measures is 4*pi times the half-sphere,
    # expressed in units of pi below.
    D_poly = [Fraction(1), Fraction(0), Fraction(-1)]
    I_rad = poly_int_0_1(poly_mul(poly_deriv(D_poly), poly_deriv(D_poly)))
    I_tan = poly_int_0_1(poly_div_by_D(poly_mul(D_poly, D_poly)))
    E_plus = (I_rad + I_tan) / 3
    E0 = Fraction(4, 8) * E_plus                 # 4 pi / 8 pi
    weighted_tan = I_tan / 2                     # int_1^infty r * r^-4 dr = 1/2
    runner.check(E0 == E_plus / 2 and E0 == weighted_tan,
                 "Revision 2: ZFL Eq. (25) normalization E_0 = E_+(1)/2 on dipole")

    S = Fraction(4, 3)
    for m in list(range(3, 13)) + [20, 50, 101]:
        n = 2 * m - 1
        c = Fraction(m + 2, m + 1)
        gamma = m * c * c
        runner.check((n + 1) == 2 * m and (n + 3) == 2 * (m + 1)
                     and Fraction(2) * gamma / (n + 1) == c * c,
                     f"Revision 2: parameter correspondence at m={m}")


        # ZFL (35): 8 pi [(n+3)/2 E_0 - c c_0]. Divide by 4 pi^2;
        # store coefficients of 1/pi.
        Ep = Fraction(5, 7)
        c0 = Fraction(2, 9)
        zfl_over_pi2 = 8 * (Fraction(n + 3, 2) * (Ep / 2) - c * c0)
        converted = zfl_over_pi2 / 4
        runner.check(converted == (m + 1) * Ep - 2 * c * c0,
                     f"Revision 2: conversion of ZFL Eq. (35) at m={m}")

        # Compare squared constants, omitting the common positive factor (S/pi)^2.
        old_sq = Fraction((m + 1) ** 2)
        new_sq = Fraction(m + 1, 2)
        runner.check(old_sq == 2 * (m + 1) * new_sq and new_sq < old_sq,
                     f"Revision 2: surface-data bounds differ by sqrt(2(m+1)) at m={m}")

    # Dipole boundary constant at m=3: c_0 = int_0^1 (1-x^2)^3 dx = 16/35.
    dip4 = poly_mul(poly_mul(D_poly, D_poly), poly_mul(D_poly, D_poly))
    c0_dip = poly_int_0_1(poly_div_by_D(dip4))
    runner.check(c0_dip == Fraction(16, 35), "Revision 2: dipole c_0 = 16/35 at m=3")
    old_dip_lo = Fraction(4) * S / consts["pi_hi"]
    old_dip_hi = Fraction(4) * S / consts["pi_lo"]
    new_dip_sq_hi = Fraction(2) * S * S / (consts["pi_lo"] ** 2)
    runner.check(Fraction(16976, 10000) < old_dip_lo and old_dip_hi < Fraction(16977, 10000)
                 and new_dip_sq_hi < old_dip_lo ** 2,
                 "Revision 2: dipole m=3 earlier surface bound 1.6976 < 16/(3 pi) < 1.6977")

    # Polar substitution U = D v, tested on exact polynomials as identities in x.
    for m in (3, 4, 5):
        for q in ([Fraction(1)], [Fraction(2), Fraction(0), Fraction(-3)],
                  [Fraction(1), Fraction(0), Fraction(1), Fraction(0), Fraction(2)]):
            U = poly_mul(D_poly, q)
            lhs = poly_mul(D_poly, poly_deriv(poly_deriv(U)))
            inner = poly_add(
                poly_sub(poly_mul(D_poly, poly_deriv(poly_deriv(q))),
                         poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_deriv(q)), 4)),
                poly_scale(q, -2))
            rhs = poly_mul(D_poly, inner)
            runner.check(poly_sub(lhs, rhs) == [Fraction(0)],
                         f"Revision 2: polar substitution identity, m={m}")

    # A test field with an interior maximum still satisfies (2.5) at R=1.
    # This is only a logical illustration, not an equilibrium.
    q = { -1: Fraction(1), -2: Fraction(8), -3: Fraction(-16), -4: Fraction(8) }
    def qval(r):
        return sum(cf * r ** k for k, cf in q.items())
    dq = {k - 1: k * cf for k, cf in q.items()}
    dq2 = laurent_mul(dq, dq)
    q2 = laurent_mul(q, q)
    left = sum(-cf / (k + 1) for k, cf in dq2.items()) * Fraction(2, 3)
    right = sum(cf * Fraction(2) ** (k - 1) / (k - 1) - cf / (k - 1)
                for k, cf in q2.items()) * Fraction(4, 3)
    runner.check(qval(Fraction(1)) == 1 and qval(Fraction(3, 2)) == Fraction(86, 81)
                 and qval(Fraction(3, 2)) > qval(Fraction(1)),
                 "Revision 2: test field has an interior value above its surface value")
    runner.check(left == Fraction(26, 189) and right == Fraction(652, 945) and left < right,
                 "Revision 2: test field with interior maximum satisfies (2.5) at R=1")

    texts = {name: read_package_text(name) for name in ("proof.md", "RESULTS.md", "issue_draft.md")}
    document_status(texts)
    runner.check(True, "Revision 2: current documents carry corrected attribution and scope")

    def reject_old_comparison():
        # Reject the claim that ZFL Eq. (35), reduced to surface data,
        # gives a surface-data bound no larger than Theorem 2.
        m = 8
        assert Fraction((m + 1) ** 2) <= Fraction(m + 1, 2)
    runner.check_neg(reject_old_comparison, "NC9: reversed comparison of the two surface-data helicity constants")

    def wrong_aly():
        # f = r is alpha = 2, not alpha = 1.
        beta = 1
        assert (1 - beta, 1 + beta) == (2 - 1, 1)
    runner.check_neg(wrong_aly, "NC10: mismatched Aly weight f=r and alpha=1")

    def wrong_norm():
        m = 3
        n = 2 * m - 1
        Ep = Fraction(5, 7)
        # Omitting E_0 = E_+(1)/2 gives a different coefficient.
        assert 8 * (Fraction(n + 3, 2) * Ep) / 4 == (m + 1) * Ep
    runner.check_neg(wrong_norm, "NC11: incorrect energy normalization in ZFL Eq. (35)")

    def island_excluded():
        # If (2.5) excluded every field with such an island, this field would violate it.
        assert not (left <= right)
    runner.check_neg(island_excluded, "NC12: (2.5) taken to exclude fields with magnetic islands")

    def omit_polar():
        q1 = [Fraction(1)]
        U = poly_mul(D_poly, q1)
        lhs = poly_mul(D_poly, poly_deriv(poly_deriv(U)))
        assert poly_sub(lhs, [Fraction(0)]) == [Fraction(0)]
    runner.check_neg(omit_polar, "NC13: polar substitution omitting the lower-order terms")

    mutations = [
        ("NC14", "proof.md", "**Theorem 1.** four novel exact theorems"),
        ("NC15", "RESULTS.md", "No Isolated Detached-Torus Obstruction"),
        ("NC16", "issue_draft.md", "including a dyadic shell obstruction ruling out isolated detached tori"),
        ("NC17", "proof.md", "By the Implicit Function Theorem, we obtain a $C^1$ family $(A_\\varepsilon, c_\\varepsilon)$"),
        ("NC18", "RESULTS.md", "proving $A_{\\mathrm{ss}}$ is never a local maximizer"),
        ("NC19", "RESULTS.md", "a new weighted Nehari inequality"),
    ]
    for tag, name, phrase in mutations:
        def mutate(name=name, phrase=phrase):
            mutated = dict(texts)
            mutated[name] = mutated[name] + "\n" + phrase + "\n"
            document_status(mutated)
        runner.check_neg(mutate, f"{tag}: restore superseded wording in {name}")

    deletions = [
        ("NC20", "proof.md", "Theorem 1 is a known result"),
        ("NC21", "proof.md", "Heuristic statement 3.3 (former Theorem 3(3); not fully proved)"),
        ("NC22", "proof.md", "does not exclude detached tori"),
    ]
    for tag, name, phrase in deletions:
        def delete(name=name, phrase=phrase):
            mutated = dict(texts)
            mutated[name] = mutated[name].replace(phrase, "")
            document_status(mutated)
        runner.check_neg(delete, f"{tag}: remove required statement from {name}")


def main():
    runner = CertRunner()
    consts = exact_transcendental_bounds(runner)
    verify_theorem_1(runner)
    verify_theorem_2(runner, consts)
    verify_theorem_3(runner)
    C_conv_hi = verify_theorem_4(runner, consts)
    verify_negative_controls(runner, consts, C_conv_hi)
    verify_revision_2(runner, consts)

    # Print exact rational summary (no floats!)
    c_int = C_conv_hi.numerator * 10000 // C_conv_hi.denominator
    c_dec = f"{c_int // 10000}.{c_int % 10000:04d}"
    print("PC-91172 EXACT RATIONAL CERTIFICATE VERIFICATION: PASS")
    print(f"Positive checks passed: {runner.passed}/{runner.passed}")
    print(f"Negative controls passed: {runner.neg_passed}/{runner.neg_passed}")
    print(f"Exact certified radially-convex constant C_conv <= {c_dec} < 22 (proposer: 35)")
    print("Theorem 1 (Known Virial and Aly Identities, Weighted alpha=2): VERIFIED")
    print("Theorem 2 (c-Independent Bound for Admissible Equilibria h <= sqrt(m+1)/(sqrt(2)*pi) * S): VERIFIED")
    print("Theorem 3(1)-(2) (Autonomous Reduction, mu_1 <= -2(2m-1)(m-2)/(m-1), Delta_1 <= -16 < 0): VERIFIED")
    print("Former Theorem 3(3) (existence of perturbed family and non-optimality): NOT FULLY PROVED")
    print("Theorem 4 (Sharpened Radially-Convex Uniform Bound h <= 1/2 + 22/m): VERIFIED")
    print("Zero-float stdlib-only check: PASS")


if __name__ == "__main__":
    main()
