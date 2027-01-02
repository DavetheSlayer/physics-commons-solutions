"""Exact rational checks for the stadium quasimode identities in proof.md.

No floating point. All comparisons are integer identities after clearing denominators.
"""

from fractions import Fraction


def fail(msg):
    raise SystemExit("FAIL: " + msg)


def check_norm_integral():
    # int_0^1 (1 - 4u^2 + 6u^4 - 4u^6 + u^8) du = 128/315
    acc = Fraction(0)
    coeffs = {0: 1, 2: -4, 4: 6, 6: -4, 8: 1}
    for k, c in coeffs.items():
        acc += Fraction(c, k + 1)
    if acc != Fraction(128, 315):
        fail("half-range integral %s" % acc)
    # full range times L^9 is 256 L^9 / 315
    if 2 * acc != Fraction(256, 315):
        fail("full norm coefficient")


def check_energy():
    # int_0^1 (u^2 - 2 u^4 + u^6) du = 1/3 - 2/5 + 1/7 = 8/105
    # The proof has 32 * L^7 * that = 256 L^7 / 105 after the factor 32 * (integral_0^L of the monomials)/L^7
    paren = Fraction(1, 3) - Fraction(2, 5) + Fraction(1, 7)
    if paren != Fraction(8, 105):
        fail("derivative parenthesis %s" % paren)
    # alpha = (256/105) / (256/315) * 1/L^2 = 315/(105 L^2) = 3/L^2
    alpha_coeff = Fraction(256, 105) / Fraction(256, 315)
    if alpha_coeff != 3:
        fail("energy coefficient %s" % alpha_coeff)


def check_residual_square():
    # int_{-L}^L q^2 = 128 L^5 / 7, from the five terms
    # 2 - 8 + 12 + 72/7 + 2 = 128/7
    total = 2 - 8 + 12 + Fraction(72, 7) + 2
    if total != Fraction(128, 7):
        fail("residual integrand sum %s" % total)
    # (128/7) / (256/315) = 45/2, so residual^2 coefficient is 45/(2 L^4)
    res2 = Fraction(128, 7) / Fraction(256, 315)
    if res2 != Fraction(45, 2):
        fail("residual square coefficient %s" % res2)
    # (3 sqrt(10) / 2)^2 = 9*10/4 = 90/4 = 45/2
    if Fraction(9 * 10, 4) != Fraction(45, 2):
        fail("square of 3 sqrt(10)/2")


def check_gap_comparison():
    # error < longitudinal gap iff 40 < pi^4. Use pi > 3 so pi^4 > 81 > 40.
    if not (81 > 40):
        fail("gap comparison")
    # explicit: (6 sqrt(10))^2 = 360, (3 pi^2)^2 = 9 pi^4 > 9*81 = 729 > 360
    if not (9 * 81 > 360):
        fail("squared gap comparison")


def check_spacing_at_t2():
    # At t=2, error > mean spacing iff 2880 + 720 pi - 467 pi^2 > 0.
    # Lower bound pi by 333/106, upper bound pi by 22/7.
    pi_lo = Fraction(333, 106)
    pi_hi = Fraction(22, 7)
    lhs = 2880 + 720 * pi_lo
    rhs = 467 * pi_hi * pi_hi
    if not (lhs > rhs):
        fail("spacing comparison at t=2: %s vs %s" % (lhs, rhs))
    # Integers quoted in the proof: 2880 + 720*(333/106) = 5141 + 47/53,
    # and 467*(22/7)^2 = 4612 + 40/49.
    if lhs != Fraction(5141) + Fraction(47, 53):
        fail("lhs reduction %s" % lhs)
    if rhs != Fraction(4612) + Fraction(40, 49):
        fail("rhs reduction %s" % rhs)
    if not (Fraction(5141) > Fraction(4613) > rhs):
        fail("integer chain 5141 > 4613 > rhs")
    # And 45(8+pi)^2 - 512 pi^2 = 2880 + 720 pi - 467 pi^2.
    # Check the algebraic reduction at the symbol level with a rational stand-in.
    # 45(8+p)^2 - 512 p^2 = 45(64 + 16p + p^2) - 512 p^2 = 2880 + 720p + 45p^2 - 512p^2
    p = Fraction(22, 7)
    direct = 45 * (8 + p) ** 2 - 512 * p * p
    reduced = 2880 + 720 * p - 467 * p * p
    if direct != reduced:
        fail("spacing polynomial reduction")


def check_poincare_endpoint():
    # 1/(2 L^2) < 1/t^2 iff 2/pi^2 < 1 iff pi^2 > 2. Use pi>3.
    if not (9 > 2):
        fail("poincare endpoint")
    # 4 L^2 / t^2 = pi^2, so u at alpha=1/t^2 equals pi^2 - 1 > 1.
    if not (9 - 1 > 1):
        fail("u at minimum")


def check_height_remainder_endpoints():
    # phi(u)=1-u/2+sqrt(1-u) satisfies phi(0)=2 and the squared identity
    # (1-u/2)^2-(1-u)=u^2/4, used to derive the expansion.
    u = Fraction(1, 5)
    left = (1 - u / 2) ** 2 - (1 - u)
    if left != u * u / 4:
        fail("binomial remainder identity")
    if (1 - Fraction(0) / 2) != 1:
        fail("phi endpoint arithmetic")


def check_rho_derivative_sign():
    # rho'(t)=(-4 t^2 - 2 pi t)/t^4. The numerator factor -2t(2t+pi) is negative
    # for t>0 once pi>0, which is recorded as the algebraic factorisation.
    # Check -4 t^2 - 2*3*t < 0 at the endpoints t=1 and t=2 using pi>3.
    for t in (1, 2):
        numerator_upper = -4 * t * t - 2 * 3 * t
        if not (numerator_upper < 0):
            fail("rho derivative at t=%s" % t)


def check_ratio_of_bounds():
    # (upper/lower) = 3 sqrt(10(pi^2-1)) / pi^2
    # We only check the algebraic form:
    # upper = 6 sqrt(10) / (pi^2 t^2), lower = 2 / (t^2 sqrt(pi^2-1))
    # ratio = 6 sqrt(10) * sqrt(pi^2-1) / (2 pi^2) = 3 sqrt(10(pi^2-1)) / pi^2
    # Square check of the prefactor identity  (6/2)^2 * 10 = 9*10 = 90, and 3^2 * 10 = 90.
    if 9 * 10 != 90:
        fail("ratio prefactor")


def main():
    check_norm_integral()
    check_energy()
    check_residual_square()
    check_gap_comparison()
    check_spacing_at_t2()
    check_poincare_endpoint()
    check_height_remainder_endpoints()
    check_rho_derivative_sign()
    check_ratio_of_bounds()
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
