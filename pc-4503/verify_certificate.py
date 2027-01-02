#!/usr/bin/env python3
"""Exact certificate for the arithmetic claims in pc-4503/proof.md.

Python 3 standard library only. Every comparison uses int or
fractions.Fraction. There is no floating-point arithmetic and no timing.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


CHECKS = 0
NEGATIVES = 0


def fail(message):
    sys.stdout.write("FAIL " + message + "\n")
    sys.exit(1)


def check(condition, message):
    global CHECKS
    CHECKS += 1
    if not condition:
        fail(message)


def expect_false(condition, message):
    """Negative control. `condition` is a claim that must be false."""
    global NEGATIVES
    NEGATIVES += 1
    if condition:
        fail("negative control accepted a wrong input: " + message)


def exp_series_gt(x, target, terms):
    """Return True when the partial sum of exp(x) through `terms` exceeds target.
    For x > 0 every term is positive, so a partial sum is a lower bound.
    """
    total = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        total += term
        term *= x / (k + 1)
    return total > target


def main():
    # Printed Hayden parameters. Lambda is the formalization value
    # Lambda_0 = 5.4 * 10^24 = 54 * 10^23. The subdivision count is
    # m_sub = 4002 * Lambda, and the cell multiplier is at most
    # 600 * m_sub^2 = M0 * Lambda^2.
    Lam = 54 * 10**23
    M0 = 600 * 4002**2
    check(Lam == 54 * 10**23, "Lambda literal")
    check(M0 == 9609602400, "M0 = 600 * 4002^2")
    # m_sub = 2*(2*alpha+1)*Lambda with alpha = 1000.
    check(2 * (2 * 1000 + 1) == 4002, "m_sub coefficient 4002")

    # ------------------------------------------------------------------
    # Theorem 1. Active-cell count is at most |Q0| L^{241/100}.
    # ------------------------------------------------------------------
    check(M0**100 < Lam**41, "M0^100 < Lambda^41")
    check(M0**200 < Lam**82, "M0^200 < Lambda^82")
    # From M0^200 < Lambda^82,
    #   M0^(200k+200) = (M0^200)^(k+1) < Lambda^(82k+82) <= Lambda^(82k+564)
    # for every integer k >= 0, because 82 <= 564. That comparison is the
    # cross-multiplied form of
    #   |Q0| (M0 Lambda^2)^(2k+2) <= |Q0| L^(241/100)
    # with L = Lambda^(2k+4).
    check(82 <= 564, "exponent slack 82 <= 564")
    check(200 * 1 + 200 == 400, "linear coefficient matches 2*(100)")
    # Direct check for the first few levels, cross-multiplied.
    for k in range(0, 6):
        left = M0**(200 * k + 200)
        right = Lam**(82 * k + 564)
        check(left < right, "sparsity cross-multiply at k=" + str(k))

    # The same chain with the false ceiling 240/100 = 2.40 requires
    # M0^100 < Lambda^40, which is false.
    expect_false(M0**100 < Lam**40, "false ceiling exponent 240/100")
    # A volume-linear claim N <= |Q0| L^2 would need M0 <= 1.
    expect_false(M0 <= 1, "false claim that the multiplier is 1")
    # Equality M0^2 = Lambda would kill the strict power. It does not hold.
    expect_false(M0**2 >= Lam, "false claim M0^2 >= Lambda")

    # ------------------------------------------------------------------
    # Geometric margins used by the conditional growth bound.
    # ------------------------------------------------------------------
    # 10000 * Lambda / (Lambda - 1) < 10001.
    check(10000 * Lam < 10001 * (Lam - 1), "ancestor radius factor")
    check(10003**3 < 10**13, "unit-ball cover of the ancestor ball")
    rho = 4 * 10**11
    check(6 * 66 * 10**9 <= rho, "six sectors of 6.6e10 fit in rho")
    # A seventh sector of the same size would exceed the rho used below.
    expect_false(7 * 66 * 10**9 <= rho, "seven sectors do not fit in rho")
    F = M0 * Lam * Lam
    check(F < 10**60, "per-parent child bound below 10^60")
    check(F**2 <= Lam**5, "log_Lambda F <= 5/2")
    # Volume growth F = Lambda^3 would make the exponent 3. It does not.
    expect_false(F <= Lam**2, "false claim F <= Lambda^2")
    cover = 10003**3
    Cg = rho * cover * F
    check(Cg < 10**85, "growth constant below 10^85")
    # The constant is larger than 10^80, so a tighter printed ceiling is false.
    expect_false(Cg < 10**80, "false claim Cg < 10^80")

    # ------------------------------------------------------------------
    # Bernstein margin at the finest scale S = 10^900, alpha = 5/2.
    # ------------------------------------------------------------------
    # h = S^(9/10) = 10^810, R = S^(51/50) = 10^918.
    check(900 * 9 == 810 * 10, "h exponent")
    check(900 * 51 == 918 * 50, "R exponent")
    # (1+R)^(5/2) <= (2R)^(5/2) = 2^(5/2) R^(5/2) < 6 * 10^2295
    # because 2^(5/2) < 6 iff 2^5 < 36.
    check(2**5 < 36, "2^(5/2) < 6")
    check(918 * 5 == 2295 * 2, "R^(5/2) exponent")
    # Cg <= 10^85 and 6 * 10^85 * 10^2295 = 6 * 10^2380 < 10^2381.
    check(6 * 10**2380 < 10**2381, "source-cube population M")
    M = 10**2381
    h3 = 10**2430
    # Worst-case mean: one cube of population h^3. Relative deviation 10^{-9}.
    # gamma increases with the mean for this shape of deviation, so every
    # larger mean used in the proof is easier.
    mu = h3
    u = mu // 10**9
    check(u == 10**2421, "relative deviation 10^{-9}")
    check(u * u >= 10**30 * 2 * M * (mu + u), "Bernstein gamma >= 10^30")
    # Eight parity classes divide the rate by 8. 10^40 / 8 >= 10^30
    # is not how the split works; the proof uses gamma_color >= 10^30
    # after replacing u by u/8 and mu by mu/8, which divides gamma by 8.
    # Check the divided form directly.
    u8 = u // 8
    mu8 = mu // 8
    check(u8 * 8 <= u and mu8 * 8 <= mu, "integer eighths")
    check(u8 * u8 >= 10**28 * 2 * M * (mu8 + u8), "colored gamma >= 10^28")
    # Inflating the population bound to 10^5000 destroys the margin.
    expect_false(
        u * u >= 10**30 * 2 * (10**5000) * (mu + u),
        "Bernstein margin with an inflated population bound",
    )

    # Schedule exponent 27/10 - 2/50 - (51/50)*alpha.
    # Positive for alpha = 5/2, negative for alpha = 3.
    e_ok = Fraction(27, 10) - Fraction(2, 50) - Fraction(51, 50) * Fraction(5, 2)
    e_bad = Fraction(27, 10) - Fraction(2, 50) - Fraction(51, 50) * 3
    check(e_ok == Fraction(11, 100), "schedule exponent 11/100")
    check(e_ok > 0, "sub-volume schedule exponent is positive")
    check(e_bad < 0, "volume schedule exponent is negative")
    expect_false(e_bad > 0, "false claim that exponent 3 still concentrates")

    # ------------------------------------------------------------------
    # Lovasz closure: gamma >= ln(8(D+1)) + 1.
    # ------------------------------------------------------------------
    D = 10**328
    check(216 * 10**324 <= D, "dependency degree")
    # ln(10) < 12/5 because exp(12/5) > 10. The partial sum is a lower bound.
    check(exp_series_gt(Fraction(12, 5), 10, 30), "exp(12/5) > 10")
    # ln(D+1) < ln(10^329) < 329 * ln(10) < 329 * 12/5.
    log_bound = Fraction(329 * 12, 5)
    # ln(8) < ln(10) < 12/5, and D ln(1+1/D) <= 1.
    need = Fraction(12, 5) + log_bound + 1
    check(need < 10**28, "LLL logarithm fits under the colored gamma")
    # A degree of 10^4000 would make the crude logarithm bound exceed 10^30
    # only if we used 4000 digits times 23/10. 4000*23/10 = 9200, still
    # under 10^30. Use an absurd degree whose certified log bound exceeds
    # the claimed gamma of a WEAK schedule that only has gamma = 100.
    weak_need = Fraction(12, 5) + Fraction(10**6 * 12, 5) + 1
    expect_false(weak_need < 100, "LLL fails if the log barrier exceeds gamma")

    # ------------------------------------------------------------------
    # Final density and range, as integers.
    # ------------------------------------------------------------------
    # Image side <= 4 S_0, blocks of side <= 200 h, h = S_*^(9/10),
    # number of blocks along an edge <= 5 S_0 / h, final side <= 1000 S_0
    # once S_0 >= S_*. Density >= 1/(8 * 10^9) for S_0 >= 2 after the
    # (1 - 1/S_0) loss, and 8 * 10^9 <= 10^12.
    check(8 * 10**9 <= 10**12, "density denominator")
    check(200 * 10**810 < 10**820, "range ceiling")
    # The false claim that the range stays below 10 would require
    # 200 * 10^810 < 10, which is absurd.
    expect_false(200 * 10**810 < 10, "false claim that the range is below 10")

    sys.stdout.write("PC-4503 certificate\n")
    sys.stdout.write("Lambda = " + str(Lam) + "\n")
    sys.stdout.write("M0 = " + str(M0) + "\n")
    sys.stdout.write("sparsity exponent 241/100: PASS\n")
    sys.stdout.write("growth constant < 10^85: PASS\n")
    sys.stdout.write("Bernstein gamma >= 10^30 at S = 10^900: PASS\n")
    sys.stdout.write("colored gamma >= 10^28: PASS\n")
    sys.stdout.write("schedule exponent 11/100 for alpha = 5/2: PASS\n")
    sys.stdout.write("schedule exponent negative for alpha = 3: PASS\n")
    sys.stdout.write("LLL closure: PASS\n")
    sys.stdout.write("density >= 10^(-12) and range <= 10^820 for large N: PASS\n")
    sys.stdout.write("checks = " + str(CHECKS) + "\n")
    sys.stdout.write("negative_controls = " + str(NEGATIVES) + "\n")
    sys.stdout.write("ALL PASSED\n")


if __name__ == "__main__":
    main()
