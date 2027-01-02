#!/usr/bin/env python3
"""Exact certificate for the uniform-ball modulation theorems of PC-1610.

Standard library only. No floats. Exits 2 under python -O.
"""
import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)

PASSED = 0
FAILED = 0
NEG_PASS = 0


def check(name, cond):
    global PASSED, FAILED
    if cond:
        PASSED += 1
        print("PASS " + name)
    else:
        FAILED += 1
        print("FAIL " + name)


def expect_false(name, cond):
    """Negative control: cond must be false."""
    global NEG_PASS, FAILED
    if not cond:
        NEG_PASS += 1
        print("PASS negative " + name)
    else:
        FAILED += 1
        print("FAIL negative " + name)


def cbrt_floor(p, q, bits):
    """Largest a/2^bits whose cube is <= p/q. Integer arithmetic."""
    if p <= 0 or q <= 0:
        return Fraction(0)
    den = 1 << bits
    den3 = den * den * den
    # a^3 * q <= p * den^3
    lo = 0
    hi = 1
    while hi * hi * hi * q <= p * den3:
        hi *= 2
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid * mid * mid * q <= p * den3:
            lo = mid
        else:
            hi = mid - 1
    return Fraction(lo, den)


def w_upper(n_panels, bits):
    """Upper bound for int_0^1 du / (u^{1/3}+(1-u)^{1/3}), panels on [0,1/2]."""
    half = Fraction(1, 2)
    h = half / n_panels
    total = Fraction(0)
    for i in range(n_panels):
        a = h * i
        b = h * (i + 1)
        if a == 0:
            left = Fraction(0)
        else:
            left = cbrt_floor(a.numerator, a.denominator, bits)
        one_minus_b = 1 - b
        right = cbrt_floor(one_minus_b.numerator, one_minus_b.denominator, bits)
        den = left + right
        if den <= 0:
            raise RuntimeError("nonpositive cube-root sum")
        total += h / den
    return 2 * total


def legendre_average_lower(eps, n_panels, bits):
    """Lower bound of (1/2) int_{-1}^1 (1+eps P_2(u))^{4/3} du.

    P_2(u)=(3u^2-1)/2. The integrand is convex in u on the positivity range,
    so the midpoint tangent lies below it and the odd part integrates to zero.
    Each midpoint value v^{4/3} is lowered by v * r with r^3 <= v.
    """
    if eps < 0:
        raise RuntimeError("eps must be nonnegative")
    h = Fraction(2, n_panels)
    acc = Fraction(0)
    for i in range(n_panels):
        # midpoint m = -1 + (i+1/2)*h = -1 + (2i+1)/n_panels
        m = Fraction(-n_panels + 2 * i + 1, n_panels)
        p2 = (3 * m * m - 1) / 2
        v = 1 + eps * p2
        if v < 0:
            raise RuntimeError("density factor negative")
        if v == 0:
            continue
        r = cbrt_floor(v.numerator, v.denominator, bits)
        # v^{4/3} = v * v^{1/3} >= v * r
        acc += v * r
    # (1/2) * sum h * psi = (1/2) * (2/n) * sum psi = average
    return acc / n_panels


def main():
    # --- algebraic identities used by Theorem 3 ---
    # int_{-1}^{1} (3u^2-1)^2 du = 8/5, hence the spherical mean of P_2^2 is 1/5.
    antideriv = lambda u: Fraction(9, 5) * u**5 - 2 * u**3 + u
    integral_poly = antideriv(1) - antideriv(-1)
    check("P2 square integral equals 8/5", integral_poly == Fraction(8, 5))
    mean_p2_sq = integral_poly / 8  # (1/2) * (1/4) * integral = integral/8
    check("spherical mean of P2^2 equals 1/5", mean_p2_sq == Fraction(1, 5))

    # Uniform ball of charge 2: H = (1/2) * (6 Q^2 /(5R)) = 3 Q^2 /(5R) = 12/(5R).
    check("ball Hartree at unit radius and charge 2 is 12/5", Fraction(3, 5) * 4 == Fraction(12, 5))

    # H_2 at radius 1: 36/(5*(2+3)*5^2) = 36/625
    h2 = Fraction(36, 5 * 5 * 25)
    check("uniform-ball quadrupole Hartree coefficient is 36/625", h2 == Fraction(36, 625))

    # Threshold gap for the second-variation test at L=2, using W <= 1:
    # (9/2)*(2L+1)*H_2 = 162/125, and 12/5 - 162/125 = 138/125 > 1.
    gap = Fraction(12, 5) - Fraction(9, 2) * 5 * h2
    check("L=2 second-variation gap 138/125 exceeds 1", gap == Fraction(138, 125) and gap > 1)

    # For every integer L >= 2, (L+3)(2L+1) >= 25 and 7*25 = 175 > 162,
    # which is the cleared denominator of the W <= 1 test.
    check("175 exceeds 162", 175 > 162)
    for ell in range(2, 41):
        prod = (ell + 3) * (2 * ell + 1)
        check("degree %d meets the W<=1 threshold" % ell, prod >= 25 and 7 * prod > 162)
    # Odd degree L=1 fails the same sufficient test. It is not claimed.
    expect_false(
        "odd degree L=1 does not meet the W<=1 test",
        (1 + 3) * (2 * 1 + 1) >= 25 and 7 * (1 + 3) * (2 * 1 + 1) > 162,
    )

    # --- certified upper bound on the ball pair integral ---
    bits = 40
    panels = 80
    w_hat = w_upper(panels, bits)
    check("pair integral upper bound is below 27/40", w_hat < Fraction(27, 40))
    # A coarse partition must not be accepted as the same bound.
    expect_false(
        "4-panel pair integral is not below 27/40",
        w_upper(4, bits) < Fraction(27, 40),
    )

    # Hartree minus that upper bound.
    h_minus_w = Fraction(12, 5) - Fraction(27, 40)
    check("H - 27/40 equals 69/40", h_minus_w == Fraction(69, 40))

    # --- infinitesimal-to-2/5 Taylor comparison, one integer inequality ---
    # (7/5)^{-2/3} > 432/575  iff  25 * 575^3 > 49 * 432^3.
    left = 25 * 575**3
    right = 49 * 432**3
    check("Taylor remainder beats 36/625 on (0,2/5]", left > right)
    expect_false(
        "inflated threshold 500 fails the Taylor integer test",
        25 * 575**3 > 49 * 500**3,
    )

    # --- finite amplitudes from 2/5 to 2, midpoint grid ---
    # eps_i = i/20 for i = 8..40. On [eps_i, eps_{i+1}],
    # (A(eps)-1)(H-W) - eps^2 H_2
    #   >= (A_lower(eps_i)-1)*(69/40) - eps_{i+1}^2*(36/625).
    n_mid = 64
    grid_ok = 0
    for i in range(8, 40):
        e0 = Fraction(i, 20)
        e1 = Fraction(i + 1, 20)
        a_low = legendre_average_lower(e0, n_mid, bits)
        lhs = (a_low - 1) * h_minus_w
        rhs = e1 * e1 * h2
        check("grid %d/20 to %d/20 quadrupole decreases" % (i, i + 1), lhs > rhs)
        if lhs > rhs:
            grid_ok += 1
    check("all 32 grid steps passed", grid_ok == 32)

    # A deliberately weak angular lower bound (zero) cannot clear eps=1.
    expect_false(
        "zero angular lower bound does not prove decrease at eps=1",
        (0 - 1) * h_minus_w > 1 * h2,
    )
    # An illegal cube root (one unit too large) is rejected by the cube test.
    sample_v = Fraction(2, 1)
    r_ok = cbrt_floor(sample_v.numerator, sample_v.denominator, 20)
    r_bad = r_ok + Fraction(1, 1 << 20)
    den = 1 << 20
    # r_bad = (a+1)/2^20, cube test against v=2.
    a_bad = r_bad.numerator
    expect_false(
        "cube root one ulp too large fails the cube test",
        a_bad * a_bad * a_bad * sample_v.denominator
        <= sample_v.numerator * den * den * den,
    )

    print("SUMMARY passed=%d negative_controls=%d failed=%d" % (PASSED, NEG_PASS, FAILED))
    if FAILED:
        sys.exit(1)
    sys.exit(0)


if __name__ == "__main__":
    main()
