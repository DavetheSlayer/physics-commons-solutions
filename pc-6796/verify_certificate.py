#!/usr/bin/env python3
"""Exact certificate for the Weyl-compatible phase-space criterion, PC-6796.

Standard library only. No floats. Exits 2 under python -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def atan_bounds(x, n_terms):
    s = Fraction(0)
    x = Fraction(x)
    xp = x
    x2 = x * x
    for j in range(n_terms):
        term = xp / (2 * j + 1)
        if j % 2 == 1:
            term = -term
        s += term
        xp *= x2
    nxt = xp / (2 * n_terms + 1)
    if n_terms % 2 == 0:
        return s, s + nxt
    return s - nxt, s


def pi_bounds():
    lo5, hi5 = atan_bounds(Fraction(1, 5), 14)
    lo239, hi239 = atan_bounds(Fraction(1, 239), 6)
    return 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239


def isqrt_lower(y, bits):
    y = Fraction(y)
    if y <= 0:
        return Fraction(0)
    scale = 1 << bits
    target = y * scale * scale
    lo_i = 0
    hi_i = scale
    while Fraction(hi_i) ** 2 < target:
        hi_i *= 2
    while lo_i + 1 < hi_i:
        mid = (lo_i + hi_i) // 2
        if Fraction(mid) ** 2 <= target:
            lo_i = mid
        else:
            hi_i = mid
    return Fraction(lo_i, scale)


def isqrt_upper(y, bits):
    step = Fraction(1, 1 << bits)
    r = isqrt_lower(y, bits)
    if r * r < y:
        r += step
    while r * r < y:
        r += step
    return r


def arcsin_upper(z, n_terms):
    """Upper bound for arcsin(z), 0 < z < 1, from the positive Taylor series."""
    z = Fraction(z)
    s = Fraction(0)
    # term k: binom(2k,k) / (4^k (2k+1)) * z^{2k+1}
    term = z
    for k in range(n_terms):
        s += term
        # ratio term_{k+1}/term_k = z^2 * (2k+1)^2 / (2 (k+1) (2k+3)) * (2k+1)/(2k+1) wait
        # binom(2k+2,k+1)/binom(2k,k) = (2k+2)(2k+1)/((k+1)(k+1))
        # / 4, and (2k+1)/(2k+3) from the linear denominators
        ratio = (z * z) * Fraction((2 * k + 2) * (2 * k + 1), 4 * (k + 1) * (k + 1))
        ratio *= Fraction(2 * k + 1, 2 * k + 3)
        term *= ratio
    # remaining terms <= term * sum_{j=0}^inf (z^2)^j = term / (1-z^2)
    return s + term / (1 - z * z)


def algebra_ok():
    I0 = (
        Fraction(1)
        - Fraction(4, 3)
        + Fraction(6, 5)
        - Fraction(4, 7)
        + Fraction(1, 9)
    )
    if I0 != Fraction(128, 315):
        return False
    # int chi^2 = pi^9/630 and uncentered K^2 = 504/pi^4
    if Fraction(256, 315) * Fraction(1, 512) != Fraction(1, 630):
        return False
    if Fraction(128, 5) * Fraction(315, 256) != Fraction(63, 2):
        return False
    if Fraction(63, 2) * 16 != 504:
        return False
    # mean of -chi'' is 3/L^2, so kappa^2 * pi^4 = 144 and centered residual^2 * pi^4 = 360
    if Fraction(3) ** 2 * 16 != 144:
        return False
    if 504 - 144 != 360:
        return False
    # ||chi'||^2 * pi^4 = 96
    s = Fraction(1, 3) - Fraction(2, 5) + Fraction(1, 7)
    if 2 * s != Fraction(16, 105):
        return False
    norm_factor = 32 * (2 * s) * Fraction(315, 256)
    if norm_factor != 6:
        return False
    if norm_factor * 16 != 96:
        return False
    return True


def bad_residual_fails():
    return 504 - 144 != 359


def bad_mean_fails():
    """The Weyl main term is not smaller than 1."""
    pi_lo, _pi_hi = pi_bounds()
    # lower bound of the t=1, a=4 main term (pi*4/2)*(1+pi/4) = 2*pi + pi^2/2
    main = 2 * pi_lo + pi_lo * pi_lo / 2
    return main > 10


def bad_angle_fails():
    """A wide angular window is not smaller than the overlap."""
    wide = 2 * arcsin_upper(Fraction(1, 2), 8) / pi_bounds()[0]
    return wide > Fraction(1, 5)


def main():
    if not algebra_ok():
        sys.exit(1)
    pi_lo, pi_hi = pi_bounds()
    bits = 60
    # Centered residual and derivative.
    R2_hi = Fraction(360) / (pi_lo ** 4)
    psip2_hi = Fraction(96) / (pi_lo ** 4)
    a2 = 16  # half-width 4
    if R2_hi >= a2:
        sys.exit(1)
    sig_lo = 1 - R2_hi / a2
    # Weyl main term at t=2, half-width 4: 4*pi + pi^2/2
    mean_hi = 4 * pi_hi + pi_hi * pi_hi / 2
    M = 18
    if mean_hi >= M:
        sys.exit(1)
    if sig_lo <= 0:
        sys.exit(1)
    th2_lo = sig_lo / M
    th_lo = isqrt_lower(th2_lo, bits)
    # Angular width and boundary strip.
    delta = Fraction(1, 500)
    dy = Fraction(1, 1000)
    n0 = 50000
    prop_hi = 2 * arcsin_upper(delta, 6) / pi_lo
    m_hi = 2 * dy / pi_lo + 1 / (pi_lo * n0)
    sqrt_m = isqrt_upper(m_hi, bits)
    eps_hi = isqrt_upper(psip2_hi, bits) / (delta * n0)
    diff = th_lo - sqrt_m - eps_hi
    if diff <= 0:
        sys.exit(1)
    excess = diff * diff
    if excess <= prop_hi:
        sys.exit(1)
    if excess < 5 * prop_hi:
        sys.exit(1)
    # Physical pigeonhole cannot beat the rectangle area fraction.
    rect_frac_lo = 4 / (4 + pi_hi)  # |R|/|S_1| = 4/(4+pi), lower bound uses pi_hi
    if th2_lo >= rect_frac_lo:
        sys.exit(1)
    controls = 0
    if bad_residual_fails():
        controls += 1
    else:
        sys.exit(1)
    if bad_mean_fails():
        controls += 1
    else:
        sys.exit(1)
    if bad_angle_fails():
        controls += 1
    else:
        sys.exit(1)
    margin = excess - prop_hi
    micro = (margin * 1000000).numerator // (margin * 1000000).denominator
    mean_micro = (mean_hi * 1000000).numerator // (mean_hi * 1000000).denominator
    lines = [
        "PC-6796 Weyl-compatible phase-space certificate",
        "centered residual: R^2 = 360/pi^4",
        "window half-width a = 4",
        "multiplicity bound M = 18",
        "Weyl main term at t=2 is < 18",
        "angular width delta = 1/500",
        "boundary strip dy = 1/1000",
        "n0 = 50000",
        "checks: algebra = 1",
        "checks: mean below M = 1",
        "checks: phase-space excess = 1",
        "checks: excess > 5 times Liouville proportion = 1",
        "checks: rectangle pigeonhole fails = 1",
        "mean_millionths_upper = %d" % mean_micro,
        "margin_millionths = %d" % micro,
        "negative_controls = %d" % controls,
        "VERDICT: ALL_CHECKS_PASS",
    ]
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
