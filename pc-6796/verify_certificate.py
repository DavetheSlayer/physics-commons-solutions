#!/usr/bin/env python3
"""Exact certificate for the conditional disk criterion of PC-6796.

Standard library only. No floats. Exits 2 under python -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def atan_bounds(x, n_terms):
    """Bounds for arctan(x), x rational in (0, 1], by the alternating Taylor series."""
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
    next_abs = xp / (2 * n_terms + 1)
    if n_terms % 2 == 0:
        return s, s + next_abs
    return s - next_abs, s


def pi_bounds():
    """Machin identity pi = 16 arctan(1/5) - 4 arctan(1/239), with series remainders."""
    lo5, hi5 = atan_bounds(Fraction(1, 5), 14)
    lo239, hi239 = atan_bounds(Fraction(1, 239), 6)
    return 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239


def isqrt_lower(y, bits):
    """Greatest multiple of 2^{-bits} whose square is at most y. y >= 0."""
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
    """Least multiple of 2^{-bits} whose square is at least y."""
    q = isqrt_lower(y, bits)
    step = Fraction(1, 1 << bits)
    r = q if q * q >= y else q + step
    while r * r < y:
        r += step
    return r


def binomial_I0():
    """int_0^1 (1-u^2)^4 du."""
    return (
        Fraction(1)
        - Fraction(4, 3)
        + Fraction(6, 5)
        - Fraction(4, 7)
        + Fraction(1, 9)
    )


def eval_chi2_int(a, b, pi2):
    """int_a^b (pi2/4 - x^2)^4 dx, with pi2 a rational stand-in for pi^2."""
    s = Fraction(0)
    A = pi2 / 4
    # (A - x^2)^4 = sum_{k=0}^4 C(4,k) A^{4-k} (-1)^k x^{2k}
    coeffs = [1, -4, 6, -4, 1]
    for k, ck in enumerate(coeffs):
        s += Fraction(ck) * (A ** (4 - k)) * (b ** (2 * k + 1) - a ** (2 * k + 1)) / (2 * k + 1)
    return s


def geometric_mass_lower(pi_lo, pi_hi, rho, n_slabs, bits):
    """Lower bound for int chi_norm(x)^2 * (2/pi) * sqrt(rho^2-x^2) dx over |x|<rho.

    chi_raw = (L^2-x^2)^2 on the whole line is integrated only where |x|<rho < L,
    which is inside the support. The constant 2520 is derived in proof.md.
    """
    pi2_lo = pi_lo * pi_lo
    pi10_hi = pi_hi ** 10
    total = Fraction(0)
    for i in range(n_slabs):
        a = rho * i / n_slabs
        b = rho * (i + 1) / n_slabs
        chord = isqrt_lower(rho * rho - b * b, bits)
        integral = eval_chi2_int(a, b, pi2_lo)
        total += 2520 * chord * integral / pi10_hi
    return total


def area_fraction_upper(pi_lo, rho):
    """Upper bound of |D|/|S_1| = 4 rho^2 / (pi (4+pi))."""
    return 4 * rho * rho / (4 * pi_lo + pi_lo * pi_lo)


def gap_data(n0=40, n_slabs=80, bits=70):
    pi_lo, pi_hi = pi_bounds()
    rho = Fraction(31, 20)
    half_width_ok = pi_lo > 2 * rho
    K2_hi = Fraction(504) / (pi_lo ** 4)
    a2 = 36
    th2_lo = 1 - K2_hi / a2
    th_lo = isqrt_lower(th2_lo, bits)
    G_lo = geometric_mass_lower(pi_lo, pi_hi, rho, n_slabs, bits)
    err = 1 / (pi_lo * n0)
    mi = G_lo - err
    smo_hi = isqrt_upper(1 - mi, bits)
    diff = th_lo - smo_hi
    lb = diff * diff / mi
    alpha_hi = area_fraction_upper(pi_lo, rho)
    margin = lb - alpha_hi
    return {
        "pi_lo": pi_lo,
        "pi_hi": pi_hi,
        "rho": rho,
        "half_width_ok": half_width_ok,
        "K2_hi": K2_hi,
        "th2_lo": th2_lo,
        "th_lo": th_lo,
        "G_lo": G_lo,
        "mi": mi,
        "smo_hi": smo_hi,
        "lb": lb,
        "alpha_hi": alpha_hi,
        "margin": margin,
        "n0": n0,
    }


def algebra_ok():
    """Quasimode constant: K^2 = 504 / pi^4 for chi=(L^2-x^2)^2, L=pi/2."""
    I0 = binomial_I0()
    if I0 != Fraction(128, 315):
        return False
    # ||chi||^2 = 2 L^9 I0 = 256/315 L^9, and L^9=(pi/2)^9 gives pi^9/630.
    if Fraction(256, 315) * Fraction(1, 512) != Fraction(1, 630):
        return False
    # ||chi''||^2 = 128/5 L^5, ratio 63/(2 L^4) = 504/pi^4.
    if Fraction(128, 5) * Fraction(315, 256) != Fraction(63, 2):
        return False
    if Fraction(63, 2) * 16 != 504:
        return False
    return True


def bad_window_fails():
    """A window no wider than the residual cannot force positive spectral mass."""
    pi_lo, _pi_hi = pi_bounds()
    K2_hi = Fraction(504) / (pi_lo ** 4)
    # a = 2 < K, since K^2 > 5 and 4 < 5.
    return K2_hi > 4


def bad_disk_fails():
    """Radius 2 is not strictly inside the stadium."""
    pi_hi_half_upper = pi_bounds()[1] / 2
    return Fraction(2) > pi_hi_half_upper


def bad_constant_fails():
    """Replacing 504 by 503 breaks the integral identity."""
    return Fraction(63, 2) * 16 != 503


def main():
    if not algebra_ok():
        sys.exit(1)
    data = gap_data()
    if not data["half_width_ok"]:
        sys.exit(1)
    if data["th2_lo"] <= 0 or data["th_lo"] <= data["smo_hi"]:
        sys.exit(1)
    if data["mi"] <= 0 or data["margin"] <= 0:
        sys.exit(1)
    if data["margin"] <= Fraction(1, 50):
        sys.exit(1)
    if data["mi"] <= Fraction(9, 10):
        sys.exit(1)
    if data["th2_lo"] <= Fraction(4, 5):
        sys.exit(1)
    if data["K2_hi"] >= Fraction(53, 10) or data["K2_hi"] <= 5:
        sys.exit(1)
    if data["lb"] <= data["alpha_hi"]:
        sys.exit(1)
    controls = 0
    if bad_window_fails():
        controls += 1
    else:
        sys.exit(1)
    if bad_disk_fails():
        controls += 1
    else:
        sys.exit(1)
    if bad_constant_fails():
        controls += 1
    else:
        sys.exit(1)

    # Deterministic integer display of the margin, truncated downward at 10^{-6}.
    margin_micro = (data["margin"] * 1000000).numerator // (data["margin"] * 1000000).denominator
    lines = [
        "PC-6796 conditional disk certificate",
        "quasimode: chi(x)=(L^2-x^2)^2 on [-L,L], L=pi/2",
        "identity: K^2 = 504/pi^4",
        "window half-width a = 6",
        "multiplicity bound M = 1",
        "disk radius rho = 31/20",
        "n0 = 40",
        "checks: algebra = 1",
        "checks: disk inside stadium = 1",
        "checks: spectral mass positive = 1",
        "checks: overlap exceeds exterior mass = 1",
        "checks: disk excess over area fraction = 1",
        "checks: margin > 1/50 = 1",
        "margin_millionths = %d" % margin_micro,
        "negative_controls = %d" % controls,
        "VERDICT: ALL_CHECKS_PASS",
    ]
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
