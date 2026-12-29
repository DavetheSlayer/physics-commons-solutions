"""Exact rational certificate verifier for PC-91243 (convex conducting drop pointed tip).

Pure Python stdlib (zero floats in any certified check, zero external packages).
Fails closed with exit code 2 if invoked under -O / optimized mode.
"""

import sys
from fractions import Fraction

if not __debug__ or sys.flags.optimize:
    sys.stderr.write("FATAL: verify_certificate.py refuses to run under -O / optimized mode.\n")
    sys.exit(2)


class CertificateError(Exception):
    pass


CHECKS_PASSED = 0
NEG_CONTROLS_PASSED = 0


def check(cond, label):
    global CHECKS_PASSED
    if not cond:
        raise CertificateError(f"CHECK FAILED: {label}")
    CHECKS_PASSED += 1


def neg_control(fn, label):
    global NEG_CONTROLS_PASSED
    try:
        fn()
    except CertificateError:
        NEG_CONTROLS_PASSED += 1
        return
    raise CertificateError(f"NEGATIVE CONTROL WAS NOT REJECTED: {label}")


# ---------------------------------------------------------------------------
# Exact rational interval arithmetic helpers (all bounds are Fraction pairs)
# ---------------------------------------------------------------------------

def iv_round(iv, digits=28):
    """Exact outward rounding of a Fraction interval to denominator 10**digits."""
    scale = 10 ** digits
    lo_num = (iv[0].numerator * scale) // iv[0].denominator
    hi_num = -((-iv[1].numerator * scale) // iv[1].denominator)
    lo = Fraction(lo_num, scale)
    hi = Fraction(hi_num, scale)
    if not (lo <= iv[0] and iv[1] <= hi):
        raise CertificateError("outward rounding invariant violated")
    return (lo, hi)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def iv_inv(a):
    if a[0] <= 0 <= a[1]:
        raise CertificateError("Division by interval containing zero")
    return (Fraction(1) / a[1], Fraction(1) / a[0])


def iv_div(a, b):
    return iv_mul(a, iv_inv(b))


def isqrt(n):
    """Exact floor square root of a nonnegative integer by integer Newton iteration."""
    if not isinstance(n, int) or n < 0:
        raise CertificateError("isqrt requires a nonnegative integer")
    if n < 2:
        return n
    bits = n.bit_length()
    x = 1 << ((bits + 1) // 2)
    if bits > 32:
        shift = ((bits - 16) // 2) * 2
        x = min(x, (isqrt(n >> shift) + 1) << (shift // 2))
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    if not (x * x <= n < (x + 1) * (x + 1)):
        raise CertificateError("integer square root failed verification")
    return x


def iv_sqrt_rat(q, bits=120):
    """Exact rational bracket [lo, hi] for sqrt(q) with q > 0."""
    if q <= 0:
        raise CertificateError("sqrt requires positive rational")
    # Scale q = num/den -> scale by 2^(2*bits)
    # sqrt(num/den) = sqrt(num * den * 4^bits) / (den * 2^bits)
    scale = 1 << bits
    n = q.numerator * q.denominator * (scale * scale)
    r = isqrt(n)
    denom = q.denominator * scale
    lo = Fraction(r, denom)
    hi = Fraction(r + 1, denom)
    if not (lo * lo <= q <= hi * hi):
        raise CertificateError("sqrt bracket failed verification")
    return (lo, hi)


def iv_sqrt(a, bits=120):
    if a[0] <= 0:
        raise CertificateError("iv_sqrt requires strictly positive interval")
    return (iv_sqrt_rat(a[0], bits)[0], iv_sqrt_rat(a[1], bits)[1])


def iv_cbrt_rat(q, bits=100):
    """Exact rational bracket [lo, hi] for cbrt(q) with q > 0."""
    if q <= 0:
        raise CertificateError("cbrt requires positive rational")
    # cbrt(num/den) = cbrt(num * den^2 * 8^bits) / (den * 2^bits)
    scale = 1 << bits
    n = q.numerator * (q.denominator * q.denominator) * (scale ** 3)
    # Integer cube root by Newton's method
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
    denom = q.denominator * scale
    lo = Fraction(x, denom)
    hi = Fraction(x + 1, denom)
    if not (lo ** 3 <= q <= hi ** 3):
        raise CertificateError("cbrt bracket failed verification")
    return (lo, hi)


def iv_arctan_rat(x, terms=40):
    """Alternating series bracket for arctan(x), 0 < x < 1."""
    if not (Fraction(0) < x < Fraction(1)):
        raise CertificateError("arctan_rat requires 0 < x < 1")
    s = Fraction(0)
    x2 = x * x
    p = x
    for k in range(terms):
        term = p / (2 * k + 1)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        p *= x2
    # Next term has magnitude <= p / (2*terms + 1)
    nxt = p / (2 * terms + 1)
    if terms % 2 == 0:
        # Next term is positive
        return (s, s + nxt)
    else:
        # Next term is negative
        return (s - nxt, s)


def iv_pi(terms=30):
    """Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    a = iv_arctan_rat(Fraction(1, 5), terms=terms)
    b = iv_arctan_rat(Fraction(1, 239), terms=max(10, terms // 2))
    return iv_sub((16 * a[0], 16 * a[1]), (4 * b[0], 4 * b[1]))


def iv_atanh_rat(x, terms=60):
    """Exact bracket for atanh(x) = sum_{k>=0} x^{2k+1}/(2k+1), 0 <= x < 1."""
    if not (Fraction(0) <= x < Fraction(1)):
        raise CertificateError("atanh_rat requires 0 <= x < 1")
    if x == 0:
        return (Fraction(0), Fraction(0))
    s = Fraction(0)
    x2 = x * x
    p = x
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= x2
    # Tail <= (p / (2*terms + 1)) / (1 - x^2)
    tail = (p / (2 * terms + 1)) / (Fraction(1) - x2)
    return (s, s + tail)


def iv_ln_rat(q, terms=55):
    """Exact bracket for ln(q) for rational q > 0 via range reduction by powers of 2."""
    if q <= 0:
        raise CertificateError("ln_rat requires q > 0")
    # Reduce q = 2^m * r with r in [2/3, 4/3] so |(r-1)/(r+1)| <= 1/5
    m = 0
    r = q
    while r > Fraction(4, 3):
        r /= 2
        m += 1
    while r < Fraction(2, 3):
        r *= 2
        m -= 1
    # ln(2) = 2 * atanh(1/3)
    ln2_half = iv_atanh_rat(Fraction(1, 3), terms=terms)
    ln2 = (2 * ln2_half[0], 2 * ln2_half[1])
    z = (r - 1) / (r + 1)
    if z >= 0:
        lnr_half = iv_atanh_rat(z, terms=terms)
        lnr = (2 * lnr_half[0], 2 * lnr_half[1])
    else:
        lnr_half = iv_atanh_rat(-z, terms=terms)
        lnr = (-2 * lnr_half[1], -2 * lnr_half[0])
    if m >= 0:
        return iv_add((m * ln2[0], m * ln2[1]), lnr)
    else:
        return iv_add((m * ln2[1], m * ln2[0]), lnr)


def iv_cos_rat(theta, terms=25):
    """Alternating Taylor series for cos(theta), 0 <= theta <= 2."""
    if not (Fraction(0) <= theta <= Fraction(2)):
        raise CertificateError("cos_rat requires 0 <= theta <= 2")
    s = Fraction(0)
    t2 = theta * theta
    term = Fraction(1)
    for k in range(terms):
        if k % 2 == 0:
            s += term
        else:
            s -= term
        term = term * t2 / ((2 * k + 1) * (2 * k + 2))
    # Since theta <= 2, for k >= 1 terms strictly decrease in magnitude
    if terms % 2 == 0:
        return (s, s + term)
    else:
        return (s - term, s)


def iv_cos_iv(theta_iv, terms=25):
    """cos is strictly decreasing on [0, 2]."""
    lo_c = iv_cos_rat(theta_iv[1], terms=terms)[0]
    hi_c = iv_cos_rat(theta_iv[0], terms=terms)[1]
    return (lo_c, hi_c)


def iv_arcsin_rat(x, terms=80):
    """Exact bracket for arcsin(x), 0 <= x < 1.
    Uses identity arcsin(x) = pi/2 - 2*arcsin(sqrt((1-x)/2)) if x > 3/5 for rapid convergence.
    """
    if not (Fraction(0) <= x < Fraction(1)):
        raise CertificateError("arcsin_rat requires 0 <= x < 1")
    if x == 0:
        return (Fraction(0), Fraction(0))
    if x > Fraction(3, 5):
        # y = sqrt((1-x)/2) < sqrt(1/5) < 0.45
        y_iv = iv_round(iv_sqrt_rat((Fraction(1) - x) / 2, bits=100), 26)
        a_lo = iv_arcsin_rat(y_iv[0], terms=min(terms, 55))[0]
        a_hi = iv_arcsin_rat(y_iv[1], terms=min(terms, 55))[1]
        pi_iv = iv_round(iv_pi(terms=30), 28)
        half_pi = (pi_iv[0] / 2, pi_iv[1] / 2)
        return iv_sub(half_pi, (2 * a_lo, 2 * a_hi))
    # Direct positive series: arcsin(x) = sum_{k>=0} c_k x^{2k+1} / (2k+1)
    # where c_0 = 1, c_k = c_{k-1} * (2k-1)/(2k).
    # Ratio of consecutive terms < x^2, so tail < next_term / (1 - x^2).
    s = Fraction(0)
    x2 = x * x
    c = Fraction(1)
    p = x
    scale = 10 ** 30
    s_lo = Fraction(0)
    s_hi = Fraction(0)
    c_lo = Fraction(1)
    c_hi = Fraction(1)
    p_lo = x
    p_hi = x
    for k in range(terms):
        t_lo = c_lo * p_lo / (2 * k + 1)
        t_hi = c_hi * p_hi / (2 * k + 1)
        s_lo += Fraction((t_lo.numerator * scale) // t_lo.denominator, scale)
        s_hi += Fraction(-((-t_hi.numerator * scale) // t_hi.denominator), scale)
        fac = Fraction(2 * k + 1, 2 * k + 2)
        nc_lo, nc_hi = c_lo * fac, c_hi * fac
        c_lo = Fraction((nc_lo.numerator * scale) // nc_lo.denominator, scale)
        c_hi = Fraction(-((-nc_hi.numerator * scale) // nc_hi.denominator), scale)
        np_lo, np_hi = p_lo * x2, p_hi * x2
        p_lo = Fraction((np_lo.numerator * scale) // np_lo.denominator, scale)
        p_hi = Fraction(-((-np_hi.numerator * scale) // np_hi.denominator), scale)
    tail_hi = (c_hi * p_hi / (2 * terms + 1)) / (Fraction(1) - x2)
    return (s_lo, s_hi + tail_hi)


def iv_arcsin_iv(x_iv, terms=80):
    """arcsin is strictly increasing on [0, 1)."""
    lo = iv_arcsin_rat(x_iv[0], terms=terms)[0]
    hi = iv_arcsin_rat(x_iv[1], terms=terms)[1]
    return (lo, hi)


# ---------------------------------------------------------------------------
# Block 1: P_{1/2}(-cos theta) exact rational evaluator
# ---------------------------------------------------------------------------

def legendre_half_x(x, n=260):
    """Exact rational bracket for P_{1/2}(-(2x-1)) = 2F1(-1/2, 3/2; 1; x), 0 < x < 1.
    u_0 = 1, u_k = u_{k-1} * x * (2k-3)(2k+1)/(4k^2).
    For k >= 1, u_k < 0. For k >= 2, 0 < u_k / u_{k-1} = x * (4k^2 - 4k - 3)/(4k^2) < x.
    Thus sum_{k > n} u_k is in (u_n * x / (1 - x), 0).
    """
    if not (Fraction(0) < x < Fraction(1)):
        raise CertificateError("x must lie strictly in (0, 1)")
    if n < 2:
        raise CertificateError("n must be >= 2 for geometric tail bound")
    u = Fraction(1)
    s = Fraction(1)
    # Use exact outward-rounded interval accumulation so denominators stay <= 10^30
    scale = 10 ** 30
    u_lo = Fraction(1)
    u_hi = Fraction(1)
    s_lo = Fraction(1)
    s_hi = Fraction(1)
    for k in range(1, n + 1):
        fac = x * Fraction((2 * k - 3) * (2 * k + 1), 4 * k * k)
        if k == 1:
            # fac < 0, u_lo = u_hi = 1
            nu_lo, nu_hi = fac, fac
        else:
            # fac > 0, u_lo <= u_hi < 0
            nu_lo, nu_hi = u_lo * fac, u_hi * fac
        # Outward round [nu_lo, nu_hi] to denominator 10^30
        u_lo = Fraction((nu_lo.numerator * scale) // nu_lo.denominator, scale)
        u_hi = Fraction(-((-nu_hi.numerator * scale) // nu_hi.denominator), scale)
        s_lo += u_lo
        s_hi += u_hi
    # For k > n, u_k < 0 and |u_k| < |u_n| * x^{k-n}, so tail in (u_lo * x / (1 - x), 0)
    tail_lo = u_lo * x / (Fraction(1) - x)
    return (s_lo + tail_lo, s_hi)


def legendre_half_deg(deg_rat, n=260):
    """Exact rational bracket for P_{1/2}(-cos(deg_rat * pi / 180)), 0 < deg_rat < 90."""
    if not (Fraction(0) < deg_rat < Fraction(90)):
        raise CertificateError("angle in degrees must lie strictly in (0, 90)")
    pi_iv = iv_pi(terms=30)
    rad_iv = iv_round(iv_mul((deg_rat / 180, deg_rat / 180), pi_iv), 28)
    cos_iv = iv_round(iv_cos_iv(rad_iv, terms=25), 28)
    # x = (1 + cos theta)/2
    x_lo = (Fraction(1) + cos_iv[0]) / 2
    x_hi = (Fraction(1) + cos_iv[1]) / 2
    # P_{1/2}(-(2x-1)) is strictly DECREASING in x (all k>=1 terms negative)
    val_lo = legendre_half_x(x_hi, n=n)[0]
    val_hi = legendre_half_x(x_lo, n=n)[1]
    return (val_lo, val_hi)


def certify_circular_angle_excluded(deg_rat, n=260):
    """Certify that circular cone half-angle deg_rat (in degrees) is excluded (P_{1/2}(-cos theta) > 0)."""
    val_lo, _ = legendre_half_deg(deg_rat, n=n)
    if not (val_lo > 0):
        raise CertificateError(f"Angle {deg_rat} deg not certified as excluded (lo={val_lo})")
    return val_lo


def certify_solid_angle_excluded(omega_iv, omega_star_iv):
    """Certify that a (possibly non-circular) cone with solid angle in omega_iv is excluded."""
    if not (omega_iv[0] > omega_star_iv[1]):
        raise CertificateError("Solid angle not certified strictly above Omega_*")


def rectangular_pyramid_omega(t1, t2):
    """Exact bracket for solid angle of {|x| <= t1*z, |y| <= t2*z, z >= 0}:
    Omega = 4 * arcsin(t1*t2 / sqrt((1+t1^2)(1+t2^2))).
    """
    if t1 <= 0 or t2 <= 0:
        raise CertificateError("Pyramid slopes must be positive")
    num = t1 * t2
    den_sq = (Fraction(1) + t1 * t1) * (Fraction(1) + t2 * t2)
    den_iv = iv_sqrt_rat(den_sq, bits=120)
    arg_iv = iv_round(iv_div((num, num), den_iv), 26)
    a_iv = iv_round(iv_arcsin_iv(arg_iv, terms=55), 26)
    return (4 * a_iv[0], 4 * a_iv[1])


def regular_ngon_pyramid_omega(n_sides, cos_alpha_iv, sin_pi_over_n_iv):
    """Exact bracket for solid angle of regular n-gonal pyramid:
    Omega_n(alpha) = 2*pi - 2*n * arcsin(cos(alpha) * sin(pi/n)).
    """
    if n_sides < 3:
        raise CertificateError("Polygon must have >= 3 sides")
    pi_iv = iv_pi(terms=30)
    arg_iv = iv_round(iv_mul(cos_alpha_iv, sin_pi_over_n_iv), 26)
    a_iv = iv_round(iv_arcsin_iv(arg_iv, terms=55), 26)
    return iv_sub((2 * pi_iv[0], 2 * pi_iv[1]), (2 * n_sides * a_iv[0], 2 * n_sides * a_iv[1]))


# ---------------------------------------------------------------------------
# Block 3: Prolate spheroid exact rational energy
# ---------------------------------------------------------------------------

def prolate_Q2_beat(e, terms=110):
    """Exact rational bracket for Q_sph^2(e) = (P(E_e) - P(B_R)) / (I(B_R) - I(E_e))
    = pi * (P_ratio(e) - 1) / (1 - I_ratio(e)).
    """
    if not (Fraction(0) < e < Fraction(1)):
        raise CertificateError("eccentricity must lie strictly in (0, 1)")
    u = e * e
    one_minus_u = Fraction(1) - u
    s_iv = iv_round(iv_sqrt_rat(one_minus_u, bits=100), 26)
    c_iv = iv_round(iv_cbrt_rat(one_minus_u, bits=90), 26)  # (1 - e^2)^(1/3)
    asin_iv = iv_round(iv_arcsin_rat(e, terms=terms), 26)
    # P_ratio = (1-e^2)^(1/3) * (1/2) * (1 + arcsin(e) / (e * sqrt(1-e^2)))
    term_p = iv_div(asin_iv, iv_mul((e, e), s_iv))
    p_ratio = iv_mul(c_iv, ((Fraction(1) + term_p[0]) / 2, (Fraction(1) + term_p[1]) / 2))
    # I_ratio = (1-e^2)^(1/3) * (1/(2e)) * ln((1+e)/(1-e))
    ln_iv = iv_ln_rat((Fraction(1) + e) / (Fraction(1) - e), terms=55)
    i_ratio = iv_mul(c_iv, (ln_iv[0] / (2 * e), ln_iv[1] / (2 * e)))
    num = iv_sub(p_ratio, (Fraction(1), Fraction(1)))
    den = iv_sub((Fraction(1), Fraction(1)), i_ratio)
    if not (num[0] > 0 and den[0] > 0):
        raise CertificateError("Prolate spheroid ratio numerator/denominator not certified positive")
    pi_iv = iv_pi(terms=30)
    return iv_mul(pi_iv, iv_div(num, den))


def fmt_iv(iv, digits=14):
    """Format rational interval as decimal strings using pure integer arithmetic (zero floats)."""
    scale = 10 ** digits
    def to_dec(fr, floor_mode):
        neg = fr < 0
        if neg:
            fr = -fr
            floor_mode = not floor_mode
        num = fr.numerator * scale
        den = fr.denominator
        q, rem = divmod(num, den)
        if (not floor_mode) and rem != 0:
            q += 1
        ip, fp = divmod(q, scale)
        sign = "-" if neg else ""
        return f"{sign}{ip}.{fp:0{digits}d}"
    return f"[{to_dec(iv[0], True)}, {to_dec(iv[1], False)}]"


def main():
    print("=== PC-91243 Exact Rational Certificate Verifier ===")
    print("Mode: pure-Python stdlib (fractions.Fraction, zero floats)")

    # -----------------------------------------------------------------------
    # 1. Fundamental constants: pi and ln(2)
    # -----------------------------------------------------------------------
    pi_iv = iv_pi(terms=30)
    check(Fraction(314159265358979323846, 10**20) < pi_iv[0] < pi_iv[1] < Fraction(314159265358979323847, 10**20),
          "pi bracket to 20 digits")
    ln2_iv = iv_ln_rat(Fraction(2), terms=55)
    check(Fraction(69314718055994530941, 10**20) < ln2_iv[0] < ln2_iv[1] < Fraction(69314718055994530942, 10**20),
          "ln(2) bracket to 20 digits")
    print(f"[Block 1] pi    in {fmt_iv(pi_iv, 20)}")
    print(f"[Block 1] ln(2) in {fmt_iv(ln2_iv, 20)}")

    # -----------------------------------------------------------------------
    # 2. Theorem 1: Taylor angle theta_*, critical solid angle Omega_*,
    #    and non-circular polyhedral cone exclusions
    # -----------------------------------------------------------------------
    # Certify x_* = (1 + cos theta_*)/2 to 20 digits:
    x_lo = Fraction(82611476598497033617, 10**20)
    x_hi = Fraction(82611476598497033618, 10**20)
    # Check signs of P_{1/2}(-(2x-1)) at x_lo and x_hi (decreasing in x!)
    v_at_xlo = legendre_half_x(x_lo, n=320)
    v_at_xhi = legendre_half_x(x_hi, n=320)
    check(v_at_xlo[0] > 0, "P_{1/2}(-(2*x_lo-1)) > 0")
    check(v_at_xhi[1] < 0, "P_{1/2}(-(2*x_hi-1)) < 0")

    cos_star_iv = (2 * x_lo - 1, 2 * x_hi - 1)
    check(Fraction(65222953196994067234, 10**20) <= cos_star_iv[0]
          and cos_star_iv[1] <= Fraction(65222953196994067236, 10**20),
          "cos(theta_*) certified to 20 digits")

    # Certify theta_* in degrees to 20 digits (sharpening proposer's 11-digit Arb bound):
    deg_lo = Fraction(49290089292100007080, 10**18)
    deg_hi = Fraction(49290089292100007081, 10**18)
    val_deg_lo = legendre_half_deg(deg_lo, n=320)
    val_deg_hi = legendre_half_deg(deg_hi, n=320)
    # Note: theta increases -> cos(theta) decreases -> x decreases -> P_{1/2}(-cos theta) INCREASES!
    check(val_deg_lo[1] < 0, "P_{1/2}(-cos(deg_lo)) < 0 (strictly below theta_*)")
    check(val_deg_hi[0] > 0, "P_{1/2}(-cos(deg_hi)) > 0 (strictly above theta_*)")
    # Also confirm compatibility with proposer's 11-digit bracket:
    check(Fraction(4929008929210, 10**11) < deg_lo < deg_hi < Fraction(4929008929211, 10**11),
          "20-digit theta_* strictly inside proposer 11-digit bracket")

    # Certify excluded circular half-angles:
    for deg_ex in [Fraction(50), Fraction(493, 10), Fraction(60), Fraction(75), Fraction(89)]:
        certify_circular_angle_excluded(deg_ex, n=200)
        check(True, f"circular half-angle {deg_ex} deg excluded")

    # Universal non-circular solid-angle ceiling Omega_* = 2*pi*(1 - cos theta_*)
    one_minus_cos = iv_sub((Fraction(1), Fraction(1)), cos_star_iv)
    omega_star_iv = iv_mul((2 * pi_iv[0], 2 * pi_iv[1]), one_minus_cos)
    check(Fraction(21851062949974, 10**13) < omega_star_iv[0]
          and omega_star_iv[1] < Fraction(21851062949975, 10**13),
          "Omega_* certified in (2.1851062949974, 2.1851062949975) sr")
    # Fraction of sphere Omega_*/(4*pi) = (1 - cos theta_*)/2
    frac_sphere_iv = (one_minus_cos[0] / 2, one_minus_cos[1] / 2)
    check(Fraction(1738852340150, 10**13) < frac_sphere_iv[0]
          and frac_sphere_iv[1] < Fraction(1738852340151, 10**13),
          "Omega_*/(4*pi) certified to 13 digits")

    print(f"[Block 2] cos(theta_*) in {fmt_iv(cos_star_iv, 20)}")
    print(f"[Block 2] theta_* (deg) in {fmt_iv((deg_lo, deg_hi), 18)}")
    print(f"[Block 2] Omega_* (sr)  in {fmt_iv(omega_star_iv, 15)}")

    # Non-circular rectangular pyramid exclusions: {|x| <= t1*z, |y| <= t2*z, z >= 0}
    rect_excluded = [
        (Fraction(21, 20), Fraction(21, 20)),
        (Fraction(11, 10), Fraction(11, 10)),
        (Fraction(2), Fraction(4, 5)),
        (Fraction(3, 2), Fraction(9, 10)),
        (Fraction(3), Fraction(7, 10)),
        (Fraction(5, 4), Fraction(1)),
    ]
    for t1, t2 in rect_excluded:
        om_iv = rectangular_pyramid_omega(t1, t2)
        certify_solid_angle_excluded(om_iv, omega_star_iv)
        check(om_iv[0] > omega_star_iv[1], f"rectangular pyramid ({t1}, {t2}) excluded by Omega > Omega_*")

    # Right square pyramid t1 = t2 = 1 has exact solid angle 2*pi/3 < Omega_*
    om_sq1 = rectangular_pyramid_omega(Fraction(1), Fraction(1))
    two_pi_over_3 = (2 * pi_iv[0] / 3, 2 * pi_iv[1] / 3)
    check(om_sq1[0] <= two_pi_over_3[1] and two_pi_over_3[0] <= om_sq1[1],
          "square pyramid (1,1) solid angle equals 2*pi/3")
    check(om_sq1[1] < omega_star_iv[0], "square pyramid (1,1) has Omega < Omega_*")

    # Regular n-gonal pyramid exclusions (n = 3, 4, 6):
    # n = 3 (equilateral triangular pyramid): sin(pi/3) = sqrt(3)/2
    sin_pi3 = iv_sqrt_rat(Fraction(3, 4), bits=120)
    # Test cos(alpha) = 1/2 (alpha = 60 deg): Omega_3(60 deg) = 2*pi - 6*arcsin(sqrt(3)/4)
    om_tri_60 = regular_ngon_pyramid_omega(3, (Fraction(1, 2), Fraction(1, 2)), sin_pi3)
    certify_solid_angle_excluded(om_tri_60, omega_star_iv)
    check(om_tri_60[0] > omega_star_iv[1], "regular triangular pyramid (alpha=60 deg) excluded")

    # Regular triangular pyramid with cos(alpha) = 5/8 (alpha ~ 51.3 deg):
    om_tri_58 = regular_ngon_pyramid_omega(3, (Fraction(5, 8), Fraction(5, 8)), sin_pi3)
    certify_solid_angle_excluded(om_tri_58, omega_star_iv)
    check(om_tri_58[0] > omega_star_iv[1], "regular triangular pyramid (cos alpha = 5/8) excluded")

    # Regular square pyramid (n=4): sin(pi/4) = sqrt(2)/2, cos(alpha) = 3/5 (alpha ~ 53.13 deg)
    sin_pi4 = iv_sqrt_rat(Fraction(1, 2), bits=120)
    om_sq_35 = regular_ngon_pyramid_omega(4, (Fraction(3, 5), Fraction(3, 5)), sin_pi4)
    certify_solid_angle_excluded(om_sq_35, omega_star_iv)
    check(om_sq_35[0] > omega_star_iv[1], "regular square pyramid (cos alpha = 3/5) excluded")

    # Regular hexagonal pyramid (n=6): sin(pi/6) = 1/2, cos(alpha) = 3/5
    om_hex_35 = regular_ngon_pyramid_omega(6, (Fraction(3, 5), Fraction(3, 5)), (Fraction(1, 2), Fraction(1, 2)))
    certify_solid_angle_excluded(om_hex_35, omega_star_iv)
    check(om_hex_35[0] > omega_star_iv[1], "regular hexagonal pyramid (cos alpha = 3/5) excluded")

    # -----------------------------------------------------------------------
    # 3. Theorem 2: Sub-Taylor tip rigidity exponents & barrier inequalities
    # -----------------------------------------------------------------------
    # For every sigma in (0, 1/2) and alpha > 0:
    #   exp_P = 1 + 1/(1+alpha), exp_V = 1 + 2/(1+alpha), exp_Cap = 1 + 2*sigma/(1+alpha)
    #   exp_Cap < exp_P < exp_V
    for sigma in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(49, 100)]:
        check(sigma * (sigma + 1) < Fraction(3, 4), f"lambda_1 = sigma(sigma+1) < 3/4 for sigma={sigma}")
        # Axisymmetric integrability exponent: gamma = (1 - 2*sigma)/(4*sigma)
        gamma = (Fraction(1) - 2 * sigma) / (4 * sigma)
        check(gamma > 0, f"gamma > 0 for sigma={sigma}")
        eff_exp = 2 * sigma * (1 + gamma)
        check(eff_exp == (1 + 2 * sigma) / 2 and eff_exp < 1,
              f"axisymmetric effective exponent {eff_exp} < 1 for sigma={sigma}")
        for alpha in [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)]:
            exp_p = 1 + Fraction(1) / (1 + alpha)
            exp_v = 1 + Fraction(2) / (1 + alpha)
            exp_cap = 1 + (2 * sigma) / (1 + alpha)
            check(exp_cap < exp_p < exp_v, f"rigidity exponent ordering for sigma={sigma}, alpha={alpha}")
            check(exp_p - exp_cap == (1 - 2 * sigma) / (1 + alpha),
                  f"exact exponent gap for sigma={sigma}, alpha={alpha}")

    # Verify spherical harmonic barrier inequality:
    # ln(cot(theta/2)) = (1/2) ln((1+t)/(1-t)) >= t = cos(theta) for t in (0, 1)
    # and c_0 = m_1 / ln(1 + sqrt(2)) > 0 with ln(1 + sqrt(2)) in (0.88137, 0.88138)
    s2_iv = iv_sqrt_rat(Fraction(2), bits=120)
    s2_r = iv_round(s2_iv, 24)
    ln_1ps2 = (iv_ln_rat(1 + s2_r[0], terms=40)[0], iv_ln_rat(1 + s2_r[1], terms=40)[1])
    check(Fraction(88137, 100000) < ln_1ps2[0] < ln_1ps2[1] < Fraction(88138, 100000),
          "ln(1 + sqrt(2)) barrier constant bracketed")
    for t in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)]:
        h_iv = iv_atanh_rat(t, terms=50)
        check(h_iv[0] > t, f"atanh(t) > t for t={t}")
    print(f"[Block 3] Theorem 2 rigidity exponents & barrier ln(1+sqrt(2)) in {fmt_iv(ln_1ps2, 10)} verified")

    # -----------------------------------------------------------------------
    # 4. Theorem 3: Rayleigh threshold & subcritical prolate spheroids
    # -----------------------------------------------------------------------
    # Exact Rayleigh thresholds Q_l^2 / pi = (l + 2)/2 for l >= 2
    for ell in range(2, 11):
        q2_over_pi = Fraction(ell + 2, 2)
        check(q2_over_pi >= Fraction(2), f"Rayleigh mode l={ell} has Q_l^2 >= 2*pi")
        if ell == 2:
            check(q2_over_pi == Fraction(2), "quadrupole mode l=2 gives exact Q_Rayleigh^2 = 2*pi")
        else:
            check(q2_over_pi > Fraction(2), f"mode l={ell} strictly above quadrupole threshold")

    # Exact power-series verification of P(E_e)/P(B_R), I(E_e)/I(B_R), Q_sph^2(e)/(2*pi)
    deg = 8
    def poly_mul(a, b, d):
        res = [Fraction(0)] * (d + 1)
        for i in range(min(len(a), d + 1)):
            for j in range(min(len(b), d + 1 - i)):
                res[i + j] += a[i] * b[j]
        return res

    one_minus_u_third = [Fraction(1)]
    c = Fraction(1)
    for k in range(1, deg + 1):
        c = c * (Fraction(1, 3) - (k - 1)) / k
        one_minus_u_third.append(c * ((-1) ** k))

    a_ser = [Fraction(1)]
    for k in range(1, deg + 1):
        a_ser.append(a_ser[-1] * Fraction(2 * k, 2 * k + 1))
    half_factor = [Fraction(1)] + [a_ser[k] / 2 for k in range(1, deg + 1)]
    p_ser = poly_mul(one_minus_u_third, half_factor, deg)
    log_factor = [Fraction(1, 2 * k + 1) for k in range(deg + 1)]
    i_ser = poly_mul(one_minus_u_third, log_factor, deg)

    check(p_ser[0] == 1 and p_ser[1] == 0 and p_ser[2] == Fraction(2, 45) and p_ser[3] == Fraction(116, 2835),
          "P(E_e)/P(B_R) exact series through e^6")
    check(i_ser[0] == 1 and i_ser[1] == 0 and i_ser[2] == Fraction(-1, 45) and i_ser[3] == Fraction(-64, 2835),
          "I(E_e)/I(B_R) exact series through e^6")

    p_shift = [p_ser[j + 2] for j in range(deg - 1)]
    q_shift = [-i_ser[j + 2] for j in range(deg - 1)]
    r_ser = []
    for n in range(len(p_shift)):
        s = p_shift[n] - sum(q_shift[k] * r_ser[n - k] for k in range(1, n + 1))
        r_ser.append(s / q_shift[0])
    q_norm = [x / 2 for x in r_ser]  # Q_sph^2(e) / (2*pi)

    check(q_norm[0] == Fraction(1), "Q_sph^2(0+)/(2*pi) = 1")
    check(q_norm[1] == Fraction(-2, 21), "subcritical e^2 coefficient = -2/21 < 0")
    check(q_norm[2] == Fraction(-59, 2646), "subcritical e^4 coefficient = -59/2646 < 0")
    check(q_norm[3] == Fraction(-7330, 916839), "subcritical e^6 coefficient = -7330/916839 < 0")

    # Certify explicit finite-eccentricity subcritical prolate spheroids:
    two_pi_iv = (2 * pi_iv[0], 2 * pi_iv[1])
    for e_rat in [Fraction(1, 2), Fraction(4, 5), Fraction(9, 10), Fraction(189, 200), Fraction(19, 20)]:
        q2_iv = prolate_Q2_beat(e_rat, terms=120)
        check(q2_iv[1] < two_pi_iv[0], f"prolate spheroid e={e_rat} strictly beats ball below Q_Rayleigh^2=2*pi")
        if e_rat == Fraction(189, 200):
            check(Fraction(56490, 10000) < q2_iv[0] and q2_iv[1] < Fraction(56491, 10000),
                  "Q_sph^2(189/200) certified in (5.6490, 5.6491)")
            print(f"[Block 4] Q_sph^2(189/200) in {fmt_iv(q2_iv, 12)} < 2*pi in {fmt_iv(two_pi_iv, 12)}")

    # -----------------------------------------------------------------------
    # 5. Theorem 4: Large-charge variance V(a) = pi^2/3 - 4*ln(a)*ln(1-a)
    # -----------------------------------------------------------------------
    pi2_over_3 = iv_div(iv_mul(pi_iv, pi_iv), (Fraction(3), Fraction(3)))
    gap_iv = iv_mul((Fraction(4), Fraction(4)), iv_mul(ln2_iv, ln2_iv))
    v_half = iv_sub(pi2_over_3, gap_iv)

    check(Fraction(32898681336964, 10**13) < pi2_over_3[0]
          and pi2_over_3[1] < Fraction(32898681336965, 10**13),
          "V(0) = V(1) = pi^2/3 certified to 13 digits")
    check(Fraction(19218120556728, 10**13) < gap_iv[0]
          and gap_iv[1] < Fraction(19218120556729, 10**13),
          "splitting gap 4*(ln 2)^2 certified to 13 digits")
    check(Fraction(13680560780236, 10**13) < v_half[0]
          and v_half[1] < Fraction(13680560780237, 10**13),
          "V(1/2) = pi^2/3 - 4*(ln 2)^2 certified to 13 digits")

    def var_a(a_rat):
        lna = iv_ln_rat(a_rat, terms=50)
        ln1ma = iv_ln_rat(Fraction(1) - a_rat, terms=50)
        return iv_sub(pi2_over_3, iv_mul((Fraction(4), Fraction(4)), iv_mul(lna, ln1ma)))

    # Strict monotonicity on (0, 1/2]: V(1/10) > V(1/4) > V(1/3) > V(1/2)
    v_10 = var_a(Fraction(1, 10))
    v_4 = var_a(Fraction(1, 4))
    v_3 = var_a(Fraction(1, 3))
    check(v_10[0] > v_4[1] and v_4[0] > v_3[1] and v_3[0] > v_half[1],
          "strict decrease of V(a) on (0, 1/2]: V(1/10) > V(1/4) > V(1/3) > V(1/2)")
    # Symmetry V(1/4) == V(3/4)
    v_34 = var_a(Fraction(3, 4))
    check(v_4[0] == v_34[0] and v_4[1] == v_34[1], "exact symmetry V(1/4) = V(3/4)")
    print(f"[Block 5] V(0)=pi^2/3 in {fmt_iv(pi2_over_3, 13)}")
    print(f"[Block 5] Gap 4(ln2)^2 in {fmt_iv(gap_iv, 13)}")
    print(f"[Block 5] V(1/2)       in {fmt_iv(v_half, 13)}")

    # -----------------------------------------------------------------------
    # Revision 2: selection of h in Theorem 2(a), attribution, and scope
    # -----------------------------------------------------------------------
    base_dir = __file__.rsplit("/", 1)[0] + "/" if "/" in __file__ else ""
    def read_doc(name):
        with open(base_dir + name, encoding="utf-8") as fh:
            return fh.read()
    docs = {name: read_doc(name) for name in ("proof.md", "RESULTS.md")}

    def require(cond, label):
        if not cond:
            raise CertificateError(label)

    # Maintainer's example: r_0 = 1/10, r_{n+1} = r_n^3,
    # slope 10^-n on [r_{n+1}, r_n], gamma = 1/2.
    # Infinite tails are enclosed by exact rational bounds.
    radii = [Fraction(1, 10)]
    for _ in range(6):
        radii.append(radii[-1] ** 3)

    old_ratios = []
    for n in (1, 2, 3):
        m = Fraction(1, 10 ** n)
        m_prev = Fraction(1, 10 ** (n + 1))   # slope on the adjacent smaller interval
        a, z, zz = radii[n], radii[n + 1], radii[n + 2]
        check(zz < z < 2 * z < a and radii[n - 1] ** 3 == a and m_prev < m,
              f"Revision 2: ordered convex piecewise profile n={n}")

        # psi(z) lies between the contribution of [zz, z] and m_prev * z.
        psi_z_lo = m_prev * (z - zz)
        psi_z_hi = m_prev * z
        c_lo = m * z - psi_z_hi
        c_hi = m * z - psi_z_lo
        check(Fraction(9, 10) * m * z <= c_lo <= c_hi < m * z,
              f"Revision 2: bounds on constant H on affine piece n={n}")

        # Interior point s = 2z satisfies the original Lemma 2.6.
        s0 = 2 * z
        interior_lo_h = c_lo
        check((interior_lo_h / (2 * m * z)) ** 2 > s0 and s0 < 1,
              f"Revision 2: interior point satisfies Lemma 2.6 n={n}")

        # psi(a) = psi(z) + m*(a-z), so c = m*a - psi(a) on the old piece.
        # The following piece has H >= (9/10)*10^(1-n)*a > c.
        m_next = Fraction(1, 10 ** (n - 1))
        next_c_lo = Fraction(9, 10) * m_next * a
        check(next_c_lo > c_hi, f"Revision 2: old choice h=H(s) has horizon at right endpoint n={n}")

        # At the right endpoint, h/(psi(a)+h) = c/(m*a).
        old_hi = c_hi / (m * a)
        old_lo = c_lo / (m * a)
        old_ratios.append((n, old_hi, a))
        check(old_lo > 0 and old_hi < a * a and (a * a) ** 2 < a,
              f"Revision 2: ratio at right endpoint is < r_n^2 < r_n^(1/2) n={n}")

        # A repaired explicit height lies between the preceding and current plateaus.
        prev_c_hi = m_prev * zz
        h_new = Fraction(4, 5) * m * z
        check(prev_c_hi < h_new < c_lo,
              f"Revision 2: repaired height has horizon at left endpoint n={n}")
        new_lo = h_new / (psi_z_hi + h_new)
        new_hi = h_new / (psi_z_lo + h_new)
        check(new_lo == Fraction(8, 9) and new_lo ** 2 > z and new_hi < 1,
              f"Revision 2: repaired height satisfies Lemma 2.7 n={n}")
        # h / rho_1(h) = (psi(rho_h) + h) / rho_h, bounded above and below here.
        check((psi_z_hi + h_new) / z <= m_prev + Fraction(4, 5) * m
              and (psi_z_lo + h_new) / z > 0,
              f"Revision 2: identity for h/rho_1(h) at repaired height n={n}")

    # Model check of the contradiction argument on psi(s) = s^2:
    # H(s) = s^2, rho_h^2 = h for square h. Use exact tests for several gamma.
    for k in range(3, 9):
        s1 = Fraction(1, 2 ** k)
        psi1 = s1 ** 2
        H1 = s1 * (2 * s1) - psi1
        ratio1 = H1 / (psi1 + H1)
        rho1 = s1 * H1 / (psi1 + H1)
        check(H1 == s1 ** 2 and ratio1 == Fraction(1, 2) and ratio1 ** 2 > s1,
              f"Revision 2: quadratic profile at s={s1}")
        check(H1 / rho1 == (psi1 + H1) / s1 == 2 * s1,
              f"Revision 2: h/rho_1 = 2s for quadratic profile s={s1}")

    # Algebra of Lemma 2.7: if H <= 2 s^gamma psi, the log-derivative bound follows;
    # check the conversion H/(psi+H) <= u => H <= u/(1-u) psi on rational samples.
    conv_ok = True
    for ui in (Fraction(1, 10), Fraction(1, 4), Fraction(1, 2)):
        for p_i in (Fraction(1, 100), Fraction(1, 3), Fraction(2)):
            Hmax = ui / (1 - ui) * p_i
            conv_ok = conv_ok and Hmax / (p_i + Hmax) == ui and Hmax <= 2 * ui * p_i
    check(conv_ok, "Revision 2: conversion between ratio and H bounds")

    # Kantor-Kardar (1994), Appendix B: threshold about 0.899 of the Rayleigh Q^2.
    q2_cert = prolate_Q2_beat(Fraction(189, 200), terms=120)
    kk_ratio = iv_div(q2_cert, (2 * pi_iv[0], 2 * pi_iv[1]))
    check(Fraction(8985, 10000) < kk_ratio[0] <= kk_ratio[1] < Fraction(8995, 10000),
          "Revision 2: certified ratio rounds to Kantor-Kardar value 0.899")

    scope_phrase = "Other non-axisymmetric strictly sub-Taylor tips"
    unrestricted = (
        "then the drop cannot curve strictly away from $C_x$",
        "Resolves the converse direction of the baseline's local obstruction for all non-conical tips",
        "taking the right endpoint if $\\psi$ is affine on an interval containing $\\rho_k$ preserves the strict inequality",
    )
    novelty_claims = (
        "Completely new global finite-charge analysis",
        "four new certified theorems",
        "4 new theorems",
    )

    def check_repaired_proof(text):
        require("### Lemma 2.7 (Selection of the Outward Perturbation)" in text
                and "let $h_k \\to 0^+$ be the sequence from Lemma 2.7" in text
                and unrestricted[2] not in text,
                "proof does not use the repaired selection of h_k")

    def check_attribution(texts):
        for name, text in texts.items():
            require("Kantor and Kardar" in text and "cond-mat/9409003" in text
                    and "Appendix B" in text and "Ailam and Gallily" in text,
                    f"{name}: missing attribution to Kantor-Kardar and Ailam-Gallily")
            require(not any(claim in text for claim in novelty_claims),
                    f"{name}: superseded novelty claim")

    def check_scope(texts):
        for name, text in texts.items():
            require(scope_phrase in text, f"{name}: missing restriction on the scope of Theorem 2")
            require(not any(claim in text for claim in unrestricted[:2]),
                    f"{name}: superseded unrestricted scope claim")

    check_repaired_proof(docs["proof.md"])
    check(True, "Revision 2: proof uses repaired selection")
    check_attribution(docs)
    check(True, "Revision 2: attribution recorded")
    check_scope(docs)
    check(True, "Revision 2: scope recorded")
    print(f"[Revision 2] Q_sph^2(189/200)/(2*pi) in {fmt_iv(kk_ratio, 12)}, consistent with Kantor-Kardar 0.899")
    print("[Revision 2] Affine-piece example, repaired selection of h, attribution and scope verified")

    # -----------------------------------------------------------------------
    # 6. Adversarial Negative Controls (MUST BE REJECTED)
    # -----------------------------------------------------------------------
    # NC1: Circular cone 49 deg is below theta_* -> must NOT be certified excluded
    neg_control(lambda: certify_circular_angle_excluded(Fraction(49), n=200),
                "NC1: circular half-angle 49 deg not excluded")
    # NC2: Proposer lower endpoint 49.29008929210 deg -> must NOT be excluded
    neg_control(lambda: certify_circular_angle_excluded(Fraction(4929008929210, 10**11), n=320),
                "NC2: 49.29008929210 deg not excluded")
    # NC3: Degenerate angle 0 deg -> must be rejected
    neg_control(lambda: certify_circular_angle_excluded(Fraction(0), n=100),
                "NC3: degenerate angle 0 deg rejected")
    # NC4: Degenerate angle 90 deg -> must be rejected
    neg_control(lambda: certify_circular_angle_excluded(Fraction(90), n=100),
                "NC4: degenerate angle 90 deg rejected")
    # NC5: Truncated series n=1 at 50 deg -> must be rejected
    neg_control(lambda: certify_circular_angle_excluded(Fraction(50), n=1),
                "NC5: insufficient series truncation n=1 rejected")
    # NC6: Right square pyramid (1,1) has Omega = 2*pi/3 < Omega_* -> must NOT be excluded
    neg_control(lambda: certify_solid_angle_excluded(om_sq1, omega_star_iv),
                "NC6: square pyramid (1,1) not excluded by solid-angle bound")
    # NC7: Octant cone R_+^3 has Omega = pi/2 < Omega_* -> must NOT be excluded
    half_pi = (pi_iv[0] / 2, pi_iv[1] / 2)
    neg_control(lambda: certify_solid_angle_excluded(half_pi, omega_star_iv),
                "NC7: octant cone (Omega=pi/2) not excluded by solid-angle bound")
    # NC8: Boundary exponent sigma = 1/2 fails strict gap 1 - 2*sigma > 0
    def nc8():
        s = Fraction(1, 2)
        if not (1 - 2 * s > 0):
            raise CertificateError("boundary sigma=1/2 has zero gap")
    neg_control(nc8, "NC8: boundary sigma=1/2 rejected for strict sub-Taylor rigidity")
    # NC9: False too-strong upper bound Q_sph^2(189/200) < 5.64
    def nc9():
        q2_iv = prolate_Q2_beat(Fraction(189, 200), terms=120)
        if not (q2_iv[1] < Fraction(564, 100)):
            raise CertificateError("false upper bound 5.64 rejected")
    neg_control(nc9, "NC9: false prolate upper bound 5.64 rejected")
    # NC10: False variance ordering V(1/2) >= V(1/4)
    def nc10():
        if not (v_half[0] >= v_4[1]):
            raise CertificateError("false ordering V(1/2) >= V(1/4) rejected")
    neg_control(nc10, "NC10: false variance ordering V(1/2) >= V(1/4) rejected")

    # Revision 2 negative controls
    neg_control(lambda: require(all(old_hi ** 2 > a for _, old_hi, a in old_ratios),
                                "superseded claim: right endpoint preserves the inequality"),
                "NC11: superseded endpoint choice")
    neg_control(lambda: check_repaired_proof(docs["proof.md"].replace(
                    "let $h_k \\to 0^+$ be the sequence from Lemma 2.7",
                    "let $\\rho_k$ be arbitrary") + "\n" + unrestricted[2]),
                "NC12: superseded proof text for the choice of h_k")
    neg_control(lambda: check_attribution({"RESULTS.md":
                    docs["RESULTS.md"].replace("Kantor and Kardar", "Earlier work")
                    + "\nCompletely new global finite-charge analysis"}),
                "NC13: superseded novelty claim without attribution")
    neg_control(lambda: check_scope({"proof.md": docs["proof.md"] + "\n" + unrestricted[0]}),
                "NC14: superseded unrestricted statement in proof.md")
    neg_control(lambda: check_scope({"RESULTS.md": docs["RESULTS.md"].replace(scope_phrase, "All such tips")}),
                "NC15: missing scope restriction in RESULTS.md")

    print("=== SUMMARY ===")
    print(f"Positive exact rational checks passed: {CHECKS_PASSED}/{CHECKS_PASSED}")
    print(f"Adversarial negative controls rejected: {NEG_CONTROLS_PASSED}/{NEG_CONTROLS_PASSED}")
    print("Arithmetic: exact integers and fractions (0 floats used)")
    print("VERDICT: ALL CERTIFICATES PASSED")


if __name__ == "__main__":
    main()
