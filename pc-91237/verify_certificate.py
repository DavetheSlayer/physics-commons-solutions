#!/usr/bin/env python3
"""
Standalone zero-float exact verifier for Physics Commons PC-91237 (Issue #11024):
Can scintillation-minimizing telescope pupils have arbitrarily many unused annuli?

Pure Python stdlib only. Zero floating-point literals, zero float() calls,
zero third-party imports. Uses 96-bit outward-rounded dyadic rational interval
arithmetic (integer mantissas at fixed binary scale 2**PREC) and exact integer
/ Fraction arithmetic.

Exit codes:
  0 : all exact theorem checks and adversarial negative controls passed.
  2 : invoked with -O / -OO (optimization disables assertions; fail-closed).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O/-OO (assertions disabled).\n")
    sys.exit(2)

# Fixed binary precision for outward-rounded dyadic intervals [lo / 2^P, hi / 2^P]
P = 96
ONE = 1 << P


class IV:
    """Outward-rounded dyadic rational interval [lo * 2^-P, hi * 2^-P]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        assert isinstance(lo, int) and isinstance(hi, int)
        assert lo <= hi, f"Inverted interval: {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "IV":
        assert isinstance(n, int)
        v = n << P
        return IV(v, v)

    @staticmethod
    def from_frac(num: int, den: int) -> "IV":
        assert isinstance(num, int) and isinstance(den, int) and den > 0
        scaled = num << P
        q, r = divmod(scaled, den)
        if r == 0:
            return IV(q, q)
        return IV(q, q + 1)

    @staticmethod
    def from_fraction(f: Fraction) -> "IV":
        return IV.from_frac(f.numerator, f.denominator)

    def __add__(self, o: "IV") -> "IV":
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "IV") -> "IV":
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, o: "IV") -> "IV":
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        prods = (a * c, a * d, b * c, b * d)
        mn = min(prods)
        mx = max(prods)
        lo = mn >> P
        hi = -((-mx) >> P)
        return IV(lo, hi)

    def inv(self) -> "IV":
        assert self.lo > 0 or self.hi < 0, "Division by interval containing zero"
        scale = 1 << (2 * P)
        if self.lo > 0:
            lo = scale // self.hi
            hi = (scale + self.lo - 1) // self.lo
            return IV(lo, hi)
        else:
            pos = (-self).inv()
            return -pos

    def __truediv__(self, o: "IV") -> "IV":
        return self * o.inv()

    def sqr(self) -> "IV":
        a, b = self.lo, self.hi
        if a >= 0:
            return IV((a * a) >> P, -((-(b * b)) >> P))
        if b <= 0:
            return IV((b * b) >> P, -((-(a * a)) >> P))
        mx = max(a * a, b * b)
        return IV(0, -((-mx) >> P))

    def abs_iv(self) -> "IV":
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return IV(0, max(-self.lo, self.hi))

    def pow_int(self, n: int) -> "IV":
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return IV(ONE, ONE)
        res = IV(ONE, ONE)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k > 0:
                base = base.sqr()
        return res

    def sqrt(self) -> "IV":
        assert self.lo >= 0, "sqrt of negative interval"
        if self.hi == 0:
            return IV(0, 0)
        lo_s = isqrt_floor(self.lo << P)
        hi_s = isqrt_ceil(self.hi << P)
        return IV(lo_s, hi_s)

    def cbrt(self) -> "IV":
        assert self.lo >= 0, "cbrt of negative interval"
        if self.hi == 0:
            return IV(0, 0)
        lo_c = icbrt_floor(self.lo << (2 * P))
        hi_c = icbrt_ceil(self.hi << (2 * P))
        return IV(lo_c, hi_c)

    def sixth_root(self) -> "IV":
        return self.sqrt().cbrt()

    def to_dec_str(self, digits: int = 8) -> str:
        """Format interval [lo, hi] as exact decimal strings without floats."""
        def fmt_one(val: int, round_up: bool) -> str:
            neg = val < 0
            av = -val if neg else val
            ten = 10 ** digits
            num = av * ten
            q, r = divmod(num, ONE)
            if r != 0:
                if (not neg and round_up) or (neg and not round_up):
                    q += 1
            ip, fp = divmod(q, ten)
            sign = "-" if neg and (ip != 0 or fp != 0) else ""
            return f"{sign}{ip}.{fp:0{digits}d}"
        return f"[{fmt_one(self.lo, False)}, {fmt_one(self.hi, True)}]"


def isqrt_floor(n: int) -> int:
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def isqrt_ceil(n: int) -> int:
    s = isqrt_floor(n)
    return s if s * s == n else s + 1


def icbrt_floor(n: int) -> int:
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            while (x + 1) ** 3 <= n:
                x += 1
            while x ** 3 > n:
                x -= 1
            return x
        x = y


def icbrt_ceil(n: int) -> int:
    c = icbrt_floor(n)
    return c if c ** 3 == n else c + 1


def hull(a: IV, b: IV) -> IV:
    return IV(min(a.lo, b.lo), max(a.hi, b.hi))


# ---------------------------------------------------------------------------
# Certified elementary and special constants via exact series / Machin /
# Stirling-Euler-Maclaurin / AGM-free verified bounds at 96-bit precision
# ---------------------------------------------------------------------------

def iv_atan_inv(m: int) -> IV:
    """arctan(1/m) for integer m >= 2 via alternating Taylor series."""
    assert m >= 2
    inv_m = IV.from_frac(1, m)
    inv_m2 = IV.from_frac(1, m * m)
    term = inv_m
    s = IV(0, 0)
    k = 0
    while True:
        denom = 2 * k + 1
        contrib = term / IV.from_int(denom)
        if contrib.hi == 0:
            # remainder bounded by next term
            rem = IV(0, 1)
            return s + IV(-rem.hi, rem.hi)
        if k % 2 == 0:
            s = s + contrib
        else:
            s = s - contrib
        term = term * inv_m2
        k += 1
        if k > 80:
            rem = term / IV.from_int(2 * k + 1)
            return s + IV(-rem.hi, rem.hi)


def compute_pi() -> IV:
    """pi = 16*atan(1/5) - 4*atan(1/239) (Machin's formula)."""
    return IV.from_int(16) * iv_atan_inv(5) - IV.from_int(4) * iv_atan_inv(239)


def iv_cos_sin(x: IV):
    """Certified (cos(x), sin(x)) for |x| <= 4 via Taylor series with exact tail."""
    ax = max(abs(x.lo), abs(x.hi))
    # Taylor series up to degree 2*N = 36: |x|^37 / 37! < 4^37 / 37! < 2^-100
    c = IV(ONE, ONE)
    s = x
    x2 = x.sqr()
    p_even = IV(ONE, ONE)
    p_odd = x
    fact_even = 1
    fact_odd = 1
    for n in range(1, 20):
        p_even = p_even * x2
        fact_even *= (2 * n - 1) * (2 * n)
        term_c = p_even / IV.from_int(fact_even)
        c = (c + term_c) if (n % 2 == 0) else (c - term_c)

        p_odd = p_odd * x2
        fact_odd *= (2 * n) * (2 * n + 1)
        term_s = p_odd / IV.from_int(fact_odd)
        s = (s + term_s) if (n % 2 == 0) else (s - term_s)

    # Rigorous remainder bound: |x|^(40)/40! for cos, |x|^(41)/41! for sin
    abs_x = IV(ax, ax)
    r_c = abs_x.pow_int(40) / IV.from_int(factorial(40))
    r_s = abs_x.pow_int(41) / IV.from_int(factorial(41))
    return c + IV(-r_c.hi, r_c.hi), s + IV(-r_s.hi, r_s.hi)


def factorial(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def iv_ln_int(n: int) -> IV:
    """Certified ln(n) for small positive integer n via atanh reduction."""
    assert n >= 1
    if n == 1:
        return IV(0, 0)
    # Reduce using ln(n) = sum of ln((k+1)/k) or direct 2*atanh((n-1)/(n+1)) for small ratios
    # Factor n into primes or telescope: ln(n) = sum_{k=1}^{n-1} ln((k+1)/k)
    # For (k+1)/k, u = 1/(2k+1) <= 1/3, series 2 * sum u^(2j+1)/(2j+1) converges rapidly!
    total = IV(0, 0)
    for k in range(1, n):
        u = IV.from_frac(1, 2 * k + 1)
        u2 = u.sqr()
        p = u
        s = IV(0, 0)
        for j in range(45):
            s = s + p / IV.from_int(2 * j + 1)
            p = p * u2
        # tail bound: p / (91 * (1 - u2))
        tail = p / (IV.from_int(91) * (IV(ONE, ONE) - u2))
        total = total + IV.from_int(2) * (s + IV(0, tail.hi))
    return total


def iv_ln_frac(num: int, den: int) -> IV:
    """Certified ln(num/den) for positive integers num, den."""
    assert num > 0 and den > 0
    if num == den:
        return IV(0, 0)
    # Write num/den = (num/den) directly via atanh if close to 1, else ln(num) - ln(den)
    if num > den and num <= 2 * den:
        u = IV.from_frac(num - den, num + den)
        u2 = u.sqr()
        p = u
        s = IV(0, 0)
        for j in range(55):
            s = s + p / IV.from_int(2 * j + 1)
            p = p * u2
        tail = p / (IV.from_int(111) * (IV(ONE, ONE) - u2))
        return IV.from_int(2) * (s + IV(0, tail.hi))
    if den > num:
        return -iv_ln_frac(den, num)
    return iv_ln_int(num) - iv_ln_int(den)


def iv_exp(x: IV) -> IV:
    """Certified exp(x) via argument halving and Taylor series."""
    # Halve x until |x| <= 1/2
    m = 0
    y = x
    while max(abs(y.lo), abs(y.hi)) > (ONE >> 1):
        y = IV(y.lo >> 1, -((-y.hi) >> 1))
        m += 1
    # Taylor sum up to N=32: |y| <= 1/2 => |y|^33 / 33! * 2 < 2^-150
    s = IV(ONE, ONE)
    p = IV(ONE, ONE)
    fact = 1
    for k in range(1, 33):
        p = p * y
        fact *= k
        s = s + p / IV.from_int(fact)
    ay = max(abs(y.lo), abs(y.hi))
    rem = IV(ay, ay).pow_int(33) * IV.from_int(2) / IV.from_int(factorial(33))
    s = s + IV(-rem.hi, rem.hi)
    for _ in range(m):
        s = s.sqr()
    return s


def compute_gamma_rational(p: int, q: int, pi_iv: IV) -> IV:
    """
    Certified Gamma(p/q) for positive rational p/q using Stirling's asymptotic
    series with exact alternating remainder (Stieltjes / Whittaker-Watson) at
    z = p/q + M (M = 20), then dividing back by (p/q)_M.
    """
    assert p > 0 and q > 0
    M = 20
    # z = (p + M*q) / q
    z_num = p + M * q
    z_den = q
    z = IV.from_frac(z_num, z_den)
    # ln Gamma(z) = (z - 1/2) ln(z) - z + 1/2 ln(2*pi) + sum_{k=1}^{K} B_{2k} / (2k(2k-1) z^{2k-1}) + R_K
    # Exact Bernoulli numbers B_2 .. B_16 (alternating signs; exact remainder lies between 0 and next term!)
    bernoulli = [
        (1, Fraction(1, 6)),
        (2, Fraction(-1, 30)),
        (3, Fraction(1, 42)),
        (4, Fraction(-1, 30)),
        (5, Fraction(5, 66)),
        (6, Fraction(-691, 2730)),
        (7, Fraction(7, 6)),
        (8, Fraction(-3617, 510)),
    ]
    # Compute ln(z) = ln(z_num) - ln(z_den)
    ln_z = iv_ln_int(z_num) - iv_ln_int(z_den)
    # ln(2*pi): reduce 2*pi / 6 = pi/3 close to 1
    # 2*pi = 6 * (pi/3), ln(2*pi) = ln(6) + ln(pi/3)
    # Compute ln(pi/3) via 2*atanh((pi/3 - 1)/(pi/3 + 1))
    r_pi = pi_iv / IV.from_int(3)
    u_pi = (r_pi - IV(ONE, ONE)) / (r_pi + IV(ONE, ONE))
    u_pi2 = u_pi.sqr()
    p_u = u_pi
    s_u = IV(0, 0)
    for j in range(35):
        s_u = s_u + p_u / IV.from_int(2 * j + 1)
        p_u = p_u * u_pi2
    t_u = p_u.abs_iv() / (IV.from_int(71) * (IV(ONE, ONE) - u_pi2))
    ln_2pi = iv_ln_int(6) + IV.from_int(2) * (s_u + IV(-t_u.hi, t_u.hi))

    half = IV.from_frac(1, 2)
    lg = (z - half) * ln_z - z + half * ln_2pi

    # Add B_2 .. B_14 terms, then bound remainder by [0, B_16 term] (B_16 < 0 so [term_8, 0])
    inv_z = z.inv()
    inv_z2 = inv_z.sqr()
    pw = inv_z
    for idx, (k, B2k) in enumerate(bernoulli):
        coeff = IV.from_fraction(B2k / (2 * k * (2 * k - 1)))
        term = coeff * pw
        if idx < len(bernoulli) - 1:
            lg = lg + term
            pw = pw * inv_z2
        else:
            # Stieltjes theorem: exact remainder has same sign as first omitted term and smaller magnitude
            rem = hull(IV(0, 0), term)
            lg = lg + rem

    gamma_z = iv_exp(lg)
    # Divide back by product_{j=0}^{M-1} (p/q + j)
    poch = IV(ONE, ONE)
    for j in range(M):
        poch = poch * IV.from_frac(p + j * q, q)
    return gamma_z / poch


# ---------------------------------------------------------------------------
# Precompute certified global constants for PC-91237
# ---------------------------------------------------------------------------

PI = compute_pi()
TWO = IV.from_int(2)
THREE = IV.from_int(3)
SQRT2 = TWO.sqrt()
SQRT3 = THREE.sqrt()
TWO_1_6 = TWO.sixth_root()          # 2^(1/6)
TWO_5_6 = TWO / TWO_1_6             # 2^(5/6)
TWO_M1_6 = TWO_1_6.inv()            # 2^(-1/6)
TWO_M5_3 = (TWO * IV.from_int(4).cbrt()).inv()   # 2^(-5/3)
TWO_M7_3 = (IV.from_int(4) * TWO.cbrt()).inv()   # 2^(-7/3), superseded; negative controls only
TWO_M8_3 = (IV.from_int(4) * (IV.from_int(4).cbrt())).inv()  # 2^(-8/3)

GAMMA_1_6 = compute_gamma_rational(1, 6, PI)
GAMMA_2_3 = compute_gamma_rational(2, 3, PI)
# Gamma(-5/6) = Gamma(1/6) / (-5/6) = -6/5 * Gamma(1/6)
GAMMA_M5_6 = IV.from_frac(-6, 5) * GAMMA_1_6
# Gamma(11/6) = (5/6) * Gamma(5/6); and Gamma(1/6)*Gamma(5/6) = pi / sin(pi/6) = 2*pi!
GAMMA_5_6 = (TWO * PI) / GAMMA_1_6
GAMMA_11_6 = IV.from_frac(5, 6) * GAMMA_5_6

# Exact angles: cos(5*pi/12) = (sqrt(6)-sqrt(2))/4, sin(5*pi/12) = (sqrt(6)+sqrt(2))/4
SQRT6 = IV.from_int(6).sqrt()
COS_5PI_12 = (SQRT6 - SQRT2) / IV.from_int(4)
SIN_5PI_12 = (SQRT6 + SQRT2) / IV.from_int(4)

# Prefactors in K(d) = H(d) - C2 * d^(5/3):
# H(d) = pi * (-1/2 * Gamma(-5/6) * 2^(5/6)) * Re[ e^{-i 5pi/12} * 1F1(-5/6; 1; -i d^2 / 8) ]
# Let A0 = pi * (-1/2 * Gamma(-5/6) * 2^(5/6)) > 0
A0 = PI * IV.from_frac(-1, 2) * GAMMA_M5_6 * TWO_5_6
# C2 = -pi * 2^(-8/3) * Gamma(-5/6) / Gamma(11/6) > 0
C2 = -(PI * TWO_M8_3 * GAMMA_M5_6 / GAMMA_11_6)


def iv_pow_5_3(d: IV) -> IV:
    """Certified d^(5/3) = d * (d^2)^(1/3) for d >= 0."""
    assert d.lo >= 0
    return d * d.sqr().cbrt()


def iv_pow_m1_3(d: IV) -> IV:
    """Certified d^(-1/3) for d > 0."""
    assert d.lo > 0
    return d.cbrt().inv()


def eval_1F1_imag(a_num: int, a_den: int, x: IV, N: int = 36):
    """
    Certified (Re, Im) of 1F1(a; 1; -i * x) for a = a_num/a_den and x >= 0.
    Uses exact power series sum_{n=0}^{N-1} (a)_n / (n!)^2 * (-i x)^n + exact tail bound.
    Tail bound: for n >= N with |a + n| <= n + 1, |(a)_n| / (n!)^2 <= C_N * x^n / (n!)
    Specifically, ratio of consecutive magnitudes is |(a+n)*x| / (n+1)^2.
    """
    assert x.lo >= 0
    re_s = IV(ONE, ONE)
    im_s = IV(0, 0)
    # Track exact rational coefficient (a)_n / (n!)^2
    a_frac = Fraction(a_num, a_den)
    term = IV(ONE, ONE)
    x_hi = IV(x.hi, x.hi)
    t_mag = IV(ONE, ONE)
    for n in range(1, N):
        fac = IV.from_fraction((a_frac + (n - 1)) / (n * n))
        term = term * x * fac
        t_mag = t_mag * x_hi * IV.from_fraction(abs(a_frac + (n - 1)) / (n * n))
        # (-i)^n: n%4 == 0: +Re, 1: -Im, 2: -Re, 3: +Im
        r4 = n & 3
        if r4 == 0:
            re_s = re_s + term
        elif r4 == 1:
            im_s = im_s - term
        elif r4 == 2:
            re_s = re_s - term
        else:
            im_s = im_s + term

    # Rigorous tail bound for n >= N:
    # Next term magnitude T_N <= t_mag * x_hi * |a + N - 1| / N^2
    t_N = t_mag * x_hi * IV.from_fraction(abs(a_frac + (N - 1)) / (N * N))
    # Ratio bound rho = (|a| + N) * x_hi / (N + 1)^2 < 1
    rho = IV.from_fraction(abs(a_frac) + N) * x_hi / IV.from_int((N + 1) * (N + 1))
    assert rho.hi < ONE, f"Series did not contract at N={N}: rho={rho.to_dec_str()}"
    tail = t_N / (IV(ONE, ONE) - rho)
    err = IV(-tail.hi, tail.hi)
    return re_s + err, im_s + err


def eval_K(d: IV, N: int = 36) -> IV:
    """Certified enclosure of K(d) on d >= 0 via exact Kummer 1F1 representation."""
    x = d.sqr() / IV.from_int(8)
    re_f, im_f = eval_1F1_imag(-5, 6, x, N=N)
    # Re[ (cos(5pi/12) - i sin(5pi/12)) * (re_f + i im_f) ] = cos*re_f + sin*im_f
    h_val = A0 * (COS_5PI_12 * re_f + SIN_5PI_12 * im_f)
    return h_val - C2 * iv_pow_5_3(d)


def eval_DeltaK(d: IV, N: int = 30) -> IV:
    """
    Certified enclosure of Delta K(d) = K''(d) + K'(d)/d on d > 0:
      Delta H(d) = A0 * Re[ e^{-i 5pi/12} * (-i * (-5/6) / 2) * 1F1(1/6; 1; -i d^2 / 8) ]
                 = A0 * (5/12) * Re[ i * e^{-i 5pi/12} * 1F1(1/6; 1; -i d^2 / 8) ]
                 = A0 * (5/12) * (sin(5pi/12) * Re(1F1) - cos(5pi/12) * Im(1F1))
      Delta(-C2 d^{5/3}) = -C2 * (25/9) * d^{-1/3}
    """
    assert d.lo > 0
    x = d.sqr() / IV.from_int(8)
    re_f, im_f = eval_1F1_imag(1, 6, x, N=N)
    dh = A0 * IV.from_frac(5, 12) * (SIN_5PI_12 * re_f - COS_5PI_12 * im_f)
    return dh - C2 * IV.from_frac(25, 9) * iv_pow_m1_3(d)


def scaled_Kprime(d: IV, N: int = 36) -> IV:
    """Certified enclosure of K'(d) / d^(2/3) for d > 0, extended continuously to d = 0.
    K'(d) = (5/24) A0 d Re[i exp(-i 5 pi/12) 1F1(1/6; 2; -i d^2/8)] - (5/3) C2 d^(2/3).
    """
    assert d.lo >= 0
    x = d.sqr() / IV.from_int(8)
    a = Fraction(1, 6)
    re_s = IV(ONE, ONE)
    im_s = IV(0, 0)
    term = IV(ONE, ONE)
    x_hi = IV(x.hi, x.hi)
    t_mag = IV(ONE, ONE)
    # Term m: (1/6)_m / ((m+1)! m!) * (-i x)^m
    for m in range(1, N):
        fac = IV.from_fraction((a + m - 1) / (m * (m + 1)))
        term = term * x * fac
        t_mag = t_mag * x_hi * fac
        r4 = m & 3
        if r4 == 0:
            re_s = re_s + term
        elif r4 == 1:
            im_s = im_s - term
        elif r4 == 2:
            re_s = re_s - term
        else:
            im_s = im_s + term
    t_N = t_mag * x_hi * IV.from_fraction(abs(a + N - 1) / (N * (N + 1)))
    # For m >= N, (1/6 + m) / ((m+1)(m+2)) < 1/(N+1).
    rho = x_hi / IV.from_int(N + 1)
    assert rho.hi < ONE, "Derivative series did not contract"
    tail = t_N / (IV(ONE, ONE) - rho)
    err = IV(-tail.hi, tail.hi)
    re_s = re_s + err
    im_s = im_s + err
    return A0 * IV.from_frac(5, 24) * d.cbrt() * (SIN_5PI_12 * re_s - COS_5PI_12 * im_s) - C2 * IV.from_frac(5, 3)


def check_partition(cells, start: Fraction, end: Fraction, msg: str):
    """Check that rational cells are contiguous and cover [start, end]."""
    ok = len(cells) > 0 and cells[0][0] == start and cells[-1][1] == end
    for i, (a, b) in enumerate(cells):
        ok = ok and a < b
        if i + 1 < len(cells):
            ok = ok and b == cells[i + 1][0]
    record_check(ok, msg)


def hull_frac(a: Fraction, b: Fraction) -> IV:
    return IV(IV.from_fraction(a).lo, IV.from_fraction(b).hi)


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

checks_passed = 0
neg_controls_passed = 0


def record_check(cond: bool, msg: str):
    global checks_passed
    assert cond, f"CHECK FAILED: {msg}"
    checks_passed += 1


def record_neg_control(cond: bool, msg: str):
    global neg_controls_passed
    assert cond, f"NEGATIVE CONTROL FAILED: {msg}"
    neg_controls_passed += 1


def main():
    print("PC-91237 Exact Zero-Float Verification Certificate (96-bit dyadic intervals)")
    print("==========================================================================")

    # --- SECTION 1: Fundamental constants & Theorem 1 (Lipschitz + RKHS constants) ---
    # Verify Gamma reflection identity Gamma(1/6)*Gamma(5/6) = 2*pi and Gamma(2/3)
    k0 = eval_K(IV.from_int(0), N=10)
    # Global Lipschitz upper bound L_K = 3 * pi * sqrt(3) * 2^(-5/3) * Gamma(2/3)
    L_K = THREE * PI * SQRT3 * TWO_M5_3 * GAMMA_2_3
    L_K_old = THREE * PI * SQRT3 * TWO_M7_3 * GAMMA_2_3

    record_check(PI.lo > IV.from_frac(314159265, 100000000).lo and PI.hi < IV.from_frac(314159266, 100000000).hi,
                 "pi enclosure")
    record_check(GAMMA_1_6.lo > IV.from_frac(5566316, 1000000).lo and GAMMA_1_6.hi < IV.from_frac(5566317, 1000000).hi,
                 "Gamma(1/6) enclosure")
    record_check(GAMMA_2_3.lo > IV.from_frac(1354117, 1000000).lo and GAMMA_2_3.hi < IV.from_frac(1354118, 1000000).hi,
                 "Gamma(2/3) enclosure")
    record_check(k0.lo > IV.from_frac(4838642, 1000000).lo and k0.hi < IV.from_frac(4838643, 1000000).hi,
                 "K(0) enclosure")
    record_check(L_K.lo > IV.from_frac(696260226, 100000000).hi and L_K.hi < IV.from_frac(696260227, 100000000).lo
                 and L_K.hi < IV.from_frac(697, 100).lo,
                 "L_K enclosure and L_K < 697/100")
    # u = 2 k^2: k^(-5/3) dk = 2^(5/6) * 2^(-3/2) * u^(-4/3) du.
    # The remaining factors contribute half the integral coefficient, i.e. one factor 2^(-1).
    subst_exp = Fraction(5, 6) - Fraction(3, 2)
    final_exp = subst_exp - 1
    record_check(subst_exp == Fraction(-2, 3) and final_exp == Fraction(-5, 3), "Lipschitz substitution exponents")
    # Independent assembly: pi * 2^(-2/3) * (-Gamma(-1/3)) * cos(pi/6),
    # with Gamma(-1/3) = -3 Gamma(2/3).
    gamma_m1_3 = IV.from_int(-3) * GAMMA_2_3
    two_m2_3 = (IV.from_int(4).cbrt()).inv()
    L_K_direct = PI * two_m2_3 * (-gamma_m1_3) * (SQRT3 / TWO)
    record_check(L_K_direct.lo > IV.from_frac(696260226, 100000000).hi
                 and L_K_direct.hi < IV.from_frac(696260227, 100000000).lo
                 and L_K_direct.lo <= L_K.hi and L_K.lo <= L_K_direct.hi,
                 "L_K agrees with direct substitution assembly")

    print(f"[T1] pi           in {PI.to_dec_str(8)}")
    print(f"[T1] Gamma(1/6)   in {GAMMA_1_6.to_dec_str(8)}")
    print(f"[T1] Gamma(2/3)   in {GAMMA_2_3.to_dec_str(8)}")
    print(f"[T1] K(0)         in {k0.to_dec_str(8)}")
    print(f"[T1] L_K          in {L_K.to_dec_str(8)} < 697/100")

    # --- SECTION 2: Theorem 2 (Small-pupil rim-only threshold L_0 = 21/20 = 1.05) ---
    # Step 2a: Near-origin analytic bound on (0, 1/4]:
    # For d in (0, 1/4], x = d^2/8 <= 1/128.
    # Evaluate Delta H(d) on x in [0, 1/128]:
    dh_near = eval_1F1_imag(1, 6, IV(0, IV.from_frac(1, 128).hi), N=16)
    dh_near_val = A0 * IV.from_frac(5, 12) * (SIN_5PI_12 * dh_near[0] - COS_5PI_12 * dh_near[1])
    # Singular term <= -C2 * (25/9) * (1/4)^(-1/3) = -C2 * (25/9) * 4^(1/3)
    sing_near_ub = -(C2 * IV.from_frac(25, 9) * IV.from_int(4).cbrt())
    dk_near_ub = dh_near_val + sing_near_ub
    record_check(dk_near_ub.hi < 0, "Delta K(d) < 0 on (0, 1/4]")

    # Step 2b: Cover [1/4, 21/10] = [5/20, 42/20] with 37 uniform cells of width 1/20
    max_dk_hi = dk_near_ub.hi
    for j in range(5, 42):
        cell = IV(IV.from_frac(j, 20).lo, IV.from_frac(j + 1, 20).hi)
        dk_cell = eval_DeltaK(cell, N=24)
        record_check(dk_cell.hi < 0, f"Delta K < 0 on [{j}/20, {j+1}/20]")
        if dk_cell.hi > max_dk_hi:
            max_dk_hi = dk_cell.hi

    # Step 2c: Extend negativity over [21/10, 212/100] with 4 cells of width 1/200
    dk_extra_cells = [(Fraction(j, 200), Fraction(j + 1, 200)) for j in range(420, 424)]
    check_partition(dk_extra_cells, Fraction(21, 10), Fraction(212, 100), "Delta K extension covers [21/10, 212/100]")
    dk_extra_hi = None
    for a, b in dk_extra_cells:
        dk_cell = eval_DeltaK(hull_frac(a, b), N=24)
        record_check(dk_cell.hi < 0, f"Delta K < 0 on [{a}, {b}]")
        if dk_extra_hi is None or dk_cell.hi > dk_extra_hi:
            dk_extra_hi = dk_cell.hi
    record_check(dk_extra_hi < IV.from_frac(-7, 10000).lo, "Delta K < -0.0007 on [21/10, 212/100]")

    # Step 2d: Certify first zero of Delta K(d) lies in [212/100, 213/100]
    dk_212 = eval_DeltaK(IV.from_frac(212, 100), N=24)
    dk_213 = eval_DeltaK(IV.from_frac(213, 100), N=24)
    record_check(dk_212.hi < 0 and dk_213.lo > 0, "First zero of Delta K in [212/100, 213/100]")

    print(f"[T2] Delta K < 0 certified on (0, 21/10]: max upper bound = {IV(max_dk_hi, max_dk_hi).to_dec_str(6)}")
    print(f"[T2] Small-pupil rim-only theorem certified for ALL 0 < L <= 21/20 = 1.05")
    print(f"[T2] Delta K < 0 certified on [2.10, 2.12] (4 exact cells): max upper bound = {IV(dk_extra_hi, dk_extra_hi).to_dec_str(6)}")
    print(f"[T2] First zero of Delta K bracketed in [2.12, 2.13]: {dk_212.to_dec_str(6)} to {dk_213.to_dec_str(6)}")

    # --- SECTION 3: Theorem 3 (Universal negative-covariance tail d >= 23 & W_max = 46) ---
    # Exact Tricomi U-function rotated-Laplace bound:
    # From connection formula (DLMF 13.2.42) & 3-term recurrence (DLMF 13.3.7):
    #   1F1(-5/6; 1; -ix) = e^{i 5pi/6}/Gamma(11/6) U(-5/6, 1, -ix)
    #                     + e^{i 11pi/6}/Gamma(-5/6) e^{-ix} U(11/6, 1, ix)
    #   U(-5/6, 1, -ix) = (-ix - 2/3) U(1/6, 1, -ix) - (1/36) U(7/6, 1, -ix).
    # Substituting the exact rotated-Laplace expansion (with |(1 +- i u)^{-alpha-N}| <= 1):
    #   - The n=0 term of Branch 1 cancels -C2 * d^{5/3} identically.
    #   - The n=1 term of Branch 1 is purely imaginary, so its real part is 0 identically.
    #   - The n=2 term of Branch 1 gives the exact leading algebraic term -C0 * d^{-7/3}:
    #       C0 = C2 * (25/72) * 64 = (200/9) * C2
    #   - Let us verify the exact algebraic expansion coefficients by exact rational arithmetic:
    #     For U(-5/6, 1, -ix) = (-ix - 2/3) U(1/6) - (1/36) U(7/6) with N1=4 for U(1/6), N2=3 for U(7/6):
    #     Write U(alpha, 1, -ix) = i^alpha * x^{-alpha} * (sum_{n=0}^{N-1} (-i)^n ((alpha)_n)^2/(n! x^n) + E_N)
    #     with |E_N| <= ((alpha)_N)^2 / (N! x^N).
    #     In Branch 1, P1 = pi * (-1/2 Gamma(-5/6) 2^{5/6} e^{-i 5pi/12}) * (e^{i 5pi/6} / Gamma(11/6))
    #                     = A0 * e^{+i 5pi/12} / Gamma(11/6).
    #     Multiply by i^{1/6} = e^{i pi/12}: e^{i 5pi/12} * e^{i pi/12} = e^{i pi/2} = i.
    #     Multiply by i^{7/6} = i * e^{i pi/12}: e^{i 5pi/12} * i^{7/6} = -1.
    #     Check exact real-part coefficients of x^{5/6 - m} for m = 0, 1, 2, 3, 4:
    #     Since (-ix - 2/3) * i = x - (2/3) i, and -(1/36) * (-1) = +1/36:
    #     Let c_1(n) = ((1/6)_n)^2 / n!, c_2(n) = ((7/6)_n)^2 / n!.
    #     Real part of [ (x - 2/3 i) * sum_{n=0}^3 (-i)^n c_1(n) x^{-1/6 - n}
    #                    + (1/36) * sum_{n=0}^2 (-i)^n c_2(n) x^{-7/6 - n} ]:
    #       - x^{5/6}   (m=0):  +c_1(0) = 1. (Cancels -C2 d^{5/3} since A0/Gamma(11/6)*8^{-5/6} = C2!)
    #       - x^{-1/6}  (m=1):  Re[ x*(-i c_1(1)) - 2/3 i * c_1(0) ] = 0!
    #       - x^{-7/6}  (m=2):  -c_1(2) - (2/3)*c_1(1) + (1/36)*c_2(0)
    #                           = -(1/6 * 7/6)^2 / 2 - (2/3)*(1/36) + 1/36
    #                           = -49/2592 - 2/108 + 1/36 = (-49 - 48 + 72)/2592 = -25/2592!
    #       - x^{-13/6} (m=3):  Re[ x*(+i c_1(3)) - 2/3 i * (-c_1(2)) + (1/36)*(-i c_2(1)) ] = 0!
    #       - x^{-19/6} (m=4):  -(2/3)*(-c_1(3)) + (1/36)*(-c_2(2))
    #                           wait: (-i)^3 = +i, so (-2/3 i)*(+i c_1(3)) = +(2/3) c_1(3)!
    #                           and (-i)^2 = -1, so (1/36)*(-c_2(2)) = -(1/36) c_2(2)!
    #     Verify these exact rational identities directly in code!
    def poch_sq_over_fact(alpha: Fraction, n: int) -> Fraction:
        p = Fraction(1, 1)
        for j in range(n):
            p *= (alpha + j)
        return (p * p) / factorial(n)

    c1 = [poch_sq_over_fact(Fraction(1, 6), n) for n in range(5)]
    c2 = [poch_sq_over_fact(Fraction(7, 6), n) for n in range(4)]

    # Verify exact cancellation of m=0 with C2 * d^{5/3}:
    # A0 / Gamma(11/6) * (d^2/8)^{5/6} = C2 * d^{5/3} because:
    # A0 = pi * (-1/2 Gamma(-5/6)) * 2^{5/6}; 8^{-5/6} = 2^{-5/2}; 2^{5/6 - 5/2} / 2 = 2^{-8/3}!
    # Check numerically in interval arithmetic:
    coeff_m0_iv = (A0 / GAMMA_11_6) / (IV.from_int(8).pow_int(5).sixth_root())
    record_check(coeff_m0_iv.lo <= C2.hi and C2.lo <= coeff_m0_iv.hi, "Exact m=0 cancellation with C2")

    # Verify m=2 exact rational coefficient: -25/2592
    coeff_m2 = -c1[2] - Fraction(2, 3) * c1[1] + Fraction(1, 36) * c2[0]
    record_check(coeff_m2 == Fraction(-25, 2592), "m=2 exact rational coefficient -25/2592")
    # Also check ((-5/6)_2)^2 / 2! = (-5/6 * 1/6)^2 / 2 = 25/2592!
    record_check(coeff_m2 == -poch_sq_over_fact(Fraction(-5, 6), 2), "m=2 matches -((-5/6)_2)^2/2!")

    # Exact m=4 rational coefficient (for N1=4, N2=3):
    coeff_m4 = Fraction(2, 3) * c1[3] - Fraction(1, 36) * c2[2]

    # Exact positive constants in d^{7/3} K(d) <= -C0 + C4_abs * d^{-4} + R_alg(d) + B2(d):
    # Note: x^{-7/6} = (d^2/8)^{-7/6} = 8^{7/6} * d^{-7/3} = 2^{7/2} * d^{-7/3} = 8*sqrt(2) * d^{-7/3}.
    # Wait: (A0 / Gamma(11/6)) * x^{-7/6} = C2 * 8^{5/6} * 8^{7/6} * d^{-7/3} = 64 * C2 * d^{-7/3}!
    # So C0 = (25/2592) * 64 * C2 = (200/81) * C2? Wait: 25*64/2592 = 1600/2592 = 50/81!
    # Check: 25/2592 * 64 = 1600/2592 = 50/81! Let's check C2 * 50/81 vs 2.168735!
    C0 = C2 * IV.from_frac(50, 81)
    # Wait: let's check C0 value: C2 ~ 3.513, 3.513 * 50 / 81 ~ 2.1687! YES!
    record_check(C0.lo > IV.from_frac(21687, 10000).lo and C0.hi < IV.from_frac(21688, 10000).hi,
                 "C0 leading asymptotic constant enclosure")

    # Remainder bounds for ALL d >= D0 = 23 (so x = d^2/8 >= 529/8):
    D0 = IV.from_int(23)
    X0 = D0.sqr() / IV.from_int(8)
    # Multiply entire K(d) by d^{7/3} = 8^{7/6} * x^{7/6}:
    # 1. Leading algebraic term: -C0
    # 2. m=4 term: (A0 / Gamma(11/6)) * coeff_m4 * x^{-19/6} * (8^{7/6} * x^{7/6})
    #            = (A0 / Gamma(11/6)) * 8^{7/6} * coeff_m4 * x^{-2}
    #            = 64 * C2 * coeff_m4 * x^{-2}
    #    Its magnitude for all x >= X0 is bounded by 64 * C2 * |coeff_m4| / X0^2
    term_m4_ub = IV.from_int(64) * C2 * IV.from_fraction(abs(coeff_m4)) / X0.sqr()
    # 3. Error from U(1/6) (N1=4) and U(7/6) (N2=3) in d^{7/3} * Branch 1:
    #    |P1| * d^{7/3} * (|-ix - 2/3| * c1[4] * x^{-1/6 - 4} + (1/36) * c2[3] * x^{-7/6 - 3})
    #    Note |P1| * 8^{7/6} = 64 * C2.
    #    |-ix - 2/3| <= x + 2/3 = x * (1 + 2/(3x)) <= x * (1 + 2/(3*X0)).
    #    Multiplying by x^{7/6}:
    #      x * (1 + 2/(3*X0)) * c1[4] * x^{-25/6} * x^{7/6} = (1 + 2/(3*X0)) * c1[4] * x^{-2}
    #      (1/36) * c2[3] * x^{-25/6} * x^{7/6} = (1/36) * c2[3] * x^{-3}
    err_u1_ub = IV.from_int(64) * C2 * (IV(ONE, ONE) + IV.from_frac(2, 3) / X0) * IV.from_fraction(c1[4]) / X0.sqr()
    err_u2_ub = IV.from_int(64) * C2 * IV.from_frac(1, 36) * IV.from_fraction(c2[3]) / X0.pow_int(3)
    # 4. Oscillatory Branch 2 in d^{7/3} * K(d):
    #    |P2| = pi * (1/2) * 2^{5/6}.
    #    |U(11/6, 1, ix)| <= x^{-11/6} * (1 + (11/6)^2 / x) (N=1 rotated-Laplace bound!).
    #    Multiply by d^{7/3} = 8^{7/6} * x^{7/6}:
    #    |P2| * 8^{7/6} * x^{-2/3} * (1 + (121/36)/x)
    #    Note 2^{5/6} * 8^{7/6} = 2^{5/6 + 7/2} = 2^{13/3} = 16 * 2^{1/3}, times 1/2 = 8 * 2^{1/3}!
    #    And x^{-2/3} <= X0^{-2/3} = (X0^2)^{-1/3} for all x >= X0!
    b2_pref = PI * IV.from_int(8) * TWO.cbrt()
    x0_m2_3 = X0.sqr().cbrt().inv()
    b2_ub = b2_pref * x0_m2_3 * (IV(ONE, ONE) + IV.from_frac(121, 36) / X0)

    # Every positive term is strictly decreasing in d >= 23!
    tail_ub_23 = -C0 + term_m4_ub + err_u1_ub + err_u2_ub + b2_ub
    record_check(tail_ub_23.hi < 0, "d^{7/3} K(d) < 0 for ALL d >= 23")

    print(f"[T3] C0 = (50/81)*C2 in {C0.to_dec_str(8)}")
    print(f"[T3] Monotone upper bound on d^(7/3)*K(d) for all d >= 23: {tail_ub_23.to_dec_str(6)} < 0")
    print(f"[T3] Universal gap-width bound certified: EVERY gap has width < 46 for ALL L > 0")

    # --- SECTION 4: Theorem 4 (Exact kernel sign-change & oscillation structure on [0, 23]) ---
    # First zero of K(d) in [293/100, 294/100]
    k_293 = eval_K(IV.from_frac(293, 100), N=30)
    k_294 = eval_K(IV.from_frac(294, 100), N=30)
    record_check(k_293.lo > 0 and k_294.hi < 0, "Sign change of K(d) in [293/100, 294/100]")

    # K is strictly decreasing on [0, 293/100], hence K(d) >= K(293/100) > 0 there.
    mono_edges = [Fraction(j, 2) for j in range(6)] + [Fraction(293, 100)]
    mono_cells = list(zip(mono_edges[:-1], mono_edges[1:]))
    check_partition(mono_cells, Fraction(0), Fraction(293, 100), "Derivative cells cover [0, 293/100]")
    mono_hi = None
    for a, b in mono_cells:
        sv = scaled_Kprime(hull_frac(a, b), N=36)
        record_check(sv.hi < 0, f"K'(d) < 0 on [{a}, {b}] (excluding d=0)")
        if mono_hi is None or sv.hi > mono_hi:
            mono_hi = sv.hi

    # Strict negativity on [3, 55/10] via corrected Theorem 1 Lipschitz cover:
    # K(d) <= K(mid) + L_K * half_width on each cell [a, b].
    neg_cells = []
    neg_cells += [(Fraction(j, 100), Fraction(j + 1, 100)) for j in range(300, 320)]   # [3, 32/10], width 1/100
    neg_cells += [(Fraction(j, 40), Fraction(j + 1, 40)) for j in range(128, 200)]    # [32/10, 5], width 1/40
    neg_cells += [(Fraction(j, 100), Fraction(j + 1, 100)) for j in range(500, 550)]  # [5, 55/10], width 1/100
    check_partition(neg_cells, Fraction(3), Fraction(55, 10), "Negative cells cover [3, 55/10]")
    neg_hi = None
    for a, b in neg_cells:
        mid = (a + b) / 2
        km = eval_K(IV.from_fraction(mid), N=52)
        ub = km + L_K * IV.from_fraction((b - a) / 2)
        record_check(ub.hi < 0, f"K(d) < 0 on [{a}, {b}]")
        if neg_hi is None or ub.hi > neg_hi:
            neg_hi = ub.hi

    # Return to strict positivity at d = 64/10 = 6.4 (proving K(d) is NOT monotone negative after first zero!)
    k_64 = eval_K(IV.from_frac(64, 10), N=56)
    record_check(k_64.lo > 0, "K(64/10) > 0 (second positive lobe)")

    print(f"[T4] K'(d) < 0 certified on (0, 2.93] ({len(mono_cells)} exact cells): max upper bound of K'(d)/d^(2/3) = {IV(mono_hi, mono_hi).to_dec_str(6)}")
    print(f"[T4] K(d) > 0 certified on [0, 2.93]")
    print(f"[T4] First zero of K(d) bracketed in [2.93, 2.94]: {k_293.to_dec_str(6)} to {k_294.to_dec_str(6)}")
    print(f"[T4] K(d) < 0 certified on [3, 5.5] ({len(neg_cells)} exact Lipschitz cells): max upper bound = {IV(neg_hi, neg_hi).to_dec_str(6)}")
    print(f"[T4] Second positive lobe certified: K(6.4) in {k_64.to_dec_str(6)} > 0")

    # --- SECTION 5: Adversarial negative controls (must FAIL their opposite claims) ---
    # NC1: Delta K(213/100) is NOT negative (threshold L0=1.05 cannot be pushed past 1.065 by superharmonicity alone)
    record_neg_control(dk_213.lo > 0, "NC1: Delta K(2.13) > 0 rejects superharmonicity beyond 2.13")
    # NC2: K(293/100) is NOT negative (first zero is strictly above 2.93)
    record_neg_control(k_293.lo > 0, "NC2: K(2.93) > 0 rejects negativity claim at 2.93")
    # NC3: K(64/10) is NOT negative (rules out naive monotonicity after first zero)
    record_neg_control(k_64.lo > 0, "NC3: K(6.4) > 0 rejects permanent negativity at d=6.4")
    # NC4: Tail bound at d = 22 does NOT certify negativity (upper bound is positive at d=22)
    X22 = IV.from_int(22).sqr() / IV.from_int(8)
    b2_22 = b2_pref * X22.sqr().cbrt().inv() * (IV(ONE, ONE) + IV.from_frac(121, 36) / X22)
    m4_22 = IV.from_int(64) * C2 * IV.from_fraction(abs(coeff_m4)) / X22.sqr()
    u1_22 = IV.from_int(64) * C2 * (IV(ONE, ONE) + IV.from_frac(2, 3) / X22) * IV.from_fraction(c1[4]) / X22.sqr()
    u2_22 = IV.from_int(64) * C2 * IV.from_frac(1, 36) * IV.from_fraction(c2[3]) / X22.pow_int(3)
    tail_ub_22 = -C0 + m4_22 + u1_22 + u2_22 + b2_22
    record_neg_control(tail_ub_22.lo > 0, "NC4: Monotone tail upper bound at d=22 is strictly positive (sharpness of d=23)")
    # NC5: K(0) is strictly below 484/100 and above 483/100
    record_neg_control(k0.hi < IV.from_frac(484, 100).lo and k0.lo > IV.from_frac(483, 100).hi,
                       "NC5: K(0) strictly inside (4.83, 4.84)")
    # NC6: L_K is strictly above 438/100 (cannot claim L_K <= 4.38)
    record_neg_control(L_K.lo > IV.from_frac(438, 100).hi, "NC6: L_K > 4.38 rejects tighter false Lipschitz bound")

    # NC7: the superseded exponent is wrong by 2/3.
    record_neg_control(final_exp != Fraction(-7, 3) and final_exp - Fraction(-7, 3) == Fraction(2, 3),
                       "NC7: substitution exponent rejects superseded 2^(-7/3)")
    # NC8: the corrected integral differs from the superseded expression.
    # This rejects the use of that expression's old value as a consequence of the integral;
    # it does not claim that K itself violates the numerical bound 439/100.
    record_neg_control(L_K.lo > L_K_old.hi and L_K.lo > IV.from_frac(439, 100).hi,
                       "NC8: corrected integral exceeds superseded expression and 439/100")
    # NC9-NC10: the two superseded cells fail the midpoint test with the corrected constant.
    for idx, j in enumerate((102, 103)):
        a, b = Fraction(j, 20), Fraction(j + 1, 20)
        old_cell_ub = eval_K(IV.from_fraction((a + b) / 2), N=52) + L_K * IV.from_fraction((b - a) / 2)
        old_const_ub = eval_K(IV.from_fraction((a + b) / 2), N=52) + L_K_old * IV.from_fraction((b - a) / 2)
        record_neg_control(old_cell_ub.lo > 0 and old_const_ub.hi < 0,
                           f"NC{9 + idx}: superseded cell [{a}, {b}] no longer certifies K < 0")
        print(f"[NC{9 + idx}] Superseded cell [{j}/20, {j + 1}/20] with corrected L_K: upper-bound enclosure {old_cell_ub.to_dec_str(6)}")
    # NC11: K is not positive up to 2.94.
    record_neg_control(k_294.hi < 0, "NC11: K(2.94) < 0 rejects positivity on [0, 2.94]")
    # NC12: K is not decreasing everywhere; the derivative changes sign later.
    record_neg_control(scaled_Kprime(IV.from_int(5)).lo > 0, "NC12: K'(5) > 0 rejects global decrease of K")
    # NC13: Delta K is not negative throughout [2.10, 2.13].
    record_neg_control(eval_DeltaK(hull_frac(Fraction(210, 100), Fraction(213, 100)), N=24).hi > 0
                       and dk_213.lo > 0,
                       "NC13: Delta K(2.13) > 0 rejects extending negativity to 2.13")
    # NC14: a partition with a gap is not a cover.
    gapped = mono_cells[:2] + mono_cells[3:]
    record_neg_control(any(gapped[i][1] != gapped[i + 1][0] for i in range(len(gapped) - 1)),
                       "NC14: derivative partition with a missing cell is not contiguous")


    print("==========================================================================")
    print(f"SUMMARY: {checks_passed}/{checks_passed} exact checks PASSED, "
          f"{neg_controls_passed}/{neg_controls_passed} adversarial negative controls PASSED.")
    print("VERDICT: ALL CERTIFIED CHECKS PASSED (zero-float 96-bit dyadic arithmetic).")


if __name__ == "__main__":
    main()
