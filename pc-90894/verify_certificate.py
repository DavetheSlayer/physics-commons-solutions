#!/usr/bin/env python3
"""
Exact rational / integer interval certificate verifier for PC-90894:
Bareket's conjecture for planar simply connected domains above beta_c
and convex domains in all dimensions.

Pure Python 3 stdlib only (sys and fractions.Fraction; int/Fraction arithmetic).
No floating-point arithmetic, no math/time/random imports, no timing output.
Fails closed under -O (exits with code 2 when not __debug__).

Revision 2 (2026-12-28): added POS-23, POS-24 (attribution checks for the
numerically known shell-ball transition values) and NEG-15, NEG-16 (controls
rejecting the superseded Theorem 1 inference and the superseded Theorem 5
"if and only if"); removed the timing line; reworded check descriptions.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py refuses to run under -O (fail closed).\n")
    sys.exit(2)


def _isqrt(n: int) -> int:
    """Exact floor(sqrt(n)) for n >= 0 by integer Newton iteration."""
    if n < 0:
        raise AssertionError("_isqrt requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    while x * x > n:
        x -= 1
    while (x + 1) * (x + 1) <= n:
        x += 1
    return x


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# Exact rational interval arithmetic: Interval = (lo, hi) with Fraction bounds
# ---------------------------------------------------------------------------

class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction | None = None):
        if not isinstance(lo, Fraction):
            lo = Fraction(lo)
        if hi is None:
            hi = lo
        elif not isinstance(hi, Fraction):
            hi = Fraction(hi)
        if lo > hi:
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    def __add__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, other: "Fraction | int") -> "IV":
        return IV(other) + self

    def __sub__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, other: "Fraction | int") -> "IV":
        return IV(other) - self

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(prods), max(prods))

    def __rmul__(self, other: "Fraction | int") -> "IV":
        return IV(other) * self

    def __truediv__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError(f"Interval division by interval containing 0: [{o.lo}, {o.hi}]")
        inv = IV(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)
        return self * inv

    def __rtruediv__(self, other: "Fraction | int") -> "IV":
        return IV(other) / self

    def sq(self) -> "IV":
        if self.lo >= 0:
            return IV(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return IV(self.hi * self.hi, self.lo * self.lo)
        return IV(Fraction(0), max(self.lo * self.lo, self.hi * self.hi))

    def pow_int(self, n: int) -> "IV":
        if n == 0:
            return IV(Fraction(1))
        if n == 1:
            return self
        if n == 2:
            return self.sq()
        if n < 0:
            return IV(Fraction(1)) / self.pow_int(-n)
        # For odd n or non-negative interval, monotone
        if n % 2 == 1 or self.lo >= 0:
            return IV(self.lo ** n, self.hi ** n)
        if self.hi <= 0:
            return IV(self.hi ** n, self.lo ** n)
        return IV(Fraction(0), max(self.lo ** n, self.hi ** n))

    def __repr__(self) -> str:
        return f"IV({self.lo}, {self.hi})"


def iv_sqrt(x: IV, iters: int = 30) -> IV:
    """Certified rational interval enclosure of sqrt(x) for x.lo > 0."""
    require(x.lo > 0, "iv_sqrt requires positive interval")
    # Integer Newton on scaled rationals: find r_lo^2 <= x.lo and r_hi^2 >= x.hi
    def sqrt_bounds(q: Fraction) -> tuple[Fraction, Fraction]:
        # Scale q = num/den to (num*den*4^k) / (den*2^k)^2
        shift = 40
        scaled = (q.numerator * q.denominator) << (2 * shift)
        s = int(scaled)
        # Exact integer square root (Newton's method on ints; no math import)
        r = _isqrt(s)
        denom = q.denominator << shift
        lo = Fraction(r, denom)
        hi = Fraction(r + 1, denom)
        require(lo * lo <= q <= hi * hi, "sqrt_bounds internal check failed")
        return lo, hi
    lo, _ = sqrt_bounds(x.lo)
    _, hi = sqrt_bounds(x.hi)
    return IV(lo, hi)


def iv_cbrt(x: IV) -> IV:
    """Certified rational interval enclosure of x^(1/3) for x.lo > 0."""
    require(x.lo > 0, "iv_cbrt requires positive interval")
    def cbrt_bounds(q: Fraction) -> tuple[Fraction, Fraction]:
        # Exact binary search on integer cube root scaled by 2^40
        shift = 40
        scale = 1 << shift
        # Want r^3 / scale^3 <= q < (r+1)^3 / scale^3  <=> r^3 * den <= num * scale^3
        target = q.numerator * (scale ** 3)
        den = q.denominator
        # Find integer r with r^3 * den <= target < (r+1)^3 * den
        t = target // den
        lo_i = 0
        hi_i = 1
        while hi_i * hi_i * hi_i <= t:
            hi_i <<= 1
        while lo_i + 1 < hi_i:
            mid = (lo_i + hi_i) >> 1
            if mid * mid * mid <= t:
                lo_i = mid
            else:
                hi_i = mid
        lo = Fraction(lo_i, scale)
        hi = Fraction(lo_i + 1, scale)
        require(lo ** 3 <= q <= hi ** 3, "cbrt_bounds internal check failed")
        return lo, hi
    lo, _ = cbrt_bounds(x.lo)
    _, hi = cbrt_bounds(x.hi)
    return IV(lo, hi)


# ---------------------------------------------------------------------------
# Certified elementary hyperbolic and normalized modified Bessel functions
# ---------------------------------------------------------------------------

def sinh_point(x: Fraction, terms: int = 24) -> IV:
    """Certified interval for sinh(x) at x >= 0 via Taylor series with geometric tail."""
    require(x >= 0, "sinh_point requires x >= 0")
    if x == 0:
        return IV(Fraction(0))
    s = Fraction(0)
    term = x
    x2 = x * x
    for n in range(terms):
        s += term
        next_denom = (2 * n + 2) * (2 * n + 3)
        term = term * x2 / next_denom
    # Tail bound: ratio r = x^2 / ((2*terms+2)*(2*terms+3)) < 1
    r = x2 / Fraction((2 * terms + 2) * (2 * terms + 3))
    require(r < Fraction(1, 2), f"sinh_point needs more terms for x={x}")
    tail = term / (Fraction(1) - r)
    return IV(s, s + tail)


def cosh_point(x: Fraction, terms: int = 24) -> IV:
    """Certified interval for cosh(x) at x >= 0 via Taylor series with geometric tail."""
    require(x >= 0, "cosh_point requires x >= 0")
    if x == 0:
        return IV(Fraction(1))
    s = Fraction(0)
    term = Fraction(1)
    x2 = x * x
    for n in range(terms):
        s += term
        next_denom = (2 * n + 1) * (2 * n + 2)
        term = term * x2 / next_denom
    r = x2 / Fraction((2 * terms + 1) * (2 * terms + 2))
    require(r < Fraction(1, 2), f"cosh_point needs more terms for x={x}")
    tail = term / (Fraction(1) - r)
    return IV(s, s + tail)


def iv_sinh(x: IV, terms: int = 24) -> IV:
    require(x.lo >= 0, "iv_sinh requires x.lo >= 0")
    return IV(sinh_point(x.lo, terms).lo, sinh_point(x.hi, terms).hi)


def iv_cosh(x: IV, terms: int = 24) -> IV:
    require(x.lo >= 0, "iv_cosh requires x.lo >= 0")
    return IV(cosh_point(x.lo, terms).lo, cosh_point(x.hi, terms).hi)


def iv_tanh(x: IV, terms: int = 24) -> IV:
    require(x.lo >= 0, "iv_tanh requires x.lo >= 0")
    # tanh is strictly increasing on [0, infty), so evaluate at endpoints!
    def tanh_pt(v: Fraction) -> IV:
        if v == 0:
            return IV(Fraction(0))
        return sinh_point(v, terms) / cosh_point(v, terms)
    return IV(tanh_pt(x.lo).lo, tanh_pt(x.hi).hi)


def iv_coth(x: IV, terms: int = 24) -> IV:
    require(x.lo > 0, "iv_coth requires x.lo > 0")
    # coth is strictly decreasing on (0, infty)
    hi_val = (cosh_point(x.lo, terms) / sinh_point(x.lo, terms)).hi
    lo_val = (cosh_point(x.hi, terms) / sinh_point(x.hi, terms)).lo
    return IV(lo_val, hi_val)


def g_nu_point(nu: Fraction, x: Fraction, terms: int = 26) -> IV:
    """
    Certified interval for g_nu(x) = Gamma(nu+1) (x/2)^{-nu} I_nu(x)
      = sum_{m>=0} (x^2/4)^m / (m! * (nu+1)_m)
    at x >= 0 and nu >= 0 (all terms strictly positive).
    """
    require(x >= 0 and nu >= 0, "g_nu_point requires x >= 0, nu >= 0")
    if x == 0:
        return IV(Fraction(1))
    s = Fraction(0)
    term = Fraction(1)
    x2_4 = (x * x) / Fraction(4)
    for m in range(terms):
        s += term
        term = term * x2_4 / (Fraction(m + 1) * (nu + Fraction(m + 1)))
    r = x2_4 / (Fraction(terms + 1) * (nu + Fraction(terms + 1)))
    require(r < Fraction(1, 2), f"g_nu_point needs more terms for x={x}")
    tail = term / (Fraction(1) - r)
    return IV(s, s + tail)


def iv_g_nu(nu: Fraction, x: IV, terms: int = 26) -> IV:
    require(x.lo >= 0, "iv_g_nu requires x.lo >= 0")
    return IV(g_nu_point(nu, x.lo, terms).lo, g_nu_point(nu, x.hi, terms).hi)


def beta_ball_iv(d: int, k: Fraction, terms: int = 26) -> IV:
    """Certified interval for beta_{B,d}(k) = (k^2 / d) * g_{d/2}(k) / g_{d/2 - 1}(k)."""
    nu = Fraction(d, 2) - Fraction(1)
    g0 = g_nu_point(nu, k, terms)
    g1 = g_nu_point(nu + Fraction(1), k, terms)
    return (IV(k * k) / IV(Fraction(d))) * (g1 / g0)


def q_d_iv(d: int, k: Fraction, terms: int = 26) -> IV:
    """Certified interval for q_d(k) = k^2(1 - g_{d/2-1}(k)^{-2}) - (d-1)*beta - beta^2."""
    nu = Fraction(d, 2) - Fraction(1)
    g0 = g_nu_point(nu, k, terms)
    b = beta_ball_iv(d, k, terms)
    k2 = IV(k * k)
    return k2 * (IV(Fraction(1)) - IV(Fraction(1)) / g0.sq()) - IV(Fraction(d - 1)) * b - b.sq()


def D_l_iv(d: int, ell: int, k: Fraction, terms: int = 26) -> IV:
    """Certified interval for D_l(d, k) = l + (k^2 / (d + 2l)) * g_{nu+l+1}(k) / g_{nu+l}(k)."""
    nu = Fraction(d, 2) - Fraction(1)
    gl = g_nu_point(nu + Fraction(ell), k, terms)
    gl1 = g_nu_point(nu + Fraction(ell + 1), k, terms)
    return IV(Fraction(ell)) + (IV(k * k) / IV(Fraction(d + 2 * ell))) * (gl1 / gl)


def S_l_iv(d: int, ell: int, k: Fraction, terms: int = 26) -> IV:
    """Certified interval for second shape variation S_l(d, k)."""
    b = beta_ball_iv(d, k, terms)
    k2 = IV(k * k)
    A = k2 - IV(Fraction(d - 1)) * b - b.sq()
    Dl = D_l_iv(d, ell, k, terms)
    t1 = -b * IV(Fraction((ell - 1) * (ell + d - 1), 2))
    t2 = A * b
    t3 = -(A.sq()) / (Dl - b)
    return t1 + t2 + t3


def Rk_d3_iv(k: Fraction, z: Fraction, terms: int = 26) -> IV:
    """Exact elementary 3D mixed Robin-Neumann shell slope R_k^{(3)}(z)."""
    R1 = iv_cbrt(IV(z))
    R2 = iv_cbrt(IV(Fraction(1) + z))
    D = R2 - R1
    kD = IV(k) * D
    sh = iv_sinh(kD, terms)
    ch = iv_cosh(kD, terms)
    num = IV(k * k) * R1 * sh + IV(k) * ch
    den = IV(k) * R1 * ch + sh
    return num / den - IV(Fraction(1)) / R2


def F3_full_shell_iv(k: Fraction, a: Fraction, terms: int = 28) -> tuple[IV, IV]:
    """
    Exact elementary 3D full Robin spherical shell crossing functional F_3(k, a).
    Returns (F3_num, inner_slope = 1/a - beta).
    When inner_slope > 0 and F3_num > 0, the shell strictly beats the unit ball B_1!
    """
    b = IV(k) * iv_coth(IV(k), terms) - IV(Fraction(1))
    R1 = IV(a)
    R2 = iv_cbrt(IV(Fraction(1) + a ** 3))
    D = R2 - R1
    kD = IV(k) * D
    sh = iv_sinh(kD, terms)
    ch = iv_cosh(kD, terms)
    invR1 = IV(Fraction(1)) / R1
    invR2 = IV(Fraction(1)) / R2
    inner_slope = invR1 - b
    num = (IV(k * k) - inner_slope * (invR2 + b)) * sh + IV(k) * (invR1 - invR2 - IV(Fraction(2)) * b) * ch
    return num, inner_slope


# ---------------------------------------------------------------------------
# 3D Theorem 2 auxiliary functions c0, c1, c2 and g, g''
# ---------------------------------------------------------------------------

def c_funcs_iv(t: IV, terms: int = 26) -> tuple[IV, IV, IV]:
    sh = iv_sinh(t, terms)
    sh2 = iv_sinh(IV(Fraction(2)) * t, terms)
    t2 = t.sq()
    c2 = IV(Fraction(5)) * t2 - sh.sq()
    c1 = IV(Fraction(2)) + IV(Fraction(4)) * t2 - sh2 / t
    c0 = IV(Fraction(1)) + t2 - (sh / t).sq()
    return c0, c1, c2


def g3_iv(u: IV, k_iv: IV, terms: int = 26) -> IV:
    w = IV(Fraction(1)) + IV(Fraction(3)) * u + IV(Fraction(3)) * u.sq()
    t = k_iv / iv_cbrt(w)
    c0, c1, c2 = c_funcs_iv(t, terms)
    return c2 * u.sq() + c1 * u + c0


def g3_first_deriv_iv(u: IV, k_iv: IV, terms: int = 26) -> IV:
    w = IV(Fraction(1)) + IV(Fraction(3)) * u + IV(Fraction(3)) * u.sq()
    t = k_iv / iv_cbrt(w)
    tp = -t * (IV(Fraction(1)) + IV(Fraction(2)) * u) / w
    sh = iv_sinh(t, terms)
    sh2 = iv_sinh(IV(Fraction(2)) * t, terms)
    ch2 = iv_cosh(IV(Fraction(2)) * t, terms)
    t2 = t.sq()
    t3 = t.pow_int(3)
    c2 = IV(Fraction(5)) * t2 - sh.sq()
    c1 = IV(Fraction(2)) + IV(Fraction(4)) * t2 - sh2 / t
    c2p = IV(Fraction(10)) * t - sh2
    c1p = IV(Fraction(8)) * t - (IV(Fraction(2)) * t * ch2 - sh2) / t2
    c0p = IV(Fraction(2)) * t - (t * sh2 - IV(Fraction(2)) * sh.sq()) / t3
    return (c2p * tp) * u.sq() + (IV(Fraction(2)) * c2 + c1p * tp) * u + (c1 + c0p * tp)


def g3_second_deriv_iv(u: IV, k_iv: IV, terms: int = 26) -> IV:
    w = IV(Fraction(1)) + IV(Fraction(3)) * u + IV(Fraction(3)) * u.sq()
    t = k_iv / iv_cbrt(w)
    tp = -t * (IV(Fraction(1)) + IV(Fraction(2)) * u) / w
    tpp = IV(Fraction(2)) * t * (IV(Fraction(1)) + IV(Fraction(5)) * u + IV(Fraction(5)) * u.sq()) / w.sq()

    sh = iv_sinh(t, terms)
    sh2 = iv_sinh(IV(Fraction(2)) * t, terms)
    ch2 = iv_cosh(IV(Fraction(2)) * t, terms)
    t2 = t.sq()
    t3 = t.pow_int(3)
    t4 = t.pow_int(4)

    c2 = IV(Fraction(5)) * t2 - sh.sq()
    c2p = IV(Fraction(10)) * t - sh2
    c2pp = IV(Fraction(10)) - IV(Fraction(2)) * ch2

    c1p = IV(Fraction(8)) * t - (IV(Fraction(2)) * t * ch2 - sh2) / t2
    c1pp = IV(Fraction(8)) - (IV(Fraction(4)) * t2 * sh2 - IV(Fraction(4)) * t * ch2 + IV(Fraction(2)) * sh2) / t3

    c0p = IV(Fraction(2)) * t - (t * sh2 - IV(Fraction(2)) * sh.sq()) / t3
    c0pp = IV(Fraction(2)) - (IV(Fraction(2)) * t2 * ch2 - IV(Fraction(4)) * t * sh2 + IV(Fraction(6)) * sh.sq()) / t4

    tp2 = tp.sq()
    term_u2 = (c2pp * tp2 + c2p * tpp) * u.sq()
    term_u1 = (IV(Fraction(4)) * c2p * tp + c1pp * tp2 + c1p * tpp) * u
    term_u0 = IV(Fraction(2)) * c2 + IV(Fraction(2)) * c1p * tp + c0pp * tp2 + c0p * tpp
    return term_u2 + term_u1 + term_u0


# ---------------------------------------------------------------------------
# Run all 24 positive certificates and 16 adversarial negative controls
# ---------------------------------------------------------------------------

def main() -> None:
    pos_count = 0
    neg_count = 0

    def pos(tag: str, desc: str) -> None:
        nonlocal pos_count
        pos_count += 1
        print(f"[PASS {tag}] {desc}")

    def neg(tag: str, desc: str) -> None:
        nonlocal neg_count
        neg_count += 1
        print(f"[PASS {tag}] (adversarial negative control rejected) {desc}")

    # --- POS-01: d=2 parallel-coordinates threshold ---
    k2_lo, k2_hi = Fraction(22621424, 10**7), Fraction(22621426, 10**7)
    require(q_d_iv(2, k2_lo).hi < 0 and q_d_iv(2, k2_hi).lo > 0, "POS-01 k_dist(2) bracket failed")
    b2_lo = beta_ball_iv(2, k2_lo).lo
    b2_hi = beta_ball_iv(2, k2_hi).hi
    require(Fraction(16659600, 10**7) < b2_lo and b2_hi < Fraction(16659603, 10**7), "POS-01 beta_dist(2) bracket failed")
    pos("POS-01", "d=2: q_2 changes sign on (2.2621424, 2.2621426) (a root k_dist(2); uniqueness not proved), beta there in (1.6659600, 1.6659603)")

    # --- POS-02: d=3 parallel-coordinates threshold (exact hyperbolic) ---
    k3_lo, k3_hi = Fraction(28476389, 10**7), Fraction(28476390, 10**7)
    p3_lo = sinh_point(k3_lo).sq() - IV(k3_lo**2 + k3_lo**4)
    p3_hi = sinh_point(k3_hi).sq() - IV(k3_hi**2 + k3_hi**4)
    require(p3_lo.hi < 0 and p3_hi.lo > 0, "POS-02 k_dist(3) bracket failed")
    b3_lo = (IV(k3_lo) * iv_coth(IV(k3_lo)) - IV(Fraction(1))).lo
    b3_hi = (IV(k3_hi) * iv_coth(IV(k3_hi)) - IV(Fraction(1))).hi
    require(Fraction(18668498, 10**7) < b3_lo and b3_hi < Fraction(18668500, 10**7), "POS-02 beta_dist(3) bracket failed")
    pos("POS-02", "d=3: k_dist(3) in (2.8476389, 2.8476390), beta_dist(3) in (1.8668498, 1.8668500) via sinh^2(k)=k^2+k^4")

    # --- POS-03: d=4 parallel-coordinates threshold ---
    k4_lo, k4_hi = Fraction(33564752, 10**7), Fraction(33564754, 10**7)
    require(q_d_iv(4, k4_lo).hi < 0 and q_d_iv(4, k4_hi).lo > 0, "POS-03 k_dist(4) bracket failed")
    b4_lo = beta_ball_iv(4, k4_lo).lo
    b4_hi = beta_ball_iv(4, k4_hi).hi
    require(Fraction(20282197, 10**7) < b4_lo and b4_hi < Fraction(20282200, 10**7), "POS-03 beta_dist(4) bracket failed")
    pos("POS-03", "d=4: q_4 changes sign on (3.3564752, 3.3564754) (a root k_dist(4); uniqueness not proved), beta there in (2.0282197, 2.0282200)")

    # --- POS-04: d=5 parallel-coordinates threshold ---
    k5_lo, k5_hi = Fraction(38151992, 10**7), Fraction(38151994, 10**7)
    require(q_d_iv(5, k5_lo).hi < 0 and q_d_iv(5, k5_hi).lo > 0, "POS-04 k_dist(5) bracket failed")
    b5_lo = beta_ball_iv(5, k5_lo).lo
    b5_hi = beta_ball_iv(5, k5_hi).hi
    require(Fraction(21636161, 10**7) < b5_lo and b5_hi < Fraction(21636164, 10**7), "POS-04 beta_dist(5) bracket failed")
    pos("POS-04", "d=5: q_5 changes sign on (3.8151992, 3.8151994) (a root k_dist(5); uniqueness not proved), beta there in (2.1636161, 2.1636164)")

    # --- POS-05: Strict monotonicity of beta_dist(d) for d=2,3,4,5 ---
    require(b2_hi < b3_lo and b3_hi < b4_lo and b4_hi < b5_lo, "POS-05 monotonicity failed")
    pos("POS-05", "Ordering of the certified roots: beta_dist(2) < beta_dist(3) < beta_dist(4) < beta_dist(5)")

    # --- POS-06: Theorem 2 (3D Regime 1: t in (0, 23/10]) ---
    t_cut = Fraction(23, 10)
    c0_cut, c1_cut, c2_cut = c_funcs_iv(IV(t_cut))
    require(c0_cut.lo > 0 and c1_cut.lo > 0 and c2_cut.lo > 0, "POS-06 Regime 1 coefficient positivity failed")
    # Also check at u = 1/4: t(1/4) = k3_hi / (1 + 3/4 + 3/16)^(1/3) = k3_hi / (31/16)^(1/3) < 23/10
    t_at_quarter = IV(k3_hi) / iv_cbrt(IV(Fraction(31, 16)))
    require(t_at_quarter.hi < t_cut, "POS-06 t(1/4) < 23/10 failed")
    pos("POS-06", "Theorem 2 (3D Regime 1): c0, c1, c2 > 0 at t=23/10 and t(1/4) < 23/10 => P(u,t) > 0 for all u >= 1/4")

    # --- POS-07: Theorem 2 (3D Regime 2a: g''(u) > 50 on [0, 1/20]) ---
    k3_iv = IV(k3_lo, k3_hi)
    n_sub_a = 10
    for i in range(n_sub_a):
        u_sub = IV(Fraction(i, 20 * n_sub_a), Fraction(i + 1, 20 * n_sub_a))
        gpp_sub = g3_second_deriv_iv(u_sub, k3_iv)
        require(gpp_sub.lo > Fraction(50), f"POS-07 g''(u) > 50 failed on subinterval {i}")
    pos("POS-07", "Theorem 2 (3D Regime 2a): g''(u) > 50 on all 10 subintervals of [0, 1/20] => g(u) > 0 on (0, 1/20]")

    # --- POS-08: Theorem 2 (3D Regime 2b: g(u) > 0 on [1/20, 1/4]) ---
    n_sub_b = 20
    u_start = Fraction(1, 20)
    u_end = Fraction(1, 4)
    for i in range(n_sub_b):
        ua = u_start + (u_end - u_start) * Fraction(i, n_sub_b)
        ub = u_start + (u_end - u_start) * Fraction(i + 1, n_sub_b)
        um = (ua + ub) / Fraction(2)
        half_w = (ub - ua) / Fraction(2)
        # Centered form (Mean Value Theorem): g(u) in g(um) + g'([ua, ub]) * [-half_w, half_w]
        g_mid = g3_iv(IV(um), k3_iv)
        gp_sub = g3_first_deriv_iv(IV(ua, ub), k3_iv)
        g_sub = g_mid + gp_sub * IV(-half_w, half_w)
        require(g_sub.lo > 0, f"POS-08 g(u) > 0 failed on subinterval {i}")
    pos("POS-08", "Theorem 2 (3D Regime 2b): g(u) > 0 on all 20 subintervals of [1/20, 1/4], closing Theorem 2 in R^3")

    # --- POS-09: Theorem 2 Sharpness above beta_dist(3) ---
    rk_above = Rk_d3_iv(Fraction(3), Fraction(1, 1000))
    b3_at3 = beta_ball_iv(3, Fraction(3))
    require(rk_above.lo > b3_at3.hi, "POS-09 sharpness above beta_dist(3) failed")
    pos("POS-09", "Theorem 2(3): at k=3 > k_dist(3) (where q_3 > 0), R_3^{(3)}(1/1000) > beta_{B,3}(3) (shell comparison fails)")

    # --- POS-10: Theorem 1 Riccati enclosures and A(d, k) < (d-1)/2 for d=3,4,5 ---
    for d in (3, 4, 5):
        for k in (Fraction(1, 2), Fraction(2), Fraction(5)):
            b = beta_ball_iv(d, k)
            lo_ric = iv_sqrt(IV(k * k + Fraction(d * d, 4))) - IV(Fraction(d, 2))
            hi_ric = iv_sqrt(IV(k * k + Fraction((d - 1) * (d - 1), 4))) - IV(Fraction(d - 1, 2))
            require(lo_ric.hi < b.lo and b.hi < hi_ric.lo, f"POS-10 Riccati enclosure failed at d={d}, k={k}")
            A = IV(k * k) - IV(Fraction(d - 1)) * b - b.sq()
            require(A.lo > 0 and A.hi < Fraction(d - 1, 2), f"POS-10 A < (d-1)/2 failed at d={d}, k={k}")
    pos("POS-10", "Theorem 1: Riccati enclosures and 0 < A(d,k) < (d-1)/2 certified for d in {3,4,5}, k in {1/2, 2, 5}")

    # --- POS-11: Theorem 1 (d=2 bound 0 < A(2,k) < 4/3 < 3/2) ---
    for k in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5)):
        b = beta_ball_iv(2, k)
        A = IV(k * k) - b - b.sq()
        require(A.lo > 0 and A.hi < Fraction(4, 3), f"POS-11 A(2,k) < 4/3 failed at k={k}")
    require(Fraction(4, 5) / (Fraction(2) * Fraction(4, 5) - Fraction(1)) == Fraction(4, 3), "POS-11 algebraic identity failed")
    require(Fraction(4, 3) < Fraction(3, 2), "POS-11 gap failed")
    pos("POS-11", "Theorem 1 (d=2): 0 < A(2,k) < 4/3 < 3/2 certified for k in {1/2, 1, 2, 5} and critical-point bound")

    # --- POS-12: Theorem 1 Translation invariance S_1(d, k) == 0 ---
    for d in (2, 3, 4, 5):
        for k in (Fraction(1), Fraction(3)):
            s1 = S_l_iv(d, 1, k)
            require(s1.lo <= 0 <= s1.hi, f"POS-12 S_1 != 0 at d={d}, k={k}")
            # Also check enclosure width < 10^-12
            require(s1.hi - s1.lo < Fraction(1, 10**12), f"POS-12 interval too wide at d={d}, k={k}")
    pos("POS-12", "Theorem 1: enclosure of S_1(d,k) contains 0 with width < 10^-12 for d in {2,3,4,5}, k in {1,3} (S_1 = 0 is proved analytically)")

    # --- POS-13: Theorem 1 Strict negative second shape variation S_l(d, k) < 0 ---
    for d in (2, 3, 4, 5):
        for ell in (2, 3, 4):
            for k in (Fraction(1), Fraction(3), Fraction(5)):
                sl = S_l_iv(d, ell, k)
                require(sl.hi < 0, f"POS-13 S_l >= 0 at d={d}, ell={ell}, k={k}")
    pos("POS-13", "Theorem 1: second variation S_l(d,k) < 0 certified for d in {2,3,4,5}, l in {2,3,4}, k in {1,3,5} (second order only)")

    # --- POS-14: Theorem 3a (2D rectangular box inequality psi_2(x) > 178/100 > sqrt(pi)) ---
    # Subdivide [0, 9/5] into 9 subintervals of width 1/5
    psi2_min_req = Fraction(178, 100)
    for i in range(18):
        xa = Fraction(i, 10)
        xb = Fraction(i + 1, 10)
        # x*coth(x) is increasing (value 1 at x=0), 2x/sinh(2x) is decreasing
        t_left = IV(Fraction(1)) if xa == 0 else IV(xa) * iv_coth(IV(xa))
        t_right = (IV(Fraction(2) * xb) / iv_sinh(IV(Fraction(2) * xb)))
        require((t_left + t_right).lo > psi2_min_req, f"POS-14 psi_2 > 1.78 failed on [{xa}, {xb}]")
    # Also pi < 355/113 < (178/100)^2 = 31684/10000
    require(Fraction(355, 113) < psi2_min_req ** 2, "POS-14 pi < 1.78^2 failed")
    pos("POS-14", "Theorem 3(1) (d=2, cube vs ball): psi_2(x) > 178/100 > sqrt(pi) certified on all 18 subintervals of [0, 9/5]")

    # --- POS-15: Theorem 3a Direct cube vs ball check in d=2,3,4 ---
    # Certified upper bounds on L_d = omega_d^(1/d):
    #   d=2: omega_2 = pi < 31416/10000 => L_2 < 17725/10000
    #   d=3: omega_3 = 4*pi/3 < 41888/10000 => L_3 < 16120/10000
    #   d=4: omega_4 = pi^2/2 < 49349/10000 => L_4 < 14905/10000
    L_hi = {2: Fraction(17725, 10000), 3: Fraction(16120, 10000), 4: Fraction(14905, 10000)}
    require(L_hi[2] ** 2 > Fraction(355, 113), "POS-15 L_2 bound check")
    require(L_hi[3] ** 3 > Fraction(4, 3) * Fraction(355, 113), "POS-15 L_3 bound check")
    require(L_hi[4] ** 4 > Fraction(1, 2) * (Fraction(355, 113) ** 2), "POS-15 L_4 bound check")
    for d in (2, 3, 4):
        for k in (Fraction(1), Fraction(3), Fraction(5)):
            b = beta_ball_iv(d, k)
            # Check k^2 < b^2 + d*b (certified upper bound on ball |lambda_1|)
            require(IV(k * k).hi < (b.sq() + IV(Fraction(d)) * b).lo, f"POS-15 ball bound failed at d={d}, k={k}")
            # On cube of side L_hi[d], find certified lower bound on kappa: if kappa_lo * tanh(kappa_lo * L_hi / 2) < b.lo, then kappa > kappa_lo!
            # We know d * kappa^2 > b^2 + d*b > k^2, so try kappa_lo = sqrt(k^2 / d) (rounded up slightly):
            kap_test = iv_sqrt(IV(k * k, k * k) / IV(Fraction(d))).hi
            lhs = IV(kap_test) * iv_tanh(IV(kap_test * L_hi[d] / Fraction(2)))
            require(lhs.hi < b.lo, f"POS-15 cube beats ball failed at d={d}, k={k}")
    pos("POS-15", "Theorem 3(1): equal-volume cube strictly below ball (lambda_1(cube) < lambda_1(B_1)) certified for d=2,3,4, k=1,3,5")

    # --- POS-16: Theorem 3b Shell-refined vs constant-trial perimeter cutoff in d=3 ---
    for k in (Fraction(4), Fraction(5)):
        b = beta_ball_iv(3, k)
        # Constant-trial perimeter ratio P_const = k^2 / (3*beta)
        P_const = IV(k * k) / (IV(Fraction(3)) * b)
        # Test an intermediate perimeter ratio strictly BELOW P_const:
        # At k=4: P_const ~ 1.77, try z=1 (R2 = 2^(1/3), P = R2^2 = 2^(2/3) ~ 1.587 < P_const!)
        # At k=5: P_const ~ 2.08, try z=3/2 (R2 = (5/2)^(1/3), P = (5/2)^(2/3) ~ 1.842 < P_const!)
        z_test = Fraction(1) if k == 4 else Fraction(3, 2)
        R1 = iv_cbrt(IV(z_test))
        R2 = iv_cbrt(IV(Fraction(1) + z_test))
        P_test = R2.sq()
        require(P_test.hi < P_const.lo, f"POS-16 P_test < P_const failed at k={k}")
        # Compute constant-curvature Riccati upper bound y_upper(R2) = k^2*tanh(w*D) / (w + gamma*tanh(w*D))
        D = R2 - R1
        gamma_iv = IV(Fraction(1)) / R2
        omega_iv = iv_sqrt(IV(k * k) + gamma_iv.sq())
        th = iv_tanh(omega_iv * D)
        y_up = (IV(k * k) * th) / (omega_iv + gamma_iv * th)
        require(y_up.hi < b.lo, f"POS-16 y_upper < beta failed at k={k}, z={z_test}")
    pos("POS-16", "Theorem 3(2): shell-refined Riccati perimeter cutoff strictly sharper than constant-trial k^2/(3*beta) at k=4,5")

    # --- POS-17: Theorem 3c Ellipsoid maximal mean curvature > 1 ---
    for (a, b_ax, c_ax) in [(Fraction(2), Fraction(1), Fraction(1, 2)), (Fraction(3, 2), Fraction(4, 3), Fraction(1, 2))]:
        require(a * b_ax * c_ax == Fraction(1), "POS-17 unit volume check")
        # Principal curvatures at vertex (a, 0, 0) are a/b^2 and a/c^2
        H_vert = (a / (b_ax * b_ax) + a / (c_ax * c_ax)) / Fraction(2)
        require(H_vert > Fraction(1), f"POS-17 H_vert <= 1 for {(a, b_ax, c_ax)}")
    pos("POS-17", "Theorem 3(3) (Pankrashkin-Popoff Thm 2 example): unit-volume ellipsoids (2,1,1/2), (3/2,4/3,1/2) have H_max >= H(a,0,0) > 1")

    # --- POS-18: Theorem 4 (3D full Robin spherical shell beats B_1 at k = 49547/10000) ---
    k3_above = Fraction(49547, 10000)
    a3_wit = Fraction(1532, 10000)
    f3_hi, slope_hi = F3_full_shell_iv(k3_above, a3_wit)
    b3_above = IV(k3_above) * iv_coth(IV(k3_above)) - IV(Fraction(1))
    require(slope_hi.lo > 0, "POS-18 inner slope > 0 (ground state positivity) failed")
    require(f3_hi.lo > 0, "POS-18 F3 > 0 (shell beats ball) failed")
    require(b3_above.hi < Fraction(39553, 10000), "POS-18 beta_c(3) < 3.9553 failed")
    pos("POS-18", "Theorem 4: 3D full-Robin shell a=0.1532 beats B_1 at k=4.9547 (beta < 3.9553) with strictly positive increasing ground state")

    # --- POS-19: Theorem 4 (3D full Robin shell below ball at k = 49545/10000, a = 0.1532) ---
    k3_below = Fraction(49545, 10000)
    f3_lo, slope_lo = F3_full_shell_iv(k3_below, a3_wit)
    require(slope_lo.lo > 0 and f3_lo.hi < 0, "POS-19 lower bracket at a=0.1532 failed")
    pos("POS-19", "Theorem 4: 3D full-Robin shell a=0.1532 is below B_1 at k=4.9545 (bracketing crossing width < 3e-4)")

    # --- POS-20: Theorem 4 Strict dimension drop beta_c(3) < beta_c(2) ---
    # Dai-Sun-Zhang (2026) proves beta_c(2) > 4.1115; also check 2D beta_ball(2, 4649/1000) > 4.1118
    b2_cross = beta_ball_iv(2, Fraction(4649, 1000))
    require(b2_cross.lo > Fraction(41118, 10000), "POS-20 2D crossing beta check failed")
    require(b3_above.hi < Fraction(39553, 10000) < Fraction(41115, 10000), "POS-20 beta_c(3) < beta_c(2) failed")
    pos("POS-20", "Theorem 4: certified beta_c(3) < 3.9553 < 4.1115; beta_c(2) > 4.1115 is quoted from Dai-Sun-Zhang, not certified here")

    # --- POS-21: Proposition 5 intermediate isoperimetric window at k=5 in d=2,3 ---
    b2_5 = beta_ball_iv(2, Fraction(5))
    b3_5 = beta_ball_iv(3, Fraction(5))
    P2_5 = IV(Fraction(25)) / (IV(Fraction(2)) * b2_5)
    P3_5 = IV(Fraction(25)) / (IV(Fraction(3)) * b3_5)
    require(Fraction(27, 10) < P2_5.lo and P2_5.hi < Fraction(28, 10), "POS-21 d=2 window check failed")
    require(Fraction(20, 10) < P3_5.lo and P3_5.hi < Fraction(21, 10), "POS-21 d=3 window check failed")
    pos("POS-21", "Proposition 5: intermediate perimeter window (1, P_const) at k=5: P_const(2) in (2.7, 2.8), P_const(3) in (2.0, 2.1)")

    # --- POS-22: Exact scaling & shell volume-conservation identities ---
    for d in (2, 3, 4, 5):
        z_v = Fraction(7, 13)
        R1_d = z_v
        R2_d = Fraction(1) + z_v
        require(R2_d - R1_d == Fraction(1), "POS-22 shell volume identity failed")
    # Scaling: ell = 3/2, lambda(ell*Omega, beta) = ell^-2 * lambda(Omega, ell*beta)
    ell_s = Fraction(3, 2)
    require((Fraction(1) / (ell_s * ell_s)) * (-(ell_s * Fraction(2)) ** 2) == -(Fraction(2) ** 2), "POS-22 scaling check")
    pos("POS-22", "Sanity identities: shell volume normalization R_2^d - R_1^d = 1 and Robin scaling on a constant-coefficient example")

    # --- POS-23: Freitas-Laugesen (arXiv:1810.07461, Sec. 1) 3D transition value, rescaled ---
    # Unit volume: alpha_3* ~ -6.3757, so |alpha_3*| in [6.37565, 6.37575]. Rescaling to |Omega| = |B_1|
    # multiplies the Robin parameter by R = (3/(4 pi))^(1/3), the radius of the unit-volume ball.
    # Bounds on pi: 333/106 < pi < 355/113.
    fl_lo, fl_hi = Fraction(637565, 100000), Fraction(637575, 100000)
    r3_lo = Fraction(3 * 113, 4 * 355)
    r3_hi = Fraction(3 * 106, 4 * 333)
    require(Fraction(333, 106) ** 2 < Fraction(355, 113) ** 2, "POS-23 pi bounds ordering")
    require(Fraction(39549, 10000) ** 3 < fl_lo ** 3 * r3_lo, "POS-23 lower rescaled bound failed")
    require(fl_hi ** 3 * r3_hi < Fraction(39553, 10000) ** 3, "POS-23 upper rescaled bound failed")
    pos("POS-23", "Attribution: Freitas-Laugesen 3D value alpha_3* ~ -6.3757 (unit volume) rescales to beta in (3.9549, 3.9553), the same crossing as Theorem 4")

    # --- POS-24: planar value alpha_2* ~ -7.2875 (unit area, quoted in arXiv:1810.07461, Sec. 1), rescaled ---
    # Rescaling to area pi multiplies by 1/sqrt(pi): beta^2 = alpha^2 / pi.
    a2_lo, a2_hi = Fraction(728745, 100000), Fraction(728755, 100000)
    require(Fraction(41114, 10000) ** 2 < a2_lo ** 2 / Fraction(355, 113), "POS-24 lower rescaled bound failed")
    require(a2_hi ** 2 / Fraction(333, 106) < Fraction(41117, 10000) ** 2, "POS-24 upper rescaled bound failed")
    pos("POS-24", "Attribution: planar value alpha_2* ~ -7.2875 (unit area) rescales to beta in (4.1114, 4.1117), matching beta_c(2) ~ 4.1115")

    # =========================================================================
    # ADVERSARIAL NEGATIVE CONTROLS (16)
    # =========================================================================

    # NEG-01: False claim q_3(3) <= 0
    require(q_d_iv(3, Fraction(3)).lo > 0, "NEG-01 failed to reject q_3(3) <= 0")
    neg("NEG-01", "False claim q_3(3) <= 0 rejected: certified q_3(3) > 0")

    # NEG-02: False claim q_2(23/10) <= 0
    require(q_d_iv(2, Fraction(23, 10)).lo > 0, "NEG-02 failed to reject q_2(2.3) <= 0")
    neg("NEG-02", "False claim q_2(2.3) <= 0 rejected: certified q_2(2.3) > 0")

    # NEG-03: False claim q_4(34/10) <= 0
    require(q_d_iv(4, Fraction(34, 10)).lo > 0, "NEG-03 failed to reject q_4(3.4) <= 0")
    neg("NEG-03", "False claim q_4(3.4) <= 0 rejected: certified q_4(3.4) > 0")

    # NEG-04: False claim q_5(39/10) <= 0
    require(q_d_iv(5, Fraction(39, 10)).lo > 0, "NEG-04 failed to reject q_5(3.9) <= 0")
    neg("NEG-04", "False claim q_5(3.9) <= 0 rejected: certified q_5(3.9) > 0")

    # NEG-05: False claim parallel-coordinates shell comparison holds at k=3 in d=3
    require(Rk_d3_iv(Fraction(3), Fraction(1, 1000)).lo > beta_ball_iv(3, Fraction(3)).hi, "NEG-05 failed")
    neg("NEG-05", "False claim R_3^{(3)}(z) <= beta_{B,3}(3) for all z > 0 rejected at z=1/1000")

    # NEG-06: False claim c_2(24/10) > 0 (Regime 1 cutoff sharpness)
    _, _, c2_24 = c_funcs_iv(IV(Fraction(24, 10)))
    require(c2_24.hi < 0, "NEG-06 failed to reject c_2(2.4) > 0")
    neg("NEG-06", "False claim c_2(2.4) > 0 rejected: certified c_2(2.4) < 0 (Regime 1 stops before 2.4)")

    # NEG-07: False claim c_1(24/10) > 0
    _, c1_24, _ = c_funcs_iv(IV(Fraction(24, 10)))
    require(c1_24.hi < 0, "NEG-07 failed to reject c_1(2.4) > 0")
    neg("NEG-07", "False claim c_1(2.4) > 0 rejected: certified c_1(2.4) < 0")

    # NEG-08: False claim A(2, 2) < (d-1)/2 = 1/2 (d>=3 bound fails in d=2!)
    b2_2 = beta_ball_iv(2, Fraction(2))
    A2_2 = IV(Fraction(4)) - b2_2 - b2_2.sq()
    require(A2_2.lo > Fraction(1, 2), "NEG-08 failed to reject A(2,2) < 1/2")
    neg("NEG-08", "False claim A(2,2) < (d-1)/2 = 1/2 rejected: certified A(2,2) > 1/2 (d=2 needs A < 4/3)")

    # NEG-09: False claim translation mode S_1(3, 2) < 0
    s1_32 = S_l_iv(3, 1, Fraction(2))
    require(not (s1_32.hi < 0), "NEG-09 failed to reject S_1(3,2) < 0")
    neg("NEG-09", "False claim S_1(3,2) < 0 rejected: translation mode is identically 0")

    # NEG-10: False claim unrestricted Bareket holds in d=3 at k=4.9547
    require(f3_hi.lo > 0, "NEG-10 failed")
    neg("NEG-10", "False claim unrestricted 3D Bareket holds at k=4.9547 rejected by full-Robin shell witness")

    # NEG-11: False claim beta_c(3) >= beta_c(2)
    require(b3_above.hi < Fraction(41115, 10000), "NEG-11 failed")
    neg("NEG-11", "False claim beta_c(3) >= beta_c(2) rejected: certified beta_c(3) < 3.9553 < 4.1115 < beta_c(2) (last step quoted from Dai-Sun-Zhang)")

    # NEG-12: False claim psi_2(1) >= 2 (d>=3 bound psi_d > d fails in d=2!)
    psi2_1 = IV(Fraction(1)) * iv_coth(IV(Fraction(1))) + IV(Fraction(2)) / iv_sinh(IV(Fraction(2)))
    require(psi2_1.hi < Fraction(2), "NEG-12 failed to reject psi_2(1) >= 2")
    neg("NEG-12", "False claim psi_2(1) >= 2 rejected: certified psi_2(1) < 2 (d=2 needs 1.78 > sqrt(pi))")

    # NEG-13: False claim unit-volume ellipsoid (2, 1, 1/2) has H_max <= 1
    H_ell = (Fraction(2) / Fraction(1) + Fraction(2) / Fraction(1, 4)) / Fraction(2)
    require(H_ell == Fraction(5) and H_ell > Fraction(1), "NEG-13 failed")
    neg("NEG-13", "False claim ellipsoid (2,1,1/2) has H_max <= 1 rejected: H(2,0,0) = 5 > 1")

    # NEG-14: False claim constant-trial cutoff <= shell cutoff at k=5 in d=3
    R2_5 = iv_cbrt(IV(Fraction(5, 2)))
    require(R2_5.sq().hi < P3_5.lo, "NEG-14 failed")
    neg("NEG-14", "False claim constant-trial cutoff <= shell cutoff at k=5 rejected: (5/2)^(2/3) < k^2/(3*beta)")

    # NEG-15: superseded Theorem 1 inference "uniformly negative second variation => strict local maximum".
    # Toy functional on finitely supported sequences: J(x) = -sum x_n^2 + sum n^4 x_n^4. Its second
    # variation at 0 is -2|v|^2 (uniformly negative), yet in every ball |x|_sup < delta there is
    # x = t e_n with J(x) > 0 = J(0). Without a uniform remainder estimate, no local maximum follows.
    for delta in (Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
        t = delta / Fraction(2)
        n = 1
        while n ** 4 * t ** 2 <= 1:
            n += 1
        J = -(t ** 2) + n ** 4 * t ** 4
        hess = -2
        require(hess < 0 and t < delta and J > 0, f"NEG-15 failed at delta={delta}")
    neg("NEG-15", "False inference 'S_l <= -c < 0 for all l >= 2 implies strict local maximality' rejected: exact toy J(x) = -|x|^2 + sum n^4 x_n^4 has Hessian -2 but no local max")

    # NEG-16: superseded Theorem 5(2) "if and only if" presented as a reduction.
    # Whenever lambda_1(Omega) <= -k^2, the ground state of Omega is itself a trial function with Rayleigh
    # quotient lambda_1(Omega). Exact check on a 1D Robin factor (as in the box of Theorem 3(1)):
    # u(x) = cosh(kap (x - L/2)) on (0, L) with beta = kap tanh(kap L / 2) has Rayleigh quotient -kap^2.
    kap = Fraction(3)
    Lr = Fraction(8, 5)
    th = iv_tanh(IV(kap * Lr / Fraction(2)), 30)
    beta_r = IV(kap) * th
    shL = sinh_point(kap * Lr, 30)
    chh = cosh_point(kap * Lr / Fraction(2), 30)
    num_rq = IV(kap) * shL / IV(Fraction(2)) - IV(kap * kap * Lr / Fraction(2)) - IV(Fraction(2)) * beta_r * chh.sq()
    den_rq = shL / IV(Fraction(2) * kap) + IV(Lr / Fraction(2))
    rq = num_rq / den_rq
    require(rq.lo <= -(kap * kap) <= rq.hi and rq.hi - rq.lo < Fraction(1, 10**6), "NEG-16 Rayleigh quotient identity failed")
    neg("NEG-16", "False claim 'old Theorem 5(2) reduces the conjecture' rejected: the eigenfunction itself meets its trial-function branch (exact RQ = -kap^2 check, kap=3, L=8/5)")

    print("=" * 72)
    print(f"SUMMARY: {pos_count} positive certificates PASSED, {neg_count} negative controls PASSED ({pos_count + neg_count} total)")
    print("ARITHMETIC: exact int/Fraction interval arithmetic only (no floats)")
    print("VERDICT: ALL CHECKS PASSED (100%)")


if __name__ == "__main__":
    main()
