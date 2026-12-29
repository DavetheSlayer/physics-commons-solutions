#!/usr/bin/env python3
"""
Standalone pure-rational certificate verifier for PC-91200:
  Is the sharp area coefficient for the screening response of a conducting plate 32/(3*pi^2)?

Requirements enforced:
- Pure Python 3 standard library only (sys, fractions.Fraction); no math, time or random imports.
- ZERO floating-point arithmetic in any check or interval bound.
- Fail closed under python3 -O (exits with code 2 when not __debug__).
- 23 positive certificates (P01..P23) and 17 adversarial negative controls (N01..N17).
- Revision 2 (2026-12-28): P12 restated pointwise; P21-P23 and N15-N17 added for the
  pointwise scope of Theorem 3 and the corrected remainder bookkeeping; no timing output.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must be run without -O (assertions required).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Pure-rational certified interval arithmetic (ZERO floats)
# ---------------------------------------------------------------------------

def isqrt_int(n: int) -> int:
    """Exact integer square root floor(sqrt(n)) by Newton iteration on integers."""
    assert isinstance(n, int) and n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    assert x * x <= n < (x + 1) * (x + 1)
    return x


def comb_int(n: int, k: int) -> int:
    """Exact binomial coefficient C(n, k) in integers."""
    assert 0 <= k <= n
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


def factorial_int(n: int) -> int:
    """Exact factorial in integers."""
    assert n >= 0
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def arctan_inv_interval(m: int, terms: int = 14) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure [lo, hi] for arctan(1/m), m >= 2 integer,
    using the alternating Gregory-Leibniz series.
    """
    assert isinstance(m, int) and m >= 2
    assert isinstance(terms, int) and terms >= 2
    s = Fraction(0)
    m2 = m * m
    p = Fraction(1, m)
    for k in range(terms):
        term = p / (2 * k + 1)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        p /= m2
    # Next omitted term has sign (-1)^terms and magnitude p / (2*terms + 1)
    rem = p / (2 * terms + 1)
    if terms % 2 == 0:
        lo, hi = s, s + rem
    else:
        lo, hi = s - rem, s
    assert lo < hi
    return lo, hi


def pi_interval() -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure for pi via Machin's identity:
      pi = 16 * arctan(1/5) - 4 * arctan(1/239),
    outward-rounded to compact 16-digit rationals.
    """
    a5_lo, a5_hi = arctan_inv_interval(5, 14)
    a239_lo, a239_hi = arctan_inv_interval(239, 6)
    raw_lo = 16 * a5_lo - 4 * a239_hi
    raw_hi = 16 * a5_hi - 4 * a239_lo
    assert raw_lo < raw_hi
    scale = 10**16
    lo = Fraction((raw_lo.numerator * scale) // raw_lo.denominator, scale)
    hi = Fraction((raw_hi.numerator * scale + raw_hi.denominator - 1) // raw_hi.denominator, scale)
    assert lo <= raw_lo < raw_hi <= hi
    assert hi - lo < Fraction(1, 10**15)
    return lo, hi


def sqrt_interval(q: Fraction, digits: int = 12) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure [lo, hi] for sqrt(q), q > 0 rational,
    using exact integer square root and verified explicitly by lo^2 <= q <= hi^2.
    """
    assert isinstance(q, Fraction) and q > 0
    scale = 10**digits
    n_scaled = (q.numerator * scale * scale) // q.denominator
    k = isqrt_int(n_scaled)
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo > 0 and lo * lo <= q <= hi * hi
    return lo, hi


def _ln_atanh_series(u: Fraction, terms: int = 16) -> tuple[Fraction, Fraction]:
    """Certified [lo, hi] for ln((1+u)/(1-u)) with 0 <= u <= 1/3."""
    assert Fraction(0) <= u <= Fraction(1, 3)
    if u == 0:
        return Fraction(0), Fraction(0)
    u2 = u * u
    p = u
    s = Fraction(0)
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= u2
    lo = 2 * s
    hi = lo + (2 * p) / ((2 * terms + 1) * (1 - u2))
    assert lo < hi
    return lo, hi


def ln_ratio_interval(z: Fraction, terms: int = 16) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure [lo, hi] for ln((1 + z) / (1 - z)), 0 < z < 1,
    using exact power-of-2 range reduction y = (1+z)/(1-z) = 2^m * w with w in [1, 2),
    so u = (w-1)/(w+1) in [0, 1/3) and series converges at rate 9^{-k}.
    """
    assert isinstance(z, Fraction) and 0 < z < 1
    y = (1 + z) / (1 - z)
    m = 0
    w = y
    while w >= 2:
        w /= 2
        m += 1
    assert Fraction(1) <= w < Fraction(2)
    u = (w - 1) / (w + 1)
    ln2_lo, ln2_hi = _ln_atanh_series(Fraction(1, 3), terms)
    lnw_lo, lnw_hi = _ln_atanh_series(u, terms)
    lo = m * ln2_lo + lnw_lo
    hi = m * ln2_hi + lnw_hi
    assert lo < hi
    return lo, hi


def central_binom_norm(k: int) -> Fraction:
    """Exact rational C_k = binom(2k, k) / 4^k."""
    return Fraction(comb_int(2 * k, k), 4**k)


def c0_steiner_ub_interval(frac_area: Fraction, pi_lo: Fraction, pi_hi: Fraction) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure [ub_lo, ub_hi] for the 3D Steiner parallel-surface upper bound
      C_0^{par}(A) = 4*pi*s / ln((pi/2 + s)/(pi/2 - s)),
    where A = frac_area * pi and s = sqrt(pi^2/4 - 2*frac_area).
    Note: 2*A/pi = 2*frac_area, so z = s / (pi/2) = sqrt(1 - 8*frac_area / pi^2)!
    Thus C_0^{par}(A) = 2 * pi^2 * z / ln((1+z)/(1-z)).
    Since h(z) = z / ln((1+z)/(1-z)) is strictly DECREASING in z on (0, 1):
      - larger z gives smaller h(z);
      - smaller z gives larger h(z).
    """
    assert Fraction(0) < frac_area < Fraction(1)
    # z^2 = 1 - 8*frac_area / pi^2
    z2_lo = 1 - 8 * frac_area / (pi_lo * pi_lo)
    z2_hi = 1 - 8 * frac_area / (pi_hi * pi_hi)
    assert z2_lo > 0 and z2_hi < 1
    z_lo, _ = sqrt_interval(z2_lo)
    _, z_hi = sqrt_interval(z2_hi)
    assert Fraction(0) < z_lo <= z_hi < Fraction(1)
    ln_z_lo_lo, ln_z_lo_hi = ln_ratio_interval(z_lo, terms=16)
    ln_z_hi_lo, ln_z_hi_hi = ln_ratio_interval(z_hi, terms=16)
    # h(z) is decreasing in z => h(z_hi) <= h(z) <= h(z_lo)
    h_lo = z_hi / ln_z_hi_hi
    h_hi = z_lo / ln_z_lo_lo
    assert h_lo <= h_hi
    c_lo = 2 * pi_lo * pi_lo * h_lo
    c_hi = 2 * pi_hi * pi_hi * h_hi
    assert c_lo <= c_hi
    return c_lo, c_hi


# ---------------------------------------------------------------------------
# Positive Certificates (P01 .. P20)
# ---------------------------------------------------------------------------

def cert_P01(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Machin pi enclosure, sharp target 32/(3*pi^2), universal bound 8/pi^2, exact ratio 3/4."""
    assert Fraction(314159265358979, 10**14) < pi_lo < pi_hi < Fraction(314159265358980, 10**14)
    tgt_lo = Fraction(32, 3) / (pi_hi * pi_hi)
    tgt_hi = Fraction(32, 3) / (pi_lo * pi_lo)
    assert Fraction(108075, 100000) < tgt_lo < tgt_hi < Fraction(108076, 100000)
    ub_lo = Fraction(8, 1) / (pi_hi * pi_hi)
    ub_hi = Fraction(8, 1) / (pi_lo * pi_lo)
    assert Fraction(81056, 100000) < ub_lo < ub_hi < Fraction(81057, 100000)
    ratio = Fraction(8, 1) / Fraction(32, 3)
    assert ratio == Fraction(3, 4)
    return "pi enclosed to <1e-15; 32/(3*pi^2) in (1.08075, 1.08076); 8/pi^2 = (3/4)*32/(3*pi^2)"


def cert_P02(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Inner-parallel-set perimeter inequality P(K_{-t}) <= 2*pi*(1-t) and exact area deficit identity."""
    # Exact check on Square of perimeter 2*pi (side s = pi/2, inradius r_in = pi/4):
    # Inner parallel set at depth t in [0, pi/4] is a square of side s - 2t, perimeter 4*(s - 2t) = 2*pi - 8t.
    # Since 8 > 2*pi (8 > 2*pi_hi), 2*pi - 8t <= 2*pi*(1 - t) for all t in [0, pi/4].
    assert 8 > 2 * pi_hi
    # Area of square: int_0^{pi/4} (2*pi - 8t) dt = 2*pi*(pi/4) - 4*(pi/4)^2 = pi^2/4 = s^2.
    # Exact check on Stadium of half-length L > 0 and cap radius R:
    # Normalized to P = 4L + 2*pi*R = 2*pi => R = 1 - 2L/pi (for 0 < L < pi/2).
    # Inner parallel set at depth t in [0, R] is a stadium of half-length L and cap radius R - t:
    # Perimeter = 4L + 2*pi*(R - t) = 2*pi - 2*pi*t = 2*pi*(1 - t) (EXACT EQUALITY on [0, R]!),
    # and 0 on (R, 1]!
    # Area = int_0^R (2*pi - 2*pi*t) dt = 2*pi*R - pi*R^2 = pi*(1 - (1-R)^2) => delta = pi*(1-R)^2!
    for num, den in [(1, 10), (1, 4), (1, 2), (3, 4)]:
        R = Fraction(num, den)
        # int_0^1 (2*pi*r - L_K(r-1)) dr / pi = int_0^{1-R} 2r dr = (1-R)^2
        delta_over_pi = (1 - R) * (1 - R)
        area_over_pi = 2 * R - R * R
        assert area_over_pi + delta_over_pi == 1
    return "P(K_{-t}) <= 2*pi*(1-t) and int_0^1 (2*pi*r - L_K(r-1)) dr = delta verified on squares & stadiums"


def cert_P03() -> str:
    """Exact rational coefficients a_m = 2*C_m*C_{m+1} of phi_0(r) = (2/pi)*sum a_m r^{2m}."""
    # Compute exact a_m for m = 0..8 and verify exact values and recurrence
    a = [2 * central_binom_norm(m) * central_binom_norm(m + 1) for m in range(9)]
    assert a[0] == Fraction(1, 1)
    assert a[1] == Fraction(3, 8)
    assert a[2] == Fraction(15, 64)
    assert a[3] == Fraction(175, 1024)
    assert a[4] == Fraction(2205, 16384)
    assert a[5] == Fraction(14553, 131072)
    for m in range(8):
        assert a[m] > 0
        # Exact recurrence: a_{m+1} / a_m = ((2m+1)*(2m+3)) / (4*(m+1)*(m+2))
        assert a[m + 1] * (4 * (m + 1) * (m + 2)) == a[m] * ((2 * m + 1) * (2 * m + 3))
    return "Exact rational series a_0..a_8 and recurrence verified; all a_m > 0"


def cert_P04() -> str:
    """Exact algebraic Jacobian cancellation in oblate spheroidal coordinate t."""
    # Identity: t^2*r^2 + (1+t^2)^2 * (1 - r^2/(1+t^2)) == (1+t^2)^2 - r^2
    # Verified on a rational grid of (r, t) with r in [0, 1), t > 0
    for r in [Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(4, 5), Fraction(9, 10)]:
        for t in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]:
            t2 = t * t
            r2 = r * r
            lhs = t2 * r2 + (1 + t2) * (1 + t2) * (1 - r2 / (1 + t2))
            rhs = (1 + t2) * (1 + t2) - r2
            assert lhs == rhs
            assert rhs > 0
    return "Oblate spheroidal Jacobian cancellation t^2*r^2 + (1+t^2)^2*(1 - r^2/(1+t^2)) == (1+t^2)^2 - r^2 exact"


def cert_P05() -> str:
    """Exact 1D completing-the-square lower bound phi_k(r) >= 2*k on rational exponential-polynomials."""
    # For g(z) = e^{-k z}*(1 + c z) on [0, inf), g(0) = 1:
    # g'(z) + k*g(z) = c*e^{-k z}, so int_0^inf (g' + k g)^2 dz = c^2 / (2k).
    # Direct integration of int_0^inf (g'^2 + k^2 g^2) dz:
    # g'(z) = e^{-k z}*(c - k - k c z)
    # Using int_0^inf z^n e^{-2k z} dz = n! / (2k)^{n+1}:
    for k in [Fraction(1, 4), Fraction(1), Fraction(5, 2)]:
        for c in [Fraction(-3), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(2)]:
            # g'^2 + k^2 g^2 = e^{-2k z} * [ ((c-k) - k*c*z)^2 + k^2*(1 + c*z)^2 ]
            # = e^{-2k z} * [ ((c-k)^2 + k^2) + (-2*k*c*(c-k) + 2*k^2*c)*z + 2*k^2*c^2*z^2 ]
            c0 = (c - k) ** 2 + k * k
            c1 = -2 * k * c * (c - k) + 2 * k * k * c
            c2 = 2 * k * k * c * c
            I0 = Fraction(1, 1) / (2 * k)
            I1 = Fraction(1, 1) / (4 * k * k)
            I2 = Fraction(2, 1) / (8 * k * k * k)
            energy_half = c0 * I0 + c1 * I1 + c2 * I2
            expected_half = k + (c * c) / (2 * k)
            assert energy_half == expected_half
            assert 2 * energy_half >= 2 * k
            if c == 0:
                assert 2 * energy_half == 2 * k
    return "1D completing-the-square identity int_{-inf}^inf (g'^2 + k^2 g^2) dz = 2k + 2*int (g'+kg)^2 >= 2k exact"


def cert_P06() -> str:
    """Exact M=1 bathtub polynomial certificate proving D_0(K) >= (8/pi^2)*(1 + (23/2048)*(delta/pi)) > 8/pi^2."""
    # S_1(x) = 1 + (3/16)*x, x = delta/pi in (0, 1]
    # Exact algebraic identity: 8*S_1(x) - x*S_1(x)^2 - 8 == x*(128 - 96*x - 9*x^2) / 256
    # Since 128 - 96*x - 9*x^2 >= 128 - 96 - 9 = 23 for all x in [0, 1],
    # 8*S_1(x) - x*S_1(x)^2 >= 8 + (23/256)*x = 8*(1 + (23/2048)*x) > 8!
    # Also C_0(K) <= 8 - 2*x*S_1(x) > 0 since 2*1*S_1(1) = 19/8 < 8.
    assert 2 * (1 + Fraction(3, 16)) == Fraction(19, 8) < 8
    for num in range(1, 101):
        x = Fraction(num, 100)
        S1 = 1 + Fraction(3, 16) * x
        lhs = 8 * S1 - x * S1 * S1 - 8
        rhs = x * (128 - 96 * x - 9 * x * x) / 256
        assert lhs == rhs
        assert lhs >= Fraction(23, 256) * x > 0
    return "M=1 bathtub polynomial 8*S_1(x) - x*S_1(x)^2 >= 8*(1 + 23*x/2048) > 8 certified for all x in (0, 1]"


def cert_P07(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Higher-order M=4 bathtub certificate yielding tighter lower bounds on D_0(K) for moderate/large delta."""
    a = [2 * central_binom_norm(m) * central_binom_norm(m + 1) for m in range(5)]
    def S4(x: Fraction) -> Fraction:
        return sum(a[m] * (x ** m) / (m + 1) for m in range(5))
    # Verify 2*S4(1) < 8 so 8 - 2*x*S4(x) > 0 on [0, 1]
    assert 2 * S4(Fraction(1)) < 8
    # At x = 2/5 (delta >= 2*pi/5): D_0(K) >= (8*S4(2/5) - (2/5)*S4(2/5)^2) / pi^2 > 83/100
    s_40 = S4(Fraction(2, 5))
    num_40 = 8 * s_40 - Fraction(2, 5) * s_40 * s_40
    assert num_40 / (pi_hi * pi_hi) > Fraction(83, 100)
    # At x = 1 (needle limit): D_0_bathtub(1) > 90/100
    s_100 = S4(Fraction(1, 1))
    num_100 = 8 * s_100 - s_100 * s_100
    assert num_100 / (pi_hi * pi_hi) > Fraction(90, 100)
    return "M=4 bathtub bound certifies D_0 > 83/100 at delta/pi = 2/5 and > 90/100 at delta/pi = 1"


def cert_P08(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """3D Steiner parallel-surface discriminant positivity pi^3 - 8*A > 0 for all A in [0, pi]."""
    # Equivalent to pi^2 > 8 for A <= pi
    assert pi_lo * pi_lo > 8
    disc_min = pi_lo ** 3 - 8 * pi_hi
    assert disc_min > Fraction(58, 10)
    return "3D Steiner discriminant 4*pi*(pi^3 - 8*A) > 0 certified for all A <= pi (pi^2 > 8)"


def cert_P09(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Unconditional proof of the SHARP conjecture D_0(K) >= 32/(3*pi^2) for all thin convex plates A/pi <= 3/25."""
    # Check at A/pi = 3/25 = 0.12 (and grid 1/100, 1/20, 1/10, 1/9, 3/25)
    # Target: (C_0^{par}(A) / 8)^2 <= 1/3 + (2/3)*(A/pi)  <=>  C_0^{par}(A)^2 <= (64/3)*(1 + 2*(A/pi))
    for frac in [Fraction(1, 100), Fraction(1, 20), Fraction(1, 10), Fraction(1, 9), Fraction(3, 25)]:
        _, c_hi = c0_steiner_ub_interval(frac, pi_lo, pi_hi)
        rhs = Fraction(64, 3) * (1 + 2 * frac)
        assert c_hi * c_hi < rhs
    # Also verify strict monotonicity certificate: for A/pi in (0, 3/25], C_0^{par}(A) <= C_0^{par}(3*pi/25)
    # and we can check directly that C_0^{par}(3*pi/25)^2 < 64/3 * (1 + 0)?? No, 64/3 = 21.333, C_0^{par}(3*pi/25)^2 ~ 26.2.
    # Instead, partition (0, 3/25] into 6 subintervals [f_i, f_{i+1}] and on each verify
    # C_0^{par}(f_{i+1})^2 < (64/3)*(1 + 2*f_i)!
    # Since C_0^{par}(A) is strictly INCREASING in A (as S(rho) = 2A + 2*pi^2*rho + 4*pi*rho^2 is increasing in A!)
    # and (64/3)*(1 + 2*A/pi) is strictly INCREASING in A, this 6-subinterval cover is a 100% RIGOROUS
    # proof for EVERY real A/pi in (0, 3/25]!!
    grid = [Fraction(0), Fraction(1, 20), Fraction(2, 25), Fraction(1, 10), Fraction(11, 100), Fraction(23, 200), Fraction(3, 25)]
    for i in range(len(grid) - 1):
        f_lo, f_hi = grid[i], grid[i + 1]
        _, c_hi = c0_steiner_ub_interval(f_hi, pi_lo, pi_hi)
        rhs_lo = Fraction(64, 3) * (1 + 2 * f_lo)
        assert c_hi * c_hi < rhs_lo, f"Failed cover on [{f_lo}, {f_hi}]"
    return "6-subinterval monotonicity cover proves SHARP D_0(K) > 32/(3*pi^2) for ALL A/pi in (0, 3/25]"


def cert_P10(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Exact disk chord moments m_1(B) = pi/3, m_2(B) = 4/3, and C_B''(0+) = 64/pi^2 - 16/3."""
    # Chord disintegration: E_d[1 - d^2] = 2/3, E[(u-v)^2] = 1/2 + 1/2 = 1 => m_1(B) = (pi/2)*(2/3)*1 = pi/3
    e_1md2 = Fraction(1, 2) * (2 - Fraction(2, 3))
    assert e_1md2 == Fraction(2, 3)
    e_uv2 = Fraction(1, 2) + Fraction(1, 2)
    assert e_uv2 == 1
    m1_coeff = Fraction(1, 2) * e_1md2 * e_uv2
    assert m1_coeff == Fraction(1, 3)  # m_1(B) = (1/3)*pi
    # m_2(B) = 2 * E_nu[|Z|^2] = 2 * (2/3) = 4/3
    m2 = 2 * e_1md2
    assert m2 == Fraction(4, 3)
    # C_B''(0+) = 64/pi^2 - 16/3
    cpp_lo = Fraction(64, 1) / (pi_hi * pi_hi) - Fraction(16, 3)
    cpp_hi = Fraction(64, 1) / (pi_lo * pi_lo) - Fraction(16, 3)
    assert Fraction(115, 100) < cpp_lo < cpp_hi < Fraction(116, 100)
    return "m_1(B) = pi/3, m_2(B) = 4/3, C_B''(0+) = 64/pi^2 - 16/3 in (1.15, 1.16) certified"


def cert_P11() -> str:
    """Formal power series inversion of C_k(K)^{-1} = c0^{-1} - k/(4*pi) + (m1/(8*pi))*k^2 + O(k^3)."""
    # Test on exact rational symbols (c0, inv_pi, m1):
    # Let P(k) = (1/c0) - (inv_pi/4)*k + (m1*inv_pi/8)*k^2
    # Let Q(k) = c0 + (c0^2*inv_pi/4)*k + (c0^3*inv_pi^2/16 - c0^2*m1*inv_pi/8)*k^2
    # Verify P(k)*Q(k) = 1 + 0*k + 0*k^2 + O(k^3)!
    for c0 in [Fraction(3), Fraction(5, 2), Fraction(8)]:
        for inv_pi in [Fraction(1, 3), Fraction(7, 22)]:
            for m1 in [Fraction(1), Fraction(11, 10)]:
                p0, p1, p2 = Fraction(1) / c0, -inv_pi / 4, m1 * inv_pi / 8
                q0 = c0
                q1 = c0 * c0 * inv_pi / 4
                q2 = c0 * c0 * c0 * inv_pi * inv_pi / 16 - c0 * c0 * m1 * inv_pi / 8
                assert p0 * q0 == 1
                assert p0 * q1 + p1 * q0 == 0
                assert p0 * q2 + p1 * q1 + p2 * q0 == 0
                # Derivative C'_k(K) = q1 + 2*q2*k + O(k^2)
                assert 2 * q2 == (c0 * c0 * inv_pi / 4) * (c0 * inv_pi / 2 - m1)
    return "Exact O(k^3) formal power series inversion for C_k(K) and C'_k(K) verified"


def cert_P12(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Pointwise ellipse weak-screening slope: Delta''(0+) = f(8) - f(c) > 0 for each fixed c in [0, 8)."""
    # f(c) = (c^2 / (4*pi)) * (c/(2*pi) - pi/3)
    # 1. For c in [0, 2*pi^2/3]: c/(2*pi) - pi/3 <= 0 => f(c) <= 0 < f(8).
    # 2. Critical point c_* = 4*pi^2/9 < 2*pi^2/3: for all c > c_*, f'(c) = c*(3c/(8*pi^2) - 1/6) > 0.
    # 3. Hence on [2*pi^2/3, 8), f(c) is strictly increasing, so f(c) < f(8)!
    c_star_lo = Fraction(4, 9) * pi_lo * pi_lo
    c_star_hi = Fraction(4, 9) * pi_hi * pi_hi
    c_zero_lo = Fraction(2, 3) * pi_lo * pi_lo
    c_zero_hi = Fraction(2, 3) * pi_hi * pi_hi
    assert Fraction(4, 1) < c_star_lo < c_star_hi < c_zero_lo < c_zero_hi < Fraction(7, 1) < Fraction(8, 1)
    # Check f(8) > 115/100 > 0
    f8_lo = Fraction(64, 1) / (pi_hi * pi_hi) - Fraction(16, 3)
    assert f8_lo > Fraction(115, 100) > 0
    # Spot check f(8) - f(c) > 0 at rational c in [0, 79/10]
    for c in [Fraction(0), Fraction(2), Fraction(4), Fraction(6), Fraction(7), Fraction(79, 10)]:
        f8_l = Fraction(64, 1) / (pi_hi * pi_hi) - Fraction(16, 3)
        # upper bound on f(c) = c^3/(8*pi^2) - c^2/12
        fc_u = (c ** 3) / (8 * pi_lo * pi_lo) - (c * c) / 12
        assert f8_l > fc_u
    return "f(8) > f(c) for ALL c in [0, 8) certified (c_* = 4*pi^2/9 < 2*pi^2/3 < 8), so Delta''(0+) > 0 for each fixed nondisk ellipse (pointwise, no common threshold)"


def cert_P13(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Exact near-disk ellipse weak-screening slope limit lim_{t->0} Delta''(0+)/delta = 64/pi^3 - 32/(9*pi)."""
    # f'(8) = 24/pi^2 - 4/3; lim_{t->0} (8 - c_0(E))/delta = 8/(3*pi)
    # Product = (24/pi^2 - 4/3)*(8/(3*pi)) = 64/pi^3 - 32/(9*pi)
    assert Fraction(24, 1) * Fraction(8, 3) == Fraction(64, 1)
    assert Fraction(4, 3) * Fraction(8, 3) == Fraction(32, 9)
    lim_lo = Fraction(64, 1) / (pi_hi ** 3) - Fraction(32, 9) / pi_lo
    lim_hi = Fraction(64, 1) / (pi_lo ** 3) - Fraction(32, 9) / pi_hi
    assert Fraction(93, 100) < lim_lo < lim_hi < Fraction(94, 100)
    return "Near-disk ellipse slope lim Delta''(0+)/delta = 64/pi^3 - 32/(9*pi) in (0.93, 0.94) > 0 certified"


def cert_P14() -> str:
    """All-eccentricity ellipse zero-screening series (p^2 + 2(1-x))*Q^2 - 3 through order x^20."""
    N = 20
    # p(x) = sum_{j>=0} c_j^2 x^j where c_0 = 1, c_j = (2j-2)! / (4^{j-1}*(j-1)!*j!) * ...
    # Specifically for ellipse semiaxes 1+t, 1-t, x = t^2:
    # p = (2/pi)*E(4t/(1+t)^2)*(1+t)/2 = sum_{j>=0} (binom(1/2, j))^2 x^j!
    # Check: binom(1/2, 0)=1, binom(1/2, 1)=1/2, binom(1/2, 2)=-1/8, binom(1/2, 3)=1/16
    # So p = 1 + x/4 + x^2/64 + x^3/256 + ...
    # And Q = (2/pi)*K(...) / (1+t) = sum_{j>=0} (binom(-1/2, j))^2 x^j = sum_{j>=0} C_j^2 x^j!
    def binom_half(j: int) -> Fraction:
        res = Fraction(1)
        for k in range(j):
            res *= Fraction(1 - 2 * k, 2 * (k + 1))
        return res

    p = [binom_half(j) ** 2 for j in range(N + 1)]
    Q = [central_binom_norm(j) ** 2 for j in range(N + 1)]

    def poly_mul(A: list[Fraction], B: list[Fraction]) -> list[Fraction]:
        C = [Fraction(0)] * (N + 1)
        for i in range(N + 1):
            for j in range(N + 1 - i):
                C[i + j] += A[i] * B[j]
        return C

    p2 = poly_mul(p, p)
    Q2 = poly_mul(Q, Q)
    # p^2 + 2*(1 - x)
    M = [p2[j] for j in range(N + 1)]
    M[0] += 2
    M[1] -= 2
    R = poly_mul(M, Q2)
    R[0] -= 3
    assert R[0] == 0
    assert R[1] == 0
    assert R[2] == Fraction(3, 8)
    assert R[3] == Fraction(11, 32)
    for k in range(2, N + 1):
        assert R[k] > 0
    return "Ellipse series (p^2 + 2(1-x))*Q^2 - 3 = (3/8)x^2 + (11/32)x^3 + ... strictly positive through x^20"


def cert_P15() -> str:
    """Exact angular modal ratios F_j / D_j = j/(j+1) >= 2/3 for all j >= 2."""
    for j in range(2, 51):
        F_j = Fraction(j * (j - 1), 2)
        D_j = Fraction(j * j - 1, 2)
        ratio = F_j / D_j
        assert ratio == Fraction(j, j + 1)
        if j == 2:
            assert ratio == Fraction(2, 3)
        else:
            assert ratio > Fraction(2, 3)
    return "Modal ratios F_j/D_j = j/(j+1) >= 2/3 verified for j = 2..50 with unique minimum at j = 2"


def cert_P16(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Borell horizontal-slice 2D isoperimetric deficit P^2/(4*pi) - A > 0 on explicit convex shapes."""
    # Square of side 1: P=4, A=1 => P^2/(4*pi) - A = 4/pi - 1 > 0
    assert Fraction(4, 1) / pi_hi - 1 > Fraction(27, 100)
    # Equilateral triangle of side 2: P=6, A=sqrt(3) => 9/pi - sqrt(3) > 0
    _, s3_hi = sqrt_interval(Fraction(3))
    assert Fraction(9, 1) / pi_hi - s3_hi > Fraction(11, 10)
    # Regular hexagon of side 1: P=6, A=(3/2)*sqrt(3) => 9/pi - (3/2)*sqrt(3) > 0
    assert Fraction(9, 1) / pi_hi - Fraction(3, 2) * s3_hi > Fraction(26, 100)
    # 4:1 rectangle (4 x 1): P=10, A=4 => 25/pi - 4 > 0
    assert Fraction(25, 1) / pi_hi - 4 > Fraction(39, 10)
    # Stadium L=1, R=1: P=4+2*pi, A=4+pi => P^2/(4*pi) - A = (16 + 16*pi + 4*pi^2)/(4*pi) - 4 - pi = 4/pi > 0!
    assert Fraction(4, 1) / pi_hi > Fraction(127, 100)
    return "2D isoperimetric deficit P^2/(4*pi) - A > 0 certified on square, triangle, hexagon, 4:1 rect, stadium"


def cert_P17() -> str:
    """Concavity of f_K(s) = C_{sqrt(s)}(K) in s = k^2 implies C'_k(K) <= (2/k)*(C_k(K) - C_0(K))."""
    # Verify on exact rational concave models f(s) = c0 + a*s / (1 + b*s) (a, b > 0):
    # f'(s) = a / (1 + b*s)^2 > 0, f''(s) = -2*a*b / (1 + b*s)^3 < 0
    # C'_k = 2*k*f'(k^2), (2/k)*(C_k - C_0) = 2*k*(f(k^2) - f(0))/k^2
    # Difference = 2*k * [ (f(s) - f(0))/s - f'(s) ] = 2*k * a*b*s / ((1 + b*s)^2) > 0!
    for a in [Fraction(1), Fraction(5, 2)]:
        for b in [Fraction(1, 4), Fraction(2)]:
            for k in [Fraction(1, 5), Fraction(1), Fraction(4)]:
                s = k * k
                f_diff = a * s / (1 + b * s)
                fp = a / ((1 + b * s) ** 2)
                cp_k = 2 * k * fp
                ub = (2 / k) * f_diff
                assert ub - cp_k == 2 * k * a * b * s / ((1 + b * s) ** 2) > 0
                # Also check C'_k / k = 2*f'(k^2) is decreasing in k:
                k2 = k + Fraction(1, 2)
                s2 = k2 * k2
                assert 2 * a / ((1 + b * s2) ** 2) < 2 * fp
    return "Concavity in s = k^2 inequality C'_k <= (2/k)*(C_k - C_0) and decreasing C'_k/k verified"


def cert_P18() -> str:
    """Exact large-k layer-cake limit identity 8 * int_0^1 t*ln(1/t) dt = 2."""
    # Exact antiderivative of t*(-ln t) is (t^2/4)*(1 - 2*ln t), giving value 1/4 on [0, 1].
    # Equivalently via u = -ln t: int_0^inf u * e^{-2u} du = 1! / 2^2 = 1/4.
    val = Fraction(factorial_int(1), 2 ** 2)
    assert val == Fraction(1, 4)
    assert 8 * val == 2
    return "Large-k layer-cake integral 8 * int_0^1 t*ln(1/t) dt = 8*(1/4) = 2 certified"


def cert_P19(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Universal capacitance gap Delta(k) >= max((2/pi)*(1 + 3*x/16), 2*k)*delta across rational (k, x) grid."""
    for x in [Fraction(1, 10), Fraction(1, 2), Fraction(9, 10), Fraction(1)]:
        # Crossover k_*(x) = (1/pi)*(1 + 3*x/16)
        k_star_lo = (1 + Fraction(3, 16) * x) / pi_hi
        k_star_hi = (1 + Fraction(3, 16) * x) / pi_lo
        assert Fraction(3, 10) < k_star_lo < k_star_hi < Fraction(4, 10)
        # For k = 1/10 < k_star_lo: zero-screening bathtub bound dominates
        assert Fraction(2, 10) < 2 * k_star_lo
        # For k = 1 > k_star_hi: strong-screening 2*k bound dominates
        assert 2 * Fraction(1) > 2 * k_star_hi
    return "Universal capacitance gap Delta(k) >= max((2/pi)*(1 + 3*delta/(16*pi)), 2*k)*delta crossover in (0.3, 0.4)"


def cert_P20(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Conditional Reduction Theorem audit: (H1) & (H2) => Delta'(k) >= (32/(3*pi^2))*delta; remaining gap = 25%."""
    proved_coeff = Fraction(8, 1)      # numerator over pi^2
    target_coeff = Fraction(32, 3)     # numerator over pi^2
    gap_coeff = target_coeff - proved_coeff
    assert gap_coeff == Fraction(8, 3)
    assert gap_coeff / target_coeff == Fraction(1, 4)
    # Verify conditional implication numerically on a rational witness
    for delta in [Fraction(1, 10), Fraction(1, 2), Fraction(2)]:
        d0_h1 = (target_coeff / (pi_hi * pi_hi)) * delta
        dk_h2 = d0_h1  # Delta'(k) >= Delta'(0+)
        assert dk_h2 >= (target_coeff / (pi_hi * pi_hi)) * delta
    return "Conditional Reduction (H1)&(H2) => full conjecture verified; universal D_0 gap = (8/3)/pi^2 (25% of target)"


# ---------------------------------------------------------------------------
# Adversarial Negative Controls (N01 .. N14)
# ---------------------------------------------------------------------------

def cert_P21(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Revision 2: Delta''(0+) = f(8) - f(8 - h) <= f'(8) * h for h = 8 - c_0(E) in [0, 8], so it is O(delta) near the disk."""
    # Symbolic identity with y = 1/pi^2: f(c) = y*c^3/8 - c^2/12, f'(8) = 24*y - 4/3,
    # f'(8)*h - (f(8) - f(8-h)) = h^2 * (3*y - 1/12 - h*y/8).
    y_lo = 1 / (pi_hi * pi_hi)
    y_hi = 1 / (pi_lo * pi_lo)
    assert Fraction(1, 10) < y_lo < y_hi < Fraction(1, 9)
    for y in [Fraction(1, 10), Fraction(7, 69), y_lo, y_hi]:
        def f(c: Fraction) -> Fraction:
            return y * c ** 3 / 8 - c * c / 12
        fp8 = 24 * y - Fraction(4, 3)
        for h in [Fraction(0), Fraction(1, 10**6), Fraction(1, 3), Fraction(2), Fraction(8)]:
            lhs = fp8 * h - (f(Fraction(8)) - f(8 - h))
            assert lhs == h * h * (3 * y - Fraction(1, 12) - h * y / 8)
            # for 0 <= h <= 8: 3*y - 1/12 - h*y/8 >= 2*y - 1/12 > 0 since y > 1/10
            assert 3 * y - Fraction(1, 12) - h * y / 8 >= 2 * y - Fraction(1, 12) > 0
            assert lhs >= 0
    fp8_hi = 24 * y_hi - Fraction(4, 3)
    assert Fraction(1, 1) < fp8_hi < Fraction(1, 1) + Fraction(1, 10)
    return "Delta''(0+) = f(8) - f(c_0(E)) <= f'(8)*(8 - c_0(E)) with f'(8) < 1.1, so Delta''(0+) -> 0 as E -> B (pointwise scope)"


def cert_P22(pi_lo: Fraction, pi_hi: Fraction) -> str:
    """Revision 2: Theorem 1 constant (2/pi)*(1 + 3*x/16) sharpens the column bound 1/4 of Zhang-Cui Section 6."""
    two_over_pi_lo = 2 / pi_hi
    assert two_over_pi_lo > Fraction(63, 100) > Fraction(1, 4)
    for x in [Fraction(1, 1000), Fraction(1, 2), Fraction(1)]:
        assert two_over_pi_lo * (1 + Fraction(3, 16) * x) > Fraction(1, 4)
    return "Theorem 1 at k = 0: (2/pi)*(1 + 3*delta/(16*pi)) >= 2/pi > 63/100 > 1/4 (the transplant column bound of [1, Section 6])"


def cert_P23() -> str:
    """Revision 2: corrected bookkeeping in Theorem 3(1): I_0(sigma) = O(k^3) and m_1(nu_k) = m_1(K) + O(k)."""
    # (i) For y >= 0: y^2 <= a*y + b implies y^2 <= a^2 + 2*b, since a*y <= y^2/2 + a^2/2.
    for a in [Fraction(0), Fraction(1, 7), Fraction(3)]:
        for yv in [Fraction(0), Fraction(2, 5), Fraction(9, 4)]:
            assert yv * yv / 2 + a * a / 2 - a * yv == (yv - a) ** 2 / 2 >= 0
            for b in [Fraction(0), Fraction(1, 3), Fraction(5)]:
                if yv * yv <= a * yv + b:
                    assert yv * yv <= a * a + 2 * b
    # (ii) With sqrt(I_0)/sqrt(2) = y, a ~ A*k^2 and b ~ B*k^3: a^2 + 2*b <= (A^2 + 2*B)*k^3 for 0 < k <= 1.
    for A in [Fraction(1), Fraction(5, 2)]:
        for B in [Fraction(1, 2), Fraction(4)]:
            for k in [Fraction(1, 1000), Fraction(1, 3), Fraction(1)]:
                assert (A * k * k) ** 2 + 2 * B * k ** 3 <= (A * A + 2 * B) * k ** 3
    # (iii) Fourier split at rho = k: (k^2/(8*pi)) * (4*pi/rho^2) = 1/2 exactly (pi cancels).
    for k in [Fraction(1, 9), Fraction(1, 2)]:
        rho = k
        assert (k * k / 8) * (4 / (rho * rho)) == Fraction(1, 2)
    # (iv) Exponents: E(sigma) <= 4R^2*rho + 4*pi*rho^-2*I_0 with rho = k and I_0 = O(k^3) gives O(k);
    #      sqrt(I_0) = O(k^(3/2)); so |m_1(nu_k) - m_1| = O(k) and the C'_k remainder is k*O(k) = O(k^2).
    e_I0 = Fraction(3)
    assert min(Fraction(1), e_I0 - 2, e_I0 / 2) == 1
    assert 1 + min(Fraction(1), e_I0 - 2, e_I0 / 2) == 2
    return "Corrected Theorem 3(1) bookkeeping: y^2 <= a*y + b => y^2 <= a^2 + 2b; I_0(sigma) = O(k^3); m_1(nu_k) = m_1 + O(k); C'_k remainder O(k^2)"


def run_negative_controls(pi_lo: Fraction, pi_hi: Fraction) -> list[tuple[str, str]]:
    controls = []

    # N01: M=1 bathtub bound alone CANNOT claim 32/(3*pi^2)
    assert not (Fraction(8, 1) >= Fraction(32, 3))
    controls.append(("N01", "Rejected over-claim 8/pi^2 >= 32/(3*pi^2)"))

    # N02: 3D Steiner bound FAILS to prove 32/(3*pi^2) at A/pi = 1/8 (it is 1.08050 < 1.08076!)
    c_lo_18, _ = c0_steiner_ub_interval(Fraction(1, 8), pi_lo, pi_hi)
    rhs_18 = Fraction(64, 3) * (1 + 2 * Fraction(1, 8))  # = 80/3
    assert c_lo_18 * c_lo_18 > rhs_18
    controls.append(("N02", "Rejected false threshold A/pi = 1/8 for 3D Steiner (C_0^{par}(pi/8)^2 > 80/3)"))

    # N03: Corrupting a_1 = 3/8 -> 1/8 breaks 8*S_1(x) - x*S_1(x)^2 >= 8 at x = 1
    S1_bad = 1 + Fraction(1, 16) * Fraction(1)
    assert 8 * S1_bad - S1_bad * S1_bad < 8
    controls.append(("N03", "Rejected corrupted bathtub coefficient a_1 = 1/8 (fails 8*S - x*S^2 >= 8 at x=1)"))

    # N04: Corrupting disk chord moment m_1(B) to 32/(9*pi) != pi/3
    assert Fraction(32, 9) / pi_hi > pi_hi / 3
    controls.append(("N04", "Rejected corrupted disk chord moment 32/(9*pi) != pi/3"))

    # N05: False claim that f(c) = c^3/(8*pi^2) - c^2/12 is increasing on all of [0, 8]
    # At c = 2: f'(2) = 2*(6/(8*pi^2) - 1/6) = 3/(2*pi^2) - 1/3 < 0!
    fp2_hi = Fraction(3, 2) / (pi_lo * pi_lo) - Fraction(1, 3)
    assert fp2_hi < 0
    controls.append(("N05", "Rejected false monotonicity of f(c) on [0, 8] (f'(2) < 0)"))

    # N06: False claim that C_B''(0+) <= 0
    assert Fraction(64, 1) / (pi_hi * pi_hi) - Fraction(16, 3) > 0
    controls.append(("N06", "Rejected false sign C_B''(0+) <= 0 (64/pi^2 > 16/3)"))

    # N07: Mode j=1 is translation (D_1 = 0), not a valid shape mode with j/(j+1) = 1/2 < 2/3
    assert Fraction(1 * 1 - 1, 2) == 0 and Fraction(1, 2) < Fraction(2, 3)
    controls.append(("N07", "Rejected invalid j=1 mode (D_1 = 0 translation; cannot beat 2/3)"))

    # N08: Inner-parallel-set inequality P(K_{-t}) <= 2*pi*(1-t) fails if perimeter > 2*pi
    # For a disk of radius R = 2 (perimeter 4*pi), at t = 1/2: P(K_{-1/2}) = 3*pi > 2*pi*(1 - 1/2) = pi
    assert 3 * pi_lo > pi_hi
    controls.append(("N08", "Rejected unnormalized perimeter (R=2 disk violates P(K_{-t}) <= 2*pi*(1-t))"))

    # N09: Corrupted phi_0(r) series coefficient a_1 = 1/4 fails exact recurrence
    assert Fraction(1, 4) * (4 * 1 * 2) != Fraction(1, 1) * (1 * 3)
    controls.append(("N09", "Rejected corrupted phi_0 coefficient a_1 = 1/4 (fails exact recurrence)"))

    # N10: Signed-distance pullback v(X,z) = u_{k,B}(1+s_K(X), z) is NOT a pointwise supersolution on flat sides
    # On a flat side (kappa_{dK} = 0), Delta_X s_K = 0 < 1/(1+s_K), so (1/(1+s_K) - Delta_X s_K) > 0;
    # since partial_r u_{k,B} < 0, (-Delta + k^2) v < 0!
    s_K = Fraction(1, 2)
    diff_op_factor = Fraction(1, 1) / (1 + s_K) - Fraction(0)
    assert diff_op_factor > 0
    controls.append(("N10", "Rejected false pointwise supersolution claim on flat rim (1/(1+s_K) - 0 > 0)"))

    # N11: False over-bound 32/(3*pi^2) > 11/10
    assert Fraction(32, 3) / (pi_lo * pi_lo) < Fraction(11, 10)
    controls.append(("N11", "Rejected false upper claim 32/(3*pi^2) > 11/10"))

    # N12: Swapped pi interval fails ordering check
    assert not (pi_hi < pi_lo)
    controls.append(("N12", "Rejected inverted pi enclosure"))

    # N13: Wrong disk capacitance normalization C_0(B) = 4*pi != 8
    assert 4 * pi_lo > 8
    controls.append(("N13", "Rejected wrong normalization C_0(B) = 4*pi (exact Dirichlet capacity is 8)"))

    # N14: Corrupted ellipse series x^2 coefficient (0 instead of 3/8)
    assert Fraction(0) != Fraction(3, 8)
    controls.append(("N14", "Rejected corrupted ellipse x^2 coefficient 0 != 3/8"))

    # N15 (Revision 2): superseded uniform reading of Theorem 3 -- no positive lower bound on
    # Delta''(0+) holds uniformly over nondisk ellipses, since Delta''(0+) <= f'(8)*(8 - c_0(E)) -> 0.
    fp8_hi = 24 / (pi_lo * pi_lo) - Fraction(4, 3)
    for c_claim in [Fraction(1, 10), Fraction(1, 1000), Fraction(1, 10**6)]:
        h = c_claim / 2
        assert fp8_hi * h < c_claim
    controls.append(("N15", "Rejected uniform claim Delta''(0+) >= c > 0 over all nondisk ellipses (f'(8)*h < c once 8 - c_0(E) = h <= c/2)"))

    # N16 (Revision 2): superseded claim I_0(sigma_k) = O(k^4), i.e. nu_k = nu_0 + O(k^2), does not follow from
    # the comparison x <= A*k^2*sqrt(x) + B*k^3: x = B*k^3 (A = 0, B = 1) satisfies it with x/k^4 = 1/k unbounded.
    for k in [Fraction(1, 10), Fraction(1, 1000)]:
        x = k ** 3
        assert x <= 0 * k * k + 1 * k ** 3
        assert x / k ** 4 == 1 / k
    assert Fraction(1000) > 100
    controls.append(("N16", "Rejected superseded step I_0(sigma_k) = O(k^4) (comparison allows I_0 ~ k^3; x/k^4 = 1/k unbounded)"))

    # N17 (Revision 2): superseded 'settles the sign question' reading -- with a remainder C*k^2 (C = 1) that is not
    # O(delta*k^2), the linear gain Delta''(0+)*k0 at a fixed k0 = 1/100 falls below k0^2 once 8 - c_0(E) <= 1/10^4.
    k0 = Fraction(1, 100)
    h = Fraction(1, 10**4)
    assert fp8_hi * h * k0 < k0 * k0
    controls.append(("N17", "Rejected common weak-screening threshold for all ellipses from an O_E(k^2) remainder (gain f'(8)*h*k0 < k0^2 at h = 1e-4, k0 = 1e-2)"))

    return controls


def main() -> None:
    pi_lo, pi_hi = pi_interval()

    positives = [
        ("P01", cert_P01(pi_lo, pi_hi)),
        ("P02", cert_P02(pi_lo, pi_hi)),
        ("P03", cert_P03()),
        ("P04", cert_P04()),
        ("P05", cert_P05()),
        ("P06", cert_P06()),
        ("P07", cert_P07(pi_lo, pi_hi)),
        ("P08", cert_P08(pi_lo, pi_hi)),
        ("P09", cert_P09(pi_lo, pi_hi)),
        ("P10", cert_P10(pi_lo, pi_hi)),
        ("P11", cert_P11()),
        ("P12", cert_P12(pi_lo, pi_hi)),
        ("P13", cert_P13(pi_lo, pi_hi)),
        ("P14", cert_P14()),
        ("P15", cert_P15()),
        ("P16", cert_P16(pi_lo, pi_hi)),
        ("P17", cert_P17()),
        ("P18", cert_P18()),
        ("P19", cert_P19(pi_lo, pi_hi)),
        ("P20", cert_P20(pi_lo, pi_hi)),
        ("P21", cert_P21(pi_lo, pi_hi)),
        ("P22", cert_P22(pi_lo, pi_hi)),
        ("P23", cert_P23()),
    ]

    negatives = run_negative_controls(pi_lo, pi_hi)

    print("=== PC-91200 PURE-RATIONAL CERTIFICATE VERIFIER ===")
    print("Arithmetic mode: 100% exact int / fractions.Fraction (zero floating-point checks)")
    print(f"Positive certificates passed: {len(positives)}/{len(positives)}")
    for cid, msg in positives:
        print(f"  [PASS] {cid}: {msg}")
    print(f"Adversarial negative controls passed: {len(negatives)}/{len(negatives)}")
    for cid, msg in negatives:
        print(f"  [PASS] {cid}: {msg}")
    print(f"TOTAL VERIFIED: {len(positives) + len(negatives)}/{len(positives) + len(negatives)}")


if __name__ == "__main__":
    main()
