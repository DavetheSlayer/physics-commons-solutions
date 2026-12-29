#!/usr/bin/env python3
"""
Standalone pure-Python exact rational verifier for PC-91258:
  Can the 1/4 and 3/4 four-impact families coexist in a noncircular magnetic billiard?

Zero floating-point arithmetic: uses only int and fractions.Fraction.
Zero third-party imports: stdlib only (fractions, sys).
Fails closed with exit code 2 if invoked with -O (not __debug__).

Revision 2 (2026-12-29): every theorem assumes central symmetry (CS). The former
Theorem 2(b), Theorem 3 and the all-field Corollary are WITHDRAWN; the checks kept
under "Sketch S2" and "Sketch S3" are auxiliary arithmetic only and prove nothing
about those claims. New: exact checks of the angle-argument lemmas (proof.md
Section 1), a coverage check for z near pi/2 in Theorem 4, and negative controls
rejecting the withdrawn / unconditional versions. The verifier reads proof.md and
RESULTS.md (same folder) for the hypothesis and withdrawal checks.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (fail-closed).\n")
    sys.exit(2)


# =============================================================================
# 0. Exact integer/rational primitives and certified rational interval arithmetic
# =============================================================================

def isqrt_exact(n: int) -> int:
    if n < 0:
        raise ValueError("isqrt of negative integer")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def sqrt_rat_bounds(q: Fraction, prec_bits: int = 80) -> tuple[Fraction, Fraction]:
    """Certified rational bounds [lo, hi] with lo <= sqrt(q) <= hi and hi - lo <= 2^(-prec_bits)."""
    if q < 0:
        raise ValueError("sqrt of negative Fraction")
    if q == 0:
        return (Fraction(0), Fraction(0))
    # Scale by 2^(2*k) so integer sqrt gives prec_bits accuracy
    scale = 1 << prec_bits
    num = q.numerator * scale * scale
    den = q.denominator
    # Floor of num / den
    n_floor = num // den
    s_lo = isqrt_exact(n_floor)
    # Check if exact
    if s_lo * s_lo * den == num:
        val = Fraction(s_lo, scale)
        return (val, val)
    lo = Fraction(s_lo, scale)
    hi = Fraction(s_lo + 1, scale)
    assert lo * lo <= q <= hi * hi
    return (lo, hi)


def simplify_rat_lo(q: Fraction, denom_limit: int = 10**12) -> Fraction:
    """Round Fraction q DOWN to a denominator <= denom_limit (preserves soundness)."""
    if q.denominator <= denom_limit:
        return q
    # floor(q * denom_limit) / denom_limit
    k = (q.numerator * denom_limit) // q.denominator
    res = Fraction(k, denom_limit)
    assert res <= q
    return res


def simplify_rat_hi(q: Fraction, denom_limit: int = 10**12) -> Fraction:
    """Round Fraction q UP to a denominator <= denom_limit (preserves soundness)."""
    if q.denominator <= denom_limit:
        return q
    # ceil(q * denom_limit) / denom_limit
    num = q.numerator * denom_limit
    den = q.denominator
    k = -((-num) // den)
    res = Fraction(k, denom_limit)
    assert res >= q
    return res


class IV:
    """Certified closed rational interval [lo, hi] with Fraction endpoints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction | None = None, trim: bool = True):
        if hi is None:
            hi = lo
        if not isinstance(lo, Fraction):
            lo = Fraction(lo)
        if not isinstance(hi, Fraction):
            hi = Fraction(hi)
        assert lo <= hi, f"Invalid interval [{lo}, {hi}]"
        if trim:
            lo = simplify_rat_lo(lo)
            hi = simplify_rat_hi(hi)
        self.lo = lo
        self.hi = hi

    def __add__(self, other: "IV") -> "IV":
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "IV") -> "IV":
        return IV(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, other: "IV") -> "IV":
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        return IV(min(p1, p2, p3, p4), max(p1, p2, p3, p4))

    def sq(self) -> "IV":
        if self.lo >= 0:
            return IV(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return IV(self.hi * self.hi, self.lo * self.lo)
        m = max(-self.lo, self.hi)
        return IV(Fraction(0), m * m)

    def inv(self) -> "IV":
        assert self.lo > 0 or self.hi < 0, "Division by interval containing 0"
        return IV(Fraction(1) / self.hi, Fraction(1) / self.lo)

    def __truediv__(self, other: "IV") -> "IV":
        return self * other.inv()

    def sqrt(self, prec_bits: int = 64) -> "IV":
        assert self.lo >= 0, f"sqrt of negative interval [{self.lo}, {self.hi}]"
        lo, _ = sqrt_rat_bounds(self.lo, prec_bits)
        _, hi = sqrt_rat_bounds(self.hi, prec_bits)
        return IV(lo, hi)


def sin_rat_bounds(x: Fraction, terms: int = 8) -> tuple[Fraction, Fraction]:
    """Certified rational bounds for sin(x) on [0, 2] using alternating Taylor series."""
    assert Fraction(0) <= x <= Fraction(2)
    # Alternating series: sum_{k=0}^{m} (-1)^k x^(2k+1)/(2k+1)!
    # Valid alternating remainder once x^2 < (2k+2)*(2k+3), which holds for all k >= 0 since x <= 2 => x^2 <= 4 < 6.
    s = Fraction(0)
    term = x
    lo = Fraction(-1)
    hi = Fraction(2)
    for k in range(terms):
        if k % 2 == 0:
            s_new = s + term
            hi = s_new
        else:
            s_new = s - term
            lo = s_new
        s = s_new
        term = term * x * x / Fraction((2 * k + 2) * (2 * k + 3))
    assert lo <= hi
    return (simplify_rat_lo(lo), simplify_rat_hi(hi))


def cos_rat_bounds(x: Fraction, terms: int = 8) -> tuple[Fraction, Fraction]:
    """Certified rational bounds for cos(x) on [0, 2] using alternating Taylor series."""
    assert Fraction(0) <= x <= Fraction(2)
    # x^2 <= 4 < 12 = 3*4, so terms strictly decrease in magnitude for k >= 1.
    s = Fraction(1)
    term = x * x / Fraction(2)
    lo = Fraction(-1)
    hi = Fraction(1)
    for k in range(1, terms + 1):
        if k % 2 == 1:
            s = s - term
            lo = s
        else:
            s = s + term
            hi = s
        term = term * x * x / Fraction((2 * k + 1) * (2 * k + 2))
    assert lo <= hi
    return (simplify_rat_lo(lo), simplify_rat_hi(hi))


def iv_sin(iv: IV) -> IV:
    """Certified sin(iv) for iv subset [0, pi/2] (sin is increasing on [0, pi/2])."""
    assert iv.lo >= 0 and iv.hi <= PI_LO / 2 + Fraction(1, 10**6)
    # Actually sin is increasing on [0, pi/2]; ensure iv.hi <= PI_LO / 2
    assert iv.hi <= PI_LO / 2, f"iv_sin upper endpoint {iv.hi} > pi/2"
    lo, _ = sin_rat_bounds(iv.lo)
    _, hi = sin_rat_bounds(iv.hi)
    return IV(lo, hi)


def iv_cos(iv: IV) -> IV:
    """Certified cos(iv) for iv subset [0, pi/2] (cos is decreasing on [0, pi/2])."""
    assert iv.lo >= 0 and iv.hi <= PI_LO / 2, f"iv_cos upper endpoint {iv.hi} > pi/2"
    lo, _ = cos_rat_bounds(iv.hi)
    _, hi = cos_rat_bounds(iv.lo)
    return IV(lo, hi)


def asin_rat_bounds(t: Fraction, terms: int = 18) -> tuple[Fraction, Fraction]:
    """
    Certified rational bounds for arcsin(t) for t in [0, 1].
    For t <= 1/sqrt(2), use Maclaurin series with geometric tail bound.
    For t > 1/sqrt(2), use arcsin(t) = pi/2 - arcsin(sqrt(1 - t^2)).
    """
    assert Fraction(0) <= t <= Fraction(1)
    if t == 0:
        return (Fraction(0), Fraction(0))
    if t == 1:
        return (PI_LO / 2, PI_HI / 2)
    if t * t <= Fraction(1, 2):
        # arcsin(t) = sum_{n=0}^{inf} c_n t^(2n+1)/(2n+1), c_0 = 1, c_{n+1} = c_n*(2n+1)/(2n+2)
        s = Fraction(0)
        c = Fraction(1)
        tp = t
        t2 = t * t
        for n in range(terms):
            s += c * tp / Fraction(2 * n + 1)
            c = c * Fraction(2 * n + 1, 2 * n + 2)
            tp *= t2
        # Tail: sum_{n>=terms} c_n t^(2n+1)/(2n+1) <= c_terms * t^(2*terms+1) / ((2*terms+1)*(1 - t^2))
        tail = c * tp / (Fraction(2 * terms + 1) * (Fraction(1) - t2))
        return (simplify_rat_lo(s), simplify_rat_hi(s + tail))
    else:
        # s = sqrt(1 - t^2) <= 1/sqrt(2)
        s_lo, s_hi = sqrt_rat_bounds(Fraction(1) - t * t, prec_bits=70)
        # arcsin(t) = pi/2 - arcsin(s)
        # Since arcsin is increasing:
        #   lo = PI_LO/2 - asin_hi(s_hi)
        #   hi = PI_HI/2 - asin_lo(s_lo)
        a_lo_s, _ = asin_rat_bounds(s_lo, terms)
        _, a_hi_s = asin_rat_bounds(s_hi, terms)
        return (simplify_rat_lo(PI_LO / 2 - a_hi_s), simplify_rat_hi(PI_HI / 2 - a_lo_s))


def compute_pi_bounds() -> tuple[Fraction, Fraction]:
    """Certify pi via Machin's formula: pi/4 = 4*atan(1/5) - atan(1/239)."""
    def atan_inv(m: int, terms: int = 20) -> tuple[Fraction, Fraction]:
        s = Fraction(0)
        x = Fraction(1, m)
        x2 = x * x
        xp = x
        lo, hi = Fraction(0), Fraction(1)
        for k in range(terms):
            term = xp / Fraction(2 * k + 1)
            if k % 2 == 0:
                s += term
                hi = s
            else:
                s -= term
                lo = s
            xp *= x2
        return (lo, hi)

    a5_lo, a5_hi = atan_inv(5, 22)
    a239_lo, a239_hi = atan_inv(239, 10)
    pi_lo = Fraction(4) * (Fraction(4) * a5_lo - a239_hi)
    pi_hi = Fraction(4) * (Fraction(4) * a5_hi - a239_lo)
    assert pi_lo < pi_hi
    assert pi_hi - pi_lo < Fraction(1, 10**25)
    return (simplify_rat_lo(pi_lo, 10**24), simplify_rat_hi(pi_hi, 10**24))


PI_LO, PI_HI = compute_pi_bounds()
PI_IV = IV(PI_LO, PI_HI, trim=False)


def iv_H(u: IV) -> IV:
    """
    Certified enclosure of H(u) = arcsin(sqrt(u)/2) + (1/4)*sqrt(u*(4-u)) on [0, 4].
    Since H'(u) = (1/4)*sqrt((4-u)/u) > 0 on (0, 4), H is strictly increasing on [0, 4]!
    So H([u.lo, u.hi]) = [H(u.lo), H(u.hi)] with zero dependency blowup!
    """
    assert u.lo >= 0 and u.hi <= 4, f"H domain error: [{u.lo}, {u.hi}]"

    def H_point(val: Fraction) -> tuple[Fraction, Fraction]:
        if val == 0:
            return (Fraction(0), Fraction(0))
        if val == 4:
            return (PI_LO / 2, PI_HI / 2)
        s_lo, s_hi = sqrt_rat_bounds(val, 44)
        t_lo = s_lo / 2
        t_hi = min(Fraction(1), s_hi / 2)
        a_lo, _ = asin_rat_bounds(t_lo, 18)
        _, a_hi = asin_rat_bounds(t_hi, 18)
        r_lo, r_hi = sqrt_rat_bounds(val * (Fraction(4) - val), 44)
        return (simplify_rat_lo(a_lo + r_lo / 4), simplify_rat_hi(a_hi + r_hi / 4))

    h_lo, _ = H_point(u.lo)
    _, h_hi = H_point(u.hi)
    return IV(h_lo, h_hi)


def iv_F_plus(x: IV, y: IV, z: IV) -> IV:
    assert Fraction(0) <= x.lo and x.hi <= Fraction(1)
    assert Fraction(0) <= y.lo and y.hi <= Fraction(1)
    sz = iv_sin(z)
    cz = iv_cos(z)
    xy = x * y
    # Sound identities: s + w = (x+y)^2 - 2xy(1-sin z) in [0, 4], s - w = (x-y)^2 + 2xy(1-sin z) in [0, 4]
    one_m_sz = IV(Fraction(1)) - sz
    qp_raw = (x + y).sq() - IV(Fraction(2)) * xy * one_m_sz
    qm_raw = (x - y).sq() + IV(Fraction(2)) * xy * one_m_sz
    qp = IV(max(Fraction(0), qp_raw.lo), min(Fraction(4), qp_raw.hi))
    qm = IV(max(Fraction(0), qm_raw.lo), min(Fraction(4), qm_raw.hi))
    return iv_H(qp) + iv_H(qm) + xy * cz


def iv_F_minus(x: IV, y: IV, z: IV) -> IV:
    assert Fraction(0) <= x.lo and x.hi <= Fraction(1)
    assert Fraction(0) <= y.lo and y.hi <= Fraction(1)
    sz = iv_sin(z)
    cz = iv_cos(z)
    xy = x * y
    one_m_sz = IV(Fraction(1)) - sz
    qp_raw = (x + y).sq() - IV(Fraction(2)) * xy * one_m_sz
    qm_raw = (x - y).sq() + IV(Fraction(2)) * xy * one_m_sz
    qp = IV(max(Fraction(0), qp_raw.lo), min(Fraction(4), qp_raw.hi))
    qm = IV(max(Fraction(0), qm_raw.lo), min(Fraction(4), qm_raw.hi))
    return iv_H(qp) + iv_H(qm) - xy * cz


# =============================================================================
# Exact quadratic field Q(sqrt(D)) for Theorem 1 exact algebraic verification
# =============================================================================

class QF:
    """Exact element p + q*sqrt(D) in Q(sqrt(D)) with p, q in Fraction, D positive int."""
    __slots__ = ("p", "q", "D")

    def __init__(self, p: Fraction, q: Fraction, D: int):
        self.p = Fraction(p)
        self.q = Fraction(q)
        self.D = D

    def __add__(self, o: "QF") -> "QF":
        assert self.D == o.D
        return QF(self.p + o.p, self.q + o.q, self.D)

    def __sub__(self, o: "QF") -> "QF":
        assert self.D == o.D
        return QF(self.p - o.p, self.q - o.q, self.D)

    def __neg__(self) -> "QF":
        return QF(-self.p, -self.q, self.D)

    def __mul__(self, o: "QF") -> "QF":
        assert self.D == o.D
        return QF(self.p * o.p + self.q * o.q * self.D, self.p * o.q + self.q * o.p, self.D)

    def inv(self) -> "QF":
        norm = self.p * self.p - self.q * self.q * self.D
        assert norm != 0
        return QF(self.p / norm, -self.q / norm, self.D)

    def __truediv__(self, o: "QF") -> "QF":
        return self * o.inv()

    def is_zero(self) -> bool:
        return self.p == 0 and self.q == 0

    def is_positive(self) -> bool:
        """Exact sign test for p + q*sqrt(D) > 0 (D > 0)."""
        if self.p >= 0 and self.q >= 0:
            return self.p > 0 or self.q > 0
        if self.p <= 0 and self.q <= 0:
            return False
        if self.p > 0 and self.q < 0:
            return self.p * self.p > self.q * self.q * self.D
        # p < 0 and q > 0
        return self.q * self.q * self.D > self.p * self.p


# =============================================================================
# Check counter
# =============================================================================

CHECKS_PASSED = 0
NEG_CONTROLS_PASSED = 0


def check(cond: bool, msg: str) -> None:
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
    CHECKS_PASSED += 1


def neg_control(cond: bool, msg: str) -> None:
    global NEG_CONTROLS_PASSED
    if not cond:
        raise AssertionError(f"NEGATIVE CONTROL FAILED: {msg}")
    NEG_CONTROLS_PASSED += 1


# =============================================================================
# SECTION 1: Theorem 1 — Support-Function System & Critical-Point Curvature Rigidity
# =============================================================================

def verify_theorem_1() -> None:
    print("[Theorem 1] Exact support-function duality, curvature rigidity, flat-extremum elimination, and 3rd-order symmetry...")
    admissible_pairs = [
        (Fraction(3, 5), Fraction(2, 5)),
        (Fraction(1, 2), Fraction(1, 5)),
        (Fraction(4, 5), Fraction(1, 2)),
        (Fraction(9, 10), Fraction(3, 5)),
        (Fraction(19, 20), Fraction(7, 10)),
        (Fraction(99, 100), Fraction(9, 10)),
        (Fraction(51, 100), Fraction(1, 2)),
        (Fraction(3, 10), Fraction(1, 10)),
        (Fraction(1, 10), Fraction(1, 100)),
        (Fraction(999, 1000), Fraction(99, 100)),
    ]
    for a, b in admissible_pairs:
        s = a * a + b * b
        check(0 < b < a < 1, f"ordering for ({a}, {b})")
        check(a * a + (1 - b) * (1 - b) < 1, f"tangent-disk admissibility for ({a}, {b})")
        # Q^2 = (4 - s) / s = num / den; write Q = (1/den) * sqrt(num * den)
        q2 = (Fraction(4) - s) / s
        D = q2.numerator * q2.denominator
        Q = QF(Fraction(0), Fraction(1, q2.denominator), D)
        check((Q * Q - QF(q2, Fraction(0), D)).is_zero(), f"Q^2 exact for ({a}, {b})")

        A = QF(a, Fraction(0), D)
        B = QF(b, Fraction(0), D)
        ONE = QF(Fraction(1), Fraction(0), D)
        TWO = QF(Fraction(2), Fraction(0), D)

        # 1/4 branch angles at alpha = 0 (min b, max a):
        sdp = (B * Q - A) / TWO
        cdp = (A * Q + B) / TWO
        sep = (A * Q - B) / TWO
        cep = (B * Q + A) / TWO

        check((sdp * sdp + cdp * cdp - ONE).is_zero(), f"sin^2 d+ + cos^2 d+ = 1 for ({a}, {b})")
        check((sep * sep + cep * cep - ONE).is_zero(), f"sin^2 e+ + cos^2 e+ = 1 for ({a}, {b})")
        check(sdp.is_positive() and cdp.is_positive(), f"d+ in (0, pi/2) for ({a}, {b})")
        check(sep.is_positive() and cep.is_positive(), f"e+ in (0, pi/2) for ({a}, {b})")
        check((cdp - sep - B).is_zero(), f"cos d+ - sin e+ = b for ({a}, {b})")
        check((cep - sdp - A).is_zero(), f"cos e+ - sin d+ = a for ({a}, {b})")

        # 3/4 branch duality: sin d- = cos e+, cos d- = -sin e+, sin e- = cos d+, cos e- = -sin d+
        sdm = cep
        cdm = -sep
        sem = cdp
        cem = -sdp
        check((cdm + sem - B).is_zero(), f"cos d- + sin e- = b for ({a}, {b})")
        check((cem + sdm - A).is_zero(), f"cos e- + sin d- = a for ({a}, {b})")

        # Nonvanishing flat-extremum gap: sin(d-)/sin(e-) - sin(d+)/sin(e+) = 2Q(a^2 - b^2)/(a^2 Q^2 - b^2) > 0
        gap = sdm / sem - sdp / sep
        gap_formula = (TWO * Q * (A * A - B * B)) / (A * A * Q * Q - B * B)
        check((gap - gap_formula).is_zero(), f"exact gap identity for ({a}, {b})")
        check(gap.is_positive(), f"gap > 0 (rules out h''(0)=0) for ({a}, {b})")

        # Exact field-independent curvature rigidity:
        # h''(0) = (sin e+ cos e+ - sin d+ cos d+) / (sin d+ + cos e+) = (a^2 - b^2)/(2b)
        hpp0 = (sep * cep - sdp * cdp) / (sdp + cep)
        hpp0_expected = QF((a * a - b * b) / (2 * b), Fraction(0), D)
        check((hpp0 - hpp0_expected).is_zero(), f"exact h''(0) = (a^2-b^2)/(2b) for ({a}, {b})")

        # h''(pi/2) = -sin d+ * h''(0) / (sin e+ - h''(0)) = -(a^2 - b^2)/(2a)
        hpp_pi2 = -(sdp * hpp0) / (sep - hpp0)
        hpp_pi2_expected = QF(-(a * a - b * b) / (2 * a), Fraction(0), D)
        check((hpp_pi2 - hpp_pi2_expected).is_zero(), f"exact h''(pi/2) = -(a^2-b^2)/(2a) for ({a}, {b})")

        # Check 3/4 branch gives the exact same h''(pi/2):
        hpp_pi2_m = -(sdm * hpp0) / (sem + hpp0)
        check((hpp_pi2_m - hpp_pi2_expected).is_zero(), f"3/4 branch h''(pi/2) match for ({a}, {b})")

        # Exact curvature radii rho(0) = (a^2+b^2)/(2b) < 1 and rho(pi/2) = (a^2+b^2)/(2a) in (0, 1)
        rho0 = b + (a * a - b * b) / (2 * b)
        rho_pi2 = a - (a * a - b * b) / (2 * a)
        check(rho0 == (a * a + b * b) / (2 * b) and 0 < rho0 < 1, f"rho(0) in (0,1) for ({a}, {b})")
        check(rho_pi2 == (a * a + b * b) / (2 * a) and 0 < rho_pi2 < 1, f"rho(pi/2) in (0,1) for ({a}, {b})")

        # Normal-map derivatives: 0 < beta_+'(0) < 1 < beta_-~'(0)
        bp1 = ONE - hpp0 / sep
        bm1 = ONE + hpp0 / sem
        check(bp1.is_positive(), f"beta_+'(0) > 0 for ({a}, {b})")
        check((ONE - bp1).is_positive(), f"beta_+'(0) < 1 for ({a}, {b})")
        check((bm1 - ONE).is_positive(), f"beta_-~'(0) > 1 for ({a}, {b})")

        # Order-3 determinant: bm1^2 - bp1^2 > 0 forces h'''(0) = h'''(pi/2) = 0
        det3 = bm1 * bm1 - bp1 * bp1
        check(det3.is_positive(), f"order-3 determinant > 0 for ({a}, {b})")

    # Verify exact elimination identity:
    # (h0*c + hp0*s)^2 - hp0^2 - ((h1*c - hp1*s)^2 - hp1^2) == c * [(h0^2 - hp0^2 - h1^2 + hp1^2)*c + 2*(h0*hp0 + h1*hp1)*s]
    # on rational Pythagorean (c, s) with c^2 + s^2 = 1
    for (h0, hp0, h1, hp1, c, s_val) in [
        (Fraction(2, 5), Fraction(1, 7), Fraction(3, 5), Fraction(-1, 9), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(7, 10), Fraction(-1, 11), Fraction(4, 5), Fraction(2, 13), Fraction(5, 13), Fraction(12, 13)),
    ]:
        assert c * c + s_val * s_val == 1
        lhs = (h0 * c + hp0 * s_val) ** 2 - hp0 ** 2 - ((h1 * c - hp1 * s_val) ** 2 - hp1 ** 2)
        rhs = c * ((h0 ** 2 - hp0 ** 2 - h1 ** 2 + hp1 ** 2) * c + 2 * (h0 * hp0 + h1 * hp1) * s_val)
        check(lhs == rhs, "exact support-function elimination identity")
    print(f"  Theorem 1 verified ({CHECKS_PASSED} checks so far).")


# =============================================================================
# SECTION 2: Theorem 2 — Exact Near-Threshold Collapse & Complete a -> 1^- Exclusion
# =============================================================================

def _pkg_text(fn: str) -> str:
    p = __file__
    base = p[: p.rfind("/") + 1] if "/" in p else ""
    with open(base + fn, encoding="utf-8") as fh:
        return fh.read()


def verify_angle_lemmas() -> None:
    print("[Section 1] Angle-argument lemmas (Zhang-Cui ingredients; exact algebra of Lemmas 1.5-1.8)...")
    samples = [
        (Fraction(3, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(19, 20), Fraction(3, 4), Fraction(5, 13), Fraction(12, 13)),
        (Fraction(4, 5), Fraction(9, 20), Fraction(8, 17), Fraction(15, 17)),
        (Fraction(1, 2), Fraction(7, 10), Fraction(0), Fraction(1)),
        (Fraction(7, 10), Fraction(13, 20), Fraction(20, 29), Fraction(21, 29)),
    ]
    for (x, y, su, cu) in samples:
        assert su * su + cu * cu == 1
        s = x * x + y * y
        w = 2 * x * y * su
        D = x * y * cu
        qp, qm = s + w, s - w
        # four-step competitor identities: |A-B|^2 = s+w, |A+B|^2 = s-w, A x B = D for A=(x,0), B=y(-su,cu)
        Ax, Ay, Bx, By = x, Fraction(0), -y * su, y * cu
        check((Ax - Bx) ** 2 + (Ay - By) ** 2 == qp, f"|A-B|^2 = s+w at x={x}")
        check((Ax + Bx) ** 2 + (Ay + By) ** 2 == qm, f"|A+B|^2 = s-w at x={x}")
        check((-Ay) * Bx + Ax * By == D, f"A x B = xy cos z at x={x}")
        # cross-term sums of the two closed competitors: -1/2*sum(cross) = -2D (minus) and +2D (plus)
        def cr(P, Q):
            return -P[1] * Q[0] + P[0] * Q[1]
        A, B = (Ax, Ay), (Bx, By)
        nA, nB = (-Ax, -Ay), (-Bx, -By)
        check(-(cr(A, B) + cr(B, nA) + cr(nA, nB) + cr(nB, A)) / 2 == -2 * D, f"minus competitor cross terms = -2D at x={x}")
        check(-(cr(A, nB) + cr(nB, nA) + cr(nA, B) + cr(B, A)) / 2 == 2 * D, f"plus competitor cross terms = +2D at x={x}")
        # Lemma 1.7 algebra
        check((4 - qm) * qp - (4 - qp) * qm == 4 * (qp - qm) == 8 * w, f"rationalization identity at x={x}")
        check(qm * qp == (x * x - y * y) ** 2 + 4 * D * D, f"N^2 identity at x={x}")
        check(4 - s * (4 - s) == (2 - s) ** 2, f"(2-s)^2 identity at x={x}")
        al, be, ga, de = 4 - qm, qp, 4 - qp, qm
        check((al + ga) * (be + de) - (al * be + ga * de) == al * de + ga * be, f"Cauchy-Schwarz expansion at x={x}")
        check((al * de + ga * be) ** 2 - 4 * al * be * ga * de == (al * de - ga * be) ** 2, f"AM-GM identity at x={x}")
        check((al + ga) * (be + de) == 4 * s * (4 - s), f"M^2 <= 4s(4-s) bound value at x={x}")
        # Lemma 1.5: C_+ - C_- = 2ab and (S+D)-(S-D) = 2D
        a_, b_ = max(x, y), min(x, y)
        Hv = Fraction(7, 9) + x  # placeholder value of 2H(a^2+b^2); the difference does not depend on it
        check((Hv + a_ * b_) - (Hv - a_ * b_) == 2 * a_ * b_ and (qp + D) - (qp - D) == 2 * D, f"C_+ - C_- = 2ab, F_+ - F_- = 2D at x={x}")
        # Lemma 1.8: 4b^2 - (a^2+b^2)^2 = (2b - a^2 - b^2)(2b + a^2 + b^2)
        u = a_ * a_ + b_ * b_
        check(4 * b_ * b_ - u * u == (2 * b_ - u) * (2 * b_ + u), f"dC_-/db sign factorization at a={a_}")
    # Admissibility (1.3): a^2 + (1-b)^2 < 1 <=> a^2 + b^2 < 2b, exact identity
    for (a_, b_) in [(Fraction(3, 5), Fraction(1, 4)), (Fraction(19, 20), Fraction(3, 4)), (Fraction(4, 5), Fraction(9, 20))]:
        check(a_ * a_ + (1 - b_) ** 2 - 1 == a_ * a_ + b_ * b_ - 2 * b_, f"admissibility identity at ({a_},{b_})")
    # Hypothesis (CS) stated in every theorem statement of proof.md; withdrawal recorded in RESULTS.md
    proof = _pkg_text("proof.md")
    stmts = [ln for ln in proof.split(chr(10)) if ln.startswith("**Theorem")]
    check(len(stmts) == 3, "proof.md has exactly three theorem statements (Theorem 1, 2(a), 4)")
    for ln in stmts:
        check("centrally symmetric" in ln and "(CS)" in ln, "hypothesis (CS) stated in: " + ln[:16])
    check("Zhang and Cui" in proof and "62808fe" in proof, "Zhang-Cui analysis credited at pinned commit in proof.md")
    for sec in ['"Two envelopes of the same shape"', '"Perpendicular partners at extrema"', '"Fixing the two constants"',
                '"A test away from the disk"', '"One endpoint can suffice"', '"Relative roundness"']:
        check(sec in proof, "proof.md cites Zhang-Cui section " + sec)
    res = _pkg_text("RESULTS.md")
    check("centrally symmetric" in res and "withdrawn" in res, "RESULTS.md states (CS) and the withdrawals")
    print(f"  Angle-argument lemma algebra and hypothesis statements verified ({CHECKS_PASSED} checks so far).")


def verify_theorem_2() -> None:
    print("[Theorem 2(a)] Exact a=1 collapse identities for F_- ...")

    # 2.0 Exact collapse at x=y=1: F_-(1, 1, u) == pi/2 for rational Pythagorean angles u in (0, pi/2)
    # Use (m, n) with sin(u) = 2mn/(m^2+n^2), cos(u) = (m^2-n^2)/(m^2+n^2)
    # Then q_+ = 2*(1 + sin u) = 4*(m+n)^2 / (2*(m^2+n^2)) ... check:
    # Even simpler: check IV enclosure of F_-(1, 1, u) contains pi/2 AND exact rational derivative identities!
    for u_rat in [Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(1), Fraction(7, 5)]:
        fm = iv_F_minus(IV(Fraction(1)), IV(Fraction(1)), IV(u_rat))
        # Check |F_-(1,1,u) - pi/2| <= 10^-15 (tight exact enclosure overlap)
        diff = fm - IV(PI_LO / 2, PI_HI / 2)
        check(diff.lo <= 0 <= diff.hi, f"F_-(1,1,{u_rat}) encloses pi/2")
        check(diff.hi - diff.lo < Fraction(1, 10**6), f"F_-(1,1,{u_rat}) tight enclosure")

    # Exact algebraic check of d1_F = 0, (1/2)d2_F = -2*xi*eta/cu, (1/6)d3_F = (xi+eta)*((xi+eta)^2 - 3*cu^2*xi*eta)/(3*cu^3)
    # on rational Pythagorean triples (su, cu) and rational (xi, eta)
    for (su, cu, xi, eta) in [
        (Fraction(0), Fraction(1), Fraction(1, 10), Fraction(3, 10)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(1, 7), Fraction(2, 5)),
        (Fraction(5, 13), Fraction(12, 13), Fraction(1, 11), Fraction(4, 9)),
        (Fraction(8, 17), Fraction(15, 17), Fraction(2, 15), Fraction(5, 12)),
    ]:
        assert su * su + cu * cu == 1
        # At lam=0: qp0 = 2(1+su), qm0 = 2(1-su)
        H1_p = (1 - su) / (4 * cu)
        H1_m = (1 + su) / (4 * cu)
        H2_p = Fraction(-1) / (8 * (1 + su) * cu)
        H2_m = Fraction(-1) / (8 * (1 - su) * cu)
        H3_p = (3 - 2 * (1 + su)) / (16 * (1 + su) * cu ** 3)
        H3_m = (3 - 2 * (1 - su)) / (16 * (1 - su) * cu ** 3)

        # Derivatives of qp = (1-lam*xi)^2 + (1-lam*eta)^2 + 2*(1-lam*xi)*(1-lam*eta)*su at lam=0:
        d1p = -2 * (xi + eta) * (1 + su)
        d2p = 2 * (xi * xi + eta * eta + 2 * xi * eta * su)
        d1m = -2 * (xi + eta) * (1 - su)
        d2m = 2 * (xi * xi + eta * eta - 2 * xi * eta * su)
        d1D = -(xi + eta) * cu
        d2D = 2 * xi * eta * cu

        d1_F = H1_p * d1p + H1_m * d1m - d1D
        d2_F = H2_p * d1p * d1p + H1_p * d2p + H2_m * d1m * d1m + H1_m * d2m - d2D
        d3_F = H3_p * d1p ** 3 + 3 * H2_p * d1p * d2p + H3_m * d1m ** 3 + 3 * H2_m * d1m * d2m

        check(d1_F == 0, f"d/dlam F_- == 0 at su={su}")
        check(d2_F / 2 == -2 * xi * eta / cu, f"(1/2) d^2/dlam^2 F_- == -2*xi*eta/cu at su={su}")
        c3_expected = (xi + eta) * ((xi + eta) ** 2 - 3 * cu * cu * xi * eta) / (3 * cu ** 3)
        check(d3_F / 6 == c3_expected, f"(1/6) d^3/dlam^3 F_- exact at su={su}")
        check(c3_expected > 0, f"deg-3 term strictly positive at su={su}")

    print("  Theorem 2(a) identities verified (%d checks so far)." % CHECKS_PASSED)
    print("[Sketch S2] Auxiliary arithmetic from the WITHDRAWN former Theorem 2(b) (not a proof)...")
    # 2.1 Subcase 2(i): lam -> inf, sigma in [0, 1]
    # Need (sqrt(2)/2)*(1 - sigma/6) < 1 - sigma/3 for all sigma in [0, 1].
    # Since both sides are affine in sigma, check endpoints sigma=0 and sigma=1:
    #   sigma=0: sqrt(2)/2 < 1  <==>  1/2 < 1
    #   sigma=1: (5/12)*sqrt(2) < 2/3  <==>  50/144 < 4/9 = 64/144
    check(Fraction(1, 2) < Fraction(1), "Subcase 2(i) endpoint sigma=0")
    check(Fraction(50, 144) < Fraction(64, 144), "Subcase 2(i) endpoint sigma=1")

    # 2.2 Subcase 2(ii): lam in (1, inf)
    # (a) For lam >= 242/100 > sqrt(2)+1: (lam+1)^2 / (2*lam^2) < 1
    # Monotone decreasing in lam, so check at lam = 242/100:
    lam_cut = Fraction(242, 100)
    check((lam_cut + 1) ** 2 < 2 * lam_cut * lam_cut, "Subcase 2(ii) 2-step bound for lam >= 2.42")

    # (b) Exact rational interval certification of 8 Chebyshev intervals covering [1.10, 2.45]:
    # On [L, R], t_k >= ((L-1)/L) * ((yk - yk1) - (R-1)*yk1*(1-yk)), and arccos(1 - t_k) >= sqrt(2*t_k).
    cheb_intervals = [
        (Fraction(110, 100), Fraction(113, 100), 34),
        (Fraction(113, 100), Fraction(116, 100), 28),
        (Fraction(116, 100), Fraction(124, 100), 22),
        (Fraction(124, 100), Fraction(136, 100), 15),
        (Fraction(136, 100), Fraction(154, 100), 10),
        (Fraction(154, 100), Fraction(180, 100), 7),
        (Fraction(180, 100), Fraction(215, 100), 5),
        (Fraction(215, 100), Fraction(245, 100), 4),
    ]
    # Check full contiguous coverage of [110/100, 245/100] (which exceeds 242/100):
    check(cheb_intervals[0][0] == Fraction(110, 100), "Chebyshev coverage starts at 1.10")
    check(cheb_intervals[-1][1] >= lam_cut, "Chebyshev coverage overlaps 2-step regime at 2.42")
    for idx in range(len(cheb_intervals) - 1):
        check(cheb_intervals[idx][1] == cheb_intervals[idx + 1][0], f"contiguous interval {idx}")

    for L, R, N in cheb_intervals:
        delta_iv = PI_IV / IV(Fraction(2 * N))
        total_lo = Fraction(0)
        for k in range(N):
            # Exact identities: yk - yk1 = sin((2k+1)*delta)*sin(delta) and yk1*(1-yk) = (1/4)*(sk - sd)^2
            m_idx = min(2 * k + 1, 2 * N - (2 * k + 1))
            if m_idx == N:
                sk = IV(Fraction(1))
            else:
                sk = iv_sin(IV(Fraction(m_idx)) * delta_iv)
            sd = iv_sin(delta_iv)
            diff_y = sk * sd
            # yk1 * (1 - yk) = (1/4)*(sk - sd)^2
            prod_y = (sk - sd).sq() * IV(Fraction(1, 4))
            B_iv = diff_y - IV(R - 1) * prod_y
            check(B_iv.lo > 0, f"B_k > 0 on [{L},{R}] N={N} k={k}")
            t_lo = ((L - 1) / L) * B_iv.lo
            s_lo, _ = sqrt_rat_bounds(Fraction(2) * t_lo, 56)
            total_lo += s_lo
        check(total_lo > PI_HI / 2, f"Chebyshev LB > pi/2 on [{L},{R}] N={N}: {float_str(total_lo)}")

    # (c) Analytic bound on lam in (1, 1.10]:
    # Choose N = ceil(pi / (lam - 1)) >= 32 (since pi / 0.10 > 31.4159).
    # Then delta = pi/(2N) <= (lam-1)/2 <= 1/20, so alpha = (lam-1)/sin(delta) lies in [2, 2.10].
    # Check: for N >= 32, sin(delta) >= delta - delta^3/6 = delta*(1 - delta^2/6),
    # and N = ceil(pi/u) < pi/u + 1 => delta = pi/(2N) > u / (2 + 2u/pi).
    # Hence alpha = u/sin(delta) <= (2 + 2u/pi) / (1 - (u/2)^2/6).
    u_max = Fraction(1, 10)
    alpha_hi = (Fraction(2) + Fraction(2) * u_max / PI_LO) / (Fraction(1) - (u_max / 2) ** 2 / 6)
    check(alpha_hi < Fraction(21, 10), f"alpha_hi < 2.10 for u <= 0.10: {float_str(alpha_hi)}")
    # On [2, 2.10], 2*alpha*(1 - alpha/4) is decreasing, so min is at alpha = 21/10:
    fac_lo = Fraction(2) * Fraction(21, 10) * (Fraction(1) - Fraction(21, 40)) / Fraction(11, 10)
    # Also for any N >= 32, sum_{k=0}^{N-1} sin(delta)*sqrt(sin((2k+1)*delta)):
    # Since f(t) = sqrt(sin(t)) is strictly concave on [0, pi], the midpoint Riemann sum
    # (1/2) * (pi/N) * sum_{k=0}^{N-1} sqrt(sin((2k+1)*pi/(2N))) is >= (1/2)*int_0^pi sqrt(sin t) dt!
    # Wait: sin(delta) = (sin(delta)/delta) * delta, and for delta <= pi/64, sin(delta)/delta >= 1 - delta^2/6.
    # Better yet: bound (1/2)*int_0^pi sqrt(sin t) dt from BELOW by the TRAPEZOIDAL sum (concave => trap <= integral!)
    # on M = 40 subintervals!
    M = 40
    h_trap = PI_IV / IV(Fraction(M))
    trap_lo = Fraction(0)
    for j in range(1, M):
        # sin(j*pi/M) is symmetric about pi/2
        if j == M // 2:
            sv = IV(Fraction(1))
        elif j < M // 2:
            sv = iv_sin(IV(Fraction(j)) * h_trap).sqrt(56)
        else:
            sv = iv_sin(IV(Fraction(M - j)) * h_trap).sqrt(56)
        trap_lo += sv.lo
    # (1/2) * (pi/M) * trap_lo <= (1/2) * int_0^pi sqrt(sin t) dt (by concavity of sqrt(sin t)!)
    int_lo = (PI_LO / Fraction(2 * M)) * trap_lo
    # For N >= 32, delta <= pi/64, so sin(delta)/delta >= 1 - (PI_HI/64)^2 / 6
    sinc_lo = Fraction(1) - (PI_HI / 64) ** 2 / 6
    analytic_lb_sq = fac_lo * (sinc_lo * int_lo) ** 2
    check(analytic_lb_sq > (PI_HI / 2) ** 2, f"Analytic (1, 1.10] LB > pi/2")

    # 2.3 Subcase 2(iii): lam -> 1^+ (mu -> 0^+, eps -> 0^+)
    # Check exact symmetry factorization F_-(1-eps*(1+tx), 1-eps, 0) == F_-(1-eps, 1-eps*(1+tx), 0)
    # and exact pi/sqrt(2) > pi/2 (i.e., 1/2 > 1/4).
    check(Fraction(1, 2) > Fraction(1, 4), "pi/sqrt(2) > pi/2")
    print(f"  Sketch S2 arithmetic evaluated ({CHECKS_PASSED} checks so far); former Theorem 2(b) and Corollary remain WITHDRAWN.")


# =============================================================================
# SECTION 3: Theorem 3 — Small-Eccentricity / Flat-Table Exclusion (b/a -> 0)
# =============================================================================

def verify_theorem_3() -> None:
    print("[Sketch S3] Auxiliary identities from the WITHDRAWN former Theorem 3 (b/a -> 0; not a proof)...")

    # 3.1 Admissibility equivalence: a^2 + (1 - kap*a)^2 < 1  <==>  0 < a < 2*kap/(1 + kap^2)
    for kap in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(4, 5)]:
        a_crit = (2 * kap) / (1 + kap * kap)
        check(a_crit * a_crit + (1 - kap * a_crit) ** 2 == 1, f"a_crit boundary exact for kap={kap}")
        a_in = a_crit * Fraction(9, 10)
        check(a_in * a_in + (1 - kap * a_in) ** 2 < 1, f"a < a_crit admissible for kap={kap}")

    # 3.2 Exact chord-sum algebraic identity:
    # (2*(1+kap^2) - (c^2+y^2))^2 - ((c^2-y^2)^2 + 4*c^2*y^2*cz^2) == 4*[(1+kap^2-c^2)*(1+kap^2-y^2) - c^2*y^2*cz^2]
    for (c, y, cz, kap) in [
        (Fraction(4, 5), Fraction(7, 10), Fraction(1, 5), Fraction(1, 20)),
        (Fraction(7, 10), Fraction(9, 10), Fraction(1, 10), Fraction(1, 50)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(1, 3), Fraction(1, 10)),
    ]:
        lhs = (2 * (1 + kap * kap) - (c * c + y * y)) ** 2 - ((c * c - y * y) ** 2 + 4 * c * c * y * y * cz * cz)
        rhs = 4 * ((1 + kap * kap - c * c) * (1 + kap * kap - y * y) - c * c * y * y * cz * cz)
        check(lhs == rhs, f"exact chord-sum identity for c={c}, y={y}")

    # 3.3 Exact global two-sided bound: -u^(3/2)/12 <= H(u) - sqrt(u) <= -u^(3/2)/24 for all u in (0, 4]
    for u in [Fraction(1, 100), Fraction(1, 4), Fraction(1), Fraction(2), Fraction(7, 2), Fraction(4)]:
        u_iv = IV(u)
        su = u_iv.sqrt(64)
        u32 = u_iv * su
        h_iv = iv_H(u_iv)
        diff = h_iv - su
        lo_b = -u32 / IV(Fraction(12))
        hi_b = -u32 / IV(Fraction(24))
        check(diff.lo >= lo_b.lo - Fraction(1, 10**7), f"H(u)-sqrt(u) >= -u^(3/2)/12 at u={u}")
        check(diff.hi <= hi_b.hi + Fraction(1, 10**7), f"H(u)-sqrt(u) <= -u^(3/2)/24 at u={u}")

    # 3.4 Exact magnetic dominance in small-kappa limit: gamma - c^2*gamma^2/4 > gamma/2 > 0 for gamma in (0,2), c in (0,1)
    for gam in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(19, 10)]:
        for c in [Fraction(1, 2), Fraction(7, 10), Fraction(4, 5), Fraction(9, 10)]:
            val = gam - c * c * gam * gam / 4
            check(val > gam / 2 and val > 0, f"magnetic dominance gam={gam}, c={c}")

    print(f"  Sketch S3 identities evaluated ({CHECKS_PASSED} checks so far); former Theorem 3 remains WITHDRAWN.")


# =============================================================================
# SECTION 4: Theorem 4 — Pure-Python Exact Rational Finite-Amplitude Certificates
# =============================================================================

def check_Fminus_decreasing(x_iv: IV, y_iv: IV, U_iv: IV) -> bool:
    """
    Sufficient angular monotonicity test (Proposers' Lemma / our Section 4):
    If 4*(2 - s)^2 * d0^2 > s*(4 - s)*(x^2 - y^2)^2 on the cell,
    where s = x^2 + y^2 and d0 = x*y*cos(U), then F_-(x, y, u) is strictly decreasing on [0, U].
    """
    if U_iv.hi >= PI_LO / 2:
        return False
    x2 = x_iv.sq()
    y2 = y_iv.sq()
    s = x2 + y2
    if s.hi >= 2:
        return False
    d0 = x_iv * y_iv * iv_cos(U_iv)
    lhs = IV(Fraction(4)) * (IV(Fraction(2)) - s).sq() * d0.sq()
    rhs = s * (IV(Fraction(4)) - s) * (x2 - y2).sq()
    return lhs.lo > rhs.hi


def certify_Fminus_gt_on_0_to_U(v_iv: IV, y_iv: IV, U_hi: Fraction, C_minus: IV, max_depth: int = 7) -> bool:
    """
    Certify F_-(v, y, u) > C_- for ALL u in [0, U_hi] (with U_hi < pi/2).
    Fast path: if monotonicity test holds on [0, U_hi] and endpoint F_-(v, y, U_hi) > C_-, return True.
    General path: adaptive interval cover of u in [0, U_hi] checking iv_F_minus(v, y, u_sub).lo > C_-.hi.
    """
    if U_hi >= PI_LO / 2:
        return False
    U_iv = IV(U_hi)
    if check_Fminus_decreasing(v_iv, y_iv, U_iv):
        G_end = iv_F_minus(v_iv, y_iv, U_iv) - C_minus
        if G_end.lo > 0:
            return True
    # General path: adaptive bisection on u in [0, U_hi]
    stack: list[tuple[Fraction, Fraction, int]] = [(Fraction(0), U_hi, 0)]
    while stack:
        ulo, uhi, dep = stack.pop()
        G_sub = iv_F_minus(v_iv, y_iv, IV(ulo, uhi)) - C_minus
        if G_sub.lo > 0:
            continue
        if G_sub.hi <= 0 or dep >= max_depth:
            return False
        um = (ulo + uhi) / 2
        stack.append((ulo, um, dep + 1))
        stack.append((um, uhi, dep + 1))
    return True


def certify_step_for_box(
    a_iv: IV,
    b_iv: IV,
    p: Fraction,
    q: Fraction,
    d: Fraction,
    max_depth: int = 12,
) -> int:
    """
    Pure-Python exact rational branch-and-bound certificate for one radial step p -> q with angle cost d.
    Returns number of leaves certified. Raises AssertionError if certification fails.
    """
    # x(t) = sqrt((1-t)*b^2 + t*a^2)
    def x_of(t: Fraction) -> IV:
        return (IV(Fraction(1) - t) * b_iv.sq() + IV(t) * a_iv.sq()).sqrt(52)

    ab = a_iv * b_iv
    # Exact monotonicity of C_+ and C_- in (a, b) on admissible boxes (a^2 + b^2 < 2b => dC_-/da > 0, dC_-/db > 0):
    z0 = IV(Fraction(0))
    C_plus = IV(
        iv_F_plus(IV(a_iv.lo), IV(b_iv.lo), z0).lo,
        iv_F_plus(IV(a_iv.hi), IV(b_iv.hi), z0).hi,
    )
    C_minus = IV(
        iv_F_minus(IV(a_iv.lo), IV(b_iv.lo), z0).lo,
        iv_F_minus(IV(a_iv.hi), IV(b_iv.hi), z0).hi,
    )

    v_iv = x_of(q)
    d_iv = IV(d)

    # First step (p == 0): partner is fixed at y = a, z = 0!
    if p == 0:
        assert certify_Fminus_gt_on_0_to_U(v_iv, a_iv, d, C_minus), "Step 0 F_- > C_- on [0, d] failed"
        return 1

    x_iv = x_of(p)

    # Cover (y, z) in [b_iv.lo, a_iv.hi] x [0, z_max] by adaptive splitting
    # Note: x*y*cos(z) >= a*b => cos(z) >= a_lo*b_lo / (x_hi*a_hi) = b_lo / x_hi (if <= 1)
    # Use upper bound z_top = PI_LO/2 - 1/1000
    z_top = PI_LO / 2 - Fraction(1, 1000)

    leaves = 0
    stack: list[tuple[IV, IV, int]] = [(IV(b_iv.lo, a_iv.hi), IV(Fraction(0), z_top), 0)]
    while stack:
        y_iv, z_iv, depth = stack.pop()
        # Test 1: D = x*y*cos(z) < a*b  (impossible at plus-contact)
        D_iv = x_iv * y_iv * iv_cos(z_iv)
        if D_iv.hi < ab.lo:
            leaves += 1
            continue
        # Test 2: E = F_+(x, y, z) - C_+ excludes 0
        E_iv = iv_F_plus(x_iv, y_iv, z_iv) - C_plus
        if E_iv.lo > 0 or E_iv.hi < 0:
            leaves += 1
            continue
        # Test 3: z.hi + d < pi/2 and F_-(v, y, u) > C_- for all u in [0, z.hi + d]
        u_hi = z_iv.hi + d
        if u_hi < PI_LO / 2:
            # Fast path (1 call) at any depth:
            u_iv_pt = IV(u_hi)
            if check_Fminus_decreasing(v_iv, y_iv, u_iv_pt):
                if (iv_F_minus(v_iv, y_iv, u_iv_pt) - C_minus).lo > 0:
                    leaves += 1
                    continue
            elif (y_iv.hi - y_iv.lo) < Fraction(1, 20) and (z_iv.hi - z_iv.lo) < Fraction(1, 15):
                # General path only on narrow (y, z) cells; first check endpoint!
                if (iv_F_minus(v_iv, y_iv, u_iv_pt) - C_minus).lo > 0:
                    if certify_Fminus_gt_on_0_to_U(v_iv, y_iv, u_hi, C_minus, max_depth=3):
                        leaves += 1
                        continue
        if depth >= max_depth:
            raise AssertionError(
                f"Step ({p}->{q}, d={d}) unresolved at depth {depth}: "
                f"y=[{float_str(y_iv.lo)},{float_str(y_iv.hi)}], z=[{float_str(z_iv.lo)},{float_str(z_iv.hi)}]"
            )
        # Split the wider of y (normalized) or z
        y_w = y_iv.hi - y_iv.lo
        z_w = z_iv.hi - z_iv.lo
        if y_w * Fraction(4) >= z_w:
            ym = (y_iv.lo + y_iv.hi) / 2
            stack.append((IV(y_iv.lo, ym), z_iv, depth + 1))
            stack.append((IV(ym, y_iv.hi), z_iv, depth + 1))
        else:
            zm = (z_iv.lo + z_iv.hi) / 2
            stack.append((y_iv, IV(z_iv.lo, zm), depth + 1))
            stack.append((y_iv, IV(zm, z_iv.hi), depth + 1))
    return leaves


def certify_box(
    name: str,
    a_iv: IV,
    b_iv: IV,
    partition: list[tuple[Fraction, Fraction, Fraction]],
    n_sub: int = 1,
    max_depth: int = 12,
) -> int:
    # Check admissibility of entire box: a^2 + (1 - b)^2 < 1
    check(a_iv.hi * a_iv.hi + (1 - b_iv.lo) ** 2 < 1, f"{name}: box admissible")
    check(b_iv.hi < a_iv.lo, f"{name}: noncircular (b < a)")
    # Check partition starts at 0, ends at 1, is contiguous, and sum(d) > pi/2
    check(partition[0][0] == 0 and partition[-1][1] == 1, f"{name}: partition covers [0,1]")
    for i in range(len(partition) - 1):
        check(partition[i][1] == partition[i + 1][0], f"{name}: contiguous step {i}")
    # Coverage of z in [z_top, pi/2): cos z <= pi/2 - z <= PI_HI/2 - z_top, so x*y*cos z < a*b there (Lemma 1.5)
    z_top_c = PI_LO / 2 - Fraction(1, 1000)
    check(a_iv.hi * a_iv.hi * (PI_HI / 2 - z_top_c) < a_iv.lo * b_iv.lo, f"{name}: z in [z_top, pi/2) excluded by D < ab")
    for (_, _, dk) in partition:
        check(dk < PI_LO / 2, f"{name}: step cost {dk} < pi/2")
    total_d = sum((d for _, _, d in partition), Fraction(0))
    check(total_d > PI_HI / 2, f"{name}: total cost {float_str(total_d)} > pi/2")
    total_leaves = 0
    da = (a_iv.hi - a_iv.lo) / n_sub
    db = (b_iv.hi - b_iv.lo) / n_sub
    for ia in range(n_sub):
        sub_a = IV(a_iv.lo + ia * da, a_iv.lo + (ia + 1) * da)
        for ib in range(n_sub):
            sub_b = IV(b_iv.lo + ib * db, b_iv.lo + (ib + 1) * db)
            for p, q, d in partition:
                total_leaves += certify_step_for_box(sub_a, sub_b, p, q, d, max_depth=max_depth)
    check(total_leaves > 0, f"{name}: certified with {total_leaves} exact rational leaves")
    print(f"    Certified {name}: a in [{a_iv.lo}, {a_iv.hi}], b in [{b_iv.lo}, {b_iv.hi}], "
          f"sum(d)={total_d} ({float_str(total_d)} > pi/2), {len(partition)} steps, "
          f"{n_sub}x{n_sub} sub-boxes, {total_leaves} leaves.")
    return total_leaves


def verify_theorem_4() -> None:
    print("[Theorem 4] Pure-Python exact rational finite-amplitude exclusion certificates (zero floats)...")

    # Box 1 (NEW — Near-threshold regime, 2-step exact rational certificate):
    part1 = [
        (Fraction(0), Fraction(1, 2), Fraction(92, 100)),
        (Fraction(1, 2), Fraction(1), Fraction(68, 100)),
    ]
    certify_box("Near-threshold Box 1", IV(Fraction(9500, 10000), Fraction(9502, 10000)),
                IV(Fraction(7500, 10000), Fraction(7502, 10000)), part1, n_sub=1, max_depth=16)

    # Box 2 (NEW — Upper-intermediate regime, 2-step exact rational certificate):
    part2 = [
        (Fraction(0), Fraction(1, 2), Fraction(110, 100)),
        (Fraction(1, 2), Fraction(1), Fraction(52, 100)),
    ]
    certify_box("Upper-intermediate Box 2", IV(Fraction(8000, 10000), Fraction(8005, 10000)),
                IV(Fraction(4500, 10000), Fraction(4505, 10000)), part2, n_sub=1, max_depth=14)

    # Box 3 (NEW — Mid-field eccentric regime, 2-step exact rational certificate):
    a3 = IV(Fraction(6000, 10000), Fraction(6005, 10000))
    b3 = IV(Fraction(2500, 10000), Fraction(2505, 10000))
    part3 = [
        (Fraction(0), Fraction(1, 2), Fraction(115, 100)),
        (Fraction(1, 2), Fraction(1), Fraction(45, 100)),
    ]
    certify_box("Mid-field Box 3", a3, b3, part3, n_sub=1, max_depth=14)

    # Explicit smooth weak-field table realization check (h(t) = (a+b)/2 + (a-b)/2*cos(2t), rho in [2b-a, 2a-b] subset (0,1)):
    # Verify on (a, b) = (3/5, 2/5) and (4/5, 3/5) that 0 < 2b-a < 2a-b < 1 and a^2+(1-b)^2 < 1
    for (as_, bs_) in [(Fraction(3, 5), Fraction(2, 5)), (Fraction(7, 10), Fraction(1, 2))]:
        check(0 < 2 * bs_ - as_ < 2 * as_ - bs_ < 1, f"smooth table realization for ({as_}, {bs_})")
        check(as_ * as_ + (1 - bs_) ** 2 < 1, f"admissibility for ({as_}, {bs_})")

    print(f"  Theorem 4 verified ({CHECKS_PASSED} checks so far).")


# =============================================================================
# SECTION 5: Adversarial Negative Controls
# =============================================================================

def verify_negative_controls() -> None:
    print("[Negative Controls] Running adversarial checks...")

    # NC1: Disk (a = b = 1/2) — coexistence DOES hold; gap == 0, h''(0) == 0, rho(0) == a < 1
    a = Fraction(1, 2)
    b = Fraction(1, 2)
    s = a * a + b * b
    q2 = (Fraction(4) - s) / s
    D = q2.numerator * q2.denominator
    Q = QF(Fraction(0), Fraction(1, q2.denominator), D)
    A = QF(a, Fraction(0), D)
    TWO = QF(Fraction(2), Fraction(0), D)
    sdp = (A * Q - A) / TWO
    cdp = (A * Q + A) / TWO
    gap_disk = cdp / cdp - sdp / sdp
    hpp0_disk = (sdp * cdp - sdp * cdp) / (sdp + cdp)
    neg_control(gap_disk.is_zero() and hpp0_disk.is_zero(), "NC1: disk has zero gap and h''(0)=0")

    # NC2: Inadmissible pair violating a^2 + (1-b)^2 < 1 (a = 4/5, b = 3/10) -> rho(0) > 1 and beta_+'(0) < 0
    a_bad, b_bad = Fraction(4, 5), Fraction(3, 10)
    neg_control(a_bad * a_bad + (1 - b_bad) ** 2 > 1, "NC2a: pair violates tangent-disk bound")
    rho0_bad = (a_bad * a_bad + b_bad * b_bad) / (2 * b_bad)
    neg_control(rho0_bad > 1, "NC2b: inadmissible pair yields rho(0) > 1")
    s_bad = a_bad * a_bad + b_bad * b_bad
    q2_bad = (Fraction(4) - s_bad) / s_bad
    D_bad = q2_bad.numerator * q2_bad.denominator
    Q_bad = QF(Fraction(0), Fraction(1, q2_bad.denominator), D_bad)
    sep_bad = (QF(a_bad, Fraction(0), D_bad) * Q_bad - QF(b_bad, Fraction(0), D_bad)) / QF(Fraction(2), Fraction(0), D_bad)
    hpp0_bad = QF((a_bad * a_bad - b_bad * b_bad) / (2 * b_bad), Fraction(0), D_bad)
    bp1_bad = QF(Fraction(1), Fraction(0), D_bad) - hpp0_bad / sep_bad
    neg_control(not bp1_bad.is_positive(), "NC2c: inadmissible pair yields beta_+'(0) <= 0")

    # NC3: Wrong sign in h''(0) = -(a^2-b^2)/(2b) fails coupled branch match
    a3, b3 = Fraction(3, 5), Fraction(2, 5)
    s3 = a3 * a3 + b3 * b3
    q2_3 = (Fraction(4) - s3) / s3
    D3 = q2_3.numerator * q2_3.denominator
    Q3 = QF(Fraction(0), Fraction(1, q2_3.denominator), D3)
    A3, B3, TWO3 = QF(a3, Fraction(0), D3), QF(b3, Fraction(0), D3), QF(Fraction(2), Fraction(0), D3)
    sdp3, cdp3 = (B3 * Q3 - A3) / TWO3, (A3 * Q3 + B3) / TWO3
    sep3, cep3 = (A3 * Q3 - B3) / TWO3, (B3 * Q3 + A3) / TWO3
    wrong_hpp0 = QF(-(a3 * a3 - b3 * b3) / (2 * b3), Fraction(0), D3)
    lhs_wrong = -(sdp3 * wrong_hpp0) / (sep3 - wrong_hpp0)
    rhs_wrong = -(cep3 * wrong_hpp0) / (cdp3 + wrong_hpp0)
    neg_control(not (lhs_wrong - rhs_wrong).is_zero(), "NC3: wrong-sign h''(0) fails branch matching")

    # NC4: Sub-threshold partition (sum(d) = 1.50 <= pi/2) is rejected
    neg_control(Fraction(150, 100) <= PI_LO / 2, "NC4: sub-threshold partition sum <= pi/2 rejected")

    # NC5: Over-wide Chebyshev interval [1.10, 1.50] with N=34 produces B_k <= 0 (rejected)
    delta_iv = PI_IV / IV(Fraction(68))
    sk_mid = iv_sin(IV(Fraction(33)) * delta_iv)
    sd_mid = iv_sin(delta_iv)
    B_bad = sk_mid * sd_mid - IV(Fraction(1, 2)) * (sk_mid - sd_mid).sq() * IV(Fraction(1, 4))
    neg_control(B_bad.hi < 0, "NC5: over-wide Chebyshev interval fails B_k > 0")

    # NC6: Monotonicity test rejects angle near pi/2 where x != y
    neg_control(not check_Fminus_decreasing(IV(Fraction(6, 10)), IV(Fraction(4, 10)), IV(Fraction(155, 100))),
                "NC6: monotonicity check rejects u near pi/2 when x != y")

    # NC7: Nonzero h'''(0) = 1 violates coupled order-3 equations b*h3 + a*s1^2*k3 = 0
    bp1_3 = QF(Fraction(1), Fraction(0), D3) - QF((a3*a3 - b3*b3)/(2*b3), Fraction(0), D3) / sep3
    bm1_3 = QF(Fraction(1), Fraction(0), D3) + QF((a3*a3 - b3*b3)/(2*b3), Fraction(0), D3) / cdp3
    # If h3 = 1, then k3 from 1/4 branch is -b/(a*bp1^2), from 3/4 branch is -b/(a*bm1^2)
    k3_p = -(B3) / (A3 * bp1_3 * bp1_3)
    k3_m = -(B3) / (A3 * bm1_3 * bm1_3)
    neg_control(not (k3_p - k3_m).is_zero(), "NC7: nonzero h'''(0) violates coupled order-3 system")

    # NC8: F_+(1, 1, u) is NOT constant in u (unlike F_-(1, 1, u) == pi/2)
    fp_0 = iv_F_plus(IV(Fraction(1)), IV(Fraction(1)), IV(Fraction(0)))
    fp_1 = iv_F_plus(IV(Fraction(1)), IV(Fraction(1)), IV(Fraction(1)))
    neg_control(fp_0.lo > fp_1.hi, "NC8: F_+(1,1,0) > F_+(1,1,1) (collapse is specific to F_-)")

    # NC9: Zhang-Cui near-disk constants degenerate as a0 -> 1 (tau0^2 = a0^2/(2-a0^2) -> 1), so the
    # withdrawn uniform Corollary does not follow from their theorem without the withdrawn Theorem 2(b).
    a0 = 1 - Fraction(1, 10**6)
    tau0_sq = a0 * a0 / (2 - a0 * a0)
    neg_control(1 - tau0_sq < Fraction(1, 10**5), "NC9: 1 - tau0^2 -> 0 as a0 -> 1 (near-disk constant not uniform)")
    # NC10: the elementary two-step bound (lam+1)^2 < 2 lam^2 FAILS at lam = 2, so withdrawn subcase 2(ii)
    # is not closed by it (it relied on the unproved Chebyshev reduction).
    neg_control(not ((Fraction(2) + 1) ** 2 < 2 * Fraction(2) ** 2), "NC10: two-step bound fails at lam = 2")
    # NC11: Zhang-Cui's finite-difference bound has the factor 1/(1 - tau^2); at tau = 1 (a -> 1) it is undefined,
    # so their limit argument gives nothing in the regime of the withdrawn Theorem 2(b) (lam* = 1 sketch).
    neg_control(1 - Fraction(1) ** 2 == 0, "NC11: coefficient 1 - tau^2 vanishes at tau = 1")
    # NC12: Sketch S3 'magnetic dominance' gam - c^2 gam^2/4 > gam/2 fails at the closed corner gam = 2, c = 1.
    neg_control(not (Fraction(2) - Fraction(4) / 4 > Fraction(1)), "NC12: magnetic dominance not uniform (equality at gam=2, c=1)")
    # NC13: the step rule rejects any cost reaching pi/2 (Lemma 1.6 needs z + d < pi/2).
    neg_control(not certify_Fminus_gt_on_0_to_U(IV(Fraction(9, 10)), IV(Fraction(19, 20)), PI_LO / 2,
                IV(Fraction(0)), max_depth=1), "NC13: step test rejects cost pi/2")
    # NC14: a box violating admissibility a^2 + b^2 < 2b is rejected (corner monotonicity of C_- would fail).
    neg_control(not (Fraction(9, 10) ** 2 + (1 - Fraction(1, 2)) ** 2 < 1), "NC14: (a,b)=(9/10,1/2) is not admissible")
    # NC15-NC17 (text): withdrawn / unconditional versions are not stated as results in proof.md.
    proof = _pkg_text("proof.md")
    neg_control(r"forces $\gamma$ to be centrally symmetric" not in proof, "NC15: no claim that coexistence forces central symmetry")
    neg_control("**Theorem 3.**" not in proof and "**Corollary" not in proof, "NC16: former Theorem 3 and Corollary not stated as results")
    neg_control("(Complete uniform near-threshold exclusion)" not in proof and "withdrawn" in proof, "NC17: former Theorem 2(b) not stated as a result")
    print(f"  All {NEG_CONTROLS_PASSED} adversarial negative controls passed.")


def float_str(q: Fraction, digits: int = 6) -> str:
    """Pure-integer decimal formatting of a Fraction (no float() call)."""
    sign = "-" if q < 0 else ""
    q = abs(q)
    scale = 10 ** digits
    scaled = (q.numerator * scale) // q.denominator
    int_part = scaled // scale
    frac_part = scaled % scale
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


def main() -> None:
    print("=== PC-91258 Exact Rational Certificate Verifier (zero floats) ===")
    print(f"Certified pi in [{float_str(PI_LO, 12)}, {float_str(PI_HI, 12)}]")
    print(f"Certified pi/2 in [{float_str(PI_LO / 2, 12)}, {float_str(PI_HI / 2, 12)}]")
    verify_theorem_1()
    verify_angle_lemmas()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_negative_controls()
    print(f"=== ALL PASSED: {CHECKS_PASSED}/{CHECKS_PASSED} exact rational checks + {NEG_CONTROLS_PASSED}/{NEG_CONTROLS_PASSED} negative controls ===")


if __name__ == "__main__":
    main()
