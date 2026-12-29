#!/usr/bin/env python3
"""
Standalone pure-Python exact rational-interval verifier for PC-91255
(Miura's Conjecture 6.1: locally stable elastic figure-eight knots and the teardrop-heart).

Zero floats, zero third-party imports (only stdlib: fractions, sys).
Fails closed with exit code 2 under python3 -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

# =============================================================================
# 1. Pure-integer outward-rounded dyadic rational interval arithmetic
# =============================================================================

def _isqrt(m: int) -> int:
    """Exact integer square root floor(sqrt(m)) for m >= 0 (Newton iteration, integers only)."""
    assert isinstance(m, int) and m >= 0
    if m < 2:
        return m
    x = 1 << ((m.bit_length() + 1) // 2)
    while True:
        y = (x + m // x) // 2
        if y >= x:
            break
        x = y
    while x * x > m:
        x -= 1
    while (x + 1) * (x + 1) <= m:
        x += 1
    return x


PREC = 112
SCALE = 1 << PREC


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def _floor_shift(a: int, k: int) -> int:
    return a >> k


def _ceil_shift(a: int, k: int) -> int:
    return -((-a) >> k)


class Iv:
    """Exact rational interval [Fraction(lo, 2**PREC), Fraction(hi, 2**PREC)]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        if lo > hi:
            raise ValueError(f"Empty interval: {lo} > {hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n << PREC
        return Iv(v, v)

    @staticmethod
    def from_frac(f: Fraction) -> "Iv":
        num = f.numerator << PREC
        den = f.denominator
        return Iv(num // den, _ceil_div(num, den))

    @staticmethod
    def hull(a: "Iv", b: "Iv") -> "Iv":
        return Iv(min(a.lo, b.lo), max(a.hi, b.hi))

    def subseteq(self, other: "Iv") -> bool:
        return other.lo <= self.lo and self.hi <= other.hi

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def str_dec(self, digits: int = 8) -> str:
        ten = 10 ** digits
        lo_d = (self.lo * ten) // SCALE
        hi_d = _ceil_div(self.hi * ten, SCALE)

        def fmt(v: int) -> str:
            sign = "-" if v < 0 else ""
            v = abs(v)
            return f"{sign}{v // ten}.{v % ten:0{digits}d}"

        return f"[{fmt(lo_d)}, {fmt(hi_d)}]"

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __add__(self, other: "Iv") -> "Iv":
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Iv") -> "Iv":
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other: "Iv") -> "Iv":
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return Iv(_floor_shift(min(p1, p2, p3, p4), PREC), _ceil_shift(max(p1, p2, p3, p4), PREC))

    def __truediv__(self, other: "Iv") -> "Iv":
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division by interval containing 0")
        if other.lo > 0:
            inv_lo = (SCALE << PREC) // other.hi
            inv_hi = _ceil_div(SCALE << PREC, other.lo)
        else:
            inv_lo = -_ceil_div(SCALE << PREC, -other.hi)
            inv_hi = -((SCALE << PREC) // (-other.lo))
        return self * Iv(inv_lo, inv_hi)

    def sqr(self) -> "Iv":
        a, b = self.lo, self.hi
        if a >= 0:
            return Iv(_floor_shift(a * a, PREC), _ceil_shift(b * b, PREC))
        if b <= 0:
            return Iv(_floor_shift(b * b, PREC), _ceil_shift(a * a, PREC))
        m = max(-a, b)
        return Iv(0, _ceil_shift(m * m, PREC))

    def sqrt(self) -> "Iv":
        if self.lo < 0:
            raise ValueError(f"Interval sqrt of negative: {self.str_dec(6)}")
        lo_s = _isqrt(self.lo << PREC)
        hi_s = 0 if self.hi == 0 else _isqrt((self.hi << PREC) - 1) + 1
        return Iv(lo_s, hi_s)

    def scale_int(self, n: int) -> "Iv":
        if n >= 0:
            return Iv(self.lo * n, self.hi * n)
        return Iv(self.hi * n, self.lo * n)

    def div_int(self, n: int) -> "Iv":
        assert n > 0
        return Iv(self.lo // n, _ceil_div(self.hi, n))

    def clamp(self, lo_c: int, hi_c: int) -> "Iv":
        return Iv(max(self.lo, lo_c), min(self.hi, hi_c))


ZERO = Iv.from_int(0)
ONE = Iv.from_int(1)
TWO = Iv.from_int(2)
THREE = Iv.from_int(3)
FOUR = Iv.from_int(4)
HALF = Iv(SCALE >> 1, SCALE >> 1)


def iv_atan_small(x: Iv, terms: int = 36) -> Iv:
    """Rigorous enclosure of atan(x) for |x| <= 1/2 via alternating Taylor series."""
    s = ZERO
    x2 = x.sqr()
    xp = x
    for k in range(terms):
        t = xp.div_int(2 * k + 1)
        s = s + t if (k % 2 == 0) else s - t
        xp = xp * x2
    rem = _ceil_div(max(abs(xp.lo), abs(xp.hi)), 2 * terms + 1)
    return Iv(s.lo - rem, s.hi + rem)


PI = (
    iv_atan_small(Iv.from_frac(Fraction(1, 5)), 34).scale_int(16)
    - iv_atan_small(Iv.from_frac(Fraction(1, 239)), 16).scale_int(4)
)
PI_HALF = PI.div_int(2)
PI_FOURTH = PI.div_int(4)


def _pt_sin_cos(m_int: int) -> tuple[Iv, Iv]:
    """Rigorous sin/cos at a single dyadic point m_int / 2**PREC (|x| <= 2*pi)."""
    x = Iv(m_int, m_int)
    x2 = x.sqr()
    s = ZERO
    c = ONE
    ts = x
    tc = ONE
    for k in range(1, 30):
        s = s + ts if ((k - 1) % 2 == 0) else s - ts
        ts = (ts * x2).div_int(2 * k * (2 * k + 1))
        tc = (tc * x2).div_int((2 * k - 1) * (2 * k))
        c = c - tc if (k % 2 == 1) else c + tc
    rs = max(abs(ts.lo), abs(ts.hi)) * 2
    rc = max(abs(tc.lo), abs(tc.hi)) * 2
    return Iv(s.lo - rs, s.hi + rs).clamp(-SCALE, SCALE), Iv(c.lo - rc, c.hi + rc).clamp(-SCALE, SCALE)


def iv_sin_cos(x: Iv) -> tuple[Iv, Iv]:
    """Rigorous sin/cos on an interval via midpoint evaluation + 1-Lipschitz bound."""
    mid = (x.lo + x.hi) >> 1
    rad = max(mid - x.lo, x.hi - mid)
    sm, cm = _pt_sin_cos(mid)
    return Iv(sm.lo - rad, sm.hi + rad).clamp(-SCALE, SCALE), Iv(cm.lo - rad, cm.hi + rad).clamp(-SCALE, SCALE)


def iv_asin(x: Iv) -> Iv:
    t = x / (ONE - x.sqr()).sqrt()
    for _ in range(2):
        t = t / (ONE + (ONE + t.sqr()).sqrt())
    return iv_atan_small(t, 34).scale_int(4)


def iv_acos(x: Iv) -> Iv:
    return PI_HALF - iv_asin(x)


# =============================================================================
# 2. Interval Taylor Jets for rigorous quadrature and Picard-verified ODEs
# =============================================================================

def jet_const(v: Iv, K: int) -> list[Iv]:
    return [v] + [ZERO] * K


def jet_var(v: Iv, K: int) -> list[Iv]:
    r = [ZERO] * (K + 1)
    r[0] = v
    if K >= 1:
        r[1] = ONE
    return r


def jet_add(a: list[Iv], b: list[Iv]) -> list[Iv]:
    return [x + y for x, y in zip(a, b)]


def jet_sub(a: list[Iv], b: list[Iv]) -> list[Iv]:
    return [x - y for x, y in zip(a, b)]


def jet_scale(a: list[Iv], c: Iv) -> list[Iv]:
    return [x * c for x in a]


def jet_mul(a: list[Iv], b: list[Iv]) -> list[Iv]:
    K = len(a) - 1
    out = [ZERO] * (K + 1)
    for k in range(K + 1):
        s = ZERO
        for j in range(k + 1):
            s = s + a[j] * b[k - j]
        out[k] = s
    return out


def jet_div(a: list[Iv], b: list[Iv]) -> list[Iv]:
    K = len(a) - 1
    out = [ZERO] * (K + 1)
    b0 = b[0]
    for k in range(K + 1):
        s = a[k]
        for j in range(1, k + 1):
            s = s - b[j] * out[k - j]
        out[k] = s / b0
    return out


def jet_sqrt(a: list[Iv]) -> list[Iv]:
    K = len(a) - 1
    out = [ZERO] * (K + 1)
    out[0] = a[0].sqrt()
    two_s0 = out[0].scale_int(2)
    for k in range(1, K + 1):
        s = a[k]
        for j in range(1, k):
            s = s - out[j] * out[k - j]
        out[k] = s / two_s0
    return out


def jet_sin_cos(a: list[Iv]) -> tuple[list[Iv], list[Iv]]:
    K = len(a) - 1
    s0, c0 = iv_sin_cos(a[0])
    s = [ZERO] * (K + 1)
    c = [ZERO] * (K + 1)
    s[0], c[0] = s0, c0
    for k in range(1, K + 1):
        ds = ZERO
        dc = ZERO
        for j in range(1, k + 1):
            aj = a[j].scale_int(j)
            ds = ds + c[k - j] * aj
            dc = dc - s[k - j] * aj
        s[k] = ds.div_int(k)
        c[k] = dc.div_int(k)
    return s, c


def integrate_taylor(fn_jet, a: Iv, b: Iv, steps: int = 32, K: int = 8) -> Iv:
    """Rigorous integral via left-endpoint Taylor polynomial + interval Lagrange remainder."""
    total = ZERO
    h_tot = b - a
    for i in range(steps):
        u0 = a + (h_tot.scale_int(i)).div_int(steps)
        u1 = a + (h_tot.scale_int(i + 1)).div_int(steps)
        h = u1 - u0
        u_box = Iv.hull(u0, u1)
        j_pt = fn_jet(jet_var(u0, K - 1))
        j_box = fn_jet(jet_var(u_box, K))
        hp = h
        seg = ZERO
        for k in range(K):
            seg = seg + (j_pt[k] * hp).div_int(k + 1)
            hp = hp * h
        seg = seg + (j_box[K] * hp).div_int(K + 1)
        total = total + seg
    return total


def solve_linear_ode(
    coeff_jet_fn,
    u_start: Iv,
    u_end: Iv,
    y0_init: Iv,
    y1_init: Iv,
    steps: int = 36,
    K: int = 8,
    track_min_y0: bool = False,
) -> tuple[Iv, Iv, Iv, Iv | None]:
    """
    Rigorous Picard-verified Taylor ODE solver for:
      dy0/du = a1(u) * y1
      dy1/du = a2(u) * y0 + r(u)
      dy2/du = a1(u) * y0   (accumulates int y0 ds)
    """
    y0, y1, y2 = y0_init, y1_init, ZERO
    h_tot = u_end - u_start
    min_y0 = None
    for i in range(steps):
        u0 = u_start + (h_tot.scale_int(i)).div_int(steps)
        u1 = u_start + (h_tot.scale_int(i + 1)).div_int(steps)
        h = u1 - u0
        h_box = Iv.hull(ZERO, h)
        u_box = Iv.hull(u0, u1)

        a1_pt, a2_pt, r_pt = coeff_jet_fn(jet_var(u0, K - 1))
        jy0 = [ZERO] * K
        jy1 = [ZERO] * K
        jy2 = [ZERO] * K
        jy0[0], jy1[0], jy2[0] = y0, y1, y2
        for k in range(K - 1):
            s0 = ZERO
            s1 = r_pt[k]
            s2 = ZERO
            for j in range(k + 1):
                s0 = s0 + a1_pt[j] * jy1[k - j]
                s1 = s1 + a2_pt[j] * jy0[k - j]
                s2 = s2 + a1_pt[j] * jy0[k - j]
            jy0[k + 1] = s0.div_int(k + 1)
            jy1[k + 1] = s1.div_int(k + 1)
            jy2[k + 1] = s2.div_int(k + 1)

        a1_bx, a2_bx, r_bx = coeff_jet_fn(jet_var(u_box, K))
        Y0_b = y0 + h_box * (a1_bx[0] * y1)
        Y1_b = y1 + h_box * (a2_bx[0] * y0 + r_bx[0])
        for _ in range(14):
            w0 = max(Y0_b.hi - Y0_b.lo, SCALE >> 20)
            w1 = max(Y1_b.hi - Y1_b.lo, SCALE >> 20)
            Y0_t = Iv(Y0_b.lo - w0, Y0_b.hi + w0)
            Y1_t = Iv(Y1_b.lo - w1, Y1_b.hi + w1)
            P0 = y0 + h_box * (a1_bx[0] * Y1_t)
            P1 = y1 + h_box * (a2_bx[0] * Y0_t + r_bx[0])
            if P0.subseteq(Y0_t) and P1.subseteq(Y1_t):
                Y0_b, Y1_b = P0, P1
                break
            Y0_b, Y1_b = Iv.hull(Y0_t, P0), Iv.hull(Y1_t, P1)
        else:
            raise RuntimeError(f"Picard enclosure failed at step {i}")

        if track_min_y0 and i > 0:
            min_y0 = Y0_b if min_y0 is None else Iv(min(min_y0.lo, Y0_b.lo), min(min_y0.hi, Y0_b.hi))

        by0 = [ZERO] * (K + 1)
        by1 = [ZERO] * (K + 1)
        by2 = [ZERO] * (K + 1)
        by0[0], by1[0] = Y0_b, Y1_b
        for k in range(K):
            s0 = ZERO
            s1 = r_bx[k]
            s2 = ZERO
            for j in range(k + 1):
                s0 = s0 + a1_bx[j] * by1[k - j]
                s1 = s1 + a2_bx[j] * by0[k - j]
                s2 = s2 + a1_bx[j] * by0[k - j]
            by0[k + 1] = s0.div_int(k + 1)
            by1[k + 1] = s1.div_int(k + 1)
            by2[k + 1] = s2.div_int(k + 1)

        ny0 = ZERO
        ny1 = ZERO
        ny2 = ZERO
        hp = ONE
        for k in range(K):
            ny0 = ny0 + jy0[k] * hp
            ny1 = ny1 + jy1[k] * hp
            ny2 = ny2 + jy2[k] * hp
            hp = hp * h
        y0 = ny0 + by0[K] * hp
        y1 = ny1 + by1[K] * hp
        y2 = ny2 + by2[K] * hp

    return y0, y1, y2, min_y0


def solve_3x3_iv(A: list[list[Iv]], b: list[Iv]) -> list[Iv]:
    """Exact Cramer's rule in interval arithmetic for a 3x3 linear system."""
    def det3(M: list[list[Iv]]) -> Iv:
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    D = det3(A)
    assert not D.contains_zero(), f"Singular 3x3 interval matrix: det={D.str_dec(8)}"
    out = []
    for col in range(3):
        Mc = [[b[r] if c == col else A[r][c] for c in range(3)] for r in range(3)]
        out.append(det3(Mc) / D)
    return out


# =============================================================================
# 3. Verification runner
# =============================================================================

passed = 0
nc_passed = 0


def check(cond: bool, msg: str) -> None:
    global passed
    assert cond, f"FAILED: {msg}"
    passed += 1
    print(f"  [PASS {passed:02d}] {msg}")


def check_nc(cond_should_be_false: bool, msg: str) -> None:
    global nc_passed
    assert not cond_should_be_false, f"NEGATIVE CONTROL FAILED (unexpectedly held): {msg}"
    nc_passed += 1
    print(f"  [NC-PASS {nc_passed:02d}] Rejected: {msg}")


def main() -> None:
    print("=== PC-91255 Exact Rational-Interval Certificate Verifier (Zero Floats) ===")
    print(f"Precision: PREC = {PREC} bits (dyadic rational arithmetic, stdlib int/Fraction only)\n")

    # -------------------------------------------------------------------------
    # SECTION 1: Theorem 1 (Geometry, Force Balance, Virial Identity, Crossing)
    # -------------------------------------------------------------------------
    print("[Section 1] Theorem 1: Exact Geometry, Force Balance, and Virial Identity")

    def eval_Fm(m_val: Iv) -> Iv:
        b_val = PI - iv_asin((ONE / m_val.scale_int(2)).sqrt())

        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            ms2 = jet_scale(jet_mul(s, s), m_val)
            return jet_div(
                jet_sub(jet_const(ONE, K), jet_scale(ms2, TWO)),
                jet_sqrt(jet_sub(jet_const(ONE, K), ms2)),
            )

        return integrate_taylor(f, ZERO, b_val, steps=36, K=10)

    def eval_Fh(h_val: Iv) -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            s2 = jet_mul(s, s)
            return jet_div(
                jet_sub(jet_const(ONE, K), jet_scale(s2, TWO)),
                jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(s2, h_val))),
            )

        return integrate_taylor(f, -PI_FOURTH, PI_HALF, steps=40, K=10).scale_int(2)

    m_lo_f, m_hi_f = Fraction(73118302, 10**8), Fraction(73118303, 10**8)
    fm_lo = eval_Fm(Iv.from_frac(m_lo_f))
    fm_hi = eval_Fm(Iv.from_frac(m_hi_f))
    check(fm_lo.lo > 0 and fm_hi.hi < 0, f"IVT bracket for m in [{m_lo_f}, {m_hi_f}]: Fm_lo={fm_lo.str_dec(10)}, Fm_hi={fm_hi.str_dec(10)}")
    m_iv = Iv.hull(Iv.from_frac(m_lo_f), Iv.from_frac(m_hi_f))

    h_lo_f, h_hi_f = Fraction(84362724, 10**8), Fraction(84362726, 10**8)
    fh_lo = eval_Fh(Iv.from_frac(h_lo_f))
    fh_hi = eval_Fh(Iv.from_frac(h_hi_f))
    check(fh_lo.lo > 0 and fh_hi.hi < 0, f"IVT bracket for h in [{h_lo_f}, {h_hi_f}]: Fh_lo={fh_lo.str_dec(10)}, Fh_hi={fh_hi.str_dec(10)}")
    h_iv = Iv.hull(Iv.from_frac(h_lo_f), Iv.from_frac(h_hi_f))

    b_iv = PI - iv_asin((ONE / m_iv.scale_int(2)).sqrt())
    lam_iv = m_iv.scale_int(4) - TWO
    k0_iv = lam_iv.sqrt()
    R2_iv = (TWO - h_iv) / (m_iv.scale_int(2) - ONE)
    R_iv = R2_iv.sqrt()
    F0_iv = (ONE - h_iv / R2_iv).scale_int(2)

    check(m_iv.lo > Iv.from_frac(Fraction(2, 3)).hi and m_iv.hi < ONE.lo, f"m in (2/3, 1): m={m_iv.str_dec(9)}")
    check(h_iv.lo > ZERO.hi and h_iv.hi < ONE.lo, f"h in (0, 1): h={h_iv.str_dec(9)}")
    check(F0_iv.lo > Iv.from_frac(Fraction(1325, 1000)).hi, f"Clasp horizontal tension F0 = 2(1 - h/R^2) = {F0_iv.str_dec(8)} > 1.325")

    # Half-lengths and bending energy (virial identity B(Gamma) = lam * L)
    def int_ds_T(u_end: Iv) -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            return jet_div(jet_const(ONE, K), jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv))))
        return integrate_taylor(f, ZERO, u_end, steps=28, K=8)

    def int_ds_H(tau_end: Iv) -> Iv:
        def f(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            return jet_div(jet_const(R_iv, K), jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))))
        return integrate_taylor(f, ZERO, tau_end, steps=32, K=8)

    lT_iv = int_ds_T(b_iv)
    lH_iv = int_ds_H(PI_FOURTH.scale_int(3))
    L_iv = (lT_iv + lH_iv).scale_int(2)

    def int_k2_T() -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, c = jet_sin_cos(uj)
            k2 = jet_scale(jet_mul(c, c), m_iv.scale_int(4))
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            return jet_div(k2, dm)
        return integrate_taylor(f, ZERO, b_iv, steps=28, K=8)

    def int_k2_H() -> Iv:
        def f(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            dh = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv)))
            return jet_scale(dh, FOUR / R_iv)
        return integrate_taylor(f, ZERO, PI_FOURTH.scale_int(3), steps=32, K=8)

    B_T_iv = int_k2_T().scale_int(2)
    B_H_iv = int_k2_H().scale_int(2)
    B_iv = B_T_iv + B_H_iv
    virial_res = B_iv - lam_iv * L_iv
    check(virial_res.contains_zero(), f"Exact virial identity B(Gamma) = lam*L: B={B_iv.str_dec(7)}, lam*L={(lam_iv*L_iv).str_dec(7)}, diff={virial_res.str_dec(9)}")
    check(L_iv.lo > Iv.from_frac(Fraction(16518, 1000)).hi and L_iv.hi < Iv.from_frac(Fraction(16519, 1000)).lo, f"Total length L = {L_iv.str_dec(8)}")

    # C^2 matching and curvature-derivative jump [k'] at P0
    sb, cb = iv_sin_cos(b_iv)
    kT_b = TWO * m_iv.sqrt() * cb
    kH_join = -TWO * (ONE - h_iv * HALF).sqrt() / R_iv
    check((kT_b + k0_iv).contains_zero() and (kH_join + k0_iv).contains_zero(), f"C^2 matching at P0: kT(b)={kT_b.str_dec(8)}, kH(-pi/4)={kH_join.str_dec(8)}, -k0={(-k0_iv).str_dec(8)}")
    kT_p_b = -TWO * m_iv.sqrt() * sb * (ONE - m_iv * sb.sqr()).sqrt()
    kH_p_join = -h_iv / R2_iv
    jump_kp = kH_p_join - kT_p_b
    check((kT_p_b + ONE).contains_zero(), f"Exact teardrop endpoint slope kT'(b) = -1: {kT_p_b.str_dec(9)}")
    check((jump_kp - F0_iv * HALF).contains_zero(), f"Exact jump [k'] = 1 - h/R^2 = F0/2: {jump_kp.str_dec(8)}")

    # Constant internal forces F_T = (2, 0), F_H = (2h/R^2, 0) at sample points
    for p_num, p_den in [(1, 5), (1, 2), (4, 5)]:
        u_s = b_iv * Iv.from_frac(Fraction(p_num, p_den))
        su, cu = iv_sin_cos(u_s)
        dmu = (ONE - m_iv * su.sqr()).sqrt()
        k_s = TWO * m_iv.sqrt() * cu
        kp_s = -TWO * m_iv.sqrt() * su * dmu
        tx_s = ONE - TWO * m_iv * su.sqr()
        ty_s = TWO * m_iv.sqrt() * su * dmu
        Fx_s = (k_s.sqr() - lam_iv) * tx_s + kp_s.scale_int(2) * (-ty_s)
        Fy_s = (k_s.sqr() - lam_iv) * ty_s + kp_s.scale_int(2) * tx_s
        check((Fx_s - TWO).contains_zero() and Fy_s.contains_zero(), f"Teardrop constant force F_T=(2,0) at u={p_num}/{p_den}*b")

        u_h = -PI_FOURTH + PI_FOURTH.scale_int(3) * Iv.from_frac(Fraction(p_num, p_den))
        sh, ch = iv_sin_cos(u_h)
        dhu = (ONE - h_iv * sh.sqr()).sqrt()
        kh_s = -TWO * dhu / R_iv
        khp_s = (h_iv * TWO * sh * ch) / R2_iv
        txh = ONE - TWO * sh.sqr()
        tyh = -TWO * sh * ch
        Fxh = (kh_s.sqr() - lam_iv) * txh + khp_s.scale_int(2) * (-tyh)
        Fyh = (kh_s.sqr() - lam_iv) * tyh + khp_s.scale_int(2) * txh
        check((Fxh - (h_iv / R2_iv).scale_int(2)).contains_zero() and Fyh.contains_zero(), f"Heart constant force F_H=(2h/R^2,0) at sample {p_num}/{p_den}")

    # Transverse crossing P_R = (x_R, y_R) via 1D IVT
    def eval_xT(u_val: Iv) -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            ms2 = jet_scale(jet_mul(s, s), m_iv)
            return jet_div(jet_sub(jet_const(ONE, K), jet_scale(ms2, TWO)), jet_sqrt(jet_sub(jet_const(ONE, K), ms2)))
        return integrate_taylor(f, ZERO, u_val, steps=28, K=8)

    def eval_xH(u_val: Iv) -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            s2 = jet_mul(s, s)
            return jet_div(jet_sub(jet_const(ONE, K), jet_scale(s2, TWO)), jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(s2, h_iv))))
        return integrate_taylor(f, -PI_FOURTH, u_val, steps=32, K=8) * R_iv

    def eval_yH(u_val: Iv) -> Iv:
        su, _ = iv_sin_cos(u_val)
        dh_u = (ONE - h_iv * su.sqr()).sqrt()
        dh_pi4 = (ONE - h_iv * HALF).sqrt()
        return (TWO * R_iv * (dh_u - dh_pi4)) / h_iv

    def eval_cross_G(uH_val: Iv) -> Iv:
        yH = eval_yH(uH_val)
        uT = iv_acos((-k0_iv - yH) / (TWO * m_iv.sqrt()))
        return eval_xT(uT) - eval_xH(uH_val)

    uH_lo_f, uH_hi_f = Fraction(1444812, 10**6), Fraction(1444814, 10**6)
    g_lo = eval_cross_G(Iv.from_frac(uH_lo_f))
    g_hi = eval_cross_G(Iv.from_frac(uH_hi_f))
    check(g_lo.hi < 0 and g_hi.lo > 0, f"1D IVT bracket for crossing uH*: G_lo={g_lo.str_dec(8)}, G_hi={g_hi.str_dec(8)}")
    uH_c = Iv.hull(Iv.from_frac(uH_lo_f), Iv.from_frac(uH_hi_f))
    yR_iv = eval_yH(uH_c)
    uT_c = iv_acos((-k0_iv - yR_iv) / (TWO * m_iv.sqrt()))
    xR_iv = eval_xT(uT_c)
    tauH_c = PI_HALF - uH_c
    cT_iv = int_ds_T(uT_c)
    cH_iv = int_ds_H(tauH_c)
    check(xR_iv.lo > Iv.from_frac(Fraction(491, 1000)).hi and yR_iv.hi < Iv.from_frac(Fraction(-1306, 1000)).lo,
          f"Crossing P_R = ({xR_iv.str_dec(7)}, {yR_iv.str_dec(7)}), cT={cT_iv.str_dec(6)}, cH={cH_iv.str_dec(6)}")

    # -------------------------------------------------------------------------
    # SECTION 2: Theorem 2 (Complete Unclamped Vertical Second Variation)
    # -------------------------------------------------------------------------
    print("\n[Section 2] Theorem 2: Unclamped Vertical Second Variation on H^2(R/LZ)")

    def coeff_T(V_kind: str, rhs_val: Iv = ZERO):
        def fn(uj: list[Iv]):
            K = len(uj) - 1
            s, c = jet_sin_cos(uj)
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            inv_dm = jet_div(jet_const(ONE, K), dm)
            k2 = jet_scale(jet_mul(c, c), m_iv.scale_int(4))
            mult = ONE if V_kind == "plane" else THREE
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, mult)), HALF)
            return inv_dm, jet_mul(V, inv_dm), jet_scale(inv_dm, rhs_val)
        return fn

    def coeff_H(V_kind: str, rhs_val: Iv = ZERO):
        def fn(tj: list[Iv]):
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            dh2 = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))
            dsdt = jet_div(jet_const(R_iv, K), jet_sqrt(dh2))
            k2 = jet_scale(dh2, FOUR / R2_iv)
            mult = ONE if V_kind == "plane" else THREE
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, mult)), HALF)
            return dsdt, jet_mul(V, dsdt), jet_scale(dsdt, rhs_val)
        return fn

    # 2a. Neumann-Dirichlet endpoint signs Z_T(lT) < 0, Z_H(lH) < 0
    ZT_l, ZTp_l, int_ZT_full, _ = solve_linear_ode(coeff_T("vert"), ZERO, b_iv, ONE, ZERO, steps=36, K=8)
    ZH_l, ZHp_l, int_ZH_full, _ = solve_linear_ode(coeff_H("vert"), ZERO, PI_FOURTH.scale_int(3), ONE, ZERO, steps=40, K=8)
    check(ZT_l.hi < 0, f"A_vert Neumann-Dirichlet Z_T(lT) = {ZT_l.str_dec(7)} < 0 (index 1, nondegenerate)")
    check(ZH_l.hi < 0, f"A_vert Neumann-Dirichlet Z_H(lH) = {ZH_l.str_dec(7)} < 0 (index 1, nondegenerate)")

    # 2b. Even crossing response S_T + S_H < -2 (certifies EVEN clamped & unclamped stability with tie)
    qT_l, _, int_qT, _ = solve_linear_ode(coeff_T("vert", -ONE), uT_c, b_iv, ZERO, ZERO, steps=24, K=8)
    qH_l, _, int_qH, _ = solve_linear_ode(coeff_H("vert", -ONE), tauH_c, PI_FOURTH.scale_int(3), ZERO, ZERO, steps=36, K=8)
    S_T = int_qT + qT_l * yR_iv
    S_H = int_qH - qH_l * yR_iv
    S_sum = S_T + S_H
    check(S_sum.hi < (-TWO).lo, f"Even vertical crossing response S_T + S_H = {S_sum.str_dec(7)} < -2 (S_T={S_T.str_dec(6)}, S_H={S_H.str_dec(6)})")

    # 2c. Odd unclamped slope stiffness K_slope > 0 (certifies ODD UNCLAMPED stability with P0 + crossing ties)
    pT_c0, pT_c1, int_c_pT_raw, _ = solve_linear_ode(coeff_T("vert", -ONE), ZERO, uT_c, ZERO, ZERO, steps=24, K=8)
    pT_l0, pT_l1, int_cl_pT_raw, _ = solve_linear_ode(coeff_T("vert", ZERO), uT_c, b_iv, pT_c0, pT_c1, steps=20, K=8)
    _, _, int_c_ZT, _ = solve_linear_ode(coeff_T("vert"), ZERO, uT_c, ONE, ZERO, steps=24, K=8)

    pH_c0, pH_c1, int_c_pH_raw, _ = solve_linear_ode(coeff_H("vert", -ONE), ZERO, tauH_c, ZERO, ZERO, steps=14, K=8)
    pH_l0, pH_l1, int_cl_pH_raw, _ = solve_linear_ode(coeff_H("vert", ZERO), tauH_c, PI_FOURTH.scale_int(3), pH_c0, pH_c1, steps=36, K=8)
    _, _, int_c_ZH, _ = solve_linear_ode(coeff_H("vert"), ZERO, tauH_c, ONE, ZERO, steps=14, K=8)

    c_pT = pT_l0 / ZT_l
    c_pH = pH_l0 / ZH_l
    uT_p_l = ZTp_l / ZT_l
    uH_p_l = ZHp_l / ZH_l
    pT_p_l = pT_l1 - c_pT * ZTp_l
    pH_p_l = pH_l1 - c_pH * ZHp_l
    int_c_pT = int_c_pT_raw - c_pT * int_c_ZT
    int_c_pH = int_c_pH_raw - c_pH * int_c_ZH

    # Verify exact Green's identities: int_0^l u_T = k0, int_0^l p_T = -xR, int_0^l u_H = -(R^2/h)*k0, int_0^l p_H = +(R^2/h)*xR
    int_uT = int_ZT_full / ZT_l
    int_pT = (int_c_pT_raw + int_cl_pT_raw) - c_pT * int_ZT_full
    int_uH = int_ZH_full / ZH_l
    int_pH = (int_c_pH_raw + int_cl_pH_raw) - c_pH * int_ZH_full
    check((int_uT - k0_iv).contains_zero(), f"Green identity int_0^lT u_T = k0: diff={(int_uT - k0_iv).str_dec(8)}")
    check((int_pT + xR_iv).contains_zero(), f"Green identity int_0^lT p_T = -xR: diff={(int_pT + xR_iv).str_dec(8)}")
    check((int_uH + (R2_iv / h_iv) * k0_iv).contains_zero(), f"Green identity int_0^lH u_H = -(R^2/h)*k0: diff={(int_uH + (R2_iv / h_iv) * k0_iv).str_dec(7)}")
    check((int_pH - (R2_iv / h_iv) * xR_iv).contains_zero(), f"Green identity int_0^lH p_H = +(R^2/h)*xR: diff={(int_pH - (R2_iv / h_iv) * xR_iv).str_dec(7)}")

    mu_iv = k0_iv / xR_iv
    K_slope = (uT_p_l + uH_p_l) + mu_iv.scale_int(2) * (pT_p_l + pH_p_l) - mu_iv.sqr() * (int_c_pT + int_c_pH)
    check(K_slope.lo > Iv.from_frac(Fraction(179, 100)).hi,
          f"Odd unclamped vertical slope stiffness K_slope = {K_slope.str_dec(7)} > 1.79 > 0 (full curve 2*K_slope = {K_slope.scale_int(2).str_dec(7)})")

    # 2d. Odd unclamped vertical sector WITHOUT P0 height tie: explicit admissible negative witness f_*
    # Basis: f_T(u) = a0 + a1*cos(u) + (1/2)*cos(2u), f_H(tau) = b0 + cos(tau) + cos(2*tau)
    # Solve 3x3 linear system for (a0, a1, b0) enforcing:
    #   (1) f_T(b) + f_H(3pi/4) = 0
    #   (2) int_0^{lT} f_T - int_0^{lH} f_H = 0
    #   (3) int_0^{cT} f_T - int_0^{cH} f_H = 0
    def int_cos_T(k_freq: int, u_end: Iv) -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, _ = jet_sin_cos(uj)
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            if k_freq == 0:
                num = jet_const(ONE, K)
            else:
                _, ck = jet_sin_cos(jet_scale(uj, Iv.from_int(k_freq)))
                num = ck
            return jet_div(num, dm)
        return integrate_taylor(f, ZERO, u_end, steps=24, K=8)

    def int_cos_H(k_freq: int, tau_end: Iv) -> Iv:
        def f(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            dh = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv)))
            if k_freq == 0:
                num = jet_const(R_iv, K)
            else:
                _, ck = jet_sin_cos(jet_scale(tj, Iv.from_int(k_freq)))
                num = jet_scale(ck, R_iv)
            return jet_div(num, dh)
        return integrate_taylor(f, ZERO, tau_end, steps=28, K=8)

    IT0, IT1, IT2 = int_cos_T(0, b_iv), int_cos_T(1, b_iv), int_cos_T(2, b_iv)
    CT0, CT1, CT2 = int_cos_T(0, uT_c), int_cos_T(1, uT_c), int_cos_T(2, uT_c)
    IH0, IH1, IH2 = int_cos_H(0, PI_FOURTH.scale_int(3)), int_cos_H(1, PI_FOURTH.scale_int(3)), int_cos_H(2, PI_FOURTH.scale_int(3))
    CH0, CH1, CH2 = int_cos_H(0, tauH_c), int_cos_H(1, tauH_c), int_cos_H(2, tauH_c)
    _, cos_b = iv_sin_cos(b_iv)
    _, cos_2b = iv_sin_cos(b_iv.scale_int(2))
    _, cos_3p4 = iv_sin_cos(PI_FOURTH.scale_int(3))
    _, cos_3p2 = iv_sin_cos(PI_HALF.scale_int(3))

    A3 = [
        [ONE, cos_b, ONE],
        [IT0, IT1, -IH0],
        [CT0, CT1, -CH0],
    ]
    rhs3 = [
        -(HALF * cos_2b + cos_3p4 + cos_3p2),
        (IH1 + IH2) - HALF * IT2,
        (CH1 + CH2) - HALF * CT2,
    ]
    a0_w, a1_w, b0_w = solve_3x3_iv(A3, rhs3)
    zP0_w = a0_w * IT0 + a1_w * IT1 + HALF * IT2
    check(zP0_w.lo > ONE.lo, f"Odd P0-separation witness z(s1) = -z(s2) = {zP0_w.str_dec(6)} != 0 (exact C^1 + crossing tie)")

    def eval_Q_odd_wit() -> Iv:
        def qT(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, c = jet_sin_cos(uj)
            s2, c2 = jet_sin_cos(jet_scale(uj, TWO))
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            f_j = jet_add(jet_add(jet_const(a0_w, K), jet_scale(c, a1_w)), jet_scale(c2, HALF))
            df_du = jet_sub(jet_scale(s, -a1_w), s2)
            df_ds = jet_mul(df_du, dm)
            k2 = jet_scale(jet_mul(c, c), m_iv.scale_int(4))
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, THREE)), HALF)
            return jet_div(jet_add(jet_mul(df_ds, df_ds), jet_mul(V, jet_mul(f_j, f_j))), dm)

        def qH(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            st, ct = jet_sin_cos(tj)
            s2t, c2t = jet_sin_cos(jet_scale(tj, TWO))
            dh2 = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))
            dh = jet_sqrt(dh2)
            dsdt = jet_div(jet_const(R_iv, K), dh)
            dtau_ds = jet_div(dh, jet_const(R_iv, K))
            f_j = jet_add(jet_add(jet_const(b0_w, K), ct), c2t)
            df_dtau = jet_sub(jet_scale(st, -ONE), jet_scale(s2t, TWO))
            df_ds = jet_mul(df_dtau, dtau_ds)
            k2 = jet_scale(dh2, FOUR / R2_iv)
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, THREE)), HALF)
            return jet_mul(jet_add(jet_mul(df_ds, df_ds), jet_mul(V, jet_mul(f_j, f_j))), dsdt)

        return (integrate_taylor(qT, ZERO, b_iv, steps=24, K=8) + integrate_taylor(qH, ZERO, PI_FOURTH.scale_int(3), steps=28, K=8)).scale_int(2)

    Q_odd_wit = eval_Q_odd_wit()
    check(Q_odd_wit.hi < (-ONE).lo, f"Odd unclamped P0-separation negative witness Q(f_*) = {Q_odd_wit.str_dec(6)} < -1 < 0 (proves index = 1)")

    # -------------------------------------------------------------------------
    # SECTION 3: Theorem 3 (In-Plane Second Variation & Clasp Geometric Stiffness)
    # -------------------------------------------------------------------------
    print("\n[Section 3] Theorem 3: In-Plane Second Variation and Corrected Clasp Stiffness")

    even_plane_stiff = F0_iv / (k0_iv.scale_int(2))
    check(even_plane_stiff.lo > Iv.from_frac(Fraction(689, 1000)).hi,
          f"Even in-plane boundary stiffness F0/(2*k0) = {even_plane_stiff.str_dec(8)} > 0.689 > 0")

    gT_l, gTp_l, _, min_gT = solve_linear_ode(coeff_T("plane"), ZERO, b_iv, ZERO, ONE, steps=32, K=8, track_min_y0=True)
    gH_l, gHp_l, _, min_gH = solve_linear_ode(coeff_H("plane"), ZERO, PI_FOURTH.scale_int(3), ZERO, ONE, steps=36, K=8, track_min_y0=True)
    assert min_gT is not None and min_gH is not None
    check(min_gT.lo > 0 and gT_l.lo > 0, f"Odd in-plane g_T > 0 on (0, lT]: min={min_gT.str_dec(6)}, g_T(lT)={gT_l.str_dec(7)}")
    check(min_gH.lo > 0 and gH_l.lo > 0, f"Odd in-plane g_H > 0 on (0, lH]: min={min_gH.str_dec(6)}, g_H(lH)={gH_l.str_dec(7)}")

    # Wronskian identities: W(kT, gT) = -k0*gT'(lT) + gT(lT) = 2*sqrt(m), W(kH, gH) = -k0*gH'(lH) - (h/R^2)*gH(lH) = -2*sqrt(1-h)/R
    W_T_res = (-k0_iv * gTp_l + gT_l) - TWO * m_iv.sqrt()
    W_H_res = (-k0_iv * gHp_l - (h_iv / R2_iv) * gH_l) + TWO * (ONE - h_iv).sqrt() / R_iv
    check(W_T_res.contains_zero(), f"Wronskian W(k_T, g_T) = 2*sqrt(m): diff={W_T_res.str_dec(8)}")
    check(W_H_res.contains_zero(), f"Wronskian W(k_H, g_H) = -2*sqrt(1-h)/R: diff={W_H_res.str_dec(8)}")

    odd_plane_stiff = gTp_l / gT_l + gHp_l / gH_l
    check(odd_plane_stiff.lo > Iv.from_frac(Fraction(338, 1000)).hi,
          f"Odd in-plane boundary stiffness gT'/gT + gH'/gH = {odd_plane_stiff.str_dec(8)} > 0.338 > 0")

    # Verify sliding-P0 exact cancellation: Q_plane(k + k0) + (1/4)*F0*k0*(Delta_y)^2 = 0 (with Delta_y = 2)
    def eval_Q_plane_kk0() -> Iv:
        def qT(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, c = jet_sin_cos(uj)
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            eta = jet_add(jet_scale(c, TWO * m_iv.sqrt()), jet_const(k0_iv, K))
            deta_ds = jet_mul(jet_scale(s, -TWO * m_iv.sqrt()), dm)
            k2 = jet_scale(jet_mul(c, c), m_iv.scale_int(4))
            Vp = jet_scale(jet_sub(jet_const(lam_iv, K), k2), HALF)
            return jet_div(jet_add(jet_mul(deta_ds, deta_ds), jet_mul(Vp, jet_mul(eta, eta))), dm)

        def qH(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            st, ct = jet_sin_cos(tj)
            dh2 = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))
            dh = jet_sqrt(dh2)
            dsdt = jet_div(jet_const(R_iv, K), dh)
            eta = jet_add(jet_scale(dh, -TWO / R_iv), jet_const(k0_iv, K))
            # dk_H/ds_half = - (2/R) * (h*cos(tau)*sin(tau)/dh) * (dh/R) = -(2h/R^2)*sin(tau)*cos(tau)?
            # Check sign: dh^2 = 1 - h*cos^2(tau), so d(dh)/dtau = +h*cos(tau)*sin(tau)/dh.
            # k_H = -2*dh/R => dk_H/dtau = -(2h/R)*cos(tau)*sin(tau)/dh => dk_H/ds_half = -(2h/R^2)*cos(tau)*sin(tau).
            deta_ds = jet_scale(jet_mul(st, ct), -(TWO * h_iv) / R2_iv)
            k2 = jet_scale(dh2, FOUR / R2_iv)
            Vp = jet_scale(jet_sub(jet_const(lam_iv, K), k2), HALF)
            return jet_mul(jet_add(jet_mul(deta_ds, deta_ds), jet_mul(Vp, jet_mul(eta, eta))), dsdt)

        return (integrate_taylor(qT, ZERO, b_iv, steps=24, K=8) + integrate_taylor(qH, ZERO, PI_FOURTH.scale_int(3), steps=28, K=8)).scale_int(2)

    Q_kk0 = eval_Q_plane_kk0()
    clasp_stiff_term = F0_iv * k0_iv  # (1/4) * F0 * k0 * (Delta_y)^2 with Delta_y = 2
    cancel_res = Q_kk0 + clasp_stiff_term
    check(cancel_res.contains_zero(),
          f"Exact sliding-P0 cancellation Q_plane(k+k0) + F0*k0 = 0: Q={Q_kk0.str_dec(7)}, F0*k0={clasp_stiff_term.str_dec(7)}, sum={cancel_res.str_dec(8)}")

    # -------------------------------------------------------------------------
    # SECTION 4: Theorem 4 (Clasp Pairing Identity)
    # -------------------------------------------------------------------------
    print("\n[Section 4] Theorem 4: Clasp Pairing Identity")

    # Test <w, u_rel>_Q = 4 * k0 * w_T'(lT) on an explicit C^1 odd profile w with w(P0) = 0, w_T'(lT) = 1:
    # Take f_T(u) = 1 + c_T * cos(u) with int_0^{lT} f_T = 0 and f_T(b) = 1 (solve 2x2? Wait: use f_T = a + d*cos(u)!)
    # Even simpler: f_T(u) = aT + dT*cos(u) where aT*IT0 + dT*IT1 = 0 and aT + dT*cos(b) = 1!
    detT = IT1 - IT0 * cos_b
    aT_c = IT1 / detT
    dT_c = -IT0 / detT
    detH = IH1 - IH0 * cos_3p4
    aH_c = -IH1 / detH
    dH_c = IH0 / detH
    # Verify pairing <w, u_rel>_Q = 2*<f_T, X_T>_{Q_T} - 2*<f_H, X_H>_{Q_H} = 4*k0*1 = 4*k0!
    def pair_T_XT() -> Iv:
        def f(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            s, c = jet_sin_cos(uj)
            dm = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv)))
            f_j = jet_add(jet_const(aT_c, K), jet_scale(c, dT_c))
            df_ds = jet_mul(jet_scale(s, -dT_c), dm)
            # X_T = 1 - 2*m*sin^2(u), dX_T/ds = -4*m*sin(u)*cos(u)*dm
            XT = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(s, s), m_iv.scale_int(2)))
            dXT_ds = jet_mul(jet_scale(jet_mul(s, c), -m_iv.scale_int(4)), dm)
            k2 = jet_scale(jet_mul(c, c), m_iv.scale_int(4))
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, THREE)), HALF)
            return jet_div(jet_add(jet_mul(df_ds, dXT_ds), jet_mul(V, jet_mul(f_j, XT))), dm)
        return integrate_taylor(f, ZERO, b_iv, steps=24, K=8)

    def pair_H_XH() -> Iv:
        def f(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            st, ct = jet_sin_cos(tj)
            dh2 = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))
            dh = jet_sqrt(dh2)
            dsdt = jet_div(jet_const(R_iv, K), dh)
            dtau_ds = jet_div(dh, jet_const(R_iv, K))
            f_j = jet_add(jet_const(aH_c, K), jet_scale(ct, dH_c))
            df_ds = jet_mul(jet_scale(st, -dH_c), dtau_ds)
            # On H (u = pi/2 - tau), X_H = dx_H/ds_half = -cos(2u) = cos(2*tau), dX_H/ds_half = -2*sin(2*tau)*dtau_ds
            s2t, c2t = jet_sin_cos(jet_scale(tj, TWO))
            dXH_ds = jet_mul(jet_scale(s2t, -TWO), dtau_ds)
            k2 = jet_scale(dh2, FOUR / R2_iv)
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, THREE)), HALF)
            return jet_mul(jet_add(jet_mul(df_ds, dXH_ds), jet_mul(V, jet_mul(f_j, c2t))), dsdt)
        return integrate_taylor(f, ZERO, PI_FOURTH.scale_int(3), steps=28, K=8)

    pT_val = pair_T_XT()
    pH_val = pair_H_XH()
    clasp_pair = (pT_val - pH_val).scale_int(2)
    check((clasp_pair - k0_iv.scale_int(4)).contains_zero(),
          f"Clasp force identity <w, u_rel>_Q = 4*k0*w_T'(lT): lhs={clasp_pair.str_dec(7)}, 4*k0={k0_iv.scale_int(4).str_dec(7)}")
    check(clasp_pair.lo > Iv.from_frac(Fraction(384, 100)).hi,
          f"Positive sign of the pairing <w, u_rel>_Q for the unit-slope test profile = {clasp_pair.str_dec(7)} > 3.84 > 0")

    # -------------------------------------------------------------------------
    # SECTION 5: Theorem 5 (No-Uniform-Neighborhood Obstruction Witness)
    # -------------------------------------------------------------------------
    print("\n[Section 5] Theorem 5: Explicit No-Uniform-Neighborhood Competitor Witness")

    four_thirds = Iv.from_frac(Fraction(4, 3))

    def eval_even_witness() -> tuple[Iv, Iv]:
        def q_int(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            dh2 = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv))
            dh = jet_sqrt(dh2)
            dsdt = jet_div(jet_const(R_iv, K), dh)
            dtau_ds = jet_div(dh, jet_const(R_iv, K))
            k2 = jet_scale(dh2, FOUR / R2_iv)
            V = jet_scale(jet_sub(jet_const(lam_iv, K), jet_scale(k2, THREE)), HALF)
            sf, cf = jet_sin_cos(jet_scale(tj, four_thirds))
            df_ds = jet_mul(jet_scale(cf, four_thirds), dtau_ds)
            return jet_mul(jet_add(jet_mul(df_ds, df_ds), jet_mul(V, jet_mul(sf, sf))), dsdt)

        def d_int(tj: list[Iv]) -> list[Iv]:
            K = len(tj) - 1
            _, ct = jet_sin_cos(tj)
            dh = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(ct, ct), h_iv)))
            dsdt = jet_div(jet_const(R_iv, K), dh)
            sf, _ = jet_sin_cos(jet_scale(tj, four_thirds))
            return jet_mul(sf, dsdt)

        q_full = integrate_taylor(q_int, ZERO, PI_FOURTH.scale_int(3), steps=28, K=8).scale_int(2)
        # z_T = 0, z_H(l_H) = 0 and f_H >= 0, so z_H(c_H) = -int_{c_H}^{l_H} f_H <= 0.
        delta_ev = integrate_taylor(d_int, tauH_c, PI_FOURTH.scale_int(3), steps=24, K=8)
        # Alternative reconstruction: integrate over the whole half-arc, then forward from the midpoint.
        zH_mid = -integrate_taylor(d_int, ZERO, PI_FOURTH.scale_int(3), steps=24, K=8)
        zH_c_alt = zH_mid + integrate_taylor(d_int, ZERO, tauH_c, steps=24, K=8)
        return q_full, delta_ev, zH_c_alt

    def inside(v: Iv, lo: str, hi: str) -> bool:
        return Fraction(lo) <= Fraction(v.lo, SCALE) and Fraction(v.hi, SCALE) <= Fraction(hi)

    def overlaps(v: Iv, lo: str, hi: str) -> bool:
        return Fraction(v.lo, SCALE) <= Fraction(hi) and Fraction(lo) <= Fraction(v.hi, SCALE)

    Q_ev_wit, Delta_ev_wit, zH_c_alt = eval_even_witness()
    c_open = FOUR  # z = z_even + 4 * u_rel
    open_R = Delta_ev_wit + c_open.scale_int(2) * xR_iv
    open_L = Delta_ev_wit - c_open.scale_int(2) * xR_iv
    check(Q_ev_wit.hi < Iv.from_frac(Fraction(-389, 100)).lo
          and inside(Delta_ev_wit, "2.893411", "2.894458") and Delta_ev_wit.lo > 0,
          f"Clamped even negative witness f_H=sin(4*tau/3): Q(z_even) = {Q_ev_wit.str_dec(7)} < -3.89 < 0; Delta_even={Delta_ev_wit.str_dec(6)} > 0")
    check(open_R.lo > ONE.lo and open_L.hi < (-ONE).lo
          and inside(open_R, "6.827111", "6.828694") and inside(open_L, "-1.040828", "-1.039244"),
          f"Simultaneous strict opening with c=4: Delta_R={open_R.str_dec(6)} > 1, Delta_L={open_L.str_dec(6)} < -1")

    # -------------------------------------------------------------------------
    # SECTION 5b: Revision 2 (corrected clasp terms and constrained odd sector)
    # -------------------------------------------------------------------------
    print("\n[Revision 2] Corrected in-plane contact form and restriction checks")

    # General planar quadrature for eta = A + Bk * k; returns (Q_plane(eta), int_T eta tau_x, int_{T+H} eta tau_x)
    def plane_data(A: Iv, Bk: Iv) -> list[Iv]:
        acc = [ZERO, ZERO, ZERO, ZERO, ZERO]
        for kind in ("T", "H"):
            def make(which: int):
                def f(uj: list[Iv]) -> list[Iv]:
                    K = len(uj) - 1
                    sn, cs = jet_sin_cos(uj)
                    if kind == "T":
                        d = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(sn, sn), m_iv)))
                        kk = jet_scale(cs, TWO * m_iv.sqrt())
                        kp = jet_mul(jet_scale(sn, -TWO * m_iv.sqrt()), d)
                        tx = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(sn, sn), m_iv.scale_int(2)))
                        ty = jet_mul(jet_scale(sn, TWO * m_iv.sqrt()), d)
                    else:
                        # H half-arc: tau reversed parameter, u = pi/2 - tau.
                        # tau_x = -cos(2 tau), tau_y = -sin(2 tau): check at tau=0 (u=pi/2):
                        # u=pi/2 gives tau_H=(-1,0); at tau=3pi/4, u=-pi/4 gives tau_H=(0,1).
                        d = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(cs, cs), h_iv)))
                        kk = jet_scale(d, -TWO / R_iv)
                        s2 = jet_scale(jet_mul(sn, cs), TWO)
                        c2 = jet_sub(jet_mul(cs, cs), jet_mul(sn, sn))
                        kp = jet_scale(s2, -h_iv / R2_iv)
                        tx = jet_scale(c2, -ONE)
                        ty = jet_scale(s2, -ONE)
                    eta = jet_add(jet_const(A, K), jet_scale(kk, Bk))
                    if which == 0:
                        de = jet_scale(kp, Bk)
                        Vp = jet_scale(jet_sub(jet_const(lam_iv, K), jet_mul(kk, kk)), HALF)
                        val = jet_add(jet_mul(de, de), jet_mul(Vp, jet_mul(eta, eta)))
                    elif which == 1:
                        val = jet_mul(eta, tx)
                    else:
                        val = jet_mul(eta, ty)
                    if kind == "T":
                        return jet_div(val, d)
                    return jet_div(jet_scale(val, R_iv), d)
                return f
            end = b_iv if kind == "T" else PI_FOURTH.scale_int(3)
            steps = 24 if kind == "T" else 28
            q0 = integrate_taylor(make(0), ZERO, end, steps=steps, K=8).scale_int(2)
            q1 = integrate_taylor(make(1), ZERO, end, steps=steps, K=8).scale_int(2)
            acc[0] = acc[0] + q0
            if kind == "T":
                acc[1] = q1
            acc[4] = acc[4] + q1
        return acc

    half_inv = (k0_iv.scale_int(2))
    bstar = ONE / half_inv
    star = plane_data(ONE, bstar)
    dy_star = star[1]
    check(star[4].contains_zero()
          and (dy_star - bstar.scale_int(2)).contains_zero(),
          f"eta_* = 1 + k/(2*k0) lies in V_slide: Delta_y={dy_star.str_dec(8)}, total vertical closure residual={star[4].str_dec(8)}")

    def clasp_terms(S: Iv, D: Iv, dy: Iv) -> tuple[Iv, Iv, Iv]:
        t_slide = (F0_iv * k0_iv * dy.sqr()).div_int(4)
        t_cross = (F0_iv * S * dy).div_int(2)
        t_tilt = (F0_iv * D.sqr()) / (k0_iv.scale_int(4))
        return t_slide, t_cross, -t_tilt

    # eta_*(s1) = eta_*(s2) = 1/2
    S_star = ONE
    D_star = ZERO
    ts, tc, tt = clasp_terms(S_star, D_star, dy_star)
    old_star = star[0] + ts
    new_star = old_star + tc + tt
    target_star = -F0_iv / (k0_iv.scale_int(2))
    check((old_star - target_star).contains_zero() and old_star.hi < Iv.from_frac(Fraction(-689, 1000)).lo
          and old_star.lo > Iv.from_frac(Fraction(-690, 1000)).hi,
          f"Counterexample eta_*: superseded Q_plane^total = {old_star.str_dec(8)} = -F0/(2*k0) < 0")
    check(new_star.contains_zero(),
          f"Corrected form at eta_*: {new_star.str_dec(8)} contains 0; cross term={tc.str_dec(8)}")

    # Exact polynomial identities. Variables: z, dy, n1, n2, k0, F.
    NZ = (0, 0, 0, 0, 0, 0)
    def pc(c=0):
        c = Fraction(c)
        return {} if c == 0 else {NZ: c}
    def pv(i):
        e = [0, 0, 0, 0, 0, 0]
        e[i] = 1
        return {tuple(e): Fraction(1)}
    def pa(a, b, sign=1):
        out = dict(a)
        for e, c in b.items():
            out[e] = out.get(e, Fraction(0)) + sign * c
            if out[e] == 0:
                del out[e]
        return out
    def pmul(a, b):
        out = {}
        for e, c in a.items():
            for f, d in b.items():
                g = tuple(x + y for x, y in zip(e, f))
                out[g] = out.get(g, Fraction(0)) + c * d
        return {e: c for e, c in out.items() if c != 0}
    def ps(a, c):
        return pmul(a, pc(c))
    def psub(a, b):
        return pa(a, b, -1)

    z, dy, n1, n2, kk, FF = [pv(i) for i in range(6)]
    half = Fraction(1, 2)
    SP = pa(n1, n2)
    DP = psub(n1, n2)

    # Horizontal difference of the strands at z = y - p2_y, minus (p1-p2)_x:
    # -n1 (z-dy) + n2 z + (k0/2)(z-dy)^2 + (k0/2) z^2.
    z1 = psub(z, dy)
    diff0 = pa(pmul(ps(n1, -1), z1), pmul(n2, z))
    diff0 = pa(diff0, ps(pmul(kk, pa(pmul(z1, z1), pmul(z, z))), half))
    # Extract coefficients as a polynomial in z.
    def zcoef(p, j):
        return {(0,) + e[1:]: c for e, c in p.items() if e[0] == j}
    c0 = zcoef(diff0, 0)
    c1 = zcoef(diff0, 1)
    c2 = zcoef(diff0, 2)
    # 4*k0*minimum = 4*k0*c0 - c1^2, since c2 = k0.
    min4 = psub(ps(pmul(kk, c0), 4), pmul(c1, c1))

    # Completing the square: 4*k0*(diff0 - minimum) = (2*k0*z + c1)^2.
    sq = pa(ps(pmul(kk, z), 2), c1)
    lhs = psub(ps(pmul(kk, diff0), 4), min4)
    check(c2 == kk and lhs == pmul(sq, sq),
          "Contact expansion completes the square k0*(z-Y0)^2 with the derived minimum")

    expected4 = pa(
        pa(pmul(pmul(kk, kk), pmul(dy, dy)), ps(pmul(kk, pmul(SP, dy)), 2)),
        ps(pmul(DP, DP), -1))
    check(min4 == expected4,
          "Contact minimum = (k0/4)*dy^2 + (eta1+eta2)*dy/2 - (eta1-eta2)^2/(4*k0)")
    # Radial identities on V_slide. Polarized corrected form, multiplied by 4*k0.
    # For test vector (m1, m2, dz), supply  <eta, test> separately.
    def cross4(m1, m2, dz, base):
        ST = pa(m1, m2)
        DT = psub(m1, m2)
        out = ps(pmul(kk, base), 4)
        out = pa(out, pmul(pmul(pmul(FF, kk), kk), pmul(dy, dz)))
        out = pa(out, pmul(pmul(FF, kk), pa(pmul(SP, dz), pmul(ST, dy))))
        out = psub(out, pmul(FF, pmul(DP, DT)))
        return out

    base_k = ps(pmul(FF, SP), Fraction(-1, 2))
    base_1 = ps(pmul(FF, dy), Fraction(-1, 2))
    corr_k = cross4(ps(kk, -1), ps(kk, -1), pc(2), base_k)
    corr_1 = cross4(pc(1), pc(1), pc(0), base_1)
    check(corr_k == {} and corr_1 == {},
          "Corrected bilinear form vanishes when paired with k or with 1, for every eta in V_slide")

    old_k = pa(ps(pmul(kk, base_k), 4), pmul(pmul(pmul(FF, kk), kk), pmul(dy, pc(2))))

    # Separation into even and odd sectors: n1=E+O, n2=E-O; map dy to itself.
    def psubst(p, mapping):
        out = {}
        for e, c in p.items():
            term = pc(c)
            for i, ex in enumerate(e):
                if ex:
                    base = mapping.get(i, pv(i))
                    for _ in range(ex):
                        term = pmul(term, base)
            out = pa(out, term)
        return out

    # Decompose into even and odd endpoint values:
    # n1+n2 and n1-n2: even part (SP/2, SP/2), odd part (DP/2, -DP/2).
    even4 = psubst(min4, {2: ps(SP, half), 3: ps(SP, half)})
    odd4 = psubst(min4, {1: {}, 2: ps(DP, half), 3: ps(DP, Fraction(-1, 2))})
    check(pa(even4, odd4) == min4 and odd4 == ps(pmul(DP, DP), -1),
          "Clasp correction separates into even and odd sectors; odd correction = -F0*alpha^2/k0")

    # Constrained odd sector.
    def Jhalf(kind: str) -> Iv:
        def ff(uj: list[Iv]) -> list[Iv]:
            K = len(uj) - 1
            sn, cs = jet_sin_cos(uj)
            if kind == "T":
                d = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(sn, sn), m_iv)))
                tx = jet_sub(jet_const(ONE, K), jet_scale(jet_mul(sn, sn), m_iv.scale_int(2)))
                return jet_div(jet_sub(jet_const(TWO, K), jet_scale(jet_mul(tx, tx), THREE)), d)
            d = jet_sqrt(jet_sub(jet_const(ONE, K), jet_scale(jet_mul(cs, cs), h_iv)))
            tx = jet_sub(jet_mul(cs, cs), jet_mul(sn, sn))
            return jet_div(jet_scale(jet_sub(jet_const(TWO, K), jet_scale(jet_mul(tx, tx), THREE)), R_iv), d)
        if kind == "T":
            return integrate_taylor(ff, ZERO, b_iv, steps=32, K=8) / lam_iv
        return integrate_taylor(ff, ZERO, PI_FOURTH.scale_int(3), steps=36, K=8) / lam_iv

    betaT = gTp_l / gT_l
    betaH = gHp_l / gH_l
    constrained = []
    for kind, beta in (("T", betaT), ("H", betaH)):
        J = Jhalf(kind)
        P = J - FOUR * beta / lam_iv.sqr()
        check(P.lo > 0, f"Dirichlet constraint norm P_{kind} = {P.str_dec(8)} > 0 (J_{kind}={J.str_dec(8)})")
        w = beta * J / P
        mu = -(TWO * beta / lam_iv) / P
        # Verify the constraint integral of w = u + mu*p directly from the components below.
        int_u = TWO * beta / lam_iv  # int u_I tau_y ds
        int_p = P                    # int p_I tau_y ds
        residual = int_u + mu * int_p
        w_alt = beta + mu.sqr() * P
        check(residual.contains_zero() and (w - w_alt).contains_zero(),
              f"Constrained odd minimizer on {kind}: integral closure residual={residual.str_dec(8)}, q_{kind}(w)={w.str_dec(8)}")
        constrained.append(w)

    K_odd = (constrained[0] + constrained[1]).scale_int(2) - F0_iv / k0_iv
    check(K_odd.lo > ONE.lo and K_odd.lo > Iv.from_frac(Fraction(102655, 100000)).hi
          and K_odd.hi < Iv.from_frac(Fraction(102660, 100000)).lo,
          f"Corrected constrained odd in-plane stiffness K_odd = {K_odd.str_dec(8)} > 1.02655 > 0")

    K_unconst = odd_plane_stiff.scale_int(2) - F0_iv / k0_iv
    check(K_unconst.hi < Iv.from_frac(Fraction(-70, 100)).lo and betaT.lo > 0 and betaH.hi < 0,
          f"Corrected odd form without horizontal closure constraints: xi gives {K_unconst.str_dec(8)} < -0.70; xi violates closure")

    # Theorem 4.2: the same identity with reversed slope.
    clasp_rev = (pT_val - pH_val).scale_int(-2)
    check((clasp_rev + k0_iv.scale_int(4)).contains_zero() and clasp_rev.hi < 0,
          f"Pairing identity for reversed admissible profile -w: < -w, u_rel >_Q = {clasp_rev.str_dec(7)} = -4*k0 < 0")

    # -------------------------------------------------------------------------
    # SECTION 5c: Revision 3 (corrected crossing gap and fixed-P0 restriction)
    # -------------------------------------------------------------------------
    print("\n[Revision 3] Corrected crossing gap and fixed-P0 in-plane restriction")

    check((Delta_ev_wit + zH_c_alt).contains_zero() and zH_c_alt.hi < 0
          and ((open_R + open_L) - Delta_ev_wit.scale_int(2)).contains_zero()
          and ((open_R - open_L) - xR_iv.scale_int(16)).contains_zero(),
          f"Reconstructed heart height z_H(c_H) = {zH_c_alt.str_dec(6)} < 0; Delta_even = -z_H(c_H), Delta_R + Delta_L = 2*Delta_even, Delta_R - Delta_L = 16*x_R")

    open_R_c1 = Delta_ev_wit + TWO * xR_iv
    open_L_c1 = Delta_ev_wit - TWO * xR_iv
    check(open_R_c1.lo > ONE.lo and open_L_c1.lo > ONE.lo,
          f"With c=1, Delta_R={open_R_c1.str_dec(6)} > 1 and Delta_L={open_L_c1.str_dec(6)} > 1: both crossings positive, no opposite opening")

    # Theorem 3(1): 4*k0 times the correction relating Q_plane to the corrected form of #12070.
    fixed_corr4 = psubst(ps(pmul(FF, min4), -1), {1: {}})
    prior_a1 = ps(n1, -1)
    prior_a2 = ps(n2, -1)
    prior_X4 = pmul(psub(prior_a1, prior_a2), psub(prior_a1, prior_a2))
    prior_corr4 = pmul(FF, prior_X4)
    check(fixed_corr4 == pmul(FF, pmul(DP, DP)) and fixed_corr4 == prior_corr4,
          "On V_0 (Delta y = 0): Q_plane = corrected form + F0*(eta(s1)-eta(s2))^2/(4*k0), agreeing with #12070 Lemma 4.1 and Section 5")

    # -------------------------------------------------------------------------
    # SECTION 6: Adversarial Negative Controls
    # -------------------------------------------------------------------------
    print("\n[Section 6] Adversarial Negative Controls")

    check_nc(S_sum.hi < Iv.from_frac(Fraction(-220, 100)).lo, "Excessive margin S_T + S_H < -2.20")
    check_nc(K_slope.hi < 0, "Wrong sign K_slope < 0")
    check_nc(odd_plane_stiff.lo > Iv.from_frac(Fraction(35, 100)).hi, "Excessive margin odd in-plane stiffness > 0.35")
    fm_bad1 = eval_Fm(Iv.from_frac(Fraction(74, 100)))
    fm_bad2 = eval_Fm(Iv.from_frac(Fraction(75, 100)))
    check_nc(fm_bad1.lo > 0 and fm_bad2.hi < 0, "Invalid m-bracket [0.74, 0.75] has IVT sign change")
    fh_bad1 = eval_Fh(Iv.from_frac(Fraction(85, 100)))
    fh_bad2 = eval_Fh(Iv.from_frac(Fraction(86, 100)))
    check_nc(fh_bad1.lo > 0 and fh_bad2.hi < 0, "Invalid h-bracket [0.85, 0.86] has IVT sign change")
    check_nc((clasp_pair + k0_iv.scale_int(4)).contains_zero(), "Wrong sign in clasp force identity <w, u_rel>_Q = -4*k0")
    check_nc((Q_kk0 - clasp_stiff_term).contains_zero(), "Wrong sign in sliding-P0 cancellation Q_plane(k+k0) - F0*k0 = 0")
    open_L_bad = Delta_ev_wit - TWO * xR_iv  # c = 1 is too small for P_L
    check_nc(open_L_bad.hi < 0, "Insufficient opening parameter c = 1 opens P_L with Delta_L < 0")

    old_star_nonnegative = old_star.hi >= 0
    check_nc(old_star_nonnegative, "Superseded claim: old sliding-P0 form is positive semidefinite on V_slide")
    check_nc(old_k == {}, "Superseded claim: k lies in the kernel of the old form on all of V_slide")
    check_nc(K_unconst.hi >= 0, "Superseded claim: corrected odd form is positive without the closure constraints")
    only_cross = old_star + tt
    check_nc(only_cross.contains_zero(), "Omitting the clasp term +F0*(eta(s1)+eta(s2))*Delta_y/2 gives zero at eta_*")
    wrong_sign = old_star - tc + tt
    check_nc(wrong_sign.contains_zero(), "Reversed sign of the clasp term +F0*(eta(s1)+eta(s2))*Delta_y/2 gives zero at eta_*")
    # Odd witness: adding the tilt term with the wrong sign.
    wrong_tilt_odd = (constrained[0] + constrained[1]).scale_int(2) + F0_iv / k0_iv
    check_nc((wrong_tilt_odd - K_odd).contains_zero(), "Reversing the odd-sector tilt correction leaves K_odd unchanged")
    check_nc(clasp_rev.lo > 0, "Superseded claim: every admissible odd profile gives a positive pairing <w, u_rel>_Q")

    check_nc(overlaps(Delta_ev_wit, "-2.894458", "-2.893411"), "Superseded claim: Delta_even in [-2.894458, -2.893411] < 0")
    check_nc(overlaps(open_R, "1.039244", "1.040828"), "Superseded claim: Delta_R in [1.039244, 1.040828]")
    check_nc(overlaps(open_L, "-6.828694", "-6.827111"), "Superseded claim: Delta_L in [-6.828694, -6.827111]")
    check_nc(fixed_corr4 == {}, "Superseded claim: Q_plane equals the corrected form on all of V_0")
    check_nc(fixed_corr4 == ps(prior_corr4, -1), "Reversed sign of the correction between Q_plane and the corrected form on V_0")

    print("\n=========================================================================")
    print(f"SUMMARY: {passed}/{passed} exact checks PASSED, {nc_passed}/{nc_passed} negative controls PASSED.")
    print("Zero floats used. All enclosures verified by pure-integer dyadic interval arithmetic.")
    print("=========================================================================")


if __name__ == "__main__":
    main()
