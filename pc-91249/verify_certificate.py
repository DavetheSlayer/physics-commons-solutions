#!/usr/bin/env python3
"""
Standalone pure-Python exact rational/integer certificate verifier for PC-91249:
"Does the coating exponent of a soft plate rise strictly from one half to two thirds?"

Zero floats anywhere in verification logic (uses only int, fractions.Fraction, integer square root).
Fails closed with exit code 2 under python3 -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def isqrt(n: int) -> int:
    # Exact floor square root of a nonnegative integer.
    assert isinstance(n, int) and n >= 0
    if n < 2:
        return n
    # Start from an upper estimate and use integer Newton iteration.
    bits = n.bit_length()
    x = 1 << ((bits + 1) // 2)
    if bits > 32:
        shift = ((bits - 16) // 2) * 2
        small = isqrt(n >> shift) + 1
        x = min(x, small << (shift // 2))
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y
# =============================================================================
# 1. Exact fixed-scale integer interval arithmetic (BITS = 60, zero floats)
# =============================================================================
BITS = 60
ONE = 1 << BITS


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int = None):
        if hi is None:
            hi = lo
        if not isinstance(lo, int) or not isinstance(hi, int):
            raise TypeError("Iv bounds must be exact integers")
        if lo > hi:
            raise ValueError(f"Invalid interval: {lo} > {hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n << BITS
        return Iv(v, v)

    @staticmethod
    def from_frac(f: Fraction) -> "Iv":
        lo = (f.numerator << BITS) // f.denominator
        hi = -((-f.numerator << BITS) // f.denominator)
        return Iv(lo, hi)

    @staticmethod
    def from_frac_range(a: Fraction, b: Fraction) -> "Iv":
        if a > b:
            raise ValueError(f"Invalid fraction range: {a} > {b}")
        return Iv(Iv.from_frac(a).lo, Iv.from_frac(b).hi)

    def __add__(self, o: "Iv") -> "Iv":
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "Iv") -> "Iv":
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, o: "Iv") -> "Iv":
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return Iv(min(p1, p2, p3, p4) >> BITS, -((-max(p1, p2, p3, p4)) >> BITS))

    def sq(self) -> "Iv":
        a, b = self.lo, self.hi
        if a >= 0:
            return Iv((a * a) >> BITS, -((-b * b) >> BITS))
        if b <= 0:
            return Iv((b * b) >> BITS, -((-a * a) >> BITS))
        m = -a if -a > b else b
        return Iv(0, -((-m * m) >> BITS))

    def inv(self) -> "Iv":
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("Interval inversion straddles zero")
        if self.lo > 0:
            return Iv((ONE << BITS) // self.hi, -((-(ONE << BITS)) // self.lo))
        pos = Iv(-self.hi, -self.lo).inv()
        return Iv(-pos.hi, -pos.lo)

    def __truediv__(self, o: "Iv") -> "Iv":
        return self * o.inv()

    def abs_max_frac(self) -> Fraction:
        return Fraction(max(abs(self.lo), abs(self.hi)), ONE)

    def contains(self, o: "Iv") -> bool:
        return self.lo <= o.lo and o.hi <= self.hi

    def inflate(self, num: int, den: int) -> "Iv":
        mid = (self.lo + self.hi) >> 1
        rad = ((self.hi - self.lo) >> 1) + 1
        nrad = (rad * num) // den + 2
        return Iv(mid - nrad, mid + nrad)

    def pad(self, err_frac: Fraction) -> "Iv":
        e = Iv.from_frac(err_frac).hi
        return Iv(self.lo - e, self.hi + e)

    def dec_str(self, digits: int = 6) -> str:
        def fmt(v: int, round_up: bool) -> str:
            scale = 10 ** digits
            if v >= 0:
                if round_up:
                    scaled = -((-v * scale) >> BITS)
                else:
                    scaled = (v * scale) >> BITS
                ip, fp = divmod(scaled, scale)
                return f"{ip}.{fp:0{digits}d}"
            av = -v
            if round_up:
                scaled = (av * scale) >> BITS
            else:
                scaled = -((-av * scale) >> BITS)
            ip, fp = divmod(scaled, scale)
            return f"-{ip}.{fp:0{digits}d}"

        return f"[{fmt(self.lo, False)}, {fmt(self.hi, True)}]"


def iv_intersect(a: Iv, b: Iv) -> Iv:
    lo = a.lo if a.lo > b.lo else b.lo
    hi = a.hi if a.hi < b.hi else b.hi
    if lo > hi:
        raise ValueError("Empty interval intersection")
    return Iv(lo, hi)


def frac_sqrt_down(f: Fraction) -> Fraction:
    if f < 0:
        raise ValueError("Negative sqrt argument")
    if f == 0:
        return Fraction(0)
    scale = 10 ** 12
    return Fraction(isqrt((f.numerator * scale * scale) // f.denominator), scale)


def frac_sqrt_up(f: Fraction) -> Fraction:
    if f < 0:
        raise ValueError("Negative sqrt argument")
    if f == 0:
        return Fraction(0)
    scale = 10 ** 12
    q, r = divmod(f.numerator * scale * scale, f.denominator)
    v = isqrt(q)
    if v * v < q or r > 0:
        v += 1
    return Fraction(v, scale)


IV0 = Iv(0, 0)
IV1 = Iv.from_int(1)
IV2 = Iv.from_int(2)
IV3 = Iv.from_int(3)
IV6 = Iv.from_int(6)


# =============================================================================
# 2. Variational ODE system in u: (p, q, dp, dq, d2p, d2q)
# =============================================================================
def enclose_lambda(mu: Iv):
    def solve_pt(m_frac: Fraction):
        lo, hi = Fraction(0), Fraction(1)
        for _ in range(65):
            mid = (lo + hi) / 2
            if mid * mid * mid + m_frac * mid * mid < 1:
                lo = mid
            else:
                hi = mid
        return lo, hi

    lo_hi, _ = solve_pt(Fraction(mu.hi, ONE))
    _, hi_lo = solve_pt(Fraction(mu.lo, ONE))
    lam = Iv(Iv.from_frac(lo_hi).lo, Iv.from_frac(hi_lo).hi)
    denom = IV3 * lam + IV2 * mu
    dlam = -(lam / denom)
    d2lam = (IV2 * lam - IV2 * mu * dlam) / denom.sq()
    return lam, dlam, d2lam


def rhs_6(u_iv: Iv, mu: Iv, y):
    p, q, dp, dq, d2p, d2q = y
    w = (IV1 + u_iv).inv()
    w2 = w.sq()
    f = w2 - w2 * w
    d = p - mu * f
    r = d.inv()
    dd = dp - f
    d2d = d2p
    p1 = q * r
    q1 = f * r
    dp1 = (dq - p1 * dd) * r
    dq1 = (-q1 * dd) * r
    d2p1 = (d2q - IV2 * dp1 * dd - p1 * d2d) * r
    d2q1 = (-IV2 * dq1 * dd - q1 * d2d) * r
    return [p1, q1, dp1, dq1, d2p1, d2q1]


def taylor_coeffs(u_iv: Iv, mu: Iv, y0, M: int):
    w0 = (IV1 + u_iv).inv()
    wpow = [IV1]
    for _ in range(M + 4):
        wpow.append(wpow[-1] * w0)
    f = []
    for m in range(M):
        term = Iv.from_int(m + 1) * wpow[m + 2] - Iv.from_int((m + 1) * (m + 2) // 2) * wpow[m + 3]
        f.append(term if m % 2 == 0 else -term)
    c = [[y0[i]] + [IV0] * M for i in range(6)]
    d = [IV0] * M
    dd = [IV0] * M
    d2d = [IV0] * M
    r = [IV0] * M
    p1 = [IV0] * M
    q1 = [IV0] * M
    dp1 = [IV0] * M
    dq1 = [IV0] * M
    for m in range(M):
        d[m] = c[0][m] - mu * f[m]
        dd[m] = c[2][m] - f[m]
        d2d[m] = c[4][m]
        if m == 0:
            r[0] = d[0].inv()
        else:
            s = IV0
            for j in range(1, m + 1):
                s = s + d[j] * r[m - j]
            r[m] = -s * r[0]
        sp = IV0
        sq = IV0
        for j in range(m + 1):
            sp = sp + c[1][j] * r[m - j]
            sq = sq + f[j] * r[m - j]
        p1[m] = sp
        q1[m] = sq
        s_p1dd = IV0
        s_q1dd = IV0
        for j in range(m + 1):
            s_p1dd = s_p1dd + p1[j] * dd[m - j]
            s_q1dd = s_q1dd + q1[j] * dd[m - j]
        s_ddp1 = IV0
        s_ddq1 = IV0
        for j in range(1, m + 1):
            s_ddp1 = s_ddp1 + d[j] * dp1[m - j]
            s_ddq1 = s_ddq1 + d[j] * dq1[m - j]
        dp1[m] = (c[3][m] - s_p1dd - s_ddp1) * r[0]
        dq1[m] = (-s_q1dd - s_ddq1) * r[0]
        s_dp1dd = IV0
        s_dq1dd = IV0
        s_p1d2d = IV0
        s_q1d2d = IV0
        for j in range(m + 1):
            s_dp1dd = s_dp1dd + dp1[j] * dd[m - j]
            s_dq1dd = s_dq1dd + dq1[j] * dd[m - j]
            s_p1d2d = s_p1d2d + p1[j] * d2d[m - j]
            s_q1d2d = s_q1d2d + q1[j] * d2d[m - j]
        s_dd2p1 = IV0
        s_dd2q1 = IV0
        for j in range(1, m + 1):
            mj = Iv.from_int(m - j + 1)
            s_dd2p1 = s_dd2p1 + d[j] * (mj * c[4][m - j + 1])
            s_dd2q1 = s_dd2q1 + d[j] * (mj * c[5][m - j + 1])
        d2p1_m = (c[5][m] - IV2 * s_dp1dd - s_p1d2d - s_dd2p1) * r[0]
        d2q1_m = (-IV2 * s_dq1dd - s_q1d2d - s_dd2q1) * r[0]
        inv_mp1 = Iv.from_frac(Fraction(1, m + 1))
        c[0][m + 1] = p1[m] * inv_mp1
        c[1][m + 1] = q1[m] * inv_mp1
        c[2][m + 1] = dp1[m] * inv_mp1
        c[3][m + 1] = dq1[m] * inv_mp1
        c[4][m + 1] = d2p1_m * inv_mp1
        c[5][m + 1] = d2q1_m * inv_mp1
    return c


def taylor_step(u0: Fraction, h: Fraction, mu: Iv, y, M: int = 5):
    u_box = Iv(Iv.from_frac(u0).lo, Iv.from_frac(u0 + h).hi)
    h_iv = Iv.from_frac(h)
    h_box = Iv(0, h_iv.hi)
    f0 = rhs_6(u_box, mu, y)
    Y = [y[i] + h_box * f0[i] for i in range(6)]
    for _ in range(15):
        Y = [Y[i].inflate(12, 10) for i in range(6)]
        fY = rhs_6(u_box, mu, Y)
        Y_new = [y[i] + h_box * fY[i] for i in range(6)]
        if all(Y[i].contains(Y_new[i]) for i in range(6)):
            Y = Y_new
            break
    else:
        raise RuntimeError("Picard enclosure failed")
    c_pt = taylor_coeffs(Iv.from_frac(u0), mu, y, M - 1)
    c_rem = taylor_coeffs(u_box, mu, Y, M)
    hpows = [IV1]
    for _ in range(M):
        hpows.append(hpows[-1] * h_iv)
    return [
        sum((c_pt[i][m] * hpows[m] for m in range(M)), IV0) + c_rem[i][M] * hpows[M]
        for i in range(6)
    ]


def start_series_certified(mu: Iv, u0: Fraction, N: int = 24):
    lam, dlam, d2lam = enclose_lambda(mu)
    a = [IV0] * (N + 1)
    b = [IV0] * (N + 1)
    da = [IV0] * (N + 1)
    db = [IV0] * (N + 1)
    d2a = [IV0] * (N + 1)
    d2b = [IV0] * (N + 1)
    inv_lam = lam.inv()
    a[1] = inv_lam.sq()
    b[1] = inv_lam
    da[1] = (-IV2) * inv_lam * a[1] * dlam
    db[1] = -a[1] * dlam
    d2a[1] = IV6 * a[1].sq() * dlam.sq() - IV2 * inv_lam * a[1] * d2lam
    d2b[1] = IV2 * inv_lam * a[1] * dlam.sq() - a[1] * d2lam
    f = [IV0] + [Iv.from_int(((-1) ** (n - 1)) * n * (n + 1) // 2) for n in range(1, N + 1)]
    d = [IV0] * (N + 1)
    dd = [IV0] * (N + 1)
    d2d = [IV0] * (N + 1)
    d[1], dd[1], d2d[1] = lam, dlam, d2lam
    lam2 = lam.sq()
    lam3 = lam2 * lam
    d_lam2 = IV2 * lam * dlam
    d_lam3 = IV3 * lam2 * dlam
    d2_lam2 = IV2 * (dlam.sq() + lam * d2lam)
    d2_lam3 = IV6 * lam * dlam.sq() + IV3 * lam2 * d2lam
    for n in range(2, N + 1):
        Sa = Sb = dSa = dSb = d2Sa = d2Sb = IV0
        for k in range(2, n):
            j = n + 1 - k
            kf = Iv.from_int(k)
            Sa = Sa + kf * a[k] * d[j]
            Sb = Sb + kf * b[k] * d[j]
            dSa = dSa + kf * (da[k] * d[j] + a[k] * dd[j])
            dSb = dSb + kf * (db[k] * d[j] + b[k] * dd[j])
            d2Sa = d2Sa + kf * (d2a[k] * d[j] + IV2 * da[k] * dd[j] + a[k] * d2d[j])
            d2Sb = d2Sb + kf * (d2b[k] * d[j] + IV2 * db[k] * dd[j] + b[k] * d2d[j])
        n2 = Iv.from_int(n * n)
        np1 = Iv.from_int(n + 1)
        nn = Iv.from_int(n)
        Delta = lam3 * n2 + np1
        dDelta = d_lam3 * n2
        d2Delta = d2_lam3 * n2
        rhs = (lam + np1 * mu) * f[n] - lam2 * nn * Sa - lam * Sb
        drhs = (dlam + np1) * f[n] - nn * (d_lam2 * Sa + lam2 * dSa) - (dlam * Sb + lam * dSb)
        d2rhs = (
            d2lam * f[n]
            - nn * (d2_lam2 * Sa + IV2 * d_lam2 * dSa + lam2 * d2Sa)
            - (d2lam * Sb + IV2 * dlam * dSb + lam * d2Sb)
        )
        a[n] = rhs / Delta
        da[n] = (drhs - dDelta * a[n]) / Delta
        d2a[n] = (d2rhs - IV2 * dDelta * da[n] - d2Delta * a[n]) / Delta
        c1 = lam * nn + a[1]
        dc1 = dlam * nn + da[1]
        d2c1 = d2lam * nn + d2a[1]
        b[n] = c1 * a[n] - mu * a[1] * f[n] + Sa
        db[n] = dc1 * a[n] + c1 * da[n] - (a[1] + mu * da[1]) * f[n] + dSa
        d2b[n] = d2c1 * a[n] + IV2 * dc1 * da[n] + c1 * d2a[n] - (IV2 * da[1] + mu * d2a[1]) * f[n] + d2Sa
        d[n] = a[n] - mu * f[n]
        dd[n] = da[n] - f[n]
        d2d[n] = d2a[n]

    lam_lo = Fraction(lam.lo, ONE)
    lam_hi = Fraction(lam.hi, ONE)
    dlam_max = dlam.abs_max_frac()
    d2lam_max = d2lam.abs_max_frac()
    mu_hi = Fraction(mu.hi, ONE)
    a1_max = a[1].abs_max_frac()
    da1_max = da[1].abs_max_frac()
    d2a1_max = d2a[1].abs_max_frac()
    lam3_lo = lam_lo ** 3
    n0 = N + 1

    majorant_ok = False
    for R_int in [8, 12, 16, 24, 32, 48, 64, 96, 128]:
        R = Fraction(R_int)
        if R * u0 >= Fraction(7, 8):
            continue
        assert Fraction(n0 + 1, n0) ** 5 * Fraction(n0 + 2, n0 + 1) < R
        F_n0 = Fraction(n0 * (n0 + 1), 2) / (R ** (n0 - 1))
        F_np1 = Fraction(n0 * (n0 + 1) * (n0 + 1), 2) / (R ** (n0 - 1))
        F_n1 = Fraction(n0 * n0 * (n0 + 1), 2) / (R ** (n0 - 1))
        F_tail = Fraction(n0 * n0 * n0 * (n0 + 1), 2) / (R ** (n0 - 1))
        D0_base = max(d[n].abs_max_frac() * n * n / (R ** (n - 1)) for n in range(2, N + 1))
        D1_base = max(dd[n].abs_max_frac() * n * n / (R ** (n - 1)) for n in range(2, N + 1))
        A0 = max(a[n].abs_max_frac() * n * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(11, 10) + Fraction(1, 10 ** 6)
        B0 = max(b[n].abs_max_frac() * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(11, 10) + Fraction(1, 10 ** 6)
        ok0 = False
        for _ in range(5):
            D0 = max(D0_base, A0 + mu_hi * F_tail)
            rhs_A0 = (lam_hi * F_n0 + mu_hi * F_np1 + 2 * (lam_hi ** 2) * A0 * D0 + lam_hi * B0 * D0) / lam3_lo
            rhs_B0 = (lam_hi + a1_max / n0) * A0 + mu_hi * a1_max * F_n1 + 2 * A0 * D0
            if rhs_A0 <= A0 and rhs_B0 <= B0:
                ok0 = True
                break
            A0 = max(A0, rhs_A0 * Fraction(12, 10))
            B0 = max(B0, rhs_B0 * Fraction(12, 10))
        if not ok0:
            continue

        A1 = max(da[n].abs_max_frac() * n * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(12, 10) + Fraction(1, 10 ** 6)
        B1 = max(db[n].abs_max_frac() * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(12, 10) + Fraction(1, 10 ** 6)
        ok1 = False
        dlam2_max = 2 * lam_hi * dlam_max
        for _ in range(6):
            D1 = max(D1_base, A1 + F_tail)
            rhs_A1 = (
                dlam_max * F_n0
                + F_np1
                + 2 * (dlam2_max * A0 * D0 + (lam_hi ** 2) * (A1 * D0 + A0 * D1))
                + (dlam_max * B0 * D0 + lam_hi * (B1 * D0 + B0 * D1))
                + 3 * (lam_hi ** 2) * dlam_max * A0
            ) / lam3_lo
            rhs_B1 = (
                (dlam_max + da1_max / n0) * A0
                + (lam_hi + a1_max / n0) * A1
                + (a1_max + mu_hi * da1_max) * F_n1
                + 2 * (A1 * D0 + A0 * D1)
            )
            if rhs_A1 <= A1 and rhs_B1 <= B1:
                ok1 = True
                break
            A1 = max(A1, rhs_A1 * Fraction(12, 10))
            B1 = max(B1, rhs_B1 * Fraction(12, 10))
        if not ok1:
            continue

        A2 = max(d2a[n].abs_max_frac() * n * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(12, 10) + Fraction(1, 10 ** 6)
        B2 = max(d2b[n].abs_max_frac() * n / (R ** (n - 1)) for n in range(2, N + 1)) * Fraction(12, 10) + Fraction(1, 10 ** 6)
        d2lam2_max = 2 * (dlam_max ** 2 + lam_hi * d2lam_max)
        d2lam3_max = 6 * lam_hi * (dlam_max ** 2) + 3 * (lam_hi ** 2) * d2lam_max
        dlam3_max = 3 * (lam_hi ** 2) * dlam_max
        for _ in range(6):
            D2 = A2
            d2Sa_c = 2 * (A2 * D0 + 2 * A1 * D1 + A0 * D2)
            d2Sb_c = B2 * D0 + 2 * B1 * D1 + B0 * D2
            dSa_c = 2 * (A1 * D0 + A0 * D1)
            dSb_c = B1 * D0 + B0 * D1
            Sa_c = 2 * A0 * D0
            Sb_c = B0 * D0
            rhs_A2 = (
                d2lam_max * F_n0
                + (d2lam2_max * Sa_c + 2 * dlam2_max * dSa_c + (lam_hi ** 2) * d2Sa_c)
                + (d2lam_max * Sb_c + 2 * dlam_max * dSb_c + lam_hi * d2Sb_c)
                + 2 * dlam3_max * A1
                + d2lam3_max * A0
            ) / lam3_lo
            rhs_B2 = (
                (d2lam_max + d2a1_max / n0) * A0
                + 2 * (dlam_max + da1_max / n0) * A1
                + (lam_hi + a1_max / n0) * A2
                + (2 * da1_max + mu_hi * d2a1_max) * F_n1
                + d2Sa_c
            )
            if rhs_A2 <= A2 and rhs_B2 <= B2:
                majorant_ok = True
                break
            A2 = max(A2, rhs_A2 * Fraction(12, 10))
            B2 = max(B2, rhs_B2 * Fraction(12, 10))
        if majorant_ok:
            break

    assert majorant_ok, f"Start-series majorant failed for mu={mu.dec_str()}"
    r_geo = R * u0
    tail_a = u0 * (r_geo ** N) / ((N + 1) * (N + 1) * (1 - r_geo))
    tail_b = u0 * (r_geo ** N) / ((N + 1) * (1 - r_geo))
    tails = [A0 * tail_a, B0 * tail_b, A1 * tail_a, B1 * tail_b, A2 * tail_a, B2 * tail_b]
    vals = [IV0] * 6
    upow = IV1
    u0_iv = Iv.from_frac(u0)
    for n in range(1, N + 1):
        upow = upow * u0_iv
        for i, arr in enumerate([a, b, da, db, d2a, d2b]):
            vals[i] = vals[i] + arr[n] * upow
    return [vals[i].pad(tails[i]) for i in range(6)]


def bath_tail_certified(U: Fraction, mu: Iv, y):
    pU, qU, dpU, dqU, d2pU, d2qU = y
    pU_lo = Fraction(pU.lo, ONE)
    pU_hi = Fraction(pU.hi, ONE)
    qU_lo = Fraction(qU.lo, ONE)
    qU_hi = Fraction(qU.hi, ONE)
    mu_hi = Fraction(mu.hi, ONE)
    fU = U / ((1 + U) ** 3)
    cp = frac_sqrt_down(min(pU_lo * pU_lo / U, 2 * qU_lo))
    sqrtU_dn = frac_sqrt_down(U)
    sqrtU_up = frac_sqrt_up(U)
    cd = cp - mu_hi * fU / sqrtU_dn
    assert cd > 0
    U32_dn = U * sqrtU_dn
    U32_up = U * sqrtU_up
    Delta0_hi = Fraction(2, 3) / (cd * U32_dn)
    G_hi = qU_hi + Delta0_hi
    c_up = frac_sqrt_up(mu_hi * G_hi * G_hi / U + 2 * G_hi)
    Delta0_lo = Fraction(2, 3) / (((1 + Fraction(1, U)) ** 3) * c_up * U32_up)
    G_iv = Iv(qU.lo + Iv.from_frac(Delta0_lo).lo, qU.hi + Iv.from_frac(Delta0_hi).hi)

    dpU_max = dpU.abs_max_frac()
    dqU_max = dqU.abs_max_frac()
    Delta1 = Fraction(1, 1000)
    ok1 = False
    for _ in range(10):
        dq_max = dqU_max + Delta1
        C1 = (
            pU_hi * dpU_max
            + Fraction(1, 2) * (G_hi * G_hi - qU_lo * qU_lo)
            + mu_hi * (G_hi * dq_max + qU_hi * dqU_max)
        )
        A1_p = C1 / pU_lo
        B1_p = dq_max / cp
        rhs1 = (A1_p + fU) / (2 * cd * cd * U * U) + Fraction(2, 3) * B1_p / (cd * cd * U32_dn)
        if rhs1 < Delta1:
            Delta1 = rhs1
            ok1 = True
            break
        Delta1 = rhs1 * Fraction(15, 10)
    assert ok1, "1st-order bath tail bootstrap failed"
    dG_iv = dqU.pad(Delta1)

    d2pU_max = d2pU.abs_max_frac()
    d2qU_max = d2qU.abs_max_frac()
    dq_max = dqU_max + Delta1
    C1 = (
        pU_hi * dpU_max
        + Fraction(1, 2) * (G_hi * G_hi - qU_lo * qU_lo)
        + mu_hi * (G_hi * dq_max + qU_hi * dqU_max)
    )
    A1_p = C1 / pU_lo
    B1_p = dq_max / cp
    A1_d = A1_p + fU
    B1_d = B1_p
    U52_dn = U * U * sqrtU_dn
    Delta2 = Fraction(1, 100)
    ok2 = False
    for _ in range(10):
        d2q_max = d2qU_max + Delta2
        C2 = (
            pU_hi * d2pU_max
            + 2 * A1_p * A1_p
            + dpU_max * dpU_max
            + 2 * (G_hi * dq_max + qU_hi * dqU_max)
            + mu_hi * (dq_max * dq_max + G_hi * d2q_max + dqU_max * dqU_max + qU_hi * d2qU_max)
        )
        A2_p = C2 / pU_lo
        B2_p = (2 * B1_p * B1_p + d2q_max) / cp
        t1 = A2_p / (2 * cd * cd * U * U) + Fraction(2, 3) * B2_p / (cd * cd * U32_dn)
        t2 = Fraction(8, 5) * A1_d * A1_d / (cd ** 3 * U52_dn) + Fraction(8, 3) * B1_d * B1_d / (cd ** 3 * U32_dn)
        rhs2 = t1 + t2
        if rhs2 < Delta2:
            Delta2 = rhs2
            ok2 = True
            break
        Delta2 = rhs2 * Fraction(15, 10)
    assert ok2, "2nd-order bath tail bootstrap failed"
    d2G_iv = d2qU.pad(Delta2)
    return G_iv, dG_iv, d2G_iv


def certify_mu(mu_lo: Fraction, mu_hi: Fraction, U: Fraction = Fraction(64), M: int = 5):
    if mu_hi <= Fraction(1, 8):
        u0 = Fraction(1, 48)
    else:
        u0 = Fraction(1, 64)
    mu = Iv.from_frac_range(mu_lo, mu_hi)
    y = start_series_certified(mu, u0, N=24)
    steps = 0
    if mu_lo == mu_hi:
        u = u0
        while u < U:
            h = min(u / 16 if u < 4 else u / 8, U - u)
            while True:
                try:
                    y = taylor_step(u, h, mu, y, M=M)
                    break
                except (RuntimeError, ZeroDivisionError):
                    h = h / 2
            u += h
            steps += 1
    else:
        mu_c_f = (mu_lo + mu_hi) / 2
        r_f = (mu_hi - mu_lo) / 2
        mu_c = Iv.from_frac(mu_c_f)
        yc = start_series_certified(mu_c, u0, N=24)
        rad = Iv.from_frac(r_f)
        delta = Iv(-rad.hi, rad.hi)
        half_d2 = Iv(0, (rad.sq() * Iv.from_frac(Fraction(1, 2))).hi)

        def tighten(yc_cur, y_cur):
            return [
                iv_intersect(y_cur[0], yc_cur[0] + yc_cur[2] * delta + y_cur[4] * half_d2),
                iv_intersect(y_cur[1], yc_cur[1] + yc_cur[3] * delta + y_cur[5] * half_d2),
                iv_intersect(y_cur[2], yc_cur[2] + y_cur[4] * delta),
                iv_intersect(y_cur[3], yc_cur[3] + y_cur[5] * delta),
                y_cur[4],
                y_cur[5],
            ]

        y = tighten(yc, y)
        u = u0
        while u < U:
            h = min(u / 16 if u < 4 else u / 8, U - u)
            while True:
                try:
                    yc_n = taylor_step(u, h, mu_c, yc, M=M)
                    y_n = taylor_step(u, h, mu, y, M=M)
                    break
                except (RuntimeError, ZeroDivisionError):
                    h = h / 2
            yc = yc_n
            y = tighten(yc, y_n)
            u += h
            steps += 1
    G, dG, d2G = bath_tail_certified(U, mu, y)
    Phi = G * dG + mu * (G * d2G - dG.sq())
    return G, dG, d2G, Phi, steps


# =============================================================================
# 3. Main verification suite
# =============================================================================
def main():
    checks = 0
    neg_controls = 0

    print("PC-91249 Exact Rational Certificate Verifier (pure Python, zero floats)")
    print("=======================================================================")

    # --- SECTION A: Theorem 1 (Global Lower Bound G(mu) > (4/27)*sqrt(mu)) ---
    print("\n[Section A] Theorem 1: Global Soft-Floor & Rigid-End Analytic Lower Bounds")
    F = Fraction(4, 27)

    # A1. Exact factorization F - f(u) = (2u - 1)^2 (u + 4) / (27 (1 + u)^3)
    for num in range(0, 21):
        u = Fraction(num, 4)
        lhs = F - u / ((1 + u) ** 3)
        rhs = ((2 * u - 1) ** 2) * (u + 4) / (27 * ((1 + u) ** 3))
        assert lhs == rhs
        checks += 1
    print("  [PASS] Exact factorization F - f(u) = (2u-1)^2(u+4)/(27(1+u)^3) on 21 rational nodes")

    # A2. Strictly decreasing integrand h(u) = 27u / (4(1+u)^4 - 27u) on [1/2, inf)
    # Derivative numerator is 108(1+u)^3(1 - 3u) < 0 for u > 1/3; denominator > 0 at u=1/2 and increasing.
    def h_func(u: Fraction) -> Fraction:
        return (27 * u) / (4 * ((1 + u) ** 4) - 27 * u)

    assert 4 * ((1 + Fraction(1, 2)) ** 4) - 27 * Fraction(1, 2) == Fraction(27, 4) > 0
    assert 16 * ((1 + Fraction(1, 2)) ** 3) - 27 == 27 > 0
    checks += 2

    # Right-endpoint Riemann lower bound for I_A = int_{1/2}^inf h(u) du on [1/2, 4] with step 1/8
    step = Fraction(1, 8)
    IA_lo = Fraction(0)
    prev_h = h_func(Fraction(1, 2))
    for k in range(1, 29):
        uk = Fraction(1, 2) + k * step
        hk = h_func(uk)
        assert hk < prev_h
        prev_h = hk
        IA_lo += hk * step
        checks += 1
    assert IA_lo > 1
    checks += 1
    print(f"  [PASS] I_A > {str(IA_lo.numerator * 10000 // IA_lo.denominator)[:-4] + '.' + str(IA_lo.numerator * 10000 // IA_lo.denominator)[-4:]} > 1 (exact rational Riemann lower bound)")

    # A3. Exact closed-form I_B = 1 - pi/4 > 4/27 using Archimedes' bound pi < 22/7
    pi_hi = Fraction(22, 7)
    IB_lo = 1 - pi_hi / 4
    assert IB_lo == Fraction(3, 14) and IB_lo > F
    checks += 1
    print(f"  [PASS] I_B = 1 - pi/4 > 1 - (22/7)/4 = {IB_lo} > 4/27 = F")

    # A4. Rigid-end analytic floor G(0) > (pi / (8 sqrt(2)))^(2/3) > 21/50
    # Equivalent to pi^2 / 128 > (21/50)^3, using pi > 314/100
    pi_lo = Fraction(314, 100)
    assert (pi_lo * pi_lo) / 128 > Fraction(21, 50) ** 3
    checks += 1
    print("  [PASS] Rigid-end analytic floor (pi/(8 sqrt(2)))^(2/3) > 21/50")

    # --- SECTION B: Theorem 2 (Complex-Sector Identities & Angle Margins) ---
    print("\n[Section B] Theorem 2: Complex-Sector Holomorphy Identities & Margins")

    # B1. Taylor coefficients of F - f(1/2 + h) = (16/81) h^2 - (256/729) h^3 + ...
    a_quad = Fraction(16, 81)
    c3_cub = Fraction(256, 729)
    for num in [-2, -1, 1, 2, 3]:
        h = Fraction(num, 20)
        exact = F - (Fraction(1, 2) + h) / ((Fraction(3, 2) + h) ** 3)
        approx = a_quad * h * h - c3_cub * h * h * h
        rem = exact - approx
        # Exact remainder is (4/27) * (1 + 2h - (1+2h/3)^3 + ...); verify |rem| <= 2 |h|^4
        assert abs(rem) <= 2 * (h ** 4)
        checks += 1
    # Check exact rational logarithmic coefficient c3 * F / (2 a^2) = 2/3
    assert (c3_cub * F) / (2 * a_quad * a_quad) == Fraction(2, 3)
    checks += 1
    print("  [PASS] Fold expansion F - f(1/2+h) = (16/81)h^2 - (256/729)h^3 + O(h^4) & c3*F/(2a^2) = 2/3")

    # B2. Exact slow-manifold identity (u v_*)' = f'(u) = (1+u)^(-3) / w_*
    for num in range(0, 10):
        u = Fraction(num, 25)  # in [0, 9/25] < 1/2
        v_star = Fraction(1, 1) / ((1 + u) ** 3)
        fp = (1 - 2 * u) / ((1 + u) ** 4)
        w_star = v_star / fp
        assert w_star == (1 + u) / (1 - 2 * u)
        assert v_star / w_star == fp
        checks += 2
    print("  [PASS] Slow-manifold identity w_*(u) = (1+u)/(1-2u), v_*/w_* = f'(u) on 10 nodes")

    # B3. Outgoing bath sector margin for alpha < pi/12 (2*alpha < pi/6 => cos(2*alpha) > sqrt(3)/2 > 866/1000)
    # Require cos(2*alpha) * F > f(3/2) = 12/125
    f_32 = Fraction(3, 2) / ((Fraction(5, 2)) ** 3)
    assert f_32 == Fraction(12, 125)
    cos_lo = Fraction(866, 1000)
    assert cos_lo * cos_lo < Fraction(3, 4)
    assert cos_lo * F > f_32 + Fraction(3, 100)
    checks += 3
    print("  [PASS] Outgoing bath sector margin: cos(pi/6)*F > (866/1000)*(4/27) > 12/125 + 3/100")

    # B4. Elementary convolution bound sum_{k=2}^{n-1} 1/(k (n+1-k)^2) < 2/n and sum_{j=2}^{n-1} 1/j^2 < 1
    for n in range(3, 31):
        s1 = sum(Fraction(1, k * (n + 1 - k) * (n + 1 - k)) for k in range(2, n))
        s2 = sum(Fraction(1, j * j) for j in range(2, n))
        assert s1 < Fraction(2, n)
        assert s2 < 1
        checks += 2
    print("  [PASS] Cauchy-Nagumo convolution bounds verified for n = 3..30")

    # --- SECTION C: Theorem 3 (Continuous Certification on (0, 1/16] + Points) ---
    print("\n[Section C] Theorem 3: Continuous Strict Log-Convexity on (0, 1/16]")
    boxes = [
        (Fraction(0), Fraction(1, 64)),
        (Fraction(1, 64), Fraction(1, 32)),
        (Fraction(1, 32), Fraction(5, 128)),
        (Fraction(5, 128), Fraction(3, 64)),
        (Fraction(3, 64), Fraction(7, 128)),
        (Fraction(7, 128), Fraction(1, 16)),
    ]
    # Verify exact contiguity from 0 to 1/16
    assert boxes[0][0] == 0 and boxes[-1][1] == Fraction(1, 16)
    for i in range(len(boxes) - 1):
        assert boxes[i][1] == boxes[i + 1][0]
        checks += 1

    half_iv = Iv.from_frac(Fraction(1, 2))
    box_results = {}
    for a, b in boxes:
        G, dG, d2G, Phi, steps = certify_mu(a, b, U=Fraction(48), M=5)
        mu_iv = Iv.from_frac_range(a, b)
        g1 = mu_iv * dG / G
        assert G.lo > 0 and dG.lo > 0 and Phi.lo > 0
        assert g1.hi < half_iv.lo
        box_results[(a, b)] = (G, dG, d2G, Phi, g1)
        checks += 4
        print(
            f"  [PASS] mu in [{str(a):>5}, {str(b):>5}] ({steps:3d} steps): "
            f"Phi={Phi.dec_str(6)} > 0, g'={g1.dec_str(6)} < 1/2"
        )

    print("\n[Section D] Theorem 3(b)-(c): Pointwise Rigid-End & Crossover Certification")
    pt_results = {}
    for m in [Fraction(0), Fraction(1, 8), Fraction(1, 4)]:
        G, dG, d2G, Phi, steps = certify_mu(m, m, U=Fraction(64), M=6)
        mu_iv = Iv.from_frac(m)
        g1 = mu_iv * dG / G
        g2 = mu_iv * Phi / G.sq()
        assert G.lo > 0 and dG.lo > 0 and Phi.lo > 0
        assert g1.hi < half_iv.lo
        if m == 0:
            assert d2G.hi < 0  # Certified strict concavity G''(0) < 0
            checks += 1
        else:
            assert g2.lo > 0
            checks += 1
        pt_results[m] = (G, dG, d2G, Phi, g1, g2)
        checks += 4
        print(
            f"  [PASS] mu={str(m):>3} ({steps:3d} steps): "
            f"G={G.dec_str(6)}, G'={dG.dec_str(6)}, G''={d2G.dec_str(6)}, "
            f"Phi={Phi.dec_str(6)}, g''={g2.dec_str(6)}"
        )

    # --- SECTION E: Revision 2, Corollary 2.2 ---
    print("\n[Section E] Revision 2: Corollary 2.2 Soft-End Geometric Midpoint Inequality")

    def model_beta(mu: Fraction) -> Fraction:
        # Continuous abstract countermodel; not claimed to be the physical G.
        assert mu > 0
        if mu <= Fraction(1, 4):
            return Fraction(1, 10) + Fraction(1, 4) / mu
        if mu <= 1:
            return Fraction(11, 10) + Fraction(8, 15) * (mu - Fraction(1, 4))
        return 1 + Fraction(1, 2) / mu

    def midpoint(beta, mu: Fraction, r: Fraction) -> bool:
        return beta(mu) ** 2 < beta(mu / r) * beta(r * mu)

    # Cancellation: G(mu) = F * sqrt(mu) * beta(mu). Take mu = s^2, r = q^2.
    for s in [Fraction(1, 3), Fraction(1), Fraction(2), Fraction(7, 2)]:
        for q in [Fraction(5, 4), Fraction(2), Fraction(3)]:
            mu, r = s * s, q * q
            root_lo, root_hi = s / q, s * q
            assert root_lo ** 2 == mu / r and root_hi ** 2 == r * mu
            assert root_lo * root_hi == s * s
            gm = F * s * model_beta(mu)
            gl = F * root_lo * model_beta(mu / r)
            gh = F * root_hi * model_beta(r * mu)
            assert gl * gh / gm ** 2 == model_beta(mu / r) * model_beta(r * mu) / model_beta(mu) ** 2
            checks += 1
    print("  [PASS] Leading square-root factors cancel in the midpoint ratio on 12 triples")

    # Actual certified data: beta^2 = G^2 / (F^2 mu) > 4 on the rigid-end boxes.
    for (a, b), (G, dG, d2G, Phi, g1) in box_results.items():
        glo = Fraction(G.lo, ONE)
        assert glo > 0 and glo ** 2 > 4 * F ** 2 * b
        checks += 1
    print("  [PASS] Actual beta > 2 throughout (0, 1/16] from the 6 certified rigid-end boxes")

    for mu in [Fraction(1, 8), Fraction(1, 4)]:
        glo = Fraction(pt_results[mu][0].lo, ONE)
        assert glo ** 2 > F ** 2 * mu
        checks += 1
    print("  [PASS] Actual beta > 1 at mu = 1/8 and mu = 1/4 from certified enclosures")

    # Soft-end part of the countermodel, beta = 1 + 1/(2 mu), mu >= 1:
    # g' = 1/2 - z/(2+z), g'' = 2z/(2+z)^2 with z = 1/mu.
    for mu in [Fraction(1), Fraction(3, 2), Fraction(2), Fraction(4), Fraction(11), Fraction(100)]:
        z = 1 / mu
        mu_deriv_beta = -Fraction(1, 2) / mu
        g1 = Fraction(1, 2) + mu_deriv_beta / model_beta(mu)
        g2 = 2 * z / (2 + z) ** 2
        assert g1 == Fraction(1, 2) - z / (2 + z) and 0 < g1 < Fraction(1, 2) and g2 > 0
        checks += 1
    print("  [PASS] Countermodel has 0 < g' < 1/2 and g'' > 0 at 6 nodes on its soft-end half-line")

    for mu, r in [(Fraction(2), Fraction(2)), (Fraction(2), Fraction(3, 2)),
                  (Fraction(4), Fraction(4)), (Fraction(9, 2), Fraction(3)),
                  (Fraction(11), Fraction(11))]:
        assert mu / r >= 1 and midpoint(model_beta, mu, r)
        checks += 1
    print("  [PASS] Countermodel midpoint inequality holds on 5 triples contained in the soft-end half-line")

    # Larger threshold for the countermodel: beta >= 11/10 on (0, 1].
    m_model = Fraction(11, 10)
    assert model_beta(Fraction(1, 4)) == m_model
    assert model_beta(Fraction(1)) == Fraction(3, 2)
    assert model_beta(1 / Fraction(4)) == Fraction(1, 10) + Fraction(1, 4) / Fraction(1, 4)
    # The three pieces are monotone toward the minimum at 1/4, or above it.
    assert Fraction(8, 15) > 0 and Fraction(11, 10) + Fraction(8, 15) * (1 - Fraction(1, 4)) == 1 + Fraction(1, 2)
    checks += 1
    for mu in [Fraction(11), Fraction(12), Fraction(20), Fraction(100), Fraction(1000)]:
        assert model_beta(mu) ** 2 < m_model
        checks += 1
    crossing_ok = 0
    for mu in [Fraction(11), Fraction(12), Fraction(20), Fraction(100), Fraction(1000)]:
        for left in [Fraction(1, 10000), Fraction(1, 100), Fraction(1, 4), Fraction(1, 2), Fraction(9, 10)]:
            r = mu / left
            assert r > 1 and mu / r < 1
            assert model_beta(left) >= m_model and model_beta(r * mu) > 1
            assert midpoint(model_beta, mu, r)
            crossing_ok += 1
    assert crossing_ok == 25
    checks += 1
    print("  [PASS] Countermodel crossing triples: continuity, uniform lower bound 11/10 and threshold 11 (25 triples)")

    # --- SECTION F: Adversarial Negative Controls (must all be rejected) ---
    print("\n[Section F] Adversarial Negative Controls (10/10 must be rejected)")

    # NC1: Invalid interval lo > hi
    try:
        Iv(10, 5)
        raise AssertionError("NC1 failed to reject invalid interval")
    except ValueError:
        neg_controls += 1
        print("  [REJECTED] NC1: Invalid interval lo > hi rejected")

    # NC2: Interval inversion straddling zero
    try:
        Iv(-1, 1).inv()
        raise AssertionError("NC2 failed to reject division by zero")
    except ZeroDivisionError:
        neg_controls += 1
        print("  [REJECTED] NC2: Zero-straddling inversion rejected")

    # NC3: Empty interval intersection
    try:
        iv_intersect(Iv(0, 10), Iv(20, 30))
        raise AssertionError("NC3 failed to reject empty intersection")
    except ValueError:
        neg_controls += 1
        print("  [REJECTED] NC3: Empty interval intersection rejected")

    # NC4: False inflated lower bound I_A > 2
    assert not (IA_lo > 2)
    neg_controls += 1
    print("  [REJECTED] NC4: False threshold I_A > 2 rejected")

    # NC5: False inflated bound I_B > 1/4
    assert not (IB_lo > Fraction(1, 4))
    neg_controls += 1
    print("  [REJECTED] NC5: False threshold I_B > 1/4 rejected")

    # NC6: Angle margin fails at alpha = pi/4 (cos(2*alpha) = 0)
    assert not (Fraction(0) * F > f_32)
    neg_controls += 1
    print("  [REJECTED] NC6: Outgoing bath angle margin at alpha = pi/4 rejected")

    # NC7: False reversal claim Phi(0) <= 0
    assert not (pt_results[Fraction(0)][3].lo <= 0)
    neg_controls += 1
    print("  [REJECTED] NC7: False reversal claim Phi(0) <= 0 rejected")

    # NC8: False concavity claim g''(log(1/8)) <= 0
    assert not (pt_results[Fraction(1, 8)][5].lo <= 0)
    neg_controls += 1
    print("  [REJECTED] NC8: False concavity claim g''(log(1/8)) <= 0 rejected")

    # NC9: Superseded inference that soft-end local convexity covers every r > 1
    # at the same threshold. Countermodel: mu = mu_inf = 1, r = 4.
    assert Fraction(1, 4) < 1
    assert model_beta(Fraction(1, 4)) == Fraction(11, 10)
    assert model_beta(Fraction(4)) == Fraction(9, 8)
    assert model_beta(Fraction(1, 4)) * model_beta(Fraction(4)) == Fraction(99, 80)
    assert model_beta(Fraction(1)) ** 2 == Fraction(9, 4)
    assert not midpoint(model_beta, Fraction(1), Fraction(4))
    neg_controls += 1
    print("  [REJECTED] NC9: Superseded unrestricted inference from local convexity at the same threshold")

    # NC10: Superseded lack of distinction between thresholds: the bare bounds beta > 1
    # do not suffice for crossing triples, and the larger countermodel threshold cannot be 10.
    bare_lower = Fraction(1)
    assert bare_lower < model_beta(Fraction(11)) ** 2
    assert not (model_beta(Fraction(10)) ** 2 < m_model)
    assert model_beta(Fraction(10)) ** 2 == Fraction(441, 400) > m_model
    # Moreover the crossing condition of NC9 fails although both endpoint factors exceed 1.
    assert model_beta(Fraction(1, 4)) > 1 and model_beta(Fraction(4)) > 1
    assert not (model_beta(Fraction(1, 4)) * model_beta(Fraction(4)) > model_beta(Fraction(1)) ** 2)
    neg_controls += 1
    print("  [REJECTED] NC10: Bare lower bound beta > 1 does not certify crossing triples; threshold 10 fails")

    print("\n=======================================================================")
    print(f"ALL CHECKS PASSED: {checks} positive checks + {neg_controls}/10 negative controls rejected")
    print("All verification arithmetic is exact (zero floats).")


if __name__ == "__main__":
    main()
