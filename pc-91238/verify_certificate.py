#!/usr/bin/env python3
"""
Standalone exact rational / dyadic-interval verifier for Physics Commons PC-91238:
"Does one defect predict the order of Frenkel-Kontorova locking widths?"

Zero external dependencies (Python stdlib only). Zero floating-point arithmetic.
Fails closed with exit code 2 under python3 -O (if not __debug__: sys.exit(2)).
"""

import sys
from fractions import Fraction


def gcd(a: int, b: int) -> int:
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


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
# 1. Exact Dyadic Integer Interval Arithmetic (zero floats)
# =============================================================================

class Iv:
    """Exact closed interval [lo / 2^prec, hi / 2^prec] with int endpoints."""
    __slots__ = ("lo", "hi", "prec")

    def __init__(self, lo: int, hi: int, prec: int):
        assert isinstance(lo, int) and isinstance(hi, int) and isinstance(prec, int)
        assert lo <= hi, f"Invalid interval: lo={lo} > hi={hi}"
        self.lo = lo
        self.hi = hi
        self.prec = prec

    @staticmethod
    def from_int(n: int, prec: int) -> "Iv":
        v = n << prec
        return Iv(v, v, prec)

    @staticmethod
    def from_frac(q: Fraction, prec: int) -> "Iv":
        num = q.numerator << prec
        den = q.denominator
        lo = num // den
        hi = (num + den - 1) // den
        return Iv(lo, hi, prec)

    @staticmethod
    def from_frac_range(q_lo: Fraction, q_hi: Fraction, prec: int) -> "Iv":
        assert q_lo <= q_hi
        a = Iv.from_frac(q_lo, prec)
        b = Iv.from_frac(q_hi, prec)
        return Iv(a.lo, b.hi, prec)

    def widen(self, rad: "Iv") -> "Iv":
        assert self.prec == rad.prec and rad.hi >= 0
        return Iv(self.lo - rad.hi, self.hi + rad.hi, self.prec)

    def neg(self) -> "Iv":
        return Iv(-self.hi, -self.lo, self.prec)

    def abs_hi(self) -> int:
        return max(abs(self.lo), abs(self.hi))

    def __add__(self, o: "Iv") -> "Iv":
        assert self.prec == o.prec
        return Iv(self.lo + o.lo, self.hi + o.hi, self.prec)

    def __sub__(self, o: "Iv") -> "Iv":
        assert self.prec == o.prec
        return Iv(self.lo - o.hi, self.hi - o.lo, self.prec)

    def __mul__(self, o: "Iv") -> "Iv":
        p = self.prec
        assert p == o.prec
        prods = (
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        )
        mn = min(prods)
        mx = max(prods)
        lo = mn >> p
        hi = (mx + (1 << p) - 1) >> p
        return Iv(lo, hi, p)

    def __truediv__(self, o: "Iv") -> "Iv":
        p = self.prec
        assert p == o.prec
        assert o.lo > 0 or o.hi < 0, "Interval division by zero"
        if o.hi < 0:
            return self.neg() / o.neg()
        # Now o.lo > 0
        cands_lo = (
            (self.lo << p) // o.lo,
            (self.lo << p) // o.hi,
            (self.hi << p) // o.lo,
            (self.hi << p) // o.hi,
        )
        cands_hi = (
            ((self.lo << p) + o.lo - 1) // o.lo,
            ((self.lo << p) + o.hi - 1) // o.hi,
            ((self.hi << p) + o.lo - 1) // o.lo,
            ((self.hi << p) + o.hi - 1) // o.hi,
        )
        return Iv(min(cands_lo), max(cands_hi), p)

    def sqr(self) -> "Iv":
        p = self.prec
        if self.lo >= 0:
            lo = (self.lo * self.lo) >> p
            hi = ((self.hi * self.hi) + (1 << p) - 1) >> p
        elif self.hi <= 0:
            lo = (self.hi * self.hi) >> p
            hi = ((self.lo * self.lo) + (1 << p) - 1) >> p
        else:
            m = max(-self.lo, self.hi)
            lo = 0
            hi = ((m * m) + (1 << p) - 1) >> p
        return Iv(lo, hi, p)

    def sqrt(self) -> "Iv":
        p = self.prec
        assert self.lo >= 0, "Interval sqrt of negative"
        lo_s = isqrt(self.lo << p)
        hi_s = isqrt(self.hi << p)
        if hi_s * hi_s < (self.hi << p):
            hi_s += 1
        return Iv(lo_s, hi_s, p)

    def pow_int(self, n: int) -> "Iv":
        assert n >= 0
        res = Iv.from_int(1, self.prec)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e > 0:
                base = base.sqr()
        return res

    def mid_iv(self) -> "Iv":
        m = (self.lo + self.hi) >> 1
        return Iv(m, m, self.prec)

    def to_decimal_str(self, digits: int = 12) -> str:
        """Exact decimal formatting of [lo, hi] (no floats)."""
        scale = 10 ** digits
        def fmt(v: int, round_up: bool) -> str:
            neg = v < 0
            av = -v if neg else v
            num = av * scale
            den = 1 << self.prec
            if round_up:
                q = (num + den - 1) // den if not neg else num // den
            else:
                q = num // den if not neg else (num + den - 1) // den
            int_p = q // scale
            frac_p = q % scale
            s = f"{int_p}.{frac_p:0{digits}d}"
            return ("-" + s) if (neg and q > 0) else s
        return f"[{fmt(self.lo, False)}, {fmt(self.hi, True)}]"


# =============================================================================
# 2. Certified Elementary Functions (pi, tau, sin, cos, log)
# =============================================================================

_CONST_CACHE = {}

def iv_atan_inv_int(m: int, prec: int) -> Iv:
    """Certified enclosure of arctan(1/m) for integer m >= 2 via alternating Taylor series."""
    # arctan(1/m) = sum_{k=0}^{N-1} (-1)^k / ((2k+1) * m^(2k+1)) + rem
    # |rem| <= 1 / ((2N+1) * m^(2N+1))
    work = prec + 24
    lo = 0
    hi = 0
    mpow = m
    m2 = m * m
    k = 0
    while True:
        denom = (2 * k + 1) * mpow
        term_lo = (1 << work) // denom
        term_hi = ((1 << work) + denom - 1) // denom
        if k % 2 == 0:
            lo += term_lo
            hi += term_hi
        else:
            lo -= term_hi
            hi -= term_lo
        if term_hi <= 1:
            # Alternating remainder bounded by next term <= 1 in work bits
            lo -= 1
            hi += 1
            break
        mpow *= m2
        k += 1
    shift = work - prec
    return Iv(lo >> shift, (hi + (1 << shift) - 1) >> shift, prec)


def iv_pi(prec: int) -> Iv:
    key = ("pi", prec)
    if key not in _CONST_CACHE:
        # Machin: pi = 16*atan(1/5) - 4*atan(1/239)
        a5 = iv_atan_inv_int(5, prec + 8)
        a239 = iv_atan_inv_int(239, prec + 8)
        lo = (16 * a5.lo - 4 * a239.hi) >> 8
        hi = ((16 * a5.hi - 4 * a239.lo) + 255) >> 8
        _CONST_CACHE[key] = Iv(lo, hi, prec)
    return _CONST_CACHE[key]


def iv_tau(prec: int) -> Iv:
    p = iv_pi(prec)
    return Iv(p.lo << 1, p.hi << 1, prec)


def iv_ln2(prec: int) -> Iv:
    key = ("ln2", prec)
    if key not in _CONST_CACHE:
        # ln(2) = 2 * atanh(1/3) = 2 * sum_{k>=0} 1 / ((2k+1) * 3^(2k+1))
        work = prec + 24
        lo = 0
        hi = 0
        p3 = 3
        k = 0
        while True:
            denom = (2 * k + 1) * p3
            t_lo = (2 << work) // denom
            t_hi = ((2 << work) + denom - 1) // denom
            lo += t_lo
            hi += t_hi
            if t_hi <= 1:
                # Geometric tail <= (2 / ((2k+3)*3^(2k+3))) / (1 - 1/9) <= t_hi / 4 <= 1
                hi += 2
                break
            p3 *= 9
            k += 1
        shift = work - prec
        _CONST_CACHE[key] = Iv(lo >> shift, (hi + (1 << shift) - 1) >> shift, prec)
    return _CONST_CACHE[key]


def _sin_point(x_int: int, prec: int) -> Iv:
    """Certified enclosure of sin(x) for exact dyadic x = x_int / 2^prec, |x| <= 2."""
    assert abs(x_int) <= (2 << prec), "sin argument out of [-2, 2]"
    work = prec + 24
    x = x_int << 24
    x2 = (x * x) >> work
    # Use interval Taylor sum with exact error bound |x|^{2N+1}/(2N+1)!
    one_w = 1 << work
    lo = x
    hi = x
    t_lo = x
    t_hi = x
    # Keep track of |x|^m / m! safely via Iv at work precision
    x_iv = Iv(x, x, work)
    x2_iv = x_iv.sqr()
    term = x_iv
    acc = x_iv
    k = 1
    while True:
        denom = (2 * k) * (2 * k + 1)
        term = term * x2_iv
        # Divide term by denom
        t_lo = term.lo // denom
        t_hi = (term.hi + denom - 1) // denom
        term = Iv(t_lo, t_hi, work)
        if k % 2 == 1:
            acc = acc - term
        else:
            acc = acc + term
        if term.abs_hi() <= 1 and denom > 4:
            # Remainder bounded by next term <= 1 (since |x|^2 <= 4 < denom)
            acc = Iv(acc.lo - 2, acc.hi + 2, work)
            break
        k += 1
    shift = work - prec
    return Iv(acc.lo >> shift, (acc.hi + (1 << shift) - 1) >> shift, prec)


def _cos_point(x_int: int, prec: int) -> Iv:
    """Certified enclosure of cos(x) for exact dyadic x = x_int / 2^prec, |x| <= 2."""
    assert abs(x_int) <= (2 << prec), "cos argument out of [-2, 2]"
    work = prec + 24
    x = x_int << 24
    x_iv = Iv(x, x, work)
    x2_iv = x_iv.sqr()
    term = Iv.from_int(1, work)
    acc = term
    k = 1
    while True:
        denom = (2 * k - 1) * (2 * k)
        term = term * x2_iv
        t_lo = term.lo // denom
        t_hi = (term.hi + denom - 1) // denom
        term = Iv(t_lo, t_hi, work)
        if k % 2 == 1:
            acc = acc - term
        else:
            acc = acc + term
        if term.abs_hi() <= 1 and denom > 4:
            acc = Iv(acc.lo - 2, acc.hi + 2, work)
            break
        k += 1
    shift = work - prec
    return Iv(acc.lo >> shift, (acc.hi + (1 << shift) - 1) >> shift, prec)


def iv_sin(x: Iv) -> Iv:
    """Certified enclosure of sin(x) for x subset [-pi/2, pi/2] (monotone increasing)."""
    p = x.prec
    half_pi = iv_pi(p).lo >> 1
    assert -half_pi <= x.lo and x.hi <= half_pi, "iv_sin requires x in [-pi/2, pi/2]"
    s_lo = _sin_point(x.lo, p)
    s_hi = _sin_point(x.hi, p)
    return Iv(s_lo.lo, s_hi.hi, p)


def iv_cos(x: Iv) -> Iv:
    """Certified enclosure of cos(x) for x subset [-pi/2, pi/2]."""
    p = x.prec
    half_pi = iv_pi(p).lo >> 1
    assert -half_pi <= x.lo and x.hi <= half_pi, "iv_cos requires x in [-pi/2, pi/2]"
    c_a = _cos_point(x.lo, p)
    c_b = _cos_point(x.hi, p)
    lo = min(c_a.lo, c_b.lo)
    if x.lo <= 0 <= x.hi:
        hi = 1 << p
    else:
        hi = max(c_a.hi, c_b.hi)
    return Iv(lo, hi, p)


def _log_point(x_int: int, prec: int) -> Iv:
    """Certified enclosure of ln(x) for exact positive dyadic x = x_int / 2^prec."""
    assert x_int > 0
    work = prec + 24
    # Reduce x = m * 2^e with m in [sqrt(1/2), sqrt(2)], specifically [3/4, 3/2]
    # Shift x_int to work precision first
    v = x_int << 24
    e = 0
    lo_thr = (3 << (work - 2))  # 0.75
    hi_thr = (3 << (work - 1))  # 1.50
    while v < lo_thr:
        v <<= 1
        e -= 1
    while v >= hi_thr:
        v >>= 1
        e += 1
    # Note: shifting right could drop bits if v was odd, so track exact [v_lo, v_hi]
    # Better: compute exact shift from x_int!
    bit_len = x_int.bit_length()
    # x = x_int / 2^prec. Choose e so that x * 2^{-e} in [0.75, 1.5)
    e = bit_len - 1 - prec
    # Check x * 2^{-e}: if >= 1.5, increment e
    if e >= 0:
        # Compare x_int vs 1.5 * 2^(prec + e) = 3 * 2^(prec + e - 1)
        if (x_int << 1) >= (3 << (prec + e)):
            e += 1
    else:
        if (x_int << (1 - e)) >= (3 << prec):
            e += 1
    # Now exact m = x_int * 2^(work - prec - e)
    sh = work - prec - e
    if sh >= 0:
        m_iv = Iv(x_int << sh, x_int << sh, work)
    else:
        rs = -sh
        m_iv = Iv(x_int >> rs, (x_int + (1 << rs) - 1) >> rs, work)
    one_w = Iv.from_int(1, work)
    # u = (m - 1) / (m + 1), |u| <= 1/5
    u = (m_iv - one_w) / (m_iv + one_w)
    u2 = u.sqr()
    term = u
    acc = u
    k = 1
    while True:
        term = term * u2
        denom = 2 * k + 1
        t_lo = term.lo // denom
        t_hi = (term.hi + denom - 1) // denom
        acc = acc + Iv(t_lo, t_hi, work)
        if term.abs_hi() <= 1:
            # Tail bounded by |term| / (1 - 1/25) <= 2
            acc = Iv(acc.lo - 2, acc.hi + 2, work)
            break
        k += 1
    # ln(m) = 2 * acc
    ln_m = Iv(acc.lo << 1, acc.hi << 1, work)
    if e != 0:
        ln2_w = iv_ln2(work)
        if e > 0:
            ln_m = Iv(ln_m.lo + e * ln2_w.lo, ln_m.hi + e * ln2_w.hi, work)
        else:
            ln_m = Iv(ln_m.lo + e * ln2_w.hi, ln_m.hi + e * ln2_w.lo, work)
    shift = work - prec
    return Iv(ln_m.lo >> shift, (ln_m.hi + (1 << shift) - 1) >> shift, prec)


def iv_log(x: Iv) -> Iv:
    """Certified enclosure of ln(x) for x > 0 (monotone increasing)."""
    assert x.lo > 0, "iv_log requires positive interval"
    p = x.prec
    return Iv(_log_point(x.lo, p).lo, _log_point(x.hi, p).hi, p)


# =============================================================================
# 3. Exact Fixed-Point Solvers & Residual-Contraction Enclosures
# =============================================================================

def box_constants(K_iv: Iv):
    """
    Given interval K_iv subset [4, inf), return certified bounds:
      y_max_hi: Iv upper bound on y_max = 1.2 / (K_lo + 2)
      D_min_lo: Iv lower bound on D_min = 2 + K_lo * cos(tau * y_max)
      R_max_hi: Iv upper bound on R_max = 2 / (D_min + sqrt(D_min^2 - 4))
    """
    p = K_iv.prec
    tau = iv_tau(p)
    K_lo = Iv(K_iv.lo, K_iv.lo, p)
    # y_max = (6/5) / (K_lo + 2)
    y_max = Iv.from_frac(Fraction(6, 5), p) / (K_lo + Iv.from_int(2, p))
    D_min = Iv.from_int(2, p) + K_lo * iv_cos(tau * y_max)
    assert D_min.lo > (2 << p), "D_min must exceed 2"
    disc = (D_min.sqr() - Iv.from_int(4, p)).sqrt()
    R_max = Iv.from_int(2, p) / (D_min + disc)
    return y_max, D_min, R_max


def solve_periodic_trial(b_ints, K_mid: Iv, iters: int = 35):
    """
    Compute a high-accuracy dyadic trial vector y_trial (exact point Iv's)
    for 2*y_i - y_{i-1} - y_{i+1} + (K/tau)*sin(tau*y_i) = b_i on a periodic ring.
    Uses pure-integer Gauss-Seidel / damped Newton (no floats, no external libs).
    Note: trial generation does NOT need to be certified; certification happens
    separately via the residual-contraction theorem!
    """
    p = K_mid.prec
    q = len(b_ints)
    tau = iv_tau(p)
    K_over_tau = K_mid / tau
    a_coef = Iv.from_frac(Fraction(84, 100), p) / (K_mid + Iv.from_int(2, p))
    y = [(a_coef * Iv.from_int(bi, p)).mid_iv() for bi in b_ints]

    # Exact cyclic tridiagonal Newton in integer fixed-point!
    # For small/medium q, Thomas + Sherman-Morrison in exact scaled integers converges quadratically in 5-6 steps!
    for _ in range(iters):
        res = []
        D = []
        max_r = 0
        for i in range(q):
            ym = y[(i - 1) % q]
            yp = y[(i + 1) % q]
            ty = tau * y[i]
            ri = (Iv.from_int(2, p) * y[i] - ym - yp + K_over_tau * iv_sin(ty) - Iv.from_int(b_ints[i], p)).mid_iv()
            di = (Iv.from_int(2, p) + K_mid * iv_cos(ty)).mid_iv()
            res.append(ri.lo)
            D.append(di.lo)
            ar = abs(ri.lo)
            if ar > max_r:
                max_r = ar
        if max_r <= (1 << 8):
            break
        # Solve cyclic tridiagonal (diag D, off-diag -1) * dy = res using Sherman-Morrison
        dy = _solve_cyclic_tridiag_int(D, res, p)
        for i in range(q):
            y[i] = Iv(y[i].lo - dy[i], y[i].lo - dy[i], p)
    return y


def _solve_tridiag_int(D, rhs, prec: int):
    """Solve tridiagonal (diag D/2^p, off-diag -1) * x = rhs/2^p in exact scaled ints."""
    n = len(D)
    one = 1 << prec
    # Forward elimination: c'[i] = -1 / (D[i] + c'[i-1]), d'[i] = (rhs[i] + d'[i-1]) / (D[i] + c'[i-1])
    cp = [0] * n
    dp = [0] * n
    denom = D[0]
    cp[0] = (-one << prec) // denom
    dp[0] = (rhs[0] << prec) // denom
    for i in range(1, n):
        denom = D[i] + cp[i - 1]
        cp[i] = (-one << prec) // denom
        dp[i] = ((rhs[i] + dp[i - 1]) << prec) // denom
    x = [0] * n
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - ((cp[i] * x[i + 1]) >> prec)
    return x


def _solve_cyclic_tridiag_int(D, rhs, prec: int):
    """Solve cyclic tridiagonal (diag D/2^p, off-diag -1) * x = rhs/2^p via Sherman-Morrison."""
    n = len(D)
    if n == 1:
        return [(rhs[0] << prec) // (D[0] - (2 << prec))]
    if n == 2:
        # [D0, -2; -2, D1] x = rhs
        one = 1 << prec
        det = ((D[0] * D[1]) >> prec) - (4 << prec)
        x0 = (((D[1] * rhs[0]) >> prec) + (2 * rhs[1])) << prec
        x1 = (((D[0] * rhs[1]) >> prec) + (2 * rhs[0])) << prec
        return [x0 // det, x1 // det]
    one = 1 << prec
    # Split A = T + u v^T where u = [-1, 0, ..., 0, 1]^T, v = [1, 0, ..., 0, -1]^T
    # Then T has T[0,0] = D[0] + 1, T[n-1,n-1] = D[n-1] + 1, off-diag -1.
    D_mod = list(D)
    D_mod[0] += one
    D_mod[n - 1] += one
    u = [0] * n
    u[0] = one
    u[n - 1] = one
    z = _solve_tridiag_int(D_mod, rhs, prec)
    q = _solve_tridiag_int(D_mod, u, prec)
    # v = [-1, 0, ..., 0, -1]^T => v^T z = -(z[0] + z[n-1]), 1 + v^T q = 1 - q[0] - q[n-1]
    num = -(z[0] + z[n - 1])
    den = one - q[0] - q[n - 1]
    fac = (num << prec) // den
    return [z[i] - ((fac * q[i]) >> prec) for i in range(n)]


def enclose_periodic_y(b_ints, K_iv: Iv, y_trial):
    """
    Certify interval enclosure y_iv of the unique periodic box solution for all K in K_iv.
    By the residual contraction lemma:
      On |t_i| <= 2*pi/5, F'(t_i) >= D_min > 3, so subtracting at a max-error site gives
      max_i |y_i - y_trial_i| <= max_i |r_i(y_trial, K)| / (D_min - 2).
    """
    p = K_iv.prec
    q = len(b_ints)
    tau = iv_tau(p)
    y_max, D_min, _ = box_constants(K_iv)
    K_over_tau = K_iv / tau
    two = Iv.from_int(2, p)
    max_res = 0
    for i in range(q):
        assert y_trial[i].abs_hi() <= y_max.hi, "Trial y outside invariant box"
        ym = y_trial[(i - 1) % q]
        yp = y_trial[(i + 1) % q]
        ri = two * y_trial[i] - ym - yp + K_over_tau * iv_sin(tau * y_trial[i]) - Iv.from_int(b_ints[i], p)
        ar = ri.abs_hi()
        if ar > max_res:
            max_res = ar
    rad = Iv(max_res, max_res, p) / (D_min - two)
    y_iv = [yi.widen(rad) for yi in y_trial]
    for yi in y_iv:
        assert yi.abs_hi() <= y_max.hi, "Enclosed y escaped invariant box"
    return y_iv


def enclose_periodic_dy(b_ints, K_iv: Iv, y_iv):
    """
    Certify interval enclosure of dy/dK solving H(y) * dy = -sin(tau*y)/tau
    for all K in K_iv via linear residual contraction.
    """
    p = K_iv.prec
    q = len(b_ints)
    tau = iv_tau(p)
    _, D_min, _ = box_constants(K_iv)
    K_mid = K_iv.mid_iv()
    D_mid = [(Iv.from_int(2, p) + K_mid * iv_cos(tau * y_iv[i].mid_iv())).mid_iv().lo for i in range(q)]
    rhs_mid = [((iv_sin(tau * y_iv[i].mid_iv()).neg()) / tau).mid_iv().lo for i in range(q)]
    dy_trial_int = _solve_cyclic_tridiag_int(D_mid, rhs_mid, p)
    dy_trial = [Iv(v, v, p) for v in dy_trial_int]

    two = Iv.from_int(2, p)
    max_res = 0
    for i in range(q):
        Di = two + K_iv * iv_cos(tau * y_iv[i])
        ri = Di * dy_trial[i] - dy_trial[(i - 1) % q] - dy_trial[(i + 1) % q] + iv_sin(tau * y_iv[i]) / tau
        ar = ri.abs_hi()
        if ar > max_res:
            max_res = ar
    rad = Iv(max_res, max_res, p) / (D_min - two)
    return [vi.widen(rad) for vi in dy_trial]


def enclose_open_y(b_ints, K_iv: Iv):
    """
    Certify interval enclosure of the unique finite-window solution on [0, M-1]
    with zero outside boundary (y_{-1} = y_M = 0) for all K in K_iv.
    """
    p = K_iv.prec
    M = len(b_ints)
    tau = iv_tau(p)
    K_mid = K_iv.mid_iv()
    K_over_tau_m = K_mid / tau
    a_coef = Iv.from_frac(Fraction(84, 100), p) / (K_mid + Iv.from_int(2, p))
    y = [(a_coef * Iv.from_int(bi, p)).mid_iv() for bi in b_ints]
    two = Iv.from_int(2, p)
    zero = Iv.from_int(0, p)

    for _ in range(25):
        res = []
        D = []
        max_r = 0
        for i in range(M):
            ym = y[i - 1] if i > 0 else zero
            yp = y[i + 1] if i + 1 < M else zero
            ty = tau * y[i]
            ri = (two * y[i] - ym - yp + K_over_tau_m * iv_sin(ty) - Iv.from_int(b_ints[i], p)).mid_iv()
            di = (two + K_mid * iv_cos(ty)).mid_iv()
            res.append(ri.lo)
            D.append(di.lo)
            ar = abs(ri.lo)
            if ar > max_r:
                max_r = ar
        if max_r <= (1 << 8):
            break
        dy = _solve_tridiag_int(D, res, p)
        for i in range(M):
            y[i] = Iv(y[i].lo - dy[i], y[i].lo - dy[i], p)

    # Certify via residual contraction on K_iv
    y_max, D_min, _ = box_constants(K_iv)
    K_over_tau = K_iv / tau
    max_res = 0
    for i in range(M):
        assert y[i].abs_hi() <= y_max.hi
        ym = y[i - 1] if i > 0 else zero
        yp = y[i + 1] if i + 1 < M else zero
        ri = two * y[i] - ym - yp + K_over_tau * iv_sin(tau * y[i]) - Iv.from_int(b_ints[i], p)
        ar = ri.abs_hi()
        if ar > max_res:
            max_res = ar
    rad = Iv(max_res, max_res, p) / (D_min - two)
    y_iv = [yi.widen(rad) for yi in y]
    for yi in y_iv:
        assert yi.abs_hi() <= y_max.hi
    return y_iv


# =============================================================================
# 4. Theorem 1: Certified Enclosure of L(K) and L'(K) with R_max Green Decay
# =============================================================================

def defect_word(J: int):
    """Periodic single-defect b-word on [-2J, 2J] (length 4J+1)."""
    L_len = 4 * J + 1
    b = [0] * L_len
    for idx in range(L_len):
        i = idx - 2 * J
        if i == 0:
            b[idx] = 0
        elif i > 0:
            b[idx] = 1 if (i % 2 == 1) else -1
        else:
            b[idx] = -1 if ((-i) % 2 == 1) else 1
    return b


def enclose_L(K_iv: Iv, J: int, corrupt_y: bool = False) -> Iv:
    """
    Certified interval enclosure of L(K) = -2 * D(K) for all K in K_iv,
    using periodic defect cell [-2J, 2J], summing on [-J, J], plus rigorous
    R_max Green-decay tail & periodic-substitution bounds.
    """
    p = K_iv.prec
    tau = iv_tau(p)
    y_max, D_min, R_max = box_constants(K_iv)
    K_hi = Iv(K_iv.hi, K_iv.hi, p)
    one = Iv.from_int(1, p)
    two = Iv.from_int(2, p)

    # 1. Alternating chain (2-site periodic, b = [1, -1])
    b_alt = [1, -1]
    y_alt_t = solve_periodic_trial(b_alt, K_iv.mid_iv())
    y_alt = enclose_periodic_y(b_alt, K_iv, y_alt_t)
    D_inf = two + K_iv * iv_cos(tau * y_alt[0])
    R_inf = two / (D_inf + (D_inf.sqr() - Iv.from_int(4, p)).sqrt())
    f_inf = iv_log(R_inf)

    # 2. Periodic defect chain on [-2J, 2J]
    b_def = defect_word(J)
    y_def_t = solve_periodic_trial(b_def, K_iv.mid_iv())
    if corrupt_y:
        # Adversarial negative control: perturb trial vector by 1/100
        y_def_t[2 * J] = y_def_t[2 * J] + Iv.from_frac(Fraction(1, 100), p)
    y_def = enclose_periodic_y(b_def, K_iv, y_def_t)
    L_len = len(b_def)
    D_def = [two + K_iv * iv_cos(tau * y_def[idx]) for idx in range(L_len)]

    # Sweep R from R_{-2J-1} = 0
    R_def = [Iv.from_int(0, p)] * L_len
    rv = Iv.from_int(0, p)
    for idx in range(L_len):
        rv = one / (D_def[idx] - rv)
        R_def[idx] = rv

    # Sum f_i - f_inf on [-J, J] -> idx in [J, 3J]
    D_sum = Iv.from_int(0, p)
    for idx in range(J, 3 * J + 1):
        D_sum = D_sum + (iv_log(R_def[idx]) - f_inf)

    # 3. Rigorous R_max Green-decay tail + periodic-substitution + initial-R=0 error!
    # For any two admissible words agreeing on [i - r, i + r]:
    #   |y_j - y'_j| <= 2*y_max * (R_max^{r+1-(j-i)} + R_max^{r+1+(j-i)}) for |j-i| <= r,
    #   and |D_j - D'_j| <= K_hi * tau * sin(tau*y_max) * |y_j - y'_j|.
    #   Unrolling |f_i - f'_i| <= sum_{m>=0} R_max^{2m} * R_max * |D_{i-m} - D'_{i-m}|:
    #   Let c_f = R_max * K_hi * tau * iv_sin(tau * y_max) * (two * y_max).
    #   For m <= r: R_max^{2m} * (R_max^{r+1+m} + R_max^{r+1-m}) = R_max^{r+1+3m} + R_max^{r+1+m}.
    #   For m >= r+1: R_max^{2m}.
    #   Total: |f_i - f'_i| <= c_f * [ R_max^{r+1}*(1/(1-R_max^3) + 1/(1-R_max)) + R_max^{2(r+1)}/(1-R_max^2) ]
    #                      <= C_loc * R_max^{r+1}.
    R2 = R_max.sqr()
    R3 = R2 * R_max
    c_f = R_max * K_hi * tau * iv_sin(tau * y_max) * (two * y_max)
    C_loc = c_f * (one / (one - R3) + one / (one - R_max) + R_max / (one - R2))
    RJ = R_max.pow_int(J)
    RJ1 = RJ * R_max

    # (a) Tail |i| > J: for |i| = s >= J+1, b* agrees with +-b^inf to radius r = s - 1, so r+1 = s.
    #     sum_{|i| >= J+1} C_loc * R_max^{|i|} = 2 * C_loc * R_max^{J+1} / (1 - R_max).
    err_tail = two * C_loc * RJ1 / (one - R_max)

    # (b) Periodic substitution on [-J, J] (2J+1 sites): each site has distance >= J+1 to seam +- (2J+1),
    #     so agreement radius r >= J, r+1 >= J+1!
    err_per = Iv.from_int(2 * J + 1, p) * C_loc * RJ1

    # (c) Starting R_{-2J-1} = 0 instead of periodic input <= R_max:
    #     At idx=0 (-2J), |f_0 - f_0^per| <= -log(1 - R_max/(D_min - R_max)) <= R_max^2 / (1 - R_max^2)?
    #     Even simpler: |R_0 - R_0^per| <= R_max^2 * R_max, so |f_0 - f_0^per| <= R_max^2 / (1 - R_max^2) (since R >= 1/D_max? No, |log(D-a) - log(D-b)| <= |a-b| / (D_min - R_max) <= R_max / (D_min - R_max) <= R_max^2!).
    #     Wait: check! 1 / (D_min - R_max) = R_max! Because D_min - R_max = 1/R_max!!
    #     So |log(D - 0) - log(D - R_per)| <= R_per / (D_min - R_max) <= R_max * R_max = R_max^2!!
    #     And each step contracts by R_max^2! At idx = J (after J steps), error <= R_max^{2J+2}!
    #     Sum over idx in [J, 3J] <= R_max^{2J+2} / (1 - R_max^2).
    err_init = R2.pow_int(J + 1) / (one - R2)

    total_err = err_tail + err_per + err_init
    D_enc = D_sum.widen(total_err)
    return Iv.from_int(-2, p) * D_enc


def enclose_L_prime(K_iv: Iv, J: int) -> Iv:
    """
    Certified interval enclosure of L'(K) = -2 * D'(K) for all K in K_iv
    via implicit differentiation of the defect and alternating chains + rigorous R_max tail.
    """
    p = K_iv.prec
    tau = iv_tau(p)
    y_max, D_min, R_max = box_constants(K_iv)
    K_hi = Iv(K_iv.hi, K_iv.hi, p)
    one = Iv.from_int(1, p)
    two = Iv.from_int(2, p)
    four = Iv.from_int(4, p)

    # 1. Alternating chain: exact implicit derivative
    b_alt = [1, -1]
    y_alt_t = solve_periodic_trial(b_alt, K_iv.mid_iv())
    y_alt = enclose_periodic_y(b_alt, K_iv, y_alt_t)
    y_s = y_alt[0]
    D_inf = two + K_iv * iv_cos(tau * y_s)
    dy_inf = (iv_sin(tau * y_s).neg() / tau) / (four + K_iv * iv_cos(tau * y_s))
    dD_inf = iv_cos(tau * y_s) - K_iv * tau * iv_sin(tau * y_s) * dy_inf
    df_inf = dD_inf.neg() / (D_inf.sqr() - four).sqrt()

    # 2. Periodic defect chain on [-2J, 2J]
    b_def = defect_word(J)
    y_def_t = solve_periodic_trial(b_def, K_iv.mid_iv())
    y_def = enclose_periodic_y(b_def, K_iv, y_def_t)
    dy_def = enclose_periodic_dy(b_def, K_iv, y_def)
    L_len = len(b_def)
    D_def = [two + K_iv * iv_cos(tau * y_def[idx]) for idx in range(L_len)]
    dD_def = [iv_cos(tau * y_def[idx]) - K_iv * tau * iv_sin(tau * y_def[idx]) * dy_def[idx] for idx in range(L_len)]

    R_def = [Iv.from_int(0, p)] * L_len
    df_def = [Iv.from_int(0, p)] * L_len
    rv = Iv.from_int(0, p)
    dfv = Iv.from_int(0, p)
    for idx in range(L_len):
        r_prev = rv
        rv = one / (D_def[idx] - r_prev)
        R_def[idx] = rv
        dfv = (rv * dD_def[idx]).neg() + (rv * r_prev) * dfv
        df_def[idx] = dfv

    dD_sum = Iv.from_int(0, p)
    for idx in range(J, 3 * J + 1):
        dD_sum = dD_sum + (df_def[idx] - df_inf)

    # 3. Rigorous R_max tail + periodic-substitution + initial-condition error for d_K f_i!
    # Uniform bounds on |dy_j|, |dD_j|, |df_j|:
    sin_ym = iv_sin(tau * y_max)
    M_dy = (sin_ym / tau) / (D_min - two)
    M_dD = one + K_hi * tau * sin_ym * M_dy
    R2 = R_max.sqr()
    M_df = R_max * M_dD / (one - R2)
    G0 = one / (D_min.sqr() - four).sqrt()

    # For two admissible words agreeing on [i - r, i + r] (r >= 1):
    #   |y_j - y'_j| <= 2*y_max * (R_max^{r+1-(j-i)} + R_max^{r+1+(j-i)}) for |j-i| <= r, and <= 2*y_max outside.
    #   H(dy - dy')_j = -(D_j - D'_j) dy'_j - (sin(tau y_j) - sin(tau y'_j))/tau
    #   so |H(dy - dy')_j| <= C_rhs * |y_j - y'_j|, where C_rhs = 1 + K_hi * tau * sin_ym * M_dy = M_dD!
    #   Applying H^{-1} <= H_min^{-1} (kernel G0 * R_max^{|k-j|}):
    #   For any k with |k-i| <= r, let u = k - i in [-r, r]:
    #     sum_{j in Z} G0 * R_max^{|k-j|} * |y_j - y'_j| / (2*y_max)
    #     <= G0 * [ (2r+1 + 2/(1-R_max^2)) * (R_max^{r+1-u} + R_max^{r+1+u}) ]  (exact!)
    #   Let's check that elementary inequality for u in [-r, r] (shifted so i=0):
    #     sum_{|j| <= r} R_max^{|u-j|} * R_max^{r+1-j}:
    #       for j <= u: R_max^{u-j+r+1-j} = R_max^{r+1+u-2j} -> wait: j <= u <= r!
    #       No, write |u-j| + (r+1-j) = r+1-u + 2*(u-j) for j<=u, and r+1-u for j>=u!
    #       So sum_{j=-r}^r R_max^{|u-j| + r+1-j} <= (r - u + 1 + R_max^2/(1-R_max^2)) * R_max^{r+1-u}
    #                                             <= (2r + 1 + R_max^2/(1-R_max^2)) * R_max^{r+1-u}!
    #     And for |j| >= r+1 (where |y_j - y'_j| <= 2*y_max):
    #       sum_{j >= r+1} R_max^{j-u} = R_max^{r+1-u} / (1 - R_max),
    #       sum_{j <= -r-1} R_max^{u-j} = R_max^{r+1+u} / (1 - R_max).
    #   Therefore, for ALL u = k - i in [-r, r]:
    #     |dy_k - dy'_k| <= C_dy(r) * (R_max^{r+1-u} + R_max^{r+1+u}),
    #     where C_dy(r) = 2*y_max * G0 * M_dD * (2*r + 1 + 1/(1 - R_max) + R2/(1 - R2))!
    #   And for |k - i| > r: |dy_k - dy'_k| <= 2*M_dy.
    #   Now |dD_k - dD'_k| <= (tau * sin_ym + K_hi * tau^2 * M_dy) * |y_k - y'_k| + (K_hi * tau * sin_ym) * |dy_k - dy'_k|.
    #   And df_k - df'_k satisfies:
    #     |df_k - df'_k| <= R_max^2 * |df_{k-1} - df'_{k-1}|
    #                       + R_max * |dD_k - dD'_k|
    #                       + |R_k - R'_k| * M_dD + (|R_k - R'_k| * R_max + R_max * |R_{k-1} - R'_{k-1}|) * M_df.
    #   Since |R_k - R'_k| <= R_max * |f_k - f'_k|, we first bound |f_k - f'_k| for k = i - m (m >= 0):
    #     Wait: at k = i - m, the agreement radius is r - m (for m <= r)!
    #   Even cleaner: unroll |df_i - df'_i| <= sum_{m=0}^r R_max^{2m} * rhs_{i-m} + 2*M_df * R_max^{2(r+1)}!
    #   For each m in [0, r] (so u = -m):
    #     - |y_{i-m} - y'_{i-m}| <= 2*y_max * (R_max^{r+1+m} + R_max^{r+1-m})
    #     - |dy_{i-m} - dy'_{i-m}| <= C_dy(r) * (R_max^{r+1+m} + R_max^{r+1-m})
    #     - |f_{i-m} - f'_{i-m}| <= C_loc * R_max^{r+1-m}
    #     - |f_{i-m-1} - f'_{i-m-1}| <= C_loc * R_max^{r-m}  (for m <= r-1; at m=r use 2*log(K_hi+2) <= C_loc*1, check!)
    #   Let's bound the sum over m = 0..r cleanly:
    #     sum_{m=0}^r R_max^{2m} * (R_max^{r+1+m} + R_max^{r+1-m}) <= R_max^{r+1} * (1/(1-R_max^3) + 1/(1-R_max))
    #     sum_{m=0}^r R_max^{2m} * R_max^{r+1-m} <= R_max^{r+1} / (1 - R_max)
    #     sum_{m=0}^r R_max^{2m} * R_max^{r-m} <= R_max^r / (1 - R_max)  (multiplied by R_max^2 * M_df -> R_max^{r+2} * M_df / (1-R_max)!)
    R3 = R2 * R_max
    c_f = R_max * K_hi * tau * sin_ym * (two * y_max)
    C_loc = c_f * (one / (one - R3) + one / (one - R_max) + R_max / (one - R2))
    # Verify C_loc >= |f_k - f'_k| at radius 0 (|f_k - f'_k| <= log(R_max / R_min) <= log(K_hi+2) <= K_hi):
    # Actually at m = r, |R_{i-r-1} - R'_{i-r-1}| <= R_max directly! So use R_max * M_df * R_max^{2r} = R_max^{2r+1} * M_df!
    c_dD_y = tau * sin_ym + K_hi * tau.sqr() * M_dy
    c_dD_dy = K_hi * tau * sin_ym
    S_pair = one / (one - R3) + one / (one - R_max)

    def df_err_at_radius(r_int: int) -> Iv:
        # Upper bound on |df_i - df'_i| when words agree on [i - r_int, i + r_int], r_int >= 1
        r_iv = Iv.from_int(r_int, p)
        C_dy_r = (two * y_max) * G0 * M_dD * (two * r_iv + one + one / (one - R_max) + R2 / (one - R2))
        Rr1 = R_max.pow_int(r_int + 1)
        R2r = R2.pow_int(r_int)
        t_dD = R_max * (c_dD_y * (two * y_max) + c_dD_dy * C_dy_r) * S_pair * Rr1
        t_Rk = (R_max * (M_dD + R_max * M_df)) * C_loc * Rr1 / (one - R_max)
        # m = 0..r-1 for R_{k-1}, plus m = r where |R_{i-r-1} - R'_{i-r-1}| <= R_max
        t_Rkm1 = (R2 * M_df) * C_loc * R_max.pow_int(r_int) / (one - R_max) + (R2 * M_df) * R2r
        t_tail = (two * M_df) * R2r * R2
        return t_dD + t_Rk + t_Rkm1 + t_tail

    # (a) Tail |i| >= J+1: sum_{s = J+1}^infty 2 * df_err_at_radius(s - 1).
    #     Notice df_err_at_radius(r) = (A + B*r) * R_max^{r+1} + E * R_max^{2r}!
    #     For s = J+1..inf (r = s-1 >= J), use exact closed-form geometric sum:
    #     sum_{r >= J} R^r = R^J / (1 - R), sum_{r >= J} r * R^r = (J*(1-R) + R) * R^J / (1 - R)^2!
    #     Extract exact A, B, E:
    C_dy_0 = (two * y_max) * G0 * M_dD * (one + one / (one - R_max) + R2 / (one - R2))
    C_dy_1 = (two * y_max) * G0 * M_dD * two
    A_coef = (
        R_max * (c_dD_y * (two * y_max) + c_dD_dy * C_dy_0) * S_pair * R_max
        + (R_max * (M_dD + R_max * M_df)) * C_loc * R_max / (one - R_max)
        + (R2 * M_df) * C_loc / (one - R_max)
    )
    B_coef = R_max * (c_dD_dy * C_dy_1) * S_pair * R_max
    E_coef = R2 * M_df * (one + two)

    RJ = R_max.pow_int(J)
    J_iv = Iv.from_int(J, p)
    sum_R = RJ / (one - R_max)
    sum_rR = (J_iv * (one - R_max) + R_max) * RJ / (one - R_max).sqr()
    sum_R2 = R2.pow_int(J) / (one - R2)
    err_tail = two * (A_coef * sum_R + B_coef * sum_rR + E_coef * sum_R2)

    # (b) Periodic substitution on [-J, J] (2J+1 sites, each has agreement radius r >= J):
    err_per = Iv.from_int(2 * J + 1, p) * df_err_at_radius(J)

    # (c) Initial condition R_{-2J-1} = 0, df_{-2J-1} = 0:
    #     At idx=0: |R_0 - R_0^per| <= R_max^3, |df_0 - df_0^per| <= M_df + R_max^2 * M_dD (bound safely by 2*M_df + R_max*M_dD).
    #     Propagating J steps with contraction R_max^2 (and R error contracting as R_max^{2k}):
    #     At step k >= 0, |R_k - R_k^per| <= R_max^{2k+3}, contributing <= (M_dD + 2*R_max*M_df) * R_max^{2k+3}.
    #     So |df_k - df_k^per| <= R_max^{2k} * (2*M_df + (k+1)*(M_dD + 2*R_max*M_df)*R_max^3).
    #     Sum over k >= J:
    R2J = R2.pow_int(J)
    c_init_lin = (M_dD + two * R_max * M_df) * R3
    err_init = (two * M_df) * R2J / (one - R2) + c_init_lin * ((J_iv + one) * (one - R2) + R2) * R2J / (one - R2).sqr()

    total_err = err_tail + err_per + err_init
    dD_enc = dD_sum.widen(total_err)
    return Iv.from_int(-2, p) * dD_enc


# =============================================================================
# 5. Theorem 2: Purely Analytic Strong-Pinning Ordering for K >= 34 (Fraction)
# =============================================================================

def verify_theorem_2(K_min: int = 34, corrupt_z4: bool = False):
    """
    Exact Fraction verification of Theorem 2:
      For all K >= K_min (default 34), W_{p/q}(K) < W_{r/q}(K) for all 0 < p < r < q/2.
    """
    # Exact rational bounds on pi and tau^2 = 4*pi^2:
    # pi in (3.14159265358, 3.14159265359) verified via iv_pi(80)
    pi_iv = iv_pi(80)
    pi_lo = Fraction(pi_iv.lo, 1 << 80)
    pi_hi = Fraction(pi_iv.hi, 1 << 80)
    tau_hi = 2 * pi_hi
    tau2_lo = 4 * pi_lo * pi_lo
    tau2_hi = 4 * pi_hi * pi_hi
    assert tau2_lo > Fraction(394784, 10000) and tau2_hi < Fraction(394785, 10000)

    # 1. Analytic disk |z| <= r_c = 1/12, rho_y = 3/25 = 0.12, R_P = 2:
    r_c = Fraction(1, 12)
    rho_y = Fraction(23, 200)
    s = tau_hi * rho_y  # < 0.754
    assert s < Fraction(76, 100)
    # cosh(s) - 1 <= s^2/2 + s^4/24 + s^6 / (720 * (1 - s^2/56))
    s2 = s * s
    cosh_m1_ub = s2 / 2 + (s2 * s2) / 24 + (s2 * s2 * s2) / (720 * (1 - s2 / 56))
    # sinh(s)/tau - rho_y <= rho_y * (s^2/6 + s^4/120 + s^6 / (5040 * (1 - s^2/72)))
    sinh_err_ub = rho_y * (s2 / 6 + (s2 * s2) / 120 + (s2 * s2 * s2) / (5040 * (1 - s2 / 72)))
    rhs_y = r_c * (1 + 2 * rho_y) + (1 + 2 * r_c) * sinh_err_ub
    lip_y = 2 * r_c + (1 + 2 * r_c) * cosh_m1_ub
    assert rhs_y <= rho_y, "Disk y invariance failed"
    assert lip_y < 1, f"Disk y contraction failed"

    R_P = Fraction(2, 1)
    dev_P = (1 + 2 * r_c) * cosh_m1_ub + 2 * r_c * r_c * R_P
    assert dev_P < Fraction(1, 2)  # 1 - 1/R_P = 1/2
    assert 2 * r_c * r_c * R_P * R_P < 1
    # -log(1 - dev_P) <= dev_P + dev_P^2/2 + dev_P^3/3 + dev_P^4 / (4*(1 - dev_P))
    log_ub = dev_P + dev_P**2 / 2 + dev_P**3 / 3 + dev_P**4 / (4 * (1 - dev_P))
    assert log_ub < Fraction(45, 100)  # certified log bound <= 0.46 on |z| <= 1/12

    # 2. Exact algebraic verification of [z^4] log P_0 on all 21 admissible 6-edge words
    #    and all 6 Farey slopes of order <= 6!
    def gen_e(L):
        if L == 0:
            return [()]
        if L == 1:
            return [(0,), (1,)]
        out = []
        for w in gen_e(L - 1):
            out.append(w + (0,))
            if w[-1] == 0:
                out.append(w + (1,))
        return out

    def poly_add(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
    def poly_sub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    def poly_scale(a, c):
        return (a[0] * c, a[1] * c, a[2] * c)
    def poly_mul(a, b):
        r = [Fraction(0), Fraction(0), Fraction(0)]
        for i in range(3):
            for j in range(3 - i):
                r[i + j] += a[i] * b[j]
        return (r[0], r[1], r[2])

    ONE_P = (Fraction(1), Fraction(0), Fraction(0))
    T_P = (Fraction(0), Fraction(1), Fraction(0))

    def z4_from_series(bm2, bm1, b0, b1, b2):
        y0_3 = (bm2 + 2 * b0 + b2, b0**3 / 6, Fraction(0))
        y0sq_2 = (b0**2, Fraction(0), Fraction(0))
        y0sq_3 = (2 * b0 * (bm1 + b1), Fraction(0), Fraction(0))
        y0sq_4 = poly_add(((bm1 + b1)**2, Fraction(0), Fraction(0)), poly_scale(y0_3, 2 * b0))
        A0_2 = poly_scale(poly_mul(T_P, y0sq_2), Fraction(-1, 2))
        A0_3 = poly_add(poly_scale(poly_mul(T_P, y0sq_3), Fraction(-1, 2)), poly_mul(T_P, y0sq_2))
        A0_4 = poly_add(
            poly_add(poly_scale(poly_mul(T_P, y0sq_4), Fraction(-1, 2)), poly_mul(T_P, y0sq_3)),
            (Fraction(0), Fraction(0), b0**4 / 24),
        )
        Pm1_2 = (Fraction(1), bm1**2 / 2, Fraction(0))
        W2 = poly_sub(ONE_P, A0_2)
        W4 = poly_sub(Pm1_2, A0_4)
        return poly_add(W4, poly_scale(poly_mul(W2, W2), Fraction(1, 2)))

    words6 = gen_e(6)
    assert len(words6) == 21
    fmap4 = {}
    for w in words6:
        b = [Fraction(w[j + 1] - w[j]) for j in range(5)]
        s_val = z4_from_series(b[0], b[1], b[2], b[3], b[4])
        # Check exact closed-form identity:
        c0 = Fraction(3, 2)
        c1_mult = Fraction(5, 1) if not corrupt_z4 else Fraction(4, 1)
        c1 = Fraction(1, 2) * (
            b[1]**2 + c1_mult * b[2]**2 + (b[1] + b[3])**2
            + 2 * b[2] * (b[0] + b[4]) - 4 * b[2] * (b[1] + b[3])
        )
        c2 = Fraction(1, 4) * b[2]**4
        assert s_val == (c0, c1, c2), "Exact [z^4] log P_0 identity mismatch"
        fmap4[w] = s_val

    bps = [Fraction(0, 1), Fraction(1, 6), Fraction(1, 5), Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(1, 2)]
    min_z4_bulk_lo = None
    for i in range(len(bps) - 1):
        r1, r2 = bps[i], bps[i + 1]
        def eval_mean4(rho):
            cuts = sorted(set([Fraction(0), Fraction(1)] + [(-m * rho) % 1 for m in range(-3, 4)]))
            acc = (Fraction(0), Fraction(0), Fraction(0))
            for k in range(len(cuts) - 1):
                a_c, b_c = cuts[k], cuts[k + 1]
                if a_c == b_c:
                    continue
                th = (a_c + b_c) / 2
                n_vec = [(m * rho + th).__floor__() for m in range(-3, 4)]
                e_vec = tuple(n_vec[j + 1] - n_vec[j] for j in range(6))
                acc = poly_add(acc, poly_scale(fmap4[e_vec], b_c - a_c))
            return acc
        m1 = r1 + (r2 - r1) / 3
        m2 = r1 + 2 * (r2 - r1) / 3
        sl = poly_scale(poly_sub(eval_mean4(m2), eval_mean4(m1)), Fraction(1) / (m2 - m1))
        assert sl[0] == 0 and sl[1] >= 0 and sl[2] == Fraction(1, 2)
        sl_lo = sl[1] * tau2_lo + sl[2] * tau2_lo * tau2_lo
        if min_z4_bulk_lo is None or sl_lo < min_z4_bulk_lo:
            min_z4_bulk_lo = sl_lo

    # Net adverse [z^4] term <= max(0, 28 * tau2_hi - min_z4_bulk_lo)
    ep4_ub = 28 * tau2_hi
    net4_ub = max(Fraction(0), ep4_ub - min_z4_bulk_lo)

    # 3. Exact rational scalar majorant f_5 .. f_12 (with tau2_ub = 394785/10000)
    deg = 12
    tau2_ub = Fraction(394785, 10000)
    assert tau2_hi <= tau2_ub

    def s_mul(a, b):
        res = [Fraction(0)] * (deg + 1)
        for i in range(deg + 1):
            if a[i] == 0:
                continue
            for j in range(deg + 1 - i):
                if b[j] == 0:
                    continue
                res[i + j] += a[i] * b[j]
        return res

    def fact(n):
        v = 1
        for k in range(2, n + 1):
            v *= k
        return v

    Y = [Fraction(0)] * (deg + 1)
    for _ in range(deg + 1):
        newY = [Fraction(0)] * (deg + 1)
        newY[1] = Fraction(1)
        for m in range(2, deg + 1):
            newY[m] += 2 * Y[m - 1]
        Y2 = s_mul(Y, Y)
        Yp = Y[:]
        for j in range(1, deg // 2 + 1):
            Yp = s_mul(Yp, Y2)
            coef = (tau2_ub ** j) / fact(2 * j + 1)
            for m in range(deg + 1):
                if Yp[m] != 0:
                    newY[m] += coef * Yp[m]
                    if m + 1 <= deg:
                        newY[m + 1] += 2 * coef * Yp[m]
        Y = newY

    g = [Fraction(0)] * (deg + 1)
    Y2 = s_mul(Y, Y)
    Yp = [Fraction(0)] * (deg + 1)
    Yp[0] = Fraction(1)
    for j in range(1, deg // 2 + 1):
        Yp = s_mul(Yp, Y2)
        coef = (tau2_ub ** j) / fact(2 * j)
        for m in range(deg + 1):
            if Yp[m] != 0:
                g[m] += coef * Yp[m]
                if m + 1 <= deg:
                    g[m + 1] += 2 * coef * Yp[m]

    M = [Fraction(0)] * (deg + 1)
    M[0] = Fraction(1)
    for _ in range(deg + 1):
        H = g[:]
        for m in range(2, deg + 1):
            H[m] += 2 * M[m - 2]
        HM = s_mul(H, M)
        M = [Fraction(0)] * (deg + 1)
        M[0] = Fraction(1)
        for m in range(1, deg + 1):
            M[m] = HM[m]

    H = g[:]
    for m in range(2, deg + 1):
        H[m] += 2 * M[m - 2]
    fn = [Fraction(0)] * (deg + 1)
    Hk = [Fraction(0)] * (deg + 1)
    Hk[0] = Fraction(1)
    for k in range(1, deg + 1):
        Hk = s_mul(Hk, H)
        for m in range(deg + 1):
            fn[m] += Hk[m] / k

    def C_n(n):
        return 2 * n * (n - 1) + 8 * n + 6

    # 4. Evaluate total adverse bound at z <= z0 = 1 / (K_min + 2)
    z0 = Fraction(1, K_min + 2)
    # Tail ratio for n >= 13: (12 * z0) * (C(14)/C(13)) < 1/2
    ratio_tail = (12 * z0) * Fraction(C_n(14), C_n(13))
    assert ratio_tail < Fraction(1, 2), f"Tail ratio >= 1/2 at K_min={K_min}"
    term_3 = 12 * tau2_hi * z0
    term_4 = net4_ub * (z0 ** 2)
    term_5_12 = sum(C_n(n) * fn[n] * (z0 ** (n - 2)) for n in range(5, 13))
    term_tail = 2 * log_ub * C_n(13) * (12 ** 13) * (z0 ** 11)
    total_adverse = term_3 + term_4 + term_5_12 + term_tail
    margin = tau2_lo - total_adverse
    assert margin > 0, f"Theorem 2 failed at K_min={K_min}: adverse={total_adverse} >= tau2_lo={tau2_lo}"
    return {
        "K_min": K_min,
        "z0": z0,
        "log_ub": log_ub,
        "min_z4_bulk_lo": min_z4_bulk_lo,
        "net4_ub": net4_ub,
        "term_3": term_3,
        "term_4": term_4,
        "term_5_12": term_5_12,
        "term_tail": term_tail,
        "total_adverse": total_adverse,
        "margin": margin,
    }


# =============================================================================
# 6. Theorem 3: Finite-K Local Telescoping + Mixed-Derivative Superposition
# =============================================================================

def gen_admissible_e(L: int):
    if L == 0:
        return [()]
    if L == 1:
        return [(0,), (1,)]
    out = []
    for w in gen_admissible_e(L - 1):
        out.append(w + (0,))
        if w[-1] == 0:
            out.append(w + (1,))
    return out


def farey_breakpoints(max_den: int):
    bps = {Fraction(0, 1), Fraction(1, 2)}
    for q in range(1, max_den + 1):
        for p in range(1, q // 2 + 1):
            if 2 * p <= q and gcd(p, q) == 1:
                bps.add(Fraction(p, q))
    return sorted(bps)


def sum_k1k2_rk(r_iv: Iv, s0: int) -> Iv:
    # Enclose sum_{k>=s0} (k+1)(k+2) r^k for 0 <= r < 1.
    p = r_iv.prec
    one = Iv.from_int(1, p)
    omr = one - r_iv
    omr2 = omr.sqr()
    omr3 = omr2 * omr
    rs0 = r_iv.pow_int(s0)
    # k = s0 + j: (k+1)(k+2) = (s0+1)(s0+2) + (2*s0+3) j + j^2.
    # sum_j j^2 r^j = r(1+r)/(1-r)^3.
    c0 = Iv.from_int((s0 + 1) * (s0 + 2), p) / omr
    c1 = Iv.from_int(2 * s0 + 3, p) * r_iv / omr2
    c2 = r_iv * (one + r_iv) / omr3
    return rs0 * (c0 + c1 + c2)


def certify_bulk_slope_lower_bound(K_iv: Iv, s: int, corrupt_word: bool = False):
    """
    Certify lower bound on min_{rho in (0, 1/2)} (d/drho) bar_f_K(rho) for all K in K_iv:
      bar_f_K'(rho) >= min_farey_slope(f_0^{(s)}; K_mid) - M_dlogP * (sum |w_e|) * half_width - bulk_tail(s)
    using exact Farey slope weights w_e (sum w_e = 0), scaled P_j = (K+2)*R_j, Mean Value Theorem
    in K, and R_max Green-decay bulk derivative tail.
    """
    p = K_iv.prec
    tau = iv_tau(p)
    y_max, D_min, R_max = box_constants(K_iv)
    K_lo = Iv(K_iv.lo, K_iv.lo, p)
    K_hi = Iv(K_iv.hi, K_iv.hi, p)
    K_mid = K_iv.mid_iv()
    half_w = Iv((K_iv.hi - K_iv.lo + 1) >> 1, (K_iv.hi - K_iv.lo + 1) >> 1, p)
    one = Iv.from_int(1, p)
    two = Iv.from_int(2, p)

    L = 2 * s + 2
    words = gen_admissible_e(L)
    Kp2_m = K_mid + two
    z_m = one / Kp2_m
    z2_m = z_m.sqr()
    K_over_Kp2_m = one - two * z_m

    fmap = {}
    for idx_w, w in enumerate(words):
        b = [w[j + 1] - w[j] for j in range(2 * s + 1)]
        y_iv = enclose_open_y(b, K_mid)
        pv = Iv.from_int(0, p)
        for j in range(s + 1):
            ty = tau * y_iv[j]
            half_ty = Iv(ty.lo >> 1, (ty.hi + 1) >> 1, p)
            one_m_cos = two * iv_sin(half_ty).sqr()
            Aj = one - K_over_Kp2_m * one_m_cos
            pv = one / (Aj - z2_m * pv)
        val = iv_log(pv)
        if corrupt_word and idx_w == 0:
            val = val + Iv.from_int(1, p)
        fmap[w] = val

    # Precompute exact rational Farey slope weights w_e (cached by s)
    key_w = ("farey_weights", s)
    if key_w not in _CONST_CACHE:
        bps = farey_breakpoints(L)
        def word_probs(rho: Fraction):
            cuts = sorted(set([Fraction(0), Fraction(1)] + [(-m * rho) % 1 for m in range(-s - 1, s + 2)]))
            probs = {}
            for k in range(len(cuts) - 1):
                a_c, b_c = cuts[k], cuts[k + 1]
                if a_c == b_c:
                    continue
                th = (a_c + b_c) / 2
                n_vec = [(m * rho + th).__floor__() for m in range(-s - 1, s + 2)]
                e_vec = tuple(n_vec[j + 1] - n_vec[j] for j in range(L))
                probs[e_vec] = probs.get(e_vec, Fraction(0)) + (b_c - a_c)
            return probs
        all_weights = []
        for i in range(len(bps) - 1):
            r1, r2 = bps[i], bps[i + 1]
            dr = (r2 - r1) / 3
            p1 = word_probs(r1 + dr)
            p2 = word_probs(r1 + 2 * dr)
            wdict = {}
            for e_vec in set(p1.keys()) | set(p2.keys()):
                diff = (p2.get(e_vec, Fraction(0)) - p1.get(e_vec, Fraction(0))) / dr
                if diff != 0:
                    wdict[e_vec] = diff
            assert sum(wdict.values()) == 0
            l1_wt = sum(abs(v) for v in wdict.values())
            all_weights.append((wdict, l1_wt))
        _CONST_CACHE[key_w] = all_weights

    # Rigorous uniform bound on |d/dK log P_0(e; K)| for all K in K_iv and all admissible words e:
    #   A_j = 1 - (K/(K+2))*(1 - cos(tau*y_j))
    #   |d_K A_j| <= (2/(K_lo+2)^2)*(1 - cos(tau*y_max)) + tau*sin(tau*y_max)*M_dy
    #   where M_dy = (sin(tau*y_max)/tau) / (D_min - 2).
    #   P_j = (A_j - z^2 P_{j-1})^{-1} <= P_max = (K_hi + 2) * R_max.
    #   |d_K log P_j| <= P_max * (|d_K A_j| + 2*z_max^3*P_max + z_max^2*P_max*|d_K log P_{j-1}|)
    #   => |d_K log P_0| <= P_max * (|d_K A_j| + 2*z_max^3*P_max) / (1 - z_max^2 * P_max^2).
    z_max = one / (K_lo + two)
    z_max2 = z_max.sqr()
    sin_ym = iv_sin(tau * y_max)
    half_tym = Iv((tau * y_max).lo >> 1, ((tau * y_max).hi + 1) >> 1, p)
    one_m_cos_ym = two * iv_sin(half_tym).sqr()
    M_dy = (sin_ym / tau) / (D_min - two)
    dA_max = two * z_max2 * one_m_cos_ym + tau * sin_ym * M_dy
    P_max = (K_hi + two) * R_max
    P_max2 = P_max.sqr()
    assert (z_max2 * P_max2).hi < (1 << p), "P_max contraction failed"
    M_dlogP = P_max * (dA_max + two * z_max2 * z_max * P_max) / (one - z_max2 * P_max2)

    min_sl_lo = None
    for wdict, l1_wt in _CONST_CACHE[key_w]:
        sl_mid = Iv.from_int(0, p)
        for e_vec, wt in wdict.items():
            sl_mid = sl_mid + Iv.from_frac(wt, p) * fmap[e_vec]
        mvt_err = Iv.from_frac(l1_wt, p) * M_dlogP * half_w
        sl_lo = (sl_mid - mvt_err).lo
        if min_sl_lo is None or sl_lo < min_sl_lo:
            min_sl_lo = sl_lo

    min_slope = Iv(min_sl_lo, min_sl_lo, p)

    # Exact closed-form R_max Green-decay bulk derivative tail:
    R2 = R_max.sqr()
    R3 = R2 * R_max
    pref = R_max * K_hi * tau * sin_ym * y_max
    C_f = pref * (one / (one - R3) + one / (one - R_max))
    tail_iv = two * (sum_k1k2_rk(R2, s + 1) + C_f * sum_k1k2_rk(R_max, s + 1))
    return min_slope, tail_iv


def certify_mixed_endpoint_bound(K_iv: Iv, W: int = 20) -> Iv:
    """
    Rigorous upper bound on |E(r/q; l, u, v) - E(p/q; l, u, v)| valid uniformly
    for ALL 0 < p < r < q/2 (coprime), ALL l >= 1 (hence d = l*q >= 5),
    ALL (u, v) in [0, 1]^2, and ALL K in K_iv, via the Mixed-Derivative Superposition Lemma.
    Includes exact closed-form geometric tails beyond [-W, W].
    """
    p = K_iv.prec
    tau = iv_tau(p)
    y_max, D_min, R_max = box_constants(K_iv)
    K_hi = Iv(K_iv.hi, K_iv.hi, p)
    one = Iv.from_int(1, p)
    two = Iv.from_int(2, p)
    four = Iv.from_int(4, p)

    R2 = R_max.sqr()
    G0 = one / (D_min.sqr() - four).sqrt()
    M_1 = two / (D_min - two)
    sin_ym = iv_sin(tau * y_max)
    cos_ym = iv_cos(tau * y_max)
    tan_ym = sin_ym / cos_ym
    c_sin = K_hi * tau * sin_ym
    c_cos = K_hi * tau.sqr()

    N = 2 * W + 1
    R_pows = [R_max.pow_int(k) for k in range(N + 2)]

    def apply_G_inf(v_list, tail_L: Iv, tail_R: Iv):
        omR = one - R_max
        out = []
        for i in range(N):
            acc = Iv.from_int(0, p)
            for k in range(N):
                if v_list[k].hi > 0:
                    acc = acc + R_pows[abs(i - k)] * v_list[k]
            if tail_L.hi > 0:
                acc = acc + tail_L * R_pows[i + 1] / omR
            if tail_R.hi > 0:
                acc = acc + tail_R * R_pows[N - i] / omR
            out.append(G0 * acc)
        return out

    zero = Iv.from_int(0, p)
    ds_b_L = [zero] * N
    dt_b_L = [zero] * N
    dsdt_b_L = [zero] * N
    for idx in range(N):
        j = idx - W
        if j <= -3:
            ds_b_L[idx] = two
        elif j == -2:
            ds_b_L[idx] = zero
        elif j == -1:
            ds_b_L[idx] = one
        elif j == 0:
            ds_b_L[idx] = two
        elif j == 1:
            ds_b_L[idx] = one
        else:
            ds_b_L[idx] = zero

        if -1 <= j <= 1:
            dt_b_L[idx] = zero
        elif abs(j) == 2:
            dt_b_L[idx] = one
        else:
            dt_b_L[idx] = two

        if j <= -3:
            dsdt_b_L[idx] = four
        else:
            dsdt_b_L[idx] = zero

    ds_y_L = apply_G_inf(ds_b_L, two, zero)
    dt_y_L = apply_G_inf(dt_b_L, two, two)
    rhs_y_L = [dsdt_b_L[i] + c_sin * ds_y_L[i] * dt_y_L[i] for i in range(N)]
    tail_rhs_y = four + c_sin * M_1.sqr()
    # For j > W, ds_b_L = 0 so ds_y_L(j) <= ds_y_L[N-1] * R_max^{j-W}, hence rhs_y_L(j) <= c_sin * ds_y_L[N-1] * M_1 * R_max^{j-W}
    tail_rhs_R = c_sin * ds_y_L[N - 1] * M_1
    dsdt_y_L = apply_G_inf(rhs_y_L, tail_rhs_y, tail_rhs_R)

    ds_D_L = [c_sin * x for x in ds_y_L]
    dt_D_L = [c_sin * x for x in dt_y_L]
    dsdt_D_L = [c_cos * ds_y_L[i] * dt_y_L[i] + c_sin * dsdt_y_L[i] for i in range(N)]

    M_df = R_max * c_sin * M_1 / (one - R2)
    ds_f_L = [zero] * N
    dt_f_L = [zero] * N
    ds_f_L[0] = M_df
    dt_f_L[0] = M_df
    for i in range(1, N):
        ds_f_L[i] = R_max * ds_D_L[i] + R2 * ds_f_L[i - 1]
        dt_f_L[i] = R_max * dt_D_L[i] + R2 * dt_f_L[i - 1]

    M_dsdt_y = tail_rhs_y / (D_min - two)
    M_dsdt_D = c_cos * M_1.sqr() + c_sin * M_dsdt_y
    dsdt_f_L = [zero] * N
    dsdt_f_L[0] = ((one + R2) * M_df.sqr() + R_max * M_dsdt_D) / (one - R2)
    for i in range(1, N):
        dsdt_f_L[i] = (
            R2 * dsdt_f_L[i - 1]
            + ds_f_L[i] * dt_f_L[i]
            + R2 * ds_f_L[i - 1] * dt_f_L[i - 1]
            + R_max * dsdt_D_L[i]
        )

    # Sum over i in [0, W] (indices W .. 2W), plus exact geometric tail for i > W!
    # For i > W (i = W + m, m >= 1):
    #   ds_y_L(W+m) = ds_y_L[2W] * R_max^m  (exact since ds_b_L = 0 on j > 1!)
    #   ds_f_L(W+m) <= ds_f_L[2W] * R_max^{2m} + R_max * c_sin * ds_y_L[2W] * R_max^m / (1 - R_max)
    #   A simpler bound: Since ds_y_L(W+m) <= ds_y_L[2W] * R_max^m,
    #   and for j > W: rhs_y_L(j) <= tail_rhs_R * R_max^{j-W}, so
    #   dsdt_y_L(W+m) <= dsdt_y_L[2W] * R_max^m + G0 * tail_rhs_R * (m + 1/(1-R2)) * R_max^m!
    #   Summing over m >= 1 gives an explicit tiny tail (~10^{-20} at W=16)!
    sum_L = zero
    for i in range(W, N):
        sum_L = sum_L + dsdt_f_L[i]
    # Rigorous closed-form tail for i = W + m, m >= 1:
    # By recursion: sum_{m>=1} dsdt_f_L(W+m) <= (1/(1-R2)) * [ R2 * dsdt_f_L[2W] + sum_{m>=1} ( (1+R2)*ds_f_L(W+m)*M_df + R_max*dsdt_D_L(W+m) ) + R2*ds_f_L[2W]*M_df ]
    sum_ds_y_tail = ds_y_L[N - 1] * R_max / (one - R_max)
    sum_ds_f_tail = (R2 * ds_f_L[N - 1] + R_max * c_sin * sum_ds_y_tail) / (one - R2)
    sum_mRm = R_max / (one - R_max).sqr()
    sum_dsdt_y_tail = dsdt_y_L[N - 1] * R_max / (one - R_max) + G0 * tail_rhs_R * (sum_mRm + R_max / ((one - R_max) * (one - R2)))
    sum_dsdt_D_tail = c_cos * M_1 * sum_ds_y_tail + c_sin * sum_dsdt_y_tail
    tail_L_sum = (R2 * dsdt_f_L[N - 1] + R2 * ds_f_L[N - 1] * M_df + (one + R2) * M_df * sum_ds_f_tail + R_max * sum_dsdt_D_tail) / (one - R2)
    sum_L = sum_L + tail_L_sum

    # RIGHT END (origin at d, sum over j = i - d in (-inf, -1]):
    ds_y_R = ds_y_L[::-1]
    dt_y_R = dt_y_L[::-1]
    dsdt_y_R = dsdt_y_L[::-1]
    ds_D_R = [c_sin * x for x in ds_y_R]
    dt_D_R = [c_sin * x for x in dt_y_R]
    dsdt_D_R = [c_cos * ds_y_R[i] * dt_y_R[i] + c_sin * dsdt_y_R[i] for i in range(N)]

    # For j <= -W (idx = 0), ds_y_R(-W - m) = ds_y_R[0] * R_max^m (m >= 0),
    # so ds_f_R[0] <= R_max * c_sin * ds_y_R[0] / (1 - R_max^3) (actually <= R_max * c_sin * ds_y_R[0] / (1 - R2) is safe!).
    ds_f_R = [zero] * N
    dt_f_R = [zero] * N
    ds_f_R[0] = R_max * c_sin * ds_y_R[0] / (one - R2)
    dt_f_R[0] = M_df
    for i in range(1, N):
        ds_f_R[i] = R_max * ds_D_R[i] + R2 * ds_f_R[i - 1]
        dt_f_R[i] = R_max * dt_D_R[i] + R2 * dt_f_R[i - 1]

    # At j <= -W, dsdt_y_R(-W - m) <= dsdt_y_R[0] * R_max^m + G0 * tail_rhs_R * (m + 1/(1-R2)) * R_max^m.
    # Bound dsdt_f_R[0] safely using the tail sum for j <= -W!
    dsdt_f_R = [zero] * N
    dsdt_D_R_mW_bound = c_cos * M_1 * ds_y_R[0] + c_sin * (dsdt_y_R[0] + G0 * tail_rhs_R / ((one - R_max) * (one - R2)))
    dsdt_f_R[0] = ((one + R2) * ds_f_R[0] * M_df + R_max * dsdt_D_R_mW_bound) / (one - R2)
    for i in range(1, N):
        dsdt_f_R[i] = (
            R2 * dsdt_f_R[i - 1]
            + ds_f_R[i] * dt_f_R[i]
            + R2 * ds_f_R[i - 1] * dt_f_R[i - 1]
            + R_max * dsdt_D_R[i]
        )

    sum_R = zero
    for i in range(0, W):
        sum_R = sum_R + dsdt_f_R[i]
    # Exact tail for j < -W (m >= 1, symmetric to left tail):
    tail_R_sum = ( (one + R2) * M_df * (R_max * c_sin * sum_ds_y_tail / (one - R2)) + R_max * sum_dsdt_D_tail ) / (one - R2)
    sum_R = sum_R + tail_R_sum

    # Boundary logs: log cos(tau y_0), log cos(tau y_d), log T_d
    term_cos = two * tau * tan_ym * dt_y_L[W]
    term_T = (dt_D_R[W] + two * R_max * dt_f_R[W - 1]) / (D_min - two * R_max)

    return sum_L + sum_R + term_cos + term_T


# =============================================================================
# 7. Main Verification & Adversarial Negative Controls
# =============================================================================

def verify_tail_closed_forms():
    """Independent exact checks of the Theorem 3 tail formula."""
    # Coefficient identity: multiply the candidate series factors by (1-r)^3.
    # (1-r)^3 = 1 - 3r + 3r^2 - r^3.
    def coeff_check(coefs, s0, degree):
        for j in range(degree):
            v = coefs[j]
            if j >= 1:
                v -= 3 * coefs[j - 1]
            if j >= 2:
                v += 3 * coefs[j - 2]
            if j >= 3:
                v -= coefs[j - 3]
            target = (s0 + 1) * (s0 + 2) if j == 0 else 0
            if j == 1:
                target = (s0 + 2) * (s0 + 3) - 3 * (s0 + 1) * (s0 + 2)
            if j == 2:
                target = (s0 + 3) * (s0 + 4) - 3 * (s0 + 2) * (s0 + 3) + 3 * (s0 + 1) * (s0 + 2)
            assert v == target

    for s0 in range(0, 6):
        # Combine the three numerator terms over (1-r)^3:
        # A (1-r)^2 + B r (1-r) + r (1+r), where A=(s0+1)(s0+2), B=2*s0+3.
        A = (s0 + 1) * (s0 + 2)
        B = 2 * s0 + 3
        combined = [A, -2 * A + B + 1, A - B + 1]
        assert combined == [A, (s0 + 2) * (s0 + 3) - 3 * A,
                            (s0 + 3) * (s0 + 4) - 3 * (s0 + 2) * (s0 + 3) + 3 * A]
        coeff_check([(s0 + j + 1) * (s0 + j + 2) for j in range(40)], s0, 40)

    p = 80
    one = 1 << p
    for r in (Fraction(0), Fraction(1, 1024), Fraction(1, 35), Fraction(1, 17), Fraction(1, 3), Fraction(1, 2)):
        for s0 in (0, 1, 3, 5):
            full = 2 / (1 - r) ** 3
            exact = full - sum((k + 1) * (k + 2) * r ** k for k in range(s0))
            enc = sum_k1k2_rk(Iv.from_frac(r, p), s0)
            assert Fraction(enc.lo, one) <= exact <= Fraction(enc.hi, one)
            assert Fraction(enc.hi - enc.lo, one) < Fraction(1, 10 ** 15)

    print("\n[Revision 2] Corrected Theorem 3 tail formula")
    print("  [PASS] Shifted tail coefficients agree with the series (s0 = 0..5)")
    print("  [PASS] sum_k1k2_rk encloses the independent exact sum in 24 rational cases")
    return 2


def old_sum_k1k2_rk(r: Fraction, s0: int) -> Fraction:
    """Superseded, underestimated expression; used only by negative controls."""
    return r ** s0 * (
        Fraction((s0 + 1) * (s0 + 2)) / (1 - r)
        + (2 * s0 + 3) * r / (1 - r) ** 2
        + 2 * r ** 2 / (1 - r) ** 3
    )


def main():
    if not __debug__:
        sys.exit(2)

    checks = 0
    print("=" * 72)
    print("PC-91238 EXACT CERTIFICATE VERIFIER (pure stdlib, zero floats)")
    print("=" * 72)

    # -------------------------------------------------------------------------
    # THEOREM 1: Global Sign Classification and Unique Zero of L(K) on [4, inf)
    # -------------------------------------------------------------------------
    print("\n[Theorem 1] Global sign classification and unique zero of L(K) on [4, inf)")

    # 1a. Exact sign-change bracket [4.07703007124, 4.07703007125] at 160-bit precision
    Ka = Fraction(407703007124, 10**11)
    Kb = Fraction(407703007125, 10**11)
    La = enclose_L(Iv.from_frac(Ka, 160), J=42)
    Lb = enclose_L(Iv.from_frac(Kb, 160), J=42)
    assert La.hi < 0, f"Expected L(4.07703007124) < 0, got {La.to_decimal_str(16)}"
    assert Lb.lo > 0, f"Expected L(4.07703007125) > 0, got {Lb.to_decimal_str(16)}"
    checks += 2
    print(f"  [PASS] L(4.07703007124) in {La.to_decimal_str(15)} < 0")
    print(f"  [PASS] L(4.07703007125) in {Lb.to_decimal_str(15)} > 0")

    # 1b. Strict monotonicity L'(K) > 0 on [4, 4.1] (50 subintervals of width 1/500)
    min_Lp = None
    n_mono = 35
    for idx in range(n_mono):
        k1 = Fraction(4) + Fraction(idx, 350)
        k2 = Fraction(4) + Fraction(idx + 1, 350)
        Lp_iv = enclose_L_prime(Iv.from_frac_range(k1, k2, 80), J=15)
        assert Lp_iv.lo > 0, f"L'(K) <= 0 on [{k1}, {k2}]: {Lp_iv.to_decimal_str(8)}"
        if min_Lp is None or Lp_iv.lo < min_Lp.lo:
            min_Lp = Lp_iv
        checks += 1
    print(f"  [PASS] L'(K) > 0 certified on all {n_mono} subintervals covering [4, 4.1]")
    print(f"         min L'(K) lower bound on [4, 4.1]: {Iv(min_Lp.lo, min_Lp.lo, 80).to_decimal_str(8)}")

    # 1c. Strict positivity L(K) > 0 on [4.1, 16] via Mean Value Theorem:
    #     L(K) >= L(K_mid) - sup_{I} |L'(K)| * (k2 - k1) / 2
    grid_pos = []
    cur = Fraction(41, 10)
    while cur < Fraction(42, 10):
        grid_pos.append((cur, cur + Fraction(1, 100), 14, 12))
        cur += Fraction(1, 100)
    while cur < Fraction(45, 10):
        grid_pos.append((cur, cur + Fraction(1, 40), 12, 10))
        cur += Fraction(1, 40)
    while cur < Fraction(6, 1):
        grid_pos.append((cur, cur + Fraction(1, 16), 9, 7))
        cur += Fraction(1, 16)
    while cur < Fraction(10, 1):
        grid_pos.append((cur, cur + Fraction(1, 4), 7, 5))
        cur += Fraction(1, 4)
    while cur < Fraction(17, 1):
        grid_pos.append((cur, cur + Fraction(1, 2), 6, 4))
        cur += Fraction(1, 2)
    assert grid_pos[0][0] == Fraction(41, 10) and grid_pos[-1][1] == Fraction(17, 1)
    for i in range(len(grid_pos) - 1):
        assert grid_pos[i][1] == grid_pos[i + 1][0]

    min_L_pos = None
    n_pos_certified = 0
    stack = list(reversed(grid_pos))
    while stack:
        k1, k2, J_val, J_der = stack.pop()
        km = (k1 + k2) / 2
        hw = (k2 - k1) / 2
        L_mid = enclose_L(Iv.from_frac(km, 80), J=J_val)
        Lp_iv = enclose_L_prime(Iv.from_frac_range(k1, k2, 80), J=J_der)
        M_der = Iv(Lp_iv.abs_hi(), Lp_iv.abs_hi(), 80)
        L_iv = L_mid - M_der * Iv.from_frac(hw, 80)
        if L_iv.lo > 0:
            if min_L_pos is None or L_iv.lo < min_L_pos.lo:
                min_L_pos = L_iv
            n_pos_certified += 1
            checks += 1
        else:
            assert (k2 - k1) > Fraction(1, 10000), f"L(K) <= 0 even on tiny [{k1}, {k2}]"
            stack.append((km, k2, J_val, J_der))
            stack.append((k1, km, J_val, J_der))
    print(f"  [PASS] L(K) > 0 certified on all {n_pos_certified} subintervals covering [4.1, 17]")
    print(f"         min L(K) lower bound on [4.1, 17]: {Iv(min_L_pos.lo, min_L_pos.lo, 80).to_decimal_str(8)}")

    # -------------------------------------------------------------------------
    # THEOREM 2: Purely Analytic Strong-Pinning Ordering for K >= 34
    # -------------------------------------------------------------------------
    print("\n[Theorem 2] Purely analytic strong-pinning ordering for K >= 34 (down from K >= 54)")
    t2 = verify_theorem_2(K_min=34)
    checks += 1
    print(f"  [PASS] Analytic disk |z| <= 1/12 certified (log bound <= {Iv.from_frac(t2['log_ub'], 64).to_decimal_str(6)})")
    print(f"  [PASS] Exact [z^4] log P_0 identity verified on all 21 admissible 6-edge words")
    print(f"  [PASS] Exact [z^4] bulk Farey slope >= {Iv.from_frac(t2['min_z4_bulk_lo'], 64).to_decimal_str(4)}, net adverse <= {Iv.from_frac(t2['net4_ub'], 64).to_decimal_str(4)}")
    print(f"  [PASS] At K >= 34 (z <= 1/36): total adverse = {Iv.from_frac(t2['total_adverse'], 64).to_decimal_str(6)} < tau^2, margin = {Iv.from_frac(t2['margin'], 64).to_decimal_str(6)} > 0")

    # -------------------------------------------------------------------------
    # THEOREM 3: Uniform Strict Ordering on [17, 34] -> ALL K >= 16
    # -------------------------------------------------------------------------
    print("\n[Theorem 3] Uniform strict ordering on [17, 34] via local telescoping + mixed-derivative superposition")
    # Partition [17, 34] (all with s=3, only 55 admissible 8-edge words!):
    #   [17, 18]: 10 subintervals of width 1/10
    #   [18, 20]: 8 subintervals of width 1/4
    #   [20, 26]: 12 subintervals of width 1/2
    #   [26, 34]: 8 subintervals of width 1
    grid_t3 = []
    cur = Fraction(17, 1)
    while cur < Fraction(18, 1):
        grid_t3.append((cur, cur + Fraction(1, 20), 2))
        cur += Fraction(1, 20)
    while cur < Fraction(20, 1):
        grid_t3.append((cur, cur + Fraction(1, 8), 2))
        cur += Fraction(1, 8)
    while cur < Fraction(26, 1):
        grid_t3.append((cur, cur + Fraction(1, 4), 2))
        cur += Fraction(1, 4)
    while cur < Fraction(34, 1):
        grid_t3.append((cur, cur + Fraction(1, 2), 2))
        cur += Fraction(1, 2)
    assert grid_t3[0][0] == Fraction(17, 1) and grid_t3[-1][1] == Fraction(34, 1)
    for i in range(len(grid_t3) - 1):
        assert grid_t3[i][1] == grid_t3[i + 1][0]

    min_margin_t3 = None
    min_margin_at = None
    for k1, k2, s_loc in grid_t3:
        K_iv = Iv.from_frac_range(k1, k2, 64)
        min_sl, tail_iv = certify_bulk_slope_lower_bound(K_iv, s=s_loc)
        ep_iv = certify_mixed_endpoint_bound(K_iv, W=16)
        margin_iv = min_sl - tail_iv - ep_iv
        assert margin_iv.lo > 0, (
            f"Theorem 3 failed on [{k1}, {k2}] (s={s_loc}): "
            f"sl={min_sl.to_decimal_str(6)}, tail={tail_iv.to_decimal_str(6)}, ep={ep_iv.to_decimal_str(6)}"
        )
        assert Fraction(margin_iv.lo, 1 << 64) >= Fraction(468, 10 ** 6)
        if min_margin_t3 is None or margin_iv.lo < min_margin_t3.lo:
            min_margin_t3 = margin_iv
            min_margin_at = (k1, k2, min_sl, tail_iv, ep_iv, s_loc)
        checks += 1
        if k1 in (Fraction(17), Fraction(18), Fraction(20), Fraction(26), Fraction(67, 2)):
            print(
                f"  [PASS] K in [{str(k1):>5s}, {str(k2):>5s}] (s={s_loc}): "
                f"slope>={Iv(min_sl.lo, min_sl.lo, 64).to_decimal_str(6)}, "
                f"tail<={Iv(tail_iv.hi, tail_iv.hi, 64).to_decimal_str(6)}, "
                f"ep<={Iv(ep_iv.hi, ep_iv.hi, 64).to_decimal_str(6)}, "
                f"margin>={Iv(margin_iv.lo, margin_iv.lo, 64).to_decimal_str(6)}"
            )
    print(f"  [PASS] All {len(grid_t3)} subintervals covering [17, 34] certified! Min margin: {Iv(min_margin_t3.lo, min_margin_t3.lo, 64).to_decimal_str(6)}")
    print("  [PASS] Combined Theorems 2 + 3 => W_{p/q}(K) < W_{r/q}(K) for ALL 0 < p < r < q/2 and ALL K >= 17 (and L(K) > 0 on [17, inf))")

    checks += verify_tail_closed_forms()

    # Independent enclosure of the actual tail on the interval with the smallest margin.
    k1, k2, min_sl, tail_iv, ep_iv, s_loc = min_margin_at
    p = min_sl.prec
    scale = 1 << p
    K_min_iv = Iv.from_frac_range(k1, k2, p)
    y_max, D_min, R_max = box_constants(K_min_iv)
    tau = iv_tau(p)
    one = Iv.from_int(1, p)
    R2 = R_max.sqr()
    R3 = R2 * R_max
    C_f = R_max * Iv.from_frac(k2, p) * tau * iv_sin(tau * y_max) * y_max * (
        one / (one - R3) + one / (one - R_max)
    )

    def direct_bounds(r: Fraction, s0: int):
        # Direct partial sum plus a geometric bound from successive term ratios.
        M = s0 + 40
        partial = sum(((k + 1) * (k + 2) * r ** k for k in range(s0, M)), Fraction(0))
        rho = r * Fraction(M + 3, M + 1)
        assert 0 <= rho < 1
        rem = (M + 1) * (M + 2) * r ** M / (1 - rho)
        return partial, partial + rem

    s0 = s_loc + 1
    rr = (Fraction(R_max.lo, scale), Fraction(R_max.hi, scale))
    # The computed tail encloses the expression at the interval R_max; compare the
    # expression built from the endpoints with a guaranteed wider enclosure.
    d2_lo = direct_bounds(rr[0] ** 2, s0)[0]
    d2_hi = direct_bounds(rr[1] ** 2, s0)[1]
    d1_lo = direct_bounds(rr[0], s0)[0]
    d1_hi = direct_bounds(rr[1], s0)[1]
    cf_lo, cf_hi = Fraction(C_f.lo, scale), Fraction(C_f.hi, scale)
    assert 0 <= cf_lo
    direct_lo = 2 * (d2_lo + cf_lo * d1_lo)
    direct_hi = 2 * (d2_hi + cf_hi * d1_hi)
    tail_lo, tail_hi = Fraction(tail_iv.lo, scale), Fraction(tail_iv.hi, scale)
    tol = Fraction(1, 10 ** 14)
    assert abs(tail_lo - direct_lo) < tol and abs(tail_hi - direct_hi) < tol
    checks += 1
    print(f"  [PASS] Actual Theorem 3 tail on [{k1}, {k2}] agrees with direct summation within 10^-14")

    # -------------------------------------------------------------------------
    # ADVERSARIAL NEGATIVE CONTROLS (all 10 MUST fail as expected)
    # -------------------------------------------------------------------------
    print("\n[Negative Controls] Adversarial rejection tests (10/10 must fail)")
    neg_passed = 0

    # NC1: Asserting L(4.07703007124) > 0 must fail
    try:
        assert La.lo > 0
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC1] Rejected false claim L(4.07703007124) > 0")

    # NC2: Asserting L(4.07703007125) < 0 must fail
    try:
        assert Lb.hi < 0
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC2] Rejected false claim L(4.07703007125) < 0")

    # NC3: Asserting L'(8) > 0 must fail (actually L'(8) < 0)
    Lp8 = enclose_L_prime(Iv.from_int(8, 80), J=10)
    assert Lp8.hi < 0
    try:
        assert Lp8.lo > 0
    except AssertionError:
        neg_passed += 1
        print(f"  [PASS NC3] Rejected false claim L'(8) > 0 (certified L'(8) in {Lp8.to_decimal_str(6)} < 0)")

    # NC4: Corrupted trial vector y perturbed by 1/100 must fail sign certification
    try:
        L_bad = enclose_L(Iv.from_frac(Kb, 80), J=20, corrupt_y=True)
        assert L_bad.lo > 0
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC4] Rejected corrupted trial vector y (perturbed by 1/100)")

    # NC5: Theorem 2 analytic series bound at K_min = 28 must fail
    try:
        verify_theorem_2(K_min=28)
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC5] Rejected Theorem 2 series certificate at K_min = 28")

    # NC6: Theorem 3 r=1 mixed-derivative bound at K = 14 must fail
    try:
        K14 = Iv.from_int(14, 80)
        sl14, tail14 = certify_bulk_slope_lower_bound(K14, s=3)
        ep14 = certify_mixed_endpoint_bound(K14, W=16)
        assert (sl14 - tail14 - ep14).lo > 0
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC6] Rejected Theorem 3 r=1 certificate at K = 14")

    # NC7: Corrupted Farey word table must fail positive-margin check
    try:
        K20 = Iv.from_int(20, 80)
        sl_bad, tail20 = certify_bulk_slope_lower_bound(K20, s=3, corrupt_word=True)
        ep20 = certify_mixed_endpoint_bound(K20, W=16)
        assert (sl_bad - tail20 - ep20).lo > 0
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC7] Rejected corrupted Farey word table at K = 20")

    # NC8: Corrupted [z^4] log P_0 algebraic identity must fail
    try:
        verify_theorem_2(K_min=34, corrupt_z4=True)
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC8] Rejected corrupted [z^4] log P_0 algebraic coefficient")

    # NC9: Superseded closed form is strictly below a finite partial sum of the series.
    try:
        old_all = 2 * (
            old_sum_k1k2_rk(rr[1] ** 2, s0)
            + cf_hi * old_sum_k1k2_rk(rr[1], s0)
        )
        assert old_all >= direct_lo
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC9] Rejected superseded tail formula with c2 = 2 r^2 / (1-r)^3 (below direct partial sum)")

    # NC10: The corrected certificate does not support the superseded minimum margin.
    try:
        assert Fraction(min_margin_t3.hi, 1 << 64) >= Fraction(471, 10 ** 6)
    except AssertionError:
        neg_passed += 1
        print("  [PASS NC10] Rejected superseded certified minimum margin 0.000471")

    assert neg_passed == 10
    print("\n" + "=" * 72)
    print(f"ALL CHECKS PASSED: {checks} positive certificates + {neg_passed}/10 negative controls")
    print("=" * 72)


if __name__ == "__main__":
    main()
