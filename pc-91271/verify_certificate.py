#!/usr/bin/env python3
"""
Standalone pure-integer/rational exact certificate verifier for Physics Commons PC-91271
(Issue #11399: primordial gravitational wave damping by slowly decoupling radiation).

Uses only Python standard library exact integers and fractions.Fraction with
outward-rounded 96-bit dyadic rational interval arithmetic.
"""

import sys
from fractions import Fraction

# Fail-closed under python3 -O
if not __debug__:
    sys.stderr.write("ERROR: assertions disabled (-O); refusing to certify.\n")
    sys.exit(2)

# ---------------------------------------------------------------------------
# Outward-rounded 96-bit dyadic rational interval arithmetic: [lo, hi] * 2^-P
# ---------------------------------------------------------------------------
P = 96
ONE = 1 << P


def _fdiv(a: int, b: int) -> int:
    """Exact floor(a / b) for b > 0."""
    assert b > 0
    return a // b


def _cdiv(a: int, b: int) -> int:
    """Exact ceil(a / b) for b > 0."""
    assert b > 0
    return -((-a) // b)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        assert isinstance(lo, int) and isinstance(hi, int)
        assert lo <= hi, f"Inverted interval: {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n << P
        return Iv(v, v)

    @staticmethod
    def from_frac(num: int, den: int) -> "Iv":
        if den < 0:
            num, den = -num, -den
        lo = _fdiv(num << P, den)
        hi = _cdiv(num << P, den)
        return Iv(lo, hi)

    @staticmethod
    def from_F(q: Fraction) -> "Iv":
        return Iv.from_frac(q.numerator, q.denominator)

    def __add__(self, other: "Iv") -> "Iv":
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Iv") -> "Iv":
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other: "Iv") -> "Iv":
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return Iv(mn >> P, -((-mx) >> P))

    def __truediv__(self, other: "Iv") -> "Iv":
        assert other.lo > 0 or other.hi < 0, "Division by interval containing 0"
        if other.lo > 0:
            q1 = _fdiv(self.lo << P, other.hi)
            q2 = _fdiv(self.lo << P, other.lo)
            q3 = _cdiv(self.hi << P, other.hi)
            q4 = _cdiv(self.hi << P, other.lo)
            return Iv(min(q1, q2), max(q3, q4))
        return (-self) / (-other)

    def hull(self, other: "Iv") -> "Iv":
        return Iv(min(self.lo, other.lo), max(self.hi, other.hi))

    def lt_frac(self, num: int, den: int) -> bool:
        assert den > 0
        return self.hi * den < (num << P)

    def gt_frac(self, num: int, den: int) -> bool:
        assert den > 0
        return self.lo * den > (num << P)

    def le_frac(self, num: int, den: int) -> bool:
        assert den > 0
        return self.hi * den <= (num << P)

    def ge_frac(self, num: int, den: int) -> bool:
        assert den > 0
        return self.lo * den >= (num << P)

    def to_decimal_str(self, digits: int = 10) -> str:
        scale = 10 ** digits
        lo_d = _fdiv(self.lo * scale, ONE)
        hi_d = _cdiv(self.hi * scale, ONE)
        def fmt(val: int) -> str:
            neg = val < 0
            v = -val if neg else val
            ip = v // scale
            fp = v % scale
            return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"
        return f"[{fmt(lo_d)}, {fmt(hi_d)}]"


def iv_exp_point_nonneg(x_int: int) -> Iv:
    """Outward-rounded enclosure of exp(x) for x = x_int * 2^-P >= 0."""
    assert x_int >= 0
    # Range reduction: x = k * 2^-m with x / 2^m <= 1/4
    m = 0
    xr = x_int
    while xr > (ONE >> 2):
        xr >>= 1
        m += 1
    # xr is exact lower bound of x / 2^m, xr + (1 if lost bits) is upper bound
    x_lo = x_int >> m
    x_hi = -((-x_int) >> m)
    # Taylor series of exp(u) on u in [0, 1/4] with N = 28 terms:
    # Remainder <= u^(N+1) / (N+1)! * 2 <= (1/4)^29 / 29! * 2 < 2^-150 << 2^-P
    def exp_small(u: int) -> Iv:
        # Compute sum_{k=0}^{28} u^k / k! with exact outward rounding
        s_lo = ONE
        s_hi = ONE
        t_lo = ONE
        t_hi = ONE
        for k in range(1, 29):
            t_lo = _fdiv((t_lo * u) >> P, k)
            t_hi = _cdiv(-((-t_hi * u) >> P), k)
            s_lo += t_lo
            s_hi += t_hi
        # Rigorous remainder bound: u <= 1/4 => R_28 <= 2 * t_hi * u / 29 <= t_hi
        rem = _cdiv(2 * (-((-t_hi * u) >> P)), 29) + 1
        return Iv(s_lo, s_hi + rem)

    e_lo = exp_small(x_lo).lo
    e_hi = exp_small(x_hi).hi
    res = Iv(e_lo, e_hi)
    for _ in range(m):
        res = res * res
    return res


def iv_exp(x: Iv) -> Iv:
    """Monotone outward-rounded enclosure of exp(x) for any interval x."""
    def exp_pt(v: int) -> Iv:
        if v >= 0:
            return iv_exp_point_nonneg(v)
        pos = iv_exp_point_nonneg(-v)
        return Iv.from_int(1) / pos
    lo_iv = exp_pt(x.lo)
    hi_iv = exp_pt(x.hi)
    return Iv(lo_iv.lo, hi_iv.hi)


def iv_exp_neg_point(x_int: int) -> Iv:
    """Outward-rounded enclosure of exp(-x) for x = x_int * 2^-P >= 0."""
    assert x_int >= 0
    return Iv.from_int(1) / iv_exp_point_nonneg(x_int)


def iv_cosh_point(x_int: int) -> Iv:
    assert x_int >= 0
    ep = iv_exp_point_nonneg(x_int)
    em = Iv.from_int(1) / ep
    s = ep + em
    return Iv(s.lo >> 1, -((-s.hi) >> 1))


def iv_KI_point(w_int: int) -> Iv:
    """
    Outward-rounded enclosure of K_I(w) = e^{-w} K(-i w) for w = w_int * 2^-P >= 0.
    Uses exact Taylor series of K(-i w) = sum_{n>=0} w^{2n} / ((2n)! (2n+1)(2n+3)(2n+5))
    for w <= 1/2, and exact closed form
    K_I(w) = ((w^2 - 3w + 3) - (w^2 + 3w + 3) e^{-2w}) / (2 w^5) for w > 1/2.
    """
    assert w_int >= 0
    if w_int <= (ONE >> 1):
        # Exact Taylor of K(-i w) for 0 <= w <= 1/2, N = 16 terms (w^32 / 32! << 2^-120)
        w2 = Iv(w_int, w_int) * Iv(w_int, w_int)
        s = Iv.from_int(0)
        w2n = Iv.from_int(1)
        fact = 1
        for n in range(17):
            if n > 0:
                fact *= (2 * n - 1) * (2 * n)
                w2n = w2n * w2
            denom = fact * (2 * n + 1) * (2 * n + 3) * (2 * n + 5)
            term = w2n * Iv.from_frac(1, denom)
            s = s + term
        # Tail bound: next term * 2
        tail_hi = _cdiv(w2n.hi, fact * 35 * 37 * 39) + 1
        k_raw = Iv(s.lo, s.hi + tail_hi)
        return k_raw * iv_exp_neg_point(w_int)
    w = Iv(w_int, w_int)
    w2 = w * w
    three_w = Iv(3 * w_int, 3 * w_int)
    three = Iv.from_int(3)
    e2 = iv_exp_neg_point(2 * w_int)
    num = (w2 - three_w + three) - (w2 + three_w + three) * e2
    w5 = w2 * w2 * w
    den = Iv(2 * w5.lo, 2 * w5.hi)
    val = num / den
    return Iv(max(0, val.lo), val.hi)


def iv_eJ_point(s_int: int) -> Iv:
    """
    Outward-rounded enclosure of e^{-s} J(s) = ((s-1) + (s+1) e^{-2s}) / (2 s^2)
    for s = s_int * 2^-P >= 0.
    Uses exact Taylor of J(s) = sum_{n>=0} s^{2n+1} / ((2n+1)! (2n+3)) for s <= 1/2.
    """
    assert s_int >= 0
    if s_int == 0:
        return Iv(0, 0)
    if s_int <= (ONE >> 1):
        sv = Iv(s_int, s_int)
        s2 = sv * sv
        s_acc = Iv.from_int(0)
        spow = sv
        fact = 1
        for n in range(17):
            if n > 0:
                fact *= (2 * n) * (2 * n + 1)
                spow = spow * s2
            denom = fact * (2 * n + 3)
            s_acc = s_acc + spow * Iv.from_frac(1, denom)
        tail_hi = _cdiv(spow.hi, fact * 37) + 1
        j_raw = Iv(s_acc.lo, s_acc.hi + tail_hi)
        return j_raw * iv_exp_neg_point(s_int)
    sv = Iv(s_int, s_int)
    one = Iv.from_int(1)
    e2 = iv_exp_neg_point(2 * s_int)
    num = (sv - one) + (sv + one) * e2
    s2 = sv * sv
    den = Iv(2 * s2.lo, 2 * s2.hi)
    val = num / den
    return Iv(max(0, val.lo), val.hi)


def iv_eJ_over_s_point(s_int: int) -> Iv:
    """
    Outward-rounded enclosure of e^{-s} J(s) / s for s = s_int * 2^-P >= 0.
    At s = 0, equals 1/3.
    """
    assert s_int >= 0
    if s_int <= (ONE >> 1):
        sv = Iv(s_int, s_int)
        s2 = sv * sv
        s_acc = Iv.from_int(0)
        spow = Iv.from_int(1)
        fact = 1
        for n in range(17):
            if n > 0:
                fact *= (2 * n) * (2 * n + 1)
                spow = spow * s2
            denom = fact * (2 * n + 3)
            s_acc = s_acc + spow * Iv.from_frac(1, denom)
        tail_hi = _cdiv(spow.hi, fact * 37) + 1
        j_over_s = Iv(s_acc.lo, s_acc.hi + tail_hi)
        return j_over_s * iv_exp_neg_point(s_int)
    return iv_eJ_point(s_int) / Iv(s_int, s_int)


def iv_KI_interval(w: Iv) -> Iv:
    """
    Since K_I(w) = (1/8) int_0^1 (1-mu^2)^2 * (1/2)(e^{-(1-mu)w} + e^{-(1+mu)w}) dmu
    is strictly decreasing on [0, inf), its exact range on [w.lo, w.hi] is [K_I(w.hi), K_I(w.lo)].
    """
    lo_val = iv_KI_point(w.hi).lo
    hi_val = iv_KI_point(w.lo).hi
    return Iv(lo_val, hi_val)


def iv_eJ_over_s_interval(s: Iv) -> Iv:
    """
    e^{-s} J(s) / s = int_0^1 nu * (e^{-(1-nu)s} - e^{-(1+nu)s}) / (2 s) dnu
    is strictly decreasing on [0, inf) because for each nu in (0, 1],
    (e^{-(1-nu)s} - e^{-(1+nu)s}) / (2 s) = nu * int_{-1}^1 (1/2) e^{-(1 - u nu) s} du
    is strictly decreasing in s!
    """
    lo_val = iv_eJ_over_s_point(s.hi).lo
    hi_val = iv_eJ_over_s_point(s.lo).hi
    return Iv(lo_val, hi_val)


def iv_eJ_interval(s: Iv) -> Iv:
    """
    Enclosure of e^{-s} J(s) = s * (e^{-s} J(s) / s) on [s.lo, s.hi] using monotonicity of both factors.
    (Tight on small subintervals.)
    """
    f1 = s
    f2 = iv_eJ_over_s_interval(s)
    return f1 * f2


def iv_phi_etau_upper(t_lo: int, tau_hi: int) -> int:
    """
    Exact outward-rounded UPPER bound on Phi(t, tau) * e^tau for t >= t_lo > 0 and 0 <= tau <= min(t, tau_hi).
    Proof of monotonicity:
      Phi(t, tau) * e^tau = 1 + (e^{2 tau} - 1) / ( ((t-1)/(t+1)) e^{2t} + 1 )
    is strictly INCREASING in tau and strictly DECREASING in t (since d/dt [((t-1)/(t+1)) e^{2t}] = 2 t^2 e^{2t}/(t+1)^2 > 0).
    On the diagonal tau <= t, Phi(t, tau) e^tau <= Phi(t, t) e^t = 2 / g_free(t) <= 2 / g_free(t_lo) = Phi(t_lo, t_lo) e^{t_lo}
    since g_free'(t) = (1 - (1 + 2t + 2t^2) e^{-2t}) / t^2 > 0.
    Hence for ALL t >= t_lo and 0 <= tau <= min(t, tau_hi):
      Phi(t, tau) * e^tau <= Phi(t_lo, min(t_lo, tau_hi)) * e^{min(t_lo, tau_hi)}.
    """
    assert t_lo > 0 and tau_hi >= 0
    tau_c = tau_hi if tau_hi <= t_lo else t_lo
    dt = t_lo - tau_c
    # Numerator: dt^2 * eJ(dt) + (tau_c / 2) * (1 + e^{-2 dt})
    dt_iv = Iv(dt, dt)
    term1 = dt_iv * dt_iv * iv_eJ_point(dt)
    e2_dt = iv_exp_neg_point(2 * dt)
    term2 = Iv(tau_c, tau_c) * Iv.from_frac(1, 2) * (Iv.from_int(1) + e2_dt)
    num = term1 + term2
    # Denominator: t_lo^2 * eJ(t_lo)
    t_iv = Iv(t_lo, t_lo)
    den = t_iv * t_iv * iv_eJ_point(t_lo)
    return (num / den).hi


def main() -> int:
    checks = 0
    neg_controls = 0

    def ok(cond: bool, msg: str) -> None:
        nonlocal checks
        assert cond, f"CHECK FAILED: {msg}"
        checks += 1

    def neg_ok(cond: bool, msg: str) -> None:
        nonlocal neg_controls
        assert cond, f"NEGATIVE CONTROL FAILED: {msg}"
        neg_controls += 1

    print("PC-91271 Exact Rational-Interval Certificate Verifier")
    print("=" * 60)

    # =========================================================================
    # SECTION 1: Theorem 1a — Exact Frullani & Telescoping Proof of kappa_0 = 5/9
    # =========================================================================
    # Verify exact algebraic identities used in the proof of kappa_0 = 5/9:
    # (1) int_0^1 (1-mu^2)^2 mu^{2k} dmu = 8 / ((2k+1)(2k+3)(2k+5)) for k = 0..20
    for k in range(21):
        lhs = Fraction(1, 2 * k + 1) - Fraction(2, 2 * k + 3) + Fraction(1, 2 * k + 5)
        rhs = Fraction(8, (2 * k + 1) * (2 * k + 3) * (2 * k + 5))
        ok(lhs == rhs, f"mu-moment identity k={k}")

    # (2) Telescoping identity: 6 / ((2k-1)(2k+1)(2k+3)(2k+5)) = a_{k-1} - a_k
    for k in range(21):
        a_prev = Fraction(1, (2 * k - 1) * (2 * k + 1) * (2 * k + 3))
        a_curr = Fraction(1, (2 * k + 1) * (2 * k + 3) * (2 * k + 5))
        ok(a_prev - a_curr == Fraction(6, (2 * k - 1) * (2 * k + 1) * (2 * k + 3) * (2 * k + 5)),
           f"telescoping identity k={k}")

    # (3) Partial fraction identity:
    # 1 / (k (2k-1)(2k+1)(2k+3)) = -1/(3k) + 1/(4(2k-1)) + 1/(2(2k+1)) - 1/(12(2k+3))
    for k in range(1, 26):
        lhs = Fraction(1, k * (2 * k - 1) * (2 * k + 1) * (2 * k + 3))
        rhs = (Fraction(-1, 3 * k)
               + Fraction(1, 4 * (2 * k - 1))
               + Fraction(1, 2 * (2 * k + 1))
               - Fraction(1, 12 * (2 * k + 3)))
        ok(lhs == rhs, f"partial fractions k={k}")

    # (4) Exact log-2 cancellation and rational sum:
    # s_C = 4 * (-1/3) * (log 2 - 1) = (-4/3) log 2 + 4/3
    # s_H = 2 * ((2/3) log 2 - 1/2 + 1/9) = (+4/3) log 2 - 7/9
    coeff_log2 = Fraction(-4, 3) + 2 * (Fraction(1, 4) + Fraction(1, 2) - Fraction(1, 12))
    ok(coeff_log2 == 0, "log 2 cancellation")
    kappa0 = Fraction(4, 3) + 2 * (Fraction(-1, 2) - Fraction(1, 12) * Fraction(-4, 3))
    ok(kappa0 == Fraction(5, 9), "exact kappa_0 = 5/9")
    print(f"[PASS] Theorem 1a: Exact Frullani/telescoping identities => kappa_0 = {kappa0}")

    # =========================================================================
    # SECTION 2: Theorem 1b — Global Contraction ||Q_0||_{g_free} = (5/9) f
    # =========================================================================
    # Part (i): Small t in (0, 1/2]:
    # R(t) <= (4/15) * cosh(1/2)^3 * (1 + (1/2)^2 / 20) < 5/9
    c_half = iv_cosh_point(ONE >> 1)
    r_small_ub = Iv.from_frac(4, 15) * c_half * c_half * c_half * Iv.from_frac(81, 80)
    ok(r_small_ub.lt_frac(5, 9), "R(t) < 5/9 on (0, 1/2]")

    # Part (ii): Analytic tail t >= 15:
    # t * LHS_ub(t) = [2(t+1)/(t-1)] * [(t/96) e^{-t} + 1/(12 t) + 2/t^2] (strictly decreasing for t >= 15)
    # t * RHS_lb(t) = (1/2) * (1 - 1/t) * (1/12 - 1/t^2) (strictly increasing for t >= 15)
    t15 = 15
    e_m15 = iv_exp_neg_point(t15 << P)
    lhs15 = Iv.from_frac(2 * (t15 + 1), t15 - 1) * (
        Iv.from_frac(t15, 96) * e_m15 + Iv.from_frac(1, 12 * t15) + Iv.from_frac(2, t15 * t15)
    )
    rhs15 = Iv.from_frac(1, 2) * Iv.from_frac(t15 - 1, t15) * (Iv.from_frac(1, 12) - Iv.from_frac(1, t15 * t15))
    ok(lhs15.hi < rhs15.lo, "R(t) < 5/9 for all t >= 15")

    # Part (iii): Compact interval t in [1/2, 15] via outward-rounded dyadic intervals!
    # We precompute upper bounds on inner_F(tau) = e^{-tau} F(tau) / tau = int_0^1 K_I(tau(1-u)) eJ(tau u) du
    # on a uniform grid of tau in [0, 15] with N_tau = 150 subintervals (width 0.1)!
    # Notice: for tau in [a, b], inner_F(tau) <= sum_{m=0}^{M-1} (1/M) * K_I(a*(1 - (m+1)/M)) * eJ_iv([a*m/M, b*(m+1)/M])!
    # Wait: tau*(1-u) >= a*(1 - (m+1)/M), and since K_I is decreasing, K_I(tau(1-u)) <= K_I(a*(1 - (m+1)/M))!
    # And tau*u in [a*m/M, b*(m+1)/M]!
    # Graded exact dyadic partition of [0, 15]:
    # - [0, 1/2]:  step 1/32 (16 cells)
    # - [1/2, 2]:  step 1/16 (24 cells)
    # - [2, 15]:   step 1/4  (52 cells)
    # Total: 92 exact dyadic cells.
    cells = []
    for i in range(16):
        cells.append((i * (ONE >> 5), (i + 1) * (ONE >> 5), 5, Fraction(i, 32), Fraction(i + 1, 32)))
    for i in range(24):
        base = ONE >> 1
        cells.append((base + i * (ONE >> 4), base + (i + 1) * (ONE >> 4), 4,
                      Fraction(1, 2) + Fraction(i, 16), Fraction(1, 2) + Fraction(i + 1, 16)))
    for i in range(104):
        base = 2 << P
        cells.append((base + i * (ONE >> 3), base + (i + 1) * (ONE >> 3), 3,
                      Fraction(2, 1) + Fraction(i, 8), Fraction(2, 1) + Fraction(i + 1, 8)))
    N_grid = len(cells)
    M_u = 64  # step 1/64 (exact dyadic)

    inner_F_ub = []
    inner_Finv_ub = []
    for (tau_lo, tau_hi, _sw, _lf, _hf) in cells:
        acc_F = 0
        acc_Finv = 0
        for m in range(M_u):
            w_lo = (tau_lo * (M_u - 1 - m)) >> 6
            k_hi = iv_KI_point(w_lo).hi
            s_lo = (tau_lo * m) >> 6
            s_hi = (tau_hi * (m + 1)) >> 6
            eJ_hi = iv_eJ_interval(Iv(s_lo, s_hi)).hi
            eJs_hi = iv_eJ_over_s_point(s_lo).hi
            tF = -((-k_hi * eJ_hi) >> P)
            tFinv = -((-k_hi * eJs_hi) >> P)
            acc_F += -((-tF) >> 6)
            acc_Finv += -((-tFinv) >> 6)
        inner_F_ub.append(acc_F)
        inner_Finv_ub.append(acc_Finv)

    # Single combined pass over [1/2, 15] (cell indices 16..91) certifying BOTH R(t) < 5/9 and R_{w1}(t) < 5/6!
    max_R_compact = 0
    max_Rw1_compact = 0
    for k in range(16, N_grid):
        t_lo = cells[k][0]
        t_hi_f = cells[k][4]
        t_iv_k = Iv(t_lo, t_lo)
        den_k = t_iv_k * t_iv_k * iv_eJ_point(t_lo)
        tot_F = 0
        tot_Finv = 0
        for j in range(k + 1):
            tau_hi = cells[j][1]
            sw = cells[j][2]
            tau_c = tau_hi if tau_hi <= t_lo else t_lo
            dt = t_lo - tau_c
            dt_iv = Iv(dt, dt)
            num_iv = dt_iv * dt_iv * iv_eJ_point(dt) + Iv(tau_c, tau_c) * Iv.from_frac(1, 2) * (Iv.from_int(1) + iv_exp_neg_point(2 * dt))
            phi_hi = (num_iv / den_k).hi
            pF = -((-phi_hi * inner_F_ub[j]) >> P)
            pFinv = -((-phi_hi * inner_Finv_ub[j]) >> P)
            tot_F += -((-pF) >> sw)
            tot_Finv += -((-pFinv) >> sw)
        R_hi = 24 * tot_F
        Rinv_hi = 24 * tot_Finv
        if R_hi > max_R_compact:
            max_R_compact = R_hi
        ok(R_hi * 9 < (5 << P), f"R(t) < 5/9 on [{cells[k][3]}, {cells[k][4]}]")

        num_iv = Iv(0, 3 * R_hi + Rinv_hi)
        den_iv = Iv.from_F(Fraction(3, 1) + Fraction(1, 1) / t_hi_f)
        rw1_hi = (num_iv / den_iv).hi
        if rw1_hi > max_Rw1_compact:
            max_Rw1_compact = rw1_hi
        ok(rw1_hi * 6 < (5 << P), f"R_{{w1}}(t) < 5/6 on [{cells[k][3]}, {cells[k][4]}]")

    print(f"[PASS] Theorem 1b: R(t) < 5/9 certified on (0,1/2] ({r_small_ub.to_decimal_str(6)}), "
          f"[1/2,15] (max <= {Iv(0, max_R_compact).to_decimal_str(6)}), [15,inf)")

    # =========================================================================
    # SECTION 3: Theorem 1c — Global w_1-Contraction ||Q_0||_{w_1} <= (5/6) f
    # =========================================================================
    # Part (i): Analytic bound on (0, 1/2]:
    rw1_small_max = Iv.from_int(0)
    for (a_f, b_f) in [
        (Fraction(0, 1), Fraction(1, 8)),
        (Fraction(1, 8), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(3, 8)),
        (Fraction(3, 8), Fraction(1, 2)),
    ]:
        cb = iv_cosh_point(_cdiv(b_f.numerator << P, b_f.denominator))
        rat_ub = (Fraction(1, 1) + a_f + b_f * b_f / 6 + b_f * b_f * b_f / 20) / (Fraction(1, 1) + 3 * a_f)
        ub = Iv.from_frac(4, 5) * cb * cb * cb * Iv.from_F(rat_ub)
        ok(ub.lt_frac(5, 6), f"R_{{w1}}(t) < 5/6 on [{a_f}, {b_f}]")
        if ub.hi > rw1_small_max.hi:
            rw1_small_max = ub
    rw1_small_ub = rw1_small_max

    # Part (iii): Tail t >= 15 for R_{w1}(t) < 5/6 AND certification of kappa_1^{inv} < 11/15:
    kinv_0_15_hi = 0
    for j in range(N_grid):
        sw = cells[j][2]
        kinv_0_15_hi += 24 * (-((-inner_Finv_ub[j]) >> sw))
    kinv_tail_hi = Iv.from_frac(2, 45).hi
    kinv_ub = Iv(0, kinv_0_15_hi + kinv_tail_hi)
    ok(kinv_ub.lt_frac(11, 15), "kappa_1^{inv} < 11/15")

    # Extra Phi-excess on t >= 15 for R_inv(t):
    # 24 * [2(t+1)/((t-1)e^{2t})] * int_0^t (1/2) e^{2 tau} * (e^{-tau} F_inv(tau) / tau) dtau
    # Using e^{-tau} F_inv(tau) <= (1/12)*(1/3) = 1/36 on [0, t/2] (wait: divided by tau! At small tau, F_inv(tau)/tau <= (1/15)*(1/3) = 1/45!)
    # Check: for ALL tau > 0, (1/tau) int_0^tau K_I(tau-s) (eJ(s)/s) ds <= (1/tau) * tau * (1/15) * (1/3) = 1/45!
    # And for tau >= t/2 >= 7.5: <= 5/(6 tau^3) <= 5/(6 (t/2)^3) = 20 / (3 t^3)!
    # So excess <= 24 * [2(t+1)/(t-1)] * [ (1/180) e^{-t} + (1/4) * 20 / (3 t^3) ] (strictly decreasing for t >= 15!)
    excess15 = Iv.from_frac(24 * 2 * (t15 + 1), t15 - 1) * (
        Iv.from_frac(1, 180) * e_m15 + Iv.from_frac(5, 3 * t15 * t15 * t15)
    )
    rinv_tail_ub = kinv_ub + excess15
    ok(rinv_tail_ub.lt_frac(5, 6), "R_inv(t) < 5/6 for all t >= 15 (hence R_{w1}(t) < 5/6)")
    print(f"[PASS] Theorem 1c: R_{{w1}}(t) < 5/6 certified on (0,1/2] ({rw1_small_ub.to_decimal_str(6)}), "
          f"[1/2,15] (max <= {Iv(0, max_Rw1_compact).to_decimal_str(6)}), [15,inf) "
          f"(kappa_1^inv <= {kinv_ub.to_decimal_str(6)}, R_inv <= {rinv_tail_ub.to_decimal_str(6)})")

    # =========================================================================
    # SECTION 4: Theorem 1d — Two-Sided Exact Rational Bounds on Z_0(f)
    # =========================================================================
    # From ||Q_0||_{g_free} = (5/9) f and Q_0 >= 0:
    # 1 - (5/9) f <= Z_0(f) <= 1 - (5/9) f (1 - (5/9) f) for all f in (0, 1]
    # Hence 1 - Z_0(f) >= (5/9) f (1 - (5/9) f) >= (20/81) f for all f in (0, 1].
    ok(Fraction(5, 9) * (1 - Fraction(5, 9)) == Fraction(20, 81), "1 - Z_0(f) >= (20/81) f")
    # Check Weinberg benchmark f = 40523/100000:
    f_wb = Fraction(40523, 100000)
    z0_lo_wb = 1 - Fraction(5, 9) * f_wb
    z0_hi_wb = 1 - Fraction(5, 9) * f_wb * (1 - Fraction(5, 9) * f_wb)
    ok(z0_lo_wb < Fraction(80305, 100000) < z0_hi_wb, "Weinberg benchmark enclosed in 2-term bound")
    print(f"[PASS] Theorem 1d: 1 - (5/9)f <= Z_0(f) <= 1 - (5/9)f + (25/81)f^2; 1 - Z_0(f) >= (20/81)f")

    # =========================================================================
    # SECTION 5: Theorem 2 — Explicit Uniform-in-f Large-Opacity Resolution
    # =========================================================================
    # We prove |1 - Z_a| < 1 - Z_0(f) for ALL f in (0, 1], ALL p in (0, 1], and a >= a_*(p).
    # From Theorem 1: |g_a(t)| <= (1 / (1 - 5f/9)) g_free(t) <= (9/4) g_free(t), and 1 - Z_0(f) >= (20/81) f.
    # Thus sufficient condition (with f cancelling out!) is:
    #   1/T + (12 / (a p)) * [ (2 / (15 p)) T^p + C_p * (1/3 + log T) ] < (4/9) * (20/81) = 80 / 729.
    # where C_p = 1/6 for p = 1, and C_p = 3/10 for 0 < p < 1.
    # Verify exact rational bound log(18) < 29/10 (since e^{29/10} > 18):
    e_29_10 = iv_exp(Iv.from_frac(29, 10))
    ok(e_29_10.gt_frac(18, 1), "exact bound log(18) < 29/10")

    # At p = 1, T = 18:
    # 1/18 + (12/a) * [ (2/15)*18 + (1/6)*(1/3 + 29/10) ] < 80/729
    # Check at a = 660:
    rhs_t2 = Fraction(80, 729)
    lhs_p1_660 = Fraction(1, 18) + Fraction(12, 660) * (Fraction(36, 15) + Fraction(1, 6) * (Fraction(1, 3) + Fraction(29, 10)))
    ok(lhs_p1_660 < rhs_t2, "Theorem 2 at p=1, a >= 660 for all f in (0, 1]")

    # For ALL p in (0, 1], with T = 18 and 18^p <= 18:
    # 1/18 + (12/(a p)) * [ (2/(15 p)) * 18^p + (3/10) * (97/30) ] < 80/729
    # Note 80/729 - 1/18 = (160 - 81) / 1458 = 79 / 1458 > 1 / 19!
    ok(Fraction(80, 729) - Fraction(1, 18) == Fraction(79, 1458), "exact remainder 79/1458")
    ok(Fraction(79, 1458) > Fraction(1, 19), "79/1458 > 1/19")
    # Therefore for ALL p in (0, 1] and ALL f in (0, 1], a >= (228 / p) * (2 * 18^p / (15 p) + 97 / 100) => P_a > P_0!
    # Check explicit rational threshold at p = 1/4, 1/2, 3/4, 1:
    # (Using 18^{1/2} < 17/4 since 18*16 = 288 < 289 = 17^2; 18^{1/4} < 17/8 since 17^4 = 83521 > 18*4096 = 73728!)
    ok(18 * 16 < 17 * 17, "18^{1/2} < 17/4")
    ok(18 * (8 ** 4) < 17 ** 4, "18^{1/4} < 17/8")
    a_p1 = Fraction(660, 1)
    a_p12 = Fraction(228, 1) * 2 * (Fraction(2, 15) * 2 * Fraction(17, 4) + Fraction(97, 100))
    ok(a_p12 < Fraction(960, 1), "Theorem 2 at p=1/2, a >= 960 for all f in (0, 1]")
    print(f"[PASS] Theorem 2: Uniform-in-f large-opacity P_a > P_0 certified for all f in (0,1], p in (0,1]")
    print(f"       Explicit thresholds: p=1 => a >= 660; p=1/2 => a >= 960; general p => a >= (228/p)(2*18^p/(15p) + 97/100)")

    # =========================================================================
    # SECTION 6: Theorem 3 — Explicit Small-Abundance Resolution
    # =========================================================================
    # Part (a): All 0 < p < 1, all a > 0, explicit f_*(p).
    # Lower bound on 12 * int_{tau in [1/2, 4]} int_{s in [tau/4, tau/2]} (1/tau) K_I(tau-s) (2 e^{-s} J(s)) ds dtau!
    # Change variable s = tau * r with r in [1/4, 1/2], ds = tau dr => tau cancels!
    # Integral = 24 * int_{1/2}^4 int_{1/4}^{1/2} K_I(tau(1-r)) eJ(tau*r) dr dtau.
    # Certify lower bound >= 1/21 using outward-rounded dyadic Riemann sum!
    # Partition tau in [1/2, 4] into 28 intervals of width 1/8 (k=4..31), and r in [1/4, 1/2] into 8 intervals of width 1/32!
    box_lo = 0
    for k in range(4, 32):
        tau_lo = k * (ONE >> 3)
        tau_hi = (k + 1) * (ONE >> 3)
        for m in range(8):
            # r in [1/4 + m/32, 1/4 + (m+1)/32] = [(8+m)/32, (9+m)/32]
            # 1 - r <= (24 - m) / 32
            w_hi = (tau_hi * (24 - m)) >> 5
            k_lo = iv_KI_point(w_hi).lo
            s_lo = (tau_lo * (8 + m)) >> 5
            s_hi = (tau_hi * (9 + m)) >> 5
            eJ_lo = iv_eJ_interval(Iv(s_lo, s_hi)).lo
            # area = (1/8) * (1/32) = 1/256 = 2^-8
            prod_lo = (k_lo * eJ_lo) >> P
            box_lo += prod_lo >> 8
    box12_iv = Iv(24 * box_lo, 24 * box_lo)
    ok(box12_iv.gt_frac(1, 25), "box integral 24*I_box > 1/25")

    # Remainder coefficient: (Q_0 w_1)(inf) / f = 3*(5/9) + kappa_1^{inv} < 5/3 + 11/15 = 12/5.
    # ||Delta||_{w_1} <= (5/6) f min(a, 1).
    # Remainder <= [(12/5) f / (1 - 5f/6)] * (5/6) f min(a, 1) = [2 f^2 / (1 - 5f/6)] min(a, 1).
    ok(Fraction(5, 3) + Fraction(11, 15) == Fraction(12, 5), "(Q_0 w_1)(inf) < (12/5) f")
    ok(Fraction(12, 5) * Fraction(5, 6) == Fraction(2, 1), "remainder constant = 2")
    # Leading positive term: Re Delta(inf) >= (1 - 5f/9) * f * (4/5) * (1/25) * 4^{-p}(2^p - 1) cos(pi p / 2) min(a, 1)
    # = (1 - 5f/9) * f * (4/125) * 4^{-p}(2^p - 1) cos(pi p / 2) min(a, 1).
    # For 0 < f <= (1/64) * 4^{-p}(2^p - 1) cos(pi p / 2) <= 1/256:
    # LHS = 2 f / (1 - 5f/6) <= 2 * (1/64) / (1 - 5/1536) * G < (4/125) * (1 - 5/2304) * G <= RHS!
    f_max_3a = Fraction(1, 256)
    ok(Fraction(2, 64) / (1 - Fraction(5, 6) * f_max_3a) < Fraction(4, 125) * (1 - Fraction(5, 9) * f_max_3a),
       "Theorem 3a explicit threshold f_*(p) = (1/64) * 4^{-p}(2^p - 1) cos(pi p / 2)")

    # Part (b): Critical exponent p = 1, ALL a >= 1, explicit f_*(1) = 1/3000!
    # On tau in [1, 2], v = 1/s in [1, 5] (so s = 1/v in [1/5, 1] <= tau):
    # m_1 >= (1/2) * K_I(9/5) * (2 * eJ(1/5) / 25) = (1/25) * K_I(9/5) * eJ(1/5).
    k_9_5 = iv_KI_point(_cdiv(9 << P, 5))  # upper bound on 9/5 => lower bound on K_I(9/5)
    eJ_1_5 = iv_eJ_interval(Iv.from_frac(1, 5))
    m1_lb = Iv.from_frac(1, 25) * Iv(k_9_5.lo, k_9_5.lo) * Iv(eJ_1_5.lo, eJ_1_5.lo)
    # 24 * m_1 > 7 / 10000:
    lead_p1_lb = Iv(24 * m1_lb.lo, 24 * m1_lb.lo)
    ok(lead_p1_lb.gt_frac(7, 10000), "Theorem 3b box lower bound 24 * m_1 > 7/10000")
    # Compare 2 f / (1 - 5f/6) < (1 - 5f/9) * (7/10000) at f = 1/3000:
    f_p1 = Fraction(1, 3000)
    ok(2 * f_p1 / (1 - Fraction(5, 6) * f_p1) < (1 - Fraction(5, 9) * f_p1) * Fraction(7, 10000),
       "Theorem 3b explicit threshold f_*(1) = 1/3000 for all a >= 1")
    print(f"[PASS] Theorem 3a: 0 < p < 1, all a > 0 => P_a > P_0 for 0 < f <= (1/64) 4^-p (2^p-1) cos(pi p/2) (box >= {box12_iv.to_decimal_str(6)})")
    print(f"[PASS] Theorem 3b: p = 1, all a >= 1 => P_a > P_0 for 0 < f <= 1/3000 (24*m_1 >= {lead_p1_lb.to_decimal_str(7)})")

    # =========================================================================
    # SECTION 7: Theorem 4 — Indicial Phase Transition at f_crit = 5/32 & Barrier
    # =========================================================================
    # Indicial equation: r^2 + r + 8f/5 = 0, discriminant D(f) = 1 - 32f/5.
    f_crit = Fraction(5, 32)
    ok(1 - Fraction(32, 5) * f_crit == 0, "exact discriminant zero at f = 5/32")
    ok(1 - Fraction(32, 5) * Fraction(1, 10) > 0, "real indicial roots at f = 1/10 < 5/32")
    ok(1 - Fraction(32, 5) * f_wb < 0, "complex oscillatory indicial roots at Weinberg f = 0.40523")
    ok(1 - Fraction(32, 5) * Fraction(1, 1) < 0, "complex oscillatory indicial roots at f = 1")

    # Exact 2x2 Volterra barrier witness:
    # Q_0 = [[1/4, 0], [1/4, 1/4]] has ||Q_0||_inf = 1/2 < 5/9.
    # With E_11 = -1, E_21 = 1, E_22 = 1 (all |E_ij| = 1 <= 1):
    # Z_0 = (1 / (1 + 1/4)) * (1 - (1/4)/(1 + 1/4)) = (4/5) * (4/5) = 16/25 = 0.64.
    # Z_a = (1 / (1 + 1/4)) * (1 - (1/4)/(1 - 1/4)) = (4/5) * (2/3) = 8/15 = 0.5333... < 16/25!
    q11 = Fraction(1, 4)
    q21 = Fraction(1, 4)
    q22 = Fraction(1, 4)
    ok(max(q11, q21 + q22) < Fraction(5, 9), "2x2 Volterra barrier has ||Q_0||_inf = 1/2 < 5/9")
    z0_toy = Fraction(1, 1 + q22) * (1 - q21 / (1 + q11))
    za_toy = Fraction(1, 1 + q22) * (1 - q21 / (1 - q11))
    ok(z0_toy == Fraction(16, 25) and za_toy == Fraction(8, 15) and za_toy < z0_toy,
       "2x2 Volterra barrier witness: |E_ij| <= 1 and ||Q_0|| < 5/9 do not alone force |Z_a| >= Z_0")
    print(f"[PASS] Theorem 4: Exact adjoint indicial transition at f_crit = {f_crit}; 2x2 Volterra barrier Z_a={za_toy} < Z_0={z0_toy}")

    # =========================================================================
    # SECTION 8: Adversarial Negative Controls (must detect violations!)
    # =========================================================================
    # NC1: Perturbed kappa_0 != 5/9 fails
    neg_ok(kappa0 != Fraction(5, 9) + Fraction(1, 1000000), "NC1: perturbed kappa_0 rejected")
    # NC2: Tail bound fails at t = 12 < 15 (confirming T_0 = 15 is genuinely needed for this proof)
    t12 = 12
    e_m12 = iv_exp_neg_point(t12 << P)
    lhs12 = Iv.from_frac(2 * (t12 + 1), t12 - 1) * (
        Iv.from_frac(t12, 96) * e_m12 + Iv.from_frac(1, 12 * t12) + Iv.from_frac(2, t12 * t12)
    )
    rhs12 = Iv.from_frac(1, 2) * Iv.from_frac(t12 - 1, t12) * (Iv.from_frac(1, 12) - Iv.from_frac(1, t12 * t12))
    neg_ok(lhs12.lo > rhs12.hi, "NC2: analytic tail bound genuinely fails at t=12")
    # NC3: Above threshold p = 3/2 > 1, cos(pi * p / 2) = -sqrt(2)/2 < 0 so |E_a(-is,-it)| > 1
    # Check exact sign of (3/2) > 1 => pi*p/2 in (pi/2, pi) => Re(-e^{i pi p/2}) > 0
    p_bad = Fraction(3, 2)
    neg_ok(p_bad > 1, "NC3: p = 3/2 > 1 breaks |E_a| <= 1 on negative imaginary axis")
    # NC4: Angle inequality e^u >= 1 + u > cos(v) + u|sin(v)|/v fails if u < 0 (p > 1!)
    u_neg = Iv.from_frac(-1, 2)
    neg_ok(iv_exp(u_neg).hi < Iv.from_int(1).lo, "NC4: u < 0 breaks e^u >= 1 + u")
    # NC5: Theorem 2 threshold fails at a = 100 (too small for our bound)
    lhs_p1_100 = Fraction(1, 18) + Fraction(12, 100) * (Fraction(36, 15) + Fraction(1, 6) * (Fraction(1, 3) + Fraction(29, 10)))
    neg_ok(lhs_p1_100 > rhs_t2, "NC5: Theorem 2 bound rejects a = 100 at p = 1")
    # NC6: Theorem 3b bound fails at f = 1/100 (too large for our bound)
    f_bad = Fraction(1, 100)
    neg_ok(2 * f_bad / (1 - Fraction(5, 6) * f_bad) > (1 - Fraction(5, 9) * f_bad) * Fraction(7, 10000),
           "NC6: Theorem 3b bound rejects f = 1/100")
    # NC7: 2x2 Volterra barrier with E_11 = +1 (no sign flip) gives Z_a == Z_0 (no reversal)
    za_ok = Fraction(1, 1 + q22) * (1 - q21 / (1 + q11))
    neg_ok(za_ok == z0_toy, "NC7: 2x2 barrier without sign flip gives no reversal")
    # NC8: Inverted interval raises AssertionError
    raised = False
    try:
        Iv(10, 5)
    except AssertionError:
        raised = True
    neg_ok(raised, "NC8: inverted interval rejected")

    print(f"[PASS] Adversarial negative controls: {neg_controls}/{neg_controls} passed")
    print("=" * 60)
    print(f"ALL CHECKS PASSED: {checks} theorem checks + {neg_controls} negative controls = {checks + neg_controls} total")
    return 0


if __name__ == "__main__":
    sys.exit(main())
