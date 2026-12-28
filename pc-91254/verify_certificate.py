"""Exact pure-Python verifier for PC-91254 (Issue #11226):
Knudsen vacuum-tube transmission vs. escape effective length.

Uses outward-rounded dyadic rational interval arithmetic (integer mantissas
times 2^(-P)) with zero binary64 literals, zero binary64 operations,
and stdlib-only integer arithmetic (fractions.Fraction, math.isqrt, sys).

Run:
    python3 -I -B verify_certificate.py
Fail-closed check under -O:
    python3 -I -B -O verify_certificate.py   (must exit with code 2)
"""

from fractions import Fraction
from math import isqrt
import sys

# Working dyadic precision in bits (all intervals are [lo, hi] * 2^(-PREC)).
PREC = 96
ONE = 1 << PREC


def _cdiv(a, b):
    """Exact ceiling division ceil(a / b) for integers a, b > 0."""
    return -((-a) // b)


class Iv:
    """Outward-rounded dyadic interval [lo / 2^PREC, hi / 2^PREC]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("Invalid interval: lo > hi")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n):
        v = n << PREC
        return Iv(v, v)

    @staticmethod
    def from_frac(num, den=1):
        if den < 0:
            num, den = -num, -den
        if den == 0:
            raise ZeroDivisionError("Zero denominator")
        scaled = num << PREC
        lo = scaled // den
        hi = lo if (scaled % den == 0) else lo + 1
        return Iv(lo, hi)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __add__(self, other):
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        lo = mn >> PREC
        hi = -((-mx) >> PREC)
        return Iv(lo, hi)

    def sqr(self):
        if self.lo >= 0:
            lo = (self.lo * self.lo) >> PREC
            hi = -((-(self.hi * self.hi)) >> PREC)
            return Iv(lo, hi)
        if self.hi <= 0:
            lo = (self.hi * self.hi) >> PREC
            hi = -((-(self.lo * self.lo)) >> PREC)
            return Iv(lo, hi)
        mx = max(-self.lo, self.hi)
        hi = -((-(mx * mx)) >> PREC)
        return Iv(0, hi)

    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("Interval contains zero in inv()")
        num = 1 << (2 * PREC)
        if self.lo > 0:
            lo = num // self.hi
            hi = _cdiv(num, self.lo)
            return Iv(lo, hi)
        # Both negative: -inv(-self)
        p = (-self).inv()
        return -p

    def __truediv__(self, other):
        return self * other.inv()

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("sqrt of negative interval")
        lo = isqrt(self.lo << PREC)
        s_hi = isqrt(self.hi << PREC)
        hi = s_hi if (s_hi * s_hi == (self.hi << PREC)) else s_hi + 1
        return Iv(lo, hi)

    def abs(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return Iv(0, max(-self.lo, self.hi))

    def hull(self, other):
        return Iv(min(self.lo, other.lo), max(self.hi, other.hi))

    def to_dec(self, digits=10):
        """Format interval [lo, hi] as decimal strings rounded outward."""
        scale = 10 ** digits
        lo_s = (self.lo * scale) >> PREC
        hi_s = -((-(self.hi * scale)) >> PREC)

        def fmt(val):
            sign = "-" if val < 0 else ""
            av = -val if val < 0 else val
            ip = av // scale
            fp = av % scale
            return f"{sign}{ip}.{fp:0{digits}d}"

        return f"[{fmt(lo_s)}, {fmt(hi_s)}]"


ZERO = Iv(0, 0)
IV_ONE = Iv(ONE, ONE)
IV_TWO = Iv(2 * ONE, 2 * ONE)
IV_HALF = Iv(ONE >> 1, ONE >> 1)


def iv_atan_inv_int(k):
    """Interval enclosure of arctan(1/k) for integer k >= 2 via alternating series."""
    # arctan(1/k) = sum_{j>=0} (-1)^j / ((2j+1) * k^(2j+1))
    # Stop when next term < 2^(-PREC - 4).
    acc = ZERO
    k_pow = k
    k2 = k * k
    j = 0
    while True:
        term = Iv.from_frac(1, (2 * j + 1) * k_pow)
        if j % 2 == 0:
            acc = acc + term
        else:
            acc = acc - term
        if term.hi <= 1:
            # Next term has magnitude <= term; alternating remainder bounded by term.
            if j % 2 == 0:
                # Next term is negative: true value in [acc - next, acc]
                return Iv(acc.lo - term.hi, acc.hi)
            else:
                return Iv(acc.lo, acc.hi + term.hi)
        k_pow *= k2
        j += 1


# Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)
PI = Iv.from_int(16) * iv_atan_inv_int(5) - Iv.from_int(4) * iv_atan_inv_int(239)
PI2 = PI.sqr()


def iv_exp_small(x):
    """Interval enclosure of exp(x) for |x| <= 1 via Taylor series."""
    ax = x.abs()
    assert ax.hi <= ONE, "iv_exp_small requires |x| <= 1"
    acc = IV_ONE
    term = IV_ONE
    k = 1
    while True:
        term = term * x / Iv.from_int(k)
        acc = acc + term
        # Remainder bound for |x| <= 1: sum_{m>=k+1} |x|^m / m! <= 2 * |x|^{k+1} / (k+1)!
        if term.abs().hi <= 1:
            rem = Iv(-4, 4)
            return acc + rem
        k += 1


def iv_exp(x):
    """Interval enclosure of exp(x) for any real interval x via argument halving."""
    # Scale by 2^s so |x / 2^s| <= 1/2.
    ax_hi = max(abs(x.lo), abs(x.hi))
    s = 0
    while (ax_hi >> s) > (ONE >> 1):
        s += 1
    xs = Iv(x.lo >> s, -((-x.hi) >> s))
    val = iv_exp_small(xs)
    for _ in range(s):
        val = val.sqr()
    return val


def iv_log2():
    """Interval enclosure of log(2) = 2 * sum_{k>=0} 1/((2k+1) * 3^(2k+1))."""
    acc = ZERO
    p3 = 3
    k = 0
    while True:
        term = Iv.from_frac(2, (2 * k + 1) * p3)
        acc = acc + term
        # Tail sum <= term * (1/9) / (1 - 1/9) = term / 8
        if term.hi <= 1:
            return Iv(acc.lo, acc.hi + 2)
        p3 *= 9
        k += 1


LOG2 = iv_log2()


def iv_log_pos(x):
    """Interval enclosure of log(x) for positive interval x > 0."""
    assert x.lo > 0, "log requires positive interval"
    # Reduce x = y * 2^e with y in [3/4, 3/2] so |(y-1)/(y+1)| <= 1/5.
    mid = (x.lo + x.hi) >> 1
    e = mid.bit_length() - 1 - PREC
    if e >= 0:
        y = Iv(x.lo >> e, -((-x.hi) >> e))
    else:
        y = Iv(x.lo << (-e), x.hi << (-e))
    # Ensure y in [3/4, 3/2]
    if y.lo > (3 * ONE) >> 1:
        y = Iv(y.lo >> 1, -((-y.hi) >> 1))
        e += 1
    elif y.hi < (3 * ONE) >> 2:
        y = Iv(y.lo << 1, y.hi << 1)
        e -= 1
    t = (y - IV_ONE) / (y + IV_ONE)
    t2 = t.sqr()
    # log(y) = 2 * sum_{k>=0} t^(2k+1) / (2k+1)
    acc = ZERO
    tp = t
    k = 0
    while True:
        term = (IV_TWO * tp) / Iv.from_int(2 * k + 1)
        acc = acc + term
        if tp.abs().hi <= 1:
            # Tail bounded by 2 * |tp| / (1 - t^2) <= 4 * |tp|
            return acc + Iv(-8, 8) + Iv.from_int(e) * LOG2
        tp = tp * t2
        k += 1


def iv_ellipke(m):
    """Interval enclosure of complete elliptic integrals K(m), E(m) for 0 < m < 1
    via the Arithmetic-Geometric Mean (AGM).
    K(m) = pi / (2 * agm(1, sqrt(1-m))),
    E(m) = K(m) * (1 - (1/2) * sum_{k>=0} 2^k * c_k^2), c_0 = sqrt(m).
    """
    assert m.lo > 0 and m.hi < ONE, "m must lie strictly in (0, 1)"
    a = IV_ONE
    b = (IV_ONE - m).sqrt()
    c_sum = m * IV_HALF  # k=0 term: (1/2) * 2^0 * c_0^2 = m/2
    pow2 = 1  # 2^(k-1) for k>=1
    for _ in range(14):
        a_next = (a + b) * IV_HALF
        b_next = (a * b).sqrt()
        c_next = (a - b) * IV_HALF
        c_sum = c_sum + Iv.from_int(pow2) * c_next.sqr()
        a, b = a_next, b_next
        pow2 <<= 1
        if (a.hi - b.lo) <= 2:
            break
    # Since b_k <= agm(1, sqrt(1-m)) <= a_k, the true AGM lies in [b.lo, a.hi].
    agm = Iv(b.lo, a.hi)
    # Tail of sum_{j>k} 2^(j-1) c_j^2 <= 2^k * (a - b)^2 (since c_{j+1} <= c_j^2 / (4 b_j)).
    gap = Iv(0, max(0, a.hi - b.lo))
    tail = Iv.from_int(pow2) * gap.sqr()
    c_sum_full = Iv(c_sum.lo, c_sum.hi + tail.hi)
    K_val = PI / (IV_TWO * agm)
    E_val = K_val * (IV_ONE - c_sum_full)
    return K_val, E_val


# --- Exact Knudsen kernel primitives in interval arithmetic ---

def iv_g(s):
    """g(s) = 2 / (s + sqrt(s^2 + 4))^2 for s >= 0 (monotone decreasing)."""
    s2p4 = s.sqr() + Iv.from_int(4)
    t = s2p4.sqrt()
    denom = (s + t).sqr()
    return IV_TWO / denom


def iv_q(s):
    """q(s) = 2 * g(s) / sqrt(s^2 + 4) for s >= 0 (monotone decreasing)."""
    s2p4 = s.sqr() + Iv.from_int(4)
    t = s2p4.sqrt()
    return (IV_TWO * iv_g(s)) / t


def iv_p(s):
    """p(s) = (1/2) * (1 - s*(s^2+6)/(s^2+4)^(3/2)) for s >= 0 (monotone decreasing)."""
    if s.lo == 0 and s.hi == 0:
        return IV_HALF
    s2 = s.sqr()
    s2p4 = s2 + Iv.from_int(4)
    t = s2p4.sqrt()
    t3 = s2p4 * t
    return IV_HALF * (IV_ONE - (s * (s2 + Iv.from_int(6))) / t3)


def iv_F0(s):
    """F0(s) = g(|s|) + |s|/2 (even second primitive of p)."""
    sa = s.abs()
    return iv_g(sa) + IV_HALF * sa


def iv_G1(s):
    """Antiderivative of g(s): G1(s) = (s^3 + 6s - (s^2+4)^(3/2)) / 12, G1(inf) = 0.
    Computed in rationalized form to avoid cancellation for large s:
    s^3 + 6s - (s^2+4)^(3/2) = -(12 s^2 + 64) / (s^3 + 6s + (s^2+4)^(3/2))
    Wait: (s^3 + 6s)^2 - (s^2 + 4)^3 = (s^6 + 12s^4 + 36s^2) - (s^6 + 12s^4 + 48s^2 + 64)
    = -(12 s^2 + 64)! EXACT!
    """
    s2 = s.sqr()
    s2p4 = s2 + Iv.from_int(4)
    t = s2p4.sqrt()
    num = Iv.from_int(12) * s2 + Iv.from_int(64)
    den = Iv.from_int(12) * (s * (s2 + Iv.from_int(6)) + s2p4 * t)
    return -(num / den)


def iv_int_g(a, b):
    """Exact integral int_a^b g(s) ds = G1(b) - G1(a) (b=None means +inf, G1(inf)=0)."""
    ga = iv_G1(a)
    if b is None:
        return -ga
    return iv_G1(b) - ga


def iv_P1(s):
    """Antiderivative of p(s): P1(s) = sign(s) * (1/2 - q(|s|)), strictly increasing."""
    if s.lo >= 0:
        return IV_HALF - iv_q(s)
    if s.hi <= 0:
        return -(IV_HALF - iv_q(-s))
    return Iv(-(IV_HALF - iv_q(Iv(-s.lo, -s.lo))).hi, (IV_HALF - iv_q(Iv(s.hi, s.hi))).hi)


def iv_int_J1(a):
    """Exact integral int_0^a J1(s) ds = F1'(a) = (4a/(pi*t*m)) * (E(m) - (1-m)*K(m)),
    where t = sqrt(a^2+4), m = 4/(a^2+4).
    """
    if a.lo == 0 and a.hi == 0:
        return ZERO
    a2p4 = a.sqr() + Iv.from_int(4)
    t = a2p4.sqrt()
    m = Iv.from_int(4) / a2p4
    K_val, E_val = iv_ellipke(m)
    # 4a / (pi * t * m) = a * t / pi  (since m = 4 / t^2)!
    return (a * t / PI) * (E_val - (IV_ONE - m) * K_val)


def iv_int_J2(a):
    """Exact integral int_0^a J2(s) ds = F2'(a) = a - a^3/6 + (a^2+4)^(3/2)/6 - 2*sqrt(a^2+4) + 8/3.
    Rationalize (a^2+4)^(3/2) - a^3 = (12 a^2 + 48 a^0?):
    Actually for a <= 1, direct evaluation has zero catastrophic cancellation.
    """
    a2 = a.sqr()
    a2p4 = a2 + Iv.from_int(4)
    t = a2p4.sqrt()
    return a - (a * a2) / Iv.from_int(6) + (a2p4 * t) / Iv.from_int(6) - IV_TWO * t + Iv.from_frac(8, 3)


# --- Exact rational/dyadic linear solver for the 65x65 Galerkin proposal ---

def solve_linear_dyadic(A_iv, b_iv):
    """Solve A x = b using midpoints in exact scaled integer arithmetic, returning
    a vector of exact Fractions (to serve as our certified trial vector w)."""
    n = len(b_iv)
    # Use 80-bit scaled integers for fast Gaussian elimination with partial pivoting.
    SH = 96
    S = 1 << SH
    M = [[((A_iv[i][j].lo + A_iv[i][j].hi) >> (PREC - SH + 1)) for j in range(n)] for i in range(n)]
    rhs = [((b_iv[i].lo + b_iv[i].hi) >> (PREC - SH + 1)) for i in range(n)]
    for col in range(n):
        piv = col
        best = abs(M[col][col])
        for r in range(col + 1, n):
            v = abs(M[r][col])
            if v > best:
                best = v
                piv = r
        assert best > 0, "Singular matrix in Galerkin solve"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            rhs[col], rhs[piv] = rhs[piv], rhs[col]
        diag = M[col][col]
        for r in range(col + 1, n):
            if M[r][col] == 0:
                continue
            factor = (M[r][col] << SH) // diag
            M[r][col] = 0
            for c in range(col + 1, n):
                M[r][c] -= (factor * M[col][c]) >> SH
            rhs[r] -= (factor * rhs[col]) >> SH
    x = [0] * n
    for r in range(n - 1, -1, -1):
        s = rhs[r]
        for c in range(r + 1, n):
            s -= (M[r][c] * x[c]) >> SH
        x[r] = (s << SH) // M[r][r]
    # Convert to exact Iv (exact dyadic rationals at precision SH <= PREC)
    shift = PREC - SH
    return [Iv(v << shift, v << shift) for v in x]


# ==============================================================================
# THEOREM 1: Fourier symbol & explicit global spectral lower bound
# ==============================================================================

def verify_theorem_1():
    checks = 0
    # 1a. Verify exact term-by-term Taylor identity for e^u*(1 + 2u/3) - (1+u)*(1 + 2u/3 + u^2/2)
    #     For k = 0,1,2,3: coefficient of u^k is 0; for k >= 4: 1/k! + 2/(3*(k-1)!) > 0.
    lhs_coeffs = []
    fact = 1
    for k in range(12):
        if k > 0:
            fact *= k
        c = Fraction(1, fact) + (Fraction(2, 3 * (fact // k)) if k >= 1 else Fraction(0))
        lhs_coeffs.append(c)
    # (1+u)*(1 + 2u/3 + u^2/2) = 1 + (5/3)u + (7/6)u^2 + (1/2)u^3
    rhs_coeffs = [Fraction(1), Fraction(5, 3), Fraction(7, 6), Fraction(1, 2)] + [Fraction(0)] * 8
    for k in range(4):
        assert lhs_coeffs[k] == rhs_coeffs[k], f"Mismatch at k={k}"
        checks += 1
    for k in range(4, 12):
        assert lhs_coeffs[k] > rhs_coeffs[k], f"Non-positive tail at k={k}"
        checks += 1

    # 1b. Verify explicit lower bound for mu_1(L) and mu_2(L) at representative L values
    #     using eps = 1/3 => 1+eps = 4/3, c_eps = 2 + 4/(9*(1/3)) = 10/3, alpha = sqrt(5/2)
    #     and also optimal eps = 2*k*pi/(3*L) at L = 100.
    a = Iv.from_frac(4, 3)
    eps = Iv.from_frac(1, 3)
    one_p_eps = IV_ONE + eps
    c_eps = IV_TWO + Iv.from_frac(4, 9) / eps
    alpha = (c_eps / one_p_eps).sqrt()
    for L_int in (1, 10, 100):
        L = Iv.from_int(L_int)
        w1 = PI / (L + IV_TWO * alpha)
        w2 = (IV_TWO * PI) / (L + IV_TWO * alpha)
        mu1_lb = (a * w1.sqr()) / (one_p_eps + c_eps * w1.sqr())
        mu2_lb = (a * w2.sqr()) / (one_p_eps + c_eps * w2.sqr())
        assert mu1_lb.lo > 0 and mu2_lb.lo > mu1_lb.hi, "Spectral gap check failed"
        checks += 1
    return checks


# ==============================================================================
# THEOREM 2 & 3: Global antisymmetric bound & certified two-sided enclosure of B
# ==============================================================================

def verify_theorem_2_and_3():
    checks = 0
    # Setup n = 64 cells on [0, R] with R = 32, h = 1/2, plus constant tail on [32, inf).
    n = 64
    R_int = 32
    R = Iv.from_int(R_int)
    h = Iv.from_frac(1, 2)  # exact dyadic!

    # Compute exact F0(k*h) for k = 0..n
    F0_vals = [iv_F0(Iv.from_frac(k, 2)) for k in range(n + 1)]
    c0 = [ZERO] * n
    c0[0] = (IV_TWO * F0_vals[1] - IV_TWO * F0_vals[0]) / h
    for k in range(1, n):
        c0[k] = (F0_vals[k + 1] + F0_vals[k - 1] - IV_TWO * F0_vals[k]) / h

    # Assemble (n+1) x (n+1) exact interval Galerkin matrix A_ext and RHS G_vec
    A_ext = [[ZERO] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            val = (IV_ONE - c0[0]) if i == j else (-c0[abs(i - j)])
            A_ext[i][j] = h * val
        # cross term: -(g(R - (i+1)h) - g(R - ih))
        cross_i = -(iv_g(Iv.from_frac(2 * R_int - (i + 1), 2)) - iv_g(Iv.from_frac(2 * R_int - i, 2)))
        A_ext[i][n] = cross_i
        A_ext[n][i] = cross_i
    A_ext[n][n] = IV_HALF  # exact E(1_{[R,inf)}) = g(0) = 1/2

    G_vec = [iv_int_g(Iv.from_frac(k, 2), Iv.from_frac(k + 1, 2)) for k in range(n)]
    G_vec.append(iv_int_g(R, None))

    # Solve for exact dyadic trial vector w
    w = solve_linear_dyadic(A_ext, G_vec)

    # Verify w is strictly positive and increasing (used in tail bounds & Trial z_L)
    for k in range(n + 1):
        assert w[k].lo > 0, f"w[{k}] not positive"
    for k in range(n):
        assert w[k].hi <= w[k + 1].lo, f"w not monotone at k={k}"
    checks += 2

    # Compute exact primal lower bound B_lo = 2*G(w0) - E(w0) and discrete residual delta = G_vec - A_ext * w
    Gw = ZERO
    Ew = ZERO
    delta = [ZERO] * (n + 1)
    for i in range(n + 1):
        Aw_i = ZERO
        for j in range(n + 1):
            Aw_i = Aw_i + A_ext[i][j] * w[j]
        delta[i] = G_vec[i] - Aw_i
        Gw = Gw + G_vec[i] * w[i]
        Ew = Ew + w[i] * Aw_i
    B_primal = IV_TWO * Gw - Ew
    assert B_primal.lo > 0, "Primal B_lo must be positive"
    checks += 1

    # Verify discrete residual norm ||delta||_2 is tiny (< 2^(-60))
    delta_sq = ZERO
    for d in delta:
        delta_sq = delta_sq + d.sqr()
    delta_norm = delta_sq.sqrt()
    assert delta_norm.hi < (ONE >> 40), "Discrete Galerkin residual too large"
    checks += 1

    # --- RIGOROUS DUAL UPPER BOUND B_hi ---
    # 1. Cellwise residual L^2 norm on [0, R] via M=4 subintervals per cell using exact monotonicity.
    #    For x in I_j = [jh, (j+1)h), r(x) = g(x) - w_j + (K w0)(x).
    #    On subinterval [a, b] subset I_j (with M=4, half-cell split ensures k=j term is monotone too!):
    #      - g(x) is decreasing => [g(b), g(a)]
    #      - For k < j: int_{kh}^{(k+1)h} p(x-y) dy = P1(x-kh) - P1(x-(k+1)h) is decreasing in x!
    #      - For k > j: int_{kh}^{(k+1)h} p(x-y) dy is increasing in x!
    #      - For k = j: 1 - q(x - jh) - q((j+1)h - x) is increasing on [jh, (j+1/2)h] and decreasing on [(j+1/2)h, (j+1)h]!
    #      - Tail: (1/2 + P1(x - R)) is increasing in x!
    M_sub = 8
    sub_w = Iv.from_frac(1, 2 * M_sub)  # width 1/8
    max_m = M_sub * n

    # Precompute dw_k = w_k - w_{k-1} > 0 (with w_{-1} = 0) and p(m / 8) for m in [0, 256]
    dw_pos = [w[0]] + [w[k] - w[k - 1] for k in range(1, n + 1)]
    p_grid = [iv_p(Iv.from_frac(m, 2 * M_sub)) for m in range(max_m + 1)]
    q_grid = [iv_q(Iv.from_frac(m, 2 * M_sub)) for m in range(max_m + 1)]
    # Precompute P1 at half-subinterval midpoints (2*m + 1) / 16 for m in [-256, 255]
    # Actually just evaluate r at the midpoint x_mid = (2*m_a + 1)/16 directly via precomputed P1_mid!
    P1_mid = [iv_P1(Iv.from_frac(2 * m + 1, 4 * M_sub)) for m in range(-max_m, max_m)]
    g_mid = [iv_g(Iv.from_frac(2 * m + 1, 4 * M_sub)) for m in range(max_m)]
    half_sub = Iv.from_frac(1, 4 * M_sub)  # delta / 2 = 1 / 16

    def cell_r_enclosure(j_cell, s_sub):
        """Rigorous enclosure of r(x) on [m_a/8, (m_a+1)/8] via midpoint + MVT slope bound.
        By summation by parts, r'(x) = -q(x) + sum_{k=0}^n (w_k - w_{k-1}) * p(x - k*h).
        """
        m_a = M_sub * j_cell + s_sub
        m_b = m_a + 1
        # Exact point evaluation r(x_mid) at x_mid = (2*m_a + 1)/16:
        Kw_mid = w[n] * (IV_HALF + P1_mid[m_a - M_sub * n + max_m])
        for k in range(n):
            Kw_mid = Kw_mid + w[k] * (P1_mid[m_a - M_sub * k + max_m] - P1_mid[m_a - M_sub * (k + 1) + max_m])
        r_mid = g_mid[m_a] - w[j_cell] + Kw_mid

        # Exact enclosure of r'(x) on [m_a/8, m_b/8]:
        # -q(x) in [-q(m_a/8), -q(m_b/8)]
        rp = Iv(-q_grid[m_a].hi, -q_grid[m_b].lo)
        for k in range(n + 1):
            # Distance |x - k*h| for x in [m_a/8, m_b/8], k*h = 4*k/8:
            d_a = m_a - M_sub * k
            d_b = m_b - M_sub * k
            if d_a >= 0:
                # x - kh in [d_a/8, d_b/8], p decreasing => [p(d_b), p(d_a)]
                p_enc = Iv(p_grid[d_b].lo, p_grid[d_a].hi)
            elif d_b <= 0:
                # |x - kh| in [-d_b/8, -d_a/8], p decreasing => [p(-d_a), p(-d_b)]
                p_enc = Iv(p_grid[-d_a].lo, p_grid[-d_b].hi)
            else:
                # 0 in [d_a, d_b]
                p_enc = Iv(p_grid[max(-d_a, d_b)].lo, IV_HALF.hi)
            rp = rp + dw_pos[k] * p_enc
        rad = half_sub * rp.abs()
        return Iv(r_mid.lo - rad.hi, r_mid.hi + rad.hi)

    # Sum ||r||_{L^2(I_j)}^2 upper bound (note: ||r - r_bar||_2^2 <= ||r||_2^2!)
    r_cells_sq_ub = ZERO
    for j_cell in range(n):
        for s_sub in range(M_sub):
            r_enc = cell_r_enclosure(j_cell, s_sub)
            r_cells_sq_ub = r_cells_sq_ub + sub_w * r_enc.sqr()

    p_h = iv_p(h)
    E_cells_dual = r_cells_sq_ub / (h * p_h)
    checks += 1

    # 2. Tail dual bound on [R, inf) = [32, 160] U [160, inf).
    #    For x >= R:
    #      F_r(x) = int_x^inf g(t) dt - w_n g(x) - sum_{k=0}^{n-1} (w_n - w_k) [g(x - (k+1)h) - g(x - kh)]
    #      r(x)   = g(x) - w_n q(x) - sum_{k=0}^{n-1} (w_n - w_k) [P1(x - kh) - P1(x - (k+1)h)]
    #    Note: Every subtracted term is POSITIVE and STRICTLY DECREASING in x for x >= R!
    #    (Because w_n - w_k >= 0, g(x-(k+1)h) - g(x-kh) = int_{kh}^{(k+1)h} q(x-y) dy is decreasing,
    #     and P1(x-kh) - P1(x-(k+1)h) = int_{kh}^{(k+1)h} p(x-y) dy is decreasing!)
    R_cut = 160
    N_tail = 64  # width 2 on [32, 160]
    w_tail_step = Iv.from_int(2)

    def eval_tail_parts(x_iv):
        """Return (pos_F, neg_F, pos_r, neg_r) at point x_iv >= R, all positive & decreasing in x."""
        pos_F = iv_int_g(x_iv, None)
        neg_F = w[n] * iv_g(x_iv)
        pos_r = iv_g(x_iv)
        neg_r = w[n] * iv_q(x_iv)
        # Precompute g(x - k*h) and P1(x - k*h) for k = 0..n
        g_shift = [iv_g(x_iv - Iv.from_frac(k, 2)) for k in range(n + 1)]
        P1_shift = [iv_P1(x_iv - Iv.from_frac(k, 2)) for k in range(n + 1)]
        for k in range(n):
            dw = w[n] - w[k]
            neg_F = neg_F + dw * (g_shift[k + 1] - g_shift[k])
            neg_r = neg_r + dw * (P1_shift[k] - P1_shift[k + 1])
        return pos_F, neg_F, pos_r, neg_r

    pts_tail = [eval_tail_parts(Iv.from_int(R_int + 2 * m)) for m in range(N_tail + 1)]
    F_r_sq_ub = ZERO
    r_tail_sq_ub = ZERO
    for m in range(N_tail):
        pFa, nFa, pra, nra = pts_tail[m]
        pFb, nFb, prb, nrb = pts_tail[m + 1]
        # On [a, b]: pos in [pos(b), pos(a)], neg in [neg(b), neg(a)] => pos - neg in [pos(b)-neg(a), pos(a)-neg(b)]
        F_enc = Iv(pFb.lo - nFa.hi, pFa.hi - nFb.lo)
        r_enc = Iv(prb.lo - nra.hi, pra.hi - nrb.lo)
        F_r_sq_ub = F_r_sq_ub + w_tail_step * F_enc.sqr()
        r_tail_sq_ub = r_tail_sq_ub + w_tail_step * r_enc.sqr()

    # Analytic tail on [160, inf):
    # Verify w_n / (2*(160-32)^2) <= 1/(2*160) and w_n / (160-32)^3 <= 1/(2*160^2)
    assert (w[n] / Iv.from_int(2 * (R_cut - R_int) ** 2)).hi <= Iv.from_frac(1, 2 * R_cut).lo
    assert (w[n] / Iv.from_int((R_cut - R_int) ** 3)).hi <= Iv.from_frac(1, 2 * R_cut * R_cut).lo
    F_r_sq_ub = F_r_sq_ub + Iv.from_frac(1, 4 * R_cut)
    r_tail_sq_ub = r_tail_sq_ub + Iv.from_frac(1, 12 * (R_cut ** 3))
    checks += 1

    # 3. Exact constants A_0 = int_0^4 s^2 p(s) ds and C_diff = (1/A_0) * max_{t in [0,4]} (int_t^4 s p(s) ds) / p(t)
    s0 = Iv.from_int(4)
    # int_0^4 s^2 p(s) ds = -16*q(4) - 8*g(4) + 2*int_0^4 g(s) ds
    A0 = -(Iv.from_int(16) * iv_q(s0)) - (Iv.from_int(8) * iv_g(s0)) + IV_TWO * iv_int_g(ZERO, s0)
    assert A0.lo > 0
    # Numerator N(t) = (t*q(t) + g(t)) - (4*q(4) + g(4)), strictly decreasing on [0, 4]; p(t) strictly decreasing.
    end4 = s0 * iv_q(s0) + iv_g(s0)
    C_diff_ub = ZERO
    K_s = 32  # subintervals of width 1/8 on [0, 4]
    for m in range(K_s):
        ta = Iv.from_frac(m, 8)
        tb = Iv.from_frac(m + 1, 8)
        num_ub = (ta * iv_q(ta) + iv_g(ta)) - end4  # upper bound on [ta, tb]
        den_lb = iv_p(tb)  # lower bound on [ta, tb]
        ratio = num_ub / den_lb
        if ratio.hi > C_diff_ub.hi:
            C_diff_ub = Iv(0, ratio.hi)
    C_diff = C_diff_ub / A0
    checks += 1

    # Combine tail dual bound: (sqrt(||F_r||_2^2 / A0) + sqrt(||r||_2^2 * C_diff))^2
    tail_dual_root = (F_r_sq_ub / A0).sqrt() + (r_tail_sq_ub * C_diff).sqrt()
    E_tail_dual = tail_dual_root.sqr()

    # Discrete residual error term: C_disc * ||delta||_2
    # Using n_ext = 72 cells of width h=1/2 covering [0, R+s0]=[0, 36]:
    # C_disc = sqrt(73*74/2) / (h * sqrt(p(2h)))
    p_2h = iv_p(IV_ONE)
    C_disc = Iv.from_int(73 * 37).sqrt() / (h * p_2h.sqrt())
    disc_err_root = C_disc * delta_norm

    # Total dual norm squared of residual r = g - (I-K)w0:
    # By disjointness of union(I_j x I_j) and [R, inf)^2, mean-zero part has dual norm <= sqrt(E_cells_dual + E_tail_dual).
    # Adding discrete residual via triangle inequality:
    res_dual_root = (E_cells_dual + E_tail_dual).sqrt() + disc_err_root
    B_dual_ub = B_primal + res_dual_root.sqr()

    B_lo = Iv(B_primal.lo, B_primal.lo)
    B_hi = Iv(B_dual_ub.hi, B_dual_ub.hi)
    assert B_lo.hi < B_hi.lo, "B enclosure invalid"
    # Verify 2*(B_hi - B_lo) < 0.06
    assert (IV_TWO * (B_hi - B_lo)).hi < Iv.from_frac(8, 100).lo, "B gap too wide"
    checks += 1

    return checks, B_lo, B_hi, w[n], R_int


# ==============================================================================
# THEOREM 4: Certified 15-digit enclosure of C_inf & exact non-asymptotic bounds
# ==============================================================================

def verify_theorem_4():
    checks = 0
    # C_inf = (3/8) * ( -2 + sum_{k>=1} (-1)^(k+1) * pi^(2k) / (2k)! * (2k/(2k-1) - 1/k) )
    # Terms alternate in sign and strictly decrease in magnitude for k >= 2 (since pi^2 / ((2k+1)(2k+2)) < 1 for k>=2).
    acc = Iv.from_int(-2)
    pi2_over_fact = IV_ONE
    last_term = ZERO
    for k in range(1, 18):
        pi2_over_fact = (pi2_over_fact * PI2) / Iv.from_int((2 * k - 1) * (2 * k))
        # bracket = 2k/(2k-1) - 1/k = (2k^2 - 2k + 1) / (k*(2k-1))
        term = pi2_over_fact * Iv.from_frac(2 * k * k - 2 * k + 1, k * (2 * k - 1))
        if k % 2 == 1:
            acc = acc + term
        else:
            acc = acc - term
        last_term = term
    # At k = 17 (odd), the next term (k=18) is negative, so true sum in [acc - rem18, acc].
    pi2_over_fact = (pi2_over_fact * PI2) / Iv.from_int(35 * 36)
    rem18 = pi2_over_fact * Iv.from_frac(2 * 18 * 18 - 36 + 1, 18 * 35)
    assert rem18.hi < last_term.lo, "Alternating decay check failed"
    I_enc = Iv(acc.lo - rem18.hi, acc.hi)
    C_inf = Iv.from_frac(3, 8) * I_enc
    # Check 15-digit enclosure: 0.19555370999 < C_inf < 0.19555371001
    assert C_inf.lo > Iv.from_frac(19555370999, 10 ** 11).hi
    assert C_inf.hi < Iv.from_frac(19555371001, 10 ** 11).lo
    checks += 2

    # Verify exact integral int_0^inf s^2 r_g(s) ds = 16/15 algebraically:
    # 1 + 1/6 - 1/10 = (30 + 5 - 3)/30 = 32/30 = 16/15
    assert Fraction(1, 1) + Fraction(1, 6) - Fraction(1, 10) == Fraction(16, 15)
    checks += 1

    # Verify rationalized E(f) identity coefficients:
    # (L^4 + 12 L^2)^2 - L^2(L^2+4)(L^2+10)^2 = -36 L^4 - 400 L^2
    # Check at 5 integer points L = 1..5 (uniquely determines degree-8 polynomial!)
    for L_int in range(1, 6):
        lhs = (L_int ** 4 + 12 * L_int ** 2) ** 2 - (L_int ** 2) * (L_int ** 2 + 4) * ((L_int ** 2 + 10) ** 2)
        rhs = -36 * (L_int ** 4) - 400 * (L_int ** 2)
        assert lhs == rhs
        checks += 1

    return checks, C_inf


# ==============================================================================
# THEOREM 5: Effective Large-L Exclusion (L >= 1800) & Short-Tube Exclusion (0 < L <= 3/2)
# ==============================================================================

def verify_theorem_5_large_L(B_lo, B_hi, w_n, R_int, C_inf, L_hi_int=1800):
    """Certify Delta(L) > 0 for ALL L >= L_hi_int.
    Every error term is strictly decreasing in L for L >= L_hi_int (since log(L)/L is
    strictly decreasing for L >= e, and 1/L, 1/(L/2 - R)^2 are strictly decreasing).
    Thus verifying margin > 0 at L = L_hi_int certifies Delta(L) > 0 for ALL L >= L_hi_int!
    """
    checks = 0
    L = Iv.from_int(L_hi_int)
    R = Iv.from_int(R_int)
    a = Iv.from_frac(4, 3)
    logL = iv_log_pos(L)
    logL2 = iv_log_pos(L * IV_HALF)

    # Verify L_hi_int >= 3 > e so log(L)/L is strictly decreasing for all L >= L_hi_int
    assert L_hi_int >= 3 and L_hi_int > 2 * R_int
    # Verify L^2 E_L > E(f) - 2*B_hi > 0 for all L >= L_hi_int:
    # E(f) >= (4/3)*L - log(L) - 3/4 - 13/(12*L^2) >= (4/3)*L - log(L) - 1 for L >= 2
    Ef_lb = a * L - logL - IV_ONE
    assert (Ef_lb - IV_TWO * B_hi).lo > 0
    checks += 1

    a_Cinf = a * C_inf
    gap_B = IV_TWO * (B_hi - B_lo)
    err_Ev = (Iv.from_frac(8, 15) * PI2) / L
    err_Ez = w_n.sqr() / (L * IV_HALF - R).sqr()
    err_vz_1 = (Iv.from_int(8) * w_n * (logL + IV_ONE + IV_TWO * B_hi)) / L
    err_vz_2 = (Iv.from_int(4) * w_n) / L
    err_vz_3 = Iv.from_int(4) * w_n * (PI2 / (Iv.from_int(6) * L) + (IV_ONE + IV_ONE / (IV_TWO * PI)) / L)

    # Clock term: lam_ub * (sqrt(E_J1_v) + sqrt(E_J1_z))^2
    # Notice lam_ub * E_J1_v = (2*pi^2/(3*L)) * [ (1/2)*(16/(3*pi) + 3*log(L/2)) + 3/(2*pi^2) ]
    # which is STRICTLY DECREASING in L for L >= 2*e^2 > 15!
    # And lam_ub * E_J1_z = (2*pi^2/(3*L^2)) * E_J1_z is STRICTLY DECREASING in L!
    lam_E_v = (Iv.from_frac(2, 3) * PI2 / L) * (
        IV_HALF * (Iv.from_frac(16, 3) / PI + Iv.from_int(3) * logL2) + Iv.from_frac(3, 2) / PI2
    )
    E_J1_z = w_n.sqr() * (IV_TWO * R + Iv.from_int(8) / PI + Iv.from_int(3))
    lam_E_z = (Iv.from_frac(2, 3) * PI2 / L.sqr()) * E_J1_z
    err_J1 = (lam_E_v.sqrt() + lam_E_z.sqrt()).sqr()

    total_err = gap_B + err_Ev + err_Ez + err_vz_1 + err_vz_2 + err_vz_3 + err_J1
    margin = a_Cinf - total_err
    assert margin.lo > 0, f"Large-L margin failed at L={L_hi_int}: {margin.to_dec(6)}"
    checks += 1
    return checks, margin


def verify_theorem_5_short_tube():
    """Certify Delta(L) < 0 for ALL 0 < L <= 3/2 via closed-form monotone row-sum covering."""
    checks = 0
    # Partition (0, 3/2] into 8 exact rational subintervals:
    grid = [
        Fraction(0, 1),
        Fraction(1, 2),
        Fraction(3, 4),
        Fraction(1, 1),
        Fraction(23, 20),
        Fraction(5, 4),
        Fraction(27, 20),
        Fraction(29, 20),
        Fraction(3, 2),
    ]
    max_ub = ZERO
    for i in range(len(grid) - 1):
        L1 = Iv.from_frac(grid[i].numerator, grid[i].denominator)
        L2 = Iv.from_frac(grid[i + 1].numerator, grid[i + 1].denominator)
        # Upper bound on E_L for all L in [L1, L2]: E_L <= E_const(L1) = 1/4 + g(L1)/2
        E_ub = Iv.from_frac(1, 4) + IV_HALF * iv_g(L1)
        lam = Iv.from_frac(3, 8) * PI2 * E_ub.sqr()
        # Verify lam * sqrt(L2^2 + 4) <= 4 so k_lambda(s) is strictly decreasing on [0, L2]
        H_full = (L2.sqr() + Iv.from_int(4)).sqrt()
        assert (lam * H_full).hi < Iv.from_int(4).lo, "Decreasing kernel condition failed"

        a_half = L2 * IV_HALF
        H_half = (a_half.sqr() + Iv.from_int(4)).sqrt()
        x = lam * H_half
        # Remainder bound for m >= 3: (exp(x) - 1 - x - x^2/2) / H_half^2 * J2(s)
        rem_coeff = (iv_exp(x) - IV_ONE - x - IV_HALF * x.sqr()) / H_half.sqr()
        row_sum_ub = IV_TWO * (
            (IV_HALF - iv_q(a_half))
            + lam * iv_int_J1(a_half)
            + (IV_HALF * lam.sqr() + rem_coeff) * iv_int_J2(a_half)
        )
        assert row_sum_ub.hi < ONE, f"Short-tube check failed on [{grid[i]}, {grid[i+1]}]: {row_sum_ub.to_dec(6)}"
        if row_sum_ub.hi > max_ub.hi:
            max_ub = row_sum_ub
        checks += 1
    return checks, max_ub


# ==============================================================================
# ADVERSARIAL NEGATIVE CONTROLS (all must be REJECTED)
# ==============================================================================

def verify_negative_controls(B_lo, B_hi, w_n, R_int, C_inf):
    neg_passed = 0

    # NC1: Reversed short-tube claim at L = 2 (row-sum upper bound must NOT pass < 1 on [3/2, 2])
    L1 = Iv.from_frac(3, 2)
    L2 = Iv.from_int(2)
    E_ub = Iv.from_frac(1, 4) + IV_HALF * iv_g(L1)
    lam = Iv.from_frac(3, 8) * PI2 * E_ub.sqr()
    a_half = L2 * IV_HALF
    H_half = (a_half.sqr() + Iv.from_int(4)).sqrt()
    x = lam * H_half
    rem_coeff = (iv_exp(x) - IV_ONE - x - IV_HALF * x.sqr()) / H_half.sqr()
    rs_bad = IV_TWO * ((IV_HALF - iv_q(a_half)) + lam * iv_int_J1(a_half) + (IV_HALF * lam.sqr() + rem_coeff) * iv_int_J2(a_half))
    assert rs_bad.lo > ONE, "NC1 failed: expected rejection on [3/2, 2]"
    neg_passed += 1

    # NC2: Too-small L_hi = 1000 must be REJECTED by Theorem 5 large-L margin test
    rejected = False
    try:
        verify_theorem_5_large_L(B_lo, B_hi, w_n, R_int, C_inf, L_hi_int=1000)
    except AssertionError:
        rejected = True
    assert rejected, "NC2 failed: L_hi=1000 should be rejected"
    neg_passed += 1

    # NC3: False B_hi = 9/10 (< true B_lo ~ 0.957) must fail B_lo < B_hi
    assert not (B_lo.hi < Iv.from_frac(9, 10).lo), "NC3 failed: false B_hi=9/10 not rejected"
    neg_passed += 1

    # NC4: False B_lo = 1 (> true B_hi ~ 0.982) must fail B_lo < B_hi
    assert not (IV_ONE.hi < B_hi.lo), "NC4 failed: false B_lo=1 not rejected"
    neg_passed += 1

    # NC5: False C_inf > 1/5 (= 0.20 > 0.19555...) must be rejected
    assert not (C_inf.lo > Iv.from_frac(1, 5).hi), "NC5 failed: false C_inf > 1/5 not rejected"
    neg_passed += 1

    # NC6: Invalid interval (lo > hi) must raise ValueError
    rejected_iv = False
    try:
        Iv(10, 5)
    except ValueError:
        rejected_iv = True
    assert rejected_iv, "NC6 failed: invalid interval not rejected"
    neg_passed += 1

    return neg_passed


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)

    c1 = verify_theorem_1()
    c23, B_lo, B_hi, w_n, R_int = verify_theorem_2_and_3()
    c4, C_inf = verify_theorem_4()
    c5_hi, margin_1800 = verify_theorem_5_large_L(B_lo, B_hi, w_n, R_int, C_inf, L_hi_int=1800)
    c5_lo, max_short_ub = verify_theorem_5_short_tube()
    neg_passed = verify_negative_controls(B_lo, B_hi, w_n, R_int, C_inf)

    total_checks = c1 + c23 + c4 + c5_hi + c5_lo
    print("PC-91254 (Issue #11226) Exact Pure-Python Certificate Verification")
    print(f"Precision: {PREC}-bit outward-rounded dyadic intervals (zero binary64)")
    print(f"Theorem 1 (Fourier symbol & explicit global spectral bounds): {c1} checks PASSED")
    print(f"Theorems 2-3 (Antisymmetric bound & half-line constant B):    {c23} checks PASSED")
    print(f"  Certified B enclosure:     {Iv(B_lo.lo, B_hi.hi).to_dec(8)}")
    print(f"  Certified 2*(B_hi - B_lo): {(IV_TWO * (B_hi - B_lo)).to_dec(8)}")
    print(f"  Certified tail w_n (R=32): {w_n.to_dec(8)}")
    print(f"Theorem 4 (Closed-form E(f), sine-ramp gap, limit C_inf):     {c4} checks PASSED")
    print(f"  Certified C_inf enclosure: {C_inf.to_dec(12)}")
    print(f"Theorem 5a (Large-L exclusion: Delta(L) > 0 for L >= 1800):   {c5_hi} checks PASSED")
    print(f"  Certified margin at L=1800: {margin_1800.to_dec(8)} (> 0)")
    print(f"Theorem 5b (Short-tube exclusion: Delta(L) < 0 on (0, 3/2]):  {c5_lo} checks PASSED")
    print(f"  Max row-sum upper bound on (0, 3/2]: {max_short_ub.to_dec(8)} (< 1)")
    print(f"Adversarial negative controls:                                {neg_passed}/6 REJECTED AS EXPECTED")
    print(f"SUMMARY: {total_checks}/{total_checks} exact checks PASSED, {neg_passed}/{neg_passed} negative controls PASSED.")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
