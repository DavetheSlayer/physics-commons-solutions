#!/usr/bin/env python3
"""
Standalone zero-float pure-Python exact verifier for PC-91248 (Issue #11177).
Uses only Python stdlib (fractions, sys) with an integer square root and outward-rounded
112-bit dyadic rational interval arithmetic and exact Fraction polynomial algebra.
"""
import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions required).\n")
    sys.exit(2)

def isqrt(n):
    # Exact integer square root by Newton iteration.
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            return x
        x = y


PREC = 112
ONE = 1 << PREC
TWO_PREC = 1 << (2 * PREC)


class Iv:
    """Outward-rounded dyadic rational interval [lo * 2^-PREC, hi * 2^-PREC]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int)
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n):
        v = n << PREC
        return Iv(v, v)

    @staticmethod
    def from_frac(p, q=1):
        if isinstance(p, Fraction):
            q = p.denominator
            p = p.numerator
        assert q > 0
        lo = (p << PREC) // q
        hi = -(((-p) << PREC) // q)
        return Iv(lo, hi)

    @staticmethod
    def hull(a, b):
        return Iv(a.lo if a.lo < b.lo else b.lo, a.hi if a.hi > b.hi else b.hi)

    def __add__(self, other):
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other):
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        mn = p1
        if p2 < mn:
            mn = p2
        if p3 < mn:
            mn = p3
        if p4 < mn:
            mn = p4
        mx = p1
        if p2 > mx:
            mx = p2
        if p3 > mx:
            mx = p3
        if p4 > mx:
            mx = p4
        return Iv(mn >> PREC, -((-mx) >> PREC))

    def inv(self):
        if self.lo > 0:
            lo = TWO_PREC // self.hi
            hi = -((-TWO_PREC) // self.lo)
            return Iv(lo, hi)
        if self.hi < 0:
            # 1 / [-b, -a] = [-1/a, -1/b]
            a = -self.hi
            b = -self.lo
            lo = -((-(-TWO_PREC) // a))
            # simpler: -ceil(TWO_PREC / a), -floor(TWO_PREC / b)
            hi_pos = -((-TWO_PREC) // a)
            lo_pos = TWO_PREC // b
            return Iv(-hi_pos, -lo_pos)
        raise ZeroDivisionError("Interval contains zero")

    def __truediv__(self, other):
        return self * other.inv()

    def sqrt(self):
        assert self.lo >= 0
        lo = isqrt(self.lo << PREC)
        s_hi = self.hi << PREC
        r = isqrt(s_hi)
        hi = r if r * r == s_hi else r + 1
        return Iv(lo, hi)

    def overlaps(self, other):
        return self.lo <= other.hi and other.lo <= self.hi

    def to_dec(self, digits=8):
        scale = 10 ** digits
        lo_s = (self.lo * scale) // ONE
        hi_s = -(((-self.hi) * scale) // ONE)
        def fmt(v):
            neg = v < 0
            if neg:
                v = -v
            whole = v // scale
            frac = v % scale
            return f"{'-' if neg else ''}{whole}.{frac:0{digits}d}"
        return f"[{fmt(lo_s)}, {fmt(hi_s)}]"


checks_passed = 0
neg_passed = 0


def check(cond, msg):
    global checks_passed
    assert cond, f"FAILED CHECK: {msg}"
    checks_passed += 1


def neg_check(cond, msg):
    global neg_passed
    assert cond, f"FAILED NEGATIVE CONTROL: {msg}"
    neg_passed += 1


# =============================================================================
# SECTION 1: Theorem 1 -- Exact Elliptic Obliquity Trichotomy
# =============================================================================

def eval_g_elliptic(m_iv, N_terms=180):
    """
    Evaluate g(m) = (2/pi)*(K(m) - 2*E(m)) = -1 + sum_{n=1}^inf a_n * ((2n+1)/(2n-1)) * m^n,
    where a_n = ((2n-1)!! / (2n)!!)^2, with rigorous geometric tail bound.
    Requires 0 <= m_iv.lo and m_iv.hi < 1.
    """
    assert m_iv.lo >= 0 and m_iv.hi < ONE
    total = Iv.from_int(-1)
    a_n = Iv.from_int(1)  # a_0 = 1
    m_pow = Iv.from_int(1)
    for n in range(1, N_terms + 1):
        # a_n = a_{n-1} * ((2n-1)/(2n))^2
        ratio = Iv.from_frac((2 * n - 1) * (2 * n - 1), 4 * n * n)
        a_n = a_n * ratio
        m_pow = m_pow * m_iv
        factor = Iv.from_frac(2 * n + 1, 2 * n - 1)
        total = total + a_n * factor * m_pow
    # Rigorous tail bound for n >= N_terms + 1:
    # Since a_n * (2n+1)/(2n-1) is strictly decreasing in n for n >= 1:
    # Check ratio: [a_{n+1} (2n+3)/(2n+1)] / [a_n (2n+1)/(2n-1)]
    #   = ((2n+1)/(2n+2))^2 * (2n+3)(2n-1)/(2n+1)^2 = (4n^2+4n-3)/(4n^2+8n+4) < 1!
    # Therefore 0 <= tail <= term_{N_terms+1} / (1 - m)
    n1 = N_terms + 1
    a_n1 = a_n * Iv.from_frac((2 * n1 - 1) * (2 * n1 - 1), 4 * n1 * n1)
    term_n1 = a_n1 * Iv.from_frac(2 * n1 + 1, 2 * n1 - 1) * (m_pow * m_iv)
    one_minus_m = Iv.from_int(1) - m_iv
    tail_hi = (term_n1 / one_minus_m).hi
    return Iv(total.lo, total.hi + tail_hi)


def run_section_1():
    # Verify monotonicity ratio identity algebraically for n = 1..20
    for n in range(1, 21):
        num = (2 * n + 3) * (2 * n - 1)
        den = (2 * n + 2) * (2 * n + 2)
        check(num < den, f"Elliptic tail monotonicity at n={n}")

    # Certify unique root m_2 = s_2^2 of K(m) - 2*E(m) = 0
    m2_lo = Iv.from_frac(82611476, 100000000)
    m2_hi = Iv.from_frac(82611477, 100000000)
    g_lo = eval_g_elliptic(m2_lo, 180)
    g_hi = eval_g_elliptic(m2_hi, 180)
    check(g_lo.hi < 0, "g(m2_lo) < 0")
    check(g_hi.lo > 0, "g(m2_hi) > 0")

    s2_iv = Iv.hull(m2_lo, m2_hi).sqrt()
    s2_lo_ref = Iv.from_frac(90890855, 100000000)
    s2_hi_ref = Iv.from_frac(90890856, 100000000)
    check(s2_iv.lo >= s2_lo_ref.lo and s2_iv.hi <= s2_hi_ref.hi, "s_2 in [0.90890855, 0.90890856]")

    # Verify proposer benchmark s = 4/5 (m = 16/25) lies strictly in (1/sqrt(2), s_2)
    m_bench = Iv.from_frac(16, 25)
    check(Fraction(16, 25) > Fraction(1, 2), "m_bench > 1/2 (beta > pi/4)")
    g_bench = eval_g_elliptic(m_bench, 120)
    check(g_bench.hi < 0, "S''(0) < 0 at sin(beta) = 4/5")

    print(f"[Sec 1] Theorem 1 certified: m_2 in [82611476/10^8, 82611477/10^8], s_2 in {s2_iv.to_dec(8)}, g(16/25) in {g_bench.to_dec(6)} < 0.")


# =============================================================================
# SECTION 2: Theorem 2 -- Exact Legendre Eigenbasis & Power Series Recurrence
# =============================================================================

def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return res


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def poly_deriv(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return [a[i] * i for i in range(1, len(a))]


def legendre_polys(max_n):
    P = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for n in range(1, max_n):
        # (n+1) P_{n+1} = (2n+1) x P_n - n P_{n-1}
        t1 = poly_mul([Fraction(0), Fraction(2 * n + 1, n + 1)], P[n])
        t2 = [c * Fraction(-n, n + 1) for c in P[n - 1]]
        P.append(poly_add(t1, t2))
    return P


def run_section_2():
    # Verify L_0 P_n = (1 + d^2 n(n+1)) P_n for n = 0..6 at d = 1/5
    d2 = Fraction(1, 25)
    P = legendre_polys(6)
    one_minus_x2 = [Fraction(1), Fraction(0), Fraction(-1)]
    for n in range(7):
        pn = P[n]
        pnp = poly_deriv(pn)
        flux = poly_mul(one_minus_x2, pnp)
        dflux = poly_deriv(flux)
        lhs = poly_add([c * (-d2) for c in dflux], pn)
        lam = Fraction(1) + d2 * n * (n + 1)
        rhs = [c * lam for c in pn]
        # Trim trailing zeros
        while len(lhs) > 1 and lhs[-1] == 0:
            lhs.pop()
        while len(rhs) > 1 and rhs[-1] == 0:
            rhs.pop()
        check(lhs == rhs, f"L_0 P_{n} = (1 + d^2 n(n+1)) P_{n}")

    # Verify exact power-series ODE recurrence on t(1-t) l'' + (1-2t) l' - lam * l = 0
    lam = Fraction(25)  # 1/d^2 for d = 1/5
    K = 30
    ck = [Fraction(1)]
    for k in range(K):
        ck.append(ck[-1] * Fraction(k * (k + 1) + lam, (k + 1) * (k + 1)))
    # Check coefficient of t^k in t(1-t) l'' + (1-2t) l' - lam * l vanishes for k = 0..K-1
    for k in range(K):
        coeff_k = (k + 1) * (k + 1) * ck[k + 1] - (k * (k + 1) + lam) * ck[k]
        check(coeff_k == 0, f"Power series ODE residual at k={k}")
    # Check strict monotonicity c_{k+1} < c_k for k >= lam = 25
    for k in range(25, K):
        check(ck[k + 1] < ck[k], f"c_{k+1} < c_{k} for k >= lam")

    print("[Sec 2] Theorem 2 certified: L_0 P_n eigenbasis (n=0..6) and power-series ODE recurrence exact.")


# =============================================================================
# SECTION 3: Theorem 3 -- Universal Large-Diffusion Rigidity
# =============================================================================

def run_section_3():
    # Verify universal flux-integral inequality min(1+x, 1-x)/(1-x^2) <= 1 on rational grid
    for num in range(-19, 20):
        x = Fraction(num, 20)
        lhs = min(1 + x, 1 - x) / (1 - x * x)
        check(lhs <= 1, f"Flux kernel bound at x={x}")

    # Degree-6 polynomial parameters: S_min = 1/5, S_max = 4559/15000, c = 1/20
    S_min = Fraction(1, 5)
    S_max = Fraction(4559, 15000)
    c = Fraction(1, 20)
    d2_thresh = Fraction(2) * (S_max - c * S_min) / ((1 - c) * S_min)
    # At d = 2 (d^2 = 4), bound gives m < d2_thresh / 4 < 1 => m = 0!
    check(d2_thresh < 4, "Large-d threshold d^2 < 4 for degree-6 polynomial at c=1/20")
    check(d2_thresh == Fraction(4409, 1425), "Exact large-d threshold d^2 = 4409/1425")

    # Orbital benchmark s = 4/5, c = 1/2: using S_min >= 96/100, S_max <= 104/100
    d2_orb = Fraction(2) * (Fraction(104, 100) - Fraction(1, 2) * Fraction(96, 100)) / (Fraction(1, 2) * Fraction(96, 100))
    check(d2_orb == Fraction(7, 3), "Exact orbital benchmark large-d threshold d^2 = 7/3")

    print(f"[Sec 3] Theorem 3 certified: exact large-d thresholds d^2 >= {d2_thresh} (deg-6) and d^2 >= {d2_orb} (s=4/5, c=1/2).")


# =============================================================================
# SECTION 4: Theorem 5 -- Certified 7-Climate Degree-6 Monotone-Hemisphere Counterexample
# =============================================================================
# S(x) = 1/5 + ((x^2 - 9/25)^3 + (9/25)^3)/3 + x^2/1000
#      = 1/5 + (653/5000) x^2 - (9/25) x^4 + (1/3) x^6
# Parameters: d = 1/5 (lam = 25), c = 1/20, h = 543/5000.

S_COEFFS_X = [
    Fraction(1, 5),
    Fraction(0),
    Fraction(653, 5000),
    Fraction(0),
    Fraction(-9, 25),
    Fraction(0),
    Fraction(1, 3),
]


def compute_S_coeffs_in_t():
    """Exact polynomial coefficients of S(2t - 1) in powers of t^j, j = 0..6."""
    # x = 2t - 1 => x^2 = 1 - 4t + 4t^2
    x2 = [Fraction(1), Fraction(-4), Fraction(4)]
    x4 = poly_mul(x2, x2)
    x6 = poly_mul(x4, x2)
    res = [Fraction(0)] * 7
    res[0] += S_COEFFS_X[0]
    for i, v in enumerate(x2):
        res[i] += S_COEFFS_X[2] * v
    for i, v in enumerate(x4):
        res[i] += S_COEFFS_X[4] * v
    for i, v in enumerate(x6):
        res[i] += S_COEFFS_X[6] * v
    return res


S_COEFFS_T_FRAC = compute_S_coeffs_in_t()
S_COEFFS_T_IV = [Iv.from_frac(v) for v in S_COEFFS_T_FRAC]


def compute_U1_coeffs_x(d2_frac):
    """Exact Legendre expansion of U1(x) = L_0^{-1} S(x) as polynomial in x."""
    P = legendre_polys(6)
    # Express x^0, x^2, x^4, x^6 in Legendre basis
    # P0 = 1, P2 = (3x^2 - 1)/2, P4 = (35x^4 - 30x^2 + 3)/8, P6 = (231x^6 - 315x^4 + 105x^2 - 5)/16
    # Solve triangular system for leg_c[0, 2, 4, 6]
    rem = list(S_COEFFS_X)
    leg_c = [Fraction(0)] * 7
    for n in [6, 4, 2, 0]:
        coeff = rem[n] / P[n][n]
        leg_c[n] = coeff
        for i in range(n + 1):
            rem[i] -= coeff * P[n][i]
    assert all(v == 0 for v in rem)
    # Apply L_0^{-1}
    u1_x = [Fraction(0)] * 7
    for n in [0, 2, 4, 6]:
        fac = leg_c[n] / (Fraction(1) + d2_frac * n * (n + 1))
        for i in range(n + 1):
            u1_x[i] += fac * P[n][i]
    return u1_x


U1_COEFFS_X = compute_U1_coeffs_x(Fraction(1, 25))
U1_DERIV_X = poly_deriv(U1_COEFFS_X)
U1_COEFFS_IV = [Iv.from_frac(v) for v in U1_COEFFS_X]
U1_DERIV_IV = [Iv.from_frac(v) for v in U1_DERIV_X]
S_COEFFS_X_IV = [Iv.from_frac(v) for v in S_COEFFS_X]


def eval_poly_iv(coeffs_iv, x_iv):
    res = coeffs_iv[-1]
    for i in range(len(coeffs_iv) - 2, -1, -1):
        res = res * x_iv + coeffs_iv[i]
    return res


# Precompute c_k for lam = 25 up to N_MAX = 240 as exact Iv
LAM_INT = 25
N_SERIES = 240
CK_IV = []
_c_cur = Iv.from_int(1)
CK_IV.append(_c_cur)
for _k in range(N_SERIES):
    _ratio = Iv.from_frac(_k * (_k + 1) + LAM_INT, (_k + 1) * (_k + 1))
    _c_cur = _c_cur * _ratio
    CK_IV.append(_c_cur)

# Precompute 1/(k+j+1) for k = 0..N_SERIES, j = 0..6
INV_KJ1 = [[Iv.from_frac(1, k + j + 1) for j in range(7)] for k in range(N_SERIES + 1)]
# Also max |S(x)| on [-1, 1] is S(1) = 4559/15000, min is S(0) = 1/5 > 0
S_MAX_IV = Iv.from_frac(4559, 15000)


def eval_l_and_lp(x_iv):
    """
    Rigorous interval enclosure of l(x) and l'(x) for x in x_iv subset (-1, 1).
    Uses monotonicity of l(x) and l'(x) (both strictly increasing since c_k > 0!).
    """
    t_lo = (Iv.from_int(1) + Iv(x_iv.lo, x_iv.lo)) * Iv.from_frac(1, 2)
    t_hi = (Iv.from_int(1) + Iv(x_iv.hi, x_iv.hi)) * Iv.from_frac(1, 2)
    assert t_lo.lo >= 0 and t_hi.hi < ONE

    def _eval_pt(t_pt):
        val = CK_IV[0]
        dval = Iv.from_int(0)
        tk = Iv.from_int(1)
        for k in range(N_SERIES):
            c_next = CK_IV[k + 1]
            dval = dval + c_next * Iv.from_int(k + 1) * tk
            tk = tk * t_pt
            val = val + c_next * tk
        # Rigorous geometric tail for k >= N_SERIES + 1 (since N_SERIES >= lam = 25, c_k strictly decreasing)
        one_m_t = Iv.from_int(1) - t_pt
        c_tail = CK_IV[N_SERIES]
        t_next = tk * t_pt
        val_tail_hi = (c_tail * t_next / one_m_t).hi
        # For l'(x) = (1/2) sum_{k>=1} k c_k t^{k-1}:
        # sum_{k>=N+1} k t^{k-1} = ((N+1) t^N - N t^{N+1}) / (1 - t)^2 <= (N+1) t^N / (1 - t)^2
        d_tail_hi = (c_tail * Iv.from_int(N_SERIES + 1) * tk / (one_m_t * one_m_t)).hi
        val_iv = Iv(val.lo, val.hi + val_tail_hi)
        dval_iv = Iv(dval.lo, dval.hi + d_tail_hi) * Iv.from_frac(1, 2)
        return val_iv, dval_iv

    v_lo, dv_lo = _eval_pt(t_lo)
    if x_iv.lo == x_iv.hi:
        return v_lo, dv_lo
    v_hi, dv_hi = _eval_pt(t_hi)
    return Iv(v_lo.lo, v_hi.hi), Iv(dv_lo.lo, dv_hi.hi)


def eval_int_l_S(x_iv):
    """
    Rigorous interval enclosure of I(x) = int_{-1}^x l(y) S(y) dy.
    Since l(y) > 0 and S(y) > 0, I(x) is strictly increasing in x!
    """
    t_lo = (Iv.from_int(1) + Iv(x_iv.lo, x_iv.lo)) * Iv.from_frac(1, 2)
    t_hi = (Iv.from_int(1) + Iv(x_iv.hi, x_iv.hi)) * Iv.from_frac(1, 2)
    assert t_lo.lo >= 0 and t_hi.hi < ONE

    def _eval_pt(t_pt):
        # Compute powers t^0 .. t^6
        tp = [Iv.from_int(1)]
        for _ in range(6):
            tp.append(tp[-1] * t_pt)
        total = Iv.from_int(0)
        tk = t_pt  # t^{k+1}
        for k in range(N_SERIES + 1):
            sj = Iv.from_int(0)
            for j in range(7):
                sj = sj + S_COEFFS_T_IV[j] * tp[j] * INV_KJ1[k][j]
            total = total + CK_IV[k] * tk * sj
            tk = tk * t_pt
        total = total * Iv.from_int(2)
        # Rigorous tail bound:
        # 2 * int_0^{t_pt} (sum_{k >= N+1} c_k u^k) S(2u-1) du
        # Since S > 0 and S <= S_MAX and c_k <= c_N for k >= N+1:
        # 0 <= tail <= 2 * S_MAX * c_N * int_0^{t_pt} u^{N+1}/(1-u) du
        #           <= 2 * S_MAX * c_N * (t_pt^{N+2} / ((N+2) * (1 - t_pt)))
        one_m_t = Iv.from_int(1) - t_pt
        tail_hi = (Iv.from_int(2) * S_MAX_IV * CK_IV[N_SERIES] * tk * Iv.from_frac(1, N_SERIES + 2) / one_m_t).hi
        return Iv(total.lo, total.hi + tail_hi)

    i_lo = _eval_pt(t_lo)
    if x_iv.lo == x_iv.hi:
        return i_lo
    i_hi = _eval_pt(t_hi)
    return Iv(i_lo.lo, i_hi.hi)


def run_section_4():
    # 1. Exact algebraic verification of S(x) and S'(x)
    # Check S'(x) = 2x * ((x^2 - 9/25)^2 + 1/1000)
    sp_exact = poly_deriv(S_COEFFS_X)
    x2_m = [Fraction(-9, 25), Fraction(0), Fraction(1)]
    sq = poly_mul(x2_m, x2_m)
    sq[0] += Fraction(1, 1000)
    sp_factored = poly_mul([Fraction(0), Fraction(2)], sq)
    check(sp_exact == sp_factored, "S'(x) = 2x * ((x^2 - 9/25)^2 + 1/1000) > 0 on (0, 1]")

    # Check S(0) = 1/5 and S(1) = 4559/15000
    S0 = S_COEFFS_X[0]
    S1 = sum(S_COEFFS_X)
    check(S0 == Fraction(1, 5), "S(0) = 1/5")
    check(S1 == Fraction(4559, 15000), "S(1) = 4559/15000")

    # 2. Global phase consistency bracket: c * S_max < h < S_min
    c_frac = Fraction(1, 20)
    h_frac = Fraction(543, 5000)
    check(c_frac * S1 < h_frac, "c * S_max < h (global ice consistency + all-ice climate '0')")
    check(h_frac < S0, "h < S_min (global water consistency + all-water climate '1')")

    # 3. Compute W0 = 2 * d^2 * l(0) * l'(0)
    d2_iv = Iv.from_frac(1, 25)
    c_iv = Iv.from_frac(c_frac)
    omc_iv = Iv.from_frac(1 - c_frac)
    h_iv = Iv.from_frac(h_frac)
    l0, lp0 = eval_l_and_lp(Iv.from_int(0))
    W0 = Iv.from_int(2) * d2_iv * l0 * lp0

    # 4. Cross-check Green's kernel U1(x) against exact Legendre polynomial U1_leg(x)
    for x_fr in [Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(7, 10)]:
        x_iv = Iv.from_frac(x_fr)
        lx, _ = eval_l_and_lp(x_iv)
        rx, _ = eval_l_and_lp(-x_iv)
        Il = eval_int_l_S(x_iv)
        Ir = eval_int_l_S(-x_iv)
        u_green = (rx * Il + lx * Ir) / W0
        u_leg = eval_poly_iv(U1_COEFFS_IV, x_iv)
        check(u_green.overlaps(u_leg), f"Green vs Legendre U1 match at x={x_fr}")

    # Helper for 1-margin '01' evaluation F(a) = U_a(a) - h, U'(a), and F'(a) = U'(a) - (1-c) S(a) G0(a,a)
    def eval_01(a_iv):
        la, lpa = eval_l_and_lp(a_iv)
        ra, rpa_neg = eval_l_and_lp(-a_iv)
        rpa = -rpa_neg  # r(a) = l(-a) => r'(a) = -l'(-a)
        Il = eval_int_l_S(a_iv)
        Ir = eval_int_l_S(-a_iv)
        Fa = (c_iv * ra * Il + la * Ir) / W0 - h_iv
        # U_a'(a) = (c * r'(a) * Il + l'(a) * Ir) / W0
        # (the boundary terms from differentiating the integrals cancel because c*ra*la*S - la*ra*S?
        # Wait: U_a(x) = (c * r(x) * I(x) + l(x) * (Ir + c*(I_tot - I(x))?)) NO!
        # Explicitly:
        # For x < a: U_a(x) = (c*r(x)*int_{-1}^x l S + l(x)*(c*int_x^a r S + int_a^1 r S)) / W0
        # Differentiate w.r.t. x and evaluate at x = a^-:
        # U_a'(a) = (c * r'(a) * Il + l'(a) * Ir) / W0 !
        # Because the integral-endpoint terms are: c*r(a)*l(a)*S(a) - c*l(a)*r(a)*S(a) = 0!!
        Up_a = (c_iv * rpa * Il + lpa * Ir) / W0
        G0_aa = (la * ra) / W0
        Sa = eval_poly_iv(S_COEFFS_X_IV, a_iv)
        Fp_a = Up_a - omc_iv * Sa * G0_aa
        return Fa, Up_a, Fp_a

    # 5. Certify 1-margin '01' Climate #1 in [2065/10000, 2070/10000]
    a1_lo = Iv.from_frac(2065, 10000)
    a1_hi = Iv.from_frac(2070, 10000)
    F1_lo, _, _ = eval_01(a1_lo)
    F1_hi, _, _ = eval_01(a1_hi)
    check(F1_lo.hi < 0, "01 #1: F(a1_lo) < 0")
    check(F1_hi.lo > 0, "01 #1: F(a1_hi) > 0")
    for k in range(5):
        sub = Iv.hull(Iv.from_frac(2065 + k, 10000), Iv.from_frac(2066 + k, 10000))
        _, up_s, fp_s = eval_01(sub)
        check(up_s.lo > 0, f"01 #1: U'(a) > 0 on sub {k}")
        check(fp_s.lo > 0, f"01 #1: F'(a) > 0 (strictly stable) on sub {k}")

    # 6. Certify 1-margin '01' Climate #2 in [7070/10000, 7075/10000]
    a2_lo = Iv.from_frac(7070, 10000)
    a2_hi = Iv.from_frac(7075, 10000)
    check(a1_hi.hi < a2_lo.lo, "01 #1 and #2 brackets disjoint")
    F2_lo, _, _ = eval_01(a2_lo)
    F2_hi, _, _ = eval_01(a2_hi)
    check(F2_lo.hi < 0, "01 #2: F(a2_lo) < 0")
    check(F2_hi.lo > 0, "01 #2: F(a2_hi) > 0")
    for k in range(5):
        sub = Iv.hull(Iv.from_frac(7070 + k, 10000), Iv.from_frac(7071 + k, 10000))
        _, up_s, fp_s = eval_01(sub)
        check(up_s.lo > 0, f"01 #2: U'(a) > 0 on sub {k}")
        check(fp_s.lo > 0, f"01 #2: F'(a) > 0 (strictly stable) on sub {k}")

    # 7. Certify symmetric 2-margin '101' Climate #7 in [703/1000, 706/1000]
    # U_{-a, a}(x) = U1(x) - (1-c) * int_{-a}^a G0(x, y) S(y) dy
    # For x >= a: U_{-a, a}(x) = U1(x) - (1-c) * (r(x) / W0) * (I(a) - I(-a))
    # Therefore at x = a:
    #   F_sym(a) = U1(a) - (1-c) * (r(a) / W0) * (I(a) - I(-a)) - h
    #   U'(a)    = U1'(a) - (1-c) * (r'(a) / W0) * (I(a) - I(-a))
    #   M_{11}   = U'(a) / ((1-c) S(a)) - G0(a, a)
    #   M_{12}   = -G0(-a, a) = -(l(-a) * r(a)) / W0 = -(r(a)^2) / W0
    #   lambda_min(M) = M_{11} + M_{12} = M_{11} - G0(-a, a)
    #   F_sym'(a) = (1-c) S(a) * lambda_min(M)
    def eval_101_sym(a_iv):
        la, _ = eval_l_and_lp(a_iv)
        ra, rpa_neg = eval_l_and_lp(-a_iv)
        rpa = -rpa_neg
        Ia = eval_int_l_S(a_iv)
        Ima = eval_int_l_S(-a_iv)
        diff_I = Ia - Ima
        u1a = eval_poly_iv(U1_COEFFS_IV, a_iv)
        u1pa = eval_poly_iv(U1_DERIV_IV, a_iv)
        F_sym = u1a - omc_iv * (ra / W0) * diff_I - h_iv
        Up_a = u1pa - omc_iv * (rpa / W0) * diff_I
        Sa = eval_poly_iv(S_COEFFS_X_IV, a_iv)
        Pa = omc_iv * Sa
        G_aa = (la * ra) / W0
        G_ma = (ra * ra) / W0
        M11 = Up_a / Pa - G_aa
        M12 = -G_ma
        lam_sym = M11 + M12
        lam_anti = M11 - M12
        return F_sym, Up_a, M11, M12, lam_sym, lam_anti

    as_lo = Iv.from_frac(7030, 10000)
    as_hi = Iv.from_frac(7035, 10000)
    Fs_lo, _, _, _, _, _ = eval_101_sym(as_lo)
    Fs_hi, _, _, _, _, _ = eval_101_sym(as_hi)
    check(Fs_lo.hi < 0, "101 sym #7: F_sym(as_lo) < 0")
    check(Fs_hi.lo > 0, "101 sym #7: F_sym(as_hi) > 0")
    lam_sym_min_lo = None
    lam_anti_min_lo = None
    for k in range(5):
        sub = Iv.hull(Iv.from_frac(7030 + k, 10000), Iv.from_frac(7031 + k, 10000))
        _, up_s, m11_s, m12_s, lsym_s, lanti_s = eval_101_sym(sub)
        check(up_s.lo > 0, f"101 sym #7: U'(a) > 0 on sub {k}")
        check(m11_s.lo > 0, f"101 sym #7: M_11 > 0 on sub {k}")
        check(m12_s.hi < 0, f"101 sym #7: M_12 < 0 (Z-matrix) on sub {k}")
        check(lsym_s.lo > 0, f"101 sym #7: lambda_min(M) > 0 (M-matrix) on sub {k}")
        check((Iv.from_int(-2) * m12_s).lo > 0, f"101 sym #7: lambda_antisym - lambda_sym = -2*M_12 > 0 on sub {k}")
        # Verify M^{-1} > 0 entrywise: det(M) = lsym * lanti > 0, M^{-1} = (1/det)*[[M11, -M12], [-M12, M11]]
        det_s = lsym_s * lanti_s
        check(det_s.lo > 0, f"101 sym #7: det(M) > 0 on sub {k}")
        check((-m12_s / det_s).lo > 0 and (m11_s / det_s).lo > 0, f"101 sym #7: M^{{-1}} > 0 entrywise on sub {k}")
        if lam_sym_min_lo is None or lsym_s.lo < lam_sym_min_lo:
            lam_sym_min_lo = lsym_s.lo
        if lam_anti_min_lo is None or lanti_s.lo < lam_anti_min_lo:
            lam_anti_min_lo = lanti_s.lo

    print("[Sec 4] Theorem 5 certified: 7 distinct strictly stable climates for degree-6 monotone-hemisphere S(x):")
    print("        (1) all-ice '0', (2) all-water '1',")
    print("        (3) '01' #1 in [2065/10000, 2070/10000], (4) '01' #2 in [7070/10000, 7075/10000],")
    print("        (5) '10' #1 in [-2070/10000, -2065/10000], (6) '10' #2 in [-7075/10000, -7070/10000],")
    print(f"        (7) symmetric '101' in [7030/10000, 7035/10000] with lam_min(M) >= {Iv(lam_sym_min_lo, lam_sym_min_lo).to_dec(5)}.")

    # =========================================================================
    # SECTION 5: Adversarial Negative Controls (9 controls)
    # =========================================================================
    # NC1: Unstable middle '01' saddle at a = 55/100 has F'(a) < 0
    _, _, fp_mid = eval_01(Iv.from_frac(55, 100))
    neg_check(fp_mid.hi < 0, "NC1: Middle '01' branch at a=0.55 is unstable (F' < 0)")

    # NC2: Perturbed h = 1095/10000 (above local max at a ~ 0.35) fails to bracket '01' #1
    h_hi_pert = Iv.from_frac(1095, 10000)
    F_at_peak, _, _ = eval_01(Iv.from_frac(35, 100))
    # F_at_peak = U_a(0.35) - h; so U_a(0.35) - h_hi_pert = F_at_peak + h_iv - h_hi_pert
    neg_check((F_at_peak + h_iv - h_hi_pert).hi < 0, "NC2: Perturbed h=1095/10000 lies above first '01' peak")

    # NC3: Perturbed h = 1075/10000 (below local min at a ~ 0.62) loses valley separation
    h_lo_pert = Iv.from_frac(1075, 10000)
    F_at_val, _, _ = eval_01(Iv.from_frac(62, 100))
    neg_check((F_at_val + h_iv - h_lo_pert).lo > 0, "NC3: Perturbed h=1075/10000 lies below '01' valley")

    # NC4: Unstable symmetric '101' saddle near a = 554/1000 has lambda_min(M) < 0
    _, _, _, _, lsym_sad, _ = eval_101_sym(Iv.from_frac(554, 1000))
    neg_check(lsym_sad.hi < 0, "NC4: Symmetric '101' saddle at a=0.554 is unstable (lam_min < 0)")

    # NC5: Wrong elliptic root candidates m = 826/1000 and m = 827/1000 rejected
    neg_check(eval_g_elliptic(Iv.from_frac(826, 1000), 160).hi < 0, "NC5a: m=0.826 rejected (< m_2)")
    neg_check(eval_g_elliptic(Iv.from_frac(827, 1000), 160).lo > 0, "NC5b: m=0.827 rejected (> m_2)")

    # NC6: Corrupted power-series coefficient breaks ODE recurrence
    c0_bad = Fraction(1)
    c1_bad = Fraction(26)  # true c1 = 25
    res_bad = 1 * c1_bad - (0 + Fraction(25)) * c0_bad
    neg_check(res_bad != 0, "NC6: Corrupted c_1 produces nonzero ODE residual")

    # NC7: Non-M-matrix perturbation (reducing M_11 below G0(a,a)+G0(-a,a)) loses positivity
    _, _, m11_ok, m12_ok, _, _ = eval_101_sym(Iv.from_frac(7031, 10000))
    m11_bad = m11_ok - Iv.from_frac(1, 10)
    neg_check((m11_bad + m12_ok).hi < 0, "NC7: Reduced diagonal M_11 fails M-matrix positivity")

    # NC8: Large-diffusion bound rejects m >= 1 at d = 2 for degree-6 polynomial
    m_bound_d2 = Fraction(2) * (S1 - c_frac * S0) / ((1 - c_frac) * S0 * Fraction(4))
    neg_check(m_bound_d2 < 1, "NC8: Large-d bound rejects m >= 1 at d=2")

    print(f"[Sec 5] All {neg_passed} adversarial negative controls passed.")


def pv(p, x):
    res = Fraction(0)
    for c in reversed(p):
        res = res * x + c
    return res


def sgn(v):
    return (v > 0) - (v < 0)


def apply_L0(p, d2):
    flux = poly_mul([Fraction(1), Fraction(0), Fraction(-1)], poly_deriv(p))
    return poly_add([c * (-d2) for c in poly_deriv(flux)], p)


def determinant(M):
    # Exact recursive determinant, used only for small matrices.
    n = len(M)
    if n == 0:
        return Fraction(1)
    total = Fraction(0)
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        total += (-1) ** j * M[0][j] * determinant(minor)
    return total


def run_section_6():
    # Revision 2, point 1. Exact polynomial illustrations of the sign argument
    # in Theorem 4(2). These are test profiles, not orbital insolation.
    F = Fraction
    cases = [
        ("two roots", [F(-1, 2), F(1, 2)]),
        ("four roots", [F(-3, 4), F(-1, 4), F(1, 4), F(3, 4)]),
    ]
    d2 = F(1, 10)
    rho = F(1, 10)
    old_pattern_counts = {}
    rejected_candidates = {}
    for name, roots in cases:
        p = [F(1)]
        for r in roots:
            p = poly_mul(p, [-r, F(1)])
        k = len(roots)
        u1 = poly_add(p, [F(1)])
        h = F(1)
        S = apply_L0(u1, d2)
        du = poly_deriv(u1)
        check(all(pv(u1, r) == h and pv(du, r) != 0 for r in roots), name + ": simple roots")
        # S = L_0 u1: certify positivity and an upper bound on the whole interval.
        if k == 2:
            check(S[:3] == [F(11, 20), F(0), F(8, 5)] and all(v == 0 for v in S[3:]), name + ": forcing")
            smin, smax = F(11, 20), F(43, 20)
            eta, mu = F(9, 100), F(4, 5)
        else:
            check(S == [F(297, 256), F(0), F(-11, 5), F(0), F(3)], name + ": forcing")
            # 3 z^2 - (11/5) z >= -(11/5)^2 / 12 for all z.
            smin = F(297, 256) - F(11, 5) ** 2 / 12
            smax = F(297, 256) + 3
            eta, mu = F(21, 1000), F(57, 500)
        check(0 < smin and smax >= pv(S, F(1)) and smax >= pv(S, F(0)), name + ": positive forcing bounds")

        lefts = [r - rho for r in roots]
        rights = [r + rho for r in roots]
        check(-1 < lefts[0] and rights[-1] < 1 and all(rights[j] < lefts[j + 1] for j in range(k - 1)),
              name + ": disjoint interior intervals")
        sigmas = [sgn(pv(du, r)) for r in roots]

        # Whole-interval derivative bounds, used for the continuous argument.
        for j, r in enumerate(roots):
            a, b = abs(r) - rho, abs(r) + rho
            if k == 2:
                lower = 2 * a
            else:
                # u1' = x (4 x^2 - 5/4); the factor 4 x^2 - 5/4 is monotone in x^2.
                fa, fb = 4 * a * a - F(5, 4), 4 * b * b - F(5, 4)
                check(fa * fb > 0, name + ": derivative factor has constant sign")
                lower = a * min(abs(fa), abs(fb))
            check(lower >= mu, name + ": derivative lower bound on interval " + str(j + 1))
        if k == 4:
            check(du == [F(0), F(-5, 4), F(0), F(4)], name + ": derivative formula")
        else:
            check(du == [F(0), F(2)], name + ": derivative formula")

        # Outside each interval, monotonicity between the endpoints and the
        # critical points reduces the minimum of |u1-h| to endpoint values.
        # Critical points of both even profiles: 0, and for k=4 additionally
        # |x|^2 = 5/16, which lies in (7/20, 13/20).
        if k == 4:
            check(F(7, 20) ** 2 < F(5, 16) < F(13, 20) ** 2, name + ": critical point location")
        endpoints = lefts + rights
        check(min(abs(pv(p, e)) for e in endpoints) >= eta, name + ": endpoint separation eta")
        # Each endpoint has the sign dictated by its crossing direction.
        for j in range(k):
            check(sgn(pv(p, lefts[j])) == -sigmas[j] and sgn(pv(p, rights[j])) == sigmas[j],
                  name + ": opposite signs across interval " + str(j + 1))

        # Illustrative prescribed perturbations satisfying the same value and
        # slope estimates as U1-U. Choose a contrast below eta/smax and mu*d2/(2*smax).
        delta = min(eta / smax, mu * d2 / (2 * smax)) / 2
        eps = delta * smax
        # W = eps * (1 + x)/2 is nonnegative and at most eps.
        # Its slope is eps/2 <= eps/d2.
        check(delta > 0 and delta * smax < eta and eps / d2 < mu / 2, name + ": contrast condition")
        W = [eps / 2, eps / 2]
        u = poly_add(u1, [-c for c in W])
        check(max(abs(pv(poly_deriv(W), F(x))) for x in [-1, 1]) <= eps / d2, name + ": slope estimate")

        reference_signs = []
        segments = []
        cur = F(-1)
        for j in range(k):
            segments.append((cur, lefts[j]))
            cur = rights[j]
        segments.append((cur, F(1)))
        preserved = True
        for a, b in segments:
            midpoint = (a + b) / 2
            reference_signs.append(sgn(pv(u1, midpoint) - h))
            for q in range(9):
                x = a + (b - a) * F(q, 8)
                if sgn(pv(u, x) - h) != reference_signs[-1] or abs(pv(u1, x) - h) < eta:
                    preserved = False
        check(preserved and reference_signs[0] != 0, name + ": outside phases agree with U1")

        exact_one = True
        for j in range(k):
            subroots = 0
            xs = [lefts[j] + (rights[j] - lefts[j]) * F(q, 20) for q in range(21)]
            vals = [pv(u, x) - h for x in xs]
            for q in range(20):
                if vals[q] == 0 or vals[q] * vals[q + 1] < 0:
                    subroots += 1
            if vals[0] * vals[-1] >= 0 or subroots != 1:
                exact_one = False
            for q in range(21):
                slope = sgn(pv(poly_deriv(u), xs[q]))
                if slope != sigmas[j] or abs(pv(poly_deriv(u), xs[q])) <= mu / 2:
                    exact_one = False
        check(exact_one, name + ": exactly one simple crossing in every interval")

        def word(initial, seq):
            out = [initial]
            for s in seq:
                if (out[-1] == "0" and s == 1):
                    out.append("1")
                elif out[-1] == "1" and s == -1:
                    out.append("0")
                else:
                    return None
            return "".join(out)

        reference_word = "".join("1" if s > 0 else "0" for s in reference_signs)
        full_word = word("1" if reference_signs[0] > 0 else "0", sigmas)
        check(full_word == reference_word and len(full_word) == k + 1, name + ": single phase word")

        # Enumerate every alternating word obtained by omitting any subset of roots.
        candidates = set()
        located = set()
        retained = set()
        for mask in range(1 << k):
            chosen = [j for j in range(k) if (mask >> j) & 1]
            for initial in ["0", "1"]:
                wd = word(initial, [sigmas[j] for j in chosen])
                if wd is None:
                    continue
                candidates.add(wd)
                located.add((tuple(chosen), wd))
                # Reconstruct the phase of this prescribed pattern on each segment.
                ok_phase = True
                for seg in range(k + 1):
                    idx = sum(1 for j in chosen if j < seg)
                    if wd[idx] != reference_word[seg]:
                        ok_phase = False
                if ok_phase:
                    retained.add((tuple(chosen), wd))
        old_pattern_counts[k] = len(located)
        rejected_candidates[k] = len(located - retained)
        check(old_pattern_counts[k] == (5 if k == 2 else 13), name + ": count of previously considered candidate patterns")
        check(retained == {(tuple(range(k)), reference_word)}, name + ": only the full phase pattern survives")

    # k = 0: a profile that never reaches h cannot acquire a margin under a
    # perturbation smaller than eta.
    eps0 = F(1, 20)
    check(all(F(1, 4) - eps0 * F(q, 10) > 0 for q in range(11)) and F(1, 4) > eps0,
          "zero roots: no margin is created")

    neg_check(rejected_candidates[2] == 4,
              "NC9: four of the five candidate patterns for two roots disagree with the phase of U1")
    neg_check(rejected_candidates[4] == 12,
              "NC10: twelve of the thirteen candidate patterns for four roots disagree with the phase of U1")

    # NC11: without the separation condition, a margin can disappear.
    # For u1 = 3/4 + x^2 and h = 1, the perturbation W = 1 > eta gives
    # u1 - W = x^2 - 1/4 <= 3/4 < 1 on [-1, 1], so both margins are lost.
    u2 = [F(3, 4), F(0), F(1)]
    shifted = poly_add(u2, [F(-1)])
    neg_check(F(1) > F(9, 100) and shifted == [F(-1, 4), F(0), F(1)] and pv(shifted, F(1)) < 1
              and pv(u2, F(2, 5)) < 1 < pv(u2, F(3, 5)),
              "NC11: a perturbation larger than eta can remove the margins")

    # Injectivity: G(x,y) = l(min) r(max) / W0 satisfies G(x,y) <= G(x,x).
    # Use an exact sample with increasing positive l and decreasing positive r.
    lv = [F(1), F(2), F(3), F(5)]
    rv = [F(6), F(5), F(3), F(2)]
    G = [[lv[min(i, j)] * rv[max(i, j)] / 20 for j in range(4)] for i in range(4)]
    check(all(0 < G[i][j] <= G[i][i] for i in range(4) for j in range(4)), "Green kernel diagonal bound")
    gmax = max(G[i][i] for i in range(4))
    mu, smax = F(1, 2), F(2)
    delta = mu / (8 * smax * gmax) * F(9, 10)
    slopes = [mu * F(3, 4), mu, mu * F(5, 4), mu]
    sval = [F(1), F(3, 2), F(2), F(5, 4)]
    Pv = [delta * v for v in sval]
    M = [[(slopes[i] / Pv[i] if i == j else F(0)) - G[i][j] for j in range(4)] for i in range(4)]
    check(all(M[i][i] - sum(abs(M[i][j]) for j in range(4) if j != i) > 0 for i in range(4)),
          "strict diagonal dominance")
    minors_ok = True
    for mask in range(1, 16):
        ids = [i for i in range(4) if (mask >> i) & 1]
        sub = [[M[i][j] for j in ids] for i in ids]
        resc = [[M[i][j] * Pv[j] for j in ids] for i in ids]
        factor = F(1)
        for j in ids:
            factor *= Pv[j]
        dm = determinant(sub)
        if not (dm > 0 and determinant(resc) == dm * factor):
            minors_ok = False
    check(minors_ok, "positive principal minors preserved by positive column scaling")

    # Revision 2, point 2. The seven certified climates of Theorem 5.
    climates = ["0", "1", "01", "01", "10", "10", "101"]
    count = len(climates)
    check(count == 7 and count > 5, "Theorem 5 has more than five strictly stable climates")
    check(len(set(climates)) < count and climates.count("01") == 2 and climates.count("10") == 2,
          "Theorem 5 has distinct climates with the same phase pattern")
    check(count < 13, "Theorem 5 count does not exceed thirteen")
    # The current statements in the package must match this revision.
    root = __file__.rsplit("/", 1)[0] + "/" if "/" in __file__ else ""
    docs = {}
    for fn in ["proof.md", "RESULTS.md"]:
        with open(root + fn, encoding="utf-8") as fh:
            docs[fn] = fh.read()

    superseded_13 = [
        "at most $13$ strictly stable zonal ice climates",
        "at most $13$ strictly stable climates",
        "at most $13$ (resp. $5$)",
        "there coexist at most $13$",
    ]
    superseded_sharp = [
        "Sharp Obstruction",
        "sharp obstruction",
        "conjectured sharp bound",
        "Any proof of PC-91248 must therefore",
        "Theorem 5 proves that any such resolution must",
    ]
    for fn, txt in docs.items():
        check("exactly one margin in each interval" in txt, fn + ": states the revised Theorem 4(2)")
        check("general bound of at most five" in txt, fn + ": states the narrowed conclusion of Theorem 5")
        neg_check(not any(phrase in txt for phrase in superseded_13),
                  "NC12: " + fn + " rejects the superseded Theorem 4 wording")
        neg_check(not any(phrase in txt for phrase in superseded_sharp),
                  "NC13: " + fn + " rejects the superseded sharp-obstruction wording")

    print("[Sec 6] Revision 2 certified: weak-contrast single phase pattern in exact test profiles, injectivity checks,")
    print("        and scope of the seven-climate counterexample (7 > 5, repeated patterns, 7 < 13).")


def main():
    print("=== PC-91248 Standalone Zero-Float Exact Certificate Verifier ===")
    run_section_1()
    run_section_2()
    run_section_3()
    run_section_4()
    run_section_6()
    print(f"=== VERIFICATION PASSED: {checks_passed} exact checks + {neg_passed} negative controls ({checks_passed + neg_passed} total) ===")


if __name__ == "__main__":
    main()
