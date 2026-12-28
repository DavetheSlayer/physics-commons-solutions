#!/usr/bin/env python3
"""
Standalone exact/interval certificate verifier for Physics Commons PC-91215:
  Does half-period sign reversal cost any optimal growth in the oscillating
  Ponomarenko dynamo layer?

Verifies four main results using ONLY the Python standard library (zero
external dependencies, zero floating-point trust in certified bounds):
  1. Theorem 1: Explicit short-period equality M(T) = H(T) and uniqueness
     up to translation for all 0 < T <= T_*, using exact Dirichlet simplex
     bounds c_k = sqrt(3 * 2^k / ((3k)! * k!)) and outward-rounded dyadic
     interval arithmetic.
  2. Theorem 3 (Lower bound): 2*sigma >= 223/400 = 0.5575 via a degree-5
     Hamilton-Jacobi subsolution on u^2 + v^2 + 2*w^2 = 2, u >= 0, verified
     in 100% exact Python Fraction arithmetic (193 polynomial identities +
     exact rational LDL^T positive definiteness of two 30x30 Gram matrices).
  3. Theorem 3 (Upper bound): 2*sigma <= 1411/2500 = 0.5644 via an explicit
     64-segment rational transition profile on [-4, 4], certified in outward-
     rounded dyadic interval arithmetic.
  4. Theorem 4 (Finite-T undershoot): At T = 8, an explicit 128-cell rational
     half-period antisymmetric, quarter-period palindromic waveform achieves
     8/sqrt(2) - L(q_8) < 0.5571 < 0.5575 <= 2*sigma, proving strictly that
     H(8) > 8/sqrt(2) - 2*sigma (non-monotonicity of the optimal deficit).

Includes six adversarial negative controls and fails closed (exit code 2)
when run with assertions disabled (-O).
"""

import math
import sys
import time
from fractions import Fraction


# =============================================================================
# 1. Pure-stdlib outward-rounded dyadic interval arithmetic (no float trust)
# =============================================================================

PREC = 120  # binary fractional bits (~36 decimal digits)
SCALE = 1 << PREC


def _floor_div(a, b):
    return a // b


def _ceil_div(a, b):
    return -((-a) // b)


class Iv:
    """Closed interval [lo / 2^PREC, hi / 2^PREC] with exact Python ints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi, f"Invalid interval: {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n):
        v = n << PREC
        return cls(v, v)

    @classmethod
    def from_frac(cls, num, den=1):
        if den < 0:
            num, den = -num, -den
        s = num << PREC
        return cls(_floor_div(s, den), _ceil_div(s, den))

    def to_float_pair(self):
        return (self.lo / SCALE, self.hi / SCALE)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __add__(self, o):
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        p1 = self.lo * o.lo
        p2 = self.lo * o.hi
        p3 = self.hi * o.lo
        p4 = self.hi * o.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return Iv(mn >> PREC, _ceil_div(mx, SCALE))

    def __truediv__(self, o):
        assert o.lo > 0 or o.hi < 0, "Division by interval containing zero"
        inv_lo = _floor_div(SCALE * SCALE, o.hi)
        inv_hi = _ceil_div(SCALE * SCALE, o.lo)
        return self * Iv(inv_lo, inv_hi)

    def sqr(self):
        if self.lo >= 0:
            return Iv((self.lo * self.lo) >> PREC, _ceil_div(self.hi * self.hi, SCALE))
        if self.hi <= 0:
            return Iv((self.hi * self.hi) >> PREC, _ceil_div(self.lo * self.lo, SCALE))
        mx = max(-self.lo, self.hi)
        return Iv(0, _ceil_div(mx * mx, SCALE))


def iv_sqrt(x):
    assert x.lo >= 0, "sqrt of negative interval"
    lo_s = math.isqrt(x.lo << PREC)
    hi_arg = x.hi << PREC
    hi_s = math.isqrt(hi_arg)
    if hi_s * hi_s < hi_arg:
        hi_s += 1
    return Iv(lo_s, hi_s)


def iv_exp_small(x):
    """Certified exp(x) for |x| <= 1 using Taylor series of order N = 40."""
    assert -SCALE <= x.lo and x.hi <= SCALE
    N = 40
    # exp(x) = sum_{k=0}^N x^k / k! + R, |R| <= e * |x|^{N+1} / (N+1)! <= 3 / (N+1)!
    term = Iv.from_int(1)
    acc = term
    for k in range(1, N + 1):
        term = (term * x) / Iv.from_int(k)
        acc = acc + term
    rem = Iv.from_frac(3, math.factorial(N + 1))
    return Iv(acc.lo - rem.hi, acc.hi + rem.hi)


def iv_exp(x):
    """Certified exp(x) for arbitrary real interval x via argument halving."""
    mx = max(abs(x.lo), abs(x.hi))
    m = 0
    while (mx >> m) > (SCALE >> 1):
        m += 1
    xs = Iv(x.lo >> m, _ceil_div(x.hi, 1 << m))
    r = iv_exp_small(xs)
    for _ in range(m):
        r = r.sqr()
    return r


def iv_cosh_sinh(x):
    ep = iv_exp(x)
    em = iv_exp(-x)
    half = Iv.from_frac(1, 2)
    return (ep + em) * half, (ep - em) * half


def iv_cos_sin_small(x):
    """Certified cos(x), sin(x) for |x| <= 1 using Taylor series of order 38."""
    assert -SCALE <= x.lo and x.hi <= SCALE
    x2 = x.sqr()
    c_acc = Iv.from_int(1)
    c_term = Iv.from_int(1)
    for k in range(1, 20):
        c_term = -(c_term * x2) / Iv.from_int((2 * k - 1) * (2 * k))
        c_acc = c_acc + c_term
    rem_c = Iv.from_frac(1, math.factorial(40))
    c_iv = Iv(c_acc.lo - rem_c.hi, c_acc.hi + rem_c.hi)

    s_acc = x
    s_term = x
    for k in range(1, 20):
        s_term = -(s_term * x2) / Iv.from_int((2 * k) * (2 * k + 1))
        s_acc = s_acc + s_term
    rem_s = Iv.from_frac(1, math.factorial(41))
    s_iv = Iv(s_acc.lo - rem_s.hi, s_acc.hi + rem_s.hi)
    return c_iv, s_iv


def iv_cos_sin(x):
    """Certified cos(x), sin(x) for arbitrary real interval x via angle halving."""
    mx = max(abs(x.lo), abs(x.hi))
    m = 0
    while (mx >> m) > (SCALE >> 1):
        m += 1
    xs = Iv(x.lo >> m, _ceil_div(x.hi, 1 << m))
    c, s = iv_cos_sin_small(xs)
    two = Iv.from_int(2)
    for _ in range(m):
        c_new = c.sqr() - s.sqr()
        s_new = two * s * c
        c = Iv(max(-SCALE, c_new.lo), min(SCALE, c_new.hi))
        s = Iv(max(-SCALE, s_new.lo), min(SCALE, s_new.hi))
    return c, s


def iv_log_point(x_iv):
    """Certified log(x) for x_iv > 0 using range reduction to [1, 2)
    and atanh series log((1+u)/(1-u)) = 2 * sum_{k>=0} u^{2k+1}/(2k+1)."""
    assert x_iv.lo > 0

    def _log_near_one(z):
        one = Iv.from_int(1)
        u = (z - one) / (z + one)
        u2 = u.sqr()
        acc = u
        pwr = u
        N = 45
        for k in range(1, N + 1):
            pwr = pwr * u2
            acc = acc + pwr / Iv.from_int(2 * k + 1)
        rem = Iv.from_frac(9, 8 * (2 * N + 3) * (3 ** (2 * N + 3)))
        return Iv.from_int(2) * Iv(acc.lo - rem.hi, acc.hi + rem.hi)

    ln2 = _log_near_one(Iv.from_int(2))

    def _log_scalar(val_int):
        k = val_int.bit_length() - 1 - PREC
        if k >= 0:
            z = Iv(val_int >> k, _ceil_div(val_int, 1 << k))
        else:
            z = Iv(val_int << (-k), val_int << (-k))
        return _log_near_one(z) + Iv.from_int(k) * ln2

    l_lo = _log_scalar(x_iv.lo)
    l_hi = _log_scalar(x_iv.hi)
    return Iv(l_lo.lo, l_hi.hi)


def iv_pi():
    """Certified pi via Machin formula pi = 16*atan(1/5) - 4*atan(1/239)."""
    def _atan_inv(m, terms):
        acc = Iv.from_int(0)
        for k in range(terms):
            t = Iv.from_frac(1, (2 * k + 1) * (m ** (2 * k + 1)))
            acc = acc + t if k % 2 == 0 else acc - t
        rem = Iv.from_frac(1, (2 * terms + 1) * (m ** (2 * terms + 1)))
        return Iv(acc.lo - rem.hi, acc.hi + rem.hi)
    return Iv.from_int(16) * _atan_inv(5, 30) - Iv.from_int(4) * _atan_inv(239, 12)


class CIv:
    """Complex interval re + i*im."""
    __slots__ = ("re", "im")

    def __init__(self, re, im):
        self.re = re
        self.im = im

    def __add__(self, o):
        return CIv(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return CIv(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        return CIv(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def conj(self):
        return CIv(self.re, -self.im)

    def abs2(self):
        return self.re.sqr() + self.im.sqr()


def seg_matrix_civ(b_num, b_den, h_iv):
    """Exact certified 2x2 transfer matrix S(b, h) for u'' = i*b*u on length h."""
    if b_num == 0:
        one = CIv(Iv.from_int(1), Iv.from_int(0))
        zero = CIv(Iv.from_int(0), Iv.from_int(0))
        return ((one, CIv(h_iv, Iv.from_int(0))), (zero, one))
    sgn = 1 if b_num > 0 else -1
    b_abs = Iv.from_frac(abs(b_num), b_den)
    s = iv_sqrt(b_abs * Iv.from_frac(1, 2))
    sh = s * h_iv
    ch_sh, sh_sh = iv_cosh_sinh(sh)
    co_sh, si_sh = iv_cos_sin(sh)
    c_val = CIv(ch_sh * co_sh, Iv.from_int(sgn) * sh_sh * si_sh)
    s_val = CIv(sh_sh * co_sh, Iv.from_int(sgn) * ch_sh * si_sh)
    z_val = CIv(s, Iv.from_int(sgn) * s)
    inv_2s = Iv.from_int(1) / (Iv.from_int(2) * s)
    z_inv = CIv(inv_2s, Iv.from_int(-sgn) * inv_2s)
    return ((c_val, s_val * z_inv), (z_val * s_val, c_val))


def mat2_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat2_vec(A, v):
    return (A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1])


# =============================================================================
# 2. Theorem 1: Explicit short-period equality M(T) = H(T) for 0 < T <= T_*
# =============================================================================

def verify_theorem1(T_num, T_den, rho_num=11, rho_den=50):
    """
    Certify Step 1 (localization to ||v||_2 <= rho) and Step 2 (strict concavity
    F''(p(v)) < 0 on ||v||_2 <= rho) uniformly for ALL 0 < T <= T_num/T_den.
    Here delta = T^2, z_R = 1 + (delta^2/2)*(A + E_R), z_I = (delta^2/2)*E_I,
    u = (z_R^2 + z_I^2 - 1)/delta^2 = S + (delta^2/4)*(S^2 + E_I^2),
    F = sinh^2(L)/delta^2 = (u + sqrt(u^2 + E_I^2)) / 2.
    """
    pi_iv = iv_pi()
    d = Iv.from_frac(T_num * T_num, T_den * T_den)
    rho = Iv.from_frac(rho_num, rho_den)

    lam1 = Iv.from_int(1) / (Iv.from_int(4) * pi_iv.sqr())
    lam2 = Iv.from_int(1) / (Iv.from_int(16) * pi_iv.sqr())
    gap = lam1 - lam2

    def c_k_iv(k):
        return iv_sqrt(Iv.from_frac(3 * (1 << k), math.factorial(3 * k) * math.factorial(k)))

    M_MAX = 12
    MR0 = Iv.from_int(0)
    MR1 = Iv.from_int(0)
    MR2 = Iv.from_int(0)
    MI0 = Iv.from_int(0)
    MI1 = Iv.from_int(0)
    MI2 = Iv.from_int(0)

    d_pow = d * d
    for m in range(2, M_MAX + 1):
        k = 2 * m
        ck = c_k_iv(k)
        MR0 = MR0 + ck * d_pow
        MR1 = MR1 + Iv.from_int(k) * ck * d_pow
        MR2 = MR2 + Iv.from_int(k * (k - 1)) * ck * d_pow
        d_pow = d_pow * d * d
    k_next = 2 * (M_MAX + 1)
    assert (d.hi / SCALE) ** 2 < 100.0
    tail_fac = Iv.from_frac(100, 99)
    c_tail_R = c_k_iv(k_next) * d_pow * tail_fac
    MR0 = MR0 + c_tail_R
    MR1 = MR1 + Iv.from_int(k_next) * c_tail_R
    MR2 = MR2 + Iv.from_int(k_next * (k_next - 1)) * c_tail_R

    d_pow = d
    for m in range(1, M_MAX + 1):
        k = 2 * m + 1
        ck = c_k_iv(k)
        MI0 = MI0 + ck * d_pow
        MI1 = MI1 + Iv.from_int(k) * ck * d_pow
        MI2 = MI2 + Iv.from_int(k * (k - 1)) * ck * d_pow
        d_pow = d_pow * d * d
    k_next_I = 2 * (M_MAX + 1) + 1
    c_tail_I = c_k_iv(k_next_I) * d_pow * tail_fac
    MI0 = MI0 + c_tail_I
    MI1 = MI1 + Iv.from_int(k_next_I) * c_tail_I
    MI2 = MI2 + Iv.from_int(k_next_I * (k_next_I - 1)) * c_tail_I

    one = Iv.from_int(1)
    two = Iv.from_int(2)
    half = Iv.from_frac(1, 2)
    quarter = Iv.from_frac(1, 4)

    # Uniform Step 1 for ALL delta in (0, d]:
    cond1a = (lam1 - two * MR0).lo > 0
    cond1b = (lam1 * half + MI0 * half).hi < (lam1 - MR0).lo
    step1_margin = (
        -gap * rho.sqr()
        + two * MR0
        + (d.sqr() * quarter) * MI0.sqr()
        + MI0.sqr() / (two * lam1)
    )
    cond1c = step1_margin.hi < 0
    step1_ok = cond1a and cond1b and cond1c

    # Uniform Step 2 for ALL delta in (0, d] on ||v||_2 <= rho:
    s = iv_sqrt(one - rho.sqr())
    p1 = one / s
    p2 = one / (s * s * s)

    A_min = lam1 * (one - rho.sqr())
    S_min = A_min - MR0
    S_max = lam1 + MR0
    if S_min.lo <= 0:
        return False, {"reason": "S_min <= 0"}
    u_min = S_min

    ER_p1 = MR1 * p1
    ER_p2 = MR2 * p1.sqr() + MR1 * p2
    EI_p1 = MI1 * p1
    EI_p2 = MI2 * p1.sqr() + MI1 * p2

    # By MVT from alpha*p_0 (where E_I = 0 by half-period antisymmetry), |E_I(p)| <= min(MI0, rho*MI1)
    EI_ball = Iv(min(MI0.lo, (rho * MI1).lo), min(MI0.hi, (rho * MI1).hi))

    A_p1 = two * lam1 * rho
    S_p1 = A_p1 + ER_p1
    S_p2_up = -two * gap + ER_p2

    u_p1 = S_p1 * (one + (d.sqr() * half) * S_max) + (d.sqr() * half) * EI_ball * EI_p1
    if S_p2_up.hi < 0:
        term_S2 = S_p2_up
    else:
        term_S2 = S_p2_up * (one + (d.sqr() * half) * S_max)
    u_p2_up = term_S2 + (d.sqr() * half) * S_p1.sqr() + (d.sqr() * half) * (EI_p1.sqr() + EI_ball * EI_p2)

    Phi_u_min = (one + u_min / iv_sqrt(u_min.sqr() + EI_ball.sqr())) * half
    term_u2 = (Phi_u_min * u_p2_up) if u_p2_up.hi < 0 else u_p2_up

    w_p2_up = two * (EI_p1.sqr() + EI_ball * EI_p2)
    term_w2 = w_p2_up / (Iv.from_int(4) * u_min)

    term_nl = half * (
        (EI_ball.sqr() * u_p1.sqr()) / (u_min * u_min * u_min)
        + (two * u_p1 * EI_ball * EI_p1) / u_min.sqr()
    )

    F_p2_up = term_u2 + term_w2 + term_nl
    step2_ok = F_p2_up.hi < 0

    return (step1_ok and step2_ok), {
        "T_max": T_num / T_den,
        "rho": rho_num / rho_den,
        "step1_ok": step1_ok,
        "step1_margin_hi": round(step1_margin.to_float_pair()[1], 8),
        "step2_ok": step2_ok,
        "F_p2_up_hi": round(F_p2_up.to_float_pair()[1], 8),
    }


# =============================================================================
# 3. Theorem 3 (Lower Bound): Exact rational SOS verification for 2*sigma >= 223/400
# =============================================================================

SOS_LCM_DEN = 4000000
SOS_X_NUMS = [
    106406040, 91512538, -85072532, -72935464, -66187192, -62259948, -87379772, -65764992, -208510228, -101292688,
    -61387092, -43288150, 18292456, 57842128, 13656952, -6968496, 59749064, -3663424, 32830012, 3874332,
    106359240, 38371308, 38391788, 20167036, 76892956, 14316444, 51450424, 9340252, 3969036, -396432,
    -9804236, -34623008, -826532, -24484948, 3431028, 62342512, 21307552, 45624620, 31907044, 30476816,
    31535492, -40499304, -7477216, -23083928, -14658184, -26218404, -15201012, -1137230, -37017024, -7233530,
    15309396, 22527640, 11072892, 16169324, 6600654, 5008418, -10341984, -8677532, -14562072, -16605430,
    -6822816, -11231654, -6828468, -12585892, -2695220, 158961224, 28783012, 31924312, -13644688, 48271916,
    -12176020, -92513696, -32569020, -70509956, -9154168, -65631028, 1320268, -4266084, -29601732, 37093048,
    -9548356, 26351036, 49954012, 7030764, 18510408, -13413832, 14676620, -26426700, 22514388, -28895400,
    3696484, -16526528, -9617196, -169788, 110180576, 86094652, -1879092, 72615646, -39515484, -16511052,
    -2238004, -6466548, -13498832, -12641644, -18991232, -9520580, -36432864, -3953472, 1697256, 12832528,
    18312756, 4149748, 8785864, 5302916, 69544, 3442000, -318636, -6674120, -1860216, -8918092,
    -10541784, -4525128, 167508480, -15129640, 49719832, -2121892, -21096044, -68418748, -20123008, -31079760,
    -12669248, -73673096, 14717820, -2221728, -18421956, -9011616, 19838884, 30304068, 367900, 14939480,
    8058612, 8474300, 13728372, 12429166, 5815800, 1386344, -550744, -7613364, -4765836, 72665028,
    -9558584, -15546700, 18272576, 20031408, -28372828, -18845228, -8434536, 20786332, -75925648, 33975696,
    -4988860, 57046644, 16720432, 15345972, 6072044, 5531688, -8044076, -25958832, 2158888, -49376496,
    10618248, -27122608, -16123060, -13676132, -7455468, 56217568, -29956176, -28146991, -5429824, -14223260,
    -5508748, -19259246, -6113508, -1045508, -34530156, 7499056, -7177392, 10697684, 18920476, 3527164,
    7370089, 800516, 5911836, -4954468, 8393776, -12035552, 3037102, -9945680, -5877760, -1528252,
    37200524, 4355224, -2503676, 3963308, 7914828, 7649816, -13198688, 22980104, 18470204, -7600528,
    -9229700, -4527180, -6609012, -5186068, -1550036, 4356752, 4144620, 5466288, 9143472, 5612848,
    3898944, 6483028, 7782620, 1139764, 56489900, 22155264, 33897660, 3512900, 35417812, 5343416,
    -8501960, 23124888, -21912148, 13210348, -13623640, -26888092, -3629684, -11202652, 7029344, -10829490,
    14938140, -20335108, 17611936, -5812560, 4988912, 5064576, 83716, 76325808, 9009304, 21983812,
    10284160, 42107446, -24381418, -1878980, -11284312, 18818628, -6769324, -16557464, -268648, -6444296,
    5725916, -12418832, 10400464, -21559470, 4378190, -7690552, -7251340, 687842, -1758164, 62211080,
    9615312, 37429688, -10753336, 37023636, -15442948, 186444, -20508596, -22067848, -34283252, -4848056,
    -10754548, 4078400, 1238840, -1960016, 14579476, 853784, 10068724, 22257356, 7291576, 2309176,
    20109652, 7697410, 14239984, 19623298, -8597718, -6696584, -16826172, -8080508, -10367944, -2647392,
    -4852180, 6496432, 7112284, 7556288, 10117616, 702878, 9039258, -804948, 8000758, 2864350,
    30480564, -5271744, 16613764, 4445820, -15062848, -7314384, -13439032, -23305472, -3718312, -7796160,
    7070832, -1822110, 11585992, 363392, 10606376, 3957684, 10903824, 5854124, 802224, 50574692,
    -26447112, 1951260, 2038328, 12773692, -3415904, -4988572, 2204548, -6018556, -1629752, -4076828,
    -1120, -15937052, -1721528, -4685192, -11856324, 853944, 2676988, 83530224, -28258472, 2796788,
    -59627456, -20728548, -21485604, -8016548, -8008276, 9277128, 26179140, -1553400, 50642236, -7788244,
    28396376, 19142492, 17113648, 8042900, 46538816, -19265556, 26351564, 3846176, 1028268, -501596,
    -908456, 1308164, -10125916, 14193540, -25335620, 17370696, -13128264, -3509268, -1355356, -1204792,
    48563992, -1107068, -3232492, 156792, -10444, -1420068, -17888872, 924956, -44427700, 11281828,
    -25702356, 161252, 2722536, 674244, 1704084, 48994860, 11166048, 8866608, 4196564, 3564224,
    -6665832, -23115932, -1930112, -40209732, 6485312, -23684956, -9723460, -11401600, -6280568, 27370244,
    37737840, 4180676, 17360832, -790532, -3029248, 4851140, -8232308, 1567876, -5491048, -17578948,
    -7787200, -6673264, 54857120, 5508860, 23991904, -1614296, 340288, 2788208, -5066680, -1669752,
    -4499524, -25462512, -9028732, -7647188, 1783804, 2634540, -1215444, -1751844, 866648, -3291148,
    149808, -1971812, -1822376, -3243432, -1126844, 11964856, -383728, -980812, 3015220, -1459052,
    301920, -1854376, -8676268, -5269536, -4524592, 9059908, 2974676, 16162132, 1409472, 7671736,
    3361916, -1339700, 2641004, 310252, 12886744, 609416, 19025404, -3881868, 11017392, 1166804,
    5590500, 3691044, 42092208, -7747904, 22907240, 1397124, -2702336, -1689576, -1757400, 36926144,
    -10995844, 19037812, 10481352, 8044840, 4788068, 15972188, -2862384, -334316, -1128320, -1576908,
    11600276, 4147396, 5731860, 2991456, 22246552, 714960, 3081144, 7674732, 2986724, 2879604,
    166810460, 4301640, -18980716, -101140020, -49607164, -27618504, -140939564, -9800760, -61199416, 16359784,
    -19780948, 7949432, 66976224, 43322640, 6010148, 7901024, 34555684, 8041752, 12494092, 15868000,
    8486460, -5426424, -24960408, -14016540, -30161396, -5317084, -13969332, -1435404, -8366532, 150840,
    53937192, -16171276, 5020496, -4646988, 874260, -286780, -31955180, -21970424, -39142876, -4394220,
    -23615416, -5100724, -498640, -2130808, 11090676, 2218604, -10409084, -5330812, 4407216, -5442412,
    -6904620, 39672, -10072544, 4251232, -8210080, -210972, -4941088, -5340976, -81368, 51998068,
    4566544, -4610856, 21243020, -2758236, 6245136, 53659112, 25447216, 18180200, 11161280, 8730592,
    1565156, -16887736, 514492, -13020676, -6712708, -6588604, -4237832, -4727628, 3005424, 5336384,
    -2940824, 2213464, -2449728, 3485724, 5309316, 4806232, 4398032, 82344524, 31928284, 12759900,
    95583048, 1334564, 15600184, -20864460, 4314872, -7774340, -54530528, -22655888, 3173428, -4946936,
    -25015100, -1058296, -7474044, -13367580, -1967364, 4616008, 18371764, 9583500, 25199364, 4889928,
    10413932, -1889176, 9559692, -4063760, 60119748, 11821264, 52615616, 10156848, 8862924, -23544424,
    -2643560, -7780208, -18271984, -48915480, -283384, 1390272, -13548488, -11750764, -19094056, -10322396,
    -11208892, 1100372, 10776968, -758800, 10080352, 5597008, 7157468, -4150528, 12283692, -2900784,
    17287796, 16418996, 1161940, 28036200, -1257240, 8100556, -2763632, -3390080, -14532164, -10941960,
    1961088, -7617088, -6098140, -3236600, -1722492, -5423396, 160584, 4983112, -2277404, 2669656,
    -2739640, 2795898, -1183324, 605952, 2579260, 134930308, 8987164, 23814044, -26523292, 2795232,
    -11069008, -67262380, -41619496, 5366580, -8219292, -27690956, -3824252, -6761868, -17922852, -5967644,
    6457260, 22485124, 14725132, 24471636, 6562856, 11864828, -3166236, 11250644, -1677236, 21042904,
    11845408, 17558148, 628068, 11490404, 155796, -6952776, 2673268, -7959300, -2413828, 5863308,
    4460760, -3678024, 1919264, 4829652, 1918140, 7443380, -2807184, 5179364, 769024, 276792,
    3663368, 702424, 84852072, 24029512, 31689928, 9919360, 0, -14047420, -22495128, -5400656,
    -15109268, -10309832, -13823448, -2444080, -7977784, 4257444, 6494436, 2748712, 6896884, 766172,
    4632100, 7682792, 1554452, 3939320, 54072460, 9498108, 23998520, 14047420, 21775176, -7298820,
    -285800, 1075964, 6101536, 4080608, 4432120, 6529820, 1319224, -4644936, -677676, -2019512,
    90188, -2292112, 13554564, -4810500, 1963600, 16479548, 3701356, 719952, 978524, -9691656,
    303072, -2338068, -4739964, -8239704, 1347392, -2767128, -697672, -846744, -1969144, 3066568,
    659632, 718392, 5774260, 176808, 612792, 13481724, 6320296, 9691656, 0, -3240000,
    -540248, 4900156, 1380460, -954424, 3835580, 2217008, -1573020, 2733452, -1509156, 2987960,
    -421608, 5076312, 1941596, -240964, 42426036, 12014756, -3973112, 3405876, 10044724, -3699892,
    -36844, 6418232, -2471948, -2579968, -8092932, -7682792, -15209856, -3337680, -4585708, 1374356,
    -2522920, 4584780, 45459364, 3701356, -1318628, 13996808, 10686660, 12803944, 5006652, 10233220,
    76120, -11543612, 100840, -9623700, -1409580, -6634140, 5632524, -3922200, 480124, 13481724,
    -7346724, -190564, 4686216, 4286672, -3472164, 2396132, 3526932, 2180584, 8058300, -1221432,
    4079752, 240964, -2961000, 3226228, -421608, 24619648, -3186212, -1572108, 173516, 707708,
    -350296, -13314924, 517232, -22244292, 6404772, -9579252, 1596312, -395748, 545488, -1246480,
    30511832, 4570124, 6841164, 5420120, 3354920, 834796, -20697140, -571900, -22475612, 2672700,
    -10919432, 867096, -1457072, -1019352, 18469760, 20297288, 252744, 12021376, -689060, -2934460,
    4647620, -2914788, -756, -1783128, -6049764, -2459904, -3455060, 33184400, 1308068, 11871100,
    -1518068, -2534792, 2793992, -9625304, -4965240, -3083736, -11614888, -5748188, 1116948, 8676672,
    1743456, -1870828, -4003284, -775888, -578184, -2167288, -2388588, 2432648, -9903636, 86792,
    8823732, -863052, -2742940, 2655488, -256788, -256684, -1439436, -2003672, -3412908, -3066124,
    8645144, 301464, 11014664, -3352592, 5049424, -684308, 45828, 1619828, 864776, 15076332,
    2079220, 14246056, -1838684, 7426460, -2424536, 644904, 1552020, 22996176, -2625600, 8503728,
    -86128, 0, -2377020, 403852, 24799024, -2481248, 8263512, 2377020, -2707344, -3241836,
    6822916, -627288, 2303492, 3815652, -1272284, 4097872, -573816, 1272284, 0, 11498088,
    -1312800, 375340, 14403516, -627288, 4097872,
]


def _reduce_poly_int(poly):
    res = {}
    stack = list(poly.items())
    while stack:
        (a, b, c), val = stack.pop()
        if val == 0:
            continue
        if a >= 2:
            stack.append(((a - 2, b, c), 2 * val))
            stack.append(((a - 2, b + 2, c), -val))
            stack.append(((a - 2, b, c + 2), -2 * val))
        else:
            res[(a, b, c)] = res.get((a, b, c), 0) + val
    return {k: v for k, v in res.items() if v != 0}


def _mul_poly_int(p1, p2):
    out = {}
    for (a1, b1, c1), v1 in p1.items():
        for (a2, b2, c2), v2 in p2.items():
            k = (a1 + a2, b1 + b2, c1 + c2)
            out[k] = out.get(k, 0) + v1 * v2
    return _reduce_poly_int(out)


def _canonical_monoms(max_deg):
    ms = []
    for deg in range(max_deg + 1):
        for a in range(min(1, deg) + 1):
            for b in range(deg - a + 1):
                c = deg - a - b
                ms.append((a, b, c))
    return ms


def _build_null_perp_basis_int(monoms):
    n = len(monoms)
    ep = [(1**a)*(1**b)*(0**c) for (a, b, c) in monoms] + [-(1**a)*(1**b)*(0**c) for (a, b, c) in monoms]
    em = [(1**a)*((-1)**b)*(0**c) for (a, b, c) in monoms] + [(1**a)*((-1)**b)*(0**c) for (a, b, c) in monoms]
    cols = []
    for k in range(2 * n):
        if k == 0 or k == n:
            continue
        col = [0] * (2 * n)
        col[k] = 1
        col[0] = -(ep[k] + em[k]) // 2
        col[n] = (ep[k] - em[k]) // 2
        cols.append(col)
    r = len(cols)
    return [[cols[j][i] for j in range(r)] for i in range(2 * n)]


def exact_ldlt_pd(M_frac):
    """Exact rational LDL^T check for strict positive definiteness."""
    n = len(M_frac)
    A = [row[:] for row in M_frac]
    min_piv = None
    for i in range(n):
        piv = A[i][i]
        if piv <= 0:
            return False, i, float(piv)
        if min_piv is None or piv < min_piv:
            min_piv = piv
        for j in range(i + 1, n):
            fac = A[i][j] / piv
            if fac == 0:
                continue
            for k in range(j, n):
                A[j][k] -= fac * A[i][k]
    return True, n, float(min_piv)


def verify_sos_lower_bound(x_nums, lcm_den, target_num=223, target_den=400, shift_R0_diag=Fraction(0)):
    deg_Phi = 5
    phi_monoms = [m for m in _canonical_monoms(deg_Phi) if m != (0, 0, 0)]
    n_phi = len(phi_monoms)

    p_A_fac = _reduce_poly_int({(0, 0, 0): 2, (0, 0, 1): -2, (2, 0, 0): -1})
    p_uv = {(1, 1, 0): -1}
    p_u_uw = {(1, 0, 0): 1, (1, 0, 1): -1}
    p_B_v = {(0, 0, 0): 2, (0, 0, 1): 2, (0, 2, 0): -1}
    p_v_vw = {(0, 1, 0): -1, (0, 1, 1): -1}

    A_polys, B_polys, diff_P = [], [], []
    for (a, b, c) in phi_monoms:
        d_u = {(a - 1, b, c): a} if a > 0 else {}
        d_v = {(a, b - 1, c): b} if b > 0 else {}
        d_w = {(a, b, c - 1): c} if c > 0 else {}
        Aj = {}
        for part in (_mul_poly_int(d_u, p_A_fac), _mul_poly_int(d_v, p_uv), _mul_poly_int(d_w, p_u_uw)):
            for k, val in part.items():
                Aj[k] = Aj.get(k, 0) + val
        Bj = {}
        for part in (_mul_poly_int(d_u, p_uv), _mul_poly_int(d_v, p_B_v), _mul_poly_int(d_w, p_v_vw)):
            for k, val in part.items():
                Bj[k] = Bj.get(k, 0) + val
        A_polys.append(_reduce_poly_int(Aj))
        B_polys.append(_reduce_poly_int(Bj))
        diff_P.append((1**a) * (1**b) * (0**c) - (1**a) * ((-1)**b) * (0**c))

    m0 = _canonical_monoms(3)
    m1 = _canonical_monoms(3)
    n0, n1 = len(m0), len(m1)
    V0 = _build_null_perp_basis_int(m0)
    V1 = _build_null_perp_basis_int(m1)
    r0, r1 = len(V0[0]), len(V1[0])
    s0 = r0 * (r0 + 1) // 2
    s1 = r1 * (r1 + 1) // 2
    assert len(x_nums) == n_phi + s0 + s1

    idx0 = [(i, j) for i in range(r0) for j in range(i, r0)]
    idx1 = [(i, j) for i in range(r1) for j in range(i, r1)]

    c_int = x_nums[:n_phi]
    R0_int = [[0] * r0 for _ in range(r0)]
    for k, (i, j) in enumerate(idx0):
        R0_int[i][j] = R0_int[j][i] = x_nums[n_phi + k]
    R1_int = [[0] * r1 for _ in range(r1)]
    for k, (i, j) in enumerate(idx1):
        R1_int[i][j] = R1_int[j][i] = x_nums[n_phi + s0 + k]

    lhs_lb = Fraction(sum(diff_P[j] * c_int[j] for j in range(n_phi)), 2 * lcm_den)
    if lhs_lb != Fraction(target_num, target_den):
        return False, f"Target bound mismatch: {lhs_lb} != {target_num}/{target_den}"

    def matmul_int(A, B):
        m, k_dim, n = len(A), len(B), len(B[0])
        out = [[0] * n for _ in range(m)]
        for i in range(m):
            Ai = A[i]
            oi = out[i]
            for k in range(k_dim):
                aik = Ai[k]
                if aik:
                    Bk = B[k]
                    for j in range(n):
                        oi[j] += aik * Bk[j]
        return out

    def transpose(A):
        return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]

    Q0_int = matmul_int(matmul_int(V0, R0_int), transpose(V0))
    Q1_int = matmul_int(matmul_int(V1, R1_int), transpose(V1))

    prod0 = [[_mul_poly_int({m0[p]: 1}, {m0[q]: 1}) for q in range(n0)] for p in range(n0)]
    prod1 = [[_mul_poly_int({m1[p]: 1}, _mul_poly_int({m1[q]: 1}, {(1, 0, 0): 1})) for q in range(n1)] for p in range(n1)]

    M00_lhs = {(0, 0, 0): 3 * lcm_den, (1, 0, 0): -2 * lcm_den}
    for j in range(n_phi):
        cj = c_int[j]
        if cj:
            for m, val in A_polys[j].items():
                M00_lhs[m] = M00_lhs.get(m, 0) - cj * val

    M01_2lhs = {(0, 1, 0): 2 * lcm_den}
    for j in range(n_phi):
        cj = c_int[j]
        if cj:
            for m, val in B_polys[j].items():
                M01_2lhs[m] = M01_2lhs.get(m, 0) + cj * val

    M11_lhs = {(0, 0, 0): lcm_den}

    for (r, s, scale, lhs_poly, name) in (
        (0, 0, 1, M00_lhs, "M00"),
        (0, 1, 2, M01_2lhs, "2*M01"),
        (1, 1, 1, M11_lhs, "M11"),
    ):
        rhs_poly = {}
        for p in range(n0):
            for q in range(n0):
                val = Q0_int[r * n0 + p][s * n0 + q]
                if val:
                    sv = scale * val
                    for m, c_m in prod0[p][q].items():
                        rhs_poly[m] = rhs_poly.get(m, 0) + sv * c_m
        for p in range(n1):
            for q in range(n1):
                val = Q1_int[r * n1 + p][s * n1 + q]
                if val:
                    sv = scale * val
                    for m, c_m in prod1[p][q].items():
                        rhs_poly[m] = rhs_poly.get(m, 0) + sv * c_m
        all_keys = set(lhs_poly.keys()) | set(rhs_poly.keys())
        for m in all_keys:
            if lhs_poly.get(m, 0) != rhs_poly.get(m, 0):
                return False, f"Polynomial mismatch in {name} at {m}: {lhs_poly.get(m, 0)} != {rhs_poly.get(m, 0)}"

    R0_frac = [[Fraction(R0_int[i][j], lcm_den) + (shift_R0_diag if i == j else 0) for j in range(r0)] for i in range(r0)]
    R1_frac = [[Fraction(R1_int[i][j], lcm_den) for j in range(r1)] for i in range(r1)]
    ok0, p0, min0 = exact_ldlt_pd(R0_frac)
    if not ok0:
        return False, f"R0 failed exact LDL^T at pivot {p0} (val={min0:.3e})"
    ok1, p1, min1 = exact_ldlt_pd(R1_frac)
    if not ok1:
        return False, f"R1 failed exact LDL^T at pivot {p1} (val={min1:.3e})"

    return True, f"2*sigma >= {target_num}/{target_den} = {target_num/target_den:.6f} (193 eqs exact, min_piv R0={min0:.3e}, R1={min1:.3e})"


# =============================================================================
# 4. Theorem 3 (Upper Bound): Certified 64-segment transition on [-4, 4]
# =============================================================================

Q_TR_HALF_1000 = [
    128, 375, 601, 793, 945, 1057, 1132, 1174,
    1191, 1189, 1174, 1152, 1126, 1100, 1075, 1053,
    1033, 1018, 1006, 997, 991, 987, 985, 985,
    986, 987, 989, 991, 993, 995, 997, 998,
]


def verify_transition_upper_bound(q_half_1000, L_half_num=4, L_half_den=1):
    q_full = [-v for v in reversed(q_half_1000)] + list(q_half_1000)
    K = len(q_full)
    h_iv = Iv.from_frac(2 * L_half_num, L_half_den * K)
    s2 = iv_sqrt(Iv.from_int(2))
    inv_s2 = Iv.from_int(1) / s2

    v = (CIv(Iv.from_int(1), Iv.from_int(0)), CIv(inv_s2, -inv_s2))
    for b_num in q_full:
        M = seg_matrix_civ(b_num, 1000, h_iv)
        v = mat2_vec(M, v)

    w_proj = CIv(inv_s2, -inv_s2)
    alpha = (v[0] + w_proj * v[1]) * CIv(Iv.from_frac(1, 2), Iv.from_int(0))
    abs_alpha = iv_sqrt(alpha.abs2())
    log_abs_alpha = iv_log_point(abs_alpha)

    sum_q2_m1 = sum(b * b - 1000000 for b in q_full)
    budget_corr = h_iv * Iv.from_frac(sum_q2_m1, 1000000) / (Iv.from_int(4) * s2)
    two_L_over_s2 = Iv.from_frac(2 * L_half_num, L_half_den) / s2
    two_sigma = Iv.from_int(2) * (two_L_over_s2 + budget_corr - log_abs_alpha)
    return two_sigma


# =============================================================================
# 5. Theorem 4: Finite-T undershoot at T = 8 (H(8) > 8/sqrt(2) - 2*sigma)
# =============================================================================

Q8_QUARTER_10000 = [
    637, 1901, 3136, 4322, 5443, 6485, 7438, 8294,
    9048, 9699, 10249, 10702, 11064, 11342, 11545, 11680,
    11757, 11786, 11774, 11731, 11663, 11578, 11482, 11381,
    11279, 11181, 11091, 11011, 10944, 10893, 10857, 10840,
]


def verify_T8_undershoot(q_quarter_10000, sigma2_lb_num=223, sigma2_lb_den=400):
    q_half = list(q_quarter_10000) + list(reversed(q_quarter_10000))
    M = len(q_half)
    ss = sum(b * b for b in q_half)
    budget_cap = M * (10000 ** 2)
    if ss > budget_cap:
        return False, f"Budget violated: {ss} / {budget_cap} > 1"

    h_iv = Iv.from_frac(4, M)
    one = CIv(Iv.from_int(1), Iv.from_int(0))
    zero = CIv(Iv.from_int(0), Iv.from_int(0))
    A = ((one, zero), (zero, one))
    for b_num in q_half:
        S = seg_matrix_civ(b_num, 10000, h_iv)
        A = mat2_mul(S, A)

    z_re = (A[0][0].abs2() + A[1][1].abs2() + Iv.from_int(2) * (A[0][1].conj() * A[1][0]).re) * Iv.from_frac(1, 2)
    assert z_re.lo > SCALE, f"Half-trace not > 1: {z_re.to_float_pair()}"
    L_iv = iv_log_point(z_re + iv_sqrt(z_re.sqr() - Iv.from_int(1)))
    s2 = iv_sqrt(Iv.from_int(2))
    deficit_iv = (Iv.from_int(8) / s2) - L_iv
    lb_iv = Iv.from_frac(sigma2_lb_num, sigma2_lb_den)
    strictly_below = deficit_iv.hi < lb_iv.lo
    d_lo, d_hi = deficit_iv.to_float_pair()
    L_lo, L_hi = L_iv.to_float_pair()
    if not strictly_below:
        return False, f"Undershoot NOT certified: deficit in [{d_lo:.8f}, {d_hi:.8f}] vs {sigma2_lb_num}/{sigma2_lb_den}"
    return True, (
        f"Feasible (mean_sq={ss}/{budget_cap} < 1), "
        f"L(q_8) in [{L_lo:.8f}, {L_hi:.8f}], "
        f"deficit in [{d_lo:.8f}, {d_hi:.8f}] < {sigma2_lb_num}/{sigma2_lb_den}"
    )


# =============================================================================
# 6. Main driver + 6 adversarial negative controls
# =============================================================================

def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must run with assertions enabled (do not pass -O).\n")
        sys.exit(2)

    t0 = time.perf_counter()
    print("=== PC-91215 Exact & Interval Certificate Verifier ===")

    # Check 1: Theorem 1 (find exact largest clean T_*; test 13/10 = 1.30)
    ok1, rep1 = verify_theorem1(7, 5, 3, 10)
    print(f"[Thm 1] T <= 7/5: ok={ok1} | {rep1}")
    assert ok1, f"Theorem 1 failed: {rep1}"

    # Check 2: Theorem 3 Lower Bound (Exact rational SOS)
    ok3_lb, msg3_lb = verify_sos_lower_bound(SOS_X_NUMS, SOS_LCM_DEN, 223, 400)
    print(f"[Thm 3 LB] ok={ok3_lb} | {msg3_lb}")
    assert ok3_lb, f"Theorem 3 LB failed: {msg3_lb}"

    # Check 3: Theorem 3 Upper Bound (Certified 64-segment transition)
    ub_iv = verify_transition_upper_bound(Q_TR_HALF_1000, 4, 1)
    ub_lo, ub_hi = ub_iv.to_float_pair()
    cap_iv = Iv.from_frac(1411, 2500)
    ok3_ub = ub_iv.hi <= cap_iv.lo
    print(f"[Thm 3 UB] ok={ok3_ub} | 2*sigma <= [{ub_lo:.8f}, {ub_hi:.8f}] <= 1411/2500 = 0.5644")
    assert ok3_ub, "Theorem 3 UB failed"

    # Check 4: Theorem 4 Finite-T Undershoot at T = 8
    ok4, msg4 = verify_T8_undershoot(Q8_QUARTER_10000, 223, 400)
    print(f"[Thm 4] ok={ok4} | {msg4}")
    assert ok4, f"Theorem 4 failed: {msg4}"

    # Adversarial Negative Controls (all 6 MUST fail!)
    print("--- Adversarial Negative Controls ---")

    n1_ok, n1_rep = verify_theorem1(2, 1, 3, 10)
    assert not n1_ok, "Neg 1 unexpectedly passed!"
    print(f"[Neg 1 PASS] T = 2.00 rejected as expected (F''_up_hi={n1_rep.get('F_p2_up_hi', 'N/A')})")

    bad_x = list(SOS_X_NUMS)
    bad_x[0] += 1
    n2_ok, n2_msg = verify_sos_lower_bound(bad_x, SOS_LCM_DEN, 223, 400)
    assert not n2_ok, "Neg 2 unexpectedly passed!"
    print(f"[Neg 2 PASS] Corrupted SOS entry rejected: {n2_msg}")

    n3_ok, n3_msg = verify_sos_lower_bound(SOS_X_NUMS, SOS_LCM_DEN, 223, 400, shift_R0_diag=Fraction(-1, 1000))
    assert not n3_ok, "Neg 3 unexpectedly passed!"
    print(f"[Neg 3 PASS] Non-PSD R0 rejected: {n3_msg}")

    n4_ok, n4_msg = verify_sos_lower_bound(SOS_X_NUMS, SOS_LCM_DEN, 224, 400)
    assert not n4_ok, "Neg 4 unexpectedly passed!"
    print(f"[Neg 4 PASS] Bogus bound 224/400 rejected: {n4_msg}")

    bad_q8 = list(Q8_QUARTER_10000)
    bad_q8[0] += 500
    n5_ok, n5_msg = verify_T8_undershoot(bad_q8, 223, 400)
    assert not n5_ok, "Neg 5 unexpectedly passed!"
    print(f"[Neg 5 PASS] Over-budget q_8 rejected: {n5_msg}")

    sq_q8 = [10000] * 32
    n6_ok, n6_msg = verify_T8_undershoot(sq_q8, 223, 400)
    assert not n6_ok, "Neg 6 unexpectedly passed!"
    print(f"[Neg 6 PASS] Balanced square wave at T=8 rejected: {n6_msg}")

    elapsed = time.perf_counter() - t0
    print(f"=== ALL CHECKS AND NEGATIVE CONTROLS PASSED in {elapsed:.3f}s ===")


if __name__ == "__main__":
    main()
