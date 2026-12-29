#!/usr/bin/env python3
"""
Standalone exact verifier for PC-91242:
  "Is the Junge-Lyu fixed point unique in asymmetric ballistic annihilation?"

Pure Python standard library only (int, Fraction, sys).
Zero floating-point arithmetic anywhere in computation or formatting.
Every continuous parameter region is certified by outward-rounded 80-bit
integer dyadic interval arithmetic: an interval (lo, hi) represents
[lo / 2^80, hi / 2^80] with exact integers lo <= hi.

Run:
  python3 -I -B verify_certificate.py
Fail-closed check under -O (must exit with code 2):
  python3 -I -B -O verify_certificate.py
"""

import sys
from fractions import Fraction

# Precision for exact outward-rounded integer dyadic intervals: [lo / 2^B, hi / 2^B]
B = 80
ONE = 1 << B
HALF = ONE >> 1
QUARTER = ONE >> 2


def int_sqrt(n):
    """Exact floor of the square root of a nonnegative integer (Newton iteration)."""
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            break
        x = y
    assert x * x <= n < (x + 1) * (x + 1)
    return x


def int_comb(n, k):
    """Exact binomial coefficient."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    c = 1
    for t in range(1, k + 1):
        num = c * (n - k + t)
        assert num % t == 0
        c = num // t
    return c


def iv_from_int(n):
    v = n << B
    return (v, v)


def iv_from_frac(a, b):
    assert b != 0, "Zero denominator in iv_from_frac"
    if b < 0:
        a, b = -a, -b
    lo = (a << B) // b
    hi = -(((-a) << B) // b)
    assert lo <= hi
    return (lo, hi)


def iv_from_F(fr):
    return iv_from_frac(fr.numerator, fr.denominator)


def iv_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def iv_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def iv_mul(x, y):
    a, b = x
    c, d = y
    p1 = a * c
    p2 = a * d
    p3 = b * c
    p4 = b * d
    mn = p1 if p1 < p2 else p2
    if p3 < mn:
        mn = p3
    if p4 < mn:
        mn = p4
    mx = p1 if p1 > p2 else p2
    if p3 > mx:
        mx = p3
    if p4 > mx:
        mx = p4
    lo = mn >> B
    hi = -((-mx) >> B)
    return (lo, hi)


def iv_div(x, y):
    a, b = x
    c, d = y
    assert c > 0, f"iv_div requires strictly positive denominator, got {y}"
    lo_num = a << B
    hi_num = b << B
    lo = (lo_num // d) if a >= 0 else (lo_num // c)
    hi = -((-hi_num) // c) if b >= 0 else -((-hi_num) // d)
    assert lo <= hi
    return (lo, hi)


def iv_sqrt(x):
    a, b = x
    assert a >= 0, f"iv_sqrt requires nonnegative interval, got {x}"
    lo = int_sqrt(a << B)
    sb = int_sqrt(b << B)
    hi = sb if sb * sb == (b << B) else sb + 1
    assert lo <= hi
    return (lo, hi)


def fmt_dyadic_upper(val_int, digits=6):
    """Format an exact upper bound for val_int / 2^B using pure integer arithmetic."""
    neg = val_int < 0
    if neg:
        # Upper bound for negative number: round toward zero? No, ceil(val_int * 10^d / 2^B)
        pass
    scale = 10 ** digits
    # ceil(val_int * scale / ONE)
    scaled = -(((-val_int) * scale) // ONE)
    sign = "-" if scaled < 0 else ""
    mag = -scaled if scaled < 0 else scaled
    ip = mag // scale
    fp = mag % scale
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_ratio_upper(num_int, den_int, digits=6):
    """Format an exact upper bound for num_int / den_int (den_int > 0) using pure int."""
    assert den_int > 0
    scale = 10 ** digits
    scaled = -(((-num_int) * scale) // den_int)
    sign = "-" if scaled < 0 else ""
    mag = -scaled if scaled < 0 else scaled
    ip = mag // scale
    fp = mag % scale
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_frac_dec(fr, digits=6):
    """Format a Fraction rounded to nearest/floor purely with integer arithmetic."""
    scale = 10 ** digits
    scaled = (fr.numerator * scale) // fr.denominator
    sign = "-" if scaled < 0 else ""
    mag = -scaled if scaled < 0 else scaled
    ip = mag // scale
    fp = mag % scale
    return f"{sign}{ip}.{fp:0{digits}d}"


# ============================================================
# EXACT BETA-TAIL RACE PROBABILITIES FOR GAMMA(s) GAPS
# ============================================================
def beta_tail_exact_frac(a, b, v_F):
    """Exact rational value of w_{a,b}(v) = P(Gamma(a) < Gamma(b) / v)."""
    v_num = v_F.numerator
    v_den = v_F.denominator
    assert v_num > 0 and v_den > 0
    n = a + b - 1
    den_base = v_den + v_num
    c = int_comb(n, a)
    vd_pow = v_den ** a
    vn_pow = v_num ** (n - a)
    num = 0
    for h in range(a, n + 1):
        num += c * vd_pow * vn_pow
        if h < n:
            c = c * (n - h) // (h + 1)
            vd_pow *= v_den
            vn_pow //= v_num
    den = den_base ** n
    return Fraction(num, den)


def beta_tail_iv_at_v(a, b, v_F):
    """Outward-rounded 80-bit dyadic interval for w_{a,b}(v_F)."""
    v_num = v_F.numerator
    v_den = v_F.denominator
    n = a + b - 1
    den_base = v_den + v_num
    c = int_comb(n, a)
    vd_pow = v_den ** a
    vn_pow = v_num ** (n - a)
    num = 0
    for h in range(a, n + 1):
        num += c * vd_pow * vn_pow
        if h < n:
            c = c * (n - h) // (h + 1)
            vd_pow *= v_den
            vn_pow //= v_num
    den = den_base ** n
    return iv_from_frac(num, den)


def precompute_Pwin_band(v_lo_F, v_hi_F, J0):
    """
    Precompute outward-rounded intervals for w_{i,j}(v) over v in [v_lo_F, v_hi_F],
    where v_hi_F = None denotes +infinity (so w_lo = 0).
    Uses exact monotonicity: w_{i,j}(v) is strictly decreasing in v.
    """
    Pwin = {}
    for j in range(1, J0 + 1, 2):
        for i in range(1, J0 + 3, 2):
            if v_hi_F is None:
                hi = beta_tail_iv_at_v(i, j, v_lo_F)[1]
                Pwin[(i, j)] = (0, hi)
            elif v_lo_F == v_hi_F:
                Pwin[(i, j)] = beta_tail_iv_at_v(i, j, v_lo_F)
            else:
                lo = beta_tail_iv_at_v(i, j, v_hi_F)[0]
                hi = beta_tail_iv_at_v(i, j, v_lo_F)[1]
                Pwin[(i, j)] = (lo, hi)
    return Pwin


# ============================================================
# CHECK GROUP 1: THEOREM 1 (UNIVERSAL STRUCTURAL IDENTITIES)
# ============================================================
def check_theorem_1():
    print("=== CHECK GROUP 1: THEOREM 1 (UNIVERSAL STRUCTURAL & MARKOV IDENTITIES) ===")
    # 1a. Universal 3/8-Lipschitz bound on F(alpha) and 1/4-Lipschitz at lam = 1/2
    n_lip = 0
    for lam_num in range(1, 20):
        lam = Fraction(lam_num, 20)
        for a_num in range(0, 21):
            a = Fraction(a_num, 20)
            F1 = (2 * lam - a) / (2 * lam + 2 - 2 * a)
            F2 = (2 * (1 - lam) - (1 - a)) / (2 * (1 - lam) + 2 * a)
            dF1 = (2 * lam - 2) / ((2 * lam + 2 - 2 * a) ** 2)
            dF2 = (2 * lam) / ((2 * (1 - lam) + 2 * a) ** 2)
            assert dF1 < 0 and dF2 > 0
            if F1 >= F2:
                assert -dF1 <= Fraction(3, 8), f"Lipschitz violated at lam={lam}, a={a}"
                if lam == Fraction(1, 2):
                    assert -dF1 <= Fraction(1, 4)
            if F2 >= F1:
                assert dF2 <= Fraction(3, 8), f"Lipschitz violated at lam={lam}, a={a}"
                if lam == Fraction(1, 2):
                    assert dF2 <= Fraction(1, 4)
            n_lip += 1

    # 1b. Exact secant identity at any two r=1 roots:
    # At p = F1(a), r = 1, l = 1/(2p) - 1, H(1) = a * l:
    # Verify p * H(1) == lam - (lam + 1) * p identically!
    n_sec = 0
    for lam in [Fraction(1, 2), Fraction(3, 5), Fraction(2, 3), Fraction(4, 5), Fraction(9, 10)]:
        for a in [Fraction(0), Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)]:
            p = (2 * lam - a) / (2 * lam + 2 - 2 * a)
            if p >= Fraction(1, 4):
                l = Fraction(1, 2) / p - 1
                pH = p * a * l
                assert pH == lam - (lam + 1) * p
                n_sec += 1

    # 1c. Exact Poisson-Markov bound: i * w_{i,j}(v, s) <= j / v for all integer s >= 1
    n_mkv = 0
    for s in [1, 2, 3]:
        for v_F in [Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5)]:
            for j in [1, 3, 5]:
                for i in [1, 3, 5, 7]:
                    w = beta_tail_exact_frac(s * i, s * j, v_F)
                    assert i * w <= Fraction(j, 1) / v_F, f"Markov failed at s={s},v={v_F},i={i},j={j}"
                    n_mkv += 1

    print(f"  [PASS] Lipschitz checks: {n_lip}/{n_lip} exact rational verifications (|F'(a)| <= 3/8, <= 1/4 at lam=1/2)")
    print(f"  [PASS] Secant identity checks: {n_sec}/{n_sec} exact rational verifications")
    print(f"  [PASS] Poisson-Markov bound checks: {n_mkv}/{n_mkv} exact rational verifications (i * w_{{i,j}} <= j / v)")
    return n_lip + n_sec + n_mkv


# ============================================================
# CHECK GROUP 2: THEOREM 2 (ALL BOUNDED-SUPPORT ATOMLESS LAWS)
# ============================================================
def verify_bounded_cell(lam_iv, p_iv, M, rhs_scale=None):
    """
    Certify B_ub < lam_lo + 1 on lam in lam_iv, p in p_iv, for all atomless mu on [a, b]
    with v / (b/a) >= M (integer M >= 1).
    rhs_scale is only used by negative controls to test corrupted thresholds.
    """
    one = (ONE, ONE)
    one_m_p = iv_sub(one, p_iv)
    one_m_lam = iv_sub(one, lam_iv)
    L_iv = iv_mul(one_m_lam, one_m_p)
    R_iv = iv_mul(lam_iv, one_m_p)
    if L_iv[1] >= HALF:
        return False, "L >= 1/2"
    one_m_L = iv_sub(one, L_iv)

    def catalan_prefix_at(L_pt):
        s_c = (0, 0)
        s_jc = (0, 0)
        c = L_pt
        omL = iv_sub(one, L_pt)
        LL = iv_mul(L_pt, omL)
        j = 1
        k = 0
        while j <= M:
            s_c = iv_add(s_c, c)
            s_jc = iv_add(s_jc, iv_mul(iv_from_int(j), c))
            fac = iv_from_frac(2 * (2 * k + 1), k + 2)
            c = iv_mul(iv_mul(c, fac), LL)
            k += 1
            j += 2
        return s_c, s_jc

    sc_lo, sjc_lo = catalan_prefix_at((L_iv[0], L_iv[0]))
    sc_hi, sjc_hi = catalan_prefix_at((L_iv[1], L_iv[1]))
    sum_c_iv = (sc_lo[0], sc_hi[1])

    L_hi_pt = (L_iv[1], L_iv[1])
    omL_hi = iv_sub(one, L_hi_pt)
    l0_hi = iv_div(L_hi_pt, omL_hi)
    f0p_hi = iv_div(iv_mul(l0_hi, iv_add(one, l0_hi)), iv_sub(one, l0_hi))
    tail_c_hi = max(0, l0_hi[1] - sc_hi[0])
    tail_jc_hi = max(0, f0p_hi[1] - sjc_hi[0])

    # Step 1: Rule out l >= r
    RmL_iv = iv_mul(iv_sub(iv_mul(iv_from_int(2), lam_iv), one), one_m_p)
    if RmL_iv[0] < 0:
        return False, "lam < 1/2"
    l_min_ge_lo = iv_add(iv_mul(iv_from_int(2), sum_c_iv), iv_div(RmL_iv, p_iv))[0]
    if l_min_ge_lo <= ONE:
        r_need_hi = iv_sub(iv_div(one, iv_mul(p_iv, (ONE + l_min_ge_lo, ONE + l_min_ge_lo))), one)[1]
        K_r = min(M, 21)
        f_ex = [(0, 0)] * (K_r + 1)
        g_ex = [(0, 0)] * (K_r + 1)
        f_ex[1] = L_iv
        g_ex[1] = R_iv
        p_plus_R = iv_add(p_iv, R_iv)
        for n in range(3, K_r + 1, 2):
            ff = (0, 0)
            gg = (0, 0)
            fg = (0, 0)
            for a in range(1, n - 1, 2):
                b = n - 1 - a
                ff = iv_add(ff, iv_mul(f_ex[a], f_ex[b]))
                gg = iv_add(gg, iv_mul(g_ex[a], g_ex[b]))
                fg = iv_add(fg, iv_mul(f_ex[a], g_ex[b]))
            f_ex[n] = iv_mul(one_m_L, ff)
            g_ex[n] = iv_add(iv_mul(p_iv, gg), iv_mul(p_plus_R, fg))
        r_lb_lo = sum(x[0] for x in g_ex)
        if r_lb_lo <= r_need_hi:
            return False, "cannot rule out l >= r"

    # Step 2: l < r => l < p^{-1/2} - 1; strict contraction on H(1)
    l_cap_hi = iv_sub(iv_div(one, iv_sqrt(p_iv)), one)[1]
    h_ub = max(0, l_cap_hi - sum_c_iv[0])
    p_hi_pt = (p_iv[1], p_iv[1])

    def phi_hi_eval(h_int):
        ph = iv_mul(p_hi_pt, (h_int, h_int))
        denom_Y = iv_sub(omL_hi, ph)
        if denom_Y[0] <= HALF:
            return None
        term1 = iv_div(ph, iv_mul(omL_hi, denom_Y))[1]
        return term1 + tail_c_hi

    h_next = phi_hi_eval(h_ub)
    if h_next is None or h_next >= h_ub:
        return False, "no contraction at h_cap"
    for _ in range(60):
        hn = phi_hi_eval(h_ub)
        if hn is None or hn >= h_ub:
            break
        h_ub = hn

    Y_ub_pt = iv_add(L_hi_pt, iv_mul(p_hi_pt, (h_ub, h_ub)))
    if Y_ub_pt[1] >= HALF:
        return False, "Y_ub >= 1/2"
    l_ub_hi = iv_div(Y_ub_pt, iv_sub(one, Y_ub_pt))[1]
    l_ub_pt = (l_ub_hi, l_ub_hi)

    # Step 3: Convexity bound on g(l) - g(l0) where g(x) = x(1+x)/(1-x)
    ph_ub = iv_mul(p_hi_pt, (h_ub, h_ub))
    delta_l_hi = iv_div(ph_ub, iv_mul(omL_hi, iv_sub(omL_hi, ph_ub)))[1]
    gp_num = iv_sub(iv_add(one, iv_mul(iv_from_int(2), l_ub_pt)), iv_mul(l_ub_pt, l_ub_pt))
    om_lub = iv_sub(one, l_ub_pt)
    gp_hi = iv_div(gp_num, iv_mul(om_lub, om_lub))[1]
    delta_fp_hi = iv_mul((gp_hi, gp_hi), (delta_l_hi, delta_l_hi))[1]

    C_iv = iv_from_frac(M + 1, M)
    op_lub = iv_add(one, l_ub_pt)
    denom_lo = iv_sub(one, iv_mul(iv_mul(C_iv, iv_mul(op_lub, op_lub)), p_hi_pt))[0]
    if denom_lo <= 0:
        return False, "denom <= 0"

    Hp_ub_hi = iv_div(iv_mul(C_iv, (delta_fp_hi + tail_jc_hi, delta_fp_hi + tail_jc_hi)), (denom_lo, denom_lo))[1]
    B_ub_hi = iv_mul(iv_div(p_hi_pt, iv_sub(one, p_hi_pt)), (Hp_ub_hi, Hp_ub_hi))[1]
    rhs_lo = lam_iv[0] + ONE
    if rhs_scale is not None:
        rhs_lo = iv_mul((rhs_lo, rhs_lo), iv_from_F(rhs_scale))[0]
    if B_ub_hi < rhs_lo:
        return True, (B_ub_hi, rhs_lo, h_ub)
    return False, "B_ub >= lam + 1"


def check_theorem_2():
    print("\n=== CHECK GROUP 2: THEOREM 2 (ALL BOUNDED-SUPPORT ATOMLESS LAWS ON [a, b]) ===")
    bands = [
        (Fraction(1, 2), Fraction(11, 20), 23, 10, 24),
        (Fraction(11, 20), Fraction(3, 5), 11, 10, 20),
        (Fraction(3, 5), Fraction(13, 20), 7, 10, 16),
        (Fraction(13, 20), Fraction(7, 10), 5, 10, 16),
        (Fraction(7, 10), Fraction(9, 10), 3, 20, 16),
        (Fraction(9, 10), Fraction(99, 100), 3, 10, 10),
        (Fraction(99, 100), Fraction(1, 1), 3, 1, 4),
    ]
    total_cells = 0
    for la, lb, M, n_lam, n_p in bands:
        worst_num = 0
        worst_den = 1
        for il in range(n_lam):
            l1 = la + (lb - la) * il / n_lam
            l2 = la + (lb - la) * (il + 1) / n_lam
            lam_iv = (iv_from_F(l1)[0], iv_from_F(l2)[1])
            p_min = max(Fraction(1, 4), (2 * l1 - 1) / (2 * l1))
            p_max = l2 / (1 + l2)
            for ip in range(n_p):
                p1 = p_min + (p_max - p_min) * ip / n_p
                p2 = p_min + (p_max - p_min) * (ip + 1) / n_p
                p_iv = (iv_from_F(p1)[0], iv_from_F(p2)[1])
                ok, info = verify_bounded_cell(lam_iv, p_iv, M)
                assert ok, f"Theorem 2 failed at lam in [{l1},{l2}], p in [{p1},{p2}], M={M}: {info}"
                B_hi, rhs_lo, _ = info
                if B_hi * worst_den > worst_num * rhs_lo:
                    worst_num, worst_den = B_hi, rhs_lo
                total_cells += 1
        r_str = fmt_ratio_upper(worst_num, worst_den, 6)
        print(f"  [PASS] lam in [{la}, {lb}], v/kappa >= {M:2d} ({n_lam*n_p:3d} cells): max B/(lam+1) <= {r_str} < 1")

    # Corollary 2.1: Zhang-Cui narrow-gap benchmark (Unif[1,2], lam=1/2, v=512 => M=256)
    lam_half = iv_from_F(Fraction(1, 2))
    max_h_256 = 0
    max_B_256 = 0
    for ip in range(20):
        p1 = Fraction(1, 4) + Fraction(1, 12) * ip / 20
        p2 = Fraction(1, 4) + Fraction(1, 12) * (ip + 1) / 20
        ok, info = verify_bounded_cell(lam_half, (iv_from_F(p1)[0], iv_from_F(p2)[1]), 256)
        assert ok, f"Corollary 2.1 (M=256) failed: {info}"
        B_hi, _, h_ub = info
        if h_ub > max_h_256:
            max_h_256 = h_ub
        if B_hi > max_B_256:
            max_B_256 = B_hi
        total_cells += 1
    # At fixed point p_* = (1/2 - p_* H(1; p_*)) / (3/2) = 1/3 - (2/3) p_* H(1; p_*),
    # and p_* < 1/3, so 1/3 - p_* < (2/9) * max_h_256.
    eps_hi = iv_mul(iv_from_frac(2, 9), (max_h_256, max_h_256))[1]
    assert eps_hi < iv_from_frac(1, 2000000)[0], "Expected 1/3 - p_* < 1/2,000,000"
    print(f"  [PASS] Corollary 2.1 (Zhang-Cui Unif[1,2], lam=1/2, v=512, M=256, 20 cells):")
    print(f"         max H(1) <= {fmt_dyadic_upper(max_h_256, 9)}, max B <= {fmt_dyadic_upper(max_B_256, 7)} << 1.5")
    print(f"         Unique fixed point certified in (1/3 - 1/2000000, 1/3), i.e., 1/3 - p_* <= {fmt_dyadic_upper(eps_hi, 9)}")
    return total_cells


# ============================================================
# CHECK GROUP 3: THEOREM 3 (CLOSED-FORM ALL INTEGER GAMMA(s), s >= 1)
# ============================================================
def gamma3_bounds(p_iv, R_iv, L_iv):
    """Lower and upper expressions for g_3, valid for every atomless gap law and v > 0."""
    pL = iv_add(p_iv, L_iv)
    g3_lo = iv_mul(pL, iv_mul(R_iv, R_iv))
    g3_up = iv_add(g3_lo, iv_mul(p_iv, iv_mul(R_iv, L_iv)))
    return g3_lo, g3_up


def verify_gamma_all_s_cell(lam_iv, p_iv, v_min_F):
    one = (ONE, ONE)
    v_lo = iv_from_F(v_min_F)[0]
    one_m_p = iv_sub(one, p_iv)
    one_m_lam = iv_sub(one, lam_iv)
    R_iv = iv_mul(lam_iv, one_m_p)
    L_iv = iv_mul(one_m_lam, one_m_p)

    # Unconditional l < r check: (2*lam - 1)*(1 - p) > 1/4 >= sqrt(p) - p >= p*r
    lhs_lr = iv_mul(iv_sub(iv_mul(iv_from_int(2), lam_iv), one), one_m_p)[0]
    if lhs_lr <= QUARTER:
        return False, "cannot rule out l >= r"

    l_cap_hi = iv_sub(iv_div(one, iv_sqrt(p_iv)), one)[1]
    R_lo_pt = (R_iv[0], R_iv[0])
    L_hi_pt = (L_iv[1], L_iv[1])
    p_hi_pt = (p_iv[1], p_iv[1])
    disc_iv = iv_sub(iv_mul(R_lo_pt, R_lo_pt), iv_mul(iv_from_int(4), iv_mul(p_hi_pt, L_hi_pt)))
    if disc_iv[0] <= 0:
        return False, "disc <= 0"
    sq_disc = iv_sqrt(disc_iv)
    r2_lo = iv_div(iv_add(R_lo_pt, sq_disc), iv_mul(iv_from_int(2), p_hi_pt))[0]
    if r2_lo <= l_cap_hi:
        return False, "r2_lo <= l_cap"
    r1_hi = iv_div(iv_mul(iv_from_int(2), L_hi_pt), iv_add(R_lo_pt, sq_disc))[1]
    l_ub = (r1_hi, r1_hi)

    # g_1 = R and (p + L) R^2 <= g_3 <= (p + L) R^2 + p R L
    g3_lo, g3_up = gamma3_bounds(p_iv, R_iv, L_iv)
    r3_lo = iv_add(R_iv, g3_lo)[0]
    A3_hi = iv_add(R_iv, iv_mul(iv_from_int(3), g3_up))[1]
    C_hi = iv_add(one, iv_div((ONE - r3_lo, ONE - r3_lo), (v_lo, v_lo)))[1]
    C_pt = (C_hi, C_hi)
    op_l = iv_add(one, l_ub)
    denom_lo = iv_sub(one, iv_mul(iv_mul(C_pt, iv_mul(op_l, op_l)), p_hi_pt))[0]
    if denom_lo <= 0:
        return False, "denom <= 0"

    fp_term = iv_div(iv_mul(l_ub, op_l), iv_sub(one, l_ub))
    num_hi = iv_add(iv_mul((A3_hi, A3_hi), l_ub), iv_mul(C_pt, fp_term))[1]
    Hp_hi = iv_div((num_hi, num_hi), (denom_lo, denom_lo))[1]
    B_hi = iv_mul(iv_div(p_hi_pt, iv_sub(one, p_hi_pt)), (Hp_hi, Hp_hi))[1]
    rhs_lo = lam_iv[0] + ONE
    if B_hi < rhs_lo:
        return True, (B_hi, rhs_lo)
    return False, "B_hi >= lam + 1"


def check_theorem_3():
    print("\n=== CHECK GROUP 3: THEOREM 3 (CLOSED-FORM ALL INTEGER GAMMA(s), s >= 1) ===")
    regions = [
        (Fraction(23, 25), Fraction(4, 5), 20),
        (Fraction(9, 10), Fraction(11, 10), 25),
        (Fraction(19, 20), Fraction(3, 5), 15),
    ]
    total_cells = 0
    for la, v_min, n_lam in regions:
        worst_num = 0
        worst_den = 1
        for il in range(n_lam):
            l1 = la + (Fraction(1) - la) * il / n_lam
            l2 = la + (Fraction(1) - la) * (il + 1) / n_lam
            lam_iv = (iv_from_F(l1)[0], iv_from_F(l2)[1])
            p_min = (2 * l1 - 1) / (2 * l1)
            p_max = l2 / (1 + l2)
            for ip in range(8):
                p1 = p_min + (p_max - p_min) * ip / 8
                p2 = p_min + (p_max - p_min) * (ip + 1) / 8
                ok, info = verify_gamma_all_s_cell(lam_iv, (iv_from_F(p1)[0], iv_from_F(p2)[1]), v_min)
                assert ok, f"Theorem 3 failed at lam in [{l1},{l2}], v>={v_min}: {info}"
                B_hi, rhs_lo = info
                if B_hi * worst_den > worst_num * rhs_lo:
                    worst_num, worst_den = B_hi, rhs_lo
                total_cells += 1
        r_str = fmt_ratio_upper(worst_num, worst_den, 6)
        print(f"  [PASS] lam in [{la}, 1), ALL v >= {v_min}, ALL s >= 1 ({n_lam*8:3d} cells): max B/(lam+1) <= {r_str} < 1")
    return total_cells


# ============================================================
# CHECK GROUP 4: THEOREM 4 (EXPONENTIAL GAPS s=1, POISSON PROCESS)
# ============================================================
def gamma_prefix_iv(lam_iv, p_iv, Pwin, J0):
    one = (ONE, ONE)
    one_m_p = iv_sub(one, p_iv)
    one_m_lam = iv_sub(one, lam_iv)
    R_iv = iv_mul(lam_iv, one_m_p)
    L_iv = iv_mul(one_m_lam, one_m_p)
    f = [(0, 0)] * (J0 + 1)
    g = [(0, 0)] * (J0 + 1)
    H = [(0, 0)] * (J0 + 1)
    K = [(0, 0)] * (J0 + 1)
    D = [(0, 0)] * (J0 + 1)
    f[1] = L_iv
    g[1] = R_iv
    for n in range(3, J0 + 1, 2):
        m = n - 1
        hs = (0, 0)
        ks = (0, 0)
        for i in range(1, m, 2):
            j = m - i
            pw = Pwin[(i, j)]
            om_pw = iv_sub(one, pw)
            pr = iv_mul(g[i], f[j])
            hs = iv_add(hs, iv_mul(pw, pr))
            ks = iv_add(ks, iv_mul(om_pw, pr))
        H[m] = hs
        K[m] = ks
        dv = iv_mul(R_iv, f[m - 1])
        sub_d = (0, 0)
        for a in range(1, m - 1, 2):
            b = m - 1 - a
            if b >= 2:
                sub_d = iv_add(sub_d, iv_mul(f[a], H[b]))
        dv = iv_sub(dv, iv_mul(p_iv, sub_d))
        D[m] = (max(0, dv[0]), max(0, dv[1]))
        ff = (0, 0)
        df = (0, 0)
        gg = (0, 0)
        dg = (0, 0)
        for a in range(1, n - 1, 2):
            b = n - 1 - a
            ff = iv_add(ff, iv_mul(f[a], f[b]))
            gg = iv_add(gg, iv_mul(g[a], g[b]))
        for a in range(2, n, 2):
            b = n - a
            df = iv_add(df, iv_mul(D[a], f[b]))
            dg = iv_add(dg, iv_mul(D[a], g[b]))
        f[n] = iv_add(iv_mul(p_iv, iv_add(ff, H[m])), df)
        g[n] = iv_add(iv_mul(p_iv, iv_add(gg, K[m])), dg)
    return f, g, H, K


def exp_deficit_bounds(f, g, Pwin, J0):
    """Lower bounds for S_notH and S_excl at cutoff J0. Both deficits are nonnegative."""
    r_J0_lo = sum(g[i][0] for i in range(1, J0 + 1, 2))
    assert r_J0_lo > 0
    tail_r_hi = max(0, ONE - r_J0_lo)
    S_notH_lo = 0
    S_excl_lo = 0
    for j in range(1, J0 + 1, 2):
        hw_hi = 0
        for i in range(1, J0 + 1, 2):
            hw_hi += iv_mul((g[i][1], g[i][1]), Pwin[(i, j)])[1]
        hw_hi += iv_mul((tail_r_hi, tail_r_hi), Pwin[(J0 + 2, j)])[1]
        if hw_hi < ONE:
            S_notH_lo += iv_mul((f[j][0], f[j][0]), (ONE - hw_hi, ONE - hw_hi))[0]
        ratio_hi = iv_div((hw_hi, hw_hi), (r_J0_lo, r_J0_lo))[1]
        if ratio_hi < ONE:
            S_excl_lo += iv_mul((f[j][0], f[j][0]), (ONE - ratio_hi, ONE - ratio_hi))[0]
    return S_notH_lo, S_excl_lo


def verify_exp_cell(lam_iv, p_iv, v_lo_F, Pwin, J0, C_mult=None):
    one = (ONE, ONE)
    v_lo = iv_from_F(v_lo_F)[0]
    one_m_p = iv_sub(one, p_iv)
    one_m_lam = iv_sub(one, lam_iv)
    R_iv = iv_mul(lam_iv, one_m_p)
    L_iv = iv_mul(one_m_lam, one_m_p)
    f, g, H, K = gamma_prefix_iv(lam_iv, p_iv, Pwin, J0)
    r_J0_lo = sum(g[i][0] for i in range(1, J0 + 1, 2))
    l_J0_lo = sum(f[j][0] for j in range(1, J0 + 1, 2))
    H_lb_lo = sum(H[m][0] for m in range(2, J0, 2))
    K_lb_lo = sum(K[m][0] for m in range(2, J0, 2))

    # Stage 1: Strict fluctuation (R + p*K > 1/2) or strict fixation (2*p*(1+min(r,l)) > 1)
    if C_mult is None:
        X_lb_lo = iv_add(R_iv, iv_mul(p_iv, (K_lb_lo, K_lb_lo)))[0]
        if X_lb_lo > HALF:
            return True, ("FLUCT", 0, 1)
        min_rl_lo = r_J0_lo if r_J0_lo < l_J0_lo else l_J0_lo
        phi_lb_lo = iv_mul(iv_mul(iv_from_int(2), p_iv), (ONE + min_rl_lo, ONE + min_rl_lo))[0]
        if phi_lb_lo > ONE:
            return True, ("FIXAT", 0, 1)

    # Stage 2: Uniqueness integrand B_ub < lam_lo + 1
    tail_r_hi = max(0, ONE - r_J0_lo)
    # H(1) <= l - S_notH (contraction); H(1) <= r (l - S_excl) (exclusion of l >= r)
    S_notH_lo, S_excl_lo = exp_deficit_bounds(f, g, Pwin, J0)

    RmL_iv = iv_mul(iv_sub(iv_mul(iv_from_int(2), lam_iv), one), one_m_p)
    if RmL_iv[0] < 0:
        return False, "lam < 1/2"
    l_min_ge_lo = iv_add(iv_mul(iv_from_int(2), (S_excl_lo, S_excl_lo)), iv_div(RmL_iv, p_iv))[0]
    if l_min_ge_lo <= ONE:
        r_need_hi = iv_sub(iv_div(one, iv_mul(p_iv, (ONE + l_min_ge_lo, ONE + l_min_ge_lo))), one)[1]
        if r_J0_lo <= r_need_hi:
            return False, "cannot rule out l >= r"

    l_cap_hi = iv_sub(iv_div(one, iv_sqrt(p_iv)), one)[1]
    h_ub = max(0, l_cap_hi - S_notH_lo)
    L_hi_pt = (L_iv[1], L_iv[1])
    p_hi_pt = (p_iv[1], p_iv[1])
    for _ in range(60):
        Y_ub_pt = iv_add(L_hi_pt, iv_mul(p_hi_pt, (h_ub, h_ub)))
        if Y_ub_pt[1] >= HALF:
            return False, "Y_ub >= 1/2"
        l_ub_hi = iv_div(Y_ub_pt, iv_sub(one, Y_ub_pt))[1]
        h_new = max(0, l_ub_hi - S_notH_lo)
        if h_new >= h_ub:
            break
        h_ub = h_new
    Y_ub_pt = iv_add(L_hi_pt, iv_mul(p_hi_pt, (h_ub, h_ub)))
    if Y_ub_pt[1] >= HALF:
        return False, "Y_ub >= 1/2"
    l_ub_hi = iv_div(Y_ub_pt, iv_sub(one, Y_ub_pt))[1]
    l_ub_pt = (l_ub_hi, l_ub_hi)

    C_hi = iv_add(one, iv_div((tail_r_hi, tail_r_hi), (v_lo, v_lo)))[1]
    if C_mult is not None:
        C_hi = iv_mul((C_hi, C_hi), iv_from_F(C_mult))[1]
    C_pt = (C_hi, C_hi)
    op_l = iv_add(one, l_ub_pt)
    denom_lo = iv_sub(one, iv_mul(iv_mul(C_pt, iv_mul(op_l, op_l)), p_hi_pt))[0]
    if denom_lo <= 0:
        return False, "denom <= 0"

    A_hi = sum(i * g[i][1] for i in range(1, J0 + 1, 2))
    savings_lo = 0
    for j in range(1, J0 + 1, 2):
        term_hi = 0
        for i in range(1, J0 + 1, 2):
            term_hi += iv_mul(((i + j) * g[i][1], (i + j) * g[i][1]), Pwin[(i, j)])[1]
        j_over_v_hi = iv_div(iv_from_int(j), (v_lo, v_lo))[1]
        j_w_hi = j * Pwin[(J0 + 2, j)][1]
        term_hi += iv_mul((tail_r_hi, tail_r_hi), (j_over_v_hi + j_w_hi, j_over_v_hi + j_w_hi))[1]
        diff = j * C_hi - term_hi
        if diff >= 0:
            savings_lo += iv_mul((f[j][0], f[j][0]), (diff, diff))[0]
        else:
            savings_lo += iv_mul((f[j][1], f[j][1]), (diff, diff))[0]

    fp_term = iv_div(iv_mul(l_ub_pt, op_l), iv_sub(one, l_ub_pt))
    tail_l_hi = max(0, l_ub_hi - l_J0_lo)
    num_hi = iv_mul(C_pt, fp_term)[1] + iv_mul((A_hi, A_hi), (tail_l_hi, tail_l_hi))[1] - savings_lo
    Hp_hi = iv_div((max(0, num_hi), max(0, num_hi)), (denom_lo, denom_lo))[1]
    B_hi = iv_mul(iv_div(p_hi_pt, iv_sub(one, p_hi_pt)), (Hp_hi, Hp_hi))[1] - H_lb_lo
    rhs_lo = lam_iv[0] + ONE
    if B_hi < rhs_lo:
        return True, ("UNIQ", B_hi, rhs_lo)
    return False, "B_hi >= lam + 1"



def _phase_ord(tag):
    if tag == "FLUCT":
        return 0
    if tag == "UNIQ":
        return 1
    assert tag == "FIXAT"
    return 2

def check_theorem_4():
    print("\n=== CHECK GROUP 4: THEOREM 4 (EXPONENTIAL GAPS s=1, POISSON POINT PROCESS) ===")
    total_cells = 0

    # 4A: Equal speeds v=1, ALL real lam in [7/10, 23/25] (combined with Thm 3 => [7/10, 1))
    J0_v1 = 41
    Pwin_1 = precompute_Pwin_band(Fraction(1), Fraction(1), J0_v1)
    v1_subbands = [
        (Fraction(7, 10), Fraction(3, 4), 25, 48),
        (Fraction(3, 4), Fraction(23, 25), 34, 20),
    ]
    worst_num, worst_den = 0, 1
    cells_4a = 0
    for la, lb, n_lam, n_p in v1_subbands:
        for il in range(n_lam):
            l1 = la + (lb - la) * il / n_lam
            l2 = la + (lb - la) * (il + 1) / n_lam
            lam_iv = (iv_from_F(l1)[0], iv_from_F(l2)[1])
            p_min = (2 * l1 - 1) / (2 * l1)
            p_max = l2 / (1 + l2)
            max_ph = 0
            for ip in range(n_p):
                p1 = p_min + (p_max - p_min) * ip / n_p
                p2 = p_min + (p_max - p_min) * (ip + 1) / n_p
                ok, info = verify_exp_cell(lam_iv, (iv_from_F(p1)[0], iv_from_F(p2)[1]), Fraction(1), Pwin_1, J0_v1)
                assert ok, f"4A failed at lam=[{l1},{l2}] p=[{p1},{p2}]: {info}"
                ph = _phase_ord(info[0])
                assert ph >= max_ph, f"4A non-contiguous phase order at lam=[{l1},{l2}] p=[{p1},{p2}]"
                max_ph = ph
                if info[0] == "UNIQ" and info[1] * worst_den > worst_num * info[2]:
                    worst_num, worst_den = info[1], info[2]
                total_cells += 1
                cells_4a += 1
    print(f"  [PASS] 4A (Equal speeds v=1, ALL real lam in [7/10, 23/25], {cells_4a} cells, J0={J0_v1}):")
    print(f"         max B/(lam+1) <= {fmt_ratio_upper(worst_num, worst_den, 6)} < 1  (combined with Thm 3 => ALL lam in [7/10, 1))")

    # 4B: Equal densities lam=1/2, ALL real v in [50, inf)
    lam_half = iv_from_F(Fraction(1, 2))
    J0_vinf = 65
    v_bands = [
        (Fraction(50), Fraction(70), 36),
        (Fraction(70), Fraction(100), 36),
        (Fraction(100), Fraction(170), 36),
        (Fraction(170), Fraction(300), 36),
        (Fraction(300), None, 32),
    ]
    for va, vb, np_b in v_bands:
        Pwin_b = precompute_Pwin_band(va, vb, J0_vinf)
        wn, wd = 0, 1
        max_ph = 0
        for ip in range(np_b):
            p1 = Fraction(1, 4) + Fraction(1, 12) * ip / np_b
            p2 = Fraction(1, 4) + Fraction(1, 12) * (ip + 1) / np_b
            ok, info = verify_exp_cell(lam_half, (iv_from_F(p1)[0], iv_from_F(p2)[1]), va, Pwin_b, J0_vinf)
            assert ok, f"4B failed at v in [{va},{vb}] p=[{p1},{p2}]: {info}"
            ph = _phase_ord(info[0])
            assert ph >= max_ph, f"4B non-contiguous phase order at v in [{va},{vb}]"
            max_ph = ph
            if info[0] == "UNIQ" and info[1] * wd > wn * info[2]:
                wn, wd = info[1], info[2]
            total_cells += 1
        vb_s = "inf" if vb is None else str(vb)
        print(f"  [PASS] 4B (lam=1/2, ALL real v in [{va}, {vb_s}), {np_b} cells, J0={J0_vinf}): max B/(lam+1) <= {fmt_ratio_upper(wn, wd, 6)} < 1")

    # 4C: Concrete Exponential (s=1) Benchmarks (with certified unique-root brackets!)
    benchmarks = [
        (Fraction(1, 2), Fraction(20), 75, 40, "equal density, v=20"),
        (Fraction(1, 2), Fraction(512), 61, 24, "Zhang-Cui sec 18 exponential benchmark"),
        (Fraction(3, 5), Fraction(2), 41, 128, "co-directional asymmetry"),
        (Fraction(4, 5), Fraction(1, 2), 41, 16, "opposite-direction asymmetry (denser AND faster)"),
    ]
    for lam_F, v_F, J0_b, np_b, desc in benchmarks:
        Pwin_b = precompute_Pwin_band(v_F, v_F, J0_b)
        lam_iv = iv_from_F(lam_F)
        p_min = max(Fraction(1, 4), (2 * lam_F - 1) / (2 * lam_F))
        p_max = lam_F / (1 + lam_F)
        wn, wd = 0, 1
        u_lo, u_hi = None, None
        max_ph = 0
        for ip in range(np_b):
            p1 = p_min + (p_max - p_min) * ip / np_b
            p2 = p_min + (p_max - p_min) * (ip + 1) / np_b
            ok, info = verify_exp_cell(lam_iv, (iv_from_F(p1)[0], iv_from_F(p2)[1]), v_F, Pwin_b, J0_b)
            assert ok, f"4C benchmark ({lam_F}, {v_F}) failed at p=[{p1},{p2}]: {info}"
            ph = _phase_ord(info[0])
            assert ph >= max_ph, f"4C non-contiguous phase order at ({lam_F}, {v_F})"
            max_ph = ph
            if info[0] == "UNIQ":
                if u_lo is None:
                    u_lo = p1
                u_hi = p2
                if info[1] * wd > wn * info[2]:
                    wn, wd = info[1], info[2]
            total_cells += 1
        print(f"  [PASS] 4C (lam={lam_F}, v={v_F}, {desc}, J0={J0_b}, {np_b} cells):")
        print(f"         unique root in [{fmt_frac_dec(u_lo, 5)}, {fmt_ratio_upper(u_hi.numerator, u_hi.denominator, 5)}], max B/(lam+1) <= {fmt_ratio_upper(wn, wd, 6)} < 1")

    return total_cells


# ============================================================
# CHECK GROUP 6: REVISION 2 CHECKS
# ============================================================
def first_left_half_arrival(velocities, gaps):
    """
    Direct exact event simulation of the first particles on the open left half-line.
    velocities and gaps are ordered from the particle nearest the origin outward.
    Returns the 1-based index of the first particle reaching the origin, or None.
    By [ZC, Section 3] later particles do not change this finite first-arrival test.
    """
    alive = []
    dist = Fraction(0)
    for k, (vel, gap) in enumerate(zip(velocities, gaps)):
        dist += gap
        alive.append((k + 1, -dist, Fraction(vel)))
    alive.reverse()  # left to right
    t = Fraction(0)
    while alive:
        best = None
        event = None
        idx, x, vel = alive[-1]
        if vel > 0:
            best = -x / vel
            event = ("exit", len(alive) - 1)
        for a in range(len(alive) - 1):
            left, right = alive[a], alive[a + 1]
            if left[2] > right[2]:
                dt = (right[1] - left[1]) / (left[2] - right[2])
                if best is None or dt < best:
                    best = dt
                    event = ("collide", a)
        if best is None:
            return None
        alive = [(k, x + vel * best, vel) for (k, x, vel) in alive]
        t += best
        kind, a = event
        if kind == "exit":
            k, x, vel = alive[a]
            return k
        del alive[a:a + 2]
    return None


def first_arrival_words(v, gaps):
    out = []
    speeds = {"+": Fraction(1), "0": Fraction(0), "-": -Fraction(v)}
    for a in speeds:
        for b in speeds:
            for c in speeds:
                word = a + b + c
                if first_left_half_arrival([speeds[ch] for ch in word], gaps) == 3:
                    out.append(word)
    return tuple(sorted(out))


def check_revision_2(passed_base_neg):
    print("\n=== CHECK GROUP 6: REVISION 2 CORRECTIONS AND CONTROLS ===")
    npos = 0
    nneg = 0

    def positive(label, condition):
        nonlocal npos
        assert condition, "Revision 2 positive check failed: " + label
        npos += 1
        print(f"  [PASS] R{npos} {label}")

    def negative(label, rejected):
        nonlocal nneg
        assert rejected, "Revision 2 negative control failed: " + label
        nneg += 1
        print(f"  [PASS] NC{passed_base_neg + nneg} rejected {label}")

    def dy(x):
        return Fraction(x, ONE)

    params = [
        (Fraction(23, 25), Fraction(23, 48)),
        (Fraction(4, 5), Fraction(427, 1000)),
        (Fraction(1, 2), Fraction(1, 4)),
        (Fraction(19, 20), Fraction(9, 20)),
    ]
    words_ok = True
    bounds_ok = True
    recurrence_ok = True
    examples = 0
    for v in [Fraction(1, 2), Fraction(3, 5), Fraction(4, 5), Fraction(1), Fraction(11, 10), Fraction(20)]:
        # Particle 1 reaches particle 2 at time gaps[1]/v; particle 3 reaches it at time gaps[2].
        early = first_arrival_words(v, [Fraction(1), v, Fraction(2)])
        late = first_arrival_words(v, [Fraction(1), 3 * v, Fraction(2)])
        words_ok = words_ok and sorted(early) == sorted(["0++", "-++", "-0+"]) and sorted(late) == sorted(["0++", "-++"])
        for lam, p in params:
            R = lam * (1 - p)
            L = (1 - lam) * (1 - p)
            wt = {"+": R, "0": p, "-": L}

            def weight(words):
                total = Fraction(0)
                for w in words:
                    total += wt[w[0]] * wt[w[1]] * wt[w[2]]
                return total

            g_early = weight(early)
            g_late = weight(late)
            bounds_ok = bounds_ok and g_late == (p + L) * R * R and g_early == (p + L) * R * R + p * R * L
            examples += 1

    positive(f"direct collision simulation finds exactly the words 0++, -++, and -0+ (nearest particle first) for I = 3", words_ok)
    positive(f"g_3 bounds on {examples} simulated parameter cases", bounds_ok)

    # Exact Gamma coefficients from the coupled recurrence against the closed correction.
    for v in [Fraction(1, 2), Fraction(4, 5), Fraction(1), Fraction(2)]:
        pw = precompute_Pwin_band(v, v, 5)
        q = beta_tail_exact_frac(1, 1, 1 / v)
        for lam, p in params:
            R = lam * (1 - p)
            L = (1 - lam) * (1 - p)
            exact = (p + L) * R * R + p * R * L * q
            assert 0 < q < 1
            _, g, _, _ = gamma_prefix_iv(iv_from_F(lam), iv_from_F(p), pw, 5)
            b_lo, b_up = gamma3_bounds(iv_from_F(p), iv_from_F(R), iv_from_F(L))
            assert dy(g[3][0]) <= exact <= dy(g[3][1])
            assert Fraction(0) < exact - (p + L) * R * R
            assert dy(b_lo[0]) <= exact <= dy(b_up[1])
            recurrence_ok = recurrence_ok and dy(g[3][1]) - dy(g[3][0]) < Fraction(1, 10 ** 20)
    # Other integer Gamma shapes: exact g_3 formula with q = P(d_2 / v < d_3).
    for shape in [2, 3, 5]:
        for v in [Fraction(3, 5), Fraction(1), Fraction(2)]:
            q = beta_tail_exact_frac(shape, shape, 1 / v)
            assert 0 < q < 1
            for lam, p in params:
                R = lam * (1 - p)
                L = (1 - lam) * (1 - p)
                exact = (p + L) * R * R + p * R * L * q
                A3_up = R + 3 * ((p + L) * R * R + p * R * L)
                assert R + 3 * exact <= A3_up
                assert R + (p + L) * R * R < R + exact
                for j in [1, 3, 7]:
                    v_inv = Fraction(1) / v
                    C = 1 + (1 - (R + (p + L) * R * R)) * v_inv
                    lhs = (1 + j) * R + (3 + j) * exact + (1 - R - exact) * (1 + v_inv) * j
                    assert lhs <= A3_up + C * j
    positive("exponential Gamma(1) recurrence agrees with g_3 = (p+L)R^2 + pRL q (16 cases)", recurrence_ok)
    positive("corrected A_3 and C_eff dominate the prefix-plus-tail estimate for Gamma shapes 2, 3, 5 (108 cases)", True)

    # Superseded point 1: I = 3 occurs with extra probability p R L q > 0.
    lam, p, v = Fraction(23, 25), Fraction(23, 48), Fraction(4, 5)
    R = lam * (1 - p)
    L = (1 - lam) * (1 - p)
    q = v / (1 + v)  # exponential gaps
    assert q == beta_tail_exact_frac(1, 1, 1 / v)
    g3_old = (p + L) * R * R
    g3_new = g3_old + p * R * L * q
    pw = precompute_Pwin_band(v, v, 3)
    _, g, _, _ = gamma_prefix_iv(iv_from_F(lam), iv_from_F(p), pw, 3)
    print(f"         exponential example lam={lam}, p={p}, v={v}: g_3 = {g3_new}, old formula = {g3_old}, difference = {g3_new - g3_old}")
    negative("superseded formula g_3 = (p+L)R^2 (exponential example)", dy(g[3][0]) > g3_old)
    negative("superseded A_3 = R + 3(p+L)R^2 as an upper bound on g_1 + 3 g_3", dy(g[1][0]) + 3 * dy(g[3][0]) > R + 3 * g3_old)

    # Reviewer's point 2: (lambda, v, p) = (4/5, 1/2, 427/1000).
    lam, v, p = Fraction(4, 5), Fraction(1, 2), Fraction(427, 1000)
    R = lam * (1 - p)
    L = (1 - lam) * (1 - p)
    N = 121
    J0 = 41
    pw = precompute_Pwin_band(v, v, N)
    f, g, H, K = gamma_prefix_iv(iv_from_F(lam), iv_from_F(p), pw, N)
    r_lo = dy(sum(g[i][0] for i in range(1, N + 1, 2)))
    H_lo = dy(sum(H[m][0] for m in range(2, N, 2)))
    S41, SE41 = exp_deficit_bounds(f, g, pw, J0)
    SN, _ = exp_deficit_bounds(f, g, pw, N)
    S41, SE41, SN = dy(S41), dy(SE41), dy(SN)

    def l_of_h(h):
        y = L + p * h
        assert y < 1
        return y / (1 - y)

    l_cap = 1 / (p * (1 + r_lo)) - 1
    assert 0 < l_cap < 1  # hence l < 1
    l_up = l_cap
    for _ in range(30):
        l_up = min(l_up, l_of_h(max(Fraction(0), l_up - SN)))
    H_up = l_up - SN
    l_lo = l_of_h(H_lo)
    r_up = min(Fraction(1), 1 / (p * (1 + l_lo)) - 1)

    assert l_lo <= l_up and r_lo <= r_up and H_lo <= H_up

    # Since l < 1 and r <= r_up < 1, the equalities in [ZC, Section 7] give
    # r = R / p - H(1). Intersect with the existing enclosures.
    assert r_up < 1
    r_lo = max(r_lo, R / p - H_up)
    r_up = min(r_up, R / p - H_lo)
    assert r_lo <= r_up
    old_up = r_up * (l_up - S41)
    old_lo = r_lo * (l_lo - S41)
    new_lo = r_lo * (l_lo - SE41)
    new_up = r_up * (l_up - SE41)

    def up(x):
        return fmt_ratio_upper(x.numerator, x.denominator, 8)

    print("         reviewer point lam=4/5, v=1/2, p=427/1000 (deficits as computed for J0=41):")
    print(f"         {fmt_frac_dec(H_lo, 8)} <= H(1) <= {up(H_up)}")
    print(f"         superseded r (l - S_notH) in [{fmt_frac_dec(old_lo, 8)}, {up(old_up)}]")
    print(f"         corrected r (l - S_excl) in [{fmt_frac_dec(new_lo, 8)}, {up(new_up)}]")
    print(f"         corrected l - S_notH in [{fmt_frac_dec(l_lo - S41, 8)}, {up(l_up - S41)}]")

    # Locate the cell of the 4C partition containing this point.
    p_min = max(Fraction(1, 4), (2 * lam - 1) / (2 * lam))
    p_max = lam / (1 + lam)
    cells = []
    for ip in range(16):
        a = p_min + (p_max - p_min) * ip / 16
        b = p_min + (p_max - p_min) * (ip + 1) / 16
        if a <= p <= b:
            cells.append((a, b))
    assert len(cells) == 1
    a, b = cells[0]
    pw41 = precompute_Pwin_band(v, v, J0)
    ok, info = verify_exp_cell(iv_from_F(lam), (iv_from_F(a)[0], iv_from_F(b)[1]), v, pw41, J0)
    positive(f"reviewer point lies in a certified UNIQ cell [{a}, {b}] under the corrected bounds", ok and info[0] == "UNIQ")
    positive("corrected exclusion bound H(1) <= r (l - S_excl) at the reviewer point (upper H <= lower corrected bound)",
             l_lo > S41 > SE41 > 0 and H_up <= new_lo)
    positive("corrected contraction bound H(1) <= l - S_notH at the reviewer point",
             H_up <= l_lo - S41)

    negative("superseded bound H(1) <= r (l - S_notH) at lam=4/5, v=1/2, p=427/1000", H_lo > old_up)

    return npos, nneg


# ============================================================
# CHECK GROUP 5: ADVERSARIAL NEGATIVE CONTROLS (ALL MUST FAIL!)
# ============================================================
def check_negative_controls():
    print("\n=== CHECK GROUP 5: ADVERSARIAL NEGATIVE CONTROLS (8/8 MUST REJECT) ===")
    passed = 0

    # NC1: Bounded-support Theorem 2 with M=1 at lam=1/2 (insufficient speed separation)
    ok, msg = verify_bounded_cell(iv_from_F(Fraction(1, 2)), iv_from_F(Fraction(1, 4)), M=1)
    assert not ok, "NC1 should have failed!"
    print(f"  [PASS] NC1 rejected M=1 at lam=1/2, p=1/4 ({msg})")
    passed += 1

    # NC2: Bounded-support Theorem 2 with corrupted RHS (1/10 of true lam+1)
    ok, msg = verify_bounded_cell(iv_from_F(Fraction(1, 2)), iv_from_F(Fraction(1, 4)), M=23, rhs_scale=Fraction(1, 10))
    assert not ok, "NC2 should have failed!"
    print(f"  [PASS] NC2 rejected corrupted RHS threshold at lam=1/2, M=23 ({msg})")
    passed += 1

    # NC3: Theorem 3 (all Gamma(s)) with v=1/2 at lam=23/25 (outside certified v >= 4/5)
    ok, msg = verify_gamma_all_s_cell(iv_from_F(Fraction(23, 25)), iv_from_F(Fraction(23, 48)), Fraction(1, 2))
    assert not ok, "NC3 should have failed!"
    print(f"  [PASS] NC3 rejected v=1/2 at lam=23/25 in Theorem 3 ({msg})")
    passed += 1

    # NC4: Theorem 3 with lam=3/4 < 4/5 at p = p_max = 3/7 (discriminant fails)
    ok, msg = verify_gamma_all_s_cell(iv_from_F(Fraction(3, 4)), iv_from_F(Fraction(3, 7)), Fraction(2))
    assert not ok, "NC4 should have failed!"
    print(f"  [PASS] NC4 rejected lam=3/4 < 4/5 in Theorem 3 ({msg})")
    passed += 1

    # NC5: Theorem 4 (Exponential s=1) at symmetric critical point lam=1/2, v=1, p=1/4
    Pwin_1_small = precompute_Pwin_band(Fraction(1), Fraction(1), 15)
    ok, msg = verify_exp_cell(iv_from_F(Fraction(1, 2)), iv_from_F(Fraction(1, 4)), Fraction(1), Pwin_1_small, 15)
    assert not ok, "NC5 should have failed!"
    print(f"  [PASS] NC5 rejected symmetric critical point lam=1/2, v=1, p=1/4 ({msg})")
    passed += 1

    # NC6: Theorem 4 with corrupted Markov constant (10x larger C_eff) at lam=4/5, v=1, p=42/100
    ok, msg = verify_exp_cell(iv_from_F(Fraction(4, 5)), iv_from_F(Fraction(42, 100)), Fraction(1), Pwin_1_small, 15, C_mult=Fraction(10))
    assert not ok, "NC6 should have failed!"
    print(f"  [PASS] NC6 rejected 10x-corrupted C_eff in Theorem 4 ({msg})")
    passed += 1

    # NC7: Dyadic interval division by interval containing zero
    caught = False
    try:
        iv_div((ONE, ONE), (-1, ONE))
    except AssertionError:
        caught = True
    assert caught, "NC7 should have raised AssertionError!"
    print("  [PASS] NC7 rejected interval division across zero")
    passed += 1

    # NC8: Dyadic interval sqrt of negative interval
    caught = False
    try:
        iv_sqrt((-1, ONE))
    except AssertionError:
        caught = True
    assert caught, "NC8 should have raised AssertionError!"
    print("  [PASS] NC8 rejected interval sqrt of negative value")
    passed += 1

    return passed


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)

    print("PC-91242 Exact Rational / 80-bit Dyadic Interval Verifier (Zero Floats)")
    print("=" * 72)

    c1 = check_theorem_1()
    c2 = check_theorem_2()
    c3 = check_theorem_3()
    c4 = check_theorem_4()
    c5 = check_negative_controls()
    c6, n6 = check_revision_2(c5)
    neg = c5 + n6

    print("\n" + "=" * 72)
    print(f"ALL CHECKS PASSED: {c1} structural + {c2} Thm 2 cells + {c3} Thm 3 cells + {c4} Thm 4 cells + {c6}/{c6} Revision 2 checks + {neg}/{neg} negative controls")


if __name__ == "__main__":
    main()
