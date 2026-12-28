#!/usr/bin/env python3
"""
Standalone zero-float exact verifier for Physics Commons PC-91286 (Issue #11453).

All arithmetic uses exact Python integers, fractions.Fraction, and outward-rounded
96-bit dyadic rational interval arithmetic (scale 2^96). Zero floating-point
literals, zero floating-point operations, and zero third-party imports.

Fail-closed under Python -O (exits with code 2 when __debug__ is False).
"""

import sys
from fractions import Fraction
from math import isqrt

if not __debug__:
    sys.stderr.write("FAIL-CLOSED: python -O disables assertions; refusing to verify.\n")
    sys.exit(2)

# =============================================================================
# 1. Exact 96-bit outward-rounded dyadic rational interval arithmetic
# =============================================================================

P = 96
ONE = 1 << P


def ceil_div(a, b):
    assert b > 0
    return -((-a) // b)


def isqrt_lo(x_scaled):
    if x_scaled <= 0:
        return 0
    return isqrt(x_scaled << P)


def isqrt_hi(x_scaled):
    if x_scaled <= 0:
        return 0
    v = x_scaled << P
    r = isqrt(v)
    return r if r * r == v else r + 1


def iv_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def iv_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def iv_mul(x, y):
    prods = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return (min(prods) >> P, -((-max(prods)) >> P))


def iv_div(x, y):
    assert y[0] > 0 and x[0] >= 0
    return ((x[0] << P) // y[1], ceil_div(x[1] << P, y[0]))


def iv_from_frac(num, den):
    assert den > 0
    return ((num << P) // den, ceil_div(num << P, den))


def iv_sqrt(x):
    assert x[0] >= 0
    return (isqrt_lo(x[0]), isqrt_hi(x[1]))


def iv_scale_int(x, k):
    if k >= 0:
        return (x[0] * k, x[1] * k)
    return (x[1] * k, x[0] * k)


def fmt_dec(scaled_val, digits=8, round_up=False):
    """Format scaled_val / 2^P as a decimal string without using float."""
    neg = scaled_val < 0
    v = -scaled_val if neg else scaled_val
    pow10 = 10 ** digits
    if round_up:
        if neg:
            q = (v * pow10) >> P
        else:
            q = ceil_div(v * pow10, ONE)
    else:
        if neg:
            q = ceil_div(v * pow10, ONE)
        else:
            q = (v * pow10) >> P
    int_part = q // pow10
    frac_part = q % pow10
    sign = "-" if neg and q != 0 else ""
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


def fmt_iv(iv, digits=8):
    return f"[{fmt_dec(iv[0], digits, False)}, {fmt_dec(iv[1], digits, True)}]"


# =============================================================================
# 2. Certified elementary functions (pi, cos/sin, log, exp, AGM)
# =============================================================================

def iv_atan_inv(m, terms):
    lo = 0
    hi = 0
    mpow = m
    m2 = m * m
    for k in range(terms):
        denom = (2 * k + 1) * mpow
        t_lo = ONE // denom
        t_hi = ceil_div(ONE, denom)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        mpow *= m2
    rem = ceil_div(ONE, (2 * terms + 1) * mpow)
    return (lo - rem, hi + rem)


PI_IV = iv_sub(
    iv_scale_int(iv_atan_inv(5, 60), 16),
    iv_scale_int(iv_atan_inv(239, 30), 4),
)


def iv_atanh_small(u_iv, terms=55):
    """Exact interval for atanh(u) with 0 <= u <= 1/3."""
    assert 0 <= u_iv[0] and 3 * u_iv[1] <= ONE + 4
    u2 = iv_mul(u_iv, u_iv)
    pow_u = u_iv
    acc = u_iv
    for k in range(1, terms):
        pow_u = iv_mul(pow_u, u2)
        t = (pow_u[0] // (2 * k + 1), ceil_div(pow_u[1], 2 * k + 1))
        acc = iv_add(acc, t)
    # Tail <= pow_u[1] * u2[1] / ((2*terms+1)*(1 - u2[1])) <= 2 * pow_u[1] * u2[1]
    tail = 2 * ceil_div(pow_u[1] * u2[1], ONE) + 2
    return (acc[0], acc[1] + tail)


LOG2_IV = iv_scale_int(iv_atanh_small(iv_from_frac(1, 3), 50), 2)


def log_scalar_iv(val):
    """Certified interval for log(val / 2^P) for exact integer val > 0."""
    assert val > 0
    k = 0
    v = val
    while v < (ONE >> 1):
        v <<= 1
        k += 1
    while v > ONE:
        v >>= 1
        k -= 1
    u_iv = iv_div((ONE - v, ONE - v), (ONE + v, ONE + v))
    at_u = iv_atanh_small(u_iv, 55)
    # log(val/ONE) = -2 * at_u - k * log(2)
    res_lo = -2 * at_u[1] - (k * LOG2_IV[1] if k >= 0 else k * LOG2_IV[0])
    res_hi = -2 * at_u[0] - (k * LOG2_IV[0] if k >= 0 else k * LOG2_IV[1])
    return (res_lo, res_hi)


def iv_log(x_iv):
    assert x_iv[0] > 0
    return (log_scalar_iv(x_iv[0])[0], log_scalar_iv(x_iv[1])[1])


def iv_exp_pos(x_iv, terms=45):
    """Certified interval for exp(x) with 0 <= x <= 5."""
    assert x_iv[0] >= 0 and x_iv[1] <= 5 * ONE
    acc = (ONE, ONE)
    term = (ONE, ONE)
    for k in range(1, terms):
        term = iv_mul(term, x_iv)
        term = (term[0] // k, ceil_div(term[1], k))
        acc = iv_add(acc, term)
    # For terms >= 45 and x <= 5: ratio x/(terms+1) < 1/9, tail < 2 * next term
    nxt = iv_mul(term, x_iv)
    tail = ceil_div(2 * nxt[1], terms) + 2
    return (acc[0], acc[1] + tail)


def iv_exp_neg(x_iv):
    """Certified interval for exp(-x) with 0 <= x <= 5."""
    ep = iv_exp_pos(x_iv)
    return iv_div((ONE, ONE), ep)


def cos_sin_point(x_int):
    """Certified intervals for cos(x), sin(x) for x = x_int / 2^P in [0, pi]."""
    s = 6
    y_iv = (x_int >> s, ceil_div(x_int, 1 << s))
    y2 = iv_mul(y_iv, y_iv)
    c_iv = (ONE, ONE)
    s_iv = y_iv
    y_pow = (ONE, ONE)
    fact = 1
    for k in range(1, 10):
        y_pow = iv_mul(y_pow, y2)
        fact *= (2 * k - 1) * (2 * k)
        term_c = (y_pow[0] // fact, ceil_div(y_pow[1], fact))
        if k % 2 == 1:
            c_iv = iv_sub(c_iv, term_c)
        else:
            c_iv = iv_add(c_iv, term_c)
        y_odd = iv_mul(y_pow, y_iv)
        fact_odd = fact * (2 * k + 1)
        term_s = (y_odd[0] // fact_odd, ceil_div(y_odd[1], fact_odd))
        if k % 2 == 1:
            s_iv = iv_sub(s_iv, term_s)
        else:
            s_iv = iv_add(s_iv, term_s)
    c_iv = (c_iv[0] - 2, c_iv[1] + 2)
    s_iv = (s_iv[0] - 2, s_iv[1] + 2)
    for _ in range(s):
        c2 = iv_mul(c_iv, c_iv)
        s2 = iv_mul(s_iv, s_iv)
        cs = iv_mul(c_iv, s_iv)
        c_iv = iv_sub(c2, s2)
        s_iv = (2 * cs[0], 2 * cs[1])
    return c_iv, s_iv


def iv_psi_from_T(T_iv):
    """Certified interval for Psi(T) = sqrt(T) / AGM(1, sqrt(T)) for T in (0, 1]."""
    assert T_iv[0] > 0 and T_iv[1] <= ONE
    t_lo = isqrt_lo(T_iv[0])
    t_hi = isqrt_hi(T_iv[1])
    # Upper bound uses monotonicity in t and b_n <= AGM(1, t_hi)
    a_lo, b_lo = ONE, min(ONE, t_hi)
    for _ in range(7):
        a_next = (a_lo + b_lo) >> 1
        b_next = isqrt_lo((a_lo * b_lo) >> P)
        a_lo, b_lo = a_next, b_next
    psi_hi = min(ONE, ceil_div(min(ONE, t_hi) << P, b_lo))
    # Lower bound uses monotonicity in t and AGM(1, t_lo) <= a_n
    a_hi, b_hi = ONE, t_lo
    for _ in range(7):
        a_next = ceil_div(a_hi + b_hi, 2)
        b_next = isqrt_hi(ceil_div(a_hi * b_hi, ONE))
        a_hi, b_hi = a_next, b_next
    psi_lo = (t_lo << P) // a_hi
    return (psi_lo, psi_hi)


# =============================================================================
# 3. Exact polynomial recurrence & quadrature certification for Theorem 1
# =============================================================================

def build_poly_pq(runs):
    """Exact integer polynomials p = 3^J A_J, q = 3^J B_J for runs [l_2,...,l_J]."""
    J = len(runs) + 1
    p = [3]
    q = [1]
    for l in runs:
        assert l >= 1
        deg_new = max(len(p) - 1, len(q) - 1 + l)
        p_new = [0] * (deg_new + 1)
        q_new = [0] * (deg_new + 1)
        for i, v in enumerate(p):
            p_new[i] += 3 * v
            q_new[i] += v
        for i, v in enumerate(q):
            p_new[i + l] -= v
            q_new[i + l] -= 3 * v
        p, q = p_new, q_new
    return J, p, q


def certify_bar_psi_word(runs, M):
    """
    Certify exact interval for bar_Psi(W) = (1/pi) int_0^pi Psi(T_W(phi)) dphi
    and C_ub(W) = J / (-log bar_Psi(W)).
    """
    J, p, q = build_poly_pq(runs)
    assert J % 2 == 0
    d = len(p) - 1
    assert p[0] == 3 ** J

    c = [0] * (d + 1)
    for k in range(d + 1):
        s = 0
        for j in range(d - k + 1):
            s += p[j] * p[j + k]
        c[k] = s

    # Exact Laurent identity: |p(z)|^2 - |q(z)|^2 == 8^J identically
    h8 = 8 ** J
    for k in range(d + 1):
        sq = 0
        for j in range(d - k + 1):
            sq += q[j] * q[j + k]
        assert c[k] - sq == (h8 if k == 0 else 0)

    # Exact z = 1 identity: q(1) == 0 and p(1)^2 == 8^J
    assert sum(q) == 0
    assert sum(p) ** 2 == h8

    M2 = 2 * sum(k * k * abs(c[k]) for k in range(1, d + 1))
    h_hi = ceil_div(PI_IV[1], 2 * M)
    h2_hi = ceil_div(h_hi * h_hi, ONE)
    quad_rem = ceil_div(h2_hi * M2, 2)

    h8_scaled = h8 << P
    psi_hi_sum = 0
    psi_lo_sum = 0
    capped = 0

    for m in range(M):
        phi_lo = ((2 * m + 1) * PI_IV[0]) // (2 * M)
        phi_hi = ceil_div((2 * m + 1) * PI_IV[1], 2 * M)
        c1_iv, s1_iv = cos_sin_point(phi_lo)
        dphi = phi_hi - phi_lo
        c1_mid = (c1_iv[0] + c1_iv[1]) >> 1
        s1_mid = (s1_iv[0] + s1_iv[1]) >> 1
        err1 = max(
            c1_iv[1] - c1_mid,
            c1_mid - c1_iv[0],
            s1_iv[1] - s1_mid,
            s1_mid - s1_iv[0],
        ) + dphi + 1
        eta = 2 * err1

        ck = ONE
        sk = 0
        err_k = 0
        Q_mid = c[0] << P
        Qp_mid = 0
        Q_err = 0
        Qp_err = 0

        for k in range(1, d + 1):
            ck_next = (ck * c1_mid - sk * s1_mid) >> P
            sk_next = (sk * c1_mid + ck * s1_mid) >> P
            ck, sk = ck_next, sk_next
            err_k = err_k + ceil_div(err_k * eta, ONE) + eta + 2
            ck_val = c[k]
            if ck_val != 0:
                Q_mid += 2 * ck_val * ck
                Qp_mid -= 2 * k * ck_val * sk
                ac = abs(ck_val)
                Q_err += 2 * ac * err_k
                Qp_err += 2 * k * ac * err_k

        Qp_abs_hi = abs(Qp_mid) + Qp_err
        lin_rem = ceil_div(h_hi * Qp_abs_hi, ONE)
        Q_lo = Q_mid - Q_err - lin_rem - quad_rem
        Q_hi = Q_mid + Q_err + lin_rem + quad_rem

        if Q_lo <= h8_scaled:
            psi_hi_sum += ONE
            capped += 1
        else:
            T_hi = ceil_div(h8_scaled << P, Q_lo)
            if T_hi >= ONE:
                psi_hi_sum += ONE
                capped += 1
            else:
                t_hi = isqrt_hi(T_hi)
                a_lo, b_lo = ONE, min(ONE, t_hi)
                for _ in range(6):
                    a_next = (a_lo + b_lo) >> 1
                    b_next = isqrt_lo((a_lo * b_lo) >> P)
                    a_lo, b_lo = a_next, b_next
                psi_hi = ceil_div(min(ONE, t_hi) << P, b_lo)
                psi_hi_sum += min(ONE, psi_hi)

        if Q_hi > h8_scaled:
            T_lo = (h8_scaled << P) // Q_hi
            t_lo = isqrt_lo(T_lo)
            a_hi, b_hi = ONE, t_lo
            for _ in range(6):
                a_next = ceil_div(a_hi + b_hi, 2)
                b_next = isqrt_hi(ceil_div(a_hi * b_hi, ONE))
                a_hi, b_hi = a_next, b_next
            psi_lo = (t_lo << P) // a_hi
            psi_lo_sum += psi_lo

    bar_psi_iv = (psi_lo_sum // M, ceil_div(psi_hi_sum, M))
    log_psi_iv = iv_log(bar_psi_iv)
    neg_log_iv = (-log_psi_iv[1], -log_psi_iv[0])
    assert neg_log_iv[0] > 0
    C_ub_iv = iv_div((J << P, J << P), neg_log_iv)
    return {
        "J": J,
        "d": d,
        "M": M,
        "capped": capped,
        "bar_psi_iv": bar_psi_iv,
        "C_ub_iv": C_ub_iv,
    }


# =============================================================================
# 4. Exact constants for baseline & Theorem 2
# =============================================================================

def certify_S_beta(beta, H=200):
    """Certify S(beta) = 1/2 + 2 * sum_{h=1}^infty 1 / (beta^{h/2} + beta^{-h/2})."""
    assert beta >= 2
    sqrt_b = iv_sqrt((beta << P, beta << P))
    acc = iv_from_frac(1, 2)
    pow_b = (ONE, ONE)
    for _ in range(1, H + 1):
        pow_b = iv_mul(pow_b, sqrt_b)
        inv_pow = iv_div((ONE, ONE), pow_b)
        denom = iv_add(pow_b, inv_pow)
        term = iv_div((2 * ONE, 2 * ONE), denom)
        acc = iv_add(acc, term)
    # Tail: sum_{h > H} 2 / (beta^{h/2} + beta^{-h/2}) <= 2 * beta^{-(H+1)/2} / (1 - beta^{-1/2})
    # = 2 / (pow_b * (sqrt_b - 1))
    denom_tail = iv_mul(pow_b, iv_sub(sqrt_b, (ONE, ONE)))
    tail_hi = ceil_div(2 * ONE << P, denom_tail[0])
    return (acc[0], acc[1] + tail_hi)


def certify_d_alpha_beta(alpha_num, alpha_den, beta):
    """Certify d(alpha, beta) = (8*pi/45) * alpha*(1 - alpha/2)*exp(-alpha/2) / S(beta)."""
    alpha_iv = iv_from_frac(alpha_num, alpha_den)
    half_alpha = iv_from_frac(alpha_num, 2 * alpha_den)
    one_minus = iv_sub((ONE, ONE), half_alpha)
    exp_neg = iv_exp_neg(half_alpha)
    S_iv = certify_S_beta(beta)
    pref = iv_mul(iv_from_frac(8, 45), PI_IV)
    num = iv_mul(iv_mul(pref, alpha_iv), iv_mul(one_minus, exp_neg))
    d_iv = iv_div(num, S_iv)
    return d_iv, S_iv


# =============================================================================
# 5. Run all certified checks + adversarial negative controls
# =============================================================================

def main():
    passed = 0
    neg_passed = 0

    def check(cond, label):
        nonlocal passed
        assert cond, f"FAILED: {label}"
        passed += 1

    print("PC-91286 EXACT ZERO-FLOAT VERIFICATION CERTIFICATE")
    print("===================================================")

    # --- Baseline constants ---
    Gamma_iv = iv_log(iv_from_frac(9, 8))
    inv_Gamma_iv = iv_div((ONE, ONE), Gamma_iv)
    two_inv_Gamma_iv = iv_scale_int(inv_Gamma_iv, 2)
    Lambda_iv = iv_psi_from_T(iv_from_frac(8, 9))
    b_star_iv = (-iv_log(Lambda_iv)[1], -iv_log(Lambda_iv)[0])
    inv_b_star_iv = iv_div((ONE, ONE), b_star_iv)

    # Proposer d_* = pi / (9 * e^4 * (3 + 2*sqrt(2)))
    sqrt2_iv = iv_sqrt((2 * ONE, 2 * ONE))
    e4_iv = iv_exp_pos((4 * ONE, 4 * ONE))
    d_prop_denom = iv_mul(
        iv_scale_int(e4_iv, 9),
        iv_add((3 * ONE, 3 * ONE), iv_scale_int(sqrt2_iv, 2)),
    )
    d_prop_iv = iv_div(PI_IV, d_prop_denom)

    # Check against published proposer enclosures
    check(iv_from_frac(849018701, 100000000)[1] < inv_Gamma_iv[0] and inv_Gamma_iv[1] < iv_from_frac(849018702, 100000000)[0], "1/Gamma enclosure")
    check(iv_from_frac(970773111, 1000000000)[1] < Lambda_iv[0] and Lambda_iv[1] < iv_from_frac(970773112, 1000000000)[0], "Lambda enclosure")
    check(iv_from_frac(3371259722, 100000000)[1] < inv_b_star_iv[0] and inv_b_star_iv[1] < iv_from_frac(3371259723, 100000000)[0], "1/b_* enclosure")
    check(iv_from_frac(109692, 100000000)[1] < d_prop_iv[0] and d_prop_iv[1] < iv_from_frac(109693, 100000000)[0], "d_* enclosure")

    print(f"[BASELINE] 1/Gamma        in {fmt_iv(inv_Gamma_iv, 8)}")
    print(f"[BASELINE] 2/Gamma        in {fmt_iv(two_inv_Gamma_iv, 8)}")
    print(f"[BASELINE] Lambda         in {fmt_iv(Lambda_iv, 10)}")
    print(f"[BASELINE] 1/b_* (prop.)  in {fmt_iv(inv_b_star_iv, 8)}")
    print(f"[BASELINE] d_* (proposer) in {fmt_iv(d_prop_iv, 10)}")

    # --- Theorem 1: Scaled-Block Double-Average Upper Bounds ---
    print("")
    print("--- Theorem 1: Scaled-Block Double-Average Upper Bound ---")
    witnesses = [
        ("W_4 (221222)", [2, 1, 3], 1024, Fraction(3362, 100)),
        ("W_16", [6, 7, 5, 1, 4, 3, 2, 7, 8, 6, 2, 5, 5, 3, 5], 6000, Fraction(3265, 100)),
        ("W_20", [6, 7, 5, 1, 4, 3, 2, 7, 8, 10, 5, 5, 3, 5, 1, 8, 9, 5, 3], 14000, Fraction(3230, 100)),
    ]
    Lambda4_iv = iv_mul(iv_mul(Lambda_iv, Lambda_iv), iv_mul(Lambda_iv, Lambda_iv))
    for name, runs, M, target_ub in witnesses:
        res = certify_bar_psi_word(runs, M)
        target_iv = iv_from_frac(target_ub.numerator, target_ub.denominator)
        check(res["C_ub_iv"][1] < inv_b_star_iv[0], f"{name} strictly beats 1/b_*")
        check(res["C_ub_iv"][1] < target_iv[0], f"{name} beats target {target_ub}")
        if name.startswith("W_4"):
            check(res["bar_psi_iv"][1] < Lambda4_iv[0], "bar_Psi(W_4) < Lambda^4")
        print(
            f"[THM 1] {name:12s} J={res['J']:2d} d={res['d']:2d} M={M:5d} capped={res['capped']:2d} "
            f"bar_Psi in {fmt_iv(res['bar_psi_iv'], 7)} C_ub in {fmt_iv(res['C_ub_iv'], 5)}"
        )

    # --- Theorem 2: Sharp Prefix-Memory Lower Bound ---
    print("")
    print("--- Theorem 2: Sharp Prefix-Memory Lower Bound ---")
    # Exact algebraic check of ||D_1^{-1} diag(1, 1-delta) D_1||_op <= 1 + delta/4 on rational grid
    # Algebraic identity: s_max(M(delta)) <= 1 + delta/4 <=> 4 - 4*d + (25/16)*d^2 <= (2 - 3*d/4)^2 <=> d^2 <= d
    for num in range(0, 101):
        d_f = Fraction(num, 100)
        lhs = 4 - 4 * d_f + Fraction(25, 16) * d_f * d_f
        rhs = (2 - Fraction(3, 4) * d_f) ** 2
        check(lhs <= rhs and (rhs - lhs) == d_f * (1 - d_f), f"M(delta) norm identity at {d_f}")

    # Exact first-row norm squared of D_1: (9/8)*(1 + 1/9) = 5/4, times g^2 = 9/8 gives 45/32
    row_norm_sq = Fraction(9, 8) * (1 + Fraction(1, 9))
    check(row_norm_sq == Fraction(5, 4), "||e_1^T D_1||_2^2 == 5/4")
    check(row_norm_sq * Fraction(9, 8) == Fraction(45, 32), "g^2 * ||e_1^T D_1||_2^2 == 45/32")

    d_new_2, S_2 = certify_d_alpha_beta(4, 5, 2)
    d_new_4, S_4 = certify_d_alpha_beta(4, 5, 4)
    ratio_2 = iv_div(d_new_2, d_prop_iv)
    ratio_4 = iv_div(d_new_4, d_prop_iv)
    slope_prop = iv_div(d_prop_iv, LOG2_IV)
    slope_new_2 = iv_div(d_new_2, LOG2_IV)
    slope_ratio = iv_div(slope_new_2, slope_prop)

    check(d_new_2[0] > iv_from_frac(39648, 1000000)[1], "d(4/5, 2) > 0.039648")
    check(d_new_2[1] < iv_from_frac(39649, 1000000)[0], "d(4/5, 2) < 0.039649")
    check(ratio_2[0] > (36 << P), "d(4/5, 2) / d_* > 36")
    check(ratio_4[0] > (72 << P), "d(4/5, 4) / d_* > 72")
    check(slope_ratio[0] > (36 << P), "asymptotic gap slope improvement > 36x")

    print(f"[THM 2] S(2)          in {fmt_iv(S_2, 8)}")
    print(f"[THM 2] d(4/5, 2)     in {fmt_iv(d_new_2, 10)}  (ratio vs d_*: {fmt_iv(ratio_2, 4)}x)")
    print(f"[THM 2] d(4/5, 4)     in {fmt_iv(d_new_4, 10)}  (ratio vs d_*: {fmt_iv(ratio_4, 4)}x)")
    print(f"[THM 2] slope ratio   in {fmt_iv(slope_ratio, 4)}x")

    # --- Theorem 3: Spherical-Function Optimality & 2/Gamma Floor ---
    print("")
    print("--- Theorem 3: Spherical-Function Optimality & 2/Gamma Floor ---")
    # Verify Psi(T) >= sqrt(T) across rational grid T in (0, 1]
    for num in range(1, 21):
        T_iv = iv_from_frac(num, 20)
        psi_iv = iv_psi_from_T(T_iv)
        sqrtT_iv = iv_sqrt(T_iv)
        if num < 20:
            check(psi_iv[0] > sqrtT_iv[1], f"Psi({num}/20) > sqrt({num}/20)")
        else:
            check(psi_iv[0] <= ONE <= psi_iv[1], "Psi(1) == 1")
    check(iv_from_frac(169803740, 10000000)[1] < two_inv_Gamma_iv[0], "2/Gamma > 16.9803740")
    print(f"[THM 3] Verified Psi(T) > sqrt(T) on 19 strict grid points and 2/Gamma in {fmt_iv(two_inv_Gamma_iv, 8)}")

    # --- Theorem 4: Real-Axis H^2 Barrier & J=4 Cancellation Law ---
    print("")
    print("--- Theorem 4: Real-Axis H^2 Barrier & J=4 Cancellation Law ---")
    # 4(a) Verify binomial coefficient bound C((1+eps)/2 + k - 1, k)^2 <= (k+1)^(eps - 1)
    # Using exact rationals for eps = 1/2 (so gamma = (1-eps)/2 = 1/4) and checking (1 - gamma/j)^4 <= j/(j+1)
    for j in range(1, 101):
        # For eps = 1/2, (1 - 1/(4j))^4 <= j/(j+1)
        lhs = (1 - Fraction(1, 4 * j)) ** 4
        rhs = Fraction(j, j + 1)
        check(lhs <= rhs, f"H^2 binomial step j={j}")

    # 4(b) Exact J=4 polynomial cancellation law: runs [a, b, a+b] with a != b
    for a, b in [(2, 1), (1, 2), (3, 1), (1, 4), (2, 3)]:
        J4, p4, _ = build_poly_pq([a, b, a + b])
        assert J4 == 4
        # Exact ||A_4 - 1||_{L^2}^2 = sum_{k>=1} (p_k / 81)^2 == 4*(1/9)^2 + (1/9)^4 = 325/6561
        l2_sq = sum(Fraction(v, 81) ** 2 for v in p4[1:])
        check(l2_sq == Fraction(325, 6561), f"J=4 cancellation norm for [{a},{b},{a+b}]")
    # Compare with non-cancelling generic [1, 2, 4] (all subset sums distinct): 6*(1/9)^2 + (1/9)^4 = 487/6561
    _, p4_gen, _ = build_poly_pq([1, 2, 4])
    l2_gen = sum(Fraction(v, 81) ** 2 for v in p4_gen[1:])
    check(l2_gen == Fraction(487, 6561) and Fraction(325, 6561) < l2_gen, "J=4 generic vs cancelling norm")
    print(f"[THM 4] Verified H^2 barrier inequality (j=1..100) and J=4 cancellation ||A_4-1||_2^2 = 325/6561 < 487/6561")

    # --- Adversarial Negative Controls ---
    print("")
    print("--- Adversarial Negative Controls ---")

    # NC1: Claiming W_4 beats 32.0 must FAIL
    res_w4 = certify_bar_psi_word([2, 1, 3], 512)
    if not (res_w4["C_ub_iv"][1] < (32 << P)):
        neg_passed += 1
    else:
        raise AssertionError("NC1 failed to reject false bound C_ub(W_4) < 32")

    # NC2: Claiming single-cell word [1] (J=2) beats 1/b_* must FAIL
    res_w2 = certify_bar_psi_word([1], 512)
    if not (res_w2["C_ub_iv"][1] < inv_b_star_iv[0]):
        neg_passed += 1
    else:
        raise AssertionError("NC2 failed to reject false bound C_ub(2) < 1/b_*")

    # NC3: Corrupted polynomial p_0 != 3^J must be caught by Laurent identity
    J_tmp, p_tmp, q_tmp = build_poly_pq([2, 1, 3])
    p_tmp[0] += 1
    laurent_ok = (sum(v * v for v in p_tmp) - sum(v * v for v in q_tmp) == 8 ** J_tmp)
    if not laurent_ok:
        neg_passed += 1
    else:
        raise AssertionError("NC3 failed to catch corrupted polynomial")

    # NC4: Claiming M(delta) norm <= 1 + delta/8 for delta = 1/2 must FAIL (exact norm is ~1.0856 > 1.0625)
    d_test = Fraction(1, 2)
    lhs_nc4 = 4 - 4 * d_test + Fraction(25, 16) * d_test * d_test
    rhs_nc4 = (2 - Fraction(1, 1) * d_test) ** 2  # from (1 + d/8 - 5d/8)*2 = 2 - d
    if not (lhs_nc4 <= rhs_nc4):
        neg_passed += 1
    else:
        raise AssertionError("NC4 failed to reject false M(delta) norm <= 1 + delta/8")

    # NC5: Claiming d(4/5, 2) > 0.04 must FAIL
    if not (d_new_2[0] > iv_from_frac(4, 100)[1]):
        neg_passed += 1
    else:
        raise AssertionError("NC5 failed to reject false bound d(4/5, 2) > 0.04")

    # NC6: Claiming equal-run [1, 1, 2] achieves the 325/6561 cancellation norm must FAIL
    _, p4_eq, _ = build_poly_pq([1, 1, 2])
    l2_eq = sum(Fraction(v, 81) ** 2 for v in p4_eq[1:])
    if l2_eq != Fraction(325, 6561):
        neg_passed += 1
    else:
        raise AssertionError("NC6 failed to distinguish [1,1,2] from [2,1,3]")

    print(f"[NEG]   All {neg_passed}/6 adversarial negative controls properly rejected.")
    print("")
    print(f"SUMMARY: {passed}/{passed} exact checks PASSED; {neg_passed}/6 adversarial negative controls PASSED.")
    print("VERDICT: ALL CERTIFIED BOUNDS VERIFIED (ZERO FLOATS).")


if __name__ == "__main__":
    main()
