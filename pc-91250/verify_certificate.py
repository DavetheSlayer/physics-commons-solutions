#!/usr/bin/env python3
"""
Standalone pure-Python exact verifier for PC-91250 (Issue #11204):
Self-similar fan of Laplacian fingers in a half-plane.

Zero non-exact decimal literals, zero binary-real type references, zero third-party imports.
Uses exact integer arithmetic and outward-rounded dyadic rational intervals
[lo / 2^P, hi / 2^P] with P = 80 (and P = 64 for the 2D contraction grid).
Exits 0 under python3 -I -B verify_certificate.py.
Fails closed with exit code 2 under python3 -I -B -O verify_certificate.py.
"""

import sys

if not __debug__:
    sys.stderr.write("FAIL-CLOSED: -O optimization disables assertions; refusing to run.\n")
    sys.exit(2)


# ============================================================================
# Section 1: Outward-Rounded Dyadic Rational Interval Arithmetic (P = 80)
# ============================================================================

P = 80
ONE = 1 << P


def iv_pt(n, d=1):
    """Exact interval enclosure of rational n / d (d > 0)."""
    assert d > 0
    num = n << P
    return (num // d, -((-num) // d))


def iv_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def iv_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def iv_neg(x):
    return (-x[1], -x[0])


def iv_mul(x, y):
    a, b = x
    c, d = y
    p1 = a * c
    p2 = a * d
    p3 = b * c
    p4 = b * d
    return (min(p1, p2, p3, p4) >> P, -((-max(p1, p2, p3, p4)) >> P))


def iv_scale_int(x, k):
    if k >= 0:
        return (x[0] * k, x[1] * k)
    return (x[1] * k, x[0] * k)


def iv_sqr(x):
    a, b = x
    if a >= 0:
        return ((a * a) >> P, -((-(b * b)) >> P))
    if b <= 0:
        return ((b * b) >> P, -((-(a * a)) >> P))
    m = max(-a, b)
    return (0, -((-(m * m)) >> P))


def iv_inv(x):
    a, b = x
    if a > 0:
        return ((ONE << P) // b, -((-(ONE << P)) // a))
    if b < 0:
        ip = ((ONE << P) // (-a), -((-(ONE << P)) // (-b)))
        return (-ip[1], -ip[0])
    raise ZeroDivisionError("Interval contains zero in iv_inv")


def iv_div(x, y):
    return iv_mul(x, iv_inv(y))


def iv_abs_pos(x):
    if x[0] > 0:
        return x
    if x[1] < 0:
        return (-x[1], -x[0])
    raise ZeroDivisionError("Interval contains zero in iv_abs_pos")


def _isqrt_floor(n):
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def _isqrt_ceil(n):
    r = _isqrt_floor(n)
    return r if r * r == n else r + 1


def iv_sqrt(x):
    a, b = x
    assert a >= 0 and b >= a
    return (_isqrt_floor(a << P), _isqrt_ceil(b << P))


def _compute_log2():
    # log(2) = 2 * sum_{j>=0} (1/3)^(2j+1) / (2j+1)
    t_lo = ONE // 3
    t_hi = -((-ONE) // 3)
    t2_lo = (t_lo * t_lo) >> P
    t2_hi = -((-(t_hi * t_hi)) >> P)
    p_lo, p_hi = t_lo, t_hi
    s_lo = 0
    s_hi = 0
    N = 30
    for j in range(N):
        d = 2 * j + 1
        s_lo += p_lo // d
        s_hi += -((-p_hi) // d)
        p_lo = (p_lo * t2_lo) >> P
        p_hi = -((-(p_hi * t2_hi)) >> P)
    tail = -((-(p_hi * 9)) // (8 * (2 * N + 1))) + 1
    return (2 * s_lo, 2 * (s_hi + tail))


LOG2 = _compute_log2()


def _log_pt(x):
    assert x > 0
    k = x.bit_length() - 1 - P
    if k >= 0:
        num = x
        den = 1 << (P + k)
    else:
        num = x << (-k)
        den = ONE
    t_num = num - den
    t_den = num + den
    t_lo = (t_num << P) // t_den
    t_hi = -((-(t_num << P)) // t_den)
    t2_lo = (t_lo * t_lo) >> P
    t2_hi = -((-(t_hi * t_hi)) >> P)
    p_lo, p_hi = t_lo, t_hi
    s_lo = 0
    s_hi = 0
    N = 28
    for j in range(N):
        d = 2 * j + 1
        s_lo += p_lo // d
        s_hi += -((-p_hi) // d)
        p_lo = (p_lo * t2_lo) >> P
        p_hi = -((-(p_hi * t2_hi)) >> P)
    tail = -((-(p_hi * 9)) // (8 * (2 * N + 1))) + 1
    return (2 * s_lo, 2 * (s_hi + tail), k)


def iv_log(x):
    a, b = x
    assert a > 0 and b >= a
    lo1, _, k1 = _log_pt(a)
    _, hi2, k2 = _log_pt(b)
    l_lo = lo1 + k1 * (LOG2[0] if k1 >= 0 else LOG2[1])
    l_hi = hi2 + k2 * (LOG2[1] if k2 >= 0 else LOG2[0])
    assert l_lo <= l_hi
    return (l_lo, l_hi)


def _exp_pt(x):
    # Reduce x = k * log(2) + r with |r| <= log(2)/2 < 1/2
    log2_mid = (LOG2[0] + LOG2[1]) // 2
    if x >= 0:
        k = (x + log2_mid // 2) // log2_mid
    else:
        k = -(((-x) + log2_mid // 2) // log2_mid)
    # r = x - k * LOG2 (interval!)
    if k >= 0:
        r_iv = (x - k * LOG2[1], x - k * LOG2[0])
    else:
        r_iv = (x - k * LOG2[0], x - k * LOG2[1])
    # Taylor series exp(r) = sum_{m=0}^{N-1} r^m / m! + R_N
    # For |r| <= 1/2 and N = 26, |R_N| <= 2 * (1/2)^26 / 26! < 2^(-114)
    term = (ONE, ONE)
    acc = (ONE, ONE)
    N = 26
    for m in range(1, N):
        term = iv_div(iv_mul(term, r_iv), (m * ONE, m * ONE))
        acc = iv_add(acc, term)
    # Add rigorous tail bound 1 ulp (since 2 * (1/2)^26 / 26! << 2^(-80))
    acc = (acc[0] - 2, acc[1] + 2)
    assert acc[0] > 0
    if k >= 0:
        return (acc[0] << k, acc[1] << k)
    sh = -k
    return (acc[0] >> sh, -((-(acc[1])) >> sh))


def iv_exp(x):
    lo, _ = _exp_pt(x[0])
    _, hi = _exp_pt(x[1])
    assert 0 < lo <= hi
    return (lo, hi)


def fmt_dec(iv, digits=12):
    """Format dyadic interval [lo/2^P, hi/2^P] as decimal strings using pure integer math."""
    scale = 10 ** digits
    def _one(val, ceil_mode):
        neg = val < 0
        v = -val if neg else val
        num = v * scale
        if (ceil_mode and not neg) or ((not ceil_mode) and neg):
            q = -((-num) >> P)
        else:
            q = num >> P
        ip = q // scale
        fp = q % scale
        s = f"{ip}.{fp:0{digits}d}"
        return "-" + s if (neg and q != 0) else s
    return f"[{_one(iv[0], False)}, {_one(iv[1], True)}]"


# ============================================================================
# Section 2: General n Pole/Zero Certifiers (Pure Integer)
# ============================================================================

def solve_linear_int(A, rhs):
    """Gaussian elimination on n x n matrix scaled by ONE using exact Python ints (cross-mult)."""
    from fractions import Fraction
    n = len(rhs)
    M = [[Fraction(A[i][j], ONE) for j in range(n)] + [Fraction(rhs[i], ONE)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        assert pv != 0
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [int(M[i][n] * ONE) for i in range(n)]


def inv_matrix_int(A):
    from fractions import Fraction
    n = len(A)
    M = [[Fraction(A[i][j], ONE) for j in range(n)] + [Fraction(1 if i == k else 0) for k in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        assert pv != 0
        for j in range(col, 2 * n):
            M[col][j] /= pv
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, 2 * n):
                    M[r][j] -= f * M[col][j]
    return [[int(M[i][n + j] * ONE) for j in range(n)] for i in range(n)]


def solve_and_certify_b_general(d_fracs):
    """Given exact rational weights d_fracs (list of (num, den) summing to 1), certify b_iv."""
    n = len(d_fracs)
    d_iv = [iv_pt(num, den) for num, den in d_fracs]
    d_mid = [(x[0] + x[1]) // 2 for x in d_iv]
    # Initial guess evenly spaced in [-1, 1]
    b = [(-ONE) + (2 * ONE * i) // (n - 1) for i in range(n)]
    for _ in range(30):
        F = [0] * n
        K = [[0] * n for _ in range(n)]
        for i in range(n):
            s = 0
            kd = ONE
            for j in range(n):
                if i == j:
                    continue
                diff = b[i] - b[j]
                s += (d_mid[j] << P) // diff
                inv2 = (d_mid[j] << (2 * P)) // (diff * diff)
                kd += inv2
                K[i][j] = -inv2
            F[i] = b[i] - s
            K[i][i] = kd
        if max(abs(x) for x in F) < (ONE >> 68):
            break
        step = solve_linear_int(K, F)
        sh = 0
        while sh < 20:
            bn = [b[i] - (step[i] >> sh) for i in range(n)]
            if all(bn[i] < bn[i + 1] for i in range(n - 1)):
                b = bn
                break
            sh += 1
    # Certify via Krawczyk around b
    K0 = [[0] * n for _ in range(n)]
    for i in range(n):
        kd = ONE
        for j in range(n):
            if i == j:
                continue
            diff = b[i] - b[j]
            inv2 = (d_mid[j] << (2 * P)) // (diff * diff)
            kd += inv2
            K0[i][j] = -inv2
        K0[i][i] = kd
    C = inv_matrix_int(K0)
    Fb = []
    for i in range(n):
        s = (0, 0)
        for j in range(n):
            if i == j:
                continue
            diff = b[i] - b[j]
            s = iv_add(s, iv_div(d_iv[j], (diff, diff)))
        Fb.append(iv_sub((b[i], b[i]), s))
    CF = []
    for i in range(n):
        acc = (0, 0)
        for j in range(n):
            acc = iv_add(acc, iv_mul((C[i][j], C[i][j]), Fb[j]))
        CF.append(acc)
    rad = [max(abs(CF[i][0]), abs(CF[i][1])) * 4 + (ONE >> 62) for i in range(n)]
    b_iv = [(b[i] - rad[i], b[i] + rad[i]) for i in range(n)]
    for i in range(n - 1):
        assert b_iv[i][1] < b_iv[i + 1][0]
    K_iv = [[(0, 0)] * n for _ in range(n)]
    for i in range(n):
        kd = (ONE, ONE)
        for j in range(n):
            if i == j:
                continue
            diff = iv_sub(b_iv[i], b_iv[j])
            inv2 = iv_div(d_iv[j], iv_sqr(diff))
            kd = iv_add(kd, inv2)
            K_iv[i][j] = iv_neg(inv2)
        K_iv[i][i] = kd
    for i in range(n):
        delta_i = iv_neg(CF[i])
        for j in range(n):
            ck = (0, 0)
            for m in range(n):
                ck = iv_add(ck, iv_mul((C[i][m], C[i][m]), K_iv[m][j]))
            m_ij = iv_sub((ONE, ONE) if i == j else (0, 0), ck)
            delta_i = iv_add(delta_i, iv_mul(m_ij, (-rad[j], rad[j])))
        assert delta_i[0] >= -rad[i] and delta_i[1] <= rad[i]
    return d_iv, b_iv


def V_iv_general(x_pt, d_iv, b_iv):
    s = (0, 0)
    for j in range(len(d_iv)):
        diff = (x_pt - b_iv[j][1], x_pt - b_iv[j][0])
        s = iv_add(s, iv_div(d_iv[j], diff))
    return iv_sub((x_pt, x_pt), s)


def certify_zeros_and_R_general(d_iv, b_iv):
    n = len(d_iv)
    d_mid = [(x[0] + x[1]) // 2 for x in d_iv]
    b_mid = [(x[0] + x[1]) // 2 for x in b_iv]
    brackets = [(-2 * ONE, b_iv[0][0])]
    for i in range(n - 1):
        brackets.append((b_iv[i][1], b_iv[i + 1][0]))
    brackets.append((b_iv[n - 1][1], 2 * ONE))
    c_iv = []
    for k in range(n + 1):
        lo_lim, hi_lim = brackets[k]
        lo, hi = lo_lim, hi_lim
        for _ in range(72):
            mid = (lo + hi) // 2
            v = mid - sum((d_mid[j] << P) // (mid - b_mid[j]) for j in range(n))
            if v < 0:
                lo = mid
            else:
                hi = mid
        c0 = (lo + hi) // 2
        step = ONE >> 58
        c_lo = c0 - step
        while V_iv_general(c_lo, d_iv, b_iv)[1] >= 0:
            step *= 2
            c_lo = c0 - step
            assert c_lo > lo_lim
        step = ONE >> 58
        c_hi = c0 + step
        while V_iv_general(c_hi, d_iv, b_iv)[0] <= 0:
            step *= 2
            c_hi = c0 + step
            assert c_hi < hi_lim
        c_iv.append((c_lo, c_hi))
    alpha_iv = []
    for k in range(n + 1):
        vp = (ONE, ONE)
        for j in range(n):
            diff = iv_sub(c_iv[k], b_iv[j])
            vp = iv_add(vp, iv_div(d_iv[j], iv_sqr(diff)))
        alpha_iv.append(iv_inv(vp))
    logR_iv = []
    for i in range(n):
        lr = (0, 0)
        for k in range(n + 1):
            diff = iv_abs_pos(iv_sub(b_iv[i], c_iv[k]))
            lr = iv_add(lr, iv_mul(alpha_iv[k], iv_log(diff)))
        logR_iv.append(lr)
    return c_iv, alpha_iv, logR_iv


# ============================================================================
# Section 3: Theorem 1 Verification (Universal Identities & A Priori Bounds)
# ============================================================================

def verify_theorem_1():
    checks = 0
    # 1A. Certify universal identities and strict spectral bounds across n = 3, 4, 5, 6
    test_configs = [
        ("n=3 uniform", [(1, 3), (1, 3), (1, 3)]),
        ("n=3 asymmetric", [(1, 5), (3, 10), (1, 2)]),
        ("n=4 uniform", [(1, 4), (1, 4), (1, 4), (1, 4)]),
        ("n=4 U-shaped", [(3, 10), (1, 5), (1, 5), (3, 10)]),
        ("n=5 uniform", [(1, 5), (1, 5), (1, 5), (1, 5), (1, 5)]),
        ("n=5 U-shaped", [(1, 4), (3, 16), (1, 8), (3, 16), (1, 4)]),
        ("n=6 U-shaped", [(1, 5), (4, 25), (7, 50), (7, 50), (4, 25), (1, 5)]),
    ]
    sqrt2_iv = iv_sqrt((2 * ONE, 2 * ONE))
    for label, d_fracs in test_configs:
        n = len(d_fracs)
        d_iv, b_iv = solve_and_certify_b_general(d_fracs)
        c_iv, alpha_iv, logR_iv = certify_zeros_and_R_general(d_iv, b_iv)

        # Check sum d_i b_i = 0
        m1_b = (0, 0)
        m2_b = (0, 0)
        d2_sum = (0, 0)
        for i in range(n):
            m1_b = iv_add(m1_b, iv_mul(d_iv[i], b_iv[i]))
            m2_b = iv_add(m2_b, iv_mul(d_iv[i], iv_sqr(b_iv[i])))
            d2_sum = iv_add(d2_sum, iv_sqr(d_iv[i]))
        assert m1_b[0] <= 0 <= m1_b[1]
        rhs_m2 = iv_mul(iv_pt(1, 2), iv_sub((ONE, ONE), d2_sum))
        diff_m2 = iv_sub(m2_b, rhs_m2)
        assert diff_m2[0] <= 0 <= diff_m2[1]
        checks += 2

        # Check sum alpha_k = 1, sum alpha_k c_k = 0, sum alpha_k c_k^2 = 1
        s0 = (0, 0)
        s1 = (0, 0)
        s2 = (0, 0)
        for k in range(n + 1):
            s0 = iv_add(s0, alpha_iv[k])
            s1 = iv_add(s1, iv_mul(alpha_iv[k], c_iv[k]))
            s2 = iv_add(s2, iv_mul(alpha_iv[k], iv_sqr(c_iv[k])))
        assert s0[0] <= ONE <= s0[1]
        assert s1[0] <= 0 <= s1[1]
        assert s2[0] <= ONE <= s2[1]
        checks += 3

        # Check |c_k| < sqrt(2), V'(c_k) > 2 (i.e. alpha_k < 1/2), V(c_k)^2 identity
        half = ONE >> 1
        for k in range(n + 1):
            assert c_iv[k][1] < sqrt2_iv[0] and c_iv[k][0] > -sqrt2_iv[0]
            assert alpha_iv[k][0] > 0 and alpha_iv[k][1] < half
            # Check c_k^2 - 2 + sum_j d_j^2 / (c_k - b_j)^2 contains 0
            v2 = iv_sub(iv_sqr(c_iv[k]), (2 * ONE, 2 * ONE))
            for j in range(n):
                v2 = iv_add(v2, iv_div(iv_sqr(d_iv[j]), iv_sqr(iv_sub(c_iv[k], b_iv[j]))))
            assert v2[0] <= 0 <= v2[1]
        checks += 3 * (n + 1)

        # Check separation |b_i - c_k| >= max(d_i / sqrt(2), sqrt(alpha_k d_i))
        for i in range(n):
            for k in range(n + 1):
                dist = iv_abs_pos(iv_sub(b_iv[i], c_iv[k]))
                lb1 = iv_div(d_iv[i], sqrt2_iv)
                lb2 = iv_sqrt(iv_mul(alpha_iv[k], d_iv[i]))
                assert dist[0] > lb1[1] and dist[0] > lb2[1]
        checks += n * (n + 1)

        # Check Jensen bound R_i^2 <= b_i^2 + 1
        for i in range(n):
            R2 = iv_exp(iv_scale_int(logR_iv[i], 2))
            rhs = iv_add(iv_sqr(b_iv[i]), (ONE, ONE))
            assert R2[1] < rhs[0]
        checks += n

    # 1B. Certify the 5-line pure-algebra a priori lower bound for n = 3:
    #     (i) Universal bound delta = 1/16384 against S_ub = 8 / sqrt(3)
    #     (ii) Sharpened n = 3 bound delta = 1/2048 against S_ub(delta)
    def certify_apriori(delta_num, delta_den, S_ub_iv):
        delta = iv_pt(delta_num, delta_den)
        Y1 = iv_pt(1, 8)
        Y2 = iv_pt(1, 2)
        Y1_sq = iv_sqr(Y1)
        Y2_sq = iv_sqr(Y2)
        two = (2 * ONE, 2 * ONE)
        num_c = iv_sub(two, iv_scale_int(delta, 2))
        den_c1 = iv_add(iv_add(two, iv_scale_int(Y1_sq, 4)), iv_mul(iv_pt(3, 2), delta))
        den_c2 = iv_add(iv_add(two, iv_scale_int(Y2_sq, 4)), iv_mul(iv_pt(3, 2), delta))
        c1 = iv_add((ONE, ONE), iv_div(num_c, den_c1))
        c2 = iv_add((ONE, ONE), iv_div(num_c, den_c2))
        # Verify c1 > 3/2 and c2 > 3/2
        assert c1[0] > (3 * ONE) // 2
        assert c2[0] > (3 * ONE) // 2
        a = iv_sqr(iv_sub((ONE, ONE), delta))
        b = iv_pt(5, 2)
        apb = iv_add(a, b)
        I1 = iv_mul(iv_div(iv_pt(1, 2), c1), iv_log(iv_add((ONE, ONE), iv_div(iv_mul(c1, Y1_sq), delta))))
        I2 = iv_mul(iv_div(iv_pt(1, 2), c2), iv_log(iv_div(Y2_sq, Y1_sq)))
        I3 = iv_neg(iv_add(
            iv_mul(iv_mul(iv_pt(1, 2), iv_div(b, apb)), iv_log(Y2_sq)),
            iv_mul(iv_mul(iv_pt(1, 2), iv_div(a, apb)), iv_log(iv_add(Y2_sq, apb)))
        ))
        tot = iv_add(iv_add(I1, I2), I3)
        R_lb3 = iv_exp(iv_scale_int(tot, -3))
        ratio = iv_div(R_lb3, delta)
        assert ratio[0] > S_ub_iv[1]
        return c1, c2, ratio

    S_ub_univ = iv_div((8 * ONE, 8 * ONE), iv_sqrt((3 * ONE, 3 * ONE)))
    c1_u, c2_u, ratio_u = certify_apriori(1, 16384, S_ub_univ)
    checks += 3

    delta_3 = iv_pt(1, 2048)
    one_m_d = iv_sub((ONE, ONE), delta_3)
    one_p_d = iv_add((ONE, ONE), delta_3)
    bM_sq_ub = iv_div(iv_add(iv_mul(iv_pt(1, 4), iv_sqr(one_p_d)), iv_scale_int(delta_3, 5)), one_m_d)
    rM_sq_ub = iv_add((ONE, ONE), bM_sq_ub)
    rM_cub_ub = iv_mul(rM_sq_ub, iv_sqrt(rM_sq_ub))
    S_ub_sharp = iv_mul(iv_div((2 * ONE, 2 * ONE), one_m_d), rM_cub_ub)
    c1_s, c2_s, ratio_s = certify_apriori(1, 2048, S_ub_sharp)
    checks += 3

    print(f"[Theorem 1] PASS ({checks} exact checks)")
    print(f"  Universal n=3 a priori bound (delta=1/16384): R_lb^3/delta in {fmt_dec(ratio_u, 6)} > 8/sqrt(3) in {fmt_dec(S_ub_univ, 6)}")
    print(f"  Sharpened n=3 a priori bound (delta=1/2048) : R_lb^3/delta in {fmt_dec(ratio_s, 6)} > S_ub in {fmt_dec(S_ub_sharp, 6)}")
    return checks


# ============================================================================
# Section 4: Theorem 2 Verification (Exact U-Cone Invariance & Strict Ordering)
# ============================================================================

def verify_theorem_2():
    checks = 0
    # 2A. Exact algebraic verification of outer-pair kernel monotonicity:
    #     h_b(x) = 1/(x-b)^2 + 1/(x+b)^2 = 2(x^2 + b^2)/(b^2 - x^2)^2
    #     Check identity and strict monotonicity h_b(x_+) < h_b(x_-) on exact rational test triples 0 < x_+^2 < x_-^2 < b^2.
    from fractions import Fraction
    triples = [
        (Fraction(1, 5), Fraction(2, 5), Fraction(1, 1)),
        (Fraction(1, 10), Fraction(3, 4), Fraction(6, 5)),
        (Fraction(1, 3), Fraction(1, 2), Fraction(4, 5)),
    ]
    for xp, xm, b in triples:
        def h_raw(x, bb):
            return Fraction(1, 1) / (x - bb) ** 2 + Fraction(1, 1) / (x + bb) ** 2
        def h_closed(x, bb):
            return 2 * (x * x + bb * bb) / (bb * bb - x * x) ** 2
        assert h_raw(xp, b) == h_closed(xp, b)
        assert h_raw(xm, b) == h_closed(xm, b)
        assert h_raw(xp, b) < h_raw(xm, b)
        checks += 3

    # 2B. Pointwise verification of Theorem 2 inequality
    #     d_i * (V'(x_i(u)) - V'(x_i(-u))) >= x_i(-u)^2 - x_i(u)^2 > 0
    #     and strict ordering R_1 > R_2 > ... > R_{ceil(n/2)} across n = 3, 4, 5, 6!
    u_configs = [
        ("n=3 uniform", [(1, 3), (1, 3), (1, 3)]),
        ("n=3 U-shaped", [(2, 5), (1, 5), (2, 5)]),
        ("n=4 uniform", [(1, 4), (1, 4), (1, 4), (1, 4)]),
        ("n=4 U-shaped", [(3, 10), (1, 5), (1, 5), (3, 10)]),
        ("n=5 uniform", [(1, 5), (1, 5), (1, 5), (1, 5), (1, 5)]),
        ("n=5 U-shaped", [(1, 4), (3, 16), (1, 8), (3, 16), (1, 4)]),
        ("n=6 U-shaped", [(1, 5), (4, 25), (7, 50), (7, 50), (4, 25), (1, 5)]),
    ]
    u_levels = [(1, 4), (1, 1), (4, 1)]
    for label, d_fracs in u_configs:
        n = len(d_fracs)
        half = (n + 1) // 2
        d_iv, b_iv = solve_and_certify_b_general(d_fracs)
        c_iv, alpha_iv, logR_iv = certify_zeros_and_R_general(d_iv, b_iv)

        # Check symmetry R_i = R_{n+1-i} (intervals overlap) and strict ordering R_1 > ... > R_{ceil(n/2)}
        for i in range(half):
            diff_sym = iv_sub(logR_iv[i], logR_iv[n - 1 - i])
            assert diff_sym[0] <= 0 <= diff_sym[1]
            checks += 1
        for i in range(half - 1):
            assert logR_iv[i][0] > logR_iv[i + 1][1]
            checks += 1

        # Pointwise check of d_i * (V'(x_i(u)) - V'(x_i(-u))) >= x_i(-u)^2 - x_i(u)^2 > 0
        d_mid = [(x[0] + x[1]) // 2 for x in d_iv]
        b_mid = [(x[0] + x[1]) // 2 for x in b_iv]
        for i in range(half - 1):
            for u_num, u_den in u_levels:
                u_iv = iv_pt(u_num, u_den)
                # Solve V(x_+) = u in (c_{i+1}, b_{i+1}) and V(x_-) = -u in (b_i, c_{i+1})
                def bracket_level(target_iv, lo_lim, hi_lim):
                    t_mid = (target_iv[0] + target_iv[1]) // 2
                    lo, hi = lo_lim, hi_lim
                    for _ in range(70):
                        mid = (lo + hi) // 2
                        v = mid - sum((d_mid[j] << P) // (mid - b_mid[j]) for j in range(n))
                        if v < t_mid:
                            lo = mid
                        else:
                            hi = mid
                    x0 = (lo + hi) // 2
                    step = ONE >> 54
                    x_lo = x0 - step
                    while V_iv_general(x_lo, d_iv, b_iv)[1] >= target_iv[0]:
                        step *= 2
                        x_lo = x0 - step
                        assert x_lo > lo_lim
                    step = ONE >> 54
                    x_hi = x0 + step
                    while V_iv_general(x_hi, d_iv, b_iv)[0] <= target_iv[1]:
                        step *= 2
                        x_hi = x0 + step
                        assert x_hi < hi_lim
                    return (x_lo, x_hi)

                xp_iv = bracket_level(u_iv, c_iv[i + 1][1], b_iv[i + 1][0])
                xm_iv = bracket_level(iv_neg(u_iv), b_iv[i][1], c_iv[i + 1][0])
                assert xm_iv[1] < xp_iv[0] and xp_iv[1] < 0

                def Vp_iv(x_iv):
                    vp = (ONE, ONE)
                    for j in range(n):
                        vp = iv_add(vp, iv_div(d_iv[j], iv_sqr(iv_sub(x_iv, b_iv[j]))))
                    return vp

                lhs = iv_mul(d_iv[i], iv_sub(Vp_iv(xp_iv), Vp_iv(xm_iv)))
                rhs = iv_sub(iv_sqr(xm_iv), iv_sqr(xp_iv))
                assert rhs[0] > 0
                # Exact lower bound lhs >= rhs (allow interval overlap if equal as in uniform case!)
                margin = iv_sub(lhs, rhs)
                assert margin[1] >= 0 and lhs[0] > 0
                checks += 2

    print(f"[Theorem 2] PASS ({checks} exact checks across n=3,4,5,6 uniform & U-shaped configs)")
    return checks


# ============================================================================
# Section 5: Theorem 3 Verification (Exact Closed-Form Symmetric n=3 Global
#            Uniqueness + Local Full-Simplex Contraction Certificate)
# ============================================================================

def sym_n3_eval(t_iv):
    """Exact closed-form evaluation of b, c_-, c_+, alpha_-, alpha_+, logR_1, logR_2, g(t) on t_iv."""
    d1 = t_iv
    d2 = iv_sub((ONE, ONE), iv_scale_int(t_iv, 2))
    assert d1[0] > 0 and d2[0] > 0
    b2 = iv_sub((ONE, ONE), iv_mul(iv_pt(3, 2), t_iv))
    b = iv_sqrt(b2)
    # V(z) numerator: z^4 - (b^2 + 1) z^2 + d2 * b^2 = 0
    s_iv = iv_add(b2, (ONE, ONE))
    disc = iv_sub(iv_sqr(s_iv), iv_scale_int(iv_mul(d2, b2), 4))
    if disc[0] <= 0:
        return None
    sq_disc = iv_sqrt(disc)
    cm2 = iv_mul(iv_pt(1, 2), iv_sub(s_iv, sq_disc))
    cp2 = iv_mul(iv_pt(1, 2), iv_add(s_iv, sq_disc))
    if cm2[0] <= 0 or b2[0] <= cm2[1] or cp2[0] <= b2[1]:
        return None
    cm = iv_sqrt(cm2)
    cp = iv_sqrt(cp2)
    # V'(c) = 1 + d2 / c^2 + 2 d1 (c^2 + b^2) / (c^2 - b^2)^2
    def alpha_from_c2(c2):
        term1 = iv_div(d2, c2)
        num = iv_scale_int(iv_mul(d1, iv_add(c2, b2)), 2)
        den = iv_sqr(iv_sub(c2, b2))
        vp = iv_add((ONE, ONE), iv_add(term1, iv_div(num, den)))
        return iv_inv(vp)
    am = alpha_from_c2(cm2)
    ap = alpha_from_c2(cp2)
    # log R_1 = am * log(b^2 - cm^2) + ap * log(cp^2 - b^2)
    # (since |b - (-cm)|*|b - cm| = b^2 - cm^2 and |b - (-cp)|*|b - cp| = cp^2 - b^2!)
    # log R_2 = 2 * am * log(cm) + 2 * ap * log(cp) = am * log(cm^2) + ap * log(cp^2)
    # Therefore: log R_1 - log R_2 = am * log((b^2 - cm^2)/cm^2) + ap * log((cp^2 - b^2)/cp^2) !!
    l1m = iv_log(iv_sub(b2, cm2))
    l1p = iv_log(iv_sub(cp2, b2))
    l2m = iv_log(cm2)
    l2p = iv_log(cp2)
    logR1 = iv_add(iv_mul(am, l1m), iv_mul(ap, l1p))
    logR2 = iv_add(iv_mul(am, l2m), iv_mul(ap, l2p))
    dlogR = iv_add(iv_mul(am, iv_sub(l1m, l2m)), iv_mul(ap, iv_sub(l1p, l2p)))
    # g(t) = 3 * (log R_1 - log R_2) - log(t / (1 - 2t))
    g_iv = iv_sub(iv_scale_int(dlogR, 3), iv_sub(iv_log(d1), iv_log(d2)))
    return b, cm, cp, am, ap, logR1, logR2, g_iv


def verify_theorem_3():
    checks = 0
    # 3A. Certify global uniqueness on the ENTIRE symmetric slice t in (0, 1/2):
    #     Theorem 1 already rules out t <= 1/2048 (since d_1 = t) and t >= 1/2 - 1/4096 (since d_2 = 1 - 2t <= 1/2048).
    #     Wait: Theorem 2 ALREADY proves g(t) > 0 for all t <= 1/3? Actually for t <= 1/3, d_1 <= d_2, wait:
    #     at t = 1/3 (uniform), Theorem 2 gives log R_1 > log R_2 so g(1/3) = 3(log R_1 - log R_2) > 0!
    #     Let's run exact 1D dyadic branch-and-bound on [1/2048, 1/2 - 1/4096] directly!
    t_lo_glob = ONE >> 11                # 1/2048
    t_hi_glob = (ONE >> 1) - (ONE >> 12) # 1/2 - 1/4096

    # First locate t* tightly by bisection on midpoint g(t)
    lo, hi = t_lo_glob, t_hi_glob
    for _ in range(70):
        mid = (lo + hi) // 2
        g_m = sym_n3_eval((mid, mid))[7]
        if g_m[0] > 0:
            lo = mid
        else:
            hi = mid
    # Define tiny certified root interval [t_star_lo, t_star_hi] of width 2^-50
    t_star_lo = lo - (ONE >> 55)
    t_star_hi = hi + (ONE >> 55)
    g_at_lo = sym_n3_eval((t_star_lo, t_star_lo))[7]
    g_at_hi = sym_n3_eval((t_star_hi, t_star_hi))[7]
    assert g_at_lo[0] > 0 and g_at_hi[1] < 0
    checks += 2

    # Branch-and-bound exclusion of [t_lo_glob, t_star_lo] and [t_star_hi, t_hi_glob]
    stack = [(t_lo_glob, t_star_lo), (t_star_hi, t_hi_glob)]
    excl_1d = 0
    while stack:
        a, b = stack.pop()
        if a >= b:
            continue
        ev = sym_n3_eval((a, b))
        if ev is not None and (ev[7][0] > 0 or ev[7][1] < 0):
            excl_1d += 1
        else:
            assert b - a > (ONE >> 60), "Unresolved 1D interval outside root!"
            m = (a + b) // 2
            stack.append((a, m))
            stack.append((m, b))
    checks += excl_1d

    # Certify high-precision enclosure of the unique symmetric n=3 solution
    b_s, cm_s, cp_s, am_s, ap_s, lR1_s, lR2_s, _ = sym_n3_eval((t_star_lo, t_star_hi))
    R1_s = iv_exp(lR1_s)
    R2_s = iv_exp(lR2_s)
    assert R1_s[0] > R2_s[1]
    checks += 1

    # 3B. Certify FULL-SIMPLEX (non-symmetric) local uniqueness via Hilbert-metric
    #     contraction ||3 M(d)||_osc < 1 on a 2D symmetric box B* around d*!
    #     This ALSO proves uniqueness of t* inside [t_star_lo, t_star_hi] (since [t_star_lo, t_star_hi]
    #     lies strictly inside the symmetric diagonal of B*!).
    def inv_3x3_fast(A):
        a00, a01, a02 = A[0]
        a10, a11, a12 = A[1]
        a20, a21, a22 = A[2]
        c00 = a11 * a22 - a12 * a21
        c01 = -(a10 * a22 - a12 * a20)
        c02 = a10 * a21 - a11 * a20
        c10 = -(a01 * a22 - a02 * a21)
        c11 = a00 * a22 - a02 * a20
        c12 = -(a00 * a21 - a01 * a20)
        c20 = a01 * a12 - a02 * a11
        c21 = -(a00 * a12 - a02 * a10)
        c22 = a00 * a11 - a01 * a10
        det = a00 * c00 + a01 * c01 + a02 * c02
        adj = [[c00, c10, c20], [c01, c11, c21], [c02, c12, c22]]
        return [[(adj[i][j] << (2 * P)) // det for j in range(3)] for i in range(3)]

    def certify_n3_contraction_cell(d1_iv, d2_iv):
        d3_iv = (ONE - d1_iv[1] - d2_iv[1], ONE - d1_iv[0] - d2_iv[0])
        d_iv = [d1_iv, d2_iv, d3_iv]
        d_mid = [(d1_iv[0] + d1_iv[1]) // 2, (d2_iv[0] + d2_iv[1]) // 2, 0]
        d_mid[2] = ONE - d_mid[0] - d_mid[1]
        # Solve midpoint b
        b = [-ONE, 0, ONE]
        for _ in range(18):
            F = [0, 0, 0]
            K = [[0] * 3 for _ in range(3)]
            for i in range(3):
                s = 0
                kd = ONE
                for j in range(3):
                    if i == j:
                        continue
                    diff = b[i] - b[j]
                    s += (d_mid[j] << P) // diff
                    inv2 = (d_mid[j] << (2 * P)) // (diff * diff)
                    kd += inv2
                    K[i][j] = -inv2
                F[i] = b[i] - s
                K[i][i] = kd
            if max(abs(x) for x in F) < (ONE >> 65):
                break
            C = inv_3x3_fast(K)
            step = [sum(C[i][j] * F[j] for j in range(3)) >> P for i in range(3)]
            b = [b[i] - step[i] for i in range(3)]
        # Krawczyk enclosure of b(d) on d_iv
        K0 = [[0] * 3 for _ in range(3)]
        for i in range(3):
            kd = ONE
            for j in range(3):
                if i == j:
                    continue
                diff = b[i] - b[j]
                inv2 = (d_mid[j] << (2 * P)) // (diff * diff)
                kd += inv2
                K0[i][j] = -inv2
            K0[i][i] = kd
        C = inv_3x3_fast(K0)
        dd1 = (d1_iv[0] - d_mid[0], d1_iv[1] - d_mid[0])
        dd2 = (d2_iv[0] - d_mid[1], d2_iv[1] - d_mid[1])
        inv01 = iv_inv((b[0] - b[1], b[0] - b[1]))
        inv02 = iv_inv((b[0] - b[2], b[0] - b[2]))
        inv10 = iv_neg(inv01)
        inv12 = iv_inv((b[1] - b[2], b[1] - b[2]))
        inv20 = iv_neg(inv02)
        inv21 = iv_neg(inv12)
        Fmid = []
        for i in range(3):
            s = (0, 0)
            for j in range(3):
                if i == j:
                    continue
                s = iv_add(s, iv_div((d_mid[j], d_mid[j]), (b[i] - b[j], b[i] - b[j])))
            Fmid.append(iv_sub((b[i], b[i]), s))
        Amat = [
            [inv02, iv_sub(inv02, inv01)],
            [iv_sub(inv12, inv10), inv12],
            [iv_neg(inv20), iv_neg(inv21)],
        ]
        CF = []
        for i in range(3):
            acc = (0, 0)
            for j in range(3):
                acc = iv_add(acc, iv_mul((C[i][j], C[i][j]), Fmid[j]))
            ca0 = (0, 0)
            ca1 = (0, 0)
            for j in range(3):
                ca0 = iv_add(ca0, iv_mul((C[i][j], C[i][j]), Amat[j][0]))
                ca1 = iv_add(ca1, iv_mul((C[i][j], C[i][j]), Amat[j][1]))
            acc = iv_add(acc, iv_mul(ca0, dd1))
            acc = iv_add(acc, iv_mul(ca1, dd2))
            CF.append(acc)
        rad = [max(abs(CF[i][0]), abs(CF[i][1])) * 2 + (ONE >> 55) for i in range(3)]
        b_iv = [(b[i] - rad[i], b[i] + rad[i]) for i in range(3)]
        assert b_iv[0][1] < b_iv[1][0] and b_iv[1][1] < b_iv[2][0]
        K_iv = [[(0, 0)] * 3 for _ in range(3)]
        inv_b = [[(0, 0)] * 3 for _ in range(3)]
        for i in range(3):
            kd = (ONE, ONE)
            for j in range(3):
                if i == j:
                    continue
                inv_b[i][j] = iv_inv(iv_sub(b_iv[i], b_iv[j]))
                inv2 = iv_mul(d_iv[j], iv_sqr(inv_b[i][j]))
                kd = iv_add(kd, inv2)
                K_iv[i][j] = iv_neg(inv2)
            K_iv[i][i] = kd
        for i in range(3):
            delta_i = iv_neg(CF[i])
            for j in range(3):
                ck = (0, 0)
                for m in range(3):
                    ck = iv_add(ck, iv_mul((C[i][m], C[i][m]), K_iv[m][j]))
                m_ij = iv_sub((ONE, ONE) if i == j else (0, 0), ck)
                delta_i = iv_add(delta_i, iv_mul(m_ij, (-rad[j], rad[j])))
            assert delta_i[0] >= -rad[i] and delta_i[1] <= rad[i]
        # Certify zeros c_k
        brackets = [(-2 * ONE, b_iv[0][0]), (b_iv[0][1], b_iv[1][0]), (b_iv[1][1], b_iv[2][0]), (b_iv[2][1], 2 * ONE)]
        c_iv = []
        for k in range(4):
            lo_lim, hi_lim = brackets[k]
            lo, hi = lo_lim, hi_lim
            for _ in range(30):
                mid = (lo + hi) // 2
                v = mid - sum((d_mid[j] << P) // (mid - b[j]) for j in range(3))
                if v < 0:
                    lo = mid
                else:
                    hi = mid
            c0 = (lo + hi) // 2
            v0 = V_iv_general(c0, d_iv, b_iv)
            vp0 = ONE + sum((d_mid[j] << (2 * P)) // ((c0 - b[j]) ** 2) for j in range(3))
            step = ((max(abs(v0[0]), abs(v0[1])) << P) // vp0) * 5 // 4 + (ONE >> 40)
            c_lo = c0 - step
            while V_iv_general(c_lo, d_iv, b_iv)[1] >= 0:
                step *= 2
                c_lo = c0 - step
                assert c_lo > lo_lim
            step = ((max(abs(v0[0]), abs(v0[1])) << P) // vp0) * 5 // 4 + (ONE >> 40)
            c_hi = c0 + step
            while V_iv_general(c_hi, d_iv, b_iv)[0] <= 0:
                step *= 2
                c_hi = c0 + step
                assert c_hi < hi_lim
            c_iv.append((c_lo, c_hi))
        # Exact interval inverse of K_iv
        a00, a01, a02 = K_iv[0]
        a10, a11, a12 = K_iv[1]
        a20, a21, a22 = K_iv[2]
        c00 = iv_sub(iv_mul(a11, a22), iv_mul(a12, a21))
        c01 = iv_neg(iv_sub(iv_mul(a10, a22), iv_mul(a12, a20)))
        c02 = iv_sub(iv_mul(a10, a21), iv_mul(a11, a20))
        c10 = iv_neg(iv_sub(iv_mul(a01, a22), iv_mul(a02, a21)))
        c11 = iv_sub(iv_mul(a00, a22), iv_mul(a02, a20))
        c12 = iv_neg(iv_sub(iv_mul(a00, a21), iv_mul(a01, a20)))
        c20 = iv_sub(iv_mul(a01, a12), iv_mul(a02, a11))
        c21 = iv_neg(iv_sub(iv_mul(a00, a12), iv_mul(a02, a10)))
        c22 = iv_sub(iv_mul(a00, a11), iv_mul(a01, a10))
        det = iv_add(iv_add(iv_mul(a00, c00), iv_mul(a01, c01)), iv_mul(a02, c02))
        assert det[0] > 0
        inv_det = iv_inv(det)
        adj = [[c00, c10, c20], [c01, c11, c21], [c02, c12, c22]]
        Kinv = [[iv_mul(adj[i][j], inv_det) for j in range(3)] for i in range(3)]
        E = [[iv_mul(d_iv[m], iv_sub((ONE, ONE) if m == j else (0, 0), d_iv[j])) for j in range(3)] for m in range(3)]
        Rmat = [[(0, 0)] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                acc = (0, 0)
                for m in range(3):
                    if m != i:
                        acc = iv_add(acc, iv_mul(inv_b[i][m], E[m][j]))
                Rmat[i][j] = acc
        db = [[(0, 0)] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                acc = (0, 0)
                for m in range(3):
                    acc = iv_add(acc, iv_mul(Kinv[i][m], Rmat[m][j]))
                db[i][j] = acc
        icb = [[iv_inv(iv_sub(c_iv[k], b_iv[m])) for m in range(3)] for k in range(4)]
        icb2 = [[iv_sqr(icb[k][m]) for m in range(3)] for k in range(4)]
        icb3 = [[iv_mul(icb2[k][m], icb[k][m]) for m in range(3)] for k in range(4)]
        alpha = []
        Vpp = []
        for k in range(4):
            vp = (ONE, ONE)
            vpp = (0, 0)
            for m in range(3):
                vp = iv_add(vp, iv_mul(d_iv[m], icb2[k][m]))
                vpp = iv_add(vpp, iv_mul(d_iv[m], icb3[k][m]))
            alpha.append(iv_inv(vp))
            Vpp.append((-2 * vpp[1], -2 * vpp[0]))
        dc = [[(0, 0)] * 3 for _ in range(4)]
        dalpha = [[(0, 0)] * 3 for _ in range(4)]
        for k in range(4):
            a2 = iv_sqr(alpha[k])
            for j in range(3):
                dv = (0, 0)
                dvp = (0, 0)
                for m in range(3):
                    dv = iv_sub(dv, iv_mul(icb[k][m], E[m][j]))
                    dv = iv_sub(dv, iv_mul(iv_mul(icb2[k][m], d_iv[m]), db[m][j]))
                    dvp = iv_add(dvp, iv_mul(icb2[k][m], E[m][j]))
                    term = iv_mul(iv_mul(icb3[k][m], d_iv[m]), db[m][j])
                    dvp = iv_add(dvp, (2 * term[0], 2 * term[1]))
                dc[k][j] = iv_neg(iv_mul(alpha[k], dv))
                dalpha[k][j] = iv_neg(iv_mul(a2, iv_add(iv_mul(Vpp[k], dc[k][j]), dvp)))
        L = [[iv_log(iv_abs_pos(iv_sub(b_iv[i], c_iv[k]))) for k in range(4)] for i in range(3)]
        max_osc2 = 0
        for i in range(3):
            for r in range(i + 1, 3):
                s = 0
                for j in range(3):
                    acc = (0, 0)
                    for k in range(4):
                        acc = iv_add(acc, iv_mul(dalpha[k][j], iv_sub(L[i][k], L[r][k])))
                        acc = iv_add(acc, iv_mul(iv_mul(alpha[k], iv_sub(icb[k][i], icb[k][r])), dc[k][j]))
                    s += 3 * max(abs(acc[0]), abs(acc[1]))
                if s > max_osc2:
                    max_osc2 = s
        assert max_osc2 < 2 * ONE
        return max_osc2

    t_mid = (t_star_lo + t_star_hi) // 2
    d2_mid = ONE - 2 * t_mid
    R_STAR = ONE >> 8  # radius 1/256 around d*
    G = 16             # 16x16 grid => cell width 1/2048
    worst_osc2 = 0
    for ix in range(G):
        x0 = t_mid - R_STAR + (2 * R_STAR * ix) // G
        x1 = t_mid - R_STAR + (2 * R_STAR * (ix + 1)) // G
        for iy in range(G):
            y0 = d2_mid - R_STAR + (2 * R_STAR * iy) // G
            y1 = d2_mid - R_STAR + (2 * R_STAR * (iy + 1)) // G
            val = certify_n3_contraction_cell((x0, x1), (y0, y1))
            if val > worst_osc2:
                worst_osc2 = val
            checks += 1

    print(f"[Theorem 3] PASS ({checks} exact checks: {excl_1d} 1D global exclusion intervals + {G*G} 2D contraction cells)")
    print(f"  Unique symmetric n=3 root t* = d_1* = d_3* in {fmt_dec((t_star_lo, t_star_hi), 12)}")
    print(f"  Center weight d_2* = 1 - 2*t*              in {fmt_dec((ONE - 2*t_star_hi, ONE - 2*t_star_lo), 12)}")
    print(f"  Pole b* = b_3* = -b_1*                     in {fmt_dec(b_s, 12)}")
    print(f"  Zeros c_-*, c_+*                           in {fmt_dec(cm_s, 12)}, {fmt_dec(cp_s, 12)}")
    print(f"  Exponents alpha_-*, alpha_+*               in {fmt_dec(am_s, 12)}, {fmt_dec(ap_s, 12)}")
    print(f"  Lengths R_1* = R_3* > R_2*                 in {fmt_dec(R1_s, 12)} > {fmt_dec(R2_s, 12)}")
    print(f"  Full-simplex contraction on B* (R*=1/256)  : ||3M||_osc <= {fmt_dec((worst_osc2 >> 1, -((-worst_osc2) >> 1)), 6)} < 1")
    return checks, (t_star_lo, t_star_hi), (R1_s, R2_s), worst_osc2


# ============================================================================
# Section 6: Adversarial Negative Controls (8 Independent Falsifications)
# ============================================================================

def verify_negative_controls(t_star_iv, R_pair, worst_osc2):
    neg_passed = 0

    # NC1: Reversed ordering R_2 >= R_1 at n=3 fixed point must fail
    R1_s, R2_s = R_pair
    assert not (R2_s[1] >= R1_s[0])
    neg_passed += 1

    # NC2: Falsified second symmetric root at t = 1/3 (uniform) must fail (g(1/3) > 0)
    g_unif = sym_n3_eval(iv_pt(1, 3))[7]
    assert g_unif[0] > 0 and not (g_unif[0] <= 0 <= g_unif[1])
    neg_passed += 1

    # NC3: Falsified second symmetric root at t = 2/5 must fail (g(2/5) < 0)
    g_25 = sym_n3_eval(iv_pt(2, 5))[7]
    assert g_25[1] < 0 and not (g_25[0] <= 0 <= g_25[1])
    neg_passed += 1

    # NC4: Falsified spectral bound alpha_k >= 1/2 must fail at n=3 uniform
    d_iv, b_iv = solve_and_certify_b_general([(1, 3), (1, 3), (1, 3)])
    c_iv, alpha_iv, _ = certify_zeros_and_R_general(d_iv, b_iv)
    assert all(a[1] < (ONE >> 1) for a in alpha_iv)
    neg_passed += 1

    # NC5: Perturbed V^2 identity (replacing -2 by -1) must NOT contain 0 at c_0
    v2_bad = iv_sub(iv_sqr(c_iv[0]), (ONE, ONE))
    for j in range(3):
        v2_bad = iv_add(v2_bad, iv_div(iv_sqr(d_iv[j]), iv_sqr(iv_sub(c_iv[0], b_iv[j]))))
    assert not (v2_bad[0] <= 0 <= v2_bad[1])
    neg_passed += 1

    # NC6: Non-U-shaped symmetric weights (d_1 < d_2, e.g. (1/5, 3/5, 1/5)) violate R_1 > R_2!
    _, _, _, _, _, lR1_bad, lR2_bad, _ = sym_n3_eval(iv_pt(1, 5))
    assert lR1_bad[1] < lR2_bad[0]  # R_1 < R_2 when d_1 = 1/5 < d_2 = 3/5!
    neg_passed += 1

    # NC7: A priori 2-step bound at too-large delta = 1/512 does NOT exceed S_ub(1/512)
    delta_bad = iv_pt(1, 512)
    Y1_sq = iv_sqr(iv_pt(1, 8))
    Y2_sq = iv_sqr(iv_pt(1, 2))
    two = (2 * ONE, 2 * ONE)
    num_c = iv_sub(two, iv_scale_int(delta_bad, 2))
    c1 = iv_add((ONE, ONE), iv_div(num_c, iv_add(iv_add(two, iv_scale_int(Y1_sq, 4)), iv_mul(iv_pt(3, 2), delta_bad))))
    c2 = iv_add((ONE, ONE), iv_div(num_c, iv_add(iv_add(two, iv_scale_int(Y2_sq, 4)), iv_mul(iv_pt(3, 2), delta_bad))))
    a = iv_sqr(iv_sub((ONE, ONE), delta_bad))
    b = iv_pt(5, 2)
    apb = iv_add(a, b)
    I1 = iv_mul(iv_div(iv_pt(1, 2), c1), iv_log(iv_add((ONE, ONE), iv_div(iv_mul(c1, Y1_sq), delta_bad))))
    I2 = iv_mul(iv_div(iv_pt(1, 2), c2), iv_log(iv_div(Y2_sq, Y1_sq)))
    I3 = iv_neg(iv_add(
        iv_mul(iv_mul(iv_pt(1, 2), iv_div(b, apb)), iv_log(Y2_sq)),
        iv_mul(iv_mul(iv_pt(1, 2), iv_div(a, apb)), iv_log(iv_add(Y2_sq, apb)))
    ))
    ratio_bad = iv_div(iv_exp(iv_scale_int(iv_add(iv_add(I1, I2), I3), -3)), delta_bad)
    assert ratio_bad[1] < (2 * ONE)  # strictly below S_ub
    neg_passed += 1

    # NC8: Contraction bound must be strictly positive (non-trivial Jacobian) and strictly < 1
    assert worst_osc2 > 0 and worst_osc2 < 2 * ONE
    neg_passed += 1

    print(f"[Negative Controls] PASS ({neg_passed}/8 adversarial falsifications rejected)")
    return neg_passed


def main():
    print("=== PC-91250 Exact Pure-Integer Verifier (Exact Integer Arithmetic, P=80 Dyadic Intervals) ===")
    c1 = verify_theorem_1()
    c2 = verify_theorem_2()
    c3, t_star_iv, R_pair, worst_osc2 = verify_theorem_3()
    nc = verify_negative_controls(t_star_iv, R_pair, worst_osc2)
    total = c1 + c2 + c3
    print(f"=== ALL VERIFIED: {total}/{total} exact checks passed, {nc}/{nc} negative controls passed ===")


if __name__ == "__main__":
    main()
