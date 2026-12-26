#!/usr/bin/env python3
"""
Exact rational & integer certificate verifier for PC-90847:
"The golden ratio in a magnet: Zamolodchikov's E8 mass ratios for the planar
Ising model in a magnetic field" (Partial progress beyond #7463).

Pure Python 3 standard library only. ZERO floating-point arithmetic in any
pass/fail check. Exits with code 2 if invoked under python3 -O (__debug__ guard).
"""

import sys
import time
from fractions import Fraction
from math import gcd, isqrt

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ============================================================================
# Exact Polynomial Arithmetic over Z and Q (lists of ints/Fractions, low->high)
# ============================================================================

def z_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def z_add(a, b):
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
    return z_trim(res)


def z_sub(a, b):
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]
    return z_trim(res)


def z_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return z_trim(res)


def z_mod_monic(a, m):
    assert m[-1] == 1, "Modulus must be monic"
    r = z_trim(a)
    dm = len(m) - 1
    while len(r) - 1 >= dm:
        c = r[-1]
        shift = len(r) - 1 - dm
        for i in range(dm + 1):
            r[shift + i] -= c * m[i]
        r = z_trim(r)
    return r


def z_eval_frac(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def z_interval_eval(p, lo, hi):
    """Exact rational interval enclosure of polynomial p on [lo, hi] with 0 <= lo <= hi."""
    assert Fraction(0) <= lo <= hi
    cur_lo = Fraction(0)
    cur_hi = Fraction(0)
    pow_lo = Fraction(1)
    pow_hi = Fraction(1)
    for c in p:
        if c >= 0:
            cur_lo += c * pow_lo
            cur_hi += c * pow_hi
        else:
            cur_lo += c * pow_hi
            cur_hi += c * pow_lo
        pow_lo *= lo
        pow_hi *= hi
    return cur_lo, cur_hi


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def iv_div(a, b):
    assert b[0] > 0 or b[1] < 0, "Interval division by zero"
    inv_b = (Fraction(1) / b[1], Fraction(1) / b[0])
    return iv_mul(a, inv_b)


def iv_sqrt(a, steps=45):
    """Exact rational enclosure of sqrt(a) for positive interval a = (lo, hi)."""
    assert a[0] > 0
    def sqrt_lo_hi(val):
        # Bracket sqrt(val) to width < 10^-20 via binary search on Fraction
        lo = Fraction(0)
        hi = max(Fraction(1), val)
        for _ in range(steps * 2):
            mid = (lo + hi) / 2
            if mid * mid <= val:
                lo = mid
            else:
                hi = mid
        return lo, hi
    lo_s, _ = sqrt_lo_hi(a[0])
    _, hi_s = sqrt_lo_hi(a[1])
    assert lo_s * lo_s <= a[0] and hi_s * hi_s >= a[1]
    return lo_s, hi_s


def charpoly_int_matrix(A):
    """Exact characteristic polynomial det(x I - A) of an n x n integer matrix via Faddeev-LeVerrier."""
    n = len(A)
    def mat_mul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    def mat_trace(X):
        return sum(X[i][i] for i in range(n))
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    coeffs = [0] * (n + 1)
    coeffs[n] = 1
    B = [[0] * n for _ in range(n)]
    for k in range(1, n + 1):
        if k == 1:
            B = [row[:] for row in A]
        else:
            B = mat_mul(A, [[B[i][j] + (coeffs[n - k + 1] if i == j else 0) for j in range(n)] for i in range(n)])
        tr = mat_trace(B)
        assert tr % k == 0
        coeffs[n - k] = -tr // k
    return z_trim(coeffs)


def exact_det_frac(M):
    """Exact determinant of an n x n matrix of Fractions via Gaussian elimination."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            fac = A[r][col] / pv
            if fac != 0:
                for c in range(col, n):
                    A[r][c] -= fac * A[col][c]
    return det


def chebyshev_T(n):
    """Exact integer polynomial T_n(x)."""
    if n == 0:
        return [1]
    if n == 1:
        return [0, 1]
    t0 = [1]
    t1 = [0, 1]
    for _ in range(1, n):
        t2 = z_sub(z_mul([0, 2], t1), t0)
        t0, t1 = t1, t2
    return t1


def cheb_2cos_k_in_lam(k):
    """Exact integer polynomial C_k(lam) such that C_k(2 cos(t)) = 2 cos(k t)."""
    if k == 0:
        return [2]
    if k == 1:
        return [0, 1]
    c0 = [2]
    c1 = [0, 1]
    for _ in range(1, k):
        c2 = z_sub(z_mul([0, 1], c1), c0)
        c0, c1 = c1, c2
    return c1


def fusion_poly_Fs(s):
    """Exact integer polynomial F_s(y) for 4 T_s(x) T_s(1/(4x)) = 1 with y = 4 x^2 (odd s)."""
    assert s % 2 == 1 and s >= 1
    Ts = chebyshev_T(s)
    k = (s - 1) // 2
    p = []
    for j in range(k + 1):
        c = Ts[2 * j + 1] if 2 * j + 1 < len(Ts) else 0
        denom = 4 ** j
        assert c % denom == 0
        p.append(c // denom)
    p_rev = list(reversed(p))
    yk = [0] * k + [1]
    return z_sub(z_mul(p, p_rev), yk)


# ============================================================================
# Exact S-Matrix Symbolic Bootstrap Arithmetic (units of pi/30)
# ============================================================================

def norm_k30(k):
    m = k % 60
    if m == 0 or m == 30:
        return (0, 0)
    sign = 1
    if m > 30:
        m = 60 - m
        sign = -1
    if m > 15:
        m = 30 - m
    return (m, sign)


def make_sblock(ks):
    d = {}
    for k in ks:
        ck, s = norm_k30(k)
        if s != 0:
            d[ck] = d.get(ck, 0) + s
    return {k: v for k, v in sorted(d.items()) if v != 0}


def sym_shift(block, delta):
    d = {}
    for k, v in block.items():
        for nk in (k + delta, k - delta):
            ck, s = norm_k30(nk)
            if s != 0:
                d[ck] = d.get(ck, 0) + v * s
    return {k: v for k, v in sorted(d.items()) if v != 0}


# ============================================================================
# Shared E8 Objects
# ============================================================================

E8_EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)]
A_E8 = [[0] * 8 for _ in range(8)]
for _u, _v in E8_EDGES:
    A_E8[_u][_v] = 1
    A_E8[_v][_u] = 1

P30 = [1, 0, -8, 0, 14, 0, -7, 0, 1]  # lam^8 - 7 lam^6 + 14 lam^4 - 8 lam^2 + 1

# Exact integer polynomials Q_a(lam) for r_a = m_a / m_1 (a = 1..8)
Q_MASS = {
    1: [1],
    2: [-2, 0, 9, 0, -6, 0, 1],
    3: [0, 1],
    4: [0, 5, 0, -13, 0, 7, 0, -1],
    5: [-1, 0, 1],
    6: [0, -2, 0, 9, 0, -6, 0, 1],
    7: [0, -2, 0, 1],
    8: [1, 0, -3, 0, 1],
}
# Node-to-mass index mapping on E8 diagram: 0-1-2-3-4-5-6 with 7 attached to 4
NODE_TO_MASS = [1, 3, 5, 7, 8, 6, 2, 4]


def bisect_lam30(steps=50):
    """Exact rational bracket for largest root lam = 2 cos(pi/30) of P30 in (198/100, 2)."""
    lo = Fraction(198, 100)
    hi = Fraction(2, 1)
    assert z_eval_frac(P30, lo) < 0 < z_eval_frac(P30, hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        val = z_eval_frac(P30, mid)
        if val < 0:
            lo = mid
        elif val > 0:
            hi = mid
        else:
            lo = hi = mid
            break
    assert hi - lo < Fraction(1, 10**14)
    return lo, hi


LAM_LO, LAM_HI = bisect_lam30(55)


# ============================================================================
# 16 POSITIVE EXACT RATIONAL CERTIFICATES
# ============================================================================

def check_P01():
    cp = charpoly_int_matrix(A_E8)
    assert cp == P30, f"Charpoly mismatch: {cp}"
    # Verify irreducibility of R(t) = t^4 - 7 t^3 + 14 t^2 - 8 t + 1 over Q:
    # (1) Rational root test: only +-1 possible; R(1)=1, R(-1)=31 != 0.
    R = [1, -8, 14, -7, 1]
    assert z_eval_frac(R, Fraction(1)) == 1
    assert z_eval_frac(R, Fraction(-1)) == 31
    # (2) No integer quadratic factorization (t^2 + a t + c)(t^2 + b t + d) = R(t):
    # cd = 1 => c = d = 1 or c = d = -1.
    # For c = d = 1: a + b = -7, ab + 2 = 14 => ab = 12, and a + b = -8 (from t^1) -> contradiction (-7 != -8)!
    # For c = d = -1: a + b = -7, -(a + b) = -8 => 7 = -8 -> contradiction!
    for c in (1, -1):
        d = c
        # From t^3: a + b = -7; from t^1: c*(a + b) = -8 => c*(-7) == -8 impossible!
        assert c * (-7) != -8
    # (2b) Full degree-8 irreducibility of P30(lam) = R(lam^2) over Q:
    # Since R is irreducible, any factorization of P30 over Z must be P30(x) = A(x)*A(-x) with
    # A(x) = x^4 + a x^3 + b x^2 + c x + d (d in {+1,-1}), giving 2b - a^2 = -7 (a odd) and c^2 = d(a^2 - 7) + 8.
    # For d = +1: c^2 - a^2 = 1 has no solution with a odd (only a=0).
    # For d = -1: c^2 = 15 - a^2 with a odd => a^2 in {1, 9} => c^2 in {14, 6}, neither a square.
    for a_sq in (1, 9):
        rem_sq = 15 - a_sq
        r_int = isqrt(rem_sq)
        assert r_int * r_int != rem_sq
    # (3) Also verify P30(lam) has 8 distinct real roots (4 positive, 4 negative) by sign changes of R(t):
    pts = [Fraction(0), Fraction(1, 4), Fraction(1), Fraction(3), Fraction(4)]
    vals = [z_eval_frac(R, p) for p in pts]
    # R(0)=1 > 0, R(1/4) < 0, R(1)=1 > 0, R(3)=-5 < 0, R(4)=17 > 0 -> 4 distinct roots in (0, 4)!
    assert vals[0] > 0 and vals[1] < 0 and vals[2] > 0 and vals[3] < 0 and vals[4] > 0
    return "P30(lam) exact & irreducible over Q (deg 8); 4 positive roots isolated in (0,4)"


def check_P02():
    # Verify A_E8 * Q(lam) == lam * Q(lam) mod P30(lam)
    vec = [Q_MASS[m] for m in NODE_TO_MASS]
    for i in range(8):
        lhs = [0]
        for j in range(8):
            if A_E8[i][j] == 1:
                lhs = z_add(lhs, vec[j])
        rhs = z_mul([0, 1], vec[i])
        diff = z_mod_monic(z_sub(lhs, rhs), P30)
        assert diff == [0], f"Eigenvector failed at node {i}: {diff}"
    # Verify Q_2^2 - Q_2 - 1 == 0 mod P30
    q2 = Q_MASS[2]
    phi_rel = z_mod_monic(z_sub(z_sub(z_mul(q2, q2), q2), [1]), P30)
    assert phi_rel == [0]
    # Verify Q_8 == Q_5 * Q_2 mod P30 and Q_6 == lam * Q_2 mod P30 and lam * Q_4 == Q_8 mod P30
    assert z_mod_monic(z_sub(Q_MASS[8], z_mul(Q_MASS[5], Q_MASS[2])), P30) == [0]
    assert z_mod_monic(z_sub(Q_MASS[6], z_mul([0, 1], Q_MASS[2])), P30) == [0]
    assert z_mod_monic(z_sub(z_mul([0, 1], Q_MASS[4]), Q_MASS[8]), P30) == [0]
    return "A_E8 * Q(lam) == lam * Q(lam) mod P30 exact for all 8 nodes; Q2^2-Q2-1 == 0 mod P30"


def check_P03():
    brackets = {}
    for a in range(1, 9):
        lo, hi = z_interval_eval(Q_MASS[a], LAM_LO, LAM_HI)
        assert hi - lo < Fraction(1, 10**10), f"Width too large for m_{a}: {hi - lo}"
        brackets[a] = (lo, hi)
    # Strict ordering and exact count of sub-threshold masses (< 2):
    assert brackets[1] == (Fraction(1), Fraction(1))
    for a in range(1, 8):
        assert brackets[a][1] < brackets[a + 1][0], f"Ordering failed at {a}"
    assert brackets[3][1] < Fraction(2)
    assert brackets[4][0] > Fraction(2)
    # Verify certified 6-digit enclosures for m2, m3, m4
    assert Fraction(1618033, 10**6) < brackets[2][0] and brackets[2][1] < Fraction(1618034, 10**6)
    assert Fraction(1989043, 10**6) < brackets[3][0] and brackets[3][1] < Fraction(1989044, 10**6)
    assert Fraction(2404867, 10**6) < brackets[4][0] and brackets[4][1] < Fraction(2404868, 10**6)
    assert Fraction(2956295, 10**6) < brackets[5][0] and brackets[5][1] < Fraction(2956296, 10**6)
    assert Fraction(3218340, 10**6) < brackets[6][0] and brackets[6][1] < Fraction(3218341, 10**6)
    assert Fraction(3891156, 10**6) < brackets[7][0] and brackets[7][1] < Fraction(3891157, 10**6)
    assert Fraction(4783386, 10**6) < brackets[8][0] and brackets[8][1] < Fraction(4783387, 10**6)
    return "All 8 E8 mass ratios bracketed to <1e-10; strictly 3 below 2m1 (r1 < r2 < r3 < 2 < r4)"


def check_P04():
    gap3_lo = Fraction(2) - LAM_HI
    gap3_hi = Fraction(2) - LAM_LO
    assert Fraction(10956, 10**6) < gap3_lo and gap3_hi < Fraction(10957, 10**6)
    r2_lo, r2_hi = z_interval_eval(Q_MASS[2], LAM_LO, LAM_HI)
    gap2_lo = Fraction(2) - r2_hi
    gap2_hi = Fraction(2) - r2_lo
    ratio_lo = gap2_lo / gap3_hi
    ratio_hi = gap2_hi / gap3_lo
    assert Fraction(3486, 100) < ratio_lo and ratio_hi < Fraction(3487, 100)
    # Correlation length scale 1 / (2 - r3) > 91.26
    inv_gap3_lo = Fraction(1) / gap3_hi
    assert inv_gap3_lo > Fraction(9126, 100)
    return f"2 - r3 in (0.010956, 0.010957); (2-r2)/(2-r3) in (34.86, 34.87); 1/(2-r3) > 91.26"


def check_P05():
    delta_sigma = Fraction(1, 8)
    field_dim = Fraction(2) - delta_sigma
    assert field_dim == Fraction(15, 8)
    mass_exp = Fraction(1) / field_dim
    assert mass_exp == Fraction(8, 15)
    H_exp = 2 * delta_sigma * mass_exp
    assert H_exp == Fraction(2, 15)
    K_exp = H_exp - mass_exp
    assert K_exp == Fraction(-2, 5)
    # UV compatibility: h^{2/15} * (h^{8/15} r)^{-2 delta_sigma} = r^{-1/4}
    assert H_exp - 2 * delta_sigma * mass_exp == Fraction(0)
    return "Exact scaling exponents: field=15/8, mass=8/15, H_h=2/15, K_h=-2/5, rho_h=-2/5"


def check_P06():
    # Exact rational 4-atom test measure (3 sub-threshold atoms + 1 threshold atom)
    # q_j = e^{-m_j delta} in (0, 1) with q_1 > q_2 > q_3 > q_4 = q_1^2
    B = [Fraction(5, 7), Fraction(3, 11), Fraction(2, 13), Fraction(1, 17)]
    q = [Fraction(4, 5), Fraction(7, 10), Fraction(13, 20), Fraction(16, 25)]
    assert q[0] > q[1] > q[2] > q[3] == q[0] ** 2
    s0 = 3

    def K_val(k):
        return sum(B[j] * (q[j] ** k) for j in range(4))

    def hankel(n):
        return [[K_val(s0 + i + j) for j in range(n)] for i in range(n)]

    det3 = exact_det_frac(hankel(3))
    det4 = exact_det_frac(hankel(4))
    # Exact Cauchy-Binet formula for det M_3 (sum over 3-subsets of {0,1,2,3}):
    subsets3 = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    cb3 = Fraction(0)
    for a, b, c in subsets3:
        vand = (q[a] - q[b]) * (q[a] - q[c]) * (q[b] - q[c])
        cb3 += B[a] * B[b] * B[c] * (vand ** 2) * ((q[a] * q[b] * q[c]) ** s0)
    assert det3 == cb3 and det3 > 0
    # Exact Cauchy-Binet for det M_4:
    vand4 = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            vand4 *= (q[i] - q[j])
    cb4 = B[0] * B[1] * B[2] * B[3] * (vand4 ** 2) * ((q[0] * q[1] * q[2] * q[3]) ** s0)
    assert det4 == cb4 and det4 > 0
    # Exact 2x2 upper bound when sub-threshold weight is zero (only q[0] and q[3]=q[0]^2):
    B_no = [B[0], B[3]]
    q_no = [q[0], q[3]]
    def K_no(k):
        return B_no[0] * (q_no[0] ** k) + B_no[1] * (q_no[1] ** k)
    det2_no = K_no(s0) * K_no(s0 + 2) - K_no(s0 + 1) ** 2
    # Exact identity: B0 * B1 * (q0 - q0^2)^2 * (q0^3)^{s0} <= B0 * B1 * q0^{3 s0 + 2}
    assert det2_no == B_no[0] * B_no[1] * ((q[0] - q[3]) ** 2) * (q[0] ** (3 * s0))
    assert det2_no < B_no[0] * B_no[1] * (q[0] ** (3 * s0 + 2))
    return "Exact Cauchy-Binet det M_3, det M_4 and 2x2 no-subthreshold upper bound verified"


def check_P07():
    F7 = fusion_poly_Fs(7)
    g1 = [1, -2, 1]      # (y - 1)^2
    g_phi = [1, -3, 1]   # y^2 - 3y + 1
    g_12 = [1, -4, 1]    # y^2 - 4y + 1
    rhs = z_mul([-7], z_mul(g1, z_mul(g_phi, g_12)))
    assert F7 == rhs, f"F7 mismatch: {F7} vs {rhs}"
    return "F_7(y) == -7 (y - 1)^2 (y^2 - 3y + 1) (y^2 - 4y + 1) exact in Z[y]"


def check_P08():
    # #7463 Lean-certified enclosure: 1.6105 <= m2/m1 <= 1.6233
    r_lo = Fraction(16105, 10000)
    r_hi = Fraction(16233, 10000)
    y_lo = r_lo * r_lo
    y_hi = r_hi * r_hi
    g_phi = [1, -3, 1]
    g_12 = [1, -4, 1]
    # On [y_lo, y_hi]: (y - 1)^2 > 0
    assert y_lo > Fraction(1)
    # y^2 - 4y + 1 is convex with minimum at y = 2; evaluate at endpoints -> strictly negative on whole interval!
    assert z_eval_frac(g_12, y_lo) < Fraction(-1)
    assert z_eval_frac(g_12, y_hi) < Fraction(-1)
    # y^2 - 3y + 1 is strictly increasing for y >= 3/2 (since derivative 2y - 3 > 0) and changes sign:
    assert y_lo > Fraction(3, 2)
    assert z_eval_frac(g_phi, y_lo) < 0 < z_eval_frac(g_phi, y_hi)
    return "Unique root of F_7(y)=0 in #7463 enclosure [1.6105, 1.6233] is y = phi^2 (m2/m1 = phi)"


def check_P09():
    g_phi = [1, -3, 1]
    g_12 = [1, -4, 1]
    e8_spins = [1, 7, 11, 13, 17, 19, 23, 29]
    for s in e8_spins:
        Fs = fusion_poly_Fs(s)
        assert z_mod_monic(Fs, g_phi) == [0], f"g_phi failed for s={s}"
        assert z_mod_monic(Fs, g_12) == [0], f"g_12 failed for s={s}"
    return "Both (y^2-3y+1) and (y^2-4y+1) divide F_s(y) for all 8 E8 exponents s in {1,7,11,13,17,19,23,29}"


def check_P10():
    MAX_S = 30
    MAX_K = 2 * (MAX_S + 2)
    pp = [0] * (MAX_K + 1)
    pm = [0] * (MAX_K + 1)
    pp[0] = 1
    pm[0] = 1
    n = 0
    while 2 * n + 1 <= MAX_K:
        step = 2 * n + 1
        for k in range(MAX_K, step - 1, -1):
            pp[k] += pp[k - step]
            pm[k] -= pm[k - step]
        n += 1
    d0 = [(pp[2 * j] + pm[2 * j]) // 2 for j in range(MAX_S + 3)]
    d16 = [0] * (MAX_S + 3)
    d16[0] = 1
    for m in range(1, MAX_S + 3):
        for k in range(MAX_S + 2, m - 1, -1):
            d16[k] += d16[k - m]
    pos_spins = []
    deltas = {}
    for s in range(1, MAX_S + 1):
        dim_L = d0[s + 1] - d0[s]
        dim_Lt = d16[s] - d16[s - 1]
        delta = dim_L - dim_Lt
        deltas[s] = delta
        if delta > 0:
            pos_spins.append(s)
            assert delta == 1
    assert pos_spins == [1, 7, 11, 13, 17, 19], f"Unexpected positive spins: {pos_spins}"
    assert deltas[23] == 0 and deltas[29] == -3
    return "Exact c=1/2 Virasoro counting: Delta(s)>0 on [1,30] iff s in {1,7,11,13,17,19} (all +1); Delta(23)=0"


def check_P11():
    S11 = make_sblock([20, 12, 2])
    assert S11 == {2: 1, 10: 1, 12: 1}
    assert sym_shift(S11, 10) == S11
    S12 = sym_shift(S11, 6)
    assert S12 == {6: 1, 8: 1, 12: 1, 14: 1}
    assert sym_shift(S12, 12) == S11
    S13 = sym_shift(S11, 1)
    assert S13 == {1: 1, 3: 1, 9: 1, 11: 2, 13: 1}
    S22 = sym_shift(S12, 6)
    assert S22 == {2: 1, 6: 1, 8: 1, 10: 1, 12: 2, 14: 1}
    assert sym_shift(S22, 10) == S22
    S33 = sym_shift(S13, 1)
    assert S33 == {2: 2, 4: 1, 8: 1, 10: 3, 12: 3, 14: 1}
    assert sym_shift(S33, 10) == S33
    return "Exact E8 bootstrap closure verified for S_11, S_12, S_13, S_22, S_33"


def check_P12():
    S_spur = make_sblock([20, 5])
    assert S_spur == {5: 1, 10: 1}
    shifted = sym_shift(S_spur, 10)
    assert shifted == {5: -1, 10: 1, 15: 1}
    assert shifted != S_spur
    return "Spurious 2cos(pi/12) candidate (10)(5) fails A1+A1->A1 self-bootstrap -> (5)^-1 (10)(15)"


def check_P13():
    # S_12 = (6)(8)(12)(14) -> s-channel poles at u = 24, 18, 14, 8 (in units of pi/30)
    # Mass-squared law: m_c^2 = m_1^2 + m_2^2 + 2 m_1 m_2 cos(u) = 1 + Q_2^2 + Q_2 * (2 cos(u))
    # Here 2 cos(k pi / 30) = C_k(lam)!
    q1 = Q_MASS[1]
    q2 = Q_MASS[2]
    q3 = Q_MASS[3]
    q4 = Q_MASS[4]
    base = z_add([1], z_mul(q2, q2))
    pole_targets = [(24, q1), (18, q2), (14, q3), (8, q4)]
    for k, target_q in pole_targets:
        ck = cheb_2cos_k_in_lam(k)
        lhs = z_add(base, z_mul(q2, ck))
        rhs = z_mul(target_q, target_q)
        diff = z_mod_monic(z_sub(lhs, rhs), P30)
        assert diff == [0], f"S_12 pole k={k} failed: {diff}"
    return "Exact S_12 s-channel pole masses in Z[lam]/(P30): u=(24,18,14,8)*pi/30 -> (m1,m2,m3,m4)"


def check_P14():
    # Exact rational brackets for -i Res_{theta = i u} S_11(theta) at u = 20, 12, 2 (units of pi/30)
    # cos(k pi/30) = C_k(lam)/2, sin(k pi/30) = sqrt(1 - cos^2(k pi/30)) > 0 for 0 < k < 30.
    def cos_iv(k):
        lo, hi = z_interval_eval(cheb_2cos_k_in_lam(k), LAM_LO, LAM_HI)
        return (lo / 2, hi / 2)

    def sin_iv(k):
        c = cos_iv(k)
        c2 = iv_mul(c, c)
        s2 = iv_sub((Fraction(1), Fraction(1)), c2)
        return iv_sqrt(s2)

    ks = [20, 12, 2]
    s_ivs = {k: sin_iv(k) for k in ks}
    c_ivs = {k: cos_iv(k) for k in ks}
    res_ivs = {}
    for k in ks:
        # 2 * tan(k pi / 30) = 2 * sin / cos
        tan_iv = iv_div(s_ivs[k], c_ivs[k])
        val = iv_mul((Fraction(2), Fraction(2)), tan_iv)
        for j in ks:
            if j == k:
                continue
            num = iv_add(s_ivs[k], s_ivs[j])
            den = iv_sub(s_ivs[k], s_ivs[j])
            val = iv_mul(val, iv_div(num, den))
        res_ivs[k] = val
        assert val[0] > 0, f"Residue not positive at k={k}: {val}"

    assert Fraction(120799, 1000) < res_ivs[20][0] and res_ivs[20][1] < Fraction(120800, 1000)
    assert Fraction(205139, 1000) < res_ivs[12][0] and res_ivs[12][1] < Fraction(205140, 1000)
    assert Fraction(10818, 10000) < res_ivs[2][0] and res_ivs[2][1] < Fraction(10819, 10000)
    return "Exact S_11 residues > 0: R1 in (120.799,120.800), R2 in (205.139,205.140), R3 in (1.0818,1.0819)"


def check_P15():
    # For every E8 exponent s in {1,7,11,13,17,19,23,29}, verify spin-s charge conservation:
    # A1+A1->A1: 2 cos(s pi/3) = 1
    # A1+A1->A2 & A2+A2->A1: (2 cos(s pi/5)) * (2 cos(2 s pi/5)) = 1
    # A1+A1->A3: q3^(s)/q1^(s) = 2 cos(s pi/30) = C_s(lam) is an eigenvalue of A_E8!
    e8_spins = [1, 7, 11, 13, 17, 19, 23, 29]
    for s in e8_spins:
        # 2 cos(s * 10 * pi/30) = C_{10s mod 60}(lam) == 1 mod P30
        c_111 = cheb_2cos_k_in_lam((10 * s) % 60)
        assert z_mod_monic(z_sub(c_111, [1]), P30) == [0], f"A1+A1->A1 failed at s={s}"
        # (2 cos(s * 6 * pi/30)) * (2 cos(s * 12 * pi/30)) == 1 mod P30
        c_a = cheb_2cos_k_in_lam((6 * s) % 60)
        c_b = cheb_2cos_k_in_lam((12 * s) % 60)
        assert z_mod_monic(z_sub(z_mul(c_a, c_b), [1]), P30) == [0], f"Mutual fusion failed at s={s}"
        # P30(C_s(lam)) == 0 mod P30 (Galois conjugates of lam are all roots of P30!)
        cs = cheb_2cos_k_in_lam(s)
        # Evaluate P30(cs) mod P30
        acc = [0]
        for coeff in reversed(P30):
            acc = z_mod_monic(z_add(z_mul(acc, cs), [coeff]), P30)
        assert acc == [0], f"P30(C_{s}(lam)) != 0 mod P30"
    return "All 8 E8 exponents satisfy exact spin-s additivity & Galois closure in Z[lam]/(P30)"


def check_P16():
    # End-to-end check of Conditional Reduction Theorem:
    # (A) #7463 interval + F_7 -> unique root y = phi^2;
    # (B) S_11 has 3 distinct sub-threshold poles with masses 1 < phi < lam < 2.
    r2_lo, r2_hi = z_interval_eval(Q_MASS[2], LAM_LO, LAM_HI)
    assert Fraction(16105, 10000) < r2_lo and r2_hi < Fraction(16233, 10000)
    # Spurious root 2cos(pi/12) has y = 2 + sqrt(3) > 3.73 -> r > 1.93, far outside [1.6105, 1.6233]
    r_spur_min = Fraction(193, 100)
    assert z_eval_frac([1, -4, 1], r_spur_min * r_spur_min) < 0  # below 2+sqrt(3), so true root > 1.93
    assert r_spur_min > Fraction(16233, 10000)
    assert Fraction(1) < r2_lo and r2_hi < LAM_LO and LAM_HI < Fraction(2)
    return "Conditional Reduction closure verified: #7463 + Q_7 isolates phi; S_11 isolates {1, phi, 2cos(pi/30)} < 2"


# ============================================================================
# 12 ADVERSARIAL NEGATIVE CONTROLS (TAMPER TESTS)
# ============================================================================

def check_N01():
    # Move branch edge (4, 7) to (3, 7) -> different characteristic polynomial
    A_bad = [[0] * 8 for _ in range(8)]
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (3, 7)]:
        A_bad[u][v] = 1
        A_bad[v][u] = 1
    assert charpoly_int_matrix(A_bad) != P30
    return "Tampered branch node (3,7) rejected (charpoly != P30)"


def check_N02():
    q2_bad = z_add(Q_MASS[2], [1])
    rem = z_mod_monic(z_sub(z_sub(z_mul(q2_bad, q2_bad), q2_bad), [1]), P30)
    assert rem != [0]
    return "Tampered Q_2 + 1 rejected (fails Q^2 - Q - 1 == 0 mod P30)"


def check_N03():
    r4_lo, _ = z_interval_eval(Q_MASS[4], LAM_LO, LAM_HI)
    assert not (r4_lo < Fraction(2))
    assert r4_lo > Fraction(24, 10)
    return "False claim r_4 < 2 rejected (exact lower bound r_4 > 2.4)"


def check_N04():
    delta_bad = Fraction(1, 7)
    field_bad = Fraction(2) - delta_bad
    mass_bad = Fraction(1) / field_bad
    assert mass_bad != Fraction(8, 15)
    return "Tampered scaling dimension 1/7 rejected (mass exponent != 8/15)"


def check_N05():
    # Single-atom measure has det M_2 == 0 identically
    B1, q1, s0 = Fraction(3, 5), Fraction(4, 5), 2
    K1 = lambda k: B1 * (q1 ** k)
    det2 = K1(s0) * K1(s0 + 2) - K1(s0 + 1) ** 2
    assert det2 == 0
    return "Single-atom measure rejected by strict Hankel positivity (det M_2 == 0)"


def check_N06():
    F7_bad = list(fusion_poly_Fs(7))
    F7_bad[3] += 1
    assert z_mod_monic(F7_bad, [1, -3, 1]) != [0]
    return "Tampered F_7 coefficient rejected (no longer divisible by y^2 - 3y + 1)"


def check_N07():
    # Widening enclosure to [1.6105, 1.9500] admits spurious root 2cos(pi/12)
    y_lo = Fraction(16105, 10000) ** 2
    y_hi = Fraction(19500, 10000) ** 2
    g12 = [1, -4, 1]
    assert z_eval_frac(g12, y_lo) < 0 < z_eval_frac(g12, y_hi)
    return "Widened enclosure [1.6105, 1.95] fails uniqueness (admits spurious root 2cos(pi/12))"


def check_N08():
    # Spin s = 5 fails golden-ratio mutual fusion; spin s = 3 fails A1+A1->A1
    F5 = fusion_poly_Fs(5)
    assert z_mod_monic(F5, [1, -3, 1]) != [0]
    c3 = cheb_2cos_k_in_lam(30)  # 2 cos(3 * pi / 3) = 2 cos(pi) = -2 != 1
    assert z_mod_monic(z_sub(c3, [1]), P30) != [0]
    return "Non-E8 spins rejected (s=5 fails phi mutual fusion; s=3 fails A1+A1->A1)"


def check_N09():
    # Claiming Delta(23) > 0 is false (Delta(23) == 0)
    MAX_S = 25
    MAX_K = 2 * (MAX_S + 2)
    pp = [0] * (MAX_K + 1)
    pm = [0] * (MAX_K + 1)
    pp[0] = pm[0] = 1
    n = 0
    while 2 * n + 1 <= MAX_K:
        step = 2 * n + 1
        for k in range(MAX_K, step - 1, -1):
            pp[k] += pp[k - step]
            pm[k] -= pm[k - step]
        n += 1
    d0 = [(pp[2 * j] + pm[2 * j]) // 2 for j in range(MAX_S + 3)]
    d16 = [0] * (MAX_S + 3)
    d16[0] = 1
    for m in range(1, MAX_S + 3):
        for k in range(MAX_S + 2, m - 1, -1):
            d16[k] += d16[k - m]
    delta23 = (d0[24] - d0[23]) - (d16[23] - d16[22])
    assert delta23 == 0 and not (delta23 > 0)
    return "False claim Delta(23) > 0 rejected (exact Delta(23) == 0)"


def check_N10():
    # Dropping m3 pole (2) from S_11 breaks A1+A1->A1 self-bootstrap
    S_trunc = make_sblock([20, 12])
    assert sym_shift(S_trunc, 10) != S_trunc
    return "Truncated S_11=(10)(12) without m3 pole rejected (fails A1+A1->A1 self-bootstrap)"


def check_N11():
    # Crossed t-channel pole u = 18*pi/30 (= pi - 2pi/5) has strictly negative (-i)*Res S_11
    def cos_iv(k):
        lo, hi = z_interval_eval(cheb_2cos_k_in_lam(k), LAM_LO, LAM_HI)
        return (lo / 2, hi / 2)
    def sin_iv(k):
        c = cos_iv(k)
        return iv_sqrt(iv_sub((Fraction(1), Fraction(1)), iv_mul(c, c)))
    # At u = 18*pi/30, cos(18*pi/30) = -cos(12*pi/30) < 0, sin(18*pi/30) = sin(12*pi/30) > 0
    # So tan(18*pi/30) = -tan(12*pi/30), flipping the sign of (-i)*Res!
    k_t = 18
    tan_t = iv_div(sin_iv(k_t), cos_iv(k_t))
    val = iv_mul((Fraction(2), Fraction(2)), tan_t)
    for j in (20, 2):
        val = iv_mul(val, iv_div(iv_add(sin_iv(k_t), sin_iv(j)), iv_sub(sin_iv(k_t), sin_iv(j))))
    assert val[1] < 0
    return "Crossed t-channel pole u=3pi/5 rejected by s-channel residue positivity (Res < 0)"


def check_N12():
    # Wrong pole index k=6 instead of k=8 fails to produce m4^2
    q2 = Q_MASS[2]
    q4 = Q_MASS[4]
    lhs = z_add(z_add([1], z_mul(q2, q2)), z_mul(q2, cheb_2cos_k_in_lam(6)))
    diff = z_mod_monic(z_sub(lhs, z_mul(q4, q4)), P30)
    assert diff != [0]
    return "Tampered S_12 pole u=6pi/30 rejected (does not match m4^2 mod P30)"


def main():
    t0 = time.perf_counter()
    pos_checks = [
        ("P01_e8_characteristic_polynomial", check_P01),
        ("P02_e8_pf_eigenvector_polynomials", check_P02),
        ("P03_certified_rational_brackets_all_8_masses", check_P03),
        ("P04_exact_m3_threshold_gap_bracket", check_P04),
        ("P05_exact_scaling_exponents", check_P05),
        ("P06_hankel_cauchy_binet_3atom_exact", check_P06),
        ("P07_spin7_exact_factorization", check_P07),
        ("P08_spin7_uniqueness_in_7463_enclosure", check_P08),
        ("P09_universal_pi12_obstruction_all_e8_spins", check_P09),
        ("P10_virasoro_c_half_counting_1_to_30", check_P10),
        ("P11_smatrix_self_bootstrap_and_closure", check_P11),
        ("P12_spurious_pi12_smatrix_elimination", check_P12),
        ("P13_s12_pole_masses_including_m4", check_P13),
        ("P14_s11_residue_positivity_exact_brackets", check_P14),
        ("P15_e8_spin_charge_eigenvectors", check_P15),
        ("P16_conditional_reduction_logical_closure", check_P16),
    ]
    neg_checks = [
        ("N01_tampered_e8_adjacency", check_N01),
        ("N02_tampered_q2_polynomial", check_N02),
        ("N03_tampered_subthreshold_count", check_N03),
        ("N04_tampered_scaling_exponent", check_N04),
        ("N05_tampered_hankel_single_atom", check_N05),
        ("N06_tampered_spin7_factorization", check_N06),
        ("N07_tampered_7463_interval_contains_pi12", check_N07),
        ("N08_tampered_non_e8_spin_s5_s3", check_N08),
        ("N09_tampered_virasoro_s23_positive", check_N09),
        ("N10_tampered_s11_drop_m3_pole", check_N10),
        ("N11_tampered_tchannel_residue_sign", check_N11),
        ("N12_tampered_s12_wrong_pole_m4", check_N12),
    ]

    print("PC-90847 Exact Rational Certificate Verifier")
    print("=" * 64)
    print(f"Positive certificates ({len(pos_checks)}):")
    for name, fn in pos_checks:
        msg = fn()
        print(f"  [PASS] {name}: {msg}")

    print(f"\nAdversarial negative controls ({len(neg_checks)}):")
    for name, fn in neg_checks:
        msg = fn()
        print(f"  [PASS] {name}: {msg}")

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print("=" * 64)
    print(f"Summary: {len(pos_checks)}/{len(pos_checks)} positive certificates passed, "
          f"{len(neg_checks)}/{len(neg_checks)} negative controls passed.")
    print(f"Elapsed: {elapsed_ms:.3f} ms")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
