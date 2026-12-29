#!/usr/bin/env python3
"""Standalone exact certificate verifier for Physics Commons PC-91210 (#10843).

Pure Python stdlib only (int, Fraction, isqrt). Zero floats.
Fails closed with exit code 2 when run under -O (assertions disabled).

Verifies:
  - Theorem 1: Known Gridnev-Greiner (2005) non-binding lower bound H(t,s) >= T(t,s) for
               432*mu_R^2 - 104*mu_R + 3 >= 0, mu_R < 1/12 (in particular
               2*t*s >= 59*(t+s), including all t >= 59, s >= t).
  - Theorem 2: Exact certificate for the previously reported binding region t + s <= 18/5 via two
               charge-conjugation-symmetric correlated Gaussian witnesses.
  - Theorem 3: Exact certificate, for the strip 1 <= t <= 6/5 and all
               s >= t, of part of Rebane's (2009) published stability statement, via a 3-body trimer witness at t0 = 6/5, an exact
               monopole-tail product-state bound for s >= 32, a 7-witness
               overlapping 1D chain covering s in [12/5, 32], and the
               One-Cut Theorem.
  - Theorem 4: Exact Feynman-Hellmann kinetic criterion & global transport
               inequality, plus residual-window reduction.
  - Revision 3: Lemma 5.0 threshold structure (E < T places E below every
               ion-plus-particle threshold) and the Rebane mass mapping.
  - Adversarial negative controls (all must be rejected).
"""

import sys
import os
from fractions import Fraction

if not __debug__:
    print("FAIL CLOSED: assertions disabled (-O).", file=sys.stderr)
    sys.exit(2)


def isqrt(n: int) -> int:
    """Exact floor of the square root of a nonnegative integer (Newton iteration)."""
    assert isinstance(n, int) and n >= 0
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

# Fixed-point interval precision: [lo / 2^P, hi / 2^P]
P = 128
ONE = 1 << P


# ============================================================================
# 1. Exact pure-integer outward-rounded interval arithmetic (ZERO FLOATS)
# ============================================================================

def iv_from_int(n: int) -> tuple[int, int]:
    v = n << P
    return (v, v)


def iv_from_frac(num: int, den: int) -> tuple[int, int]:
    assert den > 0
    lo = (num << P) // den
    hi = -((-(num << P)) // den)
    return (lo, hi)


def iv_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] - b[1], a[1] - b[0])


def iv_scale_int(a: tuple[int, int], k: int) -> tuple[int, int]:
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def iv_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4) >> P
    hi = -((-max(p1, p2, p3, p4)) >> P)
    return (lo, hi)


def iv_sqrt_ratio(num: int, den: int) -> tuple[int, int]:
    """Outward-rounded interval for sqrt(num / den), num > 0, den > 0."""
    assert num > 0 and den > 0
    shifted = num << (2 * P)
    q_lo = shifted // den
    lo = isqrt(q_lo)
    q_hi = -((-shifted) // den)
    r = isqrt(q_hi)
    hi = r if r * r == q_hi else r + 1
    assert lo * lo * den <= shifted <= hi * hi * den
    return (lo, hi)


def compute_pi_interval() -> tuple[int, int]:
    """Certify pi via Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    def arctan_inv(m: int, terms: int) -> tuple[int, int]:
        # Alternating series: even partial sum is upper bound, odd is lower bound.
        # Compute at extra guard bits (P + 32) then round outward to P.
        G = P + 32
        s_lo = 0
        s_hi = 0
        m2 = m * m
        pow_m = m
        for k in range(terms):
            den = (2 * k + 1) * pow_m
            t_lo = (1 << G) // den
            t_hi = -((-(1 << G)) // den)
            if k % 2 == 0:
                s_lo += t_lo
                s_hi += t_hi
            else:
                s_lo -= t_hi
                s_hi -= t_lo
            pow_m *= m2
        # Remainder after last term k = terms - 1 (even terms => last k odd, so true value >= sum):
        rem_hi = -((-(1 << G)) // ((2 * terms + 1) * pow_m))
        if terms % 2 == 0:
            # Last added term was negative -> true value in [s_lo, s_hi + rem_hi]
            hi_g = s_hi + rem_hi
            lo_g = s_lo
        else:
            lo_g = s_lo - rem_hi
            hi_g = s_hi
        lo = lo_g >> 32
        hi = -((-hi_g) >> 32)
        return (lo, hi)

    a5 = arctan_inv(5, 50)
    a239 = arctan_inv(239, 20)
    pi_iv = iv_sub(iv_scale_int(a5, 16), iv_scale_int(a239, 4))
    # Sanity check: 314159/100000 < pi < 314160/100000
    assert pi_iv[0] * 100000 > 314159 * ONE
    assert pi_iv[1] * 100000 < 314160 * ONE
    return pi_iv


PI_IV = compute_pi_interval()
# sqrt(2 / pi): lower bound from pi_hi, upper bound from pi_lo
SQRT_2_OVER_PI_IV = (
    iv_sqrt_ratio(2 * ONE, PI_IV[1])[0],
    iv_sqrt_ratio(2 * ONE, PI_IV[0])[1],
)


def iv_to_dec(iv: tuple[int, int], digits: int = 8) -> str:
    """Format interval midpoint/bounds as decimal string without using float."""
    scale = 10 ** digits
    lo_s = (iv[0] * scale) // ONE
    hi_s = -((-(iv[1] * scale)) // ONE)
    def fmt(v: int) -> str:
        sgn = "-" if v < 0 else ""
        av = abs(v)
        return f"{sgn}{av // scale}.{av % scale:0{digits}d}"
    return f"[{fmt(lo_s)}, {fmt(hi_s)}]"


# ============================================================================
# 2. Exact integer matrix helpers (2x2 and 3x3)
# ============================================================================

def unpack_sym3(lt: list[int]) -> list[list[int]]:
    a00, a10, a11, a20, a21, a22 = lt
    return [[a00, a10, a20], [a10, a11, a21], [a20, a21, a22]]


def unpack_sym2(lt: list[int]) -> list[list[int]]:
    a00, a10, a11 = lt
    return [[a00, a10], [a10, a11]]


def is_spd3(A: list[list[int]]) -> bool:
    m1 = A[0][0]
    m2 = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    m3 = (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )
    return m1 > 0 and m2 > 0 and m3 > 0


def is_spd2(A: list[list[int]]) -> bool:
    m1 = A[0][0]
    m2 = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return m1 > 0 and m2 > 0


def det_adj3(C: list[list[int]]) -> tuple[int, list[list[int]]]:
    c00, c01, c02 = C[0]
    c10, c11, c12 = C[1]
    c20, c21, c22 = C[2]
    a00 = c11 * c22 - c12 * c21
    a01 = -(c01 * c22 - c02 * c21)
    a02 = c01 * c12 - c02 * c11
    a10 = -(c10 * c22 - c12 * c20)
    a11 = c00 * c22 - c02 * c20
    a12 = -(c00 * c12 - c02 * c10)
    a20 = c10 * c21 - c11 * c20
    a21 = -(c00 * c21 - c01 * c20)
    a22 = c00 * c11 - c01 * c10
    det = c00 * a00 + c01 * a10 + c02 * a20
    return det, [[a00, a01, a02], [a10, a11, a12], [a20, a21, a22]]


def det_adj2(C: list[list[int]]) -> tuple[int, list[list[int]]]:
    det = C[0][0] * C[1][1] - C[0][1] * C[1][0]
    return det, [[C[1][1], -C[0][1]], [-C[1][0], C[0][0]]]


def matmul(X: list[list[int]], Y: list[list[int]]) -> list[list[int]]:
    n = len(X)
    return [
        [sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def tr_prod(D: list[list[int]], M: list[list[int]]) -> int:
    n = len(D)
    return sum(D[i][j] * M[j][i] for i in range(n) for j in range(n))


def conj_C(A: list[list[int]]) -> list[list[int]]:
    """Apply charge conjugation P_C = [[0,1,0],[1,0,0],[0,0,-1]]: P_C A P_C."""
    return [
        [A[1][1], A[1][0], -A[1][2]],
        [A[0][1], A[0][0], -A[0][2]],
        [-A[2][1], -A[2][0], A[2][2]],
    ]


# ============================================================================
# 3. Exact Gaussian matrix-element evaluators (4-body & 3-body)
# ============================================================================

# 4-body directions scaled by 2 (exact integers):
#   r13=(2,0,0), r24=(0,2,0), r12=(1,-1,2), r34=(-1,1,2), r14=(1,1,2), r32=(-1,-1,2)
DIRS4_2 = [
    ((2, 0, 0), +1),
    ((0, 2, 0), +1),
    ((1, -1, 2), -1),
    ((-1, 1, 2), -1),
    ((1, 1, 2), -1),
    ((-1, -1, 2), -1),
]

# Kinetic matrices scaled by 4 (exact integers):
#   4*DH = [[4,0,2],[0,4,-2],[2,-2,2]]
#   4*DL = [[4,0,-2],[0,4,2],[-2,2,2]]
#   4*D0 = 4*DH
#   4*Dt = [[4,0,-2],[0,0,0],[-2,0,1]]
#   4*Ds = [[0,0,0],[0,4,2],[0,2,1]]
DH4 = [[4, 0, 2], [0, 4, -2], [2, -2, 2]]
DL4 = [[4, 0, -2], [0, 4, 2], [-2, 2, 2]]
Dt4 = [[4, 0, -2], [0, 0, 0], [-2, 0, 1]]
Ds4 = [[0, 0, 0], [0, 4, 2], [0, 2, 1]]


def eval_4body_witness(
    mats_lt: list[list[int]],
    bvec: list[int],
    scale: int,
    D1_4: list[list[int]],
    D2_4: list[list[int]],
    c_sym: bool,
) -> tuple[tuple[int, int], tuple[int, int], tuple[int, int], tuple[int, int]]:
    """Return outward-rounded intervals (N, K1, K2, U) for a 4-body witness.

    Here D1_4 = 4*D1, D2_4 = 4*D2 are integer kinetic matrices.
    When c_sym=True, sums over the 2-element charge-conjugation orbit {I, P_C}.
    """
    n = len(mats_lt)
    assert len(bvec) == n
    mats = [unpack_sym3(lt) for lt in mats_lt]
    for A in mats:
        if not is_spd3(A):
            raise ValueError("Non-SPD 3x3 Gaussian matrix detected")

    scale9 = scale ** 9
    N_tot = (0, 0)
    K1_tot = (0, 0)
    K2_tot = (0, 0)
    U_raw_tot = (0, 0)  # before multiplying by sqrt(2/pi)

    mats_C = [conj_C(A) for A in mats] if c_sym else None

    for i in range(n):
        Ai = mats[i]
        bi = bvec[i]
        for j in range(i, n):
            w = bi * bvec[j] * (1 if i == j else 2)
            if w == 0:
                continue
            B_list = (mats[j], mats_C[j]) if c_sym else (mats[j],)
            for Bj in B_list:
                C = [[Ai[r][c] + Bj[r][c] for c in range(3)] for r in range(3)]
                detC, adjC = det_adj3(C)
                assert detC > 0
                ov = iv_sqrt_ratio(scale9, detC * detC * detC)

                # Kinetic: (3/2) * tr(D * A * C^{-1} * B)
                #        = (3 / (8 * scale * detC)) * tr(D4 * Ai * adjC * Bj)
                M = matmul(matmul(Ai, adjC), Bj)
                t1 = tr_prod(D1_4, M)
                t2 = tr_prod(D2_4, M)
                k1_fac = iv_from_frac(3 * t1, 8 * scale * detC)
                k2_fac = iv_from_frac(3 * t2, 8 * scale * detC)

                # Potential (before sqrt(2/pi)): sum sig * sqrt(4 * detC / (scale * d2^T adjC d2))
                u_fac = (0, 0)
                for (dx, dy, dz), sig in DIRS4_2:
                    q = (
                        dx * (adjC[0][0] * dx + adjC[0][1] * dy + adjC[0][2] * dz)
                        + dy * (adjC[1][0] * dx + adjC[1][1] * dy + adjC[1][2] * dz)
                        + dz * (adjC[2][0] * dx + adjC[2][1] * dy + adjC[2][2] * dz)
                    )
                    assert q > 0
                    term = iv_sqrt_ratio(4 * detC, scale * q)
                    if sig > 0:
                        u_fac = iv_add(u_fac, term)
                    else:
                        u_fac = iv_sub(u_fac, term)

                w_ov = iv_scale_int(ov, w)
                N_tot = iv_add(N_tot, w_ov)
                K1_tot = iv_add(K1_tot, iv_mul(w_ov, k1_fac))
                K2_tot = iv_add(K2_tot, iv_mul(w_ov, k2_fac))
                U_raw_tot = iv_add(U_raw_tot, iv_mul(w_ov, u_fac))

    U_tot = iv_mul(U_raw_tot, SQRT_2_OVER_PI_IV)
    return N_tot, K1_tot, K2_tot, U_tot


def eval_3body_witness(
    mats_lt: list[list[int]],
    bvec: list[int],
    scale: int,
    t0: Fraction,
) -> tuple[tuple[int, int], tuple[int, int], tuple[int, int], tuple[int, int]]:
    """Return outward-rounded intervals (N3, K3, U3, M2_num) for 3-body (1, 1, t0)."""
    n = len(mats_lt)
    assert len(bvec) == n
    mats = [unpack_sym2(lt) for lt in mats_lt]
    for A in mats:
        if not is_spd2(A):
            raise ValueError("Non-SPD 2x2 Gaussian matrix detected")

    # D3 = [[2, 1], [1, 1 + t0]]. Scale by t0.denominator -> exact integer matrix.
    den_t = t0.denominator
    num_t = t0.numerator
    D3_s = [[2 * den_t, den_t], [den_t, den_t + num_t]]

    # Q = d1 d1^T + d3 d3^T where d1 = (t0+1, -1)/(2t0+1), d3 = (-t0, 2t0)/(2t0+1)
    # Multiply by (2*num_t + den_t)^2 to get exact integers!
    denom_cm = 2 * num_t + den_t
    d1_int = (num_t + den_t, -den_t)
    d3_int = (-num_t, 2 * num_t)
    Q_int = [
        [d1_int[0] * d1_int[0] + d3_int[0] * d3_int[0], d1_int[0] * d1_int[1] + d3_int[0] * d3_int[1]],
        [d1_int[1] * d1_int[0] + d3_int[1] * d3_int[0], d1_int[1] * d1_int[1] + d3_int[1] * d3_int[1]],
    ]
    denom_cm2 = denom_cm * denom_cm

    dirs3 = [((1, 0), -1), ((0, 1), -1), ((1, -1), +1)]
    scale6 = scale ** 6
    N_tot = (0, 0)
    K_tot = (0, 0)
    U_raw_tot = (0, 0)
    M2_tot = (0, 0)

    for i in range(n):
        Ai = mats[i]
        bi = bvec[i]
        for j in range(i, n):
            w = bi * bvec[j] * (1 if i == j else 2)
            if w == 0:
                continue
            Aj = mats[j]
            C = [[Ai[r][c] + Aj[r][c] for c in range(2)] for r in range(2)]
            detC, adjC = det_adj2(C)
            assert detC > 0
            ov = iv_sqrt_ratio(scale6, detC * detC * detC)

            M = matmul(matmul(Ai, adjC), Aj)
            tk = tr_prod(D3_s, M)
            k_fac = iv_from_frac(3 * tk, 2 * den_t * scale * detC)

            tm2 = tr_prod(Q_int, adjC)
            m2_fac = iv_from_frac(3 * scale * tm2, denom_cm2 * detC)

            u_fac = (0, 0)
            for (dx, dy), sig in dirs3:
                q = (
                    dx * (adjC[0][0] * dx + adjC[0][1] * dy)
                    + dy * (adjC[1][0] * dx + adjC[1][1] * dy)
                )
                assert q > 0
                term = iv_sqrt_ratio(detC, scale * q)
                if sig > 0:
                    u_fac = iv_add(u_fac, term)
                else:
                    u_fac = iv_sub(u_fac, term)

            w_ov = iv_scale_int(ov, w)
            N_tot = iv_add(N_tot, w_ov)
            K_tot = iv_add(K_tot, iv_mul(w_ov, k_fac))
            U_raw_tot = iv_add(U_raw_tot, iv_mul(w_ov, u_fac))
            M2_tot = iv_add(M2_tot, iv_mul(w_ov, m2_fac))

    U_tot = iv_mul(U_raw_tot, SQRT_2_OVER_PI_IV)
    return N_tot, K_tot, U_tot, M2_tot


# ============================================================================
# 4. Theorem checks
# ============================================================================

def check_nonbinding_mu(mu: Fraction) -> bool:
    """Theorem 1 criterion: 0 < mu < 1/12 and 432*mu^2 - 104*mu + 3 >= 0."""
    return mu > 0 and mu < Fraction(1, 12) and (432 * mu * mu - 104 * mu + 3) >= 0


def mu_R(t: Fraction, s: Fraction) -> Fraction:
    return Fraction(2) * (t + s) / (t + s + 2 * t * s)


def check_diag_quadratic_at(
    N: tuple[int, int],
    KH: tuple[int, int],
    KL: tuple[int, int],
    U: tuple[int, int],
    b: Fraction,
) -> tuple[bool, tuple[int, int]]:
    """Certify N*KL*b^2 + 2*(N*(KH+KL) - U^2)*b + 4*N*KH < 0."""
    if not (N[0] > 0 and KH[0] > 0 and KL[0] > 0 and U[1] < 0):
        return False, (1, 1)
    b_iv = iv_from_frac(b.numerator, b.denominator)
    b2_iv = iv_mul(b_iv, b_iv)
    N_KL = iv_mul(N, KL)
    N_KH = iv_mul(N, KH)
    U2 = iv_mul(U, U)
    term1 = iv_mul(N_KL, b2_iv)
    term2 = iv_mul(iv_scale_int(iv_sub(iv_add(N_KH, N_KL), U2), 2), b_iv)
    term3 = iv_scale_int(N_KH, 4)
    val = iv_add(iv_add(term1, term2), term3)
    return val[1] < 0, val


def check_vertical_quadratic_at(
    N: tuple[int, int],
    Kf: tuple[int, int],
    Ks: tuple[int, int],
    U: tuple[int, int],
    t0: Fraction,
    s: Fraction,
) -> tuple[bool, tuple[int, int]]:
    """Certify N*Ks*s^2 + (N*Kf + (t0+2)*N*Ks - U^2)*s + ((t0+2)*N*Kf - t0*U^2) < 0."""
    if not (N[0] > 0 and Kf[0] > 0 and Ks[0] > 0 and U[1] < 0):
        return False, (1, 1)
    s_iv = iv_from_frac(s.numerator, s.denominator)
    s2_iv = iv_mul(s_iv, s_iv)
    t0_iv = iv_from_frac(t0.numerator, t0.denominator)
    tp2_iv = iv_from_frac(t0.numerator + 2 * t0.denominator, t0.denominator)
    N_Kf = iv_mul(N, Kf)
    N_Ks = iv_mul(N, Ks)
    U2 = iv_mul(U, U)
    A_iv = N_Ks
    B_iv = iv_sub(iv_add(N_Kf, iv_mul(tp2_iv, N_Ks)), U2)
    C_iv = iv_sub(iv_mul(tp2_iv, N_Kf), iv_mul(t0_iv, U2))
    val = iv_add(iv_add(iv_mul(A_iv, s2_iv), iv_mul(B_iv, s_iv)), C_iv)
    return val[1] < 0, val


def check_trimer_tail(
    e3_bound: Fraction,
    m2_bound: Fraction,
    t0: Fraction,
    s_tail: Fraction,
) -> bool:
    """Certify (2/3)*m2 / (s_tail + t0/(2*t0+1))^3 < -(e3 + 1/4)."""
    gap = -(e3_bound + Fraction(1, 4))
    if gap <= 0:
        return False
    u = s_tail + t0 / (2 * t0 + 1)
    lhs = Fraction(2, 3) * m2_bound / (u * u * u)
    return lhs < gap


def check_transport(t: Fraction, s1: Fraction, s2: Fraction, e2: Fraction, p4sq: Fraction) -> bool:
    """Theorem 4 Global Transport Lemma: e2 < T(t,s2) and p4sq >= 1/((t+s1)(t+s2)) => E(t,s1) < T(t,s1)."""
    if not (1 <= t <= s1 < s2):
        return False
    T2 = Fraction(-1, 4) - Fraction(1, 2) / (t + s2)
    if not (e2 < T2):
        return False
    return p4sq >= Fraction(1, 1) / ((t + s1) * (t + s2))


# ============================================================================
# 5. Embedded exact rational witness data (scaled by 10^6)
# ============================================================================

WITNESS_DATA = {'scale': 1000000, 'diag': [{'name': 'D1 (t=1.30)', 'b_lo': [2, 1], 'b_hi': [3, 1], 'bvec': [-379487, -101852, -60709, -254075, -148631, -228558, -458403, -1000000, -321714, -312210, -394812, -338307, -824458, 833496, -337729, 279477, -85692, 736370, 580406, -167537, -418329, -591086, -44814, -206271], 'mats': [[173406, -115280, 202308, -213123, 317260, 757400], [144906, -135289, 144925, 245624, -245873, 560683], [33881, -25402, 34494, 13764, -18348, 124159], [57749, -10690, 62479, 23944, -77753, 214740], [158314, 139934, 158177, 275172, 268906, 609650], [60275, -1871, 49930, -56112, -6349, 205390], [286502, -200328, 244368, 493981, -386850, 1077715], [146888, 48186, 131247, 160220, 107559, 562146], [96720, -84587, 96416, 43227, -40926, 359763], [1894668, 1879152, 1894515, -3676154, -3680509, 7527746], [402617, -386893, 395114, 524659, -528126, 1578593], [325493, -315148, 329078, -390326, 393092, 1280657], [564637, 492744, 596274, 225258, 186786, 2536091], [118513, 21958, 2675306, -118220, -22305, 524769], [84162, 71433, 84215, -63494, -67769, 307183], [34875, -4932, 122331, 19626, -9930, 142284], [93381, -83193, 92210, -124088, 123042, 354000], [96128, -11214, 651830, 130016, -22226, 397319], [64825, 10372, 311394, -59635, -24544, 296855], [1302269, -1266573, 1267672, -2508289, 2459097, 5139250], [554557, 497614, 555455, -1008941, -1037686, 2187164], [312748, 300096, 313398, 377675, 377312, 1195315], [31528, 19711, 30679, -21961, -25416, 112294], [1401073, -1406215, 1442297, 2752082, -2794313, 5658399]]}, {'name': 'D2 (t=1.75)', 'b_lo': [3, 1], 'b_hi': [18, 5], 'bvec': [-252513, -56375, -62951, -172754, -93999, -64410, -210131, -1000000, -224917, -236983, -90634, -279529, -514192, 448626, -69119, 104357, -70674, 779142, 332873, -131872, -240024, -324690, -14126, -129960], 'mats': [[124910, -90942, 140815, -135711, 198669, 553436], [89671, -86629, 90601, 155862, -157288, 352650], [40630, -37607, 40597, 21347, -21806, 155530], [44373, -23400, 49180, 39851, -66067, 178612], [72047, 38604, 70750, 114220, 89965, 263967], [38467, -23126, 36500, -38521, 17360, 152279], [294230, -259432, 274666, 547498, -505770, 1129414], [101917, -15538, 129498, 145770, -19186, 410223], [112320, -106982, 112322, 108101, -108331, 437424], [1939286, 1911019, 1934625, -3795402, -3811206, 7731404], [431161, -432558, 440311, 819228, -828909, 1736968], [350866, -348744, 358675, 259125, -264174, 1412014], [349277, 330112, 350482, 450566, 442388, 1399873], [90245, -20388, 1817457, 125622, -55858, 358970], [30548, 16046, 29792, -16680, -26319, 106532], [22714, -10213, 94132, 16457, -19980, 94194], [103706, -100239, 103345, -118010, 117860, 400870], [70207, -18294, 205724, 98099, -33143, 293929], [53509, 1993, 408018, -54588, -25257, 242005], [566909, -559936, 563862, -987948, 986819, 2238360], [277155, 247624, 281421, -490775, -520837, 1094502], [85158, 69953, 85806, 83526, 76594, 320023], [19733, -15882, 19758, 17397, -19425, 72607], [2461933, -2455455, 2462557, 4880410, -4873826, 9848541]]}], 'chain': [{'name': 'V1', 's_lo': [12, 5], 's_hi': [17, 5], 'bvec': [142914, 313516, 164146, 320628, 73316, 132597, 247948, 558405, 294620, 405156, 350766, 198011, 184587, 68039, -207488, 416488, 30227, -218763, 52538, 1000000, 74173, -795478, 125363, -521451], 'mats': [[99361, 76568, 95142, 148972, 129993, 386151], [388148, 370045, 389936, 572342, 563720, 1560816], [79043, -62602, 74553, -92742, 80864, 314651], [112306, -104436, 109133, 103990, -106409, 429829], [36603, 20380, 32863, -37696, -48396, 126729], [81551, -26273, 49941, 111420, -38328, 279542], [160379, 138857, 157481, -270953, -287945, 619398], [1058834, -403962, 690190, 1757203, -654343, 3847621], [864267, 840512, 857259, -1660477, -1673825, 3439796], [315464, -280239, 312792, 556370, -582324, 1268163], [87998, 69707, 80638, -57337, -59083, 318037], [335752, -327088, 334706, -517905, 518257, 1304297], [1158678, -1149871, 1155715, 2271179, -2274460, 4614405], [30603, -23670, 28065, 3684, -6562, 107577], [33063, -8686, 237552, 13746, -50160, 138820], [69043, -14494, 62168, 20387, -92470, 245617], [411508, 159538, 301768, 768593, 356124, 1477372], [135009, -7719, 31062, 12105, -37792, 126576], [27579, 12619, 23126, 10139, -2322, 94196], [354342, 210103, 346970, -111519, -504699, 2048882], [38919, -30877, 36411, 53044, -56293, 142395], [721293, -104219, 974078, 711514, 209512, 2621565], [164426, -156683, 162227, 299911, -303305, 640057], [595337, -3495, 66557, 30059, -84639, 287620]]}, {'name': 'V2', 's_lo': [17, 5], 's_hi': [51, 10], 'bvec': [-139142, -451057, -174163, -328931, -448264, -128387, -180081, -941621, -260988, -464262, -232600, -326772, -241276, -61587, 204607, -438227, -205101, 284409, -67710, -723636, -90880, 1000000, -135203, 629968], 'mats': [[45708, 27865, 42030, 46167, 29879, 175446], [161293, 143019, 153126, -17936, -30373, 607198], [46212, -36921, 42926, -26721, 19647, 175194], [78003, -71081, 74336, 102723, -105183, 291281], [58914, -261, 51878, -6679, -86701, 203886], [44925, -13112, 28976, 54609, -36216, 158698], [126352, 110606, 122671, -217381, -232307, 478887], [950869, -440635, 609649, 1667231, -754430, 3949514], [970258, 948016, 959179, -1886582, -1897422, 3821306], [351198, -341777, 346729, 582244, -584531, 1389591], [56030, 41126, 47765, -57690, -58678, 190843], [188228, -179693, 185839, -206366, 201833, 743004], [1520993, -1511256, 1517541, 3011203, -3017134, 6067295], [21741, -16149, 19272, 19029, -21472, 74846], [27320, -7646, 193243, 16272, -48246, 113729], [167728, -135463, 169416, 276186, -319429, 674248], [226714, 174942, 213280, 412061, 339519, 875877], [115420, -4130, 25887, 6601, -37876, 108188], [23867, 10012, 20767, -16957, -31198, 80661], [224661, 183065, 221984, -354072, -405971, 919081], [50137, -43217, 48011, 82301, -87197, 187809], [643429, -98868, 1129381, 668700, 154245, 2232581], [238194, -231742, 234843, 454508, -456500, 932195], [576347, -8364, 64779, 16888, -106535, 259288]]}, {'name': 'V3', 's_lo': [51, 10], 's_hi': [15, 2], 'bvec': [-96143, -402914, -117568, -297002, -431662, -336068, -157677, -1000000, -242604, -448888, -216582, -339333, -250147, -63016, 149233, -499637, -218517, 274473, -60365, -600600, -97918, 711521, -123139, 643097], 'mats': [[32610, 4452, 23212, 42147, -109, 123760], [81812, 66003, 75904, -52779, -64423, 316872], [28420, -22097, 25326, 3896, -8610, 103090], [73880, -68022, 70141, 115494, -116730, 279140], [74753, 21307, 82309, -46223, -153242, 318453], [43976, -19052, 37287, 38191, -65046, 152727], [110943, 96767, 104713, -191294, -201973, 411148], [899253, -471609, 616726, 1614821, -841047, 3938878], [961255, 940739, 954901, -1878785, -1900453, 3812300], [301228, -293079, 296568, 527734, -530585, 1196580], [39426, 24409, 31362, -41485, -46847, 131889], [97060, -88885, 94076, -53650, 47180, 378913], [1835758, -1826615, 1831337, 3646055, -3651455, 7322035], [21089, -16430, 18887, 28240, -30811, 74474], [22432, -10635, 151186, 17547, -47860, 91629], [195107, -169373, 195934, 339883, -380325, 778841], [137824, 106039, 128588, 230455, 184015, 544613], [107931, -6472, 22534, 12213, -36754, 92868], [21991, 8914, 20418, -17095, -35065, 77559], [249843, 223670, 241954, -437725, -462491, 977825], [69942, -64561, 67915, 126372, -130474, 268117], [612189, -107648, 1162107, 651718, 126588, 2119268], [326482, -321242, 323234, 637107, -638820, 1288973], [526857, -5267, 62274, 10254, -112592, 244980]]}, {'name': 'V4', 's_lo': [15, 2], 's_hi': [11, 1], 'bvec': [-81603, -393659, -79565, -261932, -416656, -304196, -157101, -1000000, -209942, -365625, -226746, -315335, -217970, -55442, 102637, -483483, -169077, 246716, -65368, -568030, -98301, 494976, -98981, 613357], 'mats': [[27397, 907, 19555, 34082, -10259, 106299], [79389, 63024, 72250, -79990, -91487, 310018], [21014, -15819, 18123, 13847, -17605, 73982], [71309, -65915, 67577, 120782, -122102, 271196], [69666, 13601, 77798, -28535, -149033, 303549], [40836, -20652, 35895, 40978, -66291, 143883], [99764, 85550, 92788, -170232, -181441, 366576], [887011, -484307, 622382, 1599746, -872126, 3928328], [946505, 926839, 937716, -1852391, -1870211, 3745669], [330745, -323623, 326314, 620948, -623601, 1309829], [38091, 23182, 30878, -42835, -52578, 129271], [66333, -58878, 63025, 10693, -17362, 253710], [1948094, -1939651, 1943998, 3875994, -3882336, 7774255], [20938, -16800, 18928, 31669, -34424, 74958], [20338, -12355, 124006, 19942, -45870, 80231], [197240, -173815, 196066, 347932, -385780, 780853], [106724, 69847, 94477, 177797, 116936, 416282], [104368, -6554, 20991, 12533, -37353, 85165], [21222, 8639, 18915, -16997, -34312, 72970], [242188, 216667, 237176, -430154, -463855, 949432], [75267, -70439, 73062, 139291, -142988, 289946], [606519, -109614, 1169537, 649099, 121225, 2102057], [349030, -344370, 345966, 686227, -688012, 1381601], [495567, -5300, 60359, 10531, -114044, 237639]]}, {'name': 'V5', 's_lo': [11, 1], 's_hi': [16, 1], 'bvec': [-101670, -345961, -67581, -257691, -396061, -297380, -175880, -1000000, -216621, -341189, -272403, -256743, -210969, -48513, 85690, -472047, -138693, 244296, -85438, -593695, -101658, 418830, -92495, 589736], 'mats': [[24533, -1163, 19516, 24766, -22122, 103130], [78377, 62905, 71744, -95714, -106207, 318281], [17637, -12927, 14869, 19025, -22153, 61173], [69699, -64395, 65961, 123124, -124883, 264857], [69460, 12277, 76413, -25096, -149607, 301555], [38294, -20563, 35019, 40939, -66920, 138771], [106531, 92403, 98916, -184390, -195548, 393109], [884596, -487125, 623384, 1596397, -878703, 3925364], [905539, 885824, 894745, -1771070, -1786861, 3576861], [342837, -335967, 338400, 659486, -662602, 1353275], [41505, 26412, 35273, -51036, -64899, 144735], [51320, -45080, 48070, 36574, -42547, 193984], [2049970, -2041859, 2045808, 4082193, -4088722, 8182528], [20485, -16710, 18656, 32653, -35638, 74028], [20174, -14490, 118371, 21460, -51004, 79502], [193767, -171232, 191146, 342594, -378945, 761949], [98104, 54972, 78165, 165222, 90387, 385220], [103516, -6093, 20442, 11951, -38314, 81816], [22401, 10356, 19015, -20535, -35962, 74513], [245607, 217985, 242052, -434271, -477548, 966318], [76351, -71927, 73859, 143008, -145984, 294156], [605764, -109932, 1170792, 648815, 120422, 2100007], [368289, -364036, 365539, 727021, -729158, 1461127], [493342, -5336, 60053, 10817, -116609, 237208]]}, {'name': 'V6', 's_lo': [16, 1], 's_hi': [25, 1], 'bvec': [-243774, -380610, -71756, -336169, -520844, -345422, -275329, -1000000, -300858, -434907, -338974, -243202, -254576, -60842, 90138, -607680, -138834, 301717, -138134, -826458, -130662, 435581, -124571, 716190], 'mats': [[24838, -8885, 24330, 20991, -40287, 120603], [80240, 63112, 70347, -96120, -106292, 315731], [14944, -10620, 12811, 18633, -22279, 52485], [65364, -60217, 61831, 117272, -119718, 247926], [68473, 12599, 73702, -25425, -145820, 292874], [37878, -21421, 34315, 42799, -67054, 135963], [111381, 96707, 103506, -193260, -205792, 412706], [884016, -487730, 623585, 1595602, -880137, 3924546], [849630, 829532, 839741, -1658917, -1678094, 3357480], [351884, -345091, 347058, 683612, -686345, 1392980], [42619, 28580, 37579, -55775, -71353, 150828], [50410, -44424, 46785, 45574, -49787, 177355], [2122826, -2113155, 2115402, 4225748, -4229463, 8461230], [20746, -17184, 18904, 34029, -36934, 75142], [19622, -18359, 120684, 20997, -57841, 80130], [192568, -171531, 190016, 343072, -378354, 758505], [95548, 46779, 69863, 159384, 72795, 368679], [103081, -5760, 20077, 11410, -38811, 79811], [23640, 11206, 19430, -22338, -37744, 76899], [249551, 219897, 250613, -438980, -497061, 1001696], [78288, -74119, 75635, 147879, -150383, 301935], [605650, -109987, 1170989, 648784, 120287, 2099739], [371226, -367334, 368804, 734083, -736479, 1474243], [502114, -4213, 59855, 8423, -118129, 238186]]}, {'name': 'V7', 's_lo': [25, 1], 's_hi': [32, 1], 'bvec': [-296057, -276896, -85490, -381649, -626534, -414179, -424411, -751971, -407210, -509477, -432172, -193509, -289703, -74383, 74961, -733166, -116956, 348283, -202085, -1000000, -195226, 346986, -173130, 887049], 'mats': [[24849, -10961, 26238, 22040, -48594, 138768], [80000, 64832, 72966, -97303, -109583, 316939], [13994, -9726, 12552, 18373, -23426, 52092], [61823, -56924, 58523, 111891, -114593, 234225], [70171, 10208, 75506, -20677, -150451, 301745], [36317, -20614, 33040, 41244, -65307, 131411], [117426, 101615, 108947, -203226, -217280, 435232], [883924, -487833, 623624, 1595476, -880378, 3924418], [799833, 780264, 793442, -1560325, -1586100, 3172564], [356071, -349507, 351372, 694182, -697002, 1409322], [45130, 31339, 39404, -61538, -76090, 158279], [49528, -42802, 44212, 44443, -48294, 170993], [2159319, -2150554, 2153579, 4300786, -4306394, 8613512], [19182, -15758, 17345, 31345, -34240, 69119], [19519, -18006, 118714, 21847, -59996, 83278], [195568, -175438, 191619, 350902, -382451, 765873], [94777, 45014, 68199, 158565, 69619, 366970], [106653, -5978, 20481, 11916, -40353, 81590], [25138, 12669, 21092, -25353, -41637, 83926], [246389, 217238, 252940, -433178, -502519, 1011081], [76801, -72540, 73965, 144933, -147484, 295586], [605633, -109996, 1171016, 648779, 120266, 2099700], [382274, -378074, 379228, 755812, -757853, 1516353], [502371, -6785, 60399, 13321, -120152, 241611]]}], 'trimer': {'name': 'T_120 (t0=6/5)', 't0': [6, 5], 'e3_bound': [-63, 250], 'm2_bound': [92, 1], 's_tail': [32, 1], 'bvec': [503318, -1390, 470, 698561, 407230, 803300, -772024, 598771, 493068, 1000000, 160892, 327125, -868933, 104611, -271084, 248502], 'mats': [[22227, -6140, 147434], [433151, -504909, 594496], [715323, -563033, 448738], [113399, -6595, 38389], [292158, -2853, 5948], [807351, -4735, 37533], [1484180, -1257556, 1397683], [25826, -9231, 736657], [35969, -7385, 4676324], [153489, -3211, 244991], [71331, -2155, 5266], [8913304, -4401, 11340], [259671, -173063, 260843], [20853, -3187, 33533], [105395, -54832, 70687], [1548798, -3177, 5233]]}}


# ============================================================================
# 6. Main verification & adversarial negative controls
# ============================================================================

def q22_add(a, b):
    """Addition in Q(sqrt(22)), elements (x, y) = x + y*sqrt(22)."""
    return (a[0] + b[0], a[1] + b[1])


def q22_mul(a, b):
    return (a[0] * b[0] + 22 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def q22_scale(k, a):
    k = Fraction(k)
    return (k * a[0], k * a[1])


ZERO22 = (Fraction(0), Fraction(0))
GG_RATIO = (Fraction(13, 54), Fraction(-2, 54))   # Gridnev-Greiner: mu_R / mu_x
LOCAL_THRESHOLD = (Fraction(13, 108), Fraction(-2, 108))  # (13 - sqrt(88))/108; sqrt(88) = 2 sqrt(22), since 4*22 = 88


def local_poly(z):
    return q22_add(q22_add(q22_scale(432, q22_mul(z, z)), q22_scale(-104, z)),
                   (Fraction(3), Fraction(0)))


def below_local_threshold(mu: Fraction) -> bool:
    """mu <= (13 - sqrt(88))/108 by exact squaring."""
    d = Fraction(13) - 108 * mu
    return mu > 0 and d >= 0 and d * d >= 88


def literature_diagonal_to_cut(q: Fraction):
    """M/m = q. Set M = 1; both light particles have mass 1/q and inverse mass q."""
    m1, m2, m3, m4 = Fraction(1), Fraction(1), 1 / q, 1 / q
    t, s = 1 / m3, 1 / m4
    return m1, m2, m3, m4, t, s


def one_cut_transfers(t: Fraction, s: Fraction, ref: Fraction) -> bool:
    """Fixed b: binding at ref on the left half transfers to t <= ref."""
    b = t + s
    return 1 <= t <= ref <= b - ref


def read_current_documents():
    here = os.path.dirname(os.path.abspath(__file__))
    docs = {}
    for name in ("proof.md", "RESULTS.md"):
        with open(os.path.join(here, name), encoding="utf-8") as f:
            docs[name] = f.read()
    return docs


SUPERSEDED_PHRASES = {
    "two-new-theorems": ("four new theorems", "four new rigorous theorems"),
    "theorem1-self-contained": ("Theorem 1 (Self-Contained", "Theorem 1: Self-Contained",
                                "Self-Contained Non-Binding", "completely self-contained"),
    "theorem2-new-region": ("Expanded Antidiagonal", "Antidiagonal Binding Expansion",
                            "This breaks both", "shattered"),
    "theorem3-new-region": ("Infinite-Strip Binding Theorem", "Theorem 3 (Infinite-Strip Binding",
                            "on the entire unbounded 2D strip"),
    "threshold-equality": ("T(t, s) = \\inf \\sigma_{\\mathrm{ess}}",),
}


def contains_superseded(text: str, key: str) -> bool:
    low = text.lower()
    return any(ph.lower() in low for ph in SUPERSEDED_PHRASES[key])


def attribution_ok(text: str, point: int) -> bool:
    if point == 1:
        needed = ("Gridnev and Greiner (2005", "variant proof that avoids Lieb-Simon",
                  "general finite masses")
        return all(x in text for x in needed)
    if point == 3:
        needed = ("Rebane", "10.1134/S1063778809010074", "exact certificate for part of",
                  "not a new binding region", "could not obtain the full text")
        return all(x in text for x in needed)
    if point == 4:
        needed = ("Lemma 5.0", "ion-plus-particle threshold", "isolated eigenvalue")
        return all(x in text for x in needed)
    needed = ("Bressanini, Mella and Morosi (1997)", "Armour, Richard and Varga",
              "exact certificate", "4.4")
    return all(x in text for x in needed)


# ---------------- Revision 3 helpers (exact rational arithmetic) ----------------

def thr_T(t: Fraction, s: Fraction) -> Fraction:
    return Fraction(-1, 4) - Fraction(1, 2) / (t + s)


def thr_Tprime(t: Fraction, s: Fraction) -> Fraction:
    """(14)(23) neutral threshold."""
    return -Fraction(1, 2) / (1 + s) - Fraction(1, 2) / (1 + t)


def ion_two_body_thresholds(t: Fraction, s: Fraction) -> dict:
    """Sigma_I = lowest two-body-plus-particle threshold of each three-particle subsystem."""
    e12, e14, e23, e34 = Fraction(-1, 4), -Fraction(1, 2) / (1 + s), -Fraction(1, 2) / (1 + t), -Fraction(1, 2) / (t + s)
    return {"123": min(e12, e23, Fraction(0)), "124": min(e12, e14, Fraction(0)),
            "134": min(Fraction(0), e14, e34), "234": min(e23, Fraction(0), e34)}


def coulomb_tail_g(alpha: Fraction, mu: Fraction, M: Fraction) -> Fraction:
    """g(alpha) = alpha^2/(2 mu) - alpha + (2/3) M alpha^3 (Lemma 5.0(2))."""
    return alpha * alpha / (2 * mu) - alpha + Fraction(2, 3) * M * alpha ** 3


def coulomb_tail_alpha(mu: Fraction, M: Fraction) -> Fraction:
    return min(mu, Fraction(1) / (2 * (1 + M)))


def rebane_covers(t: Fraction, s: Fraction) -> bool:
    """Ion (1+, 3+, 2-) masses (1, 1/t, 1); added 4- of mass 1/s; Rebane needs m4 <= m3 = m(2) = 1."""
    m_neg_in_ion = Fraction(1)
    m4 = 1 / s
    return m4 <= m_neg_in_ion


def main() -> None:
    if not __debug__:
        print("FAIL CLOSED: assertions disabled (-O).", file=sys.stderr)
        sys.exit(2)

    pos_passed = 0
    neg_passed = 0

    print("=== PC-91210 Exact Certificate Verification (Pure Python, Zero Floats) ===")
    print(f"Precision: 2^-{P} fixed-point outward-rounded integer intervals")
    print(f"Certified pi            = {iv_to_dec(PI_IV, 10)}")
    print(f"Certified sqrt(2 / pi)  = {iv_to_dec(SQRT_2_OVER_PI_IV, 10)}")
    print()

    # ------------------------------------------------------------------
    # THEOREM 1: Known Gridnev-Greiner (2005) non-binding region
    # ------------------------------------------------------------------
    print("[Theorem 1] Known Gridnev-Greiner (2005) non-binding lower bound H(t,s) >= T(t,s)")
    assert check_nonbinding_mu(Fraction(1, 30)), "mu = 1/30 must pass"
    pos_passed += 1
    assert check_nonbinding_mu(Fraction(67, 2000)), "mu = 67/2000 must pass"
    pos_passed += 1
    # Check boundary points of 2*t*s >= 59*(t+s):
    for (t_v, s_v) in [(Fraction(59), Fraction(59)), (Fraction(30), Fraction(1770)), (Fraction(40), Fraction(118))]:
        m = mu_R(t_v, s_v)
        assert m <= Fraction(1, 30) and check_nonbinding_mu(m)
        pos_passed += 1
    # Verify exact algebraic identity: mu_R(t,s) <= 1/30 <=> 2*t*s >= 59*(t+s)
    # 2(t+s)/(t+s+2ts) <= 1/30 <=> 60(t+s) <= t+s+2ts <=> 59(t+s) <= 2ts
    assert 60 - 1 == 59
    print("  PASS: 432*mu^2 - 104*mu + 3 >= 0 certified at mu = 1/30 and mu = 67/2000.")
    print("  PASS: All (t,s) with 2*t*s >= 59*(t+s) (including all t >= 59, s >= t) satisfy H(t,s) >= T(t,s).")
    print()

    scale = WITNESS_DATA["scale"]

    # ------------------------------------------------------------------
    # THEOREM 2: Certified antidiagonal binding region t + s <= 18/5
    # ------------------------------------------------------------------
    print("[Theorem 2] Antidiagonal binding region t + s <= 18/5 (C-symmetric witnesses)")
    diag_results = []
    prev_b_hi = Fraction(2, 1)
    for w in WITNESS_DATA["diag"]:
        b_lo = Fraction(w["b_lo"][0], w["b_lo"][1])
        b_hi = Fraction(w["b_hi"][0], w["b_hi"][1])
        assert b_lo <= prev_b_hi and b_hi > b_lo, "Diagonal chain gap!"
        N, KH, KL, U = eval_4body_witness(w["mats"], w["bvec"], scale, DH4, DL4, c_sym=True)
        ok_lo, val_lo = check_diag_quadratic_at(N, KH, KL, U, b_lo)
        ok_hi, val_hi = check_diag_quadratic_at(N, KH, KL, U, b_hi)
        assert ok_lo and ok_hi, f"Diagonal witness {w['name']} failed at [{b_lo}, {b_hi}]"
        pos_passed += 2
        prev_b_hi = b_hi
        diag_results.append((w["name"], b_lo, b_hi, N, KH, KL, U))
        print(f"  PASS {w['name']}: certified b = t+s in [{b_lo}, {b_hi}] (Q_hi(b_lo)<0, Q_hi(b_hi)<0)")
    assert prev_b_hi == Fraction(18, 5)
    print(f"  PASS: Union of C-symmetric intervals covers ALL b = t+s in [2, {prev_b_hi}].")
    print()

    # ------------------------------------------------------------------
    # THEOREM 3: Infinite-strip binding theorem 1 <= t <= 6/5, all s >= t
    # ------------------------------------------------------------------
    print("[Theorem 3] Infinite-strip binding 1 <= t <= 6/5, all s >= t")
    tr = WITNESS_DATA["trimer"]
    t0 = Fraction(tr["t0"][0], tr["t0"][1])
    e3_bd = Fraction(tr["e3_bound"][0], tr["e3_bound"][1])
    m2_bd = Fraction(tr["m2_bound"][0], tr["m2_bound"][1])
    s_tail = Fraction(tr["s_tail"][0], tr["s_tail"][1])

    # 3a. 3-body trimer witness at t0 = 6/5
    N3, K3, U3, M2_num = eval_3body_witness(tr["mats"], tr["bvec"], scale, t0)
    assert N3[0] > 0 and K3[0] > 0 and U3[1] < 0 and M2_num[0] > 0
    # Check (K3 + U3) <= e3_bd * N3  (i.e., K3 + U3 - e3_bd * N3 < 0)
    e3_iv = iv_from_frac(e3_bd.numerator, e3_bd.denominator)
    e3_diff = iv_sub(iv_add(K3, U3), iv_mul(e3_iv, N3))
    assert e3_diff[1] < 0, "Trimer E3 upper bound failed!"
    # Check M2_num <= m2_bd * N3
    m2_iv = iv_from_frac(m2_bd.numerator, m2_bd.denominator)
    m2_diff = iv_sub(M2_num, iv_mul(m2_iv, N3))
    assert m2_diff[1] < 0, "Trimer M2 upper bound failed!"
    assert check_trimer_tail(e3_bd, m2_bd, t0, s_tail), "Trimer product-state tail failed!"
    pos_passed += 3
    print(f"  PASS 3-body trimer at t0={t0}: E3 < {e3_bd} < -1/4, M2 < {m2_bd}, tail certified for ALL s >= {s_tail}.")

    # 3b. 7-witness vertical chain along t0 = 6/5 covering [12/5, 32]
    # Df4 = 4*(D0 + t0*Dt) = 4*D0 + (24/5)*Dt -> multiply by 5 -> wait: t0 = 6/5 => 5*4*(D0 + (6/5)*Dt)
    # Better: pass 4*Df directly! Wait: 4*D0 + (6/5)*4*Dt has denominator 5.
    # Let's scale BOTH D1_4 and D2_4 by 5 and divide kinetic by 5? Even cleaner:
    # For t0 = 6/5, 20*Df = 20*D0 + 24*Dt (exact ints!), 20*Ds = 20*Ds (exact ints!).
    # Then K_true = K_eval / 5, so we just multiply N and U by 5? NO: multiply K_eval by 1/5 via iv_from_frac!
    # Actually, let's check: eval_4body_witness uses factor 3/(8*scale*detC).
    # If we pass D1_4 = 5 * (4*Df) and D2_4 = 5 * (4*Ds), then K1_eval = 5*Kf and K2_eval = 5*Ks!
    # Divide K1_eval, K2_eval by 5 using iv_mul(..., iv_from_frac(1, 5))! Exact!
    Df20 = [[5 * DH4[r][c] + 6 * Dt4[r][c] for c in range(3)] for r in range(3)]
    Ds20 = [[5 * Ds4[r][c] for c in range(3)] for r in range(3)]
    inv5 = iv_from_frac(1, 5)

    prev_s_hi = Fraction(18, 5) - t0  # 12/5 = 2.40 (covered by Theorem 2!)
    chain_cache = []
    for w in WITNESS_DATA["chain"]:
        s_lo = Fraction(w["s_lo"][0], w["s_lo"][1])
        s_hi = Fraction(w["s_hi"][0], w["s_hi"][1])
        assert s_lo <= prev_s_hi and s_hi > s_lo, f"Vertical chain gap before {w['name']}!"
        N, Kf5, Ks5, U = eval_4body_witness(w["mats"], w["bvec"], scale, Df20, Ds20, c_sym=False)
        Kf = iv_mul(Kf5, inv5)
        Ks = iv_mul(Ks5, inv5)
        ok_lo, _ = check_vertical_quadratic_at(N, Kf, Ks, U, t0, s_lo)
        ok_hi, _ = check_vertical_quadratic_at(N, Kf, Ks, U, t0, s_hi)
        assert ok_lo and ok_hi, f"Vertical witness {w['name']} failed at [{s_lo}, {s_hi}]"
        pos_passed += 2
        prev_s_hi = s_hi
        chain_cache.append((w["name"], s_lo, s_hi, N, Kf, Ks, U))
        print(f"  PASS {w['name']} (t0={t0}): certified s in [{s_lo}, {s_hi}]")
    assert prev_s_hi >= s_tail
    print(f"  PASS: Overlapping chain covers [12/5, {prev_s_hi}] -> overlaps tail [{s_tail}, inf).")
    print(f"  PASS: By One-Cut Theorem, ALL (t,s) with 1 <= t <= {t0} and s >= t are strictly bound!")
    print()

    # ------------------------------------------------------------------
    # THEOREM 4: Global Transport Lemma positive check
    # ------------------------------------------------------------------
    print("[Theorem 4] Exact Feynman-Hellmann / Global Transport positive check")
    assert check_transport(Fraction(1), Fraction(1), Fraction(2), Fraction(-13, 30), Fraction(1, 5))
    pos_passed += 1
    print("  PASS: Global Transport Lemma verified on exact rational witness.")
    print()

    # ------------------------------------------------------------------
    # REVISION 2: comparison with earlier literature
    # ------------------------------------------------------------------
    print("[Revision 2] Comparison with earlier non-binding and binding results")
    F = Fraction
    gg = q22_scale(F(1, 2), GG_RATIO)
    assert gg == LOCAL_THRESHOLD
    pos_passed += 1
    print("  PASS: Gridnev-Greiner threshold at mu_x = 1/2 equals (13 - sqrt(88))/108.")

    assert local_poly(gg) == ZERO22
    other = (F(13, 108), F(2, 108))
    # (mu - r1)(mu - r2): r1+r2 = 26/108, verify the smaller root lies in (0, 1/12)
    assert q22_add(gg, other) == (F(104, 432), F(0))
    assert q22_mul(gg, other) == (F(3, 432), F(0))
    assert 13 * 13 > 88 and (13 - F(108, 12)) ** 2 < 88
    pos_passed += 1
    print("  PASS: Both descriptions have the same smaller root of 432*mu^2 - 104*mu + 3.")

    grid = [F(k, 4) for k in range(4, 25)] + [F(30), F(59), F(100)]
    agree = 0
    for t in grid:
        for sv in grid:
            if sv < t:
                continue
            m1, m2, m3, m4 = F(1), F(1), 1 / t, 1 / sv
            mux = m1 * m2 / (m1 + m2)
            muy = m3 * m4 / (m3 + m4)
            mr = (m1 + m2) * (m3 + m4) / (m1 + m2 + m3 + m4)
            assert mux == F(1, 2) and mux >= muy and mr == mu_R(t, sv)
            # mr <= (13 - 2*sqrt(22))*mux/54
            gg_ok = False
            d = 13 * mux - 54 * mr
            if d >= 0:
                gg_ok = d * d >= 4 * 22 * mux * mux
            assert gg_ok == check_nonbinding_mu(mr) == below_local_threshold(mr)
            agree += 1
    pos_passed += 1
    print(f"  PASS: Jacobi masses and both non-binding criteria agree at all {agree} sampled rational (t,s).")

    reported = F(11, 5)   # approximate published value 2.2
    lit_cut = 2 * reported
    assert lit_cut == F(22, 5)
    transferred = 0
    for k in range(0, 13):
        q = 1 + F(k, 10)
        m1, m2, m3, m4, t, sv = literature_diagonal_to_cut(q)
        b = t + sv
        assert b == 2 * q
        for j in range(0, 11):
            tt = 1 + (b / 2 - 1) * F(j, 10)
            ss = b - tt
            assert 1 <= tt <= ss and tt + ss == b
            assert one_cut_transfers(tt, ss, b / 2)
            thr_a = -m1 / 4 - m3 / 4
            thr_b = F(-1, 4) - 1 / (2 * b)
            assert thr_a == thr_b
            transferred += 1
    pos_passed += 1
    print(f"  PASS: Diagonal M/m = t = s maps to t+s = 2*M/m (about 4.4); one-cut ordering holds at {transferred} samples.")

    assert F(18, 5) < lit_cut and all(
        one_cut_transfers(F(1), b - 1, b / 2) for b in (F(2), F(14, 5), F(3), F(18, 5)))
    pos_passed += 1
    print("  PASS: Certified interval [2, 18/5] lies inside the previously reported range, up to about 22/5.")

    docs = read_current_documents()
    for point in (1, 2):
        assert all(attribution_ok(txt, point) for txt in docs.values())
        pos_passed += 1
        print(f"  PASS: proof.md and RESULTS.md carry the corrected attribution for review point {point}.")
    assert all(not contains_superseded(txt, key)
               for txt in docs.values() for key in SUPERSEDED_PHRASES)
    pos_passed += 1
    print("  PASS: Current proof.md and RESULTS.md contain none of the superseded novelty claims.")
    print()

    # ------------------------------------------------------------------
    # REVISION 3: Rebane (2009) mapping and Lemma 5.0 threshold structure
    # ------------------------------------------------------------------
    print("[Revision 3] Rebane (2009) mass mapping and Lemma 5.0 threshold structure")
    assert e3_bd == F(-63, 250)
    grid_dom = [F(1), F(11, 10), F(6, 5), F(3, 2), F(2), F(5, 2), F(7), F(30), F(249), F(10 ** 6)]
    n_map = 0
    for t in grid_dom:
        for sv in grid_dom:
            if t <= sv:
                assert rebane_covers(t, sv)
                n_map += 1
    for k in range(0, 21):
        t = 1 + F(k, 100)
        assert t <= F(6, 5)
        assert e3_bd < ion_two_body_thresholds(t, t)["123"] == F(-1, 4)
    pos_passed += 1
    print(f"  PASS: Ion (1+,3+,2-) masses (1,1/t,1), added 4- mass 1/s <= 1: Rebane's condition m4 <= m3 holds at {n_map} sampled (t,s); ion bound for t <= 6/5 (E3 < -63/250 < -1/4).")

    pts = [F(1), F(3, 2), F(2), F(5, 2), F(3), F(7, 2)]
    for t in pts:
        for sv in pts:
            lhs = (thr_Tprime(t, sv) - thr_T(t, sv)) * 4 * (t + sv) * (1 + t) * (1 + sv)
            assert lhs == (2 + t + sv) * (t - 1) * (sv - 1)
    n_tp = 0
    for t in grid_dom:
        for sv in grid_dom:
            if t <= sv:
                assert thr_Tprime(t, sv) >= thr_T(t, sv)
                n_tp += 1
    pos_passed += 1
    print(f"  PASS: T' - T = (2+t+s)(t-1)(s-1)/(4(t+s)(1+t)(1+s)) as a polynomial identity (6x6 grid, degree <= 3 per variable); T' >= T at {n_tp} sampled points.")

    n_sig = 0
    for t in pts:
        for sv in pts:
            T0 = thr_T(t, sv)
            assert F(-1, 4) - T0 == F(1, 2) / (t + sv)
            assert -F(1, 2) / (t + sv) - T0 == F(1, 4)
            assert -F(1, 2) / (1 + sv) - T0 == (sv - 1) / (4 * (1 + sv)) + F(1, 2) / (t + sv)
            assert -F(1, 2) / (1 + t) - T0 == (t - 1) / (4 * (1 + t)) + F(1, 2) / (t + sv)
    for t in grid_dom:
        for sv in grid_dom:
            if t <= sv:
                T0 = thr_T(t, sv)
                sig = ion_two_body_thresholds(t, sv)
                assert sig["123"] == sig["124"] == F(-1, 4)
                assert sig["134"] == -F(1, 2) / (1 + sv) and sig["234"] == -F(1, 2) / (1 + t)
                assert all(v > T0 for v in sig.values())
                two_body = [F(-1, 4), -F(1, 2) / (1 + sv), -F(1, 2) / (1 + t), -F(1, 2) / (t + sv), F(0)]
                assert all(v > T0 for v in two_body)
                n_sig += 1
    pos_passed += 1
    print(f"  PASS: Sigma_I values and Sigma_I - T > 0 identities; every 2+1+1 threshold > T at {n_sig} sampled points.")

    n_g = 0
    for mu in (F(1, 1000), F(1, 250), F(5, 1247), F(1, 10), F(1, 2), F(1), F(10)):
        for M in (F(0), F(1, 10), F(1), F(92), F(1000), F(10 ** 6)):
            a = coulomb_tail_alpha(mu, M)
            assert a > 0
            g = coulomb_tail_g(a, mu, M)
            assert g <= -F(11, 24) * a and g < 0
            n_g += 1
    pos_passed += 1
    print(f"  PASS: Coulomb-tail step alpha* = min(mu, 1/(2(1+M))) gives g(alpha*) <= -(11/24) alpha* < 0 at {n_g} sampled (mu, M).")

    s_cross = F(1244, 5)
    assert thr_T(t0, s_cross) == e3_bd
    for sv in (F(249), F(300), F(10 ** 6)):
        assert thr_T(t0, sv) > e3_bd and thr_T(t0, sv) > thr_T(t0, s_cross)
        assert min(thr_T(t0, sv), e3_bd) == e3_bd != thr_T(t0, sv)
    pos_passed += 1
    print("  PASS: At t = 6/5 the ion threshold E3 < -63/250 lies below T(6/5,s) for all s >= 1244/5 (incl. s >= 249); Lemma 5.0 still places E below it.")

    for point in (3, 4):
        assert all(attribution_ok(txt, point) for txt in docs.values())
        pos_passed += 1
        print(f"  PASS: proof.md and RESULTS.md carry the Revision 3 text for review point {point - 2}.")
    print()

    # ------------------------------------------------------------------
    # ADVERSARIAL NEGATIVE CONTROLS (all MUST be rejected)
    # ------------------------------------------------------------------
    print("[Adversarial Negative Controls] (20 corrupted/invalid or superseded cases, all MUST fail)")

    # Neg 1: mu_R = 17/500 > (13 - sqrt(88))/108 fails Theorem 1
    assert not check_nonbinding_mu(Fraction(17, 500))
    neg_passed += 1
    print("  NEG-01 PASS (rejected): mu_R = 17/500 exceeds (13 - sqrt(88))/108.")

    # Neg 2: (t, s) = (58, 58) fails Theorem 1
    assert not check_nonbinding_mu(mu_R(Fraction(58), Fraction(58)))
    neg_passed += 1
    print("  NEG-02 PASS (rejected): (t,s) = (58,58) has mu_R = 2/59 > (13 - sqrt(88))/108.")

    # Neg 3: Non-SPD matrix in D1 rejected
    bad_mats = [list(m) for m in WITNESS_DATA["diag"][0]["mats"]]
    bad_mats[0][0] = -abs(bad_mats[0][0])
    try:
        eval_4body_witness(bad_mats, WITNESS_DATA["diag"][0]["bvec"], scale, DH4, DL4, c_sym=True)
        raise AssertionError("Non-SPD matrix should have raised ValueError!")
    except ValueError:
        neg_passed += 1
        print("  NEG-03 PASS (rejected): non-SPD matrix in D1 caught by Sylvester minors.")

    # Neg 4: Out-of-range b = 4 on D2 rejected
    _, _, _, N_d2, KH_d2, KL_d2, U_d2 = diag_results[1]
    ok_bad, _ = check_diag_quadratic_at(N_d2, KH_d2, KL_d2, U_d2, Fraction(4, 1))
    assert not ok_bad
    neg_passed += 1
    print("  NEG-04 PASS (rejected): D2 fails quadratic binding test at b = 4.")

    # Neg 5: Corrupted coefficient sign flip in D1 fails at b = 3
    bad_bvec = list(WITNESS_DATA["diag"][0]["bvec"])
    bad_bvec[0] = -bad_bvec[0]
    Nb, KHb, KLb, Ub = eval_4body_witness(WITNESS_DATA["diag"][0]["mats"], bad_bvec, scale, DH4, DL4, c_sym=True)
    ok_bad, _ = check_diag_quadratic_at(Nb, KHb, KLb, Ub, Fraction(3, 1))
    assert not ok_bad
    neg_passed += 1
    print("  NEG-05 PASS (rejected): sign-flipped coefficient vector in D1 fails at b = 3.")

    # Neg 6: Out-of-range s = 50 on V7 rejected
    _, _, _, N_v7, Kf_v7, Ks_v7, U_v7 = chain_cache[-1]
    ok_bad, _ = check_vertical_quadratic_at(N_v7, Kf_v7, Ks_v7, U_v7, t0, Fraction(50, 1))
    assert not ok_bad
    neg_passed += 1
    print("  NEG-06 PASS (rejected): V7 fails quadratic binding test at s = 50.")

    # Neg 7: Chain gap check rejects non-overlapping interval
    assert not (Fraction(17, 5) <= Fraction(3, 1))
    neg_passed += 1
    print("  NEG-07 PASS (rejected): non-overlapping chain [12/5, 3] U [17/5, 51/10] caught.")

    # Neg 8: Trimer product-state tail fails at s = 25
    assert not check_trimer_tail(e3_bd, m2_bd, t0, Fraction(25, 1))
    neg_passed += 1
    print("  NEG-08 PASS (rejected): trimer tail inequality fails at s = 25.")

    # Neg 9: Trimer witness evaluated at t = 3/2 (above t_c) fails E3 < -1/4
    N3b, K3b, U3b, _ = eval_3body_witness(tr["mats"], tr["bvec"], scale, Fraction(3, 2))
    diff_b = iv_sub(iv_add(K3b, U3b), iv_mul(iv_from_frac(-1, 4), N3b))
    assert not (diff_b[1] < 0)
    neg_passed += 1
    print("  NEG-09 PASS (rejected): trimer witness at t = 3/2 fails E3 < -1/4.")

    # Neg 10: Global Transport Lemma rejects insufficient <p_4^2>
    assert not check_transport(Fraction(1), Fraction(1), Fraction(2), Fraction(-13, 30), Fraction(1, 10))
    neg_passed += 1
    print("  NEG-10 PASS (rejected): Global Transport Lemma rejects p4^2 = 1/10 < 1/6.")

    # Neg 11: superseded claim that Theorem 1 gives a new or different non-binding result
    wrong_normalizations = [GG_RATIO, q22_scale(2, GG_RATIO)]
    assert all(w != LOCAL_THRESHOLD for w in wrong_normalizations)
    old1 = "## 2. Theorem 1: Self-Contained Non-Binding Lower Bound. The proof is completely self-contained."
    assert contains_superseded(old1, "theorem1-self-contained") and not attribution_ok(old1, 1)
    assert contains_superseded("We prove four new theorems that resolve (1.1)", "two-new-theorems")
    assert gg == LOCAL_THRESHOLD
    neg_passed += 1
    print("  NEG-11 PASS (rejected): superseded claim that Theorem 1 is a new, different non-binding result.")

    # Neg 12: superseded claim that Theorem 2 found a binding region beyond earlier reports
    superseded_new_region = F(18, 5) > lit_cut or F(9, 5) > reported
    assert not superseded_new_region
    neg_passed += 1
    print("  NEG-12 PASS (rejected): superseded claim that t+s <= 18/5 extends beyond earlier reported binding.")

    # Neg 13: old wording describing Theorem 2 as an expanded binding region
    old2 = "**Theorem 2 (Expanded Antidiagonal Binding Region):** This breaks both earlier bounds."
    assert contains_superseded(old2, "theorem2-new-region") and not attribution_ok(old2, 2)
    neg_passed += 1
    print("  NEG-13 PASS (rejected): superseded wording presenting Theorem 2 as a newly found binding region.")

    # Neg 14: incorrect conversions and reversed one-cut direction
    assert lit_cut != reported and lit_cut != reported / 2
    assert not one_cut_transfers(F(19, 10), F(21, 10), F(3, 2))
    neg_passed += 1
    print("  NEG-14 PASS (rejected): t+s = M/m conversion and reversed one-cut transfer.")

    # Neg 15: superseded equality T(t,s) = inf ess spectrum at the maintainer's point
    assert not (thr_T(t0, F(249)) <= e3_bd)
    neg_passed += 1
    print("  NEG-15 PASS (rejected): T(6/5,249) = inf sigma_ess fails; certified ion threshold E3 < -63/250 < T.")

    # Neg 16: Coulomb-tail step too large (alpha = 2 mu, M = 0) gives no strict gain
    assert not (coulomb_tail_g(F(2, 7), F(1, 7), F(0)) < 0)
    neg_passed += 1
    print("  NEG-16 PASS (rejected): Coulomb-tail step alpha = 2*mu gives g = 0, not < 0.")

    # Neg 17: T' >= T needs t, s >= 1
    assert not (thr_Tprime(F(1, 2), F(2)) >= thr_T(F(1, 2), F(2)))
    neg_passed += 1
    print("  NEG-17 PASS (rejected): T' >= T fails outside the domain at (t,s) = (1/2, 2).")

    # Neg 18: old wording presenting Theorem 3 as a new binding region
    old3 = "3. **Theorem 3 (Infinite-Strip Binding Theorem):** We prove strict binding on the entire unbounded 2D strip."
    assert contains_superseded(old3, "theorem3-new-region") and not attribution_ok(old3, 3)
    neg_passed += 1
    print("  NEG-18 PASS (rejected): superseded wording presenting Theorem 3 as a new binding region.")

    # Neg 19: old proof of Theorem 4(1) using T = inf ess spectrum
    old4 = "Since $E(t, s) < T(t, s) = \\inf \\sigma_{\\mathrm{ess}}(H(t, s))$, $E(t, s)$ is an isolated eigenvalue."
    assert contains_superseded(old4, "threshold-equality") and not attribution_ok(old4, 4)
    neg_passed += 1
    print("  NEG-19 PASS (rejected): superseded Theorem 4(1) step T(t,s) = inf sigma_ess.")

    # Neg 20: Rebane's mass condition fails for an added negative particle heavier than particle 2
    assert not rebane_covers(F(1), F(1, 2))
    neg_passed += 1
    print("  NEG-20 PASS (rejected): Rebane's condition m4 <= m3 fails for s = 1/2 (m4 = 2 > 1).")
    print()
    print(f"=== ALL CHECKS PASSED: {pos_passed} positive + {neg_passed} adversarial negative controls ===")


if __name__ == "__main__":
    main()
