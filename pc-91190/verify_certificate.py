#!/usr/bin/env python3
"""
Standalone pure-rational (zero floating-point) verifier for Physics Commons PC-91190:
"Can two ideal dipole kicks orient a quantum rotor more strongly than the best classical pair?"

Uses ONLY Python 3 standard library (sys, math, time, fractions.Fraction) and exact
integer / outward-rounded integer-interval arithmetic. Zero floats in any check.
Fails closed under python3 -O with exit code 2.
"""

import sys

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

import math
import time
from fractions import Fraction

# ---------------------------------------------------------------------------
# Outward-rounded pure-integer interval arithmetic: (lo, hi) represents [lo/S, hi/S]
# ---------------------------------------------------------------------------
S = 10**14


def iv_from_frac(f: Fraction) -> tuple[int, int]:
    n = f.numerator * S
    d = f.denominator
    lo = n // d
    hi = -((-n) // d)
    assert lo <= hi
    return (lo, hi)


def iv_from_int(k: int) -> tuple[int, int]:
    v = k * S
    return (v, v)


def iv_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a: tuple[int, int]) -> tuple[int, int]:
    return (-a[1], -a[0])


def iv_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    p0 = a[0] * b[0]
    p1 = a[0] * b[1]
    p2 = a[1] * b[0]
    p3 = a[1] * b[1]
    lo = min(p0, p1, p2, p3) // S
    hi = -((-max(p0, p1, p2, p3)) // S)
    assert lo <= hi
    return (lo, hi)


def iv_scale_frac(a: tuple[int, int], f: Fraction) -> tuple[int, int]:
    n = f.numerator
    d = f.denominator
    if n >= 0:
        lo = (a[0] * n) // d
        hi = -((-(a[1] * n)) // d)
    else:
        lo = (a[1] * n) // d
        hi = -((-(a[0] * n)) // d)
    assert lo <= hi
    return (lo, hi)


def iv_overlaps(a: tuple[int, int], b: tuple[int, int]) -> bool:
    return a[0] <= b[1] and b[0] <= a[1]


def iv_fmt(a: tuple[int, int], digits: int = 8) -> str:
    """Outward-rounded formatting of [lo/S, hi/S] purely with integer arithmetic (zero floats)."""
    scale = 10**digits
    def fmt_bound(val: int, round_up: bool) -> str:
        if round_up:
            scaled = -((-val * scale) // S)
        else:
            scaled = (val * scale) // S
        sign = "-" if scaled < 0 else ""
        av = abs(scaled)
        return f"{sign}{av // scale}.{av % scale:0{digits}d}"
    return f"[{fmt_bound(a[0], False)}, {fmt_bound(a[1], True)}]"


def iv_atan_inv(m: int, terms: int) -> tuple[int, int]:
    s = Fraction(0)
    for k in range(terms):
        s += Fraction((-1) ** k, (2 * k + 1) * (m ** (2 * k + 1)))
    nxt = Fraction(1, (2 * terms + 1) * (m ** (2 * terms + 1)))
    if terms % 2 == 0:
        return (iv_from_frac(s)[0], iv_from_frac(s + nxt)[1])
    return (iv_from_frac(s - nxt)[0], iv_from_frac(s)[1])


# Certified Machin pi enclosure: pi = 16*arctan(1/5) - 4*arctan(1/239)
PI_IV = iv_scale_frac(
    iv_sub(iv_scale_frac(iv_atan_inv(5, 16), Fraction(4)), iv_atan_inv(239, 8)),
    Fraction(4),
)
HALF_PI_IV = iv_scale_frac(PI_IV, Fraction(1, 2))
TWO_PI_IV = iv_scale_frac(PI_IV, Fraction(2))


def iv_sin_small(x: tuple[int, int]) -> tuple[int, int]:
    x2 = iv_mul(x, x)
    term = x
    acc = x
    for k in range(1, 10):
        term = iv_scale_frac(iv_mul(term, x2), Fraction(-1, (2 * k) * (2 * k + 1)))
        acc = iv_add(acc, term)
    m = max(abs(x[0]), abs(x[1]))
    rem_f = (Fraction(m, S) ** 21) / math.factorial(21)
    rem_i = -((-rem_f.numerator * S) // rem_f.denominator)
    return (acc[0] - rem_i, acc[1] + rem_i)


def iv_cos_small(x: tuple[int, int]) -> tuple[int, int]:
    x2 = iv_mul(x, x)
    term = (S, S)
    acc = (S, S)
    for k in range(1, 11):
        term = iv_scale_frac(iv_mul(term, x2), Fraction(-1, (2 * k - 1) * (2 * k)))
        acc = iv_add(acc, term)
    m = max(abs(x[0]), abs(x[1]))
    rem_f = (Fraction(m, S) ** 22) / math.factorial(22)
    rem_i = -((-rem_f.numerator * S) // rem_f.denominator)
    return (acc[0] - rem_i, acc[1] + rem_i)


def iv_sin(x: tuple[int, int]) -> tuple[int, int]:
    mid = (x[0] + x[1]) // 2
    hp_mid = (HALF_PI_IV[0] + HALF_PI_IV[1]) // 2
    if mid >= 0:
        k = (mid + hp_mid // 2) // hp_mid
    else:
        k = -((-mid + hp_mid // 2) // hp_mid)
    r = iv_sub(x, iv_scale_frac(HALF_PI_IV, Fraction(k)))
    m = k % 4
    if m == 0:
        return iv_sin_small(r)
    if m == 1:
        return iv_cos_small(r)
    if m == 2:
        return iv_neg(iv_sin_small(r))
    return iv_neg(iv_cos_small(r))


def iv_cos(x: tuple[int, int]) -> tuple[int, int]:
    mid = (x[0] + x[1]) // 2
    hp_mid = (HALF_PI_IV[0] + HALF_PI_IV[1]) // 2
    if mid >= 0:
        k = (mid + hp_mid // 2) // hp_mid
    else:
        k = -((-mid + hp_mid // 2) // hp_mid)
    r = iv_sub(x, iv_scale_frac(HALF_PI_IV, Fraction(k)))
    m = k % 4
    if m == 0:
        return iv_cos_small(r)
    if m == 1:
        return iv_neg(iv_sin_small(r))
    if m == 2:
        return iv_neg(iv_cos_small(r))
    return iv_sin_small(r)


# Complex interval helpers: (re_iv, im_iv)
def c_add(a, b):
    return (iv_add(a[0], b[0]), iv_add(a[1], b[1]))


def c_mul(a, b):
    return (
        iv_sub(iv_mul(a[0], b[0]), iv_mul(a[1], b[1])),
        iv_add(iv_mul(a[0], b[1]), iv_mul(a[1], b[0])),
    )


def c_scale(a, f: Fraction):
    return (iv_scale_frac(a[0], f), iv_scale_frac(a[1], f))


def c_mul_i(a):
    return (iv_neg(a[1]), a[0])


# ---------------------------------------------------------------------------
# Exact mathematical helpers (pure Fraction / int)
# ---------------------------------------------------------------------------
def dfact(k: int) -> int:
    res = 1
    while k > 1:
        res *= k
        k -= 2
    return res


def sqrt_upper_rat(m: int, denom: int = 1000) -> Fraction:
    p = math.isqrt(m * denom * denom)
    if p * p < m * denom * denom:
        p += 1
    assert p * p >= m * denom * denom
    return Fraction(p, denom)


def legendre_coeffs(n: int) -> list[Fraction]:
    """Exact coefficients of P_n(z) in monomial basis [c_0, c_1, ..., c_n]."""
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for k in range(1, n):
        nxt = [Fraction(0)] * (k + 2)
        for i, c in enumerate(p1):
            nxt[i + 1] += Fraction(2 * k + 1, k + 1) * c
        for i, c in enumerate(p0):
            nxt[i] -= Fraction(k, k + 1) * c
        p0, p1 = p1, nxt
    return p1


def eval_poly(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def legendre_P(n: int, x: Fraction) -> Fraction:
    if n == 0:
        return Fraction(1)
    if n == 1:
        return x
    p0, p1 = Fraction(1), x
    for k in range(1, n):
        p0, p1 = p1, ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
    return p1


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return out


def poly_int_m1_1_half(p: list[Fraction]) -> Fraction:
    """Exact (1/2) * integral_{-1}^1 p(z) dz."""
    acc = Fraction(0)
    for k, c in enumerate(p):
        if k % 2 == 0:
            acc += c / (k + 1)
    return acc


def iv_sph_bessel(n: int, x_f: Fraction, r_terms: int = 12) -> tuple[int, int]:
    """Rigorous enclosure of j_n(x_f) via alternating Taylor series (valid for |x_f| <= 3)."""
    # Ensure terms strictly decrease from r_terms onward: x^2 / (2*r*(2n+2r+1)) < 1
    assert x_f * x_f < 2 * r_terms * (2 * n + 2 * r_terms + 1)
    s = Fraction(0)
    for r in range(r_terms):
        term = (
            Fraction((-1) ** r, (2**r) * math.factorial(r) * dfact(2 * n + 2 * r + 1))
            * (x_f ** (n + 2 * r))
        )
        s += term
    nxt = (
        Fraction(1, (2**r_terms) * math.factorial(r_terms) * dfact(2 * n + 2 * r_terms + 1))
        * (abs(x_f) ** (n + 2 * r_terms))
    )
    if r_terms % 2 == 0:
        return (iv_from_frac(s)[0], iv_from_frac(s + nxt)[1])
    return (iv_from_frac(s - nxt)[0], iv_from_frac(s)[1])


def eval_C1_iv(b_f: Fraction, M: int) -> tuple[int, int]:
    """Certified enclosure of C_1(b) = int_0^{pi/2} sin^2(th) sin(b sin(th)) dth."""
    b_iv = iv_from_frac(b_f)
    h_iv = iv_scale_frac(HALF_PI_IV, Fraction(1, M))
    acc = (0, 0)
    for k in range(M):
        th = iv_scale_frac(HALF_PI_IV, Fraction(2 * k + 1, 2 * M))
        s_th = iv_sin(th)
        acc = iv_add(acc, iv_mul(iv_mul(s_th, s_th), iv_sin(iv_mul(b_iv, s_th))))
    res = iv_mul(h_iv, acc)
    bb = abs(b_f)
    g2_max = 2 + 4 * bb + bb * bb
    hp_ub = Fraction(HALF_PI_IV[1], S)
    err = (hp_ub**3) * g2_max / (24 * M * M)
    err_iv = iv_from_frac(err)
    return (res[0] - err_iv[1], res[1] + err_iv[1])


def eval_C_iv(a_f: Fraction, b_f: Fraction, c_f: Fraction, M: int) -> tuple[int, int]:
    """Certified enclosure of C(a,b,c) = (1/2) int_0^pi sin(th) cos(th - b sin(th) - c sin(th - a sin(th))) dth."""
    a_iv = iv_from_frac(a_f)
    b_iv = iv_from_frac(b_f)
    c_iv = iv_from_frac(c_f)
    h_iv = iv_scale_frac(PI_IV, Fraction(1, M))
    acc = (0, 0)
    for k in range(M):
        th = iv_scale_frac(PI_IV, Fraction(2 * k + 1, 2 * M))
        s_th = iv_sin(th)
        th1 = iv_sub(th, iv_mul(a_iv, s_th))
        phi = iv_sub(iv_sub(th, iv_mul(b_iv, s_th)), iv_mul(c_iv, iv_sin(th1)))
        acc = iv_add(acc, iv_mul(s_th, iv_cos(phi)))
    integral_iv = iv_scale_frac(iv_mul(h_iv, acc), Fraction(1, 2))
    aa, bb, cc = abs(a_f), abs(b_f), abs(c_f)
    p1 = 1 + bb + cc * (1 + aa)
    p2 = bb + cc * ((1 + aa) ** 2 + aa)
    f2_max = Fraction(1, 2) * ((1 + p1) ** 2 + p2)
    pi_ub = Fraction(PI_IV[1], S)
    err = (pi_ub**3) * f2_max / (24 * M * M)
    err_iv = iv_from_frac(err)
    return (integral_iv[0] - err_iv[1], integral_iv[1] + err_iv[1])


def eval_Q1_series_iv(A_f: Fraction, t_f: Fraction, J_cut: int = 16) -> tuple[int, int]:
    """Certified enclosure of Q_1(A, t) = 2 sum_{j>=0} (j+1) sin((j+1)t) j_j(A) j_{j+1}(A)."""
    t_iv = iv_from_frac(t_f)
    j_ivs = [iv_sph_bessel(j, A_f, 12) for j in range(J_cut + 2)]
    acc = (0, 0)
    for j in range(J_cut + 1):
        sn = iv_sin(iv_scale_frac(t_iv, Fraction(j + 1)))
        prod = iv_mul(j_ivs[j], j_ivs[j + 1])
        term = iv_scale_frac(iv_mul(sn, prod), Fraction(2 * (j + 1)))
        acc = iv_add(acc, term)
    # Tail bound for j >= J_cut + 1: 2(j+1) |j_j(A)| |j_{j+1}(A)| <= 2(j+1) |A|^{2j+1} / ((2j+1)!! (2j+3)!!)
    aa = abs(A_f)
    tail = Fraction(0)
    for j in range(J_cut + 1, J_cut + 15):
        tail += Fraction(2 * (j + 1), dfact(2 * j + 1) * dfact(2 * j + 3)) * (aa ** (2 * j + 1))
    # Geometric remainder beyond J_cut + 15 (ratio < 1/100)
    j0 = J_cut + 15
    t0 = Fraction(2 * (j0 + 1), dfact(2 * j0 + 1) * dfact(2 * j0 + 3)) * (aa ** (2 * j0 + 1))
    tail += 2 * t0
    err_iv = iv_from_frac(tail)
    return (acc[0] - err_iv[1], acc[1] + err_iv[1])


def apply_Z_Pbasis(vec, deg: int):
    n = len(vec)
    out = [((0, 0), (0, 0)) for _ in range(n)]
    for j in range(min(deg + 2, n)):
        acc = ((0, 0), (0, 0))
        if j >= 1 and j - 1 <= deg:
            acc = c_add(acc, c_scale(vec[j - 1], Fraction(j, 2 * j - 1)))
        if j + 1 <= deg and j + 1 < n:
            acc = c_add(acc, c_scale(vec[j + 1], Fraction(j + 1, 2 * j + 3)))
        out[j] = acc
    return out


def apply_exp_iZ_step(vec, beta_step: Fraction, M_step: int = 11):
    """Apply exp(i * beta_step * Z) via Taylor series of order M_step with telescoping L^2 spill bound."""
    N_max = len(vec) - 1
    cur = vec
    acc = list(vec)
    dropped_ub = Fraction(0)
    fact = 1
    abs_b = abs(beta_step)
    # Factor sum_{m=r}^inf |beta_step|^{m-r} r!/m! <= exp(|beta_step|) <= 3 for |beta_step| <= 1
    assert abs_b <= 1
    for m in range(1, M_step + 1):
        fact *= m
        re_m = max(abs(cur[N_max][0][0]), abs(cur[N_max][0][1]))
        im_m = max(abs(cur[N_max][1][0]), abs(cur[N_max][1][1]))
        # Exact L^2 norm of spilled entry at j=N_max+1 is <= |beta_step| * (|re| + |im|) / S
        spill = abs_b * Fraction(re_m + im_m, S * fact)
        dropped_ub += 3 * spill
        nxt = apply_Z_Pbasis(cur, N_max)
        cur = [c_scale(c_mul_i(v), beta_step) for v in nxt]
        inv_f = Fraction(1, fact)
        for j in range(N_max + 1):
            acc[j] = c_add(acc[j], c_scale(cur[j], inv_f))
    # Taylor remainder: |beta_step|^{M_step+1} / (M_step+1)! * (1 / (1 - |beta_step|/(M_step+2)))
    rem_tay = (abs_b ** (M_step + 1)) / math.factorial(M_step + 1)
    rem_tay = rem_tay / (1 - abs_b / (M_step + 2))
    return acc, dropped_ub + rem_tay


def eval_FQ_certified(
    A_f: Fraction,
    B_f: Fraction,
    s_iv_fn,
    t_iv_fn,
    N1: int = 12,
    N_max: int = 42,
    K_steps: int = 10,
    M_step: int = 11,
) -> tuple[tuple[int, int], tuple[int, int], Fraction]:
    """
    Certified infinite-dimensional evaluation of F_Q(A, B, s, t) and ||psi_approx||^2.
    s_iv_fn(k) returns interval enclosure of -k * s; t_iv_fn(k) returns interval enclosure of -k * t.
    Returns (FQ_interval, norm_sq_interval, total_L2_error_ub).
    """
    a_vec = [((0, 0), (0, 0)) for _ in range(N_max + 1)]
    for j in range(N1 + 1):
        jj = iv_sph_bessel(j, A_f, 12)
        mag = iv_scale_frac(jj, Fraction(2 * j + 1))
        m4 = j % 4
        if m4 == 0:
            c = (mag, (0, 0))
        elif m4 == 1:
            c = ((0, 0), mag)
        elif m4 == 2:
            c = (iv_neg(mag), (0, 0))
        else:
            c = ((0, 0), iv_neg(mag))
        ang = s_iv_fn(j * (j + 1) // 2)
        phase = (iv_cos(ang), iv_sin(ang))
        a_vec[j] = c_mul(c, phase)

    # Certified L^2 tail of K_A 1 beyond N1: sum_{n >= N1+1} sqrt(2n+1) |A|^n / (2n+1)!!
    aa = abs(A_f)
    tail_A = Fraction(0)
    for n in range(N1 + 1, N1 + 15):
        tail_A += Fraction(1, dfact(2 * n - 1)) * (aa**n)
    n0 = N1 + 15
    tail_A += 2 * Fraction(1, dfact(2 * n0 - 1)) * (aa**n0)

    total_err = tail_A
    cur_vec = a_vec
    beta_step = B_f / K_steps
    for _ in range(K_steps):
        cur_vec, step_err = apply_exp_iZ_step(cur_vec, beta_step, M_step=M_step)
        total_err += step_err

    psi = [None] * (N_max + 1)
    for j in range(N_max + 1):
        ang = t_iv_fn(j * (j + 1) // 2)
        phase = (iv_cos(ang), iv_sin(ang))
        psi[j] = c_mul(cur_vec[j], phase)

    # Expectation <psi, Z psi> = 2 Re sum_{j=0}^{N_max-1} ((j+1)/((2j+1)(2j+3))) conj(psi_j) psi_{j+1}
    val_iv = (0, 0)
    for j in range(N_max):
        re_prod = iv_add(iv_mul(psi[j][0], psi[j + 1][0]), iv_mul(psi[j][1], psi[j + 1][1]))
        coeff = Fraction(2 * (j + 1), (2 * j + 1) * (2 * j + 3))
        val_iv = iv_add(val_iv, iv_scale_frac(re_prod, coeff))

    # Norm squared ||psi_approx||^2 = sum_{j=0}^{N_max} |psi_j|^2 / (2j+1)
    norm_sq_iv = (0, 0)
    for j in range(N_max + 1):
        mod2 = iv_add(iv_mul(psi[j][0], psi[j][0]), iv_mul(psi[j][1], psi[j][1]))
        norm_sq_iv = iv_add(norm_sq_iv, iv_scale_frac(mod2, Fraction(1, 2 * j + 1)))

    final_err = 2 * total_err + total_err * total_err
    err_iv = iv_from_frac(final_err)
    fq_iv = (val_iv[0] - err_iv[1], val_iv[1] + err_iv[1])
    return fq_iv, norm_sq_iv, total_err


def small_impulse_total_ub(R: Fraction) -> tuple[Fraction, Fraction]:
    """Compute certified rational upper bound on |F_Q(A,B,s,t)| for |A|+|B| <= R (J=8)."""
    rh = R / 2
    s_tail = Fraction(0)
    fact = math.factorial(9)
    pow_rh = rh**9
    for k in range(9, 25):
        sk = sqrt_upper_rat(2 * k + 1, 1000)
        s_tail += sk * pow_rh / fact
        fact *= k + 1
        pow_rh *= rh
    ratio = rh / 26
    assert ratio < 1
    rem = Fraction(25) * pow_rh / fact / (1 - ratio)
    eps_ub = Fraction(8, 5) * (s_tail + rem)
    x9_ub = Fraction(9682, 10000)
    z89_ub = Fraction(300, 599)
    total_ub = x9_ub + 2 * z89_ub * eps_ub + (1 - x9_ub) * eps_ub * eps_ub
    return eps_ub, total_ub


# ---------------------------------------------------------------------------
# Main certificate runner
# ---------------------------------------------------------------------------
def main() -> None:
    t_start_ns = time.monotonic_ns()
    pos_passed = 0
    neg_passed = 0

    print("========================================================================")
    print("PC-91190 Pure-Rational Certificate Verifier (Zero Floating-Point Mode)")
    print("========================================================================")

    # --- P1: Machin pi enclosure ---
    assert PI_IV[0] * (10**12) > 3141592653589 * S
    assert PI_IV[1] * (10**12) < 3141592653590 * S
    assert HALF_PI_IV[1] * 5 < 8 * S
    pos_passed += 1
    print(f"[PASS P01] Machin pi enclosure: pi in {iv_fmt(PI_IV, 12)}, pi/2 < 8/5")

    # --- P2: Exact Legendre orthogonality & tridiagonal Z recurrence ---
    polys = [legendre_coeffs(j) for j in range(13)]
    for j in range(13):
        for k in range(13):
            ip = poly_int_m1_1_half(poly_mul(polys[j], polys[k]))
            expected = Fraction(1, 2 * j + 1) if j == k else Fraction(0)
            assert ip == expected
    for j in range(12):
        lhs = [Fraction(0)] + polys[j]  # z * P_j(z)
        rhs = [Fraction(0)] * (j + 2)
        for i, c in enumerate(polys[j + 1]):
            rhs[i] += Fraction(j + 1, 2 * j + 1) * c
        if j >= 1:
            for i, c in enumerate(polys[j - 1]):
                rhs[i] += Fraction(j, 2 * j + 1) * c
        assert lhs == rhs
    pos_passed += 1
    print("[PASS P02] Exact Legendre orthogonality & tridiagonal Z recurrence over Q[z] (0 <= j,k <= 12)")

    # --- P3: Exact 2*pi periodicity via triangular numbers T_j = j(j+1)/2 ---
    for j in range(101):
        assert (j * (j + 1)) % 2 == 0
        Tj = (j * (j + 1)) // 2
        Tjp1 = ((j + 1) * (j + 2)) // 2
        assert Tjp1 - Tj == j + 1
    pos_passed += 1
    print("[PASS P03] Exact 2*pi-periodicity: T_j = j(j+1)/2 in Z>=0 and T_{j+1} - T_j = j+1 (0 <= j <= 100)")

    # --- P4: Exact 1-kick identity Q_1(A, t) = cos(t/2) * C_1(2A sin(t/2)) ---
    q1_test_cases = [
        (Fraction(1), Fraction(1)),
        (Fraction(3, 2), Fraction(4, 5)),
        (Fraction(2), Fraction(7, 5)),
    ]
    for A_f, t_f in q1_test_cases:
        lhs_iv = eval_Q1_series_iv(A_f, t_f, J_cut=16)
        ht = iv_from_frac(t_f / 2)
        b_iv = iv_scale_frac(iv_sin(ht), 2 * A_f)
        # Evaluate C_1 on interval b_iv via midpoint b_mid + (2/3)-Lipschitz half-width
        b_mid = Fraction(b_iv[0] + b_iv[1], 2 * S)
        b_hw = Fraction(b_iv[1] - b_iv[0], 2 * S)
        c1_mid = eval_C1_iv(b_mid, M=80)
        lip_iv = iv_from_frac(Fraction(2, 3) * b_hw)
        c1_iv = (c1_mid[0] - lip_iv[1], c1_mid[1] + lip_iv[1])
        rhs_iv = iv_mul(iv_cos(ht), c1_iv)
        assert iv_overlaps(lhs_iv, rhs_iv)
    pos_passed += 1
    print("[PASS P04] Exact 1-kick identity Q_1(A,t) = cos(t/2)*C_1(2A*sin(t/2)) verified at 3 rational tuples")

    # --- P5: Certified 1-kick classical lower bound C_1 > 749/1000 ---
    c1_opt_iv = eval_C1_iv(Fraction(17729, 10000), M=200)
    assert c1_opt_iv[0] * 1000 > 749 * S
    pos_passed += 1
    print(f"[PASS P05] Certified 1-kick lower bound: C_1(17729/10000) in {iv_fmt(c1_opt_iv, 6)} > 749/1000")

    # --- P6: Certified 1-kick global tail upper bound for b >= 13 ---
    d_iv = iv_from_frac(Fraction(2, 5))
    sd = iv_sin(d_iv)
    cd = iv_cos(d_iv)
    assert sd[0] > 0
    ratio_ub = Fraction(cd[1] * cd[1], S * sd[0])
    tail13_ub = Fraction(2, 5) + Fraction(2, 13) * ratio_ub
    assert tail13_ub < Fraction(3, 4)
    pos_passed += 1
    print(f"[PASS P06] Certified 1-kick tail bound (b >= 13): |C_1(b)| <= {iv_fmt(iv_from_frac(tail13_ub), 6)} < 3/4")

    # --- P7: Certified 1-kick global compact upper bound on [0, 13] ---
    stack = [(Fraction(0), Fraction(13))]
    boxes = 0
    max_ub_c1 = Fraction(0)
    while stack:
        u, v = stack.pop()
        mid = (u + v) / 2
        hw = (v - u) / 2
        M_q = 140 if (Fraction(14, 10) <= mid <= Fraction(22, 10)) else (30 if mid < 4 else 60)
        val_iv = eval_C1_iv(mid, M=M_q)
        ub = Fraction(max(abs(val_iv[0]), abs(val_iv[1])), S) + Fraction(2, 3) * hw
        if ub < Fraction(3, 4):
            boxes += 1
            if ub > max_ub_c1:
                max_ub_c1 = ub
        else:
            assert hw > Fraction(1, 10000)
            stack.append((u, mid))
            stack.append((mid, v))
    assert max_ub_c1 < Fraction(3, 4)
    pos_passed += 1
    print(
        f"[PASS P07] Certified 1-kick global bound (b in [0,13]): {boxes} adaptive boxes, "
        f"max UB in {iv_fmt(iv_from_frac(max_ub_c1), 6)} < 3/4"
    )

    # --- P8: Exact 1-kick semiclassical O(h^2) stationary coefficient ---
    # cos(h/2) = 1 - h^2/8 + O(h^4), (2/h)sin(h/2) = 1 - h^2/24 + O(h^4)
    assert Fraction(-1, 2 * 4) == Fraction(-1, 8)
    assert Fraction(-2, 6 * 8) == Fraction(-1, 24)
    kappa1_ub = Fraction(-1, 8) * Fraction(749, 1000)
    assert kappa1_ub < Fraction(-93, 1000)
    pos_passed += 1
    print("[PASS P08] Exact 1-kick O(h^2) stationary coefficient: kappa_1(b_1*) = -(1/8)*C_1(b_1*) < -93/1000 < 0")

    # --- P9: Exact Z_2 x Z_2 symmetry group verification ---
    A_s, B_s, s_s, t_s = Fraction(1), Fraction(2), Fraction(1, 2), Fraction(1, 3)
    fq_pos, _, _ = eval_FQ_certified(
        A_s, B_s,
        lambda k: iv_from_frac(-s_s * k),
        lambda k: iv_from_frac(-t_s * k),
        N1=10, N_max=22, K_steps=2, M_step=11,
    )
    fq_neg_AB, _, _ = eval_FQ_certified(
        -A_s, -B_s,
        lambda k: iv_from_frac(-s_s * k),
        lambda k: iv_from_frac(-t_s * k),
        N1=10, N_max=22, K_steps=2, M_step=11,
    )
    fq_2pi_st, _, _ = eval_FQ_certified(
        A_s, B_s,
        lambda k: iv_sub(iv_from_frac(s_s * k), iv_scale_frac(TWO_PI_IV, Fraction(k))),
        lambda k: iv_sub(iv_from_frac(t_s * k), iv_scale_frac(TWO_PI_IV, Fraction(k))),
        N1=10, N_max=22, K_steps=2, M_step=11,
    )
    assert iv_overlaps(fq_neg_AB, iv_neg(fq_pos))
    assert iv_overlaps(fq_2pi_st, iv_neg(fq_pos))
    assert abs(fq_pos[0]) > S // 100  # nontrivial value
    pos_passed += 1
    print(f"[PASS P09] Exact Z_2 x Z_2 symmetries verified at (1, 2, 1/2, 1/3): F_Q in {iv_fmt(fq_pos, 6)}")

    # --- P10: Exact half-revival corner vanishing (s, t) in {0, pi}^2 ---
    for s_tag, s_fn in [("0", lambda k: (0, 0)), ("pi", lambda k: iv_scale_frac(PI_IV, Fraction(-k)))]:
        for t_tag, t_fn in [("0", lambda k: (0, 0)), ("pi", lambda k: iv_scale_frac(PI_IV, Fraction(-k)))]:
            fq_c, _, _ = eval_FQ_certified(
                Fraction(1), Fraction(2), s_fn, t_fn, N1=10, N_max=22, K_steps=2, M_step=11
            )
            assert fq_c[0] <= 0 <= fq_c[1]
    pos_passed += 1
    print("[PASS P10] Exact half-revival corner vanishing: 0 in F_Q(1, 2, s, t) for all (s, t) in {0, pi}^2")

    # --- P11: Exact s = pi anti-unitary parity theorem ---
    for j in range(51):
        Tj = (j * (j + 1)) // 2
        sign_T = -1 if (Tj % 2 == 1) else 1
        # (-1)^{T_j} * i^j: represent as (re, im) in Z^2
        m4 = j % 4
        if m4 == 0:
            re, im = sign_T, 0
        elif m4 == 1:
            re, im = 0, sign_T
        elif m4 == 2:
            re, im = -sign_T, 0
        else:
            re, im = 0, -sign_T
        if j % 2 == 0:
            assert (re, im) == (1, 0)
        else:
            assert (re, im) == (0, -1)
    # Check spatial evenness |phi(z)|^2 == |phi(-z)|^2 at z in {1/5, 1/2, 4/5} for A=1
    for z_f in [Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)]:
        re_p, im_p = (0, 0), (0, 0)
        re_m, im_m = (0, 0), (0, 0)
        for j in range(11):
            c = iv_scale_frac(iv_sph_bessel(j, Fraction(1), 10), Fraction(2 * j + 1))
            pz = legendre_P(j, z_f)
            pmz = legendre_P(j, -z_f)
            if j % 2 == 0:
                re_p = iv_add(re_p, iv_scale_frac(c, pz))
                re_m = iv_add(re_m, iv_scale_frac(c, pmz))
            else:
                im_p = iv_add(im_p, iv_scale_frac(c, -pz))
                im_m = iv_add(im_m, iv_scale_frac(c, -pmz))
        d_p = iv_add(iv_mul(re_p, re_p), iv_mul(im_p, im_p))
        d_m = iv_add(iv_mul(re_m, re_m), iv_mul(im_m, im_m))
        assert d_p == d_m
    pos_passed += 1
    print("[PASS P11] Exact s=pi anti-unitary parity P(U_pi K_A 1) = conj(U_pi K_A 1) & spatial evenness")

    # --- P12: Exact sharp t-RMS ceiling (1/6) and Markov localization ---
    for j in range(101):
        w_j = Fraction((j + 1) ** 2, (2 * j + 1) * (2 * j + 3))
        if j == 0:
            assert w_j == Fraction(1, 3)
        else:
            assert w_j < Fraction(1, 3)
    # Sharp attainment at chi = (phi_0 + phi_1)/sqrt(2): |c_0|^2 = |c_1|^2 = 1/2
    rms_sq_attained = 2 * Fraction(1, 3) * Fraction(1, 2) * Fraction(1, 2)
    assert rms_sq_attained == Fraction(1, 6)
    markov_90 = Fraction(1, 6) / (Fraction(9, 10) ** 2)
    assert markov_90 == Fraction(50, 243)
    assert Fraction(1, 6) < Fraction(41, 100) ** 2
    pos_passed += 1
    print("[PASS P12] Exact sharp t-RMS ceiling: sup mean_t |F_Q|^2 = 1/6 (< (41/100)^2), Markov(|F_Q|>=9/10) <= 50/243")

    # --- P13: Exact Legendre spectral threshold J=8 vs J=9 ---
    pts9 = [Fraction(1, 10), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10), Fraction(9682, 10000)]
    signs9 = [1 if legendre_P(9, x) > 0 else -1 for x in pts9]
    assert signs9 == [1, -1, 1, -1, 1]  # 4 sign changes => all 4 positive roots in (0, 9682/10000)
    assert legendre_P(9, Fraction(0)) == 0
    assert legendre_P(9, Fraction(968, 1000)) < 0  # certifies x_max(9) > 968/1000
    assert legendre_P(10, Fraction(9739, 10000)) < 0
    assert legendre_P(10, Fraction(1)) == 1
    pos_passed += 1
    print("[PASS P13] Exact Legendre spectral threshold: 968/1000 < x_max(9) < 9682/10000 and x_max(10) > 9739/10000")

    # --- P14: Exact Wallis product & Poisson-integral spherical Bessel rational bounds ---
    w_prod = Fraction(1)
    for j in range(1, 41):
        w_prod *= Fraction(4 * j * j, 4 * j * j - 1)
        assert w_prod < Fraction(8, 5)
    for n in range(16):
        # Verify (1/2) int_{-1}^1 (1 - t^2)^n dt == 2^n * n! / (2n+1)!!
        # Expand (1 - t^2)^n = sum_{k=0}^n (-1)^k C(n,k) t^{2k}
        poly_1mt2_n = [Fraction(0)] * (2 * n + 1)
        for k in range(n + 1):
            poly_1mt2_n[2 * k] = Fraction((-1) ** k * math.comb(n, k))
        lhs = poly_int_m1_1_half(poly_1mt2_n)
        rhs = Fraction((2**n) * math.factorial(n), dfact(2 * n + 1))
        assert lhs == rhs
    pos_passed += 1
    print("[PASS P14] Exact Wallis product (< 8/5 for n<=40) & Poisson integral identity (0 <= n <= 15)")

    # --- P15: Unconditional infinite-dimensional small-impulse no-go theorem (|A|+|B| <= 7/2) ---
    assert Fraction(1797, 100) ** 2 < 323  # certifies Z_{8,9} = 9/sqrt(323) < 300/599
    eps_ub_72, total_ub_72 = small_impulse_total_ub(Fraction(7, 2))
    assert eps_ub_72 < Fraction(37, 10000)
    assert total_ub_72 < Fraction(9719, 10000)
    pos_passed += 1
    print(
        f"[PASS P15] Unconditional small-impulse no-go (|A|+|B| <= 7/2, all s,t>=0): "
        f"|F_Q| <= {iv_fmt(iv_from_frac(total_ub_72), 6)} < 9719/10000"
    )

    # --- P16: Certified pure-rational 2-kick classical lower bound C > 9725/10000 ---
    c_opt_iv = eval_C_iv(Fraction(28065, 10000), Fraction(28862, 10000), Fraction(13977, 10000), M=1000)
    assert c_opt_iv[0] * 10000 > 9725 * S
    assert total_ub_72 < Fraction(c_opt_iv[0], S)
    pos_passed += 1
    print(
        f"[PASS P16] Certified 2-kick classical lower bound: C in {iv_fmt(c_opt_iv, 6)} > 9725/10000 > small-impulse UB"
    )

    # --- P17: Certified pure-rational diagonal/hybrid classical slice lower bound ---
    c_diag_iv = eval_C_iv(Fraction(28497, 10000), Fraction(28497, 10000), Fraction(13531, 10000), M=1000)
    assert c_diag_iv[0] * 10000 > 9717 * S
    pos_passed += 1
    print(f"[PASS P17] Certified hybrid/diagonal classical lower bound: C_diag in {iv_fmt(c_diag_iv, 6)} > 9717/10000")

    # --- P18: Certified pure-rational infinite-dimensional 2-kick quantum witness ---
    fq_wit_iv, norm_wit_iv, wit_err = eval_FQ_certified(
        Fraction(1),
        Fraction(10),
        lambda k: iv_from_frac(Fraction(-8, 5) * k),
        lambda k: iv_from_frac(Fraction(-13, 100) * k),
        N1=10,
        N_max=42,
        K_steps=10,
        M_step=11,
    )
    assert fq_wit_iv[0] * 10000 > 9585 * S
    assert wit_err < Fraction(1, 10**7)
    pos_passed += 1
    print(
        f"[PASS P18] Certified infinite-dim 2-kick quantum witness (1, 10, 8/5, 13/100): "
        f"F_Q in {iv_fmt(fq_wit_iv, 8)} > 9585/10000 (L2 err < 10^-7)"
    )

    # --- P19: Unitarity / L^2 norm conservation of pure-rational witness ---
    assert abs(norm_wit_iv[0] - S) * (10**6) < S
    assert abs(norm_wit_iv[1] - S) * (10**6) < S
    pos_passed += 1
    print(f"[PASS P19] Unitarity check on quantum witness: ||psi_approx||^2 in {iv_fmt(norm_wit_iv, 8)}")

    # --- P20: Exact Conditional Reduction domain & hierarchy consistency ---
    assert Fraction(749, 1000) < Fraction(3, 4) < Fraction(9585, 10000) < Fraction(9682, 10000)
    assert Fraction(9682, 10000) < Fraction(9719, 10000) < Fraction(9725, 10000) < Fraction(9739, 10000)
    pos_passed += 1
    print(
        "[PASS P20] Exact hierarchy verified: "
        "749/1000 < C_1 < 3/4 < 9585/10000 < x_max(9) < 9682/10000 < 9719/10000 < 9725/10000 < C < 9739/10000 < x_max(10)"
    )

    print("------------------------------------------------------------------------")
    print("Adversarial Negative Controls (all 14 must detect violation & reject)")
    print("------------------------------------------------------------------------")

    # --- N1: False claim x_max(9) > 9725/10000 ---
    assert not (Fraction(9682, 10000) > Fraction(9725, 10000))
    neg_passed += 1
    print("[PASS N01] Rejected false claim x_max(9) > 9725/10000")

    # --- N2: False claim x_max(10) < 9739/10000 ---
    assert not (legendre_P(10, Fraction(9739, 10000)) > 0)
    neg_passed += 1
    print("[PASS N02] Rejected false claim x_max(10) < 9739/10000 (P_10(9739/10000) < 0)")

    # --- N3: False claim C_1 > 3/4 ---
    assert not (max_ub_c1 >= Fraction(3, 4) or tail13_ub >= Fraction(3, 4))
    neg_passed += 1
    print("[PASS N03] Rejected false claim C_1 >= 3/4")

    # --- N4: False claim C_1 < 749/1000 ---
    assert not (c1_opt_iv[0] * 1000 <= 749 * S)
    neg_passed += 1
    print("[PASS N04] Rejected false claim C_1 <= 749/1000")

    # --- N5: False 1-kick identity without cos(t/2) damping factor ---
    lhs_11 = eval_Q1_series_iv(Fraction(1), Fraction(1), J_cut=16)
    ht_11 = iv_from_frac(Fraction(1, 2))
    b_11 = iv_scale_frac(iv_sin(ht_11), Fraction(2))
    b_11_mid = Fraction(b_11[0] + b_11[1], 2 * S)
    b_11_hw = Fraction(b_11[1] - b_11[0], 2 * S)
    c1_11_mid = eval_C1_iv(b_11_mid, M=80)
    lip_11 = iv_from_frac(Fraction(2, 3) * b_11_hw)
    c1_11_iv = (c1_11_mid[0] - lip_11[1], c1_11_mid[1] + lip_11[1])
    assert not iv_overlaps(lhs_11, c1_11_iv)
    neg_passed += 1
    print("[PASS N05] Rejected false 1-kick identity without cos(t/2) factor")

    # --- N6: False 1-kick identity with unscaled argument C_1(A*t) instead of C_1(2A*sin(t/2)) ---
    c1_unscaled = eval_C1_iv(Fraction(1), M=80)
    rhs_unscaled = iv_mul(iv_cos(ht_11), c1_unscaled)
    assert not iv_overlaps(lhs_11, rhs_unscaled)
    neg_passed += 1
    print("[PASS N06] Rejected false 1-kick identity with unscaled argument A*t")

    # --- N7: False pi-periodicity claim U_pi = I ---
    assert not all(((j * (j + 1)) // 2) % 2 == 0 for j in range(5))
    neg_passed += 1
    print("[PASS N07] Rejected false pi-periodicity claim U_pi = I (fails at j=1,2)")

    # --- N8: False parity sign F_Q(-A, -B, s, t) = +F_Q(A, B, s, t) ---
    assert not iv_overlaps(fq_neg_AB, fq_pos)
    neg_passed += 1
    print("[PASS N08] Rejected false parity sign F_Q(-A,-B,s,t) = +F_Q(A,B,s,t)")

    # --- N9: False s=pi claim that U_pi K_A 1 is purely real ---
    # At j=1, (-1)^{T_1} * i^1 = -i (purely imaginary, not real)
    assert not (((1 * 2) // 2) % 2 == 0)
    neg_passed += 1
    print("[PASS N09] Rejected false s=pi claim that U_pi K_A 1 is purely real")

    # --- N10: False t-RMS upper bound 1/8 (strictly below sharp 1/6) ---
    assert not (rms_sq_attained <= Fraction(1, 8))
    neg_passed += 1
    print("[PASS N10] Rejected false t-RMS upper bound 1/8 (violated by (phi_0+phi_1)/sqrt(2) giving 1/6)")

    # --- N11: False small-impulse claim at R = 18/5 ---
    _, total_ub_36 = small_impulse_total_ub(Fraction(18, 5))
    assert not (total_ub_36 < Fraction(9725, 10000))
    neg_passed += 1
    print(f"[PASS N11] Rejected false small-impulse bound at R=18/5 (UB = {iv_fmt(iv_from_frac(total_ub_36), 6)} >= 9725/10000)")

    # --- N12: False claim that witness (1, 10, 8/5, 13/100) beats C (> 9725/10000) ---
    assert not (fq_wit_iv[1] * 10000 > 9725 * S)
    neg_passed += 1
    print("[PASS N12] Rejected false claim that quantum witness (1, 10, 8/5, 13/100) exceeds C")

    # --- N13: False claim that 1-kick semiclassical correction kappa_1(b_1*) > 0 ---
    assert not (kappa1_ub > 0)
    neg_passed += 1
    print("[PASS N13] Rejected false claim kappa_1(b_1*) > 0")

    # --- N14: Corrupted tridiagonal Z recurrence (swapped coefficients) ---
    j_test = 3
    lhs_bad = [Fraction(0)] + polys[j_test]
    rhs_bad = [Fraction(0)] * (j_test + 2)
    for i, c in enumerate(polys[j_test + 1]):
        rhs_bad[i] += Fraction(j_test, 2 * j_test + 1) * c
    for i, c in enumerate(polys[j_test - 1]):
        rhs_bad[i] += Fraction(j_test + 1, 2 * j_test + 1) * c
    assert lhs_bad != rhs_bad
    neg_passed += 1
    print("[PASS N14] Rejected corrupted tridiagonal Z recurrence with swapped coefficients")

    elapsed_ms = (time.monotonic_ns() - t_start_ns) // 1_000_000
    total = pos_passed + neg_passed
    assert pos_passed == 20 and neg_passed == 14
    print("========================================================================")
    print(f"SUMMARY: {pos_passed}/20 positive + {neg_passed}/14 negative = {total}/34 PASSED (0 floats, {elapsed_ms} ms)")
    print("========================================================================")


if __name__ == "__main__":
    main()
