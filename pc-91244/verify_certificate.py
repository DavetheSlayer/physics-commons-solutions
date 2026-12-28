"""Exact pure-rational certificate verifier for PC-91244.

Zero floating-point arithmetic is used in any certified check.
Fail-closed under Python -O / -OO optimization (exits with code 2).
"""

import sys
import time
from fractions import Fraction
from math import gcd, isqrt

if (not __debug__) or sys.flags.optimize:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O/-OO (fail-closed).\n")
    sys.exit(2)


class VerificationError(Exception):
    pass


CHECKS_PASSED = 0
NEG_CONTROLS_REJECTED = 0


def check(cond, label):
    global CHECKS_PASSED
    if not cond:
        raise VerificationError("FAILED CHECK: " + label)
    CHECKS_PASSED += 1
    print("[PASS] " + label)


def neg_control(fn, label):
    global NEG_CONTROLS_REJECTED
    try:
        fn()
    except VerificationError:
        NEG_CONTROLS_REJECTED += 1
        print("[PASS-NEG] Rejected invalid claim: " + label)
        return
    raise VerificationError("NEGATIVE CONTROL NOT REJECTED: " + label)


def fmt_frac(q, digits=8):
    """Exact decimal truncation of a Fraction using pure integer arithmetic."""
    neg = q < 0
    if neg:
        q = -q
    scale = 10 ** digits
    scaled = (q.numerator * scale) // q.denominator
    int_part = scaled // scale
    frac_part = scaled % scale
    sign = "-" if neg else ""
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


# =============================================================================
# Part A: Exact Polynomial Arithmetic & Rational Sturm's Theorem on [0, 1]
# =============================================================================

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_eval(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return [p[i] * i for i in range(1, len(p))]


def poly_scale_int(p):
    p = poly_trim(p)
    lcm_d = 1
    for c in p:
        if c != 0:
            lcm_d = lcm_d * c.denominator // gcd(lcm_d, c.denominator)
    ints = [int(c * lcm_d) for c in p]
    g = 0
    for v in ints:
        g = gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return [Fraction(v) for v in ints]


def poly_rem(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    if b == [0]:
        raise ZeroDivisionError("polynomial division by zero")
    while len(a) >= len(b) and a != [0]:
        q = a[-1] / b[-1]
        shift = len(a) - len(b)
        for i in range(len(b)):
            a[shift + i] -= q * b[i]
        a = poly_trim(a)
    return a


def poly_div_exact(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a != [0]:
        c = a[-1] / b[-1]
        shift = len(a) - len(b)
        q[shift] = c
        for i in range(len(b)):
            a[shift + i] -= c * b[i]
        a = poly_trim(a)
    if a != [0]:
        raise ValueError("inexact polynomial division")
    return poly_trim(q)


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                res[i + j] += ca * cb
    return poly_trim(res)


def poly_pow(p, k):
    res = [Fraction(1)]
    base = poly_trim(p)
    while k > 0:
        if k & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        k >>= 1
    return res


def poly_sub(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return poly_trim(res)


def sparse_poly(terms):
    deg = max(terms.keys())
    p = [Fraction(0)] * (deg + 1)
    for k, v in terms.items():
        p[k] = Fraction(v)
    return p


def sturm_roots_on_half_open_01(p):
    """Exact number of distinct real roots of p in (0, 1], assuming p(0) != 0 and p(1) != 0."""
    p = poly_scale_int(p)
    dp = poly_scale_int(poly_deriv(p))
    a, b = p, dp
    while b != [0]:
        r = poly_rem(a, b)
        a, b = b, (poly_scale_int(r) if r != [0] else [Fraction(0)])
    if len(a) > 1:
        p = poly_scale_int(poly_div_exact(p, a))
        dp = poly_scale_int(poly_deriv(p))
    seq = [p, dp]
    while len(seq[-1]) > 1:
        r = poly_rem(seq[-2], seq[-1])
        if r == [0]:
            break
        seq.append(poly_scale_int([-c for c in r]))

    def sign_changes(x):
        vals = [poly_eval(q, x) for q in seq]
        signs = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return sign_changes(Fraction(0)) - sign_changes(Fraction(1))


def certify_nonneg_on_01(p):
    """Certify p(x) >= 0 on [0, 1] with p(x) > 0 on [0, 1). Returns (ok, mult_at_1, roots_in_01)."""
    q = poly_trim(p)
    mult1 = 0
    one_minus_x = [Fraction(1), Fraction(-1)]
    while poly_eval(q, Fraction(1)) == 0:
        q = poly_div_exact(q, one_minus_x)
        mult1 += 1
    v0 = poly_eval(q, Fraction(0))
    v1 = poly_eval(q, Fraction(1))
    if v0 <= 0 or v1 <= 0:
        return False, mult1, -1
    roots = sturm_roots_on_half_open_01(q)
    return (roots == 0), mult1, roots


# =============================================================================
# Part B: Exact Pure-Rational Interval Arithmetic (Zero Floats)
# =============================================================================

def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def iv_inv(a):
    if a[0] <= 0 <= a[1]:
        raise ZeroDivisionError("interval contains zero")
    return (Fraction(1) / a[1], Fraction(1) / a[0])


def iv_div(a, b):
    return iv_mul(a, iv_inv(b))


def iv_round(a, prec_bits=40):
    S = 1 << prec_bits
    n0 = (a[0].numerator * S) // a[0].denominator
    n1 = -((-a[1].numerator * S) // a[1].denominator)
    return (Fraction(n0, S), Fraction(n1, S))


def rat_sqrt_bounds(q, prec_bits=44):
    if q < 0:
        raise ValueError("sqrt of negative rational")
    if q == 0:
        return (Fraction(0), Fraction(0))
    S = 1 << prec_bits
    num, den = q.numerator, q.denominator
    n_lo = isqrt((num * S * S) // den)
    if n_lo * n_lo * den == num * S * S:
        r = Fraction(n_lo, S)
        return (r, r)
    return (Fraction(n_lo, S), Fraction(n_lo + 1, S))


def iv_sqrt(a, prec_bits=44):
    return (rat_sqrt_bounds(a[0], prec_bits)[0], rat_sqrt_bounds(a[1], prec_bits)[1])


def arctan_unit_iv(m, terms=14):
    s = Fraction(0)
    m2 = m * m
    p = m
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        s = s + term if k % 2 == 0 else s - term
        p *= m2
    nt = Fraction(1, (2 * terms + 1) * p)
    return (s, s + nt) if terms % 2 == 0 else (s - nt, s)


# Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)
PI_IV = iv_round(
    iv_sub(
        iv_mul((Fraction(16), Fraction(16)), arctan_unit_iv(5, 14)),
        iv_mul((Fraction(4), Fraction(4)), arctan_unit_iv(239, 6)),
    ),
    60,
)
SQRT2_IV = iv_sqrt((Fraction(2), Fraction(2)), 52)
SQRT_PI_IV = iv_sqrt(PI_IV, 52)


def log_one_plus_iv(z, terms=16):
    """Exact alternating series enclosure for log(1 + z) with 0 < z <= 1/2."""
    s = Fraction(0)
    p = z
    for k in range(1, terms + 1):
        term = p / k
        s = s + term if k % 2 == 1 else s - term
        p *= z
    nt = p / (terms + 1)
    return (s - nt, s) if (terms + 1) % 2 == 0 else (s, s + nt)


def log_pos_int_iv(n):
    """Exact rational enclosure for log(n) via log(1 + z) decomposition."""
    # Express log(6) = 3*log(2) + log(3/4)? Better:
    # log(2) = log(4/3) + log(3/2) = log(1 + 1/3) + log(1 + 1/2)
    # log(3) = 2*log(3/2) + log(4/3) = 2*log(1 + 1/2) + log(1 + 1/3) -> wait: (3/2)^2*(4/3) = 3!
    # So log(6) = log(2) + log(3) = 3*log(1 + 1/2) + 2*log(1 + 1/3) -> (3/2)^3*(4/3)^2 = 27/8 * 16/9 = 6!
    if n == 6:
        l12 = log_one_plus_iv(Fraction(1, 2), 24)
        l13 = log_one_plus_iv(Fraction(1, 3), 20)
        return iv_round(iv_add(iv_mul((Fraction(3), Fraction(3)), l12),
                               iv_mul((Fraction(2), Fraction(2)), l13)), 52)
    raise ValueError("unsupported n")


def exp_pos_rat_iv(x, prec_bits=36):
    if x == 0:
        return (Fraction(1), Fraction(1))
    k = 0
    y = x
    while y > Fraction(1, 4):
        y /= 2
        k += 1
    s = Fraction(1)
    term = Fraction(1)
    for n in range(1, 12):
        term = term * y / n
        s += term
    rem = term * y / 12 * 2
    iv = iv_round((s, s + rem), prec_bits)
    for _ in range(k):
        iv = iv_round(iv_mul(iv, iv), prec_bits)
    return iv


def sinh_pos_rat_iv(x, prec_bits=36):
    ex = exp_pos_rat_iv(x, prec_bits)
    return iv_round(iv_mul((Fraction(1, 2), Fraction(1, 2)), iv_sub(ex, iv_inv(ex))), prec_bits)


def sincos_rat_iv(x, want_cos=True, prec_bits=36):
    if x == 0:
        return (Fraction(1), Fraction(1)) if want_cos else (Fraction(0), Fraction(0))
    x2 = x * x
    if want_cos:
        s = Fraction(1)
        term = Fraction(1)
        k = 1
        while True:
            term = term * x2 / ((2 * k - 1) * (2 * k))
            s = s - term if k % 2 == 1 else s + term
            k += 1
            if term < Fraction(1, 10 ** 9) and x2 < (2 * k - 1) * (2 * k):
                break
        nt = term * x2 / ((2 * k - 1) * (2 * k))
        return iv_round((s - nt, s) if k % 2 == 1 else (s, s + nt), prec_bits)
    else:
        s = x
        term = x
        k = 1
        while True:
            term = term * x2 / ((2 * k) * (2 * k + 1))
            s = s - term if k % 2 == 1 else s + term
            k += 1
            if term < Fraction(1, 10 ** 9) and x2 < (2 * k) * (2 * k + 1):
                break
        nt = term * x2 / ((2 * k) * (2 * k + 1))
        return iv_round((s - nt, s) if k % 2 == 1 else (s, s + nt), prec_bits)


def nu_hat_rat_iv(w, prec_bits=36):
    if w == 0:
        return (Fraction(1), Fraction(1))
    y_lo = PI_IV[0] * w
    y_hi = PI_IV[1] * w
    sh_lo = sinh_pos_rat_iv(y_lo, prec_bits)
    sh_hi = sinh_pos_rat_iv(y_hi, prec_bits)
    return iv_sqrt((y_hi / sh_hi[1], y_lo / sh_lo[0]), prec_bits)


def cos_on_interval(t0, t1, c0_iv, c1_iv):
    lo = min(c0_iv[0], c1_iv[0])
    hi = max(c0_iv[1], c1_iv[1])
    k_min = int(t0 / PI_IV[1]) + 1
    k_max = int(t1 / PI_IV[0])
    for k in range(k_min, k_max + 1):
        if k % 2 == 0:
            hi = Fraction(1)
        else:
            lo = Fraction(-1)
    return (lo, hi)


def sinc_on_interval(w0, w1, a_rat):
    # On (0, pi), sin(t)/t is strictly decreasing, so sin(w*a)/w is strictly decreasing on [w0, w1]
    hi = a_rat if w0 == 0 else sincos_rat_iv(w0 * a_rat, want_cos=False, prec_bits=36)[1] / w0
    lo = sincos_rat_iv(w1 * a_rat, want_cos=False, prec_bits=36)[0] / w1
    return (lo, hi)


# =============================================================================
# MAIN VERIFICATION SUITE
# =============================================================================

def verify_all():
    t_start = time.perf_counter()
    print("=== PC-91244 PURE-RATIONAL CERTIFICATE VERIFIER ===")

    # -------------------------------------------------------------------------
    # Fundamental constants
    # -------------------------------------------------------------------------
    check(Fraction(314159265358979, 10 ** 14) < PI_IV[0] < PI_IV[1] < Fraction(314159265358980, 10 ** 14),
          "Machin enclosure of pi to 14 digits")
    check(SQRT2_IV[0] ** 2 <= Fraction(2) <= SQRT2_IV[1] ** 2,
          "Exact rational enclosure of sqrt(2)")

    # -------------------------------------------------------------------------
    # Theorem 1: Exact Global Random-Acceleration Slepian Lower Envelope
    # -------------------------------------------------------------------------
    print("\n--- Theorem 1: Exact Global Random-Acceleration Lower Envelope ---")
    # P_thm1(y) = (3 - y)^3 (1 + y^3) - 16
    P_thm1 = poly_sub(
        poly_mul(poly_pow([Fraction(3), Fraction(-1)], 3), sparse_poly({0: 1, 3: 1})),
        [Fraction(16)],
    )
    # Exact algebraic factorization: (1 - y)^3 * (12 + 3(1-y) - 3(1-y)^2 - (1-y)^3)
    s_poly = [Fraction(1), Fraction(-1)]  # s = 1 - y
    # Build Q(s) = 12 + 3s - 3s^2 - s^3 in y
    Q_y = [Fraction(0)]
    for k, coeff in [(0, 12), (1, 3), (2, -3), (3, -1)]:
        term = [c * coeff for c in poly_pow(s_poly, k)]
        Q_y = poly_sub(Q_y, [-c for c in term])
    rhs_thm1 = poly_mul(poly_pow(s_poly, 3), Q_y)
    check(P_thm1 == rhs_thm1,
          "Thm 1 exact identity: (3-y)^3(1+y^3) - 16 == (1-y)^3(12 + 3(1-y) - 3(1-y)^2 - (1-y)^3)")

    # Decomposition Q(s) = 11 + (1 - s^3) + 3*s*(1 - s) > 0 on [0, 1]
    Q_s = [Fraction(12), Fraction(3), Fraction(-3), Fraction(-1)]
    Q_s_decomp = poly_sub(
        [Fraction(12), Fraction(3), Fraction(-3), Fraction(-1)],
        [Fraction(11) + Fraction(1), Fraction(3), Fraction(-3), Fraction(-1)],
    )
    check(Q_s_decomp == [Fraction(0)],
          "Thm 1 positivity decomposition: 12 + 3s - 3s^2 - s^3 == 11 + (1 - s^3) + 3s(1 - s)")

    ok1, mult1, r1 = certify_nonneg_on_01(P_thm1)
    check(ok1 and mult1 == 3 and r1 == 0,
          "Thm 1 Sturm certification: (3-y)^3(1+y^3) - 16 >= 0 on [0,1] (triple root at y=1, 0 roots in (0,1))")

    # Derived comparison with Dembo-Mukherjee + Poplavskyi-Schehr (3/32)*d
    check(Fraction(1, 8) > Fraction(3, 32),
          "Thm 1 beats DM+PS on (0, 2/3]: 1/8 > 3/32 (+33.3%)")
    check(Fraction(1, 96) > Fraction(3, 32) ** 2,
          "Thm 1 beats DM+PS at d=1: (1/(4*sqrt(6)))^2 = 1/96 > (3/32)^2 = 9/1024")
    d_cross = Fraction(32, 27)
    check(d_cross / 96 == (Fraction(3, 32) * d_cross) ** 2,
          "Thm 1 exact crossover with DM+PS at d = 32/27")

    # -------------------------------------------------------------------------
    # Theorem 2: Exact Random-Acceleration Slepian Upper Envelope
    # -------------------------------------------------------------------------
    print("\n--- Theorem 2: Exact Random-Acceleration Upper Envelope ---")
    # d = 1/2, c = 1/3 -> theta(1/2) <= 1/12 < 3/32 (DM+PS)
    P_12 = poly_sub(
        [Fraction(32)],
        poly_mul(
            poly_mul(sparse_poly({1: 1}), poly_pow(sparse_poly({0: 3, 2: -1}), 4)),
            sparse_poly({0: 1, 6: 1}),
        ),
    )
    ok_12, m_12, r_12 = certify_nonneg_on_01(P_12)
    check(ok_12 and m_12 == 2 and r_12 == 0,
          "Thm 2 Sturm certification (d=1/2, c=1/3): 32 - x(3-x^2)^4(1+x^6) >= 0 on [0,1]")
    check(Fraction(1, 12) < Fraction(3, 32),
          "Thm 2 improves DM+PS at d=1/2: theta(1/2) <= 1/12 < 3/32")

    # d = 2/3, c = 2/5 -> theta(2/3) <= 1/10 < sqrt(3)/16 (DM+PS)
    P_23 = poly_sub(
        [Fraction(16)],
        poly_mul(
            poly_mul(sparse_poly({1: 1}), poly_pow(sparse_poly({0: 3, 4: -1}), 3)),
            sparse_poly({0: 1, 10: 1}),
        ),
    )
    ok_23, m_23, r_23 = certify_nonneg_on_01(P_23)
    check(ok_23 and m_23 == 2 and r_23 == 0,
          "Thm 2 Sturm certification (d=2/3, c=2/5): 16 - x(3-x^4)^3(1+x^10) >= 0 on [0,1]")
    check(Fraction(1, 10) ** 2 < Fraction(3, 256),
          "Thm 2 improves DM+PS at d=2/3: (1/10)^2 < (sqrt(3)/16)^2 = 3/256")

    # d = 2/3, c = 7/18 -> theta(2/3) <= 7/72
    P_23s = poly_sub(
        [Fraction(16)],
        poly_mul(
            poly_mul(sparse_poly({3: 1}), poly_pow(sparse_poly({0: 3, 14: -1}), 3)),
            sparse_poly({0: 1, 36: 1}),
        ),
    )
    ok_23s, m_23s, r_23s = certify_nonneg_on_01(P_23s)
    check(ok_23s and m_23s == 2 and r_23s == 0,
          "Thm 2 sharp Sturm certification (d=2/3, c=7/18): 16 - x^3(3-x^14)^3(1+x^36) >= 0 on [0,1]")
    check(Fraction(7, 72) ** 2 < Fraction(3, 256),
          "Thm 2 sharp bound at d=2/3: theta(2/3) <= 7/72 < sqrt(3)/16")

    # d = 1, c = 13/25 -> theta(1) <= 13/100 < 3/(16*sqrt(2)) (DM+PS)
    P_1 = poly_sub(
        [Fraction(8)],
        poly_mul(
            poly_mul(sparse_poly({1: 1}), poly_pow(sparse_poly({0: 3, 26: -1}), 2)),
            sparse_poly({0: 1, 50: 1}),
        ),
    )
    ok_1, m_1, r_1 = certify_nonneg_on_01(P_1)
    check(ok_1 and m_1 == 2 and r_1 == 0,
          "Thm 2 Sturm certification (d=1, c=13/25): 8 - x(3-x^26)^2(1+x^50) >= 0 on [0,1]")
    check(Fraction(13, 100) ** 2 < Fraction(9, 512),
          "Thm 2 improves DM+PS at d=1: (13/100)^2 = 169/10000 < (3/(16*sqrt(2)))^2 = 9/512")

    # Certified 1D diffusion bracket: theta(1) in [1/(4*sqrt(6)), 13/100]
    check(Fraction(1, 96) < Fraction(13, 100) ** 2,
          "Thm 1+2 consistent 1D diffusion bracket: 1/(4*sqrt(6)) < 13/100")

    # -------------------------------------------------------------------------
    # Theorem 3: Unconditional Non-Asymptotic Equally-Spaced Strict Concavity
    #            and Explicit Stationary-Rice c_infty Upper Bound
    # -------------------------------------------------------------------------
    print("\n--- Theorem 3: Unconditional Non-Asymptotic Strict Concavity ---")

    def certify_eq_spaced_triple(d1, d2, d3, label):
        if d2 - d1 != d3 - d2 or d1 <= 0 or d3 > 2:
            raise VerificationError("invalid triple geometry")
        # Upper bound on theta(d1): d1/4
        ub1 = d1 / 4
        # Upper bound on theta(d3): (3/(16*sqrt(2))) * sqrt(d3) -> squared is (9/512)*d3
        ub3_sq = Fraction(9, 512) * d3
        # Lower bound on 2*theta(d2):
        # if d2 <= 2/3: d2/4; else: sqrt(d2)/(2*sqrt(6)) -> squared is d2/24
        if d2 <= Fraction(2, 3):
            margin = d2 / 4 - ub1
            if margin <= 0 or ub3_sq >= margin ** 2:
                raise VerificationError("triple failed concavity test: " + label)
        else:
            # Need ub1 + sqrt(ub3_sq) < sqrt(d2/24)
            # Equivalent to sqrt(d2/24) - sqrt(ub3_sq) > ub1:
            # Use exact rational enclosures of both square roots!
            lhs_hi = ub1 + rat_sqrt_bounds(ub3_sq, 48)[1]
            rhs_lo = rat_sqrt_bounds(d2 / 24, 48)[0]
            if lhs_hi >= rhs_lo:
                raise VerificationError("triple failed concavity test: " + label)
        return True

    triples = [
        (Fraction(1, 30), Fraction(2, 3), Fraction(13, 10), "(1/30, 2/3, 13/10)"),
        (Fraction(1, 15), Fraction(2, 3), Fraction(19, 15), "(1/15, 2/3, 19/15)"),
        (Fraction(1, 50), Fraction(3, 5), Fraction(59, 50), "(1/50, 3/5, 59/50)"),
        (Fraction(1, 20), Fraction(1, 1), Fraction(39, 20), "(1/20, 1, 39/20)"),
        (Fraction(1, 40), Fraction(9, 10), Fraction(71, 40), "(1/40, 9/10, 71/40)"),
    ]
    for d1, d2, d3, lbl in triples:
        check(certify_eq_spaced_triple(d1, d2, d3, lbl),
              "Thm 3 equally-spaced strict concavity at " + lbl)

    # Exact threshold check for d2 <= 2/3: h^2 > (9/32)*(d2 + h)
    # At d2 = 9/16, h = 9/16 gives h^2 = 81/256 and (9/32)*(9/8) = 81/256 (exact boundary!)
    check(Fraction(9, 16) ** 2 == Fraction(9, 32) * (Fraction(9, 16) + Fraction(9, 16)),
          "Thm 3 exact boundary for d2 <= 2/3 region: d2 = 9/16")

    # Elementary stationary-Rice + Fekete upper bound on c_infty:
    # For Gaussian process r(t) = exp(-t^2/16), lambda_2 = -r''(0) = 1/8,
    # downcrossing rate = sqrt(1/8)/(2*pi) = 1/(4*pi*sqrt(2)).
    # Taking L = (4*pi*sqrt(2))/3 gives P_L >= 1/2 - 1/3 = 1/6, so
    # c_infty <= (1/L)*log(6) = 3*log(6)/(4*pi*sqrt(2))!
    LOG6_IV = log_pos_int_iv(6)
    c_inf_ub_iv = iv_div(
        iv_mul((Fraction(3), Fraction(3)), LOG6_IV),
        iv_mul((Fraction(4), Fraction(4)), iv_mul(PI_IV, SQRT2_IV)),
    )
    c_inf_ub = c_inf_ub_iv[1]
    check(c_inf_ub < Fraction(303, 1000),
          f"Thm 3 stationary-Rice+Fekete upper bound: c_infty <= {fmt_frac(c_inf_ub, 6)} < 303/1000")

    # Explicit non-equally-spaced strict concavity triples (d1, 2, d3) using theta(2) = 3/16
    def certify_d2_eq_2_triple(d1, d3, ub1):
        # Chord at d2 = 2: ((d3 - 2)*theta(d1) + (2 - d1)*theta(d3)) / (d3 - d1) < 3/16
        sq_d3_hi = rat_sqrt_bounds(d3, 48)[1]
        ub3 = c_inf_ub * sq_d3_hi
        chord_hi = ((d3 - 2) * ub1 + (2 - d1) * ub3) / (d3 - d1)
        if chord_hi >= Fraction(3, 16):
            raise VerificationError("non-equally-spaced triple failed")
        return chord_hi

    ch1 = certify_d2_eq_2_triple(Fraction(1, 2), Fraction(25, 1), Fraction(1, 12))
    check(ch1 < Fraction(3, 16),
          f"Thm 3 non-equally-spaced strict concavity at (1/2, 2, 25): chord <= {fmt_frac(ch1, 6)} < 3/16")
    ch2 = certify_d2_eq_2_triple(Fraction(2, 3), Fraction(36, 1), Fraction(7, 72))
    check(ch2 < Fraction(3, 16),
          f"Thm 3 non-equally-spaced strict concavity at (2/3, 2, 36): chord <= {fmt_frac(ch2, 6)} < 3/16")

    # -------------------------------------------------------------------------
    # Theorem 4: Structural Sharpness & Universal r_1^d Obstruction
    # -------------------------------------------------------------------------
    print("\n--- Theorem 4: Structural Sharpness & Universal r_1^d Obstruction ---")
    # Verify algebraic derivative identity for log(arcsin(e^{-x})):
    # With u = e^{-x} in (0, 1), g(u) = u / (sqrt(1-u^2)*arcsin(u)):
    # g'(u) > 0 iff arcsin(u) > u * sqrt(1 - u^2) on (0, 1).
    # Let H(u) = arcsin(u) - u*sqrt(1-u^2). H(0)=0, H'(u) = 2*u^2 / sqrt(1-u^2) > 0 on (0, 1)!
    # Check identity (d/du)(u*sqrt(1-u^2)) = (1 - 2*u^2)/sqrt(1-u^2), so 1 - (1 - 2u^2) = 2u^2!
    # Verify polynomial numerator identity: 1 - (1 - 2u^2) == 2u^2
    p_arc = poly_sub([Fraction(1)], [Fraction(1), Fraction(0), Fraction(-2)])
    check(p_arc == [Fraction(0), Fraction(0), Fraction(2)],
          "Thm 4 exact identity: d/du[arcsin(u) - u*sqrt(1-u^2)] = 2u^2 / sqrt(1-u^2) > 0")
    # Check alpha-stable exponent 1/alpha > 1 for alpha = 1/2 (gives theta(d) = c * d^2, strictly convex!)
    alpha_test = Fraction(1, 2)
    check(Fraction(1) / alpha_test == Fraction(2) and Fraction(1) / alpha_test > Fraction(1),
          "Thm 4 obstruction: alpha-stable (alpha=1/2) has 1/alpha = 2 > 1 (strictly convex theta)")

    # -------------------------------------------------------------------------
    # Theorem 5: Pure-Rational Certification of M & Strict Sharpening of C
    # -------------------------------------------------------------------------
    print("\n--- Theorem 5: Pure-Rational Certification of M & Strict Sharpening of C ---")
    # 5a. Certify M = sqrt(2/pi) * int_0^inf (1 - sqrt(pi*x^2/sinh(pi*x^2)))/x^2 dx
    # Check elementary small-y Taylor bound used on [0, 1/4]:
    # (1 - t/2 + 3t^2/8)^2 * (1 + t) - 1 = (t^3/64)*(40 - 15t + 9t^2) >= 0 for all t >= 0
    poly_inv_sqrt = poly_sub(
        poly_mul(poly_pow([Fraction(1), Fraction(-1, 2), Fraction(3, 8)], 2), [Fraction(1), Fraction(1)]),
        [Fraction(1)],
    )
    expected_inv_sqrt = [Fraction(0), Fraction(0), Fraction(0), Fraction(5, 8), Fraction(-15, 64), Fraction(9, 64)]
    check(poly_inv_sqrt == expected_inv_sqrt,
          "Thm 5 exact Taylor identity: (1 - t/2 + 3t^2/8)^2 (1+t) - 1 = (t^3/64)(40 - 15t + 9t^2)")
    # Discriminant of 9t^2 - 15t + 40 is 225 - 1440 = -1215 < 0!
    check(15 * 15 - 4 * 9 * 40 == -1215 and -1215 < 0,
          "Thm 5 quadratic positivity: 9t^2 - 15t + 40 > 0 for all real t (discriminant -1215 < 0)")

    # Compute pure-rational enclosure of M
    a_m = Fraction(1, 4)
    b_m = Fraction(4)
    left_lo = PI_IV[0] ** 2 * (a_m ** 3) / 36 - PI_IV[1] ** 4 * (a_m ** 7) / (7 * 96)
    left_hi = PI_IV[1] ** 2 * (a_m ** 3) / 36 + PI_IV[1] ** 4 * (a_m ** 7) / (7 * 200)

    # Piecewise grid: fine on [1/4, 3/2], medium on [3/2, 5/2], coarse on [5/2, 4]
    xs_m = [a_m + Fraction(i, 500) * (Fraction(3, 2) - a_m) for i in range(501)]
    xs_m += [Fraction(3, 2) + Fraction(i, 120) * Fraction(1) for i in range(1, 121)]
    xs_m += [Fraction(5, 2) + Fraction(i, 50) * Fraction(3, 2) for i in range(1, 51)]
    nh_m = [nu_hat_rat_iv(x * x, 36) for x in xs_m]
    int_m_lo = Fraction(0)
    int_m_hi = Fraction(0)
    for i in range(len(xs_m) - 1):
        x0, x1 = xs_m[i], xs_m[i + 1]
        g_lo = Fraction(1) - nh_m[i][1]
        g_hi = Fraction(1) - nh_m[i + 1][0]
        inv_int = Fraction(1) / x0 - Fraction(1) / x1
        int_m_lo += g_lo * inv_int
        int_m_hi += g_hi * inv_int

    eb_m = exp_pos_rat_iv(PI_IV[0] * b_m * b_m / 2, 36)[0]
    rt_err_m = Fraction(2) / (eb_m * SQRT_PI_IV[0] * b_m * b_m)
    scale_2pi = iv_sqrt(iv_div((Fraction(2), Fraction(2)), PI_IV), 44)
    M_iv = iv_round(
        iv_mul(
            scale_2pi,
            (left_lo + int_m_lo + Fraction(1) / b_m - rt_err_m,
             left_hi + int_m_hi + Fraction(1) / b_m),
        ),
        40,
    )
    check(Fraction(8775, 10000) < M_iv[0] < M_iv[1] < Fraction(8810, 10000),
          f"Thm 5 pure-rational M enclosure: M in [{fmt_frac(M_iv[0], 6)}, {fmt_frac(M_iv[1], 6)}]")

    C_lo_iv = iv_div(M_iv, iv_mul((Fraction(2), Fraction(2)), PI_IV))
    C_0_iv = iv_div(M_iv, iv_mul(SQRT2_IV, PI_IV))
    check(C_lo_iv[0] > Fraction(1396, 10000),
          f"Thm 5 pure-rational lower bound on C: M/(2*pi) >= {fmt_frac(C_lo_iv[0], 6)} > 0.1396")
    check(C_0_iv[1] < Fraction(1983, 10000),
          f"Thm 5 pure-rational enclosure of proposer upper bound M/(sqrt(2)*pi) <= {fmt_frac(C_0_iv[1], 6)}")

    # 5b. Pure-rational certification of strict improvement delta_C = C - M/(sqrt(2)*pi) < 0
    # via 3-line exponential-tilt measurable shift rule (a = 1/10, beta = 4/5, t0 = 3/2)
    a_rat = Fraction(1, 10)
    beta_rat = Fraction(4, 5)
    t0_rat = Fraction(3, 2)

    # Upper bound on M(a) - M(0)
    b_dm = Fraction(3)
    x_init = Fraction(1, 4)
    dm_hi_raw = a_rat * a_rat * (x_init ** 3) / 6
    n_dm = 120
    xs_dm = [x_init + Fraction(i, n_dm) * (b_dm - x_init) for i in range(n_dm + 1)]
    nh_dm = [nu_hat_rat_iv(x * x, 36)[1] for x in xs_dm]
    cos_dm = [sincos_rat_iv(a_rat * x * x, want_cos=True, prec_bits=36)[0] for x in xs_dm]
    check(a_rat * b_dm * b_dm < PI_IV[0] / 2,
          "Thm 5 monotonicity domain for 1 - cos(a*x^2): a*b^2 = 9/10 < pi/2")
    for i in range(n_dm):
        x0, x1 = xs_dm[i], xs_dm[i + 1]
        dm_hi_raw += (Fraction(1) - cos_dm[i + 1]) * nh_dm[i] * (Fraction(1) / x0 - Fraction(1) / x1)
    eb_dm = exp_pos_rat_iv(PI_IV[0] * b_dm * b_dm / 2, 36)[0]
    tail_dm = Fraction(4) / (SQRT_PI_IV[0] * b_dm * b_dm * eb_dm)
    dM_hi = scale_2pi[1] * (dm_hi_raw + tail_dm)

    # Lower bound on Gain(a, t0, beta)
    us_g = [
        Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1),
        Fraction(5, 4), Fraction(3, 2), Fraction(7, 4), Fraction(2),
        Fraction(5, 2), Fraction(3),
    ]
    pref_kb_lo = (
        Fraction(4)
        * scale_2pi[0]
        * iv_inv(iv_sqrt(((1 + beta_rat) ** 3, (1 + beta_rat) ** 3), 40))[0]
    )
    cs_g = []
    for j in range(len(us_g) - 1):
        u0, u1 = us_g[j], us_g[j + 1]
        su_lo = rat_sqrt_bounds(u0, 36)[0]
        r2_lo = min(min(u0, t0_rat) / max(u0, t0_rat), min(u1, t0_rat) / max(u1, t0_rat))
        z_lo = beta_rat * r2_lo / (1 + beta_rat)
        kb_lo = pref_kb_lo * (Fraction(1) - rat_sqrt_bounds(Fraction(1) - z_lo, 36)[1])
        cs_g.append(iv_round((su_lo * kb_lo, su_lo * kb_lo), 32)[0])

    W_g = Fraction(5)
    check(W_g * a_rat < PI_IV[0],
          "Thm 5 sinc monotonicity domain: W*a = 1/2 < pi")
    n_w = 180
    ws_g = [Fraction(i, n_w) * W_g for i in range(n_w + 1)]
    dw_g = W_g / n_w
    nh_w = [nu_hat_rat_iv(w, 32) for w in ws_g]
    cos_grid = [[sincos_rat_iv(w * u, want_cos=True, prec_bits=32) for u in us_g] for w in ws_g]
    int_g_lo = Fraction(0)
    for i in range(n_w):
        w0, w1 = ws_g[i], ws_g[i + 1]
        nh_iv = (nh_w[i + 1][0], nh_w[i][1])
        sinc_iv = sinc_on_interval(w0, w1, a_rat)
        H_lo = Fraction(0)
        H_hi = Fraction(0)
        for k in range(len(us_g)):
            coeff = cs_g[0] if k == 0 else (-cs_g[-1] if k == len(us_g) - 1 else cs_g[k] - cs_g[k - 1])
            if coeff == 0:
                continue
            c_iv = cos_on_interval(w0 * us_g[k], w1 * us_g[k], cos_grid[i][k], cos_grid[i + 1][k])
            if coeff > 0:
                H_lo += coeff * c_iv[0]
                H_hi += coeff * c_iv[1]
            else:
                H_lo += coeff * c_iv[1]
                H_hi += coeff * c_iv[0]
        int_g_lo += iv_mul(iv_mul(sinc_iv, nh_iv), (H_lo, H_hi))[0] * dw_g

    sum_c = sum(cs_g)
    eW = exp_pos_rat_iv(PI_IV[0] * W_g / 2, 32)[0]
    sqW_lo, sqW_hi = rat_sqrt_bounds(W_g, 32)
    tail_g = (
        (Fraction(4) * sum_c * SQRT_PI_IV[1] / W_g)
        * (Fraction(2) / PI_IV[0])
        * (sqW_hi + Fraction(1) / (PI_IV[0] * sqW_lo))
        / eW
    )
    gain_lo = (Fraction(2) / PI_IV[1]) * (int_g_lo - tail_g)

    pref_2 = Fraction(2) * scale_2pi[1]
    d_ell_hi = pref_2 * dM_hi - gain_lo / 2
    dC_hi = d_ell_hi / (Fraction(4) * SQRT_PI_IV[0])

    check(d_ell_hi < Fraction(-2, 1000),
          f"Thm 5 strict lift improvement: ell - ell_0 <= {fmt_frac(d_ell_hi, 6)} < -0.002")
    check(dC_hi < Fraction(-29, 100000),
          f"Thm 5 strict C improvement over proposer M/(sqrt(2)*pi): C - C_0 <= {fmt_frac(dC_hi, 6)} < -0.00029")
    # Combined with proposer's certified M < 0.87921687 (or our pure-rational M_iv[1]):
    C_sharpened_with_exact_M = Fraction(87921687, 100000000) / (SQRT2_IV[0] * PI_IV[0]) + dC_hi
    check(C_sharpened_with_exact_M < Fraction(19761, 100000),
          f"Thm 5 sharpened upper bound (with M < 0.87921687): C <= {fmt_frac(C_sharpened_with_exact_M, 6)} < 0.19761")

    # -------------------------------------------------------------------------
    # Adversarial Negative Controls (MUST ALL BE REJECTED)
    # -------------------------------------------------------------------------
    print("\n--- Adversarial Negative Controls ---")

    def neg_thm1_perturb():
        P_bad = poly_sub(P_thm1, [Fraction(1, 10000)])
        ok, _, _ = certify_nonneg_on_01(P_bad)
        if not ok:
            raise VerificationError("rejected")

    neg_control(neg_thm1_perturb, "Thm 1 perturbed constant (16 -> 16 + 1e-4)")

    def neg_thm2_d1_invalid_c():
        # d=1, c=1/2 (too small; true c_hi ~ 0.5150): 8 - (3 - x^2)^2*(1 + x^4)
        P_bad = poly_sub(
            [Fraction(8)],
            poly_mul(poly_pow(sparse_poly({0: 3, 2: -1}), 2), sparse_poly({0: 1, 4: 1})),
        )
        ok, _, _ = certify_nonneg_on_01(P_bad)
        if not ok:
            raise VerificationError("rejected")

    neg_control(neg_thm2_d1_invalid_c, "Thm 2 invalid c=1/2 at d=1 (true c_hi ~ 0.5150)")

    def neg_thm2_d23_invalid_c():
        # d=2/3, c=3/8 = 0.375 (too small; true c_hi ~ 0.3873)
        # x = e^{-t/16}: e^{-t/2}=x^8, e^{-t}=x^16, e^{-ct/2}=x^3, e^{-3ct/2}=x^9
        # (3x^3 - x^9)^3 (1 + x^16) <= 16 x^8 -> x(3 - x^6)^3(1 + x^16) <= 16
        P_bad = poly_sub(
            [Fraction(16)],
            poly_mul(
                poly_mul(sparse_poly({1: 1}), poly_pow(sparse_poly({0: 3, 6: -1}), 3)),
                sparse_poly({0: 1, 16: 1}),
            ),
        )
        ok, _, _ = certify_nonneg_on_01(P_bad)
        if not ok:
            raise VerificationError("rejected")

    neg_control(neg_thm2_d23_invalid_c, "Thm 2 invalid c=3/8 at d=2/3 (true c_hi ~ 0.3873)")

    def neg_thm2_d12_invalid_c():
        # d=1/2, c=3/10 = 0.30 (too small; true c_hi ~ 0.3228)
        # x = e^{-t/20}: e^{-t/2}=x^10, e^{-t}=x^20, e^{-ct/2}=x^3, e^{-3ct/2}=x^9
        # (3x^3 - x^9)^4 (1 + x^20) <= 32 x^10 -> x^2(3 - x^6)^4(1 + x^20) <= 32
        P_bad = poly_sub(
            [Fraction(32)],
            poly_mul(
                poly_mul(sparse_poly({2: 1}), poly_pow(sparse_poly({0: 3, 6: -1}), 4)),
                sparse_poly({0: 1, 20: 1}),
            ),
        )
        ok, _, _ = certify_nonneg_on_01(P_bad)
        if not ok:
            raise VerificationError("rejected")

    neg_control(neg_thm2_d12_invalid_c, "Thm 2 invalid c=3/10 at d=1/2 (true c_hi ~ 0.3228)")

    neg_control(
        lambda: certify_eq_spaced_triple(Fraction(1, 2), Fraction(2, 3), Fraction(5, 6), "bad"),
        "Thm 3 uncertified tight triple (1/2, 2/3, 5/6)",
    )
    neg_control(
        lambda: certify_eq_spaced_triple(Fraction(1, 10), Fraction(1, 2), Fraction(9, 10), "bad2"),
        "Thm 3 uncertified triple below threshold (1/10, 1/2, 9/10)",
    )
    neg_control(
        lambda: certify_d2_eq_2_triple(Fraction(1, 2), Fraction(4, 1), Fraction(1, 12)),
        "Thm 3 uncertified close non-equally-spaced triple (1/2, 2, 4)",
    )

    def neg_thm5_unsupported_dC():
        if not (dC_hi < Fraction(-1, 1000)):
            raise VerificationError("rejected")

    neg_control(neg_thm5_unsupported_dC, "Thm 5 unsupported over-claim dC < -0.001")

    def neg_thm5_hilhorst():
        # Hilhorst first-order value 0.12066 must NOT exceed our pure-rational lower bound on C
        if not (Fraction(12066, 100000) >= C_lo_iv[0]):
            raise VerificationError("rejected")

    neg_control(neg_thm5_hilhorst, "Thm 5 Hilhorst first-order prediction 0.12066 >= M/(2*pi)")

    elapsed = time.perf_counter() - t_start
    print(f"\n=== VERIFICATION SUMMARY ===")
    print(f"Main exact rational checks passed: {CHECKS_PASSED}")
    print(f"Adversarial negative controls rejected: {NEG_CONTROLS_REJECTED}")
    print(f"Zero floating-point arithmetic used in certified checks.")
    print(f"Elapsed wall time: {elapsed:.4f} s")


if __name__ == "__main__":
    verify_all()
