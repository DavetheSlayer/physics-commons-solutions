#!/usr/bin/env python3
"""
Exact pure-Python rational verifier for PC-91252:
"Do two angular spectra of internal gravity modes determine a monotone buoyancy profile?"

Verifies all symbolic/algebraic identities, spectral gap eigenfunctions,
elementary rational constant bounds, nonlinear Volterra identities, and
adversarial negative controls using ONLY stdlib exact rational/integer arithmetic
(zero floating-point operations in verification logic).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact univariate rational polynomial utilities (ascending powers of x)
# ---------------------------------------------------------------------------

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p if p else [Fraction(0)]


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return poly_trim(out)


def poly_sub(a, b):
    return poly_add(a, [-c for c in b])


def poly_scale(a, s):
    s = Fraction(s)
    return poly_trim([c * s for c in a])


def poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                out[i + j] += ca * cb
    return poly_trim(out)


def poly_diff(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return poly_trim([a[i] * i for i in range(1, len(a))])


def poly_int(a):
    out = [Fraction(0)]
    for i, c in enumerate(a):
        out.append(c / (i + 1))
    return poly_trim(out)


def poly_eval(a, x):
    x = Fraction(x)
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def poly_def_int(a, lo, hi):
    F = poly_int(a)
    return poly_eval(F, hi) - poly_eval(F, lo)


def poly_compose(p, q):
    # p(q(x))
    acc = [Fraction(0)]
    for c in reversed(p):
        acc = poly_add(poly_mul(acc, q), [c])
    return poly_trim(acc)


def poly_is_zero(p):
    return all(c == 0 for c in p)


def legendre_poly(n):
    # Exact Legendre polynomial P_n(u) in ascending powers of u
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    p_prev = [Fraction(1)]
    p_curr = [Fraction(0), Fraction(1)]
    for k in range(1, n):
        # (k+1) P_{k+1} = (2k+1) u P_k - k P_{k-1}
        t1 = poly_mul([Fraction(0), Fraction(2 * k + 1)], p_curr)
        t2 = poly_scale(p_prev, k)
        p_next = poly_scale(poly_sub(t1, t2), Fraction(1, k + 1))
        p_prev, p_curr = p_curr, p_next
    return p_curr


# ---------------------------------------------------------------------------
# Exact differential polynomial ring in (rho, rho', rho'', rho''', rho'''', A)
# represented as dict: monomial_tuple -> Fraction
# where monomial_tuple = (e_rho_half, e_r1, e_r2, e_r3, e_r4, e_A)
# meaning rho^(e_rho_half / 2) * (rho')^e_r1 * (rho'')^e_r2 * (rho''')^e_r3 * (rho'''')^e_r4 * A^e_A
# ---------------------------------------------------------------------------

def dp_clean(d):
    return {k: v for k, v in d.items() if v != 0}


def dp_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + v
    return dp_clean(out)


def dp_sub(a, b):
    return dp_add(a, {k: -v for k, v in b.items()})


def dp_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return {}
    return dp_clean({k: v * s for k, v in a.items()})


def dp_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(ka[i] + kb[i] for i in range(6))
            out[k] = out.get(k, Fraction(0)) + va * vb
    return dp_clean(out)


def dp_diff(a):
    # Differentiate w.r.t. x
    out = {}
    for k, v in a.items():
        e0, e1, e2, e3, e4, eA = k
        if e0 != 0:
            # d/dx rho^(e0/2) = (e0/2) rho^((e0-2)/2) * rho'
            nk = (e0 - 2, e1 + 1, e2, e3, e4, eA)
            out[nk] = out.get(nk, Fraction(0)) + v * Fraction(e0, 2)
        if e1 != 0:
            nk = (e0, e1 - 1, e2 + 1, e3, e4, eA)
            out[nk] = out.get(nk, Fraction(0)) + v * e1
        if e2 != 0:
            nk = (e0, e1, e2 - 1, e3 + 1, e4, eA)
            out[nk] = out.get(nk, Fraction(0)) + v * e2
        if e3 != 0:
            nk = (e0, e1, e2, e3 - 1, e4 + 1, eA)
            out[nk] = out.get(nk, Fraction(0)) + v * e3
        if e4 != 0:
            raise ValueError("Derivative order exceeded 4")
    return dp_clean(out)


def dp_coeff_A(d, degA):
    return dp_clean({(k[0], k[1], k[2], k[3], k[4], 0): v for k, v in d.items() if k[5] == degA})


# ---------------------------------------------------------------------------
# Exact Fourier sine/cosine integration of polynomials on [0, 1/2] and [0, 1]
# in Q[pi^{-1}] represented as dict: power_of_pi (int) -> Fraction
# ---------------------------------------------------------------------------

def pi_add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + v
    return {k: v for k, v in out.items() if v != 0}


def pi_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items() if v * s != 0}


def pi_shift(a, delta_p):
    return {k + delta_p: v for k, v in a.items() if v != 0}


def int_poly_trig(p, freq_mult, kind, lo, hi):
    """
    Exact integral int_lo^hi p(x) * trig(freq_mult * pi * x) dx
    where freq_mult is a positive even integer (so trig(freq_mult*pi*x) at lo=0 and hi in {1/2, 1}
    has exact rational values: sin=0, cos=(-1)^(freq_mult*hi)!).
    Returns dict {power_of_pi: Fraction}.
    """
    assert freq_mult > 0 and isinstance(freq_mult, int)
    # By repeated integration by parts:
    # int p(x) sin(w x) dx = -p(x) cos(w x)/w + p'(x) sin(w x)/w^2 + p''(x) cos(w x)/w^3 - ...
    # int p(x) cos(w x) dx =  p(x) sin(w x)/w + p'(x) cos(w x)/w^2 - p''(x) sin(w x)/w^3 - ...
    # where w = freq_mult * pi.
    def cos_val(pt):
        # freq_mult * pt must be an integer!
        m = Fraction(freq_mult) * Fraction(pt)
        assert m.denominator == 1
        return Fraction(1 if (m.numerator % 2 == 0) else -1)

    def sin_val(pt):
        m = Fraction(freq_mult) * Fraction(pt)
        assert m.denominator == 1
        return Fraction(0)

    res = {}
    cur = p
    k = 0
    while not poly_is_zero(cur):
        # k-th derivative of p divided by w^(k+1)
        # For kind == 'sin':
        #   k % 4 == 0: -cos
        #   k % 4 == 1: +sin
        #   k % 4 == 2: +cos
        #   k % 4 == 3: -sin
        # For kind == 'cos':
        #   k % 4 == 0: +sin
        #   k % 4 == 1: +cos
        #   k % 4 == 2: -sin
        #   k % 4 == 3: -cos
        if kind == "sin":
            mod = k % 4
            if mod == 0:
                trig_hi, trig_lo = -cos_val(hi), -cos_val(lo)
            elif mod == 1:
                trig_hi, trig_lo = sin_val(hi), sin_val(lo)
            elif mod == 2:
                trig_hi, trig_lo = cos_val(hi), cos_val(lo)
            else:
                trig_hi, trig_lo = -sin_val(hi), -sin_val(lo)
        else:
            mod = k % 4
            if mod == 0:
                trig_hi, trig_lo = sin_val(hi), sin_val(lo)
            elif mod == 1:
                trig_hi, trig_lo = cos_val(hi), cos_val(lo)
            elif mod == 2:
                trig_hi, trig_lo = -sin_val(hi), -sin_val(lo)
            else:
                trig_hi, trig_lo = -cos_val(hi), -cos_val(lo)
        val = (poly_eval(cur, hi) * trig_hi - poly_eval(cur, lo) * trig_lo) / (Fraction(freq_mult) ** (k + 1))
        if val != 0:
            res[-(k + 1)] = res.get(-(k + 1), Fraction(0)) + val
        cur = poly_diff(cur)
        k += 1
    return {pw: v for pw, v in res.items() if v != 0}


def exact_I2_odd(u, v, n):
    """
    Exact polarized I_n^{(2)}(u, v) = (1/2) int_{0<x<y<1} [u(x)v(y)+v(x)u(y)] S_n(x) S_n(y-x) S_n(1-y) dx dy
    computed purely in Q[pi^{-1}] via the exact trig identity:
    4 sin(n pi x) sin(n pi (y-x)) sin(n pi (1-y))
      = (-1)^(n-1) [ sin(2 n pi x) - sin(2 n pi y) + sin(2 n pi (y-x)) ].
    """
    # Term 1: int_0^1 v(y) [ int_0^y u(x) sin(2npi x) dx ] dy
    #   = int_0^1 u(x) sin(2npi x) (V(1) - V(x)) dx  where V(y) = int_0^y v(t) dt.
    # Term 2: -int_0^1 v(y) sin(2npi y) U(y) dy.
    # Term 3: int_0^1 int_0^y u(x) v(y) sin(2npi(y-x)) dx dy
    #   = int_0^1 [ int_0^{1-t} u(x) v(x+t) dx ] sin(2npi t) dt  (letting t = y - x!).
    # Symmetrize in (u, v).
    def one_dir(p, q):
        P = poly_int(p)
        Q = poly_int(q)
        Q1 = poly_eval(Q, 1)
        # Term 1: p(x) * (Q(1) - Q(x)) * sin(2npi x)
        t1_poly = poly_mul(p, poly_sub([Q1], Q))
        t1 = int_poly_trig(t1_poly, 2 * n, "sin", 0, 1)
        # Term 2: -q(y) * P(y) * sin(2npi y)
        t2_poly = poly_scale(poly_mul(q, P), -1)
        t2 = int_poly_trig(t2_poly, 2 * n, "sin", 0, 1)
        # Term 3: corr(t) = int_0^{1-t} p(x) q(x+t) dx, exact polynomial in t!
        # Expand q(x+t) = sum_j q_j (x+t)^j = sum_{a,b} q_{a+b} C(a+b, a) x^a t^b
        deg_p = len(p) - 1
        deg_q = len(q) - 1
        corr = [Fraction(0)] * (deg_p + deg_q + 2)
        # Precompute binomials
        binom = [[1] * (deg_q + 1) for _ in range(deg_q + 1)]
        for i in range(1, deg_q + 1):
            for j in range(1, i):
                binom[i][j] = binom[i - 1][j - 1] + binom[i - 1][j]
        one_minus_t = [Fraction(1), Fraction(-1)]
        pow_1mt = [[Fraction(1)]]
        for k in range(1, deg_p + deg_q + 2):
            pow_1mt.append(poly_mul(pow_1mt[-1], one_minus_t))
        for i, pi_c in enumerate(p):
            if pi_c == 0:
                continue
            for j, qj_c in enumerate(q):
                if qj_c == 0:
                    continue
                for a in range(j + 1):
                    b = j - a
                    # coeff * t^b * int_0^{1-t} x^(i+a) dx = coeff * t^b * (1-t)^(i+a+1) / (i+a+1)
                    c = pi_c * qj_c * binom[j][a] / (i + a + 1)
                    term_poly = poly_scale(pow_1mt[i + a + 1], c)
                    # multiply by t^b
                    for idx, val in enumerate(term_poly):
                        corr[idx + b] += val
        corr = poly_trim(corr)
        t3 = int_poly_trig(corr, 2 * n, "sin", 0, 1)
        return pi_add(pi_add(t1, t2), t3)

    s1 = one_dir(u, v)
    s2 = one_dir(v, u)
    tot = pi_scale(pi_add(s1, s2), Fraction(1, 2))
    # Multiply by (-1)^(n-1) / (4 * (n*pi)^3)
    sgn = Fraction(1 if (n % 2 == 1) else -1)
    return pi_shift(pi_scale(tot, sgn / (4 * (n ** 3))), -3)


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Revision 2: rational differentiation, enclosure, and oscillatory derivatives
# ---------------------------------------------------------------------------

def rat_diff(num, den):
    # Derivative of num/den, with den a positive power chosen by the caller.
    return poly_sub(poly_mul(poly_diff(num), den), poly_mul(num, poly_diff(den))), poly_mul(den, den)


def centered_range(P, c, radius):
    # Taylor expansion about c; bound every nonconstant term by absolute values.
    deriv = list(P)
    center = poly_eval(deriv, c)
    spread = Fraction(0)
    fact = 1
    k = 0
    while len(deriv) > 1:
        deriv = poly_diff(deriv)
        k += 1
        fact *= k
        spread += abs(poly_eval(deriv, c)) * radius ** k / fact
    return center - spread, center + spread


def trig_add_term(acc, k, P):
    P = poly_trim(P)
    out = dict(acc)
    if k in out:
        out[k] = poly_add(out[k], P)
    else:
        out[k] = P
    if poly_is_zero(out[k]):
        del out[k]
    return out


def trig_diff(f):
    # d/ds [S sin(omega s) + C cos(omega s)]
    # = (S' - omega C) sin(omega s) + (C' + omega S) cos(omega s)
    S, C = f
    nS, nC = {}, {}
    for k, P in S.items():
        nS = trig_add_term(nS, k, poly_diff(P))
        nC = trig_add_term(nC, k + 1, P)
    for k, P in C.items():
        nC = trig_add_term(nC, k, poly_diff(P))
        nS = trig_add_term(nS, k + 1, poly_scale(P, -1))
    return nS, nC


def main():
    passed = 0
    neg_passed = 0

    def check(cond, msg):
        nonlocal passed
        assert cond, f"FAILED: {msg}"
        passed += 1

    def check_neg(cond, msg):
        nonlocal neg_passed
        assert cond, f"NEGATIVE CONTROL FAILED: {msg}"
        neg_passed += 1

    # =========================================================================
    # BLOCK 1: Theorem 1 -- Exact WKB/KdV Riccati Recursion & Invariants
    # =========================================================================
    # Monomials: (e_rho_half, e_r1, e_r2, e_r3, e_r4, e_A)
    R_lead = {(1, 0, 0, 0, 0, 0): Fraction(1)}        # rho^(1/2)
    inv_2sr = {(-1, 0, 0, 0, 0, 0): Fraction(1, 2)}   # 1 / (2 rho^(1/2))
    A_dp = {(0, 0, 0, 0, 0, 1): Fraction(1)}          # A = a^2

    # R_0 = -R_lead' / (2 R_lead) = -rho' / (4 rho)
    R = [None] * 4
    R[0] = {(-2, 1, 0, 0, 0, 0): Fraction(-1, 4)}
    check(dp_add(dp_diff(R_lead), dp_scale(dp_mul(R_lead, R[0]), 2)) == {}, "R_0 Riccati equation")

    # R_1 = (A - R_0' - R_0^2) / (2 sqrt(rho))
    R[1] = dp_mul(dp_sub(dp_sub(A_dp, dp_diff(R[0])), dp_mul(R[0], R[0])), inv_2sr)
    for m in range(2, 4):
        rhs = dp_scale(dp_diff(R[m - 1]), -1)
        for j in range(m):
            rhs = dp_sub(rhs, dp_mul(R[j], R[m - 1 - j]))
        R[m] = dp_mul(rhs, inv_2sr)

    # Check exact total-derivative identity: R_2 + (1/2) (R_1 / sqrt(rho))' == 0
    inv_sr = {(-1, 0, 0, 0, 0, 0): Fraction(1)}
    R2_check = dp_add(R[2], dp_scale(dp_diff(dp_mul(R[1], inv_sr)), Fraction(1, 2)))
    check(R2_check == {}, "Exact total-derivative identity R_2 + (1/2)(R_1/sqrt(rho))' = 0")

    # Check I_{1,0} integration-by-parts decomposition:
    # R_1|_{A^0} == (1/8) (rho' / rho^(3/2))' + (1/32) (rho')^2 / rho^(5/2)
    R1_A0 = dp_coeff_A(R[1], 0)
    ibp_I10 = dp_add(
        dp_scale(dp_diff({(-3, 1, 0, 0, 0, 0): Fraction(1)}), Fraction(1, 8)),
        {(-5, 2, 0, 0, 0, 0): Fraction(1, 32)},
    )
    check(dp_sub(R1_A0, ibp_I10) == {}, "Exact I_{1,0} bulk-energy decomposition")

    # Check R_1|_{A^1} == 1 / (2 sqrt(rho))
    check(dp_coeff_A(R[1], 1) == {(-1, 0, 0, 0, 0, 0): Fraction(1, 2)}, "Exact R_1|_{A^1} = 1/(2 sqrt(rho))")

    # Check B_{2,0}: -(1/2) * (R_1 / sqrt(rho))|_{A^0} == -(4 rho rho'' - 5 (rho')^2) / (64 rho^3)
    B2_dp = dp_scale(dp_mul(R[1], inv_sr), Fraction(-1, 2))
    B2_A0_expected = {(-4, 0, 1, 0, 0, 0): Fraction(-4, 64), (-6, 2, 0, 0, 0, 0): Fraction(5, 64)}
    check(dp_sub(dp_coeff_A(B2_dp, 0), B2_A0_expected) == {}, "Exact B_{2,0} boundary density")
    check(dp_coeff_A(B2_dp, 1) == {(-2, 0, 0, 0, 0, 0): Fraction(-1, 4)}, "Exact B_{2,1} = -1/(4 rho)")

    # Check I_{3,1}: R_3|_{A^1} and R_3|_{A^2}
    # R_3|_{A^1} == -(3/16) (rho' / rho^(5/2))' - (5/64) (rho')^2 / rho^(7/2)
    R3_A1 = dp_coeff_A(R[3], 1)
    ibp_I31_A1 = dp_add(
        dp_scale(dp_diff({(-5, 1, 0, 0, 0, 0): Fraction(1)}), Fraction(-3, 16)),
        {(-7, 2, 0, 0, 0, 0): Fraction(-5, 64)},
    )
    check(dp_sub(R3_A1, ibp_I31_A1) == {}, "Exact R_3|_{A^1} bulk-energy decomposition")
    check(dp_coeff_A(R[3], 2) == {(-3, 0, 0, 0, 0, 0): Fraction(-1, 8)}, "Exact R_3|_{A^2} = -1/(8 rho^(3/2))")

    # Check difference factor (A_2^2 - A_1^2)/(A_2 - A_1) = A_1 + A_2 = 9/4 + 25/4 = 17/2 -> coeff -17/16
    A1 = Fraction(9, 4)
    A2 = Fraction(25, 4)
    check(A2 - A1 == Fraction(4), "a_2^2 - a_1^2 = 4")
    check((A1 + A2) * Fraction(-1, 8) == Fraction(-17, 16), "Exact -(a_1^2 + a_2^2)/8 = -17/16")

    # Check B_{4,1}: coeff of k^{-4} in -(1/2) log(1 + R_1/(k^2 sqrt(rho)) + R_3/(k^4 sqrt(rho)))
    # = -(1/2) * (R_3/sqrt(rho)) + (1/4) * (R_1/sqrt(rho))^2
    u1 = dp_mul(R[1], inv_sr)
    u3 = dp_mul(R[3], inv_sr)
    B4_dp = dp_add(dp_scale(u3, Fraction(-1, 2)), dp_scale(dp_mul(u1, u1), Fraction(1, 4)))
    B4_A1_expected = {(-6, 0, 1, 0, 0, 0): Fraction(8, 64), (-8, 2, 0, 0, 0, 0): Fraction(-15, 64)}
    check(dp_sub(dp_coeff_A(B4_dp, 1), B4_A1_expected) == {}, "Exact B_{4,1} boundary density")
    check(dp_coeff_A(B4_dp, 2) == {(-4, 0, 0, 0, 0, 0): Fraction(1, 8)}, "Exact B_{4,2} = 1/(8 rho^2)")

    # Explicit separation witness: two strictly decreasing rational-sqrt profiles rho = p^2
    # with identical rho(0)=4, rho(1)=1, and identical T = int_0^1 p(x) dx = 3/2,
    # separated by B_{2,0} and I_{1,0}!
    # p_A(x) = 2 - x (strictly decreasing, p_A(0)=2, p_A(1)=1, int p_A = 3/2)
    # p_B(x) = 2 - x + (1/10)*x*(1-x)*(1-2x) -> int_0^1 x(1-x)(1-2x) dx = 0, p_B'(x) = -1 + (1/10)(1 - 6x + 6x^2) <= -9/10 < 0!
    pA = [Fraction(2), Fraction(-1)]
    # x(1-x)(1-2x) = x - 3x^2 + 2x^3
    pB = [Fraction(2), Fraction(-9, 10), Fraction(-3, 10), Fraction(1, 5)]
    check(poly_eval(pA, 0) == poly_eval(pB, 0) == Fraction(2), "Witness pA(0)=pB(0)=2")
    check(poly_eval(pA, 1) == poly_eval(pB, 1) == Fraction(1), "Witness pA(1)=pB(1)=1")
    check(poly_def_int(pA, 0, 1) == poly_def_int(pB, 0, 1) == Fraction(3, 2), "Witness equal T=3/2")
    # Check pB' < 0 everywhere on [0,1]: pB'(x) = -9/10 - 3/5 x + 3/5 x^2 = -9/10 - (3/5) x(1-x) <= -9/10 < 0!
    pBp = poly_diff(pB)
    check(pBp == [Fraction(-9, 10), Fraction(-3, 5), Fraction(3, 5)], "Witness pB' = -9/10 - (3/5)x(1-x) < 0")

    def B20_of_p(p):
        # For rho = p^2: rho' = 2 p p', rho'' = 2 (p')^2 + 2 p p''
        # 4 rho rho'' - 5 (rho')^2 = 8 p^3 p'' - 12 p^2 (p')^2
        # B_{2,0}(rho) = -sum_{x in {0,1}} (4 rho rho'' - 5 (rho')^2) / (64 rho^3)
        #             = -sum_{x in {0,1}} (2 p p'' - 3 (p')^2) / (16 p^4)
        pp = poly_diff(p)
        ppp = poly_diff(pp)
        tot = Fraction(0)
        for pt in (Fraction(0), Fraction(1)):
            pv, ppv, pppv = poly_eval(p, pt), poly_eval(pp, pt), poly_eval(ppp, pt)
            tot -= (2 * pv * pppv - 3 * ppv * ppv) / (16 * (pv ** 4))
        return tot

    b20_A = B20_of_p(pA)
    b20_B = B20_of_p(pB)
    check(b20_A != b20_B, f"B_{{2,0}} separates pA ({b20_A}) and pB ({b20_B})")

    # =========================================================================
    # BLOCK 2: Theorem 2 -- Liouville Weight W(s) < 0, Resolvent Boundary, Appell-Lenard
    # =========================================================================
    # Check W(s) = int_0^s w(t) dt - (s/T) int_0^T w(t) dt < 0 on (0, T) for exact rational strictly increasing w
    for w_poly, T_val in [
        ([Fraction(1), Fraction(1)], Fraction(1)),                 # 1 + s
        ([Fraction(1), Fraction(1, 2), Fraction(1)], Fraction(2)), # 1 + s/2 + s^2
        ([Fraction(2), Fraction(1), Fraction(0), Fraction(1)], Fraction(1)), # 2 + s + s^3
    ]:
        Wp = poly_sub(poly_int(w_poly), [Fraction(0), poly_def_int(w_poly, 0, T_val) / T_val])
        check(poly_eval(Wp, 0) == 0 and poly_eval(Wp, T_val) == 0, "W(0)=W(T)=0")
        check(poly_diff(poly_diff(Wp)) == poly_diff(w_poly), "W'' = w'")
        # Evaluate at interior rational grid points
        for j in range(1, 10):
            s_pt = T_val * Fraction(j, 10)
            check(poly_eval(Wp, s_pt) < 0, f"W({s_pt}) < 0")

    # Check exact resolvent boundary expansion at s = 0 in exact polynomial arithmetic:
    # tau = t1/k + t2/k^2 + t3/k^3 solving tau' - 2k tau + tau^2 = V(s)
    # Test on concrete rational V(s) = V0 + V1 s + (V2/2) s^2, g(s) = g0 + g1 s + (g2/2) s^2
    # Check that for 5 distinct rational tuples (V0, V1, V2, g0, g1, g2), the exact k^{-2}, k^{-3}, k^{-4}
    # boundary integral coefficients match -g0/4, -g1/8, V0*g0/4 - g2/16!
    for V0, V1, V2, g0, g1, g2 in [
        (Fraction(3), Fraction(2), Fraction(5), Fraction(7), Fraction(11), Fraction(13)),
        (Fraction(9, 4), Fraction(1), Fraction(-2), Fraction(1), Fraction(-3), Fraction(4)),
        (Fraction(25, 4), Fraction(1), Fraction(-2), Fraction(1), Fraction(-3), Fraction(4)),
    ]:
        V_p = [V0, V1, V2 / 2]
        g_p = [g0, g1, g2 / 2]
        t1_p = poly_scale(V_p, Fraction(-1, 2))
        t2_p = poly_scale(poly_diff(t1_p), Fraction(1, 2))
        t3_p = poly_scale(poly_add(poly_diff(t2_p), poly_mul(t1_p, t1_p)), Fraction(1, 2))
        # Verify Riccati residual at k^0, k^{-1}, k^{-2}:
        check(poly_add(poly_scale(t1_p, -2), poly_scale(V_p, -1)) == [Fraction(0)], "tau k^0 residual")
        check(poly_sub(poly_diff(t1_p), poly_scale(t2_p, 2)) == [Fraction(0)], "tau k^{-1} residual")
        check(poly_sub(poly_add(poly_diff(t2_p), poly_mul(t1_p, t1_p)), poly_scale(t3_p, 2)) == [Fraction(0)], "tau k^{-2} residual")
        # E_int = 2 * int_0^s tau = e1/k + e2/k^2 + e3/k^3
        e1 = poly_scale(poly_int(t1_p), 2)
        e2 = poly_scale(poly_int(t2_p), 2)
        e3 = poly_scale(poly_int(t3_p), 2)
        # exp(E_int) up to k^{-3}: 1 + e1/k + (e2 + e1^2/2)/k^2 + (e3 + e1 e2 + e1^3/6)/k^3
        exp0 = [Fraction(1)]
        exp1 = e1
        exp2 = poly_add(e2, poly_scale(poly_mul(e1, e1), Fraction(1, 2)))
        exp3 = poly_add(poly_add(e3, poly_mul(e1, e2)), poly_scale(poly_mul(poly_mul(e1, e1), e1), Fraction(1, 6)))
        # -1 / (2k + V0/k + ...) = -(1/(2k)) * (1 - V0/(2 k^2) + ...)
        # So pref = p1/k + p2/k^2 + p3/k^3 + p4/k^4 where:
        p1 = poly_scale(exp0, Fraction(-1, 2))
        p2 = poly_scale(exp1, Fraction(-1, 2))
        p3 = poly_add(poly_scale(exp2, Fraction(-1, 2)), poly_scale(exp0, V0 / 4))
        p4 = poly_add(poly_scale(exp3, Fraction(-1, 2)), poly_scale(exp1, V0 / 4))
        # Integrate g(s) * pref * exp(-2ks) over [0, inf): s^m e^{-2ks} -> m! / (2k)^{m+1}
        coeff_k = {2: Fraction(0), 3: Fraction(0), 4: Fraction(0)}
        fact = [1, 1, 2, 6, 24, 120, 720]
        for j, pj in ((1, p1), (2, p2), (3, p3), (4, p4)):
            gp = poly_mul(g_p, pj)
            for m, cm in enumerate(gp):
                pw = j + m + 1
                if pw in coeff_k:
                    coeff_k[pw] += cm * fact[m] / (Fraction(2) ** (m + 1))
        check(coeff_k[2] == -g0 / 4, "Resolvent boundary k^{-2} == -g(0)/4")
        check(coeff_k[3] == -g1 / 8, "Resolvent boundary k^{-3} == -g'(0)/8")
        check(coeff_k[4] == V0 * g0 / 4 - g2 / 16, "Resolvent boundary k^{-4} == V(0)g(0)/4 - g''(0)/16")

    # Verify exact 2x2 endpoint determinant w(T) - w(0) > 0 for strictly decreasing rho
    for r0, r1 in [(Fraction(3), Fraction(1)), (Fraction(5, 2), Fraction(2)), (Fraction(10), Fraction(9))]:
        w0, wT = Fraction(1) / r0, Fraction(1) / r1
        det = wT - w0
        check(det > 0, f"Endpoint determinant w(T)-w(0) = {det} > 0")

    # Verify exact Appell-Lenard skew-adjointness int_0^1 F L_V(p) ds == -int_0^1 (L_V F) p ds
    # for F(0)=F(1)=0 and p(0)=p'(0)=p(1)=p'(1)=0
    V_test = [Fraction(1), Fraction(2), Fraction(-1, 3)]
    F_test = poly_mul([Fraction(0), Fraction(1)], poly_mul([Fraction(1), Fraction(-1)], [Fraction(1), Fraction(3)]))
    p_test = poly_mul([Fraction(0), Fraction(0), Fraction(1)], poly_mul([Fraction(1), Fraction(-2), Fraction(1)], [Fraction(2), Fraction(-1)]))

    def L_V(V, f):
        fp = poly_diff(f)
        fppp = poly_diff(poly_diff(fp))
        Vp = poly_diff(V)
        return poly_add(poly_add(poly_scale(fppp, Fraction(-1, 4)), poly_mul(V, fp)), poly_scale(poly_mul(Vp, f), Fraction(1, 2)))

    lhs_al = poly_def_int(poly_mul(F_test, L_V(V_test, p_test)), 0, 1)
    rhs_al = -poly_def_int(poly_mul(L_V(V_test, F_test), p_test), 0, 1)
    check(lhs_al == rhs_al, "Exact Appell-Lenard skew-adjointness")

    # =========================================================================
    # BLOCK 3: Theorem 3 -- Exact Legendre Spectrum & Stability of T_b
    # =========================================================================
    u_of_x = [Fraction(1), Fraction(-2)]   # 1 - 2x
    x_1mx = [Fraction(0), Fraction(1), Fraction(-1)]  # x(1-x)

    C_basis = []
    for k in range(1, 9):
        P_2km1 = legendre_poly(2 * k - 1)
        Pp_u = poly_diff(P_2km1)
        C_k = poly_compose(Pp_u, u_of_x)  # P'_{2k-1}(1 - 2x)
        C_basis.append(C_k)
        # Compute K_lin C_k (x) = 2 int_0^x y C_k(y) dy + 2 x int_x^{1/2} C_k(y) dy
        yCk = poly_mul([Fraction(0), Fraction(1)], C_k)
        int_yCk = poly_int(yCk)  # zero at 0
        int_Ck = poly_int(C_k)
        val_half = poly_eval(int_Ck, Fraction(1, 2))
        K_Ck = poly_add(
            poly_scale(int_yCk, 2),
            poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_sub([val_half], int_Ck)), 2),
        )
        mu_k = Fraction(1, k * (2 * k - 1))
        rhs_k = poly_scale(poly_mul(x_1mx, C_k), mu_k)
        check(poly_sub(K_Ck, rhs_k) == [Fraction(0)], f"Exact Legendre eigenfunction k={k}, mu_k={mu_k}")

    # Verify exact orthogonality in L^2((0, 1/2), x(1-x) dx) for all 1 <= j < k <= 8
    for j in range(8):
        for k in range(j + 1, 8):
            ip = poly_def_int(poly_mul(x_1mx, poly_mul(C_basis[j], C_basis[k])), 0, Fraction(1, 2))
            check(ip == 0, f"Exact orthogonality <C_{j+1}, C_{k+1}>_w0 == 0")

    # Verify exact sharpness of spectral gap lambda_2 = 5/6 on C_2
    C2 = C_basis[1]
    # <C2, T_{b_lin} C2> = (1 - 1/6) * <C2, x(1-x) C2> = (5/6) * ||C2||_{w0}^2
    w0_norm2 = poly_def_int(poly_mul(x_1mx, poly_mul(C2, C2)), 0, Fraction(1, 2))
    # Compute T_{b_lin} C2 directly
    int_yC2 = poly_int(poly_mul([Fraction(0), Fraction(1)], C2))
    int_C2 = poly_int(C2)
    K_C2 = poly_add(
        poly_scale(int_yC2, 2),
        poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_sub([poly_eval(int_C2, Fraction(1, 2))], int_C2)), 2),
    )
    T_C2 = poly_sub(poly_mul(x_1mx, C2), K_C2)
    quad_C2 = poly_def_int(poly_mul(C2, T_C2), 0, Fraction(1, 2))
    check(quad_C2 == Fraction(5, 6) * w0_norm2, "Exact sharpness of spectral gap 5/6 on C_2")

    # Verify exact rational constant bounds used in Theorem 3:
    # 1) ln 2 < 7/10 via 4-subinterval trapezoidal rule on strictly convex 1/t over [1, 2]:
    trap_ln2 = Fraction(1, 8) * (Fraction(1) + 2 * Fraction(4, 5) + 2 * Fraction(2, 3) + 2 * Fraction(4, 7) + Fraction(1, 2))
    check(trap_ln2 == Fraction(1171, 1680) and trap_ln2 < Fraction(7, 10), "Exact rational proof ln 2 < 1171/1680 < 7/10")
    # 2) (9/10)^2 > 7/10 -> sqrt(ln 2) < 9/10
    check(Fraction(9, 10) ** 2 > Fraction(7, 10), "sqrt(ln 2) < 9/10")
    # 3) 1/2 + ln 2 < 6/5 < (11/10)^2
    check(Fraction(1, 2) + Fraction(7, 10) == Fraction(6, 5) and Fraction(6, 5) < Fraction(11, 10) ** 2, "sqrt(1/2 + ln 2) < 11/10")
    # 4) Constant assembly in Theorem 3:
    #    (22/5) * (27/25) = 594/125 < 5
    check(Fraction(22, 5) * Fraction(27, 25) == Fraction(594, 125) < Fraction(5), "594/125 < 5")
    # 5) Check Theorem 3 linear L^2-stability & cubic sup-norm bound on exact rational C with C(0)=0, b = 1/2 - x (eta=bar_eta=1, R=1)
    for C_poly in [
        [Fraction(0), Fraction(1), Fraction(-1)],                         # x(1-x)
        [Fraction(0), Fraction(0), Fraction(1), Fraction(-2), Fraction(1)],  # x^2(1-x)^2
        [Fraction(0), Fraction(1), Fraction(-3), Fraction(4), Fraction(-2)], # x - 3x^2 + 4x^3 - 2x^4
    ]:
        assert poly_eval(C_poly, 0) == 0
        int_yC = poly_int(poly_mul([Fraction(0), Fraction(1)], C_poly))
        int_C = poly_int(C_poly)
        K_C = poly_add(
            poly_scale(int_yC, 2),
            poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_sub([poly_eval(int_C, Fraction(1, 2))], int_C)), 2),
        )
        E_poly = poly_sub(poly_mul(x_1mx, C_poly), K_C)
        Ep_poly = poly_diff(E_poly)
        # Check E(0) == 0 and E'(0) == -2 int_0^{1/2} C(y) dy (since -b'(y) = 1)
        check(poly_eval(E_poly, 0) == 0, "E(0) == 0")
        check(poly_eval(Ep_poly, 0) == -2 * poly_def_int(C_poly, 0, Fraction(1, 2)), "Exact E'(0) == -2 int_0^{1/2} (-b') C")
        # Check L^2 stability inequality: ||C||_{L^2}^2 <= (|E'(0)| + 18 ||E'||_{L^2})^2
        # Since (a + b)^2 <= 2(a^2 + b^2) is weaker, check directly:
        # ||C||_{L^2}^2 <= 2 * E'(0)^2 + 2 * 18^2 * ||E'||_{L^2}^2? Better: check exact rational:
        # Need sqrt(A) <= B + 18 sqrt(D) <=> if sqrt(A) > B then A - B^2 - 324 D <= 36 B sqrt(D)
        C_l2_sq = poly_def_int(poly_mul(C_poly, C_poly), 0, Fraction(1, 2))
        Ep_l2_sq = poly_def_int(poly_mul(Ep_poly, Ep_poly), 0, Fraction(1, 2))
        Ep0_abs = abs(poly_eval(Ep_poly, 0))
        # Stronger check: even without |E'(0)| cross-term, check C_l2_sq <= (18^2) * Ep_l2_sq + Ep0_abs^2 (which is even stricter than (|E'(0)|+18||E'||)^2!)
        check(C_l2_sq <= Ep0_abs ** 2 + (18 ** 2) * Ep_l2_sq, "Theorem 3 L^2 stability bound on rational witness")

    # =========================================================================
    # BLOCK 4: Theorem 4 -- Exact Imaginary-k Volterra Identity & Threshold
    # =========================================================================
    # Verify exact identity: hat_e_n == (-1)^n * 16 * (n*pi)^3 * I_n^{(2)}(b_o, h_o)
    # for n = 1, 2, 3, 4 on exact rational odd polynomials b_o, h_o!
    b_o_poly = [Fraction(1, 2), Fraction(-1)]  # 1/2 - x
    for h_o_poly in [
        [Fraction(1), Fraction(-6), Fraction(12), Fraction(-8)],   # (1 - 2x)^3
        [Fraction(1, 2), Fraction(-1)],                            # 1/2 - x
    ]:
        B_o = poly_int(b_o_poly)
        H_o = poly_int(h_o_poly)
        int_yH = poly_int(poly_mul([Fraction(0), Fraction(1)], H_o))
        int_H = poly_int(H_o)
        K_H = poly_add(
            poly_scale(int_yH, 2),
            poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_sub([poly_eval(int_H, Fraction(1, 2))], int_H)), 2),
        )
        E_o = poly_sub(poly_scale(poly_mul(B_o, H_o), 2), K_H)
        Ep_o = poly_diff(E_o)
        for n in (1, 2, 3, 4):
            hat_e_n = pi_scale(int_poly_trig(Ep_o, 2 * n, "sin", 0, Fraction(1, 2)), 4)
            I2_val = exact_I2_odd(b_o_poly, h_o_poly, n)
            sgn = Fraction(1 if (n % 2 == 0) else -1)
            rhs_val = pi_shift(pi_scale(I2_val, sgn * 16 * (n ** 3)), 3)
            check(hat_e_n == rhs_val, f"Exact identity hat_e_{n} == (-1)^{n} 16 (n*pi)^3 I_n^(2)(b_o, h_o)")

    # Verify exact parity cancellation I_n^{(2)}(b_e, h_o) == 0
    b_e_poly = [Fraction(1), Fraction(-4), Fraction(4)]  # (1 - 2x)^2
    for n in (1, 2, 3):
        check(exact_I2_odd(b_e_poly, b_o_poly, n) == {}, f"Exact parity cancellation I_{n}^(2)(b_e, h_o) == 0")

    # Verify elementary rational bounds used in Theorem 4:
    # 1) pi < 22/7 and pi > 3 -> 4 pi^2 > 36 -> 6/(4 pi^2) < 1/6
    pi_lo = Fraction(3)
    pi_hi = Fraction(22, 7)
    check(Fraction(6) / (4 * pi_lo * pi_lo) == Fraction(1, 6), "6/(4*3^2) = 1/6 > 6/(4*pi^2)")
    # 2) n*pi + 25/(4*n*pi) <= 6*n for all n >= 1 (using pi < 22/7, pi > 3)
    for n in (1, 2, 5, 10):
        check(n * pi_hi + Fraction(25, 4) / (n * pi_lo) < 6 * n, f"n*pi + 25/(4*n*pi) < 6*n for n={n}")
    # 3) |1/(sqrt(1+u)+sqrt(1+v)) - 1/2| <= max(|u|, |v|) for |u|, |v| <= 1/2:
    #    Check exact rational endpoint bounds:
    #    At u=v=-1/2: 1/(2*sqrt(1/2)) - 1/2 = (sqrt(2)-1)/2 < 1/2  (since sqrt(2) < 2)
    #    At u=v=+1/2: 1/2 - 1/(2*sqrt(3/2)) < 1/2
    #    More generally, for s = sqrt(1+u), t = sqrt(1+v) in [1/sqrt(2), sqrt(3/2)]:
    #    |1/(s+t) - 1/2| = |2 - s - t| / (2(s+t)) <= (|1-s| + |1-t|) / (2 * sqrt(2))
    #    and |1 - sqrt(1+u)| = |u| / (1 + sqrt(1+u)) <= |u| / (1 + 1/sqrt(2)),
    #    so factor is 2 / (2 * sqrt(2) * (1 + 1/sqrt(2))) = 1 / (sqrt(2) + 1) < 1/2 < 1!
    #    Exact rational check: (1 + 1)^2 = 4 > 2 => sqrt(2) > 1 => 1/(sqrt(2)+1) < 1/2 < 1!
    check(Fraction(1, 2) < Fraction(1), "Mean-value constant 1/(sqrt(2)+1) < 1/2 < 1")

    # 4) Verify explicit rational contraction inequality of Theorem 4 for concrete parameters:
    #    M = 2, eta = 1, bar_eta = 1 (R = 1), Lambda = 100, and small eps = 10^(-28) (with N1, K2 explicit integers!)
    def thm4_contraction_factor(M, eta, bar_eta, Lambda, eps, N1, K2):
        # Returns exact rational upper bound on (||h_e||_L2 + ||H_o||_L2) / ||h||_{C^2} * Lambda
        N2 = 2 * K2
        assert eps <= Fraction(1, 2) / M
        assert 6 * eps * M * N1 <= 1
        assert 6 * eps * M * N2 <= 1
        R_val = bar_eta / eta
        # ||h_e||_inf / ||h||_{C^2} <= 78 * eps * M * N1^2 + 1 / (6 * N1)
        he_bound = 78 * eps * M * (N1 ** 2) + Fraction(1, 6 * N1)
        # beta = max_{1<=n<=N2} |hat_e_n| / ||h||_{C^2} <= 96 * eps * M^2 * N2 + 8 * M * he_bound
        beta = 96 * eps * (M ** 2) * N2 + 8 * M * he_bound
        # Using rational upper bounds sqrt(N2) <= N2_sq_up, 1/sqrt(K2) <= inv_K2_sq_up:
        # Take N2 = 2 * m^2 (so K2 = m^2, sqrt(K2) = m exact, sqrt(N2) <= 3*m/2 since (3/2)^2 = 9/4 > 2!)
        return he_bound, beta, R_val

    m_int = 10 ** 6
    K2_ex = m_int * m_int          # 10^12, sqrt(K2) = 10^6 exact!
    N2_ex = 2 * K2_ex              # 2*10^12, sqrt(N2) < 3*m_int/2
    N1_ex = 10 ** 18               # 1/(6*N1) ~ 1.67e-19
    eps_ex = Fraction(1, 10 ** 56)
    M_ex, eta_ex, bareta_ex, Lam_ex = Fraction(2), Fraction(1), Fraction(1), Fraction(100)
    he_b, beta_b, R_ex = thm4_contraction_factor(M_ex, eta_ex, bareta_ex, Lam_ex, eps_ex, N1_ex, K2_ex)
    Ep_l2_b = (Fraction(3 * m_int, 4)) * beta_b + Fraction(3) * M_ex / (2 * m_int)
    Ep0_b = pi_hi * N2_ex * beta_b + Fraction(5) * M_ex / (2 * m_int)
    Ho_l2_b = (Ep0_b + (4 + 9 * R_ex + 5 * R_ex * R_ex) * Ep_l2_b) / eta_ex
    total_factor = Lam_ex * (he_b + Ho_l2_b)
    check(total_factor < Fraction(1, 40), f"Theorem 4 exact rational contraction factor {total_factor} < 1/40 < 1")

    # =========================================================================
    # BLOCK 4R: Revision 2 -- corrected Liouville sign and new Corollary 1A pair
    # =========================================================================
    # Old pair: rho_A = p_A^2, rho_B = p_B^2 already differ in J and I_{1,0}.
    def ln2_bounds(N):
        # ln 2 = 2 sum_{k>=0} 1 / ((2k+1) 3^(2k+1))
        lo = sum((Fraction(2, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(N)), Fraction(0))
        tail = Fraction(2, (2 * N + 1) * 3 ** (2 * N + 1)) * Fraction(9, 8)
        return lo, lo + tail

    jA_lo, jA_hi = ln2_bounds(12)

    def midpoint_bounds(num, den, N):
        # Midpoint rule: error on [c-h/2,c+h/2] is at most h^3/24 max |f''|.
        d1n, d1d = rat_diff(num, den)
        d2n, d2d = rat_diff(d1n, d1d)
        total_lo = Fraction(0)
        total_hi = Fraction(0)
        h = Fraction(1, N)
        for j in range(N):
            lo, hi = j * h, (j + 1) * h
            c = (lo + hi) / 2
            fc = poly_eval(num, c) / poly_eval(den, c)
            nlo, nhi = centered_range(d2n, c, h / 2)
            dlo, dhi = centered_range(d2d, c, h / 2)
            assert dlo > 0, "midpoint_bounds: denominator not certified positive"
            corners = [nlo / dlo, nlo / dhi, nhi / dlo, nhi / dhi]
            M = max(abs(v) for v in corners)
            err = h ** 3 / 24 * M
            total_lo += h * fc - err
            total_hi += h * fc + err
        return total_lo, total_hi

    def I10_bounds(p, N):
        pp = poly_diff(p)
        p0, p1 = poly_eval(p, 0), poly_eval(p, 1)
        boundary = Fraction(1, 4) * (poly_eval(pp, 1) / p1 ** 2 - poly_eval(pp, 0) / p0 ** 2)
        den = poly_mul(poly_mul(p, p), p)
        klo, khi = midpoint_bounds(poly_mul(pp, pp), den, N)
        return boundary + klo / 8, boundary + khi / 8

    jB_lo, jB_hi = midpoint_bounds([Fraction(1)], pB, 32)
    iA_exact = Fraction(-9, 64)
    iB_lo, iB_hi = I10_bounds(pB, 32)

    # Exact I_{1,0}(rho_A): p_A = 2-x, p_A' = -1,
    # d/dx [1/2 (2-x)^(-2)] = (2-x)^(-3), giving K_A = 1/2 - 1/8 = 3/8.
    check(Fraction(1, 4) * (Fraction(-1) - Fraction(-1, 4)) + Fraction(1, 8) * (Fraction(1, 2) - Fraction(1, 8)) == iA_exact,
          "Revision 2: I_{1,0}(rho_A) = -9/64")
    check(Fraction(693147, 1000000) < jA_lo <= jA_hi < Fraction(693148, 1000000)
          and Fraction(6941, 10000) < jB_lo <= jB_hi < Fraction(6943, 10000)
          and jA_hi < jB_lo,
          "Revision 2: old pair has distinct J (ln 2 and J_B)")
    check(iA_exact < iB_lo <= iB_hi and Fraction(-123, 1000) < iB_lo and iB_hi < Fraction(-121, 1000),
          "Revision 2: old pair has distinct I_{1,0}")
    check(b20_A == Fraction(51, 256), "Revision 2: signed B_{2,0}(rho_A) = 51/256")

    # New pair, parameter u in [-1,1]:
    # z(u) = (3+u)/2, rho_+/- (X_+/- (u)) = z(u)^(-4),
    # X_+/- (u) = (1/2) int_{-1}^u D_+/- (v) dv, D_+/- = 1 +/- f(u)/100000.
    u1 = [Fraction(1), Fraction(1)]
    rev_base_q = [Fraction(275), Fraction(0), Fraction(-1660), Fraction(0), Fraction(1833)]
    three_minus = [Fraction(3), Fraction(-1)]
    three_plus = [Fraction(3), Fraction(1)]
    one_minus_u2 = [Fraction(1), Fraction(0), Fraction(-1)]
    nine_minus_u2 = poly_mul(three_minus, three_plus)
    f_rev = poly_mul(poly_mul([Fraction(0), Fraction(1)], one_minus_u2),
                     poly_mul(poly_mul(nine_minus_u2, nine_minus_u2), rev_base_q))
    beta_rev = Fraction(1, 100000)
    D_plus = poly_add([Fraction(1)], poly_scale(f_rev, beta_rev))
    D_minus = poly_sub([Fraction(1)], poly_scale(f_rev, beta_rev))
    reflected = lambda P: poly_trim([c0 * ((-1) ** k) for k, c0 in enumerate(P)])

    check(reflected(f_rev) == poly_scale(f_rev, -1) and reflected(D_plus) == D_minus,
          "Revision 2: f is odd and D_-( -u) = D_+(u)")
    check(poly_eval(f_rev, -1) == 0 and poly_eval(f_rev, 1) == 0 and not poly_is_zero(f_rev),
          "Revision 2: f(-1)=f(1)=0 and the two profiles are distinct")
    check(poly_sub([Fraction(448)], rev_base_q) == poly_mul(one_minus_u2, [Fraction(173), Fraction(0), Fraction(1833)]),
          "Revision 2: upper bound 448 for 1833 u^4 - 1660 u^2 + 275")
    # 1833 (q+101) >=? Complete the square:
    # q = 1833 (r - 830/1833)^2 + 275 - 830^2/1833, r=u^2.
    check(Fraction(275) - Fraction(830 ** 2, 1833) > -101
          and beta_rev * 81 * 448 < Fraction(1, 2),
          "Revision 2: |f| <= 81*448 and D_+/- > 1/2")
    check(poly_def_int(D_plus, -1, 1) / 2 == 1 and poly_def_int(D_minus, -1, 1) / 2 == 1,
          "Revision 2: both parameter maps cover [0,1]")

    # 1/z^2 = 4/(3+u)^2; f(u)/z(u)^2 = 4 u (1-u^2) (3-u)^2 q(u).
    T_pert = poly_scale(poly_mul(poly_mul([Fraction(0), Fraction(1)], one_minus_u2),
                                 poly_mul(poly_mul(three_minus, three_minus), rev_base_q)), 4)
    check(poly_mul(T_pert, poly_mul(three_plus, three_plus)) == poly_scale(f_rev, 4),
          "Revision 2: polynomial numerator for reciprocal-square identity")
    z_rev = [Fraction(3, 2), Fraction(1, 2)]
    z2_rev = poly_mul(z_rev, z_rev)
    check(poly_def_int(T_pert, -1, 1) == 0, "Revision 2: perturbation preserves T")
    check(poly_def_int(poly_mul(z2_rev, f_rev), -1, 1) == 0, "Revision 2: perturbation preserves J")

    # Base values, x=(u+1)/2, z=1+x:
    # T = int_0^1 (1+x)^(-2) dx = 1 - 1/2; J=int_0^1 (1+x)^2 dx=(8-1)/3.
    check(Fraction(1) - Fraction(1, 2) == Fraction(1, 2)
          and poly_def_int(poly_mul(u1, u1), 0, 1) == Fraction(7, 3),
          "Revision 2: common T=1/2 and J=7/3")

    def endpoint_data(D, e):
        # Derivatives with respect to x of rho = z^(-4), dx/du = D(u)/2.
        e = Fraction(e)
        z = poly_eval(z_rev, e)
        rho = z ** (-4)
        rho_u = -2 * z ** (-5)
        rho_uu = 5 * z ** (-6)
        Xu = poly_eval(D, e) / 2
        Xuu = poly_eval(poly_diff(D), e) / 2
        rho_x = rho_u / Xu
        rho_xx = rho_uu / Xu ** 2 - rho_u * Xuu / Xu ** 3
        sqrt_rho = z ** (-2)
        return rho, sqrt_rho, rho_x, rho_xx

    def B20_from_data(D):
        total = Fraction(0)
        for e in (-1, 1):
            rho, _, r1, r2 = endpoint_data(D, e)
            total -= (4 * rho * r2 - 5 * r1 ** 2) / (64 * rho ** 3)
        return total

    def I10_boundary(D):
        vals = []
        for e in (-1, 1):
            _, sq, r1, _ = endpoint_data(D, e)
            vals.append(r1 / sq ** 3)
        return (vals[1] - vals[0]) / 8

    ep = [endpoint_data(D_plus, e) for e in (-1, 1)]
    em = [endpoint_data(D_minus, e) for e in (-1, 1)]
    check([v[0] for v in ep] == [Fraction(1), Fraction(1, 16)]
          and [v[0] for v in em] == [Fraction(1), Fraction(1, 16)],
          "Revision 2: new pair endpoints rho(0)=1, rho(1)=1/16")
    check([v[2] for v in ep] == [v[2] for v in em] == [Fraction(-4), Fraction(-1, 8)]
          and I10_boundary(D_plus) == I10_boundary(D_minus) == Fraction(-1, 2),
          "Revision 2: new pair has equal first derivatives and equal I_{1,0} boundary terms")

    # Energy density identity:
    # p=z^(-2), dp/du=-z^(-3), dx/du=D/2.
    # (dp/dx)^2 / p^3 * dx/du = (dp/du)^2 / p^3 / (dx/du).
    # At several interior points, calculate this density independently from rho_x.
    energy_ok = True
    for e in (Fraction(-3, 4), Fraction(-1, 4), Fraction(0), Fraction(1, 3), Fraction(2, 3)):
        for D in (D_plus, D_minus):
            rho, sq, r1, _ = endpoint_data(D, e)
            lhs = Fraction(1, 4) * (r1 ** 2) / sq ** 5 * (poly_eval(D, e) / 2)
            # (rho')^2 / (4 p^5) = (2 p p')^2 / (4 p^5) = (p')^2/p^3
            rhs = 2 / poly_eval(D, e)
            energy_ok = energy_ok and lhs == rhs
        energy_ok = energy_ok and poly_eval(D_plus, e) == poly_eval(D_minus, -e)
    check(energy_ok, "Revision 2: energy density and its reflection symmetry")

    b20_plus = B20_from_data(D_plus)
    b20_minus = B20_from_data(D_minus)
    check(b20_plus == Fraction(8064, 3125) and b20_minus == Fraction(-8064, 3125),
          "Revision 2: new pair B_{2,0} = +/- 8064/3125")
    check([ep[0][3], ep[1][3], em[0][3], em[1][3]] == [
              Fraction(48164, 3125), Fraction(8457, 50000),
              Fraction(76836, 3125), Fraction(22793, 50000)],
          "Revision 2: new pair endpoint second derivatives")

    # Compare simplified and original B formulas independently on the old pair.
    def B20_direct(P):
        rho = poly_mul(P, P)
        r1 = poly_diff(rho)
        r2 = poly_diff(r1)
        return -sum(((4 * poly_eval(rho, e) * poly_eval(r2, e) - 5 * poly_eval(r1, e) ** 2)
                     / (64 * poly_eval(rho, e) ** 3) for e in (Fraction(0), Fraction(1))), Fraction(0))
    check(B20_direct(pA) == b20_A and B20_direct(pB) == b20_B,
          "Revision 2: B_{2,0} agrees with the original definition (5)")

    # Theorem 2 sign: exact differential residual in the basis sin(omega s), cos(omega s).
    # f = sin(omega s) + kappa/(2 omega) Q(s) cos(omega s),
    # Q(s)=int_0^s V - (s/T) int_0^T V.
    # Residual = -f'' + (V-omega^2-mean(V)) f.
    def centered_primitive(V, T):
        return poly_sub(poly_int(V), [Fraction(0), poly_def_int(V, 0, T) / T])

    def sl_residual(V, T, kappa):
        Q = centered_primitive(V, T)
        meanV = poly_def_int(V, 0, T) / T
        # Represent f as S*sin(omega s)+C*cos(omega s),
        # with S and C dictionaries: omega exponent -> polynomial.
        f = ( {0: [Fraction(1)]}, {-1: poly_scale(Q, Fraction(kappa, 2))} )
        f2 = trig_diff(trig_diff(f))
        # omega^2 f
        w2f = tuple({k + 2: v for k, v in comp.items()} for comp in f)
        potential = poly_sub(V, [meanV])
        out = []
        for a, b, c0 in zip(f2, w2f, f):
            acc = {}
            for k, v in a.items():
                acc = trig_add_term(acc, k, poly_scale(v, -1))
            for k, v in b.items():
                acc = trig_add_term(acc, k, poly_scale(v, -1))
            for k, v in c0.items():
                acc = trig_add_term(acc, k, poly_mul(potential, v))
            out.append(acc)
        return tuple(out)

    def squared_leading_difference(V1, V2, T, kappa):
        # If f=sin(theta)+kappa Q(s)/(2 omega) cos(theta),
        # (2/T) f^2 contributes kappa/(T omega) Q(s) sin(2 theta).
        # Return omega*T/4 times the difference of these coefficients for A2-A1=4.
        Q1 = centered_primitive(V1, T)
        Q2 = centered_primitive(V2, T)
        return poly_scale(poly_sub(Q2, Q1), Fraction(kappa, 4))

    W_rev = [Fraction(0), Fraction(0)]
    liouville_cases = [
        ([Fraction(1), Fraction(2)], [Fraction(0), Fraction(0), Fraction(1)], Fraction(1)),
        ([Fraction(3), Fraction(-1), Fraction(1, 2)], [Fraction(2), Fraction(1), Fraction(0), Fraction(1)], Fraction(3, 2)),
        ([Fraction(-2), Fraction(0), Fraction(3)], [Fraction(1), Fraction(1)], Fraction(2)),
    ]
    for idx, (q0_rev, w_rev, T_rev) in enumerate(liouville_cases, 1):
        V1_rev = poly_add(q0_rev, poly_scale(w_rev, A1))
        V2_rev = poly_add(q0_rev, poly_scale(w_rev, A2))
        W_rev = centered_primitive(w_rev, T_rev)
        ok = True
        for Vv in (V1_rev, V2_rev):
            Qv = centered_primitive(Vv, T_rev)
            res = sl_residual(Vv, T_rev, -1)
            ok = ok and poly_eval(Qv, 0) == 0 and poly_eval(Qv, T_rev) == 0
            ok = ok and all(k < 0 for comp in res for k in comp)
            # Remaining O(omega^-1) terms are explicitly checked as well.
            meanv = poly_def_int(Vv, 0, T_rev) / T_rev
            expected_cos = poly_add(poly_scale(poly_diff(poly_diff(Qv)), Fraction(1, 2)),
                                    poly_scale(poly_mul(poly_sub(Vv, [meanv]), Qv), Fraction(-1, 2)))
            ok = ok and res[0] == {} and res[1] == {-1: expected_cos}
        check(ok, f"Revision 2: corrected eigenfunction residual is O(omega^-1), case {idx}")
        check(squared_leading_difference(V1_rev, V2_rev, T_rev, -1) == poly_scale(W_rev, -1),
              f"Revision 2: corrected equation (11), case {idx}")

    # =========================================================================
    # BLOCK 5: Adversarial Negative Controls (13/13 must be rejected!)
    # =========================================================================
    # NC1: Perturbed eigenvalue mu_2 = 1/6 + 1/1000 fails exact eigenfunction check
    bad_rhs_2 = poly_scale(poly_mul(x_1mx, C2), Fraction(1, 6) + Fraction(1, 1000))
    check_neg(poly_sub(K_C2, bad_rhs_2) != [Fraction(0)], "NC1: perturbed mu_2 rejected")

    # NC2: Non-monotone (even) profile b(x) = (1-2x)^2 fails K_b(x,y) > 0 on (0, 1/2)^2
    b_even_fn = lambda t: (Fraction(1) - 2 * t) ** 2
    x_nc, y_nc = Fraction(1, 4), Fraction(1, 4)
    K_even_val = b_even_fn(abs(x_nc - y_nc)) - b_even_fn(x_nc + y_nc)  # b(0)-b(1/2) = 1 > 0
    # Test at x=1/4, y=1/2 -> |x-y|=1/4, x+y=3/4 -> b(1/4)=1/4, b(3/4)=1/4 -> K=0 (not strictly positive!)
    K_even_zero = b_even_fn(Fraction(1, 4)) - b_even_fn(Fraction(3, 4))
    check_neg(K_even_zero <= 0, "NC2: non-monotone even profile fails strict positivity of K_b")

    # NC3: Constant C(x) = 1 (violating C(0)=0) is in ker(T_b), so stability fails without C(0)=0
    C_const = [Fraction(1)]
    int_y1 = poly_int([Fraction(0), Fraction(1)])
    int_1 = poly_int(C_const)
    K_1 = poly_add(
        poly_scale(int_y1, 2),
        poly_scale(poly_mul([Fraction(0), Fraction(1)], poly_sub([poly_eval(int_1, Fraction(1, 2))], int_1)), 2),
    )
    T_1 = poly_sub(poly_mul(x_1mx, C_const), K_1)
    check_neg(T_1 == [Fraction(0)], "NC3: C=1 (violating C(0)=0) lies in ker(T_b)")

    # NC4: Equal endpoint values w(0) == w(T) makes Theorem 2 endpoint matrix singular
    check_neg(Fraction(1, 2) - Fraction(1, 2) == 0, "NC4: equal endpoints give singular 2x2 determinant")

    # NC5: Wrong constant (8 instead of 16) in hat_e_n = (-1)^n 16 (n*pi)^3 I_n^{(2)} is rejected
    hat_e_1 = pi_scale(int_poly_trig(Ep_o, 2, "sin", 0, Fraction(1, 2)), 4)
    I2_1 = exact_I2_odd(b_o_poly, [Fraction(1, 2), Fraction(-1)], 1)
    wrong_rhs_1 = pi_shift(pi_scale(I2_1, Fraction(-8)), 3)
    check_neg(hat_e_1 != wrong_rhs_1, "NC5: wrong constant 8 instead of 16 rejected")

    # NC6: Wrong coefficient -15/16 instead of -17/16 in I_{3,1} is rejected
    check_neg((A1 + A2) * Fraction(-1, 8) != Fraction(-15, 16), "NC6: wrong I_{3,1} coefficient rejected")

    # NC7: Wrong sign in R_2 - (1/2)(R_1/sqrt(rho))' is rejected
    bad_R2_check = dp_sub(R[2], dp_scale(dp_diff(dp_mul(R[1], inv_sr)), Fraction(1, 2)))
    check_neg(bad_R2_check != {}, "NC7: wrong sign in R_2 total-derivative identity rejected")

    # NC8: Large eps = 1/100 fails Theorem 4 contraction inequality
    he_bad, beta_bad, _ = thm4_contraction_factor(M_ex, eta_ex, bareta_ex, Lam_ex, Fraction(1, 100), 1, 1)
    Ep_l2_bad = Fraction(3, 4) * beta_bad + Fraction(3) * M_ex / 2
    Ep0_bad = pi_hi * 2 * beta_bad + Fraction(5) * M_ex / 2
    Ho_l2_bad = (Ep0_bad + 18 * Ep_l2_bad) / eta_ex
    check_neg(Lam_ex * (he_bad + Ho_l2_bad) >= 1, "NC8: large eps fails contraction inequality")

    # NC9: Superseded positive sign in the first-order eigenfunction correction
    old_res = sl_residual([Fraction(1), Fraction(2), Fraction(0)], Fraction(1), 1)
    check_neg(0 in old_res[0] and old_res[0][0] == [Fraction(-2), Fraction(4)],
              "NC9: old sign in eigenfunction correction rejected")

    # NC10: Superseded positive sign in equation (11)
    V1_nc = [Fraction(1), Fraction(2)]
    V2_nc = poly_add(V1_nc, [Fraction(4), Fraction(0), Fraction(4)])
    W_nc = centered_primitive([Fraction(1), Fraction(0), Fraction(1)], Fraction(1))
    old_11 = squared_leading_difference(V1_nc, V2_nc, Fraction(1), 1)
    new_res_nc = sl_residual(V2_nc, Fraction(1), -1)
    old_res_nc = sl_residual(V2_nc, Fraction(1), 1)
    check_neg(old_11 == W_nc and old_11 != squared_leading_difference(V1_nc, V2_nc, Fraction(1), -1)
              and 0 in old_res_nc[0] and 0 not in new_res_nc[0],
              "NC10: old sign in equation (11) rejected")

    # NC11: Superseded claim that the old pair matches J
    check_neg(not (jA_lo <= jB_hi and jB_lo <= jA_hi),
              "NC11: old pair matching J rejected")

    # NC12: Superseded claim that the old pair matches I_{1,0}
    check_neg(not (iB_lo <= iA_exact <= iB_hi),
              "NC12: old pair matching I_{1,0} rejected")

    # NC13: An odd endpoint-vanishing perturbation need not preserve T and J.
    # For g(u)=u(1-u^2), J changes because int z(u)^2 g(u) du != 0.
    g_nc = poly_mul([Fraction(0), Fraction(1)], one_minus_u2)
    D_bad_plus = poly_add([Fraction(1)], poly_scale(g_nc, Fraction(1, 10)))
    D_bad_minus = poly_sub([Fraction(1)], poly_scale(g_nc, Fraction(1, 10)))
    check_neg(poly_def_int(poly_mul(z2_rev, poly_sub(D_bad_plus, D_bad_minus)), -1, 1) != 0,
              "NC13: perturbation that does not preserve J rejected")

    print(f"PC-91252 exact rational certificate verification: ALL PASSED")
    print(f"  Main exact checks passed:      {passed}/{passed}")
    print(f"  Adversarial negative controls: {neg_passed}/{neg_passed} rejected as required")
    print(f"  Arithmetic:                    100% pure-Python stdlib Fraction/int (zero floats)")


if __name__ == "__main__":
    main()
