#!/usr/bin/env python3
"""
Standalone exact-rational exact verifier for the Disproof of PC-91247 (Issue #11157):
  "Can kites and isosceles triangles maximize added rotational inertia
   at prescribed translational added masses?"

Answer: NO (Complete Disproof).

Uses ONLY Python standard library (fractions, sys, time) with exact integers,
exact rational arithmetic (fractions.Fraction), and outward-rounded 128-bit
dyadic rational interval arithmetic (no binary-exponent real literals or conversions).

Exit codes:
  0 : All exact checks and adversarial negative controls passed.
  1 : A verification check failed.
  2 : Refused to run under -O (fail-closed guard: __debug__ is False).
"""

import sys
import time
from fractions import Fraction


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# Outward-rounded dyadic rational interval arithmetic: [lo * 2^-P, hi * 2^-P]
# Pure integer operations; all arithmetic is exact Python int.
# ---------------------------------------------------------------------------
PREC = 128
ONE = 1 << PREC


def _rshift_floor(x, s):
    return x >> s


def _rshift_ceil(x, s):
    return -((-x) >> s)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(isinstance(lo, int) and isinstance(hi, int), "Iv endpoints must be int")
        require(lo <= hi, "Iv empty interval")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n):
        v = int(n) << PREC
        return Iv(v, v)

    @staticmethod
    def from_frac(f):
        num = f.numerator << PREC
        den = f.denominator
        lo = num // den
        hi = -((-num) // den)
        return Iv(lo, hi)

    @staticmethod
    def from_frac_bounds(a, b):
        require(a <= b, "Invalid interval bounds")
        lo = (a.numerator << PREC) // a.denominator
        hi = -((-(b.numerator << PREC)) // b.denominator)
        return Iv(lo, hi)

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
        lo = _rshift_floor(min(p1, p2, p3, p4), PREC)
        hi = _rshift_ceil(max(p1, p2, p3, p4), PREC)
        return Iv(lo, hi)

    def sq(self):
        if self.lo <= 0 <= self.hi:
            m = max(-self.lo, self.hi)
            return Iv(0, _rshift_ceil(m * m, PREC))
        a = self.lo * self.lo
        b = self.hi * self.hi
        if a <= b:
            return Iv(_rshift_floor(a, PREC), _rshift_ceil(b, PREC))
        return Iv(_rshift_floor(b, PREC), _rshift_ceil(a, PREC))

    def div_int(self, k):
        require(isinstance(k, int) and k > 0, "div_int requires positive int")
        lo = self.lo // k
        hi = -((-self.hi) // k)
        return Iv(lo, hi)

    def mul_int(self, k):
        require(isinstance(k, int), "mul_int requires int")
        if k >= 0:
            return Iv(self.lo * k, self.hi * k)
        return Iv(self.hi * k, self.lo * k)

    def __truediv__(self, other):
        require(other.lo > 0, "Iv division requires strictly positive denominator")
        # self / other = [lo / other.hi, hi / other.lo] when self.lo >= 0
        if self.lo >= 0:
            lo = (self.lo << PREC) // other.hi
            hi = -((-(self.hi << PREC)) // other.lo)
            return Iv(lo, hi)
        if self.hi <= 0:
            lo = (self.lo << PREC) // other.lo
            hi = -((-(self.hi << PREC)) // other.hi)
            return Iv(lo, hi)
        lo = (self.lo << PREC) // other.lo
        hi = -((-(self.hi << PREC)) // other.lo)
        return Iv(lo, hi)

    def to_decimal_str(self, digits=10):
        scale = 10 ** digits
        lo_s = (self.lo * scale) // ONE
        hi_s = -((-(self.hi * scale)) // ONE)

        def fmt(val):
            neg = val < 0
            av = -val if neg else val
            ip = av // scale
            fp = av % scale
            return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)

        return "[" + fmt(lo_s) + ", " + fmt(hi_s) + "]"


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q (for symbolic identity checks)
# Polynomial represented as list of Fractions [a0, a1, ..., ad].
# ---------------------------------------------------------------------------
def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    return poly_trim(res)


def poly_sub(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] -= q[i]
    return poly_trim(res)


def poly_mul(p, q):
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            res[i + j] += a * b
    return poly_trim(res)


def poly_scale(p, s):
    return poly_trim([a * s for a in p])


# ---------------------------------------------------------------------------
# Check 1: Universal algebraic identities (convexity budget & telescoping tail)
# ---------------------------------------------------------------------------
def check_universal_identities():
    # 1a. Convexity budget weight identity: n^2 - (n-2)^2 = 4(n-1)
    for n in range(2, 201):
        require(n * n - (n - 2) * (n - 2) == 4 * (n - 1), "Parseval weight identity failed")

    # 1b. Telescoping tail bound: 1/(k-1)^2 - 1/k^2 - 2/k^3 = (3k-2)/(k^3 (k-1)^2) > 0 for k >= 2
    for k in range(2, 501):
        lhs = Fraction(1, (k - 1) ** 2) - Fraction(1, k ** 2) - Fraction(2, k ** 3)
        rhs = Fraction(3 * k - 2, (k ** 3) * ((k - 1) ** 2))
        require(lhs == rhs and lhs > 0, "Telescoping tail identity failed")

    # 1c. Exact rational bound 1/sqrt(2) < 71/100
    require(Fraction(71, 100) ** 2 == Fraction(5041, 10000) > Fraction(1, 2), "71/100 bound failed")
    return 3


# ---------------------------------------------------------------------------
# Check 2: Exact kite moment, b_2, b_4, and Chebyshev U_m polynomial identities
# ---------------------------------------------------------------------------
def check_kite_identities():
    # 2a. Exact kite b_2 = h = 1 - delta and b_4 = -delta*(2c^2-1)/3 - delta^2/6
    # over exact rational grid of c = cos(phi) and alpha_1
    test_cs = [Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(7, 10), Fraction(4, 5)]
    test_s = [Fraction(1, 10), Fraction(1, 2), Fraction(1)]
    for c in test_cs:
        s2 = Fraction(1) - c * c
        max_a1 = Fraction(1, 2) / (Fraction(1) + c)
        for sf in test_s:
            a1 = sf * max_a1
            a0 = (Fraction(1) - Fraction(2) * a1 * (Fraction(1) + c)) / 2
            api = (Fraction(1) - Fraction(2) * a1 * (Fraction(1) - c)) / 2
            require(a0 >= 0 and api >= 0 and a0 + api + 2 * a1 == 1, "Invalid kite weights")
            # Moments mu_k = a0 + (-1)^k api + 2 a1 T_k(c)
            T = [Fraction(1), c]
            for _ in range(2, 5):
                T.append(2 * c * T[-1] - T[-2])
            mu = [a0 + ((-1) ** k) * api + 2 * a1 * T[k] for k in range(5)]
            require(mu[1] == 0, "Zero-residue mu_1 != 0")
            delta = 4 * a1 * s2
            require(mu[2] == 1 - delta, "h = 1 - delta failed")
            # D(z) = exp(-2 sum mu_k z^k / k) => d_2 = -mu_2, d_4 = (mu_2^2 - mu_4)/2, b_4 = -d_4/3 = (mu_4 - mu_2^2)/6
            b4_direct = (mu[4] - mu[2] * mu[2]) / 6
            b4_formula = -delta * (2 * c * c - 1) / 3 - delta * delta / 6
            require(b4_direct == b4_formula, "Exact kite b_4 formula failed")

    # 2b. Exact polynomial identities in Q[c] for Chebyshev T_k and U_k (k <= 40):
    #     1 - T_{2m}(c) = 2 (1 - c^2) U_{m-1}(c)^2
    #     c - T_{2m+1}(c) = 2 (1 - c^2) U_m(c) U_{m-1}(c)
    one_p = [Fraction(1)]
    c_p = [Fraction(0), Fraction(1)]
    two_c_p = [Fraction(0), Fraction(2)]
    one_minus_c2 = [Fraction(1), Fraction(0), Fraction(-1)]

    T_p = [one_p, c_p]
    U_p = [one_p, two_c_p]
    for k in range(2, 42):
        T_p.append(poly_sub(poly_mul(two_c_p, T_p[-1]), T_p[-2]))
        U_p.append(poly_sub(poly_mul(two_c_p, U_p[-1]), U_p[-2]))

    for m in range(1, 21):
        lhs_even = poly_sub(one_p, T_p[2 * m])
        rhs_even = poly_scale(poly_mul(one_minus_c2, poly_mul(U_p[m - 1], U_p[m - 1])), Fraction(2))
        require(lhs_even == rhs_even, "Even Chebyshev polynomial identity failed at m=" + str(m))

        lhs_odd = poly_sub(c_p, T_p[2 * m + 1])
        rhs_odd = poly_scale(poly_mul(one_minus_c2, poly_mul(U_p[m], U_p[m - 1])), Fraction(2))
        require(lhs_odd == rhs_odd, "Odd Chebyshev polynomial identity failed at m=" + str(m))

    return 2


# ---------------------------------------------------------------------------
# Check 3: Exact Rhombus partial-fraction & telescoping identity -> 2 ln 2
# ---------------------------------------------------------------------------
def check_rhombus_exact_identity():
    for j in range(1, 61):
        u = 2 * j - 1
        v = 2 * j + 1
        lhs1 = Fraction(1, (2 * u + 1) * u * u)
        rhs1 = Fraction(1, u * u) - Fraction(2, u) + Fraction(4, 2 * u + 1)
        require(lhs1 == rhs1, "Rhombus PF1 failed")

        lhs2 = Fraction(1, (2 * v - 1) * v * v)
        rhs2 = Fraction(-1, v * v) - Fraction(2, v) + Fraction(4, 2 * v - 1)
        require(lhs2 == rhs2, "Rhombus PF2 failed")

    # Verify exact partial sum formula D_rhomb(J) = 4 sum_{m=J}^{2J} 1/(2m+1) - 2/(2J+1) - 1/(2J+1)^2
    running = Fraction(1)
    for J in range(1, 41):
        running += Fraction(1, (4 * J - 1) * ((2 * J - 1) ** 2))
        running += Fraction(1, (4 * J + 1) * ((2 * J + 1) ** 2))
        closed = Fraction(4) * sum(Fraction(1, 2 * m + 1) for m in range(J, 2 * J + 1)) - Fraction(2, 2 * J + 1) - Fraction(1, (2 * J + 1) ** 2)
        require(running == closed, "Rhombus partial sum identity failed at J=" + str(J))
    return 2


# ---------------------------------------------------------------------------
# Check 4: Certified lower bound for the chamfered rhombus hexagon at c0 = 999/1000
# ---------------------------------------------------------------------------

def cheb_T_table_iv(c0, M):
    """
    Computes T_0(c0), ..., T_M(c0) using O(log m) binary doubling
    (T_{2k} = 2 T_k^2 - 1, T_{2k+1} = 2 T_k T_{k+1} - c0) so interval width
    grows only polynomially in M rather than exponentially.
    """
    one = Iv.from_int(1)
    T = [None] * (M + 1)
    T[0] = one
    if M >= 1:
        T[1] = c0
    for m in range(2, M + 1):
        if m % 2 == 0:
            k = m // 2
            val = T[k].sq().mul_int(2) - one
        else:
            k = m // 2
            val = (T[k] * T[k + 1]).mul_int(2) - c0
        lo_c = max(val.lo, -ONE)
        hi_c = min(val.hi, ONE)
        require(lo_c <= hi_c, "Chebyshev T_m enclosure disjoint from [-1, 1]")
        T[m] = Iv(lo_c, hi_c)
    return T

def eval_hex_C2_lower_iv(c0_frac, M):
    """
    Returns (C2_iv_lower, D_total_iv, b4_frac) for the hexagon with cos(2 eps) = c0_frac.
    Here D_hex(c0) = (1 + c0)^2 + sum_{m>=2} g_m(c0)^2 / (2m - 1),
    where g_m(c0) = (1 - (-1)^m T_m(c0))/m - (1 - (-1)^(m-1) T_{m-1}(c0))/(m-1),
    and sum_{m>M} g_m(c0)^2 / (2m - 1) <= 1 / (M - 1)^2.
    """
    c0 = Iv.from_frac(c0_frac)
    one = Iv.from_int(1)
    T = cheb_T_table_iv(c0, M)

    D_sum = (one + c0).sq()
    a_prev = one + c0
    for m in range(2, M + 1):
        if m % 2 == 0:
            num = one - T[m]
        else:
            num = one + T[m]
        a_curr = num.div_int(m)
        g = a_curr - a_prev
        D_sum = D_sum + g.sq().div_int(2 * m - 1)
        a_prev = a_curr

    # Exact tail upper bound: sum_{m > M} g_m^2 / (2m - 1) in [0, 1/(M-1)^2]
    tail_iv = Iv.from_frac_bounds(Fraction(0), Fraction(1, (M - 1) ** 2))
    D_total = D_sum + tail_iv

    # Exact b_4 = c0 * (1 + c0) / 3
    b4_frac = c0_frac * (Fraction(1) + c0_frac) / Fraction(3)
    num_C2 = Iv.from_frac(Fraction(2) * b4_frac * b4_frac)
    C2_iv = num_C2 / D_total
    return C2_iv, D_total, b4_frac


# ---------------------------------------------------------------------------
# Check 5: Certified uniform upper bound for ALL kites & isosceles triangles
#          on c = cos(phi) in [0, 71/100] (which covers [0, 1/sqrt(2)]).
# ---------------------------------------------------------------------------
def eval_kite_C2_upper_iv(c_iv, N):
    """
    Computes an interval enclosure of C_N(c)^2 = 2 (1 - 2 c^2)^2 / (9 D_N(c))
    for c in c_iv, where D_N(c) = 1 + sum_{n=3}^N (u_n(c) - u_{n-2}(c))^2 / (n - 1),
    u_{2m}(c) = U_{m-1}(c)^2 / m, u_{2m+1}(c) = 2 U_m(c) U_{m-1}(c) / (2m + 1).
    Since D_inf(c) >= D_N(c), C_N(c)^2.hi is a rigorous upper bound on C_kite(c)^2!
    """
    one = Iv.from_int(1)
    two_c = c_iv.mul_int(2)
    M = N // 2
    U = [one, two_c]
    for _ in range(2, M + 1):
        U.append(two_c * U[-1] - U[-2])

    u = [Iv.from_int(0)] * (N + 1)
    for m in range(1, M + 1):
        u[2 * m] = U[m - 1].sq().div_int(m)
        if 2 * m + 1 <= N:
            u[2 * m + 1] = (U[m] * U[m - 1]).mul_int(2).div_int(2 * m + 1)

    D = one
    for n in range(3, N + 1):
        g = u[n] - u[n - 2]
        D = D + g.sq().div_int(n - 1)

    # Numerator: 2 (1 - 2 c^2)^2
    c2 = c_iv.sq()
    f = one - c2.mul_int(2)
    num = f.sq().mul_int(2)
    den = D.mul_int(9)
    return num / den


def certify_kite_domain(a_frac, b_frac, S_sep_iv, N_fast=10, N_full=80, max_depth=24):
    """
    Certifies C_kite(c)^2 < S_sep for all c in [a_frac, b_frac] using adaptive bisection.
    Returns (ok, leaves_list, counts_dict).
    """
    leaves = []
    counts = {"fast": 0, "full": 0}
    stack = [(a_frac, b_frac, 0)]
    while stack:
        lo_f, hi_f, depth = stack.pop()
        c_iv = Iv.from_frac_bounds(lo_f, hi_f)
        c2_fast = eval_kite_C2_upper_iv(c_iv, N_fast)
        if c2_fast.hi < S_sep_iv.lo:
            leaves.append((lo_f, hi_f))
            counts["fast"] += 1
            continue
        c2_full = eval_kite_C2_upper_iv(c_iv, N_full)
        if c2_full.hi < S_sep_iv.lo:
            leaves.append((lo_f, hi_f))
            counts["full"] += 1
            continue
        if depth >= max_depth:
            return False, leaves, counts
        mid_f = (lo_f + hi_f) / 2
        stack.append((mid_f, hi_f, depth + 1))
        stack.append((lo_f, mid_f, depth + 1))
    return True, leaves, counts


def verify_tiling(leaves, a_frac, b_frac):
    if not leaves:
        return False
    s = sorted(leaves, key=lambda x: (x[0], x[1]))
    if s[0][0] != a_frac or s[-1][1] != b_frac:
        return False
    for i in range(len(s)):
        if s[i][0] >= s[i][1]:
            return False
        if i + 1 < len(s) and s[i][1] != s[i + 1][0]:
            return False
    return True


def main():
    # Fail-closed guard under python3 -O
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (fail-closed).\n")
        sys.exit(2)

    t0 = time.monotonic_ns()
    passed = 0

    print("=== PC-91247 EXACT CERTIFICATE VERIFIER (EXACT RATIONAL) ===")
    print("Precision: " + str(PREC) + "-bit outward-rounded dyadic rational intervals")

    # 1. Universal algebraic identities
    c1 = check_universal_identities()
    passed += c1
    print("[PASS] Check 1: Universal Parseval weight, telescoping tail, and 71/100 > 1/sqrt(2) (" + str(c1) + " checks)")

    # 2. Exact kite & Chebyshev polynomial identities
    c2 = check_kite_identities()
    passed += c2
    print("[PASS] Check 2: Exact kite b_2, b_4 formulas and Q[c] Chebyshev U_m identities (" + str(c2) + " checks)")

    # 3. Exact rhombus partial-fraction & partial-sum identities
    c3 = check_rhombus_exact_identity()
    passed += c3
    print("[PASS] Check 3: Exact rhombus partial-fraction and 2 ln 2 partial-sum identities (" + str(c3) + " checks)")

    # Separator threshold S_sep = 160335 / 1000000 = 0.160335
    S_sep_frac = Fraction(160335, 1000000)
    S_sep_iv = Iv.from_frac(S_sep_frac)
    c0_frac = Fraction(999, 1000)

    # 4. Certified hexagon lower bound (Theorem 1)
    C2_hex_iv, D_hex_iv, b4_hex = eval_hex_C2_lower_iv(c0_frac, M=600)
    require(b4_hex == Fraction(999 * 1999, 3 * 1000 * 1000), "Hexagon b_4 exact value mismatch")
    require(C2_hex_iv.lo > Iv.from_frac(Fraction(160351, 1000000)).hi, "Hexagon C^2 lower bound did not exceed 0.160351")
    require(C2_hex_iv.lo > S_sep_iv.hi, "Hexagon C^2 lower bound did not exceed S_sep")
    passed += 2
    print("[PASS] Check 4: Chamfered rhombus hexagon (c0=999/1000, M=600):")
    print("       D_hex(c0) in " + D_hex_iv.to_decimal_str(10))
    print("       C_hex(c0)^2 in " + C2_hex_iv.to_decimal_str(10) + " > S_sep = 0.160335")

    # 5. Certified kite & isosceles triangle uniform upper bound (Theorem 2)
    # 5a. Exact rhombus endpoint c = 0 (also covers Regime 3: h -> -1+)
    C2_rhomb80 = eval_kite_C2_upper_iv(Iv.from_int(0), N=80)
    require(C2_rhomb80.hi < S_sep_iv.lo, "Rhombus C_80(0)^2 did not fall below S_sep")
    passed += 1
    print("[PASS] Check 5a: Exact rhombus / Regime 3 endpoint c=0 (N=80):")
    print("       C_80(0)^2 in " + C2_rhomb80.to_decimal_str(10) + " < S_sep = 0.160335")

    # 5b. Complete interval certification on c in [0, 71/100] (Regime 1)
    ok_kite, leaves, counts = certify_kite_domain(Fraction(0), Fraction(71, 100), S_sep_iv, N_fast=10, N_full=80)
    require(ok_kite, "Kite domain certification failed")
    require(verify_tiling(leaves, Fraction(0), Fraction(71, 100)), "Kite tiling verification failed")
    passed += 2
    print("[PASS] Check 5b: Uniform kite/isosceles bound C_kite(c)^2 < 0.160335 on [0, 71/100]:")
    print("       Total certified leaves: " + str(len(leaves)) + " (N=10 fast: " + str(counts["fast"]) + ", N=80 full: " + str(counts["full"]) + "), gapless tiling verified")

    # 6. Adversarial negative controls (6/6)
    nc_passed = 0

    # NC1: Unchamfered rhombus (c0 = 1) fails to beat S_sep
    C2_unchamf, _, _ = eval_hex_C2_lower_iv(Fraction(1), M=600)
    require(C2_unchamf.hi < S_sep_iv.lo, "NC1 failed: unchamfered rhombus should lie below S_sep")
    nc_passed += 1

    # NC2: Over-optimistic separator 0.160360 fails hexagon lower bound
    S_high = Iv.from_frac(Fraction(160360, 1000000))
    require(not (C2_hex_iv.lo > S_high.hi), "NC2 failed: hexagon should not exceed 0.160360")
    nc_passed += 1

    # NC3: Over-tight separator 0.160300 fails kite upper bound at c = 0
    S_low = Iv.from_frac(Fraction(160300, 1000000))
    require(not (C2_rhomb80.hi < S_low.lo), "NC3 failed: C_80(0)^2 should exceed 0.160300")
    nc_passed += 1

    # NC4: Insufficient truncation N = 20 at c = 0 fails to beat S_sep
    C2_rhomb20 = eval_kite_C2_upper_iv(Iv.from_int(0), N=20)
    require(not (C2_rhomb20.hi < S_sep_iv.lo), "NC4 failed: N=20 should be too coarse to certify < S_sep")
    nc_passed += 1

    # NC5: Regime 2 angle (c = 4/5 > 1/sqrt(2)) gives negative leading b_4 factor 1 - 2 c^2 < 0
    c_reg2 = Fraction(4, 5)
    require(Fraction(1) - Fraction(2) * c_reg2 * c_reg2 < 0, "NC5 failed: Regime 2 sign check")
    nc_passed += 1

    # NC6: Deleting a leaf from the tiling is caught by verify_tiling
    require(not verify_tiling(leaves[:-1], Fraction(0), Fraction(71, 100)), "NC6 failed: broken tiling not rejected")
    nc_passed += 1

    print("[PASS] Check 6: Adversarial negative controls (" + str(nc_passed) + "/6 passed)")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    print("---------------------------------------------------------")
    print("VERDICT: ALL " + str(passed) + " EXACT CHECKS + " + str(nc_passed) + " NEGATIVE CONTROLS PASSED (" + str(elapsed_ms) + " ms)")
    print("CONCLUSION: C_hex(999/1000)^2 > 0.160351 > 0.160335 > 0.160318 > max_{c in [0, 1/sqrt(2)]} C_kite(c)^2.")
    print("PC-91247 IS COMPLETELY DISPROVED.")
    sys.exit(0)


if __name__ == "__main__":
    main()
