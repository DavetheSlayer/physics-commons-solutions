#!/usr/bin/env python3
"""
Standalone exact rational and 96-bit dyadic-interval verifier for PC-91268
(Issue #11392: Early last collision in a sticky gas with H = 3/4 fractional
Gaussian noise velocities).

Pure Python standard library only. Zero binary floating-point arithmetic.
All inequalities are certified via exact integer arithmetic, fractions.Fraction,
and outward-rounded 96-bit dyadic rational intervals [lo / 2^96, hi / 2^96].
"""

import math
import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: Optimized mode (-O) is forbidden; fail-closed exit 2.\n")
    sys.exit(2)

PREC = 96
SCALE = 1 << PREC


def _check(cond, msg):
    if not cond:
        raise AssertionError("Verification failed: " + msg)


class Iv:
    """Outward-rounded dyadic rational interval [lo / 2^PREC, hi / 2^PREC]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        _check(isinstance(lo, int) and isinstance(hi, int), "Iv bounds must be int")
        _check(lo <= hi, "Iv inverted bounds")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n):
        v = n << PREC
        return Iv(v, v)

    @staticmethod
    def from_frac(num, den=1):
        if isinstance(num, Fraction):
            den = num.denominator
            num = num.numerator
        _check(den != 0, "Zero denominator")
        if den < 0:
            num, den = -num, -den
        scaled = num << PREC
        lo = scaled // den
        hi = -((-scaled) // den)
        return Iv(lo, hi)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __add__(self, other):
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        prods = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        lo = min(prods) >> PREC
        hi = -((-max(prods)) >> PREC)
        return Iv(lo, hi)

    def inv(self):
        _check(self.lo > 0 or self.hi < 0, "Interval division straddles zero")
        num = 1 << (2 * PREC)
        if self.lo > 0:
            lo = num // self.hi
            hi = -((-num) // self.lo)
            return Iv(lo, hi)
        pos = (-self).inv()
        return -pos

    def __truediv__(self, other):
        return self * other.inv()

    def sqr(self):
        if self.lo >= 0:
            lo = (self.lo * self.lo) >> PREC
            hi = -((-(self.hi * self.hi)) >> PREC)
            return Iv(lo, hi)
        if self.hi <= 0:
            lo = (self.hi * self.hi) >> PREC
            hi = -((-(self.lo * self.lo)) >> PREC)
            return Iv(lo, hi)
        m = max(-self.lo, self.hi)
        hi = -((-(m * m)) >> PREC)
        return Iv(0, hi)

    def sqrt(self):
        _check(self.lo >= 0, "sqrt of negative interval")
        lo = math.isqrt(self.lo << PREC)
        s_hi = math.isqrt(self.hi << PREC)
        hi = s_hi if s_hi * s_hi == (self.hi << PREC) else s_hi + 1
        return Iv(lo, hi)

    def pow_int(self, k):
        _check(isinstance(k, int) and k >= 0, "Negative power")
        if k == 0:
            return Iv.from_int(1)
        if k == 1:
            return self
        res = Iv.from_int(1)
        base = self
        n = k
        while n > 0:
            if n & 1:
                res = res * base
            n >>= 1
            if n > 0:
                base = base * base
        return res

    def pow_half_int(self, m):
        """Exact enclosure of self^(m/2) for integer m >= 0 on self >= 0."""
        _check(self.lo >= 0, "pow_half_int requires non-negative interval")
        r = self.sqrt()
        return r.pow_int(m)

    def nth_root(self, n):
        """Certified outward-rounded enclosure of self^(1/n) for self >= 0, n >= 1."""
        _check(self.lo >= 0 and isinstance(n, int) and n >= 1, "Invalid nth_root")
        if n == 1:
            return self
        if n == 2:
            return self.sqrt()

        def int_nth_root_floor(val, deg):
            if val == 0:
                return 0
            # Initial upper bound via bit length
            bits = val.bit_length()
            hi_b = 1 << ((bits + deg - 1) // deg + 1)
            lo_b = 0
            while lo_b + 1 < hi_b:
                mid = (lo_b + hi_b) >> 1
                if mid ** deg <= val:
                    lo_b = mid
                else:
                    hi_b = mid
            return lo_b

        shift = PREC * (n - 1)
        lo_val = self.lo << shift
        hi_val = self.hi << shift
        lo_r = int_nth_root_floor(lo_val, n)
        hi_r = int_nth_root_floor(hi_val, n)
        if hi_r ** n < hi_val:
            hi_r += 1
        _check(lo_r ** n <= lo_val and hi_r ** n >= hi_val, "nth_root certification")
        return Iv(lo_r, hi_r)

    def gt_frac(self, num, den=1):
        f = Iv.from_frac(num, den)
        return self.lo > f.hi

    def lt_frac(self, num, den=1):
        f = Iv.from_frac(num, den)
        return self.hi < f.lo

    def gt(self, other):
        return self.lo > other.hi

    def lt(self, other):
        return self.hi < other.lo

    def fmt_dec(self, digits=10):
        """Format interval [lo, hi] as certified outward-rounded decimal strings."""
        ten_d = 10 ** digits

        def _fmt_bound(val, round_up):
            neg = val < 0
            aval = -val if neg else val
            num = aval * ten_d
            if (not neg and round_up) or (neg and not round_up):
                q = (num + SCALE - 1) // SCALE
            else:
                q = num // SCALE
            int_part = q // ten_d
            frac_part = q % ten_d
            sign = "-" if neg and q != 0 else ""
            return f"{sign}{int_part}.{frac_part:0{digits}d}"

        return f"[{_fmt_bound(self.lo, False)}, {_fmt_bound(self.hi, True)}]"


def compute_pi():
    """Machin's formula: pi = 16 arctan(1/5) - 4 arctan(1/239) with alternating remainder."""
    def arctan_inv_int(q, terms):
        # Alternating series sum_{k=0}^{terms-1} (-1)^k / ((2k+1) q^(2k+1))
        total = Iv.from_int(0)
        q2 = q * q
        qpow = q
        for k in range(terms):
            denom = (2 * k + 1) * qpow
            term = Iv.from_frac(1, denom)
            if k % 2 == 0:
                total = total + term
            else:
                total = total - term
            qpow *= q2
        # Alternating series remainder lies between 0 and next term (with its sign)
        rem_mag = Iv.from_frac(1, (2 * terms + 1) * qpow)
        if terms % 2 == 0:
            return Iv(total.lo, total.hi + rem_mag.hi)
        return Iv(total.lo - rem_mag.hi, total.hi)

    a5 = arctan_inv_int(5, 25)
    a239 = arctan_inv_int(239, 10)
    return Iv.from_int(16) * a5 - Iv.from_int(4) * a239


def compute_zeta_3_2(n_terms=400):
    """
    Certified enclosure of zeta(3/2) = sum_{n=1}^inf n^(-3/2) using direct sum
    up to N = n_terms plus strictly enveloping Euler-Maclaurin bounds:
      f(x) = x^(-3/2) is completely monotone, so for even orders 2 and 4:
      2 N^(-1/2) - (1/2) N^(-3/2) + (1/8) N^(-5/2) - (7/384) N^(-9/2)
        <= sum_{n=N+1}^inf n^(-3/2)
        <= 2 N^(-1/2) - (1/2) N^(-3/2) + (1/8) N^(-5/2).
    """
    s = Iv.from_int(0)
    for n in range(1, n_terms + 1):
        n_iv = Iv.from_int(n)
        s = s + (n_iv.pow_half_int(3)).inv()
    N_iv = Iv.from_int(n_terms)
    inv_sqrt_N = N_iv.sqrt().inv()
    inv_N = N_iv.inv()
    inv_N32 = inv_sqrt_N * inv_N
    inv_N52 = inv_N32 * inv_N
    inv_N92 = inv_N52 * inv_N * inv_N

    base_tail = (
        Iv.from_int(2) * inv_sqrt_N
        - Iv.from_frac(1, 2) * inv_N32
        + Iv.from_frac(1, 8) * inv_N52
    )
    rem4 = Iv.from_frac(7, 384) * inv_N92
    tail = Iv(base_tail.lo - rem4.hi, base_tail.hi)
    return s + tail


def iv_mat_solve(A, b):
    """Exact interval Gaussian elimination with partial pivoting for small linear systems."""
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        # Pick pivot with largest lower bound on |M[row][col]|
        best_row = -1
        best_mag = -1
        for row in range(col, n):
            iv = M[row][col]
            if iv.lo > 0:
                mag = iv.lo
            elif iv.hi < 0:
                mag = -iv.hi
            else:
                mag = -1
            if mag > best_mag:
                best_mag = mag
                best_row = row
        _check(best_row >= 0 and best_mag > 0, "Singular or zero-straddling pivot")
        if best_row != col:
            M[col], M[best_row] = M[best_row], M[col]
        piv = M[col][col]
        for row in range(col + 1, n):
            fac = M[row][col] / piv
            for k in range(col + 1, n + 1):
                M[row][k] = M[row][k] - fac * M[col][k]
            M[row][col] = Iv.from_int(0)
    x = [Iv.from_int(0)] * n
    for i in range(n - 1, -1, -1):
        acc = M[i][n]
        for j in range(i + 1, n):
            acc = acc - M[i][j] * x[j]
        x[i] = acc / M[i][i]
    return x


def iv_cholesky_check(A):
    """Certify symmetric matrix A is strictly positive definite via interval Cholesky."""
    n = len(A)
    L = [[Iv.from_int(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            acc = A[i][j]
            for k in range(j):
                acc = acc - L[i][k] * L[j][k]
            if i == j:
                _check(acc.lo > 0, f"Cholesky pivot non-positive at index {i}")
                L[i][j] = acc.sqrt()
            else:
                L[i][j] = acc / L[j][j]
    return L


def cov_B_iv(x_iv, y_iv):
    """Covariance E[B(x)B(y)] = 1/2 (x^(3/2) + y^(3/2) - |x-y|^(3/2)) for x, y >= 0."""
    diff = x_iv - y_iv
    if diff.lo >= 0:
        adiff = diff
    elif diff.hi <= 0:
        adiff = -diff
    else:
        adiff = Iv(0, max(-diff.lo, diff.hi))
    return Iv.from_frac(1, 2) * (
        x_iv.pow_half_int(3) + y_iv.pow_half_int(3) - adiff.pow_half_int(3)
    )


def cov_midpoint_iv(a1, b1, a2, b2):
    """Exact interval enclosure of Cov(C_{[a1,b1]}, C_{[a2,b2]})."""
    m1 = Iv.from_frac(1, 2) * (a1 + b1)
    m2 = Iv.from_frac(1, 2) * (a2 + b2)
    pts1 = ((m1, Iv.from_int(1)), (a1, Iv.from_frac(-1, 2)), (b1, Iv.from_frac(-1, 2)))
    pts2 = ((m2, Iv.from_int(1)), (a2, Iv.from_frac(-1, 2)), (b2, Iv.from_frac(-1, 2)))
    acc = Iv.from_int(0)
    for x, w1 in pts1:
        for y, w2 in pts2:
            acc = acc + w1 * w2 * cov_B_iv(x, y)
    return acc


def main():
    checks = 0
    neg_controls = 0

    pi_iv = compute_pi()
    sqrt2_iv = Iv.from_int(2).sqrt()
    zeta_iv = compute_zeta_3_2(400)

    _check(pi_iv.gt_frac(31415926535, 10**10) and pi_iv.lt_frac(31415926536, 10**10), "pi enclosure")
    checks += 1
    _check(zeta_iv.gt_frac(26123753486, 10**10) and zeta_iv.lt_frac(26123753488, 10**10), "zeta(3/2) enclosure")
    checks += 1

    print("PC-91268 Exact Rational & 96-bit Dyadic-Interval Verification")
    print(f"  pi        in {pi_iv.fmt_dec(10)}")
    print(f"  zeta(3/2) in {zeta_iv.fmt_dec(10)}")

    # =========================================================================
    # GROUP 1: Theorem 1 — fGn(3/4) Covariance, Positive Definiteness & Spectral Floor
    # =========================================================================
    c_seq = []
    for j in range(41):
        jp1 = Iv.from_int(j + 1).pow_half_int(3)
        jm1 = Iv.from_int(abs(j - 1)).pow_half_int(3)
        j0 = Iv.from_int(j).pow_half_int(3)
        cj = Iv.from_frac(1, 2) * (jp1 + jm1 - Iv.from_int(2) * j0)
        c_seq.append(cj)
    _check(c_seq[0].lo == SCALE and c_seq[0].hi == SCALE, "c_0 == 1")
    checks += 1
    for j in range(1, 41):
        _check(c_seq[j].lo > 0, f"c_{j} > 0")
        _check(c_seq[j].lt(c_seq[j - 1]), f"c_{j} < c_{j-1}")
        checks += 2

    # Certify Toeplitz covariance C_m is strictly PD and det(C_m) <= 1 for m = 2..10
    for m in range(2, 11):
        Cm = [[c_seq[abs(i - j)] for j in range(m)] for i in range(m)]
        L = iv_cholesky_check(Cm)
        det_iv = Iv.from_int(1)
        for i in range(m):
            det_iv = det_iv * L[i][i].sqr()
        _check(det_iv.lo > 0 and det_iv.hi <= SCALE, f"0 < det(C_{m}) <= 1")
        checks += 1

    # Exact spectral density lower bound:
    # c_spec(3/4) = 3 sqrt(2) / (16 sqrt(pi))
    # f_{3/4}(theta) >= 4 c_spec(3/4) / pi^(5/2) = 3 sqrt(2) / (4 pi^3) on [-pi, pi]
    f_min_iv = (Iv.from_int(3) * sqrt2_iv) / (Iv.from_int(4) * pi_iv.pow_int(3))
    _check(f_min_iv.gt_frac(34, 1000) and f_min_iv.lt_frac(35, 1000), "f_min in (0.034, 0.035)")
    checks += 1
    print(f"[Group 1] Theorem 1 (fGn(3/4) ordering & spectral floor):")
    print(f"  f_min = 3 sqrt(2) / (4 pi^3) in {f_min_iv.fmt_dec(10)}")

    # =========================================================================
    # GROUP 2: Theorem 2 — Exact Parabolic-Arch Energies & Refinement Monotonicity
    # =========================================================================
    # Exact rational Gagliardo integral for unit ramp: 8/15 + 28/15 = 12/5
    g_inside = Fraction(8, 15)
    g_outside = Fraction(28, 15)
    g_total = g_inside + g_outside
    _check(g_total == Fraction(12, 5), "Gagliardo unit ramp integral == 12/5")
    checks += 1

    # E_iso = (1/(3 pi)) * (12/5) = 4/(5 pi)
    E_iso = Iv.from_int(4) / (Iv.from_int(5) * pi_iv)
    _check(E_iso.gt_frac(254647908, 10**9) and E_iso.lt_frac(254647910, 10**9), "E_iso enclosure")
    checks += 1

    # E_per = 4 zeta(3/2) / (3 pi^2)
    E_per = (Iv.from_int(4) * zeta_iv) / (Iv.from_int(3) * pi_iv.sqr())
    _check(E_per.gt_frac(352918616, 10**9) and E_per.lt_frac(352918618, 10**9), "E_per enclosure")
    checks += 1

    # Ratio E_per / E_iso = 5 zeta(3/2) / (3 pi) > 1
    ratio_per_iso = E_per / E_iso
    _check(ratio_per_iso.gt_frac(13859, 10000) and ratio_per_iso.lt_frac(13860, 10000), "E_per / E_iso")
    checks += 1

    # Refinement monotonicity: 12/5 - G(c) = (4/3)(1 - c^(3/2) - (1-c)^(3/2)) + 4 c(1-c) > 4 c(1-c) > 0
    # Since h(c) = c^(3/2) + (1-c)^(3/2) is strictly convex on [0,1], its max on [a,b] is max(h(a), h(b)).
    # Verify strictly positive term1 = (4/3)(1 - h(c)) > 0 and term2 = 4c(1-c) > 0 on 100 subintervals covering [1/1000, 999/1000].
    n_grid = 100
    pts_c = [Iv.from_frac(1, 1000)] + [Iv.from_frac(k, n_grid) for k in range(1, n_grid)] + [Iv.from_frac(999, 1000)]
    for k in range(len(pts_c) - 1):
        a_iv, b_iv = pts_c[k], pts_c[k + 1]
        ha = a_iv.pow_half_int(3) + (Iv.from_int(1) - a_iv).pow_half_int(3)
        hb = b_iv.pow_half_int(3) + (Iv.from_int(1) - b_iv).pow_half_int(3)
        h_max_hi = max(ha.hi, hb.hi)
        term1_lo = (Iv.from_frac(4, 3) * (Iv.from_int(1) - Iv(0, h_max_hi))).lo
        term2_lo = min((Iv.from_int(4) * a_iv * (Iv.from_int(1) - a_iv)).lo, (Iv.from_int(4) * b_iv * (Iv.from_int(1) - b_iv)).lo)
        _check(term1_lo > 0 and term2_lo > 0, f"Refinement gap > 4c(1-c) > 0 on subinterval {k}")
        checks += 1

    # Exact cross-term F(c, 1-c) > 0 at c = 1/10, 1/4, 1/2
    for num, den in ((1, 10), (1, 4), (1, 2)):
        c_iv = Iv.from_frac(num, den)
        omc = Iv.from_int(1) - c_iv
        F_iv = (
            Iv.from_frac(1, 15) * (Iv.from_int(4) - Iv.from_int(15) * c_iv * omc)
            - Iv.from_frac(4, 15) * (c_iv.pow_half_int(5) + omc.pow_half_int(5))
            + Iv.from_frac(1, 3) * c_iv * omc * (c_iv.sqrt() + omc.sqrt())
        )
        _check(F_iv.lo > 0, f"Cross-term F({num}/{den}, {den-num}/{den}) > 0")
        checks += 1

    print("[Group 2] Theorem 2 (Exact arch energies & refinement monotonicity):")
    print(f"  E_iso = 4/(5 pi)             in {E_iso.fmt_dec(10)}")
    print(f"  E_per = 4 zeta(3/2)/(3 pi^2) in {E_per.fmt_dec(10)}")
    print(f"  E_per / E_iso                in {ratio_per_iso.fmt_dec(10)}")

    # =========================================================================
    # GROUP 3: Theorem 3 — Sharp Upper Bound Constant Lambda*
    # =========================================================================
    # Exact algebraic identity: (400/27) * (3/4)^3 * (2/3)^2 = 25/9
    alg_lhs = Fraction(400, 27) * (Fraction(3, 4) ** 3) * (Fraction(2, 3) ** 2)
    _check(alg_lhs == Fraction(25, 9), "Exact Lambda*^5 rational prefactor == 25/9")
    checks += 1

    # Exact optimal scale identity: (15/8) * (2/3) / (3/4) = 5/3
    scale_lhs = Fraction(15, 8) * Fraction(2, 3) / Fraction(3, 4)
    _check(scale_lhs == Fraction(5, 3), "Exact alpha* = Lambda* identity == 5/3")
    checks += 1

    # Lambda* = (5 zeta(3/2) / (3 pi^2))^(2/5)
    base_lam = (Iv.from_int(5) * zeta_iv) / (Iv.from_int(3) * pi_iv.sqr())
    Lambda_star = (base_lam.sqr()).nth_root(5)
    _check(Lambda_star.gt_frac(72083162, 10**8) and Lambda_star.lt_frac(72083163, 10**8), "Lambda* enclosure")
    _check(Lambda_star.lt_frac(721, 1000), "Lambda* < 721/1000")
    checks += 2

    print("[Group 3] Theorem 3 (Sharp upper bound constant Lambda*):")
    print(f"  Lambda* = (5 zeta(3/2)/(3 pi^2))^(2/5) in {Lambda_star.fmt_dec(10)}")

    # =========================================================================
    # GROUP 4: Theorem 4 — Explicit Lower Bound c_low, Negative Covariance & Bridge Barrier
    # =========================================================================
    # Exact midpoint contrast variance: Var(C_{[0,1]}) = (sqrt(2) - 1) / 4
    var_C_exact = (sqrt2_iv - Iv.from_int(1)) / Iv.from_int(4)
    var_C_direct = cov_midpoint_iv(Iv.from_int(0), Iv.from_int(1), Iv.from_int(0), Iv.from_int(1))
    _check(var_C_exact.lo <= var_C_direct.hi and var_C_direct.lo <= var_C_exact.hi, "Var(C) identity")
    _check(var_C_exact.gt_frac(103553390, 10**9) and var_C_exact.lt_frac(103553391, 10**9), "Var(C) enclosure")
    checks += 2

    # Certify strict negative covariance for touching and separated interval pairs
    pair_tests = (
        ((0, 1), (1, 1), (1, 1), (2, 1)),
        ((0, 1), (1, 1), (11, 10), (21, 10)),
        ((0, 1), (1, 1), (3, 2), (5, 2)),
        ((0, 1), (1, 1), (2, 1), (3, 1)),
        ((0, 1), (3, 10), (3, 10), (17, 10)),
        ((1, 5), (2, 5), (2, 5), (4, 5)),
        ((0, 1), (1, 4), (1, 2), (1, 1)),
    )
    for (a1n, a1d), (b1n, b1d), (a2n, a2d), (b2n, b2d) in pair_tests:
        cv = cov_midpoint_iv(
            Iv.from_frac(a1n, a1d),
            Iv.from_frac(b1n, b1d),
            Iv.from_frac(a2n, a2d),
            Iv.from_frac(b2n, b2d),
        )
        _check(cv.hi < 0, "Disjoint midpoint contrast covariance strictly negative")
        checks += 1

    # Explicit lower bound constant:
    # c_low = (9/50)^(3/5) * ((sqrt(2) + 1) / 80)^(2/5)
    c_low_5 = (Iv.from_frac(9, 50).pow_int(3)) * (((sqrt2_iv + Iv.from_int(1)) / Iv.from_int(80)).sqr())
    c_low = c_low_5.nth_root(5)
    _check(c_low.gt_frac(88112552, 10**9) and c_low.lt_frac(88112553, 10**9), "c_low enclosure")
    _check(c_low.gt_frac(88, 1000), "c_low > 88/1000")
    gap_ratio = Lambda_star / c_low
    _check(gap_ratio.gt_frac(818, 100) and gap_ratio.lt_frac(819, 100), "Lambda* / c_low in (8.18, 8.19)")
    checks += 3

    # Exact N = 8 bridge sign barrier: partition [0, 3/8, 4/8, 5/8, 1], vertex v = 4/8
    N = 8
    t_pts = [Iv.from_frac(j, N) for j in range(1, N)]
    c_t1 = [cov_B_iv(tj, Iv.from_int(1)) for tj in t_pts]
    K_br = [
        [
            cov_B_iv(t_pts[i], t_pts[j])
            - c_t1[i] * t_pts[j]
            - t_pts[i] * c_t1[j]
            + t_pts[i] * t_pts[j]
            for j in range(N - 1)
        ]
        for i in range(N - 1)
    ]
    iv_cholesky_check(K_br)
    checks += 1

    verts = (0, 3, 4, 5, 8)
    h_vec = [Iv.from_int(0)] * (N - 1)
    for idx in range(len(verts) - 1):
        ai, bi = verts[idx], verts[idx + 1]
        a_iv, b_iv = Iv.from_frac(ai, N), Iv.from_frac(bi, N)
        for j in range(ai + 1, bi):
            x_iv = Iv.from_frac(j, N)
            h_vec[j - 1] = Iv.from_frac(1, 2) * (x_iv - a_iv) * (b_iv - x_iv)

    w_br = iv_mat_solve(K_br, h_vec)
    # Negative tent -T_{1/2}(t): T_{1/2}(t) = 2t for t <= 1/2, 2(1-t) for t >= 1/2
    neg_tent_coeff = Iv.from_int(0)
    for j in range(1, N):
        t_val = Fraction(j, N)
        tent_val = 2 * t_val if j <= 4 else 2 * (1 - t_val)
        neg_tent_coeff = neg_tent_coeff - w_br[j - 1] * Iv.from_frac(tent_val)
    _check(neg_tent_coeff.hi < 0, "N=8 bridge negative-tent coeff strictly negative")
    _check(neg_tent_coeff.lt_frac(-20, 1000) and neg_tent_coeff.gt_frac(-21, 1000), "N=8 coeff in (-0.021, -0.020)")
    checks += 2

    # Construct explicit witness X_br in the cell of [0, 3, 4, 5, 8] with Z_8^br < -1 < 0:
    # X_br = -100 * T_{4/8} - T_{3/8} - T_{5/8} + (1/100) * 1_{interior {1,2,6,7}}
    X_wit = []
    for j in range(1, N):
        tj = Fraction(j, N)
        t4 = 2 * tj if j <= 4 else 2 * (1 - tj)
        t3 = (tj / Fraction(3, 8)) if j <= 3 else ((1 - tj) / Fraction(5, 8))
        t5 = (tj / Fraction(5, 8)) if j <= 5 else ((1 - tj) / Fraction(3, 8))
        exc = Fraction(1, 100) if j in (1, 2, 6, 7) else Fraction(0)
        X_wit.append(-100 * t4 - t3 - t5 + exc)

    # Verify exact lower convex hull of (0,0), (j/8, X_wit[j-1]), (1,0) has vertices EXACTLY (0,3,4,5,8)
    pts_exact = [(Fraction(0), Fraction(0))] + [(Fraction(j, N), X_wit[j - 1]) for j in range(1, N)] + [(Fraction(1), Fraction(0))]
    hull = []
    for idx, p in enumerate(pts_exact):
        while len(hull) >= 2:
            x1, y1 = pts_exact[hull[-2]]
            x2, y2 = pts_exact[hull[-1]]
            x3, y3 = p
            if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(idx)
    _check(tuple(hull) == verts, "Explicit witness X_wit lies strictly in cell [0,3,4,5,8]")
    checks += 1

    Z_wit = Iv.from_int(0)
    for j in range(N - 1):
        Z_wit = Z_wit + w_br[j] * Iv.from_frac(X_wit[j])
    _check(Z_wit.lt_frac(-1, 1), "Explicit witness has Z_8^br < -1 < 0")
    checks += 1

    print("[Group 4] Theorem 4 (Explicit lower bound, negative covariance & bridge barrier):")
    print(f"  Var(C_[0,1]) = (sqrt(2)-1)/4 in {var_C_exact.fmt_dec(10)}")
    print(f"  c_low                        in {c_low.fmt_dec(10)}")
    print(f"  Lambda* / c_low              in {gap_ratio.fmt_dec(10)}")
    print(f"  N=8 neg-tent coeff (v=4/8)   in {neg_tent_coeff.fmt_dec(10)}")
    print(f"  N=8 witness Z_8^br           in {Z_wit.fmt_dec(10)}")

    # =========================================================================
    # GROUP 5: Adversarial Negative Controls (7 runtime + 1 -O mode check)
    # =========================================================================
    # NC1: Bogus upper bound Lambda* <= 72/100 must fail
    _check(not Lambda_star.lt_frac(72, 100), "NC1: reject Lambda* <= 72/100")
    neg_controls += 1

    # NC2: Bogus lower bound c_low >= 89/1000 must fail
    _check(not c_low.gt_frac(89, 1000), "NC2: reject c_low >= 89/1000")
    neg_controls += 1

    # NC3: Bogus positive covariance Cov(C_[0,1], C_[1,2]) >= 0 must fail
    cv_touch = cov_midpoint_iv(Iv.from_int(0), Iv.from_int(1), Iv.from_int(1), Iv.from_int(2))
    _check(not (cv_touch.lo >= 0), "NC3: reject nonnegative touching midpoint covariance")
    neg_controls += 1

    # NC4: Bogus claim E_per <= E_iso must fail
    _check(not (E_per.hi <= E_iso.lo), "NC4: reject E_per <= E_iso")
    neg_controls += 1

    # NC5: Bogus refinement violation at c = 1/2 must fail
    c_half = Iv.from_frac(1, 2)
    G_half = (
        Iv.from_frac(16, 15)
        - Iv.from_int(4) * c_half * c_half
        + Iv.from_frac(4, 3) * (c_half.pow_half_int(3) + c_half.pow_half_int(3))
    )
    _check(not G_half.gt_frac(12, 5), "NC5: reject G(1/2) >= 12/5")
    neg_controls += 1

    # NC6: Bogus spectral floor f_min <= 0 must fail
    _check(not (f_min_iv.hi <= 0), "NC6: reject f_min <= 0")
    neg_controls += 1

    # NC7: Bogus claim Z_8^br >= 0 on witness must fail
    _check(not (Z_wit.lo >= 0), "NC7: reject pointwise Z^br >= 0")
    neg_controls += 1

    print(f"[Group 5] Adversarial negative controls passed: {neg_controls}/7 (+ 1 -O fail-closed guard)")
    print(f"ALL CHECKS PASSED: {checks} exact theorem checks + {neg_controls} runtime negative controls (+ 1 -O guard).")


if __name__ == "__main__":
    main()
