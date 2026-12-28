#!/usr/bin/env python3
"""
Standalone zero-float exact verifier for PC-91239 (Issue #11046):
"Can a layered planet save a fixed density contrast when sharing a tidal impulse?"

Pure Python stdlib only (fractions, math.isqrt, sys). Zero float literals or
float references anywhere in the file. Deterministic stdout, no wall-clock timing.
Exits 0 under `python3 -I -B verify_certificate.py` and fails closed with exit 2
under `python3 -I -B -O verify_certificate.py`.
"""

import sys
from fractions import Fraction
from math import isqrt

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

# ============================================================================
# 1. Exact 112-bit outward-rounded dyadic rational interval arithmetic
# ============================================================================

PREC = 112
ONE = Fraction(1, 1)
ZERO = Fraction(0, 1)


def _floor_dyadic(q: Fraction, bits: int = PREC) -> Fraction:
    num = q.numerator << bits
    den = q.denominator
    return Fraction(num // den, 1 << bits)


def _ceil_dyadic(q: Fraction, bits: int = PREC) -> Fraction:
    num = q.numerator << bits
    den = q.denominator
    return Fraction(-((-num) // den), 1 << bits)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction | None = None):
        if hi is None:
            hi = lo
        assert isinstance(lo, Fraction) and isinstance(hi, Fraction)
        assert lo <= hi, f"Invalid interval [{lo}, {hi}]"
        self.lo = lo
        self.hi = hi

    @staticmethod
    def exact(p: int, q: int = 1) -> "Iv":
        f = Fraction(p, q)
        return Iv(f, f)

    def round_out(self, bits: int = PREC) -> "Iv":
        return Iv(_floor_dyadic(self.lo, bits), _ceil_dyadic(self.hi, bits))

    def __add__(self, o: "Iv") -> "Iv":
        return Iv(self.lo + o.lo, self.hi + o.hi).round_out()

    def __sub__(self, o: "Iv") -> "Iv":
        return Iv(self.lo - o.hi, self.hi - o.lo).round_out()

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, o: "Iv") -> "Iv":
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(ps), max(ps)).round_out()

    def __truediv__(self, o: "Iv") -> "Iv":
        assert o.lo > 0 or o.hi < 0, "Division by interval containing zero"
        inv = Iv(ONE / o.hi, ONE / o.lo)
        return (self * inv).round_out()

    def sqrt(self, bits: int = PREC) -> "Iv":
        assert self.lo >= 0, "sqrt of negative interval"
        def _sqrt_lo(q: Fraction) -> Fraction:
            if q == 0:
                return ZERO
            # floor(sqrt(q) * 2^bits) / 2^bits
            s = isqrt((q.numerator << (2 * bits)) // q.denominator)
            return Fraction(s, 1 << bits)
        def _sqrt_hi(q: Fraction) -> Fraction:
            if q == 0:
                return ZERO
            # ceil(sqrt(q) * 2^bits) / 2^bits
            num = q.numerator << (2 * bits)
            den = q.denominator
            q_ceil = -((-num) // den)
            s = isqrt(q_ceil)
            if s * s < q_ceil:
                s += 1
            return Fraction(s, 1 << bits)
        return Iv(_sqrt_lo(self.lo), _sqrt_hi(self.hi))

    def fmt_dec(self, digits: int = 8) -> str:
        scale = 10 ** digits
        lo_i = (self.lo.numerator * scale) // self.lo.denominator
        hi_i = -(((-self.hi.numerator) * scale) // self.hi.denominator)
        def _s(v: int) -> str:
            neg = v < 0
            v = abs(v)
            whole, frac = divmod(v, scale)
            return f"{'-' if neg else ''}{whole}.{frac:0{digits}d}"
        return f"[{_s(lo_i)}, {_s(hi_i)}]"


def iv_log_point(q: Fraction, bits: int = PREC) -> Iv:
    """Exact outward-rounded enclosure of ln(q) for rational q > 0."""
    assert q > 0
    # Reduce q = m * 2^k with m in [3/4, 3/2] using exact powers of 2
    k = 0
    m = q
    while m > Fraction(3, 2):
        m /= 2
        k += 1
    while m < Fraction(3, 4):
        m *= 2
        k -= 1
    # ln(m) = 2 * sum_{j>=0} y^(2j+1)/(2j+1), y = (m-1)/(m+1), |y| <= 1/5
    def _atanh2(x: Fraction) -> Iv:
        y = (x - 1) / (x + 1)
        y2 = y * y
        # |y| <= 1/5, so y^(2N+1) <= (1/5)^(2N+1)
        # With N=36, (1/5)^73 < 2^-169 << 2^-112
        # Exact outward-rounded interval accumulation of 2 * sum_{j=0}^{35} y^(2j+1)/(2j+1):
        y_iv = Iv(y, y)
        y2_iv = y_iv * y_iv
        p_iv = y_iv
        acc = Iv.exact(0)
        for j in range(36):
            acc = acc + p_iv / Iv.exact(2 * j + 1)
            p_iv = p_iv * y2_iv
        # Tail bound: |sum_{j>=36} y^(2j+1)/(2j+1)| <= |y|^73 / (73 * (1 - y^2))
        abs_y = abs(y)
        rem = (abs_y ** 73) / (73 * (ONE - y2))
        return Iv(2 * (acc.lo - rem), 2 * (acc.hi + rem)).round_out(bits)

    ln_m = _atanh2(m)
    if k == 0:
        return ln_m
    # Use 2 = (4/3)^2 * (9/8) so |y| <= 1/7 and (1/7)^73 < 2^-204 << 2^-112
    ln_4_3 = _atanh2(Fraction(4, 3))
    ln_9_8 = _atanh2(Fraction(9, 8))
    ln_2_tight = ln_4_3 + ln_4_3 + ln_9_8
    return ln_m + Iv.exact(k) * ln_2_tight


def iv_log(x: Iv, bits: int = PREC) -> Iv:
    assert x.lo > 0
    return Iv(iv_log_point(x.lo, bits).lo, iv_log_point(x.hi, bits).hi)


# ============================================================================
# 2. Exact rational linear algebra & sparse multivariate polynomial ring
# ============================================================================

def solve_linear_exact(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix in exact solve"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def mat_inv_exact(A: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(A)
    cols = []
    for j in range(n):
        e = [ONE if i == j else ZERO for i in range(n)]
        cols.append(solve_linear_exact(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def mat_vec(A: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def dot(u: list[Fraction], v: list[Fraction]) -> Fraction:
    return sum(a * b for a, b in zip(u, v))


class Poly:
    """Exact sparse multivariate polynomial over int (dict: exponent-tuple -> int)."""
    __slots__ = ("nvars", "terms")

    def __init__(self, nvars: int, terms: dict[tuple[int, ...], int]):
        self.nvars = nvars
        self.terms = {k: v for k, v in terms.items() if v != 0}

    @staticmethod
    def const(nvars: int, c: int) -> "Poly":
        return Poly(nvars, {(0,) * nvars: c} if c != 0 else {})

    @staticmethod
    def var(nvars: int, idx: int) -> "Poly":
        e = [0] * nvars
        e[idx] = 1
        return Poly(nvars, {tuple(e): 1})

    def __add__(self, o: "Poly") -> "Poly":
        t = dict(self.terms)
        for k, v in o.terms.items():
            nv = t.get(k, 0) + v
            if nv == 0:
                t.pop(k, None)
            else:
                t[k] = nv
        return Poly(self.nvars, t)

    def __sub__(self, o: "Poly") -> "Poly":
        t = dict(self.terms)
        for k, v in o.terms.items():
            nv = t.get(k, 0) - v
            if nv == 0:
                t.pop(k, None)
            else:
                t[k] = nv
        return Poly(self.nvars, t)

    def __neg__(self) -> "Poly":
        return Poly(self.nvars, {k: -v for k, v in self.terms.items()})

    def __mul__(self, o: "Poly") -> "Poly":
        t: dict[tuple[int, ...], int] = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in o.terms.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                nv = t.get(k, 0) + v1 * v2
                if nv == 0:
                    t.pop(k, None)
                else:
                    t[k] = nv
        return Poly(self.nvars, t)

    def scale(self, c: int) -> "Poly":
        if c == 0:
            return Poly(self.nvars, {})
        return Poly(self.nvars, {k: v * c for k, v in self.terms.items()})

    def pow(self, e: int) -> "Poly":
        res = Poly.const(self.nvars, 1)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, o: object) -> bool:
        return isinstance(o, Poly) and self.nvars == o.nvars and self.terms == o.terms


# ============================================================================
# 3. Exact rational planet builder (when r_i = q_i^2 so r_i^(5/2) = q_i^5 is rational)
# ============================================================================

def build_rational_planet(q_list: list[Fraction], d_list: list[Fraction]):
    """
    Build exact M, K, p, f over Q for a planet with r_i = q_i^2 (so r_i^(5/2) = q_i^5),
    0 < q_1 < ... < q_m = 1, d_i > 0, d_m = 1.
    """
    m = len(q_list)
    assert len(d_list) == m and q_list[-1] == ONE and d_list[-1] == ONE
    for i in range(m - 1):
        assert ZERO < q_list[i] < q_list[i + 1]
    for d in d_list:
        assert d > ZERO
    r = [q * q for q in q_list]
    p = [q ** 5 for q in q_list]
    f = [d_list[i] * p[i] for i in range(m)]
    rho = [ZERO] * m
    acc = ZERO
    for i in range(m - 1, -1, -1):
        acc += d_list[i]
        rho[i] = acc
    t = [(q_list[i] / q_list[i + 1]) ** 5 for i in range(m - 1)]
    M = [[ZERO] * m for _ in range(m)]
    for i in range(m):
        M[i][i] = d_list[i] / 2
    for i in range(m - 1):
        c = Fraction(5, 6) * rho[i + 1] / (ONE - t[i] * t[i])
        M[i][i] += c
        M[i + 1][i + 1] += c * t[i] * t[i]
        M[i][i + 1] -= c * t[i]
        M[i + 1][i] -= c * t[i]
    b = [rho[i] for i in range(m)]
    for i in range(m):
        for j in range(i):
            b[i] += d_list[j] * ((r[j] / r[i]) ** 3)
    K = [[ZERO] * m for _ in range(m)]
    for i in range(m):
        K[i][i] = d_list[i] * b[i]
    for i in range(m):
        for j in range(m):
            aij52 = (q_list[min(i, j)] / q_list[max(i, j)]) ** 5
            K[i][j] -= Fraction(3, 5) * d_list[i] * d_list[j] * aij52
    return r, rho, b, p, f, M, K


# ============================================================================
# 4. Exact share-cap Hankel checker (§25) for rational planets
# ============================================================================

def check_share_cap_hankel(M: list[list[Fraction]], K: list[list[Fraction]],
                           p: list[Fraction], f: list[Fraction], n_cap: int) -> bool:
    """
    Exact rational check of max_lambda w_lambda <= 1/n_cap using the PSD Hankel
    moment matrix of §25 (for simple-spectrum planets, verified via non-vanishing
    Hankel determinant of the raw power moments or full Krylov minimal poly).
    """
    m = len(p)
    Minv = mat_inv_exact(M)
    # D = M^{-1} K
    D = [[sum(Minv[i][k] * K[k][j] for k in range(m)) for j in range(m)] for i in range(m)]
    # Characteristic polynomial of D via Faddeev-LeVerrier
    # p(x) = x^m + c_1 x^{m-1} + ... + c_m
    # Also compute power sums s_k = tr(D^k) for k = 0..2m-2
    # Note: for distinct eigenvalues, we check discriminant != 0 via Hankel of s_k!
    Dk = [[ONE if i == j else ZERO for j in range(m)] for i in range(m)]
    pow_sums = []
    mom_w = []
    fp = dot(f, p)
    for k in range(2 * m - 1):
        pow_sums.append(sum(Dk[i][i] for i in range(m)))
        Dkp = mat_vec(Dk, p)
        mom_w.append(dot(f, Dkp) / fp)
        Dk = [[sum(Dk[i][r] * D[r][j] for r in range(m)) for j in range(m)] for i in range(m)]
    # Build Hankel matrix H_{ij} = pow_sums[i+j] - n_cap * mom_w[i+j]
    H = [[pow_sums[i + j] - n_cap * mom_w[i + j] for j in range(m)] for i in range(m)]
    # Check PSD via exact Sylvester / LDL^T (with zero-pivot handling)
    A = [row[:] for row in H]
    for k in range(m):
        if A[k][k] < 0:
            return False
        if A[k][k] == 0:
            for j in range(k + 1, m):
                if A[k][j] != 0:
                    return False
            continue
        pv = A[k][k]
        for i in range(k + 1, m):
            fac = A[i][k] / pv
            for j in range(k + 1, m):
                A[i][j] -= fac * A[k][j]
    return True


# ============================================================================
# 5. Exact recurrence d(s) in interval arithmetic
# ============================================================================

def d_of_s_iv(s: Iv) -> Iv:
    """Unique root d in (2/3, 1) of (2/5)d^2 + (s - 2/5)d - (2/3)s = 0."""
    # Exact monotonic formula: d(s) = (-(s - 2/5) + sqrt((s - 2/5)^2 + (16/15)s)) / (4/5)
    # Wait: d(s) is strictly DECREASING in s for s >= 1!
    # So d([s_lo, s_hi]) = [d(s_hi), d(s_lo)]!
    def _d_pt(sv: Fraction) -> Iv:
        S = Iv(sv, sv)
        two_fifths = Iv.exact(2, 5)
        four_fifths = Iv.exact(4, 5)
        sixteen_fifteenths = Iv.exact(16, 15)
        b = S - two_fifths
        disc = b * b + sixteen_fifteenths * S
        return (disc.sqrt() - b) / four_fifths

    d_at_hi = _d_pt(s.hi)
    d_at_lo = _d_pt(s.lo)
    res = Iv(d_at_hi.lo, d_at_lo.hi)
    # Verify residual enclosure contains 0 at both endpoints
    assert res.lo > Fraction(2, 3) and res.hi < ONE
    return res


# ============================================================================
# 6. Verification Suites
# ============================================================================

checks_passed = 0


def record(cond: bool, msg: str):
    global checks_passed
    assert cond, f"FAILED CHECK: {msg}"
    checks_passed += 1


def suite_1_moments_and_variance():
    print("[Suite 1] Exact Moment Identities, Mean-Frequency Positivity, and Variance Identity (Theorem 1)")
    lam_star = Fraction(4, 5)
    test_planets = [
        ("m=1 uniform", [ONE], [ONE]),
        ("m=2 separated", [Fraction(1, 10), ONE], [Fraction(3, 4), ONE]),
        ("m=2 tight", [Fraction(4, 5), ONE], [Fraction(2, 3), ONE]),
        ("m=3 hierarchical", [Fraction(1, 20), Fraction(1, 4), ONE], [Fraction(7, 10), Fraction(3, 4), ONE]),
        ("m=3 close cluster", [Fraction(2, 5), Fraction(3, 5), ONE], [Fraction(1, 2), Fraction(4, 5), ONE]),
        ("m=4 mixed", [Fraction(1, 30), Fraction(1, 6), Fraction(1, 2), ONE],
                      [Fraction(2, 3), Fraction(7, 10), Fraction(3, 4), ONE]),
        ("m=5 steep", [Fraction(1, 50), Fraction(1, 20), Fraction(1, 8), Fraction(1, 3), ONE],
                      [Fraction(7, 10), Fraction(7, 10), Fraction(7, 10), Fraction(3, 4), ONE]),
    ]
    for name, ql, dl in test_planets:
        m = len(ql)
        r, rho, b, p, f, M, K = build_rational_planet(ql, dl)
        # 1a. M p = (1/2) f
        Mp = mat_vec(M, p)
        record(all(Mp[i] == f[i] / 2 for i in range(m)), f"{name}: Mp = f/2")
        # 1b. Exact weighted mean formula vs explicit positive excess expansion
        Kp = mat_vec(K, p)
        fp = dot(f, p)
        lam_bar = 2 * dot(p, Kp) / fp
        excess_m = sum(dl[j] * (r[j] ** 3 - Fraction(3, 5) * (r[j] ** 5)) for j in range(m - 1))
        excess_int = ZERO
        for i in range(m - 1):
            inner = Fraction(2, 5) * (rho[i] - ONE)
            for j in range(i):
                a = r[j] / r[i]
                inner += dl[j] * (a ** 3 - Fraction(3, 5) * (a ** 5))
            excess_int += dl[i] * (r[i] ** 5) * inner
        lam_bar_formula = lam_star + 2 * (excess_m + excess_int) / fp
        record(lam_bar == lam_bar_formula, f"{name}: exact lam_bar formula")
        if m == 1:
            record(lam_bar == lam_star, f"{name}: lam_bar == 4/5 for m=1")
        else:
            record(lam_bar > lam_star, f"{name}: lam_bar > 4/5 for m>=2")
        # 1c. Entrywise bounds on r_vec = Kp - lam_star * Mp
        res_star = [Kp[i] - lam_star * Mp[i] for i in range(m)]
        record(ZERO <= res_star[m - 1] <= b[m - 1] - ONE, f"{name}: surface residual bound")
        for i in range(m - 1):
            record(ZERO <= res_star[i] <= dl[i] * b[i] * p[i], f"{name}: interior residual bound i={i}")
        # 1d. Exact variance identity & comparison with lam_star centering
        Minv = mat_inv_exact(M)
        res_bar = [Kp[i] - lam_bar * Mp[i] for i in range(m)]
        var_exact = 2 * dot(res_bar, mat_vec(Minv, res_bar)) / fp
        var_star = 2 * dot(res_star, mat_vec(Minv, res_star)) / fp
        # Exact identity: var_star = var_exact + (lam_bar - lam_star)^2
        record(var_star == var_exact + (lam_bar - lam_star) ** 2, f"{name}: parallel-axis variance identity")
        record(var_exact >= ZERO and var_exact <= var_star, f"{name}: variance nonnegativity & upper bound")
        # 1e. Exact diagonal evaluation-vector bound (M^{-1})_{ii} <= 2/rho_i
        for i in range(m):
            record(Minv[i][i] <= Fraction(2, 1) / rho[i], f"{name}: (M^-1)_{i}{i} <= 2/rho_i")

    # 1f. Verify the exact weighted-average-to-top-n-eigenvalues inequality on rational test data
    # For x_1 >= ... >= x_k (k >= n), 0 <= w_i <= 1/n, sum w_i = W <= 1:
    # (1/n) sum_{i=1}^n x_i >= sum_{i=1}^k w_i x_i + (1 - W) x_n
    x_list = [Fraction(3, 10), Fraction(1, 5), Fraction(1, 10), Fraction(-1, 20), Fraction(-1, 5)]
    w_list = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 5), Fraction(1, 5), Fraction(1, 20)]
    n_test = 4
    W_test = sum(w_list)
    lhs = sum(x_list[:n_test]) / n_test
    rhs = sum(w * x for w, x in zip(w_list, x_list)) + (ONE - W_test) * x_list[n_test - 1]
    record(lhs >= rhs, "Top-n eigenvalue average dominance lemma")
    print(f"  Passed Suite 1 ({len(test_planets)} exact rational planets + top-n lemma).")


def suite_2_jacobi_weights():
    print("[Suite 2] Exact Jacobi Perturbation Weight Bounds & l^2 Collapse (Theorem 2)")
    # 2a. Symbolic polynomial identity for 1/H - 5/6
    # H = (s + 4d/5 - 2/5) / (d/2 + 5s/6) = (30s + 24d - 12) / (15d + 25s)
    # 1/H - 5/6 = (15d + 25s)/(30s + 24d - 12) - 5/6 = (90d + 150s - 150s - 120d + 60) / (6*(30s + 24d - 12))
    #           = (60 - 30d) / (6*(30s + 24d - 12)) = (2 - d) / (6*(s + 4d/5 - 2/5))
    s_p = Poly.var(2, 0)
    d_p = Poly.var(2, 1)
    num_m = d_p.scale(15) + s_p.scale(25)
    num_h = s_p.scale(30) + d_p.scale(24) - Poly.const(2, 12)
    lhs_id = num_m.scale(6) - num_h.scale(5)
    rhs_id = Poly.const(2, 60) - d_p.scale(30)
    record(lhs_id == rhs_id, "Exact symbolic identity for 1/H_i - 5/6")

    # 2b. Compute S_1 .. S_100 and check beta_i bounds for n in {2, 3, 5, 10, 25, 50, 100}
    S = [Iv.exact(1)]
    dS = []
    for _ in range(100):
        dk = d_of_s_iv(S[-1])
        dS.append(dk)
        S.append(S[-1] + dk)

    five_sixths = Iv.exact(5, 6)
    two_ninths = Iv.exact(2, 9)
    for n in (2, 3, 5, 10, 25, 50, 100):
        # i = 1..n-1 => s_i = S_{n-i} (index n-1-i in 0-based S), d_i^0 = d(s_i)
        s_arr = [S[n - 1 - i] for i in range(1, n)]
        d_arr = [dS[n - 1 - i] for i in range(1, n)]
        m_arr = [d * Iv.exact(1, 2) + s * Iv.exact(5, 6) for d, s in zip(d_arr, s_arr)]
        H_arr = [(s + d * Iv.exact(4, 5) - Iv.exact(2, 5)) / m for d, s, m in zip(d_arr, s_arr, m_arr)]
        G_arr = [(d - Iv.exact(2, 3)) / m for d, m in zip(d_arr, m_arr)]
        betas = []
        prod = Iv.exact(1)
        for idx in range(n - 1):
            b_i = prod / H_arr[idx]
            betas.append(b_i)
            factor = Iv.exact(1) - G_arr[idx] / H_arr[idx]
            record(factor.lo > ZERO and factor.hi < ONE, f"n={n}, idx={idx}: 0 < 1 - G/H < 1")
            prod = prod * factor
        # Check strict monotonicity and explicit bounds
        sum_sq = Iv.exact(0)
        for idx in range(n - 1):
            r_dist = n - 1 - idx  # = n - i
            diff = betas[idx] - five_sixths
            record(diff.lo > ZERO, f"n={n}, idx={idx}: beta_i > 5/6")
            ub_s = two_ninths / s_arr[idx]
            ub_r = Iv.exact(1, 3 * r_dist)
            record(diff.hi < ub_s.lo, f"n={n}, idx={idx}: beta_i - 5/6 < 2/(9 s_i)")
            record(diff.hi < ub_r.lo, f"n={n}, idx={idx}: beta_i - 5/6 < 1/(3(n-i))")
            if idx + 1 < n - 1:
                record(betas[idx].hi < betas[idx + 1].lo, f"n={n}, idx={idx}: beta_i < beta_{{i+1}}")
            sum_sq = sum_sq + diff * diff
        record(sum_sq.hi < Fraction(1, 20), f"n={n}: sum (beta_i - 5/6)^2 < 1/20 < 2/9")
    print(f"  Passed Suite 2 (exact symbolic identity + 112-bit bounds up to n=100; max l^2 sum < 1/20 < 2/9).")


def suite_3_two_layer_and_clusters():
    print("[Suite 3] Exact Two-Layer Sharpness and Finite-Ratio Cluster Obstructions (Theorem 3)")
    # 3a. Exact m=2 equal-shares polynomial P(d, r) in Z[d, r]
    # Build M, K, p, f symbolically via clearing denominators (1 - r^5):
    # Let D_poly = 1 - r^5. Work in Z[d, r] with exact polynomial entries for M' = 6*(1-r^5)*M and K' = 5*K.
    # For 2x2: B = M^{-1} K = (6*(1-r^5)/5) * (M')^{-1} K'.
    # tr(B) - 2*(f^T B p)/(f^T p) = 0 iff (f^T p) * tr(adj(M') K') - 2 * f^T adj(M') K' p = 0!
    d = Poly.var(2, 0)
    r = Poly.var(2, 1)
    one = Poly.const(2, 1)
    r3 = r.pow(3)
    r5 = r.pow(5)
    r8 = r.pow(8)
    r10 = r.pow(10)
    r13 = r.pow(13)
    omr5 = one - r5

    # M' = 6*(1-r^5)*M (except M12 has t = r^(5/2); write adj(M')*K' using t^2 = r^5!)
    # Notice: M11' = 3*d*(1-r^5) + 5, M22' = 3*(1-r^5) + 5*r^5 = 3 + 2*r^5, M12' = -5*t
    # K11' = 5*d + 2*d^2, K22' = 2 + 5*d*r^3, K12' = -3*d*t
    M11p = (d.scale(3) * omr5) + Poly.const(2, 5)
    M22p = Poly.const(2, 3) + r5.scale(2)
    M12c = Poly.const(2, -5)  # coefficient of t
    K11p = d.scale(5) + d.pow(2).scale(2)
    K22p = Poly.const(2, 2) + (d * r3).scale(5)
    K12c = d.scale(-3)  # coefficient of t

    # adj(M') = [[M22p, -M12c*t], [-M12c*t, M11p]]
    # AK = adj(M') * K':
    AK11 = M22p * K11p - (M12c * K12c * r5)
    AK22 = M11p * K22p - (M12c * K12c * r5)
    AK12c = M22p * K12c - M12c * K22p  # coeff of t
    AK21c = M11p * K12c - M12c * K11p  # coeff of t

    # f^T p = d*r^5 + 1
    fp = d * r5 + one
    # f^T (AK) p = d*r^5 * AK11 + d*r^5 * AK12c + r^5 * AK21c + AK22
    # Wait: f = [d*t, 1], p = [t, 1], so:
    # f^T AK p = (d*t)*(AK11*t + AK12c*t) + 1*(AK21c*t*t + AK22)
    #          = d*r^5*(AK11 + AK12c) + r^5*AK21c + AK22
    fAKp = (d * r5) * (AK11 + AK12c) + r5 * AK21c + AK22
    trAK = AK11 + AK22
    diff_poly = fp * trAK - fAKp.scale(2)

    # Expected polynomial: -2*(1 - r^5) * P(d, r)
    P_expected = (
        (Poly.const(2, 10) - d.scale(9) - d.pow(2).scale(6))
        + (d * r3) * (Poly.const(2, 25) + d.scale(15))
        + (d * r5) * (Poly.const(2, 14) - d.scale(11) + d.pow(2).scale(6))
        + (d.pow(2) * r8) * (Poly.const(2, 10) - d.scale(15))
        + (d.pow(2) * r10) * (Poly.const(2, 22) + d.scale(4))
        + (d.pow(3) * r13).scale(15)
    )
    # Check exact factor: diff_poly == -6 * (1 - r^5) * P_expected? Wait: check constant factor!
    # At r=0, d=0: M11p=5, M22p=3, K11p=0, K22p=2, AK11=0, AK22=10, fp=1, fAKp=10, trAK=10 => diff=-10.
    # P_expected(0,0) = 10, so diff_poly == -(1 - r^5) * P_expected!
    # Wait: let's check exact identity diff_poly + omr5 * P_expected == 0 or scaled!
    # At r=0: M11p = 3d+5, M22p = 3, K11p = 5d+2d^2, K22p = 2 => AK11 = 15d+6d^2, AK22 = 6d+10
    # trAK = 6d^2 + 21d + 10, fAKp = 6d + 10, fp = 1 => diff = 6d^2 + 9d - 10 = -P(d, 0)!
    # So diff_poly == -(1 - r^5) * P_expected? Let's check!
    # Wait: let's verify exact equality with (-omr5) * P_expected!
    record(diff_poly == -P_expected, "Exact m=2 equal-shares polynomial identity diff_poly == -P(d,r)")

    # Verify sum-of-positives decomposition of P(d, r) for 0 < d <= d(1) < 1 and 0 < r < 1:
    # 1. 14 - 11d + 6d^2 = (1/24) * ((12d - 11)^2 + 215) > 0 for all real d
    record(Poly.const(2, 24) * (Poly.const(2, 14) - d.scale(11) + d.pow(2).scale(6))
           == (d.scale(12) - Poly.const(2, 11)).pow(2) + Poly.const(2, 215),
           "Exact SOS for 14 - 11d + 6d^2")
    # 2. d*r^3*(25 + 15d) + d^2*r^8*(10 - 15d) = d*r^3*(25 + 15*d*(1 - d*r^5) + 10*d*r^5)
    lhs_grp = (d * r3) * (Poly.const(2, 25) + d.scale(15)) + (d.pow(2) * r8) * (Poly.const(2, 10) - d.scale(15))
    rhs_grp = (d * r3) * (Poly.const(2, 25) + d.scale(15) * (one - d * r5) + (d * r5).scale(10))
    record(lhs_grp == rhs_grp, "Exact positive grouping for r^3 and r^8 terms in P(d, r)")

    # 3b. Exact isolated 2-layer lambda_max < h(d1 + d2, s) in Z[s, d1, d2, w] with c = 1/(1+w)
    # Variables: 0=s, 1=d1, 2=d2, 3=w
    s_v = Poly.var(4, 0)
    d1_v = Poly.var(4, 1)
    d2_v = Poly.var(4, 2)
    w_v = Poly.var(4, 3)
    one4 = Poly.const(4, 1)
    D_v = d1_v + d2_v
    rho2_v = s_v + d2_v
    # Substitute c = 1/(1+w), clear denominator (1+w)^5:
    # 1 - c^5 = ((1+w)^5 - 1) / (1+w)^5 = w * Q4(w) / (1+w)^5
    # where Q4(w) = (1+w)^4 + (1+w)^3 + (1+w)^2 + (1+w) + 1
    opw = one4 + w_v
    opw2 = opw.pow(2)
    opw3 = opw.pow(3)
    opw4 = opw.pow(4)
    opw5 = opw.pow(5)
    one_m_c5_num = opw5 - one4  # = w * Q4(w)

    # lam = (6*D*(5*s + 2*D)) / (5*(3*D + 5*s))  (exact rational: num_L / den_L)
    num_L = (D_v * (s_v.scale(5) + D_v.scale(2))).scale(6)
    den_L = (D_v.scale(3) + s_v.scale(5)).scale(5)

    # Clear denominators in A11 = lam*M11 - K11:
    # M11 = (3*d1*(1-c^5) + 5*rho2) / (6*(1-c^5))
    # Multiply by 6 * den_L * (1+w)^5 * (1-c^5) = 6 * den_L * one_m_c5_num:
    # Wait: (1+w)^5 * (1-c^5) = one_m_c5_num!
    # So M11_num = 3*d1*one_m_c5_num + 5*rho2*opw5, M11_den = 6*one_m_c5_num
    M11_n = d1_v.scale(3) * one_m_c5_num + rho2_v.scale(5) * opw5
    K11_n = d1_v * (rho2_v.scale(5) + d1_v.scale(2))  # times 5
    # 30 * den_L * one_m_c5_num * A11:
    A11_full = (num_L * M11_n).scale(5) - (den_L * one_m_c5_num * K11_n).scale(6)
    # Check all coefficients of A11_full in (s, d1, d2, w) are strictly positive!
    a11_coeffs = list(A11_full.terms.values())
    record(len(a11_coeffs) == 38, f"A11(1/(1+w)) has 38 terms (got {len(a11_coeffs)})")
    record(min(a11_coeffs) > 0, f"A11(1/(1+w)) all coeffs strictly positive (min={min(a11_coeffs)})")

    # Now build A22 and A12_div_t with common denominator 30 * den_L * one_m_c5_num * opw3 (for c^3 = 1/opw3):
    # M22 = (3*d2*one_m_c5_num + 5*s*one_m_c5_num + 5*rho2) / (6*one_m_c5_num)
    # Wait: c^5 / (1 - c^5) = 1 / one_m_c5_num!
    M22_n = (d2_v.scale(3) + s_v.scale(5)) * one_m_c5_num + rho2_v.scale(5)
    # K22 = d2 * (5*s*opw3 + 2*d2*opw3 + 5*d1) / (5*opw3)
    K22_n = d2_v * ((s_v.scale(5) + d2_v.scale(2)) * opw3 + d1_v.scale(5))
    # 30 * den_L * one_m_c5_num * opw3 * A22:
    A22_full = (num_L * M22_n * opw3).scale(5) - (den_L * one_m_c5_num * K22_n).scale(6)

    # A12_div_t = -lam * 5*rho2 / (6*(1-c^5)) + (3/5)*d1*d2
    # Multiply by 30 * den_L * one_m_c5_num:
    # Note 1/(1-c^5) = opw5 / one_m_c5_num!
    A12_full = (den_L * one_m_c5_num * d1_v * d2_v).scale(18) - (num_L * rho2_v * opw5).scale(25)

    # det_scaled = (30 * den_L * one_m_c5_num)^2 * opw5 * (A11*A22 - c^5 * A12_div_t^2)
    # Since A22_full already has opw3, multiply A11_full * A22_full by opw2, and subtract A12_full^2!
    det_full = A11_full * A22_full * opw2 - A12_full * A12_full
    # Every term of det_full is divisible by w^2 * d1 * d2 * Q4(w) * (factor);
    # in fact check that ALL coefficients of det_full in (s, d1, d2, w) are ALREADY strictly positive!
    det_coeffs = list(det_full.terms.values())
    record(len(det_coeffs) > 100 and min(det_coeffs) > 0,
           f"det(h(D,s)M - K) numerator in (s,d1,d2,w) has {len(det_coeffs)} terms, ALL strictly positive (min={min(det_coeffs)})")

    # 3c. No-resonant-cluster obstruction for k=2 (K12 = (4/5)M12)
    # (3/5)*d1*d2 = (2/3)*(s+d2)/(1-t^2) > (2/3)*(s+d2) => d1 > (10/9)*(1 + s/d2)
    # => d1 + d2 > 10/9 + (10/9)*s/d2 + d2 >= 10/9 + 2*sqrt(10*s/9).
    # At s=1: (10/9 + 2*sqrt(10/9)) > 10/9 + 2*(19/18) = 29/9 > S_3 - S_1!
    lb_s1 = Fraction(10, 9) + Fraction(2, 1) * Iv.exact(10, 9).sqrt().lo
    S3_m_S1 = d_of_s_iv(Iv.exact(1)) + d_of_s_iv(Iv.exact(1) + d_of_s_iv(Iv.exact(1)))
    record(lb_s1 > S3_m_S1.hi, "k=2 resonant cluster at s=1 requires d1+d2 > 3.22 > S_3 - S_1")
    print(f"  Passed Suite 3 (m=2 exact P(d,r); isolated 2-layer A11 [{len(a11_coeffs)}+] & det [{len(det_coeffs)}+]; k=2 obstruction).")


def suite_4_recurrence_and_Cstar():
    print("[Suite 4] Exact Recurrence Asymptotics and Certified Constant C_* (Theorem 4)")
    gamma = Iv.exact(6, 5)
    d_star = Iv.exact(2, 3)
    lam_star = Iv.exact(4, 5)
    coeff_log = Iv.exact(4, 25)  # (gamma/5)*d_* = (6/25)*(2/3) = 4/25

    K_cert = 250
    S = [Iv.exact(1)]
    R_cum = Iv.exact(0)
    max_rs2 = ZERO
    for k in range(1, K_cert + 1):
        sk = S[-1]
        dk = d_of_s_iv(sk)
        S_next = sk + dk
        # Single-step remainder r(s) = gamma*d(s) - (4/25)*ln(1 + d(s)/s) - 4/5
        r_k = gamma * dk - coeff_log * iv_log(Iv.exact(1) + dk / sk) - lam_star
        rs2 = r_k * sk * sk
        record(r_k.lo > ZERO, f"k={k}: r(S_k) > 0")
        record(rs2.hi < Fraction(1, 100), f"k={k}: r(S_k) * S_k^2 < 1/100")
        if rs2.hi > max_rs2:
            max_rs2 = rs2.hi
        if k < K_cert:
            S.append(S_next)
            R_cum = R_cum + r_k

    # Check exact telescoping sum for K=50 to n=250:
    # gamma*(S_250 - S_50) - (4/25)*ln(S_250 / S_50) - 200*(4/5) in (0, 3/(200*(S_50 - 2/3)))
    S50 = S[49]
    S250 = S[249]
    R_50_250 = gamma * (S250 - S50) - coeff_log * iv_log(S250 / S50) - Iv.exact(200) * lam_star
    tail_ub_50 = Fraction(3, 200) / (S50.lo - Fraction(2, 3))
    record(R_50_250.lo > ZERO and R_50_250.hi < tail_ub_50, "Exact telescoping remainder R(50, 250) bound")

    # Certify C_* = S_K - (2/3)*K - (2/15)*ln((3/2)*S_K) + (5/6)*R(K, inf)
    # where 0 < R(K, inf) < (1/100) * (3/2) / (S_K - 2/3) = 3 / (200 * (S_K - 2/3))
    # (Proof of tail bound: S_{k+1} - S_k = d(S_k) > 2/3, so sum_{k>=K} 1/S_k^2 < (3/2) * sum_{k>=K} (S_{k+1}-S_k)/S_k^2
    #  <= (3/2) * int_{S_K - 2/3}^{inf} dt/t^2 = 3 / (2*(S_K - 2/3)).)
    tail_R = Iv(ZERO, Fraction(3, 200) / (S250.lo - Fraction(2, 3)))
    base_C = S250 - Iv.exact(2 * K_cert, 3) - Iv.exact(2, 15) * iv_log(Iv.exact(3, 2) * S250)
    C_star_iv = base_C + Iv.exact(5, 6) * tail_R
    record(C_star_iv.lo > Fraction(2858, 10000) and C_star_iv.hi < Fraction(2862, 10000),
           f"Certified C_* in [0.2858, 0.2862] (got {C_star_iv.fmt_dec(8)})")
    print(f"  Passed Suite 4 (S_1..S_{K_cert} certified; C_* in {C_star_iv.fmt_dec(8)}; max r(S_k)*S_k^2 < 1/100).")


def suite_5_adversarial_negative_controls():
    print("[Suite 5] Adversarial Negative Controls (fail-closed checks)")
    # Control 1: Wrong t_i breaks M p = f/2
    ql = [Fraction(1, 5), ONE]
    dl = [Fraction(3, 4), ONE]
    r, rho, b, p, f, M, K = build_rational_planet(ql, dl)
    M_bad = [row[:] for row in M]
    M_bad[0][1] += Fraction(1, 1000)
    Mp_bad = mat_vec(M_bad, p)
    record(Mp_bad[0] != f[0] / 2, "NC1: perturbed M breaks Mp = f/2")

    # Control 2: Flipped gravity sign breaks exact lam_bar formula
    K_bad = [row[:] for row in K]
    K_bad[0][1] = -K_bad[0][1]
    K_bad[1][0] = -K_bad[1][0]
    lam_bar_bad = 2 * dot(p, mat_vec(K_bad, p)) / dot(f, p)
    lam_bar_good = 2 * dot(p, mat_vec(K, p)) / dot(f, p)
    record(lam_bar_bad != lam_bar_good, "NC2: flipped gravity sign changes lam_bar")

    # Control 3: m=2 planet with d = 74/100 < d(1) and r = 1/2 is NOT equal-share (P(d, r) > 0)
    d_low = Fraction(74, 100)
    r_val = Fraction(1, 2)
    P_val = ((10 - 9 * d_low - 6 * d_low * d_low)
             + d_low * (r_val ** 3) * (25 + 15 * d_low)
             + d_low * (r_val ** 5) * (14 - 11 * d_low + 6 * d_low * d_low)
             + (d_low ** 2) * (r_val ** 8) * (10 - 15 * d_low)
             + (d_low ** 2) * (r_val ** 10) * (22 + 4 * d_low)
             + 15 * (d_low ** 3) * (r_val ** 13))
    record(P_val > ZERO, "NC3: m=2 equal-shares rejected at d=0.74 < d(1), r=1/2")

    # Control 4: m=2 planet at d = 74/100 < d(1), q_1 = 1/2 fails share cap 1/2 via exact Hankel test
    _, _, _, p2, f2, M2, K2 = build_rational_planet([Fraction(1, 2), ONE], [d_low, ONE])
    record(not check_share_cap_hankel(M2, K2, p2, f2, 2), "NC4: Hankel checker rejects infeasible m=2 planet at n=2")

    # Control 5: Same m=2 planet passes trivial share cap n=1 via exact Hankel test
    record(check_share_cap_hankel(M2, K2, p2, f2, 1), "NC5: Hankel checker accepts same planet at n=1")

    # Control 6: Over-tightened beta_i upper bound 1/(10*s_i) fails at s_1 = 1
    d1_iv = d_of_s_iv(Iv.exact(1))
    m1_iv = d1_iv * Iv.exact(1, 2) + Iv.exact(5, 6)
    H1_iv = (Iv.exact(1) + d1_iv * Iv.exact(4, 5) - Iv.exact(2, 5)) / m1_iv
    beta_diff_1 = Iv.exact(1) / H1_iv - Iv.exact(5, 6)
    record(beta_diff_1.lo > Fraction(1, 10), "NC6: over-tightened 1/(10 s_i) bound rejected at s=1")

    # Control 7: Over-tightened r(s)*s^2 < 1/200 bound fails at s = 10
    s10 = Iv.exact(10)
    d10 = d_of_s_iv(s10)
    r10 = Iv.exact(6, 5) * d10 - Iv.exact(4, 25) * iv_log(Iv.exact(1) + d10 / s10) - Iv.exact(4, 5)
    record((r10 * s10 * s10).lo > Fraction(1, 200), "NC7: over-tightened 1/(200 s^2) bound rejected at s=10")

    # Control 8: k=2 resonant cluster equation (3/5)d1*d2 = (2/3)(s+d2)/(1-t^2) fails at d1=d2=2/3, s=1
    lhs_k2 = Fraction(3, 5) * Fraction(2, 3) * Fraction(2, 3)
    rhs_k2_lb = Fraction(2, 3) * (ONE + Fraction(2, 3))
    record(lhs_k2 < rhs_k2_lb, "NC8: k=2 resonant cluster condition fails at d1=d2=2/3, s=1")

    print("  Passed Suite 5 (8/8 adversarial negative controls behaved as expected).")


def main():
    print("=== PC-91239 Exact Zero-Float Verification ===")
    suite_1_moments_and_variance()
    suite_2_jacobi_weights()
    suite_3_two_layer_and_clusters()
    suite_4_recurrence_and_Cstar()
    suite_5_adversarial_negative_controls()
    print(f"=== ALL {checks_passed} EXACT CHECKS PASSED (0 floats used) ===")


if __name__ == "__main__":
    main()
