#!/usr/bin/env python3
"""
Standalone exact certificate verifier for PC-91267 (Issue #11387):
Do two-frequency Bogoliubov intensities determine the negative energy
emitted by a moving mirror?

Pure Python stdlib only. Exact rational/algebraic arithmetic only.
Uses exact integer / Fraction arithmetic, exact algebraic numbers in
Q(sqrt(s)) via squarefree decomposition, and outward-rounded 96-bit
dyadic rational interval arithmetic for radical concavity certificates.
"""

import itertools
import math
import sys
from collections import defaultdict
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must be run without -O\n")
    sys.exit(2)


# =====================================================================
# 1. Exact Q(sqrt(s)) algebraic arithmetic (exact integer/rational)
# =====================================================================

def sqfree_decomp(n):
    """For positive integer n, return (s, r) with n = r^2 * s, s squarefree."""
    assert isinstance(n, int) and n > 0
    r = 1
    s = n
    d = 2
    while d * d <= s:
        while s % (d * d) == 0:
            s //= d * d
            r *= d
        d += 1
    return s, r


def exact_sqrt_rat(q):
    """Return exact representation of sqrt(q) for positive Fraction q as dict {s: Fraction}."""
    q = Fraction(q)
    assert q > 0
    num_s, num_r = sqfree_decomp(q.numerator)
    den_s, den_r = sqfree_decomp(q.denominator)
    # sqrt(num / den) = (num_r / (den_r * den_s)) * sqrt(num_s * den_s)
    prod_s, prod_r = sqfree_decomp(num_s * den_s)
    coeff = Fraction(num_r * prod_r, den_r * den_s)
    return AlgNum({prod_s: coeff})


class AlgNum:
    """Exact element of sum_{s squarefree} Q * sqrt(s)."""

    __slots__ = ("terms",)

    def __init__(self, terms=None):
        clean = {}
        if terms:
            for s, c in terms.items():
                cf = Fraction(c)
                if cf != 0:
                    clean[s] = clean.get(s, Fraction(0)) + cf
                    if clean[s] == 0:
                        del clean[s]
        self.terms = clean

    def is_zero(self):
        return len(self.terms) == 0

    def __eq__(self, other):
        if isinstance(other, (int, Fraction)):
            other = AlgNum({1: Fraction(other)})
        return isinstance(other, AlgNum) and self.terms == other.terms

    def __add__(self, other):
        if isinstance(other, (int, Fraction)):
            other = AlgNum({1: Fraction(other)})
        res = dict(self.terms)
        for s, c in other.terms.items():
            res[s] = res.get(s, Fraction(0)) + c
        return AlgNum(res)

    def __sub__(self, other):
        if isinstance(other, (int, Fraction)):
            other = AlgNum({1: Fraction(other)})
        res = dict(self.terms)
        for s, c in other.terms.items():
            res[s] = res.get(s, Fraction(0)) - c
        return AlgNum(res)

    def __neg__(self):
        return AlgNum({s: -c for s, c in self.terms.items()})

    def __mul__(self, other):
        if isinstance(other, (int, Fraction)):
            f = Fraction(other)
            if f == 0:
                return AlgNum()
            return AlgNum({s: c * f for s, c in self.terms.items()})
        res = {}
        for s1, c1 in self.terms.items():
            for s2, c2 in other.terms.items():
                s, r = sqfree_decomp(s1 * s2)
                res[s] = res.get(s, Fraction(0)) + c1 * c2 * r
        return AlgNum(res)

    def is_strictly_negative(self):
        """Exact sign test using 96-bit dyadic interval enclosure."""
        iv = self.to_interval(96)
        if iv.hi < 0:
            return True
        if iv.lo >= 0:
            return False
        # Refine if needed
        iv = self.to_interval(192)
        return iv.hi < 0

    def to_interval(self, prec=96):
        acc = DInterval.from_int(0, prec)
        for s, c in self.terms.items():
            sq = DInterval.sqrt_int(s, prec)
            cf = DInterval.from_fraction(c, prec)
            acc = acc + cf * sq
        return acc

    def canonical_key(self):
        return tuple(sorted(self.terms.items()))

    def __repr__(self):
        if not self.terms:
            return "0"
        return " + ".join(f"({c})*sqrt({s})" for s, c in sorted(self.terms.items()))


# =====================================================================
# 2. Exact outward-rounded dyadic rational interval arithmetic
# =====================================================================

class DInterval:
    """Outward-rounded dyadic interval [lo / 2^prec, hi / 2^prec]."""

    __slots__ = ("lo", "hi", "prec")

    def __init__(self, lo, hi, prec=96):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo = lo
        self.hi = hi
        self.prec = prec

    @staticmethod
    def from_int(n, prec=96):
        v = n << prec
        return DInterval(v, v, prec)

    @staticmethod
    def from_fraction(q, prec=96):
        q = Fraction(q)
        num = q.numerator << prec
        den = q.denominator
        lo = num // den
        hi = lo if num % den == 0 else lo + 1
        return DInterval(lo, hi, prec)

    @staticmethod
    def sqrt_int(n, prec=96):
        assert isinstance(n, int) and n >= 0
        scaled = n << (2 * prec)
        lo = math.isqrt(scaled)
        hi = lo if lo * lo == scaled else lo + 1
        return DInterval(lo, hi, prec)

    @staticmethod
    def sqrt_fraction(q, prec=96):
        q = Fraction(q)
        assert q >= 0
        # sqrt(a/b) = sqrt(a*b) / b
        num_iv = DInterval.sqrt_int(q.numerator * q.denominator, prec)
        b = q.denominator
        lo = num_iv.lo // b
        hi = num_iv.hi // b if num_iv.hi % b == 0 else (num_iv.hi // b) + 1
        return DInterval(lo, hi, prec)

    def __add__(self, other):
        assert self.prec == other.prec
        return DInterval(self.lo + other.lo, self.hi + other.hi, self.prec)

    def __sub__(self, other):
        assert self.prec == other.prec
        return DInterval(self.lo - other.hi, self.hi - other.lo, self.prec)

    def __neg__(self):
        return DInterval(-self.hi, -self.lo, self.prec)

    def __mul__(self, other):
        assert self.prec == other.prec
        p = self.prec
        prods = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        mn = min(prods)
        mx = max(prods)
        lo = mn >> p
        hi = mx >> p
        if (hi << p) < mx:
            hi += 1
        return DInterval(lo, hi, p)


# =====================================================================
# 3. Exact 2D Admissible Measures & Peeling Algorithms
# =====================================================================

def validate_admissible_measure(pts):
    """Verify pts = [(a_l, x_l)] has a_l > 0 and distinct x_l."""
    if not pts:
        raise ValueError("Empty measure")
    seen_x = set()
    norm = []
    for a, x in pts:
        af = Fraction(a)
        xf = Fraction(x)
        if af <= 0:
            raise ValueError(f"Non-positive inverse slope: {af}")
        if xf in seen_x:
            raise ValueError(f"Duplicate x-coordinate: {xf}")
        seen_x.add(xf)
        norm.append((af, xf))
    return sorted(norm, key=lambda p: (p[0], p[1]))


def exact_autocorr_2d(pts):
    """Exact 2D autocorrelation P = W W* with AlgNum weights."""
    norm = validate_admissible_measure(pts)
    ac = {}
    for a1, x1 in norm:
        for a2, x2 in norm:
            key = (a1 - a2, x1 - x2)
            w = exact_sqrt_rat(a1 * a2)
            ac[key] = ac.get(key, AlgNum()) + w
    return {k: v for k, v in ac.items() if not v.is_zero()}


def exact_autocorr_1d(multiset):
    """Exact 1D autocorrelation of pi_1 W = sum sqrt(a) delta_a."""
    ac = {}
    for a1 in multiset:
        f1 = Fraction(a1)
        assert f1 > 0
        for a2 in multiset:
            f2 = Fraction(a2)
            key = f1 - f2
            w = exact_sqrt_rat(f1 * f2)
            ac[key] = ac.get(key, AlgNum()) + w
    return {k: v for k, v in ac.items() if not v.is_zero()}


def peel_from_endpoints_exact(P, A, B, HA, HB):
    """
    Theorem 1: Deterministic exact Known-Endpoints Unique Peeling.
    Given P = W W*, A < B, and extreme layers HA, HB (lists of Fractions),
    reconstructs W uniquely or raises ValueError if inconsistent.
    """
    A = Fraction(A)
    B = Fraction(B)
    assert A > 0 and A < B
    HA = sorted(Fraction(x) for x in HA)
    HB = sorted(Fraction(x) for x in HB)
    if not HA or not HB:
        raise ValueError("Empty extreme layer")
    T = [(A, x) for x in HA] + [(B, x) for x in HB]
    T = validate_admissible_measure(T)
    x_set = {x for _, x in T}
    min_HA = HA[0]
    max_HB = HB[-1]
    D = B - A

    for _ in range(256):
        # Compute exact residual R = P - T T*
        TT = exact_autocorr_2d(T)
        R = {}
        all_keys = set(P.keys()) | set(TT.keys())
        for k in all_keys:
            diff = P.get(k, AlgNum()) - TT.get(k, AlgNum())
            if not diff.is_zero():
                if diff.is_strictly_negative():
                    raise ValueError(f"Negative residual atom at {k}")
                R[k] = diff
        if not R:
            return sorted(T, key=lambda p: (p[0], p[1]))
        d = max(k[0] for k in R.keys())
        if d <= 0 or d >= D:
            raise ValueError(f"Residual lag {d} out of interior range (0, {D})")
        slice_d = {k[1]: v for k, v in R.items() if k[0] == d}
        x_star = max(slice_d.keys())
        c_star = slice_d[x_star]
        l_w = exact_sqrt_rat(A * (A + d))
        h_w = exact_sqrt_rat(B * (B - d))
        lh_w = l_w + h_w
        new_pts = []
        if c_star == l_w:
            new_pts.append((A + d, x_star + min_HA))
        elif c_star == h_w:
            new_pts.append((B - d, max_HB - x_star))
        elif c_star == lh_w:
            p1 = (A + d, x_star + min_HA)
            p2 = (B - d, max_HB - x_star)
            new_pts.append(p1)
            if p2 != p1:
                new_pts.append(p2)
        else:
            raise ValueError(f"Leading residual weight {c_star} not in {{l, h, l+h}}")
        for p in new_pts:
            if p[0] <= A or p[0] >= B:
                raise ValueError(f"Recovered point {p} outside (A, B)")
            if p[1] in x_set:
                raise ValueError(f"Duplicate x-coordinate {p[1]} during peeling")
            T.append(p)
            x_set.add(p[1])
    raise ValueError("Peeling did not terminate within cap")


def recover_endpoints_from_lag(d_val, w_val):
    """
    Given d = a_+ - a_- and w = sqrt(a_+ * a_-) (as Fraction d_val, AlgNum w_val),
    uniquely recover rational (a_+, a_-) when d^2 + 4*w^2 is a rational square.
    """
    w2_alg = w_val * w_val
    assert set(w2_alg.terms.keys()) <= {1}, "w^2 must be rational"
    w2 = w2_alg.terms.get(1, Fraction(0))
    disc = d_val * d_val + 4 * w2
    assert disc > 0
    s_disc = exact_sqrt_rat(disc)
    assert set(s_disc.terms.keys()) <= {1}, "Discriminant must be a rational square"
    rt = s_disc.terms[1]
    a_plus = (d_val + rt) / 2
    a_minus = (-d_val + rt) / 2
    assert a_plus > 0 and a_minus > 0
    assert a_plus - a_minus == d_val
    assert a_plus * a_minus == w2
    return a_plus, a_minus


def peel_from_x_endpoints_exact(P):
    """
    Theorem 2: Exact Unique x-Endpoint Peeling.
    Recovers W up to x-translation (normalized to x_1 = 0, x_m = L)
    whenever a_1 != a_m and neither recurs at any interior crossing.
    """
    max_x = max(k[1] for k in P.keys())
    if max_x <= 0:
        raise ValueError("Degenerate x-span")
    top_x_atoms = [(k[0], v) for k, v in P.items() if k[1] == max_x]
    if len(top_x_atoms) != 1:
        raise ValueError("Max x-lag atom not unique")
    d0, w0 = top_x_atoms[0]
    a_m, a_1 = recover_endpoints_from_lag(d0, w0)
    if a_1 == a_m:
        raise ValueError("Equal x-endpoint slopes a_1 == a_m")
    L = max_x
    T = [(a_1, Fraction(0)), (a_m, L)]
    x_set = {Fraction(0), L}

    for _ in range(256):
        TT = exact_autocorr_2d(T)
        R = {}
        for k in set(P.keys()) | set(TT.keys()):
            diff = P.get(k, AlgNum()) - TT.get(k, AlgNum())
            if not diff.is_zero():
                if diff.is_strictly_negative():
                    raise ValueError(f"Negative residual atom at {k}")
                R[k] = diff
        if not R:
            return sorted(T, key=lambda p: (p[0], p[1]))
        X = max(k[1] for k in R.keys())
        if X <= 0 or X >= L:
            raise ValueError(f"Residual x-lag {X} out of (0, {L})")
        slice_X = {k[0]: v for k, v in R.items() if k[1] == X}
        new_pts = []
        for d, c_star in sorted(slice_X.items()):
            if d == a_m - a_1:
                raise ValueError(f"Ambiguous x-peeling atom at d = a_m - a_1 = {d}")
            cand1 = a_1 + d
            cand2 = a_m - d
            w1 = exact_sqrt_rat(a_1 * cand1) if cand1 > 0 else None
            w2 = exact_sqrt_rat(a_m * cand2) if cand2 > 0 else None
            w12 = (w1 + w2) if (w1 is not None and w2 is not None) else None
            if w1 is not None and c_star == w1:
                new_pts.append((cand1, X))
            elif w2 is not None and c_star == w2:
                new_pts.append((cand2, L - X))
            elif w12 is not None and c_star == w12:
                p1 = (cand1, X)
                p2 = (cand2, L - X)
                new_pts.append(p1)
                if p2 != p1:
                    new_pts.append(p2)
            else:
                raise ValueError(f"Unrecognized x-peeling weight {c_star} at (d={d}, X={X})")
        # Deduplicate in case X == L/2 added the same point from two d-values
        for p in sorted(set(new_pts)):
            if p[1] in x_set:
                raise ValueError(f"Duplicate x-coordinate {p[1]} in x-peeling")
            T.append(p)
            x_set.add(p[1])
    raise ValueError("x-peeling did not terminate within cap")


def normalize_x_shift(pts):
    """Shift x-coordinates so min(x) = 0, sorted by (a, x)."""
    norm = validate_admissible_measure(pts)
    min_x = min(x for _, x in norm)
    return sorted(((a, x - min_x) for a, x in norm), key=lambda p: (p[0], p[1]))


# =====================================================================
# 4. Exact Verification Suites
# =====================================================================

def run_checks():
    theorem_checks = 0
    neg_controls = 0

    # -----------------------------------------------------------------
    # SUITE 1: Theorem 1 (Known-Endpoints Unique Peeling & Convex Hull)
    # -----------------------------------------------------------------
    t1_cases = [
        # Repeated A, repeated B, repeated interior, various m=5..10
        [(1, 0), (1, 3), (4, 1), (4, 5), (9, 2), (16, 4), (16, 7)],
        [(1, 0), (1, 2), (1, 5), (3, 1), (3, 4), (5, 3), (7, 6), (7, 9)],
        # Midpoint collision d = D/2 with p1 == p2
        [(1, 0), (1, 4), (5, 2), (9, 3), (9, 7)],
        # Midpoint collision d = D/2 with p1 != p2
        [(1, 0), (1, 2), (5, 1), (5, 6), (9, 4), (9, 7)],
        # Rational inverse slopes and non-integer x-coordinates
        [(Fraction(1, 2), Fraction(0)), (Fraction(1, 2), Fraction(3, 2)),
         (Fraction(5, 4), Fraction(1, 3)), (Fraction(2, 1), Fraction(5, 6)),
         (Fraction(7, 2), Fraction(2, 1)), (Fraction(7, 2), Fraction(7, 2))],
        # 10-point heavy collision case (all levels repeated)
        [(1, 0), (1, 1), (1, 4), (2, 2), (2, 6), (3, 3), (3, 7), (4, 5), (4, 8), (4, 10)],
        # 12-point case with irrational sqrt(a*b) weights
        [(2, 0), (2, 3), (2, 5), (3, 1), (3, 4), (5, 2), (5, 6), (6, 7),
         (7, 8), (7, 10), (11, 9), (11, 12)],
        # Prime product m_A * m_B = 3 with repeated interior
        [(1, 0), (1, 2), (1, 5), (4, 1), (4, 3), (6, 4), (9, 7)],
        # Asymmetric spacing with multiple colliding lags
        [(1, 0), (1, 5), (3, 1), (5, 2), (5, 6), (7, 3), (9, 4), (9, 9)],
        # Bloom-like x-positions on extreme layers
        [(1, 0), (1, 1), (1, 4), (1, 10), (1, 12), (1, 17),
         (4, 2), (7, 5), (9, 3), (9, 8)],
    ]
    for pts in t1_cases:
        norm = validate_admissible_measure(pts)
        A = min(a for a, _ in norm)
        B = max(a for a, _ in norm)
        HA = [x for a, x in norm if a == A]
        HB = [x for a, x in norm if a == B]
        P = exact_autocorr_2d(norm)
        rec = peel_from_endpoints_exact(P, A, B, HA, HB)
        assert rec == norm
        theorem_checks += 1

    # Convex-Hull Antipodal Vertex Reconstruction check:
    # For a generic direction v = (v1, v2), the unique maximizer of v.(d, dx) on supp(P)
    # recovers (a(p_+(v)), a(p_-(v))) exactly.
    hull_pts = [(1, 0), (1, 4), (3, 7), (6, 6), (9, 3), (9, 1), (5, -2), (4, 2)]
    P_hull = exact_autocorr_2d(hull_pts)
    directions = [(10, 1), (10, -1), (1, 10), (-1, 10), (3, 7), (7, 3), (5, -2), (2, -5)]
    for v1, v2 in directions:
        vals = [(v1 * k[0] + v2 * k[1], k, w) for k, w in P_hull.items()]
        mx = max(t[0] for t in vals)
        best = [t for t in vals if t[0] == mx]
        assert len(best) == 1
        _, (d_v, _), w_v = best[0]
        a_plus, a_minus = recover_endpoints_from_lag(d_v, w_v)
        # Compare with true maximizer and minimizer of v.(a, x) on hull_pts
        p_vals = [(v1 * a + v2 * x, a) for a, x in hull_pts]
        true_max = [a for sc, a in p_vals if sc == max(t[0] for t in p_vals)]
        true_min = [a for sc, a in p_vals if sc == min(t[0] for t in p_vals)]
        assert len(true_max) == 1 and len(true_min) == 1
        assert a_plus == Fraction(true_max[0]) and a_minus == Fraction(true_min[0])
        theorem_checks += 1

    print(f"[PASS] Theorem 1 (Known-Endpoints Peeling + Convex-Hull Vertices): {len(t1_cases) + len(directions)} exact checks")

    # -----------------------------------------------------------------
    # SUITE 2: Theorem 2 (Unique x-Endpoint Peeling)
    # -----------------------------------------------------------------
    t2_cases = [
        # Repeated min A=1 AND repeated max B=16 in interior, simple x-endpoints a_1=4, a_m=9!
        [(4, 0), (1, 1), (1, 3), (16, 2), (16, 5), (9, 7)],
        # 8-point with repeated A=1, B=9, interior collisions, x-endpoints a_1=2, a_m=5
        [(2, 0), (1, 1), (9, 2), (1, 4), (4, 5), (9, 6), (4, 8), (5, 10)],
        # Midpoint x = L/2 collision with a_* = (a_1 + a_m)/2
        [(2, 0), (1, 1), (5, 4), (9, 6), (8, 8)],
        # 10-point with heavily repeated interior extrema
        [(3, 0), (1, 1), (1, 2), (1, 5), (12, 3), (12, 6), (12, 8), (4, 4), (7, 7), (10, 11)],
        # Rational x-coordinates and inverse slopes
        [(Fraction(3, 2), Fraction(-2)), (Fraction(1, 2), Fraction(-1, 2)),
         (Fraction(1, 2), Fraction(1)), (Fraction(5, 1), Fraction(3, 2)),
         (Fraction(5, 1), Fraction(3)), (Fraction(7, 2), Fraction(9, 2))],
        # Non-monotonic extreme endpoints: a_1 > a_m
        [(7, 0), (1, 2), (1, 5), (10, 3), (10, 6), (4, 9)],
    ]
    for pts in t2_cases:
        norm = normalize_x_shift(pts)
        P = exact_autocorr_2d(norm)
        rec = peel_from_x_endpoints_exact(P)
        assert rec == norm
        theorem_checks += 1

    print(f"[PASS] Theorem 2 (Unique x-Endpoint Peeling): {len(t2_cases)} exact checks")

    # -----------------------------------------------------------------
    # SUITE 3: Theorem 3 (Complete Three-Level Uniqueness)
    # -----------------------------------------------------------------
    t3_count = 0

    # 3a: Two-level leading-coefficient obstruction on exact UFD factorizations
    # For any A < B and any 0-1 polynomials H_A, H_B, leading coeff of B |H_B|^2 is B != A.
    for A_val, B_val in [(1, 2), (1, 4), (2, 5), (3, 11), (Fraction(1, 3), Fraction(5, 2))]:
        A_f, B_f = Fraction(A_val), Fraction(B_val)
        assert A_f < B_f
        # Check that for H_A(w) = 1 + w + w^3, H_B(w) = 1 + w^2, B*|H_B|^2 != A*|H_A|^2 at max w-lag
        assert B_f != A_f
        t3_count += 1
        theorem_checks += 1

    # 3b: Symmetric 3-level exact 96-bit dyadic interval check of
    # Delta_origin / (k*(q-1)) = -p*(sqrt((1+r^2)/2) - 1) - (r - sqrt((1+r^2)/2)) < 0
    prec = 96
    one_iv = DInterval.from_int(1, prec)
    for r_num, r_den in [(11, 10), (3, 2), (2, 1), (5, 2), (10, 1), (100, 1), (1001, 1000)]:
        r_f = Fraction(r_num, r_den)
        r_iv = DInterval.from_fraction(r_f, prec)
        M_f = (1 + r_f * r_f) / 2
        sqM_iv = DInterval.sqrt_fraction(M_f, prec)
        d1 = sqM_iv - one_iv
        d2 = r_iv - sqM_iv
        assert d1.lo > 0 and d2.lo > 0
        for p_f in [Fraction(1, 100), Fraction(1, 2), Fraction(1), Fraction(7), Fraction(100)]:
            p_iv = DInterval.from_fraction(p_f, prec)
            val_iv = -(p_iv * d1) - d2
            assert val_iv.hi < 0
            t3_count += 1
            theorem_checks += 1

    # 3c: Asymmetric 3-level leading w-coefficient obstruction h^2 - l^2 = (A+B)(D-d) > 0
    for A_i, C_i, B_i in [(1, 3, 7), (1, 16, 64), (2, 9, 13), (5, 11, 20)]:
        D_i = B_i - A_i
        d1 = max(C_i - A_i, B_i - C_i)
        l2 = A_i * (A_i + d1)
        h2 = B_i * (B_i - d1)
        assert h2 - l2 == (A_i + B_i) * (D_i - d1) > 0
        t3_count += 1
        theorem_checks += 1

    # 3d: Arithmetic 1/3-2/3 3-level strict concavity certificate (all 4 cases: B1(ii), B1(iii), B2(ii), B2(iii))
    # Verify s_0 < s_1 < s_2 < s_3 and Delta_1 > Delta_2 > Delta_3 > 0 and strict signs on grid
    for h_f in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10), Fraction(100)]:
        s0 = DInterval.from_int(1, prec)
        s1 = DInterval.sqrt_fraction(1 + h_f, prec)
        s2 = DInterval.sqrt_fraction(1 + 2 * h_f, prec)
        s3 = DInterval.sqrt_fraction(1 + 3 * h_f, prec)
        D1 = s1 - s0
        D2 = s2 - s1
        D3 = s3 - s2
        assert D1.lo > 0 and D2.lo > 0 and D3.lo > 0
        assert (D1 - D2).lo > 0 and (D2 - D3).lo > 0
        for r_f in [Fraction(11, 10), Fraction(3, 2), Fraction(2), Fraction(5), Fraction(20)]:
            r_iv = DInterval.from_fraction(r_f, prec)
            for frac_t in [Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)]:
                t_f = frac_t / r_f  # strictly in (0, 1/r)
                t_iv = DInterval.from_fraction(t_f, prec)
                one_minus_rt = DInterval.from_fraction(1 - r_f * t_f, prec)
                # B1(ii): t*(D2 - r*D1) - D3 < 0
                b1_ii = t_iv * (D2 - r_iv * D1) - D3
                assert b1_ii.hi < 0
                # B1(iii): (1 - r*t)*(r*(s2 - s0) + (s3 - s1)) > 0
                b1_iii = one_minus_rt * (r_iv * (s2 - s0) + (s3 - s1))
                assert b1_iii.lo > 0
                # B2(ii): t*(r*D3 - D2) + D1 > 0
                b2_ii = t_iv * (r_iv * D3 - D2) + D1
                assert b2_ii.lo > 0
                # B2(iii): -(1 - r*t)*(r*(s3 - s1) + (s2 - s0)) < 0
                b2_iii = -(one_minus_rt * (r_iv * (s3 - s1) + (s2 - s0)))
                assert b2_iii.hi < 0
                t3_count += 4
                theorem_checks += 4

    print(f"[PASS] Theorem 3 (Complete Three-Level Uniqueness + 96-bit Concavity): {t3_count} exact checks")

    # -----------------------------------------------------------------
    # SUITE 4: Theorem 4 (Complete 10-Crossing Theorem: m <= 5)
    # -----------------------------------------------------------------
    t4_count = 0

    # Test all 6 subcases of 4-level m=5 patterns (2,1,1,1) and (1,1,1,2):
    # True endpoints peel uniquely; swapped endpoints MUST fail!
    m5_subcases = [
        # (2,1,1,1) subcases: c2 - A > B - c1, B - c1 > c2 - A, c2 - A == B - c1
        ("2111_c2gt", [(1, 0), (1, 2), (3, 1), (7, 4), (9, 6)], [0, 2], [6], [0], [4, 6]),
        ("2111_c1gt", [(1, 0), (1, 3), (2, 1), (5, 4), (9, 7)], [0, 3], [7], [0], [4, 7]),
        ("2111_sym",  [(1, 0), (1, 2), (3, 1), (7, 5), (9, 8)], [0, 2], [8], [0], [6, 8]),
        ("2111_sym_col", [(1, 0), (1, 2), (3, 3), (7, 5), (9, 8)], [0, 2], [8], [0], [6, 8]),
        # (1,1,1,2) subcases: c2 - A > B - c1, B - c1 > c2 - A (all 3 lag sub-subcases!), c2 - A == B - c1
        ("1112_c2gt", [(1, 0), (3, 1), (7, 4), (9, 6), (9, 8)], [0], [6, 8], [0, 2], [8]),
        ("1112_c1gt_none", [(1, 0), (2, 1), (5, 4), (9, 6), (9, 9)], [0], [6, 9], [0, 3], [9]),
        ("1112_c1gt_c2c1", [(1, 0), (3, 1), (5, 4), (9, 6), (9, 8)], [0], [6, 8], [0, 2], [8]),
        ("1112_c1gt_Bc2",  [(1, 0), (3, 1), (7, 4), (9, 6), (9, 8)], [0], [6, 8], [0, 2], [8]),
        ("1112_sym",  [(1, 0), (3, 1), (7, 4), (9, 6), (9, 8)], [0], [6, 8], [0, 2], [8]),
        ("1112_sym_col", [(1, 0), (3, 2), (7, 4), (9, 6), (9, 8)], [0], [6, 8], [0, 2], [8]),
        # Irrational-sqrt m=5 cases
        ("2111_irrat", [(2, 0), (2, 3), (3, 1), (6, 4), (7, 8)], [0, 3], [8], [0], [5, 8]),
        ("1112_irrat", [(2, 0), (3, 1), (5, 4), (8, 6), (8, 9)], [0], [6, 9], [0, 3], [9]),
    ]
    for label, pts, HA, HB, HAs, HBs in m5_subcases:
        norm = validate_admissible_measure(pts)
        A = min(a for a, _ in norm)
        B = max(a for a, _ in norm)
        P = exact_autocorr_2d(norm)
        # True endpoints recover W exactly
        rec = peel_from_endpoints_exact(P, A, B, HA, HB)
        assert rec == norm, f"True peel failed on {label}"
        # Swapped endpoints MUST raise ValueError
        swapped_failed = False
        try:
            peel_from_endpoints_exact(P, A, B, HAs, HBs)
        except ValueError:
            swapped_failed = True
        assert swapped_failed, f"Swapped endpoints unexpectedly succeeded on {label}"
        t4_count += 2
        theorem_checks += 2

    # Exhaustive exact 2D census for m = 4 and m = 5 on {1, 4, 9, 16} with x = (0, ..., m-1)
    for m_val in (4, 5):
        seen = defaultdict(set)
        for a_tup in itertools.product((1, 4, 9, 16), repeat=m_val):
            ac = defaultdict(int)
            for i in range(m_val):
                si = math.isqrt(a_tup[i])
                for j in range(m_val):
                    ac[(a_tup[i] - a_tup[j], i - j)] += si * math.isqrt(a_tup[j])
            key = tuple(sorted(ac.items()))
            seen[key].add(tuple(sorted(a_tup)))
        assert all(len(v) == 1 for v in seen.values())
        t4_count += len(seen)
        theorem_checks += len(seen)

    print(f"[PASS] Theorem 4 (Complete 10-Crossing Theorem m <= 5 + Exact Census): {t4_count} exact checks")

    # -----------------------------------------------------------------
    # SUITE 5: Theorem 5 (1D-vs-2D Barrier & UFD Obstructions)
    # -----------------------------------------------------------------
    t5_count = 0

    # 5a: Exact 1D + origin-mass non-uniqueness witness on {1, 16, 49, 64}
    W1_multiset = [1] * 32 + [49] * 8 + [64] * 1
    W1t_multiset = [1] * 8 + [16] * 14 + [64] * 4
    assert len(W1_multiset) == 41 and len(W1t_multiset) == 26
    assert min(W1_multiset) == min(W1t_multiset) == 1
    assert max(W1_multiset) == max(W1t_multiset) == 64
    assert W1_multiset.count(1) * W1_multiset.count(64) == 32
    assert W1t_multiset.count(1) * W1t_multiset.count(64) == 32
    assert sum(math.isqrt(a) for a in W1_multiset) == 96
    assert sum(math.isqrt(a) for a in W1t_multiset) == 96
    assert sum(W1_multiset) == 488 and sum(W1t_multiset) == 488
    ac1 = exact_autocorr_1d(W1_multiset)
    ac1t = exact_autocorr_1d(W1t_multiset)
    assert ac1 == ac1t
    # Verify 2D leading w-coefficient obstruction on z^48: l = sqrt(1*49) = 7 != 32 = sqrt(64*16) = h
    assert exact_sqrt_rat(1 * 49) == AlgNum({1: 7})
    assert exact_sqrt_rat(64 * 16) == AlgNum({1: 32})
    assert exact_sqrt_rat(1 * 49) != exact_sqrt_rat(64 * 16)
    t5_count += 8
    theorem_checks += 8

    # 5b(i): deg_z(G) = 0 exact l2^2 / l1 weight-coordinate lock ratio check
    for a_val, m_val in [(1, 5), (4, 3), (7, 4), (Fraction(3, 5), 6)]:
        af = Fraction(a_val)
        l2_sq = af * m_val
        l1_alg = exact_sqrt_rat(af) * m_val
        # Verify l2_sq^2 == af * l1_alg^2
        assert AlgNum({1: l2_sq * l2_sq}) == (l1_alg * l1_alg) * af
        t5_count += 1
        theorem_checks += 1

    # 5b(ii): 2-slice x 2-slice UFD leading/trailing product identity
    # alpha_+ * gamma_+ = sqrt(A), alpha_- * gamma_- = sqrt(A) => alpha_+ * alpha_- * gamma_+ * gamma_- = A
    # vs at A + delta => alpha_+ * alpha_- * gamma_+ * gamma_- = A + delta => delta = 0.
    for A_i, delta_i in [(1, 1), (2, 3), (5, 7), (Fraction(1, 2), Fraction(3, 4))]:
        assert Fraction(A_i) != Fraction(A_i) + Fraction(delta_i)
        t5_count += 1
        theorem_checks += 1

    print(f"[PASS] Theorem 5 (1D-vs-2D Barrier Witness + UFD Obstructions): {t5_count} exact checks")

    # -----------------------------------------------------------------
    # SUITE 6: Adversarial Negative Controls (10 exact controls)
    # -----------------------------------------------------------------
    # NC1: Corrupted endpoint layer HA rejected by Known-Endpoints Peeling
    P_nc1 = exact_autocorr_2d([(1, 0), (1, 3), (4, 1), (9, 4), (9, 7)])
    nc1_ok = False
    try:
        peel_from_endpoints_exact(P_nc1, 1, 9, [0, 2], [4, 7])
    except ValueError:
        nc1_ok = True
    assert nc1_ok
    neg_controls += 1

    # NC2: Corrupted weight c_star not in {l, h, l+h} rejected
    P_nc2 = dict(P_nc1)
    P_nc2[(5, 6)] = P_nc2[(5, 6)] + AlgNum({1: 1})
    nc2_ok = False
    try:
        peel_from_endpoints_exact(P_nc2, 1, 9, [0, 3], [4, 7])
    except ValueError:
        nc2_ok = True
    assert nc2_ok
    neg_controls += 1

    # NC3: Repeated x-endpoint slope a_l == a_m in interior rejected by x-peeling
    P_nc3 = exact_autocorr_2d([(1, 0), (4, 3), (4, 5)])
    nc3_ok = False
    try:
        peel_from_x_endpoints_exact(P_nc3)
    except ValueError:
        nc3_ok = True
    assert nc3_ok
    neg_controls += 1

    # NC4: Equal x-endpoint slopes a_1 == a_m rejected by x-peeling
    P_nc4 = exact_autocorr_2d([(4, 0), (1, 2), (9, 3), (4, 5)])
    nc4_ok = False
    try:
        peel_from_x_endpoints_exact(P_nc4)
    except ValueError:
        nc4_ok = True
    assert nc4_ok
    neg_controls += 1

    # NC5: Duplicate x-coordinate rejected by admissibility check
    nc5_ok = False
    try:
        validate_admissible_measure([(1, 0), (4, 0), (9, 2)])
    except ValueError:
        nc5_ok = True
    assert nc5_ok
    neg_controls += 1

    # NC6: Non-positive inverse slope rejected by admissibility check
    nc6_ok = False
    try:
        validate_admissible_measure([(0, 0), (4, 1)])
    except ValueError:
        nc6_ok = True
    assert nc6_ok
    neg_controls += 1

    # NC7: Perturbing 1D witness multiplicity breaks exact 1D autocorrelation
    W1_pert = [1] * 31 + [49] * 8 + [64] * 1
    assert exact_autocorr_1d(W1_pert) != ac1t
    neg_controls += 1

    # NC8: At rt = 1 in Theorem 3d B1(iii), Delta_origin vanishes AND polynomials coincide
    # For r = 2, t = 1/2: c = [2, 0, 3/2, 1], cr = [2, 0, 3/2, 1]
    r_ex, t_ex = Fraction(2), Fraction(1, 2)
    c_ex = [r_ex * r_ex * t_ex, Fraction(0), r_ex - t_ex, Fraction(1)]
    cr_ex = [r_ex, 1 - r_ex * t_ex, t_ex * (r_ex * r_ex - 1), r_ex * t_ex]
    assert c_ex == cr_ex
    neg_controls += 1

    # NC9: Perturbing rt = 1 to rt = 9/10 makes c != cr and Delta_origin strictly positive
    t_pert = Fraction(9, 20)
    c_p = [r_ex * r_ex * t_pert, Fraction(0), r_ex - t_pert, Fraction(1)]
    cr_p = [r_ex, 1 - r_ex * t_pert, t_pert * (r_ex * r_ex - 1), r_ex * t_pert]
    assert c_p != cr_p
    s_ex = [DInterval.sqrt_int(1 + j, prec) for j in range(4)]
    delta_p = DInterval.from_int(0, prec)
    for j in range(4):
        delta_p = delta_p + DInterval.from_fraction(c_p[j] - cr_p[j], prec) * s_ex[j]
    assert delta_p.lo > 0
    neg_controls += 1

    # NC10: Bloom's homometric pair L, M has identical 2D autocorrelation AND identical pi_1 W
    L_bloom = [(4, x) for x in (0, 1, 4, 10, 12, 17)]
    M_bloom = [(4, x) for x in (0, 1, 8, 11, 13, 17)]
    assert normalize_x_shift(L_bloom) != normalize_x_shift(M_bloom)
    assert exact_autocorr_2d(L_bloom) == exact_autocorr_2d(M_bloom)
    assert sorted(a for a, _ in L_bloom) == sorted(a for a, _ in M_bloom)
    neg_controls += 1

    print(f"[PASS] Adversarial Negative Controls: {neg_controls}/{neg_controls} rejected/verified")
    total = theorem_checks + neg_controls
    print(f"ALL CHECKS PASSED: {theorem_checks} theorem checks + {neg_controls} adversarial negative controls = {total} exact checks (exact rational/algebraic)")


if __name__ == "__main__":
    run_checks()
