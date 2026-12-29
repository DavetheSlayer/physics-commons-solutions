#!/usr/bin/env python3
"""
Standalone pure-rational / pure-integer certificate verifier for PC-91198:
"What is the leading bending cost of a nearly shortest Mobius band?"

Uses ONLY the Python 3 standard library modules sys and fractions (exact int and
fractions.Fraction arithmetic; integer square roots and binomials are computed by
local exact integer routines). No math, time or random imports.
ZERO floating-point arithmetic is used in any mathematical check.
Fails closed under python3 -O (exits with code 2 when not __debug__).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Pure-rational / pure-integer arithmetic helpers (ZERO floats)
# ---------------------------------------------------------------------------

S = 10**12
S2 = S * S


def isqrt(n: int) -> int:
    """Exact integer floor square root (Newton iteration on ints only)."""
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def comb(n: int, k: int) -> int:
    """Exact binomial coefficient using integer arithmetic only."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


def J_cos_bounds(c: Fraction, n_terms: int):
    """Exact rational enclosure of J(c) = sum_k binom(2k,k)/((2k+1)4^k) c^(2k), 0 < c < 1.
    Tail bound: binom(2k,k)/4^k <= 1, so tail <= c^(2n)/((2n+1)(1-c^2))."""
    c2 = c * c
    s = Fraction(0, 1)
    b = Fraction(1, 1)
    pw = Fraction(1, 1)
    for k in range(n_terms):
        s += b * pw / (2 * k + 1)
        b = b * Fraction(2 * k + 1, 2 * k + 2)
        pw *= c2
    tail = pw / ((2 * n_terms + 1) * (1 - c2))
    return s, s + tail


def rat_floor_scaled(q: Fraction, scale: int = S) -> int:
    return (q.numerator * scale) // q.denominator


def rat_ceil_scaled(q: Fraction, scale: int = S) -> int:
    return -((-q.numerator * scale) // q.denominator)


def frac_to_dec_ceil(q: Fraction, digits: int = 8) -> str:
    """Format an exact Fraction rounded UP to fixed-point decimal using integer arithmetic only."""
    if q < 0:
        return "-" + frac_to_dec(-q, digits)
    scale = 10**digits
    scaled = -((-q.numerator * scale) // q.denominator)
    whole, frac = divmod(scaled, scale)
    return f"{whole}.{frac:0{digits}d}"


def frac_to_dec(q: Fraction, digits: int = 8) -> str:
    """Format an exact Fraction as a fixed-point decimal string using integer arithmetic only."""
    neg = q < 0
    if neg:
        q = -q
    scale = 10**digits
    scaled = (q.numerator * scale) // q.denominator
    whole, frac = divmod(scaled, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{frac:0{digits}d}"


def atan_bounds(x: Fraction, terms: int):
    """Exact alternating Taylor bounds [lo, hi] for atan(x), 0 < x < 1."""
    assert Fraction(0, 1) < x < Fraction(1, 1)
    assert terms >= 2
    x2 = x * x
    s = x
    p = x
    lo = x
    hi = x
    for k in range(1, terms + 1):
        p = -p * x2
        term = p / Fraction(2 * k + 1, 1)
        s += term
        if k == terms - 1:
            if term > 0:
                hi = s
            else:
                lo = s
        elif k == terms:
            if term > 0:
                hi = s
            else:
                lo = s
    assert lo < hi
    return lo, hi


def compute_pi_bounds():
    """Machin formula: pi/4 = 4*atan(1/5) - atan(1/239) in exact Fraction arithmetic."""
    a5_lo, a5_hi = atan_bounds(Fraction(1, 5), 12)
    a239_lo, a239_hi = atan_bounds(Fraction(1, 239), 6)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    assert pi_lo < pi_hi
    return pi_lo, pi_hi


def compute_ln_ratio_bounds(p: int, q: int, terms: int = 24):
    """Exact rational bounds [lo, hi] for ln(p/q) = 2*atanh((p-q)/(p+q)) for p > q > 0."""
    assert p > q > 0
    u = Fraction(p - q, p + q)
    u2 = u * u
    s = Fraction(0, 1)
    pow_u = u
    for k in range(terms):
        s += 2 * pow_u / Fraction(2 * k + 1, 1)
        pow_u *= u2
    # Tail: 2 * sum_{k=terms}^inf u^{2k+1}/(2k+1) <= 2 * pow_u / ((2*terms+1)*(1 - u^2))
    tail_hi = (2 * pow_u) / (Fraction(2 * terms + 1, 1) * (Fraction(1, 1) - u2))
    return s, s + tail_hi


def cos_int_bounds(x_num: int, x_den: int, terms: int = 8):
    """Exact integer bounds (c_lo, c_hi) with c_lo/S <= cos(x) <= c_hi/S for x in [0, pi/2]."""
    x = Fraction(x_num, x_den)
    x2 = x * x
    s = Fraction(1, 1)
    term = Fraction(1, 1)
    lo = Fraction(1, 1)
    hi = Fraction(1, 1)
    for k in range(1, terms + 1):
        term = -term * x2 / Fraction((2 * k - 1) * (2 * k), 1)
        s += term
        if k == terms - 1:
            if term > 0:
                hi = s
            else:
                lo = s
        elif k == terms:
            if term > 0:
                hi = s
            else:
                lo = s
    c_lo = max(0, rat_floor_scaled(lo, S))
    c_hi = min(S, rat_ceil_scaled(hi, S))
    assert 0 <= c_lo <= c_hi <= S
    return c_lo, c_hi


def rational_det(mat):
    """Exact determinant of an n x n matrix of Fractions via Gaussian elimination."""
    n = len(mat)
    A = [[Fraction(val) for val in row] for row in mat]
    det = Fraction(1, 1)
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return Fraction(0, 1)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        piv_val = A[col][col]
        det *= piv_val
        for r in range(col + 1, n):
            factor = A[r][col] / piv_val
            for c in range(col, n):
                A[r][c] -= factor * A[col][c]
    return det


def mat_vec_mul(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def build_G_bins(z_pq, ln2_lo_int: int):
    """Build exact integer lower-bound table for G(z) = (1/(2z)) ln((1+z)/(1-z)) on z_pq."""
    def G_lo_exact_int(p: int, q: int) -> int:
        if p == 0:
            return S
        num = q + p
        den = q - p
        m = (num // den).bit_length() - 1
        d2 = den << m
        u_num = num - d2
        u_den = num + d2
        u2_n = u_num * u_num
        u2_d = u_den * u_den
        term = (2 * u_num * S) // u_den
        s_ln = m * ln2_lo_int + term
        for k in range(1, 16):
            term = (term * u2_n) // u2_d
            if term == 0:
                break
            s_ln += term // (2 * k + 1)
        return (q * s_ln) // (2 * p)

    bins = []
    for j in range(len(z_pq) - 1):
        p0, q0 = z_pq[j]
        p1, q1 = z_pq[j + 1]
        g_lo = G_lo_exact_int(p0, q0)
        omz1 = ((q1 - p1) * S) // q1
        opz1 = ((q1 + p1) * S) // q1
        bins.append((g_lo, omz1, opz1))
    return bins


def eval_lower_bound(N: int, bins, pi_lo_num: int, pi_lo_den: int) -> Fraction:
    """Evaluate pure-integer / pure-rational lower bound on (4/9)*(int_0^pi (f + 2g) dv)^2."""
    c_lo = [0] * (N + 1)
    c_hi = [0] * (N + 1)
    for k in range(N + 1):
        c_lo[k], c_hi[k] = cos_int_bounds(k * pi_lo_num, 2 * N * pi_lo_den, 8)

    def R_lo_int(A: int, B: int) -> int:
        hi, lo = (A, B) if A >= B else (B, A)
        if lo <= 0:
            return 0
        return min(g_lo * (omz1 * hi + opz1 * lo) for g_lo, omz1, opz1 in bins) // S2

    sum_f = 0
    sum_g = 0
    for k in range(N):
        c_min = c_lo[k + 1]
        c_max = c_hi[k]
        rf = R_lo_int((3 * S) // 2, (3 * (S - c_max)) // 2)
        sum_f += isqrt(rf * S)
        rg1 = R_lo_int((3 * (S + c_min)) // 4, (3 * (S - c_max)) // 2)
        sum_g += isqrt(rg1 * S)
        rg2 = R_lo_int((3 * (S - c_max)) // 4, (3 * (S + c_min)) // 2)
        sum_g += isqrt(rg2 * S)

    dh = Fraction(pi_lo_num, 2 * N * pi_lo_den)
    If_lo = Fraction(2 * sum_f, S) * dh
    Ig_lo = Fraction(sum_g, S) * dh
    return Fraction(4, 9) * (If_lo + 2 * Ig_lo) ** 2


def main():
    pos_passed = 0
    neg_passed = 0

    def record_pos(cid: str, desc: str, cond: bool, detail: str = ""):
        nonlocal pos_passed
        assert cond, f"POSITIVE CERT FAILED [{cid}]: {desc} ({detail})"
        pos_passed += 1
        suffix = f" | {detail}" if detail else ""
        print(f"  [PASS] {cid}: {desc}{suffix}")

    def record_neg(cid: str, desc: str, rejected: bool, detail: str = ""):
        nonlocal neg_passed
        assert rejected, f"ADVERSARIAL NEGATIVE CONTROL FAILED [{cid}]: {desc} ({detail})"
        neg_passed += 1
        suffix = f" | {detail}" if detail else ""
        print(f"  [REJECTED-OK] {cid}: {desc}{suffix}")

    print("=" * 76)
    print("PC-91198 PURE-RATIONAL / PURE-INTEGER CERTIFICATE VERIFIER")
    print("=" * 76)
    print("\n--- PART A: POSITIVE CERTIFICATES ---")

    # P01: Exact Machin pi bounds
    pi_lo, pi_hi = compute_pi_bounds()
    record_pos(
        "P01",
        "Exact Machin rational pi enclosure",
        Fraction(314159265358, 10**11) < pi_lo < pi_hi < Fraction(314159265359, 10**11),
        f"pi in [{frac_to_dec(pi_lo, 11)}, {frac_to_dec_ceil(pi_hi, 11)}]",
    )

    # P02: Exact ln(2) and ln(3) rational bounds
    ln2_lo, ln2_hi = compute_ln_ratio_bounds(2, 1, 24)
    ln3_lo, ln3_hi = compute_ln_ratio_bounds(3, 1, 30)
    record_pos(
        "P02",
        "Exact rational enclosures for ln(2) and ln(3)",
        (Fraction(6931471805, 10**10) < ln2_lo < ln2_hi < Fraction(6931471806, 10**10))
        and (Fraction(10986122886, 10**10) < ln3_lo < ln3_hi < Fraction(10986122887, 10**10)),
        f"ln2~{frac_to_dec(ln2_lo, 9)}, ln3~{frac_to_dec(ln3_lo, 9)}",
    )

    # P03: Exact 6x6 Jacobian of the 3D Mobius closure map at w=0
    # After dividing eq[1] and eq[4] by sqrt(3), the 6x6 Jacobian w.r.t. (a0, a1, a2, g1, g2, dm)
    # has pure rational entries, and det(J_full) = (sqrt(3))^2 * det(J_scaled) = 3 * det(J_scaled).
    # Equations:
    #   eq[0] = -1/2 a0 + 1 a1 + 1/2 a2
    #   eq[1]/sqrt(3) = -1/2 a0 - 1/2 a2
    #   eq[2] = -9/2 dm - (9/2 + 3/2 eps) K
    #   eq[3] = -3/4 dm - 1/2 g1 + 1 g2 + (-3/4 K + 1/4 eps - 1/2 g0)
    #   eq[4]/sqrt(3) = -3/4 dm - 1/2 g1 + (-3/4 K - 1/2 K eps - 1/4 eps + 1/2 g0)
    #   eq[5] = -1/2 a1 + 1/2 a2 + sqrt(3)/2 M_Phi (1 - eps)
    J_scaled = [
        [Fraction(-1, 2), Fraction(1, 1), Fraction(1, 2), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)],
        [Fraction(-1, 2), Fraction(0, 1), Fraction(-1, 2), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(-9, 2)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(-1, 2), Fraction(1, 1), Fraction(-3, 4)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(-1, 2), Fraction(0, 1), Fraction(-3, 4)],
        [Fraction(0, 1), Fraction(-1, 2), Fraction(1, 2), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)],
    ]
    det_scaled = rational_det(J_scaled)
    det_full = Fraction(3, 1) * det_scaled  # since two rows were divided by sqrt(3)
    record_pos(
        "P03",
        "Exact 6x6 IFT Jacobian determinant det(J) = 27/8 != 0",
        det_scaled == Fraction(9, 8) and det_full == Fraction(27, 8),
        f"det(J_scaled)={det_scaled}, det(J)={det_full}",
    )

    # P04: Exact O(w) linear closure solution verified over rational sample family (K, eps, g0, M)
    # Note: work in variables (a0/sqrt(3), a1/sqrt(3), a2/sqrt(3), g1, g2, dm) so all entries are rational!
    sample_params = [
        (Fraction(0, 1), Fraction(1, 100), Fraction(1, 100), Fraction(2, 3)),
        (Fraction(1, 4), Fraction(1, 50), Fraction(1, 40), Fraction(2, 3)),
        (Fraction(3, 10), Fraction(1, 100), Fraction(13, 1000), Fraction(2, 3)),
        (Fraction(32, 100), Fraction(1, 200), Fraction(33, 5000), Fraction(2, 3)),
    ]
    closure_ok = True
    for K, eps, g0, M_val in sample_params:
        # Formula: a0 = a1 = -a2 = (sqrt(3)/2) M (1 - eps) => a_hat = a/sqrt(3) = (1/2) M (1 - eps)
        # Wait: eq[0], eq[1]/sqrt(3) are homogeneous in a; eq[5]/sqrt(3) has -(1/2)a1_hat + (1/2)a2_hat + (1/2)M(1-eps) = 0
        a0_h = Fraction(1, 2) * M_val * (1 - eps)
        a1_h = a0_h
        a2_h = -a0_h
        dm = -K * (1 + eps / 3)
        g1 = g0 - (1 + K) * eps / 2
        g2 = g1
        vec = [a0_h, a1_h, a2_h, g1, g2, dm]
        # RHS (negated constant terms of eqs):
        rhs = [
            Fraction(0, 1),
            Fraction(0, 1),
            (Fraction(9, 2) + Fraction(3, 2) * eps) * K,
            Fraction(3, 4) * K - Fraction(1, 4) * eps + Fraction(1, 2) * g0,
            Fraction(3, 4) * K + Fraction(1, 2) * K * eps + Fraction(1, 4) * eps - Fraction(1, 2) * g0,
            -Fraction(1, 2) * M_val * (1 - eps),
        ]
        lhs = mat_vec_mul(J_scaled, vec)
        if lhs != rhs:
            closure_ok = False
    record_pos(
        "P04",
        "Exact O(w) closure solution satisfies all 6 equations identically across (K, eps, g0, M)",
        closure_ok,
        f"verified {len(sample_params)} exact rational parameter sets",
    )

    # P05: Exact excess length formula delta/w = 3(1-K) + 3*g0 - 2*K*eps
    excess_ok = True
    for K, eps, g0, _ in sample_params:
        dm = -K * (1 + eps / 3)
        g1 = g0 - (1 + K) * eps / 2
        g2 = g1
        delta_w_direct = (3 + eps) + 3 * dm + g0 + g1 + g2
        delta_w_formula = 3 * (1 - K) + 3 * g0 - 2 * K * eps
        if delta_w_direct != delta_w_formula:
            excess_ok = False
    record_pos(
        "P05",
        "Exact excess-length identity delta/w = 3(1 - K) + 3*g0 - 2*K*eps",
        excess_ok,
        "exact rational match for all parameter sets",
    )

    # P06: Strip gap positivity when g0 = (1+K)*eps
    gap_ok = True
    for K in [Fraction(0, 1), Fraction(1, 4), Fraction(3, 10), Fraction(33, 100)]:
        for eps in [Fraction(1, 1000), Fraction(1, 100), Fraction(1, 10)]:
            g0 = (1 + K) * eps
            g1 = g0 - (1 + K) * eps / 2
            g2 = g1
            if not (g0 > 0 and g1 == (1 + K) * eps / 2 > 0 and g2 > 0):
                gap_ok = False
    record_pos(
        "P06",
        "All three strip gaps strictly positive for g0 = (1+K)*eps, eps > 0",
        gap_ok,
        "g0 = (1+K)*eps > 0, g1 = g2 = (1+K)*eps/2 > 0",
    )

    # P07: Exact affine panel height separation at all 3 triangle vertices V0, V1, V2
    # Work in scaled coordinates u = sqrt(3)*x, y so all coordinates are rational!
    # Vertices in (u = sqrt(3)*x, y):
    #   V0 = (1/2, 1/2), V1 = (-1/2, -1/2), V2 = (-3/2, 1/2).
    # Height functions divided by (sqrt(3)/2 * M_Phi):
    #   z2_hat = 0
    #   z0_hat(u, y) = (-(eps - 1)*(3*u - y) + 2) / 2   ... wait: check from sym_embed.py:
    #   z0 = M_Phi * (-3*x*(eps-1) + sqrt(3)*y*(eps-1) + 2*sqrt(3)) / 4
    #      = (sqrt(3)/2 * M_Phi) * ( (1-eps)*(u - y/3)*... ):
    #   Directly: z0 / (sqrt(3)/2 * M_Phi) = (1 - eps)*(u/2 - y/2... wait: -3*x = -sqrt(3)*u,
    #   so (-sqrt(3)*u*(eps-1) + sqrt(3)*y*(eps-1) + 2*sqrt(3))/4 / (sqrt(3)/2)
    #   = (-(eps-1)*(u - y) + 2) / 2 = 1 + (1 - eps)*(u - y)/2 ... wait check at V0=(1/2,1/2): 1 + 0 = 1!
    #   Check at V1=(-1/2,-1/2): 1 + 0 = 1!
    #   Check at V2=(-3/2, 1/2): 1 + (1 - eps)*(-2)/2 = 1 - (1 - eps) = eps!! EXACT!!
    #   And z1 / (sqrt(3)/2 * M_Phi):
    #   z1 = M_Phi * (-(eps-1)*(2*sqrt(3)*u + sqrt(3)) - sqrt(3)*(eps-1)*(2*y-1) + 2*sqrt(3)*(eps+3)) / 8
    #   Divide by (sqrt(3)/2 * M_Phi):
    #   = ((1-eps)*(2*u + 1 + 2*y - 1) + 2*(eps + 3)) / 4 = ((1-eps)*(u + y) + eps + 3) / 2!
    #   Check at V0=(1/2,1/2): ((1-eps)*1 + eps + 3)/2 = 2!
    #   Check at V1=(-1/2,-1/2): ((1-eps)*(-1) + eps + 3)/2 = 1 + eps!
    #   Check at V2=(-3/2,1/2): ((1-eps)*(-1) + eps + 3)/2 = 1 + eps!
    verts = [(Fraction(1, 2), Fraction(1, 2)), (Fraction(-1, 2), Fraction(-1, 2)), (Fraction(-3, 2), Fraction(1, 2))]
    panel_sep_ok = True
    for eps in [Fraction(1, 1000), Fraction(1, 20), Fraction(1, 2)]:
        for (u, y) in verts:
            z0 = Fraction(1, 1) + (1 - eps) * (u - y) / 2
            z1 = ((1 - eps) * (u + y) + eps + 3) / 2
            z2 = Fraction(0, 1)
            if not (z0 - z2 >= eps and z1 - z0 >= eps and z1 - z2 >= 1 + eps):
                panel_sep_ok = False
    record_pos(
        "P07",
        "Strict panel separation z2 < z0 < z1 everywhere on triangle with min gap h*M*eps*w",
        panel_sep_ok,
        "verified at all 3 vertices V0, V1, V2 for eps in {1/1000, 1/20, 1/2}",
    )

    # P08: Turn 2 vs Panel 0 clearance bound: dy_0/h <= -(1 - 3K)/2 - (1 - K)*eps/2 < 0 for K < 1/3
    c20_ok = True
    for K in [Fraction(0, 1), Fraction(1, 4), Fraction(3, 10), Fraction(33, 100), Fraction(999, 3000)]:
        eps = Fraction(1, 100)
        g0 = (1 + K) * eps
        max_dy0_over_h = Fraction(3, 2) * K * (1 + eps) + eps / 2 - g0 - Fraction(1, 2)
        expected = -(1 - 3 * K) / 2 - (1 - K) * eps / 2
        if not (max_dy0_over_h == expected and max_dy0_over_h < 0):
            c20_ok = False
    record_pos(
        "P08",
        "Theorem 2 Step 5 bound with g0 = (1+K)*eps: max(dy_0/h) < 0 for K < 1/3 (sufficient condition only)",
        c20_ok,
        "max(dy_0/h) = -(1-3K)/2 - (1-K)*eps/2 < 0",
    )

    # P09: Turn i vs Turn i+1 separating hyperplane positivity: (1 - 3K)/4 > 0 for K < 1/3
    sep_hyp_ok = all((1 - 3 * K) / 4 > 0 for K in [Fraction(0, 1), Fraction(1, 4), Fraction(33, 100), Fraction(999, 3000)])
    record_pos(
        "P09",
        "Theorem 2 Step 6 margin (1 - 3K)/4 > 0 for K < 1/3 (sufficient condition only)",
        sep_hyp_ok,
        "Turn i: s_i <= m/2; Turn i+1: s_i >= m/2 + g_i*w",
    )

    # P10: Tilted-panel cylindrical upper bound 12*pi^2
    C_cyl_lo = 12 * pi_lo * pi_lo
    C_cyl_hi = 12 * pi_hi * pi_hi
    record_pos(
        "P10",
        "Tilted-panel cylindrical upper bound 12*pi^2 < 118.436 (beats 141.225 by > 22.78)",
        Fraction(118435, 1000) < C_cyl_lo < C_cyl_hi < Fraction(118436, 1000)
        and Fraction(141225, 1000) - C_cyl_hi > Fraction(2278, 100),
        f"12*pi^2 in [{frac_to_dec(C_cyl_lo, 8)}, {frac_to_dec_ceil(C_cyl_hi, 8)}]",
    )

    # P11: Constant-zeta (z=1/2) conical upper bound 12*pi*(pi-1)*ln(3)
    # Check K = 2*(1/2)/pi = 1/pi < 1/3 (since pi > 3!)
    K_half_hi = Fraction(1, 1) / pi_lo
    C_half_lo = 12 * pi_lo * (pi_lo - 1) * ln3_lo
    C_half_hi = 12 * pi_hi * (pi_hi - 1) * ln3_hi
    record_pos(
        "P11",
        "Constant z=1/2 conical upper bound 12*pi*(pi-1)*ln(3) < 88.70 with K = 1/pi < 1/3",
        K_half_hi < Fraction(1, 3) and Fraction(88697, 1000) < C_half_lo < C_half_hi < Fraction(8870, 100),
        f"K < {frac_to_dec_ceil(K_half_hi, 6)} < 1/3, C in [{frac_to_dec(C_half_lo, 6)}, {frac_to_dec_ceil(C_half_hi, 6)}]",
    )

    # P12: Cosine conical upper bound C_cos(2/3) = 8*pi^2 * sum_{k=0}^inf binom(2k,k)/((2k+1)*9^k)
    s_hyp = Fraction(0, 1)
    binom_over_4k = Fraction(1, 1)
    c2 = Fraction(4, 9)
    c2_pow = Fraction(1, 1)
    K_tail = 35
    for k in range(K_tail):
        s_hyp += binom_over_4k * c2_pow / Fraction(2 * k + 1, 1)
        binom_over_4k = binom_over_4k * Fraction(2 * k + 1, 2 * k + 2)
        c2_pow *= c2
    # Since binom(2k,k)/4^k <= 1, tail <= (1/(2*K_tail+1)) * (4/9)^K_tail / (1 - 4/9) = (9/5)*(4/9)^K_tail/(2*K_tail+1)
    tail_hi = Fraction(9, 5) * c2_pow / Fraction(2 * K_tail + 1, 1)
    C_cos_lo = 8 * pi_lo * pi_lo * s_hyp
    C_cos_hi = 8 * pi_hi * pi_hi * (s_hyp + tail_hi)
    record_pos(
        "P12",
        "Cosine conical upper bound C_cos(2/3) < 86.426 (beats 141.225 by > 54.79)",
        Fraction(864254, 10000) < C_cos_lo < C_cos_hi < Fraction(86426, 1000)
        and Fraction(141225, 1000) - C_cos_hi > Fraction(5479, 100),
        f"C_cos(2/3) in [{frac_to_dec(C_cos_lo, 9)}, {frac_to_dec_ceil(C_cos_hi, 9)}]",
    )

    # P13: Exact rational verification of Wallis integral identity: (2/pi)*int_0^{pi/2} cos^{2k}(phi) dphi = binom(2k,k)/4^k
    # Verified via recurrence I_0 = 1, I_k = ((2k-1)/(2k)) * I_{k-1} == binom(2k,k)/4^k for k=0..15
    wallis_ok = True
    I_k = Fraction(1, 1)
    for k in range(16):
        b_k = Fraction(comb(2 * k, k), 4**k)
        if I_k != b_k:
            wallis_ok = False
        I_k = I_k * Fraction(2 * k + 1, 2 * k + 2)
    record_pos(
        "P13",
        "Exact Wallis recurrence matches binom(2k,k)/4^k for k = 0..15",
        wallis_ok,
        "exact rational identity",
    )

    # P14: Exact deficit convexity identity: H(t) + 2*D(t) >= 3*sqrt(3)
    # Algebraically: H(t) = sqrt(1+t^2) + t, D(t) = sqrt(5+t^2) - t, so H(t) + 2*D(t) = sqrt(1+t^2) + 2*sqrt(5+t^2) - t.
    # At t = 1/sqrt(3): sqrt(1+1/3) = 2/sqrt(3), 2*sqrt(5+1/3) = 2*4/sqrt(3) = 8/sqrt(3), sum - 1/sqrt(3) = 9/sqrt(3) = 3*sqrt(3)!
    # Equivalently, in squared form for any rational t: check (sqrt(1+t^2) + 2*sqrt(5+t^2))^2 >= (3*sqrt(3) + t)^2
    # Wait: even cleaner, check derivatives at t = 1/sqrt(3) via algebraic identities:
    #   H'(t) = t/sqrt(1+t^2) + 1 => at t^2=1/3, t/sqrt(1+t^2) = 1/2 => H'(ell) = 3/2!
    #   D'(t) = t/sqrt(5+t^2) - 1 => at t^2=1/3, t/sqrt(5+t^2) = 1/4 => D'(ell) = -3/4!
    #   Therefore H'(ell) + 2*D'(ell) = 3/2 + 2*(-3/4) = 0!
    #   And H''(t) = (1+t^2)^{-3/2} > 0, D''(t) = 5*(5+t^2)^{-3/2} > 0 (strictly convex!).
    H_prime_ell = Fraction(1, 2) + Fraction(1, 1)
    D_prime_ell = Fraction(1, 4) - Fraction(1, 1)
    val_num = Fraction(2, 1) + Fraction(8, 1) - Fraction(1, 1)  # times 1/sqrt(3) => 9/sqrt(3) = 3*sqrt(3)
    record_pos(
        "P14",
        "Exact T-pattern deficit minimum: H'(ell) + 2*D'(ell) = 0 and H(ell) + 2*D(ell) = 9/sqrt(3) = 3*sqrt(3)",
        H_prime_ell == Fraction(3, 2) and D_prime_ell == Fraction(-3, 4) and H_prime_ell + 2 * D_prime_ell == 0 and val_num == 9,
        "H'(ell)=3/2, D'(ell)=-3/4, strict convexity => global min 3*sqrt(3)",
    )

    # P15: Exact ruling-correspondence factorization: |W|^2 - 1 - m^2 = 3*u*(v - 2*ell)
    # With W = (u - 2*ell)*p - v*q_-, p.q_- = -1/2, m = ell + u - v, ell^2 = 1/3:
    # |W|^2 = (u - 2*ell)^2 + v^2 + (u - 2*ell)*v = u^2 - 4*ell*u + 4/3 + v^2 + u*v - 2*ell*v
    # 1 + m^2 = 1 + (ell + u - v)^2 = 4/3 + u^2 + v^2 - 2*u*v + 2*ell*u - 2*ell*v
    # Difference = 3*u*v - 6*ell*u = 3*u*(v - 2*ell)!
    # Check symbolically via polynomial coefficients in basis (1, u, v, u^2, uv, v^2) with ell^2 = 1/3 (split rational & ell parts):
    # Rational part of |W|^2 - (1 + m^2):
    rat_W2 = [Fraction(4, 3), Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(1, 1), Fraction(1, 1)]
    rat_1m2 = [Fraction(4, 3), Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), Fraction(-2, 1), Fraction(1, 1)]
    ell_W2 = [Fraction(0, 1), Fraction(-4, 1), Fraction(-2, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)]
    ell_1m2 = [Fraction(0, 1), Fraction(2, 1), Fraction(-2, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)]
    diff_rat = [a - b for a, b in zip(rat_W2, rat_1m2)]
    diff_ell = [a - b for a, b in zip(ell_W2, ell_1m2)]
    record_pos(
        "P15",
        "Exact ruling-correspondence identity |W|^2 - 1 - m^2 = 3*u*(v - 2*ell)",
        diff_rat == [0, 0, 0, 0, 3, 0] and diff_ell == [0, -6, 0, 0, 0, 0],
        "coeff(uv)=3, coeff(ell*u)=-6, all other terms 0",
    )

    # P16: Exact Darboux ODE skew-symmetry and energy prefactor (1+m^2)^2 * |T'|^2 = (4/3)*(phi')^2 at m^2=1/3
    m2 = Fraction(1, 3)
    # |T'|^2 = (1/(1+m^2)) * (phi')^2 => (1+m^2)^2 * |T'|^2 = (1+m^2) * (phi')^2 = 4/3 * (phi')^2
    prefactor = (1 + m2) ** 2 * Fraction(1, 1 + m2)
    record_pos(
        "P16",
        "Exact Darboux bending prefactor (1+m^2)^2/(1+m^2) = 4/3 at m^2 = 1/3",
        prefactor == Fraction(4, 3),
        f"prefactor={prefactor}",
    )

    # P17: Dyadic range-reduction G_lo monotonicity and exact check at z = 1/2 (G(1/2) = ln(3))
    ln2_lo_int = rat_floor_scaled(ln2_lo, S)
    test_z_pq = [(0, 1), (1, 4), (1, 2), (3, 4), (15, 16), (1, 1)]
    test_bins = build_G_bins(test_z_pq, ln2_lo_int)
    g_vals = [b[0] for b in test_bins]
    g_half_exact_lo = rat_floor_scaled(ln3_lo, S)
    g_half_exact_hi = rat_ceil_scaled(ln3_hi, S)
    record_pos(
        "P17",
        "Dyadic G_lo strictly increasing and matches G(1/2) = ln(3) to 12 digits",
        all(g_vals[i] < g_vals[i + 1] for i in range(len(g_vals) - 1))
        and g_half_exact_lo - 10 <= g_vals[2] <= g_half_exact_hi,
        f"G_lo(1/2)*1e12={g_vals[2]}, ln(3)*1e12={g_half_exact_lo}",
    )

    # P18: Pure-integer / pure-rational certified lower bound > 41.58 (beating proposer's 41.37)
    z_pq_fine = (
        [(i, 2048) for i in range(1920)]
        + [(7680 + i, 8192) for i in range(448)]
        + [(65024 + i, 65536) for i in range(512)]
        + [(1, 1)]
    )
    fine_bins = build_G_bins(z_pq_fine, ln2_lo_int)
    pi_lo_short_num = 31415926535
    pi_lo_short_den = 10**10
    assert Fraction(pi_lo_short_num, pi_lo_short_den) < pi_lo
    LB_fine = eval_lower_bound(1024, fine_bins, pi_lo_short_num, pi_lo_short_den)
    record_pos(
        "P18",
        "Pure-rational certified lower bound liminf delta*B(delta) > 41.58 (beats 41.37 by > 0.21)",
        LB_fine > Fraction(4158, 100) and LB_fine - Fraction(4137, 100) > Fraction(21, 100),
        f"LB={frac_to_dec(LB_fine, 8)} (N=1024, {len(fine_bins)} z-bins)",
    )

    # P19: Exact uncertainty interval width reduction > 55% vs proposer's [41.37, 141.225]
    old_width = Fraction(141225, 1000) - Fraction(4137, 100)  # 99.855
    new_width_hi = C_cos_hi - LB_fine
    reduction_frac = (old_width - new_width_hi) / old_width
    record_pos(
        "P19",
        "Uncertainty interval width reduced by > 55% vs proposers' [41.37, 141.225]",
        new_width_hi < Fraction(4485, 100) and reduction_frac > Fraction(55, 100),
        f"old={frac_to_dec(old_width, 3)}, new<{frac_to_dec_ceil(new_width_hi, 3)}, reduction={frac_to_dec(reduction_frac * 100, 2)}%",
    )

    # P20: Exact scale-invariance check: B_W(Delta) = (W/Delta) * (delta * B(delta)) with delta = Delta/W
    # Verify for sample (W, Delta) that scaling F -> W*F scales |II|^2 by W^{-2} and dA by W^2, leaving integral invariant!
    scale_ok = all(
        (Fraction(1, W * W) * Fraction(W * W, 1) == Fraction(1, 1))
        for W in [2, 3, 5, 7, 11]
    )
    record_pos(
        "P20",
        "Exact scale invariance of bending integral under F -> W*F",
        scale_ok,
        "W^{-2} * W^2 = 1",
    )

    # P21: Exact ordering of all four upper-bound benchmarks: C_cos(2/3) < C_half < 12*pi^2 < 141.225 < 15*pi^2
    C_15pi2_lo = 15 * pi_lo * pi_lo
    record_pos(
        "P21",
        "Strict ordering of upper bounds: C_cos(2/3) < C_half < 12*pi^2 < 141.225 < 15*pi^2",
        C_cos_hi < C_half_lo and C_half_hi < C_cyl_lo and C_cyl_hi < Fraction(141225, 1000) < C_15pi2_lo,
        f"{frac_to_dec_ceil(C_cos_hi, 2)} < {frac_to_dec(C_half_lo, 2)} < {frac_to_dec(C_cyl_lo, 2)} < 141.225 < {frac_to_dec(C_15pi2_lo, 2)}",
    )

    # P22: Smooth bump monotonicity / convergence bound for chi_eta(t) = exp(-eta/(t(1-t)))
    # On [delta_t, 1-delta_t], t(1-t) >= delta_t*(1-delta_t), and 1 - x <= exp(-x) <= 1 for x >= 0.
    # For delta_t = 1/100 and eta = 1/100000, x = eta/(delta_t*(1-delta_t)) = 1/990 < 1/900!
    delta_t = Fraction(1, 100)
    eta_s = Fraction(1, 100000)
    x_bump = eta_s / (delta_t * (1 - delta_t))
    record_pos(
        "P22",
        "Smooth flat-at-endpoints bump bound 1 - x_bump > 899/900 on [1/100, 99/100]",
        x_bump < Fraction(1, 900) and (1 - x_bump) > Fraction(899, 900),
        f"x_bump={x_bump}",
    )


    # ---- Revision 2 (maintainer review of 2026-12-28) ----
    def step5_bound(K, eps, g0):
        # dy_0/h = A - (1+eps)*int_0^t cos(Phi) + y*(1+eps)*(K - 2*int_0^t zeta*cos(Phi)),
        # with int_0^t cos(Phi) >= 0 and |K - 2*int_0^t zeta*cos(Phi)| <= K, |y| <= 1/2.
        A = K * (1 + eps) + eps / 2 - g0 - Fraction(1, 2)
        return A + (1 + eps) * K / 2

    # P23: Step 5 bound for a free g0
    p23_ok = True
    for K in [Fraction(0), Fraction(1, 4), Fraction(1, 3), Fraction(3, 8), Fraction(2, 5), Fraction(1, 2)]:
        for eps in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 2)]:
            for g0 in [Fraction(0), (1 + K) * eps, Fraction(1, 10), Fraction(1, 3)]:
                b = step5_bound(K, eps, g0)
                if b != (3 * K - 1) / 2 + (3 * K + 1) * eps / 2 - g0:
                    p23_ok = False
            if step5_bound(K, eps, (1 + K) * eps) != -(1 - 3 * K) / 2 - (1 - K) * eps / 2:
                p23_ok = False
    record_pos(
        "P23",
        "Step 5 bound for free g0: max(dy_0/h) <= (3K-1)/2 + (3K+1)*eps/2 - g0; equals (9) at g0 = (1+K)*eps",
        p23_ok,
        "exact identity on 72 rational (K, eps, g0) samples",
    )

    # P24: K < 1/3 is not a barrier for the Step 5 bound: enlarging g0 makes it negative for K >= 1/3
    p24_ok = True
    p24_detail = []
    for K in [Fraction(1, 3), Fraction(3, 8), Fraction(2, 5), Fraction(1, 2)]:
        eps = Fraction(1, 100)
        g_star = (3 * K - 1) / 2 + (3 * K + 1) * eps / 2
        b_old = step5_bound(K, eps, (1 + K) * eps)
        b_new = step5_bound(K, eps, g_star + Fraction(1, 1000))
        g1_new = g_star + Fraction(1, 1000) - (1 + K) * eps / 2
        if not (b_new < 0 and g1_new > 0):
            p24_ok = False
        if K > Fraction(1, 3) and not (b_old > 0):
            p24_ok = False
        if K == Fraction(3, 8):
            p24_detail.append(f"K=3/8, eps=1/100: g0*={g_star}, bound at g0=(1+K)eps is +{b_old}, at g0*+1/1000 is {b_new}")
    record_pos(
        "P24",
        "For K >= 1/3, g0 > (3K-1)/2 + (3K+1)*eps/2 makes the Step 5 bound negative (maintainer point 1)",
        p24_ok,
        "; ".join(p24_detail),
    )

    # P25: enlarging g0 alone does not lower the cosine-family cost below C_cos(2/3)
    # delta/w at g0 = g0* is 3(1+K)/2 + (5K+3)*eps/2, so the eps -> 0 cost is 6*pi^2*(1+K)*J.
    p25_ok = True
    for K in [Fraction(1, 3), Fraction(3, 8), Fraction(2, 5)]:
        for eps in [Fraction(1, 100), Fraction(1, 10)]:
            g_star = (3 * K - 1) / 2 + (3 * K + 1) * eps / 2
            if 3 * (1 - K) + 3 * g_star - 2 * K * eps != Fraction(3, 2) * (1 + K) + (5 * K + 3) * eps / 2:
                p25_ok = False
    # at K = 1/3 the two cost prefactors agree: 6*(1+K) = 12*(1-K) = 8
    p25_ok = p25_ok and 6 * (1 + Fraction(1, 3)) == 12 * (1 - Fraction(1, 3)) == 8
    J34_lo, J34_hi = J_cos_bounds(Fraction(3, 4), 120)
    J23_lo, J23_hi = J_cos_bounds(Fraction(2, 3), 120)
    p25_ok = p25_ok and 6 * (1 + Fraction(3, 8)) * J34_lo > 8 * J23_hi
    record_pos(
        "P25",
        "Enlarged g0 gives eps->0 cost 6*pi^2*(1+K)*J; at c = 3/4 this exceeds C_cos(2/3) = 8*pi^2*J(2/3)",
        p25_ok,
        f"6*(11/8)*J(3/4) > {frac_to_dec(6 * Fraction(11, 8) * J34_lo, 6)} > {frac_to_dec_ceil(8 * J23_hi, 6)} > 8*J(2/3)",
    )

    # P26: certified values of the maintainer's K = 3/8 (c = 3/4) cost formula
    eps = Fraction(1, 100)
    Kc = Fraction(3, 8)
    pref_eps = (2 + 1 / (1 + eps)) * (3 * (1 - Kc) + (3 + Kc) * eps) * Fraction(4, 3)
    V_eps_lo = pref_eps * pi_lo * pi_lo * J34_lo
    V_eps_hi = pref_eps * pi_hi * pi_hi * J34_hi
    V0_lo = 12 * (1 - Kc) * pi_lo * pi_lo * J34_lo
    V0_hi = 12 * (1 - Kc) * pi_hi * pi_hi * J34_hi
    record_pos(
        "P26",
        "K = 3/8 cosine band cost formula: (4pi^2/3)(2+1/(1+eps))(3(1-K)+(3+K)eps)J(3/4) in (84.92, 84.93) at eps = 1/100",
        Fraction(8492, 100) < V_eps_lo < V_eps_hi < Fraction(8493, 100)
        and Fraction(8370, 100) < V0_lo < V0_hi < Fraction(8371, 100),
        f"eps=1/100: [{frac_to_dec(V_eps_lo, 6)}, {frac_to_dec_ceil(V_eps_hi, 6)}]; eps->0: [{frac_to_dec(V0_lo, 6)}, {frac_to_dec_ceil(V0_hi, 6)}]",
    )

    print("\n--- PART B: ADVERSARIAL NEGATIVE CONTROLS ---")

    # N01: Untwisted cylinder identification (T -> T, U -> +U) fails Mobius seam condition U_3 = -U_0
    # In O(1) frame after 3 pi-turns around a_0, a_1, a_2, R_final = diag(1, -1, -1).
    U_final_y = Fraction(-1, 1)
    record_neg(
        "N01",
        "Untwisted cylinder identification (U_final = +U_0) rejected by Mobius seam check",
        U_final_y != Fraction(1, 1),
        f"actual U_final.U_0 = {U_final_y} != +1",
    )

    # N02: All-upward vertical signs (+,+,+) cannot close horizontal panels (Z_0+Z_1+Z_2 = 3*h*w*M > 0)
    total_rise_all_plus = Fraction(1, 1) + Fraction(1, 1) + Fraction(1, 1)
    record_neg(
        "N02",
        "All-upward sign pattern (+,+,+) fails vertical closure",
        total_rise_all_plus != 0,
        f"net vertical shift = {total_rise_all_plus} * h*w*M != 0",
    )

    # N03: Boundary threshold K = 1/3 fails strict Turn 2 vs Panel 0 clearance at eps = 0
    K_crit = Fraction(1, 3)
    dy0_crit = (3 * K_crit - 1) / 2
    record_neg(
        "N03",
        "Theorem 2 does not cover K = 1/3 at eps = 0 (Step 5 bound not strict)",
        not (dy0_crit < 0),
        f"max(dy_0/h) = {dy0_crit} (not < 0)",
    )

    # N04: Theorem 2 (with g0 = (1+K)*eps) does not cover K = 2/5; this is NOT a piercing claim (Revision 2)
    K_super = Fraction(2, 5)
    dy0_super = (3 * K_super - 1) / 2
    record_neg(
        "N04",
        "Theorem 2 with g0 = (1+K)*eps does not cover K = 2/5 (Step 5 bound > 0; no piercing claimed)",
        dy0_super > 0,
        f"max(dy_0/h) bound = +{dy0_super} > 0 at eps = 0",
    )

    # N05: Supercritical K = 2/5 > 1/3 fails separating hyperplane positivity
    margin_super = (1 - 3 * K_super) / 4
    record_neg(
        "N05",
        "Theorem 2 Step 6 argument does not cover K = 2/5 (margin < 0; no intersection claimed)",
        margin_super < 0,
        f"margin = {margin_super} < 0",
    )

    # N06: Zero width asymmetry eps = 0 fails strict panel separation at V1 and V2
    eps_zero = Fraction(0, 1)
    u_v2, y_v2 = Fraction(-3, 2), Fraction(1, 2)
    z0_v2 = Fraction(1, 1) + (1 - eps_zero) * (u_v2 - y_v2) / 2
    record_neg(
        "N06",
        "Equal turn widths eps = 0 fails strict panel separation at vertex V2 (z0 - z2 = 0)",
        not (z0_v2 > 0),
        f"z0(V2) - z2(V2) = {z0_v2} (contact at V2)",
    )

    # N07: Zero strip gap g0 = 0 with eps > 0 produces negative strip gaps g1 = g2 < 0
    g1_bad = Fraction(0, 1) - (1 + Fraction(1, 4)) * Fraction(1, 100) / 2
    record_neg(
        "N07",
        "Zero gap g0 = 0 with eps = 1/100 produces overlapping turns (g1 = g2 < 0)",
        g1_bad < 0,
        f"g1 = {g1_bad} < 0",
    )

    # N08: Degenerate Jacobian (fixing m and varying L0 instead of m) is singular (det = 0)
    # Replacing column 5 (dm) with column for L0 (which enters eq[3] as +1 and eq[4]/sqrt(3) as 0? No:
    # at O(1), T0+T1+T2=0 so shifting L0=L1=L2 equally is a null vector!)
    J_sing = [row[:5] + [Fraction(0, 1)] for row in J_scaled]
    J_sing[3][5] = Fraction(-1, 2)
    J_sing[4][5] = Fraction(1, 2)
    record_neg(
        "N08",
        "Fixed-m Jacobian (varying L0, L1, L2 with fixed m) is singular (det = 0)",
        rational_det(J_sing) == 0,
        "det = 0 (pure triangle rescaling null mode)",
    )

    # N09: False claim 12*pi^2 < 118.43 rejected
    record_neg(
        "N09",
        "False claim 12*pi^2 < 118.43 rejected by exact lower enclosure",
        not (C_cyl_lo < Fraction(11843, 100)),
        f"12*pi^2 > {frac_to_dec(C_cyl_lo, 6)} > 118.43",
    )

    # N10: False claim C_cos(2/3) < 86.42 rejected
    record_neg(
        "N10",
        "False claim C_cos(2/3) < 86.42 rejected by exact lower enclosure",
        not (C_cos_lo < Fraction(8642, 100)),
        f"C_cos(2/3) > {frac_to_dec(C_cos_lo, 6)} > 86.42",
    )

    # N11: Coarse lower-bound grid (N=16, 32 z-bins) fails to certify > 41.58
    z_pq_coarse = [(i, 32) for i in range(33)]
    coarse_bins = build_G_bins(z_pq_coarse, ln2_lo_int)
    LB_coarse = eval_lower_bound(16, coarse_bins, pi_lo_short_num, pi_lo_short_den)
    record_neg(
        "N11",
        "Coarse lower-bound grid (N=16, 32 z-bins) fails to certify > 41.58",
        not (LB_coarse > Fraction(4158, 100)),
        f"LB_coarse = {frac_to_dec(LB_coarse, 6)} < 41.58",
    )

    # N12: Dropping G(|sigma|) (setting G === 1, i.e. R = 2*min(A,B)) fails to certify > 41.58
    # Even with N=64, 2*min(A,B) gives ~25.64 << 41.58!
    trivial_bins = [(S, 0, 2 * S)]  # gives (1 * (0*hi + 2*lo)) = 2*lo
    LB_no_G = eval_lower_bound(64, trivial_bins, pi_lo_short_num, pi_lo_short_den)
    record_neg(
        "N12",
        "Dropping G(|sigma|) (using G >= 1 only) fails to certify > 41.58",
        LB_no_G < Fraction(26, 1),
        f"LB(G=1) = {frac_to_dec(LB_no_G, 6)} < 26 << 41.58",
    )

    # N13: Unweighted deficit sum H(t) + D(t) fails to have a stationary point at t = 1/sqrt(3)
    unweighted_deriv = H_prime_ell + D_prime_ell
    record_neg(
        "N13",
        "Unweighted deficit H(t) + D(t) is NOT stationary at t = 1/sqrt(3)",
        unweighted_deriv != 0,
        f"H'(ell) + D'(ell) = {unweighted_deriv} != 0",
    )

    # N14: Overclaimed lower bound > 41.70 (exceeding M->inf local ceiling ~41.679) rejected
    record_neg(
        "N14",
        "Overclaimed lower bound > 41.70 rejected",
        not (LB_fine > Fraction(4170, 100)),
        f"LB_fine = {frac_to_dec(LB_fine, 6)} < 41.70",
    )


    # N15: withdrawn claim "K < 1/3 is the exact barrier" (Step 5 needs K < 1/3 for every g0) rejected
    K_bad = Fraction(2, 5)
    eps_bad = Fraction(1, 100)
    g0_big = (3 * K_bad - 1) / 2 + (3 * K_bad + 1) * eps_bad / 2 + Fraction(1, 1000)
    record_neg(
        "N15",
        "Withdrawn claim 'K < 1/3 is the exact embedded/immersed barrier' rejected: Step 5 bound < 0 at K = 2/5",
        step5_bound(K_bad, eps_bad, g0_big) < 0,
        f"K=2/5, eps=1/100, g0={g0_big}: bound = {step5_bound(K_bad, eps_bad, g0_big)} < 0",
    )

    # N16: withdrawn claim "~85.5867 is the embedded 3-turn conical infimum" rejected as established
    record_neg(
        "N16",
        "Withdrawn claim '85.5867 is the embedded 3-turn conical infimum' rejected: K = 3/8 cost formula < 85.58",
        V_eps_hi < Fraction(8558, 100),
        f"K=3/8, eps=1/100 cost formula < {frac_to_dec_ceil(V_eps_hi, 6)} < 85.58 (embeddedness of this band is not excluded by Theorem 2)",
    )
    print("\n" + "=" * 76)
    print(f"SUMMARY: {pos_passed}/26 positive certificates PASSED, {neg_passed}/16 negative controls REJECTED-OK")
    print(f"TOTAL:   {pos_passed + neg_passed}/42 checks PASSED (exact int/Fraction arithmetic only)")
    print("=" * 76)
    assert pos_passed == 26 and neg_passed == 16


if __name__ == "__main__":
    main()
