"""Standalone pure-Python exact rational verifier for PC-91256.

Verifies all algebraic identities, 2D and 1D Bernstein polynomial positivity
certificates, compactness bounds, universal and stratified tidal floors,
sub-luminal (c_s^2 <= 1/2) elimination, and 6 adversarial negative controls
using only Python standard-library exact rational arithmetic (fractions.Fraction,
int, math.comb). Zero floating-point arithmetic is used in any mathematical
computation or assertion.

Usage:
    python3 -I -B verify_certificate.py
    python3 -I -B -O verify_certificate.py   # must fail closed with exit code 2
"""

import math
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact 1D and 2D polynomial arithmetic over Q (fractions.Fraction)
# ---------------------------------------------------------------------------

def p1_add(a, b, scale=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def p1_mul(a, b):
    out = {}
    for i, vi in a.items():
        for j, vj in b.items():
            out[i + j] = out.get(i + j, Fraction(0)) + vi * vj
    return {k: v for k, v in out.items() if v}


def p1_diff(a):
    return {k - 1: k * v for k, v in a.items() if k > 0}


def p1_eval(a, x):
    tot = Fraction(0)
    for k, v in a.items():
        tot += v * (x ** k)
    return tot


def p2_add(a, b, scale=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def p2_mul(a, b):
    out = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            key = (i1 + i2, j1 + j2)
            out[key] = out.get(key, Fraction(0)) + v1 * v2
    return {k: v for k, v in out.items() if v}


def p2_diff_b(a):
    return {(i - 1, j): i * v for (i, j), v in a.items() if i > 0}


def p2_diff_X(a):
    return {(i, j - 1): j * v for (i, j), v in a.items() if j > 0}


def p2_eval_b(a, b_val):
    out = {}
    for (i, j), v in a.items():
        out[j] = out.get(j, Fraction(0)) + v * (b_val ** i)
    return {j: v for j, v in out.items() if v}


# ---------------------------------------------------------------------------
# Exact rational 1D and 2D Bernstein positivity certifiers
# ---------------------------------------------------------------------------

def poly1d_to_bernstein(poly_dict, deg, lo, hi):
    span = hi - lo
    c = [Fraction(0)] * (deg + 1)
    p_lo = [lo ** k for k in range(deg + 1)]
    p_sp = [span ** k for k in range(deg + 1)]
    for k, v in poly_dict.items():
        for j in range(k + 1):
            c[j] += v * math.comb(k, j) * p_lo[k - j] * p_sp[j]
    B = [Fraction(0)] * (deg + 1)
    for i in range(deg + 1):
        s = Fraction(0)
        for j in range(i + 1):
            if c[j]:
                s += c[j] * Fraction(math.comb(i, j), math.comb(deg, j))
        B[i] = s
    return B


def certify_1d_pos(poly_dict, lo, hi, max_depth=12):
    deg = max(poly_dict.keys()) if poly_dict else 0
    boxes = [(lo, hi, 0)]
    count = 0
    while boxes:
        a, b, d = boxes.pop()
        count += 1
        B = poly1d_to_bernstein(poly_dict, deg, a, b)
        if min(B) > 0:
            continue
        if max(B) <= 0 or d >= max_depth:
            return False, count
        mid = (a + b) / 2
        boxes.append((a, mid, d + 1))
        boxes.append((mid, b, d + 1))
    return True, count


def poly2d_to_bernstein(poly_dict, db, dX, b0, b1, X0, X1):
    sb, sX = b1 - b0, X1 - X0
    C = [[Fraction(0)] * (dX + 1) for _ in range(db + 1)]
    pb0 = [b0 ** k for k in range(db + 1)]
    psb = [sb ** k for k in range(db + 1)]
    pX0 = [X0 ** k for k in range(dX + 1)]
    psX = [sX ** k for k in range(dX + 1)]
    for (i, j), v in poly_dict.items():
        for p in range(i + 1):
            vb = v * math.comb(i, p) * pb0[i - p] * psb[p]
            if not vb:
                continue
            for q in range(j + 1):
                C[p][q] += vb * math.comb(j, q) * pX0[j - q] * psX[q]
    B1 = [[Fraction(0)] * (dX + 1) for _ in range(db + 1)]
    for q in range(dX + 1):
        for r in range(db + 1):
            s = Fraction(0)
            for p in range(r + 1):
                if C[p][q]:
                    s += C[p][q] * Fraction(math.comb(r, p), math.comb(db, p))
            B1[r][q] = s
    B2 = [[Fraction(0)] * (dX + 1) for _ in range(db + 1)]
    for r in range(db + 1):
        for s_idx in range(dX + 1):
            tot = Fraction(0)
            for q in range(s_idx + 1):
                if B1[r][q]:
                    tot += B1[r][q] * Fraction(math.comb(s_idx, q), math.comb(dX, q))
            B2[r][s_idx] = tot
    return B2


def certify_2d_pos(poly_dict, b_lo, b_hi, X_lo, X_hi, max_depth=8):
    db = max(i for i, j in poly_dict)
    dX = max(j for i, j in poly_dict)
    boxes = [(b_lo, b_hi, X_lo, X_hi, 0)]
    count = 0
    while boxes:
        b0, b1, X0, X1, d = boxes.pop()
        count += 1
        B = poly2d_to_bernstein(poly_dict, db, dX, b0, b1, X0, X1)
        mn = min(min(row) for row in B)
        if mn > 0:
            continue
        mx = max(max(row) for row in B)
        if mx <= 0 or d >= max_depth:
            return False, count
        if (b1 - b0) >= (X1 - X0) / 2:
            bm = (b0 + b1) / 2
            boxes.append((b0, bm, X0, X1, d + 1))
            boxes.append((bm, b1, X0, X1, d + 1))
        else:
            Xm = (X0 + X1) / 2
            boxes.append((b0, b1, X0, Xm, d + 1))
            boxes.append((b0, b1, Xm, X1, d + 1))
    return True, count


# ---------------------------------------------------------------------------
# Barrier construction helpers
# ---------------------------------------------------------------------------

B_STAR = Fraction(21, 25)
DENOM = 500
H_COEFFS_RAW = {
    (1, 0): 5 * DENOM,
    (2, 0): -5580, (2, 1): 2358, (2, 2): 466,
    (3, 0): 9304,  (3, 1): -9773, (3, 2): -856,
    (4, 0): -10751, (4, 1): 16333, (4, 2): 1004,
    (5, 0): 7682,  (5, 1): -13899, (5, 2): -783,
    (6, 0): -2571, (6, 1): 5172,  (6, 2): 99,
}


def build_R_poly(H_dict):
    Hb = p2_diff_b(H_dict)
    HX = p2_diff_X(H_dict)
    P_1 = {(0, 0): Fraction(1)}
    P_b = {(1, 0): Fraction(1)}
    P_X = {(0, 1): Fraction(1)}
    P_1pb = {(0, 0): Fraction(1), (1, 0): Fraction(1)}
    P_1p2X = {(0, 0): Fraction(1), (0, 1): Fraction(2)}
    P_1mX = {(0, 0): Fraction(1), (0, 1): Fraction(-1)}
    t1 = p2_mul(
        p2_mul(Hb, p2_add(H_dict, p2_mul(p2_add(p2_mul({(0, 0): Fraction(2)}, H_dict), {(0, 0): Fraction(-3)}), P_b))),
        P_1pb,
    )
    t2 = p2_mul(p2_mul(HX, P_1p2X), p2_add(p2_mul(H_dict, P_X), p2_mul(P_b, P_1mX), Fraction(-1)))
    inner3 = p2_add(
        p2_mul(p2_add(P_1, H_dict), P_1p2X),
        p2_mul(p2_add(p2_add(P_1, P_X, Fraction(-2)), H_dict, Fraction(-2)), P_1pb),
    )
    t3 = p2_mul(H_dict, inner3)
    return p2_add(p2_add(t1, t2), t3, Fraction(-1))


def build_Q_floor_polys(a_cap, lam_floor, J_deg=30):
    u_cap = a_cap / (1 + 2 * a_cap)
    Q_star = Fraction(1, 15) / lam_floor
    J_poly = {k + 5: Fraction(math.comb(k + 2, 2) * (2 ** k), k + 5) for k in range(J_deg + 1)}
    D_1d = {0: Fraction(1), 1: Fraction(-2)}
    D2_1d = p1_mul(D_1d, D_1d)
    S_1d = p1_mul(D2_1d, p1_add({0: Q_star}, J_poly))
    u5_1d = {5: Fraction(1)}
    two_m = p1_add({0: Fraction(5), 1: Fraction(-4)}, D_1d, Fraction(2) - a_cap)
    cond1 = p1_add(p1_mul(two_m, S_1d), u5_1d, Fraction(-2))
    c0_1d = p1_add(
        {1: Fraction(4)},
        p1_mul({0: Fraction(1), 1: Fraction(-1)}, D_1d),
        Fraction(4) * (Fraction(2) - a_cap),
    )
    cond2 = p1_add(
        p1_add({10: Fraction(1)}, p1_mul(p1_mul(two_m, S_1d), u5_1d), Fraction(-1)),
        p1_mul(c0_1d, p1_mul(S_1d, S_1d)),
    )
    return u_cap, cond1, cond2


def build_s0_barrier_poly(g_1d, s0):
    # P(a) = (s0*a + ((s0 + 1)*a - 3)*g)*(1 + g) - a*g'*(3*(1 + a) - (1 + 2*a)*(1 + g))
    One = {0: Fraction(1)}
    a1 = {1: Fraction(1)}
    gp = p1_diff(g_1d)
    t1 = p1_mul(
        p1_add(
            {1: s0},
            p1_mul({0: Fraction(-3), 1: s0 + 1}, g_1d),
        ),
        p1_add(One, g_1d),
    )
    t2 = p1_mul(
        p1_mul(a1, gp),
        p1_add(
            {0: Fraction(3), 1: Fraction(3)},
            p1_mul({0: Fraction(1), 1: Fraction(2)}, p1_add(One, g_1d)),
            Fraction(-1),
        ),
    )
    return p1_add(t1, t2, Fraction(-1))


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    passed = 0

    print("=== PC-91256 Exact Rational Certificate Verification ===")

    # -----------------------------------------------------------------------
    # Check 1: Exact algebraic identities of the 4D reduction and Q-flow
    # -----------------------------------------------------------------------
    test_points = [
        (Fraction(1, 5), Fraction(1, 10), Fraction(2, 5), Fraction(1, 2), Fraction(3, 2)),
        (Fraction(1, 3), Fraction(1, 4), Fraction(3, 5), Fraction(7, 4), Fraction(5, 2)),
        (Fraction(7, 20), Fraction(1, 8), Fraction(4, 5), Fraction(0), Fraction(7, 2)),
        (Fraction(1, 10), Fraction(1, 3), Fraction(1, 4), Fraction(3, 1), Fraction(4, 3)),
    ]
    for u, v, w, sigma, Y in test_points:
        D = 1 - 2 * u
        a = (u + v) / D
        b = (3 * u - w) / (w + v)
        X = u / (u + v)
        # Check u = aX / (1 + 2aX)
        assert u == (a * X) / (1 + 2 * a * X)
        # Exact derivatives from primitive TOV + tidal ODE
        du = w - u
        dv = 2 * v - (w + v) * a
        dw = 2 * w - (1 + sigma) * (w + v) * a
        da_prim = ((du + dv) * D - (u + v) * (-2 * du)) / (D * D)
        db_prim = ((3 * du - dw) * (w + v) - (3 * u - w) * (dw + dv)) / ((w + v) ** 2)
        dX_prim = (du * (u + v) - u * (du + dv)) / ((u + v) ** 2)
        # Autonomous (a, b, X) formulas
        da_aut = a * ((1 + a) * (1 + 2 * X) / (1 + b) + 1 - 2 * X - 2 * a)
        db_aut = a + (2 * a - 3) * b + sigma * a * (1 + b)
        dX_aut = (1 + 2 * X) / (1 + b) * (a * X - b * (1 - X))
        assert da_prim == da_aut
        assert db_prim == db_aut
        assert dX_prim == dX_aut
        # H-formula in (a, b, X) and H >= (w/u)(2 - a) identity
        H_prim = (w + 3 * v) / (u + v) * (2 - a)
        H_aut = ((1 + 2 * X) / (1 + b) + 2 * (1 - X)) * (2 - a)
        assert H_prim == H_aut
        assert (w + 3 * v) * u - w * (u + v) == v * (3 * u - w)
        # Exact dot-Q identity
        L = -3 - 2 * u / D + H_prim
        dY = 4 / D - Y * Y - L * Y
        B_u = 4 * (1 - u) / D
        dB_u = 4 * du / (D * D)
        Z = B_u - Y
        dZ = dB_u - dY
        W = (D ** 3) * Z / (u ** 5)
        dW = ((3 * (D ** 2) * (-2 * du) * Z + (D ** 3) * dZ) * (u ** 5) - (D ** 3) * Z * (5 * (u ** 4) * du)) / (u ** 10)
        dQ_prim = -dW / (W * W) - (u ** 4) / (D ** 3) * du
        Zt = D * Z
        dQ_id = -(u ** 4) * w / ((D ** 5) * (Z ** 2)) * (Zt * Zt - (5 - 4 * u) * Zt + 4 * u) - (u ** 5) / ((D ** 3) * (Z ** 2)) * H_prim * Y
        assert dQ_prim == dQ_id
    passed += 1
    print(f"[PASS 1] Exact 4D autonomous ODE, H-formula, and dot-Q identities verified ({len(test_points)} rational points).")

    # -----------------------------------------------------------------------
    # Check 2: Theorem 1 — Universal 3D causality & compactness bound
    # -----------------------------------------------------------------------
    H = {k: Fraction(v, DENOM) for k, v in H_COEFFS_RAW.items()}
    Hb = p2_diff_b(H)
    HX = p2_diff_X(H)
    R = build_R_poly(H)
    assert all(i >= 2 for (i, _j) in R.keys()), "R(b, X) must be divisible by b^2"
    R_div_b2 = {(i - 2, j): v for (i, j), v in R.items()}

    ok_Hb, cnt_Hb = certify_2d_pos(Hb, Fraction(0), B_STAR, Fraction(0), Fraction(1))
    assert ok_Hb, "H_b > 0 failed"
    passed += 1
    print(f"[PASS 2a] Theorem 1: H_b(b, X) > 0 on [0, 21/25] x [0, 1] certified ({cnt_Hb} boxes).")

    ok_R, cnt_R = certify_2d_pos(R_div_b2, Fraction(0), B_STAR, Fraction(0), Fraction(1))
    assert ok_R, "R/b^2 > 0 failed"
    passed += 1
    print(f"[PASS 2b] Theorem 1: R(b, X)/b^2 > 0 on [0, 21/25] x [0, 1] certified ({cnt_R} boxes).")

    He = p2_eval_b(H, B_STAR)
    HXe = p2_eval_b(HX, B_STAR)
    One = {0: Fraction(1)}
    X1 = {1: Fraction(1)}
    P1_1p2X = {0: Fraction(1), 1: Fraction(2)}
    P1_1mX = {0: Fraction(1), 1: Fraction(-1)}

    A_1d = p1_add(
        p1_mul(p1_mul(HXe, P1_1p2X), p1_add(p1_mul(He, X1), P1_1mX, -B_STAR)),
        p1_mul(
            He,
            p1_add(
                p1_mul(p1_add(One, He), P1_1p2X),
                p1_add(p1_add(One, X1, Fraction(-2)), He, Fraction(-2)),
                Fraction(1) + B_STAR,
            ),
        ),
        Fraction(-1),
    )
    B_1d = p1_add(
        p1_mul(He, p1_add(p1_add(p1_mul({0: Fraction(2)}, He), X1, Fraction(2)), One, Fraction(-1))),
        p1_mul(p1_mul(HXe, P1_1p2X), P1_1mX),
        Fraction(-1),
    )

    ok_A, cnt_A = certify_1d_pos(A_1d, Fraction(0), Fraction(1))
    assert ok_A, "A(X) > 0 failed"
    passed += 1
    print(f"[PASS 2c] Theorem 1: A(X) > 0 on [0, 1] certified ({cnt_A} box).")

    ok_B, cnt_B = certify_1d_pos(B_1d, Fraction(0), Fraction(1))
    assert ok_B, "B(X) > 0 failed"
    passed += 1
    print(f"[PASS 2d] Theorem 1: B(X) > 0 on [0, 1] certified ({cnt_B} box).")

    A_STAR = Fraction(13401, 10000)
    C_STAR = A_STAR / (1 + 2 * A_STAR)
    assert C_STAR == Fraction(13401, 36802)
    ok_cap, cnt_cap = certify_1d_pos(p1_add({0: A_STAR}, He, Fraction(-1)), Fraction(0), Fraction(1))
    assert ok_cap, "H(21/25, X) < 13401/10000 failed"
    passed += 1
    print(f"[PASS 2e] Theorem 1: H(21/25, X) < 13401/10000 certified ({cnt_cap} box) => u < 13401/36802.")

    # -----------------------------------------------------------------------
    # Check 3: Theorem 2 — Universal causal tidal floor Lambda > 297/500 = 0.594
    # -----------------------------------------------------------------------
    LAM_FLOOR = Fraction(297, 500)
    u_cap, cond1, cond2 = build_Q_floor_polys(A_STAR, LAM_FLOOR, J_deg=30)
    assert u_cap == C_STAR
    ok_c1, cnt_c1 = certify_1d_pos(cond1, Fraction(0), C_STAR)
    ok_c2, cnt_c2 = certify_1d_pos(cond2, Fraction(0), C_STAR)
    assert ok_c1 and ok_c2, "Theorem 2 floor failed"
    prop_floor = Fraction(243340, 1554957)
    assert LAM_FLOOR > Fraction(379, 100) * prop_floor
    passed += 1
    print(f"[PASS 3] Theorem 2: Universal causal floor Lambda > 297/500 (= 0.594, > 3.79x proposer floor) certified ({cnt_c1}+{cnt_c2} boxes).")

    # -----------------------------------------------------------------------
    # Check 4: Theorem 3 — Counterexample localization & stratified floors
    # -----------------------------------------------------------------------
    stratified = [
        (Fraction(109, 100), Fraction(57, 50), "a <= 109/100 (u <= 109/318) => Lambda > 57/50 = 1.14 > 1.11336"),
        (Fraction(1, 1), Fraction(3, 2), "a <= 1 (u <= 1/3) => Lambda > 3/2 = 1.5"),
        (Fraction(1, 2), Fraction(18, 1), "a <= 1/2 (u <= 1/4) => Lambda > 18"),
    ]
    for idx_s, (a0, lam0, label) in enumerate(stratified, start=1):
        u0, s_c1, s_c2 = build_Q_floor_polys(a0, lam0, J_deg=24)
        ok1, n1 = certify_1d_pos(s_c1, Fraction(0), u0)
        ok2, n2 = certify_1d_pos(s_c2, Fraction(0), u0)
        assert ok1 and ok2, f"Stratified check failed for {label}"
        passed += 1
        print(f"[PASS 4{chr(96 + idx_s)}] Theorem 3: {label} certified ({n1}+{n2} boxes).")

    # -----------------------------------------------------------------------
    # Check 5: Theorem 4 — Global elimination of c_s^2 <= 1/2 (d rho/dp >= 2)
    # -----------------------------------------------------------------------
    g2 = {1: Fraction(2, 5), 2: Fraction(3, 20), 5: Fraction(9, 20)}
    assert p1_eval(g2, Fraction(0)) == 0
    assert p1_eval(g2, Fraction(1)) == 1
    # Check (a - g2(a)) / (a*(1 - a)) = (12 + 9a + 9a^2 + 9a^3)/20 > 0 on [0, 1]
    q_gap = {0: Fraction(12, 20), 1: Fraction(9, 20), 2: Fraction(9, 20), 3: Fraction(9, 20)}
    # Verify exact polynomial identity: a - g2(a) == a*(1 - a)*q_gap(a)
    lhs_gap = p1_add({1: Fraction(1)}, g2, Fraction(-1))
    rhs_gap = p1_mul({1: Fraction(1), 2: Fraction(-1)}, q_gap)
    assert lhs_gap == rhs_gap
    ok_gap, cnt_gap = certify_1d_pos(q_gap, Fraction(0), Fraction(1))
    assert ok_gap
    P2 = build_s0_barrier_poly(g2, Fraction(2))
    assert all(k >= 2 for k in P2.keys())
    P2_div_a2 = {k - 2: v for k, v in P2.items()}
    ok_P2, cnt_P2 = certify_1d_pos(P2_div_a2, Fraction(0), Fraction(1))
    assert ok_P2
    passed += 1
    print(f"[PASS 5] Theorem 4: d rho/dp >= 2 (c_s^2 <= 1/2) barrier g2(a) certified ({cnt_gap}+{cnt_P2} boxes) => a < 1, u < 1/3, Lambda > 3/2.")

    # -----------------------------------------------------------------------
    # Check 6: Adversarial negative controls (ALL 6 MUST FAIL)
    # -----------------------------------------------------------------------
    neg_passed = 0

    # Neg 1: Falsified cap a_* = 1335/1000 < H(21/25, 1)
    ok_n1, _ = certify_1d_pos(p1_add({0: Fraction(1335, 1000)}, He, Fraction(-1)), Fraction(0), Fraction(1))
    assert not ok_n1
    neg_passed += 1

    # Neg 2: Perturbed barrier c_{2,0} lowered by 1/2 breaks R/b^2 > 0
    H_bad = dict(H)
    H_bad[(2, 0)] = H_bad[(2, 0)] - Fraction(1, 2)
    R_bad = build_R_poly(H_bad)
    R_bad_div = {(i - 2, j): v for (i, j), v in R_bad.items()}
    ok_n2, _ = certify_2d_pos(R_bad_div, Fraction(0), B_STAR, Fraction(0), Fraction(1))
    assert not ok_n2
    neg_passed += 1

    # Neg 3: Over-claimed universal floor Lambda > 600/1000 = 0.600 at a_* = 13401/10000
    _, _, n3_c2 = build_Q_floor_polys(A_STAR, Fraction(600, 1000), J_deg=30)
    ok_n3, _ = certify_1d_pos(n3_c2, Fraction(0), C_STAR)
    assert not ok_n3
    neg_passed += 1

    # Neg 4: Over-claimed stratified floor Lambda > 112/100 at a0 = 110/100
    u_n4, _, n4_c2 = build_Q_floor_polys(Fraction(110, 100), Fraction(112, 100), J_deg=24)
    ok_n4, _ = certify_1d_pos(n4_c2, Fraction(0), u_n4)
    assert not ok_n4
    neg_passed += 1

    # Neg 5: Invalid barrier g_bad(a) = 2/5 a + 3/5 a^2 for s0 = 2
    P2_bad = build_s0_barrier_poly({1: Fraction(2, 5), 2: Fraction(3, 5)}, Fraction(2))
    P2_bad_div = {k - 2: v for k, v in P2_bad.items()}
    ok_n5, _ = certify_1d_pos(P2_bad_div, Fraction(0), Fraction(1))
    assert not ok_n5
    neg_passed += 1

    # Neg 6: Over-extended domain b in [0, 1] breaks H_b > 0
    ok_n6, _ = certify_2d_pos(Hb, Fraction(0), Fraction(1), Fraction(0), Fraction(1))
    assert not ok_n6
    neg_passed += 1

    print(f"[PASS 6] Adversarial negative controls: {neg_passed}/6 falsified claims properly rejected.")

    elapsed = time.perf_counter() - t0
    print(f"ALL CHECKS PASSED: {passed} main exact rational checks + {neg_passed}/6 negative controls in {elapsed:.3f} s.")


if __name__ == "__main__":
    main()
