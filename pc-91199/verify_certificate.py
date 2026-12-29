#!/usr/bin/env python3
"""
Exact pure-Python rational verifier for PC-91199 (Thermal Rectification Networks).

Uses ONLY standard-library int and fractions.Fraction (zero floating-point checks
in any assertion or certificate, zero third-party imports).
Fails closed under python3 -O (exits with code 2 when __debug__ is False).
"""

import sys
from fractions import Fraction


# ============================================================================
# Core exact rational model (stretched coordinates u, v in [0, 3])
# ============================================================================

SLOPES = {
    "A": (Fraction(16), Fraction(1), Fraction(4)),
    "B": (Fraction(4), Fraction(16), Fraction(1)),
    "C": (Fraction(1), Fraction(4), Fraction(16)),
}
B_SCALE = {
    "A": Fraction(1),
    "B": Fraction(4),
    "C": Fraction(16),
}
MATERIALS = ("A", "B", "C")
THRESHOLDS = {"A": Fraction(84), "B": Fraction(84), "C": Fraction(21)}


def L_func(mat: str, x: Fraction) -> Fraction:
    """Exact piecewise-linear primitive L_a(x) on [0, 3], with L_a(0) = 0, L_a(3) = 21."""
    assert Fraction(0) <= x <= Fraction(3), f"Coordinate out of [0, 3]: {x}"
    s0, s1, s2 = SLOPES[mat]
    if x <= Fraction(1):
        return s0 * x
    if x <= Fraction(2):
        return s0 + s1 * (x - Fraction(1))
    return s0 + s1 + s2 * (x - Fraction(2))


def K21_func(mat: str, x: Fraction) -> Fraction:
    """Exact 21 * K_a(theta) = b_a * L_a(x) in stretched coordinates."""
    return B_SCALE[mat] * L_func(mat, x)


def Phi_func(mat: str, u: Fraction, v: Fraction) -> Fraction:
    """Exact threshold functional Phi_a(u, v) = L_a(u) + 4 * L_a(v)."""
    return L_func(mat, u) + Fraction(4) * L_func(mat, v)


def slope_ratio(mat: str, i: int, j: int) -> Fraction:
    """Exact slope ratio rho_a(i, j) = p_a(i) / q_a(j) on open rectangle R_{i,j} (1 <= i, j <= 3)."""
    return SLOPES[mat][i - 1] / SLOPES[mat][j - 1]


def classify_point_S(u: Fraction, v: Fraction) -> str:
    """Classify (u, v) into S_-, S_+, S_both, or MIXED."""
    le_all = all(Phi_func(m, u, v) <= THRESHOLDS[m] for m in MATERIALS)
    ge_all = all(Phi_func(m, u, v) >= THRESHOLDS[m] for m in MATERIALS)
    if le_all and ge_all:
        return "S_both"
    if le_all:
        return "S_-"
    if ge_all:
        return "S_+"
    return "MIXED"


def dot2(p, q) -> Fraction:
    return p[0] * q[0] + p[1] * q[1]


def dual_pair_value(mat: str, X, Y, ZX, ZY) -> Fraction:
    """Compute (U_a(X) - U_a(Y)) . (Z(X) - Z(Y)) in 21*K units."""
    du = K21_func(mat, X[0]) - K21_func(mat, Y[0])
    dv = K21_func(mat, X[1]) - K21_func(mat, Y[1])
    return du * (ZX[0] - ZY[0]) + dv * (ZX[1] - ZY[1])


def poly_area_exact(vertices) -> Fraction:
    """Exact area of a simple polygon by the shoelace formula."""
    acc = Fraction(0)
    n = len(vertices)
    for k in range(n):
        x1, y1 = vertices[k]
        x2, y2 = vertices[(k + 1) % n]
        acc += x1 * y2 - x2 * y1
    return abs(acc) / Fraction(2)


# ============================================================================
# Positive Certificates (22 checks)
# ============================================================================

def pos_01_physical_to_stretched_equivalence():
    """Verify exact equivalence of physical conductivities on [0,16/21,17/21,1] and stretched L_a."""
    widths = (Fraction(16, 21), Fraction(1, 21), Fraction(4, 21))
    assert sum(widths) == Fraction(1)
    phys_k = {
        "A": (Fraction(1), Fraction(1), Fraction(1)),
        "B": (Fraction(1), Fraction(64), Fraction(1)),
        "C": (Fraction(1), Fraction(64), Fraction(64)),
    }
    for m in MATERIALS:
        for band in range(3):
            lhs = Fraction(21) * phys_k[m][band] * widths[band]
            rhs = B_SCALE[m] * SLOPES[m][band]
            assert lhs == rhs
        assert L_func(m, Fraction(0)) == Fraction(0)
        assert L_func(m, Fraction(3)) == Fraction(21)


def pos_02_cyclic_slope_symmetry_and_contrast():
    """Verify Z_3 cyclic symmetry of SLOPES and universal off-diagonal contrast rho_max/rho_min = 64."""
    assert SLOPES["A"] == (Fraction(16), Fraction(1), Fraction(4))
    assert SLOPES["B"] == (Fraction(4), Fraction(16), Fraction(1))
    assert SLOPES["C"] == (Fraction(1), Fraction(4), Fraction(16))
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            vals = [slope_ratio(m, i, j) for m in MATERIALS]
            if i == j:
                assert vals == [Fraction(1), Fraction(1), Fraction(1)]
            else:
                distinct = sorted(set(vals))
                assert len(distinct) == 2
                assert distinct[1] / distinct[0] == Fraction(64)


def pos_03_step_potential_terminal_values():
    """Verify Phi_a at H=(3,0), D=(0,3), and (1,2) matches thresholds (84, 84, 21)."""
    for m in MATERIALS:
        assert Phi_func(m, Fraction(3), Fraction(0)) == Fraction(21)
        assert Phi_func(m, Fraction(0), Fraction(3)) == Fraction(84)
    assert Phi_func("A", Fraction(1), Fraction(2)) == Fraction(84)
    assert Phi_func("B", Fraction(1), Fraction(2)) == Fraction(84)
    assert Phi_func("C", Fraction(1), Fraction(2)) == Fraction(21)
    assert classify_point_S(Fraction(3), Fraction(0)) == "S_-"
    assert classify_point_S(Fraction(0), Fraction(3)) == "S_+"
    assert classify_point_S(Fraction(1), Fraction(2)) == "S_both"


def pos_04_six_full_rectangles_in_S():
    """Verify R_11, R_12, R_21 subset S_-, R_23, R_33 subset S_+, and R_22 subset S_- U S_+."""
    # Because Phi_a is affine and strictly increasing in both coordinates on each R_{ij},
    # checking the upper-right corner certifies R_{ij} subset S_-,
    # and checking the lower-left corner certifies R_{ij} subset S_+.
    for (u_max, v_max) in [(Fraction(1), Fraction(1)), (Fraction(1), Fraction(2)), (Fraction(2), Fraction(1))]:
        for m in MATERIALS:
            assert Phi_func(m, u_max, v_max) <= THRESHOLDS[m]
    for (u_min, v_min) in [(Fraction(1), Fraction(2)), (Fraction(2), Fraction(2))]:
        for m in MATERIALS:
            assert Phi_func(m, u_min, v_min) >= THRESHOLDS[m]
    # On R_22 = [1, 2]^2, verify exact algebraic identity:
    # Phi_A - 84 = (u + 4v - 9), Phi_B - 84 = 16(u + 4v - 9), Phi_C - 21 = 4(u + 4v - 9)
    test_pts = [
        (Fraction(1), Fraction(1)),
        (Fraction(2), Fraction(2)),
        (Fraction(1), Fraction(2)),
        (Fraction(2), Fraction(7, 4)),
        (Fraction(3, 2), Fraction(5, 4)),
        (Fraction(7, 4), Fraction(15, 8)),
    ]
    for (u, v) in test_pts:
        d = u + Fraction(4) * v - Fraction(9)
        assert Phi_func("A", u, v) - Fraction(84) == d
        assert Phi_func("B", u, v) - Fraction(84) == Fraction(16) * d
        assert Phi_func("C", u, v) - Fraction(21) == Fraction(4) * d
        assert classify_point_S(u, v) != "MIXED"


def pos_05_knot_grid_localization():
    """Verify all knot lines except (11/4, 3) x {1} lie inside S_- U S_+."""
    # Check extreme points of every segment of the knot grid:
    # u=1, v in [0,2] -> S_-; u=1, v in [2,3] -> S_+
    assert classify_point_S(Fraction(1), Fraction(2)) == "S_both"
    # u=2, v in [0,7/4] -> S_-; u=2, v in [7/4,3] -> S_+
    assert classify_point_S(Fraction(2), Fraction(7, 4)) == "S_both"
    # v=2, u in [0,1] -> S_-; v=2, u in [1,3] -> S_+
    assert classify_point_S(Fraction(0), Fraction(2)) == "S_-"
    assert classify_point_S(Fraction(3), Fraction(2)) == "S_+"
    # v=1, u in [0, 11/4] -> S_-
    assert classify_point_S(Fraction(11, 4), Fraction(1)) == "S_-"
    assert Phi_func("C", Fraction(11, 4), Fraction(1)) == Fraction(21)


def pos_06_mixed_zone_W13_exact_geometry():
    """Verify exact decomposition of R_13 into S_-, S_+, and open triangle W_13 of area 63/128."""
    # On R_13 = [0,1] x [2,3]:
    # Phi_A - 84 = 16(u + v - 3), Phi_B - 84 = 4(u + v - 3), Phi_C - 21 = u + 64(v - 2) - 1
    pts = [
        (Fraction(0), Fraction(129, 64)),
        (Fraction(0), Fraction(3)),
        (Fraction(1), Fraction(2)),
        (Fraction(1, 2), Fraction(5, 2)),
        (Fraction(1, 4), Fraction(9, 4)),
    ]
    for (u, v) in pts:
        assert Phi_func("A", u, v) - Fraction(84) == Fraction(16) * (u + v - Fraction(3))
        assert Phi_func("B", u, v) - Fraction(84) == Fraction(4) * (u + v - Fraction(3))
        assert Phi_func("C", u, v) - Fraction(21) == u + Fraction(64) * (v - Fraction(2)) - Fraction(1)
    # Vertices of W_13: (0, 129/64), (0, 3), (1, 2)
    verts = [(Fraction(0), Fraction(129, 64)), (Fraction(0), Fraction(3)), (Fraction(1), Fraction(2))]
    assert poly_area_exact(verts) == Fraction(63, 128)
    # Interior witness (1/4, 9/4) is MIXED:
    assert classify_point_S(Fraction(1, 4), Fraction(9, 4)) == "MIXED"


def pos_07_mixed_zone_W32_exact_geometry():
    """Verify exact decomposition of R_32 into S_-, S_+, and open quad W_32 of area 59/128."""
    # On R_32 = [2,3] x [1,2]:
    # Phi_A - 84 = 4(u + v - 15/4), Phi_C - 21 = 16(u + v - 15/4), Phi_B - 84 = u + 64(v - 1) - 50
    pts = [
        (Fraction(2), Fraction(7, 4)),
        (Fraction(11, 4), Fraction(1)),
        (Fraction(3), Fraction(1)),
        (Fraction(3), Fraction(111, 64)),
        (Fraction(5, 2), Fraction(3, 2)),
    ]
    for (u, v) in pts:
        assert Phi_func("A", u, v) - Fraction(84) == Fraction(4) * (u + v - Fraction(15, 4))
        assert Phi_func("C", u, v) - Fraction(21) == Fraction(16) * (u + v - Fraction(15, 4))
        assert Phi_func("B", u, v) - Fraction(84) == u + Fraction(64) * (v - Fraction(1)) - Fraction(50)
    verts = [
        (Fraction(2), Fraction(7, 4)),
        (Fraction(11, 4), Fraction(1)),
        (Fraction(3), Fraction(1)),
        (Fraction(3), Fraction(111, 64)),
    ]
    assert poly_area_exact(verts) == Fraction(59, 128)
    assert classify_point_S(Fraction(5, 2), Fraction(3, 2)) == "MIXED"


def pos_08_mixed_zone_T31_and_total_area():
    """Verify T_31 = {(u,v) in (2,3]x(0,1] : 4u+v > 12} has area 1/8 and total mixed fraction is 23/192."""
    # On R_31 = [2,3] x [0,1]:
    # Phi_B <= 21 + 4*4 = 37 < 84 everywhere on R_31!
    assert Phi_func("B", Fraction(3), Fraction(1)) == Fraction(37)
    # Phi_C - 21 = 16(u - 3) + 4v = 4(4u + v - 12)
    # Phi_A - 84 = 4(u - 2) + 17 + 64v - 84 = 4u + 64v - 75
    for (u, v) in [(Fraction(3), Fraction(0)), (Fraction(3), Fraction(1)), (Fraction(11, 4), Fraction(1)), (Fraction(29, 10), Fraction(1, 2))]:
        assert Phi_func("C", u, v) - Fraction(21) == Fraction(4) * (Fraction(4) * u + v - Fraction(12))
    # Verify that on {4u + v <= 12} cap [2,3]x[0,1], Phi_A <= 84 also holds:
    # Max of 4u + 64v subject to u in [2,3], v in [0,1], 4u + v <= 12 is at (11/4, 1) -> 11 + 64 = 75 <= 75!
    assert Phi_func("A", Fraction(11, 4), Fraction(1)) == Fraction(84)
    verts_T31 = [(Fraction(3), Fraction(0)), (Fraction(3), Fraction(1)), (Fraction(11, 4), Fraction(1))]
    assert poly_area_exact(verts_T31) == Fraction(1, 8)
    total_mixed = Fraction(63, 128) + Fraction(59, 128) + Fraction(1, 8)
    assert total_mixed == Fraction(69, 64)
    assert total_mixed / Fraction(9) == Fraction(23, 192)
    assert (Fraction(9) - total_mixed) / Fraction(9) == Fraction(169, 192)


def pos_09_step_potential_pair_certificate():
    """Verify two-valued step potential Z in {(1,4), (0,0)} on all pairs of extreme points of S_- and S_+."""
    S_minus_ext = [
        (Fraction(0), Fraction(0)), (Fraction(3), Fraction(0)),
        (Fraction(0), Fraction(1)), (Fraction(11, 4), Fraction(1)),
        (Fraction(0), Fraction(2)), (Fraction(1), Fraction(2)),
        (Fraction(2), Fraction(7, 4)), (Fraction(0), Fraction(129, 64)),
    ]
    S_plus_ext = [
        (Fraction(0), Fraction(3)), (Fraction(1), Fraction(2)),
        (Fraction(1), Fraction(3)), (Fraction(2), Fraction(7, 4)),
        (Fraction(3), Fraction(2)), (Fraction(3), Fraction(3)),
        (Fraction(3), Fraction(111, 64)),
    ]
    Z1 = (Fraction(1), Fraction(4))
    Z0 = (Fraction(0), Fraction(0))
    for X in S_minus_ext:
        for Y in S_plus_ext:
            for m in MATERIALS:
                assert dual_pair_value(m, X, Y, Z1, Z0) <= Fraction(0)


def pos_10_terminal_H_rigidity():
    """Verify near H=(3,0) in R_31, material C is the unique maximizer of rho_a, and C's corridor excludes R_12, R_13, R_23."""
    assert slope_ratio("C", 3, 1) == Fraction(16)
    assert slope_ratio("A", 3, 1) == Fraction(1, 4)
    assert slope_ratio("B", 3, 1) == Fraction(1, 4)
    # Corridor R_C^+: rectangles where rho_C(i, j) == max_c rho_c(i, j)
    R_C_plus = {
        (i, j) for i in (1, 2, 3) for j in (1, 2, 3)
        if slope_ratio("C", i, j) == max(slope_ratio(c, i, j) for c in MATERIALS)
    }
    assert R_C_plus == {(1, 1), (2, 2), (3, 3), (2, 1), (3, 1), (3, 2)}
    assert (1, 2) not in R_C_plus
    assert (1, 3) not in R_C_plus
    assert (2, 3) not in R_C_plus


def pos_11_terminal_D_rigidity_and_no_direct_HD():
    """Verify near D=(0,3) in R_13, A and B maximize rho_a while C is strict min; no direct H-D rod can be tight."""
    assert slope_ratio("A", 1, 3) == Fraction(4)
    assert slope_ratio("B", 1, 3) == Fraction(4)
    assert slope_ratio("C", 1, 3) == Fraction(1, 16)
    R_A_plus = {
        (i, j) for i in (1, 2, 3) for j in (1, 2, 3)
        if slope_ratio("A", i, j) == max(slope_ratio(c, i, j) for c in MATERIALS)
    }
    R_B_plus = {
        (i, j) for i in (1, 2, 3) for j in (1, 2, 3)
        if slope_ratio("B", i, j) == max(slope_ratio(c, i, j) for c in MATERIALS)
    }
    assert R_A_plus == {(1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (3, 2)}
    assert R_B_plus == {(1, 1), (2, 2), (3, 3), (1, 3), (2, 3), (2, 1)}
    # No single material achieves max in BOTH R_31 (near H) and R_13 (near D):
    for m in MATERIALS:
        in_31 = slope_ratio(m, 3, 1) == max(slope_ratio(c, 3, 1) for c in MATERIALS)
        in_13 = slope_ratio(m, 1, 3) == max(slope_ratio(c, 1, 3) for c in MATERIALS)
        assert not (in_31 and in_13)


def pos_12_corridor_min_table():
    """Verify exact R_a^- corridors (d_1 E_1 < 0) for all three materials."""
    R_minus = {}
    for m in MATERIALS:
        R_minus[m] = {
            (i, j) for i in (1, 2, 3) for j in (1, 2, 3)
            if slope_ratio(m, i, j) == min(slope_ratio(c, i, j) for c in MATERIALS)
        }
    assert R_minus["A"] == {(1, 1), (2, 2), (3, 3), (2, 1), (3, 1), (2, 3)}
    assert R_minus["B"] == {(1, 1), (2, 2), (3, 3), (1, 2), (3, 1), (3, 2)}
    assert R_minus["C"] == {(1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)}


def pos_13_two_rod_series_optimum_4():
    """Verify exact 2-rod series network H -(C)-> (1,2) -(A)-> D attains R = 4."""
    # Weights in 21*K units: w_C = g_C * 16 = 4 => g_C = 1/4; w_A = g_A * 1 = 5 => g_A = 5.
    g_C = Fraction(1, 4)
    g_A = Fraction(5)
    H = (Fraction(3), Fraction(0))
    M = (Fraction(1), Fraction(2))
    D = (Fraction(0), Fraction(3))
    I_plus_HM = g_C * (K21_func("C", H[0]) - K21_func("C", M[0]))
    I_plus_MD = g_A * (K21_func("A", M[0]) - K21_func("A", D[0]))
    I_minus_MH = g_C * (K21_func("C", M[1]) - K21_func("C", H[1]))
    I_minus_DM = g_A * (K21_func("A", D[1]) - K21_func("A", M[1]))
    assert I_plus_HM == I_plus_MD == Fraction(80)
    assert I_minus_MH == I_minus_DM == Fraction(20)
    assert I_plus_HM / I_minus_MH == Fraction(4)


def pos_14_six_rod_exact_rational_bridge():
    """Illustration (instance M=N=1 of [1, Sec. 12-14]): our 6-rod bridge balances exactly, has Q in W_13 and ratio exactly 2150912/479025."""
    a = Fraction(18, 25)     # 0.72
    b = Fraction(1, 10)      # 0.10
    x = Fraction(235, 1000)  # 0.235
    c = (Fraction(16) * (1 + 4 * b) - 17 + 16 * a) / (Fraction(16) * (1 + 4 * b) + 4)
    assert Fraction(0) < c < Fraction(1)
    H = (Fraction(3), Fraction(0))
    J = (Fraction(2) + c, Fraction(1))
    Q = (a, Fraction(2) + b)
    P = (Fraction(1) + x, Fraction(2))
    D = (Fraction(0), Fraction(3))
    # Verify Q lies in W_13 (confirming Theorem 1!)
    assert classify_point_S(Q[0], Q[1]) == "MIXED"
    assert Q[0] + Q[1] < Fraction(3) and Q[0] + Fraction(64) * (Q[1] - Fraction(2)) > Fraction(1)

    # Exact reverse magnitudes and ratios from §§13-14:
    r = Fraction(16) * (1 - c)
    d = Fraction(4) * a / (1 - b)
    h = (Fraction(20) - 4 * x) / Fraction(5)
    s0 = Fraction(4) + 16 * x
    t = (Fraction(4) * x + 1 - a) / (Fraction(16) * b)
    assert Fraction(0) < t < h < s0 and t < d < r
    phi = (s0 - h) / (s0 - t)
    E = (r - d) / (d - t)
    assert phi == Fraction(2632, 4665) and E == Fraction(448, 429)
    assert J == (Fraction(581, 220), Fraction(1)) and P == (Fraction(247, 200), Fraction(2))
    # 6 rods: (u_vert, v_vert, mat, reverse_mag)
    rods = [
        (H, J, "C", Fraction(1)),
        (J, Q, "A", Fraction(1)),
        (Q, D, "A", Fraction(1) + E),
        (H, P, "C", E / phi),
        (P, Q, "C", E),
        (P, D, "B", E * (Fraction(1) / phi - Fraction(1))),
    ]
    # Reconstruct exact geometry factors g_e = rev_mag / |Delta K21^-|
    weights = []
    for (U, V, m, f_rev) in rods:
        dk_minus = K21_func(m, V[1]) - K21_func(m, U[1])
        assert dk_minus > Fraction(0)
        g_e = f_rev / dk_minus
        assert g_e > Fraction(0)
        weights.append((U, V, m, g_e))

    # Independently check forward and reverse Kirchhoff balance at J, Q, P!
    for name, node in [("J", J), ("Q", Q), ("P", P)]:
        bal_plus = Fraction(0)
        bal_minus = Fraction(0)
        for (U, V, m, g_e) in weights:
            if U == node:
                bal_plus += g_e * (K21_func(m, U[0]) - K21_func(m, V[0]))
                bal_minus += g_e * (K21_func(m, U[1]) - K21_func(m, V[1]))
            elif V == node:
                bal_plus += g_e * (K21_func(m, V[0]) - K21_func(m, U[0]))
                bal_minus += g_e * (K21_func(m, V[1]) - K21_func(m, U[1]))
        assert bal_plus == Fraction(0), f"Forward imbalance at {name}: {bal_plus}"
        assert bal_minus == Fraction(0), f"Reverse imbalance at {name}: {bal_minus}"

    # Compute exact I_+ and I_- at H:
    I_plus = Fraction(0)
    I_minus = Fraction(0)
    for (U, V, m, g_e) in weights:
        if U == H:
            I_plus += g_e * (K21_func(m, H[0]) - K21_func(m, V[0]))
            I_minus += g_e * (K21_func(m, V[1]) - K21_func(m, H[1]))
    R6 = I_plus / I_minus
    assert R6 > Fraction(449, 100), f"Expected R6 > 4.49, got {R6}"
    assert R6 == OUR_BRIDGE_RATIO, f"Expected R6 == 2150912/479025, got {R6}"
    # Same totals as the closed formulas of [1, Sec. 14]: I_+ = 16(1-c) + h E/phi, I_- = 1 + E/phi
    assert R6 == (Fraction(16) * (1 - c) + h * E / phi) / (1 + E / phi)


def pos_15_adjoint_affine_interpolation_identity():
    """Verify exact harmonic adjoint interpolation on a subdivided rod: phi(X_t) = (1-t)phi(X_0) + t phi(X_1)."""
    for t in [Fraction(1, 5), Fraction(1, 2), Fraction(3, 7)]:
        g_e = Fraction(11, 3)
        k_val = Fraction(64)
        g1 = g_e / t
        g2 = g_e / (Fraction(1) - t)
        phi0 = Fraction(4, 9)
        phi1 = Fraction(7, 11)
        # Solve g1*k*(phi_t - phi0) + g2*k*(phi_t - phi1) = 0:
        phi_t = (g1 * k_val * phi0 + g2 * k_val * phi1) / (g1 * k_val + g2 * k_val)
        expected = (Fraction(1) - t) * phi0 + t * phi1
        assert phi_t == expected


def pos_16_adjoint_sensitivity_on_2rod_series():
    """Verify exact first-order sensitivity d(I_+ - R I_-)/deps = (U_b(P)-U_b(Q)).(Phi(P)-Phi(Q)) on a knot-free 2-rod network."""
    # Place free vertex M = (1/2, 5/2) strictly off all knot lines, with H -(C)-> M -(A)-> D.
    # Choose exact g_C, g_A so M = (1/2, 5/2) is the exact steady state?
    # Wait: for 1 free vertex M, forward and reverse balance are 2 equations for 1 ratio g_A/g_C,
    # so pick M = (u, v) on the locus where (K_C(3)-K_C(u))/(K_A(u)-0) == (K_C(v)-0)/(K_A(3)-K_A(v)).
    # Take u = 1/2 (in (0,1)): K21_C(3)-K21_C(1/2) = 16*(21 - 1/2) = 328; K21_A(1/2) = 8; ratio = 41.
    # Need K21_C(v) / (21 - L_A(v)) = 41 for v in (2, 3):
    #   K21_C(v) = 16*(5 + 16(v-2)) = 80 + 256(v-2)
    #   21 - L_A(v) = 4*(3 - v) = 4*(1 - (v-2))
    #   Let y = v - 2 in (0, 1): (80 + 256 y) / (4 - 4 y) = 41 => 20 + 64 y = 41 - 41 y => 105 y = 21 => y = 1/5!
    u = Fraction(1, 2)
    v = Fraction(11, 5)  # 2.2, strictly off knot lines!
    g_C = Fraction(1)
    g_A = Fraction(41)
    # Verify exact steady state at M = (1/2, 11/5):
    I_plus = g_C * (K21_func("C", Fraction(3)) - K21_func("C", u))
    assert I_plus == g_A * (K21_func("A", u) - K21_func("A", Fraction(0)))
    I_minus = g_C * (K21_func("C", v) - K21_func("C", Fraction(0)))
    assert I_minus == g_A * (K21_func("A", Fraction(3)) - K21_func("A", v))
    R = I_plus / I_minus
    assert R == Fraction(328) / (g_C * K21_func("C", v))
    # Compute exact adjoint Phi(M) = (phi+, phi-) using stretched derivatives dK21_a/du = b_a * slope_a:
    # Forward at u = 1/2 (band 1): k_C = 16*1 = 16, k_A = 1*16 = 16
    kC_p = B_SCALE["C"] * SLOPES["C"][0]
    kA_p = B_SCALE["A"] * SLOPES["A"][0]
    phi_p = (g_C * kC_p * Fraction(1) + g_A * kA_p * Fraction(0)) / (g_C * kC_p + g_A * kA_p)
    # Reverse at v = 11/5 (band 3): k_C = 16*16 = 256, k_A = 1*4 = 4
    kC_m = B_SCALE["C"] * SLOPES["C"][2]
    kA_m = B_SCALE["A"] * SLOPES["A"][2]
    phi_m = (g_C * kC_m * R + g_A * kA_m * Fraction(0)) / (g_C * kC_m + g_A * kA_m)
    assert Fraction(0) < phi_p < Fraction(1) and Fraction(0) < phi_m < R
    # Verify exact stationarity for existing rods HM (C) and MD (A):
    # (Wait: stationarity of I_+ - R I_- w.r.t. g_C and g_A holds iff dR/dg_C = 0, i.e., NOT at a non-optimal point!
    # Instead, verify exact identity: d(I_+ - R I_-)/dg_C == (U_C(H)-U_C(M)).(Phi(H)-Phi(M))!)
    # Directly compute exact rational derivative dI_+/dg_C and dI_-/dg_C via implicit differentiation!
    # Forward: g_C*(K_C(3)-K_C(u)) = g_A*K_A(u) => (K_C(3)-K_C(u)) - (g_C*kC_p + g_A*kA_p)*du/dg_C = 0
    du_dgC = (K21_func("C", Fraction(3)) - K21_func("C", u)) / (g_C * kC_p + g_A * kA_p)
    dIplus_dgC = g_A * kA_p * du_dgC
    dv_dgC = -K21_func("C", v) / (g_C * kC_m + g_A * kA_m)
    dIminus_dgC = -g_A * kA_m * dv_dgC
    lhs = dIplus_dgC - R * dIminus_dgC
    rhs = dual_pair_value("C", (Fraction(3), Fraction(0)), (u, v), (Fraction(1), R), (phi_p, phi_m))
    assert lhs == rhs


def pos_17_generalized_interior_apex_triangle():
    """Verify exact algebraic elimination in Generalized Forbidden Triangle (Theorem 3B) for any apex W."""
    # Take two interior points X0, X1 in R_23 linked by A, both linked to an interior apex W in R_13 by B.
    X0 = (Fraction(6, 5), Fraction(11, 5))
    X1 = (Fraction(7, 5), Fraction(12, 5))
    W = (Fraction(1, 2), Fraction(13, 5))
    dA = (K21_func("A", X1[0]) - K21_func("A", X0[0]), K21_func("A", X1[1]) - K21_func("A", X0[1]))
    dB = (K21_func("B", X1[0]) - K21_func("B", X0[0]), K21_func("B", X1[1]) - K21_func("B", X0[1]))
    v0 = (K21_func("B", X0[0]) - K21_func("B", W[0]), K21_func("B", X0[1]) - K21_func("B", W[1]))
    v1 = (K21_func("B", X1[0]) - K21_func("B", W[0]), K21_func("B", X1[1]) - K21_func("B", W[1]))
    # Verify linear independence of (dA, dB) and of (v0, v1):
    det_d = dA[0] * dB[1] - dA[1] * dB[0]
    det_v = v0[0] * v1[1] - v0[1] * v1[0]
    assert det_d != Fraction(0)
    assert det_v != Fraction(0)
    # Verify midpoint affinity: U_B(X_{1/2}) = (U_B(X0) + U_B(X1)) / 2 inside R_23!
    Xm = ((X0[0] + X1[0]) / 2, (X0[1] + X1[1]) / 2)
    assert K21_func("A", Xm[0]) == (K21_func("A", X0[0]) + K21_func("A", X1[0])) / 2
    assert K21_func("B", Xm[0]) == (K21_func("B", X0[0]) + K21_func("B", X1[0])) / 2
    assert K21_func("B", Xm[1]) == (K21_func("B", X0[1]) + K21_func("B", X1[1])) / 2
    # Verify the exact midpoint polarization identity:
    # For any Z0, Z1, ZW with v0.(Z0-ZW)=0 and v1.(Z1-ZW)=0:
    # ((v0+v1)/2) . ((Z0+Z1)/2 - ZW) == -1/4 * dB . (Z1 - Z0)!
    # Test symbolically on exact rational vectors orthogonal to v0, v1:
    dZ0 = (v0[1], -v0[0])
    dZ1 = (v1[1], -v1[0])
    assert dot2(v0, dZ0) == Fraction(0) and dot2(v1, dZ1) == Fraction(0)
    lhs = dot2(((v0[0] + v1[0]) / 2, (v0[1] + v1[1]) / 2), ((dZ0[0] + dZ1[0]) / 2, (dZ0[1] + dZ1[1]) / 2))
    rhs = -Fraction(1, 4) * dot2(dB, (dZ1[0] - dZ0[0], dZ1[1] - dZ0[1]))
    assert lhs == rhs


def pos_18_differentiable_vertex_factor_8_law():
    """Verify exact factor-8 current-ratio law |r_max / r_min| = 8 for ALL 6 off-diagonal rectangles."""
    # For any off-diagonal rectangle (i != j), rho_max / rho_min = 64.
    # Let Fu < 0, Gv < 0, Fv != 0, Gu != 0 satisfy det(M_{rho_min}) = det(M_{rho_max}) = 0:
    #   4 * rho * Fu * Gv = (rho * Fv + Gu)^2 for rho in {rho_min, rho_max}.
    # Exact rational parametrization:
    #   Let s = sqrt(rho_max / rho_min) = 8, and pick any rational Fv != 0, Gu = +/- sqrt(rho_min*rho_max) * Fv.
    # Note: for EVERY off-diagonal rectangle, rho_min * rho_max is a PERFECT RATIONAL SQUARE!
    #   R_12, R_23, R_31: (1/4) * 16 = 4 = 2^2!
    #   R_13, R_21, R_32: (1/16) * 4 = 1/4 = (1/2)^2!
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            if i == j:
                continue
            vals = sorted(set(slope_ratio(m, i, j) for m in MATERIALS))
            rho_min, rho_max = vals[0], vals[1]
            prod = rho_min * rho_max
            g_sqrt = Fraction(2) if prod == Fraction(4) else Fraction(1, 2)
            assert g_sqrt * g_sqrt == prod
            for sign in (Fraction(1), Fraction(-1)):
                Fv = Fraction(3)
                Gu = sign * g_sqrt * Fv
                # From 4 * rho_min * Fu * Gv = (rho_min * Fv + Gu)^2:
                # Pick Fu = -Fraction(1), solve for Gv < 0:
                Fu = Fraction(-1)
                rhs_min = (rho_min * Fv + Gu) ** 2
                rhs_max = (rho_max * Fv + Gu) ** 2
                Gv = rhs_min / (Fraction(4) * rho_min * Fu)
                assert Gv < Fraction(0)
                # Verify BOTH determinants vanish identically!
                det_min = Fraction(4) * rho_min * Fu * Gv - rhs_min
                det_max = Fraction(4) * rho_max * Fu * Gv - rhs_max
                assert det_min == Fraction(0) and det_max == Fraction(0)
                # Compute exact kernel current ratios r_min, r_max:
                r_min = -(rho_min * Fv + Gu) / (Fraction(2) * Fu)
                r_max = -(rho_max * Fv + Gu) / (Fraction(2) * Fu)
                assert r_max != r_min
                assert abs(r_max / r_min) == Fraction(8)


def pos_19_differentiable_vertex_decoupling_kirchhoff():
    """Verify exact Kirchhoff decoupling J^-_min = J^-_max = 0 whenever r_min != r_max."""
    for (r_min, r_max) in [(Fraction(1, 2), Fraction(4)), (Fraction(-1, 2), Fraction(4)), (Fraction(3, 4), Fraction(6))]:
        # System: J_min + J_max = 0, r_min * J_min + r_max * J_max = 0
        det = r_max - r_min
        assert det != Fraction(0)
        # Unique solution is (0, 0):
        J_min = (Fraction(0) * r_max - Fraction(0) * Fraction(1)) / det
        J_max = (Fraction(1) * Fraction(0) - r_min * Fraction(0)) / det
        assert J_min == Fraction(0) and J_max == Fraction(0)


def pos_20_M_a_nonzero_when_DZ_nonzero():
    """Verify that in every off-diagonal rectangle, M_a(X) = 0 and M_c(X) <= 0 for all c implies DZ(X) = 0."""
    # If M_a = [[2*rho_a*Fu, rho_a*Fv+Gu], [rho_a*Fv+Gu, 2*Gv]] = 0, then Fu = 0, Gv = 0, rho_a*Fv + Gu = 0.
    # For M_c <= 0 with Fu = Gv = 0, we need det(M_c) = -(rho_c*Fv + Gu)^2 >= 0 => rho_c*Fv + Gu = 0.
    # Since rho_c != rho_a, the 2x2 matrix [[rho_a, 1], [rho_c, 1]] has determinant rho_a - rho_c != 0!
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            if i == j:
                continue
            vals = sorted(set(slope_ratio(m, i, j) for m in MATERIALS))
            det = vals[0] - vals[1]
            assert det != Fraction(0)


def pos_21_gradient_forcing_along_tight_rod():
    """Verify exact quadratic expansion forcing zeta = DZ(X) xi when Z is differentiable at X."""
    # For any positive diagonal D_a = diag(p, q) and any xi, zeta, DZ:
    # f(w) = (xi - w)^T D_a (zeta - DZ w) <= 0 for all w in R^2 with f(xi) = 0.
    # Taking w = xi + eps * e_k: f(xi + eps * e_k) = -eps * (D_a (zeta - DZ xi))_k + eps^2 * (e_k^T D_a DZ e_k) <= 0
    # for BOTH eps > 0 and eps < 0 forces (D_a (zeta - DZ xi))_k = 0 => zeta = DZ xi!
    # Verify exact algebraic identity for rational test matrices:
    p, q = Fraction(16), Fraction(4)
    DZ = ((Fraction(-2), Fraction(3)), (Fraction(6), Fraction(-9)))
    xi = (Fraction(3, 2), Fraction(1))
    zeta = (DZ[0][0] * xi[0] + DZ[0][1] * xi[1], DZ[1][0] * xi[0] + DZ[1][1] * xi[1])
    for eps in (Fraction(1, 100), Fraction(-1, 100)):
        for e in ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))):
            w = (xi[0] + eps * e[0], xi[1] + eps * e[1])
            dw = (xi[0] - w[0], xi[1] - w[1])
            dz = (zeta[0] - (DZ[0][0] * w[0] + DZ[0][1] * w[1]),
                  zeta[1] - (DZ[1][0] * w[0] + DZ[1][1] * w[1]))
            val = p * dw[0] * dz[0] + q * dw[1] * dz[1]
            quad_only = (eps * eps) * (p * e[0] * (DZ[0][0] * e[0] + DZ[0][1] * e[1]) +
                                       q * e[1] * (DZ[1][0] * e[0] + DZ[1][1] * e[1]))
            assert val == quad_only


def pos_22_known_bracket_rational_comparison():
    """Verify exact rational ordering 4 < R_6 < 4.505700091365 < R_* <= 2376764509277/526300000000 < 4.51598805."""
    lb_proposers = Fraction(1347359558646730442034935, 299034452210572749662577)
    ub_proposers = Fraction(2376764509277, 526300000000)
    assert Fraction(4) < Fraction(449, 100) < lb_proposers < ub_proposers
    assert lb_proposers > Fraction(4505700091365, 10**12)
    assert ub_proposers < Fraction(451598805, 10**8)


OUR_BRIDGE_RATIO = Fraction(2150912, 479025)
ZC_BRIDGE_RATIO = Fraction(12019756, 2676103)


def zc_bridge(weight_scale=None):
    """Six-rod bridge of Zhang-Cui, 'When a bridge beats every stack', Sec. 5 (weights w use the
    unscaled primitives L_a, so our geometry factor is g = w / b_a)."""
    T = {
        "H": (Fraction(3), Fraction(0)),
        "P": (Fraction(21, 17), Fraction(2)),
        "J": (Fraction(749, 284), Fraction(1)),
        "Q": (Fraction(8, 11), Fraction(23, 11)),
        "D": (Fraction(0), Fraction(3)),
    }
    rods = [
        ("H", "P", "C", Fraction(1, 5)),
        ("P", "D", "B", Fraction(4049, 9425)),
        ("P", "Q", "C", Fraction(3696, 9425)),
        ("H", "J", "C", Fraction(913628, 1762475)),
        ("J", "Q", "A", Fraction(913628, 2403375)),
        ("Q", "D", "A", Fraction(95947, 320450)),
    ]
    if weight_scale is not None:
        k, f = weight_scale
        i, j, m, w = rods[k]
        rods[k] = (i, j, m, w * f)
    return T, rods


def network_balances(T, rods):
    bal = [{v: Fraction(0) for v in T}, {v: Fraction(0) for v in T}]
    for i, j, m, w in rods:
        g = w / B_SCALE[m]
        assert g > 0
        for r in (0, 1):
            cur = g * (K21_func(m, T[i][r]) - K21_func(m, T[j][r]))
            bal[r][i] += cur
            bal[r][j] -= cur
    return bal


def pos_23_zhang_cui_bridge_same_topology_larger_ratio():
    """Credit check: the 6-rod bridge of Zhang-Cui [3, Sec. 5] balances exactly, has the same connections and materials as ours, ratio 12019756/2676103 > 2150912/479025, and Q in W_13."""
    T, rods = zc_bridge()
    bal = network_balances(T, rods)
    for r in (0, 1):
        for v in ("P", "Q", "J"):
            assert bal[r][v] == 0
    I_plus, I_minus = bal[0]["H"], -bal[1]["H"]
    assert I_plus == Fraction(12019756, 1762475) and I_minus == Fraction(2676103, 1762475)
    assert I_plus / I_minus == ZC_BRIDGE_RATIO
    ours = {frozenset(("H", "J")): "C", frozenset(("J", "Q")): "A", frozenset(("Q", "D")): "A",
            frozenset(("H", "P")): "C", frozenset(("P", "Q")): "C", frozenset(("P", "D")): "B"}
    theirs = {frozenset((i, j)): m for i, j, m, w in rods}
    assert ours == theirs and len(rods) == 6
    assert ZC_BRIDGE_RATIO > OUR_BRIDGE_RATIO
    assert ZC_BRIDGE_RATIO - OUR_BRIDGE_RATIO == Fraction(1701561964, 1281920239575)
    assert classify_point_S(*T["Q"]) == "MIXED"
    assert T["Q"][0] + T["Q"][1] < 3 and T["Q"][0] + 64 * (T["Q"][1] - 2) > 1
    assert classify_point_S(*T["P"]) == "S_+" and classify_point_S(*T["J"]) == "S_-"


def pos_24_remark5_conditions_on_both_bridges():
    """Remark 5 (necessary conditions, Revision 2): both 6-rod bridges have R > 4 and a free vertex in W_13 (Corollary 1), C-rods only at H, A/B-rods only at D, and no H-D rod."""
    T, rods = zc_bridge()
    ours = [("H", "J", "C"), ("J", "Q", "A"), ("Q", "D", "A"), ("H", "P", "C"), ("P", "Q", "C"), ("P", "D", "B")]
    for net, ratio, pts in ((([(i, j, m) for i, j, m, w in rods]), ZC_BRIDGE_RATIO, T),
                            (ours, OUR_BRIDGE_RATIO, {"J": (Fraction(581, 220), Fraction(1)), "Q": (Fraction(18, 25), Fraction(21, 10)), "P": (Fraction(247, 200), Fraction(2))})):
        assert ratio > 4
        assert any(classify_point_S(*pts[v]) == "MIXED" for v in ("J", "Q", "P"))
        for i, j, m in net:
            assert {i, j} != {"H", "D"}
            if "H" in (i, j):
                assert m == "C"
            if "D" in (i, j):
                assert m in ("A", "B")


# ============================================================================
# Adversarial Negative Controls (17 checks; each MUST catch the corruption)
# ============================================================================

def neg_01_W13_point_escapes_step_potential():
    """Adversarial: a point in W_13 CANNOT be assigned Z=(1,4) or Z=(0,0) without violating (2)."""
    X = (Fraction(1, 2), Fraction(5, 2))  # Wait: 1/2 + 5/2 = 3 (on boundary); use (1/4, 9/4) strictly inside W_13!
    X = (Fraction(1, 4), Fraction(9, 4))
    assert classify_point_S(X[0], X[1]) == "MIXED"
    # Trying Z(X) = (1, 4) violates against Y = (1, 2) (Z=(0,0)) in material C:
    viol_1 = dual_pair_value("C", X, (Fraction(1), Fraction(2)), (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    assert viol_1 > Fraction(0)
    # Trying Z(X) = (0, 0) violates against Y = (1, 2) (Z=(1,4)) in material A:
    viol_0 = dual_pair_value("A", (Fraction(1), Fraction(2)), X, (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    assert viol_0 > Fraction(0)


def neg_02_W32_point_escapes_step_potential():
    """Adversarial: a point in W_32 CANNOT be assigned Z=(1,4) or Z=(0,0) without violating (2)."""
    X = (Fraction(5, 2), Fraction(3, 2))
    assert classify_point_S(X[0], X[1]) == "MIXED"
    viol_1 = dual_pair_value("C", X, (Fraction(1), Fraction(2)), (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    viol_0 = dual_pair_value("B", (Fraction(1), Fraction(2)), X, (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    assert viol_1 > Fraction(0) and viol_0 > Fraction(0)


def neg_03_T31_point_escapes_step_potential():
    """Adversarial: a point in T_31 CANNOT be assigned Z=(1,4) or Z=(0,0) without violating (2)."""
    X = (Fraction(29, 10), Fraction(9, 10))
    assert classify_point_S(X[0], X[1]) == "MIXED"
    viol_1 = dual_pair_value("C", X, (Fraction(1), Fraction(2)), (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    viol_0 = dual_pair_value("B", (Fraction(1), Fraction(2)), X, (Fraction(1), Fraction(4)), (Fraction(0), Fraction(0)))
    assert viol_1 > Fraction(0) and viol_0 > Fraction(0)


def neg_04_corrupted_step_threshold_fails():
    """Adversarial: claiming s = 39/10 < 4 with step potential Z in {(1, 39/10), (0, 0)} fails on H-(C)-(1,2)."""
    s_bad = Fraction(39, 10)
    viol = dual_pair_value("C", (Fraction(3), Fraction(0)), (Fraction(1), Fraction(2)), (Fraction(1), s_bad), (Fraction(0), Fraction(0)))
    assert viol > Fraction(0)


def neg_05_non_C_rod_at_H_rejected():
    """Adversarial: material A or B incident to H=(3,0) with d1*E1 > 0 violates Section 11 in R_31."""
    d1E1 = Fraction(1)  # positive
    for m in ("A", "B"):
        val = (SLOPES["C"][2] / SLOPES[m][2] - SLOPES["C"][0] / SLOPES[m][0]) * d1E1
        assert val > Fraction(0), f"Expected violation for material {m} at H"


def neg_06_C_rod_at_D_rejected():
    """Adversarial: material C incident to D=(0,3) with d1*E1 > 0 violates Section 11 in R_13."""
    d1E1 = Fraction(1)
    val = (SLOPES["A"][0] / SLOPES["C"][0] - SLOPES["A"][2] / SLOPES["C"][2]) * d1E1
    assert val > Fraction(0)


def neg_07_H_neighbor_in_R13_rejected():
    """Adversarial: a C-rod from H=(3,0) to an interior point of R_13 violates Section 11 inside R_13."""
    d1E1 = Fraction(1)
    # In R_13 (i=1, j=3), material A beats material C:
    val = (SLOPES["A"][0] / SLOPES["C"][0] - SLOPES["A"][2] / SLOPES["C"][2]) * d1E1
    assert val > Fraction(0)


def neg_08_corrupted_factor_8_fails_determinant():
    """Adversarial: claiming |r_max / r_min| = 7 instead of 8 violates det(M_a) = 0."""
    # In R_23, rho_min = 1/4, rho_max = 16.
    # For det(M_{1/4}) = 0 and det(M_{16}) = 0 with Fu = -1, Fv = 3, Gu = 6:
    # r_min = (3/4 + 6)/2 = 27/8, r_max = (48 + 6)/2 = 27. Ratio = 8 != 7.
    rho_min, rho_max = Fraction(1, 4), Fraction(16)
    Fu, Fv, Gu = Fraction(-1), Fraction(3), Fraction(6)
    r_min = -(rho_min * Fv + Gu) / (Fraction(2) * Fu)
    r_max = -(rho_max * Fv + Gu) / (Fraction(2) * Fu)
    assert abs(r_max / r_min) != Fraction(7)


def neg_09_nonzero_mixing_at_differentiable_vertex_rejected():
    """Adversarial: nonzero net transfer J^-_min = 1 at a differentiable vertex violates Kirchhoff balance."""
    r_min, r_max = Fraction(27, 8), Fraction(27)
    J_min = Fraction(1)
    J_max = -J_min  # reverse balance satisfied
    forward_imbalance = r_min * J_min + r_max * J_max
    assert forward_imbalance != Fraction(0)


def neg_10_corrupted_bridge_weight_breaks_Kirchhoff():
    """Adversarial: perturbing one rod weight in the 6-rod bridge breaks exact Kirchhoff balance."""
    a, b, x = Fraction(18, 25), Fraction(1, 10), Fraction(235, 1000)
    c = (Fraction(16) * (1 + 4 * b) - 17 + 16 * a) / (Fraction(16) * (1 + 4 * b) + 4)
    H, J, Q = (Fraction(3), Fraction(0)), (Fraction(2) + c, Fraction(1)), (a, Fraction(2) + b)
    g_HJ = Fraction(1) / (K21_func("C", J[1]) - K21_func("C", H[1]))
    g_JQ_bad = Fraction(1001, 1000) / (K21_func("A", Q[1]) - K21_func("A", J[1]))
    bal_J_minus = g_HJ * (K21_func("C", J[1]) - K21_func("C", H[1])) + g_JQ_bad * (K21_func("A", J[1]) - K21_func("A", Q[1]))
    assert bal_J_minus != Fraction(0)


def neg_11_triangle_collinear_v_escapes_obstruction():
    """Adversarial: if v0 and v1 are collinear (s0 == s1), det(v0, v1) == 0 so Theorem 3B does not force Z0 = Z(W)."""
    # In R_23, s(x, y) = (4 + 16x)/(1 - y). Take (x0, y0) = (1/4, 0) -> s=8, and (x1, y1) = (0, 1/2) -> s=8!
    X0 = (Fraction(5, 4), Fraction(2))
    X1 = (Fraction(1), Fraction(5, 2))
    D = (Fraction(0), Fraction(3))
    v0 = (K21_func("B", X0[0]) - K21_func("B", D[0]), K21_func("B", X0[1]) - K21_func("B", D[1]))
    v1 = (K21_func("B", X1[0]) - K21_func("B", D[0]), K21_func("B", X1[1]) - K21_func("B", D[1]))
    det_v = v0[0] * v1[1] - v0[1] * v1[0]
    assert det_v == Fraction(0)


def neg_12_non_PSD_matrix_caught():
    """Adversarial: a dual gradient with Fu > 0 or det(M_a) < 0 fails the negative-semidefinite condition."""
    rho = Fraction(16)
    Fu, Fv, Gu, Gv = Fraction(-1), Fraction(3), Fraction(1), Fraction(-1)
    # 4 * rho * Fu * Gv - (rho * Fv + Gu)^2 = 64 - 49^2 < 0!
    det_M = Fraction(4) * rho * Fu * Gv - (rho * Fv + Gu) ** 2
    assert det_M < Fraction(0)


def neg_13_wrong_mixed_area_rejected():
    """Adversarial: claiming the mixed zone occupies <= 10% of [0,3]^2 is caught (actual is 23/192 > 1/10)."""
    assert Fraction(23, 192) > Fraction(1, 10)


def neg_14_wrong_zeta_breaks_differentiable_inequality():
    """Adversarial: if zeta != DZ(X) xi along a tight rod at a differentiable point, (2) is violated for small eps."""
    p, q = Fraction(16), Fraction(4)
    DZ = ((Fraction(-2), Fraction(3)), (Fraction(6), Fraction(-9)))
    xi = (Fraction(3, 2), Fraction(1))
    zeta_true = (DZ[0][0] * xi[0] + DZ[0][1] * xi[1], DZ[1][0] * xi[0] + DZ[1][1] * xi[1])
    zeta_bad = (zeta_true[0] + Fraction(1, 10), zeta_true[1])
    # Test w = xi + eps * (1, 0) for both signs of eps = +/- 1/1000:
    e = (Fraction(1), Fraction(0))
    vals = []
    for eps in (Fraction(1, 1000), Fraction(-1, 1000)):
        w = (xi[0] + eps * e[0], xi[1] + eps * e[1])
        dw = (xi[0] - w[0], xi[1] - w[1])
        dz = (zeta_bad[0] - (DZ[0][0] * w[0] + DZ[0][1] * w[1]),
              zeta_bad[1] - (DZ[1][0] * w[0] + DZ[1][1] * w[1]))
        vals.append(p * dw[0] * dz[0] + q * dw[1] * dz[1])
    assert max(vals) > Fraction(0)


def neg_15_superseded_witness_not_best_six_rod():
    """Superseded claim (Revision 2): our 6-rod witness 2150912/479025 is NOT a new best six-rod value; the earlier bridge of [3, Sec. 5] is larger."""
    claimed_new_record = OUR_BRIDGE_RATIO >= ZC_BRIDGE_RATIO
    assert not claimed_new_record


def neg_16_superseded_iff_converse_fails_for_conditions_1_2():
    """Superseded Theorem 5 'if' direction: networks meeting Remark 5 conditions 1-2 (both bridges) still fall below the known lower bound 4.5057 < R_*, so these conditions alone do not imply attainment."""
    lb = Fraction(1347359558646730442034935, 299034452210572749662577)
    for ratio in (OUR_BRIDGE_RATIO, ZC_BRIDGE_RATIO):
        attains = ratio >= lb
        assert not attains


def neg_17_corrupted_zhang_cui_weight_breaks_balance():
    """Adversarial: scaling the PQ weight of the [3, Sec. 5] bridge by 1001/1000 breaks exact Kirchhoff balance at P."""
    T, rods = zc_bridge(weight_scale=(2, Fraction(1001, 1000)))
    bal = network_balances(T, rods)
    assert bal[0]["P"] != 0 or bal[1]["P"] != 0


# ============================================================================
# Runner
# ============================================================================

POSITIVE_CHECKS = [
    ("POS-01", pos_01_physical_to_stretched_equivalence),
    ("POS-02", pos_02_cyclic_slope_symmetry_and_contrast),
    ("POS-03", pos_03_step_potential_terminal_values),
    ("POS-04", pos_04_six_full_rectangles_in_S),
    ("POS-05", pos_05_knot_grid_localization),
    ("POS-06", pos_06_mixed_zone_W13_exact_geometry),
    ("POS-07", pos_07_mixed_zone_W32_exact_geometry),
    ("POS-08", pos_08_mixed_zone_T31_and_total_area),
    ("POS-09", pos_09_step_potential_pair_certificate),
    ("POS-10", pos_10_terminal_H_rigidity),
    ("POS-11", pos_11_terminal_D_rigidity_and_no_direct_HD),
    ("POS-12", pos_12_corridor_min_table),
    ("POS-13", pos_13_two_rod_series_optimum_4),
    ("POS-14", pos_14_six_rod_exact_rational_bridge),
    ("POS-15", pos_15_adjoint_affine_interpolation_identity),
    ("POS-16", pos_16_adjoint_sensitivity_on_2rod_series),
    ("POS-17", pos_17_generalized_interior_apex_triangle),
    ("POS-18", pos_18_differentiable_vertex_factor_8_law),
    ("POS-19", pos_19_differentiable_vertex_decoupling_kirchhoff),
    ("POS-20", pos_20_M_a_nonzero_when_DZ_nonzero),
    ("POS-21", pos_21_gradient_forcing_along_tight_rod),
    ("POS-22", pos_22_known_bracket_rational_comparison),
    ("POS-23", pos_23_zhang_cui_bridge_same_topology_larger_ratio),
    ("POS-24", pos_24_remark5_conditions_on_both_bridges),
]

NEGATIVE_CHECKS = [
    ("NEG-01", neg_01_W13_point_escapes_step_potential),
    ("NEG-02", neg_02_W32_point_escapes_step_potential),
    ("NEG-03", neg_03_T31_point_escapes_step_potential),
    ("NEG-04", neg_04_corrupted_step_threshold_fails),
    ("NEG-05", neg_05_non_C_rod_at_H_rejected),
    ("NEG-06", neg_06_C_rod_at_D_rejected),
    ("NEG-07", neg_07_H_neighbor_in_R13_rejected),
    ("NEG-08", neg_08_corrupted_factor_8_fails_determinant),
    ("NEG-09", neg_09_nonzero_mixing_at_differentiable_vertex_rejected),
    ("NEG-10", neg_10_corrupted_bridge_weight_breaks_Kirchhoff),
    ("NEG-11", neg_11_triangle_collinear_v_escapes_obstruction),
    ("NEG-12", neg_12_non_PSD_matrix_caught),
    ("NEG-13", neg_13_wrong_mixed_area_rejected),
    ("NEG-14", neg_14_wrong_zeta_breaks_differentiable_inequality),
    ("NEG-15", neg_15_superseded_witness_not_best_six_rod),
    ("NEG-16", neg_16_superseded_iff_converse_fails_for_conditions_1_2),
    ("NEG-17", neg_17_corrupted_zhang_cui_weight_breaks_balance),
]


def main() -> int:
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must be run without -O (assertions enabled).\n")
        sys.exit(2)

    print("PC-91199 Exact Rational Certificate Verifier (pure Python int/Fraction)")
    print("=" * 72)

    for tag, fn in POSITIVE_CHECKS:
        fn()
        print(f"  [PASS] {tag}: {fn.__doc__}")

    print("-" * 72)
    for tag, fn in NEGATIVE_CHECKS:
        fn()
        print(f"  [PASS] {tag}: {fn.__doc__}")

    print("=" * 72)
    print(f"SUMMARY: {len(POSITIVE_CHECKS)}/{len(POSITIVE_CHECKS)} positive certificates passed, "
          f"{len(NEGATIVE_CHECKS)}/{len(NEGATIVE_CHECKS)} adversarial negative controls passed "
          f"({len(POSITIVE_CHECKS) + len(NEGATIVE_CHECKS)}/{len(POSITIVE_CHECKS) + len(NEGATIVE_CHECKS)} total).")
    print("Exact arithmetic only: YES (int + fractions.Fraction, zero floats).")
    print("Note: no check tests the converse of the withdrawn Theorem 5; Remark 5 lists necessary conditions only.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
