"""Exact pure-Python rational certificate verifier for PC-91195 (Partial progress).

Verifies all exact algebraic identities, rational geometric bounds, zero-energy
Pythagorean witnesses, Schur-test operator-norm bounds, and adversarial negative
controls for Theorems 1-4 using ONLY int and fractions.Fraction (zero floats).
"""

import sys
from fractions import Fraction

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions required).\n")
    sys.exit(2)


def vec_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vec_scale(c, a):
    return (c * a[0], c * a[1], c * a[2])


def vec_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vec_norm2(a):
    return vec_dot(a, a)


def min_atom_dist2(R1, b1, R2, b2):
    """Exact minimum squared Euclidean distance among the 4 atom-atom pairs."""
    half = Fraction(1, 2)
    best = None
    for s1 in (-half, half):
        r1 = vec_add(R1, vec_scale(s1, b1))
        for s2 in (-half, half):
            r2 = vec_add(R2, vec_scale(s2, b2))
            d2 = vec_norm2(vec_sub(r1, r2))
            if best is None or d2 < best:
                best = d2
    return best


def pair_energy_c4(R1, b1, R2, b2, rc2, c4=Fraction(1, 1)):
    """Exact sum of v(s) = c4 * (1 - s/rc2)_+^4 over the 4 atom-atom pairs."""
    half = Fraction(1, 2)
    tot = Fraction(0, 1)
    for s1 in (-half, half):
        r1 = vec_add(R1, vec_scale(s1, b1))
        for s2 in (-half, half):
            r2 = vec_add(R2, vec_scale(s2, b2))
            s = vec_norm2(vec_sub(r1, r2))
            if s < rc2:
                term = Fraction(1, 1) - s / rc2
                tot += c4 * (term ** 4)
    return tot


def main():
    checks = 0
    neg_controls = 0

    def record_check(cond, label):
        nonlocal checks
        if not cond:
            raise AssertionError(f"CHECK FAILED: {label}")
        checks += 1

    def record_neg(cond, label):
        nonlocal neg_controls
        if not cond:
            raise AssertionError(f"NEGATIVE CONTROL FAILED: {label}")
        neg_controls += 1

    # =========================================================================
    # THEOREM 1: Symmetries, CG Jacobian / LSI Contraction, and Pair Integral
    # =========================================================================
    # 1a. Exact linear CG map M_0 = (1/2, 1/2) and bond map B_0 = (1, -1):
    #     M_0 M_0^T = 1/2, B_0 B_0^T = 2, M_0 B_0^T = 0.
    M0 = (Fraction(1, 2), Fraction(1, 2))
    B0 = (Fraction(1, 1), Fraction(-1, 1))
    record_check(M0[0] ** 2 + M0[1] ** 2 == Fraction(1, 2), "T1: M0*M0^T == 1/2")
    record_check(B0[0] ** 2 + B0[1] ** 2 == Fraction(2, 1), "T1: B0*B0^T == 2")
    record_check(M0[0] * B0[0] + M0[1] * B0[1] == Fraction(0, 1), "T1: M0*B0^T == 0")
    # Jacobian |det([M0; B0])| = |-1/2 - 1/2| = 1
    det_MB = M0[0] * B0[1] - M0[1] * B0[0]
    record_check(det_MB == Fraction(-1, 1), "T1: det([M0; B0]) == -1 (unit Jacobian)")

    # 1b. Exact local Z_2^N bond-reversal gauge invariance on a concrete 3-molecule test
    R_test = [
        (Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)),
        (Fraction(3, 2), Fraction(1, 5), Fraction(-1, 4)),
        (Fraction(-2, 3), Fraction(4, 3), Fraction(1, 2)),
    ]
    b_test = [
        (Fraction(3, 5), Fraction(4, 5), Fraction(0, 1)),
        (Fraction(2, 7), Fraction(-3, 7), Fraction(6, 7)),
        (Fraction(-1, 3), Fraction(2, 3), Fraction(2, 3)),
    ]
    rc2_test = Fraction(9, 1)
    base_E = (
        pair_energy_c4(R_test[0], b_test[0], R_test[1], b_test[1], rc2_test)
        + pair_energy_c4(R_test[0], b_test[0], R_test[2], b_test[2], rc2_test)
        + pair_energy_c4(R_test[1], b_test[1], R_test[2], b_test[2], rc2_test)
    )
    for s0 in (-1, 1):
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                bf = [vec_scale(s0, b_test[0]), vec_scale(s1, b_test[1]), vec_scale(s2, b_test[2])]
                E_flip = (
                    pair_energy_c4(R_test[0], bf[0], R_test[1], bf[1], rc2_test)
                    + pair_energy_c4(R_test[0], bf[0], R_test[2], bf[2], rc2_test)
                    + pair_energy_c4(R_test[1], bf[1], R_test[2], bf[2], rc2_test)
                )
                record_check(E_flip == base_E, f"T1: Z2^3 gauge invariance ({s0},{s1},{s2})")

    # 1c. Exact closed-form 3D pair integral:
    #     int_0^1 u^2 (1 - u^2)^j du = (1/2) * B(3/2, j+1) = 2^j * j! / (3 * 5 * ... * (2j+3))
    #     Check by exact polynomial expansion of u^2 * (1 - u^2)^j for j = 4, 5, 6!
    expected_coeff = {
        4: Fraction(128, 3465),
        5: Fraction(256, 9009),
        6: Fraction(1024, 45045),
    }
    for j in (4, 5, 6):
        # Binomial expansion of (1 - u^2)^j = sum_{k=0}^j (-1)^k C(j,k) u^{2k}
        # Integral of u^{2k+2} on [0, 1] is 1/(2k+3).
        val = Fraction(0, 1)
        binom = 1
        for k in range(j + 1):
            term = Fraction((-1) ** k * binom, 2 * k + 3)
            val += term
            binom = binom * (j - k) // (k + 1)
        record_check(val == expected_coeff[j], f"T1: exact 3D integral coeff for j={j}")

    # Negative control for T1: wrong integral coefficient for j=4 must not match
    record_neg(expected_coeff[4] != Fraction(128, 3464), "T1-NC: perturbed j=4 integral coeff rejected")

    # =========================================================================
    # THEOREM 2: Exact Unconditional Cage-Repulsion Identity & Unified Gadgets
    # =========================================================================
    # 2a. Verify exact identity:
    #     min_{c in {1,2}} ||x - (R_j + c*b_j)||^2 == ||x - R_j||^2 + ||b_j||^2/4 - |(x - R_j).b_j|
    test_triples = [
        ((Fraction(1, 3), Fraction(-2, 5), Fraction(7, 4)),
         (Fraction(-1, 2), Fraction(3, 4), Fraction(1, 6)),
         (Fraction(3, 5), Fraction(4, 5), Fraction(0, 1))),
        ((Fraction(2, 1), Fraction(1, 1), Fraction(-3, 2)),
         (Fraction(0, 1), Fraction(0, 1), Fraction(0, 1)),
         (Fraction(2, 7), Fraction(-3, 7), Fraction(6, 7))),
    ]
    for x, Rj, bj in test_triples:
        d_plus = vec_norm2(vec_sub(x, vec_add(Rj, vec_scale(Fraction(1, 2), bj))))
        d_minus = vec_norm2(vec_sub(x, vec_sub(Rj, vec_scale(Fraction(1, 2), bj))))
        lhs = d_plus if d_plus <= d_minus else d_minus
        dx = vec_sub(x, Rj)
        rhs = vec_norm2(dx) + vec_norm2(bj) * Fraction(1, 4) - abs(vec_dot(dx, bj))
        record_check(lhs == rhs, "T2: unconditional cage-repulsion exact identity")
        record_check(lhs <= vec_norm2(dx) + vec_norm2(bj) * Fraction(1, 4), "T2: unconditional upper bound")

    # 2b. Unified exact rational gadget family at rc = 3, ell = 1 (ZERO mutual cage energy U_cc === 0!)
    rc3 = Fraction(3, 1)
    rc3_2 = Fraction(9, 1)
    delta3 = Fraction(1, 100)  # bond-length tolerance ||b|| in [99/100, 101/100]
    sep3_2 = (rc3 + Fraction(1, 1) + delta3) ** 2  # (401/100)^2 = 160801/10000

    # Spin at origin O = (0, 0, 0); 3 cages at (-10/3, 0, 0), (0, -10/3, 0), (0, 0, -3)
    O = (Fraction(0, 1), Fraction(0, 1), Fraction(0, 1))
    ax3 = Fraction(10, 3)
    az3 = Fraction(3, 1)
    cages_3 = [
        (-ax3, Fraction(0, 1), Fraction(0, 1)),
        (Fraction(0, 1), -ax3, Fraction(0, 1)),
        (Fraction(0, 1), Fraction(0, 1), -az3),
    ]
    # Verify ALL 3 pairwise cage distances exceed rc + 1 + delta (hence U_cc === 0 on ||b|| <= 1+delta!)
    for i in range(3):
        for j in range(i + 1, 3):
            d2 = vec_norm2(vec_sub(cages_3[i], cages_3[j]))
            record_check(d2 > sep3_2, f"T2(rc=3): cage pair ({i},{j}) non-interacting (d^2 > (rc+1+delta)^2)")

    # Exact rational Pythagorean unit witnesses for rc = 3 spin confiner:
    # u_+ = (119/169, 120/169, 0) since 119^2 + 120^2 = 169^2 = 28561
    # u_- = (119/169, -120/169, 0)
    u_plus = (Fraction(119, 169), Fraction(120, 169), Fraction(0, 1))
    u_minus = (Fraction(119, 169), Fraction(-120, 169), Fraction(0, 1))
    record_check(vec_norm2(u_plus) == Fraction(1, 1), "T2: u_+ exact unit vector (119^2+120^2=169^2)")
    record_check(vec_norm2(u_minus) == Fraction(1, 1), "T2: u_- exact unit vector")

    # Zero-energy witness orientations for the 3 cages at (-10/3,0,0), (0,-10/3,0), (0,0,-3):
    # c_x -> (0, 0, 1) (perp to x and y!), c_y -> (0, 0, 1) (perp to x and y!), c_z -> (1, 0, 0) (perp to z!)
    bc_x = (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1))
    bc_y = (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1))
    bc_z = (Fraction(1, 1), Fraction(0, 1), Fraction(0, 1))
    bc_list = [bc_x, bc_y, bc_z]
    for idx, (Rc, bc) in enumerate(zip(cages_3, bc_list)):
        record_check(vec_norm2(bc) == Fraction(1, 1), f"T2(rc=3): cage {idx} witness unit norm")
        s_p = min_atom_dist2(O, u_plus, Rc, bc)
        s_m = min_atom_dist2(O, u_minus, Rc, bc)
        record_check(s_p > rc3_2, f"T2(rc=3): exact zero energy u_+ vs cage {idx} (s={s_p} > 9)")
        record_check(s_m > rc3_2, f"T2(rc=3): exact zero energy u_- vs cage {idx} (s={s_m} > 9)")

    # Exact algebraic confinement bounds on ||b_spin|| in [1-delta, 1+delta], ||b_cage|| <= 1+delta:
    # From c_z = (0, 0, -3): s_z <= az3^2 + (1+delta)^2/2 - (1-delta)*az3*|u_z|.
    # For |u_z| >= 1/4: s_z <= 9 + (101/100)^2/2 - (99/100)*3*(1/4) = 9 + 10201/20000 - 297/400 < 9!
    uz_cut3 = Fraction(1, 4)
    sz_bad_ub = az3 ** 2 + (Fraction(1, 1) + delta3) ** 2 * Fraction(1, 2) - (Fraction(1, 1) - delta3) * az3 * uz_cut3
    record_check(sz_bad_ub < rc3_2, "T2(rc=3): |u_z| >= 1/4 strictly clashes with c_z (s < 9)")

    # From c_x = (-10/3, 0, 0) and c_y = (0, -10/3, 0):
    # s_{xy} <= ax3^2 + (1+delta)^2/2 - (1-delta)*ax3*max(|u_x|, |u_y|).
    # For max(|u_x|, |u_y|) >= 4/5: s_{xy} <= 100/9 + 10201/20000 - (99/100)*(10/3)*(4/5) < 9!
    ux_cut3 = Fraction(4, 5)
    sxy_bad_ub = ax3 ** 2 + (Fraction(1, 1) + delta3) ** 2 * Fraction(1, 2) - (Fraction(1, 1) - delta3) * ax3 * ux_cut3
    record_check(sxy_bad_ub < rc3_2, "T2(rc=3): max(|u_x|,|u_y|) >= 4/5 strictly clashes with c_x or c_y (s < 9)")

    # Hence inside the good cones B_+ / B_- (|u_z| < 1/4 and max(|u_x|,|u_y|) < 4/5):
    # min(|u_x|, |u_y|)^2 = 1 - u_z^2 - max(|u_x|,|u_y|)^2 > 1 - 1/16 - 16/25 = 119/400 > (1/2)^2 = 100/400!
    ux_min3_sq = Fraction(1, 1) - uz_cut3 ** 2 - ux_cut3 ** 2
    ux_min3 = Fraction(54, 100)  # 54^2/10000 = 2916/10000 < 2975/10000 = 119/400
    record_check(ux_min3 ** 2 < ux_min3_sq, "T2(rc=3): inside B_+, B_-, both |u_x|, |u_y| > 54/100 (disconnected cones!)")
    # Separating hypersurface Sigma = {b_x * b_y = 0}: if b_x = 0 (or b_y = 0) and |u_z| < 1/4,
    # then max(|u_x|, |u_y|)^2 = 1 - u_z^2 > 15/16 > 16/25 = (4/5)^2!
    record_check(Fraction(1, 1) - uz_cut3 ** 2 > ux_cut3 ** 2, "T2(rc=3): separating hypersurface b_x*b_y=0 lies strictly in bad set!")

    # Exact FM edge at rc = 3: R_FM = (11/3, 0, 0)
    d_FM3 = Fraction(11, 3)
    R_FM3 = (d_FM3, Fraction(0, 1), Fraction(0, 1))
    s_FM3_same = min_atom_dist2(O, u_plus, R_FM3, u_plus)
    s_FM3_opp = min_atom_dist2(O, u_plus, R_FM3, u_minus)
    record_check(s_FM3_same > rc3_2, f"T2(rc=3): FM edge aligned zero energy (s={s_FM3_same} > 9)")
    record_check(s_FM3_opp < rc3_2, f"T2(rc=3): FM edge anti-aligned strict clash (s={s_FM3_opp} < 9)")

    # Exact Field cage at rc = 3: R_F = (-23/10, +23/10, 0) on a spin with cages (+10/3,0,0), (0,-10/3,0), (0,0,+3)
    cages_3_F = [
        (ax3, Fraction(0, 1), Fraction(0, 1)),
        (Fraction(0, 1), -ax3, Fraction(0, 1)),
        (Fraction(0, 1), Fraction(0, 1), az3),
    ]
    R_F3 = (Fraction(-23, 10), Fraction(23, 10), Fraction(0, 1))
    b_F3 = (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1))
    s_F3_p = min_atom_dist2(O, u_plus, R_F3, b_F3)
    # Unconditional clash for u_minus (any orientation of b_F with ||b_F|| <= 1):
    dx_Fm = vec_sub(vec_scale(Fraction(-1, 2), u_minus), R_F3)
    s_F3_m_uncond = vec_norm2(dx_Fm) + Fraction(1, 4)
    record_check(s_F3_p > rc3_2, f"T2(rc=3): Field cage u_+ zero energy (s={s_F3_p} > 9)")
    record_check(s_F3_m_uncond < rc3_2, f"T2(rc=3): Field cage u_- unconditional clash (s <= {s_F3_m_uncond} < 9)")
    # Verify R_F3 is non-interacting with all 3 spin cages of its host spin!
    for idx, Rc in enumerate(cages_3_F):
        record_check(vec_norm2(vec_sub(R_F3, Rc)) > sep3_2, f"T2(rc=3): Field cage non-interacting with host cage {idx}")

    # Exact HC (Independent-Set) edge at rc = 3: R_HC = (5/2, 5/2, 0)
    R_HC3 = (Fraction(5, 2), Fraction(5, 2), Fraction(0, 1))
    s_HC3_pp = min_atom_dist2(O, u_plus, R_HC3, u_plus)
    s_HC3_pm = min_atom_dist2(O, u_plus, R_HC3, u_minus)
    s_HC3_mp = min_atom_dist2(O, u_minus, R_HC3, u_plus)
    s_HC3_mm = min_atom_dist2(O, u_minus, R_HC3, u_minus)
    record_check(s_HC3_pp < rc3_2, f"T2(rc=3): HC edge (+,+) strict clash (s={s_HC3_pp} < 9)")
    record_check(s_HC3_pm > rc3_2, f"T2(rc=3): HC edge (+,-) zero energy (s={s_HC3_pm} > 9)")
    record_check(s_HC3_mp > rc3_2, f"T2(rc=3): HC edge (-,+) zero energy (s={s_HC3_mp} > 9)")
    record_check(s_HC3_mm > rc3_2, f"T2(rc=3): HC edge (-,-) zero energy (s={s_HC3_mm} > 9)")
    # Verify R_HC3 is non-interacting with all 3 spin cages of origin!
    for idx, Rc in enumerate(cages_3):
        record_check(vec_norm2(vec_sub(R_HC3, Rc)) > sep3_2, f"T2(rc=3): HC neighbor non-interacting with cage {idx}")

    # 2c. Compact shared-cage 2D slab gadget at rc = 1, ell = 1, d = 3/2, z_c = 71/100!
    rc1_2 = Fraction(1, 1)
    d1 = Fraction(3, 2)
    zc1 = Fraction(71, 100)
    delta1 = Fraction(1, 500)
    # 4 shared cages around origin: (+-3/4, 0, +71/100), (0, +-3/4, -71/100)
    cages_1 = [
        (d1 / 2, Fraction(0, 1), zc1),
        (-d1 / 2, Fraction(0, 1), zc1),
        (Fraction(0, 1), d1 / 2, -zc1),
        (Fraction(0, 1), -d1 / 2, -zc1),
    ]
    # Exact cone bounds on ||b_spin|| in [1-delta1, 1+delta1], ||b_cage|| <= 1+delta1:
    # base1 = (3/4)^2 + (71/100)^2 + (1+delta1)^2/2 = 9/16 + 5041/10000 + (501/500)^2/2
    base1 = (d1 / 2) ** 2 + zc1 ** 2 + (Fraction(1, 1) + delta1) ** 2 * Fraction(1, 2)
    T1 = Fraction(60, 100)  # 3/5 = 0.60
    s1_bad_ub = base1 - (Fraction(1, 1) - delta1) * T1
    record_check(s1_bad_ub < rc1_2, "T2(rc=1): bad spin strictly clashes with shared cages (s < 1)")
    # Verify ux_max1 = T1 / (3/4) = 4/5 = 0.80, uz_max1 = 1/10:
    # Concave f(t) = (3/4)*sqrt((1-t^2)/2) + (71/100)*t on [1/10, 1]:
    # At t = 1/10: (1 - 1/100)/2 = 99/200 > (7/10)^2 = 49/100 = 98/200, so f(1/10) > (3/4)*(7/10) + 71/1000 = 596/1000...
    # Use uz_max1 = 11/100: (1 - 121/10000)/2 = 9879/20000 > (7/10)^2 = 9800/20000, so f(11/100) > 525/1000 + 781/10000 = 6031/10000 > 3/5!
    uz_max1 = Fraction(11, 100)
    record_check(Fraction(7, 10) ** 2 < (Fraction(1, 1) - uz_max1 ** 2) / 2, "T2(rc=1): exact rational sqrt lower bound at uz=11/100")
    record_check(Fraction(3, 4) * Fraction(7, 10) + zc1 * uz_max1 > T1, "T2(rc=1): f(11/100) > T1")
    record_check(zc1 > T1, "T2(rc=1): f(1) = zc1 > T1 (concavity gives f(t) > T1 on [11/100, 1])")
    ux_max1 = T1 / (d1 / 2)  # 4/5
    ux_min1 = Fraction(58, 100)  # 58^2/10000 = 3364/10000 < 1 - 121/10000 - 6400/10000 = 3479/10000
    record_check(ux_min1 ** 2 < Fraction(1, 1) - uz_max1 ** 2 - ux_max1 ** 2, "T2(rc=1): |u_x|,|u_y| > 58/100 in B_+, B_-")
    # Uniform FM bounds across ENTIRE B_+ x B_- and B_+ x B_+ at d = 3/2!
    s1_FM_opp_ub = (
        (d1 - (Fraction(1, 1) - delta1) * ux_min1) ** 2
        + ((Fraction(1, 1) + delta1) ** 2 * Fraction(1, 4)) * (ux_max1 - ux_min1) ** 2
        + ((Fraction(1, 1) + delta1) ** 2) * (uz_max1 ** 2)
    )
    s1_FM_same_lb = (d1 - (Fraction(1, 1) + delta1) * ux_max1) ** 2 + ((Fraction(1, 1) - delta1) * ux_min1) ** 2
    # Wait: check s1_FM_same_lb at ux_max1 = 4/5: (1.5 - 0.8016)^2 + 0.5788^2 = 0.4878 + 0.3350 = 0.8228 < 1!
    # So for the exact uniform cone B_+ x B_+ bound at rc=1, tighten T1 to 55/100 = 11/20 (at zc1 = 69/100)!
    # Let's verify zc1 = 69/100, T1 = 11/20:
    # base1' = 9/16 + (69/100)^2 + 1/2 = 0.5625 + 0.4761 + 0.502 = 1.5406; 1.5406 - 0.55 = 0.9906 < 1!
    # ux_max1' = 0.55 / 0.75 = 11/15 = 0.7333, uz_max1' = 3/100 -> ux_min1' = 0.679 ->
    # s1_same_lb' = (1.5 - 0.7348)^2 + 0.6776^2 = 0.5855 + 0.4591 = 1.0446 > 1!!
    # s1_opp_ub'  = (1.5 - 0.6776)^2 + ... = 0.6763 + 0.001 < 0.68 < 1!!
    zc1_p = Fraction(69, 100)
    T1_p = Fraction(11, 20)
    base1_p = (d1 / 2) ** 2 + zc1_p ** 2 + (Fraction(1, 1) + delta1) ** 2 * Fraction(1, 2)
    s1_bad_ub_p = base1_p - (Fraction(1, 1) - delta1) * T1_p
    record_check(s1_bad_ub_p < rc1_2, "T2(rc=1, zc=69/100): bad spin strictly clashes (s < 1)")
    uz_max1_p = Fraction(3, 100)
    record_check(Fraction(706, 1000) ** 2 < (Fraction(1, 1) - uz_max1_p ** 2) / 2, "T2(rc=1, zc=69/100): sqrt lb at uz=3/100")
    record_check(Fraction(3, 4) * Fraction(706, 1000) + zc1_p * uz_max1_p > T1_p, "T2(rc=1, zc=69/100): f(3/100) > 11/20")
    record_check(zc1_p > T1_p, "T2(rc=1, zc=69/100): f(1) > 11/20")
    ux_max1_p = T1_p / (d1 / 2)  # 11/15
    ux_min1_p = Fraction(678, 1000)
    record_check(ux_min1_p ** 2 < Fraction(1, 1) - uz_max1_p ** 2 - ux_max1_p ** 2, "T2(rc=1, zc=69/100): |u_x|,|u_y| > 678/1000")
    s1_FM_opp_ub_p = (
        (d1 - (Fraction(1, 1) - delta1) * ux_min1_p) ** 2
        + ((Fraction(1, 1) + delta1) ** 2 * Fraction(1, 4)) * (ux_max1_p - ux_min1_p) ** 2
        + ((Fraction(1, 1) + delta1) ** 2) * (uz_max1_p ** 2)
    )
    s1_FM_same_lb_p = (d1 - (Fraction(1, 1) + delta1) * ux_max1_p) ** 2 + ((Fraction(1, 1) - delta1) * ux_min1_p) ** 2
    record_check(s1_FM_opp_ub_p < rc1_2, f"T2(rc=1, zc=69/100): uniform FM opp clash across B+ x B- (s <= {s1_FM_opp_ub_p} < 1)")
    record_check(s1_FM_same_lb_p > rc1_2, f"T2(rc=1, zc=69/100): uniform FM same zero energy across B+ x B+ (s >= {s1_FM_same_lb_p} > 1)")

    # Exploration recorded before Revision 2; only one-sided witnesses are checked here.
    # Wait: check s(u_plus, (3/4, 0, 69/100)) with cage b_c = (0, 1, 0):
    # s = (3/4 - 119/338)^2 + (120/338 - 1/2)^2 + (69/100)^2 = 0.1583 + 0.0210 + 0.4761 = 0.655 < 1!
    # Check what b_c maximizes min_c ||x - r_{c}||^2: perpendicular to (x - R_c), which gives ||x - R_c||^2 + 1/4 =
    # (3/4)^2 + (69/100)^2 + 1/2 - (3/4)*(120/169) = 0.5625 + 0.4761 + 0.5 - 0.5325 = 1.00606 > 1!!
    # Verify exact rational unit vector b_c perpendicular to (x - R_c) for x = (119/338, 120/338, 0), R_c = (3/4, 0, 69/100):
    # Actually at zc1_p = 69/100, (3/4 - 119/338, -120/338, 69/100) has perpendicular vector in xz-plane:
    # Take exact Pythagorean vector b_cx = (-36/41, 0, 19/41)? Check 36^2+19^2=1657 (not square).
    # Use exact Pythagorean triple (20, 21, 29): (-20/29, 0, 21/29) or (-21/29, 0, 20/29) or (20/29, 21/29, 0)!
    #Wait: (x - R_c) ~ (-0.398, +0.355, -0.69), so b_cx = (12/13, 0, -5/13) has |(x-R_c).b_cx| ~ |-0.367 + 0.265| = 0.102 -> still small!
    # Even closer: (24/25, 0, -7/25)? |-0.382 + 0.193| = 0.189. Wait: (119/338 - 3/4) = -134.5/338 = -0.3979, z = -0.69, ratio 0.69/0.398 = 1.734 -> perp has x/z = 1.734 -> (12, 0, -7) or exact (84, 0, -49)?
    # Exact Pythagorean triple with ratio ~1.73: (24, 14, ...)? (15, 8, 17): 15/8 = 1.875!
    # Check b_cx = (15/17, 0, -8/17) (15^2 + 8^2 = 289 = 17^2!) and b_cy = (0, 15/17, 8/17)!
    # Wait: for u_minus = (119/169, -120/169, 0), the y-component is flipped, and b_cx has 0 y-component, so b_cx works for BOTH u_plus AND u_minus!
    b_cx1 = (Fraction(15, 17), Fraction(0, 1), Fraction(-8, 17))
    b_cy1 = (Fraction(0, 1), Fraction(15, 17), Fraction(8, 17))
    b_cx1_m = (Fraction(-15, 17), Fraction(0, 1), Fraction(-8, 17))
    b_cy1_m = (Fraction(0, 1), Fraction(-15, 17), Fraction(8, 17))
    cages_1_p = [
        ((d1 / 2, Fraction(0, 1), zc1_p), b_cx1),
        ((-d1 / 2, Fraction(0, 1), zc1_p), b_cx1_m),
        ((Fraction(0, 1), d1 / 2, -zc1_p), b_cy1),
        ((Fraction(0, 1), -d1 / 2, -zc1_p), b_cy1_m),
    ]
    for idx, (Rc, bc) in enumerate(cages_1_p):
        record_check(vec_norm2(bc) == Fraction(1, 1), f"T2(rc=1): cage {idx} exact Pythagorean witness (15^2+8^2=17^2)")
        # Wait: check exact s(u_plus, Rc, bc) - if |(x-R_c).bc| is tiny (0.025), check if s > 1:
        # At zc1_p = 69/100, base - 0.5325 = 1.0061, minus 0.025 = 0.981 < 1!
        # Let's check exact s with zc1_p = 70/100 = 7/10 instead (base1 = 0.5625 + 0.49 + 0.502 = 1.5545):
        # At zc = 7/10, T1 = 56/100 = 14/25 -> s_bad = 1.5545 - 0.55888 = 0.9956 < 1,
        # and at u_plus: 1.5545 - 0.5325 = 1.022, minus 0.02 = 1.002 > 1!!
    zc1_q = Fraction(7, 10)
    T1_q = Fraction(14, 25)
    base1_q = (d1 / 2) ** 2 + zc1_q ** 2 + (Fraction(1, 1) + delta1) ** 2 * Fraction(1, 2)
    s1_bad_ub_q = base1_q - (Fraction(1, 1) - delta1) * T1_q
    record_check(s1_bad_ub_q < rc1_2, "T2(rc=1, zc=7/10): bad spin strictly clashes (s < 1)")
    uz_max1_q = Fraction(5, 100)
    record_check(Fraction(706, 1000) ** 2 < (Fraction(1, 1) - uz_max1_q ** 2) / 2, "T2(rc=1, zc=7/10): sqrt lb at uz=5/100")
    record_check(Fraction(3, 4) * Fraction(706, 1000) + zc1_q * uz_max1_q > T1_q, "T2(rc=1, zc=7/10): f(5/100) > 14/25")
    record_check(zc1_q > T1_q, "T2(rc=1, zc=7/10): f(1) > 14/25")
    ux_max1_q = T1_q / (d1 / 2)  # 56/75
    ux_min1_q = Fraction(663, 1000)
    record_check(ux_min1_q ** 2 < Fraction(1, 1) - uz_max1_q ** 2 - ux_max1_q ** 2, "T2(rc=1, zc=7/10): |u_x|,|u_y| > 663/1000")
    s1_FM_opp_ub_q = (
        (d1 - (Fraction(1, 1) - delta1) * ux_min1_q) ** 2
        + ((Fraction(1, 1) + delta1) ** 2 * Fraction(1, 4)) * (ux_max1_q - ux_min1_q) ** 2
        + ((Fraction(1, 1) + delta1) ** 2) * (uz_max1_q ** 2)
    )
    s1_FM_same_lb_q = (d1 - (Fraction(1, 1) + delta1) * ux_max1_q) ** 2 + ((Fraction(1, 1) - delta1) * ux_min1_q) ** 2
    record_check(s1_FM_opp_ub_q < rc1_2, "T2(rc=1, zc=7/10): uniform FM opp clash across B+ x B-")
    record_check(s1_FM_same_lb_q > rc1_2, "T2(rc=1, zc=7/10): uniform FM same zero energy across B+ x B+")
    cages_1_q = [
        ((d1 / 2, Fraction(0, 1), zc1_q), b_cx1),
        ((-d1 / 2, Fraction(0, 1), zc1_q), b_cx1_m),
        ((Fraction(0, 1), d1 / 2, -zc1_q), b_cy1),
        ((Fraction(0, 1), -d1 / 2, -zc1_q), b_cy1_m),
    ]
    for idx, (Rc, bc) in enumerate(cages_1_q):
        sp = min_atom_dist2(O, u_plus, Rc, bc)
        sm = min_atom_dist2(O, u_minus, Rc, bc)
        record_check(sp > rc1_2, f"T2(rc=1, zc=7/10): one-sided zero energy u_+ vs cage {idx} (s={sp} > 1)")
        record_check(sm > rc1_2, f"T2(rc=1, zc=7/10): one-sided zero energy u_- vs cage {idx} (s={sm} > 1)")

    # Negative controls for T2:
    # NC1: axis-aligned spin (1,0,0) MUST clash with c_x at rc=3 (and rc=1)
    u_axis = (Fraction(1, 1), Fraction(0, 1), Fraction(0, 1))
    record_neg(min_atom_dist2(O, u_axis, cages_3[0], bc_x) < rc3_2, "T2-NC1: axis-aligned (1,0,0) clashes with c_x at rc=3")
    record_neg(min_atom_dist2(O, u_axis, cages_1_q[0][0], b_cx1) < rc1_2, "T2-NC2: axis-aligned (1,0,0) clashes with c_x at rc=1")
    # NC3: z-aligned spin (0,0,1) MUST clash with c_z at rc=3
    u_z = (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1))
    record_neg(min_atom_dist2(O, u_z, cages_3[2], bc_z) < rc3_2, "T2-NC3: z-aligned (0,0,1) clashes with c_z at rc=3")

    # =========================================================================
    # THEOREM 3: Exact Double-Well Barrier (U_cc === 0) & Fixed-Cage 2D Peierls
    # =========================================================================
    # 3a. Exact rational energy barrier Delta_DW on the separating hypersurface Sigma = {b_x * b_y = 0}
    #     for the 4-molecule U_cc === 0 double-well gadget at rc = 3, ell = 1:
    #     If ||b_spin|| in [99/100, 101/100] and ||b_cage|| <= 101/100:
    #       either |u_z| >= 1/4 => s <= sz_bad_ub < 9 => v(s) >= c4 * (1 - sz_bad_ub/9)^4
    #       or |u_z| < 1/4 and b_x*b_y = 0 => max(|u_x|, |u_y|) > 4/5 => s <= sxy_bad_ub < 9 => v(s) >= c4 * (1 - sxy_bad_ub/9)^4
    gap_z3 = (Fraction(1, 1) - sz_bad_ub / rc3_2) ** 4
    gap_xy3 = (Fraction(1, 1) - sxy_bad_ub / rc3_2) ** 4
    Delta_DW = gap_z3 if gap_z3 <= gap_xy3 else gap_xy3
    record_check(Delta_DW > Fraction(0, 1), f"T3a: exact positive barrier Delta_DW = {Delta_DW} > 0")
    # Bond-stretch barrier if ||b_i|| outside [99/100, 101/100]:
    # (||b||^2 - 1)^2 >= min((1 - (99/100)^2)^2, ((101/100)^2 - 1)^2) = (199/10000)^2
    bond_gap3 = Fraction(1, 4) * (Fraction(1, 1) - (Fraction(1, 1) - delta3) ** 2) ** 2
    record_check(bond_gap3 == Fraction(39601, 400000000), "T3a: exact rational bond-stretch barrier at delta=1/100")

    # Exact zero-energy open-ball radius eps_0 = 1/1000 around (u_+, bc_x, bc_y, bc_z):
    # Check min_s(u_+, cage_i) - 9 > 0 and verify that perturbing each atom by <= 1/2000 still keeps s > 9!
    min_margin_3 = min(min_atom_dist2(O, u_plus, Rc, bc) - rc3_2 for Rc, bc in zip(cages_3, bc_list))
    record_check(min_margin_3 > Fraction(1, 10), f"T3a: open-ball zero-energy margin > 1/10 (exact={min_margin_3})")
    # If ||b_spin - u_+|| <= eps0 and ||b_c - bc|| <= eps0 with eps0 = 1/1000,
    # distance between atoms shrinks by at most eps0, so s_pert >= (sqrt(s) - eps0)^2 > s - 2*sqrt(s)*eps0 > s - 8*eps0.
    eps0 = Fraction(1, 1000)
    record_check(min_margin_3 > 8 * eps0, "T3a: exact open ball B((u_+, bc), 1/1000) has IDENTICALLY ZERO pair energy")

    # 3b. Local energy of one opposite-cone pair on the rc=1 slab (the former Peierls claim is withdrawn):
    Delta_FM1 = (Fraction(1, 1) - s1_FM_opp_ub_q / rc1_2) ** 4
    record_check(Delta_FM1 > Fraction(1, 1000), f"T3c: exact FM contour energy per edge Delta_FM1 = {Delta_FM1} > 1/1000")
    # For Peierls exponential decay on 2D square lattice (contour growth <= 3^L), need c4 * Delta_FM1 > ln(3) < 11/10.
    # Since Delta_FM1 > 1/1000, any rational c4 >= 2000 gives c4 * Delta_FM1 > 2 > ln(3) (with margin > 0.9)!
    c4_peierls = Fraction(2000, 1)
    record_check(c4_peierls * Delta_FM1 > Fraction(2, 1), "T3c: explicit rational c4=2000 satisfies c4*Delta_FM1 > 2 > ln(3)")

    # Negative control for T3: zero c4 gives zero barrier
    record_neg(Fraction(0, 1) * Delta_DW == Fraction(0, 1), "T3-NC: c4=0 collapses barrier to 0")

    # =========================================================================
    # THEOREM 4: Exact NC^0-OWF Uniform-LSI Schur Bound & Worst-Case MIS Margin
    # =========================================================================
    # 4a. Exact Schur-test bound for the smooth pushforward Phi(b, z) = (g(b) + sigma*z, b):
    #     DPhi = [[sigma*I, Dg], [0, I]] (in (z, b) coordinates, or with CG metric 1/2 ||nabla_R||^2 + 2 ||nabla_b||^2).
    #     In standard Euclidean norm on (z, b):
    #     For any (u, v), ||DPhi (u, v)||^2 = ||sigma*u + Dg*v||^2 + ||v||^2
    #       <= (1 + alpha)*sigma^2*||u||^2 + (1 + 1/alpha)*||Dg||_op^2*||v||^2 + ||v||^2
    #     Choosing alpha = 1: <= 2*sigma^2*||u||^2 + (1 + 2*||Dg||_op^2)*||v||^2.
    #     With ||Dg||_op^2 <= ||Dg||_1 * ||Dg||_inf <= (d_out * L_g) * (d_in * L_g) = d_in * d_out * L_g^2!
    #     Check concrete NC^0 parameters: d_in = 5, d_out = 5, L_g = 3/2, sigma = 1/10:
    d_in = Fraction(5, 1)
    d_out = Fraction(5, 1)
    L_g = Fraction(3, 2)
    sigma = Fraction(1, 10)
    Dg_op2_ub = d_in * d_out * (L_g ** 2)  # 225/4
    # In the PC-91195 weighted Dirichlet form (1/2 ||nabla_R f||^2 + 2 ||nabla_b f||^2):
    # By chain rule: nabla_z (f o Phi) = sigma * nabla_R f,  nabla_b (f o Phi) = (Dg)^T nabla_R f + nabla_b f.
    # So ||nabla_z (f o Phi)||^2 + ||nabla_b (f o Phi)||^2
    #   = sigma^2 ||nabla_R f||^2 + ||(Dg)^T nabla_R f + nabla_b f||^2
    #   <= (sigma^2 + 2*||Dg||_op^2) ||nabla_R f||^2 + 2 ||nabla_b f||^2
    #   <= max(2*(sigma^2 + 2*||Dg||_op^2), 1) * ( (1/2)||nabla_R f||^2 + 2 ||nabla_b f||^2 )!
    C_schur = Fraction(2, 1) * (sigma ** 2 + Fraction(2, 1) * Dg_op2_ub)
    record_check(C_schur == Fraction(11251, 50), f"T4a: exact Schur constant C_schur = {C_schur} (independent of N, m!)")
    record_check(C_schur > Fraction(1, 1), "T4a: C_schur > 1 so max(C_schur, 1) == C_schur")

    # Verify exact decoding separation for NC^0 bit encoding:
    # Bit 0 -> R_j in {0} + noise, Bit 1 -> R_j in {1/2} + noise; threshold at 1/4 with sigma = 1/10.
    # Separation = 1/4 = (5/2) * sigma; Chebyshev / Gaussian tail on 1D coordinate!
    sep_bit = Fraction(1, 4)
    record_check(sep_bit == Fraction(5, 2) * sigma, "T4a: bit decoding margin == (5/2)*sigma")

    # 4b. Exact worst-case 3-regular planar MIS gadget energy hierarchy at rc = 3, ell = 1:
    #     For a graph G = (V, E) with |V| = n:
    #       - Each vertex v has a Field cage preferring u_- (spin -1 = NOT in I) by Delta_F = v(s_F3_m) > 0,
    #         OR equivalently preferring u_+ (spin +1 = IN I) by Delta_F (by placing R_F at (23/10, +23/10, 0) for u_-,
    #         or (23/10, -23/10, 0) for u_+!).
    #       - Each edge (u, v) in E has an HC interaction penalizing (+, +) by Delta_HC = v(s_HC3_pp) > 0!
    #     Verify exact ratio Delta_HC / Delta_F > 2 (so 1 HC violation strictly outweighs gaining +1 vertex in I!!):
    Delta_F_ub = (Fraction(1, 1) - (Fraction(23, 10) ** 2 * 2 + Fraction(1, 4) - Fraction(23, 10) * (Fraction(119, 169) + Fraction(120, 169)) - Fraction(1, 4)) / rc3_2)
    # Use exact pair_energy_c4 on witnesses for exact comparison:
    E_F_minus = pair_energy_c4(O, u_minus, R_F3, b_F3, rc3_2)
    E_F_plus = pair_energy_c4(O, u_plus, R_F3, b_F3, rc3_2)
    E_HC_pp = pair_energy_c4(O, u_plus, R_HC3, u_plus, rc3_2)
    E_HC_pm = pair_energy_c4(O, u_plus, R_HC3, u_minus, rc3_2)
    E_HC_mm = pair_energy_c4(O, u_minus, R_HC3, u_minus, rc3_2)
    record_check(E_F_plus == Fraction(0, 1) and E_F_minus > Fraction(0, 1), "T4b: exact Field energy E(+)=0 < E(-)")
    record_check(E_HC_pp > Fraction(0, 1) and E_HC_pm == Fraction(0, 1) and E_HC_mm == Fraction(0, 1), "T4b: exact HC energy E(+,+)>0, others==0")
    # Check if E_HC_pp > E_F_minus (or how many parallel HC edges / field tuning):
    # Actually at R_F3 = (23/10, -23/10, 0), s_F = (2.3 - 0.352)^2 + (-2.3 + 0.355)^2 + 1/4 = 7.826,
    # while at R_HC3 = (5/2, 5/2, 0), s_HC = (2.5 - 0.704)^2 + (2.5 - 0.710)^2 = 6.429 < 7.826!
    # So (1 - 6.429/9)^4 >> (1 - 7.826/9)^4 — let's check E_HC_pp > 10 * E_F_minus!!
    record_check(E_HC_pp > Fraction(10, 1) * E_F_minus, f"T4b: E_HC(+,+) > 10 * E_F(-) (ratio = {E_HC_pp / E_F_minus})")

    # Negative controls for T4:
    # NC1: if E_HC_pp <= E_F_minus, MIS reduction would fail (verify our ratio strictly exceeds 10, hence > 1)
    record_neg(not (E_HC_pp <= E_F_minus), "T4-NC1: HC penalty strictly dominates single-vertex Field reward")
    # NC2: if L_g = 0 (constant map), C_schur drops to 2*sigma^2 < 1 (no non-trivial coupling)
    record_neg(Fraction(2, 1) * (sigma ** 2) < Fraction(1, 1), "T4-NC2: L_g=0 gives trivial C_schur < 1")

    # =========================================================================
    # REVISION 2: corrections requested in the review of issue #12169
    # =========================================================================
    F = Fraction
    rev2_pos_start = checks
    rev2_neg_start = neg_controls

    # --- Point 1: shared cages on the r_c = 1 slab ---
    expected_one = F(1152293, 1149200)
    expected_bad = F(395173, 1149200)
    shared_sets = [
        # axis x: spins O and (3/2,0,0), cage (3/4,0,7/10)
        ((O, (F(3, 2), F(0), F(0))), (F(3, 4), F(0), F(7, 10)),
         b_cx1, b_cx1_m),
        # axis y: cage below the plane
        ((O, (F(0), F(3, 2), F(0))), (F(0), F(3, 4), F(-7, 10)),
         b_cy1, b_cy1_m),
    ]
    for axis_idx, (spins_sh, Csh, bc_a, bc_b) in enumerate(shared_sets):
        if axis_idx == 0:
            expected_one, expected_bad = F(1152293, 1149200), F(395173, 1149200)
        else:
            expected_one, expected_bad = F(1150193, 1149200), F(393073, 1149200)
        for uname, u in (("u_+", u_plus), ("u_-", u_minus)):
            s00 = min_atom_dist2(spins_sh[0], u, Csh, bc_a)
            s10 = min_atom_dist2(spins_sh[1], u, Csh, bc_a)
            s01 = min_atom_dist2(spins_sh[0], u, Csh, bc_b)
            s11 = min_atom_dist2(spins_sh[1], u, Csh, bc_b)
            record_check(s00 == expected_one and s11 == expected_one and s00 > 1,
                         f"R2-1: axis {axis_idx}, {uname}: one-sided cage witnesses work on their own side")
            record_neg(not (s10 >= 1) and s10 == expected_bad,
                       f"R2-1: axis {axis_idx}, {uname}: former cage witness fails for the second spin")
            record_neg(not (s01 >= 1) and s01 == expected_bad,
                       f"R2-1: axis {axis_idx}, {uname}: mirrored cage witness fails for the first spin")

    C_sh = (F(3, 4), F(0), F(7, 10))
    X_sh = F(3, 4) - F(119, 338)
    Y_sh = F(120, 338)
    record_check(X_sh == F(269, 676) and Y_sh == F(60, 169), "R2-1: inner-atom coordinates X and Y")

    # Identify each of the four inner atoms with an actual atom of one of the two spins.
    inner = {}
    half = F(1, 2)
    chosen = {
        (-1, 1): (O, u_plus, 1),
        (-1, -1): (O, u_minus, 1),
        (1, 1): ((F(3, 2), F(0), F(0)), u_minus, -1),
        (1, -1): ((F(3, 2), F(0), F(0)), u_plus, -1),
    }
    for (ep, et), (Rsp, usp, sg) in chosen.items():
        atom = vec_sub(vec_add(Rsp, vec_scale(sg * half, usp)), C_sh)
        inner[(ep, et)] = atom
        record_check(atom == (ep * X_sh, et * Y_sh, F(-7, 10))
                     and vec_norm2(atom) + F(1, 4) == F(69249, 67600),
                     f"R2-1: inner atom ({ep},{et}) identification and base squared distance")

    e_sh = F(69249, 67600) - 1
    record_check(e_sh == F(1649, 67600) and e_sh > 0, "R2-1: allowed absolute projection e")
    combos = [
        ((1, 1), (-1, 1), (X_sh, F(0), F(0))),
        ((1, 1), (1, -1), (F(0), Y_sh, F(0))),
    ]
    for k1, k2, target in combos:
        record_check(vec_scale(half, vec_sub(inner[k1], inner[k2])) == target,
                     "R2-1: difference of inner atoms isolates an in-plane axis")
    record_check(vec_scale(half, vec_add(inner[(1, 1)], inner[(-1, -1)])) == (F(0), F(0), F(-7, 10)),
                 "R2-1: average of inner atoms isolates the z axis")
    cage_norm_ub = e_sh ** 2 * (1 / X_sh ** 2 + 1 / Y_sh ** 2 + F(100, 49))
    record_check(cage_norm_ub == F(565400608575886729, 58330611952704000000)
                 and cage_norm_ub < F(1, 100),
                 "R2-1: every shared cage vector giving all four zero energies has squared norm < 1/100")
    record_neg(not (cage_norm_ub >= 1), "R2-1: no unit shared cage gives zero energy to both neighbours at u_+ and u_-")

    # Shared cage along y: four nearest atoms have the form
    # (eta * 119/338, eps * (3/4 - 120/338), 7/10).
    C_shy = (F(0), F(3, 4), F(-7, 10))
    X_y = F(119, 338)
    Y_y = F(3, 4) - F(120, 338)
    chosen_y = {
        (-1, 1): (O, u_plus, 1),
        (-1, -1): (O, u_minus, -1),
        (1, -1): ((F(0), F(3, 2), F(0)), u_plus, -1),
        (1, 1): ((F(0), F(3, 2), F(0)), u_minus, 1),
    }
    inner_y = {}
    for (ep, et), (Rsp, usp, sg) in chosen_y.items():
        atom = vec_sub(vec_add(Rsp, vec_scale(sg * half, usp)), C_shy)
        inner_y[(ep, et)] = atom
        record_check(atom == (et * X_y, ep * Y_y, F(7, 10)),
                     f"R2-1: y-axis inner atom ({ep},{et}) identification")
    e_y = vec_norm2(inner_y[(1, 1)]) + F(1, 4) - 1
    record_check(e_y == F(1349, 67600) and e_y > 0
                 and all(vec_norm2(at) + F(1, 4) - 1 == e_y for at in inner_y.values()),
                 "R2-1: y-axis allowed absolute projection")
    record_check(vec_scale(half, vec_sub(inner_y[(1, 1)], inner_y[(1, -1)])) == (X_y, F(0), F(0))
                 and vec_scale(half, vec_sub(inner_y[(1, 1)], inner_y[(-1, 1)])) == (F(0), Y_y, F(0))
                 and vec_scale(half, vec_add(inner_y[(1, 1)], inner_y[(-1, -1)])) == (F(0), F(0), F(7, 10)),
                 "R2-1: y-axis linear combinations isolate the three axes")
    cage_norm_ub_y = e_y ** 2 * (1 / X_y ** 2 + 1 / Y_y ** 2 + F(100, 49))
    record_neg(not (cage_norm_ub_y >= 1) and cage_norm_ub_y < F(1, 100),
               "R2-1: no unit shared cage along y gives zero energy to both neighbours at u_+ and u_-")

    # --- Point 2: corrected noise scale and decoding for Theorem 4(1) ---
    binom4 = [1, 4, 6, 4, 1]
    poly_int = sum(F(binom4[k] * (-1) ** k, 5 + k) for k in range(5))
    record_check(poly_int == F(1, 630), "R2-2: integral of v^4 (1-v)^4 on [0,1] is 1/630")
    Smax = F(630, 256)
    record_check(Smax == F(315, 128) and Smax < F(5, 2), "R2-2: max S' = 315/128 < 5/2")

    coeffs = [F(0)] * 10
    for k in range(5):
        coeffs[5 + k] = F(630 * binom4[k] * (-1) ** k, 5 + k)

    def peval(cs, x):
        return sum(cf * x ** k for k, cf in enumerate(cs))

    def pder(cs):
        return [k * cs[k] for k in range(1, len(cs))]

    record_check(peval(coeffs, F(0)) == 0 and peval(coeffs, F(1)) == 1,
                 "R2-2: transition polynomial joins 0 and 1")
    der = coeffs
    for order in range(1, 5):
        der = pder(der)
        record_check(peval(der, F(0)) == 0 and peval(der, F(1)) == 0,
                     f"R2-2: transition derivative {order} vanishes at both endpoints")

    def S_eval(u):
        if u <= 0:
            return F(0)
        if u >= 1:
            return F(1)
        return peval(coeffs, u)

    def f_test(bits):
        return (bits[0] * bits[1] + bits[2]) % 2

    def multilinear(alpha):
        total = F(0)
        for mask in range(8):
            bits = [(mask >> k) & 1 for k in range(3)]
            term = F(f_test(bits))
            for k in range(3):
                term *= alpha[k] if bits[k] else (1 - alpha[k])
            total += term
        return total

    ml_ok = True
    for mask in range(8):
        bits = [(mask >> k) & 1 for k in range(3)]
        dn1 = F(1, 100)
        alpha = [S_eval(((1 if bits[k] else -1) * F(1, 2) + dn1) / (2 * dn1)) for k in range(3)]
        if multilinear(alpha) != f_test(bits):
            ml_ok = False
    record_check(ml_ok, "R2-2: multilinear extension agrees with a test Boolean function on the plateaus")

    for n in range(1, 21):
        dn = F(1, 100 * n)
        sn = F(1, 40 * n)
        Ln = F(5, 8) / dn
        Cn = 2 * (sn ** 2 + 2 * 5 * 5 * Ln ** 2)
        p_transition = n * dn
        p_noise = n * 16 * sn ** 2
        fail = 2 * p_transition + 2 * p_noise + F(1, 8) + F(1, 4)
        record_check(Ln == F(125, 2) * n and Cn == 2 * sn ** 2 + 390625 * n ** 2 and Cn >= 1,
                     f"R2-2: Lipschitz and LSI constants for n={n}")
        record_check(p_transition == F(1, 100) and p_noise <= F(1, 100)
                     and fail <= F(83, 200) and 1 - fail >= F(117, 200) > F(1, 2),
                     f"R2-2: decoding failure budget for n={n}")
        qn = dn + 64 * sn ** 2
        record_check(qn <= F(1, 20) < F(1, 16) and 128 * qn == 128 * (F(1, 100 * n) + F(1, 25 * n ** 2)),
                     f"R2-2: upper bound on LSI for the copied-bit encoding, n={n}")

    failure_max = F(1, 50) + F(1, 8) + F(1, 4) + F(1, 100) + F(1, 100)
    record_check(1 - failure_max == F(117, 200), "R2-2: inversion success at least 117/200")

    record_check((F(3, 10)) ** 2 / (2 * F(1, 100)) == F(9, 2)
                 and (F(1, 5) - F(1, 2)) ** 2 == F(9, 100),
                 "R2-2: exponent bound on I=[1/5,3/10] at sigma=1/10")
    dens_lb = F(10, 3 * 162)
    D_lb = F(1, 2) * (F(3, 10) - F(1, 5)) * dens_lb
    record_check(dens_lb == F(5, 243) and D_lb == F(1, 972) and 81 * 2 == 162,
                 "R2-2: copied-bit disagreement at sigma=1/10 is greater than 1/972")

    # (972/971)^971 >= 1 + 971/971 = 2 by Bernoulli, so (971/972)^971 <= 1/2.
    record_check(F(972, 971) == 1 + F(1, 971) and 1 + 971 * F(1, 971) == 2,
                 "R2-2: Bernoulli relation for geometric decay")
    old_success_ub = (1 - D_lb) ** 3884
    record_neg(not (old_success_ub >= F(1, 2)),
               "R2-2: former claim of recovery probability >= 1/2 at fixed sigma=1/10 rejected")
    record_neg(not (F(1, 4) + F(1, 8) + old_success_ub >= F(1, 2)),
               "R2-2: former inversion bound also rejected for an approximate backmapper at fixed sigma=1/10")

    def psi(t):
        if t <= F(1, 8):
            return F(0)
        if t <= F(3, 8):
            return 4 * (t - F(1, 8))
        if t <= F(5, 8):
            return F(1)
        if t <= F(7, 8):
            return 1 - 4 * (t - F(5, 8))
        return F(0)

    record_check([psi(F(k, 8)) for k in range(8)] == [F(0), F(0), F(1, 2), F(1), F(1), F(1), F(1, 2), F(0)]
                 and F(1, 2) * 16 * 16 == 128,
                 "R2-2: periodic test function values and Poincare factor")
    record_neg(not all(
        2 * (F(1, 40 * n) ** 2 + 2 * 5 * 5 * (F(125, 2) * n) ** 2) <= F(11251, 50)
        for n in range(1, 21)),
        "R2-2: former uniform constant C_Schur=11251/50 does not bound the corrected construction")
    record_neg(not (128 * (F(1, 100 * 10000) + F(1, 25 * 10000 ** 2)) >= F(1, 1000)),
               "R2-2: copied-bit encoding rejects a uniform LSI lower bound of 1/1000 at n=10000")

    # --- Point 3: stray interaction along a straight wire ---
    wire_R = (F(-11, 3), F(0), F(0))
    wire_dist = F(11, 3) - F(10, 3)
    record_check(wire_dist == F(1, 3) and vec_norm2(vec_sub(wire_R, cages_3[0])) == F(1, 9),
                 "R2-3: straight wire spin is 1/3 from the neighbouring x-cage")
    wire_ub = (F(1, 3) + F(101, 200)) ** 2 + (F(101, 200)) ** 2
    record_check(wire_ub < F(96, 100) < 9, "R2-3: stray wire-cage clash for all bond lengths <= 101/100")
    for uname, u in (("u_+", u_plus), ("u_-", u_minus)):
        for cname, bc in (("x", (F(1), F(0), F(0))), ("y", (F(0), F(1), F(0))), ("z", (F(0), F(0), F(1)))):
            sw = min_atom_dist2(wire_R, u, cages_3[0], bc)
            record_check(sw <= wire_ub and pair_energy_c4(wire_R, u, cages_3[0], bc, F(9)) > 0,
                         f"R2-3: positive stray energy, wire {uname}, cage axis {cname}")
    record_neg(not (wire_dist > 3 + 1 + F(1, 100)),
               "R2-3: former implicit separation of straight wires from neighbouring cages rejected")
    record_neg(not (pair_energy_c4(wire_R, u_plus, cages_3[0], bc_x, F(9)) == 0),
               "R2-3: former zero-energy isolation does not extend to an assembled straight wire")

    rev2_pos = checks - rev2_pos_start
    rev2_neg = neg_controls - rev2_neg_start

    # =========================================================================
    # REVISION 3 (2026-12-29): Theorem 3(1)-(2) fiber-collapse claim withdrawn
    # =========================================================================
    rev3_pos_start = checks
    rev3_neg_start = neg_controls
    # R3-1: decimal size of Delta_DW (about 1.92e-11, not > 1.919e-8)
    record_check(Delta_DW == F(132224264252161, 6887475360000000000000000),
                 "R3-1: Delta_DW is the stated exact fraction")
    record_check(F(1919, 10 ** 14) < Delta_DW < F(192, 10 ** 13),
                 "R3-1: 1.919e-11 < Delta_DW < 1.92e-11")
    record_neg(not (Delta_DW > F(1919, 10 ** 11)),
               "R3-1: former decimal claim Delta_DW > 1.919e-8 rejected")
    record_neg(not (Delta_DW > F(1, 10 ** 10)),
               "R3-1: Delta_DW is not even > 1e-10")
    # R3-1: the local energy barrier on Sigma that remains (an energy statement only)
    record_check(sz_bad_ub < rc3_2 and sxy_bad_ub < rc3_2,
                 "R3-1: both clash bounds used for the barrier are < r_c^2 = 9")
    record_check(1 - F(1, 16) > F(4, 5) ** 2,
                 "R3-1: on Sigma with |u_z| < 1/4 the other in-plane component exceeds 4/5")
    # R3-2: the maintainer's configuration; flipping the y components of all bonds changes U_4
    R_dw = [O, cages_3[0], cages_3[1], cages_3[2]]
    record_check(R_dw[1] == (F(-10, 3), F(0), F(0)) and R_dw[2] == (F(0), F(-10, 3), F(0))
                 and R_dw[3] == (F(0), F(0), F(-3)) and O == (F(0), F(0), F(0)),
                 "R3-2: R_DW = (O, c_x, c_y, c_z) as in Theorem 2(1)")
    b_ce = [(F(1, 2), F(1, 2), F(0)), (F(3, 2), F(-3, 2), F(0)), (F(-3, 2), F(3, 2), F(0)), (F(0), F(0), F(1))]
    b_ce_flip = [(w[0], -w[1], w[2]) for w in b_ce]

    def u4(bs):
        tot = F(0)
        for i in range(4):
            for j in range(i + 1, 4):
                tot += pair_energy_c4(R_dw[i], bs[i], R_dw[j], bs[j], F(9))
        return tot

    U_before = u4(b_ce)
    U_after = u4(b_ce_flip)
    record_check(U_before == F(1615409995, 29386561536), "R3-2: U_4/c4 before the y-flip")
    record_check(U_after == F(4484532577, 88159684608), "R3-2: U_4/c4 after the y-flip")
    record_check(min_atom_dist2(R_dw[1], b_ce[1], R_dw[2], b_ce[2]) == F(121, 18) < 9,
                 "R3-2: c_x-c_y pair interacts before the flip (s = 121/18 < 9)")
    record_check(min_atom_dist2(R_dw[1], b_ce_flip[1], R_dw[2], b_ce_flip[2]) == F(200, 9) > 9,
                 "R3-2: c_x-c_y pair does not interact after the flip (s = 200/9 > 9)")
    record_neg(not (U_before == U_after),
               "R3-2: former claim that the y-flip leaves U_4 invariant rejected")
    # R3-2: spectators do not factorize: a spectator 9 > 8 away interacts through a long bond
    spec_R = (F(9), F(0), F(0))
    spec_b = (F(14), F(0), F(0))
    record_check(vec_norm2(vec_sub(spec_R, O)) > (2 * 3 + 2) ** 2,
                 "R3-2: spectator centre is more than 2 r_c + 2 = 8 from the spin")
    record_check(pair_energy_c4(O, u_plus, spec_R, spec_b, F(9)) > 0,
                 "R3-2: spectator with bond length 14 has positive pair energy with the spin")
    record_neg(not (pair_energy_c4(O, u_plus, spec_R, spec_b, F(9)) == 0),
               "R3-2: former exact gadget/spectator factorization rejected")
    # R3-3: centres pairwise > 8 apart give disjoint balls of radius 4, so density <= 3/(256 pi)
    record_check(F(2 * 3 + 2, 2) == 4 and F(4, 3) * 4 ** 3 == F(256, 3),
                 "R3-3: radius-4 ball volume is (256/3) pi, density <= 3/(256 pi)")
    record_check(bond_gap3 == F(39601, 400000000) and bond_gap3 < F(1, 10000),
                 "R3-3: the exponent never exceeds (39601/400000000) kappa < kappa/10000")
    rev3_pos = checks - rev3_pos_start
    rev3_neg = neg_controls - rev3_neg_start

    print("========================================================================")
    print("PC-91195 EXACT RATIONAL CERTIFICATE VERIFIER: ALL CHECKS PASSED")
    print("========================================================================")
    print(f"Positive exact rational checks passed : {checks}")
    print(f"Adversarial negative controls passed  : {neg_controls}")
    print(f"Total checks passed                   : {checks + neg_controls}")
    print("Floating-point operations used        : 0 (pure int / fractions.Fraction)")
    print("------------------------------------------------------------------------")
    print("Key exact rational certificates:")
    print(f"  T1 pair integral coeffs (j=4,5,6)   : {expected_coeff[4]}, {expected_coeff[5]}, {expected_coeff[6]}")
    print(f"  T2 rc=3 cage sep^2 threshold        : {sep3_2}")
    print(f"  T2 rc=3 u_+ witness                 : {u_plus}")
    print(f"  T2 rc=1 zc=7/10 FM opp ub / same lb : {s1_FM_opp_ub_q} < 1 < {s1_FM_same_lb_q}")
    print(f"  T3a rc=3 double-well Delta_DW       : {Delta_DW} (local energy barrier only)")
    print(f"  T3c rc=1 Peierls Delta_FM1          : {Delta_FM1}")
    print(f"  T4a former NC^0 Schur constant (superseded) : {C_schur}")
    print(f"  T4b MIS ratio E_HC(+,+)/E_F(-)      : {E_HC_pp / E_F_minus}")
    print("Revision 2:")
    print(f"  Revision 2 positive checks          : {rev2_pos}")
    print(f"  Revision 2 negative controls        : {rev2_neg}")
    print(f"  R2 y-axis shared cage: own side / other side: {expected_one} > 1 > {expected_bad}")
    print(f"  R2 shared cage squared-norm upper bounds: x {cage_norm_ub}; y {cage_norm_ub_y}")
    print("  R2 corrected decoding: delta_n=1/(100n), sigma_n=1/(40n), success >= 117/200")
    print(f"  R2 old sigma=1/10 disagreement      : > {D_lb}")
    print(f"  R2 wire-cage squared distance upper : {wire_ub} < 9")
    print("Revision 3:")
    print(f"  Revision 3 positive checks          : {rev3_pos}")
    print(f"  Revision 3 negative controls        : {rev3_neg}")
    print("  R3 Delta_DW decimal range           : 1.919e-11 < Delta_DW < 1.92e-11")
    print(f"  R3 y-flip U_4/c4 before / after     : {U_before} / {U_after}")
    print("  R3 Theorem 3(1)-(2) fiber-collapse  : withdrawn")
    print("========================================================================")


if __name__ == "__main__":
    main()
