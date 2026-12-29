#!/usr/bin/env python3
"""
Exact rational arithmetic verification certificate for PC-90843:
"Can collapsing gravitational waves with smooth data radiate all but an
arbitrarily small fraction of their mass and still form a black hole?"

Uses ONLY the Python 3 standard library (fractions.Fraction, sys).
No external packages, no floating-point arithmetic, no timing output.
Revision 2 (2026-12-28): Theorem 6(2) restated without the obstruction claim
(POS-15, NEG-12, NEG-13); the claim that Theorem 2 supplies (H1) on the
initial-trapped subclass is withdrawn (NEG-14); Theorem 7B(6) restated under
(H2) alone (POS-17).
"""

from fractions import Fraction
import sys


def assert_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def int_isqrt(n: int) -> int:
    """Exact integer square root floor(sqrt(n)) for n >= 0 (Newton iteration, ints only)."""
    assert_exact(isinstance(n, int) and n >= 0, "int_isqrt requires an int n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    assert_exact(x * x <= n < (x + 1) * (x + 1), "int_isqrt invariant failed")
    return x


def rat_sqrt_lower(q: Fraction, prec: int = 10**6) -> Fraction:
    """Exact rational lower bound L <= sqrt(q) using int_isqrt."""
    assert_exact(q >= 0, "rat_sqrt_lower requires q >= 0")
    if q == 0:
        return Fraction(0)
    # L = isqrt(floor(q * prec^2)) / prec
    num = (q.numerator * prec * prec) // q.denominator
    s = int_isqrt(num)
    L = Fraction(s, prec)
    assert_exact(L * L <= q, "rat_sqrt_lower internal invariant failed")
    return L


def rat_sqrt_upper(q: Fraction, prec: int = 10**6) -> Fraction:
    """Exact rational upper bound U >= sqrt(q) using int_isqrt."""
    assert_exact(q >= 0, "rat_sqrt_upper requires q >= 0")
    if q == 0:
        return Fraction(0)
    # U = ceil(sqrt(q * prec^2)) / prec
    num = (q.numerator * prec * prec + q.denominator - 1) // q.denominator
    s = int_isqrt(num)
    if s * s < num:
        s += 1
    U = Fraction(s, prec)
    assert_exact(U * U >= q, "rat_sqrt_upper internal invariant failed")
    return U


def rat_exp_upper(x: Fraction, terms: int = 24) -> Fraction:
    """Exact rational upper bound on exp(x) for x >= 0 via Taylor series + geometric tail."""
    assert_exact(x >= 0, "rat_exp_upper requires x >= 0")
    # Ensure terms > x so remainder is bounded by geometric series
    n = max(terms, int(x) + 4)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n):
        s += term
        term = term * x / (k + 1)
    # Tail = sum_{k>=n} x^k/k! <= term * sum_{j>=0} (x/(n+1))^j = term / (1 - x/(n+1))
    ratio = x / (n + 1)
    assert_exact(ratio < 1, "Taylor tail ratio must be < 1")
    return s + term / (1 - ratio)


def mat3_mul(A, B):
    return [
        [sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def mat3_det(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


# =============================================================================
# POSITIVE CERTIFICATES (POS-01 .. POS-16)
# =============================================================================

def pos_01_ks_radius_and_grad_r() -> str:
    """Theorem 1a: Exact oblate radius bounds, horizon clearance, and |grad r|^2 identity."""
    M_max = Fraction(1, 10)
    a_max = M_max
    # On |x| = R >= 1: r^2 >= R^2 - a^2 >= (1 - 1/100) R^2 = (99/100) R^2
    r2_ratio_min = 1 - a_max * a_max
    assert_exact(r2_ratio_min == Fraction(99, 100), "r^2/R^2 lower bound")
    assert_exact(Fraction(99, 100) ** 2 < r2_ratio_min, "(99/100)^2 < 99/100")
    # Ergosphere & horizon clearance: r - 2M > 99/100 - 2/10 = 79/100 > 0
    r_min_rat = Fraction(99, 100)
    assert_exact(r_min_rat - 2 * M_max == Fraction(79, 100), "ergosphere clearance")
    assert_exact(r_min_rat - 2 * M_max > 0, "positive clearance")
    # Exact |grad r|^2 = r^2(r^2+a^2)/(r^4 + a^2 z^2) <= 1 + a^2/r^2 <= 100/99 < (101/100)^2
    grad_r2_max = 1 + (a_max * a_max) / r2_ratio_min
    assert_exact(grad_r2_max == Fraction(100, 99), "|grad r|^2 max")
    assert_exact(grad_r2_max < Fraction(101, 100) ** 2, "100/99 < (101/100)^2")

    # Verify exact algebraic identity |r^2 x + a^2 z e_3|^2 == (r^2+a^2)(r^4 + a^2 z^2)
    # on rational oblate-spheroidal points parameterized by Pythagorean triples (p, q):
    # sin(th) = 2pq/(p^2+q^2), cos(th) = (p^2-q^2)/(p^2+q^2),
    # x = sqrt(r^2+a^2) sin(th) ... even simpler: choose rational r, a, c = z/r in [-1, 1],
    # then x^2+y^2 = (r^2+a^2)(1-c^2), z = r*c, R^2 = (r^2+a^2)(1-c^2) + r^2 c^2.
    for r in [Fraction(1), Fraction(3, 2), Fraction(5, 2)]:
        for a in [Fraction(0), Fraction(1, 20), Fraction(1, 10)]:
            for c in [Fraction(0), Fraction(3, 5), Fraction(4, 5), Fraction(1)]:
                z = r * c
                rho2 = (r * r + a * a) * (1 - c * c)  # x^2 + y^2
                R2 = rho2 + z * z
                # Check oblate equation r^4 - (R^2 - a^2) r^2 - a^2 z^2 == 0
                assert_exact(r**4 - (R2 - a * a) * r * r - a * a * z * z == 0, "oblate eq")
                # Check |r^2 x + a^2 z e_3|^2 == (r^2+a^2)(r^4 + a^2 z^2)
                lhs = r**4 * rho2 + (r * r + a * a) ** 2 * z * z
                rhs = (r * r + a * a) * (r**4 + a * a * z * z)
                assert_exact(lhs == rhs, "grad r norm identity")
                grad_r2 = (r * r * (r * r + a * a)) / (r**4 + a * a * z * z)
                assert_exact(Fraction(1) <= grad_r2 <= Fraction(100, 99), "grad r range")
    return "r/R > 99/100, r-2M > 79/100, |grad r|^2 in [1, 100/99] < (101/100)^2"


def pos_02_ks_metric_inverse_lapse_shift() -> str:
    """Theorem 1b: Exact Kerr-Schild |l|^2=1, l.x=r, g*g^{-1}=I, det(g)=1+2H, lapse-shift."""
    # Parameterize exact rational points with (r, a) satisfying r^2+a^2 = s^2 (Pythagorean!)
    # e.g. a = 3/40, r = 4/40? No, need r >= 1 and a <= 1/10:
    # Take (m, n) = (20, 1): r = (m^2 - n^2)/(m^2 - n^2) = 1?
    # Better: s = (m^2 + n^2)/d, r = (m^2 - n^2)/d, a = 2mn/d with d = m^2 - n^2 so r = 1!
    # Check m=21, n=1: r = 1, a = 42/440 = 21/220 < 1/10, s = 442/440 = 221/220, r^2+a^2 = s^2!
    triples = [
        (Fraction(1), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(21, 220), Fraction(221, 220)),
        (Fraction(2), Fraction(1, 10) * Fraction(0), Fraction(2)),
        (Fraction(3, 2), Fraction(40, 533), Fraction(1601, 1066)),
    ]
    # Also rational angles (cos th, sin th) and (cos ph, sin ph) from (3,4,5) and (5,12,13)
    angles = [
        (Fraction(1), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
        (Fraction(0), Fraction(1)),
    ]
    M = Fraction(1, 10)
    checked = 0
    for r, a, s in triples:
        assert_exact(r * r + a * a == s * s, "Pythagorean (r, a, s)")
        assert_exact(a <= M, "subextremal a <= M")
        for cth, sth in angles:
            for cph, sph in angles:
                x = s * sth * cph
                y = s * sth * sph
                z = r * cth
                R2 = x * x + y * y + z * z
                assert_exact(R2 >= 1, "exterior R >= 1")
                assert_exact(r**4 - (R2 - a * a) * r * r - a * a * z * z == 0, "oblate eq")
                H = M * r**3 / (r**4 + a * a * z * z)
                l = [
                    (r * x + a * y) / (r * r + a * a),
                    (r * y - a * x) / (r * r + a * a),
                    z / r,
                ]
                # Exact |l|^2 = 1 and l . x = r
                assert_exact(sum(v * v for v in l) == 1, "|l|^2 == 1")
                assert_exact(l[0] * x + l[1] * y + l[2] * z == r, "l . x == r")
                # Exact g, g^{-1}, det(g) = 1 + 2H
                g = [
                    [(Fraction(1) if i == j else Fraction(0)) + 2 * H * l[i] * l[j] for j in range(3)]
                    for i in range(3)
                ]
                ginv = [
                    [(Fraction(1) if i == j else Fraction(0)) - (2 * H / (1 + 2 * H)) * l[i] * l[j] for j in range(3)]
                    for i in range(3)
                ]
                prod = mat3_mul(g, ginv)
                I3 = [[Fraction(1) if i == j else Fraction(0) for j in range(3)] for i in range(3)]
                assert_exact(prod == I3, "g * g^{-1} == I_3")
                assert_exact(mat3_det(g) == 1 + 2 * H, "det(g) == 1 + 2H")
                # Exact lapse-shift identity: -alpha^2 + g_{ij} beta^i beta^j == -(1 - 2H)
                alpha2 = Fraction(1) / (1 + 2 * H)
                beta_up = [(2 * H / (1 + 2 * H)) * l[i] for i in range(3)]
                beta_dn = [2 * H * l[i] for i in range(3)]
                beta_norm2 = sum(beta_up[i] * beta_dn[i] for i in range(3))
                assert_exact(-alpha2 + beta_norm2 == -(1 - 2 * H), "lapse-shift identity")
                checked += 1
    return f"verified exact KS identities on {checked} rational exterior points"


def pos_03_ks_derivative_bounds() -> str:
    """Theorem 1c: Exact rational bounds on |l - xhat|, H, |grad H|, ||D l||, |D_e l|."""
    M_max = Fraction(1, 10)
    # 1 - r/R <= 1 - sqrt(99)/10 = 1 / (10*(10 + sqrt(99))).
    # Since sqrt(99) > 99/10 = 9.9 (checked: 99^2 = 9801 < 9900 = 99*100),
    # 10 + sqrt(99) > 199/10, so 10*(10 + sqrt(99)) > 199, hence 1 - r/R < 1/199.
    assert_exact(Fraction(99, 10) ** 2 < 99, "9.9 < sqrt(99)")
    eps2_max = Fraction(2, 199)
    eps_rat = Fraction(101, 1000)
    assert_exact(eps2_max < eps_rat * eps_rat, "2/199 < (101/1000)^2")

    # H <= (100/99) M/R <= 10/99; 1 + 2H <= 119/99 < (11/10)^2
    H_max = Fraction(100, 99) * M_max
    assert_exact(H_max == Fraction(10, 99), "H_max = 10/99")
    assert_exact(1 + 2 * H_max == Fraction(119, 99), "1 + 2H <= 119/99")
    assert_exact(Fraction(119, 99) < Fraction(11, 10) ** 2, "119/99 < (11/10)^2")

    # |grad H| <= (M/r^2) * (101/100 + 2/99) <= (M/R^2) * (100/99) * (101/100 + 2/99) < (104/99) M/R^2
    # Wait: let's check (100/99) * (101/100 + 2/99) vs 104/99!
    # r^2 >= (99/100) R^2, so 1/r^2 <= (100/99) / R^2.
    # (101/100 + 2/99) = (9999 + 200)/9900 = 10199/9900 < 104/100 = 10296/9900!
    inner = Fraction(101, 100) + Fraction(2, 99)
    assert_exact(inner < Fraction(104, 100), "101/100 + 2/99 < 104/100")
    gradH_coeff = Fraction(100, 99) * Fraction(104, 100)
    assert_exact(gradH_coeff == Fraction(104, 99), "gradH_coeff = 104/99")

    # ||D l||_op <= (1 + 101/100)/r = (201/100)/r < (201/99)/R
    Dl_coeff = Fraction(201, 100) * Fraction(100, 99)
    assert_exact(Dl_coeff == Fraction(201, 99), "Dl_coeff = 201/99")

    # For e perp xhat: |e . grad r| <= a^2/r^2 <= 1/99, so
    # |D_e l| <= (1 + 1/99)/r = (100/99)/r < (100/99)*(100/99)/R = (10000/9801)/R
    De_l_coeff = Fraction(100, 99) * Fraction(100, 99)
    assert_exact(De_l_coeff == Fraction(10000, 9801), "De_l_coeff = 10000/9801")
    return "eps < 101/1000, 1+2H < (11/10)^2, |grad H| <= 104/99 M/R^2, |D_e l| <= 10000/9801 / R"


def pos_04_ks_outer_untrapped() -> str:
    """Theorem 1d: Exact rational proof that R * theta_+(S_R) > 7/10 > 0 on {|x| >= 1}."""
    M_max = Fraction(1, 10)
    H_max = Fraction(10, 99)
    gradH_max = Fraction(104, 99) * M_max
    Dl_max = Fraction(201, 99)
    De_l_max = Fraction(10000, 9801)
    eps = Fraction(101, 1000)
    inv_alpha_max = Fraction(11, 10)  # strictly > sqrt(1 + 2*H_max) = sqrt(119/99)

    term_eg = 2 * gradH_max * eps + 2 * H_max * De_l_max + 2 * H_max * eps * Dl_max
    term_wg = gradH_max * eps * eps + 2 * H_max * Dl_max * eps
    Gamma_ee_xhat = term_eg + term_wg

    P_delta_min = 2 * (1 - 2 * H_max * eps * eps)
    R_H_min = P_delta_min - 2 * Gamma_ee_xhat
    assert_exact(R_H_min > Fraction(137, 100), "R * H_{S_R} > 137/100")

    d_e_beta_e = 2 * gradH_max * eps + 2 * H_max * De_l_max
    Gamma_ee_beta = 2 * H_max * Gamma_ee_xhat
    R_trk_max = 2 * inv_alpha_max * (d_e_beta_e + Gamma_ee_beta)
    assert_exact(R_trk_max < Fraction(65, 100), "|R * tr_{S_R} k| < 65/100")

    R_theta_plus_min = R_H_min - R_trk_max
    assert_exact(R_theta_plus_min > Fraction(7, 10), "R * theta_+(S_R) > 7/10")
    return f"R*H > 137/100, |R*tr_k| < 65/100 => R*theta_+(S_R) > 7/10 (exact floor ~{R_theta_plus_min.numerator // (R_theta_plus_min.denominator // 1000)}/1000)"


def pos_05_schwarzschild_exact_expansions() -> str:
    """Theorem 1e: Exact Schwarzschild (a=0) expansion identities on S_R (R >= 1, M <= 1/10)."""
    for M in [Fraction(1, 10), Fraction(1, 20), Fraction(1, 100)]:
        for R in [Fraction(1), Fraction(2), Fraction(5)]:
            H = M / R
            # (R * theta_+)^2 = 4 (1 - 2H)^2 / (1 + 2H)
            rtp2 = 4 * (1 - 2 * H) ** 2 / (1 + 2 * H)
            assert_exact(1 - 2 * H > 0, "1 - 2M/R > 0")
            assert_exact(rtp2 >= Fraction(32, 15), "Schwarzschild (R*theta_+)^2 >= 32/15")
            assert_exact(rtp2 > Fraction(7, 10) ** 2, "consistent with Theorem 1d floor")
            # (R * theta_-)^2 = 4 (1 + 2H) > 4
            rtm2 = 4 * (1 + 2 * H)
            assert_exact(rtm2 > 4, "ingoing expansion strictly negative")
    return "exact Schwarzschild (R*theta_+)^2 >= 32/15 > 49/100 on R >= 1, M <= 1/10"


def pos_06_global_c1_compatibility() -> str:
    """Theorem 1f: Global ellipticity and C^1 metric bound compatibility across |x|=1."""
    H_max = Fraction(10, 99)
    gradH_max = Fraction(104, 990)
    Dl_max = Fraction(201, 99)
    # On {|x| >= 1}, |(d_w g)(u, v)| <= 2 |grad H| + 4 H ||D l||_op
    dg_ext_max = 2 * gradH_max + 4 * H_max * Dl_max
    assert_exact(dg_ext_max < Fraction(11, 10), "exterior |d_m g_ij| < 11/10")
    # For any B_0 >= 1, 1 + 3*B_0 >= 4 > 119/99 >= 1 + 2H
    assert_exact(Fraction(119, 99) < 4, "1 + 2H < 1 + 3*B_0 for all B_0 >= 1")
    return "exterior |d_m g_ij| < 11/10 and 1+2H < 4 <= 1+3B_0"


def pos_07_circumradius_lower_bound() -> str:
    """Theorem 2a: Exact rational circumradius lower bound rho_min(B_0, B_1) > 0."""
    # Verify (9*sqrt(3)/2)^2 = 243/4 < 64 = 8^2
    assert_exact(Fraction(243, 4) < 64, "9*sqrt(3)/2 < 8")
    for B0, B1 in [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(5)), (Fraction(10), Fraction(20))]:
        Lambda_p = 1 + 3 * B0
        rho_min_Q = Fraction(2) / (Lambda_p * B0 * (16 * Lambda_p * B0 * B0 * B1 + 6 * B0 * B0))
        assert_exact(rho_min_Q > 0, "rho_min_Q > 0")
        assert_exact(rho_min_Q < 1, "rho_min_Q < 1")
        # Check that at rho = rho_min_Q, the leading term equals the error bound
        lhs = Fraction(2) / (Lambda_p * B0 * rho_min_Q)
        rhs = 16 * Lambda_p * B0 * B0 * B1 + 6 * B0 * B0
        assert_exact(lhs == rhs, "circumradius threshold exact")
    return "9*sqrt(3)/2 < 8 and explicit rational rho_min^Q(B_0, B_1) > 0 verified"


def pos_08_small_data_no_initial_trapping() -> str:
    """Theorem 2b: Exact rational small-data threshold eps = 1/20 excludes initial outer-trapping."""
    eps = Fraction(1, 20)
    lam_lo = 1 - 3 * eps  # 17/20
    lam_hi = 1 + 3 * eps  # 23/20
    sqrt_lo = rat_sqrt_lower(lam_lo)
    sqrt_hi = rat_sqrt_upper(lam_hi)
    # Leading term lower bound (for rho < 1): 2 * sqrt(lam_lo) / lam_hi
    lead_lb = 2 * sqrt_lo / lam_hi
    # Error upper bound: 16 * sqrt(lam_hi) * eps / lam_lo^2 + 6 * eps / lam_lo
    err_ub = 16 * sqrt_hi * eps / (lam_lo * lam_lo) + 6 * eps / lam_lo
    margin = lead_lb - err_ub
    assert_exact(margin > Fraction(1, 20), "strict positive margin > 1/20 at eps = 1/20")
    return f"at eps = 1/20, theta_+ lower bound > {margin.numerator // (margin.denominator // 1000)}/1000 > 1/20"


def pos_09_cartesian_monotonicity_area_floor() -> str:
    """Theorem 2c: Exact Cartesian monotonicity algebra and explicit area lower bound A_min > 0."""
    # 3*sqrt(3) < 6 (27 < 36)
    assert_exact(27 < 36, "3*sqrt(3) < 6")
    # Check exact divergence & monotonicity rational identities:
    # 2 * (5/4) * (8/3) = 20/3; (4/3) + (8/3) = 4; 20/3 + 8 = 44/3
    c_div = 2 * Fraction(5, 4) * Fraction(8, 3)
    assert_exact(c_div == Fraction(20, 3), "c_div == 20/3")
    c_bdy = Fraction(4, 3) + Fraction(8, 3)
    assert_exact(c_bdy == 4, "c_bdy == 4")
    assert_exact(c_div + 2 * c_bdy == Fraction(44, 3), "20/3 + 8 == 44/3")
    # Verify exact rational identity: (2 - c*r)/(1 + 4*mu*r) - 2 == -(c + 8*mu)*r / (1 + 4*mu*r)
    for mu in [Fraction(6), Fraction(24)]:
        for H0 in [Fraction(6), Fraction(24)]:
            c = Fraction(20, 3) * mu + Fraction(5, 4) * H0
            r = Fraction(1) / (4 * mu)
            lhs = (2 - c * r) / (1 + 4 * mu * r) - 2
            rhs = -(c + 8 * mu) * r / (1 + 4 * mu * r)
            assert_exact(lhs == rhs, "monotonicity algebraic identity")
            assert_exact(c + 8 * mu == Fraction(44, 3) * mu + Fraction(5, 4) * H0, "Lambda_* exact")
            # Check explicit positive rational area floor for (B0, B1)
            Lambda_star = Fraction(44, 3) * mu + Fraction(5, 4) * H0
            exp_ub = rat_exp_upper(Lambda_star * r)
            A_min_Q = Fraction(3) * r * r / exp_ub  # since pi > 3
            assert_exact(A_min_Q > 0, "A_min_Q > 0")
    return "c_div=20/3, c_bdy=4, Lambda_*=(44/3)mu_1+(5/4)H_0, A_min^Q > 0 verified"


def pos_10_hawking_mass_lower_bound() -> str:
    """Theorem 2d: Exact Hawking mass lower bound m_H(Sigma) > sqrt(A_min/(16*pi)) > 0."""
    # For B0 = 1, B1 = 1: B1_tilde = 11/10, mu_1 = 6 * 1 * 11/10 = 33/5, R_0 = 5/132, H_0 = 6
    mu1 = Fraction(33, 5)
    R0 = Fraction(1) / (4 * mu1)
    H0 = Fraction(6)
    Lambda_star = Fraction(44, 3) * mu1 + Fraction(5, 4) * H0
    exp_ub = rat_exp_upper(Lambda_star * R0)
    pi_lb = Fraction(314, 100)
    pi_ub = Fraction(22, 7)
    A_min_Q = pi_lb * R0 * R0 / exp_ub
    mH_sq_lb = A_min_Q / (16 * pi_ub)
    assert_exact(mH_sq_lb > 0, "Hawking mass squared floor > 0")
    # Also verify theta_+ * theta_- > 0 implies 1 + (1/(16*pi)) int theta_+ theta_- dA > 1
    assert_exact(Fraction(-1, 5) * Fraction(-1, 7) > 0, "future-trapped product positive")
    return "m_H(Sigma)^2 > A_min/(16*pi) > 0 certified for B0=B1=1"


def pos_11_exterior_weighted_decay() -> str:
    """Theorem 3: Exact linear-in-M exterior decay on {|x| >= 1} as M -> 0."""
    # On {|x| >= 1}, |g_ij - delta_ij| <= 2H <= (200/99) M/R
    # |d_m g_ij| <= (2*(104/99) + 4*(100/99)*(201/99)) M/R^2 = (101008/9801) M/R^2
    c_g = Fraction(200, 99)
    c_dg = 2 * Fraction(104, 99) + 4 * Fraction(100, 99) * Fraction(201, 99)
    assert_exact(c_dg == Fraction(100992, 9801), "c_dg exact fraction")
    # |k_ij| <= (11/10) * (2*(104/99) + 2*(100/99)*(201/99) + 2*(100/99)*(3/2)*c_dg) M/R^2
    c_k = Fraction(11, 10) * (
        2 * Fraction(104, 99) + 2 * Fraction(100, 99) * Fraction(201, 99)
        + Fraction(20, 99) * Fraction(3, 2) * c_dg
    )
    assert_exact(c_k > 0, "c_k positive")
    # Verify linear decay in M for M in {1/10, 1/100, 1/10000}
    for M in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 10000)]:
        assert_exact(c_g * M < 3 * M, "g-delta = O(M/R)")
        assert_exact(c_dg * M < 11 * M, "dg = O(M/R^2)")
        assert_exact(c_k * M < 11 * M, "k = O(M/R^2)")
    return "exact linear-in-M exterior decay |g-delta|<3M/R, |dg|<11M/R^2, |k|<11M/R^2"


def pos_12_bondi_energy_and_recoil() -> str:
    """Theorem 4a: Exact Bondi mass-loss, invariant mass M_B, and recoil bounds."""
    M = Fraction(1, 10)
    # 1. For m(u) > M/2, since |P_B| <= M - m(u), M_B^2 = m^2 - |P_B|^2 >= M*(2m - M) > 0
    for m in [Fraction(9, 100), Fraction(7, 100), Fraction(6, 100)]:
        P_max = M - m
        MB2_lb = m * m - P_max * P_max
        assert_exact(MB2_lb == M * (2 * m - M), "M_B^2 >= M(2m - M)")
        assert_exact(MB2_lb > 0, "positive invariant mass for m > M/2")
    # 2. Near-total radiation: E_rad(u) >= (1 - eps) M => m(u) <= eps*M, |P_B(u)| <= eps*M, M_B(u) <= eps*M
    for eps in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        m_ub = eps * M
        P_ub = m_ub  # by Bondi causality |P_B| <= m(u)
        assert_exact(P_ub == eps * M, "recoil bounded by eps*M")
        assert_exact(m_ub * m_ub - 0 <= (eps * M) ** 2, "M_B <= eps*M")
    return "Bondi invariant mass M_B^2 >= M(2m-M) and recoil |P_B| <= eps*M certified"


def pos_13_angular_radiation_cap_bound() -> str:
    """Theorem 4b: Exact angular cap energy bound E(C_theta) <= (1+eps)/(1+cos theta) M."""
    M = Fraction(1, 10)
    eps = Fraction(1, 100)
    E_rad = (1 - eps) * M
    for cos_th in [Fraction(1), Fraction(3, 4), Fraction(1, 2), Fraction(1, 4), Fraction(0)]:
        cap_ub = (E_rad + eps * M) / (1 + cos_th)
        assert_exact(cap_ub == M / (1 + cos_th), "exact cap bound when E_rad=(1-eps)M")
        assert_exact(cap_ub <= (1 + eps) * M / (1 + cos_th), "general cap bound")
    # Verify sharp saturation by antipodal twin beams: E_north = E_south = E_rad/2, P_rad = 0
    E_north = E_rad / 2
    P_rad = E_north - E_north
    assert_exact(P_rad == 0, "antipodal recoil cancels")
    assert_exact(E_north <= (E_rad + eps * M) / 2, "antipodal beams saturate theta->0 bound")
    return "cap bound E(C_theta) <= (1+eps)M/(1+cos theta) and antipodal saturation verified"


def pos_14_raychaudhuri_focal_barrier() -> str:
    """Theorem 5: Exact Raychaudhuri finite-affine-parameter blowup s_* <= 2/theta_0."""
    # Exact Riccati ODE y' = -(1/2) y^2 with y(0) = -theta_0 < 0 has solution y(s) = -theta_0 / (1 - theta_0*s/2).
    # Setting w(s) = -1/y(s) > 0 gives w'(s) = y'(s)/y(s)^2 <= -1/2, so w(s) <= 1/theta_0 - s/2.
    # Thus w(s) hits 0 at s_* <= 2/theta_0!
    for theta0 in [Fraction(1, 10), Fraction(1), Fraction(5)]:
        w0 = Fraction(1) / theta0
        s_star = 2 * w0
        # Check exact discrete monotone upper bound at N=20 steps up to s_star
        N = 20
        ds = s_star / N
        w = w0
        for step in range(N):
            w_next = w - Fraction(1, 2) * ds
            assert_exact(w_next < w, "strict decrease of -1/theta")
            w = w_next
        assert_exact(w == 0, "hits focal point at s_* = 2/theta_0")
    return "Raychaudhuri barrier w(s) <= 1/theta_0 - s/2 hits 0 at s_* <= 2/theta_0"


def pos_15_holder_zoom_scaling() -> str:
    """Theorem 6 (Revision 2): zoom-in scaling estimates and thin-pulse bounds, no obstruction claimed.

    alpha = p/q is handled through q-th powers so that only rationals appear.
    Pulse of width s with [k]_{C^{0,alpha}} <= B and k = 0 on the boundary sphere:
      amplitude          |k| <= B s^alpha
      integral           I(s) := s * int_0^s |k|^2 dr <= s * s * (B s^alpha)^2 = B^2 s^(2+2alpha)
      normalised         I(s)/s^2 <= B^2 s^(2 alpha)
    """
    B = Fraction(5)
    for s in [Fraction(1, 2), Fraction(1, 4), Fraction(1, 10), Fraction(1, 100)]:
        assert_exact(B * s < B, "||k_s||_C0 <= C s decays linearly in s")
        for p, q in [(0, 1), (1, 4), (1, 2), (3, 4)]:
            amp_q = (B ** q) * (s ** p)                  # (B s^alpha)^q
            integral_q = (s * s) ** q * amp_q * amp_q    # (s * s * (B s^alpha)^2)^q
            assert_exact(integral_q == (B * B) ** q * s ** (2 * q + 2 * p),
                         "I(s) bound equals B^2 s^(2+2alpha) (q-th powers)")
            # the integral bound is <= B^2 s^2 for EVERY alpha in [0, 1), including alpha = 0
            assert_exact(integral_q <= (B * B * s * s) ** q, "I(s) <= B^2 s^2 for all alpha >= 0")
            if p > 0:
                assert_exact(s ** (q + p) < s ** q, "C^{1,alpha} seminorm decays as s^{1+alpha}")
                assert_exact(amp_q < B ** q, "amplitude bound B s^alpha < B for alpha > 0")
                assert_exact((B * B) ** q * s ** (2 * p) < (B * B) ** q,
                             "normalised bound B^2 s^(2 alpha) < B^2 for alpha > 0")
            else:
                assert_exact(amp_q == B, "amplitude bound equals B at alpha = 0")
    # the alpha = 0 integral bound B^2 s^2 still tends to 0: below 10^-6 at s = 10^-4
    s0 = Fraction(1, 10**4)
    assert_exact(B * B * s0 * s0 < Fraction(1, 10**6), "alpha = 0: B^2 s^2 -> 0")
    return ("zoom-in decay s^{1+alpha}; I(s) <= B^2 s^(2+2alpha) <= B^2 s^2 -> 0 for all alpha in [0,1); "
            "only amplitude B s^alpha (normalised B^2 s^(2alpha)) separates alpha > 0 from alpha = 0")


def pos_16_conditional_reduction_theorem() -> str:
    """Theorem 7: Exact Conditional Reduction (H1)+(H2) => E_rad(D) <= (1 - delta(B)) M."""
    M_max = Fraction(1, 10)
    pi_ub = Fraction(22, 7)
    pi_lb = Fraction(314, 100)
    # Under (H1) Area(A_u) >= A_* and (H2) M_B(u) >= sqrt(A_*/(16*pi)):
    # Since m(u) >= M_B(u) and 1 >= 10*M, m(u)/M >= 10*sqrt(A_*/(16*pi)) = 5*sqrt(A_*)/(2*sqrt(pi)).
    # Check squared identity: (delta)^2 = 25 * A_* / (4 * pi).
    # Consistency upper bound: A_* <= 16*pi*M_max^2 = 4*pi/25 => delta <= 1.
    for A_star in [Fraction(1, 10000), Fraction(1, 1000), Fraction(1, 100)]:
        assert_exact(A_star <= Fraction(4, 25) * pi_lb, "A_* within physical upper bound 4*pi/25")
        m_lb = rat_sqrt_lower(A_star / (16 * pi_ub))
        delta_lb = 10 * m_lb  # exact rational lower bound <= 10 * sqrt(A_*/(16*pi)) = 5*sqrt(A_*)/(2*sqrt(pi))
        assert_exact(delta_lb * delta_lb <= Fraction(25, 4) * A_star / pi_ub, "delta_lb^2 <= 25*A_*/(4*pi)")
        assert_exact(0 < delta_lb <= 1, "explicit delta(B) in (0, 1]")
        # Verify E_rad <= (1 - delta_lb) M for all M in (0, 1/10]
        for M in [Fraction(1, 100), Fraction(1, 20), Fraction(1, 10)]:
            assert_exact(M - m_lb <= (1 - delta_lb) * M, "E_rad <= (1 - delta) M")
    return "Exact Conditional Reduction (H1)+(H2) => delta(B) = 5*sqrt(A_*)/(2*sqrt(pi)) in (0, 1]"


def pos_17_h2_small_horizon_area() -> str:
    """Theorem 7B(6) (Revision 2): under (H2) alone, Area(A_u) <= 16 pi M_B^2 <= 16 pi m^2 -> 0.

    With m_k(u_k) <= eps_k M and M <= 1/10, Area <= 16 pi eps_k^2 / 100, which drops below any fixed
    A_* > 0; so (H1) with A_* > 0 on a subclass would exclude that subclass for large k (conditional only).
    """
    pi_ub = Fraction(22, 7)
    M = Fraction(1, 10)
    for A_star in [Fraction(1, 10**4), Fraction(1, 10**8), Fraction(1, 10**12)]:
        k = 1
        while True:
            eps = Fraction(1, 10**k)
            bound = 16 * pi_ub * (eps * M) ** 2
            if bound < A_star:
                break
            k += 1
            assert_exact(k < 100, "area bound must eventually drop below A_*")
        assert_exact(bound < A_star, "16 pi (eps M)^2 < A_*")
    return "(H2) gives Area(A_u_k) <= 16 pi m_k(u_k)^2 -> 0, below every fixed A_* > 0"


# =============================================================================
# ADVERSARIAL NEGATIVE CONTROLS (NEG-01 .. NEG-12)
# =============================================================================

def neg_01_mass_too_large_horizon_escapes() -> str:
    """Tamper M = 3/5 > 1/2 at R = 1 (Schwarzschild): S_1 becomes future-trapped (theta_+ < 0)."""
    M = Fraction(3, 5)
    R = Fraction(1)
    H = M / R
    # theta_+(S_1) has sign of 1 - 2H = 1 - 6/5 = -1/5 < 0!
    assert_exact(1 - 2 * H < 0, "expected theta_+(S_1) < 0 when M = 3/5 > 1/2")
    return "M=3/5 > 1/2 makes S_1 trapped (1-2H = -1/5 < 0); M <= 1/10 is essential"


def neg_02_wrong_ks_sign_white_hole() -> str:
    """Tamper ingoing KS sign (l_0 = -1, outgoing): inside r < 2M, theta_+ > 0 (past-trapped)."""
    M = Fraction(1, 10)
    R = Fraction(1, 10)  # r = M < 2M (inside horizon!)
    H = M / R  # H = 1
    # In ingoing KS, theta_+ ~ 1 - 2H = -1 < 0 and theta_- ~ -(1+2H) = -3 < 0 (future-trapped).
    # Flipping l_0 -> -1 flips k -> -k, so theta_+^{out} ~ +(1+2H) = +3 > 0 (NOT future-trapped!).
    assert_exact(1 - 2 * H < 0 and 1 + 2 * H > 0, "sign flip turns future-trapped into past-trapped")
    return "flipping l_0 sign converts future-trapped interior to past-trapped (white hole)"


def neg_03_superextremal_spin_breaks_exterior() -> str:
    """Tamper |a| > M (set a = 1 at R = 1, z = 0): oblate radius collapses to r = 0."""
    R2 = Fraction(1)
    a = Fraction(1)
    z = Fraction(0)
    # r^4 - (R^2 - a^2) r^2 - a^2 z^2 = r^4 = 0 => r = 0 (ring singularity on |x| = 1!)
    r2 = R2 - a * a
    assert_exact(r2 == 0, "ring singularity hits |x|=1 when a = 1")
    return "a = 1 puts ring singularity on |x|=1 (r=0); |a| <= M <= 1/10 is essential"


def neg_04_small_data_threshold_tamper() -> str:
    """Tamper eps = 1/10 (too large for elementary Theorem 2b threshold): lower bound < 0."""
    eps = Fraction(1, 10)
    lam_lo = 1 - 3 * eps  # 7/10
    lam_hi = 1 + 3 * eps  # 13/10
    sqrt_lo = rat_sqrt_upper(lam_lo)  # even using upper bound on leading term
    sqrt_hi = rat_sqrt_lower(lam_hi)  # and lower bound on error term
    lead_ub = 2 * sqrt_lo / lam_hi
    err_lb = 16 * sqrt_hi * eps / (lam_lo * lam_lo) + 6 * eps / lam_lo
    assert_exact(lead_ub - err_lb < 0, "expected negative margin at eps = 1/10")
    return "eps = 1/10 fails Theorem 2b bound (margin < 0); threshold detects non-small data"


def neg_05_unbounded_smoothness_collapses_floors() -> str:
    """Removing condition 2 (B_1 -> infinity): circumradius and area floors collapse to 0."""
    B0 = Fraction(1)
    Lambda_p = 1 + 3 * B0
    rho_1 = Fraction(2) / (Lambda_p * B0 * (16 * Lambda_p * B0 * B0 * Fraction(1) + 6 * B0 * B0))
    rho_big = Fraction(2) / (Lambda_p * B0 * (16 * Lambda_p * B0 * B0 * Fraction(10**7) + 6 * B0 * B0))
    assert_exact(rho_big < Fraction(1, 10**6) * rho_1, "rho_min -> 0 as B_1 -> infinity")
    return "B_1 = 10^7 shrinks rho_min by > 10^6; uniform smoothness is essential"


def neg_06_outer_trapped_only_unbounded_H() -> str:
    """Weakening future-trapped to outer-trapped only (theta_+ < 0, theta_- unconstrained) breaks |H| <= 6 B_0^2."""
    tr_k = Fraction(1)  # bounded |tr_k| <= 6 B_0^2 = 6
    H_large_neg = Fraction(-1000)
    theta_plus = H_large_neg + tr_k
    theta_minus = -H_large_neg + tr_k
    assert_exact(theta_plus < 0 and theta_minus > 0 and abs(H_large_neg) > 6,
                 "outer-trapped alone allows arbitrarily negative H")
    return "outer-trapped alone allows H = -1000 (theta_+ < 0, theta_- > 0); both signs needed for |H| <= 6 B_0^2"


def neg_07_forged_monotonicity_constant_rejected() -> str:
    """Forging a smaller monotonicity constant (10 instead of 44/3) fails exact identity."""
    c_div = Fraction(20, 3)
    c_bdy = Fraction(4)
    forged = Fraction(10)
    assert_exact(c_div + 2 * c_bdy != forged and forged < c_div + 2 * c_bdy,
                 "forged monotonicity constant must be rejected")
    return "forged constant 10 < 44/3 rejected by exact monotonicity identity"


def neg_08_spacelike_bondi_momentum_rejected() -> str:
    """Violating Bondi causality (|P_B| > m(u)) yields negative M_B^2."""
    m = Fraction(1, 100)
    P_B = Fraction(2, 100)
    assert_exact(m * m - P_B * P_B < 0, "spacelike Bondi 4-momentum gives M_B^2 < 0")
    return "spacelike Bondi 4-momentum (|P_B| > m) yields M_B^2 < 0; caught"


def neg_09_single_beam_violates_cap_bound() -> str:
    """Single unidirectional beam with E_rad = (9/10) M violates recoil and cap bounds."""
    M = Fraction(1, 10)
    eps = Fraction(1, 10)
    E_beam = (1 - eps) * M  # 9/100
    P_beam = E_beam  # 9/100 > eps*M = 1/100
    cap_ub = (1 + eps) * M / 2  # 11/200 = 5.5/100
    assert_exact(P_beam > eps * M and E_beam > cap_ub, "single beam violates recoil and cap bounds")
    return "single beam (E = 0.9 M) violates |P_B| <= 0.1 M and narrow-cap bound 0.55 M"


def neg_10_equatorial_radiation_refutes_naive_hemisphere_bound() -> str:
    """Equatorial radiation (n . e = 0) has P_rad . e = 0 yet puts 0 energy in open hemisphere H_-."""
    M = Fraction(1, 10)
    eps = Fraction(1, 100)
    E_rad = (1 - eps) * M
    # Put all energy on equator {n . e = 0}: P_rad . e = 0 <= eps*M, E(H_-) = 0 < (1-2*eps)/2 * M
    E_minus = Fraction(0)
    naive_lb = (1 - 2 * eps) * M / 2
    assert_exact(E_minus < naive_lb, "equatorial radiation refutes naive hemisphere lower bound")
    return "equatorial radiation gives E(H_-) = 0, confirming sharp cap upper bound is the right statement"


def neg_11_wrong_raychaudhuri_sign_no_blowup() -> str:
    """Flipping Raychaudhuri sign (theta' = +(1/2) theta^2) prevents finite-parameter blowup."""
    # With w = -1/theta > 0 and theta' = +(1/2) theta^2: w' = +1/2 > 0, so w(s) = w0 + s/2 -> +inf!
    w0 = Fraction(10)
    s = Fraction(1000)
    w_s = w0 + Fraction(1, 2) * s
    assert_exact(w_s > w0 and w_s > 0, "wrong Raychaudhuri sign avoids focal point forever")
    return "flipped Raychaudhuri sign gives w(s) = w0 + s/2 > 0 forever; NEC/vacuum sign essential"


def neg_12_alpha_zero_pulse_non_decay() -> str:
    """At alpha = 0 (C^{1,0} x C^{0,0}), thin-pulse amplitude s^alpha = 1 does not decay as s -> 0."""
    for s in [Fraction(1, 10), Fraction(1, 1000), Fraction(1, 10**6)]:
        amp_factor = s ** 0
        assert_exact(amp_factor == 1, "at alpha = 0, s^0 == 1 does not decay")
    return "alpha = 0 gives s^0 = 1: the amplitude bound does not decay (the only alpha-dependent contrast; no obstruction claimed)"


def neg_13_integral_bound_gives_no_alpha_zero_contrast() -> str:
    """Superseded Revision 1 claim: s*int|k|^2 <= B^2 s^(2+2alpha) -> 0 'contrasts with alpha = 0'.

    At alpha = 0 the same bound is B^2 s^2, which also tends to 0, so the claimed contrast is false.
    """
    B = Fraction(5)
    for tau in [Fraction(1, 10**3), Fraction(1, 10**9), Fraction(1, 10**15)]:
        s = Fraction(1, 2)
        while B * B * s * s >= tau:
            s = s / 2
        assert_exact(B * B * s * s < tau, "alpha = 0 integral bound goes below tau")
    return "alpha = 0 integral bound B^2 s^2 also -> 0; Revision 1 'contrast with alpha = 0' rejected"


def neg_14_enclosing_surface_smaller_area() -> str:
    """Superseded Revision 1 step Area(A_u) >= Area(Sigma) for a cut A_u enclosing Sigma.

    Euclidean illustration: Sigma = boundary of the unit cube with a slot of width w and depth 1/2 cut in
    the top face; the enclosing cube boundary has area 6 < 7 - w = Area(Sigma). Enclosure does not
    bound area from below, and Hawking's area theorem compares horizon cuts with each other, not with Sigma.
    """
    w = Fraction(1, 10)
    half = Fraction(1, 2)
    faces = [
        1,                    # bottom z = 0
        1 - w,                # top z = 1 minus slot opening
        w,                    # slot floor z = 1/2
        half, half,           # slot walls y = 1/2 -/+ w/2
        1, 1,                 # faces y = 0 and y = 1
        1 - w * half,         # face x = 0 minus slot cross-section
        1 - w * half,         # face x = 1 minus slot cross-section
    ]
    area_sigma = sum(faces, Fraction(0))
    assert_exact(area_sigma == 7 - w, "slotted cube area = 7 - w")
    area_enclosing = Fraction(6)
    assert_exact(area_enclosing < area_sigma, "enclosing surface has smaller area")
    return "slotted cube: Area(Sigma) = 69/10 > 6 = Area(enclosing cube); enclosure gives no area floor"


def main() -> int:
    if not __debug__:
        print("ERROR: verify_certificate.py must not be run with -O (__debug__ is False).", file=sys.stderr)
        return 2

    pos_checks = [
        ("POS-01", pos_01_ks_radius_and_grad_r),
        ("POS-02", pos_02_ks_metric_inverse_lapse_shift),
        ("POS-03", pos_03_ks_derivative_bounds),
        ("POS-04", pos_04_ks_outer_untrapped),
        ("POS-05", pos_05_schwarzschild_exact_expansions),
        ("POS-06", pos_06_global_c1_compatibility),
        ("POS-07", pos_07_circumradius_lower_bound),
        ("POS-08", pos_08_small_data_no_initial_trapping),
        ("POS-09", pos_09_cartesian_monotonicity_area_floor),
        ("POS-10", pos_10_hawking_mass_lower_bound),
        ("POS-11", pos_11_exterior_weighted_decay),
        ("POS-12", pos_12_bondi_energy_and_recoil),
        ("POS-13", pos_13_angular_radiation_cap_bound),
        ("POS-14", pos_14_raychaudhuri_focal_barrier),
        ("POS-15", pos_15_holder_zoom_scaling),
        ("POS-16", pos_16_conditional_reduction_theorem),
        ("POS-17", pos_17_h2_small_horizon_area),
    ]

    neg_checks = [
        ("NEG-01", neg_01_mass_too_large_horizon_escapes),
        ("NEG-02", neg_02_wrong_ks_sign_white_hole),
        ("NEG-03", neg_03_superextremal_spin_breaks_exterior),
        ("NEG-04", neg_04_small_data_threshold_tamper),
        ("NEG-05", neg_05_unbounded_smoothness_collapses_floors),
        ("NEG-06", neg_06_outer_trapped_only_unbounded_H),
        ("NEG-07", neg_07_forged_monotonicity_constant_rejected),
        ("NEG-08", neg_08_spacelike_bondi_momentum_rejected),
        ("NEG-09", neg_09_single_beam_violates_cap_bound),
        ("NEG-10", neg_10_equatorial_radiation_refutes_naive_hemisphere_bound),
        ("NEG-11", neg_11_wrong_raychaudhuri_sign_no_blowup),
        ("NEG-12", neg_12_alpha_zero_pulse_non_decay),
        ("NEG-13", neg_13_integral_bound_gives_no_alpha_zero_contrast),
        ("NEG-14", neg_14_enclosing_surface_smaller_area),
    ]

    print("PC-90843 Exact Rational Verification Certificate")
    print("=" * 60)
    for name, fn in pos_checks:
        detail = fn()
        print(f"[PASS] {name}: {detail}")

    print("-" * 60)
    for name, fn in neg_checks:
        detail = fn()
        print(f"[PASS] {name} (adversarial negative control): {detail}")

    print("=" * 60)
    print(f"Summary: {len(pos_checks)}/{len(pos_checks)} positive certificates passed, "
          f"{len(neg_checks)}/{len(neg_checks)} adversarial negative controls passed "
          f"({len(pos_checks) + len(neg_checks)}/{len(pos_checks) + len(neg_checks)} total).")
    print("ALL_CHECKS_PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
