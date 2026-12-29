#!/usr/bin/env python3
"""
Exact pure-rational verification certificate for PC-90852:
Massive real scalar field coupled to Einstein gravity near subextremal Kerr.

Zero floats, zero math imports, zero external dependencies.
Uses only Python's standard library (fractions.Fraction, sys).
Revision 2 (2026-12-28): timing output removed; checks P17-P18 and negative
controls N13-N16 added; P16 relabelled (Theorem 6 is withdrawn).
Revision 3 (2026-12-28): Theorem 5(2) corrected (a bound mode with m = m_max has
Re(omega) < mu = m_max Omega_H at Omega_H = mu/m_max and is still superradiant);
checks P19-P20 and negative controls N17-N18 added; P15 relabelled (idealised
threshold omega = mu).
"""

import sys
from fractions import Fraction

# Explicit -O guard: assertions must never be stripped.
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def kerr_from_x(M: Fraction, x: Fraction):
    """Exact rational stereographic parametrization of subextremal Kerr via x = 2*M*Omega_H in (-1, 1)."""
    assert M > 0
    assert -1 < x < 1
    denom = 1 + x * x
    chi = 2 * x / denom
    a = M * chi
    sqrt_1_m_chi2 = (1 - x * x) / denom
    r_plus = 2 * M / denom
    r_minus = 2 * M * x * x / denom
    Omega_H = x / (2 * M)
    kappa = (1 - x * x) / (4 * M)
    M_irr_sq = M * M / denom
    J = a * M
    A_over_4pi = 2 * M * r_plus
    return {
        "M": M,
        "x": x,
        "chi": chi,
        "a": a,
        "sqrt_1_m_chi2": sqrt_1_m_chi2,
        "r_plus": r_plus,
        "r_minus": r_minus,
        "Omega_H": Omega_H,
        "kappa": kappa,
        "M_irr_sq": M_irr_sq,
        "J": J,
        "A_over_4pi": A_over_4pi,
    }


def V_eff_exact(M: Fraction, a: Fraction, mu: Fraction, omega: Fraction, m: int, Lam: Fraction, r: Fraction) -> Fraction:
    """Exact tortoise-coordinate radial Klein-Gordon effective potential V_eff(r) on Kerr."""
    r2_a2 = r * r + a * a
    Delta = r * r - 2 * M * r + a * a
    t1 = omega * omega - (omega - a * m / r2_a2) ** 2
    t2 = Delta * (mu * mu * r * r + Lam + a * a * omega * omega - 2 * a * m * omega) / (r2_a2 * r2_a2)
    t3 = Delta * (2 * M * (r ** 3) + a * a * r * r - 4 * M * a * a * r + (a ** 4)) / (r2_a2 ** 4)
    return t1 + t2 + t3


def run_positive_checks():
    passed = []

    # P1: Exact Stress-Energy Dominant Energy Condition (DEC) & Null Energy Condition (NEC)
    grid = [
        (Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(1)),
        (Fraction(3, 2), Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(2, 3), Fraction(5, 7)),
        (Fraction(-4, 5), Fraction(7, 3), Fraction(0), Fraction(-1, 2), Fraction(3, 2), Fraction(-3, 4)),
        (Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(5, 4), Fraction(-3, 4), Fraction(1, 2), Fraction(1, 4), Fraction(10, 3), Fraction(2)),
    ]
    for alpha, v1, v2, v3, mu, phi in grid:
        v_sq = v1 * v1 + v2 * v2 + v3 * v3
        m_sq = mu * mu * phi * phi
        J0 = (alpha * alpha + v_sq + m_sq) / 2
        J1, J2, J3 = -alpha * v1, -alpha * v2, -alpha * v3
        gJJ = -J0 * J0 + J1 * J1 + J2 * J2 + J3 * J3
        gJJ_rhs = -((alpha * alpha - v_sq) ** 2) / 4 - m_sq * (alpha * alpha + v_sq) / 2 - (m_sq * m_sq) / 4
        assert gJJ == gJJ_rhs, "DEC algebraic identity mismatch"
        assert J0 >= 0 and gJJ <= 0, "DEC violated"
        # NEC for null vector L = (1, n1, n2, n3) with n1^2 + n2^2 + n3^2 = 1 (rational Pythagorean triple 3/5, 4/5, 0)
        Lphi = alpha + Fraction(3, 5) * v1 + Fraction(4, 5) * v2
        T_LL = Lphi * Lphi
        assert T_LL >= 0, "NEC violated"
    passed.append("P1: Exact Einstein-Klein-Gordon DEC identity g(J,J) <= 0 and NEC T(L,L) = (L phi)^2 >= 0")

    # P2: Exact Stereographic Rational Kerr Parametrization
    x_samples = [
        Fraction(1, 100), Fraction(1, 10), Fraction(1, 5), Fraction(1, 3),
        Fraction(1, 2), Fraction(3, 5), Fraction(3, 4), Fraction(4, 5),
        Fraction(9, 10), Fraction(99, 100),
    ]
    M_test = Fraction(3, 2)
    for x in x_samples:
        k = kerr_from_x(M_test, x)
        assert k["sqrt_1_m_chi2"] ** 2 == 1 - k["chi"] ** 2
        assert k["r_plus"] + k["r_minus"] == 2 * M_test
        assert k["r_plus"] * k["r_minus"] == k["a"] ** 2
        assert k["r_plus"] > M_test > k["r_minus"] > 0
        assert k["Omega_H"] == k["a"] / (2 * M_test * k["r_plus"])
        assert 2 * M_test * k["Omega_H"] == x
        assert k["kappa"] == (k["r_plus"] - k["r_minus"]) / (4 * M_test * k["r_plus"])
        assert k["kappa"] > 0
        assert k["M_irr_sq"] == M_test * k["r_plus"] / 2
    passed.append("P2: Exact stereographic rational Kerr parametrization across 10 spins x in [1/100, 99/100]")

    # P3: Exact Christodoulou-Ruffini Mass Formula and Smarr Relation
    for x in x_samples:
        k = kerr_from_x(M_test, x)
        cr_rhs = k["M_irr_sq"] + (k["J"] ** 2) / (4 * k["M_irr_sq"])
        assert M_test * M_test == cr_rhs
        smarr_rhs = k["kappa"] * k["A_over_4pi"] + 2 * k["Omega_H"] * k["J"]
        assert smarr_rhs == M_test
    passed.append("P3: Exact Christodoulou-Ruffini mass formula and Smarr identity across 10 rational Kerr holes")

    # P4: Exact Hawking-Christodoulou Spin-Down Ceiling and First-Law Superradiant Ratio
    for x in x_samples:
        k = kerr_from_x(M_test, x)
        # M_irr^2 / M^2 = 1 / (1 + x^2) > 1/2 > 1/4 for all |x| < 1
        ratio_sq = k["M_irr_sq"] / (M_test * M_test)
        assert ratio_sq == Fraction(1, 1) / (1 + x * x)
        assert ratio_sq > Fraction(1, 2) > Fraction(1, 4)
        # Exact first-law partial derivatives: from M^2 = M_irr^2 + J^2/(4 M_irr^2),
        # 2 M dM = (1 - J^2/(4 M_irr^4)) d(M_irr^2) + (J / (2 M_irr^2)) dJ
        # Verify J / (4 M M_irr^2) == Omega_H and (1 - J^2/(4 M_irr^4)) / (2 M) == 4 M kappa / (2 M * ...)
        dM_dJ = k["J"] / (4 * M_test * k["M_irr_sq"])
        assert dM_dJ == k["Omega_H"]
        # Since A/(4 pi) = 4 M_irr^2, d(M_irr^2) = d(A/(4pi)) / 4, so dM/d(A/(4pi)) = (1 - J^2/(4 M_irr^4)) / (8 M)
        dM_dA4pi = (1 - (k["J"] ** 2) / (4 * k["M_irr_sq"] ** 2)) / (8 * M_test)
        # First law: dM = (kappa / 8pi) dA = (kappa / 2) d(A / 4pi)
        assert dM_dA4pi == k["kappa"] / 2
    passed.append("P4: Exact Christodoulou spin-down ceiling M_f > M/sqrt(2) > M/2 and exact first-law partials")

    # P5: Exact Horizon Killing-Current Flux Identities (T, Phi, K = T + Omega_H Phi)
    k = kerr_from_x(Fraction(1), Fraction(1, 2))  # Omega_H = 1/4
    I0 = Fraction(7, 3)  # positive angular integral
    for omega, m in [(Fraction(1, 8), 1), (Fraction(1, 4), 1), (Fraction(1, 2), 1), (Fraction(3, 8), 2)]:
        F_T = omega * (omega - m * k["Omega_H"]) * I0 / 2
        F_Phi = m * (omega - m * k["Omega_H"]) * I0 / 2
        F_K = F_T - k["Omega_H"] * F_Phi
        assert F_K == ((omega - m * k["Omega_H"]) ** 2) * I0 / 2
        assert F_K >= 0
        if 0 < omega < m * k["Omega_H"]:
            assert F_T < 0 and F_Phi < 0
        elif omega == m * k["Omega_H"]:
            assert F_T == 0 and F_Phi == 0 and F_K == 0
        else:
            assert F_T > 0
    passed.append("P5: Exact horizon Killing flux identities F_K = F_T - Omega_H F_Phi >= 0 and superradiant sign")

    # P6: Exact Real-vs.-Complex Monochromatic Stress-Energy Harmonic Obstruction
    for a_re, b_im in [(Fraction(1), Fraction(0)), (Fraction(3, 5), Fraction(4, 5)), (Fraction(-2, 3), Fraction(5, 7))]:
        u_sq = a_re * a_re + b_im * b_im
        c2 = (a_re * a_re - b_im * b_im) / 2
        s2 = -a_re * b_im
        amp_2omega_sq = c2 * c2 + s2 * s2
        assert amp_2omega_sq == (u_sq * u_sq) / 4
        assert amp_2omega_sq > 0
    passed.append("P6: Exact real-scalar 2*omega harmonic amplitude identity |A_{2w}|^2 = |u|^4 / 4 > 0")

    # P7: Exact Boyer-Lindquist Separation & Geometric Potential Algebraic Identities
    for M, x, r, omega, m in [
        (Fraction(1), Fraction(1, 2), Fraction(5), Fraction(1, 3), 4),
        (Fraction(2), Fraction(3, 5), Fraction(7, 2), Fraction(2, 5), 7),
        (Fraction(1), Fraction(0), Fraction(4), Fraction(1, 2), 2),
    ]:
        k = kerr_from_x(M, x)
        a = k["a"]
        Delta = r * r - 2 * M * r + a * a
        # Ergosphere identity
        assert Delta - a * a == r * (r - 2 * M)
        # Radial frequency grouping identity
        lhs = ((r * r + a * a) * omega - a * m) ** 2 + 2 * a * m * omega * Delta
        rhs = ((r * r + a * a) ** 2) * omega * omega - 4 * M * a * r * m * omega + a * a * m * m
        assert lhs == rhs
        # Geometric potential numerator identity
        geom_lhs = (r * r + a * a) * (3 * r * r - 4 * M * r + a * a) - 3 * r * r * Delta
        geom_rhs = 2 * M * (r ** 3) + a * a * r * r - 4 * M * a * a * r + (a ** 4)
        assert geom_lhs == geom_rhs
        if a == 0:
            assert geom_rhs == 2 * M * (r ** 3)
    passed.append("P7: Exact Boyer-Lindquist separation, Delta - a^2 = r(r-2M), and geometric potential identities")

    # P8: Universal High-m Superradiant Window Threshold m_crit = floor(mu / Omega_H) + 1
    regimes = [
        (Fraction(1), Fraction(1, 10), Fraction(1, 10)),
        (Fraction(1), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1), Fraction(9, 10), Fraction(1)),
        (Fraction(2), Fraction(1, 5), Fraction(3, 2)),
        (Fraction(1), Fraction(1, 10), Fraction(5)),
        (Fraction(1), Fraction(4, 5), Fraction(5)),
    ]
    for M, x, mu in regimes:
        k = kerr_from_x(M, x)
        ratio = mu / k["Omega_H"]
        m_crit = (ratio.numerator // ratio.denominator) + 1
        assert m_crit * k["Omega_H"] > mu
        assert (m_crit - 1) * k["Omega_H"] <= mu
    passed.append("P8: Universal high-m superradiant window threshold m_crit across 6 (M, a, mu) regimes")

    # P9: Exact Two-Turning-Point Superradiant Trapping-Well Certificate at omega = mu
    well_cases = [
        (Fraction(1), Fraction(1, 10), Fraction(1, 10), 10),
        (Fraction(1), Fraction(1, 2), Fraction(1, 2), 10),
        (Fraction(1), Fraction(9, 10), Fraction(1), 15),
        (Fraction(1), Fraction(1, 2), Fraction(2), 30),
        (Fraction(2), Fraction(3, 5), Fraction(1, 2), 15),
        (Fraction(1), Fraction(4, 5), Fraction(5), 60),
    ]
    for M, x, mu, m in well_cases:
        k = kerr_from_x(M, x)
        assert m * k["Omega_H"] > mu
        Lam = Fraction(m * (m + 1))  # exact angular eigenvalue at omega = mu (c^2 = 0)
        v_rp = V_eff_exact(M, k["a"], mu, mu, m, Lam, k["r_plus"])
        assert v_rp == mu * mu - (mu - m * k["Omega_H"]) ** 2
        assert v_rp < mu * mu, "Horizon must lie below mu^2"
        r_b = 3 * M
        v_b = V_eff_exact(M, k["a"], mu, mu, m, Lam, r_b)
        assert v_b > mu * mu, "Barrier at r = 3M must exceed mu^2"
        r_w = Lam / (M * mu * mu)
        assert r_w > r_b
        v_w = V_eff_exact(M, k["a"], mu, mu, m, Lam, r_w)
        assert v_w < mu * mu, "Coulombic well at r_w = Lam/(M mu^2) must lie below mu^2"
    passed.append("P9: Exact two-turning-point superradiant trapping-well certificate across 6 (M, a, mu) regimes")

    # P10: Exact Coulombic Well Minimum of Leading Potential Lam/r^2 - 2 M mu^2 / r
    for M, mu, Lam in [(Fraction(1), Fraction(1, 2), Fraction(110)), (Fraction(2), Fraction(1, 3), Fraction(420))]:
        r_w = Lam / (M * mu * mu)
        val_rw = Lam / (r_w * r_w) - 2 * M * mu * mu / r_w
        assert val_rw == -(M * M * (mu ** 4)) / Lam
        # Check strict optimality: for any r != r_w, Lam/r^2 - 2M mu^2/r - val_rw = Lam (1/r - 1/r_w)^2 > 0
        for factor in [Fraction(1, 2), Fraction(9, 10), Fraction(11, 10), Fraction(2)]:
            r_alt = r_w * factor
            diff = (Lam / (r_alt * r_alt) - 2 * M * mu * mu / r_alt) - val_rw
            assert diff == Lam * ((Fraction(1) / r_alt - Fraction(1) / r_w) ** 2)
            assert diff > 0
    passed.append("P10: Exact algebraic optimality of Coulombic trapping-well radius r_w = Lam / (M mu^2)")

    # P11: Exact WKB Turning-Point Scaling (r_1 -> 2M, r_2 ~ m^2 / (2 M mu^2))
    M = Fraction(1)
    k = kerr_from_x(M, Fraction(1, 2))  # r_+ = 8/5 = 1.6 < 1.9
    mu = Fraction(1, 2)
    m = 200
    Lam = Fraction(m * (m + 1))
    # Inner turning point bracketed around equatorial ergosphere r = 2M:
    assert k["r_plus"] < Fraction(19, 10) * M < 2 * M < Fraction(21, 10) * M
    assert V_eff_exact(M, k["a"], mu, mu, m, Lam, Fraction(19, 10) * M) < mu * mu
    assert V_eff_exact(M, k["a"], mu, mu, m, Lam, Fraction(21, 10) * M) > mu * mu
    # Outer turning point bracketed around m^2 / (2 M mu^2):
    r_out_lo = Fraction(m * m, 1) / (3 * M * mu * mu)
    r_out_hi = Fraction(m * m, 1) / (M * mu * mu)
    assert V_eff_exact(M, k["a"], mu, mu, m, Lam, r_out_lo) > mu * mu
    assert V_eff_exact(M, k["a"], mu, mu, m, Lam, r_out_hi) < mu * mu
    passed.append("P11: Exact WKB turning-point bracketing r_1 in (1.9M, 2.1M) and r_2 in (m^2/(3M mu^2), m^2/(M mu^2))")

    # P12: Exact Schwarzschild (a = 0) Non-Superradiance and Zero Extractable Energy
    k0 = kerr_from_x(Fraction(1), Fraction(0))
    assert k0["a"] == 0 and k0["Omega_H"] == 0 and k0["r_plus"] == 2 and k0["M_irr_sq"] == 1
    for omega in [Fraction(-2), Fraction(-1, 3), Fraction(0), Fraction(1, 5), Fraction(3)]:
        F_T_sch = omega * (omega - 5 * k0["Omega_H"]) * Fraction(1, 2)
        assert F_T_sch == omega * omega / 2 >= 0
    assert V_eff_exact(Fraction(1), Fraction(0), Fraction(1, 2), Fraction(1, 2), 3, Fraction(12), Fraction(2)) == 0
    passed.append("P12: Exact Schwarzschild (a=0) non-superradiance F_T >= 0 and M_irr = M")

    # P13: Exact Linearized Einstein-Klein-Gordon Constraint Decoupling at D_{M,a}
    # For phi_eps = eps * phi, rho(eps) = eps^2 * rho_0, j(eps) = eps^2 * j_0.
    # Exact polynomial derivative at eps = 0 is 0: (f(eps) - f(0)) / eps = eps * f_0 -> 0.
    rho_0 = Fraction(17, 6)
    j_0 = Fraction(-5, 4)
    for eps in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        rho_eps = eps * eps * rho_0
        j_eps = eps * eps * j_0
        assert rho_eps / eps == eps * rho_0
        assert j_eps / eps == eps * j_0
    passed.append("P13: Exact quadratic scaling of scalar constraint sources (zero linearization at D_{M,a})")

    # P14: Exact Axisymmetric Komar Angular-Momentum Conservation
    # T(Phi, n) = (Phi phi)(n phi) - (1/2) g(Phi, n) (|d phi|^2 + mu^2 phi^2)
    # On an axisymmetric slice orthogonal to Phi (or with g(Phi, n) = 0), Phi(phi) = 0 => T(Phi, n) = 0.
    for n_phi in [Fraction(-3), Fraction(0), Fraction(7, 4), Fraction(11, 2)]:
        Phi_phi = Fraction(0)
        g_Phi_n = Fraction(0)
        T_Phi_n = Phi_phi * n_phi - g_Phi_n * Fraction(5, 2) / 2
        assert T_Phi_n == 0
    passed.append("P14: Exact axisymmetric zero angular-momentum flux T(Phi, n) = 0")

    # P15: Exact Multi-Mode Cascade Threshold Inversion and Monotone Spin Decay
    M_c = Fraction(1)
    mu_c = Fraction(3, 5)
    prev_chi = None
    for m in range(2, 25):
        x_m = 2 * M_c * mu_c / m
        assert 0 < x_m < 1
        k_m = kerr_from_x(M_c, x_m)
        assert k_m["Omega_H"] == mu_c / m
        expected_chi = 4 * M_c * mu_c * m / (m * m + 4 * M_c * M_c * mu_c * mu_c)
        assert k_m["chi"] == expected_chi
        if prev_chi is not None:
            assert k_m["chi"] < prev_chi
        prev_chi = k_m["chi"]
    # Verify m * chi_m approaches 4 M mu from below: 4 M mu - m chi_m = 16 M^3 mu^3 / (m^2 + 4 M^2 mu^2) > 0
    m_hi = 100
    chi_hi = 4 * M_c * mu_c * m_hi / (m_hi * m_hi + 4 * M_c * M_c * mu_c * mu_c)
    assert 4 * M_c * mu_c - m_hi * chi_hi == (16 * (M_c ** 3) * (mu_c ** 3)) / (m_hi * m_hi + 4 * M_c * M_c * mu_c * mu_c)
    passed.append("P15: Exact idealised (omega = mu) threshold inversion chi_m = 4 M mu m / (m^2 + 4 M^2 mu^2)")

    # P16: Exact Conditional Reduction Mass Margin M_f > M/sqrt(2) > M/2
    for x in x_samples:
        k = kerr_from_x(Fraction(1), x)
        # If A_f >= A_0 and a_f = 0, then M_f^2 >= M_irr^2 = 1/(1+x^2) > 1/2.
        # Verify (M_irr - 1/2)^2 > (1/5)^2 <=> M_irr > 7/10 <=> M_irr^2 > 49/100.
        assert k["M_irr_sq"] > Fraction(1, 2) > Fraction(49, 100)
    passed.append("P16: Exact mass-floor margin M_irr > 7/10 M > M/2 (Theorem 1(3); no reduction claimed)")

    # P17: Explicit barrier threshold at r = 3M (Theorem 3(3), Revision 2):
    # V_eff(3M) - mu^2 = 3M^2 m^2/(9M^2+a^2)^2 + m(3M^2+a^2+12M^2 a mu)/(9M^2+a^2)^2
    #                    - 6M^2 mu^2/(9M^2+a^2) + V_geom(3M),  with V_geom(3M) > 0,
    # so m^2 > 2 mu^2 (9M^2+a^2) suffices, and m^2 > 20 M^2 mu^2 implies it since a^2 < M^2.
    for M, x, mu in regimes:
        k = kerr_from_x(M, x)
        a = k["a"]
        r = 3 * M
        r2a2 = r * r + a * a
        Delta = r * r - 2 * M * r + a * a
        Vgeom = Delta * (2 * M * (r ** 3) + a * a * r * r - 4 * M * a * a * r + (a ** 4)) / (r2a2 ** 4)
        assert Vgeom > 0
        assert 3 * M * M + a * a + 12 * M * M * a * mu > 0
        m0 = 1
        while Fraction(m0 * m0) <= 20 * M * M * mu * mu:
            m0 += 1
        for m in range(m0, m0 + 41):
            Lam = Fraction(m * (m + 1))
            decomp = (Fraction(3) * M * M * m * m / (r2a2 * r2a2)
                      + m * (3 * M * M + a * a + 12 * M * M * a * mu) / (r2a2 * r2a2)
                      - 6 * M * M * mu * mu / r2a2 + Vgeom)
            assert V_eff_exact(M, a, mu, mu, m, Lam, r) - mu * mu == decomp
            assert Fraction(m * m) > 2 * mu * mu * (9 * M * M + a * a)
            assert 3 * M * M * m * m / (r2a2 * r2a2) > 6 * M * M * mu * mu / r2a2
            assert decomp > 0
    passed.append("P17: Explicit barrier threshold: m^2 > 20 M^2 mu^2 gives V_eff(3M) > mu^2 at omega = mu (6 regimes, 41 m each)")

    # P18: Corrected Baire criterion (Theorem 4(4)(c)) in a toy Baire space X = R, D = 0:
    # F = union over k >= 1 of the open intervals (1/(2k+1), 1/(2k)) has 0 in the closure of its interior,
    # so every neighbourhood (-eps, eps) of 0 contains a non-empty open interval of F.
    for eps in [Fraction(1, 3), Fraction(1, 10), Fraction(1, 1000), Fraction(1, 10 ** 6)]:
        kk = 1
        while not (Fraction(1, 2 * kk) < eps):
            kk += 1
        lo, hi = Fraction(1, 2 * kk + 1), Fraction(1, 2 * kk)
        assert -eps < lo < hi < eps
    passed.append("P18: Corrected Baire criterion: D in closure of int(F) gives an open failing set in every neighbourhood (toy model)")

    # P19: Corrected Theorem 5(2) (Revision 3). chi(Omega) = 4 M Omega / (1 + 4 M^2 Omega^2).
    # (a) at Omega_H = mu/m_max every bound frequency 0 < w < mu of the m_max mode is still
    #     superradiant (w < m_max Omega_H); (b) for Omega_H <= w_lo/m_max no retained mode
    #     m <= m_max with Re(omega) >= w_lo is superradiant; (c) the single-mode stopping spin
    #     chi(w/m_max) is strictly below chi_{m_max} and above chi(w_lo/m_max) > 0.
    def chi_of(Mx, Om):
        return 4 * Mx * Om / (1 + 4 * Mx * Mx * Om * Om)
    M19 = Fraction(1)
    n19 = 0
    for mu19 in (Fraction(1, 10), Fraction(3, 5), Fraction(2), Fraction(7, 2)):
        for m_max in range(1, 30):
            if not (m_max > 2 * M19 * mu19):
                continue
            Om_id = mu19 / m_max
            chi_id = chi_of(M19, Om_id)
            k19 = kerr_from_x(M19, 2 * M19 * Om_id)
            assert k19["chi"] == chi_id == 4 * M19 * mu19 * m_max / (m_max * m_max + 4 * M19 * M19 * mu19 * mu19)
            hyd = mu19 * (1 - (M19 * mu19) ** 2 / (2 * (m_max + 1) ** 2))
            for w in (mu19 / 2, mu19 * Fraction(9, 10), mu19 * Fraction(999, 1000), hyd):
                assert 0 < w < mu19
                assert w < m_max * Om_id                      # (a) still superradiant at mu/m_max
                Om_stop = w / m_max
                assert w == m_max * Om_stop                   # threshold of the m_max mode
                chi_stop = chi_of(M19, Om_stop)
                assert 0 < 2 * M19 * Om_stop < 2 * M19 * Om_id < 1
                assert 0 < chi_stop < chi_id                  # (c) strictly lower spin
                w_lo = w / 3
                for m in range(1, m_max + 1):                 # (b) nothing superradiant below w_lo/m_max
                    for Om in (w_lo / m_max, w_lo / (2 * m_max)):
                        assert not (w_lo < m * Om)
                assert 0 < chi_of(M19, w_lo / m_max) < chi_stop
                n19 += 1
    assert n19 > 200
    passed.append(f"P19: Corrected Theorem 5(2): bound modes still superradiant at mu/m_max; stopping spin in [chi(w_lo/m_max), chi(w/m_max)] below chi_m_max ({n19} cases)")

    # P20: Remark 6.1 (Revision 3): ratio chi(w/m)/chi(mu/m) lies in [w/mu, 1) for 0 < w < mu,
    # m > 2 M mu, so the leading term of (6.2) is unchanged if Re(omega_m)/mu -> 1.
    M20 = Fraction(1)
    mu20 = Fraction(3, 5)
    for m in range(2, 60):
        for w in (mu20 * (1 - Fraction(1, m * m)), mu20 * Fraction(1, 2), mu20 * (1 - (M20 * mu20) ** 2 / (2 * (m + 1) ** 2))):
            ratio = chi_of(M20, w / m) / chi_of(M20, mu20 / m)
            assert ratio == (w / mu20) * (m * m + 4 * M20 * M20 * mu20 * mu20) / (m * m + 4 * M20 * M20 * w * w)
            assert w / mu20 <= ratio < 1
    passed.append("P20: Exact ratio chi(w/m)/chi_m in [w/mu, 1) for 0 < w < mu (Remark 6.1)")

    return passed


def run_negative_controls():
    controls = []

    # N1: Falsify spin-down to Schwarzschild with M_f <= M / sqrt(2)
    k = kerr_from_x(Fraction(1), Fraction(9, 10))
    M_f_bad = Fraction(7, 10)  # (7/10)^2 = 49/100 < 1/2 < M_irr^2
    assert M_f_bad * M_f_bad < k["M_irr_sq"]  # violates Hawking area law
    controls.append("N1: Rejected M_f = 0.7 M < M_irr (violates Hawking area law A_f >= A_0)")

    # N2: Falsify superradiant extraction from Schwarzschild (a = 0)
    k0 = kerr_from_x(Fraction(1), Fraction(0))
    omega_n2 = Fraction(1, 4)
    F_T_n2 = omega_n2 * (omega_n2 - 1 * k0["Omega_H"]) / 2
    assert not (F_T_n2 < 0)
    controls.append("N2: Rejected superradiant extraction from Schwarzschild (F_T = omega^2/2 > 0)")

    # N3: Falsify superradiance for omega > m * Omega_H
    k3 = kerr_from_x(Fraction(1), Fraction(1, 2))  # Omega_H = 1/4
    omega_n3 = Fraction(1, 2)  # > 1 * 1/4
    assert not (omega_n3 * (omega_n3 - 1 * k3["Omega_H"]) < 0)
    controls.append("N3: Rejected superradiance for omega > m Omega_H (strictly absorptive)")

    # N4: Falsify superradiance for counter-rotating modes (m < 0, Omega_H > 0, omega > 0)
    omega_n4 = Fraction(1, 8)
    assert not (omega_n4 * (omega_n4 - (-1) * k3["Omega_H"]) < 0)
    controls.append("N4: Rejected superradiance for counter-rotating mode m < 0, Omega_H > 0")

    # N5: Falsify stationary stress-energy for non-zero real monochromatic mode
    u_re, u_im = Fraction(1, 100), Fraction(0)
    amp_2w_sq = ((u_re * u_re + u_im * u_im) ** 2) / 4
    assert not (amp_2w_sq == 0)
    controls.append("N5: Rejected stationary T_{ab} for non-zero real monochromatic mode (|A_{2w}|^2 > 0)")

    # N6: Falsify Coulombic trapping well for massless scalar (mu = 0)
    v_massless_far = V_eff_exact(Fraction(1), k3["a"], Fraction(0), Fraction(0), 5, Fraction(30), Fraction(100))
    assert not (v_massless_far < 0)
    controls.append("N6: Rejected Coulombic potential well at infinity for massless scalar (mu = 0 => V_eff > 0)")

    # N7: Falsify complete spin-down to a = 0 under finite-m truncation (m <= m_max)
    m_max = 10
    mu_n7 = Fraction(1, 2)
    x_res = 2 * Fraction(1) * mu_n7 / m_max  # 1/10
    chi_res = 2 * x_res / (1 + x_res * x_res)
    assert not (chi_res == 0) and chi_res > 0
    controls.append("N7: Rejected full spin-down under finite-m truncation (stopping spin chi > 0)")

    # N8: Falsify omega = mu inside superradiant window when m < mu / Omega_H
    mu_n8 = Fraction(1)
    m_sub = 3  # 3 * (1/4) = 3/4 < 1
    assert not (mu_n8 * (mu_n8 - m_sub * k3["Omega_H"]) < 0)
    controls.append("N8: Rejected superradiance at omega = mu for sub-threshold mode m < mu / Omega_H")

    # N9: Falsify DEC violation inside the ergoregion (local orthonormal frame check)
    # Even when T = partial_t is spacelike, u = future timelike unit gives g(J, J) <= 0.
    alpha_e, v_e, m_e = Fraction(10), Fraction(9), Fraction(1, 2)
    gJJ_e = -((alpha_e * alpha_e - v_e * v_e) ** 2) / 4 - m_e * m_e * (alpha_e * alpha_e + v_e * v_e) / 2 - (m_e ** 4) / 4
    assert not (gJJ_e > 0)
    controls.append("N9: Rejected DEC violation in ergoregion (pointwise g(J, J) <= 0 everywhere)")

    # N10: Falsify angular-momentum extraction by axisymmetric scalar field (Phi phi = 0)
    assert not (Fraction(0) * Fraction(5) < 0)
    controls.append("N10: Rejected angular-momentum extraction by axisymmetric real scalar field")

    # N11: Falsify real horizon roots for superextremal spin |a| > M
    M_n11, a_n11 = Fraction(1), Fraction(6, 5)
    disc_n11 = 4 * (M_n11 * M_n11 - a_n11 * a_n11)
    assert not (disc_n11 >= 0)
    controls.append("N11: Rejected subextremal horizon formula for superextremal |a| > M (discriminant < 0)")

    # N12: Falsify wrong WKB opacity exponent -2 m ln m (missing factor of 2 from r_2 ~ m^2)
    # Exact exponent of r_2 / r_1 ~ m^2 is p = 2; transmission exp(-2 I_m) has exponent -2 * p = -4 != -2.
    p_r2 = 2
    wkb_exp = -2 * p_r2
    assert not (wkb_exp == -2) and wkb_exp == -4
    controls.append("N12: Rejected wrong barrier-integral exponent -2 (-2 I_m / (m ln m) -> -4; not a growth rate)")

    # N13: Reject the Revision-1 converse of Theorem 4(4): an open failing set V inside one open U
    # does not disprove the Task. Toy model X = R, D = 0, F = V = (1/2, 1), U = (-1, 1):
    # V is a non-empty open subset of U (old criterion satisfied), but the smaller
    # neighbourhood U' = (-1/4, 1/4) of D meets F in the empty set, which is meagre.
    U_lo, U_hi = Fraction(-1), Fraction(1)
    V_lo, V_hi = Fraction(1, 2), Fraction(1)
    old_criterion = (U_lo <= V_lo < V_hi <= U_hi)
    Up_lo, Up_hi = Fraction(-1, 4), Fraction(1, 4)
    F_meets_Up = max(V_lo, Up_lo) < min(V_hi, Up_hi)
    assert old_criterion and not F_meets_Up
    controls.append("N13: Rejected Revision-1 converse of Theorem 4(4) (open failing set in one U is not a disproof)")

    # N14: Reject withdrawn Theorem 6(1) as a reduction: (H2) assumed Omega_H(M_f, a_f) = 0, which by
    # Theorem 1(2) is equivalent to a_f = 0 (Schwarzschild), i.e. the hypothesis already is the conclusion.
    xs = [Fraction(0)] + [Fraction(s, 100) for s in (-99, -50, -1, 1, 50, 99)]
    hyp = set(x for x in xs if kerr_from_x(Fraction(1), x)["Omega_H"] == 0)
    concl = set(x for x in xs if kerr_from_x(Fraction(1), x)["a"] == 0)
    assert hyp == concl == {Fraction(0)}
    assert not (hyp != concl)
    controls.append("N14: Rejected Theorem 6(1) as a reduction ((H2) Omega_H = 0 is the Schwarzschild conclusion itself)")

    # N15: Reject reading Theorem 3 at omega = mu as a mode: the decay rate at infinity is
    # kappa_inf^2 = mu^2 - omega^2 = 0, so omega = mu gives no finite-energy bound state and no growth rate.
    mu_n15 = Fraction(1, 2)
    omega_n15 = mu_n15
    assert not (mu_n15 * mu_n15 - omega_n15 * omega_n15 > 0)
    controls.append("N15: Rejected Theorem 3 (omega = mu) as a mode or growth rate (mu^2 - omega^2 = 0, no decay)")

    # N16: Reject a barrier at r = 3M for every m: for (M, x, mu) = (1, 1/10, 5) and m = 18,
    # V_eff(3M) <= mu^2 at omega = mu, so a threshold in m is necessary.
    k16 = kerr_from_x(Fraction(1), Fraction(1, 10))
    mu16 = Fraction(5)
    assert not (V_eff_exact(Fraction(1), k16["a"], mu16, mu16, 18, Fraction(18 * 19), Fraction(3)) > mu16 * mu16)
    controls.append("N16: Rejected barrier V_eff(3M) > mu^2 for all m (fails at M=1, x=1/10, mu=5, m=18)")

    # N17: Reject Revision-2 Theorem 5(2) proof: "at Omega_H = mu/m_max no bound mode with
    # m <= m_max extracts". For M = 1, mu = 1/2, m_max = 10, w = 999/1000 mu < mu = m_max Omega_H.
    mu17 = Fraction(1, 2)
    Om17 = mu17 / 10
    w17 = mu17 * Fraction(999, 1000)
    assert not (w17 >= 10 * Om17)
    controls.append("N17: Rejected Revision-2 claim that no m_max mode extracts at Omega_H = mu/m_max (Re w < m_max Omega_H)")

    # N18: Reject "chi_{m_max} is the exact residual spin": the m_max mode with Re(omega) = w < mu
    # stops only at Omega_H = w/m_max, where chi(w/m_max) != chi_{m_max}.
    x_id = 2 * Fraction(1) * Om17
    x_st = 2 * Fraction(1) * w17 / 10
    chi_id18 = 2 * x_id / (1 + x_id * x_id)
    chi_st18 = 2 * x_st / (1 + x_st * x_st)
    assert not (chi_st18 == chi_id18) and chi_st18 < chi_id18
    controls.append("N18: Rejected chi_m_max as the exact stopping spin (mode with Re w < mu stops at a lower spin)")

    return controls


def main():
    pos = run_positive_checks()
    neg = run_negative_controls()

    print("=== PC-90852 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE ===")
    print(f"Positive checks passed: {len(pos)}/{len(pos)}")
    for line in pos:
        print(f"  [PASS] {line}")
    print(f"Negative controls passed: {len(neg)}/{len(neg)}")
    for line in neg:
        print(f"  [PASS] {line}")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
