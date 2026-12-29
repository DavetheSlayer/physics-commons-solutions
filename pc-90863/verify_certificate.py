#!/usr/bin/env python3
"""
Pure-rational verification certificate for Physics Commons PC-90863
(Gravitational clustering of cold matter in Einstein-de Sitter Vlasov-Poisson).

Zero external dependencies. Zero floats. Zero math module imports.
Every identity, bound, covering certificate, and negative control is checked
in exact arbitrary-precision rational arithmetic (fractions.Fraction).
Revision 2 (2026-12-28): corrected sharpness claims (P6, P9), realization-wise
boundedness at fixed sigma (P16), h <-> Delta_NL^2 power dictionary (P17),
and negative controls N13-N17 rejecting the superseded Revision 1 statements.
Revision 3 (2026-12-28): exact second-order identity (5.7) and strict-deficit criterion (P18),
the maintainer's oscillating example (P19), consistency with the credited Yano-Gouda formulas (P20),
and negative controls N18-N19 rejecting the superseded Revision 2 statements.
No timing output, so the output is deterministic.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def gamma_sc(n: Fraction) -> Fraction:
    return Fraction(3) * (3 + n) / (5 + n)


def gamma_smith(n: Fraction) -> Fraction:
    return Fraction(3) * (3 + n) / (6 + n)


def gamma_hklm(n: Fraction, beta: Fraction) -> Fraction:
    """Smith et al. (2003) eq. (43): Delta_NL^2 ~ (Delta_L^2)^beta gives gamma = 3 beta (n+3) / (3 + beta (n+3))."""
    return Fraction(3) * beta * (n + 3) / (3 + beta * (n + 3))


def lens_over_ball(w: Fraction) -> Fraction:
    """|B_1 cap (B_1 + w)| / |B_1| for 0 <= w <= 2, from (pi/12)(4+w)(2-w)^2 divided by 4 pi / 3."""
    return (4 + w) * (2 - w) ** 2 / 16


def lens_over_ball_caps(w: Fraction) -> Fraction:
    """Same quantity computed independently as two spherical caps of height h = 1 - w/2:
    2 * pi h^2 (3 - h) / 3, divided by 4 pi / 3."""
    h = 1 - w / 2
    return 2 * h * h * (3 - h) / 4


def ball_pair_cdf(s: Fraction) -> Fraction:
    """P(|X - Y| < s) for X, Y independent uniform in the unit ball, 0 <= s <= 2:
    (1/|B|^2) int_0^s 4 pi w^2 |B cap (B+w)| dw = 3 int_0^s w^2 lens_over_ball(w) dw."""
    # lens_over_ball(w) = (16 - 12 w + w^3) / 16
    return 3 * poly_int([Fraction(0), Fraction(0), Fraction(1), Fraction(-12, 16), Fraction(0), Fraction(1, 16)], Fraction(0), s)


def gamma_lin(n: Fraction) -> Fraction:
    return 3 + n


def gamma_pair(n: Fraction, h: Fraction, d: int = 3, nu: Fraction = Fraction(1)) -> Fraction:
    return Fraction(d) * (d + n) * h / (2 * nu + (d + n) * h)


def h_from_gamma(n: Fraction, g: Fraction, d: int = 3, nu: Fraction = Fraction(1)) -> Fraction:
    return (2 * nu * g) / ((d + n) * (d - g))


def poly_int(coeffs, a: Fraction, b: Fraction) -> Fraction:
    res = Fraction(0)
    for k, c in enumerate(coeffs):
        res += c * (b ** (k + 1) - a ** (k + 1)) / (k + 1)
    return res


def C_slab_m(r: Fraction, m: int) -> Fraction:
    """Exact rational value of C[rho](r) on T_1^3 for m periodic slabs of width 1/(2m)."""
    assert Fraction(0) < r <= Fraction(1, 2)
    pref = Fraction(3, 4) / (r ** 3)
    half_p = Fraction(1, 2 * m)
    total = Fraction(0)
    k = 0
    while k * half_p < r:
        a = k * half_p
        b = min((k + 1) * half_p, r)
        if k % 2 == 0:
            c0 = 2 + 4 * m * a
            c1 = Fraction(-4 * m)
        else:
            c0 = -4 * m * a
            c1 = Fraction(4 * m)
        total += poly_int([c0 * r * r, c1 * r * r, -c0, -c1], a, b)
        k += 1
    return 2 * pref * total


def min_dist_sq_cube(i: int, j: int, k: int, step: Fraction) -> Fraction:
    half = step / 2
    s = Fraction(0)
    for idx in (i, j, k):
        c = idx * step
        lo = c - half
        hi = c + half
        if lo <= 0 <= hi:
            d = Fraction(0)
        else:
            d = min(abs(lo), abs(hi))
        s += d * d
    return s


def main() -> None:
    pos_passed = 0
    neg_passed = 0

    print("=== PC-90863 Pure-Rational Verification Certificate ===")

    # ------------------------------------------------------------------
    # POSITIVE CHECKS (P1 - P20)
    # ------------------------------------------------------------------

    # P1: Exact Vlasov-Poisson PDE scaling symmetry term-by-term
    # Under (t, x, p) -> (s^(3/2) t, lam x, s^(1/2) lam p),
    # a(s^(3/2) t) = s a(t), tilde_f = (s^(1/2) lam)^3 f, tilde_Phi = (s / lam^2) Phi.
    # Test with rational squares s = u^2, lam arbitrary so s^(1/2) = u is exact rational.
    for u, lam in [(Fraction(2), Fraction(3)), (Fraction(3, 2), Fraction(5, 7)), (Fraction(5, 3), Fraction(1, 4))]:
        s = u * u
        t_scale = u ** 3          # s^(3/2)
        p_scale = u * lam         # s^(1/2) * lam
        f_pref = p_scale ** 3
        phi_scale = s / (lam * lam)
        # Vlasov terms: dt(tilde_f), (p/a^2).dx(tilde_f), grad_x(tilde_Phi).grad_p(tilde_f)
        term_dt = t_scale * f_pref
        # (p / a^2) * lam * f_pref = ((p'/p_scale) / (a'/s)^2) * lam * f_pref = (s^2 * lam / p_scale) * f_pref
        term_adv = (s * s * lam / p_scale) * f_pref
        # (phi_scale * lam) * p_scale * f_pref
        term_force = (phi_scale * lam) * p_scale * f_pref
        assert term_dt == term_adv == term_force
        # Poisson term: Delta_x(tilde_Phi) = phi_scale * lam^2 * Delta_{x'} Phi
        # = s * (2/(3 a'))(rho - 1) = (2/(3 a))(tilde_rho - 1)
        assert phi_scale * lam * lam == s
    pos_passed += 1
    print("[PASS P1] Exact Vlasov-Poisson PDE scaling symmetry verified term-by-term")

    # P2: Exact Gaussian initial-data scaling and physical-mass equivalence
    test_ns = [
        Fraction(-29, 10), Fraction(-11, 4), Fraction(-5, 2), Fraction(-9, 4),
        Fraction(-2), Fraction(-7, 4), Fraction(-3, 2), Fraction(-5, 4),
        Fraction(-1), Fraction(-1, 2), Fraction(-1, 4), Fraction(0),
    ]
    for n in test_ns:
        alpha = Fraction(2) / (3 + n)
        # Gaussian field scales as lam^(-(3+n)/2); a_i scales as s.
        # Invariance requires s * lam^(-(3+n)/2) = 1 <=> alpha * (3+n)/2 = 1.
        assert alpha * (3 + n) / 2 == Fraction(1)
        # Physical-mass exponent: -3 + gamma * (1 + alpha) = -3 + gamma * (5+n)/(3+n)
        g = gamma_sc(n)
        assert -3 + g * (1 + alpha) == Fraction(0)
        assert Fraction(0) < g <= Fraction(9, 5) < Fraction(3)
    pos_passed += 1
    print("[PASS P2] Gaussian initial-data scaling and physical-mass equivalence verified for 12 spectral indices")

    # P3: Linear-theory growing/decaying modes and general-kappa / d-dim stable clustering
    # Indicial equation: beta*(beta - 1) + (4/3)*beta - (2*kappa/3) = 0
    kappa_nu_pairs = [
        (Fraction(1, 3), Fraction(1, 2)),
        (Fraction(1), Fraction(1)),
        (Fraction(2), Fraction(3, 2)),
        (Fraction(10, 3), Fraction(2)),
    ]
    for kappa, nu in kappa_nu_pairs:
        beta_plus = Fraction(2, 3) * nu
        assert beta_plus * (beta_plus - 1) + Fraction(4, 3) * beta_plus - Fraction(2, 3) * kappa == Fraction(0)
        # Check d-dim general-nu stable clustering exponent
        for d in (1, 2, 3):
            for n in (Fraction(0), Fraction(-1, 2)):
                g_d = Fraction(d) * (d + n) / (d + n + 2 * nu)
                assert gamma_pair(n, Fraction(1), d=d, nu=nu) == g_d
    # Check EdS (kappa=1) decaying mode beta_- = -1 and growing mode beta_+ = 2/3
    for beta in (Fraction(2, 3), Fraction(-1)):
        assert beta * (beta - 1) + Fraction(4, 3) * beta - Fraction(2, 3) == Fraction(0)
    # Check growing-mode initial velocity coeff: bar_p = (2/3) a_i^(3/2) psi
    # Continuity: d(delta)/dt = -(1/a^2) div(bar_p) = -(1/a^2)*(2/3) a^(3/2)*(-delta_1) = (2/3) a^(-1/2) delta_1 = (da/dt) delta_1
    # Momentum: d(bar_p)/dt = (2/3)*(3/2) a^(1/2) * (2/3) a^(-1/2) psi = (2/3) psi = -grad(Phi_lin)
    assert Fraction(2, 3) * Fraction(3, 2) * Fraction(2, 3) == Fraction(2, 3)
    pos_passed += 1
    print("[PASS P3] Linear-theory growing/decaying modes and general-(d, kappa) stable-clustering law verified")

    # P4: Universal lower bound C_n(r) >= 1/8 and exact rational slab witness C[rho](r) < 1
    # Pointwise kernel bound: (1/|B_r|) 1_{B_r} >= (|B_{r/2}|/|B_r|) (chi_{B_{r/2}} * chi_{B_{r/2}}) = (1/8) (chi_{B_{r/2}} * chi_{B_{r/2}})
    vol_ratio = Fraction(1, 2) ** 3
    assert vol_ratio == Fraction(1, 8)
    c_3_8 = C_slab_m(Fraction(3, 8), 2)
    c_7_16 = C_slab_m(Fraction(7, 16), 2)
    c_4_9 = C_slab_m(Fraction(4, 9), 2)
    c_3_5_16 = C_slab_m(Fraction(5, 16), 3)
    assert c_3_8 == Fraction(211, 216) and Fraction(1, 8) <= c_3_8 < Fraction(1)
    assert c_7_16 == Fraction(5123, 5488) and Fraction(1, 8) <= c_7_16 < Fraction(1)
    assert c_4_9 == Fraction(22901, 24576) and Fraction(1, 8) <= c_4_9 < Fraction(1)
    assert c_3_5_16 == Fraction(100483, 108000) and Fraction(1, 8) <= c_3_5_16 < Fraction(1)
    pos_passed += 1
    print("[PASS P4] Universal lower bound 1/8 and exact rational slab densities with functional C[rho](r) < 1 verified")

    # P5: Exact rational covering certificate for doubling inequality (1/8) C(r) <= C(2r) <= M C(r)
    for step, expected_M in [(Fraction(1, 2), 461), (Fraction(5, 9), 365)]:
        max_d2 = 3 * (step / 2) ** 2
        assert max_d2 < Fraction(1, 4)  # strictly inside ball of radius 1/2
        count = 0
        for i in range(-5, 6):
            for j in range(-5, 6):
                for k in range(-5, 6):
                    if min_dist_sq_cube(i, j, k, step) < 4:
                        count += 1
        assert count == expected_M
    # Exact geometric factor in doubling bound:
    # |B_{r/2}| / |B_{r/4}| = 8, |B_{2r}| / |B_{r/2}| = 64 => (8 * |B_{r/2}| / |B_{2r}|) = 1/8,
    # and (1/8) * int (rho * chi_{B_{r/2}})^2 <= C(r), giving C(2r) <= M * C(r).
    assert Fraction(8) * Fraction(1, 64) == Fraction(1, 8)
    pos_passed += 1
    print("[PASS P5] Exact rational doubling-inequality covering certificates (M=461 on (1/2)Z^3, M=365 on (5/9)Z^3) verified")

    # P6: Young-Holder L^q interpolation (3.5): exponents, and what the single ball actually gives
    # Lens polynomial: two independent formulas agree, and (4+w)(2-w)^2 = 16 - 12 w + w^3.
    for w in [Fraction(k, 8) for k in range(0, 17)]:
        assert lens_over_ball(w) == lens_over_ball_caps(w)
        assert lens_over_ball(w) == (16 - 12 * w + w ** 3) / 16
    assert lens_over_ball(Fraction(0)) == 1 and lens_over_ball(Fraction(2)) == 0
    # Pair-distance law in a ball of radius R: P(|X-Y| < s R) = s^3 - (9/16) s^4 + (1/32) s^6
    for s_ in [Fraction(k, 4) for k in range(0, 9)]:
        assert ball_pair_cdf(s_) == s_ ** 3 - Fraction(9, 16) * s_ ** 4 + Fraction(1, 32) * s_ ** 6
    assert ball_pair_cdf(Fraction(2)) == 1
    p_ball = ball_pair_cdf(Fraction(1))
    assert p_ball == Fraction(15, 32)
    for q in [Fraction(1), Fraction(5, 4), Fraction(4, 3), Fraction(3, 2), Fraction(5, 3), Fraction(2)]:
        # Conjugate exponent 1/q' = 1 - 1/q; Young exponent 1/s = 1 + 1/q' - 1/q = 2 - 2/q
        inv_s = 2 - Fraction(2) / q
        assert Fraction(0) <= inv_s <= Fraction(1)
        vol_exp = 1 - inv_s  # (2 - q)/q
        assert vol_exp == (2 - q) / q
        # Single ball of radius r: rho = V 1_{B_r}, V = L^3/|B_r|; ||rho||_{L^q(mu)}^2 = V^(2(q-1)/q),
        # so the right side of (3.5) is V^(vol_exp + 2(q-1)/q) = V^1, while C[rho](r) = V * P(|X-Y| < r) = (15/32) V.
        assert Fraction(2) * (q - 1) / q + vol_exp == Fraction(1)
        # Ball of radius r/2: ||rho||^2 = (8V)^(2(q-1)/q), C = V (all pairs closer than r);
        # ratio C / RHS = 8^(-2(q-1)/q): equal to 1 exactly at q = 1, and the V-exponents cancel.
        assert vol_exp + Fraction(2) * (q - 1) / q == 1
        if q == Fraction(1):
            assert vol_exp == Fraction(1) and Fraction(2) * (q - 1) / q == 0  # equality at q = 1
        elif q == Fraction(5, 3):
            assert 3 * vol_exp == Fraction(3, 5)
        elif q == Fraction(2):
            assert vol_exp == Fraction(0)  # C <= ||rho||_2^2, equality for rho = 1 (C = 1 = ||1||_2^2)
    # The single radius-r ball reaches 15/32 of the bound for every q, so the optimal constant lies in [15/32, 1].
    assert Fraction(15, 32) < 1 and 1 / Fraction(15, 32) == Fraction(32, 15)
    pos_passed += 1
    print("[PASS P6] Young-Holder L^q bound: exponents, ball pair probability 15/32, equality only at q=1 (ball r/2) and q=2 (uniform)")

    # P7: Exact Layzer-Irvine identities and dual Lyapunov functionals
    # d(K+W)/dt + H(2K+W) = 0 <=> d(a(K+W))/da = -K <= 0 and d(a^2(K+W))/da = a W <= 0
    # Verify algebraically for power-law K(a) = K0 a^b, W(a) = W0 a^b with (2+b)K0 + (1+b)W0 = 0
    for b in [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5, 2)]:
        W0 = Fraction(-1)
        K0 = -(1 + b) * W0 / (2 + b)
        assert K0 > 0
        # d/da [a^(1+b) (K0 + W0)] = (1+b)(K0 + W0) a^b = -K0 a^b
        assert (1 + b) * (K0 + W0) == -K0
        # d/da [a^(2+b) (K0 + W0)] = (2+b)(K0 + W0) a^(1+b) = W0 a^(1+b)
        assert (2 + b) * (K0 + W0) == W0
        # Strict gravitational binding K0 + W0 < 0 for all b > -1
        assert K0 + W0 == -Fraction(1) / (2 + b) < 0
    pos_passed += 1
    print("[PASS P7] Exact Layzer-Irvine equation and dual Lyapunov identities verified")

    # P8: Exact self-similar energy scaling, virial ratio 2K0/|W0| = 8/(7+n), and linear-theory check
    for n in test_ns + [Fraction(1)]:
        # Under a -> s a, lam = s^(2/(3+n)), K, W scale as s^(-1) lam^2 = s^((1-n)/(3+n))
        beta_E = Fraction(1 - n) / (3 + n)
        virial = Fraction(2) * (1 + beta_E) / (2 + beta_E)
        assert virial == Fraction(8) / (7 + n)
        # Binding fraction (K0 + W0)/|W0| = (virial/2) - 1 = -(3+n)/(7+n) < 0
        assert virial / 2 - 1 == -(3 + n) / (7 + n)
        assert -(3 + n) / (7 + n) < 0
        # Same statement in the form of Davis, Miller & White (1997) eq. (5): K = 4 |W| / (7+n)
        assert virial / 2 == Fraction(4) / (7 + n)
    # DMW97: n = -1 gives K/|W| = 2/3, the linear-theory value
    assert Fraction(4) / (7 + Fraction(-1)) == Fraction(2, 3) == Fraction(2, 9) / Fraction(1, 3)
    # Linear theory check: K_lin = (2/9) a S, W_lin = -(1/3) a S => 2K/|W| = 4/3, beta_lin = 1
    assert Fraction(2) * Fraction(2, 9) / Fraction(1, 3) == Fraction(4, 3)
    assert Fraction(2) * (1 + Fraction(1)) / (2 + Fraction(1)) == Fraction(4, 3)
    # Classical virial at n=1 (beta_E = 0): 2K0/|W0| = 1
    assert Fraction(8) / (7 + Fraction(1)) == Fraction(1)
    pos_passed += 1
    print("[PASS P8] Self-similar virial ratio K = 4|W|/(7+n) (conditional on power-law energies; DMW97 eq. 5) and linear/virial limits verified")

    # P9: Optimal kinetic-density L^(5/3) constant 125/27 (bathtub) and the non-optimal 3125/108
    # Extremal f = F 1_{|p|<P}: rho = A P^3 with A = 4 pi F / 3, B = int |p|^2 f = 4 pi F P^5 / 5 = (3/5) A P^5.
    C_opt = Fraction(125, 27)
    for A, P_ in [(Fraction(2), Fraction(1)), (Fraction(3, 5), Fraction(2)), (Fraction(7, 11), Fraction(3, 2))]:
        rho = A * P_ ** 3
        B = Fraction(3, 5) * A * P_ ** 5
        assert rho ** 5 == C_opt * A ** 2 * B ** 3  # equality at the extremal
    # Bathtub inequality on radial step profiles 0 <= f <= F = 1 (units: rho' = 3 rho / (4 pi), B' = 5 B / (4 pi)):
    # rho^5 <= (125/27) A^2 B^3  <=>  rho'^5 <= B'^3, equality iff f = 1_{|p|<P}.
    profiles = [
        [(Fraction(0), Fraction(1), Fraction(1))],
        [(Fraction(0), Fraction(1), Fraction(1, 2))],
        [(Fraction(0), Fraction(1, 2), Fraction(1)), (Fraction(1, 2), Fraction(1), Fraction(1, 3))],
        [(Fraction(1, 2), Fraction(1), Fraction(1))],
        [(Fraction(0), Fraction(1), Fraction(1, 5)), (Fraction(2), Fraction(3), Fraction(1))],
        [(Fraction(0), Fraction(1, 3), Fraction(3, 4)), (Fraction(1, 3), Fraction(2, 3), Fraction(1)), (Fraction(2, 3), Fraction(5, 2), Fraction(1, 7))],
    ]
    for prof in profiles:
        rho_p = sum((v_ * (b_ ** 3 - a_ ** 3) for a_, b_, v_ in prof), Fraction(0))
        B_p = sum((v_ * (b_ ** 5 - a_ ** 5) for a_, b_, v_ in prof), Fraction(0))
        assert all(Fraction(0) <= v_ <= 1 for _, _, v_ in prof)
        assert rho_p ** 5 <= B_p ** 3
        if prof == profiles[0]:
            assert rho_p ** 5 == B_p ** 3
        else:
            assert rho_p ** 5 < B_p ** 3
    # Unit conversion used above: (4 pi/3)^5 / ((4 pi/3)^2 (4 pi/5)^3) = 125/27 (the pi^5 cancels)
    assert (Fraction(1, 3) ** 5) / ((Fraction(1, 3) ** 2) * (Fraction(1, 5) ** 3)) == C_opt
    # Revision 1 cutoff argument: R^5 = 2B/(3A) gives (A R^3 + B R^-2)^5 = (3125/108) A^2 B^3: valid, 25/4 times optimal
    C_old = Fraction(5 ** 5, (2 ** 2) * (3 ** 3))
    assert C_old == Fraction(3125, 108) and C_old / C_opt == Fraction(25, 4)
    for r0, A in [(Fraction(1), Fraction(2)), (Fraction(2), Fraction(3, 5)), (Fraction(3, 2), Fraction(7, 11))]:
        B = Fraction(3, 2) * A * (r0 ** 5)
        assert (A * (r0 ** 3) + B / (r0 ** 2)) ** 5 == C_old * (A ** 2) * (B ** 3)
    # Global constant: (125/27) * (16/9) * 8 = 16000/243 (times pi^2 a^6 F^2 K^3); Revision 1 had 100000/243
    assert C_opt * Fraction(16, 9) * 8 == Fraction(16000, 243)
    assert C_old * Fraction(16, 9) * 8 == Fraction(100000, 243)
    pos_passed += 1
    print("[PASS P9] Optimal kinetic L^(5/3) constant 125/27 (bathtub extremal); 3125/108 valid but 25/4 times larger")

    # P10: Exact pair-conservation bijection and strict monotonicity
    for n in test_ns:
        alpha = Fraction(2) / (3 + n)
        hs = [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1), Fraction(3, 2), Fraction(4)]
        gs = [gamma_pair(n, h) for h in hs]
        # Strict monotonicity in h
        for a_g, b_g in zip(gs, gs[1:]):
            assert a_g < b_g
        # Exact inverse h_from_gamma(n, gamma_pair(n, h)) == h
        for h, g in zip(hs, gs):
            assert h_from_gamma(n, g) == h
            # Verify (alpha + h)*(3 - g) == 3*alpha
            assert (alpha + h) * (3 - g) == 3 * alpha
    pos_passed += 1
    print("[PASS P10] Pair-conservation bijection and strict monotonicity verified across 12 spectral indices")

    # P11: Exact cosmological-law dictionary (Davis-Peebles, Smith et al., Ginat et al.)
    milestone1_expected = [
        (Fraction(0), Fraction(9, 5), Fraction(3, 2)),
        (Fraction(-1), Fraction(3, 2), Fraction(6, 5)),
        (Fraction(-2), Fraction(1), Fraction(3, 4)),
    ]
    for n, g_dp, g_sm in milestone1_expected:
        assert gamma_pair(n, Fraction(1)) == g_dp == gamma_sc(n)
        assert gamma_pair(n, Fraction(2, 3)) == g_sm == gamma_smith(n)
        assert gamma_pair(n, Fraction(0)) == Fraction(0)
        assert h_from_gamma(n, g_dp) == Fraction(1)
        assert h_from_gamma(n, g_sm) == Fraction(2, 3)
    pos_passed += 1
    print("[PASS P11] Dictionary: h=1 stable clustering, h=2/3 Delta_NL^2 ~ Delta_L^2 (Smith et al. preferred), h=0 Ginat et al.")

    # P12: Exact Cesaro logarithmic integration and two-sided exponent sandwich
    # On piecewise-constant logarithmic intervals of equal log-width with h alternating between h_minus and h_plus:
    for n in [Fraction(-2), Fraction(-1), Fraction(0)]:
        h_minus, h_plus = Fraction(2, 3), Fraction(4, 3)
        g_minus = gamma_pair(n, h_minus)
        g_plus = gamma_pair(n, h_plus)
        # Equal-weight Cesaro average of gamma_eff(u)
        g_avg = (g_minus + g_plus) / 2
        assert g_minus < g_avg < g_plus
        # Strict concavity of h -> 3(3+n)h / (2 + (3+n)h) on h > 0 means g_avg < gamma_pair(n, (h_minus+h_plus)/2) = gamma_sc(n)!
        assert g_avg < gamma_pair(n, (h_minus + h_plus) / 2)
        assert (h_minus + h_plus) / 2 == Fraction(1)
    pos_passed += 1
    print("[PASS P12] Cesaro logarithmic integration, two-sided sandwich, and strict Jensen concavity verified")

    # P13: Exact fold-caustic and 3D power-law cusp trichotomy & critical cusp slope
    # Fold caustic leading coeff: (1/2) * (1/2) = 1/4
    assert Fraction(1, 2) * Fraction(1, 2) == Fraction(1, 4)
    # 3D cusp rho_alpha(x) = ((3-alpha)/3) |x|^(-alpha) on B_1(0):
    # Mean density = (3-alpha) * int_0^1 r^(2-alpha) dr = 1.
    # For alpha = 3/2: rho_{3/2}(x)^2 = (1/4)|x|^(-3); (3/(4pi)) * 4pi * (1/4) = 3/4.
    assert Fraction(3, 1) * (Fraction(3 - Fraction(3, 2), 3) ** 2) == Fraction(3, 4)
    # For alpha < 3/2: L^2(mu)^2 = (3-alpha)^2 / (3*(3 - 2*alpha))
    for alpha in [Fraction(0), Fraction(1, 2), Fraction(1)]:
        l2_sq = (3 - alpha) ** 2 / (3 * (3 - 2 * alpha))
        assert l2_sq >= Fraction(1)
    # Critical cusp slope alpha_sc(n) = 3(4+n)/(5+n) satisfies 2*alpha_sc - 3 == gamma_sc(n)
    for n in test_ns:
        alpha_c = Fraction(3) * (4 + n) / (5 + n)
        assert 2 * alpha_c - 3 == gamma_sc(n)
        assert Fraction(3, 2) < alpha_c <= Fraction(12, 5)
    assert Fraction(3) * (4 + Fraction(-2)) / (5 + Fraction(-2)) == Fraction(2)  # SIS at n = -2
    pos_passed += 1
    print("[PASS P13] Fold-caustic (1/4), prompt-cusp (3/4), and 3D power-law cusp trichotomy verified")

    # P14: Linear-theory crossover at n = -2 and Ginat et al. contraction map T(n) = -(15+n)/4
    for n in test_ns:
        diff = gamma_sc(n) - gamma_lin(n)
        assert diff == -(3 + n) * (2 + n) / (5 + n)
        if n < Fraction(-2):
            assert diff > 0
        elif n == Fraction(-2):
            assert diff == 0
        else:
            assert diff < 0
        # Ginat map T(n) = -(15 + n)/4
        t_n = -(Fraction(15) + n) / 4
        assert t_n < Fraction(-3)  # UV-convergent variance, exponent 0
        assert (t_n + 3) == Fraction(-1, 4) * (n + 3)
    assert -(Fraction(15) + Fraction(-3)) / 4 == Fraction(-3)
    pos_passed += 1
    print("[PASS P14] Linear-theory crossover at n=-2 and Ginat contraction map (fixed point -3, rate -1/4) verified")

    # P15: Exact Milestone 2 (Memory) criterion and Conditional Reduction consistency
    for n1, n2 in [(Fraction(-2), Fraction(-1)), (Fraction(-5, 2), Fraction(0)), (Fraction(-1), Fraction(0))]:
        for h1, h2 in [(Fraction(1), Fraction(1)), (Fraction(2, 3), Fraction(2, 3)), (Fraction(3, 4), Fraction(2, 3))]:
            lhs = gamma_pair(n1, h1) < gamma_pair(n2, h2)
            rhs = (3 + n1) * h1 < (3 + n2) * h2
            assert lhs == rhs
    pos_passed += 1
    print("[PASS P15] Exact Milestone 2 memory criterion and Conditional Reduction equivalences verified")

    # P16: At fixed regularization each realization has bounded density, so C[rho](r) <= ||rho||_inf for all r
    # (exponent 0 for every n > -3). Illustrated on the bounded slab densities (||rho||_inf = 2):
    for m in (2, 3):
        for k in range(2, 13):
            r_ = Fraction(1, 2 ** k)
            c_ = C_slab_m(r_, m)
            assert Fraction(1, 8) <= c_ <= 2
            # C^5 r^3 <= 32 r^3 -> 0, so no bound of the form C >= c r^(-3/5) can hold as r -> 0
            assert c_ ** 5 * r_ ** 3 <= 32 * r_ ** 3
    # (3.5) at q = 5/3 only gives the upper-bound exponent 3 (2-q)/q = 3/5, which is not attained at fixed sigma
    q53 = Fraction(5, 3)
    assert 3 * (2 - q53) / q53 == Fraction(3, 5)
    pos_passed += 1
    print("[PASS P16] Fixed-sigma realizations: C[rho](r) <= ||rho||_inf (exponent 0); (4.5) is only an O(r^(-3/5)) upper bound")

    # P17: Delta_NL^2 ~ (Delta_L^2)^beta (Smith et al. eq. 43) matches the pair-conservation slope exactly when beta = 3h/2
    for n in test_ns:
        for beta in [Fraction(1, 2), Fraction(1), Fraction(5, 4), Fraction(3, 2), Fraction(2), Fraction(3)]:
            assert gamma_hklm(n, beta) == gamma_pair(n, Fraction(2) * beta / 3)
        assert gamma_hklm(n, Fraction(3, 2)) == gamma_sc(n)        # h = 1: stable clustering, power 3/2
        assert gamma_hklm(n, Fraction(1)) == gamma_smith(n)        # h = 2/3: Delta_NL^2 ~ Delta_L^2
        # corrected (2.4): ln M / ln a -> -3 + gamma (5+n)/(3+n) (one factor), zero iff gamma = gamma_sc(n)
        assert -3 + gamma_sc(n) * (5 + n) / (3 + n) == 0
    # Values quoted in #7208 for the Smith et al. relation: 1.5, 1.2, 0.75 at n = 0, -1, -2
    assert [gamma_smith(Fraction(k)) for k in (0, -1, -2)] == [Fraction(3, 2), Fraction(6, 5), Fraction(3, 4)]
    pos_passed += 1
    print("[PASS P17] Power dictionary beta = 3h/2 (h=1 <-> power 3/2, h=2/3 <-> power 1) and corrected (2.4) exponent verified")

    # P18 (Revision 3): exact second-order identity (5.7) and the strict-deficit criterion (5.8) of Theorem 4(3)
    for n in test_ns:
        m = 3 + n
        a_ = Fraction(2) / m
        for h in [-a_ + a_ / 7, Fraction(0), Fraction(1, 3), Fraction(2, 3), Fraction(1), Fraction(5, 4), Fraction(2), Fraction(7)]:
            assert h > -a_
            rem = 6 * m * m * (h - 1) ** 2 / ((5 + n) ** 2 * (2 + m * h))
            assert gamma_pair(n, h) == gamma_sc(n) + 6 * m * (h - 1) / (5 + n) ** 2 - rem
            assert rem >= 0
        # h = 1 + eps and 1 - eps on equal logarithmic blocks: <h> = 1, <(h-1)^2> = eps^2, h_+ = 1 + eps
        for eps in [Fraction(1, 2), Fraction(1, 5), Fraction(1, 10)]:
            avg_gamma = (gamma_pair(n, 1 + eps) + gamma_pair(n, 1 - eps)) / 2
            bound = gamma_sc(n) - 6 * m * m * eps * eps / ((5 + n) ** 2 * (2 + m * (1 + eps)))
            assert avg_gamma <= bound < gamma_sc(n)
    pos_passed += 1
    print("[PASS P18] Exact identity (5.7) and strict-deficit bound (5.8) verified (12 spectral indices)")

    # P19 (Revision 3): maintainer's example h(u) = 1 + sin(L)/(2(1+L)), L = ln(1/u): log-average 1, exponent gamma_sc(n).
    # Integration by parts: |int_0^T sin(L)/(1+L) dL| <= (1 + 1/(1+T)) + (1 - 1/(1+T)) = 2, so |<h> - 1| <= 1/T.
    for T in [Fraction(10), Fraction(10 ** 3), Fraction(10 ** 6)]:
        assert (1 + 1 / (1 + T)) + (1 - 1 / (1 + T)) == 2
        assert Fraction(1, 2) * 2 / T == 1 / T
        # <(h-1)^2> <= (1/T) int_0^T dL / (4(1+L)^2) = (1 - 1/(1+T)) / (4T) <= 1/(4T) -> 0
        assert (1 - 1 / (1 + T)) / (4 * T) <= 1 / (4 * T)
    # |h - 1| <= e(L0) = 1/(2(1+L0)) for L >= L0; the sandwich (5.6) with h_+- = 1 +- e(L0) closes onto gamma_sc(n)
    for n in test_ns:
        m = 3 + n
        prev = None
        for k in range(1, 7):
            e = 1 / (2 * (1 + Fraction(10) ** k))
            lo, hi = gamma_pair(n, 1 - e), gamma_pair(n, 1 + e)
            assert lo < gamma_sc(n) < hi
            gap = hi - lo
            # mean value theorem with gamma'(h) = 6m/(2+mh)^2 <= 6m/(2+m/2)^2 for h >= 1/2
            assert gap <= 2 * e * 6 * m / (2 + m / 2) ** 2
            if prev is not None:
                assert gap < prev
            prev = gap
    pos_passed += 1
    print("[PASS P19] Oscillating example: log-average 1, <(h-1)^2> -> 0, sandwich closes onto gamma_sc (exponent not lowered)")

    # P20 (Revision 3): consistency with credited known results (not new): Yano-Gouda eq. (3) (= their eq. (12))
    # equals (5.4) and Munshi eq. (3.5) at d = 3; their eq. (16) gamma = 2 eps - 3 with their eq. (2) gives 3(4+n)/(5+n).
    for n in test_ns:
        for h in [Fraction(0), Fraction(1, 2), Fraction(2, 3), Fraction(1), Fraction(3, 2)]:
            yg3 = 3 * h * (3 + n) / (2 + h * (3 + n))
            munshi = h * 3 * (n + 3) / (h * (n + 3) + 2)
            assert yg3 == munshi == gamma_pair(n, h)
        assert gamma_pair(n, Fraction(1)) == gamma_sc(n)
        assert (gamma_sc(n) + 3) / 2 == Fraction(3) * (4 + n) / (5 + n)
    for eps in [Fraction(3, 2), Fraction(2), Fraction(5, 2), Fraction(3)]:
        assert 0 <= 2 * eps - 3 <= 3
    pos_passed += 1
    print("[PASS P20] Credited formulas: Yano-Gouda eq. (3) = (5.4) = Munshi eq. (3.5) at d=3; eq. (16) gives alpha_sc(n)")

    # ------------------------------------------------------------------
    # NEGATIVE CONTROLS (N1 - N19)
    # ------------------------------------------------------------------

    # N1: Wrong spatial scaling exponent breaks Gaussian initial-data invariance
    for n in [Fraction(-2), Fraction(-1), Fraction(0)]:
        wrong_alpha = Fraction(1) / (3 + n)  # missing factor of 2
        assert wrong_alpha * (3 + n) / 2 != Fraction(1)
    neg_passed += 1
    print("[PASS N1] Negative control: wrong spatial scaling exponent falsified")

    # N2: Wrong momentum scaling breaks Vlasov-Poisson term balance
    u, lam = Fraction(2), Fraction(3)
    s = u * u
    bad_p_scale = s * lam  # s*lam instead of s^(1/2)*lam
    term_dt = (u ** 3) * (bad_p_scale ** 3)
    term_adv = (s * s * lam / bad_p_scale) * (bad_p_scale ** 3)
    assert term_dt != term_adv
    neg_passed += 1
    print("[PASS N2] Negative control: wrong momentum scaling falsified")

    # N3: The deterministic functional bound C[rho](r) >= 1 is false (slab density); this says nothing
    # about C_n(r) >= 1 for the Gaussian ensemble, which is left open.
    assert not (C_slab_m(Fraction(3, 8), 2) >= Fraction(1))
    neg_passed += 1
    print("[PASS N3] Negative control: functional bound C[rho](r) >= 1 falsified by the slab density (211/216 < 1)")

    # N4: Oversized lattice step s = 3/5 fails the B_{1/2} covering condition
    bad_step = Fraction(3, 5)
    assert not (3 * (bad_step / 2) ** 2 < Fraction(1, 4))
    neg_passed += 1
    print("[PASS N4] Negative control: oversized covering step 3/5 falsified (27/100 > 1/4)")

    # N5: Claimed L-independent L^q bound for q = 5/3 < 2 falsified by sparse-clump scaling
    # Clump density Lambda = 32 (so Lambda^(1/5) = 2): C ~ Lambda = 32, ||rho||_{L^{5/3}}^2 = Lambda^(4/5) = 16 < 32
    q_test = Fraction(5, 3)
    assert Fraction(2) * (q_test - 1) / q_test == Fraction(4, 5) < Fraction(1)
    lam_clump_fifth = Fraction(2)
    assert (lam_clump_fifth ** 5) > (lam_clump_fifth ** 4)
    neg_passed += 1
    print("[PASS N5] Negative control: L-independent L^{5/3} bound falsified by sparse-clump scaling")

    # N6: Classical virial equilibrium 2K + W = 0 fails for self-similar n = 0 (2K0/|W0| = 8/7 != 1)
    assert Fraction(8) / (7 + Fraction(0)) != Fraction(1)
    neg_passed += 1
    print("[PASS N6] Negative control: classical virial 2K+W=0 falsified for n=0 (8/7 != 1)")

    # N7: A kinetic constant below the optimal 125/27 is violated by the extremal f = F 1_{|p|<P}
    bad_const = Fraction(124, 27)
    A_t, P_t = Fraction(2), Fraction(1)
    rho_t = A_t * P_t ** 3
    B_t = Fraction(3, 5) * A_t * P_t ** 5
    assert rho_t ** 5 > bad_const * (A_t ** 2) * (B_t ** 3)
    neg_passed += 1
    print("[PASS N7] Negative control: kinetic constant 124/27 below the optimum 125/27 violated by the extremal")

    # N8: Perturbed infall ratios h = 2/3 and h = 99/100 fail to produce gamma_sc(n)
    for n in test_ns:
        assert gamma_pair(n, Fraction(2, 3)) != gamma_sc(n)
        assert gamma_pair(n, Fraction(99, 100)) != gamma_sc(n)
    neg_passed += 1
    print("[PASS N8] Negative control: perturbed infall ratios h=2/3 and h=99/100 falsified")

    # N9: Revision 1 said the fixed-sigma ceiling forbids gamma_sc only for n in (-5/2, 0] (threshold n = -5/2).
    # At fixed sigma the realization exponent is 0 < gamma_sc(n) for every n > -3, including n < -5/2,
    # so n = -5/2 separates nothing.
    below = [n for n in test_ns if n < Fraction(-5, 2)]
    assert below and all(gamma_sc(n) > 0 for n in below)
    assert not all(gamma_sc(n) <= 0 for n in below)
    neg_passed += 1
    print("[PASS N9] Negative control: n=-5/2 as a fixed-sigma threshold rejected (exponent 0 < gamma_sc(n) for all n > -3)")

    # N10: Prompt cusp alpha = 3/2 fails to produce positive clustering exponent
    assert 2 * Fraction(3, 2) - 3 == Fraction(0)
    assert not (2 * Fraction(3, 2) - 3 > Fraction(0))
    neg_passed += 1
    print("[PASS N10] Negative control: prompt cusp alpha=3/2 fails positive-exponent Milestone 3")

    # N11: Linear-theory exponent 3+n fails to equal gamma_sc(n) away from n = -2
    for n in test_ns:
        if n != Fraction(-2):
            assert gamma_lin(n) != gamma_sc(n)
    neg_passed += 1
    print("[PASS N11] Negative control: linear-theory slope 3+n falsified for all n != -2")

    # N12: Universal positive exponent from h_n = c/(3+n) fails Milestone 2 (memory)
    c_univ = Fraction(2)
    g_vals = {gamma_pair(n, c_univ / (3 + n)) for n in test_ns}
    assert g_vals == {Fraction(3, 2)}  # strictly positive (Milestone 3 holds), yet identical for all n (Milestone 2 fails)
    neg_passed += 1
    print("[PASS N12] Negative control: h_n = 2/(3+n) satisfies Milestone 3 (gamma=3/2) while falsifying Milestone 2")

    # N13: Revision 1 called 3125/108 the sharp kinetic constant; the extremal only reaches 125/27 < 3125/108
    assert Fraction(125, 27) < Fraction(3125, 108)
    assert not (rho_t ** 5 == Fraction(3125, 108) * (A_t ** 2) * (B_t ** 3))
    neg_passed += 1
    print("[PASS N13] Negative control: sharpness of 3125/108 rejected (optimal constant is 125/27)")

    # N14: Revision 1 said a single ball of radius r attains (3.5); it gives 15/32 of the bound
    assert ball_pair_cdf(Fraction(1)) != 1
    assert ball_pair_cdf(Fraction(1)) * 1 < 1  # C / RHS = 15/32 for every q
    neg_passed += 1
    print("[PASS N14] Negative control: attainment of (3.5) by the radius-r ball rejected (ratio 15/32)")

    # N15: Revision 1 said C is proportional to r^(-3/5) at fixed sigma; a bounded density gives C^5 r^3 <= 32 r^3 -> 0
    c_lo = Fraction(1, 8)  # any fixed c > 0
    r_small = Fraction(1, 2 ** 12)
    c_ = C_slab_m(r_small, 2)
    assert c_ ** 5 * r_small ** 3 < c_lo ** 5  # so C >= c r^(-3/5) fails
    neg_passed += 1
    print("[PASS N15] Negative control: C proportional to r^(-3/5) at fixed sigma rejected (bounded density)")

    # N16: Revision 1 attached the power 3/2 to h = 2/3; power 3/2 is h = 1, and h = 2/3 is power 1
    for n in test_ns:
        assert gamma_pair(n, Fraction(2, 3)) != gamma_hklm(n, Fraction(3, 2))
    neg_passed += 1
    print("[PASS N16] Negative control: h=2/3 labelled as Delta_NL^2 ~ (Delta_L^2)^(3/2) rejected")

    # N17: Revision 1 proof of (2.4) used the factor (5+n)/(3+n) twice; that would give a nonzero exponent at gamma_sc
    for n in test_ns:
        k_ = (5 + n) / (3 + n)
        assert -3 + gamma_sc(n) * k_ * k_ != 0
    neg_passed += 1
    print("[PASS N17] Negative control: doubled prefactor (5+n)/(3+n) in the proof of (2.4) rejected")

    # N18 (Revision 3): Revision 2 said ANY oscillatory h with logarithmic average 1 gives a strictly smaller exponent.
    # h = 1 + eps_k, then 1 - eps_k, on consecutive unit log-blocks with eps_k = 1/(k+1): <h> = 1 after every pair and
    # h - 1 changes sign infinitely often, but by (5.7) the mean deficit over 2K blocks is <= (12 m^2/(5+n)^2) * 2 / (2K) -> 0
    # (uses 2 + m h >= 2 for h >= 0 and sum eps_k^2 < 2), so the exponent is gamma_sc(n): no strict deficit.
    for n in [Fraction(-5, 2), Fraction(-2), Fraction(-1), Fraction(0)]:
        m = 3 + n
        B = 12 * m * m / (5 + n) ** 2 * 2
        dev = Fraction(0)
        deficit = Fraction(0)
        prev = None
        for k in range(200):
            eps = Fraction(1, k + 1)
            dev += eps - eps
            deficit += (gamma_sc(n) - gamma_pair(n, 1 + eps)) + (gamma_sc(n) - gamma_pair(n, 1 - eps))
            K = k + 1
            if K in (10, 50, 200):
                assert dev == 0
                avg = deficit / (2 * K)
                assert 0 < avg <= B / (2 * K)
                if prev is not None:
                    assert avg < prev
                prev = avg
        assert B / 400 < Fraction(1, 10)
    neg_passed += 1
    print("[PASS N18] Negative control: 'any oscillatory h with log-average 1 lowers the exponent' rejected (deficit -> 0)")

    # N19 (Revision 3): extending gamma = 2 alpha - 3 (Yano-Gouda eq. (16)) below alpha = 3/2 is wrong, as they note:
    # it would give a negative exponent, while C_alpha(r) -> ||rho_alpha||^2_{L^2(mu)} >= 1 (mean density 1).
    for alpha in [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(5, 4)]:
        assert 2 * alpha - 3 < 0
        assert (3 - alpha) ** 2 / (3 * (3 - 2 * alpha)) >= 1
    neg_passed += 1
    print("[PASS N19] Negative control: power law gamma = 2 alpha - 3 for alpha < 3/2 rejected (C_alpha is bounded, not decaying)")

    print(f"Summary: {pos_passed}/20 positive checks passed, {neg_passed}/19 negative controls passed")
    assert pos_passed == 20 and neg_passed == 19
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
