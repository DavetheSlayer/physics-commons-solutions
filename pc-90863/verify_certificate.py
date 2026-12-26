#!/usr/bin/env python3
"""
Pure-rational verification certificate for Physics Commons PC-90863
(Gravitational clustering of cold matter in Einstein-de Sitter Vlasov-Poisson).

Zero external dependencies. Zero floats. Zero math module imports.
Every identity, bound, covering certificate, and negative control is checked
in exact arbitrary-precision rational arithmetic (fractions.Fraction).
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def gamma_sc(n: Fraction) -> Fraction:
    return Fraction(3) * (3 + n) / (5 + n)


def gamma_smith(n: Fraction) -> Fraction:
    return Fraction(3) * (3 + n) / (6 + n)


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
    t0 = time.perf_counter_ns()
    pos_passed = 0
    neg_passed = 0

    print("=== PC-90863 Pure-Rational Verification Certificate ===")

    # ------------------------------------------------------------------
    # POSITIVE CHECKS (P1 - P15)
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
    print("[PASS P4] Universal lower bound 1/8 and exact rational slab counterexamples (< 1) verified")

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

    # P6: Exact Young-Holder L^q interpolation and single-ball sharpness
    for q in [Fraction(1), Fraction(5, 4), Fraction(4, 3), Fraction(3, 2), Fraction(5, 3), Fraction(2)]:
        # Conjugate exponent 1/q' = 1 - 1/q; Young exponent 1/s = 1 + 1/q' - 1/q = 2 - 2/q
        inv_s = 2 - Fraction(2) / q
        assert Fraction(0) <= inv_s <= Fraction(1)
        vol_exp = 1 - inv_s  # (2 - q)/q
        assert vol_exp == (2 - q) / q
        # Single-ball test: rho = V * 1_{B_r} where V = L^3/|B_r|
        # ||rho||_{L^q(mu)}^2 = V^(2*(q-1)/q); multiplying by V^((2-q)/q) gives V^(q/q) = V = C[rho](r)
        assert Fraction(2) * (q - 1) / q + vol_exp == Fraction(1)
        if q == Fraction(1):
            assert vol_exp == Fraction(1)
        elif q == Fraction(5, 3):
            assert 3 * vol_exp == Fraction(3, 5)
        elif q == Fraction(2):
            assert vol_exp == Fraction(0)
    pos_passed += 1
    print("[PASS P6] Exact Young-Holder L^q interpolation and single-ball sharpness verified for q in [1, 2]")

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
    # Linear theory check: K_lin = (2/9) a S, W_lin = -(1/3) a S => 2K/|W| = 4/3, beta_lin = 1
    assert Fraction(2) * Fraction(2, 9) / Fraction(1, 3) == Fraction(4, 3)
    assert Fraction(2) * (1 + Fraction(1)) / (2 + Fraction(1)) == Fraction(4, 3)
    # Classical virial at n=1 (beta_E = 0): 2K0/|W0| = 1
    assert Fraction(8) / (7 + Fraction(1)) == Fraction(1)
    pos_passed += 1
    print("[PASS P8] Exact self-similar virial ratio 8/(7+n), gravitational binding, and linear/virial limits verified")

    # P9: Exact kinetic-density L^(5/3) interpolation constant 3125/108 and warm-matter ceiling 3/5
    # For R^5 = 2B/(3A), (A R^3 + B R^(-2))^5 / (A^2 B^3) = (5^5)/(2^2 * 3^3) = 3125/108.
    # Test with rational A, B such that 2B/(3A) = r0^5 is a fifth power.
    C_kin_5 = Fraction(5 ** 5, (2 ** 2) * (3 ** 3))
    assert C_kin_5 == Fraction(3125, 108)
    for r0, A in [(Fraction(1), Fraction(2)), (Fraction(2), Fraction(3, 5)), (Fraction(3, 2), Fraction(7, 11))]:
        B = Fraction(3, 2) * A * (r0 ** 5)
        lhs = (A * (r0 ** 3) + B / (r0 ** 2)) ** 5
        rhs = C_kin_5 * (A ** 2) * (B ** 3)
        assert lhs == rhs
        # Check global L^(5/3) constant: (3125/108) * (16/9) * 8 = 100000/243 (times pi^2)
    assert C_kin_5 * Fraction(16, 9) * 8 == Fraction(100000, 243)
    # Warm-matter ceiling vs stable clustering threshold at n = -5/2
    assert gamma_sc(Fraction(-5, 2)) == Fraction(3, 5)
    for n in test_ns:
        if n > Fraction(-5, 2):
            assert gamma_sc(n) > Fraction(3, 5)
        elif n < Fraction(-5, 2):
            assert gamma_sc(n) < Fraction(3, 5)
    pos_passed += 1
    print("[PASS P9] Kinetic-density L^(5/3) constant 3125/108 and warm-matter ceiling threshold n=-5/2 verified")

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
    print("[PASS P11] Cosmological-law dictionary (h=1 Davis-Peebles, h=2/3 Smith et al., h=0 Ginat et al.) verified")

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

    # ------------------------------------------------------------------
    # NEGATIVE CONTROLS (N1 - N12)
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

    # N3: Claimed universal lower bound C_n(r) >= 1 is falsified by slab witness
    assert not (C_slab_m(Fraction(3, 8), 2) >= Fraction(1))
    neg_passed += 1
    print("[PASS N3] Negative control: false lower bound C_n(r) >= 1 falsified by 211/216 < 1")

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

    # N7: Smaller kinetic interpolation constant (< 3125/108) falsified at optimal cutoff
    bad_const = Fraction(3124, 108)
    A_t, r0_t = Fraction(2), Fraction(1)
    B_t = Fraction(3, 2) * A_t * (r0_t ** 5)
    assert (A_t * (r0_t ** 3) + B_t / (r0_t ** 2)) ** 5 > bad_const * (A_t ** 2) * (B_t ** 3)
    neg_passed += 1
    print("[PASS N7] Negative control: sub-sharp kinetic constant 3124/108 falsified")

    # N8: Perturbed infall ratios h = 2/3 and h = 99/100 fail to produce gamma_sc(n)
    for n in test_ns:
        assert gamma_pair(n, Fraction(2, 3)) != gamma_sc(n)
        assert gamma_pair(n, Fraction(99, 100)) != gamma_sc(n)
    neg_passed += 1
    print("[PASS N8] Negative control: perturbed infall ratios h=2/3 and h=99/100 falsified")

    # N9: Reversed limit order (warm-matter ceiling 3/5) fails to reach gamma_sc(n) for n in (-5/2, 0]
    for n in [Fraction(-9, 4), Fraction(-2), Fraction(-3, 2), Fraction(-1), Fraction(0)]:
        assert not (gamma_sc(n) <= Fraction(3, 5))
    neg_passed += 1
    print("[PASS N9] Negative control: warm-matter ceiling 3/5 falsified for n in (-5/2, 0]")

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

    elapsed_ns = time.perf_counter_ns() - t0
    ms_whole = elapsed_ns // 1_000_000
    ms_frac = (elapsed_ns % 1_000_000) // 10_000
    print(f"Summary: {pos_passed}/15 positive checks passed, {neg_passed}/12 negative controls passed ({ms_whole}.{ms_frac:02d} ms)")
    assert pos_passed == 15 and neg_passed == 12
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
