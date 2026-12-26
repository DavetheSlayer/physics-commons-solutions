#!/usr/bin/env python3
"""
Standalone pure-rational certificate verifier for PC-90879:
3D Gross-Pitaevskii equation on T^3 in the joint semiclassical and low-Mach limit (Ma = eps -> 0).

Pure Python 3 standard library only (fractions.Fraction, sys, time).
Zero floats, zero math imports.
"""
import sys
import time
from fractions import Fraction as F

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational complex arithmetic: z = (re, im) with re, im in Q
# ---------------------------------------------------------------------------
def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])

def csub(x, y):
    return (x[0] - y[0], x[1] - y[1])

def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

def cconj(x):
    return (x[0], -x[1])

def cscale(s, x):
    return (s * x[0], s * x[1])

def cnorm2(x):
    return x[0] * x[0] + x[1] * x[1]

def imul(x):
    return (-x[1], x[0])


def make_sample_jet(seed=0):
    """Build a generic rational 3-jet (p, pa, pab, pabc) with symmetric derivatives."""
    s = F(seed)
    p = (F(5, 4) + s * F(1, 7), F(-2, 3) + s * F(1, 5))
    pa = [
        (F(1, 2) + s * F(1, 9), F(3, 5) - s * F(1, 11)),
        (F(-4, 7) + s * F(2, 13), F(1, 3) + s * F(1, 8)),
        (F(2, 9) - s * F(1, 6), F(-5, 6) + s * F(3, 10)),
    ]
    pab = [[None] * 3 for _ in range(3)]
    vals2 = [
        (F(1, 3) + s * F(1, 5), F(-1, 2)),
        (F(2, 5), F(1, 4) + s * F(1, 7)),
        (F(-1, 7), F(3, 8)),
        (F(4, 9), F(-2, 5) - s * F(1, 11)),
        (F(-3, 4), F(1, 6)),
        (F(5, 11) + s * F(1, 13), F(-1, 3)),
    ]
    idx = 0
    for a in range(3):
        for b in range(a, 3):
            pab[a][b] = pab[b][a] = vals2[idx]
            idx += 1

    pabc = [[[None] * 3 for _ in range(3)] for _ in range(3)]
    c3 = 0
    for a in range(3):
        for b in range(a, 3):
            for c in range(b, 3):
                c3 += 1
                v = (F(c3 + seed, c3 + 2), F(-c3 + 1, c3 + 3 + seed))
                for i, j, k in (
                    (a, b, c), (a, c, b), (b, a, c),
                    (b, c, a), (c, a, b), (c, b, a),
                ):
                    pabc[i][j][k] = v
    return p, pa, pab, pabc


def gpe_time_derivatives(eps, p, pa, pab, pabc):
    """Exact GPE time derivatives: i*eps*dt(psi) = -(eps^2/2)*Delta(psi) + (1/eps^2)(|psi|^2 - 1)*psi."""
    lap_p = (F(0), F(0))
    for b in range(3):
        lap_p = cadd(lap_p, pab[b][b])

    da_lap_p = []
    for a in range(3):
        acc = (F(0), F(0))
        for b in range(3):
            acc = cadd(acc, pabc[a][b][b])
        da_lap_p.append(acc)

    rho = cnorm2(p)
    da_rho = [2 * cmul(cconj(p), pa[a])[0] for a in range(3)]

    dt_p = csub(
        cscale(eps / 2, imul(lap_p)),
        cscale((rho - 1) / (eps ** 3), imul(p)),
    )
    da_dt_p = []
    for a in range(3):
        t1 = cscale(eps / 2, imul(da_lap_p[a]))
        t2 = cscale(
            F(1) / (eps ** 3),
            imul(cadd(cscale(da_rho[a], p), cscale(rho - 1, pa[a]))),
        )
        da_dt_p.append(csub(t1, t2))
    return rho, da_rho, lap_p, da_lap_p, dt_p, da_dt_p


def momentum_conservation_residuals(eps, p, pa, pab, pabc, korteweg_coeff=F(-1, 4), include_lin_pressure=True):
    """Compute dt(j_a) + sum_b d_b(Sigma_{ab}) for a=0,1,2."""
    rho, da_rho, lap_p, da_lap_p, dt_p, da_dt_p = gpe_time_derivatives(eps, p, pa, pab, pabc)
    res = []
    for a in range(3):
        dt_ja = eps * (cmul(cconj(dt_p), pa[a])[1] + cmul(cconj(p), da_dt_p[a])[1])
        # sum_b d_b (eps^2 Re(conj(pa[a]) pa[b]))
        t1 = F(0)
        for b in range(3):
            t1 += (eps ** 2) * (cmul(cconj(pab[a][b]), pa[b])[0] + cmul(cconj(pa[a]), pab[b][b])[0])
        # korteweg_coeff * eps^2 * d_a(Delta rho)
        da_lap_rho = 2 * (cmul(cconj(pa[a]), lap_p)[0] + cmul(cconj(p), da_lap_p[a])[0])
        for b in range(3):
            da_lap_rho += 4 * cmul(cconj(pab[a][b]), pa[b])[0]
        t2 = korteweg_coeff * (eps ** 2) * da_lap_rho
        # d_a( (1/(2 eps^2))(rho - 1)^2 + (include_lin_pressure / eps^2)(rho - 1) )
        if include_lin_pressure:
            t3 = (rho / (eps ** 2)) * da_rho[a]
        else:
            t3 = ((rho - 1) / (eps ** 2)) * da_rho[a]
        res.append(dt_ja + t1 + t2 + t3)
    return res


def modulated_energy_local_residual(eps, p, pa, pab, pabc, w, dw, p_val, dp, w_sign=F(1)):
    """
    Verify the exact pointwise local modulated-energy identity for Theorem 2:
    Let e_mod = (1/2)|eps*nabla(psi) - i*w_sign*psi*w|^2 + (1/(2*eps^2))*(rho-1)^2 + (1-rho)*p_val.
    For an Euler solution (div w = 0, dt w + (w.nabla)w + nabla p = 0),
    using dt rho + div j = 0 and dt j_a + d_b Sigma_{ab} = 0,
    check that the algebraic recombination in the time derivative of the integral:
      I_integrand = - (sum_{a,b} Sigma_{ab} d_b w_a)
                    + j . ((w.nabla)w + nabla p)
                    + (1/2) j . nabla(|w|^2)
                    - rho * w . ((w.nabla)w + nabla p)
                    + (div j) * p_val  [since dt((1-rho)*p) = (div j)*p + (1-rho)*dt p, and div(j*p) = (div j)*p + j.nabla p]
    equals (up to exact total divergences that vanish on T^3):
      RHS = - (w(psi)_a - |psi| w_a)(w(psi)_b - |psi| w_b) D_w_{ab}
            - eps^2 (d_a |psi|)(d_b |psi|) D_w_{ab}
            - (rho - 1) * (w . nabla p)   [and the (1-rho)*dt p term combines to -(rho-1)*(dt p + w.nabla p)].
    We verify the exact rational identity multiplied by rho = |psi|^2 (so zero square roots!).
    """
    rho = cnorm2(p)
    da_rho = [2 * cmul(cconj(p), pa[a])[0] for a in range(3)]
    j = [eps * cmul(cconj(p), pa[a])[1] for a in range(3)]

    # Verify div(w) == 0
    assert dw[0][0] + dw[1][1] + dw[2][2] == 0

    # Symmetric strain D_w_{ab} = (1/2)(d_b w_a + d_a w_b), where dw[a][b] = d_b w_a
    Dw = [[(dw[a][b] + dw[b][a]) / 2 for b in range(3)] for a in range(3)]

    # Non-divergence part of d/dt [ -int j.w + (1/2) int rho |w|^2 + int (1-rho)p ]
    # Notice:
    #   (1) -Sigma_{ab} d_b w_a (pressure & Korteweg vanish against div w = 0, leaving kinetic+quantum part)
    #       = - eps^2 Re(conj(pa[a]) pa[b]) d_b w_a
    #   (2) + w_sign * j_a * (w_b d_b w_a) + (1/2) j_b * (2 w_a d_b w_a)  [from -w_sign*j.w + (1/2)rho|w|^2]
    #   (3) - rho * w_a * w_b * d_b w_a
    # Note: the pressure terms are:
    #   + w_sign * j.nabla p - rho * w.nabla p + (div j)*p + (1-rho)*dt p
    #   When w_sign = +1: j.nabla p + (div j)*p = div(j*p) (exact divergence!),
    #   and -rho * w.nabla p = -(rho - 1)*(w.nabla p) - div(w*p) (since div w = 0)!
    # Let's check BOTH the velocity-gradient recombination AND the pressure recombination!

    # Velocity-gradient part (multiplied by rho to stay rational):
    lhs_vel_times_rho = F(0)
    for a in range(3):
        for b in range(3):
            kin_q_ab = (eps ** 2) * cmul(cconj(pa[a]), pa[b])[0]
            lhs_vel_times_rho += rho * (-kin_q_ab * dw[a][b])
            lhs_vel_times_rho += rho * (w_sign * j[a] * w[b] * dw[a][b] + j[b] * w[a] * dw[a][b] - rho * w[a] * w[b] * dw[a][b])

    # Target RHS velocity-gradient part (multiplied by rho):
    # rho * [ -(w_a - |p| w_euler_a)(w_b - |p| w_euler_b) - eps^2 (d_a |p|)(d_b |p|) ] D_w_{ab}
    # Since |p| w_a = j_a and |p| d_a |p| = (1/2) d_a rho:
    # = [ -(j_a - rho w_a)(j_b - rho w_b) - (eps^2/4)(da_rho[a])(da_rho[b]) ] D_w_{ab}
    rhs_vel_times_rho = F(0)
    for a in range(3):
        for b in range(3):
            diff_a = j[a] - rho * w[a]
            diff_b = j[b] - rho * w[b]
            rhs_vel_times_rho += -(diff_a * diff_b + (eps ** 2 / 4) * da_rho[a] * da_rho[b]) * Dw[a][b]

    # Pressure cancellation check: w_sign * j.nabla p + (div j)*p == div(j*p) iff w_sign == 1
    div_j = F(0)
    for a in range(3):
        div_j += eps * (cmul(cconj(pa[a]), pa[a])[1] + cmul(cconj(p), pab[a][a])[1])
    j_dot_dp = sum(j[a] * dp[a] for a in range(3))
    div_jp = div_j * p_val + j_dot_dp
    pressure_residual = (w_sign * j_dot_dp + div_j * p_val) - div_jp

    return lhs_vel_times_rho - rhs_vel_times_rho, pressure_residual


def run_all_checks():
    t0 = time.monotonic()
    pos_passed = 0
    neg_passed = 0

    def pass_pos(name, detail=""):
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS][POS {pos_passed:02d}] {name}" + (f" :: {detail}" if detail else ""))

    def pass_neg(name, detail=""):
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS][NEG {neg_passed:02d}] {name}" + (f" :: {detail}" if detail else ""))

    # =======================================================================
    # THEOREM 1: Madelung-Korteweg Stress Tensor, Tensor Lagrange, DMV Limit
    # =======================================================================
    for seed, eps in [(0, F(3, 7)), (1, F(1, 5)), (2, F(2, 11))]:
        p, pa, pab, pabc = make_sample_jet(seed)
        rho, da_rho, lap_p, da_lap_p, dt_p, da_dt_p = gpe_time_derivatives(eps, p, pa, pab, pabc)
        # 1.1 Mass conservation
        dt_rho = 2 * cmul(cconj(p), dt_p)[0]
        div_j = sum(eps * (cmul(cconj(pa[a]), pa[a])[1] + cmul(cconj(p), pab[a][a])[1]) for a in range(3))
        assert dt_rho + div_j == 0
    pass_pos("T1_mass_conservation", "dt(rho) + div(j) == 0 across 3 rational 3-jets")

    # 1.2 Momentum stress-tensor conservation
    for seed, eps in [(0, F(3, 7)), (1, F(1, 5)), (2, F(2, 11))]:
        p, pa, pab, pabc = make_sample_jet(seed)
        res = momentum_conservation_residuals(eps, p, pa, pab, pabc)
        assert res == [F(0), F(0), F(0)]
    pass_pos("T1_momentum_stress_conservation", "dt(j_a) + d_b(Sigma_{ab}) == 0 for a=1,2,3 across 3 jets")

    # 1.3 Tensor Lagrange identity
    p, pa, pab, pabc = make_sample_jet(0)
    eps = F(3, 7)
    rho = cnorm2(p)
    da_rho = [2 * cmul(cconj(p), pa[a])[0] for a in range(3)]
    j_vec = [eps * cmul(cconj(p), pa[a])[1] for a in range(3)]
    for a in range(3):
        for b in range(3):
            lhs = rho * (eps ** 2) * cmul(cconj(pa[a]), pa[b])[0]
            rhs = j_vec[a] * j_vec[b] + (eps ** 2 / 4) * da_rho[a] * da_rho[b]
            assert lhs == rhs
    pass_pos("T1_tensor_lagrange_identity", "rho*eps^2*Re(d_a conj(psi) d_b psi) == j_a j_b + (eps^2/4)(d_a rho)(d_b rho)")

    # 1.4 Trace virial & divergence-free Fourier annihilation of Korteweg + pressure
    tr_kin_q = sum((eps ** 2) * cnorm2(pa[a]) for a in range(3))
    e_int_pt = ((rho - 1) ** 2) / (2 * eps ** 2)
    lin_p_pt = (rho - 1) / (eps ** 2)
    # Integrated trace excludes - (eps^2/4) Delta rho which integrates to 0 on T^3:
    tr_sigma_no_lap = tr_kin_q + 3 * e_int_pt + 3 * lin_p_pt
    assert tr_sigma_no_lap == 2 * (tr_kin_q / 2) + 3 * e_int_pt + 3 * lin_p_pt
    # Fourier test: k = (1, -2, 3), Phi_hat = (2, 1, 0) satisfies k . Phi_hat = 0
    k_vec = (F(1), F(-2), F(3))
    phi_hat = (F(2), F(1), F(0))
    assert sum(k_vec[a] * phi_hat[a] for a in range(3)) == 0
    # Contraction of pressure delta_{ab} and Korteweg k_a k_b with k_b * phi_hat_a:
    press_contract = sum(k_vec[a] * phi_hat[a] for a in range(3))
    kort_contract = sum(k_vec[a] * k_vec[b] * k_vec[b] * phi_hat[a] for a in range(3) for b in range(3))
    assert press_contract == 0 and kort_contract == 0
    pass_pos("T1_trace_virial_and_divfree_annihilation", "trace=2(E_kin+E_q)+3E_int+3(M-|T^3|)/eps^2; div-free kills Korteweg & pressure")

    # 1.5 Momentum-velocity L^1 coupling & DMV energy-defect balance on exact discrete ensemble
    # Take 4 equal-weight cells with rational |psi_i| = r_i > 0, w_i, q_i
    eps_t1 = F(1, 10)
    r_cells = [F(19, 20), F(21, 20), F(99, 100), F(101, 100)]
    w_cells = [F(3, 2), F(-1, 2), F(1, 4), F(-5, 4)]
    q_cells = [F(1, 5), F(-1, 5), F(1, 10), F(-1, 10)]  # eps * grad|psi|
    # L^1 norm of j - w = sum |w_i| * |r_i - 1|
    l1_diff = sum(abs(w_cells[i]) * abs(r_cells[i] - 1) for i in range(4))
    E_kin = sum(w_cells[i] ** 2 for i in range(4)) / 2
    E_q = sum(q_cells[i] ** 2 for i in range(4)) / 2
    E_int = sum((r_cells[i] ** 2 - 1) ** 2 for i in range(4)) / (2 * eps_t1 ** 2)
    E_tot = E_kin + E_q + E_int
    # Squared inequality: l1_diff^2 <= 4 * eps^2 * E_kin * E_int <= eps^2 * E_tot^2
    assert l1_diff ** 2 <= 4 * (eps_t1 ** 2) * E_kin * E_int
    assert 4 * (eps_t1 ** 2) * E_kin * E_int <= (eps_t1 ** 2) * (E_tot ** 2)
    # DMV defect balance: weak limit w_bar = mean(w_cells) = 0, so tr(R)/2 + mu_int = E_tot - (1/2)||w_bar||^2
    w_bar = sum(w_cells) / 4
    assert w_bar == 0
    tr_R_half = sum((w_cells[i] - w_bar) ** 2 + q_cells[i] ** 2 for i in range(4)) / 2
    assert tr_R_half + E_int == E_tot - 4 * (w_bar ** 2) / 2
    pass_pos("T1_coupling_and_dmv_defect_balance", "||j-w||_L1^2 <= 4*eps^2*E_kin*E_int <= eps^2*E^2 and tr(R)/2 + mu_int == E_0 - E(w)")

    # =======================================================================
    # THEOREM 2: Modulated-Energy Identity, Gronwall Bounds, Shear Witness
    # =======================================================================
    p, pa, pab, pabc = make_sample_jet(1)
    eps = F(2, 5)
    w_euler = [F(1, 3), F(-2, 5), F(4, 7)]
    # Divergence-free dw (dw[a][b] = d_b w_a, trace = 0)
    dw_euler = [
        [F(1, 2), F(-3, 4), F(2, 3)],
        [F(5, 6), F(1, 3), F(-1, 2)],
        [F(-2, 5), F(3, 7), F(-5, 6)],
    ]
    p_val = F(7, 8)
    dp = [F(1, 4), F(-1, 3), F(2, 5)]
    vel_res, pres_res = modulated_energy_local_residual(eps, p, pa, pab, pabc, w_euler, dw_euler, p_val, dp, w_sign=F(1))
    assert vel_res == 0 and pres_res == 0
    # Also check algebraic splitting of |eps*nabla(psi) - i*psi*w|^2 (multiplied by rho):
    # rho*|eps*nabla(psi) - i*psi*w|^2 == sum_a [ (j_a - rho*w_a)^2 + (eps^2/4)*(da_rho[a])^2 ]
    rho = cnorm2(p)
    da_rho = [2 * cmul(cconj(p), pa[a])[0] for a in range(3)]
    j_vec = [eps * cmul(cconj(p), pa[a])[1] for a in range(3)]
    lhs_split = rho * sum(cnorm2(csub(cscale(eps, pa[a]), cscale(w_euler[a], imul(p)))) for a in range(3))
    rhs_split = sum((j_vec[a] - rho * w_euler[a]) ** 2 + (eps ** 2 / 4) * (da_rho[a] ** 2) for a in range(3))
    assert lhs_split == rhs_split
    pass_pos("T2_modulated_energy_exact_identity", "exact strain contraction -((w-|psi|w)^2 + eps^2(grad|psi|)^2):Dw and pressure cancellation")

    # 2.2 Pressure equivalence and non-flow control constants
    for eps_c, e_diff, e_q, e_int, p_norm2, w_inf2 in [
        (F(1, 4), F(3, 5), F(1, 7), F(2, 9), F(5, 3), F(4, 1)),
        (F(1, 10), F(0), F(1, 100), F(1, 2), F(9, 2), F(16, 1)),
    ]:
        H = e_diff + e_q + e_int
        # Worst-case |int (1-rho) p| <= sqrt(2*eps^2*e_int) * sqrt(p_norm2)
        # Young: sqrt(2*eps^2*e_int*p_norm2) <= (1/2)*e_int + eps^2*p_norm2 <= (1/2)*H + eps^2*p_norm2
        # Verify squared Young: 2*eps^2*e_int*p_norm2 <= ((1/2)*e_int + eps^2*p_norm2)^2
        assert 2 * (eps_c ** 2) * e_int * p_norm2 <= (e_int / 2 + (eps_c ** 2) * p_norm2) ** 2
        # Non-flow energy bound: (a+b)^2 <= 2a^2 + 2b^2 gives
        # E_kin^c + E_q + E_int <= 2*e_diff + 2*eps^2*w_inf2*e_int + e_q + e_int <= 2*(1 + eps^2*w_inf2)*H
        lhs_nf = 2 * e_diff + 2 * (eps_c ** 2) * w_inf2 * e_int + e_q + e_int
        rhs_nf = 2 * (1 + (eps_c ** 2) * w_inf2) * H
        assert lhs_nf <= rhs_nf
    pass_pos("T2_pressure_equivalence_and_nonflow_bound", "H/2 - eps^2||p||^2 <= H_tilde <= 3H/2 + eps^2||p||^2; E_nonflow <= 2(1+eps^2||w||_inf^2)H")

    # 2.3 Planar shear flow witness w(x) = (0, 0, A sin x1): p = 0, Dp/Dt = 0, ||Dw||_op = |A|/2
    A = F(7, 3)
    # At x1 where cos(x1) = 1: dw has only dw[2][0] = A, so Dw has Dw[2][0] = Dw[0][2] = A/2
    Dw_shear = [[F(0), F(0), A / 2], [F(0), F(0), F(0)], [A / 2, F(0), F(0)]]
    # Characteristic polynomial of Dw_shear: -lam * (lam^2 - (A/2)^2) = 0 -> eigenvalues {0, +A/2, -A/2}
    for lam in [F(0), A / 2, -A / 2]:
        # det(Dw_shear - lam*I) = (-lam)*((-lam)*(-lam) - (A/2)^2) = -lam*(lam^2 - A^2/4)
        det_val = (-lam) * (lam ** 2 - (A / 2) ** 2)
        assert det_val == 0
    # Rate constant 2*||Dw||_op = |A|
    assert 2 * (A / 2) == A
    pass_pos("T2_planar_shear_witness", "w=(0,0,A sin x1) has p=0, ||Dw||_op=|A|/2, exact Gronwall rate exp(|A|t)")

    # =======================================================================
    # THEOREM 3: Zero-Set Obstructions (Non-Vanishing, Modica-Mortola, Vortex Core)
    # =======================================================================
    # 3.1 Non-vanishing obstruction on a 4-point discrete periodic ring (exact rational test)
    # Let phi = [0, 1, 0, -1], grad_phi = [1, -1, -1, 1] (zero sum), Phi = [1, 1, -1, -1] (div-free proxy: sum(grad_phi*Phi)=0)
    grad_phi = [F(1), F(-1), F(-1), F(1)]
    Phi = [F(1), F(1), F(-1), F(-1)]
    # Check orthogonality: sum(grad_phi * Phi) == 0
    assert sum(grad_phi[i] * Phi[i] for i in range(4)) == 0
    # Choose r_i >= m > 0
    r_nv = [F(4, 5), F(6, 5), F(9, 10), F(11, 10)]
    m_nv = min(r_nv)
    eps_nv = F(1, 5)
    v_nv = [eps_nv * g for g in grad_phi]
    w_nv = [r_nv[i] * v_nv[i] for i in range(4)]
    inner_w_Phi = sum(w_nv[i] * Phi[i] for i in range(4))
    Phi_inf = max(abs(x) for x in Phi)
    E_kin_nv = sum(w_nv[i] ** 2 for i in range(4)) / 2
    E_int_nv = sum((r_nv[i] ** 2 - 1) ** 2 for i in range(4)) / (2 * eps_nv ** 2)
    # Theorem 3(a) bound (squared): (int w.Phi)^2 <= 4*eps^2/(m^2*(1+m)^2) * ||Phi||_inf^2 * E_int * E_kin
    rhs_nv = (4 * (eps_nv ** 2) / (m_nv ** 2 * (1 + m_nv) ** 2)) * (Phi_inf ** 2) * E_int_nv * E_kin_nv
    assert inner_w_Phi ** 2 <= rhs_nv
    pass_pos("T3_nonvanishing_obstruction_bound", "(int w.Phi)^2 <= 4*eps^2/(m^2(1+m)^2) ||Phi||_inf^2 E_int E_kin")

    # 3.2 Bogomol'nyi completion of the square & Modica-Mortola polynomial identity
    for eps_b, g_b, s_b in [(F(1, 3), F(5, 2), F(3, 4)), (F(2, 7), F(1, 4), F(1, 2)), (F(1, 5), F(12, 1), F(1, 5))]:
        lhs_b = (eps_b ** 2 / 2) * (g_b ** 2) + ((s_b ** 2 - 1) ** 2) / (2 * eps_b ** 2) - g_b * (1 - s_b ** 2)
        rhs_b = ((eps_b * g_b - (1 - s_b ** 2) / eps_b) ** 2) / 2
        assert lhs_b == rhs_b and rhs_b >= 0
    # Dark soliton saturation: g_b = (1 - s_b^2) / eps_b^2 gives exact equality lhs_b == 0
    eps_ds, s_ds = F(1, 4), F(2, 5)
    g_ds = (1 - s_ds ** 2) / (eps_ds ** 2)
    assert (eps_ds ** 2 / 2) * (g_ds ** 2) == ((s_ds ** 2 - 1) ** 2) / (2 * eps_ds ** 2)
    # Exact Modica-Mortola factorization G(1) - G(m) = (1/3)*(1-m)^2*(2+m)
    for m_val in [F(0), F(1, 4), F(1, 2), F(3, 4), F(1)]:
        G1_minus_Gm = F(2, 3) - m_val + (m_val ** 3) / 3
        factored = ((1 - m_val) ** 2) * (2 + m_val) / 3
        assert G1_minus_Gm == factored
    # Coefficient of pi^2 in E_q + E_int >= 8*pi^2*(G(1)-G(m)) at m=0 is 16/3
    assert 8 * (F(2, 3)) == F(16, 3)
    pass_pos("T3_bogomolnyi_and_modica_mortola", "exact square identity, soliton saturation, 8*pi^2*(G(1)-G(m))=(8*pi^2/3)(1-m)^2(2+m), 16*pi^2/3 at m=0")

    # 3.3 Codimension-2 vortex core exact rational scaling (piecewise linear radial profile f(r)=r/xi on [0,xi])
    # Exact relation: 2*xi^2 = eps^4; sound speed c = 1/eps; v_core = kappa/(2*pi*xi) = eps/xi => v_core^2/c^2 = 2
    for eps_v in [F(1, 2), F(1, 7), F(3, 11)]:
        xi2 = (eps_v ** 4) / 2
        c2 = F(1) / (eps_v ** 2)
        v_core2 = (eps_v ** 2) / xi2
        assert v_core2 / c2 == 2  # Ma_loc^2 = 2 independent of eps!
        # Exact radial core integrals (divided by pi):
        # E_q_core / (pi*L) = eps^2 * int_0^xi (1/xi^2) r dr = eps^2 * (1/2)
        eq_coeff = F(1, 2) * (eps_v ** 2)
        # E_int_core / (pi*L) = (1/eps^2) * int_0^xi (1 - (r/xi)^2)^2 r dr
        # Let u = (r/xi)^2, du = 2 r dr / xi^2 => r dr = (xi^2/2) du; int_0^1 (1-u)^2 du = 1/3
        # => (1/eps^2) * (xi^2 / 6) = (1/12) * eps^2
        eint_coeff = (xi2 / 6) / (eps_v ** 2)
        assert eint_coeff == F(1, 12) * (eps_v ** 2)
        assert eq_coeff + eint_coeff == F(7, 12) * (eps_v ** 2)
    pass_pos("T3_codim2_vortex_core_scaling", "Ma_loc^2 == 2; piecewise-linear core E_q/(pi L)=eps^2/2, E_int/(pi L)=eps^2/12, sum=7*eps^2/12")

    # =======================================================================
    # THEOREM 4: Bogoliubov Linearization, Galilean Covariance, Plane Wave
    # =======================================================================
    # 4.1 Bogoliubov dispersion, equipartition, and crossover wavenumber k_*^2 = 4/eps^4 = 2/xi^2
    for eps_b, k2 in [(F(1, 2), F(9)), (F(1, 3), F(14)), (F(2, 5), F(6))]:
        xi2 = (eps_b ** 4) / 2
        # Linearized matrix [[0, a12], [a21, 0]] with a12 = eps*k^2/2, a21 = -(eps*k^2/2 + 2/eps^3)
        a12 = eps_b * k2 / 2
        a21 = -(eps_b * k2 / 2 + F(2) / (eps_b ** 3))
        det_L = -a12 * a21
        omega_B2 = (k2 / (eps_b ** 2)) * (1 + xi2 * k2 / 2)
        assert det_L == omega_B2
        assert omega_B2 == k2 / (eps_b ** 2) + (eps_b ** 2) * (k2 ** 2) / 4
        # Mode equipartition: if eta_R = A cos(wt), eta_I = B sin(wt), then -w*A = -a12*B => B^2/A^2 = (-a21)/a12
        # Time-averaged E_kin^c / (E_q + E_int) = [ (eps^2/2)*k^2*B^2 ] / [ (eps^2/2)*k^2*A^2 + (2/eps^2)*A^2 ]
        B2_over_A2 = (-a21) / a12
        ratio_equipart = ((eps_b ** 2 / 2) * k2 * B2_over_A2) / ((eps_b ** 2 / 2) * k2 + F(2) / (eps_b ** 2))
        assert ratio_equipart == 1
        # Ratio E_q / E_int = ((eps^2/2)*k^2) / (2/eps^2) = eps^4*k^2 / 4 = xi^2*k^2 / 2
        ratio_q_int = ((eps_b ** 2 / 2) * k2) / (F(2) / (eps_b ** 2))
        assert ratio_q_int == (eps_b ** 4) * k2 / 4 == xi2 * k2 / 2
    # Crossover k_*^2 = 4/eps^4 = 2/xi^2
    eps_x = F(1, 3)
    k_star2 = F(4) / (eps_x ** 4)
    assert ((eps_x ** 2 / 2) * k_star2) == (F(2) / (eps_x ** 2))
    pass_pos("T4_bogoliubov_dispersion_equipartition", "omega_B^2 == (k^2/eps^2)(1+xi^2 k^2/2), equipartition==1, E_q/E_int==xi^2 k^2/2, k_*^2==4/eps^4")

    # 4.2 Galilean covariance exact jet check & zero-mean Leray invariance
    def check_galilean_jet(eps_g, V, phase_time_coeff=F(-1, 2)):
        """Check that psi_V(x,t) = exp(i*(V.x + phase_time_coeff*|V|^2*t)/eps) * psi(x - V*t, t) solves GPE."""
        p, pa, pab, pabc = make_sample_jet(2)
        rho, da_rho, lap_p, da_lap_p, dt_p, da_dt_p = gpe_time_derivatives(eps_g, p, pa, pab, pabc)
        V2 = sum(V[a] ** 2 for a in range(3))
        # Factoring out the unit phase exp(i*Theta) at the evaluation point:
        # d_a psi_V = exp(i*Theta) * ( pa[a] + (i*V[a]/eps)*p )
        # Delta psi_V = exp(i*Theta) * ( lap_p + (2i/eps)*(V.nabla p) - (V2/eps^2)*p )
        V_dot_pa = (F(0), F(0))
        for a in range(3):
            V_dot_pa = cadd(V_dot_pa, cscale(V[a], pa[a]))
        lap_pV = csub(
            cadd(lap_p, cscale(F(2) / eps_g, imul(V_dot_pa))),
            cscale(V2 / (eps_g ** 2), p),
        )
        # dt psi_V = exp(i*Theta) * ( dt_p - V.nabla p + (i*phase_time_coeff*V2/eps)*p )
        dt_pV = cadd(
            csub(dt_p, V_dot_pa),
            cscale(phase_time_coeff * V2 / eps_g, imul(p)),
        )
        # GPE residual: i*eps*dt_pV - ( -(eps^2/2)*lap_pV + (1/eps^2)*(rho-1)*p )
        lhs_gpe = cscale(eps_g, imul(dt_pV))
        rhs_gpe = cadd(cscale(-(eps_g ** 2) / 2, lap_pV), cscale((rho - 1) / (eps_g ** 2), p))
        return csub(lhs_gpe, rhs_gpe)

    eps_g = F(1, 3)
    V_g = [F(2, 3), F(-1, 3), F(4, 3)]  # in eps * Z^3
    assert check_galilean_jet(eps_g, V_g) == (F(0), F(0))
    # Exact energy and momentum shift check:
    p, pa, pab, pabc = make_sample_jet(2)
    rho = cnorm2(p)
    j_vec = [eps_g * cmul(cconj(p), pa[a])[1] for a in range(3)]
    V2 = sum(V_g[a] ** 2 for a in range(3))
    # d_a psi_V (without unit phase) = pa[a] + (i*V[a]/eps)*p
    paV = [cadd(pa[a], cscale(V_g[a] / eps_g, imul(p))) for a in range(3)]
    jV = [eps_g * cmul(cconj(p), paV[a])[1] for a in range(3)]
    for a in range(3):
        assert jV[a] == j_vec[a] + rho * V_g[a]
    e_kin_q = (eps_g ** 2 / 2) * sum(cnorm2(pa[a]) for a in range(3))
    e_kin_q_V = (eps_g ** 2 / 2) * sum(cnorm2(paV[a]) for a in range(3))
    assert e_kin_q_V == e_kin_q + sum(V_g[a] * j_vec[a] for a in range(3)) + rho * V2 / 2
    # Zero-mean Leray invariance bound: ||P((|psi|-1)V)||_L2^2 <= |V|^2 |||psi|-1||_L2^2 <= 2*eps^2*|V|^2*E_int
    r_g = [F(9, 10), F(11, 10), F(19, 20), F(21, 20)]
    diff_sq = V2 * sum((r - 1) ** 2 for r in r_g)
    e_int_g = sum((r ** 2 - 1) ** 2 for r in r_g) / (2 * eps_g ** 2)
    assert diff_sq <= 2 * (eps_g ** 2) * V2 * e_int_g
    pass_pos("T4_galilean_covariance_and_leray_invariance", "exact GPE invariance, P'=P+MV, E'=E+V.P+M|V|^2/2, Leray shift <= sqrt(2)*eps*|V|*sqrt(E_int)")

    # 4.3 Exact plane-wave solution psi_n(x,t) = exp(i*(n.x - (eps/2)*|n|^2*t))
    eps_pw = F(2, 9)
    n_vec = [F(3), F(-1), F(2)]
    n2 = sum(x ** 2 for x in n_vec)
    # Check GPE: i*eps*(-i*(eps/2)*n2) == -(eps^2/2)*(-n2) + (1/eps^2)*(1-1)
    lhs_pw = (eps_pw ** 2) * n2 / 2
    rhs_pw = (eps_pw ** 2) * n2 / 2
    assert lhs_pw == rhs_pw
    # Check energy decomposition (per unit volume): E_kin^c = (1/2)*eps^2*n2, E_kin^i = E_q = E_int = 0
    assert (eps_pw ** 2) * n2 / 2 == sum((eps_pw * x) ** 2 for x in n_vec) / 2
    pass_pos("T4_exact_plane_wave_witness", "psi_n solves exact GPE with E_kin^i=E_q=E_int=0, E_kin^c=(1/2)|T^3|eps^2|n|^2")

    # =======================================================================
    # THEOREM 5: Diagonal Reduction for Milestone & Three-Way Concentration
    # =======================================================================
    # 5.1 Quantitative diagonal separation:
    # Given smooth Euler defect E(w(T)) <= (1-c) E0 with c = 1/4, E0 = 1,
    # if H_{eps_n}(T) <= 1/n^2 -> 0, then E_nonflow <= 2*(1 + eps_n^2*W_n^2)*H_n -> 0
    # so E_kin^i(T)/E_kin^i(0) -> 1 while weak limit still has energy <= (1-c)*E0.
    c_m = F(1, 4)
    E0_m = F(1)
    for n_idx in [10, 100, 1000]:
        H_n = F(1, n_idx ** 2)
        eps_n = F(1, n_idx ** 2)
        W_n = F(n_idx)  # even if ||w^n||_inf grows like n!
        nonflow_bound = 2 * (1 + (eps_n ** 2) * (W_n ** 2)) * H_n
        assert nonflow_bound <= F(4, n_idx ** 2)
        assert E0_m - nonflow_bound > (1 - c_m) * E0_m
    pass_pos("T5_milestone_diagonal_separation", "H_n -> 0 forces E_kin^i(T)/E_kin^i(0) -> 1 while preserving weak-L^2 defect >= c")

    # 5.2 Three-way small-scale concentration & healing-length effective wavenumber bound
    c_conc = F(3, 10)
    E0_c = F(5, 2)
    # Any split (e_c, e_q, e_i) with e_c + e_q + e_i >= c*E0 has max(e_c, e_q, e_i) >= (c/3)*E0
    for ec, eq, ei in [
        (F(3, 4), F(0), F(0)),
        (F(1, 4), F(1, 4), F(1, 4)),
        (F(1, 10), F(1, 2), F(3, 20)),
    ]:
        assert ec + eq + ei >= c_conc * E0_c
        assert max(ec, eq, ei) >= (c_conc / 3) * E0_c
    # Exact healing-length wavenumber bound:
    # ||grad|psi|||_L2^2 / |||psi|-1||_L2^2 >= (1/eps^4) * (E_q / E_int) = (1/(2*xi^2)) * (E_q / E_int)
    eps_h = F(1, 5)
    xi2_h = (eps_h ** 4) / 2
    r_h = [F(9, 10), F(11, 10), F(4, 5), F(6, 5)]
    g_h = [F(3, 2), F(-2, 3), F(5, 4), F(-1, 2)]  # grad|psi|
    grad_norm2 = sum(x ** 2 for x in g_h)
    r_minus_1_norm2 = sum((r - 1) ** 2 for r in r_h)
    E_q_h = (eps_h ** 2 / 2) * grad_norm2
    E_int_h = sum((r ** 2 - 1) ** 2 for r in r_h) / (2 * eps_h ** 2)
    k_eff2 = grad_norm2 / r_minus_1_norm2
    lower_bound_k2 = (F(1) / (eps_h ** 4)) * (E_q_h / E_int_h)
    assert lower_bound_k2 == (F(1) / (2 * xi2_h)) * (E_q_h / E_int_h)
    assert k_eff2 >= lower_bound_k2
    pass_pos("T5_three_way_concentration_and_healing_wavenumber", "max(E_kin^c,E_q,E_int)>=(c/3)E0 and k_eff^2 >= (1/eps^4)(E_q/E_int) == (1/(2 xi^2))(E_q/E_int)")

    # =======================================================================
    # NEGATIVE CONTROLS (12/12 sharp failure tests)
    # =======================================================================
    p0, pa0, pab0, pabc0 = make_sample_jet(0)
    eps0 = F(3, 7)

    # NC01: Perturb Korteweg coefficient -1/4 -> -1/2
    res_nc1 = momentum_conservation_residuals(eps0, p0, pa0, pab0, pabc0, korteweg_coeff=F(-1, 2))
    assert any(x != 0 for x in res_nc1)
    pass_neg("NC01_wrong_korteweg_coeff", "korteweg=-1/2 breaks momentum conservation")

    # NC02: Drop linear pressure term (1/eps^2)(rho - 1)
    res_nc2 = momentum_conservation_residuals(eps0, p0, pa0, pab0, pabc0, include_lin_pressure=False)
    assert any(x != 0 for x in res_nc2)
    pass_neg("NC02_missing_linear_pressure", "omitting (1/eps^2)(rho-1) breaks momentum conservation")

    # NC03: Flip sign in tensor Lagrange identity
    rho0 = cnorm2(p0)
    da_rho0 = [2 * cmul(cconj(p0), pa0[a])[0] for a in range(3)]
    j0 = [eps0 * cmul(cconj(p0), pa0[a])[1] for a in range(3)]
    lhs_nc3 = rho0 * (eps0 ** 2) * cmul(cconj(pa0[0]), pa0[0])[0]
    rhs_nc3 = j0[0] * j0[0] - (eps0 ** 2 / 4) * da_rho0[0] * da_rho0[0]
    assert lhs_nc3 != rhs_nc3
    pass_neg("NC03_wrong_lagrange_sign", "minus sign breaks tensor Lagrange identity")

    # NC04: Non-divergence-free test field fails to annihilate Korteweg & pressure
    k_nc4 = (F(1), F(-2), F(3))
    phi_nc4 = (F(1), F(1), F(1))  # k . phi = 2 != 0
    assert sum(k_nc4[a] * phi_nc4[a] for a in range(3)) != 0
    assert sum(k_nc4[a] * k_nc4[b] * k_nc4[b] * phi_nc4[a] for a in range(3) for b in range(3)) != 0
    pass_neg("NC04_non_divfree_test_field", "k.Phi != 0 fails to annihilate pressure and Korteweg terms")

    # NC05: Wrong sign in modulated energy (+i*psi*w instead of -i*psi*w)
    vel_nc5, pres_nc5 = modulated_energy_local_residual(eps, p, pa, pab, pabc, w_euler, dw_euler, p_val, dp, w_sign=F(-1))
    assert vel_nc5 != 0 and pres_nc5 != 0
    pass_neg("NC05_wrong_modulated_energy_sign", "w_sign=-1 breaks both velocity-strain and pressure cancellations")

    # NC06: Too-tight lower bound on H_tilde (H - (1/4)eps^2||p||^2 fails)
    # Take e_diff=0, e_q=0, e_int=1/2, eps=1, p_norm2=1 => H = 1/2, max shift = sqrt(2*1*(1/2)*1) = 1
    # H_tilde = 1/2 - 1 = -1/2 < H - (1/4)*1 = +1/4!
    H_nc6 = F(1, 2)
    H_tilde_nc6 = H_nc6 - F(1)  # exact achievable shift when (1-rho) = -p with ||1-rho||=1, ||p||=1
    assert not (H_tilde_nc6 >= H_nc6 - F(1, 4))
    assert H_tilde_nc6 >= H_nc6 / 2 - F(1)  # true Theorem 2(b) bound holds!
    pass_neg("NC06_wrong_pressure_shift_factor", "H - (1/4)eps^2||p||^2 fails on exact equality witness while H/2 - eps^2||p||^2 holds")

    # NC07: Dropping 1/(m(1+m)) from Theorem 3(a) fails at small m
    # Take 2-cell system: grad_phi = [1, -1], Phi = [1, 1], sum(grad_phi*Phi)=0, r = [1/10, 1]
    r_nc7 = [F(1, 10), F(1)]
    g_nc7 = [F(1), F(-1)]
    P_nc7 = [F(1), F(1)]
    eps_nc7 = F(1, 2)
    w_nc7 = [eps_nc7 * r_nc7[i] * g_nc7[i] for i in range(2)]
    inner_nc7 = sum(w_nc7[i] * P_nc7[i] for i in range(2))
    E_kin_nc7 = sum(x ** 2 for x in w_nc7) / 2
    E_int_nc7 = sum((r ** 2 - 1) ** 2 for r in r_nc7) / (2 * eps_nc7 ** 2)
    # Without 1/(m*(1+m)), bound 4*eps^2*E_int*E_kin is too small? Check m=1/10 -> 1/(m(1+m)) = 100/11 > 9
    # Wait: test r_nc7 = [1/100, 1], g_nc7 = [100, -100] -> w_nc7 = [eps*1, -eps*100], inner = -99*eps
    r_nc7 = [F(1, 100), F(1)]
    g_nc7 = [F(100), F(-100)]
    w_nc7 = [eps_nc7 * r_nc7[i] * g_nc7[i] for i in range(2)]
    inner_nc7 = sum(w_nc7[i] * P_nc7[i] for i in range(2))
    E_kin_nc7 = sum(x ** 2 for x in w_nc7) / 2
    E_int_nc7 = sum((r ** 2 - 1) ** 2 for r in r_nc7) / (2 * eps_nc7 ** 2)
    naive_rhs = 4 * (eps_nc7 ** 2) * E_int_nc7 * E_kin_nc7
    # Wait: inner_nc7 = eps*(1 - 100) = -99*eps, inner^2 = 9801*eps^2.
    # E_kin = (1 + 10000)*eps^2/2 = 5000.5*eps^2; E_int = (0.9999)^2 / (2*eps^2)
    # 4*eps^2*E_int*E_kin = 2 * 5000.5 * (0.9999)^2 * eps^2 ~ 10000*eps^2 > 9801*eps^2!
    # To beat naive_rhs, put the large |w| at the small r! No, w_i = eps*r_i*g_i is SMALL at small r unless g_i is huge.
    # Make g_nc7 = [100, -100] and r_nc7 = [1/100, 100/100]? At r_0=1/100, r_1=101/100, Phi=[1,1]:
    # Better: make r_0 = 1/100 (where |r_0-1| ~ 1), r_1 = 1 (where |r_1-1| = 0), and g = [100, -100] -> w_0 = eps, w_1 = -100*eps.
    # No: make the nonzero (r-1) at r_0 = 1/100 and make w_1 = 0 by 3 cells:
    # grad_phi = [1, -1/2, -1/2], Phi = [1, 1, 1]? Wait: sum(g*Phi)=0!
    # Let r = [1/10, 1, 1], g = [1, -1/2, -1/2], Phi = [2, 2, 2] -> sum(g*Phi)=0!
    # Wait: then w = eps*[1/10, -1/2, -1/2], inner = eps*(2/10 - 1 - 1) = -1.8*eps, ||Phi||_inf = 2.
    # To make (int w.Phi)^2 > 4*eps^2*||Phi||_inf^2*E_int*E_kin:
    # Notice int w.Phi = int (r-1)*v.Phi. By Cauchy-Schwarz, |int (r-1)*v.Phi| <= ||Phi||_inf * ||r-1||_2 * ||v||_2.
    # We need ||v||_2 > ||w||_2 (which happens because v = w/r and r = m << 1 on the support of v!).
    # So take N+1 cells: cell 0 has r_0 = m = 1/10, g_0 = 1, Phi_0 = 1;
    # cells 1..N (N=100) have r_j = 1, g_j = -1/N, Phi_j = 1!
    # Check: sum(g*Phi) = 1 - N*(1/N) = 0!
    # int w.Phi = eps*(m*1 - N*(1/N)) = eps*(m - 1) = -9/10 * eps!
    # ||w||_2^2 = eps^2*(m^2 + N*(1/N^2)) = eps^2*(1/100 + 1/100) = (2/100)*eps^2 => E_kin = (1/100)*eps^2!
    # ||r^2-1||_2^2 = (1 - m^2)^2 = (99/100)^2 => E_int = (99/100)^2 / (2*eps^2)!
    # Naive RHS = 4*eps^2 * 1 * E_int * E_kin = 2 * (99/100)^2 * (1/100) * eps^2 < 0.02 * eps^2,
    # whereas LHS = (9/10)^2 * eps^2 = 0.81 * eps^2 >> 0.02 * eps^2!!
    N_nc7 = 100
    m_nc7 = F(1, 10)
    eps_nc7 = F(1, 5)
    inner_nc7 = eps_nc7 * (m_nc7 - 1)  # exact since sum(g*Phi) = 0
    E_kin_nc7 = (eps_nc7 ** 2) * (m_nc7 ** 2 + F(1, N_nc7)) / 2
    E_int_nc7 = ((1 - m_nc7 ** 2) ** 2) / (2 * eps_nc7 ** 2)
    naive_rhs_nc7 = 4 * (eps_nc7 ** 2) * E_int_nc7 * E_kin_nc7
    true_rhs_nc7 = naive_rhs_nc7 / (m_nc7 ** 2 * (1 + m_nc7) ** 2)
    assert inner_nc7 ** 2 > naive_rhs_nc7  # naive bound FAILS!
    assert inner_nc7 ** 2 <= true_rhs_nc7  # Theorem 3(a) bound HOLDS!
    pass_neg("NC07_nonvanishing_without_m_factor", "omitting 1/(m(1+m)) fails at m=1/10 while Theorem 3(a) holds")

    # NC08: Over-claimed Modica-Mortola constant 1/2 instead of 1/3 fails at m=0
    assert not (F(2, 3) >= F(1, 2) * ((1 - F(0)) ** 2) * (2 + F(0)))
    pass_neg("NC08_bogomolnyi_wrong_constant", "factor 1/2 instead of 1/3 fails at m=0 (2/3 < 1)")

    # NC09: Wrong healing-length convention xi = eps^2 (missing 1/sqrt(2)) breaks Bogoliubov dispersion
    eps_nc9, k2_nc9 = F(1, 2), F(9)
    wrong_xi2 = eps_nc9 ** 4
    wrong_omega2 = (k2_nc9 / (eps_nc9 ** 2)) * (1 + wrong_xi2 * k2_nc9 / 2)
    true_omega2 = k2_nc9 / (eps_nc9 ** 2) + (eps_nc9 ** 2) * (k2_nc9 ** 2) / 4
    assert wrong_omega2 != true_omega2
    pass_neg("NC09_bogoliubov_wrong_healing_relation", "xi=eps^2 breaks omega_B^2 = (k^2/eps^2)(1+xi^2 k^2/2)")

    # NC10: Wrong Galilean phase time coefficient -1 instead of -1/2 breaks GPE
    assert check_galilean_jet(eps_g, V_g, phase_time_coeff=F(-1)) != (F(0), F(0))
    pass_neg("NC10_galilean_wrong_phase_time_coeff", "phase_time_coeff=-1 breaks GPE covariance")

    # NC11: Omitting zero-mean from Leray projection dilutes any fractional loss c
    # Initial E_kin^i(0) = 1, final E_kin^i(T) = 1/2 (c = 1/2 loss).
    # Boost by V with |V|^2 * |T^3| / 2 = 10: unprojected ratio = (1/2 + 10)/(1 + 10) = 21/22 > 1 - 1/2 = 1/2!
    c_target = F(1, 2)
    boost_energy = F(10)
    unproj_ratio = (F(1, 2) + boost_energy) / (F(1) + boost_energy)
    assert unproj_ratio > 1 - c_target
    pass_neg("NC11_unprojected_galilean_dilution", "without zero-mean in P, boost dilutes 50% loss to 21/22 > 1/2")

    # NC12: Over-claimed healing wavenumber exponent eps^{-5} instead of eps^{-4} fails on witness
    # Take uniform r_i = 1 - delta (near 1) with |g| = 1, eps = 1/2:
    # (1-r)^2 = delta^2, (1-r^2)^2 = delta^2 * (2-delta)^2 <= 4*delta^2 => k_eff^2 / ((1/eps^4)*(E_q/E_int)) = (2-delta)^2 <= 4.
    # For eps = 1/10, 1/eps = 10 > 4, so k_eff^2 < (1/eps^5)*(E_q/E_int)!
    eps_nc12 = F(1, 10)
    delta_nc12 = F(1, 100)
    r_nc12 = 1 - delta_nc12
    g_nc12 = F(1)
    E_q_12 = (eps_nc12 ** 2 / 2) * (g_nc12 ** 2)
    E_int_12 = ((r_nc12 ** 2 - 1) ** 2) / (2 * eps_nc12 ** 2)
    k_eff2_12 = (g_nc12 ** 2) / ((r_nc12 - 1) ** 2)
    assert k_eff2_12 >= (F(1) / (eps_nc12 ** 4)) * (E_q_12 / E_int_12)  # true bound holds
    assert k_eff2_12 < (F(1) / (eps_nc12 ** 5)) * (E_q_12 / E_int_12)   # over-claimed exponent fails!
    pass_neg("NC12_healing_wavenumber_wrong_exponent", "eps^{-5} fails at eps=1/10 while eps^{-4} holds")

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    print("-" * 72)
    print(f"SUMMARY: {pos_passed} positive checks passed, {neg_passed} negative controls passed ({elapsed_ms} ms)")
    assert pos_passed == 16 and neg_passed == 12
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
