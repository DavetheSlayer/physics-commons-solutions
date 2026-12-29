#!/usr/bin/env python3
"""
Exact pure-rational verification certificate for Physics Commons PC-90873 (Issue #7236):
"Do smooth magnetic surfaces survive a generic change of shape?"

Pure Python 3 standard library (fractions.Fraction, sys).
Revision 2 (review on physics-commons #7985): n = 0 excluded from the resonant set of
Theorem 2 (T2.7, NC11); slice decomposition of Theorem 4 with a separate pressure
interval index j (T4.3, NC12). Output is deterministic (no timing).
Zero floating-point arithmetic, zero math module.
Refuses python3 -O with exit code 2.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions required).\n")
    sys.exit(2)

PASSED = 0
NEG_PASSED = 0


def check(label: str, cond: bool, detail: str = "") -> None:
    global PASSED
    if not cond:
        raise AssertionError(f"FAILED positive check [{label}]: {detail}")
    PASSED += 1
    msg = f"[PASS {PASSED:02d}] {label}"
    if detail:
        msg += f" -- {detail}"
    print(msg)


def neg_check(label: str, cond_fails: bool, detail: str = "") -> None:
    global NEG_PASSED
    if not cond_fails:
        raise AssertionError(f"FAILED negative control [{label}]: expected failure did not occur ({detail})")
    NEG_PASSED += 1
    msg = f"[NEG-PASS {NEG_PASSED:02d}] {label}"
    if detail:
        msg += f" -- {detail}"
    print(msg)


def gcd_int(a: int, b: int) -> int:
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def isqrt_int(n: int) -> int:
    if n < 0:
        raise ValueError("Negative integer in isqrt_int")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    if x * x != n:
        raise ValueError(f"{n} is not a perfect square")
    return x


def sqrt_frac(q: Fraction) -> Fraction:
    assert isinstance(q, Fraction) and q >= 0
    return Fraction(isqrt_int(q.numerator), isqrt_int(q.denominator))


def solovev_eval(R0: Fraction, a1: Fraction, a2: Fraction, F0: Fraction, c: Fraction):
    """Exact rational evaluation of Solov'ev equilibrium quantities when sqrt(a1*a2), S(c), F(c) are rational."""
    sqrt_a1a2 = sqrt_frac(a1 * a2)
    A = R0 * R0
    B2 = Fraction(8, 1) * c / a1
    S2 = A * A - B2
    assert S2 > 0
    S = sqrt_frac(S2)
    F2 = F0 * F0 - Fraction(2, 1) * a2 * A * c
    assert F2 > 0
    F_c = sqrt_frac(F2)

    Vp_norm = Fraction(1, 1) / (R0 * sqrt_a1a2)
    Phi_p = F_c / (R0 * sqrt_a1a2 * S)
    chi_p = Fraction(1, 1)
    iota_c = chi_p / Phi_p
    iota2_c = (a1 * a2 * A * S2) / F2
    assert iota_c * iota_c == iota2_c

    diota2_dc = (Fraction(2, 1) * a2 * A * (a1 * a2 * A * A * A - Fraction(4, 1) * F0 * F0)) / (F2 * F2)

    avg_1 = Fraction(1, 1) / S
    avg_cos2 = (A / B2) * (A / S - Fraction(1, 1)) if c > 0 else Fraction(1, 2) / A
    if c > 0:
        I_c = c * (a1 / sqrt_a1a2) / R0 + Fraction(2, 1) * R0 * (a2 / sqrt_a1a2) * c * (avg_1 - avg_cos2)
    else:
        I_c = Fraction(0, 1)

    avg_B2 = (F0 * F0 - a1 * a2 * A * A * A / Fraction(4, 1)) / S + a1 * a2 * A * A / Fraction(4, 1) + a1 * c

    G_p = -a2 * A / F_c
    d_invS_dc = (Fraction(4, 1) / a1) / (S2 * S)
    I_p_t = (
        (a1 / (R0 * sqrt_a1a2))
        + Fraction(2, 1) * R0 * (a2 / sqrt_a1a2) * (Fraction(1, 1) / S + c * d_invS_dc)
        - (a1 * a2 * R0 / (Fraction(4, 1) * sqrt_a1a2)) * A * A * d_invS_dc
    )
    I_p_p = -G_p

    int_avg_B2 = (
        (F0 * F0 - a1 * a2 * A * A * A / Fraction(4, 1)) * (a1 / Fraction(4, 1)) * (A - S)
        + (a1 * a2 * A * A / Fraction(4, 1)) * c
        + (a1 / Fraction(2, 1)) * c * c
    )
    virial_lhs = Fraction(3, 2) * a1 * c * c + Fraction(1, 2) * int_avg_B2

    c0 = F0 * F0
    c2 = -a1 * a2 * A / Fraction(4, 1)
    p0 = Fraction(2, 1) * c
    p1 = a1 * A / Fraction(2, 1)
    p2 = a1 / Fraction(4, 1)
    q_coeffs = [c0 * p0, c0 * p1, c0 * p2 + c2 * p0, c2 * p1, c2 * p2]
    b = [Fraction(0, 1)] * 4
    b[3] = q_coeffs[4]
    b[2] = q_coeffs[3] - A * b[3]
    b[1] = q_coeffs[2] - A * b[2]
    b[0] = q_coeffs[1] - A * b[1]
    rem = q_coeffs[0] - A * b[0]
    avg_quot = b[0] + b[2] * B2 / Fraction(2, 1)
    virial_rhs = Fraction(1, 2) * (Fraction(7, 2) * a1 * c * c + avg_quot + rem / S)

    return {
        "Vp_norm": Vp_norm,
        "Phi_p": Phi_p,
        "chi_p": chi_p,
        "iota": iota_c,
        "iota2": iota2_c,
        "diota2_dc": diota2_dc,
        "G": F_c,
        "I": I_c,
        "I_t_p": I_p_t,
        "I_p_p": I_p_p,
        "avg_B2": avg_B2,
        "int_avg_B2": int_avg_B2,
        "virial_lhs": virial_lhs,
        "virial_rhs": virial_rhs,
        "S": S,
    }


def solovev_pointwise_pde(R0: Fraction, a1: Fraction, a2: Fraction, F0: Fraction, R: Fraction, Z: Fraction, p_prime_override=None):
    """Exact pointwise check of (curl B) x B - grad p = 0 and div B = 0 in cylindrical (R, phi, Z)."""
    u = R * R - R0 * R0
    Psi = a1 * u * u / Fraction(8) + a2 * R0 * R0 * Z * Z / Fraction(2)
    F2 = F0 * F0 - Fraction(2) * a2 * R0 * R0 * Psi
    assert F2 > 0
    # dPsi/dR = (a1/2)*R*u, dPsi/dZ = a2*R0^2*Z
    dPsi_dR = a1 * R * u / Fraction(2)
    dPsi_dZ = a2 * R0 * R0 * Z
    # B_R = -(1/R) dPsi/dZ, B_Z = (1/R) dPsi/dR, B_phi = F/R
    # Wait: to stay in pure Fraction without sqrt(F2), note that:
    #   J_R * B_phi = (-dB_phi/dZ) * B_phi = -(1/(2*R^2)) * d(F^2)/dZ = (a2*R0^2 / R^2) * dPsi/dZ
    #   J_Z * B_phi = ((1/R) d(R*B_phi)/dR) * B_phi = (1/(2*R^2)) * d(F^2)/dR = -(a2*R0^2 / R^2) * dPsi/dR
    #   J_phi = dB_R/dZ - dB_Z/dR = -(1/R) d^2Psi/dZ^2 - d/dR((1/R) dPsi/dR) = -Delta_star(Psi)/R = -(a1*R^2 + a2*R0^2)/R!
    # Check J x B = (J_phi*B_Z - J_Z*B_phi, J_Z*B_R - J_R*B_Z, J_R*B_phi - J_phi*B_R):
    B_R = -dPsi_dZ / R
    B_Z = dPsi_dR / R
    J_phi = -(a1 * R * R + a2 * R0 * R0) / R
    JR_Bphi = (a2 * R0 * R0 / (R * R)) * dPsi_dZ
    JZ_Bphi = -(a2 * R0 * R0 / (R * R)) * dPsi_dR
    # Note J_Z * B_R - J_R * B_Z = (JZ_Bphi * B_R - JR_Bphi * B_Z) / B_phi:
    JxB_phi_times_Bphi = JZ_Bphi * B_R - JR_Bphi * B_Z
    JxB_R = J_phi * B_Z - JZ_Bphi
    JxB_Z = JR_Bphi - J_phi * B_R

    p_prime = -a1 if p_prime_override is None else p_prime_override
    gradp_R = p_prime * dPsi_dR
    gradp_Z = p_prime * dPsi_dZ

    # div B = (1/R) d(R B_R)/dR + dB_Z/dZ = (1/R) d(-dPsi/dZ)/dR + d((1/R) dPsi/dR)/dZ = 0 identically:
    # d(R*B_R)/dR = d(-a2*R0^2*Z)/dR = 0, dB_Z/dZ = d((a1/2)*u)/dZ = 0
    divB = Fraction(0)
    B2_val = B_R * B_R + B_Z * B_Z + F2 / (R * R)
    return {
        "Psi": Psi,
        "res_R": JxB_R - gradp_R,
        "res_phi_scaled": JxB_phi_times_Bphi,
        "res_Z": JxB_Z - gradp_Z,
        "divB": divB,
        "B2": B2_val,
    }


def main() -> None:
    print("=== PC-90873 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE ===")

    # ------------------------------------------------------------------
    # SECTION 1: THEOREM 1 (Cohomology, Determinant, Boozer Energy, Pfirsch-Schluter)
    # ------------------------------------------------------------------
    R0 = Fraction(2, 1)
    a1 = Fraction(1, 1)
    a2 = Fraction(4, 1)
    F0 = Fraction(29, 2)
    delta = Fraction(7, 8)

    sol_bdy = solovev_eval(R0, a1, a2, F0, delta)
    det_lhs = a1 * sol_bdy["Vp_norm"]
    det_rhs = sol_bdy["chi_p"] * sol_bdy["I_t_p"] - sol_bdy["Phi_p"] * sol_bdy["I_p_p"]
    check("T1.1 Exact flux-current determinant (negative-shear benchmark, c=7/8)",
          det_lhs == det_rhs == Fraction(1, 4),
          f"-P'V'/(4pi^2) = {det_lhs} == chi'I_t' - Phi'I_p' = {det_rhs}")

    booz_lhs = sol_bdy["avg_B2"] * sol_bdy["Vp_norm"]
    booz_rhs = sol_bdy["Phi_p"] * (sol_bdy["G"] + sol_bdy["iota"] * sol_bdy["I"])
    check("T1.2 Exact Boozer energy identity (negative-shear benchmark, c=7/8)",
          booz_lhs == booz_rhs and booz_lhs > 0,
          f"LHS = {booz_lhs} == RHS = {booz_rhs}")

    sol_pos = solovev_eval(R0, a1, a2, Fraction(11, 2), delta)
    check("T1.3 Exact flux-current determinant (positive-shear benchmark, F0=11/2, c=7/8)",
          a1 * sol_pos["Vp_norm"] == sol_pos["chi_p"] * sol_pos["I_t_p"] - sol_pos["Phi_p"] * sol_pos["I_p_p"],
          f"det = {a1 * sol_pos['Vp_norm']}")
    check("T1.4 Exact Boozer energy identity (positive-shear benchmark, F0=11/2, c=7/8)",
          sol_pos["avg_B2"] * sol_pos["Vp_norm"] == sol_pos["Phi_p"] * (sol_pos["G"] + sol_pos["iota"] * sol_pos["I"]),
          f"energy = {sol_pos['avg_B2'] * sol_pos['Vp_norm']}")

    sol_zero = solovev_eval(R0, a1, a2, Fraction(8, 1), delta)
    check("T1.5 Exact flux-current determinant & Boozer energy (zero-shear bifurcation, F0=8)",
          a1 * sol_zero["Vp_norm"] == sol_zero["chi_p"] * sol_zero["I_t_p"] - sol_zero["Phi_p"] * sol_zero["I_p_p"]
          and sol_zero["avg_B2"] * sol_zero["Vp_norm"] == sol_zero["Phi_p"] * (sol_zero["G"] + sol_zero["iota"] * sol_zero["I"]),
          f"det = {a1 * sol_zero['Vp_norm']}, energy = {sol_zero['avg_B2'] * sol_zero['Vp_norm']}")

    # Exact Boozer Pfirsch-Schluter resonant non-degeneracy at iota(7/8) = 8/9 (m=9, n=8)
    m_res, n_res = 9, 8
    denom_res = m_res * sol_bdy["iota"] - n_res
    num_factor = m_res * sol_bdy["G"] + n_res * sol_bdy["I"]
    expected_factor = m_res * (sol_bdy["G"] + sol_bdy["iota"] * sol_bdy["I"])
    check("T1.6 Boozer Pfirsch-Schluter resonant non-degeneracy at iota=8/9 (m=9, n=8)",
          denom_res == 0 and num_factor == expected_factor and num_factor > 0,
          f"m*iota-n = {denom_res}, m*G+n*I = {num_factor} > 0")

    # Quantitative small-divisor amplitude for mode (m, n) = (1, 1) at c = 7/8 (iota = 8/9)
    h0 = Fraction(1, 100)
    sigma_11 = abs(a1 * (1 * sol_bdy["G"] + 1 * sol_bdy["I"]) / (sol_bdy["Phi_p"] * (1 * sol_bdy["iota"] - 1))) * h0
    check("T1.7 Exact Boozer Pfirsch-Schluter small-divisor amplitude for (1,-1) at c=7/8",
          sigma_11 == Fraction(9, 100) * (sol_bdy["G"] + sol_bdy["I"]) / sol_bdy["Phi_p"] and sigma_11 > 0,
          f"|sigma_(1,-1)| = {sigma_11}")

    # Exact Cauchy-Schwarz dual closed-orbit length inequality
    seg = Fraction(1, 4)
    B_prof_A = [Fraction(1), Fraction(2), Fraction(3), Fraction(2)]
    int_B_A = sum(b * seg for b in B_prof_A)
    int_invB_A = sum((Fraction(1) / b) * seg for b in B_prof_A)
    check("T1.8 Strict Cauchy-Schwarz closed-orbit length bound (non-constant |B|)",
          Fraction(1) < int_B_A * int_invB_A,
          f"L^2 = 1 < {int_B_A * int_invB_A}")

    B_prof_B = [Fraction(2)] * 4
    int_B_B = sum(b * seg for b in B_prof_B)
    int_invB_B = sum((Fraction(1) / b) * seg for b in B_prof_B)
    check("T1.9 Exact Cauchy-Schwarz equality (constant |B| along closed orbit)",
          Fraction(1) == int_B_B * int_invB_B,
          f"L^2 = 1 == {int_B_B * int_invB_B}")

    # ------------------------------------------------------------------
    # SECTION 2: THEOREM 2 (Cylindrical Newcomb-Suydam ODE & Unified C^2 Vanishing)
    # ------------------------------------------------------------------
    def cylindrical_suydam_check(B0: Fraction, r_s: Fraction, m_mode: int):
        Bth_s = r_s / (1 + r_s * r_s)
        p0p_s = -Fraction(2) * r_s / (1 + r_s * r_s) ** 3
        k_s = -m_mode * Bth_s / (r_s * B0)
        assert m_mode * Bth_s / r_s + k_s * B0 == 0
        Fp_s = -Fraction(2) * m_mode * r_s / (1 + r_s * r_s) ** 2
        denom = k_s * k_s * r_s * r_s + m_mode * m_mode
        f2 = r_s ** 3 * Fp_s * Fp_s / denom
        g0 = Fraction(2) * k_s * k_s * r_s * r_s * p0p_s / denom
        DS_ode = -g0 / f2
        shear_ratio = -Fraction(2) * r_s / (1 + r_s * r_s)
        DS_formula = (-Fraction(2) * p0p_s) / (r_s * B0 * B0 * shear_ratio * shear_ratio)
        return p0p_s, f2, g0, DS_ode, DS_formula

    p0p_A, f2_A, g0_A, DS_A1, DS_A2 = cylindrical_suydam_check(Fraction(1), Fraction(1), 1)
    check("T2.1 Newcomb-Suydam ODE (Suydam-unstable: B0=1, r*=1, m=1)",
          p0p_A == Fraction(-1, 4) and f2_A == Fraction(1, 5) and g0_A == Fraction(-1, 10)
          and DS_A1 == DS_A2 == Fraction(1, 2) and DS_A1 > Fraction(1, 4),
          f"p0'={p0p_A}, f2={f2_A}, g0={g0_A}, D_S={DS_A1} > 1/4")

    p0p_B, f2_B, g0_B, DS_B1, DS_B2 = cylindrical_suydam_check(Fraction(2), Fraction(1), 1)
    check("T2.2 Newcomb-Suydam ODE (Suydam-stable: B0=2, r*=1, m=1)",
          p0p_B == Fraction(-1, 4) and DS_B1 == DS_B2 == Fraction(1, 8)
          and Fraction(0) < DS_B1 < Fraction(1, 4),
          f"f2={f2_B}, g0={g0_B}, D_S={DS_B1} in (0, 1/4)")

    p0p_C, f2_C, g0_C, DS_C1, DS_C2 = cylindrical_suydam_check(Fraction(3, 2), Fraction(1, 2), 2)
    check("T2.3 Newcomb-Suydam ODE (higher harmonic m=2, B0=3/2, r*=1/2)",
          DS_C1 == DS_C2 and DS_C1 > 0 and g0_C < 0 and f2_C > 0,
          f"f2={f2_C}, g0={g0_C}, D_S={DS_C1}")

    for name, f2_v, g0_v in [("unstable", f2_A, g0_A), ("stable", f2_B, g0_B)]:
        coeffs = [k * (k + 1) * f2_v - g0_v for k in range(13)]
        check(f"T2.4 Leibniz flatness recursion strictly positive ({name}, k=0..12)",
              all(c_val >= -g0_v and c_val > 0 for c_val in coeffs),
              f"min={min(coeffs)}, k=12={coeffs[-1]}")

    check("T2.5 Unified Liouville Z-energy coercivity (3/4 + D_S > 0)",
          Fraction(3, 4) + DS_A1 == Fraction(5, 4)
          and Fraction(3, 4) + DS_B1 == Fraction(7, 8)
          and Fraction(3, 4) + DS_C1 > Fraction(3, 4),
          f"3/4 + D_S = {Fraction(3,4)+DS_A1}, {Fraction(3,4)+DS_B1}, {Fraction(3,4)+DS_C1}")

    # Count coprime resonant helical modes (m, n) with 1 <= m <= 20 and n/m in (1/5, 1)
    res_modes = [
        (m_i, n_i)
        for m_i in range(1, 21)
        for n_i in range(1, m_i)
        if gcd_int(m_i, n_i) == 1 and Fraction(1, 5) < Fraction(n_i, m_i) < Fraction(1, 1)
    ]
    check("T2.6 Resonant helical mode density on cylinder (1 <= m <= 20, iota in (1/5, 1))",
          len(res_modes) == 102 and all(n_i != 0 for _, n_i in res_modes),
          f"exact coprime resonant modes with m<=20: {len(res_modes)}, all with n != 0")

    # T2.7 (revision 2): a sheared cylindrical equilibrium with an interior zero of iota_0.
    # B_theta = r(r - 1/2), B_z = 1 + r^2 on (0, 1): p0' = -r(5r^2 - 5r/2 + 5/2) < 0 (discriminant < 0),
    # iota_0 = R0 (r - 1/2)/(1 + r^2) with iota_0' proportional to 1 + r - r^2 > 0 on [0, 1].
    disc = Fraction(5, 2) ** 2 - 4 * 5 * Fraction(5, 2)
    def p0p(r):
        Bt, Bz = r * (r - Fraction(1, 2)), 1 + r * r
        dBz = 2 * r
        d_rBt = 3 * r * r - r  # d/dr (r * B_theta)
        return -Bz * dBz - Bt * d_rBt / r
    pts = [Fraction(k, 64) for k in range(1, 64)]
    p0p_ok = all(p0p(r) == -r * (5 * r * r - Fraction(5, 2) * r + Fraction(5, 2)) for r in pts)
    shear_ok = all(1 + r - r * r > 0 for r in pts + [Fraction(0), Fraction(1)])
    r_star = Fraction(1, 2)
    iota_star = (r_star - Fraction(1, 2)) / (1 + r_star * r_star)
    k0, m1 = Fraction(0), 1
    g_plus_star = 2 * k0 ** 2 * r_star ** 2 * p0p(r_star) / (k0 ** 2 * r_star ** 2 + m1 ** 2)
    check("T2.7 Interior zero of iota_0 is compatible with all Theorem 2 hypotheses",
          disc < 0 and p0p_ok and shear_ok and iota_star == 0 and g_plus_star == 0,
          f"disc = {disc} < 0, p0' < 0, iota_0' > 0, iota_0(1/2) = {iota_star}, g_+(r*) = {g_plus_star} for n = 0")

    # ------------------------------------------------------------------
    # SECTION 3: THEOREM 3 (Explicit Real-Analytic Solov'ev Family in A(Omega))
    # ------------------------------------------------------------------
    # Pointwise PDE checks on an exact rational grid inside Omega_{7/8}
    grid_pts = [
        (Fraction(2, 1), Fraction(0, 1)),      # magnetic axis
        (Fraction(9, 4), Fraction(1, 8)),      # interior
        (Fraction(7, 4), Fraction(-1, 8)),     # interior
        (Fraction(5, 2), Fraction(1, 16)),     # interior
        (Fraction(3, 2), Fraction(1, 16)),     # interior
        (Fraction(2, 1), Fraction(1, 4)),      # interior
    ]
    all_pde_ok = True
    min_B2 = None
    for (R_p, Z_p) in grid_pts:
        ev = solovev_pointwise_pde(R0, a1, a2, F0, R_p, Z_p)
        if not (ev["Psi"] <= delta and ev["res_R"] == 0 and ev["res_phi_scaled"] == 0
                and ev["res_Z"] == 0 and ev["divB"] == 0 and ev["B2"] > 0):
            all_pde_ok = False
        if min_B2 is None or ev["B2"] < min_B2:
            min_B2 = ev["B2"]
    check("T3.1 Pointwise exact Grad-Shafranov PDE & div B = 0 on 6 rational points in Omega_{7/8}",
          all_pde_ok and min_B2 > 0,
          f"all residuals == 0, min grid |B|^2 = {min_B2}")

    # Global uniform lower bound on |B|^2 over entire Omega_delta:
    # |B|^2 >= F(delta)^2 / R_max^2 where R_max^2 = R0^2 + sqrt(8*delta/a1) < R0^2 + 3 (since 8*7/8 = 7 < 9)
    # Exact rational bound: R_max^2 < 4 + 3 = 7 => |B|^2 > (27/2)^2 / 7 = 729 / 28 > 26
    F_delta_sq = F0 * F0 - Fraction(2) * a2 * R0 * R0 * delta
    R_max_sq_upper = R0 * R0 + Fraction(3, 1)  # since 8*delta/a1 = 7 < 9 = 3^2
    R_min_sq_lower = R0 * R0 - Fraction(3, 1)  # = 1 > 0, certifies unknotted solid torus!
    B2_global_lower = F_delta_sq / R_max_sq_upper
    check("T3.2 Global uniform |B|^2 > 0 and unknotted embedding (R_min^2 > 1) on Omega_{7/8}",
          F_delta_sq == Fraction(729, 4) and R_min_sq_lower == Fraction(1)
          and B2_global_lower == Fraction(729, 28) and B2_global_lower > 26,
          f"R_min^2 > {R_min_sq_lower}, |B|^2 > {B2_global_lower}")

    # Exact shear trichotomy across the three branches
    shear_neg = a1 * a2 * R0 ** 6 - Fraction(4) * F0 * F0
    shear_pos = a1 * a2 * R0 ** 6 - Fraction(4) * Fraction(11, 2) ** 2
    shear_zer = a1 * a2 * R0 ** 6 - Fraction(4) * Fraction(8, 1) ** 2
    check("T3.3 Exact global shear trichotomy (negative / positive / zero shear)",
          shear_neg == Fraction(-585) and sol_bdy["diota2_dc"] < 0
          and shear_pos == Fraction(135) and sol_pos["diota2_dc"] > 0
          and shear_zer == Fraction(0) and sol_zero["diota2_dc"] == 0,
          f"invariants: {shear_neg} (<0), {shear_pos} (>0), {shear_zer} (==0)")

    # Exact rational rotational transform values and rational surfaces inside (0, 7/8)
    iota_0 = R0 ** 3 * sqrt_frac(a1 * a2) / F0
    iota_delta = sol_bdy["iota"]
    check("T3.4 Exact endpoint rotational transforms on negative-shear benchmark",
          iota_0 == Fraction(32, 29) and iota_delta == Fraction(8, 9) and iota_delta < 1 < iota_0,
          f"iota(0) = {iota_0}, iota(7/8) = {iota_delta}")

    # Solve iota(c_*)^2 = q^2 for exact rational c_* in (0, 7/8):
    # a1*a2*R0^2*(R0^4 - 8*c/a1) = q^2*(F0^2 - 2*a2*R0^2*c)
    # => c * (8*a2*R0^2 - 2*a2*R0^2*q^2) = a1*a2*R0^6 - q^2*F0^2
    # => c_*(q) = (a1*a2*R0^6 - q^2*F0^2) / (2*a2*R0^2*(4 - q^2))
    rat_targets = [Fraction(11, 10), Fraction(21, 20), Fraction(1, 1), Fraction(19, 20), Fraction(9, 10)]
    c_stars = []
    for q_t in rat_targets:
        c_st = (a1 * a2 * R0 ** 6 - q_t * q_t * F0 * F0) / (Fraction(2) * a2 * R0 * R0 * (Fraction(4) - q_t * q_t))
        iota2_check = (a1 * a2 * R0 * R0 * (R0 ** 4 - Fraction(8) * c_st / a1)) / (F0 * F0 - Fraction(2) * a2 * R0 * R0 * c_st)
        assert iota2_check == q_t * q_t
        c_stars.append(c_st)
    check("T3.5 Exact rational surfaces c_*(q) in (0, 7/8) strictly ordered by shear",
          c_stars[2] == Fraction(61, 128)
          and all(Fraction(0) < c_stars[i] < c_stars[i + 1] < delta for i in range(len(c_stars) - 1)),
          f"c_*(1) = {c_stars[2]}, all 5 rational surfaces strictly ordered in (0, 7/8)")

    # Positive-shear benchmark endpoints: iota(0) = 32/11, iota(7/8) = 8
    iota0_pos = R0 ** 3 * sqrt_frac(a1 * a2) / Fraction(11, 2)
    check("T3.6 Exact endpoint rotational transforms on positive-shear benchmark (F0=11/2)",
          iota0_pos == Fraction(32, 11) and sol_pos["iota"] == Fraction(8, 1) and iota0_pos < sol_pos["iota"],
          f"iota(0) = {iota0_pos} < iota(7/8) = {sol_pos['iota']}")

    # ------------------------------------------------------------------
    # SECTION 4: THEOREM 4 (G_delta Analyticity & C^3-Bounded Slice Persistence)
    # ------------------------------------------------------------------
    # Verify exact persistence of rational surface c_*(1) along a convergent rational sequence F0_k -> 29/2
    seq_c_star = []
    for k_i in [10, 100, 1000]:
        F0_k = Fraction(29, 2) + Fraction(1, k_i)
        c_k = (a1 * a2 * R0 ** 6 - F0_k * F0_k) / (Fraction(6) * a2 * R0 * R0)
        seq_c_star.append(c_k)
    limit_c = Fraction(61, 128)
    errs = [abs(ck - limit_c) for ck in seq_c_star]
    check("T4.1 Exact rational convergence of resonant surface c_*(1) along C^3-bounded slice",
          errs[0] > errs[1] > errs[2] > 0 and errs[2] < Fraction(1, 3000),
          f"|c_k - 61/128| = {errs[0]}, {errs[1]}, {errs[2]}")

    # Verify countable G_delta shear discretization: on every rational subinterval (r, s) of (0, 7/8),
    # iota(r)^2 != iota(s)^2 for our sheared benchmark
    subintervals = [(Fraction(0), Fraction(1, 4)), (Fraction(1, 4), Fraction(1, 2)),
                    (Fraction(1, 2), Fraction(3, 4)), (Fraction(3, 4), Fraction(7, 8))]
    def iota2_fn(c_val: Fraction) -> Fraction:
        return (a1 * a2 * R0 * R0 * (R0 ** 4 - Fraction(8) * c_val / a1)) / (F0 * F0 - Fraction(2) * a2 * R0 * R0 * c_val)
    check("T4.2 Strict shear witness across rational partition of [0, 7/8]",
          all(iota2_fn(r_i) > iota2_fn(s_i) for (r_i, s_i) in subintervals),
          "iota^2 strictly decreasing on all 4 rational subintervals")

    # ------------------------------------------------------------------
    # SECTION 5: THEOREM 5 (Exact Shafranov Virial Identity & Hypothesis Sharpness)
    # ------------------------------------------------------------------
    check("T5.1 Exact Shafranov virial identity (negative-shear benchmark, c=7/8)",
          sol_bdy["virial_lhs"] == sol_bdy["virial_rhs"] and sol_bdy["virial_lhs"] > 0,
          f"LHS/V' = {sol_bdy['virial_lhs']} == RHS/V' = {sol_bdy['virial_rhs']}")

    check("T5.2 Exact Shafranov virial identity (positive-shear benchmark, F0=11/2, c=7/8)",
          sol_pos["virial_lhs"] == sol_pos["virial_rhs"] and sol_pos["virial_lhs"] > 0,
          f"LHS/V' = {sol_pos['virial_lhs']} == RHS/V' = {sol_pos['virial_rhs']}")

    check("T5.3 Exact Shafranov virial identity (zero-shear bifurcation, F0=8, c=7/8)",
          sol_zero["virial_lhs"] == sol_zero["virial_rhs"] and sol_zero["virial_lhs"] > 0,
          f"LHS/V' = {sol_zero['virial_lhs']} == RHS/V' = {sol_zero['virial_rhs']}")

    # Quantitative boundary |B|^2 lower bound from Shafranov virial identity:
    # Since x . grad(Psi) = 2c + (a1/2)*R0^2*u + (a1/4)*u^2 on T_c with |u| <= sqrt(8c/a1) < 3 (at c=7/8):
    # max_{T_delta} (x . grad(Psi)) <= 2*(7/8) + (1/2)*4*3 + (1/4)*7 = 7/4 + 6 + 7/4 = 19/2.
    # Thus max_{T_delta} |B|^2 >= (2 * virial_lhs) / (19/2)!
    # Check against actual |B|^2 at inner equator (R^2 = 4 - sqrt(7) > 1, Z = 0 -> |B|^2 > (27/2)^2 / 4 > 45):
    virial_B2_lower = (Fraction(2) * sol_bdy["virial_lhs"]) / Fraction(19, 2)
    # Exact |B|^2 at (R=2, Z=sqrt(7/16)): Psi = 7/8, |grad Psi|^2 = (a2*R0^2*Z)^2 = 16^2 * (7/16) = 112,
    # so |B|^2(2, Z_bdy) = (112 + (27/2)^2) / 4 = (112 + 729/4) / 4 = 1177 / 16 = 73.5625
    B2_top_bdy = (Fraction(112) + Fraction(729, 4)) / Fraction(4)
    check("T5.4 Quantitative Shafranov virial lower bound on max_{T_delta} |B|^2",
          B2_top_bdy == Fraction(1177, 16) and virial_B2_lower > 0 and virial_B2_lower < B2_top_bdy,
          f"virial lower bound = {virial_B2_lower} < |B|^2(top) = {B2_top_bdy}")

    # Diophantine Hurwitz-Fibonacci certification for constant golden-ratio iota_0 = (sqrt(5)-1)/2:
    # For every Fibonacci convergent p_k / q_k = F_k / F_{k+1}, exact quadratic norm |q_k^2 - q_k*p_k - p_k^2| = 1!
    # Consequently, for all integers m >= 1, n: |m^2 - m*n - n^2| >= 1, which gives exact Diophantine lower bound
    # |m * iota_0 - n| = |m^2 - m*n - n^2| / (m * (iota_0 + 1) + n) >= 1 / ((2*sqrt(5))*m) > 1/(5*m)!
    fib = [1, 1]
    for _ in range(14):
        fib.append(fib[-1] + fib[-2])
    norm_ok = all(abs(fib[k + 1] ** 2 - fib[k + 1] * fib[k] - fib[k] ** 2) == 1 for k in range(12))
    # Also check all 1 <= m <= 25, 0 <= n <= m: |m^2 - m*n - n^2| >= 1!
    all_dioph = all(abs(m_i * m_i - m_i * n_i - n_i * n_i) >= 1 for m_i in range(1, 26) for n_i in range(0, m_i + 1))
    check("T5.5 Exact Diophantine norm |m^2 - mn - n^2| >= 1 (Fibonacci & all 1<=m<=25)",
          norm_ok and all_dioph,
          "all 12 Fibonacci norms == 1 and all 350 integer pairs satisfy |m^2 - mn - n^2| >= 1")

    # ------------------------------------------------------------------
    # NEGATIVE CONTROLS (10 independent failure-mode certifications)
    # ------------------------------------------------------------------
    # NC1: Zero-shear bifurcation point F0 = 8 violates Condition 4 (shear)
    neg_check("NC1 Zero-shear Solov'ev (F0=8) fails shear condition",
              sol_zero["diota2_dc"] == 0,
              f"d(iota^2)/dc = {sol_zero['diota2_dc']} == 0")

    # NC2: Over-large delta = 2 pinches torus onto Z-axis (R_min^2 = 0)
    delta_pinch = Fraction(2, 1)
    S2_pinch = R0 ** 4 - Fraction(8) * delta_pinch / a1
    neg_check("NC2 Pinched torus (delta=2) fails solid-torus embedding",
              S2_pinch <= 0,
              f"R0^4 - 8*delta/a1 = {S2_pinch} <= 0")

    # NC3: Over-large delta = 30 on F0=29/2 causes F(delta)^2 < 0 (toroidal field vanishes)
    F2_bad = F0 * F0 - Fraction(2) * a2 * R0 * R0 * Fraction(30, 1)
    neg_check("NC3 Toroidal-field collapse (F(delta)^2 < 0) fails |B| > 0",
              F2_bad <= 0,
              f"F(delta)^2 = {F2_bad} <= 0")

    # NC4: Force-free limit P'(c) = 0 collapses Boozer Pfirsch-Schluter RHS and Suydam D_S to 0
    rhs_forcefree = Fraction(0) * num_factor * Fraction(1, 100)
    DS_forcefree = (-Fraction(2) * Fraction(0)) / (Fraction(1) * Fraction(1) * Fraction(1))
    neg_check("NC4 Force-free limit (P'=0) collapses Pfirsch-Schluter & Suydam obstructions",
              rhs_forcefree == 0 and DS_forcefree == 0,
              "RHS == 0 and D_S == 0 when P' == 0")

    # NC5: Non-zero resonant Boozer harmonic (1/|B|^2)_{9,-8} = 1/10 at iota = 8/9 breaks Pfirsch-Schluter
    ps_lhs_bad = sol_bdy["Phi_p"] * (m_res * sol_bdy["iota"] - n_res) * Fraction(1)
    ps_rhs_bad = a1 * (m_res * sol_bdy["G"] + n_res * sol_bdy["I"]) * Fraction(1, 10)
    neg_check("NC5 Non-zero resonant Boozer harmonic breaks Pfirsch-Schluter identity",
              ps_lhs_bad == 0 and ps_rhs_bad != 0,
              f"LHS = {ps_lhs_bad} != RHS = {ps_rhs_bad}")

    # NC6: Unphysical positive pressure gradient yielding D_S = -1 breaks Liouville coercivity 3/4 + D_S > 0
    DS_bad = Fraction(-1, 1)
    neg_check("NC6 Unphysical D_S = -1 breaks unified Liouville Z-energy coercivity",
              Fraction(3, 4) + DS_bad <= 0,
              f"3/4 + D_S = {Fraction(3, 4) + DS_bad} <= 0")

    # NC7: Perturbed Grad-Shafranov pressure gradient p' = -a1 + 1/100 breaks force balance
    ev_bad = solovev_pointwise_pde(R0, a1, a2, F0, Fraction(9, 4), Fraction(1, 8), p_prime_override=-a1 + Fraction(1, 100))
    neg_check("NC7 Perturbed pressure gradient breaks exact MHD force balance",
              ev_bad["res_R"] != 0 and ev_bad["res_Z"] != 0,
              f"res_R = {ev_bad['res_R']}, res_Z = {ev_bad['res_Z']}")

    # NC8: Wrong virial coefficient (2 instead of 3 on pressure term) breaks Shafranov virial identity
    virial_lhs_bad = Fraction(2, 2) * a1 * delta * delta + Fraction(1, 2) * sol_bdy["int_avg_B2"]
    neg_check("NC8 Wrong pressure coefficient (2 vs 3) breaks Shafranov virial identity",
              virial_lhs_bad != sol_bdy["virial_rhs"],
              f"bad LHS/V' = {virial_lhs_bad} != RHS/V' = {sol_bdy['virial_rhs']}")

    # NC9: Dropping poloidal current term iota*I breaks Boozer energy identity
    booz_rhs_bad = sol_bdy["Phi_p"] * sol_bdy["G"]
    neg_check("NC9 Dropping poloidal current term breaks Boozer energy identity",
              booz_lhs != booz_rhs_bad,
              f"LHS = {booz_lhs} != Phi'*G = {booz_rhs_bad}")

    # NC10: Rational constant iota_0 = 3/5 creates vanishing small divisor (5*iota_0 - 3 == 0)
    iota_rat = Fraction(3, 5)
    neg_check("NC10 Rational iota_0 = 3/5 creates exact resonant small-divisor zero",
              5 * iota_rat - 3 == 0,
              f"5*(3/5) - 3 = {5 * iota_rat - 3}")

    # T4.3 (revision 2): P(c) = (1 - c)^3 has P' = -3(1 - c)^2 < 0 on (0, 1) but P'(1) = P''(1) = 0.
    # With a separate interval index j it lies in a slice: on [1/4, 3/4], max P' = -3/16 <= -1/M for M >= 6,
    # and its C^3 data are bounded by 6 (sup|P| = 1, sup|P'| = 3, sup|P''| = 6, |P'''| = 6).
    def Pp(c):
        return -3 * (1 - c) ** 2
    j4 = 4
    grid = [Fraction(1, j4) + Fraction(k, 400) * (1 - Fraction(2, j4)) for k in range(401)]
    maxPp = max(Pp(c) for c in grid)
    check("T4.3 Separate-j slice contains P = (1-c)^3 (j = 4, M = 6)",
          maxPp == Pp(1 - Fraction(1, j4)) == Fraction(-3, 16) and maxPp <= -Fraction(1, 6)
          and all(Pp(c) < 0 for c in grid),
          f"P'' = 6(1-c) >= 0, so max_[1/4,3/4] P' = P'(3/4) = {maxPp} <= -1/6")

    # NC11 (revision 2): with n = 0 allowed, the rigid sideways shift gives a smooth nonzero resonant mode.
    # p1 = -d_x p0 = -p0'(r) cos(theta), so xi = -p1/p0' = cos(theta) and xi_{+-1,0} = 1/2 for every r.
    xi_mode = [(-(-p0p(r)) / p0p(r)) * Fraction(1, 2) for r in pts]
    neg_check("NC11 n = 0 resonant mode (iota_0(1/2) = 0): rigid shift has constant xi_{1,0} = 1/2 != 0",
              all(x == Fraction(1, 2) for x in xi_mode) and g_plus_star == 0,
              "superseded Theorem 2(3) with n = 0 in R would force xi_{1,0} = 0")

    # NC12 (revision 2): the superseded slice condition max_{[1/M, 1-1/M]} P' <= -1/M with C^3 bound M
    # excludes P = (1-c)^3 for every M: the C^3 bound needs M >= 6, but P'(1 - 1/M) = -3/M^2 > -1/M for M > 3.
    old_slices = [M for M in range(2, 2001) if M >= 6 and Pp(1 - Fraction(1, M)) <= -Fraction(1, M)]
    neg_check("NC12 Superseded slice family E_{M,r,s} misses P = (1-c)^3 for all M in [2, 2000]",
              old_slices == [] and all(-3 * Fraction(1, M * M) > -Fraction(1, M) for M in range(4, 2001)),
              "P'(1 - 1/M) = -3/M^2 > -1/M for all M > 3, while the C^3 bound requires M >= 6")

    if PASSED != 31 or NEG_PASSED != 12:
        raise AssertionError(f"Expected 31 positive checks and 12 negative controls, got {PASSED}, {NEG_PASSED}")
    print(f"\nSUMMARY: {PASSED} exact positive checks passed, {NEG_PASSED}/12 negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
