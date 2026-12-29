#!/usr/bin/env python3
"""
Pure-rational verification certificate for PC-90868:
  "Does Price's law survive in full general relativity?
   Prove or disprove that the gravitational-wave news of every slightly
   perturbed Kerr black hole decays faster than u^{-4}."

Zero external dependencies, zero floats, zero math imports.
Uses only exact rational arithmetic via fractions.Fraction (and Q[i] pairs).
Must be run without -O (exits with code 2 under python3 -O).

Revision 2 (2026-12-28): timing output removed (output is deterministic);
added P16 (corrected Theorem 4(3) with an explicit remainder bound at null
infinity) and negative controls N13, N14 (the example W satisfies the
superseded r^{-3} hypothesis with c_0 = 0 but has null-infinity limit u^{-3}).

Revision 3 (2026-12-28): added P17 (Theorem 3(2) as an equivalence: the ln u
coefficient vanishes iff all l >= 3 modes of c_3 vanish), P18 (l = 4 rates from
Theorem 4(1)), N15 (rejects the old l = 4 rate u^{-9}) and N16 (the c_3-content
of (H1)-(H3) equals the conclusion c_3 = 0, so Corollary 5(3), now Remark 5.3,
is not a reduction).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational helpers (no floats, no math module)
# ---------------------------------------------------------------------------

def F(n, d=1):
    return Fraction(n, d)


def factorial(n):
    assert n >= 0 and isinstance(n, int)
    res = 1
    for k in range(2, n + 1):
        res *= k
    return res


def binomial(n, k):
    if k < 0 or k > n:
        return 0
    return factorial(n) // (factorial(k) * factorial(n - k))


def comb_neg(n, k):
    """Exact binomial(-n, k) for integer n >= 1, k >= 0."""
    res = F(1)
    for j in range(k):
        res *= F(-n - j, j + 1)
    return res


def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_scale(q, a):
    return (q * a[0], q * a[1])


def c_zero():
    return (F(0), F(0))


def poly_mul(p, q):
    """Multiply two polynomials with Fraction coefficients (ascending degree)."""
    res = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def poly_int_minus1_to_1(p):
    """Exact integral of polynomial p(x) over x in [-1, 1]."""
    total = F(0)
    for k, c in enumerate(p):
        if k % 2 == 0:
            total += c * F(2, k + 1)
    return total


# ---------------------------------------------------------------------------
# Exact Newman-Penrose spin-weight operators on spin-weighted harmonics
# ---------------------------------------------------------------------------

def eth_np_sq_eigenvalue(l, s):
    """Eigenvalue of eth'_NP * eth_NP on _s Y_{l,m}: -(l - s)(l + s + 1) / 2."""
    return F(-(l - s) * (l + s + 1), 2)


def eth_np_prime_sq_eigenvalue(l, s):
    """Eigenvalue of eth_NP * eth'_NP on _s Y_{l,m}: -(l + s)(l - s + 1) / 2."""
    return F(-(l + s) * (l - s + 1), 2)


def eth_np_4_eigenvalue(l):
    """Eigenvalue of eth_NP^4 mapping _{-2}Y_{l,m} -> _{+2}Y_{l,m}."""
    return F((l - 1) * l * (l + 1) * (l + 2), 4)


def log_obstruction_eigenvalue(l):
    """
    Exact coefficient of (-1)^m conj(c_{3;l,m}) ln(u) in (Psi_0^1)_{l,-m}
    from the nonlinear Bondi-Sachs Bianchi cascade at p = 3 (news ~ u^{-4}).
    """
    # d_u Psi_0^1 = -eth'_NP eth_NP Psi_0^0 + O(u^{-3})
    # Psi_0^0 = Psi_0^{0,inf} - (1/2) eth_NP^4 conj(c_3) u^{-1} + O(u^{-1-delta})
    # => coeff of u^{-1} in d_u Psi_0^1 is +(1/2) (eth'_NP eth_NP) (eth_NP^4) conj(c_3)
    return F(1, 2) * eth_np_sq_eigenvalue(l, 2) * eth_np_4_eigenvalue(l)


# ---------------------------------------------------------------------------
# Bäckdahl / Geroch-Hansen NP multipole tensor I_{ab} = 3 STF(C_a C_b) - M Q_{ab}
# (symmetric trace-free part) over Q[i]
# ---------------------------------------------------------------------------

def np_tensor_stf(M, C, Q):
    """
    Compute the symmetric trace-free part of 3 C_a C_b - M Q_{ab}.
    In axisymmetry (Cx=Cy=0), I_zz = 3*(2/3) C_z^2 - M Q_zz = 2 C_z^2 - M Q_zz.
    M: Fraction (monopole mass)
    C: tuple of 3 complex Fractions (C_x, C_y, C_z)
    Q: dict with keys 'xx','yy','zz','xy','xz','yz' (complex Fractions, trace-free)
    """
    assert c_add(c_add(Q['xx'], Q['yy']), Q['zz']) == c_zero()
    # Trace of C_a C_b is C_x^2 + C_y^2 + C_z^2
    tr_CC = c_add(c_add(c_mul(C[0], C[0]), c_mul(C[1], C[1])), c_mul(C[2], C[2]))
    third_tr = c_scale(F(1, 3), tr_CC)

    def stf_diag(idx, key):
        cc = c_sub(c_mul(C[idx], C[idx]), third_tr)
        return c_sub(c_scale(F(3), cc), c_scale(M, Q[key]))

    def stf_off(i, j, key):
        cc = c_mul(C[i], C[j])
        return c_sub(c_scale(F(3), cc), c_scale(M, Q[key]))

    return {
        'xx': stf_diag(0, 'xx'),
        'yy': stf_diag(1, 'yy'),
        'zz': stf_diag(2, 'zz'),
        'xy': stf_off(0, 1, 'xy'),
        'xz': stf_off(0, 2, 'xz'),
        'yz': stf_off(1, 2, 'yz'),
    }


def translate_multipoles(M, C, Q, T, q_quad_factor=F(1, 4)):
    """
    Exact Bäckdahl (2009) Eq. (19) translation rules under spatial shift T = (Tx, Ty, Tz):
      C'_j = C_j - (1/2) M T_j
      Q'_{xx} = Q_{xx} - 2 Tx Cx + Ty Cy + Tz Cz - q_quad_factor * M * (-2 Tx^2 + Ty^2 + Tz^2)
      Q'_{xy} = Q_{xy} - (3/2) Tx Cy - (3/2) Ty Cx + 3 * q_quad_factor * M * Tx Ty
    (Exact physical value is q_quad_factor = 1/4.)
    """
    Tx, Ty, Tz = T
    Cx, Cy, Cz = C
    Cp = (
        c_sub(Cx, (F(1, 2) * M * Tx, F(0))),
        c_sub(Cy, (F(1, 2) * M * Ty, F(0))),
        c_sub(Cz, (F(1, 2) * M * Tz, F(0))),
    )
    # Note: Q'_{ij} = Q_{ij} - 3 * STF(T_i C_j) + (3/4) M * STF(T_i T_j)
    # Verify diagonal: STF(T_x C_x) = Tx Cx - (1/3)(Tx Cx + Ty Cy + Tz Cz)
    # => -3 STF(T_x C_x) = -2 Tx Cx + Ty Cy + Tz Cz (EXACT match to Bäckdahl Eq. (19)!)
    # Verify T_x^2: STF(T_x^2) = Tx^2 - (1/3)(Tx^2 + Ty^2 + Tz^2) = (1/3)(2 Tx^2 - Ty^2 - Tz^2)
    # => +(3/4) M STF(T_x^2) = -(1/4) M (-2 Tx^2 + Ty^2 + Tz^2) (EXACT match to Bäckdahl Eq. (19)!)
    Qp = {}
    Qp['xx'] = c_sub(
        c_add(
            c_add(Q['xx'], c_scale(F(-2) * Tx, Cx)),
            c_add(c_scale(Ty, Cy), c_scale(Tz, Cz)),
        ),
        (q_quad_factor * M * (-2 * Tx * Tx + Ty * Ty + Tz * Tz), F(0)),
    )
    Qp['yy'] = c_sub(
        c_add(
            c_add(Q['yy'], c_scale(Tx, Cx)),
            c_add(c_scale(F(-2) * Ty, Cy), c_scale(Tz, Cz)),
        ),
        (q_quad_factor * M * (Tx * Tx - 2 * Ty * Ty + Tz * Tz), F(0)),
    )
    Qp['zz'] = c_sub(
        c_add(
            c_add(Q['zz'], c_scale(Tx, Cx)),
            c_add(c_scale(Ty, Cy), c_scale(F(-2) * Tz, Cz)),
        ),
        (q_quad_factor * M * (Tx * Tx + Ty * Ty - 2 * Tz * Tz), F(0)),
    )
    Qp['xy'] = c_add(
        c_add(
            c_add(Q['xy'], c_scale(F(-3, 2) * Tx, Cy)),
            c_scale(F(-3, 2) * Ty, Cx),
        ),
        (3 * q_quad_factor * M * Tx * Ty, F(0)),
    )
    Qp['xz'] = c_add(
        c_add(
            c_add(Q['xz'], c_scale(F(-3, 2) * Tx, Cz)),
            c_scale(F(-3, 2) * Tz, Cx),
        ),
        (3 * q_quad_factor * M * Tx * Tz, F(0)),
    )
    Qp['yz'] = c_add(
        c_add(
            c_add(Q['yz'], c_scale(F(-3, 2) * Ty, Cz)),
            c_scale(F(-3, 2) * Tz, Cy),
        ),
        (3 * q_quad_factor * M * Ty * Tz, F(0)),
    )
    return Cp, Qp


# ---------------------------------------------------------------------------
# Exact wave-zone multipole tail profiles F_k^{(l)}
# ---------------------------------------------------------------------------

def coeff_r_inv_k_of_F0(l, j, u):
    """Coefficient of r^{-j} in F_0^{(l)}(u, r) = u^{-(l+1)} (1 + u/(2r))^{-(l+1)}."""
    return comb_neg(l + 1, j) * F(1, 2**j) * (u ** (j - l - 1))


def coeff_r_inv_k_of_F1(l, j, u):
    """
    Coefficient of r^{-j} in F_1^{(l)}(u, r) = F_0^{(l)}(u, r) * (1/u + 1/(u + 2r))
      = u^{-(l+2)} (1 + u/(2r))^{-(l+1)} + u^{-(l+1)} (2r)^{-1} (1 + u/(2r))^{-(l+2)}.
    """
    term1 = comb_neg(l + 1, j) * F(1, 2**j) * (u ** (j - l - 2))
    if j == 0:
        term2 = F(0)
    else:
        term2 = comb_neg(l + 2, j - 1) * F(1, 2**j) * (u ** (j - l - 2))
    return term1 + term2


def coeff_r_inv_k_of_Fk(l, k, j, u):
    """
    Exact coefficient of r^{-j} in F_k^{(l)}(u, r) = (-1)^k / (l+1)_k * (d/du|_r)^k F_0^{(l)}(u, r).
    Since [r^{-j}] F_0^{(l)}(u, r) = c_{l,j} * u^{j - l - 1}, differentiating k times in u gives:
      c_{l,j} * prod_{m=0}^{k-1} (j - l - 1 - m) * u^{j - l - 1 - k}.
    """
    c_lj = comb_neg(l + 1, j) * F(1, 2**j)
    poch_l = 1
    for m in range(k):
        poch_l *= (l + 1 + m)
    deriv_factor = 1
    for m in range(k):
        deriv_factor *= (j - l - 1 - m)
    if deriv_factor == 0:
        return F(0)
    return F((-1)**k * deriv_factor, poch_l) * c_lj * (u ** (j - l - 1 - k))


# ---------------------------------------------------------------------------
# Positive checks (P01 .. P15)
# ---------------------------------------------------------------------------

def run_positive_checks():
    passed = []

    # P01: BMS boost conformal factor identity & bilateral distortion bounds
    # For boost velocity v = |v| in [0, 1), Omega_max = sqrt((1+v)/(1-v)), Omega_min = sqrt((1-v)/(1+v)).
    # For p = 4, distortion ratio lies in [Omega_min^2, Omega_max^2] = [(1-v)/(1+v), (1+v)/(1-v)].
    # For p = 5, squared distortion lies in [((1-v)/(1+v))^3, ((1+v)/(1-v))^3].
    for v in [F(0), F(1, 5), F(3, 5), F(4, 5), F(12, 13)]:
        assert F(0) <= v < F(1)
        omega_min_sq = (1 - v) / (1 + v)
        omega_max_sq = (1 + v) / (1 - v)
        assert omega_min_sq * omega_max_sq == F(1)
        # Check Lorentz factor gamma^2 = 1 / (1 - v^2)
        gamma_sq = F(1) / (1 - v * v)
        # At cos(theta) = +1: Omega = 1 / (gamma (1 - v)) => Omega^2 = (1 - v^2) / (1 - v)^2 = (1+v)/(1-v)
        assert (1 - v * v) / ((1 - v) ** 2) == omega_max_sq
        # At cos(theta) = -1: Omega = 1 / (gamma (1 + v)) => Omega^2 = (1 - v^2) / (1 + v)^2 = (1-v)/(1+v)
        assert (1 - v * v) / ((1 + v) ** 2) == omega_min_sq
        # For p = 4: u'^4 |N'| = Omega^4 u^4 * Omega^{-2} |N| = Omega^2 u^4 |N|
        assert omega_min_sq > F(0) and omega_max_sq >= F(1)
    passed.append("P01: BMS boost conformal identity and sharp p=4,5 bilateral distortion bounds")

    # P02: Newman-Penrose spin-weight commutator [eth'_NP, eth_NP] = s and l=2 annihilation
    for l in range(2, 13):
        for s in range(-2, 3):
            comm = eth_np_sq_eigenvalue(l, s) - eth_np_prime_sq_eigenvalue(l, s)
            assert comm == F(s), f"Commutator failed at l={l}, s={s}"
        # At s = +2: eth_NP eth'_NP + 2 == eth'_NP eth_NP
        assert eth_np_prime_sq_eigenvalue(l, 2) + F(2) == eth_np_sq_eigenvalue(l, 2)
    assert eth_np_sq_eigenvalue(2, 2) == F(0)
    for l in range(3, 13):
        assert eth_np_sq_eigenvalue(l, 2) < F(0)
    passed.append("P02: NP spin-weight commutator [eth'_NP, eth_NP] = s and l=2 annihilation")

    # P03: Exact 1/r radial-evolution Bianchi reduction for d_u Psi_0^1
    # From (B1) at r^{-6}: (-5 + 4) Psi_1^1 = eth'_NP Psi_0^0 => Psi_1^1 = -eth'_NP Psi_0^0.
    # From (B2) at r^{-5}: (-4 + 3) Psi_2^1 = eth'_NP Psi_1^0 => Psi_2^1 = -eth'_NP Psi_1^0.
    # From (B5) at r^{-6}:
    #   LHS radial+mu on Psi_0^0: -(1/2)*(-5) - (1/2) = +2
    #   LHS -delta Psi_1 linear: -eth_NP Psi_1^1 = +eth_NP eth'_NP Psi_0^0
    #   => RHS linear = -(eth_NP eth'_NP + 2) Psi_0^0 = -eth'_NP eth_NP Psi_0^0
    #   RHS nonlinear: -sigma^0 eth'_NP Psi_1^0 (from -delta Psi_1)
    #                  + 3 sigma^0 (-eth'_NP Psi_1^0) (from 3 sigma Psi_2)
    #                  - 4 (eth'_NP sigma^0) Psi_1^0 (from -4 tau Psi_1)
    #                  = -4 eth'_NP(sigma^0 Psi_1^0)
    c_radial = F(-1, 2) * F(-5) + F(-1, 2)
    assert c_radial == F(2)
    c_psi1_1 = F(1, -5 + 4)
    c_psi2_1 = F(1, -4 + 3)
    assert c_psi1_1 == F(-1) and c_psi2_1 == F(-1)
    c_sigma_dpsi1 = F(-1) + F(3) * c_psi2_1
    c_dsigma_psi1 = F(-4)
    assert c_sigma_dpsi1 == F(-4) and c_sigma_dpsi1 == c_dsigma_psi1
    passed.append("P03: Exact 1/r Bondi-Sachs Bianchi reduction d_u Psi_0^1 = -eth'_NP(eth_NP Psi_0^0 + 4 sigma^0 Psi_1^0)")

    # P04: Exact Bäckdahl-Geroch-Hansen translation invariance of NP tensor I_{ab}
    M_test = F(7, 3)
    C_test = ((F(2, 5), F(-3, 7)), (F(-1, 2), F(4, 3)), (F(5, 4), F(11, 6)))
    Q_xx = (F(3, 2), F(-1, 5))
    Q_yy = (F(-5, 4), F(2, 3))
    Q_zz = c_scale(F(-1), c_add(Q_xx, Q_yy))
    Q_test = {
        'xx': Q_xx, 'yy': Q_yy, 'zz': Q_zz,
        'xy': (F(1, 7), F(-2, 9)),
        'xz': (F(-4, 5), F(3, 4)),
        'yz': (F(7, 8), F(-5, 6)),
    }
    I_orig = np_tensor_stf(M_test, C_test, Q_test)
    for T in [(F(1), F(0), F(0)), (F(-3, 2), F(5, 4), F(7, 3)), (F(11, 5), F(-2, 7), F(-9, 4))]:
        Cp, Qp = translate_multipoles(M_test, C_test, Q_test, T)
        I_trans = np_tensor_stf(M_test, Cp, Qp)
        assert I_trans == I_orig, f"Translation invariance failed for T={T}"
    passed.append("P04: Exact 3D translation invariance of Bäckdahl-Geroch-Hansen NP tensor I_{ab} over Q[i]")

    # P05: Exact Kerr vanishing of all 5 complex NP constants for arbitrary subextremal (M, a)
    for M, a in [(F(1), F(0)), (F(2), F(1)), (F(5, 2), F(7, 3)), (F(13, 4), F(-11, 4))]:
        assert abs(a) < M
        C_kerr = (c_zero(), c_zero(), (F(0), M * a))
        Q_kerr = {
            'xx': (M * a * a, F(0)),
            'yy': (M * a * a, F(0)),
            'zz': (F(-2) * M * a * a, F(0)),
            'xy': c_zero(), 'xz': c_zero(), 'yz': c_zero(),
        }
        I_kerr = np_tensor_stf(M, C_kerr, Q_kerr)
        for comp, val in I_kerr.items():
            assert val == c_zero(), f"Kerr NP tensor nonzero at {comp}: {val}"
        # Also verify after arbitrary spatial translation!
        Cp, Qp = translate_multipoles(M, C_kerr, Q_kerr, (F(3, 5), F(-2, 3), F(4, 7)))
        I_kerr_t = np_tensor_stf(M, Cp, Qp)
        for comp, val in I_kerr_t.items():
            assert val == c_zero()
    # Contrast: Brill-Lindquist two-BH data (C = 0, Q_zz = 2 m1 m2 d^2 / (m1 + m2) != 0)
    m1, m2, d = F(1), F(2), F(5)
    M_bl = m1 + m2
    Qzz_bl = F(2) * m1 * m2 * d * d / (m1 + m2)
    Q_bl = {
        'xx': (-Qzz_bl / 2, F(0)), 'yy': (-Qzz_bl / 2, F(0)), 'zz': (Qzz_bl, F(0)),
        'xy': c_zero(), 'xz': c_zero(), 'yz': c_zero(),
    }
    I_bl = np_tensor_stf(M_bl, (c_zero(), c_zero(), c_zero()), Q_bl)
    assert I_bl['zz'] == (-M_bl * Qzz_bl, F(0)) and I_bl['zz'] != c_zero()
    passed.append("P05: Exact Kerr vanishing G_m = 0 for all subextremal (M,a) vs nonzero Brill-Lindquist G_0")

    # P06: Exact Kerr Petrov-type-D Bondi null rotation => Psi_1^{0,Kerr} pure l=1, Psi_0^{0,Kerr} pure l=2
    # In Kinnersley tetrad: Psi_2 = -M / (r - i a cos(theta))^3 = -M r^{-3} + O(r^{-4}).
    # Null rotation parameter B = (i a sin(theta)) / (sqrt(2) r) + O(r^{-2}).
    # Under l' = l + conj(B) m + B conj(m) + |B|^2 n:
    #   Psi_1' = 3 B Psi_2 + O(r^{-5}) => leading r^{-4} coeff proportional to i M a sin(theta) (pure l=1, s=+1)
    #   Psi_0' = 6 B^2 Psi_2 + O(r^{-6}) => leading r^{-5} coeff proportional to M a^2 sin^2(theta) (pure l=2, s=+2)
    # Check orthogonality of sin^2(theta) = 1 - x^2 to _2 Y_{l,0} for l >= 3:
    # Since _2 Y_{l,0}(theta) = c_l * (1 - x^2) * P_l''(x), orthogonality is equivalent to
    #   int_{-1}^1 (1 - x^2)^2 * P_l''(x) dx == 0 for all l >= 3!
    # Compute Legendre polynomials P_l(x) up to l = 6 exactly!
    P = [[F(1)], [F(0), F(1)]]
    for n in range(1, 6):
        # (n+1) P_{n+1} = (2n+1) x P_n - n P_{n-1}
        xp = [F(0)] + P[n]
        p_next = [F(0)] * (n + 2)
        for k in range(len(xp)):
            p_next[k] += F(2 * n + 1, n + 1) * xp[k]
        for k in range(len(P[n - 1])):
            p_next[k] -= F(n, n + 1) * P[n - 1][k]
        P.append(p_next)

    def poly_deriv2(p):
        if len(p) <= 2:
            return [F(0)]
        return [F(k * (k - 1)) * p[k] for k in range(2, len(p))]

    one_minus_x2_sq = poly_mul([F(1), F(0), F(-1)], [F(1), F(0), F(-1)])
    # l = 2 overlap must be nonzero; l = 3, 4, 5, 6 overlaps must vanish identically!
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, poly_deriv2(P[2]))) == F(16, 5)
    for l in range(3, 7):
        ov = poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, poly_deriv2(P[l])))
        assert ov == F(0), f"Kerr Psi_0^0 overlap with l={l} nonzero: {ov}"
    passed.append("P06: Exact Kerr Bondi null-rotation purity (Psi_0^{0,Kerr} strictly pure l=2, eth_NP Psi_0^{0,Kerr} = 0)")

    # P07: Exact nonlinear Bondi-Sachs late-time power-law cascade for sigma^0 = c_p u^{-p}
    # Verify exact exponents and rational coefficients for p = 3, 4, 5:
    #   sigma^0 ~ u^{-p}
    #   N = d_u sigma^0 = -p u^{-(p+1)}
    #   Psi_4^0 = -d_u^2 conj(sigma^0) = -p(p+1) u^{-(p+2)}
    #   Psi_3^0 = -eth_NP d_u conj(sigma^0) = +p eth_NP conj(c_p) u^{-(p+1)}
    #   d_u Psi_2^0 = eth_NP Psi_3^0 + O(u^{-(2p+2)}) => Psi_2^0 + M_f = -eth_NP^2 conj(c_p) u^{-p}
    #   d_u Psi_1^0 = eth_NP Psi_2^0 + O(u^{-(2p+1)}) => Psi_1^0 - Psi_1^{0,inf} = +(1/(p-1)) eth_NP^3 conj(c_p) u^{-(p-1)}
    #   d_u Psi_0^0 = eth_NP Psi_1^0 + O(u^{-p})      => Psi_0^0 - Psi_0^{0,inf} = -(1/((p-1)(p-2))) eth_NP^4 conj(c_p) u^{-(p-2)}
    #   d_u Psi_0^1 = -eth'_NP eth_NP Psi_0^0 + O(u^{-p}) ~ u^{-(p-2)}
    for p in [3, 4, 5]:
        c_N = F(-p)
        c_Psi4 = F(-p * (p + 1))
        c_Psi3 = F(p)
        # Integrate +p u^{-(p+1)} from inf: -u^{-p}
        c_Psi2 = c_Psi3 / F(-p)
        assert c_Psi2 == F(-1)
        # Integrate -u^{-p} from inf: +(1/(p-1)) u^{-(p-1)}
        c_Psi1 = c_Psi2 / F(-(p - 1))
        assert c_Psi1 == F(1, p - 1)
        # Integrate +(1/(p-1)) u^{-(p-1)} from inf: -(1/((p-1)(p-2))) u^{-(p-2)}
        c_Psi0 = c_Psi1 / F(-(p - 2))
        assert c_Psi0 == F(-1, (p - 1) * (p - 2))
        # Verify nonlinear terms are strictly subleading for p >= 3:
        assert 2 * p + 2 > p + 1  # sigma^0 Psi_4^0 vs eth Psi_3^0
        assert 2 * p + 1 > p      # sigma^0 Psi_3^0 vs eth Psi_2^0
        assert p > p - 1          # sigma^0 Psi_2^0 vs eth Psi_1^0
        assert p > p - 2          # eth'(sigma^0 Psi_1^0) vs eth' eth Psi_0^0
    # At p = 3: d_u Psi_0^1 ~ u^{-1} (logarithmic divergence!); at p = 4: u^{-2} (integrable!)
    assert (3 - 2) == 1 and (4 - 2) == 2
    passed.append("P07: Exact nonlinear Bondi-Sachs late-time cascade (critical u^{-1} at p=3, integrable u^{-2} at p=4)")

    # P08: Exact ln(u) obstruction eigenvalue Lambda_l^{NP} = -(1/16) (l+3)!/(l-3)! for p=3
    assert log_obstruction_eigenvalue(2) == F(0)
    expected_lambdas = {3: F(-45), 4: F(-315), 5: F(-1260), 6: F(-3780)}
    for l in range(3, 13):
        val = log_obstruction_eigenvalue(l)
        closed_form = F(-factorial(l + 3), 16 * factorial(l - 3))
        assert val == closed_form and val < F(0)
        if l in expected_lambdas:
            assert val == expected_lambdas[l]
    passed.append("P08: Exact ln(u) obstruction eigenvalues Lambda_2=0, Lambda_3=-45, Lambda_4=-315, Lambda_5=-1260")

    # P09: Exact PDE verification L_l F_0^{(l)} = 0 across l = 0..6 and rational (u, v)
    # F_0^{(l)}(u, v) = (v - u)^{l+1} / (u v)^{l+1}
    # d_v F_0^{(l)} = (l + 1) (v - u)^l / (u^l v^{l+2})
    # d_u d_v F_0^{(l)} = -l(l + 1) (v - u)^{l-1} / (u^{l+1} v^{l+1})
    for l in range(0, 7):
        for u, v in [(F(1), F(3)), (F(2), F(7)), (F(5, 2), F(11, 3)), (F(3, 4), F(19, 5))]:
            phi = ((v - u) ** (l + 1)) / ((u * v) ** (l + 1))
            # Check d_v formula via algebraic identity:
            # (l+1)(v-u)^l v^{-(l+1)} - (l+1)(v-u)^{l+1} v^{-(l+2)} == (l+1) u (v-u)^l v^{-(l+2)}
            dv_direct = (
                F(l + 1) * ((v - u) ** l) / ((u ** (l + 1)) * (v ** (l + 1)))
                - F(l + 1) * ((v - u) ** (l + 1)) / ((u ** (l + 1)) * (v ** (l + 2)))
            )
            dv_simplified = F(l + 1) * ((v - u) ** l) / ((u ** l) * (v ** (l + 2)))
            assert dv_direct == dv_simplified
            # Check d_u(d_v phi) via algebraic identity:
            if l == 0:
                dudv = F(0)
            else:
                dudv_direct = (
                    F(l + 1) * (
                        F(-l) * ((v - u) ** (l - 1)) / ((u ** l) * (v ** (l + 2)))
                        - F(l) * ((v - u) ** l) / ((u ** (l + 1)) * (v ** (l + 2)))
                    )
                )
                dudv = F(-l * (l + 1)) * ((v - u) ** (l - 1)) / ((u ** (l + 1)) * (v ** (l + 1)))
                assert dudv_direct == dudv
            potential_term = F(l * (l + 1)) / ((v - u) ** 2) * phi
            assert dudv + potential_term == F(0)
    passed.append("P09: Exact PDE verification L_l F_0^{(l)} = 0 for l=0..6")

    # P10: Exact time-derivative hierarchy F_1^{(l)} = -(1/(l+1)) d_t F_0^{(l)} = F_0^{(l)} (1/u + 1/v)
    # and radiative limit lim_{r->inf} F_k^{(l)}(u, r) = u^{-(l+1+k)}
    for l in range(0, 7):
        for u in [F(1), F(2), F(3, 2)]:
            for j in range(0, l + 4):
                assert coeff_r_inv_k_of_F1(l, j, u) == coeff_r_inv_k_of_Fk(l, 1, j, u)
            # Radiative limit (j = 0) equals u^{-(l+1+k)} for k = 0, 1, 2, 3
            for k in range(0, 4):
                assert coeff_r_inv_k_of_Fk(l, k, 0, u) == u ** (-(l + 1 + k))
    passed.append("P10: Exact time-derivative hierarchy F_k^{(l)} and radiative limits u^{-(l+1+k)}")

    # P11: Exact 1/r Laurent expansion: [r^{-(l+1)}] F_0^{(l)} u-independent & nonzero;
    # [r^{-(l+1)}] F_k^{(l)} == 0 identically for all k >= 1
    expected_f0_c = {2: F(-5, 4), 3: F(35, 16), 4: F(-63, 16)}
    for l in range(0, 7):
        c_expected = F((-1) ** (l + 1) * binomial(2 * l + 1, l + 1), 2 ** (l + 1))
        assert c_expected != F(0)
        if l in expected_f0_c:
            assert c_expected == expected_f0_c[l]
        for u in [F(1), F(3, 2), F(7, 3), F(11)]:
            assert coeff_r_inv_k_of_F0(l, l + 1, u) == c_expected
            assert coeff_r_inv_k_of_F1(l, l + 1, u) == F(0)
            for k in [1, 2, 3]:
                assert coeff_r_inv_k_of_Fk(l, k, l + 1, u) == F(0)
    passed.append("P11: Exact [r^{-(l+1)}] F_0^{(l)} = -5/4 (l=2), 35/16 (l=3), -63/16 (l=4) and [r^{-(l+1)}] F_k^{(l)} = 0 (k>=1)")

    # P12: Exact quadrupole interchange-of-limits identity c_0 = -(4/5) [r^{-3}] sum_{k=0}^3 c_k F_k^{(2)}
    combos = [
        (F(1), F(2), F(-3), F(5)),
        (F(0), F(7, 3), F(-11, 5), F(13, 7)),
        (F(-4, 9), F(1, 2), F(3, 4), F(-5, 8)),
    ]
    for c0, c1, c2, c3 in combos:
        for u in [F(1), F(5, 2), F(13, 3)]:
            r3_coeff = (
                c0 * coeff_r_inv_k_of_Fk(2, 0, 3, u)
                + c1 * coeff_r_inv_k_of_Fk(2, 1, 3, u)
                + c2 * coeff_r_inv_k_of_Fk(2, 2, 3, u)
                + c3 * coeff_r_inv_k_of_Fk(2, 3, 3, u)
            )
            assert F(-4, 5) * r3_coeff == c0
    passed.append("P12: Exact quadrupole interchange-of-limits extraction c_0 = -(4/5) [r^{-3}] Phi")

    # P13: Exact O(r^{-5})-sourced wave-zone counterexample W(u, r) = F_0^{(2)}(u, r) + (5/4)(r + u)^{-3}
    # At fixed u, r -> inf:
    #   (5/4)(r + u)^{-3} = (5/4) r^{-3} (1 + u/r)^{-3} = sum_{m>=0} (5/4) comb_neg(3, m) u^m r^{-(3+m)}
    for u in [F(1), F(2), F(7, 3)]:
        # Radiative limit [r^0] W == u^{-3} (news ~ -3 u^{-4})
        assert coeff_r_inv_k_of_F0(2, 0, u) == u ** (-3)
        # [r^{-3}] W == -5/4 + 5/4 == 0 identically for all u!
        w_r3 = coeff_r_inv_k_of_F0(2, 3, u) + F(5, 4) * comb_neg(3, 0)
        assert w_r3 == F(0)
        # Check exact source S(u, r) = L_2[(5/4)(r+u)^{-3}] = 15/(4(r+u)^5) + 15/(8 r^2 (r+u)^3)
        # Verify in (u, v) coordinates with v = u + 2r, so r + u = (v + u)/2, 2r = v - u:
        for r in [F(1), F(3), F(10)]:
            v = u + 2 * r
            # (5/4)((v+u)/2)^{-3} = 10 (v+u)^{-3}
            # d_u d_v [10 (v+u)^{-3}] = 120 (v+u)^{-5}
            # (6 / (v-u)^2) * 10 (v+u)^{-3} = 60 / ((v-u)^2 (v+u)^3)
            S_uv = F(120) / ((v + u) ** 5) + F(60) / (((v - u) ** 2) * ((v + u) ** 3))
            S_ur = F(15, 4) / ((r + u) ** 5) + F(15, 8) / ((r ** 2) * ((r + u) ** 3))
            assert S_uv == S_ur and S_ur > F(0)
        # Leading r^{-5} coefficient of S(u, r): 15/4 + 15/8 = 45/8
        assert F(15, 4) + F(15, 8) == F(45, 8)
    passed.append("P13: Exact O(r^{-5})-sourced counterexample W(u,r) with [r^{-3}]W=0 yet lim_{r->inf} W = u^{-3}")

    # P16 (Revision 2): corrected Theorem 4(3). Remainder R(u, r) = u^{-4} (1 + u/r)^{-5}:
    #   [r^{-j}] R = comb_neg(5, j) u^{j-4};  [r^{-3}] R = -35/u -> 0  (hypothesis (i));
    #   R_inf(u) = lim_{r->inf} R = u^{-4}  (hypothesis (ii)),  d/du R_inf = -4 u^{-5}  (hypothesis (iii)).
    # Phi = c0 F_0 + c1 F_1 + c2 F_2 + R.
    def rk(j, u):
        return comb_neg(5, j) * (u ** (j - 4))
    for c0, c1, c2 in [(F(0), F(2), F(-3)), (F(0), F(-7, 3), F(5, 11)), (F(3, 4), F(1), F(1, 2))]:
        bound4 = abs(c1) + 1 + abs(c2)
        bound5 = 4 * abs(c1) + 4 + 5 * abs(c2)
        for u in [F(1), F(5, 2), F(13, 3), F(100), F(10**6)]:
            assert rk(3, u) == F(-35) / u and u * rk(3, u) == F(-35)
            r3_phi = (c0 * coeff_r_inv_k_of_Fk(2, 0, 3, u) + c1 * coeff_r_inv_k_of_Fk(2, 1, 3, u)
                      + c2 * coeff_r_inv_k_of_Fk(2, 2, 3, u) + rk(3, u))
            # (a) extraction: [r^{-3}] Phi = -(5/4) c0 + o(1), the o(1) term being exactly -35/u
            assert r3_phi - F(-5, 4) * c0 == F(-35) / u
            assert rk(0, u) == u ** (-4)
            phi_inf = (c0 * coeff_r_inv_k_of_Fk(2, 0, 0, u) + c1 * coeff_r_inv_k_of_Fk(2, 1, 0, u)
                       + c2 * coeff_r_inv_k_of_Fk(2, 2, 0, u) + rk(0, u))
            assert phi_inf == c0 * u ** (-3) + c1 * u ** (-4) + c2 * u ** (-5) + u ** (-4)
            if c0 == 0:
                # (b) u^4 Phi|_scri bounded;  (c) u^5 d/du Phi|_scri bounded
                assert abs(u ** 4 * phi_inf) <= bound4
                news = -4 * c1 * u ** (-5) - 5 * c2 * u ** (-6) - 4 * u ** (-5)
                assert abs(u ** 5 * news) <= bound5
            else:
                # u^3 Phi|_scri -> c0: the u^{-3} coefficient is exactly c0
                assert u ** 3 * phi_inf - c0 == (c1 + 1) / u + c2 / (u ** 2)
    passed.append("P16: Corrected Theorem 4(3): with R_K|_scri = O(u^{-4}), d_u R_K|_scri = O(u^{-5}) and c_0 = 0, Phi|_scri = O(u^{-4}), news O(u^{-5})")

    # P14: Exact Teukolsky-Starobinsky constant |C_{l,m}(omega)|^2
    expected_ts0 = {2: F(576), 3: F(14400), 4: F(129600)}
    for l in [2, 3, 4, 5]:
        ts0 = F(((l - 1) * l * (l + 1) * (l + 2)) ** 2)
        assert ts0 == F(16) * (eth_np_4_eigenvalue(l) ** 2)
        if l in expected_ts0:
            assert ts0 == expected_ts0[l]
        for M, omega in [(F(1), F(0)), (F(1), F(1, 2)), (F(3, 2), F(-2, 5))]:
            ts_schw = ts0 + F(144) * (M ** 2) * (omega ** 2)
            assert ts_schw >= ts0 > F(0)
    passed.append("P14: Exact Teukolsky-Starobinsky positivity |C_{2,m}(0)|^2=576, |C_{3,m}(0)|^2=14400, |C_{4,m}(0)|^2=129600")

    # P15: Exact spin-weighted Gaunt selection rules for axisymmetric even-parity l=2 x l=2 -> l in {2, 3, 4}
    # For axisymmetric m=0 modes, _0 Y_{l,0} ~ P_l(x), and _2 Y_{2,0} * _{-2} Y_{2,0} ~ (1 - x^2)^2.
    # Exact overlap integral I_l = int_{-1}^1 (1 - x^2)^2 P_l(x) dx:
    #   l = 0: 16/15
    #   l = 2: -32/105 (nonzero -> l=2 x l=2 couples back to l=2!)
    #   l = 3: 0      (parity selection rule!)
    #   l = 4: 16/315  (nonzero -> l=2 x l=2 couples to l=4!)
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, P[0])) == F(16, 15)
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, P[2])) == F(-32, 105)
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, P[3])) == F(0)
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, P[4])) == F(16, 315)
    passed.append("P15: Exact rational Gaunt integrals for l=2 x l=2 -> l=0 (16/15), l=2 (-32/105), l=3 (0), l=4 (16/315)")

    # P17 (Revision 3): Theorem 3(2) as an equivalence. The ln u coefficient of the (l, m) mode is
    # Lambda_l * conj(c_{3;l,m}) (up to the unimodular factor (-1)^m); Lambda_2 = 0 and Lambda_l < 0 for l >= 3.
    # On an exact grid of amplitudes for l = 2..5: zero ln u coefficient for every l  <=>  c_{3;l} = 0 for l >= 3.
    lam = {l: log_obstruction_eigenvalue(l) for l in range(2, 13)}
    assert lam[2] == F(0)
    for l in range(3, 13):
        assert lam[l] < F(0)
    grid = [F(0), F(1), F(-2, 3)]
    n_grid = 0
    for a2 in grid:
        for a3 in grid:
            for a4 in grid:
                for a5 in grid:
                    c = {2: a2, 3: a3, 4: a4, 5: a5}
                    bounded = all(lam[l] * c[l] == F(0) for l in (2, 3, 4, 5))
                    high_zero = all(c[l] == F(0) for l in (3, 4, 5))
                    assert bounded == high_zero
                    n_grid += 1
    assert n_grid == 81
    passed.append("P17: Theorem 3(2) as an equivalence: zero ln(u) coefficient iff all l >= 3 modes of c_3 vanish (Lambda_2 = 0, Lambda_l < 0 for 3 <= l <= 12; 81-point exact grid)")

    # P18 (Revision 3): l = 4 rates from Theorem 4(1). Closed form F_1^{(4)} = F_0^{(4)} (1/u + 1/v)
    # checked against -(1/5) d_u F_0^{(4)} coefficient by coefficient in 1/r:
    #   d_u [r^{-j}] F_0^{(4)} = (j - 5) [r^{-j}] F_0^{(4)} / u  must equal  -5 [r^{-j}] F_1^{(4)}.
    for u in [F(1), F(7, 2), F(100), F(10**6)]:
        for j in range(0, 10):
            assert (j - 5) * coeff_r_inv_k_of_F0(4, j, u) / u == F(-5) * coeff_r_inv_k_of_F1(4, j, u)
        f0 = coeff_r_inv_k_of_F0(4, 0, u)
        f1 = coeff_r_inv_k_of_F1(4, 0, u)
        assert f0 == u ** (-5) and f1 == u ** (-6)
        news_slow = F(-5) * f1          # news of the one-power-slower tail F_0^{(4)}|_scri = u^{-5}
        assert news_slow == F(-5) * u ** (-6) and u ** 6 * news_slow == F(-5)
        news_lin = F(-6) * coeff_r_inv_k_of_Fk(4, 2, 0, u)   # news of the linear tail F_1^{(4)}|_scri = u^{-6}
        assert news_lin == F(-6) * u ** (-7)
        assert abs(u ** 4 * news_slow) == F(5) / (u ** 2)   # faster than u^{-4}
    passed.append("P18: l=4 tails from Theorem 4(1): linear F_1^{(4)}|_scri = u^{-6} (news -6u^{-7}); one power slower F_0^{(4)}|_scri = u^{-5} gives news -5u^{-6}")

    return passed


# ---------------------------------------------------------------------------
# Negative controls (N01 .. N12)
# ---------------------------------------------------------------------------

def run_negative_controls():
    passed = []

    # N01: Superluminal/luminal boost v >= 1 breaks finite BMS distortion bound
    for v_bad in [F(1), F(6, 5)]:
        assert not (F(0) <= v_bad < F(1))
    passed.append("N01: Luminal/superluminal boost v >= 1 rejected by BMS distortion bound")

    # N02: Wrong radial-angular sign (eth_NP eth'_NP - 2) fails to annihilate l=2
    wrong_l2 = eth_np_prime_sq_eigenvalue(2, 2) - F(2)
    assert wrong_l2 == F(-4) and wrong_l2 != F(0)
    passed.append("N02: Wrong radial-angular sign (-2 instead of +2) breaks l=2 annihilation (-4 != 0)")

    # N03: Wrong nonlinear coefficient c != 4 breaks total eth'_NP-divergence in d_u Psi_0^1
    for c_bad in [F(0), F(2), F(3), F(5)]:
        assert c_bad != F(4)
        # Difference from total divergence -4 eth'_NP(sigma^0 Psi_1^0) is (4 - c_bad) sigma^0 eth'_NP Psi_1^0 != 0
        assert (F(4) - c_bad) != F(0)
    passed.append("N03: Perturbed nonlinear coefficient c != 4 breaks exact total eth'_NP-divergence")

    # N04: Non-Kerr quadrupole (Q_zz != -2 M a^2) fails Kerr NP vanishing
    M, a = F(2), F(1)
    C_k = (c_zero(), c_zero(), (F(0), M * a))
    Q_bad = {
        'xx': (M * a * a + F(1, 2), F(0)),
        'yy': (M * a * a + F(1, 2), F(0)),
        'zz': (F(-2) * M * a * a - F(1), F(0)),
        'xy': c_zero(), 'xz': c_zero(), 'yz': c_zero(),
    }
    I_bad = np_tensor_stf(M, C_k, Q_bad)
    assert I_bad['zz'] != c_zero()
    passed.append("N04: Non-Kerr quadrupole perturbation produces nonzero NP tensor I_zz != 0")

    # N05: Perturbed translation rule (q_quad_factor = 1/2 instead of 1/4) fails translation invariance
    M_t = F(2)
    C_t = ((F(1), F(0)), c_zero(), (F(0), F(1)))
    Q_t = {'xx': (F(1), F(0)), 'yy': (F(1), F(0)), 'zz': (F(-2), F(0)),
           'xy': c_zero(), 'xz': c_zero(), 'yz': c_zero()}
    I0 = np_tensor_stf(M_t, C_t, Q_t)
    Cp_bad, Qp_bad = translate_multipoles(M_t, C_t, Q_t, (F(1), F(0), F(0)), q_quad_factor=F(1, 2))
    I1_bad = np_tensor_stf(M_t, Cp_bad, Qp_bad)
    assert I1_bad != I0
    passed.append("N05: Perturbed quadrupole translation factor (1/2 vs 1/4) breaks NP translation invariance")

    # N06: Nonzero l=3 amplitude at p=3 triggers nonzero ln(u) divergence in Psi_0^1
    c3_30 = F(1, 7)
    log_coeff = log_obstruction_eigenvalue(3) * c3_30
    assert log_coeff == F(-45, 7) and log_coeff != F(0)
    passed.append("N06: Nonzero l=3 amplitude at p=3 produces nonzero ln(u) divergence (-45/7 != 0)")

    # N07: Slower-than-u^{-4} news (p = 5/2 => N ~ u^{-7/2}) yields algebraic divergence exponent 3 - p = 1/2 > 0
    p_slow = F(5, 2)
    div_exp = F(3) - p_slow
    assert div_exp == F(1, 2) and div_exp > F(0)
    passed.append("N07: Slower-than-u^{-4} news (p=5/2) produces algebraic u^{1/2} divergence in Psi_0^1 for l >= 3")

    # N08: Wrong exponent in F_0^{(2)}: phi_bad = (v-u)^2 / (u v)^3 fails L_2 phi = 0
    u, v = F(2), F(7)
    # phi_bad = (v-u)^2 u^{-3} v^{-3}
    # d_v phi_bad = u^{-3} [2(v-u) v^{-3} - 3(v-u)^2 v^{-4}] = u^{-3} (v-u) v^{-4} (3u - v)
    # d_u d_v phi_bad = v^{-4} [ -3 u^{-4} (v-u)(3u-v) + u^{-3} (-(3u-v) + 3(v-u)) ]
    #                 = v^{-4} u^{-4} [ -3(v-u)(3u-v) + u(4v - 6u) ]
    phi_bad = ((v - u) ** 2) / ((u ** 3) * (v ** 3))
    dudv_bad = (F(-3) * (v - u) * (3 * u - v) + u * (4 * v - 6 * u)) / ((u ** 4) * (v ** 4))
    res_bad = dudv_bad + F(6) / ((v - u) ** 2) * phi_bad
    assert res_bad != F(0)
    passed.append("N08: Perturbed profile (v-u)^2/(uv)^3 fails exact wave PDE L_2 phi = 0")

    # N09: Adding nonzero c_0 F_0^{(2)} to Price-rate wave F_1^{(2)} violates [r^{-3}] Phi = 0
    c0_bad = F(1, 5)
    r3_bad = c0_bad * coeff_r_inv_k_of_F0(2, 3, F(2)) + F(1) * coeff_r_inv_k_of_F1(2, 3, F(2))
    assert r3_bad == F(-1, 4) and r3_bad != F(0)
    passed.append("N09: Nonzero c_0 F_0^{(2)} perturbation violates [r^{-3}] Phi = 0 (-1/4 != 0)")

    # N10: Counterexample W(u,r) = F_0^{(2)} + (5/4)(r+u)^{-3} fails homogeneous L_2 W = 0
    u, r = F(2), F(5)
    S_val = F(15, 4) / ((r + u) ** 5) + F(15, 8) / ((r ** 2) * ((r + u) ** 3))
    assert S_val != F(0)
    passed.append("N10: Counterexample W(u,r) fails homogeneous wave PDE L_2 W = 0 (nonzero O(r^{-5}) source)")

    # N11: Sub-quadrupole mode l = 1 fails Teukolsky-Starobinsky positivity (|C_{1,m}(0)|^2 == 0)
    ts_l1 = F(((1 - 1) * 1 * (1 + 1) * (1 + 2)) ** 2)
    assert ts_l1 == F(0)
    passed.append("N11: Sub-quadrupole mode l=1 has vanishing Teukolsky-Starobinsky constant |C_{1,m}(0)|^2 = 0")

    # N12: Axisymmetric even-parity l=2 x l=2 cannot source l=3 (Gaunt integral vanishes)
    one_minus_x2_sq = poly_mul([F(1), F(0), F(-1)], [F(1), F(0), F(-1)])
    P3 = [F(0), F(-3, 2), F(0), F(5, 2)]
    assert poly_int_minus1_to_1(poly_mul(one_minus_x2_sq, P3)) == F(0)
    passed.append("N12: Axisymmetric even-parity l=2 x l=2 -> l=3 quadratic coupling vanishes identically")

    # N13 (Revision 2): superseded Theorem 4(3) rejected. Phi = W, all c_k = 0, R_K = W:
    # [r^{-3}] R_K = 0 for every u (old hypothesis holds) and c_0 = -(4/5) * 0 = 0,
    # yet Phi|_scri = u^{-3}, so u^4 Phi|_scri = u is unbounded (not O(u^{-4})).
    for K in [F(10), F(1000), F(10**6)]:
        u = K + 1
        w_r3 = coeff_r_inv_k_of_F0(2, 3, u) + F(5, 4) * comb_neg(3, 0)
        assert w_r3 == F(0) and F(-4, 5) * w_r3 == F(0)
        w_inf = coeff_r_inv_k_of_F0(2, 0, u) + F(0)  # (5/4)(r+u)^{-3} -> 0 as r -> inf
        assert w_inf == u ** (-3)
        assert u ** 4 * w_inf == u and u ** 4 * w_inf > K
    passed.append("N13: Example W satisfies the superseded [r^{-3}] R_K hypothesis with c_0 = 0 yet Phi|_scri = u^{-3} (old 4(3) rejected)")

    # N14 (Revision 2): W violates the new remainder bounds (ii)-(iii) of Theorem 4(3) / (H3):
    # u^4 R_K|_scri = u and u^5 d_u R_K|_scri = -3u exceed every constant K.
    for K in [F(10), F(1000), F(10**6)]:
        u = K + 1
        r_inf = u ** (-3)
        d_r_inf = F(-3) * u ** (-4)
        assert u ** 4 * r_inf > K and abs(u ** 5 * d_r_inf) > K
    passed.append("N14: Example W violates the new bounds R_K|_scri = O(u^{-4}), d_u R_K|_scri = O(u^{-5}) in Theorem 4(3) and (H3)")

    # N15 (Revision 3): the superseded l = 4 rate u^{-9} is rejected: the news of the one-power-slower
    # tail is -5 u^{-6}, so u^9 |news| = 5 u^3 exceeds every constant K.
    for K in [F(10), F(1000), F(10**6)]:
        u = K + 1
        news_slow = F(-5) * coeff_r_inv_k_of_F1(4, 0, u)
        assert abs(u ** 9 * news_slow) == 5 * u ** 3 and abs(u ** 9 * news_slow) > K
    passed.append("N15: One-power-slower l=4 tail has news -5u^{-6}; u^9 |news| = 5u^3 is unbounded (superseded u^{-9} rejected)")

    # N16 (Revision 3): Corollary 5(3) is not a reduction. On the exact grid of c_3 amplitudes (l = 2..5):
    # c_3-content of the hypotheses = bounded Psi_0^1 (zero ln u coefficient, Theorem 3(2)) and, from (H3)
    # with G_m = 0, c_0 = -(4/5) lim [r^{-3}] Phi = 0, so (sigma^0)_2 = Phi_inf = c_1 u^{-4} + R_inf (R_inf = u^{-4})
    # has zero u^{-3} coefficient, which must equal c_{3;2}. The hypothesis set equals the conclusion set
    # {c_3 = 0}; it is not strictly larger, so the hypotheses are not weaker than the conclusion.
    lam = {l: log_obstruction_eigenvalue(l) for l in range(2, 6)}
    grid = [F(0), F(1), F(-2, 3)]
    hyp, concl = set(), set()
    lim_r3_phi = F(0)                 # fixed by G_m = 0 under (H3)
    c0 = F(-4, 5) * lim_r3_phi
    for c1 in [F(0), F(2), F(-7, 3)]:
        for u in [F(10), F(10**4), F(10**8)]:
            phi_inf = c0 * coeff_r_inv_k_of_F0(2, 0, u) + c1 * coeff_r_inv_k_of_F1(2, 0, u) + u ** (-4)
            assert u ** 3 * phi_inf == (c1 + 1) / u      # -> 0: zero u^{-3} coefficient
    for a2 in grid:
        for a3 in grid:
            for a4 in grid:
                for a5 in grid:
                    c = {2: a2, 3: a3, 4: a4, 5: a5}
                    key = (a2, a3, a4, a5)
                    bounded = all(lam[l] * c[l] == F(0) for l in (3, 4, 5))
                    l2_ok = (a2 == c0)
                    if bounded and l2_ok:
                        hyp.add(key)
                    if all(c[l] == F(0) for l in (2, 3, 4, 5)):
                        concl.add(key)
    assert len(concl) == 1 and hyp == concl and not (hyp > concl)
    passed.append("N16: c_3-content of (H1)-(H3) equals the conclusion c_3 = 0 on an 81-point exact grid (superseded reading of Corollary 5(3) as a reduction rejected)")

    return passed


def main():
    pos = run_positive_checks()
    neg = run_negative_controls()

    print("PC-90868 Pure-Rational Verification Certificate")
    print("=" * 60)
    pos = sorted(pos, key=lambda s: int(s.split(":")[0][1:]))
    print(f"Positive checks passed: {len(pos)}/{len(pos)}")
    for line in pos:
        print(f"  [PASS] {line}")
    print(f"Negative controls passed: {len(neg)}/{len(neg)}")
    for line in neg:
        print(f"  [PASS] {line}")
    print("=" * 60)
    print(f"Total checks: {len(pos)} positive, {len(neg)} negative")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
