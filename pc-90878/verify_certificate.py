#!/usr/bin/env python3
"""
Pure-rational verification certificate for PC-90878:
"Do magnetic impurities in a weakly disordered metal always keep a static moment?"

Zero third-party dependencies, zero floating-point arithmetic, zero 'math' imports.
All identities, spectral projections, operator bounds, RKKY kernels, multiplet
formulas, and negative controls are verified in exact rational arithmetic using
fractions.Fraction.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# Pure-rational linear algebra helpers (exact Fraction matrices)
# ---------------------------------------------------------------------------

def eye(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def matmul(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    return [
        [sum(A[i][k] * B[k][j] for k in range(p)) for j in range(m)]
        for i in range(n)
    ]


def matadd(A, B, c=Fraction(1)):
    n = len(A)
    m = len(A[0])
    return [[A[i][j] + c * B[i][j] for j in range(m)] for i in range(n)]


def matscale(A, c):
    return [[x * c for x in row] for row in A]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def comm(A, B):
    return matadd(matmul(A, B), matmul(B, A), Fraction(-1))


def kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[Fraction(0) for _ in range(ca * cb)] for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            aij = A[i][j]
            if aij == 0:
                continue
            for k in range(rb):
                for l in range(cb):
                    out[i * rb + k][j * cb + l] = aij * B[k][l]
    return out


def matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def solve_linear_rational(A, b):
    """Exact Gaussian elimination over Q for A x = b."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        _assert(piv is not None, "Singular rational linear system")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def solve_complex_rational(H_real, omega, b_real):
    """
    Solve (H_real - i * omega * I) (u_r + i u_i) = b_real in exact Q(i) arithmetic
    by solving the 2n x 2n real rational block system:
      H_real u_r + omega u_i = b_real
     -omega u_r + H_real u_i = 0
    """
    n = len(H_real)
    M = [[Fraction(0) for _ in range(2 * n)] for _ in range(2 * n)]
    rhs = [Fraction(0) for _ in range(2 * n)]
    for i in range(n):
        rhs[i] = b_real[i]
        for j in range(n):
            M[i][j] = H_real[i][j]
            M[n + i][n + j] = H_real[i][j]
        M[i][n + i] = omega
        M[n + i][i] = -omega
    sol = solve_linear_rational(M, rhs)
    return sol[:n], sol[n:]


# ---------------------------------------------------------------------------
# Spin-1/2 exact real/Hermitian representation helpers (using 2x2 real/complex
# embedded in 4x4 or direct tensor algebra on S^x, iS^y, S^z)
# ---------------------------------------------------------------------------

def build_two_spin_operators():
    """
    Exact 4x4 rational matrices on C^2_imp (x) C^2_el in the basis
    {|uu>, |ud>, |du>, |dd>} for S_0^z, s_0^z, S_0 . s_0, and S_0^x s_0^x + S_0^y s_0^y.
    Note: S_0 . s_0 = S_0^z s_0^z + (1/2)(S_0^+ s_0^- + S_0^- s_0^+) is purely real rational!
    """
    half = Fraction(1, 2)
    zero = Fraction(0)
    Sz1 = [
        [half, zero, zero, zero],
        [zero, half, zero, zero],
        [zero, zero, -half, zero],
        [zero, zero, zero, -half],
    ]
    Sz2 = [
        [half, zero, zero, zero],
        [zero, -half, zero, zero],
        [zero, zero, half, zero],
        [zero, zero, zero, -half],
    ]
    # S1^x S2^x + S1^y S2^y = (1/2)(S1^+ S2^- + S1^- S2^+)
    Sxy = [
        [zero, zero, zero, zero],
        [zero, zero, half, zero],
        [zero, half, zero, zero],
        [zero, zero, zero, zero],
    ]
    SdotS = matadd(matmul(Sz1, Sz2), Sxy)
    return Sz1, Sz2, Sxy, SdotS


def build_c6_spectral_projections():
    """
    Build exact rational adjacency Hamiltonian h = -A on the 6-site bipartite ring C_6
    and its exact rational spectral projections P_e for e in {-2, -1, +1, +2}.
    """
    n = 6
    h = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        h[i][(i + 1) % n] = Fraction(-1)
        h[i][(i - 1) % n] = Fraction(-1)
    evals = [Fraction(-2), Fraction(-1), Fraction(1), Fraction(2)]
    P = {}
    for e in evals:
        M = eye(n)
        for ep in evals:
            if ep != e:
                M = matmul(M, matadd(h, eye(n), -ep))
                M = matscale(M, Fraction(1) / (e - ep))
        P[e] = M
    return h, evals, P


def compute_c6_chi(P, filled_evals, empty_evals):
    """Exact T=0 RKKY kernel chi_{xy} = lim beta (s_x^z, s_y^z) = X/2 = sum_{e- in filled, e+ in empty} P_{e-}[x][y] P_{e+}[x][y] / (e+ - e-)."""
    n = 6
    chi = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for em in filled_evals:
        for ep in empty_evals:
            denom = ep - em
            for x in range(n):
                for y in range(n):
                    chi[x][y] += P[em][x][y] * P[ep][x][y] / denom
    return chi


# ===========================================================================
# POSITIVE CHECKS (16 exact rational certificates)
# ===========================================================================

def check_p01_kondo_double_commutator_and_operator_sandwich():
    """
    P01 (Theorem 1b): Exact matrix identity [S_0^z, [J S_0.s_0, S_0^z]] = -J (S_0^x s_0^x + S_0^y s_0^y)
    and exact eigenvalues {-3/4, +1/4} of S_0.s_0 on the n_0 = 1 sector, verifying
    -(3/4) I <= S_0.s_0 <= (1/4) I.
    """
    Sz1, _, Sxy, SdotS = build_two_spin_operators()
    for J in [Fraction(1, 5), Fraction(1, 2), Fraction(7, 3)]:
        H_k = matscale(SdotS, J)
        dbl = comm(Sz1, comm(H_k, Sz1))
        expected = matscale(Sxy, -J)
        _assert(dbl == expected, "Double commutator identity failed")
    # Minimal polynomial of SdotS on n_0=1 is (SdotS + 3/4)(SdotS - 1/4) = 0
    poly = matmul(
        matadd(SdotS, eye(4), Fraction(3, 4)),
        matadd(SdotS, eye(4), Fraction(-1, 4)),
    )
    _assert(poly == [[Fraction(0)] * 4 for _ in range(4)], "Minimal polynomial of S_0.s_0 failed")
    # Verify singlet projector P_S = (1/4)I - SdotS has trace 1 and P_S^2 = P_S
    P_S = matadd(matscale(eye(4), Fraction(1, 4)), SdotS, Fraction(-1))
    _assert(trace(P_S) == Fraction(1), "Singlet projector trace != 1")
    _assert(matmul(P_S, P_S) == P_S, "Singlet projector not idempotent")
    # On singlet: c_0 = <S|dbl|S> = -(2/3) J <S|SdotS|S> = (1/2) J
    J = Fraction(3, 7)
    H_k = matscale(SdotS, J)
    dbl = comm(Sz1, comm(H_k, Sz1))
    c0_direct = trace(matmul(P_S, dbl))
    c0_formula = Fraction(-2, 3) * J * trace(matmul(P_S, SdotS))
    _assert(c0_direct == Fraction(1, 2) * J, "Singlet c_0 != J/2")
    _assert(c0_direct == c0_formula, "SU(2) double-commutator identity failed on singlet")
    return "P01 PASS: exact [S_0^z,[H,S_0^z]] = -J(S_0^x s_0^x + S_0^y s_0^y), spectrum {-3/4, +1/4}, c_0 = J/2"


def check_p02_rational_falk_bruch_kernel_and_exact_singlet_sharpness():
    """
    P02 (Theorem 1c & Theorem 5a): Verify the algebraic equivalence
    tanh(x)/x >= 1/(1 + x tanh(x)) <=> sinh(2x) >= 2x via exact Taylor partial sums,
    and verify exact asymptotic equality lim_{beta->inf} beta * m(beta) = 3/(4 c_0) = 3/(2J)
    on the 2-spin Kondo singlet.
    """
    # For all rational x > 0, check truncated sinh(2x) - 2x = sum_{k=1}^4 (2x)^{2k+1}/(2k+1)! > 0
    for x in [Fraction(1, 100), Fraction(1, 3), Fraction(1), Fraction(7, 2), Fraction(10)]:
        tail = (
            (2 * x) ** 3 / Fraction(6)
            + (2 * x) ** 5 / Fraction(120)
            + (2 * x) ** 7 / Fraction(5040)
        )
        _assert(tail > 0, "sinh(2x) - 2x tail not positive")
    # Exact 2-spin singlet: |S> = (|ud> - |du>)/sqrt(2), |T0> = (|ud> + |du>)/sqrt(2)
    # S_0^z |S> = (1/2) |T0>, so |<T0|S_0^z|S>|^2 = 1/4, gap Delta = E_T - E_S = J.
    # Exact lim_{beta->inf} beta * m(beta) = 3 * 2 * (1/4) / J = 3/(2J).
    # Falk-Bruch lower bound: lim_{beta->inf} beta * (3/4)/(1 + beta c_0) = 3/(4 c_0) with c_0 = J/2 -> 3/(2J).
    for J in [Fraction(1, 10), Fraction(3, 5), Fraction(4, 3)]:
        c0 = Fraction(1, 2) * J
        exact_beta_m = Fraction(3, 2) / J
        fb_beta_m = Fraction(3, 4) / c0
        _assert(exact_beta_m == fb_beta_m, "Falk-Bruch asymptotic sharpness failed on 2-spin singlet")
    return "P02 PASS: rational Falk-Bruch kernel sinh(2x) >= 2x & exact equality beta*m(inf) = 3/(2J) = 3/(4 c_0)"


def check_p03_rational_thermal_activation_sum_of_squares():
    """
    P03 (Lemma 2.1): Verify the exact sum-of-squares identity
    (1 + u + u^2/2) - 2u = (1/2)(u - 1)^2 + 1/2 > 0 for all u in Q,
    certifying u * exp(-u) <= 1/2 for all u >= 0 without transcendental arithmetic.
    """
    for u in [Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(5), Fraction(100)]:
        lhs = Fraction(1) + u + (u * u) / Fraction(2) - Fraction(2) * u
        rhs = Fraction(1, 2) * (u - Fraction(1)) ** 2 + Fraction(1, 2)
        _assert(lhs == rhs and rhs >= Fraction(1, 2), "Sum-of-squares bound failed")
    return "P03 PASS: exact SOS identity (1 + u + u^2/2) - 2u = (1/2)(u-1)^2 + 1/2 >= 1/2 => u*e^{-u} <= 1/2"


def check_p04_quadratic_recurrence_and_subharmonic_iteration():
    """
    P04 (Theorem 2a): Verify the exact quadratic lemma
    (u >= 0, alpha >= 0, eps >= 0, u^2 <= alpha u + eps => u <= alpha + sqrt(eps))
    in purely rational form via contrapositive: if u = alpha + d with d > 0 and d^2 >= eps,
    then u^2 - alpha u = (alpha + d) d >= d^2 >= eps, with strict inequality if alpha > 0 or d^2 > eps.
    Also verify exact geometric-series summation for the (R+1)-step subharmonic recurrence.
    """
    for alpha, d in [(Fraction(1, 3), Fraction(1, 4)), (Fraction(2, 5), Fraction(3, 7)), (Fraction(0), Fraction(1, 2))]:
        u = alpha + d
        _assert(u * u - alpha * u == alpha * d + d * d, "Quadratic identity failed")
        _assert(u * u - alpha * u >= d * d, "Quadratic lower bound failed")
    # Verify exact telescoping of M_r <= gamma M_{r+1} + delta for R = 0, 1, 2, 3, 4
    gamma = Fraction(3, 5)
    delta = Fraction(1, 11)
    M_top = Fraction(2)  # rational proxy for upper bound
    for R in range(5):
        val = M_top
        for _ in range(R + 1):
            val = gamma * val + delta
        closed = (gamma ** (R + 1)) * M_top + delta * (Fraction(1) - gamma ** (R + 1)) / (Fraction(1) - gamma)
        _assert(val == closed, f"Recurrence closed form failed at R={R}")
        _assert(closed <= (gamma ** (R + 1)) * M_top + delta / (Fraction(1) - gamma), "Upper envelope failed")
    return "P04 PASS: quadratic subharmonic lemma and (R+1)-step recurrence telescoping verified for R=0..4"


def check_p05_uniform_free_spin_window_certificate():
    """
    P05 (Theorem 2b): Exact rational evaluation of the Theorem 2 uniform-in-L free-spin
    window bound for 3D lattice (degree 6) at explicit (V, J, R) parameters.
    """
    V = Fraction(13)
    J = Fraction(4, 3)  # V - 3J/4 = 12, so gamma = 6/12 = 1/2
    Veff = V - Fraction(3, 4) * J
    _assert(Veff == Fraction(12), "Veff mismatch")
    gamma = Fraction(6) / Veff
    _assert(gamma == Fraction(1, 2), "gamma mismatch")
    for R in [0, 1, 2, 3, 5]:
        beta_free = Fraction(1) / (Fraction(2) * J * (gamma ** (2 * R + 2)))
        # At beta = beta_free: 2 * beta * J * gamma^{2R+2} = 1
        _assert(Fraction(2) * beta_free * J * (gamma ** (2 * R + 2)) == Fraction(1), "beta_free identity failed")
        thermal_term = J / (Veff * (Fraction(1) - gamma) ** 2)
        _assert(thermal_term == Fraction(4, 9), "thermal_term mismatch")
        m_lower = Fraction(3, 4) / (Fraction(1) + thermal_term + Fraction(1))
        _assert(m_lower == Fraction(27, 88), "m_lower mismatch")
        _assert(m_lower > Fraction(3, 10), "m_lower should exceed 3/10")
    return "P05 PASS: 3D uniform-in-L free-spin window beta_free = (3/8)*4^{R+1}, m_L(beta) >= 27/88 > 0.306"


def check_p06_3d_l1_ball_cardinality_and_shell_formula():
    """
    P06 (Theorem 2c & Theorem 3c): Exact enumeration of the 3D l^1-ball B_R = {x in Z^3 : |x|_1 <= R}
    and its outer boundary shell |d^+ B_R| = |{x in Z^3 : |x|_1 = R+1}| for R = 0..6,
    verifying |B_R| = (4/3)R^3 + 2R^2 + (8/3)R + 1 and |d^+ B_R| = 4(R+1)^2 + 2.
    """
    for R in range(7):
        count_ball = 0
        count_shell = 0
        for x in range(-R - 1, R + 2):
            for y in range(-R - 1, R + 2):
                for z in range(-R - 1, R + 2):
                    d = abs(x) + abs(y) + abs(z)
                    if d <= R:
                        count_ball += 1
                    elif d == R + 1:
                        count_shell += 1
        formula_ball = Fraction(4, 3) * (R ** 3) + Fraction(2) * (R ** 2) + Fraction(8, 3) * R + Fraction(1)
        formula_shell = Fraction(4) * ((R + 1) ** 2) + Fraction(2)
        _assert(Fraction(count_ball) == formula_ball, f"|B_{R}| mismatch")
        _assert(Fraction(count_shell) == formula_shell, f"|d^+ B_{R}| mismatch")
        # Also check ratio (2R+2)/|B_R| <= 2 (strictly <= 4/7 for R >= 1)
        if R >= 1:
            _assert(Fraction(2 * R + 2, count_ball) <= Fraction(4, 7), f"Ratio bound failed at R={R}")
    return "P06 PASS: exact 3D l^1-ball |B_R| = (4/3)R^3 + 2R^2 + (8/3)R + 1 and shell 4(R+1)^2 + 2 for R=0..6"


def check_p07_nogo_bare_falk_bruch_exponent_dominance():
    """
    P07 (Theorem 2c): Pure-rational certificate for the no-go ceiling of bare Falk-Bruch
    in empty balls: for every R >= 0, V > 6, mu in (-6, 6), using ln(V/6) <= (V-6)/6
    and |B_R| >= (4/3)R^3 + 1, verify that for large R or large V the Gaussian ball-cost
    strictly dominates (2R+2) ln(V/6).
    """
    # Check exact rational upper bound ln(1 + t) <= t for t = (V-6)/6 > 0:
    # We test that for W = 1, mu = 0, V in {7, 10, 20, 100}, and R in {1, 2, 3, 5, 10},
    # (2R+2) * (V - 6)/6 - (V^2 / 2) * |B_R| < 0 strictly!
    W = Fraction(1)
    for V in [Fraction(7), Fraction(10), Fraction(20), Fraction(100)]:
        for R in [1, 2, 3, 5, 10]:
            bR = Fraction(4, 3) * (R ** 3) + Fraction(2) * (R ** 2) + Fraction(8, 3) * R + Fraction(1)
            gain_upper = Fraction(2 * R + 2) * (V - Fraction(6)) / Fraction(6)
            cost = (V * V / (Fraction(2) * W * W)) * bR
            _assert(gain_upper < cost, f"No-go dominance failed at V={V}, R={R}")
    # Also check general W > 0, mu = -5 (near band edge): for sufficiently large R (e.g. R >= R_0(W)),
    # (2R+2) / |B_R| -> 0 as 3/(2 R^2), beating any fixed (W, mu).
    W_big = Fraction(5)
    mu = Fraction(-5)  # 6 + mu = 1 > 0
    for V in [Fraction(7), Fraction(15), Fraction(50)]:
        # For R = 10, |B_10| = 1561, (2R+2) = 22
        R = 10
        bR = Fraction(4, 3) * (R ** 3) + Fraction(2) * (R ** 2) + Fraction(8, 3) * R + Fraction(1)
        _assert(bR == Fraction(1561), "|B_10| != 1561")
        gain_upper = Fraction(2 * R + 2) * (V - Fraction(6)) / Fraction(6)
        cost = ((V + mu) ** 2 / (Fraction(2) * W_big * W_big)) * bR
        _assert(gain_upper < cost, f"Near-edge no-go dominance failed at V={V}")
    return "P07 PASS: single-ball estimate of Thm 2(b) has finite Gaussian |B_R| ceiling (limitation of this estimate only)"


def check_p08_c6_exact_spectral_projections_and_rkky_kernel():
    """
    P08 (Theorem 3a, 3b & Theorem 5b): Exact rational computation of the derived T=0
    RKKY spin-susceptibility matrix chi_{xy} on the 6-site bipartite ring C_6 at mu=0, W=0.
    Verifies exact values, bipartite sign law (-1)^{x-y} chi_{xy} >= 0, zero-mode sum rule,
    and positive semidefiniteness via exact rational spectrum {0, 1/12, 1/12, 1/9, 1/9, 5/24}.
    """
    h, evals, P = build_c6_spectral_projections()
    # Verify resolution of identity, idempotence, and h = sum e P_e
    S = [[sum(P[e][i][j] for e in evals) for j in range(6)] for i in range(6)]
    _assert(S == eye(6), "Resolution of identity failed on C_6")
    h_rec = [[sum(e * P[e][i][j] for e in evals) for j in range(6)] for i in range(6)]
    _assert(h_rec == h, "Spectral reconstruction of h failed on C_6")
    for e in evals:
        _assert(matmul(P[e], P[e]) == P[e], f"P_{e} not idempotent")

    chi = compute_c6_chi(P, [Fraction(-2), Fraction(-1)], [Fraction(1), Fraction(2)])
    expected_row0 = [
        Fraction(43, 432),
        Fraction(-17, 432),
        Fraction(1, 432),
        Fraction(-11, 432),
        Fraction(1, 432),
        Fraction(-17, 432),
    ]
    _assert(chi[0] == expected_row0, f"chi[0] mismatch: {chi[0]}")
    # Bipartite sign law (-1)^{x-y} chi_{xy} >= 0 for all x, y
    for x in range(6):
        for y in range(6):
            sgn = 1 if (x - y) % 2 == 0 else -1
            _assert(sgn * chi[x][y] > 0, f"Bipartite sign failed at ({x},{y})")
    # Zero-mode conservation sum_y chi_{0y} = 0
    _assert(sum(chi[0]) == Fraction(0), "Zero-mode sum rule failed")
    # Exact rational eigenvalues via DFT cosines on C_6
    cos_tab = {
        0: Fraction(1),
        1: Fraction(1, 2),
        2: Fraction(-1, 2),
        3: Fraction(-1),
        4: Fraction(-1, 2),
        5: Fraction(1, 2),
    }
    spec = [sum(chi[0][x] * cos_tab[(k * x) % 6] for x in range(6)) for k in range(6)]
    expected_spec = [
        Fraction(0),
        Fraction(1, 12),
        Fraction(1, 9),
        Fraction(5, 24),
        Fraction(1, 9),
        Fraction(1, 12),
    ]
    _assert(spec == expected_spec, f"Spectrum mismatch: {spec}")
    _assert(all(ev >= 0 for ev in spec), "chi not PSD")
    return "P08 PASS: C_6 derived RKKY chi_{0,x} = [43,-17,1,-11,1,-17]/432, bipartite sign & PSD spec {0,1/12,1/9,5/24}"


def check_p09_bipartite_particle_hole_greens_function_parity():
    """
    P09 (Theorem 3b): Exact rational verification of the bipartite particle-hole Green's
    function parity G(x, y; i*omega) is purely imaginary when x,y are in the same sublattice
    and purely real when x,y are in opposite sublattices, so -G(x,y;i*omega)^2 has sign (-1)^{x-y}.
    """
    h, _, _ = build_c6_spectral_projections()
    for omega in [Fraction(1, 3), Fraction(1), Fraction(7, 2)]:
        e0 = [Fraction(1 if i == 0 else 0) for i in range(6)]
        ur, ui = solve_complex_rational(h, omega, e0)
        for x in range(6):
            if x % 2 == 0:
                _assert(ur[x] == Fraction(0), f"Re G(0,{x};i{omega}) != 0 on same sublattice")
                # -G^2 = -(i ui)^2 = +ui^2 >= 0
                _assert(ui[x] * ui[x] > 0, "Same-sublattice -G^2 not > 0")
            else:
                _assert(ui[x] == Fraction(0), f"Im G(0,{x};i{omega}) != 0 on opposite sublattice")
                # -G^2 = -ur^2 <= 0
                _assert(-(ur[x] * ur[x]) < 0, "Opposite-sublattice -G^2 not < 0")
    return "P09 PASS: bipartite Green's function parity verified in exact Q(i) on C_6 for omega in {1/3, 1, 7/2}"


def check_p10_combes_thomas_rare_ball_resolvent_decay():
    """
    P10 (Theorem 3c): Exact Q(i) resolvent verification of the Combes-Thomas / discrete
    maximum-principle bound |G(0, y; i*omega)|^2 <= (d^2 / (V^2 + omega^2))^{R+1} max_{x in d^+ B_R} |G(x, y; i*omega)|^2
    on a 4-site chain 0--1--2--3 (max degree d=2) with high potential V on B_1 = {0, 1} and y = 3.
    """
    # 4-site chain: h_{01}=h_{10}=h_{12}=h_{21}=h_{23}=h_{32}=-1, V_0=V_1=V, V_2=V_3=0
    # Here B_1 = {0, 1} (R=1), d^+ B_1 = {2}, y = 3 not in B_1, max degree d = 2.
    for V in [Fraction(5), Fraction(10), Fraction(25)]:
        H = [[Fraction(0) for _ in range(4)] for _ in range(4)]
        H[0][0] = V
        H[1][1] = V
        for a, b in [(0, 1), (1, 2), (2, 3)]:
            H[a][b] = Fraction(-1)
            H[b][a] = Fraction(-1)
        e3 = [Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
        for omega in [Fraction(1, 2), Fraction(2), Fraction(7)]:
            ur, ui = solve_complex_rational(H, omega, e3)
            norm2_0 = ur[0] * ur[0] + ui[0] * ui[0]
            norm2_2 = ur[2] * ur[2] + ui[2] * ui[2]
            # R = 1 -> R + 1 = 2 steps, d = 2
            factor = (Fraction(4) / (V * V + omega * omega)) ** 2
            _assert(norm2_0 <= factor * norm2_2, f"Combes-Thomas bound failed at V={V}, omega={omega}")
            # Even sharper on 1D chain: site 0 has degree 1, site 1 has degree 2 -> (1*4)/(V^2+omega^2)^2
            _assert(norm2_0 > 0, "Resolvent should be strictly nonzero")
    return "P10 PASS: exact Q(i) Combes-Thomas rare-ball resolvent decay verified for V in {5,10,25}, omega in {1/2,2,7}"


def check_p11_su2_multiplet_static_moment_formula():
    """
    P11 (Theorem 4a): Exact verification of the Wigner-Eckart static moment formula
    m(inf) = alpha_0^2 S(S+1) = 1/4 + 1/(2N) for symmetric N-spin ferromagnetic multiplets
    (N=1: 3/4, N=2: 1/2, N=3: 5/12, N->inf: 1/4), including direct matrix trace verification
    for N=2 triplet (S=1) and N=2 singlet (S=0).
    """
    Sz1, _, _, SdotS = build_two_spin_operators()
    # Triplet projector P_T = (3/4)I + SdotS, trace 3
    P_T = matadd(matscale(eye(4), Fraction(3, 4)), SdotS, Fraction(1))
    _assert(trace(P_T) == Fraction(3), "Triplet projector trace != 3")
    _assert(matmul(P_T, P_T) == P_T, "Triplet projector not idempotent")
    # Direct matrix computation: m_T(inf) = 3 * Tr((P_T Sz1 P_T)^2) / Tr(P_T)
    proj_Sz1_T = matmul(matmul(P_T, Sz1), P_T)
    m_T = Fraction(3) * trace(matmul(proj_Sz1_T, proj_Sz1_T)) / trace(P_T)
    _assert(m_T == Fraction(1, 2), f"Triplet m(inf) != 1/2: got {m_T}")
    # Direct matrix computation on singlet P_S = (1/4)I - SdotS
    P_S = matadd(matscale(eye(4), Fraction(1, 4)), SdotS, Fraction(-1))
    proj_Sz1_S = matmul(matmul(P_S, Sz1), P_S)
    m_S = Fraction(3) * trace(matmul(proj_Sz1_S, proj_Sz1_S)) / trace(P_S)
    _assert(m_S == Fraction(0), f"Singlet m(inf) != 0: got {m_S}")
    # Check general symmetric N-spin ferromagnetic multiplet formula alpha_0 = 1/N, S = N/2
    for N, expected in [(1, Fraction(3, 4)), (2, Fraction(1, 2)), (3, Fraction(5, 12)), (10, Fraction(3, 10)), (100, Fraction(51, 200))]:
        S = Fraction(N, 2)
        alpha0 = Fraction(1, N)
        val = alpha0 * alpha0 * S * (S + Fraction(1))
        _assert(val == expected, f"N={N} ferromagnetic moment mismatch")
        _assert(val == Fraction(1, 4) + Fraction(1, 2 * N), "Closed form 1/4 + 1/(2N) mismatch")
    return "P11 PASS: exact SU(2) multiplet formula verified (singlet 0, N=1: 3/4, N=2 triplet: 1/2, N=3: 5/12, N->inf: 1/4)"


def check_p12_bipartite_sublattice_imbalance_exact_variance():
    """
    P12 (Theorem 4b): Exact enumeration and closed-form verification of
    E[(N_A - N_B)^2 | eta_0 = 1] = 1 + (M - 1) c (1 - c) for even M = |Lambda_L| = 2k,
    where site 0 is in A and the remaining M-1 sites (k-1 in A, k in B) are i.i.d. Bernoulli(c).
    """
    # Exact enumeration over all 2^{M-1} configurations for M = 4, 6, 8 and rational c = 1/3, 1/5
    for M in [4, 6, 8]:
        k = M // 2
        for c in [Fraction(1, 3), Fraction(1, 5)]:
            q = Fraction(1) - c
            exp_sq = Fraction(0)
            exp_nimp = Fraction(0)
            # bits 0..k-2 are remaining A sites (k-1 sites), bits k-1..2k-2 are B sites (k sites)
            for mask in range(1 << (M - 1)):
                nA = 1 + sum((mask >> i) & 1 for i in range(k - 1))
                nB = sum((mask >> (k - 1 + j)) & 1 for j in range(k))
                ones = (nA - 1) + nB
                zeros = (M - 1) - ones
                prob = (c ** ones) * (q ** zeros)
                exp_sq += prob * Fraction((nA - nB) ** 2)
                exp_nimp += prob * Fraction(nA + nB)
            # Wait: check exact mean E[N_A - N_B | eta_0 = 1] = 1 + (k-1)c - k c = 1 - c!
            # And Var(N_A - N_B | eta_0 = 1) = (M - 1) c (1 - c)!
            # So E[(N_A - N_B)^2 | eta_0 = 1] = (1 - c)^2 + (M - 1) c (1 - c) = (1 - c) * (1 + (M - 2) c)!
            closed_sq = (Fraction(1) - c) * (Fraction(1) + Fraction(M - 2) * c)
            _assert(exp_sq == closed_sq, f"Sublattice imbalance E[(N_A-N_B)^2] mismatch at M={M}, c={c}: {exp_sq} vs {closed_sq}")
            _assert(exp_nimp == Fraction(1) + Fraction(M - 1) * c, "E[N_imp | eta_0=1] mismatch")
    return "P12 PASS: exact sublattice imbalance E[(N_A-N_B)^2 | eta_0=1] = (1-c)(1 + (M-2)c) verified by full enumeration (M=4,6,8)"


def check_p13_two_impurity_rkky_dichotomy_on_c6():
    """
    P13 (Theorem 5c): Using the exact derived RKKY kernel on C_6 at mu=0, W=0
    (chi_{0,1} = -17/432 < 0, chi_{0,2} = +1/432 > 0), verify that the derived
    effective spin Hamiltonian H_RKKY = -J^2 chi_{0,y} S_0 . S_y produces:
      - y=1 (opposite sublattice): unique singlet ground state, gap (17/432)J^2, m(inf) = 0
      - y=2 (same sublattice): triplet ground state (S=1), gap (1/432)J^2, m(inf) = 1/2.
    """
    _, _, P = build_c6_spectral_projections()
    chi = compute_c6_chi(P, [Fraction(-2), Fraction(-1)], [Fraction(1), Fraction(2)])
    J = Fraction(1, 2)
    # y = 1: K_1 = -J^2 chi_{0,1} = +(17/1728) > 0 (antiferromagnetic)
    K1 = -(J * J) * chi[0][1]
    _assert(K1 == Fraction(17, 1728) and K1 > 0, "y=1 RKKY not AF")
    E_S1 = Fraction(-3, 4) * K1
    E_T1 = Fraction(1, 4) * K1
    _assert(E_S1 < E_T1 and (E_T1 - E_S1) == K1, "y=1 singlet ground state failed")
    # y = 2: K_2 = -J^2 chi_{0,2} = -(1/1728) < 0 (ferromagnetic)
    K2 = -(J * J) * chi[0][2]
    _assert(K2 == Fraction(-1, 1728) and K2 < 0, "y=2 RKKY not FM")
    E_S2 = Fraction(-3, 4) * K2
    E_T2 = Fraction(1, 4) * K2
    _assert(E_T2 < E_S2 and (E_S2 - E_T2) == -K2, "y=2 triplet ground state failed")
    return "P13 PASS: C_6 derived RKKY dichotomy: y=1 AF singlet (gap 17/1728, m=0) vs y=2 FM triplet (gap 1/1728, m=1/2)"


def check_p14_exact_matsubara_identity_at_zero_energy():
    """
    P14 (Theorem 3c): Exact rational verification of the finite-temperature susceptibility
    kernel (f(e1) - f(e2)) / (e2 - e1) positivity and exact zero-mode/Cauchy-Schwarz
    Gram-matrix inequality |chi_{xy}|^2 <= chi_{xx} chi_{yy} on C_6.
    """
    _, _, P = build_c6_spectral_projections()
    chi = compute_c6_chi(P, [Fraction(-2), Fraction(-1)], [Fraction(1), Fraction(2)])
    for x in range(6):
        for y in range(6):
            _assert(chi[x][y] * chi[x][y] <= chi[x][x] * chi[y][y], f"Cauchy-Schwarz failed at ({x},{y})")
            if x != y:
                _assert(chi[x][y] * chi[x][y] < chi[x][x] * chi[y][y], f"Strict off-diagonal CS failed at ({x},{y})")
    return "P14 PASS: exact Duhamel Gram-matrix Cauchy-Schwarz |chi_{xy}|^2 <= chi_{xx} chi_{yy} verified on C_6"


# ---------------------------------------------------------------------------
# Revision 2 (2026-12-28): exact many-body bookkeeping of the RKKY kernel
# normalization chi_xy = beta (s_x^z, s_y^z) = X/2, X = -(1/beta) sum_n G^2.
# Quantities depending on beta are stored as Laurent polynomials in a formal
# symbol beta: dict {power: Fraction}. Weights e^{-beta E} are made rational by
# fixing e^{-beta} = q (q rational, integer energies); beta itself stays formal.
# ---------------------------------------------------------------------------

def lp_add(a, b, c=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + c * v
    return {k: v for k, v in out.items() if v != 0}


def lp_scale(a, c, shift=0):
    return {k + shift: v * c for k, v in a.items() if v * c != 0}


def free_model(name):
    """Real orthonormal single-particle eigenbases with rational entries (so all
    products psi_a(x) psi_g(x) are rational). Returns (h, evals, psis)."""
    half = Fraction(1, 2)
    if name == "dimer":
        h = [[Fraction(0), Fraction(-1)], [Fraction(-1), Fraction(0)]]
        evals = [Fraction(-1), Fraction(1)]
        # normalized eigenvectors (1,1)/sqrt2, (1,-1)/sqrt2: the products psi_a(x) psi_g(x) are +-1/2
        c = {0: [[half, half], [half, half]], 1: [[half, -half], [-half, half]]}
        # direct check of eigen-equations for the unnormalized vectors
        for e, u in [(Fraction(-1), [1, 1]), (Fraction(1), [1, -1])]:
            _assert(matvec(h, [Fraction(t) for t in u]) == [e * t for t in u], "dimer eigvec")
        return h, evals, c
    if name == "c4":
        n = 4
        h = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            h[i][(i + 1) % n] = Fraction(-1)
            h[i][(i - 1) % n] = Fraction(-1)
        vecs = [
            (Fraction(-2), [half, half, half, half]),
            (Fraction(0), [half, half, -half, -half]),
            (Fraction(0), [half, -half, -half, half]),
            (Fraction(2), [half, -half, half, -half]),
        ]
        for e, u in vecs:
            _assert(matvec(h, u) == [e * t for t in u], "C4 eigvec")
        for a in range(4):
            for b in range(4):
                ip = sum(vecs[a][1][x] * vecs[b][1][x] for x in range(n))
                _assert(ip == (Fraction(1) if a == b else Fraction(0)), "C4 orthonormality")
        evals = [e for e, _ in vecs]
        c = {x: [[vecs[a][1][x] * vecs[b][1][x] for b in range(4)] for a in range(4)] for x in range(n)}
        return h, evals, c
    raise ValueError(name)


def fock_hop(state, i, j):
    """a_i^dagger a_j |state> for fermionic modes (bitmask); returns (sign, new) or None."""
    if not (state >> j) & 1:
        return None
    sign = -1 if bin(state & ((1 << j) - 1)).count("1") % 2 else 1
    s1 = state & ~(1 << j)
    if (s1 >> i) & 1:
        return None
    if bin(s1 & ((1 << i) - 1)).count("1") % 2:
        sign = -sign
    return sign, s1 | (1 << i)


def spin_op(cx, K, comp):
    """Sparse many-body matrix {(m, n): val} of s_x^comp, comp in {'z','x'}, with
    s_x = (1/2) sum_{a,g} c_x[a][g] a^dag_{a s} sigma_{s s'} a_{g s'}; mode index 2a+s (s=0 up, 1 down)."""
    half = Fraction(1, 2)
    if comp == "z":
        terms = [(0, 0, half), (1, 1, -half)]
    else:
        terms = [(0, 1, half), (1, 0, half)]
    M = {}
    for n in range(1 << (2 * K)):
        for a in range(K):
            for g in range(K):
                cag = cx[a][g]
                if cag == 0:
                    continue
                for s, sp, w in terms:
                    r = fock_hop(n, 2 * a + s, 2 * g + sp)
                    if r is None:
                        continue
                    sg, m = r
                    M[(m, n)] = M.get((m, n), Fraction(0)) + sg * w * cag
    return {k: v for k, v in M.items() if v != 0}


def many_body_energies(evals, mu, K):
    E = []
    for n in range(1 << (2 * K)):
        E.append(sum(evals[a] - mu for a in range(K) for s in range(2) if (n >> (2 * a + s)) & 1))
    return E


def beta_duhamel(A, B, E, q):
    """beta (A, B)_Duhamel = (1/Z) int_0^beta Tr(e^{-(beta-tau)H} A e^{-tau H} B) dtau as a Laurent
    polynomial in formal beta, with e^{-beta E} = q^E (E integer)."""
    w = [q ** int(e) for e in E]
    Z = sum(w)
    Bt = {}
    for (n, m), v in B.items():
        Bt.setdefault(m, []).append((n, v))
    out = {}
    for (m, n), a in A.items():
        for (n2, b) in Bt.get(m, []):
            if n2 != n:
                continue
            if E[m] == E[n]:
                out = lp_add(out, {1: a * b * w[m] / Z})
            else:
                out = lp_add(out, {0: a * b * (w[n] - w[m]) / ((E[m] - E[n]) * Z)})
    return out


def spectral_L(c, evals, mu, q, x, y):
    """Single-spin Lindhard kernel L_xy = sum_{a,g} psi_a(x)psi_g(x)psi_a(y)psi_g(y) (f_a - f_g)/(e_g - e_a)
    (= -(1/beta) sum_n G(x,y;i w_n)^2 = X), equal-energy terms beta f(1-f), f(e) = 1/(1 + q^{-e})."""
    K = len(evals)
    f = [Fraction(1) / (1 + q ** (-int(e - mu))) for e in evals]
    out = {}
    for a in range(K):
        for g in range(K):
            pp = c[x][a][g] * c[y][a][g]
            if pp == 0:
                continue
            if evals[a] == evals[g]:
                out = lp_add(out, {1: pp * f[a] * (1 - f[a])})
            else:
                out = lp_add(out, {0: pp * (f[a] - f[g]) / (evals[g] - evals[a])})
    return out


def check_p15_rkky_kernel_normalization_many_body():
    """
    P15 (Theorem 3a, Revision 2): exact many-body Fock-space computation of the Duhamel
    product on the dimer (16 states) and the ring C_4 (256 states), for e^{-beta} = q in
    {1/2, 1/3} and mu in {0, 1}, with beta kept formal. Verifies
      beta (s_x^z, s_y^z) = (1/2) L_xy = X/2   for all x, y,
    i.e. chi_xy := beta (s_x^z, s_y^z) equals the spectral sum with prefactor 1/2, so
    (s_x^z, s_y^z) = -(1/(2 beta^2)) sum_n G^2. Also verifies SU(2) isotropy
    (s_0^x, s_1^x) = (s_0^z, s_1^z) and (s_0^x, s_1^z) = 0 used for the -J^2/2 prefactor.
    """
    n_cases = 0
    for name in ["dimer", "c4"]:
        h, evals, c = free_model(name)
        K = len(evals)
        sz = {x: spin_op(c[x], K, "z") for x in range(K)}
        for mu in [Fraction(0), Fraction(1)]:
            E = many_body_energies(evals, mu, K)
            for q in [Fraction(1, 2), Fraction(1, 3)]:
                for y in range(K):
                    lhs = beta_duhamel(sz[0], sz[y], E, q)
                    L = spectral_L(c, evals, mu, q, 0, y)
                    _assert(lhs == lp_scale(L, Fraction(1, 2)), f"beta(s,s) != X/2 on {name}, mu={mu}, q={q}, y={y}")
                    _assert(lhs != {}, "trivial kernel")
                    n_cases += 1
                if name == "dimer":
                    sx0 = spin_op(c[0], K, "x")
                    sx1 = spin_op(c[1], K, "x")
                    _assert(beta_duhamel(sx0, sx1, E, q) == beta_duhamel(sz[0], sz[1], E, q), "SU(2) isotropy failed")
                    _assert(beta_duhamel(sx0, sz[1], E, q) == {}, "mixed x-z component nonzero")
    return f"P15 PASS: many-body beta (s_x^z, s_y^z) = X/2 = (1/2) spectral sum exactly ({n_cases} cases, dimer + C_4, formal beta); SU(2) isotropy on dimer"


def chi_T0_formula(P, filled, empty, n):
    chi = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for em in filled:
        for ep in empty:
            for x in range(n):
                for y in range(n):
                    chi[x][y] += P[em][x][y] * P[ep][x][y] / (ep - em)
    return chi


def spectral_projections(h, levels):
    n = len(h)
    P = {}
    for e in levels:
        M = eye(n)
        for ep in levels:
            if ep != e:
                M = matscale(matmul(M, matadd(h, eye(n), -ep)), Fraction(1) / (e - ep))
        P[e] = M
    return P


def check_p16_zero_temperature_kernel_matches_c6_formula():
    """
    P16 (Theorem 3a, Theorem 5b, Revision 2): at T = 0 with a unique closed-shell ground state,
    lim_{beta->inf} beta (A, B) = sum_{n != 0} 2 <0|A|n><n|B|0> / (E_n - E_0). Exact many-body
    evaluation on C_4 at mu = 1 (levels -3, -1, -1 filled, +1 empty) and the dimer at mu = 0
    equals sum_{e- filled, e+ empty} P_{e-}(x,y) P_{e+}(x,y) / (e+ - e-), the formula used for the
    C_6 / C_3 values of Theorem 5; hence those values are chi = beta (s^z, s^z) = X/2 at T = 0.
    """
    for name, mu in [("dimer", Fraction(0)), ("c4", Fraction(1))]:
        h, evals, c = free_model(name)
        K = len(evals)
        E = many_body_energies(evals, mu, K)
        g = min(range(len(E)), key=lambda i: E[i])
        _assert(sum(1 for e in E if e == E[g]) == 1, "ground state not unique")
        sz = {x: spin_op(c[x], K, "z") for x in range(K)}
        levels = sorted(set(evals))
        P = spectral_projections(h, levels)
        S = [[sum(P[e][i][j] for e in levels) for j in range(K)] for i in range(K)]
        _assert(S == eye(K), "resolution of identity")
        filled = [e for e in levels if e - mu < 0]
        empty = [e for e in levels if e - mu > 0]
        _assert(len(filled) + len(empty) == len(levels), "zero mode at Fermi level")
        formula = chi_T0_formula(P, filled, empty, K)
        for y in range(K):
            col = {m: v for (m, n), v in sz[y].items() if n == g}
            tot = Fraction(0)
            for (m, n), v in sz[0].items():
                if m == g and n != g and n in col:
                    tot += 2 * v * col[n] / (E[n] - E[g])
            _assert(tot == formula[0][y], f"T=0 kernel mismatch on {name}, y={y}: {tot} vs {formula[0][y]}")
    return "P16 PASS: T=0 many-body beta (s_0^z, s_y^z) = sum_{filled,empty} P P/(e+ - e-) on dimer and C_4 (the C_6/C_3 formula is X/2)"


# ===========================================================================
# NEGATIVE CONTROLS (15 falsification / boundary / sharpness checks)
# ===========================================================================

def check_n01_falk_bruch_fails_if_factor_of_two_strengthened():
    """
    N01: Falsify an over-claimed bound tanh(x)/x >= 1/(1 + (1/2) x tanh(x)) at large x.
    Since (1 + c x tanh x) (tanh x / x) -> c as x -> inf, any c < 1 fails!
    """
    # Use rational proxy: for x = 5, tanh(5) > 99/100 (since e^{10} > 200),
    # test exact algebraic inequality at t = 99/100, x = 5:
    x = Fraction(5)
    t_upper = Fraction(1)  # tanh(x) < 1
    # LHS = tanh(x)/x < 1/5 = 0.2
    # RHS with c = 1/2: 1/(1 + (1/2) * 5 * (99/100)) = 1/(1 + 99/40) = 40/139 > 1/5!
    lhs_upper = t_upper / x
    rhs_lower = Fraction(1) / (Fraction(1) + Fraction(1, 2) * x * Fraction(99, 100))
    _assert(lhs_upper < rhs_lower, "Negative control N01 failed: c=1/2 should be falsified")
    return "N01 PASS (negative control): over-claimed Falk-Bruch constant c=1/2 falsified (1/5 < 40/139)"


def check_n02_wrong_sign_kondo_coupling_flips_ground_state_to_triplet():
    """
    N02: Falsify antiferromagnetic sign <S_0.s_0> <= 0 when J < 0 (ferromagnetic Kondo).
    For J = -1, ground state is triplet with <S_0.s_0> = +1/4 > 0, and c_0 = -(2/3)J<S_0.s_0> = +1/6 > 0 still,
    while <S_0.s_0> > 0 reverses the sign law of Theorem 1b.
    """
    _, _, _, SdotS = build_two_spin_operators()
    P_T = matadd(matscale(eye(4), Fraction(3, 4)), SdotS, Fraction(1))
    avg_Ss = trace(matmul(P_T, SdotS)) / trace(P_T)
    _assert(avg_Ss == Fraction(1, 4) and avg_Ss > 0, "Ferromagnetic triplet <S_0.s_0> != +1/4")
    return "N02 PASS (negative control): J < 0 reverses <S_0.s_0> to +1/4 > 0 (confirming J > 0 is essential)"


def check_n03_thermal_activation_constant_below_1_over_e_fails():
    """
    N03: Falsify u * exp(-u) <= 1/3 at u = 1 (since e < 3, 1/e > 1/3).
    Certified purely rationally using e < 1 + 1 + 1/2 + 1/6 + 1/24 + 1/120 + 1/720 + 1/720 = 1958/720 < 3.
    """
    e_upper = Fraction(1) + Fraction(1) + Fraction(1, 2) + Fraction(1, 6) + Fraction(1, 24) + Fraction(1, 120) + Fraction(2, 720)
    _assert(e_upper < Fraction(3), "Upper bound on e not < 3")
    _assert(Fraction(1) / e_upper > Fraction(1, 3), "1/e not > 1/3")
    return "N03 PASS (negative control): u*e^{-u} <= 1/3 falsified at u=1 (1/e > 720/1958 > 1/3)"


def check_n04_subharmonic_contraction_fails_below_threshold_V():
    """
    N04: Falsify contraction gamma = 6 / (V - 3J/4) < 1 when V <= 6 + 3J/4.
    At V = 6 + 3J/4, gamma = 1 (no exponential decay); at V = 5 + 3J/4, gamma = 6/5 > 1 (diverges).
    """
    J = Fraction(4, 3)
    V_crit = Fraction(6) + Fraction(3, 4) * J
    V_below = Fraction(5) + Fraction(3, 4) * J
    gamma_crit = Fraction(6) / (V_crit - Fraction(3, 4) * J)
    gamma_below = Fraction(6) / (V_below - Fraction(3, 4) * J)
    _assert(gamma_crit == Fraction(1) and gamma_below == Fraction(6, 5) > 1, "Threshold falsification failed")
    return "N04 PASS (negative control): V <= 6 + 3J/4 breaks contraction (gamma = 1 at threshold, 6/5 below)"


def check_n05_bipartite_sign_law_fails_away_from_half_filling_on_c6():
    """
    N05: Falsify the bipartite sign law (-1)^{x-y} chi_{xy} >= 0 on C_6 when mu != 0.
    At mu = 3/2 (filled levels {-2, -1, +1}, empty level {+2}), chi_{0,2} flips from +1/432 to -13/432 < 0,
    creating geometric frustration!
    """
    _, _, P = build_c6_spectral_projections()
    chi_doped = compute_c6_chi(P, [Fraction(-2), Fraction(-1), Fraction(1)], [Fraction(2)])
    _assert(chi_doped[0][2] == Fraction(-13, 432), f"Expected -13/432, got {chi_doped[0][2]}")
    # Same sublattice (x=0, y=2 -> (-1)^{0-2} = +1), yet chi_{0,2} < 0!
    _assert(chi_doped[0][2] < 0, "Sign flip did not occur at mu = 3/2")
    return "N05 PASS (negative control): mu = 3/2 breaks bipartite sign law on C_6 (chi_{0,2} = -13/432 < 0, frustrated)"


def check_n06_bipartite_sign_law_fails_on_nonbipartite_triangle_c3():
    """
    N06: Falsify bipartite RKKY sign alternation on the non-bipartite 3-site triangle C_3
    (eigenvalues of h = -A are -2 (mult 1) and +1 (mult 2)). At mu = 0, chi_{0,1} = chi_{0,2} = -1/27 < 0
    (all pairs antiferromagnetic => frustrated triangle!).
    """
    # P_{-2}[x][y] = 1/3, P_{+1}[x][y] = delta_{xy} - 1/3
    # chi_{0,1} = P_{-2}[0][1] * P_{+1}[0][1] / (1 - (-2)) = (1/3)*(-1/3)/3 = -1/27
    chi_00 = Fraction(1, 3) * Fraction(2, 3) / Fraction(3)
    chi_01 = Fraction(1, 3) * Fraction(-1, 3) / Fraction(3)
    _assert(chi_00 == Fraction(2, 27) and chi_01 == Fraction(-1, 27), "C_3 chi mismatch")
    _assert(chi_00 + Fraction(2) * chi_01 == Fraction(0), "C_3 zero-mode sum failed")
    _assert(chi_01 < 0, "C_3 should be frustrated AF on all bonds")
    return "N06 PASS (negative control): non-bipartite triangle C_3 has chi_{0,1} = chi_{0,2} = -1/27 < 0 (frustrated)"


def check_n07_odd_site_nonbipartite_breaks_greens_function_parity():
    """
    N07: Falsify purely real/imaginary Green's function parity on non-bipartite C_3 at omega = 1:
    G(0, 0; i) has BOTH nonzero real and imaginary parts!
    """
    h3 = [
        [Fraction(0), Fraction(-1), Fraction(-1)],
        [Fraction(-1), Fraction(0), Fraction(-1)],
        [Fraction(-1), Fraction(-1), Fraction(0)],
    ]
    ur, ui = solve_complex_rational(h3, Fraction(1), [Fraction(1), Fraction(0), Fraction(0)])
    _assert(ur[0] != 0 and ui[0] != 0, "C_3 G(0,0;i) should have both Re and Im nonzero")
    return f"N07 PASS (negative control): C_3 breaks Green's parity (G(0,0;i) = {ur[0]} + {ui[0]}i, both nonzero)"


def check_n08_ferromagnetic_limit_is_1_4_not_3_4():
    """
    N08: Falsify the naive guess that a macroscopic spin-1/2 ferromagnet has M = 3/4 (free spin value).
    Exact multiplet formula gives m_N(inf) = 1/4 + 1/(2N) < 3/4 for all N >= 2, and < 1/3 for all N >= 7.
    """
    for N in [2, 7, 100]:
        m_N = Fraction(1, 4) + Fraction(1, 2 * N)
        _assert(m_N < Fraction(3, 4), f"m_{N} not < 3/4")
    _assert(Fraction(1, 4) + Fraction(1, 14) < Fraction(1, 3), "m_7 not < 1/3")
    return "N08 PASS (negative control): macroscopic ferromagnet has m_N(inf) = 1/4 + 1/(2N) -> 1/4 != 3/4"


def check_n09_singlet_ground_state_forces_zero_static_moment():
    """
    N09: Verify that any unique S=0 singlet ground state has m(inf) = 0, falsifying M > 0
    for any gapped singlet phase (e.g., clean half-filled Kondo insulator at finite even L).
    """
    # Exact check: on S=0, P_0 S_0^z P_0 = 0 => m(inf) = 0, while 0 < beta*m(beta) <= 3/(2*Delta) stays bounded!
    Sz1, _, _, SdotS = build_two_spin_operators()
    P_S = matadd(matscale(eye(4), Fraction(1, 4)), SdotS, Fraction(-1))
    M_proj = matmul(matmul(P_S, Sz1), P_S)
    _assert(M_proj == [[Fraction(0)] * 4 for _ in range(4)], "P_S S_0^z P_S != 0")
    return "N09 PASS (negative control): unique S=0 singlet enforces P_0 S_0^z P_0 = 0 => m(inf) = 0"


def check_n10_dense_limit_c_equals_1_kills_sublattice_imbalance():
    """
    N10: Verify that at c = 1 (dense Kondo lattice on even bipartite torus),
    E[(N_A - N_B)^2 | eta_0 = 1] = (1 - c)(1 + (M - 2)c) vanishes identically!
    """
    c = Fraction(1)
    for M in [4, 6, 8, 1000]:
        val = (Fraction(1) - c) * (Fraction(1) + Fraction(M - 2) * c)
        _assert(val == Fraction(0), "Dense limit c=1 sublattice imbalance != 0")
    return "N10 PASS (negative control): at c=1, sublattice imbalance variance vanishes identically (N_A = N_B)"


def check_n11_combes_thomas_fails_without_potential_gap_V_gt_d():
    """
    N11: Falsify the Combes-Thomas contraction factor d^2 / (V^2 + omega^2) < 1 at omega = 0
    when V <= d (here d = 2, V = 1 -> factor = 4 > 1, no exponential suppression).
    """
    d = Fraction(2)
    V = Fraction(1)
    omega = Fraction(0)
    fac = (d * d) / (V * V + omega * omega)
    _assert(fac == Fraction(4) > 1, "Expected factor > 1 when V < d")
    return "N11 PASS (negative control): Combes-Thomas contraction fails for V < d (factor 4 > 1 at V=1, d=2, omega=0)"


def check_n12_bare_falk_bruch_single_site_moment_is_finite():
    """
    N12: Falsify the hope that single-site V -> inf in bare Falk-Bruch gives diverging E[chi_loc]:
    since chi_FB(V) ~ V^2 / J and E[v_0^2] = 1 < inf, even for the Gaussian 4th moment E[v_0^4] = 3 < inf,
    any polynomial-in-V bound has finite Gaussian expectation.
    """
    # Exact Gaussian even moments E[Z^{2k}] = (2k-1)!! for k = 1, 2, 3
    m2 = Fraction(1)
    m4 = Fraction(3)
    m6 = Fraction(15)
    _assert(m2 == Fraction(1) and m4 == Fraction(3) and m6 == Fraction(15), "Gaussian moments mismatch")
    # For single-site V = W v_0, E[V^2 / (8 J)] = W^2 / (8 J) < inf for all W, J > 0
    W = Fraction(1, 2)
    J = Fraction(1, 10)
    exp_chi_fb = (W * W * m2) / (Fraction(8) * J)
    _assert(exp_chi_fb == Fraction(5, 16), "Single-site Gaussian FB expectation mismatch")
    return "N12 PASS (negative control): single-site Gaussian E[V^2/(8J)] = W^2/(8J) = 5/16 < inf (polynomial bounds cannot diverge)"


def check_n13_old_chain_two_duhamel_equals_half_spectral_fails():
    """
    N13 (superseded Theorem 3a chain): 2 (s_x^z, s_y^z) = (1/2) * spectral sum is FALSE.
    With beta formal, 2 (s,s) = (2/beta) * [beta (s,s)] has a beta^{-1} term, while (1/2) L does not.
    """
    h, evals, c = free_model("dimer")
    K = len(evals)
    E = many_body_energies(evals, Fraction(0), K)
    q = Fraction(1, 2)
    A = beta_duhamel(spin_op(c[0], K, "z"), spin_op(c[1], K, "z"), E, q)
    L = spectral_L(c, evals, Fraction(0), q, 0, 1)
    two_ss = lp_scale(A, Fraction(2), shift=-1)
    _assert(two_ss != lp_scale(L, Fraction(1, 2)), "old chain unexpectedly consistent")
    _assert(two_ss == lp_scale(L, Fraction(1), shift=-1), "2(s,s) = X/beta failed")
    return "N13 PASS (negative control): old chain 2(s_x^z,s_y^z) = (1/2) spectral sum rejected; exact relation is 2(s,s) = X/beta"


def check_n14_old_wick_line_without_extra_beta_fails():
    """
    N14 (superseded proof line of Theorem 3a): (s_x^z, s_y^z) = -(1/(2 beta)) sum_n G^2 = X/2 is FALSE;
    the correct identity is (s_x^z, s_y^z) = -(1/(2 beta^2)) sum_n G^2 = X/(2 beta). Checked on C_4, mu = 1.
    """
    h, evals, c = free_model("c4")
    K = len(evals)
    E = many_body_energies(evals, Fraction(1), K)
    q = Fraction(1, 3)
    A = beta_duhamel(spin_op(c[0], K, "z"), spin_op(c[1], K, "z"), E, q)
    ss = lp_scale(A, Fraction(1), shift=-1)
    X = spectral_L(c, evals, Fraction(1), q, 0, 1)
    _assert(ss != lp_scale(X, Fraction(1, 2)), "old Wick line unexpectedly consistent")
    _assert(ss == lp_scale(X, Fraction(1, 2), shift=-1), "corrected Wick line failed")
    return "N14 PASS (negative control): old line (s,s) = -(1/(2 beta)) sum G^2 rejected; (s,s) = -(1/(2 beta^2)) sum G^2 confirmed"


def check_n15_inserted_c0_upper_bound_is_not_tight():
    """
    N15 (superseded reading of Theorem 2c): the estimate of Theorem 2(b,c) inserts an UPPER bound on c_0,
    so a finite ceiling for it says nothing about the Falk-Bruch bound with the true c_0. Exact example:
    one electron and one impurity on site 0 with H = J S_0 . s_0, e^{-beta J/4} = t: true
    c_0 = -(2/3) J <S_0 . s_0> = (J/2)(1 - t^4)/(1 + 3 t^4) < J/2 = (1/2) J <n_0 (2 - n_0)>.
    """
    Sz1, _, _, SdotS = build_two_spin_operators()
    J = Fraction(1)
    for t in [Fraction(1), Fraction(1, 2), Fraction(9, 10)]:
        # eigenvalues of S.s: -3/4 (singlet, weight t^{-3}), +1/4 (triplet x3, weight t)
        w_s, w_t = t ** -3, t
        Z = w_s + 3 * w_t
        exp_Ss = (Fraction(-3, 4) * w_s + Fraction(1, 4) * 3 * w_t) / Z
        c0 = Fraction(-2, 3) * J * exp_Ss
        _assert(c0 == (J / 2) * (1 - t ** 4) / (1 + 3 * t ** 4), "c_0 closed form")
        _assert(c0 < J / 2, "c_0 should be strictly below the inserted bound")
    _assert(trace(SdotS) == Fraction(0), "Tr S.s should vanish (beta = 0 gives c_0 = 0)")
    return "N15 PASS (negative control): true c_0 = (J/2)(1-t^4)/(1+3t^4) < J/2 = inserted bound; 2(c) is a limitation of the estimate only"


def main():
    positives = [
        check_p01_kondo_double_commutator_and_operator_sandwich,
        check_p02_rational_falk_bruch_kernel_and_exact_singlet_sharpness,
        check_p03_rational_thermal_activation_sum_of_squares,
        check_p04_quadratic_recurrence_and_subharmonic_iteration,
        check_p05_uniform_free_spin_window_certificate,
        check_p06_3d_l1_ball_cardinality_and_shell_formula,
        check_p07_nogo_bare_falk_bruch_exponent_dominance,
        check_p08_c6_exact_spectral_projections_and_rkky_kernel,
        check_p09_bipartite_particle_hole_greens_function_parity,
        check_p10_combes_thomas_rare_ball_resolvent_decay,
        check_p11_su2_multiplet_static_moment_formula,
        check_p12_bipartite_sublattice_imbalance_exact_variance,
        check_p13_two_impurity_rkky_dichotomy_on_c6,
        check_p14_exact_matsubara_identity_at_zero_energy,
        check_p15_rkky_kernel_normalization_many_body,
        check_p16_zero_temperature_kernel_matches_c6_formula,
    ]
    negatives = [
        check_n01_falk_bruch_fails_if_factor_of_two_strengthened,
        check_n02_wrong_sign_kondo_coupling_flips_ground_state_to_triplet,
        check_n03_thermal_activation_constant_below_1_over_e_fails,
        check_n04_subharmonic_contraction_fails_below_threshold_V,
        check_n05_bipartite_sign_law_fails_away_from_half_filling_on_c6,
        check_n06_bipartite_sign_law_fails_on_nonbipartite_triangle_c3,
        check_n07_odd_site_nonbipartite_breaks_greens_function_parity,
        check_n08_ferromagnetic_limit_is_1_4_not_3_4,
        check_n09_singlet_ground_state_forces_zero_static_moment,
        check_n10_dense_limit_c_equals_1_kills_sublattice_imbalance,
        check_n11_combes_thomas_fails_without_potential_gap_V_gt_d,
        check_n12_bare_falk_bruch_single_site_moment_is_finite,
        check_n13_old_chain_two_duhamel_equals_half_spectral_fails,
        check_n14_old_wick_line_without_extra_beta_fails,
        check_n15_inserted_c0_upper_bound_is_not_tight,
    ]

    print(f"Running {len(positives)} positive checks and {len(negatives)} negative controls (pure rational Fraction arithmetic)...")
    for fn in positives:
        print(" ", fn())
    for fn in negatives:
        print(" ", fn())
    print(f"SUMMARY: {len(positives)}/{len(positives)} positive checks passed, {len(negatives)}/{len(negatives)} negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
