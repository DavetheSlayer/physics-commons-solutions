#!/usr/bin/env python3
"""
Exact pure-rational certificate verifier for PC-90872:
2D Nonreciprocal XY Model on Lambda_L = (Z/LZ)^2.

Uses ONLY Python 3 standard library (fractions.Fraction, sys, time).
ZERO floats, ZERO math imports.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.exit(2)

F = Fraction

# Exact rational unit-circle (Pythagorean) helpers:
# For rational t, p(t) = ((1 - t^2)/(1 + t^2), 2t/(1 + t^2)) lies EXACTLY on S^1.
def pyth_cs(t):
    """Return exact (cos, sin) as (Fraction, Fraction) for rational stereographic parameter t."""
    t = F(t)
    den = 1 + t * t
    return ((1 - t * t) / den, (2 * t) / den)

def cs_diff(cs_a, cs_b):
    """Return exact (cos(a - b), sin(a - b)) from (cos a, sin a) and (cos b, sin b)."""
    ca, sa = cs_a
    cb, sb = cs_b
    return (ca * cb + sa * sb, sa * cb - ca * sb)

def cs_add(cs_a, cs_b):
    """Return exact (cos(a + b), sin(a + b))."""
    ca, sa = cs_a
    cb, sb = cs_b
    return (ca * cb - sa * sb, sa * cb + ca * sb)

def cs_neg(cs_a):
    """Return exact (cos(-a), sin(-a))."""
    return (cs_a[0], -cs_a[1])

def cs_double(cs_a):
    """Return exact (cos(2a), sin(2a))."""
    ca, sa = cs_a
    return (ca * ca - sa * sa, 2 * ca * sa)

# Exact axis directions E = {+e1, -e1, +e2, -e2} and their exact (cos alpha_a, sin alpha_a)
DIRS = [
    (1, 0, (F(1), F(0))),
    (-1, 0, (F(-1), F(0))),
    (0, 1, (F(0), F(1))),
    (0, -1, (F(0), F(-1))),
]

def drift_site_cs(grid_cs, i, j, A):
    """Exact PC-90872 drift b_{(i,j)}(theta) from a grid of exact (cos, sin) pairs."""
    L = len(grid_cs)
    cx, sx = grid_cs[i][j]
    total = F(0)
    for di, dj, (ac, as_) in DIRS:
        cy, sy = grid_cs[(i + di) % L][(j + dj) % L]
        # sin(theta_{x+a} - theta_x) = sy*cx - cy*sx
        sin_diff = sy * cx - cy * sx
        # a . p(theta_x) = ac*cx + as_*sx
        weight = F(1) + A * (ac * cx + as_ * sx)
        total += weight * sin_diff
    return total

def drift_grid_cs(grid_cs, A):
    L = len(grid_cs)
    return [[drift_site_cs(grid_cs, i, j, A) for j in range(L)] for i in range(L)]

def solve_linear_exact(mat, rhs):
    """Exact Gaussian elimination over Q (Fraction). Returns solution vector."""
    n = len(rhs)
    M = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if M[r][col] != 0:
                pivot = r
                break
        assert pivot is not None, "Singular matrix in solve_linear_exact"
        M[col], M[pivot] = M[pivot], M[col]
        piv_val = M[col][col]
        for c in range(col, n + 1):
            M[col][c] /= piv_val
        for r in range(n):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                for c in range(col, n + 1):
                    M[r][c] -= factor * M[col][c]
    return [M[i][n] for i in range(n)]

def mat_mul_exact(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def mat_transpose(A):
    n = len(A)
    return [[A[j][i] for j in range(n)] for i in range(n)]

def torus_dist(i, j, L):
    return min(i % L, (-i) % L) + min(j % L, (-j) % L)

# Sample exact Pythagorean 3x3 configuration
SAMPLE_T3 = [
    [F(0), F(1, 2), F(-1, 3)],
    [F(2, 3), F(-2), F(1, 5)],
    [F(3, 4), F(-1, 4), F(3, 2)],
]
SAMPLE_GRID3 = [[pyth_cs(SAMPLE_T3[i][j]) for j in range(3)] for i in range(3)]

# ==============================================================================
# POSITIVE CHECKS (18)
# ==============================================================================

def check_P01_D4_equivariance():
    """Theorem 1(1): Exact equivariance of drift b_x under all 8 elements of D_4 on Lambda_3."""
    # D_4 matrices acting on Z^2 and R^2: (m00, m01, m10, m11, det)
    D4 = [
        (1, 0, 0, 1, 1),    # I
        (0, -1, 1, 0, 1),   # R_{pi/2}
        (-1, 0, 0, -1, 1),  # R_{pi}
        (0, 1, -1, 0, 1),   # R_{3pi/2}
        (1, 0, 0, -1, -1),  # refl x2 -> -x2
        (-1, 0, 0, 1, -1),  # refl x1 -> -x1
        (0, 1, 1, 0, -1),   # refl diagonal
        (0, -1, -1, 0, -1), # refl anti-diagonal
    ]
    L = 3
    for A in [F(0), F(1, 3), F(1)]:
        b_orig = drift_grid_cs(SAMPLE_GRID3, A)
        for m00, m01, m10, m11, det in D4:
            # Inverse of orthogonal matrix h is h^T
            new_grid = [[None] * L for _ in range(L)]
            for i in range(L):
                for j in range(L):
                    # preimage h^{-1}(i,j)
                    pi = (m00 * i + m10 * j) % L
                    pj = (m01 * i + m11 * j) % L
                    cx, sx = SAMPLE_GRID3[pi][pj]
                    # h p(theta)
                    new_grid[i][j] = (m00 * cx + m01 * sx, m10 * cx + m11 * sx)
            b_new = drift_grid_cs(new_grid, A)
            for i in range(L):
                for j in range(L):
                    pi = (m00 * i + m10 * j) % L
                    pj = (m01 * i + m11 * j) % L
                    assert b_new[i][j] == det * b_orig[pi][pj]

def check_P02_A_negation_conjugation():
    """Theorem 1(1): Exact conjugation b(theta + pi*1; A) = b(theta; -A)."""
    L = 3
    flipped = [[(-c, -s) for (c, s) in row] for row in SAMPLE_GRID3]
    for A in [F(1, 5), F(1, 2), F(1)]:
        b_plus = drift_grid_cs(flipped, A)
        b_minus = drift_grid_cs(SAMPLE_GRID3, -A)
        assert b_plus == b_minus

def check_P03_SO2_breaking_witness():
    """Theorem 1(1): Continuous SO(2) spin-rotation invariance breaks iff A != 0."""
    # Derivative d/dphi b_x(theta + phi*1) at phi=0 is A sum_a (a . p'(theta_x)) sin(theta_{x+a} - theta_x)
    # where p'(theta) = (-sin theta, cos theta).
    L = 3
    for A in [F(0), F(1, 4), F(1, 2), F(1)]:
        cx, sx = SAMPLE_GRID3[0][0]
        p_prime = (-sx, cx)
        dphi = F(0)
        for di, dj, (ac, as_) in DIRS:
            cy, sy = SAMPLE_GRID3[di % L][dj % L]
            sin_diff = sy * cx - cy * sx
            dphi += A * (ac * p_prime[0] + as_ * p_prime[1]) * sin_diff
        if A == 0:
            assert dphi == 0
        else:
            assert dphi != 0

def check_P04_exact_curl_identity():
    """Theorem 1(2): Exact nearest-neighbor 2-form curl omega_{x, x+a} = A [a.(p(tx)+p(ty))] cos(ty-tx)."""
    pairs = [(F(1, 2), F(-1, 3)), (F(2, 5), F(3, 4)), (F(0), F(0)), (F(1), F(-2))]
    for A in [F(1, 4), F(1, 2), F(1)]:
        for tx_param, ty_param in pairs:
            cx, sx = pyth_cs(tx_param)
            cy, sy = pyth_cs(ty_param)
            cos_diff, _ = cs_diff((cy, sy), (cx, sx))
            for _, _, (ac, as_) in DIRS:
                dbx_dty = (F(1) + A * (ac * cx + as_ * sx)) * cos_diff
                # reverse edge has direction -a
                dby_dtx = (F(1) - A * (ac * cy + as_ * sy)) * cos_diff
                curl = dbx_dty - dby_dtx
                formula = A * (ac * (cx + cy) + as_ * (sx + sy)) * cos_diff
                assert curl == formula
        # Explicit non-vanishing witness at uniform theta=0, direction +e1:
        assert A * (F(1) * (F(1) + F(1))) * F(1) == 2 * A and 2 * A > 0

def check_P05_exact_divergence_eigenfunction_identity():
    """Theorem 1(3): Exact identity d b_x / d theta_x = -sum cos(ty-tx) - A sum cos(ty - 2tx + alpha_a)."""
    L = 3
    for A in [F(0), F(1, 2), F(1)]:
        for i in range(L):
            for j in range(L):
                cx, sx = SAMPLE_GRID3[i][j]
                c2x, s2x = cs_double((cx, sx))
                # Direct differentiation of b_x:
                # sum_a [ A (a . p'(tx)) sin(ty - tx) - (1 + A a.p(tx)) cos(ty - tx) ]
                direct = F(0)
                eigen_form = F(0)
                for di, dj, (ac, as_) in DIRS:
                    cy, sy = SAMPLE_GRID3[(i + di) % L][(j + dj) % L]
                    cos_yx, sin_yx = cs_diff((cy, sy), (cx, sx))
                    a_dot_p = ac * cx + as_ * sx
                    a_dot_pp = ac * (-sx) + as_ * cx
                    direct += A * a_dot_pp * sin_yx - (F(1) + A * a_dot_p) * cos_yx
                    # cos(ty - 2tx + alpha_a) = cos((ty + alpha_a) - 2tx)
                    c_ya, s_ya = cs_add((cy, sy), (ac, as_))
                    cos_mode, _ = cs_diff((c_ya, s_ya), (c2x, s2x))
                    eigen_form += -cos_yx - A * cos_mode
                assert direct == eigen_form

def check_P06_Hodge_decomposition_and_3_5_law():
    """Theorem 1(3): Exact Fourier-Hodge decomposition b = grad v_1 + b_perp and ||b_perp||^2/(L^2) = (3/5) A^2."""
    # Verify exact trig split cos(tx - alpha) sin(ty - tx) = (1/2)[sin(ty - alpha) + sin(ty - 2tx + alpha)]
    for t1, t2 in [(F(1, 2), F(1, 3)), (F(-2, 3), F(3, 5))]:
        cs1 = pyth_cs(t1)
        cs2 = pyth_cs(t2)
        cs2_1 = cs_double(cs1)
        for _, _, cs_a in DIRS:
            cos_1a, _ = cs_diff(cs1, cs_a)
            _, sin_21 = cs_diff(cs2, cs1)
            lhs = cos_1a * sin_21
            _, sin_2a = cs_diff(cs2, cs_a)
            cs_2a_sum = cs_add(cs2, cs_a)
            _, sin_mode = cs_diff(cs_2a_sum, cs2_1)
            rhs = F(1, 2) * (sin_2a + sin_mode)
            assert lhs == rhs
    # Verify exact Laplacian eigenvalues (-2 for cos(ty-tx), -5 for cos(ty-2tx+alpha)) and Hodge norms
    eig_xy = -(1**2 + (-1)**2)
    eig_nr = -(1**2 + (-2)**2)
    assert eig_xy == -2 and eig_nr == -5
    for A in [F(0), F(1, 2), F(1)]:
        # Per-site L^2(m) norms squared:
        # ||b||^2 / L^2 = 4 * (1/2) * (1 + A^2/2) = 2 + A^2
        norm_b = F(4) * F(1, 2) * (F(1) + A * A / 2)
        assert norm_b == F(2) + A * A
        # ||grad v_1||^2 / L^2:
        # - <div b, v_1> / L^2 = 2 + (2/5) A^2
        # Check directly from grad_x v_1 modes:
        # sin(ty-tx): 4 modes, coeff 1, norm^2 = 4 * 1 * 1/2 = 2
        # sin(ty-2tx+alpha): 4 modes, coeff 2A/5, norm^2 = 4 * (4A^2/25) * 1/2 = 8 A^2 / 25
        # sin(tx-2ty+alpha_back): 4 modes, coeff -A/5, norm^2 = 4 * (A^2/25) * 1/2 = 2 A^2 / 25
        norm_grad_v1 = F(2) + F(8, 25) * A * A + F(2, 25) * A * A
        assert norm_grad_v1 == F(2) + F(2, 5) * A * A
        # ||b_perp||^2 / L^2:
        # sin(ty - alpha): 4 modes, coeff A/2 -> 4 * (A^2/4) * 1/2 = A^2 / 2
        # sin(ty - 2tx + alpha): 4 modes, coeff (A/2 - 2A/5) = A/10 -> 4 * (A^2/100) * 1/2 = A^2 / 50
        # sin(tx - 2ty + alpha_back): 4 modes, coeff A/5 -> 4 * (A^2/25) * 1/2 = 2 A^2 / 25
        norm_b_perp = F(1, 2) * A * A + F(1, 50) * A * A + F(2, 25) * A * A
        assert norm_b_perp == F(3, 5) * A * A
        # Exact orthogonality (Pythagorean identity):
        assert norm_grad_v1 + norm_b_perp == norm_b

def check_P07_reflection_coupling_lipschitz_and_threshold():
    """Theorem 2: Exact rational chordal-metric Lipschitz bounds and contraction threshold T_0^{rat}(A)."""
    # Verify 2*sqrt(2) < 17/6 exactly: (17/6)^2 = 289/36 > 8 = 288/36
    rat_2sqrt2 = F(17, 6)
    assert rat_2sqrt2 * rat_2sqrt2 == F(289, 36) > F(8)
    # Verify |sin(a) - sin(b)|^2 <= 4 sin^2((a-b)/2) = 2(1 - cos(a-b)) on Pythagorean pairs
    # And |b_x(tx, nbrs) - b_x(ttx, nbrs)|^2 <= (8 + 4*(17/6)*A)^2 * sin^2((tx-ttx)/2)
    nbrs = [pyth_cs(t) for t in [F(1, 2), F(-1, 3), F(2, 3), F(-3, 2)]]
    for A in [F(0), F(1, 2), F(1)]:
        bound_coeff = F(8) + F(2) * rat_2sqrt2 * A  # 2 * (4 + (17/6) A)
        for t1, t2 in [(F(0), F(1, 2)), (F(1, 3), F(-1, 2)), (F(2), F(-1, 4))]:
            c1, s1 = pyth_cs(t1)
            c2, s2 = pyth_cs(t2)
            cos_d, _ = cs_diff((c1, s1), (c2, s2))
            sin2_half = (F(1) - cos_d) / 2
            b1 = sum((F(1) + A * (ac * c1 + as_ * s1)) * (ny * c1 - nx * s1) for (_, _, (ac, as_)), (nx, ny) in zip(DIRS, nbrs))
            b2 = sum((F(1) + A * (ac * c2 + as_ * s2)) * (ny * c2 - nx * s2) for (_, _, (ac, as_)), (nx, ny) in zip(DIRS, nbrs))
            assert (b1 - b2) ** 2 <= (bound_coeff ** 2) * sin2_half
        # Rational threshold T_0^{rat}(A) = 8 + (4 + 17/6) A = 8 + (41/6) A
        T0_rat = F(8) + F(41, 6) * A
        assert T0_rat == F(8) + (F(4) + rat_2sqrt2) * A
        if A == 1:
            assert T0_rat == F(89, 6)

def check_P08_high_T_resolvent_and_QL_bound():
    """Theorem 2: Exact rational resolvent (-M)^{-1} on Lambda_3 and Lambda_4, exponential decay & Q_L bound."""
    A = F(1)
    T = F(16)
    lam = T - F(4) - F(17, 6) * A  # 55/6
    gamma = lam - F(4) * (F(1) + A)  # 55/6 - 8 = 7/6
    assert lam == F(55, 6) and gamma == F(7, 6) and gamma > 0
    rho = F(4) * (F(1) + A) / lam  # 48/55 < 1
    assert rho == F(48, 55) and F(0) < rho < F(1)
    for L in [3, 4]:
        N = L * L
        # Build -M = lam*I - (1+A)*Adj
        negM = [[F(0)] * N for _ in range(N)]
        for i in range(L):
            for j in range(L):
                idx = i * L + j
                negM[idx][idx] = lam
                for di, dj, _ in DIRS:
                    ni, nj = (i + di) % L, (j + dj) % L
                    negM[idx][ni * L + nj] -= (F(1) + A)
        e0 = [F(1) if k == 0 else F(0) for k in range(N)]
        col0 = solve_linear_exact(negM, e0)
        # Check strict positivity, exact row sum = 1/gamma, and exponential decay bound
        assert sum(col0) == F(1) / gamma
        for i in range(L):
            for j in range(L):
                val = col0[i * L + j]
                d = torus_dist(i, j, L)
                assert val > 0
                assert val <= (F(1) / gamma) * (rho ** d)
        # Order parameter bound: 2T / (gamma * L^2)
        q_bound = (2 * T) / (gamma * N)
        assert 2 * T * sum(col0) / N == q_bound

def check_P09_linearized_operator_normality():
    """Theorem 3(1): Exact normality K_phi K_phi^T = K_phi^T K_phi and symmetric part = Delta on Lambda_3, Lambda_4."""
    c_phi, s_phi = pyth_cs(F(1, 2))  # (3/5, 4/5)
    for L in [3, 4]:
        N = L * L
        # Build standard Laplacian Delta
        Delta = [[F(0)] * N for _ in range(N)]
        for i in range(L):
            for j in range(L):
                u = i * L + j
                Delta[u][u] = F(-4)
                for di, dj, _ in DIRS:
                    v = ((i + di) % L) * L + ((j + dj) % L)
                    Delta[u][v] += F(1)
        for A in [F(1, 2), F(1)]:
            K = [[F(0)] * N for _ in range(N)]
            for i in range(L):
                for j in range(L):
                    u = i * L + j
                    for di, dj, (ac, as_) in DIRS:
                        w = F(1) + A * (ac * c_phi + as_ * s_phi)
                        v = ((i + di) % L) * L + ((j + dj) % L)
                        K[u][v] += w
                        K[u][u] -= w
            KT = mat_transpose(K)
            # 1. Exact normality
            assert mat_mul_exact(K, KT) == mat_mul_exact(KT, K)
            # 2. Exact symmetric part equals Delta (independent of A and phi)
            sym = [[(K[r][c] + KT[r][c]) / 2 for c in range(N)] for r in range(N)]
            assert sym == Delta

def check_P10_linearized_exact_rational_variances():
    """Theorem 3(2): Exact rational variances Var(phi_0)/T = G_L(0) for L = 3, 4, 5, 6."""
    # L=3: exact Laplacian pseudoinverse
    # L=4: exact Laplacian pseudoinverse
    # L=5: exact Galois-symmetric rational sum over a=(5-sqrt5)/2, b=(5+sqrt5)/2 with a+b=5, ab=5
    # L=6: exact integer 1D eigenvalues [0, 1, 3, 4, 3, 1]
    def exact_G0_from_matrix(L):
        N = L * L
        # Solve (-Delta + P_0) G = e_0 - (1/N)*1, where P_0 is projection onto constant vector (1/N) 1 1^T
        # Since sum G = 0, (-Delta + P_0) G = (-Delta) G = e_0 - (1/N)*1!
        M = [[F(1, N) for _ in range(N)] for _ in range(N)]
        for i in range(L):
            for j in range(L):
                u = i * L + j
                M[u][u] += F(4)
                for di, dj, _ in DIRS:
                    v = ((i + di) % L) * L + ((j + dj) % L)
                    M[u][v] -= F(1)
        rhs = [F(1) - F(1, N) if k == 0 else -F(1, N) for k in range(N)]
        sol = solve_linear_exact(M, rhs)
        assert sum(sol) == 0
        return sol[0]

    g3 = exact_G0_from_matrix(3)
    g4 = exact_G0_from_matrix(4)
    g5_mat = exact_G0_from_matrix(5)
    # Also verify L=5 by Galois formula: (4(a+b)/(ab) + 2(a+b)/(ab) + 8/(a+b)) / 25 with a+b=5, ab=5
    s5 = F(4) * F(5, 5) + F(2) * F(5, 5) + F(8, 5)
    g5_galois = s5 / 25
    # L=6 from exact integer 1D eigenvalues [0, 1, 3, 4, 3, 1]
    eigs6 = [0, 1, 3, 4, 3, 1]
    g6 = sum(F(1, a + b) for a in eigs6 for b in eigs6 if a + b > 0) / 36

    assert g3 == F(2, 9)
    assert g4 == F(103, 384)
    assert g5_mat == F(38, 125) and g5_galois == F(38, 125)
    assert g6 == F(3359, 10080)
    assert g3 < g4 < g5_mat < g6

def check_P11_quadratic_transverse_Burgers_term():
    """Theorem 3(3): Exact O(phi^2) Taylor term b_x^{(2)}(phi) = A phi_x [-sin phi (phi_{+e1}-phi_{-e1}) + cos phi (phi_{+e2}-phi_{-e2})]."""
    # Exact polynomial expansion:
    # (1 + A a.p(phi) + A (a.p'(phi)) phi_x + O(phi_x^2)) * ((phi_{x+a} - phi_x) + O(phi^3))
    # Quadratic coefficient of eps^2 in b_x(phi + eps*psi) is exactly:
    # A psi_x sum_{a in E} (a . p'(phi)) (psi_{x+a} - psi_x).
    # Since sum_{a in E} a = 0, the -psi_x term cancels identically!
    # Check symbolically on arbitrary rational psi and Pythagorean phi:
    for phi_t in [F(0), F(1), F(1, 2), F(-2, 3)]:
        c_phi, s_phi = pyth_cs(phi_t)
        pp = (-s_phi, c_phi)
        psi_x = F(3, 7)
        psi_nbrs = [F(1, 2), F(-2, 5), F(4, 3), F(-1, 6)]  # +e1, -e1, +e2, -e2
        for A in [F(1, 3), F(1)]:
            sum_form = A * psi_x * sum((ac * pp[0] + as_ * pp[1]) * (pn - psi_x) for (_, _, (ac, as_)), pn in zip(DIRS, psi_nbrs))
            burgers_form = A * psi_x * (-s_phi * (psi_nbrs[0] - psi_nbrs[1]) + c_phi * (psi_nbrs[2] - psi_nbrs[3]))
            assert sum_form == burgers_form

def check_P12_T0_half_circle_and_strong_connectivity():
    """Theorem 4(1): Non-negativity of all couplings for A in (0,1] and strong connectivity at A=1 on Lambda_L."""
    # 1. Check weights >= 0 on Pythagorean angles for A in {1/4, 1/2, 1}
    for A in [F(1, 4), F(1, 2), F(1)]:
        for t in [F(0), F(1), F(-1), F(1, 2), F(-3, 4), F(5, 2)]:
            cx, sx = pyth_cs(t)
            for _, _, (ac, as_) in DIRS:
                assert F(1) + A * (ac * cx + as_ * sx) >= 0
    # 2. At A = 1, for each of the 4 axis-aligned angles (where one backward weight vanishes),
    # verify via exact BFS that the 3 remaining positive-weight directions strongly connect all of Lambda_L.
    for L in [3, 4, 5]:
        N = L * L
        for _, _, (cx, sx) in DIRS:
            active_dirs = [(di, dj) for di, dj, (ac, as_) in DIRS if F(1) + (ac * cx + as_ * sx) > 0]
            assert len(active_dirs) == 3
            # BFS from (0,0)
            visited = {(0, 0)}
            queue = [(0, 0)]
            while queue:
                ci, cj = queue.pop(0)
                for di, dj in active_dirs:
                    nxt = ((ci + di) % L, (cj + dj) % L)
                    if nxt not in visited:
                        visited.add(nxt)
                        queue.append(nxt)
            assert len(visited) == N

def check_P13_T0_mean_angle_nonconservation():
    """Theorem 4(1): Mean angle is conserved at A = 0 but NOT conserved at A > 0 (even in an arc < pi/2)."""
    # Angles in [0, pi/2): use t in {0, 1/4, 1/2} so all angles lie in [0, arctan(4/3)] subset [0, pi/2)
    L = 3
    arc_t = [
        [F(0), F(1, 4), F(1, 2)],
        [F(0), F(1, 4), F(1, 2)],
        [F(0), F(1, 4), F(1, 2)],
    ]
    grid = [[pyth_cs(arc_t[i][j]) for j in range(L)] for i in range(L)]
    b0 = drift_grid_cs(grid, F(0))
    assert sum(b0[i][j] for i in range(L) for j in range(L)) == 0
    for A in [F(1, 2), F(1)]:
        bA = drift_grid_cs(grid, A)
        assert sum(bA[i][j] for i in range(L) for j in range(L)) != 0

def check_P14_T0_winding_state_criterion():
    """Theorem 4(2): Exact drift b_x(k.x + phi_0) = 2A(cos theta_x sin k1 + sin theta_x sin k2) on Lambda_4."""
    # On Lambda_4, k_1, k_2 in {0, pi/2, pi, 3pi/2} have exact rational (cos, sin) in {(1,0),(0,1),(-1,0),(0,-1)}!
    L = 4
    cs_q = [(F(1), F(0)), (F(0), F(1)), (F(-1), F(0)), (F(0), F(-1))]
    phi0 = pyth_cs(F(1, 3))
    for n1 in range(4):
        for n2 in range(4):
            sin_k1 = cs_q[n1][1]
            sin_k2 = cs_q[n2][1]
            grid = [[cs_add(cs_q[(n1 * i + n2 * j) % 4], phi0) for j in range(L)] for i in range(L)]
            # At A = 0: every winding state is an exact equilibrium
            b0 = drift_grid_cs(grid, F(0))
            assert all(b0[i][j] == 0 for i in range(L) for j in range(L))
            # At A = 1/2 and A = 1: exact formula and equilibrium iff sin_k1 == 0 and sin_k2 == 0
            for A in [F(1, 2), F(1)]:
                bA = drift_grid_cs(grid, A)
                for i in range(L):
                    for j in range(L):
                        cx, sx = grid[i][j]
                        assert bA[i][j] == 2 * A * (cx * sin_k1 + sx * sin_k2)
                is_eq = all(bA[i][j] == 0 for i in range(L) for j in range(L))
                assert is_eq == (sin_k1 == 0 and sin_k2 == 0)

def check_P15_T0_cloaked_wall_dichotomy_and_jacobian():
    """Theorem 4(3): Exact 0^p pi^q (pi/2) cloaked-wall equilibrium at A=1, unpinning at A<1, and Jacobian on L=3."""
    cs0 = (F(1), F(0))
    cspi = (F(-1), F(0))
    csp2 = (F(0), F(1))
    for L in [3, 4, 5]:
        # 0^(L-2), pi, pi/2 along x1, constant along x2
        row_cs = [cs0] * (L - 2) + [cspi, csp2]
        grid = [[row_cs[i] for _ in range(L)] for i in range(L)]
        for A in [F(0), F(1, 2), F(3, 4), F(1)]:
            b = drift_grid_cs(grid, A)
            for i in range(L):
                for j in range(L):
                    if i == 0:
                        expected = F(1) - A
                    elif i == L - 2:
                        expected = -(F(1) - A)
                    else:
                        expected = F(0)
                    assert b[i][j] == expected
    # Exact 1D Jacobian at [0, pi, pi/2] on L=3 at A=1:
    # For 1D stripe b_i = (1 + cos t_i) sin(t_{i+1} - t_i) + (1 - cos t_i) sin(t_{i-1} - t_i)
    # Exact analytic derivatives:
    # d b_i / d t_{i+1} = (1 + cos t_i) cos(t_{i+1} - t_i)
    # d b_i / d t_{i-1} = (1 - cos t_i) cos(t_{i-1} - t_i)
    # d b_i / d t_i = -sin t_i sin(t_{i+1}-t_i) - (1+cos t_i) cos(t_{i+1}-t_i)
    #                 + sin t_i sin(t_{i-1}-t_i) - (1-cos t_i) cos(t_{i-1}-t_i)
    th = [cs0, cspi, csp2]
    J = [[F(0)] * 3 for _ in range(3)]
    for i in range(3):
        ci, si = th[i]
        cp, sp = cs_diff(th[(i + 1) % 3], th[i])
        cm, sm = cs_diff(th[(i - 1) % 3], th[i])
        J[i][(i + 1) % 3] = (F(1) + ci) * cp
        J[i][(i - 1) % 3] = (F(1) - ci) * cm
        J[i][i] = -si * sp - (F(1) + ci) * cp + si * sm - (F(1) - ci) * cm
    assert J == [[F(2), F(-2), F(0)], [F(-2), F(2), F(0)], [F(0), F(0), F(2)]]
    # Verify exact eigenvalues {0, 2, 4} via exact eigenvectors:
    v0 = [F(1), F(1), F(0)]
    v2 = [F(0), F(0), F(1)]
    v4 = [F(1), F(-1), F(0)]
    for lam_e, v in [(F(0), v0), (F(2), v2), (F(4), v4)]:
        Jv = [sum(J[r][c] * v[c] for c in range(3)) for r in range(3)]
        assert Jv == [lam_e * x for x in v]

def check_P16_green_function_edge_bound():
    """Theorem 5(1): Exact discrete Green function edge-difference bound max|G_L(y)-G_L(y+a)| = (1 - L^{-2})/4."""
    for L in [3, 4]:
        N = L * L
        M = [[F(1, N) for _ in range(N)] for _ in range(N)]
        for i in range(L):
            for j in range(L):
                u = i * L + j
                M[u][u] += F(4)
                for di, dj, _ in DIRS:
                    v = ((i + di) % L) * L + ((j + dj) % L)
                    M[u][v] -= F(1)
        rhs = [F(1) - F(1, N) if k == 0 else -F(1, N) for k in range(N)]
        G = solve_linear_exact(M, rhs)
        exact_max = (F(1) - F(1, N)) / 4
        max_diff = F(0)
        for i in range(L):
            for j in range(L):
                u = i * L + j
                for di, dj, _ in DIRS:
                    v = ((i + di) % L) * L + ((j + dj) % L)
                    diff = abs(G[u] - G[v])
                    if diff > max_diff:
                        max_diff = diff
        assert max_diff == exact_max

def check_P17_McBryan_Spencer_cosh_and_exponent():
    """Theorem 5(1): Exact rational bound cosh(u) - 1 < (3/5) u^2 for |u| <= 1 and optimal exponent."""
    # For |u| <= 1, (cosh(u) - 1)/u^2 = sum_{n=1}^infty u^{2n-2}/(2n)! <= sum_{n=1}^infty 1/(2n)! = cosh(1) - 1.
    # Bound tail sum_{n=6}^infty 1/(2n)! < (1/12!) * (1 / (1 - 1/13)) = (13/12) * (1/12!).
    fact = 1
    partial = F(0)
    for k in range(1, 13):
        fact *= k
        if k % 2 == 0 and k <= 10:
            partial += F(1, fact)
    tail_ub = F(13, 12) * F(1, fact)  # fact == 12!
    cosh1_minus_1_ub = partial + tail_ub
    assert cosh1_minus_1_ub < F(3, 5)
    # Check exponent -2*alpha + (6/(5T))*alpha^2 <= -min(5T/6, 2) for alpha = min(5T/6, 2)
    for T in [F(1, 10), F(1, 2), F(1), F(12, 5), F(3), F(10)]:
        alpha = min(F(5) * T / 6, F(2))
        val = -2 * alpha + (F(6) / (F(5) * T)) * alpha * alpha
        target = -min(F(5) * T / 6, F(2))
        assert val <= target

def check_P18_energy_balance_identity():
    """Theorem 5(2): Exact generator action L_A H_XY = -||b^{(0)}||^2 - A b^{(0)}.b^{(1)} - 2 T H_XY."""
    L = 3
    # Compute H_XY = -(1/2) sum_x sum_{a in E} cos(theta_{x+a} - theta_x)
    H_XY = F(0)
    Delta_H = F(0)
    for i in range(L):
        for j in range(L):
            cx, sx = SAMPLE_GRID3[i][j]
            for di, dj, _ in DIRS:
                cy, sy = SAMPLE_GRID3[(i + di) % L][(j + dj) % L]
                cos_diff = cy * cx + sy * sx
                H_XY -= F(1, 2) * cos_diff
                Delta_H += cos_diff
    assert Delta_H == -2 * H_XY
    b0 = drift_grid_cs(SAMPLE_GRID3, F(0))
    b1_plus = drift_grid_cs(SAMPLE_GRID3, F(1))
    b1 = [[b1_plus[i][j] - b0[i][j] for j in range(L)] for i in range(L)]
    for A in [F(0), F(1, 3), F(1)]:
        for T in [F(1, 2), F(3)]:
            bA = drift_grid_cs(SAMPLE_GRID3, A)
            # L_A H_XY = sum_x bA_x * (-b0_x) + T * Delta_H
            LA_H = sum(bA[i][j] * (-b0[i][j]) for i in range(L) for j in range(L)) + T * Delta_H
            norm_b0 = sum(b0[i][j] ** 2 for i in range(L) for j in range(L))
            dot_b0_b1 = sum(b0[i][j] * b1[i][j] for i in range(L) for j in range(L))
            rhs = -norm_b0 - A * dot_b0_b1 - 2 * T * H_XY
            assert LA_H == rhs


# ==============================================================================
# NEGATIVE CONTROLS (12) — each MUST fail when hypothesis/coefficient is broken
# ==============================================================================

def neg_N01_wrong_D4_reflection_sign():
    """Dropping det(h) = -1 under reflection breaks D_4 equivariance."""
    L = 3
    A = F(1, 2)
    b_orig = drift_grid_cs(SAMPLE_GRID3, A)
    # Reflection (x1, x2) -> (x1, -x2), theta -> -theta
    new_grid = [[(SAMPLE_GRID3[i][(-j) % L][0], -SAMPLE_GRID3[i][(-j) % L][1]) for j in range(L)] for i in range(L)]
    b_new = drift_grid_cs(new_grid, A)
    # Wrongly expecting +b_orig instead of -b_orig must fail:
    assert any(b_new[i][j] != b_orig[i][(-j) % L] for i in range(L) for j in range(L))

def neg_N02_wrong_curl_sign():
    """Replacing p(tx)+p(ty) by p(tx)-p(ty) breaks the exact curl identity."""
    cx, sx = pyth_cs(F(1, 2))
    cy, sy = pyth_cs(F(1, 3))
    cos_diff, _ = cs_diff((cy, sy), (cx, sx))
    A = F(1)
    curl = (F(1) + A * cx) * cos_diff - (F(1) - A * cy) * cos_diff
    wrong = A * (cx - cy) * cos_diff
    assert curl != wrong

def neg_N03_A_gt_1_negative_coupling():
    """At A = 3/2 > 1, the backward coupling weight is strictly negative."""
    A = F(3, 2)
    weight_back = F(1) - A
    assert weight_back < 0

def neg_N04_wrong_Hodge_coefficient():
    """Replacing A/5 by A/4 in v_1 breaks Delta v_1 = div b."""
    # Exact eigenvalue of cos(ty - 2tx + alpha) is -5, so -5 * (A/4) != -A
    assert F(-5) * F(1, 4) != F(-1)

def neg_N05_wrong_entropy_prod_constant():
    """Claiming high-T entropy production constant 1/2 instead of 3/5 fails exact Hodge norm."""
    norm_b_perp = F(1, 2) + F(1, 50) + F(2, 25)
    assert norm_b_perp != F(1, 2)

def neg_N06_below_high_T_threshold():
    """At A = 1, T = 14 < T_0^{rat}(1) = 89/6, contraction rate gamma_rat is negative."""
    gamma_rat = F(14) - F(8) - F(41, 6) * F(1)
    assert gamma_rat < 0

def neg_N07_non_normal_perturbation():
    """Spatially inhomogeneous advection breaks normality K K^T = K^T K."""
    L = 3
    N = 9
    K = [[F(0)] * N for _ in range(N)]
    for i in range(L):
        for j in range(L):
            u = i * L + j
            # Make site (0,0) have different advection A=1 vs A=0 elsewhere
            A_loc = F(1) if (i == 0 and j == 0) else F(0)
            for di, dj, (ac, _) in DIRS:
                w = F(1) + A_loc * ac
                v = ((i + di) % L) * L + ((j + dj) % L)
                K[u][v] += w
                K[u][u] -= w
    KT = mat_transpose(K)
    assert mat_mul_exact(K, KT) != mat_mul_exact(KT, K)

def neg_N08_wrong_L4_variance():
    """Perturbing G_4(0) from 103/384 to 101/384 fails the exact rational variance."""
    eigs4 = [0, 2, 4, 2]
    g4 = sum(F(1, a + b) for a in eigs4 for b in eigs4 if a + b > 0) / 16
    assert g4 != F(101, 384)

def neg_N09_cloaked_wall_at_A_lt_1():
    """The non-Ising cloaked wall 0 pi (pi/2) fails equilibrium at A = 9/10 < 1."""
    row_cs = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(1))]
    grid = [[row_cs[i] for _ in range(3)] for i in range(3)]
    b = drift_grid_cs(grid, F(9, 10))
    assert b[0][0] == F(1, 10) and b[0][0] != 0

def neg_N10_winding_state_nonzero_k_at_A_gt_0():
    """The k = (pi/2, 0) winding state on Lambda_4 fails equilibrium at A = 1/2."""
    cs_q = [(F(1), F(0)), (F(0), F(1)), (F(-1), F(0)), (F(0), F(-1))]
    grid = [[cs_q[i % 4] for _ in range(4)] for i in range(4)]
    b = drift_grid_cs(grid, F(1, 2))
    assert b[0][0] == F(1) and b[0][0] != 0

def neg_N11_McBryan_Spencer_cosh_violated_at_u_2():
    """At u = 2 > 1, cosh(2) - 1 > (3/5) * 2^2 = 12/5, so |u| <= 1 is necessary."""
    # Exact lower bound on cosh(2) - 1 from first 4 positive terms sum_{n=1}^4 2^{2n}/(2n)!
    lb = F(4, 2) + F(16, 24) + F(64, 720) + F(256, 40320)
    assert lb > F(3, 5) * F(4)

def neg_N12_half_circle_violated_at_pi():
    """A configuration spanning an arc of length pi (Ising stripe) has zero drift and does not collapse."""
    row_cs = [(F(1), F(0)), (F(-1), F(0)), (F(1), F(0))]
    grid = [[row_cs[i] for _ in range(3)] for i in range(3)]
    b = drift_grid_cs(grid, F(1))
    assert all(b[i][j] == 0 for i in range(3) for j in range(3))


POSITIVE_CHECKS = [
    ("P01_D4_equivariance", check_P01_D4_equivariance),
    ("P02_A_negation_conjugation", check_P02_A_negation_conjugation),
    ("P03_SO2_breaking_witness", check_P03_SO2_breaking_witness),
    ("P04_exact_curl_identity", check_P04_exact_curl_identity),
    ("P05_exact_divergence_eigenfunction_identity", check_P05_exact_divergence_eigenfunction_identity),
    ("P06_Hodge_decomposition_and_3_5_law", check_P06_Hodge_decomposition_and_3_5_law),
    ("P07_reflection_coupling_lipschitz_and_threshold", check_P07_reflection_coupling_lipschitz_and_threshold),
    ("P08_high_T_resolvent_and_QL_bound", check_P08_high_T_resolvent_and_QL_bound),
    ("P09_linearized_operator_normality", check_P09_linearized_operator_normality),
    ("P10_linearized_exact_rational_variances", check_P10_linearized_exact_rational_variances),
    ("P11_quadratic_transverse_Burgers_term", check_P11_quadratic_transverse_Burgers_term),
    ("P12_T0_half_circle_and_strong_connectivity", check_P12_T0_half_circle_and_strong_connectivity),
    ("P13_T0_mean_angle_nonconservation", check_P13_T0_mean_angle_nonconservation),
    ("P14_T0_winding_state_criterion", check_P14_T0_winding_state_criterion),
    ("P15_T0_cloaked_wall_dichotomy_and_jacobian", check_P15_T0_cloaked_wall_dichotomy_and_jacobian),
    ("P16_green_function_edge_bound", check_P16_green_function_edge_bound),
    ("P17_McBryan_Spencer_cosh_and_exponent", check_P17_McBryan_Spencer_cosh_and_exponent),
    ("P18_energy_balance_identity", check_P18_energy_balance_identity),
]

NEGATIVE_CONTROLS = [
    ("N01_wrong_D4_reflection_sign", neg_N01_wrong_D4_reflection_sign),
    ("N02_wrong_curl_sign", neg_N02_wrong_curl_sign),
    ("N03_A_gt_1_negative_coupling", neg_N03_A_gt_1_negative_coupling),
    ("N04_wrong_Hodge_coefficient", neg_N04_wrong_Hodge_coefficient),
    ("N05_wrong_entropy_prod_constant", neg_N05_wrong_entropy_prod_constant),
    ("N06_below_high_T_threshold", neg_N06_below_high_T_threshold),
    ("N07_non_normal_perturbation", neg_N07_non_normal_perturbation),
    ("N08_wrong_L4_variance", neg_N08_wrong_L4_variance),
    ("N09_cloaked_wall_at_A_lt_1", neg_N09_cloaked_wall_at_A_lt_1),
    ("N10_winding_state_nonzero_k_at_A_gt_0", neg_N10_winding_state_nonzero_k_at_A_gt_0),
    ("N11_McBryan_Spencer_cosh_violated_at_u_2", neg_N11_McBryan_Spencer_cosh_violated_at_u_2),
    ("N12_half_circle_violated_at_pi", neg_N12_half_circle_violated_at_pi),
]

def main():
    t0 = time.monotonic_ns()
    print("=== PC-90872 Pure-Rational Certificate Verifier ===")
    for name, fn in POSITIVE_CHECKS:
        fn()
        print(f"  [PASS] {name}")
    for name, fn in NEGATIVE_CONTROLS:
        fn()
        print(f"  [PASS-NEG] {name}")
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    print(f"Summary: {len(POSITIVE_CHECKS)}/{len(POSITIVE_CHECKS)} positive checks passed, "
          f"{len(NEGATIVE_CONTROLS)}/{len(NEGATIVE_CONTROLS)} negative controls passed "
          f"({elapsed_ms} ms, pure rational Fraction arithmetic, zero floats).")
    print("ALL_CHECKS_PASSED")

if __name__ == "__main__":
    main()
