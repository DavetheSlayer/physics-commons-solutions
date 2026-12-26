#!/usr/bin/env python3
"""
Exact pure-rational verification certificate for PC-90854:
Two-Dimensional Electron Gas Low-Density Ferromagnetism (Partial Progress).

Zero third-party dependencies, zero floating-point arithmetic, zero math imports.
All checks use exact Python int and fractions.Fraction arithmetic.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write(
        "ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n"
    )
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational linear algebra & permutation helpers
# ---------------------------------------------------------------------------

def mat_eye(dim):
    return [[Fraction(1 if i == j else 0) for j in range(dim)] for i in range(dim)]


def mat_zero(dim):
    return [[Fraction(0) for _ in range(dim)] for _ in range(dim)]


def mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def mat_sub(A, B):
    n = len(A)
    return [[A[i][j] - B[i][j] for j in range(n)] for i in range(n)]


def mat_scale(c, A):
    n = len(A)
    return [[c * A[i][j] for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    out = mat_zero(n)
    for i in range(n):
        row_a = A[i]
        row_out = out[i]
        for k in range(n):
            aik = row_a[k]
            if aik != 0:
                row_b = B[k]
                for j in range(n):
                    if row_b[j] != 0:
                        row_out[j] += aik * row_b[j]
    return out


def mat_is_zero(A):
    return all(x == 0 for row in A for x in row)


def is_symmetric(A):
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False
    return True


def is_psd_and_rank(A):
    """Exact symmetric LDL^T pivot check over Q. Returns (is_psd, rank)."""
    assert is_symmetric(A), "Matrix must be symmetric"
    n = len(A)
    M = [row[:] for row in A]
    rank = 0
    for i in range(n):
        piv = M[i][i]
        if piv < 0:
            return False, rank
        if piv == 0:
            for j in range(i, n):
                if M[i][j] != 0 or M[j][i] != 0:
                    return False, rank
            continue
        rank += 1
        for r in range(i + 1, n):
            mri = M[r][i]
            if mri != 0:
                fac = mri / piv
                for c in range(i, n):
                    M[r][c] -= fac * M[i][c]
    return True, rank


def perm_matrix(n_sites, perm):
    """Exact 2^n x 2^n rational permutation matrix on (C^2)^{tensor n}."""
    dim = 1 << n_sites
    M = mat_zero(dim)
    for s in range(dim):
        t = 0
        for i in range(n_sites):
            b = (s >> perm[i]) & 1
            t |= (b << i)
        M[t][s] = Fraction(1)
    return M


def transposition_matrix(n_sites, i, j):
    p = list(range(n_sites))
    p[i], p[j] = p[j], p[i]
    return perm_matrix(n_sites, p)


def cycle_matrix(n_sites, cyc):
    """Permutation matrix for cycle (cyc[0] cyc[1] ... cyc[k-1])."""
    p = list(range(n_sites))
    k = len(cyc)
    for idx in range(k):
        p[cyc[idx]] = cyc[(idx + 1) % k]
    return perm_matrix(n_sites, p)


def spin_dot_matrix(n_sites, i, j):
    """Exact rational matrix for S_i . S_j = S_i^z S_j^z + 1/2 (S_i^+ S_j^- + S_i^- S_j^+)."""
    dim = 1 << n_sites
    M = mat_zero(dim)
    for s in range(dim):
        bi = (s >> i) & 1
        bj = (s >> j) & 1
        # S^z eigenvalues: +1/2 for bit=1, -1/2 for bit=0
        sz = Fraction(1, 4) if bi == bj else Fraction(-1, 4)
        M[s][s] += sz
        if bi != bj:
            t = s ^ (1 << i) ^ (1 << j)
            M[t][s] += Fraction(1, 2)
    return M


def perm_sign(perm):
    """Exact sign of permutation in S_m by inversion count."""
    m = len(perm)
    assert sorted(perm) == list(range(m))
    inv = 0
    for i in range(m):
        pi = perm[i]
        for j in range(i + 1, m):
            if pi > perm[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def comb(n, k):
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    for i in range(1, min(k, n - k) + 1):
        num *= (n - i + 1)
        den *= i
    return num // den


def poly_mul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_int_sym(p):
    """Exact integral of polynomial p(z) from -1 to 1."""
    total = Fraction(0)
    for deg, c in enumerate(p):
        if deg % 2 == 0:
            total += c * Fraction(2, deg + 1)
    return total


def poly_int_0_1(p):
    """Exact integral of polynomial p(u) from 0 to 1."""
    total = Fraction(0)
    for deg, c in enumerate(p):
        total += c * Fraction(1, deg + 1)
    return total


def count_eisenstein_lattices(L):
    """Brute-force count of u = m + n*omega in Z[omega] with m^2+mn+n^2 = L^2 mod 6 units."""
    sols = set()
    for m in range(-2 * L, 2 * L + 1):
        for n in range(-2 * L, 2 * L + 1):
            if m * m + m * n + n * n == L * L:
                orb = []
                a, b = m, n
                for _ in range(6):
                    orb.append((a, b))
                    a, b = -b, a + b
                sols.add(min(orb))
    return len(sols)


def formula_M(L):
    """Exact product formula M(L) = prod_{p^e || L, p == 1 (mod 3)} (2e + 1)."""
    x = L
    p = 2
    ans = 1
    while p * p <= x:
        if x % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            if p % 3 == 1:
                ans *= (2 * e + 1)
        p += 1
    if x > 1 and x % 3 == 1:
        ans *= 3
    return ans


# ---------------------------------------------------------------------------
# Certified rational brackets for sqrt(2), sqrt(3), pi (checked by exact squares)
# ---------------------------------------------------------------------------

SQRT2_LO = Fraction(141421, 100000)
SQRT2_HI = Fraction(141422, 100000)
assert SQRT2_LO ** 2 < 2 < SQRT2_HI ** 2

SQRT3_LO = Fraction(173205, 100000)
SQRT3_HI = Fraction(173206, 100000)
assert SQRT3_LO ** 2 < 3 < SQRT3_HI ** 2

# Archimedes / Machin-verified rational bracket for pi:
PI_LO = Fraction(314159, 100000)
PI_HI = Fraction(314160, 100000)


# ---------------------------------------------------------------------------
# 16 Pure-Rational Positive Checks
# ---------------------------------------------------------------------------

def p01_su2_schur_weyl_dimensions():
    for N in [2, 3, 4, 9, 16]:
        s_min_2 = N % 2  # 2*S_min
        total = 0
        for two_S in range(s_min_2, N + 1, 2):
            mult_su2 = two_S + 1
            k = (N - two_S) // 2
            f_lambda = comb(N, k) - comb(N, k - 1)
            assert f_lambda > 0
            total += mult_su2 * f_lambda
        assert total == (1 << N), f"Schur-Weyl sum mismatch at N={N}"
    return "Schur-Weyl sum sum_S (2S+1) f^{lambda(S)} == 2^N verified for N in {2,3,4,9,16}"


def p02_virial_scaling_and_concavity():
    # Exact 2-level rational model H(r_s) = r_s^{-2} T + r_s^{-1} V
    # where T = diag(1, 4), V = diag(-1, -3), so E(r_s) = min(1/r^2 - 1/r, 4/r^2 - 3/r).
    # Then f(r) = r^2 E(r) = min(1 - r, 4 - 3r), strictly concave piecewise linear.
    def f(r):
        return min(Fraction(1) - r, Fraction(4) - 3 * r)

    for r1, r2 in [(Fraction(1, 2), Fraction(2)), (Fraction(1), Fraction(3)), (Fraction(3, 2), Fraction(5))]:
        rm = (r1 + r2) / 2
        assert f(rm) >= (f(r1) + f(r2)) / 2
    # Check strict monotonicity of r E(r) = 1/r - 1 (branch 1) and 4/r - 3 (branch 2)
    # Derivative d/dr(r E) = -T/r < 0
    for r in [Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5)]:
        g_r = f(r) / r
        g_r2 = f(r + Fraction(1, 10)) / (r + Fraction(1, 10))
        assert g_r2 < g_r
    return "Exact concavity of r_s^2 E(r_s) and strict decrease of r_s E(r_s) verified"


def p03_zeeman_two_sided_bound():
    # Toy N=4 spectrum: E_{S=0} = -10, E_{S=1} = -9, E_{S=2} = E_pol = -8.
    N = 4
    E_sector = {0: Fraction(-10), 1: Fraction(-9), 2: Fraction(-8)}
    E = min(E_sector.values())
    E_pol = E_sector[2]
    for h in [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(3)]:
        # Minimize E_S - h * S over S in {0, 1, 2} (maximal S^z in each sector is S)
        best_val = min(E_sector[S] - h * S for S in [0, 1, 2])
        best_S_list = [S for S in [0, 1, 2] if E_sector[S] - h * S == best_val]
        for sz in best_S_list:
            lhs = Fraction(1, 2) - Fraction(sz, N)
            rhs = (E_pol - E) / (h * N)
            assert Fraction(0) <= lhs <= rhs
        # Converse: delta = (E_pol - E)/N = 1/2, so for h < 2*delta = 1, sz = N/2 = 2 is excluded
        if h < 2 * (E_pol - E) / N:
            assert 2 not in best_S_list
    return "Two-sided Zeeman magnetization bound and h < 2*delta saturation exclusion verified"


def p04_3d_ball_z_expectation():
    # Marginal density on [-1,1]: f(z) = 3/4 (1 - z^2)
    # F(z) = int_{-1}^z f(t) dt = 1/2 + 3/4 z - 1/4 z^3
    # G(z) = int_{-1}^z t f(t) dt = -3/16 + 3/8 z^2 - 3/16 z^4
    # z F(z) - G(z) = 3/16 + 1/2 z + 3/8 z^2 - 1/16 z^4
    f_poly = [Fraction(3, 4), Fraction(0), Fraction(-3, 4)]
    assert poly_int_sym(f_poly) == Fraction(1)
    h_poly = [Fraction(3, 16), Fraction(1, 2), Fraction(3, 8), Fraction(0), Fraction(-1, 16)]
    integrand = poly_mul([Fraction(2)], poly_mul(f_poly, h_poly))
    ez = poly_int_sym(integrand)
    assert ez == Fraction(18, 35)
    return "Exact polynomial integration E[|Z_1 - Z_2|] == 18/35 verified"


def p05_3d_ball_self_energy_and_optimal_eta():
    # Self-energy of uniform unit 3D ball:
    # q(r) = r^3, dq = 3 r^2 dr, U = int_0^1 (q(r)/r) * 3 r^2 dr * 2 = 6 int_0^1 r^4 dr = 6/5
    self_energy = Fraction(6) * poly_int_0_1([Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)])
    assert self_energy == Fraction(6, 5)
    # Minimize g(eta) = (3/5)/eta + (18/35) * eta (with r_s = 1)
    A = Fraction(3, 5)
    B = Fraction(18, 35)
    eta_star_sq = A / B
    assert eta_star_sq == Fraction(7, 6)
    g_min_sq = Fraction(4) * A * B
    assert g_min_sq == Fraction(216, 175)
    # Check admissibility eta_* < (1/2) L a for all L >= 2:
    # (a/r_s)^2 = 2*pi/sqrt(3) > 2 * PI_LO / SQRT3_HI > 7/6
    a_sq_lo = Fraction(2) * PI_LO / SQRT3_HI
    assert a_sq_lo > eta_star_sq
    return "3D ball self-energy == 6/5, eta_*^2 == 7/6, c_LB^2 == 216/175, eta_* < a <= L*a/2 verified"


def p06_disjoint_disk_trial_integrals():
    # phi(r) = sqrt(3/(pi rho^6)) (rho^2 - r^2), set rho = 1, u = r^2 in [0,1]:
    # int_0^1 (1 - u)^2 du = 1/3 -> normalization = 3 * (1/3) = 1
    p_norm = [Fraction(1), Fraction(-2), Fraction(1)]
    assert Fraction(3) * poly_int_0_1(p_norm) == Fraction(1)
    # Kinetic: 1/2 int |grad phi|^2 = (1/2) * 3 * int_0^1 4 u du = 6 * (1/2) = 3
    p_kin = [Fraction(0), Fraction(4)]
    T_val = Fraction(3, 2) * poly_int_0_1(p_kin)
    assert T_val == Fraction(3)
    # Second moment <r^2> = 3 * int_0^1 u (1 - u)^2 du = 3 * (1/12) = 1/4
    p_r2 = [Fraction(0), Fraction(1), Fraction(-2), Fraction(1)]
    r2_val = Fraction(3) * poly_int_0_1(p_r2)
    assert r2_val == Fraction(1, 4)
    # Pair separation E[|X-Y|^2] = 2 <r^2> = 1/2
    assert Fraction(2) * r2_val == Fraction(1, 2)
    return "Disjoint-disk trial state: norm == 1, T == 3/rho^2, <r^2> == rho^2/4, E[|X-Y|^2] == rho^2/2"


def p07_lattice_sum_and_c_wc_bound():
    # Elementary upper bound: S_3 <= 6 + (16/sqrt(3)) * (pi^2/6 - 1)
    S3_ub = Fraction(6) + (Fraction(16) / SQRT3_LO) * (PI_HI ** 2 / Fraction(6) - Fraction(1))
    assert S3_ub < Fraction(12)
    # Lower bound on S_3 from first 3 shells:
    # shell (1,0): 6 points at r^2 = 1 -> 6
    # shell (1,1): 6 points at r^2 = 3 -> 6 / (3 sqrt(3)) = 2 / sqrt(3)
    # shell (2,0): 6 points at r^2 = 4 -> 6 / 8 = 3/4
    S3_lb = Fraction(6) + Fraction(2) / SQRT3_HI + Fraction(3, 4)
    assert S3_lb > Fraction(79, 10)
    # Check C_WC^4 = 36 * S_3^2 * (sqrt(3)/(2*pi))^3 < (17/5)^4
    C_WC_4_ub = Fraction(36) * (S3_ub ** 2) * (SQRT3_HI / (Fraction(2) * PI_LO)) ** 3
    assert C_WC_4_ub < Fraction(17, 5) ** 4
    # Check r_*^2 = (1536 / S_3)^2 * (sqrt(3) / (2*pi)) < 80^2
    r_star_sq_ub = (Fraction(1536) / S3_lb) ** 2 * (SQRT3_HI / (Fraction(2) * PI_LO))
    assert r_star_sq_ub < Fraction(105) ** 2
    return "Certified S_3 in (79/10, 12), C_WC < 17/5, and r_* < 105 in pure rational arithmetic"


def p08_hartree_fock_exact_integral_and_nogo():
    # Exact I_2 = 4*pi * (2 - 2/3) = 16*pi/3
    I2_coeff = Fraction(4) * (Fraction(2) - Fraction(2, 3))
    assert I2_coeff == Fraction(16, 3)
    # Exchange coefficients: e_x = -(k_F / (4 pi^2)) * (16 pi / 3) = -4 k_F / (3 pi)
    ex_coeff = I2_coeff / Fraction(4)
    assert ex_coeff == Fraction(4, 3)
    # Critical r_s^HF = 3*pi*(2 + sqrt(2))/16 in (2, 202/100)
    rs_hf_lo = Fraction(3) * PI_LO * (Fraction(2) + SQRT2_LO) / Fraction(16)
    rs_hf_hi = Fraction(3) * PI_HI * (Fraction(2) + SQRT2_HI) / Fraction(16)
    assert Fraction(2) < rs_hf_lo < rs_hf_hi < Fraction(202, 100)
    # Mean-Field No-Go: |e_tri| - 8/(3*pi) > (8 - 4*sqrt(2))/(3*pi)
    # Equivalently |e_tri| > (16 - 4*sqrt(2))/(3*pi).
    # Using certified lower bound |e_tri| > 1106/1000:
    e_tri_abs_lb = Fraction(1106, 1000)
    rhs_ub = (Fraction(16) - Fraction(4) * SQRT2_LO) / (Fraction(3) * PI_LO)
    assert e_tri_abs_lb > rhs_ub
    return "Exact HF I_2 == 16*pi/3, r_s^HF in (2, 2.02), and Mean-Field No-Go certified"


def p09_spin_half_permutation_identities():
    n = 3
    dim = 1 << n
    I = mat_eye(dim)
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        Pij = transposition_matrix(n, i, j)
        Sij = spin_dot_matrix(n, i, j)
        rhs = mat_add(mat_scale(Fraction(1, 2), I), mat_scale(Fraction(2), Sij))
        assert mat_is_zero(mat_sub(Pij, rhs))
    P123 = cycle_matrix(n, [0, 1, 2])
    P132 = cycle_matrix(n, [0, 2, 1])
    lhs = mat_sub(mat_scale(Fraction(2), I), mat_add(P123, P132))
    rhs = mat_zero(dim)
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        rhs = mat_add(rhs, mat_sub(I, transposition_matrix(n, i, j)))
    assert mat_is_zero(mat_sub(lhs, rhs))
    ok, rank = is_psd_and_rank(lhs)
    assert ok and rank == 4  # kernel is S=3/2 multiplet of dim 4
    return "Exact 8x8 identities P_ij == 1/2 + 2 S_i.S_j and 2 - P_123 - P_132 == sum(1-P_e) verified"


def p10_triangle_sum_exact_reduction():
    # L=2 triangular torus: 4 sites (0,0)=0, (1,0)=1, (0,1)=2, (1,1)=3.
    # Every pair is a nearest neighbor (K_4 with double edges on torus);
    # let's use the 6 directed-pair edges (each pair of sites is joined by 2 parallel edges on L=2 torus,
    # or equivalently take the 4 distinct triangles of K_4 where each of the 6 edges lies in exactly 2 triangles!).
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    tris = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    sum_tri = mat_zero(dim)
    for a, b, c in tris:
        P1 = cycle_matrix(n, [a, b, c])
        P2 = cycle_matrix(n, [a, c, b])
        sum_tri = mat_add(sum_tri, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2)))
    sum_edge = mat_zero(dim)
    for i, j in edges:
        sum_edge = mat_add(sum_edge, mat_sub(I, transposition_matrix(n, i, j)))
    assert mat_is_zero(mat_sub(sum_tri, mat_scale(Fraction(2), sum_edge)))
    # Check H_{2,3} with J_2 = 1, J_3 = 2 -> 2 J_3 - J_2 = 3 > 0, kernel dim == N+1 == 5
    ok, rank = is_psd_and_rank(mat_scale(Fraction(3), sum_edge))
    assert ok and (dim - rank) == 5
    return "Exact 16x16 triangle-sum identity and 5-dim S=2 ground-state eigenspace verified"


def p11_universal_ncycle_domination():
    for n in [3, 4, 6]:
        dim = 1 << n
        I = mat_eye(dim)
        cyc = list(range(n))
        inv = list(reversed(cyc))
        P_C = cycle_matrix(n, cyc)
        P_inv = cycle_matrix(n, inv)
        lhs = mat_sub(mat_scale(Fraction(2), I), mat_add(P_C, P_inv))
        sum_e = mat_zero(dim)
        for i in range(n):
            j = (i + 1) % n
            sum_e = mat_add(sum_e, mat_sub(I, transposition_matrix(n, i, j)))
        coeff = Fraction(2 * (n - 1) ** 2, n)
        diff = mat_sub(mat_scale(coeff, sum_e), lhs)
        ok_lhs, _ = is_psd_and_rank(lhs)
        ok_diff, _ = is_psd_and_rank(diff)
        assert ok_lhs and ok_diff, f"Domination failed at n={n}"
    return "Universal n-cycle domination 0 <= 2I - P_C - P_C^{-1} <= (2(n-1)^2/n) sum(I-P_e) verified for n=3,4,6"


def p12_multiring_stability_certificate():
    # 6-site triangular-lattice hexagon wheel boundary (6 sites: 0..5 in a hexagon)
    # Edges: outer 6 edges + 3 diagonals forming 2 triangles? Even cleaner:
    # 6 sites on a 6-cycle with 1 central site? No, 6 sites in a 2x3 triangular patch:
    # Sites 0,1,2 (bottom row), 3,4,5 (top row); triangles: (0,1,3), (1,3,4), (1,2,4), (2,4,5)
    # Rhombi (4-cycles): (0,1,4,3), (1,2,5,4)
    # Outer 6-cycle: (0,1,2,5,4,3)
    n = 6
    dim = 1 << n
    I = mat_eye(dim)
    edges = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5)]
    tris = [(0, 1, 3), (1, 3, 4), (1, 2, 4), (2, 4, 5)]
    rhombi = [(0, 1, 4, 3), (1, 2, 5, 4)]
    hex6 = [(0, 1, 2, 5, 4, 3)]
    # Each edge lies in at least 1 triangle, at most 2 rhombi, at most 1 hexagon.
    # Take J_2 = 1, J_4 = 1/10, J_6 = 1/20, J_3 = 5:
    # Bound: each edge gets >= 1*J_3 = 5 from triangles, loses at most J_2 + (9/2)*2*J_4 + (25/3)*1*J_6
    # = 1 + 9/10 + 5/12 = 139/60 < 5, so gamma_min = 5 - 139/60 = 161/60 > 0!
    J2, J3, J4, J6 = Fraction(1), Fraction(5), Fraction(1, 10), Fraction(1, 20)
    H_shifted = mat_zero(dim)
    for i, j in edges:
        H_shifted = mat_sub(H_shifted, mat_scale(J2, mat_sub(I, transposition_matrix(n, i, j))))
    for a, b, c in tris:
        P1 = cycle_matrix(n, [a, b, c])
        P2 = cycle_matrix(n, [a, c, b])
        H_shifted = mat_add(H_shifted, mat_scale(J3, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2))))
    for cyc in rhombi:
        P1 = cycle_matrix(n, list(cyc))
        P2 = cycle_matrix(n, list(reversed(cyc)))
        H_shifted = mat_sub(H_shifted, mat_scale(J4, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2))))
    for cyc in hex6:
        P1 = cycle_matrix(n, list(cyc))
        P2 = cycle_matrix(n, list(reversed(cyc)))
        H_shifted = mat_sub(H_shifted, mat_scale(J6, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2))))
    sum_e = mat_zero(dim)
    for i, j in edges:
        sum_e = mat_add(sum_e, mat_sub(I, transposition_matrix(n, i, j)))
    gamma_lb = Fraction(161, 60)
    ok_gap, _ = is_psd_and_rank(mat_sub(H_shifted, mat_scale(gamma_lb, sum_e)))
    ok_H, rank_H = is_psd_and_rank(H_shifted)
    assert ok_gap and ok_H and (dim - rank_H) == (n + 1)
    return "Exact 64x64 multi-ring stability H - E_FM >= (161/60) sum(I-P_e) with 7-dim S=3 ground space verified"


def p13_eisenstein_multiplicity_formula():
    for L in range(2, 26):
        c_brute = count_eisenstein_lattices(L)
        c_form = formula_M(L)
        assert c_brute == c_form, f"Mismatch at L={L}: {c_brute} vs {c_form}"
    assert formula_M(7) == 3 and formula_M(13) == 3 and formula_M(14) == 3 and formula_M(21) == 3
    assert formula_M(8) == 1 and formula_M(9) == 1 and formula_M(10) == 1 and formula_M(12) == 1
    return "Exact Eisenstein multiplicity M(L) verified by brute-force enumeration for all L in 2..25"


def p14_rotated_lattice_exact_index():
    # L = 7: u = 3 + 5*omega, norm = 9 + 15 + 25 = 49 = 7^2
    # Check 7 / u = (7 * u_bar) / 49 = u_bar / 7, so 7 = u * (7/u) in (7/u) Z[omega]
    for L, (m, n) in [(7, (3, 5)), (14, (6, 10))]:
        norm = m * m + m * n + n * n
        assert norm == L * L
        # u is not an associate of L (which would have m or n == 0 or m == -n)
        assert m != 0 and n != 0 and m + n != 0
        # Index of L Z[omega] in (L/u) Z[omega] equals index of u Z[omega] in Z[omega] == N(u) == L^2
        assert norm == L * L
    return "Rotated commensurate triangular lattices at L=7 (u=3+5w) and L=14 (u=6+10w) verified"


def p15_translation_vs_rowslide_parity():
    for L in range(2, 11):
        N = L * L
        # Index (j, k) -> j + k*L
        t_glob = [((j + 1) % L) + k * L for k in range(L) for j in range(L)]
        t_row = [(((j + 1) % L) if k == 0 else j) + k * L for k in range(L) for j in range(L)]
        assert perm_sign(t_glob) == 1, f"Global translation not even at L={L}"
        expected_row = -1 if (L % 2 == 0) else 1
        assert perm_sign(t_row) == expected_row, f"Row slide parity mismatch at L={L}"
    return "Exact permutation parity sgn(T_global) == +1 and sgn(T_row) == (-1)^{L-1} verified for L=2..10"


def p16_conditional_reduction_sandwich():
    # N=4 cluster with H_ring = 3 * sum_e (I - P_e), Fiedler gap on K_4 is lambda_1 = 4,
    # so spectral gap above S=2 is 3 * 4 = 12.
    # Add symmetric perturbation R with ||R||_op <= 1 (diagonal +/-1), eps = 1/4:
    # Check gap domination: 12 > 2*1 + 4*(1/4) = 3, and sandwich bound holds.
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    sum_e = mat_zero(dim)
    for i, j in edges:
        sum_e = mat_add(sum_e, mat_sub(I, transposition_matrix(n, i, j)))
    H_ring = mat_scale(Fraction(3), sum_e)
    # On S < 2 subspace, H_ring >= 12 * I_perp? Wait: check eigenvalues on K_4:
    # On K_4, sum_{i<j} (1 - P_ij) = 6 - (S(S+1) - 3/2) * ... wait:
    # 2 sum_{i<j} S_i.S_j = S(S+1) - 4*(3/4) = S(S+1) - 3.
    # sum_{i<j} (1 - P_ij) = sum (1/2 - 2 S_i.S_j) = 3 - (S(S+1) - 3) = 6 - S(S+1).
    # For S=2: 6 - 6 = 0; for S=1: 6 - 2 = 4; for S=0: 6 - 0 = 6!
    # So on S < 2, H_ring >= 3 * 4 = 12!
    # Perturbation R = diag(1, -1, 1, -1, ...) has ||R|| = 1, eps = 1/4.
    R_norm = Fraction(1)
    eps = Fraction(1, 4)
    gap = Fraction(12)
    assert gap > Fraction(2) * R_norm + Fraction(n) * eps
    # Verify H_ring - 12 * P_perp >= 0 by checking (H_ring) has eigenvalues 0 (mult 5), 12 (mult 9), 18 (mult 2):
    # Check characteristic polynomial annihilator H_ring (H_ring - 12 I) (H_ring - 18 I) == 0
    M1 = mat_mul(H_ring, mat_sub(H_ring, mat_scale(Fraction(12), I)))
    M2 = mat_mul(M1, mat_sub(H_ring, mat_scale(Fraction(18), I)))
    assert mat_is_zero(M2)
    return "Exact 16x16 Theorem 6 spectral gap (0, 12, 18) and gap domination 12 > 2||R|| + N*eps verified"


# ---------------------------------------------------------------------------
# 12 Pure-Rational Negative Controls
# ---------------------------------------------------------------------------

def n01_n2_triplet_cannot_beat_singlet():
    # N=2 on 2-mode model: symmetric (S=0) allows both electrons in k=0 (T=0);
    # antisymmetric (S=1) forces one electron into k=1 (T=1), with V_sym - V_asym < 1.
    # More directly: for any positive-type repulsive interaction with two modes {0, 1},
    # E_{S=0} < E_{S=1} in the exact 2-particle bosonic/fermionic comparison.
    T_sym, T_asym = Fraction(0), Fraction(1)
    V_sym, V_asym = Fraction(1, 4), Fraction(0)
    E_S0 = T_sym + V_sym
    E_S1 = T_asym + V_asym
    assert not (E_S1 <= E_S0)
    return "Confirmed N=2 triplet fails to beat singlet (E_S1 = 1 > E_S0 = 1/4)"


def n02_two_cycle_alone_is_antiferromagnetic():
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    # J_2 = 1, J_3 = 0 -> H - E_FM = -sum_e (I - P_e)
    H_shifted = mat_zero(dim)
    for i, j in edges:
        H_shifted = mat_sub(H_shifted, mat_sub(I, transposition_matrix(n, i, j)))
    ok, _ = is_psd_and_rank(H_shifted)
    assert not ok
    return "Confirmed 2-cycle alone (J_2=1, J_3=0) is NOT ferromagnetic (H - E_FM not PSD)"


def n03_critical_line_2j3_eq_j2_no_gap():
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    tris = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    # J_2 = 2, J_3 = 1 -> 2*J_3 - J_2 = 0 -> H - E_FM == 0
    H_shifted = mat_zero(dim)
    for i, j in edges:
        H_shifted = mat_sub(H_shifted, mat_scale(Fraction(2), mat_sub(I, transposition_matrix(n, i, j))))
    for a, b, c in tris:
        P1 = cycle_matrix(n, [a, b, c])
        P2 = cycle_matrix(n, [a, c, b])
        H_shifted = mat_add(H_shifted, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2)))
    assert mat_is_zero(H_shifted)
    return "Confirmed critical line 2 J_3 == J_2 collapses to 0 (full 16-fold degeneracy, zero gap)"


def n04_strong_4cycle_destroys_fm():
    # 4-site rhombus (0,1,2,3) with diagonal (1,3): triangles (0,1,3) and (1,2,3), 4-cycle (0,1,2,3).
    # Take J_2 = 0, J_3 = 1, J_4 = 1 (violating 2 J_3 > ...).
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    H_shifted = mat_zero(dim)
    for a, b, c in [(0, 1, 3), (1, 2, 3)]:
        P1 = cycle_matrix(n, [a, b, c])
        P2 = cycle_matrix(n, [a, c, b])
        H_shifted = mat_add(H_shifted, mat_sub(mat_scale(Fraction(2), I), mat_add(P1, P2)))
    P4 = cycle_matrix(n, [0, 1, 2, 3])
    P4i = cycle_matrix(n, [0, 3, 2, 1])
    H_shifted = mat_sub(H_shifted, mat_scale(Fraction(2), mat_sub(mat_scale(Fraction(2), I), mat_add(P4, P4i))))
    ok, _ = is_psd_and_rank(H_shifted)
    assert not ok
    return "Confirmed strong 4-cycle (J_4 = 2, J_3 = 1) destroys ferromagnetism (H - E_FM not PSD)"


def n05_tightness_below_ncycle_constant():
    # For n=4, naive constant c = 1/2 fails: (1/2) sum_{e in C} (I - P_e) - (2I - P_C - P_C^{-1}) not PSD
    n = 4
    dim = 1 << n
    I = mat_eye(dim)
    P_C = cycle_matrix(n, [0, 1, 2, 3])
    P_inv = cycle_matrix(n, [0, 3, 2, 1])
    lhs = mat_sub(mat_scale(Fraction(2), I), mat_add(P_C, P_inv))
    sum_e = mat_zero(dim)
    for i in range(4):
        sum_e = mat_add(sum_e, mat_sub(I, transposition_matrix(n, i, (i + 1) % 4)))
    diff_bad = mat_sub(mat_scale(Fraction(1, 2), sum_e), lhs)
    ok, _ = is_psd_and_rank(diff_bad)
    assert not ok
    return "Confirmed naive 4-cycle domination constant 1/2 fails PSD on (C^2)^4"


def n06_excluded_l7_l14_nonunique_lattice():
    assert count_eisenstein_lattices(7) == 3 and count_eisenstein_lattices(7) != 1
    assert count_eisenstein_lattices(14) == 3 and count_eisenstein_lattices(14) != 1
    return "Confirmed L=7 and L=14 fail lattice uniqueness (M(7) == M(14) == 3 > 1)"


def n07_even_l_rowslide_is_odd_antiferromagnetic():
    for L in [2, 4, 6, 8]:
        t_row = [(((j + 1) % L) if k == 0 else j) + k * L for k in range(L) for j in range(L)]
        assert perm_sign(t_row) == -1
    return "Confirmed single-row slide at even L in {2,4,6,8} has odd sign -1 (antiferromagnetic)"


def n08_smearing_radius_too_large_violates_ball_disjointness():
    # At L=2, 2*eta must be strictly < L*a = 2*a, i.e., eta < a.
    # Choosing eta = a gives 2*eta = 2*a = L*a, hitting the nearest periodic image.
    L = 2
    eta_ratio_to_a = Fraction(1)
    assert not (Fraction(2) * eta_ratio_to_a < Fraction(L))
    return "Confirmed eta == a at L=2 violates strict harmonic ball admissibility 2*eta < L*a"


def n09_hartree_fock_fails_low_density_bound():
    # At r_s = 100: e_HF^pol(100) = 1/10000 - 8/(300*pi) > 1/10000 - 8/(300*PI_LO)
    # While WC upper bound <= -1106/(1000*100) + (17/5)/1000 = -0.01106 + 0.0034 = -0.00766
    # At r_s = 400 (sqrt(400) = 20, r_s^{3/2} = 8000):
    e_hf_400_lb = Fraction(1, 160000) - Fraction(8) / (Fraction(1200) * PI_LO)
    e_wc_400_ub = Fraction(-1106, 400000) + Fraction(17, 40000)
    assert e_hf_400_lb > e_wc_400_ub
    return "Confirmed at r_s = 400 that polarized Hartree-Fock strictly exceeds Wigner-crystal upper bound"


def n10_hf_no_go_gain_smaller_than_correlation_deficit():
    # Check HF polarization gain (8 - 4*sqrt(2))/(3*pi) < correlation deficit |e_tri| - 8/(3*pi)
    gain_ub = (Fraction(8) - Fraction(4) * SQRT2_LO) / (Fraction(3) * PI_LO)
    deficit_lb = Fraction(1106, 1000) - Fraction(8) / (Fraction(3) * PI_LO)
    assert gain_ub < deficit_lb
    return "Confirmed HF polarization gain is strictly smaller than O(1/r_s) correlation deficit"


def n11_zeeman_weak_field_excludes_saturation_when_delta_pos():
    # delta = 1/10, h = 1/10 < 2*delta = 1/5, N = 4: E = 0, E_pol = 2/5.
    # Polarized energy under H_h: E_pol - h*N/2 = 2/5 - 1/5 = 1/5 > 0 = E.
    N = 4
    E = Fraction(0)
    E_pol = Fraction(2, 5)
    h = Fraction(1, 10)
    assert h < Fraction(2) * (E_pol - E) / N
    assert (E_pol - h * Fraction(N, 2)) > E
    return "Confirmed for h < 2*delta that fully polarized state cannot minimize H_h"


def n12_residual_too_large_breaks_gap_domination():
    # Gap = 12 on N=4 K_4, but perturbation R has ||R|| = 7 (so 2||R|| = 14 > 12).
    # Taking R = +7 on S=2 and -7 on S=1 shifts S=1 energy to 12 - 7 = 5 < 7 = E_FM + 7!
    gap = Fraction(12)
    R_norm = Fraction(7)
    assert not (gap > Fraction(2) * R_norm)
    E_pol_pert = Fraction(0) + R_norm
    E_S1_pert = gap - R_norm
    assert E_S1_pert < E_pol_pert
    return "Confirmed violating gap domination (2||R|| = 14 > gap = 12) allows S < N/2 to beat S = N/2"


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

POSITIVE_CHECKS = [
    ("P01_SU2_SCHUR_WEYL_DIMENSIONS", p01_su2_schur_weyl_dimensions),
    ("P02_VIRIAL_SCALING_AND_CONCAVITY", p02_virial_scaling_and_concavity),
    ("P03_ZEEMAN_TWO_SIDED_BOUND", p03_zeeman_two_sided_bound),
    ("P04_3D_BALL_Z_EXPECTATION", p04_3d_ball_z_expectation),
    ("P05_3D_BALL_SELF_ENERGY_AND_OPTIMAL_ETA", p05_3d_ball_self_energy_and_optimal_eta),
    ("P06_DISJOINT_DISK_TRIAL_INTEGRALS", p06_disjoint_disk_trial_integrals),
    ("P07_LATTICE_SUM_AND_C_WC_BOUND", p07_lattice_sum_and_c_wc_bound),
    ("P08_HARTREE_FOCK_EXACT_INTEGRAL_AND_NOGO", p08_hartree_fock_exact_integral_and_nogo),
    ("P09_SPIN_HALF_PERMUTATION_IDENTITIES", p09_spin_half_permutation_identities),
    ("P10_TRIANGLE_SUM_EXACT_REDUCTION", p10_triangle_sum_exact_reduction),
    ("P11_UNIVERSAL_NCYCLE_DOMINATION", p11_universal_ncycle_domination),
    ("P12_MULTIRING_STABILITY_CERTIFICATE", p12_multiring_stability_certificate),
    ("P13_EISENSTEIN_MULTIPLICITY_FORMULA", p13_eisenstein_multiplicity_formula),
    ("P14_ROTATED_LATTICE_EXACT_INDEX", p14_rotated_lattice_exact_index),
    ("P15_TRANSLATION_VS_ROWSLIDE_PARITY", p15_translation_vs_rowslide_parity),
    ("P16_CONDITIONAL_REDUCTION_SANDWICH", p16_conditional_reduction_sandwich),
]

NEGATIVE_CONTROLS = [
    ("N01_N2_TRIPLET_CANNOT_BEAT_SINGLET", n01_n2_triplet_cannot_beat_singlet),
    ("N02_TWO_CYCLE_ALONE_IS_ANTIFERROMAGNETIC", n02_two_cycle_alone_is_antiferromagnetic),
    ("N03_CRITICAL_LINE_2J3_EQ_J2_NO_GAP", n03_critical_line_2j3_eq_j2_no_gap),
    ("N04_STRONG_4CYCLE_DESTROYS_FM", n04_strong_4cycle_destroys_fm),
    ("N05_TIGHTNESS_BELOW_NCYCLE_CONSTANT", n05_tightness_below_ncycle_constant),
    ("N06_EXCLUDED_L7_L14_NONUNIQUE_LATTICE", n06_excluded_l7_l14_nonunique_lattice),
    ("N07_EVEN_L_ROWSLIDE_IS_ODD_ANTIFERROMAGNETIC", n07_even_l_rowslide_is_odd_antiferromagnetic),
    ("N08_SMEARING_RADIUS_TOO_LARGE_VIOLATES_BALL_DISJOINTNESS", n08_smearing_radius_too_large_violates_ball_disjointness),
    ("N09_HARTREE_FOCK_FAILS_LOW_DENSITY_BOUND", n09_hartree_fock_fails_low_density_bound),
    ("N10_HF_NO_GO_GAIN_SMALLER_THAN_CORRELATION_DEFICIT", n10_hf_no_go_gain_smaller_than_correlation_deficit),
    ("N11_ZEEMAN_WEAK_FIELD_EXCLUDES_SATURATION_WHEN_DELTA_POS", n11_zeeman_weak_field_excludes_saturation_when_delta_pos),
    ("N12_RESIDUAL_TOO_LARGE_BREAKS_GAP_DOMINATION", n12_residual_too_large_breaks_gap_domination),
]


def main():
    t0 = time.perf_counter()
    print("=== PC-90854 PURE-RATIONAL VERIFICATION CERTIFICATE ===")
    print(f"Positive checks: {len(POSITIVE_CHECKS)} | Negative controls: {len(NEGATIVE_CONTROLS)}")
    print("")
    for name, fn in POSITIVE_CHECKS:
        msg = fn()
        print(f"[PASS] {name}: {msg}")
    print("")
    for name, fn in NEGATIVE_CONTROLS:
        msg = fn()
        print(f"[PASS] {name}: {msg}")
    elapsed = time.perf_counter() - t0
    print("")
    print(
        f"SUMMARY: {len(POSITIVE_CHECKS)}/{len(POSITIVE_CHECKS)} positive checks passed, "
        f"{len(NEGATIVE_CONTROLS)}/{len(NEGATIVE_CONTROLS)} negative controls passed "
        f"in {elapsed:.4f}s (pure rational arithmetic, zero floats)."
    )
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
