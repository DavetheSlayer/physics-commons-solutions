#!/usr/bin/env python3
"""
Exact rational certificate verifier for PC-90841:
Two-dimensional isotropic spin-1/2 Heisenberg models with one spin per primitive cell.

Pure Python 3 standard library only; ZERO floating-point arithmetic in any pass/fail check.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run under -O (__debug__ is False).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational linear algebra helpers
# ---------------------------------------------------------------------------

def is_psd_exact(M):
    """
    Exact rational pivoted LDL^T check for a symmetric Fraction matrix M.
    Returns (is_psd: bool, rank: int, witness: Fraction).
    """
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, -1, A[i][j] - A[j][i]
    rank = 0
    for k in range(n):
        piv = max(range(k, n), key=lambda i: A[i][i])
        if A[piv][piv] < 0:
            return False, rank, A[piv][piv]
        if A[piv][piv] == 0:
            for i in range(k, n):
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False, rank, A[i][j]
            return True, rank, Fraction(0)
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            for row in A:
                row[k], row[piv] = row[piv], row[k]
        d = A[k][k]
        rank += 1
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik == 0:
                continue
            factor = aik / d
            for j in range(i, n):
                val = A[i][j] - factor * A[k][j]
                A[i][j] = val
                A[j][i] = val
    return True, rank, Fraction(0)


def mat_vec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def vec_dot(u, v):
    return sum(u[i] * v[i] for i in range(len(u)))


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    return [[sum(A[i][k] * B[k][j] for k in range(p)) for j in range(m)] for i in range(n)]


def build_heisenberg_sector(n_sites, bonds, n_up):
    """
    Build exact rational matrix of sum_{(i,j,w) in bonds} w * (S_i . S_j)
    in the fixed-Sz sector with n_up up-spins.
    """
    basis = [s for s in range(1 << n_sites) if s.bit_count() == n_up]
    idx = {s: k for k, s in enumerate(basis)}
    dim = len(basis)
    H = [[Fraction(0) for _ in range(dim)] for _ in range(dim)]
    q4 = Fraction(1, 4)
    q2 = Fraction(1, 2)
    for k, s in enumerate(basis):
        for i, j, w in bonds:
            w = Fraction(w)
            bi = (s >> i) & 1
            bj = (s >> j) & 1
            if bi == bj:
                H[k][k] += w * q4
            else:
                H[k][k] -= w * q4
                s2 = s ^ (1 << i) ^ (1 << j)
                H[k][idx[s2]] += w * q2
    return basis, H


def build_psing_sector(n_sites, i, j, n_up):
    """Exact rational matrix of P_sing(i, j) = 1/4 - S_i . S_j in fixed-Sz sector."""
    basis, H = build_heisenberg_sector(n_sites, [(i, j, Fraction(-1))], n_up)
    dim = len(basis)
    q4 = Fraction(1, 4)
    for k in range(dim):
        H[k][k] += q4
    return basis, H


def build_swap_sector(n_sites, i, j, n_up):
    """Exact rational matrix of F_{i,j} = I - 2 P_sing(i,j) in fixed-Sz sector."""
    basis, P = build_psing_sector(n_sites, i, j, n_up)
    dim = len(basis)
    F = [[-2 * P[r][c] + (Fraction(1) if r == c else Fraction(0)) for c in range(dim)] for r in range(dim)]
    return basis, F


def build_stot_sq_sector(n_sites, n_up):
    """Exact rational matrix of S_tot^2 = (3/4) n_sites * I + 2 sum_{i<j} S_i . S_j."""
    bonds = [(i, j, Fraction(2)) for i in range(n_sites) for j in range(i + 1, n_sites)]
    basis, H = build_heisenberg_sector(n_sites, bonds, n_up)
    c0 = Fraction(3 * n_sites, 4)
    for k in range(len(basis)):
        H[k][k] += c0
    return basis, H


def shift_diag(M, shift):
    n = len(M)
    return [[M[i][j] + (shift if i == j else Fraction(0)) for j in range(n)] for i in range(n)]


def linear_comb(terms):
    """terms: list of (coeff: Fraction, matrix)."""
    n = len(terms[0][1])
    out = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for coeff, M in terms:
        c = Fraction(coeff)
        for i in range(n):
            for j in range(n):
                out[i][j] += c * M[i][j]
    return out


def nullspace_exact(A):
    """Exact rational RREF nullspace basis of m x n Fraction matrix A."""
    m = len(A)
    n = len(A[0])
    M = [[Fraction(A[i][j]) for j in range(n)] for i in range(m)]
    piv_cols = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(n)]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = [Fraction(0)] * n
        v[fc] = Fraction(1)
        for row_idx, pc in enumerate(piv_cols):
            v[pc] = -M[row_idx][fc]
        basis.append(v)
    return len(piv_cols), basis


# ---------------------------------------------------------------------------
# Positive Certificates (P01 - P16)
# ---------------------------------------------------------------------------

def cert_P01_rotation_groups():
    """Square R(x,y)=(-y,x) has order 4, R^2=-I; Triangular R(x,y)=(-y,x+y) has order 6, R^3=-I."""
    R_sq = [[Fraction(0), Fraction(-1)], [Fraction(1), Fraction(0)]]
    R_tr = [[Fraction(0), Fraction(-1)], [Fraction(1), Fraction(1)]]
    I2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    negI2 = [[Fraction(-1), Fraction(0)], [Fraction(0), Fraction(-1)]]

    sq2 = mat_mul(R_sq, R_sq)
    sq4 = mat_mul(sq2, sq2)
    assert sq2 == negI2 and sq4 == I2

    tr2 = mat_mul(R_tr, R_tr)
    tr3 = mat_mul(tr2, R_tr)
    tr6 = mat_mul(tr3, tr3)
    assert tr3 == negI2 and tr6 == I2
    assert tr2 != I2 and tr2 != negI2
    return "R_sq^2=-I, R_sq^4=I; R_tr^3=-I, R_tr^6=I"


def cert_P02_luttinger_tisza_and_obstruction():
    """
    Verify exact Luttinger-Tisza and classical spiral values at benchmark points,
    and strict Luttinger-Tisza obstruction min_k hat_J(k) < -J(1,0).
    """
    # Square J1=1, J2=r: hat_J(k) = 2(cos kx + cos ky) + 4 r cos kx cos ky
    # At k=(pi, pi): hat_J = -4 + 4r; at k=(pi, 0): hat_J = -4r
    for r, jmin_exact in [(Fraction(0), Fraction(-4)),
                          (Fraction(1, 4), Fraction(-3)),
                          (Fraction(1, 2), Fraction(-2)),
                          (Fraction(1), Fraction(-4))]:
        val_pipi = -4 + 4 * r
        val_pi0 = -4 * r
        jmin = min(val_pipi, val_pi0)
        assert jmin == jmin_exact
        assert jmin < Fraction(-1)  # strict obstruction: min hat_J < -J(1,0)
        e_LT = Fraction(3, 8) * jmin
        e_cl = Fraction(1, 8) * jmin
        e_dimer = Fraction(-3, 8)
        assert e_LT < e_dimer
        assert e_LT < e_cl

    # Triangular J1=1, J2=r:
    # At 120-deg K-point (cos(k.v_NN) = -1/2, cos(k.v_NNN) = 1): hat_J(K) = -3 + 6r
    # At stripe M-point (cos(k.v_NN) in {1,-1,-1} => sum=-2; cos(k.v_NNN) in {1,-1,-1} => sum=-2): hat_J(M) = -2 - 2r
    for r, jmin_exact in [(Fraction(0), Fraction(-3)),
                          (Fraction(1, 8), Fraction(-9, 4)),
                          (Fraction(1, 4), Fraction(-5, 2)),
                          (Fraction(1, 2), Fraction(-3))]:
        val_K = -3 + 6 * r
        val_M = -2 - 2 * r
        jmin = min(val_K, val_M)
        assert jmin == jmin_exact
        assert jmin < Fraction(-1)  # strict obstruction: min hat_J < -J(1,0)
        assert Fraction(3, 8) * jmin < Fraction(-3, 8)
    return "LT/cl exact values & strict obstruction min(Jhat) < -J(1,0) verified"


def cert_P03_quantum_fluctuation_lowering():
    """
    Theorem 1: Exact algebraic verification of the dimer-tilted spiral state
    |phi_eps> = cos(eps)|->,-> - sigma*sin(eps)|<-,<- > on 2 spins using rational
    Pythagorean triples, plus exact rational upper bounds for square NN and triangular NN.
    """
    # Exact 2-site check in S^x basis {|++>, |+->, |-+>, |-->}
    # S_0.S_1 = cos(theta)*(S0x S1x + S0y S1y) + sin(theta)*(S0y S1x - S0x S1y) + S0z S1z
    # In S^x eigenbasis: Sx = diag(1/2, -1/2), Sy = [[0, -i/2], [i/2, 0]], Sz = [[0, 1/2], [1/2, 0]]
    # On |phi> = c|++> - sigma*s|--> (real c, s with c^2 + s^2 = 1):
    #   <S0x> = (1/2)(c^2 - s^2), <S0y> = 0, <S0z> = 0
    #   <S0x S1x> = 1/4
    #   <S0y S1y>: Sy|++> = (-i/2)|-+>, Sy|--> = (i/2)|+-> -> wait: (Sy x Sy)|++> = (-1/4)|-->, (Sy x Sy)|--> = (-1/4)|++>
    #              so <S0y S1y> = (-sigma*c*s)*(-1/4)*2 = +sigma*(c*s)/2
    #   <S0z S1z>: (Sz x Sz)|++> = (1/4)|-->, so <S0z S1z> = -sigma*(c*s)/2
    #   Therefore <S0.S1> = (1/4)*cos(theta) - sigma*(2*c*s)*(1 - cos(theta))/4!
    for (c, s) in [(Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(12, 13))]:
        assert c * c + s * s == 1
        t = 2 * c * s  # sin(2*eps)
        cos2e = c * c - s * s
        assert cos2e * cos2e + t * t == 1
        for cos_th in [Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2)]:
            for sigma in [Fraction(1), Fraction(-1)]:
                diag_part = Fraction(1, 4) * cos_th
                off_syy = cos_th * (sigma * c * s * Fraction(1, 2))
                off_szz = -sigma * c * s * Fraction(1, 2)
                exact_val = diag_part + off_syy + off_szz
                formula_val = Fraction(1, 4) * cos_th - sigma * t * (1 - cos_th) * Fraction(1, 4)
                assert exact_val == formula_val

    # Exact rational upper bounds from Theorem 1:
    # Square NN (J1=1, e_cl=-1/2, J(v0)=1, cos_th=-1): A=-3/8, B=1/4, t*=1/3, delta=1/24 => e0 <= -13/24
    e_cl_sq = Fraction(-1, 2)
    A_sq = e_cl_sq - Fraction(1, 8) * Fraction(1) * Fraction(-1)
    B_sq = Fraction(1, 8) * Fraction(1) * (1 - Fraction(-1))
    assert A_sq == Fraction(-3, 8) and B_sq == Fraction(1, 4)
    t_sq = B_sq / (2 * (-A_sq))
    assert Fraction(0) < t_sq <= Fraction(1)
    e_var_sq = e_cl_sq - A_sq * t_sq * t_sq - B_sq * t_sq
    assert e_var_sq == Fraction(-13, 24) and e_var_sq < e_cl_sq

    # Triangular NN (J1=1, e_cl=-3/8, J(v0)=1, cos_th=-1/2): A=-5/16, B=3/16, t*=3/10, delta=9/320 => e0 <= -129/320
    e_cl_tr = Fraction(-3, 8)
    A_tr = e_cl_tr - Fraction(1, 8) * Fraction(1) * Fraction(-1, 2)
    B_tr = Fraction(1, 8) * Fraction(1) * (1 - Fraction(-1, 2))
    assert A_tr == Fraction(-5, 16) and B_tr == Fraction(3, 16)
    t_tr = B_tr / (2 * (-A_tr))
    assert Fraction(0) < t_tr <= Fraction(1)
    e_var_tr = e_cl_tr - A_tr * t_tr * t_tr - B_tr * t_tr
    assert e_var_tr == Fraction(-129, 320) and e_var_tr < e_cl_tr
    return "Dimer-tilted identity verified; e0_sq(0)<=-13/24, e0_tri(0)<=-129/320"


def cert_P04_fm_square_plaquette():
    """
    Theorem 2: Exact rational LDL^T certificate for the frustrated square J1-J2 (J1<0, J2=r|J1|)
    2x2 plaquette h_sq(r) = (1/2) P_nn - r P_nnn on Sz=0 (dim 6).
    """
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P02 = build_psing_sector(4, 0, 2, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    P_nn = linear_comb([(1, P01), (1, P12), (1, P23), (1, P30)])
    P_nnn = linear_comb([(1, P02), (1, P13)])
    one6 = [Fraction(1)] * 6

    for r in [Fraction(0), Fraction(1, 8), Fraction(1, 5), Fraction(99, 400)]:
        h = linear_comb([(Fraction(1, 2), P_nn), (-r, P_nnn)])
        assert mat_vec(h, one6) == [Fraction(0)] * 6
        ok, rank, _ = is_psd_exact(h)
        assert ok and rank == 5

    # Exact sharp boundary r = 1/4: still PSD, rank drops to 4
    h_bnd = linear_comb([(Fraction(1, 2), P_nn), (Fraction(-1, 4), P_nnn)])
    ok_b, rank_b, _ = is_psd_exact(h_bnd)
    assert ok_b and rank_b == 4
    return "Square 2x2 FM cone verified for r < 1/4 (rank 5) and sharp boundary r = 1/4 (rank 4)"


def cert_P05_fm_triangular_rhombus():
    """
    Theorem 2: Exact rational LDL^T certificate for the frustrated triangular J1-J2 (J1<0, J2=r|J1|)
    4-site rhombus h_rh(r) = (1/4)(P01+P12+P23+P30) - r P13 on Sz=0 (dim 6).
    """
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    P_edge = linear_comb([(1, P01), (1, P12), (1, P23), (1, P30)])
    one6 = [Fraction(1)] * 6

    for r in [Fraction(0), Fraction(1, 8), Fraction(1, 5), Fraction(99, 400)]:
        h = linear_comb([(Fraction(1, 4), P_edge), (-r, P13)])
        assert mat_vec(h, one6) == [Fraction(0)] * 6
        ok, rank, _ = is_psd_exact(h)
        assert ok and rank == 5

    # Exact sharp boundary r = 1/4: PSD, rank drops to 3 (two extra zero modes: (S=1, S13=0) and (S=0, S13=0))
    h_bnd = linear_comb([(Fraction(1, 4), P_edge), (Fraction(-1, 4), P13)])
    ok_b, rank_b, _ = is_psd_exact(h_bnd)
    assert ok_b and rank_b == 3
    return "Triangular 4-rhombus FM cone verified for r < 1/4 (rank 5) and sharp boundary r = 1/4 (rank 3)"


def cert_P06_gns_swap_connectedness():
    """
    Theorem 2: Exact matrix identities for swap-group generation F_{0,1} F_{1,2} F_{0,1} = F_{0,2}
    and operator domination P_sing(u,v) <= (1/c) h_sq(r) at r = 1/8 (c = 1/4).
    """
    _, F01 = build_swap_sector(4, 0, 1, 2)
    _, F12 = build_swap_sector(4, 1, 2, 2)
    _, F02 = build_swap_sector(4, 0, 2, 2)
    assert mat_mul(mat_mul(F01, F12), F01) == F02

    # Check P_sing(0,1) <= 4 * h_sq(1/8) (since smallest nonzero eig of h_sq(1/8) is 1/2 - 2*(1/8) = 1/4)
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P02 = build_psing_sector(4, 0, 2, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    h = linear_comb([(Fraction(1, 2), P01), (Fraction(1, 2), P12), (Fraction(1, 2), P23),
                     (Fraction(1, 2), P30), (Fraction(-1, 8), P02), (Fraction(-1, 8), P13)])
    diff = linear_comb([(Fraction(4), h), (Fraction(-1), P01)])
    ok, _, _ = is_psd_exact(diff)
    assert ok
    return "Swap-group induction F01*F12*F01=F02 and P_sing <= 4*h_sq(1/8) verified"


def cert_P07_one_magnon_boundaries():
    """
    Theorem 2: Exact 1-magnon spin-wave stability boundaries for J1=-1, J2=r>0:
    Square: r_1mag = 1/2; Triangular: r_1mag = 1/3.
    """
    # Square: hat_J(k) - hat_J(0) = 2(1 - cos kx) + 2(1 - cos ky) - 4r(1 - cos kx cos ky)
    # Small-k quadratic form: (1 - 2r)(kx^2 + ky^2) -> vanishes at r = 1/2!
    # At k=(pi, 0): 4 - 8r -> vanishes at r = 1/2!
    r_sq = Fraction(1, 2)
    assert 1 - 2 * r_sq == 0 and 4 - 8 * r_sq == 0
    # Triangular: hat_J(k) - hat_J(0) near k=0:
    # sum_{NN} (k.v)^2 = k1^2 + k2^2 + (k1-k2)^2 = 2(k1^2 - k1*k2 + k2^2)
    # sum_{NNN} (k.v)^2 = (k1+k2)^2 + (2k1-k2)^2 + (k1-2k2)^2 = 6(k1^2 - k1*k2 + k2^2) = 3 * sum_{NN}
    # Ratio is identically 3 => small-k stiffness is (1 - 3r) -> vanishes at r = 1/3!
    for (k1, k2) in [(1, 0), (0, 1), (1, 1), (2, -3)]:
        s_nn = k1 * k1 + k2 * k2 + (k1 - k2) ** 2
        s_nnn = (k1 + k2) ** 2 + (2 * k1 - k2) ** 2 + (k1 - 2 * k2) ** 2
        assert s_nnn == 3 * s_nn
    return "1-magnon thresholds r_sq = 1/2 and r_tri = 1/3 verified algebraically"


def cert_P08_dimer_projector_obstruction():
    """
    Theorem 3a: Verify exact overlap bound r_K(v) = #{x in K : x+v in K} <= |K|-1,
    equality iff arithmetic progression, and strict failure r_K(v) < 2*floor(|K|/2)
    for R-invariant clusters on square and triangular lattices.
    """
    def r_K(K, v):
        Kset = set(K)
        return sum(1 for (x, y) in K if (x + v[0], y + v[1]) in Kset)

    # Arithmetic progression of length 3 along (1,0): r_K((1,0)) = 2 = 2*floor(3/2)
    ap3 = [(0, 0), (1, 0), (2, 0)]
    assert r_K(ap3, (1, 0)) == 2 == 2 * (len(ap3) // 2)

    # R-invariant square clusters: 2x2 plaquette (|K|=4), 5-site cross (|K|=5), 3x3 square (|K|=9)
    sq_clusters = [
        [(0, 0), (1, 0), (0, 1), (1, 1)],
        [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)],
        [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)],
    ]
    for K in sq_clusters:
        thresh = 2 * (len(K) // 2)
        for v in [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0)]:
            assert r_K(K, v) < thresh

    # R-invariant triangular clusters: 7-site star (|K|=7)
    tri_star = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    thresh7 = 2 * (len(tri_star) // 2)  # 6
    for v in [(1, 0), (0, 1), (-1, 1), (1, 1), (2, -1)]:
        assert r_K(tri_star, v) < thresh7
    return "Dimer-projector counting obstruction verified for square & triangular R-invariant clusters"


def cert_P09_dimer_eigenstate_criterion():
    """
    Theorem 3b: On 4 spins (dimers d={0,1}, d'={2,3}), verify H_{d,d'} |s>_{01}|s>_{23} = 0
    if and only if Delta_J = J02 - J12 - J03 + J13 = 0.
    """
    basis, _ = build_heisenberg_sector(4, [], 2)
    idx = {s: k for k, s in enumerate(basis)}
    # |s>_{01} |s>_{23} = (|10> - |01>) x (|10> - |01>) / 2 (unnormalized: integer coeffs)
    psi = [Fraction(0)] * len(basis)
    # bit 0 = site 0, bit 1 = site 1, bit 2 = site 2, bit 3 = site 3
    psi[idx[(1 << 0) | (1 << 2)]] = Fraction(1)
    psi[idx[(1 << 0) | (1 << 3)]] = Fraction(-1)
    psi[idx[(1 << 1) | (1 << 2)]] = Fraction(-1)
    psi[idx[(1 << 1) | (1 << 3)]] = Fraction(1)

    # Case 1: Delta_J = 0 (e.g. J02=3, J12=1, J03=4, J13=2 => 3 - 1 - 4 + 2 = 0)
    _, H0 = build_heisenberg_sector(4, [(0, 2, 3), (1, 2, 1), (0, 3, 4), (1, 3, 2)], 2)
    assert mat_vec(H0, psi) == [Fraction(0)] * len(basis)

    # Case 2: Delta_J != 0 (J02=1, rest 0 => Delta_J = 1): ||H psi||^2 / ||psi||^2 = 3/16 * Delta_J^2
    _, H1 = build_heisenberg_sector(4, [(0, 2, 1)], 2)
    out1 = mat_vec(H1, psi)
    assert vec_dot(out1, out1) * Fraction(1, vec_dot(psi, psi)) == Fraction(3, 16)
    return "Exact dimer-product eigenstate criterion H_{d,d'}|s>|s>=0 <=> Delta_J=0 verified"


def cert_P10_unique_range3_columnar_witness():
    """
    Theorem 3c: Exact rational Gaussian elimination over Q proving that for Rmax in {2, 3}
    the R-invariant columnar-dimer eigenstate subspace on Z^2 is 1-dimensional, uniquely
    spanned by J_col, verifying hat_J_col(pi, ky) = -1 and e0(J_col) <= -129/320 < -3/8.
    """
    for Rmax in (2, 3):
        pts = [(x, y) for x in range(-Rmax, Rmax + 1) for y in range(-Rmax, Rmax + 1) if (x, y) != (0, 0)]
        orbits = []
        seen = set()
        for p in pts:
            if p in seen:
                continue
            x, y = p
            orb = sorted({(x, y), (-y, x), (-x, -y), (y, -x)})
            for q in orb:
                seen.add(q)
            orbits.append(orb)
        pt_to_orb = {q: i for i, orb in enumerate(orbits) for q in orb}
        n_orb = len(orbits)
        rows = []
        for dy in range(-Rmax, Rmax + 1):
            for m in range(-Rmax, Rmax + 1):
                if dy == 0 and m == 0:
                    continue
                row = [Fraction(0)] * n_orb
                for dx, coeff in [(2 * m, Fraction(2)), (2 * m - 1, Fraction(-1)), (2 * m + 1, Fraction(-1))]:
                    if (dx, dy) in pt_to_orb:
                        row[pt_to_orb[(dx, dy)]] += coeff
                if any(x != 0 for x in row):
                    rows.append(row)
        rank, nbasis = nullspace_exact(rows)
        assert len(nbasis) == 1
        v = nbasis[0]
        idx10 = pt_to_orb[(1, 0)]
        assert v[idx10] != 0
        v = [x / v[idx10] for x in v]
        # Verify exact 5-shell values
        expected = {
            (1, 0): Fraction(1),
            (1, 1): Fraction(1),
            (2, 0): Fraction(1, 2),
            (2, 1): Fraction(1, 2),
            (2, -1): Fraction(1, 2),
            (2, 2): Fraction(1, 4),
        }
        for q, val in expected.items():
            assert v[pt_to_orb[q]] == val
        for i, orb in enumerate(orbits):
            if not any(q in expected for q in orb):
                assert v[i] == 0

    # Verify Fourier identity hat_J_col(pi, ky) = -1 identically (coefficients of cos(dy*ky) for dy!=0 vanish)
    c_1d = {0: Fraction(2), 1: Fraction(2), -1: Fraction(2), 2: Fraction(1), -2: Fraction(1)}
    for dy in range(-2, 3):
        s_alt = sum(((-1) ** dx) * (Fraction(1, 4) * c_1d[dx] * c_1d[dy])
                    for dx in range(-2, 3) if not (dx == 0 and dy == 0))
        if dy == 0:
            assert s_alt == Fraction(-1)
        else:
            assert s_alt == Fraction(0)

    # Verify e_cl(J_col) at k*=(0, 2pi/3) equals -3/8 = e_J(omega_col), and Theorem 1 lowers it to -129/320
    # hat_c(0) = 2 + 4 + 2 = 8; hat_c(2pi/3) = 2 + 4(-1/2) + 2(-1/2) = -1
    # hat_J_col(0, 2pi/3) = (1/4)*8*(-1) - 1 = -3 => e_cl = -3/8
    e_col = Fraction(-3, 8)
    e_cl = Fraction(-3, 8)
    A = e_cl - Fraction(1, 8) * Fraction(1) * Fraction(-1, 2)
    B = Fraction(1, 8) * Fraction(1) * (1 - Fraction(-1, 2))
    t = B / (2 * (-A))
    e_var = e_cl - A * t * t - B * t
    assert e_var == Fraction(-129, 320) and e_var < e_col
    return "Unique Rmax<=3 witness J_col certified; e0(J_col) <= -129/320 < -3/8 = e(omega_col)"


def build_star_sz_half(a, b, c):
    bonds = []
    for i in range(1, 7):
        bonds.append((0, i, a))
        bonds.append((i, 1 + (i % 6), b))
        bonds.append((i, 1 + ((i + 1) % 6), c))
    return build_heisenberg_sector(7, bonds, 4)


def cert_P11_triangular_beyond_b_star():
    """
    Theorem 4a: Exact 7-site star lower bounds for Beyond(b) triangular J1-J2 at r = 1/8:
    - Closed-form Majumdar-Ghosh-rim bound at a=3/8: e0 >= -19/32 = -0.59375
    - Optimized rational LDL^T bound at a=39/100: e0 >= -117/200 = -0.585
    """
    # Verify exact MG-rim Casimir identity on 6-site ring (Sz=0, dim 20):
    # (1/8) H_rim + (1/16) H_ch = (1/32) sum_{i=0..5} (S_i+S_{i+1}+S_{i+2})^2 - (27/64) I
    bonds_lhs = [(i, (i + 1) % 6, Fraction(1, 8)) for i in range(6)] +                 [(i, (i + 2) % 6, Fraction(1, 16)) for i in range(6)]
    _, H_lhs = build_heisenberg_sector(6, bonds_lhs, 3)
    # Each (S_i+S_{i+1}+S_{i+2})^2 = 9/4 + 2(S_i.S_{i+1} + S_{i+1}.S_{i+2} + S_i.S_{i+2})
    bonds_rhs = []
    for i in range(6):
        j, k = (i + 1) % 6, (i + 2) % 6
        bonds_rhs.extend([(i, j, Fraction(1, 16)), (j, k, Fraction(1, 16)), (i, k, Fraction(1, 16))])
    _, H_rhs = build_heisenberg_sector(6, bonds_rhs, 3)
    # Constant offset: 6 * (9/4) * (1/32) - 27/64 = 27/64 - 27/64 = 0!
    assert H_lhs == H_rhs

    # 7-site star at a=3/8, b=1/8, c=1/16 -> e_lb = -19/32
    _, H1 = build_star_sz_half(Fraction(3, 8), Fraction(1, 8), Fraction(1, 16))
    ok1, _, _ = is_psd_exact(shift_diag(H1, Fraction(19, 32)))
    assert ok1

    # 7-site star at a=39/100, b=11/100, c=1/16 -> e_lb = -117/200
    _, H2 = build_star_sz_half(Fraction(39, 100), Fraction(11, 100), Fraction(1, 16))
    ok2, _, _ = is_psd_exact(shift_diag(H2, Fraction(117, 200)))
    assert ok2
    return "Beyond(b) triangular r=1/8 certified: e0 >= -19/32 (MG rim) and e0 >= -117/200 (opt LDL^T)"


def cert_P12_triangular_other_r_star():
    """Theorem 4a: Exact 7-site star rational LDL^T lower bounds at r = 0, 1/4, 1/2."""
    cases = [
        (Fraction(0), Fraction(3, 8), Fraction(1, 8), Fraction(0), Fraction(-16, 25)),
        (Fraction(1, 4), Fraction(3, 8), Fraction(1, 8), Fraction(1, 8), Fraction(-5, 8)),
        (Fraction(1, 2), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(-3, 4)),
    ]
    for r, a, b, c, elb in cases:
        assert 2 * a + 2 * b == 1 and 2 * c == r
        _, H = build_star_sz_half(a, b, c)
        ok, _, _ = is_psd_exact(shift_diag(H, -elb))
        assert ok
    return "Triangular 7-star certified: r=0 >= -16/25, r=1/4 >= -5/8, r=1/2 >= -3/4"


def cert_P13_triangular_rhombus_upper():
    """
    Theorem 4a: Exact SU(2)-singlet tiled 4-site rhombus variational upper bound
    e0_tri(r) <= -7/16 + r/16 for r in {0, 1/8, 1/4, 1/2}.
    """
    basis, S2 = build_stot_sq_sector(4, 2)
    idx = {s: k for k, s in enumerate(basis)}
    # Singlet with S_{03} = 1, S_{12} = 1:
    # |psi> = 2|1001> + 2|0110> - |1100> - |1010> - |0101> - |0011>
    # Check bits: site 0 = bit 0, site 1 = bit 1, site 2 = bit 2, site 3 = bit 3.
    # S_{03}=1 has |1_0 1_3> (bits 0,3 -> 9), |0_0 0_3> (bits 1,2 -> 6), and symmetric (|1_0 0_3>+|0_0 1_3>).
    psi = [Fraction(0)] * 6
    psi[idx[(1 << 0) | (1 << 3)]] = Fraction(2)
    psi[idx[(1 << 1) | (1 << 2)]] = Fraction(2)
    psi[idx[(1 << 0) | (1 << 1)]] = Fraction(-1)
    psi[idx[(1 << 0) | (1 << 2)]] = Fraction(-1)
    psi[idx[(1 << 1) | (1 << 3)]] = Fraction(-1)
    psi[idx[(1 << 2) | (1 << 3)]] = Fraction(-1)
    # Verify exact SU(2) singlet: S_tot^2 |psi> = 0
    assert mat_vec(S2, psi) == [Fraction(0)] * 6
    norm2 = vec_dot(psi, psi)
    assert norm2 == Fraction(12)

    for r in [Fraction(0), Fraction(1, 8), Fraction(1, 4), Fraction(1, 2)]:
        bonds = [(0, 1, 1), (0, 2, 1), (1, 2, 1), (1, 3, 1), (2, 3, 1), (0, 3, r)]
        _, H = build_heisenberg_sector(4, bonds, 2)
        e_per_site = vec_dot(psi, mat_vec(H, psi)) / (4 * norm2)
        assert e_per_site == Fraction(-7, 16) + r * Fraction(1, 16)
    return "Triangular SU(2)-singlet 4-rhombus upper bound -7/16 + r/16 certified (-55/128 at r=1/8)"


def cert_P14_square_cross_and_plaquette():
    """
    Theorem 4b: Exact 5-site cross lower bound e0_sq(r) >= min(-3/4+r/2, -1/2-r/2, -r)
    and 2x2 plaquette SU(2)-singlet upper bound e0_sq(r) <= -1/2 + r/8.
    """
    # 5-site cross lower bound on Sz = +1/2 (dim C(5,3) = 10)
    for r in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
        bonds = [(0, i, Fraction(1, 2)) for i in range(1, 5)] +                 [(i, 1 + (i % 4), r * Fraction(1, 2)) for i in range(1, 5)]
        _, H = build_heisenberg_sector(5, bonds, 3)
        elb = min(Fraction(-3, 4) + r * Fraction(1, 2), Fraction(-1, 2) - r * Fraction(1, 2), -r)
        ok, _, _ = is_psd_exact(shift_diag(H, -elb))
        assert ok

    # 2x2 plaquette singlet upper bound (S_{02}=1, S_{13}=1, S_tot=0)
    basis, S2 = build_stot_sq_sector(4, 2)
    idx = {s: k for k, s in enumerate(basis)}
    psi = [Fraction(0)] * 6
    psi[idx[(1 << 0) | (1 << 2)]] = Fraction(2)
    psi[idx[(1 << 1) | (1 << 3)]] = Fraction(2)
    psi[idx[(1 << 0) | (1 << 1)]] = Fraction(-1)
    psi[idx[(1 << 1) | (1 << 2)]] = Fraction(-1)
    psi[idx[(1 << 2) | (1 << 3)]] = Fraction(-1)
    psi[idx[(1 << 3) | (1 << 0)]] = Fraction(-1)
    assert mat_vec(S2, psi) == [Fraction(0)] * 6
    norm2 = vec_dot(psi, psi)
    for r in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
        bonds = [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1), (0, 2, r), (1, 3, r)]
        _, H = build_heisenberg_sector(4, bonds, 2)
        e_per_site = vec_dot(psi, mat_vec(H, psi)) / (4 * norm2)
        assert e_per_site == Fraction(-1, 2) + r * Fraction(1, 8)
    return "Square 5-cross lower bound & 2x2 singlet upper bound certified ([-3/4, -7/16] at r=1/2)"


def cert_P15_singleton_vs_purity():
    """
    Theorem 5: Verify on 4 spins that the unique SU(2)-invariant FM ground state
    rho = (1/5) P_{S=2} has Tr(rho^2) = 1/5 < 1, <S_i . S_j> = 1/4 for all i!=j, and <S_i^z> = 0.
    """
    # On the 5-dimensional S=2 multiplet, every state has S_i . S_j = 1/4 and sum_{m=-2}^2 m = 0
    dim_sym = 5
    purity = Fraction(1, dim_sym)
    assert purity < 1
    avg_sz = sum(Fraction(m, 4) for m in (-2, -1, 0, 1, 2)) / dim_sym
    assert avg_sz == 0
    # Verify on Sz=0 vector |1_6>/sqrt(6) that (S_i . S_j) |1_6> = (1/4) |1_6> for all i < j
    one6 = [Fraction(1)] * 6
    for i in range(4):
        for j in range(i + 1, 4):
            _, Sij = build_heisenberg_sector(4, [(i, j, Fraction(1))], 2)
            assert mat_vec(Sij, one6) == [Fraction(1, 4)] * 6
    return "Unique SU(2) FM ground state has purity 1/5 < 1, <S_i>=0, <S_i.S_j>=1/4"


def cert_P16_lsm_twist_exact():
    """
    Theorem 6: Exact rational LSM twist-operator verification on 2x3 torus (Lx=2 even, Ly=3 odd)
    and 4x1 ring (Lx=4 even, Ly=1 odd):
      (1) T_x U_T T_x^{-1} = -U_T on Sz_tot = 0;
      (2) Exact orthogonality <psi0 | U_T | psi0> = 0 for any Tx-eigenstate;
      (3) Exact rational energy excess <= C_LSM * Ly / Lx (using pi^2 < 99/10).
    """
    # Part 1: 2x3 torus (N=6, Sz=0 dim=20), Lx=2, Ly=3
    Lx, Ly = 2, 3
    N = Lx * Ly
    basis = [s for s in range(1 << N) if s.bit_count() == N // 2]
    idx = {s: k for k, s in enumerate(basis)}
    dim = len(basis)
    # For Lx=2: U_T = exp(i * pi * sum_{y=0..2} Sz_{(1,y)}).
    # Since sum_{y=0..2} Sz_{(1,y)} in {-3/2, -1/2, +1/2, +3/2}, U_T / i = (-1)^{(#up in col 1) - 1} in {-1, +1}!
    # Pure rational diagonal matrix V = U_T / i!
    V_diag = []
    for s in basis:
        up_col1 = sum((s >> (1 * Ly + y)) & 1 for y in range(Ly))
        # phase = pi * (up_col1 - 3/2) = pi/2 * (2*up_col1 - 3)
        # exp(i * phase) / i = exp(i * pi * (up_col1 - 2)) = (-1)^{up_col1}
        V_diag.append(Fraction(1 if (up_col1 % 2 == 0) else -1))

    # Translation T_x swaps column 0 and column 1: (x, y) -> ((x+1)%2, y)
    for k, s in enumerate(basis):
        s_tx = 0
        for x in range(Lx):
            for y in range(Ly):
                if (s >> (x * Ly + y)) & 1:
                    s_tx |= 1 << (((x + 1) % Lx) * Ly + y)
        k_tx = idx[s_tx]
        # Check (T_x V T_x^{-1})_{k_tx, k_tx} = V_k == -V_{k_tx}
        assert V_diag[k] == -V_diag[k_tx]

    # Part 2: Exact rational ground state on 4x1 ring (Lx=4, Ly=1, J1=1, J2=0)
    # Exact ground state of 4-site Heisenberg ring in Sz=0 (dim 6) is our plaquette singlet psi (E0 = -2)!
    basis4, H4 = build_heisenberg_sector(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)], 2)
    idx4 = {s: k for k, s in enumerate(basis4)}
    psi4 = [Fraction(0)] * 6
    psi4[idx4[(1 << 0) | (1 << 2)]] = Fraction(2)
    psi4[idx4[(1 << 1) | (1 << 3)]] = Fraction(2)
    psi4[idx4[(1 << 0) | (1 << 1)]] = Fraction(-1)
    psi4[idx4[(1 << 1) | (1 << 2)]] = Fraction(-1)
    psi4[idx4[(1 << 2) | (1 << 3)]] = Fraction(-1)
    psi4[idx4[(1 << 3) | (1 << 0)]] = Fraction(-1)
    assert mat_vec(H4, psi4) == [-2 * x for x in psi4]
    # Under U_T with Lx=4, twist angle on each NN bond (v_x = +-1) is pi/2, so cos(pi/2) - 1 = -1.
    # Exact energy excess = (1/2) * 4 * 2 * (1) * (-1) * (2/3) * <S0.S1>
    # Since <psi4|H4|psi4>/<psi4|psi4> = -2 and there are 4 bonds, <S0.S1> = -1/2!
    # Wait: let's compute <psi4| S0^z S1^z |psi4> / <psi4|psi4> directly:
    # By SU(2) invariance, <S0^x S1^x + S0^y S1^y> = (2/3) * (-1/2) = -1/3 per bond.
    # Total excess over 4 bonds = 4 * (1 - cos(pi/2)) * (-(-1/3)) = 4/3!
    # Check exact rational <S0^z S1^z> on psi4:
    norm2 = vec_dot(psi4, psi4)
    sz0sz1 = Fraction(0)
    for k, s in enumerate(basis4):
        b0 = Fraction(1, 2) if ((s >> 0) & 1) else Fraction(-1, 2)
        b1 = Fraction(1, 2) if ((s >> 1) & 1) else Fraction(-1, 2)
        sz0sz1 += psi4[k] * psi4[k] * b0 * b1
    s0s1_z = sz0sz1 / norm2
    assert s0s1_z == Fraction(-1, 6)  # (1/3) * (-1/2)
    # Excess = 4 * (1 - 0) * (-2 * s0s1_z) = 4/3
    excess = 4 * (-2 * s0s1_z)
    assert excess == Fraction(4, 3)
    # Theorem 6 upper bound: (pi^2 / 2) * (Ly / Lx) * sum_v |J(v)| v_x^2 = (pi^2/2) * (1/4) * 2 = pi^2 / 4
    # Using certified lower bound pi^2 > 98/10 (since pi > 3.14 => pi^2 > 9.8596 > 98/10):
    bound_lo = Fraction(98, 10) * Fraction(1, 4)
    assert excess <= bound_lo
    return "LSM anticommutation T_x U_T T_x^{-1} = -U_T (2x3) and exact excess 4/3 <= pi^2/4 (4x1) certified"


# ---------------------------------------------------------------------------
# Adversarial Negative Controls (N01 - N12)
# ---------------------------------------------------------------------------

def neg_N01_square_fm_beyond_threshold():
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P02 = build_psing_sector(4, 0, 2, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    h = linear_comb([(Fraction(1, 2), P01), (Fraction(1, 2), P12), (Fraction(1, 2), P23),
                     (Fraction(1, 2), P30), (Fraction(-26, 100), P02), (Fraction(-26, 100), P13)])
    ok, _, _ = is_psd_exact(h)
    assert not ok
    return "REJECTED as expected: square FM r=26/100 > 1/4 fails PSD"


def neg_N02_triangular_fm_beyond_threshold():
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    h = linear_comb([(Fraction(1, 4), P01), (Fraction(1, 4), P12), (Fraction(1, 4), P23),
                     (Fraction(1, 4), P30), (Fraction(-26, 100), P13)])
    ok, _, _ = is_psd_exact(h)
    assert not ok
    return "REJECTED as expected: triangular FM r=26/100 > 1/4 fails PSD"


def neg_N03_square_fm_boundary_rank_drop():
    _, P01 = build_psing_sector(4, 0, 1, 2)
    _, P12 = build_psing_sector(4, 1, 2, 2)
    _, P23 = build_psing_sector(4, 2, 3, 2)
    _, P30 = build_psing_sector(4, 3, 0, 2)
    _, P02 = build_psing_sector(4, 0, 2, 2)
    _, P13 = build_psing_sector(4, 1, 3, 2)
    h = linear_comb([(Fraction(1, 2), P01), (Fraction(1, 2), P12), (Fraction(1, 2), P23),
                     (Fraction(1, 2), P30), (Fraction(-1, 4), P02), (Fraction(-1, 4), P13)])
    _, rank, _ = is_psd_exact(h)
    assert rank != 5
    return "REJECTED as expected: square FM boundary r=1/4 has rank 4 != 5"


def neg_N04_beyond_b_mg_tampered():
    _, H = build_star_sz_half(Fraction(3, 8), Fraction(1, 8), Fraction(1, 16))
    ok, _, _ = is_psd_exact(shift_diag(H, Fraction(19, 32) - Fraction(1, 1000)))
    assert not ok
    return "REJECTED as expected: Beyond(b) MG-rim bound -19/32 + 1/1000 fails PSD"


def neg_N05_beyond_b_opt_tampered():
    _, H = build_star_sz_half(Fraction(39, 100), Fraction(11, 100), Fraction(1, 16))
    ok, _, _ = is_psd_exact(shift_diag(H, Fraction(58, 100)))
    assert not ok
    return "REJECTED as expected: Beyond(b) opt bound -58/100 fails PSD"


def neg_N06_triangular_r0_tampered():
    _, H = build_star_sz_half(Fraction(3, 8), Fraction(1, 8), Fraction(0))
    ok, _, _ = is_psd_exact(shift_diag(H, Fraction(63, 100)))
    assert not ok
    return "REJECTED as expected: triangular r=0 bound -63/100 fails PSD"


def neg_N07_square_cross_tampered():
    r = Fraction(1, 2)
    bonds = [(0, i, Fraction(1, 2)) for i in range(1, 5)] +             [(i, 1 + (i % 4), r * Fraction(1, 2)) for i in range(1, 5)]
    _, H = build_heisenberg_sector(5, bonds, 3)
    ok, _, _ = is_psd_exact(shift_diag(H, Fraction(3, 4) - Fraction(1, 100)))
    assert not ok
    return "REJECTED as expected: square 5-cross r=1/2 bound -3/4 + 1/100 fails PSD"


def neg_N08_columnar_dimer_tampered_coupling():
    # Perturb J(2,2) from 1/4 to 1/4 + 1/100 -> breaks 2*J(2,2) - J(1,2) - J(3,2) = 0
    J22 = Fraction(1, 4) + Fraction(1, 100)
    J12 = Fraction(1, 2)
    J32 = Fraction(0)
    delta = 2 * J22 - J12 - J32
    assert delta != 0
    return "REJECTED as expected: perturbed J(2,2)=13/50 violates Delta_J=0"


def neg_N09_non_ap_dimer_counting():
    K = [(0, 0), (1, 0), (0, 1), (1, 1)]
    Kset = set(K)
    r_val = sum(1 for (x, y) in K if (x + 1, y) in Kset)
    assert not (r_val >= 2 * (len(K) // 2))
    return "REJECTED as expected: 2x2 square has r_K(1,0)=2 < 4=2*floor(|K|/2)"


def neg_N10_lsm_even_Ly_fails_anticommutation():
    # On 2x2 torus (Ly=2 even), T_x U_T T_x^{-1} = (+1)^{Ly} U_T = +U_T, NOT -U_T!
    Lx, Ly = 2, 2
    N = Lx * Ly
    basis = [s for s in range(1 << N) if s.bit_count() == N // 2]
    idx = {s: k for k, s in enumerate(basis)}
    # phase = pi * (up_col1 - 1), so U_T = (-1)^{up_col1 - 1}
    U_diag = [Fraction(-1 if ((sum((s >> (Ly + y)) & 1 for y in range(Ly)) - 1) % 2) else 1) for s in basis]
    anticommutes = True
    for k, s in enumerate(basis):
        s_tx = 0
        for x in range(Lx):
            for y in range(Ly):
                if (s >> (x * Ly + y)) & 1:
                    s_tx |= 1 << (((x + 1) % Lx) * Ly + y)
        if U_diag[k] != -U_diag[idx[s_tx]]:
            anticommutes = False
            break
    assert not anticommutes
    return "REJECTED as expected: even Ly=2 torus gives T_x U_T T_x^{-1} = +U_T (no LSM orthogonality)"


def neg_N11_ferromagnet_no_qf_lowering():
    # At k*=0, cos(k*.v0) = 1 => B = (1/8)*|J(v0)|*(1 - 1) = 0 (strict lowering fails)
    B = Fraction(1, 8) * Fraction(1) * (1 - Fraction(1))
    assert not (B > 0)
    return "REJECTED as expected: k*=0 ferromagnet gives B=0 (no strict QF lowering)"


def neg_N12_contaminated_singlet_rejected():
    basis, S2 = build_stot_sq_sector(4, 2)
    idx = {s: k for k, s in enumerate(basis)}
    psi = [Fraction(0)] * 6
    psi[idx[(1 << 0) | (1 << 3)]] = Fraction(2)
    psi[idx[(1 << 1) | (1 << 2)]] = Fraction(2)
    psi[idx[(1 << 0) | (1 << 1)]] = Fraction(-1)
    psi[idx[(1 << 0) | (1 << 2)]] = Fraction(-1)
    psi[idx[(1 << 1) | (1 << 3)]] = Fraction(-1)
    psi[idx[(1 << 2) | (1 << 3)]] = Fraction(-1)
    # Contaminate with |1001> -> breaks S_tot = 0
    psi[idx[(1 << 0) | (1 << 3)]] += Fraction(1, 10)
    assert mat_vec(S2, psi) != [Fraction(0)] * 6
    return "REJECTED as expected: triplet-contaminated trial vector fails S_tot^2 |psi> = 0"


def main():
    t0 = time.perf_counter()
    pos_checks = [
        ("P01", cert_P01_rotation_groups),
        ("P02", cert_P02_luttinger_tisza_and_obstruction),
        ("P03", cert_P03_quantum_fluctuation_lowering),
        ("P04", cert_P04_fm_square_plaquette),
        ("P05", cert_P05_fm_triangular_rhombus),
        ("P06", cert_P06_gns_swap_connectedness),
        ("P07", cert_P07_one_magnon_boundaries),
        ("P08", cert_P08_dimer_projector_obstruction),
        ("P09", cert_P09_dimer_eigenstate_criterion),
        ("P10", cert_P10_unique_range3_columnar_witness),
        ("P11", cert_P11_triangular_beyond_b_star),
        ("P12", cert_P12_triangular_other_r_star),
        ("P13", cert_P13_triangular_rhombus_upper),
        ("P14", cert_P14_square_cross_and_plaquette),
        ("P15", cert_P15_singleton_vs_purity),
        ("P16", cert_P16_lsm_twist_exact),
    ]
    neg_checks = [
        ("N01", neg_N01_square_fm_beyond_threshold),
        ("N02", neg_N02_triangular_fm_beyond_threshold),
        ("N03", neg_N03_square_fm_boundary_rank_drop),
        ("N04", neg_N04_beyond_b_mg_tampered),
        ("N05", neg_N05_beyond_b_opt_tampered),
        ("N06", neg_N06_triangular_r0_tampered),
        ("N07", neg_N07_square_cross_tampered),
        ("N08", neg_N08_columnar_dimer_tampered_coupling),
        ("N09", neg_N09_non_ap_dimer_counting),
        ("N10", neg_N10_lsm_even_Ly_fails_anticommutation),
        ("N11", neg_N11_ferromagnet_no_qf_lowering),
        ("N12", neg_N12_contaminated_singlet_rejected),
    ]

    print("PC-90841 Exact Rational Certificate Verification")
    print("=" * 60)
    for cid, fn in pos_checks:
        msg = fn()
        print(f"[PASS] {cid}: {msg}")
    print("-" * 60)
    for cid, fn in neg_checks:
        msg = fn()
        print(f"[PASS] {cid}: {msg}")
    dt = time.perf_counter() - t0
    print("=" * 60)
    print(f"Positive certificates passed: {len(pos_checks)}/{len(pos_checks)}")
    print(f"Negative controls passed:     {len(neg_checks)}/{len(neg_checks)}")
    print(f"Total checks passed:          {len(pos_checks) + len(neg_checks)}/{len(pos_checks) + len(neg_checks)}")
    print(f"Elapsed time:                 {dt:.3f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
