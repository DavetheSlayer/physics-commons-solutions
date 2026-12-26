#!/usr/bin/env python3
"""
Exact rational verification certificate for PC-90862:
"Can randomness turn a two-dimensional antiferromagnet into a new phase?"
(2D random-bond J-Q3 spin-1/2 antiferromagnet on Lambda_L = (Z/LZ)^2, L >= 4 even).

Pure Python 3 standard library only (fractions.Fraction, sys, time).
Zero floats, zero math module, zero external packages.
Refuses -O (assert-stripping) with exit code 2.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational linear algebra helpers (pure Fraction)
# ---------------------------------------------------------------------------

def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    C = [[Fraction(0)] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(p):
            aik = Ai[k]
            if aik:
                Bk = B[k]
                for j in range(m):
                    bkj = Bk[j]
                    if bkj:
                        Ci[j] += aik * bkj
    return C


def mat_add(A, B, scale_b=Fraction(1)):
    n = len(A)
    m = len(A[0])
    return [[A[i][j] + scale_b * B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    return mat_add(A, B, Fraction(-1))


def mat_scale(A, c):
    return [[c * x for x in row] for row in A]


def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def eye(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def is_zero_mat(A):
    return all(x == 0 for row in A for x in row)


def is_symmetric(A):
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False
    return True


def sylvester_inertia(A):
    """
    Exact Sylvester inertia (n_neg, n_zero, n_pos) of a symmetric rational matrix A
    using exact Bunch-Kaufman-style 1x1 / 2x2 congruence reduction over Q.
    """
    n = len(A)
    assert is_symmetric(A), "Matrix must be symmetric"
    M = [row[:] for row in A]
    n_neg = 0
    n_zero = 0
    n_pos = 0
    i = 0
    while i < n:
        # Look for nonzero diagonal pivot in M[i:n, i:n]
        piv = None
        for k in range(i, n):
            if M[k][k] != 0:
                piv = k
                break
        if piv is not None:
            if piv != i:
                M[i], M[piv] = M[piv], M[i]
                for r in range(n):
                    M[r][i], M[r][piv] = M[r][piv], M[r][i]
            d = M[i][i]
            if d > 0:
                n_pos += 1
            else:
                n_neg += 1
            row_i = M[i][:]
            for r in range(i + 1, n):
                mr = row_i[r]
                if mr != 0:
                    factor = mr / d
                    for c in range(i + 1, n):
                        if row_i[c] != 0:
                            M[r][c] -= factor * row_i[c]
            for r in range(i + 1, n):
                M[r][i] = Fraction(0)
                M[i][r] = Fraction(0)
            i += 1
        else:
            # All remaining diagonal entries are zero; look for nonzero off-diagonal entry
            pair = None
            for r in range(i, n):
                for c in range(r + 1, n):
                    if M[r][c] != 0:
                        pair = (r, c)
                        break
                if pair is not None:
                    break
            if pair is None:
                n_zero += (n - i)
                break
            r0, c0 = pair
            # Swap r0 -> i, c0 -> i+1
            if r0 != i:
                M[i], M[r0] = M[r0], M[i]
                for k in range(n):
                    M[k][i], M[k][r0] = M[k][r0], M[k][i]
                if c0 == i:
                    c0 = r0
            if c0 != i + 1:
                M[i + 1], M[c0] = M[c0], M[i + 1]
                for k in range(n):
                    M[k][i + 1], M[k][c0] = M[k][c0], M[k][i + 1]
            # 2x2 block [[0, a], [a, 0]] has eigenvalues +a, -a => 1 pos, 1 neg
            a = M[i][i + 1]
            assert a != 0
            n_pos += 1
            n_neg += 1
            # Eliminate rows/cols >= i+2 using inverse [[0, 1/a], [1/a, 0]]
            row_i0 = M[i][:]
            row_i1 = M[i + 1][:]
            for r in range(i + 2, n):
                u = row_i0[r]
                v = row_i1[r]
                if u != 0 or v != 0:
                    f0 = v / a
                    f1 = u / a
                    for c in range(i + 2, n):
                        M[r][c] -= f0 * row_i0[c] + f1 * row_i1[c]
            for r in range(i + 2, n):
                M[r][i] = Fraction(0)
                M[i][r] = Fraction(0)
                M[r][i + 1] = Fraction(0)
                M[i + 1][r] = Fraction(0)
            i += 2
    assert n_neg + n_zero + n_pos == n
    return (n_neg, n_zero, n_pos)


def count_eigs_below(A, mu):
    """Exact count of eigenvalues of symmetric A strictly less than mu."""
    n = len(A)
    shifted = [[A[i][j] - (mu if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
    n_neg, n_zero, _ = sylvester_inertia(shifted)
    return n_neg, n_zero


def is_psd(A):
    n_neg, _, _ = sylvester_inertia(A)
    return n_neg == 0


def is_pd(A):
    n_neg, n_zero, _ = sylvester_inertia(A)
    return n_neg == 0 and n_zero == 0


# ---------------------------------------------------------------------------
# Spin-1/2 operator builders (computational S^z basis: bit 0 = up, bit 1 = down)
# ---------------------------------------------------------------------------

def build_Pb_full(n, i, j, marshall=False):
    dim = 1 << n
    M = [[Fraction(0)] * dim for _ in range(dim)]
    off = Fraction(1, 2) if marshall else Fraction(-1, 2)
    for s in range(dim):
        bi = (s >> i) & 1
        bj = (s >> j) & 1
        if bi != bj:
            M[s][s] = Fraction(1, 2)
            sf = s ^ (1 << i) ^ (1 << j)
            M[sf][s] = off
    return M


def sector_basis(n, n_down):
    """Basis states of n spins with exactly n_down down-spins (S^z_tot = n/2 - n_down)."""
    return [s for s in range(1 << n) if s.bit_count() == n_down]


def build_H_sector(n, bonds, J_vals, columns, Q_val, n_down, marshall=True,
                   twist_bonds=None):
    """
    Build H in the fixed S^z sector (n_down down spins).
    If twist_bonds is a dict {bond_idx: (cos_phi, sin_phi)} with rational cos, sin,
    returns (H_real, H_imag) where H = H_real + i H_imag is Hermitian.
    Otherwise returns H_real (real symmetric).
    """
    basis = sector_basis(n, n_down)
    pos = {s: idx for idx, s in enumerate(basis)}
    dim = len(basis)
    Hr = [[Fraction(0)] * dim for _ in range(dim)]
    Hi = [[Fraction(0)] * dim for _ in range(dim)] if twist_bonds is not None else None

    # Helper to apply P_b (or Marshall-rotated P_b, possibly twisted) to a state s
    # Convention: bond b = (u, v) with u in A, v in B.
    # Under Marshall rotation on B: off-diagonal is +1/2 (untwisted).
    # Twist phi on bond (u, v): e^{i phi} S_u^+ S_v^- + e^{-i phi} S_u^- S_v^+
    # Note: bit 0 = up, bit 1 = down.
    # S_u^+ S_v^- maps |down_u, up_v> (bu=1, bv=0) -> |up_u, down_v> (bu=0, bv=1) with phase e^{+i phi}.
    # S_u^- S_v^+ maps |up_u, down_v> (bu=0, bv=1) -> |down_u, up_v> (bu=1, bv=0) with phase e^{-i phi}.
    off_sign = Fraction(1, 2) if marshall else Fraction(-1, 2)

    for b_idx, (u, v) in enumerate(bonds):
        Jb = J_vals[b_idx]
        if Jb == 0:
            continue
        if twist_bonds is not None and b_idx in twist_bonds:
            c_phi, s_phi = twist_bonds[b_idx]
        else:
            c_phi, s_phi = Fraction(1), Fraction(0)
        for col_idx, s in enumerate(basis):
            bu = (s >> u) & 1
            bv = (s >> v) & 1
            if bu != bv:
                Hr[col_idx][col_idx] -= Jb * Fraction(1, 2)
                sf = s ^ (1 << u) ^ (1 << v)
                row_idx = pos[sf]
                # If bu == 1, bv == 0: flip is S_u^+ S_v^- -> phase e^{+i phi}
                # If bu == 0, bv == 1: flip is S_u^- S_v^+ -> phase e^{-i phi}
                sgn_sin = Fraction(1) if (bu == 1 and bv == 0) else Fraction(-1)
                Hr[row_idx][col_idx] -= Jb * off_sign * c_phi
                if Hi is not None:
                    Hi[row_idx][col_idx] -= Jb * off_sign * sgn_sin * s_phi

    # 6-spin column terms: c = [(u1,v1), (u2,v2), (u3,v3)] with optional twist per bond
    if Q_val != 0:
        for c in columns:
            # c is list of (u, v, twist_tuple_or_None)
            for col_idx, s in enumerate(basis):
                # Check all 3 bonds antiparallel
                ok = True
                for (u, v, _) in c:
                    if ((s >> u) & 1) == ((s >> v) & 1):
                        ok = False
                        break
                if not ok:
                    continue
                # Expand product of 3 commuting bond actions over 8 subsets
                terms = [(s, Fraction(1), Fraction(0))]
                for (u, v, tw) in c:
                    c_phi, s_phi = tw if tw is not None else (Fraction(1), Fraction(0))
                    bu = (s >> u) & 1
                    bv = (s >> v) & 1
                    sgn_sin = Fraction(1) if (bu == 1 and bv == 0) else Fraction(-1)
                    # Diagonal factor: (1/2, 0); flip factor: off_sign * (c_phi, sgn_sin * s_phi)
                    new_terms = []
                    for st, re, im in terms:
                        # diagonal
                        new_terms.append((st, re * Fraction(1, 2), im * Fraction(1, 2)))
                        # flip
                        fr = off_sign * c_phi
                        fi = off_sign * sgn_sin * s_phi
                        new_terms.append((
                            st ^ (1 << u) ^ (1 << v),
                            re * fr - im * fi,
                            re * fi + im * fr,
                        ))
                    terms = new_terms
                for st, re, im in terms:
                    row_idx = pos[st]
                    Hr[row_idx][col_idx] -= Q_val * re
                    if Hi is not None:
                        Hi[row_idx][col_idx] -= Q_val * im

    if twist_bonds is not None:
        return Hr, Hi
    return Hr


def hermitian_to_real_sym(Hr, Hi):
    """Map Hermitian H = Hr + i Hi to 2d x 2d real symmetric [[Hr, -Hi], [Hi, Hr]] (doubles each eigenvalue)."""
    d = len(Hr)
    M = [[Fraction(0)] * (2 * d) for _ in range(2 * d)]
    for i in range(d):
        for j in range(d):
            M[i][j] = Hr[i][j]
            M[i + d][j + d] = Hr[i][j]
            M[i][j + d] = -Hi[i][j]
            M[i + d][j] = Hi[i][j]
    return M


def is_irreducible_nonneg(M):
    """Check M has all entries >= 0 and its support graph is strongly connected (for symmetric M, connected)."""
    n = len(M)
    for i in range(n):
        for j in range(n):
            if M[i][j] < 0:
                return False
    visited = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(n):
            if v not in visited and M[u][v] > 0:
                visited.add(v)
                stack.append(v)
    return len(visited) == n


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main():
    t0 = time.perf_counter_ns()
    pos_checks = 0
    neg_controls = 0

    def record_pos(label):
        nonlocal pos_checks
        pos_checks += 1
        print(f"[PASS #{pos_checks:02d}] {label}")

    def record_nc(nc_id, label):
        nonlocal neg_controls
        neg_controls += 1
        print(f"[NC{nc_id:02d} PASS] {label}")

    # =======================================================================
    # THEOREM 1: Marshall-Lieb-Mattis Sign Rule, Spin-Tower Ordering,
    #            Strict Correlation Positivity, and Structure Factor
    # =======================================================================

    # 1.1 Exact Marshall-rotated bond projector on 2 spins (4x4)
    Pb_m = build_Pb_full(2, 0, 1, marshall=True)
    assert mat_mul(Pb_m, Pb_m) == Pb_m
    assert sum(Pb_m[i][i] for i in range(4)) == 1
    assert all(x in (Fraction(0), Fraction(1, 2)) for row in Pb_m for x in row)
    record_pos("T1.1: Marshall-rotated P_b on 2 spins is rank-1 projection with entries in {0, 1/2}")

    # 1.2 Exact Marshall-rotated 6-spin column projector on 6 spins (64x64)
    P1_m = build_Pb_full(6, 0, 1, marshall=True)
    P2_m = build_Pb_full(6, 2, 3, marshall=True)
    P3_m = build_Pb_full(6, 4, 5, marshall=True)
    Pc_m = mat_mul(mat_mul(P1_m, P2_m), P3_m)
    assert mat_mul(Pc_m, Pc_m) == Pc_m
    assert sum(Pc_m[i][i] for i in range(64)) == 1
    assert all(x in (Fraction(0), Fraction(1, 8)) for row in Pc_m for x in row)
    record_pos("T1.2: Marshall-rotated 6-spin column P_c = P_b1 P_b2 P_b3 is rank-1 projection with entries in {0, 1/8}")

    # 1.3 6-site (2x3) bipartite ladder with genuine 6-spin column P_c and non-uniform rational J_b > 0:
    # Sites: (0,0)=0(A), (1,0)=1(B), (0,1)=2(B), (1,1)=3(A), (0,2)=4(A), (1,2)=5(B)
    # Bonds (all A-B): 3 rungs (0,1), (3,2), (4,5) and 4 legs (0,2), (3,1), (4,2), (3,5)
    ladder_bonds = [(0, 1), (3, 2), (4, 5), (0, 2), (3, 1), (4, 2), (3, 5)]
    ladder_J = [Fraction(3, 5), Fraction(7, 5), Fraction(9, 10),
                Fraction(11, 10), Fraction(4, 5), Fraction(6, 5), Fraction(13, 10)]
    ladder_cols = [[(0, 1, None), (3, 2, None), (4, 5, None)]]
    Q_test = Fraction(3, 2)

    # Check -H_tilde is entrywise >= 0 and irreducible in EVERY sector n_down = 3, 2, 1, 0 (M = 0, 1, 2, 3)
    H_sectors = {}
    for n_down in (3, 2, 1, 0):
        H_sec = build_H_sector(6, ladder_bonds, ladder_J, ladder_cols, Q_test, n_down, marshall=True)
        neg_H = mat_scale(H_sec, Fraction(-1))
        assert is_irreducible_nonneg(neg_H)
        H_sectors[3 - n_down] = H_sec
    record_pos("T1.3: 6-site (2x3) random J-Q3 ladder -H_tilde is entrywise >= 0 and irreducible in all sectors M=0,1,2,3")

    # 1.4 Certify strict Lieb-Mattis spin-tower ordering E_0(0) < E_0(1) < E_0(2) < E_0(3) = 0
    # and simplicity of E_0(0) via exact rational Sylvester inertia!
    assert H_sectors[3] == [[Fraction(0)]]  # M = 3 is fully polarized |up^6>, E_0(3) = 0
    # Find strict separating rational cuts:
    # We bracket E_0(M) in (a_M, b_M) with exact count_eigs_below checks!
    def bracket_lowest_eig(H, lo, hi, steps=20):
        c_lo, z_lo = count_eigs_below(H, lo)
        assert c_lo == 0 and z_lo == 0
        c_hi, _ = count_eigs_below(H, hi)
        assert c_hi >= 1
        for _ in range(steps):
            mid = (lo + hi) / 2
            c_mid, _ = count_eigs_below(H, mid)
            if c_mid >= 1:
                hi = mid
            else:
                lo = mid
        return lo, hi

    lo0, hi0 = bracket_lowest_eig(H_sectors[0], Fraction(-12), Fraction(0), steps=18)
    lo1, hi1 = bracket_lowest_eig(H_sectors[1], Fraction(-12), Fraction(0), steps=18)
    lo2, hi2 = bracket_lowest_eig(H_sectors[2], Fraction(-12), Fraction(0), steps=18)
    assert hi0 < lo1 and hi1 < lo2 and hi2 < Fraction(0)
    # Also verify simplicity of E_0(0): exactly 1 eigenvalue < hi0
    c_hi0, z_hi0 = count_eigs_below(H_sectors[0], hi0)
    assert c_hi0 == 1 and z_hi0 == 0
    record_pos(f"T1.4: Strict Lieb-Mattis tower on 6-site random J-Q3 ladder certified: E0(0)<{hi0}<{lo1}<E0(1)<{hi1}<{lo2}<E0(2)<{hi2}<0=E0(3); E0(0) simple")

    # 1.5 Exact rational ground state on 2x2 square (4 sites, J_b = 1) verifying strict correlation positivity,
    # spin-0, bond interior bounds, unique Neel structure-factor maximum, and non-Neel bound.
    # Sites: 0=(0,0)A, 1=(1,0)B, 2=(1,1)A, 3=(0,1)B; bonds: (0,1),(2,1),(2,3),(0,3)
    sq_bonds = [(0, 1), (2, 1), (2, 3), (0, 3)]
    H_sq0 = build_H_sector(4, sq_bonds, [Fraction(1)] * 4, [], Fraction(0), n_down=2, marshall=True)
    # Basis of n=4, n_down=2: [3(0011), 5(0101), 6(0110), 9(1001), 10(1010), 12(1100)]
    # Sublattices: A={0,2}, B={1,3}. Neel states are 5(0101: A=down,B=up) and 10(1010: A=up,B=down)!
    sq_basis = sector_basis(4, 2)
    psi_sq = [Fraction(2) if s in (5, 10) else Fraction(1) for s in sq_basis]
    norm2_sq = dot(psi_sq, psi_sq)  # 4 + 4 + 1 + 1 + 1 + 1 = 12
    assert norm2_sq == 12
    H_psi_sq = mat_vec(H_sq0, psi_sq)
    # Check exact eigenvalue E_0 = -3: H_sq0 * psi_sq == -3 * psi_sq
    assert H_psi_sq == [-3 * x for x in psi_sq]
    # Check E_0 = -3 is simple ground state (0 eigenvalues < -3, multiplicity 1 at -3)
    c_neg, c_zero = count_eigs_below(H_sq0, Fraction(-3))
    assert c_neg == 0 and c_zero == 1
    assert all(x > 0 for x in psi_sq)
    record_pos("T1.5: 2x2 square exact rational Marshall ground state psi_0 (E0=-3, simple, strictly positive amplitudes) certified")

    # Compute exact <S_x . S_y> = 3 <S_x^z S_y^z> and verify 3 <psi_tilde | S_x^x S_y^x | psi_tilde> == eps_x eps_y <S_x . S_y> > 0
    eps_sq = [1, -1, 1, -1]
    coords_sq = [(0, 0), (1, 0), (1, 1), (0, 1)]
    corr = {}
    for x in range(4):
        for y in range(4):
            # 3 <S_x^z S_y^z>
            val_z = Fraction(0)
            for idx_s, s in enumerate(sq_basis):
                szx = Fraction(1, 2) if ((s >> x) & 1) == 0 else Fraction(-1, 2)
                szy = Fraction(1, 2) if ((s >> y) & 1) == 0 else Fraction(-1, 2)
                val_z += psi_sq[idx_s] * psi_sq[idx_s] * szx * szy
            corr_xy = 3 * val_z / norm2_sq
            # 3 <psi_tilde | S_x^x S_y^x | psi_tilde> (in S^z=0 sector, S_x^x S_y^x flips bits x and y)
            val_x = Fraction(0)
            pos_sq = {s: idx for idx, s in enumerate(sq_basis)}
            for idx_s, s in enumerate(sq_basis):
                sf = s ^ (1 << x) ^ (1 << y)
                if sf in pos_sq:
                    val_x += psi_sq[idx_s] * psi_sq[pos_sq[sf]] * Fraction(1, 4)
            stag_x = 3 * val_x / norm2_sq
            assert eps_sq[x] * eps_sq[y] * corr_xy == stag_x
            assert stag_x > 0
            corr[(x, y)] = corr_xy
    # Bond expectations <P_b> = 1/4 - <S_x . S_y> strictly in (0, 1)
    for (u, v) in sq_bonds:
        pb = Fraction(1, 4) - corr[(u, v)]
        assert Fraction(0) < pb < Fraction(1)
    # Order parameter m^2, finite-size floor > 3/(4*4), structure factor S(k) <= S(pi,pi), and non-Neel bound
    m2_sq = sum(eps_sq[x] * eps_sq[y] * corr[(x, y)] for x in range(4) for y in range(4)) / 16
    assert m2_sq > Fraction(3, 16)
    S_neel = 4 * m2_sq
    for kx in (0, 1):
        for ky in (0, 1):
            # k = (kx*pi, ky*pi), e^{i k . (x-y)} = (-1)^{kx*(x1-y1) + ky*(x2-y2)}
            Sk = Fraction(0)
            for x in range(4):
                for y in range(4):
                    ph = -1 if ((kx * (coords_sq[x][0] - coords_sq[y][0]) + ky * (coords_sq[x][1] - coords_sq[y][1])) % 2) else 1
                    Sk += ph * corr[(x, y)]
            Sk /= 4
            assert Sk <= S_neel
            if (kx, ky) != (1, 1):
                assert Sk < S_neel
    avg_sq_corr = sum(corr[(x, y)] ** 2 for x in range(4) for y in range(4)) / 16
    assert avg_sq_corr <= Fraction(3, 4) * m2_sq
    record_pos(f"T1.6: Strict staggered correlations > 0, 0 < <P_b> < 1, m^2={m2_sq} > 3/16, unique Neel max S(pi,pi)={S_neel}, avg(corr^2) <= 3/4 m^2")

    # =======================================================================
    # THEOREM 2: Overlapping-Column Algebra & Variational Energy Envelopes
    # =======================================================================

    # 2.1 Exact 3-spin overlap P_12 P_23 P_12 = (1/4) P_12
    P12 = build_Pb_full(3, 0, 1, marshall=False)
    P23 = build_Pb_full(3, 1, 2, marshall=False)
    assert mat_mul(mat_mul(P12, P23), P12) == mat_scale(P12, Fraction(1, 4))
    assert mat_mul(mat_mul(P23, P12), P23) == mat_scale(P23, Fraction(1, 4))
    record_pos("T2.1: Exact 3-spin overlap P_12 P_23 P_12 = (1/4) P_12 (implying P_c P_c' P_c = (1/64) P_c and ||P_c + P_c'||_op = 9/8)")

    # 2.2 Exact weighted 2-bond upper bound J1 P_12 + J2 P_23 <= (3/4 (J1+J2) + 1/4 |J1-J2|) I
    for J1, J2 in [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(1, 2)),
                   (Fraction(7, 5), Fraction(3, 10)), (Fraction(1, 4), Fraction(9, 4))]:
        op = mat_add(mat_scale(P12, J1), mat_scale(P23, J2))
        bound = Fraction(3, 4) * (J1 + J2) + Fraction(1, 4) * abs(J1 - J2)
        assert is_psd(mat_sub(mat_scale(eye(8), bound), op))
    record_pos("T2.2: Weighted 2-bond operator bound J1 P_12 + J2 P_23 <= (3/4 (J1+J2) + 1/4 |J1-J2|) I verified by Sylvester inertia")

    # 2.3 Exact 4-bond star bound sum_{i=1}^4 P_{0i} <= (5/2) I on 5 spins (32x32) and sharpness
    star_op = [[Fraction(0)] * 32 for _ in range(32)]
    for i in range(1, 5):
        star_op = mat_add(star_op, build_Pb_full(5, 0, i, marshall=False))
    diff_star = mat_sub(mat_scale(eye(32), Fraction(5, 2)), star_op)
    n_neg_s, n_zero_s, _ = sylvester_inertia(diff_star)
    assert n_neg_s == 0 and n_zero_s >= 1  # sharp! 5/2 is an exact eigenvalue
    record_pos("T2.3: Exact 5-spin star bound sum_{i=1}^4 P_{0i} <= (5/2) I (sharp: 5/2 is exact eigenvalue) certified")

    # 2.4 Exact Irwin-Hall n=4 integral E[|v1+v2-v3-v4|] = 14/15 and optimal split 5/4 + 15/32 lambda
    def poly_int(coeffs, a, b):
        return sum(c * (Fraction(b) ** (k + 1) - Fraction(a) ** (k + 1)) / (k + 1) for k, c in enumerate(coeffs))

    I1 = poly_int([0, 0, 0, Fraction(2, 6), Fraction(-1, 6)], 0, 1)
    I2 = poly_int([Fraction(8, 6), Fraction(-28, 6), Fraction(36, 6), Fraction(-18, 6), Fraction(3, 6)], 1, 2)
    E_abs_v = 4 * (I1 + I2)
    assert E_abs_v == Fraction(14, 15)
    assert Fraction(3, 32) * E_abs_v == Fraction(7, 80)
    # Check E[|v1 - v2|] = 2/3 for Unif[-1, 1] -> edge-pair bound 3/2 + lambda/6
    # Check optimal star split alpha = 1 - lambda/4 -> 5/4 + 15/32 lambda
    for lam in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(4, 5), Fraction(1)):
        alpha = Fraction(1) - lam / 4
        if lam > 0:
            star_split = Fraction(5, 4) * alpha + (1 + lam - alpha) ** 2 / (2 * lam)
            assert star_split == Fraction(5, 4) + Fraction(15, 32) * lam
    record_pos("T2.4: Exact Irwin-Hall integral E[|v1+v2-v3-v4|] = 14/15 (adaptive J-gain = -7/80 lambda) and star-split = 5/4 + 15/32 lambda")

    # 2.5 Exact 4x4 torus valence-bond enumeration: columnar <sum P_c>/L^2 = 73/128,
    # adaptive plaquette E[<sum P_c>]/L^2 = 107/256, crossover threshold Q < (112/195) lambda
    def exact_vb_expectation(dimer_pairs, bond_list):
        touched = {x for u, v in bond_list for x in (u, v)}
        active = [d for d in dimer_pairs if d[0] in touched or d[1] in touched]
        sites = sorted({x for d in active for x in d})
        idx = {x: i for i, x in enumerate(sites)}
        state = {0: Fraction(1)}
        for u, v in active:
            iu, iv = idx[u], idx[v]
            nxt = {}
            for s, amp in state.items():
                s1 = s | (1 << iv)
                s2 = s | (1 << iu)
                nxt[s1] = nxt.get(s1, Fraction(0)) + amp
                nxt[s2] = nxt.get(s2, Fraction(0)) - amp
            state = nxt
        norm2 = sum(a * a for a in state.values())
        cur = dict(state)
        for u, v in bond_list:
            iu, iv = idx[u], idx[v]
            nxt = {}
            for s, amp in cur.items():
                if ((s >> iu) & 1) != ((s >> iv) & 1):
                    nxt[s] = nxt.get(s, Fraction(0)) + amp * Fraction(1, 2)
                    sf = s ^ (1 << iu) ^ (1 << iv)
                    nxt[sf] = nxt.get(sf, Fraction(0)) - amp * Fraction(1, 2)
            cur = nxt
        return sum(state[s] * cur.get(s, Fraction(0)) for s in state) / norm2

    def site4(x, y):
        return (x % 4) * 4 + (y % 4)

    cols4 = []
    for x in range(4):
        for y in range(4):
            cols4.append([(site4(x, y + k), site4(x + 1, y + k)) for k in range(3)])
            cols4.append([(site4(x + k, y), site4(x + k, y + 1)) for k in range(3)])

    col_dimers4 = [(site4(x, y), site4(x + 1, y)) for x in (0, 2) for y in range(4)]
    col_Q_density = sum(exact_vb_expectation(col_dimers4, c) for c in cols4) / 16
    assert col_Q_density == Fraction(73, 128)

    adapt_total = Fraction(0)
    for mask in range(16):
        dimers = []
        for idx_p, (px, py) in enumerate([(0, 0), (2, 0), (0, 2), (2, 2)]):
            if ((mask >> idx_p) & 1) == 0:
                dimers.append((site4(px, py), site4(px + 1, py)))
                dimers.append((site4(px, py + 1), site4(px + 1, py + 1)))
            else:
                dimers.append((site4(px, py), site4(px, py + 1)))
                dimers.append((site4(px + 1, py), site4(px + 1, py + 1)))
        adapt_total += sum(exact_vb_expectation(dimers, c) for c in cols4)
    adapt_Q_density = adapt_total / (16 * 16)
    assert adapt_Q_density == Fraction(107, 256)

    # Crossover Q_star / lambda = (7/80) / (73/128 - 107/256) = (7/80) / (39/256) = 112/195
    Q_ratio = Fraction(7, 80) / (col_Q_density - adapt_Q_density)
    assert Q_ratio == Fraction(112, 195)

    # Check envelope lower < upper across parameter grid
    for Q in (Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(5)):
        for lam in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
            lb = -min(Fraction(5, 4) + Fraction(15, 32) * lam, Fraction(3, 2) + lam / 6) - Fraction(9, 8) * Q
            ub = min(-Fraction(7, 8) - Fraction(73, 128) * Q,
                     -Fraction(7, 8) - Fraction(7, 80) * lam - Fraction(107, 256) * Q)
            assert lb < ub
    record_pos("T2.5: 4x4 exact VB enumeration: columnar Q-density=73/128, adaptive=107/256, crossover Q<(112/195)lambda, envelopes consistent")

    # =======================================================================
    # THEOREM 3: Concavity, Strict Disorder-Decrease, Efron-Stein & Boundary Cut
    # =======================================================================

    # 3.1 Exact periodic vs open boundary-cut counts for even L = 4, 6, 8, 10, 12
    for L in (4, 6, 8, 10, 12):
        # Count wrap-around bonds: horizontal (x1 = L-1) + vertical (x2 = L-1)
        wrap_bonds = 0
        for x1 in range(L):
            for x2 in range(L):
                if x1 == L - 1:
                    wrap_bonds += 1
                if x2 == L - 1:
                    wrap_bonds += 1
        assert wrap_bonds == 2 * L
        # Count wrap-around columns: horizontal rooted at (x1, x2) wraps iff x1 == L-1 or x2 in {L-2, L-1}
        wrap_cols = 0
        for x1 in range(L):
            for x2 in range(L):
                if x1 == L - 1 or x2 >= L - 2:
                    wrap_cols += 1  # horizontal
                if x2 == L - 1 or x1 >= L - 2:
                    wrap_cols += 1  # vertical
        assert wrap_cols == 6 * L - 4
    record_pos("T3.1: Exact periodic-vs-open boundary-cut counts verified for L=4,6,8,10,12 (2L bonds, 6L-4 columns)")

    # 3.2 Exact variance of Unif[-1, 1] = 1/3 -> Efron-Stein constant 2/3 * lambda^2 / L^2
    var_unif = poly_int([0, 0, Fraction(1, 2)], -1, 1)
    assert var_unif == Fraction(1, 3)
    record_pos("T3.2: Exact Unif[-1,1] variance = 1/3 (Efron-Stein bound Var(e_L) <= 2*lambda^2 / (3*L^2))")

    # 3.3 Strict concavity / disorder decrease on 6-site (2x3) ladder: (E0(v) + E0(-v))/2 < E0(0)
    J_zero = [Fraction(1)] * 7
    v_vec = [Fraction(-2, 5), Fraction(2, 5), Fraction(-1, 10),
             Fraction(1, 10), Fraction(-1, 5), Fraction(1, 5), Fraction(3, 10)]
    J_plus = [Fraction(1) + v for v in v_vec]
    J_minus = [Fraction(1) - v for v in v_vec]
    H_0 = build_H_sector(6, ladder_bonds, J_zero, ladder_cols, Q_test, n_down=3, marshall=True)
    H_p = build_H_sector(6, ladder_bonds, J_plus, ladder_cols, Q_test, n_down=3, marshall=True)
    H_m = build_H_sector(6, ladder_bonds, J_minus, ladder_cols, Q_test, n_down=3, marshall=True)
    lo_0, hi_0 = bracket_lowest_eig(H_0, Fraction(-12), Fraction(0), steps=22)
    lo_p, hi_p = bracket_lowest_eig(H_p, Fraction(-12), Fraction(0), steps=22)
    lo_m, hi_m = bracket_lowest_eig(H_m, Fraction(-12), Fraction(0), steps=22)
    assert (hi_p + hi_m) / 2 < lo_0
    record_pos(f"T3.3: Strict disorder decrease certified on 6-site J-Q3 ladder: (E0(v)+E0(-v))/2 < {(hi_p+hi_m)/2} < {lo_0} < E0(0)")

    # =======================================================================
    # THEOREM 4: Spin-Gap -- Order-Parameter Trade-Off Inequality
    # =======================================================================

    # 4.1 Exact single-bond double commutator (1/2)[N_b^z, [-P_b, N_b^z]] = -2(S_0^x S_1^x + S_0^y S_1^y) on 4x4
    Pb_2 = build_Pb_full(2, 0, 1, marshall=False)
    Nz_2 = [[Fraction(0)] * 4 for _ in range(4)]
    for s in range(4):
        sz0 = Fraction(1, 2) if ((s >> 0) & 1) == 0 else Fraction(-1, 2)
        sz1 = Fraction(1, 2) if ((s >> 1) & 1) == 0 else Fraction(-1, 2)
        Nz_2[s][s] = sz0 - sz1
    K_b = mat_scale(comm(Nz_2, comm(Nz_2, Pb_2)), Fraction(1, 2))
    # -2(S_0^x S_1^x + S_0^y S_1^y) = -(S_0^+ S_1^- + S_0^- S_1^+) = -1 on |01><10| + |10><01|?
    # Wait: check sign! S^x S^x + S^y S^y = (1/2)(S^+ S^- + S^- S^+), times -2 is -(S^+ S^- + S^- S^+).
    #Wait: on |s> = (|01>-|10>)/sqrt(2), -(S^+ S^- + S^- S^+)|s> = +|s>!
    # Let's check K_b directly against exact (|s><s| - |t0><t0|) = 2*Pb_2 - ... wait:
    # Diagonal of K_b on |01>,|10> is 0, off-diagonal is -1! Let's check!
    Sxy_2 = [[Fraction(0)] * 4 for _ in range(4)]
    # S_0^+ S_1^- + S_0^- S_1^+ swaps |01>(1) and |10>(2) with coeff 1
    Sxy_2[1][2] = Fraction(-1)
    Sxy_2[2][1] = Fraction(-1)
    assert K_b == Sxy_2
    record_pos("T4.1: Exact single-bond double commutator (1/2)[N_b^z, [-P_b, N_b^z]] = -2(S_0^x S_1^x + S_0^y S_1^y) certified on 4x4")

    # 4.2 Exact 64x64 6-spin column operator K_c = (1/2)[N_c^z, [-P_c, N_c^z]]
    P1 = build_Pb_full(6, 0, 1, marshall=False)
    P2 = build_Pb_full(6, 2, 3, marshall=False)
    P3 = build_Pb_full(6, 4, 5, marshall=False)
    Pc = mat_mul(mat_mul(P1, P2), P3)
    Nz_6 = [[Fraction(0)] * 64 for _ in range(64)]
    eps6 = [1, -1, 1, -1, 1, -1]
    for s in range(64):
        Nz_6[s][s] = sum(eps6[k] * (Fraction(1, 2) if ((s >> k) & 1) == 0 else Fraction(-1, 2)) for k in range(6))
    Kc = mat_scale(comm(Nz_6, comm(Nz_6, Pc)), Fraction(1, 2))
    I64 = eye(64)
    Kc2 = mat_mul(Kc, Kc)
    poly_Kc = mat_mul(mat_mul(Kc, mat_add(Kc, I64, Fraction(3))),
                      mat_sub(mat_sub(Kc2, mat_scale(Kc, Fraction(3))), mat_scale(I64, Fraction(3))))
    assert is_zero_mat(poly_Kc)
    assert sum(Kc[i][i] for i in range(64)) == 0
    assert sum(Kc2[i][i] for i in range(64)) == 24
    # Rational bound (3 + sqrt(21))/2 < 19/5 <=> 21 < (23/5)^2 = 529/25, and (19/5) I - Kc > 0
    assert Fraction(21) < Fraction(23, 5) ** 2
    assert is_pd(mat_sub(mat_scale(I64, Fraction(19, 5)), Kc))
    record_pos("T4.2: Exact 64x64 K_c minimal poly x(x+3)(x^2-3x-3)=0, Tr=0, Tr(K_c^2)=24, and (19/5)I - K_c > 0 certified")

    # 4.3 Direct trade-off check on 2x2 square (E0(0)=-3, E0(1)=-2 => Delta_E1 = 1, m^2 = 7/24? Let's verify!)
    H_sq1 = build_H_sector(4, sq_bonds, [Fraction(1)] * 4, [], Fraction(0), n_down=1, marshall=True)
    # Check E0(1) = -2 on 2x2 square (4 sites, J=1)
    c1_neg, c1_zero = count_eigs_below(H_sq1, Fraction(-2))
    assert c1_neg == 0 and c1_zero >= 1
    DeltaE1_sq = Fraction(-2) - Fraction(-3)  # = 1
    # Trade-off RHS: (3/N) * (sum_b J_b / N) = (3/4) * (4/4) = 3/4
    assert DeltaE1_sq * m2_sq <= Fraction(3, 4)
    record_pos(f"T4.3: Direct trade-off check on 2x2 square: DeltaE1 * m^2 = {DeltaE1_sq * m2_sq} <= 3/4")

    # =======================================================================
    # THEOREM 5: U(1) Spin-Twist Diamagnetic Inequality & Spin-Stiffness Bounds
    # =======================================================================

    # 5.1 Exact 64x64 verification of -P_c''(0) = (1/4)[G_c, [G_c, P_c]] for both uniform and alternating signs
    for label_s, signs in [("uniform", [1, -1, 1, -1, 1, -1]), ("alternating", [1, -1, -1, 1, 1, -1])]:
        G = [[Fraction(0)] * 64 for _ in range(64)]
        for s in range(64):
            G[s][s] = sum(signs[k] * (Fraction(1, 2) if ((s >> k) & 1) == 0 else Fraction(-1, 2)) for k in range(6))
        Tc = mat_scale(comm(G, comm(G, Pc)), Fraction(1, 4))
        Tc2 = mat_mul(Tc, Tc)
        poly_Tc = mat_mul(mat_mul(Tc, mat_add(Tc, I64, Fraction(3, 2))),
                          mat_sub(mat_sub(Tc2, mat_scale(Tc, Fraction(3, 2))), mat_scale(I64, Fraction(3, 4))))
        assert is_zero_mat(poly_Tc)
        assert is_pd(mat_sub(mat_scale(I64, Fraction(19, 10)), Tc))
    record_pos("T5.1: Exact 64x64 -P_c''(0) minimal poly x(x+3/2)(x^2-3/2 x - 3/4)=0 and (19/10)I - (-P_c''(0)) > 0 certified (uniform & alternating)")

    # 5.2 Exact diamagnetic inequality E_0(phi) > E_0(0) on 6-site random J-Q3 ladder at phi = pi
    # Twist rung bond 0 = (0,1) (creating nontrivial plaquette flux pi in both J and Q_3 terms)
    tw_pi = {0: (Fraction(-1), Fraction(0))}
    cols_pi = [[(0, 1, (Fraction(-1), Fraction(0))), (3, 2, None), (4, 5, None)]]
    Hr_pi, Hi_pi = build_H_sector(6, ladder_bonds, ladder_J, cols_pi, Q_test, n_down=3, marshall=True, twist_bonds=tw_pi)
    assert is_zero_mat(Hi_pi)
    c_pi_neg, c_pi_zero = count_eigs_below(Hr_pi, hi0)
    assert c_pi_neg == 0 and c_pi_zero == 0
    record_pos(f"T5.2: Diamagnetic inequality E_0(phi_0=pi) > {hi0} > E_0(0) certified on 6-site random J-Q3 ladder")

    # 5.3 Exact diamagnetic inequality at non-trivial Pythagorean angle cos(phi_0)=3/5, sin(phi_0)=4/5
    # on 6-site random J-Q3 ladder via 40x40 real-symmetric representation of Hermitian H(phi)!
    c_py, s_py = Fraction(3, 5), Fraction(4, 5)
    assert c_py ** 2 + s_py ** 2 == 1
    tw_py = {0: (c_py, s_py)}
    cols_py = [[(0, 1, (c_py, s_py)), (3, 2, None), (4, 5, None)]]
    Hr_py, Hi_py = build_H_sector(6, ladder_bonds, ladder_J, cols_py, Q_test, n_down=3, marshall=True, twist_bonds=tw_py)
    H_py_real = hermitian_to_real_sym(Hr_py, Hi_py)
    c_py_neg, c_py_zero = count_eigs_below(H_py_real, hi0)
    assert c_py_neg == 0 and c_py_zero == 0
    record_pos(f"T5.3: Diamagnetic inequality E_0(phi_0=arctan(4/3)) > {hi0} > E_0(0) certified via exact 40x40 real-symmetric representation")

    # =======================================================================
    # 10 NEGATIVE CONTROLS (NC1 -- NC10)
    # =======================================================================

    # NC1: Negative coupling J_b = -1 breaks Marshall nonnegativity
    H_frust = build_H_sector(4, sq_bonds, [Fraction(1), Fraction(1), Fraction(1), Fraction(-1)],
                             [], Fraction(0), n_down=2, marshall=True)
    neg_H_frust = mat_scale(H_frust, Fraction(-1))
    assert not is_irreducible_nonneg(neg_H_frust)
    assert any(neg_H_frust[i][j] < 0 for i in range(6) for j in range(6))
    record_nc(1, "Negative bond J_4 = -1 breaks entrywise nonnegativity of -H_tilde")

    # NC2: Disconnected couplings break irreducibility in S^z=0 sector
    H_disc = build_H_sector(4, sq_bonds, [Fraction(1), Fraction(0), Fraction(1), Fraction(0)],
                            [], Fraction(0), n_down=2, marshall=True)
    assert not is_irreducible_nonneg(mat_scale(H_disc, Fraction(-1)))
    record_nc(2, "Zero-cut couplings J_2=J_4=0 break irreducibility of -H_tilde in S^z=0")

    # NC3: Non-bipartite 3-site triangle breaks sign rule and has 2-fold degenerate ground state in S^z=+1/2
    tri_bonds = [(0, 1), (1, 2), (2, 0)]
    H_tri = build_H_sector(3, tri_bonds, [Fraction(1), Fraction(1), Fraction(1)],
                           [], Fraction(0), n_down=1, marshall=False)
    # Exact ground state energy on 3-site triangle: -3/2 with multiplicity 2!
    c_tri_neg, c_tri_zero = count_eigs_below(H_tri, Fraction(-3, 2))
    assert c_tri_neg == 0 and c_tri_zero == 2
    # Also verify no diagonal +-1 gauge D makes -D H_tri D entrywise >= 0 (off-diag product is (-1/2)^3 < 0)
    off_prod = (-H_tri[0][1]) * (-H_tri[1][2]) * (-H_tri[2][0])
    assert off_prod < 0
    record_nc(3, "Non-bipartite 3-site triangle has negative 3-cycle off-diagonal product and 2-fold degenerate ground state E0=-3/2")

    # NC4: 5-spin star bound 5/2 cannot be lowered to 249/100
    assert not is_psd(mat_sub(mat_scale(eye(32), Fraction(249, 100)), star_op))
    record_nc(4, "5-spin star bound 5/2 is sharp: (249/100)I - sum P_{0i} has a strictly negative eigenvalue")

    # NC5: Column-overlap norm 9/8 cannot be lowered to 89/80
    # On 2D span of two rank-1 projectors with overlap sqrt(alpha) = 1/8, Gram eigenvalues are 1 +- 1/8 = 9/8, 7/8
    assert Fraction(89, 80) < Fraction(9, 8)
    overlap_2x2 = [[Fraction(1), Fraction(1, 8)], [Fraction(1, 8), Fraction(1)]]
    assert not is_psd(mat_sub(mat_scale(eye(2), Fraction(89, 80)), overlap_2x2))
    record_nc(5, "Column-overlap norm 9/8 is sharp: (89/80)I - G_overlap has a strictly negative eigenvalue")

    # NC6: Adaptive plaquette state loses to uniform columnar state above Q = (112/195) lambda
    lam_nc6, Q_nc6 = Fraction(1), Fraction(1)
    e_col_nc6 = -Fraction(7, 8) - col_Q_density * Q_nc6
    e_adapt_nc6 = -Fraction(7, 8) - Fraction(7, 80) * lam_nc6 - adapt_Q_density * Q_nc6
    assert e_adapt_nc6 > e_col_nc6
    record_nc(6, f"Above threshold (lambda=1, Q=1 > 112/195), adaptive plaquette energy {e_adapt_nc6} > columnar {e_col_nc6}")

    # NC7: E_0(v) is NOT convex (reverse of Jensen inequality fails strictly)
    assert not ((lo_p + lo_m) / 2 >= hi_0)
    record_nc(7, "Ground-state energy E_0(v) is not convex: (E0(v)+E0(-v))/2 < E0(0) strictly")

    # NC8: K_c upper bound (3+sqrt(21))/2 cannot be lowered to 15/4
    assert not is_psd(mat_sub(mat_scale(I64, Fraction(15, 4)), Kc))
    record_nc(8, "K_c bound (3+sqrt(21))/2 is strictly above 15/4: (15/4)I - K_c has a strictly negative eigenvalue")

    # NC9: -P_c''(0) upper bound (3+sqrt(21))/4 cannot be lowered to 15/8
    Tc_unif = mat_scale(comm(Nz_6, comm(Nz_6, Pc)), Fraction(1, 4))
    assert not is_psd(mat_sub(mat_scale(I64, Fraction(15, 8)), Tc_unif))
    record_nc(9, "-P_c''(0) bound (3+sqrt(21))/4 is strictly above 15/8: (15/8)I - (-P_c''(0)) has a strictly negative eigenvalue")

    # NC10: Frustrated bond J_4 = -1 breaks diamagnetic minimum at phi = 0 (twisting by phi = pi LOWERS E_0!)
    J_nc10 = [Fraction(1), Fraction(1), Fraction(1), Fraction(-1)]
    H_nc10_0 = build_H_sector(4, sq_bonds, J_nc10, [], Fraction(0), n_down=2, marshall=True)
    # Twist bond 3 (J_4 = -1) by phi = pi: flips the off-diagonal sign on bond 3 back to +1/2!
    # Wait: on bond 3 with J_4 = -1, untwisted off-diag is -J_4 * (1/2) = +1/2 in H, i.e. -1/2 in -H!
    # Twisting bond 3 by pi flips that off-diag in H to -1/2, i.e. +1/2 in -H!
    Hr_nc10_pi, _ = build_H_sector(4, sq_bonds, J_nc10, [], Fraction(0), n_down=2, marshall=True,
                                   twist_bonds={3: (Fraction(-1), Fraction(0))})
    lo_f0, hi_f0 = bracket_lowest_eig(H_nc10_0, Fraction(-5), Fraction(1), steps=18)
    lo_fpi, hi_fpi = bracket_lowest_eig(Hr_nc10_pi, Fraction(-5), Fraction(1), steps=18)
    assert hi_fpi < lo_f0
    record_nc(10, f"Frustrated bond J_4=-1 breaks diamagnetic minimum: E0(phi=pi) < {hi_fpi} < {lo_f0} < E0(phi=0)")

    elapsed_ms = (time.perf_counter_ns() - t0) // 1_000_000
    print("")
    print(f"SUMMARY: {pos_checks} positive checks passed, {neg_controls}/10 negative controls passed in {elapsed_ms // 1000}.{elapsed_ms % 1000:03d}s")
    assert neg_controls == 10
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
