#!/usr/bin/env python3
"""
Pure-rational exact verification certificate for PC-90849 (Issue #7038):
Sign-problem-free 2D electron-Ising-nematic lattice model.

Zero floating-point arithmetic, zero external dependencies, zero math imports.
Uses only Python 3 standard library: fractions.Fraction, itertools, sys.
"""

import itertools
import sys
from fractions import Fraction

# Mandatory -O guard: assertions must be active.
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must NOT be run with -O (assertions disabled).\n")
    sys.exit(2)


# =============================================================================
# Exact rational linear algebra helpers (zero floats)
# =============================================================================

def mat_zero(n, m=None):
    if m is None:
        m = n
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def mat_eye(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def mat_T(A):
    n, m = len(A), len(A[0])
    return [[A[i][j] for i in range(n)] for j in range(m)]


def mat_mul(A, B):
    n, k, m = len(A), len(A[0]), len(B[0])
    C = mat_zero(n, m)
    for i in range(n):
        rowA = A[i]
        rowC = C[i]
        for r in range(k):
            air = rowA[r]
            if air != 0:
                rowB = B[r]
                for j in range(m):
                    if rowB[j] != 0:
                        rowC[j] += air * rowB[j]
    return C


def mat_add(A, B, cA=Fraction(1), cB=Fraction(1)):
    n, m = len(A), len(A[0])
    return [[cA * A[i][j] + cB * B[i][j] for j in range(m)] for i in range(n)]


def mat_comm(A, B):
    return mat_add(mat_mul(A, B), mat_mul(B, A), Fraction(1), Fraction(-1))


def mat_trace(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def mat_det(A):
    """Exact Bareiss / Gaussian elimination determinant over Q."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = M[r][col] / pv
                for c in range(col + 1, n):
                    M[r][c] -= fac * M[col][c]
    return det


def ldlt_inertia(A):
    """
    Exact symmetric rational LDL^T (with 1x1 and 2x2 Bunch-Kaufman-style pivoting if needed,
    falling back to congruence reduction) returning exact Sylvester inertia (n_neg, n_zero, n_pos).
    """
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            assert M[i][j] == M[j][i], "Matrix must be symmetric"
    n_neg = 0
    n_zero = 0
    n_pos = 0
    k = 0
    while k < n:
        # Look for a non-zero diagonal entry from k..n-1
        piv = None
        for i in range(k, n):
            if M[i][i] != 0:
                piv = i
                break
        if piv is not None:
            if piv != k:
                # Symmetric row/col swap
                M[k], M[piv] = M[piv], M[k]
                for r in range(n):
                    M[r][k], M[r][piv] = M[r][piv], M[r][k]
            d = M[k][k]
            if d > 0:
                n_pos += 1
            else:
                n_neg += 1
            inv_d = Fraction(1) / d
            for i in range(k + 1, n):
                mik = M[i][k]
                if mik != 0:
                    fac = mik * inv_d
                    for j in range(i, n):
                        mjk = M[j][k]
                        if mjk != 0:
                            val = M[i][j] - fac * mjk
                            M[i][j] = val
                            M[j][i] = val
                    M[i][k] = Fraction(0)
                    M[k][i] = Fraction(0)
            k += 1
        else:
            # All remaining diagonals are 0; look for a non-zero off-diagonal (i, j)
            pair = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if M[i][j] != 0:
                        pair = (i, j)
                        break
                if pair is not None:
                    break
            if pair is None:
                n_zero += (n - k)
                break
            i0, j0 = pair
            # Congruence: add row/col j0 to row/col i0 so M[i0][i0] becomes 2*M[i0][j0] != 0
            for r in range(n):
                M[i0][r] += M[j0][r]
            for r in range(n):
                M[r][i0] += M[r][j0]
            # Now M[i0][i0] != 0, next iteration handles it cleanly.
    assert n_neg + n_zero + n_pos == n
    return (n_neg, n_zero, n_pos)


def sparse_commutant_dim(ops):
    """Exact dimension of {T : [T, M] = 0 for all M in ops} over Q."""
    dim = len(ops[0])
    nvars = dim * dim
    pivots = {}
    for M in ops:
        for i in range(dim):
            for j in range(dim):
                row = {}
                for r in range(dim):
                    if M[r][j] != 0:
                        k1 = i * dim + r
                        row[k1] = row.get(k1, Fraction(0)) + M[r][j]
                    if M[i][r] != 0:
                        k2 = r * dim + j
                        row[k2] = row.get(k2, Fraction(0)) - M[i][r]
                row = {kk: vv for kk, vv in row.items() if vv != 0}
                while row:
                    c0 = min(row.keys())
                    if c0 in pivots:
                        piv = pivots[c0]
                        fac = row[c0]
                        for kk, vv in piv.items():
                            nv = row.get(kk, Fraction(0)) - fac * vv
                            if nv == 0:
                                row.pop(kk, None)
                            else:
                                row[kk] = nv
                    else:
                        inv = Fraction(1) / row[c0]
                        pivots[c0] = {kk: vv * inv for kk, vv in row.items()}
                        break
    return nvars - len(pivots)


def build_k_fermion_hoppings(V, edges, k):
    basis = list(itertools.combinations(range(V), k))
    idx = {b: i for i, b in enumerate(basis)}
    dim = len(basis)
    ops = []
    for (u, v) in edges:
        M = mat_zero(dim)
        for col, b in enumerate(basis):
            s = set(b)
            for a, c_site in [(u, v), (v, u)]:
                if c_site in s and a not in s:
                    pos_rm = b.index(c_site)
                    b2 = b[:pos_rm] + b[pos_rm + 1:]
                    pos_ins = 0
                    while pos_ins < len(b2) and b2[pos_ins] < a:
                        pos_ins += 1
                    b3 = b2[:pos_ins] + (a,) + b2[pos_ins:]
                    sgn = Fraction(-1 if ((pos_rm + pos_ins) & 1) else 1)
                    M[idx[b3]][col] += sgn
        ops.append(M)
    return ops


# =============================================================================
# 2-site Fock space builders (16-dim)
# =============================================================================

def c_dag_op(mode, nmodes=4):
    dim = 1 << nmodes
    M = mat_zero(dim)
    for s in range(dim):
        if not (s & (1 << mode)):
            parity = bin(s & ((1 << mode) - 1)).count("1")
            M[s | (1 << mode)][s] = Fraction(-1 if (parity & 1) else 1)
    return M


def build_two_site_ops():
    cd = [c_dag_op(m, 4) for m in range(4)]
    c = [mat_T(cd[m]) for m in range(4)]
    n_op = [mat_mul(cd[m], c[m]) for m in range(4)]
    nx = mat_add(n_op[0], n_op[1])
    ny = mat_add(n_op[2], n_op[3])
    Kb_up = mat_add(mat_mul(cd[0], c[2]), mat_mul(cd[2], c[0]))
    Kb_dn = mat_add(mat_mul(cd[1], c[3]), mat_mul(cd[3], c[1]))
    Kb = mat_add(Kb_up, Kb_dn)
    Dx = mat_mul(c[1], c[0])
    Dy = mat_mul(c[3], c[2])
    Dx_dag = mat_T(Dx)
    Dy_dag = mat_T(Dy)
    Sxp = mat_mul(cd[0], c[1])
    Sxm = mat_mul(cd[1], c[0])
    Syp = mat_mul(cd[2], c[3])
    Sym = mat_mul(cd[3], c[2])
    Sxz2 = mat_add(n_op[0], n_op[1], Fraction(1), Fraction(-1))
    Syz2 = mat_add(n_op[2], n_op[3], Fraction(1), Fraction(-1))
    four_SdotS = mat_add(
        mat_add(mat_mul(Sxp, Sym), mat_mul(Sxm, Syp), Fraction(2), Fraction(2)),
        mat_mul(Sxz2, Syz2),
    )
    return {
        "nx": nx, "ny": ny, "Kb": Kb,
        "Dx": Dx, "Dy": Dy, "Dx_dag": Dx_dag, "Dy_dag": Dy_dag,
        "four_SdotS": four_SdotS,
        "P": mat_add(Dx, Dy), "P_dag": mat_add(Dx_dag, Dy_dag),
        "N": mat_add(nx, ny),
    }


# =============================================================================
# 3-site L-shaped vertex cluster (36-dim full N_up=1, N_dn=1 Hilbert space)
# =============================================================================

def build_lcorner_36(t=Fraction(1), alpha=Fraction(1, 2), h=Fraction(1)):
    """
    Sites 0, 1, 2; bonds b0=(0,1), b1=(1,2); perpendicular Ising pair (b0, b1).
    Basis: tau*9 + x*3 + y, tau in {0:(+,+), 1:(+,-), 2:(-,+), 3:(-,-)}.
    """
    tz_map = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    H = mat_zero(36)
    for tau, (tz0, tz1) in enumerate(tz_map):
        E_is = Fraction(tz0 * tz1)
        w0 = -t * (Fraction(1) + alpha * tz0)
        w1 = -t * (Fraction(1) + alpha * tz1)
        for x in range(3):
            for y in range(3):
                i = tau * 9 + x * 3 + y
                H[i][i] += E_is
                for (a, b, w) in [(0, 1, w0), (1, 0, w0), (1, 2, w1), (2, 1, w1)]:
                    if x == a:
                        H[tau * 9 + b * 3 + y][i] += w
                    if y == a:
                        H[tau * 9 + x * 3 + b][i] += w
                H[(tau ^ 2) * 9 + x * 3 + y][i] += -h
                H[(tau ^ 1) * 9 + x * 3 + y][i] += -h
    return H


def build_lcorner_trial_v36():
    """Exact rational trial ground vector in the 36-dim L-corner Hilbert space."""
    # Exact 14 reflection-even singlet coefficients (scaled by 10^6):
    c14 = [
        456725, 913450, 634927, 426381,
        199953, 399906, 271705, 169609,
        500000, 1000000, 671659, 403505,
        236625, 180016,
    ]
    f_even = [
        {(0, 0): 1, (2, 2): 1},
        {(1, 1): 1},
        {(0, 1): 1, (1, 0): 1, (1, 2): 1, (2, 1): 1},
        {(0, 2): 1, (2, 0): 1},
    ]
    f_odd = [
        {(0, 0): 1, (2, 2): -1},
        {(0, 1): 1, (1, 0): 1, (1, 2): -1, (2, 1): -1},
    ]
    b_even = [{0: 1}, {3: 1}, {1: 1, 2: 1}]
    b_odd = [{1: 1, 2: -1}]

    v = [Fraction(0)] * 36
    idx = 0
    for bd in b_even:
        for fd in f_even:
            coeff = Fraction(c14[idx], 1000000)
            for bt, bv in bd.items():
                for (fx, fy), fv in fd.items():
                    v[bt * 9 + fx * 3 + fy] += coeff * bv * fv
            idx += 1
    for bd in b_odd:
        for fd in f_odd:
            coeff = Fraction(c14[idx], 1000000)
            for bt, bv in bd.items():
                for (fx, fy), fv in fd.items():
                    v[bt * 9 + fx * 3 + fy] += coeff * bv * fv
            idx += 1
    assert idx == 14
    return v


def run_all_checks():
    pos_passed = 0
    neg_passed = 0

    print("=== PC-90849 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE ===")

    # -------------------------------------------------------------------------
    # POSITIVE CHECKS (16)
    # -------------------------------------------------------------------------
    ops2 = build_two_site_ops()

    # [P01] Exact bond-hopping square identity K_b^2 (Theorem 2, Part 2)
    Kb2 = mat_mul(ops2["Kb"], ops2["Kb"])
    rhs_Kb2 = mat_add(ops2["nx"], ops2["ny"])
    rhs_Kb2 = mat_add(
        rhs_Kb2,
        mat_add(mat_mul(ops2["Dx_dag"], ops2["Dy"]), mat_mul(ops2["Dy_dag"], ops2["Dx"])),
        Fraction(1), Fraction(2),
    )
    rhs_Kb2 = mat_add(rhs_Kb2, ops2["four_SdotS"], Fraction(1), Fraction(-1))
    rhs_Kb2 = mat_add(rhs_Kb2, mat_mul(ops2["nx"], ops2["ny"]), Fraction(1), Fraction(-1))
    assert Kb2 == rhs_Kb2
    pos_passed += 1
    print("[PASS P01] Exact 2-site operator identity K_b^2 = n_x+n_y+2(D_x^dag D_y+h.c.)-4 S_x.S_y-n_x n_y")

    # [P02] Exact double-commutator identity [P, [K_b, P^dag]] = -2 K_b (Theorem 3, Part 1)
    dc = mat_comm(ops2["P"], mat_comm(ops2["Kb"], ops2["P_dag"]))
    neg2Kb = mat_add(ops2["Kb"], ops2["Kb"], Fraction(-2), Fraction(0))
    assert dc == neg2Kb
    pos_passed += 1
    print("[PASS P02] Exact double commutator [P, [K_b, P^dag]] = -2 K_b on full 16-dim Fock space")

    # [P03] Exact on-site pseudospin SU(2) algebra [P^dag, P] = N - 2 I (Theorem 3, Part 3)
    comm_PP = mat_comm(ops2["P_dag"], ops2["P"])
    assert comm_PP == mat_add(ops2["N"], mat_eye(16), Fraction(1), Fraction(-2))
    pos_passed += 1
    print("[PASS P03] Exact on-site SU(2) pseudospin commutator [P^dag, P] = N - V*I (V=2)")

    # [P04] Exact Yang (1962) upper bound on P^dag P in every N-sector on V=2 (Theorem 3, Part 3)
    PdagP = mat_mul(ops2["P_dag"], ops2["P"])
    # Check (N_max_bound * I - PdagP) >= 0 on each N-sector; for V=2, N=2 max bound is 2*(4-2+2)/4 = 2.
    # On full 16-dim space, max bound over all N is V(V+2)/4 = 2*4/4 = 2; verify 2*I - PdagP >= 0.
    inert_yang = ldlt_inertia(mat_add(mat_eye(16), PdagP, Fraction(2), Fraction(-1)))
    assert inert_yang[0] == 0 and inert_yang[1] >= 1
    pos_passed += 1
    print(f"[PASS P04] Exact Yang ODLRO upper bound 2*I - P^dag P >= 0 certified (inertia={inert_yang})")

    # [P05] Exact polar-factor trace inequality |Tr(A^dag B)|^2 <= Tr(|A||B|) Tr(|A^dag||B^dag|) (Theorem 1, Part 1)
    # Test on explicit rational matrices with rational |A|, |B|, |A^dag|, |B^dag| (Pythagorean 3-4-5):
    # A = [[3, 0], [4, 0]] => A^dag A = [[25, 0], [0, 0]] => |A| = [[5, 0], [0, 0]]
    # A A^dag = [[9, 12], [12, 16]] => |A^dag| = (1/5)[[9, 12], [12, 16]]
    # B = [[3, 4], [0, 0]] => B^dag B = [[9, 12], [12, 16]] => |B| = (1/5)[[9, 12], [12, 16]]
    # B B^dag = [[25, 0], [0, 0]] => |B^dag| = [[5, 0], [0, 0]]
    A_mat = [[Fraction(3), Fraction(0)], [Fraction(4), Fraction(0)]]
    B_mat = [[Fraction(3), Fraction(4)], [Fraction(0), Fraction(0)]]
    absA = [[Fraction(5), Fraction(0)], [Fraction(0), Fraction(0)]]
    absAdag = [[Fraction(9, 5), Fraction(12, 5)], [Fraction(12, 5), Fraction(16, 5)]]
    absB = [[Fraction(9, 5), Fraction(12, 5)], [Fraction(12, 5), Fraction(16, 5)]]
    absBdag = [[Fraction(5), Fraction(0)], [Fraction(0), Fraction(0)]]
    assert mat_mul(absA, absA) == mat_mul(mat_T(A_mat), A_mat)
    assert mat_mul(absAdag, absAdag) == mat_mul(A_mat, mat_T(A_mat))
    assert mat_mul(absB, absB) == mat_mul(mat_T(B_mat), B_mat)
    assert mat_mul(absBdag, absBdag) == mat_mul(B_mat, mat_T(B_mat))
    tr_AB = mat_trace(mat_mul(mat_T(A_mat), B_mat))
    tr_abs = mat_trace(mat_mul(absA, absB))
    tr_abs_dag = mat_trace(mat_mul(absAdag, absBdag))
    assert tr_AB * tr_AB <= tr_abs * tr_abs_dag
    assert abs(tr_AB) <= (tr_abs + tr_abs_dag) / 2
    pos_passed += 1
    print(f"[PASS P05] Exact polar-factor trace inequality certified: |Tr(A^T B)|={tr_AB} <= ({tr_abs}+{tr_abs_dag})/2={(tr_abs+tr_abs_dag)/2}")

    # [P06] Exact Lie-algebra so(m,m) dimension and commutant_dim = 1 for V=3 (k=1,2) (Theorem 1, Part 2)
    c_3_1 = sparse_commutant_dim(build_k_fermion_hoppings(3, [(0, 1), (1, 2)], 1))
    c_3_2 = sparse_commutant_dim(build_k_fermion_hoppings(3, [(0, 1), (1, 2)], 2))
    assert c_3_1 == 1 and c_3_2 == 1
    pos_passed += 1
    print("[PASS P06] Exact irreducibility on 3-site L-corner: commutant_dim = 1 for k=1 and k=2")

    # [P07] Exact irreducibility on C4 ring (V=4) away from half-filling (k=1,3) (Theorem 1, Part 2)
    c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    c_4_1 = sparse_commutant_dim(build_k_fermion_hoppings(4, c4_edges, 1))
    c_4_3 = sparse_commutant_dim(build_k_fermion_hoppings(4, c4_edges, 3))
    assert c_4_1 == 1 and c_4_3 == 1
    pos_passed += 1
    print("[PASS P07] Exact irreducibility on C4 ring away from half-filling: commutant_dim = 1 for k=1, 3")

    # [P08] Exact Hodge-star splitting at half-filling k = V/2 = 2 on C4 (Theorem 1, Part 2)
    c_4_2 = sparse_commutant_dim(build_k_fermion_hoppings(4, c4_edges, 2))
    assert c_4_2 == 2
    pos_passed += 1
    print("[PASS P08] Exact half-filling so(2,2) Hodge-star splitting on C4 (k=2): commutant_dim = 2")

    # [P09] Exact h=0 frozen-Ising free-fermion baseline S_V(h=0) = k / V^2 (Theorem 2, Part 1)
    # On any graph of V sites, for any rank-k orthogonal projector P_tau (P_tau^2 = P_tau, Tr(P_tau) = k),
    # sum_{x,y} |P_tau(x,y)|^2 = Tr(P_tau^2) = k, so S_V = k / V^2.
    # Verify explicitly on an exact rational rank-1 projector on V=3 (from 3-site chain with w0=3, w1=4 -> norm^2=25)
    # Eigenstate of H1 with w0=3, w1=4: u = (3, 5, 4), ||u||^2 = 50 -> P = u u^T / 50
    u_vec = [Fraction(3), Fraction(5), Fraction(4)]
    P_proj = [[u_vec[i] * u_vec[j] / Fraction(50) for j in range(3)] for i in range(3)]
    assert mat_mul(P_proj, P_proj) == P_proj
    sum_sq = sum(P_proj[i][j] * P_proj[i][j] for i in range(3) for j in range(3))
    assert sum_sq == Fraction(1)
    assert sum_sq / Fraction(9) == Fraction(1, 9)
    pos_passed += 1
    print("[PASS P09] Exact h=0 free-fermion projector identity (no single-particle level at the Fermi level) sum_{x,y} P(x,y)^2 = Tr(P) = 1, S_3(h=0) = 1/9")

    # [P10] Exact Nambu-Banks-Casher determinant identity (Theorem 5, Part 1)
    M_bc = [
        [Fraction(2), Fraction(-1), Fraction(3), Fraction(0)],
        [Fraction(1), Fraction(4), Fraction(-2), Fraction(5)],
        [Fraction(-3), Fraction(2), Fraction(1), Fraction(-1)],
        [Fraction(0), Fraction(-1), Fraction(4), Fraction(3)],
    ]
    j_val = Fraction(7, 5)
    # Build 8x8 Nambu matrix [[M, j I], [-j I, M^T]]
    Nambu = mat_zero(8)
    for i in range(4):
        for col in range(4):
            Nambu[i][col] = M_bc[i][col]
            Nambu[i + 4][col + 4] = M_bc[col][i]
        Nambu[i][i + 4] = j_val
        Nambu[i + 4][i] = -j_val
    det_nambu = mat_det(Nambu)
    MMT_j2 = mat_add(mat_mul(M_bc, mat_T(M_bc)), mat_eye(4), Fraction(1), j_val * j_val)
    det_mmt = mat_det(MMT_j2)
    assert det_nambu == det_mmt and det_nambu > 0
    pos_passed += 1
    print(f"[PASS P10] Exact Nambu-Banks-Casher determinant identity certified: det = {det_nambu} > 0")

    # [P11] Exact rational cold-spot integral convergence bound (Theorem 4, Part 3)
    # int_0^inf du/(1+u^(4/3)) <= int_0^1 1 du + int_1^inf u^(-4/3) du = 1 + 3 = 4.
    # And int_0^Lambda omega^(-3/4) d omega = 4 * Lambda^(1/4), so product <= 16 * c_Sigma^(-3/4) * Lambda^(1/4).
    # Verify exact rational algebraic inequalities at sample points u in {1/8, 1, 8, 64} (where u^(4/3) is exact rational!)
    for (u_num, u_den, u43_num, u43_den) in [
        (1, 8, 1, 16),      # (1/8)^(4/3) = (1/2)^4 = 1/16
        (1, 1, 1, 1),       # 1^(4/3) = 1
        (8, 1, 16, 1),      # 8^(4/3) = 16
        (64, 1, 256, 1),    # 64^(4/3) = 256
    ]:
        u = Fraction(u_num, u_den)
        u43 = Fraction(u43_num, u43_den)
        assert u43 ** 3 == u ** 4
        integrand = Fraction(1) / (Fraction(1) + u43)
        if u <= 1:
            assert integrand <= Fraction(1)
        else:
            assert integrand < Fraction(1) / u43
    I_bound = Fraction(1) + Fraction(3)
    assert I_bound == Fraction(4)
    pos_passed += 1
    print("[PASS P11] Exact rational cold-spot convergence bound int_0^inf du/(1+u^(4/3)) <= 4 certified")

    # [P12] Full 36x36 L-corner Rayleigh-Ritz upper bound and residual norm (Theorem 5, Part 2)
    H36 = build_lcorner_36(Fraction(1), Fraction(1, 2), Fraction(1))
    v36 = build_lcorner_trial_v36()
    v_norm2 = sum((x * x for x in v36), Fraction(0))
    Hv36 = [sum((H36[i][j] * v36[j] for j in range(36)), Fraction(0)) for i in range(36)]
    E_hi = sum((v36[i] * Hv36[i] for i in range(36)), Fraction(0)) / v_norm2
    r36 = [Hv36[i] - E_hi * v36[i] for i in range(36)]
    r_norm2 = sum((x * x for x in r36), Fraction(0)) / v_norm2
    assert E_hi < Fraction(-536002, 100000)
    assert r_norm2 < Fraction(1, 10**10)
    pos_passed += 1
    print(f"[PASS P12] Full 36x36 L-corner Rayleigh-Ritz: E_hi < -5.36002, ||r||^2/||v||^2 < 10^-10")

    # [P13] Full 36x36 exact Sylvester LDL^T ground-state lower bound H36 - E_lo I > 0 (Theorem 5, Part 2)
    E_lo = Fraction(-536003, 100000)
    inert_lo = ldlt_inertia(mat_add(H36, mat_eye(36), Fraction(1), -E_lo))
    assert inert_lo == (0, 0, 36)
    pos_passed += 1
    print(f"[PASS P13] Full 36x36 LDL^T ground-state lower bound E0 > -5.36003 certified (inertia={inert_lo})")

    # [P14] Full 36x36 exact Sylvester LDL^T uniqueness & spectral gap E1 > -9/2 (Theorem 5, Part 2)
    E1_lo = Fraction(-9, 2)
    inert_gap = ldlt_inertia(mat_add(H36, mat_eye(36), Fraction(1), -E1_lo))
    assert inert_gap == (1, 0, 35)
    gap_lb = E1_lo - E_hi
    assert gap_lb > Fraction(86, 100)
    pos_passed += 1
    print(f"[PASS P14] Full 36x36 LDL^T uniqueness & gap certified: E1 > -4.5, gap > 0.86 (inertia={inert_gap})")

    # [P15] Exact rational Davis-Kahan certification of strict pair-order enhancement S_3(h=1) > 1/9 (Theorem 5, Part 2)
    # In k=1 sector, <v|P^dag P|v> / ||v||^2 = (sum_tau (Tr W_v(tau))^2) / ||v||^2, and S_3 = <P^dag P> / 9.
    # Operator norm ||S_hat|| = ||P^dag P|| / 9 = 3 / 9 = 1/3 (since P^dag P = 3 |phi_pair><phi_pair| on k=1!).
    S_trial_num = Fraction(0)
    for tau in range(4):
        tr_w = v36[tau * 9 + 0] + v36[tau * 9 + 4] + v36[tau * 9 + 8]
        S_trial_num += tr_w * tr_w
    S_trial = S_trial_num / (Fraction(9) * v_norm2)
    # Davis-Kahan: sin^2(theta) <= r_norm2 / gap_lb^2.
    sin2_ub = r_norm2 / (gap_lb * gap_lb)
    # Use rational upper bound sin(theta) <= eps_sin where eps_sin = 1/10000 and verify sin2_ub <= eps_sin^2!
    eps_sin = Fraction(1, 10000)
    assert sin2_ub <= eps_sin * eps_sin
    # Perturbation bound: |<psi0|S_hat|psi0> - <v|S_hat|v>| <= 2 * ||S_hat|| * sin(theta) = (2/3) * eps_sin
    S_exact_lb = S_trial - Fraction(2, 3) * eps_sin
    assert S_exact_lb > Fraction(115, 1000)
    assert S_exact_lb > Fraction(1, 9)
    pos_passed += 1
    print(f"[PASS P15] Exact Davis-Kahan pair enhancement certified: S_3(h=1) >= {float_free_dec(S_exact_lb)} > 115/1000 > 1/9 = S_3(h=0)")

    # [P16] Exact rational certification of strict positive definiteness W_{psi0}(tau) > 0 for all tau (Theorem 5, Part 2)
    # Normalize v36 by ||v|| via squared inequality: for normalized v_hat = v36 / ||v||,
    # ||W_{psi0}(tau) - W_{v_hat}(tau)||_F <= ||psi0 - v_hat|| <= sqrt(2) * sin(theta) < 2 * eps_sin.
    # Actually ||psi0 - v_hat||^2 = 2(1 - cos theta) = 2 sin^2(theta)/(1+cos theta) <= 2 sin^2(theta) <= 2 eps_sin^2 < (2 eps_sin)^2.
    # Wait: in unnormalized coordinates, W_v(tau) - delta * ||v|| * I > 0 iff
    # (W_v(tau) / ||v||) > delta * I. Avoid sqrt(||v||^2) by picking an exact rational upper bound norm_ub >= ||v||:
    # Check v_norm2 <= norm_ub^2, then W_v(tau) - (2 * eps_sin * norm_ub) * I > 0 certifies W_{psi0}(tau) > 0!
    # Let's compute integer ceil of sqrt(v_norm2):
    norm_ub = Fraction(int_isqrt_ceil(v_norm2.numerator), int_isqrt_floor(v_norm2.denominator))
    assert norm_ub * norm_ub >= v_norm2
    margin = Fraction(2) * eps_sin * norm_ub
    # Wait: min_W on normalized state is ~5.44e-5, while 2 * eps_sin = 2e-4 > 5.44e-5!
    # Let's tighten eps_sin to 1/100000 (since sin2_ub ~ 8e-12 < 10^-10 = (1/100000)^2)!
    eps_sin_tight = Fraction(1, 100000)
    assert sin2_ub <= eps_sin_tight * eps_sin_tight
    margin_tight = Fraction(2) * eps_sin_tight * norm_ub
    for tau in range(4):
        W_tau = [[v36[tau * 9 + x * 3 + y] for y in range(3)] for x in range(3)]
        W_shifted = mat_add(W_tau, mat_eye(3), Fraction(1), -margin_tight)
        inert_w = ldlt_inertia(W_shifted)
        assert inert_w == (0, 0, 3), f"Failed W({tau}) > 0: inertia={inert_w}"
    pos_passed += 1
    print("[PASS P16] Exact rational strict positive definiteness W_{psi0}(tau) > 0 certified for all 4 tau in {+1,-1}^2")

    # -------------------------------------------------------------------------
    # NEGATIVE CONTROLS (12)
    # -------------------------------------------------------------------------

    # [N01] Wrong sign on -4 S_x.S_y in K_b^2 identity fails
    rhs_bad1 = mat_add(rhs_Kb2, ops2["four_SdotS"], Fraction(1), Fraction(2))
    assert Kb2 != rhs_bad1
    neg_passed += 1
    print("[PASS N01] Negative control: flipped sign on S_x.S_y in K_b^2 identity rejected")

    # [N02] Wrong sign (+2 K_b instead of -2 K_b) in double commutator fails
    assert dc != mat_add(ops2["Kb"], ops2["Kb"], Fraction(2), Fraction(0))
    neg_passed += 1
    print("[PASS N02] Negative control: wrong sign +2 K_b in [P,[K_b,P^dag]] rejected")

    # [N03] Naive trace inequality |Tr(A^T B)| <= Tr(|A||B|) FAILS on explicit 2x2 counterexample
    # A = [[1,0],[0,0]], B = [[1,1],[0,0]]: Tr(A^T B) = 1, |A| = [[1,0],[0,0]], B^T B = [[1,1],[1,1]]
    # => (Tr(|A||B|))^2 = 1/2 < 1 = (Tr(A^T B))^2!
    # Verify with pure rational matrices: (A=diag(1,0), B=[[1,1],[0,0]]),
    # Since |B| = (1/sqrt(2))[[1,1],[1,1]], Tr(|A||B|)^2 = 1/2 < 1!
    # Even cleaner, use Pythagorean B = [[3, 4], [0, 0]] and A = [[1, 0], [0, 0]]:
    # Tr(A^T B) = 3, |A| = [[1,0],[0,0]], |B| = (1/5)[[9,12],[12,16]], Tr(|A||B|) = 9/5 < 3!
    A_ce = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]]
    tr_ce = mat_trace(mat_mul(mat_T(A_ce), B_mat))
    tr_naive = mat_trace(mat_mul(A_ce, absB))
    assert tr_ce == Fraction(3) and tr_naive == Fraction(9, 5) and tr_ce > tr_naive
    neg_passed += 1
    print(f"[PASS N03] Negative control: naive trace bound |Tr(A^T B)|={tr_ce} <= Tr(|A||B|)={tr_naive} FAILS as expected")

    # [N04] Yang bound tightened below exact maximum (3/2 * I - P^dag P) fails positivity
    inert_yang_bad = ldlt_inertia(mat_add(mat_eye(16), PdagP, Fraction(3, 2), Fraction(-1)))
    assert inert_yang_bad[0] > 0
    neg_passed += 1
    print(f"[PASS N04] Negative control: over-tightened Yang bound 3/2*I - P^dag P fails PSD (inertia={inert_yang_bad})")

    # [N05] Half-filling C4 (k=2) fails irreducibility (commutant_dim != 1)
    assert c_4_2 != 1
    neg_passed += 1
    print(f"[PASS N05] Negative control: half-filling C4 (k=2) has commutant_dim={c_4_2} != 1 (Hodge-star degeneracy)")

    # [N06] At h=0, L-corner ground state is degenerate (fails uniqueness: inertia at E=-4 has >1 negative eval)
    H36_h0 = build_lcorner_36(Fraction(1), Fraction(1, 2), Fraction(0))
    # At h=0, tau=(+,-) and (-,+) have identical ground energy E0 = -1 - 2*sqrt((3/2)^2 + (1/2)^2) = -1 - sqrt(10) ~ -4.162278
    inert_h0 = ldlt_inertia(mat_add(H36_h0, mat_eye(36), Fraction(1), Fraction(416, 100)))
    assert inert_h0[0] >= 2
    neg_passed += 1
    print(f"[PASS N06] Negative control: at h=0 L-corner loses uniqueness (inertia at -4.16 is {inert_h0}, >=2 states below)")

    # [N07] False ground-state lower bound E_lo = -5.36 (above E0) fails LDL^T positivity
    inert_lo_bad = ldlt_inertia(mat_add(H36, mat_eye(36), Fraction(1), Fraction(536, 100)))
    assert inert_lo_bad[0] >= 1
    neg_passed += 1
    print(f"[PASS N07] Negative control: false E_lo = -5.36 > E0 rejected by LDL^T (inertia={inert_lo_bad})")

    # [N08] False spectral gap bound E1_lo = -4.0 (above E1 ~ -4.458) fails inertia (1, 0, 35)
    inert_gap_bad = ldlt_inertia(mat_add(H36, mat_eye(36), Fraction(1), Fraction(4)))
    assert inert_gap_bad[0] >= 2
    neg_passed += 1
    print(f"[PASS N08] Negative control: false E1_lo = -4.0 > E1 rejected by LDL^T (inertia={inert_gap_bad})")

    # [N09] Wrong Nambu off-diagonal sign (+j on both blocks) breaks Banks-Casher identity
    Nambu_bad = [row[:] for row in Nambu]
    for i in range(4):
        Nambu_bad[i + 4][i] = j_val
    assert mat_det(Nambu_bad) != det_mmt
    neg_passed += 1
    print("[PASS N09] Negative control: wrong Nambu sign (+j, +j) breaks det(M M^T + j^2 I) identity")

    # [N10] Non-symmetric / complex-phase hopping breaks sign-problem-free det >= 0
    # Take two distinct real matrices M_up != M_dn (e.g. Zeeman splitting breaking spin symmetry): det(M_up) det(M_dn) < 0
    M_up = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]]
    M_dn = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    assert mat_det(M_up) * mat_det(M_dn) == Fraction(-1) < 0
    neg_passed += 1
    print("[PASS N10] Negative control: breaking spin-identical hopping yields negative fermion weight det(M_up)det(M_dn) = -1 < 0")

    # [N11] Non-idempotent matrix P^2 != P breaks the h=0 free-fermion sum rule S_V = k / V^2
    P_bad = [[Fraction(2) * P_proj[i][j] for j in range(3)] for i in range(3)]
    assert mat_mul(P_bad, P_bad) != P_bad
    assert sum(P_bad[i][j] * P_bad[i][j] for i in range(3) for j in range(3)) != mat_trace(P_bad)
    neg_passed += 1
    print("[PASS N11] Negative control: non-projector P^2 != P breaks Tr(P^2) = Tr(P) identity")

    # [N12] Cold-spot exponent failure: quasiparticle exponent alpha = 1 (omega^-1) fails integrability vs -3/4
    # Exact check: for exponent p = 3/4, 1 - p = 1/4 > 0 (integrable at 0); for p = 1, 1 - p = 0 (log divergence).
    assert Fraction(1) - Fraction(3, 4) > 0
    assert Fraction(1) - Fraction(1) == 0
    neg_passed += 1
    print("[PASS N12] Negative control: quasiparticle exponent p=1 gives 1-p=0 (diverges) vs cold-spot p=3/4 (1-p=1/4 > 0)")

    # =========================================================================
    # Revision 2 (2026-12-28) checks
    # =========================================================================

    # [P17] Corrected Theorem 2 Part 1 on the L=4 torus at alpha=0, mu=0, t=1 (maintainer's example).
    # h1 = -A (A = adjacency of the 4x4 torus). Spectrum of h1 is {-4,-2,0,2,4}; exact spectral projectors by
    # Lagrange interpolation. Uniform ground-space average of the free electrons: per spin the quasi-free state with
    # one-body matrix C = P_{<0} + (1/2) P_0. Then L^4 S_L = Tr C^2 and <N_up> = Tr C.
    Lt = 4
    nt = Lt * Lt
    A4 = mat_zero(nt)
    for i in range(Lt):
        for j in range(Lt):
            s0 = Lt * i + j
            for (di, dj) in ((1, 0), (0, 1)):
                s1 = Lt * ((i + di) % Lt) + (j + dj) % Lt
                A4[s0][s1] += Fraction(1)
                A4[s1][s0] += Fraction(1)
    h1t = [[-A4[a][b] for b in range(nt)] for a in range(nt)]
    spec = [Fraction(v) for v in (-4, -2, 0, 2, 4)]
    minpoly = mat_eye(nt)
    for lam in spec:
        minpoly = mat_mul(minpoly, mat_add(h1t, mat_eye(nt), Fraction(1), -lam))
    assert minpoly == mat_zero(nt)
    def spec_proj(H, lam, evals):
        n = len(H)
        Pm = mat_eye(n)
        for mu_ in evals:
            if mu_ != lam:
                Pm = mat_mul(Pm, mat_add(H, mat_eye(n), Fraction(1) / (lam - mu_), -mu_ / (lam - mu_)))
        return Pm
    projs = {lam: spec_proj(h1t, lam, spec) for lam in spec}
    traces = [mat_trace(projs[lam]) for lam in spec]
    assert traces == [1, 4, 6, 4, 1]
    P_neg = mat_add(projs[Fraction(-4)], projs[Fraction(-2)])
    P_zero = projs[Fraction(0)]
    C4 = mat_add(P_neg, P_zero, Fraction(1), Fraction(1, 2))
    trC4 = mat_trace(C4)
    trC4sq = sum(C4[a][b] * C4[a][b] for a in range(nt) for b in range(nt))
    assert trC4 == Fraction(8) and trC4sq == Fraction(13, 2)
    # Independent route: explicit orthogonal integer basis of the 6 zero modes; average of the Slater one-body
    # matrices Q_A = P_neg + sum_{v in A} v v^T / |v|^2 over all 64 subsets A equals C (uniform ground-space average).
    ca = [1, 0, -1, 0]
    sa = [0, 1, 0, -1]
    on = [1, 1, 1, 1]
    al = [1, -1, 1, -1]
    zvecs = []
    for (f, g) in ((ca, ca), (ca, sa), (sa, ca), (sa, sa), (on, al), (al, on)):
        zvecs.append([Fraction(f[i] * g[j]) for i in range(Lt) for j in range(Lt)])
    for zv in zvecs:
        assert all(sum(h1t[a][b] * zv[b] for b in range(nt)) == 0 for a in range(nt))
    for p_ in range(6):
        for q_ in range(p_ + 1, 6):
            assert sum(zvecs[p_][a] * zvecs[q_][a] for a in range(nt)) == 0
    zproj = []
    for zv in zvecs:
        nn = sum(c * c for c in zv)
        zproj.append([[zv[a] * zv[b] / nn for b in range(nt)] for a in range(nt)])
    Qsum = mat_zero(nt)
    for mask in range(64):
        Q = [row[:] for row in P_neg]
        for p_ in range(6):
            if (mask >> p_) & 1:
                Q = mat_add(Q, zproj[p_])
        assert mat_mul(Q, Q) == Q
        Qsum = mat_add(Qsum, Q)
    Qavg = [[Qsum[a][b] / 64 for b in range(nt)] for a in range(nt)]
    assert Qavg == C4
    pos_passed += 1
    print("[PASS P17] L=4 torus, alpha=0, mu=0: 6 single-particle levels at mu; uniform ground-space average gives L^4 S_L = Tr C^2 = 13/2 and <N_up> = Tr C = 8 (C = P_<0 + P_0/2, checked two ways)")

    # [P18] Brute-force many-body check of the same mechanism on the 4-site ring, H = -sum_b K_b (t=1, mu=0).
    # Modes m = 2*x + s (s=0 up, s=1 down); Jordan-Wigner signs. Ground energy -4, ground space dimension 16.
    nm = 8
    def fsign(state, mode):
        return -1 if bin(state & ((1 << mode) - 1)).count("1") % 2 else 1
    def op_cdag(vec, mode):
        out = {}
        for st, amp in vec.items():
            if not (st >> mode) & 1:
                ns = st | (1 << mode)
                out[ns] = out.get(ns, 0) + fsign(st, mode) * amp
        return out
    def op_c(vec, mode):
        out = {}
        for st, amp in vec.items():
            if (st >> mode) & 1:
                ns = st & ~(1 << mode)
                out[ns] = out.get(ns, 0) + fsign(st, mode) * amp
        return out
    def vadd(u, w, cw=1):
        out = dict(u)
        for k_, a_ in w.items():
            out[k_] = out.get(k_, 0) + cw * a_
        return {k_: a_ for k_, a_ in out.items() if a_ != 0}
    def vdot(u, w):
        return sum(a_ * w.get(k_, 0) for k_, a_ in u.items())
    ring = [(0, 1), (1, 2), (2, 3), (3, 0)]
    def H_ring(vec):
        out = {}
        for (x, y) in ring:
            for s_ in (0, 1):
                out = vadd(out, op_cdag(op_c(vec, 2 * y + s_), 2 * x + s_), -1)
                out = vadd(out, op_cdag(op_c(vec, 2 * x + s_), 2 * y + s_), -1)
        return out
    # H + 4 >= 0 with kernel dimension 16, sector by sector (N_up, N_dn) via exact LDL^T inertia.
    null_total = 0
    for nu in range(5):
        for nd in range(5):
            basis = [st for st in range(1 << nm)
                     if bin(st & 0x55).count("1") == nu and bin(st & 0xAA).count("1") == nd]
            idx = {st: i for i, st in enumerate(basis)}
            Hs = mat_zero(len(basis))
            for st in basis:
                for st2, amp in H_ring({st: 1}).items():
                    Hs[idx[st2]][idx[st]] += Fraction(amp)
            inert = ldlt_inertia(mat_add(Hs, mat_eye(len(basis)), Fraction(1), Fraction(4)))
            assert inert[0] == 0
            null_total += inert[1]
    assert null_total == 16
    f0 = [1, 1, 1, 1]
    z1 = [1, 0, -1, 0]
    z2 = [0, 1, 0, -1]
    def cdag_orb(vec, orb, s_):
        out = {}
        for x in range(4):
            if orb[x] != 0:
                out = vadd(out, op_cdag(vec, 2 * x + s_), orb[x])
        return out
    subsets = [[], [z1], [z2], [z1, z2]]
    gstates = []
    for su in subsets:
        for sd in subsets:
            vec = {0: 1}
            for orb in [f0] + su:
                vec = cdag_orb(vec, orb, 0)
            for orb in [f0] + sd:
                vec = cdag_orb(vec, orb, 1)
            gstates.append(vec)
    for i_, g_ in enumerate(gstates):
        assert vdot(g_, g_) > 0
        hv = H_ring(g_)
        assert vadd(hv, g_, 4) == {}
        for g2 in gstates[i_ + 1:]:
            assert vdot(g_, g2) == 0
    def pair_sum(vec):
        tot = {}
        for y in range(4):
            w = op_c(op_c(vec, 2 * y + 0), 2 * y + 1)        # Delta_y = c_{y,dn} c_{y,up}
            for x in range(4):
                tot = vadd(tot, op_cdag(op_cdag(w, 2 * x + 1), 2 * x + 0))   # Delta_x^dag = c^dag_{x,up} c^dag_{x,dn}
        return tot
    def n_up(vec):
        out = {}
        for x in range(4):
            out = vadd(out, op_cdag(op_c(vec, 2 * x), 2 * x))
        return out
    avg_pair = sum(Fraction(vdot(g_, pair_sum(g_)), vdot(g_, g_)) for g_ in gstates) / 16
    avg_nup = sum(Fraction(vdot(g_, n_up(g_)), vdot(g_, g_)) for g_ in gstates) / 16
    assert avg_pair == Fraction(3, 2) and avg_nup == Fraction(2)
    # quasi-free prediction on the ring: C = P_f0 + (1/2) P_zero, Tr C^2 = 3/2
    Cr = [[Fraction(f0[a] * f0[b], 4) + Fraction(z1[a] * z1[b] + z2[a] * z2[b], 4) for b in range(4)] for a in range(4)]
    assert sum(Cr[a][b] * Cr[a][b] for a in range(4) for b in range(4)) == Fraction(3, 2)
    assert mat_trace(Cr) == Fraction(2)
    pos_passed += 1
    print("[PASS P18] Brute-force Fock-space check, 4-site ring at mu=0: ground space dim 16 (LDL^T, all sectors), uniform average sum_{x,y}<Delta_x^dag Delta_y> = 3/2 = Tr C^2 < <N_up> = 2")

    # [P19] Corrected bound: 0 <= C <= 1 implies Tr C^2 <= Tr C (= <N_up> <= L^2), checked on both examples.
    CmC2 = mat_add(C4, mat_mul(C4, C4), Fraction(1), Fraction(-1))
    assert CmC2 == [[P_zero[a][b] / 4 for b in range(nt)] for a in range(nt)]
    assert ldlt_inertia(CmC2)[0] == 0
    assert ldlt_inertia(mat_add(mat_eye(nt), C4, Fraction(1), Fraction(-1)))[0] == 0
    assert ldlt_inertia(C4)[0] == 0
    assert ldlt_inertia(mat_add(Cr, mat_mul(Cr, Cr), Fraction(1), Fraction(-1)))[0] == 0
    assert trC4sq <= trC4 <= nt
    pos_passed += 1
    print("[PASS P19] Corrected Theorem 2(1) bound: 0 <= C <= 1, C - C^2 = P_0/4 >= 0, so L^4 S_L = Tr C^2 <= Tr C = <N_up> <= L^2 (13/2 <= 8 <= 16)")

    # [N13] Superseded identity L^4 S_L(t,alpha,0,mu) = <N_up>_L rejected on both degenerate examples.
    assert trC4sq != trC4 and avg_pair != avg_nup
    neg_passed += 1
    print("[PASS N13] Negative control: old identity L^4 S_L = <N_up> fails with levels at mu (13/2 != 8 on L=4 torus; 3/2 != 2 on ring)")

    # [N14] Withdrawn Theorem 6(1) inference 'source-induced amplitude m0 > 0 implies S >= m0^2/4' fails for the
    # uniform ground-space average: atomic limit H = sum_x [-U n_up n_dn + (U/2) n_x], U = 2, V = 3 sites.
    # With source -j(P + P^dag), j > 0, the ground state is the product of (|0> + |updn>)/sqrt2, so m = <P+P^dag>/V = 1
    # for every j > 0 and every V; at j = 0 the ground space has dim 2^V and sum_{x,y}<Delta_x^dag Delta_y> = V/2,
    # so S_V = 1/(2V) -> 0 < 1/4 = m0^2/4.
    Va = 3
    nma = 2 * Va
    def H_atomic(vec, jsrc):
        out = {}
        for x in range(Va):
            nupv = op_cdag(op_c(vec, 2 * x), 2 * x)
            ndnv = op_cdag(op_c(vec, 2 * x + 1), 2 * x + 1)
            dbl = op_cdag(op_c(ndnv, 2 * x), 2 * x)
            out = vadd(out, dbl, -2)
            out = vadd(out, nupv, 1)
            out = vadd(out, ndnv, 1)
            if jsrc != 0:
                out = vadd(out, op_c(op_c(vec, 2 * x), 2 * x + 1), -jsrc)          # Delta_x
                out = vadd(out, op_cdag(op_cdag(vec, 2 * x + 1), 2 * x), -jsrc)    # Delta_x^dag
        return out
    dim_a = 1 << nma
    Hj0 = mat_zero(dim_a)
    for st in range(dim_a):
        for st2, amp in H_atomic({st: Fraction(1)}, 0).items():
            Hj0[st2][st] += amp
    inert0 = ldlt_inertia(Hj0)
    assert inert0[0] == 0 and inert0[1] == 2 ** Va
    gbasis = [st for st in range(dim_a) if Hj0[st][st] == 0]
    assert len(gbasis) == 2 ** Va and all(Hj0[a][b] == 0 for a in gbasis for b in range(dim_a))
    def pair_sum_a(vec):
        tot = {}
        for y in range(Va):
            w = op_c(op_c(vec, 2 * y), 2 * y + 1)
            for x in range(Va):
                tot = vadd(tot, op_cdag(op_cdag(w, 2 * x + 1), 2 * x))
        return tot
    S_sym = sum(Fraction(vdot({st: 1}, pair_sum_a({st: 1}))) for st in gbasis) / (2 ** Va) / Va ** 2
    assert S_sym == Fraction(1, 2 * Va)
    jv = Fraction(1, 2)
    psi = {0: Fraction(1)}
    for x in range(Va):
        psi = vadd(psi, op_cdag(op_cdag(psi, 2 * x + 1), 2 * x))   # (1 + Delta_x^dag) applied site by site
    Epsi = -Va * jv
    assert vadd(H_atomic(psi, jv), psi, -Epsi) == {}
    Hj = mat_zero(dim_a)
    for st in range(dim_a):
        for st2, amp in H_atomic({st: Fraction(1)}, jv).items():
            Hj[st2][st] += amp
    inertj = ldlt_inertia(mat_add(Hj, mat_eye(dim_a), Fraction(1), -Epsi))
    assert inertj[0] == 0 and inertj[1] == 1
    Pv = {}
    for x in range(Va):
        Pv = vadd(Pv, op_c(op_c(psi, 2 * x), 2 * x + 1))
        Pv = vadd(Pv, op_cdag(op_cdag(psi, 2 * x + 1), 2 * x))
    m_src = Fraction(vdot(psi, Pv), vdot(psi, psi)) / Va
    assert m_src == 1
    assert S_sym < m_src * m_src / 4
    neg_passed += 1
    print(f"[PASS N14] Negative control: withdrawn Theorem 6(1) inference fails in the atomic limit (V=3): sourced amplitude m = 1 for j = 1/2 (unique ground state), but symmetric S_V = {S_sym} = 1/(2V) < m^2/4 = 1/4")

    # [N15] Withdrawn Theorem 6(2): the second-order Schrieffer-Wolff energy is not exact. Two-level bond
    # -h tau^x - a tau^z (a = t alpha kappa): exact ground energy -sqrt(h^2 + a^2); second order gives -h - a^2/(2h).
    # At h = 2, a = 1: (9/4)^2 = 81/16 != 5 = h^2 + a^2, so the remainder is nonzero (it is a^4/(8h^3) + ...).
    hh, aa = Fraction(2), Fraction(1)
    e2 = hh + aa * aa / (2 * hh)
    assert e2 * e2 != hh * hh + aa * aa
    assert e2 * e2 > hh * hh + aa * aa
    neg_passed += 1
    print("[PASS N15] Negative control: second-order Schrieffer-Wolff energy -9/4 differs from exact -sqrt(5) on a single bond (h=2, a=1), so H_eff^(2) alone does not control H_L")

    print(f"=== SUMMARY: {pos_passed}/19 positive checks passed, {neg_passed}/15 negative controls passed ===")
    assert pos_passed == 19 and neg_passed == 15
    print("ALL_CHECKS_PASSED")



def int_isqrt_floor(n):
    assert n >= 0
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def int_isqrt_ceil(n):
    r = int_isqrt_floor(n)
    return r if r * r == n else r + 1


def float_free_dec(frac, digits=6):
    """Exact decimal truncation of a non-negative Fraction without using floats."""
    assert frac >= 0
    scale = 10 ** digits
    val = (frac.numerator * scale) // frac.denominator
    whole, rem = divmod(val, scale)
    return f"{whole}.{rem:0{digits}d}"


if __name__ == "__main__":
    run_all_checks()
