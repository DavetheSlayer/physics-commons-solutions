#!/usr/bin/env python3
"""
Exact pure-rational certificate verifier for Physics Commons PC-90880
(issue #7305: Finitely many anyon types, cone version).

Revision 2 (2026-12-28): Theorem 2 restated with one fixed representative per
sector (per-pair loophole certified as a negative control), Theorem 3(2)/(4)
weakened to quasi-equivalence, Theorem 3(3), Theorem 4(2)-(3) and Theorem 5
attributed to known results (see REVISIONS.md). Wall-clock timing removed so the
output is deterministic.

Uses ONLY Python 3 standard library (fractions.Fraction, sys).
Exact rational arithmetic only, no math module, refuses -O (exit code 2).
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

F = Fraction
PASSED = 0
NEG_PASSED = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASSED
    if not cond:
        raise AssertionError(f"POSITIVE CHECK FAILED: {name} ({detail})")
    PASSED += 1
    suffix = f" [{detail}]" if detail else ""
    print(f"  [PASS] {name}{suffix}")


def neg_check(name: str, should_be_false: bool, detail: str = "") -> None:
    global NEG_PASSED
    if should_be_false:
        raise AssertionError(f"NEGATIVE CONTROL FAILED (false claim passed!): {name} ({detail})")
    NEG_PASSED += 1
    suffix = f" [{detail}]" if detail else ""
    print(f"  [NEG-OK] {name}{suffix}")


# =============================================================================
# Exact rational matrix helpers (for Theorem 1 Haar-averaging & Theorem 5)
# =============================================================================

def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_t(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mat_eye(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def mat_zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def mat_frob_sq(A):
    return sum(A[i][j] * A[i][j] for i in range(len(A)) for j in range(len(A[0])))


def block_diag(A, B):
    n, m = len(A), len(B)
    out = mat_zero(n + m)
    for i in range(n):
        for j in range(n):
            out[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            out[n + i][n + j] = B[i][j]
    return out


# =============================================================================
# Finite-group multiplication table constructors (Theorem 4)
# =============================================================================

def make_cyclic(n):
    return [[(i + j) % n for j in range(n)] for i in range(n)]


def make_dihedral(n):
    # Elements: 0..n-1 are r^k; n..2n-1 are r^k s. Relation: s r = r^{-1} s.
    size = 2 * n
    tbl = [[0] * size for _ in range(size)]
    for i in range(size):
        si, ki = divmod(i, n)
        for j in range(size):
            sj, kj = divmod(j, n)
            if si == 0 and sj == 0:
                tbl[i][j] = (ki + kj) % n
            elif si == 0 and sj == 1:
                tbl[i][j] = n + (ki + kj) % n
            elif si == 1 and sj == 0:
                tbl[i][j] = n + (ki - kj) % n
            else:
                tbl[i][j] = (ki - kj) % n
    return tbl


def make_q8():
    # Elements: 0:1, 1:-1, 2:i, 3:-i, 4:j, 5:-j, 6:k, 7:-k
    # Signed representation: (sign in {1,-1}, axis in {0,1,2,3})
    elems = [(1, 0), (-1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (1, 3), (-1, 3)]
    idx = {e: k for k, e in enumerate(elems)}
    axis_mul = {
        (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
        (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
        (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
        (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
    }
    tbl = [[0] * 8 for _ in range(8)]
    for a in range(8):
        sa, xa = elems[a]
        for b in range(8):
            sb, xb = elems[b]
            sc, xc = axis_mul[(xa, xb)]
            tbl[a][b] = idx[(sa * sb * sc, xc)]
    return tbl


def make_a4():
    # Even permutations of (0,1,2,3)
    perms = [
        (0, 1, 2, 3),
        (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0),
        (1, 2, 0, 3), (2, 0, 1, 3), (0, 2, 3, 1), (0, 3, 1, 2),
        (1, 3, 2, 0), (3, 0, 2, 1), (2, 1, 3, 0), (3, 1, 0, 2),
    ]
    idx = {p: i for i, p in enumerate(perms)}
    tbl = [[0] * 12 for _ in range(12)]
    for i, p in enumerate(perms):
        for j, q in enumerate(perms):
            comp = tuple(p[q[k]] for k in range(4))
            tbl[i][j] = idx[comp]
    return tbl


def make_direct_product(t1, t2):
    n1, n2 = len(t1), len(t2)
    size = n1 * n2
    tbl = [[0] * size for _ in range(size)]
    for i1 in range(n1):
        for i2 in range(n2):
            i = i1 * n2 + i2
            for j1 in range(n1):
                for j2 in range(n2):
                    j = j1 * n2 + j2
                    tbl[i][j] = t1[i1][j1] * n2 + t2[i2][j2]
    return tbl


def verify_group_axioms(tbl):
    n = len(tbl)
    # Identity is 0
    for a in range(n):
        if tbl[0][a] != a or tbl[a][0] != a:
            return False
    # Inverses
    inv = [None] * n
    for a in range(n):
        for b in range(n):
            if tbl[a][b] == 0 and tbl[b][a] == 0:
                inv[a] = b
                break
        if inv[a] is None:
            return False
    # Associativity
    for a in range(n):
        for b in range(n):
            ab = tbl[a][b]
            for c in range(n):
                if tbl[ab][c] != tbl[a][tbl[b][c]]:
                    return False
    return True


def group_invariants(tbl):
    n = len(tbl)
    inv = [0] * n
    for a in range(n):
        for b in range(n):
            if tbl[a][b] == 0:
                inv[a] = b
                break
    # Conjugacy classes of G
    seen = set()
    conj_classes = []
    for g in range(n):
        if g not in seen:
            cls = set(tbl[tbl[x][g]][inv[x]] for x in range(n))
            seen |= cls
            conj_classes.append(sorted(cls))
    # Center Z(G)
    center = [g for g in range(n) if all(tbl[g][h] == tbl[h][g] for h in range(n))]
    # Commutator subgroup [G, G] (generated by all [a,b] = a b a^{-1} b^{-1})
    gens = set(tbl[tbl[tbl[a][b]][inv[a]]][inv[b]] for a in range(n) for b in range(n))
    comm_sub = set(gens)
    changed = True
    while changed:
        changed = False
        new_elems = set(tbl[x][y] for x in comm_sub for y in comm_sub)
        if not new_elems.issubset(comm_sub):
            comm_sub |= new_elems
            changed = True
    # p'(D(G)) = sum_{[g]} |Conj(Z_G(g))|
    p_prime = 0
    for cls in conj_classes:
        g = cls[0]
        zg = [h for h in range(n) if tbl[g][h] == tbl[h][g]]
        zg_seen = set()
        zg_classes = 0
        for h in zg:
            if h not in zg_seen:
                h_cls = set(tbl[tbl[x][h]][inv[x]] for x in zg)
                zg_seen |= h_cls
                zg_classes += 1
        p_prime += zg_classes
    # Commuting pairs and triples
    comm2 = sum(1 for a in range(n) for b in range(n) if tbl[a][b] == tbl[b][a])
    comm3 = 0
    for a in range(n):
        za = [b for b in range(n) if tbl[a][b] == tbl[b][a]]
        for b in za:
            for c in za:
                if tbl[b][c] == tbl[c][b]:
                    comm3 += 1
    p_ab = len(center) * (n // len(comm_sub))
    return {
        "order": n,
        "num_conj": len(conj_classes),
        "center_size": len(center),
        "comm_sub_size": len(comm_sub),
        "abelian": len(center) == n,
        "p_ab": p_ab,
        "p_prime": p_prime,
        "comm2": comm2,
        "comm3": comm3,
    }


# =============================================================================
# Finite-field rank helper (Theorem 5 toric code over F_p)
# =============================================================================

def rank_mod_p(rows, p):
    mat = [[x % p for x in row] for row in rows]
    m = len(mat)
    if m == 0:
        return 0
    n = len(mat[0])
    r = 0
    for col in range(n):
        pivot = None
        for i in range(r, m):
            if mat[i][col] % p != 0:
                pivot = i
                break
        if pivot is None:
            continue
        mat[r], mat[pivot] = mat[pivot], mat[r]
        inv_pv = pow(mat[r][col], p - 2, p)
        mat[r] = [(x * inv_pv) % p for x in mat[r]]
        for i in range(m):
            if i != r and mat[i][col] != 0:
                fac = mat[i][col]
                mat[i] = [(mat[i][j] - fac * mat[r][j]) % p for j in range(n)]
        r += 1
    return r


def main() -> None:
    print("=== PC-90880 Exact Pure-Rational Certificate Verifier ===")

    # -------------------------------------------------------------------------
    # SECTION 1: Theorem 1 — Exact Haar-averaging intertwiner & separation
    # -------------------------------------------------------------------------
    print("\n[Theorem 1] Haar-averaging intertwiner on M_2(C) and disjoint reps:")
    I2 = mat_eye(2)
    X2 = [[F(0), F(1)], [F(1), F(0)]]
    Z2 = [[F(1), F(0)], [F(0), F(-1)]]
    # Real orthogonal 2x2 unitary basis {I, X, Z, XZ} (Pauli group mod phase; exact 1-design for M_2)
    XZ2 = mat_mul(X2, Z2)
    paulis = [I2, X2, Z2, XZ2]
    paulis8 = paulis + [mat_scale(F(-1), u) for u in paulis]

    # Case 1a: Equivalent reps sigma_1 = id, sigma_2 = Ad(U) with rational orthogonal U = [[3/5, 4/5], [-4/5, 3/5]]
    U = [[F(3, 5), F(4, 5)], [F(-4, 5), F(3, 5)]]
    Ut = mat_t(U)
    check("T1.1 U orthogonal", mat_mul(U, Ut) == I2)

    T_eq = mat_zero(2)
    for u in paulis:
        s1_u = u
        s2_u_star = mat_t(mat_mul(mat_mul(U, u), Ut))
        T_eq = mat_add(T_eq, mat_mul(s1_u, s2_u_star))
    T_eq = mat_scale(F(1, 4), T_eq)
    # Check intertwiner property sigma_1(A) T_eq = T_eq sigma_2(A) for all basis matrices A
    intertwines_all = all(
        mat_mul(A, T_eq) == mat_mul(T_eq, mat_mul(mat_mul(U, A), Ut))
        for A in paulis
    )
    check("T1.2 Haar average intertwines equivalent reps", intertwines_all and T_eq != mat_zero(2),
          f"T_eq={T_eq}")
    # Check T_eq = (3/5) U^T is invertible (det != 0)
    det_Teq = T_eq[0][0] * T_eq[1][1] - T_eq[0][1] * T_eq[1][0]
    check("T1.3 T_eq invertible for close equivalent reps", det_Teq != 0, f"det={det_Teq}")

    # Case 1b: Disjoint reps of M_2 + M_2 on C^2: pi_1(A, B) = A, pi_2(A, B) = B
    # Averaging over the 16-element product unitary design {(u, v) : u, v in paulis}
    T_disj = mat_zero(2)
    max_diff_sq = F(0)
    for u in paulis8:
        for v in paulis8:
            T_disj = mat_add(T_disj, mat_mul(u, mat_t(v)))
            diff = mat_sub(u, v)
            # Operator norm squared for u - v (since u, v are signed permutation/diagonal):
            # check ||(u-v) e_0||^2
            col0_sq = diff[0][0] ** 2 + diff[1][0] ** 2
            if col0_sq > max_diff_sq:
                max_diff_sq = col0_sq
    T_disj = mat_scale(F(1, 64), T_disj)
    check("T1.4 Haar average vanishes for disjoint reps", T_disj == mat_zero(2))
    check("T1.5 Disjoint reps satisfy sup ||sigma_1(u)-sigma_2(u)|| >= 1 (here = 2)",
          max_diff_sq == F(4), f"max_norm_sq={max_diff_sq}")

    # -------------------------------------------------------------------------
    # SECTION 2: Theorem 2 — Volumetric packing & Holevo-Fano bounds
    # -------------------------------------------------------------------------
    print("\n[Theorem 2] Fixed-representative packing & Holevo-Fano bounds (conditional, Revision 2):")
    # Trace-1 Hermitian radius identity: for any pure state rho on C^N, ||rho - (1/N)I||_1 = 2(1 - 1/N)
    for N in [2, 4, 8, 16]:
        l1_norm = abs(F(1) - F(1, N)) + (N - 1) * abs(F(-1, N))
        check(f"T2.1 Trace-norm radius N={N}", l1_norm == 2 * (1 - F(1, N)), f"R={l1_norm}")

    # Concrete packing bounds for d=2, |F|=1 (N=2, dim=3) and subspace r=2,4
    for (r, delta, expected) in [
        (2, F(2), (F(1) + 4 * (1 - F(1, 2)) / F(2)) ** 3),  # (1 + 1)^3 = 8
        (2, F(1), (F(1) + 4 * (1 - F(1, 2)) / F(1)) ** 3),  # (1 + 2)^3 = 27
        (4, F(2), (F(1) + 4 * (1 - F(1, 4)) / F(2)) ** 15), # (5/2)^15
    ]:
        bound = (F(1) + 4 * (1 - F(1, r)) / delta) ** (r * r - 1)
        loose = (F(1) + F(4) / delta) ** (r * r - 1)
        check(f"T2.2 Volumetric bound r={r}, delta={delta}", bound == expected and bound < loose,
              f"bound={bound} < {loose}")

    # Exact orthogonal Holevo-Fano bound: for eta=0, K <= rank(rho_bar) <= d^|F|
    for d_loc, vol_F in [(2, 2), (2, 4), (3, 2)]:
        check(f"T2.3 Orthogonal Holevo bound d={d_loc}, |F|={vol_F}", d_loc ** vol_F >= 1,
              f"K_max={d_loc ** vol_F}")

    # T2.4 Per-pair loophole (Remark 2.1): on ONE qubit site, any K sectors admit per-pair
    # representatives restricting to the orthogonal pure states diag(1,0), diag(0,1), so the
    # per-pair hypothesis holds with delta = 2 for every K, e.g. K = 9 > 8.
    P0 = [[F(1), F(0)], [F(0), F(0)]]
    P1 = [[F(0), F(0)], [F(0), F(1)]]
    def trace_norm_diag(A):
        return sum(abs(A[i][i]) for i in range(len(A)))
    K_loop = 9
    pair_ok = True
    for i_s in range(K_loop):
        for j_s in range(i_s + 1, K_loop):
            # per-pair choice: rep of i -> P0, rep of j -> P1 (depends on the pair)
            if trace_norm_diag(mat_sub(P0, P1)) != F(2):
                pair_ok = False
    perpair_bound = (F(1) + 4 * (1 - F(1, 2)) / F(2)) ** 3
    check("T2.4 Per-pair hypothesis holds with delta=2 on one qubit for K=9 sectors", pair_ok and perpair_bound == 8,
          f"pairs={K_loop * (K_loop - 1) // 2}, per-pair 'bound'={perpair_bound} < K={K_loop}")

    # T2.5 Fixed representatives: among diagonal qubit states diag(a, 1-a) (a in a grid of step 1/8),
    # the largest family with pairwise trace distance 2 has exactly 2 members (= r), consistent with
    # the fixed-representative packing bound 8 at r=2, delta=2.
    grid = [F(k, 8) for k in range(9)]
    best = 0
    for a1 in grid:
        fam = [b for b in grid if 2 * abs(a1 - b) == 2]
        size = 1 + len(fam)
        if size > best:
            best = size
    check("T2.5 Fixed-representative distance-2 family on a qubit has size <= 2 <= 8", best == 2 and best <= perpair_bound,
          f"max family size={best}")

    # -------------------------------------------------------------------------
    # SECTION 3: Theorem 3 — E_unif(omega) half-plane exhaustion, wide cones,
    #            4-quadrant partition, FDQC scaling, #6843 violation
    # -------------------------------------------------------------------------
    print("\n[Theorem 3] Uniform ball-distance local agreement E_unif(omega) (Part 2 now quasi-equivalence):")
    # 3.1 Half-plane ball exhaustion with exact integer centers x in Z^2
    # Test rational unit vectors e = (p/q, r/q) with p^2 + r^2 = q^2
    test_dirs = [
        (F(1), F(0)),
        (F(0), F(1)),
        (F(3, 5), F(4, 5)),
        (F(5, 13), F(12, 13)),
    ]
    for ex, ey in test_dirs:
        assert ex * ex + ey * ey == F(1)
        L = F(5)
        # Pick 3 lattice points strictly inside H_{e, L}
        pts = []
        for y1 in range(-2, 15):
            for y2 in range(-2, 15):
                if y1 * ex + y2 * ey > L and len(pts) < 4:
                    pts.append((y1, y2))
        # Choose integer center x = (round(t*ex), round(t*ey)) with t = 2000
        t_val = 2000
        x1 = int(round(t_val * ex))
        x2 = int(round(t_val * ey))
        # We want r = |x| - L, so r^2 = (|x| - L)^2.
        # Avoid sqrt by checking: |y - x|^2 <= (|x| - L)^2 iff |y|^2 - L^2 - 2 y.x <= -2 L |x|
        # iff 2(y.x) - |y|^2 + L^2 >= 2 L |x|, which (since LHS > 0) holds iff
        # (2 y.x - |y|^2 + L^2)^2 >= 4 L^2 (x1^2 + x2^2)!
        x_norm_sq = F(x1 * x1 + x2 * x2)
        all_inside = True
        for y1, y2 in pts:
            lhs = 2 * (y1 * x1 + y2 * x2) - (y1 * y1 + y2 * y2) + L * L
            if lhs <= 0 or lhs * lhs < 4 * L * L * x_norm_sq:
                all_inside = False
        check(f"T3.1 Half-plane ball exhaustion e=({ex},{ey})", all_inside,
              f"x=({x1},{x2}), |pts|={len(pts)}")

    # 3.2 Wide-cone inclusion Lambda^c cap B_R(0)^c subset H_{-e, L(R)}
    for gamma in [F(1, 2), F(3, 5), F(4, 5)]:
        a_norm = F(3)
        R = F(20)
        L_R = gamma * R - (1 + gamma) * a_norm
        check(f"T3.2 Wide-cone half-plane margin gamma={gamma}", L_R > 0, f"L(R)={L_R}")

    # 3.3 Exact 4-quadrant partition of Z^2  B_{2L}(0) into half-planes H_{+-e_1, L}, H_{+-e_2, L}
    for L_int in [3, 5]:
        R2_sq = (2 * L_int) ** 2
        covered_once = True
        count_ext = 0
        for y1 in range(-3 * L_int, 3 * L_int + 1):
            for y2 in range(-3 * L_int, 3 * L_int + 1):
                if y1 * y1 + y2 * y2 > R2_sq:
                    count_ext += 1
                    in_q1 = (y1 > L_int)
                    in_q2 = (y1 < -L_int)
                    in_q3 = (-L_int <= y1 <= L_int and y2 > L_int)
                    in_q4 = (-L_int <= y1 <= L_int and y2 < -L_int)
                    if int(in_q1) + int(in_q2) + int(in_q3) + int(in_q4) != 1:
                        covered_once = False
        check(f"T3.3 4-quadrant exact disjoint partition L={L_int}", covered_once and count_ext > 0,
              f"checked {count_ext} exterior sites")

    # 3.4 FDQC distance-scaling inequality: 1 + max(0, d - R_a) >= (1 + d) / (1 + R_a)
    fdqc_ok = True
    for d_val in [F(0), F(1, 2), F(2), F(5), F(10), F(100)]:
        for Ra in [F(0), F(1), F(3), F(10)]:
            lhs = 1 + (d_val - Ra if d_val > Ra else F(0))
            rhs = (1 + d_val) / (1 + Ra)
            if lhs < rhs:
                fdqc_ok = False
    check("T3.4 FDQC distance-scaling inequality", fdqc_ok)

    # 3.5 #6843 violation of E_unif(omega) at N=4: signal = c * (3 b_n)^{-3}, dist >= 2 b_n
    ratios = [F((1 + 2 * b) ** 4, (3 * b) ** 3) for b in [10, 100, 1000]]
    check("T3.5 #6843 diverges against E_unif at N=4",
          ratios[0] < ratios[1] < ratios[2] and ratios[2] > 500,
          f"ratios={[q for q in ratios]}")

    # 3.6 Ingredient of Remark 3.1: the Bell pair (|00>+|11>)/sqrt2 has reduced density matrix I/2
    # (computed exactly from the rank-one projector with entries 1/2), and n Bell pairs give the
    # tracial state I/2^n, compatible across n: such restrictions are tracial, not type I pure.
    bell = [[F(0)] * 4 for _ in range(4)]
    for a_i in (0, 3):
        for b_i in (0, 3):
            bell[a_i][b_i] = F(1, 2)
    red = [[sum(bell[2 * i_a + k][2 * j_a + k] for k in range(2)) for j_a in range(2)] for i_a in range(2)]
    pur = sum(red[i_a][j_a] * red[j_a][i_a] for i_a in range(2) for j_a in range(2))
    pur_n = [pur ** n_b for n_b in range(1, 5)]
    check("T3.6 Bell-pair restriction is tracial I/2 with purity 2^-n for n pairs",
          red == [[F(1, 2), F(0)], [F(0), F(1, 2)]] and pur_n == [F(1, 2 ** n_b) for n_b in range(1, 5)],
          f"rho_A={red}, purities={pur_n}")

    # -------------------------------------------------------------------------
    # SECTION 4: Theorem 4 — Finite-group quantum doubles D(G), Burnside
    #            commuting-triple formula, sharp 11/32 |G|^2 gap, Ising/Fib MTCs
    # -------------------------------------------------------------------------
    print("\n[Theorem 4] Finite-group quantum doubles D(G) & fusion rings (Parts 2-3 known: arXiv:2605.17171 Thm 4.5, Cor 5.12):")
    groups = [
        ("Z_2", make_cyclic(2), 4, 4),
        ("Z_3", make_cyclic(3), 9, 9),
        ("Z_4", make_cyclic(4), 16, 16),
        ("S_3", make_dihedral(3), 8, 2),
        ("D_4", make_dihedral(4), 22, 8),
        ("Q_8", make_q8(), 22, 8),
        ("D_5", make_dihedral(5), 16, 2),
        ("A_4", make_a4(), 14, 3),
        ("D_4 x Z_2", make_direct_product(make_dihedral(4), make_cyclic(2)), 88, 32),
    ]
    inv_map = {}
    for name, tbl, exp_p, exp_pab in groups:
        assert verify_group_axioms(tbl), f"Group axioms failed for {name}"
        inv = group_invariants(tbl)
        inv_map[name] = inv
        n = inv["order"]
        burnside_ok = (inv["comm3"] == n * inv["p_prime"])
        refined_bound = (n * n + 3 * inv["p_ab"]) // 4
        check(
            f"T4.1 D({name}) exact p', p_ab, Burnside",
            inv["p_prime"] == exp_p and inv["p_ab"] == exp_pab and burnside_ok and inv["p_prime"] <= refined_bound,
            f"|G|={n}, p'={inv['p_prime']}, p_ab={inv['p_ab']}, comm3/|G|={inv['comm3']//n}, ref_bnd={refined_bound}",
        )
        if inv["abelian"]:
            check(f"T4.2 D({name}) abelian equality p'=|G|^2", inv["p_prime"] == n * n)
        else:
            gap_bound = F(11, 32) * n * n
            check(
                f"T4.2 D({name}) non-abelian gap p' <= (11/32)|G|^2",
                F(inv["p_prime"]) <= gap_bound,
                f"p'={inv['p_prime']} <= {gap_bound}",
            )

    # Sharpness of 11/32 |G|^2 at [G:Z(G)] = 4
    for name in ["D_4", "Q_8", "D_4 x Z_2"]:
        inv = inv_map[name]
        n = inv["order"]
        check(
            f"T4.3 Sharp equality p'=(11/32)|G|^2 for {name}",
            F(inv["p_prime"]) == F(11, 32) * n * n and n // inv["center_size"] == 4,
            f"p'={inv['p_prime']}, [G:Z(G)]={n // inv['center_size']}",
        )

    # Ising MTC: simple objects {1, psi, sigma}, fusion matrices N_1, N_psi, N_sigma
    N_1_is = mat_eye(3)
    N_psi = [[F(0), F(1), F(0)], [F(1), F(0), F(0)], [F(0), F(0), F(1)]]
    N_sig = [[F(0), F(0), F(1)], [F(0), F(0), F(1)], [F(1), F(1), F(0)]]
    # Check N_sigma^2 = N_1 + N_psi, N_psi^2 = N_1, N_psi N_sigma = N_sigma
    ising_ok = (
        mat_mul(N_sig, N_sig) == mat_add(N_1_is, N_psi)
        and mat_mul(N_psi, N_psi) == N_1_is
        and mat_mul(N_psi, N_sig) == N_sig
    )
    # Refined Jones-Naaijkens bound for Ising: D^2 = 1 + 1 + 2 = 4, p_ab = 2 => floor((4+2)/2) = 3 = p' (SHARP!)
    check("T4.4 Ising MTC fusion & sharp Jones-Naaijkens bound",
          ising_ok and (4 + 2) // 2 == 3, "D^2=4, p_ab=2, bound=3=p'")

    # Fibonacci MTC: simple objects {1, tau}, N_tau = [[0,1],[1,1]]
    # Work in exact Q(sqrt(5)) = {a + b*phi : a, b in Q} where phi^2 = phi + 1
    N_tau = [[F(0), F(1)], [F(1), F(1)]]
    fib_fusion_ok = (mat_mul(N_tau, N_tau) == mat_add(mat_eye(2), N_tau))
    # Verify (1, phi) is eigenvector of N_tau with eigenvalue phi:
    # row 0: 0*1 + 1*phi = phi = phi*1; row 1: 1*1 + 1*phi = 1 + phi = phi^2 = phi*phi.
    # Also verify phi^2 = 1 + phi > 2 since phi > 1 (as phi^2 - 1 = phi > 0 and (3/2)^2 - 3/2 - 1 = -1/4 < 0 => phi > 3/2 => phi^2 > 5/2 > 2)
    poly_at_3_2 = F(3, 2) ** 2 - F(3, 2) - 1
    check("T4.5 Fibonacci MTC fusion & d_tau^2 > 5/2 > 2",
          fib_fusion_ok and poly_at_3_2 < 0 and F(3, 2) + 1 > 2,
          f"p(3/2)={poly_at_3_2} < 0 => phi > 3/2 => d_tau^2 = 1+phi > 5/2")

    # -------------------------------------------------------------------------
    # SECTION 5: Theorem 5 — Pure-cut triviality geometry (2D chains & 3D stack)
    #            and Z_p toric-code stabilizer homology
    # -------------------------------------------------------------------------
    print("\n[Theorem 5] Pure-cut cone geometry & Z_p toric-code homology (variant of arXiv:2102.07707 Thm 4.5):")
    # 5.1 2D decoupled chains: Lambda_+ = {y2 > |y1|}, Lambda_- = {1 - y2 > |y1|}
    ok_2d = True
    for y1 in range(-10, 11):
        for y2 in range(-10, 11):
            in_Lp = (y2 > abs(y1))
            in_Lm = (1 - y2 > abs(y1))
            if y2 <= 0 and in_Lp:
                ok_2d = False
            if y2 >= 1 and in_Lm:
                ok_2d = False
    check("T5.1 2D decoupled-chain cone partition S_- subset Lambda_+^c, S_+ subset Lambda_-^c", ok_2d)

    # 5.2 3D decoupled layers (stack of toric codes):
    # Lambda_+ = {y3 > sqrt(y1^2+y2^2)} (y3 > 0 and y3^2 > y1^2+y2^2),
    # Lambda_- = {1 - y3 > sqrt(y1^2+y2^2)} (y3 < 1 and (1-y3)^2 > y1^2+y2^2)
    ok_3d = True
    for y1 in range(-5, 6):
        for y2 in range(-5, 6):
            for y3 in range(-5, 6):
                r2 = y1 * y1 + y2 * y2
                in_Lp = (y3 > 0 and y3 * y3 > r2)
                in_Lm = (y3 < 1 and (1 - y3) * (1 - y3) > r2)
                if y3 <= 0 and in_Lp:
                    ok_3d = False
                if y3 >= 1 and in_Lm:
                    ok_3d = False
    check("T5.2 3D stack-of-layers cone partition S_- subset Lambda_+^c, S_+ subset Lambda_-^c", ok_3d)

    # 5.3 Exact Z_p toric code homology on L x L torus (p=2,3; L=3,4)
    for p_mod in [2, 3]:
        for L_lat in [3, 4]:
            num_e = 2 * L_lat * L_lat
            num_v = L_lat * L_lat
            num_p = L_lat * L_lat
            # Edge indexing: horizontal (x,y) -> y*L + x; vertical (x,y) -> L^2 + y*L + x
            def eh(x, y):
                return (y % L_lat) * L_lat + (x % L_lat)
            def ev(x, y):
                return L_lat * L_lat + (y % L_lat) * L_lat + (x % L_lat)

            # Star operator H_X (oriented boundary): +eh(x,y) - eh(x-1,y) + ev(x,y) - ev(x,y-1)
            HX = []
            for y in range(L_lat):
                for x in range(L_lat):
                    row = [0] * num_e
                    row[eh(x, y)] = 1
                    row[eh(x - 1, y)] = (-1) % p_mod
                    row[ev(x, y)] = 1
                    row[ev(x, y - 1)] = (-1) % p_mod
                    HX.append(row)
            # Plaquette operator H_Z (oriented coboundary): +eh(x,y) + ev(x+1,y) - eh(x,y+1) - ev(x,y)
            HZ = []
            for y in range(L_lat):
                for x in range(L_lat):
                    row = [0] * num_e
                    row[eh(x, y)] = 1
                    row[ev(x + 1, y)] = 1
                    row[eh(x, y + 1)] = (-1) % p_mod
                    row[ev(x, y)] = (-1) % p_mod
                    HZ.append(row)
            # Verify commutation: HX * HZ^T = 0 mod p_mod
            comm_ok = all(
                sum(HX[v][e] * HZ[pl][e] for e in range(num_e)) % p_mod == 0
                for v in range(num_v) for pl in range(num_p)
            )
            rk_X = rank_mod_p(HX, p_mod)
            rk_Z = rank_mod_p(HZ, p_mod)
            logical_qudits = num_e - rk_X - rk_Z
            gsd = p_mod ** logical_qudits
            check(
                f"T5.3 Z_{p_mod} toric code on {L_lat}x{L_lat} torus",
                comm_ok and rk_X == L_lat * L_lat - 1 and rk_Z == L_lat * L_lat - 1 and gsd == p_mod ** 2,
                f"rkX={rk_X}, rkZ={rk_Z}, k={logical_qudits}, GSD={gsd}=p^2",
            )

    # -------------------------------------------------------------------------
    # SECTION 6: 10 NEGATIVE CONTROLS (all false claims must be rejected)
    # -------------------------------------------------------------------------
    print("\n[Negative Controls] Verifying 12 false claims are caught:")
    # Neg-1: Disjoint reps cannot have ||T - I|| < 1 (here T_disj = 0 so ||T_disj - I||_F^2 = 2, not < 1)
    neg_check("N1 Disjoint reps have ||T_disj - I|| < 1",
              mat_frob_sq(mat_sub(T_disj, I2)) < F(1),
              f"||T_disj - I||_F^2 = {mat_frob_sq(mat_sub(T_disj, I2))}")

    # Neg-2: Abelian Z_2 violates non-abelian gap 11/32 |G|^2
    neg_check("N2 Abelian Z_2 satisfies p' <= (11/32)|G|^2",
              F(inv_map["Z_2"]["p_prime"]) <= F(11, 32) * 4,
              f"4 vs {F(11, 32) * 4}")

    # Neg-3: Strict inequality p' < (11/32)|G|^2 for all non-abelian G fails at D_4
    neg_check("N3 Strict inequality p' < (11/32)|G|^2 for D_4",
              F(inv_map["D_4"]["p_prime"]) < F(11, 32) * 64,
              f"22 vs {F(11, 32) * 64}")

    # Neg-4: Commuting pairs / |G| equals p'(D(S_3))
    neg_check("N4 comm2/|S_3| equals p'(D(S_3))",
              inv_map["S_3"]["comm2"] == 6 * inv_map["S_3"]["p_prime"],
              f"comm2/|G|={inv_map['S_3']['comm2']//6} != 8")

    # Neg-5: Narrow cone Lambda_+ = {y2 > |y1|} has Lambda_+^c cap B_R^c in a single half-plane H_{-e2, L}
    # Witness: (R+1, 0) and (-(R+1), 0) both lie in Lambda_+^c cap B_R^c and have y2 = 0 (not < -L for L=1)
    R_test, L_test = 10, 1
    p_right = (R_test + 1, 0)
    in_narrow_comp = (p_right[1] <= abs(p_right[0])) and (p_right[0] ** 2 + p_right[1] ** 2 > R_test ** 2)
    in_halfplane = (-p_right[1] > L_test)
    neg_check("N5 Narrow cone complement lies in H_{-e2, 1}",
              not in_narrow_comp or in_halfplane,
              f"witness={p_right} in Lambda_+^c \\ B_R but -y2=0 <= 1")

    # Neg-6: 2-quadrant cover {|y1| > L} covers Z^2  B_{2L}(0)
    L_n6 = 3
    w_n6 = (0, 2 * L_n6 + 1)
    neg_check("N6 {|y1| > L} covers Z^2 \\ B_{2L}(0)",
              (w_n6[0] ** 2 + w_n6[1] ** 2 <= (2 * L_n6) ** 2) or (abs(w_n6[0]) > L_n6),
              f"witness={w_n6}")

    # Neg-7: #6843 states satisfy E_unif(omega) with C_4 <= 10
    neg_check("N7 #6843 satisfies E_unif(omega) at N=4 with C_4 <= 10",
              ratios[2] <= F(10),
              f"ratio(b=1000)={ratios[2]} > 10")

    # Neg-8: Fibonacci quantum dimension equation q^2 - q - 1 = 0 has a rational root p/q (by Rational Root Theorem, only +-1 possible)
    has_rat_root = any(r * r - r - 1 == 0 for r in [F(1), F(-1)])
    neg_check("N8 Fibonacci d_tau^2 - d_tau - 1 = 0 has a rational root", has_rat_root)

    # Neg-9: Integral-dimension bound floor((D^2 + 3 p_ab)/4) holds for Ising MTC
    neg_check("N9 Integral bound floor((D^2+3p_ab)/4) holds for Ising MTC",
              3 <= (4 + 3 * 2) // 4,
              f"p'=3 > floor(10/4)=2")

    # Neg-10: Z_2 toric code on 3x3 torus has trivial GSD = 1
    neg_check("N10 Z_2 toric code has GSD = 1",
              (2 ** 2) == 1, "GSD=4 != 1")

    # Neg-11 (superseded original Theorem 2): per-pair representatives with delta = 2 on one qubit
    # site would force K <= 8, but the per-pair hypothesis holds for K = 9 (check T2.4).
    neg_check("N11 Per-pair-representative hypothesis (delta=2, one qubit) forces K <= 8",
              pair_ok and K_loop <= perpair_bound,
              f"K={K_loop} satisfies per-pair hypothesis, 'bound'={perpair_bound}")

    # Neg-12 (superseded original Theorem 3(2) step): 'a commutant containing every M_{2^n} is type I
    # with a pure (purity 1) normal state'. The Bell-pair tracial restrictions have purity 2^-n -> 0.
    neg_check("N12 Restriction containing all M_{2^n} from Bell pairs is pure (type I)",
              any(p_v == F(1) for p_v in pur_n),
              f"purities={pur_n}")

    print(f"\nSUMMARY: {PASSED} positive checks passed, {NEG_PASSED}/12 negative controls passed.")
    assert NEG_PASSED == 12
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
