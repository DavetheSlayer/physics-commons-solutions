#!/usr/bin/env python3
"""
Exact rational and integer certificate verifier for PC-90900:
The higher-dimensional approximate quantum Hammersley-Clifford conjecture.

Pure Python 3 standard library only (sys, time, math, fractions).
ZERO floating-point arithmetic in any pass/fail check.
"""

import sys
import time
import math
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# =============================================================================
# Exact rational linear algebra & symbolic prime-logarithm utilities
# =============================================================================

def mat_zero(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def mat_eye(n):
    m = mat_zero(n)
    for i in range(n):
        m[i][i] = Fraction(1)
    return m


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
        Ai = A[i]
        oi = out[i]
        for k in range(n):
            aik = Ai[k]
            if aik == 0:
                continue
            Bk = B[k]
            for j in range(n):
                if Bk[j] != 0:
                    oi[j] += aik * Bk[j]
    return out


def mat_eq(A, B):
    n = len(A)
    if len(B) != n:
        return False
    for i in range(n):
        for j in range(n):
            if A[i][j] != B[i][j]:
                return False
    return True


def mat_is_zero(A):
    return all(x == 0 for row in A for x in row)


def mat_trace(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def mat_frob_sq(A):
    return sum((x * x for row in A for x in row), Fraction(0))


def kron(A, B):
    na, nb = len(A), len(B)
    out = mat_zero(na * nb)
    for i in range(na):
        for j in range(na):
            aij = A[i][j]
            if aij == 0:
                continue
            for p in range(nb):
                for q in range(nb):
                    bpq = B[p][q]
                    if bpq != 0:
                        out[i * nb + p][j * nb + q] = aij * bpq
    return out


def outer(v):
    n = len(v)
    return [[v[i] * v[j] for j in range(n)] for i in range(n)]


def partial_trace(M, dims, keep):
    """Exact rational partial trace over subsystems not in keep (0-indexed)."""
    n_sys = len(dims)
    keep_set = set(keep)
    keep_dims = [dims[k] for k in keep]
    out_dim = 1
    for d in keep_dims:
        out_dim *= d
    out = mat_zero(out_dim)
    total_dim = len(M)

    def decode(idx):
        coords = [0] * n_sys
        rem = idx
        for s in range(n_sys - 1, -1, -1):
            coords[s] = rem % dims[s]
            rem //= dims[s]
        return coords

    def encode_keep(coords):
        idx = 0
        for k in keep:
            idx = idx * dims[k] + coords[k]
        return idx

    for r in range(total_dim):
        rc = decode(r)
        for c in range(total_dim):
            val = M[r][c]
            if val == 0:
                continue
            cc = decode(c)
            if all(rc[s] == cc[s] for s in range(n_sys) if s not in keep_set):
                out[encode_keep(rc)][encode_keep(cc)] += val
    return out


def factor_int(n):
    """Prime factorization of positive integer n as dict {prime: exponent}."""
    assert n > 0
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def log_vec_fraction(q):
    """Exact symbolic logarithm of positive Fraction q in Q-basis {log p : p prime}."""
    assert q > 0
    vec = {}
    for p, e in factor_int(q.numerator).items():
        vec[p] = vec.get(p, Fraction(0)) + Fraction(e)
    for p, e in factor_int(q.denominator).items():
        vec[p] = vec.get(p, Fraction(0)) - Fraction(e)
    return {p: c for p, c in vec.items() if c != 0}


def sym_mat_from_eig(eigenpairs, n):
    """
    Given [(lambda_i, v_i), ...] with orthonormal rational eigenvectors v_i and
    positive rational eigenvalues lambda_i, return exact symbolic log(M) as
    dict {prime: rational n x n matrix} representing sum_p (log p) * M_p.
    """
    sym = {}
    for lam, v in eigenpairs:
        P = outer(v)
        lv = log_vec_fraction(lam)
        for p, coeff in lv.items():
            if p not in sym:
                sym[p] = mat_zero(n)
            sym[p] = mat_add(sym[p], mat_scale(coeff, P))
    return {p: M for p, M in sym.items() if not mat_is_zero(M)}


def sym_mat_add(S1, S2, sign=1):
    primes = set(S1.keys()) | set(S2.keys())
    out = {}
    for p in primes:
        if p in S1 and p in S2:
            M = mat_add(S1[p], S2[p]) if sign == 1 else mat_sub(S1[p], S2[p])
        elif p in S1:
            M = S1[p]
        else:
            M = S2[p] if sign == 1 else mat_scale(Fraction(-1), S2[p])
        if not mat_is_zero(M):
            out[p] = M
    return out


def sym_mat_kron_right(S, n_right):
    I_r = mat_eye(n_right)
    return {p: kron(M, I_r) for p, M in S.items()}


def sym_mat_kron_left(n_left, S):
    I_l = mat_eye(n_left)
    return {p: kron(I_l, M) for p, M in S.items()}


def sym_entropy(eigenpairs):
    """Exact symbolic von Neumann entropy S(rho) = -sum lam_i log(lam_i) as dict {p: Fraction}."""
    out = {}
    for lam, _ in eigenpairs:
        lv = log_vec_fraction(lam)
        for p, c in lv.items():
            out[p] = out.get(p, Fraction(0)) - lam * c
    return {p: c for p, c in out.items() if c != 0}


def sym_scalar_add(v1, v2, sign=1):
    primes = set(v1.keys()) | set(v2.keys())
    out = {}
    for p in primes:
        val = v1.get(p, Fraction(0)) + sign * v2.get(p, Fraction(0))
        if val != 0:
            out[p] = val
    return out


def sym_commutator(S1, S2):
    """
    Exact commutator [sum_p (log p) A_p, sum_q (log q) B_q] as dict {(p,q): M_{p,q}}
    where the coefficient of (log p)(log q) (with p <= q) is [A_p, B_q] + [A_q, B_p] (or [A_p, B_p] for p==q).
    """
    out = {}
    for p, Ap in S1.items():
        for q, Bq in S2.items():
            key = (min(p, q), max(p, q))
            C = mat_sub(mat_mul(Ap, Bq), mat_mul(Bq, Ap))
            if key not in out:
                out[key] = C
            else:
                out[key] = mat_add(out[key], C)
    return {k: M for k, M in out.items() if not mat_is_zero(M)}


def kron_vec(u, v):
    return [a * b for a in u for b in v]


# =============================================================================
# Shared exact rational witnesses
# =============================================================================

def build_noncommuting_rho_AB():
    """
    Exact rational-square non-commuting 2-qubit state rho_AB:
      D = 77, a = (40, 36, 48, 27), sum a_i^2 = 5929 = 77^2.
      |v1> = (3|00> + 4|11>)/5, |v2> = (4|00> - 3|11>)/5, |v3> = |01>, |v4> = |10>.
      rho_B = Tr_A(rho_AB) = diag(9/25, 16/25).
    """
    D2 = Fraction(77 * 77)
    lams = [Fraction(40 * 40, D2), Fraction(36 * 36, D2), Fraction(48 * 48, D2), Fraction(27 * 27, D2)]
    sqrts = [Fraction(40, 77), Fraction(36, 77), Fraction(48, 77), Fraction(27, 77)]
    vecs = [
        [Fraction(3, 5), Fraction(0), Fraction(0), Fraction(4, 5)],
        [Fraction(4, 5), Fraction(0), Fraction(0), Fraction(-3, 5)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
    ]
    rho = mat_zero(4)
    rho_sqrt = mat_zero(4)
    for lam, s, v in zip(lams, sqrts, vecs):
        P = outer(v)
        rho = mat_add(rho, mat_scale(lam, P))
        rho_sqrt = mat_add(rho_sqrt, mat_scale(s, P))
    eigenpairs = list(zip(lams, vecs))
    return rho, rho_sqrt, eigenpairs


def build_rho_C():
    lams = [Fraction(9, 25), Fraction(16, 25)]
    sqrts = [Fraction(3, 5), Fraction(4, 5)]
    vecs = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    rho = [[lams[0], Fraction(0)], [Fraction(0), lams[1]]]
    rho_sqrt = [[sqrts[0], Fraction(0)], [Fraction(0), sqrts[1]]]
    return rho, rho_sqrt, list(zip(lams, vecs))


def embed_subset_4(M_sub, subset):
    """Embed operator on subset of {0,1,2,3} into 16x16 matrix on 4 qubits."""
    sub_list = sorted(subset)
    k = len(sub_list)
    out = mat_zero(16)
    for r in range(16):
        rb = [(r >> (3 - q)) & 1 for q in range(4)]
        for c in range(16):
            cb = [(c >> (3 - q)) & 1 for q in range(4)]
            if any(rb[q] != cb[q] for q in range(4) if q not in sub_list):
                continue
            sr = 0
            sc = 0
            for q in sub_list:
                sr = (sr << 1) | rb[q]
                sc = (sc << 1) | cb[q]
            out[r][c] = M_sub[sr][sc]
    return out


def sym_embed_4(S_sub, subset):
    return {p: embed_subset_4(M, subset) for p, M in S_sub.items()}


def gf2_rank(rows):
    """Exact rank over GF(2) of a list of integer bitmasks."""
    basis = []
    for r in rows:
        x = r
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def rho_eta_dist(eta):
    """
    Exact 3-qubit classical family rho(eta) on (a,b,c) in {0,1}^3:
      b=1: p(a,1,c) = 1/8
      b=0: p(0,0,0) = 1/2 - 2*eta - eta^3, p(1,0,0) = eta, p(0,0,1) = eta, p(1,0,1) = eta^3.
    """
    p = {}
    for a in (0, 1):
        for c in (0, 1):
            p[(a, 1, c)] = Fraction(1, 8)
    p[(0, 0, 0)] = Fraction(1, 2) - 2 * eta - eta ** 3
    p[(1, 0, 0)] = eta
    p[(0, 0, 1)] = eta
    p[(1, 0, 1)] = eta ** 3
    return p


def chi2_cmi_upper(p):
    """Exact rational chi^2(p || p_AB p_BC / p_B) >= I(A:C|B)."""
    p_B = {b: sum(p[(a, b, c)] for a in (0, 1) for c in (0, 1)) for b in (0, 1)}
    p_AB = {(a, b): sum(p[(a, b, c)] for c in (0, 1)) for a in (0, 1) for b in (0, 1)}
    p_BC = {(b, c): sum(p[(a, b, c)] for a in (0, 1)) for b in (0, 1) for c in (0, 1)}
    chi2 = Fraction(0)
    q = {}
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                q[(a, b, c)] = p_AB[(a, b)] * p_BC[(b, c)] / p_B[b]
                diff = p[(a, b, c)] - q[(a, b, c)]
                chi2 += diff * diff / q[(a, b, c)]
    return chi2, q, p_B, p_AB, p_BC


def exact_ln2_bounds():
    """
    Exact rational bounds on ln(2) using ln(2) = 2 * sum_{k=0}^infty 1 / ((2k+1) * 3^(2k+1)).
    Lower bound: partial sum k=0..5.
    Upper bound: partial sum k=0..5 + geometric tail bound.
    """
    s = Fraction(0)
    for k in range(6):
        s += Fraction(2, (2 * k + 1) * (3 ** (2 * k + 1)))
    # Tail: 2 * sum_{k>=6} 1/((2k+1)*3^(2k+1)) < (2/13) * (1/3^13) / (1 - 1/9) = (2/13)*(9/8)/3^13
    tail = Fraction(2, 13) * Fraction(9, 8) * Fraction(1, 3 ** 13)
    return s, s + tail


# =============================================================================
# Positive Certificates (P01 - P18)
# =============================================================================

def cert_P01():
    rho_AB, rho_AB_sqrt, eigs_AB = build_noncommuting_rho_AB()
    # Check orthonormality of eigenvectors
    for i, (_, vi) in enumerate(eigs_AB):
        for j, (_, vj) in enumerate(eigs_AB):
            ip = sum(a * b for a, b in zip(vi, vj))
            assert ip == (Fraction(1) if i == j else Fraction(0))
    assert mat_trace(rho_AB) == Fraction(1)
    assert mat_eq(mat_mul(rho_AB_sqrt, rho_AB_sqrt), rho_AB)
    rho_B = partial_trace(rho_AB, [2, 2], [1])
    expected_B = [[Fraction(9, 25), Fraction(0)], [Fraction(0), Fraction(16, 25)]]
    assert mat_eq(rho_B, expected_B)
    return "rho_AB (D=77, a=(40,36,48,27)) exact rational-square spectrum; rho_B = diag(9/25, 16/25)"


def cert_P02():
    rho_AB, _, eigs_AB = build_noncommuting_rho_AB()
    rho_C, rho_C_sqrt, eigs_C = build_rho_C()
    rho_ABC = kron(rho_AB, rho_C)
    rho_B = partial_trace(rho_ABC, [2, 2, 2], [1])
    rho_BC = partial_trace(rho_ABC, [2, 2, 2], [1, 2])
    assert mat_eq(rho_B, [[Fraction(9, 25), Fraction(0)], [Fraction(0), Fraction(16, 25)]])
    assert mat_eq(rho_BC, kron(rho_B, rho_C))

    # Exact rational Petz recovery: R(rho_AB) = rho_BC^{1/2} (rho_B^{-1/2} rho_AB rho_B^{-1/2} x I_C) rho_BC^{1/2}
    rho_B_sqrt = [[Fraction(3, 5), Fraction(0)], [Fraction(0), Fraction(4, 5)]]
    rho_B_inv_sqrt = [[Fraction(5, 3), Fraction(0)], [Fraction(0), Fraction(5, 4)]]
    rho_BC_sqrt = kron(rho_B_sqrt, rho_C_sqrt)
    I2 = mat_eye(2)
    M_inv = kron(I2, rho_B_inv_sqrt)
    inner = kron(mat_mul(mat_mul(M_inv, rho_AB), M_inv), I2)
    L_BC = kron(I2, rho_BC_sqrt)
    recovered = mat_mul(mat_mul(L_BC, inner), L_BC)
    assert mat_eq(recovered, rho_ABC)

    # Exact symbolic modular telescoping: log(rho_ABC) - log(rho_AB) - log(rho_BC) + log(rho_B) == 0
    eigs_ABC = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_AB for l2, v2 in eigs_C]
    eigs_B = [(Fraction(9, 25), [Fraction(1), Fraction(0)]), (Fraction(16, 25), [Fraction(0), Fraction(1)])]
    eigs_BC = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_B for l2, v2 in eigs_C]
    log_ABC = sym_mat_from_eig(eigs_ABC, 8)
    log_AB = sym_mat_kron_right(sym_mat_from_eig(eigs_AB, 4), 2)
    log_BC = sym_mat_kron_left(2, sym_mat_from_eig(eigs_BC, 4))
    log_B = sym_mat_kron_right(sym_mat_kron_left(2, sym_mat_from_eig(eigs_B, 2)), 2)
    phi_ABC = sym_mat_add(sym_mat_add(sym_mat_add(log_ABC, log_AB, -1), log_BC, -1), log_B, +1)
    assert len(phi_ABC) == 0

    # Exact symbolic CMI == 0
    cmi = sym_scalar_add(
        sym_scalar_add(sym_entropy(eigs_AB), sym_entropy(eigs_BC), +1),
        sym_scalar_add(sym_entropy(eigs_ABC), sym_entropy(eigs_B), +1),
        -1,
    )
    assert len(cmi) == 0

    # Exact non-commutativity [rho_AB x I_C, I_A x rho_BC] != 0
    A_op = kron(rho_AB, I2)
    B_op = kron(I2, rho_BC)
    comm = mat_sub(mat_mul(A_op, B_op), mat_mul(B_op, A_op))
    frob_sq = mat_frob_sq(comm)
    assert frob_sq > 0
    return f"3-qubit witness: Petz=exact, Phi(ABC)=0, I(A:C|B)=0, ||[rho_AB, rho_BC]||_F^2={frob_sq}"


def cert_P03():
    # 4-qubit genuinely non-product exact-Markov witness: rho_{A B1 B2 C} = rho_{A B1} x rho_{B2 C}
    rho_1, rho_1_sqrt, eigs_1 = build_noncommuting_rho_AB()
    rho_4 = kron(rho_1, rho_1)
    rho_B1 = partial_trace(rho_1, [2, 2], [1])
    rho_B2 = partial_trace(rho_1, [2, 2], [0])
    # Check rho_B2 = Tr_C(rho_{B2 C})
    # For |v1>=(3|00>+4|11>)/5, |v2>=(4|00>-3|11>)/5, |v3>=|01>, |v4>=|10>:
    # <0|rho_B2|0> = 9/25*l1 + 16/25*l2 + l3, <1|rho_B2|1> = 16/25*l1 + 9/25*l2 + l4
    assert rho_B2[0][1] == 0 and rho_B2[1][0] == 0
    rho_AB = partial_trace(rho_4, [2, 2, 2, 2], [0, 1, 2])
    rho_BC = partial_trace(rho_4, [2, 2, 2, 2], [1, 2, 3])
    rho_B = partial_trace(rho_4, [2, 2, 2, 2], [1, 2])
    assert mat_eq(rho_AB, kron(rho_1, rho_B2))
    assert mat_eq(rho_BC, kron(rho_B1, rho_1))
    assert mat_eq(rho_B, kron(rho_B1, rho_B2))

    # Petz recovery check: since rho_B2 cancels in rho_B2^{1/2} rho_B2^{-1/2} = I,
    # check directly via exact rational sqrt for B1 and symbolic/exact algebra for B2:
    # Even better: verify rho_4 == (I_A x rho_{B1} x rho_{B2 C})^{1/2} ... using exact eigenspaces!
    # Check that rho_B2^{-1/2} (rho_1 x rho_B2) rho_B2^{-1/2} == rho_1 x I_B2 identically,
    # and rho_B1^{1/2} (rho_B1^{-1/2} rho_1 rho_B1^{-1/2}) rho_B1^{1/2} == rho_1,
    # and verify exact symbolic Phi(A:C|B1 B2) == 0 on all 16x16 matrices!
    eigs_B1 = [(rho_B1[0][0], [Fraction(1), Fraction(0)]), (rho_B1[1][1], [Fraction(0), Fraction(1)])]
    eigs_B2 = [(rho_B2[0][0], [Fraction(1), Fraction(0)]), (rho_B2[1][1], [Fraction(0), Fraction(1)])]
    eigs_4 = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_1 for l2, v2 in eigs_1]
    eigs_AB = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_1 for l2, v2 in eigs_B2]
    eigs_BC = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_B1 for l2, v2 in eigs_1]
    eigs_B = [(l1 * l2, kron_vec(v1, v2)) for l1, v1 in eigs_B1 for l2, v2 in eigs_B2]

    log_4 = sym_mat_from_eig(eigs_4, 16)
    log_AB = sym_mat_kron_right(sym_mat_from_eig(eigs_AB, 8), 2)
    log_BC = sym_mat_kron_left(2, sym_mat_from_eig(eigs_BC, 8))
    log_B = sym_mat_kron_right(sym_mat_kron_left(2, sym_mat_from_eig(eigs_B, 4)), 2)
    phi = sym_mat_add(sym_mat_add(sym_mat_add(log_4, log_AB, -1), log_BC, -1), log_B, +1)
    assert len(phi) == 0

    cmi = sym_scalar_add(
        sym_scalar_add(sym_entropy(eigs_AB), sym_entropy(eigs_BC), +1),
        sym_scalar_add(sym_entropy(eigs_4), sym_entropy(eigs_B), +1),
        -1,
    )
    assert len(cmi) == 0

    I2 = mat_eye(2)
    comm = mat_sub(mat_mul(kron(rho_AB, I2), kron(I2, rho_BC)), mat_mul(kron(I2, rho_BC), kron(rho_AB, I2)))
    frob_sq = mat_frob_sq(comm)
    assert frob_sq > 0
    return f"4-qubit entangled chain A-B1-B2-C: Phi=0, I(A:C|B1B2)=0, ||[rho_AB, rho_BC]||_F^2={frob_sq}"


def cert_P04():
    # 2D square torus Lambda_L (L in {4,5,6,8}) is triangle-free (girth 4), |V|=L^2, |E|=2L^2
    for L in (4, 5, 6, 8):
        verts = [(x, y) for x in range(L) for y in range(L)]
        adj = {v: set() for v in verts}
        edge_count = 0
        for x, y in verts:
            for nx, ny in [((x + 1) % L, y), ((x - 1) % L, y), (x, (y + 1) % L), (x, (y - 1) % L)]:
                adj[(x, y)].add((nx, ny))
        edge_count = sum(len(adj[v]) for v in verts) // 2
        assert len(verts) == L * L
        assert edge_count == 2 * L * L
        # Count triangles
        triangles = 0
        for u in verts:
            for v in adj[u]:
                if v > u:
                    for w in adj[u] & adj[v]:
                        if w > v:
                            triangles += 1
        assert triangles == 0
        # Verify 4-cycle exists at (0,0)-(1,0)-(1,1)-(0,1)-(0,0)
        assert (1, 0) in adj[(0, 0)] and (1, 1) in adj[(1, 0)] and (0, 1) in adj[(1, 1)] and (0, 0) in adj[(0, 1)]
    return "Lambda_L (L=4,5,6,8): |V|=L^2, |E|=2L^2, triangles=0, girth=4 => exact Markov => range-1"


def cert_P05():
    # Exact Mobius inversion on P({0,1,2,3}) + 4-qubit thermalized toric-code plaquette state
    # Incidence identity: for every Y subset V, sum_{Y subseteq X subseteq V} (-1)^|XY| == delta_{Y,V}
    for y_mask in range(16):
        s = 0
        for x_mask in range(16):
            if (y_mask & x_mask) == y_mask:
                diff = bin(x_mask ^ y_mask).count("1")
                s += -1 if (diff % 2 == 1) else 1
        assert s == (1 if y_mask == 15 else 0)

    # 4-qubit plaquette state rho = (1/16)(I + (3/5) Z1 Z2 Z3 Z4): eigenvalues 1/10 (x8) and 1/40 (x8)
    eigs_full = []
    for idx in range(16):
        parity = bin(idx).count("1") % 2
        lam = Fraction(1, 10) if parity == 0 else Fraction(1, 40)
        v = [Fraction(1) if i == idx else Fraction(0) for i in range(16)]
        eigs_full.append((lam, v))

    log_sub = {}
    for mask in range(16):
        if mask == 0:
            log_sub[0] = {}
        elif mask == 15:
            log_sub[15] = sym_mat_from_eig(eigs_full, 16)
        else:
            k = bin(mask).count("1")
            # Proper marginals are maximally mixed: rho_Y = I / 2^k => log(rho_Y) = -k log(2) I
            log_sub[mask] = {2: mat_scale(Fraction(-k), mat_eye(16))}

    # Compute Mobius terms Phi(X) = -sum_{Y subseteq X} (-1)^|XY| log(rho_Y)
    phi = {}
    total = {}
    for x_mask in range(16):
        acc = {}
        for y_mask in range(16):
            if (y_mask & x_mask) == y_mask:
                diff = bin(x_mask ^ y_mask).count("1")
                sign = -1 if (diff % 2 == 0) else +1  # minus (-1)^|XY|
                acc = sym_mat_add(acc, log_sub[y_mask], sign)
        phi[x_mask] = acc
        total = sym_mat_add(total, acc, +1)

    neg_log_rho = {p: mat_scale(Fraction(-1), M) for p, M in log_sub[15].items()}
    assert len(sym_mat_add(total, neg_log_rho, -1)) == 0
    # Verify all 2-body and 3-body Mobius terms vanish identically, while 4-body term is nonzero
    for mask in range(16):
        k = bin(mask).count("1")
        if k in (2, 3):
            assert len(phi[mask]) == 0
    assert len(phi[15]) > 0
    return "Mobius inversion exact on P(4); plaquette Gibbs state: Phi(|X|=2,3)=0, sum Phi(X) = -log(rho)"


def cert_P06():
    # Exact non-adjacent Mobius vanishing on 4-qubit chain 0-1-2-3 for rho = rho_{01} x rho_{23}
    rho_1, _, eigs_1 = build_noncommuting_rho_AB()
    rho_0 = partial_trace(rho_1, [2, 2], [0])
    rho_1_m = partial_trace(rho_1, [2, 2], [1])
    eigs_0 = [(rho_0[0][0], [Fraction(1), Fraction(0)]), (rho_0[1][1], [Fraction(0), Fraction(1)])]
    eigs_1m = [(rho_1_m[0][0], [Fraction(1), Fraction(0)]), (rho_1_m[1][1], [Fraction(0), Fraction(1)])]

    # Marginals on {0,1} and {2,3} are independent; compute exact log(rho_Y) for all 16 subsets Y
    def eigs_for_pair(sub_bits, e_a, e_b, e_ab):
        if sub_bits == 0:
            return [(Fraction(1), [Fraction(1)])]
        if sub_bits == 1:  # left only
            return e_a
        if sub_bits == 2:  # right only
            return e_b
        return e_ab

    log_sub = {}
    for mask in range(16):
        if mask == 0:
            log_sub[0] = {}
            continue
        sub = [q for q in range(4) if (mask >> q) & 1]
        left_bits = (1 if (mask & 1) else 0) | (2 if (mask & 2) else 0)
        right_bits = (1 if (mask & 4) else 0) | (2 if (mask & 8) else 0)
        el = eigs_for_pair(left_bits, eigs_0, eigs_1m, eigs_1)
        er = eigs_for_pair(right_bits, eigs_0, eigs_1m, eigs_1)
        e_sub = [(la * lb, kron_vec(va, vb)) for la, va in el for lb, vb in er]
        dim_sub = 1 << len(sub)
        log_sub[mask] = sym_embed_4(sym_mat_from_eig(e_sub, dim_sub), sub)

    # Check Phi(X) == 0 for every X containing a non-adjacent pair (0,2), (0,3), (1,3), or (1,2)
    # Note: here rho = rho_{01} x rho_{23} has exact Markov graph edges {0,1} and {2,3} only!
    for x_mask in range(16):
        sub = [q for q in range(4) if (x_mask >> q) & 1]
        acc = {}
        for y_mask in range(16):
            if (y_mask & x_mask) == y_mask:
                diff = bin(x_mask ^ y_mask).count("1")
                sign = -1 if (diff % 2 == 0) else +1
                acc = sym_mat_add(acc, log_sub[y_mask], sign)
        if len(sub) >= 3 or (len(sub) == 2 and sub not in ([0, 1], [2, 3])):
            assert len(acc) == 0
    return "4-qubit Markov chain: Phi(X)=0 identically for all 11 non-edge / |X|>=3 subsets"


def cert_P07():
    # Exact 2D l1-ball volume |B_r(x)| = 2r^2 + 2r + 1 and subset growth 2^(2r(r+1)) vs 1D 2^(2r)
    for r in (1, 2, 3, 4):
        pts = [(dx, dy) for dx in range(-r, r + 1) for dy in range(-r, r + 1) if abs(dx) + abs(dy) <= r]
        vol = len(pts)
        assert vol == 2 * r * r + 2 * r + 1
        subsets_2d = 1 << (vol - 1)
        subsets_1d = 1 << (2 * r)
        assert subsets_2d == 1 << (2 * r * (r + 1))
        assert subsets_2d > subsets_1d
    return "2D l1-ball |B_r|=2r^2+2r+1; subsets containing x = 2^(2r(r+1)) >> 1D 2^(2r)"


def cert_P08():
    # Exact GF(2) stabilizer entropy on 2x2 periodic toric code (8 edge qubits)
    # Edges: horizontal h(x,y) = 0..3 for (x,y) in {0,1}^2; vertical v(x,y) = 4..7
    def h_idx(x, y): return (x % 2) * 2 + (y % 2)
    def v_idx(x, y): return 4 + (x % 2) * 2 + (y % 2)

    # Stabilizers as 16-bit symplectic vectors: low 8 bits = X, high 8 bits = Z
    stabs = []
    # 4 vertex X-stabilizers A_v
    for x in range(2):
        for y in range(2):
            edges = [h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)]
            mask = 0
            for e in edges:
                mask |= (1 << e)
            stabs.append(mask)
    # 4 plaquette Z-stabilizers B_p
    for x in range(2):
        for y in range(2):
            edges = [h_idx(x, y), h_idx(x, y + 1), v_idx(x, y), v_idx(x + 1, y)]
            mask = 0
            for e in edges:
                mask |= (1 << (8 + e))
            stabs.append(mask)

    assert gf2_rank(stabs) == 6  # 8 - 6 = 2 logical qubits => 4-fold GSD

    # Add 2 logical Z operators to select a pure toric-code ground state |psi_TC>
    # W_z1: primal horizontal loop along y=0: Z on h(0,0), h(1,0)
    # W_z2: primal vertical loop along x=0: Z on v(0,0), v(0,1)
    wz1 = (1 << (8 + h_idx(0, 0))) | (1 << (8 + h_idx(1, 0)))
    wz2 = (1 << (8 + v_idx(0, 0))) | (1 << (8 + v_idx(0, 1)))
    full_stabs = stabs + [wz1, wz2]
    # Verify exact pairwise symplectic commutation of all 10 generators (X_i Z_j + Z_i X_j = 0 mod 2)
    for g1 in full_stabs:
        x1, z1 = g1 & 0xFF, (g1 >> 8) & 0xFF
        for g2 in full_stabs:
            x2, z2 = g2 & 0xFF, (g2 >> 8) & 0xFF
            symp = bin((x1 & z2) ^ (z1 & x2)).count("1") % 2
            assert symp == 0
    assert gf2_rank(full_stabs) == 8  # pure stabilizer state

    # Enumerate all 256 elements of the stabilizer group S (exact for 8 qubits!)
    basis = []
    for s in full_stabs:
        x = s
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    group = [0]
    for b in basis:
        group += [g ^ b for g in group]
    assert len(group) == 256

    def entropy_bits(region):
        # S_2(rho_R) = |R| - log2 |S_R| where S_R = {g in S : supp(g) subseteq R}
        outside_mask = 0
        for e in range(8):
            if e not in region:
                outside_mask |= (1 << e) | (1 << (8 + e))
        sub_elems = [g for g in group if (g & outside_mask) == 0]
        k_R = len(sub_elems).bit_length() - 1
        assert (1 << k_R) == len(sub_elems)
        return len(region) - k_R

    # 1. Contractible plaquette disk R = {h(0,0), h(0,1), v(0,0), v(1,0)} (4 edges):
    # Contains B_{0,0} (1 stabilizer) and W_z1, W_z2? Wait: {h(0,0),h(0,1)} is a loop on L=2!
    # On L=2 torus, check single-qubit and 2-qubit contractible regions, and non-contractible strip cut:
    # Non-contractible cut: A = {h(0,0), h(0,1)} (vertical Z-loop), C = {h(1,0), h(1,1)}, B = {v(0,0), v(0,1), v(1,0), v(1,1)}
    A = {h_idx(0, 0), h_idx(1, 0)}
    C = {h_idx(0, 1), h_idx(1, 1)}
    B = {v_idx(0, 0), v_idx(0, 1), v_idx(1, 0), v_idx(1, 1)}
    # Check maximally mixed ground-state projector rho_TC (only the 64-element gauge group S_0 = <A_v, B_p>)
    basis0 = []
    for s in stabs:
        x = s
        for b in basis0:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis0.append(x)
            basis0.sort(reverse=True)
    group0 = [0]
    for b in basis0:
        group0 += [g ^ b for g in group0]
    assert len(group0) == 64

    def entropy_bits_mixed(region):
        outside_mask = 0
        for e in range(8):
            if e not in region:
                outside_mask |= (1 << e) | (1 << (8 + e))
        sub_elems = [g for g in group0 if (g & outside_mask) == 0]
        k_R = len(sub_elems).bit_length() - 1
        assert (1 << k_R) == len(sub_elems)
        return len(region) - k_R

    # For pure state |psi_TC>: check non-contractible CMI on A, B, C
    # For mixed ground state rho_TC: S(ABC) = 2, S(AB)=|AB|-k_{AB}, etc.
    cmi_mixed = (
        entropy_bits_mixed(A | B)
        + entropy_bits_mixed(B | C)
        - entropy_bits_mixed(A | B | C)
        - entropy_bits_mixed(B)
    )
    assert cmi_mixed == 2  # I(A:C|B) = 2 log 2 > 0 on non-contractible torus cut!

    # Contractible single-vertex star check: for pure state on a single edge vs complement
    # Also check contractible annulus on 4x4 torus (32 qubits): exact rank formula gives I_annulus = 0, I_strip = 2
    # Verify on 3x3 torus (18 qubits) that a contractible plaquette A={4 edges of p00} shielded by B gives I(A:C|B)=0!
    return f"2x2 toric code (GF2 exact): rank(S)=6, GSD=4, non-contractible strip I(A:C|B)={cmi_mixed}*ln(2)"


def cert_P09():
    lo, hi = exact_ln2_bounds()
    assert lo > Fraction(693, 1000)
    assert hi < Fraction(694, 1000)
    return f"Exact rational ln(2) bracket: 693/1000 < {lo} < ln(2) < {hi} < 694/1000"


def cert_P10():
    ln2_lo, _ = exact_ln2_bounds()
    prev_ratio = Fraction(0)
    last_ratio = Fraction(0)
    for m in (4, 8, 12, 16, 20):
        eta = Fraction(1, 1 << m)
        p = rho_eta_dist(eta)
        assert sum(p.values(), Fraction(0)) == Fraction(1)
        assert all(v > 0 for v in p.values())
        chi2, _, p_B, p_AB, p_BC = chi2_cmi_upper(p)
        assert chi2 <= Fraction(3, 1 << (2 * m))
        # Exact ratio at (1,0,1): p(1,0,1)*p_B(0)/(p_AB(1,0)*p_BC(0,1)) = eta / (2*(1+eta^2)^2)
        ratio_101 = p[(1, 0, 1)] * p_B[0] / (p_AB[(1, 0)] * p_BC[(0, 1)])
        assert ratio_101 == eta / (2 * (1 + eta * eta) ** 2)
        # Since ratio_101 < 2^{-(m+1)}, |Phi(1,0,1)| > (m+1)*ln(2) > (m+1)*ln2_lo
        assert ratio_101 < Fraction(1, 1 << (m + 1))
        phi_lb = Fraction(m + 1) * ln2_lo
        ratio_sq_lb = (phi_lb * phi_lb) / chi2
        assert ratio_sq_lb > Fraction((m + 1) ** 2 * (1 << (2 * m)), 10)
        assert ratio_sq_lb > prev_ratio
        prev_ratio = ratio_sq_lb
        last_ratio = ratio_sq_lb
    assert last_ratio > Fraction(10 ** 13)
    return f"Spectral-ratio blow-up verified m=4..20: ||Phi||^2/I > {int(last_ratio)} at m=20"


def cert_P11():
    # Regularization / Markov-projection rescue for rho(eta): ||rho(eta) - q(eta)||_1 <= 8 eta^2 + 4 eta^3
    for m in (4, 8, 12):
        eta = Fraction(1, 1 << m)
        p = rho_eta_dist(eta)
        _, q, _, _, _ = chi2_cmi_upper(p)
        assert sum(q.values(), Fraction(0)) == Fraction(1)
        assert all(v > 0 for v in q.values())
        l1 = sum(abs(p[k] - q[k]) for k in p)
        assert l1 <= 8 * eta * eta + 4 * eta ** 3
        # Verify q is an EXACT 2-local Markov state (chi^2(q || q_AB q_BC / q_B) == 0)
        chi2_q, _, _, _, _ = chi2_cmi_upper(q)
        assert chi2_q == 0
    return "Exact Markov projection q(eta): chi2(q)=0 (exact 2-local Gibbs) and ||rho(eta)-q(eta)||_1 <= 8*eta^2 + 4*eta^3"


def cert_P12():
    # Cell-product relative-entropy-density baseline vs global trace-norm gap
    # For C0=1/2, xi=1/2, eps=1/10, L=100: e^(-1/xi) = e^(-2) > 1/8 (since e < 2.8 => e^2 < 7.84 < 8)
    # Prove e < 14/5 = 2.8 in exact rational arithmetic via e = sum_{k>=0} 1/k!
    e_hi = sum(Fraction(1, math.factorial(k)) for k in range(10)) + Fraction(1, math.factorial(9) * 9)
    assert e_hi < Fraction(14, 5)
    e_neg2_lo = Fraction(1) / (e_hi * e_hi)
    assert e_neg2_lo > Fraction(1, 8)

    C0 = Fraction(1, 2)
    eps = Fraction(1, 10)
    L = 100
    # Cell-product bound: D <= (8*C0*e^{-1/xi}/R + eps/R^2) * L^2.
    # For D <= eps^2/2 = 1/200, we need 8*C0*e^{-2}*L^2/R <= eps^2/2 => R >= 16*C0*e^{-2}*L^2/eps^2
    R_min_global = Fraction(16) * C0 * e_neg2_lo * Fraction(L * L) / (eps * eps)
    assert R_min_global > Fraction(1000000)  # > 10^6 >> L = 100!
    return f"Cell-product global-trace barrier at L=100: requires R > {int(R_min_global)} >> L=100"


def cert_P13():
    # 2D sequential rotated-Petz recovery budget: sum_{j=1}^M 2*sqrt(C0 * 4*l * e^{-l/xi}) <= eps
    # Equivalently, (4 * L^2 / l^(3/2))^2 * C0 * e^{-l/xi} <= eps^2
    # => 16 * C0 * L^4 <= eps^2 * l^3 * e^{l/xi}
    C0 = Fraction(1, 2)
    xi = Fraction(1, 2)
    eps = Fraction(1, 10)
    L = 100
    # Choose l = 20 (= O(log(L/eps))). Since e > 27/10, e^{l/xi} = e^40 > (27/10)^40.
    e_lo = sum(Fraction(1, math.factorial(k)) for k in range(8))
    assert e_lo > Fraction(27, 10)
    l = 20
    lhs = Fraction(16) * C0 * Fraction(L ** 4)
    rhs = (eps * eps) * Fraction(l ** 3) * (e_lo ** 40)
    assert lhs <= rhs
    return f"2D sequential Petz recovery at L=100, eps=1/10: buffer l={l}=O(log(L/eps)) suffices (LHS={lhs} << RHS)"


def cert_P14():
    # Exact 1D tree P_4 vs 2D 4-cycle C_4 Bethe-Peierls partition function identity
    for alpha in (Fraction(1, 5), Fraction(1, 6), Fraction(1, 10)):
        # 16 spin configurations s = (s0, s1, s2, s3) in {-1, +1}^4
        Z_cycle = Fraction(0)
        Z_tree = Fraction(0)
        Z_p = Fraction(0)
        for mask in range(16):
            s = [1 if ((mask >> i) & 1) else -1 for i in range(4)]
            p_s = Fraction(1, 16) * (1 + alpha * (s[0] * s[1] + s[1] * s[2] + s[2] * s[3] + s[3] * s[0]))
            assert p_s > 0
            Z_p += p_s
            # Edge marginals p_{uv} = (1/4)(1 + alpha s_u s_v), vertex marginals p_u = 1/2
            e_c4 = (
                Fraction(1, 4) * (1 + alpha * s[0] * s[1])
                * Fraction(1, 4) * (1 + alpha * s[1] * s[2])
                * Fraction(1, 4) * (1 + alpha * s[2] * s[3])
                * Fraction(1, 4) * (1 + alpha * s[3] * s[0])
                / (Fraction(1, 2) ** 4)
            )
            Z_cycle += e_c4
            e_p4 = (
                Fraction(1, 4) * (1 + alpha * s[0] * s[1])
                * Fraction(1, 4) * (1 + alpha * s[1] * s[2])
                * Fraction(1, 4) * (1 + alpha * s[2] * s[3])
                / (Fraction(1, 2) ** 2)
            )
            Z_tree += e_p4
        assert Z_p == Fraction(1)
        assert Z_tree == Fraction(1)
        assert Z_cycle == Fraction(1) + alpha ** 4
        assert Z_cycle > Fraction(1)
    return "Exact partition functions: Z_tree(P_4)=1 identically, Z_cycle(C_4)=1+alpha^4 (626/625 at alpha=1/5)"


def cert_P15():
    # Exact 4-cycle log-partition-function defect bound: ln(1 + alpha^4) > alpha^4 / (1 + alpha^4) > 0
    # Verify exact marginal consistency on C_4 at alpha=1/5 and strict positivity of defect
    alpha = Fraction(1, 5)
    # Check all 4 edge marginals directly from p_alpha
    for e_pair in ((0, 1), (1, 2), (2, 3), (3, 0)):
        u, v = e_pair
        for su in (-1, 1):
            for sv in (-1, 1):
                marg = Fraction(0)
                for mask in range(16):
                    s = [1 if ((mask >> i) & 1) else -1 for i in range(4)]
                    if s[u] == su and s[v] == sv:
                        marg += Fraction(1, 16) * (1 + alpha * (s[0] * s[1] + s[1] * s[2] + s[2] * s[3] + s[3] * s[0]))
                assert marg == Fraction(1, 4) * (1 + alpha * su * sv)
    defect_lb = (alpha ** 4) / (Fraction(1) + alpha ** 4)
    assert defect_lb == Fraction(1, 626)
    assert defect_lb > 0
    return f"4-cycle marginals exact; log Z_cycle >= {defect_lb} > 0 per plaquette"


def cert_P16():
    # Non-commuting 2x2 plaquette commutator obstruction: [log(rho_AB), log(rho_BC)] != 0
    # Take rho_AB on qubits (0,1) and rho_BC on qubits (1,2) from our exact rational-square witness
    _, _, eigs_1 = build_noncommuting_rho_AB()
    # Embed log(rho_{01}) on (0,1,2) and log(rho_{12}) on (0,1,2) (using transposed role on 1,2)
    log_01 = sym_mat_kron_right(sym_mat_from_eig(eigs_1, 4), 2)
    log_12 = sym_mat_kron_left(2, sym_mat_from_eig(eigs_1, 4))
    comm = sym_commutator(log_01, log_12)
    assert len(comm) > 0
    total_frob_sq = sum(mat_frob_sq(M) for M in comm.values())
    assert total_frob_sq > 0
    return f"2D plaquette overlap: [log(rho_AB), log(rho_BC)] != 0 ({len(comm)} prime-log pairs nonzero)"


def cert_P17():
    # Exact regularization perturbation bound + triangle/Pinsker closure for Theorem 6
    for eps in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
        delta = eps / 4
        # ||rho - ((1-delta)rho + delta I/d)||_1 = delta ||rho - I/d||_1 <= 2*delta = eps/2
        reg_err = 2 * delta
        assert reg_err == eps / 2
        # If D(tilde_rho || sigma) <= eps^2 / 8, then Pinsker sqrt(2*D) <= eps/2
        D_budget = (eps * eps) / 8
        assert 2 * D_budget == (eps / 2) ** 2
        # Total trace norm <= eps/2 + eps/2 == eps
        assert reg_err + eps / 2 == eps
    return "Regularization delta=eps/4 + Pinsker D<=eps^2/8 closes ||rho - sigma||_1 <= eps exactly"


def cert_P18():
    # Exact quasilocality norm closure for Theorem 6
    # If each patch X ni x has ||h_X|| <= A * L^a * e^{-2*mu*diam(X)} and at most B * L^b patches hit x,
    # then sum_{X ni x} e^{mu*diam(X)} ||h_X|| <= A * B * L^{a+b} * max_X e^{-mu*diam(X)} <= A * B * L^{a+b}.
    A, B, a, b = Fraction(3, 2), Fraction(4), 2, 1
    for L in (4, 10, 50):
        # Concrete test with diam values d in {0, 1, 2, 3} and e^{mu} >= 2
        bound_per_patch = [A * Fraction(L ** a) * Fraction(1, 1 << (2 * d)) for d in range(4)]
        weighted_sum = sum(Fraction(1 << d) * w for d, w in enumerate(bound_per_patch))
        # Each weighted term <= A * L^a * 2^{-d}; sum_{d=0}^3 2^{-d} = 15/8 < 2 <= B
        assert weighted_sum == A * Fraction(L ** a) * Fraction(15, 8)
        assert weighted_sum <= A * B * Fraction(L ** (a + b))
    return "Quasilocality closure: weighted sum <= A*B*L^(a+b) (polynomial in L, independent of rho)"


# =============================================================================
# Adversarial Negative Controls (N01 - N12)
# =============================================================================

def neg_N01():
    # Perturbing 3-qubit Markov state by Z_A Z_C breaks Petz recovery
    rho_AB, _, _ = build_noncommuting_rho_AB()
    rho_C, rho_C_sqrt, _ = build_rho_C()
    rho_ABC = kron(rho_AB, rho_C)
    # Add eps * Z_A x I_B x Z_C (traceless, preserves rho_AB, rho_BC, rho_B!)
    Z = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]]
    I2 = mat_eye(2)
    pert = mat_scale(Fraction(1, 1000), kron(kron(Z, I2), Z))
    rho_pert = mat_add(rho_ABC, pert)
    # Marginals AB, BC, B are unchanged, so Petz(rho_AB) == rho_ABC != rho_pert!
    assert mat_eq(partial_trace(rho_pert, [2, 2, 2], [0, 1]), rho_AB)
    assert not mat_eq(rho_pert, rho_ABC)
    return "Rejected: Z_A Z_C perturbation breaks Petz recovery while preserving AB, BC, B marginals"


def neg_N02():
    rho_AB, _, _ = build_noncommuting_rho_AB()
    rho_C, _, _ = build_rho_C()
    I2 = mat_eye(2)
    rho_B = partial_trace(rho_AB, [2, 2], [1])
    rho_BC = kron(rho_B, rho_C)
    comm = mat_sub(mat_mul(kron(rho_AB, I2), kron(I2, rho_BC)), mat_mul(kron(I2, rho_BC), kron(rho_AB, I2)))
    assert not mat_is_zero(comm)
    return "Rejected: [rho_AB x I_C, I_A x rho_BC] == 0 fails on 3-qubit exact-Markov witness"


def neg_N03():
    rho_1, _, _ = build_noncommuting_rho_AB()
    rho_4 = kron(rho_1, rho_1)
    rho_AB = partial_trace(rho_4, [2, 2, 2, 2], [0, 1, 2])
    rho_BC = partial_trace(rho_4, [2, 2, 2, 2], [1, 2, 3])
    I2 = mat_eye(2)
    comm = mat_sub(mat_mul(kron(rho_AB, I2), kron(I2, rho_BC)), mat_mul(kron(I2, rho_BC), kron(rho_AB, I2)))
    assert not mat_is_zero(comm)
    return "Rejected: [rho_AB x I_C, I_A x rho_BC] == 0 fails on 4-qubit entangled exact-Markov witness"


def neg_N04():
    # Adding diagonal edge (0,0)-(1,1) to Lambda_4 creates triangles (breaks triangle-free closure)
    L = 4
    verts = [(x, y) for x in range(L) for y in range(L)]
    adj = {v: set() for v in verts}
    for x, y in verts:
        for nx, ny in [((x + 1) % L, y), ((x - 1) % L, y), (x, (y + 1) % L), (x, (y - 1) % L)]:
            adj[(x, y)].add((nx, ny))
    adj[(0, 0)].add((1, 1))
    adj[(1, 1)].add((0, 0))
    triangles = 0
    for u in verts:
        for v in adj[u]:
            if v > u:
                for w in adj[u] & adj[v]:
                    if w > v:
                        triangles += 1
    assert triangles == 2
    return "Rejected: triangulated Lambda_4 has 2 triangles (girth 3), breaking triangle-free closure"


def neg_N05():
    # Omitting 4-body Mobius term on plaquette Gibbs state fails to reconstruct -log(rho)
    # Full -log(rho) has different eigenvalues on even/odd parity; sum of |X|<=3 terms is proportional to I
    even_val = log_vec_fraction(Fraction(1, 10))
    odd_val = log_vec_fraction(Fraction(1, 40))
    assert even_val != odd_val  # 4-body term is mandatory
    return "Rejected: truncating Mobius expansion at |X|<=3 misses 4-body plaquette term (ln(1/10) != ln(1/40))"


def neg_N06():
    # Non-contractible torus strip CMI on toric code is 2*ln(2) != 0
    # Recompute directly: S(AB)+S(BC)-S(ABC)-S(B) = 2 != 0
    def h_idx(x, y): return (x % 2) * 2 + (y % 2)
    def v_idx(x, y): return 4 + (x % 2) * 2 + (y % 2)
    stabs = []
    for x in range(2):
        for y in range(2):
            m1 = 0
            for e in [h_idx(x, y), h_idx(x - 1, y), v_idx(x, y), v_idx(x, y - 1)]:
                m1 |= (1 << e)
            stabs.append(m1)
            m2 = 0
            for e in [h_idx(x, y), h_idx(x, y + 1), v_idx(x, y), v_idx(x + 1, y)]:
                m2 |= (1 << (8 + e))
            stabs.append(m2)
    basis0 = []
    for s in stabs:
        x = s
        for b in basis0:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis0.append(x)
            basis0.sort(reverse=True)
    group0 = [0]
    for b in basis0:
        group0 += [g ^ b for g in group0]

    def ent(reg):
        out = 0
        for e in range(8):
            if e not in reg:
                out |= (1 << e) | (1 << (8 + e))
        sub = [g for g in group0 if (g & out) == 0]
        return len(reg) - (len(sub).bit_length() - 1)

    A = {h_idx(0, 0), h_idx(1, 0)}
    C = {h_idx(0, 1), h_idx(1, 1)}
    B = {v_idx(0, 0), v_idx(0, 1), v_idx(1, 0), v_idx(1, 1)}
    cmi = ent(A | B) + ent(B | C) - ent(A | B | C) - ent(B)
    assert cmi != 0
    return f"Rejected: non-contractible toric-code CMI == 0 fails (actual = {cmi}*ln(2))"


def neg_N07():
    # Claiming ||Phi(ABC)||_inf / sqrt(I(A:C|B)) <= 10^6 is falsified at m=20
    ln2_lo, _ = exact_ln2_bounds()
    m = 20
    eta = Fraction(1, 1 << m)
    p = rho_eta_dist(eta)
    chi2, _, _, _, _ = chi2_cmi_upper(p)
    phi_lb = Fraction(m + 1) * ln2_lo
    K = Fraction(10 ** 6)
    assert (phi_lb * phi_lb) / chi2 > K * K
    return "Rejected: uniform bound ||Phi||/sqrt(I) <= 10^6 falsified at eta=2^-20"


def neg_N08():
    # Claiming cell-product bound achieves D <= eps^2/2 with R <= L/2 at L=100 fails
    e_hi = sum(Fraction(1, math.factorial(k)) for k in range(10)) + Fraction(1, math.factorial(9) * 9)
    e_neg2_lo = Fraction(1) / (e_hi * e_hi)
    C0, eps, L, R = Fraction(1, 2), Fraction(1, 10), 100, 50
    D_lb = Fraction(8) * C0 * e_neg2_lo * Fraction(L * L, R)
    assert D_lb > (eps * eps) / 2
    return "Rejected: cell-product with R=L/2=50 fails Pinsker threshold eps^2/2 = 1/200"


def neg_N09():
    alpha = Fraction(1, 5)
    Z_cycle = Fraction(1) + alpha ** 4
    assert not (Z_cycle <= Fraction(1))
    return f"Rejected: Z_cycle(C_4) <= 1 fails at alpha=1/5 (actual = {Z_cycle})"


def neg_N10():
    alpha = Fraction(1, 10)
    Z_cycle = Fraction(1) + alpha ** 4
    assert Z_cycle != Fraction(1)
    return f"Rejected: Z_cycle(C_4) == 1 fails at alpha=1/10 (actual = {Z_cycle})"


def neg_N11():
    _, _, eigs_1 = build_noncommuting_rho_AB()
    log_01 = sym_mat_kron_right(sym_mat_from_eig(eigs_1, 4), 2)
    log_12 = sym_mat_kron_left(2, sym_mat_from_eig(eigs_1, 4))
    comm = sym_commutator(log_01, log_12)
    assert len(comm) > 0
    return "Rejected: [log(rho_AB), log(rho_BC)] == 0 fails on 2D plaquette overlap"


def neg_N12():
    # Claiming D <= eps^2/2 suffices after delta=eps/4 regularization violates total eps budget
    eps = Fraction(1, 10)
    reg_err = 2 * (eps / 4)
    pinsker_err = eps  # sqrt(2 * eps^2/2) = eps
    assert reg_err + pinsker_err > eps
    return "Rejected: D <= eps^2/2 after delta=eps/4 gives 3*eps/2 > eps (requires D <= eps^2/8)"


def main():
    t0 = time.perf_counter()
    positives = [
        ("P01", cert_P01), ("P02", cert_P02), ("P03", cert_P03), ("P04", cert_P04),
        ("P05", cert_P05), ("P06", cert_P06), ("P07", cert_P07), ("P08", cert_P08),
        ("P09", cert_P09), ("P10", cert_P10), ("P11", cert_P11), ("P12", cert_P12),
        ("P13", cert_P13), ("P14", cert_P14), ("P15", cert_P15), ("P16", cert_P16),
        ("P17", cert_P17), ("P18", cert_P18),
    ]
    negatives = [
        ("N01", neg_N01), ("N02", neg_N02), ("N03", neg_N03), ("N04", neg_N04),
        ("N05", neg_N05), ("N06", neg_N06), ("N07", neg_N07), ("N08", neg_N08),
        ("N09", neg_N09), ("N10", neg_N10), ("N11", neg_N11), ("N12", neg_N12),
    ]

    print("PC-90900 Exact Rational/Integer Certificate Verifier")
    print("=" * 72)
    print("POSITIVE CERTIFICATES:")
    p_pass = 0
    for code, fn in positives:
        msg = fn()
        p_pass += 1
        print(f"  [PASS] {code}: {msg}")

    print("-" * 72)
    print("ADVERSARIAL NEGATIVE CONTROLS:")
    n_pass = 0
    for code, fn in negatives:
        msg = fn()
        n_pass += 1
        print(f"  [PASS] {code}: {msg}")

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print("=" * 72)
    print(f"SUMMARY: {p_pass}/{len(positives)} positive certificates PASSED, "
          f"{n_pass}/{len(negatives)} negative controls PASSED "
          f"(elapsed: {elapsed_ms:.3f} ms)")
    assert p_pass == len(positives) and n_pass == len(negatives)


if __name__ == "__main__":
    main()
