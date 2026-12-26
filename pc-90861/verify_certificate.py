#!/usr/bin/env python3
"""
Zero-dependency, pure-rational (fractions.Fraction) verification certificate for
PC-90861 (Quantum Hall bilayer at total filling nu = 1 on the square torus).

Arithmetic: exact cyclotomic field Q(zeta_8) = Q(i, sqrt(2)) over fractions.Fraction.
Zero floating-point numbers, zero math/numpy/scipy imports.
"""

import sys
if not __debug__:
    sys.exit(2)

import time
from fractions import Fraction
from itertools import combinations


# ============================================================================
# Exact arithmetic in Q(zeta_8), zeta_8 = exp(i*pi/4), zeta_8^4 = -1
# Basis: (a0, a1, a2, a3) representing a0 + a1*z + a2*z^2 + a3*z^3
# Note: i = z^2 = (0,0,1,0), sqrt(2) = z - z^3 = (0,1,0,-1)
# ============================================================================

F = Fraction


class Q8:
    __slots__ = ("a0", "a1", "a2", "a3")

    def __init__(self, a0=0, a1=0, a2=0, a3=0):
        self.a0 = F(a0)
        self.a1 = F(a1)
        self.a2 = F(a2)
        self.a3 = F(a3)

    def __eq__(self, other):
        if isinstance(other, (int, Fraction)):
            return self.a0 == other and self.a1 == 0 and self.a2 == 0 and self.a3 == 0
        if not isinstance(other, Q8):
            return NotImplemented
        return (
            self.a0 == other.a0
            and self.a1 == other.a1
            and self.a2 == other.a2
            and self.a3 == other.a3
        )

    def __add__(self, o):
        if isinstance(o, (int, Fraction)):
            return Q8(self.a0 + o, self.a1, self.a2, self.a3)
        return Q8(self.a0 + o.a0, self.a1 + o.a1, self.a2 + o.a2, self.a3 + o.a3)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, (int, Fraction)):
            return Q8(self.a0 - o, self.a1, self.a2, self.a3)
        return Q8(self.a0 - o.a0, self.a1 - o.a1, self.a2 - o.a2, self.a3 - o.a3)

    def __rsub__(self, o):
        return Q8(F(o) - self.a0, -self.a1, -self.a2, -self.a3)

    def __neg__(self):
        return Q8(-self.a0, -self.a1, -self.a2, -self.a3)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            c = F(o)
            return Q8(self.a0 * c, self.a1 * c, self.a2 * c, self.a3 * c)
        a0, a1, a2, a3 = self.a0, self.a1, self.a2, self.a3
        b0, b1, b2, b3 = o.a0, o.a1, o.a2, o.a3
        return Q8(
            a0 * b0 - a1 * b3 - a2 * b2 - a3 * b1,
            a0 * b1 + a1 * b0 - a2 * b3 - a3 * b2,
            a0 * b2 + a1 * b1 + a2 * b0 - a3 * b3,
            a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0,
        )

    def __rmul__(self, o):
        return self.__mul__(o)

    def conj(self):
        return Q8(self.a0, -self.a3, -self.a2, -self.a1)

    def is_zero(self):
        return self.a0 == 0 and self.a1 == 0 and self.a2 == 0 and self.a3 == 0

    def is_real(self):
        return self.a2 == 0 and self.a1 + self.a3 == 0

    def is_rational(self):
        return self.a1 == 0 and self.a2 == 0 and self.a3 == 0

    def as_rational(self):
        assert self.is_rational(), f"Not rational: {self}"
        return self.a0

    def real_parts(self):
        """Return (u, v) for u + v*sqrt(2) in Q(sqrt(2))."""
        assert self.is_real(), f"Not real: {self}"
        return self.a0, self.a1

    def is_pos_real(self):
        u, v = self.real_parts()
        if u >= 0 and v >= 0:
            return u > 0 or v > 0
        if u <= 0 and v <= 0:
            return False
        if u > 0 and v < 0:
            return u * u > 2 * v * v
        return 2 * v * v > u * u

    def is_nonneg_real(self):
        return self.is_zero() or self.is_pos_real()

    def inv(self):
        assert not self.is_zero(), "Division by zero in Q(zeta_8)"
        c = self.conj()
        n = self * c  # in Q(sqrt(2))
        u, v = n.real_parts()
        denom = u * u - 2 * v * v
        assert denom != 0
        inv_n = Q8(u / denom, -v / denom, 0, v / denom)
        return c * inv_n

    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            return self * (F(1) / F(o))
        return self * o.inv()

    def __repr__(self):
        return f"Q8({self.a0}, {self.a1}, {self.a2}, {self.a3})"


ZERO = Q8(0)
ONE = Q8(1)
IMAG = Q8(0, 0, 1, 0)
SQRT2 = Q8(0, 1, 0, -1)

# Powers of zeta_8 = exp(i*pi/4)
ZETA8_POW = [
    Q8(1, 0, 0, 0),
    Q8(0, 1, 0, 0),
    Q8(0, 0, 1, 0),
    Q8(0, 0, 0, 1),
    Q8(-1, 0, 0, 0),
    Q8(0, -1, 0, 0),
    Q8(0, 0, -1, 0),
    Q8(0, 0, 0, -1),
]


def exp_i_pi_k_over_4(k):
    return ZETA8_POW[k % 8]


# ============================================================================
# Exact matrix helpers over Q(zeta_8)
# ============================================================================

def mat_zero(n, m=None):
    if m is None:
        m = n
    return [[ZERO for _ in range(m)] for _ in range(n)]


def mat_eye(n):
    M = mat_zero(n)
    for i in range(n):
        M[i][i] = ONE
    return M


def mat_add(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] + B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] - B[i][j] for j in range(m)] for i in range(n)]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    out = mat_zero(n, m)
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            ait = Ai[t]
            if ait.is_zero():
                continue
            Bt = B[t]
            for j in range(m):
                if not Bt[j].is_zero():
                    oi[j] = oi[j] + ait * Bt[j]
    return out


def mat_dag(A):
    n, m = len(A), len(A[0])
    return [[A[i][j].conj() for i in range(n)] for j in range(m)]


def mat_trace(A):
    s = ZERO
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def mat_hs_norm2(A):
    """Exact Hilbert-Schmidt norm squared Tr(A^dag A) in Q(sqrt(2))."""
    s = ZERO
    for row in A:
        for x in row:
            if not x.is_zero():
                s = s + x.conj() * x
    assert s.is_nonneg_real()
    return s


def mat_comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def mat_eq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    for i in range(len(A)):
        for j in range(len(A[0])):
            if A[i][j] != B[i][j]:
                return False
    return True


def rank_over_Q8(rows):
    """Exact Gaussian elimination rank over Q(zeta_8)."""
    if not rows:
        return 0
    M = [list(r) for r in rows]
    nrows, ncols = len(M), len(M[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if not M[i][c].is_zero():
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv_p = M[r][c].inv()
        M[r] = [x * inv_p for x in M[r]]
        for i in range(r + 1, nrows):
            f = M[i][c]
            if not f.is_zero():
                M[i] = [M[i][j] - f * M[r][j] for j in range(ncols)]
        r += 1
    return r


# ============================================================================
# Bilayer LLL exact operators on square torus for N in {2, 4}
# ============================================================================

def build_single_particle_T(N):
    """Single-particle magnetic translation matrices T_{m,n} on C^N."""
    assert N in (2, 4)
    scale = 4 // N  # so exp(i*pi*k/N) = exp(i*pi*(scale*k)/4)
    T = {}
    for m in range(N):
        for n in range(N):
            M = mat_zero(N)
            for j in range(N):
                jp = (j + n) % N
                M[jp][j] = exp_i_pi_k_over_4(scale * (m * n + 2 * m * j))
            T[(m, n)] = M
    return T


def build_fermion_ops(N):
    r"""Build exact A_{m,n} and B_{k,j} = c_k c_j^dag on /\^{N/2}(C^N)."""
    assert N in (2, 4)
    k_part = N // 2
    basis = list(combinations(range(N), k_part))
    dim = len(basis)
    idx = {s: i for i, s in enumerate(basis)}
    scale = 4 // N

    # Build E_{a,b} = c_a^dag c_b on /\^{N/2}(C^N)
    E = {}
    for a in range(N):
        for b in range(N):
            M = mat_zero(dim)
            for col, st in enumerate(basis):
                if b not in st:
                    continue
                pos_b = st.index(b)
                rem = st[:pos_b] + st[pos_b + 1:]
                if a in rem:
                    continue
                pos_a = 0
                while pos_a < len(rem) and rem[pos_a] < a:
                    pos_a += 1
                new_st = rem[:pos_a] + (a,) + rem[pos_a:]
                sign = Q8(-1) if ((pos_a + pos_b) % 2 == 1) else ONE
                M[idx[new_st]][col] = sign
            E[(a, b)] = M

    # Build B_{k,j} = c_k c_j^dag = delta_{k,j} I - c_j^dag c_k
    I_dim = mat_eye(dim)
    B = {}
    for k in range(N):
        for j in range(N):
            B[(k, j)] = mat_sub(I_dim, E[(j, k)]) if k == j else mat_scale(Q8(-1), E[(j, k)])

    # Build A_{m,n} = sum_j exp(i*pi*m*n/N + 2*pi*i*m*j/N) c_{j+n}^dag c_j
    A = {}
    for m in range(N):
        for n in range(N):
            M = mat_zero(dim)
            for j in range(N):
                jp = (j + n) % N
                ph = exp_i_pi_k_over_4(scale * (m * n + 2 * m * j))
                M = mat_add(M, mat_scale(ph, E[(jp, j)]))
            A[(m, n)] = M
    return basis, dim, E, B, A


def eval_XX_via_B(N, B, W):
    """Exact <W| X^dag X |W> = sum_{j,k} Tr(W^dag B_{kj} W B_{kj}^dag)."""
    s = ZERO
    Wdag = mat_dag(W)
    for k in range(N):
        for j in range(N):
            Bkj = B[(k, j)]
            s = s + mat_trace(mat_mul(mat_mul(Wdag, Bkj), mat_mul(W, mat_dag(Bkj))))
    return s


def eval_XX_via_A(N, A, W):
    """Exact N/4 * Tr(W^dag W) + (1/N) sum'_{q0} Tr(W^dag A_q W A_q^dag)."""
    Wdag = mat_dag(W)
    norm2 = mat_trace(mat_mul(Wdag, W))
    s = Q8(F(N, 4)) * norm2
    invN = Q8(F(1, N))
    for (m, n), Aq in A.items():
        if m == 0 and n == 0:
            continue
        s = s + invN * mat_trace(mat_mul(mat_mul(Wdag, Aq), mat_mul(W, mat_dag(Aq))))
    return s


def eval_XM_sq(N, B, W, M_unit):
    """Exact <W| X(M)^dag X(M) |W> = sum_{i,j,k,l} M^*_{kl} M_{ij} Tr(W^dag B_{ki} W B_{lj}^dag)."""
    # Precompute Y_{ki} = B_{ki} W
    # Actually <X(M)^dag X(M)> = sum_{k,l} Tr(W^dag (sum_i M_{ki}? wait: X(M) = sum_{a,b} M_{ab} c_{1,a}^dag c_{2,b})
    # X(M)^dag X(M) = sum_{k,l,i,j} M^*_{kl} M_{ij} c_{2,l}^dag c_{1,k} c_{1,i}^dag c_{2,j}
    # In hole basis h_b = c_{2,b}^dag: c_{2,l}^dag c_{2,j} = h_l h_j^dag -> transpose is B_{jl} = B_{lj}^dag.
    # Let C_{jl} = sum_{k,i} M^*_{kl} M_{ij} ... wait: factor as sum_{l,j} Tr(W^dag (sum_k M^*_{kl} c_{1,k} sum_i M_{ij} c_{1,i}^dag) W B_{lj}^dag)
    # Simpler: let Z_{l,j} = sum_{k,i} M^*_{kl} M_{ij} B_{ki}
    Wdag = mat_dag(W)
    s = ZERO
    for l in range(N):
        for j in range(N):
            Z = mat_zero(len(W))
            for k in range(N):
                mkl_c = M_unit[k][l].conj()
                if mkl_c.is_zero():
                    continue
                for i in range(N):
                    mij = M_unit[i][j]
                    if mij.is_zero():
                        continue
                    Z = mat_add(Z, mat_scale(mkl_c * mij, B[(k, i)]))
            s = s + mat_trace(mat_mul(mat_mul(Wdag, Z), mat_mul(W, mat_dag(B[(l, j)]))))
    return s


def apply_H_tilde(A, V0, Vd, W):
    """Apply superoperator H_tilde(d)(W) = K W + W K - sum' Vd(q) A_q W A_q^dag."""
    dim = len(W)
    K = mat_zero(dim)
    for key, Aq in A.items():
        if key == (0, 0):
            continue
        K = mat_add(K, mat_scale(Q8(V0[key] * F(1, 2)), mat_mul(mat_dag(Aq), Aq)))
    out = mat_add(mat_mul(K, W), mat_mul(W, K))
    for key, Aq in A.items():
        if key == (0, 0):
            continue
        out = mat_sub(out, mat_scale(Q8(Vd[key]), mat_mul(mat_mul(Aq, W), mat_dag(Aq))))
    return out


def eval_energy_direct(A, V0, Vd, W):
    HW = apply_H_tilde(A, V0, Vd, W)
    return mat_trace(mat_mul(mat_dag(W), HW))


def eval_energy_sos(A, V0, Vd, W):
    """Exact Exchange + Capacitive SOS decomposition."""
    e_exch = ZERO
    e_cap = ZERO
    Wdag = mat_dag(W)
    for key, Aq in A.items():
        if key == (0, 0):
            continue
        comm = mat_comm(Aq, W)
        e_exch = e_exch + Q8(Vd[key] * F(1, 2)) * mat_hs_norm2(comm)
        dV = V0[key] - Vd[key]
        AdA = mat_mul(mat_dag(Aq), Aq)
        t1 = mat_trace(mat_mul(Wdag, mat_mul(AdA, W)))
        t2 = mat_trace(mat_mul(W, mat_mul(AdA, Wdag)))
        e_cap = e_cap + Q8(dV * F(1, 2)) * (t1 + t2)
    return e_exch, e_cap


# ============================================================================
# Run all positive checks and negative controls
# ============================================================================

def main():
    t0 = time.perf_counter_ns()
    pos_passed = 0
    neg_passed = 0

    def report_pos(tag, desc):
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS {tag}] {desc}")

    def report_neg(tag, desc):
        nonlocal neg_passed
        neg_passed += 1
        print(f"[NEG-CTRL {tag}] {desc}")

    # Prebuild N=2 and N=4 exact operators
    T2 = build_single_particle_T(2)
    T4 = build_single_particle_T(4)
    basis2, dim2, E2, B2, A2 = build_fermion_ops(2)
    basis4, dim4, E4, B4, A4 = build_fermion_ops(4)

    # ------------------------------------------------------------------------
    # P1: Single-particle Weyl-Heisenberg basis orthogonality (N=2, 4)
    # ------------------------------------------------------------------------
    for N, TN in [(2, T2), (4, T4)]:
        keys = list(TN.keys())
        assert len(keys) == N * N
        for k1 in keys:
            for k2 in keys:
                tr = mat_trace(mat_mul(mat_dag(TN[k1]), TN[k2]))
                expected = Q8(N) if k1 == k2 else ZERO
                assert tr == expected
            if k1 != (0, 0):
                assert mat_trace(TN[k1]) == ZERO
    report_pos("P1", "Single-particle magnetic-translation basis Tr(T_q^dag T_q') = N*delta_{q,q'} and tracelessness (N=2,4)")

    # ------------------------------------------------------------------------
    # P2: Exact GMP Lie algebra [A_{q1}, A_{q2}] = 2i sin(pi*(m1*n2-n1*m2)/N) A_{q1+q2}
    # ------------------------------------------------------------------------
    for N, AN in [(2, A2), (4, A4)]:
        scale = 4 // N
        for (m1, n1), A_1 in AN.items():
            for (m2, n2), A_2 in AN.items():
                lhs = mat_comm(A_1, A_2)
                cross = m1 * n2 - n1 * m2
                # 2i sin(pi*cross/N) = exp(i*pi*cross/N) - exp(-i*pi*cross/N)
                coeff = exp_i_pi_k_over_4(scale * cross) - exp_i_pi_k_over_4(-scale * cross)
                # Periodic sign under wrap-around (m1+m2, n1+n2) mod N:
                m_sum, n_sum = m1 + m2, n1 + n2
                a, m0 = divmod(m_sum, N)
                b, n0 = divmod(n_sum, N)
                # A_{m0+aN, n0+bN} = (-1)^(a*n0 + b*m0 + a*b*N) A_{m0, n0}
                wrap_sign = Q8(-1) if ((a * n0 + b * m0 + a * b * N) % 2 == 1) else ONE
                rhs = mat_scale(coeff * wrap_sign, AN[(m0, n0)])
                assert mat_eq(lhs, rhs), f"GMP failed for N={N}, {(m1,n1)}, {(m2,n2)}"
    report_pos("P2", "Exact GMP Lie algebra [A_{q1}, A_{q2}] = 2i sin(pi*(q1 x q2)/N) A_{q1+q2} over Q(zeta_8) (N=2,4)")

    # ------------------------------------------------------------------------
    # P3: Irreducibility of {A_q : q != 0} via exact commutant rank = dim^2 - 1
    # ------------------------------------------------------------------------
    for N, dimN, AN in [(2, dim2, A2), (4, dim4, A4)]:
        # Linear system [M, A_q] = 0 for unknown M (dimN^2 variables)
        # Use generators (1,0), (0,1), (1,1) (sufficient and fast; subset of all q != 0)
        gens = [(1, 0), (0, 1)]
        eqs = []
        nvars = dimN * dimN
        for key in gens:
            Aq = AN[key]
            for i in range(dimN):
                for j in range(dimN):
                    row = [ZERO] * nvars
                    # (M Aq)_{ij} - (Aq M)_{ij} = sum_t M_{it} Aq_{tj} - sum_t Aq_{it} M_{tj}
                    for t in range(dimN):
                        if not Aq[t][j].is_zero():
                            row[i * dimN + t] = row[i * dimN + t] + Aq[t][j]
                        if not Aq[i][t].is_zero():
                            row[t * dimN + j] = row[t * dimN + j] - Aq[i][t]
                    if any(not x.is_zero() for x in row):
                        eqs.append(row)
        rk = rank_over_Q8(eqs)
        commutant_dim = nvars - rk
        assert commutant_dim == 1, f"Expected commutant dim 1, got {commutant_dim}"
    report_pos("P3", "Schur-lemma irreducibility: commutant of {A_{(1,0)}, A_{(0,1)}} has exact dimension 1 (N=2,4)")

    # ------------------------------------------------------------------------
    # P4: Exact Bare Casimir Identity sum'_{q0} A_q^dag A_q = N^2 (N+1)/4 * I_D
    # ------------------------------------------------------------------------
    for N, dimN, AN in [(2, dim2, A2), (4, dim4, A4)]:
        S = mat_zero(dimN)
        for key, Aq in AN.items():
            if key == (0, 0):
                continue
            S = mat_add(S, mat_mul(mat_dag(Aq), Aq))
        expected = mat_scale(Q8(F(N * N * (N + 1), 4)), mat_eye(dimN))
        assert mat_eq(S, expected)
    report_pos("P4", "Exact Bare Casimir Identity sum'_{q0} A_q^dag A_q = N^2(N+1)/4 * I_D (N=2,4)")

    # ------------------------------------------------------------------------
    # P5: Exact Bilayer Operator Sum Rule & Commutator-Defect Identity (N=2, 4)
    # ------------------------------------------------------------------------
    # Test on explicit non-trivial matrices W (including Hermitian, non-Hermitian, and W > 0)
    W2_samples = [
        mat_eye(2),
        [[Q8(3), Q8(1, 0, 1, 0)], [Q8(1, 0, -1, 0), Q8(2)]],
        [[Q8(1), Q8(2)], [Q8(-1), Q8(3, 0, 1, 0)]],
    ]
    W4_samples = [
        mat_eye(6),
        [[Q8(5 if i == j else (1 if abs(i - j) == 1 else 0)) for j in range(6)] for i in range(6)],
        [[Q8(i + 1 if i == j else (1 if i == 0 and j == 5 else 0)) for j in range(6)] for i in range(6)],
    ]
    for N, AN, BN, samples in [(2, A2, B2, W2_samples), (4, A4, B4, W4_samples)]:
        for W in samples:
            xx_B = eval_XX_via_B(N, BN, W)
            xx_A = eval_XX_via_A(N, AN, W)
            assert xx_B == xx_A
            # Commutator-Defect Identity:
            # (N/2)(N/2+1)*||W||^2 - <W|X^dag X|W> = (1/(2N)) sum'_{q0} ||[A_q, W]||_HS^2
            norm2 = mat_hs_norm2(W)
            lhs = Q8(F(N * (N + 2), 4)) * norm2 - xx_B
            rhs = ZERO
            for key, Aq in AN.items():
                if key == (0, 0):
                    continue
                rhs = rhs + mat_hs_norm2(mat_comm(Aq, W))
            rhs = rhs * Q8(F(1, 2 * N))
            assert lhs == rhs
    report_pos("P5", "Exact Bilayer Operator Sum Rule & Commutator-Defect Identity verified on general W (N=2,4)")

    # ------------------------------------------------------------------------
    # P6: Exact Exchange + Capacitive SOS Decomposition (N=2, 4)
    # ------------------------------------------------------------------------
    V0_2 = {(1, 0): F(5), (0, 1): F(5), (1, 1): F(3)}
    Vd_2 = {(1, 0): F(2), (0, 1): F(2), (1, 1): F(1)}
    # D4-invariant rational couplings for N=4 (exact Pythagorean match for P13 too!)
    orbit_V0_4 = [F(12), F(8), F(6), F(5), F(4)]
    orbit_Vd_4 = [F(8), F(589, 92), F(4), F(2), F(3, 2)]
    orbits4 = [
        [(1, 0), (0, 1), (3, 0), (0, 3)],
        [(1, 1), (1, 3), (3, 1), (3, 3)],
        [(2, 0), (0, 2)],
        [(2, 1), (1, 2), (2, 3), (3, 2)],
        [(2, 2)],
    ]
    V0_4, Vd_4 = {}, {}
    for r_idx, pts in enumerate(orbits4):
        for p in pts:
            V0_4[p] = orbit_V0_4[r_idx]
            Vd_4[p] = orbit_Vd_4[r_idx]

    for N, AN, V0, Vd, samples in [(2, A2, V0_2, Vd_2, W2_samples), (4, A4, V0_4, Vd_4, W4_samples)]:
        for W in samples:
            e_dir = eval_energy_direct(AN, V0, Vd, W)
            e_exch, e_cap = eval_energy_sos(AN, V0, Vd, W)
            assert e_dir == e_exch + e_cap
            assert e_exch.is_nonneg_real() and e_cap.is_nonneg_real()
    report_pos("P6", "Exact Exchange + Capacitive Sum-of-Squares Decomposition verified identically (N=2,4)")

    # ------------------------------------------------------------------------
    # P7: Lieb Reflection-Positivity E(|W|) <= E(W) and Strict Negativity S12(q) < 0
    # ------------------------------------------------------------------------
    # For N=2: W_indef = diag(2, -1), |W_indef| = diag(2, 1)
    W2_indef = [[Q8(2), ZERO], [ZERO, Q8(-1)]]
    W2_abs = [[Q8(2), ZERO], [ZERO, Q8(1)]]
    assert (eval_energy_direct(A2, V0_2, Vd_2, W2_indef) - eval_energy_direct(A2, V0_2, Vd_2, W2_abs)).is_pos_real()
    # For N=4: W4_indef = diag(3, -2, 1, -1, 2, -3), |W4_indef| = diag(3, 2, 1, 1, 2, 3)
    W4_indef = mat_zero(6)
    W4_abs = mat_zero(6)
    for i, val in enumerate([3, -2, 1, -1, 2, -3]):
        W4_indef[i][i] = Q8(val)
        W4_abs[i][i] = Q8(abs(val))
    assert (eval_energy_direct(A4, V0_4, Vd_4, W4_indef) - eval_energy_direct(A4, V0_4, Vd_4, W4_abs)).is_pos_real()
    # Strict negativity S12(q) = -(1/N) Tr(W A_q W A_q^dag) < 0 for every q != 0 on W > 0
    for N, AN, Wpos in [(2, A2, W2_abs), (4, A4, W4_abs)]:
        for key, Aq in AN.items():
            if key == (0, 0):
                continue
            t = mat_trace(mat_mul(mat_mul(Wpos, Aq), mat_mul(Wpos, mat_dag(Aq))))
            assert t.is_pos_real()  # so S12 = -t/N < 0 strictly!
    report_pos("P7", "Lieb reflection positivity E(|W|) < E(W) on indefinite W and strict negativity S_{12}(q) < 0 for W > 0 (N=2,4)")

    # ------------------------------------------------------------------------
    # P8: Zero-Momentum Maximality & Exact U(N) Haar Average = N/4
    # ------------------------------------------------------------------------
    # Exact unitaries in U(N, Q(zeta_8)): Hadamard/DFT, shift, diagonal phase
    U2_list = [
        [[Q8(0), Q8(1)], [Q8(1), Q8(0)]],  # swap
        [[Q8(1), Q8(0)], [Q8(0), IMAG]],   # phase
        mat_scale(SQRT2.inv(), [[Q8(1), Q8(1)], [Q8(1), Q8(-1)]]),  # Hadamard
    ]
    U4_list = [
        [[ONE if j == (i + 1) % 4 else ZERO for j in range(4)] for i in range(4)],  # cyclic shift
        [[exp_i_pi_k_over_4(2 * i * j) * Q8(F(1, 2)) for j in range(4)] for i in range(4)],  # 4x4 DFT
        [[exp_i_pi_k_over_4(i) if i == j else ZERO for j in range(4)] for i in range(4)],  # diagonal phase
    ]
    for N, BN, Wpos, Ulist in [(2, B2, W2_abs, U2_list), (4, B4, W4_abs, U4_list)]:
        xx0 = eval_XX_via_B(N, BN, Wpos)
        for U in Ulist:
            # Verify U is unitary
            assert mat_eq(mat_mul(mat_dag(U), U), mat_eye(N))
            xxU = eval_XM_sq(N, BN, Wpos, U)
            assert (xx0 - xxU).is_nonneg_real()
        # Verify exact Haar average identity: (1/N) sum_{i,j} Tr(W^dag B_{ii} W B_{jj}^dag) = (N/4)*||W||^2
        haar = ZERO
        Wdag = mat_dag(Wpos)
        for i in range(N):
            for j in range(N):
                haar = haar + mat_trace(mat_mul(mat_mul(Wdag, BN[(i, i)]), mat_mul(Wpos, mat_dag(BN[(j, j)]))))
        haar = haar * Q8(F(1, N))
        assert haar == Q8(F(N, 4)) * mat_hs_norm2(Wpos)
    report_pos("P8", "Zero-momentum maximality <X(M)^dag X(M)> <= <X^dag X> and exact U(N) Haar average = N/4 (N=2,4)")

    # ------------------------------------------------------------------------
    # P9: Exact Entanglement-Coherence Inequality <X^dag X> <= (N/2) ||W||_1^2
    # ------------------------------------------------------------------------
    # Check ||G_{alpha,beta}||_HS^2 <= N/2 for all Fock basis pairs (N=2, 4)
    for N, dimN, EN, BN, Wpos in [(2, dim2, E2, B2, W2_abs), (4, dim4, E4, B4, W4_abs)]:
        for a in range(dimN):
            for b in range(dimN):
                g_hs2 = ZERO
                for j in range(N):
                    for k in range(N):
                        val = EN[(j, k)][a][b]
                        g_hs2 = g_hs2 + val.conj() * val
                assert (Q8(F(N, 2)) - g_hs2).is_nonneg_real()
        # Check on Wpos (diagonal positive, so ||Wpos||_1 = Tr(Wpos))
        xx = eval_XX_via_B(N, BN, Wpos)
        trW = mat_trace(Wpos)
        rhs = Q8(F(N, 2)) * trW * trW
        assert (rhs - xx).is_nonneg_real()
        # Check sharp equality on rank-1 Slater determinant W = |0><0|
        W_slater = mat_zero(dimN)
        W_slater[0][0] = ONE
        assert eval_XX_via_B(N, BN, W_slater) == Q8(F(N, 2))
    report_pos("P9", "Entanglement-Coherence Law <X^dag X> <= (N/2)||W||_1^2 with sharp equality on Slater determinants (N=2,4)")

    # ------------------------------------------------------------------------
    # P10: Exact Finite-Torus Pauli Sum Rule 2-Body Cancellation (N=2, 4, 6)
    # ------------------------------------------------------------------------
    for N in (2, 4, 6):
        # Arbitrary rational even weight f(x) = f(-x mod N)
        f = {x: F(1, 1 + min(x, N - x) ** 2) for x in range(N)}
        for x in range(N):
            assert f[x] == f[(-x) % N]
        # Verify antisymmetrized 2-body coefficient c(a,b;c,d) - c(b,a;c,d) == 0 for all a,b,c,d
        # where c(a,b;c,d) = delta_{(a+b)-(c+d) == 0 mod N} * f((c-b)%N) * f((a-c)%N)
        for a in range(N):
            for b in range(N):
                for c in range(N):
                    d = (a + b - c) % N
                    cab = f[(c - b) % N] * f[(a - c) % N]
                    cba = f[(c - a) % N] * f[(b - c) % N]
                    assert cab == cba
    report_pos("P10", "Exact Finite-Torus Pauli Sum Rule: 2-body antisymmetrized kernel vanishes identically for any even weight (N=2,4,6)")

    # ------------------------------------------------------------------------
    # P11: Exact N=2 Full Spectrum & Closed-Form Ground State
    # ------------------------------------------------------------------------
    paulis = [
        ("I", mat_eye(2), 2 * (V0_2[(1, 0)] - Vd_2[(1, 0)]) + (V0_2[(1, 1)] - Vd_2[(1, 1)])),
        ("sigma_x", [[ZERO, ONE], [ONE, ZERO]], 2 * (V0_2[(1, 0)] - Vd_2[(1, 0)]) + (V0_2[(1, 1)] - Vd_2[(1, 1)]) + 2 * (Vd_2[(1, 0)] + Vd_2[(1, 1)])),
        ("sigma_z", [[ONE, ZERO], [ZERO, Q8(-1)]], 2 * (V0_2[(1, 0)] - Vd_2[(1, 0)]) + (V0_2[(1, 1)] - Vd_2[(1, 1)]) + 2 * (Vd_2[(1, 0)] + Vd_2[(1, 1)])),
        ("sigma_y", [[ZERO, -IMAG], [IMAG, ZERO]], 2 * (V0_2[(1, 0)] - Vd_2[(1, 0)]) + (V0_2[(1, 1)] - Vd_2[(1, 1)]) + 4 * Vd_2[(1, 0)]),
    ]
    for name, P, ev_expected in paulis:
        HP = apply_H_tilde(A2, V0_2, Vd_2, P)
        assert mat_eq(HP, mat_scale(Q8(ev_expected), P)), f"N=2 eigenstate {name} failed"
    # Ground state W2 = I/sqrt(2) gives <X^dag X> = 2
    W2_gs = mat_scale(SQRT2.inv(), mat_eye(2))
    assert mat_hs_norm2(W2_gs) == ONE
    assert eval_XX_via_B(2, B2, W2_gs) == Q8(2)
    report_pos("P11", "Exact N=2 closed-form diagonalization in Pauli basis: E0 = 2*dV10 + dV11, gap = 2(V10(d)+V11(d)), <X^dag X> = 2")

    # ------------------------------------------------------------------------
    # P12: Exact N=4 D4-Orbit Reduction & Integer Projector Algebra
    # ------------------------------------------------------------------------
    # Basis of /\^2(C^4): [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    # P2 = (1/2) * [[1,0,0,0,0,-1],[0,0,0,0,0,0],[0,0,1,1,0,0],[0,0,1,1,0,0],[0,0,0,0,0,0],[-1,0,0,0,0,1]]
    P2_int = [
        [1, 0, 0, 0, 0, -1],
        [0, 0, 0, 0, 0, 0],
        [0, 0, 1, 1, 0, 0],
        [0, 0, 1, 1, 0, 0],
        [0, 0, 0, 0, 0, 0],
        [-1, 0, 0, 0, 0, 1],
    ]
    P2 = [[Q8(F(x, 2)) for x in row] for row in P2_int]
    P4 = mat_sub(mat_eye(6), P2)
    assert mat_eq(mat_mul(P2, P2), P2) and mat_eq(mat_mul(P4, P4), P4)
    assert mat_eq(mat_mul(P4, P2), mat_zero(6))
    assert mat_trace(P4) == Q8(4) and mat_trace(P2) == Q8(2)

    expected_orbits = [
        (4, 8, 0, 16, 0),
        (8, 0, 32, 0, 0),
        (4, 0, 16, 0, 0),
        (4, 8, 0, 16, 0),
        (0, 4, 0, 0, 8),
    ]
    for pts, (e4, e2, t44, t42, t22) in zip(orbits4, expected_orbits):
        S_AA = mat_zero(6)
        s44 = s42 = s22 = ZERO
        for p in pts:
            Aq = A4[p]
            Aqd = mat_dag(Aq)
            S_AA = mat_add(S_AA, mat_mul(Aqd, Aq))
            s44 = s44 + mat_trace(mat_mul(mat_mul(P4, Aq), mat_mul(P4, Aqd)))
            s42 = s42 + mat_trace(mat_mul(mat_mul(P4, Aq), mat_mul(P2, Aqd)))
            s22 = s22 + mat_trace(mat_mul(mat_mul(P2, Aq), mat_mul(P2, Aqd)))
        assert mat_eq(S_AA, mat_add(mat_scale(Q8(e4), P4), mat_scale(Q8(e2), P2)))
        assert s44 == Q8(t44) and s42 == Q8(t42) and s22 == Q8(t22)
    report_pos("P12", "Exact N=4 D4-orbit projector algebra: all 5 orbit eigenvalues and traces match exact integers")

    # ------------------------------------------------------------------------
    # P13: Exact N=4 Closed-Form 2x2 Ground State, Eigenvalue Equation, and <X^dag X>
    # ------------------------------------------------------------------------
    # Normalized orthonormal basis of span{P4, P2}: U4 = (1/2) P4, U2 = (1/sqrt(2)) P2
    U4 = mat_scale(Q8(F(1, 2)), P4)
    U2 = mat_scale(SQRT2.inv(), P2)
    assert mat_hs_norm2(U4) == ONE and mat_hs_norm2(U2) == ONE
    assert mat_trace(mat_mul(mat_dag(U4), U2)) == ZERO

    # Compute exact action of H_tilde_4(d) on U4 and U2
    HU4 = apply_H_tilde(A4, V0_4, Vd_4, U4)
    HU2 = apply_H_tilde(A4, V0_4, Vd_4, U2)
    V1_0, V2_0, V3_0, V4_0, V5_0 = orbit_V0_4
    V1_d, V2_d, V3_d, V4_d, V5_d = orbit_Vd_4
    a11 = Q8(4 * (V1_0 + V4_0) + 8 * (V2_0 - V2_d) + 4 * (V3_0 - V3_d))
    a22 = Q8(8 * (V1_0 + V4_0) + 4 * (V5_0 - V5_d))
    a12 = Q8(-4 * (V1_d + V4_d)) * SQRT2
    assert mat_eq(HU4, mat_add(mat_scale(a11, U4), mat_scale(a12, U2)))
    assert mat_eq(HU2, mat_add(mat_scale(a12, U4), mat_scale(a22, U2)))

    # Exact Pythagorean ground eigenvector: x = 23/27, y = (10/27)*sqrt(2)
    x_gs = Q8(F(23, 27))
    y_gs = Q8(F(10, 27)) * SQRT2
    assert x_gs * x_gs + y_gs * y_gs == ONE
    W4_gs = mat_add(mat_scale(x_gs, U4), mat_scale(y_gs, U2))
    assert mat_hs_norm2(W4_gs) == ONE
    # Exact ground-state eigenvalue E0 = a11 - 2*b*q/p where b = 4*(V1_d + V4_d) = 40
    E0_4 = a11 - Q8(F(2 * 40 * 10, 23))
    assert mat_eq(apply_H_tilde(A4, V0_4, Vd_4, W4_gs), mat_scale(E0_4, W4_gs))
    # Verify exact closed-form <X^dag X> = 1 + 3*x^2 + 4*sqrt(2)*x*y + y^2
    xx4_direct = eval_XX_via_B(4, B4, W4_gs)
    xx4_formula = ONE + Q8(3) * x_gs * x_gs + Q8(4) * SQRT2 * x_gs * y_gs + y_gs * y_gs
    assert xx4_direct == xx4_formula
    # Verify d=0 limit: M4(0) has det=0 and annihilates I_6 / sqrt(6)
    HU4_0 = apply_H_tilde(A4, V0_4, V0_4, U4)
    HU2_0 = apply_H_tilde(A4, V0_4, V0_4, U2)
    # I_6 = 2*U4 + sqrt(2)*U2
    HI_0 = mat_add(mat_scale(Q8(2), HU4_0), mat_scale(SQRT2, HU2_0))
    assert mat_eq(HI_0, mat_zero(6))
    report_pos("P13", "Exact N=4 2x2 ground-state equation H_tilde(W4) = E0*W4, d=0 zero-mode I_6, and closed-form <X^dag X> verified")

    # ------------------------------------------------------------------------
    # P14: Exact (1,1,1) Variational Bound & Low-Momentum No-Go Inequality
    # ------------------------------------------------------------------------
    for N, dimN, AN, V0, Vd, Wgs, E0_gs in [
        (2, dim2, A2, V0_2, Vd_2, W2_gs, Q8(2 * (V0_2[(1, 0)] - Vd_2[(1, 0)]) + (V0_2[(1, 1)] - Vd_2[(1, 1)]))),
        (4, dim4, A4, V0_4, Vd_4, W4_gs, E0_4),
    ]:
        # E_111 = (1/D) <I| H_tilde |I> = N^2 / (4(N-1)) * sum'_{q0} (V0(q) - Vd(q))
        e111_direct = eval_energy_direct(AN, V0, Vd, mat_eye(dimN)) * Q8(F(1, dimN))
        sum_dV = sum((V0[k] - Vd[k]) for k in V0)
        e111_formula = Q8(F(N * N, 4 * (N - 1)) * sum_dV)
        assert e111_direct == e111_formula
        assert (e111_formula - E0_gs).is_nonneg_real()
        e_exch, _ = eval_energy_sos(AN, V0, Vd, Wgs)
        assert (e111_formula - e_exch).is_nonneg_real()
    report_pos("P14", "Exact (1,1,1) variational energy E_111 = N^2/(4(N-1))*sum dV and bounds E0 <= E_111, E_exch <= E_111 (N=2,4)")

    # ------------------------------------------------------------------------
    # P15: Exact Jacobi / GMP Commutator Propagation Identity (N=2, 4)
    # ------------------------------------------------------------------------
    for N, AN, W in [(2, A2, W2_indef), (4, A4, W4_indef)]:
        scale = 4 // N
        pairs = [((1, 0), (0, 1)), ((1, 0), (1, 1))]
        for q1, q2 in pairs:
            A1, A2_op = AN[q1], AN[q2]
            lhs = mat_comm(mat_comm(A1, A2_op), W)
            rhs = mat_sub(mat_comm(A1, mat_comm(A2_op, W)), mat_comm(A2_op, mat_comm(A1, W)))
            assert mat_eq(lhs, rhs)
            # Squared triangle inequality: ||X - Y||^2 <= 2||X||^2 + 2||Y||^2
            n_lhs2 = mat_hs_norm2(lhs)
            n_x2 = mat_hs_norm2(mat_comm(A1, mat_comm(A2_op, W)))
            n_y2 = mat_hs_norm2(mat_comm(A2_op, mat_comm(A1, W)))
            assert (Q8(2) * (n_x2 + n_y2) - n_lhs2).is_nonneg_real()
    report_pos("P15", "Exact Jacobi/GMP commutator propagation identity and HS norm bound verified (N=2,4)")

    # ========================================================================
    # NEGATIVE CONTROLS (active falsification of perturbed hypotheses)
    # ========================================================================

    # N1: Wrong-sign interlayer coupling Vd < 0 destroys W > 0 ground state
    Vd_2_neg = {k: -v for k, v in Vd_2.items()}
    e_I_neg = eval_energy_direct(A2, V0_2, Vd_2_neg, W2_gs)
    W2_sigy = mat_scale(SQRT2.inv(), [[ZERO, -IMAG], [IMAG, ZERO]])
    e_Y_neg = eval_energy_direct(A2, V0_2, Vd_2_neg, W2_sigy)
    assert (e_I_neg - e_Y_neg).is_pos_real()
    report_neg("N1", "Wrong-sign coupling v_12 < 0 falsifies Lieb ground state: E(sigma_y) < E(I)")

    # N2: Reducible subalgebra (only n0 = 0 modes) -> commutant dim > 1 (non-unique GS)
    eqs_red = []
    nvars = dim4 * dim4
    for m in (1, 2, 3):
        Aq = A4[(m, 0)]
        for i in range(dim4):
            for j in range(dim4):
                row = [ZERO] * nvars
                for t in range(dim4):
                    if not Aq[t][j].is_zero():
                        row[i * dim4 + t] = row[i * dim4 + t] + Aq[t][j]
                    if not Aq[i][t].is_zero():
                        row[t * dim4 + j] = row[t * dim4 + j] - Aq[i][t]
                if any(not x.is_zero() for x in row):
                    eqs_red.append(row)
    comm_red = nvars - rank_over_Q8(eqs_red)
    assert comm_red > 1
    report_neg("N2", f"Reducible commuting subalgebra (n0=0) yields commutant dim = {comm_red} > 1 (uniqueness fails)")

    # N3: Broken zero-momentum maximality for indefinite W (N=2)
    W2_sigz = mat_scale(SQRT2.inv(), [[ONE, ZERO], [ZERO, Q8(-1)]])
    U2_sigz = [[ONE, ZERO], [ZERO, Q8(-1)]]
    xx_id = eval_XX_via_B(2, B2, W2_sigz)
    xx_sigz = eval_XM_sq(2, B2, W2_sigz, U2_sigz)
    assert xx_sigz == Q8(2) and (xx_sigz - xx_id).is_pos_real()
    report_neg("N3", "Indefinite W = sigma_z/sqrt(2) falsifies zero-momentum maximality: <X(sigma_z)^dag X(sigma_z)> = 2 > 0 = <X^dag X>")

    # N4: Broken strict negativity S_{12}(q) < 0 for indefinite W (N=2)
    # S_{12}(0,1) = -(1/2) Tr(sigma_z sigma_x sigma_z sigma_x) / 2 = +(1/2) > 0
    s12_indef = Q8(F(-1, 2)) * mat_trace(mat_mul(mat_mul(W2_sigz, A2[(0, 1)]), mat_mul(W2_sigz, mat_dag(A2[(0, 1)]))))
    assert s12_indef.is_pos_real()
    report_neg("N4", "Indefinite W = sigma_z/sqrt(2) gives S_{12}(0,1) = +1/2 > 0, falsifying S_{12} < 0 without W > 0")

    # N5: Violated lower bound <X^dag X> >= N/4 for indefinite W (S=0 singlet)
    assert xx_id == ZERO and (Q8(F(2, 4)) - xx_id).is_pos_real()
    report_neg("N5", "Indefinite S=0 singlet W = sigma_z/sqrt(2) gives <X^dag X> = 0 < 1/2 = N/4, proving W >= 0 is necessary")

    # N6: Broken Pauli 2-body cancellation for asymmetric weight f(x) != f(-x) on Z/4Z
    f_asym = {0: F(1), 1: F(2), 2: F(3), 3: F(5)}  # f(1) != f(3)
    # Check a=1, b=2, c=0, d=3: c-b = 2, a-c = 1 vs c-a = 3, b-c = 2
    assert f_asym[(0 - 2) % 4] * f_asym[(1 - 0) % 4] != f_asym[(0 - 1) % 4] * f_asym[(2 - 0) % 4]
    report_neg("N6", "Asymmetric weight f(x) != f(-x) breaks Pauli 2-body cancellation (c_{1,2;0,3} != c_{2,1;0,3})")

    # N7: Broken Bare Casimir Identity if q0 = (0,0) is erroneously included
    S_with_0 = mat_zero(dim2)
    for key, Aq in A2.items():
        S_with_0 = mat_add(S_with_0, mat_mul(mat_dag(Aq), Aq))
    assert not mat_eq(S_with_0, mat_scale(Q8(F(2 * 2 * 3, 4)), mat_eye(dim2)))
    report_neg("N7", "Including q0=(0,0) breaks Bare Casimir Identity (gives 4*I instead of 3*I for N=2)")

    # N8: Broken N=4 D4-invariant subspace span{P4, P2} under anisotropic couplings
    V0_4_aniso = dict(V0_4)
    Vd_4_aniso = dict(Vd_4)
    V0_4_aniso[(1, 0)] = F(20)  # breaks C4 symmetry V(1,0) != V(0,1)
    HU4_aniso = apply_H_tilde(A4, V0_4_aniso, Vd_4_aniso, U4)
    c4 = mat_trace(mat_mul(mat_dag(U4), HU4_aniso))
    c2 = mat_trace(mat_mul(mat_dag(U2), HU4_aniso))
    proj = mat_add(mat_scale(c4, U4), mat_scale(c2, U2))
    assert not mat_eq(HU4_aniso, proj)
    report_neg("N8", "Anisotropic V(1,0) != V(0,1) breaks invariance of span{P4, P2} under H_tilde_4")

    # N9: Sharpness of N/2 constant in Entanglement-Coherence Law (fails if tightened to N/4)
    W4_slater = mat_zero(6)
    W4_slater[0][0] = ONE
    xx_slater = eval_XX_via_B(4, B4, W4_slater)
    assert xx_slater == Q8(2) and (xx_slater - Q8(F(4, 4))).is_pos_real()
    report_neg("N9", "Slater determinant W=|0,1><0,1| gives <X^dag X> = 2 > 1 = (N/4)||W||_1^2, proving N/2 constant is sharp")

    # N10: I_6 is NOT an eigenstate of H_tilde_4(d) for d > 0 (Delta V > 0)
    HI_d = apply_H_tilde(A4, V0_4, Vd_4, mat_eye(6))
    lam_I = mat_trace(HI_d) * Q8(F(1, 6))
    assert not mat_eq(HI_d, mat_scale(lam_I, mat_eye(6)))
    report_neg("N10", "Halperin (1,1,1) state W = I_6/sqrt(6) fails to be an eigenstate of H_tilde_4(d) for d > 0")

    # N11: Negative Delta V (Vd > V0) breaks non-negativity of E_cap and E0
    Vd_2_too_big = {k: v + F(3) for k, v in V0_2.items()}
    e_exch_bad, e_cap_bad = eval_energy_sos(A2, V0_2, Vd_2_too_big, W2_gs)
    assert (-e_cap_bad).is_pos_real() and (-(e_exch_bad + e_cap_bad)).is_pos_real()
    report_neg("N11", "Unphysical V_d > V_0 (Delta V < 0) yields E_cap < 0 and E_0 < 0, falsifying non-negativity")

    # N12: Flipped phase sign exp(-i*pi*mn/N) breaks GMP algebra
    # Build flipped A4_{(1,1)}^{bad} = -i * A4_{(1,1)}? Actually flip sign of m*n term:
    A4_10 = A4[(1, 0)]
    A4_01 = A4[(0, 1)]
    A4_11_bad = mat_scale(exp_i_pi_k_over_4(-2), A4[(1, 1)])  # exp(-i*pi/4) instead of exp(+i*pi/4)
    lhs_gmp = mat_comm(A4_10, A4_01)
    coeff_gmp = exp_i_pi_k_over_4(1) - exp_i_pi_k_over_4(-1)
    assert not mat_eq(lhs_gmp, mat_scale(coeff_gmp, A4_11_bad))
    report_neg("N12", "Flipped magnetic phase exp(-i*pi*mn/N) breaks GMP commutator [A_{(1,0)}, A_{(0,1)}]")

    elapsed_ms = (time.perf_counter_ns() - t0) // 1_000_000
    print(f"\nSUMMARY: {pos_passed}/15 positive checks passed, {neg_passed}/12 negative controls passed in {elapsed_ms} ms.")
    assert pos_passed == 15 and neg_passed == 12
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
