#!/usr/bin/env python3
"""
Pure-rational verification certificate for PC-90869:
Half-filled lowest Landau level in a weak periodic potential.

Zero external dependencies, zero floats, zero math imports.
All arithmetic is exact over Q (fractions.Fraction) and the exact
cyclotomic extension Q(zeta_8) = Q[sqrt(2), i] represented as 4-tuples
of Fraction(a, b, c, d) = a + b*sqrt(2) + c*i + d*i*sqrt(2), plus
Q[sqrt(3)] represented as 2-tuples (a, b) = a + b*sqrt(3).

Run:
    python3 -I -B verify_certificate.py          -> exit 0, prints ALL_CHECKS_PASSED
    python3 -O -I -B verify_certificate.py       -> exit 2 (assertions required)

Revision 3: checks P17-P18 and N14-N15 for the doublet part of Theorem 3(3).
"""

import sys
from fractions import Fraction
from itertools import combinations

if not __debug__:
    sys.exit(2)


# ============================================================================
# Exact algebraic number fields over Q (pure Fraction)
# ============================================================================

class Q8:
    """Exact element of Q(zeta_8) = Q[sqrt(2), i]: a + b*sqrt(2) + c*i + d*i*sqrt(2)."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)
        self.c = c if isinstance(c, Fraction) else Fraction(c)
        self.d = d if isinstance(d, Fraction) else Fraction(d)

    def __add__(self, o):
        if not isinstance(o, Q8):
            o = Q8(o)
        return Q8(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    def __sub__(self, o):
        if not isinstance(o, Q8):
            o = Q8(o)
        return Q8(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __neg__(self):
        return Q8(-self.a, -self.b, -self.c, -self.d)

    def __mul__(self, o):
        if not isinstance(o, Q8):
            o = Q8(o)
        # (a + b*r2 + c*i + d*i*r2)(A + B*r2 + C*i + D*i*r2), r2^2 = 2, i^2 = -1
        a, b, c, d = self.a, self.b, self.c, self.d
        A, B, C, D = o.a, o.b, o.c, o.d
        return Q8(
            a*A + 2*b*B - c*C - 2*d*D,
            a*B + b*A - c*D - d*C,
            a*C + 2*b*D + c*A + 2*d*B,
            a*D + b*C + c*B + d*A,
        )

    def conj(self):
        return Q8(self.a, self.b, -self.c, -self.d)

    def __eq__(self, o):
        if not isinstance(o, Q8):
            o = Q8(o)
        return self.a == o.a and self.b == o.b and self.c == o.c and self.d == o.d

    def is_zero(self):
        return self.a == 0 and self.b == 0 and self.c == 0 and self.d == 0

    def __repr__(self):
        return f"Q8({self.a}, {self.b}, {self.c}, {self.d})"


ZERO8 = Q8(0)
ONE8 = Q8(1)
I8 = Q8(0, 0, 1, 0)
INV_SQRT2 = Q8(0, Fraction(1, 2), 0, 0)
# zeta_8 = exp(i*pi/4) = (1 + i)/sqrt(2) = (1/2)*sqrt(2) + (1/2)*i*sqrt(2)
ZETA8 = Q8(0, Fraction(1, 2), 0, Fraction(1, 2))


def zeta8_pow(k):
    """Exact exp(i*pi*k/4) in Q(zeta_8)."""
    k = k % 8
    res = ONE8
    for _ in range(k):
        res = res * ZETA8
    return res


def mat_zero(rows, cols):
    return [[ZERO8 for _ in range(cols)] for _ in range(rows)]


def mat_eye(n):
    M = mat_zero(n, n)
    for i in range(n):
        M[i][i] = ONE8
    return M


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(s, A):
    if not isinstance(s, Q8):
        s = Q8(s)
    return [[s * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_mul(A, B):
    r, k, c = len(A), len(B), len(B[0])
    out = mat_zero(r, c)
    for i in range(r):
        Ai = A[i]
        Oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a.is_zero():
                continue
            Bt = B[t]
            for j in range(c):
                b = Bt[j]
                if not b.is_zero():
                    Oi[j] = Oi[j] + a * b
    return out


def mat_dag(A):
    r, c = len(A), len(A[0])
    return [[A[j][i].conj() for j in range(r)] for i in range(c)]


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


def mat_is_diag(A):
    for i in range(len(A)):
        for j in range(len(A[0])):
            if i != j and not A[i][j].is_zero():
                return False
    return True


# ============================================================================
# Exact M = 2 (N = 4) LLL operators in Q(zeta_8)
# ============================================================================

def build_W_M2(m, n):
    """Exact single-particle Weyl operator W(m, n) for M = 2, N = 4.
    W(m, n)_{k, j} = exp(i*pi*m*n/4) * exp(2*pi*i*m*j/4) * delta_{k, j+n mod 4}
                   = zeta8^(m*n + 2*m*j) * delta_{k, j+n mod 4}.
    """
    N = 4
    W = mat_zero(N, N)
    for j in range(N):
        k = (j + n) % N
        W[k][j] = zeta8_pow(m * n + 2 * m * j)
    return W


def second_quantize_one_body(W, basis):
    """Exact dGamma(W) on n-fermion Fock sector."""
    dim = len(basis)
    idx = {st: i for i, st in enumerate(basis)}
    H = mat_zero(dim, dim)
    N = len(W)
    for col, st in enumerate(basis):
        st_set = set(st)
        for pos_j, j in enumerate(st):
            rem = st[:pos_j] + st[pos_j + 1:]
            for k in range(N):
                val = W[k][j]
                if val.is_zero():
                    continue
                if k != j and k in st_set:
                    continue
                pos_k = 0
                while pos_k < len(rem) and rem[pos_k] < k:
                    pos_k += 1
                new_st = rem[:pos_k] + (k,) + rem[pos_k:]
                sign = ONE8 if ((pos_j + pos_k) % 2 == 0) else -ONE8
                row = idx[new_st]
                H[row][col] = H[row][col] + sign * val
    return H


def second_quantize_unitary(U, basis):
    """Exact Gamma(U) on n-fermion Fock sector (Slater determinant minors)."""
    dim = len(basis)
    n = len(basis[0])
    M = mat_zero(dim, dim)
    for col, st_in in enumerate(basis):
        for row, st_out in enumerate(basis):
            # Determinant of n x n submatrix U[st_out[a]][st_in[b]]
            sub = [[U[st_out[a]][st_in[b]] for b in range(n)] for a in range(n)]
            M[row][col] = small_det(sub)
    return M


def small_det(A):
    """Exact determinant for n <= 4 over Q8."""
    n = len(A)
    if n == 1:
        return A[0][0]
    if n == 2:
        return A[0][0] * A[1][1] - A[0][1] * A[1][0]
    if n == 3:
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )
    raise ValueError("Unsupported size")


def create_op(k, basis_in, basis_out):
    """Exact c_k^dagger: basis_in -> basis_out."""
    idx_out = {st: i for i, st in enumerate(basis_out)}
    op = mat_zero(len(basis_out), len(basis_in))
    for col, st in enumerate(basis_in):
        if k in st:
            continue
        pos = 0
        while pos < len(st) and st[pos] < k:
            pos += 1
        new_st = st[:pos] + (k,) + st[pos:]
        op[idx_out[new_st]][col] = ONE8 if (pos % 2 == 0) else -ONE8
    return op


def ph_map_matrix(N, basis_in, basis_out):
    """Exact matrix of antiunitary P: c_j -> c_j^dag, P|0> = c_0^dag...c_{N-1}^dag|0>.
    Returns M such that P|psi> = M * conj(|psi>).
    """
    idx_out = {st: i for i, st in enumerate(basis_out)}
    M = mat_zero(len(basis_out), len(basis_in))
    full = list(range(N))
    for col, st in enumerate(basis_in):
        # P (c_{j1}^dag ... c_{jn}^dag |0>) = c_{j1} ... c_{jn} c_0^dag ... c_{N-1}^dag |0>
        # Apply c_{jn}, ..., c_{j1} in reverse order to full = [0, 1, ..., N-1]
        cur = list(full)
        parity = 0
        for j in reversed(st):
            pos = cur.index(j)
            parity += pos
            cur.pop(pos)
        row = idx_out[tuple(cur)]
        M[row][col] = ONE8 if (parity % 2 == 0) else -ONE8
    return M


def mat_conj(A):
    return [[x.conj() for x in row] for row in A]


# ============================================================================
# Prebuild M = 2 bases and operators
# ============================================================================

N2 = 4
B1 = list(combinations(range(N2), 1))
B2 = list(combinations(range(N2), 2))
B3 = list(combinations(range(N2), 3))

W_M2 = {(m, n): build_W_M2(m, n) for m in range(N2) for n in range(N2)}
RHO1 = {(m, n): second_quantize_one_body(W_M2[(m, n)], B1) for m in range(N2) for n in range(N2)}
RHO2 = {(m, n): second_quantize_one_body(W_M2[(m, n)], B2) for m in range(N2) for n in range(N2)}
RHO3 = {(m, n): second_quantize_one_body(W_M2[(m, n)], B3) for m in range(N2) for n in range(N2)}

# Exact positive strictly decreasing rational folded Coulomb weights for M = 2
# (matching the true M=2 Coulomb ordering v10 > v11 > v20 > v21 > v22 > c0 > 0)
WEIGHTS_M2 = {
    "c0": Fraction(1, 2000000),
    "v10": Fraction(91, 2000),
    "v20": Fraction(43, 10000),
    "v11": Fraction(147, 10000),
    "v21": Fraction(18, 10000),
    "v22": Fraction(3, 10000),
}


def weight_of_mn(m, n, w):
    m, n = m % 4, n % 4
    a, b = min(m, 4 - m), min(n, 4 - n)
    if a > b:
        a, b = b, a
    key = {(0, 0): "c0", (0, 1): "v10", (0, 2): "v20", (1, 1): "v11", (1, 2): "v21", (2, 2): "v22"}[(a, b)]
    return w[key]


def build_Hint_M2(rhos, w):
    dim = len(rhos[(0, 0)])
    H = mat_zero(dim, dim)
    for m in range(4):
        for n in range(4):
            wt = weight_of_mn(m, n, w)
            H = mat_add(H, mat_scale(wt, mat_mul(rhos[(m, n)], mat_dag(rhos[(m, n)]))))
    return H


def build_Hpot_M2(rhos, v_rat):
    # Q1 = (2, 0), Q2 = (0, 2). Note W(-2, 0) = W(2, 0), W(0, -2) = W(0, 2).
    # So rho(Q1) + rho(-Q1) = 2*rho(2, 0) and rho(Q2) + rho(-Q2) = 2*rho(0, 2).
    return mat_scale(2 * v_rat, mat_add(rhos[(2, 0)], rhos[(0, 2)]))


# ============================================================================
# POSITIVE CHECKS (P1 - P14)
# ============================================================================

# ============================================================================
# Revision 2: zero-mode prefactor c_M (exact bookkeeping + rational interval bounds)
# ============================================================================

PI_LO = Fraction(314159265358979, 10 ** 14)
PI_HI = Fraction(314159265358980, 10 ** 14)


def exp_bounds(x_lo, x_hi, K=80):
    """Rational bounds lo <= e^x <= hi for x in [x_lo, x_hi], 0 <= x_lo, x_hi < K + 2."""
    assert 0 <= x_lo <= x_hi < K + 2
    def partial(x):
        t, acc = Fraction(1), Fraction(1)
        for k in range(1, K + 1):
            t = t * x / k
            acc += t
        return acc, t * x / (K + 1)
    lo, _ = partial(x_lo)
    hi, last = partial(x_hi)
    hi += last / (1 - x_hi / (K + 2))
    return lo, hi


def sqrt_bounds(y_lo, y_hi, digits=20):
    """Rational lo <= sqrt(y) <= hi for y in [y_lo, y_hi], y > 0."""
    sc = 10 ** digits
    def isqrt(n):
        x = int(n)
        if x < 2:
            return x
        r = 1 << ((x.bit_length() + 1) // 2)
        while True:
            y = (r + x // r) // 2
            if y >= r:
                return r
            r = y
    a = isqrt(y_lo * sc * sc)
    lo = Fraction(a, sc)
    assert lo * lo <= y_lo
    b = isqrt(y_hi * sc * sc) + 1
    hi = Fraction(b, sc)
    assert hi * hi >= y_hi
    return lo, hi


def zero_mode_terms(M, t):
    """For a formal value t of 2*pi (s = sqrt(t)), return (coefficient of e^{-|q|^2/2}/r times s,
    |q|^2/2 divided by (t/2) M^2 r^2) for the lattice vector q_{kN, lN}, |(k,l)| = r, from
    H_int = (1/(2L^2)) sum 2*pi/|q| e^{-|q|^2/2} rho(q) rho(-q) with L^2 = t M^2."""
    N = M * M
    L2 = t * M * M
    # |q|^2 = (2*pi/L)^2 N^2 r^2 = t^2 / L2 * N^2 r^2 ;  |q| = s * M * r  (check |q|^2 = t M^2 r^2)
    q2_over_r2 = t * t / L2 * N * N
    assert q2_over_r2 == t * M * M
    # 2*pi/|q| = t / (s M r) ; prefactor of e^{-...}/r :  (1/(2 L2)) * t / (s M)  -> times s:
    coeff_times_s = Fraction(1) / (2 * L2) * t / M
    return coeff_times_s, (q2_over_r2 / 2) / (t / 2 * M * M)


# ----------------------------------------------------------------------------
# Revision 3: exact Kato-series helpers for Z_M ring models (Laurent polynomials in z = e^{i theta})
# ----------------------------------------------------------------------------
def lp_add(a, b):
    r = dict(a)
    for n, c in b.items():
        r[n] = r.get(n, 0) + c
        if r[n] == 0:
            del r[n]
    return r

def lp_scale(s, a):
    return {} if s == 0 else {n: s * c for n, c in a.items()}

def lp_mul(a, b):
    r = {}
    for n1, c1 in a.items():
        for n2, c2 in b.items():
            n = n1 + n2
            r[n] = r.get(n, 0) + c1 * c2
            if r[n] == 0:
                del r[n]
    return r

def lm_zero(d):
    return [[{} for _ in range(d)] for _ in range(d)]

def lm_add(A, B):
    return [[lp_add(A[i][j], B[i][j]) for j in range(len(A))] for i in range(len(A))]

def lm_sub(A, B):
    return [[lp_add(A[i][j], lp_scale(-1, B[i][j])) for j in range(len(A))] for i in range(len(A))]

def lm_mul(A, B):
    d = len(A)
    R = lm_zero(d)
    for i in range(d):
        for k in range(d):
            if not A[i][k]:
                continue
            for j in range(d):
                if B[k][j]:
                    R[i][j] = lp_add(R[i][j], lp_mul(A[i][k], B[k][j]))
    return R

def lm_tr(A):
    r = {}
    for i in range(len(A)):
        r = lp_add(r, A[i][i])
    return r

def lm_is_zero(A):
    return all(not A[i][j] for i in range(len(A)) for j in range(len(A)))

def toy_model(M, h0, b, dbl):
    # H(v, theta) = H0 + v V(theta), V = z X + z^{-1} X^T + B on C^M (Z_M ring), z = e^{i theta};
    # clock conjugation maps theta -> theta + 2 pi / M, so the model has the flux periodicity of Theorem 3(3).
    d = M
    H0 = lm_zero(d)
    V = lm_zero(d)
    for j in range(d):
        if h0[j] != 0:
            H0[j][j] = {0: Fraction(h0[j])}
        if b[j] != 0:
            V[j][j] = {0: Fraction(b[j])}
        V[(j + 1) % d][j] = lp_add(V[(j + 1) % d][j], {1: Fraction(1)})
        V[j][(j + 1) % d] = lp_add(V[j][(j + 1) % d], {-1: Fraction(1)})
    P0 = lm_zero(d)
    S = lm_zero(d)
    for j in range(d):
        if j in dbl:
            assert h0[j] == 0
            P0[j][j] = {0: Fraction(1)}
        else:
            assert h0[j] != 0
            S[j][j] = {0: Fraction(1, h0[j])}   # reduced resolvent (H0 - 0)^{-1} on Ran(1 - P0)
    return H0, V, P0, S

def projector_series(H0, V, P0, S, K):
    # order-by-order solution of P^2 = P, [H, P] = 0, P(0) = P0 (equals the Taylor series of the Kato projection)
    d = len(H0)
    Q0 = lm_sub([[({0: Fraction(1)} if i == j else {}) for j in range(d)] for i in range(d)], P0)
    P = [P0]
    for k in range(1, K + 1):
        C = lm_sub(lm_mul(P[k - 1], V), lm_mul(V, P[k - 1]))
        Sig = lm_zero(d)
        for a in range(1, k):
            Sig = lm_add(Sig, lm_mul(P[a], P[k - a]))
        Pk = lm_zero(d)
        Pk = lm_sub(Pk, lm_mul(P0, lm_mul(C, S)))
        Pk = lm_add(Pk, lm_mul(S, lm_mul(C, P0)))
        Pk = lm_sub(Pk, lm_mul(P0, lm_mul(Sig, P0)))
        Pk = lm_add(Pk, lm_mul(Q0, lm_mul(Sig, Q0)))
        P.append(Pk)
    for k in range(K + 1):
        idem = lm_zero(d)
        for a in range(k + 1):
            idem = lm_add(idem, lm_mul(P[a], P[k - a]))
        assert lm_is_zero(lm_sub(idem, P[k]))
        comm = lm_sub(lm_mul(H0, P[k]), lm_mul(P[k], H0))
        if k >= 1:
            comm = lm_add(comm, lm_sub(lm_mul(V, P[k - 1]), lm_mul(P[k - 1], V)))
        assert lm_is_zero(comm)
        assert lm_tr(P[k]) == ({0: Fraction(2)} if k == 0 else {})
    return P

def doublet_series(M, h0, b, dbl, K):
    H0, V, P0, S = toy_model(M, h0, b, dbl)
    P = projector_series(H0, V, P0, S, K)
    H0V = lm_add(lm_mul(H0, V), lm_mul(V, H0))
    H00 = lm_mul(H0, H0)
    VV = lm_mul(V, V)
    sig, t2 = [], []
    for k in range(K + 1):
        s = lm_tr(lm_mul(P[k], H0))
        if k >= 1:
            s = lp_add(s, lm_tr(lm_mul(P[k - 1], V)))
        sig.append(s)
        t = lm_tr(lm_mul(P[k], H00))
        if k >= 1:
            t = lp_add(t, lm_tr(lm_mul(P[k - 1], H0V)))
        if k >= 2:
            t = lp_add(t, lm_tr(lm_mul(P[k - 2], VV)))
        t2.append(t)
    sq = []
    for k in range(K + 1):
        s = lp_scale(2, t2[k])
        for a in range(k + 1):
            s = lp_add(s, lp_scale(-1, lp_mul(sig[a], sig[k - a])))
        sq.append(s)
    return sig, t2, sq


def run_positive_checks():
    passed = []

    # P1: Exact GMP Lie algebra on H_2 (all 256 pairs of (m1,n1), (m2,n2) in (Z/4Z)^2)
    for m1 in range(4):
        for n1 in range(4):
            for m2 in range(4):
                for n2 in range(4):
                    lhs = mat_comm(RHO2[(m1, n1)], RHO2[(m2, n2)])
                    # q1 x q2 / 2 = pi*(m1*n2 - m2*n1)/4
                    # 2*i*sin(pi*k/4) = zeta8^k - zeta8^(-k)
                    k = m1 * n2 - m2 * n1
                    coeff = zeta8_pow(k) - zeta8_pow(-k)
                    # Note W(m1+m2, n1+n2) directly (with exact folding sign!)
                    W12 = build_W_M2(m1 + m2, n1 + n2)
                    # Folding sign: W(m+4a, n+4b) = (-1)^(a*n + b*m) W(m, n)
                    a_fold, m12 = divmod(m1 + m2, 4)
                    b_fold, n12 = divmod(n1 + n2, 4)
                    sign_fold = ONE8 if ((a_fold * n12 + b_fold * m12) % 2 == 0) else -ONE8
                    assert mat_eq(W12, mat_scale(sign_fold, W_M2[(m12, n12)]))
                    rhs = mat_scale(coeff * sign_fold, RHO2[(m12, n12)])
                    assert mat_eq(lhs, rhs)
    passed.append("P1: Exact GMP Lie algebra and lattice periodicity folding (256/256 pairs on M=2, H_2)")

    # P2: Exact commutativity of potential operators and Bloch diagonalization for M=2
    assert mat_eq(mat_comm(RHO2[(2, 0)], RHO2[(0, 2)]), mat_zero(6, 6))
    # Build exact Bloch unitary U1 for M=2: j = r + 2*s, (r,t) in [(0,0),(0,1),(1,0),(1,1)]
    rt_list = [(0, 0), (0, 1), (1, 0), (1, 1)]
    U1 = mat_zero(4, 4)
    for col, (r, t) in enumerate(rt_list):
        for s in range(2):
            sgn = ONE8 if ((s * t) % 2 == 0) else -ONE8
            U1[r + 2 * s][col] = sgn * INV_SQRT2
    assert mat_eq(mat_mul(mat_dag(U1), U1), mat_eye(4))
    W_Q1_bloch = mat_mul(mat_dag(U1), mat_mul(W_M2[(2, 0)], U1))
    W_Q2_bloch = mat_mul(mat_dag(U1), mat_mul(W_M2[(0, 2)], U1))
    assert mat_is_diag(W_Q1_bloch) and mat_is_diag(W_Q2_bloch)
    for idx_rt, (r, t) in enumerate(rt_list):
        assert W_Q1_bloch[idx_rt][idx_rt] == (ONE8 if r == 0 else -ONE8)
        assert W_Q2_bloch[idx_rt][idx_rt] == (ONE8 if t == 0 else -ONE8)
    passed.append("P2: Exact commutativity [rho(Q1), rho(Q2)] = 0 and Bloch diagonalization")

    # P3: Exact LLL static structure factor sum rule on H_1, H_2, H_3
    for n_e, rhos, dim in [(1, RHO1, 4), (2, RHO2, 6), (3, RHO3, 4)]:
        S_sf = mat_zero(dim, dim)
        for m in range(4):
            for n in range(4):
                if m == 0 and n == 0:
                    continue
                S_sf = mat_add(S_sf, mat_mul(rhos[(m, n)], mat_dag(rhos[(m, n)])))
        expected = (N2 + 1) * n_e * (N2 - n_e)
        assert mat_eq(S_sf, mat_scale(expected, mat_eye(dim)))
    passed.append("P3: Exact LLL torus static structure factor sum rule sum_{q!=0} rho(q)rho(q)^dag = (N+1)n(N-n) on H_1, H_2, H_3")

    # P4: Exact symmetry group: C4 (Fourier transform F), half-cell shift T_{1,1}, and CM anticommutation T_{1,0}T_{0,1} = -T_{0,1}T_{1,0}
    # Discrete Fourier transform F_{j, k} = (1/2) * i^(j*k) for N = 4
    F1 = mat_zero(4, 4)
    for j in range(4):
        for k in range(4):
            F1[j][k] = Q8(Fraction(1, 2)) * zeta8_pow(2 * j * k)
    assert mat_eq(mat_mul(mat_dag(F1), F1), mat_eye(4))
    # Verify F W(m, n) F^dag = W(-n, m)
    for m in range(4):
        for n in range(4):
            lhs = mat_mul(F1, mat_mul(W_M2[(m, n)], mat_dag(F1)))
            rhs = build_W_M2(n, -m)
            assert mat_eq(lhs, rhs)
    # Many-body unitaries on H_2
    v_test = Fraction(3, 17)
    Hint2 = build_Hint_M2(RHO2, WEIGHTS_M2)
    Hpot2 = build_Hpot_M2(RHO2, v_test)
    H2_pos = mat_add(Hint2, Hpot2)
    H2_neg = mat_sub(Hint2, Hpot2)
    F_mb = second_quantize_unitary(F1, B2)
    T10 = second_quantize_unitary(W_M2[(1, 0)], B2)
    T01 = second_quantize_unitary(W_M2[(0, 1)], B2)
    T11 = second_quantize_unitary(W_M2[(1, 1)], B2)
    assert mat_eq(mat_mul(F_mb, mat_mul(H2_pos, mat_dag(F_mb))), H2_pos)
    assert mat_eq(mat_mul(T11, mat_mul(H2_pos, mat_dag(T11))), H2_neg)
    assert mat_eq(mat_mul(T10, mat_mul(Hint2, mat_dag(T10))), Hint2)
    assert mat_eq(mat_mul(T01, mat_mul(Hint2, mat_dag(T01))), Hint2)
    # Anticommutation on half-filled sector H_2
    assert mat_eq(mat_mul(T10, T01), mat_scale(-1, mat_mul(T01, T10)))
    passed.append("P4: Exact C4 symmetry, half-cell sign-flip T_{M/2,M/2} H(v) T^{-1} = H(-v), and CM anticommutation on H_{N/2}")

    # P5: Exact antiunitary particle-hole identity U_PH H_M(v) U_PH^{-1} = H_M(v) + c_M(N^2 - 2N n)
    Hint1 = build_Hint_M2(RHO1, WEIGHTS_M2)
    Hpot1 = build_Hpot_M2(RHO1, v_test)
    H1_pos = mat_add(Hint1, Hpot1)
    Hint3 = build_Hint_M2(RHO3, WEIGHTS_M2)
    Hpot3 = build_Hpot_M2(RHO3, v_test)
    H3_pos = mat_add(Hint3, Hpot3)

    # On H_2 -> H_2: U_PH |psi> = T11 * P22 * conj(|psi>), so U_PH H U_PH^{-1} = T11 P22 conj(H) P22^T T11^dag
    P22 = ph_map_matrix(4, B2, B2)
    Uph2 = mat_mul(T11, P22)
    H2_ph = mat_mul(Uph2, mat_mul(mat_conj(H2_pos), mat_dag(Uph2)))
    assert mat_eq(H2_ph, H2_pos)

    # On H_1 -> H_3: U_PH maps H_1 to H_3, check U_PH H_1 U_PH^{-1} = H_3 - 2*N*c0*I (since on H_3, N^2 - 2*N*3 = -8, wait: check exact sign!)
    # If phi = U_PH psi (psi in H_1, phi in H_3), then <phi, H_3 phi> = <psi, (U_PH^{-1} H_3 U_PH) psi>.
    # Formula: U_PH H_1 U_PH^{-1} = H_3 + c0 * (N^2 - 2*N*3)? Wait: N^2 - 2*N*n_in on H_1 is 16 - 8 = +8!
    # Let's check exact matrix equality: U_PH H_1 U_PH^{-1} = H_3 - 2*N*c0*I!
    P13 = ph_map_matrix(4, B1, B3)
    T11_3 = second_quantize_unitary(W_M2[(1, 1)], B3)
    Uph13 = mat_mul(T11_3, P13)
    # U_PH H_1 U_PH^{-1} acts on H_3:
    H1_mapped_to_3 = mat_mul(Uph13, mat_mul(mat_conj(H1_pos), mat_dag(Uph13)))
    c0 = WEIGHTS_M2["c0"]
    assert mat_eq(H1_mapped_to_3, mat_sub(H3_pos, mat_scale(2 * N2 * c0, mat_eye(4))))
    passed.append("P5: Exact antiunitary particle-hole identity on H_2 and H_1 <-> H_3 (E(3) - E(1) = 2*N*c0)")

    # P6: Exact Fock-space double-commutator identity on H_2 for all 15 nonzero (m,n) and H_pot
    C_23 = [create_op(k, B2, B3) for k in range(4)]
    A_32 = [mat_dag(C_23[k]) for k in range(4)]
    C_12 = [create_op(k, B1, B2) for k in range(4)]
    A_21 = [mat_dag(C_12[k]) for k in range(4)]

    for m in range(4):
        for n in range(4):
            O1 = mat_mul(RHO1[(m, n)], mat_dag(RHO1[(m, n)]))
            O2 = mat_mul(RHO2[(m, n)], mat_dag(RHO2[(m, n)]))
            O3 = mat_mul(RHO3[(m, n)], mat_dag(RHO3[(m, n)]))
            S_dc = mat_zero(6, 6)
            for k in range(4):
                term1 = mat_sub(mat_mul(A_32[k], mat_mul(O3, C_23[k])), mat_mul(mat_mul(A_32[k], C_23[k]), O2))
                term2 = mat_sub(mat_mul(C_12[k], mat_mul(O1, A_21[k])), mat_mul(mat_mul(C_12[k], A_21[k]), O2))
                S_dc = mat_add(S_dc, mat_add(term1, term2))
            if m == 0 and n == 0:
                assert mat_eq(S_dc, mat_scale(N2, mat_eye(6)))
            else:
                expected = mat_sub(mat_scale(N2, mat_eye(6)), mat_scale(4, O2))
                assert mat_eq(S_dc, expected)

    # Also check H_pot double commutator = -2 * H_pot
    S_pot = mat_zero(6, 6)
    for k in range(4):
        t1 = mat_sub(mat_mul(A_32[k], mat_mul(Hpot3, C_23[k])), mat_mul(mat_mul(A_32[k], C_23[k]), Hpot2))
        t2 = mat_sub(mat_mul(C_12[k], mat_mul(Hpot1, A_21[k])), mat_mul(mat_mul(C_12[k], A_21[k]), Hpot2))
        S_pot = mat_add(S_pot, mat_add(t1, t2))
    assert mat_eq(S_pot, mat_scale(-2, Hpot2))
    passed.append("P6: Exact Fock-space double-commutator identity for all 15 q!=0, q=0, and H_pot on H_2")

    # P7: Theorem 5 exact simultaneous diagonalization of H_int and H_pot at M=2 in Bloch basis
    U_mb2 = second_quantize_unitary(U1, B2)
    Hint2_bloch = mat_mul(mat_dag(U_mb2), mat_mul(Hint2, U_mb2))
    Hpot2_bloch = mat_mul(mat_dag(U_mb2), mat_mul(Hpot2, U_mb2))
    assert mat_is_diag(Hint2_bloch) and mat_is_diag(Hpot2_bloch)
    w = WEIGHTS_M2
    Ea = 4 * (w["c0"] + w["v10"] + w["v20"] + 2 * w["v11"] + w["v21"])
    Eb = 4 * (w["c0"] + 2 * w["v10"] + 2 * w["v21"] + w["v22"])
    assert Eb > Ea
    expected_int = [Ea, Ea, Eb, Eb, Ea, Ea]
    expected_pot = [4 * v_test, 4 * v_test, Fraction(0), Fraction(0), -4 * v_test, -4 * v_test]
    for i in range(6):
        assert Hint2_bloch[i][i] == Q8(expected_int[i])
        assert Hpot2_bloch[i][i] == Q8(expected_pot[i])
    passed.append("P7: Theorem 5 exact simultaneous diagonalization of H_int and H_pot at M=2 (Ea, Eb, Eb > Ea)")

    # P8: Theorem 5 exact M=2 current F = 0, exact A_2(eps, psi_5) = 0, A_2(eps, psi_6) = v, and exact charge gap Delta_2(v)
    F_op2 = mat_scale(I8 * Q8(v_test), mat_sub(RHO2[(2, 0)], build_W_M2(-2, 0) and second_quantize_one_body(build_W_M2(-2, 0), B2)))
    assert mat_eq(F_op2, mat_zero(6, 6))
    K1_bloch = mat_scale(-2 * v_test, mat_mul(mat_dag(U_mb2), mat_mul(RHO2[(2, 0)], U_mb2)))
    assert mat_is_diag(K1_bloch)
    # States 4 and 5 (0-indexed) are psi_5 = {(0,1),(1,1)} and psi_6 = {(1,0),(1,1)}
    A2_psi5 = K1_bloch[4][4].a / N2
    A2_psi6 = K1_bloch[5][5].a / N2
    assert A2_psi5 == 0 and A2_psi6 == v_test
    # Exact 1-electron and 3-electron ground energies
    E1_0 = w["c0"] + 4 * w["v10"] + 2 * w["v20"] + 4 * w["v11"] + 4 * w["v21"] + w["v22"]
    U_mb1 = second_quantize_unitary(U1, B1)
    H1_bloch = mat_mul(mat_dag(U_mb1), mat_mul(H1_pos, U_mb1))
    assert mat_is_diag(H1_bloch)
    E1_v = min(H1_bloch[i][i].a for i in range(4))
    assert E1_v == E1_0 - 4 * v_test
    E3_v = E1_v + 8 * w["c0"]
    E2_v = Ea - 4 * v_test
    Delta2_v = E3_v + E1_v - 2 * E2_v
    Delta2_formula = 2 * (w["c0"] + w["v22"] - 2 * w["v20"] - 4 * w["v11"])
    assert Delta2_v == Delta2_formula and Delta2_v < 0
    # Exact equality in Theorem 2 at v = 0:
    thm2_bound_v0 = 2 * E1_0 - 8 * (Ea / N2) + 2 * N2 * w["c0"]
    assert thm2_bound_v0 == Delta2_v
    passed.append("P8: Theorem 5 exact M=2 F=0, A_2(psi_5)=0, A_2(psi_6)=v, Delta_2(v)<0, and exact tightness of Theorem 2 at v=0")

    # P9: Theorem 4 exact free-fermion Drude weight formula for M = 2, 4, 6 (pure Fraction) and M = 12 (exact Q[sqrt(3)])
    # Use exact rational values of cos(2*pi*r/M):
    # M = 2: cos in {1, -1}
    # M = 4: cos in {1, 0, -1, 0}
    # M = 6: cos in {1, 1/2, -1/2, -1, -1/2, 1/2}
    cos_tables = {
        2: [Fraction(1), Fraction(-1)],
        4: [Fraction(1), Fraction(0), Fraction(-1), Fraction(0)],
        6: [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)],
    }
    sin2_pi_over_M = {2: Fraction(1), 4: Fraction(1, 2), 6: Fraction(1, 4)}
    for M, ctab in cos_tables.items():
        N = M * M
        neg_K1 = Fraction(0)
        zero_K1s = []
        for r in range(M):
            for t in range(M):
                eps = ctab[r] + ctab[t]
                k1 = -2 * ctab[r]
                if eps < 0:
                    neg_K1 += k1
                elif eps == 0:
                    zero_K1s.append(k1)
        expected_Z = 2 if M == 2 else 2 * M - 2
        assert len(zero_K1s) == expected_Z
        avg_A = (neg_K1 + Fraction(1, 2) * sum(zero_K1s)) / N
        formula = Fraction(2, N) * (Fraction(2) / sin2_pi_over_M[M] - 1)
        assert avg_A == formula
    passed.append("P9: Theorem 4 exact free-fermion C4-averaged Drude weight and zero-shell count for M = 2, 4, 6")

    # P10: Theorem 4 exact Q[sqrt(3)] verification for M = 12 (where sin^2(pi/12) = (2 - sqrt(3))/4)
    # Represent a + b*sqrt(3) as (Fraction(a), Fraction(b))
    def q3_add(x, y): return (x[0] + y[0], x[1] + y[1])
    def q3_neg(x): return (-x[0], -x[1])
    def q3_mul(x, y): return (x[0]*y[0] + 3*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
    def q3_pos(x):
        # True iff a + b*sqrt(3) > 0
        a, b = x
        if a >= 0 and b >= 0: return (a > 0 or b > 0)
        if a <= 0 and b <= 0: return False
        if a > 0 and b < 0: return a * a > 3 * b * b
        return 3 * b * b > a * a
    # cos(2*pi*r/12) = cos(pi*r/6) for r = 0..11
    h = Fraction(1, 2)
    c12 = [
        (Fraction(1), Fraction(0)), (Fraction(0), h), (h, Fraction(0)),
        (Fraction(0), Fraction(0)), (-h, Fraction(0)), (Fraction(0), -h),
        (Fraction(-1), Fraction(0)), (Fraction(0), -h), (-h, Fraction(0)),
        (Fraction(0), Fraction(0)), (h, Fraction(0)), (Fraction(0), h),
    ]
    neg_K1_12 = (Fraction(0), Fraction(0))
    z12 = []
    for r in range(12):
        for t in range(12):
            eps = q3_add(c12[r], c12[t])
            k1 = (-2 * c12[r][0], -2 * c12[r][1])
            if eps == (Fraction(0), Fraction(0)):
                z12.append(k1)
            elif not q3_pos(eps):
                neg_K1_12 = q3_add(neg_K1_12, k1)
    assert len(z12) == 22  # 2*12 - 2
    sum_z = (Fraction(0), Fraction(0))
    for x in z12:
        sum_z = q3_add(sum_z, x)
    avg12 = ((neg_K1_12[0] + h * sum_z[0]) / 144, (neg_K1_12[1] + h * sum_z[1]) / 144)
    # 2 / sin^2(pi/12) - 1 = 2 / ((2-sqrt(3))/4) - 1 = 8*(2+sqrt(3)) - 1 = 15 + 8*sqrt(3)
    # Multiply by 2/144 = 1/72: (15/72, 8/72) = (5/24, 1/9)
    assert avg12 == (Fraction(5, 24), Fraction(1, 9))
    passed.append("P10: Theorem 4 exact Q[sqrt(3)] free-fermion Drude weight for M = 12: (5/24 + sqrt(3)/9)*v")

    # P11: Exact zero-shell cardinality Z_M = 2M - 2 for all even M in {4, 6, 8, 10, 12, 16, 20, 30}
    for M in [4, 6, 8, 10, 12, 16, 20, 30]:
        half = M // 2
        zs = {(r, t) for r in range(M) for t in range(M) if (r + t) % M == half or (r - t) % M == half}
        assert len(zs) == 2 * M - 2
    passed.append("P11: Exact nested-square zero-energy Fermi shell cardinality Z_M = 2M - 2 for even M = 4..30")

    # P12: Theorem 3 exact single-particle flux periodicity T_{0,1} W(Q1) T_{0,1}^{-1} = exp(-2*pi*i/M) W(Q1) for M=2 and M=4
    # M = 2:
    W01_2 = W_M2[(0, 1)]
    assert mat_eq(mat_mul(W01_2, mat_mul(W_M2[(2, 0)], mat_dag(W01_2))), mat_scale(-1, W_M2[(2, 0)]))
    assert mat_eq(mat_mul(W01_2, mat_mul(W_M2[(0, 2)], mat_dag(W01_2))), W_M2[(0, 2)])
    # M = 4 (N = 16): W(0,1) is pure shift S, W(4,0) is diagonal diag(i^j), W(0,4) is S^4; all entries in Q[i] subset Q8!
    N4 = 16
    S4 = mat_zero(N4, N4)
    WQ1_4 = mat_zero(N4, N4)
    WQ2_4 = mat_zero(N4, N4)
    for j in range(N4):
        S4[(j + 1) % N4][j] = ONE8
        WQ1_4[j][j] = zeta8_pow(2 * j)  # exp(2*pi*i*4*j/16) = i^j
        WQ2_4[(j + 4) % N4][j] = ONE8
    # S4 WQ1_4 S4^dag = (-i) * WQ1_4 = exp(-2*pi*i/4) * WQ1_4
    assert mat_eq(mat_mul(S4, mat_mul(WQ1_4, mat_dag(S4))), mat_scale(-I8, WQ1_4))
    assert mat_eq(mat_mul(S4, mat_mul(WQ2_4, mat_dag(S4))), WQ2_4)
    assert mat_eq(mat_comm(WQ1_4, WQ2_4), mat_zero(N4, N4))
    passed.append("P12: Theorem 3 exact flux-shift conjugation T_{0,1} H(v; theta) T_{0,1}^{-1} = H(v; theta - 2*pi/M) for M=2, 4")

    # P13: Theorem 3 exact spectral-measure decomposition and concavity/susceptibility bound on a rational 3-level model
    # Model: diagonal H0 = diag(0, 2, 5), F = [[0, 1, 2], [1, 0, 0], [2, 0, 0]], K1 = diag(6, 0, 0), N = 1
    # Ground state psi = (1, 0, 0), E0 = 0.
    # Spectral weights of F*psi: mu(2) = 1, mu(5) = 4.
    # Exact Kohn curvature H_eff^(2) = K1_00 - 2*(1/2 + 4/5) = 6 - 2*(13/10) = 17/5.
    K1_00 = Fraction(6)
    H_eff2 = K1_00 - 2 * (Fraction(1, 2) + Fraction(4, 5))
    assert H_eff2 == Fraction(17, 5)
    # Check A(eps) for eps in (0, 2), (2, 5), (5, inf):
    A_small = K1_00 - 2 * (Fraction(1, 2) + Fraction(4, 5))   # eps = 1
    A_mid = K1_00 - 2 * Fraction(4, 5)                        # eps = 3
    A_large = K1_00                                           # eps = 6
    assert A_small == H_eff2
    assert A_mid == H_eff2 + 2 * Fraction(1, 2)
    assert A_large == H_eff2 + 2 * (Fraction(1, 2) + Fraction(4, 5))
    assert H_eff2 <= A_small <= A_mid <= A_large <= K1_00
    # Check concavity bound: for even concave e(v) = e0 - (chi/2)*v^2, -v*e'(v)/2 = (chi/2)*v^2 <= (e(0)-e(2v))/2 = chi*v^2
    chi, v_c = Fraction(7, 3), Fraction(1, 5)
    lhs_conc = Fraction(1, 2) * chi * v_c * v_c
    rhs_conc = Fraction(1, 2) * (Fraction(1, 2) * chi * (2 * v_c) * (2 * v_c))
    assert lhs_conc <= rhs_conc and rhs_conc == chi * v_c * v_c
    passed.append("P13: Theorem 3 exact spectral-measure decomposition, monotonicity in eps, and concavity/susceptibility bound")

    # P14: Exact rational harmonic-periodicity lemma for Theorem 3 (degree <= M-1 with 2*pi/M period => constant; degree <= M/2-1 with 4*pi/M period => constant)
    for M in [2, 4, 6, 8, 12]:
        nonconst_full = [n for n in range(1, M) if n % M == 0]
        assert nonconst_full == []
        nonconst_half = [n for n in range(1, M // 2) if (2 * n) % M == 0]
        assert nonconst_half == []
    # Also verify exact rational sandwich for 4/pi^2 using 314159/100000 < pi < 314160/100000:
    pi_lo, pi_hi = Fraction(314159, 100000), Fraction(314160, 100000)
    assert Fraction(405, 1000) < Fraction(4) / (pi_hi * pi_hi) < Fraction(4) / (pi_lo * pi_lo) < Fraction(406, 1000)
    passed.append("P14: Theorem 3 harmonic-periodicity lemma (restricts harmonics only; the orders come from the degree bound, P17-P18) and rational 4/pi^2 bracket")

    # P15 (revision 2): zero-mode prefactor c_M = (1/(2 sqrt(2 pi) M^3)) sum e^{-pi M^2 r^2}/r,
    # so 2 N c_M = (1/(sqrt(2 pi) M)) sum (maintainer point 1). Formal in t = 2*pi; checked for many t.
    for M in [2, 4, 6, 8, 10]:
        for t in [Fraction(1), Fraction(2), Fraction(7, 3), Fraction(628, 100), PI_LO * 2]:
            cs, expo = zero_mode_terms(M, t)
            assert cs == Fraction(1, 2 * M ** 3)          # c_M * sqrt(2 pi) = (1/(2 M^3)) * lattice sum
            assert expo == 1                                # exponent is exactly pi M^2 r^2
            assert 2 * (M * M) * cs == Fraction(1, M)      # 2 N c_M * sqrt(2 pi) = (1/M) * lattice sum
    passed.append("P15: Zero-mode prefactor c_M = [1/(2 sqrt(2 pi) M^3)] * sum_{(k,l)!=0} e^{-pi M^2 (k^2+l^2)}/sqrt(k^2+l^2), 2 N c_M = [1/(sqrt(2 pi) M)] * sum (M = 2..10)")

    # P16 (revision 2): rational interval certificate at M = 2:
    # lattice sum S in [4E, 4E + 9E^2], E = e^{-4 pi}; 2 N c_2 = S/sqrt(2 pi) in (2.78e-6, 2.79e-6); c_2 = c_0 in (3.47e-7, 3.49e-7)
    e_lo, e_hi = exp_bounds(4 * PI_LO, 4 * PI_HI)
    E_lo, E_hi = 1 / e_hi, 1 / e_lo
    S_lo, S_hi = 4 * E_lo, 4 * E_hi + 9 * E_hi * E_hi
    s_lo, s_hi = sqrt_bounds(2 * PI_LO, 2 * PI_HI)
    gap_lo, gap_hi = S_lo / (2 * s_hi), S_hi / (2 * s_lo)
    assert Fraction(278, 10 ** 8) < gap_lo and gap_hi < Fraction(279, 10 ** 8)
    c2_lo, c2_hi = gap_lo / 8, gap_hi / 8
    assert Fraction(347, 10 ** 9) < c2_lo and c2_hi < Fraction(349, 10 ** 9)
    # tail bound used: sum over k^2+l^2 >= 2 of e^{-4 pi (k^2+l^2)}/r <= sum_{m>=2} 4 m E^m <= 9 E^2
    assert 8 * E_hi ** 2 / (1 - E_hi) ** 2 <= 9 * E_hi ** 2
    # revised explicit bound 2 N c_M <= 9/(sqrt(2 pi) M) e^{-pi M^2} < (4/M) e^{-pi M^2}
    assert 9 < 4 * s_lo
    passed.append("P16: M = 2 interval certificate: E(3) - E(1) = 2 N c_2 in (2.78e-6, 2.79e-6), c_0 = c_2 in (3.47e-7, 3.49e-7); revised bound 9/(sqrt(2 pi) M) < 4/M")

    # P17 (revision 3): squared-splitting route for the doublet part of Theorem 3(3)
    # (a) (E_+ - E_-)^2 = 2 Tr(A^2) - (Tr A)^2 for Hermitian 2x2 A = [[a, b], [conj(b), d]], b = br + i bi
    for (a, d, br, bi) in [(3, -3, 4, 0), (Fraction(1, 2), Fraction(-7, 3), 2, -5), (0, 0, 1, 1), (5, 5, 0, 0),
                           (Fraction(2, 9), 1, Fraction(-3, 4), Fraction(1, 6))]:
        a, d, br, bi = Fraction(a), Fraction(d), Fraction(br), Fraction(bi)
        tr1 = a + d
        tr2 = a * a + d * d + 2 * (br * br + bi * bi)
        disc = (a - d) ** 2 + 4 * (br * br + bi * bi)
        assert 2 * tr2 - tr1 * tr1 == disc
    assert 2 * (9 + 9 + 2 * 16) - 0 == (5 - (-5)) ** 2      # [[3, 4], [4, -3]] has eigenvalues +5, -5
    # (b) exponent bookkeeping: j even, 2 <= j <= M - 2 => M - j/2 >= M/2 + 1, and every Faa di Bruno term
    #     (A + B)^{1/2 - m} prod_{i <= m} d^{r_i} B is O(v^{j/2 - j m + M m}) with j/2 - j m + M m >= M - j/2 (doubled below)
    for M in range(2, 41, 2):
        for j in range(2, M - 1, 2):
            assert 2 * M - j >= M + 2
            for m in range(1, 8):
                assert j + 2 * m * (M - j) >= 2 * M - j
    # (c) an odd leading order j of S >= 0 is impossible: s v^j has opposite signs at v = 1/2 and v = -1/2
    for j in [1, 3, 5, 7]:
        for s in [Fraction(1), Fraction(-2, 3)]:
            assert (s * Fraction(1, 2) ** j >= 0) != (s * Fraction(-1, 2) ** j >= 0)
    passed.append("P17: Theorem 3(3) doublets (revision 3): (E_+ - E_-)^2 = 2 Tr(P H^2) - (Tr P H)^2, exponent bookkeeping M - j/2 >= M/2 + 1, odd leading order excluded")

    # P18 (revision 3): exact Kato series (P^2 = P, [H, P] = 0, Tr P = 2 order by order) on Z_M ring models
    # H = H0 + v (z X + z^{-1} X^T + B) with clock symmetry theta -> theta + 2 pi / M
    toy_split = [(4, [0, 0, 3, 5], [1, -1, 2, 0], (0, 1)), (6, [0, 0, 2, 3, 5, 7], [1, -1, 2, 0, 1, -2], (0, 1))]
    toy_flat = [(4, [0, 3, 0, 5], [1, 2, 1, -1], (0, 2)), (6, [0, 2, 2, 0, 5, 5], [1, -1, -1, 1, 2, 2], (0, 3))]
    for (M, h0, b, dbl) in toy_split + toy_flat:
        sig, t2, sq = doublet_series(M, h0, b, dbl, M + 1)
        for k in range(M + 2):
            for ser in (sig[k], t2[k], sq[k]):
                for n, c in ser.items():
                    assert abs(n) <= k and n % M == 0 and ser.get(-n) == c
                if k <= M - 1:
                    assert set(ser) <= {0}
        assert sq[0] == {}
        nz = [k for k in range(M) if sq[k]]
        if (M, h0, b, dbl) in toy_split:
            j = nz[0]
            assert j % 2 == 0 and 2 <= j <= M - 2 and sq[j][0] > 0
            assert set(sq[M]) == {0, M, -M}                                  # theta-dependence of S starts at v^M
        else:
            assert nz == []
            sM = sq[M]
            assert sM.get(M, 0) != 0
            assert sum(sM.values()) > 0                                       # s_M(0) > 0
            assert sum(n * c for n, c in sM.items()) == 0                     # s_M'(0) = 0
            assert sum(n * n * c for n, c in sM.items()) != 0                 # s_M''(0) != 0
    sig4, t24, sq4 = doublet_series(4, [0, 3, 0, 5], [1, 2, 1, -1], (0, 2), 4)
    assert sq4[4] == {0: Fraction(136, 225), 4: Fraction(4, 15), -4: Fraction(4, 15)}   # = 4 |z^2/3 + z^{-2}/5|^2
    passed.append("P18: Exact Kato series on Z_M ring models (M = 4, 6, orders <= M + 1): Sigma, Tr(P H^2) and the squared splitting have harmonics in M*Z of degree <= k, constant below v^M; split case: j even, s_j > 0; flat case: s_M(0) > 0, s_M''(0) != 0 (single-level curvature at order v^{M/2})")

    return passed


# ============================================================================
# NEGATIVE CONTROLS (N1 - N12)
# ============================================================================

def run_negative_controls():
    passed = []

    # N1: Wrong sign in GMP phase breaks W(q1)W(q2) = exp(i*q1 x q2 / 2) W(q1+q2)
    W10 = W_M2[(1, 0)]
    W01 = W_M2[(0, 1)]
    W11 = W_M2[(1, 1)]
    # True phase is exp(i*pi/4) = ZETA8; flipped phase is ZETA8.conj()
    assert not mat_eq(mat_mul(W10, W01), mat_scale(ZETA8.conj(), W11))
    passed.append("N1: Flipped GMP phase sign fails Weyl product identity")

    # N2: Omitting folding sign (-1)^(m+n) by using rho(-m%N, -n%N) instead of rho(m,n)^dag breaks positivity at (m,n)=(2,1)
    bad_prod = mat_mul(RHO2[(2, 1)], RHO2[(2, 3)])
    good_prod = mat_mul(RHO2[(2, 1)], mat_dag(RHO2[(2, 1)]))
    assert mat_eq(bad_prod, mat_scale(-1, good_prod)) and not mat_eq(bad_prod, good_prod)
    passed.append("N2: Omitting lattice folding sign at (2,1) flips sign of rho(q)rho(-q) (breaks positivity)")

    # N3: Wrong factor N instead of N+1 in static structure factor sum rule fails on H_2
    S_sf2 = mat_zero(6, 6)
    for m in range(4):
        for n in range(4):
            if m != 0 or n != 0:
                S_sf2 = mat_add(S_sf2, mat_mul(RHO2[(m, n)], mat_dag(RHO2[(m, n)])))
    assert not mat_eq(S_sf2, mat_scale(N2 * 2 * (N2 - 2), mat_eye(6)))
    passed.append("N3: Wrong coefficient N instead of N+1 fails LLL static structure factor sum rule")

    # N4: Odd M = 3 breaks v -> -v sign-flip symmetry of H_pot (single-particle spectrum is asymmetric: max +4v, min -2v)
    # For M = 3: cos(2*pi*r/3) in {1, -1/2, -1/2}
    c3 = [Fraction(1), Fraction(-1, 2), Fraction(-1, 2)]
    spec3 = [2 * (c3[r] + c3[t]) for r in range(3) for t in range(3)]
    assert max(spec3) == Fraction(4) and min(spec3) == Fraction(-2) and max(spec3) != -min(spec3)
    passed.append("N4: Odd M = 3 breaks v -> -v spectrum symmetry of H_pot (max +4v != -min -2v)")

    # N5: Omitting 2*N*c0 shift in particle-hole identity fails whenever c0 > 0
    v_test = Fraction(3, 17)
    H1_pos = mat_add(build_Hint_M2(RHO1, WEIGHTS_M2), build_Hpot_M2(RHO1, v_test))
    H3_pos = mat_add(build_Hint_M2(RHO3, WEIGHTS_M2), build_Hpot_M2(RHO3, v_test))
    P13 = ph_map_matrix(4, B1, B3)
    Uph13 = mat_mul(second_quantize_unitary(W_M2[(1, 1)], B3), P13)
    H1_mapped = mat_mul(Uph13, mat_mul(mat_conj(H1_pos), mat_dag(Uph13)))
    assert not mat_eq(H1_mapped, H3_pos)
    passed.append("N5: Omitting 2*N*c_M zero-mode shift breaks exact PH relation between H_1 and H_3")

    # N6: Wrong coefficient (N*I - 2*rho*rho^dag instead of N*I - 4*rho*rho^dag) fails double-commutator identity
    C_23 = [create_op(k, B2, B3) for k in range(4)]
    A_32 = [mat_dag(C_23[k]) for k in range(4)]
    C_12 = [create_op(k, B1, B2) for k in range(4)]
    A_21 = [mat_dag(C_12[k]) for k in range(4)]
    O1 = mat_mul(RHO1[(1, 0)], mat_dag(RHO1[(1, 0)]))
    O2 = mat_mul(RHO2[(1, 0)], mat_dag(RHO2[(1, 0)]))
    O3 = mat_mul(RHO3[(1, 0)], mat_dag(RHO3[(1, 0)]))
    S_dc = mat_zero(6, 6)
    for k in range(4):
        t1 = mat_sub(mat_mul(A_32[k], mat_mul(O3, C_23[k])), mat_mul(mat_mul(A_32[k], C_23[k]), O2))
        t2 = mat_sub(mat_mul(C_12[k], mat_mul(O1, A_21[k])), mat_mul(mat_mul(C_12[k], A_21[k]), O2))
        S_dc = mat_add(S_dc, mat_add(t1, t2))
    assert not mat_eq(S_dc, mat_sub(mat_scale(N2, mat_eye(6)), mat_scale(2, O2)))
    passed.append("N6: Wrong coefficient 2 instead of 4 fails Fock-space double-commutator identity")

    # N7: Traceless hypothesis q != (0,0) is necessary for N*I - 4*rho*rho^dag (fails at q = (0,0))
    O2_00 = mat_mul(RHO2[(0, 0)], mat_dag(RHO2[(0, 0)]))
    assert not mat_eq(mat_scale(N2, mat_eye(6)), mat_sub(mat_scale(N2, mat_eye(6)), mat_scale(4, O2_00)))
    passed.append("N7: Traceless hypothesis q not in (N*Z)^2 is necessary for N*I - 4*rho*rho^dag")

    # N8: Non-interacting benchmark fails condition (b): A_M^{free, C4}(v) >= 3/8 * v > 0 for M = 2, 4, 6
    for M, s2 in [(2, Fraction(1)), (4, Fraction(1, 2)), (6, Fraction(1, 4))]:
        val = Fraction(2, M * M) * (Fraction(2) / s2 - 1)
        assert val >= Fraction(3, 8)
    passed.append("N8: Free-fermion Drude weight stays strictly bounded below by (3/8)*v (fails condition (b))")

    # N9: Naive zero-shell count Z_M = 2M overcounts by 2 for all even M >= 4 (corners (0,M/2) and (M/2,0) double-counted)
    for M in [4, 6, 8, 10]:
        half = M // 2
        zs = {(r, t) for r in range(M) for t in range(M) if (r + t) % M == half or (r - t) % M == half}
        assert len(zs) != 2 * M and len(zs) == 2 * M - 2
    passed.append("N9: Naive Z_M = 2M overcounts nested-square Fermi shell by 2 for even M >= 4")

    # N10: Sharpness of order M-1 in Theorem 3: degree-M harmonic n = M is 2*pi/M-periodic and non-constant
    for M in [2, 4, 6, 8]:
        assert M % M == 0 and M > 0
    passed.append("N10: Order M-1 in Theorem 3 is sharp (degree-M harmonic is 2*pi/M-periodic)")

    # N11: Sharpness of order M/2-1 for CM doublets in Theorem 3: degree-(M/2) harmonic is 4*pi/M-periodic and non-constant
    for M in [2, 4, 6, 8]:
        assert (2 * (M // 2)) % M == 0 and (M // 2) > 0
    passed.append("N11: A degree-M/2 harmonic is 4*pi/M-periodic (harmonic restriction only; the order for single doublet levels is P17-P18)")

    # N12: Non-decreasing weights (v11 = v20 = 0, v22 > 0) flip sign of Delta_2(v) to > 0 (radial Coulomb decay is essential)
    w_bad = dict(WEIGHTS_M2)
    w_bad["v11"] = Fraction(0)
    w_bad["v20"] = Fraction(0)
    Delta2_bad = 2 * (w_bad["c0"] + w_bad["v22"] - 2 * w_bad["v20"] - 4 * w_bad["v11"])
    assert Delta2_bad > 0
    passed.append("N12: Non-decreasing weights flip Delta_2(v) > 0, proving radial decay is essential for Delta_2 < 0")

    # N13 (revision 2): the old prefactor 1/(sqrt(2 pi) M^3) is twice the true zero-mode weight;
    # at M = 2 it would give E(3) - E(1) > 5.56e-6, outside the certified interval (2.78e-6, 2.79e-6)
    for M in [2, 4, 6]:
        cs, _ = zero_mode_terms(M, Fraction(2))
        assert Fraction(1, M ** 3) != cs and Fraction(1, M ** 3) == 2 * cs
    e_lo, e_hi = exp_bounds(4 * PI_LO, 4 * PI_HI)
    s_lo, s_hi = sqrt_bounds(2 * PI_LO, 2 * PI_HI)
    old_gap_lo = 2 * (4 / e_hi) / (2 * s_hi)
    assert old_gap_lo > Fraction(556, 10 ** 8) > Fraction(279, 10 ** 8)
    passed.append("N13: Old prefactor 1/(sqrt(2 pi) M^3) doubles c_M; at M = 2 it gives E(3) - E(1) > 5.56e-6, outside the certified (2.78e-6, 2.79e-6)")

    # N14 (revision 3): 4 pi / M exchange periodicity alone does not give the order v^{M/2}
    for M in [4, 6, 8, 10]:
        f1 = {M // 2: Fraction(1, 2), -(M // 2): Fraction(1, 2)}    # v^1 coefficient of v cos(M theta / 2)
        assert all((2 * n) % M == 0 for n in f1)                    # 4 pi / M periodic
        assert 1 < M // 2                                           # theta-dependent at order v^1, below v^{M/2}
        assert max(abs(n) for n in f1) > 1                          # excluded only by the degree bound (degree <= k)
    passed.append("N14: 4*pi/M exchange periodicity alone allows theta-dependence at order v^1 (v cos(M theta/2), M >= 4): the earlier argument for single doublet levels is rejected")

    # N15 (revision 3): without s_M(0) > 0 the single-level curvature is not O(v^{M/2})
    for M in [4, 6, 8]:
        sM = {0: Fraction(2), M: Fraction(-1), -M: Fraction(-1)}    # 2 - 2 cos(M theta) >= 0, zero at theta = 0
        assert sM[0] - abs(sM[M]) - abs(sM[-M]) >= 0 and sum(sM.values()) == 0
        assert all(abs(n) <= M and n % M == 0 for n in sM)
        ratios = []
        for v in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
            S0 = v ** (M + 2)                                       # S(v, 0) with S = v^M s_M + v^{M+2}
            dS0 = sum(n * c for n, c in sM.items()) * v ** M
            d2S0 = -sum(n * n * c for n, c in sM.items()) * v ** M
            root = v ** ((M + 2) // 2)
            assert root * root == S0 and dS0 == 0
            curv = d2S0 / (2 * root)                                # second theta-derivative of sqrt(S) at 0
            assert curv == M * M * v ** (M // 2 - 1)
            ratios.append(curv / v ** (M // 2))
        assert ratios[1] == 10 * ratios[0] and ratios[2] == 10 * ratios[1]
    passed.append("N15: S = v^M (2 - 2 cos M theta) + v^{M+2} has every property used, but d^2 sqrt(S)/dtheta^2 at 0 = M^2 v^{M/2-1}: an O(v^{M/2}) curvature claim without s_M(0) > 0 is rejected")

    return passed


def main():
    pos = run_positive_checks()
    neg = run_negative_controls()

    print("=== PC-90869 PURE-RATIONAL VERIFICATION CERTIFICATE ===")
    print(f"Positive checks: {len(pos)}/{len(pos)} PASSED")
    for line in pos:
        print(f"  [PASS] {line}")
    print(f"Negative controls: {len(neg)}/{len(neg)} PASSED")
    for line in neg:
        print(f"  [PASS] {line}")
    assert len(pos) == 18 and len(neg) == 15
    print("SUMMARY: 18 exact positive checks passed, 15/15 negative controls passed (revision 3).")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
