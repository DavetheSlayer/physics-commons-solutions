"""Exact pure-Python stdlib verifier for Physics Commons PC-91231.

Verifies all proved theorems and exact algebraic/rational certificates:
  - Theorem 1: Sharp second-call antisymmetric differential response bound
    a_2 >= 2/3, attained by a circuit whose first call prepares an entangled
    state independently of the data.
  - Theorem 2: Exact sequential qutrit transposition optima F*_{1,3} = 2/9
    and F*_{2,3} = 11/27 (exact Q(sqrt(2)) dual), plus exact algebraic dual
    upper bound F*_{3,3} < 628/1000 < 1 over Q(sqrt(2), sqrt(3), sqrt(5)).
  - Theorem 3: Known parallel transposition spectral formula (attributed in proof.md)
    F*_par(n, 3) = (1/9) lambda_max(M_n^T M_n), exact characteristic polynomial
    and Perron-Frobenius dual certifying F*_par(6, 3) = (4 + sqrt(3))/9 < 64/100 < 1,
    and strict impossibility F*_par(n, 3) < 1 for all finite n >= 1.
  - Adversarial negative controls and AST self-audit (zero floats).
"""

import ast
import collections
import fractions
import itertools
import pathlib
import sys

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (fail-closed)\n")
    sys.exit(2)

def isqrt(n):
    # Exact integer square root by Newton iteration.
    if n < 0:
        raise ValueError("isqrt of a negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


F = fractions.Fraction
ZERO = F(0)
ONE = F(1)

PASS_COUNT = 0


def check(cond, label):
    global PASS_COUNT
    if not cond:
        raise RuntimeError("VERIFICATION FAILED: " + label)
    PASS_COUNT += 1
    print("[PASS] " + label)


# ---------------------------------------------------------------------------
# Exact algebraic number field K = Q(sqrt(2), sqrt(3), sqrt(5))
# Basis indexed by bitmask m in 0..7:
#   bit 0 -> sqrt(2), bit 1 -> sqrt(3), bit 2 -> sqrt(5)
#   m=0: 1, m=1: sqrt(2), m=2: sqrt(3), m=3: sqrt(6),
#   m=4: sqrt(5), m=5: sqrt(10), m=6: sqrt(15), m=7: sqrt(30)
# ---------------------------------------------------------------------------

BASIS_RAD = (1, 2, 3, 6, 5, 10, 15, 30)
MUL_TABLE = []
for _i in range(8):
    _row = []
    for _j in range(8):
        _m = _i ^ _j
        _common = _i & _j
        _scale = 1
        if _common & 1:
            _scale *= 2
        if _common & 2:
            _scale *= 3
        if _common & 4:
            _scale *= 5
        _row.append((_m, F(_scale)))
    MUL_TABLE.append(tuple(_row))
MUL_TABLE = tuple(MUL_TABLE)

# Exact certified rational enclosures [lo, hi] for sqrt(r), r in BASIS_RAD,
# proved by integer squaring: lo^2 <= r <= hi^2 with denominator 10^24.
SQRT_DEN = 10 ** 24
SQRT_BOUNDS = []
for _r in BASIS_RAD:
    if _r == 1:
        SQRT_BOUNDS.append((ONE, ONE))
    else:
        _p = isqrt(_r * SQRT_DEN * SQRT_DEN)
        if not (_p * _p < _r * SQRT_DEN * SQRT_DEN < (_p + 1) * (_p + 1)):
            raise RuntimeError("Exact isqrt enclosure failed")
        SQRT_BOUNDS.append((F(_p, SQRT_DEN), F(_p + 1, SQRT_DEN)))
SQRT_BOUNDS = tuple(SQRT_BOUNDS)


class KNum:
    __slots__ = ("c",)

    def __init__(self, coeffs):
        self.c = tuple(coeffs)

    @staticmethod
    def rat(val):
        return KNum((F(val), ZERO, ZERO, ZERO, ZERO, ZERO, ZERO, ZERO))

    @staticmethod
    def sqrt_term(mask, coeff):
        arr = [ZERO] * 8
        arr[mask] = F(coeff)
        return KNum(arr)

    def is_zero(self):
        return all(x == ZERO for x in self.c)

    def __neg__(self):
        return KNum(tuple(-x for x in self.c))

    def __add__(self, other):
        return KNum(tuple(self.c[i] + other.c[i] for i in range(8)))

    def __sub__(self, other):
        return KNum(tuple(self.c[i] - other.c[i] for i in range(8)))

    def __mul__(self, other):
        out = [ZERO] * 8
        sc = self.c
        oc = other.c
        for i in range(8):
            a = sc[i]
            if a == ZERO:
                continue
            row = MUL_TABLE[i]
            for j in range(8):
                b = oc[j]
                if b == ZERO:
                    continue
                m, scale = row[j]
                out[m] += a * b * scale
        return KNum(out)

    def conj_bit(self, bit):
        return KNum(tuple(-self.c[i] if (i & bit) else self.c[i] for i in range(8)))

    def inv(self):
        if self.is_zero():
            raise ZeroDivisionError("Division by zero in KNum")
        # Rationalize sqrt(5), then sqrt(3), then sqrt(2)
        c4 = self.conj_bit(4)
        p4 = self * c4
        c2 = p4.conj_bit(2)
        p2 = p4 * c2
        c1 = p2.conj_bit(1)
        denom = p2 * c1
        # denom must be rational (only index 0 nonzero)
        if any(denom.c[i] != ZERO for i in range(1, 8)) or denom.c[0] == ZERO:
            raise RuntimeError("KNum norm not rational")
        num = c4 * c2 * c1
        inv_d = ONE / denom.c[0]
        return KNum(tuple(x * inv_d for x in num.c))

    def __truediv__(self, other):
        return self * other.inv()

    def __eq__(self, other):
        return self.c == other.c

    def enclosure(self):
        lo = ZERO
        hi = ZERO
        for i in range(8):
            a = self.c[i]
            if a == ZERO:
                continue
            blo, bhi = SQRT_BOUNDS[i]
            if a > ZERO:
                lo += a * blo
                hi += a * bhi
            else:
                lo += a * bhi
                hi += a * blo
        return (lo, hi)

    def sign(self):
        if self.is_zero():
            return 0
        lo, hi = self.enclosure()
        if lo > ZERO:
            return 1
        if hi < ZERO:
            return -1
        raise RuntimeError("Ambiguous KNum sign enclosure")


K0 = KNum.rat(0)
K1 = KNum.rat(1)


def k_is_psd(mat):
    """Exact LDL^T PSD test for a symmetric matrix over K = Q(sqrt(2), sqrt(3), sqrt(5)).

    Returns (is_psd, is_strictly_pd, num_pos, num_zero).
    """
    n = len(mat)
    # Check symmetry
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i][j] != mat[j][i]:
                return (False, False, 0, 0)
    # Copy working matrix for symmetric Gaussian elimination (LDL^T)
    A = [[mat[i][j] for j in range(n)] for i in range(n)]
    pos = 0
    zeros = 0
    for k in range(n):
        piv = A[k][k]
        s = piv.sign()
        if s < 0:
            return (False, False, pos, zeros)
        if s == 0:
            # For PSD, entire remaining row/col k must be zero
            for j in range(k + 1, n):
                if not A[k][j].is_zero():
                    return (False, False, pos, zeros)
            zeros += 1
            continue
        pos += 1
        inv_piv = piv.inv()
        for i in range(k + 1, n):
            aki = A[i][k]
            if aki.is_zero():
                continue
            factor = aki * inv_piv
            for j in range(i, n):
                akj = A[k][j]
                if not akj.is_zero():
                    val = A[i][j] - factor * akj
                    A[i][j] = val
                    A[j][i] = val
    return (True, zeros == 0, pos, zeros)


# ---------------------------------------------------------------------------
# Theorem 1: Sharp Second-Call Antisymmetric Differential Response Bound
# ---------------------------------------------------------------------------

def verify_theorem_1():
    print("\n--- Theorem 1: Sharp Second-Call Antisymmetric Response Bound ---")
    d = 3
    # Exact 2nd-order Weingarten matrix on U(3): [[1, -1/3], [-1/3, 1]] / 8
    Wg2 = ((F(1, 8), F(-1, 24)), (F(-1, 24), F(1, 8)))

    # 9x9 operators on (P, O1) and (I1, I2)
    def mat_mul(A, B):
        n = len(A)
        return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def mat_tr(A):
        return sum(A[i][i] for i in range(len(A)))

    def mat_tr_prod(A, B):
        n = len(A)
        return sum(A[i][j] * B[j][i] for i in range(n) for j in range(n))

    I9 = [[ONE if i == j else ZERO for j in range(9)] for i in range(9)]
    SWAP9 = [[ONE if (i // 3 == j % 3 and i % 3 == j // 3) else ZERO for j in range(9)] for i in range(9)]
    # E2_sym (dim 6) and E2_anti (dim 3) on (I1, I2)
    E2_sym = [[F(1, 2) * (I9[i][j] + SWAP9[i][j]) for j in range(9)] for i in range(9)]
    E2_anti = [[F(1, 2) * (I9[i][j] - SWAP9[i][j]) for j in range(9)] for i in range(9)]
    # F2_0 = (1/3) |Phi+><Phi+| (dim 1) and F2_adj = I - F2_0 (dim 8) on (P, O1)
    F2_0 = [[F(1, 3) if (i // 3 == i % 3 and j // 3 == j % 3) else ZERO for j in range(9)] for i in range(9)]
    F2_adj = [[I9[i][j] - F2_0[i][j] for j in range(9)] for i in range(9)]

    check(mat_tr(E2_sym) == F(6) and mat_tr(E2_anti) == F(3), "T1: S_2 projector dims (6, 3)")
    check(mat_tr(F2_0) == F(1) and mat_tr(F2_adj) == F(8), "T1: A^3_{1,1} projector dims (1, 8)")
    check(mat_mul(F2_0, F2_0) == F2_0 and mat_mul(E2_sym, E2_sym) == E2_sym, "T1: Projector idempotence")

    # Build M2_PO[s] and M2_I[t] for s, t in S_2 = [(0,1), (1,0)]
    perms2 = ((0, 1), (1, 0))
    pairs = [(a, b) for a in range(3) for b in range(3)]
    M2_PO = []
    M2_I = []
    for s in perms2:
        M = [[ZERO] * 9 for _ in range(9)]
        for C_t in pairs:
            p, o1p = C_t
            i2, o1 = C_t[s[0]], C_t[s[1]]
            M[p * 3 + o1][i2 * 3 + o1p] += ONE
        M2_PO.append(M)
    for t in perms2:
        M = [[ZERO] * 9 for _ in range(9)]
        for D_t in pairs:
            i2p, i1p = D_t
            i2, i1 = D_t[t[0]], D_t[t[1]]
            M[i1 * 3 + i2][i1p * 3 + i2p] += ONE
        M2_I.append(M)

    def mat_T(A):
        n = len(A)
        return [[A[j][i] for j in range(n)] for i in range(n)]

    F2_list = [("0", F(1), F2_0), ("adj", F(8), F2_adj)]
    E2_list = [("sym", F(6), E2_sym), ("anti", F(3), E2_anti)]
    coeffs = {}
    for l2, dl2, F2 in F2_list:
        for m2, dm2, E2 in E2_list:
            val = ZERO
            for si in range(2):
                for ti in range(2):
                    val += Wg2[si][ti] * (mat_tr_prod(F2, mat_T(M2_PO[si])) / dl2) * (mat_tr_prod(E2, mat_T(M2_I[ti])) / dm2)
            coeffs[(l2, m2)] = val

    expected = {("0", "sym"): F(1, 3), ("0", "anti"): F(-1, 3), ("adj", "sym"): F(1, 12), ("adj", "anti"): F(1, 6)}
    check(coeffs == expected, "T1: Exact W_2 coefficients (1/3, -1/3, 1/12, 1/6)")

    # Exact LP dual for max Tr(W_2 C_2) s.t. c_{0,s}+c_{0,a}=1, c_{adj,s}+c_{adj,a}=8, c >= 0:
    # Dual multipliers: y_0 = 1/3, y_adj = 1/6
    y_0, y_adj = F(1, 3), F(1, 6)
    check(y_0 >= coeffs[("0", "sym")] and y_0 >= coeffs[("0", "anti")], "T1: LP dual feasibility on (0, *)")
    check(y_adj >= coeffs[("adj", "sym")] and y_adj >= coeffs[("adj", "anti")], "T1: LP dual feasibility on (adj, *)")
    max_tr_W2 = F(1) * y_0 + F(8) * y_adj
    min_a2 = F(1, 2) * (F(3) - max_tr_W2)
    check(max_tr_W2 == F(5, 3) and min_a2 == F(2, 3), "T1: Exact sharp bound min a_2 = 2/3 (a_1 + a_2 >= 5/3, n >= 17/3)")

    # Primal attainment at (c_{0,sym}, c_{0,anti}, c_{adj,sym}, c_{adj,anti}) = (1, 0, 0, 8)
    primal_tr = F(1) * coeffs[("0", "sym")] + F(0) * coeffs[("0", "anti")] + F(0) * coeffs[("adj", "sym")] + F(8) * coeffs[("adj", "anti")]
    check(F(1, 2) * (F(3) - primal_tr) == F(2, 3), "T1: Primal 2-slot comb attains a_2 = 2/3")

    # The former 1-preparation-call claim is superseded; its counterexample is checked below.
    # Adversarial negative control: claiming a_2 = 3/5 < 2/3 violates LP dual!
    check(F(3, 5) < min_a2, "T1 [NEG]: Claimed a_2 = 3/5 < 2/3 rejected by LP dual")


# ---------------------------------------------------------------------------
# Exact Bratteli diagrams, Weyl dimensions, Young orthogonal form, and
# CombSpace orthogonal projection in exact Fraction / KNum arithmetic
# ---------------------------------------------------------------------------

def dim_u3(lam):
    l1, l2, l3 = lam
    return ((l1 - l2 + 1) * (l2 - l3 + 1) * (l1 - l3 + 2)) // 2


def add_box_moves(lam):
    res = []
    for i in range(3):
        c = list(lam)
        c[i] += 1
        if c[0] >= c[1] >= c[2]:
            res.append(tuple(c))
    return res


def sub_box_moves(lam):
    res = []
    for i in range(3):
        c = list(lam)
        c[i] -= 1
        if c[0] >= c[1] >= c[2]:
            res.append(tuple(c))
    return res


def build_sorted_bratteli(n):
    # B_L: add n boxes, then remove 1 box
    BL_raw = [{(0, 0, 0): [((0, 0, 0),)]}]
    for _ in range(n):
        nxt = collections.defaultdict(list)
        for lam, ps in BL_raw[-1].items():
            for mu in add_box_moves(lam):
                for p in ps:
                    nxt[mu].append(p + (mu,))
        BL_raw.append(dict(nxt))
    nxt = collections.defaultdict(list)
    for lam, ps in BL_raw[-1].items():
        for mu in sub_box_moves(lam):
            for p in ps:
                nxt[mu].append(p + (mu,))
    BL_raw.append(dict(nxt))

    # B_R: remove 1 box, then add n boxes
    BR_raw = [{(0, 0, 0): [((0, 0, 0),)]}]
    nxt = collections.defaultdict(list)
    for lam, ps in BR_raw[-1].items():
        for mu in sub_box_moves(lam):
            for p in ps:
                nxt[mu].append(p + (mu,))
    BR_raw.append(dict(nxt))
    for _ in range(n):
        nxt = collections.defaultdict(list)
        for lam, ps in BR_raw[-1].items():
            for mu in add_box_moves(lam):
                for p in ps:
                    nxt[mu].append(p + (mu,))
        BR_raw.append(dict(nxt))

    # Sort paths by (parent_irrep, index_of_prefix) so every branching slice is contiguous
    def sort_levels(raw):
        lvls = [raw[0]]
        idxs = [{lam: {p: k for k, p in enumerate(ps)} for lam, ps in lvls[0].items()}]
        for i in range(1, n + 2):
            lvl = {}
            for nu in sorted(raw[i].keys()):
                lvl[nu] = sorted(raw[i][nu], key=lambda p: (p[i - 1], idxs[i - 1][p[i - 1]][p[:-1]]))
            lvls.append(lvl)
            idxs.append({nu: {p: k for k, p in enumerate(ps)} for nu, ps in lvl.items()})
        return lvls

    return sort_levels(BL_raw), sort_levels(BR_raw)


def k_sqrt_rat(q):
    """Exact KNum for sqrt(q) when q > 0 has square-free part dividing 30."""
    q = F(q)
    num, den = q.numerator, q.denominator
    # Write q = num/den = (num * den) / den^2
    prod = num * den
    # Extract square part of prod
    sq = 1
    rem = prod
    for p in (2, 3, 5):
        while rem % (p * p) == 0:
            sq *= p
            rem //= (p * p)
    # Check remaining square factor
    r_other = isqrt(rem)
    if r_other * r_other == rem:
        sq *= r_other
        rem = 1
    else:
        for p in (2, 3, 5):
            if rem % p == 0:
                pass
        # Factor out any square factor from rem after dividing by {1,2,3,5,6,10,15,30}
        found = False
        for mask, rad in enumerate(BASIS_RAD):
            if rem % rad == 0:
                t = rem // rad
                rt = isqrt(t)
                if rt * rt == t:
                    return KNum.sqrt_term(mask, F(sq * rt, den))
        raise RuntimeError("sqrt outside Q(sqrt(2), sqrt(3), sqrt(5)): " + str(q))
    return KNum.rat(F(sq, den))


def young_s_kmat(paths, step_idx):
    idx_map = {p: i for i, p in enumerate(paths)}
    m = len(paths)
    S = [[K0] * m for _ in range(m)]
    for i, p in enumerate(paths):
        a, b, c = p[step_idx], p[step_idx + 1], p[step_idx + 2]
        r1 = [r for r in range(3) if b[r] != a[r]][0]
        r2 = [r for r in range(3) if c[r] != b[r]][0]
        c1 = a[r1] - r1
        c2 = b[r2] - r2
        rho = F(c2 - c1)
        S[i][i] = S[i][i] + KNum.rat(ONE / rho)
        if r1 != r2:
            b_swap = list(a)
            b_swap[r2] += 1
            p_swap = p[: step_idx + 1] + (tuple(b_swap),) + p[step_idx + 2 :]
            if p_swap in idx_map:
                j = idx_map[p_swap]
                S[j][i] = S[j][i] + k_sqrt_rat(ONE - ONE / (rho * rho))
    return S


def k_matmul(A, B):
    m = len(A)
    k_dim = len(B)
    n = len(B[0])
    out = [[K0] * n for _ in range(m)]
    for i in range(m):
        for r in range(k_dim):
            a = A[i][r]
            if a.is_zero():
                continue
            for j in range(n):
                b = B[r][j]
                if not b.is_zero():
                    out[i][j] = out[i][j] + a * b
    return out


def k_mat_T(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def k_mat_eq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    for i in range(len(A)):
        for j in range(len(A[0])):
            if A[i][j] != B[i][j]:
                return False
    return True


def k_eye(m):
    return [[K1 if i == j else K0 for j in range(m)] for i in range(m)]


class ExactCombSpace:
    """Exact CombSpace over KNum (or Fraction lifted to KNum)."""

    def __init__(self, n):
        self.n = n
        self.d = 3
        self.BL, self.BR = build_sorted_bratteli(n)
        self.irreps_top = sorted(self.BL[n + 1].keys())

        self.L_children = [None] * (n + 2)
        self.L_parents = [None] * (n + 2)
        self.R_children = [None] * (n + 2)
        self.R_parents = [None] * (n + 2)

        for i in range(1, n + 2):
            lc = collections.defaultdict(list)
            lp = collections.defaultdict(list)
            for nu, ps in self.BL[i].items():
                d_nu = dim_u3(nu)
                pos = 0
                while pos < len(ps):
                    lam = ps[pos][i - 1]
                    mT = len(self.BL[i - 1][lam])
                    lc[lam].append((nu, pos, pos + mT))
                    lp[nu].append((lam, pos, pos + mT, KNum.rat(F(d_nu, dim_u3(lam)))))
                    pos += mT
            self.L_children[i] = dict(lc)
            self.L_parents[i] = dict(lp)

            rc = collections.defaultdict(list)
            rp = collections.defaultdict(list)
            for mu, ps in self.BR[i].items():
                d_mu = dim_u3(mu)
                pos = 0
                while pos < len(ps):
                    om = ps[pos][i - 1]
                    mQb = len(self.BR[i - 1][om])
                    rc[om].append((mu, pos, pos + mQb))
                    rp[mu].append((om, pos, pos + mQb, KNum.rat(F(d_mu, dim_u3(om)))))
                    pos += mQb
            self.R_children[i] = dict(rc)
            self.R_parents[i] = dict(rp)

    def _zeros(self, mL, mR):
        N = mL * mR
        return [[K0] * N for _ in range(N)]

    def tr_I(self, i, C_dict):
        out = {}
        for lam, ch in self.L_children[i].items():
            mT = len(self.BL[i - 1][lam])
            for mu in self.BR[i]:
                mQ = len(self.BR[i][mu])
                acc = self._zeros(mT, mQ)
                for nu, s0, s1 in ch:
                    X = C_dict[(nu, mu)]
                    for t1 in range(mT):
                        for q1 in range(mQ):
                            r_out = t1 * mQ + q1
                            r_in = (s0 + t1) * mQ + q1
                            row_in = X[r_in]
                            row_out = acc[r_out]
                            for t2 in range(mT):
                                base_out = t2 * mQ
                                base_in = (s0 + t2) * mQ
                                for q2 in range(mQ):
                                    v = row_in[base_in + q2]
                                    if not v.is_zero():
                                        row_out[base_out + q2] = row_out[base_out + q2] + v
                out[(lam, mu)] = acc
        return out

    def tr_O(self, i, A_dict):
        out = {}
        for lam in self.BL[i - 1]:
            mT = len(self.BL[i - 1][lam])
            for om, ch in self.R_children[i].items():
                mQb = len(self.BR[i - 1][om])
                acc = self._zeros(mT, mQb)
                for mu, q0, q1 in ch:
                    mQ = len(self.BR[i][mu])
                    X = A_dict[(lam, mu)]
                    for t1 in range(mT):
                        for qb1 in range(mQb):
                            r_out = t1 * mQb + qb1
                            r_in = t1 * mQ + (q0 + qb1)
                            row_in = X[r_in]
                            row_out = acc[r_out]
                            for t2 in range(mT):
                                base_out = t2 * mQb
                                base_in = t2 * mQ + q0
                                for qb2 in range(mQb):
                                    v = row_in[base_in + qb2]
                                    if not v.is_zero():
                                        row_out[base_out + qb2] = row_out[base_out + qb2] + v
                out[(lam, om)] = acc
        return out

    def tensor_I(self, i, A_dict):
        out = {}
        for nu, pars in self.L_parents[i].items():
            mS = len(self.BL[i][nu])
            for mu in self.BR[i]:
                mQ = len(self.BR[i][mu])
                acc = self._zeros(mS, mQ)
                for lam, s0, s1, scale in pars:
                    mT = s1 - s0
                    X = A_dict[(lam, mu)]
                    for t1 in range(mT):
                        for q1 in range(mQ):
                            r_in = t1 * mQ + q1
                            r_out = (s0 + t1) * mQ + q1
                            row_in = X[r_in]
                            row_out = acc[r_out]
                            for t2 in range(mT):
                                base_in = t2 * mQ
                                base_out = (s0 + t2) * mQ
                                for q2 in range(mQ):
                                    v = row_in[base_in + q2]
                                    if not v.is_zero():
                                        row_out[base_out + q2] = scale * v
                out[(nu, mu)] = acc
        return out

    def tensor_O(self, i, B_dict):
        out = {}
        for lam in self.BL[i - 1]:
            mT = len(self.BL[i - 1][lam])
            for mu, pars in self.R_parents[i].items():
                mQ = len(self.BR[i][mu])
                acc = self._zeros(mT, mQ)
                for om, q0, q1, scale in pars:
                    mQb = q1 - q0
                    X = B_dict[(lam, om)]
                    for t1 in range(mT):
                        for qb1 in range(mQb):
                            r_in = t1 * mQb + qb1
                            r_out = t1 * mQ + (q0 + qb1)
                            row_in = X[r_in]
                            row_out = acc[r_out]
                            for t2 in range(mT):
                                base_in = t2 * mQb
                                base_out = t2 * mQ + q0
                                for qb2 in range(mQb):
                                    v = row_in[base_in + qb2]
                                    if not v.is_zero():
                                        row_out[base_out + qb2] = scale * v
                out[(lam, mu)] = acc
        return out

    def _scale_dict(self, D, factor):
        return {k: [[factor * x for x in row] for row in M] for k, M in D.items()}

    def _sub_dict(self, A, B):
        return {k: [[A[k][i][j] - B[k][i][j] for j in range(len(A[k]))] for i in range(len(A[k]))] for k in A}

    def _add_dict(self, A, B):
        return {k: [[A[k][i][j] + B[k][i][j] for j in range(len(A[k]))] for i in range(len(A[k]))] for k in A}

    def project_comb(self, C_dict, affine=True):
        inv_d = KNum.rat(F(1, 3))
        forb = [None] * (self.n + 2)
        cur = C_dict
        for i in range(self.n + 1, 0, -1):
            Ai = self._scale_dict(self.tr_I(i, cur), inv_d)
            if i >= 2:
                Bi = self._scale_dict(self.tr_O(i, Ai), inv_d)
            else:
                val = KNum.rat(F(1, 3 ** (self.n + 1))) if affine else K0
                Bi = {((0, 0, 0), (0, 0, 0)): [[val]]}
            Bi_ten = self.tensor_O(i, Bi)
            forb[i] = self._sub_dict(Ai, Bi_ten)
            cur = Bi

        delta = self.tensor_I(1, forb[1])
        for j in range(2, self.n + 2):
            delta = self.tensor_O(j, delta)
            delta = self._add_dict(delta, forb[j])
            delta = self.tensor_I(j, delta)

        return self._sub_dict(C_dict, delta)

    def is_zero_dict(self, D):
        return all(x.is_zero() for M in D.values() for row in M for x in row)

    def eq_dict(self, A, B):
        return all(k_mat_eq(A[k], B[k]) for k in A)

    def trace_total(self, D):
        acc = K0
        for M in D.values():
            for i in range(len(M)):
                acc = acc + M[i][i]
        return acc

    def hs_inner(self, A, B):
        acc = K0
        for (lam, mu), M in A.items():
            if (lam, mu) not in B:
                continue
            N = B[(lam, mu)]
            s = K0
            for i in range(len(M)):
                for j in range(len(M)):
                    if not M[i][j].is_zero() and not N[i][j].is_zero():
                        s = s + M[i][j] * N[i][j]
            acc = acc + s * KNum.rat(F(1, dim_u3(lam) * dim_u3(mu)))
        return acc


def build_omega_k(cs, U_map):
    omega = {}
    for lam in cs.irreps_top:
        U = U_map[lam]
        m = len(U)
        # v[t * m + q] = U[q][t]
        v = [U[q][t] for t in range(m) for q in range(m)]
        scale = KNum.rat(F(dim_u3(lam), 9))
        N = m * m
        M = [[scale * v[i] * v[j] for j in range(N)] for i in range(N)]
        omega[(lam, lam)] = M
    return omega


def verify_intertwiners(cs, U_map, label):
    n = cs.n
    for lam in cs.irreps_top:
        U = U_map[lam]
        m = len(U)
        check(k_mat_eq(k_matmul(k_mat_T(U), U), k_eye(m)), f"{label}: U^({lam}) orthogonal")
        if n >= 2:
            pL = cs.BL[n + 1][lam]
            pR = cs.BR[n + 1][lam]
            for j in range(n - 1):
                SL = young_s_kmat(pL, j)
                SR = young_s_kmat(pR, j + 1)
                check(k_mat_eq(k_matmul(SR, U), k_matmul(U, SL)), f"{label}: S_R[{j}] U^({lam}) = U^({lam}) S_L[{j}]")


# ---------------------------------------------------------------------------
# Theorem 2: Exact Sequential Optima for n = 1, 2 and Exact Dual Bound for n = 3
# ---------------------------------------------------------------------------

def verify_theorem_2():
    print("\n--- Theorem 2: Exact Sequential Transposition Certificates (n=1, 2, 3) ---")

    # === n = 1: F*_{1,3} = 2/9 ===
    cs1 = ExactCombSpace(1)
    U1 = {(0, 0, 0): [[K1]], (1, 0, -1): [[K1]]}
    verify_intertwiners(cs1, U1, "n=1")
    om1 = build_omega_k(cs1, U1)

    C1 = {
        ((0, 0, 0), (0, 0, 0)): [[KNum.rat(1)]],
        ((0, 0, 0), (1, 0, -1)): [[K0]],
        ((1, 0, -1), (0, 0, 0)): [[K0]],
        ((1, 0, -1), (1, 0, -1)): [[KNum.rat(8)]],
    }
    check(cs1.eq_dict(C1, cs1.project_comb(C1, affine=True)), "n=1: Primal C in A_comb")
    check(all(k_is_psd(M)[0] for M in C1.values()), "n=1: Primal C >= 0")
    check(cs1.hs_inner(C1, om1) == KNum.rat(F(2, 9)), "n=1: Primal value = 2/9")

    Y1 = {
        ((0, 0, 0), (0, 0, 0)): [[KNum.rat(F(1, 9))]],
        ((0, 0, 0), (1, 0, -1)): [[KNum.rat(F(1, 9))]],
        ((1, 0, -1), (0, 0, 0)): [[KNum.rat(F(8, 9))]],
        ((1, 0, -1), (1, 0, -1)): [[KNum.rat(F(8, 9))]],
    }
    check(cs1.is_zero_dict(cs1.project_comb(Y1, affine=False)), "n=1: Dual Y in L_comb^perp")
    for k, M in Y1.items():
        diff = [[M[i][j] - (om1[k][i][j] if k in om1 else K0) for j in range(len(M))] for i in range(len(M))]
        check(k_is_psd(diff)[0], f"n=1: Dual Y - Omega >= 0 on {k}")
    check(cs1.trace_total(Y1) * KNum.rat(F(1, 9)) == KNum.rat(F(2, 9)), "n=1: Dual value = 2/9 => F*_{1,3} = 2/9")

    # === n = 2: F*_{2,3} = 11/27 (EXACT in Q(sqrt(2))) ===
    cs2 = ExactCombSpace(2)
    s2 = KNum.sqrt_term(1, ONE)
    s3 = KNum.sqrt_term(2, ONE)
    s6 = KNum.sqrt_term(3, ONE)
    U2 = {
        (1, 0, 0): [
            [s3 * KNum.rat(F(1, 3)), -s6 * KNum.rat(F(1, 3))],
            [-s6 * KNum.rat(F(1, 3)), -s3 * KNum.rat(F(1, 3))],
        ],
        (1, 1, -1): [[K1]],
        (2, 0, -1): [[K1]],
    }
    verify_intertwiners(cs2, U2, "n=2")
    om2 = build_omega_k(cs2, U2)

    # Exact rational primal comb achieving 11/27:
    C2 = {
        ((1, 0, 0), (1, 0, 0)): [
            [K0, K0, K0, K0],
            [K0, KNum.rat(3), KNum.rat(3), K0],
            [K0, KNum.rat(3), KNum.rat(3), K0],
            [K0, K0, K0, K0],
        ],
        ((1, 0, 0), (1, 1, -1)): [[K0, K0], [K0, K0]],
        ((1, 0, 0), (2, 0, -1)): [[KNum.rat(9), K0], [K0, K0]],
        ((1, 1, -1), (1, 0, 0)): [[K0, K0], [K0, K0]],
        ((1, 1, -1), (1, 1, -1)): [[KNum.rat(6)]],
        ((1, 1, -1), (2, 0, -1)): [[KNum.rat(6)]],
        ((2, 0, -1), (1, 0, 0)): [[K0, K0], [K0, K0]],
        ((2, 0, -1), (1, 1, -1)): [[K0]],
        ((2, 0, -1), (2, 0, -1)): [[K0]],
    }
    check(cs2.eq_dict(C2, cs2.project_comb(C2, affine=True)), "n=2: Primal C in A_comb")
    for k, M in C2.items():
        check(k_is_psd(M)[0], f"n=2: Primal C >= 0 on {k}")
    check(cs2.hs_inner(C2, om2) == KNum.rat(F(11, 27)), "n=2: Primal value = 11/27")

    # Exact Q(sqrt(2)) dual certificate with denominator 9 achieving 11/27:
    inv9 = KNum.rat(F(1, 9))
    def sc9(M):
        return [[inv9 * x for x in row] for row in M]

    Y2 = {
        ((1, 0, 0), (1, 0, 0)): sc9([
            [KNum.rat(4), KNum.rat(-2) * s2, K0, K0],
            [KNum.rat(-2) * s2, KNum.rat(4), K0, K0],
            [K0, K0, KNum.rat(4), KNum.rat(2) * s2],
            [K0, K0, KNum.rat(2) * s2, KNum.rat(2)],
        ]),
        ((1, 0, 0), (1, 1, -1)): sc9([[KNum.rat(3), K0], [K0, KNum.rat(2)]]),
        ((1, 0, 0), (2, 0, -1)): sc9([[K0, K0], [K0, KNum.rat(3)]]),
        ((1, 1, -1), (1, 0, 0)): sc9([
            [KNum.rat(8), KNum.rat(-4) * s2],
            [KNum.rat(-4) * s2, KNum.rat(8)],
        ]),
        ((1, 1, -1), (1, 1, -1)): sc9([[KNum.rat(6)]]),
        ((1, 1, -1), (2, 0, -1)): sc9([[K0]]),
        ((2, 0, -1), (1, 0, 0)): sc9([
            [KNum.rat(20), KNum.rat(10) * s2],
            [KNum.rat(10) * s2, KNum.rat(10)],
        ]),
        ((2, 0, -1), (1, 1, -1)): sc9([[KNum.rat(10)]]),
        ((2, 0, -1), (2, 0, -1)): sc9([[KNum.rat(15)]]),
    }
    check(cs2.is_zero_dict(cs2.project_comb(Y2, affine=False)), "n=2: Dual Y in L_comb^perp (exact)")
    for k, M in Y2.items():
        diff = [[M[i][j] - (om2[k][i][j] if k in om2 else K0) for j in range(len(M))] for i in range(len(M))]
        check(k_is_psd(diff)[0], f"n=2: Dual Y - Omega >= 0 on {k}")
    check(cs2.trace_total(Y2) * KNum.rat(F(1, 27)) == KNum.rat(F(11, 27)), "n=2: Dual value = 11/27 => EXACT F*_{2,3} = 11/27")

    # Adversarial negative controls on n=2:
    # 1) Shift dual down by (1/1000) I => value < 11/27 must fail PSD!
    Y2_bad_psd = {}
    for (lam, mu), M in Y2.items():
        sh = KNum.rat(F(dim_u3(lam) * dim_u3(mu), 1000))
        Y2_bad_psd[(lam, mu)] = [[M[i][j] - (sh if i == j else K0) for j in range(len(M))] for i in range(len(M))]
    any_fail_psd = False
    for k, M in Y2_bad_psd.items():
        diff = [[M[i][j] - (om2[k][i][j] if k in om2 else K0) for j in range(len(M))] for i in range(len(M))]
        if not k_is_psd(diff)[0]:
            any_fail_psd = True
            break
    check(any_fail_psd, "n=2 [NEG]: Dual shifted below 11/27 rejected by exact LDL^T")

    # 2) Perturb Y2 out of L_comb^perp => must fail orthogonality check!
    Y2_bad_orth = {k: [row[:] for row in M] for k, M in Y2.items()}
    Y2_bad_orth[((1, 1, -1), (1, 1, -1))][0][0] = Y2_bad_orth[((1, 1, -1), (1, 1, -1))][0][0] + KNum.rat(F(1, 100))
    check(not cs2.is_zero_dict(cs2.project_comb(Y2_bad_orth, affine=False)), "n=2 [NEG]: Non-orthogonal dual rejected by P_{L_comb}")

    # === n = 3: Exact certified dual upper bound F*_{3,3} < 628/1000 < 1 ===
    cs3 = ExactCombSpace(3)
    s5 = KNum.sqrt_term(4, ONE)
    s10 = KNum.sqrt_term(5, ONE)
    s30 = KNum.sqrt_term(7, ONE)
    U3 = {
        (1, 1, 0): [
            [KNum.rat(F(-1, 3)), s2 * KNum.rat(F(-1, 3)), s6 * KNum.rat(F(1, 3))],
            [s2 * KNum.rat(F(1, 3)), KNum.rat(F(2, 3)), s3 * KNum.rat(F(1, 3))],
            [s6 * KNum.rat(F(-1, 3)), s3 * KNum.rat(F(1, 3)), K0],
        ],
        (2, 0, 0): [
            [s3 * KNum.rat(F(-1, 3)), KNum.rat(F(-1, 3)), s5 * KNum.rat(F(-1, 3))],
            [s6 * KNum.rat(F(1, 3)), s2 * KNum.rat(F(-1, 6)), s10 * KNum.rat(F(-1, 6))],
            [K0, s30 * KNum.rat(F(1, 6)), s6 * KNum.rat(F(-1, 6))],
        ],
        (2, 1, -1): k_eye(2),
        (3, 0, -1): [[K1]],
    }
    verify_intertwiners(cs3, U3, "n=3")
    om3 = build_omega_k(cs3, U3)

    # Compact 138-nonzero integer table (denominator D = 2000) for raw Y3:
    D3 = 2000
    raw_int_3 = {
        ((1, 1, 0), (1, 1, 0)): [
            [842, -892, 501, 0, 0, 0, 0, 0, 0],
            [-892, 1162, -708, 0, 0, 0, 0, 0, 0],
            [501, -708, 1227, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 374, -338, -305, -393, -287, 0],
            [0, 0, 0, -338, 508, 397, 523, 363, 0],
            [0, 0, 0, -305, 397, 393, 499, 371, 0],
            [0, 0, 0, -393, 523, 499, 745, 534, 0],
            [0, 0, 0, -287, 363, 371, 534, 480, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
        ],
        ((1, 1, 0), (2, 0, 0)): [
            [282, -105, 0, 0, 0, 0, 0, 0, 0],
            [-105, 247, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 750, -659, 0, 393, 287, -725],
            [0, 0, 0, -659, 901, 0, -523, -363, 935],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 393, -523, 0, 378, 261, -508],
            [0, 0, 0, 287, -363, 0, 261, 388, -286],
            [0, 0, 0, -725, 935, 0, -508, -286, 1095],
        ],
        ((1, 1, 0), (2, 1, -1)): [
            [0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0],
            [0, 0, 834, 0, 0, 667],
            [0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 0],
            [0, 0, 667, 0, 0, 669],
        ],
        ((1, 1, 0), (3, 0, -1)): [[0, 0, 0], [0, 0, 0], [0, 0, 3]],
        ((2, 0, 0), (1, 1, 0)): [
            [748, -675, -611, -786, -575, 0, 0, 0, 0],
            [-675, 1016, 794, 1047, 727, 0, 0, 0, 0],
            [-611, 794, 785, 998, 742, 0, 0, 0, 0],
            [-786, 1047, 998, 1491, 1068, 0, 0, 0, 0],
            [-575, 727, 742, 1068, 960, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 130, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 1],
        ],
        ((2, 0, 0), (2, 0, 0)): [
            [1499, -1318, 0, 786, 575, -1451, 0, 0, 0],
            [-1318, 1803, 0, -1047, -727, 1870, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
            [786, -1047, 0, 757, 521, -1015, 0, 0, 0],
            [575, -727, 0, 521, 775, -572, 0, 0, 0],
            [-1451, 1870, 0, -1015, -572, 2191, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 2247, 1589, 1231],
            [0, 0, 0, 0, 0, 0, 1589, 1605, 729],
            [0, 0, 0, 0, 0, 0, 1231, 729, 1485],
        ],
        ((2, 0, 0), (2, 1, -1)): [
            [1668, 0, 0, 1333, 0, 0],
            [0, 0, 0, 0, 0, 0],
            [0, 0, 3, 0, 0, 0],
            [1333, 0, 0, 1337, 0, 0],
            [0, 0, 0, 0, 3, 0],
            [0, 0, 0, 0, 0, 236],
        ],
        ((2, 0, 0), (3, 0, -1)): [[0, 0, 0], [0, 5, 0], [0, 0, 1812]],
        ((2, 1, -1), (1, 1, 0)): [
            [1870, -1688, -1527, -1964, -1437, 0],
            [-1688, 2539, 1984, 2617, 1817, 0],
            [-1527, 1984, 1963, 2494, 1855, 0],
            [-1964, 2617, 2494, 3727, 2670, 0],
            [-1437, 1817, 1855, 2670, 2400, 0],
            [0, 0, 0, 0, 0, 1],
        ],
        ((2, 1, -1), (2, 0, 0)): [
            [3748, -3294, 0, 1964, 1437, -3627],
            [-3294, 4507, 0, -2617, -1817, 4674],
            [0, 0, 0, 0, 0, 0],
            [1964, -2617, 0, 1892, 1303, -2539],
            [1437, -1817, 0, 1303, 1939, -1430],
            [-3627, 4674, 0, -2539, -1430, 5477],
        ],
        ((2, 1, -1), (2, 1, -1)): [
            [4171, 0, 0, 3333],
            [0, 0, 0, 0],
            [0, 0, 6, 0],
            [3333, 0, 0, 3344],
        ],
        ((2, 1, -1), (3, 0, -1)): [[0, 0], [0, 13]],
        ((3, 0, -1), (1, 1, 0)): [[0, 0, 0], [0, 522, 0], [0, 0, 2]],
        ((3, 0, -1), (2, 0, 0)): [
            [8990, 6357, 4924],
            [6357, 6420, 2915],
            [4924, 2915, 5942],
        ],
        ((3, 0, -1), (2, 1, -1)): [[10, 0], [0, 942]],
        ((3, 0, -1), (3, 0, -1)): [[7250]],
    }

    Y3_raw = {k: [[KNum.rat(F(x, D3)) for x in row] for row in M] for k, M in raw_int_3.items()}
    # Exact projection onto L_comb^perp: Y3_perp = Y3_raw - P_{L_comb}(Y3_raw)
    PY3_raw = cs3.project_comb(Y3_raw, affine=False)
    Y3_perp = cs3._sub_dict(Y3_raw, PY3_raw)
    check(cs3.is_zero_dict(cs3.project_comb(Y3_perp, affine=False)), "n=3: Projected dual Y3_perp in L_comb^perp (exact)")

    # Adversarial negative control: unshifted rounded Y3_perp fails PSD!
    unshifted_fails = False
    for k, M in Y3_perp.items():
        diff = [[M[i][j] - (om3[k][i][j] if k in om3 else K0) for j in range(len(M))] for i in range(len(M))]
        if not k_is_psd(diff)[0]:
            unshifted_fails = True
            break
    check(unshifted_fails, "n=3 [NEG]: Unshifted rounded dual rejected by exact LDL^T")

    # Add exact rational shift eps * I (with eps = 1/100000, since I in L_comb^perp):
    eps3 = F(1, 100000)
    Y3 = {}
    for (lam, mu), M in Y3_perp.items():
        sh = KNum.rat(eps3 * dim_u3(lam) * dim_u3(mu))
        Y3[(lam, mu)] = [[M[i][j] + (sh if i == j else K0) for j in range(len(M))] for i in range(len(M))]
    check(cs3.is_zero_dict(cs3.project_comb(Y3, affine=False)), "n=3: Shifted dual Y3 in L_comb^perp (exact)")

    for k, M in Y3.items():
        diff = [[M[i][j] - (om3[k][i][j] if k in om3 else K0) for j in range(len(M))] for i in range(len(M))]
        is_psd, is_pd, _, _ = k_is_psd(diff)
        check(is_psd and is_pd, f"n=3: Exact LDL^T confirms Y3 - Omega > 0 on {k}")

    ub3 = (cs3.trace_total(Y3) * KNum.rat(F(1, 81))).c[0]
    check(ub3 < F(628, 1000), f"n=3: Certified exact rational upper bound F*_{{3,3}} <= {ub3} < 628/1000 < 1")


# ---------------------------------------------------------------------------
# Theorem 3: Exact Parallel Transposition Formula & Impossibility for n=6
# ---------------------------------------------------------------------------

def det_frac(M):
    n = len(M)
    A = [[F(M[i][j]) for j in range(n)] for i in range(n)]
    det = ONE
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][k] != ZERO:
                piv = i
                break
        if piv is None:
            return ZERO
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            det = -det
        det *= A[k][k]
        inv_p = ONE / A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != ZERO:
                fac = A[i][k] * inv_p
                for j in range(k + 1, n):
                    A[i][j] -= fac * A[k][j]
    return det


def verify_theorem_3():
    print("\n--- Theorem 3: Exact Parallel Transposition Fidelity & n=6 Impossibility ---")
    for n in range(1, 8):
        BL, _ = build_sorted_bratteli(n)
        nus = sorted(BL[n].keys())
        lams = sorted(BL[n + 1].keys())
        nu_idx = {nu: i for i, nu in enumerate(nus)}
        M = [[0] * len(nus) for _ in range(len(lams))]
        for li, lam in enumerate(lams):
            for nu in set(p[n] for p in BL[n + 1][lam]):
                M[li][nu_idx[nu]] = 1
        # Check every row and column sum <= 3, and boundary (n,0,0) has col sum == 2 < 3
        max_row = max(sum(row) for row in M)
        max_col = max(sum(M[i][j] for i in range(len(lams))) for j in range(len(nus)))
        col_top = sum(M[i][nu_idx[(n, 0, 0)]] for i in range(len(lams)))
        check(max_row <= 3 and max_col <= 3 and col_top == 2, f"T3: n={n} branching degree <= 3 and strict boundary deficit at ({n},0,0)")

        if n == 6:
            # G6 = M^T M (7x7 integer matrix)
            k = len(nus)
            G6 = [[sum(M[r][i] * M[r][j] for r in range(len(lams))) for j in range(k)] for i in range(k)]
            # Verify exact characteristic polynomial at 8 distinct integer points x = 0..7 (degree 7 => unique!)
            def target_poly(x):
                return (x - 2) * ((x - 1) ** 2) * (x * x - 8 * x + 13) * (x * x - 4 * x + 1)

            for xv in range(8):
                mat = [[F(xv if i == j else 0) - F(G6[i][j]) for j in range(k)] for i in range(k)]
                check(det_frac(mat) == F(target_poly(xv)), f"T3: n=6 charpoly matches at x={xv}")

            # Exact rational Perron-Frobenius vector v > 0 certifying lambda_max(G6) <= 574/100 < 9:
            # Exact eigenvector for x = 4 + sqrt(3): solve (G6 - (4+sqrt(3)) I) v = 0, then round to clean positive integers!
            # For G6: nus = [(2,2,2), (3,2,1), (3,3,0), (4,1,1), (4,2,0), (5,1,0), (6,0,0)]
            v_pf = [F(1000), F(4732), F(2732), F(3732), F(5464), F(3732), F(1000)]
            check(all(x > ZERO for x in v_pf), "T3: Perron-Frobenius vector v > 0")
            ratios = []
            for i in range(k):
                gv_i = sum(F(G6[i][j]) * v_pf[j] for j in range(k))
                ratios.append(gv_i / v_pf[i])
            max_ratio = max(ratios)
            min_ratio = min(ratios)
            check(max_ratio <= F(576, 100), f"T3: Collatz-Wielandt UB lambda_max(G6) <= {max_ratio} <= 576/100 => F*_par(6,3) <= 64/100 < 1")
            check(min_ratio >= F(570, 100), f"T3: Collatz-Wielandt LB lambda_max(G6) >= {min_ratio} >= 570/100")
            # Exact check of (4 + sqrt(3))/9 < 64/100: sqrt(3) < 176/100 <=> 30000 < 30976
            check(3 * 100 * 100 < 176 * 176, "T3: Exact (4 + sqrt(3))/9 < 64/100")
            # Adversarial negative control: claiming F*_par(6,3) <= 63/100 fails since min_ratio/9 > 63/100!
            check(min_ratio / F(9) > F(63, 100), "T3 [NEG]: Bogus bound F*_par(6,3) <= 63/100 rejected by Collatz-Wielandt LB")


# ---------------------------------------------------------------------------
# Revision 2 checks: preparation-call counterexample and parallel attribution
# ---------------------------------------------------------------------------

def _dl(a, b):
    return 1 if a == b else 0


def _haar2(u1, u2, c1, c2):
    # E[U[u1] U[u2] conj(U[c1]) conj(U[c2])], each entry is (row, column)
    us = (u1, u2)
    cs = (c1, c2)
    total = ZERO
    for s in ((0, 1), (1, 0)):
        for t in ((0, 1), (1, 0)):
            if all(us[r][0] == cs[s[r]][0] and us[r][1] == cs[t[r]][1] for r in (0, 1)):
                total += F(1, 8) if s == t else F(-1, 24)
    return total


def _averaged_response(weighted_vectors):
    # Each item: (weight, { (p, i1, o1, i2): amplitude }).
    # After both calls, X_m[q, p] = sum U[q, i2] U[o1, i1] psi_m[p, i1, o1, i2].
    # The total Gram matrix sums weight * outer products over orthogonal memory sectors.
    norm = ZERO
    corr = ZERO
    C = collections.defaultdict(lambda: ZERO)
    for weight, vec in weighted_vectors:
        items = [(x, a) for x, a in vec.items() if a != 0]
        for x, a in items:
            p, i1, o1, i2 = x
            for y, b in items:
                p2, i1b, o1b, i2b = y
                val = weight * a * b
                C[(x, y)] += val
                c2 = (o1b, i1b)
                # Tr(X_m X_m^*): q = p2, conjugate amplitude X_m[p, q]
                corr += val * _haar2((p2, i2), (o1, i1), (p, i2b), c2)
                if p2 == p:
                    for q in range(3):
                        norm += val * _haar2((q, i2), (o1, i1), (q, i2b), c2)
    return C, norm, corr


def verify_revision_2():
    print("\n--- Revision 2: Preparation Calls, Known Parallel Formula, and Earlier Result ---")
    R = range(3)

    vectors = []

    # Symmetric sector. Memory labels (+, u, v).
    # psi = (1/sqrt(18)) delta(p, o1) * (1/2)
    #       * (delta(i1,u) delta(i2,v) + delta(i1,v) delta(i2,u)).
    for u, v in itertools.product(R, R):
        vec = {}
        for p, i1, i2 in itertools.product(R, R, R):
            amp = F(1, 2) * (_dl(i1, u) * _dl(i2, v) + _dl(i1, v) * _dl(i2, u))
            if amp:
                vec[(p, i1, p, i2)] = amp
        vectors.append((F(1, 18), vec))

    # Antisymmetric sector. Memory labels (-, a, b, u, v).
    # psi = (1/sqrt(3)) * (F_adj |a,b>)_{(p,o1)} * (1/2)
    #       * (delta(i1,u) delta(i2,v) - delta(i1,v) delta(i2,u)).
    for a, b in itertools.product(R, R):
        left = {}
        for p, o1 in itertools.product(R, R):
            amp = F(_dl(p, a) * _dl(o1, b)) - F(1, 3) * _dl(p, o1) * _dl(a, b)
            if amp:
                left[(p, o1)] = amp
        for u, v in itertools.product(R, R):
            if u == v:
                continue
            vec = {}
            for (p, o1), amp in left.items():
                vec[(p, u, o1, v)] = amp * F(1, 2)
                vec[(p, v, o1, u)] = -amp * F(1, 2)
            vectors.append((F(1, 3), vec))

    C, norm, corr = _averaged_response(vectors)

    # Initial map: sqrt(3) G_0 |p> = sum_k |p>_D |k>_A |k>_{I1}.
    # Store coefficients without the common factor 1/sqrt(3).
    def initial(p):
        return {(p, k, k): ONE for k in R}  # (D, A, I1)

    # Slice of the initial map from data p to query q, for fixed memory (D=d, A=k).
    prep_slices_ok = True
    for dmem, k in itertools.product(R, R):
        Q = [[initial(p).get((dmem, k, q), ZERO) for p in R] for q in R]
        is_scalar = all(Q[i][j] == (Q[0][0] if i == j else 0) for i in R for j in R)
        prep_slices_ok = prep_slices_ok and not is_scalar

    # Choi marginal on P and I1 of the initial preparation.
    # initial amplitudes divided by sqrt(3).
    marginal1_ok = True
    for p, pb, q, qb in itertools.product(R, R, R, R):
        val = ZERO
        for dmem, k in itertools.product(R, R):
            val += F(1, 3) * initial(p).get((dmem, k, q), ZERO) * initial(pb).get((dmem, k, qb), ZERO)
        expected = F(1, 3) * _dl(p, pb) * _dl(q, qb)
        marginal1_ok = marginal1_ok and val == expected
    check(prep_slices_ok and marginal1_ok,
          "R2: Call 1 preparation is independent of the data (C^(1) = I/3); its slices are not scalar")

    def optimal(x, y):
        p, i1, o1, i2 = x
        pb, i1b, o1b, i2b = y
        f0 = F(1, 3) * _dl(p, o1) * _dl(pb, o1b)
        fa = F(_dl(p, pb) * _dl(o1, o1b)) - f0
        ident = _dl(i1, i1b) * _dl(i2, i2b)
        swap = _dl(i1, i2b) * _dl(i2, i1b)
        es = F(ident + swap, 2)
        ea = F(ident - swap, 2)
        return f0 * es / 6 + fa * ea / 3

    states = list(itertools.product(R, R, R, R))

    # Verify causality by tracing I2. The circuit realization stores each vector as
    # an unnormalized amplitude; C is positive semidefinite as a sum of Gram terms.
    marginal = collections.defaultdict(lambda: ZERO)
    for (x, y), val in C.items():
        if x[3] == y[3]:
            marginal[(x[:3], y[:3])] += val
    triples = list(itertools.product(R, R, R))
    causal = all(
        marginal.get((x, y), ZERO) == (F(1, 3) if x == y else ZERO)
        for x in triples for y in triples
    )
    check(causal, "R2: explicit preparation circuit is deterministic, Tr_{I2} C^(2) = I/3")

    equal = all(C.get((x, y), ZERO) == optimal(x, y) for x in states for y in states)
    check(equal, "R2: explicit preparation circuit realizes the a_2 = 2/3 equality comb")

    a2 = F(1, 2) * (norm - corr)
    check(norm == 3 and corr == F(5, 3) and a2 == F(2, 3),
          "R2: direct Haar average of the preparation circuit gives a_2 = 2/3")
    check(a2 >= F(2, 3) and (6 - 4) - 1 - a2 == F(1, 3),
          "R2: preparation branch attains the general bound 2/3; conditional six-call budget <= 1/3")

    # Direct insertion of the data into Call 1, followed by Call 2 on the same qutrit.
    # Here the first slice is Q^(1) = I_3.
    direct = {(p, p, o, o): ONE for p in R for o in R}
    Cd, nd, cd = _averaged_response([(ONE, direct)])
    ad = F(1, 2) * (nd - cd)
    direct_marginal = collections.defaultdict(lambda: ZERO)
    for (x, y), val in Cd.items():
        if x[3] == y[3]:
            direct_marginal[(x[:3], y[:3])] += val
    direct_dependent = direct_marginal.get(((0, 0, 0), (0, 0, 0)), ZERO) != direct_marginal.get(((0, 1, 0), (0, 1, 0)), ZERO)
    check(nd == 3 and ad == F(7, 8) and direct_dependent,
          "R2: scalar slice Q^(1) = I_3 sends the data directly into Call 1; two successive direct calls give a_2 = 7/8")

    check(not (a2 >= F(7, 8)),
          "R2 [NEG]: superseded preparation-call bound a_2 >= 7/8 rejected by explicit counterexample")
    hypothetical_remaining = (6 - 4) - 1 - a2
    check(not (hypothetical_remaining <= F(1, 8)),
          "R2 [NEG]: superseded budget a_3+...+a_6 <= 1/8 does not follow for this preparation prefix under the six-call sum rule")
    # Alter one amplitude and recompute the trace of the resulting comb.
    # The altered comb has a different total trace, so it is not deterministic.
    weight0, vec0 = vectors[0]
    key0 = next(iter(vec0))
    altered_diag = C[(key0, key0)] + weight0 * ((vec0[key0] + ONE) ** 2 - vec0[key0] ** 2)
    altered_trace = sum(C.get((x, x), ZERO) for x in states) - C[(key0, key0)] + altered_diag
    check(sum(C.get((x, x), ZERO) for x in states) == 9 and altered_trace != 9,
          "R2 [NEG]: altering a preparation-circuit amplitude violates deterministic normalization")

    # Compare removal of a box (this package) with addition of a box
    # (Yoshida et al., Eq. (10), Appendix D) for n = 1..7.
    all_same = True
    six_add = None
    for n in range(1, 8):
        BL, _ = build_sorted_bratteli(n)
        nus = sorted(BL[n].keys())
        rem = [set(sub_box_moves(nu)) for nu in nus]
        add = [set(add_box_moves(nu)) for nu in nus]
        Gr = [[len(rem[i] & rem[j]) for j in range(len(nus))] for i in range(len(nus))]
        Ga = [[len(add[i] & add[j]) for j in range(len(nus))] for i in range(len(nus))]
        all_same = all_same and Gr == Ga
        if n == 6:
            six_add = (nus, Ga)
    check(all_same, "R2: box-removal and box-addition Gram matrices agree for n=1..7")

    nus6, Ga6 = six_add
    k6 = len(nus6)
    same_poly = all(
        det_frac([[F(x if i == j else 0) - F(Ga6[i][j]) for j in range(k6)] for i in range(k6)])
        == F((x - 2) * ((x - 1) ** 2) * (x * x - 8 * x + 13) * (x * x - 4 * x + 1))
        for x in range(8)
    )
    check(same_poly, "R2: known estimation-matrix convention gives the same n=6 characteristic polynomial")

    # A seven-call exact extension would have a_3 + ... + a_7 = 4/3.
    check(F(7 - 4) - 1 - a2 == F(4, 3),
          "R2: sum rule for an exact seven-call extension of this prefix leaves 4/3")


# ---------------------------------------------------------------------------
# AST Self-Audit: Zero floats in this file
# ---------------------------------------------------------------------------

def verify_no_floats():
    print("\n--- Self-Audit: Zero Float Literals or References ---")
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == "fl" + "oat":
            raise RuntimeError("Found floating literal in verifier")
        if isinstance(node, ast.Name) and node.id == "fl" + "oat":
            raise RuntimeError("Found floating builtin reference in verifier")
    check(True, "AST self-audit: zero floating-point literals or references")


def main():
    verify_no_floats()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_revision_2()
    print(f"\nALL {PASS_COUNT} EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
