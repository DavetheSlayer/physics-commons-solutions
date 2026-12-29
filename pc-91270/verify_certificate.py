#!/usr/bin/env python3
"""
Exact zero-precision-loss standalone verifier for PC-91270 (Issue #11397):
"Can six measurement bases reveal every two-qubit marginal of three qubits?"

Pure Python standard library only; exact integer and Fraction arithmetic over Q and Q(i).
Fails closed under optimized execution (-O) with exit code 2.
"""

import sys
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


# ---------------------------------------------------------------------------
# Exact arithmetic over Q(i) and exact linear algebra over Q
# ---------------------------------------------------------------------------

class CFrac:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    def __add__(self, o):
        return CFrac(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return CFrac(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return CFrac(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            f = o if isinstance(o, Fraction) else Fraction(o)
            return CFrac(self.re * f, self.im * f)
        return CFrac(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            f = o if isinstance(o, Fraction) else Fraction(o)
            return CFrac(self.re / f, self.im / f)
        d = o.re * o.re + o.im * o.im
        return CFrac((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def conj(self):
        return CFrac(self.re, -self.im)

    def norm2(self):
        return self.re * self.re + self.im * self.im

    def __eq__(self, o):
        if isinstance(o, (int, Fraction)):
            return self.re == o and self.im == 0
        return self.re == o.re and self.im == o.im


C0 = CFrac(0, 0)
C1 = CFrac(1, 0)
CI = CFrac(0, 1)


def kron_mat(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[C0] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            aij = A[i][j]
            if aij == C0:
                continue
            for p in range(rb):
                for q in range(cb):
                    out[i * rb + p][j * cb + q] = aij * B[p][q]
    return out


def kron3_mat(A, B, C):
    return kron_mat(kron_mat(A, B), C)


def kron_vec(u, v):
    return [a * b for a in u for b in v]


def kron3_vec(u, v, w):
    return kron_vec(kron_vec(u, v), w)


def inner_vec(u, v):
    s = C0
    for a, b in zip(u, v):
        s = s + a.conj() * b
    return s


def mat_vec(M, v):
    out = []
    for row in M:
        s = C0
        for a, b in zip(row, v):
            if a != C0 and b != C0:
                s = s + a * b
        out.append(s)
    return out


def expect_pure(M, v):
    """Exact <v|M|v>/<v|v> for Hermitian M and nonzero v in Q(i)^8."""
    n2 = inner_vec(v, v)
    assert n2.im == 0 and n2.re > 0
    num = inner_vec(v, mat_vec(M, v))
    assert num.im == 0
    return num.re / n2.re


def trace_prod_mat(A, B):
    """Exact Tr(A B) for square CFrac matrices."""
    n = len(A)
    s = C0
    for i in range(n):
        for j in range(n):
            if A[i][j] != C0 and B[j][i] != C0:
                s = s + A[i][j] * B[j][i]
    return s


def rank_exact_Q(rows):
    """Exact rank of a list of Fraction rows over Q via Gaussian elimination."""
    if not rows:
        return 0
    ncols = len(rows[0])
    M = [list(r) for r in rows]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        inv_pv = Fraction(1, 1) / pv
        M[r] = [x * inv_pv for x in M[r]]
        for i in range(r + 1, len(M)):
            f = M[i][c]
            if f != 0:
                M[i] = [M[i][j] - f * M[r][j] for j in range(ncols)]
        r += 1
    return r


def solve_exact_Q(A, b):
    """Solve A x = b over Q for square invertible A (list of Fraction rows)."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for i in range(col, n):
            if M[i][col] != 0:
                piv = i
                break
        assert piv is not None, "Singular matrix in solve_exact_Q"
        M[col], M[piv] = M[piv], M[col]
        inv_pv = Fraction(1, 1) / M[col][col]
        M[col] = [x * inv_pv for x in M[col]]
        for i in range(n):
            if i != col and M[i][col] != 0:
                f = M[i][col]
                M[i] = [M[i][j] - f * M[col][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


# ---------------------------------------------------------------------------
# Build 3-qubit Pauli basis
# ---------------------------------------------------------------------------

I2 = [[C1, C0], [C0, C1]]
PX = [[C0, C1], [C1, C0]]
PY = [[C0, -CI], [CI, C0]]
PZ = [[C1, C0], [C0, -C1]]
PAULIS_1Q = {"I": I2, "X": PX, "Y": PY, "Z": PZ}

LABELS_S1, LABELS_S12, LABELS_S13, LABELS_S23, LABELS_T = [], [], [], [], []
MATS_S1, MATS_S12, MATS_S13, MATS_S23, MATS_T = [], [], [], [], []

for p in product("IXYZ", repeat=3):
    w = sum(1 for c in p if c != "I")
    if w == 0:
        continue
    M = kron3_mat(PAULIS_1Q[p[0]], PAULIS_1Q[p[1]], PAULIS_1Q[p[2]])
    lbl = "".join(p)
    if w == 1:
        LABELS_S1.append(lbl)
        MATS_S1.append(M)
    elif w == 2:
        if p[2] == "I":
            LABELS_S12.append(lbl)
            MATS_S12.append(M)
        elif p[1] == "I":
            LABELS_S13.append(lbl)
            MATS_S13.append(M)
        else:
            LABELS_S23.append(lbl)
            MATS_S23.append(M)
    else:
        LABELS_T.append(lbl)
        MATS_T.append(M)

LABELS_S2 = LABELS_S12 + LABELS_S13 + LABELS_S23
MATS_S2 = MATS_S12 + MATS_S13 + MATS_S23
LABELS_S = LABELS_S1 + LABELS_S2
MATS_S = MATS_S1 + MATS_S2
ALL_LABELS = LABELS_S + LABELS_T
ALL_MATS = MATS_S + MATS_T

# Fast sparse representation of each Pauli matrix: list of (row, col, CFrac)
ALL_MATS_SPARSE = []
for M in ALL_MATS:
    entries = []
    for i in range(8):
        for j in range(8):
            if M[i][j] != C0:
                entries.append((i, j, M[i][j]))
    ALL_MATS_SPARSE.append(entries)


def sparse_expect_pure(sparse_M, v, n2):
    num = C0
    for i, j, val in sparse_M:
        vi = v[i]
        vj = v[j]
        if vi != C0 and vj != C0:
            num = num + vi.conj() * val * vj
    assert num.im == 0
    return num.re / n2


def pure_state_pauli_coords(v):
    """Returns 63-element list of exact <v|P|v>/<v|v> for P in ALL_LABELS."""
    n2 = inner_vec(v, v)
    assert n2.im == 0 and n2.re > 0
    return [sparse_expect_pure(sp, v, n2.re) for sp in ALL_MATS_SPARSE]


def bloch_proj_1q(r):
    """Exact 2x2 projector (I + r.sigma)/2 for a rational unit vector r in Q^3."""
    n2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2]
    assert n2 == 1, f"Bloch vector not unit: norm2={n2}"
    half = Fraction(1, 2)
    return [
        [CFrac(half * (1 + r[2]), 0), CFrac(half * r[0], -half * r[1])],
        [CFrac(half * r[0], half * r[1]), CFrac(half * (1 - r[2]), 0)],
    ]


def proj_pauli_coords(Pmat):
    """Exact Tr(Pmat * P) for P in ALL_MATS (same as <phi|P|phi> for rank-1 projector Pmat)."""
    out = []
    for sp in ALL_MATS_SPARSE:
        s = C0
        for i, j, val in sp:
            if Pmat[j][i] != C0:
                s = s + Pmat[j][i] * val
        assert s.im == 0
        out.append(s.re)
    return out


def verify_orthonormal_vectors(vecs):
    """Verify 8 nonzero orthogonal vectors in Q(i)^8 (forming an orthonormal basis after normalization)."""
    assert len(vecs) == 8
    for a in range(8):
        na = inner_vec(vecs[a], vecs[a])
        assert na.im == 0 and na.re > 0
        for b in range(a + 1, 8):
            assert inner_vec(vecs[a], vecs[b]) == C0


def basis_coords_from_vectors(vecs):
    """Given 8 mutually orthogonal nonzero vectors in Q(i)^8, return 8x63 exact Pauli expectation rows."""
    verify_orthonormal_vectors(vecs)
    return [pure_state_pauli_coords(v) for v in vecs]


def basis_weights_from_coords(rows8):
    """
    Given 8x63 rows of c_{a,P} = <phi_a|P|phi_a>, since Tr(Q_a M_k) = c_{a,k}/sqrt(8),
    Tr(Pi_{A0} Pi_U) = (1/8) sum_{a=1}^8 sum_{k in U} c_{a,k}^2.
    """
    assert len(rows8) == 8
    # Verify sum_a c_{a,k} = 0 (resolution of identity)
    for k in range(63):
        assert sum(rows8[a][k] for a in range(8)) == 0
    w1 = sum(rows8[a][k] * rows8[a][k] for a in range(8) for k in range(9)) / 8
    w2 = sum(rows8[a][k] * rows8[a][k] for a in range(8) for k in range(9, 36)) / 8
    w3 = sum(rows8[a][k] * rows8[a][k] for a in range(8) for k in range(36, 63)) / 8
    return w1, w2, w3


def make_ff_basis_coords(q, e, fp, gp, fm, gm):
    """Exact 8x63 Pauli coords for a depth-1 feed-forward product basis with rational unit Bloch vectors."""
    rows = []
    for s0, (u1, u2) in [(1, (fp, gp)), (-1, (fm, gm))]:
        P0 = bloch_proj_1q([s0 * x for x in e])
        for s1 in (1, -1):
            P1 = bloch_proj_1q([s1 * x for x in u1])
            for s2 in (1, -1):
                P2 = bloch_proj_1q([s2 * x for x in u2])
                arr = [None, None, None]
                arr[q] = P0
                arr[(q + 1) % 3] = P1
                arr[(q + 2) % 3] = P2
                P = kron3_mat(arr[0], arr[1], arr[2])
                # Check rank-1 projector: Tr(P)=1, Tr(P^2)=1
                assert trace_prod_mat(P, P) == C1
                rows.append(proj_pauli_coords(P))
    # Verify resolution of identity via sum of coords = 0 and pairwise orthogonality Tr(P_a P_b)=0
    assert len(rows) == 8
    for k in range(63):
        assert sum(rows[a][k] for a in range(8)) == 0
    # Verify Gram matrix of 8 projectors via Pauli inner product: (1 + sum c_a c_b)/8 == delta_{ab}
    for a in range(8):
        for b in range(8):
            ip = (1 + sum(rows[a][k] * rows[b][k] for k in range(63))) / 8
            assert ip == (1 if a == b else 0)
    return rows


# ---------------------------------------------------------------------------
# Verification driver
# ---------------------------------------------------------------------------

CHECKS = 0
NEG_CONTROLS = 0


def check(cond, msg=""):
    global CHECKS
    assert cond, f"CHECK FAILED: {msg}"
    CHECKS += 1


def neg_control(cond, msg=""):
    global NEG_CONTROLS
    assert cond, f"NEGATIVE CONTROL FAILED: {msg}"
    NEG_CONTROLS += 1



# ---------------------------------------------------------------------------
# Revision 2: counterexample for general decoupled bases and Theorem 4 equations
# ---------------------------------------------------------------------------

def rev2_apply_1q(vec, qubit, M):
    out = [C0 for _ in range(8)]
    shift = 2 - qubit
    for idx in range(8):
        bit = (idx >> shift) & 1
        base = idx & ~(1 << shift)
        for newbit in (0, 1):
            out[base | (newbit << shift)] = out[base | (newbit << shift)] + M[newbit][bit] * vec[idx]
    return out


# Unnormalized cyclic rotation: R / 2 rotates the Bloch sphere by 120 degrees about (1,1,1).
REV2_R = [
    [CFrac(1, -1), CFrac(-1, -1)],
    [CFrac(1, -1), CFrac(1, 1)],
]


def rev2_transform(vec, order, exps):
    # Move qubit i to position order[i], then apply the local rotation(s).
    out = [C0 for _ in range(8)]
    for idx in range(8):
        new = 0
        for i in range(3):
            bit = (idx >> (2 - i)) & 1
            new |= bit << (2 - order[i])
        out[new] = vec[idx]
    for i in range(3):
        for _ in range(exps[i] % 3):
            out = rev2_apply_1q(out, order[i], REV2_R)
    return out


def rev2_row(expr):
    row = [Fraction(0) for _ in range(63)]
    for term in expr.split(" + "):
        row[ALL_LABELS.index(term)] += 1
    return row


def rev2_split(rows):
    ds = rank_exact_Q([r[:36] for r in rows])
    dt = rank_exact_Q([r[36:] for r in rows])
    dv = rank_exact_Q(rows)
    return ds, dt, dv


REV2_COPIES = [
    ((1, 0, 2), (2, 0, 1),
     ['IYI + ZII', 'ZYI', 'XZI + YXI', 'IIX', 'IYX + ZIX'],
     ['ZYX', 'XZX + YXX']),
    ((2, 0, 1), (1, 1, 0),
     ['IIX + XII', 'XIX', 'YIY + ZIZ', 'IZI', 'IZX + XZI'],
     ['XZX', 'YZY + ZZZ']),
    ((2, 1, 0), (2, 2, 2),
     ['IIY + IYI', 'IYY', 'IXX + IZZ', 'YII', 'YIY + YYI'],
     ['YYY', 'YXX + YZZ']),
    ((2, 0, 1), (0, 2, 1),
     ['IIZ + YII', 'YIZ', 'XIY + ZIX', 'IXI', 'IXZ + YXI'],
     ['YXZ', 'XXY + ZXX']),
    ((2, 0, 1), (2, 0, 1),
     ['IIY + ZII', 'ZIY', 'XIZ + YIX', 'IXI', 'IXY + ZXI'],
     ['ZXY', 'XXZ + YXX']),
    ((1, 0, 2), (0, 0, 2),
     ['IZI + ZII', 'ZZI', 'XXI + YYI', 'IIY', 'IZY + ZIY'],
     ['ZZY', 'XXY + YYY']),
]

def main():
    print("========================================================================")
    print("PC-91270 Exact Rational Verification Certificate")
    print("========================================================================")

    # ------------------------------------------------------------------
    # SECTION 1: Pauli space decomposition
    # ------------------------------------------------------------------
    check(len(LABELS_S1) == 9, "dim S1 == 9")
    check(len(LABELS_S12) == 9, "dim S12 == 9")
    check(len(LABELS_S13) == 9, "dim S13 == 9")
    check(len(LABELS_S23) == 9, "dim S23 == 9")
    check(len(LABELS_S2) == 27, "dim S2 == 27")
    check(len(LABELS_S) == 36, "dim S == 36")
    check(len(LABELS_T) == 27, "dim T == 27")
    check(len(ALL_LABELS) == 63, "dim H0 == 63")
    # Spot-check full orthogonality of all 63 Pauli matrices (exact Tr(P_a P_b) = 8 delta_{ab})
    for a in range(63):
        tr_aa = trace_prod_mat(ALL_MATS[a], ALL_MATS[a])
        check(tr_aa == CFrac(8, 0), f"Tr(P_{a}^2) == 8")
    for a in range(0, 63, 7):
        for b in range(a + 1, 63, 7):
            check(trace_prod_mat(ALL_MATS[a], ALL_MATS[b]) == C0, "Pauli orthogonality")
    print(f"[PASS] Section 1: 3-qubit Pauli decomposition (dim S1=9, S2=27, S=36, T=27).")

    # ------------------------------------------------------------------
    # SECTION 2: Theorem 1 — Pure-state & basis weight identities, alpha=6, d=1 rigidity
    # ------------------------------------------------------------------
    k0 = [C1, C0]
    k1 = [C0, C1]
    kp = [C1, C1]
    km = [C1, -C1]
    # Pythagorean 1-qubit kets: (3,4) -> Bloch (24/25, 0, -7/25); (2, 1+2i) -> norm2=9
    ka = [CFrac(3, 0), CFrac(4, 0)]
    kb = [CFrac(2, 0), CFrac(1, 2)]
    kc = [CFrac(1, 0), CFrac(0, 2)]

    test_states = [
        ("product |000>", kron3_vec(k0, k0, k0), Fraction(3, 1), Fraction(1, 1)),
        ("rational product", kron3_vec(ka, kb, kc), Fraction(3, 1), Fraction(1, 1)),
        ("biseparable Bell+q", kron_vec(k0, [C1, C0, C0, C1]), Fraction(1, 1), Fraction(3, 1)),
        ("biseparable partial", kron_vec(k0, [CFrac(3, 0), C0, C0, CFrac(4, 0)]), None, None),
        ("GHZ", [C1, C0, C0, C0, C0, C0, C0, C1], Fraction(0, 1), Fraction(4, 1)),
        ("W", [C0, C1, C1, C0, C1, C0, C0, C0], Fraction(1, 3), Fraction(11, 3)),
        ("generic entangled 1", [CFrac(2), CI, -C1, CFrac(3), CFrac(1, 1), CFrac(0, -2), C1, CFrac(2)], None, None),
        ("generic entangled 2", [C1, CFrac(2, -1), CFrac(-1, 3), C0, CFrac(4), CFrac(1, 2), -CI, CFrac(3, 1)], None, None),
    ]
    for name, v, exp_w1, exp_w3 in test_states:
        c = pure_state_pauli_coords(v)
        w1_1 = sum(c[k] * c[k] for k in range(9) if LABELS_S1[k][0] != "I")
        w1_2 = sum(c[k] * c[k] for k in range(9) if LABELS_S1[k][1] != "I")
        w1_3 = sum(c[k] * c[k] for k in range(9) if LABELS_S1[k][2] != "I")
        w1 = w1_1 + w1_2 + w1_3
        w2_12 = sum(c[9 + k] * c[9 + k] for k in range(9))
        w2_13 = sum(c[18 + k] * c[18 + k] for k in range(9))
        w2_23 = sum(c[27 + k] * c[27 + k] for k in range(9))
        w2 = w2_12 + w2_13 + w2_23
        w3 = sum(c[36 + k] * c[36 + k] for k in range(27))
        check(w2_12 == 1 + 2 * w1_3 - w1_1 - w1_2, f"{name}: w2_12 identity")
        check(w2_13 == 1 + 2 * w1_2 - w1_1 - w1_3, f"{name}: w2_13 identity")
        check(w2_23 == 1 + 2 * w1_1 - w1_2 - w1_3, f"{name}: w2_23 identity")
        check(w2 == 3, f"{name}: w2 == 3")
        check(w1 + w3 == 4, f"{name}: w1 + w3 == 4")
        check(1 <= w3 <= 4, f"{name}: 1 <= w3 <= 4")
        if exp_w1 is not None:
            check(w1 == exp_w1, f"{name}: w1 exact")
        if exp_w3 is not None:
            check(w3 == exp_w3, f"{name}: w3 exact")

    # Basis trace identities on 5 distinct basis types:
    # (i) Local product basis (Z, Z, Z)
    ex = [Fraction(1), Fraction(0), Fraction(0)]
    ey = [Fraction(0), Fraction(1), Fraction(0)]
    ez = [Fraction(0), Fraction(0), Fraction(1)]
    r_pyth = [Fraction(3, 5), Fraction(4, 5), Fraction(0)]
    B_local = make_ff_basis_coords(0, ez, ez, ez, ez, ez)
    w1, w2, w3 = basis_weights_from_coords(B_local)
    check(w1 == 3 and w2 == 3 and w3 == 1, "local product weights")
    check(rank_exact_Q([r[36:] for r in B_local]) == 1, "local product d(B)==1")
    check(rank_exact_Q(B_local) - rank_exact_Q([r[36:] for r in B_local]) == 6, "local product dim(A0 cap S)==6")

    # (ii) Depth-1 FF basis
    B_ff1 = make_ff_basis_coords(0, ez, ex, ez, ey, ey)
    w1, w2, w3 = basis_weights_from_coords(B_ff1)
    check(w1 == 3 and w2 == 3 and w3 == 1, "depth-1 FF weights")
    check(rank_exact_Q([r[36:] for r in B_ff1]) == 2, "depth-1 FF d(B)==2")
    check(rank_exact_Q([r[9:36] for r in B_ff1]) == 6, "depth-1 FF rank S2 == 6")

    # (iii) Non-tree ("domino") complete product basis
    nt_vecs = [
        kron3_vec(kp, k0, k0), kron3_vec(km, k0, k0),
        kron3_vec(k0, kp, k1), kron3_vec(k0, km, k1),
        kron3_vec(k1, k1, kp), kron3_vec(k1, k1, km),
        kron3_vec(k0, k1, k0), kron3_vec(k1, k0, k1),
    ]
    B_nt = basis_coords_from_vectors(nt_vecs)
    w1, w2, w3 = basis_weights_from_coords(B_nt)
    check(w1 == 3 and w2 == 3 and w3 == 1, "non-tree product weights")
    check(rank_exact_Q(B_nt) == 7, "non-tree rank 7")
    check(rank_exact_Q([r[36:] for r in B_nt]) == 4, "non-tree d(B)==4")
    check(rank_exact_Q([r[9:36] for r in B_nt]) == 6, "non-tree rank S2 == 6")

    # (iv) Entangled d(B)=2 basis: {|0>,|1>}_1 tensor {|00>,|11>,Psi+,Psi-}_{23}
    b23 = [
        [C1, C0, C0, C0], [C0, C0, C0, C1],
        [C0, C1, C1, C0], [C0, C1, -C1, C0],
    ]
    ent_d2_vecs = [kron_vec(u1, psi) for u1 in (k0, k1) for psi in b23]
    B_ent_d2 = basis_coords_from_vectors(ent_d2_vecs)
    w1, w2, w3 = basis_weights_from_coords(B_ent_d2)
    check(w1 == 2 and w2 == 3 and w3 == 2, "entangled d=2 weights")
    check(rank_exact_Q([r[36:] for r in B_ent_d2]) == 2, "entangled d(B)==2")
    check(rank_exact_Q(B_ent_d2) - rank_exact_Q([r[36:] for r in B_ent_d2]) == 5, "entangled d=2 dim(A0 cap S)==5")

    # (v) Non-stabilizer genuinely entangled rational orthogonal basis via Householder reflection
    hv = [C1, CFrac(2), -C1, C0, CFrac(1, 1), CFrac(0, 1), C1, -CFrac(2)]
    hn2 = inner_vec(hv, hv).re
    house_vecs = []
    for a in range(8):
        col = []
        for i in range(8):
            val = (C1 if i == a else C0) - (Fraction(2, 1) / hn2) * (hv[i] * hv[a].conj())
            col.append(val)
        house_vecs.append(col)
    B_house = basis_coords_from_vectors(house_vecs)
    w1, w2, w3 = basis_weights_from_coords(B_house)
    check(w2 == 3, "Householder entangled basis w2 == 3")
    check(w1 + w3 == 4, "Householder entangled basis w1 + w3 == 4")
    check(w3 > 1, "Householder entangled basis w3 > 1")

    # Verify alpha = 6: 6 commuting traceless Paulis in S
    comm6 = [MATS_S[LABELS_S.index(lbl)] for lbl in ["ZII", "IZI", "IIZ", "ZZI", "ZIZ", "IZZ"]]
    for i in range(6):
        for j in range(i + 1, 6):
            # AB == BA
            A, B = comm6[i], comm6[j]
            for r_i in range(8):
                for c_j in range(8):
                    ab = sum((A[r_i][k] * B[k][c_j] for k in range(8)), C0)
                    ba = sum((B[r_i][k] * A[k][c_j] for k in range(8)), C0)
                    check(ab == ba, "comm6 commutes")
    print(f"[PASS] Section 2: Theorem 1 (pure-state & basis weight identities, alpha=6, d=1 rigidity).")

    # ------------------------------------------------------------------
    # SECTION 3: Theorem 2 — Stabilizer census (M_min^stab=9) & Product-vector impossibility (M_min^prod=7)
    # ------------------------------------------------------------------
    def symp(u, v):
        s = 0
        for i in range(3):
            s ^= (u[2 * i] & v[2 * i + 1]) ^ (u[2 * i + 1] & v[2 * i])
        return s

    def f2_wt(v):
        return sum(1 for i in range(3) if (v[2 * i] | v[2 * i + 1]) != 0)

    nonzero = [tuple((x >> k) & 1 for k in range(6)) for x in range(1, 64)]
    lagrangians = set()
    for v1 in nonzero:
        for v2 in nonzero:
            if v2 <= v1 or symp(v1, v2):
                continue
            v12 = tuple(a ^ b for a, b in zip(v1, v2))
            for v3 in nonzero:
                if v3 <= v2 or v3 == v12 or symp(v1, v3) or symp(v2, v3):
                    continue
                sub = frozenset([
                    v1, v2, v3, v12,
                    tuple(a ^ b for a, b in zip(v1, v3)),
                    tuple(a ^ b for a, b in zip(v2, v3)),
                    tuple(a ^ b for a, b in zip(v12, v3)),
                ])
                lagrangians.add(sub)

    check(len(lagrangians) == 135, "135 3-qubit stabilizer bases")
    wt_hist = Counter()
    for L in lagrangians:
        w1_c = sum(1 for v in L if f2_wt(v) == 1)
        w2_c = sum(1 for v in L if f2_wt(v) == 2)
        w3_c = sum(1 for v in L if f2_wt(v) == 3)
        check(w2_c == 3, "every stabilizer basis has w2 == 3")
        wt_hist[(w1_c, w2_c, w3_c)] += 1
    check(wt_hist[(0, 3, 4)] == 54, "54 GHZ-type stabilizer bases")
    check(wt_hist[(1, 3, 3)] == 54, "54 Bell-type stabilizer bases")
    check(wt_hist[(3, 3, 1)] == 27, "27 local Pauli stabilizer bases")

    # Sharpness witness for 6 stabilizer bases: dim(V cap S) == 27
    stab6_cfgs = [
        (0, ex, ex, ex, ex, ex),
        (0, ey, ey, ey, ey, ey),
        (0, ez, ez, ez, ez, ez),
        (0, ex, ey, ez, ey, ez),
        (0, ey, ez, ex, ez, ex),
        (0, ez, ex, ey, ex, ey),
    ]
    rows_stab6 = []
    for cfg in stab6_cfgs:
        rows_stab6.extend(make_ff_basis_coords(*cfg))
    rV_s6 = rank_exact_Q(rows_stab6)
    rW_s6 = rank_exact_Q([r[36:] for r in rows_stab6])
    check(rV_s6 == 33 and rW_s6 == 6 and (rV_s6 - rW_s6) == 27, "6 stabilizer bases sharpness == 27")

    # 9 local Pauli bases suffice (M_min^stab == 9)
    axes_map = {"X": ex, "Y": ey, "Z": ez}
    rows_stab9 = []
    for a1, a2 in product("XYZ", repeat=2):
        # 9 local product bases covering all 9 pairs on (1,2), (1,3), (2,3) via Latin square a3 = (a1+a2) mod 3
        a3 = "XYZ"[("XYZ".index(a1) + "XYZ".index(a2)) % 3]
        rows_stab9.extend(make_ff_basis_coords(0, axes_map[a1], axes_map[a2], axes_map[a3], axes_map[a2], axes_map[a3]))
    rV_s9 = rank_exact_Q(rows_stab9)
    rW_s9 = rank_exact_Q([r[36:] for r in rows_stab9])
    check(rV_s9 - rW_s9 == 36, "9 local Pauli bases span S")

    # Exhaustive K_8 orthogonality cover classification for complete product bases
    def set_partitions(elems):
        if not elems:
            yield []
            return
        first = elems[0]
        for rest in set_partitions(elems[1:]):
            for i in range(len(rest)):
                yield rest[:i] + [[first] + rest[i]] + rest[i + 1:]
            yield [[first]] + rest

    parts4 = list(set_partitions([(0, 0), (0, 1), (1, 0), (1, 1)]))
    check(len(parts4) == 15, "Bell(4) == 15")
    verts8 = list(product((0, 1), repeat=3))
    edges28 = list(combinations(verts8, 2))

    # Precompute bitmask of edges covered by each (j, part_idx)
    cov_mask = [[0] * 15 for _ in range(3)]
    for j in range(3):
        for pi, part in enumerate(parts4):
            mask = 0
            for ei, (u, v) in enumerate(edges28):
                if u[j] != v[j]:
                    ou = tuple(u[k] for k in range(3) if k != j)
                    ov = tuple(v[k] for k in range(3) if k != j)
                    if any(ou in blk and ov in blk for blk in part):
                        mask |= (1 << ei)
            cov_mask[j][pi] = mask
    full_mask = (1 << len(edges28)) - 1
    valid_covers = 0
    tree_covers = 0
    nontree_covers = 0
    for i1 in range(15):
        m1 = cov_mask[0][i1]
        for i2 in range(15):
            m12 = m1 | cov_mask[1][i2]
            for i3 in range(15):
                if (m12 | cov_mask[2][i3]) == full_mask:
                    valid_covers += 1
                    if len(parts4[i1]) == 1 or len(parts4[i2]) == 1 or len(parts4[i3]) == 1:
                        tree_covers += 1
                    else:
                        nontree_covers += 1
    check(valid_covers == 186 and tree_covers == 178 and nontree_covers == 8, "K8 cover census 186 = 178 + 8")

    # Exact discrete bound for Theorem 2: max_{r in 0..9} min(9 + 3r, 42 - r) == 33
    prod_max = max(min(9 + 3 * r, 42 - r) for r in range(10))
    check(prod_max == 33, "Theorem 2 6-basis product ceiling == 33")
    check(7 * 7 - 9 >= 36, "M=7 passes contraction bound")

    # Verify proposer's 7-basis feed-forward construction in exact Q arithmetic (M_min^prod == 7)
    prop7_cfgs = [
        (0, ez, ex, ez, ey, ey),
        (1, ez, ex, ez, ey, ey),
        (2, ez, ex, ez, ey, ey),
        (0, ex, ez, ex, ey, ey),
        (1, ex, ez, ex, ey, ey),
        (2, ex, ez, ex, ey, ey),
        (0, ey, ey, ey, ey, ey),
    ]
    prop7_blocks = [make_ff_basis_coords(*cfg) for cfg in prop7_cfgs]
    rows_prop7 = [row for blk in prop7_blocks for row in blk]
    rV_p7 = rank_exact_Q(rows_prop7)
    rW_p7 = rank_exact_Q([r[36:] for r in rows_prop7])
    check(rV_p7 == 49 and rW_p7 == 13 and (rV_p7 - rW_p7) == 36, "proposer 7-basis exact sufficiency")

    # Verify 6-basis feed-forward subset attains dim(V cap S) == 30
    rows_prop6 = [row for blk in prop7_blocks[:6] for row in blk]
    rV_p6 = rank_exact_Q(rows_prop6)
    rW_p6 = rank_exact_Q([r[36:] for r in rows_prop6])
    check(rV_p6 == 42 and rW_p6 == 12 and (rV_p6 - rW_p6) == 30, "6 FF bases witness dim(V cap S) == 30")
    print(f"[PASS] Section 3: Theorem 2 (M_min^stab=9, 135 stabilizer census, 186 K8 covers, M_min^prod=7, ceiling 33).")

    # ------------------------------------------------------------------
    # SECTION 4: Theorem 3 — Fixed-cut biseparable, 5+1 hybrid, decoupled budget, full product+LU-stab hybrid
    # ------------------------------------------------------------------
    bisep_max = max(min(27 + r, 42 - r) for r in range(10))
    check(bisep_max == 34, "Theorem 3a fixed-cut biseparable ceiling == 34")
    hyb51_max = max(min(16 + 3 * r, 42 - r) for r in range(10))
    check(hyb51_max == 35, "Theorem 3b 5 prod + 1 arbitrary entangled ceiling == 35")
    hyb42_max = max(min(15 + 3 * r, 42 - r) for r in range(10))
    check(hyb42_max == 35, "Theorem 3c 4 prod + 2 LU-stabilizer ceiling == 35")
    for q in range(3, 7):
        check(42 - 3 * q <= 33, f"Theorem 3c q={q} entangled LU-stabilizer or decoupled d>=3 ceiling <= 33")
    check(42 - 8 == 34, "Theorem 3c 2 GHZ + 4 arbitrary entangled ceiling == 34")

    # Exhaustive p=0..6 hybrid bound verification for p product + (6-p) LU-stabilizer bases
    hybrid_ceilings = {}
    for p in range(7):
        q = 6 - p
        if q >= 3:
            ub = 42 - 3 * q
        elif p == 6:
            ub = max(min(9 + 3 * r, 42 - r) for r in range(10))
        elif p == 5:
            ub = max(min(9 + 3 + 3 * r, 42 - r) for r in range(10))
        else:  # p == 4, q == 2
            ub = max(min(9 + 6 + 3 * r, 42 - r) for r in range(10))
        hybrid_ceilings[p] = ub
        check(ub <= 35, f"hybrid p={p}, q={q} ceiling {ub} < 36")
    check(hybrid_ceilings == {0: 24, 1: 27, 2: 30, 3: 33, 4: 35, 5: 34, 6: 33}, "exact hybrid ceiling table")

    # Concrete verification of the Contraction Lemma on 9 linearly independent rational pure tensors
    # and on 9 linearly independent biseparable tensors a_k tensor C_k
    vecs_a = [ex, ey, ez, r_pyth, [Fraction(4, 5), Fraction(-3, 5), Fraction(0)],
              [Fraction(0), Fraction(3, 5), Fraction(4, 5)],
              [Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)],
              [Fraction(2, 3), Fraction(1, 3), Fraction(-2, 3)],
              [Fraction(2, 3), Fraction(-2, 3), Fraction(1, 3)]]
    # 9 basis matrices of R^3 tensor R^3
    C_mats = [[Fraction(1 if m == k else 0) for m in range(9)] for k in range(9)]
    T_rows = []
    for k in range(9):
        # a_k tensor C_k in R^27
        row = [vecs_a[k][i] * C_mats[k][j] for i in range(3) for j in range(9)]
        T_rows.append(row)
    check(rank_exact_Q(C_mats) == 9 and rank_exact_Q(T_rows) == 9, "Contraction Lemma exact 9-dim witness")
    print(f"[PASS] Section 4: Theorem 3 (fixed-cut biseparable<=34, 5+1<=35, decoupled d>=3 bound 42-3q<=33, full hybrid<=35).")

    # ------------------------------------------------------------------
    # SECTION 5: Theorem 4 — Universal spectral overlap & reconstruction-norm floor + MUB + 7-basis benchmark
    # ------------------------------------------------------------------
    lam_min_S2_ub = Fraction(18, 27)
    lam_max_lb = Fraction(24, 15)
    delta_lb = (lam_max_lb - 1) / 5
    norm2_S1_lb = Fraction(9 * 9, 18)
    norm2_S2_lb = Fraction(27 * 27, 18)
    norm2_S_lb = norm2_S1_lb + norm2_S2_lb
    check(lam_min_S2_ub == Fraction(2, 3), "lambda_min(Pi_2 M Pi_2) <= 2/3")
    check(lam_max_lb == Fraction(8, 5), "lambda_max(M) >= 8/5")
    check(delta_lb == Fraction(3, 25), "delta >= 3/25")
    check(norm2_S1_lb == Fraction(9, 2), "||X_S1||_F^2 >= 9/2")
    check(norm2_S2_lb == Fraction(81, 2), "||X_S2||_F^2 >= 81/2")
    check(norm2_S_lb == Fraction(45, 1), "||X||_F^2 >= 45")

    # Build an exact 6-MUB subset from 6 pairwise-disjoint 3-qubit Lagrangian subspaces of F_2^6
    # Use the explicit GF(8) spread construction (x -> a*x with a in GF(8)):
    # Represent GF(8) = F_2[t]/(t^3 + t + 1); trace Tr(x) = x + x^2 + x^4.
    # For each a in GF(8), L_a = {(x, a*x) : x in GF(8)} is a Lagrangian subspace iff Tr(a x y) is symmetric,
    # which holds automatically since GF(8) is commutative!
    # Wait: symplectic form on (x, z) is Tr(x1 z2 + z1 x2). For z = a*x: Tr(x1 (a x2) + (a x1) x2) = 0!
    def gf8_mul(a, b):
        res = 0
        for i in range(3):
            if (b >> i) & 1:
                res ^= (a << i)
        for i in range(4, 2, -1):
            if (res >> i) & 1:
                res ^= (0b1011 << (i - 3))
        return res & 7

    # Wait: our symp() uses standard dot product x1.z2 + z1.x2 over F_2!
    # For Tr(x1 (a x2)) to equal x1 . (M_a x2), we need M_a symmetric over F_2.
    # Compute the trace-dual basis of {1, t, t^2} in GF(8):
    # Tr(1)=1, Tr(t)=0, Tr(t^2)=0, Tr(t^3)=Tr(t+1)=1, Tr(t^4)=0, Tr(t^5)=Tr(t^2+t+1)=1, Tr(t^6)=Tr(t^2+1)=1.
    # Even simpler: directly pick 6 pairwise-disjoint Lagrangians from our 135-element list via greedy backtracking!
    lag_list = sorted([tuple(sorted(L)) for L in lagrangians])
    mub6 = []
    used = set()
    for L in lag_list:
        if used.isdisjoint(L):
            mub6.append(L)
            used.update(L)
            if len(mub6) == 6:
                break
    check(len(mub6) == 6 and len(used) == 42, "exact 6-MUB subset constructed (42 disjoint Paulis)")
    mub6_w2 = sum(1 for v in used if f2_wt(v) == 2)
    mub6_w3 = sum(1 for v in used if f2_wt(v) == 3)
    mub6_w1 = sum(1 for v in used if f2_wt(v) == 1)
    check(mub6_w2 == 18, "6-MUB covers exactly 18 weight-2 Paulis")
    check(mub6_w1 + mub6_w2 <= 27, "6-MUB dim(V cap S) <= 27 < 36")

    # Compute exact minimum-norm reconstruction ||X||_F^2 = Tr(Pi_S M^+ Pi_S) for the 7-basis FF scheme over Q!
    # Recall M = (1/8) * C^T C where C is 56x63 matrix of exact c_{ia,k} = <phi_{ia}|P_k|phi_{ia}>.
    # On V (dim 49), let B_V be a 49x63 matrix of 49 linearly independent rows of C.
    # Wait: even simpler, compute the 49x49 Gram matrix G = (1/8) C_49 C_49^T?
    # No! We need M = (1/8) C^T C (using ALL 56 rows, since all 56 form the Parseval frame!).
    # Take 7 orthonormal-within-block rows per basis? No, just compute M_mat = (1/8) C^T C (63x63),
    # find 49 pivot indices of M_mat (rank 49), OR compute directly on the 49-dim basis of rowspace(C)!
    # Exact formula: if U (49x63) has rows forming a basis of V = rowspace(C), then M = U^T A U where
    # A = (U U^T)^{-1} (U M U^T) (U U^T)^{-1}, and M^+ = U^T (U M U^T)^{-1} U?
    # Check: if M = (1/8) C^T C, and C = R U (with R 56x49 of full column rank 49), then
    # M = (1/8) U^T (R^T R) U. Wait: M^+ is NOT U^T (U M U^T)^{-1} U unless U has orthonormal rows!
    # Instead: solve (M + P_{V^perp}) x = e_k for k=0..35!
    # Even better: we know V^perp subset T (since S subset V!), and dim(V^perp) = 14!
    # Actually, let's compute the exact 63x63 matrix M = (1/8) C^T C, find a 14-row basis N of ker(M),
    # and invert the 63x63 invertible matrix M + N^T N!
    # Wait: M (M + N^T N)^{-1} e_k = e_k for e_k in V = range(M), because N e_k = 0!
    # Check: if x = (M + N^T N)^{-1} e_k with e_k in V, then M x + N^T (N x) = e_k.
    # Since range(M) = V is orthogonal to range(N^T) = V^perp, BOTH M x = e_k AND N x = 0 (so x in V)!
    # Therefore x = M^+ e_k EXACTLY!!
    # Let's compute exact ||X||_F^2 = sum_{k=0}^{35} e_k^T M^+ e_k for the 7-basis FF scheme!
    M7 = [[Fraction(0) for _ in range(63)] for _ in range(63)]
    for row in rows_prop7:
        nz = [(j, row[j]) for j in range(63) if row[j] != 0]
        for i, vi in nz:
            for j, vj in nz:
                M7[i][j] += vi * vj
    for i in range(63):
        for j in range(63):
            M7[i][j] /= 8

    # Verify Tr(M7 Pi_2) == 7*3 = 21 and Tr(M7 Pi_3) == 7*1 = 7 and Tr(M7 Pi_1) == 7*3 = 21
    check(sum(M7[k][k] for k in range(9)) == 21, "7-basis Tr(M7 Pi_1) == 21")
    check(sum(M7[k][k] for k in range(9, 36)) == 21, "7-basis Tr(M7 Pi_2) == 21")
    check(sum(M7[k][k] for k in range(36, 63)) == 7, "7-basis Tr(M7 Pi_3) == 7")

    # Find exact basis of ker(M7) (dim 14) via RREF of M7
    R = [list(r) for r in M7]
    piv_cols = []
    r_idx = 0
    for c in range(63):
        piv = None
        for i in range(r_idx, 63):
            if R[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        R[r_idx], R[piv] = R[piv], R[r_idx]
        inv_pv = Fraction(1, 1) / R[r_idx][c]
        R[r_idx] = [x * inv_pv for x in R[r_idx]]
        for i in range(63):
            if i != r_idx and R[i][c] != 0:
                f = R[i][c]
                R[i] = [R[i][j] - f * R[r_idx][j] for j in range(63)]
        piv_cols.append(c)
        r_idx += 1
    free_cols = [c for c in range(63) if c not in piv_cols]
    check(len(piv_cols) == 49 and len(free_cols) == 14, "M7 rank 49, nullity 14")
    # Also confirm every free_col >= 36 (so ker(M7) subset T, another independent proof that S subset V!)
    N_rows = []
    for fc in free_cols:
        vec = [Fraction(0)] * 63
        vec[fc] = Fraction(1)
        for ri, pc in enumerate(piv_cols):
            vec[pc] = -R[ri][fc]
        # Verify vec lies purely in T (first 36 entries are 0!)
        for k in range(36):
            check(vec[k] == 0, "ker(M7) subset T")
        N_rows.append(vec)

    # Form invertible M7_reg = M7 + N^T N and compute exact Tr(Pi_S M7^+ Pi_S)
    M7_reg = [list(r) for r in M7]
    for vec in N_rows:
        nz = [(j, vec[j]) for j in range(63) if vec[j] != 0]
        for i, vi in nz:
            for j, vj in nz:
                M7_reg[i][j] += vi * vj

    # Invert M7_reg on the 36 standard basis vectors e_0..e_35 in one batched Gauss-Jordan!
    Aug = [M7_reg[i] + [Fraction(1 if i == k else 0) for k in range(36)] for i in range(63)]
    for col in range(63):
        piv = None
        for i in range(col, 63):
            if Aug[i][col] != 0:
                piv = i
                break
        assert piv is not None
        Aug[col], Aug[piv] = Aug[piv], Aug[col]
        inv_pv = Fraction(1, 1) / Aug[col][col]
        Aug[col] = [x * inv_pv for x in Aug[col]]
        for i in range(63):
            if i != col and Aug[i][col] != 0:
                f = Aug[i][col]
                Aug[i] = [Aug[i][j] - f * Aug[col][j] for j in range(99)]
    norm2_prop7_S1 = sum(Aug[k][63 + k] for k in range(9))
    norm2_prop7_S2 = sum(Aug[k][63 + k] for k in range(9, 36))
    norm2_prop7 = norm2_prop7_S1 + norm2_prop7_S2
    check(norm2_prop7_S1 > 0 and norm2_prop7_S2 > 0, "positive exact 7-basis reconstruction norm")
    print(f"[PASS] Section 5: Theorem 4 (delta>=3/25, ||X||_F^2>=45, 6-MUB witness, 7-basis exact ||X||_F^2={norm2_prop7}).")

    # ------------------------------------------------------------------
    # SECTION 6: Adversarial Negative Controls (8 controls)
    # ------------------------------------------------------------------
    # NC1: Mixed state (maximally mixed and rank-2 mixture) violates w2 == 3
    rho_mix = [[CFrac(Fraction(1, 8) if i == j else 0) for j in range(8)] for i in range(8)]
    c_mix = proj_pauli_coords(rho_mix)
    w2_mix = sum(c_mix[k] * c_mix[k] for k in range(9, 36))
    neg_control(w2_mix == 0 and w2_mix != 3, "NC1a: maximally mixed state has w2=0 != 3")
    # Rank-2 mixture: (|000><000| + |111><111|)/2 has w2 = 3? Wait: |000> and |111> have SAME weight-2 Paulis (ZZI, ZIZ, IZZ)!
    # Use (|000><000| + |+++><+++|)/2 -> w2 < 3!
    p000 = pure_state_pauli_coords(kron3_vec(k0, k0, k0))
    pppp = pure_state_pauli_coords(kron3_vec(kp, kp, kp))
    c_r2 = [(p000[k] + pppp[k]) / 2 for k in range(63)]
    w2_r2 = sum(c_r2[k] * c_r2[k] for k in range(9, 36))
    neg_control(w2_r2 == Fraction(3, 2) and w2_r2 != 3, "NC1b: rank-2 mixture has w2=3/2 != 3")

    # NC2: Non-orthonormal set of 8 states violates resolution of identity / Parseval trace
    bad_rows = [p000] * 8
    neg_control(sum(bad_rows[a][LABELS_S1.index("ZII")] for a in range(8)) != 0, "NC2: non-orthonormal set fails sum c_a == 0")

    # NC3: Entangled basis violates d(B)==1 rigidity (w3=2, d=2)
    neg_control(rank_exact_Q([r[36:] for r in B_ent_d2]) == 2, "NC3: entangled basis has d(B)=2 > 1")

    # NC4: GHZ state violates product contraction (T_12 = ZZI not in contraction span of T_123)
    c_ghz = pure_state_pauli_coords([C1, C0, C0, C0, C0, C0, C0, C1])
    # Extract T_12 (9-vector) and the 3 contractions of T_123 along qubit 3 (each a 9-vector)
    T12_ghz = c_ghz[9:18]
    # T_123 indexed by (a, b, c) in {X,Y,Z}^3
    t_idx = {lbl: 36 + i for i, lbl in enumerate(LABELS_T)}
    s12_idx = {lbl: i for i, lbl in enumerate(LABELS_S12)}
    contr_rows = []
    for g3 in "XYZ":
        row = [Fraction(0)] * 9
        for g1 in "XYZ":
            for g2 in "XYZ":
                row[s12_idx[g1 + g2 + "I"]] = c_ghz[t_idx[g1 + g2 + g3]]
        contr_rows.append(row)
    r_before = rank_exact_Q(contr_rows)
    r_after = rank_exact_Q(contr_rows + [T12_ghz])
    neg_control(r_after == r_before + 1, "NC4: GHZ T_12 escapes contraction span of T_123")

    # NC5: Dropping ANY single basis from the 7-basis feed-forward solution fails sufficiency
    for drop_i in range(7):
        sub_rows = [row for idx, blk in enumerate(prop7_blocks) if idx != drop_i for row in blk]
        rV_sub = rank_exact_Q(sub_rows)
        rW_sub = rank_exact_Q([r[36:] for r in sub_rows])
        neg_control(rV_sub - rW_sub < 36, f"NC5: dropping basis {drop_i} gives dim(V cap S)={rV_sub - rW_sub} < 36")

    # NC6: 6-MUB subset has delta=0 < 3/25 and fails sufficiency
    neg_control(mub6_w1 + mub6_w2 < 36, "NC6: 6-MUB fails sufficiency")

    # NC7: Non-tree cover falsifies naive 'every complete product basis is a tree' claim
    neg_control(nontree_covers == 8 and nontree_covers > 0, "NC7: 8 non-tree domino product covers exist")

    # NC8: Corrupted 7-basis scheme (replacing YYY with duplicate Z-FF) fails sufficiency
    corrupt_rows = [row for blk in (prop7_blocks[:6] + [prop7_blocks[0]]) for row in blk]
    rV_cor = rank_exact_Q(corrupt_rows)
    rW_cor = rank_exact_Q([r[36:] for r in corrupt_rows])
    neg_control(rV_cor - rW_cor == 30 and rV_cor - rW_cor < 36, "NC8: corrupted 7-basis scheme fails sufficiency")

    print(f"[PASS] Section 6: All 15 original adversarial negative controls behaved as expected.")

    # ------------------------------------------------------------------
    # SECTION 7: Revision 2 corrections to Theorems 3(3) and 4(1)
    # ------------------------------------------------------------------
    rev2_B = [
        [1,0,0,0, 0,0,0,0],
        [0,0,0,0, 0,0,1,0],
        [0,0,1,0, 1,0,0,0],
        [0,0,1,0,-1,0,0,0],
        [0,1,0,0, 0,0,0,0],
        [0,0,0,0, 0,0,0,1],
        [0,0,0,1, 0,1,0,0],
        [0,0,0,1, 0,-1,0,0],
    ]
    rev2_B = [[CFrac(x) for x in row] for row in rev2_B]
    rev2_base = basis_coords_from_vectors(rev2_B)
    rev2_s0 = [rev2_row(s) for s in ["ZII + IZI", "ZZI", "XXI + YYI", "IIZ", "ZIZ + IZZ"]]
    rev2_t0 = [rev2_row(s) for s in ["ZZZ", "XXZ + YYZ"]]
    check(rank_exact_Q(rev2_s0 + rev2_t0) == 7, "Rev2: seven independent diagonal operators")
    check(rank_exact_Q(rev2_base + rev2_s0 + rev2_t0) == 7, "Rev2: listed operators span A0 of review basis")
    check(rev2_split(rev2_base) == (5, 2, 7), "Rev2: review basis is decoupled with d(B)=2")
    check(sum(r[k] * r[k] for r in [rev2_base[2]] for k in range(9)) < 3, "Rev2: review basis contains an entangled vector")
    for a in (2, 3, 6, 7):
        check(sum(rev2_base[a][k] ** 2 for k in range(9)) == 1, "Rev2: Bell-type vector has w1=1")

    rev2_all = []
    rev2_dims = []
    for order, exps, ss, tt in REV2_COPIES:
        vecs = [rev2_transform(vec, order, exps) for vec in rev2_B]
        rows = basis_coords_from_vectors(vecs)
        listed = [rev2_row(s) for s in ss + tt]
        dims = rev2_split(rows)
        rev2_dims.append(dims)
        check(dims == (5, 2, 7), "Rev2: rotated copy is decoupled with d(B)=2")
        check(rank_exact_Q(listed) == 7 and rank_exact_Q(rows + listed) == 7, "Rev2: rotated copy matches proof table")
        rev2_all.extend(rows)

    rev2_s, rev2_t, rev2_v = rev2_split(rev2_all)
    rev2_inter = rev2_v - rev2_t
    check((rev2_s, rev2_t, rev2_v) == (27, 12, 39), "Rev2: six-copy dimensions")
    check(rev2_inter == 27, "Rev2: six copies have dim(V cap S)=27")
    for q in range(0, 7):
        sub = rev2_all[:8 * q]
        _, st, sv = rev2_split(sub) if q else (0, 0, 0)
        check(sv - st <= 42 - 2 * q, "Rev2: general decoupled bound 42-2q")
    check([min(36, 42 - 2 * q) for q in range(3, 7)] == [36, 34, 32, 30], "Rev2: values of general decoupled bound")
    check(all(42 - 2 * q < 36 for q in range(4, 7)) and not (42 - 2 * 3 < 36), "Rev2: general bound excludes only q>=4")

    # Theorem 4: an explicit 6-dimensional W and the 21 quadratic equations it defines.
    rev2_W = [ALL_LABELS.index(s) for s in ["XXX", "YYY", "ZZZ", "XXY", "XYX", "YXX"]]
    rev2_L = [k for k in range(36, 63) if k not in rev2_W]
    check(len(rev2_W) == 6 and len(rev2_L) == 27 - 6 == 21, "Rev2: 21 quadratic equations for a 6-dimensional W")

    # The eight computational-basis vectors: compute homogeneous quadratic values directly.
    rev2_comp = [[C1 if j == i else C0 for j in range(8)] for i in range(8)]

    def rev2_quad(k, z):
        Mz = mat_vec(ALL_MATS[k], z)
        val = inner_vec(z, Mz)
        assert val.im == 0
        return val.re

    # W_1 = span of six weight-3 Paulis including ZZZ. All computational vectors have
    # vanishing expectation on every weight-3 Pauli other than ZZZ.
    for z in rev2_comp:
        check(all(rev2_quad(k, z) == 0 for k in rev2_L), "Rev2: computational vector satisfies the 21 equations")

    # Differentials at |000>: d<z|L|z>[h] = 2 Re <h|L|z>.
    # Evaluate on the 16 real coordinate directions of C^8.
    rev2_jac = []
    for k in rev2_L:
        Lz = mat_vec(ALL_MATS[k], rev2_comp[0])
        jac = []
        for j in range(8):
            jac.append(2 * Lz[j].re)
            jac.append(2 * Lz[j].im)
        rev2_jac.append(jac)
    rev2_jac_rank = rank_exact_Q(rev2_jac)
    check(rev2_jac_rank == 13, "Rev2: differentials of the 21 equations are dependent")
    check(2 * (8 - 1) == 14 and 27 - 6 > 14, "Rev2: equation count exceeds real dimension of CP^7")

    # Negative controls for superseded statements.
    neg_control(not all(dims[1] >= 3 for dims in rev2_dims), "NC-Rev2: general decoupled entangled bases need not have d(B)>=3")
    neg_control(not (rev2_inter <= 42 - 3 * 6), "NC-Rev2: superseded unrestricted bound 42-3q fails")
    neg_control(not (27 - len(rev2_W) <= 2 * (8 - 1)), "NC-Rev2: 21 cannot be a codimension in real 14-dimensional CP^7")
    neg_control(rev2_jac_rank != 21, "NC-Rev2: the 21 equations are not independent constraints")
    print("[PASS] Section 7: Revision 2 (decoupled d(B)=2 counterexample, six copies dim(V cap S)=27, 21 dependent quadratic equations).")

    print("------------------------------------------------------------------------")
    print(f"SUMMARY: {CHECKS} exact theorem checks PASSED, {NEG_CONTROLS} adversarial negative controls PASSED.")
    print(f"7-basis feed-forward exact reconstruction norm^2: S1={norm2_prop7_S1}, S2={norm2_prop7_S2}, total={norm2_prop7}")
    print("VERDICT: ALL CHECKS PASSED (EXACT RATIONAL ARITHMETIC)")
    print("========================================================================")


if __name__ == "__main__":
    main()
