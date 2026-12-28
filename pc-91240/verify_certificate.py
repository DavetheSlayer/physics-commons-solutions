#!/usr/bin/env python3
"""
Standalone exact rational verifier for Physics Commons PC-91240:
  "Are mutually unbiased bases optimal for reading one of three trits from a qutrit?"

Pure Python standard library only (int / Fraction arithmetic; zero floats;
zero external dependencies). Fails closed with exit code 2 under -O.

Certifies:
  - Theorem 5: Exact Weyl-Heisenberg MUB benchmark over Q(omega), p_MUB = (4 + 2r)/9.
  - Theorem 1: Unconditional general-POVM upper bound p <= 629160673/900000000 (~0.6990674144)
               via exact degree-3 homogeneous simplex SOS (zero projectivity assumption).
  - Theorem 4: Exact elimination of non-(1,1,1) projective rank types (2,1,0) and (3,0,0)
               strictly below p_MUB.
  - Theorem 2: Zero-sampling Level-4 (N=511) exact rational lower bound
               F(P, Q, R) >= 769/500 = 1.538 for all triples of orthonormal bases on C^3.
  - Theorem 3: Exact rational projective upper bound
               p <= 56577444049273/81000000000000 (~0.698486963571), strictly beating both
               the uniform-triple-product ceiling (~0.69888279) and FMT Table 1 (0.69853).
  - Adversarial negative controls confirming every check rejects invalid certificates.
"""

import base64
import itertools
import json
import sys
import zlib
from fractions import Fraction


CERT_B64 = (
    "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"
)


def load_cert():
    raw = zlib.decompress(base64.b64decode(CERT_B64.encode("ascii")))
    return json.loads(raw.decode("ascii"))


def dec_f(pair):
    return Fraction(int(pair[0]), int(pair[1]))


def dec_m(mat):
    return [[dec_f(x) for x in row] for row in mat]


def fmt_dec(frac, digits=12):
    """Exact decimal string representation of a Fraction using integer division only."""
    sign = "-" if frac < 0 else ""
    f = -frac if frac < 0 else frac
    scale = 10 ** digits
    scaled = (f.numerator * scale) // f.denominator
    whole = scaled // scale
    rem = scaled % scale
    return f"{sign}{whole}.{rem:0{digits}d}"


def check_psd_exact(A):
    """
    Exact rational symmetric PSD check via LDL^T elimination without floats.
    Accepts zero pivots ONLY if the entire remaining row and column vanish identically.
    Returns (is_psd, pivots).
    """
    n = len(A)
    for i in range(n):
        if len(A[i]) != n:
            return False, []
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, []
    M = [[A[i][j] for j in range(n)] for i in range(n)]
    pivots = []
    for i in range(n):
        piv = M[i][i]
        if piv < 0:
            return False, pivots
        pivots.append(piv)
        if piv == 0:
            for j in range(i + 1, n):
                if M[i][j] != 0 or M[j][i] != 0:
                    return False, pivots
            continue
        inv_p = Fraction(1) / piv
        for j in range(i + 1, n):
            f = M[j][i] * inv_p
            for k in range(i + 1, n):
                M[j][k] -= f * M[i][k]
    return True, pivots


# ==============================================================================
# Theorem 5: Exact Algebraic Weyl-Heisenberg MUB Benchmark over Q(omega)
# ==============================================================================
class QOmega:
    """Exact element a + b*omega of Q(omega), where omega^2 + omega + 1 = 0."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        return QOmega(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return QOmega(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        # (a + b w)(c + d w) = (ac - bd) + (ad + bc - bd) w
        return QOmega(self.a * o.a - self.b * o.b,
                      self.a * o.b + self.b * o.a - self.b * o.b)

    def conj(self):
        # conj(omega) = omega^2 = -1 - omega
        return QOmega(self.a - self.b, -self.b)

    def scale(self, q):
        return QOmega(self.a * q, self.b * q)

    def is_real(self):
        return self.b == 0

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b


def verify_mub_benchmark():
    Z = QOmega(0)
    ONE = QOmega(1)
    W = QOmega(0, 1)
    W2 = QOmega(-1, -1)
    wp = [ONE, W, W2]
    inv3 = Fraction(1, 3)

    # Three Weyl-Heisenberg MUBs on C^3:
    # Basis 0 (computational), Basis 1 (Fourier), Basis 2 (quadratic phase)
    # Represented as projectors P_{a|y} = |v><v| / norm^2 over Q(omega).
    vecs = [
        [[ONE, Z, Z], [Z, ONE, Z], [Z, Z, ONE]],
        [[ONE, wp[a], wp[(2 * a) % 3]] for a in range(3)],
        [[ONE, wp[(a + 1) % 3], wp[(2 * a + 1) % 3]] for a in range(3)],
    ]
    norms = [Fraction(1), Fraction(3), Fraction(3)]

    def inner(u, v):
        s = Z
        for ui, vi in zip(u, v):
            s = s + ui.conj() * vi
        return s

    # Verify orthonormality within each basis and mutual unbiasedness across bases
    for y in range(3):
        for a in range(3):
            for b in range(3):
                ip = inner(vecs[y][a], vecs[y][b])
                expected = QOmega(norms[y]) if a == b else Z
                assert ip == expected, f"Basis {y} not orthogonal at ({a},{b})"
    for y1 in range(3):
        for y2 in range(y1 + 1, 3):
            for a in range(3):
                for b in range(3):
                    ip = inner(vecs[y1][a], vecs[y2][b])
                    mod2 = ip * ip.conj()
                    assert mod2.is_real() and mod2.a == norms[y1] * norms[y2] * inv3

    # Build 3x3 projector matrices P[y][a]
    P = []
    for y in range(3):
        inv_n = Fraction(1) / norms[y]
        Py = []
        for a in range(3):
            v = vecs[y][a]
            M = [[(v[i] * v[j].conj()).scale(inv_n) for j in range(3)] for i in range(3)]
            Py.append(M)
        # Completeness sum_a P_{a|y} = I_3
        for i in range(3):
            for j in range(3):
                s = Py[0][i][j] + Py[1][i][j] + Py[2][i][j]
                assert s == (ONE if i == j else Z)
        P.append(Py)

    def mat_mul(A, B):
        return [[A[i][0]*B[0][j] + A[i][1]*B[1][j] + A[i][2]*B[2][j] for j in range(3)] for i in range(3)]

    def mat_tr(A):
        return A[0][0] + A[1][1] + A[2][2]

    def mat_det(A):
        return (A[0][0]*(A[1][1]*A[2][2] - A[1][2]*A[2][1])
                - A[0][1]*(A[1][0]*A[2][2] - A[1][2]*A[2][0])
                + A[0][2]*(A[1][0]*A[2][1] - A[1][1]*A[2][0]))

    count_deg = 0
    count_irr = 0
    F_mub = Fraction(0)
    Z_mub = Fraction(0)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                S = [[P[0][a][i][j] + P[1][b][i][j] + P[2][c][i][j] for j in range(3)] for i in range(3)]
                tr1 = mat_tr(S)
                tr2 = mat_tr(mat_mul(S, S))
                detS = mat_det(S)
                assert tr1.is_real() and tr1.a == 3
                assert tr2.is_real() and detS.is_real()
                q = tr2.a
                d = detS.a
                e2 = (Fraction(9) - q) / 2
                # Characteristic polynomial: t^3 - 3 t^2 + e2 t - d
                assert q == 5 and e2 == 2
                if d == 0:
                    count_deg += 1
                elif d == inv3:
                    count_irr += 1
                else:
                    raise AssertionError(f"Unexpected det(S) = {d}")
                F_mub += (d + (q - 5) / 2) ** 2
                Z_mub += 6 * (q - 5) * d + (q - 5) ** 2

    assert count_deg == 9 and count_irr == 18
    assert F_mub == 2, f"Expected F_MUB = 2, got {F_mub}"
    assert Z_mub == 0, f"Expected Zero-Sum = 0, got {Z_mub}"

    # Exact rational root isolation for 3 r^3 - 3 r - 1 = 0, r > 1
    def f_poly(r):
        return 3 * r**3 - 3 * r - 1

    r_lo = Fraction(11371580426, 10000000000)
    r_hi = Fraction(11371580427, 10000000000)
    assert r_lo > 1 and r_hi > r_lo
    assert f_poly(r_lo) < 0 and f_poly(r_hi) > 0
    # Strict monotonicity on [1, inf): f'(r) = 9 r^2 - 3 >= 6 > 0.
    p_mub_lo = (4 + 2 * r_lo) / 9
    p_mub_hi = (4 + 2 * r_hi) / 9
    return p_mub_lo, p_mub_hi, F_mub


# ==============================================================================
# Theorem 1 & Theorem 4: General-POVM Degree-3 SOS & Projective Type Elimination
# ==============================================================================
MON3 = [(a, b, c, 3 - a - b - c) for a in range(4) for b in range(4 - a) for c in range(4 - a - b)]
MON3_IDX = {m: i for i, m in enumerate(MON3)}


def pm4(p1, p2):
    out = {}
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2], k1[3]+k2[3])
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return out


def pa4(p1, p2, s=Fraction(1)):
    out = dict(p1)
    for k, v in p2.items():
        out[k] = out.get(k, Fraction(0)) + s * v
    return out


def pp4(p, n):
    out = {(0, 0, 0, 0): Fraction(1)}
    for _ in range(n):
        out = pm4(out, p)
    return out


def hom4(p, deg, R):
    invR = Fraction(1, R)
    S_var = {(1,0,0,0): invR, (0,1,0,0): invR, (0,0,1,0): invR, (0,0,0,1): invR}
    out = {}
    for k, v in p.items():
        out = pa4(out, pm4({k: v}, pp4(S_var, deg - sum(k))))
    return [out.get(m, Fraction(0)) for m in MON3]


def build_partA_basis():
    U = {(1,0,0,0): Fraction(1)}
    V = {(0,1,0,0): Fraction(1)}
    W = {(0,0,1,0): Fraction(1)}
    l3 = U
    l2 = pa4(U, V)
    l1 = pa4(l2, W)
    e1 = pa4(pa4(l1, l2), l3)
    e2 = pa4(pa4(pm4(l1, l2), pm4(l2, l3)), pm4(l3, l1))
    e3 = pm4(pm4(l1, l2), l3)
    p2 = pa4(pa4(pp4(l1, 2), pp4(l2, 2)), pp4(l3, 2))
    p3 = pa4(pa4(pp4(l1, 3), pp4(l2, 3)), pp4(l3, 3))
    ONE = {(0,0,0,0): Fraction(1)}

    S_polys = [ONE, e1, pp4(e1, 2), e2, pp4(e1, 3), p3, e3]
    S_vecs = [hom4(p, 3, 3) for p in S_polys]
    l1_vec = hom4(l1, 3, 3)

    M_polys = [
        {}, {},
        pa4(pp4(e1, 2), ONE, Fraction(-1)),
        e2,
        pa4(pa4(pp4(e1, 2), ONE, Fraction(-1)), pa4(pp4(e1, 3), ONE, Fraction(-1)), Fraction(9, 54)),
        pa4(pa4(p2, ONE, Fraction(-1)), pa4(p3, ONE, Fraction(-1)), Fraction(1, 2)),
        pa4(e2, e3, Fraction(3, 2)),
    ]
    scales_M = [0, 0, 9, 9, 54, 18, 6]
    M_vecs = [[scales_M[i] * x for x in hom4(M_polys[i], 3, 1)] if M_polys[i] else [Fraction(0)] * 20 for i in range(7)]
    mu_vec = hom4(pa4(e1, ONE, Fraction(-1)), 3, 1)
    return S_vecs, l1_vec, M_vecs, mu_vec


def eval_sos3_vec(Qs):
    vec = [Fraction(0)] * 20
    for t in range(4):
        for i in range(4):
            for j in range(4):
                exp = [0, 0, 0, 0]
                exp[t] += 1
                exp[i] += 1
                exp[j] += 1
                vec[MON3_IDX[tuple(exp)]] += Qs[t][i][j]
    return vec


def verify_theorem1_and_4(partA, p_mub_lo):
    S_vecs, l1_vec, M_vecs, mu_vec = build_partA_basis()
    c_ex = [dec_f(x) for x in partA["c"]]
    mu_ex = dec_f(partA["mu"])
    QS_ex = [dec_m(Q) for Q in partA["QS"]]
    QM_ex = [dec_m(Q) for Q in partA["QM"]]
    rS_ex = [dec_f(x) for x in partA["rS"]]
    rM_ex = [dec_f(x) for x in partA["rM"]]

    for t, Q in enumerate(QS_ex):
        ok, _ = check_psd_exact(Q)
        if not ok:
            return False, f"QS[{t}] failed exact PSD check"
    for t, Q in enumerate(QM_ex):
        ok, _ = check_psd_exact(Q)
        if not ok:
            return False, f"QM[{t}] failed exact PSD check"
    if not all(x >= 0 for x in rS_ex):
        return False, "rS has negative remainder"
    if not all(x >= 0 for x in rM_ex):
        return False, "rM has negative remainder"

    sosS = eval_sos3_vec(QS_ex)
    for m in range(20):
        lhs = sum(S_vecs[k][m] * c_ex[k] for k in range(7)) - l1_vec[m]
        if lhs != sosS[m] + rS_ex[m]:
            return False, f"S polynomial mismatch at monomial {MON3[m]}"

    sosM = eval_sos3_vec(QM_ex)
    for m in range(20):
        lhs = -(sum(M_vecs[k][m] * c_ex[k] for k in range(7)) + mu_ex * mu_vec[m])
        if lhs != sosM[m] + rM_ex[m]:
            return False, f"M polynomial mismatch at monomial {MON3[m]}"

    rank1_sums = [27, 81, 243, 54, 729, 261, 6]
    bound_gen = sum(c_ex[k] * Fraction(rank1_sums[k], 81) for k in range(7))

    # Theorem 4: exact single-POVM defect for non-(1,1,1) projective types
    def single_defect(ms):
        e1v = sum(ms)
        e2v = ms[0]*ms[1] + ms[1]*ms[2] + ms[2]*ms[0]
        e3v = ms[0]*ms[1]*ms[2]
        p2v = sum(x*x for x in ms)
        p3v = sum(x*x*x for x in ms)
        return (9 * c_ex[2] * (e1v**2 - 1)
                + 9 * c_ex[3] * e2v
                + c_ex[4] * (54 * (e1v**2 - 1) + 9 * (e1v**3 - 1))
                + c_ex[5] * (18 * (p2v - 1) + 9 * (p3v - 1))
                + c_ex[6] * (6 * e2v + 9 * e3v))

    F0, F1 = Fraction(0), Fraction(1)
    def_210 = single_defect([F1, F1, F0]) + single_defect([F1, F0, F0]) + single_defect([F0, F0, F0])
    bound_210 = bound_gen + def_210 / 81
    # Type (3,0,0) (trivial POVM {I_3, 0, 0}): reduces to 2-to-1 qutrit QRAC,
    # p <= (4 + sqrt(3)) / 9 < (4 + 174/100) / 9 = 287/450 (~0.63778).
    sqrt3_hi = Fraction(174, 100)
    assert sqrt3_hi * sqrt3_hi > 3
    bound_300 = (4 + sqrt3_hi) / 9
    assert bound_210 < p_mub_lo, f"Type (2,1,0) bound {bound_210} not < p_MUB"
    assert bound_300 < p_mub_lo, f"Type (3,0,0) bound {bound_300} not < p_MUB"

    # Cross-check the 7 global spectral-sum identities on an exact rational non-projective POVM triple
    verify_global_identities_example()

    return True, (bound_gen, bound_210, bound_300)


def verify_global_identities_example():
    """Exact rational non-projective POVM cross-check of all 7 degree-<=3 spectral-sum identities."""
    # Three exact rational non-projective 3-outcome POVMs on Q^3 (diagonal + rotated)
    F = Fraction
    I3 = [[F(1 if i == j else 0) for j in range(3)] for i in range(3)]

    def m_add(A, B):
        return [[A[i][j] + B[i][j] for j in range(3)] for i in range(3)]

    def m_sub(A, B):
        return [[A[i][j] - B[i][j] for j in range(3)] for i in range(3)]

    def m_mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    def m_tr(A):
        return A[0][0] + A[1][1] + A[2][2]

    def m_det(A):
        return (A[0][0]*(A[1][1]*A[2][2] - A[1][2]*A[2][1])
                - A[0][1]*(A[1][0]*A[2][2] - A[1][2]*A[2][0])
                + A[0][2]*(A[1][0]*A[2][1] - A[1][1]*A[2][0]))

    def m_e2(A):
        t1 = m_tr(A)
        t2 = m_tr(m_mul(A, A))
        return (t1 * t1 - t2) / 2

    # Orthogonal rational matrix Q = (1/3) [[2, 2, -1], [-1, 2, 2], [2, -1, 2]] (Q^T Q = I)
    Q = [[F(2,3), F(2,3), F(-1,3)], [F(-1,3), F(2,3), F(2,3)], [F(2,3), F(-1,3), F(2,3)]]
    QT = [[Q[j][i] for j in range(3)] for i in range(3)]
    def conj_Q(A): return m_mul(m_mul(Q, A), QT)

    def diag(a, b, c): return [[F(a), F(0), F(0)], [F(0), F(b), F(0)], [F(0), F(0), F(c)]]

    M0 = [diag(F(1,2), F(1,3), F(0)), diag(F(1,4), F(1,3), F(1,2)), diag(F(1,4), F(1,3), F(1,2))]
    M1 = [conj_Q(diag(F(2,3), F(1,4), F(1,5))), conj_Q(diag(F(1,3), F(1,2), F(2,5))), conj_Q(diag(F(0), F(1,4), F(2,5)))]
    M2 = [conj_Q(conj_Q(diag(F(1,2), F(1,2), F(1,6)))), conj_Q(conj_Q(diag(F(1,3), F(1,4), F(1,3)))), conj_Q(conj_Q(diag(F(1,6), F(1,4), F(1,2))))]
    povms = [M0, M1, M2]
    for y in range(3):
        assert m_add(m_add(povms[y][0], povms[y][1]), povms[y][2]) == I3

    s_e1 = s_e1sq = s_e2 = s_e1cb = s_p3 = s_e3 = F(0)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                S = m_add(m_add(M0[a], M1[b]), M2[c])
                e1v = m_tr(S)
                S2 = m_mul(S, S)
                S3 = m_mul(S2, S)
                s_e1 += e1v
                s_e1sq += e1v * e1v
                s_e2 += m_e2(S)
                s_e1cb += e1v * e1v * e1v
                s_p3 += m_tr(S3)
                s_e3 += m_det(S)

    m_e1sq = sum(m_tr(M)**2 for y in range(3) for M in povms[y])
    m_e2 = sum(m_e2(M) for y in range(3) for M in povms[y])
    m_e1cb = sum(m_tr(M)**3 for y in range(3) for M in povms[y])
    m_p2 = sum(m_tr(m_mul(M, M)) for y in range(3) for M in povms[y])
    m_p3 = sum(m_tr(m_mul(m_mul(M, M), M)) for y in range(3) for M in povms[y])
    m_e3 = sum(m_det(M) for y in range(3) for M in povms[y])

    assert s_e1 == 81
    assert s_e1sq == 162 + 9 * m_e1sq
    assert s_e2 == 54 + 9 * m_e2
    assert s_e1cb == 162 + 54 * m_e1sq + 9 * m_e1cb
    assert s_p3 == 18 + 18 * m_p2 + 9 * m_p3
    assert s_e3 == 6 + 6 * m_e2 + 9 * m_e3


# ==============================================================================
# Theorem 2: Zero-Sampling Level-4 (N=511) Exact Rational Bound F >= 769/500
# ==============================================================================
def canon_cyclic(w):
    n = len(w)
    if n <= 1:
        return w
    best = w
    for i in range(1, n):
        rot = w[i:] + w[:i]
        if rot < best:
            best = rot
    return best


def make_symbolic_engine():
    red_cache = {}

    def reduce_trace_raw(w):
        w = tuple(w)
        if w in red_cache:
            return red_cache[w]
        wl = list(w)
        changed = True
        while changed and len(wl) > 0:
            changed = False
            i = 0
            while i < len(wl) - 1:
                if wl[i][0] == wl[i + 1][0]:
                    if wl[i][1] == wl[i + 1][1]:
                        wl.pop(i + 1)
                        changed = True
                    else:
                        red_cache[w] = (0, ())
                        return (0, ())
                else:
                    i += 1
            if len(wl) > 1 and wl[0][0] == wl[-1][0]:
                if wl[0][1] == wl[-1][1]:
                    wl.pop()
                    changed = True
                else:
                    red_cache[w] = (0, ())
                    return (0, ())
        if len(wl) == 0:
            res = (3, ())
        elif len(wl) == 1:
            res = (1, ())
        else:
            seen = {}
            res = None
            for i, tok in enumerate(wl):
                if tok in seen:
                    j = seen[tok]
                    c1, f1 = reduce_trace_raw(wl[j:i])
                    if c1 == 0:
                        res = (0, ())
                    else:
                        c2, f2 = reduce_trace_raw(wl[i:] + wl[:j])
                        if c2 == 0:
                            res = (0, ())
                        else:
                            res = (c1 * c2, tuple(sorted(f1 + f2)))
                    break
                seen[tok] = i
            if res is None:
                res = (1, (canon_cyclic(tuple(wl)),))
        red_cache[w] = res
        return res

    canon_cache = {}
    perms3 = list(itertools.permutations(range(3)))

    def canon_G_orbit(factors):
        if factors in canon_cache:
            return canon_cache[factors]
        if not factors:
            return ()
        best = None
        for rev in (False, True):
            facs_orient = [f[::-1] if rev else f for f in factors]
            for bp in perms3:
                mapped = [tuple((bp[y], a) for (y, a) in f) for f in facs_orient]
                outs = [sorted(set(a for f in mapped for (yy, a) in f if yy == y)) for y in range(3)]
                maps_y = []
                for y in range(3):
                    k = len(outs[y])
                    if k == 0:
                        maps_y.append([{}])
                    elif k == 1:
                        maps_y.append([{outs[y][0]: 0}])
                    elif k == 2:
                        maps_y.append([{outs[y][0]: 0, outs[y][1]: 1}, {outs[y][0]: 1, outs[y][1]: 0}])
                    else:
                        maps_y.append([{outs[y][0]: p[0], outs[y][1]: p[1], outs[y][2]: p[2]} for p in perms3])
                for m0 in maps_y[0]:
                    for m1 in maps_y[1]:
                        for m2 in maps_y[2]:
                            ms = (m0, m1, m2)
                            cand = tuple(sorted(canon_cyclic(tuple((y, ms[y][a]) for (y, a) in f)) for f in mapped))
                            if best is None or cand < best:
                                best = cand
        canon_cache[factors] = best
        return best

    return reduce_trace_raw, canon_G_orbit


def build_L4_structure():
    reduce_trace_raw, canon_G_orbit = make_symbolic_engine()
    words = [()]
    for y1 in range(3):
        for a1 in range(2):
            words.append(((y1, a1),))
    for y1 in range(3):
        for y2 in range(3):
            if y2 != y1:
                for a1, a2 in itertools.product(range(2), repeat=2):
                    words.append(((y1, a1), (y2, a2)))
    for y1 in range(3):
        for y2 in range(3):
            if y2 != y1:
                for y3 in range(3):
                    if y3 != y2:
                        for a1, a2, a3 in itertools.product(range(2), repeat=3):
                            words.append(((y1, a1), (y2, a2), (y3, a3)))
    for y1 in range(3):
        for y2 in range(3):
            if y2 != y1:
                for y3 in range(3):
                    if y3 != y2:
                        for y4 in range(3):
                            if y4 != y3:
                                for bits in itertools.product(range(2), repeat=4):
                                    words.append(((y1, bits[0]), (y2, bits[1]), (y3, bits[2]), (y4, bits[3])))
    N = len(words)
    assert N == 511

    orbits = set([()])
    pair_entries = []
    for i in range(N):
        wi_rev = words[i][::-1]
        for j in range(i, N):
            c, f = reduce_trace_raw(wi_rev + words[j])
            if c != 0:
                co = canon_G_orbit(f)
                orbits.add(co)
                pair_entries.append((i, j, c if i == j else 2 * c, co))

    rels = []
    seen_rels = set()

    def add_rel(d):
        d = {k: v for k, v in d.items() if v != 0}
        if not d:
            return
        key = tuple(sorted(d.items()))
        if key not in seen_rels:
            seen_rels.add(key)
            rels.append(d)

    for _pass in range(2):
        for orb in sorted(orbits):
            for f_idx, f in enumerate(orb):
                other = orb[:f_idx] + orb[f_idx + 1:]
                for pos in range(len(f)):
                    y = f[pos][0]
                    d = {}
                    for a_prime in range(3):
                        nf = f[:pos] + ((y, a_prime),) + f[pos + 1:]
                        c, rf = reduce_trace_raw(nf)
                        if c != 0:
                            co = canon_G_orbit(tuple(sorted(other + rf)))
                            orbits.add(co)
                            d[co] = d.get(co, 0) + c
                    nf_del = f[:pos] + f[pos + 1:]
                    c_del, rf_del = reduce_trace_raw(nf_del)
                    if c_del != 0:
                        co_del = canon_G_orbit(tuple(sorted(other + rf_del)))
                        orbits.add(co_del)
                        d[co_del] = d.get(co_del, 0) - c_del
                    add_rel(d)

    orb_list = sorted(orbits)
    orb_idx = {o: i for i, o in enumerate(orb_list)}
    pair_idx_entries = [(i, j, c, orb_idx[co]) for (i, j, c, co) in pair_entries]
    orb_T2 = canon_G_orbit((canon_cyclic(((0,0),(1,0),(2,0))), canon_cyclic(((0,0),(1,0),(2,0)))))
    orb_Tabs2 = canon_G_orbit((canon_cyclic(((0,0),(1,0),(2,0))), canon_cyclic(((2,0),(1,0),(0,0)))))
    return {
        "N": N,
        "orb_list": orb_list,
        "orb_idx": orb_idx,
        "pair_idx_entries": pair_idx_entries,
        "rels": rels,
        "idx_T2": orb_idx[orb_T2],
        "idx_Tabs2": orb_idx[orb_Tabs2],
        "idx_empty": orb_idx[()],
    }


def verify_theorem2(partL4, L4):
    C_val = dec_f(partL4["C"])
    sos_vecs = partL4["sos_vecs"]
    sos_weights = [dec_f(x) for x in partL4["sos_weights"]]
    rel_indices = partL4["rel_indices"]
    rel_multipliers = [dec_f(x) for x in partL4["rel_multipliers"]]

    N = L4["N"]
    num_orbs = len(L4["orb_list"])
    orb_idx = L4["orb_idx"]
    rels = L4["rels"]

    if len(sos_vecs) != len(sos_weights) or len(sos_vecs) == 0:
        return False, "Invalid SOS vector count"
    for k, (v, w) in enumerate(zip(sos_vecs, sos_weights)):
        if len(v) != N:
            return False, f"SOS vector {k} has wrong length"
        if w <= 0:
            return False, f"SOS weight {k} is not strictly positive ({w})"

    acc = [Fraction(0)] * num_orbs
    for v, w in zip(sos_vecs, sos_weights):
        sv = [0] * num_orbs
        for (i, j, c, oi) in L4["pair_idx_entries"]:
            vi = v[i]
            if vi != 0:
                vj = v[j]
                if vj != 0:
                    sv[oi] += vi * vj * c
        for oi in range(num_orbs):
            if sv[oi] != 0:
                acc[oi] += w * sv[oi]

    for r_i, lam in zip(rel_indices, rel_multipliers):
        if r_i < 0 or r_i >= len(rels):
            return False, f"Invalid relation index {r_i}"
        if lam != 0:
            for o, coeff in rels[r_i].items():
                acc[orb_idx[o]] += lam * coeff

    target = [Fraction(0)] * num_orbs
    target[L4["idx_T2"]] = Fraction(54)
    target[L4["idx_Tabs2"]] = Fraction(54)
    target[L4["idx_empty"]] = -C_val

    mismatches = [oi for oi in range(num_orbs) if acc[oi] != target[oi]]
    if mismatches:
        return False, f"Orbit identity mismatch on {len(mismatches)} / {num_orbs} orbits"

    return True, (C_val, len(sos_vecs), len(rel_indices), num_orbs, len(rels))


# ==============================================================================
# Theorem 3: Exact 2D-Simplex Degree-6 SOS Projective Upper Bound
# ==============================================================================
MON6 = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]
MON6_IDX = {m: i for i, m in enumerate(MON6)}
MON3_3V = [(a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]
MON2_3V = [(a, b, 2 - a - b) for a in range(3) for b in range(3 - a)]


def pm3(p1, p2):
    out = {}
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2])
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return out


def pa3(p1, p2, s=Fraction(1)):
    out = dict(p1)
    for k, v in p2.items():
        out[k] = out.get(k, Fraction(0)) + s * v
    return out


def pp3(p, n):
    out = {(0, 0, 0): Fraction(1)}
    for _ in range(n):
        out = pm3(out, p)
    return out


def hom3(p, deg=6):
    S = {(1,0,0): Fraction(1,3), (0,1,0): Fraction(1,3), (0,0,1): Fraction(1,3)}
    out = {}
    for k, v in p.items():
        out = pa3(out, pm3({k: v}, pp3(S, deg - sum(k))))
    return [out.get(m, Fraction(0)) for m in MON6]


def build_partB_basis():
    ONE3 = {(0, 0, 0): Fraction(1)}
    L3 = {(1, 0, 0): Fraction(1, 3)}
    L2 = pa3(L3, {(0, 1, 0): Fraction(1)}, Fraction(1, 2))
    L1 = pa3(L2, {(0, 0, 1): Fraction(1)}, Fraction(1))
    Q_p = pa3(pa3(pp3(L1, 2), pp3(L2, 2)), pp3(L3, 2))
    D_p = pm3(pm3(L1, L2), L3)
    Qm5 = pa3(Q_p, ONE3, Fraction(-5))
    F_p = pp3(pa3(D_p, Qm5, Fraction(1, 2)), 2)
    Z_p = pa3(pp3(Qm5, 2), pm3(Qm5, D_p), Fraction(6))
    B_polys = [ONE3, Q_p, D_p, pa3({}, F_p, Fraction(-1)), Z_p]
    return [hom3(p, 6) for p in B_polys], hom3(L1, 6)


def verify_theorem3(partB, C_certified):
    B_vecs, L1_vec = build_partB_basis()
    C_val = dec_f(partB["C"])
    if C_val > C_certified:
        return False, f"Part B assumes C={C_val} > certified C={C_certified}"
    a_ex = [dec_f(x) for x in partB["a"]]
    if a_ex[3] < 0:
        return False, "Multiplier a_3 on -F is negative"
    Q0 = dec_m(partB["Q0"])
    Qxy = dec_m(partB["Qxy"])
    Qyz = dec_m(partB["Qyz"])
    Qzx = dec_m(partB["Qzx"])
    r6 = [dec_f(x) for x in partB["r6"]]

    for name, Q in [("Q0", Q0), ("Qxy", Qxy), ("Qyz", Qyz), ("Qzx", Qzx)]:
        ok, _ = check_psd_exact(Q)
        if not ok:
            return False, f"{name} failed exact PSD check"
    if not all(x >= 0 for x in r6):
        return False, "r6 has negative remainder"

    sos = [Fraction(0)] * len(MON6)
    for i, mi in enumerate(MON3_3V):
        for j, mj in enumerate(MON3_3V):
            sos[MON6_IDX[(mi[0]+mj[0], mi[1]+mj[1], mi[2]+mj[2])]] += Q0[i][j]
    for Qp, shift in [(Qxy, (1,1,0)), (Qyz, (0,1,1)), (Qzx, (1,0,1))]:
        for i, mi in enumerate(MON2_3V):
            for j, mj in enumerate(MON2_3V):
                sos[MON6_IDX[(mi[0]+mj[0]+shift[0], mi[1]+mj[1]+shift[1], mi[2]+mj[2]+shift[2])]] += Qp[i][j]

    for m in range(len(MON6)):
        lhs = sum(B_vecs[k][m] * a_ex[k] for k in range(5)) - L1_vec[m]
        if lhs != sos[m] + r6[m]:
            return False, f"Degree-6 polynomial mismatch at monomial {MON6[m]}"

    bound_proj = (27 * a_ex[0] + 135 * a_ex[1] + 6 * a_ex[2] - C_val * a_ex[3]) / 81
    return True, bound_proj


# ==============================================================================
# Adversarial Negative Controls (Fail-Closed Verification)
# ==============================================================================
def run_negative_controls(cert, L4, p_mub_lo, C_certified):
    # Control 1: Tighten Theorem 1 constant c_0 by -1/100 -> must reject
    badA = json.loads(json.dumps(cert["partA"]))
    c0 = dec_f(badA["c"][0]) - Fraction(1, 100)
    badA["c"][0] = [c0.numerator, c0.denominator]
    ok1, msg1 = verify_theorem1_and_4(badA, p_mub_lo)
    assert not ok1, "Negative control 1 unexpectedly passed!"

    # Control 2: Perturb Theorem 2 lower bound C by +1/10^12 -> must reject
    badL4_1 = json.loads(json.dumps(cert["partL4"]))
    C_bad = dec_f(badL4_1["C"]) + Fraction(1, 10**12)
    badL4_1["C"] = [C_bad.numerator, C_bad.denominator]
    ok2, msg2 = verify_theorem2(badL4_1, L4)
    assert not ok2, "Negative control 2 unexpectedly passed!"

    # Control 3: Flip sign of one SOS weight in Theorem 2 -> must reject
    badL4_2 = json.loads(json.dumps(cert["partL4"]))
    badL4_2["sos_weights"][0][0] = -badL4_2["sos_weights"][0][0]
    ok3, msg3 = verify_theorem2(badL4_2, L4)
    assert not ok3, "Negative control 3 unexpectedly passed!"

    # Control 4: Corrupt diagonal entry of Q0 in Theorem 3 by -1 -> must reject
    badB = json.loads(json.dumps(cert["partB"]))
    q00 = dec_f(badB["Q0"][0][0]) - Fraction(1)
    badB["Q0"][0][0] = [q00.numerator, q00.denominator]
    ok4, msg4 = verify_theorem3(badB, C_certified)
    assert not ok4, "Negative control 4 unexpectedly passed!"

    return [msg1, msg2, msg3, msg4]


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)

    print("========================================================================")
    print("PC-91240 EXACT RATIONAL CERTIFICATE VERIFIER (PURE INT/FRACTION STDLIB)")
    print("========================================================================")

    cert = load_cert()

    # Theorem 5: MUB benchmark
    p_mub_lo, p_mub_hi, F_mub = verify_mub_benchmark()
    print(f"[PASS] Theorem 5 (Weyl-Heisenberg MUB Benchmark over Q(omega)):")
    print(f"       9 degenerate S_x (det=0, lmax=2), 18 irreducible (det=1/3, lmax=1+r)")
    print(f"       F_MUB = {F_mub}, Zero-Sum = 0")
    print(f"       p_MUB in [{fmt_dec(p_mub_lo, 12)}, {fmt_dec(p_mub_hi, 12)}]")

    # Theorem 1 & Theorem 4: General-POVM degree-3 SOS + projective type elimination
    ok1, res1 = verify_theorem1_and_4(cert["partA"], p_mub_lo)
    assert ok1, f"Theorem 1/4 failed: {res1}"
    bound_gen, bound_210, bound_300 = res1
    print(f"[PASS] Theorem 1 (Unconditional General-POVM Upper Bound, zero projectivity):")
    print(f"       8 exact 4x4 PSD matrices (LDL^T), 40 nonnegative remainders, 7 identities")
    print(f"       p <= {bound_gen} = {fmt_dec(bound_gen, 12)}")
    print(f"       (FMT Corollary 1 = 0.718233764909; closes 90.9% of gap to p_MUB)")
    print(f"[PASS] Theorem 4 (Elimination of Non-(1,1,1) Projective Types):")
    print(f"       Type (2,1,0): p <= {bound_210} = {fmt_dec(bound_210, 12)} < p_MUB")
    print(f"       Type (3,0,0): p <= {bound_300} = {fmt_dec(bound_300, 12)} < p_MUB")

    # Theorem 2: Zero-sampling Level-4 (N=511) exact rational bound on F(P, Q, R)
    L4 = build_L4_structure()
    ok2, res2 = verify_theorem2(cert["partL4"], L4)
    assert ok2, f"Theorem 2 failed: {res2}"
    C_val, n_sos, n_rels_used, n_orbs, n_rels_tot = res2
    print(f"[PASS] Theorem 2 (Zero-Sampling Level-4 N=511 Lower Bound on F(P, Q, R)):")
    print(f"       {n_sos} exact positive-weight SOS vectors + {n_rels_used}/{n_rels_tot} symbolic Type I rels")
    print(f"       0 / {n_orbs} orbit mismatches -> F(P, Q, R) >= {C_val} = {fmt_dec(C_val, 6)}")

    # Theorem 3: Exact rational projective upper bound
    ok3, bound_proj = verify_theorem3(cert["partB"], C_val)
    assert ok3, f"Theorem 3 failed: {bound_proj}"
    fmt_table1 = Fraction(69853, 100000)
    assert bound_proj < fmt_table1, "Projective bound does not beat FMT Table 1!"
    print(f"[PASS] Theorem 3 (Exact Rational Projective Upper Bound):")
    print(f"       4 exact PSD matrices (10x10 + three 6x6), 28 nonnegative remainders")
    print(f"       p <= {bound_proj} = {fmt_dec(bound_proj, 12)}")
    print(f"       Strictly beats UTP ceiling (0.69888279) AND FMT Table 1 best (0.69853)!")

    # Adversarial negative controls
    msgs = run_negative_controls(cert, L4, p_mub_lo, C_val)
    print(f"[PASS] Adversarial Negative Controls (4/4 corrupted certificates rejected):")
    for idx, m in enumerate(msgs, 1):
        print(f"       Control {idx} rejected as expected: {m}")

    print("========================================================================")
    print("ALL CHECKS PASSED (EXACT PURE-STDLIB INT/FRACTION ARITHMETIC)")
    print("========================================================================")


if __name__ == "__main__":
    main()
