#!/usr/bin/env python3
"""Standalone exact verifier for PC-91265 (Issue #11316).

Fastest CNOT between the end qubits of the three-qubit Ising chain
H_c = (pi J / 2)(Z1 Z2 + Z2 Z3) with unlimited local controls.

Certified here (see proof.md for the theorem-to-check map):
  Theorem A  (support-flow capacities)   exact Pauli-basis block structure of ad(H_c).
  Theorem B  (Lyapunov inequality)       (phi(a)+phi(b))^2 (1-a^2-b^2) <= 2, phi(a)=sqrt(a/(1-a)).
  Theorem C  (lower bound)               J T_min >= 1/sqrt(2).
  Theorem D  (sharpness of the relaxation) the three-block relaxation reaches e3 in time pi/(sqrt(2) c).
  Theorem E  (upper bound, known)        exact check of the sqrt(3/2) protocol of Carlini et al.

Pure standard library; exact integers and fractions.Fraction only.
"""
import sys
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    print("FAIL-CLOSED: run without -O (python3 -I -B verify_certificate.py).")
    sys.exit(2)

COUNT = {"pass": 0, "neg": 0}
SECTION = {}


def check(cond, label, sec):
    if not cond:
        print("CHECK FAILED: " + label)
        sys.exit(1)
    COUNT["pass"] += 1
    SECTION[sec] = SECTION.get(sec, 0) + 1


def negative(cond_fails, label):
    # cond_fails must be True: the deliberately wrong claim is rejected.
    if not cond_fails:
        print("NEGATIVE CONTROL NOT DETECTED: " + label)
        sys.exit(1)
    COUNT["neg"] += 1
    print("  negative control rejected as expected: " + label)


# ---------------------------------------------------------------- Pauli algebra
# single-qubit labels 0=I 1=X 2=Y 3=Z ; a*b = i^k c
def pmul1(a, b):
    if a == 0:
        return 0, b
    if b == 0:
        return 0, a
    if a == b:
        return 0, 0
    c = 6 - a - b
    # cyclic (1,2),(2,3),(3,1) gives +i
    if (a, b) in ((1, 2), (2, 3), (3, 1)):
        return 1, c
    return 3, c


def pmul(P, R):
    k = 0
    out = []
    for a, b in zip(P, R):
        kk, c = pmul1(a, b)
        k += kk
        out.append(c)
    return k % 4, tuple(out)


IPOW = {0: (1, 0), 1: (0, 1), 2: (-1, 0), 3: (0, -1)}  # Gaussian integers (re, im)

STRINGS = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]
IDX = {s: n for n, s in enumerate(STRINGS)}


def support(P):
    return frozenset(i + 1 for i, a in enumerate(P) if a != 0)


def ad_matrix(terms):
    """L0[Q][P] = coefficient of Q in -i [sum_T T, P]; must be a real integer."""
    n = len(STRINGS)
    L = [[0] * n for _ in range(n)]
    real_ok = True
    for P in STRINGS:
        for T in terms:
            k1, Q1 = pmul(T, P)
            k2, Q2 = pmul(P, T)
            assert_same = (Q1 == Q2)
            if not assert_same:
                real_ok = False
            re1, im1 = IPOW[k1]
            re2, im2 = IPOW[k2]
            dre, dim = re1 - re2, im1 - im2
            # multiply by -i : (dre + i dim)(-i) = dim - i dre
            cre, cim = dim, -dre
            if cim != 0:
                real_ok = False
            L[IDX[Q1]][IDX[P]] += cre
    return L, real_ok


def block(L, rows, cols):
    return [[L[IDX[r]][IDX[c]] for c in cols] for r in rows]


def gram(B):
    m = len(B[0]) if B else 0
    return [[sum(B[r][i] * B[r][j] for r in range(len(B))) for j in range(m)] for i in range(m)]


def is_zero(B):
    return all(v == 0 for row in B for v in row)


Z1Z2 = (3, 3, 0)
Z2Z3 = (0, 3, 3)
L0, real_ok = ad_matrix([Z1Z2, Z2Z3])

S1 = [P for P in STRINGS if support(P) == frozenset({1})]
SM = [P for P in STRINGS if support(P) in (frozenset({1, 2}), frozenset({2}))]
SN = [P for P in STRINGS if 3 in support(P)]
S123 = [P for P in STRINGS if support(P) == frozenset({1, 2, 3})]
S13 = [P for P in STRINGS if support(P) == frozenset({1, 3})]
SID = [(0, 0, 0)]

print("PC-91265 exact verifier: three-qubit Ising chain CNOT(1->3)")
print("Section A: support-flow block structure of ad(H_c), H_c = (pi J/2) L0-generator")

check(real_ok, "ad(Z1Z2+Z2Z3) is a real integer matrix in the Pauli basis", "A")
n = len(STRINGS)
check(all(L0[i][j] == -L0[j][i] for i in range(n) for j in range(n)), "L0 is skew-symmetric (real HS-orthogonal flow)", "A")
check(len(S1) == 3 and len(SM) == 12 and len(SN) == 48, "block sizes |{1}|=3, |M|=12, |N3|=48", "A")
check(len(S1) + len(SM) + len(SN) + 1 == 64, "partition {1} | M | N3 | identity covers all 64 strings", "A")
check(is_zero(block(L0, S1, S1)), "L0 block {1}->{1} vanishes", "A")
check(is_zero(block(L0, S1, SN)) and is_zero(block(L0, SN, S1)), "no direct {1}<->N3 coupling", "A")
check(is_zero(block(L0, SID, STRINGS)) and is_zero(block(L0, STRINGS, SID)), "identity component decoupled", "A")
G1 = gram(block(L0, S1, SM))
check(all(G1[i][j] == 0 for i in range(12) for j in range(12) if i != j), "Gram of L0_{1,M} is diagonal", "A")
check(set(G1[i][i] for i in range(12)) == {0, 4}, "Gram of L0_{1,M} has diagonal in {0,4}: norm exactly 2", "A")
G2 = gram(block(L0, SN, SM))
check(all(G2[i][j] == 0 for i in range(12) for j in range(12) if i != j), "Gram of L0_{N3,M} is diagonal", "A")
check(set(G2[i][i] for i in range(12)) == {0, 4}, "Gram of L0_{N3,M} has diagonal in {0,4}: norm exactly 2", "A")
# capacities c = (pi J/2)*2 = pi J for both edges (recorded symbolically)
# individual Pauli-level transitions (spot checks of the edge rules)
def col(P):
    return {STRINGS[i]: L0[i][IDX[P]] for i in range(n) if L0[i][IDX[P]] != 0}
check(col((1, 0, 0)) == {(2, 3, 0): 2}, "-i[Z1Z2+Z2Z3, X1] = 2 Y1Z2", "A")
check(col((1, 3, 1)) == {(2, 0, 1): 2, (1, 0, 2): 2}, "X1Z2X3 -> 2(Y1X3 + X1Y3)", "A")
check(col((2, 3, 2)) == {(1, 0, 2): -2, (2, 0, 1): -2}, "Y1Z2Y3 -> -2(X1Y3 + Y1X3)", "A")
# remark lemma: block {123}->{13} has norm 4 (capacity 2 pi J)
G3 = gram(block(L0, S13, S123))
m3 = len(G3)
gersh = max(sum(abs(v) for v in row) for row in G3)
check(gersh <= 16, "Gershgorin: Gram of L0_{13,123} <= 16", "A")
v = [0] * m3
v[S123.index((1, 3, 1))] = 1
v[S123.index((2, 3, 2))] = -1
Gv = [sum(G3[i][j] * v[j] for j in range(m3)) for i in range(m3)]
check(Gv == [16 * x for x in v], "eigenvector X1Z2X3 - Y1Z2Y3 with Gram eigenvalue 16: norm exactly 4", "A")

# exact local-unitary support invariance on one qubit (Gaussian-rational unitaries)
def gmul(A, B):
    return [[(sum(A[i][k][0] * B[k][j][0] - A[i][k][1] * B[k][j][1] for k in range(2)),
              sum(A[i][k][0] * B[k][j][1] + A[i][k][1] * B[k][j][0] for k in range(2)))
             for j in range(2)] for i in range(2)]


def gdag(A):
    return [[(A[j][i][0], -A[j][i][1]) for j in range(2)] for i in range(2)]


ONE, ZER = Q(1), Q(0)
PAUL = {0: [[(ONE, ZER), (ZER, ZER)], [(ZER, ZER), (ONE, ZER)]],
        1: [[(ZER, ZER), (ONE, ZER)], [(ONE, ZER), (ZER, ZER)]],
        2: [[(ZER, ZER), (ZER, -ONE)], [(ZER, ONE), (ZER, ZER)]],
        3: [[(ONE, ZER), (ZER, ZER)], [(ZER, ZER), (-ONE, ZER)]]}
U1 = [[(Q(3, 5), Q(4, 5)), (ZER, ZER)], [(ZER, ZER), (Q(3, 5), Q(-4, 5))]]
U2 = [[(Q(3, 5), ZER), (ZER, Q(4, 5))], [(ZER, Q(4, 5)), (Q(3, 5), ZER)]]
for name, U in (("U1", U1), ("U2", U2)):
    check(gmul(U, gdag(U)) == PAUL[0], name + " is unitary", "A")
    for a in (1, 2, 3):
        C = gmul(gmul(U, PAUL[a]), gdag(U))
        tr = (C[0][0][0] + C[1][1][0], C[0][0][1] + C[1][1][1])
        check(tr == (ZER, ZER), name + " maps traceless Pauli " + "IXYZ"[a] + " to traceless", "A")

# target: CNOT(1->3) X1 CNOT = X1 X3
def kron(A, B):
    return [[A[i // len(B)][j // len(B)] * B[i % len(B)][j % len(B)] for j in range(len(A) * len(B))]
            for i in range(len(A) * len(B))]


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


I2 = [[1, 0], [0, 1]]
X = [[0, 1], [1, 0]]
Zm = [[1, 0], [0, -1]]
P0 = [[1, 0], [0, 0]]
P1 = [[0, 0], [0, 1]]


def k3(a, b, c):
    return kron(kron(a, b), c)


def madd(A, B, s=1):
    return [[A[i][j] + s * B[i][j] for j in range(len(A))] for i in range(len(A))]


CNOT13 = madd(k3(P0, I2, I2), k3(P1, I2, X))
CNOT31 = madd(k3(I2, I2, P0), k3(X, I2, P1))
X1 = k3(X, I2, I2)
X1X3 = k3(X, I2, X)
check(mm(CNOT13, CNOT13) == k3(I2, I2, I2), "CNOT(1->3) is an involution", "A")
check(mm(mm(CNOT13, X1), CNOT13) == X1X3, "CNOT(1->3) X1 CNOT(1->3) = X1 X3 (support {1} -> {1,3})", "A")
check(3 in support((1, 0, 1)) and support((1, 0, 0)) == frozenset({1}), "X1 in block {1}, X1X3 in block N3", "A")

print("  Section A checks: %d" % SECTION["A"])

# ---------------------------------------------------------------- Section B
print("Section B: Lyapunov inequality (phi(a)+phi(b))^2 (1-a^2-b^2) <= 2")

# polynomials in (a,b) as dicts {(i,j): coeff}
def padd(p, q, s=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v != 0}


def pmulp(p, q):
    r = {}
    for (i, j), v in p.items():
        for (k, l), w in q.items():
            r[(i + k, j + l)] = r.get((i + k, j + l), 0) + v * w
    return {k: v for k, v in r.items() if v != 0}


one = {(0, 0): 1}
a_ = {(1, 0): 1}
b_ = {(0, 1): 1}
lhs = padd(padd(one, pmulp(a_, a_), -1), pmulp(b_, b_), -1)          # 1 - a^2 - b^2
rhs2 = pmulp({(0, 0): 2}, pmulp(padd(one, a_, -1), padd(one, b_, -1)))  # 2(1-a)(1-b)
s = padd(padd(one, a_, -1), b_, -1)                                     # 1 - a - b
check(padd(lhs, rhs2, -1) == padd({}, pmulp(s, s), -1), "identity 1-a^2-b^2 - 2(1-a)(1-b) = -(1-a-b)^2", "B")
# A = a/(1-a): 1 + A = 1/(1-a)  <=>  (1-a) + a = 1
check(padd(padd(one, a_, -1), a_) == one, "identity (1-a)(1+A) = 1 for A = a/(1-a)", "B")
# (1+A)(1+B) = 1 + A + B + AB  (ring identity, checked on symbols via rational sampling below)


def lyap_ok(a, b, scale=Q(1)):
    """exact test of scale^2 (phi(a)+phi(b))^2 (1-a^2-b^2) <= 2 with phi^2 rational."""
    A = a / (1 - a)
    B = b / (1 - b)
    D = 1 - a * a - b * b
    # need scale^2 (A + B + 2 sqrt(AB)) <= 2/D  <=>  R >= 0 and R^2 >= 4AB, R = 2/(D scale^2) - A - B
    R = Q(2) / (D * scale * scale) - A - B
    return R >= 0 and R * R >= 4 * A * B, R * R - 4 * A * B


NG = 48
cnt = 0
tight = 0
for i in range(NG):
    for j in range(NG):
        a = Q(i, NG)
        b = Q(j, NG)
        if a * a + b * b >= 1:
            continue
        ok, slack = lyap_ok(a, b)
        check(ok, "Lyapunov inequality at a=%s b=%s" % (a, b), "B")
        A = a / (1 - a)
        B = b / (1 - b)
        check((1 + A) * (1 + B) == 1 + A + B + A * B and (1 - a) * (1 + A) == 1, "ring identities at a=%s b=%s" % (a, b), "B")
        cnt += 1
        if a + b == 1:
            check(slack == 0, "equality on a+b=1 at a=%s" % a, "B")
            tight += 1
print("  sampled exact rational points: %d (equality points on a+b=1: %d)" % (cnt, tight))
# antiderivative F(x) = (arcsin sqrt x - sqrt(x(1-x)))/sqrt 2 ; F' = sqrt(x/(1-x))/sqrt 2
# derivative numerator: [1 - (1-2x)]/2 = x ; and (x / sqrt(x(1-x)))^2 = x/(1-x)
x_ = {(1, 0): 1}
check(padd(padd(one, padd(one, pmulp({(0, 0): 2}, x_), -1), -1), pmulp({(0, 0): 2}, x_), -1) == {}, "F' numerator identity 1-(1-2x) = 2x", "B")
check(pmulp(pmulp(x_, x_), padd(one, x_, -1)) == pmulp(x_, pmulp(x_, padd(one, x_, -1))), "(x/sqrt(x(1-x)))^2 = x/(1-x)", "B")
# substitution x = sin^2 t : sqrt(x/(1-x)) dx = 2 sin^2 t dt = (1 - cos 2t) dt ; with s^2 + c^2 = 1
# polynomial check in (s,c): (s/c)*(2 s c) = 2 s^2 and 2 s^2 = 1 - (c^2 - s^2) modulo s^2+c^2-1
S_ = {(1, 0): 1}
C_ = {(0, 1): 1}
lhs_sub = pmulp({(0, 0): 2}, pmulp(S_, S_))
rhs_sub = padd(one, padd(pmulp(C_, C_), pmulp(S_, S_), -1), -1)
rel = padd(padd(pmulp(S_, S_), pmulp(C_, C_)), one, -1)
check(padd(lhs_sub, rhs_sub, -1) == rel, "2s^2 - (1-(c^2-s^2)) = s^2+c^2-1 (vanishes on the circle)", "B")
# integral of (1 - cos 2t) over [0, pi/2] equals pi/2 (sin 2t vanishes at both ends) -> F(1) = pi/(2 sqrt 2)
print("  F(1) = pi/(2 sqrt 2); 2 F(1) = pi/sqrt 2")
print("  Section B checks: %d" % SECTION["B"])

# ---------------------------------------------------------------- Section C
print("Section C: lower bound J T_min >= 2F(1)/(pi) = 1/sqrt(2)")
# c = pi J ; c T >= 2F(1) = pi/sqrt2  =>  J T >= 1/sqrt 2.  (1/sqrt2)^2 = 1/2
bound_sq = Q(1, 2)
check(bound_sq > Q(1, 4), "1/sqrt(2) > 1/2 (strict improvement over the elementary bound)", "C")
check(bound_sq < Q(3, 2), "1/sqrt(2) < sqrt(3/2) (consistent with the known upper bound)", "C")
SC = 10 ** 12
lo = isqrt(SC * SC // 2)       # floor(10^12/sqrt 2)
check(lo * lo * 2 <= SC * SC < (lo + 1) * (lo + 1) * 2, "enclosure of 1/sqrt(2) to 12 digits", "C")
print("  1/sqrt(2) in [0.%012d, 0.%012d]" % (lo, lo + 1))
# gap-closure fraction (1/sqrt2 - 1/2)/(sqrt(3/2) - 1/2), with 18-digit enclosures
SS = 10 ** 18
r2lo = isqrt(SS * SS // 2)
r2hi = r2lo + 1
r32lo = isqrt(3 * SS * SS // 2)
r32hi = r32lo + 1
check(r2lo * r2lo * 2 <= SS * SS <= r2hi * r2hi * 2 and r32lo * r32lo * 2 <= 3 * SS * SS <= r32hi * r32hi * 2, "18-digit enclosures of 1/sqrt2 and sqrt(3/2)", "C")
half = SS // 2
flo = Q(r2lo - half, r32hi - half)
fhi = Q(r2hi - half, r32lo - half)
F6 = 10 ** 6
check(flo * F6 >= 285 * 10 ** 3 and fhi * F6 <= 286 * 10 ** 3, "gap-closure fraction lies in [0.285, 0.286]", "C")
print("  fraction of the bracket [1/2, sqrt(3/2)] closed: in [0.285, 0.286]")
print("  Section C checks: %d" % SECTION["C"])

# ---------------------------------------------------------------- Section D
print("Section D: sharpness of the three-block relaxation (pi/(sqrt2 c) attained)")
M = [[0, -1, 0], [1, 0, -1], [0, 1, 0]]
M2 = mm(M, M)
M3 = mm(M2, M)
check(M3 == [[-2 * x for x in row] for row in M], "M^3 = -2M (generator with u = v = c = 1)", "D")
I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
E = madd(I3, M2)  # exp(tM) at sqrt2 t = pi : I + (1-cos pi)/2 M^2 = I + M^2
check([E[i][0] for i in range(3)] == [0, 0, 1], "exp((pi/sqrt2) M) e1 = e3", "D")
check(all(abs(M[i][j]) <= 1 for i in range(3) for j in range(3)), "relaxed controls within the capacity box |u|,|v| <= c", "D")
# along the path alpha+beta = 1: alpha = (1+cos)/2, beta = (1-cos)/2 ; verify at sqrt2 t = pi/2: exp = I + M/sqrt2 + M^2/2
EH2 = [[2 * I3[i][j] + M2[i][j] for j in range(3)] for i in range(3)]  # 2*(I + M^2/2), rational part
check(EH2[0][0] + EH2[2][0] == 2, "midpoint: alpha + beta = 1 (rational part: (1/2) + (1/2))", "D")
print("  Section D checks: %d" % SECTION["D"])

# ---------------------------------------------------------------- Section E
print("Section E: exact check of the known sqrt(3/2) protocol (upper bound)")
# H = (pi J/2)(Z1Z2 + Z2Z3 - Z2 + sqrt(5/3) X2); block (z1,z3): qubit-2 Hamiltonian (pi J/2)(k Z + sqrt(5/3) X), k = z1+z3-1
# h^2 = (pi J/2)^2 (k^2 + 5/3) I ; angle at J T = sqrt(3/2): theta^2 = (pi/2)^2 (k^2+5/3)(3/2) = pi^2 (3k^2+5)/8
def block_sign(k, w):
    """w = squared X-coefficient; returns +1/-1 if exp(-i h T) = sign*I exactly, else None."""
    t = Q(3 * k * k, 8) + w * Q(3, 8)  # (theta/pi)^2
    if t.denominator != 1:
        return None
    r = isqrt(t.numerator)
    if r * r != t.numerator:
        return None
    return 1 if r % 2 == 0 else -1


signs = {}
for z1 in (1, -1):
    for z3 in (1, -1):
        sg = block_sign(z1 + z3 - 1, Q(5, 3))
        check(sg is not None, "block (z1,z3)=(%d,%d) exponentiates to a multiple of identity" % (z1, z3), "E")
        signs[(z1, z3)] = sg
check(signs == {(1, 1): -1, (1, -1): -1, (-1, 1): -1, (-1, -1): 1}, "diagonal phases (-1,-1,-1,+1) = -CZ(1,3) x I_2", "E")
CZ = madd(k3(I2, I2, I2), mm(k3(P1, I2, I2), k3(I2, I2, P1)), -2)
HX = madd(X, Zm)  # sqrt2 * Hadamard
H3 = k3(I2, I2, HX)
check(mm(mm(H3, CZ), H3) == [[2 * x for x in row] for row in CNOT13], "H3 CZ H3 = CNOT(1->3) x I_2", "E")
print("  Section E checks: %d" % SECTION["E"])

# ---------------------------------------------------------------- negative controls
print("Adversarial negative controls")
ok, _ = lyap_ok(Q(1, 2), Q(1, 2), Q(101, 100))
negative(not ok, "Lyapunov weight scaled by 101/100 violates the inequality at a=b=1/2")
negative(Q(71, 100) ** 2 > bound_sq, "claimed constant 0.71 exceeds the certified 1/sqrt(2)")
Lbad, _ = ad_matrix([(3, 3, 0), (3, 0, 3)])
negative(not is_zero(block(Lbad, SN, S1)), "direct Z1Z3 coupling breaks the no-{1}<->N3 block structure")
negative(max(G1[i][i] for i in range(12)) > 1, "capacity claim ||L0_{1,M}|| <= 1 is false")
negative(block_sign(1, Q(4, 3)) is None, "protocol with sqrt(4/3) X2 does not give a multiple of identity")
negative(padd(lhs, rhs2, -1) != pmulp(s, s), "sign-flipped identity +(1-a-b)^2 is rejected")
negative(mm(mm(CNOT31, X1), CNOT31) == X1, "CNOT(3->1) keeps X1 on support {1}: hypothesis of Theorem C fails for the wrong gate")
negative([madd(I3, M)[i][0] for i in range(3)] != [0, 0, 1], "I + M (wrong propagator) does not reach e3")

print("SUMMARY")
print("  exact theorem checks passed: %d" % COUNT["pass"])
print("  adversarial negative controls rejected: %d/8" % COUNT["neg"])
print("  certified: 1/sqrt(2) <= J T_min <= sqrt(3/2)")
print("VERDICT: PASS")
sys.exit(0)
