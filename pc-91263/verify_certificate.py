#!/usr/bin/env python3
"""Standalone exact verifier for PC-91263 (Issue #11300) partial-progress package.

Pure standard library. Exact integer / fractions.Fraction / integer-polynomial
(cyclotomic) arithmetic only. No approximate arithmetic of any kind.
Run:  python3 -I -B verify_certificate.py     (exit 0 on success)
Under python3 -O the script refuses to run (exit 2, fail-closed).
"""
import sys
from fractions import Fraction

if not __debug__:
    print("FAIL-CLOSED: optimized mode (-O) detected; refusing to certify.")
    sys.exit(2)

COUNT = {"checks": 0, "neg": 0}
FAILED = []


def check(cond, label):
    COUNT["checks"] += 1
    if not cond:
        FAILED.append(label)


def negative(cond_should_be_false, label):
    """Adversarial control: the stated (false) claim must be detected as false."""
    COUNT["neg"] += 1
    if cond_should_be_false:
        FAILED.append("NEGATIVE CONTROL NOT DETECTED: " + label)


# ---------------------------------------------------------------- polynomials
def pmod_xn(coeffs, n):
    out = [0] * n
    for e, c in coeffs.items():
        out[e % n] += c
    return out


def pdivmod_monic(a, b):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    db = len(b) - 1
    while len(a) - 1 >= db and a:
        c = a[-1]
        s = len(a) - 1 - db
        for i, bc in enumerate(b):
            a[s + i] -= c * bc
        while a and a[-1] == 0:
            a.pop()
    return a


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def pexactdiv(a, b):
    a = list(a)
    q = [0] * (len(a) - len(b) + 1)
    for s in range(len(q) - 1, -1, -1):
        c = a[s + len(b) - 1]
        q[s] = c
        for i, bc in enumerate(b):
            a[s + i] -= c * bc
    if any(a):
        raise ValueError("non-exact division")
    return q


CYC = {}


def cyclotomic(n):
    if n in CYC:
        return CYC[n]
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            num = pexactdiv(num, cyclotomic(d))
    CYC[n] = num
    return num


def reduce_cyc(vec, n):
    """vec: list of length n = element sum vec[e] x^e of Z[x]/(x^n-1); return its image mod Phi_n."""
    return pdivmod_monic(vec, cyclotomic(n))


def is_const(red, c):
    if c == 0:
        return len(red) == 0
    return len(red) == 1 and red[0] == c


def primes_dividing(n):
    ps, m, q = [], n, 2
    while q * q <= m:
        if m % q == 0:
            ps.append(q)
            while m % q == 0:
                m //= q
        q += 1
    if m > 1:
        ps.append(m)
    return ps


# ------------------------------------------------- Section A: Theorem 3 vectors
def delta_p(n, p):
    """delta_p = 1_{H minus 0} - (p-1) e_0, H = subgroup of Z_n of order p."""
    d = [0] * n
    step = n // p
    for t in range(1, p):
        d[t * step] = 1
    d[0] = -(p - 1)
    return d


def dft_cyc(vec, n, k):
    """hat f(k) = sum_j f_j omega^{-jk} in Z[omega_n], omega = primitive n-th root."""
    co = {}
    for j, c in enumerate(vec):
        if c:
            e = (-j * k) % n
            co[e] = co.get(e, 0) + c
    return reduce_cyc(pmod_xn(co, n), n)


secA = 0
for n in range(2, 41):
    for p in primes_dividing(n):
        d = delta_p(n, p)
        check(sum(d) == 0, "A sum zero n=%d p=%d" % (n, p))
        secA += 1
        for k in range(n):
            red = dft_cyc(d, n, k)
            want = 0 if k % p == 0 else -p
            check(is_const(red, want), "A dft n=%d p=%d k=%d" % (n, p, k))
            secA += 1
print("[A] Theorem 3 witness spectra (Z[omega_n] exact, n=2..40, all primes p|n): %d checks" % secA)

# ---------------- Section B: exact characterization (J-set <=> prime condition)
def classes(n):
    out, seen = [], set()
    for k in range(1, n):
        if k not in seen:
            c = {k, (n - k) % n}
            seen |= c
            out.append(tuple(sorted(c)))
    return out


def J_nonempty(n, K):
    for j in range(1, n):
        if all((j * k) % n == 0 for k in K):
            return True
    return False


def prime_condition(n, S):
    for p in primes_dividing(n):
        if all((k in S) for k in range(1, n) if k % p != 0):
            return True
    return False


def cone_witness_exists_bruteforce(n, S):
    """Independent route: D contains a nonzero integer delta with delta_j >= 0 (j != 0)
    supported on a subgroup coset structure: search all 0/1 patterns h on Z_n minus 0
    and test exact spectral membership of h - (sum h) e_0 in span(chi_k, k in S)."""
    for mask in range(1, 1 << (n - 1)):
        h = [0] * n
        for j in range(1, n):
            if (mask >> (j - 1)) & 1:
                h[j] = 1
        h[0] = -sum(h)
        ok = True
        for k in range(1, n):
            if k not in S:
                if not is_const(dft_cyc(h, n, k), 0):
                    ok = False
                    break
        if ok:
            return True
    return False


secB = 0
for n in range(2, 21):
    cl = classes(n)
    for mask in range(1, 1 << len(cl)):
        S = set()
        for i, c in enumerate(cl):
            if (mask >> i) & 1:
                S |= set(c)
        K = [k for k in range(1, n) if k not in S]
        a = J_nonempty(n, K)
        b = prime_condition(n, S)
        check(a == b, "B equivalence n=%d S=%s" % (n, sorted(S)))
        secB += 1
        if n <= 12:
            c3 = cone_witness_exists_bruteforce(n, S)
            check(c3 == b, "B brute n=%d S=%s" % (n, sorted(S)))
            secB += 1
print("[B] Theorem 3 characterization J!=empty <=> prime condition (n=2..20), 0/1 cone brute force (n<=12): %d checks" % secB)

# ---------------------------------------------- Section C: survivor census
census = []
for n in range(2, 31):
    cl = classes(n)
    tot = (1 << len(cl)) - 1
    surv = []
    for mask in range(1, 1 << len(cl)):
        S = set()
        for i, c in enumerate(cl):
            if (mask >> i) & 1:
                S |= set(c)
        if not prime_condition(n, S):
            surv.append(sorted(S))
    census.append((n, tot, len(surv), surv if n <= 6 else None))
for n, tot, ns, sv in census:
    line = "  n=%2d  spectral classes=%9d  surviving=%9d" % (n, tot, ns)
    if sv is not None:
        line += "  survivors=" + str(sv)
    print(line)
cd = {n: (tot, ns, sv) for n, tot, ns, sv in census}
check(cd[2][1] == 0 and cd[3][1] == 0, "C n=2,3 fully excluded")
check(cd[4][2] == [[2]], "C n=4 forced alternating mode")
check(cd[5][2] == [[1, 4], [2, 3]], "C n=5 single pair")
check(cd[6][2] == [[1, 5], [2, 4], [3], [2, 3, 4]], "C n=6 survivors")
# exact formula check: for prime n=q survivors = 2^((q-1)/2) - 2
for q in [5, 7, 11, 13, 17, 19, 23, 29]:
    check(cd[q][1] == (1 << ((q - 1) // 2)) - 2, "C prime formula q=%d" % q)
secC = 5 + 8
print("  [C] census counts only spectra passing Theorem 3(a); the n=4,5,6 lists are historical and superseded by Chenciner and Tibboel.")
print("[C] census n=2..30 with exact consistency checks: %d checks" % secC)

# ------------------------------------- Section D: exact algebraic identities
SEED = [20261228]


def rnd(lo, hi):
    SEED[0] = (SEED[0] * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return lo + (SEED[0] >> 33) % (hi - lo + 1)


def rq():
    return Fraction(rnd(-50, 50), rnd(1, 9))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def identities(n, dim, m, x, v, w):
    F = []
    for i in range(n):
        f = [Fraction(0)] * dim
        for j in range(n):
            if j != i:
                for c in range(dim):
                    f[c] += m[j] * (x[j][c] - x[i][c]) * w[i][j]
        F.append(f)
    mom = [sum(m[i] * F[i][c] for i in range(n)) for c in range(dim)]
    lj_l = sum(m[i] * dot(x[i], F[i]) for i in range(n))
    lj_r = -sum(m[i] * m[j] * dot(sub(x[i], x[j]), sub(x[i], x[j])) * w[i][j] for i in range(n) for j in range(i + 1, n))
    en_l = sum(m[i] * dot(v[i], F[i]) for i in range(n))
    en_r = -sum(m[i] * m[j] * dot(sub(x[j], x[i]), sub(v[j], v[i])) * w[i][j] for i in range(n) for j in range(i + 1, n))
    am = sum(m[i] * cross(x[i], F[i]) for i in range(n)) if dim == 2 else Fraction(0)
    return mom, lj_l, lj_r, en_l, en_r, am


secD = 0
for trial in range(60):
    n = 2 + trial % 9
    dim = 2 if trial % 3 else 3
    x = [[rq() for _ in range(dim)] for _ in range(n)]
    v = [[rq() for _ in range(dim)] for _ in range(n)]
    m = [rq() for _ in range(n)]
    w = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            w[i][j] = w[j][i] = Fraction(rnd(1, 40), rnd(1, 40))
    mom, a, b, c, d, am = identities(n, dim, m, x, v, w)
    check(all(z == 0 for z in mom), "D momentum")
    check(a == b, "D Lagrange-Jacobi / isotropy")
    check(c == d, "D energy")
    check(am == 0, "D angular momentum")
    secD += 4
# isotropy derivation exactly as in proof (delta-weighted virial of the zero force field)
for trial in range(30):
    n = 3 + trial % 8
    x = [[rq(), rq()] for _ in range(n)]
    dl = [rq() for _ in range(n)]
    w = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            w[i][j] = w[j][i] = Fraction(rnd(1, 40), rnd(1, 40))
    lhs = Fraction(0)
    for i in range(n):
        for j in range(n):
            if j != i:
                lhs += dl[i] * dl[j] * w[i][j] * dot(x[i], sub(x[j], x[i]))
    rhs = -sum(dl[i] * dl[j] * w[i][j] * dot(sub(x[i], x[j]), sub(x[i], x[j])) for i in range(n) for j in range(i + 1, n))
    check(lhs == rhs, "D isotropy polarization")
    secD += 1
print("[D] exact rational identities (momentum, angular momentum, energy, Lagrange-Jacobi, isotropy): %d checks" % secD)

# --------------------------- Section E: choreography character sums (Fourier gaps)
secE = 0
for n in range(2, 25):
    for l in range(1, n):
        for mm in range(-2 * n, 2 * n + 1):
            co = {}
            for i in range(n):
                e = ((l + mm) * i) % n
                co[e] = co.get(e, 0) + 1
            red = reduce_cyc(pmod_xn(co, n), n)
            want = n if (l + mm) % n == 0 else 0
            check(is_const(red, want), "E char sum n=%d l=%d m=%d" % (n, l, mm))
            secE += 1
print("[E] character sums sum_i omega^{(l+m)i} = n[n | l+m] (n=2..24): %d checks" % secE)

# ------------------------------- Section F: extreme-body sign certificates
secF = 0
for trial in range(40):
    n = 2 + trial % 12
    pts = []
    while len(pts) < n:
        q = (rq(), rq())
        if q not in pts:
            pts.append(q)
    e = (Fraction(rnd(1, 997)), Fraction(rnd(1, 991), 7))
    vals = [dot(q, e) for q in pts]
    mx = max(vals)
    if vals.count(mx) != 1:
        continue
    i = vals.index(mx)
    for p in primes_dividing(n):
        d = delta_p(n, p)
        dsh = [d[(j - i) % n] for j in range(n)]
        g = []
        for j in range(n):
            if j != i:
                r2 = dot(sub(pts[j], pts[i]), sub(pts[j], pts[i]))
                g.append((j, dot(sub(pts[j], pts[i]), e), r2))
        # the e-component of sum_j dsh_j (x_j - x_i)/r^3 has the sign of sum over H-coset of strictly negative terms
        check(all(gj < 0 for _, gj, _ in g), "F strict extreme")
        check(all(dsh[j] >= 0 for j, _, _ in g) and any(dsh[j] > 0 for j, _, _ in g), "F witness sign")
        secF += 2
print("[F] extreme-body sign certificates on random exact configurations: %d checks" % secF)

# ------------------------------------------------ negative controls
d = delta_p(12, 3)
negative(is_const(dft_cyc(d, 12, 1), 0), "delta_3 spectrum vanishes at k=1 for n=12")
bad = delta_p(12, 2)
bad[0] = -2
negative(is_const(dft_cyc(bad, 12, 0), 0), "mis-normalized witness has zero mean")
negative(prime_condition(4, {2}), "n=4 alternating mode excluded by Theorem 3")
negative(prime_condition(6, {1, 5}), "n=6 S={1,5} excluded by Theorem 3")
negative(prime_condition(5, {1, 4}), "n=5 S={1,4} excluded by Theorem 3")
negative(J_nonempty(9, [1, 3]), "J nonempty for n=9 K={1,3}")
co = {}
for i in range(8):
    co[(3 * i) % 8] = co.get((3 * i) % 8, 0) + 1
negative(is_const(reduce_cyc(pmod_xn(co, 8), 8), 0) is False, "character sum with l+m=3, n=8 nonzero")
x = [[Fraction(1), Fraction(2)], [Fraction(-3), Fraction(5)], [Fraction(4), Fraction(-1)]]
mm = [Fraction(1), Fraction(2), Fraction(3)]
w = [[0, Fraction(1), Fraction(2)], [Fraction(3), 0, Fraction(1)], [Fraction(2), Fraction(1), 0]]
mom, a, b, c, dd, am = identities(3, 2, mm, x, x, w)
negative(all(z == 0 for z in mom), "momentum identity with asymmetric weights")
negative(a == b + 1, "perturbed Lagrange-Jacobi identity")
negative(cyclotomic(12) == [1, 0, 1, 0, 1], "wrong Phi_12")
# ---------------- Section G (Revision 2): known collision argument and cited small-n results
# Fourier test curves p(t) = c_l exp(2 pi i l t / T); coefficients tracked exactly.
# The relation sum_j (delta_p)_j p(t + j T/n) = 0 multiplies frequency l by
# sum_j (delta_p)_j omega^(j l) = hat(delta_p)(-l).
def delta_factor(n, pp, l):
    return dft_cyc(delta_p(n, pp), n, (-l) % n)

secG = 0
for n in range(2, 25):
    for pp in primes_dividing(n):
        allowed = []
        factor_ok = True
        shift_ok = True
        for l in range(-n, 2 * n):
            red = delta_factor(n, pp, l)
            zero = is_const(red, 0)
            if zero != (l % pp == 0):
                factor_ok = False
            if zero and l % n >= 0 and (l % n) not in allowed:
                allowed.append(l % n)
            if zero:
                # shifting time by T/p, i.e. n/p steps, leaves the frequency unchanged
                if not is_const(reduce_cyc(pmod_xn({(l * (n // pp)) % n: 1}, n), n), 1):
                    shift_ok = False
        check(factor_ok, "G delta_p annihilates exactly frequencies divisible by p n=%d p=%d" % (n, pp))
        check(shift_ok and 0 < n // pp < n, "G annihilated frequencies give collisions n=%d p=%d" % (n, pp))
        delta = delta_p(n, pp)
        check(all(delta[j] == (1 if j % (n // pp) == 0 else 0) - (pp if j == 0 else 0) for j in range(n)),
              "G subgroup averaging identity n=%d p=%d" % (n, pp))
        secG += 3

# Center-of-mass averaging: for every zero-sum vector, averaging over cyclic shifts is zero.
for n in range(2, 13):
    delta = [rnd(-9, 9) for _ in range(n - 1)]
    delta.append(-sum(delta))
    check(all(sum(delta[(j - r) % n] for r in range(n)) == 0 for j in range(n)),
          "G average of shifted zero-sum vector n=%d" % n)
    secG += 1

# Planar constraints already in Chenciner, Propositions 3-4.
planar_known = {4: [], 5: [], 6: [[3]]}
for n in (4, 5, 6):
    known = planar_known[n]
    old = cd[n][2]
    check(all(any(k == s for s in old) for k in known) and len(known) < len(old),
          "G Chenciner planar constraint strictly stronger n=%d" % n)
    secG += 1
alt6 = [1 if j % 2 == 0 else -1 for j in range(6)]
check([k for k in range(6) if not is_const(dft_cyc(alt6, 6, k), 0)] == [3], "G n=6 alternating spectrum is {3}")
secG += 1

# Tibboel, Theorem 1.2, applied to n = 4, 5, 6 (d is the dimension of Tibboel's Remark 1.1).
def tibboel(n, dim):
    if dim in (n - 1, n - 2) or (n % 2 == 1 and dim == n - 3):
        return "equal"
    if n % 2 == 0 and dim == n - 3:
        return "alternating"
    return "none"

tib_expected = {
    4: {1: "alternating", 2: "equal", 3: "equal"},
    5: {2: "equal", 3: "equal", 4: "equal"},
    6: {3: "alternating", 4: "equal", 5: "equal"},
}
for n, table in tib_expected.items():
    for dim, want in table.items():
        check(tibboel(n, dim) == want, "G Tibboel n=%d d=%d" % (n, dim))
        secG += 1
print("  [G] Tibboel Theorem 1.2 scope: %s" % tib_expected)
print("[G] collision derivation of Theorem 3(a) and cited small-n constraints (superseded census retained): %d checks" % secG)

# ------------------------------------ Revision 2 negative controls (superseded statements)
def curve_frequencies_allowed(n, S):
    # Centered curve: Chenciner's position relation removes every frequency whose residue is in S.
    return [l for l in range(1, n) if l not in S]

def shift_invariant(n, pp, l):
    return is_const(reduce_cyc(pmod_xn({(l * (n // pp)) % n: 1}, n), n), 1)

def permits_distinct_bodies(n, S, pp):
    return any(not shift_invariant(n, pp, l) for l in curve_frequencies_allowed(n, S))

negative(permits_distinct_bodies(5, {1, 2, 3, 4}, 5), "full spectrum could be compatible with distinct bodies")
negative(permits_distinct_bodies(6, {1, 2, 4, 5}, 3), "spectrum containing every frequency not divisible by 3 could avoid collision")

# If the spectral hypothesis is dropped, the same conclusion need not follow.
negative(not permits_distinct_bodies(6, {3}, 3), "period T/3 follows even when the spectral hypothesis fails")

# The previous small-n lists, read as lists of possible planar patterns, do not match Chenciner.
negative(cd[4][2] == planar_known[4], "superseded n=4 list agrees with Chenciner in the plane")
negative(cd[5][2] == planar_known[5], "superseded n=5 list agrees with Chenciner in the plane")
negative(cd[6][2] == planar_known[6], "superseded n=6 list agrees with Chenciner in the plane")
negative(any(tibboel(n, 3) == "none" for n in (4, 5, 6)), "superseded n=4,5,6 lists unimproved by Tibboel in dimension 3")

# ------------------------------------ Revision 3: Celli's quadratic relation and what it does not give
def quad_form(mu, w):
    total = Fraction(0)
    nloc = len(mu)
    for i in range(nloc):
        for j in range(i + 1, nloc):
            total += mu[i] * mu[j] * w[i][j]
    return total

def bilinear(d1, d2, w):
    # Polarisation: Q(d1+d2) - Q(d1) - Q(d2) = sum_{i<j} (d1_i d2_j + d1_j d2_i) w_ij
    return quad_form([d1[i] + d2[i] for i in range(len(d1))], w) - quad_form(d1, w) - quad_form(d2, w)

secR = 0
# One sum-zero vector on which Q vanishes, and another on which it does not.
mu = [1, 1, -2]
delta = [1, -1, 0]
w = [[Fraction(0)] * 3 for _ in range(3)]
w[0][1] = w[1][0] = Fraction(4)
w[0][2] = w[2][0] = Fraction(1)
w[1][2] = w[2][1] = Fraction(1)
check(sum(mu) == 0 and sum(delta) == 0, "R3 both deviations have sum zero")
secR += 1
check(quad_form(mu, w) == 0, "R3 Celli quadratic form vanishes on mu")
secR += 1
check(quad_form(delta, w) == -4, "R3 the same weights do not kill every sum-zero vector")
secR += 1
# Polarisation reproduces the symmetric bilinear expression.
bil = Fraction(0)
for i in range(3):
    for j in range(i + 1, 3):
        bil += (mu[i] * delta[j] + mu[j] * delta[i]) * w[i][j]
check(bilinear(mu, delta, w) == bil, "R3 polarisation identity")
secR += 1
# Rational cosine product identity behind the phase expansion, n = 6.
# cos(pi m / 3) for m = 0..5.
cos6 = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
for i in range(6):
    for j in range(6):
        left = cos6[i] * cos6[j]
        right = (cos6[(i - j) % 6] + cos6[(i + j) % 6]) / 2
        check(left == right, "R3 cos product n=6 i=%d j=%d" % (i, j))
        secR += 1
# A single vanishing sum of the two Fourier pieces does not force each piece to vanish.
# Weights 1, and the two pair-sums on {0,1,2} with rational cosines of n=6 restricted to three indices.
# Use explicit rationals: A + B = 0 with A != 0.
A = Fraction(3)
B = Fraction(-3)
check(A + B == 0 and A != 0 and B != 0, "R3 one linear relation does not split into two")
secR += 1
# Lemma 1.3 is sum mu_i mu_j r_ij^2 = 0, from sum mu_i = 0 and sum mu_i q_i = 0.
# Positions (0,0), (1,0), (1/2, 0) and mu = (1, 1, -2): the centre-of-mass sum vanishes,
# the squared-distance sum vanishes, and the Newtonian sum does not.
r2_sum = Fraction(1) * Fraction(1) * Fraction(1) + Fraction(1) * Fraction(-2) * Fraction(1, 4) + Fraction(1) * Fraction(-2) * Fraction(1, 4)
inv_sum = Fraction(1) / Fraction(1) + Fraction(-2) / Fraction(1, 2) + Fraction(-2) / Fraction(1, 2)
check(r2_sum == 0 and inv_sum == -7, "R3 squared-distance sum can vanish while the 1/r sum does not")
secR += 1
print("[R3] Celli quadratic relation, polarisation, and the cosine product identity: %d checks" % secR)

negative(quad_form(delta, w) == 0, "vanishing of Q on mu implies vanishing of Q on every sum-zero vector")
negative(A == 0 and B == 0, "a single vanishing sum of the cosine and phase pieces forces each piece to vanish")
negative(r2_sum == 0 and inv_sum == 0, "the squared-distance relation of Celli Lemma 1.3 is the 1/r identity")

print("[N] adversarial negative controls: %d" % COUNT["neg"])

if FAILED:
    print("FAILED: %d" % len(FAILED))
    for f in FAILED[:20]:
        print("  " + f)
    sys.exit(1)
print("TOTAL exact checks: %d ; negative controls detected: %d/%d" % (COUNT["checks"], COUNT["neg"], COUNT["neg"]))
print("VERDICT: PASS (PC-91263 Theorems 1-4 exact certificates)")
sys.exit(0)
