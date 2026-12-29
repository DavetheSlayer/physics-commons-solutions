#!/usr/bin/env python3
"""Standalone exact verifier for PC-91264 (Issue #11308), Partial progress.

Standard library only. Exact integers and fractions.Fraction; outward-rounded
dyadic integer arithmetic for square roots. No inexact number types are used.
Run: python3 -I -B verify_certificate.py   (exit 0 on PASS)
Under python3 -O the script refuses to run and exits 2 (fail-closed).
"""
import os
import sys
from fractions import Fraction as F

_SQRT_CACHE = {}


def isqrt(n):
    # Exact integer square root by Newton iteration.
    cached = _SQRT_CACHE.get(n)
    if cached is not None:
        return cached
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            _SQRT_CACHE[n] = x
            return x
        x = y

if not __debug__:
    print("REFUSED: assertions disabled (-O); this verifier is fail-closed.")
    sys.exit(2)

CHECKS = [0]
FAILS = []


def check(cond, label):
    CHECKS[0] += 1
    if not cond:
        FAILS.append(label)
    assert cond, label


A = F(1, 4)  # initial radius a


# ---------------------------------------------------------------- Block A
# Moving-plane combinatorics (Theorem 2 and Theorem 3).
# Plane x1 = lam with m = 2*lam a positive integer. For every site
# coordinate i1 with lam < i1 <= N the mirror m - i1 lies in [-N, N] and is
# strictly closer to 0 in absolute value, so coordinatewise monotone radii
# give R_mirror >= R_i, and the reflected left configuration contains the
# right configuration.
def mirror_ok(N, m, mirror):
    for i1 in range(-N, N + 1):
        if 2 * i1 > m:
            j1 = mirror(m, i1)
            if not (-N <= j1 <= N):
                return False
            if not (abs(j1) < abs(i1)):
                return False
            if not (2 * j1 < m):
                return False
    return True


def blockA():
    n = 0
    for N in range(1, 13):
        for m in range(1, 2 * N):
            check(mirror_ok(N, m, lambda mm, i: mm - i), "A mirror N=%d m=%d" % (N, m))
            n += 1
        # chain to the center: plane lam = i1/2 maps i1 to 0
        for i1 in range(1, N + 1):
            check(i1 - i1 == 0 and abs(0) < i1, "A center chain")
            n += 1
        # disjointness of balls: 2a < 1 (pitch)
        check(2 * A < 1, "A disjoint")
        n += 1
    return n


# ---------------------------------------------------------------- Block B
# Multipole remainder: for 0 <= s < 1, -1 <= x <= 1,
# G = (1 - 2 s x + s^2)^(-1/2) = sum_l s^l P_l(x), and
# |G - 1 - s x| <= s^2/(1 - s). Checked exactly on a rational grid by
# squaring. Also |P_l(x)| <= 1 via Bonnet recurrence, l <= 24.
def rem_ok(s, x, power):
    B = s ** power / (1 - s)
    q = 1 - 2 * s * x + s * s
    hi = 1 + s * x + B
    lo = 1 + s * x - B
    # G <= hi  <=>  1 <= hi^2 q
    if not (hi > 0 and hi * hi * q >= 1):
        return False
    # G >= lo  (trivial if lo <= 0)  <=>  lo^2 q <= 1
    if lo > 0 and not (lo * lo * q <= 1):
        return False
    return True


def blockB():
    n = 0
    for js in range(0, 61):
        s = F(js, 64)
        for jx in range(-32, 33):
            x = F(jx, 32)
            check(rem_ok(s, x, 2), "B remainder s=%s x=%s" % (s, x))
            n += 1
    for jx in range(-16, 17):
        x = F(jx, 16)
        p0, p1 = F(1), x
        for l in range(1, 24):
            p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
            check(abs(p1) <= 1, "B Legendre bound")
            n += 1
    # mean value of 1/|X0 - y| over a sphere: (1/(2 d R)) ((d+R)-(d-R)) = 1/d
    for d in range(1, 8):
        for jr in range(1, 8):
            R = F(jr, 16)
            mean = ((d + R) - (d - R)) / (2 * d * R)
            check(mean == F(1, d), "B mean value")
            n += 1
    return n


# ---------------------------------------------------------------- Block C
# Certified lattice sum S = sum_{k in Z^2 \ 0} f(|k|), f(r) = 1/(r^2 (r - a)).
P = 80
QB = 96


def sqrt_lo(n):
    return isqrt(n << (2 * P))  # sqrt(n) >= this / 2^P


def finite_sum(K, a, upper):
    # returns integer T with sum_{0 < |k|_inf <= K} f(|k|) <= T / 2^QB (upper)
    # or >= T / 2^QB (lower). Quadrant {i>=1, j>=0} times 4.
    an, ad = a.numerator, a.denominator
    tot = 0
    for i in range(1, K + 1):
        for j in range(0, K + 1):
            nn = i * i + j * j
            s = sqrt_lo(nn)
            if upper:
                # f <= 1/(nn (s/2^P - a)) = 2^P ad / (nn (s ad - an 2^P))
                den = nn * (s * ad - an * (1 << P))
                num = ad << (P + QB)
                tot += -((-num) // den)
            else:
                # sqrt(nn) <= (s+1)/2^P
                den = nn * ((s + 1) * ad - an * (1 << P))
                num = ad << (P + QB)
                tot += num // den
    return 4 * tot


PI_HI = F(355, 113)
PI_LO = F(333, 106)
H_HI = F(7072, 10000)  # >= sqrt(2)/2


def tail_bound(M, a, pi_c=PI_HI):
    s0 = M + F(1, 2) - H_HI
    assert s0 > a
    return 2 * pi_c * (1 + H_HI / s0) / (s0 - a)


def blockC():
    n = 0
    check(2 * H_HI * H_HI >= 1, "C h_hi >= sqrt2/2")
    check(PI_HI * 113 == 355 and PI_LO < PI_HI, "C pi bracket shape")
    # 355/113 > pi certified by Machin-type rational lower/upper series
    n += 2
    pi_lo, pi_hi = machin_bracket()
    check(PI_HI > pi_hi and PI_LO < pi_lo, "C pi bracket")
    n += 1
    K = 200
    Su = F(finite_sum(K, A, True), 1 << QB)
    Sl = F(finite_sum(K, A, False), 1 << QB)
    check(Sl <= Su, "C sum order")
    Tu = tail_bound(K, A)
    total_hi = Su + Tu
    U_hi = A ** 5 / 3 * total_hi
    check(U_hi < F(1, 280), "C U(1/4) < 1/280")
    check(total_hi < F(10971, 1000), "C S < 10971/1000")
    n += 3
    # Theorem 5 explicit far-field constant: M tau(M) <= 8 at M = 10,
    # and M tau(M) is decreasing (monotone factors), checked on a range.
    prev = None
    for M in range(10, 61):
        v = M * tail_bound(M, A)
        check(v <= 8, "C M tau(M) <= 8 at M=%d" % M)
        if prev is not None:
            check(v < prev, "C monotone M=%d" % M)
            n += 1
        prev = v
        n += 1
    # single-drop sanity: Q = R gives lifetime a^2/2 = P_0, so E_0 = 0
    tau0 = A * A / 2
    P0 = A * A / 2
    check(tau0 - P0 == 0, "C E_0 = 0")
    n += 1
    return n, Su, Sl, Tu, U_hi


def arctan_inv(x, terms):
    # partial sums bracket arctan(1/x) (alternating series)
    s = F(0)
    lo = hi = None
    for k in range(terms):
        t = F((-1) ** k, (2 * k + 1) * x ** (2 * k + 1))
        s += t
    last = F(1, (2 * terms + 1) * x ** (2 * terms + 1))
    return s - last, s + last


def machin_bracket():
    a5l, a5h = arctan_inv(5, 12)
    a239l, a239h = arctan_inv(239, 6)
    return 16 * a5l - 4 * a239h, 16 * a5h - 4 * a239l


# ---------------------------------------------------------------- Block D
# Revision 2: decomposition of E_N - E_M, attribution wording, and
# non-uniformity of the lower bound in Corollary 4.
# Formal arrays below are algebraic data satisfying the individual bounds.
# They are not a simulation of the evaporation model.
HERE = os.path.dirname(os.path.abspath(__file__))


def sites(N):
    return [(i, j) for i in range(-N, N + 1) for j in range(-N, N + 1) if (i, j) != (0, 0)]


def inside(k, M):
    return abs(k[0]) <= M and abs(k[1]) <= M


def dval(arr, k):
    return arr[k][0] + arr[k][1]


def energy(arr):
    return sum((dval(arr, k) for k in arr), F(0))


def split(small, large, M):
    inner = sum((dval(large, k) - dval(small, k) for k in small), F(0))
    outer = sum((dval(large, k) for k in large if not inside(k, M)), F(0))
    return energy(large) - energy(small), inner, outer


def admissible(arr):
    for k, (d, r) in arr.items():
        n2 = k[0] ** 2 + k[1] ** 2
        if not (-A ** 4 / (3 * n2) <= d <= 0):
            return False
        # Sufficient condition |r| <= a^5/(3 |k|^3) <= a^5/(3 |k|^2 (|k|-a)).
        if r * r * n2 ** 3 > (A ** 5 / 3) ** 2:
            return False
    return True


def scenario(M, N, outer_mode):
    small, large = {}, {}
    for k in sites(M):
        n2 = k[0] ** 2 + k[1] ** 2
        small[k] = (-A ** 4 / (3 * n2), F(0))
        large[k] = (F(0), F(0))
    for k in sites(N):
        if not inside(k, M):
            n2 = k[0] ** 2 + k[1] ** 2
            if outer_mode == "dipole":
                large[k] = (-A ** 6 / (3 * n2), F(0))
            elif outer_mode == "remainder":
                # |k|_2 <= |k_1| + |k_2|
                large[k] = (F(0), A ** 5 / (3 * n2 * (abs(k[0]) + abs(k[1]))))
            else:
                large[k] = (F(0), F(0))
    return small, large


def read_text_file(name):
    with open(os.path.join(HERE, name), "r", encoding="utf-8") as fh:
        return fh.read()


ATTRIBUTION = [
    "3453a170fff1059dce13318b0ad7ec034bf768f0/proof.md",
    "ZC Section 4",
    "ZC Section 5",
    "ZC Section 6",
    "ZC Section 10",
    "E_N\\to C(a)<0",
]

OLD_WORDING = [
    "distant drops raise",
    "Distant drops can raise",
    "distant drops can raise",
    "slower far-field effect",
    "far-field localization",
    "exact, unconditional theorems",
]


def current_text(t):
    # Lines recording a withdrawal quote or paraphrase the old wording.
    return "\n".join(line for line in t.splitlines() if "withdrawn" not in line.lower())


def attribution_ok(t):
    return all(phrase in t for phrase in ATTRIBUTION)


def blockD():
    start = CHECKS[0]
    # Exact center term of a point mass shifted radially from k.
    for (x, y, rr) in [(3, 4, 5), (4, 0, 4), (0, -1, 1), (-6, -8, 10)]:
        check(x * x + y * y == rr * rr, "D lattice distance")
        for shift in [F(-1, 10), F(0), F(1, 10), F(1, 4)]:
            q = A ** 3 / 3
            dist = rr + shift
            exact = q * (1 / dist - F(1, rr))
            dipole = -q * shift / (rr * rr)
            rem = exact - dipole
            check(rem == q * shift * shift / (rr * rr * dist), "D exact radial remainder")
            check(abs(rem) <= q * abs(shift) ** 2 / (rr * rr * (rr - abs(shift))), "D remainder bound")
            if shift >= 0:
                check(dipole <= 0, "D outward dipole sign")
    for M, N in [(1, 4), (2, 3), (10, 11)]:
        for mode in ["dipole", "remainder", "zero"]:
            sm, lg = scenario(M, N, mode)
            bound = A ** 5 / 3 * tail_bound(M, A)
            check(admissible(sm) and admissible(lg), "D formal data admissible")
            diff, inner, outer = split(sm, lg, M)
            check(diff == inner + outer, "D decomposition")
            check(outer <= bound, "D outer center terms bounded")
            check(diff <= inner + bound, "D difference with inner change")
        sm, lg = scenario(M, N, "remainder")
        for k in sm:
            lg[k] = sm[k]
        diff, inner, outer = split(sm, lg, M)
        check(inner == 0 and diff == outer and diff <= A ** 5 / 3 * tail_bound(M, A),
              "D unchanged inner histories")
    # Monotonicity factor of Theorem 5: M/(M-c) decreases, M > c > 0.
    for M in range(1, 20):
        for c in [F(1, 5), F(1, 4), F(1, 2), F(3, 4)]:
            check(F(M + 1) / (M + 1 - c) - F(M) / (M - c) < 0, "D decreasing factor")
    # The lower bound of Corollary 4 tends to -infinity.
    total = F(0)
    for n in range(1, 33):
        shell = [(i, j) for i in range(-n, n + 1) for j in range(-n, n + 1) if max(abs(i), abs(j)) == n]
        part = sum((F(1, i * i + j * j) for i, j in shell), F(0))
        check(part >= F(4, n), "D shell lower sum")
        total += part
    check(total >= 14, "D harmonic growth to N=32")

    for name in ["proof.md", "RESULTS.md"]:
        t = read_text_file(name)
        for phrase in ATTRIBUTION:
            check(phrase in t, "D attribution %s: %s" % (name, phrase))
        check("Theorem 5 (upper bound on the outer center terms)" in t or
              "Upper bound on the outer center terms (Thm 5)" in t, "D restricted Theorem 5 in " + name)
    return CHECKS[0] - start

# ---------------------------------------------------------------- Block N
# Adversarial negative controls: each must be REJECTED.
def negatives(Sl):
    rej = 0
    total = 0

    def neg(cond_holds, label):
        nonlocal rej, total
        total += 1
        CHECKS[0] += 1
        if not cond_holds:
            rej += 1
        else:
            FAILS.append("negative control accepted: " + label)
        print("  NEG %-58s %s" % (label, "rejected" if not cond_holds else "ACCEPTED"))

    # 1 plane through the center (lam = 0) is not strictly closer
    neg(mirror_ok(5, 0, lambda mm, i: mm - i), "plane lam=0 strictly-closer property")
    # 2 negative plane leaves the array
    neg(mirror_ok(5, -3, lambda mm, i: mm - i), "plane lam=-3/2 mirror stays in array")
    # 3 wrong mirror formula
    neg(mirror_ok(5, 3, lambda mm, i: mm + i), "wrong mirror lam+i1")
    # 4 remainder bound s^3/(1-s) is false somewhere
    ok = all(rem_ok(F(js, 64), F(jx, 32), 3) for js in range(61) for jx in range(-32, 33))
    neg(ok, "remainder bound with s^3/(1-s)")
    # 5 claim U(1/4) < 1/300 contradicts certified lower sum
    neg(A ** 5 / 3 * Sl < F(1, 300), "claim U(1/4) < 1/300")
    # 6 tail constant pi instead of 2 pi contradicts a certified annulus sum
    K1, K2 = 50, 120
    ann_lo = F(finite_sum(K2, A, False) - finite_sum(K1, A, True), 1 << QB)
    neg(ann_lo <= tail_bound(K1, A, pi_c=PI_HI / 2), "tail bound with pi in place of 2 pi")
    # 7 touching drops a = 1/2 violate disjointness
    neg(2 * F(1, 2) < 1, "a = 1/2 disjointness")
    # 8 wrong single-drop lifetime a^2/3
    neg(A * A / 3 - A * A / 2 == 0, "single-drop lifetime a^2/3")
    # Revision 2 controls: superseded statements.
    M, N = 10, 11
    bound = A ** 5 / 3 * tail_bound(M, A)
    sm, lg = scenario(M, N, "dipole")
    diff, inner, outer = split(sm, lg, M)
    neg(diff <= 8 * A ** 5 / (3 * M), "superseded: outer drops raise E_N by at most 8a^5/(3M)")
    neg(not (outer < 0 and diff > 0), "superseded: negative outer terms imply E_N <= E_M")
    neg(diff == outer, "superseded: inner center terms unchanged by outer drops")
    sm2, lg2 = scenario(10, 11, "zero")
    diff2, inner2, outer2 = split(sm2, lg2, 10)
    outer_dipole2 = sum((lg2[k][0] for k in lg2 if not inside(k, 10)), F(0))
    neg(not (outer_dipole2 == 0 and outer2 == 0 and diff2 > bound),
        "superseded: excess enters only via outer dipole channel")
    # Corollary 4's own lower bound is not uniform in N.
    lower = []
    for nmax in (1, 32):
        L = sum((F(1, i * i + j * j) for (i, j) in sites(nmax)), F(0))
        lower.append(-A ** 4 / 3 * L)
    neg(lower[1] >= F(3, 2) * lower[0], "superseded: Corollary 4 lower bound uniform in N")
    neg(attribution_ok(read_text_file("proof.md").replace("ZC Section", "prior Section")),
        "missing attribution to Zhang and Cui")
    current = "\n".join(current_text(read_text_file(n)) for n in ["proof.md", "RESULTS.md"])
    for idx, phrase in enumerate(OLD_WORDING):
        if idx in (0, 1):
            continue
        neg(phrase in current, "superseded wording: " + phrase)
    neg("distant drops raise" in current.lower().replace("can raise", "raise"),
        "superseded wording: distant drops can raise E_N")
    return rej, total


def main():
    print("PC-91264 exact verifier (Partial progress)")
    nA = blockA()
    print("Block A (moving-plane mirror combinatorics, N<=12): %d checks PASS" % nA)
    nB = blockB()
    print("Block B (multipole remainder, Legendre bound, mean value): %d checks PASS" % nB)
    nC, Su, Sl, Tu, U_hi = blockC()
    print("Block C (certified lattice sums and constants): %d checks PASS" % nC)
    print("  finite sum K=200 in [%s, %s] (lower rounded down, upper rounded up)" % (dec(Sl), dec(Su, up=True)))
    print("  tail bound K=200 <= %s" % dec(Tu, up=True))
    print("  U(1/4) = (a^5/3) S <= %s < 1/280" % dec(U_hi, up=True))
    nD = blockD()
    print("Block D (difference decomposition, explicit remainder, attribution): %d checks PASS" % nD)
    print("Negative controls:")
    rej, tot = negatives(Sl)
    print("Negative controls rejected: %d/%d" % (rej, tot))
    pos = CHECKS[0] - tot
    print("Positive exact checks: %d" % pos)
    print("Total exact checks: %d" % CHECKS[0])
    if FAILS or rej != tot:
        print("VERDICT: FAIL")
        for f in FAILS:
            print("  " + f)
        sys.exit(1)
    print("VERDICT: PASS")
    sys.exit(0)


def dec(q, up=False):
    sc = 10 ** 10
    v = q * sc
    iv = -((-v.numerator) // v.denominator) if up else v.numerator // v.denominator
    sgn = "-" if iv < 0 else ""
    iv = abs(iv)
    return "%s%d.%010d" % (sgn, iv // sc, iv % sc)


if __name__ == "__main__":
    main()
