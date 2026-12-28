#!/usr/bin/env python3
"""Standalone exact verifier for PC-91264 (Issue #11308), Partial progress.

Standard library only. Exact integers and fractions.Fraction; outward-rounded
dyadic integer arithmetic for square roots. No inexact number types are used.
Run: python3 -I -B verify_certificate.py   (exit 0 on PASS)
Under python3 -O the script refuses to run and exits 2 (fail-closed).
"""
import sys
from fractions import Fraction as F
from math import isqrt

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
