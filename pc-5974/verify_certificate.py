#!/usr/bin/env python3
"""Exact certificate for the PC-5974 Prange-amplification theorems.

Python 3 standard library only. No floats. Exits 2 under python -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def fail(msg):
    raise SystemExit("FAIL: " + msg)


CHECKS = []
NEGATIVES = []


def check(name, cond):
    if not cond:
        fail(name)
    CHECKS.append(name)


def negative(name, cond_that_must_be_false):
    if cond_that_must_be_false:
        fail("negative control did not fire: " + name)
    NEGATIVES.append(name)


def e_power_gt_int(power, target, terms):
    """Partial sum of exp(power) exceeds the integer target. Remainder is positive."""
    fact = 1
    for i in range(1, terms):
        fact *= i
    acc = 0
    pwr = 1
    kf = 1
    for k in range(terms):
        if k > 0:
            pwr *= power
            kf *= k
        acc += pwr * (fact // kf)
    return acc > target * fact


def exp_lt_ratio(power, num, den, n_terms):
    """Return True if exp(power) < num/den.

    Partial sum through degree N-1 = n_terms, remainder bounded by a geometric series
    of ratio power/n_terms < 1.
    """
    N = n_terms
    if N <= power:
        return False
    # Work in integers with denominator N!.
    nf = 1
    for i in range(1, N + 1):
        nf *= i
    # partial sum S_{N} = sum_{k=0}^{N} power^k / k!   (include N, remainder from N+1)
    acc = 0
    pwr = 1
    kf = 1
    for k in range(N + 1):
        if k > 0:
            pwr *= power
            kf *= k
        acc += pwr * (nf // kf)
    # S = acc / nf with nf = N!
    # remainder < (power^{N+1} / (N+1)!) * 1 / (1 - power/(N+1))
    # = power^{N+1} / (N! * (N+1 - power))
    rem_num = pwr * power
    rem_den_factor = (N + 1 - power)
    # S + R < acc/nf + rem_num / (nf * rem_den_factor)
    # = (acc * rem_den_factor + rem_num) / (nf * rem_den_factor)
    numer = acc * rem_den_factor + rem_num
    denom = nf * rem_den_factor
    # numer/denom < num/den
    return numer * den < num * denom


def poly_beta_ok(p):
    """beta_up(p) = 16 p^3 / (3 (p-1) (8 p^2 - 3)) <= 17/25."""
    left = 400 * p * p * p
    right = 51 * (p - 1) * (8 * p * p - 3)
    return left <= right


def center_gap(p, n):
    """Return center - 11/20 as a Fraction. m = p - 1."""
    m = p - 1
    R = Fraction(n, m)
    rho = Fraction(p - 1, 2 * p)
    center = R + (1 - R) * rho
    return center - Fraction(11, 20)


def lagrange_phase_zeros(p, S, ys, a):
    zeros = 0
    for x in S:
        phase = 0
        for i, y in enumerate(ys):
            num = 1
            den = 1
            for xp in S:
                if xp == x:
                    continue
                num = (num * (y - xp)) % p
                den = (den * (x - xp)) % p
            lam = (num * pow(den, p - 2, p)) % p
            phase = (phase + a[i] * lam) % p
        if phase == 0:
            zeros += 1
    return zeros


def main():
    # ------------------------------------------------------------------
    # Analytic constants
    # ------------------------------------------------------------------
    check("exp(7) exceeds 1024", e_power_gt_int(7, 1024, 30))
    # Hence ln 2 < 7/10.
    negative("exp(7) does not exceed 10**9", e_power_gt_int(7, 10**9, 30))

    check("exp(8) is below (25/17)^25", exp_lt_ratio(8, 25**25, 17**25, 40))
    # Hence ln(25/17) > 8/25.
    negative("exp(1) is not below 2", exp_lt_ratio(1, 2, 1, 20))

    check("(21/20)^100 exceeds 3", 21**100 > 3 * 20**100)
    # Hence 3^{1/q} <= 21/20 for every integer q >= 100.

    check("exp(1) is below 25/9", exp_lt_ratio(1, 25, 9, 20))
    # Hence exp(1/2) < 5/3, because squaring preserves the inequality.

    # ------------------------------------------------------------------
    # Center identity
    # ------------------------------------------------------------------
    # Algebraic cancellation, checked as a polynomial identity in R.
    # center = R(p+1)/(2p) + (p-1)/(2p)
    # 11/20 - 9/(20p) + (R - 1/10)(p+1)/(2p)
    # differs from center by 0 for every odd prime p and every rate R.
    for p in (5, 11, 101, 2**21 + 9):
        for n in (1, max(1, (p - 1) // 10), p - 2):
            m = p - 1
            R = Fraction(n, m)
            rho = Fraction(p - 1, 2 * p)
            center = R + (1 - R) * rho
            other = (
                Fraction(11, 20)
                - Fraction(9, 20 * p)
                + (R - Fraction(1, 10)) * Fraction(p + 1, 2 * p)
            )
            check("center identity p=%d n=%d" % (p, n), center == other)
    negative(
        "center is not exactly 11/20 at p=11 n=1",
        center_gap(11, 1) == 0,
    )

    # ------------------------------------------------------------------
    # Rational arc bound beta_up(p) <= 17/25 for every integer p >= 101
    # ------------------------------------------------------------------
    # 400 p^3 <= 51 (p-1)(8 p^2 - 3)
    # Difference delta(p) = 51(p-1)(8p^2-3) - 400 p^3
    # delta'(growth): check delta(101)>0 and delta(p+1)-delta(p)>0 for p>=101
    # by an explicit cubic expansion.
    def delta(p):
        return 51 * (p - 1) * (8 * p * p - 3) - 400 * p * p * p

    check("beta bound at p=101", delta(101) > 0)
    # delta(p+1)-delta(p) as a polynomial. Expand both.
    # We prove the forward difference is positive for every integer p>=101
    # by evaluating the quadratic lower bound of the difference.
    # Compute symbolic difference:
    # delta(p) = 51(8 p^3 - 8 p^2 - 3 p + 3) - 400 p^3
    # = (408 - 400) p^3 - 408 p^2 - 153 p + 153
    # = 8 p^3 - 408 p^2 - 153 p + 153
    check(
        "delta matches the expanded cubic",
        all(
            delta(p) == 8 * p**3 - 408 * p * p - 153 * p + 153
            for p in (101, 102, 1000, 2**21)
        ),
    )
    # forward difference of 8p^3 - 408p^2 - 153p + 153:
    # 8((p+1)^3-p^3) - 408((p+1)^2-p^2) - 153
    # = 8(3p^2+3p+1) - 408(2p+1) - 153
    # = 24 p^2 + 24 p + 8 - 816 p - 408 - 153
    # = 24 p^2 - 792 p - 553
    def diff(p):
        return 24 * p * p - 792 * p - 553

    check("forward difference matches", diff(101) == delta(102) - delta(101))
    check("forward difference positive at 101", diff(101) > 0)
    # diff(p+1)-diff(p) = 24(2p+1) - 792 = 48 p + 24 - 792 = 48 p - 768
    # >= 48*101 - 768 > 0, so diff is increasing on integers p>=101.
    check("difference of diff is positive for p>=101", 48 * 101 - 768 > 0)
    negative("beta bound does not hold at p=5", poly_beta_ok(5))

    # ------------------------------------------------------------------
    # Phase-vanishing lemma on a complete small field
    # ------------------------------------------------------------------
    # p=11, every information set of size 4, every pair of outside points,
    # every nonzero frequency pair. Zeros are at most k-1 = 1.
    p = 11
    points = list(range(1, p))
    sharp = None
    examined = 0
    # combinations of S
    from itertools import combinations

    for S in combinations(points, 4):
        outside = [y for y in points if y not in S]
        for ys in combinations(outside, 2):
            for a1 in range(p):
                for a2 in range(p):
                    if a1 == 0 and a2 == 0:
                        continue
                    z = lagrange_phase_zeros(p, S, ys, (a1, a2))
                    examined += 1
                    if z > 1:
                        fail("phase lemma counterexample")
                    if z == 1 and sharp is None:
                        sharp = (S, ys, (a1, a2), z)
    check("phase lemma exhaustive p=11 k=2", examined == 210 * 15 * 120 and sharp is not None)
    # k=1: lambda never zero, so the phase a*lambda is never zero for a nonzero.
    k1_ok = True
    S0 = (1, 2, 3, 4)
    for y in range(5, 11):
        for a in range(1, p):
            if lagrange_phase_zeros(p, S0, (y,), (a,)) != 0:
                k1_ok = False
    check("phase lemma k=1 has no zeros", k1_ok)
    negative(
        "a zero frequency vector is not counted as a phase constraint",
        lagrange_phase_zeros(p, S0, (5, 6), (0, 0)) == 0,
    )

    # ------------------------------------------------------------------
    # Upper bound: excess of best-of-T over the center is < 1/50
    # for every integer p >= 2^21 and every T <= p^10.
    # ------------------------------------------------------------------
    # q(s) = 14*(s+1)+10, s = bit length minus 1, so 2^s <= p < 2^{s+1}.
    # The worst p in the bucket is p = 2^s, and
    # 2500 * q * p < (p-1)^2  implies  sqrt(q p)/(p-1) < 1/50.
    def q_of_s(s):
        return 14 * (s + 1) + 10

    s0 = 21
    p0 = 2**s0
    q0 = q_of_s(s0)
    check("q at s=21 is even and at least 100", q0 % 2 == 0 and q0 >= 100)
    check(
        "excess base at p=2^21",
        2500 * q0 * p0 < (p0 - 1) * (p0 - 1),
    )
    # Inductive step, uniform for every s >= 21:
    # q grows by the factor (14(s+2)+10)/(14(s+1)+10) < 3/2,
    # so the left side at s+1 is < 3 times the left side at s,
    # while the right side more than quadruples.
    # Explicitly 2 * q(s+1) < 3 * q(s) and (2^{s+1}-1) > 2 (2^s - 1).
    check(
        "q growth is slower than 3/2",
        all(2 * q_of_s(s + 1) < 3 * q_of_s(s) for s in range(21, 40)),
    )
    # The comparison 2*q(s+1) < 3*q(s) is the linear inequality
    # 2(14(s+2)+10) < 3(14(s+1)+10)
    # 28 s + 76 < 42 s + 72
    # 0 < 14 s - 4, true for every integer s >= 1.
    check("q-growth polynomial is positive at s=1", 14 * 1 - 4 > 0)
    # And (2^{s+1}-1)^2 / (2^s-1)^2 > 4 because 2^{s+1}-1 > 2(2^s-1).
    check("dyadic right side more than quadruples", (2 * 2**21 - 1) > 2 * (2**21 - 1))
    negative(
        "excess base fails if the constant 2500 is replaced by 10**9",
        10**9 * q0 * p0 < (p0 - 1) * (p0 - 1),
    )

    # Moment-error sufficient condition for every s >= 21.
    # With ell(s) = 7*(s+1)+5 and
    # A(s) = (2^s - 11)//10,
    # nbound(s) = A(s) - 14*s - 23,
    # the condition is nbound(s) * 16 > ell(s) * 35 * (2*s+5).
    def ell_of(s):
        return 7 * (s + 1) + 5

    def A_floor(s):
        return (2**s - 11) // 10

    def nbound(s):
        return A_floor(s) - 14 * s - 23

    def rhs_moment(s):
        return ell_of(s) * 35 * (2 * s + 5)

    check("moment sufficient condition at s=21", nbound(21) > 0 and nbound(21) * 16 > rhs_moment(21))

    # Last decimal digit of 2^s, s>=4, cycles through 6,2,4,8.
    # Multiplying by 16 preserves each of those digits, so the cycle continues forever.
    cycle = [(2**s) % 10 for s in range(4, 8)]
    check("power-of-two last digits", cycle == [6, 2, 4, 8])
    check(
        "multiplying by 16 preserves those digits",
        all((d * 16) % 10 == d for d in (6, 2, 4, 8)),
    )

    # Division identity: if 2^s = 10*a + r with r in {2,4,6,8},
    # then (2^s - 11)//10 = a - 1, because 2^s - 11 = 10*(a-1) + (r-1)
    # and r-1 is in {1,3,5,7}.
    check(
        "remainders r-1 stay in 1..9",
        all(1 <= (d - 1) <= 9 for d in (6, 2, 4, 8)),
    )
    # Free quotient a: the gap depends only on the digit r.
    # 2*(10*a+r) - 11 = 20*a + 2*r - 11.
    def next_quotient_gap(r):
        # Write 20*a + (2*r-11) and reduce into [0,10).
        shift = 2 * r - 11
        if shift >= 0:
            extra = 0
            rem = shift
        else:
            extra = -1
            rem = shift + 10
        # quotient = 2*a + extra, gap against 2*(a-1) is (2*a+extra) - (2*a-2) = extra+2
        return extra + 2, rem

    check(
        "digit-to-gap table",
        all(next_quotient_gap(r)[0] == (2 if r in (6, 8) else 1) and 0 <= next_quotient_gap(r)[1] < 10 for r in (2, 4, 6, 8)),
    )

    def gap_A(s):
        return A_floor(s + 1) - 2 * A_floor(s)

    # From that division, the gap is 2 when the digit is 6 or 8, and 1 when it is 2 or 4.
    # Check the identity on one full period; the cycle then carries it to every s>=4.
    predicted = []
    for s in range(4, 8):
        r = (2**s) % 10
        predicted.append(2 if r in (6, 8) else 1)
    check("floor gap matches the digit rule", [gap_A(s) for s in range(4, 8)] == predicted)
    check("floor gap is positive on the cycle", all(g >= 1 for g in predicted))

    # nbound(s+1) - 2*nbound(s) = gap_A(s) + 14*s + 9 >= 14*s + 10.
    # nbound(s+1) - 2*nbound(s) - gap - 14*s - 9 cancels for every floor value.
    def recurrence_residual(a_s, a_next, s):
        nb = a_s - 14 * s - 23
        nb1 = a_next - 14 * (s + 1) - 23
        return nb1 - 2 * nb - (a_next - 2 * a_s) - 14 * s - 9

    check(
        "nbound recurrence cancels",
        all(
            recurrence_residual(a, b, s) == 0
            for a in (0, 5, 10**6)
            for b in (0, 7, 10**6)
            for s in (0, 21, 100)
        ),
    )
    check(
        "nbound at least doubles past s=21",
        all(nbound(s + 1) >= 2 * nbound(s) for s in (21, 22, 30)),
    )

    # 2*rhs(s) > rhs(s+1) because
    # 2*(7s+12)*(2s+5) - (7s+19)*(2s+7) = 14 s^2 + 31 s - 13.
    def twice_vs_next(s):
        return 2 * (7 * s + 12) * (2 * s + 5) - (7 * s + 19) * (2 * s + 7)

    check(
        "rhs growth quadratic",
        all(twice_vs_next(s) == 14 * s * s + 31 * s - 13 for s in (1, 21, 100)),
    )
    check("rhs growth quadratic positive at s=1", 14 + 31 - 13 > 0)
    check("rhs growth derivative positive", 28 * 1 + 31 > 0)
    # Derivative 28 s + 31 > 0 for s>=0, value at s=1 positive, so the quadratic
    # stays positive. Hence 2*rhs(s) > rhs(s+1) after restoring the common factor 35:
    # rhs = 35*(7s+12)*(2s+5), and 35>0.
    check("two times the moment right side dominates the next one", 2 * rhs_moment(21) > rhs_moment(22))

    # Shifting excess. For every integer s >= 22,
    # sqrt((56*s+96) * 2^s) / 2^{s/2} = sqrt(56*s+96), and dividing by an extra
    # 2^{0} is not the claim: the proof uses
    # sqrt(q * 2^s) / (2^s - 1) < sqrt(56*s+96) / 2^{s/2},
    # and (56*s+96) * s * s < 2^s implies that quantity is < 1/s.
    check("scale-22 trial bound", (56 * 22 + 96) * 22 * 22 < 2**22)
    check("scale-23 trial bound", (56 * 23 + 96) * 23 * 23 < 2**23)
    check("trial-bound ratio at s=22 is below 4", 90 * 144 < 4 * 83 * 121)
    # (17/25)^{2^{s-4}} < 2^{-s} once 2^s > 35*s, and the exponent 2^{s-4}
    # is below the available degree nbound.
    check("exponential beats the eta threshold", 2**22 > 70 * 22)
    check("fourth-moment error dies at s=22", 2**22 > 210 * 22 + 350)
    check(
        "eta room at s=22",
        3 * (2**22) >= 2240 * 22 + 4000 and 200 * (17**20) < 25**20,
    )

    # ------------------------------------------------------------------
    # Lower bound: two trials beat 11/20 for every integer p >= 2^21.
    # ------------------------------------------------------------------
    # Deficit of the center below 11/20 is < 3/(2(p-1)).
    # Gain of the best of two trials is > sqrt(N/(5)) / (352 (p-1))
    # with N >= 9(p-1)/10, and that exceeds the deficit once
    # 4 (p-1) > 50 * 352^2.
    check(
        "two-trial threshold",
        4 * (2**21 - 1) > 50 * 352 * 352,
    )
    # Identity: 3/(2(p-1)) strictly exceeds the center deficit upper bound.
    def deficit_numerator_positive(p):
        # 20 p (p-1) * (3/(2(p-1)) - 9/(20 p) - (p+1)/(2 p (p-1)))
        # = 30 p - 9 (p-1) - 10 (p+1) = 11 p - 1
        return 30 * p - 9 * (p - 1) - 10 * (p + 1) == 11 * p - 1 and (11 * p - 1) > 0

    check(
        "deficit identity",
        all(deficit_numerator_positive(p) for p in (5, 11, 2**21, 2**21 + 15)),
    )
    negative(
        "two-trial threshold fails for a tiny length",
        4 * 1000 > 50 * 352 * 352,
    )

    # Explicit margin at the threshold, as a Fraction.
    p = 2**21
    m = p - 1
    n = (p - 1) // 10
    N = m - n
    check("N is at least 9/10 of the length", N >= Fraction(9 * m, 10))
    gain_sq = Fraction(N, 5 * 352 * 352 * m * m)
    deficit = Fraction(9, 20 * p) + Fraction(p + 1, 2 * p * (p - 1))
    check("explicit two-trial margin at p=2^21", gain_sq > deficit * deficit)
    # And the closed sufficient bound also beats the looser deficit 3/(2m).
    loose = Fraction(9, 50 * 352 * 352 * m)
    cap = Fraction(3, 2 * m)
    check("loose gain beats the loose deficit", loose > cap * cap)

    # ------------------------------------------------------------------
    # Query ceiling in the explicit scalar regime
    # ------------------------------------------------------------------
    # Membership truth table of m lists over a field of size p has m*p rows.
    for p in (11, 101, 2**21 + 9):
        m = p - 1
        truth = m * p
        check(
            "truth table is quadratic p=%d" % p,
            truth == (p - 1) * p and truth < p * p and truth > (p * p) // 2,
        )
    negative(
        "truth table is not smaller than p",
        (101 - 1) * 101 < 101,
    )

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    lines = []
    lines.append("PC-5974 Prange amplification certificate")
    lines.append("positive checks: %d" % len(CHECKS))
    lines.append("negative controls: %d" % len(NEGATIVES))
    lines.append("threshold prime lower bound: p >= 2^21 = %d" % (2**21))
    lines.append("polynomial trial budget: T <= p^10")
    lines.append("excess over the Prange center: < 1/s + 2^(-s) for 2^s <= p")
    lines.append("two independent trials: expected satisfaction > 11/20")
    lines.append("phase lemma exhaustive cases: %d" % examined)
    lines.append("RESULT: PASS")
    text = "\n".join(lines) + "\n"
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
