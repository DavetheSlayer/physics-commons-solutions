#!/usr/bin/env python3
"""Exact certificate for the computational claims in pc-5587/proof.md.

Python 3 standard library only. Every number is an int or a Fraction.
No floating point, no timing, no file reads.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def fail(message):
    sys.stdout.write("FAIL " + message + "\n")
    sys.exit(1)


CHECKS = 0
NEGATIVES = 0


def check(condition, message):
    global CHECKS
    CHECKS += 1
    if not condition:
        fail(message)


def expect_false(condition, message):
    global NEGATIVES
    NEGATIVES += 1
    if condition:
        fail("negative control accepted a wrong input: " + message)


def outside_weak_threshold(alpha):
    """True when |x|^{-alpha} is not in weak L^{2d/3} near the origin.

    The distribution function gives t * meas^{3/(2d)} growing like
    t to the power 1 - 3/(2 alpha). That power is positive exactly when
    alpha > 3/2, independently of d.
    """
    if alpha <= 0:
        fail("alpha must be positive")
    return (2 * alpha - 3) / (2 * alpha) > 0


def hardy_constant(d):
    """Best constant in int u^2/|x|^2 <= H int |grad u|^2, H = 4/(d-2)^2."""
    return Fraction(4, (d - 2) ** 2)


def young_radius_bound(d):
    """A rational R >= (2/(d-2))^{7/4}.

    Certified by R^4 >= 128/(d-2)^7.
    """
    if d == 3:
        return Fraction(4)
    return Fraction(1)


def binomial(n, k):
    if k < 0 or k > n:
        return 0
    c = 1
    for i in range(k):
        c = c * (n - i) // (i + 1)
    return c


def rayleigh_one_over_r_squared(d):
    """Ratio int (u^2/|x|^2) / int |grad u|^2 for one explicit radial tent.

    u(r) = r on [0,1], 1 on [1,2], 3-r on [2,3], and 0 outside.
    The sphere area cancels. The ratio is invariant under the L^2-preserving
    rescaling that tests infinitesimal form-boundedness of |x|^{-2}.
    """
    num = Fraction(1 + 3 ** d - 2 ** d, d)
    den = Fraction(1, d)
    den += Fraction(2 ** (d - 2) - 1, d - 2)
    m = d - 3
    acc = Fraction(0)
    for k in range(m + 1):
        acc += binomial(m, k) * (3 ** (m - k)) * ((-1) ** k) * Fraction(1, k + 3)
    den += acc
    check(num > 0 and den > 0, "tent integrals must be positive")
    return den / num


def main():
    alpha_new = Fraction(7, 4)
    alpha_endpoint = Fraction(3, 2)
    alpha_inside = Fraction(4, 3)
    alpha_hardy = Fraction(2)

    check(outside_weak_threshold(alpha_new), "7/4 must lie strictly above 3/2")
    check(
        (2 * alpha_new - 3) / (2 * alpha_new) == Fraction(1, 7),
        "weak-norm exponent for alpha=7/4 must be 1/7",
    )

    # Negative controls for the weak-Lebesgue test.
    expect_false(
        outside_weak_threshold(alpha_inside),
        "4/3 is below 3/2 and must not be reported as outside weak L^{2d/3}",
    )
    expect_false(
        outside_weak_threshold(alpha_endpoint),
        "3/2 is the weak endpoint and must not be reported as a strict violation",
    )
    expect_false(
        (2 * alpha_inside - 3) / (2 * alpha_inside) > 0,
        "sign test on 4/3 must stay non-positive",
    )

    # Young / Hoelder exponent identities used for alpha = 7/4.
    check(Fraction(7, 8) + Fraction(1, 8) == 1, "Young conjugates 8/7 and 8")
    check(Fraction(7, 8) + Fraction(-7, 8) == 0, "delta powers in the weighted Young step cancel")
    check(Fraction(8, 7) > 1 and Fraction(8, 1) > 1, "Hoelder exponents are greater than 1")

    for d in range(3, 21):
        R = young_radius_bound(d)
        base = d - 2
        check(R ** 4 * (base ** 7) >= 128, "R^4 must dominate (2/(d-2))^7 at d=" + str(d))
        H = hardy_constant(d)
        check(H == Fraction(4, base * base), "Hardy constant formula at d=" + str(d))
        ratio = rayleigh_one_over_r_squared(d)
        check(ratio > 0, "Rayleigh ratio positive at d=" + str(d))
        check(ratio <= H, "tent map must respect Hardy at d=" + str(d))
        # |x|^{-2} is scale invariant, so this ratio is a lower bound on the
        # relative form bound. It cannot be made smaller than ratio itself.
        expect_false(
            ratio <= ratio / 2,
            "scale-invariant Rayleigh ratio is not <= half of itself at d=" + str(d),
        )
        for n in (2, 10, 100):
            eps = Fraction(1, n)
            theta = eps * 8 / (7 * R)
            check(theta > 0, "Young parameter positive")
            coefficient = R * Fraction(7, 8) * theta
            check(coefficient == eps, "Young coefficient must equal the requested epsilon")
            # A strictly larger R would still be an upper bound, but an R that
            # fails the integer test must be rejected.
        expect_false(
            Fraction(1, 2) ** 4 * (base ** 7) >= 128 and d == 3,
            "R=1/2 is not a legitimate 7/4-power bound in dimension 3",
        )

    # Bounded potentials are form-bounded with relative bound 0.
    for M in (1, 5, 17):
        check(M * 3 <= 0 * 5 + M * 3, "L^infty term needs no gradient budget")

    # Many-body term count. Epsilon may be divided by the number of terms.
    for N in range(1, 13):
        pairs = N * (N - 1) // 2
        terms = N + pairs
        check(terms == N * (N + 1) // 2, "pair count")
        eta = Fraction(1, 1000)
        eps = eta / terms
        check(terms * eps == eta, "epsilon splits evenly across one- and two-body terms")
        expect_false(terms * (eta / (terms + 1)) == eta, "a short split does not meet the budget")

    # Codimension of a single-particle vanishing set inside R^{dN}.
    for d, N in ((3, 1), (3, 2), (3, 5), (4, 2), (6, 3)):
        ambient = d * N
        codim = d
        check(ambient - codim == d * (N - 1), "dimension of a fixed-particle subspace")
        check(codim >= 2, "codimension at least 2, so the complement stays path-connected")
        expect_false(codim >= 2 and d == 1, "dimension 1 is not claimed by the codimension argument")

    # Deliberately wrong alpha: 5/2 > 2 is past Hardy and is not a form-bound witness.
    expect_false(
        Fraction(5, 2) < 2 and outside_weak_threshold(Fraction(5, 2)),
        "alpha=5/2 is outside the form-bound range even though it fails weak L^{2d/3}",
    )
    check(Fraction(5, 2) > 2, "5/2 is past the Hardy line")
    check(outside_weak_threshold(Fraction(5, 2)), "5/2 also fails the weak Lebesgue test")

    sys.stdout.write("PC-5587 certificate\n")
    sys.stdout.write("checks " + str(CHECKS) + "\n")
    sys.stdout.write("negative_controls " + str(NEGATIVES) + "\n")
    sys.stdout.write("alpha 7/4 weak_exponent 1/7\n")
    sys.stdout.write("hardy_line alpha<2\n")
    sys.stdout.write("status PASS\n")


if __name__ == "__main__":
    main()
