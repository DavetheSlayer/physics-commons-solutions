#!/usr/bin/env python3
"""Exact certificate for the algebraic claims in pc-5599/proof.md.

Python 3 standard library only. Every number is a fractions.Fraction or an
int. The script does not use floating-point arithmetic, timing, or files.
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
    """A negative control: condition is the claim a wrong input would make.
    The control passes only when that claim is false.
    """
    global NEGATIVES
    NEGATIVES += 1
    if condition:
        fail("negative control accepted a wrong input: " + message)


def is_perfect_square(n):
    if n < 0:
        return None
    if n == 0:
        return 0
    r = n
    while r * r > n:
        r = (r + n // r) // 2
    while (r + 1) * (r + 1) <= n:
        r += 1
    while r * r > n:
        r -= 1
    if r * r == n:
        return r
    return None


def sqrt_fraction(x):
    """Return exact square root as a Fraction, or None."""
    if x < 0:
        return None
    num = x.numerator
    den = x.denominator
    sn = is_perfect_square(num)
    sd = is_perfect_square(den)
    if sn is None or sd is None:
        return None
    return Fraction(sn, sd)


def sl2_data(a, b, c, d):
    """Return (det, trace, trace_of_inverse) for a 2x2 matrix of Fractions."""
    det = a * d - b * c
    trace = a + d
    # Inverse is (1/det) * [[d, -b], [-c, a]] when det != 0.
    if det == 0:
        return det, trace, None
    inv_trace = (d + a) / det
    return det, trace, inv_trace


def expanding_eigenvalue(a, b, c, d):
    """Larger eigenvalue when det == 1 and the discriminant is a rational square.
    Returns None if those hypotheses fail.
    """
    det, trace, _ = sl2_data(a, b, c, d)
    if det != 1:
        return None
    disc = trace * trace - 4
    root = sqrt_fraction(disc)
    if root is None:
        return None
    larger = (trace + root) / 2
    smaller = (trace - root) / 2
    if larger * smaller != 1:
        return None
    if larger < smaller:
        larger = smaller
    return larger


def riviere_flip_holds(w, lyap_nu, lyap_gamma):
    """The flipped Riviere rearrangement of proof.md, Theorem 3.

    (1 - 2w) * lyap_nu >= w * lyap_gamma + (1 - 2w) * lyap_nu / 2,
    which is the inequality obtained from
    h(mu) = (1 - 2w) h(nu), h(nu) <= lyap_nu, and
    h(mu) >= (1/2) * (2w * lyap_gamma + (1 - 2w) * lyap_nu).
    """
    if w < 0 or lyap_nu <= 0 or lyap_gamma <= 0:
        return False
    if 2 * w > 1:
        return False
    left = (1 - 2 * w) * lyap_nu
    integral = 2 * w * lyap_gamma + (1 - 2 * w) * lyap_nu
    right = integral / 2
    return left >= right


def per_orbit_cap(lyap_nu, lyap_gamma):
    return lyap_nu / (2 * (lyap_nu + lyap_gamma))


def main():
    lines = []
    lines.append("PC-5599 exact certificate")
    lines.append("arithmetic: fractions.Fraction only")

    # ----------------------------------------------------------------
    # C1. Constant-curvature rearrangement. Theorem 1.
    # h >= (d-1)/2 and h <= (1 - 2w)(d-1) force w <= 1/4.
    # ----------------------------------------------------------------
    quarter = Fraction(1, 4)
    for d in (2, 3, 4, 5, 8):
        mass = 1 - 2 * quarter
        check(mass == Fraction(1, 2), "C1 complement mass at w=1/4")
        check(mass * (d - 1) == Fraction(d - 1, 2), "C1 saturation identity d=%d" % d)
        check(mass * (d - 1) >= Fraction(d - 1, 2), "C1 admissible at equality d=%d" % d)
    bad_weights = (
        Fraction(1, 3),
        Fraction(3, 10),
        Fraction(1, 2),
        Fraction(2, 5),
        Fraction(26, 100),
    )
    for d in (2, 3, 4):
        for w in bad_weights:
            mass = 1 - 2 * w
            admits = mass > 0 and mass * (d - 1) >= Fraction(d - 1, 2)
            expect_false(admits, "C1 rejects w=%s in dimension %d" % (w, d))
    # A weight strictly below 1/4 still satisfies the entropy upper bound.
    for d in (2, 3, 5):
        w = Fraction(1, 5)
        mass = 1 - 2 * w
        check(mass * (d - 1) > Fraction(d - 1, 2), "C1 room below 1/4, d=%d" % d)

    # ----------------------------------------------------------------
    # C2. Algebraic form of the flipped surface bound. Theorem 3.
    # ----------------------------------------------------------------
    pairs = (
        (Fraction(1), Fraction(1)),
        (Fraction(1), Fraction(2)),
        (Fraction(1), Fraction(4)),
        (Fraction(1), Fraction(8)),
        (Fraction(2), Fraction(3)),
        (Fraction(3), Fraction(5)),
        (Fraction(1), Fraction(1000)),
        (Fraction(5, 2), Fraction(9, 2)),
    )
    for lam, Lam in pairs:
        check(0 < lam <= Lam, "C2 pinching order")
        cap = Lam / (2 * (Lam + lam))
        check(cap == per_orbit_cap(Lam, lam), "C2 cap uses the Lyapunov extremes")
        check(0 < cap < Fraction(1, 2), "C2 cap lies in (0, 1/2)")
        total = Lam / (Lam + lam)
        check(cap * 2 == total, "C2 per-orbit cap is half the pair cap")
        check(cap <= quarter or lam < Lam, "C2 exceeds 1/4 only if pinching is strict")
        if lam == Lam:
            check(cap == quarter, "C2 constant curvature recovers 1/4")
        else:
            check(cap > quarter, "C2 variable pinching cap exceeds 1/4")
        # Saturation: w = cap meets the rearranged inequality with equality
        # when the complement is expanded at rate Lam and the orbit at rate lam.
        check(riviere_flip_holds(cap, Lam, lam), "C2 cap is admissible")
        gap = (1 - 2 * cap) * Lam - (2 * cap * lam + (1 - 2 * cap) * Lam) / 2
        check(gap == 0, "C2 saturation is exact, not merely an inequality")
        # One step past the cap fails.
        over = cap + Fraction(1, 10**6)
        if 2 * over < 1:
            expect_false(
                riviere_flip_holds(over, Lam, lam),
                "C2 rejects one-millionth above the cap",
            )

    # The constant-curvature value is not a universal surface cap.
    wide = per_orbit_cap(Fraction(1000), Fraction(1))
    check(wide == Fraction(1000, 2002), "C2 explicit wide-pinching value")
    check(wide > Fraction(49, 100), "C2 wide pinching exceeds 49/100")
    check(wide < Fraction(1, 2), "C2 wide pinching stays below 1/2")

    # Forgetting the reversed orbit (using w in place of 2w) would accept
    # weights the flipped inequality rejects. Those inputs must fail.
    for w, L, ell in (
        (Fraction(1, 3), Fraction(1), Fraction(1)),
        (Fraction(2, 5), Fraction(3), Fraction(1)),
        (Fraction(1, 2), Fraction(1), Fraction(1)),
    ):
        expect_false(
            riviere_flip_holds(w, L, ell),
            "C2 rejects unflipped weight %s" % w,
        )

    # ----------------------------------------------------------------
    # C3. SL(2) reversal. Theorem 4.
    # det = 1 implies trace(inverse) = trace, so the eigenvalues agree.
    # ----------------------------------------------------------------
    matrices = (
        (Fraction(5, 4), Fraction(3, 4), Fraction(3, 4), Fraction(5, 4), Fraction(2)),
        (Fraction(13, 5), Fraction(12, 5), Fraction(12, 5), Fraction(13, 5), Fraction(5)),
        (Fraction(2), Fraction(1), Fraction(1), Fraction(1), None),
        (Fraction(3, 2), Fraction(1, 2), Fraction(1), Fraction(1), Fraction(2)),
        (Fraction(3), Fraction(1), Fraction(2), Fraction(1), None),
    )
    for a, b, c, d, expected in matrices:
        det, trace, inv_trace = sl2_data(a, b, c, d)
        check(det == 1, "C3 determinant 1")
        check(inv_trace == trace, "C3 trace is reversal-invariant")
        larger = expanding_eigenvalue(a, b, c, d)
        if expected is None:
            disc = trace * trace - 4
            check(sqrt_fraction(disc) is None, "C3 non-square discriminant stays unresolved")
            check(larger is None, "C3 no invented eigenvalue")
        else:
            check(larger == expected, "C3 expanding eigenvalue")
            # The inverse matrix has the same expanding eigenvalue.
            inv_a, inv_b, inv_c, inv_d = d, -b, -c, a
            check(
                expanding_eigenvalue(inv_a, inv_b, inv_c, inv_d) == expected,
                "C3 inverse has the same expanding eigenvalue",
            )

    # A product of two det-1 matrices still has det 1, and its inverse
    # has the same trace. Eigenvalues need not be rational; do not invent them.
    a1, b1, c1, d1 = Fraction(5, 4), Fraction(3, 4), Fraction(3, 4), Fraction(5, 4)
    a2, b2, c2, d2 = Fraction(2), Fraction(1), Fraction(1), Fraction(1)
    ap = a1 * a2 + b1 * c2
    bp = a1 * b2 + b1 * d2
    cp = c1 * a2 + d1 * c2
    dp = c1 * b2 + d1 * d2
    det_p, trace_p, inv_trace_p = sl2_data(ap, bp, cp, dp)
    check(det_p == 1, "C3 product determinant")
    check(inv_trace_p == trace_p, "C3 product trace reversal")
    check(expanding_eigenvalue(ap, bp, cp, dp) is None, "C3 product eigenvalue not fabricated")

    # Negative controls: broken symplectic matrices and a wrong eigenvalue.
    broken = (
        (Fraction(5, 4), Fraction(3, 4), Fraction(3, 4), Fraction(6, 4)),
        (Fraction(2), Fraction(1), Fraction(1), Fraction(2)),
        (Fraction(1), Fraction(0), Fraction(0), Fraction(2)),
    )
    for a, b, c, d in broken:
        det, trace, inv_trace = sl2_data(a, b, c, d)
        expect_false(det == 1 and inv_trace == trace, "C3 rejects a matrix outside SL(2)")
        expect_false(expanding_eigenvalue(a, b, c, d) is not None, "C3 rejects eigenvalues outside SL(2)")

    wrong_claim = expanding_eigenvalue(
        Fraction(5, 4), Fraction(3, 4), Fraction(3, 4), Fraction(5, 4)
    ) == Fraction(3)
    expect_false(wrong_claim, "C3 rejects expanding eigenvalue 3 for the 5/4 matrix")

    # The rational Pell matrix sends the vector (0, 1) to a vector whose
    # second coordinate stays positive, so it is not the reversal (0, -1).
    # This is the linear-algebra shadow of Lemma 1 for these monodromies.
    y, z = Fraction(0), Fraction(1)
    for _ in range(6):
        y, z = (Fraction(5, 4) * y + Fraction(3, 4) * z,
                Fraction(3, 4) * y + Fraction(5, 4) * z)
        check(z > 0, "C3 iterated monodromy keeps the transverse sign")
        check(z * z - y * y == 1, "C3 Wronskian")
        expect_false(y == 0 and z == -1, "C3 iterated monodromy is not a reversal")

    lines.append("constant_curvature_per_orbit_cap: 1/4")
    lines.append("surface_flip_cap: Lambda/(2(Lambda+lambda))")
    lines.append("wide_example: lambda=1 Lambda=1000 cap=1000/2002")
    lines.append("monodromy_expanding_eigenvalues: 2 and 5")
    lines.append("checks: %d" % CHECKS)
    lines.append("negative_controls: %d" % NEGATIVES)
    lines.append("result: PASS")
    sys.stdout.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
