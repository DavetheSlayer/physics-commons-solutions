#!/usr/bin/env python3
"""Exact-arithmetic certificate for the stadium window obstruction.

Checks every rational comparison used in proof.md, the Gaussian-integer
construction of square multiplicities, and the numerical threshold n >= 2416.
No floating-point claims are asserted.
"""

from fractions import Fraction


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def check_pi_integral():
    # t^4(1-t)^4 = t^4 - 4t^5 + 6t^6 - 4t^7 + t^8
    numerator = [0, 0, 0, 0, 1, -4, 6, -4, 1]
    quotient = [4, 0, -4, 0, 5, -4, 1]  # 4 - 4t^2 + 5t^4 - 4t^5 + t^6
    product = poly_mul(quotient, [1, 0, 1])
    product[0] -= 4
    width = max(len(product), len(numerator))
    product += [0] * (width - len(product))
    numerator += [0] * (width - len(numerator))
    assert product == numerator


def check_sqrt_and_pi_bounds():
    assert Fraction(7, 5) ** 2 < 2          # sqrt(2) > 7/5
    assert Fraction(7, 4) ** 2 > 3          # sqrt(3) < 7/4
    assert Fraction(5, 3) ** 2 < 3          # sqrt(3) > 5/3
    assert Fraction(22, 7) > 3              # consistent with pi > 3 and pi < 22/7
    # pi*sqrt(3) < (22/7)*(7/4) = 11/2
    assert Fraction(22, 7) * Fraction(7, 4) == Fraction(11, 2)
    # 2*pi - pi*sqrt(3) > 3*(2 - 7/4)/2 = 3/8, using pi>3 and sqrt(3)<7/4
    assert Fraction(3) * (2 - Fraction(7, 4)) / 2 == Fraction(3, 8)
    # s_min/2 > 3*(7/5)/32 = 21/160
    assert Fraction(3) * Fraction(7, 5) / 32 == Fraction(21, 160)
    # sin(x) >= 2x/pi > 2x/(22/7)
    sin_lo = 2 * Fraction(21, 160) * Fraction(7, 22)
    assert sin_lo == Fraction(147, 1760)
    a_max = 1 / (2 * sin_lo)
    assert a_max == Fraction(880, 147)
    # Integrate on (21/80, 11/2), where sin(s/2) >= sin(21/160).
    length = Fraction(11, 2) - Fraction(21, 80)
    assert length == Fraction(419, 80)
    integral = length / (4 * sin_lo ** 2)
    assert integral == Fraction(4055920, 21609)
    B = 2 * a_max + integral
    assert B == Fraction(4314640, 21609)
    assert B < 200
    # (n-7)/6 >= 2(B+1) first holds at n = 2416
    assert Fraction(2416 - 7, 6) >= 2 * (B + 1)
    assert Fraction(2415 - 7, 6) < 2 * (B + 1)
    # N >= n/7 for n >= 49, and 1/pi > 7/22 gives denominator 330
    assert Fraction(1, 7) / 15 == Fraction(1, 105)
    assert Fraction(1, 105) * Fraction(7, 22) == Fraction(1, 330)
    # phase error: (22/7)*(3/5) = 66/35 < 2
    assert Fraction(22, 7) * Fraction(3, 5) == Fraction(66, 35)
    assert Fraction(66, 35) < 2
    # pw >= 5n/16 and k <= Aw/2 for n >= 4
    assert Fraction(8, 5 * 4) <= Fraction(1, 2)
    # D >= A/20 from Aw/6 with w >= pi/8 > 3/8 and pi/48 > 1/20
    assert Fraction(3, 48) > Fraction(1, 20)
    # spike ratio tau = 4A/p <= 1/2 once p >= 8A
    assert Fraction(4, 8) == Fraction(1, 2)


def build_square_pairs(k):
    """Return the 2k positive Dirichlet modes of energy (5^k)^2 from (1+2i)^{2t}."""
    uu, vv = 1, 0
    modes = []
    n = 5 ** k
    for t in range(1, k + 1):
        uu, vv = -3 * uu - 4 * vv, 4 * uu - 3 * vv
        J = abs(uu) * 5 ** (k - t)
        M = abs(vv) * 5 ** (k - t)
        assert J * J + M * M == n * n
        assert J > 0 and M > 0 and J != M
        # exact power of 5 in the gcd
        g = J
        mm = M
        while mm:
            g, mm = mm, g % mm
        assert g == 5 ** (k - t)
        modes.append((J, M))
        modes.append((M, J))
    assert len(set(modes)) == 2 * k
    return modes


def check_square_multiplicities():
    for k in range(1, 13):
        modes = build_square_pairs(k)
        n = 5 ** k
        for j, m in modes:
            assert j * j + m * m == n * n
            assert j >= 1 and m >= 1


def check_explicit_tanh_sample():
    # p=8, A=2, w=1 => v=Aw/(2p)=1/8 and p*v = Aw/2 = 1.
    # tanh v < v then gives D = p tanh(v) < 1, while A=2 and p/4=2.
    p, A, w = 8, 2, 1
    v = Fraction(A * w, 2 * p)
    assert v == Fraction(1, 8)
    assert p * v == 1
    assert 1 < A and 1 < p // 4


def main():
    check_pi_integral()
    check_sqrt_and_pi_bounds()
    check_square_multiplicities()
    check_explicit_tanh_sample()
    print("pc-6797 obstruction certificate: all exact checks passed")


if __name__ == "__main__":
    main()
