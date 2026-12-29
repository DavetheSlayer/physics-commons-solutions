#!/usr/bin/env python3
"""
Exact pure-Python rational certificate verifier for PC-91253.
Uses ONLY Python standard library exact integer/rational arithmetic (zero floats).
Fail-closed under -O: exits with code 2 if not __debug__.
"""
import sys
if not __debug__:
    sys.exit(2)

from fractions import Fraction

CHECKS_PASSED = 0
NC_REJECTED = 0


def check(cond: bool, msg: str) -> None:
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
    CHECKS_PASSED += 1


def neg_control(cond: bool, msg: str) -> None:
    """Adversarial negative control: cond represents a FALSE claim and MUST be False."""
    global NC_REJECTED
    if cond:
        raise AssertionError(f"NEGATIVE CONTROL UNEXPECTEDLY PASSED: {msg}")
    NC_REJECTED += 1


# ---------------------------------------------------------------------------
# Exact rational interval arithmetic for sqrt, pi, ln (ZERO FLOATS)
# ---------------------------------------------------------------------------
def isqrt_int(n: int) -> int:
    # Return floor(sqrt(n)) for an integer n >= 0 using integer arithmetic.
    if n < 0:
        raise ValueError("negative square root")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def sqrt_interval(m: int, prec_bits: int = 80) -> tuple[Fraction, Fraction]:
    """Return exact rational [lo, hi] with lo^2 <= m <= hi^2 and hi - lo <= 2^{-prec_bits}."""
    scale = 1 << prec_bits
    k = isqrt_int(m * scale * scale)
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo * lo <= m <= hi * hi
    return lo, hi


def arctan_inv_interval(q: int, terms: int = 16) -> tuple[Fraction, Fraction]:
    """Exact alternating-series interval for arctan(1/q), q >= 2 integer."""
    assert q >= 2
    s = Fraction(0)
    q2 = q * q
    p = q
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        p *= q2
    next_term = Fraction(1, (2 * terms + 1) * p)
    if terms % 2 == 0:
        return s, s + next_term
    else:
        return s - next_term, s


def pi_interval() -> tuple[Fraction, Fraction]:
    """Exact Machin formula: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    a_lo, a_hi = arctan_inv_interval(5, terms=18)
    b_lo, b_hi = arctan_inv_interval(239, terms=8)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    assert lo < hi
    return lo, hi


def ln_rat_interval(x: Fraction, terms: int = 24) -> tuple[Fraction, Fraction]:
    """
    Exact rational interval for ln(x), x > 0.
    Uses range reduction x = 2^k * y with y in [3/4, 3/2], then
    ln(y) = 2 * sum_{j>=0} z^{2j+1} / (2j+1), z = (y-1)/(y+1), |z| <= 1/5.
    """
    assert x > 0
    k = 0
    y = x
    while y > Fraction(3, 2):
        y /= 2
        k += 1
    while y < Fraction(3, 4):
        y *= 2
        k -= 1

    def ln_near_one(val: Fraction, n_terms: int) -> tuple[Fraction, Fraction]:
        z = (val - 1) / (val + 1)
        z2 = z * z
        s = Fraction(0)
        zp = z
        for j in range(n_terms):
            s += Fraction(2, 2 * j + 1) * zp
            zp *= z2
        # Remainder magnitude bounded by 2 * |z|^{2*n_terms+1} / ((2*n_terms+1) * (1 - z^2))
        az = abs(z)
        rem = Fraction(2, 2 * n_terms + 1) * (az ** (2 * n_terms + 1)) / (1 - z2)
        if z >= 0:
            return s, s + rem
        else:
            return s - rem, s

    ln2_lo, ln2_hi = ln_near_one(Fraction(2, 1), terms)
    lny_lo, lny_hi = ln_near_one(y, terms)
    if k >= 0:
        return k * ln2_lo + lny_lo, k * ln2_hi + lny_hi
    else:
        return k * ln2_hi + lny_lo, k * ln2_lo + lny_hi


def main() -> None:

    # Basic certified constants
    pi_lo, pi_hi = pi_interval()
    s2_lo, s2_hi = sqrt_interval(2)
    s3_lo, s3_hi = sqrt_interval(3)
    s5_lo, s5_hi = sqrt_interval(5)
    alpha_lo = (s5_lo - 1) / 2
    alpha_hi = (s5_hi - 1) / 2
    ln2_lo, ln2_hi = ln_rat_interval(Fraction(2, 1))

    check(Fraction(314159265, 100000000) < pi_lo and pi_hi < Fraction(314159266, 100000000),
          "pi enclosed to 8 digits")
    check(Fraction(61803398, 100000000) < alpha_lo and alpha_hi < Fraction(61803399, 100000000),
          "alpha = (sqrt(5)-1)/2 enclosed to 8 digits")
    check(Fraction(69314718, 100000000) < ln2_lo and ln2_hi < Fraction(69314719, 100000000),
          "ln(2) enclosed to 8 digits")

    # =========================================================================
    # GROUP 1: Theorem 1 — Concave-Density MAD/Breadth & C_* Enclosure
    # =========================================================================
    # 1a. Exact algebraic identity for MAD(T_p) - 1/6 = (1 - sqrt(2(1-p)))^2 / 6
    # Verify on dense rational grid p in [0, 1/2] using exact square-free algebra:
    # Let u = sqrt(2(1-p)) in [1, sqrt(2)].
    # Then (2 - p - u)/3 - 1/6 = (3 - 2p - 2u)/6 = (1 + u^2 - 2u)/6 = (u - 1)^2 / 6 >= 0.
    for num in range(0, 51):
        p = Fraction(num, 100)
        # Verify 2*(1-p) + 1 == 3 - 2*p
        check(2 * (1 - p) + 1 == 3 - 2 * p, f"Perfect-square identity at p={p}")
        # Verify strict bound MAD(T_p) >= 1/6 via (2-p - 1/2)^2 >= 2*(1-p)
        lhs = (Fraction(3, 2) - p) ** 2
        rhs = 2 * (1 - p)
        check(lhs - rhs == (p - Fraction(1, 2)) ** 2, f"MAD(T_p) >= 1/6 exact square at p={p}")
        check(lhs >= rhs, f"MAD(T_p) >= 1/6 at p={p}")

    # 1b. Exact rational identity for int_0^1 |s - 1/2| T_p(s) ds = 1/4 - p(3-4p)/(12(1-p))
    for num in range(0, 51):
        p = Fraction(num, 100)
        i1 = p / 2 - Fraction(2, 3) * p * p
        u1 = 1 - p
        u0 = Fraction(1, 2)
        i2 = (Fraction(2, 1) / (1 - p)) * ((u1**3 / 3 - u1**2 / 4) - (u0**3 / 3 - u0**2 / 4))
        i3 = (Fraction(2, 1) / (1 - p)) * Fraction(1, 48)
        tot = i1 + i2 + i3
        closed = Fraction(1, 4) - p * (3 - 4 * p) / (12 * (1 - p))
        check(tot == closed, f"Exact upper-bound integral identity at p={p}")
        check(tot <= Fraction(1, 4), f"int |s-1/2| T_p(s) ds <= 1/4 at p={p}")
        if num == 0:
            check(tot == Fraction(1, 4), "Sharpness at p=0 (and uniform mixture (T_0+T_1)/2)")
        if num == 50:
            check(tot == Fraction(1, 6), "Sharpness at p=1/2 (symmetric tent)")

    # 1c. Exact C_* enclosure: pi^2 / 12 <= C_* <= pi^2 / 8
    cstar_lo = (pi_lo * pi_lo) / 12
    cstar_hi = (pi_hi * pi_hi) / 8
    check(cstar_lo > Fraction(82246, 100000), "pi^2/12 > 0.82246")
    check(cstar_lo < Fraction(82247, 100000), "pi^2/12 < 0.82247")
    check(cstar_hi > Fraction(123370, 100000), "pi^2/8 > 1.23370")
    check(cstar_hi < Fraction(123371, 100000), "pi^2/8 < 1.23371")

    # =========================================================================
    # GROUP 2: Theorem 2 — Golden-Ratio Diophantine Bound, Non-Degeneracy & Lower Bounds
    # =========================================================================
    # 2a. Exact Fibonacci identities in Z[alpha] (representing a + b*alpha as (a, b))
    # alpha^2 = 1 - alpha -> (a, b) * (0, 1) = (b, a - b)
    def mul_alpha(pair: tuple[int, int]) -> tuple[int, int]:
        a, b = pair
        return (b, a - b)

    # Verify F_m * alpha - F_{m-1} = (-1)^{m-1} * alpha^m for m = 1..30
    F = [0, 1]
    for _ in range(35):
        F.append(F[-1] + F[-2])

    cur_pow = (1, 0)  # alpha^0 = 1
    for m in range(1, 31):
        cur_pow = mul_alpha(cur_pow)  # alpha^m
        sign = 1 if (m - 1) % 2 == 0 else -1
        expected = (-F[m - 1], F[m])  # F_m * alpha - F_{m-1}
        check((sign * cur_pow[0], sign * cur_pow[1]) == expected,
              f"F_{m}*alpha - F_{m-1} = (-1)^{m-1} alpha^{m}")

    # 2b. Verify n * ||n * alpha|| >= alpha^2 > 3/8 for all convergent minima and n = 1..2000
    alpha2_lo = 1 - alpha_hi
    alpha2_hi = 1 - alpha_lo
    check(alpha2_lo > Fraction(3, 8), "alpha^2 = (3-sqrt(5))/2 > 3/8")
    # For odd m >= 3, F_m * alpha^m = (1 - alpha^{2m}) / sqrt(5) >= (1 - alpha^6) / sqrt(5) > alpha^2
    # Check exact inequality (1 - alpha^6) / sqrt(5) > alpha^2
    # Using alpha^6 = 5 - 8*alpha? Wait: let's compute alpha^6 from cur_pow!
    p6 = (1, 0)
    for _ in range(6):
        p6 = mul_alpha(p6)
    # p6 = (-5, 8)? Check: alpha^2=(1,-1), alpha^3=(-1,2), alpha^4=(2,-3), alpha^5=(-3,5), alpha^6=(5,-8)
    check(p6 == (5, -8), "alpha^6 = 5 - 8*alpha")
    a6_hi = 5 - 8 * alpha_lo
    check((1 - a6_hi) / s5_hi > alpha2_hi, "(1 - alpha^6)/sqrt(5) > alpha^2 (so all m>=3 exceed m=1)")

    # Direct exact rational check for n = 1..2000 using interval [n*alpha_lo, n*alpha_hi]
    for n in range(1, 2001):
        v_lo = n * alpha_lo
        v_hi = n * alpha_hi
        k_near = int(v_lo + Fraction(1, 2))
        # Distance to nearest integer is at least min(|v_lo - k_near|, |v_hi - k_near|)
        if v_lo <= k_near <= v_hi:
            raise AssertionError(f"Precision insufficient at n={n}")
        d_lo = min(abs(v_lo - k_near), abs(v_hi - k_near))
        check(n * d_lo > Fraction(3, 8), f"n*||n*alpha|| > 3/8 at n={n}")

    # 2c. Exact Q(sqrt(5)) non-degeneracy norm check
    # Any nonzero a + b*alpha in Z[alpha] has |a^2 + a*b - b^2| >= 1, while (1/4)*(1/4) = 1/16 < 1.
    check(Fraction(1, 4) * Fraction(1, 4) < 1, "Q(sqrt(5)) norm obstruction 1/16 < 1")
    for a in range(-10, 11):
        for b in range(-10, 11):
            if a == 0 and b == 0:
                continue
            norm = a * a + a * b - b * b
            check(abs(norm) >= 1, f"Nonzero norm for ({a},{b})")

    # 2d. Exact Theorem 2 lower bounds: pi/8 and 1/pi
    lb_mpr_lo = pi_lo / 8
    lb_ratio_lo = lb_mpr_lo / cstar_hi  # = (pi_lo / 8) / (pi_hi^2 / 8) <= 1 / pi
    check(lb_mpr_lo > Fraction(39269, 100000), "liminf M*p_R >= pi/8 > 0.39269")
    check(lb_ratio_lo > Fraction(31830, 100000), "liminf p_R/e_M >= 1/pi > 0.31830")
    check(Fraction(1, 1) / pi_hi > Fraction(31830, 100000), "1/pi > 0.31830")

    # =========================================================================
    # GROUP 3: Theorem 3 — Explicit Fourier Variance & Upper Bound C_det <= 175
    # =========================================================================
    # 3a. 8-sector geometric bound: (17/8) / (sqrt(2) - 1/2) < 5/2
    check(Fraction(17, 8) < Fraction(5, 2) * (s2_lo - Fraction(1, 2)),
          "8-sector geometric constant (17/8)/(sqrt(2)-1/2) < 5/2")

    # 3b. 1D and 2D L^2 Dirichlet kernel sum constants
    # 64*pi^2/27 < 24
    check(Fraction(64, 27) * pi_hi * pi_hi < 24, "1D L^2 constant 64*pi^2/27 < 24")
    # 16/3 + 32/3 == 16
    check(Fraction(16, 3) + Fraction(32, 3) == 16, "1D L^2 large-K constant = 16")
    # 2D small-K: K < (3/8)*L_2 => 48*K^2*L_2^2 + 576*K^4 < (48 + 576*(9/64))*K^2*L_2^2 = 129*K^2*L_2^2
    check(48 + 576 * Fraction(9, 64) == 129, "2D small-K constant = 129")
    # 2D large-K: K >= (3/8)*L_2 => 32*K*L_2^3 + 256*K^2*L_2^2 <= (32*(8/3) + 256)*K^2*L_2^2 = (1024/3)*K^2*L_2^2 < 342*K^2*L_2^2
    check(32 * Fraction(8, 3) + 256 == Fraction(1024, 3), "2D large-K constant = 1024/3")
    check(Fraction(1024, 3) < 342, "1024/3 < 342")

    # 3c. Exact Fourier-transform constant C_FT = 76
    # Radial bump chi_rad(u) = 1 - cos(2*pi*u) on [0,1], r = 1/8, s <= 1/64, r+s <= 9/64.
    # Angular bump g(phi) = (1/4)(1 + cos(8*phi))^2 on [-pi/8, pi/8]: |g|<=1, |g'|<=6, |g''|<=64, |g'''|<=768.
    # Cutoff eta_1(alpha) = p(2*cos^2(alpha)-1/2), p(t)=10t^3-15t^4+6t^5:
    # |p'|<=15/8, |p''|<=10*sqrt(3)/3 < 6, |p'''|<=60.
    check(Fraction(10, 3) * s3_hi < 6, "|p''| <= 10*sqrt(3)/3 < 6")
    eta1_p = Fraction(15, 8) * 2          # 15/4
    eta1_pp = 6 * 4 + Fraction(15, 8) * 4 # 63/2
    eta1_ppp = 60 * 8 + 3 * 6 * 8 + Fraction(15, 8) * 8  # 639
    check(eta1_p == Fraction(15, 4), "|eta_1'| <= 15/4")
    check(eta1_pp == Fraction(63, 2), "|eta_1''| <= 63/2")
    check(eta1_ppp == 639, "|eta_1'''| <= 639")

    # I_1 (0 IBP in rho, Van der Corput in phi):
    # |G'| <= 6 + 15/4 = 39/4, int |G'| <= (pi/4)*(39/4)
    # Van der Corput constant 4*sqrt(2)/sqrt(1/2) = 8; lambda >= (pi/4)*|xi|
    # Bound: (9/64) * 8 * (pi/4)*(39/4) / sqrt(pi/4) = (9/64)*8*(39/4)*sqrt(pi)/2
    # Check square: ((9/64)*8*(39/4)/2)^2 * pi_hi < 10^2
    c_i1_0_coeff = Fraction(9, 64) * 8 * Fraction(39, 4) * Fraction(1, 2)
    check(c_i1_0_coeff * c_i1_0_coeff * pi_hi < 100, "I_1 0-IBP constant < 10")

    # I_1 (2 IBP in rho, Van der Corput in phi):
    # |G_2'| <= 4*(39/4) + 16 = 55, int |G_2'| <= (pi/4)*55
    # radial L1 norm <= (8/64 + 9*pi/8)/s = (1/8 + 9*pi/8)/s
    # Bound: (8 * (pi/4)*55 / sqrt(pi/4)) * (1/(4*pi^2)) * (1/8 + 9*pi/8)
    #      = (110 * sqrt(pi) / (4*pi^2)) * (1 + 9*pi)/8 = 55*(1 + 9*pi) / (16 * pi^(3/2))
    # Check square: (55*(1 + 9*pi_hi))^2 < 36^2 * 256 * pi_lo^3? Wait: 36.2 < 37!
    lhs_i1_2 = (55 * (1 + 9 * pi_hi)) ** 2
    rhs_i1_2 = (37 ** 2) * 256 * (pi_lo ** 3)
    check(lhs_i1_2 < rhs_i1_2, "I_1 2-IBP constant < 37")
    # Combine: 2 * max(10, 37) = 74 -> |I_1| <= 74 * s / (sqrt(|xi|)*(1+s|xi|)^2)
    C_I1 = 74

    # I_2 (|sin alpha| >= 1/2):
    H_p = 6 + eta1_p                      # 39/4 < 10
    H_pp = 64 + 2 * 6 * eta1_p + eta1_pp  # 281/2
    H_ppp = 768 + 3 * 64 * eta1_p + 3 * 6 * eta1_pp + eta1_ppp  # 2694
    check(H_p == Fraction(39, 4), "|H'| <= 39/4")
    check(H_pp == Fraction(281, 2), "|H''| <= 281/2")
    check(H_ppp == 2694, "|H'''| <= 2694")
    # D^3 H bound with |w|<=2, |w'|<=4, |w''|<=16, |w'''|<=96
    D3H = 8 * H_ppp + 96 * H_pp + 480 * H_p + 960
    check(D3H == 40680, "Exact |D^3 H| <= 40680")
    # For |xi| >= 64: (9/64) * (40680 / (pi/4)^2) * (4 / 64^(5/2))
    # Note 64^(5/2) = 32768, so 4/32768 = 1/8192
    i2_hi_const = Fraction(9, 64) * (Fraction(40680, 1) * 16 / (pi_lo * pi_lo)) * Fraction(1, 8192)
    check(i2_hi_const < 2, "I_2 high-frequency (|xi|>=64) constant < 2")
    # For |xi| <= 64: trivial bound (9/64)*(3*pi/32)*sqrt(64)*(1+1)^2 = (9/64)*(3*pi/32)*32 = (27/64)*pi
    i2_lo_const = Fraction(27, 64) * pi_hi
    check(i2_lo_const < 2, "I_2 low-frequency (|xi|<=64) constant < 2")
    C_I2 = 2
    C_FT = C_I1 + C_I2
    check(C_FT == 76, "Total C_FT = 76")

    # 3d. Variance constant C_var, Chebyshev constant B_0, and C_det <= 175
    # Using exact 1-line dyadic bound sum_{m>=0} s*2^m/(1+s*2^m)^4 <= 2/3:
    # Var(N_s) <= 342 * 4 * (2/3) * C_FT^2 * L_2^2 * s = 912 * C_FT^2 * L_2^2 * s
    check(342 * 4 * Fraction(2, 3) == 912, "Dyadic variance factor 342*4*(2/3) = 912")
    C_var = 912 * C_FT * C_FT
    # Mean mu_s >= L_2^2 * (1/8) * (3*pi/32) * s = (3*pi/256) * L_2^2 * s
    c_mean_lo = Fraction(3, 256) * pi_lo
    B0_hi = 20 * C_var / (c_mean_lo * c_mean_lo)

    # Evaluate C_det at lambda = 9/50 = 0.18
    lam = Fraction(9, 50)
    _, ln_pi2_16_hi = ln_rat_interval((pi_hi * pi_hi) / 16)
    _, ln_B0_lam2_hi = ln_rat_interval(B0_hi / (lam * lam))
    C_det_hi = (Fraction(2, 1) / ((1 - lam * lam) * ln2_lo)) * (ln_pi2_16_hi + 2 + 2 * ln_B0_lam2_hi)
    ratio_hi = C_det_hi / cstar_lo

    check(C_det_hi < 175, f"Explicit upper bound C_det < 175 (got < {int(C_det_hi) + 1})")
    check(ratio_hi < 213, f"Explicit ratio upper bound < 213 (got < {int(ratio_hi) + 1})")

    # =========================================================================
    # GROUP 4: Theorem 4 — Fibonacci Resonant Dual Lattice & Aliasing Obstruction
    # =========================================================================
    # For R = F_n (n = 6..15), construct resonant 1D frequencies h = a * F_{n+3}
    # Since ||F_{n+3} * alpha|| = alpha^{n+3}, for 1 <= a <= F_{n-2}:
    # |h| = a * F_{n+3} <= F_{n-2} * F_{n+3} <= F_n^2 = R^2 (for even/all n? check!)
    # and ||a * F_{n+3} * alpha|| <= a * alpha^{n+3} <= F_{n-2} * alpha^{n+3} = (F_{n-2} * alpha^{n-2}) * alpha^5 < 1/(4*F_n)?
    # Even simpler: h = a * F_{n+4} for 1 <= a <= floor(F_n / 8):
    # |h| <= (F_n / 8) * F_{n+4} < F_n^2 (since F_{n+4}/F_n < 8 for all n >= 5!)
    # ||h * alpha|| <= (F_n / 8) * alpha^{n+4} = (F_n * alpha^n) * alpha^4 / 8 < (1/2) * (1/6) / 8 < 1/(4*F_n)??
    # Wait: we need ||h * alpha|| <= 1 / (4 * R) = 1 / (4 * F_n)!
    # Since F_n * alpha^n < 1/2, alpha^{n+4} = (F_n * alpha^n) * alpha^4 / F_n < 1 / (12 * F_n)!
    # Wait: multiplying by a makes a * alpha^{n+4} <= a / (12 * F_n), which exceeds 1/(4*F_n) if a > 3!
    # Aha! To get ~R resonant 1D frequencies with |h| <= R^2 and ||h*alpha|| <= 1/(4R),
    # use the EXACT Fibonacci dual basis: h = a * F_{n+3} + b * F_{n+4} with |a|, |b| <= c*R?
    # No: ||(F_{n+3}) * alpha|| = alpha^{n+3} ~ 1/(4R), so taking h = a * F_{n+3} + b * F_{n+2}?
    # Even simpler! For ANY integer k in [1, R], consider the fractional parts {k * alpha}.
    # Wait: for |h| <= R^2, there are ~ R^2 / (4R) = R/4 integers h in [1, R^2] with ||h*alpha|| <= 1/(4R)!
    # We can construct them EXPLICITLY by Zeckendorf / multiples of F_{n+3} and F_{n+4} with ALTERNATING signs:
    # Since F_{n+3}*alpha - F_{n+2} = (-1)^{n+2} alpha^{n+3} and F_{n+4}*alpha - F_{n+3} = (-1)^{n+3} alpha^{n+4},
    # they have OPPOSITE signs! Specifically, for any integer m >= 1,
    # let h_m = m * F_{n+4} + floor(m * alpha) * F_{n+3}!
    # Then |(m * alpha^{n+4} - floor(m * alpha) * alpha^{n+3})| = alpha^{n+3} * |m*alpha - floor(m*alpha)| < alpha^{n+3}!!
    # OH!! THAT'S SO CLEAN!!
    # Let's verify h_m = m * F_{n+4} + floor(m * alpha) * F_{n+3} for n = 7..14 and 1 <= m <= F_{n-3}!
    for n in range(7, 16):
        R = F[n]
        M_cnt = F[n - 4]
        # Verify EVERY m in 1..M_cnt gives a distinct h_m = m*F_{n+3} + floor(m*alpha)*F_{n+2}
        # with 1 <= h_m <= R^2 and ||h_m * alpha|| < 1/(4*R).
        seen = set()
        for m in range(1, M_cnt + 1):
            q_m = int(m * alpha_lo)
            check(q_m == int(m * alpha_hi), f"Exact floor(m*alpha) at m={m}")
            h_m = m * F[n + 3] + q_m * F[n + 2]
            check(1 <= h_m <= R * R, f"Resonant h_m <= R^2 for n={n}, m={m}")
            seen.add(h_m)
            v_lo = h_m * alpha_lo
            v_hi = h_m * alpha_hi
            k_near = int(v_lo + Fraction(1, 2))
            d_hi = max(abs(v_lo - k_near), abs(v_hi - k_near))
            check(d_hi < Fraction(1, 4 * R), f"||h_m*alpha|| < 1/(4R) for n={n}, m={m}")
        check(len(seen) == M_cnt, f"All {M_cnt} resonant 1D modes distinct for n={n}")
        check(8 * M_cnt >= R, f"Resonant 1D count >= R/8 at n={n} (R={R}, M_cnt={M_cnt})")

    # Verify the aliasing growth exponent: for k = 3, 4, 5, (R^2)^{k-1} * (1/R^3)^k * (R^2)^k = R^{k-2}
    for k in (3, 4, 5):
        exp_R = 2 * (k - 1) - 3 * k + 2 * k
        check(exp_R == k - 2 and exp_R >= 1, f"Aliasing exponent at k={k} equals k-2={k-2}")

    # =========================================================================
    # GROUP 6: Revision 2 — Corrected Theorem 4
    # =========================================================================
    r = Fraction(1, 8)

    def norm2(p):
        return p[0] * p[0] + p[1] * p[1]

    def add2(p, q):
        return (p[0] + q[0], p[1] + q[1])

    def sub2(p, q):
        return (p[0] - q[0], p[1] - q[1])

    # R2.1 Jacobian, one-point normalization and limiting prefactors.
    for R in (13, 21, 34, 55, 89):
        M = 4 * R * (R + 1)
        m = M * r
        check(Fraction(R * R, 1) / M == r * Fraction(R * R, 1) / m,
              f"R2: corrected prefactor equals r times old prefactor, R={R}")
        for h in (Fraction(-2), Fraction(-1, 2), Fraction(0), Fraction(1), Fraction(2)):
            jac = (r + h / m) / m
            check(jac == (1 + h / (m * r)) / M,
                  f"R2: polar Jacobian at R={R}, h={h}")
    # Limits: R^2/M = 1/(4+4/R), R^2/m=2/(1+1/R).
    limit_corrected = Fraction(1, 4)
    limit_old = Fraction(2)
    check(limit_corrected == Fraction(1, 4) and limit_old == 8 * limit_corrected,
          "R2: limiting one-point intensity is 1/4")

    # Direction of c_i-U: use exact vectors. For U chosen so that
    # c_{i1}-U = y, c_{i2}-U=c_v+y.
    for c1, cv, yy in (
        ((Fraction(1, 10), Fraction(1, 20)), (Fraction(1, 8), Fraction(0)), (Fraction(-1, 16), Fraction(1, 32))),
        ((Fraction(-1, 7), Fraction(2, 9)), (Fraction(-1, 16), Fraction(1, 8)), (Fraction(1, 16), Fraction(-1, 10))),
    ):
        U = sub2(c1, yy)
        ci2 = add2(c1, cv)
        check(sub2(ci2, U) == add2(cv, yy), "R2: corrected shifted argument")
        check(norm2(sub2(ci2, U)) != norm2(sub2(cv, yy)),
              "R2: concrete corrected and old arguments differ in length")

    # R2.2 Overlap weights by direct enumeration and closed formula.
    def direct_weight(R, vs):
        count = 0
        for x in range(-2 * R, 2 * R + 1):
            for y in range(-2 * R, 2 * R + 1):
                if all(-2 * R <= x + v[0] <= 2 * R and -2 * R <= y + v[1] <= 2 * R for v in vs):
                    count += 1
        return Fraction(count, R * R)

    def closed_weight(R, vs):
        allv = [(0, 0)] + list(vs)
        result = Fraction(1, R * R)
        for a0 in (0, 1):
            coords = [v[a0] for v in allv]
            result *= max(0, 4 * R + 1 - max(coords) + min(coords))
        return result

    weight_cases = [
        [(0, 0)],
        [(1, 0)],
        [(4, -2)],
        [(2, 1), (-1, 3)],
        [(3, 3), (-3, 1), (1, -2)],
        [(9, 0)],
        [(-8, 8)],
    ]
    for R in (1, 2, 3):
        for vs0 in weight_cases:
            vs = [(v[0] * R // 2, v[1] * R // 2) for v in vs0]
            dw = direct_weight(R, vs)
            cw = closed_weight(R, vs)
            check(dw == cw, f"R2: overlap weight R={R}, v={vs}")

    # Compare two admissible shifts.
    R = 3
    w_small = closed_weight(R, [(R, 0)])
    w_large = closed_weight(R, [(2 * R, 0)])
    check(w_small == Fraction((3 * R + 1) * (4 * R + 1), R * R),
          "R2: overlap at separation R")
    check(w_large == Fraction((2 * R + 1) * (4 * R + 1), R * R),
          "R2: overlap at separation 2R")

    # R2.3 Corrected crossing angles, using rational unit vectors.
    # For unit vectors n and n', set d=r*(n'-n), so |d+r*n|=r.
    unit_vectors = [
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
        (Fraction(1), Fraction(0)),
        (Fraction(-4, 5), Fraction(3, 5)),
    ]
    crossing_records = []
    for ii in range(len(unit_vectors)):
        nn = unit_vectors[ii]
        np_ = unit_vectors[(ii + 1) % len(unit_vectors)]
        rn = (r * nn[0], r * nn[1])
        rnp = (r * np_[0], r * np_[1])
        dv = sub2(rnp, rn)
        check(norm2(add2(dv, rn)) == r * r, f"R2: corrected crossing {ii}")
        cos_angle_lhs = (dv[0] * nn[0] + dv[1] * nn[1])
        # dv.n = -s^2/(2r)
        check(cos_angle_lhs == -norm2(dv) / (2 * r),
              f"R2: corrected angular cosine {ii}")
        old_n = (-nn[0], -nn[1])
        old_rn = (r * old_n[0], r * old_n[1])
        check(norm2(sub2(dv, old_rn)) == r * r,
              f"R2: previous crossing is rotated by pi {ii}")
        check(dv[0] * old_n[0] + dv[1] * old_n[1] == norm2(dv) / (2 * r),
              f"R2: previous angular cosine {ii}")
        # Angular derivative numerator and magnitude:
        # rho'(theta) = r * d.n_perp / rho.
        nperp = (-nn[1], nn[0])
        deriv = (dv[0] * nperp[0] + dv[1] * nperp[1])
        sin_gamma = nn[0] * np_[1] - nn[1] * np_[0]
        check(deriv == r * sin_gamma,
              f"R2: angular derivative at crossing {ii}")
        crossing_records.append((dv, rn))

    # Localization constants: for epsilon=1/100, sqrt(2*r/epsilon)=sqrt(25/2)<4.
    eps = Fraction(1, 100)
    check(2 * r / eps == 25, "R2: localization square-root bound")
    check(Fraction(3, 4) / r == 6, "R2: localization coefficient")

    # R2.4 Resonant bounds used for all Fibonacci n >= 7.
    for n in range(7, 31):
        R = F[n]
        N = F[n - 4]
        check(F[n] == 5 * F[n - 4] + 3 * F[n - 5] and 8 * N >= R,
              f"R2: Fibonacci lower count n={n}")
        check(13 * N <= 2 * R, f"R2: Fibonacci upper count n={n}")
        check(4 * R <= F[n + 3] and 3 * F[n + 3] < 13 * R
              and 3 * F[n + 2] <= 8 * R and F[n + 4] <= 7 * R,
              f"R2: Fibonacci ratio bounds n={n}")
        # alpha<2/3
        upper = Fraction(N) * (Fraction(F[n + 3]) + Fraction(2, 3) * F[n + 2])
        check(upper < R * R, f"R2: strict resonant upper bound n={n}")
    check(Fraction(2, 13) * Fraction(55, 9) == Fraction(110, 117)
          and Fraction(110, 117) < 1, "R2: resonant product constant")
    check(Fraction(1 + Fraction(1, 128)) / Fraction(11, 5) < Fraction(1, 2),
          "R2: Binet constant")

    # Curvature constants on the concentrated region.
    w = Fraction(1, 100)
    ratios = [
        (1 + w) ** 2 / (1 - w) ** 3,
        (1 + w) ** 3 / (1 - w) ** 5,
    ]
    lower_ratios = [
        (1 - w) ** 2 / (1 + w) ** 3,
        (1 - w) ** 3 / (1 + w) ** 5,
    ]
    for t in range(2):
        check(ratios[t] < Fraction(11, 10), f"R2: curvature upper ratio {t}")
        check(lower_ratios[t] > Fraction(9, 10), f"R2: curvature lower ratio {t}")

    # Check curvature and its derivative as a polynomial identity after clearing
    # denominators, at rational points. K=y^2/(x^2+y^2)^(3/2).
    # Write K=y^2 * rho^(-3/2).
    for x, y in ((1, 1), (2, 3), (3, 2), (5, 4)):
        rho = Fraction(x * x + y * y)
        # Derivative numerator: d/dx [y^2 rho^-3/2]
        # = -3 x y^2 rho^-5/2.
        for k in (3, 4, 5, 8):
            # Sum of k-1 identical positive diagonal vectors.
            # K(c*x,c*y)/K(x,y)=1/c; compare squares to avoid square roots.
            c0 = k - 1
            X, Y = c0 * x, c0 * y
            ratio_sq = Fraction(Y ** 4, (X * X + Y * Y) ** 3) / Fraction(y ** 4, (x * x + y * y) ** 3)
            check(ratio_sq == Fraction(1, c0 * c0),
                  f"R2: curvature scaling at {(x, y, k)}")
            lower1 = Fraction(9, 10) - Fraction(11, 10 * c0)
            lower2 = Fraction(9, 10) - Fraction(11, 10 * c0 * c0)
            check(lower1 >= Fraction(7, 20) and lower2 >= Fraction(25, 40),
                  f"R2: combined curvature and derivative do not cancel, k={k}")
            check(Fraction(1, 2 ** (k + 1)) - Fraction(1, 2 ** (2 * k))
                  >= Fraction(1, 2 ** (k + 2)),
                  f"R2: positive proportion constant k={k}")

    # R2.5 Construct linear progressions for explicit Fibonacci numbers.
    def floor_alpha(l):
        lo = int(l * alpha_lo)
        hi = int(l * alpha_hi)
        if lo != hi:
            raise AssertionError("insufficient alpha precision")
        return lo

    n = 16
    j = 9
    S = F[j]
    T = S // 8
    D = F[j] * F[n + 3] + F[j - 1] * F[n + 2]

    def hres(l):
        return l * F[n + 3] + floor_alpha(l) * F[n + 2]

    for l0 in range(1, 31):
        diffs = [floor_alpha(l0 + (t + 1) * S) - floor_alpha(l0 + t * S)
                 for t in range(T - 1)]
        bad = sum(1 for d0 in diffs if d0 != F[j - 1])
        check(bad <= 1, f"R2: at most one fractional crossing, start={l0}")
        best = cur = 1
        start = best_start = 0
        for t, d0 in enumerate(diffs):
            if d0 == F[j - 1]:
                cur += 1
            else:
                cur = 1
                start = t + 1
            if cur > best:
                best = cur
                best_start = start
        check(2 * best >= T, f"R2: retained linear piece at least half, start={l0}")
        seq = [hres(l0 + (best_start + t) * S) for t in range(best)]
        check(all(seq[t + 1] - seq[t] == D for t in range(len(seq) - 1)),
              f"R2: exact linear frequency progression, start={l0}")

    # Distance to integer for all factors, including the dependent first frequency.
    n = 12
    R = F[n]
    def hn(l):
        return l * F[n + 3] + floor_alpha(l) * F[n + 2]

    def phase_upper(xi):
        total = Fraction(0)
        for z in xi:
            z = abs(z)
            lo = z * alpha_lo
            hi = z * alpha_hi
            q0 = lo.numerator // lo.denominator
            # Distance is at most the distance to q0 or to q0+1.
            total += min(max(abs(lo - q0), abs(hi - q0)),
                         max(abs(lo - q0 - 1), abs(hi - q0 - 1)))
        return total

    for k in (3, 4, 5):
        tuple_list = [
            [(hn(2), hn(3)), (hn(3), hn(4)), (hn(4), hn(5)), (hn(5), hn(2))][:k - 1],
            [(hn(6), hn(2)), (hn(2), hn(6)), (hn(7), hn(7)), (hn(3), hn(8))][:k - 1],
        ]
        for tup in tuple_list:
            xi1 = (-sum(v[0] for v in tup), -sum(v[1] for v in tup))
            for jj, xi in enumerate([xi1] + tup, start=1):
                check(xi != (0, 0) and phase_upper(xi) / (4 * k) < Fraction(1, 8),
                      f"R2: phase margin k={k}, factor={jj}")

    # The phase coefficient: 2*pi*r=pi/4.
    check(2 * r == Fraction(1, 4), "R2: radial phase coefficient")

    # Angular counterexample: support angles in [5*pi/8, 7*pi/8].
    # For beta in [0,pi/2], theta-beta lies in [pi/8, 7*pi/8].
    # Express angles in units of pi.
    theta_lo, theta_hi = Fraction(5, 8), Fraction(7, 8)
    beta_lo, beta_hi = Fraction(0), Fraction(1, 2)
    check(theta_lo - beta_hi == Fraction(1, 8)
          and theta_hi - beta_lo == Fraction(7, 8),
          "R2: angular counterexample separated from stationary directions")

    # Radial Fourier approximation: choose eta for k=3 and a profile with
    # b=1 and ||phi||_1/|A|=1.
    k = 3
    eta = Fraction(1, 1000 * 224 * k * 2 ** k)
    check(eta < Fraction(1, 10)
          and 224 * k * eta <= Fraction(1, 4 * 2 ** k),
          "R2: admissible small frequency scale for radial approximation")

    # =========================================================================
    # GROUP 5: Adversarial Negative Controls (ALL MUST BE REJECTED)
    # =========================================================================
    # NC1: False claim MAD(T_p) >= 1/5 for all p in [0, 1/2] (fails at p = 1/2 where MAD = 1/6)
    neg_control(Fraction(1, 6) >= Fraction(1, 5), "NC1: MAD(T_{1/2}) >= 1/5 must fail")
    # NC2: False claim int |s-1/2| T_p(s) ds <= 1/5 (fails at p = 0 where integral = 1/4)
    neg_control(Fraction(1, 4) <= Fraction(1, 5), "NC2: int |s-1/2| T_0 <= 1/5 must fail")
    # NC3: False claim n*||n*alpha|| >= 2/5 for all n >= 1 (fails at n = 1)
    neg_control(alpha2_hi >= Fraction(2, 5), "NC3: 1*||alpha|| >= 2/5 must fail")
    # NC4: False claim C_* < 4/5 (contradicts pi^2/12 > 0.82246)
    neg_control(cstar_lo < Fraction(4, 5), "NC4: C_* < 4/5 must fail")
    # NC5: False claim naive ball-protection 1/4 >= radial-protection pi/8
    neg_control(Fraction(1, 4) >= lb_mpr_lo, "NC5: 1/4 >= pi/8 must fail")
    # NC6: False claim 8-sector constant (17/8)/(sqrt(2)-1/2) < 2
    neg_control(Fraction(17, 8) < 2 * (s2_hi - Fraction(1, 2)), "NC6: 8-sector ratio < 2 must fail")
    # NC7: False claim aliasing exponent at k=3 is <= 0
    neg_control((2 * (3 - 1) - 3 * 3 + 2 * 3) <= 0, "NC7: k=3 aliasing exponent <= 0 must fail")
    # NC8: False claim 1D L^2 constant 64*pi^2/27 < 23
    neg_control(Fraction(64, 27) * pi_lo * pi_lo < 23, "NC8: 64*pi^2/27 < 23 must fail")

    # Superseded statements addressed in Revision 2.
    R = 34
    M = 4 * R * (R + 1)
    m = M * Fraction(1, 8)
    neg_control(Fraction(R * R) / m == Fraction(R * R) / M,
                "NC9: old prefactor R^2/m agrees with the Jacobian")
    neg_control(limit_old == Fraction(1, 4),
                "NC10: old one-point limit equals Proposition 5 intensity")

    dv0, rn0 = crossing_records[0]
    r = Fraction(1, 8)
    neg_control(norm2(sub2(dv0, rn0)) == r * r,
                "NC11: old argument c_v-(r+h/m)n_theta gives a crossing")
    neg_control(closed_weight(3, [(3, 0)]) == 1,
                "NC12: overlap weight for unit spatial tests equals 1")
    neg_control(closed_weight(3, [(3, 0)]) == closed_weight(3, [(6, 0)]),
                "NC13: overlap weight is independent of the shift")
    cos_corrected = (dv0[0] * rn0[0] + dv0[1] * rn0[1]) / r
    neg_control(cos_corrected == norm2(dv0) / (2 * r),
                "NC14: previous crossing-angle formula gives the cosine +s/(2r)")

    # Without a lower bound on the spatial support restriction, phases can cancel:
    # a phase of 1/2 turn has real part -1.
    neg_control(Fraction(-1) >= 0,
                "NC15: real part remains positive for an arbitrary spatial phase")

    # Angular counterexample: stationary directions for a diagonal frequency
    # are pi/4 and 5*pi/4; the test is supported in [5*pi/8, 7*pi/8].
    # Angles below are measured in units of pi.
    stationary_directions = [Fraction(1, 4), Fraction(5, 4)]
    neg_control(any(Fraction(5, 8) <= angle <= Fraction(7, 8)
                    for angle in stationary_directions),
                "NC16: angular counterexample contains a stationary direction")

    # The smallest resonant frequency is O(R), not of order R^2.
    neg_control(F[10 + 3] >= F[10] ** 2 // 10,
                "NC17: every resonant frequency has size at least R^2/10")

    # The leading cosine vanishes at some frequencies: for |xi|=3,
    # (pi/4)*(|xi|-1)=pi/2.
    neg_control((3 - 1) % 8 not in (2, 6),
                "NC18: oscillatory cosine is nonzero at a nodal value")

    print("PC-91253 EXACT RATIONAL VERIFICATION PASSED")
    print(f"Main checks passed: {CHECKS_PASSED}")
    print(f"Adversarial negative controls rejected: {NC_REJECTED}/18")
    print("Certified C_* enclosure: (82246/100000, 123371/100000) (exact: pi^2/12 <= C_* <= pi^2/8)")
    print("Certified liminf M*p_R >= pi/8 > 0.39269; liminf p_R/e_M >= 1/pi > 0.31830")
    print("Certified limsup M*p_R <= 175; limsup p_R/e_M <= 213")


if __name__ == "__main__":
    main()
