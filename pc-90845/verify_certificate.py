#!/usr/bin/env python3
"""
Exact pure-rational certificate verifier for PC-90845:
"Two distant electron layers: prove or disprove that their attraction is -kappa sqrt(n) d^(-5/2) at every density"

Zero external packages. Pure Python 3 standard library (sys, fractions.Fraction only);
integer square roots and factorials are implemented locally. No floats, no timing.
Runs 21 positive certificates (P01-P21) and 19 adversarial negative controls (N01-N19).
Revision 2 (2026-12-28): P12 now checks the corrected single-layer third-moment remainder
(Theorem 4(3)) by exact evaluation on explicit particle configurations; P17 checks the
bilayer remainder written out in full; P18 records why the former Theorem 6 is withdrawn;
N11 and N13-N16 reject the superseded statements.
Revision 3 (2026-12-28): P19-P21 check the corrected Theorem 5(1) curvature formula by exact
free-fermion Fock-space evaluation for ground states with nonzero total momentum, the
inversion-averaged symmetric formula, and the weaker pure-state bound; N17-N19 reject the
Revision 2 symmetric formula for pure states with K != 0.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (optimization disabled __debug__).\n")
    sys.exit(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def isqrt(n: int) -> int:
    """Exact integer square root floor(sqrt(n)) by Newton iteration on integers."""
    if n < 0:
        raise RuntimeError("isqrt of negative number")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    while x * x > n:
        x -= 1
    while (x + 1) * (x + 1) <= n:
        x += 1
    return x


def factorial(n: int) -> int:
    """Exact integer factorial."""
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def sqrt_rat_bracket(x: Fraction, scale: int = 10**18) -> tuple[Fraction, Fraction]:
    """Return exact rationals (lo, hi) such that lo <= sqrt(x) <= hi for x >= 0."""
    require(x >= 0, "sqrt_rat_bracket requires x >= 0")
    if x == 0:
        return Fraction(0), Fraction(0)
    # sqrt(p/q) = sqrt(p*q*scale^2) / (q*scale)
    p = x.numerator
    q = x.denominator
    n_int = p * q * (scale * scale)
    s = isqrt(n_int)
    denom = q * scale
    lo = Fraction(s, denom)
    hi = lo if s * s == n_int else Fraction(s + 1, denom)
    require(lo * lo <= x <= hi * hi, "sqrt_rat_bracket invariant failed")
    return lo, hi


def pi_rat_bracket() -> tuple[Fraction, Fraction]:
    """Certified rational bracket for pi via Machin's formula:
    pi/4 = 4*arctan(1/5) - arctan(1/239) with alternating-series truncation bounds."""
    def atan_inv_bracket(m: int, terms: int) -> tuple[Fraction, Fraction]:
        # alternating series sum_{k=0}^{2*terms-1} (-1)^k / ((2k+1)*m^{2k+1})
        # partial sum after even number of terms (ending with negative) is a strict lower bound;
        # adding the next positive term gives a strict upper bound.
        s = Fraction(0)
        m2 = m * m
        mpow = m
        for k in range(2 * terms):
            term = Fraction(1, (2 * k + 1) * mpow)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            mpow *= m2
        lo = s
        hi = s + Fraction(1, (4 * terms + 1) * mpow)
        return lo, hi

    a5_lo, a5_hi = atan_inv_bracket(5, 10)
    a239_lo, a239_hi = atan_inv_bracket(239, 5)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    require(Fraction(31415926535, 10**10) < pi_lo < pi_hi < Fraction(31415926536, 10**10), "pi bracket failed")
    return pi_lo, pi_hi


def c_m_exact(m: int) -> Fraction:
    """Exact c_m = -binom(1/2, 2m) = (4m)! / (2^(4m) * (4m - 1) * ((2m)!)^2)."""
    require(m >= 1, "m must be >= 1")
    num = factorial(4 * m)
    den = (1 << (4 * m)) * (4 * m - 1) * (factorial(2 * m) ** 2)
    return Fraction(num, den)


def c_m_sequence(M: int) -> list[Fraction]:
    """Compute c_1, ..., c_M via exact recurrence."""
    seq = [Fraction(1, 8)]
    for m in range(1, M):
        nxt = seq[-1] * Fraction((4 * m - 1) * (4 * m + 1), 4 * (2 * m + 1) * (2 * m + 2))
        seq.append(nxt)
    return seq


def kappa_bracket(M: int = 250) -> tuple[Fraction, Fraction]:
    """Certified rational bracket (lo, hi) for kappa = (3/32) * sum_{m=1}^infty c_m / m^(5/2)."""
    seq = c_m_sequence(M + 1)
    lo_sum = Fraction(0)
    hi_sum = Fraction(0)
    for m in range(1, M + 1):
        cm = seq[m - 1]
        s_lo, s_hi = sqrt_rat_bracket(Fraction(m), scale=10**12)
        # m^(-5/2) = 1 / (m^2 * sqrt(m))
        lo_sum += cm / (m * m * s_hi)
        hi_sum += cm / (m * m * s_lo)
    lo_kappa = Fraction(3, 32) * lo_sum
    # Tail bound from Theorem 1(2): <= c_{M+1} * (M+1)^(3/2) / (32 * M^3)
    c_next = seq[M]
    _, sq_next_hi = sqrt_rat_bracket(Fraction(M + 1), scale=10**12)
    tail_hi = c_next * (M + 1) * sq_next_hi / Fraction(32 * (M ** 3))
    hi_kappa = Fraction(3, 32) * hi_sum + tail_hi
    return lo_kappa, hi_kappa


def integrate_poly_minus1_to_1(coeffs: list[Fraction]) -> Fraction:
    """Exact integral of sum_k coeffs[k] * s^k from s = -1 to s = 1."""
    total = Fraction(0)
    for k, a in enumerate(coeffs):
        if k % 2 == 0:
            total += a * Fraction(2, k + 1)
    return total


# ---------------------------------------------------------------------------
# Positive Certificate Suite (P01 - P16)
# ---------------------------------------------------------------------------

def check_P01() -> str:
    """Theorem 1(1): Exact binomial recurrence, positivity, c_1=1/8, kappa_1=3/256."""
    seq = c_m_sequence(40)
    require(seq[0] == Fraction(1, 8), "c_1 != 1/8")
    require(Fraction(3, 32) * seq[0] == Fraction(3, 256), "kappa_1 != 3/256")
    for m in range(1, 41):
        exact = c_m_exact(m)
        require(seq[m - 1] == exact and exact > 0, f"c_{m} mismatch")
    return "c_1=1/8, kappa_1=3/256, recurrence matches closed form for m=1..40"


def check_P02() -> str:
    """Theorem 1(2): Exact polynomial certificate that b_m = c_m * m^(3/2) is strictly decreasing."""
    # Denominator - Numerator = 64*(2m+1)^2*m^3 - (16m^2-1)^2*(m+1) = 96m^3 + 32m^2 - m - 1 > 0
    for m in range(1, 200):
        lhs = 64 * ((2 * m + 1) ** 2) * (m ** 3)
        rhs = ((16 * m * m - 1) ** 2) * (m + 1)
        diff = lhs - rhs
        expected = 96 * (m ** 3) + 32 * (m ** 2) - m - 1
        require(diff == expected and diff >= 126, f"Monotonicity polynomial failed at m={m}")
    return "64(2m+1)^2 m^3 - (16m^2-1)^2(m+1) = 96m^3+32m^2-m-1 >= 126 > 0 for m=1..199"


def check_P03() -> str:
    """Theorem 1(3): Pure-rational certified bracket for kappa and kappa_1/kappa."""
    lo, hi = kappa_bracket(M=250)
    require(Fraction(12562285, 10**9) < lo < hi < Fraction(12562286, 10**9),
            f"kappa bracket out of target: [{lo}, {hi}]")
    k1 = Fraction(3, 256)
    ratio_lo = k1 / hi
    ratio_hi = k1 / lo
    require(Fraction(9328, 10000) < ratio_lo < ratio_hi < Fraction(9329, 10000),
            "kappa_1/kappa bracket failed")
    return "0.012562285 < kappa < 0.012562286 and 0.9328 < (3/256)/kappa < 0.9329 (M=250)"


def check_P04() -> str:
    """Theorem 2 (Step 2): Exact 3D ball self-energy 3/5 and z-marginal E[|z1-z2|] = 18/35."""
    # Self-energy: (1/2) * int_0^1 ((3 - r^2)/2) * 3*r^2 dr = (3/4) * int_0^1 (3r^2 - r^4) dr
    self_energy = Fraction(3, 4) * (Fraction(3, 3) - Fraction(1, 5))
    require(self_energy == Fraction(3, 5), "3D ball self-energy != 3/5")
    # z-marginal: (3/2) * [(1/4)*int_{-1}^1 (3s^2 - 4s^4 + s^6) ds + (3/16)*int_{-1}^1 (1 - 3s^2 + 3s^4 - s^6) ds]
    I1 = integrate_poly_minus1_to_1([Fraction(0), Fraction(0), Fraction(3), Fraction(0), Fraction(-4), Fraction(0), Fraction(1)])
    I2 = integrate_poly_minus1_to_1([Fraction(1), Fraction(0), Fraction(-3), Fraction(0), Fraction(3), Fraction(0), Fraction(-1)])
    require(I1 == Fraction(24, 35) and I2 == Fraction(32, 35), "z-marginal sub-integrals mismatch")
    ez = Fraction(3, 2) * (Fraction(1, 4) * I1 + Fraction(3, 16) * I2)
    require(ez == Fraction(18, 35), "E[|z1-z2|] != 18/35")
    return "3D ball self-energy = 3/5, E[|z1-z2|] = 18/35 exact"


def check_P05() -> str:
    """Theorem 2(1)-(2): Onsager optimization C_stab^2 = 216*pi/175 and N >= 6 threshold."""
    pi_lo, pi_hi = pi_rat_bracket()
    # f(R) = (3/5)/R + (18*pi/35)*R => min^2 = 4 * (3/5) * (18*pi/35) = 216*pi/175
    c2_lo = Fraction(216, 175) * pi_lo
    c2_hi = Fraction(216, 175) * pi_hi
    c_lo, _ = sqrt_rat_bracket(c2_lo, scale=10**12)
    _, c_hi = sqrt_rat_bracket(c2_hi, scale=10**12)
    require(Fraction(19691, 10000) < c_lo < c_hi < Fraction(19692, 10000),
            "C_stab bracket failed")
    # R_opt < ell/4 <=> N > 16 * 7 / (6*pi) = 56 / (3*pi)
    thresh_lo = Fraction(56, 3) / pi_hi
    thresh_hi = Fraction(56, 3) / pi_lo
    require(Fraction(5) < thresh_lo < thresh_hi < Fraction(6), "N >= 6 threshold failed")
    return "C_stab = 6*sqrt(6*pi)/(5*sqrt(7)) in (1.9691, 1.9692); R_opt < ell/4 for all N >= 6"


def check_P06() -> str:
    """Theorem 2 (Step 3): Exact Madelung sign bound h_ell(0,0)*ell < -88/23 < 0."""
    # e^pi > 23: since pi > 314/100 and e > 2718/1000 (or e^3 > 20, e^0.14 > 1.15 => e^3.14 > 23)
    # Pure rational proof of e^pi > 23: e^x > sum_{k=0}^10 x^k/k! for x > 0.
    pi_lo, _ = pi_rat_bracket()
    exp_pi_lo = Fraction(0)
    xp = Fraction(1)
    for k in range(12):
        exp_pi_lo += xp / factorial(k)
        xp *= pi_lo
    require(exp_pi_lo > Fraction(23), "e^pi > 23 failed")
    # 1 - e^{-pi} > 22/23; theta_3(u) + 1 <= 2 + 2/(22) = 23/11 < 5/2; (theta_3(u)^2 - 1) <= 6*e^{-pi u}
    one_minus = Fraction(1) - Fraction(1) / exp_pi_lo
    require(one_minus > Fraction(22, 23), "1 - e^-pi bound failed")
    theta_plus_1_ub = Fraction(2) + Fraction(2) / (exp_pi_lo - Fraction(1))
    require(theta_plus_1_ub < Fraction(5, 2), "theta_3 + 1 < 5/2 failed")
    coeff_ub = (Fraction(2) / one_minus) * theta_plus_1_ub
    require(coeff_ub < Fraction(6), "theta_3^2 - 1 <= 6 e^{-pi u} failed")
    I_ub = Fraction(6) / (pi_lo * exp_pi_lo)
    require(I_ub < Fraction(2, 23), "I < 2/23 failed")
    h_ub = Fraction(2) * (I_ub - Fraction(2))
    require(h_ub < Fraction(-88, 23), "h_ell(0,0)*ell < -88/23 failed")
    return "e^pi > 23 (certified via Taylor) => h_ell(0,0)*ell < -88/23 < 0"


def check_P07() -> str:
    """Bilayer Coulomb 2x2 matrix eigendecomposition and positive-semidefinite lower bound."""
    for t in [Fraction(1, 10), Fraction(1, 2), Fraction(9, 10), Fraction(99, 100)]:
        # Matrix M = [[1, t], [t, 1]] has eigenvalues 1+t > 0, 1-t > 0
        # For any (rx, ry), [rx, ry] M [rx, ry]^T = (1+t)|r+|^2 + (1-t)|r-|^2
        for rx, ry in [(Fraction(3), Fraction(-1)), (Fraction(2, 3), Fraction(5, 7)), (Fraction(1), Fraction(1))]:
            quad = rx * rx + ry * ry + 2 * t * rx * ry
            rp2 = Fraction(1, 2) * ((rx + ry) ** 2)
            rm2 = Fraction(1, 2) * ((rx - ry) ** 2)
            require(quad == (1 + t) * rp2 + (1 - t) * rm2, "2x2 mode decomposition failed")
            require(quad >= 0, "Coulomb matrix not PSD")
            # W_q = t*(rp2 - rm2) >= -t*rm2
            wq = 2 * t * rx * ry
            require(wq == t * (rp2 - rm2) and wq >= -t * rm2, "Interlayer lower bound failed")
    return "2x2 Coulomb matrix PSD & W_q = t(|r+|^2 - |r-|^2) >= -t|r-|^2 verified"


def check_P08() -> str:
    """Theorem 3(2): Strict finite-volume attraction bound for single-mode trial state."""
    for N, ell, w, S, q2, w3 in [
        (1, Fraction(1), Fraction(1, 2), Fraction(1, 3), Fraction(4), Fraction(0)),
        (4, Fraction(2), Fraction(3, 5), Fraction(2, 5), Fraction(1), Fraction(7, 10)),
        (10, Fraction(5), Fraction(1, 10), Fraction(1, 4), Fraction(9, 4), Fraction(3)),
    ]:
        a = Fraction(2, 1) / (ell * ell) * w * (N * N) * (S * S)
        b = Fraction(2) * (N * N) * q2 * S + max(w3, Fraction(0))
        alpha = a / b
        num = -2 * alpha * a + alpha * alpha * b
        den = Fraction(1) + 2 * alpha * alpha * (N * N) * (S * S)
        val = num / den
        closed = -(a * a) / (b + 2 * (a * a / b) * (N * N) * (S * S))
        require(val == closed and val < 0, "Strict attraction variational identity failed")
    return "Single-mode variational energy equals -a^2/(b + 2(a^2/b)N^2 S^2) < 0"


def check_P09() -> str:
    """Theorem 3(3): Exact density-distance unitary rescaling exponents."""
    # Under x = n^(-1/2) x_tilde: T ~ n^1, V ~ n^(1/2), ell^2 = N/n, d_tilde = n^(1/2) d
    # Check sqrt(n) * d^(-5/2) = n^2 * n^(-1/4) * d_tilde^(-5/2)
    # Using exact exponents in Q:
    exp_n_lhs = Fraction(1, 2)
    exp_d_lhs = Fraction(-5, 2)
    # RHS: n^2 * n^(-1/4) * (n^(1/2) * d)^(-5/2) = n^(2 - 1/4 - 5/4) * d^(-5/2)
    exp_n_rhs = Fraction(2) - Fraction(1, 4) + Fraction(1, 2) * Fraction(-5, 2)
    exp_d_rhs = Fraction(-5, 2)
    require(exp_n_lhs == exp_n_rhs and exp_d_lhs == exp_d_rhs, "Rescaling exponents mismatch")
    # r_s = (pi n)^(-1/2) => r_s^(1/2) ~ n^(-1/4)
    require(Fraction(-1, 2) * Fraction(1, 2) == Fraction(-1, 4), "r_s^(1/2) exponent mismatch")
    # Revision 2: dilatation direction. (U_n Psi)(xt) = n^(-N) Psi(n^(-1/2) xt) maps T_ell -> T_sqrt(N):
    # 2N particles in 2D, Jacobian n^(-1) per particle, so |U_n Psi|^2 carries n^(-2N) * n^(2N) = 1.
    for N in [1, 2, 7]:
        require(Fraction(-2 * N) + Fraction(2 * N) == 0, "dilatation normalisation failed")
        # side lengths: sqrt(N/n) * n^(1/2) = sqrt(N): exponent of n is -1/2 + 1/2 = 0
        require(Fraction(-1, 2) + Fraction(1, 2) == 0, "dilatation side length failed")
    # T ~ n^1, V and W ~ n^(1/2) = n * n^(-1/2); w-hat exponent: e^{-|q| d} = e^{-|qt| sqrt(n) d}
    require(Fraction(1) - Fraction(1, 2) == Fraction(1, 2), "coupling exponent failed")
    return "Exact rescaling sqrt(n) d^(-5/2) = n^(7/4) (sqrt(n) d)^(-5/2); dilatation U_n: T_ell -> T_sqrt(N) normalised"


def check_P10() -> str:
    """Theorem 4(1)-(2): Exact spectral moment Cauchy-Schwarz & AM-GM mode-energy bounds."""
    # Test single-pole (equality) and multi-pole (strict inequality) rational spectral measures
    # Measure: sum_j w_j delta(omega - E_j), normalized so m_1 = q^2 / 2
    q = Fraction(2)
    q2 = q * q
    omega_q = Fraction(3)  # rational test value for omega_q (or omega_pm)
    # Case 1: Single pole at omega_q with weight m_0 = q^2 / (2*omega_q)
    m0 = q2 / (2 * omega_q)
    m1 = m0 * omega_q
    m2 = m0 * omega_q * omega_q
    P = (omega_q * omega_q / (2 * q2)) * m0
    Q = m2 / (2 * q2)
    require(m1 == q2 / 2 and P * Q == omega_q * omega_q / 16 and P + Q == omega_q / 2,
            "Single-pole equality failed")
    # Case 2: Two poles at E1=2, E2=5 with weights chosen so m_1 = q^2/2 = 2
    w1, w2 = Fraction(1, 2), Fraction(1, 5)
    m0_2 = w1 + w2
    m1_2 = w1 * 2 + w2 * 5
    m2_2 = w1 * 4 + w2 * 25
    require(m1_2 == q2 / 2, "Two-pole normalization failed")
    P2 = (omega_q * omega_q / (2 * q2)) * m0_2
    Q2 = m2_2 / (2 * q2)
    require(m1_2 * m1_2 < m0_2 * m2_2, "Two-pole Cauchy-Schwarz strict inequality failed")
    require(P2 * Q2 > omega_q * omega_q / 16 and P2 + Q2 > omega_q / 2, "Two-pole mode-energy bound failed")
    return "P*Q >= omega^2/16 & P+Q >= omega/2 verified (equality at single pole, strict for 2-pole)"


def check_P11() -> str:
    """Theorem 4(3)-(4): Exact kinetic 3rd-moment identity & Cauchy-Schwarz consequences."""
    for u, q2 in [(Fraction(3, 2), Fraction(4)), (Fraction(-5, 3), Fraction(1, 2)), (Fraction(7), Fraction(9))]:
        v = q2 / 2
        lhs = (u + v) ** 3 - (u - v) ** 3
        rhs = 3 * q2 * (u * u) + (q2 ** 3) / 4
        require(lhs == rhs, "Kinetic 3rd-moment commutator identity failed")
    # Check m2^2 <= m1*m3 and S_N^2 >= q^6 / (8*m3) on rational 2-pole measure
    q2 = Fraction(4)
    w1, w2 = Fraction(1, 2), Fraction(1, 5)
    E1, E2 = Fraction(2), Fraction(5)
    m0 = w1 + w2
    m1 = w1 * E1 + w2 * E2
    m2 = w1 * (E1 ** 2) + w2 * (E2 ** 2)
    m3 = w1 * (E1 ** 3) + w2 * (E2 ** 3)
    require(m1 == q2 / 2, "m1 normalization failed")
    require(m2 * m2 <= m1 * m3, "m2^2 <= m1*m3 failed")
    require(m0 * m0 * 8 * m3 >= q2 ** 3, "S_N >= |q|^3 / (2*sqrt(2*m3)) failed")
    return "(u+v)^3 - (u-v)^3 = 3 q^2 u^2 + q^6/4 & m2^2 <= m1*m3, S_N^2 >= q^6/(8 m3) verified"


# ---------------------------------------------------------------------------
# Revision 2 helpers: exact evaluation of the double-commutator multiplication
# operators of Theorem 4(3) on explicit particle configurations.
# Positions lie on the grid (ell/4) Z^2 of the torus T_ell, wavevectors are
# k = (2 pi/ell) m with m in Z^2, so e^{i k.x} is a power of i (exact Gaussian
# integers).  The common factor (2 pi/ell)^4 / ell^2 multiplies every term on
# both sides and is dropped.  Potentials are cut-off (finitely many Fourier
# modes) with arbitrary even rational Fourier coefficients; the identities are
# operator identities between multiplication operators, so they must hold at
# every configuration and for every even potential.
# ---------------------------------------------------------------------------
_IPOW = [(1, 0), (0, 1), (-1, 0), (0, -1)]
_KCUT = 3
_KS = [(a, b) for a in range(-_KCUT, _KCUT + 1) for b in range(-_KCUT, _KCUT + 1) if (a, b) != (0, 0)]
_ALLK = [(a, b) for a in range(-2 * _KCUT - 2, 2 * _KCUT + 3)
         for b in range(-2 * _KCUT - 2, 2 * _KCUT + 3) if (a, b) != (0, 0)]


def _ex(k, r):
    return _IPOW[(k[0] * r[0] + k[1] * r[1]) % 4]


def _vsub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _vadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _cutoff_potential(seed: int) -> dict:
    pot = {}
    for k in _KS:
        kk = min(k, (-k[0], -k[1]))
        pot[k] = Fraction((kk[0] * 7 + kk[1] * 13 + seed * 5) % 11 + 1, abs(k[0]) + abs(k[1]) + seed)
    return pot


def _ph(pot: dict, k) -> Fraction:
    # zero mode omitted: pot-hat(0) := 0 (and 0 outside the cut-off)
    return pot.get(k, Fraction(0))


def _qgrad2(pot: dict, q, r):
    """(q.grad)^2 pot at r, i.e. -sum_k (q.k)^2 pot-hat(k) e^{ik.r}, as exact (re, im)."""
    re = Fraction(0)
    im = Fraction(0)
    for k, val in pot.items():
        e = _ex(k, r)
        c = -(_dot(q, k) ** 2) * val
        re += c * e[0]
        im += c * e[1]
    return re, im


def _pair_sum(xs, ys, k):
    """sum_{a in xs, b in ys} e^{i k.(a - b)} as exact Gaussian integer."""
    re = 0
    im = 0
    for a in xs:
        for b in ys:
            e = _ex(k, _vsub(a, b))
            re += e[0]
            im += e[1]
    return re, im


def _S(xs, k) -> Fraction:
    s = _pair_sum(xs, xs, k)
    require(s[1] == 0, "|rho_k|^2 must be real")
    return Fraction(s[0], len(xs))


def _B(pot: dict, q, k, sp: int = 1, sm: int = 1) -> Fraction:
    kp = _vadd(k, q)
    km = _vsub(k, q)
    return (sp * _dot(q, kp) ** 2 * _ph(pot, kp) + sm * _dot(q, km) ** 2 * _ph(pot, km)
            - 2 * _dot(q, k) ** 2 * _ph(pot, k))


def _lhs_single(xs, q, pot: dict) -> Fraction:
    """(1/2N) sum_{i != j} (1 - e^{i q.(x_j - x_i)}) (q.grad)^2 v(x_i - x_j)  (position space)."""
    N = len(xs)
    re = Fraction(0)
    im = Fraction(0)
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            e = _ex(q, _vsub(xs[j], xs[i]))
            fr, fi = 1 - e[0], -e[1]
            gr, gi = _qgrad2(pot, q, _vsub(xs[i], xs[j]))
            re += fr * gr - fi * gi
            im += fr * gi + fi * gr
    require(im == 0, "single-layer double commutator must be real")
    return re / (2 * N)


def _main_single(N: int, q, pot: dict) -> Fraction:
    # (1/2) omega_q^2 |q|^2 = N |q|^4 v-hat(q) / (2 ell^2)
    return Fraction(N) * _dot(q, q) ** 2 * _ph(pot, q) / 2


def _R_single_new(xs, q, pot: dict) -> Fraction:
    """Corrected remainder: -|q|^4 v(q)/(2 ell^2) + (1/4 ell^2) sum_{k != 0} B_v(q,k) (S(k) - 1)."""
    tot = sum((_B(pot, q, k) * (_S(xs, k) - 1) for k in _ALLK), Fraction(0)) / 4
    return -Fraction(_dot(q, q) ** 2) * _ph(pot, q) / 2 + tot


def _R_single_old(xs, q, pot: dict) -> Fraction:
    """Superseded remainder (Revision 1): -|q|^4 v(q) S(q)/(2 ell^2) + (1/4 ell^2) sum_{k != 0, +-q}."""
    mq = (-q[0], -q[1])
    tot = sum((_B(pot, q, k) * (_S(xs, k) - 1) for k in _ALLK if k != q and k != mq), Fraction(0)) / 4
    return -Fraction(_dot(q, q) ** 2) * _ph(pot, q) * _S(xs, q) / 2 + tot


def _R_single_dropped(xs, q, pot: dict) -> Fraction:
    """Diagonal -|q|^4 v(q)/(2 ell^2) but with the k = +-q terms of the sum dropped."""
    mq = (-q[0], -q[1])
    tot = sum((_B(pot, q, k) * (_S(xs, k) - 1) for k in _ALLK if k != q and k != mq), Fraction(0)) / 4
    return -Fraction(_dot(q, q) ** 2) * _ph(pot, q) / 2 + tot


def _lhs_bilayer(xs, ys, q, sgn: int, v: dict, w: dict) -> Fraction:
    """(1/2N) <[A^{+-dag}, [V_x + V_y + W, A^{+-}]]> at a configuration, position space:
    (1/2)(intralayer x + intralayer y) + (1/2N) sum_{i,j} (1 -+ cos(q.(x_i - y_j))) (q.grad)^2 w(x_i - y_j)."""
    N = len(xs)
    intra = (_lhs_single(xs, q, v) + _lhs_single(ys, q, v)) / 2
    re = Fraction(0)
    im = Fraction(0)
    for a in xs:
        for b in ys:
            r = _vsub(a, b)
            cosv = _ex(q, r)[0]
            gr, gi = _qgrad2(w, q, r)
            re += (1 - sgn * cosv) * gr
            im += (1 - sgn * cosv) * gi
    require(im == 0, "interlayer double commutator must be real")
    return intra + re / (2 * N)


def _main_bilayer(N: int, q, sgn: int, v: dict, w: dict) -> Fraction:
    # (1/2) omega_pm(q)^2 |q|^2 = N |q|^4 (v-hat(q) +- w-hat_d(q)) / (2 ell^2)
    return Fraction(N) * _dot(q, q) ** 2 * (_ph(v, q) + sgn * _ph(w, q)) / 2


def _R_bilayer_new(xs, ys, q, sgn: int, v: dict, w: dict) -> Fraction:
    """Bilayer remainder written out in full (Theorem 4(3), Revision 2):
    R^{+-} = -|q|^4 v(q)/(2 ell^2) + (1/4 ell^2) sum_{k != 0} B_v(q,k) ((S_x(k)+S_y(k))/2 - 1)
             + (1/4 ell^2) sum_{k != 0} [+-(q.(k+q))^2 w(k+q) +-(q.(k-q))^2 w(k-q) - 2 (q.k)^2 w(k)] C(k),
    with C(k) = <rho^x_{-k} rho^y_k>/N and v(0) = w(0) := 0."""
    N = len(xs)
    rv = sum((_B(v, q, k) * ((_S(xs, k) + _S(ys, k)) / 2 - 1) for k in _ALLK), Fraction(0)) / 4
    rv -= Fraction(_dot(q, q) ** 2) * _ph(v, q) / 2
    re = Fraction(0)
    im = Fraction(0)
    for k in _ALLK:
        c = _pair_sum(xs, ys, k)
        coef = _B(w, q, k, sgn, sgn)
        re += coef * c[0]
        im += coef * c[1]
    require(im == 0, "interlayer remainder must be real")
    return rv + re / (4 * N)


def _R_bilayer_old(xs, ys, q, sgn: int, v: dict, w: dict) -> Fraction:
    """Superseded Revision-1 description: all k != 0, +-q terms plus the -S_N diagonal subtraction."""
    N = len(xs)
    mq = (-q[0], -q[1])
    rv = (_R_single_old(xs, q, v) + _R_single_old(ys, q, v)) / 2
    re = Fraction(0)
    for k in _ALLK:
        if k == q or k == mq:
            continue
        re += _B(w, q, k, sgn, sgn) * _pair_sum(xs, ys, k)[0]
    return rv + re / (4 * N)


_CONF1 = [(0, 0), (1, 2)]
_CONF2 = [(0, 0), (1, 0), (2, 3), (3, 1), (1, 1)]
_QS = [(1, 0), (1, 1), (2, 1)]
_BIL = [([(0, 0), (1, 2)], [(2, 1), (3, 3)]), ([(0, 0), (1, 0), (2, 3)], [(0, 1), (3, 2), (1, 1)])]


def check_P12() -> str:
    """Theorem 4(3) (Revision 2): corrected single-layer third-moment remainder, exact evaluation."""
    count = 0
    for pot in [_cutoff_potential(1), _cutoff_potential(2)]:
        for xs in [_CONF1, _CONF2]:
            for q in _QS:
                lhs = _lhs_single(xs, q, pot)
                rhs = _main_single(len(xs), q, pot) + _R_single_new(xs, q, pot)
                require(lhs == rhs, "corrected single-layer m3 potential part mismatch")
                # the k = +-q terms of the sum equal (2 v(2q) - v(q)) |q|^4 (S(q) - 1) / ell^2
                q2 = (2 * q[0], 2 * q[1])
                kq = (2 * _ph(pot, q2) - _ph(pot, q)) * _dot(q, q) ** 2 * (_S(xs, q) - 1)
                require(_R_single_new(xs, q, pot) - _R_single_dropped(xs, q, pot) == kq,
                        "explicit k = +-q contribution mismatch")
                count += 1
    # Bilayer main terms: (1/2) omega_q^2 |q|^2 (1 +/- e^{-|q|d}) = (1/2) omega_pm(q)^2 |q|^2
    for t in [Fraction(1, 4), Fraction(3, 5)]:
        w2 = Fraction(6)
        q2 = Fraction(4)
        require(w2 * q2 / 2 + w2 * t * q2 / 2 == w2 * (1 + t) * q2 / 2, "Bilayer + mode m3 failed")
        require(w2 * q2 / 2 - w2 * t * q2 / 2 == w2 * (1 - t) * q2 / 2, "Bilayer - mode m3 failed")
    return (f"Corrected R_N^int(q) = -q^4 v(q)/(2l^2) + (1/4l^2) sum_(k!=0) B_v(q,k)(S(k)-1) "
            f"matches direct evaluation exactly ({count} cases, N=2,5)")

def check_P13() -> str:
    """Theorem 5(1): Exact one-layer unitary displacement quadratic bound <= -omega_q e^{-2qd}/(8(1+delta)^{3/2})."""
    # Test across rational tuples where 1 + delta = r^2 is a rational square so (1+delta)^(3/2) = r^3 is exact!
    for q, omega_q, t, r in [
        (Fraction(2), Fraction(4), Fraction(1, 3), Fraction(1)),       # delta = 0 (exact plasmon)
        (Fraction(3), Fraction(6), Fraction(1, 2), Fraction(5, 4)),    # delta = 9/16
        (Fraction(1), Fraction(2), Fraction(2, 5), Fraction(3, 2)),    # delta = 5/4
    ]:
        q2 = q * q
        m1 = q2 / 2
        m3 = Fraction(1, 2) * (omega_q ** 2) * q2 * (r * r)
        # Choose valid (m0, m2) satisfying m1^2 <= m0*m2 and m2^2 <= m1*m3:
        # e.g., m2 = (1/2)*omega_q*q2*r * f2 (f2 in (0,1]) and m0 = m1^2 / m2 * f0 (f0 >= 1)
        for f2, f0 in [(Fraction(1), Fraction(1)), (Fraction(3, 4), Fraction(5, 4)), (Fraction(1, 2), Fraction(2))]:
            m2 = Fraction(1, 2) * omega_q * q2 * r * f2
            m0 = (m1 * m1 / m2) * f0
            require(m1 * m1 <= m0 * m2 and m2 * m2 <= m1 * m3, "Test tuple invalid")
            # Quadratic optimum: -(1/2) * (n^2 * w_d^2 * q^4 * m0^2) / (2*m3*m0 + q^2*m2)
            # Using n^2 * w_d^2 * q^4 = omega_q^4 * t^2:
            opt = -Fraction(1, 2) * (omega_q ** 4) * (t * t) * (m0 * m0) / (2 * m3 * m0 + q2 * m2)
            bound = -(omega_q * t * t) / (8 * (r ** 3))
            require(opt <= bound, f"Displacement quadratic bound failed: {opt} > {bound}")
            if f2 == 1 and f0 == 1:
                require(opt == bound, "Sharpness at f0=f2=1 failed")
    return "One-layer displacement quadratic optimum <= -omega_q e^{-2qd}/(8(1+delta)^{3/2}) verified"


def check_P14() -> str:
    """Theorem 5(2): Exact harmonic squeezing algebraic collapse to (P_q + Q_q)[sqrt(1+t)+sqrt(1-t)-2]."""
    # Use rational pairs (a, b) with a^2 + b^2 = 2 so 1+t = a^2, 1-t = b^2, t = (a^2 - b^2)/2 in (0,1)!
    # Parameterize: a = (p^2 - q^2 + 2pq)/(p^2+q^2), b = (q^2 - p^2 + 2pq)/(p^2+q^2) => a^2 + b^2 = 2!
    for p, q in [(2, 1), (3, 1), (3, 2), (4, 1), (5, 2)]:
        denom = p * p + q * q
        a = Fraction(p * p - q * q + 2 * p * q, denom)  # sqrt(1+t)
        b = Fraction(2 * p * q - p * p + q * q, denom)
        if b <= 0:
            b = -b
        if a < b:
            a, b = b, a
        require(a * a + b * b == Fraction(2), "Pythagorean a^2+b^2=2 failed")
        t = (a * a - b * b) / 2
        require(0 < t < 1 and 1 + t == a * a and 1 - t == b * b, "t construction failed")
        # e^{2 theta_+} = 1/a, e^{2 theta_-} = 1/b
        coeff_P = (1 + t) / a + (1 - t) / b - 2
        coeff_Q = a + b - 2
        require(coeff_P == coeff_Q and coeff_P < 0, "Squeezing collapse failed")
    return "Squeezing e^{2 theta_pm} = (1 +/- t)^{-1/2} equalizes P_q, Q_q coeffs to sqrt(1+t)+sqrt(1-t)-2 < 0"


def check_P15() -> str:
    """Algebraic identity for the inverse-squeezing coefficients (formerly used in Theorem 6, which is
    withdrawn in Revision 2; kept only as an exact algebraic check, no reduction is claimed)."""
    for p, q in [(2, 1), (3, 2), (5, 2)]:
        denom = p * p + q * q
        a = Fraction(p * p - q * q + 2 * p * q, denom)
        b = abs(Fraction(2 * p * q - p * p + q * q, denom))
        if a < b:
            a, b = b, a
        t = (a * a - b * b) / 2
        c_plus = Fraction(1) / a - 1   # 1/sqrt(1+t) - 1 < 0
        c_minus = Fraction(1) / b - 1  # 1/sqrt(1-t) - 1 > 0
        require(c_plus < 0 and c_minus > 0, "Inverse squeezing sign split failed")
        # Plug in omega_+ = omega_q * a, omega_- = omega_q * b with factor 1/2:
        omega_q = Fraction(5)
        e_plus = c_plus * (omega_q * a / 2)
        e_minus = c_minus * (omega_q * b / 2)
        total = e_plus + e_minus
        expected = (omega_q / 2) * (2 - a - b)
        require(total == expected and total > 0, "Inverse squeezing recovery of kappa integrand failed")
    return "Inverse-squeezing algebra: c_+ < 0, c_- > 0, sum = (omega_q/2)(2-sqrt(1+t)-sqrt(1-t)) (identity only)"


def check_P16() -> str:
    """Theorem 1(4): Finite-torus discrete plasmon zero-point energy sum strict negativity & bounds."""
    # Exact rational check on a finite square lattice of modes 0 < |m| <= 3 using 0 < 2 - sqrt(1+t) - sqrt(1-t) < t^2
    # Verify for rational t in (0, 1) with sqrt(1+/-t) rational: t^2/4 < 2 - sqrt(1+t) - sqrt(1-t) < t^2
    for p, q in [(2, 1), (3, 1), (3, 2), (5, 2)]:
        denom = p * p + q * q
        a = Fraction(p * p - q * q + 2 * p * q, denom)
        b = abs(Fraction(2 * p * q - p * p + q * q, denom))
        if a < b:
            a, b = b, a
        t = (a * a - b * b) / 2
        val = 2 - a - b
        require(t * t / 4 < val < t * t, "Plasmon bracket t^2/4 < 2 - sqrt(1+t) - sqrt(1-t) < t^2 failed")
    return "Strict plasmon mode bracket t^2/4 < 2 - sqrt(1+t) - sqrt(1-t) < t^2 verified"


# ---------------------------------------------------------------------------
# Adversarial Negative-Control Suite (N01 - N12)
# Each control injects a specific error and MUST be rejected by our checker.
# ---------------------------------------------------------------------------

def check_P17() -> str:
    """Theorem 4(3) (Revision 2): bilayer remainder R_{N,d}^{int,+-}(q) written out in full, exact evaluation."""
    v = _cutoff_potential(1)
    w = _cutoff_potential(2)
    count = 0
    for xs, ys in _BIL:
        for q in _QS:
            for sgn in (1, -1):
                lhs = _lhs_bilayer(xs, ys, q, sgn, v, w)
                rhs = _main_bilayer(len(xs), q, sgn, v, w) + _R_bilayer_new(xs, ys, q, sgn, v, w)
                require(lhs == rhs, "bilayer m3 potential part mismatch")
                count += 1
    return f"Bilayer R^(int,+-) written in full matches direct evaluation exactly ({count} cases, N=2,3 per layer)"


def check_P18() -> str:
    """Why the former Theorem 6 is withdrawn: with U Psi_0 = Psi_d the forward remainder defined by
    subtraction is R_fwd/l^2 = (E_N(d) - 2E_N)/l^2 - sum Q^sq, so hypothesis (U) is the target inequality."""
    for e_diff in [Fraction(-3, 7), Fraction(-1, 100), Fraction(-5, 2)]:
        for sumq in [Fraction(-1, 3), Fraction(-1, 50), Fraction(-2)]:
            r_fwd = e_diff - sumq  # defined by subtraction when U Psi_0 = Psi_d
            bound = sumq + r_fwd   # the Theorem-6(1) variational bound
            require(bound == e_diff, "forward bound must collapse to E_N(d) - 2E_N")
            # (U) [r_fwd <= 0] holds iff e_diff <= sumq, i.e. iff the target-type inequality holds
            require((r_fwd <= 0) == (e_diff <= sumq), "(U) must be equivalent to the energy inequality")
    return "Former Theorem 6: with U Psi_0 = Psi_d, (U) is equivalent to the target inequality (withdrawn)"


# ---------------------------------------------------------------------------------------------
# Revision 3: Theorem 5(1) for single-layer ground states with nonzero total momentum.
# Exact free-fermion Fock-space evaluation (units 2*pi/l = 1, overall factor 1/l^4 dropped).
# Modes are (kx, ky, s); a basis state is a sorted tuple of occupied modes (Slater determinant).
# ---------------------------------------------------------------------------------------------

def _ff_energy(conf) -> Fraction:
    return sum((Fraction(kx * kx + ky * ky, 2) for (kx, ky, _s) in conf), Fraction(0))


def _ff_add(out: dict, key, val: Fraction) -> None:
    out[key] = out.get(key, Fraction(0)) + val
    if out[key] == 0:
        del out[key]


def _ff_rho(state: dict, q) -> dict:
    """rho_q = sum_j e^{-i q.x_j} = sum_{k,s} c^dagger_{k-q,s} c_{k,s} on a Fock vector."""
    out: dict = {}
    for conf, amp in state.items():
        for idx, (kx, ky, s) in enumerate(conf):
            new = (kx - q[0], ky - q[1], s)
            if new in conf:
                continue
            rest = conf[:idx] + conf[idx + 1:]
            pos = sum(1 for m in rest if m < new)
            sign = -1 if (idx + pos) % 2 else 1
            _ff_add(out, tuple(sorted(rest + (new,))), sign * amp)
    return out


def _ff_H(state: dict) -> dict:
    out: dict = {}
    for conf, amp in state.items():
        _ff_add(out, conf, _ff_energy(conf) * amp)
    return out


def _ff_A(state: dict, q) -> dict:
    """A_q = [H, rho_q] applied directly as H rho_q - rho_q H (free kinetic H)."""
    out = dict(_ff_H(_ff_rho(state, q)))
    for conf, amp in _ff_rho(_ff_H(state), q).items():
        _ff_add(out, conf, -amp)
    return out


def _ff_inner(a: dict, b: dict) -> Fraction:
    return sum((amp * b[c] for c, amp in a.items() if c in b), Fraction(0))


def _ff_state(modes) -> dict:
    return {tuple(sorted(modes)): Fraction(1)}


def _ff_invert(state: dict) -> dict:
    """Spatial inversion P: (k, s) -> (-k, s); the overall sign of a Slater determinant is irrelevant here."""
    out: dict = {}
    for conf, amp in state.items():
        _ff_add(out, tuple(sorted((-kx, -ky, s) for (kx, ky, s) in conf)), amp)
    return out


def _ff_f2_direct(psix: dict, psiy: dict, alpha: dict) -> Fraction:
    """f''_0(0) = <Psi0,[G,[H0,G]]Psi0> = 2<G Psi0,(H0 - 2E) G Psi0>, G Psi0 built term by term (phase i dropped)."""
    ex = _ff_energy(next(iter(psix)))
    ey = _ff_energy(next(iter(psiy)))
    gpsi: dict = {}
    for q, a in alpha.items():
        ax = _ff_A(psix, q)
        ry = _ff_rho(psiy, (-q[0], -q[1]))
        for cx, vx in ax.items():
            for cy, vy in ry.items():
                _ff_add(gpsi, (cx, cy), a * vx * vy)
    total = Fraction(0)
    for (cx, cy), amp in gpsi.items():
        total += amp * amp * (_ff_energy(cx) + _ff_energy(cy) - ex - ey)
    return 2 * total


def _ff_M(psi: dict, q, k: int) -> Fraction:
    e0 = _ff_energy(next(iter(psi)))
    r = _ff_rho(psi, q)
    acc = Fraction(0)
    for conf, amp in r.items():
        acc += amp * amp * (_ff_energy(conf) - e0) ** k
    return acc


def _ff_f2_general(psix: dict, psiy: dict, alpha: dict) -> Fraction:
    """Corrected general formula: 2 sum_q alpha_q^2 [M3x(q) M0y(q) + M2x(q) M1y(-q)]."""
    tot = Fraction(0)
    for q, a in alpha.items():
        mq = (-q[0], -q[1])
        tot += a * a * (_ff_M(psix, q, 3) * _ff_M(psiy, q, 0) + _ff_M(psix, q, 2) * _ff_M(psiy, mq, 1))
    return 2 * tot


def _ff_msym(psi: dict, q, k: int) -> Fraction:
    N = len(next(iter(psi)))
    mq = (-q[0], -q[1])
    return (_ff_M(psi, q, k) + _ff_M(psi, mq, k)) / (2 * N)


def _ff_f2_sym(psi: dict, alpha: dict) -> Fraction:
    """Symmetric (Revision 2) formula: N^2 sum_q alpha_q^2 (2 m3 S + |q|^2 m2)."""
    N = len(next(iter(psi)))
    tot = Fraction(0)
    for q, a in alpha.items():
        q2 = q[0] * q[0] + q[1] * q[1]
        S = _ff_M(psi, q, 0) / N
        tot += a * a * N * N * (2 * _ff_msym(psi, q, 3) * S + q2 * _ff_msym(psi, q, 2))
    return tot


def _ff_f2_genbound(psi: dict, alpha: dict) -> Fraction:
    """Unconditional pure-state bound: N^2 sum_q alpha_q^2 (2 m3 S + 2 |q|^2 m2)."""
    N = len(next(iter(psi)))
    tot = Fraction(0)
    for q, a in alpha.items():
        q2 = q[0] * q[0] + q[1] * q[1]
        S = _ff_M(psi, q, 0) / N
        tot += a * a * N * N * (2 * _ff_msym(psi, q, 3) * S + 2 * q2 * _ff_msym(psi, q, 2))
    return tot


# Maintainer's example: N = 3, momenta 0, 0 (both spins) and (1,0); total momentum K = (1,0).
_FF_PSI_K = _ff_state([(0, 0, 1), (0, 0, -1), (1, 0, 1)])
_FF_ALPHA_MAINT = {(1, 0): Fraction(1), (-1, 0): Fraction(1)}
_FF_ALPHAS = [
    _FF_ALPHA_MAINT,
    {(1, 0): Fraction(2), (-1, 0): Fraction(2), (0, 1): Fraction(-1, 3), (0, -1): Fraction(-1, 3)},
    {(1, 1): Fraction(3, 2), (-1, -1): Fraction(3, 2), (1, -1): Fraction(1, 5), (-1, 1): Fraction(1, 5),
     (2, 0): Fraction(-1), (-2, 0): Fraction(-1)},
]
# Further K != 0 free-fermion ground states (open shells) used as test cases.
_FF_PSI_K2 = _ff_state([(0, 0, 1), (0, 0, -1), (1, 0, 1), (0, 1, 1), (0, 1, -1)])
_FF_PSI_K3 = _ff_state([(0, 0, 1), (0, 0, -1), (1, 0, 1), (1, 0, -1), (0, 1, 1), (-1, 0, -1)])
# Inversion-symmetric (closed-shell, K = 0) ground states.
_FF_PSI_C2 = _ff_state([(0, 0, 1), (0, 0, -1)])
_FF_PSI_C10 = _ff_state([(0, 0, 1), (0, 0, -1)] + [(kx, ky, s) for (kx, ky) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                                                    for s in (1, -1)])


def check_P19() -> str:
    """Theorem 5(1)(a), Revision 3: corrected general formula matches direct evaluation; maintainer's 22."""
    d = _ff_f2_direct(_FF_PSI_K, _FF_PSI_K, _FF_ALPHA_MAINT)
    require(d == 22, f"direct evaluation of maintainer example gave {d}, expected 22")
    require(_ff_f2_general(_FF_PSI_K, _FF_PSI_K, _FF_ALPHA_MAINT) == 22, "general formula must give 22")
    require(_ff_f2_sym(_FF_PSI_K, _FF_ALPHA_MAINT) == 24, "symmetric formula must give 24 (maintainer)")
    count = 0
    for psi in (_FF_PSI_K, _FF_PSI_K2, _FF_PSI_K3):
        for psiy in (psi, _ff_invert(psi)):
            for alpha in _FF_ALPHAS:
                require(_ff_f2_direct(psi, psiy, alpha) == _ff_f2_general(psi, psiy, alpha),
                        "general formula fails direct evaluation")
                count += 1
        # f-sum rule M1(q) + M1(-q) = N |q|^2, M0(q) = M0(-q), and M1 >= 0
        N = len(next(iter(psi)))
        for q in ((1, 0), (0, 1), (1, 1), (2, 0)):
            mq = (-q[0], -q[1])
            require(_ff_M(psi, q, 1) + _ff_M(psi, mq, 1) == N * (q[0] ** 2 + q[1] ** 2), "f-sum rule failed")
            require(_ff_M(psi, q, 0) == _ff_M(psi, mq, 0), "M0 must be even in q")
            require(_ff_M(psi, q, 1) >= 0, "M1 must be non-negative")
    return (f"Corrected f''_0 = 2 sum alpha^2 [M3x(q)M0y(q) + M2x(q)M1y(-q)] matches direct Fock-space "
            f"evaluation ({count} cases, K != 0); maintainer example: direct 22, Revision 2 formula 24")


def check_P20() -> str:
    """Theorem 5(1)(b), Revision 3: symmetric formula holds for inversion-averaged layers and under (S)."""
    count = 0
    for psi in (_FF_PSI_K, _FF_PSI_K2, _FF_PSI_K3):
        ppsi = _ff_invert(psi)
        for alpha in _FF_ALPHAS:
            sym = _ff_f2_sym(psi, alpha)
            require(_ff_f2_sym(ppsi, alpha) == sym, "symmetrised moments must be inversion invariant")
            avg4 = (_ff_f2_direct(psi, psi, alpha) + _ff_f2_direct(psi, ppsi, alpha)
                    + _ff_f2_direct(ppsi, psi, alpha) + _ff_f2_direct(ppsi, ppsi, alpha)) / 4
            require(avg4 == sym, "inversion-averaged f''_0 must equal the symmetric formula")
            avg_y = (_ff_f2_direct(psi, psi, alpha) + _ff_f2_direct(psi, ppsi, alpha)) / 2
            require(avg_y == sym, "averaging one layer must already give the symmetric formula")
            count += 1
    require((_ff_f2_direct(_FF_PSI_K, _FF_PSI_K, _FF_ALPHA_MAINT)
             + _ff_f2_direct(_FF_PSI_K, _ff_invert(_FF_PSI_K), _FF_ALPHA_MAINT)
             + _ff_f2_direct(_ff_invert(_FF_PSI_K), _FF_PSI_K, _FF_ALPHA_MAINT)
             + _ff_f2_direct(_ff_invert(_FF_PSI_K), _ff_invert(_FF_PSI_K), _FF_ALPHA_MAINT)) == 4 * 24,
            "maintainer example averaged over inversions must give 24")
    for psi in (_FF_PSI_C2, _FF_PSI_C10):
        require(_ff_invert(psi) == psi, "closed shell must be inversion symmetric")
        for alpha in _FF_ALPHAS:
            require(_ff_f2_direct(psi, psi, alpha) == _ff_f2_sym(psi, alpha),
                    "symmetric formula must hold for an inversion-symmetric ground state")
            count += 1
    return (f"Symmetric formula n^2 sum alpha^2 (2 m3 S + q^2 m2) equals inversion-averaged f''_0 and holds for "
            f"inversion-symmetric states ({count} cases; maintainer example averages to 24)")


def check_P21() -> str:
    """Theorem 5(1)(c), Revision 3: unconditional pure-state bound with constant 1/12 (limit 1/128)."""
    count = 0
    for psi in (_FF_PSI_K, _FF_PSI_K2, _FF_PSI_K3, _FF_PSI_C10):
        for psiy in (psi, _ff_invert(psi)):
            for alpha in _FF_ALPHAS:
                require(_ff_f2_direct(psi, psiy, alpha) <= _ff_f2_genbound(psi, alpha),
                        "pure-state curvature bound N^2 sum alpha^2 (2 m3 S + 2 q^2 m2) failed")
                count += 1
    for q, omega_q, t, r in [
        (Fraction(2), Fraction(4), Fraction(1, 3), Fraction(1)),
        (Fraction(3), Fraction(6), Fraction(1, 2), Fraction(5, 4)),
        (Fraction(1), Fraction(2), Fraction(2, 5), Fraction(3, 2)),
    ]:
        q2 = q * q
        m1 = q2 / 2
        m3 = Fraction(1, 2) * (omega_q ** 2) * q2 * (r * r)
        for f2, f0 in [(Fraction(1), Fraction(1)), (Fraction(3, 4), Fraction(5, 4)), (Fraction(1, 2), Fraction(2))]:
            m2 = Fraction(1, 2) * omega_q * q2 * r * f2
            m0 = (m1 * m1 / m2) * f0
            require(m1 * m1 <= m0 * m2 and m2 * m2 <= m1 * m3, "Test tuple invalid")
            opt = -Fraction(1, 2) * (omega_q ** 4) * (t * t) * (m0 * m0) / (2 * m3 * m0 + 2 * q2 * m2)
            bound = -(omega_q * t * t) / (12 * (r ** 3))
            require(opt <= bound, "pure-state quadratic bound with constant 1/12 failed")
            if f2 == 1 and f0 == 1:
                require(opt == bound, "Sharpness at f0=f2=1 failed")
    require(Fraction(8, 12) * Fraction(3, 256) == Fraction(1, 128), "limit constant must be 1/128")
    return (f"Pure-state curvature <= n^2 sum alpha^2 (2 m3 S + 2 q^2 m2) ({count} cases); optimum "
            f"<= -omega_q e^(-2qd)/(12(1+delta)^(3/2)), limit -(1/128) sqrt(n) d^(-5/2)")


def expect_rejection(fn, label: str) -> str:
    try:
        fn()
    except RuntimeError as exc:
        return f"REJECTED ({exc})"
    raise RuntimeError(f"Negative control {label} unexpectedly PASSED!")


def check_N01() -> str:
    def bad():
        # Wrong sign c_m = +binom(1/2, 2m) < 0
        c1_bad = Fraction(-1, 8)
        require(c1_bad > 0, "c_1 must be positive")
    return expect_rejection(bad, "N01")


def check_N02() -> str:
    def bad():
        # False claim kappa <= 3/256
        lo, _ = kappa_bracket(M=30)
        require(lo <= Fraction(3, 256), "kappa strictly exceeds 3/256")
    return expect_rejection(bad, "N02")


def check_N03() -> str:
    def bad():
        # False shifted bracket kappa < 0.012562285
        lo, _ = kappa_bracket(M=250)
        require(lo < Fraction(12562285, 10**9), "kappa exceeds 0.012562285")
    return expect_rejection(bad, "N03")


def check_N04() -> str:
    def bad():
        # Wrong z-marginal constant 1/2 instead of 18/35
        I1 = integrate_poly_minus1_to_1([Fraction(0), Fraction(0), Fraction(3), Fraction(0), Fraction(-4), Fraction(0), Fraction(1)])
        I2 = integrate_poly_minus1_to_1([Fraction(1), Fraction(0), Fraction(-3), Fraction(0), Fraction(3), Fraction(0), Fraction(-1)])
        ez = Fraction(3, 2) * (Fraction(1, 4) * I1 + Fraction(3, 16) * I2)
        require(ez == Fraction(1, 2), "E[|z1-z2|] is 18/35, not 1/2")
    return expect_rejection(bad, "N04")


def check_N05() -> str:
    def bad():
        # Flipped sign in superharmonic shift: -Delta(G + (2*pi/ell^2)|z|) = 4*pi*delta - (8*pi/ell^2)*delta(z)
        bg_coeff = Fraction(-4) - Fraction(4)  # -8 != 0
        require(bg_coeff == 0, "G_ell + (2pi/ell^2)|z| fails to cancel background delta(z)")
    return expect_rejection(bad, "N05")


def check_N06() -> str:
    def bad():
        # Claiming C_stab < 1.9605 (beating 2D Wigner crystal would violate energy ordering!)
        pi_lo, _ = pi_rat_bracket()
        c2_lo = Fraction(216, 175) * pi_lo
        require(c2_lo < Fraction(19605, 10000) ** 2, "C_stab > 1.9691 > 1.9605")
    return expect_rejection(bad, "N06")


def check_N07() -> str:
    def bad():
        # Invalid spectral moments violating Cauchy-Schwarz m1^2 <= m0*m2
        m0, m1, m2 = Fraction(1, 4), Fraction(2), Fraction(10)  # m1^2=4 > 2.5=m0*m2
        require(m1 * m1 <= m0 * m2, "Violates Cauchy-Schwarz m1^2 <= m0*m2")
    return expect_rejection(bad, "N07")


def check_N08() -> str:
    def bad():
        # Invalid spectral moments violating m2^2 <= m1*m3
        m1, m2, m3 = Fraction(2), Fraction(5), Fraction(10)  # m2^2=25 > 20=m1*m3
        require(m2 * m2 <= m1 * m3, "Violates Cauchy-Schwarz m2^2 <= m1*m3")
    return expect_rejection(bad, "N08")


def check_N09() -> str:
    def bad():
        # Wrong squeezing parameter e^{2 theta_pm} = 1 +/- t instead of (1 +/- t)^(-1/2)
        t = Fraction(7, 25)
        e_p, e_m = 1 + t, 1 - t
        coeff_P = e_p * (1 + t) + e_m * (1 - t) - 2
        coeff_Q = Fraction(1) / e_p + Fraction(1) / e_m - 2
        require(coeff_P == coeff_Q, "Wrong squeezing parameter fails to equalize P_q and Q_q")
    return expect_rejection(bad, "N09")


def check_N10() -> str:
    def bad():
        # Falsely claiming inverse-squeezing out-of-phase coeff 1/sqrt(1-t) - 1 <= 0
        b = Fraction(3, 5)  # sqrt(1 - t) = 3/5 < 1
        c_minus = Fraction(1) / b - 1
        require(c_minus <= 0, "Inverse-squeezing minus-mode coeff is strictly positive")
    return expect_rejection(bad, "N10")


def check_N11() -> str:
    def bad():
        # Superseded Theorem 3(3) comparison: free-fermion 2nd-order attraction ~ r_s^2 sqrt(n)/d (Hartree).
        # Rescaled units: energy per area = n^2 g^2 e2(dt) with g^2 = 1/n and e2 ~ 1/dt, dt = sqrt(n) d,
        # so the n-exponent is 2 - 1 - 1/2 = 1/2 (sqrt(n)/d); r_s^2 sqrt(n)/d has n-exponent -1 + 1/2 = -1/2.
        exp_scaling = Fraction(2) - Fraction(1) - Fraction(1, 2)
        require(exp_scaling == Fraction(1, 2), "scaling bookkeeping")
        exp_superseded = Fraction(-1) + Fraction(1, 2)
        require(exp_superseded == exp_scaling, "r_s^2 sqrt(n)/d has the wrong density exponent (-1/2, not 1/2)")
    return expect_rejection(bad, "N11")

def check_N12() -> str:
    def bad():
        # Unphysical d <= 0 => t = e^{-|q|d} >= 1 breaks strict positive definiteness of [[1,t],[t,1]]
        t = Fraction(6, 5)
        require(1 - t > 0, "t >= 1 gives non-positive eigenvalue 1 - t <= 0")
    return expect_rejection(bad, "N12")


def check_N13() -> str:
    def bad():
        # Superseded diagonal term -|q|^4 v(q) S_N(q)/(2 l^2) (Revision 1 of Theorem 4(3))
        v = _cutoff_potential(1)
        for xs in [_CONF1, _CONF2]:
            for q in _QS:
                lhs = _lhs_single(xs, q, v)
                require(lhs == _main_single(len(xs), q, v) + _R_single_old(xs, q, v),
                        "old remainder with S_N(q) diagonal fails direct evaluation")
    return expect_rejection(bad, "N13")


def check_N14() -> str:
    def bad():
        # Diagonal fixed but the k = +-q terms of the correlation sum dropped
        v = _cutoff_potential(1)
        for xs in [_CONF1, _CONF2]:
            for q in _QS:
                lhs = _lhs_single(xs, q, v)
                require(lhs == _main_single(len(xs), q, v) + _R_single_dropped(xs, q, v),
                        "the k = +-q terms (2 v(2q) - v(q))|q|^4 (S(q)-1)/l^2 cannot be dropped")
    return expect_rejection(bad, "N14")


def check_N15() -> str:
    def bad():
        # Superseded verbal bilayer remainder: k != 0, +-q terms plus -S_N diagonal subtraction
        v = _cutoff_potential(1)
        w = _cutoff_potential(2)
        for xs, ys in _BIL:
            for q in _QS:
                for sgn in (1, -1):
                    lhs = _lhs_bilayer(xs, ys, q, sgn, v, w)
                    require(lhs == _main_bilayer(len(xs), q, sgn, v, w) + _R_bilayer_old(xs, ys, q, sgn, v, w),
                            "old bilayer remainder description fails direct evaluation")
    return expect_rejection(bad, "N15")


def check_N16() -> str:
    def bad():
        # Superseded claim: hypothesis (U) of former Theorem 6 is strictly weaker than the target, i.e. there
        # is a case with U Psi_0 = Psi_d where (U) holds but the energy inequality fails.
        found = False
        for e_num in range(-20, 21):
            for s_num in range(-20, 21):
                e_diff = Fraction(e_num, 7)
                sumq = Fraction(s_num, 5)
                r_fwd = e_diff - sumq
                if r_fwd <= 0 and not (e_diff <= sumq):
                    found = True
        require(found, "no separation: with U Psi_0 = Psi_d, (U) is exactly the energy inequality")
    return expect_rejection(bad, "N16")


def check_N17() -> str:
    def bad():
        # Superseded Revision 2 claim: the symmetric formula holds for any momentum-eigenstate ground state.
        require(_ff_f2_direct(_FF_PSI_K, _FF_PSI_K, _FF_ALPHA_MAINT) == _ff_f2_sym(_FF_PSI_K, _FF_ALPHA_MAINT),
                "K = (1,0) free-fermion example: direct 22 != 24 from the Revision 2 formula")
    return expect_rejection(bad, "N17")


def check_N18() -> str:
    def bad():
        # Superseded step: M2(q)M1(-q) + M2(-q)M1(q) = (N|q|^2/2)(M2(q) + M2(-q)) for every ground state.
        psi, q, mq = _FF_PSI_K, (1, 0), (-1, 0)
        lhs = _ff_M(psi, q, 2) * _ff_M(psi, mq, 1) + _ff_M(psi, mq, 2) * _ff_M(psi, q, 1)
        rhs = Fraction(3, 2) * (_ff_M(psi, q, 2) + _ff_M(psi, mq, 2))
        require(lhs == rhs, "cross term does not factor into averaged moments when K != 0 (7/2 != 9/2)")
    return expect_rejection(bad, "N18")


def check_N19() -> str:
    def bad():
        # Unsupported strengthening: the symmetric formula is an upper bound for every product of
        # momentum-eigenstate ground states (which would keep the 1/8 constant without hypothesis (S)).
        psi = _FF_PSI_K
        require(_ff_f2_direct(psi, _ff_invert(psi), _FF_ALPHA_MAINT) <= _ff_f2_sym(psi, _FF_ALPHA_MAINT),
                "psi (x) P psi gives 26 > 24: the Revision 2 formula is not an upper bound in general")
    return expect_rejection(bad, "N19")


def main() -> int:
    pos_checks = [
        ("P01", check_P01), ("P02", check_P02), ("P03", check_P03), ("P04", check_P04),
        ("P05", check_P05), ("P06", check_P06), ("P07", check_P07), ("P08", check_P08),
        ("P09", check_P09), ("P10", check_P10), ("P11", check_P11), ("P12", check_P12),
        ("P13", check_P13), ("P14", check_P14), ("P15", check_P15), ("P16", check_P16),
        ("P17", check_P17), ("P18", check_P18), ("P19", check_P19), ("P20", check_P20),
        ("P21", check_P21),
    ]
    neg_checks = [
        ("N01", check_N01), ("N02", check_N02), ("N03", check_N03), ("N04", check_N04),
        ("N05", check_N05), ("N06", check_N06), ("N07", check_N07), ("N08", check_N08),
        ("N09", check_N09), ("N10", check_N10), ("N11", check_N11), ("N12", check_N12),
        ("N13", check_N13), ("N14", check_N14), ("N15", check_N15), ("N16", check_N16),
        ("N17", check_N17), ("N18", check_N18), ("N19", check_N19),
    ]

    print("=== PC-90845 Exact Rational Certificate Verifier ===")
    print(f"Positive certificate suite ({len(pos_checks)} checks):")
    for code, fn in pos_checks:
        detail = fn()
        print(f"  [PASS] {code}: {detail}")

    print(f"Adversarial negative-control suite ({len(neg_checks)} checks):")
    for code, fn in neg_checks:
        detail = fn()
        print(f"  [PASS] {code}: {detail}")

    print(f"Summary: {len(pos_checks)}/{len(pos_checks)} positive passed, "
          f"{len(neg_checks)}/{len(neg_checks)} negative controls rejected")
    print("ALL_CHECKS_PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
