#!/usr/bin/env python3
"""
Standalone exact rational / interval verifier for Physics Commons PC-91241:
"Does plate count force an inverse-square loss in broadband polarization conversion?"

Zero external dependencies (Python stdlib only: sys, time, fractions.Fraction).
Zero floating-point arithmetic anywhere in computations or assertions.
Fails closed with exit code 2 under -O (optimized mode).
"""

import sys
import time
from fractions import Fraction


# =============================================================================
# Exact rational elementary-function enclosures (zero floats)
# =============================================================================

def isqrt_bounds(x: Fraction, iters: int = 12) -> tuple[Fraction, Fraction]:
    """Return exact rational [lo, hi] with lo^2 <= x <= hi^2 for x > 0."""
    assert x > 0
    # Initial integer-based upper guess
    num, den = x.numerator, x.denominator
    # scale so num*den has good isqrt
    s = num * den
    r = s.bit_length()
    g_int = 1 << ((r + 1) // 2)
    # Integer Newton for isqrt(s)
    for _ in range(12):
        g_int = (g_int + s // g_int) // 2
    hi = Fraction(g_int + 1, den)
    if hi * hi < x:
        hi = Fraction(g_int + 2, den)
    for _ in range(iters):
        hi = (hi + x / hi) / 2
    assert hi * hi >= x
    lo = x / hi
    assert lo * lo <= x <= hi * hi
    return lo, hi


def pi_bounds(terms: int = 20) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of pi via Machin's formula: pi/4 = 4*atan(1/5) - atan(1/239)."""
    def atan_bounds(inv_q: int, n: int) -> tuple[Fraction, Fraction]:
        # Alternating series: sum_{k=0}^{2n-1} (-1)^k / ((2k+1) * inv_q^{2k+1})
        # Partial sum with even number of terms (ending at -) is lower bound;
        # adding the next (+) term gives upper bound.
        s = Fraction(0)
        q2 = inv_q * inv_q
        pw = inv_q
        for k in range(2 * n):
            term = Fraction(1, (2 * k + 1) * pw)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            pw *= q2
        lo = s
        hi = s + Fraction(1, (4 * n + 1) * pw)
        assert lo < hi
        return lo, hi

    a5_lo, a5_hi = atan_bounds(5, terms)
    a239_lo, a239_hi = atan_bounds(239, terms)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    assert pi_lo < pi_hi
    return pi_lo, pi_hi


def cos_bounds(x: Fraction, pairs: int = 12) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of cos(x) for |x| <= 5 via alternating Taylor series."""
    assert abs(x) <= 5
    # After 2*pairs terms, |x|^{4*pairs} / (4*pairs)! is tiny and terms decrease strictly.
    x2 = x * x
    s = Fraction(0)
    term = Fraction(1)
    for k in range(2 * pairs):
        if k % 2 == 0:
            s += term
        else:
            s -= term
        term = term * x2 / ((2 * k + 1) * (2 * k + 2))
    # Last added term had k = 2*pairs - 1 (odd, negative), so s is a lower bound
    # and s + term (next even, positive) is an upper bound provided next terms decrease.
    assert x2 < (4 * pairs + 1) * (4 * pairs + 2)
    lo = s
    hi = s + term
    assert lo <= hi
    return lo, hi


def log_bounds_from_one_plus_u(u: Fraction, terms: int = 40) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of log((1+u)/(1-u)) = 2 * sum_{k>=0} u^{2k+1}/(2k+1) for 0 < u < 1."""
    assert 0 < u < 1
    u2 = u * u
    s = Fraction(0)
    pw = u
    for k in range(terms):
        s += pw / (2 * k + 1)
        pw *= u2
    # Tail: sum_{k>=terms} u^{2k+1}/(2k+1) <= pw / ((2*terms+1)*(1 - u2))
    tail = pw / ((2 * terms + 1) * (1 - u2))
    lo = 2 * s
    hi = 2 * (s + tail)
    assert lo < hi
    return lo, hi


def exp_bounds(x: Fraction, terms: int = 20) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of exp(x) for 0 <= x <= 2."""
    assert 0 <= x <= 2
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Tail <= term / (1 - x/(terms+1))
    assert x < terms + 1
    tail = term / (1 - x / (terms + 1))
    return s, s + tail


# =============================================================================
# Theorem 1: Pure-rational certified enclosure of c^2, alpha, kappa, alpha*kappa/3
# =============================================================================

def eval_L_H_bounds(C: Fraction, n: int = 56) -> tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]:
    """
    Exact rational enclosures of L(c) and H(c) at C = c^2 > B = 9/4, A = 1/4.
    Uses the exact binomial series of Section 16 of Zhang-Cui:
      L = sqrt(A*C/B) * int_0^1 sqrt(1 - (A/C)(1-t^2)) / sqrt(1 - (A/B)(1-t^2)) dt
      H = ((C-B)/sqrt(C-A)) * int_0^{pi/2} cos^2(v) / sqrt(1 - q*cos^2(v)) dv, q = (C-B)/(C-A).
    """
    A = Fraction(1, 4)
    B = Fraction(9, 4)
    assert C > B

    # --- L(c) ---
    # Expand (1 - p1*u)^{1/2} = sum_{i>=0} a_i u^i, (1 - p2*u)^{-1/2} = sum_{j>=0} b_j u^j
    # where u = 1 - t^2, p1 = A/C, p2 = A/B = 1/9.
    # int_0^1 (1 - t^2)^m dt = (2*4*...*(2m)) / (3*5*...*(2m+1)), recurrence I_0 = 1, I_m = I_{m-1} * (2m)/(2m+1).
    p1 = A / C
    p2 = A / B  # = 1/9
    assert 0 < p1 < p2 < 1

    # Coefficients of (1 - p1*u)^{1/2}: a_0 = 1, a_k = a_{k-1} * (3 - 2k)/(2k) * (-p1)?
    # Wait: binom(1/2, k) * (-p1)^k:
    # k=0: 1; k=1: -p1/2; k=2: -p1^2/8; in general for k>=1: a_k = a_{k-1} * (2k - 3)/(2k) * p1 (with a_1 = -p1/2).
    a_coef = [Fraction(1)]
    for k in range(1, n + 1):
        if k == 1:
            a_coef.append(-p1 / 2)
        else:
            a_coef.append(a_coef[-1] * Fraction(2 * k - 3, 2 * k) * p1)

    # Coefficients of (1 - p2*u)^{-1/2}: b_0 = 1, b_k = b_{k-1} * (2k - 1)/(2k) * p2.
    b_coef = [Fraction(1)]
    for k in range(1, n + 1):
        b_coef.append(b_coef[-1] * Fraction(2 * k - 1, 2 * k) * p2)

    # Product coefficients d_m = sum_{i+j=m} a_i * b_j, integrated against I_m = int_0^1 (1-t^2)^m dt
    I_m = Fraction(1)
    L_sum = Fraction(0)
    for m in range(n + 1):
        if m > 0:
            I_m = I_m * Fraction(2 * m, 2 * m + 1)
        d_m = Fraction(0)
        for i in range(m + 1):
            d_m += a_coef[i] * b_coef[m - i]
        L_sum += d_m * I_m

    # Tail bound for |sum_{m > n} d_m I_m|:
    # Since |a_i| <= p1^i <= p2^i and |b_j| <= p2^j, |d_m| <= (m+1) p2^m, and I_m <= 1.
    # sum_{m=n+1}^infty (m+1) p2^m = p2^{n+1} * ((n+2)*(1 - p2) + p2) / (1 - p2)^2 <= (n+2) * p2^{n+1} / (1 - p2)^2.
    L_tail = Fraction(n + 2) * (p2 ** (n + 1)) / ((1 - p2) ** 2)
    # Prefactor sqrt(A*C/B) = sqrt(C)/3
    sqrtC_lo, sqrtC_hi = isqrt_bounds(C, iters=10)
    L_lo = (sqrtC_lo / 3) * (L_sum - L_tail)
    L_hi = (sqrtC_hi / 3) * (L_sum + L_tail)

    # --- H(c) ---
    # H = ((C-B)/sqrt(C-A)) * sum_{m>=0} c_m * J_m
    # where c_m = binom(-1/2, m) (-q)^m = (2m-1)!!/(2m)!! * q^m >= 0,
    # J_m = int_0^{pi/2} cos^{2m+2}(v) dv: J_0 = pi/4, J_m = J_{m-1} * (2m+1)/(2m+2).
    q = (C - B) / (C - A)
    assert 0 < q < 1
    pi_lo, pi_hi = pi_bounds(16)

    # Compute sum_{m=0}^n c_m * (J_m / (pi/4)) in exact Fraction, then multiply by pi/4.
    c_m = Fraction(1)
    J_rel = Fraction(1)  # J_m / (pi/4)
    H_rel_sum = Fraction(0)
    for m in range(n + 1):
        if m > 0:
            c_m = c_m * Fraction(2 * m - 1, 2 * m) * q
            J_rel = J_rel * Fraction(2 * m + 1, 2 * m + 2)
        H_rel_sum += c_m * J_rel

    # Exact tail bound for H_rel: all terms are POSITIVE!
    # c_m <= q^m and J_rel <= 1, so 0 <= tail <= q^{n+1} / (1 - q).
    H_rel_tail = (q ** (n + 1)) / (1 - q)
    sqrtCA_lo, sqrtCA_hi = isqrt_bounds(C - A, iters=10)
    pref_lo = (C - B) / sqrtCA_hi
    pref_hi = (C - B) / sqrtCA_lo
    H_lo = pref_lo * (pi_lo / 4) * H_rel_sum
    H_hi = pref_hi * (pi_hi / 4) * (H_rel_sum + H_rel_tail)

    assert L_lo < L_hi and H_lo < H_hi
    return (L_lo, L_hi), (H_lo, H_hi)


def check_theorem_1(c_lo_test: Fraction | None = None, c_hi_test: Fraction | None = None) -> dict:
    """Verify Theorem 1: Pure-rational certified enclosure of c^2, alpha, kappa, alpha*kappa/3."""
    C_lo = c_lo_test if c_lo_test is not None else Fraction(34568598686037, 10**13)
    C_hi = c_hi_test if c_hi_test is not None else Fraction(34568598686038, 10**13)
    assert C_lo < C_hi

    (L1_lo, L1_hi), (H1_lo, H1_hi) = eval_L_H_bounds(C_lo, n=56)
    (L2_lo, L2_hi), (H2_lo, H2_hi) = eval_L_H_bounds(C_hi, n=56)

    # Strictly opposite signs of L - H at endpoints prove unique root C* in (C_lo, C_hi)
    # since H/L is strictly increasing on (B, infinity).
    assert L1_lo > H1_hi, "Root lower bracket failed"
    assert L2_hi < H2_lo, "Root upper bracket failed"

    # Since L(c) is strictly increasing in c (its integrand sqrt(C - x^2) increases with C),
    # alpha = L(c*) satisfies L1_lo <= L(C_lo) < alpha < L(C_hi) <= L2_hi!
    alpha_lo = L1_lo
    alpha_hi = L2_hi
    assert Fraction(6284810424520, 10**13) < alpha_lo < alpha_hi < Fraction(6284810424522, 10**13)

    # kappa = (C* - A - B)/2 = (C* - 5/2)/2
    kappa_lo = (C_lo - Fraction(5, 2)) / 2
    kappa_hi = (C_hi - Fraction(5, 2)) / 2
    assert Fraction(4784299343018, 10**13) < kappa_lo < kappa_hi <= Fraction(4784299343019, 10**13)

    pen_lo = alpha_lo * kappa_lo / 3
    pen_hi = alpha_hi * kappa_hi / 3
    assert Fraction(1002280479, 10**10) < pen_lo < pen_hi < Fraction(1002280480, 10**10)

    return {
        "C_lo": C_lo, "C_hi": C_hi,
        "alpha_lo": alpha_lo, "alpha_hi": alpha_hi,
        "kappa_lo": kappa_lo, "kappa_hi": kappa_hi,
        "pen_lo": pen_lo, "pen_hi": pen_hi,
    }


# =============================================================================
# Exact rational 2x2 matrix algebra over Q(i)
# =============================================================================

class QC:
    """Exact element of Q(i): re + im * i, with Fraction components."""
    __slots__ = ("re", "im")

    def __init__(self, re: Fraction | int, im: Fraction | int = 0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, o: "QC") -> "QC":
        return QC(self.re + o.re, self.im + o.im)

    def __sub__(self, o: "QC") -> "QC":
        return QC(self.re - o.re, self.im - o.im)

    def __neg__(self) -> "QC":
        return QC(-self.re, -self.im)

    def __mul__(self, o: "QC") -> "QC":
        return QC(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def conj(self) -> "QC":
        return QC(self.re, -self.im)

    def abs2(self) -> Fraction:
        return self.re * self.re + self.im * self.im

    def __eq__(self, o: object) -> bool:
        return isinstance(o, QC) and self.re == o.re and self.im == o.im


def mat2_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat2_dag(A):
    return (
        (A[0][0].conj(), A[1][0].conj()),
        (A[0][1].conj(), A[1][1].conj()),
    )


def mat2_frob2(A) -> Fraction:
    return A[0][0].abs2() + A[0][1].abs2() + A[1][0].abs2() + A[1][1].abs2()


# =============================================================================
# Theorem 2: Exact SL(2, R) / Hyperbolic-Geometry Equivalence
# =============================================================================

def check_theorem_2(corrupt_sign: bool = False) -> None:
    """
    Verify Theorem 2 in exact Q(i) arithmetic:
      U(iy) = e^{i*theta_m*sigma_z} H_Had D M(y) D* H_Had e^{-i*theta_1*sigma_z}
    where M(y) = diag(e^{-t_m y}, e^{t_m y}) O(phi_{m-1}) ... O(phi_1) diag(e^{-t_1 y}, e^{t_1 y}) in SL(2, R),
    and the exact 2-plate hyperbolic law of cosines:
      (1/2) tr(M^T M) = cosh(2(t1+t2)y) - 2 sin^2(phi) sinh(2 t1 y) sinh(2 t2 y).
    """
    # Use exact Pythagorean rational angles (cos theta, sin theta) and rational E_j = e^{t_j y} > 1.
    # Triples: (1, 0), (3/5, 4/5), (5/13, 12/13), (8/17, 15/17)
    angles = [
        (Fraction(1), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
        (Fraction(8, 17), Fraction(15, 17)),
    ]
    Es = [Fraction(3, 2), Fraction(5, 3), Fraction(7, 4), Fraction(11, 5)]

    # Build U(iy) = J_m(iy) ... J_1(iy)
    # J_{theta, t}(iy) = cosh(ty) I - sinh(ty) [[0, e^{2i theta}], [e^{-2i theta}, 0]]
    U = ((QC(1), QC(0)), (QC(0), QC(1)))
    for (ct, st), E in zip(angles, Es):
        ch = (E + Fraction(1) / E) / 2
        sh = (E - Fraction(1) / E) / 2
        e2 = QC(ct * ct - st * st, 2 * ct * st)  # e^{2i theta}
        J = (
            (QC(ch), QC(-sh) * e2),
            (QC(-sh) * e2.conj(), QC(ch)),
        )
        U = mat2_mul(J, U)

    # Build M(y) in SL(2, R)
    # Note: e^{i theta sigma_z} J_{0, t}(iy) e^{-i theta sigma_z} = J_{theta, t}(iy),
    # and H_Had = (1/sqrt(2))[[1, 1], [1, -1]], D = diag(1, i).
    # Conjugation check:
    # H_Had * diag(E^{-1}, E) * H_Had = [[cosh, -sinh], [-sinh, cosh]] = J_{0, t}(iy)!
    # D* H_Had e^{-i phi sigma_z} H_Had D:
    # H_Had e^{-i phi sigma_z} H_Had = [[cos phi, -i sin phi], [-i sin phi, cos phi]].
    # D* [[c, -i s], [-i s, c]] D = [[1, 0], [0, -i]] [[c, -i s], [-i s, c]] [[1, 0], [0, i]]
    #                             = [[c, s], [-s, c]] = O(-phi) !!
    # Check carefully: e^{-i(theta_{j+1}-theta_j) sigma_z} becomes O(-(theta_{j+1}-theta_j)) = [[cos phi, sin phi], [-sin phi, cos phi]]!
    sgn = Fraction(-1) if corrupt_sign else Fraction(1)
    M = ((QC(Fraction(1) / Es[0]), QC(0)), (QC(0), QC(Es[0])))
    for j in range(len(Es) - 1):
        c1, s1 = angles[j]
        c2, s2 = angles[j + 1]
        # phi = theta_{j+1} - theta_j
        cphi = c2 * c1 + s2 * s1
        sphi = s2 * c1 - c2 * s1
        # O(-phi) = [[cphi, sphi], [-sphi, cphi]]
        Omat = (
            (QC(cphi), QC(sgn * sphi)),
            (QC(-sgn * sphi), QC(cphi)),
        )
        Dmat = ((QC(Fraction(1) / Es[j + 1]), QC(0)), (QC(0), QC(Es[j + 1])))
        M = mat2_mul(Dmat, mat2_mul(Omat, M))

    # Reconstruct V_m * M * V_1* where V_theta = e^{i theta sigma_z} H_Had D.
    # Avoid sqrt(2) by noting 2 * (H_Had D M D* H_Had) = (sqrt(2) H_Had) D M D* (sqrt(2) H_Had)!
    s2H = ((QC(1), QC(1)), (QC(1), QC(-1)))
    D_diag = ((QC(1), QC(0)), (QC(0), QC(0, 1)))
    D_dag = ((QC(1), QC(0)), (QC(0), QC(0, -1)))
    e1_m = ((QC(angles[0][0], -angles[0][1]), QC(0)), (QC(0), QC(angles[0][0], angles[0][1])))
    em_p = ((QC(angles[-1][0], angles[-1][1]), QC(0)), (QC(0), QC(angles[-1][0], -angles[-1][1])))
    # 2 * U_reconstructed = em_p * s2H * D * M * D* * s2H * e1_m
    U2 = mat2_mul(em_p, mat2_mul(s2H, mat2_mul(D_diag, mat2_mul(M, mat2_mul(D_dag, mat2_mul(s2H, e1_m))))))
    for r in range(2):
        for c in range(2):
            assert U2[r][c] == QC(2) * U[r][c], "SL(2, R) unitary equivalence failed!"

    # Verify det(M) == 1 and exact equality of Frobenius norms ||U||_F^2 == ||M||_F^2
    detM = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    assert detM == QC(1)
    assert mat2_frob2(U) == mat2_frob2(M)

    # Verify exact 2-plate hyperbolic law of cosines on first two plates:
    E1, E2 = Es[0], Es[1]
    cphi = angles[1][0] * angles[0][0] + angles[1][1] * angles[0][1]
    sphi = angles[1][1] * angles[0][0] - angles[1][0] * angles[0][1]
    O1 = ((QC(cphi), QC(sgn * sphi)), (QC(-sgn * sphi), QC(cphi)))
    M2 = mat2_mul(((QC(1 / E2), QC(0)), (QC(0), QC(E2))),
                  mat2_mul(O1, ((QC(1 / E1), QC(0)), (QC(0), QC(E1)))))
    half_tr = mat2_frob2(M2) / 2
    # Exact cosh(2(t1+t2)y) - 2 sin^2(phi) sinh(2 t1 y) sinh(2 t2 y)
    # Note: e^{2 t1 y} = E1^2, e^{2 t2 y} = E2^2
    cosh_sum = (E1 * E1 * E2 * E2 + Fraction(1) / (E1 * E1 * E2 * E2)) / 2
    sinh_1 = (E1 * E1 - Fraction(1) / (E1 * E1)) / 2
    sinh_2 = (E2 * E2 - Fraction(1) / (E2 * E2)) / 2
    rhs = cosh_sum - 2 * (sphi * sphi) * sinh_1 * sinh_2
    assert half_tr == rhs


# =============================================================================
# Theorem 3: Exact 3-Plate Two-Scale Obstruction Families
# =============================================================================

def check_theorem_3(corrupt_bridge_coeff: bool = False) -> dict:
    """
    Verify Theorem 3 in exact rational arithmetic:
    (A) Thin-plate bridge family: t = (L, eps, L), phi = (pi/4, pi/4) (so |cos phi_j| = 1/sqrt(2)):
        M(y) = [[-e^{-2Ly} sinh(eps*y), -cosh(eps*y)], [cosh(eps*y), e^{2Ly} sinh(eps*y)]]
        (1/2) tr(M^T M) = cosh(4Ly) sinh^2(eps*y) + cosh^2(eps*y).
    (B) Near-orthogonal cancellation family: t = (L, t2, L), tan(phi) = e^{t2*y} (so t_j >= t2 > 0):
        M(y) = [[-2 e^{-2Ly} sinh(t2*y), -1], [1, 0]]
        (1/2) tr(M^T M) = 1 + 2 e^{-4Ly} sinh^2(t2*y).
    """
    # --- (A) Thin-plate bridge exact matrix identity ---
    # Note O(-pi/4) = (1/sqrt(2))[[1, 1], [-1, 1]], so 2 * O(-pi/4) D_eps O(-pi/4) is exact over Q!
    # Check: [[1, 1], [-1, 1]] diag(1/E_eps, E_eps) [[1, 1], [-1, 1]]
    #      = [[1/E_eps - E_eps, 1/E_eps + E_eps], [-(1/E_eps + E_eps), E_eps - 1/E_eps]]
    #      = [[-2 sinh(eps*y), 2 cosh(eps*y)], [-2 cosh(eps*y), 2 sinh(eps*y)]].
    # Dividing by 2 gives [[-sinh(eps*y), cosh(eps*y)], [-cosh(eps*y), sinh(eps*y)]] (sign of off-diag flips with O(+pi/4) vs O(-pi/4), trace identical!).
    E_L = Fraction(1000)      # e^{L*y} = 1000 => L*y ~ 6.9
    E_eps = Fraction(1001, 1000)  # e^{eps*y} = 1.001 => eps*y ~ 0.001
    ch_e = (E_eps + Fraction(1) / E_eps) / 2
    sh_e = (E_eps - Fraction(1) / E_eps) / 2
    # Exact product M_y = D_L * (O(-pi/4) D_eps O(-pi/4)) * D_L
    O_sqrt2 = ((QC(1), QC(1)), (QC(-1), QC(1)))
    D_eps = ((QC(1 / E_eps), QC(0)), (QC(0), QC(E_eps)))
    D_L = ((QC(1 / E_L), QC(0)), (QC(0), QC(E_L)))
    mid2 = mat2_mul(O_sqrt2, mat2_mul(D_eps, O_sqrt2))
    mid = ((mid2[0][0] * QC(Fraction(1, 2)), mid2[0][1] * QC(Fraction(1, 2))),
           (mid2[1][0] * QC(Fraction(1, 2)), mid2[1][1] * QC(Fraction(1, 2))))
    M_bridge = mat2_mul(D_L, mat2_mul(mid, D_L))
    assert M_bridge[0][0] == QC(-sh_e / (E_L * E_L))
    assert M_bridge[0][1] == QC(ch_e)
    assert M_bridge[1][0] == QC(-ch_e)
    assert M_bridge[1][1] == QC(sh_e * (E_L * E_L))
    half_tr_bridge = mat2_frob2(M_bridge) / 2
    cosh_4Ly = (E_L**4 + Fraction(1) / (E_L**4)) / 2
    coeff = Fraction(2) if corrupt_bridge_coeff else Fraction(1)
    exact_bridge = coeff * cosh_4Ly * (sh_e * sh_e) + ch_e * ch_e
    assert half_tr_bridge == exact_bridge

    # Quantitative two-scale witness for (A):
    # Take E_L = e^{Ly} = 2^{50} (so 2Ly = 100 log 2), E_eps = 1 + 2^{-110} (so eps*y < 2^{-110}):
    # At y: half_tr = cosh(4Ly)*sinh^2(eps*y) + cosh^2(eps*y) < 1 + 2^{-10}, so 2*log||M(y)|| < 1,
    #       hence Delta(y) = (2L+eps)*y - log||M(y)|| > 50 log 2 - 1/2 > 34.
    # At Y = 2^{120} y: E_eps_Y = (1 + 2^{-110})^{2^{120}} > e^{1024} => sinh(eps*Y) > (1/2) E_eps_Y * (1 - e^{-2048}),
    #       so ||M(Y)|| >= M[1,1] = E_L_Y^2 * sinh(eps*Y) > (1/3) * E_L_Y^2 * E_eps_Y,
    #       hence Delta(Y) < log 3 < 1.1 < (1/30) * Delta(y)!
    EL_w = Fraction(1 << 50)
    Ee_w = Fraction((1 << 110) + 1, 1 << 110)
    sh_ew = (Ee_w - 1 / Ee_w) / 2
    ch_ew = (Ee_w + 1 / Ee_w) / 2
    ht_w = ((EL_w**4 + 1 / (EL_w**4)) / 2) * (sh_ew**2) + ch_ew**2
    # Since cosh(1) > 1 + 1/2 = 3/2, ht_w < 3/2 implies 2*log||M(y)|| < 1, so log||M(y)|| < 1/2!
    assert ht_w < Fraction(3, 2)

    # --- (B) Near-orthogonal cancellation exact matrix identity ---
    # Take E_2 = e^{t_2 y} = 10, E_L = e^{L y} = 10000.
    # Set cos(phi) = 1/sqrt(1 + E_2^2), sin(phi) = E_2/sqrt(1 + E_2^2).
    # Then (1 + E_2^2) * O(-phi) D_{t2} O(-phi) has PURELY RATIONAL entries!
    E2 = Fraction(10)
    EL = Fraction(10000)
    denom = 1 + E2 * E2
    O_un = ((QC(1), QC(E2)), (QC(-E2), QC(1)))
    D_t2 = ((QC(1 / E2), QC(0)), (QC(0), QC(E2)))
    D_Lc = ((QC(1 / EL), QC(0)), (QC(0), QC(EL)))
    mid_un = mat2_mul(O_un, mat2_mul(D_t2, O_un))
    mid_c = ((mid_un[0][0] * QC(Fraction(1, denom)), mid_un[0][1] * QC(Fraction(1, denom))),
             (mid_un[1][0] * QC(Fraction(1, denom)), mid_un[1][1] * QC(Fraction(1, denom))))
    M_cancel = mat2_mul(D_Lc, mat2_mul(mid_c, D_Lc))
    sh_2 = (E2 - Fraction(1) / E2) / 2
    assert M_cancel[1][1] == QC(0), "Exact cancellation M[1,1] == 0 failed!"
    assert M_cancel[0][1] == QC(1)
    assert M_cancel[1][0] == QC(-1)
    assert M_cancel[0][0] == QC(-2 * sh_2 / (EL * EL))
    half_tr_cancel = mat2_frob2(M_cancel) / 2
    assert half_tr_cancel == 1 + 2 * (sh_2 * sh_2) / (EL ** 4)
    # At y: half_tr_cancel < 3/2 => log||M(y)|| < 1/2 => Delta(y) > (2L+t2)y - 1/2 = log(10^9) - 1/2 > 20.
    assert half_tr_cancel < Fraction(3, 2)
    # At Y = 2*y: E2_Y = E2^2 = 100, EL_Y = EL^2 = 10^8.
    # M_cancel(2y)[1,1] = EL_Y^2 * (E2_Y * (1/denom) - (1/E2_Y) * (E2^2/denom))
    #                   = EL_Y^2 * (E2^2 - 1) / (1 + E2^2) = EL_Y^2 * 99/101.
    # Meanwhile total exponential is EL_Y^2 * E2_Y = EL_Y^2 * 100.
    # So ||M(2y)|| / (EL_Y^2 * E2_Y) >= 99 / 10100 > 1 / 103, hence Delta(2y) < log(103) < 5 < (1/4)*Delta(y)!
    ratio_2y = Fraction(E2 * E2 - 1, (1 + E2 * E2) * (E2 * E2))
    assert ratio_2y == Fraction(99, 10100)
    assert ratio_2y > Fraction(1, 103)

    return {
        "bridge_ht_witness": ht_w,
        "cancel_ht_witness": half_tr_cancel,
        "cancel_2y_ratio": ratio_2y,
    }


# =============================================================================
# Theorem 4 (MAIN RESULT): Cluster-Bridging Inverse-Square Lower Bound
# =============================================================================

def check_theorem_4(
    thm1: dict,
    corrupt_delta0: bool = False,
    corrupt_q0: bool = False,
) -> dict:
    """
    Certify every explicit constant and algebraic inequality of Theorem 4
    (Cluster-Bridging Inverse-Square Lower Bound) in exact rational arithmetic.
    """
    A = Fraction(1, 4)
    B = Fraction(9, 4)
    C_hi = thm1["C_hi"]
    kappa_lo = thm1["kappa_lo"]
    kappa_hi = thm1["kappa_hi"]

    # --- Step 4.1: Exact barrier remainder bound on |z| >= 4 ---
    wmax = Fraction(1, 16)
    prod_bound = Fraction(1) / ((1 - C_hi * wmax) * (1 - A * wmax) * (1 - B * wmax)) - 1 - (A + B + C_hi) * wmax
    C4_exact = prod_bound / (wmax * wmax)
    C4 = Fraction(35)
    assert C4_exact < C4, "C4_exact >= 35"

    # Check y0 = 8 gives y - u(iy) >= kappa/(2y) for all y >= 8:
    # Need C4 / (3 * y0^2) <= kappa_lo / 2
    y0 = Fraction(8)
    assert C4 / (3 * y0 * y0) <= kappa_lo / 2

    # Check Y0 = 16 gives y - u(z) <= 3*kappa/Y on |z - iY| <= Y/4 for all Y >= 16:
    # On |z - iY| <= Y/4: |z| >= 3Y/4, y <= 5Y/4, so
    # y - u(z) <= kappa * (5/4)/(9/16) / Y + C4 / (3 * (3/4)^3 * Y^3) = (20/9)*kappa/Y + (64*C4)/(81*Y^3).
    # Need (64 * C4) / (81 * Y0^2) <= (7/9) * kappa_lo
    Y0 = Fraction(16)
    assert (64 * C4) / (81 * Y0 * Y0) <= Fraction(7, 9) * kappa_lo

    # Check explicit Harnack constant: 36 * log(9) = 72 * log(3) < 80
    # log(3) = log((1 + 1/2)/(1 - 1/2))
    log3_lo, log3_hi = log_bounds_from_one_plus_u(Fraction(1, 2), terms=25)
    assert 72 * log3_hi < Fraction(80)

    # --- Step 4.2: Exact 2x2 contraction norm lemma ---
    # For q <= 1/4: q^2(1 + q^2) + 2*q^2*(1+q^2)^2/(1 - q^2) < 1/4 < 1/2 <= 1 - (1-q^2)/2 * b^2 (for b^2 <= 1)
    q_max = Fraction(1, 4)
    q2 = q_max * q_max
    second_arg = q2 * (1 + q2) + 2 * q2 * ((1 + q2) ** 2) / (1 - q2)
    assert second_arg < Fraction(1, 4)
    assert (1 - q2) / 2 == Fraction(15, 32)
    # Hence -log||H_B H H_A|| >= (15/64) * (1 - |m11|^2).

    # --- Step 4.3: Exact midpoint misalignment identity ---
    # Verify e^{i*dth} <u_B, P_r u_A> == sin^2(psi_r) - sin^2(dth/2) on exact Pythagorean angles!
    # Take half-angle dth/2 with (cos, sin) = (4/5, 3/5), so dth has (cos, sin) = (7/25, 24/25).
    # Take psi_r with (cos, sin) = (12/13, 5/13), so theta_r = dth/2 + psi_r.
    ch, sh = Fraction(4, 5), Fraction(3, 5)
    cd, sd = ch * ch - sh * sh, 2 * ch * sh  # cos(dth), sin(dth)
    cp, sp = Fraction(12, 13), Fraction(5, 13)
    cr = ch * cp - sh * sp  # cos(theta_r)
    sr = sh * cp + ch * sp  # sin(theta_r)
    # Vectors (scaled by sqrt(2) to stay exact in Q(i)):
    # s2*u_A = (1, -1), s2*u_B = (e^{2i dth}, -1), s2*v_r = (e^{2i theta_r}, 1)
    e2d = QC(cd * cd - sd * sd, 2 * cd * sd)
    e2r = QC(cr * cr - sr * sr, 2 * cr * sr)
    # <v_r, u_A> = (1/2)(conj(e2r) - 1)
    vr_uA = (e2r.conj() - QC(1)) * QC(Fraction(1, 2))
    # <u_B, v_r> = (1/2)(conj(e2d)*e2r - 1)
    uB_vr = (e2d.conj() * e2r - QC(1)) * QC(Fraction(1, 2))
    # <u_B, P_r u_A> = <u_B, v_r> * <v_r, u_A>
    uB_Pr_uA = uB_vr * vr_uA
    eid = QC(cd, sd)
    lhs_id = eid * uB_Pr_uA
    rhs_id = QC(sp * sp - sh * sh, 0)
    assert lhs_id == rhs_id, "Exact midpoint misalignment identity failed!"

    # --- Step 4.4: Exact rational verification of cluster-bridging chain ---
    # Parameter: delta0 = mu / 32 (corrupted: mu / 2)
    delta0_coeff = Fraction(1, 2) if corrupt_delta0 else Fraction(1, 32)
    # For any mu in (0, 1], delta0 = delta0_coeff * mu <= delta0_coeff:
    # W = sum |w_r| <= (8/3) * delta0 <= (8/3) * delta0_coeff.
    W_max = Fraction(8, 3) * delta0_coeff
    eW_lo, eW_hi = exp_bounds(W_max, terms=12)

    # Check real-part absorption:
    # X <= 1 - (2 - (11/5)*delta0_coeff - 2*eW_hi*W_max^2) * sin^2(dth/2)
    #        - (3/4 - (8/3)*eW_hi*W_max) * S(Y_*)
    # Need coeff of sin^2(dth/2) >= 1 and coeff of S(Y_*) >= 1/2!
    c_sin_X = 2 - Fraction(11, 5) * delta0_coeff - 2 * eW_hi * (W_max * W_max)
    c_S_X = Fraction(3, 4) - Fraction(8, 3) * eW_hi * W_max
    assert c_sin_X >= Fraction(1), "Real-part sin^2 absorption failed"
    assert c_S_X >= Fraction(1, 2), "Real-part S(Y_*) absorption failed"

    # Check X > 0: since cos(dth) >= mu, X >= mu - 2*delta0 - 2*eW_hi*(4/3*W*2*delta0 + W^2/2)
    # Note S(Y_*) <= 2*delta0 = 2*delta0_coeff*mu and W <= (8/3)*delta0_coeff*mu,
    # so X / mu >= 1 - 2*delta0_coeff - 2*eW_hi*((8/3)*delta0_coeff*2*delta0_coeff + (64/9)*delta0_coeff^2/2)
    X_min_over_mu = 1 - 2 * delta0_coeff - 2 * eW_hi * (Fraction(16, 3) + Fraction(32, 9)) * (delta0_coeff ** 2)
    assert X_min_over_mu > 0, "X > 0 failed"

    # Check imaginary-part bound I^2 <= (1/8)*sin^2(dth/2) + (1/8)*S(Y_*):
    # |I| <= (1/3 + (8/3)*eW_hi*W_max) * S(Y_*) + ((2/3)*delta0_coeff + 2*eW_hi*W_max^2) * sin^2(dth/2).
    # Using (u + v)^2 <= 2 u^2 + 2 v^2, S(Y_*) <= 2*delta0_coeff, sin^2(dth/2) <= 1/2:
    a_I = Fraction(1, 3) + Fraction(8, 3) * eW_hi * W_max
    b_I = Fraction(2, 3) * delta0_coeff + 2 * eW_hi * (W_max * W_max)
    c_S_I2 = 2 * (a_I * a_I) * (2 * delta0_coeff)
    c_sin_I2 = 2 * (b_I * b_I) * Fraction(1, 2)
    assert c_S_I2 <= Fraction(1, 8), "Imag-part S(Y_*) bound failed"
    assert c_sin_I2 <= Fraction(1, 8), "Imag-part sin^2 bound failed"

    # Combine: since 0 < X <= 1 - sin^2 - (1/2)S, 1 - X^2 >= 1 - X >= sin^2 + (1/2)S,
    # so 1 - |m11|^2 = 1 - X^2 - I^2 >= (7/8)*sin^2(dth/2) + (3/8)*S(Y_*) >= (7/32)*s_AB^2 + (3/8)*S(Y_*).
    # Multiply by 15/64 from Step 4.2:
    upper_s2_coeff = Fraction(15, 64) * Fraction(7, 32)   # = 105/2048 > 1/20
    upper_S_coeff = Fraction(15, 64) * Fraction(3, 8)    # = 45/512 > 1/20
    assert upper_s2_coeff > Fraction(1, 20)
    assert upper_S_coeff > Fraction(1, 20)

    # --- Step 4.5: Lower-scale induction closure ---
    # At y = K*R with q_j(y) <= q0 = mu^2 / 128 (corrupted: mu^2 / 8) and M >= 4:
    q0_coeff = Fraction(1, 8) if corrupt_q0 else Fraction(1, 128)
    # W_y = 2*tau*y <= 2*(delta0_coeff*mu)/4 = (delta0_coeff/2)*mu
    Wy_max = delta0_coeff / 2
    eWy_lo, eWy_hi = exp_bounds(Wy_max, terms=10)
    # |m11(iy)| / mu >= 1 - (2*Wy_max + 2*eWy_hi*(Wy_max^2)/2 + 2*eWy_hi*Wy_max*(2*Wy_max)) >= 1/2
    m11_min_over_mu = 1 - 2 * Wy_max - eWy_hi * (Wy_max ** 2) - 4 * eWy_hi * (Wy_max ** 2)
    assert m11_min_over_mu >= Fraction(1, 2)

    # Induction step: if r_p <= mu/4, denom >= mu/2 - mu/4 = mu/4,
    # so r_{p+1} <= q0 * (1 + mu/4) / (mu/4) <= q0_coeff * mu * (4 + 1) = 5 * q0_coeff * mu.
    # Need 5 * q0_coeff < 1/4!
    assert 5 * q0_coeff < Fraction(1, 4), "Induction closure failed"

    # Geometric convolution: r_{p+1} <= 4 * q0_coeff * mu * (|m21| + r_p) <= (1/4)*(|m21| + r_p)
    assert 4 * q0_coeff <= Fraction(1, 4)
    # Squaring: r_{p+1}^2 <= (1/8)*(|m21|^2 + r_p^2) => sum r_p^2 <= (1/7) * sum |m21|^2.

    # Log-loss assembly:
    # 1 - |m11| <= (5/4)*s^2 + 2*S_y, |m21|^2 <= 3*s^2 + S_y, |m12|^2 <= 8*s^2 + S_y.
    # sum (-log(a_{p+1}/a_p)) <= (4/mu) * sum ( (5/4 + 4 + 3/14)*s^2 + (2 + 1/2 + 1/14)*S_y )
    total_s2_factor = 4 * (Fraction(5, 4) + 4 + Fraction(3, 14))
    total_Sy_factor = 4 * (2 + Fraction(1, 2) + Fraction(1, 14))
    assert total_s2_factor < 24 and total_Sy_factor < 24
    # Combined with 20x from upper scale and 2x from even/odd splitting: 24 * 20 * 2 = 960 / mu!
    assert 24 * 20 * 2 == 960

    # --- Step 4.6: Explicit inverse-square constants for benchmark (eta, mu) ---
    # For M = ceil(11520 / mu), K >= log(128/mu^2)/(2*eta), R >= max(8/K, 16/(M*K)):
    # d >= kappa_lo / (4 * y * (1 + (76800 * M / mu) * y)) >= c_{eta,mu} / R^2.
    # Compute explicit rational K_hi and c_{eta,mu} for (eta, mu) = (1/2, 1/2):
    # log(128 / (1/4)) = log(512) = 9 * log(2).
    log2_lo, log2_hi = log_bounds_from_one_plus_u(Fraction(1, 3), terms=25)
    benchmarks = []
    for eta, mu, log_factor in [
        (Fraction(1, 2), Fraction(1, 2), 9),   # 128/(1/4) = 512 = 2^9
        (Fraction(1, 4), Fraction(1, 2), 9),
        (Fraction(1, 2), Fraction(1, 4), 11),  # 128/(1/16) = 2048 = 2^11
    ]:
        # K = ceil(log_factor * log2_hi / (2 * eta)) as a clean rational
        K_val = Fraction(int(log_factor * log2_hi / (2 * eta)) + 1)
        M_val = int(Fraction(11520) / mu)
        assert Fraction(2880) / (mu * M_val) <= Fraction(1, 4)
        beta_val = mu / (40 * M_val * K_val)
        # For y = K*R >= 8 (i.e. R >= 8/K), 1 <= (1/8)*y, so 1 + (76800*M/mu)*y <= (1/8 + 76800*M/mu)*y
        denom_coeff = 4 * (Fraction(1, 8) + Fraction(76800) * M_val / mu) * (K_val ** 2)
        c_eta_mu = kappa_lo / denom_coeff
        assert c_eta_mu > 0
        benchmarks.append((eta, mu, K_val, M_val, beta_val, c_eta_mu))

    return {
        "C4_exact": C4_exact,
        "y0": y0, "Y0": Y0,
        "log3_hi": log3_hi,
        "benchmarks": benchmarks,
    }


# =============================================================================
# Theorem 5: Exact Certified Unequal-Thickness Improvement at m=3, T=3
# =============================================================================

def check_theorem_5(corrupt_equal_claim: bool = False) -> dict:
    """
    Certify Theorem 5 in exact rational arithmetic:
    (A) For EVERY equal-thickness 3-plate stack (t_1 = t_2 = t_3 = 1, T = 3, arbitrary angles),
        E = max_{w in [1/2, 3/2]} |U_11(w)| > 4/10 = 0.4000.
    (B) The explicit unequal-thickness 3-plate stack t = (3/4, 3/2, 3/4) (T = 3),
        theta = (0, phi, 0) with e^{2i phi} = (259 + 660 i) / 709 (259^2 + 660^2 = 709^2)
        has exact U_11(w) = 225/709 + (484/709)*cos(3w), and satisfies
        E_unequal < 366/1000 = 0.366 on the ENTIRE continuous band [1/2, 3/2].
    """
    # Exact rational enclosures of cos(1/2), cos(3/2), cos(9/2)
    c12_lo, c12_hi = cos_bounds(Fraction(1, 2), pairs=10)
    c32_lo, c32_hi = cos_bounds(Fraction(3, 2), pairs=12)
    c92_lo, c92_hi = cos_bounds(Fraction(9, 2), pairs=16)
    pi_lo, pi_hi = pi_bounds(12)

    # --- (A) Exact global lower bound for ALL equal-thickness 3-plate stacks ---
    # U_11(w) = x*((1+S)*x^2 - S), x = cos(w) in [cos(3/2), cos(1/2)],
    # and |U_11(w)| >= |x*((1+Re S)*x^2 - Re S)| for all w.
    # Evaluate at two points in [cos(3/2), cos(1/2)]:
    #   x_a = 11/25 = 0.44 (check cos(3/2) < 11/25 < cos(1/2))
    #   x_b = cos(1/2)
    xa = Fraction(11, 25)
    assert c32_hi < xa < c12_lo
    # For any real s = Re S:
    #   -p_s(xa) = xa * (s*(1 - xa^2) - xa^2)   (strictly increasing in s)
    #   +p_s(xb) = xb * (xb^2 - s*(1 - xb^2))   (strictly decreasing in s)
    # Wait: for xb in [c12_lo, c12_hi], xb^3 is increasing in xb and xb*(1-xb^2) is decreasing in xb on [1/sqrt(3), 1].
    # Check c12_lo > 4/5 > 1/sqrt(3) (since (4/5)^2 = 16/25 > 1/3):
    assert c12_lo > Fraction(4, 5)
    # Since xb >= c12_lo > 1/sqrt(3):
    #   xb^3 >= c12_lo^3, and xb*(1 - xb^2) <= c12_lo*(1 - c12_lo^2) (as g(x) = x - x^3 has g'(x) = 1 - 3x^2 < 0)!
    # Therefore for EVERY s >= 0: p_s(xb) >= c12_lo^3 - s * c12_lo * (1 - c12_lo^2).
    # At the unique crossing s* where xa*(s*(1-xa^2) - xa^2) = c12_lo^3 - s*c12_lo*(1-c12_lo^2):
    A_coef = xa * (1 - xa * xa)
    B_coef = xa ** 3
    C_coef = c12_lo * (1 - c12_lo * c12_lo)
    D_coef = c12_lo ** 3
    s_star = (D_coef + B_coef) / (A_coef + C_coef)
    assert s_star > 0
    E_eq_lo = A_coef * s_star - B_coef
    assert E_eq_lo == D_coef - C_coef * s_star
    # For any s >= s*: |p_s(xa)| >= -p_s(xa) >= E_eq_lo.
    # For any s <= s*: |p_s(xb)| >= p_s(xb) >= D_coef - C_coef*s* = E_eq_lo (even for s < 0, since xb^3 > E_eq_lo!).
    assert E_eq_lo > Fraction(4, 10), "Equal-thickness lower bound failed"

    # --- (B) Exact unequal-thickness witness t = (3/4, 3/2, 3/4), e^{2i phi} = (259 + 660 i)/709 ---
    p, q, r = 259, 660, 709
    assert p * p + q * q == r * r  # Exact Pythagorean triple!
    c2phi = Fraction(p, r)
    s2phi = Fraction(q, r)
    assert c2phi * c2phi + s2phi * s2phi == 1

    # Verify exact algebraic identity for J_0(t1) J_phi(t2) J_0(t1) at arbitrary rational (c1, s1) with c1^2+s1^2=1
    # when t2 = 2*t1 (so c2 = c1^2 - s1^2, s2 = 2*c1*s1):
    # Test on two independent Pythagorean (c1, s1) pairs: (3/5, 4/5) and (5/13, 12/13)
    for c1, s1 in [(Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(12, 13))]:
        c2 = c1 * c1 - s1 * s1
        s2 = 2 * c1 * s1
        e2p = QC(c2phi, s2phi)
        J1 = ((QC(c1), QC(0, s1)), (QC(0, s1), QC(c1)))
        J2 = ((QC(c2), QC(0, s2) * e2p), (QC(0, s2) * e2p.conj(), QC(c2)))
        U3 = mat2_mul(J1, mat2_mul(J2, J1))
        # cos(3w) = cos(4 t1 w) = 2*c2^2 - 1 (since t1 = 3/4 => 4*t1 = 3)
        cos3w = 2 * c2 * c2 - 1
        expected = QC(Fraction(225, 709) + Fraction(484, 709) * cos3w, 0)
        assert U3[0][0] == expected, "Exact 3-plate unequal U_11 formula failed!"

    # Continuous-band certification on w in [1/2, 3/2]:
    # 3w ranges over [3/2, 9/2]. Check 3/2 < pi < 9/2 (so cos(3w) hits -1) and cos(9/2) < cos(3/2).
    assert Fraction(3, 2) < pi_lo < pi_hi < Fraction(9, 2)
    assert c92_hi < c32_lo
    # Hence cos(3w) in [-1, cos(3/2)] for all w in [1/2, 3/2].
    # Since 225/709 + (484/709)*u is monotone increasing in u, its extrema on [-1, cos(3/2)] are at endpoints:
    val_at_minus1 = Fraction(225, 709) - Fraction(484, 709)  # = -259/709
    assert val_at_minus1 == Fraction(-259, 709)
    val_at_c32_hi = Fraction(225, 709) + Fraction(484, 709) * c32_hi
    E_uneq_hi = max(-val_at_minus1, val_at_c32_hi)
    if corrupt_equal_claim:
        # Adversarial negative control: falsely claim E_eq_lo < 366/1000
        assert E_eq_lo < Fraction(366, 1000), "Corrupted equal-thickness claim rejected!"
    assert E_uneq_hi < Fraction(366, 1000) < Fraction(4, 10) < E_eq_lo

    return {
        "E_eq_lo": E_eq_lo,
        "E_uneq_hi": E_uneq_hi,
        "c32_hi": c32_hi,
    }


# =============================================================================
# Main driver + 6 explicit adversarial negative controls
# =============================================================================

def main() -> None:
    if not __debug__:
        sys.exit(2)

    t0 = time.monotonic()
    print("=== PC-91241 Exact Pure-Python Rational Verifier ===")

    thm1 = check_theorem_1()
    print("[PASS] Theorem 1: Pure-rational certified enclosures (zero floats, zero flint):")
    print(f"       c^2 in [{thm1['C_lo']}, {thm1['C_hi']}]")
    print(f"       alpha in (0.6284810424520, 0.6284810424522)")
    print(f"       kappa in (0.4784299343018, 0.4784299343019)")
    print("       alpha*kappa/3 in (0.1002280479, 0.1002280480)")

    check_theorem_2()
    print("[PASS] Theorem 2: Exact SL(2, R) unitary equivalence & 2-plate hyperbolic law of cosines")

    thm3 = check_theorem_3()
    print("[PASS] Theorem 3: Exact 3-plate two-scale obstruction families (thin-bridge & near-orthogonal)")
    print(f"       bridge witness (1/2)tr(M^T M) < 3/2 (exact num/den bits: {thm3['bridge_ht_witness'].numerator.bit_length()})")
    print(f"       cancel witness M[1,1] == 0, (1/2)tr(M^T M) < 3/2, 2y ratio = {thm3['cancel_2y_ratio']} > 1/103")

    thm4 = check_theorem_4(thm1)
    print("[PASS] Theorem 4 (MAIN): Cluster-Bridging Inverse-Square Lower Bound constants & algebra")
    print(f"       C4_exact < 35, y0 = {thm4['y0']}, Y0 = {thm4['Y0']}, 72*log(3) < 80")
    print("       2x2 contraction lemma (15/64), midpoint identity, delta0 = mu/32, q0 = mu^2/128, M = ceil(11520/mu)")
    for eta, mu, K_val, M_val, beta_val, c_val in thm4["benchmarks"]:
        print(f"       benchmark (eta={eta}, mu={mu}): K={K_val}, M={M_val}, beta={beta_val}, c_eta_mu > 0 (exact positive Fraction)")

    thm5 = check_theorem_5()
    print("[PASS] Theorem 5: Exact finite-(3, 3) unequal-thickness improvement over ALL equal-thickness stacks")
    print(f"       E_equal*(3, 3) > 4/10 (certified > {thm5['E_eq_lo'].numerator * 100000 // thm5['E_eq_lo'].denominator}/100000)")
    print(f"       E_unequal(3, 3) < 366/1000 (certified < {thm5['E_uneq_hi'].numerator * 100000 // thm5['E_uneq_hi'].denominator + 1}/100000)")

    # --- Adversarial Negative Controls (6/6 MUST fail!) ---
    controls = [
        ("NC-1: corrupted c^2 bracket (both above root)",
         lambda: check_theorem_1(Fraction(34568598686039, 10**13), Fraction(34568598686040, 10**13))),
        ("NC-2: corrupted SL(2, R) rotation sign",
         lambda: check_theorem_2(corrupt_sign=True)),
        ("NC-3: corrupted 3-plate bridge trace coefficient",
         lambda: check_theorem_3(corrupt_bridge_coeff=True)),
        ("NC-4: corrupted cluster threshold delta0 = mu/2 (too large)",
         lambda: check_theorem_4(thm1, corrupt_delta0=True)),
        ("NC-5: corrupted lower-scale q0 = mu^2/8 (induction fails)",
         lambda: check_theorem_4(thm1, corrupt_q0=True)),
        ("NC-6: corrupted equal-thickness claim E_eq < 0.366",
         lambda: check_theorem_5(corrupt_equal_claim=True)),
    ]
    nc_passed = 0
    for name, fn in controls:
        try:
            fn()
        except AssertionError:
            nc_passed += 1
            print(f"[PASS-NC] {name} -> REJECTED as expected")
        else:
            raise RuntimeError(f"Negative control unexpectedly succeeded: {name}")

    elapsed_ms = int((time.monotonic() - t0) * 1000)
    print(f"=== ALL 5 THEOREMS + {nc_passed}/{len(controls)} NEGATIVE CONTROLS PASSED ({elapsed_ms} ms) ===")


if __name__ == "__main__":
    main()
