#!/usr/bin/env python3
"""
Exact zero-float certificate verifier for Physics Commons PC-91245 (Issue #11141):
Can buried heat stores increase diurnal Yarkovsky recoil at matched storage response?

Pure Python standard-library verifier using exact integer arithmetic,
fractions.Fraction, and outward-rounded 96-bit dyadic rational interval
arithmetic (ZERO float literals, ZERO float references, ZERO third-party imports).

Exits 0 on full pass under 'python3 -I -B verify_certificate.py'.
Fails closed with exit code 2 under 'python3 -I -B -O verify_certificate.py'.
"""

from fractions import Fraction
from math import isqrt
import sys

# Fail-closed guard: -O disables assert statements; reject immediately.
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

PREC = 96
SCALE = 1 << PREC


def _div_floor(a: int, b: int) -> int:
    assert b > 0
    return a // b


def _div_ceil(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


class Iv:
    """Outward-rounded dyadic rational interval [lo / 2^PREC, hi / 2^PREC]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        assert isinstance(lo, int) and isinstance(hi, int)
        assert lo <= hi, f"Invalid interval: {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> "Iv":
        v = n << PREC
        return cls(v, v)

    @classmethod
    def from_frac(cls, p: int, q: int = 1) -> "Iv":
        assert q > 0
        num = p << PREC
        return cls(_div_floor(num, q), _div_ceil(num, q))

    def __add__(self, other: "Iv") -> "Iv":
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Iv") -> "Iv":
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other: "Iv") -> "Iv":
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return Iv(_div_floor(mn, SCALE), _div_ceil(mx, SCALE))

    def __truediv__(self, other: "Iv") -> "Iv":
        assert other.lo > 0 or other.hi < 0, "Interval division by interval containing zero"
        if other.lo > 0:
            # 1 / [a, b] = [1/b, 1/a]
            inv_lo = _div_floor(SCALE * SCALE, other.hi)
            inv_hi = _div_ceil(SCALE * SCALE, other.lo)
            return self * Iv(inv_lo, inv_hi)
        inv_lo = _div_floor(SCALE * SCALE, other.hi)
        inv_hi = _div_ceil(SCALE * SCALE, other.lo)
        return self * Iv(inv_lo, inv_hi)

    def sq(self) -> "Iv":
        if self.lo >= 0:
            return Iv(_div_floor(self.lo * self.lo, SCALE), _div_ceil(self.hi * self.hi, SCALE))
        if self.hi <= 0:
            return Iv(_div_floor(self.hi * self.hi, SCALE), _div_ceil(self.lo * self.lo, SCALE))
        mx = max(self.lo * self.lo, self.hi * self.hi)
        return Iv(0, _div_ceil(mx, SCALE))

    def cube(self) -> "Iv":
        return self.sq() * self

    def sqrt(self) -> "Iv":
        assert self.lo >= 0, "Interval sqrt of negative value"
        # sqrt(lo / 2^P) = sqrt(lo * 2^P) / 2^P
        s_lo = isqrt(self.lo << PREC)
        n_hi = self.hi << PREC
        s_hi = isqrt(n_hi)
        if s_hi * s_hi < n_hi:
            s_hi += 1
        return Iv(s_lo, s_hi)

    def root4(self) -> "Iv":
        return self.sqrt().sqrt()

    def hypot(self, other: "Iv") -> "Iv":
        return (self.sq() + other.sq()).sqrt()

    def upper_const(self) -> "Iv":
        return Iv(self.hi, self.hi)

    def lower_const(self) -> "Iv":
        return Iv(self.lo, self.lo)

    def format_dec(self, digits: int = 10) -> str:
        ten = 10 ** digits
        lo_d = (self.lo * ten) // SCALE
        hi_d = -((-(self.hi * ten)) // SCALE)

        def fmt(val: int) -> str:
            sign = "-" if val < 0 else ""
            av = abs(val)
            ip = av // ten
            fp = av % ten
            return f"{sign}{ip}.{fp:0{digits}d}"

        return f"[{fmt(lo_d)}, {fmt(hi_d)}]"


def compute_pi_iv() -> Iv:
    """
    Certified 96-bit dyadic enclosure of pi via Machin's identity:
      pi = 16 * arctan(1/5) - 4 * arctan(1/239).
    Uses alternating series truncation with exact remainder bounds.
    """
    extra = 32
    guard_shift = PREC + extra

    def arctan_inv_iv(m: int, terms: int) -> tuple[int, int]:
        # sum_{k=0}^{terms-1} (-1)^k / ((2k+1) * m^(2k+1))
        # Scaled by 2^guard_shift.
        s_lo = 0
        s_hi = 0
        m_pow = m
        m2 = m * m
        for k in range(terms):
            denom = (2 * k + 1) * m_pow
            q_fl = (1 << guard_shift) // denom
            q_ce = -((-(1 << guard_shift)) // denom)
            if k % 2 == 0:
                s_lo += q_fl
                s_hi += q_ce
            else:
                s_lo -= q_ce
                s_hi -= q_fl
            m_pow *= m2
        # Alternating remainder bounded by next term magnitude:
        rem_denom = (2 * terms + 1) * m_pow
        rem_ub = -((-(1 << guard_shift)) // rem_denom)
        if terms % 2 == 0:
            s_hi += rem_ub
        else:
            s_lo -= rem_ub
        return s_lo, s_hi

    a5_lo, a5_hi = arctan_inv_iv(5, 36)
    a239_lo, a239_hi = arctan_inv_iv(239, 14)
    pi_lo_g = 16 * a5_lo - 4 * a239_hi
    pi_hi_g = 16 * a5_hi - 4 * a239_lo
    return Iv(pi_lo_g >> extra, _div_ceil(pi_hi_g, 1 << extra))


# Precompute universal problem constants as certified 96-bit dyadic intervals
PI = compute_pi_iv()
ONE = Iv.from_int(1)
TWO = Iv.from_int(2)
THREE = Iv.from_int(3)
FOUR = Iv.from_int(4)
SIX = Iv.from_int(6)
TWELVE = Iv.from_int(12)
HALF = Iv.from_frac(1, 2)
INV_PI = ONE / PI
SQRT2 = TWO.sqrt()
SQRT3 = THREE.sqrt()
S32 = SQRT3 / TWO  # sqrt(3)/2

S0 = INV_PI.root4()          # pi^(-1/4)
ELL = FOUR * S0.cube()       # 4 * pi^(-3/4)
Q_L2 = (Iv.from_frac(1, 4) - INV_PI.sq()).sqrt()       # sqrt(1/4 - 1/pi^2)
Q_GE2_L2 = (Iv.from_frac(1, 8) - INV_PI.sq()).sqrt()   # sqrt(1/8 - 1/pi^2)


class Counter:
    def __init__(self) -> None:
        self.passed = 0
        self.neg_passed = 0

    def check(self, cond: bool, msg: str) -> None:
        assert cond, f"CHECK FAILED: {msg}"
        self.passed += 1

    def neg_check(self, cond_is_false: bool, msg: str) -> None:
        assert not cond_is_false, f"NEGATIVE CONTROL FAILED (should have been rejected): {msg}"
        self.neg_passed += 1


def eval_bounded_cell(B_lo: Iv, B_hi: Iv, alpha: Iv) -> tuple[bool, bool, Iv, Iv, Iv, Iv]:
    """
    Evaluate Theorem 3 on a bounded cell B in [B_lo, B_hi] for ALL A > 0.
    Returns (ok_reg1, ok_reg2, lhs1, rhs1, dlin_cut_lb, err_reg2).
    """
    ell2 = ELL.sq()
    Blo2 = B_lo.sq()
    Bhi2 = B_hi.sq()

    # 1. Single-store u0 bounds at B = B_lo (all strictly decreasing in B)
    M_lin0 = HALF / (ell2 + Blo2).sqrt() + INV_PI / (ell2 + FOUR * Blo2).sqrt()
    if not (M_lin0.hi < (S0 / FOUR).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    h0 = S0 - M_lin0 - (INV_PI - ELL * M_lin0).root4()
    U0_inf = M_lin0 + h0
    C_R0 = SIX * S0.sq() + FOUR * S0 * U0_inf + U0_inf.sq()
    # Explicit upper-root exclusion check: U0_inf < ell / (2 * C_R0)
    if not (U0_inf.hi < (ELL / (TWO * C_R0)).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    mu_min0 = FOUR * (S0 - U0_inf).cube()
    u0_t = Q_L2 / (Blo2 + mu_min0.sq()).sqrt()
    a0 = C_R0 / ELL
    disc0 = ONE - FOUR * a0.sq() * u0_t.sq()
    if not (disc0.lo > 0):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    u0_bar = (TWO * a0 * u0_t.sq()) / (ONE + disc0.sqrt())
    u0_L2 = u0_t.hypot(u0_bar)
    R0_L2 = C_R0 * U0_inf * u0_L2
    u0_1_L2 = (HALF / SQRT2 + R0_L2) / (ell2 + Blo2).sqrt()
    u0_ge2_L2 = (Q_GE2_L2 + R0_L2) / (ell2 + FOUR * Blo2).sqrt()
    u0_ne1 = u0_bar.hypot(u0_ge2_L2)
    half_r0 = (
        SIX * S0.sq() * (TWO * S32 * u0_1_L2 * u0_ne1 + u0_ne1.sq())
        + (FOUR * S0 * U0_inf + U0_inf.sq()) * u0_L2.sq()
    )
    r0_bound = TWO * half_r0

    # 2. General network u bounds at B = B_lo (valid for ALL A >= 0)
    M_lin = HALF / (ell2 + Blo2).sqrt() + INV_PI / (ell2 + TWO * Blo2).sqrt()
    if not (M_lin.hi < (S0 / FOUR).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    h = S0 - M_lin - (INV_PI - ELL * M_lin).root4()
    U_inf = M_lin + h
    C_R = SIX * S0.sq() + FOUR * S0 * U_inf + U_inf.sq()
    if not (U_inf.hi < (ELL / (TWO * C_R)).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    mu_min = FOUR * (S0 - U_inf).cube()
    u_t = Q_L2 / (Blo2 + mu_min.sq()).sqrt()
    au = C_R / ELL
    disc = ONE - FOUR * au.sq() * u_t.sq()
    if not (disc.lo > 0):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    u_bar = (TWO * au * u_t.sq()) / (ONE + disc.sqrt())
    u_L2 = u_t.hypot(u_bar)
    R_L2 = C_R * U_inf * u_L2
    u_1_L2 = (HALF / SQRT2 + R_L2) / (ell2 + Blo2).sqrt()
    u_ge2_L2 = (Q_GE2_L2 + R_L2) / (ell2 + TWO * Blo2).sqrt()
    u_ne1 = u_bar.hypot(u_ge2_L2)
    half_r_any = (
        SIX * S0.sq() * (TWO * S32 * u_1_L2 * u_ne1 + u_ne1.sq())
        + (FOUR * S0 * U_inf + U_inf.sq()) * u_L2.sq()
    )

    # --- Regime 2: A >= alpha * B ---
    dlin_cut_lb = (
        ELL * alpha * (TWO * ELL + alpha * B_lo) * Blo2
        / (FOUR * (ell2 + Bhi2) * ((ELL + alpha * B_hi).sq() + Bhi2))
    )
    err_reg2 = half_r_any + half_r0
    ok_reg2 = err_reg2.hi < dlin_cut_lb.lo

    # --- Regime 1: 0 < A <= alpha * B ---
    if not ((ELL * (ELL + alpha * B_hi)).hi < Blo2.lo):
        return False, ok_reg2, Iv.from_int(0), ONE, dlin_cut_lb, err_reg2

    C_Rp0 = TWELVE * S0.sq() + TWELVE * S0 * U0_inf + FOUR * U0_inf.sq()
    R0_prime_L2 = C_Rp0 * U0_inf * (Q_L2 / B_lo)
    dL_u0_ge2 = ONE / (TWO * SQRT2 * B_lo) + R0_prime_L2 / B_lo
    dL_u0_1 = u0_1_L2

    w_lin_1 = dL_u0_1 / (ell2 + Blo2).sqrt()
    w_lin_ge2 = dL_u0_ge2 / (ell2 + TWO * Blo2).sqrt()
    w_lin_tilde = w_lin_1.hypot(w_lin_ge2)

    mu_diff_L2 = (
        SIX * S0.sq() * (u_L2 + u0_L2)
        + FOUR * S0 * (U_inf * u_L2 + U_inf * u0_L2 + U0_inf * u0_L2)
        + (U_inf + U0_inf) * (U_inf * u_L2 + U0_inf * u0_L2)
    )
    mu_diff_inf = (
        SIX * S0.sq() * (U_inf + U0_inf)
        + FOUR * S0 * (U_inf.sq() + U_inf * U0_inf + U0_inf.sq())
        + (U_inf + U0_inf) * (U_inf.sq() + U0_inf.sq())
    )
    gamma = mu_diff_L2 / mu_min
    w_factor = ONE.hypot(gamma)
    rho = (mu_diff_inf * w_factor) / (ell2 + Blo2).sqrt()
    if not (rho.hi < ONE.lo):
        return False, ok_reg2, Iv.from_int(0), ONE, dlin_cut_lb, err_reg2

    W_tilde = w_lin_tilde / (ONE - rho)
    W_all = w_factor * W_tilde
    W_bar = gamma * W_tilde
    W_1 = w_lin_1 + (mu_diff_inf * W_all) / (ell2 + Blo2).sqrt()
    W_ge2 = w_lin_ge2 + (mu_diff_inf * W_all) / (ell2 + TWO * Blo2).sqrt()
    W_ne1 = W_bar.hypot(W_ge2)

    quad_per_A = SIX * S0.sq() * (
        TWO * S32 * u_1_L2 * W_ne1
        + TWO * S32 * W_1 * u0_ne1
        + (u_ne1 + u0_ne1) * W_ne1
    )
    cubq_per_A = W_all * (
        FOUR * S0 * (U_inf * u_L2 + U_inf * u0_L2 + U0_inf * u0_L2)
        + (U_inf + U0_inf) * (U_inf * u_L2 + U0_inf * u0_L2)
    )
    half_dr_per_A = quad_per_A + cubq_per_A

    dlin_0_lb = (ell2 * B_hi) / (TWO * (ell2 + Bhi2).sq())
    dlin_end_lb = (
        ELL * B_lo * (TWO * ELL + alpha * B_lo)
        / (FOUR * (ell2 + Bhi2) * ((ELL + alpha * B_hi).sq() + Bhi2))
    )
    # Lower bound on min(dlin_0_lb, dlin_end_lb)
    dlin_min_lo = min(dlin_0_lb.lo, dlin_end_lb.lo)
    dlin_min_lb = Iv(dlin_min_lo, dlin_min_lo)

    lhs1 = (ONE - TWO * r0_bound) * dlin_min_lb
    rhs1 = half_dr_per_A + (ELL / Blo2) * half_r0
    ok_reg1 = rhs1.hi < lhs1.lo
    return ok_reg1, ok_reg2, lhs1, rhs1, dlin_cut_lb, err_reg2


def eval_tail_cell(B0: Iv, alpha: Iv) -> tuple[bool, bool, Iv, Iv, Iv, Iv]:
    """
    Evaluate Theorem 3 uniformly on the unbounded tail [B0, +infty) for ALL A > 0.
    Returns (ok_reg1, ok_reg2, lhs1_hat, rhs1_hat, B_dlin_reg2_lb, B_err_reg2_ub).
    """
    ell2 = ELL.sq()
    B0_2 = B0.sq()

    M_lin0_B0 = HALF / (ell2 + B0_2).sqrt() + INV_PI / (ell2 + FOUR * B0_2).sqrt()
    M_lin_B0 = HALF / (ell2 + B0_2).sqrt() + INV_PI / (ell2 + TWO * B0_2).sqrt()
    if not (M_lin_B0.hi < (S0 / FOUR).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE

    M_hat0 = HALF + INV_PI / TWO
    M_hat = HALF + INV_PI / SQRT2

    h0_B0 = S0 - M_lin0_B0 - (INV_PI - ELL * M_lin0_B0).root4()
    h_B0 = S0 - M_lin_B0 - (INV_PI - ELL * M_lin_B0).root4()
    Kh0 = h0_B0 / M_lin0_B0.sq()
    Kh = h_B0 / M_lin_B0.sq()

    U0_B0 = M_lin0_B0 + h0_B0
    U_B0 = M_lin_B0 + h_B0
    U0_hat = M_hat0 + Kh0 * M_hat0.sq() / B0
    U_hat = M_hat + Kh * M_hat.sq() / B0

    C_R0 = SIX * S0.sq() + FOUR * S0 * U0_B0 + U0_B0.sq()
    C_R = SIX * S0.sq() + FOUR * S0 * U_B0 + U_B0.sq()
    if not (U0_B0.hi < (ELL / (TWO * C_R0)).lo and U_B0.hi < (ELL / (TWO * C_R)).lo):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE
    mu_min = FOUR * (S0 - U_B0).cube()

    disc0 = ONE - FOUR * (C_R0 / ELL).sq() * (Q_L2 / B0).sq()
    disc = ONE - FOUR * (C_R / ELL).sq() * (Q_L2 / B0).sq()
    if not (disc0.lo > 0 and disc.lo > 0):
        return False, False, Iv.from_int(0), ONE, Iv.from_int(0), ONE

    u0_bar_hat = (TWO * (C_R0 / ELL) * Q_L2.sq()) / (ONE + disc0.sqrt())
    u_bar_hat = (TWO * (C_R / ELL) * Q_L2.sq()) / (ONE + disc.sqrt())

    u0_L2_hat = Q_L2.hypot(u0_bar_hat / B0)
    u_L2_hat = Q_L2.hypot(u_bar_hat / B0)
    R0_L2_hat = C_R0 * U0_hat * u0_L2_hat
    R_L2_hat = C_R * U_hat * u_L2_hat

    u0_1_hat = HALF / SQRT2 + R0_L2_hat / B0
    u0_ge2_hat = (Q_GE2_L2 + R0_L2_hat / B0) / TWO
    u0_ne1_hat = (u0_bar_hat / B0).hypot(u0_ge2_hat)

    u_1_hat = HALF / SQRT2 + R_L2_hat / B0
    u_ge2_hat = (Q_GE2_L2 + R_L2_hat / B0) / SQRT2
    u_ne1_hat = (u_bar_hat / B0).hypot(u_ge2_hat)

    half_r0_hat = (
        SIX * S0.sq() * (TWO * S32 * u0_1_hat * u0_ne1_hat + u0_ne1_hat.sq())
        + (FOUR * S0 * (U0_hat / B0) + (U0_hat / B0).sq()) * u0_L2_hat.sq()
    )
    half_r_any_hat = (
        SIX * S0.sq() * (TWO * S32 * u_1_hat * u_ne1_hat + u_ne1_hat.sq())
        + (FOUR * S0 * (U_hat / B0) + (U_hat / B0).sq()) * u_L2_hat.sq()
    )
    r0_B0 = TWO * half_r0_hat / B0_2

    # --- Regime 2: A >= alpha * B, ALL B >= B0 ---
    eb = ELL / B0
    B_dlin_reg2_lb = ELL * alpha.sq() / (FOUR * (ONE + eb.sq()) * ((eb + alpha).sq() + ONE))
    B_err_reg2_ub = (half_r_any_hat + half_r0_hat) / B0
    ok_reg2 = B_err_reg2_ub.hi < B_dlin_reg2_lb.lo

    # --- Regime 1: 0 < A <= alpha * B, ALL B >= B0 ---
    if not ((ELL * (ELL + alpha * B0)).hi < B0_2.lo):
        return False, ok_reg2, Iv.from_int(0), ONE, B_dlin_reg2_lb, B_err_reg2_ub

    C_Rp0 = TWELVE * S0.sq() + TWELVE * S0 * U0_B0 + FOUR * U0_B0.sq()
    R0_prime_hat = C_Rp0 * U0_hat * Q_L2
    dL_ge2_hat = ONE / (TWO * SQRT2) + R0_prime_hat / B0_2
    dL_1_hat = u0_1_hat

    w_lin_1_hat = dL_1_hat
    w_lin_ge2_hat = dL_ge2_hat / SQRT2
    w_lin_tilde_hat = w_lin_1_hat.hypot(w_lin_ge2_hat)

    mu_diff_L2_hat = (
        SIX * S0.sq() * (u_L2_hat + u0_L2_hat)
        + FOUR * S0 * (U_hat * u_L2_hat + U_hat * u0_L2_hat + U0_hat * u0_L2_hat) / B0
        + (U_hat + U0_hat) * (U_hat * u_L2_hat + U0_hat * u0_L2_hat) / B0_2
    )
    mu_diff_inf_hat = (
        SIX * S0.sq() * (U_hat + U0_hat)
        + FOUR * S0 * (U_hat.sq() + U_hat * U0_hat + U0_hat.sq()) / B0
        + (U_hat + U0_hat) * (U_hat.sq() + U0_hat.sq()) / B0_2
    )
    gamma_hat = mu_diff_L2_hat / mu_min
    w_factor = ONE.hypot(gamma_hat / B0)
    rho = (mu_diff_inf_hat * w_factor) / B0_2
    if not (rho.hi < ONE.lo):
        return False, ok_reg2, Iv.from_int(0), ONE, B_dlin_reg2_lb, B_err_reg2_ub

    W_tilde_hat = w_lin_tilde_hat / (ONE - rho)
    W_all_hat = w_factor * W_tilde_hat
    W_bar_hat = gamma_hat * W_tilde_hat
    W_1_hat = w_lin_1_hat + (mu_diff_inf_hat * W_all_hat) / B0_2
    W_ge2_hat = w_lin_ge2_hat + (mu_diff_inf_hat * W_all_hat) / (SQRT2 * B0_2)
    W_ne1_hat = (W_bar_hat / B0).hypot(W_ge2_hat)

    quad_hat = SIX * S0.sq() * (
        TWO * S32 * u_1_hat * W_ne1_hat
        + TWO * S32 * W_1_hat * u0_ne1_hat
        + (u_ne1_hat + u0_ne1_hat) * W_ne1_hat
    )
    cubq_hat = W_all_hat * (
        FOUR * S0 * (U_hat * u_L2_hat + U_hat * u0_L2_hat + U0_hat * u0_L2_hat) / B0
        + (U_hat + U0_hat) * (U_hat * u_L2_hat + U0_hat * u0_L2_hat) / B0_2
    )
    half_dr_hat = quad_hat + cubq_hat

    dlin_0_hat = ell2 / (TWO * (ONE + eb.sq()).sq())
    dlin_end_hat = ELL * B0 * (TWO * eb + alpha) / (FOUR * (ONE + eb.sq()) * ((eb + alpha).sq() + ONE))
    dlin_min_lo = min(dlin_0_hat.lo, dlin_end_hat.lo)
    dlin_min_hat = Iv(dlin_min_lo, dlin_min_lo)

    lhs1_hat = (ONE - TWO * r0_B0) * dlin_min_hat
    rhs1_hat = half_dr_hat + (ELL * half_r0_hat) / B0
    ok_reg1 = rhs1_hat.hi < lhs1_hat.lo
    return ok_reg1, ok_reg2, lhs1_hat, rhs1_hat, B_dlin_reg2_lb, B_err_reg2_ub


def verify_theorem1(cnt: Counter) -> None:
    """Theorem 1: Exact universal admittance identities, bounds, and Parseval constants."""
    print("[Theorem 1] Universal admittance identities, bounds, and Parseval constants")

    # 1a. Certified enclosures of fundamental constants
    cnt.check(PI.lo > Iv.from_frac(31415926535, 10**10).lo and PI.hi < Iv.from_frac(31415926536, 10**10).hi,
              "pi enclosure")
    cnt.check(S0.lo > Iv.from_frac(751125544, 10**9).lo and S0.hi < Iv.from_frac(751125545, 10**9).hi,
              "S0 = pi^(-1/4) enclosure")
    cnt.check(ELL.lo > Iv.from_frac(169510882, 10**8).lo and ELL.hi < Iv.from_frac(169510884, 10**8).hi,
              "ell = 4*pi^(-3/4) enclosure")
    cnt.check(Q_L2.lo > Iv.from_frac(38558892, 10**8).lo and Q_L2.hi < Iv.from_frac(38558893, 10**8).hi,
              "||q_tilde||_L2 enclosure")
    cnt.check(Q_GE2_L2.lo > Iv.from_frac(15387920, 10**8).lo and Q_GE2_L2.hi < Iv.from_frac(15387930, 10**8).hi,
              "||q^(>=2)||_L2 enclosure")

    # 1b. Exact polynomial factorization (k*r + i)*(k + i*r) = r*(k^2 - 1) + i*k*(1 + r^2)
    # and exact rational verification of admittance bounds across diverse rational networks
    sample_r = [Fraction(1, 100), Fraction(1, 5), Fraction(1, 2), Fraction(1, 1), Fraction(3, 1), Fraction(50, 1)]
    for k in [1, 2, 3, 4, 7, 12]:
        for r in sample_r:
            re_prod = k * k * r - r
            im_prod = k + k * r * r
            cnt.check(re_prod == r * (k * k - 1) and im_prod == k * (1 + r * r),
                      f"factorization k={k}, r={r}")
            # |Delta_r(k)|^2 = k^2 * (k^2*r^2 + 1) / ((r^2 + k^2) * (1 + r^2)^2) <= k^4 / (1 + r^2)^2
            lhs_num = k * k * (k * k * r * r + 1)
            rhs_num = (k ** 4) * (r * r + k * k)
            cnt.check(lhs_num <= rhs_num, f"|Delta_r(k)| <= k^2/(1+r^2) at k={k}, r={r}")
            if k >= 2:
                # (k^2 + k*r)*(1 + r^2) - 2*r*(r^2 + k^2) = k^2*(1 - r)^2 + k*r + (k - 2)*r^3 > 0
                diff_poly = (k * k + k * r) * (1 + r * r) - 2 * r * (r * r + k * k)
                exact_sos = k * k * (1 - r) ** 2 + k * r + (k - 2) * (r ** 3)
                cnt.check(diff_poly == exact_sos and diff_poly > 0, f"A_k + B_k > 2B identity at k={k}, r={r}")

    # 1c. Exact phase-shifted cosine amplitude identity:
    # (ell*B)^2 + (B^2 + A*(ell+A))^2 = ((ell+A)^2 + B^2)^2 - ell*(ell + 2*A)*((ell+A)^2 + B^2)
    for A_q, B_q, ell_q in [
        (Fraction(0, 1), Fraction(4, 1), Fraction(17, 10)),
        (Fraction(1, 3), Fraction(10, 1), Fraction(17, 10)),
        (Fraction(25, 1), Fraction(1, 5), Fraction(17, 10)),
        (Fraction(7, 2), Fraction(15, 1), Fraction(17, 10)),
    ]:
        num_sq = (ell_q * B_q) ** 2 + (B_q * B_q + A_q * (ell_q + A_q)) ** 2
        den = (ell_q + A_q) ** 2 + B_q * B_q
        rhs_id = den * den - ell_q * (ell_q + 2 * A_q) * den
        cnt.check(num_sq == rhs_id and num_sq < den * den, f"alpha_c^2 + alpha_s^2 < 1 at A={A_q}, B={B_q}")

    # 1d. Exact partial-fraction telescoping check for sum_{n=1}^N 16*n^2 / (4n^2 - 1)^2
    # Identity: 16*n^2 / (4n^2 - 1)^2 = 1/(2n-1)^2 + 1/(2n+1)^2 + 1/(2n-1) - 1/(2n+1)
    for n in range(1, 21):
        lhs = Fraction(16 * n * n, (4 * n * n - 1) ** 2)
        rhs = (
            Fraction(1, (2 * n - 1) ** 2)
            + Fraction(1, (2 * n + 1) ** 2)
            + Fraction(1, 2 * n - 1)
            - Fraction(1, 2 * n + 1)
        )
        cnt.check(lhs == rhs, f"partial fraction identity n={n}")

    print(f"  pi          = {PI.format_dec(10)}")
    print(f"  S0          = {S0.format_dec(10)}")
    print(f"  ell         = {ELL.format_dec(10)}")
    print(f"  ||q_tilde|| = {Q_L2.format_dec(10)}")
    print(f"  ||q^(>=2)|| = {Q_GE2_L2.format_dec(10)}")


def verify_theorem2(cnt: Counter) -> None:
    """Theorem 2: Universal inverse-positivity L^infty enclosure for all B >= 4."""
    print("[Theorem 2] Universal inverse-positivity L^infty enclosure for all B >= 4")
    B4 = Iv.from_int(4)
    ell2 = ELL.sq()
    M_lin_4 = HALF / (ell2 + B4.sq()).sqrt() + INV_PI / (ell2 + TWO * B4.sq()).sqrt()
    cnt.check(M_lin_4.hi < (S0 / FOUR).lo, "M_lin(4) < S0/4")
    h_4 = S0 - M_lin_4 - (INV_PI - ELL * M_lin_4).root4()
    U_inf_4 = M_lin_4 + h_4
    cnt.check(U_inf_4.hi < Iv.from_frac(7, 20).lo, "U_inf(4) < 7/20")

    B10 = Iv.from_int(10)
    M_lin_10 = HALF / (ell2 + B10.sq()).sqrt() + INV_PI / (ell2 + TWO * B10.sq()).sqrt()
    h_10 = S0 - M_lin_10 - (INV_PI - ELL * M_lin_10).root4()
    U_inf_10 = M_lin_10 + h_10
    cnt.check(U_inf_10.hi < Iv.from_frac(86, 1000).lo, "U_inf(10) < 0.086")

    print(f"  B =  4: M_lin <= {M_lin_4.format_dec(8)}, S0/4 = {(S0 / FOUR).format_dec(8)}, U_inf <= {U_inf_4.format_dec(8)}")
    print(f"  B = 10: M_lin <= {M_lin_10.format_dec(8)}, U_inf <= {U_inf_10.format_dec(8)}")


def verify_theorem3(cnt: Counter) -> None:
    """Theorem 3: Unconditional high-inertia exclusion J < J_0(B) for ALL B >= 10, ALL A > 0."""
    print("[Theorem 3] Unconditional high-inertia exclusion J < J_0(B) for ALL B >= 10 and ALL A > 0")
    # 11 bounded cells covering [10, 15]
    grid = [
        (10, 1),
        (51, 5),
        (52, 5),
        (107, 10),
        (11, 1),
        (57, 5),
        (59, 5),
        (123, 10),
        (129, 10),
        (27, 2),
        (71, 5),
        (15, 1),
    ]
    alpha_bdd = Iv.from_frac(9, 20)  # 0.45
    # Verify exact contiguity of partition from 10 to 15
    cnt.check(Fraction(*grid[0]) == Fraction(10, 1), "cover starts at B=10")
    cnt.check(Fraction(*grid[-1]) == Fraction(15, 1), "bounded cover ends at B=15")

    worst_r1 = Iv.from_int(0)
    worst_r2 = Iv.from_int(0)
    for i in range(len(grid) - 1):
        p0, q0 = grid[i]
        p1, q1 = grid[i + 1]
        cnt.check(Fraction(p0, q0) < Fraction(p1, q1), f"strict ordering cell {i}")
        Blo = Iv.from_frac(p0, q0)
        Bhi = Iv.from_frac(p1, q1)
        ok1, ok2, lhs1, rhs1, dlin2, err2 = eval_bounded_cell(Blo, Bhi, alpha_bdd)
        cnt.check(ok1, f"Regime 1 on [{p0}/{q0}, {p1}/{q1}]")
        cnt.check(ok2, f"Regime 2 on [{p0}/{q0}, {p1}/{q1}]")
        r1 = rhs1 / lhs1
        r2 = err2 / dlin2
        if r1.hi > worst_r1.hi:
            worst_r1 = r1
        if r2.hi > worst_r2.hi:
            worst_r2 = r2

    # Unbounded tail cell [15, +infty)
    B0_tail = Iv.from_int(15)
    alpha_tail = Iv.from_frac(3, 5)  # 0.6
    ok1_t, ok2_t, lhs1_t, rhs1_t, dlin2_t, err2_t = eval_tail_cell(B0_tail, alpha_tail)
    cnt.check(ok1_t, "Regime 1 on unbounded tail [15, +infty)")
    cnt.check(ok2_t, "Regime 2 on unbounded tail [15, +infty)")
    r1_t = rhs1_t / lhs1_t
    r2_t = err2_t / dlin2_t

    print(f"  Bounded cover [10, 15]: 11/11 cells CERTIFIED (alpha = 9/20)")
    print(f"    max Regime-1 ratio (rhs/lhs) = {worst_r1.format_dec(6)} < 1")
    print(f"    max Regime-2 ratio (err/lin) = {worst_r2.format_dec(6)} < 1")
    print(f"  Unbounded tail [15, +infty): CERTIFIED (alpha = 3/5)")
    print(f"    Regime-1 ratio (rhs/lhs)     = {r1_t.format_dec(6)} < 1")
    print(f"    Regime-2 ratio (err/lin)     = {r2_t.format_dec(6)} < 1")


def verify_theorem4(cnt: Counter) -> None:
    """Theorem 4: Universal all-B lower bound on J_0(B) and large-loss exclusion."""
    print("[Theorem 4] Universal all-B lower bound on J_0(B) and large-loss exclusion")
    # Constant C_J = 2 * sqrt(2) * ||q_tilde||_L2 = sqrt(2 - 8/pi^2)
    C_J = TWO * SQRT2 * Q_L2
    cnt.check(C_J.hi < Iv.from_frac(11, 10).lo, "2*sqrt(2)*||q_tilde||_L2 < 11/10")

    # Verify J0_lb(B) > 0 and explicit A_max(B) = C_J / J0_lb(B) at representative B across (0, infty)
    pi_34 = PI.root4().cube()  # pi^(3/4)
    six_pi = SIX * PI
    sixteen = Iv.from_int(16)
    samples = [
        (1, 20),
        (1, 5),
        (1, 2),
        (1, 1),
        (5, 4),
        (4, 1),
        (10, 1),
    ]
    for p, q in samples:
        B_iv = Iv.from_frac(p, q)
        nu_min = FOUR * B_iv / (pi_34 * B_iv + six_pi)
        J0_lb = B_iv / (sixteen * (ONE + B_iv / (TWO * nu_min.sqrt())).sq())
        A_max = C_J / J0_lb
        cnt.check(nu_min.lo > 0 and J0_lb.lo > 0 and A_max.lo > 0, f"Theorem 4 positivity at B={p}/{q}")
        print(f"  B = {p}/{q:2d}: J0(B) >= {J0_lb.format_dec(8)}, excluded for A > {A_max.format_dec(4)}")
    print(f"  Universal numerator 2*sqrt(2)*||q_tilde||_L2 = {C_J.format_dec(10)} < 11/10")


def verify_negative_controls(cnt: Counter) -> None:
    """Adversarial negative controls: false/over-aggressive claims must be REJECTED."""
    print("[Negative Controls] Verifying 8 adversarial false claims fail closed")

    # NC1: Theorem 3 bounded cell fails at B in [5, 6]
    ok1, ok2, _, _, _, _ = eval_bounded_cell(Iv.from_int(5), Iv.from_int(6), Iv.from_frac(9, 20))
    cnt.neg_check(ok1 and ok2, "NC1: [5, 6] must not pass Theorem 3")

    # NC2: Theorem 3 unbounded tail fails at B0 = 12 with alpha = 3/5
    ok1_t, ok2_t, _, _, _, _ = eval_tail_cell(Iv.from_int(12), Iv.from_frac(3, 5))
    cnt.neg_check(ok1_t and ok2_t, "NC2: tail [12, inf) must not pass Theorem 3")

    # NC3: Theorem 2 hypothesis M_lin(B) < S0/4 fails at B = 3
    B3 = Iv.from_int(3)
    M_lin_3 = HALF / (ELL.sq() + B3.sq()).sqrt() + INV_PI / (ELL.sq() + TWO * B3.sq()).sqrt()
    cnt.neg_check(M_lin_3.hi < (S0 / FOUR).lo, "NC3: M_lin(3) < S0/4 must fail")

    # NC4: False bound |Delta_r(k)| <= k/(1+r^2) fails at k=2, r=10
    k_nc, r_nc = 2, Fraction(10, 1)
    lhs_nc = k_nc * k_nc * (k_nc * k_nc * r_nc * r_nc + 1)
    false_rhs = (k_nc ** 2) * (r_nc * r_nc + k_nc * k_nc)
    cnt.neg_check(lhs_nc <= false_rhs, "NC4: false O(k) bound on |Delta_r(k)| must fail")

    # NC5: False bound A_k + B_k >= 3*B fails at k=2, r=1, c=0
    diff_nc5 = (2 * 2 + 2 * 1) * (1 + 1) - 3 * 1 * (1 + 4)
    cnt.neg_check(diff_nc5 >= 0, "NC5: false A_2 + B_2 >= 3B must fail at r=1")

    # NC6: False claim alpha_c^2 + alpha_s^2 >= 1 fails at A=1, B=10
    A_q, B_q, ell_q = Fraction(1, 1), Fraction(10, 1), Fraction(17, 10)
    num_sq = (ell_q * B_q) ** 2 + (B_q * B_q + A_q * (ell_q + A_q)) ** 2
    den = (ell_q + A_q) ** 2 + B_q * B_q
    cnt.neg_check(num_sq >= den * den, "NC6: false alpha_c^2 + alpha_s^2 >= 1 must fail")

    # NC7: False bound C_J < 1 fails (true value is ~1.0906)
    C_J = TWO * SQRT2 * Q_L2
    cnt.neg_check(C_J.hi < ONE.lo, "NC7: false 2*sqrt(2)*||q_tilde||_L2 < 1 must fail")

    # NC8: False claim that Regime 1 passes with too-large alpha = 2 on [10, 11]
    ok1_8, _, _, _, _, _ = eval_bounded_cell(Iv.from_int(10), Iv.from_int(11), Iv.from_int(2))
    cnt.neg_check(ok1_8, "NC8: Regime 1 with alpha=2 on [10, 11] must fail")

    print(f"  All {cnt.neg_passed}/8 adversarial negative controls properly rejected.")


def main() -> None:
    cnt = Counter()
    print("=== PC-91245 Exact Zero-Float Certificate Verifier ===")
    verify_theorem1(cnt)
    verify_theorem2(cnt)
    verify_theorem3(cnt)
    verify_theorem4(cnt)
    verify_negative_controls(cnt)
    print(f"=== SUMMARY: {cnt.passed} exact checks PASSED, {cnt.neg_passed} negative controls PASSED ===")


if __name__ == "__main__":
    main()
