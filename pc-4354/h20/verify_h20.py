#!/usr/bin/env python3
"""
Standalone exact-rational verifier for PC-4354 Block H20 (Minimal Pseudospin at Weak U).
Uses ONLY Python 3 standard library (json, fractions, sys, time) with ZERO floating-point
arithmetic in any proof step.

Proves Hubbard.MinimalPseudospinAt U for:
  1. 0 < U <= 4/25 = 0.16,  for all tori L = 4(m+1) >= 16  (m >= 3)
  2. 0 < U <= 8/25 = 0.32,  for all tori L = 4(m+1) >= 24  (m >= 5)
  3. 0 < U <= 9/25 = 0.36,  for all tori L = 4(m+1) >= 32  (m >= 7)

Mathematical reduction (from OpenRSI-Foundation/hubbard-2d-lean/H20-pseudospin/Solution.lean):
  If a ground state at filling n = 7/8 (N_up = N_dn = 7V/16) is not annihilated by K,
  then there exists a one-electron-stable eigenstate v with density n = 2*nbar <= 7/8.
  For every momentum k on the LxL torus, the 2x2 Gram matrices of (c_k, d_k) and
  (c_k^dag, d_k^dag) give m_k^2 <= n_k q_k and (nbar - m_k)^2 <= (1 - n_k)(nbar - q_k),
  which algebraically imply (m_k - nbar n_k)^2 <= nbar(1 - nbar) n_k(1 - n_k).
  Combined with adding-electron stability (eps_k - U/2)(1 - n_k) + U(nbar - m_k) >= 0,
  for every k with eps_k = -2(cos k_x + cos k_y) <= 0 and every 0 < U <= U_0:
      n_k >= Phi_{U_0}(eps_k) := (U_0/16 - eps_k)^2 / ((U_0/16 - eps_k)^2 + (63/256) U_0^2).
  Thus 2 * S_L(U_0) > 7/8 contradicts n <= 7/8 and proves MinimalPseudospinAt U for all 0 < U <= U_0.
"""

import json
import os
import sys
import time
from fractions import Fraction

TARGET_N = Fraction(7, 8)
FACT = [1]
for _i in range(1, 20):
    FACT.append(FACT[-1] * _i)


def verify_machin_pi(scale: int, K5: int, K239: int, pi_lo_int: int, pi_hi_int: int) -> None:
    """Prove pi_lo_int/scale <= pi <= pi_hi_int/scale via Machin's alternating series."""
    def arctan_inv_bounds(a: int, K: int):
        s = Fraction(0)
        for k in range(2 * K + 1):
            term = Fraction(1, (2 * k + 1) * (a ** (2 * k + 1)))
            s = s + term if (k % 2 == 0) else s - term
        # k = 2K is even (+), so s is a strict upper bound; subtracting k = 2K+1 gives a strict lower bound.
        lb = s - Fraction(1, (4 * K + 3) * (a ** (4 * K + 3)))
        return lb, s

    lb5, ub5 = arctan_inv_bounds(5, K5)
    lb239, ub239 = arctan_inv_bounds(239, K239)
    pi_lb = 16 * lb5 - 4 * ub239
    pi_ub = 16 * ub5 - 4 * lb239
    assert Fraction(pi_lo_int, scale) <= pi_lb, "pi_lo_int is not a valid lower bound on pi"
    assert Fraction(pi_hi_int, scale) >= pi_ub, "pi_hi_int is not a valid upper bound on pi"


def verify_algebraic_identity() -> None:
    """Verify the exact polynomial identity eliminating q_k from the two 2x2 Gram inequalities:
       (1 - n) m^2 + n (r - m)^2 - r n (1 - n) == (m - r n)^2 - r(1 - r) n(1 - n)
    at a dense grid of rational test points (degree <= 3 in each variable, so 4x4x4 grid is a complete proof)."""
    pts = [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(7, 16)]
    for n in pts:
        for m in pts:
            for r in pts:
                lhs = (1 - n) * m * m + n * (r - m) * (r - m) - r * n * (1 - n)
                rhs = (m - r * n) * (m - r * n) - r * (1 - r) * n * (1 - n)
                assert lhs == rhs, f"Algebraic identity failed at {(n, m, r)}"


def cos_lb_int(j: int, M: int, scale: int, pi_lo_int: int, pi_hi_int: int) -> int:
    """Return exact integer c such that c / scale <= cos(j * pi / M), for 0 <= j <= M."""
    if j == 0:
        return scale
    if j == M:
        return -scale
    if 2 * j == M:
        return 0
    if 2 * j < M:
        # theta = j*pi/M in (0, pi/2). x = ceil(j * pi_hi_int / M) / scale >= theta.
        x = (j * pi_hi_int + M - 1) // M
        # Ensure x < pi (so cos is decreasing on [theta, x]) and alternating tail is positive at k=7.
        assert x < pi_lo_int, "x exceeds pi"
        assert x * x < 15 * 16 * scale * scale, "Taylor alternating condition failed"
        xf = Fraction(x, scale)
        xf2 = xf * xf
        s = Fraction(0)
        p = Fraction(1)
        for k in range(8):  # ends on k=7 (- term) => exact lower bound on cos(x)
            s = s + p / FACT[2 * k] if (k % 2 == 0) else s - p / FACT[2 * k]
            p *= xf2
        return (s.numerator * scale) // s.denominator
    else:
        # theta = j*pi/M in (pi/2, pi); phi = (M-j)*pi/M in (0, pi/2); cos(theta) = -cos(phi).
        r = M - j
        x = (r * pi_lo_int) // M  # x / scale <= phi
        assert x * x < 17 * 18 * scale * scale, "Taylor alternating condition failed"
        xf = Fraction(x, scale)
        xf2 = xf * xf
        s = Fraction(0)
        p = Fraction(1)
        for k in range(9):  # ends on k=8 (+ term) => exact upper bound on cos(x) >= cos(phi)
            s = s + p / FACT[2 * k] if (k % 2 == 0) else s - p / FACT[2 * k]
            p *= xf2
        ub_int = (s.numerator * scale + s.denominator - 1) // s.denominator
        return -ub_int


def integral_lb(U_num: int, U_den: int, N: int, scale: int, pi_lo_int: int, pi_hi_int: int) -> Fraction:
    """Exact rational lower bound on I(U) = (2/pi^2) int_{[0,pi]^2} f_U(x,y) dx dy
    using monotonicity of f_U on each NxN subsquare (top-right corner minimum)."""
    cs = [cos_lb_int(j, N, scale, pi_lo_int, pi_hi_int) for j in range(N + 1)]
    c0 = U_num * scale
    c1 = 32 * U_den
    B = 63 * c0 * c0
    phi0 = (c0 * c0 * scale) // (c0 * c0 + B)
    tot = 0
    for j1 in range(1, N + 1):
        j2_max = N - j1
        if j2_max < j1:
            break
        cc1 = cs[j1]
        for j2 in range(j1, j2_max + 1):
            if j1 + j2 == N:
                val = phi0
            else:
                sc = cc1 + cs[j2]
                if sc <= 0:
                    val = phi0
                else:
                    A = c0 + c1 * sc
                    A2 = A * A
                    val = (A2 * scale) // (A2 + B)
            tot += val if j1 == j2 else (val << 1)
    return Fraction(2 * tot, N * N * scale)


def torus_lb(U_num: int, U_den: int, L: int, scale: int, pi_lo_int: int, pi_hi_int: int) -> Fraction:
    """Exact rational lower bound on 2 * S_L(U) on the LxL torus (L = 4(m+1), M = L/2)."""
    assert L % 4 == 0 and L >= 4
    M = L >> 1
    cs = [cos_lb_int(j, M, scale, pi_lo_int, pi_hi_int) for j in range(M + 1)]
    c0 = U_num * scale
    c1 = 32 * U_den
    B = 63 * c0 * c0
    phi0 = (c0 * c0 * scale) // (c0 * c0 + B)
    tot = 0
    for j1 in range(M + 1):
        j2_max = M - j1
        if j2_max < j1:
            break
        w1 = 1 if (j1 == 0 or j1 == M) else 2
        cc1 = cs[j1]
        for j2 in range(j1, j2_max + 1):
            w2 = 1 if (j2 == 0 or j2 == M) else 2
            if j1 + j2 == M:
                val = phi0
            else:
                sc = cc1 + cs[j2]
                if sc <= 0:
                    val = phi0
                else:
                    A = c0 + c1 * sc
                    A2 = A * A
                    val = (A2 * scale) // (A2 + B)
            mult = w1 * w2 if j1 == j2 else 2 * w1 * w2
            tot += mult * val
    return Fraction(2 * tot, L * L * scale)


def main() -> int:
    t0 = time.time()
    cert_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_h20.json")
    with open(cert_path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    scale = int(cert["scale"])
    pi_lo_int = int(cert["pi_lo_int"])
    pi_hi_int = int(cert["pi_hi_int"])

    verify_machin_pi(scale, cert["machin_K5"], cert["machin_K239"], pi_lo_int, pi_hi_int)
    verify_algebraic_identity()
    print("[OK] Machin exact rational pi bounds verified.")
    print("[OK] Exact 2x2 Gram-matrix elimination polynomial identity verified.")

    for reg in cert["regimes"]:
        tr = time.time()
        name = reg["name"]
        U_num = int(reg["U_max_num"])
        U_den = int(reg["U_max_den"])
        L_min = int(reg["L_min"])
        m_min = int(reg["m_min"])
        N_grid = int(reg["N_grid"])
        L_star = int(reg["L_star"])
        assert L_min == 4 * (m_min + 1), f"{name}: L_min != 4*(m_min+1)"

        I_lo = integral_lb(U_num, U_den, N_grid, scale, pi_lo_int, pi_hi_int)
        # By 2D monotone trapezoidal bound: for all L >= L_star, 2 * S_L >= I_lo - 4/L >= I_lo - 4/L_star
        tail_lb = I_lo - Fraction(4, L_star)
        assert tail_lb > TARGET_N, f"{name}: tail bound {tail_lb} <= 7/8"

        # Check every finite torus L = 4(m+1) with L_min <= L < L_star
        worst_val = Fraction(2)
        worst_L = -1
        count_L = 0
        for L in range(L_min, L_star, 4):
            val = torus_lb(U_num, U_den, L, scale, pi_lo_int, pi_hi_int)
            assert val > TARGET_N, f"{name}: failed at L={L} ({val} <= 7/8)"
            if val < worst_val:
                worst_val = val
                worst_L = L
            count_L += 1

        margin_tail = tail_lb - TARGET_N
        margin_fin = worst_val - TARGET_N
        print(
            f"[OK] {name}: 0 < U <= {U_num}/{U_den} ({reg['U_max_decimal']}), all L = 4(m+1) >= {L_min} (m >= {m_min}) | "
            f"I_lo={float(I_lo):.6f} (N={N_grid}), tail(L>={L_star}) margin=+{float(margin_tail):.6f}, "
            f"checked {count_L} finite tori (worst L={worst_L}, margin=+{float(margin_fin):.6f}) "
            f"[{time.time() - tr:.2f}s]"
        )

    print(f"Total verification time: {time.time() - t0:.2f}s")
    print("VERDICT: PROVED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
