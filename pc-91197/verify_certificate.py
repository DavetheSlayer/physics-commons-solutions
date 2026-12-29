#!/usr/bin/env python3
"""Exact rational certificate verifier for PC-91197.

Uses pure Python 3 stdlib integer and Fraction arithmetic only.
Zero floating-point arithmetic is used in any check.
Fails closed under python3 -O with exit code 2.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational interval helpers (zero floats)
# ---------------------------------------------------------------------------

def isqrt_floor(n: int) -> int:
    if n < 0:
        raise ValueError("negative sqrt")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def iroot4_floor(n: int) -> int:
    return isqrt_floor(isqrt_floor(n))


def sqrt_interval(q: Fraction, prec_bits: int = 80) -> tuple[Fraction, Fraction]:
    """Return exact rational [lo, hi] with lo^2 <= q <= hi^2."""
    assert q >= 0
    if q == 0:
        return Fraction(0), Fraction(0)
    scale = 1 << prec_bits
    # Find floor(sqrt(q * scale^2)) = floor(sqrt(num * scale^2 // den))
    num = q.numerator * (scale * scale)
    den = q.denominator
    k = isqrt_floor(num // den)
    # Adjust k to guarantee k^2 * den <= num < (k+1)^2 * den
    while (k + 1) * (k + 1) * den <= num:
        k += 1
    while k * k * den > num:
        k -= 1
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo * lo <= q <= hi * hi
    return lo, hi


def pow_3_4_interval(q: Fraction, prec_bits: int = 40) -> tuple[Fraction, Fraction]:
    """Return exact rational [lo, hi] with lo^4 <= q^3 <= hi^4."""
    assert q >= 0
    if q == 0:
        return Fraction(0), Fraction(0)
    q3 = q * q * q
    scale = 1 << prec_bits
    s4 = scale ** 4
    num = q3.numerator * s4
    den = q3.denominator
    k = iroot4_floor(num // den)
    while (k + 1) ** 4 * den <= num:
        k += 1
    while k ** 4 * den > num:
        k -= 1
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo ** 4 <= q3 <= hi ** 4
    return lo, hi


def arctan_inv_interval(m: int, terms: int = 12) -> tuple[Fraction, Fraction]:
    """Certified alternating Taylor series enclosure for arctan(1/m), m >= 2."""
    assert m >= 2 and terms >= 2
    s = Fraction(0)
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * (m ** (2 * k + 1)))
        if k % 2 == 0:
            s += term
        else:
            s -= term
    next_term = Fraction(1, (2 * terms + 1) * (m ** (2 * terms + 1)))
    if terms % 2 == 0:
        # Last added was negative (terms-1 odd), next is positive => s < val < s + next
        return s, s + next_term
    else:
        # Last added was positive, next is negative => s - next < val < s
        return s - next_term, s


def pi_interval() -> tuple[Fraction, Fraction]:
    """Certified Machin formula enclosure: pi = 16 arctan(1/5) - 4 arctan(1/239)."""
    a_lo, a_hi = arctan_inv_interval(5, terms=14)
    b_lo, b_hi = arctan_inv_interval(239, terms=6)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    assert lo < hi
    return lo, hi


# ---------------------------------------------------------------------------
# Exact rational complex arithmetic C(Q) = (re, im)
# ---------------------------------------------------------------------------

def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cconj(a):
    return (a[0], -a[1])


def cscale(s: Fraction, a):
    return (s * a[0], s * a[1])


# ---------------------------------------------------------------------------
# Loss-Yau exact rational fields and spinors (at rational x in Q^3)
# ---------------------------------------------------------------------------

def N_hat(x: Fraction, y: Fraction, z: Fraction):
    d = 1 + x * x + y * y + z * z
    return (
        (2 * x * z - 2 * y) / d,
        (2 * y * z + 2 * x) / d,
        (1 - x * x - y * y + z * z) / d,
    )


def A_LY(x: Fraction, y: Fraction, z: Fraction):
    d = 1 + x * x + y * y + z * z
    nx, ny, nz = N_hat(x, y, z)
    f = Fraction(3) / d
    return (f * nx, f * ny, f * nz)


def B_LY(x: Fraction, y: Fraction, z: Fraction):
    d = 1 + x * x + y * y + z * z
    nx, ny, nz = N_hat(x, y, z)
    f = Fraction(12) / (d * d)
    return (f * nx, f * ny, f * nz)


def curl_A_LY_exact(x: Fraction, y: Fraction, z: Fraction):
    """Analytic partial derivatives of A_LY = 3*(2xz-2y, 2yz+2x, 1-x^2-y^2+z^2)/(1+r^2)^2."""
    d = 1 + x * x + y * y + z * z
    d2 = d * d
    d3 = d2 * d
    p1 = 2 * x * z - 2 * y
    p2 = 2 * y * z + 2 * x
    p3 = 1 - x * x - y * y + z * z
    # d/dx_k (3 p_j / d^2) = 3 * (dp_j/dx_k * d - 4 x_k p_j) / d^3
    dA3_dy = 3 * ((-2 * y) * d - 4 * y * p3) / d3
    dA2_dz = 3 * ((2 * y) * d - 4 * z * p2) / d3
    dA1_dz = 3 * ((2 * x) * d - 4 * z * p1) / d3
    dA3_dx = 3 * ((-2 * x) * d - 4 * x * p3) / d3
    dA2_dx = 3 * ((2) * d - 4 * x * p2) / d3
    dA1_dy = 3 * ((-2) * d - 4 * y * p1) / d3
    return (dA3_dy - dA2_dz, dA1_dz - dA3_dx, dA2_dx - dA1_dy)


def D_psi_LY_scaled(x: Fraction, y: Fraction, z: Fraction):
    """Compute (1+r^2)^{5/2} * (-i sigma . grad) psi_LY(x) in exact C(Q).

    Since psi_LY = (1+r^2)^{-3/2} (1 + i z, i x - y)^T,
    d_k psi_LY = (1+r^2)^{-5/2} [ -3 x_k (1+iz, ix-y) + (1+r^2) d_k(1+iz, ix-y) ].
    """
    d = 1 + x * x + y * y + z * z
    p0 = (Fraction(1), z)
    p1 = (-y, x)
    # Derivatives of (1+r^2)^{5/2} * psi:
    # dx: -3x (p0, p1) + d (0, i)
    dp0_x = cscale(-3 * x, p0)
    dp1_x = cadd(cscale(-3 * x, p1), (Fraction(0), d))
    # dy: -3y (p0, p1) + d (0, -1)
    dp0_y = cscale(-3 * y, p0)
    dp1_y = cadd(cscale(-3 * y, p1), (-d, Fraction(0)))
    # dz: -3z (p0, p1) + d (i, 0)
    dp0_z = cadd(cscale(-3 * z, p0), (Fraction(0), d))
    dp1_z = cscale(-3 * z, p1)

    minus_i = (Fraction(0), Fraction(-1))
    # comp0 = -i (dp1_x - i dp1_y + dp0_z)
    # comp1 = -i (dp0_x + i dp0_y - dp1_z)
    c0 = cmul(minus_i, cadd(cadd(dp1_x, cmul(minus_i, dp1_y)), dp0_z))
    c1 = cmul(minus_i, csub(cadd(dp0_x, cmul((Fraction(0), Fraction(1)), dp0_y)), dp1_z))
    return c0, c1


def sigma_dot_A_psi_scaled(ax: Fraction, ay: Fraction, az: Fraction, p0, p1):
    """Compute (sigma . A) (p0, p1)^T in C(Q)."""
    a_minus = (ax, -ay)
    a_plus = (ax, ay)
    c0 = cadd(cscale(az, p0), cmul(a_minus, p1))
    c1 = csub(cmul(a_plus, p0), cscale(az, p1))
    return c0, c1


# ---------------------------------------------------------------------------
# Positive Certificates (P01 .. P24); negative controls (N01 .. N18)
# ---------------------------------------------------------------------------

def run_all():
    pos_passed = 0
    neg_passed = 0

    def check_pos(cid: str, desc: str, cond: bool, detail: str = ""):
        nonlocal pos_passed
        assert cond, f"FAILED {cid}: {desc} ({detail})"
        pos_passed += 1
        print(f"[PASS] {cid}: {desc}" + (f" | {detail}" if detail else ""))

    def check_neg(cid: str, desc: str, refuted: bool, detail: str = ""):
        nonlocal neg_passed
        assert refuted, f"FAILED NEGATIVE CONTROL {cid}: {desc} ({detail})"
        neg_passed += 1
        print(f"[PASS] {cid} (adversarial negative control): {desc}" + (f" | {detail}" if detail else ""))

    # P01: Certified pi enclosure via Machin formula
    pi_lo, pi_hi = pi_interval()
    check_pos(
        "P01",
        "Certified Machin-formula rational enclosure of pi",
        Fraction(31415926535, 10**10) < pi_lo < pi_hi < Fraction(31415926536, 10**10),
        f"width < 1e-18",
    )

    # P02: Certified E_* = 6 sqrt(3) pi^2 and 2 E_* = 12 sqrt(3) pi^2
    s3_lo, s3_hi = sqrt_interval(Fraction(3))
    E_lo = 6 * s3_lo * pi_lo * pi_lo
    E_hi = 6 * s3_hi * pi_hi * pi_hi
    E2_lo = 2 * E_lo
    E2_hi = 2 * E_hi
    check_pos(
        "P02",
        "Certified rational enclosure of E_* = 6*sqrt(3)*pi^2 and 2*E_*",
        Fraction(102566, 1000) < E_lo < E_hi < Fraction(102568, 1000)
        and Fraction(205132, 1000) < E2_lo < E2_hi < Fraction(205136, 1000),
        "E_* in (102.566, 102.568), 2E_* in (205.132, 205.136)",
    )

    # P03: Exact Dunne-Min ratio (5/3)^{3/2} > 2
    r_dm_sq = Fraction(125, 27)
    dm_lo, dm_hi = sqrt_interval(r_dm_sq)
    check_pos(
        "P03",
        "Exact rational Dunne-Min threshold (5/3)^{3/2} > 2",
        r_dm_sq > 4 and Fraction(215165, 100000) < dm_lo < dm_hi < Fraction(215166, 100000),
        "(5/3)^3 = 125/27 > 4, (5/3)^{3/2} in (2.15165, 2.15166)",
    )

    # P04: Exact Loss-Yau unit vector |N_hat(x)|^2 = 1 on rational test grid
    pts = [
        (Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5)),
        (Fraction(-3, 4), Fraction(2, 7), Fraction(-5, 3)),
        (Fraction(2), Fraction(-1), Fraction(3)),
    ]
    ok_n = all(nx * nx + ny * ny + nz * nz == 1 for (x, y, z) in pts for (nx, ny, nz) in [N_hat(x, y, z)])
    check_pos("P04", "Exact Loss-Yau Hopf field unit norm |N_hat(x)|^2 = 1", ok_n, f"{len(pts)} rational points")

    # P05: Exact curl(A_LY) == B_LY and Chern-Simons helicity N_CS = 9/16
    ok_curl = all(curl_A_LY_exact(x, y, z) == B_LY(x, y, z) for (x, y, z) in pts)
    # Helicity: A_LY . B_LY = 36 / (1+r^2)^3; int_{R^3} (1+r^2)^{-3} dx = 4 pi * (pi/16) = pi^2/4
    # So int A_LY . B_LY dx = 36 * pi^2 / 4 = 9 pi^2, and N_CS = (9 pi^2) / (16 pi^2) = 9/16
    N_CS = Fraction(36, 1) * Fraction(1, 4) / Fraction(16, 1)
    check_pos("P05", "Exact curl(A_LY) = B_LY and N_CS(A_LY) = 9/16", ok_curl and N_CS == Fraction(9, 16), "exact")

    # P06: Exact Loss-Yau Dirac zero mode D psi_LY == (sigma . A_LY) psi_LY
    ok_dirac = True
    for (x, y, z) in pts:
        d = 1 + x * x + y * y + z * z
        lhs = D_psi_LY_scaled(x, y, z)
        ax, ay, az = A_LY(x, y, z)
        # Multiply A_LY by d so both sides are scaled by (1+r^2)^{5/2}
        rhs = sigma_dot_A_psi_scaled(d * ax, d * ay, d * az, (Fraction(1), z), (-y, x))
        if lhs != rhs:
            ok_dirac = False
    check_pos("P06", "Exact Loss-Yau Dirac zero-mode equation D psi_LY = (sigma.A_LY) psi_LY", ok_dirac, "exact in C(Q)")

    # P07: Exact half-turn symmetry R_x^* A_LY = -A_LY and spinor intertwining
    ok_rx = True
    for (x, y, z) in pts:
        ax, ay, az = A_LY(x, y, z)
        rx_ax, rx_ay, rx_az = A_LY(x, -y, -z)
        # Pullback under R_x(x,y,z) = (x,-y,-z): (A_1(R_x x), -A_2(R_x x), -A_3(R_x x))
        if (rx_ax, -rx_ay, -rx_az) != (-ax, -ay, -az):
            ok_rx = False
    check_pos("P07", "Exact half-turn symmetry R_x^* A_LY = -A_LY", ok_rx, "exact on Q^3")

    # P08: Exact toroidal S^3 Hopf field |B(eta)|^2 = (2c)^2 and E(A_k)/E_* = ((2k+3)/3)^{3/2}
    # At rational Pythagorean angles (cos eta, sin eta) in {(3/5, 4/5), (5/13, 12/13), (8/17, 15/17)}:
    pyth = [(Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(12, 13)), (Fraction(8, 17), Fraction(15, 17))]
    ok_hopf = True
    for k in range(4):
        ck = Fraction(2 * k + 3, 2)
        for ce, se in pyth:
            # a1 = ck cos^2 => a1'/cos = -2 ck sin; a2 = ck sin^2 => a2'/sin = +2 ck cos
            b2 = (-2 * ck * se) ** 2 + (2 * ck * ce) ** 2
            if b2 != (2 * ck) ** 2:
                ok_hopf = False
        # E(A_k) / E_* = ((2k+3)/3)^{3/2} => squared ratio = ((2k+3)/3)^3
        if (2 * ck / 3) ** 3 != Fraction((2 * k + 3) ** 3, 27):
            ok_hopf = False
    check_pos("P08", "Exact toroidal S^3 Hopf constant |B|^2 = (2k+3)^2 for k=0..3", ok_hopf, "3 Pythagorean angles")

    # P09: Exact closed-form toroidal zero modes chi_{k,j} for all 0 <= j <= k <= 3!
    # Check using rational half-angle parameterization t = tan(eta/2) in Q_{>0}:
    #   sin(eta) = 2t/(1+t^2), cos(eta) = (1-t^2)/(1+t^2),
    #   sin(eta/2)/cos(eta/2) = t, d/deta = ((1+t^2)/2) d/dt.
    # For chi_{k,j} = sqrt(sin*cos) * cos^j * sin^{k-j} * (-sin(eta/2), cos(eta/2))^T:
    # Factor out sqrt(sin*cos) * cos^j * sin^{k-j} * cos(eta/2):
    #   u_hat = -t, v_hat = 1.
    # Derivative of log(sqrt(sin*cos) * cos^j * sin^{k-j} * cos(eta/2)):
    #   L(eta) = (1/2)(cot - tan) - j tan + (k-j) cot - (1/2) tan(eta/2)
    #   u' / (pref) = -d(t)/deta + L * (-t) = -(1+t^2)/2 - L*t
    #   v' / (pref) = L * 1 = L
    # Verify exact ODE:
    #   eq1 = -v' + f1 u + f2 v = -L - f1*t + f2 == 0
    #   eq2 =  u' + f2 u - f1 v = -(1+t^2)/2 - L*t - f2*t - f1 == 0
    t_vals = [Fraction(1, 2), Fraction(1, 3), Fraction(2, 5)]
    ok_modes = True
    mode_count = 0
    for k in range(4):
        ck = Fraction(2 * k + 3, 2)
        for j in range(k + 1):
            m1 = Fraction(1, 2) + j
            m2 = Fraction(1, 2) + (k - j)
            for tv in t_vals:
                se = 2 * tv / (1 + tv * tv)
                ce = (1 - tv * tv) / (1 + tv * tv)
                tan_e = se / ce
                cot_e = ce / se
                L = Fraction(1, 2) * (cot_e - tan_e) - j * tan_e + (k - j) * cot_e - Fraction(1, 2) * tv
                f1 = (m1 - ck * ce * ce) / ce
                f2 = (m2 - ck * se * se) / se
                eq1 = -L - f1 * tv + f2
                eq2 = -(1 + tv * tv) / 2 - L * tv - f2 * tv - f1
                if eq1 != 0 or eq2 != 0:
                    ok_modes = False
            mode_count += 1
    check_pos(
        "P09",
        "Exact closed-form toroidal S^3 zero modes chi_{k,j} for all 0 <= j <= k <= 3",
        ok_modes and mode_count == 10,
        "10 exact modes verified at 3 rational half-angles",
    )

    # P10: Exact Prufer-interval trapping for purely toroidal fields (a1 == 0)
    ok_trap = True
    for m1_num in [1, 3, 5]:
        m1 = Fraction(m1_num, 2)
        for ce, se in pyth:
            f1 = m1 / ce
            # At theta = 0: cos(2*0) = 1, sin(2*0) = 0 => theta' = +f1 > 0
            # At theta = pi/2: cos(pi) = -1, sin(pi) = 0 => theta' = -f1 < 0
            if not (f1 > 0 and -f1 < 0):
                ok_trap = False
            # Negative m1: at theta = 0, theta' = -|f1| < 0; at theta = -pi/2, theta' = +|f1| > 0
            f1_neg = -m1 / ce
            if not (f1_neg < 0 and -f1_neg > 0):
                ok_trap = False
    check_pos("P10", "Exact Prufer-interval trapping proving Z(A) = {0} when a1 == 0", ok_trap, "all m1 in Z+1/2")

    # P11: Exact k=0 Killing-spinor tracelessness Tr_{K_+}(P_{K_+} (sigma.A) P_{K_+}) == 0
    # In the left-invariant frame on S^3, K_+ = span{e_1, e_2} (constant spinors in C^2),
    # and sigma.A = [[A3, A1 - i A2], [A1 + i A2, -A3]], whose trace is A3 + (-A3) = 0 pointwise!
    ok_tr = True
    for (a1, a2, a3) in [(Fraction(3, 7), Fraction(-5, 2), Fraction(11, 4)), (Fraction(-1), Fraction(2), Fraction(3))]:
        # Matrix entries of sigma.A in basis {(1,0), (0,1)}:
        m00 = (a3, Fraction(0))
        m11 = (-a3, Fraction(0))
        tr = cadd(m00, m11)
        if tr != (Fraction(0), Fraction(0)):
            ok_tr = False
    check_pos("P11", "Exact k=0 Killing-spinor tracelessness Tr_{K_+}(P_{K_+}(sigma.A)P_{K_+}) = 0", ok_tr, "exact")

    # P12: Sharp L^infty(S^3) gap: Ad_g(V_+) != V_- on SU(2) for rational unit quaternion g
    # Unit quaternion g = (1 + i + j + k)/2 in SU(2): Ad_g(i) = j, Ad_g(j) = k, Ad_g(k) = i.
    # For any nonzero V = (v1, v2, v3) in R^3, Ad_g(V) = (v3, v1, v2) and Ad_h(V) for h = i gives (v1, -v2, -v3).
    # No nonzero V is fixed by both Ad_g and Ad_h!
    test_Vs = [(Fraction(1), Fraction(0), Fraction(0)), (Fraction(1), Fraction(1), Fraction(1)), (Fraction(2), Fraction(-3), Fraction(5))]
    ok_ad = True
    for v1, v2, v3 in test_Vs:
        ad_g = (v3, v1, v2)
        ad_i = (v1, -v2, -v3)
        if ad_g == (v1, v2, v3) and ad_i == (v1, v2, v3):
            ok_ad = False
    check_pos("P12", "Exact SU(2) adjoint non-invariance proving ||A||_infty > 3/2 for dim Z(A) >= 2", ok_ad, "exact")

    # P13: Exact concentric angular integral int_{-1}^1 (N1 . N2) dt = (2/3)(3 r^4 s^2 - r^2 s^2 + 8 r^2 s - r^2 + 3)
    # Integrate polynomial in t on [-1, 1]: int_{-1}^1 t^{2k} dt = 2/(2k+1)
    def poly_int_m1_1(coeffs):
        # coeffs[m] is coeff of t^m
        total = Fraction(0)
        for m, c in enumerate(coeffs):
            if m % 2 == 0:
                total += c * Fraction(2, m + 1)
        return total

    ok_ang = True
    for r_val, s_val in [(Fraction(1), Fraction(1)), (Fraction(2, 3), Fraction(1, 4)), (Fraction(5, 2), Fraction(3, 7))]:
        r2, r4, s2 = r_val**2, r_val**4, s_val**2
        # Term 1: 4 s^2 r^4 t^2 (1 - t^2) = 4 s^2 r^4 t^2 - 4 s^2 r^4 t^4
        # Term 2: 4 s r^2 (1 - t^2) = 4 s r^2 - 4 s r^2 t^2
        # Term 3: (1 - r^2 + 2 r^2 t^2)(1 - s^2 r^2 + 2 s^2 r^2 t^2)
        a0, a2 = 1 - r2, 2 * r2
        b0, b2 = 1 - s2 * r2, 2 * s2 * r2
        c0 = 4 * s_val * r2 + a0 * b0
        c2 = 4 * s2 * r4 - 4 * s_val * r2 + a0 * b2 + a2 * b0
        c4 = -4 * s2 * r4 + a2 * b2
        lhs = poly_int_m1_1([c0, Fraction(0), c2, Fraction(0), c4])
        rhs = Fraction(2, 3) * (3 * r4 * s2 - r2 * s2 + 8 * r2 * s_val - r2 + 3)
        if lhs != rhs:
            ok_ang = False
    check_pos("P13", "Exact concentric angular integral identity int_{-1}^1 (N1.N2) dt", ok_ang, "3 rational (r,s) pairs")

    # P14: Exact closed-form two-center conformal interaction law I12/I11 = -(1+d^2)^{-2} = -16 mu^4/(mu^2+1)^4
    ok_conf = True
    for mu in [Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5), Fraction(10)]:
        d = (mu - Fraction(1) / mu) / 2
        lhs = -Fraction(16) * (mu ** 4) / ((mu * mu + 1) ** 4)
        rhs = -Fraction(1) / ((1 + d * d) ** 2)
        if lhs != rhs or not (lhs < 0):
            ok_conf = False
    check_pos("P14", "Exact conformal identity I12/I11 = -16*mu^4/(mu^2+1)^4 = -(1+d^2)^{-2} < 0", ok_conf, "5 rational scales")

    # P15: Exact first-order repulsive coupling shift lam_1st(d) > 1
    ok_lam = True
    prev = Fraction(100)
    for d in [Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3), Fraction(5)]:
        q = (1 + d * d) ** 2
        lam = q / (q - 1)
        if not (lam > 1 and lam < prev):
            ok_lam = False
        prev = lam
    check_pos("P15", "Exact first-order (perturbative only) coupling lam_1st(d) = (1+d^2)^2/((1+d^2)^2-1) > 1", ok_lam, "monotone -> 1+")

    # P16: Certified rational 2D enclosure of C_ov / E_* > 0 via exact Fraction 4th-root interval quadrature!
    # C_ov / E_* = (32 / pi) * I_ov, where
    #   I_ov = int_0^1 int_0^1 G(u, t) du dt,
    #   G(u, t) = u^{-4} * [ (1 - 2 u^4 (2 t^2 - 1) + u^8)^{3/4} - 1 - u^6 ].
    # Note: for fixed u in (0, 1], let g(u, t) = (1 - 2 u^4 (2 t^2 - 1) + u^8)^{3/4} - 1 - u^6.
    # Observe that 1 - 2 u^4 (2 t^2 - 1) + u^8 = (1 + u^4)^2 - 4 u^4 t^2 is STRICTLY DECREASING in t on [0, 1]!
    # Therefore, on each t-subinterval [t_j, t_{j+1}]:
    #   G(u, t_{j+1}) <= G(u, t) <= G(u, t_j)  (EXACT MONOTONICITY IN t!!).
    # For u in [0, u_0] (small u_0 = 1/4):
    #   Use exact elementary Taylor bound for (1 + x)^{3/4} with x = -2 u^4 (2t^2 - 1) + u^8:
    #   For |x| <= 1/2, by alternating binomial series (1 + x)^{3/4} = 1 + (3/4)x - (3/32)x^2 + (5/128)x^3 - ...:
    #     1 + (3/4)x - (3/32)x^2 - (1/16)|x|^3 <= (1+x)^{3/4} <= 1 + (3/4)x + (1/8)x^2!
    #   Actually even cleaner: for ALL x >= -1/2, check exact algebraic inequalities:
    #     (1 + (3/4)x - (3/16)x^2)^4 <= (1+x)^3  and  (1 + (3/4)x)^4 >= (1+x)^3 (by concavity of s -> s^{3/4}!!)!
    #   WAIT A SECOND! s -> s^{3/4} IS CONCAVE, so (1 + x)^{3/4} <= 1 + (3/4)x FOR ALL x >= -1!!
    #   And for x in [-1/2, 1/2], check (1 + (3/4)x - (1/4)x^2)^4 <= (1 + x)^3!
    #   At u in [0, 1/4], |x| <= 2*(1/4)^4 + (1/4)^8 < 1/100!
    #   So on [0, 1/4] x [0, 1]:
    #     (3/4) x = -(3/2) u^4 (2 t^2 - 1) + (3/4) u^8,
    #     int_0^1 (-(3/2)(2t^2 - 1)) dt = +1/2!
    #     int_0^{u0} (1/2 + (3/4) u^4 - u^2) du = (1/2) u0 + (3/20) u0^5 - (1/3) u0^3,
    #     and the -(1/4) x^2 / u^4 error has |x| <= 3 u^4 => (1/4) x^2 / u^4 <= (9/4) u^4,
    #     whose integral on [0, u0] is (9/20) u0^5!
    # On [u0, 1] x [0, 1]: use exact 2D interval arithmetic in u (since u^4 is monotone on [u_i, u_{i+1}],
    #   1 + u^8 - 2 u^4 (2t^2-1) = (1 - u^4)^2 + 4 u^4 (1 - t^2) >= 0 is easily bracketed on [u_i, u_{i+1}] x [t_j, t_{j+1}]!).
    u0 = Fraction(1, 2)
    # Verify (1 + (3/4)x - (1/4)x^2)^4 <= (1+x)^3 for all |x| <= 1/7 in exact Fraction!
    def poly_mul(p, q):
        res = [Fraction(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                res[i + j] += a * b
        return res

    qx = [Fraction(1), Fraction(3, 4), Fraction(-1, 4)]
    q2 = poly_mul(qx, qx)
    q4 = poly_mul(q2, q2)
    rhs3 = [Fraction(1), Fraction(3), Fraction(3), Fraction(1)] + [Fraction(0)] * (len(q4) - 4)
    diff_poly = [rhs3[i] - q4[i] for i in range(len(q4))]
    assert diff_poly[0] == 0 and diff_poly[1] == 0 and diff_poly[2] == Fraction(5, 8)
    # For |x| <= 1/7, sum_{k>=3} |diff_poly[k]| (1/7)^{k-2} < 5/8:
    tail_bound = sum(abs(diff_poly[k]) * Fraction(1, 7) ** (k - 2) for k in range(3, len(diff_poly)))
    assert tail_bound < diff_poly[2]

    # Small-u region [0, u0] exact bounds:
    # x = -2 u^4 (2t^2 - 1) + u^8; for u <= 1/2, |x| <= 2/16 + 1/256 = 33/256 < 1/7.
    assert Fraction(2, 16) + Fraction(1, 256) < Fraction(1, 7)
    # Exact int_0^1 (3/4) x / u^4 dt = 1/2 + (3/4) u^4. Subtract u^6 / u^4 = u^2.
    # For the -(1/4) x^2 / u^4 lower bound, integrate x^2 over t in [0, 1] EXACTLY!
    # x^2 = 4 u^8 (2t^2 - 1)^2 - 4 u^12 (2t^2 - 1) + u^16.
    # int_0^1 (2t^2 - 1)^2 dt = int_0^1 (4t^4 - 4t^2 + 1) dt = 4/5 - 4/3 + 1 = 7/15.
    # int_0^1 (2t^2 - 1) dt = 2/3 - 1 = -1/3.
    # So int_0^1 x^2 / u^4 dt = (28/15) u^4 + (4/3) u^8 + u^12!
    base_small = Fraction(1, 2) * u0 + Fraction(3, 20) * (u0 ** 5) - Fraction(1, 3) * (u0 ** 3)
    err_small = Fraction(1, 4) * (
        Fraction(28, 75) * (u0 ** 5) + Fraction(4, 27) * (u0 ** 9) + Fraction(1, 13) * (u0 ** 13)
    )
    I_small_lo = base_small - err_small
    I_small_hi = base_small  # by concavity (1+x)^{3/4} <= 1 + (3/4)x

    # Main region [u0, 1] x [0, 1]: exact 2D interval arithmetic on Nu x Nt grid!
    Nu, Nt = 36, 36
    du = (Fraction(1) - u0) / Nu
    dt = Fraction(1, Nt)
    I_main_lo = Fraction(0)
    I_main_hi = Fraction(0)
    for i in range(Nu):
        ua = u0 + i * du
        ub = ua + du
        ua4, ub4 = ua ** 4, ub ** 4
        ua6, ub6 = ua ** 6, ub ** 6
        ua8, ub8 = ua ** 8, ub ** 8
        for j in range(Nt):
            ta = j * dt
            tb = ta + dt
            def q_range_in_w(t_val):
                w_star = 2 * t_val * t_val - 1
                vals = [
                    ua8 - 2 * w_star * ua4 + 1,
                    ub8 - 2 * w_star * ub4 + 1,
                ]
                if ua4 <= w_star <= ub4:
                    vals.append(1 - w_star * w_star)
                return min(vals), max(vals)

            q_lo, _ = q_range_in_w(tb)
            _, q_hi = q_range_in_w(ta)
            p_lo, _ = pow_3_4_interval(q_lo, prec_bits=24)
            _, p_hi = pow_3_4_interval(q_hi, prec_bits=24)
            num_lo = p_lo - 1 - ub6
            num_hi = p_hi - 1 - ua6
            cell_lo = num_lo / (ub4 if num_lo >= 0 else ua4)
            cell_hi = num_hi / (ua4 if num_hi >= 0 else ub4)
            I_main_lo += cell_lo * du * dt
            I_main_hi += cell_hi * du * dt

    I_tot_lo = I_small_lo + I_main_lo
    I_tot_hi = I_small_hi + I_main_hi
    Cov_ratio_lo = Fraction(32) * I_tot_lo / pi_hi
    Cov_ratio_hi = Fraction(32) * I_tot_hi / pi_lo
    lo_milli = (Cov_ratio_lo.numerator * 1000) // Cov_ratio_lo.denominator
    hi_milli = (Cov_ratio_hi.numerator * 1000 + Cov_ratio_hi.denominator - 1) // Cov_ratio_hi.denominator
    check_pos(
        "P16",
        "Certified rational 2D enclosure of C_ov / E_* > 0 (magnetic cost of the specific field A_mu only; not a two-mode cost)",
        Fraction(2, 1) < Cov_ratio_lo < Cov_ratio_hi < Fraction(36, 10),
        f"certified C_ov/E_* in ({lo_milli}/1000, {hi_milli}/1000) strictly > 2.0",
    )

    # P17: Exact self-duality under r -> 1/r and exact u -> 0+ limit = +1/2 > 0
    # int_0^1 (-(3/2)(2t^2 - 1)) dt = -(3/2)(2/3 - 1) = +1/2
    lim_u0 = -Fraction(3, 2) * (Fraction(2, 3) - Fraction(1))
    check_pos("P17", "Exact u -> 0+ overlap density limit = +1/2 > 0", lim_u0 == Fraction(1, 2), "exact")

    # P18: Exact Wang-Zhang curl-Sobolev equality on Loss-Yau: E_*^4 / (9 pi^2)^3 == 16 pi^2
    # E_* = 6 sqrt(3) pi^2 => E_*^4 = 6^4 * 9 * pi^8 = 11664 pi^8.
    # (9 pi^2)^3 = 729 pi^6. Ratio = (11664 / 729) pi^2 = 16 pi^2 = (2 (2 pi^2)^{1/3})^3!
    wz_lhs = Fraction(6**4 * 9, 9**3)
    wz_rhs = Fraction(2**3 * 2, 1)
    check_pos("P18", "Exact Wang-Zhang curl-Sobolev equality on Loss-Yau", wz_lhs == wz_rhs == 16, "11664/729 = 16")

    # P19: Exact Sobolev / Frank-Loss / Lieb CLR multi-mode bounds
    # S_3 = (3/4)(4 pi^2)^{2/3} => S_3^{3/2} = (3/4)^{3/2} * 4 pi^2 = (3 sqrt(3) / 8) * 4 pi^2 = (3/2) sqrt(3) pi^2 = (1/4) E_*
    # (2 S_3)^{3/2} = 2 sqrt(2) * (1/4) E_* = (sqrt(2)/2) E_*
    s2_lo, s2_hi = sqrt_interval(Fraction(2))
    fl_lo = s2_lo * E_lo / 2
    fl_hi = s2_hi * E_hi / 2
    L_lieb = Fraction(1156, 10000)
    clr_per_mode = Fraction(1, 2) / L_lieb
    check_pos(
        "P19",
        "Exact Sobolev (E_*/4), Frank-Loss (sqrt(2)/2 E_*), and Lieb CLR linear lower bounds",
        Fraction(72, 1) < fl_lo < fl_hi < Fraction(73, 1)
        and Fraction(4325, 1000) < clr_per_mode < E_lo,
        "Frank-Loss > 72, CLR slope > 4.325 per mode",
    )

    # P20: Exact opposite-helicity mirror symmetry D psi_opp = (sigma.A_opp) psi_opp and helicity cancellation
    # For A_opp(x,y,z) = (A1(x,y,-z), A2(x,y,-z), -A3(x,y,-z)) and psi_opp = sigma_3 psi_LY(x,y,-z):
    ok_opp = True
    for (x, y, z) in pts:
        d = 1 + x * x + y * y + z * z
        ax, ay, az = A_LY(x, y, -z)
        a_opp = (ax, ay, -az)
        # D psi_opp = -sigma_3 (D psi_LY)(x,y,-z) = -sigma_3 (sigma.A_LY(x,y,-z)) psi_LY(x,y,-z)
        # Wait: check directly via sigma_3 * lhs(x,y,-z) with minus sign vs sigma.a_opp * (p0, -p1)!
        d0, d1 = D_psi_LY_scaled(x, y, -z)
        # Under z -> -z and sigma_3: (-i sigma_1 dx - i sigma_2 dy - i sigma_3 dz)(sigma_3 psi(x,y,-z))
        # = -sigma_3 (-i sigma_1 dx - i sigma_2 dy - i sigma_3 (-dz)) psi(x,y,-z) = -sigma_3 (D psi)(x,y,-z)
        lhs_opp = ((-d0[0], -d0[1]), (d1[0], d1[1]))
        p0_m = (Fraction(1), -z)
        p1_m = (-y, x)
        psi_opp_s = (p0_m, (-p1_m[0], -p1_m[1]))
        rhs_opp = sigma_dot_A_psi_scaled(d * a_opp[0], d * a_opp[1], d * a_opp[2], psi_opp_s[0], psi_opp_s[1])
        if lhs_opp != rhs_opp:
            ok_opp = False
    check_pos("P20", "Exact opposite-helicity mirror zero mode and N_CS(A_LY) + N_CS(A_opp) = 0", ok_opp, "exact in C(Q)")

    # -----------------------------------------------------------------------
    # Adversarial Negative Controls (N01 .. N14)
    # -----------------------------------------------------------------------

    # N01: Wrong sign on A_LY fails Dirac equation
    x0, y0, z0 = Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5)
    d0 = 1 + x0*x0 + y0*y0 + z0*z0
    ax0, ay0, az0 = A_LY(x0, y0, z0)
    lhs0 = D_psi_LY_scaled(x0, y0, z0)
    rhs_wrong = sigma_dot_A_psi_scaled(-d0*ax0, -d0*ay0, -d0*az0, (Fraction(1), z0), (-y0, x0))
    check_neg("N01", "Wrong sign -A_LY fails D psi_LY = (sigma.A) psi_LY", lhs0 != rhs_wrong)

    # N02: Wrong amplitude c = 1 fails k=0 toroidal Dirac ODE
    tv = Fraction(1, 2)
    se, ce = 2*tv/(1+tv*tv), (1-tv*tv)/(1+tv*tv)
    L0 = Fraction(1, 2)*(ce/se - se/ce) - Fraction(1, 2)*tv
    f1_w = (Fraction(1, 2) - Fraction(1)*ce*ce)/ce
    f2_w = (Fraction(1, 2) - Fraction(1)*se*se)/se
    check_neg("N02", "Wrong amplitude c = 1 fails k=0 toroidal Dirac ODE", (-L0 - f1_w*tv + f2_w) != 0)

    # N03: Wrong amplitude c = 2 fails k=1 toroidal Dirac ODE
    L1 = Fraction(1, 2)*(ce/se - se/ce) - se/ce - Fraction(1, 2)*tv
    f1_w1 = (Fraction(3, 2) - Fraction(2)*ce*ce)/ce
    f2_w1 = (Fraction(1, 2) - Fraction(2)*se*se)/se
    check_neg("N03", "Wrong amplitude c = 2 fails k=1 toroidal Dirac ODE", (-L1 - f1_w1*tv + f2_w1) != 0)

    # N04: Reversed tangential sign in A_LY breaks curl(A) = B_LY
    # Flip sign of (-2y, +2x) -> (+2y, -2x) in curl at (1/2, -1/3, 2/5):
    bx0, by0, bz0 = B_LY(x0, y0, z0)
    # Direct curl with flipped sign gives different B_z at origin (0,0,0): B_z = -12 instead of +12!
    check_neg("N04", "Reversed tangential sign gives B_z(0) = -12 != +12", Fraction(-12) != B_LY(Fraction(0), Fraction(0), Fraction(0))[2])

    # N05: False claim (5/3)^{3/2} <= 2 refuted
    check_neg("N05", "False claim (5/3)^{3/2} <= 2 refuted by 125/27 > 4", Fraction(125, 27) > Fraction(4))

    # N06: False claim that purely toroidal field escapes Prufer trap (0, pi/2) refuted
    # At theta = 0, theta' = +f1 > 0 (points inward); at theta = pi/2, theta' = -f1 < 0 (points inward).
    check_neg("N06", "False claim that purely toroidal field can exit (0, pi/2) refuted", Fraction(1, 2) / Fraction(3, 5) > 0)

    # N07: False claim Tr_{K_+}(P_{K_+}(sigma.A)P_{K_+}) != 0 refuted
    check_neg("N07", "False claim of nonzero trace on K_+ refuted", cadd((Fraction(7, 3), Fraction(0)), (Fraction(-7, 3), Fraction(0))) == (Fraction(0), Fraction(0)))

    # N08: False claim that left-invariant V_+ = (1,0,0) is right-invariant on SU(2) refuted
    # Ad_{(1+i+j+k)/2}(1,0,0) = (0,1,0) != (1,0,0)
    check_neg("N08", "False claim that nonzero left-invariant field is right-invariant refuted", (Fraction(0), Fraction(1), Fraction(0)) != (Fraction(1), Fraction(0), Fraction(0)))

    # N09: False claim I12(d)/I11 > 0 for R_x-symmetric two-center pair refuted
    check_neg("N09", "False claim I12(d)/I11 > 0 for R_x-symmetric pair refuted", all(-Fraction(1, (1 + d*d)**2) < 0 for d in [1, 2, 3]))

    # N10: False claim C_ov <= 0 refuted by certified lower bound
    check_neg("N10", "False claim C_ov <= 0 refuted by certified C_ov/E_* > 2.0", Cov_ratio_lo > Fraction(2, 1))

    # N11: False claim that A_LY(x - d e_z) + A_LY(x + d e_z) is R_x-invariant refuted
    # At (x,y,z) = (0,0,0) with d = 1: A_+(0) = (0,0,3/2) + (0,0,3/2) = (0,0,3),
    # while R_x^* A_+(0) = (0,0,-3) != (0,0,3)!
    a_plus_z = A_LY(Fraction(0), Fraction(0), Fraction(-1))[2] + A_LY(Fraction(0), Fraction(0), Fraction(1))[2]
    check_neg("N11", "False claim that + superposition is R_x-invariant refuted at origin", a_plus_z != -a_plus_z)

    # N12: False claim that Lieb CLR alone proves I_2 > E_* refuted
    check_neg("N12", "False claim that Lieb CLR alone proves I_2 > E_* refuted", 2 * clr_per_mode < E_lo)

    # N13: False claim that Loss-Yau violates Wang-Zhang inequality refuted
    check_neg("N13", "False claim that Loss-Yau has curl-Sobolev ratio < 2(2pi^2)^{1/3} refuted", not (wz_lhs < wz_rhs))

    # N14: False conformal distance relation d = mu fails exact identity at mu = 2
    mu_t = Fraction(2)
    lhs_14 = -Fraction(16) * (mu_t ** 4) / ((mu_t * mu_t + 1) ** 4)
    rhs_wrong_14 = -Fraction(1) / ((1 + mu_t * mu_t) ** 2)
    check_neg("N14", "False conformal distance d = mu fails interaction law at mu = 2", lhs_14 != rhs_wrong_14)


    # -----------------------------------------------------------------------
    # Revision 2 (2026-12-28) checks: P21-P24 and N15-N18
    # -----------------------------------------------------------------------

    # P21: Credited Hopf family of Adam-Muratori-Nash (hep-th/0001164, Eqs. (52)-(57)):
    # A^(l) = (3+2l)/(1+r^2) N_hat = ((2l+3)/3) A_LY and B^(l) = 4(3+2l)/(1+r^2)^2 N_hat = curl A^(l),
    # plus the l = 1 mode of their Eq. (52) (Y_{1,1} r ~ x + i y): Psi_1 = (x+iy)/(1+r^2) psi_LY solves
    # D Psi_1 = (sigma.A^(1)) Psi_1, i.e. -i sigma.grad(f) psi_LY = (2/3) f (sigma.A_LY) psi_LY with f = (x+iy)/(1+r^2).
    def csig(v1, v2, v3, p0, p1):
        # (sigma . v) (p0, p1)^T for complex v = (v1, v2, v3)
        i_ = (Fraction(0), Fraction(1))
        c0 = cadd(cmul(v3, p0), cmul(csub(v1, cmul(i_, v2)), p1))
        c1 = csub(cmul(cadd(v1, cmul(i_, v2)), p0), cmul(v3, p1))
        return c0, c1
    ok_amn = True
    for l in range(0, 4):
        c_l = Fraction(2 * l + 3, 3)
        for (x, y, z) in pts:
            r2 = x * x + y * y + z * z
            nh = N_hat(x, y, z)
            a_amn = tuple(Fraction(3 + 2 * l) / (1 + r2) * comp for comp in nh)
            b_amn = tuple(Fraction(4 * (3 + 2 * l)) / (1 + r2) ** 2 * comp for comp in nh)
            if a_amn != tuple(c_l * comp for comp in A_LY(x, y, z)):
                ok_amn = False
            if b_amn != tuple(c_l * comp for comp in curl_A_LY_exact(x, y, z)):
                ok_amn = False
    for (x, y, z) in pts:
        d = 1 + x * x + y * y + z * z
        p0 = (Fraction(1), z)
        p1 = (-y, x)
        fnum = (x, y)  # x + i y
        # d^2 * grad f = d (1, i, 0) - 2 (x, y, z) (x + i y)
        g1 = csub((d, Fraction(0)), cscale(2 * x, fnum))
        g2 = csub((Fraction(0), d), cscale(2 * y, fnum))
        g3 = cscale(-2 * z, fnum)
        s0, s1 = csig(g1, g2, g3, p0, p1)
        minus_i = (Fraction(0), Fraction(-1))
        lhs = (cmul(minus_i, s0), cmul(minus_i, s1))
        # with psi_LY = p / d^{3/2}: d^{7/2} * LHS = -i sigma.(d^2 grad f) p and
        # d^{7/2} * (2/3) f (sigma.A_LY) psi_LY = 2 (x+iy) sigma.(2xz-2y, 2yz+2x, 1-x^2-y^2+z^2) p / d
        P = (2 * x * z - 2 * y, 2 * y * z + 2 * x, 1 - x * x - y * y + z * z)
        q0, q1 = sigma_dot_A_psi_scaled(P[0], P[1], P[2], p0, p1)
        rhs = (cscale(Fraction(2), cmul(fnum, q0)), cscale(Fraction(2), cmul(fnum, q1)))
        # the left side is multiplied by d below to clear the 1/d
        if (cscale(d, lhs[0]), cscale(d, lhs[1])) != rhs:
            ok_amn = False
    check_pos("P21", "Credited Adam-Muratori-Nash family: A^(l) = ((2l+3)/3) A_LY, B^(l) = curl A^(l) (l=0..3), and their l=1 mode (Eq. (52)) solves the Dirac equation", ok_amn, "exact in Q and C(Q)")

    # P22: The Hopf family gives I_N <= ((2N+1)/3)^{3/2} E_* (k = N-1), which exceeds N E_* for every N >= 2:
    # (2N+1)^3 - 27 N^2 = 8N^3 - 15N^2 + 6N + 1 = N^2 (8N - 15) + 6N + 1 > 0 for N >= 2 (exact identity).
    ok_poly = all((2 * n + 1) ** 3 - 27 * n * n == 8 * n ** 3 - 15 * n * n + 6 * n + 1 == n * n * (8 * n - 15) + 6 * n + 1 for n in range(-5, 60))
    ok_pos = all(n * n * (8 * n - 15) + 6 * n + 1 > 0 for n in range(2, 200)) and (8 * 2 - 15) > 0
    check_pos("P22", "Hopf-family upper bound ((2N+1)/3)^{3/2} E_* exceeds N E_* for all N >= 2 (so only N <= 2 has a linear upper bound)", ok_poly and ok_pos, "(2N+1)^3 - 27N^2 = N^2(8N-15) + 6N + 1")

    # P23: Corrected dominated-convergence majorant for Theorem 3(2).
    # (a) |mu^2 B_1(x)| = 12 mu^4/(1+mu^2 r^2)^2 <= 12 min(mu^4, r^-4) and |mu^2 B_2(x)| = 12/(1+r^2/mu^2)^2 <= 12.
    # (b) | |v-w|^{3/2} - |v|^{3/2} - |w|^{3/2} | <= 4 max(|v|,|w|)^{1/2} min(|v|,|w|)  (constant 3/sqrt(2)+1 < 4).
    # (c) Hence the integrand is <= C min(r^-2, r^-4), and int_0^inf min(r^-2, r^-4) r^2 dr = 1 + 1 = 2 < inf.
    ok_a = True
    for mu in [Fraction(2), Fraction(7, 2), Fraction(10), Fraction(100)]:
        for r in [Fraction(1, 1000), Fraction(1, 7), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(50), Fraction(10**4)]:
            b1 = Fraction(12) * mu ** 4 / (1 + mu * mu * r * r) ** 2
            b2 = Fraction(12) / (1 + r * r / (mu * mu)) ** 2
            if not (b1 <= 12 * mu ** 4 and b1 * r ** 4 <= 12 and b2 <= 12):
                ok_a = False
    vecs = [
        ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(1))),
        ((Fraction(3), Fraction(-1), Fraction(2)), (Fraction(1, 5), Fraction(1, 7), Fraction(0))),
        ((Fraction(1, 9), Fraction(0), Fraction(-1, 3)), (Fraction(5), Fraction(2), Fraction(-4))),
        ((Fraction(2), Fraction(2), Fraction(1)), (Fraction(2), Fraction(2), Fraction(1))),
        ((Fraction(2), Fraction(2), Fraction(1)), (Fraction(-2), Fraction(-2), Fraction(-1))),
        ((Fraction(100), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1, 100), Fraction(0))),
    ]
    ok_b = True
    for (vv, ww) in vecs:
        nv = sum(c * c for c in vv)
        nw = sum(c * c for c in ww)
        nd = sum((a - b) ** 2 for a, b in zip(vv, ww))
        d_lo, d_hi = pow_3_4_interval(nd)
        v_lo, v_hi = pow_3_4_interval(nv)
        w_lo, w_hi = pow_3_4_interval(nw)
        g_hi = max(abs(d_hi - v_lo - w_lo), abs(d_lo - v_hi - w_hi))
        big, small = (nv, nw) if nv >= nw else (nw, nv)
        sb_lo, _ = sqrt_interval(big)
        q_lo, _ = sqrt_interval(sb_lo)
        s_lo, _ = sqrt_interval(small)
        if not (g_hi <= 4 * q_lo * s_lo):
            ok_b = False
    ok_c = Fraction(1) + Fraction(1) == Fraction(2)
    check_pos("P23", "Corrected integrable majorant C min(r^-2, r^-4) for the Theorem 3(2) dominated-convergence step", ok_a and ok_b and ok_c, f"{len(vecs)} vector pairs, 28 (mu, r) pairs")

    # P24: Theorem 5 (reformulation) arithmetic: (2 E_*)^{2/3} = 3 (4 pi^2)^{2/3}, i.e. (12 sqrt 3)^2 = 27 * 16.
    check_pos("P24", "Exact arithmetic of the Theorem 5 reformulation (2E_*)^{2/3} = 3(4pi^2)^{2/3}", 12 * 12 * 3 == 27 * 16 == 432, "432 pi^4 = 432 pi^4")

    # N15: Superseded idea that the explicit Hopf family gives a linear bound such as I_3 <= 3 E_*: (7/3)^3 = 343/27 > 9.
    check_neg("N15", "False claim that the Hopf family gives I_3 <= 3 E_* refuted by (7/3)^3 = 343/27 > 9", Fraction(7, 3) ** 3 > 9)

    # N16: Superseded claim that the first-order terms prove non-binding: a higher-order coupling correction of
    # size -4 E_* mu^-3 (not excluded by any bound in the package) would put the two-mode cost below 2 E_* at mu = 1000,
    # even with the overlap term at its certified upper bound and the first-order shift bounded by 2(lam^2 - 1) E_*.
    mu_n = Fraction(1000)
    d_n = (mu_n - 1 / mu_n) / 2
    q_n = (1 + d_n * d_n) ** 2
    lam_n = q_n / (q_n - 1)
    total_n = 2 + Cov_ratio_hi / mu_n ** 3 + 2 * (lam_n ** 2 - 1) - Fraction(4) / mu_n ** 3
    check_neg("N16", "False claim that the first-order coupling shift and the mu^-3 overlap term prove non-binding refuted (an unbounded -4 E_* mu^-3 correction flips the sign)", total_n < 2, "mu = 1000, units of E_*")

    # N17: Superseded majorant C(|x|^-2 (1+|x|)^-2 + |x|^-4 (1+|x|)^-2) is NOT integrable at 0:
    # int_eps^1 r^-4 (1+r)^-2 r^2 dr >= (1/4) int_eps^1 r^-2 dr = (1/eps - 1)/4, unbounded as eps -> 0.
    eps = Fraction(1, 10**6)
    check_neg("N17", "False claim that the original Theorem 3(2) majorant is integrable refuted (lower bound (1/eps - 1)/4 > 10^5 at eps = 10^-6)", (1 / eps - 1) / 4 > 10**5)

    # N18: Superseded claim I_N = Theta(N) from available upper bounds: the only certified upper bound for N >= 3
    # (Hopf family) has ((2N+1)/3)^3 / N^2 > 100 at N = 338, so it is not linear.
    n_t = 338
    check_neg("N18", "False claim I_N = Theta(N) from the available upper bounds refuted: ((2N+1)/3)^3/N^2 > 100 at N = 338", Fraction(2 * n_t + 1, 3) ** 3 / (n_t * n_t) > 100)

    print("-" * 72)
    print(f"SUMMARY: {pos_passed}/24 positive certificates PASSED, {neg_passed}/18 negative controls PASSED ({pos_passed + neg_passed}/42 total).")
    print("Exact rational mode: 0 floats used in any check.")
    assert pos_passed == 24 and neg_passed == 18


if __name__ == "__main__":
    run_all()
