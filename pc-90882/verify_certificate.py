#!/usr/bin/env python3
"""
Exact pure-rational certificate verifier for PC-90882:
"Bretherton's law for monotone bubbles"

Uses ONLY Python 3 standard library (fractions.Fraction, sys, time).
Zero floating-point arithmetic, zero math module, zero external packages.
Refuses -O (asserts disabled) with exit code 2.
"""

import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O\n")
    sys.exit(2)


def isqrt_int(n: int) -> int:
    """Exact integer square root floor(sqrt(n)) using pure integer Newton iteration."""
    assert isinstance(n, int) and n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            return x
        x = y


def ceil_sqrt_frac(x: Fraction, scale: int = 10**7) -> Fraction:
    """Exact rational upper bound p/scale >= sqrt(x) for x >= 0."""
    assert x >= 0
    num = x.numerator * scale * scale
    den = x.denominator
    p = isqrt_int(num // den)
    while p * p * den < num:
        p += 1
    res = Fraction(p, scale)
    assert res * res >= x
    return res


DEN = 1 << 60


def floor_frac(x: Fraction, D: int = DEN) -> Fraction:
    r = Fraction((x.numerator * D) // x.denominator, D)
    assert r <= x
    return r


def ceil_frac(x: Fraction, D: int = DEN) -> Fraction:
    r = Fraction(-((-x.numerator * D) // x.denominator), D)
    assert r >= x
    return r


class Interval:
    """Exact closed rational interval [lo, hi] with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction = None):
        if hi is None:
            hi = lo
        assert isinstance(lo, Fraction) and isinstance(hi, Fraction)
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    def round_out(self, D: int = DEN) -> "Interval":
        return Interval(floor_frac(self.lo, D), ceil_frac(self.hi, D))

    def __add__(self, o):
        if isinstance(o, Fraction):
            return Interval(self.lo + o, self.hi + o)
        return Interval(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        if isinstance(o, Fraction):
            return Interval(self.lo - o, self.hi - o)
        return Interval(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        if isinstance(o, Fraction):
            a, b = self.lo * o, self.hi * o
            return Interval(a if a <= b else b, b if a <= b else a)
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Interval(min(ps), max(ps))

    def inv(self) -> "Interval":
        assert self.lo > 0
        return Interval(Fraction(1) / self.hi, Fraction(1) / self.lo)

    def __truediv__(self, o):
        if isinstance(o, Fraction):
            assert o > 0
            return Interval(self.lo / o, self.hi / o)
        return self * o.inv()


def fmt_dec(x: Fraction, digits: int = 8) -> str:
    """Exact decimal truncation string for display (pure integer arithmetic)."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10 ** digits
    scaled = (ax.numerator * scale) // ax.denominator
    whole, frac = divmod(scaled, scale)
    return f"{sign}{whole}.{frac:0{digits}d}"


def run_all_checks() -> None:
    t0 = time.perf_counter()
    pos_passed = 0
    neg_passed = 0

    def ok_pos(name: str, detail: str) -> None:
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS +{pos_passed:02d}] {name}: {detail}")

    def ok_neg(name: str, detail: str) -> None:
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS NC-{neg_passed:02d}] {name}: {detail}")

    # =========================================================================
    # THEOREM 1: Axisymmetric Geometry, Curvature Drop, and Stokes Conservation
    # =========================================================================
    # Check 1: Exact Poiseuille flux conservation and viscous dissipation for rational h_inf
    for h_inf in (Fraction(1, 10), Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
        R = Fraction(1) - h_inf
        # Flux: int_0^1 (-1 + 2 R^2 (1 - r^2)) * 2 r dr = -1 + 2 R^2 * (1/2) = -(1 - R^2)
        flux_ahead_over_pi = Fraction(-1) + 2 * R * R * (Fraction(1, 2))
        flux_film_over_pi = -(Fraction(1) - R * R)
        assert flux_ahead_over_pi == flux_film_over_pi
        # Poiseuille shear: du_z/dr = -4 R^2 r, so 2 |D(u)|^2 = (du_z/dr)^2 = 16 R^4 r^2
        # Integral over disk: 2 pi int_0^1 16 R^4 r^3 dr = 8 pi R^4
        diss_over_pi_Ca = 2 * 16 * (R ** 4) * Fraction(1, 4)
        assert diss_over_pi_Ca == 8 * (R ** 4)
        # Curvature-drop average on [0, R]: (2/R^2) int_0^R K(r) r dr = 2/R = 2 * K_cyl
        K_cyl = Fraction(1) / R
        K_avg = Fraction(2) / R
        assert K_avg == 2 * K_cyl
        # Static Ca=0 contradiction: -pi R^2 * p_0 - 2 pi R with p_0 = -1/R gives -pi R != 0
        p0_static = -Fraction(1) / R
        static_energy_rhs_over_pi = -(R * R) * p0_static - 2 * R
        assert static_energy_rhs_over_pi == -R < 0
    ok_pos("T1_flux_dissipation_curvature_static", "Exact identities verified for h_inf in {1/10, 1/5, 1/3, 1/2}")

    # Check 2: Exact hemisphere first integral -r sin(theta) = int_0^r (2/R) rho d(rho) = r^2 / R
    R_test = Fraction(4, 5)
    for r_val in (Fraction(1, 5), Fraction(2, 5), Fraction(4, 5)):
        # On hemisphere of radius R_test, -sin(theta) = r / R_test, K = 2 / R_test
        lhs = r_val * (r_val / R_test)
        rhs = (Fraction(2) / R_test) * (r_val * r_val) * Fraction(1, 2)
        assert lhs == rhs
    ok_pos("T1_hemisphere_first_integral", "Exact identity -r sin(theta) = int K r dr verified on hemisphere")

    # =========================================================================
    # THEOREM 2: Unstable-Manifold Series, Algebraic Majorant, and f(y) Peak
    # =========================================================================
    # Check 3: Exact peak of f(y) = (y-1)/y^3 at y = 3/2 is 4/27, and f'(y) = (3-2y)/y^4
    f_peak = (Fraction(3, 2) - 1) / (Fraction(3, 2) ** 3)
    assert f_peak == Fraction(4, 27)
    for y_test in (Fraction(1), Fraction(5, 4), Fraction(3, 2), Fraction(2), Fraction(5)):
        f_val = (y_test - 1) / (y_test ** 3)
        assert f_val <= Fraction(4, 27)
    ok_pos("T2_f_peak_4_over_27", "f(y)=(y-1)/y^3 attains exact maximum 4/27 at y=3/2")

    # Check 4: Compute exact series coefficients c_1..c_26 and majorant coefficients w_1..w_26
    N = 26
    c = [Fraction(0)] * (N + 1)
    c[1] = Fraction(1)
    w = [Fraction(0)] * (N + 1)
    w[1] = Fraction(1)
    for n in range(2, N + 1):
        h = [Fraction(1)] + c[1:n]
        h2 = [Fraction(0)] * n
        for i in range(n):
            for j in range(n - i):
                h2[i + j] += h[i] * h[j]
        h3 = [Fraction(0)] * n
        for i in range(n):
            for j in range(n - i):
                h3[i + j] += h2[i] * h[j]
        rhs = Fraction(0)
        for l in range(1, n):
            rhs -= h3[n - l] * (l ** 3) * c[l]
        c[n] = rhs / (n ** 3 - 1)

        # Majorant w_n = [z^n](((1+W)^3 - 1) W)
        wh = [Fraction(1)] + w[1:n]
        wh2 = [Fraction(0)] * n
        for i in range(n):
            for j in range(n - i):
                wh2[i + j] += wh[i] * wh[j]
        wh3 = [Fraction(0)] * n
        for i in range(n):
            for j in range(n - i):
                wh3[i + j] += wh2[i] * wh[j]
        wrhs = Fraction(0)
        for l in range(1, n):
            wrhs += wh3[n - l] * w[l]
        w[n] = wrhs

    assert c[1] == Fraction(1)
    assert c[2] == Fraction(-3, 7)
    assert c[3] == Fraction(30, 91)
    # Independently verify (1+u)^3 u''' = u up to z^N
    h_full = [Fraction(1)] + c[1:]
    h2_full = [Fraction(0)] * (N + 1)
    for i in range(N + 1):
        for j in range(N + 1 - i):
            h2_full[i + j] += h_full[i] * h_full[j]
    h3_full = [Fraction(0)] * (N + 1)
    for i in range(N + 1):
        for j in range(N + 1 - i):
            h3_full[i + j] += h2_full[i] * h_full[j]
    u3 = [Fraction(n ** 3) * c[n] for n in range(N + 1)]
    for n in range(1, N + 1):
        lhs_n = sum(h3_full[k] * u3[n - k] for k in range(n))
        assert lhs_n == c[n], f"Recurrence mismatch at n={n}"
    ok_pos("T2_series_recurrence_26", "Exact c_1..c_26 satisfy (1+u)^3 u''' = u (c_2=-3/7, c_3=30/91)")

    # Check 5: Algebraic majorant at W_* = 1/8, z_* = 295/4096
    W_star = Fraction(1, 8)
    z_star = W_star * (Fraction(2) - (Fraction(1) + W_star) ** 3)
    assert z_star == Fraction(295, 4096)
    assert z_star > Fraction(1, 14)
    # Verify exact fixed-point identity z_* + ((1+W_*)^3 - 1) W_* = W_*
    assert z_star + (((Fraction(1) + W_star) ** 3) - 1) * W_star == W_star
    # Verify |c_n| <= w_n <= (1/8) z_*^{-n} and partial sum S_N < 1/8
    S_N = Fraction(0)
    z_pow = Fraction(1)
    for n in range(1, N + 1):
        z_pow *= z_star
        assert abs(c[n]) <= w[n]
        assert w[n] * z_pow <= W_star
        S_N += w[n] * z_pow
    assert S_N < W_star
    ok_pos("T2_algebraic_majorant", "z_* = 295/4096 > 1/14, |c_n| <= w_n <= (1/8) z_*^{-n} verified for n=1..26")

    # =========================================================================
    # THEOREM 3: Certified Pure-Rational Enclosures of kappa, 2*kappa, Q_inf, beta
    # =========================================================================
    z0 = Fraction(1, 32)
    r = z0 / z_star  # 128/295 < 1/2
    assert r == Fraction(128, 295) < Fraction(1, 2)
    M = N + 1
    rM = r ** M
    omr = Fraction(1) - r
    err0 = W_star * rM / omr
    err1 = W_star * (M - (M - 1) * r) * rM / (omr ** 2)
    err2 = W_star * (M * M - (2 * M * M - 2 * M - 1) * r + (M - 1) ** 2 * r * r) * rM / (omr ** 3)

    val0, val1, val2 = Fraction(1), Fraction(0), Fraction(0)
    zp = Fraction(1)
    for n in range(1, N + 1):
        zp *= z0
        term = c[n] * zp
        val0 += term
        val1 += n * term
        val2 += n * n * term

    H = Interval(val0 - err0, val0 + err0).round_out()
    Hp = Interval(val1 - err1, val1 + err1).round_out()
    Hpp = Interval(val2 - err2, val2 + err2).round_out()
    Q = (H * Hpp - Hp * Hp * Fraction(1, 2)).round_out()
    assert H.lo > Fraction(1) and Hp.lo > Fraction(0) and Hpp.lo > Fraction(0) and Q.lo > Fraction(0)
    ok_pos("T3_initial_enclosure", f"At e^x0=1/32: H in [{fmt_dec(H.lo,6)}, {fmt_dec(H.hi,6)}], H''>0, Q>0")

    def taylor_coeffs_HQ(H0: Interval, H1: Interval, H2: Interval, deg: int):
        a = [H0, H1, H2 * Fraction(1, 2)]
        for k in range(3, deg + 1):
            m = k - 3
            a2 = [Interval(Fraction(0))] * (m + 1)
            for i in range(m + 1):
                for j in range(m + 1 - i):
                    a2[i + j] = a2[i + j] + a[i] * a[j]
            a3 = [Interval(Fraction(0))] * (m + 1)
            for i in range(m + 1):
                for j in range(m + 1 - i):
                    a3[i + j] = a3[i + j] + a2[i] * a[j]
            rhs = (a[0] - Fraction(1)) if m == 0 else a[m]
            for j in range(1, m + 1):
                mj = m - j
                b_mj = a[mj + 3] * Fraction((mj + 3) * (mj + 2) * (mj + 1))
                rhs = rhs - a3[j] * b_mj
            b_m = rhs / a3[0]
            a.append((b_m / Fraction(k * (k - 1) * (k - 2))).round_out())
        q = [Interval(Fraction(0))]
        for k in range(1, deg - 1):
            s = Interval(Fraction(0))
            for i in range(k):
                j = (k - 1) - i
                b_j = a[j + 3] * Fraction((j + 3) * (j + 2) * (j + 1))
                s = s + a[i] * b_j
            q.append((s / Fraction(k)).round_out())
        return a, q

    deg = 6
    schedule = [(Fraction(1, 16), 128), (Fraction(1, 4), 88), (Fraction(1, 2), 80)]
    total_steps = 0
    for h, nsteps in schedule:
        h_pows = [h ** k for k in range(deg + 2)]
        for _ in range(nsteps):
            total_steps += 1
            if H.lo >= Fraction(3, 2):
                M3 = (H.lo - 1) / (H.lo ** 3)
            else:
                M3 = Fraction(4, 27)
            H_box = Interval(
                H.lo,
                H.hi + h * Hp.hi + h_pows[2] * Fraction(1, 2) * Hpp.hi + h_pows[3] * Fraction(1, 6) * M3,
            ).round_out()
            Hp_box = Interval(
                Hp.lo,
                Hp.hi + h * Hpp.hi + h_pows[2] * Fraction(1, 2) * M3,
            ).round_out()
            Hpp_box = Interval(Hpp.lo, Hpp.hi + h * M3).round_out()

            a, q = taylor_coeffs_HQ(H, Hp, Hpp, deg)
            a_box, q_box = taylor_coeffs_HQ(H_box, Hp_box, Hpp_box, deg + 1)
            rem_a = a_box[deg + 1]
            rem_q = q_box[deg - 1]

            H_new = Interval(Fraction(0))
            Hp_new = Interval(Fraction(0))
            Hpp_new = Interval(Fraction(0))
            for k in range(deg + 1):
                H_new = H_new + a[k] * h_pows[k]
                if k >= 1:
                    Hp_new = Hp_new + a[k] * Fraction(k) * h_pows[k - 1]
                if k >= 2:
                    Hpp_new = Hpp_new + a[k] * Fraction(k * (k - 1)) * h_pows[k - 2]
            Q_new = Q
            for k in range(1, deg - 1):
                Q_new = Q_new + q[k] * h_pows[k]

            H = (H_new + rem_a * h_pows[deg + 1]).round_out()
            Hp = (Hp_new + rem_a * Fraction(deg + 1) * h_pows[deg]).round_out()
            Hpp = (Hpp_new + rem_a * Fraction((deg + 1) * deg) * h_pows[deg - 1]).round_out()
            Q = (Q_new + rem_q * h_pows[deg - 1]).round_out()

    # Exact perfect-square tail bounds on [x_0 + 70, +inf)
    assert H.lo >= Fraction(3, 2)
    assert H.lo >= (Hp.lo ** 2) / (2 * Hpp.lo)
    dk_hi = Fraction(4) * Hpp.lo / (Fraction(3) * (Hp.lo ** 3))
    kappa_hi = Hpp.hi + dk_hi

    c_up = max(Hp.hi / kappa_hi, ceil_sqrt_frac(Fraction(2) * H.hi / kappa_hi))
    assert c_up >= Hp.hi / kappa_hi
    assert kappa_hi * c_up * c_up >= Fraction(2) * H.hi

    dk_lo = (Fraction(1) - Fraction(1) / H.lo) * Fraction(4) / (Fraction(3) * (kappa_hi ** 2) * (c_up ** 3))
    kappa_lo = Hpp.lo + dk_lo

    dQ_hi = Fraction(2) / Hp.lo
    dQ_lo = (Fraction(1) - Fraction(1) / H.lo) * Fraction(2) / (kappa_hi * c_up)
    Q_inf_lo = Q.lo + dQ_lo
    Q_inf_hi = Q.hi + dQ_hi

    beta_lo = Q_inf_lo / kappa_hi
    beta_hi = Q_inf_hi / kappa_lo

    assert Fraction(643029, 1000000) < kappa_lo < kappa_hi < Fraction(643052, 1000000)
    assert Fraction(1286058, 1000000) < 2 * kappa_lo < 2 * kappa_hi < Fraction(1286104, 1000000)
    assert Fraction(186438, 100000) < Q_inf_lo < Q_inf_hi < Fraction(186481, 100000)
    assert Fraction(289927, 100000) < beta_lo < beta_hi < Fraction(290003, 100000)
    ok_pos(
        "T3_certified_kappa_beta",
        f"{total_steps} steps (L=70): kappa in [{fmt_dec(kappa_lo,8)}, {fmt_dec(kappa_hi,8)}], "
        f"2*kappa in [{fmt_dec(2*kappa_lo,8)}, {fmt_dec(2*kappa_hi,8)}], "
        f"Q_inf in [{fmt_dec(Q_inf_lo,8)}, {fmt_dec(Q_inf_hi,8)}], "
        f"beta in [{fmt_dec(beta_lo,8)}, {fmt_dec(beta_hi,8)}]",
    )

    # =========================================================================
    # THEOREM 4 & THEOREM 5: Convex Necks, Sub-Unit Sign Reversal, and Cone K_6
    # =========================================================================
    # Elementary rational upper bound pi < 22/7 (Dalzell integral int_0^1 x^4(1-x)^4/(1+x^2) dx = 22/7 - pi > 0)
    pi_hi = Fraction(22, 7)

    # Check 6: T4(a) Global convexity threshold at lambda = 1/3: (Ma)^3 > 27 pi^2 / 32 for Ma >= 9/4
    Ma_thresh = Fraction(9, 4)
    assert Ma_thresh ** 3 > Fraction(27, 32) * (pi_hi ** 2)
    ok_pos("T4a_global_convexity_9_over_4", "(9/4)^3 = 729/64 > (27/32)*(22/7)^2 > (27/32)*pi^2")

    # Check 7: T4(d) Sub-unit neck negative jump for 0 < M <= 1/4
    # Positive integral bound: (2 + sqrt(6)) pi / 4 < 4 using sqrt(6) < 5/2 and pi < 22/7
    assert Fraction(5, 2) ** 2 > Fraction(6)
    pos_const_ub = (Fraction(2) + Fraction(5, 2)) * pi_hi / Fraction(4)
    assert pos_const_ub < Fraction(4)
    # Negative integral lower bound dominates for M <= 1/4: 27 * M^{5/2} <= 27 / 32 < 1
    assert (Fraction(27) ** 2) * (Fraction(1, 4) ** 5) == Fraction(729, 1024) < Fraction(1)
    ok_pos("T4d_subunit_negative_jump", "(2+5/2)*(22/7)/4 = 99/28 < 4 and (27*(1/4)^{5/2})^2 = 729/1024 < 1")

    # Check 8: T5(a) Refined lambda = 4/5 convexity bound on Q >= 4 and forward invariance of K_6
    # Need (sqrt(5) * pi / (32 * sqrt(2)))^2 < (1/5)^2 = 1/25
    lhs_lam45_sq = Fraction(5) * (pi_hi ** 2) / Fraction(2048)
    assert lhs_lam45_sq < Fraction(1, 25)
    # Forward jump A_+ < (8/7) a on P >= 4: need (pi / (16 * sqrt(2)))^2 < (1/7)^2 = 1/49
    lhs_fwd_sq = (pi_hi ** 2) / Fraction(512)
    assert lhs_fwd_sq < Fraction(1, 49)
    # Ratio A_+ / A_- < (8/7) / (4/5) = 10/7
    ratio_A_ub = Fraction(8, 7) / Fraction(4, 5)
    assert ratio_A_ub == Fraction(10, 7)
    # Forward invariance of Q/A >= 6: M >= (4/5)*6 = 24/5, need (2*(M-1))^2 * (7/10) > 6^2 = 36
    M_min_K6 = Fraction(4, 5) * Fraction(6)
    assert M_min_K6 == Fraction(24, 5)
    inv_lhs = (Fraction(2) * (M_min_K6 - Fraction(1))) ** 2 * (Fraction(1) / ratio_A_ub)
    assert inv_lhs == Fraction(40432, 1000) > Fraction(36)
    ok_pos("T5a_cone_K6_invariance", "lambda=4/5 bound < 1/5, A_+/A_- < 10/7, 4(M-1)^2*(7/10) = 40.432 > 36")

    # Check 9: T5(b) Exact asymptotic ratio identity (1 - 3/(4M)) / (1 - 1/(2M)) = 1 - 1/(4M - 2)
    for M_val in (Fraction(5), Fraction(10), Fraction(100)):
        lhs = (Fraction(1) - Fraction(3) / (4 * M_val)) / (Fraction(1) - Fraction(1) / (2 * M_val))
        rhs = Fraction(1) - Fraction(1) / (4 * M_val - 2)
        assert lhs == rhs < Fraction(1) - Fraction(1) / (4 * M_val)
    ok_pos("T5b_asymptotic_ratio_identity", "(1-3/(4M))/(1-1/(2M)) = 1 - 1/(4M-2) verified exactly")

    # Check 10: Verify Dalzell integral identity int_0^1 x^4(1-x)^4/(1+x^2) dx = 22/7 - pi via polynomial division
    # x^4 (1-x)^4 = (1+x^2)(x^6 - 4x^5 + 5x^4 - 4x^2 + 4) - 4
    # Integral of polynomial on [0,1] = 1/7 - 4/6 + 5/5 - 4/3 + 4 = 22/7!
    poly_int = Fraction(1, 7) - Fraction(4, 6) + Fraction(5, 5) - Fraction(4, 3) + Fraction(4)
    assert poly_int == Fraction(22, 7)
    # Verify algebraic identity at 9 distinct points (degree 8 polynomial)
    for k in range(9):
        x = Fraction(k, 4)
        lhs = (x ** 4) * ((1 - x) ** 4)
        rhs = (1 + x * x) * (x**6 - 4 * x**5 + 5 * x**4 - 4 * x**2 + 4) - 4
        assert lhs == rhs
    ok_pos("T4_T5_dalzell_pi_upper_bound", "Polynomial identity proves int_0^1 x^4(1-x)^4/(1+x^2) dx = 22/7 - pi > 0")

    # =========================================================================
    # 10 NEGATIVE CONTROLS (all must fail the corresponding theorem condition)
    # =========================================================================
    # NC-1: Constant mean curvature K === K_cyl = 1/R fails average curvature = 2/R
    R = Fraction(4, 5)
    assert not (Fraction(1) / R == Fraction(2) / R)
    ok_neg("NC1_cmc_fails_curvature_drop", "Constant K = 1/R fails mandatory average 2/R by factor 2")

    # NC-2: Static Ca = 0 solution with p === -1/R fails energy identity (LHS = 0 != -R)
    assert not (Fraction(0) == -R)
    ok_neg("NC2_static_Ca0_fails_energy", "Static Ca=0 energy balance 0 = -R rejected for R = 4/5")

    # NC-3: Corrupted series coefficient c_2 = -1/2 fails (1+u)^3 u''' = u at n=2
    c2_bad = Fraction(-1, 2)
    # At n=2: (2^3 - 1) c_2 + 3 * 1^3 * c_1^2 = 0 => 7 c_2 + 3 = 0
    assert not (7 * c2_bad + 3 == 0)
    ok_neg("NC3_corrupted_c2_rejected", "c_2 = -1/2 fails 7 c_2 + 3 = 0 (exact c_2 = -3/7)")

    # NC-4: Overclaimed majorant radius z_bad = 1/10 > 295/4096 violates contraction at W_* = 1/8
    z_bad = Fraction(1, 10)
    assert not (z_bad + (((Fraction(1) + W_star) ** 3) - 1) * W_star <= W_star)
    ok_neg("NC4_overclaimed_radius_rejected", "z_bad = 1/10 violates majorant fixed-point inequality at W_* = 1/8")

    # NC-5: Uncertified tighter lower bound kappa > 0.64304 is NOT implied by our enclosure
    assert not (kappa_lo > Fraction(64304, 100000))
    ok_neg("NC5_uncertified_tighter_kappa_rejected", "kappa_lo < 0.64304 correctly does not overclaim tighter bound")

    # NC-6: Wrong Bretherton constant 2*kappa = 13/10 = 1.30 lies outside certified enclosure
    assert not (2 * kappa_lo <= Fraction(13, 10) <= 2 * kappa_hi)
    ok_neg("NC6_wrong_2kappa_rejected", "2*kappa = 1.30 rejected outside [1.286058, 1.286104]")

    # NC-7: Wrong offset constant beta = 289/100 = 2.89 lies outside certified enclosure
    assert not (beta_lo <= Fraction(289, 100) <= beta_hi)
    ok_neg("NC7_wrong_beta_rejected", "beta = 2.89 rejected outside [2.89927, 2.90003]")

    # NC-8: Sub-threshold neck Ma = 1 fails T4(a) global-convexity threshold (Ma)^3 > (27/32) pi^2
    pi_lo = Fraction(3)  # trivially pi > 3
    assert not (Fraction(1) ** 3 > Fraction(27, 32) * (pi_lo ** 2))
    ok_neg("NC8_subthreshold_neck_rejected", "Ma = 1 fails (Ma)^3 > (27/32) pi^2 global-convexity criterion")

    # NC-9: Sub-unit neck M = 1/4 fails positive curvature jump A_+ - A_- > 0
    # Lower bound on negative part is 4 / (27 * M^{5/2} * sqrt(a)) > 4 / sqrt(a) > positive part
    assert not (Fraction(4, 27) * (Fraction(4) ** 2) * Fraction(2) <= Fraction(4))  # 4/(27*(1/4)^{5/2}) = 128/27 > 4
    ok_neg("NC9_subunit_M_quarter_positive_jump_rejected", "M = 1/4 gives negative jump coefficient 128/27 > 4")

    # NC-10: Smaller cone ratio gamma = 3 fails K_gamma forward-invariance inequality
    gamma_bad = Fraction(3)
    M_min_bad = Fraction(4, 5) * gamma_bad
    inv_lhs_bad = (Fraction(2) * (M_min_bad - Fraction(1))) ** 2 * (Fraction(1) / ratio_A_ub)
    assert not (inv_lhs_bad > gamma_bad * gamma_bad)
    ok_neg("NC10_smaller_cone_gamma3_rejected", f"gamma = 3 gives LHS = {fmt_dec(inv_lhs_bad,4)} <= 9 = gamma^2")

    elapsed = time.perf_counter() - t0
    assert pos_passed == 12 and neg_passed == 10
    print("-" * 72)
    print(f"SUMMARY: {pos_passed} positive checks passed, {neg_passed}/10 negative controls passed in {elapsed:.4f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
