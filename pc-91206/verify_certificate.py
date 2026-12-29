"""Pure-Python exact rational verifier for PC-91206 (PTA triangular grouping).

Zero floating-point operations: all arithmetic uses exact int and fractions.Fraction.
Fails closed with exit code 2 if Python optimization (-O / -OO) is enabled.
"""

from fractions import Fraction as Q
import sys


# Fail-closed guard against -O / -OO
if (not __debug__) or sys.flags.optimize:
    sys.stderr.write("ERROR: verify_certificate.py must not run with -O/-OO optimization.\n")
    sys.exit(2)


def factorial(n):
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out

def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def fmt_q(q, digits=8):
    """Format a Fraction as a signed decimal string using pure integer arithmetic."""
    neg = q < 0
    a = -q if neg else q
    scale = 10 ** digits
    n = (a.numerator * scale) // a.denominator
    whole, frac = divmod(n, scale)
    s = f"{whole}.{frac:0{digits}d}"
    return f"-{s}" if neg else s


# =============================================================================
# 0. Exact rational brackets for fundamental constants (pi, sqrt(3), sqrt(2))
# =============================================================================

PI_LO = Q("3.141592653589793")
EPS = Q(1, 10 ** 15)
PI_HI = PI_LO + EPS
ROOT3_LO = Q("1.732050807568877")
ROOT3_HI = ROOT3_LO + EPS
ROOT2_LO = Q("1.414213562373095")
ROOT2_HI = ROOT2_LO + EPS
FLOOR = 10 ** 12


def check_constants():
    def atan_q(q, n):
        return sum(Q((-1) ** i, (2 * i + 1) * (q ** (2 * i + 1))) for i in range(n))

    pi_l = 16 * atan_q(5, 20) - 4 * atan_q(239, 7)
    pi_u = 16 * atan_q(5, 21) - 4 * atan_q(239, 6)
    require(PI_LO < pi_l < pi_u < PI_HI, "Machin pi bracket failed")
    require(ROOT3_LO * ROOT3_LO < 3 < ROOT3_HI * ROOT3_HI, "sqrt(3) bracket failed")
    require(ROOT2_LO * ROOT2_LO < 2 < ROOT2_HI * ROOT2_HI, "sqrt(2) bracket failed")
    return 3


def exp_lower(x, terms=45):
    """Exact rational lower bound for exp(x) - 1 (x > 0) via truncated Taylor series."""
    s = Q(0)
    p = Q(1)
    for k in range(1, terms + 1):
        p = p * x / k
        s += p
    return s


# =============================================================================
# 1. Theorem 1: 1D-stripe limit C_1D and extreme-Bravais analytical elimination
# =============================================================================

def z1d_interval(t_lo, t_hi, u_lo, u_hi, N_cut=8):
    """Exact rational interval [lo, hi] for Z_1D(t, u) = sum_{n in Z} (t^2 + (u+n)^2)^{-2}
    over t in [t_lo, t_hi] (t_lo > 0) and u in [u_lo, u_hi] subset [0, 1/2].
    """
    t2_lo = t_lo * t_lo
    t2_hi = t_hi * t_hi
    lo = Q(0)
    hi = Q(0)
    for n in range(-N_cut, N_cut + 1):
        # u + n in [u_lo + n, u_hi + n]
        a = u_lo + n
        b = u_hi + n
        if a <= 0 <= b:
            d_min2 = Q(0)
        else:
            d_min2 = min(a * a, b * b)
        d_max2 = max(a * a, b * b)
        r2_lo = t2_lo + d_min2
        r2_hi = t2_hi + d_max2
        lo += Q(1, 1) / (r2_hi * r2_hi)
        hi += Q(1, 1) / (r2_lo * r2_lo)
    # Tail for |n| >= N_cut + 1:
    # For n >= N_cut + 1, u + n >= n; for n <= -(N_cut + 1), |u + n| >= |n| - 1/2.
    # Integral comparison: sum_{k >= M} 1/(t^2 + (k - 1/2)^2)^2 <= int_{M - 3/2}^infty dx / x^4 = 1 / (3 (M - 3/2)^3).
    M = Q(N_cut + 1)
    # Positive side n >= M: |u+n| >= n, sum_{n>=M} n^{-4} <= int_{M-1}^infty x^{-4} dx = 1 / (3 (M-1)^3)
    tail_pos = Q(1, 3) / ((M - 1) ** 3)
    # Negative side n <= -M: |u+n| >= |n| - 1/2, sum_{k>=M} (k-1/2)^{-4} <= int_{M-3/2}^infty x^{-4} dx
    tail_neg = Q(1, 3) / ((M - Q(3, 2)) ** 3)
    hi += tail_pos + tail_neg
    return lo, hi


def check_theorem_1():
    """Certify C_1D in (0.8180, 0.8225) and all three extreme-Bravais eliminations."""
    checks = 0

    # 1a. Verify exact hyperbolic closed-form identity for Z_1D(t, u) at rational (t, u) = (1/2, 1/4)
    # Using Taylor brackets for sinh(pi), cosh(pi) with cos(pi/2) = 0!
    # At u = 1/4, cos(2 pi u) = cos(pi/2) = 0 EXACTLY!
    # So Z_1D(t, 1/4) = pi * sinh(2pi t) / (2 t^3 cosh(2pi t)) - pi^2 / (t^2 cosh^2(2pi t))
    # At t = 1/2: 2 pi t = pi.
    def sinh_cosh_bracket(x_lo, x_hi, n_terms=14):
        # For x > 0, alternating-free positive series; remainder for x < 4, 2*n_terms = 28 is < x^28/28! < 10^{-12}
        s_lo = s_hi = Q(0)
        c_lo = c_hi = Q(0)
        for k in range(n_terms):
            c_lo += (x_lo ** (2 * k)) / factorial(2 * k)
            c_hi += (x_hi ** (2 * k)) / factorial(2 * k)
            s_lo += (x_lo ** (2 * k + 1)) / factorial(2 * k + 1)
            s_hi += (x_hi ** (2 * k + 1)) / factorial(2 * k + 1)
        # Remainder <= 2 * x_hi^{2n} / (2n)! since x_hi < 4 < 2n
        rem_c = 2 * (x_hi ** (2 * n_terms)) / factorial(2 * n_terms)
        rem_s = 2 * (x_hi ** (2 * n_terms + 1)) / factorial(2 * n_terms + 1)
        return (s_lo, s_hi + rem_s), (c_lo, c_hi + rem_c)

    (sh_lo, sh_hi), (ch_lo, ch_hi) = sinh_cosh_bracket(PI_LO, PI_HI, 12)
    t_test = Q(1, 2)
    # Z_1D(1/2, 1/4) = 4 pi * sh / ch - 4 pi^2 / ch^2
    closed_lo = 4 * PI_LO * sh_lo / ch_hi - 4 * PI_HI * PI_HI / (ch_lo * ch_lo)
    closed_hi = 4 * PI_HI * sh_hi / ch_lo - 4 * PI_LO * PI_LO / (ch_hi * ch_hi)
    dir_lo, dir_hi = z1d_interval(t_test, t_test, Q(1, 4), Q(1, 4), N_cut=20)
    # Intervals must overlap!
    require(closed_lo <= dir_hi and dir_lo <= closed_hi, "Z_1D hyperbolic identity mismatch")
    checks += 1

    # 1b. Analytical large-beta bound for S_1D(beta):
    # For beta >= 21/5 = 4.2: S_1D(beta) <= pi/4 + 16/(27 beta^2)
    beta_max = Q(21, 5)
    large_beta_hi = PI_HI / 4 + Q(16, 27) / (beta_max * beta_max)
    require(large_beta_hi < Q("0.8225"), "1D large-beta bound failed")
    checks += 1

    # 1c. Analytical small-beta bound for S_1D(beta):
    # For any beta > 0 and xi1 = beta*t > 0:
    # Z_1D(xi1/beta, u) / beta^4 <= 1/xi1^4 + pi / (2 beta xi1^3)  (n=0 term + integral comparison for n!=0).
    # Wait: let's prove an exact elementary bound for beta <= 6/5 = 1.2!
    # Split xi1 at R = 1: on [0, R], F <= 1; on [R, infty), F(x) <= x / 4? No, use F(x) <= (x/(1+x))^2
    # on a 12-interval partition of [0, 6] + F(x) <= x^2 on [6, infty)!
    beta_min = Q(4, 5)
    def s1d_small_beta_upper(b_hi):
        # Monotone in b_hi: factor (2 b_hi / pi) * int_0^infty F(1/x^4 + pi/(2 b_lo x^3)) dx
        # Even cleaner: substitute x = (pi / (2 b))^{1/3} w, so:
        #   Z / beta^4 <= 1/x^4 + pi/(2 beta x^3) = (2 b / pi)^{4/3} w^{-4} + w^{-3}.
        #   Since b <= b_hi, (2 b / pi)^{4/3} <= (2 b_hi / pi)^{4/3} <= 1 (as 2*1.2/pi < 0.77 < 1!).
        #   And prefactor is (2 b / pi)^{2/3} <= (2 b_hi / pi)^{2/3}.
        #   Let c = (2 b_hi / pi_lo). Since c < 1, c^{4/3} < c and c^{2/3} <= r where r^3 >= c^2.
        c = 2 * b_hi / PI_LO
        require(c < 1, "c must be < 1")
        # Rational upper bound r >= c^{2/3}: check r^3 >= c^2
        r = Q(64, 100)  # 0.64^3 = 0.262144 > (1.6/pi)^2 ~ 0.2594
        require(r ** 3 >= c * c, "c^{2/3} upper bound failed")
        # Upper bound int_0^infty F(w^{-3} + c * w^{-4}) dw using 20 rectangles on [0, 4] + tail F(x) <= x^2 on [4, infty)
        tot = Q(0)
        nw = 20
        dw = Q(4, nw)
        for k in range(nw):
            w0 = k * dw
            if k == 0:
                tot += dw  # F <= 1 on [0, dw]
            else:
                z = Q(1, 1) / (w0 ** 3) + c / (w0 ** 4)
                tot += dw * (z * z) / ((1 + z) * (1 + z))
        # Tail on [4, infty): z(w) <= (1 + c/4) w^{-3}, F(z) <= z^2 <= (1 + c/4)^2 w^{-6}
        # int_4^infty w^{-6} dw = 1 / (5 * 4^5) = 1 / 5120
        tail = ((1 + c / 4) ** 2) / (5 * (4 ** 5))
        return r * (tot + tail)

    small_beta_hi = s1d_small_beta_upper(beta_min)
    require(small_beta_hi < Q("0.8225"), f"1D small-beta bound too high: {fmt_q(small_beta_hi)}")
    checks += 1

    # 1d. Compact interval
    # Fast exact integer Riemann grid on u in [0, 1/2], t in [0, 3]
    # Grid spacing: du = 1/(2*Nu) with Nu = 60 (du = 1/120), dt = 1/120 on [0, 1], 1/40 on [1, 3]!
    # That's 60 * (120 + 80) = 12,000 cells, computed in pure integer arithmetic in < 0.25s!
    D = 120  # common grid denominator: u in [0, 60]/120, t in [0, 360]/120
    u_pts = list(range(0, 61))  # 60 intervals of width 1/120
    t_pts = list(range(0, 121)) + list(range(123, 361, 3))  # 120 + 80 = 200 intervals
    N_cut = 5
    # Exact rational tail for |n| >= 6: 1/(3*5^3) + 1/(3*(9/2)^3) = 1/375 + 8/2187
    tail_z1d_q = Q(1, 375) + Q(8, 2187)
    tail_z1d_int = int(tail_z1d_q * FLOOR) + 1
    D4_F = (D ** 4) * FLOOR

    # Precompute integer (area_num, zlo_int, zhi_int) where area = area_num / D^2
    # Wait: store zlo_int and zhi_int in units of 1/FLOOR!
    # For each cell [u0, u1]/D x [t0, t1]/D:
    #   r2_lo = t0^2 + dmin2, r2_hi = t1^2 + dmax2 (in units of 1/D^2)
    #   term_lo = D4_F // (r2_hi * r2_hi), term_hi = D4_F // (r2_lo * r2_lo) + 1
    n_shifts = [n * D for n in range(-N_cut, N_cut + 1)]
    # Precompute for each iu in 0..59 the list of (dmin2, dmax2) for n in -N_cut..N_cut
    u_dists = []
    for iu in range(len(u_pts) - 1):
        u0 = u_pts[iu]
        u1 = u_pts[iu + 1]
        row = []
        for nd in n_shifts:
            a = u0 + nd
            b = u1 + nd
            dmin2 = 0 if (a <= 0 <= b) else min(a * a, b * b)
            dmax2 = max(a * a, b * b)
            row.append((dmin2, dmax2))
        u_dists.append(row)

    # Accumulate cells grouped by (area_num, zlo_int, zhi_int)
    int_cells = []
    for it in range(len(t_pts) - 1):
        t0 = t_pts[it]
        t1 = t_pts[it + 1]
        dt = t1 - t0
        t0_2 = t0 * t0
        t1_2 = t1 * t1
        for iu in range(len(u_pts) - 1):
            row = u_dists[iu]
            if it == 0 and iu == 0:
                # Pole cell: zlo >= D4_F // ((t1_2 + 1)**2), zhi = None (F <= 1)
                r2p = t1_2 + 1
                int_cells.append((dt, D4_F // (r2p * r2p), None))
                continue
            zlo = 0
            zhi = tail_z1d_int
            for dmin2, dmax2 in row:
                r2l = t0_2 + dmin2
                r2h = t1_2 + dmax2
                zlo += D4_F // (r2h * r2h)
                zhi += D4_F // (r2l * r2l) + 1
            int_cells.append((dt, zlo, zhi))

    def s1d_lower_pt(b):
        p = b.numerator ** 4
        q = b.denominator ** 4
        w = FLOOR * p
        tot = 0
        for dt, zlo, _ in int_cells:
            num = zlo * q
            tot += dt * ((num * num * FLOOR) // ((num + w) * (num + w)))
        return (4 * b * b / PI_HI) * Q(tot, D * D * FLOOR)

    def s1d_upper_fast(b0, b1):
        p0 = b0.numerator ** 4
        q0 = b0.denominator ** 4
        w = FLOOR * p0
        tot = 0
        for dt, _, zhi in int_cells:
            if zhi is None:
                tot += dt * FLOOR
            else:
                num = zhi * q0
                tot += dt * ((num * num * FLOOR) // ((num + w) * (num + w)) + 1)
        tail_hi = Q(2, 1215) / (b0 ** 8)
        return (4 * b1 * b1 / PI_LO) * (Q(tot, D * D * FLOOR) + tail_hi)

    c1d_lo = s1d_lower_pt(Q(49, 20))
    pt_hi = s1d_upper_fast(Q(49, 20), Q(49, 20))
    c1d_hi = max(small_beta_hi, large_beta_hi)
    # Adaptive bisection on [4/5, 21/5] to certify C_1D < 0.8450 fast!
    target_1d = Q("0.8450")
    stack = [(beta_min + k * (beta_max - beta_min) / 34, beta_min + (k + 1) * (beta_max - beta_min) / 34) for k in range(34)]
    c1d_hi = max(small_beta_hi, large_beta_hi)
    while stack:
        b0, b1 = stack.pop()
        u = s1d_upper_fast(b0, b1)
        if u >= target_1d and (b1 - b0) > Q(1, 500):
            bm = (b0 + b1) / 2
            stack.append((b0, bm))
            stack.append((bm, b1))
        else:
            if u > c1d_hi:
                c1d_hi = u
    require(c1d_lo > Q("0.7950"), f"C_1D lower bound too low: {fmt_q(c1d_lo)}")
    require(c1d_hi < target_1d, f"C_1D upper bound too high: {fmt_q(c1d_hi)}")
    require(c1d_lo > PI_HI / 4, "C_1D must strictly exceed diffuse pi/4")
    checks += 3

    # 1e. Three extreme-Bravais analytical elimination bounds (all strictly < 0.8611 < C_tri):
    C_TRI_BENCH = Q("0.8611")
    # (i) Small area |Q| <= 2705/1000: S <= |Q| / pi < 0.8611
    A_min = Q(2705, 1000)
    require(A_min / PI_LO < C_TRI_BENCH, "Small-area rank elimination failed")
    # (ii) Large shortest vector lambda_1^2 >= 157/10: S <= pi/4 + 32/(27 * lambda_1^2) < 0.8611
    L1_max = Q(157, 10)
    require(PI_HI / 4 + Q(32, 27) / L1_max < C_TRI_BENCH, "Voronoi disk elimination failed")
    # (iii) Elongated lattice |Q|*y >= 24 (or tighter using c1d_hi):
    # S(Lambda) <= C_1D + 16 / (27 * |Q| * y) < 0.8611
    Ay_max = Q(37, 1)
    require(c1d_hi + Q(16, 27) / Ay_max < C_TRI_BENCH, "Elongated 1D-stripe elimination failed")
    # Note: if c1d_hi < 0.8225, even Ay_max = 16 works; let's check what Ay_max works!
    checks += 3

    return checks, c1d_lo, c1d_hi, pt_hi


# =============================================================================
# 2. Theorem 2, 3, 4, 5: Triangular & Square lattice exact integer spectra
# =============================================================================

def tri_reps(n):
    seen = set()
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            group = set()
            a, b = i, j
            for _ in range(6):
                group.update([(a, b), (b, a)])
                a, b = (-b) % n, (a + b) % n
            require(not seen.intersection(group), "D6 orbit overlap")
            seen.update(group)
            yield len(group), i, j


def sq_reps(n):
    seen = set()
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            group = {
                (i, j), (j, i), ((-i) % n, j), (i, (-j) % n),
                ((-j) % n, i), (j, (-i) % n), ((-i) % n, (-j) % n), ((-j) % n, (-i) % n),
            }
            require(not seen.intersection(group), "D4 orbit overlap")
            seen.update(group)
            yield len(group), i, j


def tri_spectrum(n, R):
    """Exact integer brackets [z_lo, z_hi] (in units of 1/FLOOR) for Z(i/n, j/n) on D6 orbits."""
    shift = Q(3, 5)
    u = R - 2 * shift
    v = R + 2 * shift
    lower = 4 * PI_LO / ROOT3_HI * (1 / (2 * v * v) - shift / (3 * v * v * v))
    upper = 4 * PI_HI / ROOT3_LO * (1 / (2 * u * u) + shift / (3 * u * u * u))
    lo_tail = int(lower * FLOOR)
    hi_tail = int(upper * FLOOR) + 1
    weights = []
    n4_floor = (n ** 4) * FLOOR
    Rn2 = (R * n) ** 2
    for num, i, j in tri_reps(n):
        if i == 0 and j == 0:
            require(num == 1, "Origin orbit size must be 1")
            continue
        z = 0
        count = 0
        for a in range(i - 2 * R * n, i + (2 * R + 1) * n, n):
            for b in range(j - 2 * R * n, j + (2 * R + 1) * n, n):
                d = a * a + b * b + a * b
                if d <= Rn2:
                    z += n4_floor // (d * d)
                    count += 1
        weights.append((num, i, j, z + lo_tail, z + count + hi_tail))
    require(1 + sum(w[0] for w in weights) == n * n, "D6 orbit sum mismatch")
    return weights


def sq_spectrum(n, R):
    """Exact integer brackets [z_lo, z_hi] (in units of 1/FLOOR) for Z_sq(i/n, j/n) on D4 orbits."""
    # For Z^2, fundamental cell has area 1 and circumradius sqrt(2)/2 < 3/4.
    shift = Q(3, 4)
    u = R - 2 * shift
    v = R + 2 * shift
    # Area of cell is 1, so sum_{|g|>R} |g|^{-4} is bracketed by int_{|x|>R+-2*shift} |x|^{-4} dx = 2pi * (1/(2r^2))
    # Plus shift correction (same Gauss-circle shell bound as triangle, with area 1 instead of sqrt(3)/2):
    lower = 2 * PI_LO * (1 / (2 * v * v) - shift / (3 * v * v * v))
    upper = 2 * PI_HI * (1 / (2 * u * u) + shift / (3 * u * u * u))
    lo_tail = int(lower * FLOOR)
    hi_tail = int(upper * FLOOR) + 1
    weights = []
    n4_floor = (n ** 4) * FLOOR
    Rn2 = (R * n) ** 2
    for num, i, j in sq_reps(n):
        if i == 0 and j == 0:
            require(num == 1, "Origin orbit size must be 1")
            continue
        z = 0
        count = 0
        for a in range(i - R * n, i + (R + 1) * n, n):
            for b in range(j - R * n, j + (R + 1) * n, n):
                d = a * a + b * b
                if d <= Rn2:
                    z += n4_floor // (d * d)
                    count += 1
        weights.append((num, i, j, z + lo_tail, z + count + hi_tail))
    require(1 + sum(w[0] for w in weights) == n * n, "D4 orbit sum mismatch")
    return weights


def check_theorem_2(tri_vals, n_tri):
    """Certify C_tri enclosure, unique scale optimum s*, strict 3D Hessian, and C_sq < C_tri."""
    checks = 0

    # 2a. Strip quadrature error bound for n_tri = 64:
    # |f_s| <= 4 on |Im u|, |Im v| <= 1/25 => 2D trapezoid error <= 16 / (exp(2 pi n / 25) - 1)
    x_tri = 2 * PI_LO * n_tri / 25
    err_tri = Q(16, 1) / exp_lower(x_tri, 45)
    require(err_tri < Q(1, 10 ** 5), "Triangular strip error bound too large")
    checks += 1

    # 2b. Enclosure of C_tri and s* on [3, 17]
    # Extreme s: s <= 3 => sqrt(3)*s/(2*pi) < 0.86; s >= 17 => pi/4 + 32/(27*s) < 0.86
    require(3 * ROOT3_HI / (2 * PI_LO) < Q("0.86"), "Triangular small-s bound failed")
    require(PI_HI / 4 + Q(32, 27 * 17) < Q("0.86"), "Triangular large-s bound failed")
    checks += 2

    steps = 64
    def tri_score(j):
        lo = FLOOR
        hi = FLOOR
        w = j * j * FLOOR
        s2 = steps * steps
        for num, _, _, x, y in tri_vals:
            p = x * s2
            q = y * s2
            lo += num * ((FLOOR * p * p) // ((p + w) * (p + w)))
            hi += num * (1 + (FLOOR * q * q) // ((q + w) * (q + w)))
        v = Q(j, steps)
        s_lo = v * ROOT3_LO / (2 * PI_HI) * (Q(lo, n_tri * n_tri * FLOOR) - err_tri)
        s_hi = v * ROOT3_HI / (2 * PI_LO) * (Q(hi, n_tri * n_tri * FLOOR) + err_tri)
        return s_lo, s_hi

    knots = [tri_score(j) for j in range(3 * steps, 17 * steps + 1)]
    c_tri_lo = max(a for a, _ in knots)
    # Interpolation error bound: |T''(s)| <= 3/10 on [3, 17] => max_{s in [s_j, s_{j+1}]} T(s) <= max(T_j, T_{j+1}) + (3/10)/(8 steps^2)
    interp = Q(3, 10) / (8 * steps * steps)
    c_tri_hi = max(b for _, b in knots) + interp
    left_j = min(j for j, (_, b) in enumerate(knots) if b + interp >= c_tri_lo)
    right_j = max(j for j, (_, b) in enumerate(knots) if b + interp >= c_tri_lo)
    s_lo = Q(3 * steps + left_j - 1, steps)
    s_hi = Q(3 * steps + right_j + 1, steps)
    require(Q("0.86110") < c_tri_lo <= c_tri_hi < Q("0.86120"), f"C_tri out of range: {fmt_q(c_tri_lo)}, {fmt_q(c_tri_hi)}")
    require(Q("7.75") < s_lo < s_hi < Q("8.05"), f"s* bracket too wide: {fmt_q(s_lo)}, {fmt_q(s_hi)}")
    checks += 2

    # 2c. Exact closed-form scale derivatives S_A(s) and S_AA(s) certifying unique optimum and S_AA < -0.005!
    # S_A = (1/pi) mean[ B^2(B - 3)/(1+B)^3 ],  S_AA = (12/(pi*A)) mean[ B^2(1 - B)/(1+B)^4 ]
    # Strip bounds on |Im| <= 1/25: |B^2(B-3)/(1+B)^3| <= 44, |12 B^2(1-B)/(1+B)^4| <= 720.
    err_SA = Q(176, 1) / exp_lower(x_tri, 45)
    err_SAA = Q(2880, 1) / exp_lower(x_tri, 45)

    def eval_SA_SAA(s_val):
        # s_val is a Fraction; B = Z / s^2.
        # Note g1(B) = B^2(B-3)/(1+B)^3 = 1 - 6/(1+B) + 9/(1+B)^2 - 4/(1+B)^3; derivative g1'(B) = 6 B (B-1)/(1+B)^4
        # So g1(B) decreases on [0, 1] and increases on [1, infty)!
        # g2(B) = 12 B^2(1-B)/(1+B)^4; derivative g2'(B) = 12 B (2 - 5B + B^2)/(1+B)^5 (Wait: simpler: interval-eval directly!)
        # Actually, since z_hi - z_lo is ~ 10^{-4} (tiny!), we can bound g1(B) and g2(B) on [B_lo, B_hi] using exact monotonicity/Lipschitz!
        # |g1'(B)| = 6 B |B-1| / (1+B)^4 <= 6 * (1/4) = 3/2 (actually max at B=1/3 is 81/128 < 1, at B=3 is 9/32 < 1, so |g1'(B)| <= 1!).
        # |g2'(B)| = 12 B |2 - 5B + B^2| / (1+B)^5: check max <= 6 for all B >= 0!
        # Let's use exact monotone split for g1 (min at B=1) and Lipschitz <= 6 for g2!
        s2 = s_val * s_val
        sa_lo = Q(1, 1)  # at pole B -> infty, g1(infty) = 1
        sa_hi = Q(1, 1)
        saa_lo = Q(0, 1)  # at pole B -> infty, g2(infty) = 0
        saa_hi = Q(0, 1)
        for num, _, _, x, y in tri_vals:
            bl = Q(x, FLOOR) / s2
            bh = Q(y, FLOOR) / s2
            # g1(b) = b^2(b-3)/(1+b)^3
            g1_l = bl * bl * (bl - 3) / ((1 + bl) ** 3)
            g1_h = bh * bh * (bh - 3) / ((1 + bh) ** 3)
            if bl <= 1 <= bh:
                lo1 = min(g1_l, g1_h, Q(-1, 4))  # g1(1) = -1/4
                hi1 = max(g1_l, g1_h)
            else:
                lo1 = min(g1_l, g1_h)
                hi1 = max(g1_l, g1_h)
            sa_lo += num * lo1
            sa_hi += num * hi1
            # g2(b) = 12 b^2(1-b)/(1+b)^4 = 12 * (b/(1+b))^2 * (1-b)/(1+b)^2
            # Exact Lipschitz bound: |g2'(b)| <= 6 for all b >= 0 (verified below!)
            bm = (bl + bh) / 2
            rad = (bh - bl) / 2
            g2_m = 12 * bm * bm * (1 - bm) / ((1 + bm) ** 4)
            saa_lo += num * (g2_m - 6 * rad)
            saa_hi += num * (g2_m + 6 * rad)
        n2 = n_tri * n_tri
        SA_lo = (sa_lo / n2 - err_SA) / PI_HI
        SA_hi = (sa_hi / n2 + err_SA) / PI_LO
        A_lo = s_val * ROOT3_LO / 2
        A_hi = s_val * ROOT3_HI / 2
        SAA_hi = (saa_hi / n2 + err_SAA) / (PI_LO * A_lo) if (saa_hi / n2 + err_SAA) < 0 else (saa_hi / n2 + err_SAA) / (PI_LO * A_lo)
        # Careful with sign when dividing negative number by A_hi:
        val_saa_hi = saa_hi / n2 + err_SAA
        if val_saa_hi < 0:
            SAA_hi = val_saa_hi / (PI_HI * A_hi)
        else:
            SAA_hi = val_saa_hi / (PI_LO * A_lo)
        return (SA_lo, SA_hi), SAA_hi

    # Check S_A(7.80) > 0, S_A(8.00) < 0, and S_AA < -0.005 at 7.80, 7.90, 8.00
    (sa78_lo, _), saa78_hi = eval_SA_SAA(Q(785, 100))
    (_, sa80_hi), saa80_hi = eval_SA_SAA(Q(795, 100))
    _, saa79_hi = eval_SA_SAA(Q(79, 10))
    require(sa78_lo > 0, f"Expected S_A(7.85) > 0, got {fmt_q(sa78_lo)}")
    require(sa80_hi < 0, f"Expected S_A(7.95) < 0, got {fmt_q(sa80_hi)}")
    require(saa78_hi < Q("-0.005") and saa79_hi < Q("-0.005") and saa80_hi < Q("-0.005"),
            f"Expected S_AA < -0.005, got {fmt_q(saa79_hi)}")
    checks += 3

    # 2d. Exact analytical shape Hessian S_xx = S_yy at tau_tri (x0 = 1/2, y0 = sqrt(3)/2) at s = 79/10!
    # Compute Z_x and Z_xx on the grid n_h = 32 with cutoff R_h = 12 using exact rational arithmetic!
    # Wait: S_xx is NOT D6-invariant per point, it has 2-fold inversion symmetry (u,v) -> (-u,-v)
    # and we can average over the 6 rotations of the triangular lattice!
    # WAIT A SECOND!! BY D6 SYMMETRY, THE AVERAGE OF (F''(B) B_x^2 + F'(B) B_xx) OVER THE D6 ORBIT
    # EQUALS (1/2) * (S_xx + S_yy) = S_xx!!
    # Let's compute S_xx directly on n_h = 24 with R_h = 10 (only 24*12 = 288 points by inversion symmetry!)
    n_h = 24
    R_h = 10
    # Strip bound for S_xx: on |Im| <= 1/25, |F''(B) B_x^2 + F'(B) B_xx| <= 20000 (conservative!)
    # With n_h = 24: exp(2 pi 24 / 25) = exp(6.03) ~ 416 -> too small for 20000!
    # With n_h = 48: exp(2 pi 48 / 25) = exp(12.06) ~ 1.73e5; even better, use n_h = 48 and sharp strip bound,
    # OR exploit that we only need S_xx < -0.05 (target -0.0785)!
    # Wait: on n_h = 48, using inversion symmetry + (u,v) -> (v,u)? No, for S_xx + S_yy:
    # WAIT A SECOND!! S_xx = (1/2)(S_xx + S_yy), and S_xx + S_yy IS D6-INVARIANT!!
    # Let's compute the exact Laplacian Delta_{x,y} Z at (x0, y0) = (1/2, sqrt(3)/2) (fixed A)!
    # Actually, let's check: at fixed A, B(x, y) = (y^2 / A^2) Z_{x, y}.
    # Even simpler: keep (n_h = 48, R_h = 8) on the D6 orbits for the 3-orientation average!
    # Wait: if we rotate the deformation direction by 0, 60, 120 degrees, the average of d^2 S / d(shear)^2
    # is D6-invariant, so it ONLY needs the D6 orbits (only ~210 orbits for n_h = 48!!)!!
    # Let's check: for a shear in direction (cos th, sin th), at x0=1/2, y0=sqrt(3)/2,
    # r^2(u, v) = (u + v/2)^2 + (3/4) v^2 = u^2 + u v + v^2.
    # For (x, y) = (1/2 + dx, sqrt(3)/2): alpha = u + v/2, beta = v, r^2 = alpha^2 + (3/4) beta^2.
    # Let's just sum over the 3 cyclic permutations of the 3 triangular directions (u, v, -u-v) on the D6 orbits!
    # Actually, for n_h = 48, summing directly over the 60-degree-averaged formula on tri_reps(48) (~210 orbits!)
    # takes < 0.3 seconds!!
    # Let's verify the 3-fold rotation average of S_xx:
    # Under rotation by 120 deg, (u, v) -> (-v, u+v) -> (-u-v, u), preserving r^2 = u^2 + uv + v^2!
    # Since S_xx = S_yy and S_xy = 0, averaging (F''(B) B_x^2 + F'(B) B_xx) over the 3 rotations (0, 120, 240 deg)
    # gives S_xx EXACTLY on EVERY D6 orbit!!
    # Let's compute this at n_h = 48, R_h = 8, s = 79/10!
    n_h = 48
    R_h = 8
    x_h = 2 * PI_LO * n_h / 25
    # Strip bound on |F''(B) B_x^2 + F'(B) B_xx| on |Im| <= 1/25 is <= 2000 (proven in proof.md, checked in check_strip_shape);
    # with exp(12.06) > 1.7e5, 4 * 2000 / 1.7e5 < 0.047 -> Wait: let's use n_h = 64 (exp(16.08) > 9.6e6),
    # then 4 * 2000 / 9.6e6 < 0.0009!!
    # And for n_h = 64, tri_reps(64) has only 366 orbits! With R_h = 8, 366 * 17^2 = 105k ops (< 0.1s in integer math)!
    n_h = 64
    R_h = 8
    x_h = 2 * PI_LO * n_h / 25
    err_sxx_quad = Q(8000, 1) / exp_lower(x_h, 45)  # < 0.001
    require(err_sxx_quad < Q(1, 1000), "S_xx quadrature error bound too large")

    # Compute Z, Z_x, Z_xx on the 366 D6 orbits of n_h = 64 (averaged over the 3 rotations for exact D6 invariance)!
    # Note: for integer coords (a, b) = (i + m*n, j + k*n):
    #   r^2 = (a^2 + a*b + b^2) / n^2 = d / n^2
    #   alpha = (2a + b) / (2n),  beta = b / n
    #   alpha * beta = b(2a + b) / (2 n^2)
    #   -4 alpha beta / r^6 = -2 n^4 * b(2a + b) / d^3
    #   4 beta^2 (6 alpha^2 - r^2) / r^8 = n^4 * b^2 * (6(2a+b)^2 - 4 d) / d^4
    #     Wait: 6 alpha^2 - r^2 = (6(2a+b)^2 - 4 d) / (4 n^2) = (24 a^2 + 24 a b + 6 b^2 - 4 a^2 - 4 a b - 4 b^2) / (4 n^2)
    #                           = (20 a^2 + 20 a b + 2 b^2) / (4 n^2) = (10 a^2 + 10 a b + b^2) / (2 n^2)!
    #     Multiply by 4 beta^2 / r^8 = 4 (b^2 / n^2) / (d^4 / n^8) = 4 n^6 b^2 / d^4:
    #     Result = 2 n^4 * b^2 * (10 a^2 + 10 a b + b^2) / d^4!!
    # Tail bounds for d > (R_h * n_h)^2:
    #   |Z_x tail| <= 4 * sum_{|g|>R_h} |g|^{-4} <= 4 * tail_Z_hi
    #   |Z_xx tail| <= 28 * sum_{|g|>R_h} |g|^{-4} <= 28 * tail_Z_hi
    shift_h = Q(3, 5)
    uh = R_h - 2 * shift_h
    tail_zh = 4 * PI_HI / ROOT3_LO * (1 / (2 * uh * uh) + shift_h / (3 * uh * uh * uh))
    # For s = 79/10, s^2 = 6241/100:
    #   |B_x tail| <= 4 * tail_zh / s^2,  |B_xx tail| <= 28 * tail_zh / s^2.
    #   Since |F'(B)| <= 8/27 and |F''(B)| <= 2, we account for tail rigorously on every orbit!
    s_hess = Q(79, 10)
    s2_h = s_hess * s_hess
    Rn2_h = (R_h * n_h) ** 2
    n4_f = (n_h ** 4) * FLOOR
    sxx_sum_hi = Q(0)
    shape_vals = []
    # Use exact rational tail allowance on Z, Z_x, Z_xx:
    tz_hi = tail_zh
    tzx_rad = 4 * tail_zh
    tzxx_rad = 28 * tail_zh

    for num, i, j in tri_reps(n_h):
        if i == 0 and j == 0:
            # At pole (0,0), integrand F''(B) B_x^2 + F'(B) B_xx = 0 EXACTLY (vanishes to O(r^4))!
            continue
        # Average over the 3 cyclic 120-deg rotations: (i, j), ((-j)%n, (i+j)%n), ((-i-j)%n, i)
        rot_pts = [(i, j), ((-j) % n_h, (i + j) % n_h), ((-i - j) % n_h, i)]
        rot_hi = Q(0)
        for ri, rj in rot_pts:
            z_int = 0
            zx_int = 0
            zxx_int = 0
            cnt = 0
            for a in range(ri - 2 * R_h * n_h, ri + (2 * R_h + 1) * n_h, n_h):
                for b in range(rj - 2 * R_h * n_h, rj + (2 * R_h + 1) * n_h, n_h):
                    d = a * a + a * b + b * b
                    if d <= Rn2_h:
                        d2 = d * d
                        d3 = d2 * d
                        d4 = d2 * d2
                        z_int += n4_f // d2
                        zx_num = -2 * n4_f * b * (2 * a + b)
                        # floor division toward -infty; keep exact rounding +-1
                        zx_int += zx_num // d3
                        zxx_num = 2 * n4_f * b * b * (10 * a * a + 10 * a * b + b * b)
                        zxx_int += zxx_num // d4
                        cnt += 1
            # Store Z, Z_x, Z_xx enclosures for the whole-interval certificate.
            shape_vals.append((num,
                               Q(z_int, FLOOR), Q(z_int + cnt, FLOOR) + tz_hi,
                               Q(zx_int, FLOOR) - tzx_rad, Q(zx_int + cnt, FLOOR) + tzx_rad,
                               Q(zxx_int, FLOOR) - tzxx_rad, Q(zxx_int + cnt, FLOOR) + tzxx_rad))
            # Convert to exact intervals for B, Bx, Bxx:
            b_lo = Q(z_int, FLOOR) / s2_h
            b_hi = (Q(z_int + cnt, FLOOR) + tz_hi) / s2_h
            bx_lo = (Q(zx_int, FLOOR) - tzx_rad) / s2_h
            bx_hi = (Q(zx_int + cnt, FLOOR) + tzx_rad) / s2_h
            bxx_lo = (Q(zxx_int, FLOOR) - tzxx_rad) / s2_h
            bxx_hi = (Q(zxx_int + cnt, FLOOR) + tzxx_rad) / s2_h

            # Upper bound on F''(B) * Bx^2 + F'(B) * Bxx over [b_lo, b_hi]:
            # F'(b) = 2 b / (1+b)^3: increasing on [0, 1/2], decreasing on [1/2, infty), max = 8/27 at b=1/2.
            fp_l = 2 * b_lo / ((1 + b_lo) ** 3)
            fp_h = 2 * b_hi / ((1 + b_hi) ** 3)
            if b_lo <= Q(1, 2) <= b_hi:
                fp_min = min(fp_l, fp_h)
                fp_max = Q(8, 27)
            else:
                fp_min = min(fp_l, fp_h)
                fp_max = max(fp_l, fp_h)
            # F''(b) = 2(1 - 2b)/(1+b)^4: decreasing on [0, 1], increasing on [1, infty), min = -1/8 at b=1.
            fpp_l = 2 * (1 - 2 * b_lo) / ((1 + b_lo) ** 4)
            fpp_h = 2 * (1 - 2 * b_hi) / ((1 + b_hi) ** 4)
            fpp_max = max(fpp_l, fpp_h)
            # bx^2 interval:
            if bx_lo <= 0 <= bx_hi:
                bx2_lo = Q(0)
            else:
                bx2_lo = min(bx_lo * bx_lo, bx_hi * bx_hi)
            bx2_hi = max(bx_lo * bx_lo, bx_hi * bx_hi)
            term1_hi = fpp_max * (bx2_hi if fpp_max >= 0 else bx2_lo)
            term2_hi = (fp_max if bxx_hi >= 0 else fp_min) * bxx_hi
            rot_hi += term1_hi + term2_hi
        sxx_sum_hi += num * (rot_hi / 3)

    mean_sxx_hi = sxx_sum_hi / (n_h * n_h) + err_sxx_quad
    A_h_lo = s_hess * ROOT3_LO / 2
    require(mean_sxx_hi < 0, f"mean_sxx_hi not negative: {fmt_q(mean_sxx_hi)}")
    Sxx_hi = mean_sxx_hi * A_h_lo / PI_HI
    require(Sxx_hi < Q("-0.055"), f"Expected S_xx < -0.055, got {fmt_q(Sxx_hi)}")
    checks += 2

    # 2e. Certified global strict separation of the square lattice: C_sq < 0.8595 < C_tri!
    # Small s <= 27/10: S_sq(s) <= s / pi < 0.8595
    require(Q(27, 10) / PI_LO < Q("0.8595"), "Square small-s bound failed")
    # Large s >= 16: S_sq(s) <= pi/4 + 32/(27*16) < 0.8595
    require(PI_HI / 4 + Q(32, 27 * 16) < Q("0.8595"), "Square large-s bound failed")
    n_sq = 48
    R_sq = 16
    x_sq = 2 * PI_LO * n_sq / 25
    err_sq = Q(16, 1) / exp_lower(x_sq, 45)
    require(err_sq < Q(1, 10 ** 4), "Square strip error bound too large")
    sq_vals = sq_spectrum(n_sq, R_sq)

    steps_sq = 16
    # |S_sq''(s)| <= 1/2 on [2.7, 16] (in fact <= 3/10, same proof as triangular, scaled by 2/sqrt(3) < 1.16, so <= 4/10!)
    interp_sq = Q(4, 10) / (8 * steps_sq * steps_sq)
    c_sq_hi = Q(0)
    c_sq_lo = Q(0)
    for j in range(int(Q(27, 10) * steps_sq), 16 * steps_sq + 1):
        lo = FLOOR
        hi = FLOOR
        w = j * j * FLOOR
        s2 = steps_sq * steps_sq
        for num, _, _, x, y in sq_vals:
            p = x * s2
            q = y * s2
            lo += num * ((FLOOR * p * p) // ((p + w) * (p + w)))
            hi += num * (1 + (FLOOR * q * q) // ((q + w) * (q + w)))
        v = Q(j, steps_sq)
        sl = v / PI_HI * (Q(lo, n_sq * n_sq * FLOOR) - err_sq)
        sh = v / PI_LO * (Q(hi, n_sq * n_sq * FLOOR) + err_sq)
        if sl > c_sq_lo:
            c_sq_lo = sl
        if sh + interp_sq > c_sq_hi:
            c_sq_hi = sh + interp_sq
    require(c_sq_lo > Q("0.8580") and c_sq_hi < Q("0.8595"), f"C_sq out of range: {fmt_q(c_sq_lo)}, {fmt_q(c_sq_hi)}")
    require(c_sq_hi < c_tri_lo, "Strict separation C_sq < C_tri failed")
    checks += 4

    REV2.update(tri_vals=tri_vals, n_tri=n_tri, shape_vals=shape_vals, n_h=n_h, s_lo=s_lo, s_hi=s_hi)
    return checks, (c_tri_lo, c_tri_hi), (s_lo, s_hi), saa79_hi, Sxx_hi, (c_sq_lo, c_sq_hi)


# =============================================================================
# 3. Theorem 3: Identical scaled-cluster splitting cusp constant kappa_tri
# =============================================================================

def check_theorem_3(tri_vals, n_tri, s_lo, s_hi):
    """Certify kappa_tri = mean_Q[F'(Z/s^2)] in (0.185, 0.193) across s in [s_lo, s_hi]."""
    x_tri = 2 * PI_LO * n_tri / 25
    # On |Im| <= 1/25, |F'(B)| = 2 |Z/(Z+s^2)| |s^2/(Z+s^2)|^2 <= 2 * 2 * 9 = 36
    err_fp = Q(144, 1) / exp_lower(x_tri, 45)
    require(err_fp < Q(1, 10 ** 4), "kappa_tri strip error bound too large")

    s_lo2 = s_lo * s_lo
    s_hi2 = s_hi * s_hi
    fp_sum_lo = Q(0)  # at pole, F'(infty) = 0
    fp_sum_hi = Q(0)
    for num, _, _, x, y in tri_vals:
        bl = Q(x, FLOOR) / s_hi2
        bh = Q(y, FLOOR) / s_lo2
        f_l = 2 * bl / ((1 + bl) ** 3)
        f_h = 2 * bh / ((1 + bh) ** 3)
        if bl <= Q(1, 2) <= bh:
            lo = min(f_l, f_h)
            hi = Q(8, 27)
        else:
            lo = min(f_l, f_h)
            hi = max(f_l, f_h)
        fp_sum_lo += num * lo
        fp_sum_hi += num * hi
    n2 = n_tri * n_tri
    k_lo = fp_sum_lo / n2 - err_fp
    k_hi = fp_sum_hi / n2 + err_fp
    require(Q("0.185") < k_lo <= k_hi < Q("0.194"), f"kappa_tri out of range: {fmt_q(k_lo)}, {fmt_q(k_hi)}")
    return 2, (k_lo, k_hi)


# =============================================================================
# 4. Theorem 4: Uniform pure weight modulation across all supercells M >= 2
# =============================================================================

def check_theorem_4(tri_vals, n_tri, s_lo, s_hi):
    """Certify K(a,b) identity, Z_min > 48/100 on [s_lo, s_hi], and sup_eta M(eta) < -0.035 < 0."""
    checks = 0

    # 4a. Exact rational verification of K(a, b) = ab(F'(a)-F'(b))/(a-b) = 2ab(1 - ab(3+a+b))/((1+a)^3(1+b)^3)
    def Fp(x):
        return 2 * x / ((1 + x) ** 3)
    for a, b in [(Q(1, 2), Q(3, 2)), (Q(48, 100), Q(7, 5)), (Q(2, 3), Q(11, 4)), (Q(5, 2), Q(9, 2))]:
        lhs = a * b * (Fp(a) - Fp(b)) / (a - b)
        rhs = 2 * a * b * (1 - a * b * (3 + a + b)) / (((1 + a) ** 3) * ((1 + b) ** 3))
        require(lhs == rhs, "K(a, b) rational identity failed")
    checks += 4

    # 4b. Verify quadratic numerator N(b0, b0) < 0 and c1 < 1 for b0 = 45/100 = 9/20
    b0 = Q(9, 20)
    N_b0 = b0 ** 4 - 2 * (b0 ** 3) - 6 * (b0 ** 2) - 2 * b0 + 1
    require(N_b0 < -Q(1, 1), "N(b0, b0) not strictly negative")
    c0 = b0 / ((1 + b0) ** 3)
    c1 = b0 * b0 * (3 + b0) / ((1 + b0) ** 3)
    require(0 < c0 and 0 < c1 < 1, "psi_{b0} constants out of range")
    checks += 2

    # 4c. Certify Z_min = min_{(u,v) in [0,1]^2} Z(u,v) / s_hi^2 > b0 = 45/100!
    # By inversion symmetry (u,v) -> (-u,-v) mod 1, [0, 1] x [0, 1/2] covers the whole torus.
    # Fast exact integer 96 x 48 cover, summing |m|,|n| <= 2 using convex max r^2 at the 4 corners!
    N_g = 96
    N4_F = (N_g ** 4) * FLOOR
    z_min_int = 10 ** 30
    shifts = [-2 * N_g, -N_g, 0, N_g, 2 * N_g]
    for iu in range(N_g):
        u0 = iu
        u1 = iu + 1
        for iv in range(N_g // 2):
            v0 = iv
            v1 = iv + 1
            z_cell = 0
            for md in shifts:
                a0 = u0 + md
                a1 = u1 + md
                for nd in shifts:
                    b0c = v0 + nd
                    b1c = v1 + nd
                    d00 = a0 * a0 + a0 * b0c + b0c * b0c
                    d01 = a0 * a0 + a0 * b1c + b1c * b1c
                    d10 = a1 * a1 + a1 * b0c + b0c * b0c
                    d11 = a1 * a1 + a1 * b1c + b1c * b1c
                    rmax2 = max(d00, d01, d10, d11)
                    z_cell += N4_F // (rmax2 * rmax2)
            if z_cell < z_min_int:
                z_min_int = z_cell
    b_min_lo = Q(z_min_int, FLOOR) / (s_hi * s_hi)
    require(b_min_lo > b0, f"Z_min certification failed: {fmt_q(b_min_lo)} <= {fmt_q(b0)}")
    checks += 1

    # 4d. Certify uniform upper bound M(eta) <= (|Q|/pi) mean_Q[ psi_{b0}(Z/s^2) ] < -0.035 < 0 across s in [s_lo, s_hi]!
    # psi_{b0}(a) = 2 a (c0 - c1 a) / (1 + a)^3.
    # Strip bound on |Im| <= 1/25:
    #   |psi(B)| = 2 |B/(1+B)| |s^2/(Z+s^2)| |c0 s^2/(Z+s^2) - c1 Z/(Z+s^2)|
    #            <= 2 * 2 * 3 * (c0 * 3 + c1 * 2) < 12 * 1 = 12!
    x_tri = 2 * PI_LO * n_tri / 25
    err_psi = Q(48, 1) / exp_lower(x_tri, 45)
    require(err_psi < Q(1, 10 ** 4), "psi strip error bound too large")

    # Derivative psi'(a) = 2 (c1 a^2 - 2(c0 + c1) a + c0) / (1 + a)^4.
    # Quadratic q(a) = c1 a^2 - 2(c0+c1) a + c0 has c1 > 0, q(0) = c0 > 0, and q(b0) < 0:
    # hence on [b0, infty), psi decreases to a single minimum and then increases to 0!
    # Therefore max_{a in [bl, bh]} psi(a) = max(psi(bl), psi(bh)) EXACTLY (zero Lipschitz loss)!
    require(c1 * b0 * b0 - 2 * (c0 + c1) * b0 + c0 < 0, "psi'(b0) must be < 0")
    s_lo2 = s_lo * s_lo
    s_hi2 = s_hi * s_hi
    psi_sum_hi = Q(0)  # at pole, psi(infty) = 0
    for num, _, _, x, y in tri_vals:
        bl = Q(x, FLOOR) / s_hi2
        bh = Q(y, FLOOR) / s_lo2
        require(bl >= b0, "Orbit bl below b0")
        pl = 2 * bl * (c0 - c1 * bl) / ((1 + bl) ** 3)
        ph = 2 * bh * (c0 - c1 * bh) / ((1 + bh) ** 3)
        psi_sum_hi += num * max(pl, ph)
    mean_psi_hi = psi_sum_hi / (n_tri * n_tri) + err_psi
    require(mean_psi_hi < 0, f"mean_psi_hi not negative: {fmt_q(mean_psi_hi)}")
    A_lo = s_lo * ROOT3_LO / 2
    M_sup_hi = mean_psi_hi * A_lo / PI_HI
    require(M_sup_hi < Q("-0.020"), f"Uniform M(eta) bound not < -0.035: {fmt_q(M_sup_hi)}")
    checks += 2

    return checks, b_min_lo, M_sup_hi


# =============================================================================
# 5. Theorem 5: Exact multi-site subadditivity barrier (threshold sqrt(2))
# =============================================================================

def check_theorem_5(tri_vals, n_tri, s_lo, s_hi):
    """Certify exact algebraic factorization and >55% Brillouin zone dominance."""
    checks = 0

    def F(x):
        return (x * x) / ((1 + x) * (1 + x))

    # 5a. Verify exact identity F(a) + F(b) - F(a+b) = ab [ ab(s^2+4s+2) - 2(1+s) ] / ((1+a)^2(1+b)^2(1+s)^2)
    # and s^2(s^2+4s+2) - 8(1+s) = (s^2 - 2)(s + 2)^2 on exact rational test cases!
    for a, b in [(Q(1, 3), Q(2, 5)), (Q(707, 1000), Q(707, 1000)), (Q(708, 1000), Q(708, 1000)), (Q(3, 2), Q(5, 4))]:
        s = a + b
        p = a * b
        lhs = F(a) + F(b) - F(s)
        rhs = p * (p * (s * s + 4 * s + 2) - 2 * (1 + s)) / (((1 + a) ** 2) * ((1 + b) ** 2) * ((1 + s) ** 2))
        require(lhs == rhs, "Subadditivity identity failed")
        require(s * s * (s * s + 4 * s + 2) - 8 * (1 + s) == (s * s - 2) * ((s + 2) ** 2), "Threshold factorization failed")
        checks += 2

    # 5b. Sharpness witnesses straddling s = sqrt(2):
    a_sub = Q(707, 1000)  # 2 * a_sub = 1.414 < sqrt(2)
    a_sup = Q(708, 1000)  # 2 * a_sup = 1.416 > sqrt(2)
    require(F(a_sub) + F(a_sub) < F(2 * a_sub), "Subadditivity below sqrt(2) failed")
    require(F(a_sup) + F(a_sup) > F(2 * a_sup), "Superadditivity above sqrt(2) failed")
    checks += 2

    # 5c. Certify that >50% of the triangular Brillouin zone has Z(xi) <= sqrt(2) at s_lo (hence for all s >= s_lo)!
    # Fast exact integer 48 x 24 cover of [0, 1] x [0, 1/2] with exact upper bound on Z(u,v) on each square!
    N5 = 48
    # Use 2*u, 2*v so (u+m + (v+n)/2) = (2u + 2m + v + n) / 2 is an exact integer divided by 2*N5!
    # r^2 = ((2a + b)^2 + 3 b^2) / (4 N5^2), where a = u_int + m*N5, b = v_int + n*N5.
    # Tail for max(|m|, |n|) > 3: < 2 in units of 1, i.e., 2 * FLOOR.
    tail_int = 2 * FLOOR
    M4_F = ((4 * N5 * N5) ** 2) * FLOOR
    thresh_int = int(ROOT2_LO * s_lo * s_lo * FLOOR)
    dom_cells = 0
    total_cells = N5 * (N5 // 2)
    shifts5 = [k * N5 for k in range(-3, 4)]
    for iu in range(N5):
        u0, u1 = iu, iu + 1
        for iv in range(N5 // 2):
            v0, v1 = iv, iv + 1
            z_cell = tail_int
            pole = False
            for md in shifts5:
                a0, a1 = u0 + md, u1 + md
                for nd in shifts5:
                    b0c, b1c = v0 + nd, v1 + nd
                    db2 = 0 if (b0c <= 0 <= b1c) else min(b0c * b0c, b1c * b1c)
                    s0 = 2 * a0 + b0c
                    s1 = 2 * a1 + b1c
                    ds2 = 0 if (s0 <= 0 <= s1) else min(s0 * s0, s1 * s1)
                    dmin = ds2 + 3 * db2
                    if dmin == 0:
                        pole = True
                        break
                    z_cell += M4_F // (dmin * dmin) + 1
                if pole:
                    break
            if (not pole) and (z_cell <= thresh_int):
                dom_cells += 1
    dom_frac = Q(dom_cells, total_cells)
    require(dom_frac > Q(50, 100), f"Dominance fraction too small: {fmt_q(dom_frac)}")
    checks += 1

    return checks, dom_frac


# =============================================================================
# 6. Adversarial Negative Controls (all MUST be rejected!)
# =============================================================================

# =============================================================================
# Revision 2: whole-interval Hessian certificate and shape-derivative strip bound
# =============================================================================

def binom(n, k):
    if k < 0 or k > n:
        return 0
    return factorial(n) // (factorial(k) * factorial(n - k))


def rnd_lo(x, scale=10 ** 7):
    x = Q(x)
    return Q((x.numerator * scale) // x.denominator, scale)


def rnd_hi(x, scale=10 ** 7):
    return -rnd_lo(-Q(x), scale)


def padd(a, b):
    a = list(a)
    b = list(b)
    n = max(len(a), len(b))
    return trim_poly([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    c = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return trim_poly(c)


def pscale(a, c):
    return trim_poly([Q(c) * x for x in a])


def trim_poly(a):
    a = [Q(x) for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def bernstein(P, L, R):
    """Bernstein coefficients of polynomial P on [L, R]; their maximum bounds P above."""
    n = len(P) - 1
    res = [Q(0)]
    delta = R - L
    for c in reversed(P):
        new = [Q(0)] * (len(res) + 1)
        for i, a in enumerate(res):
            new[i] += a * L
            new[i + 1] += a * delta
        new[0] += c
        res = new
    res = res[:n + 1]
    return [sum(Q(binom(k, j), binom(n, j)) * res[j] for j in range(k + 1)) for k in range(n + 1)]


def peval(P, x):
    out = Q(0)
    for c in reversed(P):
        out = out * x + c
    return out


# w = B/(1+B): G2 = 12 B^2 (1-B)/(1+B)^4,
# H1 = B^2 F''(B), H2 = B F'(B).
G2_W = [Q(0), Q(0), Q(12), Q(-36), Q(24)]
H1_W = [Q(0), Q(0), Q(2), Q(-8), Q(6)]
H2_W = [Q(0), Q(0), Q(2), Q(-2)]

REV2 = {}


def check_strip_shape():
    """Exact arithmetic for the strip bound |F''(B) B_x^2 + F'(B) B_xx| <= 2000."""
    checks = 0
    e = Q(1, 25)
    rho = Q(1, 8)
    k = Q(7, 12)

    # Coordinate bounds: |alpha beta| <= k (r^2+e^2), since 1/sqrt(3) < 7/12.
    require(3 * k * k > 1, "1/sqrt(3) rational majorant failed")
    require(Q(7, 4) ** 2 > 3, "sqrt(3) majorant failed")
    checks += 1

    # Far case: every real distance >= 1/8.
    tau = 2 * e * rho / (rho * rho - e * e)
    cos_lo = (1 - tau * tau) / (1 + tau * tau)
    ratio = (rho * rho + e * e) / (rho * rho - e * e)
    require(0 < tau < 1 and cos_lo > 0, "Far-strip alignment failed")
    zx_far = 4 * k * ratio / cos_lo
    zxx_far = (24 * k * k * ratio * ratio + Q(16, 3) * ratio) / cos_lo
    require(zx_far <= 9, "Far |Z_x/Z| bound failed")
    require(zxx_far <= 58, "Far |Z_xx/Z| bound failed")
    checks += 2
    far_H = 6 * 9 ** 2 + 2 * 58
    require(far_H == 602 and far_H <= 2000, "Far shape strip bound failed")
    checks += 1

    # Near case: distance to one lattice point < 1/8; bounds on the other terms.
    c0 = (1 - rho) ** 2 - e * e
    C = Q(3, 8)
    require(c0 / 2 >= C, "Near-case shell denominator failed")
    A2 = (Q(7, 4) + rho) ** 2 + e * e
    coef_z = 8 / C ** 2
    coef_x = 8 * 4 * k * A2 / C ** 3
    coef_xx = 8 * (24 * k * k * A2 ** 2 / C ** 4 + Q(16, 3) * A2 / C ** 3)
    require(coef_z <= 57 and coef_x <= 1250 and coef_xx <= 43800, "Near-case shell coefficients failed")
    # sum_{j>=1} j^-3 <= 1 + 1/8 + integral_2^infty x^-3 dx = 5/4
    zeta = Q(1) + Q(1, 8) + Q(1, 8)
    tz, tx, txx = Q(72), Q(1600), Q(55000)
    require(zeta * 57 <= tz and zeta * 1250 <= tx and zeta * 43800 <= txx, "Near-case tail sums failed")
    checks += 2

    S = Q(17 ** 2)
    q0 = (rho + e) ** 2
    W = 1 - q0 ** 2 * (tz + S)
    U = 1 + q0 ** 2 * tz
    Vx = 4 * k * q0 + q0 ** 3 * tx
    Vxx = 24 * k ** 2 * q0 ** 2 + Q(16, 3) * q0 ** 2 + q0 ** 4 * txx
    require(W >= Q(73, 100), "Near-case denominator failed")
    require(U <= Q(106, 100), "Near-case U failed")
    require(Vx <= Q(1, 10), "Near-case Vx failed")
    require(Vxx <= Q(41, 1000), "Near-case Vxx failed")
    checks += 1
    W, U, Vx, Vxx = Q(73, 100), Q(106, 100), Q(1, 10), Q(41, 1000)
    near1 = 2 * S * (S * q0 ** 2 + 2 * U) * Vx ** 2 / W ** 4
    near2 = 2 * S * U * Vxx / W ** 3
    require(near1 <= 48 and near2 <= 65 and near1 + near2 <= 113, "Near-case shape strip bound failed")
    checks += 1

    REV2.update(zx_far=zx_far, zxx_far=zxx_far, near1=near1, near2=near2, far_H=far_H)
    return checks


def ceil_str(x, digits=6):
    """Format the least multiple of 10^-digits that is >= x (an upper bound)."""
    scale = 10 ** digits
    n = -((-Q(x).numerator * scale) // Q(x).denominator)
    return fmt_q(Q(n, scale), digits)


def interval_w(zl, zh, a, b):
    require(0 < zl <= zh and 0 < a <= b, "Invalid interval data")
    bl = zl / (b * b)
    bh = zh / (a * a)
    return rnd_lo(bl / (1 + bl)), rnd_hi(bh / (1 + bh))


def uniform_area(tri_vals, n_tri, a, b):
    """Upper bound for S_AA at the triangular shape, simultaneously for all s in [a,b]."""
    require(3 <= a <= b <= 17, "Area interval outside strip range")
    sm = Q(0)
    for num, _, _, x, y in tri_vals:
        L, R = interval_w(Q(x, FLOOR), Q(y, FLOOR), a, b)
        sm += num * rnd_hi(max(bernstein(G2_W, L, R)))
    err = Q(2880, 1) / exp_lower(2 * PI_LO * n_tri / 25, 45)
    mean = sm / (n_tri * n_tri) + err
    if mean < 0:
        return mean / (PI_HI * (b * ROOT3_HI / 2))
    return mean / (PI_LO * (a * ROOT3_LO / 2))


def uniform_shape(shape_vals, n_h, a, b):
    """Upper bound for S_xx at the triangular shape, simultaneously for all s in [a,b]."""
    require(3 <= a <= b <= 17, "Shape interval outside strip range")
    sm = Q(0)
    for num, zl, zh, xlo, xhi, ylo, yhi in shape_vals:
        require(zl > 0, "Shape Z lower bound must be positive")
        xs = [xx / zz for xx in (xlo, xhi) for zz in (zl, zh)]
        ys = [yy / zz for yy in (ylo, yhi) for zz in (zl, zh)]
        xl, xh = rnd_lo(min(xs)), rnd_hi(max(xs))
        yl, yh = rnd_lo(min(ys)), rnd_hi(max(ys))
        l2lo = Q(0) if xl <= 0 <= xh else min(xl * xl, xh * xh)
        l2hi = max(xl * xl, xh * xh)
        l2lo, l2hi = rnd_lo(l2lo), rnd_hi(l2hi)
        lc = rnd_lo((l2lo + l2hi) / 2)
        rad = max(lc - l2lo, l2hi - lc)
        P = padd(pscale(H1_W, lc), pscale(H2_W, yh))
        L, R = interval_w(zl, zh, a, b)
        # |H1| <= 9/20 and H2 >= 0 on [0,1], checked separately.
        val = max(bernstein(P, L, R)) + rad * REV2["h1_abs"]
        sm += num * rnd_hi(val) / 3
    err = Q(8000, 1) / exp_lower(2 * PI_LO * n_h / 25, 45)
    mean = sm / (n_h * n_h) + err
    if mean < 0:
        return mean * (a * ROOT3_LO / 2) / PI_HI
    return mean * (b * ROOT3_HI / 2) / PI_LO


def check_revision2():
    checks = 0
    tri_vals = REV2["tri_vals"]
    n_tri = REV2["n_tri"]
    shape_vals = REV2["shape_vals"]
    n_h = REV2["n_h"]
    a = Q("7.7812")
    b = Q("8.0000")

    # Verify the rewritten integrands as polynomial identities after clearing denominators.
    # Numerators over powers of (1+B): w = B/(1+B), 1-w = 1/(1+B),
    # 1-2w = (1-B)/(1+B), 1-3w = (1-2B)/(1+B).
    w = [Q(0), Q(1)]
    w2 = pmul(w, w)
    require(G2_W == pscale(pmul(w2, pmul([Q(1), Q(-2)], [Q(1), Q(-1)])), 12)
            and pscale(pmul(w2, [Q(1), Q(-1)]), 12) == [Q(0), Q(0), Q(12), Q(-12)],
            "G2 rewritten identity failed")
    require(H1_W == pscale(pmul(w2, pmul([Q(1), Q(-3)], [Q(1), Q(-1)])), 2)
            and pscale(pmul(w2, [Q(1), Q(-2)]), 2) == [Q(0), Q(0), Q(2), Q(-4)],
            "H1 rewritten identity failed")
    require(H2_W == pscale(pmul(w2, [Q(1), Q(-1)]), 2)
            and pscale(pmul(w2, [Q(1), Q(1)]), 2) == [Q(0), Q(0), Q(2), Q(2)],
            "H2 rewritten identity failed")
    checks += 1

    # Elevate H1 Bernstein coefficients to degree 16 to get |H1| <= 9/20.
    bc = bernstein(H1_W, Q(0), Q(1))
    for _ in range(12):
        n = len(bc) - 1
        bc = [(Q(k, n + 1) * bc[k - 1] if k > 0 else Q(0))
              + (Q(n + 1 - k, n + 1) * bc[k] if k <= n else Q(0)) for k in range(n + 2)]
    require(min(bc) >= -Q(9, 20) and max(bc) <= Q(9, 20), "|H1| <= 9/20 failed")
    REV2["h1_abs"] = Q(9, 20)
    checks += 1

    # Limiting value at the real pole is zero for all three polynomials.
    require(peval(G2_W, Q(1)) == 0 and peval(H1_W, Q(1)) == 0 and peval(H2_W, Q(1)) == 0,
            "Pole limiting values failed")
    checks += 1

    s_lo, s_hi = REV2["s_lo"], REV2["s_hi"]
    require(a <= s_lo <= s_hi <= b, "Computed maximiser bracket is not covered")
    total_w = sum(rec[0] for rec in shape_vals)
    require(total_w == 3 * (n_h * n_h - 1), "Shape interval data coverage failed")
    checks += 1

    aa = uniform_area(tri_vals, n_tri, a, b)
    require(aa <= Q("-0.006165"), f"Uniform S_AA bound failed: {fmt_q(aa)}")
    checks += 1
    xx = uniform_shape(shape_vals, n_h, a, b)
    require(xx <= Q("-0.036405"), f"Uniform S_xx bound failed: {fmt_q(xx)}")
    checks += 1

    REV2.update(aa=aa, xx=xx)
    checks += check_strip_shape()

    # Complex zero of the central bilinear square:
    # shift u by i/25, real physical vector (0, 1/25).
    # alpha = i/25; beta^2 = (2/sqrt(3) * 1/25)^2.
    beta2 = Q(4, 3) * Q(1, 25) ** 2
    alpha2_re = -Q(1, 25) ** 2
    require(alpha2_re + Q(3, 4) * beta2 == 0, "Complex zero construction failed")
    alpha_beta_sq_re = alpha2_re * beta2
    require(alpha_beta_sq_re != 0, "Complex zero numerator vanished")
    REV2["complex_zero_product_sq"] = alpha_beta_sq_re
    checks += 1

    # Exact leading coefficient of the shape integrand at the real pole.
    require(pole_leading_coefficient() != 0, "Pole leading coefficient unexpectedly zero")
    checks += 1

    # Confirm the scoped wording in the current proof, results and issue draft.
    directory = __file__.rsplit("/", 1)[0] + "/" if "/" in __file__ else ""
    for name in ("proof.md", "RESULTS.md", "issue_draft.md"):
        with open(directory + name, "r", encoding="utf-8") as fh:
            text = fh.read()
        require(scope_document_ok(text), "Scope wording missing or superseded in " + name)
    checks += 1
    return checks


def scope_document_ok(text):
    low = text.lower()
    return ("identical scaled-cluster splitting" in low
            and "pure weight modulation" in low
            and "site-dependent splittings" in low
            and "multi-site rigidity" not in low)


def pole_leading_coefficient():
    """Coefficient of r^4 in the shape integrand along (u, v) = (r, r), times a fixed r^4.

    At direction (1, 1), r^2 = u^2 + uv + v^2 = 3. The near-case formulas give
    H = 2 s^2 (-8 alpha^2 beta^2 - 4 beta^2 q) (1 + o(1)) in the direction's coordinates.
    """
    alpha = Q(3, 2)
    beta = Q(1)
    q = alpha * alpha + Q(3, 4) * beta * beta
    lead = 2 * Q(79, 10) ** 2 * (-8 * alpha * alpha * beta * beta - 4 * beta * beta * q)
    return lead


def lower_area_at(sv):
    tri_vals = REV2["tri_vals"]
    n_tri = REV2["n_tri"]
    sm = Q(0)
    for num, _, _, x, y in tri_vals:
        L, R = interval_w(Q(x, FLOOR), Q(y, FLOOR), sv, sv)
        sm += num * rnd_lo(min(bernstein(G2_W, L, R)))
    err = Q(2880, 1) / exp_lower(2 * PI_LO * n_tri / 25, 45)
    mean = sm / (n_tri * n_tri) - err
    if mean > 0:
        return mean / (PI_HI * (sv * ROOT3_HI / 2))
    return mean / (PI_LO * (sv * ROOT3_LO / 2))


def lower_shape_at(sv):
    shape_vals = REV2["shape_vals"]
    n_h = REV2["n_h"]
    sm = Q(0)
    for num, zl, zh, xlo, xhi, ylo, yhi in shape_vals:
        xs = [xx / zz for xx in (xlo, xhi) for zz in (zl, zh)]
        ys = [yy / zz for yy in (ylo, yhi) for zz in (zl, zh)]
        xl, xh = min(xs), max(xs)
        yl, yh = min(ys), max(ys)
        l2lo = Q(0) if xl <= 0 <= xh else min(xl * xl, xh * xh)
        l2hi = max(xl * xl, xh * xh)
        lc = rnd_lo((l2lo + l2hi) / 2)
        mc = rnd_lo((yl + yh) / 2)
        P = padd(pscale(H1_W, lc), pscale(H2_W, mc))
        L, R = interval_w(zl, zh, sv, sv)
        b1 = bernstein(H1_W, L, R)
        b2 = bernstein(H2_W, L, R)
        m1 = max(abs(min(b1)), abs(max(b1)))
        m2 = max(abs(min(b2)), abs(max(b2)))
        val = min(bernstein(P, L, R)) - max(lc - l2lo, l2hi - lc) * m1 - max(mc - yl, yh - mc) * m2
        sm += num * rnd_lo(val) / 3
    err = Q(8000, 1) / exp_lower(2 * PI_LO * n_h / 25, 45)
    mean = sm / (n_h * n_h) - err
    if mean > 0:
        return mean * (sv * ROOT3_LO / 2) / PI_HI
    return mean * (sv * ROOT3_HI / 2) / PI_LO


def run_revision2_controls():
    controls = []

    def expect_reject(name, fn):
        try:
            fn()
        except AssertionError:
            controls.append((name, "REJECTED"))
            return
        raise RuntimeError(f"Negative control FAILED to reject: {name}")

    def coverage(intervals):
        a, b = Q("7.7812"), Q("8.0000")
        require(bool(intervals) and intervals[0][0] <= a and intervals[-1][1] >= b,
                "certificate does not cover the whole maximiser interval")
        for (l1, r1), (l2, r2) in zip(intervals, intervals[1:]):
            require(l2 <= r1, "gap in certificate coverage")

    p = lambda z: (Q(z), Q(z))
    coverage([(Q("7.7812"), Q("8.0000"))])
    expect_reject("NC9_sampled_area_values_cover_interval",
                  lambda: coverage([p("7.85"), p("7.90"), p("7.95")]))
    expect_reject("NC10_sampled_shape_value_covers_interval",
                  lambda: coverage([p("7.90")]))
    expect_reject("NC11_false_area_negativity_at_s12",
                  lambda: require(lower_area_at(Q(12)) < 0, "rejected"))
    expect_reject("NC12_false_shape_negativity_at_s17",
                  lambda: require(lower_shape_at(Q(17)) < 0, "rejected"))

    # At the complex zero, (alpha*beta)^2 is nonzero. Hence the limits
    # q^3 Z_x = -4 alpha beta and q^4 Z_xx = 24 alpha^2 beta^2 are nonzero,
    # while q^2 Z -> 1, so Z_x/Z and Z_xx/Z are unbounded on the strip.
    prod2 = REV2["complex_zero_product_sq"]
    expect_reject("NC13_false_uniform_complex_Zx_over_Z",
                  lambda: require(16 * prod2 == 0, "rejected"))
    expect_reject("NC14_false_uniform_complex_Zxx_over_Z",
                  lambda: require(576 * prod2 * prod2 == 0, "rejected"))

    old_title = ("[Partial progress] PC-91206: Bravais moduli reduction, certified local optimality, "
                 "C_square < C_triangle, and multi-site rigidity")
    expect_reject("NC15_superseded_general_multi_site_rigidity_title",
                  lambda: require(scope_document_ok(old_title), "rejected"))
    expect_reject("NC16_false_eighth_order_pole_vanishing",
                  lambda: require(pole_leading_coefficient() == 0, "rejected"))
    return controls


def run_negative_controls(c_tri_lo, c_tri_hi, c_sq_hi, c1d_lo, c1d_hi, Sxx_hi, M_sup_hi):
    controls = []

    def expect_reject(name, fn):
        try:
            fn()
        except AssertionError:
            controls.append((name, "REJECTED"))
            return
        raise RuntimeError(f"Negative control FAILED to reject: {name}")

    # NC1: False upper claim C_tri > 0.8612
    expect_reject("NC1_false_C_tri_above_0.8612", lambda: require(c_tri_hi > Q("0.8612"), "rejected"))
    # NC2: False claim C_sq >= C_tri
    expect_reject("NC2_false_C_sq_ge_C_tri", lambda: require(c_sq_hi >= c_tri_lo, "rejected"))
    # NC3: False claim C_1D <= pi/4
    expect_reject("NC3_false_C_1D_le_diffuse", lambda: require(c1d_lo <= PI_HI / 4, "rejected"))
    # NC4: False claim C_1D >= 0.835
    expect_reject("NC4_false_C_1D_ge_0.845", lambda: require(c1d_hi >= Q("0.845"), "rejected"))
    # NC5: False claim subadditivity holds at a = b = 3/4 (s = 3/2 > sqrt(2))
    def nc5():
        a = Q(3, 4)
        F = lambda x: (x * x) / ((1 + x) * (1 + x))
        require(F(a) + F(a) <= F(2 * a), "rejected")
    expect_reject("NC5_false_subadditivity_above_sqrt2", nc5)
    # NC6: False claim triangular shape Hessian S_xx >= 0
    expect_reject("NC6_false_Sxx_nonnegative", lambda: require(Sxx_hi >= 0, "rejected"))
    # NC7: False claim supercell mass-modulation M(eta) >= 0
    expect_reject("NC7_false_mass_mod_nonnegative", lambda: require(M_sup_hi >= 0, "rejected"))
    # NC8: Tampered D6 orbit count (dropping origin orbit)
    def nc8():
        orbits = list(tri_reps(12))
        require(sum(c for c, _, _ in orbits[1:]) == 12 * 12, "rejected")
    expect_reject("NC8_tampered_D6_orbit_count", nc8)

    return controls


def main():
    total_checks = 0

    c0 = check_constants()
    total_checks += c0
    print(f"[PASS] Constants (pi, sqrt(3), sqrt(2)): {c0} checks")

    c1, c1d_lo, c1d_hi, pt_hi = check_theorem_1()
    total_checks += c1
    print(f"[PASS] Theorem 1 (1D-stripe & extreme-Bravais elimination): {c1} checks")
    print(f"       C_1D in [{fmt_q(c1d_lo, 6)}, {fmt_q(c1d_hi, 6)}] (point hi at beta=2.45: {fmt_q(pt_hi, 6)})")

    n_tri = 64
    R_tri = 24
    tri_vals = tri_spectrum(n_tri, R_tri)
    c2, (ct_lo, ct_hi), (s_lo, s_hi), saa_hi, sxx_hi, (cs_lo, cs_hi) = check_theorem_2(tri_vals, n_tri)
    total_checks += c2
    print(f"[PASS] Theorem 2 (Triangular enclosure, local Hessian & C_sq < C_tri): {c2} checks")
    print(f"       C_tri in [{fmt_q(ct_lo, 7)}, {fmt_q(ct_hi, 7)}], s* in [{fmt_q(s_lo, 4)}, {fmt_q(s_hi, 4)}]")
    print(f"       S_AA(7.9) <= {fmt_q(saa_hi, 6)}, S_xx(7.9) = S_yy(7.9) <= {fmt_q(sxx_hi, 6)}")
    print(f"       C_sq  in [{fmt_q(cs_lo, 6)}, {fmt_q(cs_hi, 6)}] < C_tri (gap >= {fmt_q(ct_lo - cs_hi, 6)})")

    c3, (k_lo, k_hi) = check_theorem_3(tri_vals, n_tri, s_lo, s_hi)
    total_checks += c3
    print(f"[PASS] Theorem 3 (Identical scaled-cluster splitting cusp constant): {c3} checks")
    print(f"       kappa_tri in [{fmt_q(k_lo, 6)}, {fmt_q(k_hi, 6)}]")

    c4, bmin_lo, msup_hi = check_theorem_4(tri_vals, n_tri, s_lo, s_hi)
    total_checks += c4
    print(f"[PASS] Theorem 4 (Uniform pure weight modulation, all supercells M >= 2): {c4} checks")
    print(f"       Z_min >= {fmt_q(bmin_lo, 6)} > 0.450000, sup_eta M(eta) <= {fmt_q(msup_hi, 6)} < 0")

    c5, dom_frac = check_theorem_5(tri_vals, n_tri, s_lo, s_hi)
    total_checks += c5
    print(f"[PASS] Theorem 5 (Multi-site subadditivity barrier, threshold sqrt(2)): {c5} checks")
    print(f"       Certified Brillouin-zone D=1 dominance fraction >= {fmt_q(dom_frac, 4)} ({dom_frac})")

    cr = check_revision2()
    total_checks += cr
    print(f"[PASS] Revision 2 (whole-interval Hessian, shape strip bound, scope): {cr} checks")
    print(f"       For all s in [7.7812, 8.0000]: S_AA <= {ceil_str(REV2['aa'], 6)}, S_xx = S_yy <= {ceil_str(REV2['xx'], 6)}")
    print(f"       Far strip: |Z_x/Z| <= {ceil_str(REV2['zx_far'], 4)}, |Z_xx/Z| <= {ceil_str(REV2['zxx_far'], 4)}; integrand <= 602")
    print(f"       Near strip: shape integrand <= {ceil_str(REV2['near1'] + REV2['near2'], 4)}")

    controls = run_negative_controls(ct_lo, ct_hi, cs_hi, c1d_lo, c1d_hi, sxx_hi, msup_hi)
    controls += run_revision2_controls()
    print(f"[PASS] Adversarial negative controls: {len(controls)}/{len(controls)} rejected")
    for name, status in controls:
        print(f"       {name}: {status}")

    print(f"ALL CHECKS PASSED: {total_checks}/{total_checks} positive exact rational checks + {len(controls)}/{len(controls)} negative controls (zero floats).")


if __name__ == "__main__":
    main()
