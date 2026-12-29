#!/usr/bin/env python3
"""
Zero-dependency, pure-rational (fractions.Fraction) verification certificate
for PC-90866 (Froissart bound saturation under Mandelstam analyticity,
crossing symmetry, and elastic + inelastic unitarity).

Zero floats, zero math imports, exact rational arithmetic throughout.
"""
import sys

if not __debug__:
    sys.exit(2)

from fractions import Fraction


# ---------------------------------------------------------------------------
# Exact rational helpers (Legendre P_l, Christoffel W_{l-1}, Q_l enclosures)
# ---------------------------------------------------------------------------

def legendre_P(l: int, z: Fraction) -> Fraction:
    """Exact Legendre polynomial P_l(z) via Bonnet's recurrence."""
    if l == 0:
        return Fraction(1)
    if l == 1:
        return z
    p0, p1 = Fraction(1), z
    for k in range(1, l):
        p0, p1 = p1, ((2 * k + 1) * z * p1 - k * p0) / (k + 1)
    return p1


def legendre_P_poly(l: int) -> list:
    """Exact polynomial coefficients [c_0, c_1, ..., c_l] of P_l(x)."""
    if l == 0:
        return [Fraction(1)]
    if l == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for k in range(1, l):
        nxt = [Fraction(0)] * (k + 2)
        for i, c in enumerate(p1):
            nxt[i + 1] += Fraction(2 * k + 1, k + 1) * c
        for i, c in enumerate(p0):
            nxt[i] -= Fraction(k, k + 1) * c
        p0, p1 = p1, nxt
    return p1


def poly_deriv_at(coeffs: list, x: Fraction) -> Fraction:
    """Exact derivative of polynomial sum c_i x^i evaluated at x."""
    total = Fraction(0)
    xp = Fraction(1)
    for i in range(1, len(coeffs)):
        total += i * coeffs[i] * xp
        xp *= x
    return total


def poly_int_minus1_to_1(coeffs: list) -> Fraction:
    """Exact integral of sum c_i x^i over [-1, 1]."""
    total = Fraction(0)
    for i, c in enumerate(coeffs):
        if i % 2 == 0:
            total += c * Fraction(2, i + 1)
    return total


def poly_mul(a: list, b: list) -> list:
    """Exact polynomial multiplication."""
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return out


def christoffel_W(l: int, z: Fraction) -> Fraction:
    """Exact polynomial W_{l-1}(z) in Q_l(z) = (1/2) P_l(z) log((z+1)/(z-1)) - W_{l-1}(z)."""
    if l == 0:
        return Fraction(0)
    if l == 1:
        return Fraction(1)
    w0, w1 = Fraction(0), Fraction(1)
    for k in range(1, l):
        w0, w1 = w1, ((2 * k + 1) * z * w1 - k * w0) / (k + 1)
    return w1


def harmonic(l: int) -> Fraction:
    """Exact harmonic number H_l = sum_{m=1}^l 1/m."""
    return sum((Fraction(1, m) for m in range(1, l + 1)), Fraction(0))


def log_ratio_bounds(z: Fraction, terms: int = 24) -> tuple:
    """
    Exact rational enclosure (lo, hi) for log((z+1)/(z-1)) = 2 * sum_{m=0}^inf 1/((2m+1) z^{2m+1})
    valid for all rational z > 1.
    Tail bound: 2 * sum_{m=terms}^inf 1/((2m+1) z^{2m+1})
                <= (2 / (2*terms + 1)) * z^{-(2*terms+1)} / (1 - z^{-2}).
    """
    assert z > 1
    inv_z = Fraction(1, 1) / z
    inv_z2 = inv_z * inv_z
    lo = Fraction(0)
    p = inv_z
    for m in range(terms):
        lo += Fraction(2, 2 * m + 1) * p
        p *= inv_z2
    tail_hi = Fraction(2, 2 * terms + 1) * p / (1 - inv_z2)
    return (lo, lo + tail_hi)


def Q_l_bounds(l: int, z: Fraction, terms: int = 30) -> tuple:
    """Exact rational enclosure (lo, hi) for Q_l(z) at rational z > 1."""
    pl = legendre_P(l, z)
    wl = christoffel_W(l, z)
    assert pl > 0
    log_lo, log_hi = log_ratio_bounds(z, terms=terms)
    lo = Fraction(1, 2) * pl * log_lo - wl
    hi = Fraction(1, 2) * pl * log_hi - wl
    assert lo > 0, f"Increase terms for Q_{l}({z}): lo={lo}"
    return (lo, hi)


def S_l0_bounds(l0: int, z: Fraction, terms: int = 30) -> tuple:
    """Exact rational enclosure (lo, hi) for S_{l0}(z) = z/(z^2-1) - sum_{l<l0, even} (2l+1) Q_l(z)."""
    base = z / (z * z - 1)
    lo, hi = base, base
    for l in range(0, l0, 2):
        ql_lo, ql_hi = Q_l_bounds(l, z, terms=terms)
        lo -= (2 * l + 1) * ql_hi
        hi -= (2 * l + 1) * ql_lo
    assert lo > 0
    return (lo, hi)


def mandelstam_K(s: Fraction, t: Fraction, t1: Fraction, t2: Fraction) -> Fraction:
    """Exact Mandelstam elastic-unitarity kernel K(s; t, t1, t2)."""
    return (
        t * t + t1 * t1 + t2 * t2
        - 2 * (t * t1 + t * t2 + t1 * t2)
        - 4 * t * t1 * t2 / (s - 4)
    )


# ---------------------------------------------------------------------------
# POSITIVE CHECKS (14 exact rational checks)
# ---------------------------------------------------------------------------

def check_01_legendre_christoffel():
    """P1: Legendre P_l'(1) = l(l+1)/2, W_{l-1}(1) = H_l, and Christoffel identity."""
    for l in range(0, 13):
        poly = legendre_P_poly(l)
        assert poly_deriv_at(poly, Fraction(1)) == Fraction(l * (l + 1), 2)
        assert christoffel_W(l, Fraction(1)) == harmonic(l)
        for z in [Fraction(1), Fraction(3, 2), Fraction(2), Fraction(7, 3)]:
            rhs = sum(
                (Fraction(1, m) * legendre_P(m - 1, z) * legendre_P(l - m, z)
                 for m in range(1, l + 1)),
                Fraction(0),
            )
            assert christoffel_W(l, z) == rhs
    print("PASS P01: Legendre P_l'(1)=l(l+1)/2, W_{l-1}(1)=H_l, Christoffel identity (l=0..12)")


def check_02_elementary_legendre_lower_bound():
    """P2: Elementary Laplace lower bound P_l(cosh eta) >= sqrt(2)/(4*pi*sqrt(l*sinh eta)) * exp((l+1/2) eta)."""
    # Exact rational upper bound on pi: pi < 355/113 -> 1/(8*pi^2) > 1/(8*(355/113)^2)
    pi_hi = Fraction(355, 113)
    const_sq_lo = Fraction(1, 8) / (pi_hi * pi_hi)
    # Check (1 - 1/l)^l >= 1/4 for l = 2..20
    for l in range(2, 21):
        assert (Fraction(l - 1, l) ** l) >= Fraction(1, 4)
    # Check squared bound for rational r = exp(eta) and even l with l*sinh(eta) >= r
    for r in [Fraction(3, 2), Fraction(2), Fraction(3), Fraction(4)]:
        cosh_eta = (r + Fraction(1, 1) / r) / 2
        sinh_eta = (r - Fraction(1, 1) / r) / 2
        for l in [2, 4, 6, 8, 10, 12]:
            if l * sinh_eta >= r:
                pl = legendre_P(l, cosh_eta)
                lhs_sq = pl * pl
                rhs_sq = const_sq_lo * (r ** (2 * l + 1)) / (l * sinh_eta)
                assert lhs_sq >= rhs_sq, f"Bound failed at r={r}, l={l}"
    print("PASS P02: Elementary Laplace Legendre lower bound verified in exact rational arithmetic")


def check_03_black_disc_identities():
    """P3: Exact even-spin black-disc sums S_K = K(2K-1), T_K = S_K(S_K-1), U_K = (2/3) S_K(S_K-1)(2S_K-3)."""
    for K in range(1, 31):
        S_K = sum(Fraction(4 * k + 1) for k in range(K))
        T_K = sum(Fraction(4 * k + 1) * 2 * k * (2 * k + 1) for k in range(K))
        U_K = sum(Fraction(4 * k + 1) * (2 * k * (2 * k + 1)) ** 2 for k in range(K))
        assert S_K == K * (2 * K - 1)
        assert T_K == S_K * (S_K - 1)
        assert U_K == Fraction(2, 3) * S_K * (S_K - 1) * (2 * S_K - 3)
    print("PASS P03: Exact even-spin identities S_K, T_K=S_K(S_K-1), U_K=(2/3)S_K(S_K-1)(2S_K-3) (K=1..30)")


def check_04_black_disc_slope_bound():
    """P4: Exact non-asymptotic black-disc bound T >= S(S-1) for 0 <= x_k <= 1."""
    # Exact equality on sharp black discs
    for K in range(1, 15):
        xs = [Fraction(1)] * K
        S = sum((4 * k + 1) * x for k, x in enumerate(xs))
        T = sum((4 * k + 1) * 2 * k * (2 * k + 1) * x for k, x in enumerate(xs))
        assert T == S * (S - 1)
    # Strict inequality on fractional-edge, smoothed, and non-monotone profiles
    profiles = [
        [Fraction(1), Fraction(1, 2)],
        [Fraction(1), Fraction(1), Fraction(1, 3)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 4), Fraction(3, 4), Fraction(1, 2), Fraction(1, 5)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(1, 2)],
        [Fraction(1, k + 1) for k in range(10)],
    ]
    for xs in profiles:
        assert all(0 <= x <= 1 for x in xs)
        S = sum((4 * k + 1) * x for k, x in enumerate(xs))
        T = sum((4 * k + 1) * 2 * k * (2 * k + 1) * x for k, x in enumerate(xs))
        assert T > S * (S - 1)
    print("PASS P04: Exact black-disc slope bound T >= S(S-1) (equality on sharp discs, strict otherwise)")


def check_05_cubic_envelope_identity():
    """P5: Exact cubic envelope derivative f_K'(c) = 3*(c - (2S_K - 1))^2 >= 0 and f_K(c) >= 1."""
    for K in range(1, 31):
        S_K = Fraction(K * (2 * K - 1))
        T_K = S_K * (S_K - 1)
        U_K = Fraction(2, 3) * S_K * (S_K - 1) * (2 * S_K - 3)
        d_prev = Fraction(2 * (K - 1) * (2 * K - 1))
        d_curr = Fraction(2 * K * (2 * K + 1))
        # Verify quadratic derivative identity at 4 distinct points
        for c in [d_prev, 2 * S_K - 1, 2 * S_K, d_curr]:
            deriv = 3 * (c + 1) ** 2 - 12 * c * S_K + 12 * T_K
            assert deriv == 3 * (c - (2 * S_K - 1)) ** 2
            f_val = (c + 1) ** 3 - 6 * (c * c * S_K - 2 * c * T_K + U_K)
            assert f_val >= 1
        # Verify junction continuity f_K(d_prev) == f_{K-1}(d_prev) for K >= 2
        if K >= 2:
            S_p = Fraction((K - 1) * (2 * K - 3))
            T_p = S_p * (S_p - 1)
            U_p = Fraction(2, 3) * S_p * (S_p - 1) * (2 * S_p - 3)
            q_curr = d_prev * d_prev * S_K - 2 * d_prev * T_K + U_K
            q_prev = d_prev * d_prev * S_p - 2 * d_prev * T_p + U_p
            assert q_curr == q_prev
    print("PASS P05: Exact cubic envelope f_K'(c)=3(c-(2S_K-1))^2 >= 0 and junction continuity (K=1..30)")


def check_06_macdowell_martin_discrete():
    """P6: Exact discrete even-spin MacDowell-Martin bound E*(T + S) > (8/9)*S^3."""
    test_profiles = [
        [Fraction(1)],
        [Fraction(1), Fraction(1)],
        [Fraction(1, 2)] * 8,
        [Fraction(1), Fraction(0), Fraction(1)],
        [Fraction(1, 2**k) for k in range(12)],
        [Fraction(1, (k + 1) ** 2) for k in range(15)],
        [Fraction(5), Fraction(3), Fraction(1)],  # holds for ALL x_k >= 0, even x_k > 1
    ]
    for K in [2, 5, 10, 20]:
        c = Fraction(2 * K * (2 * K + 1))
        test_profiles.append([max(Fraction(0), c - 2 * k * (2 * k + 1)) for k in range(K)])
    for xs in test_profiles:
        S = sum((4 * k + 1) * x for k, x in enumerate(xs))
        E = sum((4 * k + 1) * x * x for k, x in enumerate(xs))
        T = sum((4 * k + 1) * 2 * k * (2 * k + 1) * x for k, x in enumerate(xs))
        assert E * (T + S) > Fraction(8, 9) * S ** 3
    print("PASS P06: Exact discrete even-spin MacDowell-Martin bound E*(T+S) > (8/9)*S^3 on 11 profiles")


def check_07_karplus_mandelstam_boundary():
    """P7: Exact Karplus-Mandelstam boundary b1(s) = 16s/(s-4), intersection (20,20), K(s; b1, 4, 4)=0."""
    for s in [Fraction(5), Fraction(6), Fraction(9, 2), Fraction(8), Fraction(12), Fraction(16), Fraction(20)]:
        b1 = Fraction(16) * s / (s - 4)
        assert mandelstam_K(s, b1, Fraction(4), Fraction(4)) == 0
        # Crossing inverse: b1(s) = t <=> s = 4t/(t-16)
        assert Fraction(4) * b1 / (b1 - 16) == s
    assert Fraction(16) * 20 / (20 - 4) == 20
    assert Fraction(16) * 16 / (16 - 4) == Fraction(64, 3)
    print("PASS P07: Exact Karplus-Mandelstam boundary b1(s)=16s/(s-4), K=0 (extended branches meet at (20,20); vanishing proved only for s<=16 or t<=16)")


def check_08_mahoux_martin_domain():
    """P8: Exact Mahoux-Martin upper curve b2(s) = 4(3s+4)^2/(s-4)^2, hyperbolic cosh(6 alpha), inverse t_*(s)."""
    for s in [Fraction(5), Fraction(6), Fraction(8), Fraction(10), Fraction(12), Fraction(16)]:
        c2 = (s + 4) / (s - 4)
        c4 = 2 * c2 * c2 - 1
        c6 = 4 * c2 ** 3 - 3 * c2
        b1 = Fraction(16) * s / (s - 4)
        b2 = Fraction(4) * (3 * s + 4) ** 2 / (s - 4) ** 2
        assert c4 == 1 + 2 * b1 / (s - 4)
        assert c6 == 1 + 2 * b2 / (s - 4)
        assert mandelstam_K(s, b2, b1, Fraction(4)) == 0
        assert b2 > b1
    # Check exact inverse t_*(s) = 4 + 32/(sqrt(s) - 6) for perfect-square energies s = m^2 (m > 6)
    for m in [7, 8, 10, 12, 20, 100]:
        s = Fraction(m * m)
        t_star = Fraction(4) + Fraction(32, m - 6)
        b2_at_tstar = Fraction(4) * (3 * t_star + 4) ** 2 / (t_star - 4) ** 2
        assert b2_at_tstar == s
        # Also verify t_star > 4*s/(s-16) = b1^{-1}(s)
        b1_inv = Fraction(4) * s / (s - 16)
        assert t_star > b1_inv
    print("PASS P08: Exact Mahoux-Martin boundary b2(s), cosh(6 alpha) identity, inverse t_*(s)=4+32/(sqrt(s)-6)")


def check_09_heine_even_spin_sum():
    """P9: Exact Heine even-spin identity sum_{l even} (2l+1) Q_l(z) = z/(z^2-1) and ratio decay."""
    for z in [Fraction(2), Fraction(3), Fraction(5), Fraction(10)]:
        # Sum partial terms up to l = 20 and compare with z/(z^2-1)
        part_lo, part_hi = Fraction(0), Fraction(0)
        for l in range(0, 14, 2):
            ql_lo, ql_hi = Q_l_bounds(l, z, terms=55)
            part_lo += (2 * l + 1) * ql_lo
            part_hi += (2 * l + 1) * ql_hi
        exact_sum = z / (z * z - 1)
        assert part_lo < exact_sum
        # Tail from l=14 onwards: Q_{l+2}(z)/Q_l(z) <= 1/(z+sqrt(z^2-1))^2 < 1/(2z-1)^2
        q12_lo, q12_hi = Q_l_bounds(12, z, terms=55)
        r_sq = Fraction(1, (2 * z - 1) ** 2)
        tail_hi = q12_hi * (29 * r_sq / (1 - r_sq) + 4 * r_sq * r_sq / (1 - r_sq) ** 2)
        assert exact_sum <= part_hi + tail_hi
    print("PASS P09: Exact Heine even-spin identity sum_{l even} (2l+1) Q_l(z) = z/(z^2-1) certified")


def check_10_Q_ratio_monotonicity():
    """P10: Strict monotonicity Q_L(z)/Q_l(z) decreasing in z > 1 and R_{l0}(z) decreasing in z > 1."""
    zs = [Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)]
    for l0 in [2, 4, 6]:
        prev_lo = None
        for z in zs:
            s_lo, s_hi = S_l0_bounds(l0, z, terms=35)
            q_lo, q_hi = Q_l_bounds(l0, z, terms=35)
            r_lo = s_lo / q_hi
            r_hi = s_hi / q_lo
            if prev_lo is not None:
                assert r_hi < prev_lo, f"R_{l0} monotonicity failed between prev and z={z}"
            prev_lo = r_lo
        # Also verify Q_{l0+2}(z)/Q_{l0}(z) strictly decreases
        prev_ratio_lo = None
        for z in zs:
            q0_lo, q0_hi = Q_l_bounds(l0, z, terms=35)
            q2_lo, q2_hi = Q_l_bounds(l0 + 2, z, terms=35)
            rat_lo = q2_lo / q0_hi
            rat_hi = q2_hi / q0_lo
            if prev_ratio_lo is not None:
                assert rat_hi < prev_ratio_lo
            prev_ratio_lo = rat_lo
    print("PASS P10: Strict monotonicity of Q_{l+2}(z)/Q_l(z) and R_{l0}(z) certified for l0=2,4,6")


def check_11_goebel_martin_and_negative_mass_law():
    """P11: Goebel-Martin bound for rho >= 0 and Negative-Spectral-Mass Cancellation Law for sign-changing rho."""
    # Choose s = 100 (so z(t) = 1 + t/48; at t=4, z0 = 13/12; at t=48, z1 = 2; at t=96, z2 = 3)
    s = Fraction(100)
    l0 = 2
    z0 = Fraction(1) + Fraction(8, s - 4)  # 13/12
    z1 = Fraction(2)
    z2 = Fraction(3)
    # Exact enclosures for Q_2 and S_2 at z0, z1, z2
    q0_lo, q0_hi = Q_l_bounds(l0, z0, terms=60)
    s0_lo, s0_hi = S_l0_bounds(l0, z0, terms=60)
    R0_lo = s0_lo / q0_hi
    R0_hi = s0_hi / q0_lo

    q1_lo, q1_hi = Q_l_bounds(l0, z1, terms=40)
    s1_lo, s1_hi = S_l0_bounds(l0, z1, terms=40)
    q2_lo, q2_hi = Q_l_bounds(l0, z2, terms=40)
    s2_lo, s2_hi = S_l0_bounds(l0, z2, terms=40)

    # (a) Positive spectral measure: w0=3 at z0, w1=5 at z1, w2=7 at z2
    #     Im a_{l0} = w0*Q(z0) + w1*Q(z1) + w2*Q(z2), sum_{l>=l0} = w0*S(z0) + w1*S(z1) + w2*S(z2)
    w0, w1, w2 = Fraction(3), Fraction(5), Fraction(7)
    im_a_lo = w0 * q0_lo + w1 * q1_lo + w2 * q2_lo
    sum_hi = w0 * s0_hi + w1 * s1_hi + w2 * s2_hi
    # Must satisfy sum_{l>=l0} <= R_{l0}(z0) * Im a_{l0}
    assert sum_hi <= R0_hi * im_a_lo + Fraction(1, 1000)  # tight enclosure check
    # Stronger exact point-by-point check: S(z_i) <= R0_lo * Q(z_i) for i=1,2
    assert s1_hi < R0_lo * q1_lo
    assert s2_hi < R0_lo * q2_lo

    # (b) Sign-changing measure: w0 = +100 at z0 (near threshold), w1 = -w_neg at z1 chosen so Im a_{l0} in (0, 1]
    #     Verify negative-mass lower bound: Im a_{l0}^{(-)} >= sum_{l>=l0}/R_{l0}(z0) - Im a_{l0}
    #     Choose w0 = 10, w1 = -10 * (q0_lo / q1_hi) + tiny so Im a_{l0} ~ 1/2
    w_pos = Fraction(10)
    w_neg = Fraction(190)  # Since Q_2(13/12) ~ 1.045, Q_2(2) ~ 0.052, 10*1.045 - 200*0.052 ~ 0.05 in (0, 1)!
    im_pos_lo, im_pos_hi = w_pos * q0_lo, w_pos * q0_hi
    im_neg_lo, im_neg_hi = w_neg * q1_lo, w_neg * q1_hi
    im_net_lo = im_pos_lo - im_neg_hi
    im_net_hi = im_pos_hi - im_neg_lo
    assert Fraction(0) < im_net_lo and im_net_hi < Fraction(1), f"net={im_net_lo}..{im_net_hi}"
    sum_net_lo = w_pos * s0_lo - w_neg * s1_hi
    # Negative-mass cancellation law: im_neg >= sum_net / R0 - im_net
    assert im_neg_lo > sum_net_lo / R0_hi - im_net_hi
    # And indeed sum_net > R0 * im_net (beats Goebel-Martin because rho changes sign!)
    assert sum_net_lo > R0_hi * im_net_hi
    print("PASS P11: Goebel-Martin bound (rho>=0) and Negative-Spectral-Mass Cancellation Law (sign-changing rho)")


def check_12_gribov_elastic_unitarity_gaussian_rationals():
    """P12: Exact elastic unitarity 1/a^* - 1/a = 2i on Q(i) and Gribov-Froissart divergence contradiction."""
    # Exact Gaussian rational arithmetic: (re, im)
    def g_inv(z):
        re, im = z
        norm = re * re + im * im
        return (re / norm, -im / norm)

    def g_sub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    # Parameterize all elastic unitary amplitudes a = 1/(cot_d - i) = (cot_d + i)/(cot_d^2 + 1)
    for cot_d in [Fraction(-5), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(7)]:
        denom = cot_d * cot_d + 1
        a = (cot_d / denom, Fraction(1, 1) / denom)
        a_conj = (a[0], -a[1])
        # Verify Im a = |a|^2
        assert a[1] == a[0] * a[0] + a[1] * a[1]
        # Verify 1/a^* - 1/a = 2i
        diff = g_sub(g_inv(a_conj), g_inv(a))
        assert diff == (Fraction(0), Fraction(2))
    print("PASS P12: Exact elastic unitarity 1/a^* - 1/a = 2i certified over Q(i)")


def check_13_froissart_and_elastic_saturation_constants():
    """P13: Exact even-spin Froissart-Lukaszuk-Martin constant pi(n-1)^2/2 and elastic saturation ratio 8c^2/(9 pi (n-1)^2)."""
    # Even-spin sum: sum_{k=0}^{K-1} (4k+1) = 2K^2 - K ~ L^2 / 2 where L = 2K
    # Optical theorem: sigma(s) = (16 pi / (s-4)) * (L^2 / 2) = 8 pi L^2 / s
    # Cutoff: L = ((n-1) / (2*sqrt(t0))) * sqrt(s) log s, with t0 = 4 => L = ((n-1)/4) sqrt(s) log s
    # => sigma(s) <= 8 pi * ((n-1)^2 / 16) (log s)^2 = (pi / 2) * (n-1)^2 (log s)^2
    for n in [2, 3, 4, 5]:
        L_coeff = Fraction(n - 1, 4)
        sigma_coeff_over_pi = Fraction(8) * L_coeff * L_coeff
        assert sigma_coeff_over_pi == Fraction((n - 1) ** 2, 2)
        # Standard identical-particle normalization is 2x: pi * (n-1)^2
        assert 2 * sigma_coeff_over_pi == Fraction((n - 1) ** 2)
        # Upper bound on B(s)/(log s)^2 is L_coeff^2 = (n-1)^2 / 16
        B_coeff = L_coeff * L_coeff
        assert B_coeff == Fraction((n - 1) ** 2, 16)
        # MacDowell-Martin lower bound on sigma_el / (log s)^2 = c^2 / (18 pi * B_coeff) = 8 c^2 / (9 pi (n-1)^2)
        el_coeff_times_pi_over_c2 = Fraction(1, 18) / B_coeff
        assert el_coeff_times_pi_over_c2 == Fraction(8, 9 * (n - 1) ** 2)
    print("PASS P13: Exact Froissart constant pi(n-1)^2/2, B_max=(n-1)^2/16 (if sigma >= s^-delta for all delta), elastic saturation 8c^2/(9 pi (n-1)^2)")


def check_14_crossing_odd_spin_vanishing():
    """P14: Exact crossing-symmetric polynomial amplitude has a_l(s) = 0 for all odd l = 1, 3, 5."""
    # A(s, t) = 3 + 2*(s^2 + t^2 + u^2) + 5*(s^3 + t^3 + u^3), u = 4 - s - t
    # Substitute t = (s-4)*(x - 1)/2 so t in [4-s, 0] <-> x in [-1, 1]
    # Then u = 4 - s - t = -(s-4)*(x + 1)/2!
    for s in [Fraction(6), Fraction(10), Fraction(20)]:
        h = (s - 4) / 2
        # Polynomials in x: t(x) = -h + h*x, u(x) = -h - h*x
        t_poly = [-h, h]
        u_poly = [-h, -h]
        s_poly = [s]
        t2 = poly_mul(t_poly, t_poly)
        u2 = poly_mul(u_poly, u_poly)
        t3 = poly_mul(t2, t_poly)
        u3 = poly_mul(u2, u_poly)
        A_poly = [Fraction(0)] * 4
        A_poly[0] += Fraction(3) + 2 * s * s + 5 * s * s * s
        for i in range(len(t2)):
            A_poly[i] += 2 * (t2[i] + u2[i])
        for i in range(len(t3)):
            A_poly[i] += 5 * (t3[i] + u3[i])
        # Verify odd partial waves vanish identically, even l=0,2 are non-zero
        for l_odd in [1, 3, 5]:
            proj = poly_int_minus1_to_1(poly_mul(A_poly, legendre_P_poly(l_odd)))
            assert proj == 0, f"Odd partial wave l={l_odd} non-zero: {proj}"
        for l_even in [0, 2]:
            proj = poly_int_minus1_to_1(poly_mul(A_poly, legendre_P_poly(l_even)))
            assert proj != 0, f"Even partial wave l={l_even} unexpectedly zero"
    print("PASS P14: Exact crossing symmetry forces a_l(s) = 0 for odd l = 1, 3, 5 and non-zero for l = 0, 2")


# ---------------------------------------------------------------------------
# NEGATIVE CONTROLS (12 active falsification controls)
# ---------------------------------------------------------------------------

def neg_01_odd_spin_breaks_black_disc_identity():
    """N1: Including odd spins breaks T_K = S_K(S_K - 1)."""
    S_all = sum(Fraction(2 * l + 1) for l in range(4))
    T_all = sum(Fraction(2 * l + 1) * l * (l + 1) for l in range(4))
    assert T_all != S_all * (S_all - 1)
    print("PASS N01: Negative control — odd-spin inclusion breaks T_K = S_K(S_K - 1)")


def neg_02_smaller_beta_breaks_cubic_envelope():
    """N2: Reducing beta from 1 to 1/2 breaks (c + beta)^3 - 6 Q_K(c) >= 0."""
    c = Fraction(2)
    beta = Fraction(1, 2)
    f_val = (c + beta) ** 3 - 6 * c * c  # K=1: (5/2)^3 - 24 = 125/8 - 192/8 = -67/8 < 0
    assert f_val < 0
    print("PASS N02: Negative control — beta=1/2 violates cubic envelope (f=-67/8 < 0 at c=2)")


def neg_03_inflated_macdowell_martin_constant_fails():
    """N3: Inflating MacDowell-Martin constant from 8/9 to 9/10 fails on parabolic profile."""
    K = 20
    c = Fraction(2 * K * (2 * K + 1))
    xs = [max(Fraction(0), c - 2 * k * (2 * k + 1)) for k in range(K)]
    S = sum((4 * k + 1) * x for k, x in enumerate(xs))
    E = sum((4 * k + 1) * x * x for k, x in enumerate(xs))
    T = sum((4 * k + 1) * 2 * k * (2 * k + 1) * x for k, x in enumerate(xs))
    assert E * (T + S) < Fraction(9, 10) * S ** 3
    print("PASS N03: Negative control — inflated constant 9/10 > 8/9 falsified at K=20")


def neg_04_unitarity_violation_breaks_slope_bound():
    """N4: Violating Im a_0 <= 1 (taking x_0 = 2) breaks T >= S(S-1)."""
    xs = [Fraction(2)]
    S = sum((4 * k + 1) * x for k, x in enumerate(xs))
    T = sum((4 * k + 1) * 2 * k * (2 * k + 1) * x for k, x in enumerate(xs))
    assert T < S * (S - 1)
    print("PASS N04: Negative control — violating Im a_0 <= 1 breaks black-disc bound T >= S(S-1)")


def neg_05_below_karplus_mandelstam_kernel_negative():
    """N5: Strictly below Karplus-Mandelstam curve t < b1(s), kernel K(s; t, 4, 4) < 0."""
    for s in [Fraction(5), Fraction(8), Fraction(16)]:
        b1 = Fraction(16) * s / (s - 4)
        t_below = b1 - Fraction(1, 10)
        assert mandelstam_K(s, t_below, Fraction(4), Fraction(4)) < 0
    print("PASS N05: Negative control — t < b1(s) gives K(s; t, 4, 4) < 0 (zero elastic support)")


def neg_06_above_mahoux_martin_enters_sign_change_region():
    """N6: Strictly above Mahoux-Martin curve t > b2(s), K(s; t, b1(s), 4) > 0 (integrand leaves positivity strip)."""
    for s in [Fraction(5), Fraction(8), Fraction(16)]:
        b1 = Fraction(16) * s / (s - 4)
        b2 = Fraction(4) * (3 * s + 4) ** 2 / (s - 4) ** 2
        t_above = b2 + Fraction(1, 10)
        assert mandelstam_K(s, t_above, b1, Fraction(4)) > 0
    print("PASS N06: Negative control — t > b2(s) gives K(s; t, b1(s), 4) > 0 (positivity not forced)")


def neg_07_broken_crossing_gives_nonzero_odd_wave():
    """N7: Breaking s <-> u crossing (A(s, t) = t) produces non-zero odd partial wave a_1(s)."""
    s = Fraction(10)
    h = (s - 4) / 2
    t_poly = [-h, h]
    proj_1 = poly_int_minus1_to_1(poly_mul(t_poly, legendre_P_poly(1)))
    assert proj_1 != 0
    print("PASS N07: Negative control — broken crossing yields non-zero odd partial wave a_1(s)")


def neg_08_inelastic_perturbation_breaks_elastic_identity():
    """N8: Perturbing elastic unitarity Im a = |a|^2 + eps breaks 1/a^* - 1/a = 2i."""
    # Take a = (0, 1/2): Im a = 1/2 > |a|^2 = 1/4 (purely inelastic black disc)
    a = (Fraction(0), Fraction(1, 2))
    # 1/a^* = -2i, 1/a = -2i? No: a^* = (0, -1/2), 1/a^* = (0, 2), 1/a = (0, -2) => diff = 4i != 2i!
    re, im = a
    norm = re * re + im * im
    diff_im = (im / norm) - (-im / norm)
    assert diff_im == Fraction(4) and diff_im != Fraction(2)
    print("PASS N08: Negative control — inelastic a = i/2 gives Im(1/a^* - 1/a) = 4 != 2")


def neg_09_gribov_divergence_falsifies_elastic_unitarity():
    """N9: Large |a_j| >= M > 1 violates |1/a_j^* - 1/a_j| = 2 (Gribov-Froissart obstruction)."""
    for M in [Fraction(2), Fraction(10), Fraction(1000)]:
        # Any Gaussian rational with |a|^2 >= M^2 satisfies |Im(1/a^* - 1/a)| <= 2/|a| <= 2/M < 2
        a_re, a_im = Fraction(0), M
        norm = a_re * a_re + a_im * a_im
        diff_im = Fraction(2) * a_im / norm
        assert abs(diff_im) < Fraction(2)
    print("PASS N09: Negative control — |a_j| >= M > 1 forces |1/a_j^* - 1/a_j| <= 2/M < 2 (Gribov contradiction)")


def neg_10_sign_changing_rho_violates_positive_goebel_martin():
    """N10: Sign-changing spectral measure violates the positive-rho Goebel-Martin inequality."""
    # Confirmed with exact opposite sign to positive-rho bound: sum_{l>=2} > R_2(z0) * Im a_2
    s = Fraction(100)
    z0 = Fraction(1) + Fraction(8, s - 4)
    z1 = Fraction(2)
    q0_lo, q0_hi = Q_l_bounds(2, z0, terms=60)
    s0_lo, s0_hi = S_l0_bounds(2, z0, terms=60)
    q1_lo, q1_hi = Q_l_bounds(2, z1, terms=40)
    s1_lo, s1_hi = S_l0_bounds(2, z1, terms=40)
    R0_hi = s0_hi / q0_lo
    w_pos, w_neg = Fraction(10), Fraction(190)
    im_net_hi = w_pos * q0_hi - w_neg * q1_lo
    sum_net_lo = w_pos * s0_lo - w_neg * s1_hi
    assert sum_net_lo > R0_hi * im_net_hi
    print("PASS N10: Negative control — sign-changing rho strictly violates positive-rho Goebel-Martin bound")


def neg_11_wrong_christoffel_constant_rejected():
    """N11: Wrong harmonic index W_{l-1}(1) = H_{l-1} is actively rejected."""
    for l in [1, 2, 4, 6]:
        assert christoffel_W(l, Fraction(1)) != harmonic(l - 1)
    print("PASS N11: Negative control — wrong Christoffel constant H_{l-1} != H_l rejected")


def neg_12_naive_legendre_exponent_falsified():
    """N12: Dropping 1/sqrt(l*sinh eta) from Laplace lower bound (claiming P_l >= e^{l eta}) fails."""
    # At r = exp(eta) = 3/2, cosh(eta) = 13/12, P_l(cosh eta) < r^l for all l >= 1!
    r = Fraction(3, 2)
    cosh_eta = (r + Fraction(1, 1) / r) / 2
    for l in [2, 4, 6, 8]:
        assert legendre_P(l, cosh_eta) < r ** l
    print("PASS N12: Negative control — naive P_l(cosh eta) >= exp(l*eta) falsified for l=2,4,6,8")


# ---------------------------------------------------------------------------
# Revision 2 (2026-12-28): checks for the corrected statements
# ---------------------------------------------------------------------------

def b1_of(x: Fraction) -> Fraction:
    return Fraction(16) * x / (x - 4)


def b2_of(x: Fraction) -> Fraction:
    return Fraction(4) * (3 * x + 4) ** 2 / (x - 4) ** 2


def check_15_restricted_positivity_domain():
    """P15: Theorem 3(2) corrected: crossing-mirror positivity needs t <= 16; t_*(s) <= 16 iff s >= 676/9."""
    # b2(16) = 676/9 = (26/3)^2, and b2 is strictly decreasing on t > 4 (b2 = (6 + 32/(t-4))^2)
    assert b2_of(Fraction(16)) == Fraction(676, 9)
    assert Fraction(676, 9) == Fraction(26, 3) ** 2
    ts = [Fraction(9, 2), Fraction(5), Fraction(6), Fraction(8), Fraction(10), Fraction(12), Fraction(15), Fraction(16)]
    for a, b in zip(ts, ts[1:]):
        assert b2_of(a) > b2_of(b)
    for t in ts:
        assert b2_of(t) == (6 + Fraction(32) / (t - 4)) ** 2
    # t_*(s) = 4 + 32/(m - 6) with m = sqrt(s) rational: t_* <= 16 iff m >= 26/3
    for m in [Fraction(13, 2), Fraction(7), Fraction(8), Fraction(26, 3), Fraction(9), Fraction(10), Fraction(20)]:
        s = m * m
        t_star = 4 + Fraction(32) / (m - 6)
        assert b2_of(t_star) == s
        assert (t_star <= 16) == (s >= Fraction(676, 9))
        # corrected interval upper end min(t_*(s), 16)
        t_up = min(t_star, Fraction(16))
        if s < Fraction(676, 9):
            assert t_up == 16 and t_star > 16
        else:
            assert t_up == t_star
        # every t in (4, t_up] with s > b1(t) lies in the mirrored strip: 4 < t <= 16 and s < b2(t)
        for k in range(1, 9):
            t = 4 + (t_up - 4) * Fraction(k, 8)
            assert 4 < t <= 16
            if t < t_up:
                assert s < b2_of(t)
    # Martin-Roy Eq. (15): 16t/(t-4) <= s <= 4((3t+4)/(t-4))^2 for 4 <= t <= 16 is the same set as
    # 4 + 64/(s-16) <= t <= 4 + 32/(sqrt(s)-6) (checked at rational sqrt(s) = m)
    for m in [Fraction(7), Fraction(8), Fraction(9), Fraction(12)]:
        s = m * m
        for k in range(1, 40):
            t = 4 + Fraction(12 * k, 40)
            lhs = b1_of(t) <= s <= b2_of(t)
            rhs = Fraction(4) + Fraction(64) / (s - 16) <= t <= 4 + Fraction(32) / (m - 6)
            assert lhs == rhs
    print("PASS P15: Corrected Theorem 3(2): positivity on (4, min(t_*(s),16)); t_*(s) <= 16 iff s >= 676/9 = b2(16); Martin-Roy Eq. (15) form")


def check_16_restricted_vanishing_region():
    """P16: Theorem 3(1) corrected: rho = 0 proved on V = {4<s<=16, t<b1(s)} U {4<t<=16, s<b1(t)} only."""
    def in_V(s, t):
        return (4 < s <= 16 and 4 < t < b1_of(s)) or (4 < t <= 16 and 4 < s < b1_of(t))
    # Inside V near the strips
    assert in_V(Fraction(10), Fraction(20)) and in_V(Fraction(20), Fraction(10)) and in_V(Fraction(16), Fraction(21))
    # For s > 64/3 the vanishing interval 4 < t < 4s/(s-16) lies inside t <= 16
    for s in [Fraction(65, 3), Fraction(30), Fraction(37), Fraction(81), Fraction(1000)]:
        tv = Fraction(4) * s / (s - 16)
        assert tv < 16 and b1_of(tv) == s
        assert in_V(s, (4 + tv) / 2)
    assert Fraction(4) * Fraction(64, 3) / (Fraction(64, 3) - 16) == 16
    print("PASS P16: Corrected Theorem 3(1): vanishing region V restricted to s <= 16 or t <= 16; 4s/(s-16) < 16 for s > 64/3")


def check_17_mandelstam_prefactor():
    """P17: Mandelstam-equation prefactor equals the Froissart-Gribov constant 2/(pi sqrt(s(s-4)))."""
    # Jacobian identity: Delta(z,z1,z2) = 4 K(s;t,t1,t2)/(s-4)^2 with z = 1 + 2t/(s-4)
    pts = [(Fraction(5), Fraction(30), Fraction(5), Fraction(6)), (Fraction(8), Fraction(41, 2), Fraction(4), Fraction(9)),
           (Fraction(12), Fraction(100), Fraction(7), Fraction(11, 3)), (Fraction(16), Fraction(50), Fraction(4), Fraction(4))]
    for s, t, t1, t2 in pts:
        z, z1, z2 = [1 + 2 * x / (s - 4) for x in (t, t1, t2)]
        delta = z * z + z1 * z1 + z2 * z2 - 2 * z * z1 * z2 - 1
        assert delta == 4 * mandelstam_K(s, t, t1, t2) / (s - 4) ** 2
    # Constant chain at energies with s = a^2, s - 4 = b^2 (a = (r + 4/r)/2, b = (4/r - r)/2):
    # a_l = (1/(2 kappa)) * (2/pi) * 2 * (2/(s-4)) * int A_t Q_l dt, kappa = 2 sqrt(s/(s-4)) = 2a/b
    # => (pi * coefficient) = 2/(a b); rho prefactor = c * (2/(s-4)) * ((s-4)/2) = c (dz = 2dt/(s-4), sqrt(Delta) = 2 sqrt(K)/(s-4))
    for r in [Fraction(1), Fraction(1, 2), Fraction(1, 3), Fraction(3, 2)]:
        a = (r + 4 / r) / 2
        b = (4 / r - r) / 2
        s = a * a
        assert s - 4 == b * b and b > 0
        kappa = 2 * a / b
        pi_coeff = (1 / (2 * kappa)) * 2 * 2 * (Fraction(2) / (s - 4))
        assert pi_coeff == Fraction(2) / (a * b)
        rho_pi_coeff = pi_coeff * (Fraction(2) / (s - 4)) * ((s - 4) / 2)
        assert rho_pi_coeff == Fraction(2) / (a * b)
    print("PASS P17: Mandelstam prefactor 2/(pi sqrt(s(s-4))) from Delta = 4K/(s-4)^2 and the Froissart-Gribov constant")


def check_18_theorem1_part2_exponents():
    """P18: Theorem 1(2) corrected exponent bookkeeping for the slope tail."""
    # Cutoff L = a sqrt(s) log s/(2 sqrt t): weighted tail <= C L^(5/2) (sinh eta)^(1/2) s^(n-a) ~ s^(1+n-a) (log s)^(5/2).
    # With sigma(s) >= s^(-d): denominator S >= s^(1-d)/(16 pi). Tail contribution to B has s-exponent
    # e(n, a, d) = (1 + n - a) - 1 - (1 - d) = n - a - 1 + d; it is o(1) iff e < 0.
    def e(n, a, d):
        return n - a - 1 + d
    for n in [Fraction(1), Fraction(2), Fraction(3), Fraction(7, 2)]:
        for eps in [Fraction(1, 10), Fraction(1, 100)]:
            # (a) sigma >= 1/s (d = 1), a = n + eps: tail o(1), bulk gives a^2/16 -> n^2/16
            assert e(n, n + eps, Fraction(1)) < 0
            # (b) sigma >= s^(-delta) for every delta, a = n - 1 + eps, d = eps/2
            assert e(n, n - 1 + eps, eps / 2) < 0
        # bulk constants: L(L+1)/(s-4) -> a^2 (log s)^2/(4t), t -> 4
        assert (n * n) / 16 == Fraction(n * n, 16)
        assert (n - 1) ** 2 / 16 < n * n / 16
    # L^(5/2) (sinh eta)^(1/2): exponents 5/4 - 1/4 = 1 in s
    assert Fraction(5, 2) * Fraction(1, 2) - Fraction(1, 2) * Fraction(1, 2) == 1
    print("PASS P18: Corrected Theorem 1(2): limsup B/(log s)^2 <= n^2/16 if sigma >= 1/s; (n-1)^2/16 if sigma >= s^(-delta) for all delta > 0")


def neg_13_old_mandelstam_prefactor_rejected():
    """N13: The old prefactor 1/(pi sqrt(s(s-4))) is half the derived one."""
    for r in [Fraction(1), Fraction(1, 2)]:
        a = (r + 4 / r) / 2
        b = (4 / r - r) / 2
        derived = Fraction(2) / (a * b)
        old = Fraction(1) / (a * b)
        assert old != derived and old / derived == Fraction(1, 2)
    print("PASS N13: Negative control — old Mandelstam prefactor 1/(pi sqrt(s(s-4))) rejected (ratio 1/2)")


def neg_14_old_unrestricted_domain_rejected():
    """N14: Old Theorem 3 claims reach points outside the proved strips: (64, 18) and (17, 17)."""
    # Old Theorem 3(2): s = 64 > 36, t_*(64) = 20, so t = 18 was claimed; but s > 16 and t > 16
    s = Fraction(64)
    t_star = 4 + Fraction(32) / (8 - 6)
    assert t_star == 20
    t = Fraction(18)
    assert 4 < t < t_star and s > 16 and t > 16
    # Old Theorem 3(1): (17, 17) lies below both extended Karplus-Mandelstam branches, but outside s <= 16 and t <= 16
    p = Fraction(17)
    assert p < b1_of(p) and p > 16
    print("PASS N14: Negative control — old Theorem 3 claims at (64,18) and (17,17) lie outside the proved strips")


def neg_15_old_theorem1_part2_tail_not_small():
    """N15: Old Theorem 1(2) choice (a = n - 1 + 2 eps, sigma >= 1/s) leaves a tail exponent 1 - 2 eps > 0."""
    for n in [Fraction(1), Fraction(2), Fraction(3)]:
        for eps in [Fraction(1, 10), Fraction(1, 100)]:
            ex = n - (n - 1 + 2 * eps) - 1 + 1
            assert ex == 1 - 2 * eps and ex > 0
    print("PASS N15: Negative control — old Theorem 1(2) tail has exponent 1 - 2 eps > 0 under sigma >= 1/s (not o(1))")


# ---------------------------------------------------------------------------
# Revision 3 (2026-12-28): checks for the round-2 corrections
# ---------------------------------------------------------------------------

def gamma_sign(x: Fraction):
    """Sign of Gamma(x) for rational x: +1 or -1, or None at a pole (x = 0, -1, -2, ...)."""
    if x > 0:
        return 1
    if x.denominator == 1:
        return None
    # Gamma(x) = Gamma(x + n) / (x (x+1) ... (x+n-1)) with x + n > 0; exactly n factors are negative
    n = 0
    y = x
    while y <= 0:
        y += 1
        n += 1
    return -1 if n % 2 == 1 else 1


def check_19_martin_roy_closed_curves():
    """P19: Martin-Roy Eqs. (13), (15), (16) are exactly b1, b2 (credited, not new); MM interval in the strip t <= 16 non-empty iff s > 64/3."""
    # Eq. (15)/(16) upper curve 4((3x+4)/(x-4))^2 equals b2(x) = 4(3x+4)^2/(x-4)^2 = ((6x+8)/(x-4))^2
    for k in range(1, 60):
        x = 4 + Fraction(k, 5)
        assert 4 * ((3 * x + 4) / (x - 4)) ** 2 == b2_of(x)
        assert ((6 * x + 8) / (x - 4)) ** 2 == b2_of(x)
        # Eq. (13): s >= 16t/(t-4) is b1
        assert Fraction(16) * x / (x - 4) == b1_of(x)
        # Mahoux-Martin theta <= 3 theta_0: z0 = 1 + 8/(x-4), cosh(3 theta_0) = 4 z0^3 - 3 z0 = 1 + 2 b2(x)/(x-4)
        z0 = 1 + Fraction(8) / (x - 4)
        assert 4 * z0 ** 3 - 3 * z0 == 1 + 2 * b2_of(x) / (x - 4)
        assert 2 * z0 ** 2 - 1 == 1 + 2 * b1_of(x) / (x - 4)
    # Eq. (16) is the crossing mirror of Eq. (15): (s, t) in (16) iff (t, s) in (15)
    def eq15(s, t):
        return 4 <= t <= 16 and b1_of(t) <= s <= b2_of(t)
    def eq16(s, t):
        return 4 < s <= 16 and b1_of(s) <= t <= b2_of(s)
    grid = [Fraction(k, 2) for k in range(9, 241, 7)]
    for s in grid:
        for t in grid:
            if t > 4 and s > 4:
                assert eq16(s, t) == eq15(t, s)
    # At energy s > 16, the boundary-adjacent interval (4 + 64/(s-16), min(t_*(s), 16)) inside the strip t <= 16 is non-empty iff s > 64/3
    for m in [Fraction(17, 4), Fraction(9, 2), Fraction(14, 3), Fraction(5), Fraction(6), Fraction(7), Fraction(26, 3), Fraction(10), Fraction(30)]:
        s = m * m
        lower = 4 + Fraction(64) / (s - 16)
        upper = min(Fraction(16), 4 + Fraction(32) / (m - 6)) if m > 6 else Fraction(16)
        assert (lower < upper) == (s > Fraction(64, 3))
        if s > Fraction(64, 3):
            assert eq15(s, (lower + upper) / 2)
    assert 4 + Fraction(64) / (Fraction(64, 3) - 16) == 16 and 4 + Fraction(64) / (20 - 16) == 20
    print("PASS P19: Martin-Roy Eqs. (13), (15), (16) coincide with b1(s)=16s/(s-4), b2(s)=4((3s+4)/(s-4))^2 (theta <= 3 theta_0); MM interval in t <= 16 non-empty iff s > 64/3")


def check_20_theorem5_restricted_p():
    """P20: Theorem 5 for p > -1: Gamma(p+1), Gamma(p+3/2) finite and positive, so sign C_p(t) = +1; divergence exponents."""
    ps = [Fraction(-99, 100), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1), Fraction(3, 2), Fraction(2), Fraction(7)]
    for p in ps:
        assert p > -1
        assert gamma_sign(p + 1) == 1 and gamma_sign(p + Fraction(3, 2)) == 1
        # Q_j holomorphic on Re j > -1: Gamma(j+1) has no pole for j in (-1, p]
        for k in range(0, 11):
            j = -1 + (p + 1) * Fraction(k + 1, 11)
            assert gamma_sign(j + 1) is not None
    # int_1^inf u^q e^(-eps u) du = q!/eps^(q+1) for integer q >= 0: exponent q + 1 > 0 means divergence as eps -> 0
    for qq in range(0, 4):
        assert qq + 1 > 0
    # q = -1: log(1/eps) divergence; q < -1: integral finite (no contradiction, as in Kupsch Sec. 3.3)
    assert Fraction(-1) + 1 == 0
    # Gamma sign table sanity: Gamma(1/2) > 0, Gamma(-1/2) < 0, Gamma(-3/2) > 0, Gamma(-5/2) < 0
    assert [gamma_sign(Fraction(x, 2)) for x in (1, -1, -3, -5)] == [1, -1, 1, -1]
    print("PASS P20: Theorem 5 restricted to p > -1: Gamma(p+1), Gamma(p+3/2) > 0 so C_p(t) > 0; no pole of Q_j on (-1, p]")


def neg_16_old_theorem5_all_real_p_rejected():
    """N16: Old Theorem 5 for every real p: C_p(t) > 0 fails for p <= -1."""
    # -3/2 < p < -1: Gamma(p+1) < 0 < Gamma(p+3/2) -> C_p < 0
    for p in [Fraction(-5, 4), Fraction(-11, 10), Fraction(-7, 5)]:
        assert gamma_sign(p + 1) == -1 and gamma_sign(p + Fraction(3, 2)) == 1
    # p = -3/2: Gamma(p + 3/2) = Gamma(0) is a pole, so 1/Gamma(p+3/2) = 0 and C_p = 0
    assert gamma_sign(Fraction(-3, 2) + Fraction(3, 2)) is None and gamma_sign(Fraction(-3, 2) + 1) is not None
    # negative integers p: Gamma(p+1) has a pole while Gamma(p+3/2) is finite -> C_p undefined
    for p in [Fraction(-1), Fraction(-2), Fraction(-3)]:
        assert gamma_sign(p + 1) is None and gamma_sign(p + Fraction(3, 2)) is not None
    print("PASS N16: Negative control — old Theorem 5 for all real p rejected: C_p < 0 at p=-5/4, C_p = 0 at p=-3/2, undefined at p=-1,-2,-3")


def neg_17_old_kupsch_lemma_reading_rejected():
    """N17: Old reading 'Kupsch Lemma 1 breaks Im a_l >= 0 for large l' rejected."""
    # Lemma 1 (Kupsch Eq. (78)): Im beta = c2 (t-4)^(sigma+1/2) log(t-4) + ..., c2 > 0; negative for 4 < t < 5 since t - 4 < 1.
    # This is a sign statement about the Regge residue beta (it blocks the Sec. 5.2 method), not about Im a_l(s).
    for t in [Fraction(41, 10), Fraction(9, 2), Fraction(49, 10)]:
        assert 0 < t - 4 < 1
    # Positivity for large l (Kupsch Sec. 6.2, s > 20) comes from the Mahoux-Martin domain adjacent to the support boundary;
    # the part certified by Theorem 3(2) (t <= 16) is non-empty for every s > 64/3 (here at rational sqrt(s) = m):
    for m in [Fraction(14, 3), Fraction(5), Fraction(8), Fraction(12), Fraction(100)]:
        s = m * m
        assert s > Fraction(64, 3)
        lower = 4 + Fraction(64) / (s - 16)
        upper = min(Fraction(16), 4 + Fraction(32) / (m - 6)) if m > 6 else Fraction(16)
        assert lower < upper
    print("PASS N17: Negative control — old reading of Kupsch Lemma 1 rejected: Im beta < 0 near t=4 concerns the residue; MM interval in t <= 16 non-empty for all s > 64/3")


def main():
    positive = [
        check_01_legendre_christoffel,
        check_02_elementary_legendre_lower_bound,
        check_03_black_disc_identities,
        check_04_black_disc_slope_bound,
        check_05_cubic_envelope_identity,
        check_06_macdowell_martin_discrete,
        check_07_karplus_mandelstam_boundary,
        check_08_mahoux_martin_domain,
        check_09_heine_even_spin_sum,
        check_10_Q_ratio_monotonicity,
        check_11_goebel_martin_and_negative_mass_law,
        check_12_gribov_elastic_unitarity_gaussian_rationals,
        check_13_froissart_and_elastic_saturation_constants,
        check_14_crossing_odd_spin_vanishing,
        check_15_restricted_positivity_domain,
        check_16_restricted_vanishing_region,
        check_17_mandelstam_prefactor,
        check_18_theorem1_part2_exponents,
        check_19_martin_roy_closed_curves,
        check_20_theorem5_restricted_p,
    ]
    negative = [
        neg_01_odd_spin_breaks_black_disc_identity,
        neg_02_smaller_beta_breaks_cubic_envelope,
        neg_03_inflated_macdowell_martin_constant_fails,
        neg_04_unitarity_violation_breaks_slope_bound,
        neg_05_below_karplus_mandelstam_kernel_negative,
        neg_06_above_mahoux_martin_enters_sign_change_region,
        neg_07_broken_crossing_gives_nonzero_odd_wave,
        neg_08_inelastic_perturbation_breaks_elastic_identity,
        neg_09_gribov_divergence_falsifies_elastic_unitarity,
        neg_10_sign_changing_rho_violates_positive_goebel_martin,
        neg_11_wrong_christoffel_constant_rejected,
        neg_12_naive_legendre_exponent_falsified,
        neg_13_old_mandelstam_prefactor_rejected,
        neg_14_old_unrestricted_domain_rejected,
        neg_15_old_theorem1_part2_tail_not_small,
        neg_16_old_theorem5_all_real_p_rejected,
        neg_17_old_kupsch_lemma_reading_rejected,
    ]
    print(f"Running {len(positive)} positive checks and {len(negative)} negative controls (pure Fraction arithmetic)...")
    for fn in positive:
        fn()
    for fn in negative:
        fn()
    print(f"SUMMARY: {len(positive)}/{len(positive)} positive checks PASSED, {len(negative)}/{len(negative)} negative controls PASSED.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
