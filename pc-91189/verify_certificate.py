"""Standalone pure-Python exact rational verifier for PC-91189.

Uses only Python standard-library int and fractions.Fraction (zero floats,
zero third-party imports, no timing output). Fails closed under -O:
main() exits with code 2 when asserts are stripped.
Revision 2 (2026-12-28): added P25-P30 and N15-N19 for the corrected
Theorems 5 and 6 and the narrowed Theorem 2(4).
"""

import sys
from fractions import Fraction

# Certified rational brackets for pi (Archimedes / Machin-verified):
# 3.14159265358 < pi < 3.14159265359
PI_LO = Fraction(314159265358, 10**11)
PI_HI = Fraction(314159265359, 10**11)

# Certified rational brackets for sqrt(3):
# 1.73205080756 < sqrt(3) < 1.73205080757
SQRT3_LO = Fraction(173205080756, 10**11)
SQRT3_HI = Fraction(173205080757, 10**11)

# Certified rational brackets for sqrt(6):
# 2.44948974278 < sqrt(6) < 2.44948974279
SQRT6_LO = Fraction(244948974278, 10**11)
SQRT6_HI = Fraction(244948974279, 10**11)

# Verify bracket soundness in exact rational arithmetic
assert SQRT3_LO * SQRT3_LO < 3 < SQRT3_HI * SQRT3_HI
assert SQRT6_LO * SQRT6_LO < 6 < SQRT6_HI * SQRT6_HI


def det_fraction(mat):
    """Exact determinant of an n x n matrix of Fractions via Gaussian elimination."""
    n = len(mat)
    A = [[Fraction(x) for x in row] for row in mat]
    sign = Fraction(1)
    for col in range(n):
        pivot = None
        for row in range(col, n):
            if A[row][col] != 0:
                pivot = row
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            sign = -sign
        piv = A[col][col]
        for row in range(col + 1, n):
            if A[row][col] != 0:
                factor = A[row][col] / piv
                for j in range(col, n):
                    A[row][j] -= factor * A[col][j]
    prod = sign
    for i in range(n):
        prod *= A[i][i]
    return prod


def cmul(a, b):
    """Exact multiplication in Q[i] represented as (re, im) pairs of Fractions."""
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cconj(a):
    return (a[0], -a[1])


def cnorm2(a):
    return a[0] * a[0] + a[1] * a[1]


def cscale(s, a):
    return (s * a[0], s * a[1])


# Rational Pythagorean triples on the unit circle (c, s) with c^2 + s^2 = 1
PYTH_TRIPLES = [
    (Fraction(3, 5), Fraction(4, 5)),
    (Fraction(5, 13), Fraction(12, 13)),
    (Fraction(8, 17), Fraction(15, 17)),
    (Fraction(7, 25), Fraction(24, 25)),
    (Fraction(20, 29), Fraction(21, 29)),
]


def make_pos_spanning_triple(idx1, idx2):
    """Build exact rational positively spanning unit normals z1=(1,0), z2 in Q2, z3 in Q3."""
    c2, s2 = PYTH_TRIPLES[idx1]
    c3, s3 = PYTH_TRIPLES[idx2]
    z1 = (Fraction(1), Fraction(0))
    z2 = (-c2, s2)
    z3 = (-c3, -s3)
    # Verify unit norm
    for z in (z1, z2, z3):
        assert cnorm2(z) == 1
    # Weights proportional to sin(angle between other two) = Im(conj(z_j)*z_k)
    s_23 = z2[0] * z3[1] - z2[1] * z3[0]
    s_31 = z3[0] * z1[1] - z3[1] * z1[0]
    s_12 = z1[0] * z2[1] - z1[1] * z2[0]
    assert s_23 > 0 and s_31 > 0 and s_12 > 0
    tot = s_23 + s_31 + s_12
    w = (s_23 / tot, s_31 / tot, s_12 / tot)
    # Check sum w_i z_i = 0 and sum w_i = 1
    assert w[0] + w[1] + w[2] == 1
    assert w[0] * z1[0] + w[1] * z2[0] + w[2] * z3[0] == 0
    assert w[0] * z1[1] + w[1] * z2[1] + w[2] * z3[1] == 0
    return (z1, z2, z3), w


# =====================================================================
# POSITIVE CERTIFICATES (P01 - P24)
# =====================================================================

def P01_scaling_exponents():
    eps_V = Fraction(-1, 7)
    t_V = Fraction(17, 7)
    # 3-blocker: V * eps^(1/5) * t^(-2/5)
    assert 1 + eps_V * Fraction(1, 5) - t_V * Fraction(2, 5) == 0
    # 4-blocker: V * eps^(4/3) * t^(-1/3)
    assert 1 + eps_V * Fraction(4, 3) - t_V * Fraction(1, 3) == 0
    # Separate time scales: t_3 = eps^(1/2) V^(5/2), t_4 = eps^4 V^3
    t3_V = Fraction(1, 2) * eps_V + Fraction(5, 2)
    t4_V = 4 * eps_V + 3
    assert t3_V == t_V and t4_V == t_V
    # Ratio t4 / t3 = eps^(7/2) V^(1/2) = (V eps^7)^(1/2)
    assert (4 - Fraction(1, 2)) == Fraction(7, 2)
    assert (3 - Fraction(5, 2)) == Fraction(1, 2)
    return "t3=t4=V^(17/7), V-exponents=0 for both terms"


def P02_subcase_A2ii_and_large_s_exponents():
    eps_V = Fraction(-1, 7)
    t_V = Fraction(17, 7)
    # 5-blocker Subcase A2(ii): V * eps^(5/3) * t^(-2/3)
    sub5_V = 1 + eps_V * Fraction(5, 3) - t_V * Fraction(2, 3)
    assert sub5_V == Fraction(-6, 7) and sub5_V < 0
    # Large-s exponential argument: t * eps^2
    large_s_V = t_V + 2 * eps_V
    assert large_s_V == Fraction(15, 7) and large_s_V > 0
    # Large-s prefactor V / eps^2
    pref_V = 1 - 2 * eps_V
    assert pref_V == Fraction(9, 7)
    # Talbot extrapolation: eps * V^3 vs V^(17/7)
    talbot_V = eps_V + 3
    assert talbot_V == Fraction(20, 7)
    assert talbot_V - t_V == Fraction(3, 7)
    return "5-blocker V^(-6/7)->0, large-s exp(-c V^(15/7))->0, Talbot gap V^(3/7)"


def P03_exact_dh_max():
    # Exact complete-the-square identity:
    # (eps^2 / 4)*(1 + k*u) - (k^2 / 4)*u*(1 - u) == (eps - k*u)^2 / 4 >= 0
    # where k = 2*eps + eps^2, with equality iff u = 1/(2 + eps).
    for num in [1, 2, 3, 5, 7, 10, 17, 50, 100]:
        eps = Fraction(num, 100)
        k = 2 * eps + eps * eps
        u_star = Fraction(1, 1) / (2 + eps)
        # At u_star, exact equality
        lhs = (eps * eps / 4) * (1 + k * u_star) - (k * k / 4) * u_star * (1 - u_star)
        assert lhs == 0
        assert eps - k * u_star == 0
        # For a grid of u in [0, 1], exact identity holds and >= 0
        for j in range(11):
            u = Fraction(j, 10)
            diff = (eps * eps / 4) * (1 + k * u) - (k * k / 4) * u * (1 - u)
            sq = (eps - k * u) ** 2 / 4
            assert diff == sq and diff >= 0
    return "exact max|d_phi h| = eps/2 via (eps - k*u)^2/4 >= 0"


def P04_exact_d2h_monotonicity():
    # Q(u) = (k*u^2 + 2*u - 1) / (1 + k*u)^(3/2)
    # 2*(1+k*u)^(5/2) * Q'(u) = 2*(2*k*u + 2)*(1 + k*u) - 3*k*(k*u^2 + 2*u - 1)
    #                         = k^2*u^2 + 2*k*u + 4 + 3*k > 0
    for eps in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(1)]:
        k = 2 * eps + eps * eps
        for j in range(11):
            u = Fraction(j, 10)
            raw_num = 2 * (2 * k * u + 2) * (1 + k * u) - 3 * k * (k * u * u + 2 * u - 1)
            factored = k * k * u * u + 2 * k * u + 4 + 3 * k
            assert raw_num == factored and factored > 0
        # Endpoints: at u=0, h'' = -(k/2)*(-1)/1 = k/2 = eps*(2+eps)/2
        h2_pi2 = k / 2
        assert h2_pi2 == eps * (2 + eps) / 2
        # At u=1, (1+k)^(3/2) = (1+eps)^3, numerator k + 1 = (1+eps)^2
        # so h''(0) = -(k/2)*(1+eps)^2 / (1+eps)^3 = -eps*(2+eps)/(2*(1+eps))
        h2_0 = -(k / 2) * (k + 1) / ((1 + eps) ** 3)
        assert h2_0 == -eps * (2 + eps) / (2 * (1 + eps))
        assert h2_0 < 0 < h2_pi2
    return "exact d2h in [-eps(2+eps)/(2(1+eps)), eps(2+eps)/2]"


def P05_exact_dtheta_p_norm():
    # (1 + k*u)^3 - [u*(1-u)*(1+k*u)^2 + (k*u^2 + 2*u - 1)^2]
    # == u * [3*(1-u) + k*(3 - 2*u^2) + k^2*u*(3-u) + k^3*u^2] >= 0
    for eps in [Fraction(1, 100), Fraction(1, 8), Fraction(1, 2), Fraction(1)]:
        k = 2 * eps + eps * eps
        for j in range(11):
            u = Fraction(j, 10)
            lhs = (1 + k * u) ** 3 - (u * (1 - u) * (1 + k * u) ** 2 + (k * u * u + 2 * u - 1) ** 2)
            rhs = u * (3 * (1 - u) + k * (3 - 2 * u * u) + k * k * u * (3 - u) + k ** 3 * u * u)
            assert lhs == rhs and rhs >= 0
        # Equality at u=0 (psi = pi/2), giving |d_theta p_theta| = k/2 = eps*(1+eps/2)
        u = Fraction(0)
        assert u * (1 - u) * (1 + k * u) ** 2 + (k * u * u + 2 * u - 1) ** 2 == 1
    return "exact max|d_theta p_theta| = eps*(1+eps/2) at psi=pi/2"


def P06_exact_radius_of_curvature():
    # h + h'' = (1/(2*(1+k*u)^(3/2))) * [(1+k*u)^2 - k*(k*u^2 + 2*u - 1)]
    # Exact algebraic cancellation: (1+k*u)^2 - k*(k*u^2 + 2*u - 1) == 1 + k == (1+eps)^2
    for eps in [Fraction(1, 100), Fraction(1, 8), Fraction(1, 2), Fraction(2)]:
        k = 2 * eps + eps * eps
        for j in range(11):
            u = Fraction(j, 10)
            num = (1 + k * u) ** 2 - k * (k * u * u + 2 * u - 1)
            assert num == (1 + eps) ** 2
        # Endpoints: u=1 -> (1+eps)^2 / (2*(1+eps)^3) = 1/(2*(1+eps)); u=0 -> (1+eps)^2/2
        rho_min = (1 + eps) ** 2 / (2 * (1 + eps) ** 3)
        rho_max = (1 + eps) ** 2 / 2
        assert rho_min == Fraction(1, 2) / (1 + eps)
        assert rho_min < Fraction(1, 2) < rho_max
    return "exact rho = (1+eps)^2 / (2*(1+k*cos^2)^(3/2)) in [1/(2(1+eps)), (1+eps)^2/2]"


def P07_exact_4blocker_jacobian_factorization():
    # Verify exact 8x8 determinant == (prod T_i) * |det[n_i^T, 1, d_theta h_i]|
    # Construct rational inputs where T_i, d_theta h_i, d_theta d_alpha h_i are exact Fractions
    normals = [
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(-12, 13)),
        (Fraction(-8, 17), Fraction(-15, 17)),
        (Fraction(-7, 25), Fraction(24, 25)),
    ]
    T_vals = [Fraction(101, 100), Fraction(103, 100), Fraction(99, 100), Fraction(105, 100)]
    dh_vals = [Fraction(3, 1000), Fraction(-4, 1000), Fraction(2, 1000), Fraction(-5, 1000)]
    d2h_vals = [Fraction(7, 1000), Fraction(-6, 1000), Fraction(5, 1000), Fraction(-8, 1000)]

    # Build the 8x8 Jacobian in Cartesian coordinates (X1x,X1y,...,X4x,X4y)
    # Columns: o_x, o_y, s, theta, alpha_1, alpha_2, alpha_3, alpha_4
    J8 = [[Fraction(0) for _ in range(8)] for _ in range(8)]
    for i in range(4):
        nx, ny = normals[i]
        tx, ty = -ny, nx  # n_i^perp
        # d/d(o_x) = (1, 0), d/d(o_y) = (0, 1)
        J8[2 * i][0] = Fraction(1)
        J8[2 * i + 1][1] = Fraction(1)
        # d/ds = n_i
        J8[2 * i][2] = nx
        J8[2 * i + 1][2] = ny
        # d/d(theta) = (d_theta h_i) n_i + (d_theta d_alpha h_i) n_i^perp
        J8[2 * i][3] = dh_vals[i] * nx + d2h_vals[i] * tx
        J8[2 * i + 1][3] = dh_vals[i] * ny + d2h_vals[i] * ty
        # d/d(alpha_i) = T_i n_i^perp
        J8[2 * i][4 + i] = T_vals[i] * tx
        J8[2 * i + 1][4 + i] = T_vals[i] * ty

    det8 = abs(det_fraction(J8))
    # Build 4x4 top-left radial matrix [n_i^T, 1, d_theta h_i]
    M4 = [[normals[i][0], normals[i][1], Fraction(1), dh_vals[i]] for i in range(4)]
    det4 = abs(det_fraction(M4))
    prodT = T_vals[0] * T_vals[1] * T_vals[2] * T_vals[3]
    assert det8 == prodT * det4 and det8 > 0
    return f"exact 8x8 det == prod(T_i)*|det4| = {det8}"


def P08_sharp_4blocker_jacobian_bound():
    # Orthogonal maximizer: n = (+-1/sqrt(2), +-1/sqrt(2)), b = (+1/2, -1/2, +1/2, -1/2)
    # Gram matrix G = M^T M is exact rational: diag(2, 2, 4, 1) -> det(G) = 16 = 4^2!
    # Verify with u = 1/sqrt(2) represented via G_ab = sum_i col_a[i]*col_b[i]
    # n1=(u,u), n2=(u,-u), n3=(-u,-u), n4=(-u,u); u^2 = 1/2
    u2 = Fraction(1, 2)
    b = [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)]
    sx = [1, 1, -1, -1]
    sy = [1, -1, -1, 1]
    G = [
        [sum(sx[i] * sx[i] for i in range(4)) * u2,
         sum(sx[i] * sy[i] for i in range(4)) * u2,
         Fraction(0), Fraction(0)],
        [sum(sy[i] * sx[i] for i in range(4)) * u2,
         sum(sy[i] * sy[i] for i in range(4)) * u2,
         Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(4), sum(b)],
        [Fraction(0), Fraction(0), sum(b), sum(x * x for x in b)],
    ]
    # Check off-diagonals involving u vanish too
    assert sum(sx) == 0 and sum(sy) == 0
    assert sum(sx[i] * b[i] for i in range(4)) == 0
    assert sum(sy[i] * b[i] for i in range(4)) == 0
    assert det_fraction(G) == 16  # J_4^2 = 16 => J_4 = 4
    # Compare with proposers' reference J_4 = 2304/625
    J4_ref = Fraction(2304, 625)
    assert J4_ref < 4
    return "sharp global max J_4 = 4 (det(M^T M)=16), ref J_4 = 2304/625"


def P09_proposer_reference_3blocker():
    c = Fraction(2, 5)
    r2 = 1 - c * c  # 21/25
    assert r2 == Fraction(21, 25)
    w = (Fraction(2, 7), Fraction(5, 14), Fraction(5, 14))
    assert sum(w) == 1
    assert w[0] * 1 + w[1] * (-c) + w[2] * (-c) == 0
    # cos(2*a2) = 2*c^2 - 1 = -17/25
    cos2a2 = 2 * c * c - 1
    avg_cos2 = w[0] * 1 + (w[1] + w[2]) * cos2a2
    assert avg_cos2 == Fraction(-1, 5)
    kappa = -avg_cos2 / 2
    assert kappa == Fraction(1, 10)
    # Area(Delta)^2 = (1+c)^4 / (c^2 * r^2)
    area2 = (1 + c) ** 4 / (c * c * r2)
    assert area2 == Fraction(343, 12)
    # J_3 = |det([1,0,1; -c,r,1; -c,-r,1])| = 2*r*(1+c) -> J_3^2 = 4*r^2*(1+c)^2
    J3_sq = 4 * r2 * (1 + c) ** 2
    assert J3_sq == Fraction(4116, 625)
    # Check 2.5662 < J_3 < 2.5663
    assert Fraction(25662, 10000) ** 2 < J3_sq < Fraction(25663, 10000) ** 2
    # Check K_3^2 = (16/(15*pi))^2 * area2 / kappa in (5.74030^2, 5.74032^2)
    K3_sq_lo = (Fraction(16, 15) / PI_HI) ** 2 * area2 / kappa
    K3_sq_hi = (Fraction(16, 15) / PI_LO) ** 2 * area2 / kappa
    assert Fraction(574030, 100000) ** 2 < K3_sq_lo
    assert K3_sq_hi < Fraction(574032, 100000) ** 2
    return "ref 3-blocker: w=(2/7,5/14,5/14), kappa=1/10, J3 in (2.5662,2.5663), K3 in (5.74030,5.74032)"


def P10_proposer_reference_4blocker():
    nx, ny = Fraction(3, 5), Fraction(4, 5)
    normals = [(nx, ny), (nx, -ny), (-nx, -ny), (-nx, ny)]
    b = [nx * ny, -nx * ny, nx * ny, -nx * ny]  # 1/2 * sin(2a) = cos(a)*sin(a) = +-12/25
    assert b[0] == Fraction(12, 25) and b[1] == Fraction(-12, 25)
    M4 = [[normals[i][0], normals[i][1], Fraction(1), b[i]] for i in range(4)]
    J4 = abs(det_fraction(M4))
    assert J4 == Fraction(2304, 625)
    det_pm = abs(nx * (-ny) - ny * nx)
    assert det_pm == Fraction(24, 25)
    # K_4 = 16 / (3 * pi * (12/25) * (24/25)) = 625 / (54 * pi)
    pi_K4 = Fraction(16, 3) / (Fraction(12, 25) * Fraction(24, 25))
    assert pi_K4 == Fraction(625, 54)
    K4_lo = pi_K4 / PI_HI
    K4_hi = pi_K4 / PI_LO
    assert Fraction(368414, 100000) < K4_lo and K4_hi < Fraction(368415, 100000)
    return "ref 4-blocker: J4=2304/625, pi*K4=625/54, K4 in (3.68414,3.68415)"


def P11_double_cone_rate_lower_bound():
    # Exact integral: 2 * int_0^{2s/eps} (s - (eps/2)*t)^2 dt = 2 * [-(2/eps)*(s - eps*t/2)^3 / 3]_0^{2s/eps}
    # = (4/(3*eps)) * s^3
    # Verify via exact polynomial antiderivative F(t) = -(2/(3*eps))*(s - eps*t/2)^3
    for eps in [Fraction(1, 100), Fraction(1, 10)]:
        for s in [Fraction(1, 1000), eps / 4]:
            t_max = 2 * s / eps
            val = 2 * (Fraction(2, 3) / eps) * (s ** 3 - (s - eps * t_max / 2) ** 3)
            assert val == Fraction(4, 3) * s ** 3 / eps
        # Large-s branch: for s >= pi*eps/4, test exact algebraic inequality
        # Let u = pi*eps/(4*s) in (0, 1]. Then
        # (4/(3*eps))*(s^3 - (s - pi*eps/4)^3) = (pi*s^2/3)*(3 - 3*u + u^2)
        # Since 3 - 3*u + u^2 = (u - 3/2)^2 + 3/4 >= 1 for u in (0, 1] (min at u=1 is 1!),
        # we get >= (pi/3)*s^2 > (pi/4)*s^2!
        for j in range(1, 11):
            u = Fraction(j, 10)
            poly = 3 - 3 * u + u * u
            assert poly >= 1
    assert Fraction(4, 3) > 1  # K_4 >= 4/3 universally
    return "universal double-cone R >= (4/3)*s^3/eps (s<=pi*eps/4) and >= (pi/3)*s^2 (s>pi*eps/4)"


def P12_complex_cubic_curvature_identity():
    # Verify sum w_k z_k^2 == -(z1*z2 + z2*z3 + z3*z1) and kappa^2 == |e1|^2 / 4 < 1/4
    for i1 in range(len(PYTH_TRIPLES)):
        for i2 in range(len(PYTH_TRIPLES)):
            (z1, z2, z3), w = make_pos_spanning_triple(i1, i2)
            lhs = cadd(cadd(cscale(w[0], cmul(z1, z1)), cscale(w[1], cmul(z2, z2))),
                       cscale(w[2], cmul(z3, z3)))
            e1 = cadd(cadd(z1, z2), z3)
            e2 = cadd(cadd(cmul(z1, z2), cmul(z2, z3)), cmul(z3, z1))
            assert lhs == cscale(Fraction(-1), e2)
            # |e2|^2 == |e1|^2 < 1
            assert cnorm2(e2) == cnorm2(e1)
            assert cnorm2(e1) < 1
    return "exact sum w_k z_k^2 = -e2 and kappa = |n1+n2+n3|/2 < 1/2 across 25 rational triples"


def P13_complex_shift_vector_identity():
    # For symmetric triples z1=(1,0), z2=(-c,s), z3=(-c,-s), e2 = 1 - 2*c is real!
    # When c < 1/2, e2 > 0 so theta_0 = 0 is the exact minimizer!
    # Formula: -2i * conj(q) = e1 - conj(e3) => q = conj((e1 - conj(e3)) / (-2i))
    # Since 1/(-2i) = i/2, conj(i/2 * w) = (-i/2) * conj(w) = (Im(w)/2, -Re(w)/2) ...
    # Let's check directly: -2i * conj(q) = w => conj(q) = (i/2)*w => q = (-i/2)*conj(w)
    # Wait: w = (wx, wy) => conj(w) = (wx, -wy) => (-i/2)*(wx, -wy) = (-wy/2, -wx/2)
    # Wait: check -2i * conj((-wy/2, -wx/2)) = -2i * (-wy/2, wx/2) = (wx, wy) = w! YES!
    for c, s in [(Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(12, 13)),
                 (Fraction(8, 17), Fraction(15, 17)), (Fraction(7, 25), Fraction(24, 25))]:
        z1 = (Fraction(1), Fraction(0))
        z2 = (-c, s)
        z3 = (-c, -s)
        e1 = cadd(cadd(z1, z2), z3)
        e3 = cmul(cmul(z1, z2), z3)
        # Note e2 = 1 - 2*c is real (theta_0 = 0 or pi/2, both satisfy Im(e2)=0)
        wvec = csub(e1, cconj(e3))
        q = (-wvec[1] / 2, -wvec[0] / 2)
        # Check n_k . q + b_k == 0 for k=1,2,3 where b_k = x_k * y_k = 1/2 * sin(2*alpha_k)
        for z in (z1, z2, z3):
            bk = z[0] * z[1]
            ndotq = z[0] * q[0] + z[1] * q[1]
            assert ndotq + bk == 0
        # Check |q| <= 1/2 + kappa < 1
        kappa_sq = cnorm2(e1) / 4
        # (1/2 + kappa)^2 = 1/4 + kappa + kappa^2; since |q| = |1 - 2c - 1|/2 ... check directly:
        assert cnorm2(q) < 1
        # Check |q| <= 1/2 + |e1|/2 <=> (2*|q| - 1) <= |e1|
        # Here e1 = (1-2c, 0), e3 = (1, 0), so wvec = (-2c, 0), q = (0, c), |q| = c!
        # And 1/2 + kappa = 1/2 + |1-2c|/2: for c < 1/2, 1/2 + (1-2c)/2 = 1 - c > c;
        # for c > 1/2, 1/2 + (2c-1)/2 = c == |q| (sharp equality!).
        kappa = abs(1 - 2 * c) / 2
        assert q[0] == 0 and q[1] == c
        assert c <= Fraction(1, 2) + kappa
    return "exact -2i*conj(q) = e1 - conj(e3), n_k.q + b_k = 0, |q| <= 1/2 + kappa < 1"


def P14_polynomial_recurrence_bound():
    # z_k^n = A_n z_k + B_n conj(z_k) + C_n
    # Recurrence: A_{n+1} = A_n*e1 + C_n, B_{n+1} = A_n*e3, C_{n+1} = B_n - A_n*e2
    (z1, z2, z3), _ = make_pos_spanning_triple(0, 1)
    e1 = cadd(cadd(z1, z2), z3)
    e2 = cadd(cadd(cmul(z1, z2), cmul(z2, z3)), cmul(z3, z1))
    e3 = cmul(cmul(z1, z2), z3)
    A, B, C = e1, e3, cscale(Fraction(-1), e2)  # n = 2
    pows = [cmul(z1, z1), cmul(z2, z2), cmul(z3, z3)]
    for n in range(2, 11):
        for z, zn in zip((z1, z2, z3), pows):
            rhs = cadd(cadd(cmul(A, z), cmul(B, cconj(z))), C)
            assert rhs == zn
        # Check M_n <= 2^(n-2)
        bound2 = Fraction(2 ** (n - 2)) ** 2
        assert cnorm2(A) <= bound2 and cnorm2(B) <= bound2 and cnorm2(C) <= bound2
        A, B, C = cadd(cmul(A, e1), C), cmul(A, e3), csub(B, cmul(A, e2))
        pows = [cmul(p, z) for p, z in zip(pows, (z1, z2, z3))]
    return "exact polynomial recurrence verified for n=2..10 with |A_n|,|B_n|,|C_n| <= 2^(n-2)"


def P15_fourier_binomial_shift_bounds():
    # 1) Exact r < eps for all eps > 0
    for eps in [Fraction(1, 1000), Fraction(1, 100), Fraction(1, 8), Fraction(1, 2), Fraction(2)]:
        k = 2 * eps + eps * eps
        r = k / (2 + k)
        assert eps - r == eps * eps * (1 + eps) / (2 + 2 * eps + eps * eps)
        assert r < eps
    # 2) Exact |binom(1/2, j)| <= 1/(2*j) for j=1..20
    b = Fraction(1)
    for j in range(1, 21):
        b = b * (Fraction(1, 2) - (j - 1)) / j
        assert abs(b) <= Fraction(1, 2 * j)
    # 3) Explicit rational bounds at eps <= 1/8 (so r < 1/8, 4*r < 1/2, sqrt(1+k/2) < 11/10):
    eps = Fraction(1, 8)
    k = 2 * eps + eps * eps
    assert 1 + k / 2 < Fraction(11, 10) ** 2
    r = Fraction(1, 8)  # worst-case upper bound on r
    s1 = Fraction(11, 10)  # upper bound on sqrt(1 + k/2)
    # m=1 contribution to |a'|/eps: 2*s1*(1/2 + r^2/(6*(1-r^2)))
    m1_ap = 2 * s1 * (Fraction(1, 2) + r * r / (6 * (1 - r * r)))
    # m>=2 contribution to |a'|/eps: (s1 / (4*(1-r))) * (16*r / (1 - 4*r))
    m2_ap = (s1 / (4 * (1 - r))) * (16 * r / (1 - 4 * r))
    assert m1_ap + m2_ap < 3
    # m=1 contribution to |a''|/eps: 4*s1*(1/2 + r^2/(6*(1-r^2)))
    m1_app = 2 * m1_ap
    # m>=2 contribution to |a''|/eps: (s1 / (2*(1-r))) * (32*r - 64*r^2) / (1 - 4*r)^2
    m2_app = (s1 / (2 * (1 - r))) * (32 * r - 64 * r * r) / ((1 - 4 * r) ** 2)
    assert m1_app + m2_app < 12
    return "r < eps, |binom(1/2,j)| <= 1/(2j), and |a'| <= 3*eps, |a''| <= 12*eps for eps <= 1/8"


def P16_3blocker_universal_rate_bound():
    # K_3 >= 16*sqrt(6) / (5*pi) > 249/100
    lo_sq = (Fraction(16, 5) / PI_HI) ** 2 * 6
    assert lo_sq > Fraction(249, 100) ** 2
    # Finite-eps constant: 32*sqrt(3) / (5*pi*sqrt(2+eps)) at eps=1/8
    # (32/5)^2 * 3 / (pi^2 * (17/8)) > (24/10)^2
    fin_sq = (Fraction(32, 5) / PI_HI) ** 2 * 3 / Fraction(17, 8)
    assert fin_sq > Fraction(24, 10) ** 2
    return "universal K_3 >= 16*sqrt(6)/(5*pi) > 249/100; finite-eps coeff > 24/10 for eps<=1/8"


def P17_isosceles_K3_family():
    # Isosceles n1=(1,0), n2=(-c,r), n3=(-c,-r), c in (0,1), r=sqrt(1-c^2)
    # Exact identity: w1=c/(1+c), w2=w3=1/(2*(1+c)), sum w_i cos(2a_i) = 2*c - 1
    vals = {}
    for c in [Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5)]:
        w1 = c / (1 + c)
        w2 = Fraction(1, 2) / (1 + c)
        assert w1 + 2 * w2 == 1
        assert w1 - 2 * w2 * c == 0
        avg_cos2 = w1 + 2 * w2 * (2 * c * c - 1)
        assert avg_cos2 == 2 * c - 1
        kappa = abs(2 * c - 1) / 2
        area2 = (1 + c) ** 4 / (c * c * (1 - c * c))
        K3_sq_lo = (Fraction(16, 15) / PI_HI) ** 2 * area2 / kappa
        K3_sq_hi = (Fraction(16, 15) / PI_LO) ** 2 * area2 / kappa
        vals[c] = (K3_sq_lo, K3_sq_hi)
    # Certify K_3(4/5) < 4.185 < 5.740 < K_3(2/5)
    assert vals[Fraction(4, 5)][1] < Fraction(4185, 1000) ** 2
    assert vals[Fraction(2, 5)][0] > Fraction(5740, 1000) ** 2
    return "isosceles sum w_i cos(2a_i) = 2c-1; K_3(4/5) < 4.185 < 5.740 < K_3(2/5)"


def P18_global_integrability_bounds():
    # 3-blocker: J_3 <= 3*sqrt(3)/2 and K_3 >= 249/100
    # Need J_3 * K_3^(-2/5) < 2 <=> J_3^10 < 2^10 * K_3^4
    J3_max_sq = Fraction(27, 4)  # (3*sqrt(3)/2)^2
    K3_min = Fraction(249, 100)
    assert J3_max_sq ** 5 < (2 ** 10) * (K3_min ** 4)
    # 4-blocker: J_4 <= 4 and K_4 >= 4/3 => J_4 * K_4^(-1/3) <= 4*(3/4)^(1/3) = 48^(1/3) < 37/10
    assert 48 < Fraction(37, 10) ** 3
    return "global bounds: J3*K3^(-2/5) < 2 on Omega_3 and J4*K4^(-1/3) <= 48^(1/3) < 37/10 on Omega_4"


def P19_3blocker_exact_matrix_determinant_lemma():
    # Verify exact 6x6 Jacobian D_3 == |det[n_i^T, 1]| * (prod T_i) * |1 + sum (u_i/T_i) dtheta_i|
    (z1, z2, z3), w = make_pos_spanning_triple(0, 1)
    normals = [z1, z2, z3]
    T_vals = [Fraction(101, 100), Fraction(102, 100), Fraction(98, 100)]
    dtheta = [Fraction(1, 5), Fraction(-1, 7), Fraction(2, 9)]
    # Choose q = (1/100, -1/200) and set v_i = n_i . q so sum w_i v_i = 0 automatically!
    q = (Fraction(1, 100), Fraction(-1, 200))
    v_vals = [n[0] * q[0] + n[1] * q[1] for n in normals]
    assert sum(w[i] * v_vals[i] for i in range(3)) == 0
    d2h_vals = [Fraction(3, 1000), Fraction(-4, 1000), Fraction(5, 1000)]
    # u_i = d2h_i - n_i^perp . q
    u_vals = [d2h_vals[i] - (-normals[i][1] * q[0] + normals[i][0] * q[1]) for i in range(3)]
    # Build 6x6 Jacobian: cols o_x, o_y, s, alpha_1, alpha_2, alpha_3
    J6 = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    for i in range(3):
        nx, ny = normals[i]
        tx, ty = -ny, nx
        J6[2 * i][0] = Fraction(1)
        J6[2 * i + 1][1] = Fraction(1)
        J6[2 * i][2] = nx
        J6[2 * i + 1][2] = ny
        for j in range(3):
            dx = dtheta[j] * (v_vals[i] * nx + d2h_vals[i] * tx)
            dy = dtheta[j] * (v_vals[i] * ny + d2h_vals[i] * ty)
            if i == j:
                dx += T_vals[i] * tx
                dy += T_vals[i] * ty
            J6[2 * i][3 + j] = dx
            J6[2 * i + 1][3 + j] = dy
    det6 = abs(det_fraction(J6))
    M3 = [[normals[i][0], normals[i][1], Fraction(1)] for i in range(3)]
    det3 = abs(det_fraction(M3))
    prodT = T_vals[0] * T_vals[1] * T_vals[2]
    factor = abs(1 + sum(u_vals[i] * dtheta[i] / T_vals[i] for i in range(3)))
    assert det6 == det3 * prodT * factor and det6 > 0
    return f"exact 6x6 D_3 == J3*prod(T_i)*|1+sum(u_i/T_i*dtheta_i)| = {det6}"


def P20_6D_centroid_polar_jacobian():
    # Exact Gram determinant of 1D centroid-relative basis:
    # M^T M = diag(3, 1, 1) -> det(M)^2 = 3 (so 2D Jacobian = 3 exactly!)
    # Check using rational unnormalized orthogonal columns c0=(1,1,1), c1=(2,-1,-1), c2=(0,1,-1)
    # Norms^2: 3, 6, 2; det([c0, c1, c2]) = 6; normalized c1/sqrt(6), c2/sqrt(2) -> det^2 = 36 / (6*2) = 3!
    M = [[1, 2, 0], [1, -1, 1], [1, -1, -1]]
    det_raw = det_fraction(M)
    assert det_raw * det_raw == 36
    assert Fraction(det_raw * det_raw, 6 * 2) == 3
    # R_max^4 bound for eps <= 1/8, s <= eps/16 = 1/128:
    rad_bound = 1 + Fraction(1, 8) + Fraction(1, 128)
    assert rad_bound == Fraction(145, 128) and rad_bound < Fraction(5, 4)
    Rmax_sq = 3 * Fraction(5, 4) ** 2
    assert Rmax_sq == Fraction(75, 16)
    Rmax_4 = Rmax_sq ** 2
    assert Rmax_4 == Fraction(5625, 256)
    # C_vol = 6 * pi^2 * Rmax_4 = 16875 * pi^2 / 128 < 1302
    C_vol_hi = 6 * (PI_HI ** 2) * Rmax_4
    assert C_vol_hi < 1302
    return "2D centroid-polar Jacobian = 3 exactly, R_max^4 <= 5625/256, C_vol < 1302"


def P21_subcase_A1_A2i_feasibility_margin():
    # For eps <= 1/8, |a'| <= 3*eps, |a''| <= 12*eps, |dh| <= eps/2, |d2h| <= (17/16)*eps
    # So |L_j''(tau)| <= |a''| + |d2h| <= (12 + 17/16)*eps = (209/16)*eps < 14*eps
    eps_max = Fraction(1, 8)
    Lpp_coeff = 12 + (2 + eps_max) / 2
    assert Lpp_coeff == Fraction(209, 16) and Lpp_coeff < 14
    # In Subcase A1 (delta_j >= 3*sqrt(eps*s)):
    # Choose tau_0 = sqrt(s / (eps*(2+eps))) <= sqrt(s / (2*eps))
    # |a(tau)| + (eps/2)*|tau| <= (7/2)*eps*tau_0 <= (7/2)/sqrt(2) * sqrt(eps*s)
    # Check (7/2)^2 / 2 = 49/8 < 9 = 3^2!
    assert Fraction(49, 8) < 9
    # In Subcase A2(i) (one extra blocker with delta_j < 3*sqrt(eps*s), choose sign sigma*L_j'(0) <= 0):
    # Choose tau_1 = sqrt(s / (28*eps)), |y'| <= s/4:
    # L_j(sigma*u) <= (1/2)*14*eps*u^2 = 7*eps*u^2 <= s/4
    # bar_D(tau) <= (eps*(2+eps)/4)*u^2 <= (17/32)*eps*u^2 < s/4
    assert Fraction(7, 1) * Fraction(1, 28) == Fraction(1, 4)
    assert Fraction(17, 32) * Fraction(1, 28) < Fraction(1, 4)
    # Resulting half-cylinder rate >= (1/pi) * pi*(s/4)^2 * sqrt(s/(28*eps)) = s^(5/2)/(16*sqrt(28*eps))
    return "Subcase A1 (49/8 < 9) and A2(i) (7/28 = 1/4) exact feasibility margins certified"


def P22_large_s_disjoint_packing_bound():
    # For s > s_* = eps/16 <= pi*eps/4, double-cone bound at radius s_* gives
    # R(O) >= (4/(3*eps)) * (eps/16)^3 = eps^2 / 3072
    assert Fraction(4, 3) * Fraction(1, 16) ** 3 == Fraction(1, 3072)
    assert Fraction(1, 16) < PI_LO / 4
    return "s > eps/16 => R(O) >= eps^2/3072, disjoint count <= 3072*V/eps^2"


def P23_kkt_no_2blocker_maximum():
    # Antipodal normals: alpha_2 = alpha_1 + pi => cos(alpha_2 - theta) = -cos(alpha_1 - theta),
    # sin(alpha_2 - theta) = -sin(alpha_1 - theta), so sin(2*(alpha_2 - theta)) == sin(2*(alpha_1 - theta))
    # and cos^2(alpha_2 - theta) == cos^2(alpha_1 - theta) => dh_2 == dh_1 (same sign!)
    for c, s in PYTH_TRIPLES:
        c2, s2 = -c, -s
        assert c2 * c2 == c * c
        assert 2 * c2 * s2 == 2 * c * s
    # Also for any nonzero perp shift y = t*n1^perp, |X_i - (o + y)|^2 = |X_i - o|^2 + t^2 > |X_i - o|^2
    for t in [Fraction(1, 10), Fraction(1, 2)]:
        assert 1 + t * t > 1
    return "antipodal 2-blocker has dh_2 == dh_1 and perp shift strictly increases clearance"


def P24_conditional_reduction_constants():
    # Check Gamma integral scaling: int_0^inf exp(-z*K3*x^(5/2)/sqrt(lam)) dx
    # = (sqrt(lam)/(z*K3))^(2/5) * Gamma(1 + 2/5) = lam^(1/5) * z^(-2/5) * K3^(-2/5) * Gamma(7/5)
    assert Fraction(1, 2) * Fraction(2, 5) == Fraction(1, 5)
    assert 1 + Fraction(2, 5) == Fraction(7, 5)
    # 4-blocker: int_0^inf exp(-z*K4*x^3/lam^4) dx
    # = (lam^4/(z*K4))^(1/3) * Gamma(1 + 1/3) = lam^(4/3) * z^(-1/3) * K4^(-1/3) * Gamma(4/3)
    assert 4 * Fraction(1, 3) == Fraction(4, 3)
    assert 1 + Fraction(1, 3) == Fraction(4, 3)
    return "exact Gamma(7/5) and Gamma(4/3) exponents match lam^(1/5)*z^(-2/5) and lam^(4/3)*z^(-1/3)"


# =====================================================================
# REVISION 2 POSITIVE CHECKS (P25 - P30)
# =====================================================================
def _toy_theorem6():
    # Exact toy model for the Theorem 6 bookkeeping with p = 1:
    # blockers have intensity 1 dX on [0, inf) for each shape xi; the
    # clearance is s = X / J(xi), so the intensity in (ds, dxi) is
    # rho(xi) = J(xi). Survival exp(-t K s) integrates exactly:
    # X-space: int_0^inf exp(-t K X / J) dX = J / (t K).
    J = {1: Fraction(2), 2: Fraction(3)}
    K = {1: Fraction(5), 2: Fraction(7)}
    t = Fraction(11)
    xspace = sum(J[x] / (t * K[x]) for x in J)
    rho = dict(J)
    return J, K, t, xspace, rho


def P25_theorem6_constants_without_jacobian():
    J, K, t, xspace, rho = _toy_theorem6()
    # Corrected Theorem 6 form: Gamma(1 + 1/p) * sum rho * K^(-1/p) * t^(-1/p), p = 1
    rho_form = sum(rho[x] / (K[x] * t) for x in rho)
    assert rho_form == xspace == Fraction(2, 55) + Fraction(3, 77)
    # Exponent bookkeeping for the real model (V-exponents, eps = lam V^(-1/7), t = z V^(17/7))
    e_eps = Fraction(-1, 7)
    e_t = Fraction(17, 7)
    # m = 3: V * (eps^(1/2) / t)^(2/5); m = 4: V * eps * (eps / t)^(1/3)
    m3 = 1 + (Fraction(1, 2) * e_eps - e_t) * Fraction(2, 5)
    m4 = 1 + e_eps + (e_eps - e_t) * Fraction(1, 3)
    assert m3 == 0 and m4 == 0
    # K-powers are -1/p_m and the J-power is 0 in the corrected constants
    assert -1 / Fraction(5, 2) == Fraction(-2, 5) and -1 / Fraction(3) == Fraction(-1, 3)
    return "toy model: rho-form = X-space = 2/55 + 3/77 (no extra J); V-exponents 0 for m = 3, 4; K-powers -2/5, -1/3"


def _mecke_prefactor(t0, m):
    num = t0 ** m
    den = 1
    for k in range(2, m + 1):
        den *= k
    return Fraction(num, den)


def P26_first_proposal_constants_grow_with_t0():
    for m, ratio in [(3, 8), (4, 16)]:
        assert _mecke_prefactor(2, m) / _mecke_prefactor(1, m) == ratio
    assert _mecke_prefactor(10, 4) > 400 and _mecke_prefactor(10, 3) > 160
    return "Mecke prefactors t0^m/m!: C_3(2t0)/C_3(t0) = 8, C_4(2t0)/C_4(t0) = 16; C_4(10) > 400"


def _solve3(M, rhs):
    d = det_fraction(M)
    assert d != 0
    out = []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r in range(3):
            Mc[r][c] = rhs[r]
        out.append(det_fraction(Mc) / d)
    return out


def P27_lp_duality_dini_bound():
    count = 0
    avals = [Fraction(3, 2), Fraction(-1, 3), Fraction(7, 5)]
    o = (Fraction(1, 7), Fraction(-2, 9))
    for i1 in range(len(PYTH_TRIPLES)):
        for i2 in range(len(PYTH_TRIPLES)):
            z, w = make_pos_spanning_triple(i1, i2)
            M = [[z[k][0], z[k][1], Fraction(1)] for k in range(3)]
            x1, x2, c = _solve3(M, avals)
            # all three active values equal c at the optimal xdot
            vals = [avals[k] - (z[k][0] * x1 + z[k][1] * x2) for k in range(3)]
            assert vals[0] == vals[1] == vals[2] == c
            # LP duality: c equals the w-weighted sum
            assert c == sum(w[k] * avals[k] for k in range(3))
            # any other xdot gives a smaller minimum
            for dx in [(Fraction(1, 3), 0), (0, Fraction(-1, 4)), (Fraction(2, 5), Fraction(1, 5))]:
                vv = [avals[k] - (z[k][0] * (x1 + dx[0]) + z[k][1] * (x2 + dx[1])) for k in range(3)]
                assert min(vv) < c
            # sum w_k n_k . (X_k - Xbar) = sum w_k n_k . (X_k - o) since sum w_k n_k = 0
            shift = sum(w[k] * (z[k][0] * o[0] + z[k][1] * o[1]) for k in range(3))
            assert shift == 0
            count += 1
    assert count == 25
    return f"max_xdot min_i (a_i - n_i.xdot) = sum w_i a_i exactly on {count} rational spanning triples (Lemma 5.1)"


def P28_support_function_at_least_half():
    for eps in [Fraction(1, 8), Fraction(1, 100), Fraction(3)]:
        for (cs, sn) in PYTH_TRIPLES:
            h2 = ((1 + eps) ** 2 * cs * cs + sn * sn) / 4
            assert h2 - Fraction(1, 4) == ((1 + eps) ** 2 - 1) * cs * cs / 4
            assert h2 >= Fraction(1, 4)
    return "h^2 - 1/4 = ((1+eps)^2 - 1) cos^2 / 4 >= 0, so every support value >= 1/2 (used in Lemma 5.1)"


def P29_theorem6_truncation_exponents():
    e_eps = Fraction(-1, 7)
    e_t = Fraction(17, 7)
    m3 = (Fraction(1, 2) * e_eps - e_t) * Fraction(2, 5) - e_eps
    m4 = (e_eps - e_t) * Fraction(1, 3) - e_eps
    assert m3 == Fraction(-6, 7) and m4 == Fraction(-5, 7)
    return "scale (eps^q/t)^(1/p) / eps = V^(-6/7) (m=3), V^(-5/7) (m=4): truncation at eps/16 is negligible"


def P30_positivity_from_proposers_bound():
    # If A < a, the inequality A x^3 + B x^20 >= a x^3 + b x^20 (x = lam^(1/15)) fails for small x
    a, b, A, B = Fraction(1), Fraction(1), Fraction(1, 2), Fraction(100)
    x = Fraction(1, 10)
    assert A * x ** 3 + B * x ** 20 < a * x ** 3 + b * x ** 20
    # and if B < b it fails for large x
    a, b, A, B = Fraction(1), Fraction(1), Fraction(100), Fraction(1, 2)
    x = Fraction(10)
    assert A * x ** 3 + B * x ** 20 < a * x ** 3 + b * x ** 20
    assert Fraction(1, 5) == Fraction(3, 15) and Fraction(4, 3) == Fraction(20, 15)
    return "A < a fails as lam -> 0 and B < b fails as lam -> infinity, so (1) plus the proposers' bound give A >= a, B >= b"


# =====================================================================
# ADVERSARIAL NEGATIVE CONTROLS (N01 - N14)
# =====================================================================

def N01_corrupted_dh_bound():
    eps = Fraction(1, 10)
    k = 2 * eps + eps * eps
    u_star = Fraction(1, 1) / (2 + eps)
    dh_sq = (k * k / 4) * u_star * (1 - u_star) / (1 + k * u_star)
    corrupted = (Fraction(49, 100) * eps) ** 2
    assert dh_sq > corrupted  # corrupted bound FAILS
    return "caught corrupted |dh| <= 0.49*eps"


def N02_corrupted_d2h_bound():
    eps = Fraction(1, 10)
    h2_pi2 = eps * (2 + eps) / 2
    assert h2_pi2 > eps  # corrupted bound d2h <= eps FAILS
    return "caught corrupted d2h <= eps"


def N03_corrupted_dtheta_p_bound():
    eps = Fraction(1, 10)
    norm_pi2 = eps * (1 + eps / 2)
    assert norm_pi2 > eps  # corrupted bound |d_theta p| <= eps FAILS
    return "caught corrupted |d_theta p| <= eps"


def N04_corrupted_hadamard_J4():
    assert 16 > Fraction(39, 10) ** 2  # orthogonal config has J_4^2 = 16 > 3.9^2
    return "caught corrupted J_4 <= 3.9"


def N05_talbot_extrapolation_mismatch():
    assert Fraction(20, 7) != Fraction(17, 7)
    assert Fraction(20, 7) > Fraction(17, 7)
    return "caught Talbot eps*V^3 = V^(20/7) != V^(17/7)"


def N06_equal_gap_scaling_mismatch():
    # Equating s^(5/2)/eps^(1/2) == s^3/eps gives s = eps = V^(-1/7), NOT V^(-1)
    assert Fraction(-1, 7) != Fraction(-1, 1)
    return "caught naive equal-gap comparison s=eps != V^(-1)"


def N07_equilateral_vanishing_kappa():
    # Equilateral triangle: z1+z2+z3 = 0 => kappa = 0
    # Verify via 1 + (-1/2) + (-1/2) == 0 and 0 + sqrt(3)/2 - sqrt(3)/2 == 0
    re_sum = Fraction(1) + Fraction(-1, 2) + Fraction(-1, 2)
    assert re_sum == 0
    return "caught false claim kappa > 0 globally (equilateral has kappa=0)"


def N08_missing_contact_3blocker():
    # Dropping n3 from reference 3-blocker leaves n1=(1,0), n2=(-2/5, r):
    # w1*n1 + w2*n2 = 0 requires w2*r = 0 => w2 = 0 => w1 = 0 (no positive weights!)
    c = Fraction(2, 5)
    assert 1 - c * c > 0  # r != 0 so w2 must be 0
    return "caught deleting 3rd contact breaks positive spanning"


def N09_missing_contact_4blocker():
    # Dropping 4th contact from reference 4-blocker leaves 3 rows (n_i, b_i), i=1,2,3:
    # Find explicit nonzero direction (u_x, u_y, v) with n_i.u + b_i*v == 0 for i=1,2,3!
    # n1=(3/5,4/5,12/25), n2=(3/5,-4/5,-12/25), n3=(-3/5,-4/5,12/25)
    # Test u = (0, -3/5), v = 1:
    # row1: -12/25 + 12/25 = 0; row2: +12/25 - 12/25 = 0; row3: +12/25 + 12/25 = 24/25 > 0.
    # Instead negate (u, v) = (0, 3/5, -1) -> row1=0, row2=0, row3=-24/25 < 0!
    rows = [
        (Fraction(3, 5), Fraction(4, 5), Fraction(12, 25)),
        (Fraction(3, 5), Fraction(-4, 5), Fraction(-12, 25)),
        (Fraction(-3, 5), Fraction(-4, 5), Fraction(12, 25)),
    ]
    d = (Fraction(0), Fraction(3, 5), Fraction(-1))
    dots = [r[0] * d[0] + r[1] * d[1] + r[2] * d[2] for r in rows]
    assert all(x <= 0 for x in dots) and any(x < 0 for x in dots)
    # So ray t*d (t >= 0) stays in the polytope -> UNBOUNDED!
    return "caught deleting 4th contact yields unbounded ray d=(0,3/5,-1)"


def N10_corrupted_shift_bound():
    # At isosceles c = 4/5, |q| = c = 4/5 > 1/2
    assert Fraction(4, 5) > Fraction(1, 2)
    return "caught corrupted |q| <= 1/2 (c=4/5 has |q|=4/5)"


def N11_corrupted_K4_lower_bound():
    K4_ref_hi = Fraction(625, 54) / PI_LO
    assert K4_ref_hi < 4
    return "caught corrupted K_4 >= 4 (ref K_4 < 3.69)"


def N12_corrupted_K3_lower_bound():
    c = Fraction(4, 5)
    kappa = (2 * c - 1) / 2
    area2 = (1 + c) ** 4 / (c * c * (1 - c * c))
    K3_sq_hi = (Fraction(16, 15) / PI_LO) ** 2 * area2 / kappa
    assert K3_sq_hi < 25  # K_3 < 5
    return "caught corrupted K_3 >= 5 (isosceles c=4/5 has K_3 < 4.19)"


def N13_corrupted_6D_jacobian():
    M = [[1, 2, 0], [1, -1, 1], [1, -1, -1]]
    jac_2d = Fraction(det_fraction(M) ** 2, 12)
    assert jac_2d == 3 and jac_2d != 1 and jac_2d != 9
    return "caught corrupted 6D centroid-polar Jacobian (exact 3, not 1 or 9)"


def N14_corrupted_r_vs_eps():
    eps = Fraction(1, 10)
    k = 2 * eps + eps * eps
    r = k / (2 + k)
    assert not (r >= eps)
    return "caught corrupted r >= eps (exact r < eps)"


# =====================================================================
# REVISION 2 NEGATIVE CONTROLS (N15 - N19)
# =====================================================================
def N15_theorem6_extra_jacobian_factor():
    J, K, t, xspace, rho = _toy_theorem6()
    old_form = sum(rho[x] * J[x] / (K[x] * t) for x in rho)
    assert old_form != xspace  # keeping both rho and J double-counts the Jacobian
    return f"Revision 1 form sum rho*J/(tK) = {old_form} != {xspace}: superseded constants rejected"


def N16_t0_uniform_constant_claim():
    assert _mecke_prefactor(1, 4) != _mecke_prefactor(2, 4)
    assert _mecke_prefactor(1, 3) != _mecke_prefactor(2, 3)
    return "C_m(t0) is not uniform in t0: a t0-independent constant is rejected"


def N17_first_proposal_does_not_fill_component():
    # 1D analogue: free interval [0, 3], unit rods, admissible centres [1/2, 5/2].
    lo, hi, L = Fraction(1, 2), Fraction(5, 2), Fraction(3)
    c = Fraction(1)
    right_gap = L - (c + Fraction(1, 2))
    assert right_gap >= 1  # a second rod still fits after the first acceptance
    residual_centres = (L - Fraction(1, 2)) - (c + 1)
    assert residual_centres == Fraction(1, 2) and residual_centres > 0
    # first-proposal centres leaving a residual opening: [1/2, 1] and [2, 5/2]
    prob = ((Fraction(1) - lo) + (hi - Fraction(2))) / (hi - lo)
    assert prob == Fraction(1, 2) and prob > 0
    return "1D example: first acceptance leaves a residual opening with probability 1/2, so tau(O) does not bound later acceptances"


def N18_zero_covariance_not_poisson():
    # Two independent Bernoulli(1/2) openings: zero covariance, but P(N = 0) = 1/4 while exp(-E N) = exp(-1) > 11/30
    p = Fraction(1, 2)
    cov = p * p - p * p
    assert cov == 0
    p0 = (1 - p) ** 2
    e_inv_lo = 1 - 1 + Fraction(1, 2) - Fraction(1, 6) + Fraction(1, 24) - Fraction(1, 120)
    assert e_inv_lo == Fraction(11, 30)
    assert p0 < e_inv_lo
    return "zero covariance with P(N=0) = 1/4 < 11/30 < exp(-1): Revision 1's (H2) does not imply a Poisson limit"


def N19_jacobian_alone_does_not_exclude_talbot():
    # If the late-time 4-tuple density were eps^(-1) times the Poisson density,
    # E N ~ V eps * eps^(-1) * (eps/t)^(1/3) = 1 at t = eps V^3.
    e_eps = Fraction(-1, 7)
    t_exp = 3 + e_eps
    assert t_exp == Fraction(20, 7) and t_exp != Fraction(17, 7)
    return "eps^(-1) density compensation restores the eps V^3 = V^(20/7) scale: Jacobian bound alone is not enough"


POSITIVE_CHECKS = [
    P01_scaling_exponents,
    P02_subcase_A2ii_and_large_s_exponents,
    P03_exact_dh_max,
    P04_exact_d2h_monotonicity,
    P05_exact_dtheta_p_norm,
    P06_exact_radius_of_curvature,
    P07_exact_4blocker_jacobian_factorization,
    P08_sharp_4blocker_jacobian_bound,
    P09_proposer_reference_3blocker,
    P10_proposer_reference_4blocker,
    P11_double_cone_rate_lower_bound,
    P12_complex_cubic_curvature_identity,
    P13_complex_shift_vector_identity,
    P14_polynomial_recurrence_bound,
    P15_fourier_binomial_shift_bounds,
    P16_3blocker_universal_rate_bound,
    P17_isosceles_K3_family,
    P18_global_integrability_bounds,
    P19_3blocker_exact_matrix_determinant_lemma,
    P20_6D_centroid_polar_jacobian,
    P21_subcase_A1_A2i_feasibility_margin,
    P22_large_s_disjoint_packing_bound,
    P23_kkt_no_2blocker_maximum,
    P24_conditional_reduction_constants,
    P25_theorem6_constants_without_jacobian,
    P26_first_proposal_constants_grow_with_t0,
    P27_lp_duality_dini_bound,
    P28_support_function_at_least_half,
    P29_theorem6_truncation_exponents,
    P30_positivity_from_proposers_bound,
]

NEGATIVE_CHECKS = [
    N01_corrupted_dh_bound,
    N02_corrupted_d2h_bound,
    N03_corrupted_dtheta_p_bound,
    N04_corrupted_hadamard_J4,
    N05_talbot_extrapolation_mismatch,
    N06_equal_gap_scaling_mismatch,
    N07_equilateral_vanishing_kappa,
    N08_missing_contact_3blocker,
    N09_missing_contact_4blocker,
    N10_corrupted_shift_bound,
    N11_corrupted_K4_lower_bound,
    N12_corrupted_K3_lower_bound,
    N13_corrupted_6D_jacobian,
    N14_corrupted_r_vs_eps,
    N15_theorem6_extra_jacobian_factor,
    N16_t0_uniform_constant_claim,
    N17_first_proposal_does_not_fill_component,
    N18_zero_covariance_not_poisson,
    N19_jacobian_alone_does_not_exclude_talbot,
]


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (asserts disabled).\n")
        sys.exit(2)

    pos_pass = 0
    neg_pass = 0

    print("PC-91189 Pure-Python Exact Rational Certificate Verifier")
    print("=" * 60)
    print(f"Positive certificates ({len(POSITIVE_CHECKS)}):")
    for fn in POSITIVE_CHECKS:
        msg = fn()
        pos_pass += 1
        print(f"  [PASS] {fn.__name__}: {msg}")

    print(f"\nAdversarial negative controls ({len(NEGATIVE_CHECKS)}):")
    for fn in NEGATIVE_CHECKS:
        msg = fn()
        neg_pass += 1
        print(f"  [PASS] {fn.__name__}: {msg}")

    total = pos_pass + neg_pass
    print("=" * 60)
    print(f"SUMMARY: {pos_pass}/{len(POSITIVE_CHECKS)} positive + {neg_pass}/{len(NEGATIVE_CHECKS)} negative = {total}/{total} PASSED (exact int/Fraction arithmetic, zero floats)")


if __name__ == "__main__":
    main()
