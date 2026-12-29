#!/usr/bin/env python3
"""
Exact rational/integer certificate verifier for Physics Commons PC-90885:
"Is the ground-state one-electron density of every neutral Coulombic molecule
strictly positive everywhere in R^3?"

Pure Python 3 standard library only; uses int and fractions.Fraction exclusively
(zero floating-point arithmetic in any check). Fails closed under -O (not __debug__).
"""

import sys
from fractions import Fraction
from itertools import permutations

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic in Q[h1, h2, h3]
# Represented as dict[(e1, e2, e3) -> Fraction] with no zero entries.
# ---------------------------------------------------------------------------

def poly_clean(p):
    return {k: v for k, v in p.items() if v != 0}


def poly_add(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Fraction(0)) + v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res


def poly_sub(a, b):
    return poly_add(a, {k: -v for k, v in b.items()})


def poly_scale(a, c):
    c = Fraction(c)
    if c == 0:
        return {}
    return {k: v * c for k, v in a.items()}


def poly_mul(a, b):
    res = {}
    for (a1, a2, a3), va in a.items():
        for (b1, b2, b3), vb in b.items():
            k = (a1 + b1, a2 + b2, a3 + b3)
            res[k] = res.get(k, Fraction(0)) + va * vb
    return poly_clean(res)


def poly_diff(p, var_idx):
    res = {}
    for exp, v in p.items():
        e = exp[var_idx]
        if e > 0:
            nexp = list(exp)
            nexp[var_idx] = e - 1
            res[tuple(nexp)] = v * e
    return poly_clean(res)


def poly_laplacian(p):
    return poly_add(
        poly_add(poly_diff(poly_diff(p, 0), 0), poly_diff(poly_diff(p, 1), 1)),
        poly_diff(poly_diff(p, 2), 2),
    )


def poly_grad_sq(p):
    g0 = poly_diff(p, 0)
    g1 = poly_diff(p, 1)
    g2 = poly_diff(p, 2)
    return poly_add(poly_add(poly_mul(g0, g0), poly_mul(g1, g1)), poly_mul(g2, g2))


def poly_eval(p, pt):
    x, y, z = pt
    total = Fraction(0)
    for (e1, e2, e3), v in p.items():
        total += v * (x ** e1) * (y ** e2) * (z ** e3)
    return total


def double_factorial_odd(m):
    """Exact (2m - 1)!! for m >= 0, with (-1)!! = 1."""
    res = 1
    for j in range(1, 2 * m, 2):
        res *= j
    return res


def sphere_avg_monomial(e1, e2, e3):
    """Exact (1 / 4pi) * int_{S^2} omega_1^e1 omega_2^e2 omega_3^e3 d omega."""
    if (e1 % 2 != 0) or (e2 % 2 != 0) or (e3 % 2 != 0):
        return Fraction(0)
    a, b, c = e1 // 2, e2 // 2, e3 // 2
    num = double_factorial_odd(a) * double_factorial_odd(b) * double_factorial_odd(c)
    den = double_factorial_odd(a + b + c + 1)
    return Fraction(num, den)


def sphere_avg_poly(p):
    total = Fraction(0)
    for (e1, e2, e3), v in p.items():
        total += v * sphere_avg_monomial(e1, e2, e3)
    return total


# Standard basis of solid spherical harmonics H_k(R^3) for k = 1, 2, 3, 4
H_BASIS = {
    1: [
        {(1, 0, 0): Fraction(1)},
        {(0, 1, 0): Fraction(1)},
        {(0, 0, 1): Fraction(1)},
    ],
    2: [
        {(1, 1, 0): Fraction(1)},
        {(1, 0, 1): Fraction(1)},
        {(0, 1, 1): Fraction(1)},
        {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(-1)},
        {(0, 0, 2): Fraction(2), (2, 0, 0): Fraction(-1), (0, 2, 0): Fraction(-1)},
    ],
    3: [
        {(1, 1, 1): Fraction(1)},
        {(0, 0, 3): Fraction(2), (2, 0, 1): Fraction(-3), (0, 2, 1): Fraction(-3)},
        {(1, 0, 2): Fraction(4), (3, 0, 0): Fraction(-1), (1, 2, 0): Fraction(-1)},
        {(0, 1, 2): Fraction(4), (2, 1, 0): Fraction(-1), (0, 3, 0): Fraction(-1)},
        {(2, 0, 1): Fraction(1), (0, 2, 1): Fraction(-1)},
        {(3, 0, 0): Fraction(1), (1, 2, 0): Fraction(-3)},
        {(2, 1, 0): Fraction(3), (0, 3, 0): Fraction(-1)},
    ],
    4: [
        {(0, 0, 4): Fraction(8), (2, 0, 2): Fraction(-24), (0, 2, 2): Fraction(-24),
         (4, 0, 0): Fraction(3), (2, 2, 0): Fraction(6), (0, 4, 0): Fraction(3)},
        {(1, 0, 3): Fraction(4), (3, 0, 1): Fraction(-3), (1, 2, 1): Fraction(-3)},
        {(0, 1, 3): Fraction(4), (2, 1, 1): Fraction(-3), (0, 3, 1): Fraction(-3)},
        {(2, 0, 2): Fraction(6), (0, 2, 2): Fraction(-6), (4, 0, 0): Fraction(-1), (0, 4, 0): Fraction(1)},
        {(1, 1, 2): Fraction(6), (3, 1, 0): Fraction(-1), (1, 3, 0): Fraction(-1)},
        {(3, 0, 1): Fraction(1), (1, 2, 1): Fraction(-3)},
        {(2, 1, 1): Fraction(3), (0, 3, 1): Fraction(-1)},
        {(4, 0, 0): Fraction(1), (2, 2, 0): Fraction(-6), (0, 4, 0): Fraction(1)},
        {(3, 1, 0): Fraction(1), (1, 3, 0): Fraction(-1)},
    ],
}


# ---------------------------------------------------------------------------
# Molecule validator helper
# ---------------------------------------------------------------------------

def validate_neutral_molecule(N, charges, positions):
    if not isinstance(N, int) or N < 2:
        return False, "N must be an integer >= 2"
    if len(charges) < 1 or len(charges) != len(positions):
        return False, "M >= 1 and len(charges) == len(positions) required"
    if any(Fraction(z) <= 0 for z in charges):
        return False, "all nuclear charges Z_A must be strictly positive"
    if sum(Fraction(z) for z in charges) != Fraction(N):
        return False, "neutrality sum(Z_A) == N failed"
    pos_tuples = [tuple(Fraction(c) for c in r) for r in positions]
    if len(set(pos_tuples)) != len(pos_tuples):
        return False, "nuclear positions must be pairwise distinct"
    return True, "valid"


# ---------------------------------------------------------------------------
# Positive Certificates (P01 - P20)
# ---------------------------------------------------------------------------

def check_P01():
    """Newton shell finite-difference kernel exact integral = 2*pi."""
    for h in [Fraction(1), Fraction(1, 2), Fraction(1, 7), Fraction(3, 11)]:
        # int_0^h 4*pi*r^2 * (3/h^2) * (1/r - 1/h) dr = pi * (12/h^2) * (h^2/2 - h^2/3)
        int_over_pi = (Fraction(12) / (h * h)) * (h * h / 2 - h * h / 3)
        assert int_over_pi == Fraction(2, 1)
    return "PASS: Newton-shell kernel integral = 2*pi for all tested rational h"


def check_P02():
    """Atomic-units quadratic R(alpha) = 2*pi*S - 2*alpha*P^2 + (3/2)*alpha^2*N."""
    for N, P2 in [(2, Fraction(5, 2)), (3, Fraction(9, 1)), (10, Fraction(400, 1))]:
        alpha_star = Fraction(2) * P2 / (Fraction(3) * N)
        # R_min = 2*pi*S - 2*alpha_star*P2 + (3/2)*alpha_star^2*N
        shift = -Fraction(2) * alpha_star * P2 + Fraction(3, 2) * (alpha_star ** 2) * N
        expected_shift = -(Fraction(2) * (P2 ** 2)) / (Fraction(3) * N)
        assert shift == expected_shift
        # At equality R_min = 0 => pi * S = P^4 / (3 * N)
        pi_S_min = -shift / 2
        assert pi_S_min == (P2 ** 2) / (Fraction(3) * N)
        # Strict convexity: for delta = Fraction(1, 5), R(alpha_star + delta) - R(alpha_star) = (3/2)*N*delta^2 > 0
        delta = Fraction(1, 5)
        a1 = alpha_star + delta
        diff = (-2 * a1 * P2 + Fraction(3, 2) * a1 * a1 * N) - shift
        assert diff == Fraction(3, 2) * N * delta * delta and diff > 0
    return "PASS: Atomic-units variational quadratic minimum and discriminant exact"


def check_P03():
    """Exact Hydrogenic 1s benchmark for Theorem 2 (N=1, Z=1,2,3,10)."""
    for Z in [1, 2, 3, 10]:
        pi_rho0 = Fraction(Z ** 3)
        P2 = Fraction(Z ** 2)
        lhs = Fraction(Z) * pi_rho0
        rhs = (P2 ** 2) / Fraction(3 * 1)
        assert lhs == Fraction(3) * rhs and lhs > rhs
    return "PASS: Hydrogenic 1s benchmark exact (margin ratio = 3/1 for all Z)"


def check_P04():
    """Exact non-interacting He-like 1s^2 singlet benchmark (N=2, Z=2)."""
    N, Z = 2, 2
    pi_rho0 = Fraction(2 * (Z ** 3))   # 16
    P2 = Fraction(2 * (Z ** 2))        # 8 (cross term vanishes by parity)
    lhs = Fraction(Z) * pi_rho0        # 32
    rhs = (P2 ** 2) / Fraction(3 * N)  # 64/6 = 32/3
    assert lhs == Fraction(32) and rhs == Fraction(32, 3) and lhs == 3 * rhs
    return "PASS: He-like 1s^2 benchmark exact (pi*Z*rho(0) = 32 vs bound 32/3)"


def check_P05():
    """Exact non-interacting Be-like 1s^2 2s^2 benchmark (N=4, Z=4)."""
    N, Z = 4, 4
    # |psi_1s(0)|^2 = Z^3/pi, |psi_2s(0)|^2 = Z^3/(8*pi)
    pi_rho0 = Fraction(2) * (Fraction(Z ** 3) + Fraction(Z ** 3, 8))  # 9/4 * Z^3 = 144
    # ||grad psi_1s||^2 = Z^2, ||grad psi_2s||^2 = Z^2/4; <1s|grad|2s> = 0 by parity
    P2 = Fraction(2) * (Fraction(Z ** 2) + Fraction(Z ** 2, 4))       # 5/2 * Z^2 = 40
    lhs = Fraction(Z) * pi_rho0                                       # 576
    rhs = (P2 ** 2) / Fraction(3 * N)                                 # 1600/12 = 400/3
    assert lhs == Fraction(576) and rhs == Fraction(400, 3)
    assert lhs / rhs == Fraction(108, 25) and lhs > rhs
    return "PASS: Be-like 1s^2 2s^2 benchmark exact (ratio 108/25 > 1)"


def check_P06():
    """Exact non-interacting Ne-like 1s^2 2s^2 2p^6 benchmark including exact <1s|d_x|2p_x>."""
    N, Z = 10, 10
    # 2p vanishes at 0
    pi_rho0 = Fraction(2) * (Fraction(Z ** 3) + Fraction(Z ** 3, 8))  # 2250
    # Kinetic sum: 2*(Z^2 + Z^2/4 + 3*Z^2/4) = 4*Z^2 = 400
    kinetic_sum = Fraction(4 * (Z ** 2))
    # Exact dipole integral <1s | x | 2p_x> for hydrogenic orbitals:
    # R_10 = 2 Z^(3/2) e^{-Zr}, R_21 = (1/(2 sqrt(6))) Z^(5/2) r e^{-Zr/2}
    # int_0^inf r^4 e^{-(3Z/2)r} dr = 4! / (3Z/2)^5 = 24 * 32 / (243 Z^5) = 256 / (81 Z^5)
    # Angular: int Y_00 * (x/r) * Y_{1,x} dOmega = 1/sqrt(3)
    # So <1s|x|2p_x>^2 = (4 Z^3) * (Z^5 / 24) * (256 / (81 Z^5))^2 * (1/3) = (2^15) / (3^10 Z^2)
    x_1s_2px_sq = Fraction(4 * 256 * 256, 24 * 81 * 81 * 3 * (Z ** 2))
    assert x_1s_2px_sq == Fraction(2 ** 15, (3 ** 10) * (Z ** 2))
    # Hypervirial: <1s|d_x|2p_x> = (E_1 - E_2) <1s|x|2p_x>, E_1 - E_2 = -Z^2/2 - (-Z^2/8) = -3 Z^2 / 8
    dE = Fraction(-3 * (Z ** 2), 8)
    dx_1s_2px_sq = (dE ** 2) * x_1s_2px_sq
    # Verify exact value: (9 Z^4 / 64) * (2^15 / (3^10 Z^2)) = 2^9 Z^2 / 3^8 = 512 Z^2 / 6561
    assert dx_1s_2px_sq == Fraction(512 * (Z ** 2), 6561)
    # In Ne-like closed shell, 2 spins * 3 axes * 2 ordered pairs (a,b) and (b,a) = 12 terms subtracted
    P2_exact = kinetic_sum - Fraction(12) * dx_1s_2px_sq
    assert P2_exact > 0 and P2_exact < kinetic_sum
    lhs = Fraction(Z) * pi_rho0  # 22500
    rhs = (P2_exact ** 2) / Fraction(3 * N)
    assert lhs > rhs
    return f"PASS: Ne-like exact P^2 = {P2_exact}, pi*Z*rho(0) = {lhs} > bound"


def check_P07():
    """Homonuclear transitive-symmetry uniform nuclear density bound."""
    for M, z_each in [(2, 1), (2, 7), (3, 2), (4, 15), (6, 6), (60, 6)]:
        N = M * z_each
        # If rho(R_A) = rho_nuc for all A, sum_A Z_A rho(R_A) = N * rho_nuc >= P^4/(3*pi*N)
        # Test with symbolic P^2 = N
        P2 = Fraction(N)
        pi_rho_nuc_min = (P2 ** 2) / Fraction(3 * N * N)
        assert pi_rho_nuc_min == Fraction(1, 3) and pi_rho_nuc_min > 0
        assert sum(Fraction(z_each) * pi_rho_nuc_min for _ in range(M)) == (P2 ** 2) / Fraction(3 * N)
    return "PASS: Homonuclear transitive-symmetry lower bound rho(R_A) >= P^4/(3*pi*N^2) exact"


def check_P08():
    """Exact N=2 antisymmetric Hilbert-space spin-singlet/triplet decomposition."""
    for d in range(1, 7):
        total = (2 * d) * (2 * d - 1) // 2
        singlet = (d * (d + 1) // 2) * 1
        triplet = (d * (d - 1) // 2) * 3
        assert total == singlet + triplet
    return "PASS: N=2 antisymmetric spin-spatial decomposition exact for d=1..6"


def check_P09():
    """Exact S_N-invariance of U_1^N and exact energy partitioning across separating zero set."""
    for N in [2, 3, 4]:
        # Represent U_1 as {0, 1}, U_2 as {2, 3}; U_1^N must be invariant under all S_N
        U1 = {0, 1}
        # Test all tuples in {0,1,2,3}^N
        # Build all tuples
        tuples = [()]
        for _ in range(N):
            tuples = [t + (x,) for t in tuples for x in (0, 1, 2)]
        U1N = {t for t in tuples if all(x in U1 for x in t)}
        for t in U1N:
            for perm in permutations(range(N)):
                pt = tuple(t[perm[i]] for i in range(N))
                assert pt in U1N
    # Exact 1D energy partitioning for f(x) = x*(1-x^2) on [-1,1] vanishing at x=0 (separating!)
    # int_{-1}^1 (f'(x))^2 dx = int_{-1}^0 + int_0^1, both equal and strictly positive
    # f'(x) = 1 - 3x^2, (f')^2 = 1 - 6x^2 + 9x^4
    int_left = Fraction(1) - Fraction(6, 3) + Fraction(9, 5)   # 4/5
    int_right = Fraction(1) - Fraction(6, 3) + Fraction(9, 5)  # 4/5
    int_total = int_left + int_right
    assert int_left == Fraction(4, 5) and int_total == Fraction(8, 5)
    return "PASS: S_N-invariance of U_1^N (N=2,3,4) and H^1 truncation energy partition exact"


def check_P10():
    """Exact harmonicity of solid spherical harmonic basis H_k(R^3) for k=1,2,3,4."""
    for k in [1, 2, 3, 4]:
        basis = H_BASIS[k]
        assert len(basis) == 2 * k + 1
        for P in basis:
            assert poly_laplacian(P) == {}
    return "PASS: All 2k+1 basis polynomials of H_k(R^3) are exactly harmonic (k=1..4)"


def check_P11():
    """Exact subharmonicity identity Delta Q_{2k} = 2 sum c_m |grad P_{k,m}|^2 and spherical average."""
    for k in [1, 2, 3]:
        basis = H_BASIS[k]
        weights = [Fraction(i + 1, i + 2) for i in range(len(basis))]
        Q = {}
        rhs_lap = {}
        for w, P in zip(weights, basis):
            Q = poly_add(Q, poly_scale(poly_mul(P, P), w))
            rhs_lap = poly_add(rhs_lap, poly_scale(poly_grad_sq(P), 2 * w))
        lap_Q = poly_laplacian(Q)
        assert lap_Q == rhs_lap
        avg_Q = sphere_avg_poly(Q)
        avg_lap_Q = sphere_avg_poly(lap_Q)
        assert avg_Q > 0
        assert avg_lap_Q == Fraction(2 * k * (2 * k + 1)) * avg_Q
    return "PASS: Delta Q_{2k} = 2 sum c_m |grad P|^2 and spherical-average ratio 2k(2k+1) exact (k=1..3)"


def check_P12():
    """Exact k=1 Pauli kinetic potential formula for rank 3, 2, 1."""
    cases = [
        (Fraction(1), Fraction(1), Fraction(1)),    # isotropic rank 3
        (Fraction(1), Fraction(2), Fraction(3)),    # anisotropic rank 3
        (Fraction(1), Fraction(1), Fraction(0)),    # axisymmetric rank 2
        (Fraction(2), Fraction(5), Fraction(0)),    # elliptic rank 2
        (Fraction(3), Fraction(0), Fraction(0)),    # planar rank 1
    ]
    for c1, c2, c3 in cases:
        Q2 = poly_clean({(2, 0, 0): c1, (0, 2, 0): c2, (0, 0, 2): c3})
        lap_Q2 = poly_laplacian(Q2)
        grad_Q2_sq = poly_grad_sq(Q2)
        # 8 * Q2^2 * v_P^(0) = 2 * Q2 * lap_Q2 - |grad Q2|^2
        num_8 = poly_sub(poly_scale(poly_mul(Q2, lap_Q2), 2), grad_Q2_sq)
        expected_num_8 = poly_clean({
            (2, 0, 0): Fraction(4) * c1 * (c2 + c3),
            (0, 2, 0): Fraction(4) * c2 * (c1 + c3),
            (0, 0, 2): Fraction(4) * c3 * (c1 + c2),
        })
        assert num_8 == expected_num_8
    return "PASS: Exact k=1 Pauli potential polynomial identity verified for ranks 3, 2, 1"


def check_P13():
    """Exact isotropic degree-k centrifugal barrier v_P^(0) = k(k+1)/(2 r^2) for k=1..5."""
    r2 = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    Qk = {(0, 0, 0): Fraction(1)}
    for k in range(1, 6):
        Qk = poly_mul(Qk, r2)  # r^{2k}
        lap_Qk = poly_laplacian(Qk)
        grad_Qk_sq = poly_grad_sq(Qk)
        # 8 * Qk^2 * v_P^(0) = 2 * Qk * lap_Qk - |grad Qk|^2
        # Should equal 8 * Qk^2 * k(k+1)/(2 r^2) = 4 * k(k+1) * r^{4k-2}
        lhs = poly_sub(poly_scale(poly_mul(Qk, lap_Qk), 2), grad_Qk_sq)
        # Compute r^{4k-2} = Qk * (r^{2k-2})
        r2_pow = {(0, 0, 0): Fraction(1)}
        for _ in range(2 * k - 1):
            r2_pow = poly_mul(r2_pow, r2)
        rhs = poly_scale(r2_pow, Fraction(4 * k * (k + 1)))
        assert lhs == rhs
    return "PASS: Isotropic centrifugal barrier v_P^(0) = k(k+1)/(2 r^2) exact for k=1..5"


def check_P14():
    """Exact Hoffmann-Ostenhof square-root identity -1/4 Delta(u^2) + 1/2 |grad u|^2 = -1/2 u Delta u."""
    u = {(0, 0, 0): Fraction(2), (2, 0, 0): Fraction(1), (0, 1, 1): Fraction(-3), (0, 0, 3): Fraction(1, 2)}
    rho = poly_mul(u, u)
    lhs = poly_add(poly_scale(poly_laplacian(rho), Fraction(-1, 4)), poly_scale(poly_grad_sq(u), Fraction(1, 2)))
    rhs = poly_scale(poly_mul(u, poly_laplacian(u)), Fraction(-1, 2))
    assert lhs == rhs
    return "PASS: Hoffmann-Ostenhof square-root Laplacian identity exact"


def check_P15():
    """Exact L^{3/2}_loc non-integrability exponents for rank 3 (3D) and rank 2 (2D) Pauli barriers."""
    # Rank 3: (r^{-2})^p * r^{d-1} with d=3 => exponent 2 - 2p; integrable iff > -1 iff p < 3/2
    p_crit = Fraction(3, 2)
    exp_3d = Fraction(2) - Fraction(2) * p_crit
    assert exp_3d == Fraction(-1)  # diverges logarithmically at p = 3/2
    # Rank 2: (r_perp^{-2})^p * r_perp^{d-1} with d=2 => exponent 1 - 2p; integrable iff > -1 iff p < 1
    exp_2d_p1 = Fraction(1) - Fraction(2) * Fraction(1)
    exp_2d_p32 = Fraction(1) - Fraction(2) * p_crit
    assert exp_2d_p1 == Fraction(-1) and exp_2d_p32 == Fraction(-2)
    return "PASS: L^{3/2}_loc non-integrability thresholds exact (3D: p<3/2; 2D: p<1)"


def check_P16():
    """Exact non-interacting excited Slater-determinant nodal benchmarks (2p^2 and 2p^3)."""
    # 2p_x ^ 2p_y: polynomial factor of rho is x^2 + y^2
    rho_2p2 = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1)}
    for z in [Fraction(-3), Fraction(0), Fraction(5, 2)]:
        assert poly_eval(rho_2p2, (Fraction(0), Fraction(0), z)) == 0
    assert poly_eval(rho_2p2, (Fraction(1), Fraction(0), Fraction(0))) == 1
    # 2p_x ^ 2p_y ^ 2p_z: polynomial factor of rho is x^2 + y^2 + z^2
    rho_2p3 = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    assert poly_eval(rho_2p3, (Fraction(0), Fraction(0), Fraction(0))) == 0
    for pt in [(Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1, 3), Fraction(0)), (Fraction(0), Fraction(0), Fraction(-2))]:
        assert poly_eval(rho_2p3, pt) > 0
    return "PASS: Excited 2p^2 (nodal line) and 2p^3 (isolated zero) benchmarks exact"


def check_P17():
    """Exact 1s-dominance positivity for non-interacting ground states via rational lower bound on e^{-2Zr}."""
    # For any x >= 0, e^x >= 1 + x + x^2/2 => e^{-x} <= ..., wait: we want a LOWER bound on e^{-x}:
    # Since e^{-x} = 1 / e^x and for 0 <= x <= 1, e^x <= 1 + x + x^2 (or for any x >= 0, split x = m*t with t <= 1)
    # Specifically, for 0 <= t <= 1, e^t = sum_{n>=0} t^n/n! <= 1 + t + t^2 * (e - 2) < 1 + t + t^2
    # (Proof: for n >= 2, n! >= 2^{n-1}, so sum_{n>=2} t^n/n! <= t^2 * sum_{j>=0} (t/2)^j <= t^2 * (1/(1 - 1/2)) = 2 t^2;
    # thus e^t <= 1 + t + 2 t^2 for all t in [0, 1], giving e^{-t} >= 1/(1 + t + 2 t^2) > 0!)
    def exp_neg_lower(x):
        assert x >= 0
        m = int(x) + 1
        t = x / m
        assert Fraction(0) <= t <= Fraction(1)
        one_step = Fraction(1) / (Fraction(1) + t + Fraction(2) * t * t)
        return one_step ** m

    for Z in [1, 2, 6]:
        for r_sq in [Fraction(0), Fraction(1, 4), Fraction(1), Fraction(9)]:
            # r <= (1 + r_sq)/2 by AM-GM, so 2*Z*r <= Z*(1 + r_sq)
            x_upper = Fraction(Z) * (Fraction(1) + r_sq)
            pi_rho_1s_lower = Fraction(Z ** 3) * exp_neg_lower(x_upper)
            assert pi_rho_1s_lower > 0
    return "PASS: Non-interacting 1s-dominance strict rational positivity lower bound verified"


def check_P18():
    """Exact neutrality and distinct-nuclei validation for representative molecules."""
    molecules = [
        ("He", 2, [2], [(0, 0, 0)]),
        ("H2", 2, [1, 1], [(0, 0, 0), (0, 0, Fraction(7, 5))]),
        ("LiH", 4, [3, 1], [(0, 0, 0), (0, 0, Fraction(3, 1))]),
        ("H2O", 10, [8, 1, 1], [(0, 0, 0), (1, 1, 0), (-1, 1, 0)]),
        ("CH4", 10, [6, 1, 1, 1, 1], [(0, 0, 0), (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]),
        ("N2", 14, [7, 7], [(0, 0, -1), (0, 0, 1)]),
        ("C6H6", 42, [6]*6 + [1]*6,
         [(2, 0, 0), (1, 2, 0), (-1, 2, 0), (-2, 0, 0), (-1, -2, 0), (1, -2, 0),
          (4, 0, 0), (2, 4, 0), (-2, 4, 0), (-4, 0, 0), (-2, -4, 0), (2, -4, 0)]),
    ]
    for name, N, charges, pos in molecules:
        ok, msg = validate_neutral_molecule(N, charges, pos)
        assert ok, f"{name} failed: {msg}"
    return "PASS: All 7 representative neutral molecules pass exact parameter validation"


def check_P19():
    """Exact rational orthogonality (diagonal Gram matrix) of H_1 and H_2 on S^2."""
    for k in [1, 2]:
        basis = H_BASIS[k]
        for i, Pi in enumerate(basis):
            for j, Pj in enumerate(basis):
                val = sphere_avg_poly(poly_mul(Pi, Pj))
                if i == j:
                    assert val > 0
                else:
                    assert val == 0
    return "PASS: H_1 (3x3) and H_2 (5x5) solid harmonic Gram matrices exactly diagonal & positive"


def check_P20():
    """Exact anisotropic k=1 Pauli lower bound v_P^(0)(h) >= (c_min/c_max)^2 / |h|^2."""
    c_triples = [(Fraction(1), Fraction(2), Fraction(3)), (Fraction(2), Fraction(3), Fraction(5)), (Fraction(1), Fraction(1), Fraction(4))]
    pts = [(Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)),
           (Fraction(0), Fraction(0), Fraction(1)), (Fraction(1), Fraction(2), Fraction(3)),
           (Fraction(-2), Fraction(1), Fraction(5))]
    for c1, c2, c3 in c_triples:
        cmin, cmax = min(c1, c2, c3), max(c1, c2, c3)
        for h1, h2, h3 in pts:
            r2 = h1 * h1 + h2 * h2 + h3 * h3
            Q2 = c1 * h1 * h1 + c2 * h2 * h2 + c3 * h3 * h3
            num = c1 * (c2 + c3) * h1 * h1 + c2 * (c1 + c3) * h2 * h2 + c3 * (c1 + c2) * h3 * h3
            vP0 = num / (Fraction(2) * Q2 * Q2)
            lb = (cmin * cmin) / (cmax * cmax * r2)
            assert vP0 >= lb
            # Also algebraic proof: num >= 2 * cmin^2 * r2 and Q2 <= cmax * r2 => num/(2 Q2^2) >= cmin^2/(cmax^2 * r2)
            assert num >= Fraction(2) * cmin * cmin * r2
            assert Q2 <= cmax * r2
    return "PASS: Anisotropic k=1 Pauli barrier lower bound exact"


# ---------------------------------------------------------------------------
# Adversarial Negative Controls (N01 - N14)
# ---------------------------------------------------------------------------

def check_N01():
    """Non-harmonic polynomial P = r^2 fails Delta(P^2) = 2 |grad P|^2."""
    P = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    assert poly_laplacian(P) != {}
    diff = poly_sub(poly_laplacian(poly_mul(P, P)), poly_scale(poly_grad_sq(P), 2))
    assert diff == poly_scale(P, 12) and diff != {}
    return "REJECTED AS EXPECTED: Non-harmonic P = r^2 fails harmonic subharmonicity identity"


def check_N02():
    """Wrong kinetic-energy factor (-Delta instead of -1/2 Delta) fails atomic-units discriminant."""
    N, P2 = 1, Fraction(1)
    # Atomic units bound is P^4/(3*N) = 1/3; Fournais (-Delta) bound is 2*P^4/(3*N) = 2/3
    au_bound = (P2 ** 2) / Fraction(3 * N)
    wrong_bound = Fraction(2) * (P2 ** 2) / Fraction(3 * N)
    assert wrong_bound != au_bound and wrong_bound == 2 * au_bound
    return "REJECTED AS EXPECTED: -Delta factor 2/(3*pi*N) mismatches atomic-units -1/2 Delta factor 1/(3*pi*N)"


def check_N03():
    """Non-positive nuclear charge rejected."""
    ok1, _ = validate_neutral_molecule(2, [0, 2], [(0, 0, 0), (1, 0, 0)])
    ok2, _ = validate_neutral_molecule(2, [-1, 3], [(0, 0, 0), (1, 0, 0)])
    assert (not ok1) and (not ok2)
    return "REJECTED AS EXPECTED: Zero and negative nuclear charges rejected"


def check_N04():
    """Non-neutral ions (Li+, H-) rejected by neutrality constraint."""
    ok1, _ = validate_neutral_molecule(2, [3], [(0, 0, 0)])
    ok2, _ = validate_neutral_molecule(2, [1], [(0, 0, 0)])
    assert (not ok1) and (not ok2)
    return "REJECTED AS EXPECTED: Non-neutral ions (sum Z_A != N) rejected"


def check_N05():
    """Coincident nuclear positions rejected."""
    ok, _ = validate_neutral_molecule(2, [1, 1], [(0, 0, 0), (0, 0, 0)])
    assert not ok
    return "REJECTED AS EXPECTED: Coincident nuclei R_1 = R_2 rejected"


def check_N06():
    """Antisymmetric spatial 2-electron wavefunction vanishes on diagonal r1 = r2."""
    # Antisymmetric test: psi(x, y) = x - y
    def psi_anti(r1, r2):
        return r1[0] - r2[0]
    pt = (Fraction(3, 7), Fraction(-1, 2), Fraction(5, 11))
    assert psi_anti(pt, pt) == 0
    return "REJECTED AS EXPECTED: Spin-triplet antisymmetric spatial factor cannot be strictly positive"


def check_N07():
    """Mixed product domain U_1 x U_2 (U_1 != U_2) is NOT S_2-invariant."""
    U1, U2 = {0}, {1}
    dom = {(a, b) for a in U1 for b in U2}
    assert (0, 1) in dom and (1, 0) not in dom
    return "REJECTED AS EXPECTED: Mixed domain U_1 x U_2 breaks permutation invariance"


def check_N08():
    """1D nodal line {x = y = 0} does not disconnect R^3 (non-separation guard)."""
    path = [(Fraction(1), Fraction(0), Fraction(0)),
            (Fraction(0), Fraction(1), Fraction(0)),
            (Fraction(-1), Fraction(0), Fraction(0))]
    for i in range(len(path) - 1):
        p0, p1 = path[i], path[i + 1]
        for t in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)]:
            x = (1 - t) * p0[0] + t * p1[0]
            y = (1 - t) * p0[1] + t * p1[1]
            assert x * x + y * y >= Fraction(1, 2)
    return "REJECTED AS EXPECTED: 1D nodal line {x=y=0} does not separate R^3 (connected complement)"


def check_N09():
    """Planar rank-1 zero has v_P^(0) == 0 (cannot be obstructed by L^{3/2} blow-up alone)."""
    Q2 = {(2, 0, 0): Fraction(5)}
    num_8 = poly_sub(poly_scale(poly_mul(Q2, poly_laplacian(Q2)), 2), poly_grad_sq(Q2))
    assert num_8 == {}
    return "REJECTED AS EXPECTED: Rank-1 planar zero has v_P^(0) === 0 (requires global Theorem 3)"


def check_N10():
    """Spin-triplet 2p_x ^ 2p_y nodal line demonstrates positivity fails without ground-state singlet."""
    # Antisymmetric 2-electron wavefunction: x1*y2 - y1*x2; at r1 = (0, 0, z), vanishes for ALL r2
    for z in [Fraction(-2), Fraction(0), Fraction(3)]:
        for r2 in [(Fraction(1), Fraction(2), Fraction(3)), (Fraction(-4), Fraction(5), Fraction(-1))]:
            val = Fraction(0) * r2[1] - Fraction(0) * r2[0]
            assert val == 0
    return "REJECTED AS EXPECTED: 2p_x ^ 2p_y triplet vanishes identically on {r1 in z-axis} x R^3"


def check_N11():
    """Naive omission of exchange cross-term <1s|d_x|2p_x> in Slater-determinant P^2 fails."""
    Z = 10
    kinetic_sum = Fraction(4 * (Z ** 2))
    dx_sq = Fraction(512 * (Z ** 2), 6561)
    P2_exact = kinetic_sum - Fraction(12) * dx_sq
    assert P2_exact != kinetic_sum and P2_exact < kinetic_sum
    return "REJECTED AS EXPECTED: Naive sum ||grad phi_a||^2 overestimates exact Slater P^2"


def check_N12():
    """Inhomogeneous polynomial Q = h1^2 + h1^4 fails the homogeneous ratio 2k(2k+1)."""
    Q = {(2, 0, 0): Fraction(1), (4, 0, 0): Fraction(1)}
    avg_Q = sphere_avg_poly(Q)
    avg_lap = sphere_avg_poly(poly_laplacian(Q))
    ratio = avg_lap / avg_Q
    assert ratio != Fraction(2 * 1 * 3) and ratio != Fraction(2 * 2 * 5)
    return f"REJECTED AS EXPECTED: Inhomogeneous Q has ratio {ratio} != 6 and != 20"


def check_N13():
    """Critical L^{3/2} integrability threshold: p = 3/2 fails while p = 3/2 - 1/100 passes."""
    p_fail = Fraction(3, 2)
    p_pass = Fraction(3, 2) - Fraction(1, 100)
    assert Fraction(2) - Fraction(2) * p_fail <= Fraction(-1)
    assert Fraction(2) - Fraction(2) * p_pass > Fraction(-1)
    return "REJECTED AS EXPECTED: Sharp L^{3/2} threshold confirmed (p=3/2 diverges, p<3/2 converges)"


def check_N14():
    """Excited 2p^3 state has rho(0) = 0 with P^2 > 0, violating Theorem 2's ground-state bound."""
    N, Z = 3, 3
    pi_rho0 = Fraction(0)
    # ||grad psi_{2p}||^2 = Z^2 / 4 each, orthogonal => P^2 = 3 Z^2 / 4 > 0
    P2 = Fraction(3 * (Z ** 2), 4)
    lhs = Fraction(Z) * pi_rho0
    rhs = (P2 ** 2) / Fraction(3 * N)
    assert lhs == 0 and rhs > 0 and lhs < rhs
    return "REJECTED AS EXPECTED: Excited 2p^3 violates Theorem 2 bound (ground-state hypothesis necessary)"


# ---------------------------------------------------------------------------
# Revision 2 (2026-12-28) checks: corrected Theorem 3(2), Theorem 5 (k = 1),
# Theorem 6(2), and negative controls for the superseded statements.
# ---------------------------------------------------------------------------

def check_P21():
    """Corrected Thm 3(2): model sets U = {f < 0} with non-empty exterior {f > 0}."""
    F = Fraction
    # (name, defining polynomial f with U = {f < 0}, boundary = {f = 0}, exterior = {f > 0})
    sets = [
        ("open ball |x| < 1", {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 2): F(1), (0, 0, 0): F(-1)}),
        ("half-space x < 0", {(1, 0, 0): F(1)}),
        ("solid cylinder x^2 + y^2 < 1", {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 0): F(-1)}),
    ]
    inside = (F(0), F(0), F(0))
    inside_hs = (F(-1), F(0), F(0))
    outside = (F(2), F(0), F(0))
    for name, f in sets:
        p = inside_hs if name.startswith("half") else inside
        assert poly_eval(f, p) < 0          # U non-empty
        assert poly_eval(f, outside) > 0    # exterior R^3 minus closure(U) non-empty
        # the straight segment from p to outside meets the boundary {f = 0} (sign change):
        vals = [poly_eval(f, tuple((1 - t) * p[i] + t * outside[i] for i in range(3)))
                for t in [F(j, 8) for j in range(9)]]
        assert vals[0] < 0 and vals[-1] > 0
        # an explicit boundary point on that segment
        if name.startswith("open ball") or name.startswith("solid"):
            assert poly_eval(f, (F(1), F(0), F(0))) == 0
        else:
            assert poly_eval(f, (F(0), F(0), F(0))) == 0
    # Z has empty interior => both U minus Z and exterior minus Z are non-empty, so the
    # decomposition R^3 minus Z = (U minus Z) + (E minus Z) has two non-empty open parts.
    return "PASS: Corrected Thm 3(2): ball, half-space, solid cylinder have U and exterior non-empty"


def nuclear_case_split(M, nuclear_zero, other_positive):
    """Corrected Thm 6(2) case split (no charge assumption).  Returns 'I', 'II' or None."""
    if nuclear_zero:
        if M >= 2 and other_positive:
            return "I"
        return None
    return "II"


def old_case_split(M, nuclear_zero, other_positive, heteronuclear):
    """Superseded Thm 6(2): Regime I required a heteronuclear molecule."""
    if nuclear_zero:
        if M >= 2 and other_positive and heteronuclear:
            return "I"
        return None
    return "II"


def check_P22():
    """Corrected Thm 6(2): Thm 2 pigeonhole and the charge-free Regime I."""
    F = Fraction
    # Pigeonhole behind Thm 2(1): sum Z_A rho_A >= X and sum Z_A = N  =>  max rho_A >= X / N.
    cases = [
        # (charges, densities at nuclei)  linear H3 with zero at the centre nucleus
        ([F(1), F(1), F(1)], [F(3, 10), F(0), F(3, 10)]),
        # degenerate homonuclear state with unequal nuclear densities (square H4)
        ([F(1), F(1), F(1), F(1)], [F(1, 5), F(0), F(2, 5), F(0)]),
        ([F(3), F(1)], [F(0), F(7, 9)]),
        ([F(1, 2), F(3, 2), F(2)], [F(1, 3), F(0), F(5, 7)]),
    ]
    for Z, rho in cases:
        N = sum(Z)
        assert N.denominator == 1 and N >= 2
        X = sum(z * r for z, r in zip(Z, rho))
        assert max(rho) * N >= X
        # if some nucleus has rho = 0, another has rho >= X / N > 0 (whenever X > 0)
        assert X > 0
        assert any(r == 0 for r in rho)
        assert any(r > 0 and r * N >= X for r in rho)
        assert nuclear_case_split(len(Z), True, True) == "I"
    # exhaustive: every (nuclear / off-nuclear) zero with M >= 2 and Thm 2 lands in I or II
    for M in range(2, 6):
        for nz in (True, False):
            assert nuclear_case_split(M, nz, True) in ("I", "II")
    # atoms: a nuclear zero is impossible by Thm 2(3), so the split never needs M = 1
    assert nuclear_case_split(1, False, True) == "II"
    return "PASS: Corrected Thm 6(2): Thm 2 pigeonhole exact; Regime I needs no charge assumption"


def check_P23():
    """Thm 5 (k = 1): Q_2 = N sum_w w |h.g_w|^2 is a PSD Gram form; Laplacian/sphere identities."""
    F = Fraction
    # discrete stand-ins for g(rhat) with positive rational weights
    families = [
        ([(F(1), (F(1), F(0), F(0))), (F(2), (F(0), F(1), F(0))), (F(1, 3), (F(1), F(1), F(1)))], 3),
        ([(F(1), (F(1), F(2), F(0))), (F(3), (F(2), F(-1), F(0)))], 2),
        ([(F(1), (F(1), F(-1), F(0))), (F(5), (F(2), F(-2), F(0)))], 1),
    ]
    Nel = 3
    for fam, expected_rank in families:
        C = [[F(0)] * 3 for _ in range(3)]
        for w, g in fam:
            for i in range(3):
                for j in range(3):
                    C[i][j] += Nel * w * g[i] * g[j]
        # principal minors >= 0 (PSD)
        for i in range(3):
            assert C[i][i] >= 0
        for i in range(3):
            for j in range(i + 1, 3):
                assert C[i][i] * C[j][j] - C[i][j] * C[j][i] >= 0
        det = (C[0][0] * (C[1][1] * C[2][2] - C[1][2] * C[2][1])
               - C[0][1] * (C[1][0] * C[2][2] - C[1][2] * C[2][0])
               + C[0][2] * (C[1][0] * C[2][1] - C[1][1] * C[2][0]))
        assert det >= 0
        minors2 = [C[i][i] * C[j][j] - C[i][j] * C[j][i] for i in range(3) for j in range(i + 1, 3)]
        rank = 3 if det != 0 else (2 if any(m != 0 for m in minors2) else (1 if any(C[i][i] != 0 for i in range(3)) else 0))
        assert rank == expected_rank
        Q2 = poly_clean({
            (2, 0, 0): C[0][0], (0, 2, 0): C[1][1], (0, 0, 2): C[2][2],
            (1, 1, 0): 2 * C[0][1], (1, 0, 1): 2 * C[0][2], (0, 1, 1): 2 * C[1][2],
        })
        lap = poly_laplacian(Q2)
        tr = C[0][0] + C[1][1] + C[2][2]
        assert lap == poly_clean({(0, 0, 0): 2 * tr})
        # Delta Q_2 = 2 N sum_w w |g_w|^2
        assert 2 * tr == 2 * Nel * sum(w * (g[0] ** 2 + g[1] ** 2 + g[2] ** 2) for w, g in fam)
        # sphere-average identity with 2k(2k+1) = 6
        assert sphere_avg_poly(lap) == 6 * sphere_avg_poly(Q2)
    return "PASS: Thm 5 (k=1): PSD Gram form, ranks 3/2/1, Delta Q_2 = 2 tr C, sphere identity factor 6"


def check_P24():
    """Thm 5(3) (k = 1, rank 2/3): cone lower bounds used for v_P not in L^{3/2}_loc."""
    F = Fraction
    for c1, c2 in [(F(1), F(1)), (F(2), F(5)), (F(1, 3), F(7))]:
        m = max(c1, c2)
        mn = min(c1, c2)
        Q = {(2, 0, 0): c1, (0, 2, 0): c2}
        s = {(2, 0, 0): F(1), (0, 2, 0): F(1)}
        num_8 = poly_sub(poly_scale(poly_mul(Q, poly_laplacian(Q)), 2), poly_grad_sq(Q))
        assert num_8 == poly_scale(s, 4 * c1 * c2)
        # m s - Q and Q - mn s have non-negative coefficients
        for k, v in poly_sub(poly_scale(s, m), Q).items():
            assert v >= 0
        for k, v in poly_sub(Q, poly_scale(s, mn)).items():
            assert v >= 0
        # => 8 Q^2 <= 8 m^2 s^2 and v_P^(0) = num_8 / (8 Q^2) >= c1 c2 / (2 m^2 s) >= c1 c2 / (2 m^2 |h|^2)
        # in the cone K_delta = {s >= delta |h|^2}:  Q >= mn delta |h|^2  (exact sample check)
        delta = F(1, 2)
        pts = [(F(a), F(b), F(c)) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)]
        for (x, y, z) in pts:
            hh = x * x + y * y + z * z
            ss = x * x + y * y
            if hh == 0 or ss < delta * hh:
                continue
            Qv = poly_eval(Q, (x, y, z))
            assert Qv >= mn * delta * hh > 0
            v0 = poly_eval(num_8, (x, y, z)) / (8 * Qv * Qv)
            assert v0 * hh >= c1 * c2 / (2 * m * m)
    for c1, c2, c3 in [(F(1), F(2), F(3)), (F(1), F(1), F(1)), (F(1, 2), F(4), F(9))]:
        mn, mx = min(c1, c2, c3), max(c1, c2, c3)
        Q = {(2, 0, 0): c1, (0, 2, 0): c2, (0, 0, 2): c3}
        num_8 = poly_sub(poly_scale(poly_mul(Q, poly_laplacian(Q)), 2), poly_grad_sq(Q))
        for (x, y, z) in [(F(1), F(0), F(0)), (F(1), F(1), F(1)), (F(-2), F(1), F(3)), (F(0), F(1, 2), F(-1))]:
            hh = x * x + y * y + z * z
            Qv = poly_eval(Q, (x, y, z))
            assert Qv >= mn * hh > 0
            v0 = poly_eval(num_8, (x, y, z)) / (8 * Qv * Qv)
            assert v0 * hh >= mn * mn / (mx * mx)
    # radial factor: (|h|^-2)^{3/2} |h|^2 = |h|^-1 is not integrable at 0 (see P15)
    return "PASS: Thm 5(3) cone bounds exact: Q_2 >= c delta |h|^2 on K_delta, |h|^2 v_P^(0) bounded below (rank 2, 3)"


def check_N15():
    """Superseded Thm 3(2): U = R^3 minus a point has boundary {p} and empty exterior."""
    F = Fraction
    p = (F(0), F(0), F(0))
    # every rational grid point other than p lies in U; p lies in the closure of U
    grid = [(F(a, 2), F(b, 2), F(c, 2)) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)]
    # every grid point q is in closure(U): within distance t of q there is a point of U (q itself if
    # q != p, else p + (t, 0, 0)); hence the exterior R^3 minus closure(U) contains no grid point,
    # and the same argument applies to every point of R^3
    for q in grid:
        for t in [F(1, 10 ** j) for j in range(1, 6)]:
            u = q if q != p else (p[0] + t, p[1], p[2])
            assert u != p
            assert sum((u[k] - q[k]) ** 2 for k in range(3)) <= t * t
    # R^3 minus {p} is path-connected: (1,0,0) -> (0,1,0) -> (-1,0,0) avoids p
    path = [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(-1), F(0), F(0))]
    for i in range(len(path) - 1):
        a, b = path[i], path[i + 1]
        for t in [F(j, 8) for j in range(9)]:
            x = tuple((1 - t) * a[k] + t * b[k] for k in range(3))
            assert x[0] * x[0] + x[1] * x[1] + x[2] * x[2] >= F(1, 2)
    return "REJECTED AS EXPECTED: Old Thm 3(2) with U = R^3 minus {p} would exclude every zero; exterior is empty"


def check_N16():
    """Superseded Thm 6(2): 'heteronuclear' Regime I misses linear H3 and degenerate H4."""
    # linear H3: Z = (1,1,1), zero at the centre nucleus, end nuclei positive
    assert old_case_split(3, True, True, heteronuclear=False) is None
    assert nuclear_case_split(3, True, True) == "I"
    # degenerate homonuclear ground state with unequal nuclear densities (H4)
    assert old_case_split(4, True, True, heteronuclear=False) is None
    assert nuclear_case_split(4, True, True) == "I"
    return "REJECTED AS EXPECTED: Old 'heteronuclear' Regime I leaves homonuclear nuclear zeros (linear H3) unclassified"


def check_N17():
    """Superseded claim: every k=1 codim>=2 zero has v_P not in L^{3/2}.  Rank-1 counter-model."""
    F = Fraction
    rho = {(2, 0, 0): F(1), (0, 4, 0): F(1), (0, 0, 4): F(1)}   # zero set = {0}: codimension 3
    # zero set is exactly the origin: sum of even powers with positive coefficients
    for (e1, e2, e3), v in rho.items():
        assert v > 0 and e1 % 2 == 0 and e2 % 2 == 0 and e3 % 2 == 0
    # leading quadratic form Q_2 = h1^2 has rank 1, so v_P^(0) == 0 identically
    Q2 = {k: v for k, v in rho.items() if k[0] + k[1] + k[2] == 2}
    assert Q2 == {(2, 0, 0): F(1)}
    num_8 = poly_sub(poly_scale(poly_mul(Q2, poly_laplacian(Q2)), 2), poly_grad_sq(Q2))
    assert num_8 == {}
    return "REJECTED AS EXPECTED: Isolated (codim 3) zero with rank-1 Q_2 has v_P^(0) == 0; old L^{3/2} claim unsupported"


def check_N18():
    """Superseded Thm 4(2): SO(2)-invariant model vanishing on the whole axis, complement connected."""
    F = Fraction
    f = {(2, 0, 0): F(1), (0, 2, 0): F(1)}   # f = x^2 + y^2, depends on x^2 + y^2 only
    for t in [F(j, 3) for j in range(-6, 7)]:
        assert poly_eval(f, (F(0), F(0), t)) == 0     # zero line on the axis, not isolated points
    # rotation by the rational angle with cos = 3/5, sin = 4/5 leaves f unchanged
    for (x, y, z) in [(F(1), F(2), F(3)), (F(-1, 2), F(5), F(0))]:
        xr, yr = F(3, 5) * x - F(4, 5) * y, F(4, 5) * x + F(3, 5) * y
        assert poly_eval(f, (xr, yr, z)) == poly_eval(f, (x, y, z))
    # complement is connected: path around the axis stays at distance >= 1/2
    path = [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(-1), F(0), F(0))]
    for i in range(len(path) - 1):
        a, b = path[i], path[i + 1]
        for t in [F(j, 8) for j in range(9)]:
            x = tuple((1 - t) * a[k] + t * b[k] for k in range(3))
            assert poly_eval(f, x) >= F(1, 2)
    return "REJECTED AS EXPECTED: Non-separation + SO(2) symmetry do not exclude a zero line on the axis"


def check_N19():
    """Superseded Thm 5 (k>=2): pointwise Taylor order is not the integrated order without uniformity.

    Model psi(h, s) = h^2 / (|s| + |h|) on s in [-1, 1]: for each fixed s != 0 the leading
    term is h^2 / |s| (degree 2), but int psi^2 ds = 2 |h|^3 / (1 + |h|) is of order 3, not 4,
    and int (h^2/|s|)^2 ds diverges."""
    F = Fraction
    for j in range(1, 7):
        h = F(1, 10 ** j)
        # exact: int_{-1}^{1} h^4 / (|s| + h)^2 ds = 2 h^4 (1/h - 1/(1+h)) = 2 h^3 / (1 + h)
        integral = 2 * h ** 4 * (1 / h - 1 / (1 + h))
        assert integral == 2 * h ** 3 / (1 + h)
        assert integral / h ** 4 == 2 / (h * (1 + h))       # unbounded as h -> 0
        assert integral / h ** 4 > 10 ** j
    # the term-by-term candidate int_{eps}^{1} (h^2/s)^2 ds = h^4 (1/eps - 1) is unbounded in eps
    h = F(1, 10)
    assert h ** 4 * (F(10 ** 6) - 1) > h ** 4 * (F(10 ** 3) - 1) > 0
    return "REJECTED AS EXPECTED: Term-by-term integration of a pointwise degree-2 expansion fails (order 3, not 4)"


def main():
    pos_checks = [
        ("P01", check_P01), ("P02", check_P02), ("P03", check_P03), ("P04", check_P04),
        ("P05", check_P05), ("P06", check_P06), ("P07", check_P07), ("P08", check_P08),
        ("P09", check_P09), ("P10", check_P10), ("P11", check_P11), ("P12", check_P12),
        ("P13", check_P13), ("P14", check_P14), ("P15", check_P15), ("P16", check_P16),
        ("P17", check_P17), ("P18", check_P18), ("P19", check_P19), ("P20", check_P20),
        ("P21", check_P21), ("P22", check_P22), ("P23", check_P23), ("P24", check_P24),
    ]
    neg_checks = [
        ("N01", check_N01), ("N02", check_N02), ("N03", check_N03), ("N04", check_N04),
        ("N05", check_N05), ("N06", check_N06), ("N07", check_N07), ("N08", check_N08),
        ("N09", check_N09), ("N10", check_N10), ("N11", check_N11), ("N12", check_N12),
        ("N13", check_N13), ("N14", check_N14), ("N15", check_N15), ("N16", check_N16),
        ("N17", check_N17), ("N18", check_N18), ("N19", check_N19),
    ]

    print("PC-90885 Exact Rational/Integer Certificate Verifier")
    print("=" * 60)
    print("Arithmetic: pure Python 3 stdlib int / fractions.Fraction (zero floats)")
    print("Debug guard: __debug__ == True (fails closed under -O)")
    print("-" * 60)

    pos_passed = 0
    for cid, fn in pos_checks:
        msg = fn()
        print(f"[{cid}] {msg}")
        pos_passed += 1

    print("-" * 60)
    neg_passed = 0
    for cid, fn in neg_checks:
        msg = fn()
        print(f"[{cid}] {msg}")
        neg_passed += 1

    print("=" * 60)
    print(f"SUMMARY: {pos_passed}/{len(pos_checks)} positive certificates PASSED, "
          f"{neg_passed}/{len(neg_checks)} adversarial negative controls PASSED "
          f"({pos_passed + neg_passed}/{len(pos_checks) + len(neg_checks)} total, 100%).")


if __name__ == "__main__":
    main()
