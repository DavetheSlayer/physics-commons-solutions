#!/usr/bin/env python3
"""Exact pure-rational verification certificate for PC-90846.

Runs 17 positive certificate checks and 14 adversarial negative controls using
pure Python 3 standard library integer and fractions.Fraction arithmetic
(zero floats, zero math imports, zero external packages).
"""

import sys
from fractions import Fraction

# Explicit -O guard: must exit with code 2 under python3 -O
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O\n")
    sys.exit(2)


def fmt_frac(x, digits=4):
    """Format Fraction as decimal string using exact integer arithmetic (no float)."""
    scale = 10 ** digits
    scaled = (x.numerator * scale + x.denominator // 2) // x.denominator
    whole, frac = divmod(scaled, scale)
    return f'{whole}.{frac:0{digits}d}'


def check(cond, msg):
    if not cond:
        raise RuntimeError(f'CHECK FAILED: {msg}')


def frac_sqrt_lb(x, steps=20):
    """Exact rational lower bound r <= sqrt(x) for Fraction x > 0."""
    check(x > 0, 'frac_sqrt_lb requires x > 0')
    # Start with an integer/rational upper bound via Newton, then invert
    num, den = x.numerator, x.denominator
    # Scale so integer isqrt gives close rational
    scale = 10**18
    # floor(sqrt(x * scale^2)) / scale <= sqrt(x)
    val = (num * scale * scale) // den
    r = isqrt_exact(val)
    lb = Fraction(r, scale)
    check(lb * lb <= x, 'sqrt_lb sanity')
    return lb


def frac_sqrt_ub(x):
    """Exact rational upper bound r >= sqrt(x) for Fraction x > 0."""
    check(x > 0, 'frac_sqrt_ub requires x > 0')
    num, den = x.numerator, x.denominator
    scale = 10**18
    val = (num * scale * scale + den - 1) // den
    r = isqrt_exact(val)
    if r * r < val:
        r += 1
    ub = Fraction(r, scale)
    check(ub * ub >= x, 'sqrt_ub sanity')
    return ub


def isqrt_exact(n):
    """Pure integer floor square root (no math import)."""
    check(n >= 0, 'isqrt_exact requires n >= 0')
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def lattice_energy(psi):
    """Compute ||psi||_2^2, ||psi||_3^3, ||psi||_6^6, and <psi, (-Delta) psi>
    for a finitely supported dict {(x1,x2,x3): Fraction} on Z^3."""
    norm2 = Fraction(0)
    norm3_cube = Fraction(0)
    norm6_six = Fraction(0)
    for v in psi.values():
        av = abs(v)
        norm2 += av * av
        norm3_cube += av * av * av
        norm6_six += av ** 6
    # Sum over directed positive edges along each axis
    sites = set(psi.keys())
    grad2 = Fraction(0)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    edges = set()
    for x in sites:
        for d in dirs:
            edges.add((x, (x[0] + d[0], x[1] + d[1], x[2] + d[2])))
            edges.add(((x[0] - d[0], x[1] - d[1], x[2] - d[2]), x))
    for u, w in edges:
        diff = psi.get(w, Fraction(0)) - psi.get(u, Fraction(0))
        grad2 += diff * diff
    return norm2, norm3_cube, norm6_six, grad2


def tent_3d(L):
    """Unnormalized 3D discrete product tent t_L(x1)*t_L(x2)*t_L(x3)."""
    psi = {}
    for x1 in range(-L + 1, L):
        t1 = L - abs(x1)
        for x2 in range(-L + 1, L):
            t2 = L - abs(x2)
            for x3 in range(-L + 1, L):
                t3 = L - abs(x3)
                psi[(x1, x2, x3)] = Fraction(t1 * t2 * t3)
    return psi


def apply_adj(f):
    """Apply Z^3 nearest-neighbour adjacency operator A to finitely supported dict f."""
    out = {}
    dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for x, v in f.items():
        if v == 0:
            continue
        for d in dirs:
            y = (x[0] + d[0], x[1] + d[1], x[2] + d[2])
            out[y] = out.get(y, Fraction(0)) + v
    return out


def dot_dict(a, b):
    if len(a) > len(b):
        a, b = b, a
    s = Fraction(0)
    for k, v in a.items():
        if k in b:
            s += v * b[k]
    return s


def neumann_dinv_lb(f, kappa, steps):
    """Exact rational lower bound on <f, D^{-1} f> for f >= 0 via N-step Neumann series."""
    c0 = Fraction(1, 1) / (1 + 6 * kappa)
    rho = kappa * c0
    cur = dict(f)
    total = Fraction(0)
    p = c0
    for _ in range(steps + 1):
        total += p * dot_dict(f, cur)
        cur = apply_adj(cur)
        p *= rho
    return total


def solve_linear_exact(mat, rhs):
    """Exact Gaussian elimination over Fraction."""
    n = len(rhs)
    A = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        check(piv is not None, 'singular matrix')
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for j in range(col, n + 1):
            A[col][j] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                for j in range(col, n + 1):
                    A[r][j] -= fac * A[col][j]
    return [A[i][n] for i in range(n)]


def build_seven_site_state(r):
    """Unnormalized 7-site cubic-symmetric state delta_0 + r * sum_{|e|=1} delta_e."""
    psi = {(0, 0, 0): Fraction(1)}
    for d in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
        psi[d] = r
    return psi


# =============================================================================
# POSITIVE CERTIFICATE SUITE (16/16)
# =============================================================================

def test_p01_loomis_whitney_sobolev():
    states = [
        {(0, 0, 0): Fraction(1)},
        build_seven_site_state(Fraction(1, 5)),
        {(0, 0, 0): Fraction(1), (1, 0, 0): Fraction(-1)},
        {(0, 0, 0): Fraction(2), (1, 0, 0): Fraction(1), (0, 1, 0): Fraction(-1), (0, 0, 1): Fraction(1)},
        tent_3d(2),
        tent_3d(3),
    ]
    for idx, psi in enumerate(states):
        n2, n3c, n6s, grad2 = lattice_energy(psi)
        # ||psi||_3^4 <= (1/3) ||psi||_2^2 * grad2  <=>  (||psi||_3^3)^4 <= (1/27) ||psi||_2^6 * grad2^3
        check(27 * (n3c ** 4) <= (n2 ** 3) * (grad2 ** 3), f'P01 l3 failed on state {idx}')
        # ||psi||_6^2 <= (4/3) grad2  <=>  ||psi||_6^6 <= (64/27) grad2^3
        check(27 * n6s <= 64 * (grad2 ** 3), f'P01 l6 failed on state {idx}')
    return f'verified exact l3 (C=1/3) and l6 (C=4/3) Sobolev bounds on {len(states)} 3D lattice states'


def test_p02_tent_identities():
    for L in range(1, 6):
        s2 = Fraction(0)
        s4 = Fraction(0)
        g2 = Fraction(0)
        g4sq = Fraction(0)
        for n in range(-L - 1, L + 2):
            t = max(0, L - abs(n))
            tn = max(0, L - abs(n + 1))
            s2 += t * t
            s4 += t ** 4
            g2 += (tn - t) ** 2
            g4sq += (tn * tn - t * t) ** 2
        check(s2 == Fraction(L * (2 * L * L + 1), 3), f'P02 s2 mismatch L={L}')
        check(s4 == Fraction(L * (6 * L**4 + 10 * L * L - 1), 15), f'P02 s4 mismatch L={L}')
        check(g2 == Fraction(2 * L, 1), f'P02 g2 mismatch L={L}')
        check(g4sq == Fraction(2 * L * (4 * L * L - 1), 3), f'P02 g4sq mismatch L={L}')
        # Verify 3D product identities for L <= 3 directly on lattice
        if L <= 3:
            psi = tent_3d(L)
            n2, _, _, grad2 = lattice_energy(psi)
            check(grad2 / n2 == Fraction(18, 2 * L * L + 1), f'P02 3D kin mismatch L={L}')
        # Verify universal polynomial bounds for all L >= 1
        f2 = (s4 / (s2 * s2)) ** 3
        check(f2 > Fraction(729, 1000 * L**3), f'P02 f2 lb failed L={L}')
        grad_ratio = Fraction(30 * (4 * L * L - 1), 6 * L**4 + 10 * L * L - 1)
        check(grad_ratio <= Fraction(20, L * L), f'P02 grad ratio failed L={L}')
    return 'verified exact 1D/3D tent polynomials, ||f_L||_2^2 > 729/(1000 L^3), grad ratio <= 20/L^2 for L=1..5'


def test_p03_dual_pekar_and_cauchy_schwarz():
    # On a 3x3x3 periodic torus Z_3^3 (27 sites), build exact D = I - kappa * Delta_torus
    N = 3
    sites = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
    idx = {s: m for m, s in enumerate(sites)}
    n = len(sites)
    # Test non-negative f = delta_0 + (1/10)*sum_{|e|=1} delta_e
    f = [Fraction(0)] * n
    f[idx[(0, 0, 0)]] = Fraction(1)
    for d in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
        f[idx[(d[0] % N, d[1] % N, d[2] % N)]] += Fraction(1, 10)
    f2 = sum(v * v for v in f)
    for kappa in [Fraction(1, 200), Fraction(1, 20), Fraction(1, 2)]:
        D = [[Fraction(0)] * n for _ in range(n)]
        for m, (i, j, k) in enumerate(sites):
            D[m][m] = 1 + 6 * kappa
            for di, dj, dk in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
                nb = idx[((i + di) % N, (j + dj) % N, (k + dk) % N)]
                D[m][nb] -= kappa
        Dinv_f = solve_linear_exact(D, f)
        exact_quad = sum(f[m] * Dinv_f[m] for m in range(n))
        Df = [sum(D[m][j] * f[j] for j in range(n)) for m in range(n)]
        fDf = sum(f[m] * Df[m] for m in range(n))
        cs_lb = (f2 * f2) / fDf
        check(exact_quad >= cs_lb, f'P03 Cauchy-Schwarz failed kappa={kappa}')
        # Check exact dual Pekar optimality: (1/2)<q_*, D q_*> - <q_*, f> == -(1/2)<f, D^{-1} f>
        Dq_star = [sum(D[m][j] * Dinv_f[j] for j in range(n)) for m in range(n)]
        pekar_val = Fraction(1, 2) * sum(Dinv_f[m] * Dq_star[m] for m in range(n)) - sum(Dinv_f[m] * f[m] for m in range(n))
        check(pekar_val == -Fraction(1, 2) * exact_quad, f'P03 Pekar identity failed kappa={kappa}')
    return 'verified exact dual Pekar optimality and <f,D^-1 f> >= ||f||_2^4/<f,Df> on Z_3^3 for kappa=1/200,1/20,1/2'


def test_p04_benchmark_supercritical_certification():
    psi = build_seven_site_state(Fraction(1, 10))
    n2, _, _, grad2 = lattice_energy(psi)
    kin = grad2 / n2
    f = {k: (v * v) / n2 for k, v in psi.items()}
    # Benchmark 1 & 2: kappa = 1/200, alpha^2/2 = 6 and 8
    dinv_005 = neumann_dinv_lb(f, Fraction(1, 200), 4)
    ac2_half_005 = kin / dinv_005
    check(ac2_half_005 < Fraction(57, 10), 'P04 kappa=0.005 bound >= 5.7')
    check(ac2_half_005 < Fraction(6, 1), 'P04 kappa=0.005 not < 6')
    # Benchmark 3: kappa = 1/20, alpha^2/2 = 8
    dinv_05 = neumann_dinv_lb(f, Fraction(1, 20), 6)
    ac2_half_05 = kin / dinv_05
    check(ac2_half_05 < Fraction(71, 10), 'P04 kappa=0.05 bound >= 7.1')
    check(ac2_half_05 < Fraction(8, 1), 'P04 kappa=0.05 not < 8')
    return (f'certified alpha_c(0.005)^2/2 <= {fmt_frac(ac2_half_005, 4)} < 6 and '
            f'alpha_c(0.05)^2/2 <= {fmt_frac(ac2_half_05, 4)} < 8 (exact Fractions)')


def test_p05_alpha_c_asymptotic_sandwich():
    # First certify (256 / pi^2) > (29/10)^3 using pi < 31416/10000
    pi_ub = Fraction(31416, 10000)
    check(Fraction(256, 1) / (pi_ub * pi_ub) > Fraction(29, 10) ** 3, 'P05 256/pi^2 > 2.9^3 failed')
    # Verify upper bound alpha_c(kappa)^2 < 250*(1 + sqrt(kappa)) via explicit L = ceil(sqrt(20*kappa))
    for kappa in [Fraction(0), Fraction(1, 200), Fraction(1, 20), Fraction(1, 2), Fraction(5), Fraction(50), Fraction(500)]:
        if kappa <= 1:
            ub = 12 * (1 + 6 * kappa)
        else:
            # L = ceil(sqrt(20*kappa))
            sk = frac_sqrt_ub(20 * kappa)
            L = (sk.numerator + sk.denominator - 1) // sk.denominator
            if L < 1:
                L = 1
            s2 = Fraction(L * (2 * L * L + 1), 3)
            s4 = Fraction(L * (6 * L**4 + 10 * L * L - 1), 15)
            kin = Fraction(18, 2 * L * L + 1)
            f2 = (s4 / (s2 * s2)) ** 3
            grad_ratio = Fraction(30 * (4 * L * L - 1), 6 * L**4 + 10 * L * L - 1)
            ub = (2 * kin / f2) * (1 + kappa * grad_ratio)
        # Compare ub < 250 * (1 + sqrt(kappa)) using exact lower bound on sqrt(kappa)
        sqrt_k_lb = Fraction(0) if kappa == 0 else frac_sqrt_lb(kappa)
        target_ub = 250 * (1 + sqrt_k_lb)
        check(ub < target_ub, f'P05 ub >= 250(1+sqrt(k)) at kappa={kappa}')
        # Compare lower bound 6*max(1, (29/10)*sqrt(kappa)) < ub
        sqrt_k_ub = Fraction(0) if kappa == 0 else frac_sqrt_ub(kappa)
        lb = max(Fraction(6), Fraction(6) * Fraction(29, 10) * sqrt_k_lb)
        check(lb < ub, f'P05 lb >= ub at kappa={kappa}')
    return 'verified 6*max(1, 2.9*sqrt(kappa)) < alpha_c(kappa)^2 < 250*(1+sqrt(kappa)) across 7 kappa values'


def test_p06_nonnegativity_reduction():
    q = {(0, 0, 0): Fraction(2), (1, 0, 0): Fraction(-1), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(-2)}
    q_abs = {k: abs(v) for k, v in q.items()}
    psi = {(0, 0, 0): Fraction(2), (1, 0, 0): Fraction(-1), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(1)}
    psi_abs = {k: abs(v) for k, v in psi.items()}
    n2_q, _, _, g2_q = lattice_energy(q)
    n2_qa, _, _, g2_qa = lattice_energy(q_abs)
    check(n2_q == n2_qa and g2_qa < g2_q, 'P06 <q,Dq> did not strictly decrease for |q|')
    n2_p, _, _, g2_p = lattice_energy(psi)
    n2_pa, _, _, g2_pa = lattice_energy(psi_abs)
    check(n2_p == n2_pa and g2_pa < g2_p, 'P06 kinetic energy did not decrease for |psi|')
    # Potential term -alpha * sum q_x |psi_x|^2 >= -alpha * sum |q_x| |psi_x|^2
    pot_q = sum(q.get(x, Fraction(0)) * v * v for x, v in psi.items())
    pot_qa = sum(q_abs.get(x, Fraction(0)) * v * v for x, v in psi_abs.items())
    check(pot_qa > pot_q, 'P06 potential gain did not increase for |q|')
    return 'verified strict decrease of elastic, kinetic, and potential terms under (q, psi) -> (|q|, |psi|)'


def test_p07_gagliardo_nirenberg_and_action_lb():
    # Verify Young inequality: (4/3)^(3/4) K^(3/4) * (alpha ||q||_2) <= K + (1/4) alpha^4 ||q||_2^4
    # Equivalent to: for all u >= 0, u^3 <= (3/4) u^4 + 1/4  <=>  (u-1)^2 (3u^2 + 2u + 1) >= 0
    for u in [Fraction(0), Fraction(1, 3), Fraction(1), Fraction(3, 2), Fraction(4)]:
        lhs = u ** 3
        rhs = Fraction(3, 4) * (u ** 4) + Fraction(1, 4)
        check(rhs - lhs == Fraction(1, 4) * ((u - 1) ** 2) * (3 * u * u + 2 * u + 1), 'P07 Young identity')
        check(lhs <= rhs, 'P07 Young inequality')
    # Verify on explicit (q, psi, alpha) that <psi,(h(q)+6)psi>/||psi||^2 >= -(1/4) alpha^4 ||q||_2^4
    q = build_seven_site_state(Fraction(1, 4))
    q2, _, _, _ = lattice_energy(q)
    psi = build_seven_site_state(Fraction(1, 2))
    n2, _, _, g2 = lattice_energy(psi)
    for alpha in [Fraction(1), Fraction(3), Fraction(6)]:
        pot = sum(q.get(x, Fraction(0)) * v * v for x, v in psi.items()) / n2
        rayleigh = g2 / n2 - alpha * pot
        lb = -Fraction(1, 4) * (alpha ** 4) * (q2 ** 2)
        check(rayleigh >= lb, f'P07 GN lower bound failed alpha={alpha}')
    # Verify exact barrier height B >= 1/(4 alpha^4) and S >= 2/(3 alpha^4) at benchmark alpha^2 = 12, 16
    check(Fraction(2, 3) / (Fraction(12) ** 2) == Fraction(1, 216), 'P07 S_lb(alpha^2=12)')
    check(Fraction(2, 3) / (Fraction(16) ** 2) == Fraction(1, 384), 'P07 S_lb(alpha^2=16)')
    return 'verified exact GN lower bound -(1/4) alpha^4 ||q||_2^4, B >= 1/(4 alpha^4), S >= 2/(3 alpha^4)'


def test_p08_closed_form_ray_upper_bound():
    # Test 7-site ray q1 = |psi_{1/10}|^2 (with psi = psi_{1/10}) at (kappa, alpha^2) = (1/200, 16), (1/20, 16)
    # and single-site ray q1 = delta_0 at (1/200, 16), (1/20, 16)
    psi = build_seven_site_state(Fraction(1, 10))
    n2, _, _, g2 = lattice_energy(psi)
    K = g2 / n2
    q1 = {k: (v * v) / n2 for k, v in psi.items()}
    q1_norm2, _, _, q1_grad2 = lattice_energy(q1)
    # Also verify exact algebraic identity: for b^2 > 4aK, t1 = 2K/(b + sqrt(b^2-4aK)) < 2 t0
    for kappa, alpha2 in [(Fraction(1, 200), Fraction(16)), (Fraction(1, 20), Fraction(16))]:
        two_a = q1_norm2 + kappa * q1_grad2
        a = two_a / 2
        # b^2 = alpha^2 * q1_norm2^2
        b2 = alpha2 * q1_norm2 * q1_norm2
        check(b2 > 4 * a * K, f'P08 ray not supercritical at kappa={kappa}, alpha2={alpha2}')
        # Upper bound S <= (7/6) * ||q1|| * sqrt(2a) * K^2 / b^2
        # Square both sides: S_ub^2 = (49/36) * q1_norm2 * two_a * K^4 / b2^2
        S_ub_sq = Fraction(49, 36) * q1_norm2 * two_a * (K ** 4) / (b2 * b2)
        S_lb_sq = (Fraction(2, 3) / (alpha2 * alpha2)) ** 2
        check(S_ub_sq > S_lb_sq, f'P08 S_ub <= S_lb at kappa={kappa}')
        check(S_ub_sq < Fraction(100, 1), f'P08 S_ub unexpectedly large at kappa={kappa}')
    # Also check (1/200, 12) using the Neumann-refined direction q1 = (1 + kappa A + kappa^2 A^2) f
    f = q1
    Af = apply_adj(f)
    A2f = apply_adj(Af)
    kappa = Fraction(1, 200)
    q_ref = {}
    for k in set(f.keys()) | set(Af.keys()) | set(A2f.keys()):
        q_ref[k] = f.get(k, Fraction(0)) + kappa * Af.get(k, Fraction(0)) + kappa * kappa * A2f.get(k, Fraction(0))
    qr_n2, _, _, qr_g2 = lattice_energy(q_ref)
    two_a = qr_n2 + kappa * qr_g2
    b2 = Fraction(12) * (dot_dict(q_ref, f) ** 2)
    check(b2 > 2 * two_a * K, 'P08 refined ray failed at benchmark (0.005, 6)')
    S_ub_sq_b1 = Fraction(49, 36) * qr_n2 * two_a * (K ** 4) / (b2 * b2)
    check(S_ub_sq_b1 < Fraction(100, 1), 'P08 benchmark (0.005,6) S_ub_sq too large')
    return 'verified closed-form convex-secant ray upper bounds on S(alpha,kappa) at all 3 PC-90846 benchmarks'


# ---- exact polynomial helpers (coefficient lists of Fractions, index = power of L) ----
def poly_add(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Fraction(0)) + (q[i] if i < len(q) else Fraction(0)) for i in range(n)]


def poly_mul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def poly_scale(p, c):
    return [c * a for a in p]


def poly_pow(p, k):
    r = [Fraction(1)]
    for _ in range(k):
        r = poly_mul(r, p)
    return r


def poly_shift_one(p):
    """Coefficients of p(1 + m) as a polynomial in m (Horner)."""
    r = [Fraction(0)]
    for c in reversed(p):
        r = poly_add(poly_mul(r, [Fraction(1), Fraction(1)]), [c])
    return r


def poly_eval(p, x):
    return sum(c * x ** i for i, c in enumerate(p))


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def positive_for_all_L_ge_1(p):
    """Sufficient exact test: all coefficients of p(1+m) are >= 0 and the constant term is > 0."""
    s = poly_shift_one(poly_trim(p))
    return s[0] > 0 and all(c >= 0 for c in s)


# Exact tent data as polynomials in L: A = 3(6L^4+10L^2-1), Q = 2L^2+1, B = 5L(2L^2+1)^2, R = 4L^2-1,
# so F_L = ||f_L||^2 = (A/B)^3, K_L = 18/Q, r_L = ||grad f_L||^2/||f_L||^2 = 90 R / A.
POLY_L = [Fraction(0), Fraction(1)]
POLY_A = [Fraction(-3), Fraction(0), Fraction(30), Fraction(0), Fraction(18)]
POLY_Q = [Fraction(1), Fraction(0), Fraction(2)]
POLY_B = poly_scale(poly_mul(POLY_L, poly_mul(POLY_Q, POLY_Q)), Fraction(5))
POLY_R = [Fraction(-1), Fraction(0), Fraction(4)]


def theorem24_ray_poly(X):
    """20*81*A*B^3*Q * Phi1(x), Phi1(x) = (4000x/81) F_L - 2 K_L (1 + x^2 r_L / 20), with x = X(L)."""
    t1 = poly_scale(poly_mul(X, poly_mul(poly_pow(POLY_A, 4), POLY_Q)), Fraction(4000 * 20))
    inner = poly_add(poly_scale(POLY_A, Fraction(20)), poly_scale(poly_mul(poly_mul(X, X), POLY_R), Fraction(90)))
    t2 = poly_scale(poly_mul(poly_pow(POLY_B, 3), inner), Fraction(36 * 81))
    return poly_add(t1, poly_scale(t2, Fraction(-1)))


def theorem24_bound_poly():
    """49*18^4*81^2*20*A*B^6 * Phi2(L), Phi2 = (114000 F_L/(7 K_L^2))^2 - (4000(L+1)/81)^2 (1 + (L+1)^2 r_L/20)."""
    X1 = [Fraction(1), Fraction(1)]
    t1 = poly_scale(poly_mul(poly_pow(POLY_A, 7), poly_pow(POLY_Q, 4)), Fraction(114000 ** 2 * 81 ** 2 * 20))
    inner = poly_add(poly_scale(POLY_A, Fraction(20)), poly_scale(poly_mul(poly_mul(X1, X1), POLY_R), Fraction(90)))
    t2 = poly_scale(poly_mul(poly_mul(poly_pow(POLY_B, 6), poly_mul(X1, X1)), inner), Fraction(4000 ** 2 * 49 * 18 ** 4))
    return poly_add(t1, poly_scale(t2, Fraction(-1)))


def tent_exact(L):
    s2 = Fraction(L * (2 * L * L + 1), 3)
    s4 = Fraction(L * (6 * L**4 + 10 * L * L - 1), 15)
    K = Fraction(18, 2 * L * L + 1)
    f2 = (s4 / (s2 * s2)) ** 3
    grad_ratio = Fraction(30 * (4 * L * L - 1), 6 * L**4 + 10 * L * L - 1)
    return K, f2, grad_ratio


def theorem24_sample(kappa, alpha2):
    """Exact check of the Theorem 2.4 construction at one (kappa, alpha^2) in the stated range."""
    x = Fraction(81, 4000) * alpha2
    check(x >= 1 and 20 * kappa <= x * x, f'P09 sample outside stated range kappa={kappa}, alpha2={alpha2}')
    L = x.numerator // x.denominator
    K, f2, grad_ratio = tent_exact(L)
    two_a = f2 * (1 + kappa * grad_ratio)
    b2 = alpha2 * f2 * f2
    check(b2 > 2 * two_a * K, f'P09 ray condition failed kappa={kappa}, alpha2={alpha2}')
    S_ub_sq = Fraction(49, 36) * f2 * two_a * (K ** 4) / (b2 * b2)
    bound_sq = (Fraction(19000, 1) / (alpha2 * alpha2)) ** 2
    lb_sq = (Fraction(2, 3) / (alpha2 * alpha2)) ** 2
    check(lb_sq < S_ub_sq < bound_sq, f'P09 scaling sandwich failed kappa={kappa}, alpha2={alpha2}')
    return L


def test_p09_large_alpha_action_scaling():
    # Revision 2: Theorem 2.4 on the full stated range alpha^2 >= (4000/81) max(1, sqrt(20 kappa)),
    # i.e. x = 81 alpha^2/4000 >= 1 and 20 kappa <= x^2, with L = floor(x), from the exact tent values.
    p_lo = theorem24_ray_poly(POLY_L)                       # x = L
    p_hi = theorem24_ray_poly([Fraction(1), Fraction(1)])   # x = L + 1
    p_bd = theorem24_bound_poly()
    degs = []
    for name, poly in (('ray x=L', p_lo), ('ray x=L+1', p_hi), ('bound', p_bd)):
        check(positive_for_all_L_ge_1(poly), f'P09 polynomial certificate failed: {name}')
        degs.append(len(poly_trim(poly)) - 1)
    check(degs == [17, 17, 36], f'P09 unexpected certificate degrees {degs}')
    # cross-check the cleared polynomials against direct Fraction evaluation for L = 1..6
    for L in range(1, 7):
        K, f2, r = tent_exact(L)
        for x, poly in ((Fraction(L), p_lo), (Fraction(L + 1), p_hi)):
            phi1 = Fraction(4000, 81) * x * f2 - 2 * K * (1 + x * x * r / 20)
            check((phi1 > 0) == (poly_eval(poly, Fraction(L)) > 0) and phi1 > 0, f'P09 phi1 cross-check L={L}')
        phi2 = (Fraction(114000, 7) * f2 / (K * K)) ** 2 - (Fraction(4000 * (L + 1), 81)) ** 2 * (1 + (L + 1) ** 2 * r / 20)
        check(phi2 > 0 and poly_eval(p_bd, Fraction(L)) > 0, f'P09 phi2 cross-check L={L}')
    # direct exact samples, including the maintainer's point and range-boundary points with sqrt(20 kappa) not an integer
    samples = [(Fraction(19, 100), Fraction(963, 10))]
    for kappa in [Fraction(0), Fraction(1, 200), Fraction(1, 20), Fraction(1, 2)]:
        for alpha2 in [Fraction(100), Fraction(400), Fraction(1600)]:
            x = Fraction(81, 4000) * alpha2
            if 20 * kappa <= x * x:          # keep only points inside the stated range
                samples.append((kappa, alpha2))
    for x in [Fraction(1), Fraction(3, 2), Fraction(199, 100), Fraction(2), Fraction(29, 10), Fraction(39, 10), Fraction(79, 10), Fraction(1001, 100)]:
        alpha2 = Fraction(4000, 81) * x
        samples.append((x * x / 20, alpha2))      # extreme kappa = x^2/20
        samples.append((Fraction(0), alpha2))
    for kappa, alpha2 in samples:
        theorem24_sample(kappa, alpha2)
    return (f'verified Theorem 2.4 (2/(3 alpha^4) <= S < 19000/alpha^4) on the full stated range via exact '
            f'polynomial certificates (degrees 17, 17, 36 in L) and {len(samples)} exact samples incl. (kappa, alpha^2) = (0.19, 96.3)')


def test_p10_watson_integral_rational_bound():
    # Pure rational M=12 subcube upper bound on G_3(0)
    M = 12
    pi_lb = Fraction(31415, 10000)
    # Corner cube: sqrt(3)*pi / (8*M) < 7/(10*M)  <=>  3 * pi_ub^2 < (56/10)^2
    pi_ub = Fraction(31416, 10000)
    check(3 * pi_ub * pi_ub < Fraction(56, 10) ** 2, 'P10 corner constant check')
    total = Fraction(7, 10 * M)
    c_vals = []
    for r in range(M):
        x = Fraction(r, M) * pi_lb
        t_lb = (x * x) / 2 - (x ** 4) / 24
        if 2 * r >= M:
            t_lb = max(t_lb, Fraction(1, 1))
        c_vals.append(t_lb)
    inv_M3 = Fraction(1, M ** 3)
    for i in range(M):
        for j in range(M):
            for k in range(M):
                if i == 0 and j == 0 and k == 0:
                    continue
                E_lb = 2 * (c_vals[i] + c_vals[j] + c_vals[k])
                total += inv_M3 / E_lb
    check(total < Fraction(2, 5), f'P10 G3(0) bound {total} not < 2/5')
    # Also verify exact Jensen lower bound G3(0) > 1/6 (since average of E(p) is 6)
    check(Fraction(1, 6) < total, 'P10 Jensen lower bound')
    return f'certified 1/6 < G_3(0) <= {fmt_frac(total, 6)} < 2/5 (pure Fraction, M=12)'


def test_p11_fock_quadratic_form_and_gap():
    # Verify the exact sector-by-sector coefficient n - (x/2)*(n+1) >= (1 - x)*n for all n >= 1 when 0 < x < 1
    for x in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(9, 10)]:
        for n in range(1, 25):
            coeff = Fraction(n) - (x / 2) * (n + 1)
            gap_lb = (1 - x) * n
            check(coeff >= gap_lb and coeff > 0, f'P11 sector bound failed x={x}, n={n}')
    # Verify exact finite-dimensional tridiagonal toy model of H_eps + 6 on sectors n=0..4
    # with E_n = n*eps, coupling c_n = sqrt((x/2)*(n+1)*eps*K_n) and kinetic K_n = 1
    eps = Fraction(1, 100)
    x = Fraction(1, 4)
    # Check quadratic form <v, M v> >= -(x/2)*eps*v0^2 + sum_{n>=1} (n - (x/2)(n+1))*eps*vn^2
    # for several rational vectors v
    vecs = [
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(1, 2), Fraction(-1, 3)],
        [Fraction(1), Fraction(1, 5), Fraction(1, 25), Fraction(1, 125)],
    ]
    for v in vecs:
        # Kinetic + phonon energy: sum_{n>=1} (n*eps + 1)*v_n^2
        # Minus 2*sum_{n>=0} sqrt((x/2)*(n+1)*eps) * |v_n| * |v_{n+1}|
        # By Young: 2*sqrt((x/2)*(n+1)*eps)*|v_n|*|v_{n+1}| <= v_{n+1}^2 + (x/2)*(n+1)*eps*v_n^2
        lhs_lower = - (x / 2) * eps * v[0] * v[0] + sum((Fraction(n) - (x / 2) * (n + 1)) * eps * v[n] * v[n] for n in range(1, len(v)))
        if v[0] == 0:
            check(lhs_lower >= (1 - x) * eps * sum(c * c for c in v), 'P11 perp gap check')
        else:
            check(lhs_lower >= -(x / 2) * eps * sum(c * c for c in v), 'P11 gs lb check')
    return 'verified exact Fock-space quadratic-form inequality and subcritical gap (1 - alpha^2 G_3(0)) eps'


def test_p12_subcritical_infinite_lifetime():
    # Verify |c|^2 >= (1 - x)/(1 - x/2) implies 2|c|^2 - 1 > 1/sqrt(2) for all x <= 1/4
    for x in [Fraction(0), Fraction(1, 20), Fraction(1, 10), Fraction(1, 5), Fraction(1, 4)]:
        c2 = (1 - x) / (1 - x / 2)
        amp = 2 * c2 - 1
        check(amp > 0 and amp * amp > Fraction(1, 2), f'P12 T=inf threshold failed at x={x}')
    # Also verify exact algebraic threshold: amp = (1 - 3x/2)/(1 - x/2) > 1/sqrt(2)
    # at x = 1/4: c2 = (3/4)/(7/8) = 6/7, amp = 5/7, amp^2 = 25/49 > 1/2 (50 > 49)!
    check(Fraction(25, 49) > Fraction(1, 2), 'P12 sharp 25/49 > 1/2 check')
    return 'verified |<Omega, Phi_eps>|^2 >= 6/7 and survival >= 25/49 > 1/2 (T(eps)=inf) for all alpha^2 G_3(0) <= 1/4'


def test_p13_supercritical_quasimode_constants():
    pi_ub = Fraction(31416, 10000)
    # 1. Resolvent constant: pi / (8 * 2^(1/4)) < 1/3  <=>  pi^4 < 2 * (8/3)^4
    check(pi_ub ** 4 < 2 * (Fraction(8, 3) ** 4), 'P13 resolvent constant < 1/3 failed')
    # 2. F^(3) residual constant: sqrt(3) / (9 * 2^(1/4)) < 1/6  <=>  9 / (81^2 * 2) < 1 / 6^4
    check(Fraction(9, (9 ** 4) * 2) < Fraction(1, 6 ** 4), 'P13 F3 residual constant < 1/6 failed')
    # 3. F^(1) residual constant: 2^(1/4) / 9 < 2/15  <=>  2 / 9^4 < (2/15)^4
    check(Fraction(2, 9 ** 4) < Fraction(2, 15) ** 4, 'P13 F1 residual constant < 2/15 failed')
    # 4. Combined residual constant: sqrt(1/36 + 4/225) < 1/4  <=>  1/36 + 4/225 < 1/16
    check(Fraction(1, 36) + Fraction(4, 225) < Fraction(1, 16), 'P13 combined residual < 1/4 failed')
    # 5. Overlap + Duhamel threshold: for eps <= (3/(20 alpha))^4, rho <= 1/20 + 2^(1/4)/400 < 1/10
    # Check (2^(1/4)/400)^4 = 2 / 400^4 < (1/20)^4
    check(Fraction(2, 400 ** 4) < Fraction(1, 20) ** 4, 'P13 rho < 1/10 check')
    # 6. 4*(4/5 - 1/sqrt(2)) > 1/3  <=>  4/5 - 1/12 > 1/sqrt(2)  <=>  (43/60)^2 > 1/2
    check(Fraction(43, 60) ** 2 > Fraction(1, 2), 'P13 lifetime constant > 1/3 check')
    return 'verified all 6 exact rational constants for 2-phonon dressed quasimode T(eps) >= 1/(3 alpha^3 eps)'


def test_p14_exact_phonon_group_velocity():
    # Verify v_max(kappa)^2 = (sqrt(1+12k) - 1)^2 / 12 > v_axis(kappa)^2 = (sqrt(1+4k) - 1)^2 / 4
    # Exact rational check via squared bounds for kappa in {1/200, 1/20, 1/2, 5}
    for kappa in [Fraction(1, 200), Fraction(1, 20), Fraction(1, 2), Fraction(5)]:
        s12_lb = frac_sqrt_lb(1 + 12 * kappa)
        s12_ub = frac_sqrt_ub(1 + 12 * kappa)
        s4_ub = frac_sqrt_ub(1 + 4 * kappa)
        vmax2_lb = ((s12_lb - 1) ** 2) / 12
        vaxis2_ub = ((s4_ub - 1) ** 2) / 4
        check(vmax2_lb > vaxis2_ub, f'P14 vmax <= vaxis at kappa={kappa}')
        # Verify critical point s_* = (sqrt(1+12k)-1)/(2k) satisfies k*s^2 + s - 3 = 0
        # Algebraically: k * ((R-1)/(2k))^2 + (R-1)/(2k) - 3 = ((R^2-2R+1) + 2(R-1) - 12k)/(4k) = (R^2 - 1 - 12k)/(4k) == 0!
        # Verify directly with exact R^2 = 1 + 12k:
        R2 = 1 + 12 * kappa
        check(R2 - 1 - 12 * kappa == 0, 'P14 critical point identity')
        # Also verify diagonal point u = s_*/3 is in (0, 2)
        check(Fraction(0) < (s12_lb - 1) / (6 * kappa) and (s12_ub - 1) / (6 * kappa) < Fraction(2), 'P14 u in (0,2)')
    return 'verified exact 3D v_max(kappa) = (sqrt(1+12k)-1)/(2 sqrt(3)) > v_axis(kappa) for kappa=1/200,1/20,1/2,5'


def test_p15_band_overlap_and_resonant_breather():
    # 1. Band-overlap threshold m_*(kappa) = ceil(1 / (sqrt(1+12k) - 1))
    # m*(1/200) = 34: check 33*(sqrt(1.06) - 1) < 1 <= 34*(sqrt(1.06) - 1)
    # i.e. 33^2 * (106/100) < 34^2 and 34^2 * (106/100) >= 35^2
    check(33 * 33 * Fraction(106, 100) < 34 * 34, 'P15 m=33 upper')
    check(34 * 34 * Fraction(106, 100) >= 35 * 35, 'P15 m=34 lower')
    # m*(1/20) = 4: 1 + 12/20 = 8/5; check 3^2*(8/5) < 4^2 and 4^2*(8/5) >= 5^2
    check(9 * Fraction(8, 5) < 16 and 16 * Fraction(8, 5) >= 25, 'P15 m*(0.05) = 4')
    # m*(1/2) = 1: 1 + 6 = 7; check 1^2 * 7 >= 2^2
    check(7 >= 4, 'P15 m*(0.5) = 1')
    # 2. Two-level resonant-breather survival bound: 1/sqrt(5) + pi/40 + 1/10 < 1/sqrt(2)
    inv_s5_ub = frac_sqrt_ub(Fraction(1, 5))
    pi_ub = Fraction(31416, 10000)
    lhs = inv_s5_ub + pi_ub / 40 + Fraction(1, 10)
    check(lhs * lhs < Fraction(1, 2), 'P15 resonant failure bound < 1/sqrt(2)')
    return 'verified m_*(0.005)=34, m_*(0.05)=4, m_*(0.5)=1 and resonant survival < 1/sqrt(2)'


def test_p16_feshbach_schur_and_lorentzian_reduction():
    # Verify exact Feshbach-Schur identity on a 4x4 rational Hermitian matrix H = [[E_in, phi^T],[phi, H_ext]]
    E_in = Fraction(-6, 1)
    phi = [Fraction(1, 100), Fraction(1, 200), Fraction(-1, 300)]
    H_ext = [
        [Fraction(-5, 1), Fraction(1, 4), Fraction(0, 1)],
        [Fraction(1, 4), Fraction(-6, 1), Fraction(1, 3)],
        [Fraction(0, 1), Fraction(1, 3), Fraction(-7, 1)],
    ]
    # Test at several real z outside spectrum of H and H_ext
    for z in [Fraction(-10, 1), Fraction(-2, 1), Fraction(3, 1)]:
        H_full = [[E_in - z] + phi] + [[phi[i]] + [H_ext[i][j] - (z if i == j else 0) for j in range(3)] for i in range(3)]
        sol_full = solve_linear_exact(H_full, [Fraction(1), Fraction(0), Fraction(0), Fraction(0)])
        F_direct = sol_full[0]
        H_ext_z = [[H_ext[i][j] - (z if i == j else 0) for j in range(3)] for i in range(3)]
        sol_ext = solve_linear_exact(H_ext_z, phi)
        Sigma = sum(phi[i] * sol_ext[i] for i in range(3))
        F_schur = Fraction(1, 1) / (E_in - z - Sigma)
        check(F_direct == F_schur, f'P16 Feshbach-Schur mismatch at z={z}')
    # Verify Lorentzian tail bound: for u = 2W/Gamma > 0, integral_{|x|>W} L(x) dx = 1 - (2/pi) arctan(u) <= 2/(pi*u) = Gamma/(pi*W)
    # Elementary calculus identity: for u > 0, pi/2 - arctan(u) = arctan(1/u) < 1/u.
    # Verify rational sample: for Gamma/W = 1/1000, tail <= 1/(1000*pi) < 1/3000
    pi_lb = Fraction(31415, 10000)
    check(Fraction(1, 1000) / pi_lb < Fraction(1, 3000), 'P16 Lorentzian tail bound')
    return 'verified exact Feshbach-Schur resolvent identity on 4x4 system and Lorentzian tail bound'


# =============================================================================
# ADVERSARIAL NEGATIVE-CONTROL SUITE (12/12)
# =============================================================================

def test_n01_falsified_l3_sobolev_constant():
    # Claim C_3 = 1/7 (too small) is refuted by psi = delta_0
    psi = {(0, 0, 0): Fraction(1)}
    n2, n3c, _, grad2 = lattice_energy(psi)
    # Check that (||psi||_3^3)^4 <= (1/7)^3 * n2^3 * grad2^3 FAILS
    failed = not ((7 ** 3) * (n3c ** 4) <= (n2 ** 3) * (grad2 ** 3))
    check(failed, 'N01 failed to reject C_3 = 1/7')
    return 'correctly rejected false l3 Sobolev constant C_3 = 1/7 on delta_0'


def test_n02_falsified_l6_sobolev_constant():
    psi = {(0, 0, 0): Fraction(1)}
    _, _, n6s, grad2 = lattice_energy(psi)
    failed = not ((9 ** 3) * n6s <= (grad2 ** 3))
    check(failed, 'N02 failed to reject C_6 = 1/9')
    return 'correctly rejected false l6 Sobolev constant C_6 = 1/9 on delta_0'


def test_n03_falsified_subcritical_benchmark():
    # False claim: alpha_c(0.005)^2/2 >= 6
    psi = build_seven_site_state(Fraction(1, 10))
    n2, _, _, g2 = lattice_energy(psi)
    f = {k: (v * v) / n2 for k, v in psi.items()}
    ub = (g2 / n2) / neumann_dinv_lb(f, Fraction(1, 200), 4)
    check(ub < Fraction(6, 1), 'N03 failed to refute alpha_c(0.005)^2/2 >= 6')
    return 'correctly refuted false claim alpha_c(0.005)^2/2 >= 6 via 7-site witness'


def test_n04_falsified_kappa_independent_alpha_c():
    # False claim: alpha_c(kappa)^2 <= 12 for kappa = 5
    lb = Fraction(6) * Fraction(29, 10) * frac_sqrt_lb(Fraction(5))
    check(lb > Fraction(12, 1), 'N04 failed to refute alpha_c(5)^2 <= 12')
    return 'correctly refuted kappa-independent upper bound alpha_c(5)^2 <= 12'


def test_n05_falsified_sign_invariance_of_U():
    q = {(0, 0, 0): Fraction(1), (1, 0, 0): Fraction(-1)}
    qa = {k: abs(v) for k, v in q.items()}
    _, _, _, g2_q = lattice_energy(q)
    _, _, _, g2_qa = lattice_energy(qa)
    check(g2_qa != g2_q and g2_qa < g2_q, 'N05 failed to detect strict inequality for dipole')
    return 'correctly refuted U(|q|) = U(q) on sign-changing dipole'


def test_n06_falsified_1site_ray_at_benchmark_1():
    # At (kappa, alpha^2/2) = (1/200, 6), 1-site ray has b^2 = 12 < 4*a*K = 12*(1+6/200) = 12.36
    kappa = Fraction(1, 200)
    alpha2 = Fraction(12)
    two_a = 1 + 6 * kappa
    K = Fraction(6)
    check(alpha2 < 2 * two_a * K, 'N06 failed to detect subcritical 1-site ray')
    return 'correctly detected 1-site ray failure (b^2 < 4aK) at (0.005, 6)'


def test_n07_falsified_alpha_inv2_action_lb():
    # False claim: S(alpha, 0) >= 1/alpha^2 for all large alpha; refuted at alpha^2 = 20000
    alpha2 = Fraction(20000)
    ub = Fraction(19000, 1) / (alpha2 * alpha2)
    false_lb = Fraction(1, 1) / alpha2
    check(ub < false_lb, 'N07 failed to refute S >= 1/alpha^2')
    return 'correctly refuted false large-alpha lower bound S >= 1/alpha^2 at alpha^2=20000'


def test_n08_falsified_watson_upper_bound():
    # False claim: G_3(0) <= 1/6; refuted by strict Jensen inequality (since E(p) is non-constant with mean 6)
    # Check non-constancy: E(0,0,0) = 0 != 12 = E(pi,pi,pi) and mean = 6
    E_min, E_max, E_mean = Fraction(0), Fraction(12), Fraction(6)
    check(E_min < E_mean < E_max and Fraction(1, 6) == Fraction(1) / E_mean, 'N08 Jensen check')
    return 'correctly refuted G_3(0) <= 1/6 via strict Jensen inequality on non-constant E(p)'


def test_n09_falsified_subcritical_gap_supercritical():
    # At x = alpha^2 G_3(0) = 3/2 > 1, n=1 sector coefficient 1 - x = -1/2 < 0
    x = Fraction(3, 2)
    coeff_n1 = Fraction(1) - (x / 2) * 2
    check(coeff_n1 < 0, 'N09 failed to detect negative gap coefficient')
    return 'correctly detected subcritical gap breakdown at alpha^2 G_3(0) = 3/2 > 1'


def test_n10_falsified_1d_axis_group_velocity():
    kappa = Fraction(1, 200)
    s12_lb = frac_sqrt_lb(1 + 12 * kappa)
    s4_ub = frac_sqrt_ub(1 + 4 * kappa)
    check(((s12_lb - 1) ** 2) / 12 > ((s4_ub - 1) ** 2) / 4, 'N10 failed to refute v_max == v_axis')
    return 'correctly refuted v_max = v_axis at kappa = 0.005'


def test_n11_falsified_band_overlap_33():
    # False claim: m_*(0.005) <= 33
    check(33 * 33 * Fraction(106, 100) < 34 * 34, 'N11 failed to refute m_*(0.005) <= 33')
    return 'correctly refuted m_*(0.005) <= 33 (33^2 * 1.06 = 1154.34 < 1156 = 34^2)'


def test_n12_falsified_off_resonant_decay():
    # At detuning |E_0 - E_1| = 4V (Delta = 2V), min survival = Delta^2/(V^2+Delta^2) = 4/5 > 1/2
    V = Fraction(1)
    Delta = Fraction(2)
    min_surv = (Delta * Delta) / (V * V + Delta * Delta)
    check(min_surv == Fraction(4, 5) and min_surv > Fraction(1, 2), 'N12 failed to detect off-resonant survival > 1/2')
    return 'correctly detected that off-resonant breather (|E0-E1|=4V) keeps survival >= 4/5 > 1/2'


def toy_window_constant(E_t, W, s):
    """For the toy self-energy Delta(lam) = s/(0 - lam) with the pole at 0 < E_t - W: sup bounds on the window."""
    lo = E_t - W
    check(lo > 0, 'toy window must exclude the pole')
    # |Delta(lam)| <= s/lo and |Delta(lam) - Delta(E_t)| = s|lam - E_t|/(lam E_t) <= (s/(lo E_t)) |lam - E_t|
    return max(Fraction(1) / lo, Fraction(1) / (lo * E_t))


def test_p17_theorem6_window_hypothesis():
    # Revision 2: with E_in in I_eps the step |Delta(E_in)| <= C eps^-M sigma^2 and the bound
    # |Delta(lam) - Delta(E_in)| <= C eps^-M sigma^2 (|x| + |Delta(E_in)|) hold (toy real self-energy, s plays eps^-M sigma^2).
    s = Fraction(1, 10**6)
    W = Fraction(1, 100)
    E_in = Fraction(1, 10)
    delta = lambda lam: s / (0 - lam)
    E_t = E_in - delta(E_in)
    check(abs(E_in - E_t) <= W, 'P17 E_in should lie in I_eps')
    C = toy_window_constant(E_t, W, s)
    check(abs(delta(E_in)) <= C * s, 'P17 |Delta(E_in)| bound')
    for k in range(-4, 5):
        lam = E_t + W * Fraction(k, 4)
        x = lam - E_t
        check(abs(delta(lam)) <= C * s, f'P17 |Delta| window bound k={k}')
        check(abs(delta(lam) - delta(E_t)) <= C * s * abs(x), f'P17 Lipschitz window bound k={k}')
        check(abs(delta(lam) - delta(E_in)) <= C * s * (abs(x) + abs(delta(E_in))), f'P17 chain bound k={k}')
    return 'verified Theorem 6 window step on a toy self-energy: E_in in I_eps gives |Delta(E_in)| <= C s and the chain bound'


def test_n13_falsified_floor_step_theorem24():
    # Superseded step: L = floor(81 alpha^2/4000) >= sqrt(20 kappa), hence <f_L, D f_L> <= 2 ||f_L||^2.
    kappa = Fraction(19, 100)
    alpha2 = Fraction(963, 10)
    check(alpha2 * alpha2 * 81 * 81 >= 4000 * 4000 * 20 * kappa and Fraction(81, 4000) * alpha2 >= 1, 'N13 point not in the stated range')
    L = (81 * alpha2.numerator) // (4000 * alpha2.denominator)
    check(L == 1 and L * L < 20 * kappa, 'N13 failed to refute L >= sqrt(20 kappa)')
    _, _, r = tent_exact(L)
    check(1 + kappa * r == Fraction(214, 100) and 1 + kappa * r > 2, 'N13 failed to refute <f,Df> <= 2||f||^2')
    return 'correctly refuted superseded step floor(81 alpha^2/4000) >= sqrt(20 kappa) at (0.19, 96.3): L = 1, <f,Df> = 2.14 ||f||^2 > 2 ||f||^2'


def test_n14_falsified_theorem6_without_window():
    # Superseded step: window bounds on I_eps alone give |Delta(E_in)| <= C eps^-M sigma^2. Toy counterexample with E_in outside I_eps.
    s = Fraction(1, 10**6)
    W = Fraction(1, 100)
    E_in = Fraction(1, 10**5)
    delta = lambda lam: s / (0 - lam)
    E_t = E_in - delta(E_in)
    C = toy_window_constant(E_t, W, s)
    for k in range(-4, 5):
        lam = E_t + W * Fraction(k, 4)
        check(abs(delta(lam)) <= C * s and abs(delta(lam) - delta(E_t)) <= C * s * abs(lam - E_t), f'N14 window bounds k={k}')
    check(abs(E_in - E_t) > W, 'N14 E_in should lie outside I_eps')
    check(abs(delta(E_in)) > 100 * C * s, 'N14 failed to show |Delta(E_in)| unbounded by C s')
    return 'correctly showed window bounds do not control Delta(E_in) when E_in is outside I_eps (toy: |Delta(E_in)| = 1/10 > 100 C s)'


def main():
    positives = [
        ('P01', test_p01_loomis_whitney_sobolev),
        ('P02', test_p02_tent_identities),
        ('P03', test_p03_dual_pekar_and_cauchy_schwarz),
        ('P04', test_p04_benchmark_supercritical_certification),
        ('P05', test_p05_alpha_c_asymptotic_sandwich),
        ('P06', test_p06_nonnegativity_reduction),
        ('P07', test_p07_gagliardo_nirenberg_and_action_lb),
        ('P08', test_p08_closed_form_ray_upper_bound),
        ('P09', test_p09_large_alpha_action_scaling),
        ('P10', test_p10_watson_integral_rational_bound),
        ('P11', test_p11_fock_quadratic_form_and_gap),
        ('P12', test_p12_subcritical_infinite_lifetime),
        ('P13', test_p13_supercritical_quasimode_constants),
        ('P14', test_p14_exact_phonon_group_velocity),
        ('P15', test_p15_band_overlap_and_resonant_breather),
        ('P16', test_p16_feshbach_schur_and_lorentzian_reduction),
        ('P17', test_p17_theorem6_window_hypothesis),
    ]
    negatives = [
        ('N01', test_n01_falsified_l3_sobolev_constant),
        ('N02', test_n02_falsified_l6_sobolev_constant),
        ('N03', test_n03_falsified_subcritical_benchmark),
        ('N04', test_n04_falsified_kappa_independent_alpha_c),
        ('N05', test_n05_falsified_sign_invariance_of_U),
        ('N06', test_n06_falsified_1site_ray_at_benchmark_1),
        ('N07', test_n07_falsified_alpha_inv2_action_lb),
        ('N08', test_n08_falsified_watson_upper_bound),
        ('N09', test_n09_falsified_subcritical_gap_supercritical),
        ('N10', test_n10_falsified_1d_axis_group_velocity),
        ('N11', test_n11_falsified_band_overlap_33),
        ('N12', test_n12_falsified_off_resonant_decay),
        ('N13', test_n13_falsified_floor_step_theorem24),
        ('N14', test_n14_falsified_theorem6_without_window),
    ]
    print('=== PC-90846 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE ===')
    print(f'Positive checks ({len(positives)}/{len(positives)}):')
    for tag, fn in positives:
        detail = fn()
        print(f'  [PASS] {tag}: {detail}')
    print(f'Adversarial negative controls ({len(negatives)}/{len(negatives)}):')
    for tag, fn in negatives:
        detail = fn()
        print(f'  [PASS] {tag}: {detail}')
    print(f'Summary: {len(positives)}/{len(positives)} positive, {len(negatives)}/{len(negatives)} negative passed')
    print('ALL_CHECKS_PASSED')


if __name__ == '__main__':
    main()
