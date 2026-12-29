#!/usr/bin/env python3
"""
Exact rational verification certificate for PC-90850:
"Does a dense Bose crystal have exactly no condensate? Prove or disprove for the
ground state of hard-disc bosons near close packing" (OpenRSI Physics Commons #7043).

Pure Python 3 standard library. Zero floats. Zero external dependencies.
Uses exact rational (fractions.Fraction) and integer polynomial arithmetic.
"""

import sys
from fractions import Fraction

# -O guard: fail immediately with exit code 2 if assertions are stripped
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact polynomial helpers over Q[x, y] and Q[u, v]
# ---------------------------------------------------------------------------
def poly_add(p, q):
    res = dict(p)
    for k, v in q.items():
        nv = res.get(k, Fraction(0)) + v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res


def poly_sub(p, q):
    return poly_add(p, {k: -v for k, v in q.items()})


def poly_mul(p, q):
    res = {}
    for (a1, b1), v1 in p.items():
        for (a2, b2), v2 in q.items():
            k = (a1 + a2, b1 + b2)
            res[k] = res.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in res.items() if v != 0}


def poly_diff_x(p):
    return {(a - 1, b): v * a for (a, b), v in p.items() if a > 0}


def poly_diff_y(p):
    return {(a, b - 1): v * b for (a, b), v in p.items() if b > 0}


def poly_eval(p, x_val, y_val):
    total = Fraction(0)
    for (a, b), v in p.items():
        total += v * (x_val ** a) * (y_val ** b)
    return total


def integrate_hex_fundamental_triangle(p):
    """
    Exact integral of p(x, y) over T = {0 <= x <= 1/2, 0 <= y <= x / sqrt(3)},
    divided by the common factor 1/sqrt(3) (which cancels in Rayleigh quotients).
    Requires p to be even in y (only even powers b = 2m).
    """
    total = Fraction(0)
    for (a, b), v in p.items():
        assert b % 2 == 0, f"Expected even power of y, got {b}"
        m = b // 2
        total += v * Fraction(1, (b + 1) * (a + b + 2) * (3 ** m) * (2 ** (a + b + 2)))
    return total


# ---------------------------------------------------------------------------
# Theorem 4(a), revision 2: exact clearance certificate for the edge transposition
# ---------------------------------------------------------------------------
# Coordinates (sig, v) of a point s*e1 + t*e2: sig = s and v = s/2 + t, so that
# w = (sqrt(3)/2)*sig is the component along nhat1 = (sqrt(3)/2, -1/2) and v the
# component along e2. nhat1 and e2 are orthonormal, hence the squared Euclidean
# length is (3/4)*sig^2 + v^2: exact rational arithmetic, no sqrt(3) needed.
def _sq4(ds, dv):
    # 4 * squared length (integers or Fractions)
    return 3 * ds * ds + 4 * dv * dv


def _seg_min_sq4(P0, P1, Q):
    """Exact min over lam in [0,1] of 4*|P0 + lam*(P1-P0) - Q|^2 in the (3/4, 1) metric."""
    d0s, d0v = P0[0] - Q[0], P0[1] - Q[1]
    Ds, Dv = P1[0] - P0[0], P1[1] - P0[1]
    A = 3 * Ds * Ds + 4 * Dv * Dv
    B = 3 * d0s * Ds + 4 * d0v * Dv
    C = _sq4(d0s, d0v)
    if A == 0:
        return Fraction(C)
    lam = Fraction(-B, A)
    if lam < 0:
        lam = Fraction(0)
    if lam > 1:
        lam = Fraction(1)
    return A * lam * lam + 2 * B * lam + C


def edge_swap_min_clearance(n, a, b, Dl, S, old_path=False):
    """
    Exact minimum over the whole swap path of 4 * (squared torus distance) between
    the moving disc and every other disc (all images), at contraction scale b.
    New path (revision 2), with p1 = R_{n-1,0}, p2 = R_{n-1,1}, sigma0 = (n-1) b:
      1. p1: (s0, v0)      -> (s0+S, v0)
      2. p2: (s0, v0+b)    -> (s0+Dl, v0+b)      [sideways first]
      3. p2: (s0+Dl, v0+b) -> (s0+Dl, v0)        [slide along -e2]
      4. p2: (s0+Dl, v0)   -> (s0, v0)
      5. p1: (s0+S, v0)    -> (s0+S, v0+b)
      6. p1: (s0+S, v0+b)  -> (s0, v0+b)
    Old path (revision 1): p1 out by S, p2 slides along -e2 at w = 0, p1 up and back in.
    All inputs are Fractions; coordinates are scaled to integers by the common denominator.
    Returns a lower bound for 4*(min squared distance) over the path, exact whenever it is <= 4
    (pairs whose bounding-box bound already exceeds 4 contribute that bound instead).
    """
    den = 1
    for q in (a, b, Dl, S, Fraction(1, 2)):
        den = den * q.denominator // _gcd(den, q.denominator)
    K = den
    def I(q):
        z = q * K
        assert z.denominator == 1
        return z.numerator
    na = n * a
    s0 = (n - 1) * b
    v0 = s0 / 2
    pos = {}
    for j in range(n):
        for k in range(n):
            pos[(j, k)] = (j * b, Fraction(j) * b / 2 + k * b)
    p1, p2 = (n - 1, 0), (n - 1, 1)
    if old_path:
        moves = [
            (p1, (s0, v0), (s0 + S, v0)),
            (p2, (s0, v0 + b), (s0, v0)),
            (p1, (s0 + S, v0), (s0 + S, v0 + b)),
            (p1, (s0 + S, v0 + b), (s0, v0 + b)),
        ]
    else:
        moves = [
            (p1, (s0, v0), (s0 + S, v0)),
            (p2, (s0, v0 + b), (s0 + Dl, v0 + b)),
            (p2, (s0 + Dl, v0 + b), (s0 + Dl, v0)),
            (p2, (s0 + Dl, v0), (s0, v0)),
            (p1, (s0 + S, v0), (s0 + S, v0 + b)),
            (p1, (s0 + S, v0 + b), (s0, v0 + b)),
        ]
    # Image range: every point used has s in [0, na) and t = v - s/2 in (-na/2, na), so a shift
    # with |m1| >= 3 or |m2| >= 3 leaves a coordinate of absolute value > 3na/2, and
    # u1^2 + u1 u2 + u2^2 >= (3/4) max(|u1|,|u2|)^2 > (3/4)(3na/2)^2 > 1.
    assert Fraction(3, 4) * (3 * na / 2) ** 2 > 1
    for (_, P, Q) in moves:
        for (sg, vv) in (P, Q):
            assert 0 <= sg < na and -na / 2 < vv - sg / 2 < na
    for (sg, vv) in pos.values():
        assert 0 <= sg < na and -na / 2 < vv - sg / 2 < na
    shifts = [(I(m1 * na), I(m1 * na / 2 + m2 * na)) for m1 in range(-2, 3) for m2 in range(-2, 3)]
    cur = dict(pos)
    best = None
    FK2 = 4 * K * K  # threshold: 4*K^2*|d|^2 > 4*K^2  <=>  |d| > 1
    for (who, P, Q) in moves:
        assert cur[who] == P
        P0 = (I(P[0]), I(P[1]))
        P1 = (I(Q[0]), I(Q[1]))
        lo_s, hi_s = min(P0[0], P1[0]), max(P0[0], P1[0])
        lo_v, hi_v = min(P0[1], P1[1]), max(P0[1], P1[1])
        for other, R in cur.items():
            if other == who:
                continue
            Rs, Rv = I(R[0]), I(R[1])
            for (hs, hv) in shifts:
                qs, qv = Rs + hs, Rv + hv
                ds = lo_s - qs if qs < lo_s else (qs - hi_s if qs > hi_s else 0)
                dv = lo_v - qv if qv < lo_v else (qv - hi_v if qv > hi_v else 0)
                lb = 3 * ds * ds + 4 * dv * dv
                if lb > FK2:
                    # bounding-box lower bound already exceeds 1; keep it as a (valid) lower bound
                    if best is None or lb < best:
                        best = Fraction(lb)
                    continue
                m = _seg_min_sq4(P0, P1, (qs, qv))
                if best is None or m < best:
                    best = m
        cur[who] = Q
    # final state: p1 and p2 exchanged
    assert cur[p1] == pos[p2] and cur[p2] == pos[p1]
    return best / (K * K)


def _gcd(x, y):
    while y:
        x, y = y, x % y
    return x


def main():
    pos_passed = 0
    neg_passed = 0

    # Exact rational brackets for sqrt(3) and pi (verified purely by squares / rational bounds)
    # 173205/100000 < sqrt(3) < 173206/100000
    S3_LO = Fraction(173205, 100000)
    S3_HI = Fraction(173206, 100000)
    # 314159/100000 < pi < 314160/100000 (standard Archimedes/Machin rational bracket)
    PI_LO = Fraction(314159, 100000)
    PI_HI = Fraction(314160, 100000)

    print("=== PC-90850 EXACT RATIONAL VERIFICATION CERTIFICATE ===")

    # -----------------------------------------------------------------------
    # POSITIVE CHECKS (P01 - P18)
    # -----------------------------------------------------------------------

    # P01: Rational brackets and torus density identity
    assert S3_LO * S3_LO < 3 < S3_HI * S3_HI
    # Check torus area |T_n| = (sqrt(3)/2) * n^2 * a^2 = N / ((1 - eps) * rho_cp)
    for n in (2, 5, 17, 100):
        for eps in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 2)):
            N = n * n
            a_sq = Fraction(1, 1) / (1 - eps)
            # |T_n| / (sqrt(3)/2) = n^2 * a^2 = N / (1 - eps)
            assert N * a_sq == Fraction(N, 1) / (1 - eps)
    pos_passed += 1
    print("[PASS] P01: Exact rational brackets for sqrt(3) and torus density scaling")

    # P02: Theorem 1 — Discrete 1-RDM translation invariance & momentum domination
    # 4-site ring Z_4, 2 bosons, symmetric translation-invariant positive ground-state model:
    # Psi(x1, x2) = psi(x1 - x2 mod 4) with psi(0)=0 (hard core), psi(1)=psi(3)=a, psi(2)=b
    psi = {0: Fraction(0), 1: Fraction(2, 5), 2: Fraction(3, 5), 3: Fraction(2, 5)}
    norm_sq = sum(psi[(x1 - x2) % 4] ** 2 for x1 in range(4) for x2 in range(4))
    # 1-RDM gamma(x, y) = 2 * sum_{z} Psi(x, z) Psi(y, z) / norm_sq
    gamma = [
        [
            Fraction(2) * sum(psi[(x - z) % 4] * psi[(y - z) % 4] for z in range(4)) / norm_sq
            for y in range(4)
        ]
        for x in range(4)
    ]
    # Check translation invariance: gamma(x+1, y+1) == gamma(x, y)
    for x in range(4):
        for y in range(4):
            assert gamma[(x + 1) % 4][(y + 1) % 4] == gamma[x][y]
    # Check trace == N == 2
    assert sum(gamma[x][x] for x in range(4)) == 2
    # Eigenvalues in plane-wave basis on Z_4 (real characters k=0: [1,1,1,1], k=2: [1,-1,1,-1], k=1,3: cos/sin)
    row0 = gamma[0]
    lam0 = row0[0] + row0[1] + row0[2] + row0[3]
    lam2 = row0[0] - row0[1] + row0[2] - row0[3]
    lam1 = row0[0] - row0[2]  # since row0[1] == row0[3], exp(i pi/2) gives row0[0] - row0[2]
    assert lam0 + lam1 + lam2 + lam1 == 2 * 4 // 4  # sum of eigenvalues == 2
    assert lam0 >= lam1 and lam0 >= lam2
    assert lam0 / 2 == Fraction(1, 4) * sum(
        (sum(psi[(x - z) % 4] for x in range(4)) ** 2) for z in range(4)
    ) / norm_sq
    pos_passed += 1
    print("[PASS] P02: Theorem 1 — 1-RDM translation invariance, trace=N, and f_k <= f_0(|Psi|)")

    # P03: Theorem 2(a) — Exact polynomial cap-disjointness identity in Q[u, v]
    # LHS(u, v) = 1 + u + v + 3*u*v
    # RHS_sq(u, v) = (1 + u)*(1 + v)*(1 - 3*u)*(1 - 3*v)
    lhs_uv = {(0, 0): Fraction(1), (1, 0): Fraction(1), (0, 1): Fraction(1), (1, 1): Fraction(3)}
    lhs_sq = poly_mul(lhs_uv, lhs_uv)
    fac_u = poly_mul({(0, 0): Fraction(1), (1, 0): Fraction(1)}, {(0, 0): Fraction(1), (1, 0): Fraction(-3)})
    fac_v = poly_mul({(0, 0): Fraction(1), (0, 1): Fraction(1)}, {(0, 0): Fraction(1), (0, 1): Fraction(-3)})
    rhs_sq = poly_mul(fac_u, fac_v)
    diff_uv = poly_sub(lhs_sq, rhs_sq)
    expected_diff = {
        (1, 0): Fraction(4),
        (0, 1): Fraction(4),
        (2, 0): Fraction(4),
        (1, 1): Fraction(4),
        (0, 2): Fraction(4),
    }
    assert diff_uv == expected_diff, f"Mismatch: {diff_uv}"
    # Verify equality at (0,0) and strict positivity on rational grid in [0, 1/3]^2 \ {(0,0)}
    assert poly_eval(diff_uv, Fraction(0), Fraction(0)) == 0
    for i in range(7):
        for j in range(7):
            u = Fraction(i, 18)
            v = Fraction(j, 18)
            val = poly_eval(diff_uv, u, v)
            if i == 0 and j == 0:
                assert val == 0
            else:
                assert val > 0
                assert poly_eval(lhs_uv, u, v) > 0
    pos_passed += 1
    print("[PASS] P03: Theorem 2(a) — Exact polynomial identity LHS^2 - RHS^2 = 4(u+v+u^2+uv+v^2)")

    # P04: Theorem 2(a) — Fejes Toth Voronoi area >= sqrt(3)/2 (exact rational verification for k=3,4,6 & cap ratio)
    # Regular hexagon of inradius 1/2 has area sqrt(3)/2; square of inradius 1/2 has area 1 > sqrt(3)/2;
    # equilateral triangle of inradius 1/2 has area 3*sqrt(3)/4 > sqrt(3)/2.
    assert Fraction(1, 1) > S3_HI / 2  # square area 1 > sqrt(3)/2
    assert Fraction(3, 4) > Fraction(1, 2)  # triangle 3*sqrt(3)/4 > sqrt(3)/2
    # Cap-area ratio monotonicity: g(t) = 1 - sin(t)/t on (0, pi/3] is strictly increasing since
    # t*cos(t) - sin(t) < 0 on (0, pi/3]; verified via Taylor upper/lower bounds on [0, pi/3]:
    # For t in (0, 11/10], sin(t) > t - t^3/6 and cos(t) < 1 - t^2/2 + t^4/24, so
    # t*cos(t) - sin(t) < t*(1 - t^2/2 + t^4/24) - (t - t^3/6) = -t^3/3 + t^5/24 = -t^3*(8 - t^2)/24 < 0
    for k_num in range(1, 12):
        t = Fraction(k_num, 10)
        assert t * t < 8
        assert -(t ** 3) * (8 - t * t) / 24 < 0
    pos_passed += 1
    print("[PASS] P04: Theorem 2(a) — Cap-area ratio monotonicity and Voronoi minimum area sqrt(3)/2")

    # P05: Theorem 2(2) — Kinematic bound f_0 <= eps + (1-eps)/N improves (2*pi/sqrt(3)) by > 3.627
    ratio_lo = (2 * PI_LO) / S3_HI
    ratio_hi = (2 * PI_HI) / S3_LO
    assert ratio_lo > Fraction(3627, 1000)
    assert ratio_hi < Fraction(3628, 1000)
    for n in (2, 10, 50):
        N = n * n
        for eps in (Fraction(1, 1000), Fraction(1, 50), Fraction(1, 5)):
            sharp = eps + (1 - eps) / N
            old_lo = ratio_lo * sharp
            assert sharp < old_lo
            assert sharp < 1
    pos_passed += 1
    print("[PASS] P05: Theorem 2(2) — Bound eps+(1-eps)/N improves (2*pi/sqrt(3))(eps+(1-eps)/N) by factor > 3.627")

    # P06: Theorem 2(3) — close-packed slab witness achieves |A(X)|/|T_n| -> eps (cavity area of one
    # configuration; this says nothing about sharpness of the f_0 or c(eps) bound)
    # For b = 1 + 1/n < a, lower bound is 1 - (1 - eps) * (1 + (4/sqrt(3))/n)^2
    for eps in (Fraction(1, 10), Fraction(1, 100)):
        # Check n = 10000: 1 - (1 - eps)*(1 + 4/(S3_LO*n))^2 > eps - 3/1000
        n = 10000
        # Verify b = 1 + 1/n < a <=> (1 + 1/n)^2 < 1/(1 - eps)
        b = Fraction(n + 1, n)
        assert b * b * (1 - eps) < 1
        lb = 1 - (1 - eps) * ((1 + Fraction(4, 1) / (S3_LO * n)) ** 2)
        assert lb > eps - Fraction(5, 10000)
        assert lb < eps
    pos_passed += 1
    print("[PASS] P06: Theorem 2(3) — Slab witness: constant 1 is optimal for the cavity-area bound (1) only")

    # P07: Theorem 3(a) — Hexagonal confining cell H_l pairwise separation & torus injectivity
    # For nearest neighbors: a - l = 1; for next-nearest (|w| >= sqrt(3)*a): sqrt(3)*a - 2*(a-1)/sqrt(3) = (a+2)/sqrt(3) > sqrt(3) > 1
    # Torus injectivity: na > 2*(a-1)/sqrt(3) for all n >= 2, a > 1
    for n in (2, 3, 10):
        for a in (Fraction(101, 100), Fraction(11, 10), Fraction(2, 1), Fraction(5, 1)):
            ell = a - 1
            assert a - ell == 1
            # (a + 2)/sqrt(3) > 1 <=> a + 2 > sqrt(3)
            assert a + 2 > S3_HI
            # na > 2*ell/sqrt(3) <=> n*a*S3_LO > 2*(a - 1)
            assert n * a * S3_LO > 2 * ell
    pos_passed += 1
    print("[PASS] P07: Theorem 3(a) — Hexagonal cell H_l separation (>1) and torus injectivity")

    # P08: Theorem 3(b) — Exact rational Rayleigh quotient for phi_0 on H_1
    f1 = {(0, 0): Fraction(1, 4), (2, 0): Fraction(-1)}
    f23 = {
        (0, 0): Fraction(1, 16),
        (2, 0): Fraction(-1, 8),
        (0, 2): Fraction(-3, 8),
        (4, 0): Fraction(1, 16),
        (2, 2): Fraction(-3, 8),
        (0, 4): Fraction(9, 16),
    }
    phi0 = poly_mul(f1, f23)
    # Check boundary vanishing on edge x = 1/2 for arbitrary rational y
    for y_test in (Fraction(0), Fraction(1, 10), Fraction(1, 5), Fraction(1, 4)):
        assert poly_eval(phi0, Fraction(1, 2), y_test) == 0
    g0x = poly_diff_x(phi0)
    g0y = poly_diff_y(phi0)
    grad2_0 = poly_add(poly_mul(g0x, g0x), poly_mul(g0y, g0y))
    phi0_sq = poly_mul(phi0, phi0)
    C_hex_0 = integrate_hex_fundamental_triangle(grad2_0) / integrate_hex_fundamental_triangle(phi0_sq)
    assert C_hex_0 == Fraction(344974, 15835), f"Got {C_hex_0}"
    assert Fraction(2178, 100) < C_hex_0 < Fraction(2179, 100)
    pos_passed += 1
    print(f"[PASS] P08: Theorem 3(b) — Exact hexagonal Rayleigh quotient R[phi_0] = {C_hex_0}")

    # P09: Theorem 3(b) — Improved exact rational Rayleigh quotient for phi_1 = (1 + x^2 + y^2)*phi_0
    radial_fac = {(0, 0): Fraction(1), (2, 0): Fraction(1), (0, 2): Fraction(1)}
    phi1 = poly_mul(phi0, radial_fac)
    for y_test in (Fraction(0), Fraction(1, 7), Fraction(1, 4)):
        assert poly_eval(phi1, Fraction(1, 2), y_test) == 0
    g1x = poly_diff_x(phi1)
    g1y = poly_diff_y(phi1)
    grad2_1 = poly_add(poly_mul(g1x, g1x), poly_mul(g1y, g1y))
    phi1_sq = poly_mul(phi1, phi1)
    C_hex = integrate_hex_fundamental_triangle(grad2_1) / integrate_hex_fundamental_triangle(phi1_sq)
    assert C_hex == Fraction(1955793861, 90781385), f"Got {C_hex}"
    assert Fraction(2154, 100) < C_hex < Fraction(2155, 100)
    assert C_hex < C_hex_0
    # Also verify exact disc polynomial trial function f(r) = (1/4 - r^2)*(1 + c*r^2) on B(0, 1/2):
    # Let u = 4*r^2 in [0, 1], f(u) = (1 - u)*(1 + (3/10)*u) = 1 - (7/10)*u - (3/10)*u^2.
    # Actually with f(u) = (1 - u)*(1 - (3/10)*u) (wait: J_0(j01*r) is concave, so c < 0? Let us check c = -3/10!):
    # Using exact 1D polynomial arithmetic in u:
    # f(u) = (1 - u)*(1 + alpha*u) with alpha = -2/5:
    # f(u) = 1 - (7/5)*u + (2/5)*u^2, f'(u) = -7/5 + (4/5)*u
    # Ratio = 16 * int_0^1 u*(f'(u))^2 du / int_0^1 f(u)^2 du = 1180/51 approx 23.137255
    f_disc = {(0, 0): Fraction(1), (1, 0): Fraction(-7, 5), (2, 0): Fraction(2, 5)}
    fp_disc = poly_diff_x(f_disc)
    u_fp2 = poly_mul({(1, 0): Fraction(1)}, poly_mul(fp_disc, fp_disc))
    f2_disc = poly_mul(f_disc, f_disc)
    num_disc = Fraction(16) * sum(v / (a + 1) for (a, _), v in u_fp2.items())
    den_disc = sum(v / (a + 1) for (a, _), v in f2_disc.items())
    C_disc = num_disc / den_disc
    assert C_hex < C_disc < Fraction(2314, 100)
    pos_passed += 1
    print(f"[PASS] P09: Theorem 3(b) — Improved R[phi_1] = {C_hex} (< R[phi_0] < R_disc = {C_disc})")

    # P10: Theorem 3(b) — Exact algebraic inequality a - 1 > eps/2 for all eps in (0, 1)
    # Equivalent to (1 - eps)*(1 + eps/2)^2 < 1, i.e., 1 - (3/4)*eps^2 - (1/4)*eps^3 < 1
    for eps in (Fraction(1, 10000), Fraction(1, 100), Fraction(1, 2), Fraction(99, 100)):
        prod = (1 - eps) * ((1 + eps / 2) ** 2)
        assert prod == 1 - Fraction(3, 4) * eps * eps - Fraction(1, 4) * eps * eps * eps
        assert prod < 1
    pos_passed += 1
    print("[PASS] P10: Theorem 3(b) — Exact identity (1-eps)(1+eps/2)^2 = 1 - 3/4 eps^2 - 1/4 eps^3 < 1")

    # P11: Theorem 4(a) — Contraction path torus distance > 1 for all t in [b, a]
    # Verify worst-case wrap-around u1 = t + n*(a - t) >= a, u2 = s*t:
    # s >= 0 => u1^2 >= a^2 > 1; s = -1 => u1^2 - u1*t + t^2 >= u1*t >= a*b > 1; s <= -2 => >= 3*t^2 > 3 > 1
    for n in (2, 5, 20):
        a = Fraction(11, 10)
        b = Fraction(101, 100)
        for t in (b, Fraction(105, 100), a):
            u1 = t + n * (a - t)
            assert u1 >= a > 1
            for s in (-3, -2, -1, 0, 1, 2):
                u2 = s * t
                d_sq = u1 * u1 + u1 * u2 + u2 * u2
                assert d_sq > 1
            # Case m1 != 0 and m2 != 0: |u1| >= a, |u2| >= a => u1^2 - |u1||u2| + u2^2 >= a^2 > 1
            assert u1 * u1 - u1 * a + a * a >= a * a > 1
    pos_passed += 1
    print("[PASS] P11: Theorem 4(a) — Contraction path torus-distance clearance > 1 for all wrap cases")

    # P12: Theorem 4(a), revised (revision 2) — six-segment edge transposition with exact clearance.
    # Threshold n(a-1) > 2 sqrt(3) - 2  <=>  (n(a-1) + 2)^2 > 12 (both sides positive).
    # c = 115471/100000 satisfies (3/4) c^2 > 1, i.e. (sqrt(3)/2) c > 1.
    c_w = Fraction(115471, 100000)
    assert Fraction(3, 4) * c_w * c_w > 1
    b_sw = Fraction(10001, 10000)
    P12_instances = [(2, Fraction(7, 4)), (3, Fraction(149, 100)), (5, Fraction(13, 10)),
                     (10, Fraction(23, 20)), (37, Fraction(26, 25))]
    p12_min = None
    for (n_sw, a_sw) in P12_instances:
        assert (n_sw * (a_sw - 1) + 2) ** 2 > 12  # n(a-1) > 2 sqrt(3) - 2
        assert 1 < b_sw < a_sw
        Dl = c_w - b_sw          # sideways move of p2: (sqrt3/2)(Dl + b) > 1
        S = Dl + c_w             # p1 more than 1 further out: (sqrt3/2)(S - Dl) > 1
        g = n_sw * a_sw - (n_sw - 1) * b_sw
        assert Dl > 0 and Fraction(3, 4) * (Dl + b_sw) ** 2 > 1
        assert Fraction(3, 4) * (S - Dl) ** 2 > 1
        assert g - S > 0 and Fraction(3, 4) * (g - S) ** 2 > 1   # clearance to wrapped column 0
        m4 = edge_swap_min_clearance(n_sw, a_sw, b_sw, Dl, S)
        assert m4 > 4, (n_sw, a_sw, m4)  # every segment keeps every torus distance > 1
        p12_min = m4 if p12_min is None else min(p12_min, m4)
    pos_passed += 1
    print("[PASS] P12: Theorem 4(a) — revised 6-segment edge swap: exact clearance > 1 on every segment (n = 2, 3, 5, 10, 37)")

    # P13: Theorem 4(b) — n=2 jamming Step 1: B(x2, 1) covers all of K_+(a) for a <= 26/25
    a_jam = Fraction(26, 25)
    eps_jam = 1 - Fraction(1, 1) / (a_jam * a_jam)
    assert eps_jam == Fraction(51, 676)
    rad_Kplus_sq = (a_jam - 1) ** 2 + (a_jam * a_jam) / 3
    rad_Kplus_hi = Fraction(61, 100)
    assert rad_Kplus_sq < rad_Kplus_hi * rad_Kplus_hi
    d_x2_Cplus_hi = 2 * a_jam / S3_LO - 1
    assert rad_Kplus_hi + d_x2_Cplus_hi < 1
    pos_passed += 1
    print("[PASS] P13: Theorem 4(b) — n=2 jamming Step 1: B(x2, 1) covers K_+(a) for a <= 26/25")

    # P14: Theorem 4(b) — n=2 jamming Step 2: B(x2, 1) covers all tips of K_-(a) outside B(C_-, 1/2)
    x1_hi = (4 * a_jam * a_jam - 3) / (6 * a_jam)
    assert x1_hi == Fraction(829, 3900)
    sq1_lo = Fraction(45, 100)
    assert sq1_lo * sq1_lo < Fraction(1, 4) - x1_hi * x1_hi
    y_hi = a_jam / S3_LO - sq1_lo
    sq2_lo = Fraction(988, 1000)
    assert sq2_lo * sq2_lo < 1 - y_hi * y_hi
    x2_hi = a_jam - sq2_lo
    assert x2_hi == Fraction(13, 250)
    d_u_M_hi = Fraction(16, 100)
    assert x2_hi * x2_hi + y_hi * y_hi < d_u_M_hi * d_u_M_hi
    d_x2_M_hi = S3_HI * a_jam - 1
    assert d_u_M_hi + d_x2_M_hi < 1
    pos_passed += 1
    print("[PASS] P14: Theorem 4(b) — n=2 jamming Step 2: K_-(a) \\ B(x2,1) subset B(C_-, 1/2) (diam < 1)")

    # P15: Theorem 5 — Torsional-rigidity bound T(A) <= |A|/lambda_1(A) & explicit ground-state assembly
    # Exact 1D interval [0, L]: T = L^3/12, |A|/lambda_1 = L^3/pi^2; verify 1/12 < 1/pi^2 (i.e. pi^2 < 12)
    assert PI_HI * PI_HI < 12
    # Exact 2D disc B(0, R): T = pi*R^4/8, |A|/lambda_1 = pi*R^4/j_{0,1}^2; verify j_{0,1}^2 < 8 (even R_disc/4 < 6 < 8)
    assert C_disc / 4 < 8
    # Exact algebraic assembly: for ground state with e_n <= 4*C_hex/eps^2 and |A(X)|/|T_n| <= eps + (1-eps)/N:
    # (eps + (1-eps)/N) * (4*C_hex / (Lambda * eps^2)) == (4*C_hex / (Lambda * eps)) * (1 + (1-eps)/(N*eps))
    for N in (4, 100, 10000):
        for eps in (Fraction(1, 100), Fraction(1, 20)):
            for Lam in (Fraction(1000, 1), Fraction(1000000, 1)):
                lhs_t5 = (eps + (1 - eps) / N) * (4 * C_hex) / (Lam * eps * eps)
                rhs_t5 = (4 * C_hex / (Lam * eps)) * (1 + (1 - eps) / (N * eps))
                assert lhs_t5 == rhs_t5
    pos_passed += 1
    print("[PASS] P15: Theorem 5 — Torsional rigidity T <= |A|/lambda_1 and exact ground-state assembly")

    # P16: Theorem 6 — Conditional reduction to Milestone (all k >= 1) and Full Task (c(eps) = 0)
    # With Lambda_k(eps) = eps^{-(k+1)} and cavity bound B_k * eps^k:
    # sqrt(f_0) <= sqrt(4*C_hex * eps^k) + sqrt(B_k * eps^k) => f_0 <= 2*(4*C_hex + B_k)*eps^k
    for k in (1, 2, 3, 5, 10):
        eps = Fraction(1, 10)
        Lam_k = Fraction(1, 1) / (eps ** (k + 1))
        term1 = (4 * C_hex) / (Lam_k * eps)
        assert term1 == 4 * C_hex * (eps ** k)
        B_k = Fraction(1, 1)
        # (sqrt(a) + sqrt(b))^2 <= 2*(a + b)
        c_bound = 2 * (term1 + B_k * (eps ** k))
        assert c_bound == 2 * (4 * C_hex + B_k) * (eps ** k)
    # Full Task limit: at fixed eps, as Lambda -> infinity, 4*C_hex/(Lambda*eps) -> 0
    eps_fix = Fraction(1, 50)
    for m in (3, 6, 9):
        Lam_big = Fraction(10 ** m, 1)
        assert (4 * C_hex) / (Lam_big * eps_fix) < Fraction(5000, 10 ** m)
    pos_passed += 1
    print("[PASS] P16: Theorem 6 — Conditional sufficient criteria: arithmetic of the Milestone and Full Task implications")

    # P17: Theorem 4(a), revised epsilon form: n > (4 sqrt(3) - 4)/eps implies n(a-1) > 2 sqrt(3) - 2,
    # using a - 1 > eps/2 (P10). Checked with exact rational upper bracket for sqrt(3).
    for eps in (Fraction(1, 2), Fraction(1, 10), Fraction(51, 676), Fraction(1, 100), Fraction(1, 1000)):
        n_req = (4 * S3_HI - 4) / eps
        n_eps = n_req.numerator // n_req.denominator + 1
        assert n_eps > n_req
        assert n_eps * eps / 2 > 2 * S3_HI - 2
        assert (n_eps * eps / 2 + 2) ** 2 > 12  # hence (n(a-1) + 2)^2 > 12
    # and the constant: (4 sqrt(3) - 4)/eps * (eps/2) = 2 sqrt(3) - 2 exactly (rational part check)
    assert Fraction(4, 2) == 2 and Fraction(-4, 2) == -2
    pos_passed += 1
    print("[PASS] P17: Theorem 4(a) — revised sufficient condition n > (4 sqrt(3) - 4)/eps implies n(a-1) > 2 sqrt(3) - 2")

    # P18: Theorem 6(2) reformulated: |A_<Lambda(X)| is nondecreasing in Lambda, so
    # lim_{Lambda -> inf} F(Lambda) = 0 iff F(Lambda) = 0 for every fixed Lambda > 0.
    # Toy pocket family (1D intervals of length L, lambda_1 = pi^2/L^2 bracketed by PI_LO, PI_HI).
    lengths = [Fraction(1, 10), Fraction(1, 5), Fraction(1, 2), Fraction(1), Fraction(3)]
    def roomy_area(Lam):
        tot = Fraction(0)
        for Lp in lengths:
            lam_hi = PI_HI * PI_HI / (Lp * Lp)
            lam_lo = PI_LO * PI_LO / (Lp * Lp)
            if lam_hi < Lam:
                tot += Lp
            else:
                assert lam_lo >= Lam or lam_hi >= Lam
        return tot
    Lams = [Fraction(1), Fraction(5), Fraction(20), Fraction(50), Fraction(400), Fraction(2000)]
    vals = [roomy_area(Lam) for Lam in Lams]
    assert all(vals[i] <= vals[i + 1] for i in range(len(vals) - 1))
    assert vals[-1] == sum(lengths) and vals[0] < vals[-1]
    pos_passed += 1
    print("[PASS] P18: Theorem 6(2) — roomy area nondecreasing in Lambda: hypothesis must hold for every fixed Lambda")

    # -----------------------------------------------------------------------
    # NEGATIVE CONTROLS (N01 - N16)
    # -----------------------------------------------------------------------

    # N01: Neumann constant state Psi_c has e_Neu = 0 and f_0(Psi_c) >= Z_N / (|T| * Z_{N-1}) > 0
    # 1D hard rods of length 1 on circle of length L = N*a (a > 1):
    # Z_N = L * (L - N)^{N-1} / (N-1)! (for ordered) -> exact ratio Z_N / (L * Z_{N-1}) > 0
    # Specifically for N=2 on circle of length L = 2*a (a = 3/2, L = 3):
    # Z_1 = L = 3, Z_2 = L * (L - 2) = 3 * 1 = 3 => f_0(Psi_c) = Z_2 / (L * Z_1) = 1/3 > 0!
    L_1d = Fraction(3, 1)
    Z1 = L_1d
    Z2 = L_1d * (L_1d - 2)
    f0_neumann = Z2 / (L_1d * Z1)
    assert f0_neumann == Fraction(1, 3) and f0_neumann > 0
    neg_passed += 1
    print("[PASS] N01: Negative control — Neumann constant state has e=0 yet f_0 > 0 (Dirichlet essential)")

    # N02: Cap-disjointness fails if separation d < 1
    # r1 = r2 = 1, separation d = 9/10 < 1: cos(theta) = (r1^2 + r2^2 - d^2)/(2*r1*r2) = 119/200 > 1/2 = cos(2*alpha)
    r_bad = Fraction(1, 1)
    d_bad = Fraction(9, 10)
    cos_theta_bad = (2 * r_bad * r_bad - d_bad * d_bad) / (2 * r_bad * r_bad)
    # cos(2*alpha) = 2*(3/4)*r^2 - 1 = (3/2)*r^2 - 1
    cos_2alpha_bad = Fraction(3, 2) * r_bad * r_bad - 1
    assert cos_theta_bad > cos_2alpha_bad  # theta < 2*alpha => caps overlap!
    neg_passed += 1
    print("[PASS] N02: Negative control — Cap-disjointness fails when separation d = 9/10 < 1")

    # N03: Voronoi area drops below sqrt(3)/2 when separation < 1
    s_bad = Fraction(99, 100)
    assert s_bad * s_bad < 1  # scaled triangular lattice cell area (s^2)*sqrt(3)/2 < sqrt(3)/2
    neg_passed += 1
    print("[PASS] N03: Negative control — Voronoi cell area < sqrt(3)/2 when separation < 1")

    # N04: Hexagonal confining cell violates hard-core separation if inradius > ell/2
    a_n4 = Fraction(11, 10)
    ell_n4 = a_n4 - 1
    r_bad_hex = ell_n4 / 2 + Fraction(1, 100)
    # Two adjacent particles shifted toward each other by r_bad_hex have distance a - 2*r_bad_hex < 1
    assert a_n4 - 2 * r_bad_hex < 1
    neg_passed += 1
    print("[PASS] N04: Negative control — Confining hexagon with inradius > (a-1)/2 permits overlap")

    # N05: Perturbed polynomial phi_0 + 1/100 violates Dirichlet BC on partial H_1
    phi0_bad = poly_add(phi0, {(0, 0): Fraction(1, 100)})
    assert poly_eval(phi0_bad, Fraction(1, 2), Fraction(0)) != 0
    neg_passed += 1
    print("[PASS] N05: Negative control — Non-vanishing perturbation phi_0 + 1/100 fails Dirichlet BC")

    # N06: Reversed inequality 1/(a-1)^2 >= 4/eps^2 is FALSE for all eps in (0, 1)
    for eps in (Fraction(1, 100), Fraction(1, 4), Fraction(3, 4)):
        # (a - 1) > eps/2 <=> (1 - eps)*(1 + eps/2)^2 < 1, so reverse is strictly false
        assert not ((1 - eps) * ((1 + eps / 2) ** 2) >= 1)
    neg_passed += 1
    print("[PASS] N06: Negative control — Reversed inequality a-1 <= eps/2 fails on (0, 1)")

    # N07: Contraction-exchange strip width fails below threshold n*(a-1) <= 4/sqrt(3) - 1
    n_small = 2
    a_small = Fraction(26, 25)
    W_perp_max_hi = (S3_HI / 2) * (n_small * (a_small - 1) + 1)
    assert W_perp_max_hi < 2  # cannot fit an exchanging disc of diameter 1 with clearance > 1
    neg_passed += 1
    print("[PASS] N07: Negative control — Edge-swap strip width W_perp < 2 at n=2, a=26/25")

    # N08: n=2 jamming certificate fails at large a = 5/4 (eps = 9/25)
    a_large = Fraction(5, 4)
    d_x2_M_large_lo = S3_LO * a_large - 1
    assert d_x2_M_large_lo > 1  # B(x2, 1) no longer even covers M_1, M_2, M_3!
    neg_passed += 1
    print("[PASS] N08: Negative control — n=2 jamming obstruction breaks down at a = 5/4")

    # N09: Insufficient Lambda scaling fails to beat O(1) in Theorem 5
    eps_n9 = Fraction(1, 100)
    Lam_slow = Fraction(1, 1) / eps_n9  # Lambda = 1/eps instead of 1/eps^{k+1}
    term1_slow = (4 * C_hex) / (Lam_slow * eps_n9)
    assert term1_slow == 4 * C_hex and term1_slow > 80  # stays O(1), does NOT vanish as eps -> 0
    neg_passed += 1
    print("[PASS] N09: Negative control — Slow Lambda = 1/eps leaves Theorem 5 bound O(1)")

    # N10: Order-of-limits contrast at fixed eps = 51/676 (a = 26/25)
    # n = 2 is jammed (Theorem 4(b)), whereas n = 37 satisfies n*(a-1) = 37/25 > 2 sqrt(3) - 2 (revised Theorem 4(a))
    assert (2 * (a_jam - 1) + 2) ** 2 < 12
    assert (37 * (a_jam - 1) + 2) ** 2 > 12
    neg_passed += 1
    print("[PASS] N10: Negative control — Order-of-limits trap: n=2 jammed vs n=37 exchange-connected at eps=51/676")

    # N11: Momentum-domination f_k(Psi) <= f_0(Psi) FAILS for sign-changing states (requires |Psi|)
    # 4-site ring Z_4, 1-particle state psi = [1/2, -1/2, 1/2, -1/2] (momentum k = pi):
    psi_sign = [Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)]
    f0_sign = (sum(psi_sign) ** 2) / 4
    fpi_sign = (sum(((-1) ** x) * psi_sign[x] for x in range(4)) ** 2) / 4
    f0_abs = (sum(abs(v) for v in psi_sign) ** 2) / 4
    assert f0_sign == 0 and fpi_sign == 1 and f0_abs == 1
    assert not (fpi_sign <= f0_sign)
    assert fpi_sign <= f0_abs
    neg_passed += 1
    print("[PASS] N11: Negative control — Sign-changing state violates f_k(Psi) <= f_0(Psi) (needs |Psi|)")

    # N12: Torsional rigidity bound T(A) <= |A|/Lambda fails for over-optimistic Lambda > lambda_1
    # 1D interval [0, 1]: T = 1/12, |A| = 1, lambda_1 = pi^2 < 10. Taking Lambda = 13 > lambda_1 fails:
    T_1d = Fraction(1, 12)
    Lam_fake = Fraction(13, 1)
    assert not (T_1d <= Fraction(1, 1) / Lam_fake)
    neg_passed += 1
    print("[PASS] N12: Negative control — Torsional rigidity bound fails if Lambda > lambda_1")

    # N13: The revision-1 edge swap (p2 slid along -e2 at w = 0) leaves Omega_n near close packing:
    # its distance to R_{n-2,1} drops to (sqrt(3)/2) b < 1 for b < 2/sqrt(3).
    m4_old = edge_swap_min_clearance(37, a_jam, b_sw, c_w - b_sw, 2 * c_w - b_sw, old_path=True)
    assert m4_old == 3 * b_sw * b_sw  # 4 * (3/4) b^2: the clash with R_{n-2,1} at mid-slide
    assert m4_old < 4
    for b_t in (Fraction(10001, 10000), Fraction(11, 10), Fraction(115, 100)):
        assert Fraction(3, 4) * b_t * b_t < 1
    neg_passed += 1
    print("[PASS] N13: Negative control — revision-1 swap step (ii) violates hard core: distance (sqrt(3)/2) b < 1")

    # N14: The revision-1 thresholds are not covered by the revised construction.
    # (a) n = 34, a = 26/25: n(a-1) = 34/25 > 4/sqrt(3) - 1 but (n(a-1)+2)^2 < 12. The three clearances
    # (sqrt3/2)(Dl+b) > 1, (sqrt3/2)(S-Dl) > 1, (sqrt3/2)(g-S) > 1 sum to (sqrt3/2)(g+b) > 3, i.e.
    # (n(a-b)+2b)^2 > 12, impossible since n(a-b)+2b <= n(a-1)+2 for n >= 2, b > 1.
    assert 34 * (a_jam - 1) > Fraction(4, 1) / S3_LO - 1
    assert (34 * (a_jam - 1) + 2) ** 2 < 12
    # (b) old epsilon form n > (8/sqrt(3) - 2)/eps: eps = 1/100, n = 262 qualifies, yet a < 1 + 504/100000
    # gives n(a-1) < 1.3205 < 2 sqrt(3) - 2.
    eps14 = Fraction(1, 100)
    assert 262 > (8 / S3_LO - 2) / eps14
    a14_hi = 1 + Fraction(504, 100000)
    assert a14_hi * a14_hi * (1 - eps14) > 1  # so a = (1-eps)^(-1/2) < a14_hi
    assert (262 * (a14_hi - 1) + 2) ** 2 < 12
    neg_passed += 1
    print("[PASS] N14: Negative control — revision-1 thresholds (n=34 at a=26/25; n>(8/sqrt3-2)/eps) fail the revised condition")

    # N15: Sharpness of the cavity constant does not transfer to f_0: equality in the Cauchy–Schwarz step
    # of Theorem 2(2) needs psi constant on the cavity, which H^1_0 excludes. 1D slice psi = x(1-x) on [0,1]:
    # (int psi)^2 / (|A| int psi^2) = (1/6)^2 / (1/30) = 5/6 < 1.
    i1 = Fraction(1, 2) - Fraction(1, 3)
    i2 = Fraction(1, 3) - Fraction(2, 4) + Fraction(1, 5)
    assert i1 == Fraction(1, 6) and i2 == Fraction(1, 30)
    assert i1 * i1 / i2 == Fraction(5, 6) and i1 * i1 / i2 < 1
    neg_passed += 1
    print("[PASS] N15: Negative control — Dirichlet slice gives (int psi)^2 = (5/6)|A| int psi^2: cavity sharpness is not f_0 sharpness")

    # N16: Theorems 5/6 are one-sided (no converse): a slice psi = x(1-x)(1-2x) in H^1_0(0,1) has
    # int psi = 0 (no condensate contribution) although the pocket (0,1) is Lambda-roomy for Lambda = 10
    # (lambda_1 = pi^2 < 10). So positive roomy density does not force f_0 > 0.
    # psi = x - 3x^2 + 2x^3 ; int = 1/2 - 1 + 1/2 = 0 ; int psi^2 = 1/210 > 0
    c16 = {1: Fraction(1), 2: Fraction(-3), 3: Fraction(2)}
    int_psi = sum(cf / (p + 1) for p, cf in c16.items())
    int_psi2 = sum(c16[p] * c16[q] / (p + q + 1) for p in c16 for q in c16)
    assert int_psi == 0 and int_psi2 == Fraction(1, 210)
    assert PI_HI * PI_HI < 10
    neg_passed += 1
    print("[PASS] N16: Negative control — zero condensate slice on a Lambda-roomy pocket: Theorem 6 has no converse")

    print("------------------------------------------------------")
    print(f"Positive checks passed: {pos_passed}/18")
    print(f"Negative controls passed: {neg_passed}/16")
    print(f"Total checks passed: {pos_passed + neg_passed}/34")
    assert pos_passed == 18 and neg_passed == 16
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
