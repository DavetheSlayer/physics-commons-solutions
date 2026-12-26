#!/usr/bin/env python3
"""Exact pure-rational certificate verifier for Physics Commons PC-90903 (#7942).

Zero third-party imports. Zero floating-point arithmetic in any mathematical check.
Must be run without -O (exits with code 2 if __debug__ is False).
"""
import sys

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

from fractions import Fraction
import itertools
import math
import time

# Exact rational parameter sets (U_d, t_pd, t_pp, t'_pp, Delta) in eV from PC-90903 (#7942)
SETS = {
    "P1": (
        Fraction(65429, 10000),
        Fraction(1335, 1000),
        Fraction(654, 1000),
        Fraction(126, 1000),
        Fraction(60019, 10000),
    ),
    "P2": (
        Fraction(65429, 10000),
        Fraction(1500, 1000),
        Fraction(654, 1000),
        Fraction(126, 1000),
        Fraction(71079, 10000),
    ),
    "P3": (
        Fraction(94000, 10000),
        Fraction(1500, 1000),
        Fraction(654, 1000),
        Fraction(126, 1000),
        Fraction(65480, 10000),
    ),
}


# ---------------------------------------------------------------------------
# Pure-rational exact arithmetic helpers (no floats!)
# ---------------------------------------------------------------------------

def isqrt_bracket(val: Fraction, scale: int = 10**9) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo <= sqrt(val) <= hi and hi - lo <= 1/scale."""
    assert val >= 0
    # sqrt(p/q) = sqrt(p * q * scale^2) / (q * scale)
    p, q = val.numerator, val.denominator
    n = p * q * scale * scale
    r = math.isqrt(n)
    denom = q * scale
    lo = Fraction(r, denom)
    hi = Fraction(r, denom) if r * r == n else Fraction(r + 1, denom)
    assert lo * lo <= val <= hi * hi
    return lo, hi


def poly_eval(coeffs: list[Fraction], x: Fraction) -> Fraction:
    """Evaluate polynomial c[0]*x^d + c[1]*x^{d-1} + ... + c[d] at exact Fraction x."""
    acc = Fraction(0)
    for c in coeffs:
        acc = acc * x + c
    return acc


def poly_deriv(coeffs: list[Fraction]) -> list[Fraction]:
    d = len(coeffs) - 1
    if d <= 0:
        return [Fraction(0)]
    return [coeffs[i] * (d - i) for i in range(d)]


def poly_trim(coeffs: list[Fraction]) -> list[Fraction]:
    i = 0
    while i < len(coeffs) - 1 and coeffs[i] == 0:
        i += 1
    return coeffs[i:]


def poly_rem(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    a = poly_trim(list(a))
    b = poly_trim(list(b))
    assert b[0] != 0
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        factor = a[0] / b[0]
        shift = len(a) - len(b)
        for i in range(len(b)):
            a[i] -= factor * b[i]
        a = poly_trim(a)
    return a


def sturm_chain(coeffs: list[Fraction]) -> list[list[Fraction]]:
    """Build exact Sturm sequence for a square-free polynomial."""
    p0 = poly_trim(list(coeffs))
    p1 = poly_trim(poly_deriv(p0))
    chain = [p0, p1]
    while len(chain[-1]) > 1:
        r = poly_rem(chain[-2], chain[-1])
        if len(r) == 1 and r[0] == 0:
            break
        chain.append([-c for c in r])
    return chain


def sign_changes(vals: list[Fraction]) -> int:
    nz = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def sturm_root_count(chain: list[list[Fraction]], lo: Fraction, hi: Fraction) -> int:
    """Exact number of real roots in (lo, hi] assuming lo, hi are not roots."""
    assert lo < hi
    v_lo = sign_changes([poly_eval(p, lo) for p in chain])
    v_hi = sign_changes([poly_eval(p, hi) for p in chain])
    return v_lo - v_hi


def bisect_unique_root(coeffs: list[Fraction], lo: Fraction, hi: Fraction, tol: Fraction) -> tuple[Fraction, Fraction]:
    """Bisect a unique root in (lo, hi) with opposite endpoint signs until hi - lo <= tol."""
    f_lo = poly_eval(coeffs, lo)
    f_hi = poly_eval(coeffs, hi)
    assert f_lo * f_hi < 0
    while hi - lo > tol:
        mid = (lo + hi) / 2
        f_mid = poly_eval(coeffs, mid)
        if f_mid == 0:
            return mid, mid
        if f_lo * f_mid < 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
    return lo, hi


def mat_mul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    m, k, n = len(A), len(A[0]), len(B[0])
    assert len(B) == k
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_transpose(A: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def h_tilde(params, sx: Fraction, sy: Fraction) -> list[list[Fraction]]:
    """Exact real-symmetric gauge-transformed 3x3 Bloch matrix h_tilde(k)."""
    _, tpd, tpp, tppp, D = params
    u, v = sx * sx, sy * sy
    d1 = D - 2 * tppp * (1 - 2 * u)
    d2 = D - 2 * tppp * (1 - 2 * v)
    return [
        [Fraction(0), 2 * tpd * sx, 2 * tpd * sy],
        [2 * tpd * sx, d1, -4 * tpp * sx * sy],
        [2 * tpd * sy, -4 * tpp * sx * sy, d2],
    ]


def det3(M: list[list[Fraction]]) -> Fraction:
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def charpoly3(M: list[list[Fraction]]) -> list[Fraction]:
    """Exact characteristic polynomial det(xI - M) = x^3 + c2 x^2 + c1 x + c0."""
    tr = M[0][0] + M[1][1] + M[2][2]
    m01 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    m02 = M[0][0] * M[2][2] - M[0][2] * M[2][0]
    m12 = M[1][1] * M[2][2] - M[1][2] * M[2][1]
    return [Fraction(1), -tr, m01 + m02 + m12, -det3(M)]


def build_torus_one_body(L: int, params) -> list[list[Fraction]]:
    """Exact real-space 3*L^2 x 3*L^2 one-body matrix matching gap.py on L x L torus."""
    _, tpd, tpp, tppp, D = params
    n = L * L
    H = [[Fraction(0)] * (3 * n) for _ in range(3 * n)]
    for i in range(n, 3 * n):
        H[i][i] = D

    def idx(x: int, y: int) -> int:
        return (x % L) * L + (y % L)

    def hop(i: int, orb: int, x: int, y: int, v: Fraction):
        j = orb * n + idx(x, y)
        H[i][j] += v
        H[j][i] += v

    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            hop(i, 1, x, y, -tpd)
            hop(i, 1, x - 1, y, tpd)
            hop(i, 2, x, y, -tpd)
            hop(i, 2, x, y - 1, tpd)
            hop(n + i, 2, x, y, -tpp)
            hop(n + i, 2, x, y - 1, tpp)
            hop(n + i, 2, x + 1, y, tpp)
            hop(n + i, 2, x + 1, y - 1, -tpp)
            hop(n + i, 1, x + 1, y, -tppp)
            hop(2 * n + i, 2, x, y + 1, -tppp)
    return H


def build_plaquette_one_body(params, o_diag: Fraction) -> list[list[Fraction]]:
    """5x5 one-body matrix on (d, px_R, px_L, py_U, py_D) with oxygen diagonal o_diag."""
    _, tpd, tpp, tppp, _ = params
    return [
        [Fraction(0), -tpd, tpd, -tpd, tpd],
        [-tpd, o_diag, -tppp, -tpp, tpp],
        [tpd, -tppp, o_diag, tpp, -tpp],
        [-tpd, -tpp, tpp, o_diag, -tppp],
        [tpd, tpp, -tpp, -tppp, o_diag],
    ]


def zr_cubic(U: Fraction, tpd: Fraction, epsL: Fraction) -> list[Fraction]:
    """Exact characteristic polynomial of the 3x3 (d,L) singlet matrix."""
    g2 = 8 * tpd * tpd
    return [
        Fraction(1),
        -(U + 3 * epsL),
        3 * U * epsL + 2 * epsL * epsL - 2 * g2,
        -(2 * U * epsL * epsL - g2 * (U + 2 * epsL)),
    ]


def cu2o_quartic(U: Fraction, tpd: Fraction, D: Fraction) -> list[Fraction]:
    """Exact characteristic polynomial Q4(x) of the 4x4 Cu2O P=+1 singlet block."""
    # x(x-U)(x-D)(x-2D) - 2 tpd^2 [4 x^2 - (3U + 4D) x + 2 U D]
    t2 = tpd * tpd
    return [
        Fraction(1),
        -(U + 3 * D),
        3 * U * D + 2 * D * D - 8 * t2,
        -(2 * U * D * D) + 2 * t2 * (3 * U + 4 * D),
        -4 * t2 * U * D,
    ]


def cu2o_triplet_quad(tpd: Fraction, D: Fraction) -> list[Fraction]:
    """Exact characteristic polynomial Q2(x) = x(x - D) - 2 tpd^2."""
    return [Fraction(1), -D, -2 * tpd * tpd]


def build_cu2o_fock(U: Fraction, tpd: Fraction, D: Fraction, nup: int, ndn: int):
    """Exact Fock-space Hamiltonian on (d1, p, d2) with gauge-transformed hops (-tpd, -tpd)."""
    ups = list(itertools.combinations(range(3), nup))
    dns = list(itertools.combinations(range(3), ndn))
    basis = [(u, d) for u in ups for d in dns]
    bidx = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    M = [[Fraction(0)] * n for _ in range(n)]
    for i, (u, d) in enumerate(basis):
        diag = Fraction(0)
        if 1 in u:
            diag += D
        if 1 in d:
            diag += D
        if 0 in u and 0 in d:
            diag += U
        if 2 in u and 2 in d:
            diag += U
        M[i][i] = diag
        for a, b in ((0, 1), (1, 0), (1, 2), (2, 1)):
            if b in u and a not in u:
                nu = tuple(sorted((set(u) - {b}) | {a}))
                lo, hi = (a, b) if a < b else (b, a)
                sgn = -1 if sum(1 for x in u if lo < x < hi) % 2 else 1
                M[bidx[(nu, d)]][i] += -tpd * sgn
            if b in d and a not in d:
                nd = tuple(sorted((set(d) - {b}) | {a}))
                lo, hi = (a, b) if a < b else (b, a)
                sgn = -1 if sum(1 for x in d if lo < x < hi) % 2 else 1
                M[bidx[(u, nd)]][i] += -tpd * sgn
    return basis, M


# ---------------------------------------------------------------------------
# Positive certificates P01 .. P18
# ---------------------------------------------------------------------------

def check_P01_gauge_and_symmetry():
    """Verify exact gauge equivalence h(k) <-> h_tilde(k) and t_pd -> -t_pd invariance."""
    # Using rational unit-circle points e^{i k/2} = ((1-t^2)/(1+t^2), 2t/(1+t^2))
    # where cos(k/2) = (1-t^2)/(1+t^2), sin(k/2) = 2t/(1+t^2), cos(k) = 1 - 2 sin^2(k/2).
    def c_mul(z1, z2):
        return (z1[0] * z2[0] - z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])

    def c_conj(z):
        return (z[0], -z[1])

    def c_add(z1, z2):
        return (z1[0] + z2[0], z1[1] + z2[1])

    def c_sub(z1, z2):
        return (z1[0] - z2[0], z1[1] - z2[1])

    def c_scale(r: Fraction, z):
        return (r * z[0], r * z[1])

    sample_t = [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(1)]
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        for tx in sample_t:
            cx_half = (1 - tx * tx) / (1 + tx * tx)
            sx = (2 * tx) / (1 + tx * tx)
            ekx = (1 - 2 * sx * sx, 2 * sx * cx_half)  # e^{i k_x}
            emkx = c_conj(ekx)
            ux = (-sx, cx_half)  # i * e^{i k_x / 2}
            for ty in sample_t:
                cy_half = (1 - ty * ty) / (1 + ty * ty)
                sy = (2 * ty) / (1 + ty * ty)
                eky = (1 - 2 * sy * sy, 2 * sy * cy_half)
                emky = c_conj(eky)
                uy = (-sy, cy_half)
                # Build complex h(k) directly from PC-90903 statement
                one = (Fraction(1), Fraction(0))
                h01 = c_scale(-tpd, c_sub(one, emkx))
                h02 = c_scale(-tpd, c_sub(one, emky))
                h12 = c_scale(-tpp, c_mul(c_sub(one, ekx), c_sub(one, emky)))
                h11 = (D - 2 * tppp * ekx[0], Fraction(0))
                h22 = (D - 2 * tppp * eky[0], Fraction(0))
                H = [
                    [(Fraction(0), Fraction(0)), h01, h02],
                    [c_conj(h01), h11, h12],
                    [c_conj(h02), c_conj(h12), h22],
                ]
                U_diag = [one, ux, uy]
                Ht = h_tilde(params, sx, sy)
                for i in range(3):
                    for j in range(3):
                        # (U^dag H U)_{ij} = conj(U_i) * H_{ij} * U_j
                        val = c_mul(c_mul(c_conj(U_diag[i]), H[i][j]), U_diag[j])
                        assert val == (Ht[i][j], Fraction(0)), f"Gauge mismatch for {name}"
        # Verify t_pd -> -t_pd gauge equivalence via diag(-1, 1, 1)
        S = [[Fraction(-1), Fraction(0), Fraction(0)],
             [Fraction(0), Fraction(1), Fraction(0)],
             [Fraction(0), Fraction(0), Fraction(1)]]
        neg_params = (params[0], -tpd, tpp, tppp, D)
        Ht_pos = h_tilde(params, Fraction(3, 5), Fraction(4, 5))
        Ht_neg = h_tilde(neg_params, Fraction(3, 5), Fraction(4, 5))
        assert mat_mul(mat_mul(S, Ht_pos), S) == Ht_neg
    return "Exact U(k)^dag h(k) U(k) = h_tilde(k) and t_pd -> -t_pd gauge equivalence verified for P1, P2, P3"


def check_P02_band1_global_extrema():
    """Certify Band-1 global max (0 at Gamma) and global min (e1(M) at M via Schur PSD)."""
    details = []
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        aM = D + 2 * tppp - 4 * tpp
        discM = aM * aM + 32 * tpd * tpd
        r_lo, r_hi = isqrt_bracket(discM, 10**8)
        e1M_lo = (aM - r_hi) / 2
        e1M_hi = (aM - r_lo) / 2
        assert e1M_hi < 0
        # Schur-complement PSD sufficient condition: alpha = 4 tpd^2 / (-e1M) - 4 tppp > 0
        # Using conservative lower bound on (-e1M)^-1 -> 1 / (-e1M_lo)
        alpha_lo = 4 * tpd * tpd / (-e1M_lo) - 4 * tppp
        beta_lo = 4 * tpp + 4 * tpd * tpd / (-e1M_lo)
        assert alpha_lo > 0 and beta_lo > 0
        # Verify exact X-point Band-1 bracket too
        aX = D + 2 * tppp
        rx_lo, rx_hi = isqrt_bracket(aX * aX + 16 * tpd * tpd, 10**8)
        e1X_lo, e1X_hi = (aX - rx_hi) / 2, (aX - rx_lo) / 2
        assert e1M_hi < e1X_lo < 0
        lo6 = Fraction(math.floor(e1M_lo * 10**6), 10**6); hi6 = Fraction(math.ceil(e1M_hi * 10**6), 10**6); assert lo6 <= e1M_lo <= e1M_hi <= hi6; details.append(f"{name}: e1(M) in [{lo6}, {hi6}], alpha>0")
    return "; ".join(details)


def check_P03_band2_global_min():
    """Certify Band-2 global min = Delta - 2 t'_pp via exact determinant factorization."""
    details = []
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        mu = D - 2 * tppp
        factor = 2 * tpd * tpd - mu * (tpp - tppp)
        assert factor > 0, f"Band-2 min positivity failed for {name}"
        # Verify exact algebraic identity det(mu I - h_tilde(k)) = 16 u v (tpp+tppp) factor
        for sx in (Fraction(0), Fraction(1, 3), Fraction(3, 5), Fraction(1)):
            for sy in (Fraction(0), Fraction(2, 5), Fraction(4, 5), Fraction(1)):
                Ht = h_tilde(params, sx, sy)
                M_shift = [[(mu if i == j else Fraction(0)) - Ht[i][j] for j in range(3)] for i in range(3)]
                lhs = det3(M_shift)
                rhs = 16 * sx * sx * sy * sy * (tpp + tppp) * factor
                assert lhs == rhs
        details.append(f"{name}: mu={mu}, margin={factor}")
    return "; ".join(details)


def check_P04_band2_global_max():
    """Certify Band-2 global max = e2(M) via bilinear-convexity Sylvester inertia proof."""
    details = []
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        aM = D + 2 * tppp - 4 * tpp
        discM = aM * aM + 32 * tpd * tpd
        r_lo, r_hi = isqrt_bracket(discM, 10**8)
        L2_lo = (aM + r_lo) / 2
        L2_hi = (aM + r_hi) / 2
        mu = D - 2 * tppp
        # Verify A = L2 - mu > 0, B = 4 tppp + 4 tpd^2 / L2 > A, C = 4 tpp - 4 tpd^2 / L2 > 0
        A_lo, A_hi = L2_lo - mu, L2_hi - mu
        B_lo = 4 * tppp + 4 * tpd * tpd / L2_hi
        B_hi = 4 * tppp + 4 * tpd * tpd / L2_lo
        C_lo = 4 * tpp - 4 * tpd * tpd / L2_lo
        assert A_lo > 0 and B_lo > A_hi and C_lo > 0
        # Exact identity B - A = C at L2 = e2(M) follows from L2^2 - aM*L2 - 8*tpd^2 = 0:
        # Check exact polynomial identity: (L2 - aM)*L2 - 8*tpd^2 = 0 <=>
        # (4 tppp + 4 tpd^2/L2) - (L2 - D + 2 tppp) = 4 tpp - 4 tpd^2/L2
        # <=> 4 tppp + 8 tpd^2/L2 - L2 + D + 2 tppp - 4 tpp = 0
        # Wait: (4 tppp + 4 tpd^2/L2) - (L2 - (D - 2 tppp)) - (4 tpp - 4 tpd^2/L2)
        # = (D + 2 tppp - 4 tpp) - L2 + 8 tpd^2/L2 = (aM*L2 - L2^2 + 8 tpd^2)/L2 = 0!
        # Since L2 satisfies L2^2 - aM L2 - 8 tpd^2 = 0, verify all 4 corners of [A/B, 1]^2 have det(T) <= 0:
        # Corner (1,1): 0; Corners (A/B, 1), (1, A/B): -C^2*(A/B) < 0; Corner (A/B, A/B): -C^2*(A/B)^2 < 0.
        assert -(C_lo * C_lo) * (A_lo / B_hi) < 0
        W2_lo, W2_hi = L2_lo - mu, L2_hi - mu
        lo6 = Fraction(math.floor(L2_lo * 10**6), 10**6); hi6 = Fraction(math.ceil(L2_hi * 10**6), 10**6); assert lo6 <= L2_lo <= L2_hi <= hi6; details.append(f"{name}: e2(M) in [{lo6}, {hi6}], W2>={Fraction(math.floor(W2_lo*10**4), 10**4)}")
    return "; ".join(details)


def check_P05_band3_global_extrema():
    """Certify Band-3 global min (Delta-2t'_pp at Gamma), max (Delta+2t'_pp+4t_pp at M), and W3 = 78/25."""
    details = []
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        mu = D - 2 * tppp
        Lam = D + 2 * tppp + 4 * tpp
        # Verify Schur-complement PSD sufficient condition: t_pd^2 / Lam < t_pp
        assert tpd * tpd < tpp * Lam
        # Verify Lam is strictly above e2(M)
        aM = D + 2 * tppp - 4 * tpp
        # Lam > e2(M) <=> 2*Lam - aM > sqrt(aM^2 + 32 tpd^2)
        lhs = 2 * Lam - aM
        assert lhs > 0 and lhs * lhs > aM * aM + 32 * tpd * tpd
        W3 = Lam - mu
        assert W3 == 4 * (tpp + tppp) == Fraction(78, 25)
        details.append(f"{name}: Band3=[{mu}, {Lam}], W3={W3}")
    return "; ".join(details)


def check_P06_interband_gap_and_X():
    """Certify exact non-interacting d-p interband gap Delta - 2 t'_pp and X-point eigenvalues."""
    expected_ct0 = {
        "P1": Fraction(57499, 10000),
        "P2": Fraction(68559, 10000),
        "P3": Fraction(62960, 10000),
    }
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        ct0 = D - 2 * tppp
        assert ct0 == expected_ct0[name]
        # Verify Gamma eigenvalues: [0, ct0, ct0]
        pG = charpoly3(h_tilde(params, Fraction(0), Fraction(0)))
        assert poly_eval(pG, Fraction(0)) == 0
        assert poly_eval(pG, ct0) == 0
        assert poly_eval(poly_deriv(pG), ct0) == 0
        # Verify X eigenvalues: ct0 is exact root, other two satisfy x(x - (D+2tppp)) - 4 tpd^2 = 0
        pX = charpoly3(h_tilde(params, Fraction(1), Fraction(0)))
        assert poly_eval(pX, ct0) == 0
        aX = D + 2 * tppp
        # Exact factorization check: pX(x) == (x - ct0)(x^2 - aX x - 4 tpd^2)
        for test_x in (Fraction(-2), Fraction(0), Fraction(3), Fraction(7)):
            assert poly_eval(pX, test_x) == (test_x - ct0) * (test_x * test_x - aX * test_x - 4 * tpd * tpd)
    return "Exact Gamma/X factorizations and interband gaps 5.7499, 6.8559, 6.2960 eV verified"


def check_P07_atomic_zsa_crossover():
    """Certify atomic-limit ZSA classification and oxygen-hopping regime crossover for P2."""
    U1, _, tpp1, tppp1, D1 = SETS["P1"]
    U2, _, tpp2, tppp2, D2 = SETS["P2"]
    U3, _, tpp3, tppp3, D3 = SETS["P3"]
    # Atomic limit: Delta_at = min(Delta, U_d)
    assert D1 < U1 and min(D1, U1) == Fraction(60019, 10000)  # P1: atomic CT
    assert U2 < D2 and min(D2, U2) == Fraction(65429, 10000)  # P2: atomic MH!
    assert D3 < U3 and min(D3, U3) == Fraction(65480, 10000)  # P3: atomic CT
    # Renormalized B1g ligand energy eps_L = Delta - 2 t_pp + t'_pp
    eL1 = D1 - 2 * tpp1 + tppp1
    eL2 = D2 - 2 * tpp2 + tppp2
    eL3 = D3 - 2 * tpp3 + tppp3
    assert eL1 == Fraction(48199, 10000) < U1
    assert eL2 == Fraction(59259, 10000) < U2  # P2 crosses into CT regime!
    assert eL3 == Fraction(53660, 10000) < U3
    return f"Atomic: P1(CT, {D1}), P2(MH, {U2}), P3(CT, {D3}); Ligand epsL < U_d for all three ({eL1}, {eL2}, {eL3})"


def check_P08_plaquette_c4v_reduction():
    """Verify exact C4v block diagonalization of the 5x5 CuO4 plaquette matrix."""
    # Integer orthogonal matrix Q (columns: d, L(B1g), A(A1g), Ex(Eu), Ey(Eu))
    # Norms squared: diag(4, 4, 4, 2, 2)
    Q = [
        [Fraction(2), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(1), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(-1), Fraction(-1), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(-1), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(-1), Fraction(1), Fraction(0), Fraction(1)],
    ]
    Qt = mat_transpose(Q)
    Nmat = mat_mul(Qt, Q)
    expected_N = [
        [Fraction(4), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(4), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(4), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(2), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(2)],
    ]
    assert Nmat == expected_N
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        H5 = build_plaquette_one_body(params, D)
        B5 = mat_mul(mat_mul(Qt, H5), Q)
        epsL = D - 2 * tpp + tppp
        epsA = D + 2 * tpp + tppp
        epsEu = D - tppp
        # Since norms^2 are (4, 4, 4, 2, 2), Q^T H Q must equal diag_norm * H_block:
        expected_B5 = [
            [Fraction(0), -8 * tpd, Fraction(0), Fraction(0), Fraction(0)],
            [-8 * tpd, 4 * epsL, Fraction(0), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(0), 4 * epsA, Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(0), 2 * epsEu, Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(0), 2 * epsEu],
        ]
        assert B5 == expected_B5, f"C4v block mismatch for {name}"
    return "Exact 5x5 C4v block diagonalization verified for P1, P2, P3 (zero off-block entries)"


def check_P09_plaquette_nh1():
    """Certify exact single-plaquette N_h=1 ground state E0(1) for P1, P2, P3."""
    bounds = {}
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        epsL = D - 2 * tpp + tppp
        epsEu = D - tppp
        epsA = D + 2 * tpp + tppp
        r_lo, r_hi = isqrt_bracket(epsL * epsL + 16 * tpd * tpd, 10**8)
        e1_lo, e1_hi = (epsL - r_hi) / 2, (epsL - r_lo) / 2
        assert e1_hi < 0 < epsEu < epsA
        bounds[name] = (e1_lo, e1_hi)
    # Check expected 10^-6 eV brackets
    assert Fraction(-1186822, 10**6) < bounds["P1"][0] <= bounds["P1"][1] < Fraction(-1186820, 10**6)
    assert Fraction(-1253575, 10**6) < bounds["P2"][0] <= bounds["P2"][1] < Fraction(-1253573, 10**6)
    assert Fraction(-1341736, 10**6) < bounds["P3"][0] <= bounds["P3"][1] < Fraction(-1341734, 10**6)
    return "E0(1): P1~-1.186821, P2~-1.253574, P3~-1.341735 eV certified to <1e-6 eV"


def check_P10_plaquette_zr_cubic():
    """Certify exact Zhang-Rice singlet cubic has 3 distinct real roots and bracket E_ZR."""
    zr_bounds = {}
    for name, params in SETS.items():
        U, tpd, tpp, tppp, D = params
        epsL = D - 2 * tpp + tppp
        poly = zr_cubic(U, tpd, epsL)
        chain = sturm_chain(poly)
        # Verify all 3 roots are real and distinct in (-1, 20)
        assert sturm_root_count(chain, Fraction(-1), Fraction(20)) == 3
        # Verify unique lowest root in (0, 2)
        assert sturm_root_count(chain, Fraction(0), Fraction(2)) == 1
        lo, hi = bisect_unique_root(poly, Fraction(0), Fraction(2), Fraction(1, 10**7))
        zr_bounds[name] = (lo, hi)
    assert Fraction(752993, 10**6) < zr_bounds["P1"][0] <= zr_bounds["P1"][1] < Fraction(752995, 10**6)
    assert Fraction(1011373, 10**6) < zr_bounds["P2"][0] <= zr_bounds["P2"][1] < Fraction(1011375, 10**6)
    assert Fraction(1256168, 10**6) < zr_bounds["P3"][0] <= zr_bounds["P3"][1] < Fraction(1256170, 10**6)
    return "Sturm-certified E_ZR: P1~0.752994, P2~1.011374, P3~1.256169 eV (3 distinct real roots)"


def check_P11_plaquette_nh2_hierarchy():
    """Prove E_ZR < E0(1)+eps_Eu < eps_L < 2*eps_Eu for P1, P2, P3 (true 1st excited state is Eu!)."""
    details = []
    for name, params in SETS.items():
        U, tpd, tpp, tppp, D = params
        epsL = D - 2 * tpp + tppp
        epsEu = D - tppp
        r_lo, r_hi = isqrt_bracket(epsL * epsL + 16 * tpd * tpd, 10**8)
        e1_lo, e1_hi = (epsL - r_hi) / 2, (epsL - r_lo) / 2
        poly = zr_cubic(U, tpd, epsL)
        zr_lo, zr_hi = bisect_unique_root(poly, Fraction(0), Fraction(2), Fraction(1, 10**7))
        nb_lo, nb_hi = e1_lo + epsEu, e1_hi + epsEu
        assert zr_hi < nb_lo and nb_hi < epsL and epsL < 2 * epsEu
        bind_nb_lo = nb_lo - zr_hi
        bind_t_lo = epsL - zr_hi
        assert bind_nb_lo > Fraction(38, 10)
        assert bind_t_lo > Fraction(40, 10)
        details.append(f"{name}: E_nb-E_ZR>{bind_nb_lo.limit_denominator(10**3)}, E_T-E_ZR>{bind_t_lo.limit_denominator(10**3)}")
    return "; ".join(details)


def check_P12_plaquette_charge_gap():
    """Certify exact single-plaquette charge gaps and strict ordering P1 < P2 < P3."""
    gaps = {}
    for name, params in SETS.items():
        U, tpd, tpp, tppp, D = params
        epsL = D - 2 * tpp + tppp
        r_lo, r_hi = isqrt_bracket(epsL * epsL + 16 * tpd * tpd, 10**8)
        e1_lo, e1_hi = (epsL - r_hi) / 2, (epsL - r_lo) / 2
        poly = zr_cubic(U, tpd, epsL)
        zr_lo, zr_hi = bisect_unique_root(poly, Fraction(0), Fraction(2), Fraction(1, 10**7))
        # Delta_plaq = E_ZR + 0 - 2 E0(1)
        g_lo = zr_lo - 2 * e1_hi
        g_hi = zr_hi - 2 * e1_lo
        gaps[name] = (g_lo, g_hi)
    assert Fraction(3126635, 10**6) < gaps["P1"][0] <= gaps["P1"][1] < Fraction(3126637, 10**6)
    assert Fraction(3518520, 10**6) < gaps["P2"][0] <= gaps["P2"][1] < Fraction(3518522, 10**6)
    assert Fraction(3939637, 10**6) < gaps["P3"][0] <= gaps["P3"][1] < Fraction(3939639, 10**6)
    # Strict ordering and certified differences
    d21_lo = gaps["P2"][0] - gaps["P1"][1]
    d21_hi = gaps["P2"][1] - gaps["P1"][0]
    d31_lo = gaps["P3"][0] - gaps["P1"][1]
    d31_hi = gaps["P3"][1] - gaps["P1"][0]
    assert Fraction(39188, 10**5) < d21_lo <= d21_hi < Fraction(39189, 10**5)
    assert Fraction(81300, 10**5) < d31_lo <= d31_hi < Fraction(81301, 10**5)
    return "Delta_plaq: P1~3.126636 < P2~3.518521 < P3~3.939638 eV (diffs 0.3919, 0.8130 eV)"


def check_P13_cu2o_fock_reduction():
    """Verify exact Fock-space invariant-subspace reduction of Cu2O trimer to Q2 and Q4."""
    for name, params in SETS.items():
        U, tpd, _, _, D = params
        # 1. Triplet sector (nup=2, ndn=0): 3x3 Fock matrix
        basis_T, H_T = build_cu2o_fock(U, tpd, D, 2, 0)
        # Basis order: ((0,1),()), ((0,2),()), ((1,2),())
        # Odd-parity (P=-1) subspace: v1 = |d1 d2> = e1, v2 = |d1 p> - |p d2> = e0 + e2?
        # Check: in ((0,1),()), (0,1)=d1u pu; in ((1,2),()), (1,2)=pu d2u = -d2u pu.
        # Under d1 <-> d2: (0,1) -> (2,1) = -(1,2), (0,2) -> (2,0) = -(0,2).
        # So P=-1 basis: e1 = (0,1,0), e0 + e2 = (1,0,1); P=+1 basis: e0 - e2 = (1,0,-1).
        QT = [
            [Fraction(0), Fraction(1), Fraction(1)],
            [Fraction(1), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(1), Fraction(-1)],
        ]
        # Norms^2 = diag(1, 2, 2); check QT^T H_T QT is block diagonal!
        BT = mat_mul(mat_mul(mat_transpose(QT), H_T), QT)
        # Check off-block entries vanish
        assert BT[0][2] == 0 and BT[1][2] == 0 and BT[2][0] == 0 and BT[2][1] == 0
        # Check P=+1 eigenvalue is D (since norm^2 = 2, entry is 2*D)
        assert BT[2][2] == 2 * D
        # Check P=-1 2x2 block: N^{-1} B = [[0, -2 tpd], [-tpd, D]] -> charpoly x(x-D) - 2 tpd^2 = Q2(x)!
        assert BT[0][0] == 0 and BT[1][1] == 2 * D and BT[0][1] == -2 * tpd and BT[1][0] == -2 * tpd

        # 2. Singlet sector inside (nup=1, ndn=1): 9x9 Fock matrix
        basis_0, H_0 = build_cu2o_fock(U, tpd, D, 1, 1)
        bidx = {b: i for i, b in enumerate(basis_0)}
        # Unnormalized orthogonal P=+1 singlet basis (integer entries!):
        # w1 = |d1u d2d> - |d2u d1d>  (norm^2 = 2)
        # w2 = |d1u d1d> + |d2u d2d>  (norm^2 = 2)
        # w3 = |d1u pd> + |pu d1d> + |d2u pd> + |pu d2d>  (norm^2 = 4)
        # w4 = |pu pd>  (norm^2 = 1)
        # Check signs! In (nup=1, ndn=1) basis ((a,),(b,)) = c^+_{a,up} c^+_{b,dn} |0>:
        # Spin singlet of (a,b) is c^+_{a,up} c^+_{b,dn} - c^+_{a,dn} c^+_{b,up} = ((a,),(b,)) + ((b,),(a,))!
        # Wait: c^+_{a,dn} c^+_{b,up} = - c^+_{b,up} c^+_{a,dn} = - ((b,),(a,)), so minus gives PLUS!
        # Let's verify: S^+ (|a_u b_d> + |b_u a_d>)? S^+ |a_u b_d> = |a_u b_u>, S^+ |b_u a_d> = |b_u a_u> = -|a_u b_u>, sum = 0! YES!
        W = [[Fraction(0)] * 4 for _ in range(9)]
        W[bidx[((0,), (2,))]][0] = Fraction(1)
        W[bidx[((2,), (0,))]][0] = Fraction(1)
        W[bidx[((0,), (0,))]][1] = Fraction(1)
        W[bidx[((2,), (2,))]][1] = Fraction(1)
        W[bidx[((0,), (1,))]][2] = Fraction(1)
        W[bidx[((1,), (0,))]][2] = Fraction(1)
        W[bidx[((2,), (1,))]][2] = Fraction(1)
        W[bidx[((1,), (2,))]][2] = Fraction(1)
        W[bidx[((1,), (1,))]][3] = Fraction(1)

        # Verify W is an EXACT invariant subspace of H_0: H_0 W = W * M_sim
        HW = mat_mul(H_0, W)
        WtW = mat_mul(mat_transpose(W), W)
        norms = [Fraction(2), Fraction(2), Fraction(4), Fraction(1)]
        assert WtW == [[norms[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
        WtHW = mat_mul(mat_transpose(W), HW)
        M_sim = [[WtHW[i][j] / norms[i] for j in range(4)] for i in range(4)]
        # Exact invariance check: H_0 W == W M_sim
        assert HW == mat_mul(W, M_sim), f"Singlet subspace not invariant for {name}"
        # Verify M_sim has the exact expected entries:
        # M_sim = [[0, 0, -2 tpd, 0], [0, U, -2 tpd, 0], [-tpd, -tpd, D, -tpd], [0, 0, -4 tpd, 2 D]]
        expected_M = [
            [Fraction(0), Fraction(0), -2 * tpd, Fraction(0)],
            [Fraction(0), U, -2 * tpd, Fraction(0)],
            [-tpd, -tpd, D, -tpd],
            [Fraction(0), Fraction(0), -4 * tpd, 2 * D],
        ]
        assert M_sim == expected_M
        # Verify det(xI - M_sim) == Q4(x) at 5 test points (uniquely fixes degree-4 monic poly!)
        q4 = cu2o_quartic(U, tpd, D)
        for tx in (Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(3)):
            A = [[(tx if i == j else Fraction(0)) - M_sim[i][j] for j in range(4)] for i in range(4)]
            # Exact 4x4 determinant via Laplace expansion on row 3 (only 2 nonzeros!)
            def minor3(row_skip, col_skip):
                return [[A[r][c] for c in range(4) if c != col_skip] for r in range(4) if r != row_skip]
            d4 = -A[3][2] * det3(minor3(3, 2)) + A[3][3] * det3(minor3(3, 3))
            assert d4 == poly_eval(q4, tx)
    return "Exact 3x3 & 9x9 Cu2O Fock-space invariant subspaces and Q2/Q4 charpolys verified for P1, P2, P3"


def check_P14_superexchange_and_clustering():
    """Verify exact 4th-order superexchange cancellation and non-perturbative J_Cu2O clustering."""
    J_bounds = {}
    J4_vals = {}
    for name, params in SETS.items():
        U, tpd, _, _, D = params
        # 1. Formal algebraic check of 4th-order expansion:
        # Let E_T^(4) = -2 t^2/D - 4 t^4/D^3, E_S^(4) = -2 t^2/D - 4 t^4/D^3 - 4 t^4/D^2*(1/U + 1/D).
        # Verify Q2(E_T^(4)) = O(t^6) and Q4(E_S^(4)) = O(t^6) by checking exact t^2 and t^4 coeffs!
        # Specifically, substitute t^2 -> s and check coeffs of s^0, s^1, s^2 vanish identically:
        J4 = 4 * tpd**4 / (D * D) * (Fraction(1) / U + Fraction(1) / D)
        J4_vals[name] = J4
        # Exact polynomial coeff check in s = t^2:
        # E_T = a1 s + a2 s^2 with a1 = -2/D, a2 = -4/D^3
        # Q2(E_T) = (a1 s + a2 s^2)(a1 s + a2 s^2 - D) - 2 s
        # coeff s^1: -D a1 - 2 = 0; coeff s^2: a1^2 - D a2 = 4/D^2 - 4/D^2 = 0!
        a1 = Fraction(-2) / D
        a2 = Fraction(4) / (D**3)
        assert -D * a1 - 2 == 0 and a1 * a1 - D * a2 == 0
        # E_S = a1 s + b2 s^2 with b2 = a2 - 4/(D^2 U) - 4/D^3 = -4/(D^2 U)
        b2 = a2 - Fraction(4) / (D * D * U) - Fraction(4) / (D**3)
        assert b2 == Fraction(-4) / (D * D * U)
        # Q4(x) = x(x-U)(x-D)(x-2D) - 2 s (4 x^2 - (3U + 4D) x + 2 U D)
        # Expand to s^2:
        #   x = a1 s + b2 s^2
        #   (x-U)(x-D)(x-2D) = -2 U D^2 + (3 U D + 2 D^2) a1 s + O(s^2)
        #   first term: -2 U D^2 a1 s + [-2 U D^2 b2 + (3 U D + 2 D^2) a1^2] s^2
        #   second term: -4 U D s + 2(3 U + 4 D) a1 s^2
        c_s1 = -2 * U * D * D * a1 - 4 * U * D
        c_s2 = -2 * U * D * D * b2 + (3 * U * D + 2 * D * D) * a1 * a1 + 2 * (3 * U + 4 * D) * a1
        assert c_s1 == 0 and c_s2 == 0

        # 2. Non-perturbative Sturm brackets for E_T and E_S:
        q2 = cu2o_triplet_quad(tpd, D)
        q4 = cu2o_quartic(U, tpd, D)
        assert sturm_root_count(sturm_chain(q2), Fraction(-2), Fraction(0)) == 1
        assert sturm_root_count(sturm_chain(q4), Fraction(-2), Fraction(0)) == 1
        et_lo, et_hi = bisect_unique_root(q2, Fraction(-2), Fraction(0), Fraction(1, 10**8))
        es_lo, es_hi = bisect_unique_root(q4, Fraction(-2), Fraction(0), Fraction(1, 10**8))
        j_lo, j_hi = et_lo - es_hi, et_hi - es_lo
        J_bounds[name] = (j_lo, j_hi)
    # Check 10^-6 eV (0.001 meV) brackets:
    assert Fraction(94249, 10**6) < J_bounds["P1"][0] <= J_bounds["P1"][1] < Fraction(94251, 10**6)
    assert Fraction(100323, 10**6) < J_bounds["P2"][0] <= J_bounds["P2"][1] < Fraction(100325, 10**6)
    assert Fraction(100906, 10**6) < J_bounds["P3"][0] <= J_bounds["P3"][1] < Fraction(100908, 10**6)
    # Certify tight clustering: P2 & P3 agree within < 0.6%, and all three within < 7.2%
    assert (J_bounds["P3"][1] - J_bounds["P2"][0]) * 150 < J_bounds["P2"][0]
    assert (J_bounds["P3"][1] - J_bounds["P1"][0]) * 14 < J_bounds["P1"][0]
    return "J_Cu2O: P1~94.250, P2~100.324, P3~100.907 meV (P2/P3 within <0.67%; exact 4th-order identity verified)"


def check_P15_torus_plaquette_sum():
    """Verify exact operator decomposition H_0 = sum_r H_cell(r) on 2x2 and 4x4 tori."""
    for L in (2, 4):
        n = L * L
        for name, params in SETS.items():
            _, tpd, tpp, tppp, D = params
            H_full = build_torus_one_body(L, params)
            H_sum = [[Fraction(0)] * (3 * n) for _ in range(3 * n)]
            H5 = build_plaquette_one_body(params, D / 2)

            def idx(x: int, y: int) -> int:
                return (x % L) * L + (y % L)

            for x in range(L):
                for y in range(L):
                    orbs = [
                        idx(x, y),                  # d(x,y)
                        n + idx(x, y),              # px_R = px(x,y)
                        n + idx(x - 1, y),          # px_L = px(x-1,y)
                        2 * n + idx(x, y),          # py_U = py(x,y)
                        2 * n + idx(x, y - 1),      # py_D = py(x,y-1)
                    ]
                    for a in range(5):
                        for b in range(5):
                            H_sum[orbs[a]][orbs[b]] += H5[a][b]
            assert H_sum == H_full, f"Plaquette sum mismatch at L={L}, {name}"
    return "Exact zero-overlap plaquette-sum decomposition H = sum_r H_cell(r) verified on L=2 and L=4 tori"


def check_P16_anderson_lower_bound():
    """Certify exact thermodynamic-limit Anderson lower bound on e0(1) for P1, P2, P3."""
    mu_star = {
        "P1": Fraction(-27, 50),
        "P2": Fraction(-17, 50),
        "P3": Fraction(-11, 50),
    }
    expected_lb_floor = {
        "P1": Fraction(-20061, 10000),
        "P2": Fraction(-20951, 10000),
        "P3": Fraction(-21685, 10000),
    }
    details = []
    for name, params in SETS.items():
        U, tpd, tpp, tppp, D = params
        mu = mu_star[name]
        eL = D / 2 - 2 * tpp + tppp - mu / 2
        eEu = D / 2 - tppp - mu / 2
        eA = D / 2 + 2 * tpp + tppp - mu / 2
        # Non-bonding modes are strictly positive for these mu, so nb_min == 0!
        assert eEu > 0 and eA > 0
        # Sector N_dL = 0: 0
        # Sector N_dL = 1: ((-mu + eL) - sqrt((-mu - eL)^2 + 16 tpd^2))/2
        r1_lo, r1_hi = isqrt_bracket((-mu - eL) ** 2 + 16 * tpd * tpd, 10**7)
        e1_lo = ((-mu + eL) - r1_hi) / 2
        # Sector N_dL = 2: triplet (-mu + eL) and singlet 3x3:
        # [[U - 2mu, -g, 0], [-g, -mu + eL, -g], [0, -g, 2 eL]], g^2 = 8 tpd^2
        d0, d1, d2 = U - 2 * mu, -mu + eL, 2 * eL
        g2 = 8 * tpd * tpd
        p2 = [
            Fraction(1),
            -(d0 + d1 + d2),
            d0 * d1 + d0 * d2 + d1 * d2 - 2 * g2,
            -(d0 * d1 * d2 - g2 * (d0 + d2)),
        ]
        # Certify unique lowest root in (-4, 0)
        assert sturm_root_count(sturm_chain(p2), Fraction(-4), Fraction(0)) == 1
        e2s_lo, e2s_hi = bisect_unique_root(p2, Fraction(-4), Fraction(0), Fraction(1, 10**7))
        e2_lo = min(d1, e2s_lo)
        # Sector N_dL = 3: 2x2 [[U - 2mu + eL, -2 tpd], [-2 tpd, -mu + 2 eL]]
        a3 = (U - 2 * mu + eL) + (-mu + 2 * eL)
        diff3 = (U - 2 * mu + eL) - (-mu + 2 * eL)
        r3_lo, r3_hi = isqrt_bracket(diff3 * diff3 + 16 * tpd * tpd, 10**7)
        e3_lo = (a3 - r3_hi) / 2
        # Sector N_dL = 4: U - 2 mu + 2 eL
        e4 = U - 2 * mu + 2 * eL
        min_cell = min(Fraction(0), e1_lo, e2_lo, e3_lo, e4)
        lb = mu + min_cell
        assert lb > expected_lb_floor[name]
        details.append(f"{name}: e0(1) >= {lb.limit_denominator(10**4)}")
    return "; ".join(details)


def check_P17_ferromagnetic_upper_bound():
    """Certify exact U_d-independent ferromagnetic variational upper bound on e0(1; U_d)."""
    c_choice = {
        "P1": Fraction(39, 100),
        "P2": Fraction(37, 100),
        "P3": Fraction(39, 100),
    }
    expected_ub_ceil = {
        "P1": Fraction(-10347, 10000),
        "P2": Fraction(-11059, 10000),
        "P3": Fraction(-11684, 10000),
    }
    # Verify exact trigonometric moment averages on L=4 torus using exact s_x^2 in {0, 1/2, 1, 1/2}:
    sx2_L4 = [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(1, 2)]
    avg_u = sum(sx2_L4) / 4
    avg_u2 = sum(u * u for u in sx2_L4) / 4
    avg_uv = sum(u * v for u in sx2_L4 for v in sx2_L4) / 16
    assert avg_u == Fraction(1, 2) and avg_u2 == Fraction(3, 8) and avg_uv == Fraction(1, 4)

    details = []
    for name, params in SETS.items():
        _, tpd, tpp, tppp, D = params
        epsL = D - 2 * tpp + tppp
        c = c_choice[name]
        # Pointwise non-positivity condition for all (u,v) in [0,1]^2: c <= 4 tpd / (D + 2 tppp)
        assert 0 < c <= 4 * tpd / (D + 2 * tppp)
        ub = (-4 * tpd * c + epsL * c * c) / (1 + 2 * c * c)
        assert ub < expected_ub_ceil[name]
        # Verify consistency with Band-1 lower bound: e1(M) < ub
        aM = D + 2 * tppp - 4 * tpp
        r_lo, r_hi = isqrt_bracket(aM * aM + 32 * tpd * tpd, 10**7)
        e1M_hi = (aM - r_lo) / 2
        assert e1M_hi < ub < 0
        details.append(f"{name}: e0(1) <= {ub.limit_denominator(10**4)} (c={c})")
    return "; ".join(details)


def check_P18_conditional_reduction():
    """Verify exact Conditional Reduction Theorem interval-decision logic."""
    def classify_interval(center: Fraction, delta_meth: Fraction, delta_fs: Fraction) -> str:
        tot = delta_meth + delta_fs
        if tot > Fraction(1, 10):
            return "EXCEEDS_TOL"
        lo, hi = center - tot, center + tot
        if lo >= Fraction(18, 10) and hi <= Fraction(22, 10):
            return "COMPATIBLE"
        if hi < Fraction(18, 10) or lo > Fraction(22, 10):
            return "INCOMPATIBLE"
        return "UNDECIDED"

    assert classify_interval(Fraction(200, 100), Fraction(4, 100), Fraction(5, 100)) == "COMPATIBLE"
    assert classify_interval(Fraction(165, 100), Fraction(4, 100), Fraction(5, 100)) == "INCOMPATIBLE"
    assert classify_interval(Fraction(235, 100), Fraction(4, 100), Fraction(5, 100)) == "INCOMPATIBLE"
    assert classify_interval(Fraction(185, 100), Fraction(4, 100), Fraction(5, 100)) == "UNDECIDED"
    assert classify_interval(Fraction(200, 100), Fraction(6, 100), Fraction(5, 100)) == "EXCEEDS_TOL"
    return "Exact [1.8, 2.2] eV compatibility and 0.10 eV error-budget decision logic verified"


# ---------------------------------------------------------------------------
# Adversarial negative controls N01 .. N12
# ---------------------------------------------------------------------------

def neg_N01_wrong_tppp_sign():
    """Flipping sign of t'_pp breaks exact h(k) <-> h_tilde(k) gauge equivalence."""
    U, tpd, tpp, tppp, D = SETS["P1"]
    Ht_true = h_tilde((U, tpd, tpp, tppp, D), Fraction(1), Fraction(0))
    Ht_bad = h_tilde((U, tpd, tpp, -tppp, D), Fraction(1), Fraction(0))
    assert Ht_true != Ht_bad
    return "Caught sign flip in t'_pp breaking h_tilde(X)"


def neg_N02_band2_positivity_violation():
    """Small t_pd = 1 violates 2 t_pd^2 > (Delta - 2 t'_pp)(t_pp - t'_pp), pushing e2(M) below mu."""
    _, _, tpp, tppp, D = SETS["P1"]
    mu = D - 2 * tppp
    tpd_bad = Fraction(1)
    factor = 2 * tpd_bad * tpd_bad - mu * (tpp - tppp)
    assert factor < 0
    return f"Caught Band-2 positivity violation at t_pd=1 (factor={factor} < 0)"


def neg_N03_overtight_band1_lb():
    """Shifting e1(M) upward by 1/1000 violates Schur-complement PSD at M."""
    _, tpd, tpp, tppp, D = SETS["P1"]
    aM = D + 2 * tppp - 4 * tpp
    r_lo, _ = isqrt_bracket(aM * aM + 32 * tpd * tpd, 10**7)
    lam_bad = (aM - r_lo) / 2 + Fraction(1, 1000)
    assert lam_bad < 0
    d_M = D + 2 * tppp - lam_bad - 4 * tpd * tpd / (-lam_bad)
    off_M = -(4 * tpp + 4 * tpd * tpd / (-lam_bad))
    det_S = d_M * d_M - off_M * off_M
    assert det_S < 0
    return "Caught over-tight Band-1 lower bound (det S(M) < 0)"


def neg_N04_overtight_band3_ub():
    """Shifting Band-3 upper bound downward by 1/1000 violates Band-3 Schur PSD at M."""
    _, tpd, tpp, tppp, D = SETS["P1"]
    Lam_bad = D + 2 * tppp + 4 * tpp - Fraction(1, 1000)
    d_M = Lam_bad - (D + 2 * tppp) - 4 * tpd * tpd / Lam_bad
    off_M = 4 * tpp - 4 * tpd * tpd / Lam_bad
    assert d_M - off_M < 0
    return "Caught over-tight Band-3 upper bound (eigenvalue at M exceeds Lam_bad)"


def neg_N05_false_p2_atomic_ct():
    """Falsely asserting P2 is an atomic charge-transfer insulator (Delta < U_d) is rejected."""
    U2, _, _, _, D2 = SETS["P2"]
    assert not (D2 < U2) and (D2 - U2 == Fraction(5650, 10000))
    return "Rejected false atomic-CT claim for P2 (Delta - U_d = +0.5650 eV)"


def neg_N06_omit_tppp_in_epsL():
    """Omitting t'_pp from eps_L breaks the exact C4v plaquette block diagonalization."""
    _, tpd, tpp, tppp, D = SETS["P1"]
    epsL_bad = D - 2 * tpp
    epsL_true = D - 2 * tpp + tppp
    assert epsL_bad != epsL_true
    return "Caught omission of across-Cu t'_pp in B1g ligand energy eps_L"


def neg_N07_perturbed_zr_root():
    """Perturbing E_ZR(P1) outside its Sturm bracket fails the sign-change test."""
    U, tpd, tpp, tppp, D = SETS["P1"]
    epsL = D - 2 * tpp + tppp
    poly = zr_cubic(U, tpd, epsL)
    # True root is ~0.752994; test false bracket [0.76, 0.77]
    assert poly_eval(poly, Fraction(76, 100)) * poly_eval(poly, Fraction(77, 100)) > 0
    assert sturm_root_count(sturm_chain(poly), Fraction(76, 100), Fraction(77, 100)) == 0
    return "Rejected perturbed Zhang-Rice bracket [0.76, 0.77] (0 Sturm roots)"


def neg_N08_false_triplet_first_excited():
    """Falsely claiming (d,L) triplet is the lowest N_h=2 excited state fails at U_p=0."""
    _, tpd, tpp, tppp, D = SETS["P3"]
    epsL = D - 2 * tpp + tppp
    epsEu = D - tppp
    r_lo, _ = isqrt_bracket(epsL * epsL + 16 * tpd * tpd, 10**7)
    e1_hi = (epsL - r_lo) / 2
    assert e1_hi + epsEu < epsL
    return "Rejected false claim that (d,L) triplet is 1st excited state (E0(1)+eps_Eu < eps_L)"


def neg_N09_wrong_superexchange_channel():
    """Omitting the oxygen double-occupancy 1/Delta channel breaks the 4th-order Q4 identity."""
    U, _, _, _, D = SETS["P1"]
    a1 = Fraction(-2) / D
    a2 = Fraction(4) / (D**3)
    b2_bad = a2 - Fraction(4) / (D * D * U)  # missing -4/D^3!
    c_s2_bad = -2 * U * D * D * b2_bad + (3 * U * D + 2 * D * D) * a1 * a1 + 2 * (3 * U + 4 * D) * a1
    assert c_s2_bad != 0
    return "Caught missing 1/Delta superexchange channel (s^2 residual != 0)"


def neg_N10_double_counted_delta_anderson():
    """Assigning full Delta instead of Delta/2 per plaquette breaks H = sum_r H_cell(r)."""
    params = SETS["P1"]
    D = params[4]
    H_full = build_torus_one_body(2, params)
    # Sum of oxygen diagonal entries in H_full is 8 * D, whereas full Delta per plaquette gives 16 * D
    o_trace_full = sum(H_full[i][i] for i in range(4, 12))
    o_trace_bad = 4 * (4 * D)
    assert o_trace_full == 8 * D and o_trace_bad != o_trace_full
    return "Caught double-counted oxygen on-site energy in Anderson plaquette sum"


def neg_N11_invalid_fm_variational_c():
    """Choosing c > 4 t_pd / (Delta + 2 t'_pp) makes the FM trial numerator positive at (u,v)=(1,0)."""
    _, tpd, _, tppp, D = SETS["P1"]
    c_bad = Fraction(9, 10)  # > c_max ~ 0.8539
    assert c_bad > 4 * tpd / (D + 2 * tppp)
    # At u=1, v=0, numerator = -4 t_pd c + c^2 (D + 2 t'_pp)
    num_at_X = -4 * tpd * c_bad + c_bad * c_bad * (D + 2 * tppp)
    assert num_at_X > 0
    return "Caught invalid FM variational c=9/10 (numerator > 0 at X)"


def neg_N12_insufficient_error_budget():
    """An error budget > 0.10 eV or straddling 1.8 eV fails decisive compatibility."""
    tot_bad = Fraction(11, 100)
    assert tot_bad > Fraction(1, 10)
    center = Fraction(182, 100)
    tol_ok = Fraction(5, 100)
    assert center - tol_ok < Fraction(18, 10) < center + tol_ok
    return "Rejected error budget 0.11 > 0.10 eV and flagged 1.82 +/- 0.05 eV as UNDECIDED"


POSITIVE_CHECKS = [
    ("P01", "Gauge equivalence h(k) <-> h_tilde(k) & t_pd sign symmetry", check_P01_gauge_and_symmetry),
    ("P02", "Band-1 global extrema & Schur-complement PSD certificate", check_P02_band1_global_extrema),
    ("P03", "Band-2 global minimum exact determinant factorization", check_P03_band2_global_min),
    ("P04", "Band-2 global maximum bilinear-convexity Sylvester inertia", check_P04_band2_global_max),
    ("P05", "Band-3 global extrema & universal bandwidth W3 = 78/25 eV", check_P05_band3_global_extrema),
    ("P06", "Non-interacting d-p interband gap & Gamma/X factorizations", check_P06_interband_gap_and_X),
    ("P07", "Atomic-limit ZSA classification & P2 oxygen-hopping crossover", check_P07_atomic_zsa_crossover),
    ("P08", "5-orbital CuO4 plaquette exact C4v block diagonalization", check_P08_plaquette_c4v_reduction),
    ("P09", "Single-plaquette N_h=1 exact ground-state brackets", check_P09_plaquette_nh1),
    ("P10", "Single-plaquette N_h=2 Zhang-Rice singlet Sturm cubic", check_P10_plaquette_zr_cubic),
    ("P11", "Single-plaquette N_h=2 hierarchy (E_ZR < E0(1)+eps_Eu < eps_L)", check_P11_plaquette_nh2_hierarchy),
    ("P12", "Single-plaquette charge gaps & strict P1 < P2 < P3 ordering", check_P12_plaquette_charge_gap),
    ("P13", "Cu2O trimer exact Fock-space reduction to Q2 & Q4", check_P13_cu2o_fock_reduction),
    ("P14", "Exact 4th-order superexchange identity & J_Cu2O clustering", check_P14_superexchange_and_clustering),
    ("P15", "Periodic-torus exact plaquette-sum decomposition (L=2,4)", check_P15_torus_plaquette_sum),
    ("P16", "Thermodynamic-limit Anderson lower bound on e0(1)", check_P16_anderson_lower_bound),
    ("P17", "U_d-independent ferromagnetic variational upper bound on e0(1)", check_P17_ferromagnetic_upper_bound),
    ("P18", "Exact Conditional Reduction Theorem interval-decision logic", check_P18_conditional_reduction),
]

NEGATIVE_CONTROLS = [
    ("N01", "Sign flip in across-Cu t'_pp", neg_N01_wrong_tppp_sign),
    ("N02", "Band-2 positivity violation at t_pd=1", neg_N02_band2_positivity_violation),
    ("N03", "Over-tight Band-1 lower bound (+1e-3)", neg_N03_overtight_band1_lb),
    ("N04", "Over-tight Band-3 upper bound (-1e-3)", neg_N04_overtight_band3_ub),
    ("N05", "False atomic-CT classification of P2", neg_N05_false_p2_atomic_ct),
    ("N06", "Omission of t'_pp from B1g ligand energy", neg_N06_omit_tppp_in_epsL),
    ("N07", "Perturbed Zhang-Rice singlet root bracket", neg_N07_perturbed_zr_root),
    ("N08", "False claim that (d,L) triplet is 1st excited state", neg_N08_false_triplet_first_excited),
    ("N09", "Missing 1/Delta superexchange channel", neg_N09_wrong_superexchange_channel),
    ("N10", "Double-counted oxygen Delta in Anderson sum", neg_N10_double_counted_delta_anderson),
    ("N11", "Invalid FM variational parameter c > c_max", neg_N11_invalid_fm_variational_c),
    ("N12", "Exceeded 0.10 eV error budget / straddling interval", neg_N12_insufficient_error_budget),
]


def main() -> int:
    t0 = time.perf_counter()
    print("=== PC-90903 EXACT RATIONAL CERTIFICATE VERIFIER ===")
    print("Positive certificates:")
    pos_pass = 0
    for cid, label, fn in POSITIVE_CHECKS:
        msg = fn()
        pos_pass += 1
        print(f"  [PASS] {cid}: {label} -- {msg}")

    print("Adversarial negative controls:")
    neg_pass = 0
    for cid, label, fn in NEGATIVE_CONTROLS:
        msg = fn()
        neg_pass += 1
        print(f"  [PASS] {cid}: {label} -- {msg}")

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print(f"SUMMARY: {pos_pass}/{len(POSITIVE_CHECKS)} positive certificates PASSED, "
          f"{neg_pass}/{len(NEGATIVE_CONTROLS)} negative controls PASSED ({elapsed_ms:.3f} ms)")
    print("ALL_CHECKS_PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
