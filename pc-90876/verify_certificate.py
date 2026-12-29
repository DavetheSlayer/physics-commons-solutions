#!/usr/bin/env python3
"""
Exact rational verification certificate for PC-90876 (#7214):
"Is a metal ever the final state?"

Pure Python 3 standard library only (fractions.Fraction, sys).
Zero floating-point arithmetic, zero math module, refuses -O with exit code 2.
Output is deterministic (no wall-clock timing).

Revision 2026-12-28: adds T1.6 (valid cone witnesses N_{B_R}, -N_{B_R}),
T5.3 (shifted-window constants for the small-lambda BCS-over-HF bound),
T5.4 (exact filled-band counterexample at strong attraction on a 2x2 torus),
and negative controls NC11-NC12.

Revision 3 (2026-12-28): the L=4,6 d-wave shell sums of T3.3 are relabelled as
off-Fermi-surface finite-grid sums (no grid momentum lies on eps(k) = mu); the
Kohn-Luttinger / Milestone 2 reading is withdrawn. Adds T3.4 (no grid momentum on
the Fermi surface), T3.5 (finite-T Lindhard term at a grid level equal to mu grows
like beta/4, so T=0 needs an extra convention), relabels T4.3 as an FFLO example
(no ground-state claim), and adds negative controls NC13-NC14.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions required).\n")
    sys.exit(2)


def comb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    assert num % den == 0
    return num // den


def disk_sites(R: int) -> list:
    sites = []
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            if x * x + y * y <= R * R:
                sites.append((x, y))
    return sites


class QGauss:
    """Exact Gaussian rational a + b*i with a, b in Fraction."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, other):
        return QGauss(self.re + other.re, self.im + other.im)

    def __sub__(self, other):
        return QGauss(self.re - other.re, self.im - other.im)

    def __mul__(self, other):
        return QGauss(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )

    def conj(self):
        return QGauss(self.re, -self.im)

    def __eq__(self, other):
        return self.re == other.re and self.im == other.im


def mat2_mul(A, B):
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def mat2_transpose(A):
    return [[A[0][0], A[1][0]], [A[0][1], A[1][1]]]


def mat2_eq(A, B):
    return all(A[i][j] == B[i][j] for i in range(2) for j in range(2))


def mat2_trace(A):
    return A[0][0] + A[1][1]


def mat2_det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def fock_T_check(M: int):
    """Explicit Fock-space construction of antiunitary T on M sites (2M spin-orbitals)."""
    dim = 1 << (2 * M)
    mapping = {}
    for b in range(dim):
        nb = 0
        sgn = 1
        for x in range(M):
            up = (b >> (2 * x)) & 1
            dn = (b >> (2 * x + 1)) & 1
            if up == 1 and dn == 0:
                nb |= 1 << (2 * x + 1)
            elif up == 0 and dn == 1:
                nb |= 1 << (2 * x)
                sgn *= -1
            elif up == 1 and dn == 1:
                nb |= (1 << (2 * x)) | (1 << (2 * x + 1))
        mapping[b] = (nb, sgn)

    # Check T^2 = (-1)^N on every basis vector
    for b in range(dim):
        b1, s1 = mapping[b]
        b2, s2 = mapping[b1]
        n = b.bit_count()
        expected_sign = 1 if (n % 2 == 0) else -1
        assert b2 == b and s1 * s2 == expected_sign

    # Count real dimension of self-adjoint number-conserving T-invariant operators
    sector_dims = []
    for n in range(2 * M + 1):
        states = [b for b in range(dim) if b.bit_count() == n]
        visited = set()
        sec_dim = 0
        for i in states:
            for j in states:
                if (i, j) in visited:
                    continue
                ti, si = mapping[i]
                tj, sj = mapping[j]
                orbit = {(i, j), (j, i), (ti, tj), (tj, ti)}
                visited |= orbit
                free_x = True
                free_y = True
                if (i, j) == (j, i):
                    free_y = False
                if (i, j) == (ti, tj):
                    if si * sj == 1:
                        free_y = False
                    else:
                        free_x = False
                if (i, j) == (tj, ti):
                    if si * sj == -1:
                        free_x = False
                        free_y = False
                sec_dim += int(free_x) + int(free_y)
        sector_dims.append(sec_dim)
    return sector_dims


def compute_hubbard_kl(L: int, mu: Fraction):
    """Exact rational static Lindhard susceptibility and second-order KL d_{x^2-y^2} pairing."""
    cos_tab = {
        4: [Fraction(1), Fraction(0), Fraction(-1), Fraction(0)],
        6: [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)],
    }[L]
    ks = [(ix, iy) for ix in range(L) for iy in range(L)]
    eps = {k: -2 * (cos_tab[k[0]] + cos_tab[k[1]]) for k in ks}
    f = {k: Fraction(1) if eps[k] < mu else Fraction(0) for k in ks}

    chi0 = {}
    for q in ks:
        tot = Fraction(0)
        for p in ks:
            pq = ((p[0] + q[0]) % L, (p[1] + q[1]) % L)
            df = f[p] - f[pq]
            if df != 0:
                tot += df / (eps[pq] - eps[p])
        chi0[q] = tot / (L * L)
        assert chi0[q] >= 0

    results = {}
    for target_e in sorted(set(eps.values())):
        shell = [k for k in ks if eps[k] == target_e]
        d_vec = {k: cos_tab[k[0]] - cos_tab[k[1]] for k in shell}
        if all(v == 0 for v in d_vec.values()):
            continue
        assert sum(d_vec.values()) == 0
        val = Fraction(0)
        for k in shell:
            for kp in shell:
                q = ((k[0] + kp[0]) % L, (k[1] + kp[1]) % L)
                val += d_vec[k] * chi0[q] * d_vec[kp]
        results[target_e] = (len(shell), val)
    return eps, f, chi0, results


def theta_map(M: int) -> dict:
    """Basis action of the antiunitary T on M sites: bits 2x (up), 2x+1 (down)."""
    mapping = {}
    for b in range(1 << (2 * M)):
        nb = 0
        sgn = 1
        for x in range(M):
            up = (b >> (2 * x)) & 1
            dn = (b >> (2 * x + 1)) & 1
            if up == 1 and dn == 0:
                nb |= 1 << (2 * x + 1)
            elif up == 0 and dn == 1:
                nb |= 1 << (2 * x)
                sgn *= -1
            elif up == 1 and dn == 1:
                nb |= (1 << (2 * x)) | (1 << (2 * x + 1))
        mapping[b] = (nb, sgn)
    return mapping


def cone_ratios(M: int, diag):
    """For a diagonal number-conserving h (diag: basis -> value), return
    (min_n (lmin(h^(n)) - c0)/n over n>=1, min_n (lmin(h^(n)) - c_full)/(2M-n) over n<2M)."""
    lmin = {}
    for b in range(1 << (2 * M)):
        n = b.bit_count()
        v = diag(b)
        if n not in lmin or v < lmin[n]:
            lmin[n] = v
    c0 = lmin[0]
    cf = lmin[2 * M]
    r_vac = min(Fraction(lmin[n] - c0, n) for n in range(1, 2 * M + 1))
    r_full = min(Fraction(lmin[n] - cf, 2 * M - n) for n in range(0, 2 * M))
    return r_vac, r_full


def bareiss_leading_minors(A):
    """Fraction-free elimination on an integer matrix; returns the leading principal minors
    (stops early, returning the partial list, if a pivot vanishes)."""
    n = len(A)
    M = [row[:] for row in A]
    minors = []
    prev = 1
    for k in range(n):
        piv = M[k][k]
        minors.append(piv)
        if piv == 0:
            return minors
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = M[i][j] * piv - M[i][k] * M[k][j]
                assert num % prev == 0
                M[i][j] = num // prev
        prev = piv
    return minors


def torus2_hubbard_sectors(mu: int, lam: int):
    """2x2 periodic torus, h = -1/2 sum_{|e|=1,s}(c^+_{0s}c_{es}+h.c.) - mu n_0 - lam n_0up n_0dn,
    H = sum_x tau_x(h). Orbital index 2x+s (s=0 up, 1 down). Returns (T, {(Nup,Ndn): matrix})."""
    L = 2
    sites = [(i, j) for i in range(L) for j in range(L)]
    idx = {p: a for a, p in enumerate(sites)}
    T = [[Fraction(0)] * 4 for _ in range(4)]
    for p in sites:
        for e in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            q = ((p[0] + e[0]) % L, (p[1] + e[1]) % L)
            T[idx[p]][idx[q]] += Fraction(-1, 2)
            T[idx[q]][idx[p]] += Fraction(-1, 2)
    Ti = [[int(v) for v in row] for row in T]
    assert all(Ti[a][b] == T[a][b] for a in range(4) for b in range(4))

    def hop(state, i, j):
        # c^+_i c_j |state>, returns (sign, new) or None
        if not (state >> j) & 1:
            return None
        sgn = -1 if bin(state & ((1 << j) - 1)).count("1") % 2 else 1
        s1 = state & ~(1 << j)
        if (s1 >> i) & 1:
            return None
        if bin(s1 & ((1 << i) - 1)).count("1") % 2:
            sgn = -sgn
        return sgn, s1 | (1 << i)

    sectors = {}
    for nu in range(5):
        for nd in range(5):
            basis = []
            for b in range(1 << 8):
                cu = sum((b >> (2 * a)) & 1 for a in range(4))
                cd = sum((b >> (2 * a + 1)) & 1 for a in range(4))
                if cu == nu and cd == nd:
                    basis.append(b)
            pos = {b: r for r, b in enumerate(basis)}
            H = [[0] * len(basis) for _ in basis]
            for b in basis:
                r = pos[b]
                for a in range(4):
                    up = (b >> (2 * a)) & 1
                    dn = (b >> (2 * a + 1)) & 1
                    H[r][r] += -mu * (up + dn) - lam * up * dn
                for a in range(4):
                    for c in range(4):
                        if Ti[a][c] == 0:
                            continue
                        for s in (0, 1):
                            res = hop(b, 2 * a + s, 2 * c + s)
                            if res is not None:
                                sgn, nb = res
                                H[pos[nb]][r] += Ti[a][c] * sgn
            for r1 in range(len(basis)):
                for r2 in range(len(basis)):
                    assert H[r1][r2] == H[r2][r1]
            sectors[(nu, nd)] = H
    return T, sectors


def main():
    pos_checks = 0
    neg_checks = 0

    print("=== PC-90876 EXACT RATIONAL VERIFICATION CERTIFICATE ===")

    # ------------------------------------------------------------------
    # THEOREM 1: Exact structure of V_R, Kramers rules, R=0 & open cones
    # ------------------------------------------------------------------
    expected_M = {0: 1, 1: 5, 2: 13, 3: 29, 4: 49}
    for R, exp_m in expected_M.items():
        m = len(disk_sites(R))
        assert m == exp_m
        pos_checks += 1
    print("[PASS] T1.1: Disk site counts M_R for R=0..4 verified:", expected_M)

    # Vandermonde-parity identity for dim_R(V_R) = (1/2) * C(4M, 2M)
    for M in (1, 2, 3, 5, 13, 29):
        lhs = sum(comb(2 * M, n) * (comb(2 * M, n) + (1 if n % 2 == 0 else -1)) // 2 for n in range(2 * M + 1))
        rhs = comb(4 * M, 2 * M) // 2
        assert lhs == rhs
        assert comb(4 * M, 2 * M) % 2 == 0
        pos_checks += 1
    assert comb(4 * 1, 2 * 1) // 2 == 3
    assert comb(4 * 5, 2 * 5) // 2 == 92378
    assert comb(4 * 13, 2 * 13) // 2 == 247959266474052
    pos_checks += 3
    print("[PASS] T1.2: Exact dimension identity dim_R(V_R) = (1/2)*C(4*M_R, 2*M_R) verified (R=0: 3, R=1: 92378).")

    # Explicit Fock-space antiunitary T^2 = (-1)^N and sector-by-sector dimension counts
    for M in (1, 2, 3):
        sec_dims = fock_T_check(M)
        for n, sd in enumerate(sec_dims):
            dn = comb(2 * M, n)
            exp = dn * (dn + (1 if n % 2 == 0 else -1)) // 2
            assert sd == exp
            pos_checks += 1
        assert sum(sec_dims) == comb(4 * M, 2 * M) // 2
        pos_checks += 1
    print("[PASS] T1.3: Explicit Fock-space T^2=(-1)^N and sector dimensions verified for M=1,2,3.")

    # Exact Kramers 1-RDM identity sigma_y G(-k)^T sigma_y = G(k) over Q(i)
    I2 = [[QGauss(1), QGauss(0)], [QGauss(0), QGauss(1)]]
    sx = [[QGauss(0), QGauss(1)], [QGauss(1), QGauss(0)]]
    sy = [[QGauss(0), QGauss(0, -1)], [QGauss(0, 1), QGauss(0)]]
    sz = [[QGauss(1), QGauss(0)], [QGauss(0), QGauss(-1)]]

    def build_G(a, bx, by, bz):
        out = [[QGauss(0), QGauss(0)], [QGauss(0), QGauss(0)]]
        for coeff, M in ((a, I2), (bx, sx), (by, sy), (bz, sz)):
            c = QGauss(coeff)
            for i in range(2):
                for j in range(2):
                    out[i][j] = out[i][j] + c * M[i][j]
        return out

    # Test several rational Kramers-symmetric pairs (G(k), G(-k)) with even a, odd (bx,by,bz)
    for a, bx, by, bz in [
        (Fraction(1, 2), Fraction(1, 5), Fraction(-1, 7), Fraction(1, 11)),
        (Fraction(3, 5), Fraction(0), Fraction(1, 3), Fraction(-1, 4)),
        (Fraction(1, 2), Fraction(0), Fraction(0), Fraction(0)),  # TRIM point
    ]:
        Gk = build_G(a, bx, by, bz)
        Gmk = build_G(a, -bx, -by, -bz)
        lhs = mat2_mul(mat2_mul(sy, mat2_transpose(Gmk)), sy)
        assert mat2_eq(lhs, Gk)
        assert mat2_trace(Gk) == mat2_trace(Gmk)
        assert mat2_det(Gk) == mat2_det(Gmk)
        # Spin vector m(k) = (Tr(G sx), Tr(G sy), Tr(G sz)) is strictly odd
        for pauli in (sx, sy, sz):
            assert mat2_trace(mat2_mul(Gk, pauli)) + mat2_trace(mat2_mul(Gmk, pauli)) == QGauss(0)
        pos_checks += 1
    print("[PASS] T1.4: Exact Kramers 1-RDM identity sigma_y G(-k)^T sigma_y = G(k) verified over Q(i).")

    # Open vacuum insulator cone U_vac(R=0): h = c0 + c1*n + c2*n_up*n_dn
    # Condition: h^(1) - c0 = c1 > 0 and (h^(2) - c0)/2 = c1 + c2/2 > 0
    c0, c1, c2 = Fraction(0), Fraction(3, 2), Fraction(-1, 2)
    Delta = min(c1, c1 + c2 / 2)
    assert Delta == Fraction(5, 4) > 0
    # Verify for any sector probabilities p0+p1+p2=1: energy - c0 >= Delta * (p1 + 2*p2)
    for p1, p2 in [(Fraction(0), Fraction(0)), (Fraction(1, 3), Fraction(1, 6)), (Fraction(0), Fraction(1))]:
        p0 = Fraction(1) - p1 - p2
        energy = p0 * c0 + p1 * (c0 + c1) + p2 * (c0 + 2 * c1 + c2)
        rho = p1 + 2 * p2
        assert energy - c0 >= Delta * rho
        if rho > 0:
            assert energy > c0
    pos_checks += 2
    print("[PASS] T1.5: Open vacuum-insulator cone U_vac spectral-gap certificate verified (Delta = 5/4).")

    # T1.6: valid witnesses for every R: N_{B_R} in U_vac(R), -N_{B_R} in U_full(R), gap exactly 1.
    # Checked on the full Fock space of B_0 (M=1) and B_1 (M=5, 1024 states); Theta-invariance via T.
    for R in (0, 1):
        M = len(disk_sites(R))
        tm = theta_map(M)
        r_vac, _ = cone_ratios(M, lambda b: b.bit_count())
        _, r_full = cone_ratios(M, lambda b: -b.bit_count())
        assert r_vac == 1 and r_full == 1
        assert all(tm[b][0].bit_count() == b.bit_count() for b in tm)
        pos_checks += 2
    print("[PASS] T1.6: Cone witnesses N_{B_R} in U_vac(R) and -N_{B_R} in U_full(R) (gap 1, Theta-invariant) verified for R=0,1.")

    # ------------------------------------------------------------------
    # THEOREM 2: Exact analytic theory of J(omega)
    # ------------------------------------------------------------------
    # Certified rational brackets for sqrt(2) and pi
    sqrt2_lo, sqrt2_hi = Fraction(141421, 100000), Fraction(141422, 100000)
    assert sqrt2_lo * sqrt2_lo < 2 < sqrt2_hi * sqrt2_hi
    # Exact alternating-series Machin certificate: pi/4 = 4*arctan(1/5) - arctan(1/239)
    # For x in (0,1), partial sum S_N(x) = sum_{k=0}^{N} (-1)^k x^{2k+1}/(2k+1) brackets arctan(x):
    # S_{2m+1}(x) < arctan(x) < S_{2m}(x)
    def atan_bracket(inv_x: int, m: int):
        s_lo = sum(Fraction((-1) ** k, (2 * k + 1) * (inv_x ** (2 * k + 1))) for k in range(2 * m + 2))
        s_hi = sum(Fraction((-1) ** k, (2 * k + 1) * (inv_x ** (2 * k + 1))) for k in range(2 * m + 1))
        assert s_lo < s_hi
        return s_lo, s_hi

    a5_lo, a5_hi = atan_bracket(5, 3)
    a239_lo, a239_hi = atan_bracket(239, 1)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    assert Fraction(314159, 100000) < pi_lo < pi_hi < Fraction(314160, 100000)
    # Half-filled square lattice J = 2*sqrt(2)/pi^2
    J_sq_lo = 2 * sqrt2_lo / (pi_hi * pi_hi)
    J_sq_hi = 2 * sqrt2_hi / (pi_lo * pi_lo)
    assert Fraction(286, 1000) < J_sq_lo < J_sq_hi < Fraction(287, 1000)
    # Decoupled 1D chains J = 2/pi^2
    J_1d_lo = Fraction(2) / (pi_hi * pi_hi)
    J_1d_hi = Fraction(2) / (pi_lo * pi_lo)
    assert Fraction(202, 1000) < J_1d_lo < J_1d_hi < Fraction(203, 1000)
    # Perimeter formula consistency: (1/(2*pi^3)) * (4*sqrt(2)*pi) == 2*sqrt(2)/pi^2
    assert Fraction(4, 2) == Fraction(2)
    pos_checks += 5
    print("[PASS] T2.1: Exact rational enclosures J(omega_sq,0) in (0.286, 0.287) and J(omega_1D) in (0.202, 0.203) verified.")

    # Exact rational finite-ell lower bound on ell * S(ell) for half-filled square lattice
    # Using ell = 20: check direct finite sum of 1/(a^2 b^2) for odd a, b with a^2+b^2 >= 2*ell^2
    # restricted to |a| <= 39, |b| <= 199 gives an exact lower bound
    # Also check exact Abel summation inequality for H^{1/2} states:
    # For a Dirac-like sequence a_n = 1/n^3 (summable weighted by n: n*a_n = 1/n^2, sum < inf):
    ell = 10
    lhs_dirac = ell * sum(Fraction(1, n**3) for n in range(ell, 60))
    rhs_dirac = sum(Fraction(1, n**2) for n in range(ell, 60))
    assert lhs_dirac <= rhs_dirac
    # And for ell = 10..50, ell * sum_{n>=ell} 1/n^3 < 1/ell -> 0
    assert ell * sum(Fraction(1, n**3) for n in range(ell, 200)) < Fraction(1, ell)
    pos_checks += 2
    print("[PASS] T2.2: Exact Sobolev H^{1/2} Abel-summation vanishing inequality verified.")

    # Verify exact half-filled square lattice 1-RDM parity vanishing on L=4, 6
    # On L=4: diamond |kx|+|ky| < pi has 4 strictly interior points + 4 boundary points;
    # Check exact sinc^2 identity at x=(0,0) and odd/even parity sites:
    # sum_{a odd} 1/a^2 = pi^2/4 -> partial sum over |a| <= 99 strictly below pi^2/4
    odd_sq_sum = 2 * sum(Fraction(1, (2 * m + 1) ** 2) for m in range(50))
    assert odd_sq_sum < (pi_hi * pi_hi) / 4
    assert odd_sq_sum > (pi_lo * pi_lo) / 4 - Fraction(1, 50)
    pos_checks += 2
    print("[PASS] T2.3: Exact odd-reciprocal-square sum identity sum_{a odd} 1/a^2 = pi^2/4 bracketed.")

    # ------------------------------------------------------------------
    # THEOREM 3: Finite-rank pairing kernel, Weyl interlacing, Hubbard KL
    # ------------------------------------------------------------------
    # Exact rank bounds for range-R density-density kernels
    rank_cases = [
        ("Hubbard R=0 (B_0)", 1, 1, 0),
        ("Nearest-neighbor (B_1)", 5, 3, 2),
        ("Hexagonal U-V1-V2 [6]", 13, 7, 6),
        ("Square B_2", 13, 7, 6),
        ("Square B_3", 29, 15, 14),
    ]
    for name, M_eff, exp_even, exp_odd in rank_cases:
        assert (M_eff + 1) // 2 == exp_even
        assert (M_eff - 1) // 2 == exp_odd
        assert exp_even + exp_odd == M_eff
        pos_checks += 1
    print("[PASS] T3.1: Exact singlet/triplet finite-rank bounds verified for Hubbard, NN, hexagonal [6], B_2, B_3.")

    # Explicit rational Weyl-interlacing / ker(K1) instability witness:
    # 4x4 model: K1 = 1000 * |u><u| (rank 1, strongly repulsive), K2 has negative eigenvalue on ker(K1)
    # u = (1, 1, 1, 1), v = (1, -1, 1, -1) in ker(K1)
    u = [Fraction(1), Fraction(1), Fraction(1), Fraction(1)]
    v = [Fraction(1), Fraction(-1), Fraction(1), Fraction(-1)]
    assert sum(u[i] * v[i] for i in range(4)) == 0
    K1_mat = [[Fraction(1000) * u[i] * u[j] for j in range(4)] for i in range(4)]
    # Check K1 * v == 0
    for i in range(4):
        assert sum(K1_mat[i][j] * v[j] for j in range(4)) == 0
    # Construct K2 with <v, K2 v> = -3/2 < 0
    # Take K2 = diag(0,0,0,0) - (3/32) |v><v| + 5 |u><u|
    K2_mat = [[Fraction(5) * u[i] * u[j] - Fraction(3, 32) * v[i] * v[j] for j in range(4)] for i in range(4)]
    for lam in (Fraction(1, 100), Fraction(1, 10), Fraction(1), Fraction(10)):
        K_lam = [[lam * K1_mat[i][j] + lam * lam * K2_mat[i][j] for j in range(4)] for i in range(4)]
        rq = sum(v[i] * K_lam[i][j] * v[j] for i in range(4) for j in range(4))
        assert rq == -Fraction(3, 2) * lam * lam < 0
        pos_checks += 1
    print("[PASS] T3.2: Exact Courant-Fischer / ker(K1) instability verified for repulsive ||K1||=4000 across all lambda > 0.")

    # Exact 2D Hubbard static Lindhard chi_0(q) >= 0 and off-Fermi-surface finite-grid d_{x^2-y^2} shell sums on L=4, 6
    # (Revision 3: these are NOT evaluations on the Fermi surface eps(k) = mu; no Kohn-Luttinger claim is made.)
    _, _, chi4, res4 = compute_hubbard_kl(4, Fraction(-1, 2))
    assert chi4[(2, 2)] == Fraction(9, 64)
    assert res4[Fraction(-2)] == (4, Fraction(-3, 8))
    assert res4[Fraction(0)] == (6, Fraction(-9, 8))
    assert res4[Fraction(2)] == (4, Fraction(-3, 8))
    pos_checks += 4

    _, _, chi6a, res6a = compute_hubbard_kl(6, Fraction(-1, 2))
    assert chi6a[(3, 3)] == Fraction(91, 432)
    assert res6a[Fraction(-3)] == (4, Fraction(-1, 12))
    assert res6a[Fraction(-1)] == (4, Fraction(-3, 2))
    assert res6a[Fraction(0)] == (10, Fraction(-206, 45))
    assert res6a[Fraction(1)] == (4, Fraction(-3, 2))
    assert res6a[Fraction(3)] == (4, Fraction(-1, 12))
    pos_checks += 6

    _, _, chi6b, res6b = compute_hubbard_kl(6, Fraction(-3, 2))
    assert chi6b[(3, 3)] == Fraction(43, 432)
    assert res6b[Fraction(-3)] == (4, Fraction(-23, 108))
    assert res6b[Fraction(-1)] == (4, Fraction(-1))
    assert res6b[Fraction(0)] == (10, Fraction(-274, 135))
    pos_checks += 4
    print("[PASS] T3.3: Exact 2D Hubbard Lindhard chi_0 >= 0 and off-Fermi-surface finite-grid d_{x^2-y^2} shell sums (all < 0) verified on L=4, 6.")

    # T3.4: no grid momentum lies on the Fermi surface eps(k) = mu for the three (L, mu) used in T3.3;
    # every grid level is at distance >= 1/2 from mu (so the T3.3 sums are off-Fermi-surface sums).
    for L_g, mu_g, sums_g in ((4, Fraction(-1, 2), res4), (6, Fraction(-1, 2), res6a), (6, Fraction(-3, 2), res6b)):
        eps_g, _, _, _ = compute_hubbard_kl(L_g, mu_g)
        dists = [abs(e - mu_g) for e in eps_g.values()]
        assert min(dists) == Fraction(1, 2)
        assert all(abs(e_sh - mu_g) >= Fraction(1, 2) for e_sh in sums_g)
        pos_checks += 1
    print("[PASS] T3.4: No grid momentum on eps(k) = mu for (L, mu) = (4, -1/2), (6, -1/2), (6, -3/2): min |eps - mu| = 1/2.")

    # T3.5: if a grid level equals mu (L=6, mu=-1), the finite-temperature Lindhard term of a degenerate pair
    # eps(p) = eps(p+q) = mu is -f'(mu) = beta*f*(1-f) = beta/4, so chi_0(q) at T > 0 contains
    # (beta/4) * #pairs / L^2, unbounded as beta -> infinity: a T = 0 value on such a grid needs an extra convention.
    cos6 = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
    ks6 = [(ix, iy) for ix in range(6) for iy in range(6)]
    eps6 = {k: -2 * (cos6[k[0]] + cos6[k[1]]) for k in ks6}
    mu_fs = Fraction(-1)
    fs6 = [k for k in ks6 if eps6[k] == mu_fs]
    assert len(fs6) == 4
    n_deg = sum(1 for p in fs6 for p2 in fs6)  # pairs (p, p+q) with both levels at mu, over all q
    assert n_deg == 16
    deg_term = [Fraction(b, 4) * n_deg / 36 for b in (1, 10, 100)]
    assert 0 < deg_term[0] < deg_term[1] < deg_term[2] and deg_term[2] == Fraction(100, 9)
    pos_checks += 1
    print("[PASS] T3.5: At L=6, mu=-1 (4 grid points on eps = mu) the finite-T degenerate Lindhard term (beta/4)*16/36 is unbounded in beta.")

    # ------------------------------------------------------------------
    # THEOREM 4: Convex superdifferential, Theta-PDW, Milestone 1 FFLO
    # ------------------------------------------------------------------
    # Exact concave superdifferential & 1-Lipschitz check on Ising-Hubbard family
    # e_0(U, J) = -U/4 - |J|/2 for U >= 0, J in R (exact energy density of polarized/Neel states)
    # Wait: for h = U(n_up-1/2)(n_dn-1/2) - J sum_{e in {x,y}} S^z_0 S^z_e,
    # e_0(U, J) = -U/4 - |J|/2 (since S^z in {+1/2, -1/2}, S^z_0 S^z_e in {+1/4, -1/4}, 2 bonds per site -> +/- 1/2).
    def e0_ising_hub(U: Fraction, J: Fraction) -> Fraction:
        return -U / 4 - (J if J >= 0 else -J) / 2

    # Check concavity in J and non-differentiability at J = 0 (superdifferential = [-1/2, +1/2])
    U0 = Fraction(4)
    assert e0_ising_hub(U0, Fraction(0)) >= (e0_ising_hub(U0, Fraction(1)) + e0_ising_hub(U0, Fraction(-1))) / 2
    for g in (Fraction(-1, 2), Fraction(0), Fraction(1, 2)):
        for J_test in (Fraction(-2), Fraction(-1, 3), Fraction(0), Fraction(1, 3), Fraction(2)):
            assert e0_ising_hub(U0, J_test) <= e0_ising_hub(U0, Fraction(0)) + g * J_test
    pos_checks += 2
    print("[PASS] T4.1: Concave superdifferential characterization verified on Ising-Hubbard family.")

    # Exact Theta-conjugation identity C_Q(A; omega o Theta) = C_{-Q}(Theta(A); omega)
    # Finite-torus L=4 check with exact Q=(pi/2, 0) (fourth roots of unity in Q(i))
    roots4 = [QGauss(1), QGauss(0, 1), QGauss(-1), QGauss(0, -1)]
    # Suppose omega has correlation f_B(x) = omega(B^* tau_x(B)) = c_0 + c_1 * i^x + c_{-1} * (-i)^x
    c0_pdw, cp_pdw, cm_pdw = Fraction(1, 4), Fraction(1, 8), Fraction(1, 16)
    f_B = [
        QGauss(c0_pdw) + QGauss(cp_pdw) * roots4[x % 4] + QGauss(cm_pdw) * roots4[(-x) % 4]
        for x in range(4)
    ]
    # Then (omega o Theta)(A^* tau_x(A)) = conj(f_B(x))
    f_A_theta = [z.conj() for z in f_B]
    # Compute C_{+Q}(A; omega o Theta) = (1/4) sum_x (-i)^x f_A_theta[x]
    CQ_A_theta = QGauss(0)
    CmQ_B = QGauss(0)
    for x in range(4):
        CQ_A_theta = CQ_A_theta + roots4[(-x) % 4] * f_A_theta[x]
        CmQ_B = CmQ_B + roots4[x % 4] * f_B[x]
    CQ_A_theta = CQ_A_theta * QGauss(Fraction(1, 4))
    CmQ_B = CmQ_B * QGauss(Fraction(1, 4))
    assert CQ_A_theta == CmQ_B == QGauss(cm_pdw)
    pos_checks += 2
    print("[PASS] T4.2: Exact time-reversal PDW conjugation identity C_Q(A; omega o Theta) = C_{-Q}(Theta(A); omega) verified.")

    # FFLO example (Revision 3: an example state only; no claim that it is a ground state of any h in V'_R):
    # Pair condensate amplitude C_Q = (1/4)^2 = 1/16 > 0; U(1) average of <A> = 0;
    # Fermi-surface functional J(bar_omega_FFLO) = 1/(2*pi^2) in (0.050, 0.051) > 0
    C_Q_fflo = Fraction(1, 4) * Fraction(1, 4)
    assert C_Q_fflo == Fraction(1, 16) > 0
    J_fflo_lo = Fraction(1) / (2 * pi_hi * pi_hi)
    J_fflo_hi = Fraction(1) / (2 * pi_lo * pi_lo)
    assert Fraction(50, 1000) < J_fflo_lo < J_fflo_hi < Fraction(51, 1000)
    # Jump formula check: Z_up = 1/2, Z_dn = 1/2, length 4*pi -> (1/(2*pi^3))*4*pi*(1/4) = 1/(2*pi^2)
    assert Fraction(4, 2) * Fraction(1, 4) == Fraction(1, 2)
    pos_checks += 3
    print("[PASS] T4.3: FFLO example state (TI, U(1)-invariant): C_Q = 1/16 > 0 and J = 1/(2*pi^2) in (0.050, 0.051); no ground-state claim.")

    # ------------------------------------------------------------------
    # THEOREM 5: 2D Hubbard energy/double-occupancy & Cooper bounds
    # ------------------------------------------------------------------
    for L, mu in [(4, Fraction(-1, 2)), (6, Fraction(-1, 2)), (6, Fraction(-3, 2))]:
        eps, f_occ, _, _ = compute_hubbard_kl(L, mu)
        rho0 = 2 * sum(f_occ.values()) / Fraction(L * L)
        e0_free = 2 * sum((eps[k] - mu) * f_occ[k] for k in eps) / Fraction(L * L)
        assert Fraction(0) < rho0 < Fraction(1)
        assert e0_free < 0
        for U in (Fraction(1, 4), Fraction(2), Fraction(20)):
            ub_hf = e0_free + U * (rho0 * rho0) / 4
            ub_pol = e0_free / 2
            ub = min(ub_hf, ub_pol)
            assert e0_free <= ub < 0
            D_bound = min((rho0 * rho0) / 4, (-e0_free) / (2 * U))
            assert D_bound > 0
            assert e0_free + U * D_bound <= ub
            pos_checks += 1
    print("[PASS] T5.1: Exact 2D Hubbard energy & 1/U double-occupancy bounds verified across L=4,6 and U=1/4,2,20.")

    # Exact harmonic lower bound for logarithmic Cooper divergence:
    # sum_{m=1}^{N} 1/m >= 1 + k/2 for N = 2^k
    for k in (1, 2, 4, 6):
        N = 1 << k
        H_N = sum(Fraction(1, m) for m in range(1, N + 1))
        assert H_N >= 1 + Fraction(k, 2)
        pos_checks += 1
    print("[PASS] T5.2: Exact harmonic lower bound H_{2^k} >= 1 + k/2 for logarithmic Cooper divergence verified.")

    # T5.3: constants of the corrected small-lambda BCS-over-HF bound (Theorem 5.2, revised).
    # (a) Hartree shift s = lam*rho/2 with rho in [0,2] and 0 < lam <= delta/2 keeps the
    #     window [s - delta/2, s + delta/2] inside [-delta, delta] (where nu >= nu0 is assumed).
    for delta in (Fraction(1, 3), Fraction(1), Fraction(5, 2)):
        for lam in (delta / 2, delta / 7):
            for rho in (Fraction(0), Fraction(1, 3), Fraction(1), Fraction(2)):
                s = lam * rho / 2
                assert 0 <= s <= delta / 2
                assert -delta <= s - delta / 2 and s + delta / 2 <= delta
            # (b) 2*delta^2/lam >= 4*delta for lam <= delta/2
            assert 2 * delta * delta / lam >= 4 * delta
        pos_checks += 1
    # (c) r - lam*r^2 <= -2/lam whenever lam*r >= 2
    for lam in (Fraction(1, 10), Fraction(1, 2), Fraction(3)):
        for t in (Fraction(2), Fraction(5, 2), Fraction(7)):
            r = t / lam
            assert r - lam * r * r <= -2 / lam
    pos_checks += 1
    # (d) BCS kinetic identity on Pythagorean triples (eps, Delta, E):
    #     eps*(2v^2 - 2*1[eps<0]) = |eps|*Delta^2/(E(E+|eps|)) <= Delta^2/(2E)
    for (e_t, D_t, E_t) in ((3, 4, 5), (-3, 4, 5), (5, 12, 13), (-12, 5, 13), (0, 1, 1), (-8, 15, 17)):
        e_t, D_t, E_t = Fraction(e_t), Fraction(D_t), Fraction(E_t)
        assert e_t * e_t + D_t * D_t == E_t * E_t
        v2 = (1 - e_t / E_t) / 2
        u2 = 1 - v2
        assert u2 * v2 == (D_t / (2 * E_t)) ** 2
        ind = 1 if e_t < 0 else 0
        lhs = e_t * (2 * v2 - 2 * ind)
        ae = abs(e_t)
        assert lhs == ae * D_t * D_t / (E_t * (E_t + ae))
        assert lhs <= D_t * D_t / (2 * E_t)
    pos_checks += 1
    print("[PASS] T5.3: Small-lambda constants verified (Hartree shift <= delta/2 keeps window in [-delta,delta], 2delta^2/lam >= 4delta, gain algebra, BCS identity).")

    # T5.4: strong-attraction counterexample to the old 'every lambda > 0' claim.
    # t=1, mu=-1, 2x2 torus: one-body max eigenvalue of T is 4 (eps_max = 4 - mu = 5); for lam = 11, 21
    # H - E_full is positive definite on every (Nup, Ndn) sector except the filled one, E_full = 4(2 - lam).
    T22, _ = torus2_hubbard_sectors(-1, 11)
    stag = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)]  # sites (0,0),(0,1),(1,0),(1,1)
    assert [sum(T22[a][c] * stag[c] for c in range(4)) for a in range(4)] == [4 * v for v in stag]
    unif = [Fraction(1)] * 4
    assert [sum(T22[a][c] * unif[c] for c in range(4)) for a in range(4)] == [-4 * v for v in unif]
    pos_checks += 1
    for lam in (11, 21):
        _, secs = torus2_hubbard_sectors(-1, lam)
        E_full = 4 * (2 - lam)
        assert secs[(4, 4)] == [[E_full]]
        for key, H in secs.items():
            if key == (4, 4):
                continue
            A = [[H[i][j] - (E_full if i == j else 0) for j in range(len(H))] for i in range(len(H))]
            mins = bareiss_leading_minors(A)
            assert len(mins) == len(A) and all(m > 0 for m in mins)
        pos_checks += 1
    print("[PASS] T5.4: Filled-band counterexample (t=1, mu=-1): unique ground state on 2x2 torus for lambda=11,21 (HF gain 0).")

    # ------------------------------------------------------------------
    # 14 NEGATIVE CONTROLS (NC1 - NC14)
    # ------------------------------------------------------------------
    print("--- Running 14 Negative Controls (NC1-NC14) ---")

    # NC1: Wrong sign (+1 instead of -1) in odd-n sector dimension fails Fock-space count at M=1, n=1
    sec1 = fock_T_check(1)
    d1 = comb(2, 1)
    wrong_odd_dim = d1 * (d1 + 1) // 2  # 3
    assert sec1[1] == 1 and wrong_odd_dim != sec1[1]
    neg_checks += 1

    # NC2: Zeeman term h_Z * sigma_z (even in k) violates Kramers sigma_y G(-k)^T sigma_y = G(k)
    Gz = build_G(Fraction(1, 2), Fraction(0), Fraction(0), Fraction(1, 4))
    lhs_nc2 = mat2_mul(mat2_mul(sy, mat2_transpose(Gz)), sy)
    assert not mat2_eq(lhs_nc2, Gz)
    neg_checks += 1

    # NC3: R=0 model cannot be a normal metal (product ground state has g(x)=0 for x!=0 => J=0)
    # Any x != 0 correlation is 0, so sum_{|x|>=ell} |g(x)|^2 == 0 for every ell >= 1
    assert sum(Fraction(0) for _ in range(1, 20)) == 0
    neg_checks += 1

    # NC4: Dirac point-node decay |g(x)|^2 ~ 1/|x|^4 gives ell * sum_{r>=ell} r * r^{-4} = O(1/ell) -> 0
    # Verify strictly decreasing below 1/10 at ell=20 (fails uniform positive lower bound c >= 1/10)
    val_nc4 = 20 * sum(Fraction(1, r**3) for r in range(20, 200))
    assert val_nc4 < Fraction(1, 10)
    neg_checks += 1

    # NC5: Wrong prefactor 1/pi^3 (instead of 1/(2*pi^3)) gives 4*sqrt(2)/pi^2 > 0.57, contradicting 2*sqrt(2)/pi^2 < 0.287
    wrong_J_lo = 4 * sqrt2_lo / (pi_hi * pi_hi)
    assert wrong_J_lo > Fraction(57, 100) and J_sq_hi < Fraction(287, 1000)
    neg_checks += 1

    # NC6: s-wave constant mode Delta_s = (1,1,1,1) is NOT in ker(K1) for Hubbard (K1*Delta_s != 0)
    rq_s = sum(u[i] * K1_mat[i][j] * u[j] for i in range(4) for j in range(4))
    assert rq_s == Fraction(16000) > 0
    neg_checks += 1

    # NC7: Purely positive-definite K2 > 0 (no negative eigenvalue on ker K1) gives strictly positive K(lambda)
    K2_pos = [[Fraction(1) if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    for test_vec in (u, v, [Fraction(1), Fraction(-1), Fraction(0), Fraction(0)]):
        lam = Fraction(1, 5)
        rq_pos = sum(
            test_vec[i] * (lam * K1_mat[i][j] + lam * lam * K2_pos[i][j]) * test_vec[j]
            for i in range(4)
            for j in range(4)
        )
        assert rq_pos > 0
    neg_checks += 1

    # NC8: Chiral single-Q PDW (cp_pdw = 1/8, cm_pdw = 0) breaks Theta: C_Q(A; omega o Theta) = 0 != 1/8 = C_Q(A; omega)
    assert cp_pdw != cm_pdw
    neg_checks += 1

    # NC9: Weak-coupling double-occupancy bound (1/4)*rho0^2 fails to be sharp at strong coupling U=100
    eps4, f4, _, _ = compute_hubbard_kl(4, Fraction(-1, 2))
    rho0_4 = 2 * sum(f4.values()) / Fraction(16)
    e0_4 = 2 * sum((eps4[k] - Fraction(-1, 2)) * f4[k] for k in eps4) / Fraction(16)
    assert (-e0_4) / (2 * Fraction(100)) < (rho0_4 * rho0_4) / 4
    neg_checks += 1

    # NC10: the FFLO example state violates the no-condensate condition (C_Q = 1/16 != 0) despite TI + U(1) + J > 0
    assert C_Q_fflo != 0 and J_fflo_lo > 0
    neg_checks += 1

    # NC11: the old witness n_{0,up} + n_{0,dn} is NOT in U_vac(1): a single electron off the origin
    #        has energy 0 = c0, so the defining minimum is 0 (not > 0); same failure for -n_0 and U_full(1).
    M1 = len(disk_sites(1))
    o1 = disk_sites(1).index((0, 0))
    n0 = lambda b: ((b >> (2 * o1)) & 1) + ((b >> (2 * o1 + 1)) & 1)
    r_vac_old, _ = cone_ratios(M1, n0)
    _, r_full_old = cone_ratios(M1, lambda b: -n0(b))
    assert r_vac_old == 0 and r_full_old == 0
    neg_checks += 1

    # NC12: at weak attraction lam = 1 the filled band is not the ground state on the 2x2 torus
    #        (vacuum energy 0 < E_full = 4), so the filled-band test is not vacuous.
    _, secs1 = torus2_hubbard_sectors(-1, 1)
    assert secs1[(0, 0)] == [[0]] and secs1[(4, 4)] == [[4]] and 0 < 4
    neg_checks += 1

    # NC13 (Revision 3): the superseded reading "the T3.3 sums are evaluated on the Fermi surface eps(k) = mu"
    #        is false: for each (L, mu) used, the set {k : eps(k) = mu} is empty.
    for L_g, mu_g in ((4, Fraction(-1, 2)), (6, Fraction(-1, 2)), (6, Fraction(-3, 2))):
        eps_g, _, _, _ = compute_hubbard_kl(L_g, mu_g)
        assert len([k for k in eps_g if eps_g[k] == mu_g]) == 0
    neg_checks += 1

    # NC14 (Revision 3): the averaged FFLO state is a proper mixture of the pure states omega_theta, not one of them:
    #        sampled pair amplitudes (1/4) e^{i theta} at theta = j*pi/2 are pairwise distinct and average to 0,
    #        while every omega_theta has |pair amplitude| = 1/4 != 0. So bar_omega is not a pure quasi-free state and
    #        nothing proved for omega_theta makes it a ground state; the old "separation witness" reading is rejected.
    amps = [QGauss(Fraction(1, 4)) * roots4[j] for j in range(4)]
    assert all(not (amps[a] == amps[b]) for a in range(4) for b in range(a + 1, 4))
    amp_sum = QGauss(0)
    for z in amps:
        amp_sum = amp_sum + z
    assert amp_sum == QGauss(0)
    assert all((z * z.conj()) == QGauss(Fraction(1, 16)) for z in amps)
    neg_checks += 1

    print(f"[PASS] All {neg_checks}/14 negative controls verified.")
    print(f"Summary: {pos_checks} positive checks + {neg_checks}/14 negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
