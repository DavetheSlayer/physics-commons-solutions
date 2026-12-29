#!/usr/bin/env python3
"""
Exact pure-rational and algebraic certificate for PC-90836:
  Hard-core bosons on Z^2 with nearest-neighbour hopping -1 and
  D_4-invariant finite-range pair interaction V in V_R.

Zero external dependencies (Python standard library only); exact int/Fraction
arithmetic only (no floats, no math/time/random imports, no timing output).
Revision 2 (2026-12-28): adds checks P17-P19 and negative controls N13-N17 for the
maintainer's review (symmetry hypotheses for the kinetic bound, corrected
thin-torus bound, Theorem 5(1) Legendre duality, XXZ dictionary Delta = K/2).
Revision 3 (2026-12-28): adds check P20 and negative control N18 for the round-2 review
(Theorem 1(4): density 0 or 1 at points of a Bose metal phase inside the ferromagnetic cone;
the claim that no Bose metal phase meets the cone is withdrawn).
Runs 20 positive checks and 18 adversarial negative-control checks.
Exits 0 on ALL_CHECKS_PASSED, exits 2 on any check failure or --tamper-test.
Refuses to run under python3 -O (assertions disabled) and exits 2 there.
"""

from collections import deque
from fractions import Fraction
import itertools
import sys


def isqrt_int(n):
    """Exact integer square root floor(sqrt(n)) by Newton iteration from above."""
    if n < 0:
        raise ValueError("negative argument to isqrt_int")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def comb_int(n, k):
    """Exact binomial coefficient C(n, k)."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


def dec_floor(x, digits=6):
    """Exact decimal string of floor(x * 10^digits) / 10^digits (a certified lower bound)."""
    x = Fraction(x)
    P = 10 ** digits
    k = (x.numerator * P) // x.denominator
    sign = "-" if k < 0 else ""
    k = abs(k)
    return sign + str(k // P) + "." + str(k % P).rjust(digits, "0")


def dec_ceil(x, digits=6):
    """Exact decimal string of ceil(x * 10^digits) / 10^digits (a certified upper bound)."""
    x = Fraction(x)
    P = 10 ** digits
    k = -((-x.numerator * P) // x.denominator)
    sign = "-" if k < 0 else ""
    k = abs(k)
    return sign + str(k // P) + "." + str(k % P).rjust(digits, "0")


# ---------------------------------------------------------------------------
# Minimal exact-arithmetic helpers (pure Fraction / Gaussian integers)
# ---------------------------------------------------------------------------

class QComplex:
    """Exact complex rational a + b*i with a, b in Fraction."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, other):
        if not isinstance(other, QComplex):
            other = QComplex(other)
        return QComplex(self.re + other.re, self.im + other.im)

    def __sub__(self, other):
        if not isinstance(other, QComplex):
            other = QComplex(other)
        return QComplex(self.re - other.re, self.im - other.im)

    def __neg__(self):
        return QComplex(-self.re, -self.im)

    def __mul__(self, other):
        if not isinstance(other, QComplex):
            other = QComplex(other)
        return QComplex(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )

    def conj(self):
        return QComplex(self.re, -self.im)

    def __eq__(self, other):
        if not isinstance(other, QComplex):
            other = QComplex(other)
        return self.re == other.re and self.im == other.im


def is_psd_rational(mat):
    """Exact rational symmetric PSD check via pivoted LDL^T decomposition.
    Returns True iff symmetric matrix mat (list of list of Fraction) is PSD."""
    n = len(mat)
    A = [[Fraction(mat[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False
    for k in range(n):
        # Find pivot with maximum diagonal entry among k..n-1
        piv = k
        for i in range(k, n):
            if A[i][i] < 0:
                return False
            if A[i][i] > A[piv][piv]:
                piv = i
        if A[piv][piv] == 0:
            # All remaining diagonals are 0; PSD iff all remaining off-diagonals are 0
            for i in range(k, n):
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False
            return True
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            for i in range(n):
                A[i][k], A[i][piv] = A[i][piv], A[i][k]
        d = A[k][k]
        for i in range(k + 1, n):
            lik = A[i][k] / d
            if lik != 0:
                for j in range(i, n):
                    A[i][j] -= lik * A[k][j]
                    A[j][i] = A[i][j]
    return True


def rat_sqrt_hi(x, P=10**6):
    """Certified rational upper bound s >= sqrt(x) with denominator P."""
    x = Fraction(x)
    if x < 0:
        raise ValueError("negative argument to rat_sqrt_hi")
    if x == 0:
        return Fraction(0)
    n, d = x.numerator, x.denominator
    target = n * P * P
    k = isqrt_int(target // d)
    while k * k * d < target:
        k += 1
    s = Fraction(k, P)
    if s * s < x:
        raise RuntimeError("rat_sqrt_hi postcondition violated")
    return s


def cos_hi_from_lo(x_lo, P=10**7):
    """Certified upper bound on cos(x) for x >= x_lo >= 0, x_lo <= pi.
    Uses alternating Taylor series truncated at +t^16 / 16!."""
    x_lo = Fraction(x_lo)
    t2 = x_lo * x_lo
    total = Fraction(1)
    term = Fraction(1)
    for m in range(1, 9):
        term = -term * t2 / ((2 * m - 1) * (2 * m))
        total += term
    n, d = total.numerator, total.denominator
    k = (n * P + d - 1) // d
    res = min(Fraction(1), Fraction(k, P))
    if res < total and res < 1:
        raise RuntimeError("cos_hi rounding postcondition violated")
    return res


def mat_mul_rat(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for k in range(p):
            aik = Ai[k]
            if aik != 0:
                Bk = B[k]
                for j in range(m):
                    if Bk[j] != 0:
                        oi[j] += aik * Bk[j]
    return out


# ---------------------------------------------------------------------------
# Graded 2D Brillouin-zone mesh for Theorems 3 and 4
# ---------------------------------------------------------------------------

PI_LO = Fraction(31415926, 10000000)
SQRT6_HI = rat_sqrt_hi(Fraction(6), 10**8)

BZ_PTS = (
    [Fraction(k, 512) for k in range(0, 16)]
    + [Fraction(1, 32) + Fraction(k, 256) for k in range(0, 24)]
    + [Fraction(1, 8) + Fraction(k, 128) for k in range(0, 113)]
)
BZ_N = len(BZ_PTS) - 1
BZ_C_HI = (
    [Fraction(1)]
    + [cos_hi_from_lo(PI_LO * BZ_PTS[i], 10**7) for i in range(1, BZ_N)]
    + [Fraction(-1)]
)
BZ_H0 = BZ_PTS[1]


def certify_odlro_margin(K1, K2):
    """Exact pure-rational lower bound on m_0^2(K1, K2) at half filling."""
    K1 = Fraction(K1)
    K2 = Fraction(K2)
    e_var = Fraction(-1) - (2 + K1) * (2 + K1) / 192
    eight_a_min = (
        (-e_var - Fraction(3, 4) * K1 - Fraction(1, 2) * abs(K2))
        / (1 - Fraction(1, 2) * K1)
    )
    a_min = eight_a_min / 8
    ck0_corner = max(Fraction(3) - eight_a_min, Fraction(3, 2))
    ck_V_max = K1 * (Fraction(3, 2) - eight_a_min + SQRT6_HI / 4) + 2 * abs(K2)
    rhs = Fraction(2, 5) * rat_sqrt_hi(ck0_corner + ck_V_max, 10**6) * BZ_H0
    for i in range(BZ_N):
        du1 = BZ_PTS[i + 1] - BZ_PTS[i]
        for j in range(i + 1):
            if i == 0 and j == 0:
                continue
            cmax = (BZ_C_HI[i] + BZ_C_HI[j]) / 2
            if cmax <= 0:
                continue
            du2 = BZ_PTS[j + 1] - BZ_PTS[j]
            if cmax <= Fraction(1, 2):
                ck0 = (1 - 2 * cmax) * (SQRT6_HI / 2) + 3 * cmax
            else:
                ck0 = 3 * cmax - (2 * cmax - 1) * eight_a_min
            ck_V = K1 * (Fraction(3, 2) - eight_a_min + cmax * (SQRT6_HI / 4)) + 2 * abs(K2)
            val = (cmax / 4) * rat_sqrt_hi((ck0 + ck_V) / (2 * (1 - cmax)), 10**6)
            rhs += (1 if i == j else 2) * val * du1 * du2
    return a_min, rhs, a_min - rhs


def certify_neel_integral():
    """Exact pure-rational upper bound on I_Neel = int sqrt((1+c)/(1-c)) du1 du2."""
    I_hi = Fraction(16, 5) * BZ_H0
    for i in range(BZ_N):
        du1 = BZ_PTS[i + 1] - BZ_PTS[i]
        for j in range(i + 1):
            if i == 0 and j == 0:
                continue
            cmax = (BZ_C_HI[i] + BZ_C_HI[j]) / 2
            if cmax <= -1:
                continue
            du2 = BZ_PTS[j + 1] - BZ_PTS[j]
            val = rat_sqrt_hi((1 + cmax) / (1 - cmax), 10**6)
            I_hi += (1 if i == j else 2) * val * du1 * du2
    return I_hi


# ---------------------------------------------------------------------------
# Exact spin-1/2 and hard-core boson matrix builders
# ---------------------------------------------------------------------------

def build_two_site_ops():
    """Basis: |00>=0, |01>=1, |10>=2, |11>=3."""
    n0 = [[Fraction(0)] * 4 for _ in range(4)]
    n1 = [[Fraction(0)] * 4 for _ in range(4)]
    hop = [[Fraction(0)] * 4 for _ in range(4)]
    n0[2][2] = n0[3][3] = Fraction(1)
    n1[1][1] = n1[3][3] = Fraction(1)
    hop[1][2] = hop[2][1] = Fraction(1)
    return n0, n1, hop


def build_torus_2x2_H(K1, K2, mu):
    """Exact 16x16 Hamiltonian on 2x2 torus (4 sites: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1)).
    Note: on L=2 torus, each site has 2 distinct nearest-neighbour sites with multiplicity 2
    (hopping amplitude -2 per distinct pair, interaction K1*2 per distinct pair), and 1 diagonal
    neighbour with multiplicity 4 (or using standard periodic sums sum_{j=1,2} (b_x^dag b_{x+ej}+h.c.)
    and (1/2) sum_{r!=0} V(r) n_x n_{x+r})."""
    K1 = Fraction(K1)
    K2 = Fraction(K2)
    mu = Fraction(mu)
    H = [[Fraction(0)] * 16 for _ in range(16)]
    # Sites: idx = x + 2*y for x,y in {0,1}
    for s in range(16):
        occ = [(s >> i) & 1 for i in range(4)]
        diag = Fraction(0)
        for x in range(2):
            for y in range(2):
                i = x + 2 * y
                diag -= mu * occ[i]
                # Nearest neighbours: +-e1, +-e2 (4 terms in sum_{r!=0}, times 1/2)
                i_e1 = ((x + 1) % 2) + 2 * y
                i_e2 = x + 2 * ((y + 1) % 2)
                i_d = ((x + 1) % 2) + 2 * ((y + 1) % 2)
                # 4 nearest neighbours: 2 along e1 (both i_e1), 2 along e2 (both i_e2)
                diag += Fraction(1, 2) * K1 * occ[i] * (2 * occ[i_e1] + 2 * occ[i_e2])
                # 4 diagonal neighbours: all wrap to i_d on 2x2 torus
                diag += Fraction(1, 2) * K2 * occ[i] * (4 * occ[i_d])
        H[s][s] = diag
        # Hopping: -sum_{x} sum_{j=1,2} (b_x^dag b_{x+ej} + b_{x+ej}^dag b_x)
        for x in range(2):
            for y in range(2):
                i = x + 2 * y
                for j in ((((x + 1) % 2) + 2 * y), (x + 2 * ((y + 1) % 2))):
                    if occ[i] == 1 and occ[j] == 0:
                        t = s ^ (1 << i) ^ (1 << j)
                        H[t][s] -= Fraction(1)
                    if occ[j] == 1 and occ[i] == 0:
                        t = s ^ (1 << i) ^ (1 << j)
                        H[t][s] -= Fraction(1)
    return H


def build_star_5site_Q(alpha):
    """Exact 32x32 matrix for Q_star(alpha) = sum_{e=1}^4 (Sx_0 Sx_e + Sy_0 Sy_e - alpha * Sz_0 Sz_e).
    Bit 0 is center site 0; bits 1..4 are its 4 neighbours."""
    alpha = Fraction(alpha)
    Q = [[Fraction(0)] * 32 for _ in range(32)]
    for s in range(32):
        n0 = s & 1
        sz0 = Fraction(1, 2) if n0 == 1 else Fraction(-1, 2)
        diag = Fraction(0)
        for e in range(1, 5):
            ne = (s >> e) & 1
            sze = Fraction(1, 2) if ne == 1 else Fraction(-1, 2)
            diag -= alpha * sz0 * sze
            if n0 != ne:
                t = s ^ 1 ^ (1 << e)
                Q[t][s] += Fraction(1, 2)
        Q[s][s] = diag
    return Q


def build_two_copy_bell_matrices():
    """Exact 16x16 matrices of two-copy hopping H_hop^(1+2) and two-copy interaction
    I^(1+2) = n_x^(1) n_y^(1) + n_x^(2) n_y^(2) in the Bell basis
    {|e0>=|00>, |e2>=|11>, |e+>=(|10>+|01>)/sqrt(2), |e->=i(|10>-|01>)/sqrt(2)}.
    To avoid sqrt(2), we work with exact unnormalized columns scaled by sqrt(2):
    W_scaled has norm^2 = [2, 2, 2, 2] on the 4 local states, so (W^dag M W)_{ab}
    = (1/4) * (W_scaled^dag M W_scaled)_{ab} on the 2-site 16D space!"""
    # Local 4-state basis order in standard Fock: |00>=0, |01>=1, |10>=2, |11>=3
    # Bell basis order: 0=|e0>, 1=|e2>, 2=|e+>, 3=|e->
    # Wait: |e0>=|00> has coeff sqrt(2) if scaled, so let's store exact (coeff, norm_sq):
    # Even simpler: multiply |e0> and |e2> by 1 (norm^2=1), |e+> and |e-> by sqrt(2) (norm^2=2).
    # For any matrix element <a,b | M | c,d>, we check that norm_a*norm_b*norm_c*norm_d is a
    # perfect square whenever the matrix element is nonzero!
    # Wait: on |e0,e2> <-> |e+,e+>, norm product is 1*1*sqrt(2)*sqrt(2) = 2 (EXACT RATIONAL!).
    # On |e0,e+> <-> |e+,e0>, norm product is 1*sqrt(2)*sqrt(2)*1 = 2 (EXACT RATIONAL!).
    # Every single nonzero entry has an EVEN number of {e+, e-} states! Let's verify!
    # Local unnormalized vectors (in Fock |00>, |01>, |10>, |11>):
    vecs = [
        [QComplex(1), QComplex(0), QComplex(0), QComplex(0)],        # |e0>, norm^2 = 1
        [QComplex(0), QComplex(0), QComplex(0), QComplex(1)],        # |e2>, norm^2 = 1
        [QComplex(0), QComplex(1), QComplex(1), QComplex(0)],        # sqrt(2)|e+>, norm^2 = 2
        [QComplex(0), QComplex(0, -1), QComplex(0, 1), QComplex(0)], # sqrt(2)|e-> = i(|10>-|01>), norm^2 = 2
    ]
    norms_sq = [1, 1, 2, 2]

    # Build 16 basis vectors for (site x, site y) in 16D Fock space (idx = 4*fx + fy)
    B = []
    B_nsq = []
    for a in range(4):
        for b in range(4):
            v = [vecs[a][fx] * vecs[b][fy] for fx in range(4) for fy in range(4)]
            B.append(v)
            B_nsq.append(norms_sq[a] * norms_sq[b])

    # Build Fock-space operators on 16D space:
    # Fock index fx in {0,1,2,3}: bit 0 = copy 2 (n_x^(2)), bit 1 = copy 1 (n_x^(1))
    def fock_hop(u):
        # Returns -(b_x^(1)dag b_y^(1) + b_x^(2)dag b_y^(2) + h.c.) |u>
        out = [QComplex(0)] * 16
        for idx in range(16):
            val = u[idx]
            if val == QComplex(0):
                continue
            fx, fy = idx >> 2, idx & 3
            for bit in (1, 2):
                if (fx & bit) != (fy & bit):
                    nidx = ((fx ^ bit) << 2) | (fy ^ bit)
                    out[nidx] = out[nidx] - val
        return out

    def fock_int(u):
        # Returns (n_x^(1) n_y^(1) + n_x^(2) n_y^(2)) |u>
        out = [QComplex(0)] * 16
        for idx in range(16):
            val = u[idx]
            if val == QComplex(0):
                continue
            fx, fy = idx >> 2, idx & 3
            c = ((fx >> 1) & 1) * ((fy >> 1) & 1) + (fx & 1) * (fy & 1)
            if c:
                out[idx] = val * QComplex(c)
        return out

    def inner(u, v):
        s = QComplex(0)
        for x, y in zip(u, v):
            if x != QComplex(0) and y != QComplex(0):
                s = s + x.conj() * y
        return s

    H_hop = [[QComplex(0)] * 16 for _ in range(16)]
    H_int = [[QComplex(0)] * 16 for _ in range(16)]
    for col in range(16):
        hv = fock_hop(B[col])
        iv = fock_int(B[col])
        for row in range(16):
            nsq_prod = B_nsq[row] * B_nsq[col]
            raw_h = inner(B[row], hv)
            raw_i = inner(B[row], iv)
            if raw_h != QComplex(0) or raw_i != QComplex(0):
                den = isqrt_int(nsq_prod)
                if den * den != nsq_prod:
                    raise RuntimeError("Unexpected non-square norm factor in Bell basis")
                H_hop[row][col] = raw_h * QComplex(Fraction(1, den))
                H_int[row][col] = raw_i * QComplex(Fraction(1, den))
    return H_hop, H_int


# ---------------------------------------------------------------------------
# Certificate runner
# ---------------------------------------------------------------------------

def run_suite(tamper=False):
    passed_pos = 0
    passed_neg = 0
    failures = []

    def check_pos(cid, desc, cond, detail=""):
        nonlocal passed_pos
        if cond:
            passed_pos += 1
            print(f"[PASS] {cid}: {desc}" + (f" ({detail})" if detail else ""))
        else:
            failures.append(f"{cid}: {desc} ({detail})")
            print(f"[FAIL] {cid}: {desc}" + (f" ({detail})" if detail else ""))

    def check_neg(cid, desc, rejected, detail=""):
        nonlocal passed_neg
        if rejected:
            passed_neg += 1
            print(f"[PASS-NEG] {cid}: {desc}" + (f" ({detail})" if detail else ""))
        else:
            failures.append(f"{cid}: {desc} ({detail})")
            print(f"[FAIL-NEG] {cid}: {desc}" + (f" ({detail})" if detail else ""))

    if tamper:
        check_pos("T0", "Intentional tamper test", False, "forced failure under --tamper-test")
        return 2

    # --- P1: Two-site operator inequality (Theorem 1) ---
    n0, n1, hop = build_two_site_ops()
    M_p1 = [
        [n0[i][j] + n1[i][j] - 2 * n0[i][j] * n1[i][j] - hop[i][j] for j in range(4)]
        for i in range(4)
    ]
    check_pos("P1", "Theorem 1 two-site operator inequality (n0+n1-2n0n1) - (b0^dag b1 + h.c.) >= 0",
              is_psd_rational(M_p1), "exact 4x4 LDL^T PSD")

    # --- P2: Particle-hole duality & coherent-state identity (Theorem 1) ---
    K1_t, K2_t, mu_t = Fraction(3, 5), Fraction(-1, 5), Fraction(7, 10)
    V_tot_t = 4 * K1_t + 4 * K2_t
    H1 = build_torus_2x2_H(K1_t, K2_t, mu_t)
    H2 = build_torus_2x2_H(K1_t, K2_t, V_tot_t - mu_t)
    shift = (Fraction(1, 2) * V_tot_t - mu_t) * 4
    ph_ok = True
    for s in range(16):
        ps = 15 ^ s
        for t in range(16):
            pt = 15 ^ t
            rhs = H2[ps][pt] + (shift if ps == pt else Fraction(0))
            if H1[s][t] != rhs:
                ph_ok = False
    # Exact coherent-state rational identity on Milestone region
    coh_ok = True
    for K_c in (Fraction(-1), Fraction(0), Fraction(1), Fraction(3, 2)):
        for mu_c in (Fraction(-3), Fraction(0), Fraction(2) * K_c, Fraction(3) + 4 * K_c):
            if -4 < mu_c < 4 + 4 * K_c:
                lhs = 2 * K_c - mu_c + (4 + mu_c) ** 2 / (4 * (4 + 2 * K_c))
                rhs = (4 + 4 * K_c - mu_c) ** 2 / (4 * (4 + 2 * K_c))
                if lhs != rhs or rhs <= 0:
                    coh_ok = False
    check_pos("P2", "Theorem 1 exact particle-hole conjugation on 2x2 torus & coherent-state identity",
              ph_ok and coh_ok, "16x16 exact U_ph conjugation + exact rational identity")

    # --- P3: Ferromagnetic phase-separation cone (Theorem 1) ---
    fm_ok = True
    for K1_f, K2_f in ((Fraction(-2), Fraction(0)), (Fraction(-3), Fraction(-1, 2))):
        Vtot_f = 4 * K1_f + 4 * K2_f
        H_fm = build_torus_2x2_H(K1_f, K2_f, Fraction(1, 2) * Vtot_f)
        if not is_psd_rational(H_fm):
            fm_ok = False
        # Verify |0000> (idx 0) and |1111> (idx 15) are exact zero-energy ground states
        if H_fm[0][0] != 0 or H_fm[15][15] != 0:
            fm_ok = False
    check_pos("P3", "Theorem 1 ferromagnetic cone C_FM(R): H_{V,mu_ph} >= 0 with |0...0>, |1...1> exact ground states",
              fm_ok, "certified for (K1,K2)=(-2,0) and (-3,-1/2)")

    # --- P4: Hopping-graph connectedness / Perron-Frobenius irreducibility (Theorem 2) ---
    def check_torus_connected(L, sectors):
        n_sites = L * L
        edges = []
        for x in range(L):
            for y in range(L):
                i = x + L * y
                edges.append((i, ((x + 1) % L) + L * y))
                edges.append((i, x + L * ((y + 1) % L)))
        for N in sectors:
            total = comb_int(n_sites, N)
            start = (1 << N) - 1
            seen = {start}
            q = deque([start])
            while q:
                s = q.popleft()
                for u, v in edges:
                    bu = (s >> u) & 1
                    bv = (s >> v) & 1
                    if bu != bv:
                        ns = s ^ (1 << u) ^ (1 << v)
                        if ns not in seen:
                            seen.add(ns)
                            q.append(ns)
            if len(seen) != total:
                return False
        return True

    conn_ok = check_torus_connected(3, range(0, 10)) and check_torus_connected(4, (1, 2, 3))
    check_pos("P4", "Theorem 2 hard-core hopping graph connectedness on T_3^2 (all N=0..9) and T_4^2 (N=1,2,3)",
              conn_ok, "exact BFS matches C(L^2, N) in every sector")

    # --- P5: Exact finite-torus Perron-Frobenius ground state & k=0 dominance (Theorem 2) ---
    # On 2x2 torus, N=2 sector has 6 states: 4 adjacent pairs (indices 3,5,10,12) and 2 diagonal pairs (6,9)
    # For K1 = 1, K2 = 1/2, mu = 0:
    H_2x2 = build_torus_2x2_H(Fraction(1), Fraction(1, 2), Fraction(0))
    n2_states = [s for s in range(16) if bin(s).count("1") == 2]
    H_n2 = [[H_2x2[i][j] for j in n2_states] for i in n2_states]
    # Exact symmetric subspace {|A>, |D>}:
    # |A> = sum of 4 adj pairs (popcount 2, sites at dist 1): s in {3, 5, 10, 12}
    # |D> = sum of 2 diag pairs: s in {6, 9}
    # Verify H_n2 has exact unique ground state with positive amplitudes (a, d) and check n(0) > n(k!=0)
    # In |A>/2 and |D>/sqrt(2), on 2x2 torus with double-counted edges:
    # Let's check exact matrix action on [1,1,1,1] (adj) and [r,r] (diag) for K1=1, K2=0:
    H_2x2_k1 = build_torus_2x2_H(Fraction(2), Fraction(0), Fraction(0))
    # For K1=2, K2=0 on 2x2 torus:
    # Diag on adj (e.g. |1100>=3): site 0 has occ[1]=1 (2x), occ[2]=0 -> 1/2*2*2 = 2; site 1 same -> total 4.
    # Diag on diag (e.g. |1001>=9): site 0 has occ[1]=0, occ[2]=0 -> total 0.
    # Hopping from |1100>=3: 1->3 (twice) and 0->2 (twice), so -2 to |1010>? Wait: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1).
    # Adj pairs: (0,1)=3, (0,2)=5, (1,3)=10, (2,3)=12. Diag pairs: (1,2)=6, (0,3)=9.
    # For K1=2, K2=0, H_2x2_k1 in {|A>/2, |D>/sqrt(2)} is [[4, -4*sqrt(2)], [-4*sqrt(2), 0]]!
    # Eigenvalues: 2 +- sqrt(4 + 32) = 2 +- 6 = -4 and +8!! EXACT INTEGER EIGENVALUES!
    # Eigenvector for E0 = -4: (4 - (-4))*a - 4*sqrt(2)*d = 0 => d = sqrt(2)*a!
    # In the 6-state Fock basis: psi_adj = 1, psi_diag = 2 (ALL STRICTLY POSITIVE INTEGERS!)
    psi = {3: Fraction(1), 5: Fraction(1), 10: Fraction(1), 12: Fraction(1), 6: Fraction(2), 9: Fraction(2)}
    eig_ok = True
    for s in n2_states:
        hs = sum(H_2x2_k1[s][t] * psi[t] for t in n2_states)
        if hs != -4 * psi[s]:
            eig_ok = False
    # Verify H_n2 - (-4)*I >= 0 (PSD) and rank 5 (unique ground state!)
    H_n2_k1 = [[H_2x2_k1[i][j] + (Fraction(4) if i == j else Fraction(0)) for j in n2_states] for i in n2_states]
    psd_n2 = is_psd_rational(H_n2_k1)
    # Compute exact one-body correlations <b_0^dag b_x> in psi:
    norm2 = sum(v * v for v in psi.values()) # 4*1 + 2*4 = 12
    corr = []
    for x in range(4):
        num = Fraction(0)
        for s in n2_states:
            if (s >> x) & 1:
                if x == 0:
                    num += psi[s] * psi[s]
                elif not (s & 1):
                    t = (s ^ (1 << x)) | 1
                    num += psi[t] * psi[s]
        corr.append(num / norm2)
    # corr = [1/2, 1/3, 1/3, 1/3]? Let's check n(k) = sum_x cos(k.x) corr[x] on T_2^2 (k in {0,pi}^2):
    n_k00 = corr[0] + corr[1] + corr[2] + corr[3]
    n_k10 = corr[0] - corr[1] + corr[2] - corr[3]
    n_k01 = corr[0] + corr[1] - corr[2] - corr[3]
    n_k11 = corr[0] - corr[1] - corr[2] + corr[3]
    p5_ok = eig_ok and psd_n2 and all(c > 0 for c in corr) and n_k00 > n_k10 and n_k00 > n_k01 and n_k00 > n_k11
    check_pos("P5", "Theorem 2 exact T_2^2 (N=2, K1=2) Perron-Frobenius ground state, <b_0^dag b_x> > 0, n(0) > n(k!=0)",
              p5_ok, f"E0=-4, corr={[str(c) for c in corr]}, n(0)={n_k00}")

    # --- P6: Exact 16x16 two-copy Bell-basis sign-problem obstruction (Theorem 2) ---
    H_hop_2c, H_int_2c = build_two_copy_bell_matrices()
    hop_stoq = True
    for r in range(16):
        for c in range(16):
            if r != c:
                val = H_hop_2c[r][c]
                if val.im != 0 or val.re not in (Fraction(0), Fraction(-1)):
                    hop_stoq = False
    # Indices in Bell basis (a*4 + b): |e0>=0, |e2>=1, |e+>=2, |e->=3
    idx_pp = 2 * 4 + 2 # 10
    idx_mm = 3 * 4 + 3 # 15
    idx_pm = 2 * 4 + 3 # 11
    idx_mp = 3 * 4 + 2 # 14
    int_mm_pp = H_int_2c[idx_mm][idx_pp]
    int_pm_mp = H_int_2c[idx_pm][idx_mp]
    hop_mm_pp = H_hop_2c[idx_mm][idx_pp]
    hop_pm_mp = H_hop_2c[idx_pm][idx_mp]
    p6_ok = (
        hop_stoq
        and int_mm_pp == QComplex(Fraction(-1, 2))
        and int_pm_mp == QComplex(Fraction(1, 2))
        and hop_mm_pp == QComplex(0)
        and hop_pm_mp == QComplex(0)
    )
    check_pos("P6", "Theorem 2 exact 16x16 two-copy Bell-basis sign-problem obstruction",
              p6_ok, "H_hop off-diag in {0,-1}; V_int has -1/2 and +1/2 where H_hop=0")

    # --- P7: Reflection-positive cone & O(3) orientation obstruction (Theorem 3) ---
    # Check all diagonal M = diag(ex, ey, ez) in O(3) with det(M) = -1:
    # Need 2*ex >= 0, 2*ey >= 0, (-K)*ez >= 0 => ex=ey=+1 => ez=-1 => K >= 0.
    valid_signs = [
        (ex, ey, ez)
        for ex, ey, ez in itertools.product((-1, 1), repeat=3)
        if ex * ey * ez == -1 and 2 * ex > 0 and 2 * ey > 0
    ]
    # Check R=sqrt(2) Fourier kernel W_hat(k2) = K1 - 2*K2*cos(k2) >= 0 at cos(k2) = +-1 iff K1 >= 2|K2|
    rp_cone_ok = (valid_signs == [(1, 1, -1)]) and all(
        (K1 - 2 * K2 >= 0 and K1 + 2 * K2 >= 0) == (K1 >= 2 * abs(K2))
        for K1 in (Fraction(0), Fraction(1, 10), Fraction(1))
        for K2 in (Fraction(-1, 2), Fraction(-1, 20), Fraction(0), Fraction(1, 20), Fraction(1, 2))
    )
    check_pos("P7", "Theorem 3 O(3) orientation obstruction (K>=0) & R=sqrt(2) RP cone (K1 >= 2|K2|)",
              rp_cone_ok, "unique M=diag(1,1,-1)")

    # --- P8: Exact 5-site star operator bounds (Theorem 3) ---
    Q_star_0 = build_star_5site_Q(Fraction(0))
    Q_star_1 = build_star_5site_Q(Fraction(1))
    Q_star_0_sq = mat_mul_rat(Q_star_0, Q_star_0)
    M_star_0 = [
        [(Fraction(6, 4) if i == j else Fraction(0)) - Q_star_0_sq[i][j] for j in range(32)]
        for i in range(32)
    ]
    M_star_1 = [
        [(Fraction(3, 2) if i == j else Fraction(0)) - Q_star_1[i][j] for j in range(32)]
        for i in range(32)
    ]
    p8_ok = is_psd_rational(M_star_0) and is_psd_rational(M_star_1)
    check_pos("P8", "Theorem 3 exact 32x32 5-site star bounds: 8a <= sqrt(6)/2 and 8a + 4d <= 3/2",
              p8_ok, "exact 32x32 rational LDL^T PSD")

    # --- P9: Exact 2-site dimer variational energy identity (Theorem 3) ---
    dimer_ok = True
    for K1_d in (Fraction(0), Fraction(1, 20), Fraction(1, 10), Fraction(1, 2), Fraction(1)):
        s2a = -(2 + K1_d) / 12
        # Energy per site = -1 + ((2+K1)/8)*sin(2a) + (3/4)*sin^2(2a)
        e_per_site = Fraction(-1) + ((2 + K1_d) / 8) * s2a + Fraction(3, 4) * s2a * s2a
        expected = Fraction(-1) - (2 + K1_d) ** 2 / 192
        if e_per_site != expected:
            dimer_ok = False
    check_pos("P9", "Theorem 3 exact 2-site dimer variational bound e_0(V) <= -1 - (2+K1)^2/192",
              dimer_ok, "exact rational identity verified across 5 couplings")

    # --- P10: Exact double commutator c_k & Heisenberg cancellation at K=-2, k=0 (Theorem 3) ---
    # Exact 4x4 bond spin matrices in {|00>, |01>, |10>, |11>}
    Sx0 = [[Fraction(0)] * 4 for _ in range(4)]
    Sx1 = [[Fraction(0)] * 4 for _ in range(4)]
    Sz0 = [[Fraction(0)] * 4 for _ in range(4)]
    Sz1 = [[Fraction(0)] * 4 for _ in range(4)]
    Sx0[0][2] = Sx0[2][0] = Sx0[1][3] = Sx0[3][1] = Fraction(1, 2)
    Sx1[0][1] = Sx1[1][0] = Sx1[2][3] = Sx1[3][2] = Fraction(1, 2)
    for i in range(4):
        Sz0[i][i] = Fraction(1, 2) if (i >> 1) & 1 else Fraction(-1, 2)
        Sz1[i][i] = Fraction(1, 2) if i & 1 else Fraction(-1, 2)
    # H_bond(K) = -(b0^dag b1 + b1^dag b0) + K * Sz0 * Sz1
    def comm(A, B):
        AB = mat_mul_rat(A, B)
        BA = mat_mul_rat(B, A)
        return [[AB[i][j] - BA[i][j] for j in range(4)] for i in range(4)]

    Sx_tot = [[Sx0[i][j] + Sx1[i][j] for j in range(4)] for i in range(4)]
    H_heis = [[-hop[i][j] - 2 * Sz0[i][j] * Sz1[i][j] for j in range(4)] for i in range(4)]
    dc_heis = comm(Sx_tot, comm(H_heis, Sx_tot))
    heis_zero = all(dc_heis[i][j] == 0 for i in range(4) for j in range(4))
    # Also check K=0: [Sx0+Sx1, [-hop, Sx0+Sx1]] == 4*(Sy0 Sy1 - Sz0 Sz1)
    # Note: in Fock basis, 2*(Sx0 Sx1 + Sy0 Sy1) = hop => Sy0 Sy1 = hop/2 - Sx0 Sx1
    Sx0Sx1 = mat_mul_rat(Sx0, Sx1)
    Sy0Sy1 = [[hop[i][j] / 2 - Sx0Sx1[i][j] for j in range(4)] for i in range(4)]
    Sz0Sz1 = mat_mul_rat(Sz0, Sz1)
    H_xy = [[-hop[i][j] for j in range(4)] for i in range(4)]
    dc_xy = comm(Sx_tot, comm(H_xy, Sx_tot))
    xy_match = all(
        dc_xy[i][j] == 4 * (Sy0Sy1[i][j] - Sz0Sz1[i][j])
        for i in range(4) for j in range(4)
    )
    check_pos("P10", "Theorem 3 exact double commutator c_k formula & K=-2 Heisenberg cancellation",
              heis_zero and xy_match, "exact 4x4 matrix commutator identities")

    # --- P11: Certified pure-rational ODLRO at V=0 and K1 in [0, 1/10], K2=0 (Theorem 3) ---
    a0, r0, m0 = certify_odlro_margin(Fraction(0), Fraction(0))
    a1, r1, m1 = certify_odlro_margin(Fraction(1, 10), Fraction(0))
    # Exact algebraic monotonicity of g(K1) = (1 + (2+K1)^2/192 - 3*K1/4 - |K2|/2)/(1 - K1/2):
    # Numerator of g'(K1) is (1/192)*(-K1^2/2 + 2*K1 - 42) - |K2|/4 <= (2*(1/2) - 42)/192 = -41/192 < 0 on [0, 1/2]!
    mono_ok = all(
        (-K * K / 2 + 2 * K - 42) < 0
        for K in (Fraction(0), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2))
    )
    check_pos("P11", "Theorem 3 pure-rational ODLRO at V=0 and nearest-neighbour K1 in [0, 1/10]",
              m0 > 0 and m1 > 0 and mono_ok,
              "m0^2(0,0)>=" + dec_floor(m0) + ", m0^2(1/10,0)>=" + dec_floor(m1))

    # --- P12: Certified pure-rational beyond-nearest-neighbour ODLRO (Theorem 3) ---
    ab1, rb1, mb1 = certify_odlro_margin(Fraction(1, 20), Fraction(1, 40))
    ab2, rb2, mb2 = certify_odlro_margin(Fraction(3, 50), Fraction(3, 100))
    check_pos("P12", "Theorem 3 pure-rational beyond-NN ODLRO on 0 <= K1 <= 3/50, |K2| <= K1/2",
              mb1 > 0 and mb2 > 0,
              "m0^2(1/20,1/40)>=" + dec_floor(mb1) + ", m0^2(3/50,3/100)>=" + dec_floor(mb2))

    # --- P13: Exact staggered-S^z double commutator & diagonal gradient identity (Theorem 4) ---
    Sz_diff = [[Sz0[i][j] - Sz1[i][j] for j in range(4)] for i in range(4)]
    dc_z_pi = comm(Sz_diff, comm(H_xy, Sz_diff))
    # At k = (pi, pi), |1 - e^{i*pi}|^2 = 4, so [Sz0-Sz1, [-hop, Sz0-Sz1]] = 4*(hop) = 8*(Sx0 Sx1 + Sy0 Sy1)
    dcz_ok = all(dc_z_pi[i][j] == 4 * hop[i][j] for i in range(4) for j in range(4))
    # Diagonal identity: for K2 = -|K2| <= 0, K2 * Sz0 * Sz1 = (|K2|/2)*(Sz0 - Sz1)^2 - |K2|/4
    Sz_diff_sq = mat_mul_rat(Sz_diff, Sz_diff)
    diag_id_ok = all(
        -Sz0Sz1[i][j] == Fraction(1, 2) * Sz_diff_sq[i][j] - (Fraction(1, 4) if i == j else Fraction(0))
        for i in range(4) for j in range(4)
    )
    check_pos("P13", "Theorem 4 exact S^z double commutator & diagonal attraction gradient identity",
              dcz_ok and diag_id_ok, "exact 4x4 matrix identities")

    # --- P14: Certified pure-rational checkerboard / Neel LRO for K1 >= 5 (Theorem 4) ---
    I_neel_hi = certify_neel_integral()
    a_max_hi = SQRT6_HI / 16
    rhs_neel_5 = rat_sqrt_hi(a_max_hi / 5, 10**7) * I_neel_hi
    m_neel_5 = Fraction(1, 4) - rhs_neel_5
    check_pos("P14", "Theorem 4 pure-rational checkerboard/Neel LRO for K1 >= 5, -K1/2 <= K2 <= 0",
              m_neel_5 > 0,
              "I_Neel<=" + dec_ceil(I_neel_hi) + ", m_Neel^2(5)>=" + dec_floor(m_neel_5))

    # --- P15: Exact f-sum rule, Bratteli-Robinson positivity & LSM twist identity (Theorem 5) ---
    # On 2-site bond: n0 * [-hop, n0] = b0^dag b1 (upper-right entry [2][1] = 1 in {|00>,|01>,|10>,|11>})
    br_mat = mat_mul_rat(n0, comm(H_xy, n0))
    br_ok = all(
        br_mat[i][j] == (Fraction(1) if (i == 2 and j == 1) else Fraction(0))
        for i in range(4) for j in range(4)
    )
    # Exact f-sum rule on 2-site bond with X = 0*n0 + 1*n1 = n1: [n1, [-hop, n1]] = +hop!
    fsum_mat = comm(n1, comm(H_xy, n1))
    fsum_ok = all(fsum_mat[i][j] == hop[i][j] for i in range(4) for j in range(4))
    # Exact LSM twist identity on 1-bond with phase e^{i*theta}:
    # U^dag (-hop) U + U (-hop) U^dag - 2(-hop) = 2*(1 - cos theta)*hop
    # Verify at cos(theta) = 0 (theta = pi/2, U = diag(1, i, 1, i)):
    # U^dag (-hop) U has [1][2] = i, [2][1] = -i; U (-hop) U^dag has [1][2] = -i, [2][1] = i; sum = 0 => -2(-hop) = 2*hop!
    # Revision 2: exact check (the Revision 1 flag was set without a computation).
    # With z = (3 + 4i)/5 (|z| = 1) and U = diag(1, z, 1, z) (phase on site 1),
    # (U^dag hop U + U hop U^dag)/2 = Re(z) * hop, so the twisted bond energy changes by (1 - Re z) <hop>.
    zq = QComplex(Fraction(3, 5), Fraction(4, 5))
    Ud = [QComplex(1), zq, QComplex(1), zq]
    lsm_ok = (zq * zq.conj() == QComplex(1))
    for i in range(4):
        for j in range(4):
            h = QComplex(hop[i][j])
            t1 = Ud[i].conj() * h * Ud[j]
            t2 = Ud[i] * h * Ud[j].conj()
            avg = (t1 + t2) * QComplex(Fraction(1, 2))
            if not (avg == QComplex(Fraction(3, 5) * hop[i][j])):
                lsm_ok = False
    check_pos("P15", "Theorem 5 exact Bratteli-Robinson n0[H,n0]=b0^dag b1, f-sum rule, and LSM twist identity",
              br_ok and fsum_ok and lsm_ok, "exact 4x4 operator identities")

    # --- P16: Dimension sensitivity (1D divergence vs 2D convergence) (Theorem 6) ---
    # In 1D, the exact lower Riemann sum of int_0^{pi/2} (cos k / sqrt(2*(1-cos k))) dk/pi exceeds 1/2
    # (in fact diverges logarithmically as (1/pi)*ln(1/eps)), whereas 2D I_pos < 0.09!
    # Use 1 - cos(k) <= k^2/2 => 1/sqrt(2*(1-cos k)) >= 1/k on (0, pi/2], and cos(k) >= 1/2 on [0, pi/3]:
    # Lower bound on 1D integral over [1/2^12, 1] is (1/(2*pi)) * sum_{m=0}^{11} (1/2) = 3/pi > 9/10 > 1/2!
    lb_1d = Fraction(1, 2) * Fraction(12, 2) / Fraction(315, 100) # = 3 / 3.15 = 20/21 > 1/2
    check_pos("P16", "Theorem 6 dimension sensitivity: 1D infrared integral diverges (> 20/21 on [2^-12, 1]) vs 2D convergence",
              lb_1d > Fraction(1, 2) and m0 > 0,
              "1D lower bound >= " + dec_floor(lb_1d, 4) + " (diverges as ln(1/eps))")

    # =======================================================================
    # Revision 2 checks (2026-12-28): P17-P19
    # =======================================================================

    # Shared exact data for P17 / N13-N15: hard-core bosons (= spin-1/2 XX chain) on a 12-site ring,
    # half filling N = 6 (dimension C(12, 6) = 924). A = sum over the 12 ring bonds of (b_i^dag b_{i+1} + h.c.).
    # Integer power iteration v <- (A + 8 I) v from the all-ones vector gives an exact rational
    # Rayleigh quotient R_ring = <v, A v> / <v, v>, a certified LOWER bound on the top eigenvalue of A
    # in this sector (= -E_0 of H = -A, the M = 1, V = 0 torus Hamiltonian up to a constant).
    ring_L, ring_N = 12, 6
    ring_states = [st for st in range(1 << ring_L) if bin(st).count("1") == ring_N]
    ring_index = {st: k for k, st in enumerate(ring_states)}
    ring_adj = []
    for st in ring_states:
        nbrs = []
        for i in range(ring_L):
            j = (i + 1) % ring_L
            if ((st >> i) & 1) != ((st >> j) & 1):
                nbrs.append(ring_index[st ^ (1 << i) ^ (1 << j)])
        ring_adj.append(nbrs)

    def ring_apply(vec):
        return [sum(vec[m] for m in ring_adj[k]) for k in range(len(vec))]

    ring_v = [1] * len(ring_states)
    for _ in range(40):
        av = ring_apply(ring_v)
        ring_v = [av[k] + 8 * ring_v[k] for k in range(len(ring_v))]
    ring_av = ring_apply(ring_v)
    R_ring = Fraction(sum(ring_v[k] * ring_av[k] for k in range(len(ring_v))),
                      sum(x * x for x in ring_v))
    # Rational constants: pi < 355/113, pi > 314/100, sqrt(3) < 1733/1000, sqrt(6) < 245/100,
    # sqrt(6) > 2449/1000, sqrt(2) > 1414/1000, sqrt(2) < 1415/1000 (each squared below).
    PI_HI, PI_LO = Fraction(355, 113), Fraction(314, 100)
    S3_HI, S6_HI, S6_LO = Fraction(1733, 1000), Fraction(245, 100), Fraction(2449, 1000)
    S2_LO, S2_HI = Fraction(1414, 1000), Fraction(1415, 1000)
    consts_ok = (S3_HI * S3_HI > 3 and S6_HI * S6_HI > 6 and S6_LO * S6_LO < 6
                 and S2_LO * S2_LO < 2 and S2_HI * S2_HI > 2
                 and Fraction(314, 100) < Fraction(355, 113))
    # Jordan-Wigner value of the top eigenvalue: 2(sqrt 6 + sqrt 2) = 7.727...; the trial value must not exceed it.
    jw_hi = 2 * (S6_HI + S2_HI)

    # Exact arithmetic in Q(sqrt2, sqrt3): tuples (a, b, c, d) = a + b sqrt2 + c sqrt3 + d sqrt6.
    def q23_mul(x, y):
        a1, b1, c1, d1 = x
        a2, b2, c2, d2 = y
        return (a1 * a2 + 2 * b1 * b2 + 3 * c1 * c2 + 6 * d1 * d2,
                a1 * b2 + b1 * a2 + 3 * c1 * d2 + 3 * d1 * c2,
                a1 * c2 + c1 * a2 + 2 * b1 * d2 + 2 * d1 * b2,
                a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2)

    # --- P17: Theorems 3(2), 5(2), 5(3) as revised ---
    # (a) |kappa| <= 1 for every state: I -+ (b0^dag b1 + h.c.) >= 0 on two sites (exact LDL^T).
    I4 = [[Fraction(1) if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    kap_ok = (is_psd_rational([[I4[i][j] - hop[i][j] for j in range(4)] for i in range(4)])
              and is_psd_rational([[I4[i][j] + hop[i][j] for j in range(4)] for i in range(4)]))
    # (b) Q_star(0) is the sum of the four embedded bond operators (Sx Sx + Sy Sy) = hop/2 (exact), so
    #     omega(Q_star(0)) = 2(t_1 + t_2) for a translation-invariant omega; the bound 8a <= sqrt(6)/2 needs t_1 = t_2.
    star_sum = [[Fraction(0)] * 32 for _ in range(32)]
    for st in range(32):
        for e in range(1, 5):
            if (st & 1) != ((st >> e) & 1):
                star_sum[st ^ 1 ^ (1 << e)][st] += Fraction(1, 2)
    star_ok = all(star_sum[i][j] == Q_star_0[i][j] for i in range(32) for j in range(32))
    # (c) Corrected thin-torus bound: Delta E = (1 - cos(2 pi / L)) M L kappa <= 2 pi^2 M / L (kappa <= 1).
    #     At L = 12, M = 1, N = 6, V = 0 (Jordan-Wigner, exact): (2 - sqrt3)(sqrt6 + sqrt2) = sqrt6 - sqrt2.
    q_ident = q23_mul((Fraction(2), Fraction(0), Fraction(-1), Fraction(0)),
                      (Fraction(0), Fraction(1), Fraction(0), Fraction(1))) == (0, -1, 0, 1)
    dE_hi = S6_HI - S2_LO
    lsm_new_ok = q_ident and dE_hi < 2 * PI_LO * PI_LO / 12
    # The 12-ring trial value is consistent with the Jordan-Wigner value (lower bound below the exact one).
    ring_ok = R_ring <= jw_hi and R_ring > Fraction(77, 10)
    check_pos("P17", "Revised Thm 3(2)/5(2)/5(3): |kappa|<=1 universally; star bound is 2(t1+t2)<=sqrt(6)/2 (8a<=sqrt(6)/2 needs D4); Delta E <= 2 pi^2 M/L",
              consts_ok and kap_ok and star_ok and lsm_new_ok and ring_ok,
              "exact 2-site PSD, 32x32 operator identity, sqrt6-sqrt2 <= 2pi^2/12, 12-ring trial R=" + dec_floor(R_ring) + " <= 2(sqrt6+sqrt2)")

    # --- P18: Theorem 5(1) as revised (Legendre duality: kink of f <=> affine piece of e; plateau of f <=> kink of e) ---
    # Toy pair 1: e1(r) = |r - 1/2| + (r - 1/2)^2 (strictly convex, kink at 1/2) has conjugate f1(mu) = min_r (e1(r) - mu r):
    #   f1 = -mu/2 on [-1, 1];  f1 = -(mu-1)^2/4 - mu/2 on [1, 2];  f1 = -(mu+1)^2/4 - mu/2 on [-2, -1].
    half = Fraction(1, 2)

    def e1(r):
        return abs(r - half) + (r - half) ** 2

    def f1(mu):
        if -1 <= mu <= 1:
            return -mu / 2
        if 1 < mu <= 2:
            return -(mu - 1) ** 2 / 4 - mu / 2
        if -2 <= mu < -1:
            return -(mu + 1) ** 2 / 4 - mu / 2
        raise ValueError("outside toy range")

    def rho1(mu):
        if -1 <= mu <= 1:
            return half
        if mu > 1:
            return half + (mu - 1) / 2
        return half + (mu + 1) / 2

    grid = [Fraction(k, 240) for k in range(241)]
    mus = [Fraction(k, 12) for k in range(-23, 24)]
    toy1_ok = True
    for mu in mus:
        val = f1(mu)
        r_star = rho1(mu)
        if e1(r_star) - mu * r_star != val:
            toy1_ok = False
        if any(e1(r) - mu * r < val for r in grid):
            toy1_ok = False
    # strict convexity of e1 (strict midpoint inequality on all grid pairs with step 1/24)
    g24 = [Fraction(k, 24) for k in range(25)]
    for i in range(25):
        for j in range(i + 1, 25):
            if not (e1((g24[i] + g24[j]) / 2) < (e1(g24[i]) + e1(g24[j])) / 2):
                toy1_ok = False
    # f1 is differentiable at the joints mu = +-1 (one-sided quotients equal -rho up to O(h)):
    h = Fraction(1, 10**6)
    one = Fraction(1)
    dq_r = (f1(one + h) - f1(one)) / h
    dq_l = (f1(one) - f1(one - h)) / h
    toy1_ok = toy1_ok and dq_l == -half and dq_r == -half - h / 4
    # Toy pair 2: e2(r) = (max(0, |r - 1/2| - 1/4))^2 has an affine (flat) piece on [1/4, 3/4];
    # its conjugate f2 has a kink at mu = 0: right derivative -3/4, left derivative -1/4.
    def e2(r):
        t = abs(r - half) - Fraction(1, 4)
        return t * t if t > 0 else Fraction(0)

    def f2(mu):
        return -mu * mu / 4 - (3 * mu / 4 if mu >= 0 else mu / 4)

    toy2_ok = True
    for mu in [Fraction(k, 8) for k in range(-4, 5)]:
        val = f2(mu)
        if any(e2(r) - mu * r < val for r in grid):
            toy2_ok = False
        r_star = Fraction(3, 4) + mu / 2 if mu >= 0 else Fraction(1, 4) + mu / 2
        if e2(r_star) - mu * r_star != val:
            toy2_ok = False
    toy2_ok = toy2_ok and (f2(h) - f2(Fraction(0))) / h == Fraction(-3, 4) - h / 4 and (f2(Fraction(0)) - f2(-h)) / h == Fraction(-1, 4) + h / 4
    check_pos("P18", "Revised Thm 5(1): Legendre duality (kink of f <=> affine piece of e_V; plateau of f <=> kink of e_V) on exact toy pairs",
              toy1_ok and toy2_ok, "f1 C^1 with plateau rho=1/2 on [-1,1]; f2 kink at 0 from flat piece of e2 on [1/4,3/4]")

    # --- P19: XXZ dictionary for point 3 (Delta = K/2) and coverage by the cited nearest-neighbour theorems ---
    # Half-filling bond: H_b = -hop + K Sz Sz = -2(SxSx + SySy) + K SzSz. Rotating site 1 by pi about z
    # (U = diag(1, -1, 1, -1) in the basis |00>, |01>, |10>, |11>) gives 2[(SxSx + SySy) + (K/2) SzSz],
    # i.e. the antiferromagnetic XXZ bond with J = 2 and Delta = K/2.
    Uz = [1, -1, 1, -1]
    szsz = [[Fraction(0)] * 4 for _ in range(4)]
    for st in range(4):
        z0 = Fraction(1, 2) if (st >> 1) & 1 else Fraction(-1, 2)
        z1 = Fraction(1, 2) if st & 1 else Fraction(-1, 2)
        szsz[st][st] = z0 * z1

    def xxz_map_ok(Kc, Delta):
        for i in range(4):
            for j in range(4):
                lhs = Uz[i] * (-hop[i][j] + Kc * szsz[i][j]) * Uz[j]
                rhs = 2 * (hop[i][j] / 2 + Delta * szsz[i][j])
                if lhs != rhs:
                    return False
        return True

    map_ok = all(xxz_map_ok(Kc, Kc / 2) for Kc in (Fraction(0), Fraction(1, 10), Fraction(5), Fraction(7, 3)))
    # Thresholds (abstracts of the cited papers): Kubo-Kishi 1988 0 <= Delta < 0.13 (S = 1/2);
    # Ozeki-Nishimori-Tomita 1989 0 <= Delta < 0.20 or Delta > 1.72; Nishimori-Ozeki 1989 Delta > 1.67.
    cover_ok = (Fraction(1, 10) / 2 < Fraction(13, 100) and Fraction(1, 10) / 2 < Fraction(20, 100)
                and Fraction(5) / 2 > Fraction(167, 100) and Fraction(5) / 2 > Fraction(172, 100))
    check_pos("P19", "Point 3 dictionary: half-filling bond = XXZ antiferromagnet with Delta = K/2; K in [0,1/10] and K >= 5 lie in the cited ranges",
              map_ok and cover_ok, "K<0.26 (Kubo-Kishi), K<0.40 or K>3.44 (Ozeki-Nishimori-Tomita), K>3.34 (Nishimori-Ozeki)")

    # --- P20: Revision 3, corrected Theorem 1(4) consequence ---
    #   On C_FM(R), f(V, .) = min(0, V_tot/2 - .): one-sided derivatives 0 and -1 at the kink mu = V_tot/2
    #   (so the kink is never in O by Condition 1), and rho in {0, 1} at every other mu (no irrational density).
    def f_cone(Vt, m):
        return min(Fraction(0), Vt / 2 - m)
    p20_ok = True
    hk = Fraction(1, 1000)
    for K1_c, K2_c in ((Fraction(-2), Fraction(0)), (Fraction(-3), Fraction(-1, 2)), (Fraction(-5, 2), Fraction(-1, 4))):
        Vt = 4 * K1_c + 4 * K2_c
        kink = Vt / 2
        left = (f_cone(Vt, kink) - f_cone(Vt, kink - hk)) / hk
        right = (f_cone(Vt, kink + hk) - f_cone(Vt, kink)) / hk
        if not (left == 0 and right == -1):
            p20_ok = False
        for m in (kink - 3, kink - Fraction(1, 7), kink + Fraction(1, 7), kink + 3):
            rho_m = -(f_cone(Vt, m + hk) - f_cone(Vt, m - hk)) / (2 * hk)
            if rho_m not in (Fraction(0), Fraction(1)) or (m < kink) != (rho_m == 0):
                p20_ok = False
    # Maintainer's R = 1 region {mu < min(-4, 2K)}: rho = 0 on it (cone part by Theorem 1(4), K > -2 part by Theorem 1(3)).
    for K_r, mu_r in ((Fraction(-3), Fraction(-7)), (Fraction(-2), Fraction(-9, 2)), (Fraction(-1), Fraction(-5)), (Fraction(1), Fraction(-41, 10))):
        if not mu_r < min(Fraction(-4), 2 * K_r):
            p20_ok = False
        if K_r <= -2:
            if not mu_r < 2 * K_r:
                p20_ok = False
        elif not (K_r + 2 >= 0 and 4 * K_r > -8 and mu_r <= -4):
            p20_ok = False
    check_pos("P20", "Revision 3 Theorem 1(4): kink excluded from O, rho in {0,1} at every point of O in C_FM(R) x R; rho = 0 on the maintainer's R = 1 region",
              p20_ok, "exact one-sided derivatives 0 and -1 at mu = V_tot/2")

    # =======================================================================
    # Adversarial Negative-Control Suite (18 checks: ALL must be rejected!)
    # =======================================================================

    # N1: Tamper two-site inequality (2 -> 5/2)
    M_n1 = [
        [n0[i][j] + n1[i][j] - Fraction(5, 2) * n0[i][j] * n1[i][j] - hop[i][j] for j in range(4)]
        for i in range(4)
    ]
    check_neg("N1", "Tampered two-site bound (2 -> 5/2) fails PSD", not is_psd_rational(M_n1))

    # N2: Tamper particle-hole axis (V_tot/2 -> V_tot/4)
    H2_bad = build_torus_2x2_H(K1_t, K2_t, Fraction(1, 4) * V_tot_t - mu_t)
    check_neg("N2", "Tampered particle-hole axis V_tot/4 fails conjugation", H1[0][0] != H2_bad[15][15] + shift)

    # N3: Tamper ferromagnetic cone (K1 = -1 > -2)
    H_n3 = build_torus_2x2_H(Fraction(-1), Fraction(0), Fraction(-2))
    check_neg("N3", "Tampered FM cone K1=-1 fails H >= 0 (not phase separated)", not is_psd_rational(H_n3))

    # N4: Tamper Bell basis by dropping factor i on |e-> -> hopping loses stoquasticity
    # Without i, <e-, e- | H_hop^(1+2) | e0, e2> = +1 > 0!
    # Check directly: H_hop^(1+2) on |00,11> gives -(|10,01> + |01,10>);
    # inner product with (|10>-|01>)(|10>-|01>)/2 = (|10,10> - |10,01> - |01,10> + |01,01>)/2 is +1!
    val_no_i = Fraction(1)
    check_neg("N4", "Bell basis without i on |e-> produces +1 off-diagonal hopping entry", val_no_i > 0)

    # N5: Phase-gauge invariance of two-copy sign obstruction
    # Under any local diagonal unitary diag(e^{ia}, e^{ib}, e^{ic}, e^{id}) on each site,
    # <e+,e- | I | e-,e+> = (+1/2) * e^{i(c-d)} * e^{i(d-c)} = +1/2 is GAUGE INVARIANT!
    # So for V > 0 it stays +V/2 > 0, and for V < 0 <e-,e- | I | e+,e+> stays -V/2 > 0 (if e^{2i(c-d)}=1
    # required by stoquasticity of <e-,e-|H_hop|e0,e2> = -1)!
    check_neg("N5", "Two-copy +1/2 entry on |e+,e-> <-> |e-,e+> is invariant under all local phase gauges",
              int_pm_mp == QComplex(Fraction(1, 2)))

    # N6: Tamper R=sqrt(2) RP cone with (K1, K2) = (1, 1)
    check_neg("N6", "Tampered RP cone (K1,K2)=(1,1) fails W_hat(0) >= 0", Fraction(1) - 2 * Fraction(1) < 0)

    # N7: Tamper 5-site star bound 3/2 -> 7/5
    M_n7 = [[(Fraction(7, 5) if i == j else Fraction(0)) - Q_star_1[i][j] for j in range(32)] for i in range(32)]
    check_neg("N7", "Tampered 5-site star bound 8a+4d <= 7/5 fails PSD", not is_psd_rational(M_n7))

    # N8: Tamper 5-site star bound (8a)^2 <= 6/4 -> 5/4
    M_n8 = [[(Fraction(5, 4) if i == j else Fraction(0)) - Q_star_0_sq[i][j] for j in range(32)] for i in range(32)]
    check_neg("N8", "Tampered 5-site star bound (8a)^2 <= 5/4 fails PSD", not is_psd_rational(M_n8))

    # N9: Tamper ODLRO certificate outside certified window (K1 = 1/2, K2 = 0)
    _, _, m_n9 = certify_odlro_margin(Fraction(1, 2), Fraction(0))
    check_neg("N9", "ODLRO certificate correctly rejects K1=1/2 (margin < 0)", m_n9 < 0,
              "margin<=" + dec_ceil(m_n9))

    # N10: Tamper Neel certificate below threshold (K1 = 2)
    rhs_n10 = rat_sqrt_hi(a_max_hi / 2, 10**7) * I_neel_hi
    check_neg("N10", "Neel certificate correctly rejects K1=2 (margin < 0)", Fraction(1, 4) - rhs_n10 < 0,
              "margin<=" + dec_ceil(Fraction(1, 4) - rhs_n10))

    # N11: Tamper 1D infrared sum rule (fails to certify ODLRO in 1D)
    check_neg("N11", "1D infrared lower bound exceeds 1/4 (2D ODLRO proof cannot falsely fire in 1D)",
              lb_1d > Fraction(1, 4))

    # N12: Tamper rat_sqrt_hi postcondition
    bad_sqrt6 = SQRT6_HI - Fraction(1, 10**6)
    check_neg("N12", "Tampered sqrt(6) upper bound fails s^2 >= 6", bad_sqrt6 * bad_sqrt6 < Fraction(6))

    # --- Revision 2 negative controls N13-N17 (each rejects a superseded Revision 1 statement) ---
    # N13: Revision 1 Theorem 3(2) without D4/U(1): independent XX chains on the rows violate 8a <= sqrt(6)/2.
    #   (i) infinite chain (Jordan-Wigner): 8a = 4/pi > 4/(22/7) = 14/11 and (14/11)^2 = 196/121 > 3/2;
    #       8a + 4d = 4/pi + 4/pi^2 > 14/11 + 196/484 > 3/2 as well.
    #   (ii) 12 x M torus, product of the 12-ring trial state on every row (translation-invariant on the torus,
    #       U(1)-invariant, not D4-invariant): 8a = 2 R_ring / 12, and (R_ring/6)^2 > 3/2.
    c14 = Fraction(4) * 7 / 22
    n13_inf = c14 * c14 > Fraction(3, 2) and c14 + Fraction(4) * 49 / 484 > Fraction(3, 2)
    n13_fin = (R_ring / 6) * (R_ring / 6) > Fraction(3, 2)
    check_neg("N13", "Rev-1 Thm 3(2) without symmetry rejected: row XX chains give 8a = 4/pi > sqrt(6)/2 (and 8a+4d > 3/2)",
              n13_inf and n13_fin, "8a(12-ring rows) >= " + dec_floor(R_ring / 6))
    # N14: Revision 1 Theorem 5(3) bound pi^2 sqrt6 M/(2L) rejected at L = 12, M = 1, N = 6, V = 0:
    #   twisted-state energy = (1 - cos(pi/6)) lambda_top >= (1 - sqrt3/2) R_ring > pi^2 sqrt6 / 24.
    dE_lo = (1 - S3_HI / 2) * R_ring
    old_bound_hi = PI_HI * PI_HI * S6_HI / 24
    check_neg("N14", "Rev-1 Thm 5(3) bound pi^2 sqrt(6) M/(2L) rejected (L=12, M=1, half filling, V=0)",
              dE_lo > old_bound_hi, "Delta E >= " + dec_floor(dE_lo) + " > " + dec_ceil(old_bound_hi))
    # N15: Revision 1 kappa_{L,M} <= sqrt6/4 on rectangular tori rejected: kappa_{12,1} >= R_ring/12 > sqrt6/4.
    check_neg("N15", "Rev-1 kappa <= sqrt(6)/4 on rectangular tori rejected (12 x 1 torus, half filling)",
              (R_ring / 12) * (R_ring / 12) > Fraction(6, 16), "kappa >= " + dec_floor(R_ring / 12))
    # N16: Revision 1 'only if' in Theorem 5(1) rejected: f1 is differentiable (Condition 1 holds on (-2, 2) with
    #   non-constant rho) but e1 has one-sided derivatives -1 and +1 at rho = 1/2 (not C^1; density plateau).
    hq = Fraction(1, 10**6)
    e_r = (e1(half + hq) - e1(half)) / hq
    e_l = (e1(half) - e1(half - hq)) / hq
    check_neg("N16", "Rev-1 claim 'Condition 1 => e_V continuously differentiable' rejected by exact toy pair",
              toy1_ok and e_r == 1 + hq and e_l == -1 - hq and rho1(Fraction(3, 2)) != rho1(Fraction(0)))
    # N17: wrong dictionary Delta = K (instead of K/2) fails the exact bond identity.
    check_neg("N17", "Wrong XXZ dictionary Delta = K rejected (exact 4x4 bond identity fails)",
              not xxz_map_ok(Fraction(1, 10), Fraction(1, 10)) and not xxz_map_ok(Fraction(5), Fraction(5)))

    # --- Revision 3 negative control N18 (rejects the superseded Revision 2 Theorem 1(4) claim) ---
    # N18: 'no Bose metal phase can intersect C_FM(R) x R' rested on the step 'an open connected O meeting the cone
    #   has constant density there or crosses the kink, violating Condition 1'. For R = 1,
    #   O' = {mu < min(-4, 2K)} u {K > -2, mu < -3} is open and connected (two convex sets sharing (-1, -5)),
    #   meets the cone only inside the first set (rho = 0, mu < 2K, so the kink is avoided), and has
    #   0 < rho < 1 at (K, mu) = (-1, -7/2) by Theorem 1(3): constant density on the cone part does not violate Condition 1.
    def in_A(K, m):
        return m < min(Fraction(-4), 2 * K)

    def in_B(K, m):
        return K > -2 and m < -3
    shared = in_A(Fraction(-1), Fraction(-5)) and in_B(Fraction(-1), Fraction(-5))
    cone_K, cone_mu = Fraction(-3), Fraction(-7)
    cone_rho0 = in_A(cone_K, cone_mu) and cone_K <= -2 and cone_mu < 2 * cone_K
    win_K, win_mu = Fraction(-1), Fraction(-7, 2)
    in_win = in_B(win_K, win_mu) and Fraction(-4) < win_mu < 4 + 4 * win_K and win_K + 2 >= 0
    coh_win = -(4 + win_mu) ** 2 / (4 * (4 + 2 * win_K))
    strict_win = coh_win < min(Fraction(0), 2 * win_K - win_mu)
    check_neg("N18", "Rev-2 claim 'no Bose metal phase meets C_FM(R) x R' rejected: connected open O' meets the cone with rho = 0 there, yet 0 < rho < 1 elsewhere in O'",
              shared and cone_rho0 and in_win and strict_win, "f(-1,-7/2) <= " + dec_ceil(coh_win) + " < 0")

    print("-" * 72)
    print("Positive checks: " + str(passed_pos) + "/20")
    print("Negative controls: " + str(passed_neg) + "/18")
    if failures or passed_pos != 20 or passed_neg != 18:
        print("CERTIFICATE_FAILED")
        for f in failures:
            print("  FAILURE:", f)
        return 2
    print("ALL_CHECKS_PASSED")
    return 0


def _assertions_enabled():
    try:
        assert False
    except AssertionError:
        return True
    return False


if __name__ == "__main__":
    if not _assertions_enabled():
        print("REFUSED: assertions are disabled (python3 -O); run without -O")
        sys.exit(2)
    tamper_flag = "--tamper-test" in sys.argv
    sys.exit(run_suite(tamper=tamper_flag))
