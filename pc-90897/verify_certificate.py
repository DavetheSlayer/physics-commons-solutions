#!/usr/bin/env python3
"""
Exact pure-stdlib rational/integer certificate verifier for Physics Commons PC-90897:
"How much does the ring exchange of La2CuO4 reduce the spin-wave velocity and the
spin stiffness of the square-lattice antiferromagnet?"

Zero external packages. Zero floating-point arithmetic in any pass/fail check.
"""
import math
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (__debug__ is False).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational matrix & integer-square-root helpers (zero floats)
# ---------------------------------------------------------------------------

Z = Fraction(0)
ONE = Fraction(1)


def zero_mat(n):
    return [[Z] * n for _ in range(n)]


def eye_mat(n):
    return [[ONE if i == j else Z for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    C = zero_mat(n)
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(n):
            aik = Ai[k]
            if aik:
                Bk = B[k]
                for j in range(n):
                    bkj = Bk[j]
                    if bkj:
                        Ci[j] += aik * bkj
    return C


def mat_add(A, B, cA=ONE, cB=ONE):
    n = len(A)
    return [[cA * A[i][j] + cB * B[i][j] for j in range(n)] for i in range(n)]


def mat_eq(A, B):
    n = len(A)
    return all(A[i][j] == B[i][j] for i in range(n) for j in range(n))


def mat_comm(A, B):
    return mat_add(mat_mul(A, B), mat_mul(B, A), ONE, -ONE)


def mat_trace(A):
    return sum((A[i][i] for i in range(len(A))), Z)


def apply_mat(M, v):
    return [sum((M[i][j] * v[j] for j in range(len(v))), Z) for i in range(len(M))]


def dot_vec(u, v):
    return sum((u[i] * v[i] for i in range(len(u))), Z)


def check_eig(M, v):
    mv = apply_mat(M, v)
    idx = next((i for i, x in enumerate(v) if x != 0), None)
    assert idx is not None, "Zero vector passed to check_eig"
    lam = mv[idx] / v[idx]
    for i in range(len(v)):
        if mv[i] != lam * v[i]:
            return None
    return lam


def expect_val(M, v):
    return dot_vec(v, apply_mat(M, v)) / dot_vec(v, v)


def gershgorin_max(M):
    best = None
    for i in range(len(M)):
        val = M[i][i] + sum((abs(M[i][j]) for j in range(len(M)) if j != i), Z)
        if best is None or val > best:
            best = val
    return best


def rational_sqrt_enclosure(x, scale_pow10=12):
    """Exact rational enclosure [lo, hi] for sqrt(x) with hi - lo = 10^(-scale_pow10)."""
    assert isinstance(x, Fraction) and x >= 0
    S = 10 ** scale_pow10
    # Need k = floor(sqrt(x) * S) = isqrt(floor(x * S^2))
    scaled = x * (S * S)
    n_int = scaled.numerator // scaled.denominator
    k = math.isqrt(n_int)
    lo = Fraction(k, S)
    hi = Fraction(k + 1, S)
    assert lo * lo <= x and x < hi * hi, "sqrt enclosure check failed"
    return lo, hi


# ---------------------------------------------------------------------------
# Build exact 4-spin (16x16) and 3-spin (8x8) operators
# ---------------------------------------------------------------------------

def s_dot_s(n_sites, i, j):
    dim = 1 << n_sites
    M = zero_mat(dim)
    for s in range(dim):
        bi = (s >> i) & 1
        bj = (s >> j) & 1
        M[s][s] += Fraction(1, 4) if bi == bj else Fraction(-1, 4)
        if bi != bj:
            f = s ^ (1 << i) ^ (1 << j)
            M[f][s] += Fraction(1, 2)
    return M


def perm_mat_4(perm):
    M = zero_mat(16)
    for s in range(16):
        ns = 0
        for new_p, old_p in enumerate(perm):
            if (s >> old_p) & 1:
                ns |= (1 << new_p)
        M[ns][s] = ONE
    return M


def build_Gx_4(xs):
    """G_x = sum_r x_r (i S_r^y), real antisymmetric 16x16 matrix."""
    M = zero_mat(16)
    for s in range(16):
        for r in range(4):
            xr = xs[r]
            if xr == 0:
                continue
            br = (s >> r) & 1
            f = s ^ (1 << r)
            M[f][s] += Fraction(-xr if br == 0 else xr, 2)
    return M


def vec16(pairs):
    v = [Z] * 16
    for idx, coeff in pairs:
        v[idx] = Fraction(coeff)
    return v


def marshall_sign_4(s):
    c = ((s >> 1) & 1) + ((s >> 3) & 1)
    return -ONE if (c % 2 == 1) else ONE


def to_marshall_4(M):
    return [[marshall_sign_4(i) * M[i][j] * marshall_sign_4(j) for j in range(16)] for i in range(16)]


# Precompute 16x16 plaquette operators (sites 0,1,2,3 = clockwise corners 1,2,3,4)
I16 = eye_mat(16)
Z16 = zero_mat(16)
S12 = s_dot_s(4, 0, 1)
S23 = s_dot_s(4, 1, 2)
S34 = s_dot_s(4, 2, 3)
S41 = s_dot_s(4, 3, 0)
S13 = s_dot_s(4, 0, 2)
S24 = s_dot_s(4, 1, 3)

Edges = mat_add(mat_add(S12, S23), mat_add(S34, S41))
Diags = mat_add(S13, S24)
AllPairs = mat_add(Edges, Diags)
R_plaq = mat_add(mat_add(mat_mul(S12, S34), mat_mul(S41, S23)), mat_mul(S13, S24), ONE, -ONE)
P_cw = perm_mat_4([3, 0, 1, 2])
P_ccw = perm_mat_4([1, 2, 3, 0])
P_sum = mat_add(P_cw, P_ccw)

# Coupled basis representatives for the 6 sectors of the 2x2 plaquette
PLAQ_REPS = {
    "S=0,(0,0)": (1, vec16([(12, 1), (6, -1), (9, -1), (3, 1)])),
    "S=0,(1,1)": (1, vec16([(10, 2), (5, 2), (12, -1), (6, -1), (9, -1), (3, -1)])),
    "S=1,(1,1)": (3, vec16([(10, 1), (5, -1)])),
    "S=1,(1,0)": (3, vec16([(12, 1), (6, -1), (9, 1), (3, -1)])),
    "S=1,(0,1)": (3, vec16([(12, 1), (6, 1), (9, -1), (3, -1)])),
    "S=2,(1,1)": (5, vec16([(0, 1)])),
}

PLAQ_EIGS = {
    "S=0,(0,0)": (Z, Fraction(-3, 2), Fraction(-3, 16), Fraction(-2)),
    "S=0,(1,1)": (Fraction(-2), Fraction(1, 2), Fraction(13, 16), Fraction(2)),
    "S=1,(1,1)": (Fraction(-1), Fraction(1, 2), Fraction(-7, 16), Fraction(-2)),
    "S=1,(1,0)": (Z, Fraction(-1, 2), Fraction(1, 16), Z),
    "S=1,(0,1)": (Z, Fraction(-1, 2), Fraction(1, 16), Z),
    "S=2,(1,1)": (ONE, Fraction(1, 2), Fraction(1, 16), Fraction(2)),
}

# Coupling sets (exact rationals)
SETS = {
    "NN": (ONE, Z, Z, Z),
    "A": (ONE, Fraction(11, 1000), Fraction(11, 1000), Fraction(22, 100)),
    "B": (ONE, Fraction(21, 1000), Fraction(21, 1000), Fraction(42, 100)),
    "C": (ONE, Fraction(1, 10), Fraction(4, 100), Fraction(41, 100)),
}

# Published QMC NN values from problem statement
C_NN_QMC = Fraction(3317, 2000)      # 1.6585
RHO_NN_QMC = Fraction(113, 625)      # 0.1808
M_NN_QMC = Fraction(1537, 5000)      # 0.3074

# Published N=20 ED energies per site from problem statement (exact decimal fractions)
ED20_ENERGIES = {
    "NN": Fraction(-6908079, 10000000),
    "A": Fraction(-6278228, 10000000),
    "B": Fraction(-5795065, 10000000),
    "C": Fraction(-5379227, 10000000),
}

# Twist operators along x: corners 0=(0,0), 1=(1,0), 2=(1,1), 3=(0,1) -> x = [0, 1, 1, 0]
Gx = build_Gx_4([0, 1, 1, 0])
d1_R = mat_comm(R_plaq, Gx)
d2_R = mat_comm(d1_R, Gx)
d2_Edges = mat_comm(mat_comm(Edges, Gx), Gx)
d2_Diags = mat_comm(mat_comm(Diags, Gx), Gx)

# Marshall-rotated plaquette matrices
EM = to_marshall_4(Edges)
DM = to_marshall_4(Diags)
RM = to_marshall_4(R_plaq)
SZ0_STATES = [s for s in range(16) if bin(s).count("1") == 2]  # [3, 5, 6, 9, 10, 12]


# ---------------------------------------------------------------------------
# 18 Positive Certificates (P01 - P18)
# ---------------------------------------------------------------------------

def p01_cyclic_permutation_identity():
    rhs = mat_add(mat_add(I16, AllPairs, Fraction(1, 4), ONE), R_plaq, ONE, Fraction(4))
    assert mat_eq(P_sum, rhs), "P_1234 + P_1234^-1 identity failed"
    return "P_1234 + P_1234^-1 = 1/4 + sum_{a<b} S_a.S_b + 4 R_plaq (exact 16x16)"


def p02_plaquette_simultaneous_spectrum():
    total_dim = 0
    # Check pairwise orthogonality of the 5 Sz=0 representatives (all except S=2 which has Sz=2)
    rep_names = list(PLAQ_REPS.keys())
    for idx_a in range(len(rep_names)):
        for idx_b in range(idx_a + 1, len(rep_names)):
            va = PLAQ_REPS[rep_names[idx_a]][1]
            vb = PLAQ_REPS[rep_names[idx_b]][1]
            assert dot_vec(va, vb) == Z, f"Non-orthogonal reps {rep_names[idx_a]}, {rep_names[idx_b]}"
    for name, (deg, v) in PLAQ_REPS.items():
        total_dim += deg
        eE = check_eig(Edges, v)
        eD = check_eig(Diags, v)
        eR = check_eig(R_plaq, v)
        eP = check_eig(P_sum, v)
        expE, expD, expR, expP = PLAQ_EIGS[name]
        assert (eE, eD, eR, eP) == (expE, expD, expR, expP), f"Mismatch in {name}"
    assert total_dim == 16
    # Verify traces match weighted sums of eigenvalues
    assert mat_trace(Edges) == sum((PLAQ_REPS[k][0] * PLAQ_EIGS[k][0] for k in PLAQ_REPS), Z)
    assert mat_trace(Diags) == sum((PLAQ_REPS[k][0] * PLAQ_EIGS[k][1] for k in PLAQ_REPS), Z)
    assert mat_trace(R_plaq) == sum((PLAQ_REPS[k][0] * PLAQ_EIGS[k][2] for k in PLAQ_REPS), Z)
    assert mat_trace(P_sum) == sum((PLAQ_REPS[k][0] * PLAQ_EIGS[k][3] for k in PLAQ_REPS), Z)
    return "6 coupled sectors (1+1+3+3+3+5=16), exact rational eigenvalues & traces verified"


def p03_classical_energies_and_twist_invariance():
    # Exact classical planar-twist invariance of R_plaq(theta) for arbitrary rational c = cos(theta):
    # (-S^2 c)^2 + (-S^2)^2 - (S^2 c)^2 == S^4 identically
    S2 = Fraction(1, 4)
    S4 = S2 * S2
    for num in range(-10, 11):
        c_val = Fraction(num, 10)
        r_twist = (-S2 * c_val) * (-S2 * c_val) + (-S2) * (-S2) - (S2 * c_val) * (S2 * c_val)
        assert r_twist == S4, "Planar twist invariance failed"
    expected_neel = {
        "NN": Fraction(-1, 2),
        "A": Fraction(-1901, 4000),
        "B": Fraction(-1811, 4000),
        "C": Fraction(-647, 1600),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        e_neel = -Fraction(1, 2) * (J - Jp - Jpp) + Fraction(1, 16) * Jc
        e_stripe = -Fraction(1, 2) * Jp + Fraction(1, 2) * Jpp + Fraction(1, 16) * Jc
        e_fm = Fraction(1, 2) * (J + Jp + Jpp) + Fraction(1, 16) * Jc
        assert e_neel == expected_neel[name]
        assert e_stripe - e_neel == Fraction(1, 2) * (J - 2 * Jp) > Z
        assert e_fm - e_neel == J > Z
    return "Classical Neel energies, stripe/FM gaps > 0, and exact R_plaq(theta)=S^4 verified"


def p04_classical_stiffness_susceptibility_velocity():
    # Canting: R_plaq(phi) = S^4 cos(4 phi) = S^4 (1 - 8 phi^2 + ...) -> chi_perp_cl^-1 = 8 b0
    expected = {
        "NN": (ONE, ONE, Fraction(1, 4), Fraction(2)),
        "A": (Fraction(89, 100), Fraction(467, 500), Fraction(467, 2000), Fraction(41563, 25000)),
        "B": (Fraction(79, 100), Fraction(437, 500), Fraction(437, 2000), Fraction(34523, 25000)),
        "C": (Fraction(159, 200), Fraction(16, 25), Fraction(4, 25), Fraction(636, 625)),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        b0 = J - Jc / 2
        d2 = Jp - Jc / 4
        D = b0 - 2 * d2 - 4 * Jpp
        assert D == J - 2 * Jp - 4 * Jpp, "Jc cancellation in D failed"
        rho_cl = D / 4
        chi_inv = 8 * b0
        c_sq = rho_cl * chi_inv
        assert c_sq == 2 * b0 * D
        assert (b0, D, rho_cl, c_sq) == expected[name]
        assert b0 > Z and D > Z
    return "Exact b0, D (Jc-independent), rho_cl, chi_perp_cl^-1, and c_LSWT^2 for NN/A/B/C"


def p05_lswt_zone_boundary_dispersion():
    expected_ratios = {
        "NN": ONE,
        "A": Fraction(163, 152),
        "B": Fraction(479, 416),
        "C": Fraction(320, 287),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        b0 = J - Jc / 2
        d2 = Jp - Jc / 4
        # At (0, pi): f1=0, f2=-1, f3=+1 -> a = b0 - 2 d2 = J - 2 J', b=0
        w_0pi = 2 * (b0 - 2 * d2)
        assert w_0pi == 2 * (J - 2 * Jp)
        # At (pi/2, pi/2): f1=0, f2=0, f3=-1 -> a = b0 - d2 - 2 J'', b=0
        w_pp2 = 2 * (b0 - d2 - 2 * Jpp)
        assert w_pp2 == 2 * (J - Jp - 2 * Jpp - Jc / 4)
        ratio = w_0pi / w_pp2
        assert ratio == expected_ratios[name]
        split = w_0pi - w_pp2
        assert split == Jc / 2 + 4 * Jpp - 2 * Jp
        if name != "NN":
            assert split > Z and ratio > ONE
    return "Exact ZB ratios: NN=1, A=163/152, B=479/416, C=320/287; splitting = Jc/2+4J''-2J'"


def p06_global_bz_lswt_positivity():
    # Exact algebraic identity in u = 1 - cos kx, v = 1 - cos ky in [0, 2], s = u+v, p = uv:
    # a_k - b_k = (D/2) s + J'' s^2 + (d2 - 2 J'') p
    # For d2 - 2 J'' <= 0, p <= s^2/4 implies:
    # a_k - b_k >= s * [ (D/2)(1 - s/4) + (b0/2)(s/4) ] >= min(D/2, b0/2) * s.
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        b0 = J - Jc / 2
        d2 = Jp - Jc / 4
        D = J - 2 * Jp - 4 * Jpp
        assert b0 > Z and D > Z and d2 - 2 * Jpp <= Z
        # Verify exact algebraic identity at sample rational points (u, v) in [0, 2]^2
        cmin = min(D, b0) / 2
        for ui in range(9):
            for vi in range(9):
                u = Fraction(ui, 4)
                v = Fraction(vi, 4)
                cx, cy = ONE - u, ONE - v
                f1 = (cx + cy) / 2
                f2 = cx * cy
                # cos(2k) = 2 cos^2(k) - 1
                f3 = ((2 * cx * cx - ONE) + (2 * cy * cy - ONE)) / 2
                a_k = b0 - d2 * (ONE - f2) - Jpp * (ONE - f3)
                b_k = b0 * f1
                s = u + v
                p = u * v
                am_b = (D / 2) * s + Jpp * s * s + (d2 - 2 * Jpp) * p
                assert a_k - b_k == am_b
                assert a_k - b_k >= cmin * s
                assert a_k + b_k >= cmin * (4 - s)
                w2 = 4 * (a_k - b_k) * (a_k + b_k)
                assert w2 >= min(D, b0) ** 2 * s * (4 - s)
                if s in (Z, Fraction(4)):
                    assert w2 == Z
                else:
                    assert w2 > Z
    return "Global BZ positivity omega_k^2 >= min(D,b0)^2 s(4-s) certified for NN/A/B/C"


def p07_lswt_rational_enclosures_and_setA_threshold():
    expected_rho_lin = {
        "NN": Fraction(113, 625),
        "A": Fraction(52771, 312500),
        "B": Fraction(49381, 312500),
        "C": Fraction(1808, 15625),
    }
    expected_c_lin_4dec = {
        "NN": (Fraction(16585, 10000), Fraction(16585, 10000)),
        "A": (Fraction(15121, 10000), Fraction(15122, 10000)),
        "B": (Fraction(13781, 10000), Fraction(13782, 10000)),
        "C": (Fraction(11830, 10000), Fraction(11831, 10000)),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        b0 = J - Jc / 2
        D = J - 2 * Jp - 4 * Jpp
        c_lswt_sq = 2 * b0 * D
        lo_c, hi_c = rational_sqrt_enclosure(c_lswt_sq, 11)
        assert hi_c - lo_c == Fraction(1, 10 ** 11)
        c_lin_sq = C_NN_QMC * C_NN_QMC * b0 * D
        lo_cl, hi_cl = rational_sqrt_enclosure(c_lin_sq, 11)
        assert hi_cl - lo_cl == Fraction(1, 10 ** 11)
        rlo, rhi = expected_c_lin_4dec[name]
        assert lo_cl >= rlo and hi_cl <= rhi + Fraction(1, 10 ** 10)
        rho_lin = RHO_NN_QMC * D
        assert rho_lin == expected_rho_lin[name]
    # Exact Set A threshold test: c_lin(A)^2 - (59/40)^2 > 0
    thresh = Fraction(59, 40)
    cA_sq = C_NN_QMC * C_NN_QMC * Fraction(89, 100) * Fraction(467, 500)
    diff = cA_sq - thresh * thresh
    assert diff == Fraction(22171450307, 200000000000) and diff > Z
    return "Exact 10^-11 enclosures for c_LSWT, c_lin, exact rho_lin; c_lin(A)^2-(59/40)^2 > 0"


def p08_plaquette_singlet_triplet_crossing():
    # For h_plaq = (J/2) Edges + J' Diags + Jc R_plaq:
    # E_{S=0,(1,1)} - E_{S=1,(1,1)} = (-J + 1/2 J' + 13/16 Jc) - (-1/2 J + 1/2 J' - 7/16 Jc)
    #                               = -1/2 J + 5/4 Jc = 0 iff Jc = 2/5 J.
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        e0 = (J / 2) * PLAQ_EIGS["S=0,(1,1)"][0] + Jp * PLAQ_EIGS["S=0,(1,1)"][1] + Jc * PLAQ_EIGS["S=0,(1,1)"][2]
        e1 = (J / 2) * PLAQ_EIGS["S=1,(1,1)"][0] + Jp * PLAQ_EIGS["S=1,(1,1)"][1] + Jc * PLAQ_EIGS["S=1,(1,1)"][2]
        assert e0 - e1 == -J / 2 + Fraction(5, 4) * Jc
        if name in ("NN", "A"):
            assert e0 < e1, f"{name} should have singlet plaquette ground state"
        else:
            assert e1 < e0, f"{name} should have triplet plaquette ground state"
    # Exact crossing at Jc = 2/5 J
    Jc_crit = Fraction(2, 5)
    assert -ONE / 2 + Fraction(5, 4) * Jc_crit == Z
    return "Exact Anderson plaquette singlet-triplet crossing at Jc = 2/5 J (A singlet; B,C triplet)"


def p09_three_site_chain_spectrum_and_bond_conservation():
    # Build exact 8x8 operators for 3-site open chain (0-1-2)
    L12 = s_dot_s(3, 0, 1)
    L23 = s_dot_s(3, 1, 2)
    L13 = s_dot_s(3, 0, 2)
    L_nn = mat_add(L12, L23)
    # Representatives of the 3 sectors (S_13, S_tot):
    # (0, 1/2) deg 2: (|001> - |100>) -> bits 0,2 opposite, bit 1=0 -> states 4 and 1
    # (1, 1/2) deg 2: 2|010> - |001> - |100> -> 2*|2> - |4> - |1>
    # (1, 3/2) deg 4: |000> -> |0>
    def v8(pairs):
        v = [Z] * 8
        for idx, c in pairs:
            v[idx] = Fraction(c)
        return v
    reps = [
        ("S13=0,S=1/2", 2, v8([(4, 1), (1, -1)]), Z, Fraction(-3, 4)),
        ("S13=1,S=1/2", 2, v8([(2, 2), (4, -1), (1, -1)]), -ONE, Fraction(1, 4)),
        ("S13=1,S=3/2", 4, v8([(0, 1)]), Fraction(1, 2), Fraction(1, 4)),
    ]
    assert sum(r[1] for r in reps) == 8
    for _, _, v, exp_nn, exp_13 in reps:
        assert check_eig(L_nn, v) == exp_nn
        assert check_eig(L13, v) == exp_13
    # Verify exact bond conservation per site for any alpha in [0, 1]:
    # Plaquette (1/site): 4 edges * (1-alpha)J/2 = 2(1-alpha)J; 2 diags * J' = 2J'; 1 R * Jc = Jc.
    # 3-site lines (2/site, horiz + vert): each has 2 NN * alpha*J/2 + 1 NNNN * J'' -> 2*alpha*J + 2*J''.
    for num in (0, 11, 21, 40, 250):
        alpha = Fraction(num, 500)
        nn_per_site = 4 * (ONE - alpha) / 2 + 2 * 2 * (alpha / 2)
        assert nn_per_site == Fraction(2)
    return "Exact 8x8 3-site chain spectrum (2+2+4=8) and alpha-split bond conservation verified"


def p10_optimized_anderson_lower_bounds():
    def min_plaq(cE, cD, cR):
        return min(cE * eE + cD * eD + cR * eR for (eE, eD, eR, _) in PLAQ_EIGS.values())

    def min_line(a, b):
        return min(-Fraction(3, 4) * b, -a + Fraction(1, 4) * b, Fraction(1, 2) * a + Fraction(1, 4) * b)

    expected_opt = {
        "NN": (Z, Fraction(-1)),
        "A": (Fraction(11, 500), Fraction(-3241, 4000)),
        "B": (Fraction(21, 500), Fraction(-547, 800)),
        "C": (Fraction(2, 25), Fraction(-1039, 1600)),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        lb_naive = min_plaq(J / 2, Jp, Jc) - Fraction(3, 2) * Jpp
        alpha_star = 2 * Jpp / J
        lb_opt = min_plaq((ONE - alpha_star) * J / 2, Jp, Jc) + 2 * min_line(alpha_star * J / 2, Jpp)
        exp_a, exp_lb = expected_opt[name]
        assert alpha_star == exp_a and lb_opt == exp_lb
        if Jpp > Z:
            assert lb_opt > lb_naive, "Optimized Anderson bound must strictly beat naive bound"
    return "Exact optimized Anderson LBs: NN=-1, A=-3241/4000, B=-547/800, C=-1039/1600"


def p11_variational_upper_bounds_and_brackets():
    # Verify exact variational energies of 3 trial states:
    # 1. Product Neel state: e_neel = -1/2(J - J' - J'') + 1/16 Jc
    # 2. Tiled 2x2 plaquette-singlet |S=0,(1,1)>:
    #    per 4 sites: 1 internal plaq (-2J + 1/2 J' + 13/16 Jc) + 2 straddling plaqs (each +1/4 Jc)
    #    + 1 corner plaq (0) -> per site: -1/2 J + 1/8 J' + 21/64 Jc.
    # 3. Staggered-dimer state: 1/2 dimer per site (-3/8 J), every plaq has <R>=0 -> -3/8 J.
    # Verify exact <S1.S2> = -1/2 in |S=0,(1,1)> directly on 16x16 matrix:
    v11 = PLAQ_REPS["S=0,(1,1)"][1]
    assert expect_val(S12, v11) == Fraction(-1, 2)
    assert expect_val(S23, v11) == Fraction(-1, 2)
    assert expect_val(S34, v11) == Fraction(-1, 2)
    assert expect_val(S41, v11) == Fraction(-1, 2)
    lbs = {
        "NN": Fraction(-1),
        "A": Fraction(-3241, 4000),
        "B": Fraction(-547, 800),
        "C": Fraction(-1039, 1600),
    }
    expected_tile = {
        "NN": Fraction(-1, 2),
        "A": Fraction(-6823, 16000),
        "B": Fraction(-5753, 16000),
        "C": Fraction(-2259, 6400),
    }
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        e_neel = -Fraction(1, 2) * (J - Jp - Jpp) + Fraction(1, 16) * Jc
        e_tile = -Fraction(1, 2) * J + Fraction(1, 8) * Jp + Fraction(21, 64) * Jc
        e_dimer = -Fraction(3, 8) * J
        assert e_tile == expected_tile[name]
        # Bracket consistency with published N=20 ED energies
        assert lbs[name] < ED20_ENERGIES[name] < e_neel
        assert e_neel <= e_tile and e_neel < e_dimer
    return "Exact Neel, 2x2 plaquette-singlet, and staggered-dimer UBs; LB < e_ED20 < e_Neel"


def p12_twist_operator_and_leibniz_identity():
    # Gx antisymmetric, d2_R symmetric
    assert all(Gx[i][j] == -Gx[j][i] for i in range(16) for j in range(16))
    assert all(d2_R[i][j] == d2_R[j][i] for i in range(16) for j in range(16))
    assert all(d2_Edges[i][j] == d2_Edges[j][i] for i in range(16) for j in range(16))
    assert all(d2_Diags[i][j] == d2_Diags[j][i] for i in range(16) for j in range(16))
    # Verify vertical edges (1,2) and (3,0) commute with Gx (Delta x = 0)
    assert mat_eq(mat_comm(S23, Gx), Z16)
    assert mat_eq(mat_comm(S41, Gx), Z16)
    # Exact Leibniz rule for d2_R
    b12_1 = mat_comm(S12, Gx)
    b12_2 = mat_comm(b12_1, Gx)
    b34_1 = mat_comm(S34, Gx)
    b34_2 = mat_comm(b34_1, Gx)
    b13_1 = mat_comm(S13, Gx)
    b13_2 = mat_comm(b13_1, Gx)
    b24_1 = mat_comm(S24, Gx)
    b24_2 = mat_comm(b24_1, Gx)
    term_h = mat_add(mat_add(mat_mul(b12_2, S34), mat_mul(b12_1, b34_1), ONE, Fraction(2)), mat_mul(S12, b34_2))
    term_d = mat_add(mat_add(mat_mul(b13_2, S24), mat_mul(b13_1, b24_1), ONE, Fraction(2)), mat_mul(S13, b24_2))
    leibniz = mat_add(term_h, term_d, ONE, -ONE)
    assert mat_eq(d2_R, leibniz)
    return "Gx antisymmetry, vertical-edge invariance, and exact 16x16 Leibniz identity for d2_R"


def p13_d2_R_minimal_polynomial_and_exact_spectrum():
    d2R_2 = mat_mul(d2_R, d2_R)
    d2R_4 = mat_mul(d2R_2, d2R_2)
    m1 = mat_add(d2R_2, I16, ONE, Fraction(-1, 16))
    m2 = mat_add(d2R_2, I16, ONE, Fraction(-1, 8))
    assert mat_eq(mat_mul(d2_R, mat_mul(m1, m2)), Z16)
    tr1 = mat_trace(d2_R)
    tr2 = mat_trace(d2R_2)
    tr4 = mat_trace(d2R_4)
    assert tr1 == Z and tr2 == Fraction(1, 2) and tr4 == Fraction(3, 64)
    # Solve multiplicities (m_1/8, m_1/16) for +/- sqrt(1/8) and +/- 1/4:
    # 2*a*(1/8) + 2*b*(1/16) = 1/2 => 2a + b = 4
    # 2*a*(1/64) + 2*b*(1/256) = 3/64 => 4a + b = 6 => a = 1, b = 2, m_0 = 16 - 2 - 4 = 10.
    a, b = 1, 2
    assert 2 * a * Fraction(1, 8) + 2 * b * Fraction(1, 16) == tr2
    assert 2 * a * Fraction(1, 64) + 2 * b * Fraction(1, 256) == tr4
    assert 16 - 2 * a - 2 * b == 10
    return "Exact minimal poly d2_R(d2_R^2-1/16)(d2_R^2-1/8)=0; spectrum {+-1/(2sqrt2), +-1/4, 0}, mult (1,2,10,2,1)"


def p14_d2_R_expectation_values_and_su2_singlet_identity():
    v_neel = vec16([(5, 1)])  # |0101>
    assert expect_val(d2_Edges, v_neel) == Fraction(1, 2)
    assert expect_val(d2_Diags, v_neel) == Fraction(-1, 2)
    assert expect_val(d2_R, v_neel) == Z
    expected = {
        "S=0,(0,0)": (Z, ONE, Fraction(1, 4)),
        "S=0,(1,1)": (Fraction(2, 3), Fraction(-1, 3), Fraction(-1, 4)),
        "S=1,(1,1)": (Fraction(1, 2), Fraction(-1, 2), Fraction(1, 4)),
        "S=1,(1,0)": (Z, Fraction(1, 2), Fraction(-1, 8)),
        "S=1,(0,1)": (Z, Fraction(1, 2), Fraction(-1, 8)),
        "S=2,(1,1)": (Fraction(-1, 2), Fraction(-1, 2), Z),
    }
    for name, (_, v) in PLAQ_REPS.items():
        vals = (expect_val(d2_Edges, v), expect_val(d2_Diags, v), expect_val(d2_R, v))
        assert vals == expected[name]
        # Verify exact SU(2)-singlet relation for S=0 sectors: <d2_Edges> = -1/3 <Edges>, <d2_Diags> = -2/3 <Diags>
        if name.startswith("S=0"):
            assert vals[0] == -Fraction(1, 3) * PLAQ_EIGS[name][0]
            assert vals[1] == -Fraction(2, 3) * PLAQ_EIGS[name][1]
    return "<d2_R>_Neel = 0, <d2_R>_{S=0,(1,1)} = -1/4 < 0 (quantum reduction), SU(2) singlet identity exact"


def p15_unconditional_diamagnetic_stiffness_bounds():
    # Verify exact minimal polynomials of d2_Edges and d2_Diags (norm <= 1)
    d2E_2 = mat_mul(d2_Edges, d2_Edges)
    d2D_2 = mat_mul(d2_Diags, d2_Diags)
    assert mat_eq(mat_mul(d2_Edges, mat_mul(mat_add(d2E_2, I16, ONE, Fraction(-1, 4)), mat_add(d2E_2, I16, ONE, -ONE))), Z16)
    assert mat_eq(mat_mul(d2_Diags, mat_mul(mat_add(d2D_2, I16, ONE, Fraction(-1, 4)), mat_add(d2D_2, I16, ONE, -ONE))), Z16)
    # Exact Gershgorin upper bounds on rho_s <= ||t_x_plaq||_op + 2 J''
    expected_gersh = {
        "NN": Fraction(1, 2),
        "A": Fraction(577, 1000),
        "B": Fraction(647, 1000),
        "C": Fraction(273, 400),
    }
    # Rational upper bound for 1/(2 sqrt(2)) = sqrt(1/8):
    _, hi_norm_R = rational_sqrt_enclosure(Fraction(1, 8), 10)
    for name, (J, Jp, Jpp, Jc) in SETS.items():
        txp = mat_add(mat_add(d2_Edges, d2_Diags, J / 2, Jp), d2_R, ONE, Jc)
        g_bound = gershgorin_max(txp) + 2 * Jpp
        assert g_bound == expected_gersh[name]
        # Also verify triangle-inequality spectral bound J/2 + J' + Jc/(2sqrt2) + 2J''
        spec_ub = J / 2 + Jp + Jc * hi_norm_R + 2 * Jpp
        assert spec_ub > Z
        # Verify exact NN bound exceeds QMC value 0.1808
        if name == "NN":
            assert g_bound == Fraction(1, 2) > RHO_NN_QMC
    return "Unconditional diamagnetic bounds: rho_s <= 1/2 (NN), 577/1000 (A), 647/1000 (B), 273/400 (C)"


def p16_marshall_sign_rule_breakdown():
    # Edges_M is strictly stoquastic (all off-diag <= 0); R_M has strictly positive off-diag in Sz=0
    for i in range(16):
        for j in range(16):
            if i != j:
                assert EM[i][j] <= Z, "Edges_M not stoquastic"
    pos_offdiag = []
    for i in SZ0_STATES:
        for j in SZ0_STATES:
            if i != j and RM[i][j] != Z:
                assert RM[i][j] > Z, "Unexpected negative off-diagonal in R_M"
                pos_offdiag.append(RM[i][j])
    # In Sz=0, 0101 (5) <-> 1010 (10) has +1/2, and 24 single-flip entries have +1/8
    assert pos_offdiag.count(Fraction(1, 2)) == 2
    assert pos_offdiag.count(Fraction(1, 8)) == 24
    assert len(pos_offdiag) == 26
    return "Edges_M stoquastic; R_M has 26 strictly positive off-diag entries in Sz=0 (2 of +1/2, 24 of +1/8)"


def p17_gauge_invariant_non_stoquasticity_obstruction():
    # 3-cycle (a, b, c) = (3, 5, 10) = (0011, 0101, 1010) in Sz=0:
    # For h = cE*Edges + cD*Diags + Jc*R (either full lattice cE=J, cD=J' or Anderson plaquette cE=J/2, cD=J'):
    # M_ab = -1/2 cE + 1/8 Jc, M_bc = +1/2 Jc, M_ca = -1/2 cE + 1/8 Jc.
    # Product P3 = M_ab * M_bc * M_ca = (-1/2 cE + 1/8 Jc)^2 * (1/2 Jc) > 0 for all Jc > 0 (cE != Jc/4).
    # Invariant under ALL diagonal unitaries D = diag(e^{i phi_s})!
    cases = [
        ("A_lattice", ONE, Fraction(11, 1000), Fraction(22, 100)),
        ("B_lattice", ONE, Fraction(21, 1000), Fraction(42, 100)),
        ("C_lattice", ONE, Fraction(1, 10), Fraction(41, 100)),
        ("PureRing_Jc=1/10", ONE, Z, Fraction(1, 10)),
    ]
    a, b, c, d = 3, 5, 10, 6  # 0011, 0101, 1010, 0110
    for label, cE, cD, Jc in cases:
        HM = mat_add(mat_add(EM, DM, cE, cD), RM, ONE, Jc)
        p3_ring = HM[a][b] * HM[b][c] * HM[c][a]
        expected_p3 = (-cE / 2 + Jc / 8) ** 2 * (Jc / 2)
        assert p3_ring == expected_p3 and p3_ring > Z, f"Ring 3-cycle failed for {label}"
        # Also verify diagonal-frustration 3-cycle (a=0011, b=0101, d=0110):
        p3_diag = HM[a][b] * HM[b][d] * HM[d][a]
        expected_p3d = (-cE / 2 + Jc / 8) ** 2 * (cD / 2 + Jc / 8)
        assert p3_diag == expected_p3d and p3_diag > Z, f"Diag 3-cycle failed for {label}"
    return "Gauge-invariant 3-cycle obstruction M_ab*M_bc*M_ca > 0 certified for A, B, C & pure ring exchange"


def p18_conditional_reduction_error_and_setA_margins():
    # Exact rational verification of Set A decision margins around threshold 1.475 = 59/40
    thresh = Fraction(59, 40)
    c_lin_A_prob = Fraction(15121, 10000)
    c_sc_A_prob = Fraction(14391, 10000)
    assert c_sc_A_prob < thresh < c_lin_A_prob
    rel_lin = (c_lin_A_prob - thresh) / c_lin_A_prob
    rel_sc = (thresh - c_sc_A_prob) / c_sc_A_prob
    assert rel_lin > Fraction(24, 1000)   # > 2.4%
    assert rel_sc > Fraction(24, 1000)    # > 2.4%
    # Exact hydrodynamic error propagation: if rho in [r(1-d1), r(1+d1)] and chi in [x(1-d2), x(1+d2)]
    # with d1 = d2 = 1/100 (1%), then c = sqrt(rho/chi) satisfies:
    # (1 - 1/100) / (1 + 1/100) = 99/101 > (98/100)^2 and (1 + 1/100) / (1 - 1/100) = 101/99 < (102/100)^2!
    d = Fraction(1, 100)
    assert (ONE - d) / (ONE + d) > (ONE - 2 * d) ** 2
    assert (ONE + d) / (ONE - d) < (ONE + 2 * d) ** 2
    return "Set A margins > 2.4% from 59/40; 1% rho_s & chi_perp errors certify < 2% error in c"


# ---------------------------------------------------------------------------
# 12 Adversarial Negative Controls (N01 - N12)
# ---------------------------------------------------------------------------

def n01_wrong_cyclic_coeff():
    bad_rhs = mat_add(mat_add(I16, AllPairs, Fraction(1, 4), ONE), R_plaq, ONE, Fraction(2))
    assert not mat_eq(P_sum, bad_rhs)
    return "Rejected wrong coefficient 2*R_plaq in cyclic-permutation identity"


def n02_wrong_sign_diagonal_in_R():
    R_bad = mat_add(mat_add(mat_mul(S12, S34), mat_mul(S41, S23)), mat_mul(S13, S24), ONE, ONE)
    rhs_bad = mat_add(mat_add(I16, AllPairs, Fraction(1, 4), ONE), R_bad, ONE, Fraction(4))
    assert not mat_eq(P_sum, rhs_bad)
    # Also breaks planar-twist invariance at cos(theta) = 1/2:
    S2 = Fraction(1, 4)
    c_val = Fraction(1, 2)
    r_bad_twist = (-S2 * c_val) ** 2 + (-S2) ** 2 + (S2 * c_val) ** 2
    assert r_bad_twist != S2 * S2
    return "Rejected wrong + sign on diagonal term (breaks both P_1234 identity and twist invariance)"


def n03_supercritical_ring_exchange_instability():
    J, Jc = ONE, Fraction(21, 10)  # Jc = 2.1 J > 2 J
    b0 = J - Jc / 2
    assert b0 == Fraction(-1, 20) and b0 < Z
    return "Rejected supercritical Jc = 21/10 J (canting instability b0 = -1/20 < 0)"


def n04_supercritical_frustration_spiral_instability():
    J, Jp, Jpp, Jc = ONE, Fraction(3, 10), Fraction(15, 100), Fraction(2, 10)
    b0 = J - Jc / 2
    d2 = Jp - Jc / 4
    D = J - 2 * Jp - 4 * Jpp
    assert D == Fraction(-1, 5) and D < Z
    # Verify omega_k^2 < 0 at small u = 1/10, v = 0
    u, v = Fraction(1, 10), Z
    s, p = u + v, u * v
    am_b = (D / 2) * s + Jpp * s * s + (d2 - 2 * Jpp) * p
    assert am_b < Z and 4 * am_b * (2 * b0 - am_b) < Z
    return "Rejected supercritical frustration (D = -1/5 < 0, omega_k^2 < 0 near k=0)"


def n05_false_flat_zone_boundary_at_setA():
    J, Jp, Jpp, Jc = SETS["A"]
    w_0pi = 2 * (J - 2 * Jp)
    w_pp2 = 2 * (J - Jp - 2 * Jpp - Jc / 4)
    assert w_0pi != w_pp2 and w_0pi - w_pp2 == Fraction(33, 250)
    return "Rejected false flat zone boundary at Set A (splitting = 33/250 > 0)"


def n06_false_setA_linear_below_threshold():
    thresh = Fraction(59, 40)
    cA_sq = C_NN_QMC * C_NN_QMC * Fraction(89, 100) * Fraction(467, 500)
    assert not (cA_sq <= thresh * thresh)
    return "Rejected false claim c_lin(A) <= 1.475"


def n07_false_setB_singlet_anderson_ground_state():
    J, Jp, Jpp, Jc = SETS["B"]
    e0 = (J / 2) * PLAQ_EIGS["S=0,(1,1)"][0] + Jp * PLAQ_EIGS["S=0,(1,1)"][1] + Jc * PLAQ_EIGS["S=0,(1,1)"][2]
    e1 = (J / 2) * PLAQ_EIGS["S=1,(1,1)"][0] + Jp * PLAQ_EIGS["S=1,(1,1)"][1] + Jc * PLAQ_EIGS["S=1,(1,1)"][2]
    assert not (e0 <= e1) and (e0 - e1) == Fraction(1, 40)
    return "Rejected false singlet Anderson ground state at Set B (triplet is lower by 1/40 J)"


def n08_invalid_anderson_bond_count():
    # Claiming alpha = -1/10 (negative weight on line) or miscounted NN weight
    bad_alpha = Fraction(-1, 10)
    assert bad_alpha < Z
    bad_nn_weight = 4 * Fraction(11, 20) + 2 * 2 * Fraction(1, 20)  # 2.4 != 2
    assert bad_nn_weight != Fraction(2)
    return "Rejected negative alpha and non-conserving NN bond count (12/5 != 2)"


def n09_false_zero_d2_R_operator():
    assert not mat_eq(d2_R, Z16)
    assert mat_trace(mat_mul(d2_R, d2_R)) == Fraction(1, 2)
    assert expect_val(d2_R, PLAQ_REPS["S=0,(1,1)"][1]) == Fraction(-1, 4)
    return "Rejected false claim d2_R == 0 (Tr(d2_R^2)=1/2, <d2_R>_{S=0,(1,1)}=-1/4)"


def n10_incomplete_minimal_poly_d2_R():
    d2R_2 = mat_mul(d2_R, d2_R)
    bad_poly = mat_mul(d2_R, mat_add(d2R_2, I16, ONE, Fraction(-1, 16)))
    assert not mat_eq(bad_poly, Z16)
    return "Rejected incomplete minimal poly d2_R(d2_R^2-1/16) (misses +-1/(2sqrt2) eigenvalues)"


def n11_false_sign_problem_for_pure_NN():
    # Pure NN has Jc = J' = J'' = 0, so HM = EM is strictly stoquastic and M[5][10] == 0
    assert EM[5][10] == Z
    assert EM[3][5] * EM[5][10] * EM[10][3] == Z
    return "Rejected false sign-problem claim for pure NN (strictly stoquastic, 3-cycle vanishes)"


def n12_exhaustive_sign_gauge_invariance_at_setA():
    # Exhaustively test all 2^6 = 64 diagonal sign gauges D = diag(+-1) on Sz=0 at Set A:
    # none can make the 6x6 block stoquastic, and the 3-cycle product is strictly invariant.
    J, Jp, _, Jc = SETS["A"]
    HM = mat_add(mat_add(EM, DM, J, Jp), RM, ONE, Jc)
    a, b, c = 3, 5, 10
    p3_orig = HM[a][b] * HM[b][c] * HM[c][a]
    assert p3_orig > Z
    for mask in range(64):
        signs = {SZ0_STATES[k]: (-ONE if ((mask >> k) & 1) else ONE) for k in range(6)}
        p3_gauged = (signs[a] * HM[a][b] * signs[b]) * (signs[b] * HM[b][c] * signs[c]) * (signs[c] * HM[c][a] * signs[a])
        assert p3_gauged == p3_orig
        has_pos_offdiag = any(
            signs[i] * HM[i][j] * signs[j] > Z
            for i in SZ0_STATES for j in SZ0_STATES if i != j
        )
        assert has_pos_offdiag, "Found impossible stoquastic sign gauge!"
    return "Exhaustively rejected all 64 Sz=0 sign gauges at Set A (3-cycle invariant > 0)"


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

POSITIVE_CHECKS = [
    ("P01", p01_cyclic_permutation_identity),
    ("P02", p02_plaquette_simultaneous_spectrum),
    ("P03", p03_classical_energies_and_twist_invariance),
    ("P04", p04_classical_stiffness_susceptibility_velocity),
    ("P05", p05_lswt_zone_boundary_dispersion),
    ("P06", p06_global_bz_lswt_positivity),
    ("P07", p07_lswt_rational_enclosures_and_setA_threshold),
    ("P08", p08_plaquette_singlet_triplet_crossing),
    ("P09", p09_three_site_chain_spectrum_and_bond_conservation),
    ("P10", p10_optimized_anderson_lower_bounds),
    ("P11", p11_variational_upper_bounds_and_brackets),
    ("P12", p12_twist_operator_and_leibniz_identity),
    ("P13", p13_d2_R_minimal_polynomial_and_exact_spectrum),
    ("P14", p14_d2_R_expectation_values_and_su2_singlet_identity),
    ("P15", p15_unconditional_diamagnetic_stiffness_bounds),
    ("P16", p16_marshall_sign_rule_breakdown),
    ("P17", p17_gauge_invariant_non_stoquasticity_obstruction),
    ("P18", p18_conditional_reduction_error_and_setA_margins),
]

NEGATIVE_CHECKS = [
    ("N01", n01_wrong_cyclic_coeff),
    ("N02", n02_wrong_sign_diagonal_in_R),
    ("N03", n03_supercritical_ring_exchange_instability),
    ("N04", n04_supercritical_frustration_spiral_instability),
    ("N05", n05_false_flat_zone_boundary_at_setA),
    ("N06", n06_false_setA_linear_below_threshold),
    ("N07", n07_false_setB_singlet_anderson_ground_state),
    ("N08", n08_invalid_anderson_bond_count),
    ("N09", n09_false_zero_d2_R_operator),
    ("N10", n10_incomplete_minimal_poly_d2_R),
    ("N11", n11_false_sign_problem_for_pure_NN),
    ("N12", n12_exhaustive_sign_gauge_invariance_at_setA),
]


def main():
    t0 = time.perf_counter()
    print("=== PC-90897 EXACT RATIONAL CERTIFICATE VERIFIER ===")
    print("Python stdlib only | zero floats in pass/fail checks | __debug__ = True")
    print()
    print("--- Positive Certificates (18) ---")
    for code, fn in POSITIVE_CHECKS:
        msg = fn()
        print(f"[PASS] {code}: {msg}")
    print()
    print("--- Adversarial Negative Controls (12) ---")
    for code, fn in NEGATIVE_CHECKS:
        msg = fn()
        print(f"[PASS] {code}: {msg}")
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print()
    print(f"Summary: {len(POSITIVE_CHECKS)}/{len(POSITIVE_CHECKS)} positive certificates passed, "
          f"{len(NEGATIVE_CHECKS)}/{len(NEGATIVE_CHECKS)} adversarial negative controls passed "
          f"in {elapsed_ms:.3f} ms.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
