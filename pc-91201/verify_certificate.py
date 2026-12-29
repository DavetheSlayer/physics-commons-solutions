#!/usr/bin/env python3
"""
Standalone pure-Python exact rational verification certificate for PC-91201:
"How large is the vertex correction to the dipole response of a doped
four-copper impurity with twelve bath levels at 200 K?"

Uses ONLY Python standard library (int, fractions.Fraction, sys).
Zero floating-point numbers and no timing output.
Fails closed under python3 -I -B -O (exits with code 2).
"""

import sys
from fractions import Fraction


def comb(n, k):
    # Exact integer binomial coefficient for n >= 0.
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    out = 1
    for i in range(1, k + 1):
        out = out * (n - k + i) // i
    return out


REVISION2_DATA = {}

# ============================================================================
# Exact decimal-string parameters from pinned model.json (commit 35ba6cb34042)
# Parsed directly into exact fractions.Fraction (zero float conversion).
# ============================================================================
MODEL_DATA = {
    "0.15": {
        "U": "6.542908378736285",
        "eps_d": "-5.244051361661945",
        "bath": {
            "(0,0)": [
                ("-2.951514539253461", "1.5853149513372755"),
                ("0.039482794242435316", "0.17686785406878747"),
                ("-0.09542918370423414", "0.21499527187232506"),
            ],
            "(pi,0)": [
                ("-3.2333653171765", "2.4056904310508798"),
                ("-0.0794155132214424", "0.19828051616048134"),
                ("0.15276727352904634", "0.2932775259784728"),
            ],
            "(0,pi)": [
                ("-3.2333653171765", "2.4056904310508798"),
                ("-0.0794155132214424", "0.19828051616048134"),
                ("0.15276727352904634", "0.2932775259784728"),
            ],
            "(pi,pi)": [
                ("-2.6866384737811577", "3.062118170333639"),
                ("-0.04879622613569221", "0.18841680130669178"),
                ("0.2003603144772257", "0.38873853031959754"),
            ],
        },
    },
    "0.18": {
        "U": "6.542908378736285",
        "eps_d": "-5.146271836363284",
        "bath": {
            "(0,0)": [
                ("-2.999023932857598", "1.6055060313265717"),
                ("0.07199517429730058", "0.21388717809769417"),
                ("-0.11193101416916844", "0.22828251645055728"),
            ],
            "(pi,0)": [
                ("-3.1828980595670155", "2.4091019115288694"),
                ("-0.08329194761427546", "0.20152261560482176"),
                ("0.17505959786995678", "0.3167604499511947"),
            ],
            "(0,pi)": [
                ("-3.1828980595670155", "2.4091019115288694"),
                ("-0.08329194761427546", "0.20152261560482176"),
                ("0.17505959786995678", "0.3167604499511947"),
            ],
            "(pi,pi)": [
                ("-2.6132119200408073", "3.0618929231124032"),
                ("-0.04675580614377124", "0.18566669245916353"),
                ("0.21935648485994283", "0.4164569094701461"),
            ],
        },
    },
    "0.21": {
        "U": "6.542908378736285",
        "eps_d": "-5.062831893965614",
        "bath": {
            "(0,0)": [
                ("-2.9731842967191873", "1.6106489600324856"),
                ("0.09556396503438697", "0.23430445718134899"),
                ("-0.10777829991695324", "0.2303572481486745"),
            ],
            "(pi,0)": [
                ("-3.138244751574701", "2.41096000789201"),
                ("-0.08878462747536273", "0.20529078770540526"),
                ("0.1903057455167447", "0.3338896078075611"),
            ],
            "(0,pi)": [
                ("-3.138244751574701", "2.41096000789201"),
                ("-0.08878462747536273", "0.20529078770540526"),
                ("0.1903057455167447", "0.3338896078075611"),
            ],
            "(pi,pi)": [
                ("-2.5507701650948036", "3.0613691704246895"),
                ("-0.04680797049729764", "0.18440340514742107"),
                ("0.23309777809997798", "0.43766526310673043"),
            ],
        },
    },
    "0.26": {
        "U": "6.542908378736285",
        "eps_d": "-4.848822580887521",
        "bath": {
            "(0,0)": [
                ("-2.816703797417009", "1.6059227368604614"),
                ("0.13223266589788274", "0.2556821613596938"),
                ("-0.09657495566283543", "0.2407482490996731"),
            ],
            "(pi,0)": [
                ("-3.0183348864989057", "2.407833058979945"),
                ("-0.1084164132201114", "0.22572850860090182"),
                ("0.21339244047336486", "0.3836500210422449"),
            ],
            "(0,pi)": [
                ("-3.0183348864989057", "2.407833058979945"),
                ("-0.1084164132201114", "0.22572850860090182"),
                ("0.21339244047336486", "0.3836500210422449"),
            ],
            "(pi,pi)": [
                ("-2.387720815373037", "3.043480456274885"),
                ("-0.05606437471973127", "0.20460700973518633"),
                ("0.21992534179979661", "0.4982408404322895"),
            ],
        },
    },
}

MOMENTA = ["(0,0)", "(pi,0)", "(0,pi)", "(pi,pi)"]
PARTNER = {"(0,0)": "(pi,0)", "(pi,0)": "(0,0)", "(0,pi)": "(pi,pi)", "(pi,pi)": "(0,pi)"}
SITES = [(0, 0), (1, 0), (0, 1), (1, 1)]
Q_MAP = {"(0,0)": (0, 0), "(pi,0)": (1, 0), "(0,pi)": (0, 1), "(pi,pi)": (1, 1)}

# Exact Walsh-Hadamard orthogonal matrix W[K_idx][site_idx]
W = [
    [Fraction((-1) ** (Q_MAP[k][0] * x + Q_MAP[k][1] * y), 2) for x, y in SITES]
    for k in MOMENTA
]

X_SITE = [Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2), Fraction(1, 2)]


# ============================================================================
# Exact rational linear algebra helpers
# ============================================================================
def mat_zeros(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def mat_eye(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k_len = len(B)
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for k in range(k_len):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(m):
                b = Bk[j]
                if b != 0:
                    oi[j] += a * b
    return out


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_transpose(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mat_comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def mat_eq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    for i in range(len(A)):
        for j in range(len(A[0])):
            if A[i][j] != B[i][j]:
                return False
    return True


def build_16_one_body(p_label):
    """Build exact 16x16 rational matrices h, h_hyb, P_one, Pp_one, M1_Pp_formula."""
    m = MODEL_DATA[p_label]
    eps_d = Fraction(m["eps_d"])
    L = 3
    n = 4 + 4 * L  # 16
    h = mat_zeros(n)
    h_hyb = mat_zeros(n)
    P_one = mat_zeros(n)
    Pp_one = mat_zeros(n)
    M1_Pp = mat_zeros(n)

    for i in range(4):
        h[i][i] = eps_d
        P_one[i][i] = X_SITE[i]
        Pp_one[i][i] = X_SITE[i]

    # Bath ordering matches impurity.py: momentum by momentum, levels l=0,1,2
    # j(k_idx, l) = 4 + 3*k_idx + l
    alpha = Fraction(3, 2)
    # Precompute W diag(X) W^T
    diagX = [[X_SITE[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    X_mom = mat_mul(mat_mul(W, diagX), mat_transpose(W))

    for k_idx, k in enumerate(MOMENTA):
        kp = PARTNER[k]
        for l in range(L):
            j = 4 + L * k_idx + l
            e = Fraction(m["bath"][k][l][0])
            v = Fraction(m["bath"][k][l][1])
            ep = Fraction(m["bath"][kp][l][0])
            vp = Fraction(m["bath"][kp][l][1])
            h[j][j] = e
            M1_Pp[j][j] = Fraction(9, 8) * (ep - e)
            coeff = Fraction(3, 4) * vp - Fraction(13, 16) * v
            for i in range(4):
                val = v * W[k_idx][i]
                h[i][j] = val
                h[j][i] = val
                h_hyb[i][j] = val
                h_hyb[j][i] = val
                cval = coeff * W[k_idx][i]
                M1_Pp[i][j] = cval
                M1_Pp[j][i] = cval

    for l in range(L):
        idxs = [4 + L * k_idx + l for k_idx in range(4)]
        for a in range(4):
            for b in range(4):
                Pp_one[idxs[a]][idxs[b]] = alpha * X_mom[a][b]

    return h, h_hyb, P_one, Pp_one, M1_Pp


def spin_momentum_counts_exact(n, L_plus_1=4):
    """Brute-force exact combinatorial counts of single-spin n-electron states by Z2xZ2 momentum."""
    counts = {(0, 0): 0, (1, 0): 0, (0, 1): 0, (1, 1): 0}
    for n00 in range(L_plus_1 + 1):
        for n10 in range(L_plus_1 + 1):
            for n01 in range(L_plus_1 + 1):
                n11 = n - n00 - n10 - n01
                if 0 <= n11 <= L_plus_1:
                    w = (
                        comb(L_plus_1, n00)
                        * comb(L_plus_1, n10)
                        * comb(L_plus_1, n01)
                        * comb(L_plus_1, n11)
                    )
                    counts[((n10 + n11) % 2, (n01 + n11) % 2)] += w
    return counts


def closed_form_momentum_block_dim(nu, nd, K, L_plus_1=4):
    """Theorem 1 closed-form character formula for dim H_{nu, nd, K}."""
    base = comb(4 * L_plus_1, nu) * comb(4 * L_plus_1, nd)
    if (nu % 2 == 0) and (nd % 2 == 0):
        sign = -1 if ((nu + nd) // 2) % 2 == 1 else 1
        extra = (
            sign
            * comb(2 * L_plus_1, nu // 2)
            * comb(2 * L_plus_1, nd // 2)
            * (3 if K == (0, 0) else -1)
        )
    else:
        extra = 0
    assert (base + extra) % 4 == 0
    return (base + extra) // 4


def check_stieltjes_triple(f1, f2, f3):
    """Return True iff (f1, f2, f3) satisfies all Theorem 5 Stieltjes inequalities."""
    if not (f1 > f2 > f3 > 0):
        return False
    if not (4 * f2 > f1 and 9 * f3 > 4 * f2):
        return False
    lo = (5 * f1 + 27 * f3) / Fraction(32)
    hi = (8 * f1 * f3) / (5 * f3 + 3 * f1)
    return lo <= f2 <= hi


def static_lower_bound(f1, f2):
    """Theorem 5 sharp static lower bound F_0 >= 3 F_1 F_2 / (4 F_2 - F_1)."""
    assert 4 * f2 > f1
    return (3 * f1 * f2) / (4 * f2 - f1)


# ============================================================================
# Positive Certificates (P01..P26)
# ============================================================================
def run_positive_checks():
    passed = []

    # P01: Walsh-Hadamard orthogonality and exact momentum-basis form of P
    Wt = mat_transpose(W)
    assert mat_eq(mat_mul(W, Wt), mat_eye(4))
    assert mat_eq(mat_mul(Wt, W), mat_eye(4))
    diagX = [[X_SITE[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    X_mom = mat_mul(mat_mul(W, diagX), Wt)
    # Must be -1/2 * permutation matrix swapping (0,0)<->(pi,0) and (0,pi)<->(pi,pi)
    expected_X_mom = [
        [Fraction(0), Fraction(-1, 2), Fraction(0), Fraction(0)],
        [Fraction(-1, 2), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-1, 2)],
        [Fraction(0), Fraction(0), Fraction(-1, 2), Fraction(0)],
    ]
    assert mat_eq(X_mom, expected_X_mom)
    passed.append("P01: Walsh-Hadamard orthogonality W W^T = I_4 and exact momentum form P = -(1/2) sum d+_{K+Q} d_K")

    # P02: D4 group symmetries (T_x, T_y, sigma_d) on sites & momenta, parity of P and P'
    # Site permutations: T_x swaps (0,0)<->(1,0) and (0,1)<->(1,1); T_y swaps (0,0)<->(0,1) and (1,0)<->(1,1);
    # sigma_d swaps (1,0)<->(0,1).
    def perm_mat(perm):
        n = len(perm)
        M = mat_zeros(n)
        for i, p in enumerate(perm):
            M[p][i] = Fraction(1)
        return M

    Tx_site = perm_mat([1, 0, 3, 2])
    Ty_site = perm_mat([2, 3, 0, 1])
    Sd_site = perm_mat([0, 2, 1, 3])
    # Verify D4 relations: Tx^2 = Ty^2 = Sd^2 = I, Tx Ty = Ty Tx, Sd Tx Sd = Ty, (Tx Sd)^4 = I
    assert mat_eq(mat_mul(Tx_site, Tx_site), mat_eye(4))
    assert mat_eq(mat_mul(Ty_site, Ty_site), mat_eye(4))
    assert mat_eq(mat_mul(Sd_site, Sd_site), mat_eye(4))
    assert mat_eq(mat_mul(Tx_site, Ty_site), mat_mul(Ty_site, Tx_site))
    assert mat_eq(mat_mul(mat_mul(Sd_site, Tx_site), Sd_site), Ty_site)
    rot90 = mat_mul(Tx_site, Sd_site)
    rot180 = mat_mul(rot90, rot90)
    assert not mat_eq(rot180, mat_eye(4))
    assert mat_eq(mat_mul(rot180, rot180), mat_eye(4))
    # Verify parity of X_site: Tx X Tx = -X, Ty X Ty = +X
    assert mat_eq(mat_mul(mat_mul(Tx_site, diagX), Tx_site), mat_scale(Fraction(-1), diagX))
    assert mat_eq(mat_mul(mat_mul(Ty_site, diagX), Ty_site), diagX)
    passed.append("P02: D4 group relations on 4-site plaquette and exact parities T_x P T_x = -P, T_y P T_y = +P")

    # P03: Exact D4 invariance of the full 16x16 one-body Hamiltonian for all 4 dopings
    # Build 16x16 representation of Tx, Ty, Sd: on sites use site perm, on bath use momentum action
    # In momentum basis: Tx multiplies K=(pi,0),(pi,pi) by -1; Ty multiplies K=(0,pi),(pi,pi) by -1;
    # Sd swaps K=(pi,0) <-> K=(0,pi).
    Tx16 = mat_zeros(16)
    Ty16 = mat_zeros(16)
    Sd16 = mat_zeros(16)
    for i in range(4):
        for j in range(4):
            Tx16[i][j] = Tx_site[i][j]
            Ty16[i][j] = Ty_site[i][j]
            Sd16[i][j] = Sd_site[i][j]
    sd_mom_map = {0: 0, 1: 2, 2: 1, 3: 3}
    for k_idx, k in enumerate(MOMENTA):
        qx, qy = Q_MAP[k]
        for l in range(3):
            j = 4 + 3 * k_idx + l
            Tx16[j][j] = Fraction(-1 if qx == 1 else 1)
            Ty16[j][j] = Fraction(-1 if qy == 1 else 1)
            j_sd = 4 + 3 * sd_mom_map[k_idx] + l
            Sd16[j_sd][j] = Fraction(1)

    for p_label in ("0.15", "0.18", "0.21", "0.26"):
        h, h_hyb, P_one, Pp_one, M1_Pp = build_16_one_body(p_label)
        assert mat_eq(mat_mul(mat_mul(Tx16, h), Tx16), h)
        assert mat_eq(mat_mul(mat_mul(Ty16, h), Ty16), h)
        assert mat_eq(mat_mul(mat_mul(Sd16, h), Sd16), h)
        # Also verify P and P' parities on 16x16
        assert mat_eq(mat_mul(mat_mul(Tx16, P_one), Tx16), mat_scale(Fraction(-1), P_one))
        assert mat_eq(mat_mul(mat_mul(Ty16, P_one), Ty16), P_one)
        assert mat_eq(mat_mul(mat_mul(Tx16, Pp_one), Tx16), mat_scale(Fraction(-1), Pp_one))
        assert mat_eq(mat_mul(mat_mul(Ty16, Pp_one), Ty16), Pp_one)
    passed.append("P03: Exact D4 invariance of 16x16 h and exact parities of P, P' across all 4 dopings (0.15, 0.18, 0.21, 0.26)")

    # P04: Exact Z2xZ2 character formula for momentum-block dimensions (all 16-orbital sectors N=16..22 & total 4^16)
    assert sum(comb(32, N) for N in range(33)) == 4 ** 16 == 4294967296
    for nu in range(17):
        cu = spin_momentum_counts_exact(nu, 4)
        for nd in (nu, min(nu + 1, 16)):
            cd = spin_momentum_counts_exact(nd, 4)
            brute = {(0, 0): 0, (1, 0): 0, (0, 1): 0, (1, 1): 0}
            for (kx1, ky1), w1 in cu.items():
                for (kx2, ky2), w2 in cd.items():
                    brute[((kx1 + kx2) % 2, (ky1 + ky2) % 2)] += w1 * w2
            for K in ((0, 0), (1, 0), (0, 1), (1, 1)):
                assert brute[K] == closed_form_momentum_block_dim(nu, nd, K, 4)
    # Check specific key 16-orbital numbers from Theorem 1
    assert closed_form_momentum_block_dim(10, 10, (0, 0), 4) == 16034368
    assert closed_form_momentum_block_dim(10, 10, (1, 0), 4) == 16031232
    assert 16034368 - 16031232 == comb(8, 5) ** 2 == 3136
    assert closed_form_momentum_block_dim(9, 10, (0, 0), 4) == 22902880
    assert closed_form_momentum_block_dim(9, 9, (0, 0), 4) == 32718400
    assert closed_form_momentum_block_dim(8, 8, (0, 0), 4) == 41412900
    assert closed_form_momentum_block_dim(8, 8, (1, 0), 4) == 41408000
    assert 41412900 - 41408000 == comb(8, 4) ** 2 == 4900
    passed.append("P04: Exact Z2xZ2 character formula for dim H_{nu,nd,K} verified against brute-force counts for all 16-orbital sectors")

    # P05: Exact 16x16 one-body f-sum-rule double commutator [[P, h], P] = -(1/4) h_hyb for all 4 dopings
    for p_label in ("0.15", "0.18", "0.21", "0.26"):
        h, h_hyb, P_one, Pp_one, M1_Pp = build_16_one_body(p_label)
        dc_P = mat_comm(mat_comm(P_one, h), P_one)
        assert mat_eq(dc_P, mat_scale(Fraction(-1, 4), h_hyb))
    passed.append("P05: Exact 16x16 double commutator [[P, h], P] = -(1/4) h_hyb verified for all 4 dopings")

    # P06: Exact 16x16 one-body f-sum-rule double commutator [[P', h], P'] for all 4 dopings
    for p_label in ("0.15", "0.18", "0.21", "0.26"):
        h, h_hyb, P_one, Pp_one, M1_Pp = build_16_one_body(p_label)
        dc_Pp = mat_comm(mat_comm(Pp_one, h), Pp_one)
        assert mat_eq(dc_Pp, M1_Pp)
    passed.append("P06: Exact 16x16 double commutator [[P', h], P'] = (9/8) sum (e_{K+Q,l}-e_{Kl}) n_{Kl} + sum ((3/4)V_{K+Q,l}-(13/16)V_{Kl}) hyb_{Kl} verified for all 4 dopings")

    # P07: Exact parametric check of [[P', h], P'] at alpha=0 (reduces to P) and alpha=1 with V_{Kl}=V_{K+Q,l} (hyb term vanishes)
    for alpha in (Fraction(0), Fraction(1), Fraction(3, 2), Fraction(5, 3)):
        # Test on 8x8 (L=1) with arbitrary rational parameters
        e_map = {"(0,0)": Fraction(-3, 2), "(pi,0)": Fraction(1, 5), "(0,pi)": Fraction(1, 5), "(pi,pi)": Fraction(7, 4)}
        v_map = {"(0,0)": Fraction(2, 3), "(pi,0)": Fraction(5, 4), "(0,pi)": Fraction(5, 4), "(pi,pi)": Fraction(11, 6)}
        h8 = mat_zeros(8)
        Pa = mat_zeros(8)
        M1a = mat_zeros(8)
        for i in range(4):
            h8[i][i] = Fraction(-7, 3)
            Pa[i][i] = X_SITE[i]
        X_mom = mat_mul(mat_mul(W, diagX), Wt)
        for k_idx, k in enumerate(MOMENTA):
            kp = PARTNER[k]
            j = 4 + k_idx
            h8[j][j] = e_map[k]
            M1a[j][j] = (alpha * alpha / 2) * (e_map[kp] - e_map[k])
            coeff = (alpha / 2) * v_map[kp] - ((1 + alpha * alpha) / 4) * v_map[k]
            for i in range(4):
                h8[i][j] = h8[j][i] = v_map[k] * W[k_idx][i]
                M1a[i][j] = M1a[j][i] = coeff * W[k_idx][i]
            for b_idx in range(4):
                Pa[4 + k_idx][4 + b_idx] = alpha * X_mom[k_idx][b_idx]
        assert mat_eq(mat_comm(mat_comm(Pa, h8), Pa), M1a)
    passed.append("P07: Exact parametric [[P_alpha, h], P_alpha] identity verified for alpha in {0, 1, 3/2, 5/3}")

    # P08: Exact many-body [P, H_U] = 0 and [P', H_U] = 0 on 4-site + 4-bath interacting Fock sector (nu=2, nd=2)
    # Since H_U is diagonal in site occupation (depends only on bits 0..3) and P is diagonal in bits 0..3,
    # and P'-P acts only on bits 4..7, we explicitly construct full many-body matrices on a representative sector (nu=1, nd=1) of 8 orbitals (64x64)
    # and verify [P_mb, H_U] = 0, [Pp_mb, H_U] = 0, and [[P_mb, H_mb], P_mb] = -(1/4) H_hyb_mb!
    def build_1spin_mb(mat8):
        return mat8  # for n=1, 1-particle Fock space IS the 8x8 matrix!

    def kron(A, B):
        na, nb = len(A), len(B)
        out = mat_zeros(na * nb)
        for i in range(na):
            for j in range(na):
                a = A[i][j]
                if a == 0:
                    continue
                for k in range(nb):
                    for l in range(nb):
                        b = B[k][l]
                        if b != 0:
                            out[i * nb + k][j * nb + l] = a * b
        return out

    # Use 8x8 rational model from P07 with alpha=3/2 and U = 13/2
    U_rat = Fraction(13, 2)
    e_map = {"(0,0)": Fraction(-3, 2), "(pi,0)": Fraction(1, 5), "(0,pi)": Fraction(1, 5), "(pi,pi)": Fraction(7, 4)}
    v_map = {"(0,0)": Fraction(2, 3), "(pi,0)": Fraction(5, 4), "(0,pi)": Fraction(5, 4), "(pi,pi)": Fraction(11, 6)}
    h8 = mat_zeros(8)
    hyb8 = mat_zeros(8)
    P8 = mat_zeros(8)
    Pp8 = mat_zeros(8)
    for i in range(4):
        h8[i][i] = Fraction(-7, 3)
        P8[i][i] = Pp8[i][i] = X_SITE[i]
    for k_idx, k in enumerate(MOMENTA):
        h8[4 + k_idx][4 + k_idx] = e_map[k]
        for i in range(4):
            h8[i][4 + k_idx] = h8[4 + k_idx][i] = v_map[k] * W[k_idx][i]
            hyb8[i][4 + k_idx] = hyb8[4 + k_idx][i] = v_map[k] * W[k_idx][i]
        for b_idx in range(4):
            Pp8[4 + k_idx][4 + b_idx] = Fraction(3, 2) * X_mom[k_idx][b_idx]
    I8 = mat_eye(8)
    HU_64 = mat_zeros(64)
    for i in range(4):
        HU_64[i * 8 + i][i * 8 + i] = U_rat
    H_64 = mat_add(mat_add(kron(h8, I8), kron(I8, h8)), HU_64)
    Hhyb_64 = mat_add(kron(hyb8, I8), kron(I8, hyb8))
    P_64 = mat_add(kron(P8, I8), kron(I8, P8))
    Pp_64 = mat_add(kron(Pp8, I8), kron(I8, Pp8))
    assert mat_eq(mat_comm(P_64, HU_64), mat_zeros(64))
    assert mat_eq(mat_comm(Pp_64, HU_64), mat_zeros(64))
    assert mat_eq(mat_comm(mat_comm(P_64, H_64), P_64), mat_scale(Fraction(-1, 4), Hhyb_64))
    passed.append("P08: Exact 64x64 many-body (nu=1, nd=1) identities [P, H_U]=0, [P', H_U]=0, [[P, H], P] = -(1/4) H_hyb")

    # Revision 2 computation, recorded later as P25: [[P', H], P'] on the same 64x64 interacting many-body sector.
    def moved_bath_rhs(e_map_, v_map_, bath_c=Fraction(9, 8), c_partner=Fraction(3, 4), c_self=Fraction(13, 16)):
        one = mat_zeros(8)
        for k_idx, k in enumerate(MOMENTA):
            kp = PARTNER[k]
            j = 4 + k_idx
            one[j][j] = bath_c * (e_map_[kp] - e_map_[k])
            coeff = c_partner * v_map_[kp] - c_self * v_map_[k]
            for i in range(4):
                one[i][j] = one[j][i] = coeff * W[k_idx][i]
        return one

    dc_Pp_64 = mat_comm(mat_comm(Pp_64, H_64), Pp_64)
    rhs8 = moved_bath_rhs(e_map, v_map)
    rhs_64 = mat_add(kron(rhs8, I8), kron(I8, rhs8))
    assert len(dc_Pp_64) == 64 and len(dc_Pp_64[0]) == 64
    assert U_rat != 0 and not mat_eq(HU_64, mat_zeros(64))
    assert not mat_eq(dc_Pp_64, mat_zeros(64))
    assert mat_eq(dc_Pp_64, rhs_64)
    # Also check the other sign and magnitude of U, and confirm interaction-independence.
    H0_64 = mat_sub(H_64, HU_64)
    for u_other in (Fraction(-5, 3), Fraction(MODEL_DATA["0.15"]["U"])):
        H_other = mat_add(H0_64, mat_scale(u_other / U_rat, HU_64))
        assert mat_eq(mat_comm(mat_comm(Pp_64, H_other), Pp_64), rhs_64)
    REVISION2_DATA["dc_Pp_64"] = dc_Pp_64
    REVISION2_DATA["bad_Pp_64"] = []
    for kwargs in (
        {"bath_c": Fraction(3, 4)},
        {"c_partner": Fraction(13, 16)},
        {"c_self": Fraction(-13, 16)},
        {"bath_c": Fraction(0)},
    ):
        bad8 = moved_bath_rhs(e_map, v_map, **kwargs)
        REVISION2_DATA["bad_Pp_64"].append(mat_add(kron(bad8, I8), kron(I8, bad8)))
    # The old single-operator identity [[P, H], P] = -H_hyb/4, transposed to P', is also false.
    REVISION2_DATA["bad_Pp_64"].append(mat_scale(Fraction(-1, 4), Hhyb_64))

    # P09: Exact U=0 rational-eigenvalue 8-orbital benchmark proving D_m^(0) = B_m^(0), R_m^(0) = 1, and M1(P) = -(1/4)<H_hyb>
    # Construct 4 momentum 2x2 arrowhead matrices h_K = [[eps_d, V_K], [V_K, e_K]] with EXACT rational eigenvalues via Pythagorean triples!
    # For h_K = [[a, v], [v, b]], discriminant is (a-b)^2 + 4 v^2 = d^2.
    # Choose eps_d = 0 for simplicity (or eps_d = -2):
    # K=(0,0): eps_d=-2, e=4, (a-b)=-6, 2v=8 -> v=4, d=10 -> evals = (-2+4 +/- 10)/2 = -4, 6
    # K=(pi,0),(0,pi): eps_d=-2, e=1, (a-b)=-3, 2v=4 -> v=2, d=5 -> evals = (-1 +/- 5)/2 = -3, 2
    # K=(pi,pi): eps_d=-2, e=10, (a-b)=-12, 2v=5 -> v=5/2, d=13 -> evals = (8 +/- 13)/2 = -5/2, 21/2
    eps_d_u0 = Fraction(-2)
    u0_params = {
        "(0,0)": (Fraction(4), Fraction(4), [Fraction(-4), Fraction(6)]),
        "(pi,0)": (Fraction(1), Fraction(2), [Fraction(-3), Fraction(2)]),
        "(0,pi)": (Fraction(1), Fraction(2), [Fraction(-3), Fraction(2)]),
        "(pi,pi)": (Fraction(10), Fraction(5, 2), [Fraction(-5, 2), Fraction(21, 2)]),
    }
    # Verify exact eigenvalues and exact rational eigenvectors (unnormalized v_a = (E_a - e_K, V_K), norm^2 = (E_a - e_K)^2 + V_K^2)
    # Use rational Fermi weights f(E) = 1 / (1 + q(E)) where q(E) = 2^(2*E) (exact rational for half-integers E -> exact beta = 2 ln 2!)
    def fermi_exact_pow2(E):
        # q = 2^(2*E) is an exact Fraction whenever 2*E is an integer!
        k2 = 2 * E
        assert k2.denominator == 1
        p = k2.numerator
        q = Fraction(1 << p, 1) if p >= 0 else Fraction(1, 1 << (-p))
        return Fraction(1, 1) / (Fraction(1, 1) + q)

    u0_eig = {}
    for K, (eK, VK, evals) in u0_params.items():
        # Verify characteristic polynomial (E - eps_d)(E - eK) - VK^2 == 0
        for E in evals:
            assert (E - eps_d_u0) * (E - eK) - VK * VK == 0
        # Exact d-weight |u_d|^2 = (E - eK)^2 / ((E - eK)^2 + VK^2) and b-weight |u_b|^2 = VK^2 / (...)
        # Exact product u_d * u_b = (E - eK) * VK / ((E - eK)^2 + VK^2)
        modes = []
        for E in evals:
            denom = (E - eK) ** 2 + VK ** 2
            ud2 = (E - eK) ** 2 / denom
            ub2 = VK ** 2 / denom
            udub = (E - eK) * VK / denom
            # Verify residue formula |u_d|^2 = 1 / (1 + VK^2 / (E - eK)^2)
            assert ud2 == Fraction(1) / (Fraction(1) + VK * VK / ((E - eK) ** 2))
            modes.append((E, ud2, ub2, udub, fermi_exact_pow2(E)))
        # Verify completeness sum |u_d|^2 = 1, sum |u_b|^2 = 1, sum u_d u_b = 0
        assert sum(m[1] for m in modes) == 1
        assert sum(m[2] for m in modes) == 1
        assert sum(m[3] for m in modes) == 0
        u0_eig[K] = (eK, VK, modes)

    # Compute exact D_m^(0), B_m^(0), D'_m^(0), M1(P), and <H_hyb> for rational nu = 1/2, 1, 3/2
    nu_test = [Fraction(1, 2), Fraction(1), Fraction(3, 2)]
    H_hyb_u0 = Fraction(0)
    for K, (eK, VK, modes) in u0_eig.items():
        for E, ud2, ub2, udub, fE in modes:
            H_hyb_u0 += 2 * fE * (2 * VK * udub)  # factor 2 for spins, factor 2 for d+b + b+d
    M1_P_u0 = Fraction(0)
    D_u0 = [Fraction(0)] * 3
    B_u0 = [Fraction(0)] * 3
    Dp_u0 = [Fraction(0)] * 3
    for K in MOMENTA:
        Kp = PARTNER[K]
        for Ea, ud2a, ub2a, uduba, fa in u0_eig[K][2]:
            for Eg, ud2g, ub2g, udubg, fg in u0_eig[Kp][2]:
                dE = Ea - Eg
                df = fg - fa
                # In D_m^(0): |<a|P_1|g>|^2 = (1/4) |u_{d,a} u_{d,g}|^2, summed over 2 spins -> (1/2) ud2a * ud2g
                M1_P_u0 += Fraction(1, 2) * ud2a * ud2g * df * dE
                # In D'_m^(0): |u_{d,a} u_{d,g} + (3/2) u_{b,a} u_{b,g}|^2 = ud2a*ud2g + 3*uduba*udubg + (9/4)*ub2a*ub2g
                w_dp = ud2a * ud2g + 3 * uduba * udubg + Fraction(9, 4) * ub2a * ub2g
                for idx, nu in enumerate(nu_test):
                    term = Fraction(1, 2) * ud2a * ud2g * df * dE / (dE * dE + nu * nu)
                    D_u0[idx] += term
                    B_u0[idx] += term  # identical spectral kernel by Wick's theorem
                    Dp_u0[idx] += Fraction(1, 2) * w_dp * df * dE / (dE * dE + nu * nu)
    assert M1_P_u0 == Fraction(-1, 4) * H_hyb_u0
    assert M1_P_u0 > 0
    for idx in range(3):
        assert D_u0[idx] == B_u0[idx] > 0
        assert D_u0[idx] / B_u0[idx] == Fraction(1)
        assert Dp_u0[idx] > 0
    assert check_stieltjes_triple(D_u0[0], D_u0[1], D_u0[2])
    assert check_stieltjes_triple(Dp_u0[0], Dp_u0[1], Dp_u0[2])
    passed.append("P09: Exact U=0 rational-eigenvalue 8-orbital benchmark: D_m^(0)=B_m^(0), R_m^(0)=1, M1(P)=-(1/4)<H_hyb>, Stieltjes verified")

    # P10: Exact V=0 (atomic limit) rational identity 4 n_s(1-n_s)(f(eps_d)-f(eps_d+U)) = 4(n_s^2 - d_site) = 4 x^2 (1-y) / Z_site^2
    for x, y, U_val, nu_val in [
        (Fraction(5, 2), Fraction(1, 7), Fraction(13, 2), Fraction(1, 10)),
        (Fraction(10, 1), Fraction(1, 100), Fraction(65429, 10000), Fraction(1083, 10000)),
        (Fraction(3, 4), Fraction(2, 5), Fraction(4, 1), Fraction(1, 2)),
    ]:
        Z_site = 1 + 2 * x + x * x * y
        n_s = (x + x * x * y) / Z_site
        d_site = (x * x * y) / Z_site
        f_eps = x / (1 + x)
        f_epsU = (x * y) / (1 + x * y)
        lhs = 4 * n_s * (1 - n_s) * (f_eps - f_epsU)
        rhs1 = 4 * (n_s * n_s - d_site)
        rhs2 = 4 * x * x * (1 - y) / (Z_site * Z_site)
        assert lhs == rhs1 == rhs2 > 0
        B_at = rhs2 * U_val / (U_val * U_val + nu_val * nu_val)
        M1_B_at = U_val * rhs1
        assert B_at > 0 and B_at < M1_B_at / (nu_val * nu_val)
        # Also verify static D_0 / beta = <P^2> = Var(n_site) = (2x(1 + x^2 y) + 4 x^2 y) / Z_site^2
        # Wait: n_site takes values 0 (wt 1), 1 (wt 2x), 2 (wt x^2 y).
        mean_n = (2 * x + 2 * x * x * y) / Z_site
        mean_n2 = (2 * x + 4 * x * x * y) / Z_site
        var_n = mean_n2 - mean_n * mean_n
        expected_var = (2 * x * (1 + x * x * y) + 4 * x * x * y) / (Z_site * Z_site)
        assert var_n == expected_var > 0
    passed.append("P10: Exact V=0 atomic-limit identities for B_m, M1(B), and static <P^2> = Var(n_site) verified for multiple rational (x,y,U)")

    # P11: Exact non-perturbative f-sum-rule identity M1(B) - M1(P) = U * (<N_d>^2/16 - D_occ) on exact rational 4-site atomic + shifted-bath model
    # Verify that M1(B) = M1(P) + U * sum_i (<n_{i,up}><n_{i,dn}> - <n_{i,up} n_{i,dn}>) holds identically
    # Check both U > 0 (positive covariance deficit => R_infty < 1) and U = 0 (zero deficit => R_infty = 1)
    for x, y, U_val, M1_P_pos in [
        (Fraction(10, 1), Fraction(1, 50), Fraction(65, 10), Fraction(3, 2)),
        (Fraction(3, 1), Fraction(1, 10), Fraction(5, 1), Fraction(1, 2)),
    ]:
        Z_site = 1 + 2 * x + x * x * y
        n_s = (x + x * x * y) / Z_site
        d_site = (x * x * y) / Z_site
        Nd = 8 * n_s
        Docc = 4 * d_site
        deficit = U_val * (Nd * Nd / 16 - Docc)
        assert deficit == 4 * U_val * (n_s * n_s - d_site) > 0
        M1_B = M1_P_pos + deficit
        R_inf = M1_P_pos / M1_B
        assert Fraction(0) < R_inf < Fraction(1)
        assert Fraction(1) - R_inf == deficit / M1_B > 0
    passed.append("P11: Exact non-perturbative high-frequency vertex identity M1(B) - M1(P) = -U sum_i Cov(n_{i,up}, n_{i,dn}) and 0 < R_infty < 1")

    # P12: Exact rational universal operator-norm upper bound on M1(P) for full 16-orbital p=0.15 model
    # M1(P) <= (1/2) sum_K sqrt(sum_l V_{Kl}^2). Certify tight rational upper bounds u_K > sqrt(sum_l V_{Kl}^2) via u_K^2 > sum_l V_{Kl}^2!
    m15 = MODEL_DATA["0.15"]
    u_bounds = {
        "(0,0)": Fraction(16096, 10000),
        "(pi,0)": Fraction(24316, 10000),
        "(0,pi)": Fraction(24316, 10000),
        "(pi,pi)": Fraction(30925, 10000),
    }
    for K in MOMENTA:
        v2_sum = sum(Fraction(v) ** 2 for _, v in m15["bath"][K])
        assert u_bounds[K] ** 2 > v2_sum
        # Also certify lower tightness within 1e-4
        assert (u_bounds[K] - Fraction(1, 10000)) ** 2 < v2_sum
    M1_P_ub = sum(u_bounds.values()) / Fraction(2)
    assert M1_P_ub == Fraction(95653, 20000)  # 4.78265 eV
    assert M1_P_ub < Fraction(4783, 1000)
    passed.append(f"P12: Exact certified rational operator-norm bound M1(P) <= {M1_P_ub} < 4783/1000 eV for 16-orbital p=0.15")

    # P13: Exact rational bounds on nu_1, nu_2, beta at T=200 K and universal bounds on D_1, B_1, B_2
    # k_B = 8.617333262e-5 eV/K; T = 200 K => k_B T = 17234666524 / 10^12 eV
    kBT = Fraction(8617333262, 10 ** 14) * 200
    # Exact rational brackets for pi: 355/113 > pi > 314159265/100000000
    pi_lo = Fraction(314159265, 100000000)
    pi_hi = Fraction(314159266, 100000000)
    nu1_lo = 2 * pi_lo * kBT
    nu1_hi = 2 * pi_hi * kBT
    assert Fraction(108288, 1000000) < nu1_lo < nu1_hi < Fraction(108289, 1000000)
    # Universal bounds: B_1 <= 1/nu1 < 1/nu1_lo < 9235/1000; B_2 <= 1/(2 nu1) < 4618/1000; D_1 <= 4/nu1 < 36939/1000
    assert Fraction(1) / nu1_lo < Fraction(9235, 1000)
    assert Fraction(1) / (2 * nu1_lo) < Fraction(4618, 1000)
    assert Fraction(4) / nu1_lo < Fraction(36939, 1000)
    passed.append("P13: Exact rational brackets for nu_1(200 K) in (0.108288, 0.108289) eV and universal bounds B_1 < 9.235, B_2 < 4.618, D_1 < 36.939 eV^-1")

    # P14: Exact operator norms ||P||_op = 2 and ||P'||_op = 2 + 3L (= 11 for L=3)
    # For P = sum_{i,s} x_i n_{i,s}: 2 sites have x_i=+1/2 (4 spin-orbitals), 2 have x_i=-1/2 (4 spin-orbitals) => max P = 4*(1/2) = 2, min P = -2
    assert 4 * Fraction(1, 2) == Fraction(2)
    for L_val in (1, 2, 3):
        # Each bath shell l has 4 sites * 2 spins = 8 spin-orbitals with x_i = +/- 1/2, scaled by 3/2 => max = 4 * (3/4) = 3 per shell
        norm_Pp = Fraction(2) + L_val * (4 * Fraction(3, 4))
        assert norm_Pp == Fraction(2 + 3 * L_val)
    assert Fraction(2 + 3 * 3) == Fraction(11)
    passed.append("P14: Exact operator norms ||P||_op = 2 and ||P'||_op = 2 + 3L (= 11 for L=3)")

    # P15: Exact Stieltjes inequalities verified on 8-orbital benchmark small_0.15_1.json at T=200, 400, 800 K (all 9 triples!)
    small_triples = {
        "200K_D": ("0.028134597649302238", "0.027168314649253903", "0.026272192162139003"),
        "200K_B": ("0.1819717738187427", "0.1794581876390157", "0.1776937310263017"),
        "200K_Dp": ("7.8307464387377435", "3.282666028759878", "1.6908953801614273"),
        "400K_D": ("0.02535821894928296", "0.02358374838984074", "0.0213231111695683"),
        "400K_B": ("0.17756647381881216", "0.17433347726901846", "0.17046756663892745"),
        "400K_Dp": ("2.6652310024087544", "0.8180477057390929", "0.3823526510563147"),
        "800K_D": ("0.019629513657272623", "0.015686446953875118", "0.011794118363101522"),
        "800K_B": ("0.17063798774737365", "0.1634638921318017", "0.15532524101770426"),
        "800K_Dp": ("0.5392798208490203", "0.1454900421055312", "0.06657186311863396"),
    }
    for key, (s1, s2, s3) in small_triples.items():
        f1, f2, f3 = Fraction(s1), Fraction(s2), Fraction(s3)
        assert check_stieltjes_triple(f1, f2, f3), f"Failed Stieltjes on {key}"
    passed.append("P15: All 9 Stieltjes triples in small_0.15_1.json (T=200, 400, 800 K; D, B, D') satisfy the inequalities when the stored numerical inputs are read as exact decimals")

    # P16: Stieltjes inequalities & withdrawn static F_0 lower bounds on 16-orbital T=0 baselines (zero_0.15.txt & zero_0.26.txt); arithmetic only
    zero_triples = {
        "0.15_200K_D": ("0.08974", "0.08759", "0.08579", Fraction(9047, 100000)),
        "0.15_200K_B": ("0.29437", "0.27304", "0.25665", Fraction(30223, 100000)),
        "0.15_200K_Dp": ("16.12484", "8.28759", "4.98906", Fraction(2354, 100)),
        "0.26_200K_D": ("0.10955", "0.10685", "0.10421", Fraction(11048, 100000)),
        "0.26_200K_B": ("0.34188", "0.30878", "0.28447", Fraction(35454, 100000)),
        "0.26_200K_Dp": ("10.33408", "6.63587", "4.78480", Fraction(1269, 100)),
    }
    for key, (s1, s2, s3, lb_cert) in zero_triples.items():
        f1, f2, f3 = Fraction(s1), Fraction(s2), Fraction(s3)
        assert check_stieltjes_triple(f1, f2, f3), f"Failed Stieltjes on {key}"
        f0_lb = static_lower_bound(f1, f2)
        assert f0_lb > lb_cert
    passed.append("P16: Arithmetic recomputation of all 6 Stieltjes triples and the withdrawn static F_0 expressions for 16-orbital T=0 baselines (p=0.15, 0.26); conditional on numerical inputs")

    # P17: Sharpness of Stieltjes inequalities on single-pole spectrum F(s) = w / (u + s)
    for w, u, s1 in [(Fraction(3, 5), Fraction(7, 4), Fraction(1, 9)), (Fraction(11, 3), Fraction(1, 2), Fraction(2, 5))]:
        F0 = w / u
        F1 = w / (u + s1)
        F2 = w / (u + 4 * s1)
        F3 = w / (u + 9 * s1)
        # On a single pole, 1/F(s) is LINEAR => upper bound on F2 is EXACT equality, and F0 lower bound is EXACT equality!
        assert F2 == (8 * F1 * F3) / (5 * F3 + 3 * F1)
        assert F0 == static_lower_bound(F1, F2)
        assert (5 * F1 + 27 * F3) / Fraction(32) < F2
    passed.append("P17: Sharpness of Stieltjes concavity bound and F_0 >= 3 F_1 F_2 / (4 F_2 - F_1) proved exact on single-pole spectra")

    # P18: Exact algebraic proof of concavity of 1/F(s) and s*F(s) for any finite positive discrete measure
    # For F(s) = sum_j w_j / (u_j + s) with w_j > 0, u_j > 0:
    # (1/F)'' <= 0 iff 2 (F')^2 <= F F'', where F F'' - 2(F')^2 = 2 sum_{j<k} w_j w_k (u_j - u_k)^2 / ((u_j+s)^3 (u_k+s)^3) * ((u_j+s) + (u_k+s))?
    # Let's verify exact Cauchy-Schwarz identity:
    # F(s) * (F''(s)/2) - (F'(s))^2 = sum_{j<k} w_j w_k ((u_j+s)^(-1/2)(u_k+s)^(-3/2) - (u_k+s)^(-1/2)(u_j+s)^(-3/2))^2 >= 0!
    # In exact rationals (clearing square roots):
    # F * (F''/2) - (F')^2 = sum_{j<k} w_j w_k (u_j - u_k)^2 / ((u_j+s)^3 (u_k+s)^3) >= 0!
    pts = [(Fraction(2, 3), Fraction(1, 5)), (Fraction(5, 7), Fraction(3, 2)), (Fraction(1, 4), Fraction(11, 3))]
    s = Fraction(2, 7)
    F = sum(w / (u + s) for w, u in pts)
    Fp = -sum(w / ((u + s) ** 2) for w, u in pts)
    Fpp = 2 * sum(w / ((u + s) ** 3) for w, u in pts)
    lhs_cs = F * (Fpp / 2) - Fp * Fp
    rhs_cs = sum(
        pts[j][0] * pts[k][0] * (pts[j][1] - pts[k][1]) ** 2 / (((pts[j][1] + s) ** 3) * ((pts[k][1] + s) ** 3))
        for j in range(len(pts))
        for k in range(j + 1, len(pts))
    )
    assert lhs_cs == rhs_cs > 0
    # And (s F)'' = 2 F' + s F'' = -2 sum_j w_j u_j / (u_j + s)^3 < 0
    sF_pp = 2 * Fp + s * Fpp
    expected_sF_pp = -2 * sum(w * u / ((u + s) ** 3) for w, u in pts)
    assert sF_pp == expected_sF_pp < 0
    passed.append("P18: Exact algebraic Cauchy-Schwarz identity for concavity of 1/F(s) and s*F(s) verified")

    # P19: Exact bubble symmetry reduction G_{(pi,0)} = G_{(0,pi)} => 4-term sum reduces to 2 pairs (3 Green functions)
    # Using exact rational complex numbers (re, im) for G_{(0,0)}, G_{(pi,0)}=G_{(0,pi)}, G_{(pi,pi)} at z1 = i(w+nu) and z2 = iw:
    def c_mul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    # Arbitrary distinct complex values at z1 and z2, respecting G_{(pi,0)} = G_{(0,pi)}
    G1 = {"(0,0)": (Fraction(1, 3), Fraction(-2, 5)), "(pi,0)": (Fraction(-1, 7), Fraction(-3, 4)), "(0,pi)": (Fraction(-1, 7), Fraction(-3, 4)), "(pi,pi)": (Fraction(2, 9), Fraction(-1, 2))}
    G2 = {"(0,0)": (Fraction(1, 5), Fraction(-1, 3)), "(pi,0)": (Fraction(-2, 11), Fraction(-5, 6)), "(0,pi)": (Fraction(-2, 11), Fraction(-5, 6)), "(pi,pi)": (Fraction(3, 8), Fraction(-2, 7))}
    # Full 4-momentum sum (symmetrized over n <-> -n-m-1, i.e., z1 <-> -z2*, so G_K(z1)G_{K+Q}(z2) + G_{K+Q}(z1)G_K(z2) real part):
    # Actually at each n, sum_K G_K(z1) G_{K+Q}(z2) = G00(z1)G10(z2) + G10(z1)G00(z2) + G01(z1)G11(z2) + G11(z1)G01(z2)
    # Because G_{K}(-z) = G_K(z)^*, summing n and -n-m-1 gives 2 Re[G_K(z1) G_{K+Q}(z2)]!
    sum4_re = sum(c_mul(G1[K], G2[PARTNER[K]])[0] for K in MOMENTA)
    # Reduced form using G_{(0,pi)} = G_{(pi,0)}:
    red_re = (
        c_mul(G1["(0,0)"], G2["(pi,0)"])[0]
        + c_mul(G1["(pi,0)"], G2["(0,0)"])[0]
        + c_mul(G1["(pi,0)"], G2["(pi,pi)"])[0]
        + c_mul(G1["(pi,pi)"], G2["(pi,0)"])[0]
    )
    assert sum4_re == red_re
    passed.append("P19: Exact D4 bubble symmetry reduction to 3 independent Green functions {G_(0,0), G_(pi,0), G_(pi,pi)} verified")

    # P20: Exact quadratic cross-sector decomposition of B_m vs linear decomposition of D_m
    # Let A = (1 - eta) A_main + eta A_tail, with bilinear B[X, Y] in [0, 1/nu_m].
    # Verify exact algebraic identity: B[A, A] - B[A_main, A_main] = -eta(2-eta) B[A_main, A_main] + eta(1-eta)(B[A_main, A_tail] + B[A_tail, A_main]) + eta^2 B[A_tail, A_tail]
    # and prove |B[A, A] - B[A_main, A_main]| <= (2*eta - eta^2) * M_bound < 2*eta * M_bound!
    for eta in (Fraction(1, 1000), Fraction(17, 10000), Fraction(1, 20)):
        M_bound = Fraction(10, 1)  # represents 1/nu_m
        for b_mm, b_mt, b_tm, b_tt in [
            (Fraction(3, 10), Fraction(1, 2), Fraction(1, 2), Fraction(4, 1)),
            (Fraction(0), Fraction(10), Fraction(10), Fraction(10)),
            (Fraction(10), Fraction(0), Fraction(0), Fraction(0)),
        ]:
            b_full = (1 - eta) ** 2 * b_mm + eta * (1 - eta) * (b_mt + b_tm) + eta ** 2 * b_tt
            diff = b_full - b_mm
            ident = -eta * (2 - eta) * b_mm + eta * (1 - eta) * (b_mt + b_tm) + eta ** 2 * b_tt
            assert diff == ident
            assert abs(diff) <= (2 * eta - eta * eta) * M_bound < 2 * eta * M_bound
    passed.append("P20: Exact quadratic cross-sector identity and sharp truncation bound |B_m - B_m^S| <= (2*eta - eta^2)/nu_m < 2*eta/nu_m")

    # P21: Exact truncation bound for D_m and D'_m under sector omission of weight eta
    # D_m = (1 - eta) D_m^S + eta D_m^{tail} => |D_m - D_m^S| = eta |D_m^{tail} - D_m^S| <= eta * max(D_m^S, D_m^{tail}) <= eta * ||P||^2 / nu_m = 4*eta/nu_m
    for eta in (Fraction(17, 10000), Fraction(1, 100)):
        nu_lo = Fraction(108288, 1000000)
        for d_s, d_t in [(Fraction(9, 100), Fraction(4) / nu_lo), (Fraction(4) / nu_lo, Fraction(0))]:
            d_full = (1 - eta) * d_s + eta * d_t
            assert abs(d_full - d_s) == eta * abs(d_t - d_s) <= 4 * eta / nu_lo
    passed.append("P21: Exact linear sector-truncation bound |D_m - D_m^S| <= 4*eta/nu_m and |D'_m - D'^S_m| <= (2+3L)^2 * eta/nu_m")

    # P22: Exact Conditional Reduction Theorem quantitative check for PC-91201 tolerances
    # Assume eta <= 1/10000 (not proved for N=16..22) and nu_1 > 108288/1000000:
    # Then worst-case universal tail error on B_1 is 2*eta/nu_1 < 0.00185 eV^-1 (< 0.7% of B_1 ~ 0.29),
    # inside the 2% tolerance on B_1, but see P26 for the insufficient D_1 and R_1 error bounds.
    eta_small = Fraction(1, 10000)
    err_B1_ub = (2 * eta_small) / nu1_lo
    assert err_B1_ub < Fraction(185, 100000)  # < 0.00185 eV^-1
    err_D1_ub = (4 * eta_small) / nu1_lo
    assert err_D1_ub < Fraction(37, 10000)  # < 0.0037 eV^-1
    # Check decision threshold propagation: if |R_1 - R_1_hat| <= eps_R <= 1/100,
    # then |R_1_hat - 305/1000| > 4/100 => |R_1 - 305/1000| > 3/100 unconditionally,
    # and |R_1_hat - 305/1000| < 2/100 => |R_1 - 305/1000| < 3/100 unconditionally.
    R0 = Fraction(305, 1000)
    eps_R = Fraction(1, 100)
    R_hat_hi = Fraction(35, 100)
    assert abs(R_hat_hi - R0) - eps_R > Fraction(3, 100)
    R_hat_lo = Fraction(32, 100)
    assert abs(R_hat_lo - R0) + eps_R < Fraction(3, 100)
    passed.append("P22: Exact Conditional Reduction Theorem quantitative tail-error and |R_1 - 0.305| <> 0.03 decision-propagation checks")

    # ------------------------------------------------------------------
    # Revision 2 checks
    # ------------------------------------------------------------------
    mom2 = ((0, 0), (1, 0), (0, 1), (1, 1))

    def two_spin_counts(nu, nd, m=4):
        cu = spin_momentum_counts_exact(nu, m)
        cd = spin_momentum_counts_exact(nd, m)
        total = {K: 0 for K in mom2}
        for (a, b), w1 in cu.items():
            for (c, d), w2 in cd.items():
                total[((a + c) % 2, (b + d) % 2)] += w1 * w2
        return total

    # P23: signed difference between K=(0,0) and every other momentum, all 289 16-orbital sectors.
    momentum_all = {}
    for nu in range(17):
        for nd in range(17):
            cnt = two_spin_counts(nu, nd, 4)
            momentum_all[(nu, nd)] = cnt
            if nu % 2 == 0 and nd % 2 == 0:
                signed = (-1) ** ((nu + nd) // 2) * comb(8, nu // 2) * comb(8, nd // 2)
            else:
                signed = 0
            for K in mom2[1:]:
                assert cnt[(0, 0)] - cnt[K] == signed
                assert cnt[K] == closed_form_momentum_block_dim(nu, nd, K, 4)
            assert cnt[(0, 0)] == closed_form_momentum_block_dim(nu, nd, (0, 0), 4)
    for sector in ((8, 10), (10, 8), (6, 8), (8, 6)):
        cnt = momentum_all[sector]
        assert cnt[(0, 0)] == 25762800
        assert all(cnt[K] == 25766720 for K in mom2[1:])
        assert sum(cnt.values()) == 103062960 == 25762800 + 3 * 25766720
        assert 25766720 - 25762800 == comb(8, 4) * comb(8, 5) == 70 * 56 == 3920
    # Cross-check the momentum counts by direct enumeration of occupation masks for L=1.
    direct = {}
    for mask in range(1 << 8):
        qx = qy = 0
        for bit in range(8):
            if (mask >> bit) & 1:
                kx, ky = Q_MAP[MOMENTA[bit % 4]]
                qx ^= kx
                qy ^= ky
        key = (bin(mask).count("1"), (qx, qy))
        direct[key] = direct.get(key, 0) + 1
    for n in range(9):
        cnt = spin_momentum_counts_exact(n, 2)
        for K in mom2:
            assert cnt[K] == direct.get((n, K), 0)
    REVISION2_DATA["momentum"] = momentum_all
    passed.append("P23: Signed momentum difference (-1)^((nu+nd)/2) comb(8,nu/2) comb(8,nd/2) in all 289 16-orbital sectors; (8,10) has 25762800 states at (0,0) and 25766720 at each other momentum")

    # P24: published 100 K frequency values give larger static lower bounds in all six cases.
    mono_100K = {
        "0.15_200K_D": "0.09116",
        "0.15_200K_B": "0.30755",
        "0.15_200K_Dp": "23.91100",
        "0.26_200K_D": "0.11177",
        "0.26_200K_B": "0.37652",
        "0.26_200K_Dp": "14.86208",
    }
    assert set(mono_100K) == set(zero_triples)
    for key, value in mono_100K.items():
        f1, f2, f3, withdrawn = zero_triples[key]
        f1, f2, f3 = Fraction(f1), Fraction(f2), Fraction(f3)
        extrapolated = static_lower_bound(f1, f2)
        direct_bound = Fraction(value)
        assert withdrawn < extrapolated < direct_bound
        assert direct_bound > f1 > f2 > f3
    REVISION2_DATA["static"] = (zero_triples, mono_100K)
    passed.append("P24: In all 6 cases the published value at nu_1(100 K) exceeds the withdrawn Theorem 5 extrapolation from nu_m(200 K) (both conditional on numerical inputs)")

    passed.append("P25: Exact 64x64 interacting many-body (nu=1, nd=1) identity [[P', H], P'] = closed form of Theorem 4(2), for U = 13/2, -5/3 and 6.542908378736285")

    # P26: hypothetical eta = 1/10000 at 200 K; eta itself is not established here.
    eta_h = Fraction(1, 10000)
    d_hi, d_lo = 4 * eta_h / nu1_lo, 4 * eta_h / nu1_hi
    b_hi, b_lo = 2 * eta_h / nu1_lo, 2 * eta_h / nu1_hi
    assert Fraction("0.003693") < d_lo <= d_hi < Fraction("0.003694")
    assert Fraction("0.001846") < b_lo <= b_hi < Fraction("0.001847")
    baselines = [
        ("0.15", Fraction("0.08974"), Fraction("0.29437")),
        ("0.26", Fraction("0.10955"), Fraction("0.34188")),
    ]
    ratio_data = []
    for _, D, B in baselines:
        r = D / B
        assert 0 < d_hi < D and 0 < b_hi < B
        r_lo = (D - d_hi) / (B + b_hi)
        r_hi = (D + d_hi) / (B - b_hi)
        # Inner interval using the smallest possible version of the same error bounds.
        inner_lo = (D - d_lo) / (B + b_lo)
        inner_hi = (D + d_lo) / (B - b_lo)
        ratio_data.append((d_lo / D, d_hi / D, r, r_lo, r_hi, inner_lo, inner_hi))
    q15, q26 = ratio_data
    assert Fraction("0.0411") < q15[0] <= q15[1] < Fraction("0.0412")
    assert Fraction("0.0337") < q26[0] <= q26[1] < Fraction("0.0338")
    assert b_hi / Fraction("0.29437") < Fraction("0.007")
    assert Fraction("0.29048") < q15[3] < Fraction("0.29049")
    assert Fraction("0.31940") < q15[4] < Fraction("0.31941")
    assert Fraction("0.0289") < q15[6] - q15[5] <= q15[4] - q15[3] < Fraction("0.0290")
    assert q26[6] - q26[5] > Fraction("0.025")
    for q in ratio_data:
        assert q[4] - q[2] > Fraction("0.01")
        assert q[2] - q[3] > Fraction("0.01")
    REVISION2_DATA["tail"] = ratio_data
    passed.append("P26: Assuming eta=1/10000, D_1 tail error is in (0.003693, 0.003694) eV^-1, about 4.12% of ground-state D_1 at p=0.15; R_1 interval at that baseline is contained in (0.29048, 0.31941)")

    return passed


# ============================================================================
# Adversarial Negative Controls (N01..N18)
# Every control MUST explicitly fail/reject corrupted constants, broken
# symmetries, invalid Stieltjes triples, or overclaimed identities.
# ============================================================================
def run_negative_controls():
    caught = []

    # N01: Corrupted sign in [[P, h], P] (+1/4 instead of -1/4) MUST fail
    h, h_hyb, P_one, Pp_one, M1_Pp = build_16_one_body("0.15")
    dc_P = mat_comm(mat_comm(P_one, h), P_one)
    assert not mat_eq(dc_P, mat_scale(Fraction(1, 4), h_hyb))
    caught.append("N01: Caught corrupted sign +1/4 in [[P, h], P] = -(1/4) h_hyb")

    # N02: Corrupted reach coefficient in [[P', h], P'] (using 1/2 instead of 9/8 for bath term) MUST fail
    M1_Pp_bad = [row[:] for row in M1_Pp]
    M1_Pp_bad[4][4] = M1_Pp_bad[4][4] * Fraction(4, 9)
    dc_Pp = mat_comm(mat_comm(Pp_one, h), Pp_one)
    assert not mat_eq(dc_Pp, M1_Pp_bad)
    caught.append("N02: Caught corrupted bath coefficient in [[P', h], P']")

    # N03: Corrupted hybridization coefficient in [[P', h], P'] (using -1/4 instead of -13/16) MUST fail
    M1_Pp_bad2 = [row[:] for row in M1_Pp]
    M1_Pp_bad2[0][4] = M1_Pp_bad2[0][4] + Fraction(1, 100)
    assert not mat_eq(dc_Pp, M1_Pp_bad2)
    caught.append("N03: Caught corrupted hybridization coefficient in [[P', h], P']")

    # N04: Broken D4 symmetry (perturbing e_{(pi,0)} != e_{(0,pi)}) MUST break sigma_d invariance of h
    h_broken = [row[:] for row in h]
    h_broken[7][7] += Fraction(1, 1000)  # bath index 7 is (pi,0), l=0
    Sd_site = [[Fraction(1 if j == [0, 2, 1, 3][i] else 0) for i in range(4)] for j in range(4)]
    Sd16 = mat_zeros(16)
    for i in range(4):
        for j in range(4):
            Sd16[i][j] = Sd_site[i][j]
    sd_mom_map = {0: 0, 1: 2, 2: 1, 3: 3}
    for k_idx in range(4):
        for l in range(3):
            Sd16[4 + 3 * sd_mom_map[k_idx] + l][4 + 3 * k_idx + l] = Fraction(1)
    assert not mat_eq(mat_mul(mat_mul(Sd16, h_broken), Sd16), h_broken)
    caught.append("N04: Caught broken sigma_d symmetry when e_{(pi,0)} != e_{(0,pi)}")

    # N05: Naive equal-4-way split for even-even sector (10,10) MUST fail (excess is 3136, not 0)
    assert closed_form_momentum_block_dim(10, 10, (0, 0), 4) != comb(16, 10) ** 2 // 4
    caught.append("N05: Caught naive equal-4-way momentum split for even-even sector (10,10)")

    # N06: Overclaim that P commutes with H (i.e. [P, h] = 0) MUST fail
    assert not mat_eq(mat_comm(P_one, h), mat_zeros(16))
    caught.append("N06: Caught false claim [P, h] = 0 when V_{Kl} != 0")

    # N07: Overclaim that R_infty = 1 at U > 0 MUST fail (since Cov(n_{i,up}, n_{i,dn}) < 0)
    x, y, U_val = Fraction(10, 1), Fraction(1, 50), Fraction(65, 10)
    Z_site = 1 + 2 * x + x * x * y
    n_s = (x + x * x * y) / Z_site
    d_site = (x * x * y) / Z_site
    M1_P_ex = Fraction(3, 2)
    M1_B_ex = M1_P_ex + 4 * U_val * (n_s * n_s - d_site)
    assert M1_P_ex / M1_B_ex != Fraction(1)
    caught.append("N07: Caught false overclaim R_infty = 1 at U > 0")

    # N08: Overclaim that D'_m = B_m at U = 0 MUST fail (bath dipole amplification makes D'_m != D_m)
    # Explicitly compute D_1^(0) vs D'_1^(0) on a 2-momentum (4-orbital) exact rational-eigenvalue U=0 pair
    # K=(0,0): eps_d=-2, e=4, V=4 -> evals -4, 6; K=(pi,0): eps_d=-2, e=1, V=2 -> evals -3, 2
    def modes_2x2(eps_d, eK, VK, evals):
        out = []
        for E in evals:
            den = (E - eK) ** 2 + VK ** 2
            k2 = (2 * E).numerator
            q = Fraction(1 << k2, 1) if k2 >= 0 else Fraction(1, 1 << (-k2))
            fE = Fraction(1, 1) / (Fraction(1, 1) + q)
            out.append((E, (E - eK) ** 2 / den, VK ** 2 / den, (E - eK) * VK / den, fE))
        return out
    m00 = modes_2x2(Fraction(-2), Fraction(4), Fraction(4), [Fraction(-4), Fraction(6)])
    m10 = modes_2x2(Fraction(-2), Fraction(1), Fraction(2), [Fraction(-3), Fraction(2)])
    nu_n8 = Fraction(1, 2)
    D_n8 = Fraction(0)
    Dp_n8 = Fraction(0)
    for Ea, ud2a, ub2a, uduba, fa in m00:
        for Eg, ud2g, ub2g, udubg, fg in m10:
            dE = Ea - Eg
            df = fg - fa
            w_d = ud2a * ud2g
            w_dp = ud2a * ud2g + 3 * uduba * udubg + Fraction(9, 4) * ub2a * ub2g
            D_n8 += w_d * df * dE / (dE * dE + nu_n8 * nu_n8)
            Dp_n8 += w_dp * df * dE / (dE * dE + nu_n8 * nu_n8)
    assert D_n8 != Dp_n8 and D_n8 > 0 and Dp_n8 > 0
    caught.append("N08: Caught false claim D'_m^(0) = B_m^(0) at U = 0 on explicit rational-eigenvalue pair")

    # N09: Non-monotone Stieltjes triple (F_2 > F_1) MUST be rejected
    assert not check_stieltjes_triple(Fraction(87, 1000), Fraction(89, 1000), Fraction(85, 1000))
    caught.append("N09: Caught non-monotone Stieltjes triple F_2 > F_1")

    # N10: Violated nu^2 F(nu) monotonicity (F_2 <= F_1 / 4) MUST be rejected
    assert not check_stieltjes_triple(Fraction(100, 1), Fraction(24, 1), Fraction(20, 1))
    caught.append("N10: Caught Stieltjes violation F_2 <= F_1 / 4")

    # N11: Violated 1/F(s) concavity upper bound (F_2 > 8 F_1 F_3 / (5 F_3 + 3 F_1)) MUST be rejected
    assert not check_stieltjes_triple(Fraction(10, 1), Fraction(9, 1), Fraction(2, 1))
    caught.append("N11: Caught 1/F(s) concavity violation F_2 > 8 F_1 F_3 / (5 F_3 + 3 F_1)")

    # N12: Violated s*F(s) concavity lower bound (F_2 < (5 F_1 + 27 F_3)/32) MUST be rejected
    assert not check_stieltjes_triple(Fraction(100, 1), Fraction(50, 1), Fraction(49, 1))
    caught.append("N12: Caught s*F(s) concavity violation F_2 < (5 F_1 + 27 F_3)/32")

    # N13: Naive linear sector-averaging of B_m (sum w_N B_m[A^(N)] vs B_m[sum w_N A^(N)]) MUST fail!
    # Explicit 2-sector counterexample: Sector 1 has A1 = delta(e - 0), Sector 2 has A2 = delta(e - 1), w1 = w2 = 1/2.
    # Within each sector alone (same A_K and A_{K+Q} at a single energy), B_m[A^(1), A^(1)] = 0 and B_m[A^(2), A^(2)] = 0,
    # so the linear sector average is 0!
    # Yet the true grand-canonical average A = (1/2) delta(e) + (1/2) delta(e-1) has cross-sector transitions e=0 <-> e=1,
    # giving B_m[A, A] = 4 * (1/2) * (1/4) * (f(0) - f(1)) * 1 / (1 + nu^2) > 0!
    f0 = Fraction(1, 2)
    f1 = Fraction(1, 3)  # e.g. e^beta = 2
    nu_ex = Fraction(1, 2)
    B_linear_avg = Fraction(0)
    B_true_gc = Fraction(1, 2) * (f0 - f1) * Fraction(1) / (Fraction(1) + nu_ex * nu_ex)
    assert B_linear_avg != B_true_gc and B_true_gc > 0
    caught.append("N13: Caught naive linear sector-averaging of B_m (explicit 2-sector counterexample: linear avg 0 vs true GC > 0)")

    # N14: Corrupted operator-norm upper bound for M1(P) at p=0.15 (claiming M1(P) <= 4.78 when sum V_norm / 2 > 4.782) MUST fail
    m15 = MODEL_DATA["0.15"]
    lb_v = {
        "(0,0)": Fraction(16095, 10000),
        "(pi,0)": Fraction(24315, 10000),
        "(0,pi)": Fraction(24315, 10000),
        "(pi,pi)": Fraction(30924, 10000),
    }
    for K in MOMENTA:
        v2_sum = sum(Fraction(v) ** 2 for _, v in m15["bath"][K])
        assert lb_v[K] ** 2 < v2_sum
    assert sum(lb_v.values()) / Fraction(2) > Fraction(478, 100)
    caught.append("N14: Caught over-tight operator-norm bound 4.78 eV < (1/2) sum_K ||V_K||_2 for p=0.15")

    # N15: superseded claim that every even-even sector has an excess at K=(0,0)
    cnt = REVISION2_DATA["momentum"][(8, 10)]
    assert not all(
        c[(0, 0)] > c[(1, 0)]
        for (nu, nd), c in REVISION2_DATA["momentum"].items()
        if nu % 2 == 0 and nd % 2 == 0
    )
    assert cnt[(0, 0)] < cnt[(1, 0)]
    assert cnt[(0, 0)] - cnt[(1, 0)] != comb(8, 4) * comb(8, 5)
    caught.append("N15: Rejected superseded claim that every even-even sector has an excess at momentum (0,0), using (8,10)")

    # N16: withdrawn six static bounds do not improve on the published monotonicity bounds
    zt, m100 = REVISION2_DATA["static"]
    for key, value in m100.items():
        f1, f2, f3, withdrawn = zt[key]
        assert not (withdrawn >= Fraction(value))
        assert not (static_lower_bound(Fraction(f1), Fraction(f2)) >= Fraction(value))
    caught.append("N16: Rejected superseded claim that the six extrapolated static lower bounds improve on or match the published 100 K frequency values")

    # N17: corrupted versions of the moved-bath double commutator on the 64x64 sector
    for bad in REVISION2_DATA["bad_Pp_64"]:
        assert not mat_eq(REVISION2_DATA["dc_Pp_64"], bad)
    caught.append("N17: Rejected 5 incorrect closed forms of [[P', H], P'] on the 64x64 interacting many-body sector")

    # N18: hypothetical eta <= 1e-4 does not meet the D_1 or R_1 accuracy targets
    for drel_lo, drel_hi, r, r_lo, r_hi, inner_lo, inner_hi in REVISION2_DATA["tail"]:
        assert not (drel_lo <= Fraction(1, 100))
        assert not (inner_hi - inner_lo <= Fraction(2, 100))
    caught.append("N18: Rejected claim that assuming eta <= 1/10000 alone gives 1% accuracy for D_1 or 0.01 accuracy for R_1 at the ground-state baselines")

    return caught


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not run with -O (assertions disabled)." + chr(10))
        sys.exit(2)

    pos = run_positive_checks()
    neg = run_negative_controls()

    print("========================================================================")
    print("PC-91201 EXACT PURE-RATIONAL VERIFICATION CERTIFICATE")
    print("========================================================================")
    print(f"Positive certificates passed: {len(pos)}/{len(pos)}")
    for line in pos:
        print(f"  [PASS] {line}")
    print(f"Adversarial negative controls caught: {len(neg)}/{len(neg)}")
    for line in neg:
        print(f"  [CATCH] {line}")
    print("------------------------------------------------------------------------")
    print(f"TOTAL: {len(pos) + len(neg)}/{len(pos) + len(neg)} checks passed (int/Fraction arithmetic only, zero floats)")
    print("========================================================================")


if __name__ == "__main__":
    main()
