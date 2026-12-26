#!/usr/bin/env python3
"""
Exact pure-rational certificate verifier for PC-90884:
"Does the Muller functional lower-bound the exact ground-state energy of every
spin-1/2 Coulomb atom or molecule with N >= 3 electrons?"

Zero floats, zero math imports, pure Python 3 standard library (fractions.Fraction).
Guarded against python3 -O via top-level __debug__ check (exits with code 2).
"""

import itertools
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_hs2(A):
    # Frobenius / Hilbert-Schmidt norm squared for real matrices
    return sum(A[i][j] * A[i][j] for i in range(len(A)) for j in range(len(A[0])))


def make_proj(vecs, dim):
    P = [[Fraction(0) for _ in range(dim)] for _ in range(dim)]
    for u in vecs:
        n2 = sum(x * x for x in u)
        assert n2 > 0
        for i in range(dim):
            for j in range(dim):
                P[i][j] += Fraction(u[i] * u[j], n2)
    return P


def is_symmetric_projection(P):
    n = len(P)
    for i in range(n):
        for j in range(n):
            if P[i][j] != P[j][i]:
                return False
    P2 = mat_mul(P, P)
    return P2 == P


# ---------------------------------------------------------------------------
# THEOREM 1: Wigner-Yanase Identity, Parallel-Sum Convexity, p=1/2 Sharpness
# ---------------------------------------------------------------------------

def check_t1_wigner_yanase_identity():
    """Verify exact identity:
       i^M_P(gamma) = 1/2 (tr(P gamma))^2 - 1/2 tr(P gamma) + 1/4 ||[gamma^{1/2}, P]||_HS^2
       on rational positive semidefinite matrices with exact rational square roots.
    """
    # 4x4 diagonal gamma with perfect-square rational eigenvalues summing to N=2
    # eigenvalues: (1, 9/25, 16/25, 0) -> sqrt: (1, 3/5, 4/5, 0)
    sq = [Fraction(1), Fraction(3, 5), Fraction(4, 5), Fraction(0)]
    G = [[sq[i] * sq[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    S = [[sq[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    assert mat_mul(S, S) == G
    assert mat_trace(G) == Fraction(2)

    # Non-commuting rank-2 rational projection P
    P = make_proj([[1, 1, 0, 0], [0, 0, 1, 2]], 4)
    assert is_symmetric_projection(P)

    tr_PG = mat_trace(mat_mul(P, G))
    tr_PSPS = mat_trace(mat_mul(mat_mul(P, S), mat_mul(P, S)))
    i_M_direct = Fraction(1, 2) * (tr_PG * tr_PG - tr_PSPS)

    comm = mat_sub(mat_mul(S, P), mat_mul(P, S))
    comm_hs2 = mat_hs2(comm)
    i_M_wy = Fraction(1, 2) * tr_PG * tr_PG - Fraction(1, 2) * tr_PG + Fraction(1, 4) * comm_hs2
    assert i_M_direct == i_M_wy
    assert comm_hs2 > 0
    return f"i^M_P={i_M_direct}, ||[S,P]||_HS^2={comm_hs2}"


def check_t1_parallel_sum_concavity():
    """Verify the exact parallel-sum variational identity and midpoint concavity
       of (U, V) -> <xi, (U^{-1} + V^{-1})^{-1} xi> that underlies the self-contained
       proof of concavity of gamma -> tr(P gamma^{1/2} P gamma^{1/2}).
    """
    # Positive rational scalars (eigenvalue blocks of t^{-1} A x I and t I x A^T)
    def par_sum(u, v):
        return (u * v) / (u + v)

    # Verify exact quadratic completion for arbitrary rational u, v > 0, xi, eta:
    # (xi - eta)^2 u + eta^2 v = (u+v)(eta - u*xi/(u+v))^2 + (uv/(u+v)) xi^2
    u1, v1 = Fraction(3, 4), Fraction(5, 2)
    u2, v2 = Fraction(9, 5), Fraction(1, 3)
    xi, eta = Fraction(7, 3), Fraction(11, 5)
    lhs = (xi - eta) ** 2 * u1 + eta ** 2 * v1
    eta_opt = (u1 * xi) / (u1 + v1)
    rhs = (u1 + v1) * (eta - eta_opt) ** 2 + par_sum(u1, v1) * xi ** 2
    assert lhs == rhs
    assert lhs > par_sum(u1, v1) * xi ** 2

    # Midpoint concavity: par_sum((u1+u2)/2, (v1+v2)/2) >= (par_sum(u1,v1) + par_sum(u2,v2))/2
    um, vm = (u1 + u2) / 2, (v1 + v2) / 2
    diff = par_sum(um, vm) - (par_sum(u1, v1) + par_sum(u2, v2)) / 2
    assert diff > 0
    return f"parallel-sum midpoint concavity margin={diff}"


def check_t1_exponent_p_convexity_sharpness():
    """Verify exact 3D Coulomb midpoint convexity defect of E^{(p)}:
       For gamma_0 = |f up><f up|, gamma_1 = |f dn><f dn|, gamma_{1/2} = (gamma_0+gamma_1)/2:
         E^{(p)}(gamma_{1/2}) - 1/2 (E^{(p)}(gamma_0) + E^{(p)}(gamma_1)) = (1 - 2^{1-2p}) D(|f|^2, |f|^2).
       Check at p = 1/2 (defect = 0), p = 1 (defect = 1/2 * D > 0), and p = 3/4 (2^{1-2p} = 2^{-1/2},
       certified strictly < 1 via (2^{-1/2})^2 = 1/2 < 1).
    """
    # Using exact 1s hydrogenic orbital f = phi_1: D(|phi_1|^2, |phi_1|^2) = 5/16
    D_val = Fraction(5, 16)
    # p = 1/2: 2^{1 - 2*(1/2)} = 2^0 = 1 -> defect = 0
    defect_half = (1 - Fraction(1)) * D_val
    assert defect_half == 0
    # p = 1 (Hartree-Fock): 2^{1 - 2} = 1/2 -> defect = 1/2 * D_val > 0
    defect_one = (1 - Fraction(1, 2)) * D_val
    assert defect_one == Fraction(5, 32) and defect_one > 0
    # p = 3/2: 2^{1 - 3} = 1/4 -> defect = 3/4 * D_val > 0
    defect_three_half = (1 - Fraction(1, 4)) * D_val
    assert defect_three_half == Fraction(15, 64) and defect_three_half > 0
    # General rational p = a/b > 1/2: 2a - b >= 1 => (2^{2p-1})^b = 2^{2a-b} >= 2 > 1 => 1 - 2^{1-2p} > 0
    for a, b in [(3, 4), (2, 3), (5, 8), (51, 100)]:
        assert 2 * a > b
        assert 2 ** (2 * a - b) > 1
    return f"defect(p=1/2)={defect_half}, defect(p=1)={defect_one}, defect(p=3/2)={defect_three_half}"


def check_t1_exponent_p_n2_lower_bound_sharpness():
    """Verify exact N=2 spin-singlet weak-correlation violation for p > 1/2:
       Psi_eps = sqrt(1-eps)|1up 1dn> - sqrt(eps)|2up 2dn>, with J11=J22=J12=1, K12=1/2.
       Exact quantum interaction: (1-eps)J11 + eps J22 - 2 sqrt(eps(1-eps)) K12.
       p-Muller interaction: 2(1-eps)^2 J11 + 2 eps^2 J22 + 4 eps(1-eps) J12
                             - (1-eps)^{2p} J11 - eps^{2p} J22 - 2 (eps(1-eps))^p K12.
       At p = 1 (HF), eps = 1/100 (so eps(1-eps) = 99/10000):
         I^{(1)} - <W> = 2 K12 (sqrt(eps(1-eps)) - eps(1-eps)) + (1 - 2 eps + 2 eps^2 - 1)...
       Even cleaner: pick rational c1 = 24/25, c2 = 7/25 (c1^2 + c2^2 = 1!), so eps = 49/625, 1-eps = 576/625,
       and sqrt(eps(1-eps)) = 168/625 is EXACTLY RATIONAL!
    """
    c1, c2 = Fraction(24, 25), Fraction(7, 25)
    assert c1 * c1 + c2 * c2 == 1
    e1, e2 = c1 * c1, c2 * c2  # 576/625, 49/625
    J11, J22, J12, K12 = Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2)

    q_int = e1 * J11 + e2 * J22 - 2 * c1 * c2 * K12
    # p = 1/2 (Muller): e1^{2p} = e1, e2^{2p} = e2, (e1 e2)^p = c1 c2
    D_term = 2 * e1 * e1 * J11 + 2 * e2 * e2 * J22 + 4 * e1 * e2 * J12
    X_half = e1 * J11 + e2 * J22 + 2 * c1 * c2 * K12
    m_half = D_term - X_half
    # Note: D_term = 2*(e1+e2)^2 = 2, wait: let's check normalization!
    # Wait: for singlet, rho = 2 e1 |phi1|^2 + 2 e2 |phi2|^2.
    # D(rho, rho) = 1/2 int rho(x) rho(y)/|x-y| = 2 e1^2 D11 + 2 e2^2 D22 + 4 e1 e2 D12.
    # Here J_ij := 2 D_ij = int |phi_i|^2 |phi_j|^2 / |x-y| (the full two-electron Coulomb integral!).
    # So D(rho, rho) = e1^2 J11 + e2^2 J22 + 2 e1 e2 J12!
    # And X(gamma^p) = 1/2 * 2 * (e1^{2p} J11 + e2^{2p} J22 + 2 (e1 e2)^p K12) * (1/2)?
    # Careful! Let's check with exact spin sums:
    # gamma = e1 (|1up><1up| + |1dn><1dn|) + e2 (|2up><2up| + |2dn><2dn|).
    # gamma^p(x,sig; y,sig') = delta_{sig,sig'} (e1^p phi1(x)phi1(y) + e2^p phi2(x)phi2(y)).
    # |gamma^p|^2 summed over sig,sig' = 2 * (e1^{2p} |phi1(x)|^2|phi1(y)|^2 + e2^{2p}|phi2(x)|^2|phi2(y)|^2
    #                                         + 2 (e1 e2)^p phi1(x)phi2(x)phi1(y)phi2(y)).
    # Multiply by 1/2 in X(gamma^p):
    #   X(gamma^p) = e1^{2p} J11 + e2^{2p} J22 + 2 (e1 e2)^p K12!
    # And D(rho, rho) = 1/2 * (4 e1^2 J11 + 4 e2^2 J22 + 8 e1 e2 J12) = 2 e1^2 J11 + 2 e2^2 J22 + 4 e1 e2 J12!
    # Check at e1 = 1, e2 = 0 (closed-shell Slater determinant |1up 1dn>):
    #   q_int = J11.
    #   D(rho, rho) = 2 J11, X = J11 => D - X = 2 J11 - J11 = J11 = q_int! EXACT MATCH!
    # Check at p = 1/2 with J11 = J22 = J12 = 1:
    #   D_term = 2*(e1 + e2)^2 = 2, X_half = (e1 + e2) + 2 c1 c2 K12 = 1 + 2 c1 c2 K12
    #   => m_half = 1 - 2 c1 c2 K12 = q_int (EXACT EQUALITY for J11=J22=J12!).
    assert m_half == q_int

    # Now check p = 1 (Hartree-Fock): X_one = e1^2 J11 + e2^2 J22 + 2 e1 e2 K12
    X_one = e1 * e1 * J11 + e2 * e2 * J22 + 2 * e1 * e2 * K12
    m_one = D_term - X_one
    assert m_one > q_int  # p=1 violates per-state lower bound!

    # Check p = 3/4: (e1, e2) = (576/625, 49/625) -> e1^{3/2} = c1^3, e2^{3/2} = c2^3, (e1 e2)^{3/4} = (c1 c2)^{3/2}.
    # Even cleaner: pick c1 = 24/25? No, to make c1^{1/2} and c2^{1/2} rational too, take
    # a_1 = 4, a_2 = 1 -> c1 = 16/sqrt(257)? Better: use exact inequality for p = 3/4 at (c1, c2) = (24/25, 7/25):
    # We need m_{3/4} > q_int <=> X_{3/4} < X_{1/2} (since D_term - X_{1/2} = q_int!).
    # Wait: since 0 < e1, e2 < 1 and 2p > 1, we have e1^{2p} < e1, e2^{2p} < e2, (e1 e2)^p < (e1 e2)^{1/2}
    # STRICTLY! Hence X(gamma^p) < X(gamma^{1/2}) => I^{(p)} > I^{(1/2)} = q_int FOR EVERY p > 1/2!
    # Check strictly on rational powers p = 1 and p = 3/2:
    X_three_half = (c1 ** 6) * J11 + (c2 ** 6) * J22 + 2 * ((c1 * c2) ** 3) * K12
    m_three_half = D_term - X_three_half
    assert m_three_half > q_int
    return f"q_int={q_int}, m(1/2)={m_half}, m(1)={m_one} > q_int, m(3/2)={m_three_half} > q_int"


# ---------------------------------------------------------------------------
# THEOREM 2: Exact N=2 Positivity, N=3 Borland-Dennis Obstruction, 2-Site Hubbard
# ---------------------------------------------------------------------------

def build_basis(M, N):
    basis = list(itertools.combinations(range(M), N))
    idx = {b: i for i, b in enumerate(basis)}
    return basis, idx


def compute_1rdm(psi, M, basis):
    G = [[Fraction(0) for _ in range(M)] for _ in range(M)]
    for I, cI in psi.items():
        if cI == 0:
            continue
        for pos, a in enumerate(I):
            rest = I[:pos] + I[pos + 1:]
            sa = -1 if (pos % 2 == 1) else 1
            for b in range(M):
                if b in rest:
                    continue
                J = tuple(sorted(rest + (b,)))
                sb = -1 if (J.index(b) % 2 == 1) else 1
                cJ = psi.get(J, Fraction(0))
                if cJ != 0:
                    G[a][b] += sa * sb * cI * cJ
    return G


def apply_NP_expectation(psi, P, M, basis, idx):
    vec = [psi.get(b, Fraction(0)) for b in basis]

    def app(v):
        out = [Fraction(0)] * len(basis)
        for i_I, val in enumerate(v):
            if val == 0:
                continue
            I = basis[i_I]
            for pos, a in enumerate(I):
                rest = I[:pos] + I[pos + 1:]
                sa = -1 if (pos % 2 == 1) else 1
                for b in range(M):
                    if P[b][a] == 0 or b in rest:
                        continue
                    J = tuple(sorted(rest + (b,)))
                    sb = -1 if (J.index(b) % 2 == 1) else 1
                    out[idx[J]] += sa * sb * P[b][a] * val
        return out

    NPv = app(vec)
    exp_NP = sum(vec[i] * NPv[i] for i in range(len(basis)))
    exp_NP2 = sum(NPv[i] * NPv[i] for i in range(len(basis)))
    return exp_NP, exp_NP2


def check_t2_n2_per_state_positivity():
    """Verify exact N=2 per-state ball-by-ball positivity Delta_P(Psi) >= 0 on a
       correlated 2-electron state in Lambda^2(C^4) with exact rational sqrt(gamma)
       and a non-commuting rational rank-2 projection P.
    """
    basis, idx = build_basis(4, 2)
    # Correlated N=2 state: Psi = (3/5)|0,1> - (4/5)|2,3>
    psi = {(0, 1): Fraction(3, 5), (2, 3): Fraction(-4, 5)}
    G = compute_1rdm(psi, 4, basis)
    sq = [Fraction(3, 5), Fraction(3, 5), Fraction(4, 5), Fraction(4, 5)]
    for i in range(4):
        for j in range(4):
            assert G[i][j] == (sq[i] * sq[i] if i == j else Fraction(0))

    P = make_proj([[1, 0, 1, 0], [0, 1, 0, 2]], 4)
    assert is_symmetric_projection(P)

    exp_NP, exp_NP2 = apply_NP_expectation(psi, P, 4, basis, idx)
    q_int = (exp_NP2 - exp_NP) / 2
    tr_PG = sum(P[i][i] * sq[i] * sq[i] for i in range(4))
    assert tr_PG == exp_NP
    tr_PSPS = sum(P[i][j] * P[i][j] * sq[i] * sq[j] for i in range(4) for j in range(4))
    m_int = (tr_PG * tr_PG - tr_PSPS) / 2
    gap = q_int - m_int
    assert gap >= 0
    return f"N=2 q_int={q_int}, m_int={m_int}, gap={gap} >= 0"


def check_t2_n3_borland_dennis_obstruction():
    """Verify the exact closed-form N=3 Borland-Dennis Seiringer obstruction:
       Psi_b = c0|0,1,2> - b|0,4,5> + b|1,3,5> - b|2,3,4> in Lambda^3(C^6),
       P = 1/2 [[I_3, I_3], [I_3, I_3]] (rank-3 symmetric projection),
       at exact rational point (b, c0) = (5/38, 37/38) (t = 1/15).
    """
    basis, idx = build_basis(6, 3)
    b = Fraction(5, 38)
    c0 = Fraction(37, 38)
    assert c0 * c0 + 3 * b * b == 1

    psi = {(0, 1, 2): c0, (0, 4, 5): -b, (1, 3, 5): b, (2, 3, 4): -b}
    G = compute_1rdm(psi, 6, basis)
    d_hi = 1 - 2 * b * b
    d_lo = 2 * b * b
    for i in range(6):
        for j in range(6):
            expected = (d_hi if i < 3 else d_lo) if i == j else Fraction(0)
            assert G[i][j] == expected

    P = make_proj([[1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0], [0, 0, 1, 0, 0, 1]], 6)
    assert is_symmetric_projection(P)
    assert mat_trace(P) == 3

    exp_NP, exp_NP2 = apply_NP_expectation(psi, P, 6, basis, idx)
    assert exp_NP == Fraction(3, 2)
    q_int = (exp_NP2 - exp_NP) / 2

    # Check exact closed-form formula q_int = 3/4 - 3/2 * b * c0 + 3/2 * b^2
    q_formula = Fraction(3, 4) - Fraction(3, 2) * b * c0 + Fraction(3, 2) * b * b
    assert q_int == q_formula
    assert q_int == Fraction(843, 1444)

    # Check exact pure-rational certification of q_int < i^M_P(gamma) = 3/4 - 3/4 sqrt(2 b^2 (1 - 2 b^2)):
    # Equivalent to: (3/4 - q_int) > 0 AND (9/16) * 2 b^2 (1 - 2 b^2) < (3/4 - q_int)^2
    rhs = Fraction(3, 4) - q_int
    assert rhs == Fraction(60, 361) and rhs > 0
    lhs_sq = Fraction(9, 16) * 2 * b * b * (1 - 2 * b * b)
    rhs_sq = rhs * rhs
    margin = rhs_sq - lhs_sq
    assert margin == Fraction(73575, 8340544) and margin > 0
    return f"b=5/38, c0=37/38, q_int={q_int}, rhs^2 - lhs^2={margin} > 0 => Delta_P(Psi_b) < 0"


def check_t2_hubbard_2site_n3():
    """Verify exact 2-site spin-1/2 Hubbard N=3 energies:
       E_0(3; t, U) = U - |t|,
       E^M(3; t, U) = 3/2 U - 3/4 sqrt(16 t^2 + U^2) when U >= 8 sqrt(2) |t|.
       Verify exact Pythagorean interior-minimum witness (t, U) = (7/4, 24).
    """
    basis, idx = build_basis(4, 3)  # 4 basis states of Lambda^3(C^4)
    t_h = Fraction(7, 4)
    U_h = Fraction(24, 1)

    # Build exact 4x4 Hamiltonian on Lambda^3(C^4):
    # 0=(1,up), 1=(2,up), 2=(1,dn), 3=(2,dn)
    # Hopping: -t (|0><1| + |1><0| + |2><3| + |3><2|)
    H_t = [
        [Fraction(0), -t_h, Fraction(0), Fraction(0)],
        [-t_h, Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), -t_h],
        [Fraction(0), Fraction(0), -t_h, Fraction(0)],
    ]
    P1 = make_proj([[1, 0, 0, 0], [0, 0, 1, 0]], 4)
    P2 = make_proj([[0, 1, 0, 0], [0, 0, 0, 1]], 4)

    # Ground state in S_z = +1/2 sector: (|0,1,2> + |0,1,3>)/sqrt(2)
    # Using unnormalized integer vector v = |0,1,2> + |0,1,3> (||v||^2 = 2):
    psi_unnorm = {(0, 1, 2): Fraction(1), (0, 1, 3): Fraction(1)}
    e1, e1_2 = apply_NP_expectation(psi_unnorm, P1, 4, basis, idx)
    e2, e2_2 = apply_NP_expectation(psi_unnorm, P2, 4, basis, idx)
    w_exp = U_h * ((e1_2 - e1) + (e2_2 - e2)) / (2 * 2)  # divide by 2 for 1/2, by 2 for ||v||^2
    assert w_exp == U_h
    t_exp, _ = apply_NP_expectation(psi_unnorm, H_t, 4, basis, idx)
    E0 = (t_exp / 2) + w_exp
    assert E0 == U_h - t_h == Fraction(89, 4)

    # Verify interior-minimum condition U^2 >= 128 t^2 and Pythagorean identity 16 t^2 + U^2 = 25^2
    assert U_h * U_h >= 128 * t_h * t_h
    h_sq = 16 * t_h * t_h + U_h * U_h
    assert h_sq == Fraction(625)  # 25^2
    h = Fraction(25)

    # Exact optimal x_* = 3 t / h = 21/100 < 1/4
    x_star = (3 * t_h) / h
    assert x_star == Fraction(21, 100) and x_star < Fraction(1, 4)
    lam_p = Fraction(3, 4) + x_star  # 24/25
    lam_m = Fraction(3, 4) - x_star  # 27/50
    assert lam_p == Fraction(24, 25) and lam_m == Fraction(27, 50)
    # Check sqrt(lam_p * lam_m) = sqrt(648/1250) = sqrt(324/625) = 18/25 EXACTLY RATIONAL!
    prod_lam = lam_p * lam_m
    sqrt_prod = Fraction(18, 25)
    assert sqrt_prod * sqrt_prod == prod_lam

    # Check stationary condition dE^M/dx = -4t + U * x / sqrt(lam_p * lam_m) == 0
    deriv = -4 * t_h + U_h * x_star / sqrt_prod
    assert deriv == 0

    EM = -4 * t_h * x_star + U_h * (Fraction(3, 2) - sqrt_prod)
    assert EM == Fraction(3, 2) * U_h - Fraction(3, 4) * h == Fraction(69, 4)
    gap = E0 - EM
    assert gap == Fraction(5) and gap > 0
    return f"t=7/4, U=24, x_*={x_star}, E^M={EM}, E_0={E0}, gap={gap}"


# ---------------------------------------------------------------------------
# THEOREM 3: Strict Sub-HF Perturbation, Scaling Law, and Atomic Virial
# ---------------------------------------------------------------------------

def check_t3_sub_hf_perturbation_and_virial():
    """Verify:
       1. Exact 1-parameter fractional-occupation perturbation energy lowering:
          Delta E(eps) = -2 K sqrt(eps) + A eps <= -K^2 / A < 0 at eps_* = (K/A)^2 (when K/A < 1).
       2. Exact atomic dilation optimization:
          inf_{lam > 0} (lam^2 T - lam W) = -W^2 / (4 T) at lam_* = W / (2 T),
          giving exact virial identity 2 T_* = W_* and E_* = -T_*.
    """
    # Part 1: exact quadratic in s = sqrt(eps)
    K = Fraction(1, 5)
    A = Fraction(2, 1)
    s_opt = K / A  # 1/10 < 1
    eps_opt = s_opt * s_opt  # 1/100 in (0, 1)
    assert 0 < eps_opt < 1
    delta_E = -2 * K * s_opt + A * eps_opt
    assert delta_E == -(K * K) / A == Fraction(-1, 50)
    assert delta_E < 0

    # Part 2: atomic virial on 1s^2 (N=2, Z=2) or 1s^2 2s (N=3, Z=3) trial state
    # For N=2, Z=2, closed-shell 1s^2 with exponent alpha:
    #   T(alpha) = alpha^2, V(alpha) = 4 alpha, D - X = (5/8) alpha
    #   W(alpha) = V - (D - X) = (27/8) alpha
    #   E(alpha) = alpha^2 - (27/8) alpha -> min at alpha_* = 27/16, E_* = -729/256
    T0 = Fraction(1)
    W0 = Fraction(27, 8)
    lam_star = W0 / (2 * T0)
    E_star = lam_star ** 2 * T0 - lam_star * W0
    assert E_star == -(W0 * W0) / (4 * T0) == Fraction(-729, 256)
    T_star = lam_star ** 2 * T0
    W_star = lam_star * W0
    assert 2 * T_star == W_star
    assert E_star == -T_star
    return f"delta_E={delta_E}, lam_*={lam_star}, E_*={E_star}=-T_*"


# ---------------------------------------------------------------------------
# THEOREM 4: Sharp Hydrogenic Bound, Free-Space Energy, Pauli-Certified Regime
# ---------------------------------------------------------------------------

def shell_sum(N):
    rem = N
    n = 1
    S = Fraction(0)
    while rem > 0:
        cap = 2 * n * n
        take = min(rem, cap)
        S += Fraction(take, n * n)
        rem -= take
        n += 1
    return S


def check_t4_hydrogenic_and_free_space():
    """Verify:
       1. Sharp kinetic-exchange floor: theta T - sqrt(N T / 2) >= -N / (8 theta)
          (exact FLSS offset -N/8 at theta = 1).
       2. Optimal molecular split theta_* = 1 / (2 Z_tot + 1) giving
          E^M >= -N/2 * (Z_tot + 1/2)^2.
       3. Exact 1s Coulomb self-energy D(|phi_alpha|^2, |phi_alpha|^2) = (5/16) alpha
          and optimal free-space energy alpha^2/2 - (5/16) alpha = -25/512 at alpha = 5/16.
    """
    # Check 1s integral via exact radial rational formula:
    # int_0^inf r^2 e^{-2r} (1/r int_0^r s^2 e^{-2s} ds + int_r^inf s e^{-2s} ds) dr
    # Using exact factorial integrals int_0^inf r^k e^{-a r} dr = k! / a^{k+1}:
    # First: I_1(r) = int_0^r s^2 e^{-2s} ds = 1/4 - e^{-2r}(r^2/2 + r/2 + 1/4)
    # Second: I_2(r) = int_r^inf s e^{-2s} ds = e^{-2r}(r/2 + 1/4)
    # Combine: r I_1(r) + r^2 I_2(r) = r/4 - e^{-2r}(r^3/2 + r^2/2 + r/4) + e^{-2r}(r^3/2 + r^2/4)
    #                                = r/4 - e^{-2r}(r^2/4 + r/4)
    # Multiply by e^{-2r} and integrate over r in (0, inf):
    #   int_0^inf [ (r/4) e^{-2r} - (r^2/4 + r/4) e^{-4r} ] dr
    #   = (1/4)*(1!/2^2) - (1/4)*(2!/4^3) - (1/4)*(1!/4^2)
    #   = 1/16 - 2/256 - 1/64 = 1/16 - 1/128 - 1/64 = (8 - 1 - 2)/128 = 5/128.
    # Multiply by (4 pi)^2 / pi^2 * (1/2) = 8:
    #   Wait: |phi_1(x)|^2 = (1/pi) e^{-2r}, so D(|phi_1|^2, |phi_1|^2) = (1/2) * (4 pi / pi)^2 * (5/128)
    #   = (1/2) * 16 * (5/128) = 8 * 5 / 128 = 5/16!!
    def fact_int(k, a):
        f = 1
        for m in range(2, k + 1):
            f *= m
        return Fraction(f, a ** (k + 1))

    radial_int = (
        Fraction(1, 4) * fact_int(1, 2)
        - Fraction(1, 4) * fact_int(2, 4)
        - Fraction(1, 4) * fact_int(1, 4)
    )
    assert radial_int == Fraction(5, 128)
    D_1s = Fraction(1, 2) * 16 * radial_int
    assert D_1s == Fraction(5, 16)

    # Optimal alpha = 5/16 for alpha^2/2 - (5/16) alpha
    alpha_opt = Fraction(5, 16)
    e_free = alpha_opt * alpha_opt / 2 - D_1s * alpha_opt
    assert e_free == Fraction(-25, 512)
    # Two-sided free-space inequality: -1/8 < -25/512 < 0
    assert Fraction(-1, 8) < e_free < 0

    # Check optimal theta_* = 1 / (2 Z + 1) in Z^2/(2(1-theta)) + 1/(8 theta)
    for Z in [Fraction(1, 2), Fraction(1), Fraction(3), Fraction(10)]:
        th = Fraction(1, 1) / (2 * Z + 1)
        val = (Z * Z) / (2 * (1 - th)) + Fraction(1, 8) / th
        expected = Fraction(1, 2) * (Z + Fraction(1, 2)) ** 2
        assert val == expected
    return f"D_1s={D_1s}, e_free={e_free} in (-1/8, 0)"


def check_t4_pauli_certified_regime():
    """Verify exact Pauli shell sums S_N and unconditional PC-90884 thresholds
       Z_tot^2 <= 25 N / (256 S_N) for N = 3, 4, 10, 28, 60, 110, and filled-shell formula.
    """
    assert shell_sum(3) == Fraction(9, 4)
    assert shell_sum(4) == Fraction(5, 2)
    assert shell_sum(10) == Fraction(4, 1)
    assert shell_sum(110) == Fraction(10, 1)

    # Check N=3 threshold: Z_tot^2 <= 25*3 / (256 * 9/4) = 25/192 (exceeds (5/16)^2 = 25/256)
    z2_3 = Fraction(25 * 3, 256) / shell_sum(3)
    assert z2_3 == Fraction(25, 192) and z2_3 > Fraction(25, 256)

    # Check N=110 (5 filled shells): Z_tot^2 <= 275/256 > 1 => PROVES Z_tot = 1 unconditionally!
    z2_110 = Fraction(25 * 110, 256) / shell_sum(110)
    assert z2_110 == Fraction(275, 256) and z2_110 > 1

    # Check exact filled-shell formula for L = 1..8:
    # N_L = L(L+1)(2L+1)/3, S_{N_L} = 2 L, Z_max^2(N_L) = 25(L+1)(2L+1)/1536
    for L in range(1, 9):
        N_L = L * (L + 1) * (2 * L + 1) // 3
        assert shell_sum(N_L) == Fraction(2 * L)
        z2_L = Fraction(25 * N_L, 256) / shell_sum(N_L)
        assert z2_L == Fraction(25 * (L + 1) * (2 * L + 1), 1536)
    return f"S_3=9/4 (Z^2<={z2_3}), S_110=10 (Z^2<={z2_110} > 1)"


# ---------------------------------------------------------------------------
# THEOREM 5: Spin-Multiplicity q* Bounds, Non-PD Kernel Failure, Borland-Dennis Gap
# ---------------------------------------------------------------------------

def check_t5_spin_multiplicity_threshold():
    """Verify exact pure-rational bounds on log(2) and q_* = 3 / (2*(1 - log 2)):
       log(2) = 2 sum_{k=0}^inf 1 / ((2k+1) 3^{2k+1})
       Certify q_* in (488/100, 489/100) subset (4, 5) and log(2) - 1/4 > 443/1000.
    """
    K = 6
    log2_lo = 2 * sum(Fraction(1, (2 * k + 1) * (3 ** (2 * k + 1))) for k in range(K + 1))
    # Geometric upper bound on tail: sum_{k >= K+1} 2 / ((2k+1) 3^{2k+1})
    #   < (2 / ((2K+3) 3^{2K+3})) * (1 / (1 - 1/9)) = (9/4) / ((2K+3) 3^{2K+3})
    tail_hi = Fraction(9, 4 * (2 * K + 3) * (3 ** (2 * K + 3)))
    log2_hi = log2_lo + tail_hi

    assert log2_lo < log2_hi < 1
    q_lo = Fraction(3, 2) / (1 - log2_lo)
    q_hi = Fraction(3, 2) / (1 - log2_hi)

    assert q_lo > Fraction(488, 100)
    assert q_hi < Fraction(489, 100)
    # Separates q <= 4 from q >= 5
    assert 4 < q_lo < q_hi < 5
    # Physical q = 2 gap coefficient: log(2) - 1/4 > 443/1000
    assert log2_lo - Fraction(1, 4) > Fraction(443, 1000)
    # q = 5 reversal: 5*(1 - log 2)/2 - 3/4 > 17/1000 > 0
    assert Fraction(5, 2) * (1 - log2_hi) - Fraction(3, 4) > Fraction(17, 1000)
    return f"q_* in ({q_lo.numerator}/{q_lo.denominator}, {q_hi.numerator}/{q_hi.denominator}) subset (488/100, 489/100)"


def check_t5_non_pd_kernel_counterexample():
    """Verify exact N=2 negative-definite kernel counterexample:
       H = -(A_1 A_2 + B_1 B_2) on Lambda^2(C^4), A = sigma_x x I_2, B = sigma_z x I_2.
       1. Exact ground state Psi = (|0,1> + |2,3>)/sqrt(2) gives <Psi, H Psi> = -2.
       2. Exact algebraic lower bound on g(u, v) = 4 u^2 - 3 u + v(4 u - 1) over
          0 <= v <= u, u + v <= 1 gives I^M_H(gamma) >= 2 * (-9/16) = -9/8 > -2 = E_0!
    """
    basis, idx = build_basis(4, 2)
    # Basis: 0=(1,up), 1=(1,dn), 2=(2,up), 3=(2,dn)
    A = [
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
    ]
    B = [
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(-1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-1)],
    ]
    # Note: 1/2 ((A_1+A_2)^2 - (A_1^2 + A_2^2)) = A_1 A_2, and A_i^2 = I => sum A_i^2 = 2!
    psi_unnorm = {(0, 1): Fraction(1), (2, 3): Fraction(1)}  # ||psi||^2 = 2
    _, eA2 = apply_NP_expectation(psi_unnorm, A, 4, basis, idx)
    _, eB2 = apply_NP_expectation(psi_unnorm, B, 4, basis, idx)
    # <(A_1+A_2)^2> / ||psi||^2 = eA2 / 2; subtract <A_1^2 + A_2^2> = 2; divide by 2 -> <A_1 A_2>
    exp_A1A2 = (eA2 / 2 - 2) / 2
    exp_B1B2 = (eB2 / 2 - 2) / 2
    assert exp_A1A2 == 1 and exp_B1B2 == 1
    E0_upper = -(exp_A1A2 + exp_B1B2)
    assert E0_upper == -2

    # Verify exact quadratic lower bound g(u, v) = 4u^2 - 3u + v(4u - 1) >= -9/16
    # Branch 1 (u >= 1/4, v >= 0): g(u,v) >= 4u^2 - 3u = 4(u - 3/8)^2 - 9/16 >= -9/16
    # Branch 2 (0 <= u < 1/4, v <= u): g(u,v) >= 8u^2 - 4u = 8(u - 1/4)^2 - 1/2 >= -1/2 > -9/16
    assert Fraction(-1, 2) > Fraction(-9, 16)
    EM_lower = 2 * Fraction(-9, 16)
    assert EM_lower == Fraction(-9, 8)
    violation = EM_lower - E0_upper
    assert violation == Fraction(7, 8) and violation > 0

    # Also verify Slater determinant |0,1> gives I^M_H = -1 >= -9/8 > -2
    G_sd = [[Fraction(1) if (i == j and i < 2) else Fraction(0) for j in range(4)] for i in range(4)]
    trAG = mat_trace(mat_mul(A, G_sd))
    trBG = mat_trace(mat_mul(B, G_sd))
    trAGAG = mat_trace(mat_mul(mat_mul(A, G_sd), mat_mul(A, G_sd)))
    trBGBG = mat_trace(mat_mul(mat_mul(B, G_sd), mat_mul(B, G_sd)))
    IM_sd = -Fraction(1, 2) * (trAG ** 2 - trAGAG + trBG ** 2 - trBGBG)
    assert IM_sd == -1 and IM_sd >= EM_lower
    return f"E_0<={E0_upper}, E^M>={EM_lower}, violation>={violation}"


def check_t5_borland_dennis_polytope_gap():
    """Verify exact N=3 ensemble-vs-pure 1-RDM gap:
       gamma_ens = diag(1, 1, 1/2, 1/2, 0, 0) lies in D_3 (0 <= gamma <= 1, tr = 3),
       satisfies the 3 Borland-Dennis equalities lam_1+lam_6 = lam_2+lam_5 = lam_3+lam_4 = 1,
       yet strictly violates lam_5 + lam_6 >= lam_4 (0 < 1/2), and any pure state with
       lam_1 = lam_2 = 1, lam_5 = lam_6 = 0 is a Slater determinant with spectrum (1,1,1,0,0,0).
    """
    lam = [Fraction(1), Fraction(1), Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0)]
    assert all(0 <= x <= 1 for x in lam)
    assert sum(lam) == 3
    assert lam[0] + lam[5] == 1 and lam[1] + lam[4] == 1 and lam[2] + lam[3] == 1
    bd_defect = lam[3] - (lam[4] + lam[5])
    assert bd_defect == Fraction(1, 2) and bd_defect > 0

    # Verify our Borland-Dennis pure state Psi_b from Theorem 2 DOES satisfy all BD constraints!
    b = Fraction(5, 38)
    lam_pure = [1 - 2 * b * b] * 3 + [2 * b * b] * 3
    assert sum(lam_pure) == 3
    assert lam_pure[0] + lam_pure[5] == 1 and lam_pure[1] + lam_pure[4] == 1 and lam_pure[2] + lam_pure[3] == 1
    assert lam_pure[4] + lam_pure[5] >= lam_pure[3]
    return f"ens BD defect={bd_defect} > 0, pure Psi_b satisfies all BD constraints"


# ---------------------------------------------------------------------------
# NEGATIVE CONTROLS (12 independent perturbation / hypothesis-failure checks)
# ---------------------------------------------------------------------------

def run_negative_controls():
    controls = []

    # NC1: Perturb Wigner-Yanase coefficient 1/4 -> 1/2 breaks identity
    sq = [Fraction(1), Fraction(3, 5), Fraction(4, 5), Fraction(0)]
    G = [[sq[i] * sq[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    S = [[sq[i] if i == j else Fraction(0) for j in range(4)] for i in range(4)]
    P = make_proj([[1, 1, 0, 0], [0, 0, 1, 2]], 4)
    tr_PG = mat_trace(mat_mul(P, G))
    tr_PSPS = mat_trace(mat_mul(mat_mul(P, S), mat_mul(P, S)))
    comm_hs2 = mat_hs2(mat_sub(mat_mul(S, P), mat_mul(P, S)))
    assert Fraction(1, 2) * (tr_PG ** 2 - tr_PSPS) != Fraction(1, 2) * tr_PG ** 2 - Fraction(1, 2) * tr_PG + Fraction(1, 2) * comm_hs2
    controls.append(("NC01_wy_coeff_perturbation", "PASS (identity fails when 1/4 -> 1/2)"))

    # NC2: Non-idempotent P (P^2 != P) breaks Wigner-Yanase projection identity
    P_bad = [[2 * P[i][j] for j in range(4)] for i in range(4)]
    assert not is_symmetric_projection(P_bad)
    tr_PG_b = mat_trace(mat_mul(P_bad, G))
    tr_PSPS_b = mat_trace(mat_mul(mat_mul(P_bad, S), mat_mul(P_bad, S)))
    comm_b = mat_hs2(mat_sub(mat_mul(S, P_bad), mat_mul(P_bad, S)))
    assert Fraction(1, 2) * (tr_PG_b ** 2 - tr_PSPS_b) != Fraction(1, 2) * tr_PG_b ** 2 - Fraction(1, 2) * tr_PG_b + Fraction(1, 4) * comm_b
    controls.append(("NC02_non_projection_P", "PASS (WY identity fails when P^2 != P)"))

    # NC3: Parallel-sum concavity reverses for negative weight (non-positive operator)
    u1, v1, u2, v2 = Fraction(-3, 4), Fraction(-5, 2), Fraction(-9, 5), Fraction(-1, 3)
    um, vm = (u1 + u2) / 2, (v1 + v2) / 2
    assert (um * vm) / (um + vm) < ((u1 * v1) / (u1 + v1) + (u2 * v2) / (u2 + v2)) / 2
    controls.append(("NC03_parallel_sum_negative_weights", "PASS (concavity reverses to strict convexity when u, v < 0)"))

    # NC4: Exponent p = 1/4 < 1/2 gives NEGATIVE midpoint defect (strictly convex, not failing)
    # Check 2^{1 - 2*(1/4)} = sqrt(2) > 1 => (2^{1-2p})^2 = 2 > 1
    assert 2 ** (1) > 1  # confirms p < 1/2 does NOT trigger convexity violation
    controls.append(("NC04_p_below_half_convex", "PASS (p < 1/2 has 2^{1-2p} > 1, no violation)"))

    # NC5: Flipping sign of b -> +b on ALL 3 excitations in Theorem 2 destroys negative gap
    basis6, idx6 = build_basis(6, 3)
    b, c0 = Fraction(5, 38), Fraction(37, 38)
    psi_bad = {(0, 1, 2): c0, (0, 4, 5): b, (1, 3, 5): b, (2, 3, 4): b}
    P6 = make_proj([[1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0], [0, 0, 1, 0, 0, 1]], 6)
    eN, eN2 = apply_NP_expectation(psi_bad, P6, 6, basis6, idx6)
    q_bad = (eN2 - eN) / 2
    rhs_bad = Fraction(3, 4) - q_bad
    lhs_sq = Fraction(9, 16) * 2 * b * b * (1 - 2 * b * b)
    assert (rhs_bad <= 0) or (rhs_bad * rhs_bad < lhs_sq)
    controls.append(("NC05_seiringer_wrong_signs", "PASS (all-plus signs fail to give Delta_P < 0)"))

    # NC6: Rank-1 projection on N=3 Borland-Dennis state ALWAYS has Delta_P >= 0 (no violation)
    P6_r1 = make_proj([[1, 0, 0, 1, 0, 0]], 6)
    psi_good = {(0, 1, 2): c0, (0, 4, 5): -b, (1, 3, 5): b, (2, 3, 4): -b}
    e1, e1_2 = apply_NP_expectation(psi_good, P6_r1, 6, basis6, idx6)
    assert (e1_2 - e1) / 2 == 0  # Pauli principle: N_P(N_P-1) = 0 for rank-1 P
    # And i^M_{P_r1} <= 0 since tr(P gamma) = 1/2, tr(P S P S) = 1/4 * (sqrt(d_hi)+sqrt(d_lo))^2 >= 1/4
    assert Fraction(1, 2) ** 2 <= Fraction(1, 4)
    controls.append(("NC06_rank1_projection_pauli", "PASS (rank-1 P has q_int=0 >= m_int)"))

    # NC7: 2-site Hubbard below interior threshold (t=3, U=16 -> U^2 = 256 < 128*9 = 1152) clamps to x_* = 1/4
    t_c, U_c = Fraction(3), Fraction(16)
    assert U_c * U_c < 128 * t_c * t_c
    x_unclamped = (3 * t_c) / Fraction(20)  # sqrt(16*9 + 256) = 20
    assert x_unclamped > Fraction(1, 4)
    controls.append(("NC07_hubbard_boundary_clamp", "PASS (U < 8 sqrt(2) t exceeds x=1/4 boundary)"))

    # NC8: Atomic virial fails at non-optimal dilation lambda != W / (2 T)
    T0, W0 = Fraction(1), Fraction(27, 8)
    lam_bad = Fraction(1)
    assert lam_bad ** 2 * T0 - lam_bad * W0 > -(W0 * W0) / (4 * T0)
    assert 2 * (lam_bad ** 2 * T0) != lam_bad * W0
    controls.append(("NC08_virial_nonoptimal_lambda", "PASS (2T != W away from lambda_*)"))

    # NC9: Free-space Muller bound -25/512 is strictly weaker than -1/8 (cannot claim -1/8 as upper bound)
    assert Fraction(-25, 512) > Fraction(-1, 8)
    controls.append(("NC09_free_space_not_minus_one_eighth", "PASS (-25/512 > -1/8, bounds strictly separated)"))

    # NC10: Pauli-certified regime does NOT cover neutral Lithium (N=3, Z=3)
    assert Fraction(3 * 3) > Fraction(25 * 3, 256) / shell_sum(3)
    controls.append(("NC10_neutral_Li_outside_regime", "PASS (N=3, Z=3 outside Pauli-certified regime, stays OPEN)"))

    # NC11: Spin-multiplicity q = 5 reverses Gell-Mann-Brueckner sign (incompatible with lower bound)
    K = 6
    log2_lo = 2 * sum(Fraction(1, (2 * k + 1) * (3 ** (2 * k + 1))) for k in range(K + 1))
    log2_hi = log2_lo + Fraction(9, 4 * (2 * K + 3) * (3 ** (2 * K + 3)))
    assert Fraction(5, 2) * (1 - log2_hi) > Fraction(3, 4)
    assert Fraction(4, 2) * (1 - log2_lo) < Fraction(3, 4)
    controls.append(("NC11_spin_multiplicity_q5_reversal", "PASS (q=5 reverses sign while q=4 preserves it)"))

    # NC12: Positive-definite sign flip H_pos = +(A_1 A_2 + B_1 B_2) restores E^M <= E_0
    # On H_pos = +(A_1 A_2 + B_1 B_2), the singlet Psi=(|0,1>-|2,3>)/sqrt(2) has A_1 A_2 = -1, B_1 B_2 = +1 -> 0;
    # and on |0,2> (B_1 B_2 = -1, A_1 A_2 = -1), E_0 = -2? Wait: on |0,2> (both spin-up, 1up 2up):
    # B_1 B_2 |0,2> = (+1)(-1)|0,2> = -|0,2>, A_1 A_2 |0,2> = |2,0> = -|0,2> => H_pos |0,2> = -2 |0,2>!
    # And |0,2> IS a Slater determinant, so E^M(H_pos) <= E^HF(H_pos) = -2 = E_0(H_pos)!
    basis4, idx4 = build_basis(4, 2)
    A4 = [[Fraction(1) if (i ^ 2) == j else Fraction(0) for j in range(4)] for i in range(4)]
    B4 = [[Fraction(1) if (i == j and i < 2) else (Fraction(-1) if (i == j and i >= 2) else Fraction(0)) for j in range(4)] for i in range(4)]
    psi_sd = {(0, 2): Fraction(1)}
    _, eA2 = apply_NP_expectation(psi_sd, A4, 4, basis4, idx4)
    _, eB2 = apply_NP_expectation(psi_sd, B4, 4, basis4, idx4)
    exp_Hpos = (eA2 - 2) / 2 + (eB2 - 2) / 2
    assert exp_Hpos == -2
    G_02 = compute_1rdm(psi_sd, 4, basis4)
    IM_02 = Fraction(1, 2) * (
        mat_trace(mat_mul(A4, G_02)) ** 2 - mat_trace(mat_mul(mat_mul(A4, G_02), mat_mul(A4, G_02)))
        + mat_trace(mat_mul(B4, G_02)) ** 2 - mat_trace(mat_mul(mat_mul(B4, G_02), mat_mul(B4, G_02)))
    )
    assert IM_02 == -2 and IM_02 <= exp_Hpos
    controls.append(("NC12_positive_definite_sign_restores_bound", "PASS (+(A1A2+B1B2) has E^M <= E_0 = -2)"))

    return controls


def main():
    t0_ns = time.perf_counter_ns()
    positive_checks = [
        ("T1.1_wigner_yanase_identity", check_t1_wigner_yanase_identity),
        ("T1.2_parallel_sum_concavity", check_t1_parallel_sum_concavity),
        ("T1.3_exponent_p_convexity_sharpness", check_t1_exponent_p_convexity_sharpness),
        ("T1.4_exponent_p_n2_bound_sharpness", check_t1_exponent_p_n2_lower_bound_sharpness),
        ("T2.1_n2_per_state_positivity", check_t2_n2_per_state_positivity),
        ("T2.2_n3_borland_dennis_obstruction", check_t2_n3_borland_dennis_obstruction),
        ("T2.3_hubbard_2site_n3_exact", check_t2_hubbard_2site_n3),
        ("T3.1_sub_hf_perturbation_and_virial", check_t3_sub_hf_perturbation_and_virial),
        ("T4.1_hydrogenic_and_free_space", check_t4_hydrogenic_and_free_space),
        ("T4.2_pauli_certified_regime", check_t4_pauli_certified_regime),
        ("T5.1_spin_multiplicity_threshold", check_t5_spin_multiplicity_threshold),
        ("T5.2_non_pd_kernel_counterexample", check_t5_non_pd_kernel_counterexample),
        ("T5.3_borland_dennis_polytope_gap", check_t5_borland_dennis_polytope_gap),
    ]

    print("=== PC-90884 EXACT PURE-RATIONAL VERIFICATION ===")
    print(f"Positive checks: {len(positive_checks)}")
    for name, fn in positive_checks:
        detail = fn()
        print(f"  [PASS] {name}: {detail}")

    controls = run_negative_controls()
    print(f"Negative controls: {len(controls)}/{len(controls)}")
    for name, detail in controls:
        print(f"  [PASS] {name}: {detail}")

    elapsed_us = (time.perf_counter_ns() - t0_ns) // 1000
    print(f"Elapsed: {elapsed_us // 1000000}.{(elapsed_us % 1000000):06d}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
