#!/usr/bin/env python3
"""
Exact pure-Python rational certificate verifier for PC-91251:
  Does exact k-body variational force matching always asymptotically overestimate
  or preserve the folding free-energy gap of positively aligned two-state Gaussian mixtures?

Zero floating-point arithmetic is used in any certified check (only exact int and
fractions.Fraction). Fails closed with exit code 2 under python3 -O.
"""

import sys
from fractions import Fraction


def combinations(items, r):
    """All r-element combinations, in lexicographic order."""
    items = list(items)
    out = []
    def rec(start, chosen):
        if len(chosen) == r:
            out.append(tuple(chosen))
            return
        for i in range(start, len(items) - (r - len(chosen)) + 1):
            chosen.append(items[i])
            rec(i + 1, chosen)
            chosen.pop()
    if 0 <= r <= len(items):
        rec(0, [])
    return out


def product(values, repeat):
    """Cartesian product of a sequence with itself."""
    values = list(values)
    out = [()]
    for _ in range(repeat):
        out = [t + (v,) for t in out for v in values]
    return out


def comb(n, r):
    """Exact binomial coefficient for nonnegative integers."""
    if r < 0 or r > n:
        return 0
    num = 1
    den = 1
    for i in range(1, r + 1):
        num *= n - r + i
        den *= i
    return num // den

if (not __debug__) or (sys.flags.optimize != 0):
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O / optimization enabled.\n")
    sys.exit(2)


class Verifier:
    def __init__(self):
        self.passed = 0
        self.failed = 0
        self.neg_passed = 0
        self.neg_failed = 0

    def check(self, cond, label):
        if cond is True:
            self.passed += 1
        else:
            self.failed += 1
            print(f"[FAIL] {label}")

    def neg_check(self, rejected, label):
        if rejected is True:
            self.neg_passed += 1
        else:
            self.neg_failed += 1
            print(f"[NEG-FAIL] {label}")


def det_exact(M):
    """Exact Bareiss / Gaussian elimination determinant over Fraction."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                factor = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= factor * A[col][c]
    return det


def is_spd_exact(M):
    """Sylvester's criterion: symmetric and all leading principal minors > 0."""
    n = len(M)
    for i in range(n):
        for j in range(i + 1, n):
            if M[i][j] != M[j][i]:
                return False
    for k in range(1, n + 1):
        sub = [[M[i][j] for j in range(k)] for i in range(k)]
        if det_exact(sub) <= 0:
            return False
    return True


def mat_vec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def inv_exact(M):
    """Exact Gauss-Jordan inverse over Fraction."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            raise ValueError("Singular matrix")
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                factor = A[r][col]
                A[r] = [A[r][c] - factor * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def equicorr_matrix(N, rho):
    return [[Fraction(1) if i == j else rho for j in range(N)] for i in range(N)]


def equicorr_inv(N, rho):
    c1 = Fraction(1) / (1 - rho)
    c2 = -rho / ((1 - rho) * (1 + (N - 1) * rho))
    return [[c1 + c2 if i == j else c2 for j in range(N)] for i in range(N)]


def verify_thm1_identities(V):
    """
    Theorem 1: Exact latent-variable single-Gaussian and even-odd algebraic identities,
    plus exact block-inverse / tower identity (Sigma^{-1})_{S S^c}(m_{S^c} - Sigma_{S^c S} Sigma_{SS}^{-1} m_S) = q_S - r_S.
    """
    # 1a. Exact algebraic identity for J_a(A, B) = p ||A+B||^2 + (1-p) ||-A+B||^2
    #     = (1 - beta_p^2) ||A||^2 + ||B - beta_p A||^2 with beta_p = 1 - 2p.
    for p in [Fraction(1, 5), Fraction(1, 3), Fraction(2, 5), Fraction(1, 10), Fraction(49, 100)]:
        beta_p = 1 - 2 * p
        V.check(0 < beta_p < 1, f"Thm1: 0 < beta_p < 1 for p={p}")
        V.check(1 - beta_p**2 == 4 * p * (1 - p), f"Thm1: 1 - beta_p^2 = 4p(1-p) for p={p}")
        for A, B in [
            ([Fraction(3), Fraction(-2), Fraction(5, 2)], [Fraction(1, 2), Fraction(4), Fraction(-1)]),
            ([Fraction(-7, 3), Fraction(1, 4), Fraction(2)], [Fraction(5, 3), Fraction(-3, 2), Fraction(7, 5)]),
        ]:
            lhs = p * sum((a + b)**2 for a, b in zip(A, B)) + (1 - p) * sum((-a + b)**2 for a, b in zip(A, B))
            rhs = (1 - beta_p**2) * sum(a**2 for a in A) + sum((b - beta_p * a)**2 for a, b in zip(A, B))
            V.check(lhs == rhs, f"Thm1: exact even-odd square completion p={p}")
            # Also check the exact B-norm bound: ||B||^2 <= (2 / (1 - beta_p^2)) * J_a
            # Wait: let's verify exact Cauchy-Schwarz bound:
            #   J_a = (1 - beta_p^2)||A||^2 + ||B - beta_p A||^2
            #   ||B||^2 = ||(B - beta_p A) + beta_p A||^2 <= (1 + c)||B - beta_p A||^2 + (1 + 1/c) beta_p^2 ||A||^2.
            #   Optimal c = beta_p^2 / (1 - beta_p^2) gives:
            #     1 + c = 1 / (1 - beta_p^2),  (1 + 1/c) beta_p^2 = 1.
            #   So ||B||^2 <= (1 / (1 - beta_p^2)) * J_a  (EXACT SHARP CONSTANT 1/(1 - beta_p^2)!!).
            normB2 = sum(b**2 for b in B)
            V.check(normB2 <= rhs / (1 - beta_p**2), f"Thm1: sharp ||B||^2 <= J_a/(1-beta_p^2) p={p}")

    # 1b. Exact block-matrix Schur-complement identity for tower property on multiple SPD matrices
    test_cases = [
        (equicorr_matrix(3, Fraction(-3, 8)), [Fraction(1), Fraction(1), Fraction(1)], 2),
        (equicorr_matrix(4, Fraction(-1, 4)), [Fraction(21, 20), Fraction(1), Fraction(1), Fraction(1)], 2),
        ([[Fraction(2), Fraction(-1), Fraction(-1)],
          [Fraction(-1), Fraction(2), Fraction(-1)],
          [Fraction(-1), Fraction(-1), Fraction(3)]],
         [Fraction(1), Fraction(2), Fraction(1, 20)], 2),
        ([[Fraction(1), Fraction(1, 4), Fraction(0), Fraction(0)],
          [Fraction(1, 4), Fraction(1), Fraction(1, 4), Fraction(0)],
          [Fraction(0), Fraction(1, 4), Fraction(1), Fraction(1, 4)],
          [Fraction(0), Fraction(0), Fraction(1, 4), Fraction(1)]],
         [Fraction(1), Fraction(1), Fraction(1), Fraction(1)], 2),
    ]
    for idx, (Sigma, m, k) in enumerate(test_cases):
        N = len(m)
        V.check(is_spd_exact(Sigma), f"Thm1: Sigma[{idx}] SPD")
        Sinv = inv_exact(Sigma)
        q = mat_vec(Sinv, m)
        V.check(all(q[i] * m[i] > 0 for i in range(N)), f"Thm1: positive alignment case {idx}")
        for S in combinations(range(N), k):
            Sc = [i for i in range(N) if i not in S]
            SigSS = [[Sigma[i][j] for j in S] for i in S]
            SigSS_inv = inv_exact(SigSS)
            mS = [m[i] for i in S]
            mSc = [m[i] for i in Sc]
            rS = mat_vec(SigSS_inv, mS)
            qS = [q[i] for i in S]
            # Check (Sigma^{-1})_{S Sc} (m_{Sc} - Sigma_{Sc S} Sigma_{SS}^{-1} m_S) == q_S - r_S
            SigScS = [[Sigma[i][j] for j in S] for i in Sc]
            diff_m = [mSc[a] - sum(SigScS[a][b] * rS[b] for b in range(k)) for a in range(len(Sc))]
            lhs_vec = [sum(Sinv[S[a]][Sc[b]] * diff_m[b] for b in range(len(Sc))) for a in range(k)]
            rhs_vec = [qS[a] - rS[a] for a in range(k)]
            V.check(lhs_vec == rhs_vec, f"Thm1: block-inverse identity case {idx} S={S}")
            # Check Schur complement nonnegativity: q^T m - r_S^T m_S >= 0
            qm_tot = dot(q, m)
            rm_S = dot(rS, mS)
            V.check(qm_tot >= rm_S, f"Thm1: q^T m >= r_S^T m_S case {idx} S={S}")


def verify_thm2_exact_fm_witnesses(V):
    """
    Theorem 2: Exact large-deviation rate c_ridge(k, rho) = k / (2(1 + (k-1)rho)),
    Lipschitz headroom of U^{marg}_{a,k}, Gaussian completion-of-square identity gamma_S * sigma_T^2 = k,
    and unconditional native-well domination failure for the exact minimizer U^{FM}_{a,2}
    at N=3, N=4 (with exact odd-potential cancellation), and N=5.
    """
    # 2a. Exact equicorrelated inverse, Lipschitz headroom, and Gaussian completion identity
    for N, k, rho in [
        (3, 2, Fraction(-19, 40)),
        (3, 2, Fraction(-3, 8)),
        (4, 2, Fraction(-3, 10)),
        (4, 2, Fraction(-5, 16)),
        (4, 3, Fraction(-3, 10)),
        (5, 2, Fraction(-11, 48)),
        (5, 4, Fraction(-1, 5)),
    ]:
        Sigma = equicorr_matrix(N, rho)
        Sinv = equicorr_inv(N, rho)
        V.check(is_spd_exact(Sigma), f"Thm2a: equicorr SPD N={N}, rho={rho}")
        # Verify Sigma * Sinv == I_N
        prod_mat = [[sum(Sigma[i][r] * Sinv[r][j] for r in range(N)) for j in range(N)] for i in range(N)]
        I_N = [[Fraction(1 if i == j else 0) for j in range(N)] for i in range(N)]
        V.check(prod_mat == I_N, f"Thm2a: exact inverse N={N}, rho={rho}")
        q0 = Fraction(1) / (1 + (N - 1) * rho)
        V.check(q0 > 0, f"Thm2a: q0 > 0 N={N}, rho={rho}")
        # Lipschitz headroom of U^{marg}_{a,k}: c_eq = 1 / C(N-1, k-1) <= 1/2 < 4
        c_eq = Fraction(1, comb(N - 1, k - 1))
        V.check(c_eq <= Fraction(1, 2) and c_eq < Fraction(4), f"Thm2a: Lip headroom N={N}, k={k}")
        # Gaussian completion identity: gamma_S * sigma_T^2 == k
        gamma_S = Fraction(1) / (1 + (k - 1) * rho)
        sigma_T2 = k * (1 + (k - 1) * rho)
        V.check(gamma_S * sigma_T2 == k, f"Thm2a: gamma_S * sigma_T^2 = k N={N}, k={k}, rho={rho}")
        # Exact rate c_ridge = k^2 / (2 sigma_T^2) = k / (2(1+(k-1)rho))
        c_ridge = Fraction(k * k, 2) / sigma_T2
        V.check(c_ridge == Fraction(k, 2) / (1 + (k - 1) * rho), f"Thm2a: c_ridge formula N={N}, k={k}")
        # Origin lies on boundary of E_+: I_S(0) = 1/2 * 1_k^T Sigma_{SS}^{-1} 1_k == c_ridge
        I_S_origin = Fraction(1, 2) * k * gamma_S
        V.check(I_S_origin == c_ridge, f"Thm2a: I_S(0) == c_ridge N={N}, k={k}, rho={rho}")

    # 2b. Unconditional native-well domination failure witnesses for exact U^{FM}_{a,2}
    witnesses = [
        (3, Fraction(-19, 40), Fraction(4, 5)),
        (4, Fraction(-3, 10), Fraction(11, 20)),
        (4, Fraction(-7, 24), Fraction(3, 5)),
        (4, Fraction(-5, 16), Fraction(11, 20)),
        (5, Fraction(-11, 48), Fraction(9, 20)),
    ]
    for N, rho, t in witnesses:
        Sigma = equicorr_matrix(N, rho)
        Sinv = equicorr_inv(N, rho)
        q0 = Fraction(1) / (1 + (N - 1) * rho)
        m = [Fraction(1)] * N
        q = [q0] * N
        E_nat = Fraction(-1, 2) * dot(q, m)
        c_ridge = Fraction(1) / (1 + rho)
        # Boundary mixed-sign point y_t = ((N-1)t, -t, ..., -t)
        y_t = [(N - 1) * t] + [-t] * (N - 1)
        V.check(dot(q, y_t) == 0, f"Thm2b: y_t on boundary dA=dB N={N}, rho={rho}, t={t}")
        # Exact quadratic energy 1/2 y_t^T Sigma^{-1} y_t
        quad_yt = Fraction(1, 2) * dot(y_t, mat_vec(Sinv, y_t))
        # Check every pair (i, j) lies strictly inside E_+ or E_-
        Sig12_inv = equicorr_inv(2, rho)
        v_sum = Fraction(0)
        n_pos, n_neg = 0, 0
        for i, j in combinations(range(N), 2):
            s_ij = y_t[i] + y_t[j]
            V.check(s_ij != 0, f"Thm2b: nonzero pair sum N={N}, ({i},{j})")
            if s_ij > 0:
                n_pos += 1
                z = [y_t[i] - 1, y_t[j] - 1]
                I12 = Fraction(1, 2) * dot(z, mat_vec(Sig12_inv, z))
                V.check(I12 < c_ridge, f"Thm2b: pos pair ({i},{j}) in E_+ N={N}, rho={rho}, t={t}")
                v_sum += -Fraction(q0, N - 1) * s_ij
            else:
                n_neg += 1
                z = [y_t[i] + 1, y_t[j] + 1]
                I12 = Fraction(1, 2) * dot(z, mat_vec(Sig12_inv, z))
                V.check(I12 < c_ridge, f"Thm2b: neg pair ({i},{j}) in E_- N={N}, rho={rho}, t={t}")
                v_sum += Fraction(q0, N - 1) * s_ij
        U_yt = quad_yt + v_sum
        V.check(U_yt < E_nat, f"Thm2b: U(y_t)={U_yt} < E_nat={E_nat} N={N}, rho={rho}, t={t}")
        if N == 4:
            # Exact odd-potential cancellation at y_t: 3 pairs in E_+ and 3 pairs in E_-!
            V.check(n_pos == 3 and n_neg == 3, f"Thm2b: balanced 3+ / 3- pairs at N=4, rho={rho}, t={t}")


def analyze_umarg_all_sign_patterns(Sigma, m, k):
    """Exact rational enumeration of all 2^{C(N,k)} sign patterns for U^{marg}_{a,k}."""
    N = len(m)
    Sinv = inv_exact(Sigma)
    q = mat_vec(Sinv, m)
    subsets = list(combinations(range(N), k))
    c_eq = Fraction(1, comb(N - 1, k - 1))
    deltas = []
    for S in subsets:
        vS = sum(q[S[a]] * Sigma[S[a]][S[b]] * q[S[b]] for a in range(k) for b in range(k))
        qmS = sum(q[S[a]] * m[S[a]] for a in range(k))
        deltas.append(c_eq * vS / qmS)
    wells = []
    for sig in product([-1, 1], repeat=len(subsets)):
        g = [Fraction(0)] * N
        for sv, S in zip(sig, subsets):
            for i in S:
                g[i] += c_eq * sv * q[i]
        xs = mat_vec(Sigma, g)
        if all(sv * sum(q[i] * xs[i] for i in S) > 0 for sv, S in zip(sig, subsets)):
            E = Fraction(-1, 2) * dot(g, xs)
            qx = dot(q, xs)
            gap = sum(sv * d for sv, d in zip(sig, deltas))
            wells.append((E, qx, gap, sig, xs))
    wells.sort(key=lambda w: w[0])
    E_nat = Fraction(-1, 2) * dot(q, m)
    return q, deltas, wells, E_nat


def verify_thm3_umarg_counterexamples(V):
    """
    Theorem 3: Exact rational disproof of U^{marg}_{a,2} under q_i m_i > 0:
      3A: N=4, k=2, rho=-1/4 equicorrelated zero-gap collapse (ratio -> 0)
          and perturbed m=(21/20, 1, 1, 1) strict interior negative gap (-12383/208100).
      3B: N=3, k=2 anisotropic SPD strict sign-inversion (ratio -> -606968890053/1038087544820 < 0).
    """
    # 3A(i): N=4, k=2, rho=-1/4, m=(1,1,1,1)
    Sig4 = equicorr_matrix(4, Fraction(-1, 4))
    m4 = [Fraction(1)] * 4
    V.check(is_spd_exact(Sig4), "Thm3A(i): Sig4 SPD")
    q4, d4, w4, Enat4 = analyze_umarg_all_sign_patterns(Sig4, m4, 2)
    V.check(all(q4[i] * m4[i] > 0 for i in range(4)), "Thm3A(i): positive alignment")
    V.check(q4 == [Fraction(4)] * 4, "Thm3A(i): q = (4,4,4,4)")
    V.check(d4 == [Fraction(1)] * 6, "Thm3A(i): all delta_S = 1, R_ridge = 6")
    V.check(len(w4) == 46, "Thm3A(i): 46 self-consistent wells out of 64")
    minE4 = w4[0][0]
    dom4 = [w for w in w4 if w[0] == minE4]
    V.check(minE4 == Fraction(-40, 3) and Enat4 == Fraction(-8), "Thm3A(i): minE = -40/3 < Enat = -8")
    V.check(len(dom4) == 8, "Thm3A(i): exactly 8 dominant wells")
    V.check(all(w[1] == 0 and w[2] == 0 for w in dom4), "Thm3A(i): all 8 dominant wells have q.x = 0 and gap = 0")

    # 3A(ii): Perturbed N=4, k=2, rho=-1/4, m=(21/20, 1, 1, 1)
    m4p = [Fraction(21, 20), Fraction(1), Fraction(1), Fraction(1)]
    q4p, d4p, w4p, Enat4p = analyze_umarg_all_sign_patterns(Sig4, m4p, 2)
    V.check(all(q4p[i] * m4p[i] > 0 for i in range(4)), "Thm3A(ii): positive alignment")
    minE4p = w4p[0][0]
    dom4p_A = [w for w in w4p if w[0] == minE4p and w[1] > 0]
    dom4p_B = [w for w in w4p if w[0] == minE4p and w[1] < 0]
    V.check(len(dom4p_A) == 1 and len(dom4p_B) == 1, "Thm3A(ii): unique dominant well in A and B")
    V.check(minE4p == Fraction(-103531, 7500) and minE4p < Enat4p, "Thm3A(ii): strictly dominates native wells")
    V.check(dom4p_A[0][1] == Fraction(61, 250) and dom4p_A[0][1] > 0, "Thm3A(ii): strictly inside A")
    V.check(dom4p_A[0][2] == Fraction(-12383, 208100) and dom4p_A[0][2] < 0, "Thm3A(ii): strictly negative gap ratio")

    # 3B: N=3, k=2 anisotropic SPD strict sign-inversion
    Sig3 = [
        [Fraction(2), Fraction(-1), Fraction(-1)],
        [Fraction(-1), Fraction(2), Fraction(-1)],
        [Fraction(-1), Fraction(-1), Fraction(3)],
    ]
    m3 = [Fraction(1), Fraction(2), Fraction(1, 20)]
    V.check(is_spd_exact(Sig3), "Thm3B: Sig3 SPD (minors 2, 3, 3)")
    V.check(det_exact(Sig3) == Fraction(3), "Thm3B: det(Sig3) == 3")
    q3, d3, w3, Enat3 = analyze_umarg_all_sign_patterns(Sig3, m3, 2)
    V.check(q3 == [Fraction(263, 60), Fraction(283, 60), Fraction(61, 20)], "Thm3B: exact q3")
    V.check(all(q3[i] * m3[i] > 0 for i in range(3)), "Thm3B: positive alignment (all m_i > 0, q_i > 0)")
    minE3 = w3[0][0]
    dom3_A = [w for w in w3 if w[0] == minE3 and w[1] > 0]
    dom3_B = [w for w in w3 if w[0] == minE3 and w[1] < 0]
    V.check(len(dom3_A) == 1 and len(dom3_B) == 1, "Thm3B: unique dominant well in A and B")
    V.check(minE3 == Fraction(-80089, 3600) and Enat3 == Fraction(-16763, 2400) and minE3 < Enat3,
            "Thm3B: strictly dominates native wells")
    V.check(dom3_A[0][1] == Fraction(283, 30) and dom3_A[0][1] > 0, "Thm3B: strictly inside A")
    V.check(dom3_A[0][2] == Fraction(-606968890053, 1038087544820) and dom3_A[0][2] < 0,
            "Thm3B: exact strictly negative gap ratio")
    # Also verify Lipschitz cap headroom of U^{marg}_{a,2} (c_eq = 1/2 < 4)
    V.check(Fraction(1, 2) < Fraction(4), "Thm3B: U^{marg}_{a,2} strictly inside V_2(a)")


def verify_thm4_signed_vs_nonneg_ridge(V):
    """
    Theorem 4: Exact signed- vs nonnegative-weight dichotomy for R_ridge:
      - Nonnegative c_S >= 0 with sum_{S ni i} c_S = 1: strictly R_ridge > 1 via vector Titu's lemma.
      - Signed c_S in R with sum_{S ni i} c_S = 1 (N=4, k=2): generically inf R_ridge = -infty via 4-cycle nullspace.
    """
    Sig_tri = [
        [Fraction(1), Fraction(1, 4), Fraction(0), Fraction(0)],
        [Fraction(1, 4), Fraction(1), Fraction(1, 4), Fraction(0)],
        [Fraction(0), Fraction(1, 4), Fraction(1), Fraction(1, 4)],
        [Fraction(0), Fraction(0), Fraction(1, 4), Fraction(1)],
    ]
    m_tri = [Fraction(1)] * 4
    V.check(is_spd_exact(Sig_tri), "Thm4: tridiagonal Sigma SPD")
    q_tri = [Fraction(16, 19), Fraction(12, 19), Fraction(12, 19), Fraction(16, 19)]
    V.check(mat_vec(Sig_tri, q_tri) == m_tri, "Thm4: exact q_tri = Sigma^{-1} m")
    V.check(all(q_tri[i] * m_tri[i] > 0 for i in range(4)), "Thm4: positive alignment")

    subsets = list(combinations(range(4), 2))
    # Ratios r_S = (q_S^T Sigma_{SS} q_S) / (q_S^T m_S)
    ratios = []
    for S in subsets:
        vS = sum(q_tri[S[a]] * Sig_tri[S[a]][S[b]] * q_tri[S[b]] for a in range(2) for b in range(2))
        qmS = sum(q_tri[S[a]] * m_tri[S[a]] for a in range(2))
        ratios.append(vS / qmS)
    V.check(ratios == [Fraction(124, 133), Fraction(100, 133), Fraction(16, 19),
                       Fraction(15, 19), Fraction(100, 133), Fraction(124, 133)],
            "Thm4: exact pair ratios r_S")

    # 4-cycle nullspace vectors d^(1), d^(2)
    d1 = [Fraction(1), Fraction(-1), Fraction(0), Fraction(0), Fraction(-1), Fraction(1)]
    d2 = [Fraction(1), Fraction(0), Fraction(-1), Fraction(-1), Fraction(0), Fraction(1)]
    for name, dv in [("d1", d1), ("d2", d2)]:
        for i in range(4):
            s_i = sum(dv[idx] for idx, S in enumerate(subsets) if i in S)
            V.check(s_i == 0, f"Thm4: {name} in nullspace at vertex {i}")

    # Directional derivative along d1 is 48/133 != 0 => inf R_ridge = -infty
    slope_d1 = dot(d1, ratios)
    V.check(slope_d1 == Fraction(48, 133) and slope_d1 != 0, "Thm4: nonzero 4-cycle slope 48/133")

    # Equal nonnegative weights c_eq = (1/3, ..., 1/3) satisfy R_ridge > 1
    c_eq = [Fraction(1, 3)] * 6
    R_eq = dot(c_eq, ratios)
    V.check(R_eq == Fraction(665, 399) and R_eq > 1, "Thm4: equal-weight R_ridge = 5/3 > 1")

    # Explicit signed weight c = c_eq - 10 * d1 satisfies sum_{S ni i} c_S = 1 and R_ridge < -1 < 0 < 1
    c_signed = [c_eq[idx] - 10 * d1[idx] for idx in range(6)]
    for i in range(4):
        V.check(sum(c_signed[idx] for idx, S in enumerate(subsets) if i in S) == 1,
                f"Thm4: signed c satisfies constraint at vertex {i}")
    R_signed = dot(c_signed, ratios)
    V.check(R_signed == Fraction(5, 3) - Fraction(480, 133) and R_signed < -1,
            "Thm4: explicit signed weight achieves R_ridge = -775/399 < -1")

    # Verify Titu's strict inequality R_ridge > 1 on all 3 extreme nonnegative vertices of the Birkhoff-like polytope
    # (the three perfect matchings: {(0,1),(2,3)}, {(0,2),(1,3)}, {(0,3),(1,2)})
    matchings = [
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(1), Fraction(0), Fraction(0)],
    ]
    for idx, cm in enumerate(matchings):
        for i in range(4):
            V.check(sum(cm[j] for j, S in enumerate(subsets) if i in S) == 1,
                    f"Thm4: matching {idx} satisfies constraint at vertex {i}")
        V.check(dot(cm, ratios) > 1, f"Thm4: matching {idx} has R_ridge > 1 (vector Titu)")


def verify_negative_controls(V):
    """
    Adversarial negative controls: mutated / invalid witnesses MUST be rejected!
    """
    # NC1: Non-SPD equicorrelated matrix at rho = -1/3 for N=4 (singular!)
    V.neg_check(not is_spd_exact(equicorr_matrix(4, Fraction(-1, 3))),
                "NC1: reject singular equicorr N=4 rho=-1/3")

    # NC2: Non-SPD equicorrelated matrix at rho = -2/5 for N=4 (indefinite!)
    V.neg_check(not is_spd_exact(equicorr_matrix(4, Fraction(-2, 5))),
                "NC2: reject indefinite equicorr N=4 rho=-2/5")

    # NC3: Positive alignment violation (proposer's frustrated counterexample q_2 m_2 < 0)
    Sig_frust = [
        [Fraction(1), Fraction(3, 5), Fraction(3, 5)],
        [Fraction(3, 5), Fraction(1), Fraction(0)],
        [Fraction(3, 5), Fraction(0), Fraction(1)],
    ]
    m_frust = [Fraction(2, 5), Fraction(1, 10), Fraction(1, 10)]
    q_frust = mat_vec(inv_exact(Sig_frust), m_frust)
    V.neg_check(not all(q_frust[i] * m_frust[i] > 0 for i in range(3)),
                "NC3: reject frustrated non-positively-aligned (q2 m2 < 0)")

    # NC4: Theorem 2B witness at N=4, rho=-1/4, t=1 fails I_pos < c_ridge (outside E_+)!
    rho4 = Fraction(-1, 4)
    c_r4 = Fraction(1) / (1 + rho4)
    S12_inv4 = equicorr_inv(2, rho4)
    z_out = [Fraction(3) - 1, Fraction(-1) - 1]
    I_out = Fraction(1, 2) * dot(z_out, mat_vec(S12_inv4, z_out))
    V.neg_check(not (I_out < c_r4), "NC4: reject N=4 rho=-1/4 t=1 (outside E_+)")

    # NC5: Theorem 2B witness at N=3, rho=-9/20, t=4/5 fails U(y_t) < E_nat!
    rho3 = Fraction(-9, 20)
    q0_3 = Fraction(1) / (1 + 2 * rho3)
    t3 = Fraction(4, 5)
    U_yt3 = Fraction(3) * t3**2 / (1 - rho3) - 2 * q0_3 * t3
    Enat3 = Fraction(-3, 2) * q0_3
    V.neg_check(not (U_yt3 < Enat3), "NC5: reject N=3 rho=-9/20 t=4/5 (does not beat E_nat)")

    # NC6: Theorem 2B witness at N=5, rho=-9/40, t=1/2 fails I_pos < c_ridge!
    rho5 = Fraction(-9, 40)
    c_r5 = Fraction(1) / (1 + rho5)
    S12_inv5 = equicorr_inv(2, rho5)
    z5 = [4 * Fraction(1, 2) - 1, -Fraction(1, 2) - 1]
    I5 = Fraction(1, 2) * dot(z5, mat_vec(S12_inv5, z5))
    V.neg_check(not (I5 < c_r5), "NC6: reject N=5 rho=-9/40 t=1/2 (outside E_+)")

    # NC7: Diagonal Sigma has equal matching sums => signed R_ridge is constant (cannot go to -infty)!
    Sig_diag = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    m_diag = [Fraction(1), Fraction(1), Fraction(1), Fraction(2)]
    subsets = list(combinations(range(4), 2))
    r_diag = [Fraction(1)] * 6
    d1 = [Fraction(1), Fraction(-1), Fraction(0), Fraction(0), Fraction(-1), Fraction(1)]
    V.neg_check(dot(d1, r_diag) == 0, "NC7: reject diagonal Sigma for signed-weight unboundedness (slope=0)")

    # NC8: Invalid signed weight violating sum_{S ni i} c_S = 1
    c_bad = [Fraction(1, 2)] * 6
    V.neg_check(sum(c_bad[idx] for idx, S in enumerate(subsets) if 0 in S) != 1,
                "NC8: reject weights violating sum_{S ni i} c_S = 1")

    # NC9: False claim that equicorrelated N=3, rho=-3/8 gives negative U^{marg} gap (it is +5/4 > 1!)
    Sig3eq = equicorr_matrix(3, Fraction(-3, 8))
    _, _, w3eq, _ = analyze_umarg_all_sign_patterns(Sig3eq, [Fraction(1)] * 3, 2)
    dom3eq_A = [w for w in w3eq if w[0] == w3eq[0][0] and w[1] > 0]
    V.neg_check(not (dom3eq_A[0][2] < 1) and dom3eq_A[0][2] == Fraction(5, 4),
                "NC9: reject claim that N=3 rho=-3/8 U^{marg} has gap < 1 (exact = 5/4)")

    # NC10: False claim that ||B||^2 <= J_a (without the 1/(1-beta_p^2) factor)
    p_nc = Fraction(1, 10)
    bp = 1 - 2 * p_nc  # 4/5
    A_nc = [Fraction(1)]
    B_nc = [bp]        # B = beta_p A => J_a = (1 - bp^2) = 9/25 < bp^2 = 16/25 = ||B||^2!
    J_nc = (1 - bp**2) * A_nc[0]**2 + (B_nc[0] - bp * A_nc[0])**2
    V.neg_check(not (B_nc[0]**2 <= J_nc), "NC10: reject unscaled ||B||^2 <= J_a (needs 1/(1-beta_p^2))")


def verify_revision2_projected_rigidity(V):
    """
    Revision 2: the origin of R^N is outside the slightly enlarged full ellipsoids,
    while the projected origin has explicit lifts into both of them.
    Finite differences illustrate the descending mixed-derivative induction.
    """
    def rate(y, sigma, N, rho):
        z = [Fraction(v) - sigma for v in y]
        return Fraction(1, 2) * dot(z, mat_vec(equicorr_inv(N, rho), z))

    def c(d, rho):
        return Fraction(d, 2) / (1 + (d - 1) * rho)

    def lift(N, S, rho, sigma):
        k = len(S)
        gamma = 1 / (1 + (k - 1) * rho)
        return [Fraction(0) if i in S else sigma * (1 - k * gamma * rho) for i in range(N)]

    def origin_inside(N, k, rho, sigma, eta):
        return rate([0] * N, sigma, N, rho) < c(k, rho) + eta

    def mixed(fn, y, A, step=Fraction(1, 3)):
        A = list(A)
        total = Fraction(0)
        for mask in range(1 << len(A)):
            z = [Fraction(v) for v in y]
            sign = 1
            for bit, i in enumerate(A):
                if (mask >> bit) & 1:
                    z[i] += step
                else:
                    sign = -sign
            total += sign * fn(z)
        return total

    for N in range(3, 7):
        rhos = [Fraction(-1, 2 * (N - 1)), Fraction(-1, N), Fraction(0), Fraction(1, 3), Fraction(3, 4)]
        for k in range(2, N):
            ok_gap = True
            ok_lift = True
            Sig = {}
            for rho in rhos:
                Sig[rho] = equicorr_matrix(N, rho)
                gap = c(N, rho) - c(k, rho)
                ok_gap = ok_gap and is_spd_exact(Sig[rho]) and gap > 0
                for d in range(1, N):
                    diff = (1 - rho) / (2 * (1 + d * rho) * (1 + (d - 1) * rho))
                    ok_gap = ok_gap and c(d + 1, rho) - c(d, rho) == diff and diff > 0
                for sigma in [1, -1]:
                    zero = [Fraction(0)] * N
                    ok_gap = ok_gap and rate(zero, sigma, N, rho) == c(N, rho)
                    ok_gap = ok_gap and rate(zero[:k], sigma, k, rho) == c(k, rho)
                    for S in combinations(range(N), k):
                        y = lift(N, S, rho, sigma)
                        r = [(-sigma / (1 + (k - 1) * rho)) if i in S else Fraction(0) for i in range(N)]
                        z = [y[i] - sigma for i in range(N)]
                        ok_lift = ok_lift and all(y[i] == 0 for i in S)
                        ok_lift = ok_lift and mat_vec(Sig[rho], r) == z
                        val = rate(y, sigma, N, rho)
                        ok_lift = ok_lift and val == c(k, rho) and val < c(k, rho) + gap / 2
            V.check(bool(ok_gap), f"Rev2: full origin rate c_N > c_k and successive gaps N={N}, k={k}")
            V.check(bool(ok_lift), f"Rev2: explicit lifts of projected origin N={N}, k={k}")

            ok_ind = True
            rho = Fraction(-1, 2 * (N - 1))
            q0 = 1 / (1 + (N - 1) * rho)
            y = lift(N, tuple(range(k)), rho, 1)
            hs = Fraction(1, 3)
            for sigma in [1, -1]:
                alpha = -sigma * q0 / comb(N - 1, k - 1)
                def w(z, alpha=alpha, k=k):
                    return alpha * sum(z, Fraction(0)) + 5
                def F_of(fn):
                    return lambda yy: sum((fn([yy[i] for i in S]) for S in combinations(range(N), k)), Fraction(0))
                F = F_of(w)
                ok_ind = ok_ind and mixed(F, y, [0]) == -sigma * q0 * hs
                for i in range(k):
                    ok_ind = ok_ind and mixed(w, y[:k], [i]) == alpha * hs
            # General symmetric test function: check the counting identity for every order.
            def wt(z):
                out = Fraction(0)
                for i in range(len(z)):
                    out += z[i]**3 + 2 * z[i]
                for i, j in combinations(range(len(z)), 2):
                    out += (z[i] * z[j])**2 + z[i] * z[j]
                prod = Fraction(1)
                for v in z:
                    prod *= v
                return out + prod
            Ft = lambda yy: sum((wt([yy[i] for i in S]) for S in combinations(range(N), k)), Fraction(0))
            yt = [Fraction(i - 1, i + 1) for i in range(N)]
            for m in range(1, k + 1):
                R = tuple(range(N - m, N))
                supers = [S for S in combinations(range(N), k) if all(i in S for i in R)]
                ok_ind = ok_ind and len(supers) == comb(N - m, k - m)
                lhs = mixed(Ft, yt, R)
                rhs = sum((mixed(lambda yy, S=S: wt([yy[i] for i in S]), yt, R) for S in supers), Fraction(0))
                ok_ind = ok_ind and lhs == rhs
            V.check(bool(ok_ind), f"Rev2: mixed differences, gradients and superset counts N={N}, k={k}")

    # N = 4, k = 3: compare the two limiting gradients and check the descending count
    # on a symmetric sum of lower-order terms plus a linear term.
    N, k, rho = 4, 3, Fraction(-1, 4)
    q0 = 1 / (1 + (N - 1) * rho)
    y0 = lift(N, (0, 1, 2), rho, 1)
    gp = -q0 / comb(N - 1, k - 1)
    gm = +q0 / comb(N - 1, k - 1)
    V.check(gp == Fraction(-4, 3) and gm == Fraction(4, 3) and gm - gp == Fraction(8, 3),
            "Rev2: opposite gradients at projected origin N=4, k=3, rho=-1/4")

    # Lower-order symmetric term: each pair lies in N-2 = 2 triples.
    # Its second mixed difference over R depends only on the coordinates in R,
    # and the total second mixed difference is C(4-2, 3-2) = 2 times each contribution.
    def lower(z):
        return sum((z[i]**2 * z[j]**2 for i, j in combinations(range(len(z)), 2)), Fraction(0))
    def term(S):
        return lambda yy: lower([yy[i] for i in S])
    def total(yy):
        return sum((term(S)(yy) for S in combinations(range(N), k)), Fraction(0))
    ya = [Fraction(1, 2), Fraction(-2, 3), Fraction(3, 4), Fraction(5, 6)]
    yb = [Fraction(1, 2), Fraction(-2, 3), Fraction(-7, 5), Fraction(2)]
    vals = [mixed(term(S), yy, [0, 1]) for S in [(0, 1, 2), (0, 1, 3)] for yy in [ya, yb]]
    V.check(len(set(vals)) == 1 and vals[0] != 0 and mixed(total, ya, [0, 1]) == 2 * vals[0]
            and mixed(total, ya, [0, 1, 2]) == 0,
            "Rev2: descending mixed difference depends only on R and has multiplicity C(N-m,k-m)")

    # Negative controls rejecting the superseded lower-bound step.
    cases = []
    for NN in range(3, 7):
        for kk in range(2, NN):
            for rr in [Fraction(-1, 2 * (NN - 1)), Fraction(0), Fraction(1, 3)]:
                cases.append((NN, kk, rr))
    V.neg_check(all(not origin_inside(NN, kk, rr, sg, (c(NN, rr) - c(kk, rr)) / 2)
                    for NN, kk, rr in cases for sg in [1, -1]),
                "NC11: reject superseded claim that the origin cube (-delta,delta)^N lies in the enlarged ellipsoids")
    V.neg_check(all(rate([0] * NN, sg, NN, rr) != c(kk, rr) for NN, kk, rr in cases for sg in [1, -1]),
                "NC12: reject identifying the full origin rate I_N(0) with the projected rate I_k(0)")
    V.neg_check(not origin_inside(N, k, rho, 1, c(N, rho) - c(k, rho)),
                "NC13: reject origin membership at the boundary threshold eta = c_N - c_k")
    V.neg_check(not (rate(y0, 1, N, rho) < c(k, rho)),
                "NC14: reject strict membership of the origin lift in the unenlarged ellipsoid")
    # A genuine k-body interaction has a nonzero top mixed difference, so it cannot satisfy the lemma.
    def interaction(z):
        out = Fraction(1)
        for v in z:
            out *= v
        return out
    Fint = lambda yy: sum((interaction([yy[i] for i in S]) for S in combinations(range(N), k)), Fraction(0))
    V.neg_check(mixed(Fint, y0, [0, 1, 2]) != 0,
                "NC15: reject a genuine 3-body interaction as a solution with affine total sum")
    V.neg_check(gp != gm,
                "NC16: reject equality of the positive and negative limiting gradients at the projected origin")
    # The uncorrected choice of setting the complementary coordinates to zero is not a minimal lift.
    wrong = [Fraction(0)] * N
    V.neg_check(rate(wrong, 1, N, rho) != c(k, rho) and rate(wrong, 1, N, rho) > rate(y0, 1, N, rho),
                "NC17: reject the zero vector as the minimal lift of the projected origin")


def main():
    V = Verifier()
    verify_thm1_identities(V)
    verify_thm2_exact_fm_witnesses(V)
    verify_thm3_umarg_counterexamples(V)
    verify_thm4_signed_vs_nonneg_ridge(V)
    verify_negative_controls(V)
    verify_revision2_projected_rigidity(V)

    print("PC-91251 Exact Rational Certificate Verification")
    print("================================================")
    print(f"Positive exact rational checks passed: {V.passed}/{V.passed + V.failed}")
    print(f"Adversarial negative controls rejected: {V.neg_passed}/{V.neg_passed + V.neg_failed}")

    if V.failed > 0 or V.neg_failed > 0:
        print("VERDICT: FAILED")
        sys.exit(1)
    print("VERDICT: ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
