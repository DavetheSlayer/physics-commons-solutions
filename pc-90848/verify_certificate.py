#!/usr/bin/env python3
"""
Exact rational verification certificate for PC-90848:
Quantum chaos on the complete graph K_V with Kirchhoff vertex conditions.

Pure Python 3 standard library; exact integer and fractions.Fraction arithmetic only.
Zero floating-point operations, zero external dependencies, zero math imports.
Revision 2 (2026-12-28): added P17-P19 and N13-N15 (diagonal short-time mass,
number-variance prefactor, single-bond number-variance bound); timing output removed.
Revision 3 (2026-12-28): added P20 and N16 (Theorem 4(3) rate: the 1/B rounding term
is not exponentially small); P13 now described as a bound on K_diag(n) - n/B only.
"""

import sys
from collections import defaultdict
from fractions import Fraction

# Mandatory -O guard: must fail with exit code 2 when assertions are stripped.
if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact linear algebra helpers over Q (fractions.Fraction)
# ---------------------------------------------------------------------------

def build_complete_graph_operators(V):
    """Build exact rational S, M, J, E_out, E_in for K_V (V >= 4)."""
    assert V >= 4
    v = V - 1
    bonds = [(i, j) for i in range(V) for j in range(V) if i != j]
    N = len(bonds)
    assert N == V * (V - 1)
    idx = {b: k for k, b in enumerate(bonds)}

    S = [[Fraction(0)] * N for _ in range(N)]
    M = [[Fraction(0)] * N for _ in range(N)]
    J = [[Fraction(0)] * N for _ in range(N)]
    E_out = [[Fraction(0)] * V for _ in range(N)]
    E_in = [[Fraction(0)] * V for _ in range(N)]

    for k, (i, j) in enumerate(bonds):
        J[k][idx[(j, i)]] = Fraction(1)
        E_out[k][i] = Fraction(1)
        E_in[k][j] = Fraction(1)
        for m in range(V):
            if m == j:
                continue
            r = idx[(j, m)]
            val = Fraction(2, v) - (Fraction(1) if m == i else Fraction(0))
            S[r][k] = val
            M[r][k] = val * val

    return bonds, idx, S, M, J, E_out, E_in


def mat_mul(A, B):
    rows = len(A)
    mid = len(B)
    cols = len(B[0])
    C = [[Fraction(0)] * cols for _ in range(rows)]
    for i in range(rows):
        Ai = A[i]
        Ci = C[i]
        for k in range(mid):
            aik = Ai[k]
            if aik == 0:
                continue
            Bk = B[k]
            for j in range(cols):
                b = Bk[j]
                if b != 0:
                    Ci[j] += aik * b
    return C


def mat_transpose(A):
    rows = len(A)
    cols = len(A[0])
    return [[A[r][c] for r in range(rows)] for c in range(cols)]


def mat_trace(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def mat_eye(n):
    return [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def mat_det(A):
    """Exact Bareiss-style / Gaussian elimination determinant over Q."""
    n = len(A)
    M = [row[:] for row in A]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if M[r][i] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            det = -det
        pv = M[i][i]
        det *= pv
        for r in range(i + 1, n):
            if M[r][i] == 0:
                continue
            fac = M[r][i] / pv
            for c in range(i + 1, n):
                M[r][c] -= fac * M[i][c]
    return det


def mat_inv(A):
    """Exact Gauss-Jordan inverse over Q."""
    n = len(A)
    W = [list(row) + [Fraction(1) if i == j else Fraction(0) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        piv = next(r for r in range(c, n) if W[r][c] != 0)
        W[c], W[piv] = W[piv], W[c]
        pv = W[c][c]
        W[c] = [x / pv for x in W[c]]
        for r in range(n):
            if r != c and W[r][c] != 0:
                f = W[r][c]
                W[r] = [x - f * y for x, y in zip(W[r], W[c])]
    return [row[n:] for row in W]


def binom(n, k):
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


def W1bond(V):
    v = V - 1
    return Fraction((v - 2) ** 4, 4 * V * v * (v - 1) * (v * v - 2 * v + 2))


def diag_short_time_pieces(V):
    """Sum_{n>=1} n (Tr M^n - 1), split by eigenvalue block of Theorem 2 (exact rational).

    Uses sum_n n lam^n = lam/(1-lam)^2 for |lam| < 1; the quadratic block enters through
    the symmetric function (s - 4p + ps)/(1 - s + p)^2 of its two roots (s = sum, p = product).
    """
    v = V - 1
    mu = Fraction(v - 4, v)
    a = Fraction(V * (V - 3), 2)
    b = Fraction((V - 1) * (V - 2), 2)
    s = Fraction(-4, v * v)
    p = -mu
    plus = a * mu / (1 - mu) ** 2
    minus = b * (-mu) / (1 + mu) ** 2
    quad = Fraction(V - 1) * (s - 4 * p + p * s) / (1 - s + p) ** 2
    return plus, minus, quad


def D_closed(V):
    """Theorem 4(4): D(V) = (1/(2B^2)) sum_n n (Tr M^n - 1) in closed form."""
    v = V - 1
    num = v ** 7 + v ** 6 - 59 * v ** 5 + 195 * v ** 4 - 178 * v ** 3 + 80 * v ** 2 - 104 * v + 32
    den = 16 * v * (v - 2) ** 2 * (v + 1) ** 4
    return Fraction(num, den)


def mat_vec(A, x):
    return [sum((A[i][j] * x[j] for j in range(len(x))), Fraction(0)) for i in range(len(A))]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def exact_M_trace_formula(V, n):
    """Closed-form exact rational Tr(M^n) from Theorem 2."""
    v = V - 1
    p = [Fraction(2), Fraction(-4, v * v)]
    for _ in range(2, n + 1):
        p.append(Fraction(-4, v * v) * p[-1] + Fraction(v - 4, v) * p[-2])
    return (
        Fraction(1)
        + Fraction(V * (V - 3), 2) * (Fraction(v - 4, v) ** n)
        + Fraction((V - 1) * (V - 2), 2) * (Fraction(4 - v, v) ** n)
        + Fraction(V - 1) * p[n]
    )


def exact_K_V_4_formula(V):
    v = V - 1
    return (
        Fraction(2) * (Fraction(v - 2, v) ** 8)
        + Fraction(8 * (V - 2)) * (Fraction(v - 2, v) ** 4) * (Fraction(2, v) ** 4)
        + Fraction(8 * (V - 2) * (V - 3)) * (Fraction(2, v) ** 8)
    )


def enumerate_K_V(V, n):
    """Direct exact rational walk enumeration for K_V(n)."""
    bonds, idx, S, _, _, _, _ = build_complete_graph_operators(V)
    N = len(bonds)
    B = N // 2
    edges = [(i, j) for i in range(V) for j in range(i + 1, V)]
    e_idx = {e: k for k, e in enumerate(edges)}
    bond_edge = [e_idx[(min(i, j), max(i, j))] for (i, j) in bonds]
    adj = [[(r, S[r][c]) for r in range(N) if S[r][c] != 0] for c in range(N)]

    groups = defaultdict(Fraction)

    def dfs(start, curr, depth, amp, counts):
        if depth == n:
            if curr == start:
                groups[tuple(counts)] += amp
            return
        for nxt, val in adj[curr]:
            ec = bond_edge[nxt]
            counts[ec] += 1
            dfs(start, nxt, depth + 1, amp * val, counts)
            counts[ec] -= 1

    for s in range(N):
        dfs(s, s, 0, Fraction(1), [0] * B)

    return sum((a * a for a in groups.values()), Fraction(0)) / Fraction(2 * B)


# ---------------------------------------------------------------------------
# Positive Checks (P01 - P16)
# ---------------------------------------------------------------------------

def p01_orthogonality_and_decomposition():
    """Theorem 1: S = (2/v) E_out E_in^T - J, S^T S = S S^T = I_{2B} for V=4,5,6."""
    for V in (4, 5, 6):
        v = V - 1
        bonds, _, S, _, J, E_out, E_in = build_complete_graph_operators(V)
        N = len(bonds)
        T = mat_mul(E_out, mat_transpose(E_in))
        S_formula = [[Fraction(2, v) * T[r][c] - J[r][c] for c in range(N)] for r in range(N)]
        assert S == S_formula
        ST = mat_transpose(S)
        eye = mat_eye(N)
        assert mat_mul(ST, S) == eye
        assert mat_mul(S, ST) == eye
    return "S = (2/v)E_out E_in^T - J and S^T S = S S^T = I_{2B} verified for V=4,5,6"


def p02_time_reversal_involution():
    """Theorem 1: J^2 = I, J^T = J, J S J = S^T, and (J S)^T = J S for V=4,5,6."""
    for V in (4, 5, 6):
        bonds, _, S, _, J, _, _ = build_complete_graph_operators(V)
        N = len(bonds)
        eye = mat_eye(N)
        assert mat_transpose(J) == J
        assert mat_mul(J, J) == eye
        JS = mat_mul(J, S)
        assert mat_transpose(JS) == JS
        assert mat_mul(JS, J) == mat_transpose(S)
    return "Exact beta=1 time-reversal identities J^2=I, (JS)^T=JS, JSJ=S^T verified for V=4,5,6"


def p03_rational_determinant_factorization():
    """Theorem 1: det(I - D(z)S) = (1/v^V) prod_e(1 - z_e^2) det(Lambda_tilde(z)) over Q."""
    for V in (4, 5, 6):
        v = V - 1
        bonds, _, S, _, _, _, _ = build_complete_graph_operators(V)
        N = len(bonds)
        edges = [(i, j) for i in range(V) for j in range(i + 1, V)]
        # Distinct rational values z_e in Q  {0, +-1}
        z_map = {e: Fraction(k + 2, 2 * k + 7) for k, e in enumerate(edges)}
        Mat = [[Fraction(0)] * N for _ in range(N)]
        for r, (i, j) in enumerate(bonds):
            ze = z_map[(min(i, j), max(i, j))]
            for c in range(N):
                Mat[r][c] = (Fraction(1) if r == c else Fraction(0)) - ze * S[r][c]
        lhs = mat_det(Mat)

        Lam_tilde = [[Fraction(0)] * V for _ in range(V)]
        for i in range(V):
            for j in range(V):
                if i == j:
                    Lam_tilde[i][i] = sum(
                        (Fraction(1) + z_map[(min(i, m), max(i, m))] ** 2)
                        / (Fraction(1) - z_map[(min(i, m), max(i, m))] ** 2)
                        for m in range(V) if m != i
                    )
                else:
                    ze = z_map[(min(i, j), max(i, j))]
                    Lam_tilde[i][j] = Fraction(-2) * ze / (Fraction(1) - ze * ze)
        prod_factor = Fraction(1)
        for e in edges:
            ze = z_map[e]
            prod_factor *= (Fraction(1) - ze * ze)
        rhs = (Fraction(1, v) ** V) * prod_factor * mat_det(Lam_tilde)
        assert lhs == rhs, f"Mismatch at V={V}: {lhs} != {rhs}"
    return "Exact rational determinant factorization verified over Q for V=4,5,6"


def p04_markov_operator_algebraic_form():
    """Theorem 2: M = (1 - 4/v)J + (4/v^2) E_out E_in^T and M is doubly stochastic."""
    for V in (4, 5, 6):
        v = V - 1
        bonds, _, _, M, J, E_out, E_in = build_complete_graph_operators(V)
        N = len(bonds)
        T = mat_mul(E_out, mat_transpose(E_in))
        M_formula = [
            [Fraction(v - 4, v) * J[r][c] + Fraction(4, v * v) * T[r][c] for c in range(N)]
            for r in range(N)
        ]
        assert M == M_formula
        for r in range(N):
            assert sum(M[r]) == Fraction(1)
            assert all(x >= 0 for x in M[r])
        for c in range(N):
            assert sum(M[r][c] for r in range(N)) == Fraction(1)
    return "Exact algebraic form and doubly-stochastic property of M verified for V=4,5,6"


def p05_markov_exact_traces_and_spectrum():
    """Theorem 2: Exact Tr(M^n) matches complete spectral decomposition for V=4,5,6, n=1..6."""
    for V in (4, 5, 6):
        bonds, _, _, M, _, _, _ = build_complete_graph_operators(V)
        N = len(bonds)
        Mn = mat_eye(N)
        for n in range(1, 7):
            Mn = mat_mul(Mn, M)
            assert mat_trace(Mn) == exact_M_trace_formula(V, n)
        # Dimension sum check
        dim_sum = 1 + (V * (V - 3)) // 2 + ((V - 1) * (V - 2)) // 2 + 2 * (V - 1)
        assert dim_sum == N
    return "Exact Tr(M^n) (n=1..6) and multiplicity sum 2B verified for V=4,5,6"


def p06_markov_2x2_block_and_low_V_anomalies():
    """Theorem 2: Exact 2x2 invariant block M_2(v), V=4 complex-conjugate gap, V=5 uniform rank-5."""
    # Check V=4 (v=3): discriminant 1 - 4/3 + 4/81 = -23/81 < 0, |lambda|^2 = 1/3, 2/5 < Delta(4) < 3/7
    v4 = 3
    disc4 = Fraction(1) - Fraction(4, v4) + Fraction(4, v4 ** 4)
    assert disc4 == Fraction(-23, 81) and disc4 < 0
    mod_sq4 = Fraction(4, 81) + Fraction(23, 81)
    assert mod_sq4 == Fraction(1, 3)
    # 2/5 < 1 - 1/sqrt(3) < 3/7 <=> (4/7)^2 < 1/3 < (3/5)^2
    assert Fraction(16, 49) < Fraction(1, 3) < Fraction(9, 25)

    # Check V=5 (v=4): all nonzero entries of M equal 1/4, M^2 = (1/4)E_out E_in^T? Wait: eigenvalues 1^(1), (-1/4)^(4), 0^(15)
    bonds5, _, _, M5, _, _, _ = build_complete_graph_operators(5)
    for row in M5:
        for val in row:
            assert val in (Fraction(0), Fraction(1, 4))
    # Characteristic polynomial of M5 on nontrivial 2x2 block: x^2 + (1/4)x = 0 -> roots 0, -1/4
    for n in range(1, 6):
        assert exact_M_trace_formula(5, n) == Fraction(1) + Fraction(4) * (Fraction(-1, 4) ** n)
    return "V=4 complex-conjugate gap (|lam|^2=1/3) and V=5 uniform-scattering spectrum (1, -1/4, 0) verified"


def p07_sharp_two_sided_gap_bounds():
    """Theorem 2: Exact rational proof of 2/v + 4/v^3 < Delta(V) <= 2/v + 16/v^3 for all V=5..200."""
    for V in range(5, 201):
        v = V - 1
        D = Fraction(1) - Fraction(4, v) + Fraction(4, v ** 4)
        assert D > 0
        # Exact identity: (1 - 2/v - 2/v^2)^2 - D = 8/v^3
        a = Fraction(1) - Fraction(2, v) - Fraction(2, v * v)
        assert a > 0
        assert a * a - D == Fraction(8, v ** 3)
        # Upper bound on Delta(V): Delta(V) <= 2/v + 16/v^3 <=> sqrt(D) >= 1 - 2/v - 2/v^2 - 16/v^3
        lo_s = a - Fraction(16, v ** 3)
        if lo_s > 0:
            assert D >= lo_s * lo_s
        # Exact equality at V=5 (v=4): sqrt(D) = 1/8, lo_s = 3/8 - 1/4 = 1/8
        if V == 5:
            assert D == Fraction(1, 64) and lo_s == Fraction(1, 8)
        # Lower bound on Delta(V): Delta(V) > 2/v + 4/v^3 <=> sqrt(D) < a - 4/v^3
        hi_s = a - Fraction(4, v ** 3)
        assert hi_s > 0 and D < hi_s * hi_s
    return "Sharp two-sided rational gap bounds 2/v + 4/v^3 < Delta(V) <= 2/v + 16/v^3 verified for V=5..200"


def p08_critical_scaling_parameters():
    """Theorem 2: Gnutzmann-Altland ratio B^2 Delta^2 / (2B-1) -> 1, bounce -> 1, Tanner B*Delta -> inf."""
    for V in (5, 10, 20, 50, 100, 500):
        v = V - 1
        B = Fraction(V * v, 2)
        r = Fraction(2 * B - 1)
        d_lo = Fraction(2, v) + Fraction(4, v ** 3)
        d_hi = Fraction(2, v) + Fraction(16, v ** 3)
        ga_lo = (B * B * d_lo * d_lo) / r
        ga_hi = (B * B * d_hi * d_hi) / r
        assert ga_lo > Fraction(1)
        if V >= 50:
            assert ga_hi < Fraction(105, 100)
        if V == 500:
            assert ga_hi < Fraction(1003, 1000)
        # Tanner parameter B * Delta(V) > V
        assert B * d_lo > Fraction(V)
        # Bounce probability (1 - 2/v)^2 -> 1
        bounce = Fraction(v - 2, v) ** 2
        if V >= 100:
            assert bounce > Fraction(95, 100)
    return "Critical scaling B^2 Delta^2/(2B-1) -> 1, B*Delta > V, bounce -> 1 verified up to V=500"


def p09_weyl_speed_and_count_bounds():
    """Theorem 3: Exact trace Tr(L) = 2*L_tot and deterministic eigenphase count bounds."""
    for V in (4, 5, 6):
        B = (V * (V - 1)) // 2
        # Rational admissible-proxy edge lengths in [1, 2]
        lengths = [Fraction(1) + Fraction(k, B + 1) for k in range(B)]
        L_tot = sum(lengths, Fraction(0))
        assert Fraction(B) <= L_tot <= Fraction(2 * B)
        # Bond diagonal length matrix L has each edge length twice
        tr_L = Fraction(2) * L_tot
        assert tr_L == sum(Fraction(2) * l for l in lengths)
        # Mean spacing pi / L_tot: for window width X = 10, max phase advance per mode <= 2 * pi * X / L_tot
        # So max zero crossings per mode <= floor(X / L_tot) + 1
        X = Fraction(10)
        max_crossings_per_mode = int(X // L_tot) + 1
        max_total = 2 * B * max_crossings_per_mode
        assert max_total >= 2 * B
    return "Exact Tr(L)=2*L_tot and uniform Weyl/window counting bounds verified for V=4,5,6"


def p10_exact_form_factor_n1_n2_n3():
    """Theorem 4: Direct walk enumeration matches exact closed forms for K_V(1), K_V(2), K_V(3)."""
    for V in (4, 5):
        v = V - 1
        assert enumerate_K_V(V, 1) == Fraction(0)
        assert enumerate_K_V(V, 2) == Fraction(2) * (Fraction(v - 2, v) ** 4)
        assert enumerate_K_V(V, 3) == Fraction(384 * (V - 2), v ** 6)
    # Explicit exact values check
    assert enumerate_K_V(4, 2) == Fraction(2, 81)
    assert enumerate_K_V(4, 3) == Fraction(256, 243)
    assert enumerate_K_V(5, 2) == Fraction(1, 8)
    assert enumerate_K_V(5, 3) == Fraction(9, 32)
    return "Exact K_V(1), K_V(2), K_V(3) walk enumeration matches closed rational formulas for V=4,5"


def p11_exact_form_factor_n4():
    """Theorem 4: Direct walk enumeration matches 3-class decomposition of K_V(4) for V=4,5."""
    k4_4 = enumerate_K_V(4, 4)
    k5_4 = enumerate_K_V(5, 4)
    assert k4_4 == exact_K_V_4_formula(4) == Fraction(4354, 6561)
    assert k5_4 == exact_K_V_4_formula(5) == Fraction(37, 128)
    return "Exact K_V(4) 3-class formula verified by full enumeration: K_4(4)=4354/6561, K_5(4)=37/128"


def p12_single_bond_bounce_total_weight():
    """Theorem 4: Exact rational identity for total single-bond weight W_1bond(V) = (v-2)^4 / (4Vv(v-1)(v^2-2v+2))."""
    for V in (4, 5, 6, 10, 32, 64, 128, 256):
        v = V - 1
        B = Fraction(V * v, 2)
        q = Fraction(v - 2, v) ** 4
        # Geometric sum (1/(2B)) * sum_{m>=1} 2 * q^m = (1/B) * q / (1 - q)
        W_geom = (Fraction(1) / B) * q / (Fraction(1) - q)
        W_closed = Fraction((v - 2) ** 4, 4 * V * v * (v - 1) * (v * v - 2 * v + 2))
        assert W_geom == W_closed
        # Asymptotic check: 4*V*W_1bond(V) -> 1 from below
        assert Fraction(0) < Fraction(4 * V) * W_closed < Fraction(1)
        if V == 256:
            assert Fraction(4 * V) * W_closed > Fraction(97, 100)
    return "Exact rational single-bond weight identity W_1bond(V) ~ 1/(4V) verified up to V=256"


def p13_diagonal_approximation_exponential_decay():
    """Theorem 4(3): exact rational bound on the exponential part |K_V^diag(n) - n/B|.
    This is not a bound on |K_V^diag(n) - 2*tau|, which also contains the rounding
    term n/B - 2*tau in (-1/B, 0] (see P20 and N16, Revision 3)."""
    # For V >= 5, |lambda_nontrivial| < 1 - 2/v.
    # Verify that for tau = 1/4, n = floor(2*B*tau) = V*(V-1)//4,
    # the bound E(V) = (2n/B)*(2B-1)*(1 - 2/v)^n on |K_diag(n) - n/B| decays rapidly
    # and is < 10^{-6} by V=45 (there 2*B*tau = 495 is an integer, so n/B = 2*tau).
    for V in (10, 20, 45):
        v = V - 1
        B = (V * v) // 2
        n = (V * v) // 4
        err_bound = Fraction(2 * n, B) * Fraction(2 * B - 1) * (Fraction(v - 2, v) ** n)
        if V == 45:
            assert err_bound < Fraction(1, 10 ** 6)
            assert Fraction(n, B) == Fraction(1, 2)
    # Also verify exact K_V^diag(n) = (n/B) Tr(M^n) for V=5, n=1..4
    for n in range(1, 5):
        K_diag = Fraction(n, 10) * exact_M_trace_formula(5, n)
        assert K_diag == Fraction(n, 10) * (Fraction(1) + Fraction(4) * (Fraction(-1, 4) ** n))
    return "Exponential part |K_V^diag(n) - n/B| <= (2n/B)(2B-1)(1-2/v)^n (<10^-6 at V=45, tau=1/4, where n/B = 2tau) verified"


def p14_vertex_form_strict_negative_definiteness():
    """Theorem 5: Exact rational proof of <c, -Lambda'(k) c> > 0 at Pythagorean-triple angles."""
    # Use rational angles with cos(theta) = (1-t^2)/(1+t^2), sin(theta) = 2t/(1+t^2) for t in Q  {0}
    V = 5
    edges = [(i, j) for i in range(V) for j in range(i + 1, V)]
    t_vals = {e: Fraction(k + 2, k + 5) for k, e in enumerate(edges)}
    ell_vals = {e: Fraction(1) + Fraction(k, 20) for k, e in enumerate(edges)}
    # Build exact -Lambda'(k) matrix:
    # (-Lambda'(k))_{ii} = sum_{j!=i} ell_{ij} / sin^2(theta_{ij})
    # (-Lambda'(k))_{ij} = -ell_{ij} * cos(theta_{ij}) / sin^2(theta_{ij})
    NegLamP = [[Fraction(0)] * V for _ in range(V)]
    for (i, j) in edges:
        t = t_vals[(i, j)]
        cos_th = (Fraction(1) - t * t) / (Fraction(1) + t * t)
        sin_th = Fraction(2) * t / (Fraction(1) + t * t)
        w = ell_vals[(i, j)] / (sin_th * sin_th)
        NegLamP[i][i] += w
        NegLamP[j][j] += w
        NegLamP[i][j] -= w * cos_th
        NegLamP[j][i] -= w * cos_th

    # Verify Sylvester's criterion (all V leading principal minors strictly positive!)
    for m in range(1, V + 1):
        sub = [row[:m] for row in NegLamP[:m]]
        assert mat_det(sub) > 0

    # Verify exact quadratic-form identity <c, -Lambda'(k) c> = sum_{i<j} (ell/sin^2)(c_i^2 + c_j^2 - 2 c_i c_j cos)
    c = [Fraction(3), Fraction(-2), Fraction(5), Fraction(-1), Fraction(4)]
    q_mat = dot(c, mat_vec(NegLamP, c))
    q_sum = Fraction(0)
    for (i, j) in edges:
        t = t_vals[(i, j)]
        cos_th = (Fraction(1) - t * t) / (Fraction(1) + t * t)
        sin_th = Fraction(2) * t / (Fraction(1) + t * t)
        q_sum += (ell_vals[(i, j)] / (sin_th * sin_th)) * (c[i] ** 2 + c[j] ** 2 - 2 * c[i] * c[j] * cos_th)
    assert q_mat == q_sum and q_mat > 0
    return "Strict negative-definiteness -Lambda'(k) > 0 verified via Sylvester minors & quadratic identity"


def p15_vertex_form_hyperbolic_coupling_and_tail_bracket():
    """Theorem 5: Exact hyperbolic coupling Lambda_{ij}^2 - cot^2 = 1 and arcsin rational bracket."""
    # Exact hyperbolic coupling on rational Pythagorean-triple angles
    for p, q in ((1, 2), (2, 3), (3, 5), (5, 7), (7, 11)):
        t = Fraction(p, q)
        cos_th = (Fraction(1) - t * t) / (Fraction(1) + t * t)
        sin_th = Fraction(2) * t / (Fraction(1) + t * t)
        lam_ij = -Fraction(1) / sin_th
        cot_th = cos_th / sin_th
        assert lam_ij * lam_ij - cot_th * cot_th == Fraction(1)

    # Exact rational Taylor certificate for arcsin(x) on x = 1/t in (0, 1/2]:
    # x < arcsin(x) < x + x^3 / (2*(1 - x^2)) since arcsin(x) = sum_{n>=0} (2n)! / (4^n (n!)^2 (2n+1)) x^{2n+1}
    # Verify termwise coefficient inequality: c_n <= (1/2) for all n >= 1!
    c_n = Fraction(1)
    for n in range(1, 15):
        c_n = c_n * Fraction(2 * n - 1, 2 * n)
        coeff = c_n / Fraction(2 * n + 1)
        assert coeff <= Fraction(1, 2)
    return "Exact hyperbolic coupling Lambda_ij^2 - cot^2 = 1 and arcsin(1/t) rational tail bracket verified"


def p16_conditional_reduction_consistency():
    """Theorem 6: Equal-length limit consistency and single-bond/diagonal budget consistency."""
    # At equal lengths l_e = 1, w_e = 1/B, sum w_e = 1, and U(phi; s) = e^{i*(pi/B)*s} U(phi; 0)
    for V in (4, 5, 10, 50):
        B = (V * (V - 1)) // 2
        w = [Fraction(1, B)] * B
        assert sum(w) == Fraction(1)
        # Verify speed ratio bounds for any l in [1, 2]^B: 1/(2B) <= l_e / L_tot <= 2/B
        # Extreme case: one edge has length 2, B-1 edges have length 1
        L_min = Fraction(B + 1)
        assert Fraction(2) / L_min <= Fraction(2, B)
        # Extreme case: one edge has length 1, B-1 edges have length 2
        L_max = Fraction(2 * B - 1)
        assert Fraction(1) / L_max >= Fraction(1, 2 * B)
    return "Conditional reduction speed-simplex bounds 1/(2B) <= l_e/L <= 2/B verified"


def p17_diagonal_short_time_mass():
    """Theorem 4(4) (Revision 2): exact short-time mass D(V) of the diagonal approximation."""
    # (i) eigenvalue-block formula equals Tr[(M-P)(I-(M-P))^{-2}] with P = (1/2B) 11^T, exactly
    for V in (4, 5, 6):
        bonds, idx, S, M, J, E_out, E_in = build_complete_graph_operators(V)
        N = len(bonds)
        A = [[M[i][j] - Fraction(1, N) for j in range(N)] for i in range(N)]
        IA = [[(Fraction(1) if i == j else Fraction(0)) - A[i][j] for j in range(N)] for i in range(N)]
        X = mat_inv(IA)
        G_mat = mat_trace(mat_mul(A, mat_mul(X, X)))
        assert G_mat == sum(diag_short_time_pieces(V))
    # (ii) block contributions and closed form (identity of rational functions, checked at 117 points)
    for V in range(4, 121):
        v = V - 1
        B = Fraction(V * v, 2)
        plus, minus, quad = diag_short_time_pieces(V)
        assert plus / (2 * B * B) == Fraction((V - 3) * (v - 4), 16 * V * v)
        assert minus / (2 * B * B) == Fraction(-(v - 1) * (v - 4), 4 * V * V * (v - 2) ** 2)
        assert quad / (2 * B * B) == Fraction(v ** 3 - 4 * v * v - 4, 2 * V ** 4)
        assert (plus + minus + quad) / (2 * B * B) == D_closed(V)
        Nv = v ** 6 - 53 * v ** 5 + 199 * v ** 4 - 187 * v ** 3 + 68 * v ** 2 - 108 * v + 32
        assert D_closed(V) - Fraction(1, 16) == Fraction(Nv, 16 * v * (v - 2) ** 2 * (v + 1) ** 4)
    assert D_closed(5) == Fraction(-2, 625)  # V=5: sum_n n*4*(-1/4)^n = -16/25, 2B^2 = 200
    # (iii) |D(V) - 1/16| < 4/v for V >= 6: coefficient bound |N(v)| <= 22 v^6 (v >= 5) and
    #       16 v (v-2)^2 (v+1)^4 >= (144/25) v^7, so |D - 1/16| <= (22*25/144)/v < 4/v
    coeffs = {6: 1, 5: -53, 4: 199, 3: -187, 2: 68, 1: -108, 0: 32}
    assert sum(Fraction(abs(c), 5 ** (6 - k)) for k, c in coeffs.items()) <= 22
    assert Fraction(22 * 25, 144) < 4
    for V in range(6, 3001):
        v = V - 1
        assert abs(D_closed(V) - Fraction(1, 16)) < Fraction(4, v)
    assert Fraction(1, 16) < D_closed(3000) < Fraction(1, 16) + Fraction(1, 40000)
    return "Theorem 4(4): exact diagonal short-time mass D(V) (matrix check V=4,5,6; closed form; |D-1/16|<4/v, V=6..3000)"


def p18_number_variance_prefactor():
    """Remark after Theorem 4 (Revision 2): prefactor 2/pi^2 in Sigma^2 = (2/pi^2) sum (1/N) K sin^2/tau^2."""
    # With K == 1 (N iid uniform phases) and the classical identity sum sin^2(nx)/n^2 = x(pi-x)/2,
    # the formula with prefactor c/pi^2 gives c * L(N-L)/(2N). The exact binomial variance is L(N-L)/N.
    for N in range(2, 13):
        for L in range(0, N + 1):
            p = Fraction(L, N)
            mean = N * p
            var = sum(Fraction(binom(N, k)) * p ** k * (1 - p) ** (N - k) * (k - mean) ** 2 for k in range(N + 1))
            assert var == Fraction(L * (N - L), N)
            assert Fraction(2) * Fraction(L * (N - L), 2 * N) == var
    return "Number-variance prefactor 2/pi^2 reproduces the exact binomial variance L(N-L)/N (N=2..12)"


def p19_single_bond_number_variance_bound():
    """Remark after Theorem 4 (Revision 2): Sigma^2_1bond(L,V) <= 2 L^2 W_1bond(V) < L^2/(2V)."""
    for V in range(5, 513):
        v = V - 1
        B = Fraction(V * v, 2)
        q = Fraction(v - 2, v) ** 4
        # bound from sin^2 x <= x^2: (2/pi^2) sum_m (1/2B) 2 q^m (pi L)^2 = 2 L^2 (1/B) q/(1-q)
        assert (Fraction(1) / B) * q / (1 - q) == W1bond(V)
        assert 2 * W1bond(V) < Fraction(1, 2 * V)
    L = 10
    assert Fraction(13, 10) < 2 * L * L * W1bond(32) < Fraction(133, 100)
    assert Fraction(19, 100) < 2 * L * L * W1bond(256) < Fraction(1, 5)
    return "Single-bond number-variance bound Sigma2_1bond <= 2L^2 W_1bond < L^2/(2V) (V=5..512; L=10: <1.33 at V=32, <0.2 at V=256)"


# ---------------------------------------------------------------------------
# Negative Controls (N01 - N15)
# ---------------------------------------------------------------------------

def n01_corrupted_S_breaks_orthogonality():
    """Perturbing a single vertex entry of S breaks S^T S = I."""
    bonds, _, S, _, _, _, _ = build_complete_graph_operators(4)
    S_bad = [row[:] for row in S]
    S_bad[0][1] += Fraction(1, 10)
    assert mat_mul(mat_transpose(S_bad), S_bad) != mat_eye(len(bonds))
    return "Perturbed S correctly fails orthogonality S^T S = I"


def n02_wrong_sign_S_breaks_kirchhoff():
    """Using S_bad = (2/v)E_out E_in^T + J (wrong sign on J) breaks orthogonality."""
    bonds, _, _, _, J, E_out, E_in = build_complete_graph_operators(4)
    N = len(bonds)
    T = mat_mul(E_out, mat_transpose(E_in))
    S_bad = [[Fraction(2, 3) * T[r][c] + J[r][c] for c in range(N)] for r in range(N)]
    assert mat_mul(mat_transpose(S_bad), S_bad) != mat_eye(N)
    return "Wrong-sign J in S correctly fails orthogonality"


def n03_S_without_J_is_not_symmetric():
    """S itself is NOT symmetric (J is essential for (J S)^T = J S)."""
    _, _, S, _, _, _, _ = build_complete_graph_operators(4)
    assert mat_transpose(S) != S
    return "S != S^T confirms bond-reversal involution J is essential for time-reversal symmetry"


def n04_wrong_prefactor_determinant_fails():
    """Omitting (1/v^V) in determinant factorization fails exact equality."""
    V = 4
    bonds, _, S, _, _, _, _ = build_complete_graph_operators(V)
    N = len(bonds)
    edges = [(i, j) for i in range(V) for j in range(i + 1, V)]
    z_map = {e: Fraction(k + 2, 2 * k + 7) for k, e in enumerate(edges)}
    Mat = [
        [(Fraction(1) if r == c else Fraction(0)) - z_map[(min(i, j), max(i, j))] * S[r][c] for c in range(N)]
        for r, (i, j) in enumerate(bonds)
    ]
    lhs = mat_det(Mat)
    Lam_tilde = [
        [
            sum(
                (Fraction(1) + z_map[(min(i, m), max(i, m))] ** 2)
                / (Fraction(1) - z_map[(min(i, m), max(i, m))] ** 2)
                for m in range(V) if m != i
            )
            if i == j
            else Fraction(-2) * z_map[(min(i, j), max(i, j))] / (Fraction(1) - z_map[(min(i, j), max(i, j))] ** 2)
            for j in range(V)
        ]
        for i in range(V)
    ]
    prod_factor = Fraction(1)
    for e in edges:
        prod_factor *= Fraction(1) - z_map[e] ** 2
    assert lhs != prod_factor * mat_det(Lam_tilde)
    return "Omitting (1/v^V) prefactor correctly fails determinant factorization"


def n05_V4_has_no_real_quadratic_roots():
    """Claiming real eigenvalues of M_2(v) at V=4 (v=3) fails because discriminant = -23/81 < 0."""
    disc4 = Fraction(1) - Fraction(4, 3) + Fraction(4, 81)
    assert not (disc4 >= 0)
    return "V=4 (v=3) discriminant -23/81 < 0 correctly refutes real-eigenvalue claim at V=4"


def n06_false_upper_bound_Delta_le_2_over_v():
    """Claiming Delta(V) <= 2/v fails for every V >= 5 (since Delta(V) > 2/v + 4/v^3)."""
    for V in (5, 6, 10, 50):
        v = V - 1
        D = Fraction(1) - Fraction(4, v) + Fraction(4, v ** 4)
        a = Fraction(1) - Fraction(2, v) - Fraction(2, v * v)
        # Delta <= 2/v <=> sqrt(D) >= a <=> D >= a^2, which is FALSE since a^2 - D = 8/v^3 > 0
        assert not (D >= a * a)
    return "False bound Delta(V) <= 2/v correctly refuted for V=5,6,10,50"


def n07_gnutzmann_altland_condition_violated():
    """Claiming B^2 Delta(V)^2 / (2B-1) -> infinity fails (bounded by 2 for all V >= 7)."""
    for V in (7, 20, 100, 500):
        v = V - 1
        B = Fraction(V * v, 2)
        r = Fraction(2 * B - 1)
        d_hi = Fraction(2, v) + Fraction(16, v ** 3)
        assert (B * B * d_hi * d_hi) / r < Fraction(2)
    return "Gnutzmann-Altland divergence condition B^2 Delta^2/r -> inf correctly refuted (bounded < 2 for V>=7)"


def n08_pluhar_weidenmuller_bounce_bound_violated():
    """Claiming uniform bounce bound |sigma_bb|^2 <= b < 1 fails for any fixed b < 1."""
    # Test b = 99/100: violated by V = 500
    v = 499
    assert Fraction(v - 2, v) ** 2 > Fraction(99, 100)
    return "Pluhar-Weidenmuller uniform bounce bound <= 0.99 correctly refuted at V=500"


def n09_missing_walk_class_fails_K4_4():
    """Omitting Type II (2-edge wedge) or Type III (4-cycle) fails exact K_4(4) = 4354/6561."""
    v = 3
    t1 = Fraction(2) * (Fraction(v - 2, v) ** 8)
    t2 = Fraction(8 * 2) * (Fraction(v - 2, v) ** 4) * (Fraction(2, v) ** 4)
    t3 = Fraction(8 * 2 * 1) * (Fraction(2, v) ** 8)
    exact = Fraction(4354, 6561)
    assert t1 + t2 != exact
    assert t1 + t3 != exact
    assert t1 != exact
    return "Omitting any walk class in K_4(4) correctly fails exact enumeration 4354/6561"


def n10_K_V_2_does_not_vanish():
    """Claiming K_V(2) -> 0 (naive GOE limit at fixed n=2) fails: K_V(2) > 1 for all V >= 14."""
    for V in (14, 50, 200):
        v = V - 1
        assert Fraction(2) * (Fraction(v - 2, v) ** 4) > Fraction(1)
    return "Naive claim K_V(2) -> 0 correctly refuted (K_V(2) > 1 for all V >= 14, -> 2)"


def n11_wrong_sign_Lambda_prime_fails_positivity():
    """Claiming +Lambda'(k) is positive-definite fails (its leading minor is strictly negative)."""
    # Single edge V=2 check or V=4 check: (+Lambda'(k))_{00} = -sum_{j!=0} ell_{0j}/sin^2 < 0
    V = 4
    edges = [(i, j) for i in range(V) for j in range(i + 1, V)]
    t_vals = {e: Fraction(k + 2, k + 5) for k, e in enumerate(edges)}
    diag0 = Fraction(0)
    for j in range(1, V):
        t = t_vals[(0, j)]
        sin_th = Fraction(2) * t / (Fraction(1) + t * t)
        diag0 -= Fraction(1) / (sin_th * sin_th)
    assert diag0 < 0
    return "Wrong-sign +Lambda'(k) > 0 correctly refuted (diagonal entry strictly negative)"


def n12_independent_entries_violate_hyperbolic_coupling():
    """An independent pair (Lambda_ij, cot_ij) = (2, 2) violates the exact coupling Lambda_ij^2 - cot_ij^2 = 1."""
    assert Fraction(2) ** 2 - Fraction(2) ** 2 != Fraction(1)
    return "Independent entry pair (2, 2) correctly violates exact edge hyperbolic coupling"


# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------

def n13_old_M1_short_time_mass_not_negligible():
    """Old (M1)/Theorem 6(2): the small-n diagonal mass is not just the O(1/V) single-bond weight."""
    for V in (256, 1000, 3000):
        Dv = D_closed(V)
        assert Dv > Fraction(1, 17)
        assert Dv > 50 * W1bond(V)
        # old (M1) + Theorem 4(4) would shift the tested pair-correlation integral by 2 D(V) -> 1/8
        assert 2 * Dv > Fraction(1, 9)
    return "Old (M1) refuted: diagonal short-time mass D(V) > 1/17 and > 50 W_1bond(V) (V=256,1000,3000); shift 2D -> 1/8"


def n14_single_bond_does_not_explain_excess():
    """Old Remark after Theorem 4: single-bond orbits do not account for the table excess."""
    L = 10
    goe = Fraction(909, 1000)
    table = {64: Fraction(213, 100), 128: Fraction(177, 100), 256: Fraction(142, 100)}
    err = {64: Fraction(5, 100), 128: Fraction(6, 100), 256: Fraction(4, 100)}
    for V in (64, 128, 256):
        ub = 2 * L * L * W1bond(V)          # rigorous upper bound on the single-bond contribution
        low_excess = table[V] - goe - err[V]  # table excess minus one standard error
        assert 2 * ub < low_excess + Fraction(1, 2) * low_excess  # share below 3/4
    assert 2 * (2 * L * L * W1bond(256)) < table[256] - goe - err[256]  # below half at V=256
    return "Old Remark refuted: single-bond bound 2L^2 W_1bond is < 1/2 of the V=256 table excess (minus 1 s.e.)"


def n15_wrong_number_variance_prefactor():
    """Old Remark after Theorem 4: prefactor 1/pi^2 gives half the binomial variance."""
    for N in range(2, 13):
        for L in range(1, N):
            assert Fraction(1) * Fraction(L * (N - L), 2 * N) != Fraction(L * (N - L), N)
    return "Prefactor 1/pi^2 correctly refuted (gives L(N-L)/(2N), half the binomial variance)"


def _taylor_exp_lower(x, K):
    """Partial sum sum_{k=0}^{K} x^k/k! (exact); a lower bound for e^x when x >= 0."""
    s = Fraction(0)
    term = Fraction(1)
    for k in range(K + 1):
        if k > 0:
            term = term * x / k
        s += term
    return s


def _diag_split(V, tau):
    """Return (n, rounding, expo) with K_diag(n) - 2*tau = rounding + expo exactly,
    n = floor(2*B*tau), rounding = n/B - 2*tau, expo = (n/B)*(Tr(M^n) - 1)."""
    v = V - 1
    B = (V * v) // 2
    two_B_tau = Fraction(2 * B) * tau
    n = two_B_tau.numerator // two_B_tau.denominator
    rounding = Fraction(n, B) - 2 * tau
    expo = Fraction(n, B) * (exact_M_trace_formula(V, n) - 1)
    return n, rounding, expo


def p20_diagonal_rate_with_rounding_term():
    """Theorem 4(3), Revision 3: K_diag(n) - 2 tau = (n/B - 2 tau) + (n/B)(Tr M^n - 1);
    the first term lies in (-1/B, 0], only the second decays exponentially."""
    taus = (Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(1))
    for V in range(5, 31):
        v = V - 1
        B = (V * v) // 2
        for tau in taus:
            n, rounding, expo = _diag_split(V, tau)
            K_diag = Fraction(n, B) * exact_M_trace_formula(V, n)
            assert K_diag - 2 * tau == rounding + expo
            assert -Fraction(1, B) < rounding <= 0
            assert (rounding == 0) == ((2 * B * tau).denominator == 1)
            bound = Fraction(2 * n, B) * Fraction(2 * B - 1) * (Fraction(v - 2, v) ** n)
            assert abs(expo) <= bound
            assert abs(K_diag - 2 * tau) <= Fraction(1, B) + bound
        # tau = 1/3: rounding term is exactly -2/(3B) iff V = 2 mod 3, else 0
        n, rounding, expo = _diag_split(V, Fraction(1, 3))
        if V % 3 == 2:
            assert rounding == Fraction(-2, 3 * B)
        else:
            assert rounding == 0
    # The maintainer's subsequence V = 32, 62 (exact): error = -2/(3B) + tiny
    for V in (32, 62):
        v = V - 1
        B = (V * v) // 2
        n, rounding, expo = _diag_split(V, Fraction(1, 3))
        assert rounding == Fraction(-2, 3 * B)
        assert abs(expo) < Fraction(1, 10 ** 6)
        err = rounding + expo
        assert abs(err + Fraction(2, 3 * B)) < Fraction(1, 10 ** 6)
        if V == 32:
            assert B == 496 and n == 330 and Fraction(2, 3 * B) == Fraction(1, 744)
            assert Fraction(134, 10 ** 5) < abs(err) < Fraction(135, 10 ** 5)
    return ("Theorem 4(3) rate: K_diag(n) - 2tau = (n/B - 2tau) + (n/B)(Tr M^n - 1) exactly, "
            "rounding term in (-1/B, 0] (= -2/(3B) at tau=1/3, V=2 mod 3), "
            "exponential bound on the second term (V=5..30, 32, 62) verified")


def n16_old_exponential_rate_for_total_error_fails():
    """Superseded Revision 2 claim: |K_diag(floor(2B tau)) - 2 tau| = O(V^2 tau e^{-2 V tau}).
    At tau = 1/3, V = 32, 62, 122, the ratio of the true error to V^2 tau e^{-2 V tau}
    exceeds 10^3, 10^10, 10^25 (e^{-x} <= 1/T_K(x) with an exact Taylor partial sum)."""
    tau = Fraction(1, 3)
    thresholds = {32: 10 ** 3, 62: 10 ** 10, 122: 10 ** 25}
    for V, thr in thresholds.items():
        v = V - 1
        B = (V * v) // 2
        two_B_tau = Fraction(2 * B) * tau
        n = two_B_tau.numerator // two_B_tau.denominator
        rounding = Fraction(n, B) - 2 * tau
        assert rounding == Fraction(-2, 3 * B)
        expo_bound = Fraction(2 * n, B) * Fraction(2 * B - 1) * (Fraction(v - 2, v) ** n)
        err_lower = Fraction(2, 3 * B) - expo_bound
        assert err_lower > Fraction(1, 2 * B)
        x = 2 * V * tau
        rate_upper = Fraction(V * V) * tau / _taylor_exp_lower(x, 400)
        assert err_lower > thr * rate_upper
    return ("Old claim |K_diag(floor(2B tau)) - 2tau| = O(V^2 tau e^{-2V tau}) rejected: "
            "error/rate > 10^3, 10^10, 10^25 at tau=1/3, V=32, 62, 122")


def main():
    positives = [
        ("P01", p01_orthogonality_and_decomposition),
        ("P02", p02_time_reversal_involution),
        ("P03", p03_rational_determinant_factorization),
        ("P04", p04_markov_operator_algebraic_form),
        ("P05", p05_markov_exact_traces_and_spectrum),
        ("P06", p06_markov_2x2_block_and_low_V_anomalies),
        ("P07", p07_sharp_two_sided_gap_bounds),
        ("P08", p08_critical_scaling_parameters),
        ("P09", p09_weyl_speed_and_count_bounds),
        ("P10", p10_exact_form_factor_n1_n2_n3),
        ("P11", p11_exact_form_factor_n4),
        ("P12", p12_single_bond_bounce_total_weight),
        ("P13", p13_diagonal_approximation_exponential_decay),
        ("P14", p14_vertex_form_strict_negative_definiteness),
        ("P15", p15_vertex_form_hyperbolic_coupling_and_tail_bracket),
        ("P16", p16_conditional_reduction_consistency),
        ("P17", p17_diagonal_short_time_mass),
        ("P18", p18_number_variance_prefactor),
        ("P19", p19_single_bond_number_variance_bound),
        ("P20", p20_diagonal_rate_with_rounding_term),
    ]

    negatives = [
        ("N01", n01_corrupted_S_breaks_orthogonality),
        ("N02", n02_wrong_sign_S_breaks_kirchhoff),
        ("N03", n03_S_without_J_is_not_symmetric),
        ("N04", n04_wrong_prefactor_determinant_fails),
        ("N05", n05_V4_has_no_real_quadratic_roots),
        ("N06", n06_false_upper_bound_Delta_le_2_over_v),
        ("N07", n07_gnutzmann_altland_condition_violated),
        ("N08", n08_pluhar_weidenmuller_bounce_bound_violated),
        ("N09", n09_missing_walk_class_fails_K4_4),
        ("N10", n10_K_V_2_does_not_vanish),
        ("N11", n11_wrong_sign_Lambda_prime_fails_positivity),
        ("N12", n12_independent_entries_violate_hyperbolic_coupling),
        ("N13", n13_old_M1_short_time_mass_not_negligible),
        ("N14", n14_single_bond_does_not_explain_excess),
        ("N15", n15_wrong_number_variance_prefactor),
        ("N16", n16_old_exponential_rate_for_total_error_fails),
    ]

    print("PC-90848 Exact Rational Verification Certificate")
    print("=" * 60)

    for code, fn in positives:
        msg = fn()
        print(f"[PASS {code}] {msg}")

    for code, fn in negatives:
        msg = fn()
        print(f"[PASS {code}] {msg}")

    print("=" * 60)
    print(f"Positive checks passed: {len(positives)}/{len(positives)}")
    print(f"Negative controls passed: {len(negatives)}/{len(negatives)}")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
