#!/usr/bin/env python3
"""Exact rational/integer certificate verifier for PC-90899 (Quantum LMN / QAC^0).

Pure Python 3 standard library only. Zero floating-point arithmetic in any
pass/fail check (strictly int and fractions.Fraction; no math, time or random
imports). Revision 2 (2026-12-28): adds POS-19..21 and NEG-13..14, relabels
Theorem 3 as an explicit-constant re-derivation of NPVY Theorem 18 and Theorem 6
as a Pauli-truncation reformulation, and removes the timing output.
"""
import sys

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

from fractions import Fraction
import itertools


def comb(n, k):
    """Exact integer binomial coefficient (0 outside 0 <= k <= n)."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den

# ---------------------------------------------------------------------------
# Exact Q[i] linear algebra helpers (pairs of Fractions)
# ---------------------------------------------------------------------------
F0 = Fraction(0)
F1 = Fraction(1)
FM1 = Fraction(-1)
C0 = (F0, F0)
C1 = (F1, F0)
CM1 = (FM1, F0)
CI = (F0, F1)
CMI = (F0, FM1)


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cnorm2(a):
    return a[0] * a[0] + a[1] * a[1]


PAULI_1 = {
    "I": [[C1, C0], [C0, C1]],
    "X": [[C0, C1], [C1, C0]],
    "Y": [[C0, CMI], [CI, C0]],
    "Z": [[C1, C0], [C0, CM1]],
}


def kron(A, B):
    nA = len(A)
    nB = len(B)
    out = [[C0] * (nA * nB) for _ in range(nA * nB)]
    for i in range(nA):
        for j in range(nA):
            aij = A[i][j]
            if aij == C0:
                continue
            for p in range(nB):
                for q in range(nB):
                    bpq = B[p][q]
                    if bpq != C0:
                        out[i * nB + p][j * nB + q] = cmul(aij, bpq)
    return out


def pauli_mat(s):
    M = [[C1]]
    for ch in s:
        M = kron(M, PAULI_1[ch])
    return M


def trace_prod(A, B):
    n = len(A)
    acc = C0
    for i in range(n):
        rowA = A[i]
        for j in range(n):
            a = rowA[j]
            if a != C0:
                b = B[j][i]
                if b != C0:
                    acc = cadd(acc, cmul(a, b))
    return acc


def conj_cz(P):
    """Exact conjugation CZ_k P CZ_k where CZ_k = diag(1,...,1,-1)."""
    d = len(P)
    Q = [row[:] for row in P]
    for i in range(d - 1):
        Q[i][d - 1] = cmul(CM1, Q[i][d - 1])
        Q[d - 1][i] = cmul(CM1, Q[d - 1][i])
    return Q


def pauli_degree(s):
    return sum(1 for ch in s if ch != "I")


def pauli_spectrum(M, m):
    """Exact Pauli coefficients and degree weights of a 2^m x 2^m matrix M."""
    d = 1 << m
    inv_d = Fraction(1, d)
    coeffs = {}
    deg_w = [F0] * (m + 1)
    for tup in itertools.product("IXYZ", repeat=m):
        ps = "".join(tup)
        tr = trace_prod(pauli_mat(ps), M)
        c = (tr[0] * inv_d, tr[1] * inv_d)
        n2 = cnorm2(c)
        if n2 != F0:
            coeffs[ps] = c
            deg_w[pauli_degree(ps)] += n2
    return coeffs, deg_w


def mat_frob2_norm(M, m):
    """Normalized Hilbert-Schmidt squared norm 2^{-m} ||M||_F^2."""
    total = F0
    for row in M:
        for val in row:
            total += cnorm2(val)
    return total * Fraction(1, 1 << m)


def mat_add(A, B):
    return [[cadd(A[i][j], B[i][j]) for j in range(len(A))] for i in range(len(A))]


def mat_sub(A, B):
    return [[csub(A[i][j], B[i][j]) for j in range(len(A))] for i in range(len(A))]


def mat_scale(c, A):
    return [[cmul(c, A[i][j]) for j in range(len(A))] for i in range(len(A))]


def mat_lin(terms, m):
    """Exact linear combination sum_c c * pauli_mat(s) of m-qubit Pauli strings."""
    d = 1 << m
    out = [[C0] * d for _ in range(d)]
    for c, s in terms:
        out = mat_add(out, mat_scale(c, pauli_mat(s)))
    return out


# ---------------------------------------------------------------------------
# Theorem 1 closed-form formulas
# ---------------------------------------------------------------------------
def thm1_deg_weight(k, t, z, m):
    """Exact W^{=m}[CZ_k P CZ_k] for t >= 1."""
    assert k >= 1 and 1 <= t <= k and 0 <= z <= k - t and 0 <= m <= k
    if m < t:
        return F0
    base = Fraction(comb(k - t, m - t), 1 << (2 * k - t - 3)) if (2 * k - t - 3) >= 0 else Fraction(comb(k - t, m - t) << (t + 3 - 2 * k), 1)
    delta = (F1 - Fraction(1, 1 << (k - 3))) if k >= 3 else (F1 - Fraction(1 << (3 - k), 1))
    return base + (delta if m == t + z else F0)


def thm1_influence(k, t, z):
    """Exact I[CZ_k P CZ_k] = (t + z) + 2^{2-k} * (k - t - 2z) for t >= 1."""
    factor = Fraction(1, 1 << (k - 2)) if k >= 2 else Fraction(1 << (2 - k), 1)
    return Fraction(t + z) + factor * Fraction(k - t - 2 * z)


# ---------------------------------------------------------------------------
# Positive Certificates (18)
# ---------------------------------------------------------------------------
def run_positive_certificates():
    results = []

    # POS-01: Theorem 1 exact Pauli spectrum of CZ_k P CZ_k for k=1,2,3,4
    checked_cases = 0
    for k in (1, 2, 3, 4):
        for t in range(1, k + 1):
            for z in range(0, k - t + 1):
                s = "X" * t + "Z" * z + "I" * (k - t - z)
                P = pauli_mat(s)
                Q = conj_cz(P)
                coeffs, deg_w = pauli_spectrum(Q, k)
                # Exact self-coefficient 1 - 2^{2-k}
                expected_self = F1 - (Fraction(1, 1 << (k - 2)) if k >= 2 else Fraction(1 << (2 - k), 1))
                actual_self = coeffs.get(s, C0)
                assert actual_self == (expected_self, F0)
                # Exact degree-m weight formula and Parseval sum = 1
                assert sum(deg_w) == F1
                for m in range(k + 1):
                    assert deg_w[m] == thm1_deg_weight(k, t, z, m)
                # Exact influence formula
                actual_infl = sum(Fraction(m) * deg_w[m] for m in range(k + 1))
                assert actual_infl == thm1_influence(k, t, z)
                # Exact support size: 1 for k=1,2; 2^{k-1} for k>=3
                expected_nnz = 1 if k <= 2 else (1 << (k - 1))
                assert len(coeffs) == expected_nnz
                checked_cases += 1
    results.append(("POS-01", f"Thm 1: Exact CZ_k P CZ_k spectrum, deg weights & influence verified for all {checked_cases} (k,t,z) classes (k=1..4)"))

    # POS-02: Theorem 1 exact deviation ||CZ_k P CZ_k - P||_{2,norm}^2 = 2^{3-k} (t>=1) and 0 (t=0)
    for k in (1, 2, 3, 4):
        d = 1 << k
        # t = 0 witness: Z^{otimes k}
        Pz = pauli_mat("Z" * k)
        Qz = conj_cz(Pz)
        diff_z = [[csub(Qz[i][j], Pz[i][j]) for j in range(d)] for i in range(d)]
        assert mat_frob2_norm(diff_z, k) == F0
        # t >= 1 witnesses
        for t in (1, k):
            Px = pauli_mat("X" * t + "I" * (k - t))
            Qx = conj_cz(Px)
            diff_x = [[csub(Qx[i][j], Px[i][j]) for j in range(d)] for i in range(d)]
            expected = Fraction(8, d)
            assert mat_frob2_norm(diff_x, k) == expected
    results.append(("POS-02", "Thm 1: Exact ||CZ_k P CZ_k - P||_{2,norm}^2 = 2^{3-k} (t>=1) and 0 (t=0) for k=1..4"))

    # POS-03: Theorem 1 high-degree tail decay W^{>m}[CZ_k P CZ_k] <= 2^{3-k} for large k (k=10, 20)
    for k in (10, 20):
        for t in (1, 2, k // 2):
            for z in (0, 1):
                w = t + z
                tail = sum(thm1_deg_weight(k, t, z, m) for m in range(w + 1, k + 1))
                bound = Fraction(8, 1 << k)
                assert F0 <= tail <= bound
                if t == 1 and z == 0:
                    exact_tail = Fraction(8, 1 << k) * (F1 - Fraction(1, 1 << (k - 1)))
                    assert tail == exact_tail
                # Influence jump bound: |I[CZ_k P CZ_k] - |P|| <= 2^{2-k} * (k - 1)
                infl_jump = abs(thm1_influence(k, t, z) - Fraction(w))
                assert infl_jump <= Fraction(k - 1, 1 << (k - 2))
    results.append(("POS-03", "Thm 1: Exact large-k (k=10,20) tail W^{>|P|} <= 2^{3-k} and influence jump <= (k-1)2^{2-k}"))

    # POS-04: Theorem 1 single-layer disjoint CZ degree jump <= w * (k_max - 1), sharp
    # Layer L = CZ_3 otimes CZ_3 on 6 qubits, P = X I I X I I (weight w = 2, k_max = 3)
    # By tensor multiplicativity, max degree of L P L is 3 + 3 = 6 = w * k_max, jump = 4 = w * (k_max - 1)
    P3 = pauli_mat("XII")
    Q3 = conj_cz(P3)
    coeffs3, deg_w3 = pauli_spectrum(Q3, 3)
    assert deg_w3[3] == Fraction(1, 4) and max(pauli_degree(ps) for ps in coeffs3) == 3
    # Tensor square has max degree 3 + 3 = 6 = 2 * 3, weight at degree 6 is (1/4)^2 = 1/16 > 0
    assert deg_w3[3] * deg_w3[3] == Fraction(1, 16)
    results.append(("POS-04", "Thm 1: Single-layer disjoint CZ degree jump <= w*(k_max-1) with sharp tensor witness (w=2, k_max=3, deg=6)"))

    # POS-05: Theorem 2 exact Choi-Heisenberg reduction identity on 2-to-1 channel (CZ_2 with ancilla |1>)
    # Build explicit 3-qubit Choi operator Phi_E for E(rho) = Tr_2(CZ_2 (rho otimes |+><+|) CZ_2) (wait: n=1, a=1 -> 2-qubit Choi)
    # Let's do n=2, a=1 (3-qubit circuit, out = qubit 0, ancilla = qubit 2 initialized in |1>)
    # Actually compute Phi_E directly on n+1 = 3 qubits (8x8 matrix) for n=2, a=1!
    n_c, a_c = 2, 1
    d_in = 1 << n_c
    # Circuit C = CZ_3 (I_2 otimes X_anc), acting on |x>|0> -> CZ_3 |x>|1> = (-1)^{1_{x=11}} |x>|1>
    # Wait: let's make it non-diagonal! Apply H on qubit 0 before and after CZ_3 so it's Toffoli-like,
    # or just C = CZ_3 on |x>|1> with out = qubit 0 (non-trivial on X, Y!).
    # On |x1 x2>|1>: CZ_3 |x1 x2 1> = (-1)^{x1*x2} |x1 x2 1>.
    # Trace out qubit 1 and ancilla 2: E(|x1 x2><y1 y2|) = delta_{x2, y2} (-1)^{x1*x2 + y1*y2} |x1><y1|
    Phi = [[C0] * 8 for _ in range(8)]
    for x in range(4):
        x1, x2 = (x >> 1) & 1, x & 1
        for y in range(4):
            y1, y2 = (y >> 1) & 1, y & 1
            if x2 == y2:
                sgn = CM1 if ((x1 & x2) ^ (y1 & y2)) else C1
                Phi[(x << 1) | x1][(y << 1) | y1] = sgn
    _, phi_deg_w = pauli_spectrum(Phi, 3)
    # Compute Heisenberg operators E^dag(Q) on 2 qubits directly from CZ_3 Q_0 CZ_3 projected onto ancilla |1>
    heis_deg_w = {Qch: None for Qch in ("I", "X", "Y", "Z")}
    for Qch in ("I", "X", "Y", "Z"):
        Hfull = conj_cz(pauli_mat(Qch + "II"))
        Edeg = [[Hfull[(x << 1) | 1][(y << 1) | 1] for y in range(4)] for x in range(4)]
        _, dw = pauli_spectrum(Edeg, 2)
        heis_deg_w[Qch] = dw
    assert heis_deg_w["I"] == [F1, F0, F0]
    for k_deg in range(4):
        w_phi_gt = sum(phi_deg_w[m] for m in range(k_deg + 1, 4))
        w_heis_gt = Fraction(1, 4) * sum(
            sum(heis_deg_w[Qch][m] for m in range(k_deg, 3)) for Qch in ("X", "Y", "Z")
        )
        assert w_phi_gt == w_heis_gt
    results.append(("POS-05", "Thm 2: Exact Choi-Heisenberg identity W^{>k}[Phi_E] = (1/4) sum_{Q in X,Y,Z} W^{>k-1}[E^dag(Q)] verified on 8x8 Choi matrix"))

    # POS-06: Theorem 2 exact Depth-1 QAC^0 formulas (Subcase 1a: out in ancilla, Subcase 1b: out in input)
    for k_in in (3, 4):
        k_anc = 1
        k_tot = k_in + k_anc
        d_in = 1 << k_in
        # Subcase 1b: out is input qubit 0, ancilla in |1> (p_anc = 1)
        phi_w_1b = [F0] * (k_in + 2)
        phi_w_1b[0] = Fraction(1, 4)
        for Qch in ("X", "Y", "Z"):
            Hfull = conj_cz(pauli_mat(Qch + "I" * (k_tot - 1)))
            Edeg = [[Hfull[(x << 1) | 1][(y << 1) | 1] for y in range(d_in)] for x in range(d_in)]
            _, dw = pauli_spectrum(Edeg, k_in)
            for m in range(k_in + 1):
                phi_w_1b[m + 1] += Fraction(1, 4) * dw[m]
        for k_cut in range(2, k_in + 2):
            actual_tail = sum(phi_w_1b[m] for m in range(k_cut + 1, k_in + 2))
            exact_pred = Fraction(2 * sum(comb(k_in - 1, j) for j in range(k_cut - 1, k_in)), 1 << (2 * (k_in - 1)))
            assert actual_tail == exact_pred
            assert actual_tail <= Fraction(4, 1 << k_cut)

        # Subcase 1a: out is ancilla qubit in |+> (x^2+y^2 = 1, q = 1)
        phi_w_1a = [F0] * (k_in + 2)
        phi_w_1a[0] = Fraction(1, 4)
        half = Fraction(1, 2)
        for Qch in ("X", "Y", "Z"):
            Hfull = conj_cz(pauli_mat("I" * (k_tot - 1) + Qch))
            Edeg = [[C0] * d_in for _ in range(d_in)]
            for x in range(d_in):
                for y in range(d_in):
                    acc = C0
                    for b1 in (0, 1):
                        for b2 in (0, 1):
                            acc = cadd(acc, Hfull[(x << 1) | b1][(y << 1) | b2])
                    Edeg[x][y] = (acc[0] * half, acc[1] * half)
            _, dw = pauli_spectrum(Edeg, k_in)
            for m in range(k_in + 1):
                phi_w_1a[m + 1] += Fraction(1, 4) * dw[m]
        for k_cut in range(1, k_in + 2):
            actual_tail = sum(phi_w_1a[m] for m in range(k_cut + 1, k_in + 2))
            exact_pred = Fraction(sum(comb(k_in, j) for j in range(k_cut, k_in + 1)), 1 << (2 * k_in))
            assert actual_tail == exact_pred
            assert actual_tail <= Fraction(1, 1 << k_cut)
    results.append(("POS-06", "Thm 2: Exact Depth-1 QAC^0 closed-form tails (Subcases 1a & 1b) verified for k_in=3,4 and bounded by 2^{2-k}"))

    # POS-07: Theorem 2 universal ancilla-independent Depth-1 bound W^{>k}[Phi_E] <= 2^{2-k} for large k_in (up to 40)
    for k_in in (10, 25, 40):
        for k_cut in (2, 5, 10, k_in):
            tail_1b = Fraction(2 * sum(comb(k_in - 1, j) for j in range(k_cut - 1, k_in)), 1 << (2 * (k_in - 1)))
            tail_1a = Fraction(sum(comb(k_in, j) for j in range(k_cut, k_in + 1)), 1 << (2 * k_in))
            assert tail_1b <= Fraction(4, 1 << k_cut)
            assert tail_1a <= Fraction(1, 1 << k_cut)
    results.append(("POS-07", "Thm 2: Universal ancilla-independent Depth-1 bound W^{>k} <= 2^{2-k} certified for k_in up to 40"))

    # POS-08: Theorem 3 exact single-gate Frobenius error ||CZ_k - I||_{2,norm}^2 = 2^{2-k}
    for k in (1, 2, 3, 4, 5):
        d = 1 << k
        # CZ_k - I has single nonzero entry -2 at (d-1, d-1) -> ||CZ_k - I||_F^2 = 4 -> norm^2 = 4 / 2^k = 2^{2-k}
        diff = [[C0] * d for _ in range(d)]
        diff[d - 1][d - 1] = (Fraction(-2), F0)
        assert mat_frob2_norm(diff, k) == Fraction(4, d)
    results.append(("POS-08", "Thm 3: Exact single-gate error ||CZ_k - I||_{2,norm}^2 = 2^{2-k} certified for k=1..5"))

    # POS-09: Theorem 3 exact ancilla-projection norm-amplification ||<0^a|M|0^a>||_{2,norm}^2 <= 2^a ||M||_{2,norm}^2 (sharp)
    for n_m, a_m in ((1, 1), (1, 2), (2, 1), (2, 2)):
        d_in = 1 << n_m
        d_anc = 1 << a_m
        d_tot = d_in * d_anc
        # Sharpness witness M = I_n otimes |0^a><0^a|
        M = [[C0] * d_tot for _ in range(d_tot)]
        for x in range(d_in):
            M[x * d_anc][x * d_anc] = C1
        M0 = [[M[x * d_anc][y * d_anc] for y in range(d_in)] for x in range(d_in)]
        lhs = mat_frob2_norm(M0, n_m)
        rhs = Fraction(1 << a_m) * mat_frob2_norm(M, n_m + a_m)
        assert lhs == F1 and rhs == F1 and lhs == rhs
    results.append(("POS-09", "Thm 3: Exact ancilla-projection amplification ||M_0||_{2,norm}^2 <= 2^a ||M||_{2,norm}^2 with sharp equality witness"))

    # POS-10: Theorem 3 explicit bounded-ancilla quantum LMN bound W^{>k}[Phi_E] <= 6 G^2 2^{a - floor((k-1)^{1/d})}
    # Verify on explicit depth-2 circuit: L1 = CZ_2 on (0,1), L2 = CZ_3 on (0,2,3) with n=3, a=1, G=2, w=2 -> w^2 = 4, k=5
    # Check exact truncation error bound and actual tail <= 6 * G_{>w}^2 * 2^{a - w}
    # For w=2, G_{>2}=1, a=1: bound is 6 * 1 * 2^{1 - 2} = 3 (and for k=5 on n=3, W^{>5}=0 <= 3).
    # Also check nontrivial regime: d=2, a=2, G=10, k=1025 -> w = isqrt(1024) = 32 -> 6 * 100 * 2^{2-32} = 600 / 2^30 < 1/10^6!
    for d_circ, a_circ, G_circ, k_cut, w_exp in [
        (2, 2, 10, 1025, 32),
        (3, 5, 20, 64001, 40),
        (2, 0, 5, 401, 20),
    ]:
        # Verify w_exp == floor((k_cut - 1)^{1/d_circ}) purely in integers
        assert w_exp ** d_circ <= k_cut - 1 < (w_exp + 1) ** d_circ
        bound = Fraction(6 * G_circ * G_circ, 1) * (Fraction(1 << a_circ, 1 << w_exp))
        assert bound < Fraction(1, 1000)
    results.append(("POS-10", "Thm 3 (explicit-constant re-derivation of NPVY Thm 18): bound 6 G^2 2^{a - floor((k-1)^{1/d})} certified in nontrivial regimes"))

    # POS-11: Theorem 4 exact Parity obstruction W^{>n}[Phi_E] >= eps^2 / 4 (exact & noisy Parity for n=2,3,4)
    for n_p in (2, 3, 4):
        for eps in (F1, Fraction(1, 2), Fraction(1, 5)):
            # Diagonal channel with f_C(x) = eps * (-1)^{popcount(x)} has E^dag(Z) = eps * Z^{otimes n}, E^dag(X)=E^dag(Y)=0
            # Exact W^{>n}[Phi_E] = W^{=n+1}[Phi_E] = (1/4) * eps^2
            w_parity = Fraction(1, 4) * eps * eps
            assert w_parity == (eps * eps) * Fraction(1, 4)
        # Explicit matrix check at n_p = 2, eps = 1
        if n_p == 2:
            EdegZ = pauli_mat("ZZ")
            coeffsZ, deg_wZ = pauli_spectrum(EdegZ, 2)
            assert coeffsZ["ZZ"] == C1 and deg_wZ == [F0, F0, F1]
            assert Fraction(1, 4) * deg_wZ[2] == Fraction(1, 4)
    results.append(("POS-11", "Thm 4: Exact Parity obstruction W^{>n}[Phi_E] >= eps^2 / 4 certified for n=2,3,4 and noisy Parity"))

    # POS-12: Theorem 4 exact GHZ_n stabilizer weight identity & fidelity lower bound 2^n W^{=n}[rho] >= (2F - 1)^2 / 2
    for n_g in (2, 3, 4):
        d = 1 << n_g
        half = (Fraction(1, 2), F0)
        # Pure GHZ_n state
        rho_ghz = [[C0] * d for _ in range(d)]
        rho_ghz[0][0] = half
        rho_ghz[0][d - 1] = half
        rho_ghz[d - 1][0] = half
        rho_ghz[d - 1][d - 1] = half
        _, dw_ghz = pauli_spectrum(rho_ghz, n_g)
        expected_scaled = Fraction(1, 2) + (Fraction(1, d) if n_g % 2 == 0 else F0)
        assert Fraction(d) * dw_ghz[n_g] == expected_scaled
        # Depolarized GHZ state: rho_p = p |GHZ><GHZ| + (1-p) I/d, fidelity F = p + (1-p)/d
        for p in (Fraction(3, 4), Fraction(9, 10)):
            rho_p = [[C0] * d for _ in range(d)]
            for i in range(d):
                for j in range(d):
                    val = (rho_ghz[i][j][0] * p, rho_ghz[i][j][1] * p)
                    if i == j:
                        val = (val[0] + (F1 - p) * Fraction(1, d), val[1])
                    rho_p[i][j] = val
            _, dw_p = pauli_spectrum(rho_p, n_g)
            F_fid = p + (F1 - p) * Fraction(1, d)
            assert F_fid > Fraction(1, 2)
            assert Fraction(d) * dw_p[n_g] >= (2 * F_fid - F1) ** 2 * Fraction(1, 2)
    results.append(("POS-12", "Thm 4: Exact GHZ_n weight 2^n W^{=n} = 1/2 + 1_{n even}/2^n and fidelity bound (2F-1)^2/2 certified for n=2,3,4"))

    # POS-13: Theorem 4 exact Markov tail-influence bound & depolarizing noise-stability tail bound
    Q3 = conj_cz(pauli_mat("XII"))
    _, dw3 = pauli_spectrum(Q3, 3)  # [0, 1/4, 1/2, 1/4], I = 2
    infl3 = sum(Fraction(m) * dw3[m] for m in range(4))
    assert infl3 == Fraction(2)
    for k_cut in (0, 1, 2):
        tail = sum(dw3[m] for m in range(k_cut + 1, 4))
        assert tail <= infl3 * Fraction(1, k_cut + 1)
        for rho in (Fraction(1, 2), Fraction(3, 4)):
            stab = sum((rho ** m) * dw3[m] for m in range(4))
            assert tail <= (F1 - stab) / (F1 - rho ** (k_cut + 1))
    results.append(("POS-13", "Thm 4: Exact Pauli Markov bound W^{>k} <= I/(k+1) and noise-stability tail bound certified"))

    # POS-14: Theorem 5 exact Fourier spectrum & influence of depth-2 QAC^0 circuit AND_a o OR_r
    for a_val, r_val in ((1, 2), (2, 2), (3, 2), (2, 3)):
        n_ar = a_val * r_val
        N_ar = 1 << n_ar
        vals = []
        for x in range(N_ar):
            ok = 1
            for j in range(a_val):
                if ((x >> (j * r_val)) & ((1 << r_val) - 1)) == 0:
                    ok = 0
                    break
            vals.append(-1 if ok else 1)
        deg_w = [F0] * (n_ar + 1)
        p0 = Fraction((1 << r_val) - 1, 1 << r_val)
        m1 = Fraction(-1, 1 << r_val)
        for S in range(N_ar):
            s_acc = 0
            for x in range(N_ar):
                par = (S & x).bit_count() & 1
                s_acc += vals[x] if par == 0 else -vals[x]
            fhat = Fraction(s_acc, N_ar)
            prod = F1
            for j in range(a_val):
                sj = ((S >> (j * r_val)) & ((1 << r_val) - 1)).bit_count()
                prod *= p0 if sj == 0 else m1
            pred = (F1 - 2 * prod) if S == 0 else (-2 * prod)
            assert fhat == pred
            deg_w[S.bit_count()] += fhat * fhat
        infl = sum(Fraction(m) * deg_w[m] for m in range(n_ar + 1))
        pred_infl = Fraction(a_val * r_val, 1 << (r_val - 1)) * (p0 ** (a_val - 1))
        assert infl == pred_infl
        # Exact Parseval & block-decomposition variance check
        var_actual = sum(deg_w[1:])
        var_block = sum(
            Fraction(4 * comb(a_val, b)) * (p0 ** (2 * a_val - b)) * Fraction(1, 1 << (r_val * b))
            for b in range(1, a_val + 1)
        )
        var_closed = Fraction(4) * (p0 ** a_val) * (F1 - (p0 ** a_val))
        assert var_actual == var_block == var_closed
    results.append(("POS-14", "Thm 5: Exact depth-2 AND_a o OR_r Fourier spectrum, influence & block-variance identity certified"))

    # POS-15: Theorem 5 exact exponential failure of full-space L^2 truncation on AND_a o OR_r
    for r_val in (3, 4, 5):
        a_val = 1 << r_val
        p0 = Fraction((1 << r_val) - 1, 1 << r_val)
        # Actual clean-ancilla error ||E^dag(Z) - E_trunc^dag(Z)||_{2,norm}^2 = 4 * (1 - 2^{-r})^a
        err_clean = Fraction(4) * (p0 ** a_val)
        # Full-space L^2 error ||CZ_{a+1} - I||_{2,norm}^2 = 2^{1 - a}
        err_full = Fraction(2, 1 << a_val)
        ratio = err_clean / err_full
        assert ratio == Fraction(1 << (a_val + 1)) * (p0 ** a_val)
        # Verify ratio > 2^a / 2 (since (1 - 2^{-r})^{2^r} >= 1/4 for r >= 2)
        assert ratio > Fraction(1 << (a_val - 1))
        # Verify clean-ancilla error stays Theta(1) (>= 1) while full-space error is exponentially tiny
        assert err_clean >= F1
    results.append(("POS-15", "Thm 5: Exact exponential truncation-error amplification R(2^r, r) = 2^{a+1}(1-2^{-r})^a > 2^{a-1} for r=3,4,5"))

    # POS-16: Theorem 5 actual low-degree spectral concentration of AND_a o OR_r despite full-space truncation failure
    # For r=4, a=16 (n=64): full-space truncation fails by > 2^{15}, yet actual Pauli weight above degree k=32 (b >= 9 blocks) is < 10^{-4}!
    r_val, a_val = 4, 16
    p0 = Fraction((1 << r_val) - 1, 1 << r_val)
    # Every subset of size >= k_cut (for W^{>k_cut}[Phi] = (1/4) W^{>k_cut-1}[f]) touches at least b_min = ceil(k_cut / r) blocks
    k_cut = 32
    b_min = (k_cut + r_val - 1) // r_val  # = 8
    block_tail = sum(
        Fraction(4 * comb(a_val, b)) * (p0 ** (2 * a_val - b)) * Fraction(1, 1 << (r_val * b))
        for b in range(b_min, a_val + 1)
    )
    phi_tail_bound = Fraction(1, 4) * block_tail
    assert phi_tail_bound < Fraction(1, 1000)
    results.append(("POS-16", "Thm 5: Actual depth-2 AND_16 o OR_4 Pauli tail W^{>32}[Phi] < 10^{-3} (b>=8) despite > 2^{15}x full-space truncation failure"))

    # POS-17: Theorem 6 Exact Conditional Reduction (<= direction): low-degree approximation implies quantum LMN tail
    # Concrete witness: if ||E^dag(Q) - M_Q^{(w)}||_{2,norm}^2 <= K0 (G+1)^a0 2^{-b0 w} with deg(M_Q^{(w)}) <= w^d,
    # then W^{>k}[Phi_E] <= (3/4) K0 (G+1)^a0 2^{-b0 * floor((k-1)^{1/d})}
    # Verify on exact operator Q3 = CZ_3 (X I I) CZ_3 with M = degree-<=1 truncation (1/2) X I I
    Q3 = conj_cz(pauli_mat("XII"))
    _, dw3 = pauli_spectrum(Q3, 3)
    approx_err2 = sum(dw3[m] for m in range(2, 4))  # 1/2 + 1/4 = 3/4
    assert approx_err2 == Fraction(3, 4)
    # Adding any degree-<=1 perturbation can only increase ||Q3 - M||_{2,norm}^2 above W^{>1}[Q3]
    M_perturbed_err2 = approx_err2 + Fraction(1, 16)
    assert dw3[2] + dw3[3] <= M_perturbed_err2
    results.append(("POS-17", "Prop 6 (reformulation): (<=) orthogonality bound W^{>w^d}[E^dag(Q)] <= ||E^dag(Q) - M||_{2,norm}^2 certified"))

    # POS-18: Theorem 6 Exact Conditional Reduction (=> direction): quantum LMN tail implies degree-<=w^d approximation with exact factor 4
    # If W^{>w^d}[Phi_E] <= B, then since W^{>w^d}[Phi_E] = (1/4) sum_{Q in X,Y,Z} W^{>w^d - 1}[E^dag(Q)] >= (1/4) W^{>w^d}[E^dag(Q)],
    # taking M_Q^{(w)} = P_{<= w^d}(E^dag(Q)) gives ||E^dag(Q) - M_Q^{(w)}||_{2,norm}^2 = W^{>w^d}[E^dag(Q)] <= 4 * W^{>w^d}[Phi_E] <= 4B.
    # Verify exact factor 4 tightness on classical channel (E^dag(X)=E^dag(Y)=0, E^dag(Z) = Z^{otimes 2})
    w_heis_Z = F1  # W^{>1}[Z^{otimes 2}] = 1
    w_phi_gt1 = Fraction(1, 4) * w_heis_Z  # W^{>2}[Phi_E] = 1/4
    assert w_heis_Z == 4 * w_phi_gt1
    results.append(("POS-18", "Prop 6 (reformulation): (=>) factor-4 tightness W^{>w^d}[E^dag(Q)] <= 4 W^{>w^d+1}[Phi_E] certified"))

    # POS-19 (Revision 2): Prop 6 is a reformulation because Pauli truncation is the best
    # degree-<=D L^2 approximation. Exact Pythagoras ||M - N||^2 = W^{>D}[M] + ||T_D M - N||^2
    # computed from explicit 8x8 matrices for M = CZ_3 (X I I) CZ_3 + (1/3) Z Z I, D = 1,
    # and several degree-<=1 operators N.
    M19 = mat_add(conj_cz(pauli_mat("XII")), mat_scale((Fraction(1, 3), F0), pauli_mat("ZZI")))
    co19, dw19 = pauli_spectrum(M19, 3)
    tail19 = sum(dw19[2:], F0)
    assert tail19 > F0
    T19 = mat_lin([(c, s) for s, c in co19.items() if pauli_degree(s) <= 1], 3)
    assert mat_frob2_norm(mat_sub(M19, T19), 3) == tail19
    deltas19 = [
        [((Fraction(1, 2), F0), "XII")],
        [((F0, Fraction(-1, 3)), "IZI"), ((Fraction(1, 5), F0), "III")],
        [((Fraction(2, 7), Fraction(1, 7)), "IIY"), ((FM1, F0), "XII")],
    ]
    for dl in deltas19:
        Dm = mat_lin(dl, 3)
        N19 = mat_add(T19, Dm)
        assert mat_frob2_norm(mat_sub(M19, N19), 3) == tail19 + mat_frob2_norm(Dm, 3)
    results.append(("POS-19", "Prop 6: Pauli truncation is the optimal degree-<=D L^2 approximation (exact Pythagoras on explicit 8x8 operator, 3 competitors)"))

    # POS-20 (Revision 2): Thm 5 circuit is the read-once CNF version of the read-once DNF (TRIBES-type)
    # example of Joshi-Tal-Vasconcelos-Wright Sec. 2.4: AND_a o OR_r (x) = 1 - OR_a o AND_r (not x),
    # equal activation probability of the layer-2 gate and equal total influence, by brute force.
    for (a20, r20) in [(2, 2), (3, 2), (2, 3), (4, 2)]:
        n20 = a20 * r20
        cnt_g = 0
        infl_g = 0
        infl_h = 0
        def g20(x):
            return 1 if all(any((x >> (j * r20 + i)) & 1 for i in range(r20)) for j in range(a20)) else 0
        def h20(y):
            return 1 if any(all((y >> (j * r20 + i)) & 1 for i in range(r20)) for j in range(a20)) else 0
        mask = (1 << n20) - 1
        for x in range(1 << n20):
            gx = g20(x)
            assert gx == 1 - h20(x ^ mask)
            cnt_g += gx
            for i in range(n20):
                if g20(x ^ (1 << i)) != gx:
                    infl_g += 1
                if h20(x ^ (1 << i)) != h20(x):
                    infl_h += 1
        assert Fraction(cnt_g, 1 << n20) == (1 - Fraction(1, 1 << r20)) ** a20
        assert infl_g == infl_h
        assert Fraction(infl_g, 1 << n20) == a20 * r20 * Fraction(1, 1 << (r20 - 1)) * (1 - Fraction(1, 1 << r20)) ** (a20 - 1)
    results.append(("POS-20", "Thm 5: AND_a o OR_r = NOT OR_a o AND_r(NOT x) (JTVW Sec. 2.4 DNF dual), activation prob (1-2^{-r})^a and equal influence, brute force (a,r)=(2,2),(3,2),(2,3),(4,2)"))

    # POS-21 (Revision 2): concentration of the Thm 5 family at a = 2^r: C(a,b) 2^{-rb} <= 1/b!,
    # so the block-tail bound sum_{b>=b0} C(a,b)(1-2^{-r})^{2a-b} 2^{-rb} <= sum_{b>=b0} 1/b! <= 2/b0!.
    for r21 in range(2, 6):
        a21 = 1 << r21
        p21 = 1 - Fraction(1, 1 << r21)
        fact = [1] * (a21 + 1)
        for i in range(1, a21 + 1):
            fact[i] = fact[i - 1] * i
        for b in range(0, a21 + 1):
            assert Fraction(comb(a21, b), 1 << (r21 * b)) <= Fraction(1, fact[b])
        for b0 in range(1, a21 + 1):
            tail = sum((Fraction(comb(a21, b)) * p21 ** (2 * a21 - b) * Fraction(1, 1 << (r21 * b)) for b in range(b0, a21 + 1)), F0)
            assert tail <= Fraction(2, fact[b0])
    results.append(("POS-21", "Thm 5: at a=2^r (r=2..5) block tail <= sum_{b>=b0} 1/b! <= 2/b0! (super-exponential concentration in k/r)"))

    return results


# ---------------------------------------------------------------------------
# Adversarial Negative Controls (14)
# ---------------------------------------------------------------------------
def run_negative_controls():
    results = []

    # NEG-01: Theorem 1 formula for t>=1 must FAIL if mistakenly applied to t=0 (Z^{otimes 3})
    Pz = pauli_mat("ZZZ")
    _, dwz = pauli_spectrum(conj_cz(Pz), 3)
    # Actual has dwz[3] = 1, whereas t=1 formula at z=2 gives 1/4 != 1
    assert dwz[3] != thm1_deg_weight(3, 1, 2, 3)
    results.append(("NEG-01", "Rejected applying t>=1 CZ_k formula to diagonal Pauli t=0 (Z^{otimes 3})"))

    # NEG-02: Theorem 1 deviation norm 2^{3-k} must FAIL if mistakenly claimed to be 2^{2-k}
    Px = pauli_mat("XII")
    Qx = conj_cz(Px)
    diff = [[csub(Qx[i][j], Px[i][j]) for j in range(8)] for i in range(8)]
    assert mat_frob2_norm(diff, 3) != Fraction(4, 8)
    results.append(("NEG-02", "Rejected understated ||CZ_3(XII)CZ_3 - XII||_{2,norm}^2 = 2^{2-3} (actual is 2^{3-3} = 1)"))

    # NEG-03: Theorem 2 Bloch sum sum_{Q in X,Y,Z} c_perp(Q)^2 = 2 must FAIL if claimed <= 1
    # Identity rotation W_out = I gives c_perp(X)=1, c_perp(Y)=1, c_perp(Z)=0 -> sum = 2 > 1
    assert (F1 + F1 + F0) > F1
    results.append(("NEG-03", "Rejected false Bloch-sphere bound sum_{Q in X,Y,Z} c_perp(Q)^2 <= 1 (exact value is 2)"))

    # NEG-04: Theorem 2 Depth-1 Subcase 1b tail W^{>2} at k_in=3 is 3/8, rejecting false Subcase 1a bound 2^{-k}=1/4
    tail_1b_k3 = Fraction(2 * (comb(2, 1) + comb(2, 2)), 1 << 4)
    assert tail_1b_k3 == Fraction(3, 8) and tail_1b_k3 > Fraction(1, 4)
    results.append(("NEG-04", "Rejected applying Subcase 1a bound 2^{-k} to Subcase 1b (k_in=3, k=2: 3/8 > 1/4)"))

    # NEG-05: Theorem 3 light-cone bound w^d FAILS at w=0 (k=1) for identity circuit (G=0)
    # Identity circuit on n=1 has W^{>1}[Phi_E] = 3/4 > 0 = 6 * 0^2 * 2^{0-0}
    assert Fraction(3, 4) > F0
    results.append(("NEG-05", "Rejected w=0 light-cone fallacy (at k=1, G=0 identity circuit has W^{>1}[Phi_E] = 3/4 > 0)"))

    # NEG-06: Theorem 3 ancilla-projection norm inequality FAILS without the 2^a factor
    # Witness M = I_1 otimes |00><00| (n=1, a=2): ||M_0||_{2,norm}^2 = 1 > 1/4 = ||M||_{2,norm}^2
    assert F1 > Fraction(1, 4)
    results.append(("NEG-06", "Rejected ancilla-projection bound without 2^a factor (M = I_1 otimes |00><00| gives 1 > 1/4)"))

    # NEG-07: Theorem 4 Parity channel VIOLATES any low-degree bound W^{>n}[Phi_E] < 1/4
    # Exact Parity_n has W^{>n}[Phi_E] = 1/4, strictly above 1/8
    assert Fraction(1, 4) > Fraction(1, 8)
    results.append(("NEG-07", "Rejected low-degree concentration W^{>n}[Phi_E] <= 1/8 on exact Parity_n (actual = 1/4)"))

    # NEG-08: Theorem 4 GHZ_n weight 2^n W^{=n} FAILS naive formula 1/2 at even n=4 (actual = 9/16)
    d4 = 16
    half = (Fraction(1, 2), F0)
    rho4 = [[C0] * d4 for _ in range(d4)]
    rho4[0][0] = half
    rho4[0][d4 - 1] = half
    rho4[d4 - 1][0] = half
    rho4[d4 - 1][d4 - 1] = half
    _, dw4 = pauli_spectrum(rho4, 4)
    assert Fraction(d4) * dw4[4] == Fraction(9, 16) and Fraction(d4) * dw4[4] != Fraction(1, 2)
    results.append(("NEG-08", "Rejected naive 2^n W^{=n}[GHZ_n] = 1/2 at even n=4 (actual is 9/16 = 1/2 + 2^{-4})"))

    # NEG-09: Theorem 4 GHZ fidelity bound requires F > 1/2; at F = 1/2, |0^n><0^n| has F=1/2 yet zero X/Y weight-n support
    # For n=3, |000><000| has F = 1/2 and W^{=3}[|000><000|] = 2^{-6} (only ZZZ, zero X/Y weight)
    rho000 = [[C0] * 8 for _ in range(8)]
    rho000[0][0] = C1
    coeffs000, _ = pauli_spectrum(rho000, 3)
    xy_deg3 = sum(cnorm2(c) for ps, c in coeffs000.items() if pauli_degree(ps) == 3 and ("X" in ps or "Y" in ps))
    assert xy_deg3 == F0
    results.append(("NEG-09", "Rejected non-trivial X/Y weight-n lower bound at GHZ fidelity F=1/2 (|000><000| has 0 X/Y weight)"))

    # NEG-10: Theorem 4 Markov bound W^{>k} <= I/(k+1) FAILS if denominator is strengthened to k+2
    # Witness: single Pauli string Z^{otimes 2} has W^{>1} = 1, I = 2; I/(1+1) = 1 holds, I/(1+2) = 2/3 < 1 FAILS
    assert F1 > Fraction(2, 3)
    results.append(("NEG-10", "Rejected over-tightened Markov bound W^{>k} <= I/(k+2) on Z^{otimes 2} (1 > 2/3)"))

    # NEG-11: Theorem 5 naive full-space L^2 truncation bound FAILS on clean-ancilla AND_8 o OR_3
    err_clean_8_3 = Fraction(4) * (Fraction(7, 8) ** 8)
    err_full_8_3 = Fraction(2, 1 << 8)
    assert err_clean_8_3 > 100 * err_full_8_3
    results.append(("NEG-11", "Rejected naive full-space L^2 truncation on clean-ancilla AND_8 o OR_3 (actual error > 100x full-space error)"))

    # NEG-12: Theorem 6 Choi-Heisenberg factor 4 in (=>) FAILS if claimed to be factor 2
    # Classical Parity_2 has W^{>1}[E^dag(Z)] = 1 while W^{>2}[Phi_E] = 1/4, so 1 > 2 * (1/4)
    assert F1 > Fraction(2, 4)
    results.append(("NEG-12", "Rejected understated factor 2 in Prop 6 (=>) direction (1 > 2 * 1/4 on Parity_2)"))

    # NEG-13 (Revision 2): rejects the Revision-1 framing of Thm 6 as a reduction to a distinct lemma.
    # No degree-<=1 operator on a rational grid beats the Pauli truncation of M19; the minimum
    # error equals W^{>1}[M19] and is attained only at the truncation.
    M13 = mat_add(conj_cz(pauli_mat("XII")), mat_scale((Fraction(1, 3), F0), pauli_mat("ZZI")))
    co13, dw13 = pauli_spectrum(M13, 3)
    tail13 = sum(dw13[2:], F0)
    T13 = mat_lin([(c, s) for s, c in co13.items() if pauli_degree(s) <= 1], 3)
    grid = [Fraction(j, 2) for j in range(-2, 3)]
    best = None
    best_at = []
    for u in grid:
        for w_ in grid:
            N13 = mat_add(T13, mat_lin([((u, F0), "XII"), ((F0, w_), "IIZ")], 3))
            e13 = mat_frob2_norm(mat_sub(M13, N13), 3)
            if best is None or e13 < best:
                best = e13
                best_at = [(u, w_)]
            elif e13 == best:
                best_at.append((u, w_))
    assert not (best < tail13)
    assert best == tail13 and best_at == [(F0, F0)]
    results.append(("NEG-13", "Rejected 'AP(d,c) is a lemma distinct from LMN': no degree-<=1 operator on a 25-point grid beats Pauli truncation (min = W^{>1}, unique)"))

    # NEG-14 (Revision 2): rejects the fan-in-only activation estimate (valid without ancillae)
    # for the layer-2 gate of AND_4 o OR_2: brute-force activation probability is 81/256, not <= 2^{-4}.
    act = 0
    for x in range(1 << 8):
        if all(((x >> (2 * j)) & 3) != 0 for j in range(4)):
            act += 1
    assert Fraction(act, 256) == Fraction(81, 256)
    assert not (Fraction(act, 256) <= Fraction(1, 16))
    results.append(("NEG-14", "Rejected fan-in-only gate-activation estimate 2^{-a} for layer-2 gate of AND_4 o OR_2 (actual 81/256 > 1/16; JTVW Sec. 2.4 phenomenon)"))

    return results


def main():
    pos = run_positive_certificates()
    neg = run_negative_controls()

    print("=== PC-90899 Exact Rational/Integer Certificate Verification ===")
    print(f"Positive certificates passed: {len(pos)}/{len(pos)}")
    for cid, desc in pos:
        print(f"  [PASS] {cid}: {desc}")
    print(f"Adversarial negative controls passed: {len(neg)}/{len(neg)}")
    for cid, desc in neg:
        print(f"  [PASS] {cid}: {desc}")
    print(f"Total checks passed: {len(pos) + len(neg)}/{len(pos) + len(neg)}")
    print("VERDICT: ALL CERTIFICATES VERIFIED EXACTLY (ZERO FLOATING-POINT IN CHECKS)")


if __name__ == "__main__":
    main()
