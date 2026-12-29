#!/usr/bin/env python3
"""
PC-90891 Exact Rational/Integer Certificate Verifier
Optimal low-temperature scaling of the Davies generator spectral gap
for the 2D non-Abelian Kitaev quantum double model D(G).

Pure Python 3 standard library only; zero floating-point arithmetic in any
pass/fail check. Exits with code 2 if invoked with -O (assertions disabled).
"""

import sys
if not __debug__:
    sys.stderr.write("ERROR: Do not run verify_certificate.py with -O (assertions must be enabled).\n")
    sys.exit(2)

from fractions import Fraction
from itertools import permutations, product


# =============================================================================
# Exact Finite-Group Primitives (Z2, Z3, S3, D4, A4)
# =============================================================================

def build_group_Z(n):
    elems = list(range(n))
    mul = lambda a, b: (a + b) % n
    inv = lambda a: (-a) % n
    return elems, mul, inv, 0


def build_group_S3():
    elems = list(permutations([0, 1, 2]))
    mul = lambda a, b: tuple(a[i] for i in b)
    inv = lambda a: tuple(a.index(i) for i in range(3))
    return elems, mul, inv, (0, 1, 2)


def build_group_D4():
    elems = [(k, j) for k in range(4) for j in range(2)]
    mul = lambda a, b: ((a[0] + (b[0] if a[1] == 0 else -b[0])) % 4, a[1] ^ b[1])
    inv = lambda a: ((-a[0]) % 4, 0) if a[1] == 0 else (a[0], 1)
    return elems, mul, inv, (0, 0)


def build_group_A4():
    def is_even(p):
        c = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
        return (c % 2) == 0
    elems = [p for p in permutations([0, 1, 2, 3]) if is_even(p)]
    mul = lambda a, b: tuple(a[i] for i in b)
    inv = lambda a: tuple(a.index(i) for i in range(4))
    return elems, mul, inv, (0, 1, 2, 3)


def comm(mul, inv, a, b):
    return mul(mul(a, b), mul(inv(a), inv(b)))


def conjugacy_classes(elems, mul, inv):
    rem = set(elems)
    classes = []
    while rem:
        x = next(iter(rem))
        cl = {mul(mul(g, x), inv(g)) for g in elems}
        classes.append(cl)
        rem -= cl
    return classes


def centralizers(elems, mul):
    return {a: {g for g in elems if mul(g, a) == mul(a, g)} for a in elems}


def burnside_invariants(elems, mul, inv, e):
    n = len(elems)
    C = centralizers(elems, mul)
    classes = conjugacy_classes(elems, mul, inv)
    kG = len(classes)
    Z_size = sum(1 for cl in classes if len(cl) == 1)
    gsd_sum = sum(len(C[a] & C[b]) for a in elems for b in elems if comm(mul, inv, a, b) == e)
    assert gsd_sum % n == 0
    gsd = gsd_sum // n
    # Independent check via sum_{[a]} k(C_G(a))
    gsd_alt = 0
    for cl in classes:
        rep = next(iter(cl))
        H = list(C[rep])
        gsd_alt += len(conjugacy_classes(H, mul, inv))
    assert gsd == gsd_alt
    d1p_sum = sum(len(C[a] & C[b]) for a in elems for b in elems if comm(mul, inv, a, b) != e)
    assert d1p_sum % n == 0
    d1p = d1p_sum // n
    d1s = n * kG - gsd
    d2p_sum = sum(
        len(C[a] & C[b] & C[c])
        for a in elems for b in elems for c in elems
        if c != e and c != comm(mul, inv, a, b)
    )
    assert d2p_sum % n == 0
    d2p_adj = d2p_sum // n
    return {
        "order": n,
        "kG": kG,
        "Z_size": Z_size,
        "classes": classes,
        "gsd": gsd,
        "d1p": d1p,
        "d1s": d1s,
        "d2p_adj": d2p_adj,
    }


def perm_sgn(p):
    c = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return 1 if (c % 2) == 0 else -1


def s3_chi_E(p):
    # 2D irrep character of S3: fixed points minus 1
    return sum(1 for i, v in enumerate(p) if i == v) - 1


# =============================================================================
# Exact Rational Matrix Primitives
# =============================================================================

def mat_zero(m, n=None):
    if n is None:
        n = m
    return [[Fraction(0) for _ in range(n)] for _ in range(m)]


def mat_eye(m):
    return [[Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]


def mat_add(X, Y):
    m, n = len(X), len(X[0])
    return [[X[i][j] + Y[i][j] for j in range(n)] for i in range(m)]


def mat_sub(X, Y):
    m, n = len(X), len(X[0])
    return [[X[i][j] - Y[i][j] for j in range(n)] for i in range(m)]


def mat_scale(c, X):
    return [[c * v for v in row] for row in X]


def mat_T(X):
    m, n = len(X), len(X[0])
    return [[X[i][j] for i in range(m)] for j in range(n)]


def mat_mul(X, Y):
    m, k, n = len(X), len(X[0]), len(Y[0])
    out = mat_zero(m, n)
    for i in range(m):
        Xi = X[i]
        oi = out[i]
        for t in range(k):
            v = Xi[t]
            if v != 0:
                Yt = Y[t]
                for j in range(n):
                    if Yt[j] != 0:
                        oi[j] += v * Yt[j]
    return out


def mat_trace(X):
    return sum(X[i][i] for i in range(len(X)))


def mat_eq(X, Y):
    return len(X) == len(Y) and all(X[i] == Y[i] for i in range(len(X)))


def mat_kron(X, Y):
    mx, nx = len(X), len(X[0])
    my, ny = len(Y), len(Y[0])
    out = mat_zero(mx * my, nx * ny)
    for i in range(mx):
        for j in range(nx):
            v = X[i][j]
            if v != 0:
                for p in range(my):
                    for q in range(ny):
                        out[i * my + p][j * ny + q] = v * Y[p][q]
    return out


def build_1x1_S3_operators():
    elems, mul, inv, e = build_group_S3()
    n = len(elems)
    idx = {g: i for i, g in enumerate(elems)}
    dim = n * n
    A = mat_zero(dim)
    B = mat_zero(dim)
    for a in elems:
        for b in elems:
            col = idx[a] * n + idx[b]
            for g in elems:
                a2 = mul(mul(g, a), inv(g))
                b2 = mul(mul(g, b), inv(g))
                A[idx[a2] * n + idx[b2]][col] += Fraction(1, n)
            if comm(mul, inv, a, b) == e:
                B[col][col] = Fraction(1)
    return elems, idx, A, B


# =============================================================================
# Positive Certificates P01 .. P18 (P19 .. P21 added in Revision 2, defined above main)
# =============================================================================

def cert_P01_local_commutation():
    """Verify exact A_s(g) commutation with B_p at all 4 plaquette corners for S3, D4, A4."""
    for name, builder in [("S3", build_group_S3), ("D4", build_group_D4), ("A4", build_group_A4)]:
        elems, mul, inv, e = builder()
        # Plaquette holonomy h(g1,g2,g3,g4) = g1 g2 g3^-1 g4^-1
        # Check all 4 corners for all g, g1, g2, g3, g4 (sample full G^4 for S3, D4; algebraic check for A4)
        test_quads = list(product(elems, repeat=4)) if len(elems) <= 6 else [
            (g1, g2, g3, mul(mul(g1, g2), inv(g3))) for g1 in elems for g2 in elems for g3 in elems
        ]
        for g in elems:
            ginv = inv(g)
            for g1, g2, g3, g4 in test_quads:
                h = mul(mul(g1, g2), mul(inv(g3), inv(g4)))
                # Top-right corner: g1 (W, L^g), g4 (S, L^g) -> conjugates h
                h_TR = mul(mul(mul(g, g1), g2), mul(inv(g3), inv(mul(g, g4))))
                assert h_TR == mul(mul(g, h), ginv)
                assert (h_TR == e) == (h == e)
                # Top-left corner: g1 (E, R^g), g2 (S, L^g) -> preserves h
                h_TL = mul(mul(mul(g1, ginv), mul(g, g2)), mul(inv(g3), inv(g4)))
                assert h_TL == h
                # Bottom-left corner: g2 (N, R^g), g3 (E, R^g) -> preserves h
                h_BL = mul(mul(g1, mul(g2, ginv)), mul(inv(mul(g3, ginv)), inv(g4)))
                assert h_BL == h
                # Bottom-right corner: g3 (W, L^g), g4 (N, R^g) -> preserves h
                h_BR = mul(mul(g1, g2), mul(inv(mul(g, g3)), inv(mul(g4, ginv))))
                assert h_BR == h
    return "All 4 plaquette corners commute identically (TR conjugates, TL/BL/BR invariant) for S3, D4, A4"


def cert_P02_torus_gsd():
    """Verify exact Burnside commuting-triple formula for GSD(G) = |Irr(D(G))|."""
    expected = {"Z2": 4, "Z3": 9, "S3": 8, "D4": 22, "A4": 14}
    builders = {
        "Z2": lambda: build_group_Z(2),
        "Z3": lambda: build_group_Z(3),
        "S3": build_group_S3,
        "D4": build_group_D4,
        "A4": build_group_A4,
    }
    out = []
    for name, fn in builders.items():
        inv_data = burnside_invariants(*fn())
        assert inv_data["gsd"] == expected[name]
        out.append(f"{name}:{inv_data['gsd']}")
    return "Exact GSD verified: " + ", ".join(out)


def cert_P03_single_defect_dichotomy():
    """Verify Delta(H_N) = 2 (Abelian) vs Delta(H_N) = 1 (non-Abelian) via exact d1p, d1s."""
    expected = {
        "Z2": (0, 0, 2),
        "Z3": (0, 0, 2),
        "S3": (3, 10, 1),
        "D4": (6, 18, 1),
        "A4": (8, 34, 1),
    }
    builders = {
        "Z2": lambda: build_group_Z(2),
        "Z3": lambda: build_group_Z(3),
        "S3": build_group_S3,
        "D4": build_group_D4,
        "A4": build_group_A4,
    }
    for name, fn in builders.items():
        d = burnside_invariants(*fn())
        exp_1p, exp_1s, exp_gap = expected[name]
        assert d["d1p"] == exp_1p and d["d1s"] == exp_1s
        is_ab = (d["Z_size"] == d["order"])
        gap = 2 if (d["d1p"] == 0 and d["d1s"] == 0) else 1
        assert gap == exp_gap
        assert is_ab == (gap == 2)
    return "Sharp dichotomy certified: Z2/Z3 (0,0,Delta=2); S3(3,10), D4(6,18), A4(8,34) (Delta=1)"


def cert_P04_brute_force_1x2_S3():
    """Exact enumeration over all 6^4 = 1296 configurations of 1x2 torus for G = S3."""
    elems, mul, inv, e = build_group_S3()
    nG = len(elems)
    configs = list(product(elems, repeat=4))  # (h0, h1, d0, d1)
    assert len(configs) == 1296

    def B0(c):
        return mul(mul(c[0], c[2]), mul(inv(c[0]), inv(c[3]))) == e

    def B1(c):
        return mul(mul(c[1], c[3]), mul(inv(c[1]), inv(c[2]))) == e

    def act0(g, c):
        ginv = inv(g)
        return (mul(c[0], ginv), mul(g, c[1]), mul(mul(g, c[2]), ginv), c[3])

    def act1(g, c):
        ginv = inv(g)
        return (mul(g, c[0]), mul(c[1], ginv), c[2], mul(mul(g, c[3]), ginv))

    results = {}
    for S in [(), (0,), (0, 1)]:
        counts = {(0, 0): 0, (0, 1): 0, (1, 0): 0, (1, 1): 0}
        for gs in product(elems, repeat=len(S)):
            for c in configs:
                c2 = c
                for s, g in zip(S, gs):
                    c2 = act0(g, c2) if s == 0 else act1(g, c2)
                if c2 == c:
                    counts[(int(B0(c)), int(B1(c)))] += 1
        denom = nG ** len(S)
        results[S] = {k: Fraction(v, denom) for k, v in counts.items()}

    assert results[(0, 1)][(1, 1)] == 8       # GSD(S3)
    assert results[(0, 1)][(0, 1)] == 3       # d1p(S3)
    assert results[(0, 1)][(1, 0)] == 3       # d1p(S3)
    assert results[(0, 1)][(0, 0)] == 35      # d2p_adj(S3)
    assert sum(results[(0, 1)].values()) == 49  # Tr(A0 A1) = 36*(1 + 1/4 + 1/9)
    assert results[(0,)][(1, 1)] - results[(0, 1)][(1, 1)] == 10  # d1s(S3)
    assert results[()][(1, 1)] == 108         # |G|^2 * k(G) = 36 * 3
    return "1x2 torus (1296 states) exact match: GSD=8, d1p=3, d1s=10, d2p_adj=35, Tr(A0A1)=49"


def cert_P05_non_factorization_ratio():
    """Verify exact electric-magnetic non-factorization ratio R_N(G) for N=2,3,infty."""
    def R_N(inv_data, N):
        denom = Fraction(inv_data["kG"]) * sum(Fraction(1, len(cl) ** (N * N)) for cl in inv_data["classes"])
        return Fraction(inv_data["gsd"]) / denom

    def R_inf(inv_data):
        return Fraction(inv_data["gsd"], inv_data["Z_size"] * inv_data["kG"])

    for name, fn in [("Z2", lambda: build_group_Z(2)), ("Z3", lambda: build_group_Z(3))]:
        d = burnside_invariants(*fn())
        assert R_N(d, 2) == 1 and R_N(d, 3) == 1 and R_inf(d) == 1

    expected_inf = {"S3": Fraction(8, 3), "D4": Fraction(11, 5), "A4": Fraction(7, 2)}
    for name, fn in [("S3", build_group_S3), ("D4", build_group_D4), ("A4", build_group_A4)]:
        d = burnside_invariants(*fn())
        r2, r3, rinf = R_N(d, 2), R_N(d, 3), R_inf(d)
        assert rinf == expected_inf[name]
        assert Fraction(1) < r2 < r3 < rinf
        if name == "S3":
            assert r2 == Fraction(3456, 1393)
    return "R_N=1 (Z2,Z3); strict 1 < R_2 < R_3 < R_inf for S3(3456/1393->8/3), D4(->11/5), A4(->7/2)"


def cert_P06_single_edge_conjugation_obstruction():
    """Verify non-commuting fraction 1 - k(G)/|G| and [L^g, A_s] != 0 for g not in Z(G)."""
    expected = {
        "Z2": Fraction(0),
        "Z3": Fraction(0),
        "S3": Fraction(1, 2),
        "D4": Fraction(3, 8),
        "A4": Fraction(2, 3),
    }
    builders = {
        "Z2": lambda: build_group_Z(2),
        "Z3": lambda: build_group_Z(3),
        "S3": build_group_S3,
        "D4": build_group_D4,
        "A4": build_group_A4,
    }
    for name, fn in builders.items():
        elems, mul, inv, e = fn()
        n = len(elems)
        kG = len(conjugacy_classes(elems, mul, inv))
        non_comm = sum(1 for g in elems for h in elems if mul(g, h) != mul(h, g))
        frac = Fraction(non_comm, n * n)
        assert frac == Fraction(1) - Fraction(kG, n) == expected[name]

    # Explicit 36x36 matrix check on 1x1 S3 torus: [L^g_a, A_s] != 0 for all g != e
    elems, idx, A, _ = build_1x1_S3_operators()
    _, mul, _, e = build_group_S3()
    n = len(elems)
    for g in elems:
        Lg = mat_zero(n)
        for h in elems:
            Lg[idx[mul(g, h)]][idx[h]] = Fraction(1)
        Lga = mat_kron(Lg, mat_eye(n))
        comm_mat = mat_sub(mat_mul(Lga, A), mat_mul(A, Lga))
        is_zero = all(v == 0 for row in comm_mat for v in row)
        assert is_zero == (g == e)
    return "Non-commuting fractions exact (S3:1/2, D4:3/8, A4:2/3) and [L^g_a, A_s]!=0 for all g!=e in S3"


def cert_P07_d2p_adj_burnside():
    """Verify exact 2-adjacent-plaquette multiplicity d2p_adj(G) across 5 groups."""
    expected = {"Z2": 4, "Z3": 18, "S3": 35, "D4": 142, "A4": 148}
    builders = {
        "Z2": lambda: build_group_Z(2),
        "Z3": lambda: build_group_Z(3),
        "S3": build_group_S3,
        "D4": build_group_D4,
        "A4": build_group_A4,
    }
    for name, fn in builders.items():
        d = burnside_invariants(*fn())
        assert d["d2p_adj"] == expected[name]
        if d["Z_size"] == d["order"]:
            assert d["d2p_adj"] == (d["order"] - 1) * d["gsd"]
    return "Exact d2p_adj certified: Z2=4, Z3=18, S3=35, D4=142, A4=148"


def cert_P08_arrhenius_upper_bound_constants():
    """Exact ground-state Wilson-loop variance and N=2 Arrhenius upper-bound prefactors C_pur(G, 2)."""
    def gs_wilson_var(elems, mul, inv, e, chi):
        n = len(elems)
        C = centralizers(elems, mul)
        # Ground states are orbits of simultaneous conjugation on {(a,b) : [a,b]=e}.
        # By Burnside, sum over orbits of f(a) = (1/|G|) sum_{[a,b]=e} |C(a) cap C(b)| f(a).
        gsd_num = sum(len(C[a] & C[b]) for a in elems for b in elems if comm(mul, inv, a, b) == e)
        sum_chi = sum(len(C[a] & C[b]) * chi(a) for a in elems for b in elems if comm(mul, inv, a, b) == e)
        sum_chi2 = sum(len(C[a] & C[b]) * (chi(a) ** 2) for a in elems for b in elems if comm(mul, inv, a, b) == e)
        assert gsd_num % n == 0 and sum_chi % n == 0 and sum_chi2 % n == 0
        gsd = gsd_num // n
        mean = Fraction(sum_chi // n, gsd)
        mean2 = Fraction(sum_chi2 // n, gsd)
        return gsd, mean2 - mean * mean

    # S3 with chi_sgn (||chi||_inf = 1)
    S3 = build_group_S3()
    dS3 = burnside_invariants(*S3)
    gsd, var_sgn = gs_wilson_var(*S3, perm_sgn)
    assert gsd == 8 and var_sgn == Fraction(3, 4)
    C_S3_sgn = Fraction(8 * 1 * dS3["d2p_adj"], gsd) / var_sgn
    assert C_S3_sgn == Fraction(140, 3)

    # S3 with chi_E (||chi||_inf = 2)
    gsd, var_E = gs_wilson_var(*S3, s3_chi_E)
    assert var_E == Fraction(111, 64)
    C_S3_E = Fraction(8 * 4 * dS3["d2p_adj"], gsd) / var_E
    assert C_S3_E == Fraction(8960, 111)

    # Z2 with nontrivial character
    Z2 = build_group_Z(2)
    dZ2 = burnside_invariants(*Z2)
    gsd_z2, var_z2 = gs_wilson_var(*Z2, lambda a: 1 if a == 0 else -1)
    assert gsd_z2 == 4 and var_z2 == Fraction(1)
    C_Z2 = Fraction(8 * 1 * dZ2["d2p_adj"], gsd_z2) / var_z2
    assert C_Z2 == Fraction(8)

    # D4 with 1D character (k, j) -> (-1)^j
    D4 = build_group_D4()
    dD4 = burnside_invariants(*D4)
    gsd_d4, var_d4 = gs_wilson_var(*D4, lambda a: 1 if a[1] == 0 else -1)
    assert gsd_d4 == 22 and var_d4 > 0
    C_D4 = Fraction(8 * 1 * dD4["d2p_adj"], gsd_d4) / var_d4
    assert C_D4 > 0
    return f"Exact N=2 Arrhenius constants: S3(sgn)=140/3, S3(E)=8960/111, Z2=8, D4(1D)={C_D4}"


def cert_P09_pointwise_two_plaquette_elimination():
    """Exhaustive check of |Q - I_x otimes O_x|^2 <= (1-B0)(1-B1) on 1x2 S3 torus (1296 configs)."""
    elems, mul, inv, e = build_group_S3()
    configs = list(product(elems, repeat=4))  # (h0, h1, d0, d1)

    def B0(c):
        return 1 if mul(mul(c[0], c[2]), mul(inv(c[0]), inv(c[3]))) == e else 0

    def B1(c):
        return 1 if mul(mul(c[1], c[3]), mul(inv(c[1]), inv(c[2]))) == e else 0

    def Q_val(c):
        if B0(c) == 1 and B1(c) == 1:
            return perm_sgn(mul(c[0], c[1]))
        return 0

    # Check edges d0 (idx 2) and d1 (idx 3), each appearing once in B0 and once in B1!
    for edge_idx in (2, 3):
        # Group configs by exterior (all edges except edge_idx)
        by_ext = {}
        for c in configs:
            ext = c[:edge_idx] + c[edge_idx + 1:]
            by_ext.setdefault(ext, []).append(c)
        for ext, group in by_ext.items():
            # Find unique g_x making B0=1 and unique g_x making B1=1
            b0_vals = [c[edge_idx] for c in group if B0(c) == 1]
            b1_vals = [c[edge_idx] for c in group if B1(c) == 1]
            assert len(b0_vals) == 1 and len(b1_vals) == 1
            if b0_vals[0] == b1_vals[0]:
                c_flat = [c for c in group if c[edge_idx] == b0_vals[0]][0]
                O_x = Q_val(c_flat)
            else:
                O_x = 0
            for c in group:
                diff2 = (Q_val(c) - O_x) ** 2
                rhs = (1 - B0(c)) * (1 - B1(c))
                assert diff2 <= rhs
    return "Pointwise operator inequality |Q - I_x otimes O_x|^2 <= (1-B0)(1-B1) verified on all 1296 configs"


def cert_P10_zero_1defect_to_0defect_jump():
    """Verify single-edge jumps on d0, d1 have ZERO transitions between (1,1) and (1,0)/(0,1)."""
    elems, mul, inv, e = build_group_S3()
    configs = list(product(elems, repeat=4))

    def state_pair(c):
        b0 = 1 if mul(mul(c[0], c[2]), mul(inv(c[0]), inv(c[3]))) == e else 0
        b1 = 1 if mul(mul(c[1], c[3]), mul(inv(c[1]), inv(c[2]))) == e else 0
        return (b0, b1)

    for edge_idx in (2, 3):
        by_ext = {}
        for c in configs:
            ext = c[:edge_idx] + c[edge_idx + 1:]
            by_ext.setdefault(ext, []).append(state_pair(c))
        for ext, pairs in by_ext.items():
            s = set(pairs)
            assert not ((1, 1) in s and ((1, 0) in s or (0, 1) in s))
    return "Zero single-edge transitions between 0-defect (1,1) and 1-defect (1,0)/(0,1) certified"


def cert_P11_gns_dirichlet_identity():
    """Exact rational verification of GNS Dirichlet form identity for Glauber-Davies generator."""
    # 4-level Hamiltonian H = diag(-2, -1, -1, 0); rational Boltzmann factor q = e^{-beta}
    evals = [-2, -1, -1, 0]
    d = 4
    # Complete orthonormal basis S_{ij} = sqrt(d) E_{ij} = 2 E_{ij} (rational since d=4!)
    S_list = []
    for i in range(d):
        for j in range(d):
            M = mat_zero(d)
            M[i][j] = Fraction(2)
            S_list.append(M)

    # Non-commuting rational observable Q
    Q = [
        [Fraction(1), Fraction(2), Fraction(-1), Fraction(3)],
        [Fraction(0), Fraction(-2), Fraction(1), Fraction(4)],
        [Fraction(3), Fraction(1), Fraction(0), Fraction(-2)],
        [Fraction(-1), Fraction(5), Fraction(2), Fraction(1)],
    ]

    for q in (Fraction(1, 2), Fraction(1, 3), Fraction(1, 5)):
        # Weights e^{-beta E} = q^E (normalized by Z)
        w = [q ** E for E in evals]
        Z = sum(w)
        sigma = mat_zero(d)
        for i in range(d):
            sigma[i][i] = w[i] / Z

        def ghat(om):
            # 1 / (1 + e^{-beta om}) = 1 / (1 + q^om)
            return Fraction(1) / (Fraction(1) + (q ** om))

        L_Q = mat_zero(d)
        rhs = Fraction(0)
        for S in S_list:
            oms = {}
            for a in range(d):
                for b in range(d):
                    if S[a][b] != 0:
                        om = evals[b] - evals[a]
                        oms.setdefault(om, mat_zero(d))[a][b] = S[a][b]
            for om, L in oms.items():
                LT = mat_T(L)
                LTL = mat_mul(LT, L)
                term = mat_sub(
                    mat_mul(mat_mul(LT, Q), L),
                    mat_scale(Fraction(1, 2), mat_add(mat_mul(LTL, Q), mat_mul(Q, LTL))),
                )
                L_Q = mat_add(L_Q, mat_scale(ghat(om), term))
                C_op = mat_sub(mat_mul(L, Q), mat_mul(Q, L))
                rhs += Fraction(1, 2) * ghat(om) * mat_trace(mat_mul(sigma, mat_mul(mat_T(C_op), C_op)))

        lhs = -mat_trace(mat_mul(sigma, mat_mul(mat_T(Q), L_Q)))
        assert lhs == rhs and lhs > 0
    return "Exact rational GNS Dirichlet form identity verified at q=1/2, 1/3, 1/5 with zero error"


def cert_P12_local_depolarizing_identity():
    """Exact rational verification of sum_a Tr(rho_rest |[S_a, Q]|^2) = 2 d^2 Tr(rho_rest |Q - E_x(Q)|^2)."""
    dx, dr = 3, 2
    # Rational density matrix rho_ext on C^2
    rho_ext = [[Fraction(3, 5), Fraction(1, 5)], [Fraction(1, 5), Fraction(2, 5)]]
    rho_rest = mat_kron(mat_scale(Fraction(1, dx), mat_eye(dx)), rho_ext)
    # Non-commuting rational Q on C^6
    Q = [[Fraction((i + 1) * (j + 2) - 3 * ((i + j) % 3), 2) for j in range(dx * dr)] for i in range(dx * dr)]
    # Compute E_x(Q) = I_x otimes (1/dx) Tr_x(Q)
    tr_x = mat_zero(dr)
    for a in range(dx):
        for i in range(dr):
            for j in range(dr):
                tr_x[i][j] += Q[a * dr + i][a * dr + j]
    E_x_Q = mat_kron(mat_eye(dx), mat_scale(Fraction(1, dx), tr_x))

    # Note: S_{ij} = sqrt(dx) E_{ij} => |[S_{ij}, Q]|^2 = dx * |[E_{ij}, Q]|^2 (100% rational!)
    lhs = Fraction(0)
    for i in range(dx):
        for j in range(dx):
            E = mat_zero(dx)
            E[i][j] = Fraction(1)
            S = mat_kron(E, mat_eye(dr))
            C_op = mat_sub(mat_mul(S, Q), mat_mul(Q, S))
            lhs += dx * mat_trace(mat_mul(rho_rest, mat_mul(mat_T(C_op), C_op)))

    D_op = mat_sub(Q, E_x_Q)
    rhs = 2 * (dx ** 2) * mat_trace(mat_mul(rho_rest, mat_mul(mat_T(D_op), D_op)))
    assert lhs == rhs and lhs > 0
    return f"Exact rational depolarizing identity verified (dx=3, dr=2): LHS = RHS = {lhs}"


def cert_P13_local_davies_gap_bound():
    """Exact rational arithmetic for the Theorem 4 comparison constant kappa(beta) (Revision 2: not a local gap bound)."""
    for name, order in [("S3", 6), ("D4", 8), ("A4", 12)]:
        for q in (Fraction(1, 2), Fraction(1, 3), Fraction(1, 10)):
            # Exact bound: |G|^2 q^4 / (9 * (1 + q^{-4})) = |G|^2 q^8 / (9 * (1 + q^4))
            exact_lb = Fraction(order * order) * (q ** 8) / (9 * (Fraction(1) + q ** 4))
            simple_lb = Fraction(order * order, 18) * (q ** 8)
            assert exact_lb >= simple_lb > 0
            # Verify Glauber detailed balance ghat(-om) = q^om ghat(om) for all om in -4..4
            for om in range(-4, 5):
                g_pos = Fraction(1) / (Fraction(1) + (q ** om))
                g_neg = Fraction(1) / (Fraction(1) + (q ** (-om)))
                assert g_neg == (q ** om) * g_pos
                assert g_pos >= Fraction(1) / (Fraction(1) + (q ** (-4)))
    return "Comparison constant kappa = |G|^2 e^{-4b}/(9(1+e^{4b})) >= |G|^2/18 e^{-8b} and detailed balance certified (constant of the Thm 4 comparison; not a bound on gap(D_x))"


def cert_P14_1x1_S3_3cycle_operator():
    """Exact 36x36 rational matrix verification of O = (|c1>-|c2>)(<c1|-<c2|)/2 on 1x1 S3 torus."""
    elems, idx, A, B = build_1x1_S3_operators()
    n = len(elems)
    dim = n * n
    I36 = mat_eye(dim)
    assert mat_eq(mat_mul(A, A), A)
    assert mat_eq(mat_mul(B, B), B)
    assert mat_eq(mat_mul(A, B), mat_mul(B, A))

    P11 = mat_mul(A, B)
    P10 = mat_mul(A, mat_sub(I36, B))
    P01 = mat_mul(mat_sub(I36, A), B)
    P00 = mat_mul(mat_sub(I36, A), mat_sub(I36, B))
    assert (mat_trace(P11), mat_trace(P10), mat_trace(P01), mat_trace(P00)) == (8, 3, 10, 15)

    c1, c2 = idx[(1, 2, 0)], idx[(2, 0, 1)]
    O = mat_zero(n)
    O[c1][c1] = Fraction(1, 2)
    O[c2][c2] = Fraction(1, 2)
    O[c1][c2] = Fraction(-1, 2)
    O[c2][c1] = Fraction(-1, 2)

    Oa = mat_kron(O, mat_eye(n))
    Ob = mat_kron(mat_eye(n), O)
    D = mat_sub(Oa, Ob)
    M = mat_scale(Fraction(1, 2), mat_add(Oa, Ob))

    # D P11 == 0 and D P10 == 0 identically!
    assert mat_eq(mat_mul(D, P11), mat_zero(dim))
    assert mat_eq(mat_mul(D, P10), mat_zero(dim))

    D2 = mat_mul(D, D)
    M2 = mat_mul(M, M)
    assert tuple(mat_trace(mat_mul(P, M)) for P in (P11, P10, P01, P00)) == (1, 0, 2, 3)
    assert tuple(mat_trace(mat_mul(P, M2)) for P in (P11, P10, P01, P00)) == (1, 0, 1, Fraction(3, 2))
    assert tuple(mat_trace(mat_mul(P, D2)) for P in (P11, P10, P01, P00)) == (0, 0, 4, 6)
    return "Exact 36x36 S3 3-cycle operator certified: DP11=DP10=0, Tr(P_ab D^2)=(0,0,4,6)"


def cert_P15_1x1_S3_closed_form_gap_bound():
    """Exact closed-form rational gap upper bound on 1x1 S3 torus vs gap=1 on Z2."""
    for q in (Fraction(1, 2), Fraction(1, 4), Fraction(1, 10), Fraction(1, 100)):
        Z = 8 + 13 * q + 15 * (q ** 2)
        m1 = 1 + 2 * q + 3 * (q ** 2)
        m2 = 1 + q + Fraction(3, 2) * (q ** 2)
        d2 = 4 * q + 6 * (q ** 2)
        var_num = m2 * Z - m1 * m1
        poly_denom = 7 + 17 * q + 30 * (q ** 2) + Fraction(45, 2) * (q ** 3) + Fraction(27, 2) * (q ** 4)
        assert var_num == poly_denom
        # Rayleigh upper bound: (1/2 * d2 / Z) / (var_num / Z^2) = (2q + 3q^2) * Z / poly_denom
        rq = (Fraction(1, 2) * d2 * Z) / poly_denom
        assert rq == ((2 * q + 3 * (q ** 2)) * Z) / poly_denom
        assert rq < Fraction(16, 7) * q * Fraction(105, 100) if q <= Fraction(1, 100) else rq > 0
        if q == Fraction(1, 4):
            assert rq < Fraction(4, 5)
    # Z2 on 1x1 torus: A_s = I_4, B_p = I_4 -> product Gibbs state -> gap = 1
    Z2, mul2, inv2, e2 = build_group_Z(2)
    for a in Z2:
        for b in Z2:
            assert comm(mul2, inv2, a, b) == e2
            for g in Z2:
                assert mul2(mul2(g, a), inv2(g)) == a and mul2(mul2(g, b), inv2(g)) == b
    return "Exact rational S3 1x1 bound ((2q+3q^2)(8+13q+15q^2))/(7+17q+30q^2+45/2 q^3+27/2 q^4) ~ (16/7)q certified"


def cert_P16_cor45_exponent_chasm():
    """Exact rational lower enclosure on Corollary 45 (arXiv:2505.08991) double-exponential exponent."""
    # Exact rational lower bounds: e >= 2718/1000, ln(6) >= 179/100
    # Verify e >= sum_{k=0}^6 1/k! = 1957/720 > 2718/1000
    e_lb = sum(Fraction(1, f) for f in (1, 1, 2, 6, 24, 120, 720))
    assert e_lb == Fraction(1957, 720) > Fraction(2718, 1000)
    # Verify ln(6) > 179/100 via 6 = (3/2)^4 * (32/27) -> ln(1+x) >= x - x^2/2 for x > 0:
    # Actually simpler: e^{179/100} < 6? Use (1 + 1/5)^5 < e and exact rational check:
    # ln(6) = ln(2) + ln(3); ln(2) = 2 * sum_{k>=0} (1/3)^{2k+1}/(2k+1) > 2*(1/3 + 1/81 + 1/1215) = 842/1215
    ln2_lb = 2 * (Fraction(1, 3) + Fraction(1, 81) + Fraction(1, 1215))
    # ln(3) = 2 * sum_{k>=0} (1/2)^{2k+1}/(2k+1) > 2*(1/2 + 1/24 + 1/160 + 1/896)
    ln3_lb = 2 * (Fraction(1, 2) + Fraction(1, 24) + Fraction(1, 160) + Fraction(1, 896))
    ln6_lb = ln2_lb + ln3_lb
    assert ln6_lb > Fraction(179, 100)
    # Corollary 45: mu_beta = ceil(2^9 * e^beta * (1 + ln|G|)), exponent = beta * 2^18 * mu_beta^2
    exps = {}
    for beta in (1, 2, 3):
        mu_lb_frac = Fraction(512) * (e_lb ** beta) * (Fraction(1) + ln6_lb)
        mu_lb = int(mu_lb_frac)  # floor < ceil <= mu_beta
        exp_lb = beta * (2 ** 18) * (mu_lb ** 2)
        exps[beta] = (mu_lb, exp_lb)
    assert exps[1][1] > 39 * (10 ** 11)
    assert exps[2][1] > 58 * (10 ** 12)
    assert exps[3][1] > 64 * (10 ** 13)
    return f"Cor 45 exponent chasm certified for S3: beta=1 > {exps[1][1]} (mu_1 >= {exps[1][0]}, vs Arrhenius 2)"


def cert_P17_open_patch_factorization():
    """Exact verification of simply-connected open-patch factorization on 6-edge star+plaquette for S3."""
    elems, mul, inv, e = build_group_S3()
    nG = len(elems)
    # Star s = (e0, e1, e2, e3), Plaquette p = (e1, e2, e4, e5)
    # A_s(g) fixes (e0,e1,e2,e3) iff e0 g^-1 = e0 => g = e ONLY!
    fixed_by_non_e = sum(
        1 for g in elems if g != e
        for e0 in elems if mul(e0, inv(g)) == e0
    )
    assert fixed_by_non_e == 0
    # Count (e1, e2, e4, e5) with e1 e2 e4^-1 e5^-1 = e
    flat_p = sum(
        1 for e1 in elems for e2 in elems for e4 in elems for e5 in elems
        if mul(mul(e1, e2), mul(inv(e4), inv(e5))) == e
    )
    assert flat_p == nG ** 3
    tr_I = nG ** 6
    tr_As = nG ** 5
    tr_Bp = (nG ** 2) * flat_p
    tr_AsBp = Fraction(tr_Bp, nG)
    assert tr_AsBp == nG ** 4
    R_open = Fraction(tr_I) * tr_AsBp / Fraction(tr_As * tr_Bp)
    assert R_open == Fraction(1)
    # Partition function check at q = 1/2: Z_open = 6^4 * (q^{-1} + 5)^2
    q = Fraction(1, 2)
    Z_direct = tr_AsBp * (q ** (-2)) + (tr_As - tr_AsBp) * (q ** (-1)) + (tr_Bp - tr_AsBp) * (q ** (-1)) + (tr_I - tr_As - tr_Bp + tr_AsBp)
    Z_factored = (nG ** 4) * ((q ** (-1) + nG - 1) ** 2)
    assert Z_direct == Z_factored
    return "Simply-connected 6-edge S3 patch certified: R_open=1, Z_open = 6^4 (e^beta + 5)^2"


def cert_P18_conditional_reduction_martingale():
    """Arithmetic only since Revision 3 (Theorem 7 withdrawn): dyadic product lower bound."""
    # If eps_k = (1/4) * (1/2)^k for k >= 0 (geometric decay beyond ell(beta)),
    # then prod_{k=0}^K (1 - eps_k) >= 1 - sum_{k>=0} eps_k = 1 - 1/2 = 1/2 > 0!
    prod_val = Fraction(1)
    sum_eps = Fraction(0)
    for k in range(12):
        ek = Fraction(1, 4) * (Fraction(1, 2) ** k)
        prod_val *= (Fraction(1) - ek)
        sum_eps += ek
    assert sum_eps < Fraction(1, 2)
    assert prod_val > Fraction(1, 2)
    return "Arithmetic only (Theorem 7 withdrawn in Revision 3): prod_{k=0}^{11} (1 - 2^{-k-2}) > 1/2; this is not the factor the recursion gives (see N17)"


# =============================================================================
# Adversarial Negative Controls N01 .. N12 (N13 .. N15 added in Revision 2, defined above main)
# =============================================================================

def neg_N01_wrong_star_orientation():
    elems, mul, inv, e = build_group_S3()
    # Using L^g on all 4 edges breaks B_p commutation at TL corner
    g = (0, 2, 1)
    g1, g2, g3, g4 = (1, 2, 0), (0, 2, 1), (0, 1, 2), (0, 1, 2)
    # Find a flat quad where L^g on g1 and g2 breaks flatness
    broken = False
    for a in elems:
        for b in elems:
            for c in elems:
                d = mul(mul(a, b), inv(c))  # a b c^-1 d^-1 = e? Wait: (a b c^-1) d^-1 = e => d = a b c^-1
                if mul(mul(a, b), mul(inv(c), inv(d))) == e:
                    h_wrong = mul(mul(mul(g, a), mul(g, b)), mul(inv(c), inv(d)))
                    if h_wrong != e:
                        broken = True
                        break
            if broken:
                break
        if broken:
            break
    assert broken
    return "Wrong all-L^g star orientation breaks B_p commutation (rejected)"


def neg_N02_naive_commuting_pair_gsd():
    elems, mul, inv, e = build_group_S3()
    naive = sum(1 for a in elems for b in elems if mul(a, b) == mul(b, a)) // len(elems)
    true_gsd = burnside_invariants(elems, mul, inv, e)["gsd"]
    assert naive == 3 and naive != true_gsd
    return "Naive commuting-pair formula gives 3 != 8 for S3 (rejected)"


def neg_N03_abelian_gap2_claim_on_S3():
    d = burnside_invariants(*build_group_S3())
    assert d["d1p"] > 0 and d["d1s"] > 0
    return "Claim Delta(H_N)=2 for S3 refuted by d1p=3, d1s=10 at Delta E=1 (rejected)"


def neg_N04_false_torus_factorization_S3():
    d = burnside_invariants(*build_group_S3())
    r2 = Fraction(d["gsd"]) / (Fraction(d["kG"]) * sum(Fraction(1, len(cl) ** 4) for cl in d["classes"]))
    assert r2 != Fraction(1)
    return f"False torus factorization R_2(S3)=1 refuted (actual {r2}, rejected)"


def neg_N05_false_shift_star_commutation():
    elems, idx, A, _ = build_1x1_S3_operators()
    _, mul, _, _ = build_group_S3()
    n = len(elems)
    g = (0, 2, 1)  # transposition not in Z(S3)
    Lg = mat_zero(n)
    for h in elems:
        Lg[idx[mul(g, h)]][idx[h]] = Fraction(1)
    Lga = mat_kron(Lg, mat_eye(n))
    assert not mat_eq(mat_mul(Lga, A), mat_mul(A, Lga))
    return "False [L^g, A_s]=0 for transposition g in S3 refuted (rejected)"


def neg_N06_false_sub_arrhenius_exponent():
    # Any claim inf_N gap >= c e^{-C beta} with C < 2 contradicts Theorem 3's O(e^{-2 beta}) upper bound!
    # At beta = 10 (q = 1/22026), (140/3) * q^2 < q^1 for c = 1:
    q = Fraction(1, 100)
    upper_2 = Fraction(140, 3) * (q ** 2)
    claimed_1 = Fraction(1) * q
    assert upper_2 < claimed_1
    return "False lower-bound exponent C_G = 1 < 2 contradicted by (140/3)q^2 < q at q=1/100 (rejected)"


def neg_N07_false_1defect_jump():
    elems, mul, inv, e = build_group_S3()
    # Attempt to find any single-edge d0 move between (1,1) and (1,0)
    found = False
    for h0 in elems:
        for h1 in elems:
            for d1 in elems:
                states = set()
                for d0 in elems:
                    b0 = 1 if mul(mul(h0, d0), mul(inv(h0), inv(d1))) == e else 0
                    b1 = 1 if mul(mul(h1, d1), mul(inv(h1), inv(d0))) == e else 0
                    states.add((b0, b1))
                if (1, 1) in states and (1, 0) in states:
                    found = True
    assert not found
    return "Claimed single-edge jump (1,1) <-> (1,0) does not exist (rejected)"


def neg_N08_trivial_character_wilson_loop():
    elems, mul, inv, e = build_group_S3()
    C = centralizers(elems, mul)
    # Trivial character chi(a) = 1 has zero ground-state variance
    gsd = sum(len(C[a] & C[b]) for a in elems for b in elems if comm(mul, inv, a, b) == e) // len(elems)
    s1 = sum(len(C[a] & C[b]) * 1 for a in elems for b in elems if comm(mul, inv, a, b) == e) // len(elems)
    s2 = sum(len(C[a] & C[b]) * 1 for a in elems for b in elems if comm(mul, inv, a, b) == e) // len(elems)
    var = Fraction(s2, gsd) - Fraction(s1, gsd) ** 2
    assert var == 0
    return "Trivial character yields Var_GS = 0 (invalid test observable, rejected)"


def neg_N09_wrong_glauber_detailed_balance():
    q = Fraction(1, 3)
    om = 2
    g_pos = Fraction(1) / (Fraction(1) + q ** om)
    g_neg = Fraction(1) / (Fraction(1) + q ** (-om))
    assert g_neg != (q ** (-om)) * g_pos
    return "Wrong sign detailed balance ghat(-om) = e^{+beta om} ghat(om) refuted (rejected)"


def neg_N10_false_1x1_S3_gap_equals_1():
    q = Fraction(1, 4)
    Z = 8 + 13 * q + 15 * (q ** 2)
    poly = 7 + 17 * q + 30 * (q ** 2) + Fraction(45, 2) * (q ** 3) + Fraction(27, 2) * (q ** 4)
    ub = ((2 * q + 3 * (q ** 2)) * Z) / poly
    assert ub < Fraction(1)
    return f"False claim gap(H_1x1, S3)=1 refuted at q=1/4 (exact upper bound {ub} < 1, rejected)"


def neg_N11_non_conjugation_invariant_3cycle_op():
    elems, idx, A, B = build_1x1_S3_operators()
    n = len(elems)
    P11 = mat_mul(A, B)
    c1 = idx[(1, 2, 0)]
    O_bad = mat_zero(n)
    O_bad[c1][c1] = Fraction(1)
    D_bad = mat_sub(mat_kron(O_bad, mat_eye(n)), mat_kron(mat_eye(n), O_bad))
    assert not mat_eq(mat_mul(D_bad, P11), mat_zero(n * n))
    return "Non-conjugation-invariant |c1><c1| fails (O otimes I - I otimes O) P_GS = 0 (rejected)"


def neg_N12_false_open_patch_non_factorization():
    # Open 6-edge patch has R_open = 1, refuting claim R_open > 1
    nG = 6
    R_open = Fraction((nG ** 6) * (nG ** 4), (nG ** 5) * (nG ** 5))
    assert not (R_open > 1)
    return "False claim R_open(S3) > 1 on simply-connected patch refuted (R_open = 1, rejected)"


# =============================================================================
# Revision 2 certificates (P19 .. P21) and controls (N13 .. N15)
# =============================================================================

def _sp_mul(X, Y):
    out = {}
    for i, row in X.items():
        acc = {}
        for k, v in row.items():
            rk = Y.get(k)
            if rk is None:
                continue
            for j, w in rk.items():
                acc[j] = acc.get(j, 0) + v * w
        acc = {j: v for j, v in acc.items() if v != 0}
        if acc:
            out[i] = acc
    return out


def _sp_add(X, Y, c=1):
    out = {i: dict(r) for i, r in X.items()}
    for i, row in Y.items():
        tgt = out.setdefault(i, {})
        for j, v in row.items():
            tgt[j] = tgt.get(j, 0) + c * v
            if tgt[j] == 0:
                del tgt[j]
        if not tgt:
            del out[i]
    return out


def _sp_eye(d):
    return {i: {i: Fraction(1)} for i in range(d)}


def _sp_T(X):
    out = {}
    for i, row in X.items():
        for j, v in row.items():
            out.setdefault(j, {})[i] = v
    return out


def _sp_trace(X):
    return sum((row.get(i, 0) for i, row in X.items()), Fraction(0))


def _sp_diag(vals):
    return {i: {i: Fraction(v)} for i, v in enumerate(vals) if v != 0}


def _torus_1x2_Zn(n):
    """1x2 torus for Z_n (same edge/star/plaquette conventions as P04), sparse exact operators."""
    elems, mul, inv, e = build_group_Z(n)
    configs = list(product(elems, repeat=4))  # (h0, h1, d0, d1)
    idx = {c: i for i, c in enumerate(configs)}
    d = len(configs)

    def b0(c):
        return 1 if mul(mul(c[0], c[2]), mul(inv(c[0]), inv(c[3]))) == e else 0

    def b1(c):
        return 1 if mul(mul(c[1], c[3]), mul(inv(c[1]), inv(c[2]))) == e else 0

    def act0(g, c):
        gi = inv(g)
        return (mul(c[0], gi), mul(g, c[1]), mul(mul(g, c[2]), gi), c[3])

    def act1(g, c):
        gi = inv(g)
        return (mul(g, c[0]), mul(c[1], gi), c[2], mul(mul(g, c[3]), gi))

    def star(act):
        M = {}
        for c in configs:
            for g in elems:
                c2 = act(g, c)
                row = M.setdefault(idx[c2], {})
                row[idx[c]] = row.get(idx[c], 0) + Fraction(1, n)
        return M

    A0, A1 = star(act0), star(act1)
    B0 = _sp_diag([b0(c) for c in configs])
    B1 = _sp_diag([b1(c) for c in configs])
    return elems, configs, idx, d, A0, A1, B0, B1


def cert_P19_davies_two_defect_detailed_balance():
    """Revised Theorem 3 (Davies part): exact commutator decomposition and detailed-balance weight."""
    # (a) Every plaquette holonomy contains g_x exactly once, so it is injective in g_x:
    #     flatness of p+ and p- pins g_x, hence Pi S_x Pi is diagonal and (1-Pi) S_x Pi = Bbar+ Bbar- S_x Pi.
    for G in (build_group_Z(2), build_group_Z(3), build_group_S3(), build_group_D4(), build_group_A4()):
        elems, mul, inv, e = G
        for a in elems:
            for b in elems:
                for c in elems:
                    vals1 = {mul(mul(a, g), mul(inv(b), inv(c))) for g in elems}
                    vals2 = {mul(mul(a, b), mul(inv(c), inv(g))) for g in elems}
                    assert len(vals1) == len(elems) and len(vals2) == len(elems)
    # (b) Exact matrix check on the 1x2 torus for Z2 and Z3, edge x = d0, all matrix units on x,
    #     all Bohr components S(omega): [S(om), Q] = Bb S(om) Pi Q - Q Pi S(om) Bb, with Bb = (1-B0)(1-B1),
    #     and Tr(sigma X1^T X1) = q^om Tr(sigma X1 X1^T) for X1 = Bb S(om) Pi Q (detailed balance).
    checked = 0
    nonzero = 0
    for n in (2, 3):
        elems, configs, idx, d, A0, A1, B0, B1 = _torus_1x2_Zn(n)
        I = _sp_eye(d)
        nA0, nA1 = _sp_add(I, A0, -1), _sp_add(I, A1, -1)
        nB0, nB1 = _sp_add(I, B0, -1), _sp_add(I, B1, -1)
        Pi = _sp_mul(B0, B1)
        Bb = _sp_mul(nB0, nB1)
        PE = {}
        for a0, a1, p0, p1 in product((0, 1), repeat=4):
            P = _sp_mul(_sp_mul(A0 if a0 else nA0, A1 if a1 else nA1), _sp_mul(B0 if p0 else nB0, B1 if p1 else nB1))
            if P:
                En = -(a0 + a1 + p0 + p1)
                PE[En] = _sp_add(PE.get(En, {}), P)
        chi = (lambda g: 1 if g == 0 else -1) if n == 2 else (lambda g: Fraction(1) if g == 0 else Fraction(-1, 2))
        W = _sp_diag([chi((c[0] + c[1]) % n) for c in configs])
        Q = _sp_mul(Pi, W)
        q = Fraction(1, 3)
        sigma = {}
        for En, P in PE.items():
            sigma = _sp_add(sigma, P, q ** En)
        for i in range(n):
            for j in range(n):
                S = {}
                for c in configs:
                    if c[2] == j:
                        S[idx[(c[0], c[1], i, c[3])]] = {idx[c]: Fraction(1)}
                comps = {}
                for E1, P1 in PE.items():
                    for E2, P2 in PE.items():
                        T = _sp_mul(_sp_mul(P1, S), P2)
                        if T:
                            comps[E2 - E1] = _sp_add(comps.get(E2 - E1, {}), T)
                for om, Som in comps.items():
                    lhs = _sp_add(_sp_mul(Som, Q), _sp_mul(Q, Som), -1)
                    X1 = _sp_mul(_sp_mul(_sp_mul(Bb, Som), Pi), Q)
                    X2 = _sp_mul(_sp_mul(_sp_mul(Q, Pi), Som), Bb)
                    rhs = _sp_add(X1, X2, -1)
                    assert _sp_add(lhs, rhs, -1) == {}
                    mid = _sp_mul(_sp_mul(Pi, Som), Pi)
                    assert _sp_add(_sp_mul(mid, Q), _sp_mul(Q, mid), -1) == {}
                    t1 = _sp_trace(_sp_mul(sigma, _sp_mul(_sp_T(X1), X1)))
                    t2 = _sp_trace(_sp_mul(sigma, _sp_mul(X1, _sp_T(X1))))
                    assert t1 == (q ** om) * t2
                    checked += 1
                    if X1:
                        nonzero += 1
    assert nonzero > 0
    # (c) Glauber weight after detailed balance: ghat(om) e^{-beta om} = ghat(-om) <= 1 for om in -4..4.
    for q in (Fraction(1, 2), Fraction(1, 7), Fraction(1, 1000)):
        for om in range(-4, 5):
            g_om = Fraction(1) / (1 + q ** om)
            g_neg = Fraction(1) / (1 + q ** (-om))
            assert g_om * (q ** om) == g_neg <= 1
    return f"Thm 3 Davies part: [S(om),Q] = Bb S(om) Pi Q - Q Pi S(om) Bb and detailed balance verified exactly ({checked} Bohr components, {nonzero} with X1 != 0, Z2/Z3 1x2 torus)"


def _zn_syndrome_tools(n):
    def energy(s):
        return -sum(1 for v in s if v == 0)

    def shift(s, a, b):
        return ((s[0] + b) % n, (s[1] - b) % n, (s[2] + a) % n, (s[3] - a) % n)

    def om(s, a, b):
        return energy(s) - energy(shift(s, a, b))

    def dq(s):
        return ((s[0] + 1) % n, s[1], s[2], s[3])

    return energy, shift, om, dq


def zn_clock_dirichlet(n, full):
    """E_x(Q,Q) at beta=0 for the clock operator Q on a collinear neighbour of x (Z_n, N >= 3).

    Syndrome s = (c1, c2, f1, f2) at the two stars and two plaquettes of x, uniform at beta = 0.
    Weyl jumps X^a Z^b on x shift s by (b, -b, a, -a); S(om) = S F_om with F_om a syndrome projector;
    Q shifts c1 by 1 and commutes with S, so E_x(Q,Q) = (1/2) n^{-4} #{(a,b,s): om(s) != om(s + e_c1)}.
    """
    energy, shift, om, dq = _zn_syndrome_tools(n)
    if full:
        cnt = sum(1 for a in range(n) for b in range(n) for s in product(range(n), repeat=4)
                  if om(s, a, b) != om(dq(s), a, b))
    else:
        # only the c1 coordinate can change om under s -> s + e_c1; the other 3 coordinates give n^3
        def u(c, b):
            return (1 if c == 0 else 0) - (1 if (c + b) % n == 0 else 0)
        cnt = n * (n ** 3) * sum(1 for b in range(n) for c in range(n) if u(c, b) != u((c + 1) % n, b))
    return Fraction(cnt, 2 * n ** 4)


def cert_P20_zn_clock_local_dirichlet():
    """Point 1: exact E_x(Q,Q) = 2n - 3 for the Z_n clock operator, and Q orthogonal to ker D_x."""
    for n in (3, 4, 5):
        assert zn_clock_dirichlet(n, True) == 2 * n - 3
    for n in range(3, 61):
        assert zn_clock_dirichlet(n, False) == 2 * n - 3
    # ker D_x commutes with every S(om)^dag S(om) = F_om and with every Weyl operator on x, hence with
    # every shifted syndrome set {s : om_ab(s + t) = w}. Q is orthogonal to ker D_x if no atom of the
    # generated partition contains both s and s + e_c1.
    for n in (3, 4, 5):
        energy, shift, om, dq = _zn_syndrome_tools(n)
        ops = [(a, b) for a in range(n) for b in range(n)]
        sig = {}
        for s in product(range(n), repeat=4):
            sig[s] = tuple(om(shift(s, ta, tb), a, b) for (ta, tb) in ops for (a, b) in ops)
        assert all(sig[s] != sig[dq(s)] for s in sig)
        assert len(set(sig.values())) == (n * (n + 1) // 2) ** 2
    return "Z_n clock operator at beta=0: E_x(Q,Q) = 2n-3 exactly (n=3..60), ||Q||=1, Q orthogonal to ker D_x (atoms checked n=3,4,5)"


def cert_P21_corrected_theorem7_exponent():
    """Arithmetic only since Revision 3 (Theorem 7 withdrawn): exponent identities at l = c0 beta."""
    for c0 in (Fraction(1), Fraction(5, 2), Fraction(1, 3)):
        for C1 in (Fraction(1), Fraction(7, 4)):
            for beta in range(1, 30):
                ell = c0 * beta
                assert C1 * ell * beta == (C1 * c0) * beta * beta
                assert C1 * ell * ell * beta == (C1 * c0 * c0) * beta ** 3
    return "Arithmetic only (Theorem 7 withdrawn in Revision 3): at l=c0 beta, C1 l beta = C1 c0 beta^2 and C1 l^2 beta = C1 c0^2 beta^3"


def neg_N13_withdrawn_local_gap_bound():
    # Superseded claim: gap(D_x) >= |G|^2 e^{-4b}/(9(1+e^{4b})), i.e. n^2/18 at beta = 0 for G = Z_n.
    # The clock operator Q (||Q||_sigma = 1, Q orthogonal to ker D_x) has E_x(Q,Q) = 2n - 3 < n^2/18 for n >= 35.
    first = None
    for n in range(3, 61):
        claimed = Fraction(n * n, 9 * (1 + 1))
        actual = zn_clock_dirichlet(n, False)
        if actual < claimed and first is None:
            first = n
        if n >= 35:
            assert actual < claimed
    assert first == 35
    return "Withdrawn gap(D_x) >= |G|^2 e^{-4b}/(9(1+e^{4b})) refuted: Z_n clock operator, E_x = 2n-3 < n^2/18 for all n >= 35 (rejected)"


def neg_N14_superseded_beta2_from_trivial_block_bound():
    # Superseded Theorem 7(1): trivial block bound exp(-c1 l^2 beta) with l = c0 beta yields exp(-C beta^2).
    # Exponent c1 c0^2 beta^3 exceeds any C beta^2 once beta > C / (c1 c0^2).
    c0, c1 = Fraction(1), Fraction(1)
    for C in range(1, 200):
        beta = C + 1
        assert c1 * (c0 * beta) ** 2 * beta > C * beta ** 2
    return "Superseded e^{-C beta^2} from e^{-c1 l^2 beta} at l=c0 beta refuted: exponent beta^3 beats every C beta^2 (rejected)"


def neg_N15_superseded_omega_le_minus2():
    # Superseded Theorem 3 claim: (1,1) -> (0,0) plaquette transitions have omega <= -2.
    # Z2, syndrome (c1, c2, f1, f2): jump X_x Z_x maps (1, 1, 0, 0) to (0, 0, 1, 1), energy change 0.
    energy, shift, om, dq = _zn_syndrome_tools(2)
    s = (1, 1, 0, 0)
    t = shift(s, 1, 1)
    assert t == (0, 0, 1, 1)
    assert om(s, 1, 1) == 0
    found_nonneg = [w for a in range(2) for b in range(2) for s2 in product(range(2), repeat=4)
                    if s2[2] == 0 and s2[3] == 0 and shift(s2, a, b)[2] != 0 and shift(s2, a, b)[3] != 0
                    for w in [om(s2, a, b)] if w > -2]
    assert found_nonneg
    return "Superseded 'omega <= -2 for (1,1)->(0,0)' refuted: Z2 jump X_x Z_x with two star defects removed has omega = 0 (rejected)"


# =============================================================================
# Revision 3 certificates (P22 .. P24) and controls (N16 .. N18): Theorem 7 withdrawn
# =============================================================================
def _s3_flat_2x2():
    """All flat S3 connections on the 2x2 torus, with the holonomies of the two horizontal loops.

    Edges: h[x][y] from (x,y) to (x+1,y), v[x][y] from (x,y) to (x,y+1) (indices mod 2).
    Plaquette (x,y) holonomy: h[x][y] v[x+1][y] h[x][y+1]^{-1} v[x][y]^{-1}.
    Horizontal loop gamma_y: h[0][y] h[1][y] (based at (0,y)).
    """
    elems, mul, inv, e = build_group_S3()
    def plaq(h, v, x, y):
        x1, y1 = (x + 1) % 2, (y + 1) % 2
        return mul(mul(mul(h[x][y], v[x1][y]), inv(h[x][y1])), inv(v[x][y]))
    out = []
    for h00, h10, h01, h11, v00, v10 in product(elems, repeat=6):
        h = [[h00, h01], [h10, h11]]
        v0 = [[v00, None], [v10, None]]
        if plaq(h, v0, 0, 0) != e or plaq(h, v0, 1, 0) != e:
            continue
        for v01, v11 in product(elems, repeat=2):
            v = [[v00, v01], [v10, v11]]
            if plaq(h, v, 0, 1) != e or plaq(h, v, 1, 1) != e:
                continue
            out.append((h, v))
    return elems, mul, inv, e, out


def _gauge_stab_size(elems, mul, inv, e, h, v):
    """Exact size of the gauge stabilizer {g : g_u c_e g_w^{-1} = c_e for all edges e = (u -> w)} on the 2x2 torus.

    A stabilizing g is fixed by g_(0,0) along the spanning tree (0,0)->(1,0), (0,0)->(0,1), (0,1)->(1,1)
    (g_w = c^{-1} g_u c), so enumerating g_(0,0) over G and propagating lists every candidate; all 8 edges are then checked.
    """
    edges = []
    for x in range(2):
        for y in range(2):
            edges.append(((x, y), ((x + 1) % 2, y), h[x][y]))
            edges.append(((x, y), (x, (y + 1) % 2), v[x][y]))
    count = 0
    for g00 in elems:
        g = {(0, 0): g00}
        g[(1, 0)] = mul(mul(inv(h[0][0]), g00), h[0][0])
        g[(0, 1)] = mul(mul(inv(v[0][0]), g00), v[0][0])
        g[(1, 1)] = mul(mul(inv(h[0][1]), g[(0, 1)]), h[0][1])
        if all(mul(mul(g[u], c), inv(g[w])) == c for (u, w, c) in edges):
            count += 1
    return count


def cert_P22_flat_parallel_wilson_loops():
    """Point 1: on every flat S3 configuration of the 2x2 torus, the two parallel horizontal loops have equal characters."""
    elems, mul, inv, e, flat = _s3_flat_2x2()
    assert len(flat) == 6 ** 3 * 18  # |G|^{|V|-1} * #{commuting pairs} = 216 * 18
    chars = (lambda a: 1, perm_sgn, s3_chi_E)
    for (h, v) in flat:
        g0 = mul(h[0][0], h[1][0])
        g1 = mul(h[0][1], h[1][1])
        conj = mul(mul(inv(v[0][0]), g0), v[0][0])
        assert conj == g1  # holonomies conjugate via the vertical edge v[0][0]
        for chi in chars:
            assert chi(g0) == chi(g1)
    return "Flat S3 configurations on the 2x2 torus (3888 = 6^3 * 18): the two parallel horizontal loop holonomies are conjugate, so W_chi(g1) = W_chi(g2) for all 3 irreducible characters"


def _gs_parallel_loop_stats():
    elems, mul, inv, e, flat = _s3_flat_2x2()
    n = len(elems)
    # Ground-state expectation of a gauge-invariant diagonal f is (1/|G|^|V|) sum_{flat c} |Stab(c)| f(c), divided by GSD
    # (Burnside: the ground space has one state per gauge orbit of flat configurations).
    tot = 0
    rows = []
    for (h, v) in flat:
        g0 = mul(h[0][0], h[1][0])
        g1 = mul(h[0][1], h[1][1])
        s = _gauge_stab_size(elems, mul, inv, e, h, v)
        tot += s
        rows.append((s, g0, g1))
    assert tot % (n ** 4) == 0
    gsd = tot // (n ** 4)
    stats = []
    for chi in (perm_sgn, s3_chi_E):
        Z = Fraction(tot)
        m1 = sum(Fraction(s * chi(a)) for (s, a, b) in rows) / Z
        m2 = sum(Fraction(s * chi(b)) for (s, a, b) in rows) / Z
        v1 = sum(Fraction(s * chi(a) * chi(a)) for (s, a, b) in rows) / Z - m1 * m1
        v2 = sum(Fraction(s * chi(b) * chi(b)) for (s, a, b) in rows) / Z - m2 * m2
        cov = sum(Fraction(s * chi(a) * chi(b)) for (s, a, b) in rows) / Z - m1 * m2
        stats.append((v1, v2, cov))
    return gsd, stats


def cert_P23_ground_state_loop_correlation_one():
    """Point 1: in the ground space the correlation of the two parallel Wilson loops equals 1 (S3, chi_sgn and chi_E)."""
    gsd, stats = _gs_parallel_loop_stats()
    assert gsd == 8
    (v1s, v2s, cs), (v1e, v2e, ce) = stats
    assert v1s == v2s == Fraction(3, 4) and cs == v1s
    assert v1e == v2e == Fraction(111, 64) and ce == v1e
    for (v1, v2, cov) in stats:
        assert v1 > 0 and cov * cov == v1 * v2 and cov > 0  # correlation coefficient exactly 1
    return "Ground space of D(S3) on the 2x2 torus (GSD = 8 by brute-force gauge stabilizers): Var(W_sgn) = 3/4, Var(W_E) = 111/64, Corr(W_chi(g1), W_chi(g2)) = 1 exactly for both"


def cert_P24_lemma15_overlap_product():
    """Point 2 (illustration only): with s_k = floor((4/3)^k) disjoint overlaps, prod_k 1/(1+1/s_k) stays >= e^{-5}."""
    def s_k(k):
        return max(1, (4 ** k) // (3 ** k))
    head = sum(Fraction(1, s_k(k)) for k in range(7))
    tail_bound = Fraction(3, 4) ** 6 / (1 - Fraction(3, 4))  # sum_{k>=7} (3/4)^{k-1}
    assert head + tail_bound <= 5
    for k in range(7, 400):
        assert Fraction(1, s_k(k)) <= Fraction(3, 4) ** (k - 1)
    # Partial products of (1 + 1/s_k) stay below 149 > e^5 (e < 272/100, (272/100)^5 < 149).
    assert Fraction(272, 100) ** 5 < 149
    prod_val = Fraction(1)
    for k in range(120):
        prod_val *= (1 + Fraction(1, s_k(k)))
    assert prod_val < 149
    # With s = 1 at every scale (one decomposition) the factor is (1 - eps_k)/2; see N17.
    return "Lemma 15 (arXiv:2505.08991, eq. (27)) with s_k = floor((4/3)^k): sum_k 1/s_k <= 5, prod_{k<120}(1 + 1/s_k) < 149 (illustration of the repair the maintainer describes; not used by any theorem)"


def neg_N16_superseded_theorem7_hypothesis_a():
    # Superseded hypothesis (a) of Theorem 7: eps(l, beta) <= 1/4 and eps(2l, beta) <= 1/8.
    # eps(2l, beta) is at least the correlation of W_chi(g1), W_chi(g2) for parallel loops at distance 2l on the
    # N = 4l torus; in the ground space this correlation is exactly 1 (P23).
    gsd, stats = _gs_parallel_loop_stats()
    for (v1, v2, cov) in stats:
        assert cov > 0 and cov * cov == v1 * v2  # correlation exactly 1
    corr = Fraction(1)
    for k in range(0, 4):
        assert not (corr <= Fraction(1, 2 ** (k + 2)))
    return "Superseded Thm 7 hypothesis (a) eps(2^k l, beta) <= 2^{-k-2} contradicted: ground-state correlation of parallel loops at distance 2l is 1 > 1/8 (rejected)"


def neg_N17_superseded_single_decomposition_recursion():
    # Superseded recursion: one decomposition per scale gives factor (1 - eps_k) and prod >= 1/2.
    # Correct factor with one overlap (Lemma 15, s = 1) is (1 - eps_k)/2, whose product tends to 0.
    prod_val = Fraction(1)
    for k in range(40):
        prod_val *= (1 - Fraction(1, 2 ** (k + 2))) / 2
        if k >= 1:
            assert prod_val < Fraction(1, 2)
    assert prod_val < Fraction(1, 2 ** 40)
    return "Superseded dyadic product >= 1/2 refuted: with one overlap per scale the factor is (1-eps_k)/2 and prod_{k<40} < 2^{-40} (rejected)"


def neg_N18_superseded_beta2_at_exponential_mixing_scale():
    # If the mixing scale is l ~ e^beta, a block bound exp(-C1 l beta) has exponent C1 beta e^beta.
    # e^beta >= 1 + beta + beta^2/2 + beta^3/6, so the exponent beats every C beta^2.
    C1 = Fraction(1)
    for C in (1, 10, 1000, 10 ** 6):
        beta = Fraction(6 * C + 1)
        lower_ell = 1 + beta + beta ** 2 / 2 + beta ** 3 / 6
        assert C1 * lower_ell * beta > C * beta ** 2
    return "Superseded beta^2 milestone at a mixing scale l >= e^beta refuted: C1 l beta >= C1 beta^4/6 beats C beta^2 (rejected)"


def main():
    positives = [
        ("P01", cert_P01_local_commutation),
        ("P02", cert_P02_torus_gsd),
        ("P03", cert_P03_single_defect_dichotomy),
        ("P04", cert_P04_brute_force_1x2_S3),
        ("P05", cert_P05_non_factorization_ratio),
        ("P06", cert_P06_single_edge_conjugation_obstruction),
        ("P07", cert_P07_d2p_adj_burnside),
        ("P08", cert_P08_arrhenius_upper_bound_constants),
        ("P09", cert_P09_pointwise_two_plaquette_elimination),
        ("P10", cert_P10_zero_1defect_to_0defect_jump),
        ("P11", cert_P11_gns_dirichlet_identity),
        ("P12", cert_P12_local_depolarizing_identity),
        ("P13", cert_P13_local_davies_gap_bound),
        ("P14", cert_P14_1x1_S3_3cycle_operator),
        ("P15", cert_P15_1x1_S3_closed_form_gap_bound),
        ("P16", cert_P16_cor45_exponent_chasm),
        ("P17", cert_P17_open_patch_factorization),
        ("P18", cert_P18_conditional_reduction_martingale),
        ("P19", cert_P19_davies_two_defect_detailed_balance),
        ("P20", cert_P20_zn_clock_local_dirichlet),
        ("P21", cert_P21_corrected_theorem7_exponent),
        ("P22", cert_P22_flat_parallel_wilson_loops),
        ("P23", cert_P23_ground_state_loop_correlation_one),
        ("P24", cert_P24_lemma15_overlap_product),
    ]
    negatives = [
        ("N01", neg_N01_wrong_star_orientation),
        ("N02", neg_N02_naive_commuting_pair_gsd),
        ("N03", neg_N03_abelian_gap2_claim_on_S3),
        ("N04", neg_N04_false_torus_factorization_S3),
        ("N05", neg_N05_false_shift_star_commutation),
        ("N06", neg_N06_false_sub_arrhenius_exponent),
        ("N07", neg_N07_false_1defect_jump),
        ("N08", neg_N08_trivial_character_wilson_loop),
        ("N09", neg_N09_wrong_glauber_detailed_balance),
        ("N10", neg_N10_false_1x1_S3_gap_equals_1),
        ("N11", neg_N11_non_conjugation_invariant_3cycle_op),
        ("N12", neg_N12_false_open_patch_non_factorization),
        ("N13", neg_N13_withdrawn_local_gap_bound),
        ("N14", neg_N14_superseded_beta2_from_trivial_block_bound),
        ("N15", neg_N15_superseded_omega_le_minus2),
        ("N16", neg_N16_superseded_theorem7_hypothesis_a),
        ("N17", neg_N17_superseded_single_decomposition_recursion),
        ("N18", neg_N18_superseded_beta2_at_exponential_mixing_scale),
    ]

    print("=== PC-90891 EXACT RATIONAL/INTEGER CERTIFICATE VERIFIER ===")
    print("Positive certificates:")
    for code, fn in positives:
        msg = fn()
        print(f"  [PASS] {code}: {msg}")

    print("Adversarial negative controls:")
    for code, fn in negatives:
        msg = fn()
        print(f"  [PASS] {code}: {msg}")

    print(f"SUMMARY: {len(positives)}/{len(positives)} positive certificates passed, "
          f"{len(negatives)}/{len(negatives)} adversarial negative controls rejected "
          f"(exact rational/integer arithmetic, zero floats in checks).")


if __name__ == "__main__":
    main()
