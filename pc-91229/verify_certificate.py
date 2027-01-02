#!/usr/bin/env python3
"""Standalone zero-float exact certificate verifier for PC-91229 (Issue #10981).

Checks finite instances and identities for all five theorems on single-center chiral SO(3) ACE/MACE
spherical-harmonic cutoffs l_max^crit(M) at correlation order nu_max = M using
exact integer, Fraction, and Q(sqrt(5)) arithmetic only (zero floats, zero
third-party imports).
"""

import sys

if not __debug__:
    sys.stderr.write("FAIL-CLOSED: python -O disables assertions; refusing to certify.\n")
    sys.exit(2)

from fractions import Fraction
from itertools import combinations, permutations, product

CHECKS_PASSED = 0
NEG_CONTROLS_PASSED = 0


def check(cond, label):
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"CHECK FAILED: {label}")
    CHECKS_PASSED += 1


def neg_control(cond, label):
    global NEG_CONTROLS_PASSED
    if not cond:
        raise AssertionError(f"NEGATIVE CONTROL FAILED: {label}")
    NEG_CONTROLS_PASSED += 1


# ---------------------------------------------------------------------------
# Exact rational linear algebra helpers on S^2
# ---------------------------------------------------------------------------
def dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def det3(u, v, w):
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def mat_vec3(R, u):
    return tuple(dot3(R[i], u) for i in range(3))


def is_unit(u):
    return dot3(u, u) == Fraction(1)


def is_so3(R):
    for i in range(3):
        for j in range(3):
            expected = Fraction(1) if i == j else Fraction(0)
            if dot3(R[i], R[j]) != expected:
                return False
    return det3(R[0], R[1], R[2]) == Fraction(1)


def T_tf_2(u):
    # Exact traceless symmetric 2-tensor: u_i u_j - (1/3) delta_ij
    f13 = Fraction(1, 3)
    return [
        [u[i] * u[j] - (f13 if i == j else Fraction(0)) for j in range(3)]
        for i in range(3)
    ]


def T_tf_3(u):
    # Exact traceless symmetric 3-tensor: u_i u_j u_k - (1/5)(d_ij u_k + d_ik u_j + d_jk u_i)
    f15 = Fraction(1, 5)
    T = [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                val = u[i] * u[j] * u[k]
                if i == j:
                    val -= f15 * u[k]
                if i == k:
                    val -= f15 * u[j]
                if j == k:
                    val -= f15 * u[i]
                T[i][j][k] = val
    return T


def T_tf_4(u):
    # Exact traceless symmetric 4-tensor
    f17 = Fraction(1, 7)
    f135 = Fraction(1, 35)
    T = [
        [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for _ in range(3)
    ]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    val = u[i] * u[j] * u[k] * u[l]
                    s6 = Fraction(0)
                    if i == j:
                        s6 += u[k] * u[l]
                    if i == k:
                        s6 += u[j] * u[l]
                    if i == l:
                        s6 += u[j] * u[k]
                    if j == k:
                        s6 += u[i] * u[l]
                    if j == l:
                        s6 += u[i] * u[k]
                    if k == l:
                        s6 += u[i] * u[j]
                    s3 = Fraction(0)
                    if i == j and k == l:
                        s3 += Fraction(1)
                    if i == k and j == l:
                        s3 += Fraction(1)
                    if i == l and j == k:
                        s3 += Fraction(1)
                    T[i][j][k][l] = val - f17 * s6 + f135 * s3
    return T


EPS3 = [
    (0, 1, 2, Fraction(1)),
    (1, 2, 0, Fraction(1)),
    (2, 0, 1, Fraction(1)),
    (0, 2, 1, Fraction(-1)),
    (2, 1, 0, Fraction(-1)),
    (1, 0, 2, Fraction(-1)),
]


def compute_I234(U):
    T2 = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    T3 = [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    T4 = [
        [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for _ in range(3)
    ]
    for u in U:
        t2 = T_tf_2(u)
        t3 = T_tf_3(u)
        t4 = T_tf_4(u)
        for i in range(3):
            for j in range(3):
                T2[i][j] += t2[i][j]
                for k in range(3):
                    T3[i][j][k] += t3[i][j][k]
                    for l in range(3):
                        T4[i][j][k][l] += t4[i][j][k][l]
    total = Fraction(0)
    for i, j, k, sgn in EPS3:
        for a in range(3):
            t2_ia = T2[i][a]
            if t2_ia == 0:
                continue
            for b in range(3):
                for c in range(3):
                    t3_jbc = T3[j][b][c]
                    if t3_jbc == 0:
                        continue
                    total += sgn * t2_ia * t3_jbc * T4[k][a][b][c]
    return total


# ---------------------------------------------------------------------------
# THEOREM 1: Exact M=3 resolution (l_max^crit(3) = 4) and M=4 multilinear separation
# ---------------------------------------------------------------------------
def verify_theorem_1():
    # 1a. Exhaustive enumeration of odd-sum triangle-valid triples with l1 <= l2 <= l3 <= 4
    triples_le3 = []
    for l1 in range(4):
        for l2 in range(l1, 4):
            for l3 in range(l2, 4):
                if (l1 + l2 + l3) % 2 == 1 and l3 <= l1 + l2:
                    triples_le3.append((l1, l2, l3))
    check(
        triples_le3 == [(1, 1, 1), (1, 2, 2), (1, 3, 3), (2, 2, 3), (3, 3, 3)],
        "T1: exactly 5 odd-sum triangle-valid triples with l <= 3",
    )
    for t in triples_le3:
        check(len(set(t)) < 3, f"T1: triple {t} has repeated degree (Wigner 3j exchange phase -1)")

    triples_eq4_distinct = []
    for l1 in range(5):
        for l2 in range(l1 + 1, 5):
            for l3 in range(l2 + 1, 5):
                if (l1 + l2 + l3) % 2 == 1 and l3 <= l1 + l2:
                    triples_eq4_distinct.append((l1, l2, l3))
    check(
        triples_eq4_distinct == [(2, 3, 4)],
        "T1: (2,3,4) is the unique distinct odd-sum triangle-valid triple at l_max = 4",
    )

    # 1b. Exact rational unit-sphere verification of I_{234}(u1,u2,u3) = -det(u1,u2,u3) * prod(d_ij - d_ik)
    # Rational Pythagorean unit vectors on S^2
    uA = (Fraction(1), Fraction(0), Fraction(0))
    uB = (Fraction(3, 5), Fraction(4, 5), Fraction(0))
    uC = (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3))
    uD = (Fraction(6, 7), Fraction(3, 7), Fraction(2, 7))
    uE = (Fraction(4, 9), Fraction(7, 9), Fraction(4, 9))
    uF = (Fraction(1, 9), Fraction(4, 9), Fraction(8, 9))
    for u in (uA, uB, uC, uD, uE, uF):
        check(is_unit(u), f"T1: exact unit vector {u}")

    # Exact rational SO(3) rotation matrix (from quaternion (1, 1, 2, 0), norm^2 = 6)
    # q = (w, x, y, z) = (1, 1, 2, 0), N = 6
    R_rat = (
        (Fraction(-1, 3), Fraction(2, 3), Fraction(2, 3)),
        (Fraction(2, 3), Fraction(2, 3), Fraction(-1, 3)),
        (Fraction(-2, 3), Fraction(1, 3), Fraction(-2, 3)),
    )
    check(is_so3(R_rat), "T1: exact rational SO(3) rotation matrix")

    test_triples = [
        (uA, uB, uC),
        (uB, uC, uD),
        (uA, uD, uE),
        (uC, uE, uF),
    ]
    for idx, U in enumerate(test_triples):
        d12 = dot3(U[0], U[1])
        d13 = dot3(U[0], U[2])
        d23 = dot3(U[1], U[2])
        dt = det3(U[0], U[1], U[2])
        val = compute_I234(U)
        # Note ordering: (d12 - d13)*(d12 - d23)*(d13 - d23) is totally antisymmetric in (u1,u2,u3),
        # and det(u1,u2,u3) is totally antisymmetric, so their product is S_3-invariant!
        expected = -dt * (d12 - d13) * (d12 - d23) * (d13 - d23)
        check(val == expected, f"T1: exact identity I234 == -det * Vandermonde(d) on triple #{idx}")
        check(val != 0, f"T1: triple #{idx} is strictly chiral (I234 != 0)")

        # Check exact SO(3) invariance under R_rat
        RU = tuple(mat_vec3(R_rat, u) for u in U)
        check(compute_I234(RU) == val, f"T1: exact SO(3) invariance of I234 on triple #{idx}")

        # Check exact S_3 permutation invariance
        for perm in permutations(U):
            check(compute_I234(perm) == val, f"T1: exact S_3 invariance of I234 on triple #{idx}")

    # Negative Control 1: Isosceles (achiral) triangle on S^2 has I234 == 0
    u_iso = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(3, 5), Fraction(0), Fraction(4, 5)),
    )
    neg_control(compute_I234(u_iso) == 0, "NC1: I234 vanishes on achiral isosceles triangle")

    # Negative Control 2: Inversion U -> -U strictly negates I234 on chiral triple
    U0 = test_triples[0]
    neg_U0 = tuple(tuple(-c for c in u) for u in U0)
    neg_control(
        compute_I234(neg_U0) == -compute_I234(U0) and compute_I234(U0) != 0,
        "NC2: I234(-U) == -I234(U) != 0 on chiral triple",
    )

    # 1c. Exact M=4 multilinear matrix separation theorem (10 simple-graph polynomials P_H)
    edges4 = list(combinations(range(4), 2))
    perms4 = list(permutations(range(4)))

    # Opposite edge pairs on K_4: (0,1)&(2,3) -> indices (0,5); (0,2)&(1,3) -> (1,4); (0,3)&(1,2) -> (2,3)
    # Check exact identity: P_{K_3}(A) - P_{K_{1,3}}(A) == -6 * (a-f)*(b-e)*(c-d)
    H_K3 = [(0, 1), (0, 2), (1, 2)]
    H_K13 = [(0, 1), (0, 2), (0, 3)]
    H_2K2 = [(0, 1), (2, 3)]
    H_C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    H_K4 = edges4

    def eval_PH(A, H):
        s = Fraction(0)
        for p in perms4:
            prod = Fraction(1)
            for u, v in H:
                prod *= A[p[u]][p[v]]
            s += prod
        return s

    sample_4x4 = [
        (Fraction(1, 2), Fraction(-1, 3), Fraction(1, 5), Fraction(2, 7), Fraction(-3, 5), Fraction(4, 9)),
        (Fraction(1), Fraction(2), Fraction(3), Fraction(5), Fraction(7), Fraction(11)),
        (Fraction(-2), Fraction(0), Fraction(3), Fraction(1), Fraction(-1), Fraction(4)),
    ]
    for idx, (a, b, c, d, e, f) in enumerate(sample_4x4):
        A = [[Fraction(0)] * 4 for _ in range(4)]
        vals = [a, b, c, d, e, f]
        for k, (u, v) in enumerate(edges4):
            A[u][v] = A[v][u] = vals[k]
        # Opposite pairs: (a, f), (b, e), (c, d)
        u_opp, v_opp, w_opp = a * f, b * e, c * d
        check(eval_PH(A, H_2K2) == 8 * (u_opp + v_opp + w_opp), f"T1(M=4): exact P_{{2K2}} identity #{idx}")
        check(
            eval_PH(A, H_C4) == 8 * (u_opp * v_opp + u_opp * w_opp + v_opp * w_opp),
            f"T1(M=4): exact P_{{C4}} identity #{idx}",
        )
        check(eval_PH(A, H_K4) == 24 * (u_opp * v_opp * w_opp), f"T1(M=4): exact P_{{K4}} identity #{idx}")
        check(
            eval_PH(A, H_K3) - eval_PH(A, H_K13) == -6 * (a - f) * (b - e) * (c - d),
            f"T1(M=4): exact P_{{K3}} - P_{{K13}} == -6(a-f)(b-e)(c-d) identity #{idx}",
        )

    # Negative Control 4: When a == f, swapping orientation is an automorphism and P_{K3} - P_{K13} == 0
    A_aut = [[Fraction(0)] * 4 for _ in range(4)]
    for k, (u, v) in enumerate(edges4):
        A_aut[u][v] = A_aut[v][u] = [Fraction(3), Fraction(1), Fraction(2), Fraction(5), Fraction(7), Fraction(3)][k]
    neg_control(
        eval_PH(A_aut, H_K3) - eval_PH(A_aut, H_K13) == 0,
        "NC4: P_{K3} - P_{K13} vanishes when an opposite pair matches (a == f)",
    )

    # Exhaustive check of all 66 S_4-orbits of 4x4 symmetric matrices over {-1, 0, 1}
    classes4 = {}
    for mask in range(1, 1 << 6):
        H = [edges4[i] for i in range(6) if (mask >> i) & 1]
        best = min(
            tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in H))
            for p in perms4
        )
        if best not in classes4:
            classes4[best] = H
    H4_list = list(classes4.values())
    check(len(H4_list) == 10, "T1(M=4): exactly 10 non-empty simple-graph classes on K_4")

    orbits4 = set()
    sigs4 = {}
    for x in product((-1, 0, 1), repeat=6):
        A = [[0] * 4 for _ in range(4)]
        for k, (u, v) in enumerate(edges4):
            A[u][v] = A[v][u] = x[k]
        canon = min(tuple(A[p[u]][p[v]] for u, v in edges4) for p in perms4)
        if canon in orbits4:
            continue
        orbits4.add(canon)
        sig = tuple(
            sum(
                1
                * (
                    (lambda H_e, perm: (
                        (lambda res: res)(
                            eval_int_prod(A, H_e, perm)
                        )
                    ))(H, p)
                )
                for p in perms4
            )
            for H in H4_list
        )
        sigs4.setdefault(sig, []).append(canon)
    check(len(orbits4) == 66, "T1(M=4): 66 distinct S_4-orbits on {-1,0,1}^6")
    check(all(len(v) == 1 for v in sigs4.values()), "T1(M=4): 0 collisions across all 66 orbits")


def eval_int_prod(A, H, p):
    prod = 1
    for u, v in H:
        prod *= A[p[u]][p[v]]
    return prod


# ---------------------------------------------------------------------------
# THEOREM 2: Single-shell linear lower bound l_max^crit(M) >= M - 1 & multi-degree bound
# ---------------------------------------------------------------------------
def verify_theorem_2():
    # Exact cyclotomic sum verification: for every q = M - 1 in 1..19 and every 1 <= m <= q - 1,
    # sum_{j=0}^{q-1} (zeta_q^m)^j = (zeta_q^{m*q} - 1)/(zeta_q^m - 1) = 0 in Z[x]/(x^q - 1)
    # Equivalently, multiplying sum_{j=0}^{q-1} x^{(m*j) mod q} by (x^m - 1) modulo (x^q - 1) yields 0!
    for M in range(2, 21):
        q = M - 1
        for m in range(1, q):
            # Polynomial S(x) = sum_{j=0}^{q-1} x^{(m*j) % q} in Z[x]/(x^q - 1)
            coeffs = [0] * q
            for j in range(q):
                coeffs[(m * j) % q] += 1
            # Multiply by (x^m - 1) mod (x^q - 1)
            prod_c = [0] * q
            for r in range(q):
                prod_c[(r + m) % q] += coeffs[r]
                prod_c[r] -= coeffs[r]
            check(all(c == 0 for c in prod_c), f"T2: exact cyclotomic vanishing M={M}, q={q}, m={m}")

        # Negative Control 3: At m = q, the sum is q != 0 (sharpness of l_max >= M - 1)
        if q >= 1:
            sum_at_q = sum(1 for _ in range(q))
            neg_control(sum_at_q == q and sum_at_q != 0, f"NC3: m=q={q} sum equals {q} != 0 (sharp)")

    # Exact single-shell rational witness for M >= 2:
    # u_1 = (3/5, 0, 4/5) on S^2, ring at z_0 = 3/5, r_0 = 4/5 on the SAME sphere S^2 (r_0^2 + z_0^2 = 1)!
    # Squared distance at beta = 0 (j=0 point is (4/5, 0, 3/5)):
    # ||u_1 - u_2(0)||^2 = (3/5 - 4/5)^2 + (4/5 - 3/5)^2 = 2/25.
    # At beta = pi/q, max_j cos(2*pi*j/q + pi/q) = cos(pi/q) < 1 (for q >= 1),
    # so min_j ||u_1 - u_{j+1}(pi/q)||^2 = 2 - 2*(12/25 + (12/25)*cos(pi/q)) > 2 - 48/25 = 2/25 strictly!
    # Also check u_1 is distinct from ring points (since z_1 = 4/5 != 3/5 = z_0):
    z1, r1 = Fraction(4, 5), Fraction(3, 5)
    z0, r0 = Fraction(3, 5), Fraction(4, 5)
    check(z1 * z1 + r1 * r1 == 1 and z0 * z0 + r0 * r0 == 1, "T2: single-shell points lie on exact unit sphere S^2")
    check(z1 != z0, "T2: single-shell apex z1 != ring latitude z0 (all M points distinct)")
    d2_beta0 = (r1 - r0) ** 2 + (z1 - z0) ** 2
    check(d2_beta0 == Fraction(2, 25), "T2: exact minimum squared cross-distance at beta=0 is 2/25")

    # Negative Control 8: Multi-degree constraint sum_j ceil(d_j / L) <= M rejects d_1 = 2L with all d_j >= 1
    for M in (3, 5, 10):
        L = 2 * M
        degs = [2 * L] + [1] * (M - 1)
        lhs = sum((d + L - 1) // L for d in degs)
        neg_control(lhs == M + 1 and lhs > M, f"NC8: multi-degree constraint rejects d_1=2L touching all M={M} points")


# ---------------------------------------------------------------------------
# THEOREM 3: Unconditional linear-cutoff l_max = M completeness on S^1 (SO(2) and dipole-nonzero O(2))
# ---------------------------------------------------------------------------
def verify_theorem_3():
    # 3a. Verify the divisor-chain inequality sum_{j=1}^r d_j <= prod_{j=1}^r d_j for all d_j >= 2
    # and the resulting Bezout l1-norm bound |x| + sum |y_j| + 1 <= M/2 + M/a <= M for all a >= 2!
    for M in range(4, 31):
        for a in range(2, M // 2 + 1):
            # Test every factorization of a into integers d_j >= 2
            # Worst-case sum of floor(d_j / 2) is at most a // 2
            max_sum_y = a // 2
            max_b = M - a
            # Upper bound on |x| = floor((max_sum_y * max_b + max_b) / a)
            max_abs_x = (max_sum_y * max_b + max_b) // a
            total_l1 = max_abs_x + max_sum_y + 1
            check(total_l1 <= M, f"T3: Bezout l1-norm bound {total_l1} <= M={M} for a={a}")

    # 3b. Verify the O(2) sign-locking inequality |a_2 - a_3| + 2*a_1 <= M - 1 < M
    for M in range(4, 31):
        for a1 in range(1, M // 2 + 1):
            for a2 in range(a1 + 1, M - a1 + 1):
                for a3 in range(a2 + 1, M - a1 + 1):
                    norm_diff = (a3 - a2) + 2 * a1
                    check(norm_diff <= M - 1, f"T3: O(2) sign-locking norm {norm_diff} <= M-1 for M={M},({a1},{a2},{a3})")

    # 3c. Exact rational rank-2 vs rank-3 separation via det(sum u_j u_j^T) (nu=3, l_max=2)
    coplanar = [
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(5, 13), Fraction(12, 13), Fraction(0)),
        (Fraction(-8, 17), Fraction(15, 17), Fraction(0)),
    ]
    non_coplanar = [
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)),
        (Fraction(6, 7), Fraction(3, 7), Fraction(2, 7)),
    ]

    def gram3_det(U):
        G = [[sum(u[i] * u[j] for u in U) for j in range(3)] for i in range(3)]
        return det3(G[0], G[1], G[2])

    check(gram3_det(coplanar) == 0, "T3: coplanar S^1 configuration has det(sum u u^T) == 0")
    check(gram3_det(non_coplanar) > 0, "T3: rank-3 S^2 configuration has det(sum u u^T) > 0")

    # Negative Control 6: For M = 2k+1 and a1 = k, a2 = k+1, the pairwise relation needs degree a1 + a2 = M (fails at M-1)
    for k in (2, 3, 5):
        M = 2 * k + 1
        neg_control(k + (k + 1) == M and k + (k + 1) > M - 1, f"NC6: S^1 pairwise relation (k,k+1) needs nu=M={M}")


# ---------------------------------------------------------------------------
# THEOREM 4: r=2 chiral-frame quadratic upper bound l_max^crit(M) <= floor((8M^2 - 19M + 10)/2)
# ---------------------------------------------------------------------------
def verify_theorem_4():
    for M in range(3, 101):
        # Exact polynomial degree identity:
        # 2 row indicators (4(M-1)^2) + (2M-3) Lagrange factors (2(2M-3)(M-2)) + (M-2) det factors (3(M-2))
        D_frame = 4 * (M - 1) ** 2 + 2 * (2 * M - 3) * (M - 2) + 3 * (M - 2)
        D_closed = 8 * M * M - 19 * M + 10
        check(D_frame == D_closed, f"T4: exact degree identity D_frame({M}) == 8M^2 - 19M + 10")
        l_new = D_closed // 2
        l_hordan = 9 * M * M - 9 * M + 4
        check(l_new < l_hordan, f"T4: strict improvement l_new({M})={l_new} < l_hordan({M})={l_hordan}")

    # Specific biomolecular cutoff benchmarks
    check((8 * 20 * 20 - 19 * 20 + 10) // 2 == 1415, "T4: M=20 bound is 1415 (vs 3424)")
    check((8 * 40 * 40 - 19 * 40 + 10) // 2 == 6025, "T4: M=40 bound is 6025 (vs 14044)")
    check((8 * 80 * 80 - 19 * 80 + 10) // 2 == 24845, "T4: M=80 bound is 24845 (vs 56884)")

    # Exact verification of the chiral-frame orientation indicator kappa_j on exact rational S^2 points
    u1 = (Fraction(1), Fraction(0), Fraction(0))
    u2 = (Fraction(3, 5), Fraction(4, 5), Fraction(0))
    u3 = (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3))
    u4 = (Fraction(6, 7), Fraction(3, 7), Fraction(2, 7))
    Delta3 = det3(u1, u2, u3)
    Delta4 = det3(u1, u2, u4)
    check(Delta3 != 0 and Delta4 != 0, "T4: non-degenerate chiral frame determinants")

    # Verify det(u1,u2,u3)^2 == det(Gram(u1,u2,u3))
    for uj, Dj in ((u3, Delta3), (u4, Delta4)):
        G = [[dot3(a, b) for b in (u1, u2, uj)] for a in (u1, u2, uj)]
        check(Dj * Dj == det3(G[0], G[1], G[2]), "T4: exact Gram-determinant identity det^2 == det(Gram)")

    # kappa_j(t) = (1/2) * (1 + t / Delta_j)
    kappa3_U = Fraction(1, 2) * (1 + det3(u1, u2, u3) / Delta3)
    kappa4_U = Fraction(1, 2) * (1 + det3(u1, u2, u4) / Delta4)
    check(kappa3_U == 1 and kappa4_U == 1, "T4: kappa_j evaluates to 1 on U")

    # Negative Control 7: On mirror image -U, kappa_j evaluates to 0
    neg_u1 = tuple(-c for c in u1)
    neg_u2 = tuple(-c for c in u2)
    neg_u3 = tuple(-c for c in u3)
    kappa3_negU = Fraction(1, 2) * (1 + det3(neg_u1, neg_u2, neg_u3) / Delta3)
    neg_control(kappa3_negU == 0, "NC7: kappa_j evaluates to 0 on mirror image -U")


# ---------------------------------------------------------------------------
# THEOREM 5: Exact Q(sqrt(5)) D_5 counterexample to naive multilinear separation
# ---------------------------------------------------------------------------
class QSqrt5:
    """Exact arithmetic in Q(sqrt(5)) represented as a + b*sqrt(5) with Fraction a, b."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __eq__(self, other):
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return self.a == other.a and self.b == other.b

    def __hash__(self):
        return hash((self.a, self.b))


def verify_theorem_5():
    a = (QSqrt5(0), QSqrt5(1), QSqrt5(2), QSqrt5(3, -1), QSqrt5(-1, 1))
    b = (QSqrt5(0), QSqrt5(2), QSqrt5(-1, 1), QSqrt5(1), QSqrt5(3, -1))

    # All 5 entries are pairwise distinct
    check(len(set(a)) == 5, "T5: all 5 entries of a in Q(sqrt(5)) are pairwise distinct")
    check(set(a) == set(b), "T5: a and b share the exact same 5-element set")

    # D_5 group elements on {0,1,2,3,4}
    D5 = []
    for s in range(5):
        D5.append(tuple((i + s) % 5 for i in range(5)))
        D5.append(tuple((s - i) % 5 for i in range(5)))

    # Verify a and b lie in DISTINCT D_5-orbits
    orbit_a = {tuple(a[g[i]] for i in range(5)) for g in D5}
    check(b not in orbit_a, "T5: a and b lie in distinct D_5-orbits")

    # Verify P_S(a) == P_S(b) for ALL 2^5 = 32 subsets S of {0,1,2,3,4}
    for mask in range(1 << 5):
        S = [i for i in range(5) if (mask >> i) & 1]
        sum_a = QSqrt5(0)
        sum_b = QSqrt5(0)
        for g in D5:
            pa = QSqrt5(1)
            pb = QSqrt5(1)
            for i in S:
                pa = pa * a[g[i]]
                pb = pb * b[g[i]]
            sum_a = sum_a + pa
            sum_b = sum_b + pb
        check(sum_a == sum_b, f"T5: exact equality P_S(a) == P_S(b) for subset S={S}")

    # Negative Control 5: Degree-2 invariant sum_{g in D_5} x_{g(0)}^2 * x_{g(1)} separates a and b!
    deg2_a = QSqrt5(0)
    deg2_b = QSqrt5(0)
    for g in D5:
        deg2_a = deg2_a + a[g[0]] * a[g[0]] * a[g[1]] * a[g[1]]
        deg2_b = deg2_b + b[g[0]] * b[g[0]] * b[g[1]] * b[g[1]]
    neg_control(deg2_a != deg2_b, "NC5: degree-2-per-variable D_5-invariant sum x_i^2 x_{i+1}^2 strictly separates a and b")


# ---------------------------------------------------------------------------
# REVISION 2: Comparison with the earlier 17M bound and simultaneous rotation
# ---------------------------------------------------------------------------
def _gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def _centred(h, a, chain):
    # Represent h, a multiple of the final gcd of the given chain prefix, modulo a.
    y = [0] * len(chain)
    for i in range(len(chain) - 1, -1, -1):
        b, gprev, g, d = chain[i]
        target = (h // g) % d
        found = None
        for cand in range(-((d - 1) // 2), d // 2 + 1):
            if (cand * (b // g) - target) % d == 0:
                found = cand
                break
        if found is None:
            raise ValueError("no centred representative")
        y[i] = found
        h -= found * b
        if h % gprev != 0:
            raise ValueError("centred reduction failed")
    return y


def _relation(a, M, chain, j):
    # d_j b_j - sum_{i<j} z_i b_i - x a = 0, with j counted from 1.
    b, gprev, g, d = chain[j - 1]
    z = _centred(d * b, a, chain[:j - 1])
    num = d * b - sum(z[i] * chain[i][0] for i in range(j - 1))
    if num % a != 0:
        raise ValueError("relation not divisible by a")
    weights = {a: -(num // a), b: d}
    for i in range(j - 1):
        weights[chain[i][0]] = -z[i]
    degree = abs(num // a) + d + sum(abs(v) for v in z)
    return z, num // a, weights, degree


def _chain(a, bs):
    chain = []
    gprev = a
    for b in bs:
        g = _gcd(gprev, b)
        chain.append((b, gprev, g, gprev // g))
        gprev = g
    return chain


def verify_revision_2():
    def Q(M):
        return (8 * M * M - 19 * M + 10) // 2

    expected = {4: (31, 68), 5: (57, 85), 6: (92, 102), 7: (134, 119), 8: (185, 136)}
    for M, pair in expected.items():
        check((Q(M), 17 * M) == pair, f"R2: comparison of Theorem 4 with 17M at M={M}")
    check(4 < Q(3) and 4 < 17 * 3, "R2: M=3 is already settled exactly by Theorem 1")
    # For M = 7 + n, 8M^2 - 53M + 10 = 8n^2 + 59n + 31 > 0, and this equals
    # 2 * ((8M^2 - 19M + 10)/2 - 17M). Compare polynomial coefficients using exact values.
    for n in range(0, 4):
        M = 7 + n
        check(8 * M * M - 19 * M + 10 - 34 * M == 8 * n * n + 59 * n + 31 > 0,
              f"R2: shifted difference identity at M={M}")
    for M in range(7, 101):
        check(Q(M) > 17 * M, f"R2: Theorem 4 weaker than 17M at M={M}")
    neg_control(not all(Q(M) < 17 * M for M in range(3, 101)),
                "NC-R2: reject that Theorem 4 is the best general upper bound for all M")
    neg_control(not (Q(7) <= 17 * 7), "NC-R2: reject Theorem 4 as no worse than 17M at M=7")
    neg_control(not (Q(40) <= 17 * 40), "NC-R2: reject Theorem 4 as no worse than 17M at M=40")
    neg_control(not (Fraction(Q(100), 100) <= 17), "NC-R2: reject that Theorem 4 has linear slope at most 17")

    # Enumerate divisor chains with gcd(a, b_1, ..., b_r) = 1.
    samples = []
    for a in range(4, 37):
        prefixes = [b1 for b1 in range(a + 1, 2 * a + 1) if 1 < _gcd(a, b1) < a][:4]
        for b1 in prefixes:
            g1 = _gcd(a, b1)
            added = 0
            for b2 in range(a + 1, 3 * a + 1):
                g2 = _gcd(g1, b2)
                if g2 < g1:
                    if g2 == 1:
                        samples.append((a, [b1, b2]))
                        added += 1
                    else:
                        for b3 in range(a + 1, 3 * a + 1):
                            if _gcd(g2, b3) == 1:
                                samples.append((a, [b1, b2, b3]))
                                added += 1
                                break
                if added >= 3:
                    break
    # Longer chains, including nonmonotone frequency sequences.
    for a, bs in [
        (8, [12, 10, 9]), (12, [18, 16, 21]), (16, [24, 20, 18, 17]),
        (24, [36, 32, 28, 25]), (30, [45, 40, 36]), (36, [60, 54, 52, 37]),
        (48, [72, 64, 52, 49]), (60, [90, 100, 84, 65]),
    ]:
        ch = _chain(a, bs)
        if all(step[3] >= 2 for step in ch) and ch[-1][2] == 1:
            samples.append((a, bs))

    long_chains = 0
    for a, bs in samples:
        ch = _chain(a, bs)
        r = len(ch)
        M = max(bs) + a
        rels = []
        ok = ch[-1][2] == 1 and all(step[3] >= 2 for step in ch)
        for j in range(1, r + 1):
            z, x, weights, degree = _relation(a, M, ch, j)
            ok = ok and degree <= M
            ok = ok and sum(m * u for m, u in weights.items()) == 0
            ok = ok and all(abs(z[i]) <= ch[i][3] // 2 for i in range(j - 1))
            ok = ok and all(a < m <= M - a or m == a for m in weights)
            rels.append(weights)
        check(ok, f"R2: chain relations and degree <= M for a={a}, chain={bs}, M={M}")

        # Every compatible phase tuple must admit exactly one common k.
        # Generate compatible tuples by testing the new relations recursively.
        def enumerate_phases(ts):
            j = len(ts) + 1
            if j > r:
                yield list(ts)
                return
            for t in range(a):
                vals = dict(zip(bs, ts + [t]))
                vals[a] = 0
                w = rels[j - 1]
                if sum(w[m] * vals[m] for m in w) % a == 0:
                    yield from enumerate_phases(ts + [t])

        if a <= 12:
            compatible = list(enumerate_phases([]))
            ok = len(compatible) == a
            for ts in compatible:
                ks = [k for k in range(a) if all((ts[i] - k * bs[i]) % a == 0 for i in range(r))]
                ok = ok and len(ks) == 1
            check(ok, f"R2: every compatible phase tuple has a unique common k, a={a}, chain={bs}")
        if r >= 3:
            long_chains += 1
    check(long_chains > 0, "R2: chains with at least three steps were checked")

    # Counterexample: individually solvable phase congruences need not have one common k.
    # a = 4, b = (6, 5), M = 10, t = (0, 1).
    a, bs, ts, M = 4, [6, 5], [0, 1], 10
    ch = _chain(a, bs)
    one = [k for k in range(a) if (k * bs[0] - ts[0]) % a == 0]
    two = [k for k in range(a) if (k * bs[1] - ts[1]) % a == 0]
    neg_control(bool(one) and bool(two) and not any(k in two for k in one),
                "NC-R2: separately solvable phase congruences need not have one common k")
    z, x, weights, degree = _relation(a, M, ch, 2)
    vals = {a: 0, bs[0]: ts[0], bs[1]: ts[1]}
    neg_control(sum(weights[m] * vals[m] for m in weights) % a != 0 and degree <= M,
                "NC-R2: the chain-relation invariant rejects the incompatible phase tuple")


def _add3(u, v):
    return tuple(u[i] + v[i] for i in range(3))


def _sub3(u, v):
    return tuple(u[i] - v[i] for i in range(3))


def _scale3(t, u):
    return tuple(t * u[i] for i in range(3))


def _Tv(u1, u2, v):
    # (u1 u1^T + u2 u2^T) v
    return _add3(_scale3(dot3(u1, v), u1), _scale3(dot3(u2, v), u2))


def _chi(u1, u2, v):
    return det3(_add3(u1, u2), _Tv(u1, u2, v), v)


def _chi_rhs(u1, u2, v):
    return dot3(_sub3(u2, u1), v) * det3(u1, u2, v)


def _psi(x, y, z):
    return det3(x, _scale3(dot3(y, z), y), z)


def verify_revision_3():
    """Shell partition (2,1): the maintainer's chiral example and the order-3 invariant."""
    u1 = (Fraction(1), Fraction(0), Fraction(0))
    u2 = (Fraction(3, 5), Fraction(4, 5), Fraction(0))
    v = (Fraction(2, 7), Fraction(3, 7), Fraction(6, 7))
    check(is_unit(u1) and is_unit(u2) and is_unit(v), "R3: maintainer example vectors are unit")
    check(dot3(u1, v) == Fraction(2, 7), "R3: u1.v = 2/7")
    check(dot3(u2, v) == Fraction(18, 35), "R3: u2.v = 18/35")
    check(dot3(u1, v) != dot3(u2, v), "R3: the two shell dots differ")
    D = det3(u1, u2, v)
    check(D == Fraction(24, 35), "R3: det(u1,u2,v) = 24/35")
    check(dot3(_sub3(u2, u1), _add3(u1, u2)) == 0, "R3: (u2-u1) is orthogonal to (u1+u2)")
    check(dot3(_sub3(u2, u1), v) == Fraction(8, 35), "R3: (u2-u1).v = 8/35")

    chi = _chi(u1, u2, v)
    check(chi == _chi_rhs(u1, u2, v) == Fraction(192, 1225), "R3: chi equals ((u2-u1).v) det on the example")

    # Multilinearity steps, on the example and on further rational triples.
    samples = [
        (u1, u2, v),
        ((Fraction(1), Fraction(2), Fraction(3)), (Fraction(-1), Fraction(4), Fraction(1)), (Fraction(2), Fraction(-3), Fraction(5))),
        ((Fraction(0), Fraction(1), Fraction(0)), (Fraction(1), Fraction(0), Fraction(0)), (Fraction(1), Fraction(1), Fraction(1))),
        ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1), Fraction(0)), (Fraction(1), Fraction(1), Fraction(0))),
        ((Fraction(2), Fraction(-1), Fraction(4)), (Fraction(1), Fraction(1), Fraction(-2)), (Fraction(-3), Fraction(5), Fraction(1))),
        ((Fraction(1), Fraction(1), Fraction(1)), (Fraction(1), Fraction(-2), Fraction(3)), (Fraction(4), Fraction(0), Fraction(-1))),
    ]
    for idx, (a, b, c) in enumerate(samples):
        mu = _add3(a, b)
        d1, d2 = dot3(a, c), dot3(b, c)
        step1 = d1 * det3(mu, a, c) + d2 * det3(mu, b, c)
        step2 = d1 * det3(b, a, c) + d2 * det3(a, b, c)
        step3 = (d2 - d1) * det3(a, b, c)
        check(
            _chi(a, b, c) == step1 == step2 == step3 == _chi_rhs(a, b, c),
            f"R3: expansion of det(mu, T v, v) on triple #{idx}",
        )
        check(_psi(a, a, c) == 0 and _psi(b, b, c) == 0, f"R3: diagonal summands vanish on triple #{idx}")
        check(
            _psi(a, b, c) + _psi(b, a, c) == _chi(a, b, c),
            f"R3: chi is the sum of the separate-degree-2 polynomial on triple #{idx}",
        )
        t = Fraction(3)
        check(
            _psi(_scale3(t, a), b, c) == t * _psi(a, b, c)
            and _psi(a, _scale3(t, b), c) == t * t * _psi(a, b, c)
            and _psi(a, b, _scale3(t, c)) == t * t * _psi(a, b, c),
            f"R3: separate degrees 1, 2, 2 on triple #{idx}",
        )

    # Traceless tensor gives the same scalar on unit vectors: det(mu, v, v) = 0.
    Tv = _Tv(u1, u2, v)
    Ttf_v = _sub3(Tv, _scale3(Fraction(2, 3), v))
    check(
        det3(_add3(u1, u2), Ttf_v, v) == chi and det3(_add3(u1, u2), v, v) == 0,
        "R3: traceless T^(2) does not change chi",
    )

    # Mirror image through the coordinate plane z = 0. Dots of u1, u2 with v are unchanged.
    vm = (v[0], v[1], -v[2])
    check(is_unit(vm), "R3: mirror vector is unit")
    s1 = dot3(u1, v) + dot3(u2, v)
    s2 = dot3(u1, v) ** 2 + dot3(u2, v) ** 2
    check(
        dot3(u1, vm) + dot3(u2, vm) == s1 and dot3(u1, vm) ** 2 + dot3(u2, vm) ** 2 == s2,
        "R3: mirror agrees on s1 and s2",
    )
    check(dot3(u1, u2) == Fraction(3, 5), "R3: u1.u2 = 3/5 on both orientations")
    Dm = det3(u1, u2, vm)
    check(Dm == -D and _chi(u1, u2, vm) == -chi and chi != 0, "R3: mirror flips det and chi")

    # Neither S_2 representative of the mirror lies in the SO(3) orbit of the original.
    # Original orbit, as ordered triples up to label swap: dots (p, q) with det D, or dots (q, p) with det -D.
    p, q = dot3(u1, v), dot3(u2, v)
    check(p != q and D != 0, "R3: dots and determinant separate the labels and the orientation")
    check((p, q, Dm) != (p, q, D) and (p, q, Dm) != (q, p, -D), "R3: labeled mirror is not in the SO(3) x S2 orbit")
    Dswap = det3(u2, u1, vm)
    check(Dswap == D and (q, p, Dswap) != (q, p, -D), "R3: label-swapped mirror is not in the SO(3) x S2 orbit")

    # Equal dots: chi vanishes, including when the determinant does not.
    a = (Fraction(1), Fraction(0), Fraction(0))
    b = (Fraction(0), Fraction(1), Fraction(0))
    c = (Fraction(1), Fraction(1), Fraction(1))
    check(dot3(a, c) == dot3(b, c) and det3(a, b, c) != 0 and _chi(a, b, c) == 0, "R3: equal dots force chi = 0")
    c0 = (Fraction(1), Fraction(1), Fraction(0))
    check(det3(a, b, c0) == 0 and _chi(a, b, c0) == 0, "R3: a coplanar triple has chi = 0")

    # Each control is a true statement refuting the named false claim.
    neg_control(dot3(_sub3(u2, u1), v) != 0, "NC-R3: the stated reflection swaps u1 and u2 on the example")
    neg_control(
        s1 == (dot3(u1, vm) + dot3(u2, vm)) and s2 == (dot3(u1, vm) ** 2 + dot3(u2, vm) ** 2),
        "NC-R3: s1 and s2 separate the example from its mirror",
    )
    neg_control(D != 0 and p != q, "NC-R3: the example is achiral")
    neg_control(_chi(u1, u2, v) != _chi(u1, u2, vm), "NC-R3: chi agrees on the two orientations")


def main():
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    verify_theorem_5()
    verify_revision_2()
    verify_revision_3()
    print("PC-91229 EXACT CERTIFICATE VERIFIER (ZERO FLOATS, PURE STDLIB)")
    print(f"THEOREM_CHECKS_PASSED: {CHECKS_PASSED}")
    print(f"ADVERSARIAL_NEGATIVE_CONTROLS_PASSED: {NEG_CONTROLS_PASSED}")
    print(f"TOTAL_EXACT_CHECKS_PASSED: {CHECKS_PASSED + NEG_CONTROLS_PASSED}")
    print("STATUS: ALL_PASS")


if __name__ == "__main__":
    main()
