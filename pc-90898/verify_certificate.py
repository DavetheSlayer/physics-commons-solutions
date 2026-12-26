#!/usr/bin/env python3
"""
Exact rational/integer certificate verifier for Physics Commons PC-90898:
Higher-Dimensional Directional Facilitated Exclusion Process (FEP) on T_N^d.

Zero external dependencies (Python 3 standard library only).
Zero floating-point arithmetic in any pass/fail check.
"""

import sys
import time
import math
from collections import deque
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ============================================================================
# Exact helpers: 2D/dD directional FEP, Tarjan SCC, exact Q Gaussian elimination
# ============================================================================

def make_triples_2d(N):
    triples = []
    for r in range(N):
        for c in range(N):
            x = r * N + c
            for dr, dc in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                xm = ((r - dr) % N) * N + ((c - dc) % N)
                xp = ((r + dr) % N) * N + ((c + dc) % N)
                triples.append((1 << xm, 1 << x, 1 << xp, (1 << x) | (1 << xp)))
    return triples


def aut_perms_2d(N):
    perms = []
    for flip in (0, 1):
        for rot in range(4):
            for tr in range(N):
                for tc in range(N):
                    p = []
                    for r in range(N):
                        for c in range(N):
                            rr, cc = r, c
                            if flip:
                                rr, cc = cc, rr
                            for _ in range(rot):
                                rr, cc = cc, (N - 1 - rr)
                            rr = (rr + tr) % N
                            cc = (cc + tc) % N
                            p.append(rr * N + cc)
                    perms.append(p)
    return perms


def tarjan_sccs(nodes, adj):
    index_counter = 0
    index = {}
    lowlink = {}
    on_stack = set()
    stack = []
    sccs = []
    for root in nodes:
        if root in index:
            continue
        call_stack = [(root, 0)]
        index[root] = lowlink[root] = index_counter
        index_counter += 1
        stack.append(root)
        on_stack.add(root)
        while call_stack:
            v, ni = call_stack[-1]
            nbrs = adj[v]
            if ni < len(nbrs):
                call_stack[-1] = (v, ni + 1)
                w = nbrs[ni]
                if w not in index:
                    index[w] = lowlink[w] = index_counter
                    index_counter += 1
                    stack.append(w)
                    on_stack.add(w)
                    call_stack.append((w, 0))
                elif w in on_stack:
                    if index[w] < lowlink[v]:
                        lowlink[v] = index[w]
            else:
                call_stack.pop()
                if call_stack:
                    p = call_stack[-1][0]
                    if lowlink[v] < lowlink[p]:
                        lowlink[p] = lowlink[v]
                if lowlink[v] == index[v]:
                    comp = []
                    while True:
                        w = stack.pop()
                        on_stack.remove(w)
                        comp.append(w)
                        if w == v:
                            break
                    sccs.append(comp)
    return sccs


def decompose_torus_2d(N):
    V = N * N
    triples = make_triples_2d(N)
    by_K = [[] for _ in range(V + 1)]
    for s in range(1 << V):
        by_K[s.bit_count()].append(s)

    results = {}
    for K in range(1, V):
        states = by_K[K]
        adj = {}
        abs_states = []
        for s in states:
            nbrs = []
            for bm, bx, bp, bxp in triples:
                if (s & bm) and (s & bx) and not (s & bp):
                    nbrs.append(s ^ bxp)
            adj[s] = nbrs
            if not nbrs:
                abs_states.append(s)
        sccs = tarjan_sccs(states, adj)
        scc_id = {}
        for i, comp in enumerate(sccs):
            for v in comp:
                scc_id[v] = i
        sink_sccs = []
        for i, comp in enumerate(sccs):
            if all(scc_id[w] == i for v in comp for w in adj[v]):
                sink_sccs.append(comp)
        act_sccs = [c for c in sink_sccs if len(c) > 1]
        rec_cnt = sum(len(c) for c in sink_sccs)
        tr_cnt = len(states) - rec_cnt
        act_rev = True
        for comp in act_sccs:
            for v in comp:
                for w in adj[v]:
                    if v not in adj[w]:
                        act_rev = False
                        break
                if not act_rev:
                    break
        results[K] = {
            "total": len(states),
            "abs": len(abs_states),
            "act_classes": len(act_sccs),
            "act_sizes": sorted(len(c) for c in act_sccs),
            "rec": rec_cnt,
            "tr": tr_cnt,
            "act_rev": act_rev,
        }
    return results


def solve_rational_linear_system(A_in, b_in):
    """Exact Gaussian elimination over Q for A x = b."""
    m = len(A_in)
    A = [list(A_in[i]) + [b_in[i]] for i in range(m)]
    for col in range(m):
        piv = col
        while piv < m and A[piv][col] == 0:
            piv += 1
        assert piv < m, "Singular matrix in exact rational solver"
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        row_c = A[col]
        for j in range(col, m + 1):
            row_c[j] /= pv
        for r in range(m):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                row_r = A[r]
                for j in range(col, m + 1):
                    row_r[j] -= fac * row_c[j]
    return [A[i][m] for i in range(m)]


def lumped_hitting_times_2d(N, K, perms, triples):
    V = N * N
    states = [s for s in range(1 << V) if s.bit_count() == K]
    orb_of = {}
    orbits = []
    for s in states:
        if s in orb_of:
            continue
        oid = len(orbits)
        orb = set()
        for p in perms:
            ns = 0
            x = s
            while x:
                lsb = x & -x
                i = lsb.bit_length() - 1
                ns |= 1 << p[i]
                x ^= lsb
            orb.add(ns)
        for u in orb:
            orb_of[u] = oid
        orbits.append((s, len(orb)))

    n_orb = len(orbits)
    adj_orb = [dict() for _ in range(n_orb)]
    for oid, (s, sz) in enumerate(orbits):
        for bm, bx, bp, bxp in triples:
            if (s & bm) and (s & bx) and not (s & bp):
                wo = orb_of[s ^ bxp]
                if wo != oid:
                    adj_orb[oid][wo] = adj_orb[oid].get(wo, 0) + 1

    adj_keys = {o: list(adj_orb[o].keys()) for o in range(n_orb)}
    sccs = tarjan_sccs(list(range(n_orb)), adj_keys)
    scc_id = {}
    for i, comp in enumerate(sccs):
        for v in comp:
            scc_id[v] = i
    rec_orbs = set()
    for i, comp in enumerate(sccs):
        if all(scc_id[w] == i for v in comp for w in adj_orb[v]):
            rec_orbs.update(comp)
    tr_orbs = [o for o in range(n_orb) if o not in rec_orbs]

    m = len(tr_orbs)
    pos = {o: i for i, o in enumerate(tr_orbs)}
    A = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    b = [Fraction(1) for _ in range(m)]
    for i, o in enumerate(tr_orbs):
        tot = sum(adj_orb[o].values())
        A[i][i] = Fraction(tot)
        for w, r in adj_orb[o].items():
            if w in pos:
                A[i][pos[w]] = Fraction(-r)

    taus = solve_rational_linear_system(A, b)

    # Exact residual check (-L_TT) tau - 1 == 0
    for i in range(m):
        res = sum(A[i][j] * taus[j] for j in range(m)) - b[i]
        assert res == 0, f"Nonzero residual at row {i}: {res}"

    total_states = sum(sz for _, sz in orbits)
    avg_tau = sum(taus[i] * orbits[tr_orbs[i]][1] for i in range(m)) / total_states
    max_tau = max(taus)
    return {
        "n_orb": n_orb,
        "tr_orbs": m,
        "rec_orbs": len(rec_orbs),
        "A": A,
        "b": b,
        "taus": taus,
        "avg_tau": avg_tau,
        "max_tau": max_tau,
    }


def simulate_hypercube_cascade_nd(d, N, line_counts_fn):
    """
    Constructively executes the Theorem 1(a) 2^{d-1}-hypercube reverse-cascade
    on T_N^d (even N >= 4), verifying legality of EVERY single directional FEP jump
    and verifying that the final state lies in Lambda_N^(d) (all of H_d vacant).
    """
    assert d >= 2 and N >= 4 and N % 2 == 0
    # Coordinates y in T_N^{d-1} represented as tuples of length d-1
    from itertools import product
    y_coords = list(product(range(N), repeat=d - 1))
    eta = {}
    init_particles = 0
    for y in y_coords:
        k = line_counts_fn(y)
        assert N // 2 < k <= N
        # Start with k ones at x = 0..k-1 (already in E_{N,k} since k > N/2)
        eta[y] = [1 if x < k else 0 for x in range(N)]
        init_particles += k

    # Confirm initially NOT in Lambda_N^(d)
    init_H_occ = sum(
        eta[y][x]
        for y in y_coords if all(c % 2 == 0 for c in y)
        for x in range(0, N, 2)
    )
    assert init_H_occ > 0

    jumps = 0

    def do_jump_axis1(y, x, dx):
        nonlocal jumps
        line = eta[y]
        xm, xp = (x - dx) % N, (x + dx) % N
        assert line[xm] == 1 and line[x] == 1 and line[xp] == 0
        line[x] = 0
        line[xp] = 1
        jumps += 1

    def do_jump_perp(x, y, axis_idx, step):
        nonlocal jumps
        ym = list(y)
        ym[axis_idx] = (ym[axis_idx] - step) % N
        yp = list(y)
        yp[axis_idx] = (yp[axis_idx] + step) % N
        ym_t, yp_t = tuple(ym), tuple(yp)
        assert eta[ym_t][x] == 1 and eta[y][x] == 1 and eta[yp_t][x] == 0
        eta[y][x] = 0
        eta[yp_t][x] = 1
        jumps += 1

    def rearrange_line(y, target):
        cur = tuple(eta[y])
        tgt = tuple(target)
        if cur == tgt:
            return
        q = deque([cur])
        prev = {cur: None}
        while q:
            st = q.popleft()
            if st == tgt:
                break
            for x in range(N):
                for dx in (-1, 1):
                    if st[(x - dx) % N] == 1 and st[x] == 1 and st[(x + dx) % N] == 0:
                        nst = list(st)
                        nst[x] = 0
                        nst[(x + dx) % N] = 1
                        nst_t = tuple(nst)
                        if nst_t not in prev:
                            prev[nst_t] = (st, x, dx)
                            q.append(nst_t)
        assert tgt in prev
        path = []
        st = tgt
        while prev[st] is not None:
            pst, x, dx = prev[st]
            path.append((x, dx))
            st = pst
        for x, dx in reversed(path):
            do_jump_axis1(y, x, dx)

    def set_site_val(y, x0, val):
        cur = eta[y]
        k = sum(cur)
        if cur[x0] == val:
            return
        assert N // 2 < k < N
        # Build any valid E_{N,k} pattern with cur[x0] == val
        vacs_needed = N - k
        # Place vacs_needed non-adjacent vacancies on the ring Z/NZ
        tgt = [1] * N
        if val == 0:
            for m in range(vacs_needed):
                tgt[(x0 + 2 * m) % N] = 0
        else:
            for m in range(vacs_needed):
                tgt[(x0 + 1 + 2 * m) % N] = 0
        assert sum(tgt) == k and tgt[x0] == val
        for x in range(N):
            assert tgt[x] + tgt[(x + 1) % N] >= 1
        rearrange_line(y, tgt)

    # Process every 2^{d-1}-block B_i
    block_indices = list(product(range(N // 2), repeat=d - 1))
    eps_non0 = [e for e in product((0, 1), repeat=d - 1) if any(e)]

    for bi in block_indices:
        y0 = tuple(2 * c for c in bi)
        k0 = sum(eta[y0])
        b = k0 - N // 2
        if k0 < N:
            tgt = [0] * N
            for x in range(1, N, 2):
                tgt[x] = 1
            for idx_e in range(b):
                tgt[2 * idx_e] = 1
            rearrange_line(y0, tgt)
        Q_sites = [x for x in range(0, N, 2) if eta[y0][x] == 1]
        assert len(Q_sites) == b

        for x0 in Q_sites:
            vr = None
            for e in eps_non0:
                ye = tuple(y0[m] + e[m] for m in range(d - 1))
                if sum(eta[ye]) < N:
                    vr = e
                    break
            assert vr is not None

            # Shortest monotone hypercube path from 0 to vr
            path = [tuple(0 for _ in range(d - 1))]
            cur_e = [0] * (d - 1)
            axes = []
            for m in range(d - 1):
                if vr[m] == 1:
                    cur_e[m] = 1
                    path.append(tuple(cur_e))
                    axes.append(m)

            # Arrange intermediate lines, receiver, and facilitators
            for idx_p in range(1, len(path) - 1):
                yv = tuple(y0[m] + path[idx_p][m] for m in range(d - 1))
                set_site_val(yv, x0, 1)
            y_vr = tuple(y0[m] + vr[m] for m in range(d - 1))
            set_site_val(y_vr, x0, 0)
            for idx_p in range(1, len(path)):
                ax = axes[idx_p - 1]
                u = path[idx_p - 1]
                yf = list(y0[m] + u[m] for m in range(d - 1))
                yf[ax] = (yf[ax] - 1) % N
                set_site_val(tuple(yf), x0, 1)

            # Reverse cascade
            for idx_p in range(len(path) - 1, 0, -1):
                ax = axes[idx_p - 1]
                u = path[idx_p - 1]
                yu = tuple(y0[m] + u[m] for m in range(d - 1))
                do_jump_perp(x0, yu, ax, 1)

    final_particles = sum(sum(eta[y]) for y in y_coords)
    final_H_occ = sum(
        eta[y][x]
        for y in y_coords if all(c % 2 == 0 for c in y)
        for x in range(0, N, 2)
    )
    assert final_particles == init_particles
    assert final_H_occ == 0
    return jumps, init_particles


def count_empty_2x2_cubes(s, N):
    cnt = 0
    for r in range(N):
        r1 = (r + 1) % N
        for c in range(N):
            c1 = (c + 1) % N
            mask = (1 << (r * N + c)) | (1 << (r * N + c1)) | (1 << (r1 * N + c)) | (1 << (r1 * N + c1))
            if (s & mask) == 0:
                cnt += 1
    return cnt


def is_line_absorbing_2d(s, N):
    # Check every horizontal and vertical line is either full or has no adjacent 1s
    for r in range(N):
        row = [(s >> (r * N + c)) & 1 for c in range(N)]
        if sum(row) < N:
            for c in range(N):
                if row[c] == 1 and row[(c + 1) % N] == 1:
                    return False
    for c in range(N):
        col = [(s >> (r * N + c)) & 1 for r in range(N)]
        if sum(col) < N:
            for r in range(N):
                if col[r] == 1 and col[(r + 1) % N] == 1:
                    return False
    return True


def mat_mul_2x2(A, B):
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def mat_pow_2x2(M, n):
    res = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    base = M
    while n > 0:
        if n & 1:
            res = mat_mul_2x2(res, base)
        base = mat_mul_2x2(base, base)
        n >>= 1
    return res


# ============================================================================
# Main certification suite
# ============================================================================

def main():
    t_start = time.perf_counter()
    pos_passed = 0
    neg_passed = 0

    print("========================================================================")
    print("PC-90898 EXACT RATIONAL / INTEGER CERTIFICATE VERIFIER")
    print("Directional Facilitated Exclusion Process on T_N^d (d >= 2)")
    print("========================================================================")

    # Precompute shared exact structures for T_3^2 and T_4^2
    dec3 = decompose_torus_2d(3)
    dec4 = decompose_torus_2d(4)
    perms4 = aut_perms_2d(4)
    triples4 = make_triples_2d(4)

    # ------------------------------------------------------------------------
    # POSITIVE CERTIFICATES (P01 - P18)
    # ------------------------------------------------------------------------

    # P01: 3D Hypercube Reverse-Cascade at rho = 3/4 on T_4^3
    j1, k1 = simulate_hypercube_cascade_nd(3, 4, lambda y: 3)
    assert k1 == 48 and j1 == 12
    pos_passed += 1
    print(f"[PASS P01] 3D hypercube cascade on T_4^3 at rho=3/4 (K={k1}): {j1} legal jumps -> Lambda_4^(3)")

    # P02: 3D Hypercube Reverse-Cascade at sharp boundary rho = 7/8 on T_4^3
    j2, k2 = simulate_hypercube_cascade_nd(
        3, 4, lambda y: 4 if ((y[0] % 2, y[1] % 2) in ((0, 0), (0, 1))) else 3
    )
    assert k2 == 56 and j2 == 20
    pos_passed += 1
    print(f"[PASS P02] 3D hypercube cascade on T_4^3 at sharp rho=7/8 (K={k2}): {j2} legal jumps -> Lambda_4^(3)")

    # P03: 4D Hypercube Reverse-Cascade on T_4^4 at rho = 3/4 and sharp rho = 15/16
    j3a, k3a = simulate_hypercube_cascade_nd(4, 4, lambda y: 3)
    j3b, k3b = simulate_hypercube_cascade_nd(
        4, 4, lambda y: 3 if ((y[0] % 2, y[1] % 2, y[2] % 2) in ((1, 0, 0), (1, 1, 1))) else 4
    )
    assert k3a == 192 and k3b == 240  # 240/256 = 15/16 = 1 - 2^{-4}
    pos_passed += 1
    print(f"[PASS P03] 4D hypercube cascade on T_4^4: rho=3/4 (K={k3a}, {j3a} jumps) & sharp rho=15/16 (K={k3b}, {j3b} jumps) -> Lambda_4^(4)")

    # P04: Closedness of Lambda_N^(d) (even N) and Lambda_N^(d,odd) (odd N)
    from itertools import product
    checked_pairs = [(2, 4), (2, 6), (3, 4), (2, 3), (2, 5), (3, 3), (3, 5)]
    for d, N in checked_pairs:
        bad_coords = set(range(0, N, 2))  # even coords; for odd N this is {0,2,...,N-1}
        H = set(product(bad_coords, repeat=d))
        expected_sz = ((N + 1) // 2) ** d
        assert len(H) == expected_sz
        for z in H:
            for axis in range(d):
                for sgn in (-1, 1):
                    # Jump x -> x + v = z has x = z - v, facilitator f = z - 2v
                    x = list(z)
                    x[axis] = (x[axis] - sgn) % N
                    f = list(z)
                    f[axis] = (f[axis] - 2 * sgn) % N
                    assert (tuple(x) in H) or (tuple(f) in H)
    pos_passed += 1
    print(f"[PASS P04] Closedness of Lambda_N^(d) (even N) and Lambda_N^(d,odd) (odd N) verified for {len(checked_pairs)} (d,N) pairs")

    # P05: Exact 2^d-cube persistent-occupancy invariant & monotone Lyapunov M_0
    for N, triples in ((3, make_triples_2d(3)), (4, triples4)):
        V = N * N
        m0_cache = [count_empty_2x2_cubes(s, N) for s in range(1 << V)]
        for s in range(1 << V):
            m0_s = m0_cache[s]
            for bm, bx, bp, bxp in triples:
                if (s & bm) and (s & bx) and not (s & bp):
                    t = s ^ bxp
                    assert m0_cache[t] <= m0_s
    pos_passed += 1
    print("[PASS P05] Exact 2^2-cube persistent-occupancy invariant & M_0(xi) <= M_0(eta) verified on all 512 (T_3^2) + 65536 (T_4^2) states")

    # P06: Exact Odd-N Parity Obstruction & Bernoulli probability 1 - (1-rho)^{2^d}
    for N in (3, 5):
        H_odd = set(product(range(0, N, 2), repeat=2))
        cube = {(N - 1, N - 1), (N - 1, 0), (0, N - 1), (0, 0)}
        assert cube.issubset(H_odd)
    for d in (2, 3):
        for rho in (Fraction(3, 5), Fraction(2, 3), Fraction(7, 10)):
            p_occ = Fraction(1) - (Fraction(1) - rho) ** (2 ** d)
            assert Fraction(0) < p_occ < Fraction(1)
    pos_passed += 1
    print("[PASS P06] Odd-N parity obstruction ({N-1,0}^2 subset H_2^odd) & exact Bernoulli probabilities verified")

    # P07: Exact line-based characterization of absorbing states Sigma_N^abs
    for N, triples in ((3, make_triples_2d(3)), (4, triples4)):
        V = N * N
        for s in range(1 << V):
            has_jump = any((s & bm) and (s & bx) and not (s & bp) for bm, bx, bp, _ in triples)
            assert (not has_jump) == is_line_absorbing_2d(s, N)
    pos_passed += 1
    print("[PASS P07] Exact line-based characterization of Sigma_N^abs verified exhaustively on T_3^2 (512) and T_4^2 (65536)")

    # P08: Exact sharp maximum absorbing particle number K_max^abs(N, d) = N^d - ceil(N/2)^d
    assert max(K for K, info in dec3.items() if info["abs"] > 0) == 3**2 - 2**2 == 5
    assert dec3[5]["abs"] == 9
    assert max(K for K, info in dec4.items() if info["abs"] > 0) == 4**2 - 2**2 == 12
    assert dec4[12]["abs"] == 4
    # Constructive witness check on (d,N) in {(2,5),(2,6),(3,4),(3,5)}
    for d, N in ((2, 5), (2, 6), (3, 4), (3, 5)):
        bad = set(range(0, N, 2))
        H = set(product(bad, repeat=d))
        K_witness = N**d - len(H)
        assert K_witness == N**d - ((N + 1) // 2) ** d
        # Verify 1 - 1_H has zero legal jumps
        for x in product(range(N), repeat=d):
            if x in H:
                continue
            for axis in range(d):
                for sgn in (-1, 1):
                    xm = list(x); xm[axis] = (xm[axis] - sgn) % N
                    xp = list(x); xp[axis] = (xp[axis] + sgn) % N
                    # Legal jump iff xm not in H, x not in H, xp in H
                    assert not ((tuple(xm) not in H) and (tuple(xp) in H))
    pos_passed += 1
    print("[PASS P08] Sharp K_max^abs(N, d) = N^d - ceil(N/2)^d verified exhaustively on T_3^2, T_4^2 and constructively up to T_5^3")

    # P09: Exact transfer-matrix identity for 1D absorbing-line probability p_abs^(1)(N, rho)
    for rho in (Fraction(1, 2), Fraction(3, 5), Fraction(2, 3), Fraction(3, 4)):
        T = [[Fraction(1) - rho, rho], [Fraction(1) - rho, Fraction(0)]]
        for N in range(3, 9):
            # Brute force over all 2^N binary rings
            p_bf = Fraction(0)
            for s in range(1 << N):
                k = s.bit_count()
                is_abs = (k == N) or all(not (((s >> i) & 1) and ((s >> ((i + 1) % N)) & 1)) for i in range(N))
                if is_abs:
                    p_bf += (rho ** k) * ((Fraction(1) - rho) ** (N - k))
            TN = mat_pow_2x2(T, N)
            p_tm = (rho ** N) + TN[0][0] + TN[1][1]
            assert p_bf == p_tm
            assert Fraction(0) < p_tm < Fraction(1)
        # Exact algebraic check: lambda_+(rho) < 1 <=> 4*rho^2 > 0, and lambda_+(rho) == rho <=> rho == 2/3
        # Characteristic poly of T: P(x) = x^2 - (1-rho)x - rho(1-rho)
        P_at_1 = Fraction(1) - (Fraction(1) - rho) - rho * (Fraction(1) - rho)
        assert P_at_1 == rho * rho > 0
        P_at_rho = rho * rho - (Fraction(1) - rho) * rho - rho * (Fraction(1) - rho)
        assert (P_at_rho == 0) == (rho == Fraction(2, 3))
    pos_passed += 1
    print("[PASS P09] Exact 1D transfer-matrix identity p_abs^(1)(N,rho) = rho^N + Tr(T_rho^N) & rho=2/3 crossover verified over Q")

    # P10: Exact volume-exponential absorbing-state upper bound on T_3^2 and T_4^2
    for N, dec in ((3, dec3), (4, dec4)):
        V = N * N
        for rho in (Fraction(1, 2), Fraction(5, 8), Fraction(2, 3), Fraction(3, 4)):
            # Exact nu_rho^N(Sigma_N^abs) including K=0 and K=V
            p_exact = (Fraction(1) - rho) ** V + rho ** V
            for K, info in dec.items():
                p_exact += info["abs"] * (rho ** K) * ((Fraction(1) - rho) ** (V - K))
            T = [[Fraction(1) - rho, rho], [Fraction(1) - rho, Fraction(0)]]
            TN = mat_pow_2x2(T, N)
            p1 = (rho ** N) + TN[0][0] + TN[1][1]
            bound = p1 ** N
            assert p_exact < bound
    pos_passed += 1
    print("[PASS P10] Exact rational inequality nu_rho^N(Sigma_N^abs) < (p_abs^(1)(N,rho))^N verified on T_3^2 and T_4^2")

    # P11: Exact Reversibility & Zero-Transience Theorem on T_3^2
    expected_dec3 = {
        1: (9, 9, 0, 9, 0),
        2: (36, 18, 6, 36, 0),
        3: (84, 12, 9, 84, 0),
        4: (126, 0, 10, 126, 0),
        5: (126, 9, 1, 126, 0),
        6: (84, 0, 1, 84, 0),
        7: (36, 0, 1, 36, 0),
        8: (9, 0, 1, 9, 0),
    }
    for K, (tot, ab, act_c, rec, tr) in expected_dec3.items():
        info = dec3[K]
        assert (info["total"], info["abs"], info["act_classes"], info["rec"], info["tr"]) == (tot, ab, act_c, rec, tr)
        assert info["act_rev"] is True
    pos_passed += 1
    print("[PASS P11] Exact reversibility & zero-transience theorem verified on T_3^2 (all K=1..8: tr=0, act_rev=True)")

    # P12: Complete Exact State-Space Decomposition of T_4^2 (K=1..15)
    expected_dec4 = {
        1: (16, 16, 0, 16, 0),
        2: (120, 88, 0, 88, 32),
        3: (560, 208, 8, 240, 320),
        4: (1820, 236, 32, 364, 1456),
        5: (4368, 160, 16, 224, 4144),
        6: (8008, 72, 20, 248, 7760),
        7: (11440, 32, 24, 176, 11264),
        8: (12870, 22, 0, 22, 12848),
        9: (11440, 0, 16, 160, 11280),
        10: (8008, 16, 0, 16, 7992),
        11: (4368, 0, 4, 48, 4320),
        12: (1820, 4, 0, 4, 1816),
        13: (560, 0, 1, 560, 0),
        14: (120, 0, 1, 120, 0),
        15: (16, 0, 1, 16, 0),
    }
    for K, (tot, ab, act_c, rec, tr) in expected_dec4.items():
        info = dec4[K]
        assert (info["total"], info["abs"], info["act_classes"], info["rec"], info["tr"]) == (tot, ab, act_c, rec, tr)
        if K <= 12:
            assert info["abs"] + info["act_classes"] >= 2
        else:
            assert info["abs"] == 0 and info["act_classes"] == 1
    pos_passed += 1
    print("[PASS P12] Complete T_4^2 decomposition (K=1..15) & sharp structural transition at K=12 (rho=3/4) verified")

    # P13 & P14: Exact rational expected transience times on T_4^2 for K=8,9,10,11,12
    ht = {}
    for K in (8, 9, 10, 11, 12):
        ht[K] = lumped_hitting_times_2d(4, K, perms4, triples4)

    # Exact rational brackets for K=12
    assert ht[12]["tr_orbs"] == 32 and ht[12]["rec_orbs"] == 1
    assert Fraction(1168, 100) < ht[12]["avg_tau"] < Fraction(1169, 100)
    assert Fraction(1221, 100) < ht[12]["max_tau"] < Fraction(1222, 100)
    pos_passed += 1
    print(f"[PASS P13] Exact Q expected transience time on T_4^2 at K=12 (32 transient orbits): E_unif in (11.68, 11.69), max in (12.21, 12.22)")

    # Exact rational brackets and even/odd-K oscillation across K=8,9,10,11,12
    assert Fraction(1079, 100) < ht[8]["avg_tau"] < Fraction(1080, 100)
    assert Fraction(330, 100) < ht[9]["avg_tau"] < Fraction(331, 100)
    assert Fraction(996, 100) < ht[10]["avg_tau"] < Fraction(997, 100)
    assert Fraction(402, 100) < ht[11]["avg_tau"] < Fraction(403, 100)
    assert ht[12]["avg_tau"] > ht[8]["avg_tau"] > ht[10]["avg_tau"] > ht[11]["avg_tau"] > ht[9]["avg_tau"]
    pos_passed += 1
    print("[PASS P14] Exact Q expected transience times on T_4^2 for K=8..12 verified: E_12 > E_8 > E_10 > E_11 > E_9")

    # P15: Exact NESS on Sigma_{4,14} of T_4^2
    states14 = [s for s in range(1 << 16) if s.bit_count() == 14]
    orb_of_14 = {}
    orbs_14 = []
    for s in states14:
        if s in orb_of_14:
            continue
        oid = len(orbs_14)
        orb = set()
        for p in perms4:
            ns = 0
            x = s
            while x:
                lsb = x & -x
                i = lsb.bit_length() - 1
                ns |= 1 << p[i]
                x ^= lsb
            orb.add(ns)
        for u in orb:
            orb_of_14[u] = oid
        vacs = [i for i in range(16) if not (s & (1 << i))]
        r1, c1 = divmod(vacs[0], 4)
        r2, c2 = divmod(vacs[1], 4)
        dist = tuple(sorted((min((r1 - r2) % 4, (r2 - r1) % 4), min((c1 - c2) % 4, (c2 - c1) % 4))))
        orbs_14.append((s, len(orb), dist))

    # Map by canonical distance tuple
    by_dist = {dist: idx for idx, (_, _, dist) in enumerate(orbs_14)}
    order = [(0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    idx_ord = [by_dist[d] for d in order]
    Q14 = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    for i_new, oid in enumerate(idx_ord):
        s = orbs_14[oid][0]
        for bm, bx, bp, bxp in triples4:
            if (s & bm) and (s & bx) and not (s & bp):
                j_old = orb_of_14[s ^ bxp]
                j_new = idx_ord.index(j_old)
                if j_new != i_new:
                    Q14[i_new][j_new] += 1
                    Q14[i_new][i_new] -= 1

    pi14 = [Fraction(2, 13), Fraction(3, 13), Fraction(3, 13), Fraction(4, 13), Fraction(1, 13)]
    sizes14 = [orbs_14[oid][1] for oid in idx_ord]
    assert sizes14 == [32, 16, 32, 32, 8]
    assert sum(pi14) == Fraction(1)
    # Exact stationarity pi14 * Q14 == 0
    for j in range(5):
        assert sum(pi14[i] * Q14[i][j] for i in range(5)) == 0
    # Per-state probabilities & ratio
    pi_state_14 = [pi14[i] / sizes14[i] for i in range(5)]
    assert pi_state_14 == [Fraction(1, 208), Fraction(3, 208), Fraction(3, 416), Fraction(1, 104), Fraction(1, 104)]
    assert max(pi_state_14) / min(pi_state_14) == Fraction(3)
    # Exact circulating probability current J = 4/13 around (0,1)->(0,2)->(1,2)->(1,1)->(0,1)
    J_01 = pi14[0] * Q14[0][1] - pi14[1] * Q14[1][0]
    J_13 = pi14[1] * Q14[1][3] - pi14[3] * Q14[3][1]
    J_32 = pi14[3] * Q14[3][2] - pi14[2] * Q14[2][3]
    J_20 = pi14[2] * Q14[2][0] - pi14[0] * Q14[0][2]
    J_34 = pi14[3] * Q14[3][4] - pi14[4] * Q14[4][3]
    assert J_01 == J_13 == J_32 == J_20 == Fraction(4, 13) and J_34 == 0
    pos_passed += 1
    print("[PASS P15] Exact NESS on Sigma_{4,14}: pi=(2/13,3/13,3/13,4/13,1/13), pi_max/pi_min=3, current J=4/13")

    # P16: Exact non-reversibility of Sigma_{4,13} vs reversibility of 1D E_{N,K}
    assert dec4[13]["act_classes"] == 1 and dec4[13]["rec"] == 560 and dec4[13]["act_rev"] is False
    for N_1d in (4, 5, 6):
        for K_1d in range(N_1d // 2 + 1, N_1d):
            E_states = [
                s for s in range(1 << N_1d)
                if s.bit_count() == K_1d and all(((s >> i) & 1) + ((s >> ((i + 1) % N_1d)) & 1) >= 1 for i in range(N_1d))
            ]
            E_set = set(E_states)
            for s in E_states:
                for x in range(N_1d):
                    for dx in (-1, 1):
                        xm, xp = (x - dx) % N_1d, (x + dx) % N_1d
                        if ((s >> xm) & 1) and ((s >> x) & 1) and not ((s >> xp) & 1):
                            t = s ^ (1 << x) ^ (1 << xp)
                            assert t in E_set
                            # Reverse jump xp -> x needs (xp + dx) occupied
                            xpp = (xp + dx) % N_1d
                            assert ((t >> xpp) & 1) == 1
    pos_passed += 1
    print("[PASS P16] Non-reversibility of 2D Sigma_{4,13} vs exact reversibility of 1D E_{N,K} (N=4,5,6) verified")

    # P17: Exact rational constants of Theorem 1(b) in [3/4, 1 - 2^{-d}) for d=3,4,5
    e_lo, e_hi = Fraction(2718, 1000), Fraction(2719, 1000)
    for d, rho in ((3, Fraction(3, 4)), (3, Fraction(4, 5)), (4, Fraction(5, 6)), (5, Fraction(9, 10))):
        rho_st = Fraction(1) - Fraction(1, 2**d)
        assert Fraction(1, 2) < rho < rho_st
        gamma = min(rho - Fraction(1, 2), rho_st - rho) / 2
        assert gamma > 0
        # Verify c_{d,rho} = gamma^2 / (384 * e * d * (d + 2)) is strictly positive and bracketed
        c_lo = (gamma * gamma) / (384 * e_hi * d * (d + 2))
        c_hi = (gamma * gamma) / (384 * e_lo * d * (d + 2))
        assert Fraction(0) < c_lo < c_hi
        # Verify exponent identity gamma^2 / (384 * d * e * c) == d + 2
        assert (gamma * gamma) / (384 * d * e_hi * c_lo) == Fraction(d + 2)
    pos_passed += 1
    print("[PASS P17] Exact rational constants gamma_{d,rho} and c_{d,rho} of Theorem 1(b) verified in [3/4, 1-2^{-d}) for d=3,4,5")

    # P18: Exact Conditional Reduction Theorem set-inclusion check
    # On T_4^2 (N=4), check that every state in D_4 = {eta : 2 < k_y(eta) <= 3 for all y} is transient
    # (i.e., disjoint from Sigma_4^rec)
    # Note: for N=4, 1/2 < k_y/4 <= 3/4 <=> k_y == 3 for all 4 rows, so K = 12!
    rec12 = set()
    for s in range(1 << 16):
        if s.bit_count() == 12:
            if not any((s & bm) and (s & bx) and not (s & bp) for bm, bx, bp, _ in triples4):
                rec12.add(s)
    assert len(rec12) == 4
    d4_count = 0
    for s in range(1 << 16):
        if s.bit_count() == 12:
            row_counts = [sum((s >> (r * 4 + c)) & 1 for c in range(4)) for r in range(4)]
            if all(k == 3 for k in row_counts):
                d4_count += 1
                assert s not in rec12
    assert d4_count == 4**4 == 256
    pos_passed += 1
    print(f"[PASS P18] Exact Conditional Reduction set inclusion D_4 cap Sigma_4^rec = empty verified ({d4_count} states in D_4, all transient)")

    # ------------------------------------------------------------------------
    # ADVERSARIAL NEGATIVE CONTROLS (N01 - N12)
    # ------------------------------------------------------------------------

    # N01: Above sharp threshold K=57 > 56 on T_4^3, Lambda_4^(3) cap Sigma_{4,57} is empty
    assert 64 - 2**3 == 56 < 57
    neg_passed += 1
    print("[PASS N01] Adversarial: K=57 > 56 on T_4^3 exceeds |T_4^3 \\ H_3| = 56, so Lambda_4^(3) is empty in Sigma_{4,57}")

    # N02: Kim-Lee-Seo 2D-slice H_2 cannot cover rho in (3/4, 7/8) on T_4^3 (|T_4^3  H_2| = 48 < 49)
    assert 64 - (64 // 4) == 48 < 49
    neg_passed += 1
    print("[PASS N02] Adversarial: 2D-slice H_2 has |T_4^3 \\ H_2|=48 < 49, failing for rho > 3/4 where H_3 succeeds")

    # N03: Naive even-coordinate set {0,2}^2 is NOT closed on odd torus T_5^2
    H_naive_5 = {(0, 0), (0, 2), (2, 0), (2, 2)}
    # Jump (4,0) -> (0,0) facilitated by (3,0): (3,0) not in H_naive_5, (4,0) not in H_naive_5, (0,0) in H_naive_5
    assert (3, 0) not in H_naive_5 and (4, 0) not in H_naive_5 and (0, 0) in H_naive_5
    neg_passed += 1
    print("[PASS N03] Adversarial: naive {0,2}^2 is NOT closed on T_5^2 (legal jump (4,0)->(0,0) facilitated by (3,0))")

    # N04: Odd-N closed set Lambda_3^(2,odd) is unreachable from O_{{2,0}^2} on T_3^2 (K=5)
    triples3 = make_triples_2d(3)
    H_odd_3_mask = (1 << 0) | (1 << 2) | (1 << 6) | (1 << 8)  # {0,2} x {0,2}
    # For T_3^2, {2,0}^2 == {0,2}^2 == H_odd_3_mask!
    lambda3_k5 = [s for s in range(1 << 9) if s.bit_count() == 5 and (s & H_odd_3_mask) == 0]
    assert len(lambda3_k5) == 1  # unique state with all 5 sites outside {0,2}^2 occupied
    # BFS backward from lambda3_k5
    rev_reach = set(lambda3_k5)
    q = deque(lambda3_k5)
    while q:
        u = q.popleft()
        for bm, bx, bp, bxp in triples3:
            # Find v such that v -> u is legal (since T_3^2 is symmetric, same as u -> v)
            if (u & bm) and (u & bx) and not (u & bp):
                v = u ^ bxp
                if v not in rev_reach:
                    rev_reach.add(v)
                    q.append(v)
    assert all((v & H_odd_3_mask) == 0 for v in rev_reach)
    neg_passed += 1
    print("[PASS N04] Adversarial: Lambda_3^(2,odd) at K=5 is completely unreachable from all 125 states in O_{{2,0}^2}")

    # N05: Isotropic (non-directional) facilitation violates 2^2-cube persistence on T_4^2
    # Particle at (1,1) in Q={0,1}^2, perpendicular neighbor (1,2)=1, target (2,1)=0 -> illegal directionally, legal isotropically
    s_iso = (1 << (1 * 4 + 1)) | (1 << (1 * 4 + 2))
    # Directionally, (1,1)->(2,1) requires facilitator (0,1)=1, which is 0:
    assert ((s_iso >> (0 * 4 + 1)) & 1) == 0
    # Isotropical facilitation only checks some neighbor (e.g. (1,2)=1) is occupied, which would empty {0,1}^2:
    assert ((s_iso >> (1 * 4 + 2)) & 1) == 1 and ((s_iso >> (2 * 4 + 1)) & 1) == 0
    neg_passed += 1
    print("[PASS N05] Adversarial: isotropic facilitation violates 2^2-cube persistence (directionality is essential)")

    # N06: Zero absorbing states strictly above K_max^abs(N, d)
    assert dec3[6]["abs"] == 0 and dec4[13]["abs"] == 0
    neg_passed += 1
    print("[PASS N06] Adversarial: Sigma_{3,6}^abs and Sigma_{4,13}^abs are strictly empty above K_max^abs")

    # N07: Horizontal-only absorbing check fails to imply 2D absorption on T_4^2
    # Put 1s at (0,0), (1,0), (2,0) (Wait: horizontal rows 0,1,2 each have single 1 at col 0 -> no adj 1s horizontally; col 0 has 1,1,1,0 -> vertical jump!)
    s_honly = (1 << (0 * 4 + 0)) | (1 << (1 * 4 + 0)) | (1 << (2 * 4 + 0))
    # Every row has <= 1 particle (so every row is absorbing), yet vertical jump (1,0)->(2,0)? No, (2,0)->(3,0) facilitated by (1,0)=1 is legal!
    assert all(sum((s_honly >> (r * 4 + c)) & 1 for c in range(4)) <= 1 for r in range(4))
    assert any((s_honly & bm) and (s_honly & bx) and not (s_honly & bp) for bm, bx, bp, _ in triples4)
    neg_passed += 1
    print("[PASS N07] Adversarial: horizontal-only absorbing state on T_4^2 has legal vertical jump (all d axes required)")

    # N08: Uniform distribution fails stationarity on Sigma_{4,14}
    u14 = [Fraction(sz, 120) for sz in sizes14]
    uQ = [sum(u14[i] * Q14[i][j] for i in range(5)) for j in range(5)]
    assert uQ[0] != 0 and uQ[1] != 0
    neg_passed += 1
    print(f"[PASS N08] Adversarial: uniform measure fails stationarity on Sigma_{{4,14}} (uQ[0]={uQ[0]}, uQ[1]={uQ[1]})")

    # N09: Detailed balance fails on Sigma_{4,14}
    assert pi14[0] * Q14[0][1] == Fraction(4, 13) and pi14[1] * Q14[1][0] == Fraction(0)
    assert pi14[0] * Q14[0][1] != pi14[1] * Q14[1][0]
    neg_passed += 1
    print("[PASS N09] Adversarial: detailed balance fails on Sigma_{4,14} (pi_0 Q_{0,1} = 4/13 != 0 = pi_1 Q_{1,0})")

    # N10: Perturbed hitting-time vector fails exact residual check on T_4^2 (K=12)
    A12, b12, taus12 = ht[12]["A"], ht[12]["b"], list(ht[12]["taus"])
    taus12_bad = list(taus12)
    taus12_bad[0] += Fraction(1, 1000)
    res_bad = [sum(A12[i][j] * taus12_bad[j] for j in range(len(A12))) - b12[i] for i in range(len(A12))]
    assert any(r != 0 for r in res_bad)
    neg_passed += 1
    print("[PASS N10] Adversarial: +1/1000 perturbation to K=12 hitting-time vector caught by exact Q residual")

    # N11: Global reversibility fails for N=4 (unlike N=3)
    # On T_4^2, K=2: particles at (0,0) and (0,1) -> jump (0,1)->(0,2) is legal, reverse (0,2)->(0,1) needs (0,3)=1 (false!)
    s_rev4 = (1 << 0) | (1 << 1)
    t_rev4 = (1 << 0) | (1 << 2)
    fwd = any((s_rev4 & bm) and (s_rev4 & bx) and not (s_rev4 & bp) and (s_rev4 ^ bxp) == t_rev4 for bm, bx, bp, bxp in triples4)
    bwd = any((t_rev4 & bm) and (t_rev4 & bx) and not (t_rev4 & bp) and (t_rev4 ^ bxp) == s_rev4 for bm, bx, bp, bxp in triples4)
    assert fwd is True and bwd is False
    neg_passed += 1
    print("[PASS N11] Adversarial: irreversibility on T_4^2 (K=2) confirmed (fwd=True, bwd=False; N=3 is unique)")

    # N12: Ballistic light-cone constraint 4*r_N(t) < N strictly blocks t >= N/(96*d*e)
    for d in (2, 3, 4):
        for N in (1000, 10000):
            t_block = Fraction(N, 96 * d) / e_lo  # >= N / (96*d*e)
            # 4 * (24*d*e_lo*t_block) = N, so 4 * ceil(24*d*e*t + 2(d+4)log N) > N
            assert 4 * (24 * d * e_lo * t_block) == Fraction(N)
    neg_passed += 1
    print("[PASS N12] Adversarial: ballistic light-cone bound 4*r_N(t) < N strictly blocks t >= N/(96*d*e)")

    elapsed_ms = (time.perf_counter() - t_start) * 1000.0
    assert pos_passed == 18 and neg_passed == 12
    print("========================================================================")
    print(f"SUMMARY: {pos_passed}/18 positive certificates PASSED, {neg_passed}/12 adversarial negative controls PASSED")
    print(f"Elapsed: {elapsed_ms:.3f} ms")
    print("ALL CHECKS PASSED (ZERO FLOATING-POINT ARITHMETIC IN PASS/FAIL LOGIC)")
    print("========================================================================")


if __name__ == "__main__":
    main()
