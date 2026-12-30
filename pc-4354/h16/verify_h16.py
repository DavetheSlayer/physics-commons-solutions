#!/usr/bin/env python3
"""
Standalone exact-integer / rational verifier for OpenRSI Physics Commons PC-4354
Block H16: Universal charge-gap lower bound for the 2D repulsive Hubbard model on
all square tori L >= 4, arbitrary complex nearest-neighbor hopping |t_ij| = t,
all charge sectors |q| <= L^2, and all U >= U_0.

Requirements: Python 3.9+ standard library ONLY.
Zero floating-point trust in any inequality check:
  - Stage 1: Exact integer Cholesky + exact integer Gershgorin diagonal dominance
             across all 8 Z_2^3 symmetry blocks (924 states) of the 12-site
             plaquette+legs Heisenberg cluster H_12, plus torus distinctness.
  - Stage 2: Exact rational (Fraction + math.isqrt) verification of c <= c_v(U_0),
             universal dimer vacancy bonus dd <= Delta_d(U_0) for all d in {0..6},
             U >= U_0 monotonicity & linear slope, and neighbor ratio h(a-v) >= c h(a).
  - Stage 3: Exact integer/rational verification of compact x tail graph norm CT_norm,
             C_1, C_2 = 80 B_1 ell chi, and eta = U_0 + 8c - C_1 - eps * C_2 > 0.
  - Stage 4: Exact integer/rational verification of B_comp, B_tail, B_tot, and
             gap_0 = U_0/2 + 4c - 4 - B_tot >= gap_lb > 0.
  - Stage 5: Exact integer/rational verification of the Riccati inequality
             2(Kh)(u) + K(u) + M_0(u) <= (U_0 + 8c) H(u) + eta * eps * tilde_psi(u)
             for ALL displacement classes 1 <= ux <= 2R + 1, 0 <= uy <= ux.
"""

import json
import math
import os
import sys
import time
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1))
T_SCALE = 10**18  # Weight integer scale


def isqrt_floor(q: Q, K: int = 10**15) -> Q:
    """Exact rational r = floor(sqrt(q)*K)/K with proved r^2 <= q."""
    assert q >= 0
    num = q.numerator * K * K // q.denominator
    r = Q(math.isqrt(num), K)
    assert r * r <= q
    return r


def isqrt_ceil(q: Q, K: int = 10**15) -> Q:
    """Exact rational r >= sqrt(q) with proved r^2 >= q."""
    assert q >= 0
    num = q.numerator * K * K // q.denominator
    s = math.isqrt(num)
    r = Q(s, K)
    if r * r < q:
        r = Q(s + 1, K)
    assert r * r >= q
    return r


def ceil_div(num: int, den: int) -> int:
    """Exact integer ceiling of num / den for num >= 0, den > 0."""
    assert den > 0 and num >= 0
    return (num + den - 1) // den


def star_lmax_exact(w: list) -> int:
    """
    Exact integer upper bound T_int >= lambda_max(sum_k w_k * 2 P^0_{0,k})
    for non-negative integer weights w = [w_0, ..., w_{n-1}], n <= 4.
    Certifies sum_k w_k / (T_int - w_k) <= 1 in exact integer arithmetic!
    """
    n = len(w)
    if n == 0:
        return 0
    if n == 1:
        return 2 * w[0]
    mx = max(w)
    sm = sum(w)
    # Candidate float via 4 Newton iterations (untrusted hint only)
    t = float(sm + mx)
    for _ in range(4):
        num = 0.0
        den = 0.0
        for wk in w:
            q = wk / (t - wk)
            num += wk * q
            den += q
        t = sm + num / den
    T = max(mx + 1, math.ceil(t))
    # Exact integer secular check: sum_k w_k * prod_{j!=k}(T - w_j) <= prod_j(T - w_j)
    while True:
        if n == 2:
            d0, d1 = T - w[0], T - w[1]
            if w[0] * d1 + w[1] * d0 <= d0 * d1:
                return T
        elif n == 3:
            d0, d1, d2 = T - w[0], T - w[1], T - w[2]
            lhs = w[0] * d1 * d2 + w[1] * d0 * d2 + w[2] * d0 * d1
            if lhs <= d0 * d1 * d2:
                return T
        else:
            d0, d1, d2, d3 = T - w[0], T - w[1], T - w[2], T - w[3]
            lhs = (
                w[0] * d1 * d2 * d3
                + w[1] * d0 * d2 * d3
                + w[2] * d0 * d1 * d3
                + w[3] * d0 * d1 * d2
            )
            if lhs <= d0 * d1 * d2 * d3:
                return T
        T += 1


def bound_grid_exact(
    Eh: dict,
    Ev: dict,
    lam12: Q,
    S_edge: int,
    use_plaq: bool = True,
    opt_steps: int = 0,
) -> Q:
    """
    Exact rational upper bound on ||sum_e W_e (2 P^0_e)|| for sparse integer-scaled
    grid edge dictionaries Eh[(i,j)] (horizontal (i,j)-(i+1,j)) and Ev[(i,j)]
    (vertical (i,j)-(i,j+1)), where each stored integer >= W_e * S_edge.
    Zero floating-point trust:
      - Plaquette peeling subtracts exact integer take (even) and take//2,
        keeping all remaining edge weights >= 0.
      - Star split partitions each integer edge W = a + b with a >= 0, b >= 0, a+b == W.
      - Each star norm is certified by star_lmax_exact in exact integer arithmetic.
    """
    # Copy sparse dicts so callers can reuse
    eh = {k: v for k, v in Eh.items() if v > 0}
    ev = {k: v for k, v in Ev.items() if v > 0}
    if not eh and not ev:
        return Q(0)

    plaq_take_sum = 0
    if use_plaq:
        # Candidate plaquettes (i, j) where (i, j) is in eh and ev
        cand = [k for k in eh if k in ev]
        for p in range(2):
            for (i, j) in cand:
                c = eh.get((i, j), 0)
                if c < 4:
                    continue
                v2 = eh.get((i, j + 1), 0)
                if v2 < c:
                    c = v2
                v3 = ev.get((i, j), 0)
                if v3 < c:
                    c = v3
                v4 = ev.get((i + 1, j), 0)
                if v4 < c:
                    c = v4
                if c < 4:
                    continue
                # 8 leg bonds (each needs take // 2)
                mn = eh.get((i - 1, j), 0)
                for val in (
                    ev.get((i, j - 1), 0),
                    eh.get((i + 1, j), 0),
                    ev.get((i + 1, j - 1), 0),
                    eh.get((i + 1, j + 1), 0),
                    ev.get((i + 1, j + 1), 0),
                    eh.get((i - 1, j + 1), 0),
                    ev.get((i, j + 1), 0),
                ):
                    if val < mn:
                        mn = val
                if 2 * mn < c:
                    c = 2 * mn
                if c < 4:
                    continue
                take = (35 * c) // 100 if p == 0 else (c // 2)
                take -= take & 1  # make even so half is exact integer
                if take <= 0:
                    continue
                half = take // 2
                eh[(i, j)] -= take
                eh[(i, j + 1)] -= take
                ev[(i, j)] -= take
                ev[(i + 1, j)] -= take
                eh[(i - 1, j)] -= half
                ev[(i, j - 1)] -= half
                eh[(i + 1, j)] -= half
                ev[(i + 1, j - 1)] -= half
                eh[(i + 1, j + 1)] -= half
                ev[(i + 1, j + 1)] -= half
                eh[(i - 1, j + 1)] -= half
                ev[(i, j + 1)] -= half
                plaq_take_sum += take

        # Exact non-negativity assertion
        for v in eh.values():
            assert v >= 0
        for v in ev.values():
            assert v >= 0

    # Collect active nodes and Dnode (max incident weight)
    Dnode = {}
    for (i, j), w in eh.items():
        if w > 0:
            if w > Dnode.get((i, j), 0):
                Dnode[(i, j)] = w
            if w > Dnode.get((i + 1, j), 0):
                Dnode[(i + 1, j)] = w
    for (i, j), w in ev.items():
        if w > 0:
            if w > Dnode.get((i, j), 0):
                Dnode[(i, j)] = w
            if w > Dnode.get((i, j + 1), 0):
                Dnode[(i, j + 1)] = w

    # Initial float split theta (untrusted hint; will be converted to exact int split a + b = W)
    thH = {
        (i, j): Dnode[(i, j)] / (Dnode[(i, j)] + Dnode[(i + 1, j)])
        for (i, j), w in eh.items()
        if w > 0
    }
    thV = {
        (i, j): Dnode[(i, j)] / (Dnode[(i, j)] + Dnode[(i, j + 1)])
        for (i, j), w in ev.items()
        if w > 0
    }

    if opt_steps > 0:
        nodes = list(Dnode.keys())
        step = 0.30
        for _ in range(opt_steps):
            lam_f = {}
            den_f = {}
            for (i, j) in nodes:
                wf = []
                w1 = eh.get((i - 1, j), 0)
                if w1 > 0:
                    v = w1 * (1.0 - thH[(i - 1, j)])
                    if v > 0.0:
                        wf.append(v)
                w2 = eh.get((i, j), 0)
                if w2 > 0:
                    v = w2 * thH[(i, j)]
                    if v > 0.0:
                        wf.append(v)
                w3 = ev.get((i, j - 1), 0)
                if w3 > 0:
                    v = w3 * (1.0 - thV[(i, j - 1)])
                    if v > 0.0:
                        wf.append(v)
                w4 = ev.get((i, j), 0)
                if w4 > 0:
                    v = w4 * thV[(i, j)]
                    if v > 0.0:
                        wf.append(v)
                if not wf:
                    lam_f[(i, j)] = 0.0
                    den_f[(i, j)] = 0.0
                    continue
                if len(wf) == 1:
                    l = 2.0 * wf[0]
                else:
                    mx = max(wf)
                    sm = sum(wf)
                    l = sm + mx
                    for _it in range(4):
                        num = 0.0
                        dv = 0.0
                        for x in wf:
                            q = x / (l - x)
                            num += x * q
                            dv += q
                        l = sm + num / dv
                lam_f[(i, j)] = l
                dm = 0.0
                for x in wf:
                    if l > x:
                        dm += x / ((l - x) * (l - x))
                den_f[(i, j)] = dm

            for (i, j), W in eh.items():
                if W <= 0:
                    continue
                t = thH[(i, j)]
                wL = W * t
                wR = W - wL
                lL, lR = lam_f[(i, j)], lam_f[(i + 1, j)]
                dL, dR = den_f[(i, j)], den_f[(i + 1, j)]
                gL = (lL / ((lL - wL) ** 2) / dL) if (dL > 0.0 and lL > wL) else 2.0
                gR = (lR / ((lR - wR) ** 2) / dR) if (dR > 0.0 and lR > wR) else 2.0
                t = t - step * (gL - gR)
                thH[(i, j)] = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)

            for (i, j), W in ev.items():
                if W <= 0:
                    continue
                t = thV[(i, j)]
                wB = W * t
                wT = W - wB
                lB, lT = lam_f[(i, j)], lam_f[(i, j + 1)]
                dB, dT = den_f[(i, j)], den_f[(i, j + 1)]
                gB = (lB / ((lB - wB) ** 2) / dB) if (dB > 0.0 and lB > wB) else 2.0
                gT = (lT / ((lT - wT) ** 2) / dT) if (dT > 0.0 and lT > wT) else 2.0
                t = t - step * (gB - gT)
                thV[(i, j)] = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
            step *= 0.85

    # Exact integer split: W = a + b with 0 <= a <= W, b = W - a
    node_w = {}
    for (i, j), W in eh.items():
        if W <= 0:
            continue
        a = int(round(W * thH[(i, j)]))
        if a < 0:
            a = 0
        elif a > W:
            a = W
        b = W - a
        assert a >= 0 and b >= 0 and a + b == W
        if a > 0:
            node_w.setdefault((i, j), []).append(a)
        if b > 0:
            node_w.setdefault((i + 1, j), []).append(b)
    for (i, j), W in ev.items():
        if W <= 0:
            continue
        a = int(round(W * thV[(i, j)]))
        if a < 0:
            a = 0
        elif a > W:
            a = W
        b = W - a
        assert a >= 0 and b >= 0 and a + b == W
        if a > 0:
            node_w.setdefault((i, j), []).append(a)
        if b > 0:
            node_w.setdefault((i, j + 1), []).append(b)

    star_sum = 0
    for ws in node_w.values():
        star_sum += star_lmax_exact(ws)

    return Q(plaq_take_sum, S_edge) * lam12 + Q(star_sum, S_edge)


# =============================================================================
# STAGE 1: Exact integer proof of ||H_12|| < lam12_num / lam12_den
# =============================================================================
def stage1_verify_plaq12(lam_num: int, lam_den: int) -> None:
    t0 = time.time()
    print("=== Stage 1: Exact Integer Proof of 12-Site Plaquette+Legs Cluster Norm ===")
    coords = [
        (0, 0), (1, 0), (1, 1), (0, 1),
        (-1, 0), (0, -1), (2, 0), (1, -1),
        (2, 1), (1, 2), (-1, 1), (0, 2),
    ]
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    assert max(xs) - min(xs) == 3 and max(ys) - min(ys) == 3
    for L in (4, 5, 6):
        assert len({(x % L, y % L) for x, y in coords}) == 12
    print("  [OK] All 12 vertices pairwise distinct on every torus L >= 4 (bounding box 3x3, checked L=4,5,6).")

    c_map = {c: i for i, c in enumerate(coords)}
    states = [sum(1 << b for b in comb) for comb in combinations(range(12), 6)]
    idx = {s: k for k, s in enumerate(states)}
    n = len(states)
    assert n == 924

    # 2 * H_12 has exact integer entries (plaquette edges weight 2, leg edges weight 1)
    edges2 = [
        (0, 1, 2), (1, 2, 2), (2, 3, 2), (3, 0, 2),
        (0, 4, 1), (0, 5, 1), (1, 6, 1), (1, 7, 1),
        (2, 8, 1), (2, 9, 1), (3, 10, 1), (3, 11, 1),
    ]
    H2_rows = []
    for k, s in enumerate(states):
        d = 0
        off = {}
        for i, j, w in edges2:
            bi, bj = 1 << i, 1 << j
            if bool(s & bi) != bool(s & bj):
                d += w
                k2 = idx[s ^ bi ^ bj]
                off[k2] = off.get(k2, 0) - w
        H2_rows.append([(k, d)] + list(off.items()))

    def perm_state(s, p):
        r = 0
        for i in range(12):
            if (s >> i) & 1:
                r |= 1 << p[i]
        return r

    p_rx = tuple(c_map[(1 - x, y)] for x, y in coords)
    p_ry = tuple(c_map[(x, 1 - y)] for x, y in coords)
    rx_idx = [idx[perm_state(s, p_rx)] for s in states]
    ry_idx = [idx[perm_state(s, p_ry)] for s in states]
    sf_idx = [idx[s ^ 4095] for s in states]

    visited = [False] * n
    orbits = []
    for k in range(n):
        if visited[k]:
            continue
        orb = []
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    m = k
                    if a:
                        m = rx_idx[m]
                    if b:
                        m = ry_idx[m]
                    if c:
                        m = sf_idx[m]
                    orb.append((a, b, c, m))
                    visited[m] = True
        orbits.append(orb)

    S = 10**8
    S2 = S * S
    total_dim = 0
    for sa in (1, -1):
        for sb in (1, -1):
            for sc in (1, -1):
                basis = []
                norms = []
                for orb in orbits:
                    vec = {}
                    for a, b, c, m in orb:
                        sgn = (sa if a else 1) * (sb if b else 1) * (sc if c else 1)
                        vec[m] = vec.get(m, 0) + sgn
                    vec = {m: v for m, v in vec.items() if v != 0}
                    if vec:
                        g = 0
                        for v in vec.values():
                            g = math.gcd(g, abs(v))
                        vec = {m: v // g for m, v in vec.items()}
                        basis.append(vec)
                        norms.append(sum(v * v for v in vec.values()))
                nb = len(basis)
                total_dim += nb
                st_to_b = {}
                for p_idx, vec in enumerate(basis):
                    for m, v in vec.items():
                        st_to_b[m] = (p_idx, v)
                # Build exact integer Gram-scaled matrix A = (2*lam_num)*G - lam_den*(2*H_12)_B
                A = [[0] * nb for _ in range(nb)]
                for p_idx, vec in enumerate(basis):
                    A[p_idx][p_idx] += 2 * lam_num * norms[p_idx]
                    for m1, vp in vec.items():
                        for m2, val in H2_rows[m1]:
                            if m2 in st_to_b:
                                q_idx, vq = st_to_b[m2]
                                A[p_idx][q_idx] -= lam_den * vp * vq * val

                # Float Cholesky hint -> rounded integer matrix Li
                Lf = [[0.0] * nb for _ in range(nb)]
                for i in range(nb):
                    for j in range(i + 1):
                        s_val = float(A[i][j]) * (1.0 - (1e-9 if i == j else 0.0)) - sum(
                            Lf[i][k] * Lf[j][k] for k in range(j)
                        )
                        if i == j:
                            assert s_val > 0.0
                            Lf[i][j] = math.sqrt(s_val)
                        else:
                            Lf[i][j] = s_val / Lf[j][j]
                Li = [[round(Lf[i][j] * S) for j in range(i + 1)] for i in range(nb)]

                # Exact integer Gershgorin strict diagonal dominance on E = S^2 * A - Li @ Li^T
                min_margin = None
                for i in range(nb):
                    row_sum = 0
                    diag_e = 0
                    Li_i = Li[i]
                    for j in range(nb):
                        m_ij = i if i < j else j
                        Lj_j = Li[j]
                        dot = 0
                        for k in range(m_ij + 1):
                            dot += Li_i[k] * Lj_j[k]
                        e_ij = S2 * A[i][j] - dot
                        if i == j:
                            diag_e = e_ij
                        else:
                            row_sum += abs(e_ij)
                    margin = diag_e - row_sum
                    assert margin > 0, f"Gershgorin failed in block ({sa},{sb},{sc}) row {i}"
                    if min_margin is None or margin < min_margin:
                        min_margin = margin
    assert total_dim == 924
    print(f"  [OK] All 8 Z_2^3 blocks (sum={total_dim}) EXACTLY PD for ||H_12|| < {lam_num}/{lam_den} ({time.time()-t0:.2f}s).")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions execute.")
    t_start = time.time()
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else (HERE / "cert_h16.json")
    cert = json.loads(cert_path.read_text())

    U0 = Q(cert["U0_num"], cert["U0_den"])
    c = Q(cert["c_num"], cert["c_den"])
    dd = Q(cert["dd_num"], cert["dd_den"])
    R = int(cert["R"])
    R0 = int(cert["R0"])
    eps = Q(cert["eps_num"], cert["eps_den"])
    gap_lb = Q(cert["gap_lb_num"], cert["gap_lb_den"])
    slope_lb = Q(cert["slope_lb_num"], cert["slope_lb_den"])
    lam_num = int(cert["lam12_num"])
    lam_den = int(cert["lam12_den"])
    lam12 = Q(lam_num, lam_den)

    print(f"Verifying PC-4354 Block H16: U0={float(U0):.4f} ({U0}), R={R}, R0={R0}, eps={eps}")

    # -------------------------------------------------------------------------
    # STAGE 1
    # -------------------------------------------------------------------------
    stage1_verify_plaq12(lam_num, lam_den)

    # Load integer weights H_int[x][y] on [-R, R]^2 (symmetric under D_4)
    H_oct = {}
    for row in cert["weights"]:
        ix, iy, val = int(row[0]), int(row[1]), int(row[2])
        assert 0 <= iy <= ix <= R and val >= 0
        H_oct[(ix, iy)] = val
    assert H_oct[(0, 0)] == 0
    assert len(H_oct) == (R + 1) * (R + 2) // 2

    def H_int_at(x: int, y: int) -> int:
        ax, ay = abs(x), abs(y)
        if ax > R or ay > R:
            return 0
        return H_oct[(ax, ay)] if ax >= ay else H_oct[(ay, ax)]

    def H0(x: int, y: int) -> Q:
        return Q(H_int_at(x, y), T_SCALE)

    def tilde_psi(x: int, y: int) -> Q:
        r2 = x * x + y * y
        return Q(R0 * R0, R0 * R0 + r2) ** 2

    def h_full(x: int, y: int) -> Q:
        if x == 0 and y == 0:
            return Q(0)
        return H0(x, y) + eps * tilde_psi(x, y)

    # -------------------------------------------------------------------------
    # STAGE 2: Exact rational vacancy, dimer, monotonicity, and ratio checks
    # -------------------------------------------------------------------------
    t2 = time.time()
    print("=== Stage 2: Exact Rational Vacancy, Dimer, Monotonicity & Ratio Checks ===")
    # 2a. Single-site vacancy c <= c_v(U_0)
    w_cv = 1 / c - 4 * c - U0 / 2
    assert w_cv > 0 and w_cv * w_cv >= U0 * U0 / 4 + 6
    print(f"  [OK] c = {c} <= c_v(U_0) verified in exact Q.")

    # 2b. Universal dimer vacancy dd <= Delta_d(U_0) for ALL d in {0..6}
    K_sq = 10**15
    E_dim_lo = isqrt_floor(U0 * U0 / 4 + 4, K_sq) - U0 / 2
    E_dim_hi = isqrt_ceil(U0 * U0 / 4 + 4, K_sq) - U0 / 2
    gamma_hi = Q(2, 1) / isqrt_floor(U0 * U0 + 16, K_sq)
    assert 2 * gamma_hi < 1
    A1_lo = U0 / 2 + isqrt_floor(U0 * U0 / 4 + 6, K_sq)
    cv_hi = Q(2, 1) / (A1_lo + isqrt_floor(A1_lo * A1_lo + 16, K_sq))
    ratio_hi = isqrt_ceil((1 + 2 * gamma_hi) / (1 - 2 * gamma_hi), K_sq)
    Aeff_hi = U0 / 2 + 1 + E_dim_hi + ratio_hi * isqrt_ceil(U0 * U0 / 4 + 6, K_sq)
    min_delta = None
    for d in range(7):
        N2_lo = (1 - 2 * gamma_hi) * d
        if d == 0:
            extra_lo = Q(0)
        else:
            extra_lo = Q(2, 1) * N2_lo / (Aeff_hi + isqrt_ceil(Aeff_hi * Aeff_hi + 4 * N2_lo, K_sq))
        delta_lo = E_dim_lo + extra_lo - (d + 1) * cv_hi
        assert delta_lo >= dd, f"Dimer bound failed at d={d}: {float(delta_lo)} < {float(dd)}"
        if min_delta is None or delta_lo < min_delta:
            min_delta = delta_lo
    print(f"  [OK] dd = {dd} <= min_{{0<=d<=6}} Delta_d(U_0) >= {float(min_delta):.6f} verified in exact Q.")

    # 2c. U >= U_0 monotonicity and linear slope
    assert Q(1, 2) - Q(4, 1) / (U0 * U0) >= slope_lb
    assert 1 - Q(11, 1) / (U0 * U0) > 0
    print(f"  [OK] U >= U_0 slope >= {slope_lb} and dimer pair monotonicity (1 - 11/U_0^2 > 0) verified.")

    # 2d. Tail parameters & neighbor ratio h(a-v) >= c * h(a)
    ell = Q(R0, R0 - 1) ** 2
    p_tail = 1 / ell
    B1 = Q(22, 7) * R0 * R0 * ell
    h1 = h_full(1, 0)
    H1 = H0(1, 0)
    assert H1 > 0 and p_tail >= c and 1 - 2 * c * h1 > 0
    # Verify h(a - v) >= c * h(a) for all a in octant (by D4 symmetry, all a in [-R, R]^2  {0})
    for ix in range(R + 1):
        for iy in range(ix + 1):
            if ix == 0 and iy == 0:
                continue
            ha = h_full(ix, iy)
            for vx, vy in DIRS:
                bx, by = ix - vx, iy - vy
                if bx == 0 and by == 0:
                    continue
                assert h_full(bx, by) >= c * ha, f"Ratio failed at ({ix},{iy})-({vx},{vy})"
    print(f"  [OK] Neighbor ratio h(a-v) >= c*h(a) verified across all {len(H_oct)-1} orbits ({time.time()-t2:.2f}s).")

    # -------------------------------------------------------------------------
    # STAGE 3: Exact CT_norm, C1, C2, eta > 0
    # -------------------------------------------------------------------------
    t3 = time.time()
    print("=== Stage 3: Exact Compact x Tail Graph Norm, C_1, C_2, and eta ===")
    S_edge = 10**18
    # Note: H1 < h1, and in the denominators using H0(1,0) <= h(1,0) is CONSERVATIVE
    # (smaller denominator -> larger upper bound on edge weights!).
    # We use H1 = H0(1,0) <= h1 everywhere in denominators!
    chi = 1 / (1 + H1 * (dd + 2 * (p_tail - c)))
    C2 = 80 * B1 * ell * chi

    # Precompute exact powers ell^k for k = 0..ceil(sqrt(2)*R)+2
    max_dist = math.isqrt(2 * R * R) + 3
    ell_pow = [Q(1)] * (max_dist + 1)
    for k in range(1, max_dist + 1):
        ell_pow[k] = ell_pow[k - 1] * ell

    # Build exact integer-ceiling grid for CT_norm
    Eh_ct = {}
    Ev_ct = {}
    A_den_ct = 1 + H1 * (dd - 2 * c)
    for vx, vy in DIRS:
        for x in range(-R, R + 1):
            for y in range(-R, R + 1):
                ha_int = H_int_at(x, y)
                if ha_int == 0:
                    continue
                ax, ay = x - vx, y - vy
                if ax == 0 and ay == 0:
                    continue
                ha = Q(ha_int, T_SCALE)
                hav = H0(ax, ay)
                k_av = 1 if (abs(ax) + abs(ay) == 1) else 0
                m_val = 1 + k_av
                extra_s4 = (ha / H1) if k_av else Q(0)
                den = A_den_ct + H1 * (p_tail + m_val * hav / ha + extra_s4)
                r2 = ax * ax + ay * ay
                dist = math.isqrt(r2 - 1) + 1  # exact ceil(sqrt(r2))
                w_q = ell_pow[dist] * ha / den
                w_int = ceil_div(w_q.numerator * S_edge, w_q.denominator)
                if vx == 1:
                    Eh_ct[(x - 1, y)] = Eh_ct.get((x - 1, y), 0) + w_int
                elif vx == -1:
                    Eh_ct[(x, y)] = Eh_ct.get((x, y), 0) + w_int
                elif vy == 1:
                    Ev_ct[(x, y - 1)] = Ev_ct.get((x, y - 1), 0) + w_int
                else:
                    Ev_ct[(x, y)] = Ev_ct.get((x, y), 0) + w_int

    CT_norm = bound_grid_exact(Eh_ct, Ev_ct, lam12, S_edge, use_plaq=True, opt_steps=5)
    C1 = 8 + 96 * ell / (R0 * R0) + 2 * CT_norm
    eta = U0 + 8 * c - C1 - eps * C2
    assert eta > 0, f"eta <= 0: {float(eta)}"
    print(f"  [OK] CT_norm <= {float(CT_norm):.6f}, C1 <= {float(C1):.6f}, eps*C2 <= {float(eps*C2):.6f}, eta >= {float(eta):.6f} ({time.time()-t3:.2f}s).")

    # -------------------------------------------------------------------------
    # STAGE 4: Exact B_comp, B_tail, B_tot, and gap_0 >= gap_lb
    # -------------------------------------------------------------------------
    t4 = time.time()
    print("=== Stage 4: Exact Endpoint Cost B_tot and Charge Gap Lower Bound ===")
    Eh_b = {}
    Ev_b = {}
    for vx, vy in DIRS:
        for x in range(-R, R + 1):
            for y in range(-R, R + 1):
                ha_int = H_int_at(x, y)
                if ha_int == 0:
                    continue
                ax, ay = x - vx, y - vy
                if ax == 0 and ay == 0:
                    continue
                ha = Q(ha_int, T_SCALE)
                hav = H0(ax, ay)
                k_av = 1 if (abs(ax) + abs(ay) == 1) else 0
                m_val = 1 + k_av
                extra_s4 = (ha / H1) if k_av else Q(0)
                den = 1 + H1 * (dd + m_val * hav / ha + extra_s4 + 1 - 2 * c)
                w_q = ha / den
                w_int = ceil_div(w_q.numerator * S_edge, w_q.denominator)
                if vx == 1:
                    Eh_b[(x - 1, y)] = Eh_b.get((x - 1, y), 0) + w_int
                elif vx == -1:
                    Eh_b[(x, y)] = Eh_b.get((x, y), 0) + w_int
                elif vy == 1:
                    Ev_b[(x, y - 1)] = Ev_b.get((x, y - 1), 0) + w_int
                else:
                    Ev_b[(x, y)] = Ev_b.get((x, y), 0) + w_int

    B_comp = bound_grid_exact(Eh_b, Ev_b, lam12, S_edge, use_plaq=True, opt_steps=5)
    B_tail = 5 * eps * B1 / (1 + H1 * (dd + 1 + p_tail - 2 * c))
    B_tot = B_comp + B_tail
    gap_0 = U0 / 2 + 4 * c - 4 - B_tot
    assert gap_0 >= gap_lb, f"gap_0 = {float(gap_0)} < gap_lb = {float(gap_lb)}"
    print(f"  [OK] B_comp <= {float(B_comp):.6f}, B_tail <= {float(B_tail):.6f}, B_tot <= {float(B_tot):.6f}, gap_0 >= {float(gap_0):.6f} >= {gap_lb} ({time.time()-t4:.2f}s).")

    # -------------------------------------------------------------------------
    # STAGE 5: Exact Riccati inequality across ALL 1 <= ux <= 2R+1, 0 <= uy <= ux
    # -------------------------------------------------------------------------
    t5 = time.time()
    print("=== Stage 5: Exact Riccati Verification Across Full Octant ===")
    # Precompute exact integer floor d_floor[di][x][y] <= d_v(x, y) * D_SCALE
    # (flooring the denominator makes W_u(e) = H(a)H(b)/(d(a)+d(b)) strictly LARGER -> conservative!)
    D_SCALE = 10**12
    d_base_q = Q(1, 2) + Q(1, 2) * H1 * dd - c * H1
    d_min_lo = (d_base_q.numerator * D_SCALE) // d_base_q.denominator
    assert d_min_lo > 0

    off = R
    size = 2 * R + 1
    H_grid = [[H_int_at(x, y) for y in range(-R, R + 1)] for x in range(-R, R + 1)]
    d_floor = [[[0] * size for _ in range(size)] for _ in range(4)]
    for di, (vx, vy) in enumerate(DIRS):
        for x in range(-R, R + 1):
            xi = x + off
            for y in range(-R, R + 1):
                ha_int = H_grid[xi][y + off]
                if ha_int == 0:
                    continue
                ax, ay = x - vx, y - vy
                if ax == 0 and ay == 0:
                    continue
                ha = Q(ha_int, T_SCALE)
                hav = H0(ax, ay)
                k_av = 1 if (abs(ax) + abs(ay) == 1) else 0
                m_val = 1 + k_av
                extra_s4 = (ha / H1) if k_av else Q(0)
                dq = d_base_q + H1 * (m_val * hav / ha + extra_s4)
                d_floor[di][xi][y + off] = (dq.numerator * D_SCALE) // dq.denominator

    # Exact value-threshold near/far split (100% exact integer arithmetic, zero float trust):
    # For any threshold th_int:
    #   - near pairs: max(H_int(a), H_int(b)) >= th_int (exact sparse grid + plaq+legs / star bound)
    #   - far pairs:  H_int(a) < th_int and H_int(b) < th_int (exact 1D integer convolution bound)
    #   - th_int = None (ux > R + 4): pure 1D exact integer convolution over all sites.
    def build_val_tier(th_int):
        if th_int is None:
            pts = []
        else:
            pts = [
                (x, y, H_grid[x + off][y + off])
                for x in range(-R, R + 1)
                for y in range(-R, R + 1)
                if H_grid[x + off][y + off] >= th_int
            ]
        P = [0] * size
        S = [0] * size
        for x in range(-R, R + 1):
            xi = x + off
            mx = 0
            sm = 0
            for y in range(-R, R + 1):
                v = H_grid[xi][y + off]
                if th_int is not None and v >= th_int:
                    continue
                if v > mx:
                    mx = v
                sm += v
            P[xi] = mx
            S[xi] = sm
        conv = [0] * (2 * R + 3)
        for sx in range(0, 2 * R + 3):
            b0 = max(-R, sx - R)
            b1 = min(R, sx + R)
            tot = 0
            for bx in range(b0, b1 + 1):
                ax = sx - bx
                t1 = P[ax + off] * S[bx + off]
                t2 = S[ax + off] * P[bx + off]
                tot += t1 if t1 < t2 else t2
            conv[sx] = tot
        return pts, conv

    TH_1 = 4 * 10**11    # 4e-7
    TH_2 = 10**12        # 1e-6
    TH_3 = 2 * 10**12    # 2e-6
    TH_4 = 5 * 10**12    # 5e-6
    TH_ORDER = (None, TH_4, TH_3, TH_2, TH_1)  # coarsest -> finest
    tiers = {th: build_val_tier(th) for th in TH_ORDER}

    def eval_M_u(ux: int, uy: int, th, use_plaq_u: bool, opt_u: int) -> Q:
        big_pts, conv_far = tiers[th]
        if th is None:
            M_u = Q(0)
            for vx, vy in DIRS:
                sx = ux + vx
                if 0 <= sx <= 2 * R + 2:
                    c_sx = conv_far[sx]
                    if c_sx > 0:
                        M_u += Q(c_sx * D_SCALE, T_SCALE * T_SCALE * d_min_lo)
            return M_u

        Eh_u = {}
        Ev_u = {}
        M_far_q = Q(0)
        for di, (vx, vy) in enumerate(DIRS):
            sx, sy = ux + vx, uy + vy
            df = d_floor[di]
            # Part 1: b in big_pts (H_int(b) >= th)
            for bx, by, hb in big_pts:
                if bx == vx and by == vy:
                    continue
                ax, ay = sx - bx, sy - by
                if abs(ax) > R or abs(ay) > R:
                    continue
                if (ax == 0 and ay == 0) or (ax == vx and ay == vy):
                    continue
                ha = H_grid[ax + off][ay + off]
                if ha == 0:
                    continue
                den_int = T_SCALE * (df[bx + off][by + off] + df[ax + off][ay + off])
                w_int = (ha * hb * D_SCALE + den_int - 1) // den_int
                if vx == 1:
                    key = (bx - 1, by)
                    Eh_u[key] = Eh_u.get(key, 0) + w_int
                elif vx == -1:
                    key = (bx, by)
                    Eh_u[key] = Eh_u.get(key, 0) + w_int
                elif vy == 1:
                    key = (bx, by - 1)
                    Ev_u[key] = Ev_u.get(key, 0) + w_int
                else:
                    key = (bx, by)
                    Ev_u[key] = Ev_u.get(key, 0) + w_int
            # Part 2: a in big_pts (H_int(a) >= th) and H_int(b) < th
            for ax, ay, ha in big_pts:
                if ax == vx and ay == vy:
                    continue
                bx, by = sx - ax, sy - ay
                if abs(bx) > R or abs(by) > R:
                    continue
                if (bx == 0 and by == 0) or (bx == vx and by == vy):
                    continue
                hb = H_grid[bx + off][by + off]
                if hb == 0 or hb >= th:
                    continue
                den_int = T_SCALE * (df[bx + off][by + off] + df[ax + off][ay + off])
                w_int = (ha * hb * D_SCALE + den_int - 1) // den_int
                if vx == 1:
                    key = (bx - 1, by)
                    Eh_u[key] = Eh_u.get(key, 0) + w_int
                elif vx == -1:
                    key = (bx, by)
                    Eh_u[key] = Eh_u.get(key, 0) + w_int
                elif vy == 1:
                    key = (bx, by - 1)
                    Ev_u[key] = Ev_u.get(key, 0) + w_int
                else:
                    key = (bx, by)
                    Ev_u[key] = Ev_u.get(key, 0) + w_int

            if 0 <= sx <= 2 * R + 2:
                c_sx = conv_far[sx]
                if c_sx > 0:
                    M_far_q += Q(c_sx * D_SCALE, T_SCALE * T_SCALE * d_min_lo)

        M_near = bound_grid_exact(Eh_u, Ev_u, lam12, S_edge, use_plaq=use_plaq_u, opt_steps=opt_u)
        return M_near + M_far_q

    # Precompute exact far-tail sum per (th, ux) so tier selection is O(1) per (ux, uy)
    far_by_th_ux = {}
    for th in TH_ORDER:
        _, conv_far = tiers[th]
        arr = [Q(0)] * (2 * R + 2)
        for ux in range(1, 2 * R + 2):
            tot = 0
            for vx, _ in DIRS:
                sx = ux + vx
                if 0 <= sx <= 2 * R + 2:
                    tot += conv_far[sx]
            arr[ux] = Q(tot * D_SCALE, T_SCALE * T_SCALE * d_min_lo)
        far_by_th_ux[th] = arr

    U_diag = U0 + 8 * c

    def check_ux_row(ux: int):
        row_max_nu = None
        row_worst = None
        row_checked = 0
        for uy in range(0, ux + 1):
            row_checked += 1
            kh_int = (
                H_int_at(ux + 1, uy)
                + H_int_at(ux - 1, uy)
                + H_int_at(ux, uy + 1)
                + H_int_at(ux, uy - 1)
            )
            k_u = 1 if (ux + uy == 1) else 0
            rhs_base = U_diag * H0(ux, uy)
            allow = eps * tilde_psi(ux, uy)
            base_excess = Q(2 * kh_int, T_SCALE) + k_u - rhs_base

            if ux <= 20:
                start_idx = len(TH_ORDER) - 1  # TH_1
                use_plaq_u = True
                opt_u = 5
            else:
                start_idx = len(TH_ORDER) - 1
                far_cap = Q(3, 10) * allow
                for idx_t, th_cand in enumerate(TH_ORDER):
                    if far_by_th_ux[th_cand][ux] < far_cap:
                        start_idx = idx_t
                        break
                use_plaq_u = (ux <= 44)
                opt_u = 0

            nu = None
            for idx_t in range(start_idx, len(TH_ORDER)):
                th_try = TH_ORDER[idx_t]
                M_u = eval_M_u(ux, uy, th_try, use_plaq_u, opt_u)
                nu = (base_excess + M_u) / allow
                if nu < eta:
                    break
                if not use_plaq_u and th_try is not None:
                    M_u = eval_M_u(ux, uy, th_try, True, 0)
                    nu = (base_excess + M_u) / allow
                    if nu < eta:
                        break

            assert nu < eta, f"Riccati failed at ({ux},{uy}): nu={float(nu):.6f} >= eta={float(eta):.6f}"
            if row_max_nu is None or nu > row_max_nu:
                row_max_nu = nu
                row_worst = (ux, uy)
        return row_checked, row_max_nu, row_worst

    n_workers = min(8, os.cpu_count() or 1)
    ux_list = list(range(1, 2 * R + 2))
    if n_workers > 1 and hasattr(os, "fork"):
        # Round-robin partition across forked workers via OS pipes (no /dev/shm needed)
        pipes = []
        pids = []
        for wid in range(n_workers):
            r_fd, w_fd = os.pipe()
            pid = os.fork()
            if pid == 0:
                os.close(r_fd)
                try:
                    w_checked = 0
                    w_max_nu = None
                    w_worst = None
                    for ux in ux_list[wid::n_workers]:
                        rc, rnu, rwu = check_ux_row(ux)
                        w_checked += rc
                        if w_max_nu is None or rnu > w_max_nu:
                            w_max_nu = rnu
                            w_worst = rwu
                    payload = json.dumps([w_checked, w_max_nu.numerator, w_max_nu.denominator, w_worst[0], w_worst[1]]).encode()
                    with os.fdopen(w_fd, "wb") as wf:
                        wf.write(payload)
                    os._exit(0)
                except BaseException as exc:
                    sys.stderr.write(f"Worker {wid} failed: {exc}\n")
                    os._exit(1)
            else:
                os.close(w_fd)
                pipes.append(r_fd)
                pids.append(pid)
        results = []
        for r_fd, pid in zip(pipes, pids):
            with os.fdopen(r_fd, "rb") as rf:
                data = rf.read()
            _, status = os.waitpid(pid, 0)
            assert os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0, f"Worker {pid} failed"
            wc, wn, wd, wx, wy = json.loads(data.decode())
            results.append((wc, Q(wn, wd), (wx, wy)))
    else:
        results = [check_ux_row(ux) for ux in ux_list]

    max_nu = None
    worst_u = None
    checked = 0
    for rc, rnu, rwu in results:
        checked += rc
        if max_nu is None or rnu > max_nu:
            max_nu = rnu
            worst_u = rwu

    margin = eta - max_nu
    print(f"  [OK] All {checked} displacement classes passed!")
    print(f"  Worst normalized excess: nu = {float(max_nu):.6f} at {worst_u} < eta = {float(eta):.6f} (margin = {float(margin):.6f})")
    print(f"  Stage 5 elapsed: {time.time()-t5:.2f}s")
    print("=" * 72)
    print(f"VERDICT: PROVED")
    print(f"Theorem (PC-4354 Block H16, Universal):")
    print(f"  For all L >= 4, arbitrary complex hopping |t_ij| = t, all |q| <= L^2, and all U >= {float(U0):.2f}t:")
    print(f"    delta_+(U), delta_-(U) >= {float(gap_lb):.2f}t + {float(slope_lb):.2f} * (U - {float(U0):.2f}t)")
    print(f"    (exact verified gap_0 >= {float(gap_0):.6f}t, eta >= {float(eta):.6f}, max_nu <= {float(max_nu):.6f})")
    print(f"Total runtime: {time.time()-t_start:.2f}s")


if __name__ == "__main__":
    main()
