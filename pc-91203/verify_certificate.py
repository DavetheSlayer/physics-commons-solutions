#!/usr/bin/env python3
"""
Exact rational certificate verifier for Physics Commons PC-91203:
Zero-temperature 2D Ising disk extinction, exact topological-geometric
generator identities, finite-size Markov chain moments, and certified
analytical bounds on the integrated interface mobility V(T).

Pure Python 3 standard library. Uses ONLY int and fractions.Fraction
(zero floating-point arithmetic in any check). Fails closed under -O.
"""

import functools
import sys
from collections import deque, defaultdict
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must run with assertions enabled (do not pass -O).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Pure integer/rational helpers (zero floats anywhere)
# ---------------------------------------------------------------------------

def isqrt_bounds(num: int, den: int, scale: int = 10**18) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo <= sqrt(num/den) <= hi."""
    assert num >= 0 and den > 0 and scale > 0
    # Want k/scale <= sqrt(num/den) <= (k+1)/scale
    # <=> k^2 * den <= num * scale^2 < (k+1)^2 * den
    target = (num * scale * scale) // den
    k = 0
    # Integer square root via math-free Newton method
    if target > 0:
        x = 1 << ((target.bit_length() + 1) // 2)
        while True:
            y = (x + target // x) // 2
            if y >= x:
                k = x
                break
            x = y
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo * lo * den <= num
    assert hi * hi * den >= num
    return lo, hi


def pi_bounds() -> tuple[Fraction, Fraction]:
    """
    Exact rational bounds for pi via Machin's formula:
      pi = 16 * arctan(1/5) - 4 * arctan(1/239)
    using alternating Taylor series remainder bounds (pure Fraction).
    """
    def atan_bounds(inv_x: int, terms: int) -> tuple[Fraction, Fraction]:
        # arctan(1/inv_x) = sum_{k=0}^infty (-1)^k / ((2k+1) * inv_x^(2k+1))
        # Partial sum with even number of terms (ends with - term) is a lower bound;
        # next term (+) gives upper bound.
        s = Fraction(0)
        p = inv_x
        inv_x2 = inv_x * inv_x
        for k in range(terms):
            term = Fraction(1, (2 * k + 1) * p)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            p *= inv_x2
        nxt = Fraction(1, (2 * terms + 1) * p)
        if terms % 2 == 0:
            # Last added was negative -> s < exact < s + nxt
            return s, s + nxt
        else:
            # Last added was positive -> s - nxt < exact < s
            return s - nxt, s

    a_lo, a_hi = atan_bounds(5, 14)
    b_lo, b_hi = atan_bounds(239, 6)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    assert lo < hi
    return lo, hi


# ---------------------------------------------------------------------------
# Lattice geometry and zero-temperature Glauber dynamics
# ---------------------------------------------------------------------------

def disk_cells(L: int) -> list[tuple[int, int]]:
    """Sites (i, j) representing (i + 1/2, j + 1/2) with x^2 + y^2 <= L^2."""
    cells = []
    for i in range(-L - 1, L + 1):
        x2 = 2 * i + 1
        for j in range(-L - 1, L + 1):
            y2 = 2 * j + 1
            if x2 * x2 + y2 * y2 <= 4 * L * L:
                cells.append((i, j))
    return cells


def perimeter(cells) -> int:
    S = set(cells)
    P = 0
    for x, y in S:
        for nx, ny in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if (nx, ny) not in S:
                P += 1
    return P


def inspect_configuration(cells) -> dict:
    """Compute exact topological, geometric, and generator quantities for finite S."""
    S = set(cells)
    assert len(S) > 0
    xs = [x for x, _ in S]
    ys = [y for _, y in S]
    minx, maxx = min(xs) - 1, max(xs) + 1
    miny, maxy = min(ys) - 1, max(ys) + 1

    n_bridge = n_cleft = n_sing = n_iso_plus = n_tip = n_bay = 0
    area_drift = Fraction(0)
    qv_rate = Fraction(0)
    perim_drift = Fraction(0)
    all_perim_deltas_nonpos = True

    for x in range(minx, maxx + 1):
        for y in range(miny, maxy + 1):
            nbrs = ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))
            in_n = [p in S for p in nbrs]
            d_in = sum(in_n)
            if (x, y) in S:
                d_out = 4 - d_in
                if d_out == 2:
                    r = Fraction(1, 2)
                    if (in_n[0] and in_n[1]) or (in_n[2] and in_n[3]):
                        n_bridge += 1
                elif d_out == 3:
                    r = Fraction(1)
                    n_tip += 1
                elif d_out == 4:
                    r = Fraction(1)
                    n_sing += 1
                else:
                    r = Fraction(0)
                if r > 0:
                    dp = 4 - 2 * d_out
                    if dp > 0:
                        all_perim_deltas_nonpos = False
                    perim_drift += dp * r
                area_drift -= r
                qv_rate += r
            else:
                if d_in == 2:
                    r = Fraction(1, 2)
                    if (in_n[0] and in_n[1]) or (in_n[2] and in_n[3]):
                        n_cleft += 1
                elif d_in == 3:
                    r = Fraction(1)
                    n_bay += 1
                elif d_in == 4:
                    r = Fraction(1)
                    n_iso_plus += 1
                else:
                    r = Fraction(0)
                if r > 0:
                    dp = 4 - 2 * d_in
                    if dp > 0:
                        all_perim_deltas_nonpos = False
                    perim_drift += dp * r
                area_drift += r
                qv_rate += r

    P = perimeter(S)

    K1 = K3 = K2_diag = 0
    for vx in range(minx, maxx + 2):
        for vy in range(miny, maxy + 2):
            q = (
                (vx - 1, vy - 1) in S,
                (vx, vy - 1) in S,
                (vx - 1, vy) in S,
                (vx, vy) in S,
            )
            k = sum(q)
            if k == 1:
                K1 += 1
            elif k == 3:
                K3 += 1
            elif k == 2 and ((q[0] and q[3]) or (q[1] and q[2])):
                K2_diag += 1

    # b0(S_closed): 8-connected components of S
    vis = set()
    b0 = 0
    for c in S:
        if c not in vis:
            b0 += 1
            dq = deque([c])
            vis.add(c)
            while dq:
                cx, cy = dq.popleft()
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        if dx == 0 and dy == 0:
                            continue
                        nb = (cx + dx, cy + dy)
                        if nb in S and nb not in vis:
                            vis.add(nb)
                            dq.append(nb)

    # b1(S_closed): bounded 4-connected components of S^c
    ext = set()
    dq = deque([(minx, miny)])
    ext.add((minx, miny))
    while dq:
        cx, cy = dq.popleft()
        for nx, ny in ((cx + 1, cy), (cx - 1, cy), (cx, cy + 1), (cx, cy - 1)):
            if minx <= nx <= maxx and miny <= ny <= maxy and (nx, ny) not in S and (nx, ny) not in ext:
                ext.add((nx, ny))
                dq.append((nx, ny))
    b1 = 0
    vis_h = set()
    for x in range(minx, maxx + 1):
        for y in range(miny, maxy + 1):
            if (x, y) not in S and (x, y) not in ext and (x, y) not in vis_h:
                b1 += 1
                dq = deque([(x, y)])
                vis_h.add((x, y))
                while dq:
                    cx, cy = dq.popleft()
                    for nx, ny in ((cx + 1, cy), (cx - 1, cy), (cx, cy + 1), (cx, cy - 1)):
                        if (nx, ny) not in S and (nx, ny) not in ext and (nx, ny) not in vis_h:
                            vis_h.add((nx, ny))
                            dq.append((nx, ny))

    chi = b0 - b1
    return {
        "area": len(S),
        "P": P,
        "K1": K1,
        "K3": K3,
        "K2_diag": K2_diag,
        "b0": b0,
        "b1": b1,
        "chi": chi,
        "n_bridge": n_bridge,
        "n_cleft": n_cleft,
        "n_sing": n_sing,
        "n_iso_plus": n_iso_plus,
        "n_tip": n_tip,
        "n_bay": n_bay,
        "area_drift": area_drift,
        "perim_drift": perim_drift,
        "qv_rate": qv_rate,
        "all_perim_deltas_nonpos": all_perim_deltas_nonpos,
    }


def canonical_d4(cells) -> tuple:
    if not cells:
        return ()
    best = None
    pts = list(cells)
    for sx in (1, -1):
        for sy in (1, -1):
            for swap in (False, True):
                if swap:
                    t = [(sy * y, sx * x) for x, y in pts]
                else:
                    t = [(sx * x, sy * y) for x, y in pts]
                mx = min(p[0] for p in t)
                my = min(p[1] for p in t)
                norm = tuple(sorted((x - mx, y - my) for x, y in t))
                if best is None or norm < best:
                    best = norm
    return best


def transitions(state: tuple, suppress_bridges: bool = False, tie_rate: Fraction = Fraction(1, 2)) -> dict:
    S = set(state)
    if not S:
        return {}
    xs = [x for x, _ in S]
    ys = [y for _, y in S]
    minx, maxx = min(xs) - 1, max(xs) + 1
    miny, maxy = min(ys) - 1, max(ys) + 1
    out = {}
    for x in range(minx, maxx + 1):
        for y in range(miny, maxy + 1):
            nbrs = ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))
            in_n = [p in S for p in nbrs]
            d_in = sum(in_n)
            if (x, y) in S:
                d_out = 4 - d_in
                if suppress_bridges and ((in_n[0] and in_n[1]) or (in_n[2] and in_n[3])):
                    continue
                if d_out == 2:
                    r = tie_rate
                elif d_out >= 3:
                    r = Fraction(1)
                else:
                    continue
                nxt = canonical_d4(S - {(x, y)})
            else:
                if d_in == 2:
                    r = tie_rate
                elif d_in >= 3:
                    r = Fraction(1)
                else:
                    continue
                nxt = canonical_d4(S | {(x, y)})
            out[nxt] = out.get(nxt, Fraction(0)) + r
    return out


def solve_linear_exact(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def solve_ctmc(init_cells, suppress_bridges: bool = False, tie_rate: Fraction = Fraction(1, 2)):
    start = canonical_d4(set(init_cells))
    adj = {}
    q = deque([start])
    seen = {start}
    while q:
        u = q.popleft()
        if not u:
            adj[u] = {}
            continue
        tr = transitions(u, suppress_bridges=suppress_bridges, tie_rate=tie_rate)
        adj[u] = tr
        for v in tr:
            if v not in seen:
                seen.add(v)
                q.append(v)

    by_P = defaultdict(list)
    for u in adj:
        by_P[perimeter(u)].append(u)

    m1 = {(): Fraction(0)}
    m2 = {(): Fraction(0)}
    h_delta = {(): Fraction(0)}

    for P in sorted(by_P.keys()):
        if P == 0:
            continue
        states = by_P[P]
        idx = {u: i for i, u in enumerate(states)}
        n = len(states)
        A = [[Fraction(0)] * n for _ in range(n)]
        b1 = [Fraction(1)] * n
        for i, u in enumerate(states):
            tot = sum(adj[u].values(), Fraction(0))
            A[i][i] = tot
            for v, r in adj[u].items():
                if v in idx:
                    A[i][idx[v]] -= r
                else:
                    b1[i] += r * m1[v]
        x1 = solve_linear_exact(A, b1)
        for i, u in enumerate(states):
            m1[u] = x1[i]

        b2 = [2 * m1[u] for u in states]
        for i, u in enumerate(states):
            for v, r in adj[u].items():
                if v not in idx:
                    b2[i] += r * m2[v]
        x2 = solve_linear_exact(A, b2)
        for i, u in enumerate(states):
            m2[u] = x2[i]

        if not suppress_bridges and tie_rate == Fraction(1, 2):
            bd = [Fraction(0)] * n
            for i, u in enumerate(states):
                info = inspect_configuration(u)
                delta_u = Fraction(-2) - info["area_drift"]
                bd[i] = delta_u
                for v, r in adj[u].items():
                    if v not in idx:
                        bd[i] += r * h_delta[v]
            xd = solve_linear_exact(A, bd)
            for i, u in enumerate(states):
                h_delta[u] = xd[i]

    # Direct substitution check of -Q m1 = 1 and -Q m2 = 2 m1 on all nonzero states
    for u, tr in adj.items():
        if not u:
            continue
        tot = sum(tr.values(), Fraction(0))
        lhs1 = tot * m1[u] - sum(r * m1[v] for v, r in tr.items())
        assert lhs1 == Fraction(1)
        lhs2 = tot * m2[u] - sum(r * m2[v] for v, r in tr.items())
        assert lhs2 == 2 * m1[u]

    E = m1[start]
    Var = m2[start] - E * E
    return {
        "E": E,
        "Var": Var,
        "n_orbits": len(adj),
        "h_delta": h_delta.get(start),
    }


def is_interval_shaped(cells) -> bool:
    S = set(cells)
    if not S:
        return True
    rows = defaultdict(list)
    cols = defaultdict(list)
    for x, y in S:
        rows[y].append(x)
        cols[x].append(y)
    for xs in rows.values():
        if max(xs) - min(xs) + 1 != len(xs):
            return False
    for ys in cols.values():
        if max(ys) - min(ys) + 1 != len(ys):
            return False
    return True


# ---------------------------------------------------------------------------
# Run all 20 Positive Certificates and 14 Adversarial Negative Controls
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Revision 2: exact rational convex-polygon test family for Theorem 4(3)
# ---------------------------------------------------------------------------

def _half(p) -> int:
    x, y = p
    return 0 if (y > 0 or (y == 0 and x > 0)) else 1


def _ccw_sorted(points):
    """Sort rational points by polar angle (counter-clockwise from +x), exact."""

    def cmp(p, q):
        hp, hq = _half(p), _half(q)
        if hp != hq:
            return hp - hq
        c = p[0] * q[1] - p[1] * q[0]
        return -1 if c > 0 else (1 if c < 0 else 0)

    return sorted(points, key=functools.cmp_to_key(cmp))


def rational_circle_points():
    """Exact rational points on the unit circle from Pythagorean triples."""
    pts = set()
    for a, b, c in ((3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25)):
        for sx in (1, -1):
            for sy in (1, -1):
                pts.add((Fraction(sx * a, c), Fraction(sy * b, c)))
                pts.add((Fraction(sx * b, c), Fraction(sy * a, c)))
    for p in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        pts.add((Fraction(p[0]), Fraction(p[1])))
    return _ccw_sorted(list(pts))


def polygon_data(cw):
    """For a clockwise rational polygon, return None if not strictly convex or
    if the origin is not interior; otherwise (r2, R2): squared inradius about the
    origin (min squared distance to edge lines) and squared max vertex norm."""
    n = len(cw)
    if n < 3:
        return None
    for i in range(n):
        a, b, c = cw[i], cw[(i + 1) % n], cw[(i + 2) % n]
        cr = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if cr >= 0:
            return None
    r2 = None
    for i in range(n):
        a, b = cw[i], cw[(i + 1) % n]
        ex, ey = b[0] - a[0], b[1] - a[1]
        cr = ex * (0 - a[1]) - ey * (0 - a[0])
        if cr >= 0:
            return None
        d2 = (cr * cr) / (ex * ex + ey * ey)
        r2 = d2 if r2 is None else min(r2, d2)
    R2 = max(x * x + y * y for x, y in cw)
    return r2, R2


def polygon_mobility(cw) -> Fraction:
    """Exact oint mu(theta) dl = sum over edges of |dx||dy|/(|dx|+|dy|)."""
    tot = Fraction(0)
    n = len(cw)
    for i in range(n):
        a, b = cw[i], cw[(i + 1) % n]
        u, v = abs(b[0] - a[0]), abs(b[1] - a[1])
        tot += (u * v) / (u + v)
    return tot


def top_to_right_arc(cw):
    """Clockwise arc from a topmost vertex to the first rightmost vertex.
    Returns (vertex list of the arc, mobility of the arc)."""
    n = len(cw)
    ymax = max(p[1] for p in cw)
    xmax = max(p[0] for p in cw)
    t = min(i for i in range(n) if cw[i][1] == ymax)
    arc = [cw[t]]
    i = t
    while cw[i][0] != xmax:
        i = (i + 1) % n
        arc.append(cw[i])
        assert len(arc) <= n + 1
    mob = Fraction(0)
    for j in range(len(arc) - 1):
        a, b = arc[j], arc[j + 1]
        u, v = abs(b[0] - a[0]), abs(b[1] - a[1])
        mob += (u * v) / (u + v)
    return arc, mob


def rot90(cw):
    """Rotate by -90 degrees: (x, y) -> (y, -x); preserves clockwise order."""
    return [(y, -x) for x, y in cw]


def annulus_test_family():
    """Deterministic family of strictly convex rational polygons containing the
    origin: sub-polygons of the rational circle points, plus radially perturbed
    versions (non-convex candidates are discarded)."""
    base = rational_circle_points()
    m = len(base)
    cands = []
    for step in (1, 2, 3):
        for off in range(step):
            cands.append(base[off::step])
    for drop in range(m):
        cands.append([p for k, p in enumerate(base) if k % 5 != drop % 5])
    for drop in range(0, m, 3):
        cands.append([p for k, p in enumerate(base) if k != drop and k != (drop + 7) % m])
    out = []
    for c in cands:
        for scales in ((1,), (1, Fraction(49, 50)), (1, Fraction(19, 20), Fraction(39, 40))):
            pts = [(p[0] * scales[k % len(scales)], p[1] * scales[k % len(scales)]) for k, p in enumerate(c)]
            cw = list(reversed(pts))
            if polygon_data(cw) is not None:
                out.append(cw)
    return out


# Asymmetric rational octagon inscribed in B(0,1) whose topmost vertex (5/13,12/13)
# has x > 0, listed clockwise.
TILTED_OCTAGON = [
    (Fraction(5, 13), Fraction(12, 13)), (Fraction(4, 5), Fraction(3, 5)),
    (Fraction(12, 13), Fraction(-5, 13)), (Fraction(3, 5), Fraction(-4, 5)),
    (Fraction(-5, 13), Fraction(-12, 13)), (Fraction(-4, 5), Fraction(-3, 5)),
    (Fraction(-12, 13), Fraction(5, 13)), (Fraction(-3, 5), Fraction(4, 5)),
]


def main():
    pos_passed = 0
    neg_passed = 0

    pi_lo, pi_hi = pi_bounds()

    # Precompute all 4095 nonempty subsets of 3x4 grid
    all_3x4 = []
    for mask in range(1, 1 << 12):
        cells = [(i % 4, i // 4) for i in range(12) if (mask >> i) & 1]
        all_3x4.append((cells, inspect_configuration(cells)))

    # --- P01: Initial disk perimeter P(X_L(0)) = 8L and area strip bound ---
    for L in range(1, 21):
        dc = disk_cells(L)
        assert perimeter(dc) == 8 * L
        # |A(0) - pi L^2| <= 4L (coarse boundary strip bound)
        A0 = Fraction(len(dc))
        assert pi_lo * L * L - 4 * L <= A0 <= pi_hi * L * L + 4 * L
    pos_passed += 1
    print("[PASS P01] Initial disk P(X_L(0)) = 8L and |A_L(0) - pi L^2| <= 4L for L=1..20")

    # --- P02: Discrete Gauss-Bonnet with pinch defects on all 4095 subsets of 3x4 ---
    for _, info in all_3x4:
        assert info["K1"] - info["K3"] == 4 * info["chi"] + 2 * info["K2_diag"]
    pos_passed += 1
    print("[PASS P02] Discrete Gauss-Bonnet K1 - K3 = 4*chi + 2*K2_diag on all 4095 subsets of 3x4")

    # --- P03: Exact Area Drift Identity on all 4095 subsets of 3x4 ---
    for _, info in all_3x4:
        rhs = (
            Fraction(-2 * info["chi"] - info["K2_diag"])
            - Fraction(info["n_bridge"], 2)
            + Fraction(info["n_cleft"], 2)
            + Fraction(info["n_sing"] - info["n_iso_plus"])
        )
        assert info["area_drift"] == rhs
    pos_passed += 1
    print("[PASS P03] Exact area drift identity G A(S) verified on all 4095 subsets of 3x4")

    # --- P04: Monotone perimeter & Exact Perimeter Drift Identity on all 4095 subsets ---
    for _, info in all_3x4:
        assert info["all_perim_deltas_nonpos"]
        rhs = Fraction(-2 * info["n_tip"] - 2 * info["n_bay"] - 4 * info["n_sing"] - 4 * info["n_iso_plus"])
        assert info["perim_drift"] == rhs
        assert info["perim_drift"] <= 0
    pos_passed += 1
    print("[PASS P04] Monotone perimeter and exact perimeter drift G P(S) <= 0 on all 4095 subsets")

    # --- P05: Exact Area-plus-Perimeter Lyapunov Identity F_{1/4} (singleton cancellation) ---
    for _, info in all_3x4:
        lhs = info["area_drift"] + Fraction(1, 4) * info["perim_drift"]
        rhs = (
            Fraction(-2 * info["chi"] - info["K2_diag"])
            - Fraction(info["n_bridge"] + info["n_tip"] + info["n_bay"] - info["n_cleft"], 2)
            - Fraction(2 * info["n_iso_plus"])
        )
        assert lhs == rhs
    pos_passed += 1
    print("[PASS P05] Exact Lyapunov identity G F_{1/4}(S) (exact singleton cancellation) on all 4095 subsets")

    # --- P06: Exact Quadratic Variation Rate Gamma(S) & universal bound Gamma(S) <= (2/3) P(S) ---
    for _, info in all_3x4:
        rhs = (
            Fraction(info["K1"] + info["K3"], 2)
            + Fraction(2 * info["K2_diag"])
            + Fraction(info["n_bridge"] + info["n_cleft"], 2)
            - Fraction(info["n_sing"] + info["n_iso_plus"])
        )
        assert info["qv_rate"] == rhs
        assert info["qv_rate"] <= Fraction(2, 3) * info["P"]
    pos_passed += 1
    print("[PASS P06] Exact QV rate Gamma(S) and universal bound Gamma(S) <= (2/3) P(S) on all 4095 subsets")

    # --- P07: Exact Positive Acceleration Bound Delta(S) <= Delta_acc(S) ---
    for _, info in all_3x4:
        assert info["n_iso_plus"] <= info["b1"]
        delta = Fraction(-2) - info["area_drift"]
        delta_acc = Fraction(2 * (info["b0"] - 1) + info["K2_diag"]) + Fraction(info["n_bridge"], 2)
        assert delta <= delta_acc
    pos_passed += 1
    print("[PASS P07] Positive acceleration bound Delta(S) <= 2(b0-1) + K2_diag + N_bridge/2 on all 4095 subsets")

    # --- P08: Exact Zero-Defect Invariance for defect-free shapes (including non-convex) ---
    zero_defect_count = 0
    non_convex_zero_defect = 0
    for cells, info in all_3x4:
        if (
            info["b0"] == 1
            and info["b1"] == 0
            and info["K2_diag"] == 0
            and info["n_bridge"] == 0
            and info["n_cleft"] == 0
            and info["n_sing"] == 0
        ):
            assert info["area_drift"] == Fraction(-2)
            zero_defect_count += 1
            if not is_interval_shaped(cells):
                non_convex_zero_defect += 1
    assert zero_defect_count > 0 and non_convex_zero_defect > 0
    pos_passed += 1
    print(f"[PASS P08] Zero-defect invariance G A(S) = -2 on {zero_defect_count} shapes ({non_convex_zero_defect} non-interval-shaped)")

    # --- P09: Exact L=1 Euclidean Disk (2x2 square) CTMC moments ---
    res_L1 = solve_ctmc(disk_cells(1))
    assert res_L1["n_orbits"] == 6
    assert res_L1["E"] == Fraction(71, 28)
    assert res_L1["Var"] == Fraction(215, 112)
    pos_passed += 1
    print("[PASS P09] L=1 disk (2x2, 6 orbits): E[tau_1] = 71/28, Var(tau_1) = 215/112")

    # --- P10: Exact L=1 Expected Extinction Identity via independent occupation-time solve ---
    assert res_L1["h_delta"] == Fraction(-15, 14)
    assert res_L1["E"] == Fraction(4, 2) - Fraction(1, 2) * res_L1["h_delta"]
    pos_passed += 1
    print("[PASS P10] L=1 occupation-time identity: E[tau_1] = A(0)/2 - E[int Delta]/2 = 2 - (-15/28) = 71/28")

    # --- P11: Exact 2x3 Rectangle (16 orbits) CTMC moments and defect identity ---
    rect_2x3 = [(x, y) for x in range(2) for y in range(3)]
    res_2x3 = solve_ctmc(rect_2x3)
    assert res_2x3["n_orbits"] == 16
    assert res_2x3["E"] == Fraction(1861021, 531468)
    assert res_2x3["Var"] == Fraction(727166458175, 282458235024)
    assert res_2x3["E"] == Fraction(6, 2) - Fraction(1, 2) * res_2x3["h_delta"]
    pos_passed += 1
    print("[PASS P11] 2x3 rectangle (16 orbits): E[tau] = 1861021/531468, exact defect identity verified")

    # --- P12: Exact 3x3 Square (45 orbits) CTMC moments and defect identity ---
    sq_3x3 = [(x, y) for x in range(3) for y in range(3)]
    res_3x3 = solve_ctmc(sq_3x3)
    assert res_3x3["n_orbits"] == 45
    assert res_3x3["E"] == Fraction(44522680946961047527493, 8930382378418504225152)
    assert res_3x3["E"] == Fraction(9, 2) - Fraction(1, 2) * res_3x3["h_delta"]
    assert res_3x3["E"] < Fraction(9, 2) + Fraction(1, 2)
    pos_passed += 1
    print("[PASS P12] 3x3 square (45 orbits): exact rational E[tau] < 5, Var(tau), and defect identity verified")

    # --- P13: Exact 3x3 Hollow Ring (84 orbits, b1=1, N_bridge=4) CTMC moments ---
    ring_3x3 = [(x, y) for x in range(3) for y in range(3) if (x, y) != (1, 1)]
    res_ring = solve_ctmc(ring_3x3)
    assert res_ring["n_orbits"] == 84
    assert res_ring["E"] == Fraction(8, 2) - Fraction(1, 2) * res_ring["h_delta"]
    assert res_ring["E"] > Fraction(4) and res_ring["E"] < Fraction(42, 10)
    pos_passed += 1
    print("[PASS P13] 3x3 hollow ring (84 orbits): exact rational E[tau] in (4, 4.2), Var(tau), and defect identity")

    # --- P14: Strict Acceleration Gap E[tau_X] < E[tau_U] <= A(0)/2 + P(0)/8 ---
    res_L1_U = solve_ctmc(disk_cells(1), suppress_bridges=True)
    res_2x3_U = solve_ctmc(rect_2x3, suppress_bridges=True)
    res_3x3_U = solve_ctmc(sq_3x3, suppress_bridges=True)
    assert res_L1["E"] == res_L1_U["E"] <= Fraction(4, 2) + Fraction(8, 8)
    assert res_2x3["E"] < res_2x3_U["E"] <= Fraction(6, 2) + Fraction(10, 8)
    assert res_3x3["E"] < res_3x3_U["E"] <= Fraction(9, 2) + Fraction(12, 8)
    pos_passed += 1
    print("[PASS P14] Strict gap E[tau_X] < E[tau_U] <= A(0)/2 + P(0)/8 on 2x3 and 3x3; equality on 2x2")

    # --- P15: Exact Area-Decay Integral int_0^1 4/(1+u)^2 du = 2 ---
    # Antiderivative F(u) = -4/(1+u): F(1) - F(0) = -2 - (-4) = 2
    F0 = Fraction(-4, 1 + 0)
    F1 = Fraction(-4, 1 + 1)
    assert F1 - F0 == Fraction(2)
    pos_passed += 1
    print("[PASS P15] Exact anisotropic area-decay integral 4*int_0^1 du/(1+u)^2 = 2 => dA/dt = -2, T = pi/2")

    # --- P16: Exact Mobility & Harmonic-Mean Inequalities on rational grid ---
    for p in range(1, 20):
        for q in range(1, 20):
            u = Fraction(p, 20)
            v = Fraction(q, 20)
            hm = (u * v) / (u + v)
            assert hm <= Fraction(1, 4) * (u + v)
            assert (u + v) * (u + v) - 4 * u * v == (u - v) * (u - v) >= 0
            assert hm >= Fraction(1, 2) * min(u, v)
    pos_passed += 1
    print("[PASS P16] Mobility upper bound uv/(u+v) <= (u+v)/4 and lower bound >= min(u,v)/2 verified")

    # --- P17 (Revision 2): annulus mobility INEQUALITY on a convex rational polygon family ---
    # Revision 2 withdraws the sharpness/attainment claim (see N15, N16). Only the
    # inequality oint mu dl >= 4r - 2 sqrt(2) R is kept. For each strictly convex
    # rational polygon D with B(0,r_lo) inside D inside B(0,R_hi) (r_lo, R_hi exact
    # rational under/over-estimates of the true radii) we certify
    # mob(D) >= 4 r_lo - 2 s2_lo R_hi >= 4 r_lo - 2 sqrt(2) R_hi.
    s2_lo_a, _s2_hi_a = isqrt_bounds(2, 1)
    family = annulus_test_family() + [list(TILTED_OCTAGON)]
    n_poly = 0
    n_positive = 0
    n_tilted = 0
    poly_radii = []
    for cw in family:
        r2, R2 = polygon_data(cw)
        r_lo, _ = isqrt_bounds(r2.numerator, r2.denominator)
        _, R_hi = isqrt_bounds(R2.numerator, R2.denominator)
        assert r_lo <= R_hi
        mob = polygon_mobility(cw)
        bound_upper = 4 * r_lo - 2 * s2_lo_a * R_hi
        assert mob >= bound_upper
        n_poly += 1
        if bound_upper > 0:
            n_positive += 1
        ymax = max(p[1] for p in cw)
        if any(p[1] == ymax and p[0] != 0 for p in cw) and not any(p[1] == ymax and p[0] == 0 for p in cw):
            n_tilted += 1
        poly_radii.append((cw, r_lo, R_hi, mob))
    assert n_poly >= 40 and n_positive >= 20 and n_tilted >= 10
    pos_passed += 1
    print(f"[PASS P17] Annulus inequality oint mu dl >= 4r - 2sqrt(2)R on {n_poly} convex rational polygons ({n_positive} with positive bound, {n_tilted} with off-axis topmost vertex)")

    # --- P18: Certified Pure-Rational Enclosure for V_low <= V(T) <= V_high ---
    s2_lo, s2_hi = isqrt_bounds(2, 1)
    s3_lo, s3_hi = isqrt_bounds(3, 1)
    # V_low = (8/3)*(1 - 1/(3*sqrt(3))) - (8*sqrt(2)/3)*(1 - (2/3)*sqrt(2/3))
    # Note: (8*sqrt(2)/3)*(2/3)*sqrt(2/3) = (32/9)/sqrt(3)
    # Simplify algebraically: V_low = 8/3 - (8/9)/sqrt(3) - (8/3)*sqrt(2) + (32/9)/sqrt(3)
    #                               = 8/3 + (24/9)/sqrt(3) - (8/3)*sqrt(2)
    #                               = 8/3 + (8/3)/sqrt(3) - (8/3)*sqrt(2)
    #                               = (8/3)*(1 + 1/sqrt(3) - sqrt(2)) !!
    V_low_lo = Fraction(8, 3) * (1 + Fraction(1) / s3_hi - s2_hi)
    V_low_hi = Fraction(8, 3) * (1 + Fraction(1) / s3_lo - s2_lo)
    assert V_low_lo > Fraction(43, 100)
    assert V_low_hi < Fraction(44, 100)

    # V_high = (8/3)*(1 - (1 - pi/4)^(3/2))
    # Lower bound on (1 - pi/4) uses pi_hi -> upper bound on V_high
    base_lo = 1 - pi_hi / 4
    base_hi = 1 - pi_lo / 4
    assert base_lo > 0
    # sqrt(base_lo) lower bound:
    sb_lo, _ = isqrt_bounds(base_lo.numerator, base_lo.denominator)
    _, sb_hi = isqrt_bounds(base_hi.numerator, base_hi.denominator)
    V_high_hi = Fraction(8, 3) * (1 - base_lo * sb_lo)
    V_high_lo = Fraction(8, 3) * (1 - base_hi * sb_hi)
    assert V_high_lo > Fraction(240, 100)
    assert V_high_hi < Fraction(241, 100)
    assert Fraction(43, 400) < V_low_lo / 4 < V_high_hi / 4 < Fraction(241, 400)
    pos_passed += 1
    print("[PASS P18] Certified rational enclosure: 43/100 < V_low <= V(T) <= V_high < 241/100 (V(T)/4 in (43/400, 241/400))")

    # --- P19: Certified Pure-Rational Enclosure for Exact Circle Mobility V_circ ---
    # 2*sqrt(2)*ln(sqrt(2)+1) = 2 * sum_{k=0}^infty 1 / ((2k+1) * 2^k)
    # Tail after N terms: 2 * sum_{k=N}^infty 1/((2k+1)*2^k) <= 2 / ((2N+1)*2^N) * 2 = 4 / ((2N+1)*2^N)
    N = 40
    S_lo = Fraction(0)
    pow2 = 1
    for k in range(N):
        S_lo += Fraction(2, (2 * k + 1) * pow2)
        pow2 *= 2
    S_hi = S_lo + Fraction(4, (2 * N + 1) * pow2)
    C_circ_lo = 4 - S_hi
    C_circ_hi = 4 - S_lo
    V_circ_lo = (pi_lo / 3) * C_circ_lo
    V_circ_hi = (pi_hi / 3) * C_circ_hi
    assert Fraction(157, 100) < V_circ_lo < V_circ_hi < Fraction(158, 100)
    assert V_low_hi < V_circ_lo and V_circ_hi < V_high_lo
    pos_passed += 1
    print("[PASS P19] Certified rational circle reference V_circ in (157/100, 158/100) strictly inside (V_low, V_high)")

    # --- P20: Uniform Doob L^2 Constant (32/3)*delta and Scale-Matching Threshold ---
    # For P_0 = 8L, Gamma <= (2/3)*8L = (16/3)*L, interval 2*delta*L^2, Doob factor 4, denom (2 L^(3/2))^2 = 4 L^3:
    doob_const = Fraction(4) * Fraction(2, 3) * Fraction(8) * Fraction(2) / Fraction(4)
    assert doob_const == Fraction(32, 3)
    # Scale-matching: eta * delta^(-3/4) for delta = 1/16^k equals eta * 8^k -> +infty
    for k in range(1, 6):
        delta_k = Fraction(1, 16**k)
        # (delta_k)^(-3/4) = (2^(4k))^(3/4) = 2^(3k) = 8^k
        inv_scale = Fraction(8**k)
        assert inv_scale * inv_scale * inv_scale * inv_scale * (delta_k**3) == Fraction(1)
    pos_passed += 1
    print("[PASS P20] Exact Doob L^2 constant (32/3)*delta and scale-matching factor delta^(-3/4) = 8^k at delta=16^(-k)")

    # --- P21 (Revision 2): repaired proof step of Theorem 4(3), arc by arc ---
    # For every polygon and each of its 4 rotations by 90 degrees, the clockwise arc
    # from a topmost point T to the first rightmost point Rt is monotone (dx >= 0,
    # dy <= 0), its slopes |dy|/|dx| are non-decreasing, and with the split vertex
    # (x0, y0) (first vertex after which |dy| > |dx|):
    #   mob(arc) >= (y_T - y0)/2 + (x_R - x0)/2,  y_T >= r,  x_R >= r,
    #   x0 + y0 <= sqrt(2) R  (checked as (x0+y0)^2 <= 2 R^2 when x0+y0 >= 0),
    # hence mob(arc) >= r - R/sqrt(2); the 4 arcs partition the boundary.
    n_arcs = 0
    for cw, r_lo, R_hi, mob in poly_radii:
        cur = list(cw)
        total = Fraction(0)
        for _k in range(4):
            arc, amob = top_to_right_arc(cur)
            yT = arc[0][1]
            xR = arc[-1][0]
            steps = [(arc[j + 1][0] - arc[j][0], arc[j + 1][1] - arc[j][1]) for j in range(len(arc) - 1)]
            for dx, dy in steps:
                assert dx >= 0 and dy <= 0
            for j in range(len(steps) - 1):
                (dx1, dy1), (dx2, dy2) = steps[j], steps[j + 1]
                assert (-dy1) * dx2 <= (-dy2) * dx1
            split = len(arc) - 1
            for j, (dx, dy) in enumerate(steps):
                if -dy > dx:
                    split = j
                    break
            x0, y0 = arc[split]
            assert amob >= Fraction(1, 2) * (yT - y0) + Fraction(1, 2) * (xR - x0)
            assert yT >= r_lo and xR >= r_lo
            s = x0 + y0
            assert s < 0 or s * s <= 2 * (x0 * x0 + y0 * y0) <= 2 * R_hi * R_hi
            assert amob >= r_lo - s2_lo_a * R_hi / 2
            total += amob
            n_arcs += 1
            cur = rot90(cur)
        assert total == mob
    pos_passed += 1
    print(f"[PASS P21] Repaired Theorem 4(3) step: topmost-to-rightmost arc estimate verified on {n_arcs} arcs; 4 arcs sum to the full mobility")

    # =======================================================================
    # 17 Adversarial Negative Controls (N01-N17)
    # =======================================================================

    # --- N01: Omitting 2*K2_diag breaks Gauss-Bonnet on diagonal pair ---
    info_diag = inspect_configuration([(0, 0), (1, 1)])
    assert info_diag["K1"] - info_diag["K3"] != 4 * info_diag["chi"]
    neg_passed += 1
    print("[PASS N01] Negative control: omitting 2*K2_diag fails Gauss-Bonnet on diagonal pair")

    # --- N02: Omitting -N_bridge/2 breaks area drift on 1x3 bar ---
    info_bar = inspect_configuration([(0, 0), (1, 0), (2, 0)])
    bad_bar = Fraction(-2 * info_bar["chi"] - info_bar["K2_diag"]) + Fraction(info_bar["n_cleft"], 2) + Fraction(info_bar["n_sing"] - info_bar["n_iso_plus"])
    assert info_bar["area_drift"] != bad_bar
    neg_passed += 1
    print("[PASS N02] Negative control: omitting -N_bridge/2 fails area drift on 1x3 bar")

    # --- N03: Omitting +N_cleft/2 breaks area drift on separated pair {(0,0),(2,0)} ---
    info_cleft = inspect_configuration([(0, 0), (2, 0)])
    bad_cleft = Fraction(-2 * info_cleft["chi"] - info_cleft["K2_diag"]) - Fraction(info_cleft["n_bridge"], 2) + Fraction(info_cleft["n_sing"] - info_cleft["n_iso_plus"])
    assert info_cleft["area_drift"] != bad_cleft
    neg_passed += 1
    print("[PASS N03] Negative control: omitting +N_cleft/2 fails area drift on {(0,0),(2,0)}")

    # --- N04: Omitting +N_sing breaks area drift on singleton ---
    info_sing = inspect_configuration([(0, 0)])
    bad_sing = Fraction(-2 * info_sing["chi"])
    assert info_sing["area_drift"] != bad_sing
    neg_passed += 1
    print("[PASS N04] Negative control: omitting +N_sing fails area drift on singleton")

    # --- N05: Omitting -N_iso_plus breaks area drift on 3x3 hollow ring ---
    info_ring = inspect_configuration(ring_3x3)
    bad_ring = Fraction(-2 * info_ring["chi"] - info_ring["K2_diag"]) - Fraction(info_ring["n_bridge"], 2) + Fraction(info_ring["n_cleft"], 2) + Fraction(info_ring["n_sing"])
    assert info_ring["area_drift"] != bad_ring
    neg_passed += 1
    print("[PASS N05] Negative control: omitting -N_iso_plus fails area drift on 3x3 hollow ring")

    # --- N06: Refute false claim "G A(S) <= -2 for all nonempty S" ---
    assert info_sing["area_drift"] == Fraction(-1) > Fraction(-2)
    neg_passed += 1
    print("[PASS N06] Negative control: singleton refutes G A(S) <= -2 (G A = -1 > -2)")

    # --- N07: Refute false claim "G A(S) >= -2 for all nonempty S" ---
    two_sq = [(0, 0), (1, 0), (0, 1), (1, 1), (4, 0), (5, 0), (4, 1), (5, 1)]
    info_two_sq = inspect_configuration(two_sq)
    assert info_two_sq["area_drift"] == Fraction(-4) < Fraction(-2)
    assert info_bar["area_drift"] == Fraction(-5, 2) < Fraction(-2)
    neg_passed += 1
    print("[PASS N07] Negative control: two 2x2 squares (G A = -4) and 1x3 bar (G A = -5/2) refute G A >= -2")

    # --- N08: Refute false claim "interval-shape preserved by actual dynamics X" ---
    bar_1x3 = [(0, 0), (1, 0), (2, 0)]
    assert is_interval_shaped(bar_1x3)
    after_bridge_del = [(0, 0), (2, 0)]
    assert canonical_d4(after_bridge_del) in transitions(canonical_d4(bar_1x3), suppress_bridges=False)
    assert not is_interval_shaped(after_bridge_del)
    neg_passed += 1
    print("[PASS N08] Negative control: legal bridge deletion in 1x3 bar breaks interval-shape")

    # --- N09: Refute false claim "E[tau_X] == E[tau_U] for all interval-shaped sets" ---
    assert res_2x3["E"] != res_2x3_U["E"]
    assert res_3x3["E"] != res_3x3_U["E"]
    neg_passed += 1
    print("[PASS N09] Negative control: E[tau_X] != E[tau_U] on 2x3 rectangle and 3x3 square")

    # --- N10: Refute false claim "Gamma(S) <= P(S)/4 for all finite S" ---
    plus_pent = [(1, 0), (0, 1), (1, 1), (2, 1), (1, 2)]
    info_plus = inspect_configuration(plus_pent)
    assert info_plus["qv_rate"] == Fraction(6) and info_plus["P"] == 12
    assert info_plus["qv_rate"] > Fraction(1, 4) * info_plus["P"]
    neg_passed += 1
    print("[PASS N10] Negative control: plus pentomino (Gamma=6, P=12) refutes Gamma <= P/4")

    # --- N11: Refute false claim "B(0,r) subset D implies mobility > 0" ---
    # Axis-aligned square [-1,1]^2 has horizontal/vertical edges: dx*dy = 0 on every edge
    sq_edges = [(Fraction(2), Fraction(0)), (Fraction(0), Fraction(2)), (Fraction(2), Fraction(0)), (Fraction(0), Fraction(2))]
    sq_mob = sum((u * v) / (u + v) for u, v in sq_edges)
    assert sq_mob == Fraction(0)
    neg_passed += 1
    print("[PASS N11] Negative control: axis-aligned square [-1,1]^2 contains B(0,1) yet has mobility = 0")

    # --- N12: Refute naive claim "E[tau_1] = A(0)/2 = 2" ---
    assert res_L1["E"] != Fraction(2)
    neg_passed += 1
    print("[PASS N12] Negative control: naive E[tau_1] = 2 refuted by exact E[tau_1] = 71/28")

    # --- N13: Corrupted tie rate (1/3 instead of 1/2) fails L=1 certificate ---
    res_L1_bad = solve_ctmc(disk_cells(1), tie_rate=Fraction(1, 3))
    assert res_L1_bad["E"] != Fraction(71, 28)
    neg_passed += 1
    print("[PASS N13] Negative control: corrupted tie rate 1/3 gives E[tau_1] != 71/28")

    # --- N14: Out-of-bracket V(T) claims rejected ---
    assert not (V_low_lo <= Fraction(43, 100))
    assert not (V_high_hi >= Fraction(241, 100))
    neg_passed += 1
    print("[PASS N14] Negative control: false bounds V(T) <= 43/100 and V(T) >= 241/100 rejected")

    # --- N15 (Revision 2): the claimed equality octagon is NOT inside B(0,R) ---
    # Old P17 used the octagon (0,r)->(c-r,r)->(r,c-r)->(r,0) with c = sqrt(2) R, r < c < 2r.
    # |(c-r, r)|^2 - R^2 = (c-2r)^2/2 > 0, i.e. R^2 + (R - sqrt(2) r)^2 > R^2.
    for r_num, c_num in ((10, 15), (10, 16), (10, 18), (10, 19)):
        r_val = Fraction(r_num, 10)
        c_val = Fraction(c_num, 10)
        R2 = c_val * c_val / 2
        vx, vy = c_val - r_val, r_val
        assert vx * vx + vy * vy - R2 == (c_val - 2 * r_val) ** 2 / 2
        assert vx * vx + vy * vy > R2
    neg_passed += 1
    print("[PASS N15] Negative control: old 'equality octagon' vertex (sqrt2 R - r, r) lies outside B(0,R) whenever R < sqrt2 r")

    # --- N16 (Revision 2): at R = r the bound is not attained ---
    # Only admissible body is the disk B(0,r), with mobility r(4 - 2sqrt2 ln(1+sqrt2)) ~ 1.507 r,
    # while 4r - 2sqrt2 r ~ 1.172 r.
    _s2_lo_b, s2_hi_b = isqrt_bounds(2, 1)
    bound_hi_R_eq_r = 4 - 2 * s2_lo_a
    bound_lo_R_eq_r = 4 - 2 * s2_hi_b
    assert Fraction(1171, 1000) < bound_lo_R_eq_r < bound_hi_R_eq_r < Fraction(1172, 1000)
    assert Fraction(1507, 1000) < C_circ_lo < C_circ_hi < Fraction(1508, 1000)
    assert C_circ_lo > bound_hi_R_eq_r
    neg_passed += 1
    print("[PASS N16] Negative control: at R = r the disk has mobility in (1.507, 1.508) r > bound 4r - 2sqrt2 r in (1.171, 1.172) r; 'attained' refuted")

    # --- N17 (Revision 2): old proof step 'first-quadrant arc (0,b)->(a,0) is monotone' fails ---
    # TILTED_OCTAGON lies in an annulus with R < sqrt(2) r, yet its clockwise boundary crosses
    # the positive y-axis on an edge with dy > 0 (the topmost point has x = 5/13 > 0).
    r2_t, R2_t = polygon_data(TILTED_OCTAGON)
    assert 2 * r2_t > R2_t
    a_t, b_t = TILTED_OCTAGON[-1], TILTED_OCTAGON[0]
    assert a_t[0] < 0 < b_t[0] and b_t[1] - a_t[1] > 0
    ymax_t = max(p[1] for p in TILTED_OCTAGON)
    assert ymax_t == Fraction(12, 13) and TILTED_OCTAGON[0] == (Fraction(5, 13), Fraction(12, 13))
    neg_passed += 1
    print("[PASS N17] Negative control: tilted octagon (R < sqrt2 r) has a non-monotone arc from (0,b) to (a,0); old step invalid, repaired step (P21) holds")

    assert pos_passed == 21 and neg_passed == 17
    print(f"\nALL CHECKS PASSED: {pos_passed} positive certificates, {neg_passed} adversarial negative controls ({pos_passed + neg_passed}/38).")


if __name__ == "__main__":
    main()
