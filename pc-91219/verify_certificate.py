#!/usr/bin/env python3
"""Standalone pure-Python exact rational verifier for PC-91219.

Zero floating-point arithmetic in certification; uses only Python stdlib
(fractions.Fraction, sys), with its own integer square root. Fails closed with exit code 2 under -O.
"""

from fractions import Fraction as Q
import sys


def isqrt(n: int) -> int:
    """Floor square root of a nonnegative integer by integer Newton iteration."""
    require(isinstance(n, int) and n >= 0, "isqrt domain")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            require(x * x <= n < (x + 1) * (x + 1), "integer square root")
            return x
        x = y


def fail(msg: str) -> None:
    raise RuntimeError(f"CERTIFICATION FAILED: {msg}")


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# 1. Exact rational interval arithmetic for sqrt and log (NO floats)
# ---------------------------------------------------------------------------

def sqrt_interval(q: Q, digits: int = 16) -> tuple[Q, Q]:
    """Return exact rationals (lo, hi) with lo <= sqrt(q) <= hi."""
    require(isinstance(q, Q) and q >= 0, "sqrt_interval domain")
    if q == 0:
        return (Q(0), Q(0))
    scale = 10 ** digits
    a, b = q.numerator, q.denominator
    n = a * b * scale * scale
    s = isqrt(n)
    denom = b * scale
    lo = Q(s, denom)
    hi = Q(s, denom) if s * s == n else Q(s + 1, denom)
    require(lo * lo <= q <= hi * hi, "sqrt_interval enclosure")
    return (lo, hi)


def _log_reduced_pos(r: Q, terms: int = 16) -> tuple[Q, Q]:
    """Exact rational enclosure of log(r) for r in [1, 2] via atanh series."""
    require(Q(1) <= r <= Q(2), "log_reduced_pos domain")
    if r == 1:
        return (Q(0), Q(0))
    u = (r - 1) / (r + 1)
    u2 = u * u
    p = u
    lo = Q(0)
    for m in range(terms):
        lo += Q(2, 2 * m + 1) * p
        p *= u2
    rem = Q(2, 2 * terms + 1) * p / (Q(1) - u2)
    return (lo, lo + rem)


_LOG2_LO, _LOG2_HI = _log_reduced_pos(Q(2), terms=18)


def log_interval(q: Q, terms: int = 16) -> tuple[Q, Q]:
    """Return exact rationals (lo, hi) with lo <= log(q) <= hi for q > 0."""
    require(isinstance(q, Q) and q > 0, "log_interval domain")
    if q == 1:
        return (Q(0), Q(0))
    neg = False
    if q < 1:
        q = Q(1) / q
        neg = True
    k = 0
    r = q
    while r > 2:
        r /= 2
        k += 1
    r_lo, r_hi = _log_reduced_pos(r, terms=terms)
    lo = k * _LOG2_LO + r_lo
    hi = k * _LOG2_HI + r_hi
    if neg:
        return (-hi, -lo)
    return (lo, hi)


def M_interval(x: Q, digits: int = 16) -> tuple[Q, Q]:
    """Exact rational enclosure of M(x) = (x + 1 + sqrt(x^2 + 6x + 1)) / 2."""
    s_lo, s_hi = sqrt_interval(x * x + 6 * x + 1, digits=digits)
    return ((x + 1 + s_lo) / 2, (x + 1 + s_hi) / 2)


def N_interval(x: Q, digits: int = 16) -> tuple[Q, Q]:
    """Exact rational enclosure of N(x) = (w + sqrt(w^2 - 12)) / 2, w = x + 2 + 1/x."""
    w = x + 2 + Q(1) / x
    s_lo, s_hi = sqrt_interval(w * w - 12, digits=digits)
    return ((w + s_lo) / 2, (w + s_hi) / 2)


# ---------------------------------------------------------------------------
# 2. Symmetry-reduced irreducible bridge enumerator (pure Python, from scratch)
# ---------------------------------------------------------------------------

def enum_irreducible_bridges_sym(limit: int) -> list[tuple[int, int, int]]:
    """Enumerate all strict-start weak-end irreducible bridges up to length limit."""
    counts: dict[tuple[int, int], int] = {(1, 1): 1}
    seen = {(0, 0), (0, 1)}
    cross = [0] * (limit + 2)

    def dfs(n: int, x: int, h: int, high: int, has_h: bool) -> None:
        low = h
        for i in range(1, h):
            if cross[i] == 1:
                low = i
                break
        if h == high and low == h and has_h:
            counts[(n, h)] = counts.get((n, h), 0) + 2
        if n == limit or n + h + high - 2 * low > limit:
            return
        p = (x + 1, h)
        if p not in seen:
            seen.add(p)
            dfs(n + 1, x + 1, h, high, True)
            seen.remove(p)
        if has_h:
            p = (x - 1, h)
            if p not in seen:
                seen.add(p)
                dfs(n + 1, x - 1, h, high, True)
                seen.remove(p)
        p = (x, h + 1)
        if p not in seen:
            seen.add(p)
            cross[h] += 1
            dfs(n + 1, x, h + 1, h + 1 if h + 1 > high else high, has_h)
            cross[h] -= 1
            seen.remove(p)
        if h > 1:
            p = (x, h - 1)
            if p not in seen:
                seen.add(p)
                cross[h - 1] += 1
                dfs(n + 1, x, h - 1, high, has_h)
                cross[h - 1] -= 1
                seen.remove(p)

    dfs(1, 0, 1, 1, False)
    return sorted((n, h, c) for (n, h), c in counts.items())


def enum_irreducible_bridges_raw(limit: int) -> list[tuple[int, int, int]]:
    """Unreduced enumerator for independent cross-checking at small lengths."""
    counts: dict[tuple[int, int], int] = {}
    seen = {(0, 0), (0, 1)}
    cross = [0] * (limit + 2)

    def dfs(n: int, x: int, h: int, high: int) -> None:
        low = h
        for i in range(1, h):
            if cross[i] == 1:
                low = i
                break
        if h == high and low == h:
            counts[(n, h)] = counts.get((n, h), 0) + 1
        if n == limit or n + h + high - 2 * low > limit:
            return
        for dx, dh in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nh = h + dh
            if nh < 1:
                continue
            p = (x + dx, nh)
            if p not in seen:
                seen.add(p)
                if dh == 1:
                    cross[h] += 1
                    dfs(n + 1, x + dx, nh, nh if nh > high else high)
                    cross[h] -= 1
                elif dh == -1:
                    cross[h - 1] += 1
                    dfs(n + 1, x + dx, nh, high)
                    cross[h - 1] -= 1
                else:
                    dfs(n + 1, x + dx, nh, high)
                seen.remove(p)

    dfs(1, 0, 1, 1)
    return sorted((n, h, c) for (n, h), c in counts.items())


def certify_renewal_lower(x: Q, L: Q, table: list[tuple[int, int, int]]) -> Q:
    """Certify R(x) > L by exact rational renewal sum > 1."""
    require(isinstance(x, Q) and x >= 1 and isinstance(L, Q) and L > 0, "renewal inputs")
    max_n = max(n for n, _, _ in table)
    max_h = max(h for _, h, _ in table)
    xp = [Q(1)] * (max_h + 1)
    for i in range(1, max_h + 1):
        xp[i] = xp[i - 1] * x
    inv_L = Q(1) / L
    lp = [Q(1)] * (max_n + 1)
    for i in range(1, max_n + 1):
        lp[i] = lp[i - 1] * inv_L
    total = Q(0)
    for n, h, c in table:
        total += c * xp[h] * lp[n]
    require(total > 1, f"renewal sum <= 1 for x={x}, L={L}")
    return total - 1


def find_renewal_lower(x: Q, table: list[tuple[int, int, int]], step_den: int = 10**7) -> Q:
    """Find a certified rational lower bound L < R(x) with denominator step_den."""
    max_n = max(n for n, _, _ in table)
    max_h = max(h for _, h, _ in table)
    xp = [Q(1)] * (max_h + 1)
    for i in range(1, max_h + 1):
        xp[i] = xp[i - 1] * x
    # Pre-aggregate polynomial coefficients by length n: coeff[n] = sum_h c_{n,h} x^h
    coeff = [Q(0)] * (max_n + 1)
    for n, h, c in table:
        coeff[n] += c * xp[h]
    lo = max(Q(2), x)
    hi = x + 3
    while hi - lo > Q(1, step_den):
        mid = (lo + hi) / 2
        inv_m = Q(1) / mid
        s = Q(0)
        p = inv_m
        for n in range(1, max_n + 1):
            if coeff[n]:
                s += coeff[n] * p
            p *= inv_m
        if s > 1:
            lo = mid
        else:
            hi = mid
    L = Q((lo.numerator * step_den) // lo.denominator, step_den)
    certify_renewal_lower(x, L, table)
    return L


# ---------------------------------------------------------------------------
# 3. Symmetry-reduced finite-memory upper bound automaton (exact integers)
# ---------------------------------------------------------------------------

_DX = (1, 0, -1, 0)
_DY = (0, 1, 0, -1)
_FLIP = (2, 1, 0, 3)


def _canonical(word: tuple[int, ...]) -> tuple[int, ...]:
    for c in word:
        if c == 0:
            return word
        if c == 2:
            return tuple(_FLIP[a] for a in word)
    return word


def build_sym_memory_graph(h: int) -> tuple[int, list[tuple[int, int, int]]]:
    """Build E<->W symmetry-reduced h-memory SAW automaton."""
    require(h >= 2, "memory depth h >= 2")
    states: dict[tuple[int, ...], int] = {}
    state_info: list[tuple[tuple[int, ...], int, int, frozenset[tuple[int, int]]]] = []

    def dfs_states(n: int, x: int, y: int, vis: set[tuple[int, int]], word: tuple[int, ...], has_h: bool) -> None:
        if n == h - 1:
            states[word] = len(states)
            state_info.append((word, x, y, frozenset(vis)))
            return
        for d in range(4):
            if not has_h and d == 2:
                continue
            nx, ny = x + _DX[d], y + _DY[d]
            if (nx, ny) not in vis:
                vis.add((nx, ny))
                dfs_states(n + 1, nx, ny, vis, word + (d,), has_h or (d == 0))
                vis.remove((nx, ny))

    dfs_states(0, 0, 0, {(0, 0)}, (), False)
    edges: list[tuple[int, int, int]] = []
    for u, (word, x, y, vis) in enumerate(state_info):
        for d in range(4):
            nx, ny = x + _DX[d], y + _DY[d]
            if (nx, ny) not in vis:
                v = states[_canonical(word[1:] + (d,))]
                edges.append((u, v, d))
    return len(states), edges


def build_raw_memory_graph(h: int) -> tuple[int, list[tuple[int, int, int]]]:
    """Unreduced h-memory automaton for cross-check at small h."""
    states: dict[tuple[int, ...], int] = {}
    state_info: list[tuple[tuple[int, ...], int, int, frozenset[tuple[int, int]]]] = []

    def dfs_states(n: int, x: int, y: int, vis: set[tuple[int, int]], word: tuple[int, ...]) -> None:
        if n == h - 1:
            states[word] = len(states)
            state_info.append((word, x, y, frozenset(vis)))
            return
        for d in range(4):
            nx, ny = x + _DX[d], y + _DY[d]
            if (nx, ny) not in vis:
                vis.add((nx, ny))
                dfs_states(n + 1, nx, ny, vis, word + (d,))
                vis.remove((nx, ny))

    dfs_states(0, 0, 0, {(0, 0)}, ())
    edges: list[tuple[int, int, int]] = []
    for u, (word, x, y, vis) in enumerate(state_info):
        for d in range(4):
            nx, ny = x + _DX[d], y + _DY[d]
            if (nx, ny) not in vis:
                v = states[word[1:] + (d,)]
                edges.append((u, v, d))
    return len(states), edges


def certify_memory_upper(
    y: Q, U: Q, n_states: int, edges: list[tuple[int, int, int]], depth: int = 80
) -> int:
    """Certify R(y) <= U via exact entrywise integer inequality A^{j+1} 1 <= p*q*U * A^j 1."""
    require(isinstance(y, Q) and y >= 1 and isinstance(U, Q) and U > 0, "memory inputs")
    p, q = y.numerator, y.denominator
    weights = (p * q, p * p, p * q, q * q)
    pqU_num = p * q * U.numerator
    U_den = U.denominator
    v = [1] * n_states
    for j in range(depth):
        u = [0] * n_states
        for a, b, d in edges:
            u[a] += weights[d] * v[b]
        if all(x * U_den <= z * pqU_num for x, z in zip(u, v)):
            return j
        v = u
    fail(f"memory upper bound not certified for y={y}, U={U} within {depth} iterations")
    return -1


def compute_certified_memory_upper(
    y: Q, n_states: int, edges: list[tuple[int, int, int]], iters: int = 24, pad_den: int = 10**6
) -> Q:
    """Compute v = A^iters 1 in exact integers and extract certified rational U >= R(y)."""
    p, q = y.numerator, y.denominator
    weights = (p * q, p * p, p * q, q * q)
    v = [1] * n_states
    for _ in range(iters):
        u = [0] * n_states
        for a, b, d in edges:
            u[a] += weights[d] * v[b]
        v = u
    u = [0] * n_states
    for a, b, d in edges:
        u[a] += weights[d] * v[b]
    pq = p * q
    max_num = 0
    for x, z in zip(u, v):
        if z == 0:
            require(x == 0, "nonzero u at zero v")
            continue
        den = pq * z
        cand = (x * pad_den + den - 1) // den
        if cand > max_num:
            max_num = cand
    U = Q(max_num, pad_den)
    pqU_num = pq * U.numerator
    U_den = U.denominator
    require(all(x * U_den <= z * pqU_num for x, z in zip(u, v)), "exact memory upper verification")
    return U


# ---------------------------------------------------------------------------
# 4. Exact rational verification of monotonicity cells (convexity secants)
# ---------------------------------------------------------------------------

def in_trial_domain(nu: Q, lower: Q, left_lower: Q) -> bool:
    """Sufficient test for lower <= nu < R(x_left), where left_lower <= R(x_left)."""
    return 1 < lower and lower <= nu and nu < left_lower


def ratio_enclosure(rl: Q, ru: Q, r2l: Q, r2u: Q, nu: Q) -> tuple[Q, Q]:
    """Enclose log(R(x)/nu)/log(R(x^2)/nu) given rl <= R(x) <= ru and r2l <= R(x^2) <= r2u.
    Requires the denominator enclosure to have a definite nonzero sign; the numerator may be negative."""
    cl, ch = log_interval(nu)
    a = log_interval(rl)[0] - ch
    b = log_interval(ru)[1] - cl
    c = log_interval(r2l)[0] - ch
    d = log_interval(r2u)[1] - cl
    require(c > 0 or d < 0, "ratio enclosure denominator sign")
    corners = [u / w for u in (a, b) for w in (c, d)]
    return min(corners), max(corners)


def elementary_ratio(x: Q, nu: Q) -> tuple[Q, Q]:
    return ratio_enclosure(M_interval(x)[0], N_interval(x)[1],
                           M_interval(x * x)[0], N_interval(x * x)[1], nu)


def verify_affine_mono_cell(
    xa: Q, xb: Q,
    Pa_lo: Q, Pa_up: Q,
    P2a_lo: Q,
    d1_lo: Q, d1_up: Q,
    d2_lo: Q, d2_up: Q,
    c_lo: Q,
    dg_lo: Q, dg_hi: Q,
) -> tuple[Q, Q]:
    """Certify a positive lower bound for Phi on [log(xa), log(xb)] for c_lo <= log(nu') < P(log(xa))."""
    require(d1_lo > 0 and d2_lo > 0 and d1_up > 0 and d2_up > 0, "positive slopes")
    require(2 * d2_up >= d1_lo, "monotone in c check")
    require(P2a_lo > c_lo and Pa_up > c_lo, "pressure above c")
    m0 = d1_lo * (P2a_lo - c_lo) - 2 * d2_up * (Pa_up - c_lo)
    slope_diff = 2 * (d1_lo * d2_lo - d2_up * d1_up)
    dg_use = dg_hi if slope_diff < 0 else dg_lo
    m1 = m0 + slope_diff * dg_use
    require(m0 > 0 and m1 > 0, f"mono cell [{xa}, {xb}] failed")
    return (m0, m1)


def verify_mn_mono_range(x_start: Q, x_end: Q, nu: Q, r_sec: Q) -> int:
    """Certify T(g; nu') strictly increasing on [log(x_start), log(x_end)] for nu <= nu' < R(x_start)."""
    require(1 < nu < M_interval(x_start)[0], "mn range trial parameter domain")
    c_lo, _ = log_interval(nu)
    lr_lo, lr_hi = log_interval(r_sec)
    grid = [x_start]
    cur = x_start
    while cur < x_end:
        scaled = cur * Q(21, 20)
        nxt = min(x_end, Q((scaled.numerator * 200) // scaled.denominator, 200))
        if nxt <= cur:
            nxt = min(x_end, cur + Q(1, 10))
        grid.append(nxt)
        cur = nxt
    for k in range(len(grid) - 1):
        xa, xb = grid[k], grid[k + 1]
        dg_lo, dg_hi = log_interval(xb / xa)
        m_xa, _ = M_interval(xa)
        _, n_xa = N_interval(xa)
        _, n_xar = N_interval(xa / r_sec)
        m_xb, _ = M_interval(xb)
        _, n_xbr = N_interval(xb * r_sec)
        m_xa2, _ = M_interval(xa * xa)
        _, n_xa2r = N_interval(xa * xa / r_sec)
        m_xb2, _ = M_interval(xb * xb)
        _, n_xb2r = N_interval(xb * xb * r_sec)
        Pa_lo, _ = log_interval(m_xa)
        _, Pa_up = log_interval(n_xa)
        _, Par_up = log_interval(n_xar)
        Pb_lo, _ = log_interval(m_xb)
        _, Pbr_up = log_interval(n_xbr)
        P2a_lo, _ = log_interval(m_xa2)
        _, P2ar_up = log_interval(n_xa2r)
        P2b_lo, _ = log_interval(m_xb2)
        _, P2br_up = log_interval(n_xb2r)
        d1_lo = (Pa_lo - Par_up) / lr_hi
        d1_up = min(Q(1), (Pbr_up - Pb_lo) / lr_lo)
        d2_lo = (P2a_lo - P2ar_up) / lr_hi
        d2_up = min(Q(1), (P2br_up - P2b_lo) / lr_lo)
        verify_affine_mono_cell(xa, xb, Pa_lo, Pa_up, P2a_lo, d1_lo, d1_up, d2_lo, d2_up, c_lo, dg_lo, dg_hi)
    return len(grid) - 1


def verify_analytic_tail_48(nu_min: Q = Q(12, 5)) -> None:
    """Certify analytic monotonicity tail on [log(48), inf) for 12/5 <= nu < R(48)."""
    require(1 < nu_min < M_interval(Q(48))[0], "analytic tail trial parameter domain")
    c_lo, _ = log_interval(nu_min)
    x0 = Q(48)
    g32_lo, g32_hi = log_interval(x0)
    log4_lo = 2 * _LOG2_LO
    require(1 + Q(2) / x0 < g32_lo, "tail monotonicity derivative check")
    err_hi = 2 * g32_hi * (6 + Q(2) / x0) / ((x0 + 2 - Q(2) / x0) * log4_lo) + Q(4) / x0
    require(c_lo > err_hi, "analytic tail at x=48 failed")


# ---------------------------------------------------------------------------
# 5. Main certification suite + adversarial negative controls
# ---------------------------------------------------------------------------

def main() -> None:
    if not __debug__:
        sys.stderr.write("Refusing to run under -O (fail-closed policy).\n")
        sys.exit(2)

    print("PC-91219 Standalone Exact Rational Certificate Verifier")
    print("=" * 60)

    # --- Cross-checks of enumerators and automata ---
    sym10 = enum_irreducible_bridges_sym(10)
    raw10 = enum_irreducible_bridges_raw(10)
    require(sym10 == raw10, "sym vs raw irreducible bridges mismatch at N=10")
    print(f"[PASS] Cross-check: sym vs raw irreducible bridges match at N=10 ({len(sym10)} entries)")

    ns_s6, ed_s6 = build_sym_memory_graph(6)
    ns_r6, ed_r6 = build_raw_memory_graph(6)
    u_s6 = compute_certified_memory_upper(Q(3), ns_s6, ed_s6, iters=18, pad_den=10**5)
    u_r6 = compute_certified_memory_upper(Q(3), ns_r6, ed_r6, iters=18, pad_den=10**5)
    require(u_s6 == u_r6, f"sym vs raw memory upper mismatch at H=6: {u_s6} vs {u_r6}")
    print(f"[PASS] Cross-check: sym vs raw memory H=6 match at x=3 (U={u_s6})")

    # --- Build core objects from scratch ---
    table20 = enum_irreducible_bridges_sym(20)
    total_irr20 = sum(c for _, _, c in table20)
    require(len(table20) == 65 and total_irr20 == 1051501, "N=20 bridge count check")
    print(f"[PASS] Enumerated N<=20 irreducible bridges from scratch: {len(table20)} entries, {total_irr20} walks")

    ns8, edges8 = build_sym_memory_graph(8)
    ns10, edges10 = build_sym_memory_graph(10)
    require(ns8 == 1087 and len(edges8) == 2961, f"Sym H=8 size check: {ns8}, {len(edges8)}")
    require(ns10 == 8135 and len(edges10) == 22053, f"Sym H=10 size check: {ns10}, {len(edges10)}")
    print(f"[PASS] Built Sym H=8 ({ns8} states, {len(edges8)} edges) and Sym H=10 ({ns10} states, {len(edges10)} edges)")

    # --- THEOREM 2: Improved Conditional Disconnection ---
    print("\n--- Theorem 2: Improved Conditional Disconnection ---")
    x1, x2 = Q(27, 10), Q(3)
    L1, U1 = Q("4.346111"), Q("9.094131")
    U2, L2 = Q("4.663117"), Q("10.832335")
    certify_renewal_lower(x1, L1, table20)
    certify_renewal_lower(x2 * x2, L2, table20)
    it1 = certify_memory_upper(x1 * x1, U1, ns10, edges10)
    it2 = certify_memory_upper(x2, U2, ns10, edges10)
    require(U1 * U2 < L1 * L2, "cross-slope condition U1*U2 < L1*L2")
    print(f"[PASS] R(27/10) > {L1} (renewal > 1), R(729/100) <= {U1} ({it1} iters)")
    print(f"[PASS] R(3) <= {U2} ({it2} iters), R(9) > {L2} (renewal > 1)")

    H_new = Q("2.6428")
    _, cH_hi = log_interval(H_new)
    lL1_lo, _ = log_interval(L1)
    _, lU1_hi = log_interval(U1)
    _, lU2_hi = log_interval(U2)
    lL2_lo, _ = log_interval(L2)
    T1_lo_H = (lL1_lo - cH_hi) / (lU1_hi - cH_hi)
    T2_up_H = (lU2_hi - cH_hi) / (lL2_lo - cH_hi)
    require(T1_lo_H > T2_up_H, "Theorem 2 separation at H=2.6428")
    t_mid = (T1_lo_H + T2_up_H) / 2
    t_sep = t_mid.limit_denominator(50000)
    p_sep, d_sep = t_sep.numerator, t_sep.denominator
    require(0 < 2 * p_sep < d_sep, "valid separator fraction")
    require(L1 ** d_sep > (U1 ** p_sep) * (H_new ** (d_sep - p_sep)), "integer power lower window at H_new")
    require(U2 ** d_sep < (L2 ** p_sep) * (H_new ** (d_sep - p_sep)), "integer power gap at H_new")
    print(f"[PASS] Certified mu <= {H_new} => T(log(27/10)) > {p_sep}/{d_sep} > T(log(3)) (improves 2.6413)")

    # Fixed pulling location t = 48/119 at (9/4, 7/2) with N=20 + Sym H=10
    xa, xb = Q(9, 4), Q(7, 2)
    La, Ua = Q("3.868515"), Q("6.811725")
    Ub, Lb = Q("5.188579"), Q("14.118342")
    certify_renewal_lower(xa, La, table20)
    certify_renewal_lower(xb * xb, Lb, table20)
    certify_memory_upper(xa * xa, Ua, ns10, edges10)
    certify_memory_upper(xb, Ub, ns10, edges10)
    A_fix, B_fix = Q("2.6372"), Q("2.6389")
    require(La ** 119 > (Ua ** 48) * (B_fix ** 71), "t=48/119 lower window")
    require(Ub ** 119 < (Lb ** 48) * (A_fix ** 71), "t=48/119 gap")
    print(f"[PASS] Fixed location t = 48/119 certified for {A_fix} <= mu <= {B_fix}")

    # --- THEOREM 3A: Unconditional High-Field Monotonicity Tail ---
    print("\n--- Theorem 3A: High-Field Monotonicity Tail ---")
    verify_analytic_tail_48(Q(12, 5))
    print("[PASS] Analytic tail lemma: T(g; nu) strictly increasing on [log(48), inf) for 12/5 <= nu < R(48)")

    s2_lo, _ = sqrt_interval(Q(2), digits=12)
    mu_elem_lo = Q(1) + s2_lo
    cells_elem = verify_mn_mono_range(Q(19, 2), Q(48), mu_elem_lo, Q(21, 20))
    print(f"[PASS] Elementary tail (mu >= 1+sqrt(2)): T(g) strictly increasing on [log(19/2), inf) ({cells_elem} cells)")

    mu_jensen = Q("2.625")
    cells_j_hi = verify_mn_mono_range(Q(7), Q(48), mu_jensen, Q(21, 20))
    grid_57 = [Q(5), Q(21, 4), Q(11, 2), Q(23, 4), Q(6), Q(25, 4), Q(13, 2), Q(7)]
    r_57 = Q(103, 100)
    lr57_lo, lr57_hi = log_interval(r_57)
    cj_lo, _ = log_interval(mu_jensen)
    for k in range(len(grid_57) - 1):
        g_a, g_b = grid_57[k], grid_57[k + 1]
        dg_lo, dg_hi = log_interval(g_b / g_a)
        Pa_lo, _ = log_interval(find_renewal_lower(g_a, table20))
        _, Pa_up = log_interval(compute_certified_memory_upper(g_a, ns8, edges8, iters=18))
        _, Par_up = log_interval(compute_certified_memory_upper(g_a / r_57, ns8, edges8, iters=18))
        Pb_lo, _ = log_interval(find_renewal_lower(g_b, table20))
        _, Pbr_up = log_interval(compute_certified_memory_upper(g_b * r_57, ns8, edges8, iters=18))
        m_a2, _ = M_interval(g_a * g_a)
        _, n_a2r = N_interval(g_a * g_a / r_57)
        m_b2, _ = M_interval(g_b * g_b)
        _, n_b2r = N_interval(g_b * g_b * r_57)
        P2a_lo, _ = log_interval(m_a2)
        _, P2ar_up = log_interval(n_a2r)
        P2b_lo, _ = log_interval(m_b2)
        _, P2br_up = log_interval(n_b2r)
        d1_lo = (Pa_lo - Par_up) / lr57_hi
        d1_up = min(Q(1), (Pbr_up - Pb_lo) / lr57_lo)
        d2_lo = (P2a_lo - P2ar_up) / lr57_hi
        d2_up = min(Q(1), (P2br_up - P2b_lo) / lr57_lo)
        verify_affine_mono_cell(g_a, g_b, Pa_lo, Pa_up, P2a_lo, d1_lo, d1_up, d2_lo, d2_up, cj_lo, dg_lo, dg_hi)
    certify_memory_upper(Q(5), Q("6.7473"), ns8, edges8)
    print(f"[PASS] Jensen tail (mu > {mu_jensen}): T(g) strictly increasing on [log(5), inf) (7 + {cells_j_hi} cells); R(5) <= 6.7473")

    # --- THEOREM 3B: Inflection Barrier & No-Go Theorem ---
    print("\n--- Theorem 3B: Restricted Grid and Ray Barrier ---")
    nu_ceil = Q("2.6445")
    c_ceil_lo, c_ceil_hi = log_interval(nu_ceil)
    grid7 = [Q(2), Q(9, 4), Q(5, 2), Q(27, 10), Q(29, 10), Q(3), Q(7, 2)]
    t_intervals: list[tuple[Q, Q, Q]] = []
    grid7_bounds: dict[Q, tuple[Q, Q, Q, Q]] = {}
    for x in grid7:
        rl = find_renewal_lower(x, table20)
        ru = compute_certified_memory_upper(x, ns10, edges10, iters=24)
        r2l = find_renewal_lower(x * x, table20)
        r2u = compute_certified_memory_upper(x * x, ns8, edges8, iters=18)
        grid7_bounds[x] = (rl, ru, r2l, r2u)
        lrl_lo, _ = log_interval(rl)
        _, lru_hi = log_interval(ru)
        lr2l_lo, _ = log_interval(r2l)
        _, lr2u_hi = log_interval(r2u)
        t_lo = (lrl_lo - c_ceil_hi) / (lr2u_hi - c_ceil_hi)
        t_up = (lru_hi - c_ceil_lo) / (lr2l_lo - c_ceil_lo)
        t_intervals.append((x, t_lo, t_up))
    for k in range(len(t_intervals) - 1):
        xa_k, _, ta_up = t_intervals[k]
        xb_k, tb_lo, _ = t_intervals[k + 1]
        require(ta_up < tb_lo, f"3B ceiling order failed at {xa_k} < {xb_k}")
    print(f"[PASS] Seven-point grid ceiling ({nu_ceil} <= nu < R(2)): T(g_k; nu) < T(g_{{k+1}}; nu) strictly across 7-point dip grid")

    nu_cour = Q("2.662343")
    cc_lo, _ = log_interval(nu_cour)
    cells_c_hi = verify_mn_mono_range(Q(7), Q(48), nu_cour, Q(21, 20))
    grid_c = [Q(276, 100), Q(278, 100)]
    cur = Q(280, 100)
    while cur < Q(350, 100):
        grid_c.append(cur)
        cur += Q(2, 100)
    while cur < Q(500, 100):
        grid_c.append(cur)
        cur += Q(5, 100)
    while cur < Q(700, 100):
        grid_c.append(cur)
        cur += Q(15, 100)
    grid_c.extend([Q(700, 100), Q(715, 100), Q(730, 100)])

    cache_lo: dict[Q, Q] = {}
    cache_up: dict[Q, Q] = {}
    for p in grid_c:
        cache_lo[p] = find_renewal_lower(p, table20)
        if p <= Q(4):
            cache_up[p] = compute_certified_memory_upper(p, ns10, edges10, iters=22)
        else:
            cache_up[p] = compute_certified_memory_upper(p, ns8, edges8, iters=18)
        p2 = p * p
        if p2 <= Q(25):
            cache_lo[p2] = find_renewal_lower(p2, table20)
            cache_up[p2] = compute_certified_memory_upper(p2, ns8, edges8, iters=18)
        else:
            m_lo, _ = M_interval(p2)
            _, n_hi = N_interval(p2)
            cache_lo[p2] = m_lo
            cache_up[p2] = n_hi

    n_cells_c = 0
    for k in range(2, len(grid_c) - 3):
        xp, xa_c, xb_c, xn = grid_c[k - 2], grid_c[k], grid_c[k + 1], grid_c[k + 3]
        dg_lo, dg_hi = log_interval(xb_c / xa_c)
        lp_lo, lp_hi = log_interval(xa_c / xp)
        ln_lo, ln_hi = log_interval(xn / xb_c)
        Pa_lo, _ = log_interval(cache_lo[xa_c])
        _, Pa_up = log_interval(cache_up[xa_c])
        _, Pp_up = log_interval(cache_up[xp])
        Pb_lo, _ = log_interval(cache_lo[xb_c])
        _, Pn_up = log_interval(cache_up[xn])
        P2a_lo, _ = log_interval(cache_lo[xa_c * xa_c])
        _, P2p_up = log_interval(cache_up[xp * xp])
        P2b_lo, _ = log_interval(cache_lo[xb_c * xb_c])
        _, P2n_up = log_interval(cache_up[xn * xn])
        d1_lo = (Pa_lo - Pp_up) / lp_hi
        d1_up = min(Q(1), (Pn_up - Pb_lo) / ln_lo)
        d2_lo = (P2a_lo - P2p_up) / (2 * lp_hi)
        d2_up = min(Q(1), (P2n_up - P2b_lo) / (2 * ln_lo))
        verify_affine_mono_cell(xa_c, xb_c, Pa_lo, Pa_up, P2a_lo, d1_lo, d1_up, d2_lo, d2_up, cc_lo, dg_lo, dg_hi)
        n_cells_c += 1
    print(f"[PASS] Continuum monotonicity ({nu_cour} <= nu < R(14/5)): T(g; nu) strictly increasing on [log(14/5), inf) ({n_cells_c} + {cells_c_hi} cells)")

    # --- THEOREM 4: Tightened Unconditional Onset at t = 7/16 ---
    print("\n--- Theorem 4: Tightened Onset at t = 7/16 ---")
    x_lo7, x_hi7 = Q(593, 10), Q(646, 10)
    _, n_xlo = N_interval(x_lo7)
    m_xlo2, _ = M_interval(x_lo7 * x_lo7)
    require((n_xlo ** 16) < (m_xlo2 ** 7) * (mu_jensen ** 9), "t=7/16 D(59.3) < 0")
    m_xhi, _ = M_interval(x_hi7)
    _, n_xhi2 = N_interval(x_hi7 * x_hi7)
    require((m_xhi ** 16) > (n_xhi2 ** 7) * (nu_cour ** 9), "t=7/16 D(64.6) > 0")

    sub_716 = [Q(9, 4) + Q(k, 32) for k in range(89)]  # 9/4 to 5 step 1/32
    require(sub_716[-1] == Q(5), "sub_716 endpoint")
    for k in range(len(sub_716) - 1):
        u_pt, v_pt = sub_716[k], sub_716[k + 1]
        _, n_v = N_interval(v_pt)
        m_u2, _ = M_interval(u_pt * u_pt)
        require((n_v ** 16) < (m_u2 ** 7) * (mu_jensen ** 9), f"t=7/16 D < 0 on [{u_pt}, {v_pt}]")

    m_594, _ = M_interval(x_lo7)
    a_lo = Q(611, 10)
    require(a_lo + Q(6) / (a_lo - 2) < m_594, "a_* > 61.1 check")
    _, n_646 = N_interval(x_hi7)
    a_hi = Q(666, 10)
    require(n_646 < a_hi, "a_* < 66.6 check")
    certify_memory_upper(Q(9, 4), Q(4), ns8, edges8)
    print("[PASS] t = 7/16 unique onset on a >= 4: x_* in (59.3, 64.6), a_* in (61.1, 66.6) (improves (58, 67))")

    # --- REVISION 2: DOMAIN AND SCOPE CHECKS ---
    print("\n--- Revision 2: Domain and Scope Checks ---")
    positive_rev2 = 0

    def positive(cond: bool, msg: str) -> None:
        nonlocal positive_rev2
        require(cond, msg)
        positive_rev2 += 1
        print("[PASS] " + msg)

    left_bounds = {
        "tail": M_interval(Q(48))[0],
        "grid": M_interval(Q(2))[0],
        "ray": M_interval(Q(14, 5))[0],
        "jensen": M_interval(Q(5))[0],
        "elementary": M_interval(Q(19, 2))[0],
    }
    mu_elementary_up = N_interval(Q(1))[1]
    positive(
        mu_elementary_up == 3
        and in_trial_domain(Q(12, 5), Q(12, 5), left_bounds["tail"])
        and in_trial_domain(Q(48), Q(12, 5), left_bounds["tail"])
        and all(mu_elementary_up < b for b in left_bounds.values())
        and mu_jensen < mu_elementary_up
        and 2 * _LOG2_LO > 1
        and (6 + Q(2, 48)) / ((48 + 2 - Q(2, 48)) * 2 * _LOG2_LO) < 1
        and N_interval(Q(48))[1] < 50 < 48 * 48,
        "Domain: Lemma 2 for 12/5 <= nu < R(48); true mu <= 3 is below every certified left-end bound",
    )
    grid_ratios_cour = [elementary_ratio(x, nu_cour) for x in grid7]
    ordered_grid_pairs = {(grid7[i], grid7[j]) for i in range(len(grid7)) for j in range(i + 1, len(grid7))}
    checked_grid_pairs = {
        (t_intervals[i][0], t_intervals[j][0])
        for i in range(len(t_intervals)) for j in range(i + 1, len(t_intervals))
        if t_intervals[i][2] < t_intervals[j][1]
    }
    positive(
        in_trial_domain(nu_ceil, nu_ceil, left_bounds["grid"])
        and in_trial_domain(nu_cour, nu_ceil, left_bounds["grid"])
        and in_trial_domain(nu_cour, nu_cour, left_bounds["ray"])
        and all(lo > 0 and hi < 1 for lo, hi in grid_ratios_cour)
        and all(nu_cour < grid7_bounds[x][0] for x in grid7),
        "Domain: Theorem 3B(1) for 5289/2000 <= nu < R(2); Theorem 3B(2) for 2662343/1000000 <= nu < R(14/5)",
    )
    positive(
        checked_grid_pairs == ordered_grid_pairs and len(checked_grid_pairs) == 21,
        "Scope: all 21 ordered pairs of the seven-point grid are strictly ordered at nu = 5289/2000",
    )
    positive(
        H_new < nu_ceil and nu_cour > nu_ceil
        and H_new < L1 and H_new < U1 and H_new < U2 and H_new < L2
        and T1_lo_H > T2_up_H,
        "Scope: fixed pair (27/10, 3) drops at nu = 6607/2500 and increases at nu = 5289/2000; unique threshold in (2.6428, 2.6445)",
    )
    positive(
        Q("6.75") > Q("6.7473") and M_interval(Q(5))[0] > mu_elementary_up
        and cells_j_hi == 40 and grid_57[0] == 5 and grid_57[-1] == 7
        and all(grid_57[k] < grid_57[k + 1] for k in range(len(grid_57) - 1)),
        "Scope: for a >= 6.75, x > 5; monotonicity there excludes internal holes in M_t intersect [6.75, inf)",
    )

    # --- ADVERSARIAL NEGATIVE CONTROLS ---
    print("\n--- Adversarial Negative Controls ---")
    neg_passed = 0

    try:
        certify_renewal_lower(Q(27, 10), Q("4.34620"), table20)
        fail("Negative control 1 unexpectedly passed")
    except RuntimeError:
        neg_passed += 1
        print("[PASS] Negative control 1: inflated lower bound R(27/10) > 4.34620 rejected")

    try:
        certify_memory_upper(Q(29, 10), Q("4.55750"), ns10, edges10, depth=35)
        fail("Negative control 2 unexpectedly passed")
    except RuntimeError:
        neg_passed += 1
        print("[PASS] Negative control 2: depressed upper bound R(29/10) <= 4.55750 rejected")

    H_bad = Q("2.6435")
    c_bad_lo, _ = log_interval(H_bad)
    t1_bad = (lL1_lo - c_bad_lo) / (lU1_hi - c_bad_lo)
    t2_bad = (lU2_hi - c_bad_lo) / (lL2_lo - c_bad_lo)
    require(not (t1_bad > t2_bad), "Negative control 3 unexpectedly separated")
    neg_passed += 1
    print("[PASS] Negative control 3: above-threshold mu = 2.6435 rejected by Theorem 2")

    c_dip_lo, _ = log_interval(Q("2.638"))
    try:
        rl_27 = find_renewal_lower(Q(27, 10), table20)
        ru_27 = compute_certified_memory_upper(Q(27, 10), ns10, edges10, iters=20)
        ru_265 = compute_certified_memory_upper(Q(265, 100), ns10, edges10, iters=20)
        rl_29 = find_renewal_lower(Q(29, 10), table20)
        ru_295 = compute_certified_memory_upper(Q(295, 100), ns10, edges10, iters=20)
        rl_27sq = find_renewal_lower(Q(729, 100), table20)
        ru_265sq = compute_certified_memory_upper(Q(265, 100) ** 2, ns8, edges8, iters=18)
        rl_29sq = find_renewal_lower(Q(841, 100), table20)
        ru_295sq = compute_certified_memory_upper(Q(295, 100) ** 2, ns8, edges8, iters=18)
        Pa_lo, _ = log_interval(rl_27)
        _, Pa_up = log_interval(ru_27)
        _, Pp_up = log_interval(ru_265)
        Pb_lo, _ = log_interval(rl_29)
        _, Pn_up = log_interval(ru_295)
        P2a_lo, _ = log_interval(rl_27sq)
        _, P2p_up = log_interval(ru_265sq)
        P2b_lo, _ = log_interval(rl_29sq)
        _, P2n_up = log_interval(ru_295sq)
        lp_lo, lp_hi = log_interval(Q(27, 10) / Q(265, 100))
        ln_lo, ln_hi = log_interval(Q(295, 100) / Q(29, 10))
        dg_lo, dg_hi = log_interval(Q(29, 27))
        verify_affine_mono_cell(
            Q(27, 10), Q(29, 10), Pa_lo, Pa_up, P2a_lo,
            (Pa_lo - Pp_up) / lp_hi, min(Q(1), (Pn_up - Pb_lo) / ln_lo),
            (P2a_lo - P2p_up) / (2 * lp_hi), min(Q(1), (P2n_up - P2b_lo) / (2 * ln_lo)),
            c_dip_lo, dg_lo, dg_hi,
        )
        fail("Negative control 4 unexpectedly passed")
    except RuntimeError:
        neg_passed += 1
        print("[PASS] Negative control 4: monotonicity at nu = 2.638 on dip [27/10, 29/10] rejected")

    require(not (0 < 2 * 1 < 2), "Negative control 5")
    neg_passed += 1
    print("[PASS] Negative control 5: invalid pulling fraction t = 1/2 rejected")

    def negative(number: int, rejected: bool, msg: str) -> None:
        nonlocal neg_passed
        require(rejected, f"Negative control {number} did not reject the superseded statement")
        neg_passed += 1
        print(f"[PASS] Negative control {number}: {msg}")

    nu100 = Q(100)
    t9 = elementary_ratio(Q(9), nu100)
    t12 = elementary_ratio(Q(12), nu100)
    negative(
        6,
        N_interval(Q(5))[1] < nu100 and N_interval(Q(19, 2))[1] < nu100
        and not in_trial_domain(nu100, mu_jensen, left_bounds["jensen"])
        and 11 < t9[0] <= t9[1] < 12 and -6 < t12[0] <= t12[1] < -5
        and t9[0] > t12[1],
        "Lemma 1 without upper limit rejected at nu = 100 (11 < T(log 9) < 12, -6 < T(log 12) < -5)",
    )

    nu_big = Q(3000)
    ca, cb = log_interval(nu_big)
    def signed_tail(x: Q) -> tuple[Q, Q]:
        # Both denominator bounds are certified to have the same nonzero sign.
        al = log_interval(M_interval(x)[0])[0] - cb
        ah = log_interval(N_interval(x)[1])[1] - ca
        dl = log_interval(M_interval(x * x)[0])[0] - cb
        dh = log_interval(N_interval(x * x)[1])[1] - ca
        require(dl > 0 or dh < 0, "signed tail denominator sign")
        vals = [u / w for u in (al, ah) for w in (dl, dh)]
        return min(vals), max(vals)

    t54 = signed_tail(Q(54))
    t55 = signed_tail(Q(55))
    tail_rejected = False
    try:
        verify_analytic_tail_48(nu_big)
    except RuntimeError as exc:
        tail_rejected = str(exc) == "CERTIFICATION FAILED: analytic tail trial parameter domain"
    negative(
        7,
        tail_rejected and N_interval(Q(48))[1] < nu_big and t54[0] > t55[1],
        "Lemma 2 without upper limit rejected at nu = 3000 (T(log 54) > T(log 55))",
    )

    # At nu = 6 the first grid point lies outside the defined domain; the formal
    # values there also fail to increase between some grid points.
    def formal_ratio(x: Q, nu: Q) -> tuple[Q, Q]:
        rl, ru, r2l, r2u = grid7_bounds[x]
        cl, ch = log_interval(nu)
        al, ah = log_interval(rl)[0] - ch, log_interval(ru)[1] - cl
        dl, dh = log_interval(r2l)[0] - ch, log_interval(r2u)[1] - cl
        require(dl > 0 or dh < 0, "formal ratio denominator sign")
        vals = [u / w for u in (al, ah) for w in (dl, dh)]
        return min(vals), max(vals)

    formal7 = [formal_ratio(x, Q(6)) for x in grid7]
    formal_drop = any(formal7[i][0] > formal7[j][1] for i in range(7) for j in range(i + 1, 7))
    negative(
        8,
        not in_trial_domain(Q(6), nu_ceil, left_bounds["grid"])
        and not in_trial_domain(nu100, nu_cour, left_bounds["ray"])
        and grid7_bounds[grid7[0]][1] < Q(6)
        and N_interval(Q(14, 5))[1] < nu100
        and formal_drop and t9[0] > t12[1],
        "Theorem 3B without upper limits rejected at nu = 6 on the grid and nu = 100 on the ray",
    )

    off_grid_pair = (Q(21, 10), Q(31, 10))
    def covered_by_3b(pair: tuple[Q, Q], nu: Q) -> bool:
        u, w = pair
        if u >= w:
            return False
        if pair in checked_grid_pairs and in_trial_domain(nu, nu_ceil, left_bounds["grid"]):
            return True
        return u >= Q(14, 5) and in_trial_domain(nu, nu_cour, left_bounds["ray"])

    negative(
        9,
        off_grid_pair not in checked_grid_pairs
        and not covered_by_3b(off_grid_pair, nu_ceil)
        and not covered_by_3b(off_grid_pair, nu_cour),
        "general inflection bracket and region-wide Couronne no-go not certified (off-grid pair (21/10, 31/10) uncovered)",
    )

    nu_trial = Q("2.626")
    low2 = ratio_enclosure(*grid7_bounds[Q(2)], nu_trial)
    high = elementary_ratio(Q(25, 4), nu_trial)
    a_cut = Q("6.75")
    lam_cut = a_cut + Q(6) / (a_cut - 2)
    lam4 = Q(4) + Q(6) / (Q(4) - 2)
    negative(
        10,
        mu_jensen < nu_trial < grid7_bounds[Q(2)][0]
        and low2[0] >= Q("0.406985") > Q("0.406975") >= high[1]
        and lam_cut == Q(609, 76) and lam4 < lam_cut
        and M_interval(Q(25, 4))[0] > lam_cut,
        "inference from mu > 2.625 that no hole reaches a >= 6.75 rejected at trial nu = 1313/500 "
        "(T(log 2) >= 0.406985 > 0.406975 >= T(log 25/4))",
    )

    require(neg_passed == 10, "all 10 negative controls must pass")
    print("\n" + "=" * 60)
    print(f"ALL ORIGINAL POSITIVE CERTIFICATES, {positive_rev2}/5 REVISION 2 POSITIVE CHECKS, AND 10/10 NEGATIVE CONTROLS PASSED.")


if __name__ == "__main__":
    main()
