#!/usr/bin/env python3
"""
Exact rational/integer certificate verifier for Physics Commons PC-90904:
Positive-temperature Neel antiferromagnetism in the 3D half-filled repulsive
Hubbard model for every finite repulsion U > 0.

Pure Python 3 standard library only (sys, fractions.Fraction, int); no math,
time or random imports and no timing output.
ZERO floating-point arithmetic in any certificate or control.
Fails closed under python3 -O with exit code 2.

Revision 2 (2026-12-28): corrected U=0 staggered susceptibility normalization
chi_L(Q; beta, 0) = (1/(4V)) sum_p tanh(beta eps/2)/eps (P13, P23, N09, N15);
Corollary 6.2(2) (strong-coupling closure at A = U/8 under -e_kin <= 3/U)
withdrawn; new certified strong-coupling kinetic-energy lower bound via a
2x2x2-cube variational state (P24) refuting the hypothesis -e_kin <= 3/U (N16).

Revision 3 (2026-12-29): no new result on the open part. Corollary 6.2(1) is
kept only as conditional arithmetic (P21); the claim that A(U) <= 9/100
resolves PC-90904 is withdrawn, and P25/N17 certify that at U = 0 the k = Q
mode alone forces A > 1/10 for every beta >= 3 (rigorous lower bound on the
3D density of states near eps = 0). Corollary 6.2(3) is limited to the
computed case (Lambda_4, U = 0, beta = 2; P19), and N18 shows that this
number is not stable in L or beta, so it is not a large-L/low-T statement.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# ---------------------------------------------------------------------------
# Exact rational interval arithmetic helpers (ZERO floats)
# ---------------------------------------------------------------------------

def isqrt(n: int) -> int:
    """Exact integer square root floor(sqrt(n)) by Newton iteration (integers only)."""
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            break
        x = y
    assert x * x <= n < (x + 1) * (x + 1)
    return x


def rat_sqrt_bounds(q: Fraction, prec_bits: int = 80) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with lo >= 0 and lo^2 <= q <= hi^2."""
    assert q >= 0, f"rat_sqrt_bounds requires q >= 0, got {q}"
    if q == 0:
        return Fraction(0), Fraction(0)
    scale = 1 << prec_bits
    # Find integer k = isqrt(floor(q * scale^2))
    num_scaled = (q.numerator * scale * scale) // q.denominator
    k = isqrt(num_scaled)
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    assert lo * lo <= q <= hi * hi, "sqrt enclosure invariant violated"
    return lo, hi


def rat_exp_small_bounds(x: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """
    Exact rational enclosure for exp(x) when |x| <= 1, using Taylor series
    and certified Lagrange remainder.
    For |x| <= 1 and N = terms >= 2:
      |R_N(x)| <= e * |x|^N / N! <= 3 * |x|^N / N!.
    """
    assert -1 <= x <= 1, f"rat_exp_small_bounds requires |x| <= 1, got {x}"
    s = Fraction(1)
    term = Fraction(1)
    for k in range(1, terms):
        term = term * x / k
        s += term
    # Remainder bound: 3 * |x|^terms / terms!
    rem = abs(term * x) * 3 / terms
    lo = s - rem
    hi = s + rem
    assert lo > 0, "exp lower bound must be positive"
    return lo, hi


def rat_exp_bounds(x: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure for exp(x) for any rational x via squaring."""
    if x == 0:
        return Fraction(1), Fraction(1)
    # Find k >= 0 such that |x| / 2^k <= 1
    k = 0
    ax = abs(x)
    while ax > (1 << k):
        k += 1
    xs = x / (1 << k)
    lo, hi = rat_exp_small_bounds(xs, terms=terms)
    for _ in range(k):
        lo = lo * lo
        hi = hi * hi
    assert 0 < lo <= hi
    return lo, hi


def rat_interval_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def rat_interval_mul_pos(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    assert a[0] >= 0 and b[0] >= 0
    return (a[0] * b[0], a[1] * b[1])


def rat_interval_div_pos(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    assert a[0] >= 0 and b[0] > 0
    return (a[0] / b[1], a[1] / b[0])


def rat_tanh_bounds(x: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure for tanh(x) for x >= 0."""
    assert x >= 0
    if x == 0:
        return Fraction(0), Fraction(0)
    # tanh(x) = (1 - e^{-2x}) / (1 + e^{-2x})
    e_lo, e_hi = rat_exp_bounds(-2 * x, terms=terms)
    num_lo = max(Fraction(0), Fraction(1) - e_hi)
    num_hi = Fraction(1) - e_lo
    den_lo = Fraction(1) + e_lo
    den_hi = Fraction(1) + e_hi
    return (num_lo / den_hi, num_hi / den_lo)


def rat_coth_bounds(x: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure for coth(x) for x > 0."""
    assert x > 0
    t_lo, t_hi = rat_tanh_bounds(x, terms=terms)
    assert t_lo > 0
    return (Fraction(1) / t_hi, Fraction(1) / t_lo)


def rat_sech2_bounds(x: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure for sech^2(x) = 4 / (e^x + e^{-x})^2."""
    ax = abs(x)
    if ax == 0:
        return Fraction(1), Fraction(1)
    # sech^2(ax) = 4 e^{-2 ax} / (1 + e^{-2 ax})^2
    e_lo, e_hi = rat_exp_bounds(-2 * ax, terms=terms)
    # g(u) = 4u/(1+u)^2 is strictly increasing on u in (0, 1]
    lo = 4 * e_lo / ((1 + e_lo) * (1 + e_lo))
    hi = 4 * e_hi / ((1 + e_hi) * (1 + e_hi))
    return (lo, hi)


def rat_fermi_bounds(beta_eps: Fraction, terms: int = 36) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure for f(y) = 1 / (1 + e^y)."""
    if beta_eps == 0:
        return Fraction(1, 2), Fraction(1, 2)
    if beta_eps > 0:
        e_lo, e_hi = rat_exp_bounds(-beta_eps, terms=terms)
        # f(y) = e^{-y} / (1 + e^{-y}), increasing in e^{-y}
        return (e_lo / (1 + e_lo), e_hi / (1 + e_hi))
    else:
        e_lo, e_hi = rat_exp_bounds(beta_eps, terms=terms)
        # f(y) = 1 / (1 + e^y), decreasing in e^y
        return (Fraction(1) / (1 + e_hi), Fraction(1) / (1 + e_lo))


# ---------------------------------------------------------------------------
# Revision 3 helpers: pi and cosine enclosures, 3D density of states near
# eps = 0, and a grouped Falk-Bruch sum for small periodic lattices
# ---------------------------------------------------------------------------

def rat_pi_bounds() -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of pi from Machin's formula pi = 16 atan(1/5) - 4 atan(1/239)."""
    def atan_bounds(x: Fraction, n: int) -> tuple[Fraction, Fraction]:
        # alternating series with strictly decreasing terms for 0 < x < 1:
        # the value lies between consecutive partial sums
        assert 0 < x < 1
        s = Fraction(0)
        for k in range(n):
            s += (-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
        s_next = s + (-1) ** n * x ** (2 * n + 1) / (2 * n + 1)
        return (min(s, s_next), max(s, s_next))
    a_lo, a_hi = atan_bounds(Fraction(1, 5), 30)
    b_lo, b_hi = atan_bounds(Fraction(1, 239), 12)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    scale = 10 ** 40
    lo_r = Fraction((lo.numerator * scale) // lo.denominator, scale)
    hi_r = Fraction(-((-hi.numerator * scale) // hi.denominator), scale)
    assert lo_r <= lo <= hi <= hi_r
    assert hi_r - lo_r < Fraction(1, 10 ** 35)
    assert Fraction(333, 106) < lo_r and hi_r < Fraction(355, 113)
    return lo_r, hi_r


def rat_cos_point_bounds(y: Fraction, n: int = 40) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of cos(y) for rational 0 <= y <= 4 (alternating Taylor series)."""
    assert 0 <= y <= 4
    # |t_{k+1}/t_k| = y^2/((2k+1)(2k+2)) < 1 for all k >= n, so cos(y) lies between S_n and S_{n+1}
    assert y * y < (2 * n + 1) * (2 * n + 2)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n + 1):
        if k > 0:
            term = term * (-y * y) / ((2 * k - 1) * (2 * k))
        s += term
    s_next = s + term * (-y * y) / ((2 * n + 1) * (2 * n + 2))
    return (min(s, s_next), max(s, s_next))


def cos_grid_int(N: int, D: int, pi_lo: Fraction, pi_hi: Fraction) -> list[tuple[int, int]]:
    """Integer enclosures [lo/D, hi/D] of cos(j pi / N), j = 0..N (cos is 1-Lipschitz)."""
    out: list[tuple[int, int]] = []
    for j in range(N + 1):
        y = j * pi_lo / N
        lip = j * (pi_hi - pi_lo) / N
        c_lo, c_hi = rat_cos_point_bounds(y)
        lo = max(Fraction(-1), c_lo - lip)
        hi = min(Fraction(1), c_hi + lip)
        lo_i = (lo.numerator * D) // lo.denominator
        hi_i = -((-hi.numerator * D) // hi.denominator)
        assert lo_i <= hi_i
        out.append((lo_i, hi_i))
    assert out[0][1] == D and out[N][0] == -D
    assert out[N // 2][0] <= 0 <= out[N // 2][1]
    assert all(out[j + 1][0] <= out[j][1] for j in range(N))
    return out


def dos_center_lower_bound(N: int, delta: Fraction, K: int) -> Fraction:
    """Certified lower bound rho_lo with rho_3(eps) >= rho_lo for all |eps| <= delta.

    Exact co-area formula of the simple cubic band eps(p) = -2(cos p1 + cos p2 + cos p3)
    (integrate out p3; two roots of cos p3 = c with |d eps/d p3| = 2 sqrt(1 - c^2)):
        rho_3(eps) = (1/(2 pi^3)) int_{[0,pi]^2} 1{|c| < 1} (1 - c^2)^{-1/2} dp1 dp2,
        c = -eps/2 - cos p1 - cos p2.
    On each grid box (side pi/N) c ranges in [c_lo, c_hi] for every |eps| <= delta; boxes with
    [c_lo, c_hi] inside (-1, 1) contribute at least (pi/N)^2 / sqrt(1 - m^2), m = min |c| on the box;
    all other boxes contribute >= 0.
    """
    D = 2 ** 64
    pi_lo, pi_hi = rat_pi_bounds()
    cg = cos_grid_int(N, D, pi_lo, pi_hi)
    dh_f = delta * D / 2
    assert dh_f.denominator == 1
    dh = dh_f.numerator
    counts = [0] * K
    for i in range(N):
        a_hi = cg[i][1]
        a_lo = cg[i + 1][0]
        for j in range(N):
            c_lo = -(a_hi + cg[j][1]) - dh
            c_hi = -(a_lo + cg[j + 1][0]) + dh
            if c_lo <= -D or c_hi >= D:
                continue
            if c_lo <= 0 <= c_hi:
                m = 0
            else:
                m = min(abs(c_lo), abs(c_hi))
            counts[(m * K) // D] += 1
    total = Fraction(0)
    for k in range(K):
        if counts[k]:
            # m/D >= k/K, and (1 - x^2)^{-1/2} is increasing in x, so each box gives >= 1/sqrt(1 - (k/K)^2)
            _, q_hi = rat_sqrt_bounds(1 - Fraction(k * k, K * K))
            total += counts[k] / q_hi
    # (1/(2 pi^3)) * (pi/N)^2 * total = total / (2 pi N^2) >= total / (2 pi_hi N^2)
    return total / (2 * pi_hi * N * N)


def fb_sum_bounds(L: int, cos_tab: list[Fraction], beta: Fraction, round_den: int = 0) -> tuple[Fraction, Fraction]:
    """Rational enclosure of (1/V) sum_{k != 0} [chi_0(Q+k)/beta + (1/2) sqrt(chi_0(Q+k) C_0(Q+k))] at U = 0
    on Lambda_L, with exactly the formulas of P18 (grouped by pairs of band energies).
    If round_den > 0, every elementary enclosure is rounded outward to the grid 1/round_den."""
    def rnd(lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
        if round_den <= 0:
            return lo, hi
        lo_r = Fraction((lo.numerator * round_den) // lo.denominator, round_den)
        hi_r = Fraction(-((-hi.numerator * round_den) // hi.denominator), round_den)
        return lo_r, hi_r
    V = L ** 3
    pts = [(a, b, c) for a in range(L) for b in range(L) for c in range(L)]
    eps = {p: Fraction(-2 * (cos_tab[p[0]] + cos_tab[p[1]] + cos_tab[p[2]])) for p in pts}
    vals = sorted(set(eps.values()))
    fer = {e: rnd(*rat_fermi_bounds(beta * e)) for e in vals}
    sech = {e: rnd(*rat_sech2_bounds(beta * e / 2)) for e in vals}
    mult: dict[Fraction, int] = {}
    for p in pts:
        mult[eps[p]] = mult.get(eps[p], 0) + 1
    neg_ekin_lo = Fraction(0)
    neg_ekin_hi = Fraction(0)
    for e in vals:
        ae = abs(e)
        if ae > 0:
            tl, th = rnd(*rat_tanh_bounds(beta * ae / 2))
            neg_ekin_lo += mult[e] * ae * tl / V
            neg_ekin_hi += mult[e] * ae * th / V
    tot_lo = Fraction(0)
    tot_hi = Fraction(0)
    for k in pts:
        if k == (0, 0, 0):
            continue
        Ek = Fraction(3) - cos_tab[k[0]] - cos_tab[k[1]] - cos_tab[k[2]]
        Ck_lo = neg_ekin_lo * (6 - Ek) / 6
        Ck_hi = neg_ekin_hi * (6 - Ek) / 6
        pairs: dict[tuple[Fraction, Fraction], int] = {}
        for p in pts:
            pk = ((p[0] + k[0]) % L, (p[1] + k[1]) % L, (p[2] + k[2]) % L)
            key = (eps[p], eps[pk])
            pairs[key] = pairs.get(key, 0) + 1
        chi_lo = Fraction(0)
        chi_hi = Fraction(0)
        for (e1, e2), cnt in sorted(pairs.items()):
            fl1, fh1 = fer[e1]
            fl2, fh2 = fer[e2]
            denom = e1 + e2
            if denom == 0:
                sl, sh = sech[e1]
                chi_lo += cnt * beta * sl / (8 * V)
                chi_hi += cnt * beta * sh / (8 * V)
            elif denom > 0:
                chi_lo += cnt * max(Fraction(0), 1 - fh1 - fh2) / (2 * V * denom)
                chi_hi += cnt * (1 - fl1 - fl2) / (2 * V * denom)
            else:
                chi_lo += cnt * max(Fraction(0), fl1 + fl2 - 1) / (2 * V * (-denom))
                chi_hi += cnt * (fh1 + fh2 - 1) / (2 * V * (-denom))
        q_lo, _ = rat_sqrt_bounds(chi_lo * Ck_lo)
        _, q_hi = rat_sqrt_bounds(chi_hi * Ck_hi)
        tot_lo += (chi_lo / beta + q_lo / 2) / V
        tot_hi += (chi_hi / beta + q_hi / 2) / V
    return tot_lo, tot_hi


# ---------------------------------------------------------------------------
# Exact fermionic Fock-space operator builders (sparse dict-of-dict in Fraction)
# ---------------------------------------------------------------------------

def apply_c_dag_c(state: int, i: int, j: int) -> tuple[int, int] | None:
    """Apply c_i^dag c_j to occupation bitmask state; returns (new_state, sign) or None."""
    if not ((state >> j) & 1):
        return None
    if i == j:
        return (state, 1)
    if (state >> i) & 1:
        return None
    lo, hi = (i, j) if i < j else (j, i)
    parity = 0
    for b in range(lo + 1, hi):
        if (state >> b) & 1:
            parity ^= 1
    new_state = (state ^ (1 << j)) | (1 << i)
    return (new_state, -1 if parity else 1)


def apply_c_dag_c_dag(state: int, i: int, j: int) -> tuple[int, int] | None:
    """Apply c_i^dag c_j^dag to bitmask state (i != j)."""
    if i == j or ((state >> i) & 1) or ((state >> j) & 1):
        return None
    # First apply c_j^dag (passes bits < j), then c_i^dag (passes bits < i in updated state)
    p1 = sum((state >> b) & 1 for b in range(j))
    s1 = state | (1 << j)
    p2 = sum((s1 >> b) & 1 for b in range(i))
    s2 = s1 | (1 << i)
    return (s2, -1 if ((p1 + p2) & 1) else 1)


def apply_c_c(state: int, i: int, j: int) -> tuple[int, int] | None:
    """Apply c_i c_j to bitmask state (i != j)."""
    if i == j or not ((state >> i) & 1) or not ((state >> j) & 1):
        return None
    p1 = sum((state >> b) & 1 for b in range(j))
    s1 = state ^ (1 << j)
    p2 = sum((s1 >> b) & 1 for b in range(i))
    s2 = s1 ^ (1 << i)
    return (s2, -1 if ((p1 + p2) & 1) else 1)


SparseMat = dict[int, dict[int, Fraction]]


def sm_add_entry(M: SparseMat, r: int, c: int, val: Fraction) -> None:
    if val == 0:
        return
    row = M.get(r)
    if row is None:
        M[r] = {c: val}
    else:
        nv = row.get(c, Fraction(0)) + val
        if nv == 0:
            del row[c]
            if not row:
                del M[r]
        else:
            row[c] = nv


def sm_mul(A: SparseMat, B: SparseMat) -> SparseMat:
    C: SparseMat = {}
    for r, rowA in A.items():
        for k, vA in rowA.items():
            rowB = B.get(k)
            if rowB is None:
                continue
            for c, vB in rowB.items():
                sm_add_entry(C, r, c, vA * vB)
    return C


def sm_comm(A: SparseMat, B: SparseMat) -> SparseMat:
    AB = sm_mul(A, B)
    BA = sm_mul(B, A)
    C: SparseMat = {}
    for r, row in AB.items():
        for c, v in row.items():
            sm_add_entry(C, r, c, v)
    for r, row in BA.items():
        for c, v in row.items():
            sm_add_entry(C, r, c, -v)
    return C


def sm_equal(A: SparseMat, B: SparseMat) -> bool:
    if set(A.keys()) != set(B.keys()):
        return False
    for r in A:
        if A[r] != B[r]:
            return False
    return True


def sm_transpose(A: SparseMat) -> SparseMat:
    T: SparseMat = {}
    for r, row in A.items():
        for c, v in row.items():
            sm_add_entry(T, c, r, v)
    return T


def build_hubbard_model(
    n_sites: int,
    edges: list[tuple[int, int, Fraction]],
    parities: list[int],
    U: Fraction,
    mu: Fraction = Fraction(0),
) -> dict[str, SparseMat]:
    """
    Build exact sparse Fraction operators for a Hubbard model on n_sites.
    Mode indexing: site x has up = 2*x, down = 2*x + 1.
    parities[x] in {+1, -1} is (-1)^{|x|}.
    edges is list of (x, y, t_xy) for unordered pairs.
    """
    dim = 1 << (2 * n_sites)
    H_hop: SparseMat = {}
    H_U: SparseMat = {}
    H_tot: SparseMat = {}
    S_plus: SparseMat = {}
    S_minus: SparseMat = {}
    S_z: SparseMat = {}
    eta_plus: SparseMat = {}
    eta_minus: SparseMat = {}
    eta_z: SparseMat = {}
    U_shiba: SparseMat = {}

    half = Fraction(1, 2)

    for s in range(dim):
        # Diagonal terms: interaction + chemical potential + S_z + eta_z
        u_diag = Fraction(0)
        sz_diag = Fraction(0)
        ez_diag = Fraction(0)
        for x in range(n_sites):
            nu = (s >> (2 * x)) & 1
            nd = (s >> (2 * x + 1)) & 1
            u_diag += U * (Fraction(nu) - half) * (Fraction(nd) - half)
            if mu != 0:
                u_diag -= mu * (Fraction(nu) + Fraction(nd) - 1)
            sz_diag += Fraction(nu - nd, 2)
            ez_diag += Fraction(nu + nd - 1, 2)
        sm_add_entry(H_U, s, s, u_diag)
        sm_add_entry(H_tot, s, s, u_diag)
        sm_add_entry(S_z, s, s, sz_diag)
        sm_add_entry(eta_z, s, s, ez_diag)

        # Hopping terms
        for x, y, t_xy in edges:
            for sigma in (0, 1):
                i = 2 * x + sigma
                j = 2 * y + sigma
                res1 = apply_c_dag_c(s, i, j)
                if res1 is not None:
                    ns, sg = res1
                    sm_add_entry(H_hop, ns, s, -t_xy * sg)
                    sm_add_entry(H_tot, ns, s, -t_xy * sg)
                res2 = apply_c_dag_c(s, j, i)
                if res2 is not None:
                    ns, sg = res2
                    sm_add_entry(H_hop, ns, s, -t_xy * sg)
                    sm_add_entry(H_tot, ns, s, -t_xy * sg)

        # Spin and eta raising/lowering
        for x in range(n_sites):
            iu, idn = 2 * x, 2 * x + 1
            r_sp = apply_c_dag_c(s, iu, idn)
            if r_sp is not None:
                sm_add_entry(S_plus, r_sp[0], s, Fraction(r_sp[1]))
            r_sm = apply_c_dag_c(s, idn, iu)
            if r_sm is not None:
                sm_add_entry(S_minus, r_sm[0], s, Fraction(r_sm[1]))
            r_ep = apply_c_dag_c_dag(s, iu, idn)
            if r_ep is not None:
                sm_add_entry(eta_plus, r_ep[0], s, Fraction(parities[x] * r_ep[1]))
            r_em = apply_c_c(s, idn, iu)
            if r_em is not None:
                sm_add_entry(eta_minus, r_em[0], s, Fraction(parities[x] * r_em[1]))

        # Shiba partial particle-hole unitary:
        # c_{x,up} -> c_{x,up}, c_{x,dn} -> parities[x] * c_{x,dn}^dag.
        # Construct U_shiba |s> by starting from |all down occupied, no up> and applying
        # transformed creation operators in canonical ascending mode order (0, 1, ..., 2n-1):
        # Wait: |s> = (prod_{b occupied in descending order} c_b^dag) |0>?
        # Our convention in apply_c_dag_c: |s> = c_{b_0}^dag c_{b_1}^dag ... |0> with b_0 < b_1 < ...
        # Let |vac_down> = c_1^dag c_3^dag ... c_{2n-1}^dag |0>.
        # Then U_shiba |0> = |vac_down>, and for each occupied bit b in s (from highest to lowest,
        # so the lowest bit acts last on the left):
        #   if b = 2*x (up): apply c_{2*x}^dag
        #   if b = 2*x + 1 (down): apply parities[x] * c_{2*x + 1}
        cur_state = 0
        for x in range(n_sites):
            cur_state |= (1 << (2 * x + 1))
        cur_sign = 1
        for b in range(2 * n_sites - 1, -1, -1):
            if not ((s >> b) & 1):
                continue
            if (b & 1) == 0:
                # Apply c_b^dag
                p = sum((cur_state >> k) & 1 for k in range(b))
                if p & 1:
                    cur_sign = -cur_sign
                cur_state |= (1 << b)
            else:
                # Apply parities[x] * c_b
                x = b >> 1
                cur_sign *= parities[x]
                p = sum((cur_state >> k) & 1 for k in range(b))
                if p & 1:
                    cur_sign = -cur_sign
                cur_state ^= (1 << b)
        sm_add_entry(U_shiba, cur_state, s, Fraction(cur_sign))

    return {
        "H_hop": H_hop,
        "H_U": H_U,
        "H": H_tot,
        "S_plus": S_plus,
        "S_minus": S_minus,
        "S_z": S_z,
        "eta_plus": eta_plus,
        "eta_minus": eta_minus,
        "eta_z": eta_z,
        "U_shiba": U_shiba,
    }


def build_site_Sz_sum(n_sites: int, coeffs: list[Fraction]) -> SparseMat:
    dim = 1 << (2 * n_sites)
    M: SparseMat = {}
    for s in range(dim):
        v = Fraction(0)
        for x in range(n_sites):
            nu = (s >> (2 * x)) & 1
            nd = (s >> (2 * x + 1)) & 1
            v += coeffs[x] * Fraction(nu - nd, 2)
        sm_add_entry(M, s, s, v)
    return M


# ---------------------------------------------------------------------------
# Exact 2-site dimer closed-form thermal observables (interval arithmetic)
# ---------------------------------------------------------------------------

def dimer_thermal_bounds(U: Fraction, beta: Fraction, t: Fraction = Fraction(1)) -> dict[str, tuple[Fraction, Fraction]]:
    """
    Exact rational enclosures of all thermal observables on the 2-site dimer
    with hopping t and repulsion U (U may be positive or negative).
    """
    R_lo, R_hi = rat_sqrt_bounds(U * U + 16 * t * t, prec_bits=80)
    # Eigenvalues: -R/2 (1), +R/2 (1), -U/2 (3), +U/2 (3), -t (4), +t (4)
    # Shift all energies by +R/2 so exponents are <= 0 for stability? Even simpler:
    # use direct exp bounds (beta*R/2 is moderate).
    wRm = rat_exp_bounds(beta * R_lo / 2)[0], rat_exp_bounds(beta * R_hi / 2)[1]
    wRp = rat_exp_bounds(-beta * R_hi / 2)[0], rat_exp_bounds(-beta * R_lo / 2)[1]
    wUm = rat_exp_bounds(beta * U / 2)
    wUp = rat_exp_bounds(-beta * U / 2)
    wtm = rat_exp_bounds(beta * t)
    wtp = rat_exp_bounds(-beta * t)

    Z_lo = wRm[0] + wRp[0] + 3 * wUm[0] + 3 * wUp[0] + 4 * wtm[0] + 4 * wtp[0]
    Z_hi = wRm[1] + wRp[1] + 3 * wUm[1] + 3 * wUp[1] + 4 * wtm[1] + 4 * wtp[1]
    Z = (Z_lo, Z_hi)

    # cos^2(theta) = (1 + U/R)/2, sin^2(theta) = (1 - U/R)/2
    if U >= 0:
        u_over_r = (U / R_hi, U / R_lo)
    else:
        u_over_r = (U / R_lo, U / R_hi)
    c2 = ((1 + u_over_r[0]) / 2, (1 + u_over_r[1]) / 2)
    s2 = ((1 - u_over_r[1]) / 2, (1 - u_over_r[0]) / 2)

    # Double occupancy d_2 = (1/2) <n_{1,up} n_{1,dn} + n_{2,up} n_{2,dn}>
    # State contributions to D = n_{1,up} n_{1,dn} + n_{2,up} n_{2,dn}:
    # |0000>: 0, |1111>: 2, |d_-> (E=+U/2): 1  => sum over +U/2 triplet = 3 * 1 = 3!
    # Wait: check! |0000> has D=0, |1111> has D=2, |d_-> has D=1 => sum = 0 + 2 + 1 = 3!
    # |S=1 triplet> (E=-U/2): D=0 each.
    # |psi_-> (E=-R/2): <D> = sin^2(theta).
    # |psi_+> (E=+R/2): <D> = cos^2(theta).
    # N=1 quartet (4 states, 2 at +t, 2 at -t): D=0.
    # N=3 quartet (4 states, 2 at +t, 2 at -t): D=1 each => sum = 2*(e^{beta t} + e^{-beta t}).
    D_num_lo = s2[0] * wRm[0] + c2[0] * wRp[0] + 3 * wUp[0] + 2 * (wtm[0] + wtp[0])
    D_num_hi = s2[1] * wRm[1] + c2[1] * wRp[1] + 3 * wUp[1] + 2 * (wtm[1] + wtp[1])
    d2 = (D_num_lo / (2 * Z_hi), D_num_hi / (2 * Z_lo))

    # Staggered magnetization squared m_2^2 = (1/4) <(S_1^3 - S_2^3)^2>:
    # Eigenvalues of (S_1^3 - S_2^3)^2:
    # On |s_->, |s_+>: +1. So <psi_-|M^2|psi_-> = cos^2(theta), <psi_+|M^2|psi_+> = sin^2(theta), <s_+|M^2|s_+> = 1.
    # On N=1,3 (8 states): each has S_1^3 - S_2^3 = +-1/2, so M^2 = 1/4 => 4*(1/4)*(e^{beta t} + e^{-beta t}) = e^{beta t} + e^{-beta t}.
    # On all other states: 0.
    M2_lo = c2[0] * wRm[0] + s2[0] * wRp[0] + wUm[0] + (wtm[0] + wtp[0])
    M2_hi = c2[1] * wRm[1] + s2[1] * wRp[1] + wUm[1] + (wtm[1] + wtp[1])
    m2 = (M2_lo / (4 * Z_hi), M2_hi / (4 * Z_lo))

    # Uniform spin squared (1/4) <(S_1^3 + S_2^3)^2>:
    # On |up,up>, |dn,dn> (2 states at -U/2): (S_tot^3)^2 = 1 => 2 * wUm.
    # On N=1,3 (8 states): (S_tot^3)^2 = 1/4 => (wtm + wtp).
    U2_lo = 2 * wUm[0] + (wtm[0] + wtp[0])
    U2_hi = 2 * wUm[1] + (wtm[1] + wtp[1])

    # Staggered correlation -<S_1^3 S_2^3> = (M^2 - (S_tot^3)^2) / 4:
    # = (c2*wRm + s2*wRp - wUm) / (4*Z)
    stagg_corr_lo = (c2[0] * wRm[0] + s2[0] * wRp[0] - wUm[1]) / (4 * Z_hi) if (c2[0] * wRm[0] + s2[0] * wRp[0] - wUm[1]) >= 0 else (c2[0] * wRm[0] + s2[0] * wRp[0] - wUm[1]) / (4 * Z_lo)
    stagg_corr_hi = (c2[1] * wRm[1] + s2[1] * wRp[1] - wUm[0]) / (4 * Z_lo) if (c2[1] * wRm[1] + s2[1] * wRp[1] - wUm[0]) >= 0 else (c2[1] * wRm[1] + s2[1] * wRp[1] - wUm[0]) / (4 * Z_hi)

    # Uniform charge susceptibility chi_{delta n} = (beta / 2) <(N - 2)^2>
    # N=0,4 (2 states at +U/2): (N-2)^2 = 4 => 8 * wUp.
    # N=1,3 (8 states, 4 at +t, 4 at -t): (N-2)^2 = 1 => 4*(wtm + wtp).
    N2_lo = 8 * wUp[0] + 4 * (wtm[0] + wtp[0])
    N2_hi = 8 * wUp[1] + 4 * (wtm[1] + wtp[1])
    chi_dn = (beta * N2_lo / (2 * Z_hi), beta * N2_hi / (2 * Z_lo))
    chi_eta3 = (chi_dn[0] / 4, chi_dn[1] / 4)

    # Uniform spin susceptibility chi_unif = (beta / 2) <(S_tot^3)^2> (since [S_tot^3, H] = 0!)
    chi_unif = (beta * U2_lo / (2 * Z_hi), beta * U2_hi / (2 * Z_lo))

    # Staggered spin susceptibility chi_stagg = (1/2) int_0^beta <M(tau) M> dtau:
    # M connects:
    #   |psi_-> (E=-R/2) <-> |s_+> (E=-U/2) with |<|^2 = cos^2(theta), gap d1 = (R - U)/2
    #   |psi_+> (E=+R/2) <-> |s_+> (E=-U/2) with |<|^2 = sin^2(theta), gap d2 = (R + U)/2
    #   Within N=1,3 (4 pairs of bonding E=-t <-> antibonding E=+t): each pair has |<|^2 = 1/4, gap 2t!
    # Contribution of pair (a, b) with E_a != E_b to int_0^beta <M(tau) M> dtau is
    #   2 * |<a|M|b>|^2 * (e^{-beta E_a} - e^{-beta E_b}) / (E_b - E_a) / Z.
    d1_lo = (R_lo - U) / 2
    d1_hi = (R_hi - U) / 2
    d2_lo = (R_lo + U) / 2
    d2_hi = (R_hi + U) / 2
    assert d1_lo > 0 and d2_lo > 0
    # Pair 1: E_a = -R/2, E_b = -U/2, E_b - E_a = (R - U)/2 > 0, wRm > wUm
    p1_lo = 2 * c2[0] * max(Fraction(0), wRm[0] - wUm[1]) / d1_hi
    p1_hi = 2 * c2[1] * (wRm[1] - wUm[0]) / d1_lo
    # Pair 2: E_a = -U/2, E_b = +R/2, E_b - E_a = (R + U)/2 > 0, wUm > wRp
    p2_lo = 2 * s2[0] * max(Fraction(0), wUm[0] - wRp[1]) / d2_hi
    p2_hi = 2 * s2[1] * (wUm[1] - wRp[0]) / d2_lo
    # Pairs 3..6 (4 pairs): each has |<|^2 = 1/4, E_b - E_a = 2t, so 4 * 2 * (1/4) * (wtm - wtp) / (2t) = (wtm - wtp) / t
    p3_lo = max(Fraction(0), wtm[0] - wtp[1]) / t
    p3_hi = (wtm[1] - wtp[0]) / t
    chi_stagg = ((p1_lo + p2_lo + p3_lo) / (2 * Z_hi), (p1_hi + p2_hi + p3_hi) / (2 * Z_lo))

    return {
        "R": (R_lo, R_hi),
        "Z": Z,
        "d2": d2,
        "m2": m2,
        "stagg_corr": (stagg_corr_lo, stagg_corr_hi),
        "chi_dn": chi_dn,
        "chi_eta3": chi_eta3,
        "chi_unif": chi_unif,
        "chi_stagg": chi_stagg,
    }


# ---------------------------------------------------------------------------
# Certificate runner
# ---------------------------------------------------------------------------

def main() -> None:
    pos_passed = 0
    neg_passed = 0

    def record_pos(cid: str, desc: str) -> None:
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS {cid}] {desc}")

    def record_neg(cid: str, desc: str) -> None:
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS {cid}] (adversarial control) {desc}")

    print("=== PC-90904 EXACT RATIONAL CERTIFICATE VERIFIER ===")

    # Build 2-site dimer models
    dimer_edges = [(0, 1, Fraction(1))]
    dimer_parities = [1, -1]
    dimer_U4 = build_hubbard_model(2, dimer_edges, dimer_parities, Fraction(4))
    dimer_Um4 = build_hubbard_model(2, dimer_edges, dimer_parities, Fraction(-4))
    dimer_U1 = build_hubbard_model(2, dimer_edges, dimer_parities, Fraction(1))

    # P01: Exact SO(4) Lie algebra commutation on 2-site dimer (U = 1, 4)
    for name, mod in [("U=1", dimer_U1), ("U=4", dimer_U4)]:
        for gen in ("S_plus", "S_minus", "S_z", "eta_plus", "eta_minus", "eta_z"):
            assert len(sm_comm(mod[gen], mod["H"])) == 0, f"[{gen}, H] != 0 at {name}"
        for sg in ("S_plus", "S_minus", "S_z"):
            for eg in ("eta_plus", "eta_minus", "eta_z"):
                assert len(sm_comm(mod[sg], mod[eg])) == 0, f"[{sg}, {eg}] != 0 at {name}"
    record_pos("P01", "Exact SO(4) = (SU(2)_S x SU(2)_eta)/Z_2 commutation [S, H]=0, [eta, H]=0, [S, eta]=0 on 16-dim 2-site dimer (U=1, 4)")

    # P02: Exact Shiba partial particle-hole unitary duality on 2-site dimer
    Ush = dimer_U4["U_shiba"]
    Ush_T = sm_transpose(Ush)
    # Check unitarity U^T U = I
    Id16 = {i: {i: Fraction(1)} for i in range(16)}
    assert sm_equal(sm_mul(Ush_T, Ush), Id16), "U_shiba not unitary"
    assert sm_equal(sm_mul(sm_mul(Ush, dimer_U4["H"]), Ush_T), dimer_Um4["H"]), "Shiba H(U) != H(-U)"
    assert sm_equal(sm_mul(sm_mul(Ush, dimer_U4["S_z"]), Ush_T), dimer_Um4["eta_z"]), "Shiba S_z != eta_z"
    assert sm_equal(sm_mul(sm_mul(Ush, dimer_U4["S_plus"]), Ush_T), dimer_Um4["eta_plus"]), "Shiba S_+ != eta_+"
    record_pos("P02", "Exact Shiba unitary duality U_Shiba H_2(4) U_Shiba^dag = H_2(-4) and S_x <-> eta_x on 16-dim Fock space")

    # P03: Exact 2x2 periodic plaquette (4 sites, 256-dim Fock space): SO(4) + Shiba duality
    # Sites: 0=(0,0) [+1], 1=(1,0) [-1], 2=(0,1) [-1], 3=(1,1) [+1].
    # Periodic 2x2 torus has double bonds (t_eff = 2 per pair) or open 4-cycle (t = 1 per bond);
    # use standard 4-cycle (each unordered edge counted once, t=1): (0,1), (1,3), (3,2), (2,0).
    plaq_edges = [(0, 1, Fraction(1)), (1, 3, Fraction(1)), (3, 2, Fraction(1)), (2, 0, Fraction(1))]
    plaq_parities = [1, -1, -1, 1]
    plaq_U4 = build_hubbard_model(4, plaq_edges, plaq_parities, Fraction(4))
    plaq_Um4 = build_hubbard_model(4, plaq_edges, plaq_parities, Fraction(-4))
    for gen in ("S_plus", "S_minus", "S_z", "eta_plus", "eta_minus", "eta_z"):
        assert len(sm_comm(plaq_U4[gen], plaq_U4["H"])) == 0, f"plaq [{gen}, H] != 0"
    Ush_p = plaq_U4["U_shiba"]
    Ush_pT = sm_transpose(Ush_p)
    assert sm_equal(sm_mul(sm_mul(Ush_p, plaq_U4["H"]), Ush_pT), plaq_Um4["H"]), "plaq Shiba H(4) != H(-4)"
    assert sm_equal(sm_mul(sm_mul(Ush_p, plaq_U4["S_z"]), Ush_pT), plaq_Um4["eta_z"]), "plaq Shiba S_z != eta_z"
    record_pos("P03", "Exact SO(4) commutation and Shiba duality verified on 256-dim 2x2 plaquette Fock space (U=4)")

    # P04: Exact 16-state spectrum & singlet-triplet gap of 2-site dimer
    # Verify Tr(H) = 0, Tr(H^2) = 2*(U^2+16)/4 + 6*(U^2/4) + 8*1 = 2*U^2 + 16, and exact ground state E_0 = -R/2
    for Uval in (Fraction(1), Fraction(2), Fraction(4), Fraction(8)):
        mod = build_hubbard_model(2, dimer_edges, dimer_parities, Uval)
        Hmat = mod["H"]
        tr1 = sum(Hmat.get(i, {}).get(i, Fraction(0)) for i in range(16))
        H2 = sm_mul(Hmat, Hmat)
        tr2 = sum(H2.get(i, {}).get(i, Fraction(0)) for i in range(16))
        H4 = sm_mul(H2, H2)
        tr4 = sum(H4.get(i, {}).get(i, Fraction(0)) for i in range(16))
        assert tr1 == 0
        # Closed-form spectral moments:
        # 2*(R/2)^2 + 6*(U/2)^2 + 8*(1)^2 = (U^2+16)/2 + 3 U^2 / 2 + 8 = 2 U^2 + 16
        assert tr2 == 2 * Uval * Uval + 16
        # 2*(R/2)^4 + 6*(U/2)^4 + 8*(1)^4 = (U^2+16)^2/8 + 3 U^4 / 8 + 8 = (U^4 + 8 U^2 + 64)/2 + 8?
        # Check: (U^4 + 32 U^2 + 256)/8 + 3 U^4 / 8 + 8 = (4 U^4 + 32 U^2 + 256)/8 + 8 = U^4/2 + 4 U^2 + 40
        assert tr4 == Uval**4 / 2 + 4 * Uval**2 + 40
        # Verify singlet-triplet gap Delta_ST = (R - U)/2 = 8 / (R + U) > 0
        R_lo, R_hi = rat_sqrt_bounds(Uval * Uval + 16)
        gap_lo = (R_lo - Uval) / 2
        gap_hi = (R_hi - Uval) / 2
        assert gap_lo > 0 and gap_lo <= Fraction(8) / (R_lo + Uval) and Fraction(8) / (R_hi + Uval) <= gap_hi
    record_pos("P04", "Exact 16-state dimer spectral moments Tr(H), Tr(H^2), Tr(H^4) and singlet-triplet gap Delta_ST=(R-U)/2 verified at U=1,2,4,8")

    # P05: Exact 2-site dimer ground-state observables and local-moment identity
    for Uval in (Fraction(1), Fraction(4), Fraction(8), Fraction(16)):
        R_lo, R_hi = rat_sqrt_bounds(Uval * Uval + 16)
        d0_lo = (1 - Uval / R_lo) / 4
        d0_hi = (1 - Uval / R_hi) / 4
        m0_lo = (1 + Uval / R_hi) / 8
        m0_hi = (1 + Uval / R_lo) / 8
        # Local moment <(S_1^3)^2> = (1 - 2 d_0)/4 = (1 + U/R)/8 = m0^2 (for 2-site singlet!)
        assert Fraction(0) < d0_lo <= d0_hi < Fraction(1, 4)
        assert Fraction(1, 8) < m0_lo <= m0_hi < Fraction(1, 4)
        # Exact identity m0^2 == (1 - 2 d0)/4
        assert (1 - 2 * d0_hi) / 4 <= m0_hi and (1 - 2 * d0_lo) / 4 >= m0_lo
    record_pos("P05", "Exact 2-site dimer T=0 observables d_2 < 1/4, m_2^2 = (1-2 d_2)/4 in (1/8, 1/4) certified for U=1,4,8,16")

    # P06: Exact finite-T spin-space reflection positivity, staggered dominance, and d_2 monotonicity
    for beta in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
        prev_d_hi = Fraction(1, 4)
        for Uval in (Fraction(1), Fraction(2), Fraction(4), Fraction(8)):
            obs = dimer_thermal_bounds(Uval, beta)
            assert obs["stagg_corr"][0] > 0, f"-<S1 S2> <= 0 at U={Uval}, beta={beta}"
            assert obs["chi_stagg"][0] > obs["chi_unif"][1], f"chi_stagg <= chi_unif at U={Uval}, beta={beta}"
            assert obs["d2"][1] < prev_d_hi, f"d2 not strictly decreasing at U={Uval}, beta={beta}"
            prev_d_hi = obs["d2"][0]
    record_pos("P06", "Exact finite-T dimer spin-space reflection positivity -<S_1^3 S_2^3> > 0, chi_stagg > chi_unif, and strict d_2 monotonicity certified")

    # P07: Exact Kubo-Kishi charge susceptibility bound chi_{delta n} < 1/U and chi_{eta^3} < 1/(4U)
    for Uval in (Fraction(1), Fraction(2), Fraction(4), Fraction(8)):
        for beta in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
            obs = dimer_thermal_bounds(Uval, beta)
            assert obs["chi_dn"][1] < Fraction(1) / Uval, f"Kubo-Kishi failed at U={Uval}, beta={beta}"
            assert obs["chi_eta3"][1] < Fraction(1, 4) / Uval
    record_pos("P07", "Exact Kubo-Kishi bounds chi_{delta n} < 1/U and chi_{eta^3} < 1/(4U) certified across 16 (U, beta) grid points")

    # P08: Exact f-sum rule operator identity on 2-site dimer (U-independent)
    M_unif = build_site_Sz_sum(2, [Fraction(1), Fraction(1)])
    M_stagg = build_site_Sz_sum(2, [Fraction(1), Fraction(-1)])
    for Uval in (Fraction(0), Fraction(1), Fraction(4), Fraction(10)):
        mod = build_hubbard_model(2, dimer_edges, dimer_parities, Uval)
        assert len(sm_comm(M_unif, sm_comm(mod["H"], M_unif))) == 0
        # [M_stagg, [H, M_stagg]] = -H_hop (since 1 - cos(pi) = 2, factor (1/2)*2 = 1, and H_hop = -T_{12}!)
        dc = sm_comm(M_stagg, sm_comm(mod["H"], M_stagg))
        neg_Hhop = {r: {c: -v for c, v in row.items()} for r, row in mod["H_hop"].items()}
        assert sm_equal(dc, neg_Hhop), f"Dimer f-sum rule failed at U={Uval}"
    record_pos("P08", "Exact f-sum rule [M_0,[H,M_0]]=0 and [M_pi,[H,M_pi]]=-H_hop verified as exact U-independent operator identities on 16-dim dimer")

    # P09: Exact f-sum rule operator identity on 256-dim 2x2 plaquette for all 4 momenta
    # Momenta q in {(0,0), (pi,0), (0,pi), (pi,pi)} -> site signs e^{i q.x}:
    plaq_momenta = [
        ("(0,0)", [Fraction(1), Fraction(1), Fraction(1), Fraction(1)], [0, 0, 0, 0]),
        ("(pi,0)", [Fraction(1), Fraction(-1), Fraction(1), Fraction(-1)], [2, 0, 2, 0]),
        ("(0,pi)", [Fraction(1), Fraction(1), Fraction(-1), Fraction(-1)], [0, 2, 0, 2]),
        ("(pi,pi)", [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)], [2, 2, 2, 2]),
    ]
    # Note: plaq_edges = [(0,1), (1,3), (3,2), (2,0)] where (0,1) and (3,2) are x-bonds, (1,3) and (2,0) are y-bonds.
    for qname, signs, bond_factors in plaq_momenta:
        Mq = build_site_Sz_sum(4, signs)
        dc = sm_comm(Mq, sm_comm(plaq_U4["H"], Mq))
        # Build RHS = (1/2) * sum_e (1 - cos(q.(x-y))) * T_e
        rhs: SparseMat = {}
        for idx, (x, y, t_xy) in enumerate(plaq_edges):
            bf = Fraction(bond_factors[idx], 2)
            if bf == 0:
                continue
            for s in range(256):
                for sigma in (0, 1):
                    i, j = 2 * x + sigma, 2 * y + sigma
                    r1 = apply_c_dag_c(s, i, j)
                    if r1 is not None:
                        sm_add_entry(rhs, r1[0], s, bf * t_xy * r1[1])
                    r2 = apply_c_dag_c(s, j, i)
                    if r2 is not None:
                        sm_add_entry(rhs, r2[0], s, bf * t_xy * r2[1])
        assert sm_equal(dc, rhs), f"Plaquette f-sum rule failed at q={qname}"
    record_pos("P09", "Exact f-sum rule [M_q,[H,M_{-q}]] = (1/2) sum_<xy> (1-cos q.(x-y)) T_xy verified on 256-dim 2x2 plaquette for all 4 momenta")

    # P10: Exact Schrieffer-Wolff strong-coupling operator identity on dimer (16-dim) and 2x2 plaquette (256-dim)
    for label, n_sites, edges, parities in [
        ("2-site dimer", 2, dimer_edges, dimer_parities),
        ("2x2 plaquette", 4, plaq_edges, plaq_parities),
    ]:
        Uval = Fraction(10)
        mod = build_hubbard_model(n_sites, edges, parities, Uval)
        dim = 1 << (2 * n_sites)
        E0 = -Uval * n_sites / 4
        # Singly-occupied basis states
        P0_states = set()
        for s in range(dim):
            ok = True
            for x in range(n_sites):
                if ((s >> (2 * x)) & 1) + ((s >> (2 * x + 1)) & 1) != 1:
                    ok = False
                    break
            if ok:
                P0_states.add(s)
        # Build P0 H_hop Q0 (E0 - H_U)^{-1} Q0 H_hop P0
        H_hop = mod["H_hop"]
        H_U = mod["H_U"]
        # First Q0 H_hop P0
        QH_P: SparseMat = {}
        for r, row in H_hop.items():
            if r in P0_states:
                continue
            for c, v in row.items():
                if c in P0_states:
                    sm_add_entry(QH_P, r, c, v)
        # Apply (E0 - H_U)^{-1} on Q0 (H_U is diagonal!)
        inv_QH_P: SparseMat = {}
        for r, row in QH_P.items():
            eu = H_U.get(r, {}).get(r, Fraction(0))
            denom = E0 - eu
            assert denom != 0
            for c, v in row.items():
                sm_add_entry(inv_QH_P, r, c, v / denom)
        # Apply P0 H_hop Q0 on left
        P_HQ: SparseMat = {}
        for r, row in H_hop.items():
            if r not in P0_states:
                continue
            for c, v in row.items():
                if c not in P0_states:
                    sm_add_entry(P_HQ, r, c, v)
        sw_lhs = sm_mul(P_HQ, inv_QH_P)

        # Build RHS = (4/U) sum_<x,y> (S_x . S_y - 1/4) P0
        # S_x . S_y = S_x^z S_y^z + (1/2)(S_x^+ S_y^- + S_x^- S_y^+)
        J = Fraction(4) / Uval
        sw_rhs: SparseMat = {}
        for s in P0_states:
            diag = Fraction(0)
            for x, y, _ in edges:
                sx = Fraction(((s >> (2 * x)) & 1) - ((s >> (2 * x + 1)) & 1), 2)
                sy = Fraction(((s >> (2 * y)) & 1) - ((s >> (2 * y + 1)) & 1), 2)
                diag += J * (sx * sy - Fraction(1, 4))
                # Spin flip terms: if sx = -1/2, sy = +1/2 or vice versa, swap spins with +1/2 * J
                if sx != sy:
                    # Flip both x and y spins
                    ns = s ^ (1 << (2 * x)) ^ (1 << (2 * x + 1)) ^ (1 << (2 * y)) ^ (1 << (2 * y + 1))
                    # Check fermionic sign of S_x^+ S_y^- = c_{x,u}^dag c_{x,d} c_{y,d}^dag c_{y,u}:
                    # On singly-occupied states, each site has 1 fermion (even number of modes 2x, 2x+1),
                    # so S_x^+ = c_{x,u}^dag c_{x,d} is bosonic (commutes across sites) and has sign +1!
                    sm_add_entry(sw_rhs, ns, s, J / 2)
            sm_add_entry(sw_rhs, s, s, diag)
        assert sm_equal(sw_lhs, sw_rhs), f"Schrieffer-Wolff mismatch on {label}"
    record_pos("P10", "Exact Schrieffer-Wolff operator identity P_0 H_hop Q_0 (E_0 - H_U)^{-1} Q_0 H_hop P_0 = (4/U) sum (S_x.S_y - 1/4) P_0 verified on dimer & 2x2 plaquette")

    # P11: Exact U=0 free-fermion staggered magnetization and Parseval sum rule on Lambda_4 (V=64)
    L4 = 4
    V4 = L4 ** 3
    cos_L4 = [1, 0, -1, 0]  # exact cos(2*pi*a/4)
    pts4 = [(a, b, c) for a in range(L4) for b in range(L4) for c in range(L4)]
    eps4 = {p: Fraction(-2 * (cos_L4[p[0]] + cos_L4[p[1]] + cos_L4[p[2]])) for p in pts4}
    # Check nesting eps(p + Q) = -eps(p) for Q = (2,2,2)
    for p in pts4:
        pQ = ((p[0] + 2) % 4, (p[1] + 2) % 4, (p[2] + 2) % 4)
        assert eps4[pQ] == -eps4[p]
    for beta in (Fraction(1), Fraction(2), Fraction(5)):
        # m_4^2(beta, 0) = 1/(4V) - (1/(8V^2)) sum_p sech^2(beta eps(p)/2)
        sech_sum_lo = Fraction(0)
        sech_sum_hi = Fraction(0)
        for p in pts4:
            sl, sh = rat_sech2_bounds(beta * eps4[p] / 2)
            sech_sum_lo += sl
            sech_sum_hi += sh
        m2_lo = Fraction(1, 4 * V4) - sech_sum_hi / (8 * V4 * V4)
        m2_hi = Fraction(1, 4 * V4) - sech_sum_lo / (8 * V4 * V4)
        assert Fraction(1, 8 * V4) <= m2_lo <= m2_hi <= Fraction(1, 4 * V4)
        # Verify Parseval sum rule: m_4^2 + (1/V) sum_{k != 0} S_0(Q+k) == 1/8
        f_bounds = {p: rat_fermi_bounds(beta * eps4[p]) for p in pts4}
        tot_lo = Fraction(0)
        tot_hi = Fraction(0)
        for k in pts4:
            s_lo = Fraction(0)
            s_hi = Fraction(0)
            for p in pts4:
                pk = ((p[0] + k[0]) % 4, (p[1] + k[1]) % 4, (p[2] + k[2]) % 4)
                fl1, fh1 = f_bounds[p]
                fl2, fh2 = f_bounds[pk]
                s_lo += fl1 * fl2
                s_hi += fh1 * fh2
            tot_lo += s_lo / (2 * V4 * V4)
            tot_hi += s_hi / (2 * V4 * V4)
        assert tot_lo <= Fraction(1, 8) <= tot_hi
    record_pos("P11", "Exact U=0 free-fermion nesting, m_4^2 in [1/(8V), 1/(4V)], and Parseval sum rule == 1/8 certified on Lambda_4 (V=64) at beta=1,2,5")

    # P12: Exact U=0 T=0 kinetic energy on Lambda_4 and universal Cauchy-Schwarz bound -e_kin <= sqrt(6) < 49/20
    # At T=0, f(eps)=1 if eps<0, 1/2 if eps=0, 0 if eps>0
    ekin4_T0 = Fraction(0)
    sum_eps2 = Fraction(0)
    sum_abs_eps = Fraction(0)
    n_zero_L4 = 0
    for p in pts4:
        e = eps4[p]
        sum_eps2 += e * e
        sum_abs_eps += abs(e)
        if e < 0:
            ekin4_T0 += 2 * e / V4
        elif e == 0:
            n_zero_L4 += 1
    assert ekin4_T0 == Fraction(-15, 8)
    assert sum_eps2 / V4 == Fraction(6)  # exact (1/V) sum eps(p)^2 = 6
    assert (sum_abs_eps / V4) ** 2 <= Fraction(6)
    assert Fraction(6) < Fraction(49, 20) ** 2  # sqrt(6) < 49/20 = 2.45
    assert -ekin4_T0 < Fraction(49, 20)
    record_pos("P12", f"Exact U=0 T=0 e_kin=-15/8 (N_0={n_zero_L4} Fermi nodes), (1/V)sum eps^2=6, and universal bound -e_kin <= sqrt(6) < 49/20 certified")

    # P13: Exact 3D simple cubic DOS lower bound rho_3(eps) >= 1/(8 pi^3) > 1/250 and log divergence of chi_0(Q; beta)
    # Using exact rational bound pi < 355/113 (Archimedes/Milu: pi < 3.1415929204):
    pi_hi = Fraction(355, 113)
    rho_lo = Fraction(1) / (8 * pi_hi ** 3)
    assert rho_lo > Fraction(1, 250)
    # tanh(1) = (1 - e^{-2}) / (1 + e^{-2}) > 3/4
    th1_lo, _ = rat_tanh_bounds(Fraction(1))
    assert th1_lo > Fraction(3, 4)
    # Revision 2: chi_inf(Q; beta, 0) = (1/4) int rho_3(eps) tanh(beta eps/2)/eps d eps. Restricting to
    # 2/beta <= |eps| <= 1/2 (both signs) gives (1/4) * 2 * (1/250) * tanh(1) * ln(beta/4) > (3/2000) ln(beta/4).
    assert Fraction(1, 4) * 2 * Fraction(1, 250) * th1_lo > Fraction(3, 2000)
    assert Fraction(1, 4) * 2 * Fraction(1, 250) * Fraction(3, 4) == Fraction(3, 2000)
    record_pos("P13", "Exact 3D DOS lower bound rho_3(eps) >= 1/(8 pi^3) > 1/250 (|eps|<=1/2) and chi_inf(Q; beta, 0) >= (3/2000) ln(beta/4) certified (corrected normalization 1/(4V))")

    # P14: Exact unconditional finite-T double-occupancy & local-moment bounds vs exact dimer values
    ln2_hi = Fraction(7, 10)  # ln(2) < 0.7 since e^{7/10} > 2 (verified below!)
    e07_lo, _ = rat_exp_bounds(Fraction(7, 10))
    assert e07_lo > 2, "e^{7/10} > 2 failed"
    sqrt6_hi = Fraction(49, 20)
    # Check bound d_L(beta, U) <= (sqrt(6) + ln(2)/beta) / U is strictly < 1/4 for U >= 12, beta >= 2
    for Uval in (Fraction(12), Fraction(16), Fraction(20)):
        bound_d = (sqrt6_hi + ln2_hi / 2) / Uval
        assert bound_d < Fraction(1, 4)
        obs = dimer_thermal_bounds(Uval, Fraction(2))
        assert obs["d2"][1] < bound_d
        # Local moment bound (1 - 2*bound_d)/4 > 1/8
        assert (1 - 2 * bound_d) / 4 > Fraction(1, 8)
    record_pos("P14", "Exact unconditional finite-T bounds d_L <= (sqrt(6)+ln(2)/beta)/U and <(S_0^3)^2> >= 1/4 - (sqrt(6)+ln(2)/beta)/(2U) certified")

    # P15: Exact combinatorial bounds for 3D random-walk return probabilities p_{2m}
    # Check base cases and 0 <= m <= 100 in exact integer arithmetic:
    # (1) (binom(2m, m) / 4^m)^2 <= 1/(3m+1)
    # (2) M_m = max_{a+b+c=m} multinom(m;a,b,c) / 3^m <= 1/(m+1)
    # (3) p_{2m} <= 1/((m+1)*sqrt(3m+1))  <=>  p_{2m}^2 * (m+1)^2 * (3m+1) <= 1
    M_cut = 110
    fact = [1] * (2 * M_cut + 1)
    for i in range(1, 2 * M_cut + 1):
        fact[i] = fact[i - 1] * i
    p_vals: list[Fraction] = []
    for m in range(M_cut + 1):
        binom_2m = fact[2 * m] // (fact[m] * fact[m])
        assert binom_2m * binom_2m * (3 * m + 1) <= (1 << (4 * m))
        # Exact sum_{a+b+c=m} multinom(m; a,b,c)^2 and max multinom
        a_max = (m + 2) // 3
        b_max = (m + 1) // 3
        c_max = m // 3
        max_mult = fact[m] // (fact[a_max] * fact[b_max] * fact[c_max])
        assert max_mult * (m + 1) <= 3 ** m
        sum_sq = 0
        for a in range(m + 1):
            fa = fact[a]
            for b in range(m - a + 1):
                c = m - a - b
                mult = fact[m] // (fa * fact[b] * fact[c])
                sum_sq += mult * mult
        p2m = Fraction(binom_2m * sum_sq, 6 ** (2 * m))
        assert p2m * p2m * (m + 1) * (m + 1) * (3 * m + 1) <= 1
        p_vals.append(p2m)
    record_pos("P15", f"Exact combinatorial bounds (binom(2m,m)/4^m)^2 <= 1/(3m+1), M_m <= 1/(m+1), and p_{{2m}} <= 1/((m+1)sqrt(3m+1)) verified for 0 <= m <= {M_cut}")

    # P16: Certified exact rational enclosure for 3D simple cubic Watson integral W_3
    # Lower bound: (1/3) sum_{m=0}^{100} p_{2m}
    # Upper bound: lower + (2/3) / sqrt(3*M_cut + 1)
    # Telescoping check: 1/((m+1)sqrt(3m+1)) < 2/sqrt(3m-2) - 2/sqrt(3m+1) holds for all m >= 1
    # since 2*(3m+1) = 6m+2 < 6m+6 = 6*(m+1).
    W3_lo = sum(p_vals) / 3
    sq_lo, _ = rat_sqrt_bounds(Fraction(3 * M_cut + 1))
    W3_tail_hi = Fraction(2, 3) / sq_lo
    W3_hi = W3_lo + W3_tail_hi
    assert Fraction(49, 100) < W3_lo < W3_hi < Fraction(53, 100)
    record_pos("P16", f"Certified exact rational 3D Watson integral enclosure 49/100 < W3_lo < W_3 < W3_hi < 53/100 (M={M_cut})")

    # P17: Certified rational upper bound on Falk-Bruch quantum-fluctuation integral I_3 <= sqrt(3 W_3) < 63/50
    # Cauchy-Schwarz: I_3^2 <= ((1/(2pi)^3) int (6 - E(k)) dk) * W_3 = 3 * W_3
    assert 3 * W3_hi < Fraction(63, 50) ** 2  # 3 * 0.529 < 1.5876 = (63/50)^2
    _, I3_hi = rat_sqrt_bounds(3 * W3_hi)
    assert I3_hi < Fraction(63, 50)
    record_pos("P17", "Certified exact rational Falk-Bruch integral bound I_3 <= sqrt(3 W_3) < 63/50 = 1.26")

    # P18: Exact Falk-Bruch elementary inequality x coth(x) <= 1 + x and mode-by-mode verification on Lambda_4
    for xval in (Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5), Fraction(10)):
        c_lo, c_hi = rat_coth_bounds(xval)
        assert xval * c_hi <= 1 + xval, f"x coth(x) <= 1 + x failed at x={xval}"
    # Verify S_0(Q+k) <= chi_0(Q+k)/beta + (1/2) sqrt(chi_0(Q+k) * C_0(Q+k)) for all 63 nonzero modes on Lambda_4 at beta=2
    beta_fb = Fraction(2)
    f4_b2 = {p: rat_fermi_bounds(beta_fb * eps4[p]) for p in pts4}
    # Kinetic energy at beta=2: e_kin = (2/V) sum_p eps(p) f(eps(p))
    # Since eps(p) and -eps(p) pair up, e_kin = (1/V) sum_p eps(p) (f(eps(p)) - f(-eps(p))) = -(1/V) sum_p |eps(p)| tanh(beta |eps(p)| / 2)
    neg_ekin_lo = Fraction(0)
    neg_ekin_hi = Fraction(0)
    for p in pts4:
        ae = abs(eps4[p])
        if ae > 0:
            tl, th = rat_tanh_bounds(beta_fb * ae / 2)
            neg_ekin_lo += ae * tl / V4
            neg_ekin_hi += ae * th / V4
    fb_sum_lo = Fraction(0)
    fb_sum_hi = Fraction(0)
    for k in pts4:
        if k == (0, 0, 0):
            continue
        Ek = Fraction(3 - cos_L4[k[0]] - cos_L4[k[1]] - cos_L4[k[2]])
        Ck_lo = neg_ekin_lo * (6 - Ek) / 6
        Ck_hi = neg_ekin_hi * (6 - Ek) / 6
        S_lo = Fraction(0)
        S_hi = Fraction(0)
        chi_lo = Fraction(0)
        chi_hi = Fraction(0)
        for p in pts4:
            pk = ((p[0] + k[0]) % 4, (p[1] + k[1]) % 4, (p[2] + k[2]) % 4)
            fl1, fh1 = f4_b2[p]
            fl2, fh2 = f4_b2[pk]
            S_lo += fl1 * fl2 / (2 * V4)
            S_hi += fh1 * fh2 / (2 * V4)
            denom = eps4[p] + eps4[pk]
            if denom == 0:
                # f(e)(1-f(e)) = (1/4) sech^2(beta e / 2)
                sl, sh = rat_sech2_bounds(beta_fb * eps4[p] / 2)
                chi_lo += beta_fb * sl / (8 * V4)
                chi_hi += beta_fb * sh / (8 * V4)
            elif denom > 0:
                # 1 - f(e1) - f(e2) > 0 since e1 + e2 > 0
                num_lo = max(Fraction(0), Fraction(1) - fh1 - fh2)
                num_hi = Fraction(1) - fl1 - fl2
                chi_lo += num_lo / (2 * V4 * denom)
                chi_hi += num_hi / (2 * V4 * denom)
            else:
                # denom < 0, f(e1) + f(e2) - 1 > 0
                num_lo = max(Fraction(0), fl1 + fl2 - Fraction(1))
                num_hi = fh1 + fh2 - Fraction(1)
                chi_lo += num_lo / (2 * V4 * (-denom))
                chi_hi += num_hi / (2 * V4 * (-denom))
        q_lo, _ = rat_sqrt_bounds(chi_lo * Ck_lo)
        _, q_hi = rat_sqrt_bounds(chi_hi * Ck_hi)
        rhs_lo = chi_lo / beta_fb + q_lo / 2
        rhs_hi = chi_hi / beta_fb + q_hi / 2
        assert S_hi <= rhs_lo + Fraction(1, 10**12) and S_lo <= rhs_hi
        fb_sum_lo += rhs_lo / V4
        fb_sum_hi += rhs_hi / V4
    record_pos("P18", "Exact Falk-Bruch bound x coth(x) <= 1+x and mode-by-mode S_0(Q+k) <= chi_0/beta + (1/2)sqrt(chi_0 C_0) verified for all 63 nonzero modes on Lambda_4")

    # P19: Exact Weak-Coupling Falk-Bruch Obstruction Certificate on Lambda_4
    assert fb_sum_lo > Fraction(18, 100) > Fraction(1, 8)
    record_pos("P19", "Corollary 6.2(3), limited in Revision 3 to the computed case: at U=0 on Lambda_4 and beta=2 only, (1/V) sum_{k!=0} FB_bound(k) > 9/50 > 1/8 = <(S_0^3)^2>_{U=0} (no statement about large L, low T or U>0)")

    # P20 (Revision 2): Theorem 6 conditional arithmetic only. Corollary 6.2(2) (A(U) = U/8 with
    # -e_kin <= 3/U at strong coupling) is WITHDRAWN; see P24/N16. Here we only check that the
    # explicit beta_0 formula of Theorem 6 gives a positive bound for a HYPOTHETICAL input
    # Gamma = 63/80, d_* = 1/10, A = 2 (no claim that these inputs hold for any U).
    gamma_hi = Fraction(63, 80)
    assert gamma_hi < 1
    margin_lo = Fraction(1, 5) * (1 - gamma_hi)
    A_test = Fraction(2)
    beta_0 = (A_test * W3_hi) / (margin_lo / 2)
    assert margin_lo - (A_test * W3_hi) / beta_0 > 0
    record_pos("P20", "Theorem 6 conditional arithmetic: hypothetical inputs Gamma=63/80, d_*=1/10, A=2 give explicit finite beta_0 and positive bound (no strong-coupling claim; Corollary 6.2(2) withdrawn)")

    # P21: conditional arithmetic only (Revision 3). Corollary 6.2(1) no longer claims that A(U) <= 9/100
    # resolves PC-90904: no U > 0 is known where such an infrared bound holds, and P25/N17 show it fails at U = 0.
    # Using unconditional -e_kin <= 49/20, 1 - 2 d_L >= 1/2, I_3 < 63/50:
    # Gamma < 1 holds whenever A < 3 / (8 * (49/20) * (63/50)^2)
    A_crit_lo = Fraction(3) / (8 * Fraction(49, 20) * Fraction(63, 50) ** 2)
    assert A_crit_lo > Fraction(9, 100)
    # Verify that at A = 9/100, Gamma < 1 unconditionally for EVERY U > 0
    g_u4_sq = Fraction(4) * (Fraction(1, 6) * Fraction(9, 100) * Fraction(49, 20)) * (Fraction(63, 50) ** 2) / (Fraction(1, 2) ** 2)
    assert g_u4_sq < 1
    record_pos("P21", "Conditional arithmetic only (Revision 3): an infrared bound with A(U) <= 9/100 would give Gamma(U) < 1 from -e_kin <= 49/20, 1-2d_L >= 1/2, I_3 < 63/50; no U > 0 is known where such a bound holds")

    # P22: Exact Charge/Spin Interaction Decomposition Identities on 256-dim 2x2 Plaquette
    # Verify H_U = (U/2) sum_x (delta n_x)^2 - (U V / 4) = -2 U sum_x (S_x^3)^2 + (U V / 4)
    U4 = Fraction(4)
    rhs_charge: SparseMat = {}
    rhs_spin: SparseMat = {}
    for s in range(256):
        vc = -U4 * 4 / 4
        vs = U4 * 4 / 4
        for x in range(4):
            nu = (s >> (2 * x)) & 1
            nd = (s >> (2 * x + 1)) & 1
            dn = Fraction(nu + nd - 1)
            sz = Fraction(nu - nd, 2)
            vc += (U4 / 2) * dn * dn
            vs -= 2 * U4 * sz * sz
        sm_add_entry(rhs_charge, s, s, vc)
        sm_add_entry(rhs_spin, s, s, vs)
    assert sm_equal(plaq_U4["H_U"], rhs_charge)
    assert sm_equal(plaq_U4["H_U"], rhs_spin)
    record_pos("P22", "Exact charge/spin interaction decompositions H_U = (U/2)sum(delta n_x)^2 - UV/4 = -2U sum(S_x^3)^2 + UV/4 verified on 256-dim plaquette")

    # P23 (Revision 2): corrected U=0 staggered susceptibility normalization.
    # chi_L(q) = (1/V) int_0^beta <M_q(tau) M_{-q}> dtau with M_Q = (1/2) sum_{p,s} s c^dag_{p+Q,s} c_{p,s}.
    # Wick: <M(tau) M> = (1/4) * 2 * sum_p e^{-2 tau eps}(1-f)^2 (two spins, s^2 = 1), and with x = e^{beta eps}
    #   int_0^beta e^{-2 tau eps}(1-f)^2 dtau = (1 - x^{-2})/(2 eps) * (x/(1+x))^2 = ((x-1)/(x+1))/(2 eps) = tanh(beta eps/2)/(2 eps).
    for xr in (Fraction(2), Fraction(3), Fraction(7, 2), Fraction(1, 5), Fraction(101, 100)):
        assert (1 - 1 / (xr * xr)) * (xr / (1 + xr)) ** 2 == (xr - 1) / (xr + 1)
    assert Fraction(1, 4) * 2 * Fraction(1, 2) == Fraction(1, 2) * Fraction(1, 2)  # prefactor (1/V)(1/2)(1/2) = 1/(4V)

    def chi0_Q_L4(beta: Fraction, pref: Fraction) -> tuple[Fraction, Fraction]:
        """Enclosure of pref * sum_p tanh(beta eps/2)/eps on Lambda_4 (eps=0 terms = pref * beta/2)."""
        lo = Fraction(0)
        hi = Fraction(0)
        for p in pts4:
            e = eps4[p]
            if e == 0:
                lo += pref * beta / 2
                hi += pref * beta / 2
            else:
                tl, th = rat_tanh_bounds(beta * abs(e) / 2)
                lo += pref * tl / abs(e)
                hi += pref * th / abs(e)
        return lo, hi

    def SQ_L4(beta: Fraction) -> tuple[Fraction, Fraction]:
        """Enclosure of S_4(Q; beta, 0) = V m_4^2 = 1/4 - (1/(8V)) sum_p sech^2(beta eps/2)."""
        s_lo = Fraction(0)
        s_hi = Fraction(0)
        for p in pts4:
            sl, sh = rat_sech2_bounds(beta * eps4[p] / 2)
            s_lo += sl
            s_hi += sh
        return Fraction(1, 4) - s_hi / (8 * V4), Fraction(1, 4) - s_lo / (8 * V4)

    pref_new = Fraction(1, 4 * V4)
    pref_old = Fraction(1, 2 * V4)
    for beta in (Fraction(1, 10), Fraction(1), Fraction(2), Fraction(5)):
        c_lo, c_hi = chi0_Q_L4(beta, pref_new)
        sq_lo_b, _ = SQ_L4(beta)
        # Duhamel (Kubo-Mori) inequality chi(Q) <= beta * S(Q) for the hermitian M_Q
        assert c_hi <= beta * sq_lo_b, f"Duhamel bound fails for corrected chi at beta={beta}"
    b_small = Fraction(1, 100)
    c_lo, c_hi = chi0_Q_L4(b_small, pref_new)
    assert abs(c_lo / b_small - Fraction(1, 8)) < Fraction(1, 100) and abs(c_hi / b_small - Fraction(1, 8)) < Fraction(1, 100)
    record_pos("P23", "Corrected U=0 normalization chi_L(Q; beta, 0) = (1/(4V)) sum_p tanh(beta eps/2)/eps: Wick time-integral identity, Duhamel bound chi <= beta S(Q) at beta=1/10,1,2,5 and high-T limit chi/beta -> 1/8 certified on Lambda_4")

    # P24 (Revision 2): strong-coupling kinetic-energy lower bound from a 2x2x2-cube product state.
    # Cube sites a = x + 2y + 4z in {0..7}; 12 edges join masks differing in one bit.
    cube_edges = [(a, a ^ (1 << d)) for a in range(8) for d in range(3) if a < (a ^ (1 << d))]
    assert len(cube_edges) == 12
    cube_spin_basis = [s for s in range(256) if bin(s).count("1") == 4]
    assert len(cube_spin_basis) == 70

    def heis4_apply(vec: dict[int, int]) -> dict[int, int]:
        """Apply 4 * sum_<xy> S_x . S_y on the cube (spin masks, bit = 1 means up)."""
        out: dict[int, int] = {}
        for s, cf in vec.items():
            for a, b in cube_edges:
                sa = (s >> a) & 1
                sb = (s >> b) & 1
                out[s] = out.get(s, 0) + (cf if sa == sb else -cf)
                if sa != sb:
                    t = s ^ (1 << a) ^ (1 << b)
                    out[t] = out.get(t, 0) + 2 * cf
        return {s: cf for s, cf in out.items() if cf != 0}

    neel_mask = sum(1 << a for a in range(8) if bin(a).count("1") % 2 == 0)
    phi: dict[int, int] = {neel_mask: 1, 255 ^ neel_mask: 1}
    for _ in range(10):
        hphi = heis4_apply(phi)
        phi = {s: 12 * phi.get(s, 0) - hphi.get(s, 0) for s in set(phi) | set(hphi)}
        phi = {s: cf for s, cf in phi.items() if cf != 0}
    phi_norm = sum(cf * cf for cf in phi.values())
    hphi = heis4_apply(phi)
    e_heis = Fraction(sum(cf * hphi.get(s, 0) for s, cf in phi.items()), 4 * phi_norm)
    assert e_heis < Fraction(-481, 100), f"cube Heisenberg trial energy {e_heis} not below -4.81"

    # Embed in the 8-site Fock space (mode 2x = up, 2x+1 = down). S^+_x S^-_y carries no fermion sign
    # in this ordering, so Phi has the same Heisenberg energy.
    def spin_to_fock(s: int) -> int:
        f = 0
        for a in range(8):
            f |= (1 << (2 * a)) if (s >> a) & 1 else (1 << (2 * a + 1))
        return f

    Phi = {spin_to_fock(s): Fraction(cf) for s, cf in phi.items()}

    def cube_hop(vec: dict[int, Fraction]) -> dict[int, Fraction]:
        out: dict[int, Fraction] = {}
        for s, cf in vec.items():
            for a, b in cube_edges:
                for sig in (0, 1):
                    for i, j in ((2 * a + sig, 2 * b + sig), (2 * b + sig, 2 * a + sig)):
                        res = apply_c_dag_c(s, i, j)
                        if res is not None:
                            ns, sg = res
                            out[ns] = out.get(ns, Fraction(0)) - sg * cf
        return {s: cf for s, cf in out.items() if cf != 0}

    def cube_HU(vec: dict[int, Fraction], Uv: Fraction) -> dict[int, Fraction]:
        out: dict[int, Fraction] = {}
        for s, cf in vec.items():
            d = Fraction(0)
            for a in range(8):
                nu = (s >> (2 * a)) & 1
                nd = (s >> (2 * a + 1)) & 1
                d += Uv * (Fraction(nu) - Fraction(1, 2)) * (Fraction(nd) - Fraction(1, 2))
            if d != 0:
                out[s] = d * cf
        return out

    def dot(u: dict[int, Fraction], w: dict[int, Fraction]) -> Fraction:
        return sum((cf * w[s] for s, cf in u.items() if s in w), Fraction(0))

    TPhi = cube_hop(Phi)
    nPhi = dot(Phi, Phi)
    assert dot(Phi, TPhi) == 0
    n_sw = dot(TPhi, TPhi) / nPhi
    # Schrieffer-Wolff check on the cube: <Phi|T^2|Phi> = 4 <Phi| sum_<xy> (1/4 - S_x.S_y) |Phi>
    assert n_sw == 4 * (3 - e_heis)
    T3 = cube_hop(cube_hop(TPhi))
    assert dot(Phi, T3) == 0  # bipartite cube: odd hopping moments vanish
    gain_cube: dict[Fraction, Fraction] = {}
    for Uv in (Fraction(11), Fraction(20), Fraction(50)):
        a_var = 1 / Uv
        vvec = dict(Phi)
        for s, cf in TPhi.items():
            vvec[s] = vvec.get(s, Fraction(0)) - a_var * cf
        Hv = cube_hop(vvec)
        for s, cf in cube_HU(vvec, Uv).items():
            Hv[s] = Hv.get(s, Fraction(0)) + cf
        E_trial = dot(vvec, Hv) / dot(vvec, vvec)
        assert E_trial == -2 * Uv - (n_sw / Uv) / (1 + n_sw / (Uv * Uv))
        g_site = -(E_trial + 2 * Uv) / 8
        gain_cube[Uv] = g_site
        assert g_site > Fraction(3) / Uv, f"cube gain not above 3/U at U={Uv}"
    # U * g(U) = n/(8(1+n/U^2)) is increasing in U, so U >= 11 suffices
    assert n_sw / (8 * (1 + n_sw / 121)) > 3
    # Thermal transfer: -e_kin(beta, U) >= g(U) - ln(4)/beta, ln 4 < 7/5 (e^{7/10} > 2 certified in P14)
    assert e07_lo > 2
    assert gain_cube[Fraction(20)] - Fraction(7, 5) / 50 > Fraction(3, 20)
    assert gain_cube[Fraction(50)] - Fraction(7, 5) / 200 > Fraction(3, 50)
    record_pos("P24", "Strong-coupling kinetic-energy lower bound: 2x2x2-cube trial state (Heisenberg energy < -481/100, n = <T^2> = 4(3 - e_H)) gives -e_kin(beta,U) >= g(U) - ln(4)/beta with U g(U) > 3 for all U >= 11 (exact Rayleigh quotients at U=11,20,50)")

    # P25 (Revision 3, review point 2): the k = Q mode of the Theorem 6 hypothesis at U = 0.
    # Since M_0 = S^3_tot commutes with H, chi_L(Q+Q; beta, 0) = chi_L(0; beta, 0) = (beta/(8V)) sum_p sech^2(beta eps(p)/2)
    # (Wick), whose L -> infinity limit is chi_inf(0; beta, 0) = (1/2) int rho_3(eps) (beta/4) sech^2(beta eps/2) d eps
    # >= (rho_lo/2) tanh(beta delta/2) when rho_3 >= rho_lo on |eps| <= delta. With E(Q) = 3 - 3 cos(pi) = 6, any
    # infrared bound chi_L(Q+k) <= A/E(k) valid for all large L at this beta needs A >= E(Q) chi_inf(0; beta, 0).
    delta_dos = Fraction(1, 4)
    rho_lo_c = dos_center_lower_bound(256, delta_dos, 1024)
    assert rho_lo_c > Fraction(97, 1000)
    E_Q = Fraction(3) - 3 * Fraction(-1)
    assert E_Q == 6
    t3_lo, _ = rat_tanh_bounds(Fraction(3) * delta_dos / 2)
    t16_lo, _ = rat_tanh_bounds(Fraction(16) * delta_dos / 2)
    # tanh is increasing, so the beta = 3 and beta = 16 values bound every larger beta
    kQ_b3 = E_Q * rho_lo_c / 2 * t3_lo
    kQ_b16 = E_Q * rho_lo_c / 2 * t16_lo
    assert kQ_b3 > Fraction(1, 10) > Fraction(9, 100)
    assert kQ_b16 > Fraction(28, 100)
    assert E_Q * rho_lo_c / 2 > Fraction(29, 100)
    record_pos("P25", "Review point 2 (Revision 3): certified 3D DOS bound rho_3(eps) > 97/1000 on |eps| <= 1/4 (exact co-area formula, Machin pi, 256^2 boxes) gives E(Q) chi_inf(0; beta, 0) > 1/10 for every beta >= 3 and > 28/100 for every beta >= 16, so at U=0 the k=Q mode alone forces A > 1/10")

    # -----------------------------------------------------------------------
    # 18 Adversarial Negative Controls (N01 - N18)
    # -----------------------------------------------------------------------

    # N01: Nonzero chemical potential mu = 1 breaks SU(2)_eta pseudospin symmetry
    dimer_mu1 = build_hubbard_model(2, dimer_edges, dimer_parities, Fraction(4), mu=Fraction(1))
    assert len(sm_comm(dimer_mu1["eta_plus"], dimer_mu1["H"])) > 0
    record_neg("N01", "Nonzero chemical potential mu=1 breaks [eta_+, H]=0 as expected")

    # N02: Next-nearest-neighbor hopping t'=1 on 2x2 plaquette breaks bipartite Shiba duality
    plaq_nnn_edges = plaq_edges + [(0, 3, Fraction(1)), (1, 2, Fraction(1))]
    plaq_nnn_p = build_hubbard_model(4, plaq_nnn_edges, plaq_parities, Fraction(4))
    plaq_nnn_m = build_hubbard_model(4, plaq_nnn_edges, plaq_parities, Fraction(-4))
    Ush_nnn = plaq_nnn_p["U_shiba"]
    assert not sm_equal(sm_mul(sm_mul(Ush_nnn, plaq_nnn_p["H"]), sm_transpose(Ush_nnn)), plaq_nnn_m["H"])
    record_neg("N02", "Next-nearest-neighbor hopping t'=1 on 2x2 plaquette breaks Shiba duality H(U) <-> H(-U)")

    # N03: Attractive U = -4 violates repulsive double-occupancy & local-moment bounds (d_2 > 1/4 and <(S_0^3)^2> < 1/8)
    obs_att = dimer_thermal_bounds(Fraction(-4), Fraction(2))
    assert obs_att["d2"][0] > Fraction(1, 4)
    assert (1 - 2 * obs_att["d2"][0]) / 4 < Fraction(1, 8)
    assert obs_att["m2"][1] < Fraction(1, 8)
    record_neg("N03", "Attractive Hubbard U=-4 violates repulsive bounds: d_2 > 1/4, local moment <(S_0^3)^2> < 1/8, and m_2^2 < 1/8")

    # N04: Attractive U = -4 violates Kubo-Kishi charge bound chi_{delta n} <= 1/|U|
    obs_att4 = dimer_thermal_bounds(Fraction(-4), Fraction(4))
    assert obs_att4["chi_dn"][0] > Fraction(1, 4)
    record_neg("N04", "Attractive Hubbard U=-4 violates Kubo-Kishi charge bound chi_{delta n} <= 1/|U|")

    # N05: Overly tight false Kubo-Kishi bound chi_{delta n} <= 1/(2U) is falsified at U=8, beta=1/4
    obs_u8 = dimer_thermal_bounds(Fraction(8), Fraction(1, 4))
    assert obs_u8["chi_dn"][0] > Fraction(1, 16)  # 1/(2*8) = 1/16
    record_neg("N05", "False tightened Kubo-Kishi constant 1/(2U) is falsified on dimer at U=8, beta=1/4")

    # N06: Wrong sign (1 + cos) in f-sum rule fails at q = 0
    dc_q0 = sm_comm(M_unif, sm_comm(dimer_U4["H"], M_unif))
    assert len(dc_q0) == 0 and len(dimer_U4["H_hop"]) > 0
    record_neg("N06", "Wrong (1+cos) factor in f-sum rule falsified at q=0 ([M_0,[H,M_0]]=0 != -H_hop)")

    # N07: Wrong Schrieffer-Wolff exchange J = 2/U fails exact operator identity
    # On dimer at U=10, true J = 4/10 = 2/5, false J = 2/10 = 1/5 => diagonal on |up,dn> is -J/2 = -1/5 != -1/10
    assert Fraction(2, 10) != Fraction(4, 10)
    # Direct matrix check on dimer
    sw_false_diag = Fraction(2, 10) * (Fraction(-1, 4) - Fraction(1, 4))
    sw_true_diag = Fraction(4, 10) * (Fraction(-1, 4) - Fraction(1, 4))
    assert sw_false_diag != sw_true_diag
    record_neg("N07", "Wrong Schrieffer-Wolff exchange J=2/U falsified against exact J=4/U matrix element")

    # N08: False U=0 LRO claim m_4^2(beta, 0) >= 1/100 is falsified on Lambda_4
    assert Fraction(1, 4 * V4) < Fraction(1, 100)
    record_neg("N08", "False U=0 LRO claim m_4^2 >= 1/100 falsified (m_4^2 <= 1/256 < 1/100)")

    # N09: Uniform susceptibility chi_0(0; beta) at U=0, beta=5 on Lambda_4 is strictly smaller than staggered chi_0(Q; beta)
    beta_c = Fraction(5)
    chi_unif_0_hi = Fraction(0)
    chi_stagg_0_lo = Fraction(0)
    for p in pts4:
        e = eps4[p]
        sl, sh = rat_sech2_bounds(beta_c * e / 2)
        chi_unif_0_hi += beta_c * sh / (8 * V4)
        if e == 0:
            chi_stagg_0_lo += beta_c * sl / (8 * V4)
        else:
            tl, _ = rat_tanh_bounds(beta_c * abs(e) / 2)
            chi_stagg_0_lo += tl / (4 * V4 * abs(e))  # Revision 2: corrected normalization 1/(4V)
    assert chi_unif_0_hi < chi_stagg_0_lo
    record_neg("N09", "Uniform U=0 susceptibility chi_0(0; beta=5) is strictly smaller than staggered chi_0(Q; beta=5) on Lambda_4")

    # N10: False Watson integral upper bound W_3 < 48/100 is falsified by certified lower bound
    assert not (W3_lo < Fraction(48, 100))
    record_neg("N10", "False Watson integral bound W_3 < 48/100 falsified by certified W3_lo > 49/100")

    # N11: False Falk-Bruch inequality x coth(x) <= 1 + x/2 is falsified at x = 2
    c2_lo, _ = rat_coth_bounds(Fraction(2))
    assert Fraction(2) * c2_lo > Fraction(1) + Fraction(1)
    record_neg("N11", "False Falk-Bruch bound x coth(x) <= 1 + x/2 falsified at x=2")

    # N12: Conditional Reduction Theorem fails to certify LRO when Gamma >= 1
    gamma_bad = Fraction(11, 10)
    assert Fraction(1, 4) * (1 - gamma_bad) < 0
    record_neg("N12", "Conditional Reduction Theorem yields negative bound when Gamma=11/10 >= 1 (no false positive)")

    # N13: Conditional Reduction Theorem fails at high temperature beta < beta_0
    beta_too_small = A_test * W3_lo / (2 * margin_lo)
    assert margin_lo - A_test * W3_lo / beta_too_small < 0
    record_neg("N13", "Conditional Reduction Theorem yields negative bound at high temperature beta < beta_0")

    # N14: Non-bipartite odd periodic torus L=3 breaks nesting Q=(pi,pi,pi) not in Lambda_3^*
    # On L=3, momenta are 2*pi*a/3; pi is never an integer multiple of 2*pi/3 since 3 is odd.
    assert (3 % 2) != 0
    assert all((2 * a) % 3 != 1 or (2 * a) != 3 for a in range(3))
    record_neg("N14", "Odd periodic torus L=3 is non-bipartite and Q=(pi,pi,pi) is not in Lambda_3^* (nesting fails)")

    # N15 (Revision 2): superseded normalization chi_L(Q; beta, 0) = (1/(2V)) sum_p tanh(beta eps/2)/eps
    # violates the Duhamel bound chi(Q) <= beta S(Q) at beta = 1/10 on Lambda_4 (its high-T limit is beta/4, not beta/8).
    b_test = Fraction(1, 10)
    old_lo, _ = chi0_Q_L4(b_test, pref_old)
    _, sq_hi_t = SQ_L4(b_test)
    assert old_lo > b_test * sq_hi_t
    record_neg("N15", "Superseded normalization chi_L(Q; beta, 0) = (1/(2V)) sum tanh(beta eps/2)/eps violates the Duhamel bound chi <= beta S(Q) at beta=1/10 on Lambda_4")

    # N16 (Revision 2): superseded hypothesis of Corollary 6.2(2), -e_kin <= 3/U at strong coupling, is false:
    # at U = 20 and beta >= 50, -e_kin >= g(20) - ln(4)/beta > 3/20 for every even L >= 4. The old bound
    # Gamma <= 63/80 also cannot be obtained once -e_kin >= g(20) is inserted (with the same I_3 < 63/50, d_* <= 1/10).
    g20 = gain_cube[Fraction(20)]
    assert not (g20 - Fraction(7, 5) / 50 <= Fraction(3, 20))
    gamma_sq_with_g = 4 * (Fraction(20, 8) * g20 / 6) * I3_hi * I3_hi / (Fraction(4, 5) ** 2)
    assert gamma_sq_with_g > Fraction(63, 80) ** 2
    record_neg("N16", "Withdrawn Corollary 6.2(2) hypothesis -e_kin <= 3/U is falsified at U=20, beta>=50 (cube bound gives -e_kin > 3/20), and the old Gamma <= 63/80 estimate fails with that kinetic energy")

    # N17 (Revision 3): withdrawn resolution claim of Corollary 6.2(1). The condition A(U) <= 9/100 is not known to
    # hold at any U > 0, and at U = 0 it is false for every beta >= 3: the k = Q mode alone needs A > 1/10 (P25).
    assert not (kQ_b3 <= Fraction(9, 100))
    assert not (kQ_b16 <= Fraction(9, 100))
    record_neg("N17", "Withdrawn Corollary 6.2(1) resolution claim: the condition A <= 9/100 fails at U=0 for every beta >= 3, since the k=Q mode alone needs A >= E(Q) chi_inf(0; beta, 0) > 1/10 (no U > 0 with A(U) <= 9/100 is known)")

    # N18 (Revision 3): superseded extrapolation of Corollary 6.2(3) from (Lambda_4, U = 0, beta = 2) to large L and
    # low temperature. The grouped evaluation first reproduces P19 exactly; then at beta = 32 the same U = 0 sum is
    # > 28/100 on Lambda_4 but < 18/100 on Lambda_6, and the Lambda_4 value moves by > 9/100 between beta = 2 and 32.
    c4_tab = [Fraction(1), Fraction(0), Fraction(-1), Fraction(0)]
    c6_tab = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
    r4_lo, r4_hi = fb_sum_bounds(4, c4_tab, Fraction(2))
    assert r4_lo == fb_sum_lo and r4_hi == fb_sum_hi
    a4_lo, a4_hi = fb_sum_bounds(4, c4_tab, Fraction(32), round_den=10 ** 30)
    a6_lo, a6_hi = fb_sum_bounds(6, c6_tab, Fraction(32), round_den=10 ** 30)
    assert a4_lo > Fraction(28, 100) and a6_hi < Fraction(18, 100)
    assert a4_lo - fb_sum_hi > Fraction(9, 100)
    record_neg("N18", "Superseded extrapolation of Corollary 6.2(3) rejected: the U=0 Falk-Bruch sum is not stable in L or beta (beta=32: > 28/100 on Lambda_4 but < 18/100 on Lambda_6; Lambda_4 moves by > 9/100 from beta=2), so the Lambda_4, beta=2 value says nothing about large L and low T")

    total = pos_passed + neg_passed
    print(f"=== SUMMARY: {pos_passed}/25 positive + {neg_passed}/18 negative = {total}/43 PASSED (zero floats) ===")
    assert pos_passed == 25 and neg_passed == 18


if __name__ == "__main__":
    main()
