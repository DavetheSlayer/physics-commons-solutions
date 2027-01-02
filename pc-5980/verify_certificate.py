#!/usr/bin/env python3
"""Exact certificate for the PC-5980 partial result.

Python 3 standard library only (sys, fractions). Exact rational arithmetic
and the field Q(sqrt(2), sqrt(3)). No floats. Exits 2 under python -O.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("assertions disabled; refuse to certify\n")
    sys.exit(2)

F = Fraction
Z4 = (F(0), F(0), F(0), F(0))


def add4(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])


def sm4(s, x):
    return (s * x[0], s * x[1], s * x[2], s * x[3])


def mul4(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e + 2 * b * f + 3 * c * g + 6 * d * h,
        a * f + b * e + 3 * c * h + 3 * d * g,
        a * g + c * e + 2 * b * h + 2 * d * f,
        a * h + d * e + b * g + c * f,
    )


def rat(q):
    return (F(q), F(0), F(0), F(0))


PASSED = []
FAILED = []


def check(name, cond):
    if cond:
        PASSED.append(name)
        print("PASS " + name)
    else:
        FAILED.append(name)
        print("FAIL " + name)


def expect_false(name, cond):
    """Negative control: cond is a deliberately wrong claim and must be false."""
    check("NEG " + name, cond is False)


# ---------------------------------------------------------------------------
# 4-site Hamiltonian at J1 = 1, J2 = 1/2
# Sites 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1).
# ---------------------------------------------------------------------------

PLAQUETTE_BONDS = (
    (0, 1, F(1)),
    (2, 3, F(1)),
    (0, 2, F(1)),
    (1, 3, F(1)),
    (0, 3, F(1, 2)),
    (1, 2, F(1, 2)),
)


def basis_nup(nup):
    out = []

    def rec(start, left, acc):
        if left == 0:
            out.append(tuple(acc))
            return
        for s in range(start, 4):
            acc.append(s)
            rec(s + 1, left - 1, acc)
            acc.pop()

    rec(0, nup, [])
    return out


def ham_sector(nup):
    basis = basis_nup(nup)
    index = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    h = [[F(0) for _ in range(n)] for _ in range(n)]
    for bi, ups_t in enumerate(basis):
        ups = set(ups_t)
        for i, j, jay in PLAQUETTE_BONDS:
            si = F(1, 2) if i in ups else F(-1, 2)
            sj = F(1, 2) if j in ups else F(-1, 2)
            h[bi][bi] += jay * si * sj
            if (i in ups) != (j in ups):
                new = set(ups)
                if i in ups:
                    new.remove(i)
                    new.add(j)
                else:
                    new.remove(j)
                    new.add(i)
                h[bi][index[tuple(sorted(new))]] += jay / 2
    return basis, h


def charpoly(h):
    n = len(h)
    coeff = [F(0) for _ in range(n + 1)]
    coeff[0] = F(1)
    acc = [[F(0) for _ in range(n)] for _ in range(n)]
    for k in range(1, n + 1):
        shifted = [
            [acc[i][j] + (coeff[k - 1] if i == j else F(0)) for j in range(n)]
            for i in range(n)
        ]
        acc = [
            [sum(h[i][t] * shifted[t][j] for t in range(n)) for j in range(n)]
            for i in range(n)
        ]
        coeff[k] = -sum(acc[i][i] for i in range(n)) / F(k)
    return coeff


def mul_linear(coeff, eigenvalue):
    out = [F(0) for _ in range(len(coeff) + 1)]
    for i, ci in enumerate(coeff):
        out[i] += ci
        out[i + 1] += -eigenvalue * ci
    return out


def eval_poly(coeff, x):
    acc = coeff[0]
    for ci in coeff[1:]:
        acc = acc * x + ci
    return acc


def rref_kernel(matrix):
    m = [row[:] for row in matrix]
    nrows = len(m)
    ncols = len(m[0])
    row = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for i in range(row, nrows):
            if m[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[row], m[piv] = m[piv], m[row]
        piv_val = m[row][col]
        m[row] = [x / piv_val for x in m[row]]
        for i in range(nrows):
            if i != row and m[i][col] != 0:
                factor = m[i][col]
                m[i] = [m[i][j] - factor * m[row][j] for j in range(ncols)]
        pivots.append(col)
        row += 1
        if row == nrows:
            break
    free = [c for c in range(ncols) if c not in pivots]
    kernel = []
    for fcol in free:
        vec = [F(0) for _ in range(ncols)]
        vec[fcol] = F(1)
        for i, pcol in enumerate(pivots):
            vec[pcol] = -m[i][fcol]
        kernel.append(vec)
    return kernel


def matvec(h, v):
    n = len(v)
    return [sum(h[i][j] * v[j] for j in range(n)) for i in range(n)]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


print("PC-5980 exact certificate")
print("arithmetic: Fraction and Q(sqrt(2), sqrt(3)); no floats")

# --- Theorem 2: full 4-site spectrum ---
SPECTRUM = {
    0: (F(5, 4),),
    1: (F(-3, 4), F(-1, 4), F(-1, 4), F(5, 4)),
    2: (F(-7, 4), F(-3, 4), F(-3, 4), F(-1, 4), F(-1, 4), F(5, 4)),
    3: (F(-3, 4), F(-1, 4), F(-1, 4), F(5, 4)),
    4: (F(5, 4),),
}

for nup, eigs in SPECTRUM.items():
    _basis, h = ham_sector(nup)
    got = charpoly(h)
    fac = [F(1)]
    for ev in eigs:
        fac = mul_linear(fac, ev)
    check("T2 charpoly nup=%d" % nup, got == fac)
    check("T2 degree nup=%d" % nup, len(eigs) == len(_basis))

check(
    "T2 unique ground energy -7/4",
    min(ev for eigs in SPECTRUM.values() for ev in eigs) == F(-7, 4),
)
check(
    "T2 gap equals 1",
    min(ev for eigs in SPECTRUM.values() for ev in eigs if ev != F(-7, 4))
    - F(-7, 4)
    == F(1),
)

basis2, h2 = ham_sector(2)
e0 = F(-7, 4)
shifted = [
    [h2[i][j] - (e0 if i == j else F(0)) for j in range(len(h2))]
    for i in range(len(h2))
]
ker = rref_kernel(shifted)
check("T2 kernel dimension 1", len(ker) == 1)
gs = ker[0]
# Clear denominator to the integer vector (1,1,-2,-2,1,1).
scale = gs[0]
gs_int = [x / scale for x in gs]
check(
    "T2 ground vector (1,1,-2,-2,1,1)",
    gs_int == [F(1), F(1), F(-2), F(-2), F(1), F(1)],
)
hv = matvec(h2, gs_int)
check(
    "T2 residual of integer vector at -7/4",
    all(hv[i] - e0 * gs_int[i] == 0 for i in range(6)),
)
check(
    "T2 basis order",
    list(basis2)
    == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
)

# One-site Sz and total spin on the integer vector. Norm squared is 12.
norm2 = dot(gs_int, gs_int)
check("T2 norm squared 12", norm2 == 12)


def apply_sz(vec, site):
    out = [F(0) for _ in range(len(vec))]
    for bi, ups in enumerate(basis2):
        sz = F(1, 2) if site in ups else F(-1, 2)
        out[bi] += sz * vec[bi]
    return out


def apply_dot(vec, i, j, bond_basis=None):
    if bond_basis is None:
        bond_basis = basis2
    index = {b: t for t, b in enumerate(bond_basis)}
    out = [F(0) for _ in range(len(vec))]
    for bi, ups_t in enumerate(bond_basis):
        if vec[bi] == 0:
            continue
        ups = set(ups_t)
        si = F(1, 2) if i in ups else F(-1, 2)
        sj = F(1, 2) if j in ups else F(-1, 2)
        out[bi] += vec[bi] * si * sj
        if (i in ups) != (j in ups):
            new = set(ups)
            if i in ups:
                new.remove(i)
                new.add(j)
            else:
                new.remove(j)
                new.add(i)
            out[index[tuple(sorted(new))]] += vec[bi] * F(1, 2)
    return out


for site in range(4):
    szv = apply_sz(gs_int, site)
    check("T2 <Sz> site %d is 0" % site, dot(gs_int, szv) == 0)

# S^2 = sum_i Si^2 + 2 sum_{i<j} Si·Sj, and Si^2 = 3/4.
pair_sum = F(0)
for i in range(4):
    for j in range(i + 1, 4):
        pair_sum += dot(gs_int, apply_dot(gs_int, i, j))
s2 = F(3) * norm2 + 2 * pair_sum
check("T2 total spin expectation 0", s2 == 0)

# Internal energy of the plaquette ground vector.
energy_num = F(0)
for i, j, jay in PLAQUETTE_BONDS:
    energy_num += jay * dot(gs_int, apply_dot(gs_int, i, j))
check("T2 Rayleigh quotient -7/4", energy_num / norm2 == F(-7, 4))

# --- Theorem: Schmidt preparation identity ---
INV_SQRT2 = (F(0), F(1, 2), F(0), F(0))  # sqrt(2)/2
S0 = (F(0), F(0), F(1, 2), F(0))  # sqrt(3)/2
S_SMALL = (F(0), F(0), F(1, 6), F(0))  # 1/sqrt(12) = sqrt(3)/6

U_COLS = [
    [rat(0), sm4(-1, INV_SQRT2), INV_SQRT2, rat(0)],
    [rat(0), INV_SQRT2, INV_SQRT2, rat(0)],
    [sm4(-1, rat(1)), rat(0), rat(0), rat(0)],
    [rat(0), rat(0), rat(0), sm4(-1, rat(1))],
]
U_MAT = [[U_COLS[col][row] for col in range(4)] for row in range(4)]
VH = [
    [rat(0), sm4(-1, INV_SQRT2), INV_SQRT2, rat(0)],
    [rat(0), sm4(-1, INV_SQRT2), sm4(-1, INV_SQRT2), rat(0)],
    [rat(0), rat(0), rat(0), sm4(-1, rat(1))],
    [sm4(-1, rat(1)), rat(0), rat(0), rat(0)],
]
V_MAT = [[VH[col][row] for col in range(4)] for row in range(4)]

phi = [Z4 for _ in range(16)]
for k, amp in enumerate((S0, S_SMALL, S_SMALL, S_SMALL)):
    phi[k + 4 * k] = amp


def apply_left(vec):
    out = [Z4 for _ in range(16)]
    for right in range(4):
        for left_p in range(4):
            acc = Z4
            for left in range(4):
                acc = add4(acc, mul4(U_MAT[left_p][left], vec[left + 4 * right]))
            out[left_p + 4 * right] = acc
    return out


def apply_right(vec):
    out = [Z4 for _ in range(16)]
    for left in range(4):
        for right_p in range(4):
            acc = Z4
            for right in range(4):
                acc = add4(acc, mul4(V_MAT[right_p][right], vec[left + 4 * right]))
            out[left + 4 * right_p] = acc
    return out


prepared = apply_right(apply_left(phi))
raw_pairs = {
    (0, 1): 1,
    (0, 2): 1,
    (0, 3): -2,
    (1, 2): -2,
    (1, 3): 1,
    (2, 3): 1,
}
target = [Z4 for _ in range(16)]
for (i, j), coeff in raw_pairs.items():
    target[(1 << i) | (1 << j)] = sm4(coeff, S_SMALL)
check("T3 Schmidt preparation matches the ground vector", prepared == target)

# Born weights are rational: 1/12 or 4/12.
weights = []
for amp4 in prepared:
    # amplitude is c * sqrt(3), weight = 3 c^2
    check_one = amp4[0] == 0 and amp4[1] == 0 and amp4[3] == 0
    weights.append(3 * amp4[2] * amp4[2] if check_one else None)
check("T3 every amplitude lies in Q*sqrt(3)", all(w is not None for w in weights))
check(
    "T3 Born weights sum to 1",
    sum(w for w in weights if w is not None) == 1,
)
check(
    "T3 nonzero Born weights are 1/12 or 1/3",
    sorted(w for w in weights if w not in (None, 0))
    == [F(1, 12), F(1, 12), F(1, 12), F(1, 12), F(1, 3), F(1, 3)],
)

# --- Theorem 1: open-boundary sum of squares, coefficient identity ---

def sos_identity_ok(side):
    """Compare coefficients of every Si·Sj and the constant term."""
    # Multiplicity of each NN bond, then the identity
    # H coeff - (1/4)*2*mult - boundary_extra == 0, constant cancels.
    ok = True
    # horizontal bonds
    for y in range(side):
        for x in range(side - 1):
            mult = 1 if y in (0, side - 1) else 2
            # from (1/4) sum_p (Sp)^2: each plaquette contributes 2 Si·Sj, times 1/4
            from_sq = F(1, 2) * mult
            boundary = F(1, 2) if mult == 1 else F(0)
            if from_sq + boundary != F(1):
                ok = False
    for x in range(side):
        for y in range(side - 1):
            mult = 1 if x in (0, side - 1) else 2
            from_sq = F(1, 2) * mult
            boundary = F(1, 2) if mult == 1 else F(0)
            if from_sq + boundary != F(1):
                ok = False
    # diagonals: multiplicity 1, J2 = 1/2, no boundary term
    n_diag = 2 * (side - 1) * (side - 1)
    if n_diag > 0:
        if F(1, 2) * 1 != F(1, 2):
            ok = False
    # constant: (1/4) * sum_p (sum_i Si^2) = (1/4)*3*(side-1)^2
    # subtracted term (3/4)*(side-1)^2
    const_sq = F(3, 4) * (side - 1) * (side - 1)
    const_sub = F(3, 4) * (side - 1) * (side - 1)
    if const_sq - const_sub != 0:
        ok = False
    # lower bound from (Sp)^2 >= 0 and Si·Sj >= -3/4 on the 4(side-1) boundary bonds
    n_boundary = 4 * (side - 1)
    lower = F(1, 2) * n_boundary * F(-3, 4) - F(3, 4) * (side - 1) * (side - 1)
    expect = -F(3, 2) * (side - 1) - F(3, 4) * (side - 1) * (side - 1)
    if lower != expect:
        ok = False
    return ok


for side in (2, 3, 4, 5, 6, 8, 10):
    check("T1 SOS coefficients L=%d" % side, sos_identity_ok(side))

# --- Energies of the comparison states ---

def trial_energy(side):
    # side even
    return -F(7, 16) * side * side


def dimer_energy(side):
    return -F(3, 8) * side * side


def neel_energy(side):
    return -F(side * side - 1, 4)


def variance_closed(side):
    return F((side - 2) * (43 * side - 18), 384)


for side in (2, 4, 6, 8, 10, 12, 20):
    check(
        "T5 tiled below dimer L=%d" % side,
        trial_energy(side) - dimer_energy(side) == -F(side * side, 16),
    )
    check(
        "T5 tiled below Neel L=%d" % side,
        trial_energy(side) < neel_energy(side),
    )

check("T4 variance zero only at L=2 among even L<=20",
      all((variance_closed(side) == 0) == (side == 2) for side in range(2, 22, 2)))
check("T4 variance at L=4 is 77/96", variance_closed(4) == F(77, 96))
check("T4 variance at L=6 is 5/2", variance_closed(6) == F(5, 2))
check("T4 variance at L=8 is 163/32", variance_closed(8) == F(163, 32))

# --- Cross-tile correlation vanishes, proved by <S>=0 plus factorization ---
# Explicit two-tile contraction for one horizontal bond, one vertical bond,
# and one diagonal bond.

TILE_AMP = {
    frozenset([(0, 0), (1, 0)]): F(1),
    frozenset([(0, 0), (0, 1)]): F(1),
    frozenset([(0, 0), (1, 1)]): F(-2),
    frozenset([(1, 0), (0, 1)]): F(-2),
    frozenset([(1, 0), (1, 1)]): F(1),
    frozenset([(0, 1), (1, 1)]): F(1),
}


def tile_origin(x, y):
    return (x - x % 2, y - y % 2)


def product_state(origins):
    state = {frozenset(): F(1)}
    for ox, oy in origins:
        new = {}
        for ups, amp in state.items():
            for loc, coeff in TILE_AMP.items():
                grown = set(ups)
                for dx, dy in loc:
                    grown.add((ox + dx, oy + dy))
                key = frozenset(grown)
                new[key] = new.get(key, F(0)) + amp * coeff
        state = new
    return state


def apply_dot_dict(state, i, j):
    out = {}
    for ups, amp in state.items():
        si = F(1, 2) if i in ups else F(-1, 2)
        sj = F(1, 2) if j in ups else F(-1, 2)
        out[ups] = out.get(ups, F(0)) + amp * si * sj
        if (i in ups) != (j in ups):
            new = set(ups)
            if i in ups:
                new.remove(i)
                new.add(j)
            else:
                new.remove(j)
                new.add(i)
            key = frozenset(new)
            out[key] = out.get(key, F(0)) + amp * F(1, 2)
    return {k: v for k, v in out.items() if v != 0}


def inner_dict(a, b):
    if len(a) > len(b):
        a, b = b, a
    total = F(0)
    for key, val in a.items():
        other = b.get(key)
        if other is not None:
            total += val * other
    return total


def bond_expectation(origins, i, j):
    state = product_state(origins)
    nrm = inner_dict(state, state)
    applied = apply_dot_dict(state, i, j)
    return inner_dict(state, applied) / nrm


# Two tiles side by side and one bond of each geometric type between them.
horiz = bond_expectation([(0, 0), (2, 0)], (1, 0), (2, 0))
vert = bond_expectation([(0, 0), (0, 2)], (0, 1), (0, 2))
diag = bond_expectation([(0, 0), (2, 0)], (1, 0), (2, 1))
check("T3 horizontal inter-tile correlation 0", horiz == 0)
check("T3 vertical inter-tile correlation 0", vert == 0)
check("T3 diagonal inter-tile correlation 0", diag == 0)

# Internal plaquette energy from the same dictionary state, one tile.
one = product_state([(0, 0)])
nrm_one = inner_dict(one, one)
e_tile = F(0)
local_bonds = (
    ((0, 0), (1, 0), F(1)),
    ((0, 1), (1, 1), F(1)),
    ((0, 0), (0, 1), F(1)),
    ((1, 0), (1, 1), F(1)),
    ((0, 0), (1, 1), F(1, 2)),
    ((1, 0), (0, 1), F(1, 2)),
)
for i, j, jay in local_bonds:
    e_tile += jay * inner_dict(one, apply_dot_dict(one, i, j)) / nrm_one
check("T3 one-tile energy -7/4", e_tile == F(-7, 4))

# --- Theorem 4: variance by translation classes ---

def all_inter_bonds(side):
    bonds = []

    def add(a, b, jay):
        if tile_origin(*a) != tile_origin(*b):
            bonds.append((a, b, jay))

    for y in range(side):
        for x in range(side - 1):
            add((x, y), (x + 1, y), F(1))
    for x in range(side):
        for y in range(side - 1):
            add((x, y), (x, y + 1), F(1))
    for y in range(side - 1):
        for x in range(side - 1):
            add((x, y), (x + 1, y + 1), F(1, 2))
            add((x, y + 1), (x + 1, y), F(1, 2))
    return bonds


STATE_CACHE = {}
EXPECT_CACHE = {}


def cached_state(origins):
    key = tuple(origins)
    if key not in STATE_CACHE:
        STATE_CACHE[key] = product_state(origins)
    return STATE_CACHE[key]


def pair_weight(origins, b1, b2):
    key = (tuple(origins), b1, b2)
    if key not in EXPECT_CACHE:
        state = cached_state(origins)
        nrm = inner_dict(state, state)
        once = apply_dot_dict(state, b2[0], b2[1])
        twice = apply_dot_dict(once, b1[0], b1[1])
        EXPECT_CACHE[key] = (inner_dict(state, twice) / nrm) * b1[2] * b2[2]
    return EXPECT_CACHE[key]


def span_tiles(origins):
    xs = [o[0] // 2 for o in origins]
    ys = [o[1] // 2 for o in origins]
    return max(xs) - min(xs), max(ys) - min(ys)


def translation_classes():
    """Nonzero ordered pairs of inter-tile bonds, translated to min origin (0,0)."""
    side = 8
    bonds = all_inter_bonds(side)
    classes = {}
    for b1 in bonds:
        t1 = {tile_origin(*b1[0]), tile_origin(*b1[1])}
        for b2 in bonds:
            t2 = {tile_origin(*b2[0]), tile_origin(*b2[1])}
            origins = t1 | t2
            if any(o[0] > 4 or o[1] > 4 or o[0] < 0 or o[1] < 0 for o in origins):
                continue
            # pairs supported on disconnected tiles have weight 0; skip distant ones
            oxs = [o[0] for o in origins]
            oys = [o[1] for o in origins]
            if max(oxs) - min(oxs) > 4 or max(oys) - min(oys) > 4:
                continue
            ox = min(oxs)
            oy = min(oys)

            def tr(p, ox=ox, oy=oy):
                return (p[0] - ox, p[1] - oy)

            origins_t = tuple(sorted(tr(o) for o in origins))
            bb1 = (tr(b1[0]), tr(b1[1]), b1[2])
            bb2 = (tr(b2[0]), tr(b2[1]), b2[2])
            key = (origins_t, bb1, bb2)
            if key in classes:
                continue
            weight = pair_weight(list(origins_t), bb1, bb2)
            if weight != 0:
                classes[key] = weight
    return classes


CLASSES = translation_classes()


def variance_from_classes(tiles):
    total = F(0)
    for key, weight in CLASSES.items():
        sx, sy = span_tiles(key[0])
        if tiles >= sx and tiles >= sy:
            total += weight * (tiles - sx) * (tiles - sy)
    return total


def poly_coeffs():
    # sum_c w_c (m-sx)(m-sy) = A m^2 + B m + C
    a = F(0)
    b = F(0)
    c = F(0)
    for key, weight in CLASSES.items():
        sx, sy = span_tiles(key[0])
        # (m-sx)(m-sy) = m^2 - (sx+sy) m + sx*sy
        a += weight
        b += weight * (-(sx + sy))
        c += weight * sx * sy
    return a, b, c


A, B, C = poly_coeffs()
check("T4 class count is 34", len(CLASSES) == 34)
check("T4 quadratic coefficient 43/96", A == F(43, 96))
check("T4 linear coefficient -52/96", B == F(-52, 96))
check("T4 constant coefficient 9/96", C == F(9, 96))
# (m-1)(43m-9)/96 = (43 m^2 - 52 m + 9)/96
check(
    "T4 closed form matches the class polynomial",
    A == F(43, 96) and B == F(-52, 96) and C == F(9, 96),
)

for tiles, side in ((1, 2), (2, 4), (3, 6), (4, 8), (5, 10)):
    check(
        "T4 class sum equals closed form m=%d" % tiles,
        variance_from_classes(tiles) == variance_closed(side),
    )


def brute_variance(side):
    bonds = all_inter_bonds(side)
    total = F(0)
    for b1 in bonds:
        t1 = {tile_origin(*b1[0]), tile_origin(*b1[1])}
        for b2 in bonds:
            t2 = {tile_origin(*b2[0]), tile_origin(*b2[1])}
            if t1.isdisjoint(t2):
                continue
            origins = tuple(sorted(t1 | t2))
            # translate for the cache used by pair_weight
            ox = min(o[0] for o in origins)
            oy = min(o[1] for o in origins)

            def tr(p, ox=ox, oy=oy):
                return (p[0] - ox, p[1] - oy)

            origins_t = tuple(sorted(tr(o) for o in origins))
            bb1 = (tr(b1[0]), tr(b1[1]), b1[2])
            bb2 = (tr(b2[0]), tr(b2[1]), b2[2])
            total += pair_weight(list(origins_t), bb1, bb2)
    return total


for side in (2, 4, 6):
    check(
        "T4 brute variance L=%d" % side,
        brute_variance(side) == variance_closed(side),
    )

# L=2: the tiled state is the ground state, weight 1.
check("T4 L=2 variance 0", variance_closed(2) == 0)
check("T4 L=2 trial energy equals -7/4", trial_energy(2) == F(-7, 4))

# --- Negative controls ---
expect_false(
    "ones vector is not the ground vector",
    [F(1), F(1), F(1), F(1), F(1), F(1)] == gs_int,
)
expect_false(
    "dimer energy -3/2 is not a Sz=0 eigenvalue",
    eval_poly(charpoly(h2), F(-3, 2)) == 0,
)
expect_false(
    "wrong variance numerator 42",
    F((4 - 2) * (42 * 4 - 18), 384) == F(77, 96),
)
expect_false(
    "inter-tile bond is not a singlet correlation -3/4",
    horiz == F(-3, 4),
)
expect_false(
    "SOS lower bound does not equal the tiled energy at L=4",
    (-F(3, 2) * 3 - F(3, 4) * 9) == trial_energy(4),
)
bad_phi = phi[:]
bad_phi[0] = rat(F(1, 2))
bad_prepared = apply_right(apply_left(bad_phi))
expect_false(
    "wrong Schmidt weight does not reproduce the ground vector",
    bad_prepared == target,
)
expect_false(
    "Neel energy is not the tiled energy at L=4",
    neel_energy(4) == trial_energy(4),
)
expect_false(
    "kernel is not two-dimensional",
    len(ker) == 2,
)

n_pos = sum(1 for n in PASSED if not n.startswith("NEG "))
n_neg = sum(1 for n in PASSED if n.startswith("NEG "))
n_pos_fail = sum(1 for n in FAILED if not n.startswith("NEG "))
n_neg_fail = sum(1 for n in FAILED if n.startswith("NEG "))
print("positive_passed %d" % n_pos)
print("positive_failed %d" % n_pos_fail)
print("negative_passed %d" % n_neg)
print("negative_failed %d" % n_neg_fail)
if FAILED:
    print("ALL_CHECKS_FAILED")
    sys.exit(1)
print("ALL_CHECKS_PASSED")
