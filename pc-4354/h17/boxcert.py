"""Exact (stdlib-only) Collatz-Wielandt certificates for hard-core boson box energies.

K_B = sum over internal bonds b={x,y} of the l x l open box of
      k_b = n_x + n_y - (hop of one particle across b to a vacant site).
On k-particle configurations K_B is a symmetric matrix with non-positive off-diagonal
entries (-1 per allowed move) and diagonal sum_i deg_B(x_i).  For ANY entrywise positive
vector v, lambda_min(K_B) >= min_i (K_B v)_i / v_i  (Collatz-Wielandt applied to cI - K_B).
The candidate v (D4-orbit representatives, 32-bit integers) is untrusted input; every
ratio is evaluated in exact integer arithmetic.
"""
import itertools, zlib, struct, os
from math import comb
from fractions import Fraction

def _images(c, l):
    m = l - 1
    out = []
    for f in range(8):
        r = []
        for p in c:
            x, y = divmod(p, l)
            if f & 4: x, y = y, x
            if f & 1: x = m - x
            if f & 2: y = m - y
            r.append(x * l + y)
        r.sort(); out.append(tuple(r))
    return out

def colex(c):
    return sum(comb(ci, i + 1) for i, ci in enumerate(c))

def load_vector(path, l, k):
    raw = zlib.decompress(open(path, 'rb').read())
    vals = struct.unpack('<%dI' % (len(raw) // 4), raw)
    N = l * l
    M = comb(N, k)
    rep_val = {}
    it = iter(vals)
    for c in itertools.combinations(range(N), k):
        ims = _images(c, l)
        if c == min(ims):
            rep_val[c] = next(it)
    rest = list(it)
    assert not rest, "certificate length mismatch"
    from array import array
    v = array('q', [0]) * M
    for c in itertools.combinations(range(N), k):
        val = rep_val[min(_images(c, l))]
        assert val > 0
        v[colex(c)] = val
    return v

def certify(path, l, k):
    """Return an exact Fraction F with lambda_min(K_B restricted to k particles) >= F."""
    N = l * l
    v = load_vector(path, l, k)
    nbrs = []
    for p in range(N):
        x, y = divmod(p, l)
        nb = []
        if x > 0: nb.append(p - l)
        if x < l - 1: nb.append(p + l)
        if y > 0: nb.append(p - 1)
        if y < l - 1: nb.append(p + 1)
        nbrs.append(nb)
    best_num, best_den = None, None
    C = [[comb(n, j) for j in range(k + 1)] for n in range(N + 1)]
    for c in itertools.combinations(range(N), k):
        occ = set(c)
        r0 = 0
        for i, ci in enumerate(c): r0 += C[ci][i + 1]
        vi = v[r0]
        diag = 0
        off = 0
        for i, p in enumerate(c):
            nb = nbrs[p]
            diag += len(nb)
            for q in nb:
                if q in occ: continue
                t = sorted(c[:i] + (q,) + c[i + 1:])
                rr = 0
                for j, tj in enumerate(t): rr += C[tj][j + 1]
                off += v[rr]
        num = diag * vi - off
        if best_num is None or num * best_den < best_num * vi:
            best_num, best_den = num, vi
    return Fraction(best_num, best_den)
