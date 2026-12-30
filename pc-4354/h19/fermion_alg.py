"""Exact fermionic normal-ordering algebra on Z^2 with exact integer/Fraction coefficients."""
from fractions import Fraction
from collections import defaultdict

# A mode is (x, y, spin) with spin in (0, 1) (0=up, 1=dn).
# A normal-ordered monomial is (creators_tuple, annihilators_tuple), each sorted ascending.
# We represent an operator as dict[(creators, annihilators)] -> Fraction.

def _sort_modes(modes):
    """Sort a tuple of modes with fermion sign; returns (sign, sorted_tuple) or (0, None) if duplicate."""
    arr = list(modes)
    sign = 1
    n = len(arr)
    for i in range(n):
        for j in range(0, n - 1 - i):
            if arr[j] == arr[j+1]:
                return 0, None
            if arr[j] > arr[j+1]:
                arr[j], arr[j+1] = arr[j+1], arr[j]
                sign = -sign
    return sign, tuple(arr)

def add_ops(A, B, scale=Fraction(1)):
    res = dict(A)
    for k, v in B.items():
        nv = res.get(k, Fraction(0)) + scale * v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res

def mul_monomials(c1, a1, c2, a2):
    """Multiply (c1^dag a1) * (c2^dag a2) into normal-ordered dict."""
    # Move a1 past c2^dag via Wick / CAR: a * c^dag = delta - c^dag * a
    # Do it recursively on the last element of a1
    if not a1:
        s1, cc = _sort_modes(c1 + c2)
        if s1 == 0:
            return {}
        s2, aa = _sort_modes(a2)
        if s2 == 0:
            return {}
        return {(cc, aa): Fraction(s1 * s2)}
    # Pop rightmost annihilator from a1
    m = a1[-1]
    a1_rest = a1[:-1]
    out = {}
    # Move m past c2^dag:
    # For each position i where c2[i] == m, contraction gives (-1)^i
    # Passing all of c2 gives (-1)^len(c2) with m prepended to a2
    for i, cm in enumerate(c2):
        if cm == m:
            sign = -1 if (i % 2 == 1) else 1
            sub = mul_monomials(c1, a1_rest, c2[:i] + c2[i+1:], a2)
            for k, v in sub.items():
                out[k] = out.get(k, Fraction(0)) + sign * v
    # No contraction: m passes all of c2
    sign_pass = -1 if (len(c2) % 2 == 1) else 1
    sub = mul_monomials(c1, a1_rest, c2, (m,) + a2)
    for k, v in sub.items():
        out[k] = out.get(k, Fraction(0)) + sign_pass * v
    return {k: v for k, v in out.items() if v != 0}

def mul_ops(A, B):
    res = defaultdict(Fraction)
    for (c1, a1), v1 in A.items():
        for (c2, a2), v2 in B.items():
            prod = mul_monomials(c1, a1, c2, a2)
            for k, vp in prod.items():
                res[k] += v1 * v2 * vp
    return {k: v for k, v in res.items() if v != 0}

def dagger(A):
    """Adjoint of normal-ordered operator: (c1^dag ... ck^dag a1 ... am)^dag = am^dag ... a1^dag ck ... c1."""
    res = defaultdict(Fraction)
    for (c, a), v in A.items():
        # Reverse order for dagger: a[::-1] as creators, c[::-1] as annihilators
        s1, cc = _sort_modes(a[::-1])
        s2, aa = _sort_modes(c[::-1])
        if s1 != 0 and s2 != 0:
            res[(cc, aa)] += v * s1 * s2
    return {k: v for k, v in res.items() if v != 0}

def translate(A, dx, dy):
    res = {}
    for (c, a), v in A.items():
        c2 = tuple((x + dx, y + dy, s) for (x, y, s) in c)
        a2 = tuple((x + dx, y + dy, s) for (x, y, s) in a)
        s1, cc = _sort_modes(c2)
        s2, aa = _sort_modes(a2)
        res[(cc, aa)] = res.get((cc, aa), Fraction(0)) + v * s1 * s2
    return {k: v for k, v in res.items() if v != 0}

def c_dag(x, y, s):
    return {(((x, y, s),), ()): Fraction(1)}

def c_ann(x, y, s):
    return {((), ((x, y, s),)): Fraction(1)}

def n_op(x, y, s):
    return {(((x, y, s),), ((x, y, s),)): Fraction(1)}

def anticom(A, B):
    return add_ops(mul_ops(A, B), mul_ops(B, A))

def com(A, B):
    return add_ops(mul_ops(A, B), mul_ops(B, A), Fraction(-1))

def canonical_ti_monomial(c, a):
    """Canonical translation representative of a monomial (shift min site to (0,0))."""
    pts = [(x, y) for (x, y, _) in c] + [(x, y) for (x, y, _) in a]
    if not pts:
        return ((), ()), (0, 0), 1
    mx, my = min(pts)
    c2 = tuple((x - mx, y - my, s) for (x, y, s) in c)
    a2 = tuple((x - mx, y - my, s) for (x, y, s) in a)
    s1, cc = _sort_modes(c2)
    s2, aa = _sort_modes(a2)
    return (cc, aa), (mx, my), s1 * s2

def support_sites(A):
    pts = set()
    for (c, a) in A:
        for (x, y, _) in c: pts.add((x, y))
        for (x, y, _) in a: pts.add((x, y))
    return pts

def commutator_H(A, U=Fraction(8), mu=Fraction(0)):
    """Exact [H - mu N, A] on infinite Z^2."""
    pts = support_sites(A)
    # Build local part of H - mu N touching pts
    Hloc = {}
    bonds = set()
    for (x, y) in pts:
        # On-site terms
        Hloc = add_ops(Hloc, mul_ops(n_op(x, y, 0), n_op(x, y, 1)), U)
        if mu != 0:
            Hloc = add_ops(Hloc, n_op(x, y, 0), -mu)
            Hloc = add_ops(Hloc, n_op(x, y, 1), -mu)
        for dx, dy in [(1,0), (-1,0), (0,1), (0,-1)]:
            nx, ny = x + dx, y + dy
            b = tuple(sorted([(x, y), (nx, ny)]))
            if b not in bonds:
                bonds.add(b)
                (x1, y1), (x2, y2) = b
                for s in (0, 1):
                    Hloc = add_ops(Hloc, mul_ops(c_dag(x1, y1, s), c_ann(x2, y2, s)), Fraction(-1))
                    Hloc = add_ops(Hloc, mul_ops(c_dag(x2, y2, s), c_ann(x1, y1, s)), Fraction(-1))
    return com(Hloc, A)

if __name__ == "__main__":
    # Quick sanity check on O1 = c_{0,up} and O2 = c_{0,up} n_{0,dn}
    O1 = c_ann(0, 0, 0)
    O2 = mul_ops(c_ann(0, 0, 0), n_op(0, 0, 1))
    print("[H, O1] terms:", len(commutator_H(O1, Fraction(8))))
    print("[H, O2] terms:", len(commutator_H(O2, Fraction(8))))
    for k, v in sorted(commutator_H(O2, Fraction(8)).items()):
        print(" ", v, k)
