"""Capacity (Krein / Cauchy-Schwarz) lower bounds on n hard-core bosons in the open l x l box.

Theorem A (PROOF.md):  if 0 < lam < eps_1(l) = 2 - 2cos(pi/l) and lam * S_l(lam) <= C(n,2), then E_l(n) >= lam,
where S_l(lam) = sum_{(p,q) in {0..l-1}^2, (p,q) != (0,0)} 1 / (2(eps_p + eps_q) - lam),  eps_p = 2 - 2cos(pi p/l).

S_l(lam) is bounded above in interval arithmetic (mpmath.iv, outward rounding) using
  * the p = 0 row summed directly, and
  * for p >= 1 the closed form (2 cosh(theta) = z > 2)
        sum_{q=0}^{l-1} 1/(z - 2cos(pi q/l)) = ( l coth(l theta)/sinh(theta) + 1/(z-2) - 1/(z+2) ) / 2,
    which is the Neumann-path specialisation of  sum_{q=0}^{N-1} 1/(cosh t - cos(2 pi q/N)) = N coth(N t/2)/sinh t.
"""
from fractions import Fraction as F
from math import comb
import mpmath
from mpmath import iv
iv.prec = 96

def _ivF(x):
    return iv.mpf([mpmath.mpf(x.numerator)/x.denominator, mpmath.mpf(x.numerator)/x.denominator]) if False else iv.mpf(x.numerator)/iv.mpf(x.denominator)

def S_upper(l, lam):
    """Rigorous upper bound (mpmath interval .b) on S_l(lam) for rational 0 <= lam < eps_1."""
    L = _ivF(lam)
    cs = [iv.cos(iv.pi * p / l) for p in range(l)]
    eps = [2 - 2*c for c in cs]
    tot = iv.mpf(0)
    for q in range(1, l):                       # p = 0 row
        den = 2*eps[q] - L
        assert den.a > 0
        tot += 1/den
    for p in range(1, l):                       # p >= 1 rows, closed form, times 1/2
        z = 2 + eps[p] - L/2
        assert z.a > 2
        h = z/2
        t = h + iv.sqrt(h*h - 1)                 # t = e^theta > 1
        sh = (t - 1/t)/2
        t2l = t**(2*l)
        coth = (t2l + 1)/(t2l - 1)
        row = (l*coth/sh + 1/(z - 2) - 1/(z + 2))/2
        tot += row/2
    return tot

def eps1_lower(l):
    return (2 - 2*iv.cos(iv.pi/l)).a

def check_lambda(l, n, lam):
    """Return True iff lam is certified: 0 < lam < eps_1 and lam*S_l(lam) <= C(n,2) (all outward-rounded)."""
    if not (lam > 0): return False
    if not (_ivF(lam).b < eps1_lower(l)): return False
    v = _ivF(lam) * S_upper(l, lam)
    return v.b <= comb(n, 2)

def lam_lower(l, n, den=10**12, guess=None):
    """Largest certified rational lam (denominator den) found by bisection on floats, then verified."""
    import math
    def Sf(lmb):
        s = 0.0
        e = [2-2*math.cos(math.pi*p/l) for p in range(l)]
        for q in range(1,l): s += 1/(2*e[q]-lmb)
        for p in range(1,l):
            z = 2+e[p]-lmb/2; h=z/2; t=h+math.sqrt(h*h-1); sh=(t-1/t)/2
            x = l*math.log(t); coth = 1/math.tanh(x) if x < 300 else 1.0
            s += (l*coth/sh + 1/(z-2) - 1/(z+2))/4
        return s
    c = comb(n,2); e1 = 2-2*math.cos(math.pi/l)
    lo, hi = 0.0, e1*(1-1e-9)
    if hi*Sf(hi) <= c: lam_f = hi
    else:
        for _ in range(100):
            mid = (lo+hi)/2
            if mid*Sf(mid) <= c: lo = mid
            else: hi = mid
        lam_f = lo
    lam = F(int(lam_f*den*(1-1e-9)), den)
    if lam <= 0: return None
    return lam if check_lambda(l, n, lam) else None
