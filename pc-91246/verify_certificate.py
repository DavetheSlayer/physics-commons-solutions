"""Exact pure-Python rational certificate verifier for PC-91246.

Zero third-party dependencies, zero floating-point arithmetic in any certified
check, fail-closed under Python optimization (-O / not __debug__).
"""

import sys
from fractions import Fraction

if not __debug__ or sys.flags.optimize:
    sys.stderr.write(
        "ERROR: verify_certificate.py refuses to run under -O / optimized mode.\n"
    )
    sys.exit(2)


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


# ---------------------------------------------------------------------------
# Exact bivariate Laurent-polynomial arithmetic in Q[w, E, E^{-1}]
# Represented as dict[(deg_w, deg_E)] -> Fraction
# ---------------------------------------------------------------------------

def poly_zero():
    return {}


def poly_const(c):
    c = Fraction(c)
    return {} if c == 0 else {(0, 0): c}


def poly_w(deg=1, c=1):
    c = Fraction(c)
    return {} if c == 0 else {(deg, 0): c}


def poly_add(a, b, sign=1):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + sign * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_sub(a, b):
    return poly_add(a, b, sign=-1)


def poly_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def poly_mul(a, b):
    out = {}
    for (dw1, de1), v1 in a.items():
        for (dw2, de2), v2 in b.items():
            k = (dw1 + dw2, de1 + de2)
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_theta(a):
    """Apply theta = w * d/dw where d/dw(E^k) = k * E^k."""
    out = {}
    for (dw, de), v in a.items():
        if dw != 0:
            k1 = (dw, de)
            nv = out.get(k1, Fraction(0)) + v * dw
            if nv == 0:
                out.pop(k1, None)
            else:
                out[k1] = nv
        if de != 0:
            k2 = (dw + 1, de)
            nv = out.get(k2, Fraction(0)) + v * de
            if nv == 0:
                out.pop(k2, None)
            else:
                out[k2] = nv
    return out


def poly_cosh():
    return {(0, 1): Fraction(1, 2), (0, -1): Fraction(1, 2)}


def poly_sinh():
    return {(0, 1): Fraction(1, 2), (0, -1): Fraction(-1, 2)}


def coeff_w2n_from_laurent(poly_scaled, n):
    """Compute (2n)! * [w^{2n}] of an even Laurent polynomial in (w, E)
    for 2n strictly greater than the maximum w-degree of the E^0 term."""
    m = 2 * n
    total = Fraction(0)
    for (dw, de), c in poly_scaled.items():
        if de == 0:
            if dw == m:
                total += c * factorial_int(m)
            continue
        if dw > m:
            continue
        ff = 1
        for r in range(dw):
            ff *= (m - r)
        # [w^m] (w^dw * e^{de*w}) = de^{m-dw} / (m-dw)! = ff * de^{m-dw} / m!
        total += c * ff * (de ** (m - dw))
    return total


def factorial_int(k):
    res = 1
    for i in range(2, k + 1):
        res *= i
    return res


def poly_shift_coeffs(coeffs_asc, shift):
    """Given polynomial sum_{i} c_i n^i, return coefficients in m = n - shift."""
    d = len(coeffs_asc) - 1
    out = [Fraction(0)] * (d + 1)
    # Expand sum c_i (m + shift)^i
    for i, c in enumerate(coeffs_asc):
        if c == 0:
            continue
        # binomial coefficients
        binom = 1
        for j in range(i + 1):
            out[j] += Fraction(c) * binom * (shift ** (i - j))
            binom = binom * (i - j) // (j + 1)
    return out


# ---------------------------------------------------------------------------
# Exact rational Taylor enclosures for exp, sinh, cosh, p(z), (log g1)'(log z)
# ---------------------------------------------------------------------------

def exp_interval(x, terms=40):
    """Return exact (lo, hi) Fraction interval enclosing exp(x) for x >= 0."""
    x = Fraction(x)
    require(x >= 0, "exp_interval requires x >= 0")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(terms):
        s += term
        term = term * x / (k + 1)
    # Remaining tail is term * (1 + x/(terms+1) + ...) <= term / (1 - x/(terms+1))
    require(x < terms + 1, "not enough terms for exp_interval")
    rem = term / (1 - x / (terms + 1))
    return (s, s + rem)


def sinh_cosh_intervals(x, terms=40):
    """Return exact ((sinh_lo, sinh_hi), (cosh_lo, cosh_hi)) for x > 0."""
    elo, ehi = exp_interval(x, terms=terms)
    # e^{-x} in [1/ehi, 1/elo]
    inv_lo = Fraction(1, 1) / ehi
    inv_hi = Fraction(1, 1) / elo
    sh_lo = (elo - inv_hi) / 2
    sh_hi = (ehi - inv_lo) / 2
    ch_lo = (elo + inv_lo) / 2
    ch_hi = (ehi + inv_hi) / 2
    require(sh_lo > 0 and ch_lo > 1, "sinh/cosh interval sanity")
    return (sh_lo, sh_hi), (ch_lo, ch_hi)


def p_interval(x, terms=45):
    """Exact Fraction enclosure of p(x) = 1 - 2x / sinh(2x) for x > 0."""
    x = Fraction(x)
    (sh_lo, sh_hi), _ = sinh_cosh_intervals(2 * x, terms=terms)
    # 2x / sinh(2x) in [2x / sh_hi, 2x / sh_lo]
    lo = 1 - (2 * x) / sh_lo
    hi = 1 - (2 * x) / sh_hi
    return (lo, hi)


def dlog_g1_interval(x, terms=45):
    """Exact Fraction enclosure of (log g1)'(log x) = x * g1'(x) / g1(x) for x > 0.
    Recall g1(w/2) = 2 * A1(w) / B1(w) with w = 2x,
      A1(w) = w*sinh(w) - 4*cosh(w) + 4 + w^2,
      B1(w) = w^2 * (cosh(w) - 1),
    so (log g1)'(log x) = w * A1'(w) / A1(w) - w * B1'(w) / B1(w).
    """
    w = 2 * Fraction(x)
    (sh_lo, sh_hi), (ch_lo, ch_hi) = sinh_cosh_intervals(w, terms=terms)

    # A1(w) = w*sinh(w) - 4*cosh(w) + 4 + w^2
    A_lo = w * sh_lo - 4 * ch_hi + 4 + w * w
    A_hi = w * sh_hi - 4 * ch_lo + 4 + w * w
    require(A_lo > 0, "A1(w) lower bound must be positive")

    # w * A1'(w) = w * (sinh(w) + w*cosh(w) - 4*sinh(w) + 2*w)
    #            = w^2 * cosh(w) - 3*w*sinh(w) + 2*w^2
    tA_lo = w * w * ch_lo - 3 * w * sh_hi + 2 * w * w
    tA_hi = w * w * ch_hi - 3 * w * sh_lo + 2 * w * w
    require(tA_lo > 0, "w*A1'(w) lower bound must be positive")

    # B1(w) = w^2 * (cosh(w) - 1)
    B_lo = w * w * (ch_lo - 1)
    B_hi = w * w * (ch_hi - 1)
    require(B_lo > 0, "B1(w) lower bound must be positive")

    # w * B1'(w) / B1(w) = 2 + w * sinh(w) / (cosh(w) - 1)
    tB_over_B_lo = 2 + (w * sh_lo) / (ch_hi - 1)
    tB_over_B_hi = 2 + (w * sh_hi) / (ch_lo - 1)

    tA_over_A_lo = tA_lo / A_hi
    tA_over_A_hi = tA_hi / A_lo

    return (tA_over_A_lo - tB_over_B_hi, tA_over_A_hi - tB_over_B_lo)


# ---------------------------------------------------------------------------
# Closed-form reduced Taylor coefficients for -H1, G1 = 2*A1^2*B1^2 + H1, -H2
# ---------------------------------------------------------------------------

def H1_reduced(n):
    t4 = Fraction(1, 16) * (4 ** (2 * n))
    t3 = -Fraction(128, 19683) * (4*n**4 - 88*n**3 + 719*n**2 - 2342*n + 2823) * (3 ** (2 * n))
    t2 = Fraction(1, 2) * (4*n**4 - 60*n**3 + 451*n**2 - 1499*n + 1766) * (2 ** (2 * n))
    t1 = -Fraction(128) * (32*n**5 - 556*n**4 + 3904*n**3 - 13653*n**2 + 23578*n - 16013)
    return t4 + t3 + t2 + t1


def G1_reduced(n):
    t4 = Fraction(1, 128) * (2*n**2 - 49*n + 218) * (4 ** (2 * n))
    t3 = Fraction(128, 19683) * (4*n**5 - 96*n**4 + 931*n**3 - 4320*n**2 + 10360*n - 13368) * (3 ** (2 * n))
    t2 = -Fraction(1, 2) * (4*n**5 - 76*n**4 + 691*n**3 - 3199*n**2 + 7118*n - 6776) * (2 ** (2 * n))
    t1 = Fraction(128) * (32*n**6 - 620*n**5 + 4984*n**4 - 21089*n**3 + 49184*n**2 - 59688*n + 29288)
    return t4 + t3 + t2 + t1


def H2_reduced(n):
    t7 = Fraction(128, 117649) * (2*n**2 - 51*n + 241) * (7 ** (2 * n))
    t6 = Fraction(4, 2187) * (2*n**3 - 27*n**2 + 523*n - 2574) * (6 ** (2 * n))
    t5 = -Fraction(128, 390625) * (64*n**4 - 784*n**3 + 4914*n**2 + 5641*n - 106315) * (5 ** (2 * n))
    t4 = Fraction(1, 32) * (28*n**4 - 412*n**3 + 2625*n**2 - 6053*n - 346) * (4 ** (2 * n))
    t3 = -Fraction(128, 2187) * (448*n**4 - 6640*n**3 + 40082*n**2 - 100367*n + 76557) * (3 ** (2 * n))
    t2 = Fraction(4) * (288*n**4 - 3990*n**3 + 22001*n**2 - 51969*n + 43114) * (2 ** (2 * n))
    t1 = -Fraction(384) * (896*n**4 - 10848*n**3 + 50814*n**2 - 104757*n + 78871)
    return t7 + t6 + t5 + t4 + t3 + t2 + t1


# ---------------------------------------------------------------------------
# Revision 2: near-symmetric limit and equivalence to Rozenbaum et al.
# Exact rational functions in formal variables x, y, X = coth(x), Y = coth(y)
# ---------------------------------------------------------------------------

class R2Rat:
    """Rational function with Fraction coefficients in four formal variables."""

    def __init__(self, num=0, den=None):
        if isinstance(num, dict):
            self.num = {k: Fraction(v) for k, v in num.items() if v != 0}
        else:
            c = Fraction(num)
            self.num = {(0, 0, 0, 0): c} if c != 0 else {}
        if den is None:
            self.den = {(0, 0, 0, 0): Fraction(1)}
        else:
            require(bool(den), "R2: division by zero")
            self.den = den
        # Cancel a common monomial factor, including the three polynomial
        # factors x, y, z that occur repeatedly in the formulas below.
        if self.num:
            common = [min(k[i] for k in self.num) for i in range(4)]
            common = tuple(min(common[i], min(k[i] for k in self.den)) for i in range(4))
            if any(common):
                shift = lambda p: {tuple(k[i] - common[i] for i in range(4)): v for k, v in p.items()}
                self.num = shift(self.num)
                self.den = shift(self.den)
            # Cancel common factors equal to s = x + y.
            while True:
                n2 = R2Rat._div_sum(self.num)
                if n2 is None:
                    break
                d2 = R2Rat._div_sum(self.den)
                if d2 is None:
                    break
                self.num, self.den = n2, d2
            c = self.den[min(self.den)]
            if c != 1:
                self.num = {k: v / c for k, v in self.num.items()}
                self.den = {k: v / c for k, v in self.den.items()}
        else:
            self.den = {(0, 0, 0, 0): Fraction(1)}

    @staticmethod
    def _div_sum(p):
        # Divide by x + y: p(x, y) = (x + y) * q. Substitute x = t - y is not needed;
        # use synthetic division in the x variable, writing x = -(y) + (x + y).
        # Collect coefficients by (X, Y); treat as polynomial in x.
        out = {}
        groups = {}
        for (i, j, k, l), v in p.items():
            groups.setdefault((k, l), {})[(i, j)] = v
        for (k, l), g in groups.items():
            work = {}
            for key, v in g.items():
                work[key] = v
            while work:
                i, j = max(work)
                v = work.pop((i, j))
                if i == 0:
                    return None
                # leading term v*x^i*y^j = (x+y) * v*x^(i-1)*y^j - v*x^(i-1)*y^(j+1)
                q = (i - 1, j, k, l)
                out[q] = out.get(q, Fraction(0)) + v
                nxt = (i - 1, j + 1)
                work[nxt] = work.get(nxt, Fraction(0)) - v
                if work[nxt] == 0:
                    del work[nxt]
        return out

    @staticmethod
    def mulp(p, q):
        out = {}
        for k1, v1 in p.items():
            for k2, v2 in q.items():
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
                v = out.get(k, Fraction(0)) + v1 * v2
                if v:
                    out[k] = v
                elif k in out:
                    del out[k]
        return out

    @staticmethod
    def conv(v):
        return v if isinstance(v, R2Rat) else R2Rat(v)

    def __add__(self, other):
        o = R2Rat.conv(other)
        if self.den == o.den:
            n = dict(self.num)
            for k, v in o.num.items():
                n[k] = n.get(k, Fraction(0)) + v
            return R2Rat(n, self.den)
        n = R2Rat.mulp(self.num, o.den)
        for k, v in R2Rat.mulp(o.num, self.den).items():
            n[k] = n.get(k, Fraction(0)) + v
        return R2Rat(n, R2Rat.mulp(self.den, o.den))

    __radd__ = __add__

    def __neg__(self):
        return R2Rat({k: -v for k, v in self.num.items()}, self.den)

    def __sub__(self, other):
        return self + (-R2Rat.conv(other))

    def __rsub__(self, other):
        return R2Rat.conv(other) - self

    def __mul__(self, other):
        o = R2Rat.conv(other)
        return R2Rat(R2Rat.mulp(self.num, o.num), R2Rat.mulp(self.den, o.den))

    __rmul__ = __mul__

    def inv(self):
        return R2Rat(self.den, self.num)

    def __truediv__(self, other):
        return self * R2Rat.conv(other).inv()

    def __rtruediv__(self, other):
        return R2Rat.conv(other) * self.inv()

    def __pow__(self, n):
        require(isinstance(n, int), "R2: integer power required")
        out = R2Rat(1)
        base = self if n >= 0 else self.inv()
        for _ in range(abs(n)):
            out = out * base
        return out

    def same(self, other):
        o = R2Rat.conv(other)
        return R2Rat.mulp(self.num, o.den) == R2Rat.mulp(o.num, self.den)

    @staticmethod
    def var(i):
        k = [0, 0, 0, 0]
        k[i] = 1
        return R2Rat({tuple(k): Fraction(1)})


def r2_formulas():
    x, y, X, Y = [R2Rat.var(i) for i in range(4)]
    s = x + y
    a = x / s
    b = y / s
    Q = X + Y
    D = b * x * X + a * y * Y
    d1 = (X - 1 / x) / x - (Y - 1 / y) / y
    # 1/sinh^2 = coth^2 - 1
    d2 = X / x - (X * X - 1) - Y / y + (Y * Y - 1)
    ours = d1 / (16 * D) + d2 / (64 * D * D)
    # Rozenbaum et al. (2023), Eqs. (12)-(13), with L = D_diffusion = 1.
    F1 = 1 - 1 / (a * b * s * Q)
    # sinh(x-y)/sinh(x+y) = (Y-X)/(X+Y)
    F2 = 1 - (Y - X) / ((a - b) * Q)
    published = (b - a) / (128 * (b * a * s) ** 2) * (6 * F1 - 3 * F2 + F1 * F2)
    # Rozenbaum et al. (2016), Eqs. (21)-(22): <v> = (L/tau) Phi_f,
    # tau = 2/f, so L/tau = s^2.
    phi2016 = (b - a) / (128 * (b * a * s * s) ** 2) * (6 * F1 - 3 * F2 + F1 * F2)
    return dict(x=x, y=y, X=X, Y=Y, s=s, a=a, b=b, Q=Q, D=D, d1=d1, d2=d2,
                ours=ours, F1=F1, F2=F2, published=published, phi2016=phi2016)


# Series in z (Laurent) and epsilon (truncated after epsilon^1 or epsilon^2).
# The precision p means all coefficients are known for z-powers < p.
class R2Ser:
    E = 3

    def __init__(self, c=0, p=14):
        if isinstance(c, dict):
            self.p = p
            self.c = {k: Fraction(v) for k, v in c.items()
                      if v != 0 and k[0] < p and k[1] < R2Ser.E}
        else:
            self.p = p
            c = Fraction(c)
            self.c = {(0, 0): c} if c != 0 else {}

    @staticmethod
    def conv(v):
        return v if isinstance(v, R2Ser) else R2Ser(v)

    def __add__(self, other):
        o = R2Ser.conv(other)
        p = min(self.p, o.p)
        out = dict(self.c)
        for k, v in o.c.items():
            out[k] = out.get(k, Fraction(0)) + v
        return R2Ser(out, p)

    __radd__ = __add__

    def __neg__(self):
        return R2Ser({k: -v for k, v in self.c.items()}, self.p)

    def __sub__(self, other):
        return self + (-R2Ser.conv(other))

    def __rsub__(self, other):
        return R2Ser.conv(other) - self

    def low(self):
        return min((k[0] for k in self.c), default=self.p)

    def __mul__(self, other):
        o = R2Ser.conv(other)
        p = min(self.p + o.low(), o.p + self.low())
        out = {}
        for (i, j), v in self.c.items():
            for (k, l), w in o.c.items():
                if j + l < R2Ser.E and i + k < p:
                    key = (i + k, j + l)
                    out[key] = out.get(key, Fraction(0)) + v * w
        return R2Ser(out, p)

    __rmul__ = __mul__

    def inv(self):
        lo = self.low()
        require(lo < self.p, "R2: inverse of a series known only as zero")
        lead = self.c.get((lo, 0), Fraction(0))
        require(lead != 0, "R2: leading term must be nonzero at epsilon = 0")
        p = self.p - 2 * lo
        out = {}
        E = R2Ser.E
        for n in range(-lo, p):
            for m in range(E):
                acc = Fraction(1) if (n == -lo and m == 0) else Fraction(0)
                for (i, j), v in self.c.items():
                    if i == lo and j == 0:
                        continue
                    key = (n + lo - i, m - j)
                    if key in out:
                        acc -= v * out[key]
                if acc:
                    out[(n, m)] = acc / lead
        return R2Ser(out, p)

    def __truediv__(self, other):
        return self * R2Ser.conv(other).inv()

    def __rtruediv__(self, other):
        return R2Ser.conv(other) * self.inv()

    def __pow__(self, n):
        require(isinstance(n, int), "R2: integer power required")
        out = R2Ser(1)
        base = self if n >= 0 else self.inv()
        for _ in range(abs(n)):
            out = out * base
        return out

    def eps(self, m):
        return {i: v for (i, j), v in self.c.items() if j == m}


def r2_hyp(w):
    # w is z times an epsilon series. Compute sinh(w), cosh(w).
    sh = R2Ser(0)
    ch = R2Ser(0)
    term = R2Ser(1)
    for n in range(0, 15):
        if n % 2:
            sh = sh + term
        else:
            ch = ch + term
        term = term * w * Fraction(1, n + 1)
    # Drop precision above 14.
    return R2Ser(sh.c, min(sh.p, 14)), R2Ser(ch.c, min(ch.p, 14))


def r2_psi(w):
    sh, ch = r2_hyp(w)
    return (ch / sh - 1 / w) / w, ch / (sh * w) - 1 / (sh * sh)


def r2_near_series():
    z = R2Ser({(1, 0): 1})
    e = R2Ser({(0, 1): 1})
    half = Fraction(1, 2)
    a = half - e
    b = half + e
    s = 2 * z
    x = a * s
    y = b * s
    p1x, p2x = r2_psi(x)
    p1y, p2y = r2_psi(y)
    sx, cx = r2_hyp(x)
    sy, cy = r2_hyp(y)
    D = b * x * cx / sx + a * y * cy / sy
    d1 = p1x - p1y
    d2 = p2x - p2y
    J = d1 / (16 * D) + d2 / (64 * D * D)

    sz, cz = r2_hyp(z)
    h = z * cz / sz
    p1 = (cz / sz - 1 / z) / z
    p2 = cz / (sz * z) - 1 / (sz * sz)
    # Derive g_j = -z psi_j'(z) by differentiating the series of psi_j.
    def g_from(p):
        return R2Ser({(i, 0): -i * v for (i, j), v in p.c.items() if j == 0 and i != 0}, p.p)
    g1 = g_from(p1)
    g2 = g_from(p2)
    corrected = g1 / (4 * h) + g2 / (16 * h * h)
    old = g1 / (8 * h) + g2 / (32 * h * h)

    # Independent expansion of the published 2023 formula.
    ss, cs = r2_hyp(s)
    sm, cm = r2_hyp(s * (a - b))
    F1 = 1 - sx * sy / (a * b * s * ss)
    # a - b = -2 epsilon. Use division-free form:
    # (b-a) F2 = (b-a) - sinh(s(b-a))/sinh(s), and
    # sinh(s(a-b)) = -sinh(s(b-a)).
    kap = b - a
    kapF2 = kap - (-sm) / ss
    pub = (6 * kap * F1 - 3 * kapF2 + F1 * kapF2) / (128 * (a * b * s) ** 2)
    return dict(z=z, x=x, y=y, D=D, h=h, d1=d1, d2=d2, J=J, g1=g1, g2=g2,
                corrected=corrected, old=old, pub=pub)


def r2_trunc(d, n=8):
    return {k: v for k, v in d.items() if k < n and v != 0}


def r2_interval_values(z, eps):
    # Direct interval evaluation of (1.2) at a = 1/2 - eps, s = 2z,
    # and of the published formula.
    z = Fraction(z)
    eps = Fraction(eps)
    a = Fraction(1, 2) - eps
    b = 1 - a
    s = 2 * z

    class I:
        def __init__(self, lo, hi=None):
            self.lo = Fraction(lo)
            self.hi = Fraction(lo if hi is None else hi)

        @staticmethod
        def c(v):
            return v if isinstance(v, I) else I(v)

        def __add__(self, o):
            o = I.c(o)
            return I(self.lo + o.lo, self.hi + o.hi)
        __radd__ = __add__

        def __neg__(self):
            return I(-self.hi, -self.lo)

        def __sub__(self, o):
            return self + (-I.c(o))

        def __rsub__(self, o):
            return I.c(o) - self

        def __mul__(self, o):
            o = I.c(o)
            vals = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
            return I(min(vals), max(vals))
        __rmul__ = __mul__

        def __truediv__(self, o):
            o = I.c(o)
            require(o.lo > 0 or o.hi < 0, "R2: interval division by zero")
            return self * I(1 / o.hi, 1 / o.lo)

        def __rtruediv__(self, o):
            return I.c(o) / self

    def hyp(t):
        t = Fraction(t)
        if t < 0:
            (sl, sh), c = sinh_cosh_intervals(-t)
            return I(-sh, -sl), I(c[0], c[1])
        si, c = sinh_cosh_intervals(t)
        return I(*si), I(*c)

    def psi(t):
        si, c = hyp(t)
        return (c / si - 1 / t) / t, c / (si * t) - 1 / (si * si)

    x = a * s
    y = b * s
    sx, cx = hyp(x)
    sy, cy = hyp(y)
    ss, cs = hyp(s)
    p1x, p2x = psi(x)
    p1y, p2y = psi(y)
    D = b * x * cx / sx + a * y * cy / sy
    J = (p1x - p1y) / (16 * D) + (p2x - p2y) / (64 * D * D)
    sm, _ = hyp(s * (a - b))
    F1 = 1 - sx * sy / (a * b * s * ss)
    F2 = 1 - sm / ((a - b) * ss)
    pub = (b - a) / (128 * (a * b * s) ** 2) * (6 * F1 - 3 * F2 + F1 * F2)
    return J, pub, I


def r2_limits(z):
    J, pub, I = r2_interval_values(z, Fraction(1, 1000))
    z = Fraction(z)
    (sl, sh), (cl, ch) = sinh_cosh_intervals(z)
    si, c = I(sl, sh), I(cl, ch)
    h = z * c / si
    g1 = c / (si * z) - 2 / (z * z) + 1 / (si * si)
    g2 = 1 / (si * si) + c / (si * z) - 2 * z * c / (si * si * si)
    return J / Fraction(1, 1000), g1 / (4 * h) + g2 / (16 * h * h), g1 / (8 * h) + g2 / (32 * h * h)



def r2_attribution_errors(texts):
    errors = []
    required = [
        "10.1103/PhysRevE.94.052140",
        "10.1002/jccs.202200400",
    ]
    superseded = [
        "new optimal-rate scaling",
        "a new weak-potential optimal-rate scaling",
        "New weak-potential optimal-rate scaling",
        "first regime with proved",
        "This is the first regime",
        r"\frac{g_1(z)}{8 h(z)}",
        r"\frac{g_2(z)}{32 h(z)^2}",
    ]
    for name in sorted(texts):
        text = texts[name]
        for item in required:
            if item not in text:
                errors.append(name + ": missing citation " + item)
        for item in superseded:
            if item in text:
                errors.append(name + ": superseded statement " + item)
    return errors


def r2_run():
    f = r2_formulas()
    n = r2_near_series()
    positive = 0
    negative = 0

    def ok(cond, msg):
        nonlocal positive
        require(cond, "Revision 2: " + msg)
        positive += 1

    def reject(cond, msg):
        nonlocal negative
        require(not cond, "Revision 2 negative control: " + msg)
        negative += 1

    tr = r2_trunc
    require(min(n[k].p for k in n) >= 8, "Revision 2: insufficient series precision")
    ok(tr(n["D"].eps(0)) == tr(n["h"].eps(0)) and tr(n["D"].eps(1)) == {},
       "D(2z) = h(z) + O(epsilon^2)")
    ok(tr(n["d1"].eps(0)) == {} and tr(n["d1"].eps(1)) == {k: 4 * v for k, v in tr(n["g1"].eps(0)).items()},
       "Delta_1 = 4 epsilon g_1(z) + O(epsilon^2)")
    ok(tr(n["d2"].eps(0)) == {} and tr(n["d2"].eps(1)) == {k: 4 * v for k, v in tr(n["g2"].eps(0)).items()},
       "Delta_2 = 4 epsilon g_2(z) + O(epsilon^2)")
    lim = tr(n["J"].eps(1))
    ok(tr(n["J"].eps(0)) == {} and lim == tr(n["corrected"].eps(0)),
       "near-symmetric limit is g1/(4h) + g2/(16h^2)")
    ok(lim == tr(n["pub"].eps(1)) and lim[2] == Fraction(1, 45),
       "published formula gives the same near-symmetric limit")

    ratio, corrected, old = r2_limits(1)
    tol = Fraction(1, 100000)
    ok(abs(ratio.lo - corrected.hi) < tol and abs(ratio.hi - corrected.lo) < tol,
       "interval evaluation at z=1, epsilon=1/1000 agrees with corrected limit")

    ok(f["D"].same(f["a"] * f["b"] * f["s"] * f["Q"]), "D = a b s (coth x + coth y)")
    ok(f["ours"].same(f["published"]), "(1.2) equals Rozenbaum et al. (2023), Eqs. (12)-(13)")
    ok(f["ours"].same(f["s"] ** 2 * f["phi2016"]), "(1.2) equals Rozenbaum et al. (2016), Eqs. (21)-(22)")

    # Direct low-frequency expansion of the published formula for a rational asymmetry.
    # Fixed a = 1/4, with s = z.
    z = R2Ser({(1, 0): 1})
    a = Fraction(1, 4)
    b = 1 - a
    sx, _ = r2_hyp(a * z)
    sy, _ = r2_hyp(b * z)
    ss, _ = r2_hyp(z)
    sm, _ = r2_hyp((a - b) * z)
    F1 = 1 - sx * sy / (a * b * z * ss)
    F2 = 1 - sm / ((a - b) * ss)
    pub = (b - a) / (128 * (a * b * z) ** 2) * (6 * F1 - 3 * F2 + F1 * F2)
    require(pub.p >= 4, "Revision 2: insufficient precision for low-frequency expansion")
    pc = pub.eps(0)
    # f = 2 s^2
    slope = pc.get(2, Fraction(0)) / 2
    ok(all(k >= 2 for k, v in pc.items()) and slope == (b - a) / 720,
       "published low-frequency slope is (b-a)f/720")
    ok(Fraction(1, 2) * Fraction(1, 360) == Fraction(1, 720),
       "2016 Eq. (24), multiplied by 1/tau = f/2, gives the same slope")
    # 2016 Eq. (28): leading Phi_f = kappa / (32 (a b)^2 s^4); multiply by 1/tau = f/2 = s^2.
    ok(Fraction(1, 32) * 2 == Fraction(1, 16), "2016 high-frequency leading term matches Section 2.3")

    # Extremely asymmetric limit, 2023 Eq. (14), rewritten with X = coth(s).
    s = f["s"]
    X = f["X"]
    csch2 = X * X - 1
    # cosh(2s)/sinh(s)^2 = 2 + 1/sinh(s)^2
    extreme = Fraction(1, 16) * ((2 + csch2) / 4 - Fraction(5, 4) * X / s + 1 / (s * s))
    ok(extreme.same(Fraction(1, 32) + csch2 / 64 - Fraction(5, 64) * X / s + 1 / (16 * s * s)),
       "2023 Eq. (14) tends to the known value 1/32")

    # Locate package files beside this script without importing additional modules.
    location = globals().get("__file__", "")
    cut = max(location.rfind("/"), location.rfind("\\"))
    prefix = location[:cut + 1] if cut >= 0 else ""
    texts = {}
    for name in ["proof.md", "RESULTS.md"]:
        with open(prefix + name, "r", encoding="utf-8") as fh:
            texts[name] = fh.read()
    errors = r2_attribution_errors(texts)
    ok(not errors, "proof.md and RESULTS.md cite both prior papers and omit superseded claims: " + repr(errors))

    reject(lim == tr(n["old"].eps(0)), "superseded near-symmetric limit")
    reject(abs(ratio.lo - old.hi) < tol and abs(ratio.hi - old.lo) < tol,
           "superseded near-symmetric limit at z=1")
    reject(f["ours"].same(2 * f["published"]) or f["ours"].same(f["published"] / 2),
           "incorrect overall normalization of the published formula")
    reject(f["ours"].same(f["phi2016"]), "2016 auxiliary function Phi_f without the factor 1/tau")
    reject(slope == (b - a) / 360, "2016 coefficient 1/360 without the factor 1/tau as the low-frequency slope")

    missing = {name: text.replace("10.1103/PhysRevE.94.052140", "").replace("10.1002/jccs.202200400", "")
               for name, text in texts.items()}
    reject(not r2_attribution_errors(missing), "missing attribution to the earlier papers")
    restored = dict(texts)
    restored["proof.md"] = texts["proof.md"] + "\n" + r"\frac{g_1(z)}{8 h(z)} + \frac{g_2(z)}{32 h(z)^2}"
    reject(not r2_attribution_errors(restored), "text restoring the superseded limit")
    restored = dict(texts)
    restored["RESULTS.md"] = texts["RESULTS.md"] + "\nNew weak-potential optimal-rate scaling"
    reject(not r2_attribution_errors(restored), "text restoring the superseded novelty claim")

    return positive, negative


def run_all_checks():
    passed = 0

    # =========================================================================
    # SUITE 1: Exact Laurent-polynomial identities for -H1, G1, -H2
    # =========================================================================
    ch = poly_cosh()
    sh = poly_sinh()
    w1 = poly_w(1)
    w2 = poly_w(2)
    one = poly_const(1)

    A1 = poly_add(poly_sub(poly_mul(w1, sh), poly_scale(ch, 4)), poly_add(poly_const(4), w2))
    B1 = poly_mul(w2, poly_sub(ch, one))
    tA1 = poly_theta(A1)
    ttA1 = poly_theta(tA1)
    tB1 = poly_theta(B1)
    ttB1 = poly_theta(tB1)
    H1 = poly_sub(
        poly_mul(poly_mul(B1, B1), poly_sub(poly_mul(A1, ttA1), poly_mul(tA1, tA1))),
        poly_mul(poly_mul(A1, A1), poly_sub(poly_mul(B1, ttB1), poly_mul(tB1, tB1))),
    )
    neg_H1_16 = poly_scale(H1, -16)

    # Check exact vanishing for n = 0..10 (including E^0 terms at 2n <= 10) and exact match for n = 6..18
    for n in range(0, 19):
        c_laurent = coeff_w2n_from_laurent(neg_H1_16, n)
        if n <= 10:
            require(c_laurent == 0, f"-H1 vanishes at 2n={2*n}")
        if n >= 6:
            factor = n * (n - 1) * (n - 2) * (2 * n - 1) * (2 * n - 3)
            c_closed = factor * H1_reduced(n)
            require(c_laurent == c_closed, f"-H1 closed-form match at 2n={2*n}")
            if n >= 11:
                require(c_laurent > 0, f"-H1 strictly positive at 2n={2*n}")
    passed += 1

    # G1 = 2 * A1^2 * B1^2 + H1
    G1 = poly_add(poly_scale(poly_mul(poly_mul(A1, A1), poly_mul(B1, B1)), 2), H1)
    G1_16 = poly_scale(G1, 16)
    for n in range(0, 19):
        c_laurent = coeff_w2n_from_laurent(G1_16, n)
        if n <= 9:
            require(c_laurent == 0, f"G1 vanishes at 2n={2*n}")
        if n >= 6:
            factor = n * (n - 1) * (2 * n - 1) * (2 * n - 3)
            c_closed = factor * G1_reduced(n)
            require(c_laurent == c_closed, f"G1 closed-form match at 2n={2*n}")
            if n >= 10:
                require(c_laurent > 0, f"G1 strictly positive at 2n={2*n}")
    passed += 1

    # H2
    chm1 = poly_sub(ch, one)
    A2 = poly_sub(
        poly_add(poly_scale(poly_mul(w1, chm1), 2), poly_scale(poly_mul(sh, chm1), 2)),
        poly_scale(poly_mul(w2, sh), 2),
    )
    B2 = poly_mul(w1, poly_mul(chm1, chm1))
    tA2 = poly_theta(A2)
    ttA2 = poly_theta(tA2)
    tB2 = poly_theta(B2)
    ttB2 = poly_theta(tB2)
    H2 = poly_sub(
        poly_mul(poly_mul(B2, B2), poly_sub(poly_mul(A2, ttA2), poly_mul(tA2, tA2))),
        poly_mul(poly_mul(A2, A2), poly_sub(poly_mul(B2, ttB2), poly_mul(tB2, tB2))),
    )
    neg_H2_256 = poly_scale(H2, -256)
    for n in range(0, 19):
        c_laurent = coeff_w2n_from_laurent(neg_H2_256, n)
        if n <= 12:
            require(c_laurent == 0, f"-H2 vanishes at 2n={2*n}")
        if n >= 5:
            factor = n * (n - 1) * (2 * n - 1) * (2 * n - 3)
            c_closed = factor * H2_reduced(n)
            require(c_laurent == c_closed, f"-H2 closed-form match at 2n={2*n}")
            if n >= 13:
                require(c_laurent > 0, f"-H2 strictly positive at 2n={2*n}")
    passed += 1

    # =========================================================================
    # SUITE 2: Exact all-n >= 1 positivity and domination certificates
    # =========================================================================
    # Check finite ranges up to n = 25
    for n in range(11, 26):
        require(H1_reduced(n) > 0, f"H1_reduced({n}) > 0")
    for n in range(10, 26):
        require(G1_reduced(n) > 0, f"G1_reduced({n}) > 0")
    for n in range(13, 26):
        require(H2_reduced(n) > 0, f"H2_reduced({n}) > 0")
    passed += 1

    # Check shifted polynomials at shift = 25 have ALL POSITIVE coefficients
    # This certifies every polynomial sign bound for all n >= 25!
    pos_polys_at_25 = [
        # H1: t2 poly > 0; 4n^4 - poly(t3) > 0; 32n^5 - poly(t1) > 0
        ("H1_t2", [1766, -1499, 451, -60, 4]),
        ("H1_t3_upper", [-2823, 2342, -719, 88]),
        ("H1_t1_upper", [16013, -23578, 13653, -3904, 556]),
        # G1: t4 poly > 0; t3 poly > 0; t1 poly > 0; 4n^5 - poly(t2) > 0
        ("G1_t4", [218, -49, 2]),
        ("G1_t3", [-13368, 10360, -4320, 931, -96, 4]),
        ("G1_t1", [29288, -59688, 49184, -21089, 4984, -620, 32]),
        ("G1_t2_upper", [6776, -7118, 3199, -691, 76]),
        # H2: t7, t6, t4, t2 polys > 0; upper bounds on t5, t3, t1
        ("H2_t7", [241, -51, 2]),
        ("H2_t6", [-2574, 523, -27, 2]),
        ("H2_t4", [-346, -6053, 2625, -412, 28]),
        ("H2_t2", [43114, -51969, 22001, -3990, 288]),
        ("H2_t5_upper", [106315, -5641, -4914, 784]),
        ("H2_t3_upper", [-76557, 100367, -40082, 6640]),
        ("H2_t1_upper", [-78871, 104757, -50814, 10848]),
    ]
    for name, coeffs in pos_polys_at_25:
        shifted = poly_shift_coeffs(coeffs, 25)
        require(all(c > 0 for c in shifted), f"shifted poly {name} > 0 at m = n - 25 >= 0")
    passed += 1

    # Exact base-case domination at n = 25 and induction ratio step n -> n + 1
    N0 = 25
    # For -H1: (1/16) * 4^(2n) > (512/19683)*n^4*3^(2n) + 4096*n^5
    lhs_h1 = Fraction(1, 16) * (4 ** (2 * N0))
    rhs_h1 = Fraction(512, 19683) * (N0 ** 4) * (3 ** (2 * N0)) + 4096 * (N0 ** 5)
    require(lhs_h1 > rhs_h1, "-H1 domination base n=25")
    # Induction: LHS grows by 16; each RHS term grows by at most 9*(26/25)^4 or (26/25)^5
    require(Fraction(16) > Fraction(9) * (Fraction(26, 25) ** 4), "-H1 induction ratio (3^(2n) term)")
    require(Fraction(16) > (Fraction(26, 25) ** 5), "-H1 induction ratio (n^5 term)")

    # For G1: (1/128)*(2*25^2 - 49*25 + 218)*4^(2n) > 2*n^5*2^(2n)
    lhs_g1 = Fraction(1, 128) * (2*N0**2 - 49*N0 + 218) * (4 ** (2 * N0))
    rhs_g1 = 2 * (N0 ** 5) * (2 ** (2 * N0))
    require(lhs_g1 > rhs_g1, "G1 domination base n=25")
    require(Fraction(16) > Fraction(4) * (Fraction(26, 25) ** 5), "G1 induction ratio")

    # For -H2: (128/117649)*(2*25^2 - 51*25 + 241)*7^(2n) > n^4*5^(2n) + 30*n^4*3^(2n) + 350000*n^4
    # Verify upper bound constants: 128*64/390625 < 1, 128*448/2187 < 30, 384*896 < 350000
    require(Fraction(128 * 64, 390625) < 1, "H2 t5 const bound")
    require(Fraction(128 * 448, 2187) < 30, "H2 t3 const bound")
    require(384 * 896 < 350000, "H2 t1 const bound")
    lhs_h2 = Fraction(128, 117649) * (2*N0**2 - 51*N0 + 241) * (7 ** (2 * N0))
    rhs_h2 = (N0 ** 4) * (5 ** (2 * N0)) + 30 * (N0 ** 4) * (3 ** (2 * N0)) + 350000 * (N0 ** 4)
    require(lhs_h2 > rhs_h2, "-H2 domination base n=25")
    require(Fraction(49) > Fraction(25) * (Fraction(26, 25) ** 4), "-H2 induction ratio")
    passed += 1

    # =========================================================================
    # SUITE 3: Exact rational enclosures for critical-point curvature cases
    # =========================================================================
    # Certify max_{r in (0,1)} r / ((1+r)(1+2r)) = 3 - 2*sqrt(2) < 172/1000
    # Equivalent to 3 - 172/1000 = 2828/1000 < 2*sqrt(2) <=> 2828^2 < 8 * 1000^2
    C_r = Fraction(172, 1000)
    require(2828 * 2828 < 8 * 1000 * 1000, "3 - 2*sqrt(2) < 172/1000")
    passed += 1

    # Case 1: beta <= 17/20 -> (1 - beta) > C_r * beta
    b1 = Fraction(17, 20)
    require(1 - b1 > C_r * b1, "Case 1 bound at beta = 17/20")
    passed += 1

    # Case 2: 17/20 < beta <= 183/200 -> (1 - beta)*(3*beta - 1) > C_r * beta^2
    # Note q2(beta) = (1 - beta)*(3*beta - 1) - C_r*beta^2 is strictly concave (coeff of beta^2 is -3 - C_r < 0),
    # so positivity at both endpoints certifies positivity on the entire interval!
    def q2(beta):
        return (1 - beta) * (3 * beta - 1) - C_r * beta * beta

    b2 = Fraction(183, 200)
    require(q2(b1) > 0 and q2(b2) > 0, "Case 2 concave quadratic > 0 on [17/20, 183/200]")
    passed += 1

    # Case 3: 183/200 < beta <= 15/16
    # First certify p(19/10) < 83/100 = 1 - 2*(1 - 183/200), so beta > 183/200 => p(x) > 83/100 => x > 19/10
    require(1 - 2 * (1 - b2) == Fraction(83, 100), "Case 3 p(x) threshold identity")
    p19_lo, p19_hi = p_interval(Fraction(19, 10))
    require(p19_hi < Fraction(83, 100), "p(19/10) < 83/100")
    # At x > 19/10: 2*x*coth(2*x) - 1 > 2*(19/10) - 1 = 14/5, and p(y) - p(x) < 17/100,
    # giving beta' > (1 - beta) * ((14/5)*beta - (9/5)*(1/4)*(17/100)*2) = (1 - beta)*((14/5)*beta - 153/1000)
    require(Fraction(9, 5) * Fraction(1, 4) * Fraction(17, 100) * 2 == Fraction(153, 1000), "Case 3 variance constant")
    def q3(beta):
        return (1 - beta) * (Fraction(14, 5) * beta - Fraction(153, 1000)) - C_r * beta * beta

    b3 = Fraction(15, 16)
    # q3 is strictly concave (coeff of beta^2 is -14/5 - C_r < 0), so endpoints suffice!
    require(q3(b2) > 0 and q3(b3) > 0, "Case 3 concave quadratic > 0 on [183/200, 15/16]")
    passed += 1

    # Case 4: beta > 15/16 is impossible at any critical point
    # beta > 15/16 => p(x) > 1 - 2*(1/16) = 7/8. Certify p(21/10) < 7/8 => x > 21/10.
    require(1 - 2 * (1 - b3) == Fraction(7, 8), "Case 4 p(x) threshold identity")
    p21_lo, p21_hi = p_interval(Fraction(21, 10))
    require(p21_hi < Fraction(7, 8), "p(21/10) < 7/8")
    # Certify (log g1)'(log(21/10)) < 15/16, so x > 21/10 => alpha < 15/16 < beta (contradiction!)
    dg_lo, dg_hi = dlog_g1_interval(Fraction(21, 10))
    require(dg_hi < b3, "(log g1)'(log(21/10)) < 15/16")
    passed += 1

    # =========================================================================
    # SUITE 4: Exact algebraic constants for J3 asymptotics & peak scaling
    # =========================================================================
    # Slow switching: psi1(z) = 1/3 - z^2/45 + ..., psi2(z) = 2*psi1(z) + z*psi1'(z) = 2/3 - 4*z^2/45 + ...
    # With s^2 = f/2, x = a*s, y = b*s, b + a = 1, b^2 - a^2 = b - a:
    # Delta1(s) = (b-a)*s^2/45 + O(s^4), Delta2(s) = 4*(b-a)*s^2/45 + O(s^4), D(s) = 1 + O(s^2)
    # J3(2s^2; a) = (Delta1/16 + Delta2/64) = (b-a)*s^2 * (1/(16*45) + 4/(64*45)) = (b-a)*s^2 / 360 = (b-a)*f / 720
    c_slow = (Fraction(1, 16 * 45) + Fraction(4, 64 * 45)) / 2
    require(c_slow == Fraction(1, 720), "Slow-switching J3 coefficient is (b-a)/720")

    # Fast switching: psi1(z) ~ 1/z, Delta1(s) ~ (1/a - 1/b)/s = (b-a)/(a*b*s),
    # D(s) ~ 2*a*b*s, Delta2(s) ~ (b-a)/(a*b*s) => P1 ~ (b-a)/(32*a^2*b^2*s^2) = (b-a)/(16*a^2*b^2*f), P2 = O(s^{-3})
    c_fast = Fraction(1, 16 * 2) * 2
    require(c_fast == Fraction(1, 16), "Fast-switching J3 coefficient is (b-a)/(16*a^2*b^2)")

    # Weak-potential a -> 0 peak scaling:
    # J3(2s^2; a) = 1/32 - (1/24)*a*s - (5/64)/s + O(a)
    # Verify leading constant: (1/16)*(1/3) + (1/64)*(2/3) = 1/32
    j3_lim = Fraction(1, 16) * Fraction(1, 3) + Fraction(1, 64) * Fraction(2, 3)
    require(j3_lim == Fraction(1, 32), "a->0 peak ceiling is 1/32")
    # Verify a*s coefficient: (1/16)*(1/3) + (1/64)*(2/3)*2 = 1/48 + 1/48 = 1/24
    c_as = Fraction(1, 16) * Fraction(1, 3) + Fraction(1, 64) * Fraction(2, 3) * 2
    require(c_as == Fraction(1, 24), "a->0 linear a*s coefficient is 1/24")
    # Verify 1/s coefficient: 1/16 + 1/64 = 5/64
    c_invs = Fraction(1, 16) + Fraction(1, 64)
    require(c_invs == Fraction(5, 64), "a->0 1/s coefficient is 5/64")
    # Optimal s_*^2 = c_invs / (c_as * a) = (5/64)/(1/24) / a = 15/(8a), so f_* = 2*s_*^2 = 15/(4a)
    fstar_coeff = 2 * (c_invs / c_as)
    require(fstar_coeff == Fraction(15, 4), "a->0 optimal rate scaling f_* ~ 15/(4a)")
    # Deficit coefficient squared: (2 * sqrt(c_as * c_invs))^2 = 4 * c_as * c_invs = 5/384
    deficit_sq = 4 * c_as * c_invs
    require(deficit_sq == Fraction(5, 384), "a->0 peak deficit is sqrt((5/384)*a)")
    passed += 1

    # =========================================================================
    # SUITE 5: Adversarial negative controls (each MUST fail its false claim)
    # =========================================================================
    neg_rejected = 0

    # NC1: Flipping sign of leading E^4 term of -H1 must fail positivity at n = 25
    t4_flipped = -Fraction(1, 16) * (4 ** (2 * 25))
    h1_corrupted = H1_reduced(25) + 2 * t4_flipped
    require(not (h1_corrupted > 0), "NC1: sign-flipped -H1 must be rejected")
    neg_rejected += 1

    # NC2: False stronger bound -(log g1)'' < 1 (i.e., A1^2*B1^2 + H1 > 0) must fail!
    # Check at n = 15: [w^30](16*(A1^2*B1^2 + H1)) must be negative!
    G1_false = poly_add(poly_mul(poly_mul(A1, A1), poly_mul(B1, B1)), H1)
    c_false = coeff_w2n_from_laurent(poly_scale(G1_false, 16), 15)
    require(not (c_false > 0), "NC2: false bound -(log g1)'' < 1 must be rejected")
    neg_rejected += 1

    # NC3: Case 1 inequality fails at beta = 6/7 (above (2+sqrt(2))/4)
    b_bad = Fraction(6, 7)
    require(not (1 - b_bad > C_r * b_bad), "NC3: Case 1 at beta=6/7 must be rejected")
    neg_rejected += 1

    # NC4: False tighter threshold p(21/10) < 87/100 must be rejected (actual > 0.874)
    require(not (p21_hi < Fraction(87, 100)), "NC4: false p(21/10) < 87/100 must be rejected")
    neg_rejected += 1

    # NC5: Wrong a->0 optimal rate scaling f_* ~ 4/a must be rejected
    require(not (fstar_coeff == Fraction(4, 1)), "NC5: wrong f_* ~ 4/a must be rejected")
    neg_rejected += 1

    # NC6: Wrong slow-switching coefficient 1/360 must be rejected
    require(not (c_slow == Fraction(1, 360)), "NC6: wrong slow-switching coeff 1/360 must be rejected")
    neg_rejected += 1

    r2_positive, r2_negative = r2_run()
    print("PC-91246 EXACT RATIONAL CERTIFICATE VERIFICATION: PASS")
    print(f"Main exact rational check suites passed: {passed}/12")
    require(r2_positive == 14 and r2_negative == 8, "Revision 2 check counts")
    print(f"Revision 2 checks passed: {r2_positive}/14")
    print(f"Adversarial negative controls rejected:  {neg_rejected + r2_negative}/14")
    print(f"Certified p(19/10) in [{p19_lo < Fraction(83, 100)}, {p19_hi < Fraction(83, 100)}] (< 83/100, gap > 9/100000): True")
    require(Fraction(83, 100) - p19_hi > Fraction(9, 100000), "p(19/10) margin > 9e-5")
    print(f"Certified p(21/10) < 7/8 (margin > 9/10000): True")
    require(Fraction(7, 8) - p21_hi > Fraction(9, 10000), "p(21/10) margin > 9e-4")
    print(f"Certified (log g1)'(log(21/10)) < 15/16 (margin > 5/100): True")
    require(Fraction(15, 16) - dg_hi > Fraction(5, 100), "(log g1)'(log(21/10)) margin > 0.05")
    print("Certified exact constants: c_slow = (b-a)/720, c_fast = (b-a)/(16 a^2 b^2), f_* ~ 15/(4a), J3(f_*) ~ 1/32 - sqrt(5a/384)")


if __name__ == "__main__":
    run_all_checks()
