#!/usr/bin/env python3
"""
Exact rational / algebraic certificate verifier for PC-90892:
  Does the binary-polyhedral family of two-mode bosonic loss codes exist at
  photon number n_d = ceil((3 d^2 + 1) / 4) for every distance d >= 2?

Pure Python 3 standard library (sys, fractions, functools only). Zero external
packages. Zero floating-point arithmetic, no timing output.

Revision 2 (2026-12-28) adds P19-P22 and N13-N15 answering the maintainer review on
OpenRSI-Foundation/physics-commons#8536: an exact rank certificate for the reduced
constraint matrices (point 1) and exact identifications with the constructions of
Giannisis Manes, Subramanian and Jiang, arXiv:2610.00561 [GMSJ] (point 2).
Run "python3 verify_certificate.py --extended" to extend the P19 rank certificate
from 2 <= d <= 8 to 2 <= d <= 10 (slower; not used for check_output.txt).
"""
import sys
from fractions import Fraction
from functools import lru_cache

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

EXTENDED = "--extended" in sys.argv[1:]


def factorial(N):
    r = 1
    for j in range(2, N + 1):
        r *= j
    return r


def comb(N, K):
    if K < 0 or K > N:
        return 0
    r = 1
    for j in range(K):
        r = r * (N - j) // (j + 1)
    return r


# =============================================================================
# Exact Algebraic Number Field Arithmetic: Q(sqrt(5)) and Q(i, sqrt(7))
# =============================================================================

class QSqrt:
    """Exact element a + b*sqrt(D) in Q(sqrt(D)) for squarefree integer D."""
    __slots__ = ("a", "b", "D")

    def __init__(self, a=0, b=0, D=5):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.D = int(D)

    def __radd__(self, o):
        return self.__add__(o)

    def __add__(self, o):
        if isinstance(o, (int, Fraction)):
            return QSqrt(self.a + o, self.b, self.D)
        assert self.D == o.D
        return QSqrt(self.a + o.a, self.b + o.b, self.D)

    def __sub__(self, o):
        if isinstance(o, (int, Fraction)):
            return QSqrt(self.a - o, self.b, self.D)
        assert self.D == o.D
        return QSqrt(self.a - o.a, self.b - o.b, self.D)

    def __neg__(self):
        return QSqrt(-self.a, -self.b, self.D)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            return QSqrt(self.a * o, self.b * o, self.D)
        assert self.D == o.D
        return QSqrt(self.a * o.a + self.D * self.b * o.b,
                     self.a * o.b + self.b * o.a, self.D)

    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            return QSqrt(self.a / o, self.b / o, self.D)
        assert self.D == o.D
        norm = o.a * o.a - self.D * o.b * o.b
        assert norm != 0
        return QSqrt((self.a * o.a - self.D * self.b * o.b) / norm,
                     (self.b * o.a - self.a * o.b) / norm, self.D)

    def __eq__(self, o):
        if isinstance(o, (int, Fraction)):
            return self.a == o and self.b == 0
        return self.D == o.D and self.a == o.a and self.b == o.b

    def is_zero(self):
        return self.a == 0 and self.b == 0


class QiSqrt:
    """Exact element (a + b*sqrt(D)) + i*(c + d*sqrt(D)) in Q(i, sqrt(D))."""
    __slots__ = ("re", "im", "D")

    def __init__(self, re=None, im=None, D=7):
        self.D = int(D)
        if re is None:
            self.re = QSqrt(0, 0, self.D)
        elif isinstance(re, QSqrt):
            assert re.D == self.D
            self.re = re
        else:
            self.re = QSqrt(re, 0, self.D)
        if im is None:
            self.im = QSqrt(0, 0, self.D)
        elif isinstance(im, QSqrt):
            assert im.D == self.D
            self.im = im
        else:
            self.im = QSqrt(im, 0, self.D)

    def __add__(self, o):
        if isinstance(o, (int, Fraction, QSqrt)):
            o = QiSqrt(o, 0, self.D)
        assert self.D == o.D
        return QiSqrt(self.re + o.re, self.im + o.im, self.D)

    def __sub__(self, o):
        if isinstance(o, (int, Fraction, QSqrt)):
            o = QiSqrt(o, 0, self.D)
        assert self.D == o.D
        return QiSqrt(self.re - o.re, self.im - o.im, self.D)

    def __neg__(self):
        return QiSqrt(-self.re, -self.im, self.D)

    def __mul__(self, o):
        if isinstance(o, (int, Fraction, QSqrt)):
            o = QiSqrt(o, 0, self.D)
        assert self.D == o.D
        return QiSqrt(self.re * o.re - self.im * o.im,
                      self.re * o.im + self.im * o.re, self.D)

    def conj(self):
        return QiSqrt(self.re, -self.im, self.D)

    def __eq__(self, o):
        if isinstance(o, (int, Fraction, QSqrt)):
            o = QiSqrt(o, 0, self.D)
        return self.D == o.D and self.re == o.re and self.im == o.im

    def is_zero(self):
        return self.re.is_zero() and self.im.is_zero()


def qpow(z, k, one):
    res = one
    for _ in range(k):
        res = res * z
    return res


# =============================================================================
# Exact Character Theory of 2T (order 24), 2O (order 48), and 2I (order 120)
# =============================================================================

# Conjugacy class tables (all exact integers or exact Q(sqrt(5)) for 2I)
# 2T classes: (size, I_val_fn)
def chi_Vn_2T(n):
    # Classes: I (1), -I (1), ord4 (6), ord6 (8), ord3 (8)
    c_I = n + 1
    c_mI = (-(n + 1)) if (n % 2 == 1) else (n + 1)
    c4 = [1, 0, -1, 0][n % 4]
    c6 = [1, 1, 0, -1, -1, 0][n % 6]
    c3 = [1, -1, 0, 1, -1, 0][n % 6]
    return {"I": c_I, "mI": c_mI, "c4": c4, "c6": c6, "c3": c3}


SIZES_2T = {"I": 1, "mI": 1, "c4": 6, "c6": 8, "c3": 8}
CHI_2T_RHO4 = {"I": 2, "mI": -2, "c4": 0, "c6": 1, "c3": -1}
CHI_2T_RHO7 = {"I": 3, "mI": 3, "c4": -1, "c6": 0, "c3": 0}


def mult_2T(n, chi):
    v = chi_Vn_2T(n)
    num = sum(SIZES_2T[k] * chi[k] * v[k] for k in SIZES_2T)
    assert num % 24 == 0
    return num // 24


# 2O classes (order 48):
#   I (1), -I (1), Q8_ord4 (6), ord6 (8), ord3 (8), out_ord4 (12), ord8+ (6), ord8- (6)
# Note: on ord8+, chi_Vn = a + b*sqrt(2) where:
#   even n: [1, 1, -1, -1][(n//2) % 4] (pure integer, b=0)
#   odd n:  [1, 0, -1, 0][((n-1)//2) % 4] * sqrt(2) (pure sqrt(2), a=0)
SIZES_2O = {"I": 1, "mI": 1, "Q4": 6, "c6": 8, "c3": 8, "o4": 12, "c8p": 6, "c8m": 6}


@lru_cache(maxsize=None)
def chi_Vn_2O(n):
    c_I = n + 1
    c_mI = (-(n + 1)) if (n % 2 == 1) else (n + 1)
    c4 = [1, 0, -1, 0][n % 4]
    c6 = [1, 1, 0, -1, -1, 0][n % 6]
    c3 = [1, -1, 0, 1, -1, 0][n % 6]
    if n % 2 == 0:
        v8 = QSqrt([1, 1, -1, -1][(n // 2) % 4], 0, 2)
        v8m = v8
    else:
        s8 = [1, 0, -1, 0][((n - 1) // 2) % 4]
        v8 = QSqrt(0, s8, 2)
        v8m = QSqrt(0, -s8, 2)
    return {
        "I": QSqrt(c_I, 0, 2),
        "mI": QSqrt(c_mI, 0, 2),
        "Q4": QSqrt(c4, 0, 2),
        "c6": QSqrt(c6, 0, 2),
        "c3": QSqrt(c3, 0, 2),
        "o4": QSqrt(c4, 0, 2),
        "c8p": v8,
        "c8m": v8m,
    }


def _q2(a, b=0):
    return QSqrt(a, b, 2)


CHI_2O_SGN = {k: _q2(v) for k, v in [("I", 1), ("mI", 1), ("Q4", 1), ("c6", 1), ("c3", 1), ("o4", -1), ("c8p", -1), ("c8m", -1)]}
CHI_2O_RHO3 = {k: _q2(v) for k, v in [("I", 2), ("mI", 2), ("Q4", 2), ("c6", -1), ("c3", -1), ("o4", 0), ("c8p", 0), ("c8m", 0)]}
CHI_2O_RHO4 = {"I": _q2(2), "mI": _q2(-2), "Q4": _q2(0), "c6": _q2(1), "c3": _q2(-1), "o4": _q2(0), "c8p": _q2(0, 1), "c8m": _q2(0, -1)}
CHI_2O_RHO5 = {"I": _q2(2), "mI": _q2(-2), "Q4": _q2(0), "c6": _q2(1), "c3": _q2(-1), "o4": _q2(0), "c8p": _q2(0, -1), "c8m": _q2(0, 1)}
CHI_2O_T1 = {k: _q2(v) for k, v in [("I", 3), ("mI", 3), ("Q4", -1), ("c6", 0), ("c3", 0), ("o4", -1), ("c8p", 1), ("c8m", 1)]}


def mult_2O(n, chi):
    v = chi_Vn_2O(n)
    acc = _q2(0)
    for k, sz in SIZES_2O.items():
        acc = acc + chi[k] * v[k] * sz
    assert acc.b == 0 and acc.a.denominator == 1 and int(acc.a) % 48 == 0
    return int(acc.a) // 48


# 2I classes (order 120) in Q(sqrt(5)):
#   I (1), -I (1), ord4 (30), ord6 (20), ord3 (20),
#   ord10+ (12, tr=+phi), ord5- (12, tr=-phi), ord10- (12, tr=1/phi), ord5+ (12, tr=-1/phi)
def _q5(a, b=0):
    return QSqrt(a, b, 5)


PHI = _q5(Fraction(1, 2), Fraction(1, 2))       # (1 + sqrt(5))/2
INV_PHI = _q5(Fraction(-1, 2), Fraction(1, 2))  # (sqrt(5) - 1)/2 = 1/phi

SIZES_2I = {"I": 1, "mI": 1, "c4": 30, "c6": 20, "c3": 20, "c10a": 12, "c5a": 12, "c10b": 12, "c5b": 12}
CHI_2I_2 = {"I": _q5(2), "mI": _q5(-2), "c4": _q5(0), "c6": _q5(1), "c3": _q5(-1),
            "c10a": PHI, "c5a": -PHI, "c10b": INV_PHI, "c5b": -INV_PHI}
CHI_2I_2P = {"I": _q5(2), "mI": _q5(-2), "c4": _q5(0), "c6": _q5(1), "c3": _q5(-1),
             "c10a": -INV_PHI, "c5a": INV_PHI, "c10b": -PHI, "c5b": PHI}
CHI_2I_3 = {k: CHI_2I_2[k] * CHI_2I_2[k] - _q5(1) for k in SIZES_2I}
CHI_2I_3P = {k: CHI_2I_2P[k] * CHI_2I_2P[k] - _q5(1) for k in SIZES_2I}


def _chebyshev_U(n, x):
    """Exact Chebyshev polynomial U_n(x/2) where x = 2 cos(theta/2), so U_0=1, U_1=x, U_k = x U_{k-1} - U_{k-2}."""
    if n == 0:
        return _q5(1)
    if n == 1:
        return x
    u0, u1 = _q5(1), x
    for _ in range(2, n + 1):
        u0, u1 = u1, x * u1 - u0
    return u1


# Precompute period-10 tables for Chebyshev U_n on the 4 five-fold classes!
_U_10A = [_chebyshev_U(k, PHI) for k in range(10)]
_U_5A = [_chebyshev_U(k, -PHI) for k in range(10)]
_U_10B = [_chebyshev_U(k, INV_PHI) for k in range(10)]
_U_5B = [_chebyshev_U(k, -INV_PHI) for k in range(10)]


@lru_cache(maxsize=None)
def chi_Vn_2I(n):
    c_I = _q5(n + 1)
    c_mI = _q5(-(n + 1) if (n % 2 == 1) else (n + 1))
    c4 = _q5([1, 0, -1, 0][n % 4])
    c6 = _q5([1, 1, 0, -1, -1, 0][n % 6])
    c3 = _q5([1, -1, 0, 1, -1, 0][n % 6])
    return {
        "I": c_I, "mI": c_mI, "c4": c4, "c6": c6, "c3": c3,
        "c10a": _U_10A[n % 10],
        "c5a": _U_5A[n % 10],
        "c10b": _U_10B[n % 10],
        "c5b": _U_5B[n % 10],
    }


def mult_2I(n, chi):
    v = chi_Vn_2I(n)
    acc = _q5(0)
    for k, sz in SIZES_2I.items():
        acc = acc + chi[k] * v[k] * sz
    assert acc.b == 0 and acc.a.denominator == 1 and int(acc.a) % 120 == 0
    return int(acc.a) // 120


def n_of_d(d):
    return (3 * d * d + 1 + 3) // 4


def even_irrep_2O(r):
    if r % 2 == 1:
        return "rho3", CHI_2O_RHO3
    if r % 4 == 2:
        return "rho5", CHI_2O_RHO5
    return "rho4", CHI_2O_RHO4


# =============================================================================
# Exact Bargmann-Fock Polynomial Model & Photon-Loss Knill-Laflamme Checker
# =============================================================================

def deriv_poly(n, f, l1, l2, zero):
    k = l1 + l2
    m = n - k
    out = [zero] * (m + 1)
    for w in range(n + 1):
        a = n - w
        b = w
        if a >= l1 and b >= l2 and not _is_zero(f[w]):
            c = 1
            for j in range(l1):
                c *= (a - j)
            for j in range(l2):
                c *= (b - j)
            out[b - l2] = out[b - l2] + f[w] * c
    return out


def _is_zero(x):
    if isinstance(x, (int, Fraction)):
        return x == 0
    return x.is_zero()


def _conj(x):
    if isinstance(x, (int, Fraction, QSqrt)):
        return x
    return x.conj()


def inner_poly(n, f, g, zero):
    acc = zero
    for w in range(n + 1):
        if not _is_zero(f[w]) and not _is_zero(g[w]):
            wt = factorial(n - w) * factorial(w)
            acc = acc + _conj(f[w]) * g[w] * wt
    return acc


def check_kl_exact(n, f0, f1, d, zero):
    """Exact verification of photon-loss Knill-Laflamme conditions up to order d-1.
    Returns (passed: bool, checked_pairs: int, first_failure_or_None).
    Works for any orthogonal nonzero basis vectors f0, f1 (not necessarily equal norm):
      <df0, df0p>/N0 == <df1, df1p>/N1  <=>  m00 * N1 == m11 * N0
      <df0, df1p> == 0.
    """
    N0 = inner_poly(n, f0, f0, zero)
    N1 = inner_poly(n, f1, f1, zero)
    N01 = inner_poly(n, f0, f1, zero)
    if _is_zero(N0) or _is_zero(N1) or not _is_zero(N01):
        return False, 0, ("orthogonality/norm", N0, N1, N01)
    pairs = 0
    for k in range(0, d):
        for l1 in range(k + 1):
            l2 = k - l1
            df0 = deriv_poly(n, f0, l1, l2, zero)
            df1 = deriv_poly(n, f1, l1, l2, zero)
            for l1p in range(k + 1):
                l2p = k - l1p
                df0p = deriv_poly(n, f0, l1p, l2p, zero)
                df1p = deriv_poly(n, f1, l1p, l2p, zero)
                m00 = inner_poly(n - k, df0, df0p, zero)
                m11 = inner_poly(n - k, df1, df1p, zero)
                m01 = inner_poly(n - k, df0, df1p, zero)
                pairs += 1
                if not (m00 * N1 == m11 * N0 and _is_zero(m01)):
                    return False, pairs, (k, l1, l2, l1p, l2p)
    return True, pairs, None


def poly_su2_action(n, g, f, zero, one):
    """Apply R_n(g) to homogeneous polynomial f(x, y) = sum_w f[w] x^{n-w} y^w.
    (R_n(g) f)(x, y) = f(a x + c y, b x + d y) for g = [[a, b], [c, d]].
    """
    a, b = g[0][0], g[0][1]
    c, d = g[1][0], g[1][1]
    out = [zero] * (n + 1)
    for w in range(n + 1):
        if _is_zero(f[w]):
            continue
        p1 = [qpow(a, n - w - j, one) * qpow(c, j, one) * comb(n - w, j) for j in range(n - w + 1)]
        p2 = [qpow(b, w - k, one) * qpow(d, k, one) * comb(w, k) for k in range(w + 1)]
        for j in range(n - w + 1):
            for k in range(w + 1):
                out[j + k] = out[j + k] + f[w] * p1[j] * p2[k]
    return out


def vec_in_span_orth(n, v, f0, f1, zero):
    """Check whether v lies in span{f0, f1} using exact Bargmann inner product projection."""
    N0 = inner_poly(n, f0, f0, zero)
    N1 = inner_poly(n, f1, f1, zero)
    c0 = inner_poly(n, f0, v, zero)
    c1 = inner_poly(n, f1, v, zero)
    # Check v * N0 * N1 == f0 * (c0 * N1) + f1 * (c1 * N0)
    for w in range(n + 1):
        lhs = v[w] * N0 * N1
        rhs = f0[w] * c0 * N1 + f1[w] * c1 * N0
        if lhs != rhs:
            return False
    return True


def theta_poly(n, f):
    """Time-reversal Theta on C[x, y]_n: (Theta f)(x, y) = conj(f(-y, x)),
    so coefficient of x^{n-w} y^w is (-1)^w conj(f[n-w]).
    """
    return [_conj(f[n - w]) * ((-1) ** w) for w in range(n + 1)]


def spin_partner_poly(n, f):
    """C-linear spin-1/2 partner map R_n(Y) (up to sign): coefficient of x^{n-w} y^w is (-1)^{w+1} f[n-w]."""
    return [f[n - w] * ((-1) ** (w + 1)) for w in range(n + 1)]


# =============================================================================
# Build Exact Code Polynomials for d = 2, 3, 4
# =============================================================================

def code_d2():
    # n = 4, 2O, rho3: f0 = x^4 + y^4, f1 = x^2 y^2 (pure integers)
    f0 = [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
    f1 = [Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0)]
    return 4, f0, f1


def code_d3():
    # n = 7, 2T, rho4 over Q(sqrt(5)):
    # f0 = 7 (x^6 y - x^2 y^5) + sqrt(5) (7 x^4 y^3 + y^7)
    # f1 = Theta(f0)
    z = _q5(0)
    s5 = _q5(0, 1)
    f0 = [z] * 8
    f0[1] = _q5(7)
    f0[3] = s5 * 7
    f0[5] = _q5(-7)
    f0[7] = s5
    f1 = [-c for c in theta_poly(7, f0)]
    return 7, f0, f1


def code_d4():
    # n = 13, 2O, rho5 over Q(i, sqrt(7)):
    # u0 = x^13 - 26 x^9 y^4 - 39 x^5 y^8
    # u1 = 7 x^9 y^4 - 6 x^5 y^8 - x y^12
    # f0 = sqrt(7) u0 + 13 i u1,  f1 = Theta(f0)
    z = QiSqrt(0, 0, 7)
    s7 = QiSqrt(QSqrt(0, 1, 7), 0, 7)
    i13 = QiSqrt(0, 13, 7)
    f0 = [z] * 14
    f0[0] = s7
    f0[4] = s7 * (-26) + i13 * 7
    f0[8] = s7 * (-39) + i13 * (-6)
    f0[12] = i13 * (-1)
    f1 = spin_partner_poly(13, f0)
    return 13, f0, f1


# =============================================================================
# Revision 2 additions: exact constraint-rank certificate and literature identifications
# =============================================================================

# ---------------------------------------------------------------------------
# Exact rank of the symmetry-reduced KL constraint span (Revision 2, point 1)
# Gaussian integers/rationals are pairs (re, im); no floats anywhere.
# ---------------------------------------------------------------------------
def _gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _gadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _gconj(a):
    return (a[0], -a[1])


def _gpow(a, k):
    r = (1, 0)
    for _ in range(k):
        r = _gmul(r, a)
    return r


def _ipow(k):
    return [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4]


def _binom_row(N):
    row = [1]
    for j in range(N):
        row.append(row[-1] * (N - j) // (j + 1))
    return row


def _fact(N):
    r = 1
    for j in range(2, N + 1):
        r *= j
    return r


def _lin_pow(p, q, N):
    """Coefficient list of (p x + q y)^N in the basis x^{N-j} y^j."""
    row = _binom_row(N)
    return [_gmul(_gmul(_gpow(p, N - j), _gpow(q, j)), (row[j], 0)) for j in range(N + 1)]


def _act2(n, g2, f):
    """R_n(2g) f for a Gaussian-integer matrix g2 = 2g; equals 2^n R_n(g) f.
    (R_n(g) f)(x, y) = f(a x + c y, b x + d y)."""
    (a, b), (c, d) = g2
    out = [(0, 0)] * (n + 1)
    for w in range(n + 1):
        if f[w] == (0, 0):
            continue
        P = _lin_pow(a, c, n - w)
        Q = _lin_pow(b, d, w)
        for j in range(n - w + 1):
            if P[j] == (0, 0):
                continue
            pj = _gmul(f[w], P[j])
            for k in range(w + 1):
                if Q[k] != (0, 0):
                    out[j + k] = _gadd(out[j + k], _gmul(pj, Q[k]))
    return out


def _m2mul2(A, B):
    """(A B)/2 for Gaussian-integer 2x2 matrices that are 2x elements of 2O."""
    C = [[(0, 0), (0, 0)], [(0, 0), (0, 0)]]
    for i in range(2):
        for j in range(2):
            s = _gadd(_gmul(A[i][0], B[0][j]), _gmul(A[i][1], B[1][j]))
            assert s[0] % 2 == 0 and s[1] % 2 == 0
            C[i][j] = (s[0] // 2, s[1] // 2)
    return tuple(tuple(r) for r in C)


GEN2_X = (((0, 0), (0, -2)), ((0, -2), (0, 0)))
GEN2_Y = (((0, 0), (-2, 0)), ((2, 0), (0, 0)))
GEN2_T = (((1, -1), (-1, -1)), ((1, -1), (1, 1)))


def _group_2T():
    elems = {GEN2_X, GEN2_Y, GEN2_T}
    frontier = list(elems)
    while frontier:
        new = []
        for g in frontier:
            for h in (GEN2_X, GEN2_Y, GEN2_T):
                p = _m2mul2(g, h)
                if p not in elems:
                    elems.add(p)
                    new.append(p)
        frontier = new
    return sorted(elems)


def _gq_reduce(vec, basis):
    """Reduce vec (list of (Fraction, Fraction)) against echelon basis [(pivot, row)]."""
    v = list(vec)
    for piv, row in basis:
        c = v[piv]
        if c != (0, 0):
            v = [(v[t][0] - (c[0] * row[t][0] - c[1] * row[t][1]),
                  v[t][1] - (c[0] * row[t][1] + c[1] * row[t][0])) for t in range(len(v))]
    return v


def _gq_insert(vec, basis):
    v = _gq_reduce([(Fraction(a), Fraction(b)) for a, b in vec], basis)
    piv = next((t for t in range(len(v)) if v[t] != (0, 0)), None)
    if piv is None:
        return False
    a, b = v[piv]
    nn = a * a + b * b
    inv = (a / nn, -b / nn)
    row = [(x[0] * inv[0] - x[1] * inv[1], x[0] * inv[1] + x[1] * inv[0]) for x in v]
    newb = []
    for p2, r2 in basis:
        c = r2[piv]
        if c != (0, 0):
            r2 = [(r2[t][0] - (c[0] * row[t][0] - c[1] * row[t][1]),
                   r2[t][1] - (c[0] * row[t][1] + c[1] * row[t][0])) for t in range(len(row))]
        newb.append((p2, r2))
    newb.append((piv, row))
    basis[:] = newb
    return True


def _primitive(f):
    """Divide a Gaussian-integer vector by the gcd of its integer parts (keeps it integral)."""
    gg = 0
    for a, b in f:
        gg = _gcd(_gcd(gg, abs(a)), abs(b))
    if gg > 1:
        f = [(a // gg, b // gg) for a, b in f]
    return f


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def _span_add(vecs, f):
    """Add Gaussian-integer vector f to the list vecs if independent (exact)."""
    basis = []
    for v in vecs:
        assert _gq_insert(v, basis)
    return _gq_insert(f, basis)



def _pair_primitive(v, w):
    gg = 0
    for a, b in v + w:
        gg = _gcd(_gcd(gg, abs(a)), abs(b))
    if gg > 1:
        v = [(a // gg, b // gg) for a, b in v]
        w = [(a // gg, b // gg) for a, b in w]
    return v, w


def _vscale(c, v):
    return [_gmul(c, x) for x in v]


def _vadd(u, v):
    return [_gadd(a, b) for a, b in zip(u, v)]


def isotypic_pair(d):
    """Return (n, m, pairs, G): pairs = [(v_i, w_i)] with v_i spanning M (x) c_1 and
    w_i the equivariant partners spanning M (x) c_2, and G the C_d-invariant Gram matrix
    of the chosen model of C_d (Gaussian-integer entries)."""
    n = n_of_d(d)
    grp = _group_2T()
    assert len(grp) == 24
    if d % 2 == 1 or (d // 2) % 2 == 0:
        # C restricted to 2T is the defining representation rho(g) = g.
        # 24 * 2^n * E_ab = sum_g conj(2 g_ab) R_n(2g)   (integral form of the matrix units)
        def E(a, b, f):
            acc = [(0, 0)] * (n + 1)
            for g2 in grp:
                cf = _gconj(g2[a][b])
                if cf == (0, 0):
                    continue
                acc = _vadd(acc, _vscale(cf, _act2(n, g2, f)))
            return acc
        r = d // 2
        m = r * (r + 1) // 2 + 1 if d % 2 == 1 else (r * r) // 4 + 1
        V = []
        for w0 in range(n + 1):
            # e_1 is the -i eigenvector of XY = diag(-i, i); R(XY) x^{n-w}y^w = i^{3n-2w} x^{n-w}y^w
            if (3 * n - 2 * w0 - 3) % 4 != 0:
                continue
            mono = [(0, 0)] * (n + 1)
            mono[w0] = (1, 0)
            v = _primitive(E(0, 0, mono))
            if any(c != (0, 0) for c in v) and _span_add(V, v):
                V.append(v)
        if d % 2 == 0:
            # 2O: S = diag(zeta^-1, zeta), zeta = e^{i pi/4}; S' = zeta R(S) is Gaussian on odd n:
            # S' x^{n-w} y^w = i^{(1 + 2w - n)/2} x^{n-w} y^w.  C_d (x) e_1 is the sigma-eigenspace
            # of S' of dimension m_r (the other sign carries the other 2O irrep, multiplicity m_r - 1).
            Sp = [_ipow((1 + 2 * w - n) // 2) for w in range(n + 1)]
            found = []
            for sigma in (1, -1):
                Vs = []
                for v in V:
                    u = _primitive(_vadd(v, [_gmul((sigma, 0), _gmul(Sp[t], v[t])) for t in range(n + 1)]))
                    if any(c != (0, 0) for c in u) and _span_add(Vs, u):
                        Vs.append(u)
                found.append((sigma, Vs))
            dims = sorted(len(x[1]) for x in found)
            assert dims == [m - 1, m]
            V = next(x[1] for x in found if len(x[1]) == m)
        assert len(V) == m
        scale = (24 * 2 ** n, 0)
        pairs = [_pair_primitive(_vscale(scale, v), E(1, 0, v)) for v in V]
        G = (((1, 0), (0, 0)), ((0, 0), (1, 0)))
        return n, m, pairs, G
    # d = 4q + 2: C_d = rho3 factors through 2O / Q8 = S3.  Work on the Q8-fixed subspace.
    assert n % 2 == 0
    q = (d - 2) // 4
    m = q * q + q + 1
    def RX(f):
        return [_gmul(_ipow(-n), f[n - w]) for w in range(n + 1)]
    def RY(f):
        return [_gmul(((-1) ** (n - w), 0), f[n - w]) for w in range(n + 1)]
    def RXY(f):
        return [_gmul(_ipow(3 * n - 2 * w), f[w]) for w in range(n + 1)]
    def RS(f):
        return [_gmul(_ipow(w - n // 2), f[w]) for w in range(n + 1)]
    def RT(f):
        return _act2(n, GEN2_T, f)          # = 2^n R(T) f
    def Q8avg(f):
        acc = list(f)
        for op in (RX, RY, RXY):
            acc = _vadd(acc, op(f))
        # +/- versions coincide on even n since R(-I) = +1
        return acc
    # rational model of the 2-dim irrep of S3 = 2O/Q8: T -> t (3-cycle), S -> s (transposition)
    t = ((0, -1), (1, -1))
    s = ((0, 1), (1, 0))
    def mm(A, B):
        return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
    I2 = ((1, 0), (0, 1))
    assert mm(t, mm(t, t)) == I2 and mm(s, s) == I2 and mm(mm(s, t), mm(s, t)) == I2
    tt = mm(t, t)
    # group elements of S3 as (rho(h), operator scaled to 2^{2n} * R(h))
    def word(ops, f):
        for op in reversed(ops):
            f = op(f)
        return f
    pw = 2 ** n
    def sc(f, k):
        return [(a * k, b * k) for a, b in f]
    S3 = [
        (I2, lambda f: sc(f, pw * pw)),
        (t, lambda f: sc(RT(f), pw)),
        (tt, lambda f: RT(RT(f))),
        (s, lambda f: sc(RS(f), pw * pw)),
        (mm(s, t), lambda f: sc(RS(RT(f)), pw)),
        (mm(s, tt), lambda f: RS(RT(RT(f)))),
    ]
    def inv2(A):
        det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
        assert det in (1, -1)
        return ((A[1][1] * det, -A[0][1] * det), (-A[1][0] * det, A[0][0] * det))
    def E(a, b, f):
        # 3 * 2^{2n} * E_ab = sum_h rho(h^-1)_{ba} R(h)
        acc = [(0, 0)] * (n + 1)
        for rh, op in S3:
            cf = inv2(rh)[b][a]
            if cf != 0:
                acc = _vadd(acc, _vscale((cf, 0), op(f)))
        return acc
    V = []
    for w0 in range(n + 1):
        if (3 * n - 2 * w0) % 4 != 0:
            continue
        mono = [(0, 0)] * (n + 1)
        mono[w0] = (1, 0)
        f = Q8avg(mono)
        if all(c == (0, 0) for c in f):
            continue
        v = _primitive(E(0, 0, f))
        if any(c != (0, 0) for c in v) and _span_add(V, v):
            V.append(v)
    assert len(V) == m
    scale = (3 * 4 ** n, 0)
    pairs = [_pair_primitive(_vscale(scale, v), E(1, 0, v)) for v in V]
    return n, m, pairs, (((2, 0), (-1, 0)), ((-1, 0), (2, 0)))


def check_equivariance(d, n, pairs):
    """Exact check R(g)(v_i, w_i) = (v_i, w_i) rho_C(g) on generators of G_d."""
    if d % 2 == 1 or (d // 2) % 2 == 0:
        for g2 in (GEN2_X, GEN2_Y, GEN2_T):
            for v, w in pairs:
                gv = _act2(n, g2, v)
                gw = _act2(n, g2, w)
                # 2^n R(g) v = 2^{n-1} (g2_11 v + g2_21 w)
                h = 2 ** (n - 1)
                ev = _vadd(_vscale((h, 0), _vscale(g2[0][0], v)), _vscale((h, 0), _vscale(g2[1][0], w)))
                ew = _vadd(_vscale((h, 0), _vscale(g2[0][1], v)), _vscale((h, 0), _vscale(g2[1][1], w)))
                if gv != ev or gw != ew:
                    return False
        if d % 2 == 0:
            # S' = zeta R(S): S' v = sigma v, S' w = sigma i w with a common sigma
            Sp = [_ipow((1 + 2 * w - n) // 2) for w in range(n + 1)]
            sig = None
            for v, w in pairs:
                sv = [_gmul(Sp[t], v[t]) for t in range(n + 1)]
                sw = [_gmul(Sp[t], w[t]) for t in range(n + 1)]
                for sigma in (1, -1):
                    if sv == _vscale((sigma, 0), v) and sw == _vscale((0, sigma), w):
                        if sig is None:
                            sig = sigma
                        if sig != sigma:
                            return False
                        break
                else:
                    return False
        return True
    # rho3 branch: Q8 trivial, T -> t, S -> s
    t = ((0, -1), (1, -1))
    s = ((0, 1), (1, 0))
    for v, w in pairs:
        if [_gmul(_ipow(-n), v[n - k]) for k in range(n + 1)] != v:
            return False
        if [_gmul(((-1) ** (n - k), 0), v[n - k]) for k in range(n + 1)] != v:
            return False
        Tv, Tw = _act2(n, GEN2_T, v), _act2(n, GEN2_T, w)
        pw = 2 ** n
        if Tv != _vadd(_vscale((pw * t[0][0], 0), v), _vscale((pw * t[1][0], 0), w)):
            return False
        if Tw != _vadd(_vscale((pw * t[0][1], 0), v), _vscale((pw * t[1][1], 0), w)):
            return False
        Sv = [_gmul(_ipow(k - n // 2), v[k]) for k in range(n + 1)]
        Sw = [_gmul(_ipow(k - n // 2), w[k]) for k in range(n + 1)]
        if Sv != _vadd(_vscale((s[0][0], 0), v), _vscale((s[1][0], 0), w)):
            return False
        if Sw != _vadd(_vscale((s[0][1], 0), v), _vscale((s[1][1], 0), w)):
            return False
    return True


def _gderiv(n, f, l1, l2):
    out = [(0, 0)] * (n - l1 - l2 + 1)
    for w in range(n + 1):
        a, b = n - w, w
        if a >= l1 and b >= l2 and f[w] != (0, 0):
            c = 1
            for j in range(l1):
                c *= (a - j)
            for j in range(l2):
                c *= (b - j)
            out[b - l2] = _gadd(out[b - l2], (f[w][0] * c, f[w][1] * c))
    return out


def _ginner(n, f, g, facts):
    re = 0
    im = 0
    for w in range(n + 1):
        a, b = f[w]
        c, e = g[w]
        if (a or b) and (c or e):
            wt = facts[n - w] * facts[w]
            re += (a * c + b * e) * wt
            im += (a * e - b * c) * wt
    return (re, im)


def constraint_rank(d, n, m, pairs, G, kmax=None, bound=None):
    """Exact complex dimension of the span of the reduced KL constraint matrices.
    For each loss pair (L, L') of order k <= kmax, form X_ab[i][j] = <L v_i^(a), L' v_j^(b)>
    and remove the trivial-isotypic part: Y = 2 det(G) X - tr(adj(G) X) G.  The span of all
    entries Y_ab (as m x m matrices) equals the complexified span of B_d; its dimension is
    returned (stopping early once the formal upper bound 2 m - 2 is reached)."""
    if kmax is None:
        kmax = d - 1
    facts = [_fact(j) for j in range(n + 1)]
    detG = G[0][0][0] * G[1][1][0] - G[0][1][0] * G[1][0][0]
    adj = ((G[1][1][0], -G[0][1][0]), (-G[1][0][0], G[0][0][0]))
    basis = []
    if bound is None:
        bound = 2 * m - 2
    vecs = [[p[0] for p in pairs], [p[1] for p in pairs]]
    for k in range(1, kmax + 1):
        ders = {}
        for l1 in range(k + 1):
            ders[l1] = [[_gderiv(n, f, l1, k - l1) for f in vecs[a]] for a in range(2)]
        for l1 in range(k + 1):
            for l1p in range(k + 1):
                X = [[[[_ginner(n - k, ders[l1][a][i], ders[l1p][b][j], facts) for j in range(m)]
                       for i in range(m)] for b in range(2)] for a in range(2)]
                for i in range(m):
                    for j in range(m):
                        tr = 0
                        tri = 0
                        for a in range(2):
                            for b in range(2):
                                tr += adj[a][b] * X[b][a][i][j][0]
                                tri += adj[a][b] * X[b][a][i][j][1]
                        for a in range(2):
                            for b in range(2):
                                x = X[a][b][i][j]
                                X[a][b][i][j] = (2 * detG * x[0] - tr * G[a][b][0], 2 * detG * x[1] - tri * G[a][b][0])
                for a in range(2):
                    for b in range(2):
                        flat = [X[a][b][i][j] for i in range(m) for j in range(m)]
                        if any(c != (0, 0) for c in flat):
                            _gq_insert(flat, basis)
                        if len(basis) == bound:
                            return len(basis)
    return len(basis)

# ---------------------------------------------------------------------------
# Exact multi-quadratic arithmetic: sum_k (re_k + i im_k) sqrt(k), k squarefree
# (used to compare with the closed-form codewords of arXiv:2610.00561 Sec. VII.3)
# ---------------------------------------------------------------------------
def _sqfree_split(N):
    """N = s^2 * k with k squarefree; returns (s, k)."""
    assert N > 0
    s, k, p = 1, 1, 2
    while p * p <= N:
        while N % (p * p) == 0:
            N //= p * p
            s *= p
        if N % p == 0:
            N //= p
            k *= p
        p += 1
    return s, k * N


class Rad:
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != (0, 0)}

    @staticmethod
    def sqrt(N, c=(1, 0)):
        s, k = _sqfree_split(N)
        return Rad({k: (Fraction(c[0]) * s, Fraction(c[1]) * s)})

    @staticmethod
    def const(a, b=0):
        return Rad({1: (Fraction(a), Fraction(b))})

    def __add__(self, o):
        t = dict(self.t)
        for k, (a, b) in o.t.items():
            x = t.get(k, (0, 0))
            t[k] = (x[0] + a, x[1] + b)
        return Rad(t)

    def __neg__(self):
        return Rad({k: (-a, -b) for k, (a, b) in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        t = {}
        for k1, (a1, b1) in self.t.items():
            for k2, (a2, b2) in o.t.items():
                g = _gcd(k1, k2)
                k = (k1 // g) * (k2 // g)
                re = (a1 * a2 - b1 * b2) * g
                im = (a1 * b2 + b1 * a2) * g
                x = t.get(k, (0, 0))
                t[k] = (x[0] + re, x[1] + im)
        return Rad(t)

    def is_zero(self):
        return not self.t

    def rational(self):
        """Return the value if it lies in Q, else None."""
        if not self.t:
            return Fraction(0)
        if set(self.t) == {1} and self.t[1][1] == 0:
            return self.t[1][0]
        return None


def _rq(p, q):
    return Rad.const(Fraction(p, q))


def gms_sec73_codeword(sign=1, cos_sign=-1):
    """|0_phi> of arXiv:2610.00561 Eq. (S274) in Fock amplitudes indexed by w (state |13-w, w>),
    with e^{i phi} = (cos_sign * 3 + sign * 7 sqrt(7) i) / (4 sqrt(22)), i.e. cos(phi) = cos_sign * 3/(4 sqrt(22))."""
    a = {0: Rad.sqrt(910) * _rq(1, 56), 4: Rad.sqrt(154) * _rq(-3, 56),
         8: Rad.sqrt(770) * _rq(-1, 56), 12: Rad.sqrt(70) * _rq(1, 56)}
    b = {0: Rad.sqrt(231) * _rq(1, 84), 4: Rad.sqrt(1365) * _rq(1, 84),
         8: Rad.sqrt(273) * _rq(-1, 28), 12: Rad.sqrt(3003) * _rq(-1, 84)}
    eiphi = (Rad.const(3 * cos_sign) + Rad.sqrt(7, (0, 7 * sign))) * Rad.sqrt(22) * _rq(1, 88)
    ca = Rad.sqrt(91) * _rq(1, 14)
    cb = Rad.sqrt(105) * _rq(1, 14) * eiphi
    return a, b, {w: ca * a[w] + cb * b[w] for w in a}, eiphi


def our_d4_fock():
    """Fock amplitudes of f0 = sqrt(7) u0 + 13 i u1 (coefficient c_w -> c_w sqrt((13-w)! w!))."""
    coeff = {0: Rad.sqrt(7), 4: Rad.sqrt(7, (-26, 0)) + Rad.const(0, 91),
             8: Rad.sqrt(7, (-39, 0)) + Rad.const(0, -78), 12: Rad.const(0, -13)}
    return {w: coeff[w] * Rad.sqrt(_fact(13 - w) * _fact(w)) for w in coeff}


def proportional(u, v):
    keys = sorted(set(u) | set(v))
    for i in keys:
        for j in keys:
            if not (u.get(i, Rad()) * v.get(j, Rad()) - u.get(j, Rad()) * v.get(i, Rad())).is_zero():
                return False
    return True


def fock_of_poly(n, coeffs):
    """Fock amplitudes {w: c_w sqrt((n-w)! w!)} of a polynomial with rational coefficients."""
    return {w: Rad.const(c) * Rad.sqrt(_fact(n - w) * _fact(w)) for w, c in enumerate(coeffs) if c != 0}


def jplus3_element(one, zero, n=13):
    """<one| J_+^3 |zero> for Fock-amplitude dicts indexed by w (state |n-w, w>), with
    J_+ = a_1^dagger a_2: J_+^3 |n-w, w> = sqrt((n-w+3)! w! / ((n-w)! (w-3)!)) |n-w+3, w-3>."""
    acc = Rad()
    for w, c in zero.items():
        if w < 3 or (w - 3) not in one:
            continue
        fac = Rad.sqrt(_fact(n - w + 3) * _fact(w) // (_fact(n - w) * _fact(w - 3)))
        o = one[w - 3]
        acc = acc + Rad({k: (x, -y) for k, (x, y) in o.t.items()}) * fac * c
    return acc


def swap_modes(v, n=13):
    return {n - w: c for w, c in v.items()}


def rconj(x):
    return Rad({k: (a, -b) for k, (a, b) in x.t.items()})


# =============================================================================
# Positive Certificates (P1 - P22) and Adversarial Negative Controls (N1 - N12)
# =============================================================================

def run_all():
    pos_passed = 0
    neg_passed = 0

    def record(kind, cid, desc, ok, detail=""):
        nonlocal pos_passed, neg_passed
        assert ok, f"FAILED {cid}: {desc} ({detail})"
        if kind == "P":
            pos_passed += 1
        else:
            neg_passed += 1
        print(f"  [PASS] {cid:3s} | {desc}" + (f" :: {detail}" if detail else ""))

    print("=== PC-90892 EXACT CERTIFICATE VERIFIER (ZERO FLOATS) ===")
    print("Positive Certificates (P1-P22):")

    # P1: Character orthogonality for 2T, 2O, 2I
    ok_2T = (
        sum(SIZES_2T.values()) == 24
        and sum(SIZES_2T[k] * CHI_2T_RHO4[k] ** 2 for k in SIZES_2T) == 24
        and sum(SIZES_2T[k] * CHI_2T_RHO7[k] ** 2 for k in SIZES_2T) == 24
        and all(CHI_2T_RHO4[k] ** 2 == 1 + CHI_2T_RHO7[k] for k in SIZES_2T)
    )
    ok_2O = (
        sum(SIZES_2O.values()) == 48
        and sum(CHI_2O_RHO3[k] * CHI_2O_RHO3[k] * SIZES_2O[k] for k in SIZES_2O) == _q2(48)
        and sum(CHI_2O_RHO4[k] * CHI_2O_RHO4[k] * SIZES_2O[k] for k in SIZES_2O) == _q2(48)
        and sum(CHI_2O_RHO5[k] * CHI_2O_RHO5[k] * SIZES_2O[k] for k in SIZES_2O) == _q2(48)
        and sum(CHI_2O_T1[k] * CHI_2O_T1[k] * SIZES_2O[k] for k in SIZES_2O) == _q2(48)
        and all(CHI_2O_RHO3[k] * CHI_2O_RHO3[k] == _q2(1) + CHI_2O_SGN[k] + CHI_2O_RHO3[k] for k in SIZES_2O)
        and all(CHI_2O_RHO4[k] * CHI_2O_RHO4[k] == _q2(1) + CHI_2O_T1[k] for k in SIZES_2O)
        and all(CHI_2O_RHO5[k] * CHI_2O_RHO5[k] == _q2(1) + CHI_2O_T1[k] for k in SIZES_2O)
    )
    ok_2I = (
        sum(SIZES_2I.values()) == 120
        and sum(CHI_2I_2[k] * CHI_2I_2[k] * SIZES_2I[k] for k in SIZES_2I) == _q5(120)
        and sum(CHI_2I_2P[k] * CHI_2I_2P[k] * SIZES_2I[k] for k in SIZES_2I) == _q5(120)
        and sum(CHI_2I_3[k] * CHI_2I_3[k] * SIZES_2I[k] for k in SIZES_2I) == _q5(120)
        and sum(CHI_2I_3P[k] * CHI_2I_3P[k] * SIZES_2I[k] for k in SIZES_2I) == _q5(120)
        and sum(CHI_2I_2[k] * CHI_2I_2P[k] * SIZES_2I[k] for k in SIZES_2I) == _q5(0)
    )
    record("P", "P1", "Exact character orthogonality & tensor squares for 2T, 2O, 2I",
           ok_2T and ok_2O and ok_2I, "|2T|=24, |2O|=48, |2I|=120")

    # P2: Theorem 1 (odd multiplicity)
    p2_ok = all(mult_2T(3 * r * (r + 1) + 1, CHI_2T_RHO4) == r * (r + 1) // 2 + 1 for r in range(1, 61))
    record("P", "P2", "Theorem 1: odd-d multiplicity m_r = r(r+1)/2 + 1 for 2T/rho4",
           p2_ok, "checked r=1..60 (d=3..121)")

    # P3: Theorem 1 (even multiplicity)
    p3_ok = True
    for r in range(1, 61):
        _, chi = even_irrep_2O(r)
        if mult_2O(3 * r * r + 1, chi) != (r * r) // 4 + 1:
            p3_ok = False
    record("P", "P3", "Theorem 1: even-d multiplicity m_r = floor(r^2/4) + 1 for 2O/C_d",
           p3_ok, "checked r=1..60 (d=2..120)")

    # P4: Theorem 1 (formal constraint balance K_d = 2*m_r - 2)
    p4_ok = True
    for d in range(2, 121):
        if d % 2 == 1:
            r = (d - 1) // 2
            m_r = r * (r + 1) // 2 + 1
            Kd = sum(mult_2T(2 * ell, CHI_2T_RHO7) for ell in range(1, d))
        else:
            r = d // 2
            m_r = (r * r) // 4 + 1
            if r % 2 == 1:
                Kd = sum(mult_2O(2 * ell, CHI_2O_SGN) + mult_2O(2 * ell, CHI_2O_RHO3) for ell in range(1, d))
            else:
                Kd = sum(mult_2O(2 * ell, CHI_2O_T1) for ell in range(1, d))
        if Kd != 2 * m_r - 2:
            p4_ok = False
    record("P", "P4", "Theorem 1 (= GMSJ Props. 2-3): formal count K_d = 2*m_r - 2 for all 2 <= d <= 120",
           p4_ok, "119 distances verified")

    # P5: Theorem 2 (Frobenius-Schur real-structure identity)
    # nu_2(rho3) = +1 (even n_d), nu_2(rho4) = nu_2(rho5) = -1 (odd n_d)
    # Verify exact Frobenius-Schur indicator nu_2(C) = (1/|G|) sum_{g in G} chi_C(g^2)
    # For 2T: g^2 classes: I->I (1), -I->I (1), ord4->-I (6), ord6->ord3 (8), ord3->ord3 (8)
    nu_2T_rho4 = (1 * 2 + 1 * 2 + 6 * (-2) + 8 * (-1) + 8 * (-1)) // 24
    # For 2O: g^2 classes: I->I (1), -I->I (1), Q8_ord4->-I (6), ord6->ord3 (8), ord3->ord3 (8),
    #                      out_ord4->-I (12), ord8+->Q8_ord4 (6), ord8-->Q8_ord4 (6)
    nu_2O_rho3 = (1 * 2 + 1 * 2 + 6 * 2 + 8 * (-1) + 8 * (-1) + 12 * 2 + 6 * 2 + 6 * 2) // 48
    nu_2O_rho4 = (1 * 2 + 1 * 2 + 6 * (-2) + 8 * (-1) + 8 * (-1) + 12 * (-2) + 6 * 0 + 6 * 0) // 48
    nu_2O_rho5 = nu_2O_rho4  # squares all lie in 2T where sgn = +1
    p5_ok = (
        nu_2T_rho4 == -1 and nu_2O_rho3 == 1 and nu_2O_rho4 == -1 and nu_2O_rho5 == -1
        and all(
            ((-1) ** n_of_d(d)) * (nu_2T_rho4 if d % 2 == 1 else (nu_2O_rho3 if (d // 2) % 2 == 1 else nu_2O_rho4)) == 1
            for d in range(2, 10)
        )
    )
    record("P", "P5", "Theorem 2: Frobenius-Schur real-structure identity Theta_H^2 * nu_2(C_d) = +1",
           p5_ok, "nu_2(rho3)=+1, nu_2(rho4)=nu_2(rho5)=-1")

    # P6: Theorem 2 (odd Theta-parity splitting)
    p6_ok = True
    for r in range(1, 61):
        d = 2 * r + 1
        m_r = r * (r + 1) // 2 + 1
        kp = sum(mult_2T(2 * ell, CHI_2T_RHO7) for ell in range(1, d, 2))
        km = sum(mult_2T(2 * ell, CHI_2T_RHO7) for ell in range(2, d, 2))
        if not (kp == m_r - 1 and km == m_r - 1):
            p6_ok = False
    record("P", "P6", "Theorem 2: odd-d formal parity counts K^+ = K^- = m_r - 1 = r(r+1)/2",
           p6_ok, "checked r=1..60 (d=3..121)")

    # P7: Theorem 2 (even d = 4q Theta-parity splitting)
    p7_ok = True
    for q in range(1, 31):
        d = 4 * q
        m_r = q * q + 1
        kp = sum(mult_2O(2 * ell, CHI_2O_T1) for ell in range(1, d, 2))
        km = sum(mult_2O(2 * ell, CHI_2O_T1) for ell in range(2, d, 2))
        if not (kp == q * (q + 1) and km == q * (q - 1) and kp - (m_r - 1) == q):
            p7_ok = False
    record("P", "P7", "Theorem 2: even d=4q formal parity counts K^+ = q(q+1) = (m_r-1)+q, K^- = q(q-1)",
           p7_ok, "checked q=1..30 (d=4..120)")

    # P8: Theorem 2 (even d = 4q+2 Theta-parity splitting)
    p8_ok = True
    for q in range(0, 31):
        d = 4 * q + 2
        m_r = q * q + q + 1
        kp = (sum(mult_2O(2 * ell, CHI_2O_SGN) for ell in range(1, d, 2))
              + sum(mult_2O(2 * ell, CHI_2O_RHO3) for ell in range(2, d, 2)))
        km = (sum(mult_2O(2 * ell, CHI_2O_SGN) for ell in range(2, d, 2))
              + sum(mult_2O(2 * ell, CHI_2O_RHO3) for ell in range(1, d, 2)))
        exc = (2 * q + 2) // 3
        if not (kp == q * q + q + exc and km == q * q + q - exc and (q == 0 or kp > m_r - 1)):
            p8_ok = False
    record("P", "P8", "Theorem 2: even d=4q+2 formal parity counts K^+ = q^2+q+floor((2q+2)/3) > m_r-1 (q>=1)",
           p8_ok, "checked q=0..30 (d=2..122)")

    # P9: Theorem 3 (d=2, n=4 exact integer code + 2O invariance + KL check)
    n2, f0_2, f1_2 = code_d2()
    ok_kl2, pairs2, _ = check_kl_exact(n2, f0_2, f1_2, 2, Fraction(0))
    # Verify 2O invariance under generators X, Y, T, S in Q(i, sqrt(2))!
    z2 = QiSqrt(0, 0, 2)
    o2 = QiSqrt(1, 0, 2)
    i2 = QiSqrt(0, 1, 2)
    h2 = QiSqrt(Fraction(1, 2), 0, 2)
    inv_s2 = QiSqrt(QSqrt(0, Fraction(1, 2), 2), 0, 2)  # 1/sqrt(2) = sqrt(2)/2
    X_2 = [[z2, -i2], [-i2, z2]]
    Y_2 = [[z2, -o2], [o2, z2]]
    T_2 = [[h2 * (o2 - i2), h2 * (-o2 - i2)], [h2 * (o2 - i2), h2 * (o2 + i2)]]
    S_2 = [[inv_s2 * (o2 - i2), z2], [z2, inv_s2 * (o2 + i2)]]
    f0_2q = [QiSqrt(c, 0, 2) for c in f0_2]
    f1_2q = [QiSqrt(c, 0, 2) for c in f1_2]
    inv2_ok = all(
        vec_in_span_orth(4, poly_su2_action(4, g, f, z2, o2), f0_2q, f1_2q, z2)
        for g in [X_2, Y_2, T_2, S_2] for f in [f0_2q, f1_2q]
    )
    record("P", "P9", "Theorem 3: d=2 (n=4, 2O, rho3) exact integer code & full KL check",
           ok_kl2 and inv2_ok, f"{pairs2} loss pairs verified, 2O-invariant")

    # P10: Theorem 3 (d=3, n=7 exact Q(sqrt(5)) code, 2T-equivariance & orthonormality)
    n3, f0_3, f1_3 = code_d3()
    z5 = QiSqrt(0, 0, 5)
    o5 = QiSqrt(1, 0, 5)
    i5 = QiSqrt(0, 1, 5)
    h5 = QiSqrt(Fraction(1, 2), 0, 5)
    X_5 = [[z5, -i5], [-i5, z5]]
    Y_5 = [[z5, -o5], [o5, z5]]
    T_5 = [[h5 * (o5 - i5), h5 * (-o5 - i5)], [h5 * (o5 - i5), h5 * (o5 + i5)]]
    f0_3q = [QiSqrt(c, 0, 5) for c in f0_3]
    f1_3q = [QiSqrt(c, 0, 5) for c in f1_3]
    # Check exact rho4 equivariance: R_7(g) f_a = sum_b g[b][a] f_b (exact spin-1/2 action!)
    eq3_ok = True
    for g in [X_5, Y_5, T_5]:
        gf0 = poly_su2_action(7, g, f0_3q, z5, o5)
        gf1 = poly_su2_action(7, g, f1_3q, z5, o5)
        for w in range(8):
            if gf0[w] != g[0][0] * f0_3q[w] + g[1][0] * f1_3q[w]:
                eq3_ok = False
            if gf1[w] != g[0][1] * f0_3q[w] + g[1][1] * f1_3q[w]:
                eq3_ok = False
    N0_3 = inner_poly(7, f0_3, f0_3, _q5(0))
    N1_3 = inner_poly(7, f1_3, f1_3, _q5(0))
    N01_3 = inner_poly(7, f0_3, f1_3, _q5(0))
    record("P", "P10", "Theorem 3: d=3 (n=7, 2T, rho4) exact Q(sqrt(5)) code, 2T-equivariant & equal-norm",
           eq3_ok and N0_3 == N1_3 and N01_3 == _q5(0), f"norm={N0_3.a}")

    # P11: Theorem 3 (d=3, n=7 full photon-loss KL check up to order 2)
    ok_kl3, pairs3, _ = check_kl_exact(n3, f0_3, f1_3, 3, _q5(0))
    record("P", "P11", "Theorem 3: d=3 (n=7) full exact photon-loss KL check over Q(sqrt(5))",
           ok_kl3, f"{pairs3} loss pairs verified for k=0,1,2")

    # P12: Theorem 3 (d=4, n=13 exact Q(i, sqrt(7)) code, 2O-equivariance & equal-norm)
    n4, f0_4, f1_4 = code_d4()
    z7 = QiSqrt(0, 0, 7)
    o7 = QiSqrt(1, 0, 7)
    i7 = QiSqrt(0, 1, 7)
    h7 = QiSqrt(Fraction(1, 2), 0, 7)
    X_7 = [[z7, -i7], [-i7, z7]]
    Y_7 = [[z7, -o7], [o7, z7]]
    T_7 = [[h7 * (o7 - i7), h7 * (-o7 - i7)], [h7 * (o7 - i7), h7 * (o7 + i7)]]
    # Check exact 2T equivariance on X, Y, T AND exact S-equivariance via S_rho5:
    # S acts on x^{13-w} y^w as e^{-i(13-2w)pi/4}, while rho5(S) = diag(-e^{-i pi/4}, -e^{i pi/4}).
    # Thus R_13(S) f_0 = rho5(S)_{00} f_0 <=> for every nonzero w in f_0: e^{-i(13-2w)pi/4} = -e^{-i pi/4}
    # <=> 13 - 2w - 1 == 4 (mod 8) <=> 12 - 2w == 4 (mod 8) <=> w == 0 (mod 4)!
    # And for f_1: 13 - 2w + 1 == 4 (mod 8) <=> 14 - 2w == 4 (mod 8) <=> w == 1 (mod 4)!
    eq4_2T = True
    for g in [X_7, Y_7, T_7]:
        gf0 = poly_su2_action(13, g, f0_4, z7, o7)
        gf1 = poly_su2_action(13, g, f1_4, z7, o7)
        for w in range(14):
            if gf0[w] != g[0][0] * f0_4[w] + g[1][0] * f1_4[w]:
                eq4_2T = False
            if gf1[w] != g[0][1] * f0_4[w] + g[1][1] * f1_4[w]:
                eq4_2T = False
    eq4_S = (
        all(f0_4[w].is_zero() for w in range(14) if w % 4 != 0)
        and all(f1_4[w].is_zero() for w in range(14) if w % 4 != 1)
    )
    N0_4 = inner_poly(13, f0_4, f0_4, z7)
    N1_4 = inner_poly(13, f1_4, f1_4, z7)
    N01_4 = inner_poly(13, f0_4, f1_4, z7)
    record("P", "P12", "Theorem 3: d=4 (n=13, 2O, rho5) exact Q(i,sqrt(7)) code, 2O-equivariant & equal-norm",
           eq4_2T and eq4_S and N0_4 == N1_4 and N01_4.is_zero(), f"norm={N0_4.re.a}")

    # P13: Theorem 3 (d=4, n=13 full photon-loss KL check up to order 3)
    ok_kl4, pairs4, _ = check_kl_exact(n4, f0_4, f1_4, 4, z7)
    record("P", "P13", "Theorem 3: d=4 (n=13) full exact photon-loss KL check over Q(i,sqrt(7))",
           ok_kl4, f"{pairs4} loss pairs verified for k=0,1,2,3")

    # P14: Theorem 4 (d=4 exact reduced matrices & nonzero resultant obstruction on RP^1)
    u0 = [Fraction(0)] * 14
    u0[0], u0[4], u0[8] = Fraction(1), Fraction(-26), Fraction(-39)
    u1 = [Fraction(0)] * 14
    u1[4], u1[8], u1[12] = Fraction(7), Fraction(-6), Fraction(-1)
    us = [u0, u1]
    J2_13 = Fraction(13 * 15, 4)
    Jz_u = [[u[w] * (Fraction(13, 2) - w) for w in range(14)] for u in us]
    T3_u = [[u[w] * (Fraction(13, 2) - w) * (5 * (Fraction(13, 2) - w) ** 2 - (3 * J2_13 - 1)) for w in range(14)] for u in us]
    Z13 = [[inner_poly(13, us[a], Jz_u[b], Fraction(0)) for b in range(2)] for a in range(2)]
    T313 = [[inner_poly(13, us[a], T3_u[b], Fraction(0)) for b in range(2)] for a in range(2)]
    # Check exact proportional reduced forms Z = [[507,-65],[-65,-21]], T3 = [[1183,325],[325,-49]]
    # Scale factors:
    sZ = Z13[0][0] / 507
    sT = T313[0][0] / 1183
    mat_ok = (
        Z13[0][1] == -65 * sZ and Z13[1][1] == -21 * sZ
        and T313[0][1] == 325 * sT and T313[1][1] == -49 * sT
    )
    a1, b1, c1 = 507, -65, -21
    a3, b3, c3 = 1183, 325, -49
    res_q1_q3 = (a1 * c3 - a3 * c1) ** 2 - 4 * (a1 * b3 - a3 * b1) * (b1 * c3 - b3 * c1)
    # Solve a + 2 b alpha + c R = 0
    det = 2 * b1 * c3 - 2 * b3 * c1
    alpha = Fraction(-a1 * c3 + a3 * c1, det)
    R = Fraction(2 * b1 * (-a3) - 2 * b3 * (-a1), det)
    beta2 = R - alpha * alpha
    record("P", "P14", "Theorem 4: d=4 exact resultant Res(q1,q3)=-9676466800 != 0 (no Theta-real code)",
           mat_ok and res_q1_q3 == -9676466800 and alpha == 0 and beta2 == Fraction(169, 7),
           f"alpha=0, beta^2=169/7, Res={res_q1_q3}")

    # P15: Theorem 5 (2I-enhancement mod 10, balanced classes d != 5 mod 10)
    p15_ok = True
    checked_bal = 0
    for d in range(3, 102, 2):
        if d % 10 == 5:
            continue
        nd = n_of_d(d)
        if d % 10 in (1, 9):
            m = mult_2I(nd, CHI_2I_2)
            K = sum(mult_2I(2 * ell, CHI_2I_3) for ell in range(1, d))
        else:
            m = mult_2I(nd, CHI_2I_2P)
            K = sum(mult_2I(2 * ell, CHI_2I_3P) for ell in range(1, d))
        if K != 2 * m - 2:
            p15_ok = False
        checked_bal += 1
    record("P", "P15", "Theorem 5: 2I formal balance K_2I = 2*m_2I - 2 for d = 1,3,7,9 (mod 10)",
           p15_ok, f"{checked_bal} odd distances verified up to d=101")

    # P16: Theorem 5 (2I-enhancement mod 10, obstructed class d = 5 mod 10)
    p16_ok = True
    checked_obs = 0
    for d in range(5, 106, 10):
        nd = n_of_d(d)
        m2 = mult_2I(nd, CHI_2I_2)
        K3 = sum(mult_2I(2 * ell, CHI_2I_3) for ell in range(1, d))
        m2p = mult_2I(nd, CHI_2I_2P)
        K3p = sum(mult_2I(2 * ell, CHI_2I_3P) for ell in range(1, d))
        if not (K3 == (2 * m2 - 2) + 1 and K3p == (2 * m2p - 2) + 1):
            p16_ok = False
        checked_obs += 1
    record("P", "P16", "Theorem 5: 2I formal count exceeds dof by +1 for both 2 and 2' at d = 5 (mod 10)",
           p16_ok, f"{checked_obs} distances d=5,15,...,105 verified")

    # P17: Theorem 6 (exact sub-threshold minimality of n_d for all 2 <= d <= 60)
    p17_ok = True
    for d in range(2, 61):
        nd = n_of_d(d)
        if d % 2 == 1:
            r = (d - 1) // 2
            Kd = r * (r + 1)
            n_min = next(n for n in range(1, nd + 2, 2) if 2 * mult_2T(n, CHI_2T_RHO4) - 2 >= Kd)
        else:
            r = d // 2
            _, chi = even_irrep_2O(r)
            Kd = 2 * ((r * r) // 4)
            start = 0 if r % 2 == 1 else 1
            n_min = next(n for n in range(start, nd + 2, 2) if 2 * mult_2O(n, chi) - 2 >= Kd)
        if n_min != nd:
            p17_ok = False
    record("P", "P17", "Theorem 6: n_d is the minimal matching-parity photon number with 2m-2 >= K_d (formal count)",
           p17_ok, "checked all 2 <= d <= 60")

    # P18: Theorem 7 (Exact Conditional Reduction — rank-1 SDP / moment-map witness at d=3 and d=4)
    # For d=3: s = (sqrt(7)/4, 3/4), X = s s^T = [[7/16, 3 sqrt(7)/16], [3 sqrt(7)/16, 9/16]], B1 = diag(3/2, -7/6)
    tr_X3 = Fraction(7, 16) + Fraction(9, 16)
    det_X3 = Fraction(7, 16) * Fraction(9, 16) - Fraction(9 * 7, 256)
    tr_BX3 = Fraction(3, 2) * Fraction(7, 16) + Fraction(-7, 6) * Fraction(9, 16)
    # For d=4 (in unnormalized basis {u0, u1}, X = s s^H with s = (1, i*13/sqrt(7))):
    # X = [[1, -i*13/sqrt(7)], [i*13/sqrt(7), 169/7]], det(X) = 169/7 - 169/7 = 0 (rank 1, PSD),
    # tr(Z X) = 507*1 + (-21)*(169/7) = 0, tr(T3 X) = 1183*1 + (-49)*(169/7) = 0
    tr_ZX4 = Fraction(507) + Fraction(-21) * Fraction(169, 7)
    tr_T3X4 = Fraction(1183) + Fraction(-49) * Fraction(169, 7)
    p18_ok = (tr_X3 == 1 and det_X3 == 0 and tr_BX3 == 0 and tr_ZX4 == 0 and tr_T3X4 == 0)
    record("P", "P18", "Theorem 7 (reformulation): rank-1 PSD moment-map witnesses X_d = |s_d><s_d| at d=3 and d=4",
           p18_ok, "tr(X)=1, det(X)=0, tr(B X)=0 exact")


    # P19: Revision 2, point 1 -- exact rank of the reduced KL constraint span.
    # For each d, build exact G_d-equivariant bases (v_i, w_i) of M_{C_d} (x) C_d, check equivariance
    # on generators, and compute dim span B_d from all photon-loss pairs of order 1..d-1.
    d_max = 10 if EXTENDED else 8
    rank_data = {}
    p19_ok = True
    rank_list = []
    for d in range(2, d_max + 1):
        n, m, pairs, G = isotypic_pair(d)
        r_half = d // 2
        m_formula = r_half * (r_half + 1) // 2 + 1 if d % 2 == 1 else (r_half * r_half) // 4 + 1
        if n != n_of_d(d) or m != m_formula or len(pairs) != m or not check_equivariance(d, n, pairs):
            p19_ok = False
        rk = constraint_rank(d, n, m, pairs, G)
        rank_list.append(rk)
        rank_data[d] = (n, m, pairs, G)
        if rk != 2 * m - 2:
            p19_ok = False
    record("P", "P19", "Point 1: reduced KL matrices linearly independent, dim B_d = K_d = 2*m_r - 2, for 2 <= d <= " + str(d_max),
           p19_ok, "ranks " + ",".join(str(x) for x in rank_list) + " for d=2.." + str(d_max) + "; equivariance exact")

    # P20: Revision 2, point 2 -- our d=4 codeword is GMSJ Sec. VII.3 |0_phi>, cos(phi) = -3/(4 sqrt(22))
    ours4 = our_d4_fock()
    a73, b73, p73, eiphi = gms_sec73_codeword(1, -1)
    cosphi = (eiphi + rconj(eiphi)) * _rq(1, 2)
    u0m1 = fock_of_poly(13, [1, 0, 0, 0, -33, 0, 0, 0, -33, 0, 0, 0, 1, 0])     # u0 - u1
    u0p13 = fock_of_poly(13, [1, 0, 0, 0, 65, 0, 0, 0, -117, 0, 0, 0, -13, 0])  # u0 + 13 u1
    p20_ok = (
        (eiphi * rconj(eiphi)).rational() == 1
        and (cosphi - Rad.sqrt(22) * _rq(-3, 88)).is_zero()
        and all(v.t.get(k, (0, 0))[1] == 0 for v in list(a73.values()) + list(b73.values()) for k in v.t)
        and proportional(a73, u0m1) and proportional(b73, u0p13)
        and proportional(ours4, p73)
    )
    record("P", "P20", "Point 2: d=4 codeword equals GMSJ Sec. VII.3 |0_phi> with cos(phi) = -3/(4 sqrt(22))",
           p20_ok, "GMSJ basis = real multiples of u0-u1, u0+13u1; f0 proportional to |0_phi> exactly")

    # P21: Revision 2, point 2 -- re-derive GMSJ Eq. (S279) and read off Theorem 4 from it
    one_a, one_b = swap_modes(a73), swap_modes(b73)
    M_aa = jplus3_element(one_a, a73)
    M_ab = jplus3_element(one_a, b73)
    M_ba = jplus3_element(one_b, a73)
    M_bb = jplus3_element(one_b, b73)
    def s279(e):
        return (Rad.const(91) * M_aa + Rad.const(105) * M_bb
                + Rad.sqrt(91 * 105) * (e * M_ab + rconj(e) * M_ba)) * _rq(1, 196)
    def s279_closed(e):
        return Rad.const(Fraction(975, 98)) * (Rad.const(3) + Rad.sqrt(22, (4, 0)) * (e + rconj(e)) * _rq(1, 2))
    test_phases = [eiphi, Rad.const(1), Rad.const(-1), Rad.const(0, 1), gms_sec73_codeword(-1, 1)[3]]
    p21_ok = (
        M_aa.rational() == Fraction(330, 7) and M_bb.rational() == Fraction(104, 7)
        and (M_ab - Rad.sqrt(4290, (Fraction(20, 7), 0))).is_zero()
        and (M_ba - Rad.sqrt(4290, (Fraction(20, 7), 0))).is_zero()
        and all((s279(e) - s279_closed(e)).is_zero() for e in test_phases)
        and s279(eiphi).is_zero()
        and not s279(Rad.const(1)).is_zero() and not s279(Rad.const(-1)).is_zero()
        and (cosphi * cosphi).rational() == Fraction(9, 352)
    )
    record("P", "P21", "Point 2: GMSJ Eq. (S279) re-derived exactly; Theta-real phases e^{i phi} = +1, -1 violate it (Theorem 4)",
           p21_ok, "matrix elements 330/7, 104/7, 20 sqrt(4290)/7; (975/98)(3 + 4 sqrt(22) cos phi)")

    # P22: Revision 2, point 2 -- d=2 code is the CLY code; d=3 code is 2I-invariant (irrep 2')
    cly0 = fock_of_poly(4, f0_2)
    cly1 = fock_of_poly(4, f1_2)
    cly_ok = (proportional(cly0, {0: Rad.const(1), 4: Rad.const(1)}) and proportional(cly1, {2: Rad.const(1)}))
    phi5 = QSqrt(Fraction(1, 2), Fraction(1, 2), 5)
    q00 = QiSqrt(phi5 * Fraction(1, 2), 0, 5)
    q01 = QiSqrt(QSqrt(Fraction(-1, 2), 0, 5), QSqrt(Fraction(1, 4), Fraction(-1, 4), 5), 5)
    q10 = QiSqrt(QSqrt(Fraction(1, 2), 0, 5), QSqrt(Fraction(1, 4), Fraction(-1, 4), 5), 5)
    Q5m = [[q00, q01], [q10, q00]]
    det_q5 = Q5m[0][0] * Q5m[1][1] - Q5m[0][1] * Q5m[1][0]
    inv_2I = all(vec_in_span_orth(7, poly_su2_action(7, Q5m, f, z5, o5), f0_3q, f1_3q, z5) for f in (f0_3q, f1_3q))
    N3q = inner_poly(7, f0_3q, f0_3q, z5)
    tr_q5 = (inner_poly(7, f0_3q, poly_su2_action(7, Q5m, f0_3q, z5, o5), z5)
             + inner_poly(7, f1_3q, poly_su2_action(7, Q5m, f1_3q, z5, o5), z5))
    two_prime_ok = tr_q5 == N3q * QiSqrt(-INV_PHI, 0, 5) and (q00 + q00) == QiSqrt(phi5, 0, 5)
    record("P", "P22", "Point 2: d=2 code = Chuang-Leung-Yamamoto code; d=3 code is 2I-invariant carrying 2'",
           cly_ok and det_q5 == QiSqrt(1, 0, 5) and inv_2I and two_prime_ok,
           "(|4,0>+|0,4>)/sqrt2, |2,2>; tr Q5 = phi on C^2 but -1/phi on the d=3 code")

    print("\nAdversarial Negative Controls (N1-N15):")

    # N1: d=2 code fails at k=2 (distance is exactly 2)
    ok_n1, _, fail_n1 = check_kl_exact(n2, f0_2, f1_2, 3, Fraction(0))
    record("N", "N1", "d=2 (n=4) code fails KL at order k=2 (distance strictly < 3)",
           not ok_n1 and fail_n1[0] == 2, f"first fail at {fail_n1}")

    # N2: d=3 code fails at k=3 (distance is exactly 3)
    ok_n2, _, fail_n2 = check_kl_exact(n3, f0_3, f1_3, 4, _q5(0))
    record("N", "N2", "d=3 (n=7) code fails KL at order k=3 (distance strictly < 4)",
           not ok_n2 and fail_n2[0] == 3, f"first fail at {fail_n2}")

    # N3: d=4 code fails at k=4 (distance is exactly 4)
    ok_n3, _, fail_n3 = check_kl_exact(n4, f0_4, f1_4, 5, z7)
    record("N", "N3", "d=4 (n=13) code fails KL at order k=4 (distance strictly < 5)",
           not ok_n3 and fail_n3[0] == 4, f"first fail at {fail_n3}")

    # N4: Perturbed d=3 code (sqrt(5) -> 2) fails at k=1
    f0_3_bad = list(f0_3)
    f0_3_bad[3] = _q5(14)
    f0_3_bad[7] = _q5(2)
    f1_3_bad = theta_poly(7, f0_3_bad)
    ok_n4, _, fail_n4 = check_kl_exact(7, f0_3_bad, f1_3_bad, 3, _q5(0))
    record("N", "N4", "Perturbed d=3 (n=7) coefficient (sqrt(5) -> 2) fails KL at k=1",
           not ok_n4 and fail_n4[0] == 1, f"first fail at {fail_n4}")

    # N5: Perturbed d=4 code (13i -> 12i) fails at k=1
    f0_4_bad = [z7] * 14
    s7 = QiSqrt(QSqrt(0, 1, 7), 0, 7)
    i12 = QiSqrt(0, 12, 7)
    f0_4_bad[0] = s7
    f0_4_bad[4] = s7 * (-26) + i12 * 7
    f0_4_bad[8] = s7 * (-39) + i12 * (-6)
    f0_4_bad[12] = i12 * (-1)
    f1_4_bad = spin_partner_poly(13, f0_4_bad)
    ok_n5, _, fail_n5 = check_kl_exact(13, f0_4_bad, f1_4_bad, 4, z7)
    record("N", "N5", "Perturbed d=4 (n=13) coefficient (13i -> 12i) fails KL at k=1",
           not ok_n5 and fail_n5[0] == 1, f"first fail at {fail_n5}")

    # N6: Purely Theta-real d=4 trial (13i -> 13) fails KL at k=1 (Theorem 4 witness)
    f0_4_re = [z7] * 14
    r13 = QiSqrt(13, 0, 7)
    f0_4_re[0] = s7
    f0_4_re[4] = s7 * (-26) + r13 * 7
    f0_4_re[8] = s7 * (-39) + r13 * (-6)
    f0_4_re[12] = r13 * (-1)
    f1_4_re = spin_partner_poly(13, f0_4_re)
    ok_n6, _, fail_n6 = check_kl_exact(13, f0_4_re, f1_4_re, 4, z7)
    record("N", "N6", "Purely Theta-real d=4 trial (13i -> 13) fails KL at k=1",
           not ok_n6 and fail_n6[0] == 1, f"first fail at {fail_n6}")

    # N7: Wrong 2O irrep at d=4 (rho4 instead of rho5) is strictly overdetermined
    m_13_rho4 = mult_2O(13, CHI_2O_RHO4)
    record("N", "N7", "Wrong 2O irrep at d=4 (n=13, rho4 instead of rho5): 2m-2 < K_4",
           2 * m_13_rho4 - 2 < 2, f"m(13,rho4)={m_13_rho4}, 2m-2={2*m_13_rho4-2} < 2")

    # N8: Wrong 2O irrep at d=8 (rho5 instead of rho4) is strictly overdetermined
    m_49_rho5 = mult_2O(49, CHI_2O_RHO5)
    record("N", "N8", "Wrong 2O irrep at d=8 (n=49, rho5 instead of rho4): 2m-2 < K_8",
           2 * m_49_rho5 - 2 < 8, f"m(49,rho5)={m_49_rho5}, 2m-2={2*m_49_rho5-2} < 8")

    # N9: Sub-threshold n = n_d - 2 is strictly overdetermined for d = 3..10
    n9_ok = True
    for d in range(3, 11):
        nd = n_of_d(d)
        if d % 2 == 1:
            r = (d - 1) // 2
            Kd = r * (r + 1)
            m_sub = mult_2T(nd - 2, CHI_2T_RHO4)
        else:
            r = d // 2
            _, chi = even_irrep_2O(r)
            Kd = 2 * ((r * r) // 4)
            m_sub = mult_2O(nd - 2, chi)
        if not (2 * m_sub - 2 < Kd):
            n9_ok = False
    record("N", "N9", "Sub-threshold n = n_d - 2 formally overdetermined (count) for all d=3..10",
           n9_ok, "2m(n_d-2, C_d) - 2 < K_d for every d=3..10")

    # N10: 2I-enhancement fails balance at d=5 (n=19) and d=15 (n=169)
    n10_ok = True
    for d in (5, 15):
        nd = n_of_d(d)
        m2 = mult_2I(nd, CHI_2I_2)
        K3 = sum(mult_2I(2 * ell, CHI_2I_3) for ell in range(1, d))
        m2p = mult_2I(nd, CHI_2I_2P)
        K3p = sum(mult_2I(2 * ell, CHI_2I_3P) for ell in range(1, d))
        if not (K3 > 2 * m2 - 2 and K3p > 2 * m2p - 2):
            n10_ok = False
    record("N", "N10", "2I formal count exceeds dof at d=5 (n=19) and d=15 (n=169)",
           n10_ok, "both 2 and 2' exceed dof by +1")

    # N11: Even-d Theta-real slice strictly overdetermined at d=4, 6, 8, 10, 12
    n11_ok = True
    for d in (4, 6, 8, 10, 12):
        r = d // 2
        m_r = (r * r) // 4 + 1
        if r % 2 == 0:
            kp = sum(mult_2O(2 * ell, CHI_2O_T1) for ell in range(1, d, 2))
        else:
            kp = (sum(mult_2O(2 * ell, CHI_2O_SGN) for ell in range(1, d, 2))
                  + sum(mult_2O(2 * ell, CHI_2O_RHO3) for ell in range(2, d, 2)))
        if not (kp > m_r - 1):
            n11_ok = False
    record("N", "N11", "Even-d Theta-real slice formal count K^+ > m_r - 1 for d=4,6,8,10,12",
           n11_ok, "excess = 1, 1, 2, 2, 3")

    # N12: Non-orthogonal basis rejection check at n=4
    f1_nonorth = [f0_2[w] + f1_2[w] for w in range(5)]
    ok_n12, _, fail_n12 = check_kl_exact(4, f0_2, f1_nonorth, 2, Fraction(0))
    record("N", "N12", "Non-orthogonal basis (f0, f0+f1) rejected by KL checker at n=4",
           not ok_n12 and fail_n12[0] == "orthogonality/norm", "orthogonality gate active")


    # N13: superseded inference "multiplicity count = dimension" fails in general:
    # at n = 7 (2T, rho4, m = 2) with loss orders <= 4 the formal count is 6 but B lives in Herm(2).
    n7, m7, pairs7, G7 = rank_data[3]
    formal7 = sum(mult_2T(2 * ell, CHI_2T_RHO7) for ell in range(1, 5))
    rk7 = constraint_rank(3, n7, m7, pairs7, G7, kmax=4, bound=m7 * m7)
    record("N", "N13", "Formal count is only an upper bound: n=7, loss orders <= 4 has count 6 but exact rank 4",
           formal7 == 6 and rk7 == 4 and rk7 < formal7, "count=" + str(formal7) + ", rank=" + str(rk7))

    # N14: the rank certificate is not vacuous: dropping the top loss order k = d-1 loses rank
    n14_ok = True
    drops = []
    for d in range(3, d_max + 1):
        n, m, pairs, G = rank_data[d]
        rk = constraint_rank(d, n, m, pairs, G, kmax=d - 2)
        drops.append(rk)
        if not rk < 2 * m - 2:
            n14_ok = False
    record("N", "N14", "Dropping loss order k=d-1 gives rank < 2*m_r - 2 for 3 <= d <= " + str(d_max),
           n14_ok, "ranks " + ",".join(str(x) for x in drops))

    # N15: the d=4 identification is sharp: f0 is not the other GMSJ branches
    n15_ok = all(not proportional(ours4, gms_sec73_codeword(sg, cs)[2]) for sg, cs in ((1, 1), (-1, -1), (-1, 1)))
    record("N", "N15", "d=4 codeword is not GMSJ |0_phi'> for the other sign choices of phi'",
           n15_ok, "only e^{i phi} = (-3 + 7 sqrt(7) i)/(4 sqrt(22)) matches f0; its conjugate is the other solution in Theorem 4")

    print(f"\nSUMMARY: {pos_passed}/22 positive certificates PASSED, {neg_passed}/15 negative controls PASSED.")
    assert pos_passed == 22 and neg_passed == 15


if __name__ == "__main__":
    run_all()
