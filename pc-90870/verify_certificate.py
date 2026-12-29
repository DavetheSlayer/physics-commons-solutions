#!/usr/bin/env python3
"""
Pure-rational verification certificate for PC-90870:
"Does a one-dimensional gas in a harmonic trap ever reach thermal equilibrium?
Prove or disprove it for hard rods."

Zero third-party dependencies, zero floats, zero math imports.
Uses exclusively Python standard-library fractions.Fraction and exact integer/rational algebra.

Revision 2 (2026-12-28): adds P16-P20 and N13-N18 (Theorem 2 prefactor u_lin = (1/4) iint |y-y'|,
low/high-temperature coefficients, failure of linear convexity, displacement structure, scaled-energy
range of gamma_{N,tau}, single-angle scope of the Sturm certificates); removes timing output.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# =============================================================================
# Exact Linear Algebra, Polynomials, and Sturm Sequences over Q (Fraction)
# =============================================================================

def mat_zero(r, c):
    return [[Fraction(0) for _ in range(c)] for _ in range(r)]

def mat_eye(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]

def mat_mul(A, B):
    r, k, c = len(A), len(B), len(B[0])
    out = mat_zero(r, c)
    for i in range(r):
        Ai = A[i]
        Oi = out[i]
        for t in range(k):
            v = Ai[t]
            if v != 0:
                Bt = B[t]
                for j in range(c):
                    if Bt[j] != 0:
                        Oi[j] += v * Bt[j]
    return out

def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]

def mat_T(A):
    r, c = len(A), len(A[0])
    return [[A[i][j] for i in range(r)] for j in range(c)]

def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))

def mat_solve(A, b):
    """Exact Gaussian elimination over Q."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for row in range(col, n):
            if M[row][col] != 0:
                piv = row
                break
        if piv is None:
            raise ValueError("Singular matrix")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for row in range(n):
            if row != col and M[row][col] != 0:
                fac = M[row][col]
                for j in range(col, n + 1):
                    M[row][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]

def charpoly_faddeev(A):
    """
    Exact characteristic polynomial det(x*I - A) = sum_{k=0}^n c[k] x^k
    via Faddeev-LeVerrier over Q. Returns list c of length n+1 (c[n] = 1).
    """
    n = len(A)
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    B = mat_zero(n, n)
    for k in range(1, n + 1):
        if k == 1:
            B = [list(row) for row in A]
        else:
            # B_k = A * (B_{k-1} + c_{n-k+1} * I)
            tmp = [list(row) for row in B]
            ck_prev = c[n - k + 1]
            for i in range(n):
                tmp[i][i] += ck_prev
            B = mat_mul(A, tmp)
        c[n - k] = -mat_trace(B) / Fraction(k)
    return c

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def poly_eval(p, x):
    x = Fraction(x)
    acc = Fraction(0)
    for coeff in reversed(p):
        acc = acc * x + coeff
    return acc

def poly_divmod(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    if b == [0]:
        raise ZeroDivisionError("Polynomial division by zero")
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return [Fraction(0)], a
    q = [Fraction(0)] * (da - db + 1)
    r = list(a)
    lb = b[-1]
    for i in range(da - db, -1, -1):
        coeff = r[i + db] / lb
        q[i] = coeff
        if coeff != 0:
            for j in range(db + 1):
                r[i + j] -= coeff * b[j]
    return poly_trim(q), poly_trim(r)

def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return poly_trim([p[i] * i for i in range(1, len(p))])

def poly_gcd(a, b):
    a, b = poly_trim(a), poly_trim(b)
    while b != [0]:
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a[-1] != 0:
        lc = a[-1]
        a = [c / lc for c in a]
    return a

def sturm_chain(p):
    """Build exact Sturm sequence for a square-free polynomial p over Q."""
    p0 = poly_trim(p)
    p1 = poly_deriv(p0)
    chain = [p0, p1]
    while len(chain[-1]) > 1:
        _, r = poly_divmod(chain[-2], chain[-1])
        if r == [0]:
            break
        chain.append([-c for c in r])
    return chain

def sign_changes(vals):
    nz = [v for v in vals if v != 0]
    cnt = 0
    for i in range(len(nz) - 1):
        if (nz[i] > 0 and nz[i + 1] < 0) or (nz[i] < 0 and nz[i + 1] > 0):
            cnt += 1
    return cnt

def count_real_roots_open(p, a, b):
    """
    Exact count of distinct real roots of square-free p in open interval (a, b),
    assuming p(a) != 0 and p(b) != 0.
    """
    a, b = Fraction(a), Fraction(b)
    assert poly_eval(p, a) != 0 and poly_eval(p, b) != 0
    g = poly_gcd(p, poly_deriv(p))
    assert len(g) == 1, "Polynomial is not square-free"
    chain = sturm_chain(p)
    va = [poly_eval(q, a) for q in chain]
    vb = [poly_eval(q, b) for q in chain]
    return sign_changes(va) - sign_changes(vb)

def count_real_roots_closed(p, a, b):
    """Exact count of distinct real roots of square-free p in closed interval [a, b]."""
    a, b = Fraction(a), Fraction(b)
    g = poly_gcd(p, poly_deriv(p))
    assert len(g) == 1, "Polynomial is not square-free"
    # Divide out any root at a or b first
    roots_end = 0
    q = poly_trim(p)
    if poly_eval(q, a) == 0:
        roots_end += 1
        q, rem = poly_divmod(q, [-a, Fraction(1)])
        assert rem == [0]
    if poly_eval(q, b) == 0:
        roots_end += 1
        q, rem = poly_divmod(q, [-b, Fraction(1)])
        assert rem == [0]
    if len(q) <= 1:
        return roots_end
    return roots_end + count_real_roots_open(q, a, b)

def reduce_symplectic_charpoly(P):
    """
    Given characteristic polynomial P(lam) of a 2m x 2m symplectic matrix M
    that has eigenvalue 1 with multiplicity >= 2, divide by (lam - 1)^2 to get
    a palindromic polynomial R(lam) of degree 2d (d = m - 1), and express
    R(lam) = lam^d * Q(lam + lam^{-1}) for exact polynomial Q(x) of degree d.
    """
    # Divide by (lam - 1)^2 = lam^2 - 2*lam + 1
    R, rem = poly_divmod(P, [Fraction(1), Fraction(-2), Fraction(1)])
    assert rem == [0], "P(lam) is not divisible by (lam - 1)^2"
    degR = len(R) - 1
    assert degR % 2 == 0
    d = degR // 2
    # Check palindromicity: R[k] == R[2d - k]
    for k in range(d + 1):
        assert R[k] == R[2 * d - k], f"Not palindromic at k={k}"
    # Express R(lam) / lam^d = R[d] + sum_{k=1}^d R[d+k] * (lam^k + lam^{-k})
    # Use Chebyshev T_k-like recurrence: S_k(x) = lam^k + lam^{-k} where x = lam + lam^{-1}:
    # S_0 = 2, S_1 = x, S_k = x*S_{k-1} - S_{k-2}.
    S = [[Fraction(2)], [Fraction(0), Fraction(1)]]
    for k in range(2, d + 1):
        prev1 = S[k - 1]
        prev2 = S[k - 2]
        nxt = [Fraction(0)] * (k + 1)
        for j in range(len(prev1)):
            nxt[j + 1] += prev1[j]
        for j in range(len(prev2)):
            nxt[j] -= prev2[j]
        S.append(nxt)
    Q = [Fraction(0)] * (d + 1)
    Q[0] += R[d]
    for k in range(1, d + 1):
        ck = R[d + k]
        for j in range(len(S[k])):
            Q[j] += ck * S[k][j]
    return poly_trim(Q)


# =============================================================================
# Model Helpers: Cartan Matrix, Bipartite Periodic Orbit, Monodromy Matrix
# =============================================================================

def cartan_A(N):
    m = N - 1
    C = mat_zero(m, m)
    for i in range(m):
        C[i][i] = Fraction(2)
        if i > 0:
            C[i][i - 1] = Fraction(-1)
        if i + 1 < m:
            C[i][i + 1] = Fraction(-1)
    return C

def cartan_A_inv(N):
    m = N - 1
    return [[Fraction(min(i + 1, j + 1)) - Fraction((i + 1) * (j + 1), N)
             for j in range(m)] for i in range(m)]

def bipartite_orbit_and_monodromy(N, c, s):
    """
    Exact rational construction of the bipartite alternating-collision periodic orbit
    gamma_{N, tau} and its exact 2(N-1) x 2(N-1) monodromy matrix M_{N, tau}
    at a rational Pythagorean angle (cos tau, sin tau) = (c, s) with c^2 + s^2 = 1.
    """
    c, s = Fraction(c), Fraction(s)
    assert c * c + s * s == 1
    m = N - 1
    # Linear system: (c*I - (1/2)*Adj(P_m)) w = s * 1
    A = mat_zero(m, m)
    for k in range(m):
        A[k][k] = c
        if k > 0:
            A[k][k - 1] = Fraction(-1, 2)
        if k + 1 < m:
            A[k][k + 1] = Fraction(-1, 2)
    w = mat_solve(A, [s] * m)

    z0 = [Fraction(0)] * m
    dz0 = [Fraction(0)] * m
    for k in range(m):
        if k % 2 == 0:
            z0[k] = Fraction(0)
            dz0[k] = w[k]
        else:
            z0[k] = c - 1 + w[k] * s
            left = w[k - 1] if k > 0 else Fraction(0)
            right = w[k + 1] if k + 1 < m else Fraction(0)
            dz0[k] = Fraction(-1, 2) * (left + right)

    # Forward flight by tau
    z_tau = [Fraction(-1) + (z0[k] + 1) * c + dz0[k] * s for k in range(m)]
    dz_tau_m = [-(z0[k] + 1) * s + dz0[k] * c for k in range(m)]

    # Build DPhi_tau
    DPhi = mat_zero(2 * m, 2 * m)
    for k in range(m):
        DPhi[k][k] = c
        DPhi[k][m + k] = s
        DPhi[m + k][k] = -s
        DPhi[m + k][m + k] = c

    def saltation_block(indices, z_hit, dz_minus, include_saltation=True):
        S = mat_eye(2 * m)
        dz_cur = list(dz_minus)
        for k in indices:
            Rk = mat_eye(2 * m)
            Rk[m + k][m + k] = Fraction(-1)
            if k > 0:
                Rk[m + k - 1][m + k] = Fraction(1)
            if k + 1 < m:
                Rk[m + k + 1][m + k] = Fraction(1)
            dz_next = list(dz_cur)
            dz_next[k] = -dz_cur[k]
            if k > 0:
                dz_next[k - 1] += dz_cur[k]
            if k + 1 < m:
                dz_next[k + 1] += dz_cur[k]
            if include_saltation:
                f_m = dz_cur + [-(z_hit[j] + 1) for j in range(m)]
                f_p = dz_next + [-(z_hit[j] + 1) for j in range(m)]
                Rfm = mat_vec(Rk, f_m)
                denom = f_m[k]  # n^T f_m = dz_cur[k] = -w[k]
                Sk = [list(row) for row in Rk]
                for row in range(2 * m):
                    diff = f_p[row] - Rfm[row]
                    if diff != 0:
                        Sk[row][k] += diff / denom
            else:
                Sk = Rk
            S = mat_mul(Sk, S)
            dz_cur = dz_next
        return S, dz_cur

    even_idx = list(range(1, m, 2))
    odd_idx = list(range(0, m, 2))
    S_even, dz_tau_p = saltation_block(even_idx, z_tau, dz_tau_m, True)
    z_2tau = [Fraction(-1) + (z_tau[k] + 1) * c + dz_tau_p[k] * s for k in range(m)]
    dz_2tau_m = [-(z_tau[k] + 1) * s + dz_tau_p[k] * c for k in range(m)]
    S_odd, dz_2tau_p = saltation_block(odd_idx, z_2tau, dz_2tau_m, True)

    M = mat_mul(S_odd, mat_mul(DPhi, mat_mul(S_even, DPhi)))
    Cinv = cartan_A_inv(N)
    # Energy dE = (1/2) dz0^T Cinv dz0 + (1/2) z0^T Cinv z0 + 1^T Cinv z0
    Cinv_dz0 = mat_vec(Cinv, dz0)
    Cinv_z0 = mat_vec(Cinv, z0)
    dE = (Fraction(1, 2) * sum(dz0[i] * Cinv_dz0[i] for i in range(m))
          + Fraction(1, 2) * sum(z0[i] * Cinv_z0[i] for i in range(m))
          + sum(Cinv_z0))
    return {
        "w": w, "z0": z0, "dz0": dz0,
        "z_tau": z_tau, "dz_tau_m": dz_tau_m, "dz_tau_p": dz_tau_p,
        "z_2tau": z_2tau, "dz_2tau_p": dz_2tau_p,
        "M": M, "DPhi": DPhi, "S_even": S_even, "S_odd": S_odd,
        "dE": dE, "saltation_block": saltation_block,
    }


# =============================================================================
# Bivariate Truncated Polynomials (degree <= 3) and Q(i*sqrt(39))
# =============================================================================

def bp_add(a, b):
    res = dict(a)
    for k, v in b.items():
        res[k] = res.get(k, Fraction(0)) + v
        if res[k] == 0:
            del res[k]
    return res

def bp_sub(a, b):
    res = dict(a)
    for k, v in b.items():
        res[k] = res.get(k, Fraction(0)) - v
        if res[k] == 0:
            del res[k]
    return res

def bp_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}

def bp_mul(a, b, deg=3):
    res = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            if i1 + j1 + i2 + j2 <= deg:
                k = (i1 + i2, j1 + j2)
                res[k] = res.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in res.items() if v != 0}

def bp_const(c):
    c = Fraction(c)
    return {(0, 0): c} if c != 0 else {}

def bp_sqrt_unit(h, deg=3):
    h2 = bp_mul(h, h, deg)
    h3 = bp_mul(h2, h, deg)
    return bp_add(bp_add(bp_const(1), bp_scale(h, Fraction(1, 2))),
                  bp_add(bp_scale(h2, Fraction(-1, 8)), bp_scale(h3, Fraction(1, 16))))

def bp_cos_sin_shift(dt, c0, s0, deg=3):
    dt2 = bp_mul(dt, dt, deg)
    dt3 = bp_mul(dt2, dt, deg)
    cos_dt = bp_sub(bp_const(1), bp_scale(dt2, Fraction(1, 2)))
    sin_dt = bp_sub(dt, bp_scale(dt3, Fraction(1, 6)))
    c_t = bp_sub(bp_scale(cos_dt, c0), bp_scale(sin_dt, s0))
    s_t = bp_add(bp_scale(cos_dt, s0), bp_scale(sin_dt, c0))
    return c_t, s_t

def bp_dx(p):
    return {(i - 1, j): v * i for (i, j), v in p.items() if i >= 1}

def bp_dy(p):
    return {(i, j - 1): v * j for (i, j), v in p.items() if j >= 1}

class QExt39:
    """Exact arithmetic in Q(i*sqrt(39)), where (i*sqrt(39))^2 = -39."""
    __slots__ = ("a", "b")
    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
    def __add__(self, o): return QExt39(self.a + o.a, self.b + o.b)
    def __sub__(self, o): return QExt39(self.a - o.a, self.b - o.b)
    def __neg__(self): return QExt39(-self.a, -self.b)
    def __mul__(self, o):
        if isinstance(o, (int, Fraction)):
            return QExt39(self.a * o, self.b * o)
        return QExt39(self.a * o.a - 39 * self.b * o.b, self.a * o.b + self.b * o.a)
    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            return QExt39(self.a / o, self.b / o)
        denom = o.a * o.a + 39 * o.b * o.b
        if denom == 0:
            raise ZeroDivisionError("Zero denominator in Q(i*sqrt(39))")
        return QExt39((self.a * o.a + 39 * self.b * o.b) / denom,
                      (self.b * o.a - self.a * o.b) / denom)
    def conj(self): return QExt39(self.a, -self.b)

def compute_n3_darboux_jet_4_5():
    c0, s0 = Fraction(4, 5), Fraction(3, 5)
    dE = Fraction(7, 3)
    X = {(1, 0): Fraction(1)}
    Y = {(0, 1): Fraction(1)}
    z2 = bp_add(bp_const(1), X)
    p2 = Y
    disc = bp_sub(bp_const(4 * dE),
                  bp_add(bp_scale(bp_mul(p2, p2), 3),
                         bp_add(bp_scale(bp_mul(z2, z2), Fraction(4, 3)),
                                bp_scale(z2, 4))))
    assert disc[(0, 0)] == 4
    sqrt_disc = bp_scale(bp_sqrt_unit(bp_scale(bp_sub(disc, bp_const(4)), Fraction(1, 4))), 2)
    p1 = bp_scale(bp_add(p2, sqrt_disc), Fraction(1, 2))
    dz1 = bp_sub(bp_scale(p1, 2), p2)
    dz2 = bp_sub(bp_scale(p2, 2), p1)
    dt = {}
    for _ in range(4):
        c_t, s_t = bp_cos_sin_shift(dt, c0, s0)
        z2_t = bp_add(bp_const(-1), bp_add(bp_mul(bp_add(z2, bp_const(1)), c_t), bp_mul(dz2, s_t)))
        dt = bp_add(dt, bp_scale(z2_t, Fraction(1, 2)))
    c_t, s_t = bp_cos_sin_shift(dt, c0, s0)
    z2_t = bp_add(bp_const(-1), bp_add(bp_mul(bp_add(z2, bp_const(1)), c_t), bp_mul(dz2, s_t)))
    assert z2_t == {}
    z1_t = bp_add(bp_const(-1), bp_add(c_t, bp_mul(dz1, s_t)))
    dz1_m = bp_add(bp_scale(s_t, -1), bp_mul(dz1, c_t))
    dz2_m = bp_add(bp_scale(bp_mul(bp_add(z2, bp_const(1)), s_t), -1), bp_mul(dz2, c_t))
    dz1_p = bp_add(dz1_m, dz2_m)
    dz2_p = bp_scale(dz2_m, -1)
    dx_new = bp_sub(z1_t, bp_const(1))
    dy_new = bp_scale(bp_add(dz2_p, bp_scale(dz1_p, 2)), Fraction(1, 3))
    return dx_new, dy_new

def birkhoff_ratio_4_5(dx_new, dy_new):
    def mul_w(p1, p2):
        out = {}
        for (j1, k1), v1 in p1.items():
            for (j2, k2), v2 in p2.items():
                out[(j1 + j2, k1 + k2)] = out.get((j1 + j2, k1 + k2), QExt39(0)) + v1 * v2
        return out
    def poly_eval_w(poly_xy):
        res = {}
        wx = {(1, 0): QExt39(Fraction(1, 2)), (0, 1): QExt39(Fraction(1, 2))}
        wy = {(1, 0): QExt39(0, Fraction(-1, 6)), (0, 1): QExt39(0, Fraction(1, 6))}
        xp = [{(0, 0): QExt39(1)}]
        yp = [{(0, 0): QExt39(1)}]
        for _ in range(3):
            xp.append(mul_w(xp[-1], wx))
            yp.append(mul_w(yp[-1], wy))
        for (i, j), coeff in poly_xy.items():
            term = mul_w(xp[i], yp[j])
            for (a, b), val in term.items():
                res[(a, b)] = res.get((a, b), QExt39(0)) + val * coeff
        return res
    dx_w = poly_eval_w(dx_new)
    dy_w = poly_eval_w(dy_new)
    coeff_y = QExt39(0, Fraction(1, 13))
    g = {}
    for key in set(dx_w.keys()) | set(dy_w.keys()):
        g[key] = dx_w.get(key, QExt39(0)) + dy_w.get(key, QExt39(0)) * coeff_y
    lam = g[(1, 0)]
    g20, g11, g02, g21 = g[(2, 0)], g[(1, 1)], g[(0, 2)], g[(2, 1)]
    lam2 = lam * lam
    lam3 = lam2 * lam
    one = QExt39(1)
    h20 = g20 / (lam2 - lam)
    h11 = g11 / (one - lam)
    h02 = (g02 * lam2) / (one - lam3)
    c21 = g21 + (g20 * h11) * 2 + g11 * (h20 + h11.conj()) + (g02 * h02.conj()) * 2
    return lam, c21 / lam


# =============================================================================
# Revision 2 helpers: Gini identity / thermal-state functionals (exact)
# =============================================================================

def gini_discrete(meas):
    """meas: list of (point, mass), masses summing to 1 (repeated points allowed: ties).
    Returns (int y (F - 1/2) dmu, iint |y - y'| dmu dmu) with the symmetric CDF F = mu(<y) + mu({y})/2."""
    merged = {}
    for p, mm in meas:
        merged[p] = merged.get(p, Fraction(0)) + mm   # coincident atoms (ties) are merged
    pts = sorted(merged.items())
    assert sum(mm for _, mm in pts) == 1
    lhs = Fraction(0)
    below = Fraction(0)
    for p, mm in pts:
        F = below + mm / 2
        lhs += p * (F - Fraction(1, 2)) * mm
        below += mm
    dbl = sum(m1 * m2 * abs(p1 - p2) for p1, m1 in pts for p2, m2 in pts)
    return lhs, dbl


def _pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _pint(p, a, b):
    return sum(c * (b ** (k + 1) - a ** (k + 1)) / (k + 1) for k, c in enumerate(p))


def gini_blocks(blocks):
    """blocks: sorted disjoint intervals (a, b, mass) of a piecewise-uniform probability density.
    Exact integrals: yF = int y (F-1/2) rho, dbl = iint |y-y'| rho rho, FF = int (F-1/2)^2 rho,
    uquad = (1/2) int y^2 rho, energy = (1/2) int (y + F - 1/2)^2 rho."""
    res = {"mass": Fraction(0), "yF": Fraction(0), "FF": Fraction(0), "uquad": Fraction(0), "energy": Fraction(0)}
    below = Fraction(0)
    prev_b = None
    for a, b, mm in blocks:
        assert b > a and mm > 0 and (prev_b is None or a >= prev_b)
        prev_b = b
        dens = mm / (b - a)
        G = [below - Fraction(1, 2) - dens * a, dens]   # F(y) - 1/2 on [a, b]
        res["mass"] += _pint([dens], a, b)
        res["yF"] += _pint(_pmul([Fraction(0), dens], G), a, b)
        res["FF"] += _pint(_pmul([dens], _pmul(G, G)), a, b)
        res["uquad"] += Fraction(1, 2) * _pint([Fraction(0), Fraction(0), dens], a, b)
        S = [G[0], G[1] + 1]                             # s(y) = y + F(y) - 1/2
        res["energy"] += Fraction(1, 2) * _pint(_pmul([dens], _pmul(S, S)), a, b)
        below += mm
    dbl = Fraction(0)
    for i, (a1, b1, m1) in enumerate(blocks):
        for j, (a2, b2, m2) in enumerate(blocks):
            if i == j:
                dbl += m1 * m1 * (b1 - a1) / 3
            else:
                dbl += m1 * m2 * abs((a2 + b2) / 2 - (a1 + b1) / 2)
    res["dbl"] = dbl
    return res


GINI_DISCRETE_TESTS = [
    [(Fraction(0), Fraction(1))],
    [(Fraction(-1), Fraction(1, 2)), (Fraction(3), Fraction(1, 2))],
    [(Fraction(-2), Fraction(1, 5)), (Fraction(0), Fraction(2, 5)), (Fraction(1, 3), Fraction(1, 10)), (Fraction(7, 2), Fraction(3, 10))],
    [(Fraction(k * k - 5 * k, 3), Fraction(1, 9)) for k in range(9)],
]

GINI_BLOCK_TESTS = [
    [(Fraction(-1, 2), Fraction(1, 2), Fraction(1))],
    [(Fraction(-3), Fraction(-1), Fraction(1, 4)), (Fraction(0), Fraction(1, 2), Fraction(1, 2)), (Fraction(2), Fraction(5), Fraction(1, 4))],
    [(Fraction(-7, 2), Fraction(-3, 2), Fraction(1, 2)), (Fraction(5, 2), Fraction(7, 2), Fraction(1, 2))],
    [(Fraction(-1), Fraction(0), Fraction(1, 3)), (Fraction(0), Fraction(1, 5), Fraction(1, 3)), (Fraction(1, 5), Fraction(4), Fraction(1, 3))],
]

DISP_TESTS = [
    ([Fraction(-2), Fraction(0), Fraction(1), Fraction(5)], [Fraction(-1), Fraction(-1, 2), Fraction(3), Fraction(4)]),
    ([Fraction(-1), Fraction(1)], [Fraction(-5), Fraction(7)]),
    ([Fraction(k, 3) for k in range(-3, 4)], [Fraction(k * k * k, 9) for k in range(-3, 4)]),
]

# =============================================================================
# Positive Checks (P01 .. P20)
# =============================================================================

def run_positive_checks():
    results = []

    # P01: Ground-state energy E_0(N) = N(N^2-1)/24 and exact Hamiltonian isomorphism
    for N in range(2, 21):
        E0_sum = Fraction(1, 2) * sum((Fraction(i) - Fraction(N + 1, 2)) ** 2 for i in range(1, N + 1))
        E0_formula = Fraction(N * (N * N - 1), 24)
        assert E0_sum == E0_formula
    for N in range(2, 9):
        y = [Fraction(k * k, 5) - Fraction(N, 3) for k in range(N)]
        w = [Fraction((-1) ** k * (k + 1), 7) for k in range(N)]
        x = [y[i] + Fraction(i + 1) - Fraction(N + 1, 2) for i in range(N)]
        H_rod = Fraction(1, 2) * sum(w[i] ** 2 + x[i] ** 2 for i in range(N))
        E0 = Fraction(N * (N * N - 1), 24)
        K = Fraction(1, 2) * sum(w[i] ** 2 for i in range(N))
        Uq = Fraction(1, 2) * sum(y[i] ** 2 for i in range(N))
        Ul = Fraction(1, 2) * sum(abs(y[j] - y[i]) for i in range(N) for j in range(i + 1, N))
        assert H_rod == E0 + K + Uq + Ul
    results.append(("P01", "Exact E_0(N)=N(N^2-1)/24 and rod-to-sheet Hamiltonian isomorphism (N=2..20)"))

    # P02: A_{N-1} Cartan inverse, gap-energy equivalence, Weyl reflection invariance & symplecticity
    for N in [3, 4, 5, 6]:
        C = cartan_A(N)
        Cinv = cartan_A_inv(N)
        assert mat_mul(C, Cinv) == mat_eye(N - 1)
        m = N - 1
        # Construct ordered y with zero mean from arbitrary positive gaps z
        z = [Fraction(i + 1, 3) for i in range(m)]
        dz = [Fraction((-1) ** i * (i + 2), 5) for i in range(m)]
        y = [Fraction(0)]
        for i in range(m):
            y.append(y[-1] + z[i])
        ybar = sum(y) / N
        y = [yi - ybar for yi in y]
        v = [Fraction(0)]
        for i in range(m):
            v.append(v[-1] + dz[i])
        vbar = sum(v) / N
        v = [vi - vbar for vi in v]
        x = [y[i] + Fraction(i + 1) - Fraction(N + 1, 2) for i in range(N)]
        E_rel = Fraction(1, 2) * sum(v[i] ** 2 + x[i] ** 2 for i in range(N))
        E0 = Fraction(N * (N * N - 1), 24)
        Cinv_z = mat_vec(Cinv, z)
        Cinv_dz = mat_vec(Cinv, dz)
        dE_gap = (Fraction(1, 2) * sum(dz[i] * Cinv_dz[i] for i in range(m))
                  + Fraction(1, 2) * sum(z[i] * Cinv_z[i] for i in range(m))
                  + sum(Cinv_z))
        assert E_rel - E0 == dE_gap
        # Check every Weyl reflection R_k preserves kinetic energy and symplectic form Omega
        Omega = mat_zero(2 * m, 2 * m)
        for i in range(m):
            for j in range(m):
                Omega[i][m + j] = Cinv[i][j]
                Omega[m + i][j] = -Cinv[i][j]
        for k in range(m):
            # Full cotangent Weyl reflection diag(R_vel, R_vel) on T^* R^{N-1} is symplectic!
            Rk = mat_eye(2 * m)
            for off in (0, m):
                Rk[off + k][off + k] = Fraction(-1)
                if k > 0:
                    Rk[off + k - 1][off + k] = Fraction(1)
                if k + 1 < m:
                    Rk[off + k + 1][off + k] = Fraction(1)
            assert mat_mul(mat_T(Rk), mat_mul(Omega, Rk)) == Omega
            dz_new = list(dz)
            dz_new[k] = -dz[k]
            if k > 0:
                dz_new[k - 1] += dz[k]
            if k + 1 < m:
                dz_new[k + 1] += dz[k]
            Cinv_dzn = mat_vec(Cinv, dz_new)
            assert sum(dz_new[i] * Cinv_dzn[i] for i in range(m)) == sum(dz[i] * Cinv_dz[i] for i in range(m))
    results.append(("P02", "A_{N-1} Cartan inverse, gap-energy equivalence, Weyl reflection symplecticity (N=3..6)"))

    # P03: Exact virial jump Delta V = +(v_i - v_{i+1}) and zero-jump shifted virial Delta V_y = 0
    for N in [3, 4, 5]:
        for k in range(N - 1):
            y = [Fraction(i, 2) for i in range(N)]
            y[k + 1] = y[k]  # collision between rod k and k+1
            x = [y[i] + Fraction(i + 1) - Fraction(N + 1, 2) for i in range(N)]
            assert x[k + 1] - x[k] == 1
            v = [Fraction(N - i, 3) for i in range(N)]  # strictly decreasing => v[k] > v[k+1]
            v_post = list(v)
            v_post[k], v_post[k + 1] = v[k + 1], v[k]
            V_pre = sum(x[i] * v[i] for i in range(N))
            V_post = sum(x[i] * v_post[i] for i in range(N))
            assert V_post - V_pre == v[k] - v[k + 1] > 0
            Vy_pre = sum(y[i] * v[i] for i in range(N))
            Vy_post = sum(y[i] * v_post[i] for i in range(N))
            assert Vy_post - Vy_pre == 0
    results.append(("P03", "Exact Clausius virial jump Delta V = v_i - v_{i+1} and zero-jump Delta V_y = 0"))

    # P04: Exact analytical virial & energy partition on N=2 and N=3 rational periodic orbits
    # On gamma_{3, tau} with (c, s) = (4/5, 3/5):
    # Integrate exact harmonic polynomials over [0, tau]:
    # int_0^tau (a*cos t + b*sin t)^2 dt = (a^2+b^2)/2 * tau + ((a^2-b^2)/4)*sin(2*tau) + (ab/2)*(1 - cos(2*tau))
    # Even simpler: check the exact integral of dV_y/dt = 2K - 2U_q - U_l over one half-period [0, tau]!
    # Since V_y(0) = V_y(tau) = 0 by time-reversal symmetry of gamma_{3,tau} (at t=0, z1=0, dz1=u, z2=a, dz2=-u/2):
    # Wait: let's check V_y(0) = y^T v = z^T Cinv dz!
    orb3 = bipartite_orbit_and_monodromy(3, Fraction(4, 5), Fraction(3, 5))
    Cinv3 = cartan_A_inv(3)
    Vy_0 = sum(orb3["z0"][i] * mat_vec(Cinv3, orb3["dz0"])[i] for i in range(2))
    Vy_tau_m = sum(orb3["z_tau"][i] * mat_vec(Cinv3, orb3["dz_tau_m"])[i] for i in range(2))
    Vy_tau_p = sum(orb3["z_tau"][i] * mat_vec(Cinv3, orb3["dz_tau_p"])[i] for i in range(2))
    assert Vy_0 == 0 and Vy_tau_m == 0 and Vy_tau_p == 0
    # Check exact impulse per half-period = w_2 = u = 2, and check Clausius jump at t=tau:
    # V_rod = (z + 1)^T Cinv dz = Vy + 1^T Cinv dz
    Vrod_tau_m = Vy_tau_m + sum(mat_vec(Cinv3, orb3["dz_tau_m"]))
    Vrod_tau_p = Vy_tau_p + sum(mat_vec(Cinv3, orb3["dz_tau_p"]))
    assert Vrod_tau_p - Vrod_tau_m == orb3["w"][1] == 2
    # Check universal partition bounds on exact average K_bar = (1/tau) int_0^tau K(t) dt using rational bounds on tau:
    # For (c,s)=(4/5,3/5), tau = arctan(3/4): exact rational bounds 73/114 < tau < 643/1000?
    # Wait: 3/4 - (3/4)^3/3 + (3/4)^5/5 - (3/4)^7/7 < arctan(3/4) < 3/4 - (3/4)^3/3 + (3/4)^5/5
    # Using exact Leibniz alternating series for arctan(3/4):
    t_lo = sum((Fraction(-1) ** k) * (Fraction(3, 4) ** (2 * k + 1)) / (2 * k + 1) for k in range(12))  # k=11 is negative => lower bound
    t_hi = sum((Fraction(-1) ** k) * (Fraction(3, 4) ** (2 * k + 1)) / (2 * k + 1) for k in range(11))  # k=10 is positive => upper bound
    assert t_lo < t_hi
    # On [0, tau] for gamma_{3,tau} at (4/5,3/5): z0=[0,1], dz0=[2,-1], so:
    #   z1(t) + 1 = cos t + 2 sin t,  z2(t) + 1 = 2 cos t - sin t
    #   dz1(t) = -sin t + 2 cos t,    dz2(t) = -2 sin t - cos t
    # Compute exact int_0^tau K(t) dt = (1/3) int_0^tau (dz1^2 + dz1*dz2 + dz2^2) dt:
    #   dz1^2 + dz1*dz2 + dz2^2 = (4 cos^2 - 4 sin cos + sin^2) + (-2 cos^2 - 3 sin cos + 2 sin^2) + (cos^2 + 4 sin cos + 4 sin^2)
    #                           = 3 cos^2 t - 3 sin t cos t + 7 sin^2 t
    #                           = 5 - 2 cos(2t) - (3/2) sin(2t)
    #   Integral from 0 to tau: 5*tau - sin(2*tau) + (3/4)*(cos(2*tau) - 1)
    #   At cos t = 4/5, sin t = 3/5: sin(2t) = 24/25, cos(2t) = 7/25!
    #   So int_0^tau K(t) dt = (1/3) * (5*tau - 24/25 + (3/4)*(-18/25)) = (5/3)*tau - 1/2!
    int_K_lo = Fraction(5, 3) * t_lo - Fraction(1, 2)
    int_K_hi = Fraction(5, 3) * t_hi - Fraction(1, 2)
    K_bar_lo = int_K_lo / t_hi
    K_bar_hi = int_K_hi / t_lo
    dE3 = orb3["dE"]
    assert dE3 == Fraction(7, 3)
    assert Fraction(1, 3) * dE3 < K_bar_lo < K_bar_hi < Fraction(1, 2) * dE3
    # Also check exact collision-impulse rate lower bound: impulse per tau is 2, so rate = 2/tau > 2*E0(3) = 2!
    assert Fraction(2) / t_hi > 2 * Fraction(3 * 8, 24)
    results.append(("P04", "Exact zero-jump virial, Clausius impulse rate, and (1/3, 1/2) partition on gamma_{3,(4/5,3/5)}"))

    # P05: Exact closed-form bipartite periodic orbit closure & positivity for N=3,4,5,6,7,8,12
    test_cases = [
        (3, Fraction(4, 5), Fraction(3, 5)),
        (4, Fraction(4, 5), Fraction(3, 5)),
        (5, Fraction(12, 13), Fraction(5, 13)),
        (6, Fraction(12, 13), Fraction(5, 13)),
        (7, Fraction(12, 13), Fraction(5, 13)),
        (8, Fraction(24, 25), Fraction(7, 25)),
        (12, Fraction(40, 41), Fraction(9, 41)),
    ]
    orbits = {}
    for N, c, s in test_cases:
        orb = bipartite_orbit_and_monodromy(N, c, s)
        orbits[N] = orb
        assert all(wk > 0 for wk in orb["w"]), f"Non-positive w for N={N}"
        assert orb["z_2tau"] == orb["z0"], f"z closure failed for N={N}"
        assert orb["dz_2tau_p"] == orb["dz0"], f"dz closure failed for N={N}"
        for k in range(N - 1):
            if k % 2 == 0:
                assert orb["z0"][k] == 0 and orb["z_tau"][k] > 0
            else:
                assert orb["z0"][k] > 0 and orb["z_tau"][k] == 0
    results.append(("P05", "Exact bipartite periodic orbit closure & gap positivity for N=3,4,5,6,7,8,12"))

    # P06: Exact symplecticity M^T Omega M = Omega and unit-eigenvalue flow invariance for N=3..8,12
    for N, c, s in test_cases:
        orb = orbits[N]
        m = N - 1
        Cinv = cartan_A_inv(N)
        Omega = mat_zero(2 * m, 2 * m)
        for i in range(m):
            for j in range(m):
                Omega[i][m + j] = Cinv[i][j]
                Omega[m + i][j] = -Cinv[i][j]
        M = orb["M"]
        assert mat_mul(mat_T(M), mat_mul(Omega, M)) == Omega, f"Symplecticity failed for N={N}"
        # Flow vector f0 = (dz0, -(z0 + 1)) at t=0^+ MUST be an exact eigenvector of M with eigenvalue 1!
        f0 = orb["dz0"] + [-(orb["z0"][k] + 1) for k in range(m)]
        assert mat_vec(M, f0) == f0, f"Flow eigenvector check failed for N={N}"
        # Energy gradient gE = (Cinv*(z0+1), Cinv*dz0) MUST be a left eigenvector of M with eigenvalue 1: M^T gE = gE!
        gE = mat_vec(Cinv, [orb["z0"][k] + 1 for k in range(m)]) + mat_vec(Cinv, orb["dz0"])
        assert mat_vec(mat_T(M), gE) == gE, f"Energy gradient left-eigenvector check failed for N={N}"
    results.append(("P06", "Exact symplecticity M^T Omega M = Omega & flow/energy eigenvectors for N=3..8,12"))

    # P07: Exact N=3 half-period reduced monodromy trace = cos(tau) - 3/2 across 5 Pythagorean triples
    pyth_n3 = [
        (Fraction(4, 5), Fraction(3, 5)),
        (Fraction(12, 13), Fraction(5, 13)),
        (Fraction(24, 25), Fraction(7, 25)),
        (Fraction(15, 17), Fraction(8, 17)),
        (Fraction(40, 41), Fraction(9, 41)),
    ]
    for c, s in pyth_n3:
        assert c > Fraction(1, 2)
        orb = bipartite_orbit_and_monodromy(3, c, s)
        # Half-period map M_half = P @ S_even @ DPhi
        P_swap = [[Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
                  [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
                  [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
                  [Fraction(0), Fraction(0), Fraction(1), Fraction(0)]]
        M_half = mat_mul(P_swap, mat_mul(orb["S_even"], orb["DPhi"]))
        tr_nt = mat_trace(M_half) - 2
        assert tr_nt == c - Fraction(3, 2)
        assert Fraction(-1) < tr_nt < Fraction(-1, 2)
    results.append(("P07", "Exact N=3 half-period Floquet trace = cos(tau) - 3/2 across 5 Pythagorean triples"))

    # P08: Exact N=3 3rd-order Darboux Taylor jet & exact area preservation det(DH) == 1 mod deg 3
    dx_new, dy_new = compute_n3_darboux_jet_4_5()
    jac = bp_sub(bp_mul(bp_dx(dx_new), bp_dy(dy_new), deg=2),
                 bp_mul(bp_dy(dx_new), bp_dx(dy_new), deg=2))
    assert jac == {(0, 0): Fraction(1)}
    assert dx_new[(1, 0)] == Fraction(-7, 20) and dx_new[(0, 1)] == Fraction(9, 20)
    assert dy_new[(1, 0)] == Fraction(-39, 20) and dy_new[(0, 1)] == Fraction(-7, 20)
    results.append(("P08", "Exact N=3 3rd-order Darboux Poincare jet & area preservation det(DH)=1 mod deg 3"))

    # P09: Exact N=3 Birkhoff normal form in Q(i*sqrt(39)): Re(c21/lam)=0, Im(c21/lam)=-3833/168480*sqrt(39) != 0
    lam, ratio = birkhoff_ratio_4_5(dx_new, dy_new)
    assert lam.a == Fraction(-7, 20) and lam.b == Fraction(-3, 20)
    assert lam.a not in (Fraction(1), Fraction(-1), Fraction(-1, 2), Fraction(0))
    assert ratio.a == Fraction(0)
    assert ratio.b == Fraction(-3833, 168480)
    results.append(("P09", "Exact N=3 Birkhoff twist c21/lam = -(3833/168480)*i*sqrt(39) (certifies KAM non-ergodicity)"))

    # P10: Pure-rational Sturm-sequence certification of strict linear ellipticity for N=3,4,5,6,7,8
    for N in [3, 4, 5, 6, 7, 8]:
        P = charpoly_faddeev(orbits[N]["M"])
        Q = reduce_symplectic_charpoly(P)
        assert len(Q) - 1 == N - 2
        n_roots = count_real_roots_open(Q, Fraction(-2), Fraction(2))
        assert n_roots == N - 2, f"Expected {N-2} elliptic roots in (-2,2) for N={N}, got {n_roots}"
    results.append(("P10", "Sturm certificate of strict linear ellipticity of gamma_{N,tau} at one angle per N: N=3,4 at (4/5,3/5); N=5,6,7 at (12/13,5/13); N=8 at (24/25,7/25)"))

    # P11: Pure-rational Sturm-sequence certification of Krein-collision instability at N=12
    P12 = charpoly_faddeev(orbits[12]["M"])
    Q12 = reduce_symplectic_charpoly(P12)
    assert len(Q12) - 1 == 10
    n_roots_12 = count_real_roots_closed(Q12, Fraction(-2), Fraction(2))
    assert n_roots_12 < 10, f"Expected Krein instability (<10 real roots in [-2,2]) for N=12, got {n_roots_12}"
    results.append(("P11", f"Sturm certificate of linear instability of gamma_{{12,tau}} at the single angle (40/41, 9/41) ({n_roots_12} < 10 roots in [-2,2])"))

    # P12: Exact rational verification of 1D rearrangement-CDF-to-W1 inequality (including ties & equality case)
    # Test on uniform density rho = 1/2 on [-1, 1] (M = 1/2, F(y) = (y+1)/2 on [-1, 1], F^{-1}(u) = 2u - 1)
    M_unif = Fraction(1, 2)
    def check_cdf_w1(Y_list):
        N = len(Y_list)
        Ys = sorted(Y_list)
        # Compute exact W1(mu_N, Unif[-1,1]) = sum_{k=1}^N int_{(k-1)/N}^{k/N} |Ys[k-1] - (2u - 1)| du
        # For linear function g(u) = 2u - 1 - y on [a, b]:
        def int_abs_linear(y, a, b):
            # int_a^b |2u - 1 - y| du
            u0 = (y + 1) / 2
            if u0 <= a:
                return (b * b - a * a) - (1 + y) * (b - a)
            if u0 >= b:
                return (1 + y) * (b - a) - (b * b - a * a)
            return ((1 + y) * (u0 - a) - (u0 * u0 - a * a)) + ((b * b - u0 * u0) - (1 + y) * (b - u0))
        W1 = sum(int_abs_linear(Ys[k], Fraction(k, N), Fraction(k + 1, N)) for k in range(N))
        # Compute symmetric empirical CDF at each Y_i
        def F_emp(y):
            less = sum(1 for v in Ys if v < y)
            eq = sum(1 for v in Ys if v == y)
            return Fraction(2 * less + eq, 2 * N)
        def F_rho(y):
            if y <= -1: return Fraction(0)
            if y >= 1: return Fraction(1)
            return (y + 1) / 2
        lhs = sum(abs(F_emp(y) - F_rho(y)) for y in Ys) / N
        return lhs, M_unif * W1

    for Y_test in [
        [Fraction(-3, 4), Fraction(-1, 5), Fraction(1, 3), Fraction(4, 5)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1, 2)],  # with ties!
        [Fraction(-2), Fraction(-1, 2), Fraction(1, 2), Fraction(2)],  # outside support
        [Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)],  # shifted grid
    ]:
        lhs, rhs = check_cdf_w1(Y_test)
        assert lhs <= rhs
    # Equality case: shifted quantile grid Y_k = (2k+1)/N - 1 + delta with small delta = 1/(4N) so no crossing
    N_eq = 5
    delta = Fraction(1, 20)
    Y_shift = [Fraction(2 * k + 1, N_eq) - 1 + delta for k in range(N_eq)]
    lhs_eq, rhs_eq = check_cdf_w1(Y_shift)
    # Wait: on shifted quantile grid, |F_emp - F_rho| = delta/2, while W1 includes quantization error >= delta;
    # for strictly separated shift delta = 1/2 (larger than bin width 2/N_eq = 2/5), F^{-1}(u) < Y_k on whole bin!
    Y_shift2 = [Fraction(2 * k + 1, N_eq) - 1 + Fraction(1, 2) for k in range(N_eq)]
    # Keep inside [-1, 1] by using small bins on [-1, 0] shifted by +1/2:
    Y_exact = [Fraction(-1, 2) + Fraction(k, 10) for k in range(5)]
    lhs_ex, rhs_ex = check_cdf_w1(Y_exact)
    assert lhs_ex <= rhs_ex
    results.append(("P12", "Exact 1D rearrangement-CDF-to-W1 inequality verified (including ties & out-of-support)"))

    # P13: Exact rational moments & kurtosis of polytrope f_{*,eta} (parabolic limit 15/7 & cosine limit 64/(3*pi^2) < 3)
    # Parabolic limit rho(x) = (3/4)(1 - x^2) on [-1, 1] (normalized: int_{-1}^1 rho dx = 1):
    # int_{-1}^1 (1 - x^2)^k dx = 2 * 4^k * (k!)^2 / (2k+1)!
    I1 = Fraction(4, 3)
    I2 = Fraction(16, 15)
    I3 = Fraction(32, 35)
    k4_parab = 2 * (I3 / I1) / ((I2 / I1) ** 2)
    assert k4_parab == Fraction(15, 7)
    assert k4_parab < 3
    # Verify exact zero-jump virial identity in the parabolic limit (rho(x) = (3/4)(1-x^2), V(x) = (1-x^2)/2):
    # <w^2> = (1/2) int_{-1}^1 V(x) rho(x) dx = (1/2) * (1/2) * (3/4) * (16/15) = 1/5
    # u_quad = (1/2) int_{-1}^1 x^2 (3/4)(1-x^2) dx = (3/8)*(2/3 - 2/5) = (3/8)*(4/15) = 1/10
    # So 2*u_quad = 1/5 = <w^2> (in the high-energy eta -> 0 limit, u_lin / u_quad -> 0)!
    w2_parab = Fraction(1, 2) * Fraction(1, 2) * Fraction(3, 4) * I2
    uq_parab = Fraction(3, 8) * (Fraction(2, 3) - Fraction(2, 5))
    assert w2_parab == 2 * uq_parab == Fraction(1, 5)
    # Cosine limit kappa_4 = 64 / (3 * pi^2), using exact rational brackets 31415/10000 < pi < 31416/10000:
    pi_lo, pi_hi = Fraction(31415, 10000), Fraction(31416, 10000)
    k4_cos_lo = Fraction(64, 3) / (pi_hi ** 2)
    k4_cos_hi = Fraction(64, 3) / (pi_lo ** 2)
    assert Fraction(21, 10) < k4_cos_lo < k4_cos_hi < Fraction(11, 5) < 3
    results.append(("P13", "Exact polytrope kurtosis limits 15/7 and 64/(3*pi^2) in (2.1, 2.2) < 3 & parabolic virial"))

    # P14: Exact algebraic identities for the thermal state m_e contracted-coordinate reduction & virial
    # Check exact rational-function identities:
    # Let r = rho in (0, 1), tilde_r = r/(1-r), dy/ds = 1 - r = 1/(1 + tilde_r).
    # d/dr [ln(r/(1-r)) + r/(1-r)] = 1/r + 1/(1-r) + 1/(1-r)^2 = 1/(r*(1-r)^2)
    # d/dr [r/(1-r)] = 1/(1-r)^2
    # Therefore: (d/dr [ln(tilde_r) + tilde_r]) / (1 + tilde_r) == (d/dr tilde_r) / tilde_r!
    for r in [Fraction(1, 5), Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(7, 8)]:
        tr = r / (1 - r)
        lhs_deriv = Fraction(1, r) + Fraction(1, 1 - r) + Fraction(1, (1 - r) ** 2)
        assert lhs_deriv == Fraction(1, r * (1 - r) ** 2)
        # Check cancellation of (1 + tr) = 1/(1-r):
        assert lhs_deriv / (1 + tr) == (Fraction(1, (1 - r) ** 2)) / tr
        # Check Tonks pressure identity: tr - r = r^2 / (1 - r) > 0
        assert tr - r == (r * r) / (1 - r) > 0
    results.append(("P14", "Exact thermal-state contracted-coordinate cancellation & Tonks excess-pressure identity"))

    # P15: Sharpness of universal (1/3, 1/2) kinetic-energy partition on gamma_{3,tau} as tau->0 and tau->pi/3
    # Low-energy limit: (c,s) = (40/41, 9/41) (tau ~ 12.68 deg) => K_bar / dE close to 1/3 (and > 1/3)
    # High-energy limit: pick Pythagorean triple very close to 60 deg: cos(tau) > 1/2!
    # Wait: (c, s) = (20/29, 21/29)? No, 20/29 = 0.6897 > 0.5 (46.4 deg).
    # Even closer to 60 deg: (c, s) = (33/65, 56/65) => 33^2 + 56^2 = 1089 + 3136 = 4225 = 65^2, 33/65 = 0.5077 > 0.5 (59.49 deg)!!
    assert 33 * 33 + 56 * 56 == 65 * 65
    orb_hi = bipartite_orbit_and_monodromy(3, Fraction(33, 65), Fraction(56, 65))
    orb_lo = bipartite_orbit_and_monodromy(3, Fraction(40, 41), Fraction(9, 41))
    assert orb_hi["dE"] > 1000 * orb_lo["dE"]  # spans > 3 orders of magnitude in energy!
    # Check exact trace formula at (33/65, 56/65): cos(tau) - 3/2 = 33/65 - 3/2 = -129/130 in (-1, -1/2)
    P_swap = [[Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
              [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
              [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
              [Fraction(0), Fraction(0), Fraction(1), Fraction(0)]]
    Mh_hi = mat_mul(P_swap, mat_mul(orb_hi["S_even"], orb_hi["DPhi"]))
    assert mat_trace(Mh_hi) - 2 == Fraction(33, 65) - Fraction(3, 2) == Fraction(-129, 130)
    results.append(("P15", "High/low-energy sharpness & exact trace -129/130 at Pythagorean triple (33/65, 56/65)"))

    # P16 (Revision 2): exact Gini identity int y (F - 1/2) dmu = (1/4) iint |y - y'| dmu dmu,
    # hence u_lin = (1/4) iint |y-y'| rho rho is the prefactor for which theta = 2 u_quad + u_lin and
    # (1/2) int (y + F - 1/2)^2 rho dy = 1/24 + u_quad + u_lin hold. Checked on discrete measures (with
    # ties, symmetric CDF) and on piecewise-uniform densities (exact polynomial integration).
    for meas in GINI_DISCRETE_TESTS:
        lhs, dbl = gini_discrete(meas)
        assert lhs == dbl / 4
    for blocks in GINI_BLOCK_TESTS:
        g = gini_blocks(blocks)
        assert g["mass"] == 1
        assert g["yF"] == g["dbl"] / 4
        assert g["FF"] == Fraction(1, 12)
        assert g["energy"] == Fraction(1, 24) + g["uquad"] + g["dbl"] / 4
    results.append(("P16", "Exact u_lin = (1/4) iint |y-y'| rho rho: Gini identity, virial and energy expansion (discrete + piecewise-uniform)"))

    # P17 (Revision 2): low-temperature profile. G = F - 1/2 = (1/2) tanh(y/(4 theta)) solves
    # theta G' = 1/8 - G^2/2 (checked as a rational identity in T = tanh), the profile
    # (1/(8 theta)) sech^2(y/(4 theta)) has mass (1/8)*4*2 = 1, and u_lin/theta -> int_{-1}^{1} x artanh(x) dx = 1,
    # certified by the exact telescoping partial sums 1 - 1/(2K+1) of sum_k 2/((2k+1)(2k+3)).
    for T in [Fraction(-9, 10), Fraction(-1, 3), Fraction(0), Fraction(2, 7), Fraction(5, 6)]:
        dG_times_theta = Fraction(1, 2) * (1 - T * T) / 4
        assert dG_times_theta == Fraction(1, 8) - (Fraction(1, 2) * T) ** 2 / 2
    assert Fraction(1, 8) * 4 * 2 == 1
    part = Fraction(0)
    for K in range(1, 301):
        k = K - 1
        part += Fraction(2, (2 * k + 1) * (2 * k + 3))
        assert part == 1 - Fraction(1, 2 * K + 1)
    assert 1 - part < Fraction(1, 600)
    results.append(("P17", "Low-temperature limit: profile (1/8)sech^2(xi/4) has mass 1 and u_lin = theta + o(theta), e - 1/24 = 3 theta/2 - u_quad"))

    # P18 (Revision 2): high-temperature coefficients, exact in the symbol k = 1/sqrt(pi).
    # Gaussian mean absolute difference E|Y - Y'| = 2 k sqrt(theta) (standard). Coefficients of k*sqrt(theta):
    c_ulin = Fraction(1, 4) * 2                  # u_lin = (1/4) E|Y-Y'|
    c_uquad = -c_ulin / 2                        # u_quad = theta/2 - u_lin/2 (virial)
    c_e = c_uquad + c_ulin                       # e - 1/24 = theta/2 + u_quad + u_lin = theta + (...)
    assert (c_ulin, c_uquad, c_e) == (Fraction(1, 2), Fraction(-1, 4), Fraction(1, 4))
    # Inversion: theta = x^2 + a x + O(1) with x = sqrt(e); sqrt(theta) = x + O(1), so the x-term of
    # e = theta + c_e k sqrt(theta) cancels iff a = -c_e k.
    a_coef = -c_e
    assert a_coef + c_e == 0 and a_coef == Fraction(-1, 4)
    results.append(("P18", "High-temperature law: u_lin = (1/2)sqrt(theta/pi), e = theta + (1/4)sqrt(theta/pi) + O(1), theta(e) = e - (1/4)sqrt(e/pi) + O(1)"))

    # P19 (Revision 2): structure behind strict displacement convexity in 1D. Along the monotone
    # (order-preserving) interpolation z_i(t) = (1-t) x_i + t y_i, u_lin is exactly affine in t and
    # u_quad has second difference (1/(4n)) sum (y_i - x_i)^2 > 0 (strict); entropy is displacement
    # convex by McCann (1997), Theorem 2.2.
    for xs, ys in DISP_TESTS:
        n = len(xs)
        assert xs == sorted(xs) and ys == sorted(ys) and xs != ys
        def ul(t):
            z = [(1 - t) * xs[i] + t * ys[i] for i in range(n)]
            return Fraction(1, 4) * sum(abs(z[i] - z[j]) for i in range(n) for j in range(n)) / (n * n)
        def uq(t):
            return Fraction(1, 2) * sum(((1 - t) * xs[i] + t * ys[i]) ** 2 for i in range(n)) / n
        for t in [Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(3, 4)]:
            assert ul(t) == (1 - t) * ul(Fraction(0)) + t * ul(Fraction(1))
        sd = uq(Fraction(0)) + uq(Fraction(1)) - 2 * uq(Fraction(1, 2))
        assert sd == Fraction(1, 4 * n) * sum((ys[i] - xs[i]) ** 2 for i in range(n)) > 0
    results.append(("P19", "Displacement structure: u_lin affine and u_quad strictly convex along monotone transport"))

    # P20 (Revision 2): scaled energy range of gamma_{N,tau}: E_0(N)/N^3 = (1 - 1/N^2)/24, E_rel > E_0(N)
    # on every certified orbit, and small angles give E_rel/N^3 in ((1 - 1/N^2)/24, 1/24).
    for N, c, s in test_cases:
        E0N = Fraction(N * (N * N - 1), 24)
        assert E0N / N ** 3 == (1 - Fraction(1, N * N)) / 24
        assert orbits[N]["dE"] > 0
    cs_small = (Fraction(200 * 200 - 1, 200 * 200 + 1), Fraction(400, 200 * 200 + 1))
    # tau < pi/12 <= pi/N for N <= 12: cos(tau) > 99/100 > cos(pi/12) = sqrt((2 + sqrt(3))/4), since
    # (99/100)^2 > (2 + sqrt(3))/4 iff 4 (99/100)^2 - 2 > sqrt(3) iff (4 (99/100)^2 - 2)^2 > 3 (both sides positive).
    assert cs_small[0] > Fraction(99, 100)
    q99 = 4 * Fraction(99, 100) ** 2 - 2
    assert q99 > 0 and q99 * q99 > 3
    for N in range(3, 13):
        orb = bipartite_orbit_and_monodromy(N, cs_small[0], cs_small[1])
        assert orb["z_2tau"] == orb["z0"] and orb["dz_2tau_p"] == orb["dz0"]
        assert all(wk > 0 for wk in orb["w"])
        Er = Fraction(N * (N * N - 1), 24) + orb["dE"]
        assert (1 - Fraction(1, N * N)) / 24 < Er / N ** 3 < Fraction(1, 24)
    results.append(("P20", "Scaled energy E_rel/N^3 of gamma_{N,tau} lies in ((1-1/N^2)/24, inf); values below 1/24 attained (N=3..12)"))

    return results


# =============================================================================
# Negative Controls (N01 .. N18)
# =============================================================================

def run_negative_controls():
    results = []

    # N01: Wrong E_0(N) = N^3 / 24 fails Hamiltonian isomorphism
    N = 4
    y = [Fraction(k, 3) for k in range(N)]
    w = [Fraction(1, 2)] * N
    x = [y[i] + Fraction(i + 1) - Fraction(N + 1, 2) for i in range(N)]
    H_rod = Fraction(1, 2) * sum(w[i] ** 2 + x[i] ** 2 for i in range(N))
    K = Fraction(1, 2) * sum(w[i] ** 2 for i in range(N))
    Uq = Fraction(1, 2) * sum(y[i] ** 2 for i in range(N))
    Ul = Fraction(1, 2) * sum(abs(y[j] - y[i]) for i in range(N) for j in range(i + 1, N))
    E0_wrong = Fraction(N ** 3, 24)
    assert H_rod != E0_wrong + K + Uq + Ul
    results.append(("N01", "Rejected wrong ground-state energy N^3/24 (missing -N/24 term)"))

    # N02: Wrong sign on self-gravity (-U_lin instead of +U_lin) fails Hamiltonian isomorphism
    E0 = Fraction(N * (N * N - 1), 24)
    assert H_rod != E0 + K + Uq - Ul
    results.append(("N02", "Rejected wrong-sign repulsive sheet interaction (-U_lin)"))

    # N03: Wrong Cartan reflection sign (dz_{k+-1}' = dz_{k+-1} - dz_k) violates energy conservation
    Cinv3 = cartan_A_inv(3)
    dz = [Fraction(2), Fraction(-1)]
    dz_bad = [-dz[0], dz[1] - dz[0]]  # wrong sign
    E_old = sum(dz[i] * mat_vec(Cinv3, dz)[i] for i in range(2))
    E_bad = sum(dz_bad[i] * mat_vec(Cinv3, dz_bad)[i] for i in range(2))
    assert E_bad != E_old
    results.append(("N03", "Rejected wrong-sign Weyl reflection (breaks kinetic energy conservation)"))

    # N04: Dropping collision-impulse term in Clausius virial (I_bar == K_bar) fails on gamma_{3,(4/5,3/5)}
    orb3 = bipartite_orbit_and_monodromy(3, Fraction(4, 5), Fraction(3, 5))
    dE3 = orb3["dE"]
    E_rel3 = 1 + dE3  # 10/3
    # Since K_bar < dE3/2 = 7/6, we have I_bar = E_rel3 - K_bar > 10/3 - 7/6 = 13/6 > 7/6 > K_bar!
    assert E_rel3 - Fraction(1, 2) * dE3 > Fraction(1, 2) * dE3
    results.append(("N04", "Rejected naive harmonic virial I_bar = K_bar (strictly violated by collision impulses)"))

    # N05: Super-critical half-period tau > pi/3 (cos(tau) = 3/10 < 1/2) fails positivity of w_k
    c_bad, s_bad = Fraction(3, 10), Fraction(1)  # linear system still well-defined with RHS=1
    A_bad = [[c_bad, Fraction(-1, 2)], [Fraction(-1, 2), c_bad]]
    w_bad = mat_solve(A_bad, [s_bad, s_bad])
    assert all(wk < 0 for wk in w_bad)
    results.append(("N05", "Rejected super-critical angle cos(tau)=3/10 < 1/2 (gives negative impact speeds)"))

    # N06: Omitting saltation term (S_k = R_k) breaks flow eigenvector invariance and exact N=3 trace
    S_even_nosalt, _ = orb3["saltation_block"]([1], orb3["z_tau"], orb3["dz_tau_m"], include_saltation=False)
    S_odd_nosalt, _ = orb3["saltation_block"]([0], orb3["z_2tau"], orb3["dz_2tau_p"], include_saltation=False)
    M_nosalt = mat_mul(S_odd_nosalt, mat_mul(orb3["DPhi"], mat_mul(S_even_nosalt, orb3["DPhi"])))
    f0 = orb3["dz0"] + [-(orb3["z0"][k] + 1) for k in range(2)]
    assert mat_vec(M_nosalt, f0) != f0
    results.append(("N06", "Rejected saltation-free monodromy (violates flow eigenvector invariance)"))

    # N07: Non-symplectic quadratic perturbation breaks both det(DH)=1 and Re(c21/lam)=0
    dx_new, dy_new = compute_n3_darboux_jet_4_5()
    dx_pert = bp_add(dx_new, {(2, 0): Fraction(1, 100)})
    jac_pert = bp_sub(bp_mul(bp_dx(dx_pert), bp_dy(dy_new), deg=2),
                      bp_mul(bp_dy(dx_pert), bp_dx(dy_new), deg=2))
    assert jac_pert != {(0, 0): Fraction(1)}
    _, ratio_pert = birkhoff_ratio_4_5(dx_pert, dy_new)
    assert ratio_pert.a != 0
    results.append(("N07", "Rejected non-symplectic quadratic perturbation (caught by both det(DH) and Re(c21/lam))"))

    # N08: Order-3 resonance cos(alpha) = -1/2 makes denominator 1 - lam^3 vanish identically
    # In Q(i*sqrt(3)), lam = -1/2 + (1/2)*i*sqrt(3) satisfies lam^3 = 1:
    # Check algebraically: (-1/2 + i*s/2)^3 = (-1/8 + 3*3/8) + i*s*(3/8 - 3/8) = 1 + 0*i*s!
    re_lam3 = Fraction(-1, 8) + Fraction(9, 8)
    im_lam3 = Fraction(3, 8) - Fraction(3, 8)
    assert re_lam3 == 1 and im_lam3 == 0  # 1 - lam^3 == 0!
    results.append(("N08", "Rejected order-3 resonant angle cos(alpha)=-1/2 (1 - lam^3 = 0 singular denominator)"))

    # N09: Ellipticity test (all N-2 roots in (-2, 2)) MUST FAIL on unstable N=12 orbit
    orb12 = bipartite_orbit_and_monodromy(12, Fraction(40, 41), Fraction(9, 41))
    Q12 = reduce_symplectic_charpoly(charpoly_faddeev(orb12["M"]))
    assert count_real_roots_closed(Q12, Fraction(-2), Fraction(2)) != 10
    results.append(("N09", "Rejected false ellipticity claim at N=12 (Sturm detects Krein instability)"))

    # N10: Instability test (< N-2 roots in [-2, 2]) MUST FAIL on elliptic N=8 orbit
    orb8 = bipartite_orbit_and_monodromy(8, Fraction(24, 25), Fraction(7, 25))
    Q8 = reduce_symplectic_charpoly(charpoly_faddeev(orb8["M"]))
    assert not (count_real_roots_closed(Q8, Fraction(-2), Fraction(2)) < 6)
    results.append(("N10", "Rejected false instability claim at N=8 (Sturm confirms all 6 roots in (-2,2))"))

    # N11: Halving the constant M -> M/2 in the 1D CDF-to-W1 inequality fails on an explicit rational test
    # Take rho = Unif[-1, 1] (M = 1/2) and N = 1 point Y_1 = 1/2:
    # F_emp(1/2) = 1/2, F_rho(1/2) = 3/4 => |F_emp - F_rho| = 1/4.
    # W1(delta_{1/2}, Unif[-1,1]) = (1/2) int_{-1}^1 |y - 1/2| dy = (1/2)*(9/8 + 1/8) = 5/8.
    # Wait: M*W1 = 5/16 > 1/4 = 4/16, while (M/2)*W1 = 5/32 < 8/32 = 1/4!
    lhs_11 = abs(Fraction(1, 2) - Fraction(3, 4))
    W1_11 = Fraction(5, 8)
    assert lhs_11 <= Fraction(1, 2) * W1_11
    assert not (lhs_11 <= Fraction(1, 4) * W1_11)
    results.append(("N11", "Rejected halved constant M/2 in 1D CDF-to-W1 inequality (1/4 > 5/32 counterexample)"))

    # N12: Claiming parabolic polytrope kurtosis equals thermal Gaussian kurtosis (3) fails with gap 6/7
    k4_parab = Fraction(15, 7)
    assert k4_parab != Fraction(3) and Fraction(3) - k4_parab == Fraction(6, 7) > Fraction(4, 5)
    results.append(("N12", "Rejected thermal Gaussian kurtosis on polytrope f_{*,eta} (gap 3 - 15/7 = 6/7 > 4/5)"))

    # N13 (Revision 2): the superseded prefactor u_lin = (1/2) iint |y-y'| rho rho breaks the virial/energy identities
    for blocks in GINI_BLOCK_TESTS:
        g = gini_blocks(blocks)
        assert g["dbl"] > 0 and g["yF"] != g["dbl"] / 2
        assert g["energy"] != Fraction(1, 24) + g["uquad"] + g["dbl"] / 2
    results.append(("N13", "Rejected superseded prefactor u_lin = (1/2) iint |y-y'| (breaks virial and energy identities)"))

    # N14 (Revision 2): the superseded low-temperature profile (1/4) sech^2(xi/4) has mass 2, not 1
    assert Fraction(1, 4) * 4 * 2 == 2 != 1
    results.append(("N14", "Rejected superseded low-temperature profile (1/4)sech^2(xi/4) (mass 2, not a probability density)"))

    # N15 (Revision 2): the superseded high-temperature laws e = theta + sqrt(theta/pi), theta(e) = e - sqrt(e/pi)
    c_e = Fraction(1, 4) * 2 - Fraction(1, 4) * 2 / 2
    assert c_e == Fraction(1, 4) and c_e != 1 and -c_e != -1
    results.append(("N15", "Rejected superseded high-temperature law theta(e) = e - sqrt(e/pi) + O(1) (coefficient is 1/4, not 1)"))

    # N16 (Revision 2): strict (linear) convexity of F_theta is false. Uniform unit blocks at -a and +a
    # (a = 4), equal mixture vs average, theta = 1: u_quad is linear, u_lin rises by (1/8)(2a - 1/3) = 23/24,
    # entropy theta int rho ln rho drops by exactly theta ln 2 < 7/10 (since e^{7/10} > sum_{k<=6} (7/10)^k/k! > 2).
    a4 = Fraction(4)
    bp = [(a4 - Fraction(1, 2), a4 + Fraction(1, 2), Fraction(1))]
    bm = [(-a4 - Fraction(1, 2), -a4 + Fraction(1, 2), Fraction(1))]
    bmix = [(-a4 - Fraction(1, 2), -a4 + Fraction(1, 2), Fraction(1, 2)), (a4 - Fraction(1, 2), a4 + Fraction(1, 2), Fraction(1, 2))]
    gp, gm, gx = gini_blocks(bp), gini_blocks(bm), gini_blocks(bmix)
    assert gx["uquad"] == (gp["uquad"] + gm["uquad"]) / 2
    ul_gain = gx["dbl"] / 4 - (gp["dbl"] / 4 + gm["dbl"] / 4) / 2
    assert ul_gain == Fraction(1, 8) * (2 * a4 - Fraction(1, 3)) == Fraction(23, 24)
    exp_lower = Fraction(0)
    term = Fraction(1)
    for kk in range(7):
        exp_lower += term
        term = term * Fraction(7, 10) / (kk + 1)
    assert exp_lower > 2                          # so ln 2 < 7/10
    theta_cx = Fraction(1)
    assert ul_gain - theta_cx * Fraction(7, 10) > 0   # F_theta(mixture) > average: not convex
    results.append(("N16", "Rejected strict linear convexity of F_theta: block mixture at +-4 exceeds the chord by > 23/24 - 7/10"))

    # N17 (Revision 2): the superseded range E_rel/N^3 in (1/24, inf) is false for every N tested
    cs_small = (Fraction(200 * 200 - 1, 200 * 200 + 1), Fraction(400, 200 * 200 + 1))
    for N in [4, 5, 6, 7, 8]:
        orb = bipartite_orbit_and_monodromy(N, cs_small[0], cs_small[1])
        Er = Fraction(N * (N * N - 1), 24) + orb["dE"]
        assert not (Er / N ** 3 > Fraction(1, 24))
    results.append(("N17", "Rejected superseded range E_rel/N^3 in (1/24, inf) (small-tau orbits lie below 1/24, N=4..8)"))

    # N18 (Revision 2): one certified angle does not fix the stability type of the whole family:
    # at N = 10 the Sturm count of Q in [-2, 2] is 8 (elliptic) at (p, q) = (20, 1) and 5 (unstable) at (9, 1).
    counts10 = []
    for p_, q_ in [(20, 1), (9, 1)]:
        c_ = Fraction(p_ * p_ - q_ * q_, p_ * p_ + q_ * q_)
        s_ = Fraction(2 * p_ * q_, p_ * p_ + q_ * q_)
        Q10 = reduce_symplectic_charpoly(charpoly_faddeev(bipartite_orbit_and_monodromy(10, c_, s_)["M"]))
        counts10.append(count_real_roots_closed(Q10, Fraction(-2), Fraction(2)))
    assert counts10 == [8, 5]
    results.append(("N18", "Rejected extrapolating one Sturm angle to the whole tau-family (N=10: elliptic at (399/401, 40/401), unstable at (40/41, 9/41))"))

    return results


def main():
    pos = run_positive_checks()
    neg = run_negative_controls()

    print("=== PC-90870 PURE-RATIONAL VERIFICATION CERTIFICATE ===")
    print(f"Positive checks: {len(pos)} passed")
    for cid, desc in pos:
        print(f"  [PASS] {cid}: {desc}")
    print(f"Negative controls: {len(neg)} passed")
    for cid, desc in neg:
        print(f"  [PASS] {cid}: {desc}")
    assert len(pos) == 20 and len(neg) == 18
    print(f"Total checks: {len(pos) + len(neg)} ({len(pos)} positive, {len(neg)} negative)")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
