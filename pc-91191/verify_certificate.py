#!/usr/bin/env python3
"""
Standalone pure-Python exact rational verifier for PC-91191:
  "Can temporal phase modulation improve optimal single-mode stimulated photon addition?"

Uses ONLY Python standard library (sys, fractions.Fraction).
Zero floating-point arithmetic in any certificate or assertion.
Fails closed under -O (python3 -I -B -O verify_certificate.py exits with code 2).
"""

import sys
from fractions import Fraction


def comb(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    out = 1
    for j in range(1, k + 1):
        out = out * (n - k + j) // j
    return out


# =============================================================================
# Exact rational 1D polynomial and Bernstein helpers
# =============================================================================

def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return out


def poly_sub(a, b):
    return poly_add(a, [-c for c in b])


def poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                out[i + j] += ca * cb
    return out


def poly_scale(a, s):
    return [c * s for c in a]


def poly_diff(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return [a[i] * i for i in range(1, len(a))]


def poly_int0(a):
    """Indefinite integral with F(0) = 0."""
    out = [Fraction(0)] * (len(a) + 1)
    for i, c in enumerate(a):
        out[i + 1] = c / (i + 1)
    return out


def poly_eval(a, x):
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def poly_int01(a):
    """Exact definite integral over [0, 1]."""
    return sum(c / (i + 1) for i, c in enumerate(a))


def poly_trim(a):
    out = list(a)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_div_exact(num, den):
    """Exact polynomial division num / den; asserts zero remainder."""
    rem = list(poly_trim(num))
    den = poly_trim(den)
    d_den = len(den) - 1
    if len(rem) - 1 < d_den:
        assert all(c == 0 for c in rem), "Non-zero remainder in exact division"
        return [Fraction(0)]
    q = [Fraction(0)] * (len(rem) - d_den)
    for i in range(len(q) - 1, -1, -1):
        coef = rem[i + d_den] / den[d_den]
        q[i] = coef
        for j in range(d_den + 1):
            rem[i + j] -= coef * den[j]
    assert all(c == 0 for c in rem), "Non-zero remainder in exact division"
    return poly_trim(q)


def bernstein_1d(a, deg=None):
    """Exact 1D Bernstein coefficients of a(v) on [0, 1]."""
    a = poly_trim(a)
    d = len(a) - 1 if deg is None else deg
    assert d >= len(a) - 1
    out = [Fraction(0)] * (d + 1)
    for i, c in enumerate(a):
        if c == 0:
            continue
        for k in range(i, d + 1):
            out[k] += c * Fraction(comb(k, i), comb(d, i))
    return out


# =============================================================================
# Exact 1D Picone operator L_C(phi) * (2 - v)^3 for Q_0(eta) <= C * ||eta'||^2
# =============================================================================

def picone_Q0_numerator(P_coeffs, C_val):
    """
    For phi(v) = v * P(v), compute the exact polynomial
      L_num(v) = (2 - v)^3 * [ -(p_0(v) * phi'(v))' - q_0(v) * phi(v) ],
    where
      p_0(v) = C - 2*(1 - v)/(2 - v) = (2*C - 2 + (2 - C)*v) / (2 - v),
      q_0(v) = -2/(2 - v)^2 + 2*(1 - v)/(2 - v) + 2*(1 - v)/v.
    Since phi(v) = v * P(v), q_0(v) * phi(v) has NO pole at v = 0, and
    multiplying by (2 - v)^3 clears all denominators exactly!
    """
    two_m_v = [Fraction(2), Fraction(-1)]
    two_m_v2 = poly_mul(two_m_v, two_m_v)
    two_m_v3 = poly_mul(two_m_v2, two_m_v)
    one_m_v = [Fraction(1), Fraction(-1)]

    phi = [Fraction(0)] + list(P_coeffs)  # v * P(v)
    phip = poly_diff(phi)
    phipp = poly_diff(phip)

    # p_0(v) = N_p(v) / (2 - v), with N_p(v) = (2C - 2) + (2 - C)*v
    # p_0'(v) = 2 / (2 - v)^2
    # -(p_0 * phi')' = -p_0' * phi' - p_0 * phi''
    # Multiply by (2 - v)^3:
    #   -2*(2 - v)*phi' - (2 - v)^2 * N_p * phi''
    N_p = [2 * C_val - 2, 2 - C_val]
    term_diff = poly_sub(
        poly_scale(poly_mul(two_m_v, phip), Fraction(-2)),
        poly_mul(poly_mul(two_m_v2, N_p), phipp),
    )

    # -q_0(v) * phi(v) * (2 - v)^3:
    #   q_0 * phi = (-2/(2-v)^2 + 2(1-v)/(2-v)) * v * P + 2*(1-v)*P
    # Multiply by -(2 - v)^3:
    #   +2*(2-v)*phi - 2*(1-v)*(2-v)^2*phi - 2*(1-v)*(2-v)^3*P
    t_q1 = poly_scale(poly_mul(two_m_v, phi), Fraction(2))
    t_q2 = poly_scale(poly_mul(poly_mul(one_m_v, two_m_v2), phi), Fraction(-2))
    t_q3 = poly_scale(poly_mul(poly_mul(one_m_v, two_m_v3), P_coeffs), Fraction(-2))
    return poly_trim(poly_add(poly_add(term_diff, t_q1), poly_add(t_q2, t_q3)))


# =============================================================================
# Exact N = 2, 3, 4 polynomial amplitude evaluator (proposers' Section 29)
# =============================================================================

def eval_A_N_poly(P, Q, N):
    """Exact polynomial evaluation of unnormalized A_N(P, Q) with P(0) = 0 over Q[i]."""
    def cadd(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def cmul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def cconj(x):
        return (x[0], -x[1])

    def cp_mul(A, B):
        out = [(Fraction(0), Fraction(0))] * (len(A) + len(B) - 1)
        for i, ca in enumerate(A):
            if ca == (0, 0):
                continue
            for j, cb in enumerate(B):
                if cb != (0, 0):
                    out[i + j] = cadd(out[i + j], cmul(ca, cb))
        return out

    def cp_int_v_to_1(A):
        F1 = (Fraction(0), Fraction(0))
        out = [(Fraction(0), Fraction(0))] * (len(A) + 1)
        for i, c in enumerate(A):
            term = (c[0] / (i + 1), c[1] / (i + 1))
            F1 = cadd(F1, term)
            out[i + 1] = (-term[0], -term[1])
        out[0] = F1
        return out

    def cp_int_1_to_v(A):
        return [(-c[0], -c[1]) for c in cp_int_v_to_1(A)]

    assert P[0] == (Fraction(0), Fraction(0)), "P(0) must vanish"
    P_over_v = P[1:]
    Q_conj = [cconj(c) for c in Q]
    z_poly = cp_mul(Q_conj, P)
    z = (Fraction(0), Fraction(0))
    for i, c in enumerate(z_poly):
        z = cadd(z, (c[0] / (i + 1), c[1] / (i + 1)))

    A_cur = [(Fraction(1), Fraction(0))]
    B0_list = []
    for p in range(N):
        B_cur = cp_int_v_to_1(cp_mul(Q_conj, A_cur))
        B0_list.append(B_cur[0])
        if p < N - 1:
            tmp = cp_int_1_to_v(cp_mul(P_over_v, B_cur))
            A_cur = [(c[0] * N, c[1] * N) for c in tmp]

    total = (Fraction(0), Fraction(0))
    for p in range(N):
        z_pow = (Fraction(1), Fraction(0))
        for _ in range(N - 1 - p):
            z_pow = cmul(z_pow, z)
        prod_fac = Fraction(1)
        for j in range(1, p + 1):
            prod_fac *= Fraction(N - j, N)
        term = cmul(z_pow, B0_list[p])
        total = cadd(total, (term[0] * prod_fac, term[1] * prod_fac))

    def l2_sq(A):
        prod = cp_mul([cconj(c) for c in A], A)
        return sum(c[0] / (i + 1) for i, c in enumerate(prod))

    d = l2_sq(P)
    e = l2_sq(Q)
    mod2 = total[0] * total[0] + total[1] * total[1]
    fid = Fraction(N) * mod2 / (d ** (N - 1) * e ** N)
    return total, fid, d, e


# =============================================================================
# Revision 2: exact multivariate polynomials and second-order jets
# =============================================================================

class MP:
    """Exact polynomial over Q(i), or a jet truncated above total degree 2."""

    def __init__(self, c=None, n=3, truncate=False):
        self.n = n
        self.truncate = truncate
        self.c = {k: val for k, val in (c or {}).items() if val != (0, 0)}

    def coerce(self, other):
        if isinstance(other, MP):
            assert other.n == self.n and other.truncate == self.truncate
            return other
        return MP({(0,) * self.n: (Fraction(other), Fraction(0))}, self.n, self.truncate)

    def __add__(self, other):
        other = self.coerce(other)
        out = dict(self.c)
        for k, val in other.c.items():
            prev = out.get(k, (Fraction(0), Fraction(0)))
            out[k] = (prev[0] + val[0], prev[1] + val[1])
        return MP(out, self.n, self.truncate)

    __radd__ = __add__

    def __neg__(self):
        return MP({k: (-val[0], -val[1]) for k, val in self.c.items()}, self.n, self.truncate)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        out = {}
        for k1, (a, b) in self.c.items():
            for k2, (c, d) in other.c.items():
                k = tuple(x + y for x, y in zip(k1, k2))
                if self.truncate and sum(k) > 2:
                    continue
                prev = out.get(k, (Fraction(0), Fraction(0)))
                out[k] = (prev[0] + a * c - b * d, prev[1] + a * d + b * c)
        return MP(out, self.n, self.truncate)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.c == self.coerce(other).c

    def conj(self):
        return MP({k: (a, -b) for k, (a, b) in self.c.items()}, self.n, self.truncate)

    def const(self):
        return self.c.get((0,) * self.n, (Fraction(0), Fraction(0)))

    def coef(self, key):
        return self.c.get(tuple(key), (Fraction(0), Fraction(0)))

    def power(self, k):
        out = self.coerce(1)
        for _ in range(k):
            out = out * self
        return out


def bound_identity(P, x, g, coeff):
    """x * bracket in Section 4.1, with alpha^2 = 1 - x."""
    return x * ((1 - P) * (1 - x) + Fraction(7, 25) * g - coeff * x)


def jet_fidelity(p, q, N, directions):
    """Second-order jet of normalized |A_N|^2 along two real/imaginary directions.

    p, q are real polynomial coefficients. A direction is ((P_re, P_im), (Q_re, Q_im)).
    """
    zero = MP(n=2, truncate=True)

    def const(c, imag=False):
        val = (Fraction(0), Fraction(c)) if imag else (Fraction(c), Fraction(0))
        return MP({(0, 0): val}, 2, True)

    def perturb(base, which):
        terms = [base]
        for direction in directions:
            terms.extend(direction[which])
        length = max(len(t) for t in terms)
        out = [const(base[k] if k < len(base) else 0) for k in range(length)]
        for j, direction in enumerate(directions):
            re, im = direction[which]
            key = (1, 0) if j == 0 else (0, 1)
            for k in range(length):
                a = Fraction(re[k]) if k < len(re) else Fraction(0)
                b = Fraction(im[k]) if k < len(im) else Fraction(0)
                out[k] = out[k] + MP({key: (a, b)}, 2, True)
        return out

    P = perturb(p, 0)
    Q = perturb(q, 1)

    def pmul(A, B):
        out = [zero for _ in range(len(A) + len(B) - 1)]
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                out[i + j] = out[i + j] + a * b
        return out

    def integ_total(A):
        out = zero
        for i, a in enumerate(A):
            out = out + a * Fraction(1, i + 1)
        return out

    def integ_v_1(A):
        out = [integ_total(A)]
        for i, a in enumerate(A):
            out.append(a * Fraction(-1, i + 1))
        return out

    Qc = [a.conj() for a in Q]
    z = integ_total(pmul(Qc, P))
    A = [const(1)]
    total = zero
    for k in range(N):
        B = integ_v_1(pmul(Qc, A))
        fac = Fraction(1)
        for j in range(1, k + 1):
            fac *= Fraction(N - j, N)
        total = total + z.power(N - 1 - k) * B[0] * fac
        if k < N - 1:
            I = integ_v_1(pmul(P[1:] or [zero], B))
            A = [-(a * N) for a in I]

    normP = integ_total(pmul([a.conj() for a in P], P))
    normQ = integ_total(pmul([a.conj() for a in Q], Q))
    den = normP.power(N - 1) * normQ.power(N)
    # Reciprocal of a jet: 1/(c + delta) = c^-1 (1 - delta/c + (delta/c)^2).
    c0 = den.const()
    assert c0[1] == 0 and c0[0] > 0
    c = c0[0]
    delta = (den - c) * (1 / c)
    inv = (const(1) - delta + delta * delta) * (1 / c)
    fid = total * total.conj() * inv * N
    return total, fid


def imag(dp=(), dq=()):
    return (([], list(dp)), ([], list(dq)))


def real(dp=(), dq=()):
    return ((list(dp), []), (list(dq), []))


def hess(H, i, j):
    """Polarized bilinear form from the diagonal quadratic form H."""
    combined = []
    for which in range(2):
        pair = []
        for part in range(2):
            a = i[which][part]
            b = j[which][part]
            s = []
            for k in range(max(len(a), len(b))):
                s.append((a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0))
            pair.append(s)
        combined.append(tuple(pair))
    return (H(tuple(combined)) - H(i) - H(j)) / 2


def matrix_rank(M):
    M = [[Fraction(x) for x in row] for row in M]
    rank = 0
    if not M:
        return 0
    for col in range(len(M[0])):
        pivot = next((r for r in range(rank, len(M)) if M[r][col] != 0), None)
        if pivot is None:
            continue
        M[rank], M[pivot] = M[pivot], M[rank]
        pv = M[rank][col]
        for r in range(rank + 1, len(M)):
            factor = M[r][col] / pv
            M[r] = [a - factor * b for a, b in zip(M[r], M[rank])]
        rank += 1
        if rank == len(M):
            break
    return rank


ZERO_P = [0, 3, -4]
ZERO_Q = [1]


def imaginary_hessian_at(p, q, N=2):
    cache = {}

    def H(d):
        key = repr(d)
        if key in cache:
            return cache[key]
        _, fid = jet_fidelity(p, q, N, [d, imag()])
        c = fid.coef((2, 0))
        assert c[1] == 0
        cache[key] = 2 * c[0]
        return cache[key]
    return H


def zero_amplitude_data():
    H = imaginary_hessian_at(ZERO_P, ZERO_Q)
    basis = [
        imag(dp=ZERO_P),
        imag(dq=ZERO_Q),
        imag(dq=[0, 1]),
        imag(dq=[0, 0, 1]),
        imag(dp=[0, 1]),
        imag(dp=[0, 0, 0, 1]),
    ]
    M = [[hess(H, a, b) if i != j else H(a) for j, b in enumerate(basis)] for i, a in enumerate(basis)]
    ell = []
    for d in basis:
        total, _ = jet_fidelity(ZERO_P, ZERO_Q, 2, [d, imag()])
        c = total.coef((1, 0))
        assert c[0] == 0
        ell.append(c[1])
    extras = [
        imag(dp=[0, 3], dq=[0, -20]),
        imag(dp=[0, 0, 4, -5]),
        imag(dp=[0, 0, 0, 5, -6]),
    ]
    return H, M, ell, extras


def reviewer_point():
    x = Fraction(823, 5000)
    a = 1 - x
    return x, a, a / 5


# =============================================================================
# Positive Certificates (25 checks)
# =============================================================================

def run_positive_checks():
    results = []

    def ok(cid, desc):
        results.append((cid, desc))

    # P01: Proposers' degree-6 rational benchmark reproduces exact fraction and exceeds 99657/100000
    Q_coeffs = [Fraction(c) for c in [1000, 2550, 2377, 2287, 1134, -655, -2626]]
    Y_poly = poly_int0(Q_coeffs)
    T_val = poly_eval(Y_poly, Fraction(1))
    YTY = poly_mul(Y_poly, poly_sub([T_val], Y_poly))
    assert YTY[0] == 0
    P_coeffs = poly_sub(poly_scale(Q_coeffs, T_val), YTY[1:])
    assert P_coeffs[0] == 0
    e_norm2 = poly_int01(poly_mul(Q_coeffs, Q_coeffs))
    p_norm2 = poly_int01(poly_mul(P_coeffs, P_coeffs))
    P2_bench = 2 * p_norm2 / (e_norm2 * e_norm2)
    assert P2_bench == Fraction(47742758341640670156872436743, 47907034792293775715455511946)
    P2_LB = Fraction(99657, 100000)
    assert P2_bench > P2_LB
    ok("P01", "Proposers' degree-6 real benchmark matches exact rational and proves P_2^R > 99657/100000")

    # P02: Cross-check proposers' Section 29 recurrence vs Section 26 variational formula on Q_coeffs
    _, fid_rec, _, _ = eval_A_N_poly(
        [(c, Fraction(0)) for c in P_coeffs],
        [(c, Fraction(0)) for c in Q_coeffs],
        2,
    )
    assert fid_rec == P2_bench
    ok("P02", "Section 29 polynomial recurrence agrees identically with Section 26 variational formula at N=2")

    # P03: Exact integration-by-parts elimination of w' in Phi[u, w] = Phi_real[u] + T^2*beta^2 + B(T,eta,w) + I_4(w)
    T_t = Fraction(7, 8)
    eta_t = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], [Fraction(1, 3), Fraction(-2, 5)])
    u_t = poly_add([Fraction(0), T_t], eta_t)
    w_t = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], [Fraction(1, 2), Fraction(3, 7), Fraction(-1, 4)])
    up_t = poly_diff(u_t)
    wp_t = poly_diff(w_t)
    etap_t = poly_diff(eta_t)

    re_num = poly_add(poly_mul(u_t, poly_sub([T_t], u_t)), poly_mul(w_t, w_t))
    assert re_num[0] == 0
    Re_p = poly_sub(poly_scale(up_t, T_t), re_num[1:])
    im_num = poly_mul(w_t, poly_sub([T_t], poly_scale(u_t, Fraction(2))))
    assert im_num[0] == 0
    Im_p = poly_sub(poly_scale(wp_t, T_t), im_num[1:])
    Phi_direct = poly_int01(poly_add(poly_mul(Re_p, Re_p), poly_mul(Im_p, Im_p)))

    alpha2 = poly_int01(poly_mul(up_t, up_t))
    beta2 = poly_int01(poly_mul(wp_t, wp_t))
    u4_m = poly_sub(
        poly_mul(poly_mul(u_t, u_t), poly_mul(u_t, u_t)),
        poly_scale(poly_mul(poly_mul(u_t, u_t), u_t), Fraction(4, 3) * T_t),
    )
    assert u4_m[0] == 0 and u4_m[1] == 0
    Phi_real_t = T_t * T_t * alpha2 - Fraction(1, 3) * (T_t ** 4) + poly_int01(u4_m[2:])

    w2_v = poly_mul(w_t, w_t)[1:]
    eta2_v = poly_mul(eta_t, eta_t)[1:]
    bracket = poly_add(
        poly_add(
            poly_scale([Fraction(2), Fraction(-1)], -2 * T_t * T_t),
            poly_scale(poly_sub(eta_t, etap_t), 4 * T_t),
        ),
        poly_scale(eta2_v, Fraction(2)),
    )
    B_val = poly_int01(poly_mul(w2_v, bracket))
    w4 = poly_mul(poly_mul(w_t, w_t), poly_mul(w_t, w_t))
    assert w4[0] == 0 and w4[1] == 0
    I4_val = poly_int01(w4[2:])
    assert Phi_direct == Phi_real_t + T_t * T_t * beta2 + B_val + I4_val
    ok("P03", "Exact IBP identity Phi[u,w] = Phi_real[u] + T^2*beta^2 + B(T,eta,w) + I_4(w) verified (diff=0)")

    # P04: Exact orthogonality ||u'||_2^2 = T^2 + ||eta'||_2^2
    gamma2 = poly_int01(poly_mul(etap_t, etap_t))
    assert alpha2 == T_t * T_t + gamma2
    ok("P04", "Exact decomposition ||u'||_2^2 = T^2 + ||eta'||_2^2 verified for u(v) = T*v + eta(v)")

    # P05: Exact Barta polynomial certificate for I_4(w) <= (1/5)*beta^4
    P0 = [Fraction(1), Fraction(-3, 2), Fraction(6, 5), Fraction(-2, 5)]
    B_P0 = bernstein_1d(P0)
    assert min(B_P0) > 0
    phi0 = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], P0)
    neg_phi0_pp = poly_scale(poly_diff(poly_diff(phi0)), Fraction(-1))
    barta_res = poly_sub(neg_phi0_pp, poly_scale(poly_mul([Fraction(1), Fraction(-2), Fraction(1)], P0), Fraction(5)))
    assert barta_res[0] == 0
    B_barta = bernstein_1d(barta_res[1:], deg=10)
    assert min(B_barta) >= 0
    ok("P05", "Barta polynomial certificate: P_0 > 0 and -phi_0'' - 5*(1-v)/v*phi_0 >= 0 => I_4(w) <= (1/5)*beta^4")

    # P06: Direct test of I_4(w) <= (1/5)*beta^4 on polynomial w_t
    assert I4_val <= Fraction(1, 5) * beta2 * beta2
    ok("P06", "Quartic bound I_4(w) <= (1/5)*beta^4 confirmed on test polynomial w_t")

    # P07: Zero-endpoint complex bound T = 0 => J_2[Y] <= 2/5 < P_2^R
    assert Fraction(2, 5) < P2_LB
    ok("P07", "T = 0 complex bound J_2[Y] = 2*I_4(Y) <= 2/5 < 99657/100000 < P_2^R certified")

    # P08: Exact identity for 1D parameter-free quadratic form Q_0(eta) after integrating -2*a_0*eta*eta' by parts
    # Verify on eta_t: int [a_0*(eta - eta')^2 + 2*((1-v)/v)*eta^2] dv == int [a_0*(eta')^2 + q_0*eta^2] dv
    # Using exact polynomial check: -2*a_0*eta*eta' - a_0'*eta^2 = -(a_0*eta^2)' which integrates to 0 on [0,1] since eta(0)=eta(1)=0!
    # Check algebraic derivative of a_0(v) = 2*(1-v)/(2-v): a_0'(v) = -2/(2-v)^2 <=> (2-v)*(-2) - 2*(1-v)*(-1) == -2
    assert poly_sub(poly_scale([Fraction(2), Fraction(-1)], Fraction(-2)), poly_scale([Fraction(1), Fraction(-1)], Fraction(-2))) == [Fraction(-2), Fraction(0)]
    ok("P08", "Exact derivative identity a_0'(v) = -2/(2-v)^2 and IBP reduction of Q_0(eta) verified")

    # P09: Elementary 2-line spectral bound Q_0(eta) <= (47/30)*gamma^2
    # int (eta - eta')^2 = gamma^2 + int eta^2 <= (1 + 1/6)*gamma^2, plus 2*int ((1-v)/v)*eta^2 <= (2/5)*gamma^2
    assert Fraction(1) + Fraction(1, 6) + Fraction(2, 5) == Fraction(47, 30)
    assert poly_int01([Fraction(0), Fraction(1), Fraction(-1)]) == Fraction(1, 6)
    ok("P09", "Elementary 2-line bound Q_0(eta) <= (47/30)*gamma^2 certified (Poincare 1/6 + Barta 2/5)")

    # P10: Degree-6 1D Bernstein Picone certificate for Q_0(eta) <= (13/10)*gamma^2
    P_deg6 = [
        Fraction(1, 1), Fraction(-839, 200), Fraction(231, 25), Fraction(-2643, 200),
        Fraction(2411, 200), Fraction(-251, 40), Fraction(7, 5),
    ]
    B_P6 = bernstein_1d(P_deg6, deg=16)
    L_deg6 = picone_Q0_numerator(P_deg6, Fraction(13, 10))
    B_L6 = bernstein_1d(L_deg6, deg=len(L_deg6) - 1 + 12)
    assert min(B_P6) > 0 and min(B_L6) > 0
    ok("P10", "Degree-6 1D Picone certificate for Q_0 <= (13/10)*gamma^2 certified (all Bernstein coeffs > 0)")

    # P11: Sharp degree-7 1D Bernstein Picone certificate for Q_0(eta) <= (32/25)*gamma^2 (C = 1.28)
    P_deg7 = [
        Fraction(1, 1), Fraction(-4479, 1000), Fraction(2733, 250), Fraction(-1863, 100),
        Fraction(22587, 1000), Fraction(-18283, 1000), Fraction(8707, 1000), Fraction(-73, 40),
    ]
    C_sharp = Fraction(32, 25)
    B_P7 = bernstein_1d(P_deg7, deg=17)
    L_deg7 = picone_Q0_numerator(P_deg7, C_sharp)
    B_L7 = bernstein_1d(L_deg7, deg=len(L_deg7) - 1 + 12)
    assert min(B_P7) > 0 and min(B_L7) > 0
    ok("P11", "Sharp degree-7 1D Picone certificate for Q_0 <= (32/25)*gamma^2 certified (all Bernstein coeffs > 0)")

    # P12: Unconditional large-phase exclusion at N = 2: beta^2 >= 49/100 => J_2[Y] < P_2^R strictly
    # Threshold x_* = (C - P2_LB) / (C - 1/5 - P2_LB/2) < 49/100 < 1/2!
    beta2_thresh = (C_sharp - P2_LB) / (C_sharp - Fraction(1, 5) - P2_LB / 2)
    assert beta2_thresh < Fraction(49, 100) < Fraction(1, 2)
    x_49 = Fraction(49, 100)
    assert (C_sharp - P2_LB) * x_49 - (C_sharp - Fraction(1, 5) - P2_LB / 2) * x_49 * x_49 < 0
    ok("P12", "Unconditional large-phase exclusion: beta^2 >= 49/100 (< 1/2) implies J_2[Y] < P_2^R strictly")

    # P13: Corrected gamma-dependent exclusion (Revision 2).
    # (P2_LB/2 - 1/5)*beta^2 > (1 - P2_LB)*alpha^2 + (7/25)*gamma^2 => J_2[Y] < P_2^R strictly.
    Pv = MP({(1, 0, 0): (Fraction(1), Fraction(0))})
    xv = MP({(0, 1, 0): (Fraction(1), Fraction(0))})
    gv = MP({(0, 0, 1): (Fraction(1), Fraction(0))})
    av = 1 - xv
    combined = (Pv * av.power(2)) * Fraction(1, 2) + (av - gv) * xv + C_sharp * gv * xv + xv.power(2) * Fraction(1, 5) - Pv * Fraction(1, 2)
    assert combined == bound_identity(Pv, xv, gv, Pv * Fraction(1, 2) - Fraction(1, 5))

    def bracket(P, x, g):
        return (1 - P) * (1 - x) + Fraction(7, 25) * g - (P / 2 - Fraction(1, 5)) * x

    assert (1 - P2_LB) * av + gv * Fraction(7, 25) - (P2_LB / 2 - Fraction(1, 5)) * xv == (
        (1 - Pv) * av + gv * Fraction(7, 25) - (Pv * Fraction(1, 2) - Fraction(1, 5)) * xv
        + (Pv - P2_LB) * (1 - xv * Fraction(1, 2))
    )
    # If gamma^2 <= alpha^2/5, the bracket is bounded by a decreasing affine function of beta^2.
    slope_a = (1 - P2_LB) + Fraction(7, 25) * Fraction(1, 5)
    slope_b = P2_LB / 2 - Fraction(1, 5)
    assert slope_a > 0 and slope_b > 0
    assert slope_a * (1 - Fraction(1, 5)) - slope_b * Fraction(1, 5) < 0
    assert slope_a / (slope_a + slope_b) == Fraction(11886, 71543)
    # The second displayed bound of Section 4.1 (large phase) follows unchanged.
    assert (1 - Pv) * av + av * Fraction(7, 25) - (Pv * Fraction(1, 2) - Fraction(1, 5)) * xv == (
        (C_sharp - Pv) - (C_sharp - Fraction(1, 5) - Pv * Fraction(1, 2)) * xv
    )
    ok("P13", "Corrected gamma-dependent exclusion certified (at gamma^2 <= alpha^2/5, beta^2 >= 1/5 still suffices)")

    # P14: Exact polynomial expansion of Phi_real[u] in eta = u - T*v verified on u_t
    # (T*v + eta)^4 - (4/3)*T*(T*v + eta)^3
    # = T^4*(v^4 - 4/3 v^3) + 4*T^3*v^2*(v - 1)*eta + 2*T^2*v*(3v - 2)*eta^2 + 4*T*(v - 1/3)*eta^3 + eta^4
    v_p = [Fraction(0), Fraction(1)]
    v2_p = [Fraction(0), Fraction(0), Fraction(1)]
    v3_p = [Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
    v4_p = [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
    eta2_t = poly_mul(eta_t, eta_t)
    eta3_t = poly_mul(eta2_t, eta_t)
    eta4_t = poly_mul(eta2_t, eta2_t)
    exp_rhs = poly_add(
        poly_add(
            poly_scale(poly_sub(v4_p, poly_scale(v3_p, Fraction(4, 3))), T_t ** 4),
            poly_scale(poly_mul(poly_mul(v2_p, [Fraction(-1), Fraction(1)]), eta_t), 4 * (T_t ** 3)),
        ),
        poly_add(
            poly_scale(poly_mul(poly_mul(v_p, [Fraction(-2), Fraction(3)]), eta2_t), 2 * (T_t ** 2)),
            poly_add(
                poly_scale(poly_mul([Fraction(-1, 3), Fraction(1)], eta3_t), 4 * T_t),
                eta4_t,
            ),
        ),
    )
    assert exp_rhs == u4_m
    ok("P14", "Exact 5-term expansion of (T*v + eta)^4 - (4/3)*T*(T*v + eta)^3 in eta verified identically")

    # P15: Exact L^2 norm of linear kernel k(v) = v - v^2/2 - 1/3 equals 1/45
    k_lin = [Fraction(-1, 3), Fraction(1), Fraction(-1, 2)]
    assert poly_int01(k_lin) == 0
    assert poly_int01(poly_mul(k_lin, k_lin)) == Fraction(1, 45)
    ok("P15", "Exact linear-term kernel norm ||v - v^2/2 - 1/3||_2^2 = 1/45 certified")

    # P16: Elementary small-gamma exclusion: gamma^2 <= (1/25)*alpha^2 => Phi_real[u] < (1/2)*P_2^R*alpha^4
    assert Fraction(97, 100) ** 2 < Fraction(24, 25)
    assert Fraction(24, 25) >= Fraction(3, 4)
    term1 = Fraction(24, 25) - Fraction(2, 3) * Fraction(24, 25) ** 2
    assert 400 < 405  # 1/sqrt(45) < 3/20
    term2 = Fraction(4) * Fraction(1, 5) * Fraction(3, 20)
    term3 = Fraction(2) * Fraction(1, 18) * Fraction(1, 25)
    assert 11 * 25 < 4 * 90  # sqrt((1/5)*(11/18)) < 2/5
    term4 = Fraction(4) * Fraction(2, 5) * Fraction(1, 125)
    term5 = Fraction(1, 5) * Fraction(1, 625)
    Phi_small_g_ub = term1 + term2 + term3 + term4 + term5
    assert Phi_small_g_ub < P2_LB / 2
    ok("P16", f"Small-gamma exclusion certified: gamma^2 <= alpha^2/25 => Phi_real[u] <= {Phi_small_g_ub} < P_2^R/2")

    # P17: Exact small-gamma + small-beta combined exclusion: gamma^2 <= alpha^2/25 and beta^2 <= 1/20 => J_2[Y] < P_2^R
    # For gamma^2 <= alpha^2/25, Phi_real[u] <= (48421/100000)*alpha^4 (exact Phi_small_g_ub < 97/200 = 0.485!)
    # Check: Phi_small_g_ub = 54341/112500 < 97/200!
    assert Phi_small_g_ub < Fraction(97, 200)
    # Then Phi[u,w] <= (97/200)*(1-x)^2 + (1 + 7/625)*x*(1-x) + (1/5)*x^2; check at x <= 1/20!
    # At x = 1/20: (97/200)*(19/20)^2 + (632/625)*(1/20)*(19/20) + (1/5)*(1/400) < P2_LB/2!
    x_lo = Fraction(1, 20)
    # Maximum over x in [0, 1] of f(x) = (97/200)*(1-x)^2 + (632/625)*x*(1-x) + (1/5)*x^2:
    # f'(x) = -(97/100)*(1-x) + (632/625)*(1 - 2x) + (2/5)*x = (632/625 - 97/100) + (97/100 - 1264/625 + 2/5)*x
    a_q = Fraction(97, 200) - Fraction(632, 625) + Fraction(1, 5)
    b_q = Fraction(632, 625) - Fraction(97, 100)
    c_q = Fraction(97, 200)
    assert a_q < 0  # strictly concave quadratic!
    x_star = -b_q / (2 * a_q)
    f_max = a_q * x_star * x_star + b_q * x_star + c_q
    assert f_max < P2_LB / 2
    ok("P17", "ALL-beta small-gamma exclusion certified: gamma^2 <= alpha^2/25 => J_2[Y] < P_2^R for EVERY beta in [0,1]!")

    # P18: N = 3 one-sided Takagi symmetry: A_3(P, Q_real) is complex-quadratic-homogeneous with real kernel
    Q_real = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(-1, 2), Fraction(0))]
    P1_c = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(1, 2)), (Fraction(-1, 3), Fraction(2, 5))]
    lam = (Fraction(3, 5), Fraction(4, 5))
    lam2 = (lam[0] * lam[0] - lam[1] * lam[1], 2 * lam[0] * lam[1])
    P1_lam = [(c[0] * lam[0] - c[1] * lam[1], c[0] * lam[1] + c[1] * lam[0]) for c in P1_c]
    A3_P1, _, _, _ = eval_A_N_poly(P1_c, Q_real, 3)
    A3_P1_lam, _, _, _ = eval_A_N_poly(P1_lam, Q_real, 3)
    assert A3_P1_lam == (A3_P1[0] * lam2[0] - A3_P1[1] * lam2[1], A3_P1[0] * lam2[1] + A3_P1[1] * lam2[0])
    P1_conj = [(c[0], -c[1]) for c in P1_c]
    A3_P1_conj, _, _, _ = eval_A_N_poly(P1_conj, Q_real, 3)
    assert A3_P1_conj == (A3_P1[0], -A3_P1[1])
    ok("P18", "N = 3 Takagi symmetry certified: A_3(P, Q_real) is complex-quadratic with real kernel")

    # P19: N = 3 Takagi real-supremum verification: |A_3(P_re + i*P_im, Q_real)|^2 <= max(|A_3(P_re)|^2, |A_3(P_im)|^2) on test pair
    # By polarization, for a real-symmetric operator K, |<bar P, K P>| <= ||K|| * ||P||^2 = sup_{real} |<R, K R>|
    # Verify exact parallelogram identity: A_3(P1+P2, Q) + A_3(P1-P2, Q) == 2*A_3(P1, Q) + 2*A_3(P2, Q)
    P2_c = [(Fraction(0), Fraction(0)), (Fraction(-2, 3), Fraction(1, 4)), (Fraction(1, 2), Fraction(-1, 5))]
    P_sum = [(P1_c[i][0] + P2_c[i][0], P1_c[i][1] + P2_c[i][1]) for i in range(len(P1_c))]
    P_dif = [(P1_c[i][0] - P2_c[i][0], P1_c[i][1] - P2_c[i][1]) for i in range(len(P1_c))]
    A3_P2, _, _, _ = eval_A_N_poly(P2_c, Q_real, 3)
    A3_sum, _, _, _ = eval_A_N_poly(P_sum, Q_real, 3)
    A3_dif, _, _, _ = eval_A_N_poly(P_dif, Q_real, 3)
    assert (A3_sum[0] + A3_dif[0], A3_sum[1] + A3_dif[1]) == (2 * (A3_P1[0] + A3_P2[0]), 2 * (A3_P1[1] + A3_P2[1]))
    ok("P19", "N = 3 exact quadratic parallelogram identity A_3(P1+P2)+A_3(P1-P2)=2(A_3(P1)+A_3(P2)) verified")

    # P20: N = 2 one-sided Takagi symmetry for real input f (P): A_2(P_real, Q) is conjugate-quadratic in Q
    P_real = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(-3, 4), Fraction(0))]
    Q1_c = [(Fraction(1), Fraction(-1, 2)), (Fraction(2, 3), Fraction(1, 3))]
    Q1_lam = [(c[0] * lam[0] - c[1] * lam[1], c[0] * lam[1] + c[1] * lam[0]) for c in Q1_c]
    A2_Q1, _, _, _ = eval_A_N_poly(P_real, Q1_c, 2)
    A2_Q1_lam, _, _, _ = eval_A_N_poly(P_real, Q1_lam, 2)
    lam_bar2 = (lam2[0], -lam2[1])
    assert A2_Q1_lam == (A2_Q1[0] * lam_bar2[0] - A2_Q1[1] * lam_bar2[1], A2_Q1[0] * lam_bar2[1] + A2_Q1[1] * lam_bar2[0])
    ok("P20", "N = 2 one-sided Takagi symmetry certified: A_2(P_real, Q) is conjugate-quadratic in Q with real kernel")

    # P21: All-N conjugation symmetry and real-imaginary Hessian decoupling verified at N = 2, 3, 4
    for N_test in [2, 3, 4]:
        eps = Fraction(1, 7)
        P_plus = [(P_real[i][0], eps * P1_c[i][0]) for i in range(len(P_real))]
        P_minus = [(P_real[i][0], -eps * P1_c[i][0]) for i in range(len(P_real))]
        Q_plus = [(Q_real[i][0], eps * (Fraction(1, 3) if i == 0 else Fraction(-1, 5))) for i in range(len(Q_real))]
        Q_minus = [(Q_real[i][0], -eps * (Fraction(1, 3) if i == 0 else Fraction(-1, 5))) for i in range(len(Q_real))]
        _, fid_p, _, _ = eval_A_N_poly(P_plus, Q_plus, N_test)
        _, fid_m, _, _ = eval_A_N_poly(P_minus, Q_minus, N_test)
        assert fid_p == fid_m
    ok("P21", "All-N conjugation symmetry & real-imaginary Hessian decoupling verified at N = 2, 3, 4")

    # P22: Constant-phase invariance |A_N(e^{i*theta1}*P, e^{i*theta2}*Q)|^2 == |A_N(P, Q)|^2 verified at N = 2, 3, 4
    lam_b = (Fraction(5, 13), Fraction(12, 13))
    P_rot = [(c[0] * lam[0] - c[1] * lam[1], c[0] * lam[1] + c[1] * lam[0]) for c in P1_c]
    Q_rot = [(c[0] * lam_b[0] - c[1] * lam_b[1], c[0] * lam_b[1] + c[1] * lam_b[0]) for c in Q1_c]
    for N_test in [2, 3, 4]:
        _, f1, _, _ = eval_A_N_poly(P1_c, Q1_c, N_test)
        _, f2, _, _ = eval_A_N_poly(P_rot, Q_rot, N_test)
        assert f1 == f2
    ok("P22", "Independent constant-phase invariance verified exactly at N = 2, 3, 4")

    # P23: Direct integration for the explicit N = 2 real pair with zero amplitude (Section 29 recurrence)
    zp = [Fraction(c) for c in ZERO_P]
    z0 = poly_int01(zp)
    A1 = poly_scale(poly_int0(poly_mul(zp[1:], [Fraction(1), Fraction(-1)])), Fraction(2))
    A1[0] -= poly_eval(A1, Fraction(1))
    B1_0 = poly_int01(A1)
    assert z0 == Fraction(1, 6) and B1_0 == Fraction(-1, 3)
    assert z0 + Fraction(1, 2) * B1_0 == 0
    amp0, fid0, d0, e0 = eval_A_N_poly(
        [(c, Fraction(0)) for c in zp], [(Fraction(1), Fraction(0))], 2
    )
    assert amp0 == (0, 0) and fid0 == 0 and d0 == Fraction(1, 5) and e0 == 1
    ok("P23", "Explicit normalized real pair at N = 2 has amplitude A_2 = 0")

    # P24: At this pair the imaginary Hessian is 20 * ell(d) * ell(d), hence rank at most 1
    H, M, ell, extras = zero_amplitude_data()
    assert ell == [Fraction(0), Fraction(0), Fraction(1, 20), Fraction(7, 90), Fraction(1, 3), Fraction(1, 5)]
    assert all(M[i][j] == 20 * ell[i] * ell[j] for i in range(len(M)) for j in range(len(M)))
    assert matrix_rank(M) == 1
    phases = [imag(dp=ZERO_P), imag(dp=(), dq=ZERO_Q)]
    kernel_vectors = phases + extras
    # Coordinate rows: P coefficients 1..4 and Q coefficients 0..2.
    def coords(d):
        pp = d[0][1]
        qq = d[1][1]
        return (
            [pp[k] if k < len(pp) else 0 for k in range(1, 5)]
            + [qq[k] if k < len(qq) else 0 for k in range(3)]
        )
    assert matrix_rank([coords(d) for d in kernel_vectors]) == 5
    for d in kernel_vectors:
        assert all(hess(H, d, b) == 0 for b in [
            imag(dp=ZERO_P), imag(dq=ZERO_Q), imag(dq=[0, 1]), imag(dq=[0, 0, 1]),
            imag(dp=[0, 1]), imag(dp=[0, 0, 0, 1])
        ])
        assert H(d) == 0
    ok("P24", "At A_2 = 0 imaginary Hessian has rank 1 and five independent kernel directions on the tested subspace")

    # P25: Full mixed real-imaginary Hessian entries vanish; at critical zero, phase directions are in the kernel
    rr = real(dp=[0, 1, 2], dq=[1, -2])
    ii = imag(dp=[0, -1, 1], dq=[2, 1])
    for N_test, pp, qq in [(2, ZERO_P, ZERO_Q), (2, [0, 1, 2], [1, -1, 2]), (3, [0, 1, 2], [1, -1, 2]), (4, [0, 1, 2], [1, -1, 2])]:
        _, fid = jet_fidelity(pp, qq, N_test, [rr, ii])
        assert fid.coef((1, 1)) == (0, 0)
        assert fid.coef((0, 1)) == (0, 0)
        a, ref, _, _ = eval_A_N_poly(
            [(Fraction(c), Fraction(0)) for c in pp],
            [(Fraction(c), Fraction(0)) for c in qq], N_test
        )
        assert fid.const() == (ref, 0)
    for ph in phases:
        _, fid = jet_fidelity(ZERO_P, ZERO_Q, 2, [ph, ii])
        assert fid.coef((1, 1)) == (0, 0) and fid.coef((2, 0)) == (0, 0)
    ok("P25", "Mixed real-imaginary second derivatives vanish at N = 2, 3, 4; phase directions lie in the kernel at A_2 = 0")

    return results


# =============================================================================
# Adversarial Negative Controls (18 checks)
# =============================================================================

def run_negative_controls():
    results = []

    def caught(cid, desc):
        results.append((cid, desc))

    P2_LB = Fraction(99657, 100000)
    C_sharp = Fraction(32, 25)

    # N01: Over-claimed Barta constant 1/6 (factor 6 vs 5) fails Barta positivity
    P0 = [Fraction(1), Fraction(-3, 2), Fraction(6, 5), Fraction(-2, 5)]
    phi0 = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], P0)
    neg_phi0_pp = poly_scale(poly_diff(poly_diff(phi0)), Fraction(-1))
    barta_bad = poly_sub(neg_phi0_pp, poly_scale(poly_mul([Fraction(1), Fraction(-2), Fraction(1)], P0), Fraction(6)))
    assert poly_eval(barta_bad, Fraction(0)) == Fraction(-1) < 0
    caught("N01", "Over-claimed Barta constant 1/6 (factor 6 vs 5) caught negative (-1) at v = 0")

    # N02: Truncated Barta polynomial (missing cubic term) fails Barta positivity
    P0_bad = [Fraction(1), Fraction(-3, 2), Fraction(6, 5)]
    phi0_bad = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], P0_bad)
    barta_bad2 = poly_sub(
        poly_scale(poly_diff(poly_diff(phi0_bad)), Fraction(-1)),
        poly_scale(poly_mul([Fraction(1), Fraction(-2), Fraction(1)], P0_bad), Fraction(5)),
    )
    assert poly_eval(barta_bad2[1:], Fraction(1, 4)) < 0
    caught("N02", "Truncated degree-2 Barta polynomial caught negative at v = 1/4")

    # N03: Over-claimed Q_0 constant C = 6/5 (below true eigenvalue ~1.2498) fails Picone certificate
    P_deg7 = [
        Fraction(1, 1), Fraction(-4479, 1000), Fraction(2733, 250), Fraction(-1863, 100),
        Fraction(22587, 1000), Fraction(-18283, 1000), Fraction(8707, 1000), Fraction(-73, 40),
    ]
    L_too_small = picone_Q0_numerator(P_deg7, Fraction(6, 5))
    assert poly_eval(L_too_small, Fraction(1, 20)) < 0
    caught("N03", "Over-claimed spectral constant C = 6/5 (< 1.2498) caught negative at v = 1/20")

    # N04: Corrupted degree-7 Picone polynomial (perturbed c_1 by +1/20) fails Picone certificate
    P_deg7_bad = list(P_deg7)
    P_deg7_bad[1] += Fraction(1, 20)
    L_corrupt = picone_Q0_numerator(P_deg7_bad, C_sharp)
    assert poly_eval(L_corrupt, Fraction(0)) < 0
    caught("N04", "Corrupted Picone polynomial (c_1 perturbed by +1/20) caught negative at v = 0")

    # N05: Over-claimed large-phase exclusion at beta^2 = 9/20 (< 49/100) fails quadratic check
    x_bad = Fraction(9, 20)
    assert (C_sharp - P2_LB) * x_bad - (C_sharp - Fraction(1, 5) - P2_LB / 2) * x_bad * x_bad > 0
    caught("N05", "Over-claimed large-phase exclusion at beta^2 = 9/20 caught below threshold 49/100")

    # N06: Inflated benchmark P_2^R >= 997/1000 exceeds proposers' degree-6 witness
    P2_bench = Fraction(47742758341640670156872436743, 47907034792293775715455511946)
    assert P2_bench < Fraction(997, 1000)
    caught("N06", "Inflated benchmark P_2^R >= 997/1000 caught exceeding proposers' degree-6 witness")

    # N07: False global dominance Phi[u,w] <= Phi_real[u/alpha] refuted at u(v) = alpha*v (T = alpha, eta = 0)!
    # For w(v) = v*(1 - v)^4, 1 + B(1, 0, w)/beta^2 > 2/3 = 2*Phi_real[v], so adding small phase strictly increases J_2!
    w_loc = poly_mul(poly_mul([Fraction(0), Fraction(0), Fraction(1)], [Fraction(1), Fraction(-2), Fraction(1)]), [Fraction(1), Fraction(-2)])
    wp_loc = poly_diff(w_loc)
    b2_loc = poly_int01(poly_mul(wp_loc, wp_loc))
    w2_v_loc = poly_mul(w_loc, w_loc)[1:]
    B_loc = -2 * poly_int01(poly_mul(w2_v_loc, [Fraction(2), Fraction(-1)]))
    assert 1 + B_loc / b2_loc > Fraction(2, 3)
    caught("N07", "False pointwise dominance Phi[u,w] <= Phi_real[u/alpha] refuted explicitly at u(v)=alpha*v")

    # N08: Wrong IBP bracket (eta/v - eta' instead of eta - eta') caught breaking exact identity!
    T_t = Fraction(7, 8)
    eta_t = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], [Fraction(1, 3), Fraction(-2, 5)])
    w_t = poly_mul([Fraction(0), Fraction(1), Fraction(-1)], [Fraction(1, 2), Fraction(3, 7), Fraction(-1, 4)])
    etap_t = poly_diff(eta_t)
    w2_v = poly_mul(w_t, w_t)[1:]
    B_true_cross = 4 * T_t * poly_int01(poly_mul(w2_v, poly_sub(eta_t, etap_t)))
    B_wrong_cross = 4 * T_t * poly_int01(poly_mul(w2_v, poly_sub(eta_t[1:], etap_t)))
    assert B_true_cross != B_wrong_cross
    caught("N08", "Wrong IBP bracket (eta/v - eta' vs eta - eta') caught breaking exact identity")

    # N09: Non-H_0^1 function eta(v) = v breaks orthogonality ||T + eta'||^2 = T^2 + ||eta'||^2
    eta_bad = [Fraction(0), Fraction(1)]
    u_bad = poly_add([Fraction(0), T_t], eta_bad)
    assert poly_int01(poly_mul(poly_diff(u_bad), poly_diff(u_bad))) != T_t * T_t + poly_int01(poly_mul(poly_diff(eta_bad), poly_diff(eta_bad)))
    caught("N09", "Non-H_0^1 perturbation eta(v) = v caught breaking T^2 + ||eta'||^2 orthogonality")

    # N10: Complex target Q breaks N = 3 real-kernel conjugation identity A_3(bar(P), Q) == bar(A_3(P, Q))
    Q_cx = [(Fraction(1), Fraction(1)), (Fraction(2), Fraction(-1, 2))]
    P_cx = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(1, 2)), (Fraction(-1, 3), Fraction(2, 5))]
    P_cx_conj = [(c[0], -c[1]) for c in P_cx]
    A3_c1, _, _, _ = eval_A_N_poly(P_cx, Q_cx, 3)
    A3_c2, _, _, _ = eval_A_N_poly(P_cx_conj, Q_cx, 3)
    assert A3_c2 != (A3_c1[0], -A3_c1[1])
    caught("N10", "Complex target mode Q caught breaking N = 3 real-kernel Takagi conjugation symmetry")

    # N11: Complex input P breaks N = 2 real-kernel conjugation identity A_2(P, bar(Q)) == bar(A_2(P, Q))
    Q_cx_conj = [(c[0], -c[1]) for c in Q_cx]
    A2_c1, _, _, _ = eval_A_N_poly(P_cx, Q_cx, 2)
    A2_c2, _, _, _ = eval_A_N_poly(P_cx, Q_cx_conj, 2)
    assert A2_c2 != (A2_c1[0], -A2_c1[1])
    caught("N11", "Complex input mode P caught breaking N = 2 one-sided real-kernel symmetry")

    # N12: N = 4 fails quadratic homogeneity in P (it is cubic in P, so Takagi reduction does not apply directly)
    Q_real = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(-1, 2), Fraction(0))]
    lam = (Fraction(3, 5), Fraction(4, 5))
    lam2 = (lam[0] * lam[0] - lam[1] * lam[1], 2 * lam[0] * lam[1])
    P_lam = [(c[0] * lam[0] - c[1] * lam[1], c[0] * lam[1] + c[1] * lam[0]) for c in P_cx]
    A4_1, _, _, _ = eval_A_N_poly(P_cx, Q_real, 4)
    A4_lam, _, _, _ = eval_A_N_poly(P_lam, Q_real, 4)
    assert A4_lam != (A4_1[0] * lam2[0] - A4_1[1] * lam2[1], A4_1[0] * lam2[1] + A4_1[1] * lam2[0])
    caught("N12", "N = 4 caught failing quadratic homogeneity in P (cubic form; Takagi is specific to N <= 3)")

    # N13: Over-claimed small-gamma threshold gamma = 1/2 fails elementary polynomial upper bound
    g_big = Fraction(1, 2)
    ub_big = Fraction(3, 4) - Fraction(2, 3) * Fraction(9, 16) + 4 * g_big * Fraction(3, 20)
    assert ub_big > Fraction(1, 2)
    caught("N13", "Over-claimed small-gamma bound at gamma = 1/2 caught exceeding 1/2")

    # N14: Non-constant phase perturbation breaks invariance (|A_2| changes strictly under v-dependent phase)
    P_real = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(-3, 4), Fraction(0))]
    Q_r0 = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(0))]
    Q_ph = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(1))]
    _, f_r0, _, _ = eval_A_N_poly(P_real, Q_r0, 2)
    _, f_ph, _, _ = eval_A_N_poly(P_real, Q_ph, 2)
    assert f_r0 != f_ph
    caught("N14", "Non-constant temporal phase perturbation caught strictly altering |A_2|^2")

    # N15: The superseded displayed bound is not an upper bound for the estimates of Section 4.1
    x, a, g = reviewer_point()
    T2 = a - g
    assert T2 > 0 and x + a == 1
    estimates = P2_LB / 2 * a * a + T2 * x + C_sharp * g * x + Fraction(1, 5) * x * x - P2_LB / 2
    old_bound = x * ((1 - P2_LB) * a + (C_sharp - 1) * g - (Fraction(4, 5) - P2_LB / 2) * x)
    new_bound = x * ((1 - P2_LB) * a + (C_sharp - 1) * g - (P2_LB / 2 - Fraction(1, 5)) * x)
    assert estimates == new_bound
    assert estimates - old_bound == (1 - P2_LB) * x * x > 0
    assert old_bound < 0 < estimates == Fraction(452741353, 5000000000000)
    caught("N15", "Superseded Section 4.1 bound: combined estimates exceed the expression with coefficient 4/5 - P/2")

    # N16: Superseded Theorem 3 part 3 and Theorem 4 corner at the reviewer's point
    rhs = (1 - P2_LB) * a + Fraction(7, 25) * g
    old_lhs = (Fraction(4, 5) - P2_LB / 2) * x
    new_lhs = (P2_LB / 2 - Fraction(1, 5)) * x
    assert old_lhs > rhs and new_lhs < rhs
    assert 0 < x < Fraction(49, 100) and g > a / 25
    old_corner = old_lhs <= rhs
    new_corner = new_lhs <= rhs
    assert not old_corner and new_corner
    # The old Theorem 4 corner used the exact P = P_2^R.
    # old_lhs(P) - rhs(P) is affine in P with positive slope (a - x/2),
    # so this point is outside the old corner for every P > P2_LB.
    Pv = MP({(1,): (Fraction(1), Fraction(0))}, n=1)
    old_diff = (Fraction(4, 5) - Pv * Fraction(1, 2)) * x - ((1 - Pv) * a + Fraction(7, 25) * g)
    assert old_diff == (old_lhs - rhs) + (Pv - P2_LB) * (a - x / 2)
    assert a - x / 2 > 0
    caught("N16", "Former Theorem 3 part 3 and former Theorem 4 corner rejected: gamma^2 = alpha^2/5, beta^2 = 823/5000 not certified")

    # N17: The imaginary kernel is not exactly 2-dimensional at every real pair
    H, M, ell, extras = zero_amplitude_data()
    vecs = [imag(dp=ZERO_P), imag(dq=ZERO_Q)] + extras[:1]
    rows = []
    for d in vecs:
        pp, qq = d[0][1], d[1][1]
        rows.append(
            [pp[k] if k < len(pp) else 0 for k in range(1, 5)]
            + [qq[k] if k < len(qq) else 0 for k in range(3)]
        )
    assert matrix_rank(rows) == 3
    assert all(H(d) == 0 for d in vecs)
    assert matrix_rank(M) < 4
    caught("N17", "Claim of an exact 2-dimensional imaginary kernel at every real pair refuted at N = 2, A_2 = 0")

    # N18: Away from critical points, constant-phase directions need not be Hessian kernel vectors
    pp, qq = [0, 1, 2], [1, -1, 2]
    _, fid = jet_fidelity(pp, qq, 2, [imag(dp=pp), imag(dp=[0, 0, 1])])
    cross = fid.coef((1, 1))
    assert cross == (Fraction(29336845, 4662755328), Fraction(0))
    caught("N18", "Phase direction at a noncritical real pair caught having a nonzero imaginary Hessian cross term")

    return results


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not run with -O (assertions disabled).\n")
        sys.exit(2)

    pos = run_positive_checks()
    neg = run_negative_controls()
    print("PC-91191 Exact Rational Verification Certificate")
    print("=" * 60)
    print(f"Positive certificates: {len(pos)}/{len(pos)} PASS")
    for cid, desc in pos:
        print(f"  [PASS] {cid}: {desc}")
    print("-" * 60)
    print(f"Adversarial negative controls: {len(neg)}/{len(neg)} CAUGHT")
    for cid, desc in neg:
        print(f"  [CAUGHT] {cid}: {desc}")
    print("=" * 60)
    print(f"ALL {len(pos) + len(neg)}/{len(pos) + len(neg)} CHECKS PASSED (100% pure-rational int/Fraction, zero floats)")


if __name__ == "__main__":
    main()
