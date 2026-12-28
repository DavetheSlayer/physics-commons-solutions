#!/usr/bin/env python3
"""Exact certificate for PC-91269 (Physics Commons Issue #11396).

Uniform near-optimality of the ball for the clamped plate under tension,
dimensions n = 2 and n = 3.  Pure standard library; all arithmetic is exact
(integers and fractions.Fraction).  Run:  python3 -I -B verify_certificate.py
Exit 0 on success, 1 on a failed check, 2 when run with -O (assertions off).
"""
import sys
from fractions import Fraction as Q

if not __debug__:
    sys.stdout.write("REFUSED: run without -O (fail-closed)\n")
    sys.exit(2)

CHECKS = [0]
NEG = [0]


def check(cond, label):
    CHECKS[0] += 1
    if not cond:
        sys.stdout.write("FAIL: " + label + "\n")
        sys.exit(1)


def fact(m):
    r = 1
    for i in range(2, m + 1):
        r *= i
    return r


# ---------------------------------------------------------------------------
# Part A. Positivity of alternating-type power series on [0, Z] (exact).
#   h(z) = sum_m c_m z^m,  |c_m| <= maj_m,  and maj_{m+1} Z / maj_m <= 1/2
#   for m >= N+1 gives tail |sum_{m>N} c_m z^m| <= 2 maj_{N+1} Z^{N+1}.
# ---------------------------------------------------------------------------

def poly_lower(coeffs, lo, hi):
    s = Q(0)
    for m, c in enumerate(coeffs):
        if c > 0:
            s += c * lo ** m
        elif c < 0:
            s += c * hi ** m
    return s


def certify_positive(coef, maj, Z, N, depth=40):
    """Return True iff h > 0 on [0, Z] is certified."""
    for m in range(N + 1, N + 3):
        if maj(m + 1) * Z > maj(m) / 2:
            return False
    # every majorant used below has maj(m+1)/maj(m) nonincreasing in m (see proof.md, Lemma 2)
    tail = 2 * maj(N + 1) * Z ** (N + 1)
    cs = [coef(m) for m in range(N + 1)]
    stack = [(Q(0), Z, 0)]
    pieces = 0
    while stack:
        lo, hi, d = stack.pop()
        if poly_lower(cs, lo, hi) > tail:
            pieces += 1
            continue
        if d >= depth:
            return False
        mid = (lo + hi) / 2
        stack.append((lo, mid, d + 1))
        stack.append((mid, hi, d + 1))
    return pieces


# J0(x) = sum (-1)^m y^m/(m!)^2, y = (x/2)^2.
def j0_coef(m):
    return Q((-1) ** m, fact(m) ** 2)


def j0_maj(m):
    return Q(1, fact(m) ** 2)


# n = 2 clamped equation f(x) = J0 I1 + I0 J1 = w * sum_p e_{2p} w^{4p}, w = x/2.
def e_coef(m):
    s = Q(0)
    for i in range(m + 1):
        j = m - i
        s += Q((-1) ** i + (-1) ** j, fact(i) ** 2 * fact(j) * fact(j + 1))
    return s


def f2_coef(p):
    return e_coef(2 * p)


def f2_maj(p):
    return Q(2 * 16 ** p, fact(2 * p) ** 2)


# n = 3 clamped equation g(x) = sin x cosh x - cos x sinh x = x^3 * h(x^4)
def g_coef_direct(m):
    return Q((-1) ** m * 2 ** (2 * m + 2), fact(4 * m + 3))


def g_maj(m):
    return Q(2 ** (2 * m + 2), fact(4 * m + 3))


def sin_cosh_minus_cos_sinh_series(K):
    """Independent Cauchy-product coefficients of x^k in sin x cosh x - cos x sinh x."""
    def s(k):
        return Q((-1) ** ((k - 1) // 2), fact(k)) if k % 2 == 1 else Q(0)

    def c(k):
        return Q((-1) ** (k // 2), fact(k)) if k % 2 == 0 else Q(0)

    def sh(k):
        return Q(1, fact(k)) if k % 2 == 1 else Q(0)

    def ch(k):
        return Q(1, fact(k)) if k % 2 == 0 else Q(0)

    out = []
    for k in range(K):
        out.append(sum(s(i) * ch(k - i) - c(i) * sh(k - i) for i in range(k + 1)))
    return out


def arctan_inv_enclosure(q, terms):
    """Enclosure of arctan(1/q) by the alternating series (terms decrease)."""
    s = Q(0)
    for m in range(terms):
        s += Q((-1) ** m, (2 * m + 1) * q ** (2 * m + 1))
    nxt = Q(1, (2 * terms + 1) * q ** (2 * terms + 1))
    return s - nxt, s + nxt


def pi_enclosure():
    a_lo, a_hi = arctan_inv_enclosure(5, 12)
    b_lo, b_hi = arctan_inv_enclosure(239, 6)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


# ---------------------------------------------------------------------------
# Part B. Exact radial Gram matrices on the unit ball in R^n.
# Basis phi_i(r) = (1 - r^2)^2 r^{2i}; polynomials in r stored as lists.
# ---------------------------------------------------------------------------

def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]


def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def pder(a):
    return [i * a[i] for i in range(1, len(a))] or [Q(0)]


def peval(a, x):
    return sum(c * x ** i for i, c in enumerate(a))


def radial_laplacian(a, n):
    # phi'' + (n-1) phi'/r ; for a polynomial in r^2 the division is exact
    d1 = pder(a)
    d2 = pder(d1)
    over_r = d1[1:] if len(d1) > 1 else [Q(0)]
    check(d1[0] == 0, "phi'(0) = 0 for even polynomial")
    return padd(d2, [(n - 1) * c for c in over_r])


def rint(a, n):
    # int_0^1 a(r) r^{n-1} dr
    return sum(c / (i + n) for i, c in enumerate(a))


def basis(N):
    base = [Q(1), Q(0), Q(-2), Q(0), Q(1)]
    out = []
    for i in range(N):
        out.append([Q(0)] * (2 * i) + base)
    return out


def gram(n, N):
    B = basis(N)
    D = [pder(b) for b in B]
    L = [radial_laplacian(b, n) for b in B]
    M = [[rint(pmul(B[i], B[j]), n) for j in range(N)] for i in range(N)]
    G = [[rint(pmul(D[i], D[j]), n) for j in range(N)] for i in range(N)]
    A = [[rint(pmul(L[i], L[j]), n) for j in range(N)] for i in range(N)]
    return B, A, G, M


def qform(S, c):
    N = len(c)
    return sum(c[i] * S[i][j] * c[j] for i in range(N) for j in range(N))


def solve(Mx, b):
    N = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(Mx)]
    for k in range(N):
        p = next(i for i in range(k, N) if a[i][k] != 0)
        a[k], a[p] = a[p], a[k]
        for i in range(k + 1, N):
            f = a[i][k] / a[k][k]
            if f:
                for j in range(k, N + 1):
                    a[i][j] -= f * a[k][j]
    x = [Q(0)] * N
    for i in range(N - 1, -1, -1):
        x[i] = (a[i][N] - sum(a[i][j] * x[j] for j in range(i + 1, N))) / a[i][i]
    return x


def dyadic_round(v, bits=40):
    s = max(abs(t) for t in v)
    out = []
    for t in v:
        u = t / s * 2 ** bits
        out.append(Q(u.numerator // u.denominator, 2 ** bits))
    return out


def trial_vector(A, G, M, tau, iters=14):
    """Deterministic inverse iteration (exact solves, dyadic rounding)."""
    N = len(A)
    K = [[A[i][j] + tau * G[i][j] for j in range(N)] for i in range(N)]
    c = [Q(1)] + [Q(0)] * (N - 1)
    for _ in range(iters):
        rhs = [sum(M[i][j] * c[j] for j in range(N)) for i in range(N)]
        c = dyadic_round(solve(K, rhs))
    return c


def trial_poly(Bs, c):
    p = [Q(0)]
    for ci, b in zip(c, Bs):
        p = padd(p, [ci * t for t in b])
    return p


# ---------------------------------------------------------------------------
# Part C. Driver.
# ---------------------------------------------------------------------------

def tau_grid():
    # 0 followed by quarter-octave points 2^e * {1, 1.189, 1.414, 1.682}, up to 2^20
    out = [Q(0)]
    for k in range(-16, 81):
        e, r = divmod(k, 4)
        base = Q(2) ** e if e >= 0 else Q(1, 2 ** (-e))
        mult = [Q(1), Q(1189, 1000), Q(1414, 1000), Q(1682, 1000)][r]
        out.append(base * mult)
    return out  # last point 2^20


def ratio_certificate(n, Lam_lo, lam_lo, N, c_claim, verbose=True):
    """Certify inf_{s>0} (Lam_lo + s lam_lo)/U(s) >= c_claim with U(s) >= Gamma(B_1, s).

    Returns (ok, exact min over checked endpoints, number of intervals)."""
    Bs, A, G, M = gram(n, N)
    grid = tau_grid()
    worst = None
    count = 0
    trials = []
    for i in range(len(grid)):
        lo = grid[i]
        last = (i == len(grid) - 1)
        hi = None if last else grid[i + 1]
        tau_opt = lo if last else (hi if lo == 0 else (lo + hi) / 2)
        c = trial_vector(A, G, M, tau_opt)
        p = trial_poly(Bs, c)
        # H^2_0 membership: smooth radial polynomial with u(1) = u'(1) = 0
        check(peval(p, Q(1)) == 0 and peval(pder(p), Q(1)) == 0, "trial clamped at r=1")
        mm = qform(M, c)
        check(mm > 0, "trial nonzero")
        Ak = qform(A, c) / mm
        Bk = qform(G, c) / mm
        # Rayleigh-Ritz consistency with certified lower bounds
        check(Ak > Lam_lo, "trial bending quotient exceeds certified Lambda lower bound")
        check(Bk > lam_lo, "trial gradient quotient exceeds certified lambda lower bound")
        # independent recomputation of the quotients from the polynomial itself
        lap = radial_laplacian(p, n)
        check(rint(pmul(lap, lap), n) / rint(pmul(p, p), n) == Ak, "A_k recomputed")
        dp = pder(p)
        check(rint(pmul(dp, dp), n) / rint(pmul(p, p), n) == Bk, "B_k recomputed")
        ends = [lo] if last else [lo, hi]
        for s in ends:
            r = (Lam_lo + s * lam_lo) / (Ak + s * Bk)
            check(r >= c_claim, "ratio at tau=%s" % s)
            if worst is None or r < worst[0]:
                worst = (r, s)
        if last:
            r_inf = lam_lo / Bk
            check(r_inf >= c_claim, "ratio limit tau -> infinity")
            if r_inf < worst[0]:
                worst = (r_inf, "inf")
        trials.append((lo, hi, Ak, Bk))
        count += 1
    return worst, count, trials


def dec(x, digits=6):
    # exact truncated decimal string of a nonnegative rational
    sgn = "-" if x < 0 else ""
    x = abs(x)
    ip = x.numerator // x.denominator
    fr = x - ip
    s = str(ip) + "."
    for _ in range(digits):
        fr *= 10
        d = fr.numerator // fr.denominator
        s += str(d)
        fr -= d
    return sgn + s


def main():
    out = sys.stdout.write
    out("PC-91269 exact certificate (clamped plate under tension, n = 2, 3)\n")
    out("=" * 66 + "\n")

    # ---- C1: pi enclosure (Machin) ----
    pl, ph = pi_enclosure()
    PI_LO = Q(314159, 100000)
    check(pl > PI_LO, "pi > 3.14159")
    check(ph < Q(314160, 100000), "pi < 3.14160")
    out("[C1] Machin enclosure: 3.14159 < pi < 3.14160  OK\n")

    # ---- C2: j_{0,1} > 2.404 ----
    A2 = Q(2404, 1000)
    Y = (A2 / 2) ** 2
    pcs = certify_positive(j0_coef, j0_maj, Y, 12)
    check(bool(pcs), "J0 > 0 on [0, 2.404]")
    out("[C2] J0 > 0 on [0, 2.404]  (pieces=%d)  => j01 > 2.404, lambda(B1,n=2) > %s  OK\n" % (pcs, dec(A2 ** 2)))

    # ---- C3: n=2 clamped root k_0 > 3.196 ----
    # structure checks of the product series
    for m in range(1, 16, 2):
        check(e_coef(m) == 0, "odd coefficients of J0I1+I0J1 vanish")
    for p in range(0, 12):
        cp = f2_coef(p)
        check(cp != 0 and (cp > 0) == (p % 2 == 0), "alternating sign of e_{2p}")
        check(abs(cp) <= f2_maj(p), "majorant |e_{2p}| <= 2*16^p/((2p)!)^2")
    K2 = Q(3196, 1000)
    Z2 = (K2 / 2) ** 4
    pcs = certify_positive(f2_coef, f2_maj, Z2, 14)
    check(bool(pcs), "J0I1+I0J1 > 0 on (0, 3.196]")
    LAM2 = K2 ** 4
    out("[C3] J0 I1 + I0 J1 > 0 on (0, 3.196]  (pieces=%d)  => Lambda(B1,n=2) > %s  OK\n" % (pcs, dec(LAM2)))

    # ---- C4: n=3 clamped root k_{1/2} > 3.926 ----
    ser = sin_cosh_minus_cos_sinh_series(64)
    for k in range(64):
        if k % 4 == 3:
            check(ser[k] == g_coef_direct((k - 3) // 4), "closed form coefficient x^%d" % k)
        else:
            check(ser[k] == 0, "vanishing coefficient x^%d" % k)
    K3 = Q(3926, 1000)
    Z3 = K3 ** 4
    pcs = certify_positive(g_coef_direct, g_maj, Z3, 14)
    check(bool(pcs), "sin cosh - cos sinh > 0 on (0, 3.926]")
    LAM3 = K3 ** 4
    lam3 = PI_LO ** 2
    out("[C4] sin x cosh x - cos x sinh x > 0 on (0, 3.926]  (pieces=%d)  => Lambda(B1,n=3) > %s  OK\n" % (pcs, dec(LAM3)))
    out("     lambda(B1,n=3) = pi^2 > %s\n" % dec(lam3))

    # ---- C5/C6: uniform ratio certificates ----
    results = {}
    for (n, Lam_lo, lam_lo, c_claim, N) in [(2, LAM2, A2 ** 2, Q(9, 10), 8), (3, LAM3, lam3, Q(91, 100), 8)]:
        worst, count, trials = ratio_certificate(n, Lam_lo, lam_lo, N, c_claim)
        results[n] = (worst, count, trials)
        out("[C%d] n=%d: %d trial pieces (%d intervals covering [0, 2^20] plus [2^20, inf)); basis size %d\n" % (3 + n, n, count, count - 1, N))
        out("     tau=0 trial: A=%s  B=%s ; tau=inf trial B=%s\n" % (dec(trials[0][2]), dec(trials[0][3]), dec(trials[-1][3])))
        out("     certified inf ratio >= %s (attained at tau=%s)  >= claimed c_%d = %s  OK\n" % (
            dec(worst[0]), worst[1] if worst[1] == "inf" else dec(Q(worst[1]), 4), n, c_claim))

    # ---- C7/C8: large-tension shape criterion thresholds q_n(s0) ----
    LAMS = {2: (LAM2, A2 ** 2), 3: (LAM3, lam3)}
    QT = {}
    for n in (2, 3):
        Lam_lo, lam_lo = LAMS[n]
        trials = results[n][2]
        out("[C%d] n=%d threshold q_n(s0): lambda(Omega) R^2 >= q_n(s0) implies Gamma(Omega,tau) >= Gamma(B_R,tau) for tau R^2 >= s0\n" % (5 + n, n))
        for e in (0, 4, 8, 12, 16, 20):
            s0 = Q(2) ** e
            qv = None
            for (lo, hi, Ak, Bk) in trials:
                if hi is not None and hi <= s0:
                    continue
                start = lo if lo >= s0 else s0
                check(Ak > Lam_lo and start > 0, "monotone decreasing B_k + (A_k - Lam)/s")
                val = Bk + (Ak - Lam_lo) / start
                if qv is None or val > qv:
                    qv = val
            QT[(n, e)] = qv
            check(qv > lam_lo, "threshold above lambda(B) as it must be")
            out("     s0 = 2^%-2d : q = %s   (q/lambda_lo = %s)\n" % (e, dec(qv), dec(qv / lam_lo, 5)))

    # ---- Negative controls (each must be REJECTED) ----
    out("Adversarial negative controls (each must be rejected):\n")

    def neg(label, rejected):
        NEG[0] += 1
        check(rejected, "negative control accepted: " + label)
        out("  [N%d] %s : rejected  OK\n" % (NEG[0], label))

    neg("j01 > 2.405 (false: j01 = 2.40482...)", not certify_positive(j0_coef, j0_maj, (Q(2405, 1000) / 2) ** 2, 12))
    neg("n=2 clamped root > 3.197 (false: k = 3.19622...)", not certify_positive(f2_coef, f2_maj, (Q(3197, 1000) / 2) ** 4, 14))
    neg("n=3 clamped root > 3.927 (false: k = 3.92660...)", not certify_positive(g_coef_direct, g_maj, Q(3927, 1000) ** 4, 14))
    neg("pi > 3.14160", not (pl > Q(314160, 100000)))
    bad = [Q(-1), Q(0), Q(1)]  # u = r^2 - 1 : u(1)=0 but u'(1)=2
    neg("unclamped trial u = r^2 - 1 fails H^2_0 boundary test", not (peval(bad, Q(1)) == 0 and peval(pder(bad), Q(1)) == 0))
    # claimed constants above the trial-ceiling: any valid certificate must fail
    w2 = results[2][0][0]
    w3 = results[3][0][0]
    neg("n=2 claim c = 902/1000 exceeds certified min", not (w2 >= Q(902, 1000)))
    neg("n=3 claim c = 916/1000 exceeds certified min", not (w3 >= Q(916, 1000)))
    # tampered Gram entry is caught by independent recomputation
    Bs, A, G, M = gram(2, 4)
    c = trial_vector(A, G, M, Q(0))
    A[0][0] += Q(1, 1000)
    p = trial_poly(Bs, c)
    lap = radial_laplacian(p, 2)
    neg("n=2 criterion with lambda(Omega)R^2 = lambda_lo(B) at s0=2^20", not (A2 ** 2 >= QT[(2, 20)]))
    neg("n=3 criterion with lambda(Omega)R^2 = pi_lo^2 at s0=2^20", not (lam3 >= QT[(3, 20)]))
    neg("tampered Gram matrix entry detected", qform(A, c) / qform(M, c) != rint(pmul(lap, lap), 2) / rint(pmul(p, p), 2))

    out("-" * 66 + "\n")
    out("TOTAL exact checks: %d (including %d adversarial negative controls)\n" % (CHECKS[0], NEG[0]))
    out("ALL CHECKS PASSED\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
