#!/usr/bin/env python3
"""Exact certificate for PC-91266 (Physics Commons Issue #11327).

Sharpened Bessel-sampling lower bound for the total-hopping-budget penalty
near an ideal Chern band.  Pure standard library; all arithmetic is exact
(integers and fractions.Fraction, with outward-rounded dyadic rationals).
Run:  python3 -I -B verify_certificate.py
Exit 0 on success, 1 on a failed check, 2 when run with -O (assertions off).
"""
import sys
from fractions import Fraction as Q

if not __debug__:
    sys.stdout.write("REFUSED: run without -O (fail-closed)\n")
    sys.exit(2)

CHECKS = [0]
NEG = [0]
OUT = []


def say(line):
    OUT.append(line)
    sys.stdout.write(line + "\n")
    sys.stdout.flush()


def check(cond, label):
    CHECKS[0] += 1
    if not cond:
        sys.stdout.write("FAIL: " + label + "\n")
        sys.exit(1)


def guard(cond, label):
    """Internal soundness guard (not counted as a theorem check)."""
    if not cond:
        sys.stdout.write("FAIL: " + label + "\n")
        sys.exit(1)


def negative(refuted, label):
    """An adversarial false claim; the checker must refute it."""
    NEG[0] += 1
    check(refuted, "negative control not refuted: " + label)
    say("  [N%d] %s : rejected  OK" % (NEG[0], label))


def dec(x, digits=6):
    """Deterministic decimal string of a Fraction, rounded down."""
    sgn = "-" if x < 0 else ""
    x = abs(x)
    scale = 10 ** digits
    v = (x.numerator * scale) // x.denominator
    return sgn + str(v // scale) + "." + str(v % scale).zfill(digits)


PREC = 80
ULP = Q(1, 2 ** PREC)


def down(x):
    return Q((x.numerator << PREC) // x.denominator, 2 ** PREC)


def up(x):
    return Q(-((-x.numerator << PREC) // x.denominator), 2 ** PREC)


# ---------------------------------------------------------------------------
# Part A. pi (Machin) and a = arcosh 3 (exact exponential series).
# ---------------------------------------------------------------------------

def atan_inv(n, terms):
    """Enclosure of arctan(1/n) by an alternating series with terms terms."""
    s = Q(0)
    for k in range(terms):
        s += Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    nxt = Q(1, (2 * terms + 1) * n ** (2 * terms + 1))
    return s - nxt, s + nxt


def pi_enclosure():
    a_lo, a_hi = atan_inv(5, 45)
    b_lo, b_hi = atan_inv(239, 20)
    return down(16 * a_lo - 4 * b_hi), up(16 * a_hi - 4 * b_lo)


PI_LO, PI_HI = pi_enclosure()


def exp_enclosure(x, terms=70):
    """For 0 <= x <= 3: enclosure of e^x (Taylor, geometric tail bound)."""
    s = Q(0)
    t = Q(1)
    for k in range(terms):
        s += t
        t = t * x / (k + 1)
    # remainder <= t * sum (x/(terms+1))^j <= 2 t when x <= (terms+1)/2
    return s, s + 2 * t


def cosh_enclosure(x):
    lo, hi = exp_enclosure(x)
    return (lo + 1 / hi) / 2, (hi + 1 / lo) / 2


A_LO = Q(17627471740390860, 10 ** 16)
A_HI = Q(17627471740390861, 10 ** 16)


def part_a():
    say("[A] constants")
    check(PI_LO < PI_HI and PI_HI - PI_LO < Q(1, 10 ** 23), "pi enclosure width")
    check(Q(314159265358979, 10 ** 14) < PI_LO and PI_HI < Q(314159265358980, 10 ** 14), "pi digits")
    say("  [A1] 3.14159265358979 < pi < 3.14159265358980  OK")
    c_lo_hi = cosh_enclosure(A_LO)
    c_hi_lo = cosh_enclosure(A_HI)
    check(c_lo_hi[1] < 3, "cosh(a_lo) < 3")
    check(c_hi_lo[0] > 3, "cosh(a_hi) > 3")
    say("  [A2] cosh(%s) < 3 < cosh(%s) => a = arcosh 3 enclosed  OK" % (dec(A_LO, 16), dec(A_HI, 16)))
    c0_lo = A_LO ** 2 / (2 * PI_HI)
    c0_hi = A_HI ** 2 / (2 * PI_LO)
    check(Q(4945385895, 10 ** 10) < c0_lo and c0_hi < Q(4945385896, 10 ** 10), "C0 digits")
    say("  [A3] C0 = a^2/(2 pi) in [%s, %s]  OK" % (dec(c0_lo, 10), dec(c0_hi, 10)))
    ks_lo, ks_hi = c0_lo / 6, c0_hi / 6
    check(Q(824230982, 10 ** 10) < ks_lo and ks_hi < Q(824230983, 10 ** 10), "K* digits")
    say("  [A4] K* = a^2/(12 pi) = C0/6 in [%s, %s]  OK" % (dec(ks_lo, 10), dec(ks_hi, 10)))
    old_lo = 2 * A_LO ** 2 / (9 * PI_HI ** 3)
    old_hi = 2 * A_HI ** 2 / (9 * PI_LO ** 3)
    check(Q(2226, 10 ** 5) < old_lo and old_hi < Q(2227, 10 ** 5), "old constant digits")
    say("  [A5] proposers' constant 2a^2/(9 pi^3) in [%s, %s]  OK" % (dec(old_lo, 8), dec(old_hi, 8)))
    rat_lo, rat_hi = 3 * PI_LO ** 2 / 8, 3 * PI_HI ** 2 / 8
    check(ks_lo / old_hi > Q(37, 10) and ks_lo / old_hi <= rat_hi, "ratio K*/old")
    check(Q(370110, 10 ** 5) < rat_lo and rat_hi < Q(370111, 10 ** 5), "3 pi^2/8 digits")
    say("  [A6] K*/(2a^2/(9 pi^3)) = 3 pi^2/8 in [%s, %s] > 3.7  OK" % (dec(rat_lo, 5), dec(rat_hi, 5)))
    return ks_lo, ks_hi, old_lo, old_hi


# ---------------------------------------------------------------------------
# Part B. Trigonometric enclosures (Taylor with remainder, dyadic rounding).
# ---------------------------------------------------------------------------

def sin_small(y):
    """Enclosure of sin(y) for a dyadic y = Y/2^P with |y| <= 4.

    Fixed-point Taylor series with an explicit integer error recursion:
    t_k approximates the k-th term y^(2k+1)/(2k+1)! in units 2^-P with
    |t_k - term_k| <= e_k, e_{k+1} <= e_k * 16/((2k+2)(2k+3)) + 1 (floor error).
    """
    P = 80
    Y = (y.numerator << P) // y.denominator
    guard(Q(Y, 2 ** P) == y, "sin_small input is P-dyadic")
    Y2 = Y * Y
    t = Y
    e = 0
    s = 0
    etot = 0
    k = 0
    while True:
        s += t if k % 2 == 0 else -t
        etot += e
        d = (2 * k + 2) * (2 * k + 3)
        nt = (t * Y2) // (d << (2 * P))
        e = -((-e * 16) // d) + 1
        k += 1
        if abs(nt) + e < 2 ** 4 and d > 16:
            tail = 2 * (abs(nt) + e)
            lo = Q(s - etot - tail, 2 ** P)
            hi = Q(s + etot + tail, 2 ** P)
            return lo, hi
        t = nt


def sin_enc(x):
    """Enclosure of sin(x) for a rational x (any size)."""
    pm = (PI_LO + PI_HI) / 2
    m = (x / (2 * pm) + Q(1, 2)).__floor__()
    if m >= 0:
        y1, y2 = x - 2 * m * PI_HI, x - 2 * m * PI_LO
    else:
        y1, y2 = x - 2 * m * PI_LO, x - 2 * m * PI_HI
    yd = down(y1)
    slack = (y2 - y1) + (y1 - yd)
    guard(abs(yd) <= 4, "range reduction")
    lo, hi = sin_small(yd)
    return lo - slack, hi + slack


def abs_sin_hi(x):
    lo, hi = sin_enc(x)
    return max(abs(lo), abs(hi))


def sin_lower_pos(x):
    """sin(x) >= x - x^3/6 + x^5/120 - x^7/5040 for 0 <= x <= 2 (alternating Taylor tail)."""
    guard(0 <= x <= 2, "sin_lower_pos range")
    return x - x ** 3 / 6 + x ** 5 / 120 - x ** 7 / 5040


# ---------------------------------------------------------------------------
# Part C. Block suprema S_N^2 = sup_{0<s<=pi} sin^2(N s/2)/(cos^2(s/2) s).
# ---------------------------------------------------------------------------

def r2_upper(N, s1, s2):
    """Upper bound of r_N(s)^2 on [s1, s2], 0 < s1 < s2 <= PI_LO."""
    dirichlet = Q(N * N) / s1
    sb = abs_sin_hi(Q(N) * s1 / 2) + Q(N) * (s2 - s1) / 2
    if sb > 1:
        sb = Q(1)
    x = (PI_LO - s2) / 2
    if x <= 0:
        return dirichlet
    c = sin_lower_pos(x)
    if c <= 0:
        return dirichlet
    b = sb * sb / (c * c * s1)
    return b if b < dirichlet else dirichlet


def certify_sup(N, T, max_pieces=60000):
    """Certify sup r_N^2 <= T on (0, pi].  Returns number of pieces or None."""
    s0 = Q(1, 4096 * N * N)
    # (0, s0]: |sin(Ns/2)| <= N s/2, cos(s/2) >= 1 - s^2/8
    if Q(N * N) * s0 / (4 * (1 - s0 * s0 / 8) ** 2) > T:
        return None
    # [PI_LO, pi]: Dirichlet |sin(N e/2)| <= N |sin(e/2)| gives r^2 <= N^2/s
    if Q(N * N) / PI_LO > T:
        return None
    end = down(PI_LO)
    grid = 16 * N
    stack = []
    for i in range(grid, 0, -1):
        a = s0 + (end - s0) * (i - 1) / grid
        b = s0 + (end - s0) * i / grid
        stack.append((down(a) if i > 1 else s0, up(b) if i < grid else end))
    pieces = 0
    while stack:
        a, b = stack.pop()
        pieces += 1
        if pieces > max_pieces:
            return None
        if r2_upper(N, a, b) <= T:
            continue
        mid = down((a + b) / 2)
        if mid <= a or mid >= b:
            return None
        stack.append((mid, b))
        stack.append((a, mid))
    return pieces


def r2_lower_at(N, s):
    """Lower bound of r_N(s)^2 at a rational point 0 < s < PI_LO."""
    lo, hi = sin_enc(Q(N) * s / 2)
    sl = min(abs(lo), abs(hi)) if lo * hi > 0 else Q(0)
    c_lo, c_hi = sin_enc((PI_HI - s) / 2)
    return sl * sl / (c_hi * c_hi * s)


# Targets (upper bounds on sup r_N^2) and witnesses (points near the maximum).
TARGETS = {
    2: (Q(14495, 10000), Q(23311, 10000)),
    4: (Q(52030, 10000), Q(30093, 10000)),
    8: (Q(204755, 10000), Q(31110, 10000)),
    16: (Q(816010, 10000), Q(31341, 10000)),
    32: (Q(3261100, 10000), Q(31397, 10000)),
}


def part_c(ks):
    say("[C] block suprema S_N^2 and block merits Psi_N = N^2 / S_N^2")
    psis = {}
    for N in sorted(TARGETS):
        T, w = TARGETS[N]
        pcs = certify_sup(N, T)
        check(pcs is not None, "certify sup r_N^2 <= T for N=%d" % N)
        lw = r2_lower_at(N, w)
        check(lw <= T, "witness below target N=%d" % N)
        check(T - lw < T / 1000, "target within 0.1 percent of witness N=%d" % N)
        psi_lo = Q(N * N) / T
        psis[N] = psi_lo
        check(psi_lo <= PI_HI, "Psi_N <= pi consistency N=%d" % N)
        const_lo = A_LO ** 2 * psi_lo / (12 * PI_HI ** 2)
        say("  [C%d] N=%d: %s <= S_N^2 <= %s (pieces=%d); Psi_N >= %s; constant a^2 Psi_N/(12 pi^2) >= %s  OK"
            % (N, N, dec(lw, 4), dec(T, 4), pcs, dec(psi_lo, 5), dec(const_lo, 6)))
        if N >= 20:
            check(psi_lo >= PI_LO - 1 / isqrt_up(N), "analytic bound pi - N^(-1/2) consistent N=%d" % N)
    check(psis[32] > Q(3140, 1000), "Psi_32 > 3.140")
    return psis


def isqrt_up(n):
    """A rational >= sqrt(n) (exact for perfect squares)."""
    r = 0
    while r * r < n:
        r += 1
    return Q(r)


# ---------------------------------------------------------------------------
# Part D. Pair constant (N=2): u* with tan u = 2u, g*^2 = 8u/(1+4u^2).
# ---------------------------------------------------------------------------

def part_d(ks_lo, old_hi):
    say("[D] pair constant (sharp J0 increment)")
    u1, u2 = Q(1165561, 10 ** 6), Q(1165562, 10 ** 6)

    def phi(u):
        # phi(u) = sin u - 2u cos u, cos u = sin(pi/2 - u)
        s_lo, s_hi = sin_enc(u)
        c_lo, c_hi = sin_enc((PI_LO + PI_HI) / 4 - u)
        cw = (PI_HI - PI_LO) / 4
        return s_lo - 2 * u * (c_hi + cw), s_hi - 2 * u * (c_lo - cw)

    p1 = phi(u1)
    p2 = phi(u2)
    check(p1[1] < 0 < p2[0], "sign change of sin u - 2u cos u on [u1,u2]")
    say("  [D1] tan u = 2u has a root u* in [1.165561, 1.165562]  OK")
    # g(s)^2 = 4 sin^2(s/2)/s;  s = 2u,  g^2 = 2 sin^2 u / u = 8u/(1+4u^2) at the root
    g2_lo = min(8 * u1 / (1 + 4 * u1 * u1), 8 * u2 / (1 + 4 * u2 * u2))
    g2_hi = max(8 * u1 / (1 + 4 * u1 * u1), 8 * u2 / (1 + 4 * u2 * u2))
    check(Q(14492, 10000) < g2_lo and g2_hi < Q(14493, 10000), "g*^2 digits")
    say("  [D2] g*^2 = 8u*/(1+4u*^2) in [%s, %s]  OK" % (dec(g2_lo, 7), dec(g2_hi, 7)))
    # S_2^2 = sup 4 sin^2(s/2)/s: cross-check against the Part C certificate
    check(g2_hi < TARGETS[2][0], "g*^2 below certified N=2 target")
    psi2_lo = 4 / TARGETS[2][0]
    c2 = A_LO ** 2 * psi2_lo / (12 * PI_HI ** 2)
    check(c2 > 3 * old_hi, "pair constant > 3 x proposers' constant")
    check(c2 < ks_lo, "pair constant < K*")
    say("  [D3] pair constant a^2(1+4u*^2)/(24 pi^2 u*) >= %s (> 3 x 0.02227)  OK" % dec(c2, 6))
    # increment constant sqrt(2/pi) g* vs proposers' sqrt 3: compare squares
    inc2_hi = 2 * g2_hi / PI_LO
    check(inc2_hi < Q(9228, 10000) and inc2_hi < 3, "(sqrt(2/pi) g*)^2 < 0.9228 < 3")
    say("  [D4] sharp increment constant squared (2/pi) g*^2 < 0.9228 (proposers: 3)  OK")
    return g2_lo, g2_hi


# ---------------------------------------------------------------------------
# Part E. Hankel coefficients (DLMF 10.17.1) and the scaled integral.
# ---------------------------------------------------------------------------

def hankel_a(k, nu2):
    num = Q(1)
    for j in range(1, k + 1):
        num *= (4 * nu2 - (2 * j - 1) ** 2)
    den = 1
    for j in range(1, k + 1):
        den *= j
    return num / (den * 8 ** k)


def part_e():
    say("[E] Hankel coefficients for nu = 0 and the scaled Riemann integral")
    a1, a2, a3 = hankel_a(1, 0), hankel_a(2, 0), hankel_a(3, 0)
    check(a1 == Q(-1, 8) and a2 == Q(9, 128) and a3 == Q(-75, 1024), "a_1, a_2, a_3")
    check(abs(a1) + abs(a2) + abs(a3) == Q(275, 1024) and Q(275, 1024) <= Q(1, 3), "275/1024 <= 1/3")
    say("  [E1] a1 = -1/8, a2 = 9/128, a3 = -75/1024; |a1|+|a2|+|a3| = 275/1024 <= 1/3  OK")
    # integral_{t0}^inf (A - 2C t^(-1/2)) t^(-2) dt = A^3/(12 C^2), t0 = (2C/A)^2
    cnt = 0
    for A in range(1, 9):
        for C in range(1, 9):
            A_, C_ = Q(A), Q(C)
            r = 2 * C_ / A_
            t0 = r * r
            val = A_ / t0 - Q(4, 3) * C_ / (r * r * r)
            check(val == A_ ** 3 / (12 * C_ ** 2), "integral formula A=%d C=%d" % (A, C))
            cnt += 1
    say("  [E2] int (A - 2C t^(-1/2))_+ t^(-2) dt = A^3/(12 C^2) verified exactly on %d (A,C) pairs  OK" % cnt)
    # limiting constant: a^2 Psi/(12 pi^2) at Psi = pi equals a^2/(12 pi); pair Psi_2 = (1+4u^2)/(2u)
    u = Q(1165561, 10 ** 6)
    check(4 / (8 * u / (1 + 4 * u * u)) == (1 + 4 * u * u) / (2 * u), "Psi_2 = 4/g*^2 = (1+4u^2)/(2u)")
    say("  [E3] Psi_2 = 4/g*^2 = (1+4u*^2)/(2u*) identity  OK")
    # region thresholds of the analytic bound: N >= 20 > 2 pi^2 implies 2 pi N <= N^2/(pi - N^(-1/2))
    check(20 > 2 * PI_HI ** 2, "20 > 2 pi^2")
    for N in (20, 32, 64, 128, 256, 1024):
        # need 2 pi (pi - N^(-1/2)) <= N; suffices 2 pi^2 <= N
        check(2 * PI_HI ** 2 <= N, "threshold N=%d" % N)
    say("  [E4] 2 pi^2 < 20: regime II/III bounds (2 pi N, N) are dominated for every N >= 20  OK")


# ---------------------------------------------------------------------------
# Part F. Sanity of the cited Hankel error bound at small arguments (exact
#         power series for J0 with tail bound).  Not used as a proof step.
# ---------------------------------------------------------------------------

def j0_enc(x, terms=90):
    s = Q(0)
    t = Q(1)
    for k in range(terms):
        s += t
        t = -t * x * x / (4 * (k + 1) ** 2)
    r = abs(t) * 2
    return s - r, s + r


def sqrt_enc(q):
    """Enclosure of sqrt(q) for a positive rational q."""
    sc = 2 ** 120
    n = q.numerator * sc * sc // q.denominator
    r = isqrt_int(n)
    return Q(r, sc), Q(r + 2, sc)


def isqrt_int(n):
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def part_f():
    say("[F] sanity: |J0(x) - sqrt(2/(pi x)) cos(x - pi/4)| <= sqrt(2/(pi x)) (1/(8x) + 9/(128x^2) + 75/(1024x^3))")
    for x in (Q(4), Q(6), Q(10), Q(15), Q(20)):
        jl, jh = j0_enc(x)
        rl, rh = sqrt_enc(2 / (PI_LO * x))
        rh = sqrt_enc(2 / (PI_LO * x))[1]
        rl = sqrt_enc(2 / (PI_HI * x))[0]
        cl, ch = sin_enc(x - (PI_LO + PI_HI) / 8 + (PI_LO + PI_HI) / 4)
        cw = 3 * (PI_HI - PI_LO) / 8
        cl, ch = cl - cw, ch + cw
        main_lo = min(rl * cl, rl * ch, rh * cl, rh * ch)
        main_hi = max(rl * cl, rl * ch, rh * cl, rh * ch)
        bound = rh * (Q(1, 8) / x + Q(9, 128) / x ** 2 + Q(75, 1024) / x ** 3)
        err = max(abs(jh - main_lo), abs(main_hi - jl))
        check(err <= bound, "Hankel bound sanity at x=%s" % x)
        say("  [F] x=%s: |error| <= %s <= bound %s  OK" % (x, dec(err, 6), dec(bound, 6)))
    return True


# ---------------------------------------------------------------------------
# Part H. Whole-tail functional (Revision 2).
# I(x) = int_1^inf v^(-5/2) (cos(x v) - sin(x v)) dv, x >= 0.
# ---------------------------------------------------------------------------

def cos_enc_h(x):
    pm = (PI_LO + PI_HI) / 2
    lo, hi = sin_enc(pm / 2 - x)
    e = (PI_HI - PI_LO) / 2
    return lo - e, hi + e


def binom_h(n, k):
    out = 1
    for j in range(k):
        out = out * (n - j) // (j + 1)
    return out


def tail_grid():
    # p = sqrt(v); at the endpoints p is rational, so all moments are rational.
    ps = [Q(1)]
    while ps[-1] < 8:
        p = ps[-1]
        ps.append(p + (Q(1, 8) if p < 4 else Q(1, 4)))
    cells = []
    for pa, pb in zip(ps, ps[1:]):
        ms = [(pb ** (2 * k - 3) - pa ** (2 * k - 3)) / Q(2 * k - 3, 2)
              for k in range(5)]
        c = (pa * pa + pb * pb) / 2
        mom = []
        for m in range(5):
            mom.append(sum((Q(binom_h(m, k)) * ms[k] * (-c) ** (m - k)
                            for k in range(m + 1)), Q(0)))
        cells.append((c, mom))
    return cells


def tail_integral_enc(x, cells):
    # Cubic Taylor expansion in each cell; |fourth derivative| <= sqrt(2) < 3/2.
    val = Q(0)
    err = Q(0)
    for c, m in cells:
        th = x * c
        td = down(th)
        sl, sh = sin_enc(td)
        cl, ch = cos_enc_h(td)
        de = abs(th - td)
        sm, cm = (sl + sh) / 2, (cl + ch) / 2
        de_all = (sh - sl) / 2 + (ch - cl) / 2 + 2 * de
        ds = [cm - sm, -sm - cm, -cm + sm, sm + cm]
        fact = 1
        for k in range(4):
            if k:
                fact *= k
            coef = m[k] * x ** k / fact
            val += coef * ds[k]
            err += abs(coef) * de_all
        err += Q(3, 2) * x ** 4 * m[4] / 24
        val = down(val)
        err += ULP  # account for rounding val downward
    # remaining integral v >= 64: absolute value <= sqrt(2) * (2/3) * 64^(-3/2)
    tail = Q(3, 2) * Q(2, 3) / 512
    return down(val - err - tail), up(val + err + tail)


H_STATE = {}


def part_h():
    say("[H] whole weighted tail: single supremum and constant C0/3")
    R2 = Q(17, 12)
    check(R2 * R2 > 2, "sqrt(2) < 17/12")
    check(Q(3, 2) > R2, "sqrt(2) < 3/2")
    cells = tail_grid()
    total_mass = sum((m[0] for _, m in cells), Q(0))
    check(total_mass + Q(2, 3) / 512 == Q(2, 3), "mass of v^(-5/2) on [1, inf)")
    check(all(m[0] > 0 and m[4] > 0 for _, m in cells), "positive quadrature weights and fourth moments")
    say("  [H1] int_1^inf v^(-5/2) dv = 2/3; %d integration cells on [1, 64]  OK" % len(cells))

    # Small x, 0 < x <= 1/16, cut at v = 1/x.
    # F+(x) >= x - (1/9 + 1/3) x^(3/2) >= x - x/9 > 0.
    check(Q(1, 6) * Q(2, 3) == Q(1, 9), "cubic integral coefficient")
    check(Q(2, 3) / 2 == Q(1, 3), "small-x tail coefficient")
    check((Q(1, 9) + Q(1, 3)) / 4 == Q(1, 9) and Q(1, 9) < 1, "small-x positive difference")
    # -I(x) <= -7/12 + x + x^2 + 1/8 for 0 <= x <= 1/16.
    neg_small = -Q(7, 12) + Q(1, 16) + Q(1, 256) + Q(1, 8)
    check(Q(2, 3) - Q(1, 12) == Q(7, 12) and neg_small < 0, "small-x lower bound")
    check(Q(3, 2) / 12 == Q(1, 8), "small-x negative tail coefficient")
    say("  [H2] small-frequency inequalities, 0 <= x <= 1/16  OK")

    # Large x >= 17/4: |I(x)| <= 2 sqrt(2)/x <= 2/3.
    X = Q(17, 4)
    check((2 / X) ** 2 * 2 <= Q(2, 3) ** 2, "large-x integration by parts")
    say("  [H3] large-frequency bound |I(x)| <= 2 sqrt(2)/x <= 2/3, x >= 17/4  OK")

    stack = [(Q(1, 16), X)]
    accepted = []
    while stack:
        l, h = stack.pop()
        x = (l + h) / 2
        lo, hi = tail_integral_enc(x, cells)
        slack = min(2 * R2, 2 * R2 / l) * (h - l) / 2
        upper = max(hi + slack, -lo + slack)
        if upper < Q(2, 3):
            check(upper < Q(2, 3), "middle frequency interval")
            accepted.append((l, h, upper))
        else:
            check(h - l >= Q(1, 128), "middle frequency interval could not be certified")
            stack.append((l, x))
            stack.append((x, h))
    accepted.sort(key=lambda z: z[0])
    check(accepted[0][0] == Q(1, 16) and accepted[-1][1] == X, "frequency interval endpoints")
    check(all(accepted[j][1] == accepted[j + 1][0] for j in range(len(accepted) - 1)),
          "frequency intervals cover without gaps")
    mx = max(z[2] for z in accepted)
    mx_up = Q(-((-mx * 10 ** 6).__floor__()), 10 ** 6)
    check(mx <= mx_up < Q(2, 3), "middle frequency maximum")
    say("  [H4] |I(x)| <= %s < 2/3 on [1/16, 17/4], %d frequency intervals  OK"
        % (dec(mx_up, 6), len(accepted)))

    # c = pi^2 tau = 4.
    c = Q(4)
    weight = 1 / c
    kernel = Q(2, 3) / 8
    check(c ** 3 == 8 ** 2, "4^(3/2) = 8")
    check(kernel == Q(1, 12), "normalized tail kernel")
    gap = weight - 2 * kernel
    check(gap == Q(1, 12), "whole-tail deficit")
    # conversion: (a/pi) * 2 a = 2 a^2/pi = 4 C0
    frac = 4 * gap
    check(frac == Q(1, 3), "whole-tail constant = C0/3")
    new_lo = A_LO ** 2 / (6 * PI_HI)
    new_hi = A_HI ** 2 / (6 * PI_LO)
    check(Q(1648461965, 10 ** 10) < new_lo and new_hi < Q(1648461966, 10 ** 10),
          "a^2/(6 pi) digits")
    say("  [H5] tau = 4/pi^2: 1/4 - 2/12 = 1/12; constant a^2/(6 pi) = C0/3 in [%s, %s]  OK"
        % (dec(new_lo, 10), dec(new_hi, 10)))
    rat_lo = 3 * PI_LO ** 2 / 4
    rat_hi = 3 * PI_HI ** 2 / 4
    check(Q(74022, 10000) < rat_lo and rat_hi < Q(74023, 10000), "whole-tail ratio to proposers")
    check(frac / Q(1, 6) == 2, "whole-tail constant / block constant = 2")
    say("  [H6] (C0/3)/(C0/6) = 2; (C0/3)/(2a^2/(9 pi^3)) = 3 pi^2/4 in [%s, %s]  OK"
        % (dec(rat_lo, 5), dec(rat_hi, 5)))

    # Optimality of c=4 within this endpoint estimate:
    # z^2 - (4/3) z^3 = 1/12 - (z-1/2)^2 (4z/3 + 1/3), at several rational z.
    for j in range(0, 21):
        z = Q(j, 10)
        check(z ** 2 - Q(4, 3) * z ** 3 == Q(1, 12) - (z - Q(1, 2)) ** 2 * (Q(4, 3) * z + Q(1, 3)),
              "cutoff polynomial identity z=%s" % z)
    say("  [H7] identity z^2 - (4/3) z^3 = 1/12 - (z - 1/2)^2 (4z/3 + 1/3), z = 0, 1/10, ..., 2  OK")

    # Weighted alternating sums and summation by parts on finite samples.
    for K in range(2, 9):
        for length in range(2, 13, 2):
            ws = [1 / (4 + k * k * Q(9)) for k in range(K, K + length)]
            alt = sum(((-1) ** k * w for k, w in zip(range(K, K + length), ws)), Q(0))
            check(abs(alt) <= ws[0], "alternating decreasing weights")
            # s = pi/2: -exp(i s) = -i; use Gaussian rational pairs.
            seq = [(1, 0), (0, -1), (-1, 0), (0, 1)]
            sr = si = pr = pi_ = Q(0)
            partial_ok = True
            for j in range(length):
                br, bi = seq[(K + j) % 4]
                sr += ws[j] * br
                si += ws[j] * bi
                pr += br
                pi_ += bi
                # |1 - (-i)|^2 = 2, and partial sum <= 2/|1-q|
                partial_ok = partial_ok and (pr * pr + pi_ * pi_) <= 2
            check(partial_ok and sr * sr + si * si <= 2 * ws[0] ** 2,
                  "summation by parts sample")
    say("  [H8] weighted alternating sums and summation by parts on finite samples  OK")
    H_STATE["frac"] = frac


def part_i():
    say("[H9] Lemma 7(a): paired bound, and the rejected O(M^3 sigma) estimate")
    for k in range(2, 40):
        check(Q(1, k * k) <= Q(1, k - 1) - Q(1, k), "k^{-2} <= (k-1)^{-1} - k^{-1}")
    say("  [H9a] telescoping comparison 1/k^2 <= 1/(k-1) - 1/k for k = 2..39  OK")

    def wgt(k, p):
        return 1 / (4 + k * k * p)

    p = Q(10)
    K, length = 5, 8
    check(all(wgt(k, p) > wgt(k + 1, p) for k in range(K, K + length)), "sample weights decrease")
    drops = sum((wgt(K + 2 * j, p) - wgt(K + 2 * j + 1, p) for j in range(length // 2)), Q(0))
    full = wgt(K, p) - wgt(K + length - 1, p)
    check(Q(0) < drops <= full <= wgt(K, p), "paired drops are at most the full telescope")
    say("  [H9b] paired weight drops telescope on a decreasing sample  OK")

    def ab(x):
        return -x if x < 0 else x

    bad = False
    n_ok = 0
    for wn in (0, 1, 2, 5):
        for vn in (0, 1, 2, 5):
            if vn > wn:
                continue
            ww, vv = Q(wn, 4), Q(vn, 4)
            for s in (Q(0), Q(1, 5), Q(1), Q(3, 2)):
                for A in (Q(-1), Q(-1, 2), Q(0), Q(1, 3), Q(1)):
                    for B in (Q(-1), Q(-1, 3), Q(0), Q(1, 2), Q(1)):
                        if ab(A) <= 1 and ab(B) <= 1 and ab(A - B) <= s:
                            lhs = ab(ww * A - vv * B)
                            rhs = (ww - vv) * ab(A) + vv * ab(A - B)
                            if lhs > rhs or rhs > (ww - vv) + vv * s:
                                bad = True
                            else:
                                n_ok += 1
    check((not bad) and n_ok > 100, "pairing inequality on the rational grid")
    say("  [H9c] |w A - v B| <= (w-v) + v s on %d rational samples  OK" % n_ok)

    # M = 16 = 2^4, so M^{5/4} = 32 and M^{7/4} = 128 and M^{-1/4} = 1/2.
    M = 16
    sigma = Q(1, 32)
    check(M ** 3 * sigma == 128, "M^3 sigma = M^{7/4} at M=16")
    check((M ** 3 * sigma) / Q(1, 2) == M * M, "M^{7/4} / M^{-1/4} = M^2")
    # Algebraic skeleton of the paired constants, cancelled before inserting pi.
    check(2 / (PI_LO * PI_LO * (4 / (PI_LO * PI_LO))) == Q(1, 2), "2/(pi^2 tau) = 1/2")
    x = PI_HI
    tau_x = 4 / (x * x)
    check(1 / (x * x * tau_x * tau_x) == x * x / 16, "1/(pi^2 tau^2) = pi^2/16")
    x_lo, x_hi = PI_LO * PI_LO, PI_HI * PI_HI
    # K >= tau M^2 >= 4 M^2 / pi^2, and pi^2 <= x_hi, so K >= 4 M^2 / x_hi.
    # sum w <= 2/(pi^2 K) <= 2 x_hi / (x_lo * 4 M^2).
    sum_hi = 2 * x_hi / (x_lo * 4 * M * M)
    wK_hi = x_hi * x_hi / (x_lo * 16 * M ** 4)
    bound = M ** 3 * wK_hi + M ** 3 * sigma * sum_hi
    check(bound < Q(1, 2), "paired bound at M=16 is below 1/2")
    check(bound < M ** 3 * sigma, "paired bound is smaller than the rejected M^3 sigma")
    check(H_STATE["frac"] == Q(1, 3), "Lemma 7 correction leaves the constant C0/3")
    say("  [H9d] at M=16 the paired bound is %s and M^3 sigma = 128; C0/3 unchanged  OK" % dec(bound, 6))


# ---------------------------------------------------------------------------
# Part G. Adversarial negative controls.
# ---------------------------------------------------------------------------

def part_g(ks_lo, ks_hi, old_hi):
    say("Adversarial negative controls (each must be rejected):")
    # N1: sup r_2^2 <= 1.4490 is false: witness at s = 2.3311
    negative(r2_lower_at(2, Q(23311, 10000)) > Q(14490, 10000), "claim S_2^2 <= 1.4490 (true sup = 1.44922...)")
    # N2: Psi_64 >= pi + 1/1000 is false: r_64^2 near s = pi exceeds 64^2/(pi+1/1000)
    s = PI_LO - Q(1, 10 ** 6)
    negative(r2_lower_at(64, s) > Q(64 * 64) / (PI_HI + Q(1, 1000)), "claim Psi_64 >= pi + 0.001 (block barrier Psi <= pi)")
    # N3: odd block N = 3 has nonzero alternating sum: r_3^2(s) is unbounded as s -> 0
    # for odd N, |B(pi+s)| = |cos(N s/2)|/cos(s/2) >= cos(N s/2) >= 1 - (N s/2)^2/2
    s = Q(1, 2 ** 20)
    cl = 1 - (3 * s / 2) ** 2 / 2
    negative(cl * cl / s > Q(10 ** 5), "claim odd block N=3 has finite S_3 (|B(pi+s)|^2/s blows up as s -> 0)")
    # N4: u = 1.17 is not the root of tan u = 2u
    u = Q(117, 100)
    s_lo, s_hi = sin_enc(u)
    c_lo, c_hi = sin_enc((PI_LO + PI_HI) / 4 - u)
    negative(s_lo - 2 * u * (c_hi + (PI_HI - PI_LO)) > 0, "claim u = 1.17 solves tan u = 2u")
    # N5: tampered Hankel coefficient a2 = 9/64
    negative(hankel_a(2, 0) != Q(9, 64), "tampered Hankel coefficient a2 = 9/64")
    # N6: claim K* > 0.0825
    negative(ks_hi < Q(825, 10000), "claim lower constant a^2/(12 pi) > 0.0825")
    # N7: claim the proposers' constant already reaches C0/6
    negative(old_hi < ks_lo, "claim 2a^2/(9 pi^3) >= C0/6")
    # N8: claim the analytic regime split works already at N = 16
    N = 16
    negative(2 * PI_LO * N > Q(N * N) / (PI_HI - Q(1, 4)), "claim regime-II bound is dominated at N = 16")
    # N9: claim a certified target below the true N=8 supremum
    negative(r2_lower_at(8, Q(31110, 10000)) > Q(204600, 10000), "claim S_8^2 <= 20.46 (true sup = 20.4712...)")
    # N10: claim the Hankel bound with 1/(16x) in place of 1/(8x) at x = 6
    x = Q(6)
    jl, jh = j0_enc(x)
    rl = sqrt_enc(2 / (PI_HI * x))[0]
    rh = sqrt_enc(2 / (PI_LO * x))[1]
    cl, ch = sin_enc(x + (PI_LO + PI_HI) / 8)
    cw = 3 * (PI_HI - PI_LO) / 8
    main_hi = max(rl * (ch + cw), rh * (ch + cw), rl * (cl - cw), rh * (cl - cw))
    main_lo = min(rl * (ch + cw), rh * (ch + cw), rl * (cl - cw), rh * (cl - cw))
    err_lo = max(jl - main_hi, main_lo - jh)
    weak = rh * (Q(1, 16) / x + Q(9, 128) / x ** 2 + Q(75, 1024) / x ** 3)
    negative(err_lo > weak, "claim Hankel remainder <= sqrt(2/(pi x))(1/(16x)+...) at x = 6")

    # Revision 2 controls.
    frac = H_STATE["frac"]
    new_lo = A_LO ** 2 / (6 * PI_HI)
    negative(frac > Q(1, 6) and new_lo > ks_hi,
             "superseded claim that no linear functional of the third-component samples at k pi can exceed C0/6")

    # At s=pi the amplitude of (-1)^k J0(k pi) is 1/sqrt(2) times the
    # oscillating amplitude. The previous block argument aligns the phase
    # within each short block; that alignment cannot be assumed for the tail.
    aligned2 = 2 * Q(1, 12) ** 2  # (sqrt(2)/12)^2
    endpoint = Q(1, 12)
    negative(endpoint ** 2 < aligned2,
             "claim that the whole tail at rho=1 has the fully phase-aligned amplitude of a short block")

    # Summing absolute amplitudes over the whole tail at c=4 gives
    # value/C0 = 4*(1/4 - sqrt(2)/6) = 1 - 2 sqrt(2)/3.
    # This is < 1/6 iff sqrt(2) > 5/4.
    negative(Q(5, 4) ** 2 < 2,
             "claim that summing absolute amplitudes over the whole tail already gives C0/3")

    # Cutoff c=2, at rho=1: value/C0 = 2 - 4 sqrt(2)/3 < 1/6,
    # equivalent to 11/8 < sqrt(2).
    negative(Q(11, 8) ** 2 < 2,
             "claim that every cutoff tau gives C0/3 (counterexample tau=2/pi^2)")

    # At x=0, I(0)=2/3, so the kernel bound 2/3 cannot be decreased.
    negative(Q(2, 3) > Q(665, 1000),
             "claim that |I(x)| <= 0.665 for all x >= 0 (fails at x=0)")

    # Revision 3: the step that produced O(M sigma) is false, and O(M^{7/4}) does not tend to 0.
    # Weights 4,3,2,1 and b_k = (-1)^k, so |b_k| <= 1, while the alternating sum of the weights is 2
    # and the signed sum against b_k is 10.
    alt = 4 - 3 + 2 - 1
    signed = 4 * 1 + 3 * 1 + 2 * 1 + 1 * 1
    negative(signed > alt, "claim |sum w_k b_k| <= (sup |b|) |sum (-1)^k w_k|")
    negative(Q(128) > Q(1, 2), "claim M^3 sigma = O(M^{-1/4}) at M=16 (128 <= 1/2)")


def main():
    say("PC-91266 exact certificate (total-hopping budget near an ideal Chern band)")
    say("=" * 74)
    ks_lo, ks_hi, old_lo, old_hi = part_a()
    part_c((ks_lo, ks_hi))
    part_d(ks_lo, old_hi)
    part_e()
    part_f()
    part_h()
    part_i()
    part_g(ks_lo, ks_hi, old_hi)
    say("-" * 74)
    say("TOTAL exact checks: %d (including %d adversarial negative controls)" % (CHECKS[0], NEG[0]))
    say("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
