"""Exact certificate for a strengthened PC-225 forward-FESR bound.

Python 3 standard library only (sys, fractions). No floats.
Exit 0 on success. Exit 1 if a proof check fails.
Exit 2 under python -O (assertions disabled).
"""
import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)

Q = Fraction
D = 30
L0 = Q(1, 100)
R1 = Q(1)
J_EXACT_MAX = 360
DEPTH = 18

# Rounded dual weights (l0, l1, l2, l3, eta, beta_scaled), denominator 10^10.
# beta_scaled multiplies N18(X) / 10^76.
W_L0 = Q(-420998331944793, 5000000000)
W_L1 = Q(7099098415746553, 5000000000)
W_L2 = Q(-1032704426649841, 156250000)
W_L3 = Q(3200827973080727, 625000000)
W_ETA = Q(410479166767, 2500000000)
W_BETA = Q(34456584533, 10000000000)
WEIGHTS = (W_L0, W_L1, W_L2, W_L3, W_ETA, W_BETA)


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def n18_from_product():
    """N18 as in the Lean definition: (18!)^2 times the degree-18 crossing polynomial."""
    f18sq = fact(18) ** 2
    acc = [Q(0)] * 19
    for j in range(19):
        num = [1]
        for r in range(j):
            num = poly_mul(num, [-r * (r + 1), 1])
        scale = f18sq // (fact(j) ** 2)
        coef = Q(((-1) ** (18 - j)) * (19 - j) * (22 - j), 2)
        for i, c in enumerate(num):
            acc[i] += coef * scale * c
    acc[0] -= Q(209) * f18sq
    acc[1] -= Q(-22) * f18sq
    acc[2] -= Q(1, 2) * f18sq
    return acc


def n18_from_recurrence():
    """Independent expansion used by the accepted three-moment certificate."""
    p = [Q(1)]
    a = [Q(0)] * 19
    for j in range(19):
        for i, c in enumerate(p):
            a[i] += ((-1) ** (18 - j)) * Q((19 - j) * (22 - j), 2) * c
        if j != 18:
            z = [Q(0)] * (len(p) + 1)
            for i, c in enumerate(p):
                z[i] -= c * j * (j + 1) / (j + 1) ** 2
                z[i + 1] += c / (j + 1) ** 2
            p = z
    a[0] -= 209
    a[1] += 22
    a[2] -= Q(1, 2)
    f18sq = fact(18) ** 2
    return [v * f18sq for v in a]


def reference_rows(lam, eta):
    """Second expansion of y^22 (K - lam·moments - eta G), copied from the accepted dual checker."""
    a = [[Q(0)] * 3 for _ in range(29)]
    a[20][0] = Q(4)
    for n in range(3):
        a[24 + 2 * n][0] -= lam[n]
        h = 2 * n + 1
        d = (-4 * [-8, 18, 0][n] - eta * [-48, 72, 0][n]) / 200
        e = Q([112, -648, 640][n], 40000)
        a[22 + h][0] += d * h
        a[22 + h][1] += 2 * d
        a[23 + h][0] -= d * (h + 1)
        a[21 + h][0] += e * Q(h * (h - 1), 2)
        a[21 + h][1] += e * (2 * h - 2)
        a[21 + h][2] += e
        a[22 + h][0] -= e * (h + 1) * h
        a[22 + h][1] -= 2 * e * (h + 1)
        a[23 + h][0] += e * Q((h + 1) * (h + 2), 2)
    return a


def slope_y22(n, x):
    h = 2 * n + 1
    return {2 * n + 23: Q(h + 2 * x, 200), 2 * n + 24: Q(-(h + 1), 200)}


def curv_y22(n, x):
    h = 2 * n + 1
    aa = Q(x * x + (2 * h - 2) * x) + Q(h * (h - 1), 2)
    bb = -2 * (h + 1) * x - h * (h + 1)
    cc = Q((h + 1) * (h + 2), 2)
    base = 2 * n + 22
    s = Q(1, 20000)
    return {base: s * aa, base + 1: s * bb, base + 2: s * cc}


def cleared_without_crossing(x, l0, l1, l2, eta):
    a = {}

    def add(p, c):
        if c:
            a[p] = a.get(p, Q(0)) + c

    add(20, Q(4))
    for p, c in slope_y22(0, x).items():
        add(p, 32 * c)
    for p, c in slope_y22(1, x).items():
        add(p, -72 * c)
    for coef, n in ((56, 0), (-324, 1), (320, 2)):
        for p, c in curv_y22(n, x).items():
            add(p, coef * c)
    add(24, -l0)
    add(26, -l1)
    add(28, -l2)
    for p, c in slope_y22(0, x).items():
        add(p, eta * 48 * c)
    for p, c in slope_y22(1, x).items():
        add(p, -eta * 72 * c)
    return a


def rows_to_dict(rows, x):
    a = {}
    for k, r in enumerate(rows):
        c = r[0] + r[1] * x + r[2] * x * x
        if c:
            a[k] = c
    return a


P_N18 = n18_from_product()
_CUM_COMB = []


def comb(n, k):
    if k < 0 or k > n:
        return 0
    while len(_CUM_COMB) <= n:
        m = len(_CUM_COMB)
        row = [1]
        if m:
            prev = _CUM_COMB[m - 1]
            for i in range(1, m):
                row.append(prev[i - 1] + prev[i])
            row.append(1)
        _CUM_COMB.append(row)
    return _CUM_COMB[n][k]


def cleared(x, weights, p_n18):
    l0, l1, l2, l3, eta, beta = weights
    a = cleared_without_crossing(x, l0, l1, l2, eta)
    a[30] = a.get(30, Q(0)) - l3
    if a[30] == 0:
        del a[30]
    b = beta / Q(10**76)
    xk = Q(1)
    for pk in p_n18:
        if pk:
            a[0] = a.get(0, Q(0)) + b * pk * xk
        xk *= x
    if a.get(0, Q(0)) == 0:
        a.pop(0, None)
    return a


def eval_poly(a, y):
    deg = max(a)
    v = Q(0)
    for k in range(deg, -1, -1):
        v = v * y + a.get(k, Q(0))
    return v


def bernstein_nonnegative(a, left, right):
    dpow = [Q(1)]
    step = right - left
    for _ in range(D):
        dpow.append(dpow[-1] * step)
    lpow = [Q(1)]
    for _ in range(D):
        lpow.append(lpow[-1] * left)
    for i in range(D + 1):
        s = Q(0)
        for k, ak in a.items():
            if not ak:
                continue
            up = k if k < i else i
            for j in range(up + 1):
                s += ak * Q(comb(k, j) * comb(i, j), comb(D, j)) * lpow[k - j] * dpow[j]
        if s < 0:
            return False
    return True


def prove_interval(a, left, right, depth, counter):
    if bernstein_nonnegative(a, left, right):
        counter[0] += 1
        return True
    if depth == 0:
        return False
    mid = (left + right) / 2
    return prove_interval(a, left, mid, depth - 1, counter) and prove_interval(
        a, mid, right, depth - 1, counter
    )


def poly_min_on_unit_end(a, left):
    """Lower bound of sum a_k y^k on [left, 1], using that y^k is increasing."""
    s = Q(0)
    for k, ak in a.items():
        if ak >= 0:
            s += ak * (left**k)
        else:
            s += ak
    return s


def split_x_powers(weights):
    """Return A0, A1, A2 for the part of the cleared polynomial with degree <= 2 in X."""
    l0, l1, l2, l3, eta, _beta = weights
    q0 = cleared_without_crossing(0, l0, l1, l2, eta)
    q1 = cleared_without_crossing(1, l0, l1, l2, eta)
    q2 = cleared_without_crossing(2, l0, l1, l2, eta)
    for q in (q0, q1, q2):
        q[30] = q.get(30, Q(0)) - l3
    keys = set(q0) | set(q1) | set(q2)

    def g(q, k):
        return q.get(k, Q(0))

    a0, a1, a2 = {}, {}, {}
    for k in keys:
        c0, c1, c2 = g(q0, k), g(q1, k), g(q2, k)
        c_a2 = (c2 - 2 * c1 + c0) / 2
        c_a1 = (c1 - c0) - c_a2
        c_a0 = c0
        if c_a0:
            a0[k] = c_a0
        if c_a1:
            a1[k] = c_a1
        if c_a2:
            a2[k] = c_a2
    return a0, a1, a2


def tail_positive(weights, p_n18, x0):
    beta = weights[5]
    if beta <= 0:
        return False
    b = beta / Q(10**76)
    gamma = Q(2)
    xpow = Q(1)
    # p_n18[18] must be 2; subtract absolute values of lower coefficients.
    for k in range(17, -1, -1):
        xpow *= x0
        gamma -= abs(p_n18[k]) / xpow
    if gamma <= 0:
        return False
    a0, a1, a2 = split_x_powers(weights)
    penalty = Q(0)
    for m, am in ((0, a0), (1, a1), (2, a2)):
        mm = poly_min_on_unit_end(am, L0)
        if mm < 0:
            penalty += mm / (x0 ** (18 - m))
    return b * gamma + penalty > 0


def bound_value(weights):
    l0, l1, l2, l3, eta, _beta = weights
    return Q(1, 50) + l0 / 4 + l1 / 6 + l2 / 8 + l3 / 10 + 2 * eta


def floor_frac(q):
    if q >= 0:
        return q.numerator // q.denominator
    n = -q.numerator
    d = q.denominator
    return -((n + d - 1) // d)


def trunc_decimal(q, digits):
    sign = "-" if q < 0 else ""
    n = abs(q.numerator)
    d = q.denominator
    ip, n = divmod(n, d)
    chars = []
    for _ in range(digits):
        n *= 10
        digit, n = divmod(n, d)
        chars.append(str(digit))
    return sign + str(ip) + "." + "".join(chars)


def sample_negative(weights, p_n18):
    points = (Q(1, 100), Q(1, 5), Q(1, 2), Q(4, 5), Q(1))
    spins = (0, 2, 18, 76, 90, 144, 200)
    for j in spins:
        a = cleared(j * (j + 1), weights, p_n18)
        for y in points:
            if eval_poly(a, y) < 0:
                return True
    return False


def kernel_identities_hold():
    cases = (
        ([Q(0), Q(0), Q(0)], Q(0), 0),
        ([Q(0), Q(0), Q(0)], Q(0), 6),
        ([Q(3), Q(-5), Q(7)], Q(11, 3), 0),
        ([Q(3), Q(-5), Q(7)], Q(11, 3), 90),
    )
    for lam, eta, x in cases:
        mine = cleared_without_crossing(x, lam[0], lam[1], lam[2], eta)
        theirs = rows_to_dict(reference_rows(lam, eta), x)
        if set(mine) != set(theirs):
            return False
        for k in mine:
            if mine[k] != theirs[k]:
                return False
    return True


def positivity(weights, p_n18):
    if weights[5] < 0:
        return False, 0
    counter = [0]
    for j in range(0, J_EXACT_MAX + 1, 2):
        a = cleared(j * (j + 1), weights, p_n18)
        if max(a) > D:
            return False, counter[0]
        if not prove_interval(a, L0, R1, DEPTH, counter):
            return False, counter[0]
    x0 = (J_EXACT_MAX + 2) * (J_EXACT_MAX + 3)
    if not tail_positive(weights, p_n18, x0):
        return False, counter[0]
    return True, counter[0]


def main():
    lines = []

    def say(msg):
        lines.append(msg)

    p_prod = P_N18
    p_rec = n18_from_recurrence()
    if p_prod != p_rec:
        say("N18 constructions disagree")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)
    if p_prod[18] != 2 or p_prod[0] != 0:
        say("N18 leading or constant term is unexpected")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)
    if not kernel_identities_hold():
        say("Kernel expansions disagree")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)

    # Engine controls: a manifestly nonnegative polynomial must pass,
    # and a polynomial that takes a negative value must fail.
    ok_poly, _ = True, None
    counter = [0]
    good = {0: Q(1), 2: Q(1)}
    if not prove_interval(good, L0, R1, 4, counter):
        ok_poly = False
    bad_poly = {0: Q(1, 1000), 1: Q(-1)}
    counter_bad = [0]
    if prove_interval(bad_poly, L0, R1, 6, counter_bad):
        ok_poly = False
    if not ok_poly:
        say("Bernstein engine controls failed")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)

    ok, leaves = positivity(WEIGHTS, p_prod)
    if not ok:
        say("Dual residual is not certified nonnegative")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)

    b = bound_value(WEIGHTS)
    # Published three-moment optimum lies strictly below this endpoint
    # (issue 470 enclosure, upper end).
    old_upper = -Q(1046256118372028664490805067342394157732246294, 10**40)
    if not (b > old_upper and b > -104626 and floor_frac(b) > -104626):
        say("Bound does not beat the three-moment record")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)
    if WEIGHTS[5] <= 0:
        say("beta is not positive")
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)

    # Negative controls. Each must be rejected.
    controls = []

    doubled_l3 = (W_L0, W_L1, W_L2, 2 * W_L3, W_ETA, W_BETA)
    q_doubled = eval_poly(cleared(0, doubled_l3, p_prod), Q(1))
    controls.append(("doubled_l3_negative_at_spin0_y1", q_doubled < 0))

    neg_beta = (W_L0, W_L1, W_L2, W_L3, W_ETA, -W_BETA)
    controls.append(("negated_beta_makes_a_negative_sample", sample_negative(neg_beta, p_prod)))

    zero_beta_tail = tail_positive(
        (W_L0, W_L1, W_L2, W_L3, W_ETA, Q(0)), p_prod, (J_EXACT_MAX + 2) * (J_EXACT_MAX + 3)
    )
    controls.append(("zero_beta_tail_rejected", not zero_beta_tail))

    # A bound computed with the wrong y^8 right-hand side 1/8 is not the certified value.
    wrong = Q(1, 50) + W_L0 / 4 + W_L1 / 6 + W_L2 / 8 + W_L3 / 8 + 2 * W_ETA
    controls.append(("wrong_y8_rhs_differs", wrong != b))

    shifted_l0 = (W_L0 + 10**6, W_L1, W_L2, W_L3, W_ETA, W_BETA)
    q_shift = eval_poly(cleared(0, shifted_l0, p_prod), Q(1))
    controls.append(("l0_shifted_by_one_million_goes_negative", q_shift < 0))

    # The three-moment integer record is not a failure of arithmetic: claiming
    # our bound equals -104626 must be rejected.
    controls.append(("bound_is_not_the_old_integer", b != -104626))

    failed = [name for name, passed in controls if not passed]
    if failed:
        say("Negative control did not fail: " + ",".join(failed))
        sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(1)

    n_spins = J_EXACT_MAX // 2 + 1
    say("PC-225 forward-FESR certificate")
    say("hypotheses: epsilon=1/100, y in [1/100,1], even spin J>=0")
    say("moments: E[y^2]=1/4, E[y^4]=1/6, E[y^6]=1/8, E[y^8]=1/10, E[G]=2, E[N18/y^22]<=0")
    say("objective: C=1/50+E[K]")
    say("dual beta_scaled=" + str(W_BETA) + " (multiplies N18/10^76)")
    say("rational lower bound B=" + str(b))
    say("B truncated toward zero (40 digits)=" + trunc_decimal(b, 40))
    say("floor(B)=" + str(floor_frac(b)))
    say("three-moment enclosure upper end=" + str(old_upper))
    say("B exceeds that enclosure end: yes")
    say("B exceeds integer record -104626: yes")
    say("exact spins checked: 0,2,...," + str(J_EXACT_MAX) + " (" + str(n_spins) + " spins)")
    say("Bernstein leaves=" + str(leaves))
    say("spin tail from J=" + str(J_EXACT_MAX + 2) + ": pass")
    say("N18 product and recurrence agree: yes")
    say("kernel expansions agree on 4 samples: yes")
    say("Bernstein engine controls: 1 pass, 1 fail-as-required")
    say("negative controls: " + str(len(controls)) + "/" + str(len(controls)) + " rejected as required")
    for name, _passed in controls:
        say("  reject " + name)
    say("result: PASS")
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
