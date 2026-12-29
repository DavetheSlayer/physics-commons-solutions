#!/usr/bin/env python3
"""Standalone pure-Python exact rational verifier for PC-91216.

Zero floats, zero third-party packages (only Python standard library).
Fails closed with exit code 2 when run with -O (not __debug__).

Verifies:
  1. Exact su(1,1) algebra & zero-Casimir identities on finite sections.
  2. Exact 2nd-order perturbation formula for H_hat = (2/s) H_tilde(s):
     E_j^(2) = -j(j+1)/2 - ell*(2j+1)/4 and c_m = m^2 + m + 1/2 + ell*(m + 1/2).
  3. Exact N=4 finite-truncation negative control (S_{0,1}^(4)'(0) < S_{0,2}^(4)'(0)).
  4. Exact rational verification of the virial & slope-energy identities on
     certified half-line eigenvectors.
  5. Exact rational interval certification (Self-Consistent Quadratic Bootstrap,
     full infinite half-line l^2(N) via Schur tail) of S_{ell,k}'(b) > S_{ell,k+1}'(b):
       - All 25 pairs 0 <= ell <= 4, 1 <= k <= 5 at b = 0 (high-frequency limit).
       - All 12 pairs 0 <= ell <= 3, 1 <= k <= 3 on b in [0, 4] (0 < a <= 4).
       - Fundamental pair (0, 1) on b in [0, 25] (0 < a <= 10).
       - Extended pairs {(0,4), (0,5), (4,1), (4,2), (5,1)} on b in [0, 2].
  6. Adversarial negative controls (swapped branches, wrong index, invalid tail).
  7. Revision 2 checks of the numerator of alpha, contiguous coverage,
     and rejection of superseded norms, cells, counts and margins.
"""

import sys
from fractions import Fraction as Q


def isqrt(n):
    """Exact floor square root of a nonnegative integer."""
    if n < 0:
        raise ValueError("isqrt requires a nonnegative integer")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def lcm(*values):
    """Exact least common multiple of integers."""
    out = 1
    for value in values:
        a, b = abs(out), abs(value)
        while b:
            a, b = b, a % b
        out = 0 if a == 0 else abs(out * value) // a
    return out


class Unresolved(Exception):
    pass


class VerificationError(Exception):
    pass


def need(cond, msg=""):
    if not cond:
        raise Unresolved(msg)


def check(cond, msg):
    if not cond:
        raise VerificationError(msg)


def fmt_q(x, digits=6):
    """Exact decimal formatting of a Fraction without using float."""
    neg = x < 0
    ax = -x if neg else x
    scale = 10 ** digits
    val = (ax.numerator * scale + ax.denominator // 2) // ax.denominator
    whole, frac = divmod(val, scale)
    sign = "-" if neg else ""
    return f"{sign}{whole}.{frac:0{digits}d}"


def fmt_lower(x, digits=6):
    """Decimal lower bound: round a nonnegative margin down."""
    check(x >= 0, "fmt_lower requires a nonnegative margin")
    scale = 10 ** digits
    val = (x.numerator * scale) // x.denominator
    whole, frac = divmod(val, scale)
    return f"{whole}.{frac:0{digits}d}"


def ceil_q(x, den=10**12):
    n = x.numerator * den
    d = x.denominator
    return Q((n + d - 1) // d, den)


def floor_q(x, den=10**12):
    return Q((x.numerator * den) // x.denominator, den)


def upper_root(x, scale=10**14):
    check(x >= 0, "upper_root requires x >= 0")
    if x == 0:
        return Q(0)
    num = x.numerator * scale * scale
    den = x.denominator
    r = isqrt(num // den)
    if r * r * den < num:
        r += 1
    return Q(r, scale)


_LCM_CACHE = {}


def get_lcm_1_to(N):
    if N not in _LCM_CACHE:
        _LCM_CACHE[N] = lcm(*range(1, N + 1))
    return _LCM_CACHE[N]


# ---------------------------------------------------------------------------
# Section 1: Exact su(1,1) algebra & zero-Casimir verification
# ---------------------------------------------------------------------------
def verify_su11_algebra():
    """Verify Bargmann j=1 discrete-series su(1,1) identities in exact integers:
    K_0|n> = n|n>, K_+|n> = sqrt(n(n+1))|n+1>, K_-|n> = sqrt(n(n-1))|n-1>.
    All diagonal matrix elements of K_+ K_-, K_- K_+, K_0^2 are exact integers."""
    checks = 0
    for n in range(1, 51):
        kp_km = n * (n - 1)
        km_kp = n * (n + 1)
        # [K_-, K_+] = 2 K_0
        check(km_kp - kp_km == 2 * n, f"commutator failed at n={n}")
        # Casimir: K_1^2 + K_2^2 = (1/2)(K_+ K_- + K_- K_+) = K_0^2 => K_0^2 - K_1^2 - K_2^2 = 0
        check(kp_km + km_kp == 2 * n * n, f"Casimir failed at n={n}")
        checks += 2
    return checks


# ---------------------------------------------------------------------------
# Section 2: Exact 2nd-order perturbation of H_hat = (2/s) H_tilde(s)
# ---------------------------------------------------------------------------
def verify_perturbation_algebra():
    """Exact rational verification of E_j^(2) = -j(j+1)/2 - ell*(2j+1)/4
    and c_m = m^2 + m + 1/2 + ell*(m + 1/2) in ladder-operator algebra.
    Because |<i|H_1|j>|^2 and <j|H_2|j> are purely rational (no radicals needed),
    we work with exact Fraction matrix elements of (a + a^dag) and (a - a^dag)
    by tracking the squared norms of basis states |n> with <n|n> = n!."""
    # Use unnormalized basis e_n = (a^dag)^n |0>, where:
    #   a e_n = n e_{n-1},   a^dag e_n = e_{n+1},   <e_n, e_n> = n!
    # Then xi = (a + a^dag)/sqrt(2), dxi = (a - a^dag)/sqrt(2).
    # Multiply H_1 = -dxi * xi * dxi by 2*sqrt(2) => A_1 = -(a - a^dag)(a + a^dag)(a - a^dag)
    # (pure integer operator!), so |<i|H_1|j>|^2 = (<e_i, A_1 e_j>)^2 / (8 * i! * j!).
    # Multiply H_2 = (ell/2) dxi^2 + 1/4 - (1/12) dxi^4 by 48 =>
    #   48 * H_2 = 12*ell*(a - a^dag)^2 + 12*I - (a - a^dag)^4  (pure integer operator!).
    M = 16
    fact = [1] * M
    for i in range(1, M):
        fact[i] = fact[i - 1] * i

    def apply_a(vec):
        out = [Q(0)] * M
        for n in range(1, M):
            out[n - 1] += n * vec[n]
        return out

    def apply_ad(vec):
        out = [Q(0)] * M
        for n in range(M - 1):
            out[n + 1] += vec[n]
        return out

    def apply_sum(vec):
        va, vad = apply_a(vec), apply_ad(vec)
        return [va[i] + vad[i] for i in range(M)]

    def apply_diff(vec):
        va, vad = apply_a(vec), apply_ad(vec)
        return [va[i] - vad[i] for i in range(M)]

    checks = 0
    for ell in (0, 1, 2, 3, 5):
        for j in range(9):
            e_j = [Q(1) if i == j else Q(0) for i in range(M)]
            # A_1 e_j = -(a - a^dag)(a + a^dag)(a - a^dag) e_j
            v1 = apply_diff(e_j)
            v2 = apply_sum(v1)
            v3 = apply_diff(v2)
            A1_ej = [-x for x in v3]

            # 2nd-order sum: sum_{i != j} |<i|H_1|j>|^2 / (2(j - i))
            # Note <e_i, A_1 e_j> = i! * A1_ej[i], so
            # |<i|H_1|j>|^2 = (i! * A1_ej[i])^2 / (8 * i! * j!) = (i! / j!) * A1_ej[i]^2 / 8
            sum_h1 = Q(0)
            for i in range(M):
                if i != j and A1_ej[i] != 0:
                    sq = Q(fact[i], fact[j]) * (A1_ej[i] ** 2) / 8
                    sum_h1 += sq / (2 * (j - i))

            # <j|H_2|j>: apply (a - a^dag)^2 and (a - a^dag)^4 to e_j
            d2 = apply_diff(v1)
            d4 = apply_diff(apply_diff(d2))
            # <j|H_2|j> = (12*ell*d2[j] + 12 - d4[j]) / 48
            h2_jj = (12 * ell * d2[j] + 12 - d4[j]) / 48

            e2 = h2_jj + sum_h1
            expected_e2 = -Q(j * (j + 1), 2) - Q(ell * (2 * j + 1), 4)
            check(e2 == expected_e2, f"E2 mismatch at ell={ell}, j={j}: {e2} != {expected_e2}")

            # Verify c_m = 2 * ((j + 1/2)^2 + ell*(j + 1/2) + E_j^(2))
            c_m = 2 * (Q(2 * j + 1, 2) ** 2 + ell * Q(2 * j + 1, 2) + e2)
            expected_cm = Q(j * j + j) + Q(1, 2) + ell * Q(2 * j + 1, 2)
            check(c_m == expected_cm, f"c_m mismatch at ell={ell}, j={j}: {c_m} != {expected_cm}")
            checks += 2
    return checks


# ---------------------------------------------------------------------------
# Section 3: Exact N=4 finite-truncation negative control (Section 13)
# ---------------------------------------------------------------------------
def verify_finite_truncation_reversal():
    """On the 4-site principal section for ell=0 at b=0, with t = s^2:
      p(t, 0) = t^2/16 - 9t/2 + 24,   p_b(t, 0) = 205/6 - 53t/24.
    Roots are t_1 = 36 - 4*sqrt(57) < t_2 = 36 + 4*sqrt(57).
    Prove S_1^(4)'(0) < S_2^(4)'(0) by exact integer arithmetic!"""
    # Compute exact continuant determinant of D_4(b) - s C_4 at b = 0 and its b-derivative:
    # Polynomial in t = s^2 (as list of Q coefficients [c0, c1, c2]):
    # det(H_0) = 1, det(H_1) = 1 + b
    # det(H_n) = (n + b/n) det(H_{n-1}) - (t/4) det(H_{n-2})
    def poly_add(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]

    def poly_scale(a, c):
        return [c * x for x in a]

    def poly_shift_t(a):
        return [Q(0)] + a

    # Track (p, p_b) at b = 0
    p_prev, pb_prev = [Q(1)], [Q(0)]
    p_curr, pb_curr = [Q(1)], [Q(1)]
    for n in range(2, 5):
        p_next = poly_add(poly_scale(p_curr, Q(n)), poly_scale(poly_shift_t(p_prev), Q(-1, 4)))
        pb_next = poly_add(
            poly_add(poly_scale(pb_curr, Q(n)), poly_scale(p_curr, Q(1, n))),
            poly_scale(poly_shift_t(pb_prev), Q(-1, 4)),
        )
        p_prev, pb_prev = p_curr, pb_curr
        p_curr, pb_curr = p_next, pb_next

    check(p_curr == [Q(24), Q(-9, 2), Q(1, 16)], f"p(t,0) mismatch: {p_curr}")
    while len(pb_curr) > 1 and pb_curr[-1] == 0:
        pb_curr.pop()
    check(pb_curr == [Q(205, 6), Q(-53, 24)], f"p_b(t,0) mismatch: {pb_curr}")

    # At t_1 = 36 - 4*sqrt(57), t_2 = 36 + 4*sqrt(57):
    # p_t(t_1) = t_1/8 - 9/2 = -sqrt(57)/2 < 0,  p_t(t_2) = +sqrt(57)/2 > 0.
    # S_j' = -p_b(t_j) / (2 * sqrt(t_j) * p_t(t_j)).
    # Thus S_1' = p_b(t_1) / (sqrt(57 * t_1)),  S_2' = -p_b(t_2) / (sqrt(57 * t_2)).
    # Let u = sqrt(57).
    # p_b(t_1) = 205/6 - 53*(36 - 4u)/24 = -272/6 + (53/6)u = (53u - 272)/6 > 0 (since 53^2*57 = 160113 > 73984 = 272^2).
    # -p_b(t_2) = (53u + 272)/6 > 0.
    # Compare (S_1')^2 vs (S_2')^2 (multiply both by 36 * 57 * t_1 * t_2):
    # (S_1')^2 < (S_2')^2  <=>  (53u - 272)^2 * t_2 < (53u + 272)^2 * t_1.
    # Expand in Z[sqrt(57)]:
    # (53u - 272)^2 = 53^2*57 + 272^2 - 2*53*272*u = 234097 - 28832*u
    # (53u + 272)^2 = 234097 + 28832*u
    # t_2 = 36 + 4u,  t_1 = 36 - 4u.
    # LHS = (234097 - 28832u)(36 + 4u) = (234097*36 - 28832*4*57) + (234097*4 - 28832*36)u
    # RHS = (234097 + 28832u)(36 - 4u) = (234097*36 - 28832*4*57) - (234097*4 - 28832*36)u
    # RHS - LHS = 2 * (28832*36 - 234097*4) * sqrt(57)!
    check(53 * 53 * 57 > 272 * 272, "p_b(t_1) > 0")
    diff_coeff = 28832 * 36 - 234097 * 4
    check(diff_coeff > 0, f"N=4 reversal failed: diff_coeff={diff_coeff}")
    return diff_coeff


# ---------------------------------------------------------------------------
# Section 4: Exact infinite-dimensional inertia & Quadratic Bootstrap
# ---------------------------------------------------------------------------
def inertia(ell, b, s, t, N):
    """Exact number of negative eigenvalues of D(b) - s*C + t*I on l^2(N),
    using exact integer Sturm sequence on 1..N + exact Schur tail bound."""
    L = lcm(b.denominator, (s / 2).denominator, t.denominator)
    m = int(s * L / 2)
    B = int(b * L)
    T = int(t * L)
    R = (N + 1 + ell) * L + T - 2 * m
    need(R > 0, "tail")
    p, q = 0, 1
    count = 0
    for n in range(1, N + 1):
        p, q = q, ((L * (n + ell) + T) * n + B) * q - n * (n - 1) * m * m * p
        need(q != 0, "zero pivot")
        if (p > 0) != (q > 0):
            count += 1
    need(q * (q * R - N * m * m * p) > 0, "tail ambiguity")
    return count


def pure_find_s_and_z(ell, b, k, N):
    """100% pure-Python integer/Fraction finder for candidate (s, z) at b."""
    lo = Q(0)
    hi = Q(max(4, 2 * (isqrt(int(b)) + 1) + ell + 4 * k))
    while inertia(ell, b, hi, Q(0), N) < k:
        hi *= 2
    target = Q(1, 10**10)
    while hi - lo > target:
        mid = (lo + hi) / 2
        try:
            c = inertia(ell, b, mid, Q(0), N)
        except Unresolved:
            mid = (lo + hi) / 2 + Q(1, 10**14)
            c = inertia(ell, b, mid, Q(0), N)
        if c < k:
            lo = mid
        else:
            hi = mid
    s = (lo + hi) / 2
    s = Q((s.numerator * 10**10) // s.denominator, 10**10)

    S_INT = 10**18
    b_num, b_den = b.numerator, b.denominator
    s_half_int = (s.numerator * S_INT) // (2 * s.denominator)
    off = -s_half_int
    d_int = [((n + ell) * S_INT + (b_num * S_INT) // (n * b_den)) for n in range(1, N + 1)]

    z = [0] * N
    n0 = max(1, min(N, isqrt(int(b) + 1)))
    for i in range(N):
        dist = abs((i + 1) - n0)
        z[i] = S_INT // (1 + dist * dist)

    for _ in range(4):
        cp = [0] * N
        dp = [0] * N
        denom = d_int[0] if d_int[0] != 0 else 1
        cp[0] = (off * S_INT) // denom
        dp[0] = (z[0] * S_INT) // denom
        for i in range(1, N):
            denom = d_int[i] - (off * cp[i - 1]) // S_INT
            if denom == 0:
                denom = 1
            cp[i] = (off * S_INT) // denom
            dp[i] = ((z[i] * S_INT) - off * dp[i - 1]) // denom
        x = [0] * N
        x[N - 1] = dp[N - 1]
        for i in range(N - 2, -1, -1):
            x[i] = dp[i] - (cp[i] * x[i + 1]) // S_INT
        mx = max(abs(v) for v in x)
        if mx == 0:
            break
        z = [(v * 10**12) // mx for v in x]
    return s, z


def direct_q_norm_sq(z, alpha):
    """Exact ||(W - alpha C) z||^2 / ||z||^2 on sites 1, ..., N+1.
    Uses the reduced fraction alpha = p/q directly, independently of a_int."""
    N = len(z)
    L_N = get_lcm_1_to(N)
    p, q = alpha.numerator, alpha.denominator
    total = (L_N * p * z[-1]) ** 2
    for i in range(N):
        left = z[i - 1] if i > 0 else 0
        right = z[i + 1] if i + 1 < N else 0
        t = 2 * q * (L_N // (i + 1)) * z[i] - L_N * p * (left + right)
        total += t * t
    return Q(total, (2 * L_N * q) ** 2 * sum(u * u for u in z))


def integer_q_norm(z, a_int):
    N = len(z)
    L_N = get_lcm_1_to(N)
    y = [0] + list(z) + [0, 0]
    cz2 = [y[n - 1] + y[n + 1] for n in range(1, N + 2)]
    S_Q = 2 * 10**10 * L_N
    sq = 0
    for n in range(1, N + 2):
        zn = z[n - 1] if n <= N else 0
        qn = 2 * 10**10 * ((L_N // n) * zn if n <= N else 0) - a_int * L_N * cz2[n - 1]
        sq += qn * qn
    return upper_root(Q(sq, S_Q * S_Q * sum(u * u for u in z)), 10**12)


def certify_branch_quadratic(ell, b0, k, r, s, z):
    """Self-Consistent Quadratic Bootstrap certificate (Theorem 4):
    Returns exact rational (lo, hi) such that lo < S_{ell,k}'(b) < hi
    for ALL b in [b0 - r, b0 + r], on the full infinite half-line l^2(N)."""
    N = len(z)
    need(type(ell) is int and ell >= 0 and type(k) is int and k >= 1, "labels")
    need(b0 >= r >= 0 and N >= k + 2 and any(z), "domain")
    eps = Q(1, 10**9)
    need(s > eps, "s>eps")
    need(inertia(ell, b0, s - eps, Q(0), N) == k - 1, "idx_lo")
    need(inertia(ell, b0, s + eps, Q(0), N) == k, "idx_hi")

    gap = Q(2)
    while gap > eps:
        try:
            if inertia(ell, b0, s, gap, N) == k - 1 and inertia(ell, b0, s, -gap, N) == k:
                break
        except Unresolved:
            pass
        gap /= 2
    need(gap > eps, "gap")

    L_N = get_lcm_1_to(N)
    v_norm2 = sum(u * u for u in z)
    y = [0] + z + [0]
    cz2 = [y[n - 1] + y[n + 1] for n in range(1, N + 1)] + [z[-1]]
    c_num = sum(z[i] * cz2[i] for i in range(N))
    need(c_num > 0, "c_val")
    c_val = floor_q(Q(c_num, 2 * v_norm2), 10**12)
    norm_Cz = upper_root(Q(sum(u * u for u in cz2), 4 * v_norm2), 10**12)

    w_num = sum((L_N // n) * (z[n - 1] * z[n - 1]) for n in range(1, N + 1))
    alpha_exact_num = w_num * 2 * 10**10
    alpha_exact_den = L_N * c_num
    alpha = Q((alpha_exact_num + alpha_exact_den // 2) // alpha_exact_den, 10**10)
    q0 = abs(Q(w_num, L_N * v_norm2) - alpha * Q(c_num, 2 * v_norm2))
    q0_up = ceil_q(q0, 10**14)

    # alpha = a_int / 10**10. Fraction reduces alpha, so alpha.numerator alone
    # is not generally the numerator over the fixed denominator 10**10.
    a_int = int(alpha * 10**10)
    check(Q(a_int, 10**10) == alpha, "alpha is not an exact multiple of 10^-10")
    S_Q = 2 * 10**10 * L_N
    q_sq_int = (a_int * L_N * z[-1]) ** 2
    for n in range(1, N + 1):
        qn_int = 2 * 10**10 * (L_N // n) * z[n - 1] - a_int * L_N * cz2[n - 1]
        q_sq_int += qn_int * qn_int
    norm_Qz = upper_root(Q(q_sq_int, S_Q * S_Q * v_norm2), 10**12)
    # Independent direct rational evaluation of the same norm (Theorem 4, condition 2).
    check(Q(q_sq_int, S_Q * S_Q * v_norm2) == direct_q_norm_sq(z, alpha), "incorrect Q norm")

    L_bs = lcm(b0.denominator, (s / 2).denominator)
    L_R = L_N * L_bs
    B_int = int(b0 * L_bs)
    h_int = int(s * L_bs / 2)
    res_sq_int = (h_int * L_N * z[-1]) ** 2
    for n in range(1, N + 1):
        rn_int = ((n + ell) * L_R + B_int * (L_N // n)) * z[n - 1] - h_int * L_N * cz2[n - 1]
        res_sq_int += rn_int * rn_int
    res = upper_root(Q(res_sq_int, L_R * L_R * v_norm2), 10**12)

    delta_S = ceil_q(alpha / 2, 10**10)
    for _ in range(10):
        e_op = r + eps + r * (alpha + delta_S)
        need(e_op < gap, "gap_shift")
        sin_th = ceil_q((res + r * norm_Qz + (eps + r * delta_S) * norm_Cz) / (gap - e_op), 10**12)
        need(2 * sin_th < c_val, "denom")
        rhs = (q0_up + 2 * sin_th * norm_Qz + sin_th * sin_th * (1 + alpha + q0_up)) / (c_val - 2 * sin_th)
        if rhs < delta_S:
            new_dS = ceil_q(rhs * Q(101, 100), 10**10)
            if new_dS >= delta_S:
                break
            delta_S = new_dS
        else:
            delta_S = ceil_q(rhs * Q(12, 10), 10**10)

    # Final strict bootstrap check
    e_op = r + eps + r * (alpha + delta_S)
    need(e_op < gap, "final_gap")
    sin_th = ceil_q((res + r * norm_Qz + (eps + r * delta_S) * norm_Cz) / (gap - e_op), 10**12)
    need(2 * sin_th < c_val, "final_denom")
    rhs = (q0_up + 2 * sin_th * norm_Qz + sin_th * sin_th * (1 + alpha + q0_up)) / (c_val - 2 * sin_th)
    need(rhs < delta_S, "bootstrap_fail")
    return alpha - delta_S, alpha + delta_S


ACCEPTED_CELLS = []


def cover_interval(ell, k, b_left, b_right):
    if b_left == b_right:
        N = max(36, int(3 * (isqrt(int(b_left)) + 1) + 2 * (ell + k) + 24))
        s1, z1 = pure_find_s_and_z(ell, b_left, k, N)
        s2, z2 = pure_find_s_and_z(ell, b_left, k + 1, N)
        lo1, hi1 = certify_branch_quadratic(ell, b_left, k, Q(0), s1, z1)
        lo2, hi2 = certify_branch_quadratic(ell, b_left, k + 1, Q(0), s2, z2)
        lo = lo1 - hi2
        check(lo > 0, f"point cert failed at ({ell},{k}) b={b_left}")
        ACCEPTED_CELLS.append((ell, k, b_left, b_right, b_left, b_right, lo))
        return 1, lo

    b = b_left
    cells = 0
    min_lo = None
    r_hint = Q(1, 4)
    while b < b_right:
        r = min(r_hint * 2, (b_right - b) / 2)
        while r >= Q(1, 4096):
            b0 = b + r
            N = max(36, int(3 * (isqrt(int(b0 + r)) + 1) + 2 * (ell + k) + 22))
            try:
                s1, z1 = pure_find_s_and_z(ell, b0, k, N)
                s2, z2 = pure_find_s_and_z(ell, b0, k + 1, N)
                lo1, hi1 = certify_branch_quadratic(ell, b0, k, r, s1, z1)
                lo2, hi2 = certify_branch_quadratic(ell, b0, k + 1, r, s2, z2)
                lo = lo1 - hi2
                if lo > 0:
                    if min_lo is None or lo < min_lo:
                        min_lo = lo
                    ACCEPTED_CELLS.append((ell, k, b_left, b_right, b, b + 2 * r, lo))
                    r_hint = r
                    break
            except Unresolved:
                pass
            r /= 2
        check(r >= Q(1, 4096), f"stuck at ell={ell}, k={k}, b={b}")
        b += 2 * r
        cells += 1
    return cells, min_lo


# ---------------------------------------------------------------------------
# Section 5: Exact rational verification of virial identity on certified states
# ---------------------------------------------------------------------------
def verify_virial_on_certified_states():
    """For g_n = sqrt(n) h_n:
      <h, K_0 h> = sum g_n^2
      <h, K_1 h> = sum g_n g_{n+1}
      <h, (K_0 K_1 + K_1 K_0) h> = sum (2n + 1) g_n g_{n+1}
    Virial identity: sum (2n + 1) g_n g_{n+1} + ell * sum g_n g_{n+1} = s * sum g_n^2.
    Notice this is PURELY RATIONAL in g (no square roots at all!)."""
    checks = 0
    for ell, b, k in [(0, Q(1), 1), (0, Q(10), 2), (1, Q(4), 1), (2, Q(5), 2)]:
        N = 60
        s, z = pure_find_s_and_z(ell, b, k, N)
        # Certify index first
        eps = Q(1, 10**9)
        check(inertia(ell, b, s - eps, Q(0), N) == k - 1, "virial idx lo")
        check(inertia(ell, b, s + eps, Q(0), N) == k, "virial idx hi")
        # Exact rational virial residual
        v2 = sum(u * u for u in z)
        k1 = sum(z[n - 1] * z[n] for n in range(1, N))
        k0k1 = sum((2 * n + 1) * z[n - 1] * z[n] for n in range(1, N))
        lhs = Q(k0k1 + ell * k1, v2)
        rhs = s
        rel_err = abs(lhs - rhs) / rhs
        check(rel_err < Q(1, 10**8), f"virial residual too large: {fmt_q(rel_err, 10)}")
        checks += 1
    return checks


# ---------------------------------------------------------------------------
# Section 6: Adversarial negative controls
# ---------------------------------------------------------------------------
def verify_negative_controls():
    checks = 0
    N = 40
    s1, z1 = pure_find_s_and_z(0, Q(1, 2), 1, N)
    s2, z2 = pure_find_s_and_z(0, Q(1, 2), 2, N)

    # Control 1: Swapped branches (S_2' - S_1' > 0 must be FALSE)
    lo1, hi1 = certify_branch_quadratic(0, Q(1, 2), 1, Q(1, 16), s1, z1)
    lo2, hi2 = certify_branch_quadratic(0, Q(1, 2), 2, Q(1, 16), s2, z2)
    check(lo1 - hi2 > 0, "positive order must hold")
    check(lo2 - hi1 < 0, "swapped order must be strictly negative")
    checks += 1

    # Control 2: Wrong spectral index k=2 for eigenvector of k=1 must fail
    failed = False
    try:
        certify_branch_quadratic(0, Q(1, 2), 2, Q(1, 16), s1, z1)
    except Unresolved:
        failed = True
    check(failed, "wrong spectral index should have been rejected")
    checks += 1

    # Control 3: Insufficient truncation N (tail R <= 0) must fail closed
    failed = False
    try:
        inertia(0, Q(1), Q(20), Q(0), 5)
    except Unresolved:
        failed = True
    check(failed, "insufficient tail truncation should have been rejected")
    checks += 1

    # Control 4: Corrupted eigenvector must fail bootstrap
    z_bad = list(z1)
    z_bad[0] = -z_bad[0]
    failed = False
    try:
        certify_branch_quadratic(0, Q(1, 2), 1, Q(1, 16), s1, z_bad)
    except Unresolved:
        failed = True
    check(failed, "corrupted eigenvector should have been rejected")
    checks += 1

    return checks


# Cells accepted by the superseded verifier for (ell, k) = (0, 4).
# Each entry is (center b0, half-width r); trial data are regenerated deterministically.
SUPERSEDED_CELLS = [
    (Q(1, 16), Q(1, 16)),
    (Q(5, 16), Q(1, 16)),
    (Q(7, 16), Q(1, 16)),
    (Q(5, 8), Q(1, 16)),
    (Q(15, 16), Q(1, 16)),
    (Q(17, 16), Q(1, 16)),
    (Q(25, 16), Q(1, 16)),
]


def trial_alpha(z):
    N = len(z)
    L_N = get_lcm_1_to(N)
    y = [0] + list(z) + [0]
    c_num = sum(z[i] * (y[i] + y[i + 2]) for i in range(N))
    w_num = sum((L_N // n) * z[n - 1] ** 2 for n in range(1, N + 1))
    num = w_num * 2 * 10**10
    den = L_N * c_num
    return Q((num + den // 2) // den, 10**10)


def certify_pair_margin(ell, k, b0, r):
    N = max(36, int(3 * (isqrt(int(b0 + r)) + 1) + 2 * (ell + k) + 22))
    s1, z1 = pure_find_s_and_z(ell, b0, k, N)
    s2, z2 = pure_find_s_and_z(ell, b0, k + 1, N)
    try:
        lo1, _ = certify_branch_quadratic(ell, b0, k, r, s1, z1)
        _, hi2 = certify_branch_quadratic(ell, b0, k + 1, r, s2, z2)
        margin = lo1 - hi2
    except Unresolved:
        margin = None
    return margin, (z1, z2)


SUPERSEDED_MARGINS = {
    (0, 1, "0", "4"): "0.019459",
    (0, 2, "0", "4"): "0.006229",
    (0, 3, "0", "4"): "0.000155",
    (1, 1, "0", "4"): "0.004855",
    (1, 2, "0", "4"): "0.013198",
    (1, 3, "0", "4"): "0.001452",
    (2, 1, "0", "4"): "0.005032",
    (2, 2, "0", "4"): "0.006879",
    (2, 3, "0", "4"): "0.002899",
    (3, 1, "0", "4"): "0.006868",
    (3, 2, "0", "4"): "0.004721",
    (3, 3, "0", "4"): "0.002282",
    (0, 4, "0", "2"): "0.000023",
    (0, 5, "0", "2"): "0.017076",
    (4, 1, "0", "2"): "0.001740",
    (4, 2, "0", "2"): "0.021667",
    (5, 1, "0", "2"): "0.000316",
    (0, 1, "4", "25"): "0.0000029",
    "b0": "0.028010",
}


def verify_revision_controls(total_cells, margins):
    positive = 0
    negative = 0

    # P1: normalized numerator over 10**10 for reduced and unreduced alpha.
    for numerator in (5000000000, 3743216216, 1234567891, 10000000000, 0):
        alpha = Q(numerator, 10**10)
        a_int = int(alpha * 10**10)
        check(a_int == numerator and Q(a_int, 10**10) == alpha, "P1 numerator")
        z = [3, -2, 5, 7]
        check(integer_q_norm(z, a_int) ** 2 >= direct_q_norm_sq(z, alpha), "P1 norm")
    positive += 1

    # Actual coverage: every requested interval is covered contiguously.
    groups = {}
    for ell, k, left, right, a, b, lo in ACCEPTED_CELLS:
        groups.setdefault((ell, k, left, right), []).append((a, b, lo))
    expected = {}
    for ell in range(5):
        for k in range(1, 6):
            expected[(ell, k, Q(0), Q(0))] = 1
    for ell in range(4):
        for k in range(1, 4):
            expected[(ell, k, Q(0), Q(4))] = 1
    expected[(0, 1, Q(4), Q(25))] = 1
    for ell, k in [(0, 4), (0, 5), (4, 1), (4, 2), (5, 1)]:
        expected[(ell, k, Q(0), Q(2))] = 1
    check(set(groups) == set(expected), "P2 missing or unexpected ranges")
    for key, cells in groups.items():
        cursor = key[2]
        for a, b, lo in cells:
            check(a == cursor and b >= a and lo > 0, f"P2 coverage failed at {key}")
            cursor = b
        check(cursor == key[3], f"P2 incomplete range {key}")
    check(len(ACCEPTED_CELLS) == total_cells, "P2 total count")
    positive += 1

    # The new (0, 4) cells cover each of the seven rejected former cells.
    new04 = groups[(0, 4, Q(0), Q(2))]
    for b0, r in SUPERSEDED_CELLS:
        sub = [(a, b) for a, b, _ in new04 if b > b0 - r and a < b0 + r]
        check(sub and sub[0][0] <= b0 - r and sub[-1][1] >= b0 + r, "P3 replacement coverage")
    positive += 1

    # Printed lower bounds really are lower bounds.
    for lo in margins.values():
        for digits in (6, 7):
            shown = Q(fmt_lower(lo, digits))
            check(0 < shown <= lo and lo - shown < Q(1, 10**digits), "P4 lower decimal")
    positive += 1

    # N5: the superseded reduced-numerator expression is incorrect.
    alpha = Q(5000000000, 10**10)
    z = [3, -2, 5, 7]
    exact = direct_q_norm_sq(z, alpha)
    check(Q(alpha.numerator, 10**10) != alpha, "N5 old numerator should differ")
    rejected_old_norm = integer_q_norm(z, alpha.numerator) ** 2 < exact
    check(rejected_old_norm, "N5 old norm should not be an upper bound")
    negative += 1

    # N6: replay all seven superseded cells with the same trial data.
    rejected_cells = 0
    invalid_old_norms = 0
    for b0, r in SUPERSEDED_CELLS:
        margin, vectors = certify_pair_margin(0, 4, b0, r)
        check(margin is None or margin <= 0, f"N6 superseded cell still certifies at b0={b0}")
        rejected_cells += 1
        for vec in vectors:
            alpha = trial_alpha(vec)
            if integer_q_norm(vec, alpha.numerator) ** 2 < direct_q_norm_sq(vec, alpha):
                invalid_old_norms += 1
        shown = "none" if margin is None else fmt_q(margin, 7)
        print(f"  [INFO] Former (0, 4) cell b in [{b0 - r}, {b0 + r}]: corrected margin {shown}, not certified")
    check(rejected_cells == 7 and invalid_old_norms > 0, "N6 former cells")
    print(f"  [INFO] Former numerator gives an insufficient norm on {invalid_old_norms} of 14 branches in these cells")
    negative += 1

    # N7: superseded cell counts.
    old_total = 610
    old_fundamental = 297
    fundamental = len(groups[(0, 1, Q(0), Q(4))]) + len(groups[(0, 1, Q(4), Q(25))])
    check((total_cells, fundamental) != (old_total, old_fundamental), "N7 superseded counts")
    negative += 1

    # N8: superseded reported margins (former check_output.txt, nearest rounding).
    rejected_margins = 0
    for key, old_shown in SUPERSEDED_MARGINS.items():
        digits = 7 if key == (0, 1, "4", "25") else 6
        if key == "b0":
            continue
        ell, k, left, right = key
        actual = Q(fmt_lower(margins[key], digits))
        if actual != Q(old_shown):
            rejected_margins += 1
    check(rejected_margins > 0, "N8 superseded margins")
    print(f"  [INFO] {rejected_margins} of {len(SUPERSEDED_MARGINS) - 1} former interval margins differ from the corrected lower bounds")
    negative += 1

    return positive, negative


def main():
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must be run with assertions enabled (do not use -O).\n")
        sys.exit(2)

    print("=== PC-91216 Standalone Pure-Python Exact Rational Verifier ===")
    print("Mode: 100% int / fractions.Fraction (zero floats, zero third-party packages)")

    # 1. su(1,1) algebra
    c1 = verify_su11_algebra()
    print(f"[PASS] Section 1: su(1,1) Bargmann j=1 commutators & zero Casimir ({c1} exact integer checks)")

    # 2. 2nd-order perturbation algebra
    c2 = verify_perturbation_algebra()
    print(f"[PASS] Section 2: Exact 2nd-order perturbation E_j^(2) & c_m ({c2} exact rational checks)")

    # 3. N=4 finite-truncation negative control
    diff_c = verify_finite_truncation_reversal()
    print(f"[PASS] Section 3: Exact N=4 finite-truncation reversal S_1^(4)'(0) < S_2^(4)'(0) (exact Z[sqrt(57)] margin coeff = {diff_c} > 0)")

    # 4. Exact virial identity on certified eigenvectors
    c4 = verify_virial_on_certified_states()
    print(f"[PASS] Section 4: Exact rational virial identity on certified states ({c4} checks, rel err < 10^-8)")

    # 5a. High-frequency b = 0: all 25 pairs 0 <= ell <= 4, 1 <= k <= 5
    b0_min = None
    b0_count = 0
    margins = {}
    ACCEPTED_CELLS.clear()
    for ell in range(5):
        for k in range(1, 6):
            _, lo = cover_interval(ell, k, Q(0), Q(0))
            b0_count += 1
            if b0_min is None or lo < b0_min:
                b0_min = lo
    margins["b0"] = b0_min
    print(f"[PASS] Section 5a: High-frequency b=0 certified for all {b0_count} pairs (0<=ell<=4, 1<=k<=5), min margin >= {fmt_lower(b0_min, 6)}")

    # 5b. All 12 core pairs 0 <= ell <= 3, 1 <= k <= 3 on b in [0, 4] (0 < a <= 4)
    core_cells = 0
    print("[INFO] Section 5b: Certifying all 12 pairs (0<=ell<=3, 1<=k<=3) on b in [0, 4] (0 < a <= 4):")
    for ell in range(4):
        for k in range(1, 4):
            c, lo = cover_interval(ell, k, Q(0), Q(4))
            margins[(ell, k, "0", "4")] = lo
            core_cells += c
            print(f"  [PASS] (ell={ell}, k={k}) on b in [0, 4]: {c:3d} cells, min(S_k' - S_{{k+1}}') >= {fmt_lower(lo, 6)}")

    # 5c. Fundamental pair (0, 1) extended to b in [0, 25] (0 < a <= 10)
    ext_c, ext_lo = cover_interval(0, 1, Q(4), Q(25))
    margins[(0, 1, "4", "25")] = ext_lo
    print(f"[PASS] Section 5c: Fundamental pair (ell=0, k=1) extended on b in [4, 25] (full [0, 25], 0 < a <= 10): {ext_c} cells, min margin >= {fmt_lower(ext_lo, 7)}")

    # 5d. Additional higher-index pairs on b in [0, 2] (0 < a <= 2*sqrt(2))
    hi_pairs = [(0, 4), (0, 5), (4, 1), (4, 2), (5, 1)]
    hi_cells = 0
    for ell, k in hi_pairs:
        c, lo = cover_interval(ell, k, Q(0), Q(2))
        margins[(ell, k, "0", "2")] = lo
        hi_cells += c
        print(f"  [PASS] (ell={ell}, k={k}) on b in [0, 2]: {c:3d} cells, min(S_k' - S_{{k+1}}') >= {fmt_lower(lo, 6)}")

    # 6. Adversarial negative controls
    c6 = verify_negative_controls()
    print(f"[PASS] Section 6: Adversarial negative controls ({c6}/4 passed)")

    total_cells = b0_count + core_cells + ext_c + hi_cells

    # 7. Revision 2 regression checks
    p7, n7 = verify_revision_controls(total_cells, margins)
    old_b0 = Q(SUPERSEDED_MARGINS["b0"])
    if b0_min < old_b0:
        print(f"  [INFO] Former b=0 lower bound {SUPERSEDED_MARGINS['b0']} exceeds the corrected margin and is rejected")
    else:
        print(f"  [INFO] Former b=0 decimal is consistent, as a lower bound, with the corrected margin")
    print(f"[PASS] Section 7: Revision 2 checks ({p7}/{p7} positive checks, {n7}/{n7} negative controls)")
    print(f"[INFO] Cell counts: b=0 {b0_count}, core [0, 4] {core_cells}, fundamental [4, 25] {ext_c}, higher-index [0, 2] {hi_cells}")
    min_ell, min_k, _, _, min_a, min_b, min_all = min(ACCEPTED_CELLS, key=lambda c: c[6])
    print(f"[INFO] Global minimum margin >= {fmt_lower(min_all, 7)} at (ell={min_ell}, k={min_k}), b in [{min_a}, {min_b}]")
    print(f"=== ALL CHECKS PASSED (total certified cells = {total_cells}) ===")


if __name__ == "__main__":
    main()
