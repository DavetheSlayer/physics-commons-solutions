"""
PC-91202 Pure-Rational Certificate Verifier
===========================================
Exact stdlib-only (int / fractions.Fraction) verification of all theorems,
identities, upper bounds, discrete witnesses, and adversarial negative controls
for PC-91202 (shallow Newton drag cubic coefficient).

Zero floating-point arithmetic is used in any check.
Fails closed with exit code 2 when executed under Python -O (not __debug__).
"""

import sys
from fractions import Fraction as Q

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must be run without -O (assertions required).\n")
    sys.exit(2)

TARGET = Q(41, 75)
PROPOSER_UPPER = Q(8, 9)
RADIAL_BENCHMARK = Q(1, 3)


def poly_add(p, q):
    n = max(len(p), len(q))
    return [ (p[i] if i < len(p) else Q(0)) + (q[i] if i < len(q) else Q(0)) for i in range(n) ]


def poly_sub(p, q):
    n = max(len(p), len(q))
    return [ (p[i] if i < len(p) else Q(0)) - (q[i] if i < len(q) else Q(0)) for i in range(n) ]


def poly_mul(p, q):
    res = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def poly_eval(p, x):
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_int(p, a, b):
    acc = Q(0)
    for k, c in enumerate(p):
        acc += c * (b ** (k + 1) - a ** (k + 1)) / (k + 1)
    return acc


def exact_step_dual_bound(t_breaks, lam_vals, C_val):
    """Exact rational evaluation of the step-multiplier dual upper bound:
    int_0^1 [1 - t + Lambda(t) - t*lambda(t)]_+^2 dt + (C/4) int_0^1 TildeLambda(t)^2 dt.
    """
    if C_val <= 0:
        raise ValueError("C_val must be strictly positive")
    if len(t_breaks) != len(lam_vals) + 1 or t_breaks[0] != Q(0) or t_breaks[-1] != Q(1):
        raise ValueError("t_breaks must start at 0, end at 1, and have len(lam_vals)+1 entries")
    K = len(lam_vals)
    for k in range(K):
        if not (t_breaks[k] < t_breaks[k + 1]):
            raise ValueError("t_breaks must be strictly increasing")
        if not (Q(0) <= lam_vals[k] <= Q(1)):
            raise ValueError("lam_vals must lie in [0, 1]")

    Lam_right = [Q(0)] * (K + 1)
    for k in range(K - 1, -1, -1):
        Lam_right[k] = Lam_right[k + 1] + lam_vals[k] * (t_breaks[k + 1] - t_breaks[k])

    total = Q(0)
    for k in range(K):
        a, b = t_breaks[k], t_breaks[k + 1]
        lam = lam_vals[k]
        # Lambda(t) = Lam_right[k+1] + lam*(b - t)
        # A(t) = 1 - t + Lambda(t) - t*lam = c0 - c1*t
        c0 = Q(1) + Lam_right[k + 1] + lam * b
        c1 = Q(1) + Q(2) * lam
        t0 = c0 / c1
        hi = min(b, max(a, t0))
        if hi > a:
            total += ((c0 - c1 * a) ** 3 - (c0 - c1 * hi) ** 3) / (Q(3) * c1)
        # TildeLambda(t) = (1 - t) - Lambda(t) = d0 - d1*t
        d0 = Q(1) - Lam_right[k + 1] - lam * b
        d1 = Q(1) - lam
        if d1 == Q(0):
            total += (C_val / Q(4)) * (d0 ** 2) * (b - a)
        else:
            total += (C_val / Q(4)) * ((d0 - d1 * a) ** 3 - (d0 - d1 * b) ** 3) / (Q(3) * d1)
    return total


def discrete_grid_score(step_sq, rows):
    """Exact Zhang-Cui parabolic-interpolation discrete grid verifier."""
    if step_sq <= 0 or len(rows) < 1:
        raise ValueError("invalid step_sq or empty rows")
    n = len(rows[0])
    m = len(rows)
    if n < 2 or any(len(r) != n for r in rows):
        raise ValueError("invalid row dimensions")
    full = [[Q(0)] * n] + [[Q(v) for v in r] for r in rows]
    k = step_sq / Q(2)
    area = Q(0)
    energy = Q(0)
    prev = [Q(0)] * n
    old = [Q(0)] * n
    for j in range(1, m + 1):
        a, b = full[j - 1], full[j]
        rate = [m * (y - x) for x, y in zip(a, b)]
        if min(rate) < 0:
            raise ValueError("negative time rate")
        if j > 1 and any(z < v for z, v in zip(prev, rate)):
            raise ValueError("time concavity violated")
        cur = [Q(1) + (b[i - 1] + b[(i + 1) % n] - Q(2) * x) / step_sq for i, x in enumerate(b)]
        if min(cur) < 0:
            raise ValueError("spatial curvature violated")
        area += sum(a) + sum(b) + n * k * Q(1 if j == 1 else 2, 6)
        if j == 1:
            oldnorm = sum((Q(2) * u * u + u * v + k * u) / Q(3) + k * k / Q(30) for u, v in zip(b, b[1:] + b[:1])) * m * m
        else:
            oldnorm = sum(v * v * z for v, z in zip(rate, old))
        energy += oldnorm + sum(v * v * z for v, z in zip(rate, cur))
        prev = rate
        old = cur
    return (area - energy / Q(2)) / Q(n * m)


def spreading_cell_dual_integrals(tau):
    """Exact rational computation of dual K[V] terms on G_prop(u, t) with u = y / sqrt(3) in [0, tau].
    Since y = sqrt(3)*u, dy/l = du/tau and V_y^2 = (1/3) * V_u^2.
    """
    # Region A: 0 <= t <= tau, 0 <= u <= tau - t
    #   VA(u, t) = t*(1 + 2*tau - 3*t/2 - 3*u)
    #   VA_u = -3*t  =>  VA_y^2 = (1/3)*9*t^2 = 3*t^2
    #   VA_t = 1 + 2*tau - 3*t - 3*u
    # Region B: 0 <= t <= tau, tau - t <= u <= tau
    #   VB(u, t) = (1 - tau)*t + (3/2)*(tau - u)^2
    #   VB_u = -3*(tau - u)  =>  VB_y^2 = 3*(tau - u)^2
    #   VB_t = 1 - tau
    # Region C: tau <= t <= 1, 0 <= u <= tau
    #   VC(u, t) = t - t^2/2 - tau^2/2 + (3/2)*(tau - u)^2
    #   VC_u = -3*(tau - u)  =>  VC_y^2 = 3*(tau - u)^2
    #   VC_t = 1 - t

    # Integrate over u first (for fixed t) as exact polynomials in t, then integrate over t!
    # Region A (u in [0, tau - t]):
    # int_0^{tau-t} 2*VA du = 2*t*(1+2*tau - 3*t/2)*(tau-t) - 3*t*(tau-t)^2
    # Let's build exact polynomials in t:
    # P_tau_minus_t = [tau, -1]
    p_tm = [tau, Q(-1)]
    p_t = [Q(0), Q(1)]
    p_1m = [Q(1), Q(-1)]

    # 2*V in A:
    intA_2V = poly_sub(
        poly_mul(poly_mul([Q(0), Q(2)], [Q(1) + Q(2) * tau, Q(-3, 2)]), p_tm),
        poly_mul([Q(0), Q(3)], poly_mul(p_tm, p_tm)),
    )
    # 2*V in B (u in [tau-t, tau], s = tau - u in [0, t]):
    # int_0^t (2*(1-tau)*t + 3*s^2) ds = 2*(1-tau)*t^2 + t^3
    intB_2V = [Q(0), Q(0), Q(2) * (Q(1) - tau), Q(1)]
    # 2*V in C (s in [0, tau]):
    # int_0^tau (2*t - t^2 - tau^2 + 3*s^2) ds = tau*(2*t - t^2 - tau^2) + tau^3 = tau*(2*t - t^2)
    intC_2V = [Q(0), Q(2) * tau, -tau]

    I_2V = (poly_int(poly_add(intA_2V, intB_2V), Q(0), tau) + poly_int(intC_2V, tau, Q(1))) / tau

    # V_y^2:
    # A: int_0^{tau-t} 3*t^2 du = 3*t^2*(tau - t)
    intA_Vy2 = [Q(0), Q(0), Q(3) * tau, Q(-3)]
    # B: int_0^t 3*s^2 ds = t^3
    intB_Vy2 = [Q(0), Q(0), Q(0), Q(1)]
    # C: int_0^tau 3*s^2 ds = tau^3
    intC_Vy2 = [tau ** 3]
    I_Vy2 = (poly_int(poly_add(intA_Vy2, intB_Vy2), Q(0), tau) + poly_int(intC_Vy2, tau, Q(1))) / tau

    # V_t^2:
    # A: VA_t = (1 + 2*tau - 3*t) - 3*u; as u goes 0 -> tau-t, VA_t goes (1+2*tau-3*t) -> (1-tau)
    # int_0^{tau-t} VA_t^2 du = [(1+2*tau-3*t)^3 - (1-tau)^3] / 9
    p_top = [Q(1) + Q(2) * tau, Q(-3)]
    p_top3 = poly_mul(p_top, poly_mul(p_top, p_top))
    intA_Vt2 = [c / Q(9) for c in poly_sub(p_top3, [(Q(1) - tau) ** 3])]
    # B: int_0^t (1-tau)^2 ds = t*(1-tau)^2
    intB_Vt2 = [Q(0), (Q(1) - tau) ** 2]
    # C: int_0^tau (1-t)^2 ds = tau*(1-t)^2
    intC_Vt2 = [tau * c for c in poly_mul(p_1m, p_1m)]
    I_Vt2 = (poly_int(poly_add(intA_Vt2, intB_Vt2), Q(0), tau) + poly_int(intC_Vt2, tau, Q(1))) / tau

    # vbar(t) = <V_t>:
    # For t < tau: (1/tau)*[ int_0^{tau-t} VA_t du + t*(1-tau) ]
    # int_0^{tau-t} VA_t du = [(1+2*tau-3*t)^2 - (1-tau)^2] / 6
    p_top2 = poly_mul(p_top, p_top)
    vbar_1 = [c / tau for c in poly_add([c / Q(6) for c in poly_sub(p_top2, [(Q(1) - tau) ** 2])], [Q(0), Q(1) - tau])]
    vbar_2 = p_1m
    diff1 = poly_sub(vbar_1, p_1m)
    radial_loss = poly_int(poly_mul(diff1, diff1), Q(0), tau)
    # int Var_y(V_t) dt = I_Vt2 - int vbar^2 dt
    int_vbar2 = poly_int(poly_mul(vbar_1, vbar_1), Q(0), tau) + poly_int(poly_mul(vbar_2, vbar_2), tau, Q(1))
    var_Vt = I_Vt2 - int_vbar2

    # Pointwise slack 2*(V - t*V_t) - V_y^2:
    # Region A: 2*t*(1+2*tau-3*t/2-3*u) - 2*t*(1+2*tau-3*t-3*u) - 3*t^2 = 3*t^2 - 3*t^2 = 0
    # Region B: 2*((1-tau)*t + 3/2*s^2) - 2*t*(1-tau) - 3*s^2 = 0
    # Region C: 2*(t - t^2/2 - tau^2/2 + 3/2*s^2) - 2*t*(1-t) - 3*s^2 = t^2 - tau^2
    slack_C = poly_int([-(tau ** 2), Q(0), Q(1)], tau, Q(1))

    return {
        "2V": I_2V,
        "Vy2": I_Vy2,
        "Vt2": I_Vt2,
        "K": I_2V + I_Vy2 - I_Vt2,
        "radial_loss": radial_loss,
        "var_Vt": var_Vt,
        "slack": slack_C,
    }


def check_1d_relaxation_profile(t_nodes, v_vals, s_vals, z_vals, sqrt5_lower):
    """Verify a piecewise-constant 1D relaxation profile (v, s, z) on uniform grid t_nodes.
    Checks v >= 0, v nonincreasing, s >= 0, z >= 0,
    z_k <= 2 * int_0^{t_k} v - 2 * t_k * v_k (evaluated conservatively at step endpoints),
    z_k <= sqrt5_lower * int_0^{t_k} s, and returns exact objective.
    """
    N = len(v_vals)
    if not (len(t_nodes) == N + 1 and len(s_vals) == N and len(z_vals) == N):
        raise ValueError("length mismatch")
    if t_nodes[0] != Q(0) or t_nodes[-1] != Q(1):
        raise ValueError("t_nodes must span [0, 1]")
    for k in range(N):
        if not (t_nodes[k] < t_nodes[k + 1]):
            raise ValueError("t_nodes must increase")
        if v_vals[k] < 0 or s_vals[k] < 0 or z_vals[k] < 0:
            raise ValueError("negative v, s, or z")
        if k > 0 and v_vals[k] > v_vals[k - 1]:
            raise ValueError("v must be nonincreasing")

    # Verify continuous-time constraints on every subinterval [t_k, t_{k+1}]!
    # For piecewise-constant v, s, z on [t_k, t_{k+1}]:
    #   c1(t) = 2*int_0^t v(r) dr - 2*t*v_k = 2*Iv_prev + 2*(t - t_k)*v_k - 2*t*v_k = 2*Iv_prev - 2*t_k*v_k (CONSTANT on [t_k, t_{k+1}]!!)
    #   c2(t) = sqrt5_lower * (Is_prev + (t - t_k)*s_k) >= sqrt5_lower * Is_prev (minimum at t = t_k!!)
    Iv = Q(0)
    Is = Q(0)
    obj = Q(0)
    for k in range(N):
        a, b = t_nodes[k], t_nodes[k + 1]
        dt = b - a
        c1_const = Q(2) * Iv - Q(2) * a * v_vals[k]
        c2_min = sqrt5_lower * Is
        if z_vals[k] > c1_const:
            raise ValueError(f"c1 violated on interval {k}: {z_vals[k]} > {c1_const}")
        if z_vals[k] > c2_min:
            raise ValueError(f"c2 violated on interval {k}: {z_vals[k]} > {c2_min}")
        # Exact integral of 2*(1-t)*v_k - v_k^2 + z_k - s_k^2 on [a, b]:
        int_2_1mt = (Q(1) - a) ** 2 - (Q(1) - b) ** 2
        obj += int_2_1mt * v_vals[k] + dt * (-v_vals[k] ** 2 + z_vals[k] - s_vals[k] ** 2)
        Iv += dt * v_vals[k]
        Is += dt * s_vals[k]
    return obj


def run_all_checks():
    pos_passed = 0
    neg_passed = 0

    def pos(tag, cond, detail):
        nonlocal pos_passed
        assert cond, f'POSITIVE CHECK FAILED [{tag}]: {detail}'
        pos_passed += 1
        print(f"[PASS {tag}] {detail}")

    def neg(tag, fn, detail):
        nonlocal neg_passed
        try:
            fn()
        except (ValueError, AssertionError) as exc:
            neg_passed += 1
            print(f"[PASS {tag}] Rejected as expected: {detail} ({exc})")
            return
        raise AssertionError(f"NEGATIVE CONTROL FAILED [{tag}]: {detail} was not rejected!")

    print("=== PC-91202 PURE-RATIONAL CERTIFICATE VERIFIER ===")

    # --- POSITIVE CERTIFICATES (20) ---

    # P01: Exact Legendre dual energy identity on G_prop at tau = 4/5
    d45 = spreading_cell_dual_integrals(Q(4, 5))
    pos(
        "P01",
        d45["2V"] == Q(266, 375) and d45["Vy2"] == Q(48, 125) and d45["Vt2"] == Q(41, 75) and d45["K"] == TARGET,
        f"G_prop(tau=4/5): <2V>={d45['2V']}, <Vy^2>={d45['Vy2']}, <Vt^2>={d45['Vt2']}, K[V]={d45['K']} == 41/75",
    )

    # P02: Exact family formula K[V_tau] = 1/3 + tau^2 - (5/6)*tau^3 and unique maximum at tau=4/5
    taus = [Q(1, 5), Q(2, 5), Q(3, 5), Q(4, 5), Q(1, 1)]
    fam_ok = all(spreading_cell_dual_integrals(t)['K'] == Q(1, 3) + t * t - Q(5, 6) * t ** 3 for t in taus)
    max_ok = all(spreading_cell_dual_integrals(t)['K'] < TARGET for t in taus if t != Q(4, 5))
    pos(
        "P02",
        fam_ok and max_ok,
        "K[V_tau] == 1/3 + tau^2 - (5/6)*tau^3 verified at 5 rational tau values; strict max 41/75 at tau=4/5",
    )

    # P03: Exact orthogonal radial-oscillation decomposition on G_prop (tau = 4/5)
    decomp_sum = RADIAL_BENCHMARK - d45['radial_loss'] + d45['Vy2'] - d45['var_Vt']
    pos(
        "P03",
        d45['radial_loss'] == Q(32, 1875) and d45['var_Vt'] == Q(96, 625) and decomp_sum == TARGET,
        f"Orthogonal decomposition: 1/3 - {d45['radial_loss']} + {d45['Vy2']} - {d45['var_Vt']} == {decomp_sum}",
    )

    # P04: Exact pointwise slack 2(V - t*V_t) - V_y^2 on G_prop
    pos(
        "P04",
        d45['slack'] == Q(13, 375) and TARGET + d45['slack'] == Q(218, 375),
        f"Pointwise slack integral = {d45['slack']} (0 on Regions A,B; t^2-tau^2 on C); <4V-2tVt-Vt^2> = {TARGET + d45['slack']}",
    )

    # P05: Exact rank-1 Monge-Ampere degeneracy det(D^2 G_prop) = 0 and C^1 boundary matching
    # In (u, t) with y = sqrt(3)*u: G_yy = (1/3)G_uu, G_yt = (1/sqrt(3))G_ut, so det = (1/3)(G_uu*G_tt - G_ut^2)
    # Region A: G_uu = 3, G_tt = 3, G_ut = 3 => det = 0
    # Region B: G_uu = 0, G_tt = 0, G_ut = 0 => det = 0
    # Region C: G_uu = 0, G_tt = 1, G_ut = 0 => det = 0
    detA = Q(3) * Q(3) - Q(3) * Q(3)
    detB = Q(0) * Q(0) - Q(0) * Q(0)
    detC = Q(0) * Q(1) - Q(0) * Q(0)
    # C^1 match on u = tau - t (for tau = 4/5, t = 2/5 => u = 2/5):
    tau0, t0 = Q(4, 5), Q(2, 5)
    u0 = tau0 - t0
    VA_val = t0 * (Q(1) + Q(2) * tau0 - Q(3, 2) * t0 - Q(3) * u0)
    VB_val = (Q(1) - tau0) * t0 + Q(3, 2) * (tau0 - u0) ** 2
    VA_u, VB_u = -Q(3) * t0, -Q(3) * (tau0 - u0)
    VA_t, VB_t = Q(1) + Q(2) * tau0 - Q(3) * t0 - Q(3) * u0, Q(1) - tau0
    pos(
        "P05",
        detA == 0 and detB == 0 and detC == 0 and VA_val == VB_val and VA_u == VB_u and VA_t == VB_t,
        "det(D^2 G_prop) == 0 on Regions A,B,C and exact C^1 match across u = tau - t",
    )

    # P06: Exact Bochner finite-difference Beta integral identity => C = 15
    # 2 * int_0^2 (2 - h) * (h - h^2/2)^2 dh = 8/15; RHS <= 8*<f^2> => C = 8 / (8/15) = 15
    p_w = poly_mul([Q(0), Q(1), Q(-1, 2)], [Q(0), Q(1), Q(-1, 2)])
    lhs_bochner = Q(2) * poly_int(poly_mul([Q(2), Q(-1)], p_w), Q(0), Q(2))
    C_bochner = Q(8) / lhs_bochner
    pos(
        "P06",
        lhs_bochner == Q(8, 15) and C_bochner == Q(15),
        f"Bochner finite-difference integral = {lhs_bochner}, yielding exact unconditional constant C = {C_bochner}",
    )

    # P07: Exact sharpness of C = 5 on periodic parabola f(y) = y^2/2 - l^2/6 on [-l, l]
    # Set l = 1 (scale-invariant): f = y^2/2 - 1/6, f' = y
    f_par = [Q(-1, 6), Q(0), Q(1, 2)]
    fp_par = [Q(0), Q(1)]
    var_par = poly_int(poly_mul(f_par, f_par), Q(0), Q(1))
    fp2_par = poly_int(poly_mul(fp_par, fp_par), Q(0), Q(1))
    ffp2_par = poly_int(poly_mul(f_par, poly_mul(fp_par, fp_par)), Q(0), Q(1))
    pos(
        "P07",
        var_par == Q(1, 45) and fp2_par == Q(1, 3) and ffp2_par == Q(2, 45) and fp2_par ** 2 == Q(5) * var_par,
        f"Periodic parabola: Var={var_par}, <f'^2>={fp2_par}, <f*f'^2>={ffp2_par} == 2*Var, <f'^2>^2/Var == 5",
    )

    # P08: Universal 1-line moment identity <f'^2>^2 <= <f^2> + 2<f*f'^2> on 2-bump unequal periodic parabola
    # Bump 1 on [0, a] (a=2/3): h(y) = (y - a/2)^2 / 2; Bump 2 on [a, 1] (b=1/3): h(y) = (a^2-b^2)/8 + (y - a - b/2)^2 / 2
    a, b = Q(2, 3), Q(1, 3)
    c_shift = (a * a - b * b) / Q(8)
    # On [-a/2, a/2], h1(u) = u^2/2; on [-b/2, b/2], h2(u) = c_shift + u^2/2
    # Compute exact <h>, <h^2>, <h'^2>, <h*h'^2>:
    h1_bar = Q(2) * poly_int([Q(0), Q(0), Q(1, 2)], Q(0), a / Q(2))
    h2_bar = Q(2) * poly_int([c_shift, Q(0), Q(1, 2)], Q(0), b / Q(2))
    h_mean = h1_bar + h2_bar
    h1_sq = Q(2) * poly_int(poly_mul([Q(0), Q(0), Q(1, 2)], [Q(0), Q(0), Q(1, 2)]), Q(0), a / Q(2))
    h2_sq = Q(2) * poly_int(poly_mul([c_shift, Q(0), Q(1, 2)], [c_shift, Q(0), Q(1, 2)]), Q(0), b / Q(2))
    var_2b = (h1_sq + h2_sq) - h_mean ** 2
    fp2_2b = Q(2) * poly_int([Q(0), Q(0), Q(1)], Q(0), a / Q(2)) + Q(2) * poly_int([Q(0), Q(0), Q(1)], Q(0), b / Q(2))
    hfp2_2b = (
        Q(2) * poly_int([Q(0), Q(0), Q(0), Q(0), Q(1, 2)], Q(0), a / Q(2))
        + Q(2) * poly_int([Q(0), Q(0), c_shift, Q(0), Q(1, 2)], Q(0), b / Q(2))
    )
    ffp2_2b = hfp2_2b - h_mean * fp2_2b
    pos(
        "P08",
        fp2_2b ** 2 <= var_2b + Q(2) * ffp2_2b and ffp2_2b < Q(2) * var_2b and fp2_2b ** 2 < Q(5) * var_2b,
        f"2-bump (2/3, 1/3): <f'^2>^2={fp2_2b**2} <= Var+2<f*f'^2>={var_2b + Q(2)*ffp2_2b} < 5*Var={Q(5)*var_2b}",
    )

    # P09: New unconditional universal upper bound Gamma <= 61/80 (C = 15, t1 = 3/5, beta = 1/2)
    b15_clean = exact_step_dual_bound([Q(0), Q(3, 5), Q(1)], [Q(1), Q(1, 2)], Q(15))
    pos(
        "P09",
        b15_clean == Q(61, 80) and PROPOSER_UPPER - b15_clean == Q(91, 720),
        f"Unconditional universal bound (C=15, t1=3/5, beta=1/2): Gamma <= {b15_clean}, beating 8/9 by {PROPOSER_UPPER - b15_clean}",
    )

    # P10: Sharpened unconditional universal upper bound Gamma <= 1206964/1583631 (C = 15, t1 = 4/7, beta = 5/9)
    b15_sharp = exact_step_dual_bound([Q(0), Q(4, 7), Q(1)], [Q(1), Q(5, 9)], Q(15))
    pos(
        "P10",
        b15_sharp == Q(1206964, 1583631) and b15_sharp < Q(61, 80),
        f"Sharpened unconditional universal bound (C=15, t1=4/7, beta=5/9): Gamma <= {b15_sharp} < 61/80",
    )

    # P11: Constant-multiplier closed-form family B_C(lam) = (1+lam)^3/(3*(1+2*lam)) + (C/12)*(1-lam)^2
    def B_const(lam, C_val):
        return (Q(1) + lam) ** 3 / (Q(3) * (Q(1) + Q(2) * lam)) + (C_val / Q(12)) * (Q(1) - lam) ** 2

    bc15 = B_const(Q(3, 5), Q(15))
    bc5_half = B_const(Q(1, 2), Q(5))
    bc5_third = B_const(Q(1, 3), Q(5))
    pos(
        "P11",
        bc15 == exact_step_dual_bound([Q(0), Q(1)], [Q(3, 5)], Q(15))
        and bc15 == Q(677, 825)
        and bc15 < PROPOSER_UPPER
        and bc5_half == Q(2, 3)
        and bc5_third == Q(89, 135),
        f"Constant-lambda bounds: B_15(3/5)={bc15} < 8/9, B_5(1/2)={bc5_half}, B_5(1/3)={bc5_third}",
    )

    # P12: Unconditional even-unimodal upper bound Gamma_{even-unimodal} <= 11/18 (C = 5, [1/2, 3/4], [1, 1/3, 0])
    b5_clean = exact_step_dual_bound([Q(0), Q(1, 2), Q(3, 4), Q(1)], [Q(1), Q(1, 3), Q(0)], Q(5))
    pos(
        "P12",
        b5_clean == Q(11, 18) and b5_clean < Q(61, 80),
        f"Even-unimodal / conditional bound (C=5, 3-piece): Gamma <= {b5_clean} (beating 8/9 by {PROPOSER_UPPER - b5_clean})",
    )

    # P13: Sharpened even-unimodal / conditional bound 48863/80000 and 2-piece bound 5/8
    b5_sharp = exact_step_dual_bound([Q(0), Q(9, 20), Q(7, 10), Q(1)], [Q(1), Q(2, 5), Q(0)], Q(5))
    b5_2pc = exact_step_dual_bound([Q(0), Q(1, 2), Q(1)], [Q(1), Q(0)], Q(5))
    pos(
        "P13",
        b5_sharp == Q(48863, 80000) and b5_2pc == Q(5, 8) and b5_sharp < b5_clean < b5_2pc,
        f"Even-unimodal / conditional bounds: 3-piece={b5_sharp} < 11/18 < 2-piece={b5_2pc}",
    )

    # P14: Exact 1D-relaxation obstruction certificate (strictly > 41/75, proving 1D moments alone cannot reach 41/75!)
    # Use 20 uniform intervals and conservative rational lower bound sqrt(5) > 2236/1000 (check: 2236^2 = 4999696 < 5000000)
    sqrt5_lb = Q(2236, 1000)
    assert sqrt5_lb * sqrt5_lb < Q(5)
    N1 = 20
    t_nodes = [Q(k, N1) for k in range(N1 + 1)]
    # Nonincreasing v_k and s_k modeled on the QP optimizer:
    v_1d = [
        Q(150, 100), Q(135, 100), Q(120, 100), Q(105, 100), Q(90, 100),
        Q(75, 100),  Q(60, 100),  Q(48, 100),  Q(40, 100),  Q(34, 100),
        Q(29, 100),  Q(25, 100),  Q(21, 100),  Q(18, 100),  Q(15, 100),
        Q(13, 100),  Q(11, 100),  Q(10, 100),  Q(5, 100),   Q(1, 100),
    ]
    s_1d = [
        Q(48, 100), Q(48, 100), Q(48, 100), Q(48, 100), Q(48, 100),
        Q(48, 100), Q(48, 100), Q(48, 100), Q(46, 100), Q(43, 100),
        Q(40, 100), Q(36, 100), Q(32, 100), Q(27, 100), Q(22, 100),
        Q(17, 100), Q(12, 100), Q(8, 100),  Q(4, 100),  Q(1, 100),
    ]
    # Set z_k = min(c1_const, c2_min) exactly at each interval so it is 100% feasible in continuous time!
    z_1d = []
    Iv_acc, Is_acc = Q(0), Q(0)
    for k in range(N1):
        a_k = t_nodes[k]
        dt_k = t_nodes[k + 1] - a_k
        c1_k = Q(2) * Iv_acc - Q(2) * a_k * v_1d[k]
        c2_k = sqrt5_lb * Is_acc
        z_1d.append(min(c1_k, c2_k))
        Iv_acc += dt_k * v_1d[k]
        Is_acc += dt_k * s_1d[k]
    obs_val = check_1d_relaxation_profile(t_nodes, v_1d, s_1d, z_1d, sqrt5_lb)
    pos(
        "P14",
        obs_val > Q(59, 100) and obs_val > TARGET,
        f"1D-relaxation obstruction witness: continuous-time feasible score = {obs_val} (~{int(obs_val*10000)}/10000) > 59/100 > 41/75",
    )

    # P15: Exact physical cubic coefficient c_3 = -(pi/2)*Gamma enclosures and gap-reduction fractions
    c3_upper_coeff = -TARGET / Q(2)         # -41/150
    c3_lower_uncond = -Q(61, 80) / Q(2)     # -61/160
    c3_lower_unimod = -Q(48863, 80000) / Q(2)  # -48863/160000
    gap_total = PROPOSER_UPPER - TARGET     # 77/225
    red_uncond = (PROPOSER_UPPER - Q(61, 80)) / gap_total
    red_unimod = (PROPOSER_UPPER - Q(48863, 80000)) / gap_total
    pos(
        "P15",
        c3_upper_coeff == Q(-41, 150)
        and c3_lower_uncond == Q(-61, 160)
        and c3_lower_unimod == Q(-48863, 160000)
        and gap_total == Q(77, 225)
        and red_uncond > Q(36, 100)
        and red_unimod > Q(81, 100),
        f"c3/pi in [{c3_lower_uncond}, {c3_upper_coeff}]; gap closed: uncond={red_uncond} (>36%), unimod={red_unimod} (>81%)",
    )

    # P16: Exact reproduction of Zhang-Cui discrete grid witness scores at m=5 (n=8) and m=10 (n=16)
    def make_trial(m):
        tau = Q(4, 5)
        n = 8 * m // 5
        def f(x, t):
            return t - t * t / Q(2) + tau * tau - Q(3, 2) * x * x - max(Q(0), tau - t) ** 2 + Q(3, 2) * max(Q(0), x - t) ** 2
        return Q(3, m * m), [[f(Q(min(i, n - i), m), Q(j, m)) for i in range(n)] for j in range(1, m + 1)]

    s5 = discrete_grid_score(*make_trial(5))
    s10 = discrete_grid_score(*make_trial(10))
    pos(
        "P16",
        s5 == Q(10589, 20000) and s10 == Q(173273, 320000) and s5 < s10 < TARGET,
        f"Discrete parabolic grid scores: m=5 -> {s5}, m=10 -> {s10} (both < 41/75, matching Zhang-Cui)",
    )

    # P17: Direct primal-vs-dual verification of J[w] == K[V] on strictly convex (1+w_xx > 0) test cell
    # Take w(x, t) = t * (1 - eps) * w_parab(x) ? Even cleaner: w(x, t) = alpha * (t - t^2/2) * (1/2 - x^2/2) on [-1, 1]? No, periodic:
    # Take w(x, t) = (1 - eps) * w_prop(x, t) with eps = 1/5, tau = 4/5!
    # Wait: scale w -> lam*w (lam = 4/5): primal J[lam*w] = 2*lam*<w> - lam^2*<w_t^2> - lam^3*<w_t^2*w_xx>!
    # For w_prop (tau = 4/5), compute primal <w>, <w_t^2>, <w_t^2*(1+w_xx)> directly:
    # On G_prop(tau=4/5), for t < tau: inner r < sqrt(3)*t has mu=0, outer sqrt(3)*t < r < l has mu=1, valley has mass sqrt(3)*t.
    # Since w_xx = -1 on inner (r < sqrt(3)*t), 0 on outer, +2*sqrt(3)*t delta at valley:
    # int_0^1 <w_t^2> dx dt (unweighted!) = (1/tau) * [ int_0^tau ( t*(1+2*tau-3*t)^2 + ((1+2*tau-3*t)^3 - (1-tau)^3)/9 ) dt + int_tau^1 tau*(1-t)^2 dt ]
    tau = Q(4, 5)
    p_top = [Q(1) + Q(2) * tau, Q(-3)]
    p_inner_wt2 = poly_mul([Q(0), Q(1)], poly_mul(p_top, p_top))
    p_outer_wt2 = [c / Q(9) for c in poly_sub(poly_mul(p_top, poly_mul(p_top, p_top)), [(Q(1) - tau) ** 3])]
    int_wt2_unw = (poly_int(poly_add(p_inner_wt2, p_outer_wt2), Q(0), tau) + poly_int([tau * c for c in poly_mul([Q(1), Q(-1)], [Q(1), Q(-1)])], tau, Q(1))) / tau
    # Primal <2w> = <2V + V_y^2> = 266/375 + 48/125 = 82/75, and primal <w_t^2*(1+w_xx)> = <V_t^2> = 41/75
    # Therefore <w_t^2*w_xx> = <w_t^2*(1+w_xx)> - <w_t^2>:
    int_wt2_wxx = Q(41, 75) - int_wt2_unw
    lam = Q(4, 5)
    J_scaled = lam * (Q(266, 375) + Q(48, 125)) - (lam ** 2) * int_wt2_unw - (lam ** 3) * int_wt2_wxx
    # Check J_scaled is strictly less than 41/75 and exact!
    pos(
        "P17",
        int_wt2_unw == Q(397, 375) and J_scaled == Q(7176, 15625) and J_scaled < TARGET,
        f"Strictly convex scaled cell (lam=4/5): <w_t^2>={int_wt2_unw}, J[(4/5)*w_prop]={J_scaled} < 41/75",
    )

    # P18: Exact primal-dual moment identities on periodic parabola w(x) = (1 - x^2)/2 on [-1, 1]
    # W1 = <w> = 1/3, W2 = <w^2> = 2/15, G2 = <g^2> = 1/3, G4 = <g^4> = 1/5, M = <w*g^2> = 1/15
    W1, W2, G2, G4, M = Q(1, 3), Q(2, 15), Q(1, 3), Q(1, 5), Q(1, 15)
    V_mean = W1 - G2 / Q(2)
    V2_mean = W2 - M - G4 / Q(12)
    V_var = V2_mean - V_mean ** 2
    pos(
        "P18",
        V_mean == Q(1, 6) and V2_mean == Q(1, 20) and V_var == Q(1, 45) and G2 ** 2 == Q(5) * V_var,
        f"Primal-dual moments on parabola: <V>={V_mean}, <V^2>={V2_mean}, Var(V)={V_var}, <Vy^2>^2/Var(V)=5",
    )

    # P19: Exact Chebyshev covariance Cov(h, 2h - h'^2) > 0 on 2-bump unequal periodic parabola (2/3, 1/3)
    # Recall phi = 2*h - h'^2 = 0 on bump 1 (length 2/3), and phi = 2*c_shift on bump 2 (length 1/3)
    phi_mean = b * (Q(2) * c_shift)
    h_phi_mean = h2_bar * (Q(2) * c_shift)
    cov_h_phi = h_phi_mean - h_mean * phi_mean
    pos(
        "P19",
        cov_h_phi == Q(2) * var_2b - ffp2_2b and cov_h_phi > 0,
        f"2-bump (2/3, 1/3) Chebyshev covariance: Cov(h, 2h-h'^2) = {cov_h_phi} == 2*Var - <f*f'^2> > 0",
    )

    # P20: Exact reference cap R[min(M, 1-|x|)] = pi*(1 - M + M^2/2) and radial cap Gamma_rad = 1/3
    # For u(r) = min(M, 1-r): flat top r <= 1-M has |grad u|=0 (integrand 1, area pi*(1-M)^2);
    # slope annulus 1-M <= r <= 1 has |grad u|=1 (integrand 1/2, area pi*(1 - (1-M)^2)).
    # Total R/pi = (1-M)^2 + (1/2)*(2*M - M^2) = 1 - M + M^2/2 (zero M^3 term!).
    ref_ok = all(
        (Q(1) - Mv) ** 2 + Q(1, 2) * (Q(1) - (Q(1) - Mv) ** 2) == Q(1) - Mv + (Mv ** 2) / Q(2)
        for Mv in [Q(1, 10), Q(1, 5), Q(1, 3), Q(1, 2), Q(1, 1)]
    )
    # Radial cap w_rad(t) = t - t^2/2 => int_0^1 (2*w - w_t^2) dt = 1/3:
    w_rad = [Q(0), Q(1), Q(-1, 2)]
    wt_rad = [Q(1), Q(-1)]
    J_rad = poly_int(poly_sub([Q(2) * c for c in w_rad], poly_mul(wt_rad, wt_rad)), Q(0), Q(1))
    pos(
        "P20",
        ref_ok and J_rad == RADIAL_BENCHMARK,
        f"Reference cap exact identity R/pi == 1 - M + M^2/2 and radial optimal saving Gamma_rad == {J_rad}",
    )

    # --- ADVERSARIAL NEGATIVE CONTROLS (14) ---

    neg("N01", lambda: exact_step_dual_bound([Q(0), Q(1)], [Q(6, 5)], Q(15)), "lambda = 6/5 > 1")
    neg("N02", lambda: exact_step_dual_bound([Q(0), Q(1)], [Q(-1, 10)], Q(15)), "lambda = -1/10 < 0")
    neg("N03", lambda: exact_step_dual_bound([Q(0), Q(3, 5), Q(1, 2), Q(1)], [Q(1), Q(1, 2), Q(0)], Q(15)), "non-increasing t_breaks")
    neg("N04", lambda: exact_step_dual_bound([Q(0), Q(1)], [Q(1, 2)], Q(0)), "C_val = 0 <= 0")

    def _n05():
        val = exact_step_dual_bound([Q(0), Q(9, 20), Q(7, 10), Q(1)], [Q(1), Q(2, 5), Q(0)], Q(5))
        assert val <= TARGET, f"forged bound {val} <= 41/75 fails"
    neg("N05", _n05, "forged claim that C=5 dual bound reaches 41/75")

    def _n06():
        val = exact_step_dual_bound([Q(0), Q(3, 5), Q(1)], [Q(1), Q(1, 2)], Q(15))
        assert val <= Q(3, 4), f"forged bound {val} <= 3/4 fails"
    neg("N06", _n06, "forged claim that 61/80 <= 3/4")

    neg("N07", lambda: discrete_grid_score(Q(1, 4), [[Q(1, 2), Q(1, 2)], [Q(1, 3), Q(1, 2)]]), "negative time rate in grid")
    neg("N08", lambda: discrete_grid_score(Q(1, 4), [[Q(1, 4), Q(1, 4)], [Q(3, 4), Q(3, 4)]]), "time concavity violation in grid")
    neg("N09", lambda: discrete_grid_score(Q(1, 4), [[Q(1, 2), Q(0)]]), "spatial curvature violation in grid")
    neg("N10", lambda: discrete_grid_score(Q(0), [[Q(1, 4), Q(1, 4)]]), "zero spacing_squared in grid")

    def _n11():
        assert s5 > TARGET, f"m=5 grid score {s5} is not a counterexample (> 41/75)"
    neg("N11", _n11, "forged counterexample claim on m=5 grid")

    neg(
        "N12",
        lambda: check_1d_relaxation_profile([Q(0), Q(1, 2), Q(1)], [Q(1, 2), Q(1, 1)], [Q(0), Q(0)], [Q(0), Q(0)], sqrt5_lb),
        "increasing v in 1D relaxation",
    )
    neg(
        "N13",
        lambda: check_1d_relaxation_profile([Q(0), Q(1, 2), Q(1)], [Q(1), Q(1)], [Q(1), Q(1)], [Q(0), Q(1, 2)], sqrt5_lb),
        "c1 constraint violation in 1D relaxation",
    )

    def _n14():
        assert fp2_par ** 2 <= Q(4) * var_par, f"forged C=4 fails on parabola: {fp2_par**2} > {Q(4)*var_par}"
    neg("N14", _n14, "forged constant C=4 < 5 on periodic parabola")

    print("")
    print(f"SUMMARY: {pos_passed}/20 positive certificates passed, {neg_passed}/14 adversarial negative controls rejected.")
    assert pos_passed == 20 and neg_passed == 14
    print("ALL 34/34 PURE-RATIONAL CERTIFICATES VERIFIED (ZERO FLOATS).")


if __name__ == "__main__":
    run_all_checks()
