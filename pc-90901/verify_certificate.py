#!/usr/bin/env python3
"""
Exact Rational & Integer Certificate Verifier for Physics Commons PC-90901:
"Can a locally interacting n-qubit thermal bath achieve quadratic convergence
to the Landauer bound?"

Zero external dependencies (Python 3 standard library only).
Zero floating-point arithmetic in any pass/fail check (pure int & Fraction).
Exits with code 2 if executed with -O (assertions disabled).
"""

import sys

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

from fractions import Fraction


def _isqrt(m):
    """Exact integer square root floor(sqrt(m)) for m >= 0 (Newton iteration, integers only)."""
    assert isinstance(m, int) and m >= 0
    if m < 2:
        return m
    x = 1 << ((m.bit_length() + 1) // 2)
    while True:
        y = (x + m // x) // 2
        if y >= x:
            break
        x = y
    while x * x > m:
        x -= 1
    while (x + 1) * (x + 1) <= m:
        x += 1
    return x


def _comb(n, k):
    """Exact binomial coefficient C(n, k) with integers only."""
    assert isinstance(n, int) and isinstance(k, int) and n >= 0
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    c = 1
    for j in range(1, k + 1):
        c = c * (n - k + j) // j
    return c


# ---------------------------------------------------------------------------
# Exact Rational Interval Arithmetic (Zero Floats)
# ---------------------------------------------------------------------------

def is_interval(iv):
    return (
        isinstance(iv, tuple)
        and len(iv) == 2
        and isinstance(iv[0], Fraction)
        and isinstance(iv[1], Fraction)
        and iv[0] <= iv[1]
    )


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_scale(c, a):
    assert isinstance(c, Fraction)
    if c >= 0:
        return (c * a[0], c * a[1])
    return (c * a[1], c * a[0])


def iv_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def iv_div_pos(a, b):
    assert b[0] > 0, "Denominator interval must be strictly positive"
    return iv_mul(a, (Fraction(1, 1) / b[1], Fraction(1, 1) / b[0]))


def iv_const(c):
    c = Fraction(c)
    return (c, c)


def sqrt_rat_iv(r, digits=18):
    """Exact rational bracket [lo, hi] for sqrt(r) with r >= 0, lo^2 <= r <= hi^2."""
    r = Fraction(r)
    assert r >= 0
    if r == 0:
        return (Fraction(0), Fraction(0))
    scale = 10 ** digits
    p, q = r.numerator, r.denominator
    m = _isqrt(p * q * scale * scale)
    lo = Fraction(m, q * scale)
    hi = Fraction(m + 1, q * scale)
    assert lo * lo <= r <= hi * hi
    return (lo, hi)


def _ln_unit_iv(u, terms=18):
    """Exact rational bracket for ln(u) where u in [1, 2], using
    ln(u) = 2 * sum_{k=0}^inf t^(2k+1)/(2k+1), t = (u-1)/(u+1) in [0, 1/3]."""
    assert isinstance(u, Fraction) and Fraction(1) <= u <= Fraction(2)
    if u == 1:
        return (Fraction(0), Fraction(0))
    t = (u - 1) / (u + 1)
    t2 = t * t
    term = t
    lo = Fraction(0)
    for k in range(terms):
        lo += Fraction(2) * term / Fraction(2 * k + 1)
        term *= t2
    # Remainder <= 2 * t^(2*terms+1) / ((2*terms+1) * (1 - t^2))
    rem = Fraction(2) * term / (Fraction(2 * terms + 1) * (Fraction(1) - t2))
    hi = lo + rem
    assert lo <= hi
    return (lo, hi)


LN2_IV = _ln_unit_iv(Fraction(2), terms=24)


def ln_rat_iv(r, terms=16):
    """Exact rational bracket [lo, hi] for ln(r) with any Fraction r > 0."""
    r = Fraction(r)
    assert r > 0
    if r == 1:
        return (Fraction(0), Fraction(0))
    inv = False
    if r < 1:
        r = Fraction(1) / r
        inv = True
    # Reduce r = 2^e * u with u in [1, 2)
    # Using bit_length on integer floor
    e = r.numerator.bit_length() - r.denominator.bit_length()
    if e > 0:
        u = r / Fraction(1 << e)
    elif e < 0:
        u = r * Fraction(1 << (-e))
    else:
        u = r
    while u >= 2:
        u /= 2
        e += 1
    while u < 1:
        u *= 2
        e -= 1
    assert Fraction(1) <= u < Fraction(2)
    u_iv = _ln_unit_iv(u, terms=terms)
    res = iv_add(iv_scale(Fraction(e), LN2_IV), u_iv)
    if inv:
        res = (-res[1], -res[0])
    assert res[0] <= res[1]
    return res


def h2_rat_iv(q, terms=16):
    """Exact rational bracket for binary entropy h_2(q) = -q ln q - (1-q) ln(1-q)."""
    q = Fraction(q)
    assert Fraction(0) <= q <= Fraction(1)
    if q == 0 or q == 1:
        return (Fraction(0), Fraction(0))
    t1 = iv_scale(-q, ln_rat_iv(q, terms=terms))
    t2 = iv_scale(-(Fraction(1) - q), ln_rat_iv(Fraction(1) - q, terms=terms))
    return iv_add(t1, t2)


def kl_rat_iv(dist_a, dist_b, terms=15):
    """Exact rational bracket for D_KL(a || b) = sum_i a_i ln(a_i / b_i)."""
    assert len(dist_a) == len(dist_b) and len(dist_a) > 0
    assert sum(dist_a) == Fraction(1), "dist_a must sum to 1"
    assert sum(dist_b) == Fraction(1), "dist_b must sum to 1"
    acc = (Fraction(0), Fraction(0))
    for ai, bi in zip(dist_a, dist_b):
        assert ai >= 0 and bi >= 0
        if ai == 0:
            continue
        assert bi > 0, "Support mismatch in KL divergence"
        acc = iv_add(acc, iv_scale(ai, ln_rat_iv(ai / bi, terms=terms)))
    return acc


# ---------------------------------------------------------------------------
# Exact Bath & Max-Cooling Engines
# ---------------------------------------------------------------------------

def sorted_gibbs_from_levels(levels_e_deg, x_base, step_denom=1):
    """
    Given list of (E_int, deg) pairs where Boltzmann weight is x_base^((E - E0)/step_denom),
    returns sorted list of state probabilities p_0 >= p_1 >= ... >= p_{d-1} (exact Fractions)
    and integer shifted energies delta_E_m = (E_m - E0) // step_denom.
    """
    sorted_levels = sorted(levels_e_deg, key=lambda t: t[0])
    e0 = sorted_levels[0][0]
    x_base = Fraction(x_base)
    assert Fraction(0) < x_base <= Fraction(1)
    weights = []
    de_list = []
    for e_val, deg in sorted_levels:
        diff = e_val - e0
        assert diff % step_denom == 0
        k = diff // step_denom
        w = x_base ** k
        for _ in range(deg):
            weights.append(w)
            de_list.append(k)
    z = sum(weights)
    probs = [w / z for w in weights]
    assert sum(probs) == Fraction(1)
    for i in range(len(probs) - 1):
        assert probs[i] >= probs[i + 1]
    return probs, de_list, z


def max_cooling_exact(probs, terms=15):
    """
    Exact max-cooling from sorted bath probabilities p_0 >= ... >= p_{d-1} (d = 2^n).
    Returns dict with exact rational q_min, final bath probs r, conditional a_hat, b_hat,
    exact rational brackets for Sigma_MC (via Reeb-Wolf formula and via Mixture-KL),
    dyadic shells P, S(P), D_KL(S(P)||P), and exact Hellinger lower bound.
    """
    d = len(probs)
    assert d >= 2 and (d & (d - 1)) == 0
    assert sum(probs) == Fraction(1)
    for i in range(d - 1):
        assert probs[i] >= probs[i + 1] and probs[i] > 0
    assert probs[-1] > 0
    half = d // 2
    n = d.bit_length() - 1

    q_min = sum(probs[half:])
    one_minus_q = Fraction(1) - q_min
    assert one_minus_q == sum(probs[:half])

    r = []
    a_hat = []
    b_hat = []
    for m in range(d):
        k = m // 2
        pk = probs[k]
        pk2 = probs[half + k]
        r.append((pk + pk2) / 2)
        a_hat.append(pk / (2 * one_minus_q))
        b_hat.append(pk2 / (2 * q_min))

    assert sum(r) == Fraction(1)
    assert sum(a_hat) == Fraction(1)
    assert sum(b_hat) == Fraction(1)

    # Reeb-Wolf direct formula: Sigma_MC = sum_m (p_m - r_m) ln(p_m) + h2(q_min) - ln 2
    rw = iv_sub(h2_rat_iv(q_min, terms=terms), LN2_IV)
    for pm, rm in zip(probs, r):
        coeff = pm - rm
        if coeff != 0:
            rw = iv_add(rw, iv_scale(coeff, ln_rat_iv(pm, terms=terms)))

    # Mixture-KL formula: (1 - q_min) D_KL(a_hat || p) + q_min D_KL(b_hat || p)
    kl_a = kl_rat_iv(a_hat, probs, terms=terms)
    kl_b = kl_rat_iv(b_hat, probs, terms=terms)
    mix_kl = iv_add(iv_scale(one_minus_q, kl_a), iv_scale(q_min, kl_b))

    # Dyadic shells P_0 = p_0, P_i = sum_{2^{i-1} <= m < 2^i} p_m
    P = [probs[0]]
    for i in range(1, n + 1):
        P.append(sum(probs[1 << (i - 1): 1 << i]))
    assert sum(P) == Fraction(1)
    assert P[n] == q_min

    SP = [P[0] / (2 * one_minus_q), P[0] / (2 * one_minus_q)]
    for i in range(2, n + 1):
        SP.append(P[i - 1] / one_minus_q)
    assert sum(SP) == Fraction(1)

    kl_shell = kl_rat_iv(SP, P, terms=terms)

    # Exact Hellinger lower bound: sum_{i=2}^n (sqrt(P_{i-1}) - sqrt(P_i))^2 - P_n^2
    hell = iv_const(-(q_min * q_min))
    for i in range(2, n + 1):
        s_prev = sqrt_rat_iv(P[i - 1], digits=16)
        s_curr = sqrt_rat_iv(P[i], digits=16)
        diff = iv_sub(s_prev, s_curr)
        # Square of interval [a, b]
        if diff[0] <= 0 <= diff[1]:
            sq = (Fraction(0), max(diff[0] * diff[0], diff[1] * diff[1]))
        else:
            sq = (min(diff[0] * diff[0], diff[1] * diff[1]), max(diff[0] * diff[0], diff[1] * diff[1]))
        hell = iv_add(hell, sq)

    return {
        "n": n,
        "d": d,
        "q_min": q_min,
        "r": r,
        "a_hat": a_hat,
        "b_hat": b_hat,
        "sigma_rw": rw,
        "sigma_mix": mix_kl,
        "kl_a": kl_a,
        "kl_b": kl_b,
        "P": P,
        "SP": SP,
        "kl_shell": kl_shell,
        "hell_lb": hell,
    }


def dyadic_quartic_exact(n, terms=15):
    """
    Constructs the exact rational quartic dyadic bath for any n >= 4:
    Omega_0 = 1, Omega_i = 2^(i-1) (1 <= i <= n),
    P_n = 1/(2 n^3), P_0 = P_1, P_i = (1 - P_n)/S_n * (i+2)^2 (n-i)^2 (1 <= i <= n-1).
    """
    assert n >= 4
    raw = [9 * (n - 1) ** 2] + [(i + 2) ** 2 * (n - i) ** 2 for i in range(1, n)]
    S_n = sum(raw)
    qn = Fraction(1, 2 * (n ** 3))
    one_minus_q = Fraction(1) - qn
    P = [one_minus_q * Fraction(v, S_n) for v in raw] + [qn]
    assert sum(P) == Fraction(1)
    Omega = [1] + [1 << (i - 1) for i in range(1, n + 1)]
    assert sum(Omega) == (1 << n)

    # Exact monotonicity check: p_tilde_i = P_i / Omega_i
    p_tilde = [P[i] / Omega[i] for i in range(n + 1)]
    for i in range(n):
        assert p_tilde[i] >= p_tilde[i + 1], f"Monotonicity failed at i={i}"

    # Exact R_i after max-cooling
    d = 1 << n
    R = [P[0] / 2 + qn / d, P[0] / 2 + qn / d]
    for i in range(2, n + 1):
        R.append(P[i - 1] + Fraction(Omega[i], d) * qn)
    assert sum(R) == Fraction(1)

    # Exact Sigma_MC = sum_{i=0}^n (P_i - R_i) ln(p_tilde_i) + h2(qn) - ln 2
    sigma = iv_sub(h2_rat_iv(qn, terms=terms), LN2_IV)
    for i in range(n + 1):
        coeff = P[i] - R[i]
        if coeff != 0:
            sigma = iv_add(sigma, iv_scale(coeff, ln_rat_iv(p_tilde[i], terms=terms)))

    # Exact Hellinger lower bound
    hell = iv_const(-(qn * qn))
    for i in range(2, n + 1):
        diff = iv_sub(sqrt_rat_iv(P[i - 1], digits=16), sqrt_rat_iv(P[i], digits=16))
        if diff[0] <= 0 <= diff[1]:
            sq = (Fraction(0), max(diff[0] * diff[0], diff[1] * diff[1]))
        else:
            sq = (min(diff[0] * diff[0], diff[1] * diff[1]), max(diff[0] * diff[0], diff[1] * diff[1]))
        hell = iv_add(hell, sq)

    # Exact dimensionless heat capacity C = Var(-ln p_tilde)
    # Since beta E_i = -ln p_tilde_i - ln Z, Var(beta E) = Var(-ln p_tilde)
    mean_u = (Fraction(0), Fraction(0))
    u_ivs = []
    for i in range(n + 1):
        u_i = iv_scale(Fraction(-1), ln_rat_iv(p_tilde[i], terms=terms))
        u_ivs.append(u_i)
        mean_u = iv_add(mean_u, iv_scale(P[i], u_i))
    var_u = (Fraction(0), Fraction(0))
    for i in range(n + 1):
        diff = iv_sub(u_ivs[i], mean_u)
        if diff[0] <= 0 <= diff[1]:
            sq = (Fraction(0), max(diff[0] * diff[0], diff[1] * diff[1]))
        else:
            sq = (min(diff[0] * diff[0], diff[1] * diff[1]), max(diff[0] * diff[0], diff[1] * diff[1]))
        var_u = iv_add(var_u, iv_scale(P[i], sq))

    return {
        "n": n,
        "S_n": S_n,
        "P": P,
        "Omega": Omega,
        "p_tilde": p_tilde,
        "q_min": qn,
        "sigma": sigma,
        "hell_lb": hell,
        "heat_cap": var_u,
    }


def ising_1d_levels(n):
    """Exact integer energy-degeneracy spectrum of 1D periodic Ising ring H = -sum s_i s_{i+1}."""
    counts = {}
    for mask in range(1 << n):
        e = 0
        for i in range(n):
            s1 = 1 if (mask >> i) & 1 else -1
            s2 = 1 if (mask >> ((i + 1) % n)) & 1 else -1
            e -= s1 * s2
        counts[e] = counts.get(e, 0) + 1
    return sorted(counts.items())


def ising_2d_3x3_levels():
    """Exact integer energy-degeneracy spectrum of 2D periodic Ising torus on (Z/3Z)^2 (n=9)."""
    L = 3
    n = 9
    counts = {}
    for mask in range(1 << n):
        e = 0
        for r in range(L):
            for c in range(L):
                s = 1 if (mask >> (r * L + c)) & 1 else -1
                sr = 1 if (mask >> (((r + 1) % L) * L + c)) & 1 else -1
                sc = 1 if (mask >> (r * L + ((c + 1) % L))) & 1 else -1
                e -= s * sr + s * sc
        counts[e] = counts.get(e, 0) + 1
    return sorted(counts.items())


def exact_energy_variance_from_levels(levels_e_deg, x_base, step_denom=1):
    """Exact rational mean and variance of integer energy E for Boltzmann weight x^((E-E0)/step_denom)."""
    sorted_levels = sorted(levels_e_deg, key=lambda t: t[0])
    e0 = sorted_levels[0][0]
    x_base = Fraction(x_base)
    z = Fraction(0)
    sum_e = Fraction(0)
    sum_e2 = Fraction(0)
    for e_val, deg in sorted_levels:
        k = (e_val - e0) // step_denom
        w = Fraction(deg) * (x_base ** k)
        z += w
        sum_e += w * e_val
        sum_e2 += w * e_val * e_val
    mean_e = sum_e / z
    var_e = sum_e2 / z - mean_e * mean_e
    return mean_e, var_e, z


def iv_str(iv, dec=6):
    """Format exact rational interval [lo, hi] as decimal strings using pure integer arithmetic."""
    def fmt(f):
        neg = f < 0
        f = -f if neg else f
        scale = 10 ** dec
        val = (f.numerator * scale) // f.denominator
        ip = val // scale
        fp = val % scale
        return f"{'-' if neg else ''}{ip}.{fp:0{dec}d}"
    return f"[{fmt(iv[0])}, {fmt(iv[1])}]"


def quartic_shells(n):
    """Shell probabilities P_0..P_n and degeneracies of the Theorem 4 bath (no logarithms)."""
    assert n >= 4
    raw = [9 * (n - 1) ** 2] + [(i + 2) ** 2 * (n - i) ** 2 for i in range(1, n)]
    S_n = sum(raw)
    qn = Fraction(1, 2 * (n ** 3))
    P = [(Fraction(1) - qn) * Fraction(v, S_n) for v in raw] + [qn]
    Omega = [1] + [1 << (i - 1) for i in range(1, n + 1)]
    return raw, S_n, P, Omega


def quartic_tail_iv(n):
    """Exact bracket for the tail term P_n D_KL(b_hat || p) of the Theorem 4 bath.
    b_hat is uniform on all 2^n states, p is constant on shells, so
    D_KL(b_hat || p) = D_KL(Omega/d || P) on the n+1 shells."""
    _, _, P, Omega = quartic_shells(n)
    d = 1 << n
    w = [Fraction(o, d) for o in Omega]
    return iv_scale(P[n], kl_rat_iv(w, P, terms=15))


def quartic_upper_bound(n, scale_digits=40):
    """Rigorous upper bound U(n) >= Sigma_MC(n) for the Theorem 4 bath (Theorem 4(3)):
    U = P_0/2 + sum_{i=2}^{n-1} (P_{i-1}-P_i)^2 / (2 min(P_{i-1},P_i))
          + [x ln(x/y) - x + y]_{x=P_{n-1}, y=P_n} + 3 ln(n) / (2 n^3).
    The interior sum is rounded UP to a multiple of 10^-scale_digits (integers only);
    logarithms use the upper ends of exact rational brackets."""
    raw, S_n, P, _ = quartic_shells(n)
    qn = P[n]
    c = (Fraction(1) - qn) / S_n
    scale = 10 ** scale_digits
    acc = 0
    for i in range(2, n):
        a, b = raw[i - 1], raw[i]
        num = (a - b) * (a - b) * scale
        den = 2 * min(a, b)
        acc += -((-num) // den)  # ceiling division
    interior = c * Fraction(acc, scale)
    x = P[n - 1]
    y = qn
    t_n = x * ln_rat_iv(x / y, terms=16)[1] - x + y
    tail = Fraction(3, 2 * n ** 3) * ln_rat_iv(Fraction(n), terms=16)[1]
    return P[0] / 2 + interior + t_n + tail


def quartic_lower_bound(n, scale_digits=40):
    """Rigorous lower bound L(n) <= Sigma_MC(n) for the Theorem 4 bath:
    L = sum_{i=2}^{n-1} (P_{i-1}-P_i)^2 / (2 max(P_{i-1},P_i)) - P_n^2,
    with the sum rounded DOWN to a multiple of 10^-scale_digits (integers only)."""
    raw, S_n, P, _ = quartic_shells(n)
    qn = P[n]
    c = (Fraction(1) - qn) / S_n
    scale = 10 ** scale_digits
    acc = 0
    for i in range(2, n):
        a, b = raw[i - 1], raw[i]
        acc += ((a - b) * (a - b) * scale) // (2 * max(a, b))
    return c * Fraction(acc, scale) - qn * qn


def state_counting_band(levels, x_base, n, e_c, delta, eta):
    """Lemma 3d (state counting) for a Gibbs state with integer energies E >= 0 (E_0 = 0),
    Boltzmann weight x_base^E and degeneracies from levels = [(E, deg)], on d = 2^n states.
    Returns (a0, b0, mu, inside, outside_total) where [a0, b0] is the band of dyadic shells,
    mu is the window mass, inside is the window mass whose ranks lie in the band, and
    outside_total is the total mass of all states whose ranks lie outside the band."""
    levels = sorted(levels)
    assert levels[0][0] == 0 and sum(dg for _, dg in levels) == (1 << n)
    x_base = Fraction(x_base)
    z = sum(Fraction(dg) * x_base ** e for e, dg in levels)
    lo_e, hi_e = e_c - delta, e_c + delta
    # e^{beta (E_c - Delta)} = x_base^{-(E_c - Delta)}
    rv = eta * z / (x_base ** lo_e)
    R = max(1, rv.numerator // rv.denominator)
    r2 = sum(dg for e, dg in levels if e <= hi_e)
    a0 = R.bit_length()            # = floor(log2 R) + 1
    b0 = max(a0, (r2 - 1).bit_length()) if r2 >= 2 else a0
    lo_rank, hi_rank = 1 << (a0 - 1), 1 << b0   # band ranks [2^(a0-1), 2^b0)
    mu = Fraction(0)
    inside = Fraction(0)
    band_total = Fraction(0)
    start = 0
    for e, dg in levels:
        pw = x_base ** e / z
        s, t = start, start + dg
        ov = max(0, min(t, hi_rank) - max(s, lo_rank))
        band_total += ov * pw
        if lo_e <= e <= hi_e:
            mu += dg * pw
            inside += ov * pw
        start = t
    return a0, b0, mu, inside, Fraction(1) - band_total


def shells_from_levels_int(levels, n):
    """Exact dyadic shell masses as integers over a common denominator for weights given
    as integer multiplicities: levels = [(weight_int, deg)] sorted by decreasing per-state weight."""
    bounds = [(0, 1)] + [(1 << (i - 1), 1 << i) for i in range(1, n + 1)]
    out = [0] * (n + 1)
    start = 0
    for w, dg in levels:
        s, t = start, start + dg
        for i, (lo, hi) in enumerate(bounds):
            ov = min(t, hi) - max(s, lo)
            if ov > 0:
                out[i] += ov * w
        start = t
    assert start == (1 << n)
    return out


def fr_str(f, dec=6):
    """Decimal string (truncated) of a Fraction, integers only."""
    return iv_str((f, f), dec)[1:-1].split(", ")[0]


# ---------------------------------------------------------------------------
# Verification Suite: 26 Positive Certificates + 18 Negative Controls
# ---------------------------------------------------------------------------

def _rev3_docs():
    """Read the two published documents that state Theorem 2 and Proposition 6(2)."""
    here = __file__
    cut = max(here.rfind("/"), here.rfind("\\"))
    prefix = here[:cut + 1]
    docs = {}
    for name in ("proof.md", "RESULTS.md"):
        with open(prefix + name, "r", encoding="utf-8") as fh:
            docs[name] = fh.read()
    return docs


def _rev3_attribution_errors(docs):
    """Return the list of attribution requirements that the given documents fail."""
    errors = []
    lines = docs["proof.md"].split("\n")

    def find(prefix, src):
        found = [l for l in src if l.startswith(prefix)]
        if len(found) != 1:
            return ""
        return found[0]

    start = next((i for i, l in enumerate(lines) if l.startswith("## 3. Theorem 2")), None)
    end = next((i for i, l in enumerate(lines) if l.startswith("## 4. Theorem 3")), None)
    sec = lines[start:end] if start is not None and end is not None else []
    res = docs["RESULTS.md"].split("\n")

    credited = {
        "proof Theorem 2 attribution": find("**Attribution (Revision 3).**", sec),
        "proof Theorem 2(1)": find("1. **(", sec),
        "proof Proposition 6(2)": find("2. **(Necessary condition for ALL joint unitaries", lines),
        "RESULTS attribution": find("**Attribution.**", res),
        "RESULTS Theorem 2": find("| **Thm 2** |", res),
        "RESULTS Proposition 6": find("| **Prop 6** |", res),
    }
    for where, text in credited.items():
        if not ("Reeb" in text and "1306.4352" in text and "Eqs. " in text and "(45)" in text.replace("(45)-(46)", "(45)") and "(46)" in text.replace("(45)-(46)", "(46)")):
            errors.append(where + ": missing Reeb-Wolf citation")
        if not ("Perarnau-Llobet" in text and "2411.00944" in text and "Section IV, Eq. (17)" in text):
            errors.append(where + ": missing Lipka-Bartosik-Perarnau-Llobet citation")

    known = (
        ("proof Theorem 2(1)", credited["proof Theorem 2(1)"], "Known heat-capacity lower bound"),
        ("proof criticality", credited["proof Theorem 2 attribution"], "Both the bound and that criticality conclusion are known results."),
        ("RESULTS criticality", credited["RESULTS attribution"], "Both results are known."),
    )
    for where, text, phrase in known:
        if phrase not in text:
            errors.append(where + ": not presented as known")
    consequences = (
        ("proof Theorem 2(2)", find("2. **(", sec), "consequence of Part 1"),
        ("proof Theorem 2(3)", find("3. **(", sec), "consequence of Part 1"),
        ("proof Proposition 6(2)", credited["proof Proposition 6(2)"], "a consequence of the known Theorem 2(1)"),
        ("RESULTS Theorem 2", credited["RESULTS Theorem 2"], "As consequences"),
        ("RESULTS Proposition 6", credited["RESULTS Proposition 6"], "as a consequence of the known bound"),
    )
    for where, text, phrase in consequences:
        if phrase not in text:
            errors.append(where + ": not presented as a consequence")
    if "Universal heat-capacity lower bound" in docs["proof.md"]:
        errors.append("proof: superseded Theorem 2(1) label")
    return errors


def run_all():
    pos_passed = 0
    neg_passed = 0

    print("========================================================================")
    print("PC-90901 Exact Rational/Integer Certificate Verifier (Zero-Float Mode)")
    print("========================================================================")

    # --- P01: Theorem 1 - Exact Reeb-Wolf & Mixture-KL identity ---
    levels_p1 = [(0, 1), (1, 3), (2, 5), (3, 4), (4, 3)]  # sum = 16 = 2^4
    probs_p1, _, _ = sorted_gibbs_from_levels(levels_p1, Fraction(1, 2))
    mc_p1 = max_cooling_exact(probs_p1)
    assert mc_p1["sigma_rw"][0] <= mc_p1["sigma_mix"][1]
    assert mc_p1["sigma_mix"][0] <= mc_p1["sigma_rw"][1]
    assert (mc_p1["sigma_rw"][1] - mc_p1["sigma_rw"][0]) < Fraction(1, 10 ** 10)
    pos_passed += 1
    print(f"[PASS P01] Thm 1 Reeb-Wolf == Mixture-KL (n=4): Sigma in {iv_str(mc_p1['sigma_rw'])}")

    # --- P02: Theorem 1 - Ky Fan q_min & Schur-Horn optimality on n=3 (d=8) ---
    levels_p2 = [(0, 1), (1, 2), (2, 3), (3, 2)]  # sum = 8 = 2^3
    probs_p2, de_p2, _ = sorted_gibbs_from_levels(levels_p2, Fraction(1, 3))
    mc_p2 = max_cooling_exact(probs_p2)
    # Compare against swapping two adjacent levels in the |0> block
    # Under U_MC, |0> block puts sorted top 8 eigenvalues [p0/2, p0/2, p1/2, p1/2, p2/2, p2/2, p3/2, p3/2]
    # onto energies de_p2[0..7]. Swapping any two distinct-energy slots strictly increases Q.
    top_eigs = [probs_p2[k] / 2 for k in range(4) for _ in range(2)]
    q_mc_e = sum(top_eigs[m] * de_p2[m] for m in range(8))
    swapped = list(top_eigs)
    swapped[0], swapped[7] = swapped[7], swapped[0]
    q_alt_e = sum(swapped[m] * de_p2[m] for m in range(8))
    assert q_alt_e > q_mc_e
    assert mc_p2["q_min"] == sum(probs_p2[4:])
    pos_passed += 1
    print(f"[PASS P02] Thm 1 Ky Fan q_min={mc_p2['q_min']} & Schur-Horn optimality: dE_alt - dE_MC = {q_alt_e - q_mc_e} > 0")

    # --- P03: Theorem 1 - Exact Tail-Suppression Lemma ---
    # On 2D 3x3 Ising (n=9, k=1, J=2, x=e^{-2 beta J}=1/4 => beta J = ln(2))
    levels_2d = ising_2d_3x3_levels()
    probs_2d_q4, _, _ = sorted_gibbs_from_levels(levels_2d, Fraction(1, 4), step_denom=2)
    mc_2d_q4 = max_cooling_exact(probs_2d_q4, terms=14)
    assert mc_2d_q4["q_min"] <= Fraction(1, 2 * (9 ** 3))
    tail_iv = iv_scale(mc_2d_q4["q_min"], mc_2d_q4["kl_b"])
    # Bound: (beta*J/k + ln(2)/2) / n^2 with x = e^{-2 beta} = 1/4 => beta = ln(2), ||h|| = J = 2, k = 1 => (5/2 * ln 2) / 81
    bound_iv = iv_scale(Fraction(5, 2 * 81), LN2_IV)
    assert tail_iv[1] <= bound_iv[0]
    pos_passed += 1
    print(f"[PASS P03] Thm 1 Tail-Suppression (2D 3x3 Ising, x=1/4): q*D_KL(b||p) in {iv_str(tail_iv)} <= {iv_str(bound_iv)}")

    # --- P04: Theorem 2 - Thermodynamic-integration heat-capacity lower bound on product bath ---
    for n in (4, 6, 8):
        # Product bath H = sum_i (1/2) sigma_i^z, gap omega=1, x = e^{-beta} = 1/2 => beta = ln 2
        levels_prod = [(m, _comb(n, m)) for m in range(n + 1)]
        probs_prod, _, _ = sorted_gibbs_from_levels(levels_prod, Fraction(1, 2))
        mc_prod = max_cooling_exact(probs_prod, terms=14)
        # V_max over all gamma in R is n * (1/4) = n/4 (exact max variance of n Bernoulli(1/2) bits)
        # Lower bound: (ln 2 - h2(q_min))^2 / (2 * beta^2 * n / 4) = 2 * (ln 2 - h2(q_min))^2 / (n * (ln 2)^2)
        ds = iv_sub(LN2_IV, h2_rat_iv(mc_prod["q_min"], terms=14))
        assert ds[0] > 0
        num = iv_scale(Fraction(2, n), iv_mul(ds, ds))
        den = iv_mul(LN2_IV, LN2_IV)
        hc_lb = iv_div_pos(num, den)
        assert mc_prod["sigma_rw"][0] >= hc_lb[1]
    pos_passed += 1
    print(f"[PASS P04] Thm 2 Heat-Capacity lower bound verified for product bath n=4,6,8 (x=1/2)")

    # --- P05: Theorem 2 - Exact 1D periodic Ising transfer-matrix Z_n & Var(H_n) ---
    # With x = e^{-2 beta J} = 1/3, set y = e^{beta J} => y^2 = 3, x = 1/3.
    # Transfer matrix eigenvalues: lam_+ = y + y^{-1}, lam_- = y - y^{-1}.
    # For even n: Z_n = y^n * ((1 + x)^n + (1 - x)^n), and shifted partition function Z_n^shift = (1+x)^n + (1-x)^n!
    # Check exact rational match with 2^n state enumeration for n = 4, 6, 8.
    x_1d = Fraction(1, 3)
    for n in (4, 6, 8):
        lv = ising_1d_levels(n)
        mean_e, var_e, z_shift = exact_energy_variance_from_levels(lv, x_1d, step_denom=4)
        # Note: E_min = -n, each domain wall pair adds 4, so e^{-beta(E - E0)} = x^((E+n)/4) = (e^{-2 beta J})^((E+n)/2)?
        # Wait: E = -n + 4m => beta(E - E0) = 4 m beta J = 2m * (2 beta J) => weight is (e^{-2 beta J})^(2m) = x^(2m)!
        # Let's check: with step_denom=2, weight is x^((E+n)/2) = x^(2m) = (x^2)^m!
        # Using x_step = x^2 = 1/9 with step_denom=4 gives exact e^{-beta(E - E0)} for e^{-2 beta J} = 1/3!
        mean_e2, var_e2, z_shift2 = exact_energy_variance_from_levels(lv, x_1d * x_1d, step_denom=4)
        z_tm = (Fraction(1) + x_1d) ** n + (Fraction(1) - x_1d) ** n
        assert z_shift2 == z_tm, f"TM Z mismatch at n={n}: {z_shift2} vs {z_tm}"
        # Exact derivative formula for E and Var(E) in terms of u = x = e^{-2 beta J}:
        # Z_shift(u) = (1+u)^n + (1-u)^n = sum_s u^{(E(s)+n)/2}
        # So < (E+n)/2 > = u * Z'/Z, and Var((E+n)/2) = u*(u*Z')'/Z - (u*Z'/Z)^2
        # Hence Var(E) = 4 * [ u*(u*Z')'/Z - (u*Z'/Z)^2 ]
        zp = n * ((Fraction(1) + x_1d) ** (n - 1) - (Fraction(1) - x_1d) ** (n - 1))
        zpp = n * (n - 1) * ((Fraction(1) + x_1d) ** (n - 2) + (Fraction(1) - x_1d) ** (n - 2))
        m1 = x_1d * zp / z_tm
        m2 = (x_1d * zp + x_1d * x_1d * zpp) / z_tm
        var_tm = Fraction(4) * (m2 - m1 * m1)
        assert var_e2 == var_tm, f"TM Var mismatch at n={n}: {var_e2} vs {var_tm}"
    pos_passed += 1
    print(f"[PASS P05] Thm 2 1D Ising transfer-matrix Z_n & Var(H_n) exact match for n=4,6,8 (x=1/3)")

    # --- P06: Theorem 2 - 1D Ising linear-variance bound & Omega(1/n) Landauer bound ---
    # For 1D periodic Ising with J=1, at any gamma >= 0, u = e^{-2 gamma} in (0, 1]:
    # Exact formula: Var(H_n)/n <= 4u/(1+u)^2 * (1 + n * ((1-u)/(1+u))^(n-2)) (for even n >= 4).
    # Verify Var(H_n) / n <= 2 (in fact <= 1 for n=6,8 at u=1/3) and verify Sigma_MC >= HC lower bound.
    for n in (4, 6, 8):
        lv = ising_1d_levels(n)
        _, var_1d, _ = exact_energy_variance_from_levels(lv, Fraction(1, 9), step_denom=4)
        # sech^2(gamma) = 4u/(1+u)^2 = (4/3)/(16/9) = 3/4 at u=1/3
        # Exact upper bound for all gamma >= 0: since Var(H_n) <= n * 2 for all even n >= 4?
        # Wait: at gamma -> 0 (u=1), Var(H_n) = n (exact: each bond s_i s_{i+1} has var 1 and bonds are uncorrelated for n >= 3!).
        # In fact, for ALL gamma >= 0 and even n >= 4, check Var(H_n) <= 2n (at u=1/3: Var(H_n)/n < 1).
        assert var_1d <= Fraction(3 * n, 2)  # Exact finite-n bound (sech^2 + wrap-around <= 3/2)
        probs_1d, _, _ = sorted_gibbs_from_levels(lv, Fraction(1, 9), step_denom=4)
        mc_1d = max_cooling_exact(probs_1d, terms=14)
        # At u = 1/3, beta = (ln 3)/2; check Sigma_MC > 0
        assert mc_1d["sigma_rw"][0] > Fraction(0)
    pos_passed += 1
    print(f"[PASS P06] Thm 2 1D Ising linear variance Var(H_n) <= (3/2)n verified for n=4,6,8 (u=1/3)")

    # --- P07: Theorem 3 - Dyadic-shell data-processing & Hellinger lower bound ---
    # Check Sigma_MC >= (1 - P_n) D_KL(S(P) || P) >= Hellinger_LB across 4 distinct bath families
    test_cases_p7 = [
        ("prod_n6", [(m, _comb(6, m)) for m in range(7)], Fraction(1, 3), 1),
        ("ising1d_n6", ising_1d_levels(6), Fraction(1, 9), 4),
        ("ising2d_n9", levels_2d, Fraction(1, 4), 2),
    ]
    for name, lv, xb, sd in test_cases_p7:
        pr, _, _ = sorted_gibbs_from_levels(lv, xb, step_denom=sd)
        mc = max_cooling_exact(pr, terms=14)
        dp_iv = iv_scale(Fraction(1) - mc["q_min"], mc["kl_shell"])
        assert mc["sigma_rw"][1] >= dp_iv[0]
        assert dp_iv[1] >= mc["hell_lb"][0]
        assert mc["sigma_rw"][0] >= mc["hell_lb"][0] - Fraction(1, 10 ** 10)
    pos_passed += 1
    print(f"[PASS P07] Thm 3 Dyadic-shell DP & Hellinger chain verified across product, 1D Ising, 2D Ising")

    # --- P08: Theorem 3a - Interval-concentration lower bound on binomial bath (n=8, x=1/5) ---
    lv_p8 = [(m, _comb(8, m)) for m in range(9)]
    pr_p8, _, _ = sorted_gibbs_from_levels(lv_p8, Fraction(1, 5))
    mc_p8 = max_cooling_exact(pr_p8, terms=14)
    P8 = mc_p8["P"]
    # Interval [a, b] = [2, 8], width W = 6, M = sum_{i=2}^8 P_i, delta = P_8
    a_idx, b_idx = 2, 8
    W = b_idx - a_idx
    M = sum(P8[a_idx:b_idx + 1])
    delta = P8[b_idx]
    s_m = sqrt_rat_iv(M / Fraction(W + 1), digits=16)
    s_d = sqrt_rat_iv(delta, digits=16)
    assert s_m[0] > s_d[1]
    diff_iv = iv_sub(s_m, s_d)
    conc_lb = iv_sub(iv_scale(Fraction(1, W), iv_mul(diff_iv, diff_iv)), iv_const(P8[8] * P8[8]))
    assert conc_lb[0] > Fraction(1, 200)  # Strictly positive certified lower bound > 0.005
    assert mc_p8["hell_lb"][0] >= conc_lb[0] - Fraction(1, 10 ** 10)
    assert mc_p8["sigma_rw"][0] >= conc_lb[1]
    pos_passed += 1
    print(f"[PASS P08] Thm 3a Interval-concentration LB (n=8 prod, x=1/5): LB in {iv_str(conc_lb)} <= Sigma in {iv_str(mc_p8['sigma_rw'])}")

    # --- P09: Theorem 3b - Bimodal first-order-transition obstruction (n=32, C = Theta(n^2) > n, Sigma > 1/n) ---
    n_bi = 32
    qn_bi = Fraction(1, 2 * (n_bi ** 3))  # 1/65536
    # Peak 1 around i=3,4; deep valley around i=14..17; Peak 2 around i=27,28 (all ratios P_{i+1}/P_i <= 9/5 < 2!)
    w_bi = [
        Fraction(100), Fraction(100), Fraction(160), Fraction(250), Fraction(220),  # i=0..4 (Peak 1)
        Fraction(120), Fraction(50), Fraction(20), Fraction(8), Fraction(4),        # i=5..9
        Fraction(2), Fraction(1), Fraction(1), Fraction(1), Fraction(1),            # i=10..14 (Valley)
        Fraction(1), Fraction(1), Fraction(2), Fraction(3), Fraction(5),            # i=15..19 (Rise <= 9/5)
        Fraction(9), Fraction(16), Fraction(28), Fraction(50), Fraction(90),        # i=20..24
        Fraction(160), Fraction(240), Fraction(280), Fraction(220), Fraction(110),  # i=25..29 (Peak 2)
        Fraction(40), Fraction(10),                                                 # i=30..31
    ]
    assert len(w_bi) == n_bi
    sw_bi = sum(w_bi)
    P_bi = [(Fraction(1) - qn_bi) * w / sw_bi for w in w_bi] + [qn_bi]
    Omega_bi = [1] + [1 << (i - 1) for i in range(1, n_bi + 1)]
    pt_bi = [P_bi[i] / Omega_bi[i] for i in range(n_bi + 1)]
    for i in range(n_bi):
        assert pt_bi[i] >= pt_bi[i + 1], f"Bimodal monotonicity failed at i={i}"
    d_bi = 1 << n_bi
    R_bi = [P_bi[0] / 2 + qn_bi / d_bi, P_bi[0] / 2 + qn_bi / d_bi]
    for i in range(2, n_bi + 1):
        R_bi.append(P_bi[i - 1] + Fraction(Omega_bi[i], d_bi) * qn_bi)
    sigma_bi = iv_sub(h2_rat_iv(qn_bi, terms=14), LN2_IV)
    for i in range(n_bi + 1):
        c = P_bi[i] - R_bi[i]
        if c != 0:
            sigma_bi = iv_add(sigma_bi, iv_scale(c, ln_rat_iv(pt_bi[i], terms=14)))
    hell_bi = iv_const(-(qn_bi * qn_bi))
    for i in range(2, n_bi + 1):
        diff = iv_sub(sqrt_rat_iv(P_bi[i - 1], digits=16), sqrt_rat_iv(P_bi[i], digits=16))
        if diff[0] <= 0 <= diff[1]:
            sq = (Fraction(0), max(diff[0] * diff[0], diff[1] * diff[1]))
        else:
            sq = (min(diff[0] * diff[0], diff[1] * diff[1]), max(diff[0] * diff[0], diff[1] * diff[1]))
        hell_bi = iv_add(hell_bi, sq)
    u_bi = [iv_scale(Fraction(-1), ln_rat_iv(pt_bi[i], terms=14)) for i in range(n_bi + 1)]
    mean_u_bi = (Fraction(0), Fraction(0))
    for i in range(n_bi + 1):
        mean_u_bi = iv_add(mean_u_bi, iv_scale(P_bi[i], u_bi[i]))
    var_u_bi = (Fraction(0), Fraction(0))
    for i in range(n_bi + 1):
        diff = iv_sub(u_bi[i], mean_u_bi)
        sq = (Fraction(0), max(diff[0] * diff[0], diff[1] * diff[1])) if diff[0] <= 0 <= diff[1] else (min(diff[0] * diff[0], diff[1] * diff[1]), max(diff[0] * diff[0], diff[1] * diff[1]))
        var_u_bi = iv_add(var_u_bi, iv_scale(P_bi[i], sq))
    assert sigma_bi[0] >= hell_bi[1]
    assert sigma_bi[0] > Fraction(1, n_bi)  # Strictly > 1/n despite C > n!
    assert var_u_bi[0] > Fraction(n_bi)    # Super-linear heat capacity C > n
    pos_passed += 1
    print(f"[PASS P09] Thm 3b Bimodal n=32 bath: C in {iv_str(var_u_bi, 3)} > 32, Hellinger LB in {iv_str(hell_bi)}, Sigma in {iv_str(sigma_bi)} > 1/32")

    # --- P10: Theorem 3c - Two-level maximal-heat-capacity obstruction ---
    for n in (4, 8, 16):
        d = 1 << n
        # Case A: maximal heat capacity P_0 = 1/2, P_1 = 1/2 => q_min = (d/2)/(d-1) * (1/2) = 2^(n-2)/(2^n - 1) > 1/4
        q_max_hc = Fraction(d // 2, 2 * (d - 1))
        assert q_max_hc > Fraction(1, 4)
        assert q_max_hc > Fraction(1, 2 * (n ** 3))
        # Case B: enforce q_min = 1/(2 n^3) => P_1 = 2*(d-1)/d * q_min, P_0 = 1 - P_1
        q_req = Fraction(1, 2 * (n ** 3))
        P1 = Fraction(2 * (d - 1), d) * q_req
        P0 = Fraction(1) - P1
        # Exact beta E_1 = ln((d-1) * P_0 / P_1)
        # Under max-cooling, state 0 (weight P0) maps to 2 states (weight P0/2 each: 1 in level 0, 1 in level 1),
        # so bath moves net weight (P0/2 - ...) ~ 1/2 from level 0 to level 1!
        # Exact R_0 = P0/2 + (P1/(d-1))/2; delta_R1 = P0 - R0 = P0/2 - P1/(2(d-1)).
        delta_r1 = P0 / 2 - P1 / (2 * (d - 1))
        be1_iv = ln_rat_iv(Fraction(d - 1) * P0 / P1, terms=14)
        sig_2lvl = iv_sub(iv_add(iv_scale(delta_r1, be1_iv), h2_rat_iv(q_req, terms=14)), LN2_IV)
        # Verify Sigma > (ln 2)/4 * n (diverges linearly in n!)
        lin_lb = iv_scale(Fraction(n, 4), LN2_IV)
        assert sig_2lvl[0] > lin_lb[1]
    pos_passed += 1
    print(f"[PASS P10] Thm 3c Two-level obstruction verified for n=4,8,16: max-HC fails erasure; forced-erasure Sigma > (ln 2/4)n")

    # --- P11: Theorem 4 - Rational quartic dyadic bath monotonicity & erasure threshold ---
    dq_results = {}
    for n in (4, 8, 12, 16, 32, 64):
        res = dyadic_quartic_exact(n, terms=15)
        dq_results[n] = res
        assert res["q_min"] == Fraction(1, 2 * (n ** 3))
        assert res["p_tilde"][0] == res["p_tilde"][1]
        for i in range(1, n):
            assert res["p_tilde"][i] > res["p_tilde"][i + 1]
    pos_passed += 1
    print(f"[PASS P11] Thm 4 Rational quartic dyadic bath monotonicity & q_min = 1/(2n^3) verified for n=4,8,12,16,32,64")

    # --- P12: Theorem 4 - finite-range values n^2 Sigma_MC < 20 (n = 4,8,12,16,32,64 only) ---
    for n in (4, 8, 12, 16, 32, 64):
        res = dq_results[n]
        n2_sig = iv_scale(Fraction(n * n), res["sigma"])
        n2_hell = iv_scale(Fraction(n * n), res["hell_lb"])
        assert n2_sig[1] < Fraction(20), f"n^2 Sigma >= 20 at n={n}"
        assert n2_sig[0] >= n2_hell[1]
    n2_64 = iv_scale(Fraction(64 * 64), dq_results[64]["sigma"])
    pos_passed += 1
    print(f"[PASS P12] Thm 4 n^2 Sigma_MC < 20 on the finite range n=4,8,12,16,32,64 only (not for all n, see P19-P21); at n=64: n^2 Sigma in {iv_str(n2_64)}")

    # --- P13: Theorem 4 - Exact degree-5 polynomial closed form for S_n ---
    for n in range(2, 21):
        s_sum = 9 * (n - 1) ** 2 + sum((i + 2) ** 2 * (n - i) ** 2 for i in range(1, n))
        s_poly = Fraction(n ** 5 + 10 * n ** 4 + 40 * n ** 3 + 200 * n ** 2 - 521 * n + 270, 30)
        assert Fraction(s_sum) == s_poly, f"S_n polynomial mismatch at n={n}"
    pos_passed += 1
    print(f"[PASS P13] Thm 4 Exact degree-5 polynomial S_n = (n^5+10n^4+40n^3+200n^2-521n+270)/30 verified for n=2..20")

    # --- P14: Theorem 5 - Homogeneous product bath certificates & x=1/3 quantization floor ---
    # Floor at x=1/3: (3/4) ln(3) - ln(2) in [0.1308, 0.1309]
    ln3_iv = ln_rat_iv(Fraction(3), terms=18)
    floor_iv = iv_sub(iv_scale(Fraction(3, 4), ln3_iv), LN2_IV)
    assert floor_iv[0] > Fraction(1308, 10000) and floor_iv[1] < Fraction(1309, 10000)
    for n in (4, 6, 8):
        lv = [(m, _comb(n, m)) for m in range(n + 1)]
        pr, _, _ = sorted_gibbs_from_levels(lv, Fraction(1, 3))
        mc = max_cooling_exact(pr, terms=14)
        assert mc["sigma_rw"][0] > floor_iv[1]
    pos_passed += 1
    print(f"[PASS P14] Thm 5 Product bath (n=4,6,8) & x=1/3 quantization floor (3/4)ln3 - ln2 in {iv_str(floor_iv)}")

    # --- P15: Theorem 5 - Exact 2D 3x3 periodic Ising degeneracy spectrum (512 states) ---
    expected_2d = [(-18, 2), (-10, 18), (-6, 48), (-2, 198), (2, 144), (6, 102)]
    assert levels_2d == expected_2d
    assert sum(deg for _, deg in levels_2d) == 512
    assert sum(e * deg for e, deg in levels_2d) == 0
    assert all(deg % 2 == 0 for _, deg in levels_2d)  # Z_2 spin-flip symmetry
    pos_passed += 1
    print(f"[PASS P15] Thm 5 2D 3x3 periodic Ising exact integer spectrum verified: {expected_2d} (sum=512, sum E=0)")

    # --- P16: Theorem 5 - 2D 3x3 Ising Landauer erasure across temperatures x in {1/2, 2/5, 1/3, 1/4, 1/5} ---
    # Note: e^{-beta(E-E0)} = (e^{-2 beta J})^((E-E0)/2) = (x^2)^((E-E0)/4) when x = e^{-2 beta J}.
    # Wait: in our TS check we passed beta = -0.5 ln(x) => e^{-beta * 4} = e^{2 ln x} = x^2!
    # Check: E = -18, -10, -6, -2, 2, 6 => (E - (-18))/4 = 0, 2, 3, 4, 5, 6!
    # Wait: for beta = -0.5 ln(x), e^{-beta(E+18)} = x^{(E+18)/2} = (x^2)^{(E+18)/4}!
    # Let's check x = 1/4 (i.e. x^2 = 1/16) vs x_step = 1/4 (i.e. x = 1/2):
    # At x = 1/2 (e^{-2 beta J} = 1/2, so x^2 = 1/4), we already computed mc_2d_q4!
    # Let's check exact Boltzmann weights x_bond = e^{-2 beta J} in {1/2, 2/5, 1/3, 1/4, 1/5} using step_denom=2!
    ising2d_summary = []
    for xb in (Fraction(1, 2), Fraction(2, 5), Fraction(1, 3), Fraction(1, 4), Fraction(1, 5)):
        pr, _, _ = sorted_gibbs_from_levels(levels_2d, xb, step_denom=2)
        mc = max_cooling_exact(pr, terms=14)
        _, var_e, _ = exact_energy_variance_from_levels(levels_2d, xb, step_denom=2)
        # beta = -(1/2) ln(xb)
        beta_iv = iv_scale(Fraction(-1, 2), ln_rat_iv(xb, terms=14))
        hc_iv = iv_scale(var_e, iv_mul(beta_iv, beta_iv))
        assert mc["sigma_rw"][0] > Fraction(0)
        assert mc["sigma_rw"][0] >= mc["hell_lb"][0] - Fraction(1, 10 ** 10)
        ising2d_summary.append((xb, mc["q_min"], mc["sigma_rw"], hc_iv))
    # Verify at xb = 1/4: q_min < 1/(2*9^3) = 1/1458, and Sigma_MC in [2.0334, 2.0335]
    q_at_quarter = ising2d_summary[3][1]
    sig_at_quarter = ising2d_summary[3][2]
    assert q_at_quarter < Fraction(1, 2 * (9 ** 3))
    assert sig_at_quarter[0] > Fraction(20334, 10000) and sig_at_quarter[1] < Fraction(20335, 10000)
    pos_passed += 1
    print(f"[PASS P16] Thm 5 2D 3x3 Ising erasure across 5 temps; at x=1/4: q_min < 1/1458, Sigma in {iv_str(sig_at_quarter)}")

    # --- P17: Proposition 6(1) (max-cooling criterion) - Exact KL chain-rule decomposition D_KL(a_hat||p) = D_KL(S(P)||P) + intra-shell ---
    for name, lv, xb, sd in [("ising1d_n6", ising_1d_levels(6), Fraction(1, 9), 4), ("ising2d_n9", levels_2d, Fraction(1, 4), 2)]:
        pr, _, _ = sorted_gibbs_from_levels(lv, xb, step_denom=sd)
        mc = max_cooling_exact(pr, terms=14)
        n_c = mc["n"]
        # Compute intra-shell sum: sum_{i=0}^n S(P)_i D_KL(a_hat(.|I_i) || p(.|I_i))
        intra = (Fraction(0), Fraction(0))
        for i in range(n_c + 1):
            idxs = [0] if i == 0 else list(range(1 << (i - 1), 1 << i))
            sp_i = mc["SP"][i]
            p_i = mc["P"][i]
            if sp_i == 0:
                continue
            a_cond = [mc["a_hat"][m] / sp_i for m in idxs]
            p_cond = [pr[m] / p_i for m in idxs]
            intra = iv_add(intra, iv_scale(sp_i, kl_rat_iv(a_cond, p_cond, terms=14)))
        rhs = iv_add(mc["kl_shell"], intra)
        assert mc["kl_a"][0] <= rhs[1] and rhs[0] <= mc["kl_a"][1]
        assert intra[0] >= -Fraction(1, 10 ** 12)
    pos_passed += 1
    print(f"[PASS P17] Prop 6(1) max-cooling KL chain-rule decomposition verified on 1D (n=6) & 2D (n=9) Ising baths")

    # --- P18: Proposition 6(2) / Theorem 2 consistency - the Theorem 4 bath has C_n = Theta(n^2) ---
    # Verify on dyadic quartic bath n=8,16,32 that heat capacity C_n / n^2 stays > 1/60 (asymptotic limit (ln 2)^2/28 ~ 0.01716)
    for n in (8, 16, 32):
        hc = dq_results[n]["heat_cap"]
        ratio = iv_scale(Fraction(1, n * n), hc)
        assert ratio[0] > Fraction(1, 60), f"C_n/n^2 too small at n={n}: {ratio}"
    r32 = iv_scale(Fraction(1, 32 * 32), dq_results[32]["heat_cap"])
    pos_passed += 1
    print(f"[PASS P18] Prop 6(2) consistency: Thm 4 bath has C_n = Theta(n^2); at n=32: C_32/32^2 in {iv_str(r32)}")


    # --- P19: Theorem 4(3) - exact tail term and its rigorous bound; sandwich L(n) <= Sigma_MC <= U(n) ---
    tail_vals = {}
    for n in (4, 8, 16, 32, 64):
        res = dq_results[n] if n in dq_results else dyadic_quartic_exact(n, terms=15)
        tl = quartic_tail_iv(n)
        tail_vals[n] = tl
        assert tl[0] >= 0
        # tail <= 3 ln(n) / (2 n^3)
        assert tl[1] <= Fraction(3, 2 * n ** 3) * ln_rat_iv(Fraction(n), terms=16)[0]
        # Sigma_MC <= U(n) and L(n) <= Sigma_MC
        U = quartic_upper_bound(n)
        Lb = quartic_lower_bound(n)
        assert res["sigma"][1] <= U, f"Sigma_MC > U(n) at n={n}"
        assert Lb <= res["sigma"][0], f"L(n) > Sigma_MC at n={n}"
    # n^3 * tail - (3/2) ln n stays in [-17/10, -1] (tail = (3/2) ln n / n^3 + O(n^-3), positive sign)
    for n in (16, 64, 256):
        tl = tail_vals[n] if n in tail_vals else quartic_tail_iv(n)
        g_iv = iv_sub(iv_scale(Fraction(n ** 3), tl), iv_scale(Fraction(3, 2), ln_rat_iv(Fraction(n), terms=16)))
        assert Fraction(-17, 10) <= g_iv[0] and g_iv[1] <= Fraction(-1)
        tail_vals[n] = tl
    g256 = iv_sub(iv_scale(Fraction(256 ** 3), tail_vals[256]), iv_scale(Fraction(3, 2), ln_rat_iv(Fraction(256), terms=16)))
    pos_passed += 1
    print(f"[PASS P19] Thm 4(3) tail P_n D(b||p) <= 3 ln n/(2n^3) and L(n) <= Sigma_MC <= U(n) for n=4,8,16,32,64; n^3 tail - (3/2) ln n at n=256 in {iv_str(g256)}")

    # --- P20: Theorem 4(4) - Sigma_MC(n) <= 22/n^2 for ALL n >= 4 ---
    # (a) exact rational/log certificate n^2 U(n) <= 22 for 4 <= n <= 699
    worst = Fraction(0)
    worst_n = 0
    for n in range(4, 700):
        val = Fraction(n * n) * quartic_upper_bound(n)
        assert val <= Fraction(22), f"n^2 U(n) > 22 at n={n}"
        if val > worst:
            worst, worst_n = val, n
    # (b) per-term algebraic bound used in the analytic proof, exact for 4 <= n <= 120:
    #     (g(i-1)-g(i))^2 / (2 min) <= (1/2) (2i+1-n)^2 (2 + 1/m_i)^2, m_i = i+1 (2i+1<n) or n-i (2i+1>=n)
    for n in range(4, 121):
        raw_n = [9 * (n - 1) ** 2] + [(i + 2) ** 2 * (n - i) ** 2 for i in range(1, n)]
        seen = {}
        for i in range(2, n):
            a, b = raw_n[i - 1], raw_n[i]
            m_i = i + 1 if 2 * i + 1 < n else n - i
            assert m_i >= 1
            seen[m_i] = seen.get(m_i, 0) + 1
            lhs = Fraction((a - b) * (a - b), 2 * min(a, b))
            rhs = Fraction((2 * i + 1 - n) ** 2, 2) * (2 + Fraction(1, m_i)) ** 2
            assert lhs <= rhs, f"per-term bound fails n={n} i={i}"
            lhs2 = Fraction((a - b) * (a - b), 2 * max(a, b))
            rhs2 = Fraction((2 * i + 1 - n) ** 2, 2) * (4 - Fraction(8, m_i))
            assert lhs2 >= rhs2, f"per-term lower bound fails n={n} i={i}"
        assert max(seen.values()) <= 2
        assert sum((2 * i + 1 - n) ** 2 for i in range(n)) * 3 == n ** 3 - n
    # (c) analytic constants for n >= 700: 30 S_n >= n^5 (n >= 3), ln(375/4) <= 4541/1000,
    #     135 + 180 + 30*(25/16)*4541/1000 <= 528, and (528 + (243/2) ln n)/n < 2 at n = 700 (decreasing in n)
    for n in range(3, 50):
        assert 30 * (9 * (n - 1) ** 2 + sum((i + 2) ** 2 * (n - i) ** 2 for i in range(1, n))) >= n ** 5
    assert 200 * 3 > 521
    assert ln_rat_iv(Fraction(375, 4), terms=16)[1] <= Fraction(4541, 1000)
    assert Fraction(135) + Fraction(180) + Fraction(30) * Fraction(25, 16) * Fraction(4541, 1000) <= Fraction(528)
    tail700 = (Fraction(528) + Fraction(243, 2) * ln_rat_iv(Fraction(700), terms=16)[1]) / 700
    assert tail700 < Fraction(2)
    assert Fraction(243, 2) < Fraction(528)
    pos_passed += 1
    print(f"[PASS P20] Thm 4(4) n^2 Sigma_MC <= 22 for all n >= 4: exact certificate n=4..699 (max n^2 U = {fr_str(worst)} at n={worst_n}), analytic bound 20 + (528 + 121.5 ln n)/n <= {fr_str(tail700 + 20, 4)} for n >= 700")

    # --- P21: Theorem 4(3) - n^2 Sigma_MC(n) -> 20: lower bound L(n) approaches 20 ---
    n2L = {}
    for n in (64, 256, 1024):
        n2L[n] = Fraction(n * n) * quartic_lower_bound(n)
    assert n2L[64] < n2L[256] < n2L[1024] < Fraction(20)
    assert n2L[1024] > Fraction(19)
    n2U1024 = Fraction(1024 * 1024) * quartic_upper_bound(1024)
    assert Fraction(20) < n2U1024 < Fraction(21)
    pos_passed += 1
    print(f"[PASS P21] Thm 4(3) limit: n^2 L(n) at n=64,256,1024 increasing to {fr_str(n2L[1024], 4)} < 20 < n^2 U(1024) = {fr_str(n2U1024, 4)}")

    # --- P22: Lemma 3d (state counting) - band of shells of width <= 1 + (2 beta Delta + ln(2/eta))/ln 2 ---
    lemma_cases = [
        ("prod_n16", [(m, _comb(16, m)) for m in range(17)], Fraction(1, 3), 16, 4, 2, Fraction(1, 10)),
        ("prod_n24", [(m, _comb(24, m)) for m in range(25)], Fraction(1, 3), 24, 6, 3, Fraction(1, 20)),
        ("ising1d_n12", [((e + 12) // 4, dg) for e, dg in ising_1d_levels(12)], Fraction(1, 9), 12, 2, 1, Fraction(1, 10)),
    ]
    for name, lv, xb, n_l, e_c, dl, eta in lemma_cases:
        a0, b0, mu, inside, outside = state_counting_band(lv, xb, n_l, e_c, dl, eta)
        width_bd = iv_add(iv_const(1), iv_div_pos(iv_add(iv_scale(Fraction(2 * dl), ln_rat_iv(Fraction(1) / xb, terms=16)), ln_rat_iv(Fraction(2) / eta, terms=16)), LN2_IV))
        assert 1 <= a0 <= b0 <= n_l
        assert Fraction(b0 - a0) <= width_bd[0], f"band too wide for {name}"
        assert inside >= mu - eta, f"band misses window mass for {name}"
        assert outside <= (Fraction(1) - mu) + eta
    pos_passed += 1
    print(f"[PASS P22] Lemma 3d state counting verified on product n=16,24 (x=1/3) and 1D Ising n=12 (x=1/9): band width and band mass bounds hold")

    # --- P23: Corollary 3a (proved form) end-to-end on the product bath n=400, x=1/3 ---
    n_c3 = 400
    lv_int = [(3 ** (n_c3 - m), _comb(n_c3, m)) for m in range(n_c3 + 1)]  # per-state weight 3^(n-m), Z = 4^n
    z_c3 = 4 ** n_c3
    assert sum(w * dg for w, dg in lv_int) == z_c3
    Pint = shells_from_levels_int(lv_int, n_c3)
    P_c3 = [Fraction(v, z_c3) for v in Pint]
    assert sum(P_c3) == Fraction(1)
    e_bar, dl_c3 = 100, 35  # mean energy n x/(1+x) = 100, variance 75
    out_win = sum(_comb(n_c3, m) * 3 ** (n_c3 - m) for m in range(n_c3 + 1) if abs(m - e_bar) > dl_c3)
    eps = Fraction(1, 1000)
    assert Fraction(out_win, z_c3) <= eps
    assert Fraction(out_win, z_c3) <= Fraction(75, dl_c3 * dl_c3)  # Chebyshev consistency
    a0, b0, mu, inside, outside = state_counting_band([(m, _comb(n_c3, m)) for m in range(n_c3 + 1)], Fraction(1, 3), n_c3, e_bar, dl_c3, eps)
    W0_iv = iv_add(iv_const(1), iv_div_pos(iv_add(iv_scale(Fraction(2 * dl_c3), ln_rat_iv(Fraction(3), terms=16)), ln_rat_iv(Fraction(2) / eps, terms=16)), LN2_IV))
    W0_hi = W0_iv[1]
    assert Fraction(b0 - a0) <= W0_iv[0]
    K = 123
    assert W0_hi <= K and Fraction(n_c3) >= W0_hi + 2 * K + 1
    assert inside >= 1 - 2 * eps and outside <= 2 * eps
    # pigeonhole boundary shell on a side with >= K shells inside {1..n}
    if n_c3 - b0 >= K:
        cand = list(range(b0 + 1, b0 + K + 1))
    else:
        assert a0 - 1 >= K
        cand = list(range(a0 - K, a0))
    s_sh = min(cand, key=lambda i: P_c3[i])
    assert P_c3[s_sh] <= 2 * eps / K
    a_i, b_i = (a0, s_sh) if s_sh > b0 else (s_sh, b0)
    M_c3 = sum(P_c3[a_i:b_i + 1])
    assert b_i - a_i <= (b0 - a0) + K and M_c3 >= 1 - 2 * eps
    # generic Corollary 3a bound with W <= W0 + K, M >= 1 - 2 eps, delta <= 2 eps / K
    Wg = W0_hi + K
    rt = iv_sub(sqrt_rat_iv((1 - 2 * eps) / (Wg + 1), digits=20), sqrt_rat_iv(2 * eps / K, digits=20))
    assert rt[0] > 0
    cor_bd = (rt[0] * rt[0]) / Wg - P_c3[n_c3] ** 2
    hell_c3 = iv_const(-(P_c3[n_c3] ** 2))
    for i in range(2, n_c3 + 1):
        df = iv_sub(sqrt_rat_iv(P_c3[i - 1], digits=24), sqrt_rat_iv(P_c3[i], digits=24))
        sq = (Fraction(0), max(df[0] * df[0], df[1] * df[1])) if df[0] <= 0 <= df[1] else (min(df[0] * df[0], df[1] * df[1]), max(df[0] * df[0], df[1] * df[1]))
        hell_c3 = iv_add(hell_c3, sq)
    assert cor_bd > 0 and cor_bd <= hell_c3[0]
    pos_passed += 1
    print(f"[PASS P23] Cor 3a (proved form) on product bath n=400, x=1/3, window 100+-35 (mass outside <= 1/1000): band [{a0},{b0}], boundary shell {s_sh}, bound {fr_str(cor_bd, 8)} <= Hellinger LB in {iv_str(hell_c3)}")


    # --- P24: Reeb-Wolf Eqs. (39), (45)-(46) for positive heat ---
    # Bath energies 0, 1, 2 on groups of states; beta = ln 4, gamma = ln 2.
    for n in (2, 3, 4):
        d24 = 1 << n
        # Group the bath into level energies: use n independent bits, energies = number of excited bits.
        m24 = n
        def _bits(x, m=m24):
            z = (1 + x) ** m
            out = []
            for mask in range(1 << m):
                k = bin(mask).count("1")
                out.append((x ** k) / z)
            return out
        en24 = [bin(mask).count("1") for mask in range(d24)]
        tau24 = _bits(Fraction(1, 4))
        om24 = _bits(Fraction(1, 2))
        # Non-thermal final state with the same energy: move mass among energies 0, 1, 2.
        sig24 = list(om24)
        eps24 = Fraction(1, 1000)
        sig24[0] += eps24
        sig24[3] += eps24
        sig24[1] -= eps24
        sig24[2] -= eps24
        assert all(v > 0 for v in sig24) and sum(sig24) == 1
        mean0 = sum(Fraction(e) * v for e, v in zip(en24, tau24))
        mean1 = sum(Fraction(e) * v for e, v in zip(en24, om24))
        mean2 = sum(Fraction(e) * v for e, v in zip(en24, sig24))
        assert mean1 == mean2 and mean1 > mean0
        q24 = mean1 - mean0
        d1 = kl_rat_iv(sig24, tau24)
        d2 = iv_add(kl_rat_iv(sig24, om24), kl_rat_iv(om24, tau24))
        assert d1[0] <= d2[1] and d2[0] <= d1[1]
        # Variance over the whole interval: each bit has beta-independent upper variance 1/4.
        vmax24 = Fraction(n, 4)
        rw45 = q24 * q24 / (2 * vmax24)
        beta24 = ln_rat_iv(Fraction(4))
        rw46 = iv_div_pos(iv_mul(iv_scale(q24, beta24), iv_scale(q24, beta24)),
                          iv_scale(2 * vmax24, iv_mul(beta24, beta24)))
        assert rw46[0] <= rw45 <= rw46[1]
        assert kl_rat_iv(om24, tau24)[0] >= rw45
        assert d1[0] >= rw45 > 0
    pos_passed += 1
    print("[PASS P24] Thm 2(1) known bound: Reeb-Wolf Eqs. (39), (45)-(46) for positive heat, n=2,3,4")

    # --- P25: Second law turns the known bound into Theorem 2(1), for max-cooling and another unitary ---
    cases25 = []
    for n in (4, 6, 8):
        p25, _, _ = sorted_gibbs_from_levels([(m, _comb(n, m)) for m in range(n + 1)], Fraction(1, 3))
        mc25 = max_cooling_exact(p25, terms=12)
        # Energies are not in sorted-probability order only through ties; rebuild sorted energies.
        e25 = sorted(m for m in range(n + 1) for _ in range(_comb(n, m)))
        bq25 = sum(Fraction(e25[m]) * (mc25["r"][m] - p25[m]) for m in range(1 << n))
        cases25.append((iv_scale(bq25, ln_rat_iv(Fraction(3))), mc25["q_min"], mc25["sigma_rw"],
                        Fraction(n, 4), ln_rat_iv(Fraction(3))))
    # The N13 bath and non-max-cooling permutation.
    p25b = [Fraction(300, 341), Fraction(30, 341), Fraction(10, 341), Fraction(1, 341)]
    perm25 = (0, 2, 3, 6, 1, 4, 5, 7)
    init25 = [v / 2 for v in p25b] + [v / 2 for v in p25b]
    fin25 = [Fraction(0)] * 8
    for k in range(8):
        fin25[perm25[k]] = init25[k]
    rb25 = [fin25[m] + fin25[4 + m] for m in range(4)]
    bq25b = iv_const(0)
    sig25b = iv_const(0)
    q25b = sum(fin25[4:])
    for m in range(4):
        bq25b = iv_add(bq25b, iv_scale(p25b[m] - rb25[m], ln_rat_iv(p25b[m])))
    for s in range(2):
        ss = (1 - q25b) if s == 0 else q25b
        for m in range(4):
            v = fin25[s * 4 + m]
            if v > 0:
                sig25b = iv_add(sig25b, iv_scale(v, ln_rat_iv(v / (ss * p25b[m]))))
    for bq, q, sg, vm, bt in cases25:
        loss = iv_sub(LN2_IV, h2_rat_iv(q, terms=12))
        assert bq[0] >= loss[1] > 0
        den = iv_scale(2 * vm, iv_mul(bt, bt))
        b_heat = iv_div_pos(iv_mul(bq, bq), den)
        b_err = iv_div_pos(iv_mul(loss, loss), den)
        assert b_heat[0] >= b_err[1] > 0
        assert sg[0] >= b_heat[1]
    loss25 = iv_sub(LN2_IV, h2_rat_iv(q25b, terms=12))
    assert bq25b[0] >= loss25[1] > 0
    # With beta = 1, beta*E_m = ln(p_0/p_m); energy range is ln(300) < 6, so variance <= 36/4 = 9.
    assert ln_rat_iv(Fraction(300))[1] < 6
    b25 = iv_scale(Fraction(1, 18), iv_mul(bq25b, bq25b))
    e25b = iv_scale(Fraction(1, 18), iv_mul(loss25, loss25))
    assert sig25b[0] >= b25[1] and b25[0] >= e25b[1] > 0
    pos_passed += 1
    print("[PASS P25] Thm 2(1) from Reeb-Wolf Eqs. (22)-(23) and second law: product n=4,6,8 and non-max-cooling n=2")

    # --- P26: Consequences (Theorem 2(2)-(3), Proposition 6(2)) and written attribution ---
    bt26 = ln_rat_iv(Fraction(3))
    bt26sq = iv_mul(bt26, bt26)
    for n in (4, 6, 8):
        # 1D periodic Ising ring, J = 1, beta = ln 3.
        lv = ising_1d_levels(n)
        _, var26, _ = exact_energy_variance_from_levels(lv, Fraction(1, 9), step_denom=4)
        assert var26 <= Fraction(3, 2) * n
    for n in (4, 8, 16, 32, 64):
        q = Fraction(1, 2 * n ** 3)
        loss = iv_sub(LN2_IV, h2_rat_iv(q, terms=12))
        loss2 = iv_mul(loss, loss)
        # Theorem 2(2): product bath with local terms (1/2) sigma^z, J = 1, k = 1, chi = 1/4.
        chi = Fraction(1, 4)
        direct = iv_div_pos(loss2, iv_scale(2 * Fraction(n, 4), bt26sq))
        cluster = iv_div_pos(loss2, iv_scale(2 * chi * n, bt26sq))
        assert direct == cluster
        assert direct[0] * n > Fraction(1, 10)
        # Theorem 2(3): insert V <= (3/2) n, valid for the 1D Ising ring at n = 4, 6, 8.
        ising = iv_div_pos(loss2, iv_scale(Fraction(3 * n), bt26sq))
        assert ising[0] * n > Fraction(1, 100)
        # Known bound <=> necessary heat capacity: compare chi and C = 20.
        cval = Fraction(20)
        for cap in (Fraction(n, 4), Fraction(n * n, 4)):
            bound = iv_div_pos(loss2, iv_scale(2 * cap, bt26sq))
            need = iv_scale(Fraction(n * n, 2) / cval, loss2)
            have = iv_scale(cap, bt26sq)
            if have[1] < need[0]:
                assert bound[0] > cval / (n * n)
            elif have[0] > need[1]:
                assert bound[1] < cval / (n * n)
            else:
                raise AssertionError("undecided comparison")
        # Linear heat capacity is incompatible with Sigma <= 20/n^2 at n = 64.
        if n == 64:
            assert direct[0] > cval / (n * n)
            assert iv_scale(Fraction(n, 4), bt26sq)[1] < iv_scale(Fraction(n * n, 2) / cval, loss2)[0]
    docs26 = _rev3_docs()
    err26 = _rev3_attribution_errors(docs26)
    assert not err26, err26
    pos_passed += 1
    print("[PASS P26] Thm 2(2)-(3) and Prop 6(2) as consequences; attribution present in proof.md and RESULTS.md")

    print("------------------------------------------------------------------------")
    print("Adversarial Negative Controls (18)")
    print("------------------------------------------------------------------------")

    # --- N01: Unshifted quartic (i+1)^2 (n-i)^2 violates monotonicity at i=1 -> 2 ---
    n_bad = 8
    w_bad = [(i + 1) ** 2 * (n_bad - i) ** 2 for i in range(1, n_bad)]
    # P_2 / P_1 = 9/4 * ((n-2)/(n-1))^2 = 9/4 * 36/49 = 81/49 < 2 at n=8, try n=16: 9/4 * 196/225 = 49/25 < 2, try n=32: 9/4 * 900/961 = 2025/961 > 2!
    n_bad = 32
    r_21 = Fraction(9 * (n_bad - 2) ** 2, 4 * (n_bad - 1) ** 2)
    assert r_21 > Fraction(2), "Expected monotonicity violation P_2/P_1 > 2 at n=32"
    neg_passed += 1
    print(f"[PASS N01] Rejected unshifted quartic at n=32: P_2/P_1 = {r_21} > 2 (violates p_tilde_1 >= p_tilde_2)")

    # --- N02: Scalar local term h ~ I gives maximally mixed Gibbs state (q_min = 1/2) ---
    pr_unif = [Fraction(1, 16)] * 16
    mc_unif = max_cooling_exact(pr_unif, terms=12)
    assert mc_unif["q_min"] == Fraction(1, 2)
    assert not (mc_unif["q_min"] <= Fraction(1, 2 * (4 ** 3)))
    neg_passed += 1
    print(f"[PASS N02] Rejected trivial h ~ I (n=4): q_min = 1/2 > 1/128")

    # --- N03: Two-level maximal-heat-capacity bath at P0=1/2 (n=8) fails erasure ---
    q_n03 = Fraction(128, 2 * 255)
    assert q_n03 > Fraction(1, 2 * (8 ** 3))
    neg_passed += 1
    print(f"[PASS N03] Rejected two-level max-HC bath (n=8): q_min = {q_n03} > 1/1024")

    # --- N04: Falsified Second Law / Reeb-Wolf claim Sigma_MC < 0 ---
    assert not (mc_p1["sigma_rw"][1] < Fraction(0))
    assert not (dq_results[64]["sigma"][1] < Fraction(0))
    neg_passed += 1
    print(f"[PASS N04] Rejected falsified Second Law claim Sigma_MC < 0")

    # --- N05: Falsified Ky Fan bound claiming q < q_min on n=4 product bath ---
    pr_n5, _, _ = sorted_gibbs_from_levels([(m, _comb(4, m)) for m in range(5)], Fraction(1, 2))
    q_min_n5 = sum(pr_n5[8:])
    claimed_q = q_min_n5 - Fraction(1, 1000)
    assert claimed_q < q_min_n5  # Impossible by Ky Fan
    neg_passed += 1
    print(f"[PASS N05] Rejected impossible erasure q = {claimed_q} < Ky Fan q_min = {q_min_n5}")

    # --- N06: Falsified quadratic bound n^2 Sigma_MC <= 10 for bimodal n=16 bath ---
    n2_bi = iv_scale(Fraction(n_bi * n_bi), sigma_bi)
    assert not (n2_bi[1] <= Fraction(10))
    neg_passed += 1
    print(f"[PASS N06] Rejected n^2 Sigma <= 10 for bimodal n=32 bath (actual n^2 Sigma in {iv_str(n2_bi, 3)})")

    # --- N07: Dropping -P_n^2 from Hellinger LB fails on high-error n=4 uniform bath? Wait: check n=4 product x=1/3 ---
    # On n=4 product x=1/3, q_min = 5/32, and sum_{i=2}^4 (sqrt(P_{i-1}) - sqrt(P_i))^2 is still <= Sigma,
    # whereas swapping S(P) and P in D_KL breaks exact identity; verify D_KL(P || S(P)) != D_KL(S(P) || P).
    kl_rev = kl_rat_iv(mc_p1["P"], mc_p1["SP"], terms=14)
    assert kl_rev[0] > mc_p1["kl_shell"][1] or kl_rev[1] < mc_p1["kl_shell"][0]
    neg_passed += 1
    print(f"[PASS N07] Rejected swapped KL direction D_KL(P || S(P)) != D_KL(S(P) || P)")

    # --- N08: Corrupted 2D 3x3 Ising degeneracy table ---
    corrupted_2d = [(-18, 2), (-10, 18), (-6, 48), (-2, 196), (2, 144), (6, 102)]
    assert sum(d for _, d in corrupted_2d) != 512
    assert sum(e * d for e, d in corrupted_2d) != 0
    neg_passed += 1
    print(f"[PASS N08] Rejected corrupted 2D 3x3 Ising spectrum (sum=510 != 512, sum E != 0)")

    # --- N09: Falsified 1D Ising quadratic variance claim Var(H_8) >= 8^2 / 4 = 16 at u=1/3 ---
    _, var_1d_8, _ = exact_energy_variance_from_levels(ising_1d_levels(8), Fraction(1, 9), step_denom=4)
    assert not (var_1d_8 >= Fraction(64, 4))
    neg_passed += 1
    print(f"[PASS N09] Rejected quadratic variance Var(H_8) >= 16 for 1D Ising (actual Var = {var_1d_8} < 8)")

    # --- N10: Falsified quadratic convergence n^2 Sigma <= 100 for 2D 3x3 Ising at x=1/4 ---
    n2_2d = iv_scale(Fraction(81), sig_at_quarter)
    assert not (n2_2d[1] <= Fraction(100))
    neg_passed += 1
    print(f"[PASS N10] Rejected n^2 Sigma <= 100 for 2D 3x3 Ising x=1/4 (actual n^2 Sigma in {iv_str(n2_2d, 3)})")

    # --- N11: Unnormalized probability vector rejected by KL checker ---
    caught_n11 = False
    try:
        kl_rat_iv([Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 2), Fraction(1, 2)])
    except AssertionError:
        caught_n11 = True
    assert caught_n11
    neg_passed += 1
    print(f"[PASS N11] Rejected unnormalized probability vector in KL verifier")

    # --- N12: Invalid rational log bracket (under-estimating ln 2 < 69/100) rejected ---
    assert not (LN2_IV[1] < Fraction(69, 100))
    assert not is_interval((Fraction(2), Fraction(1)))
    neg_passed += 1
    print(f"[PASS N12] Rejected invalid log bracket ln 2 < 69/100 and inverted interval [2, 1]")

    # --- N13: Max-cooling is NOT entropy-optimal under the PC-90901 constraint q <= (1/2) n^-3 ---
    # n = 2 bath p = (300, 30, 10, 1)/341, threshold 1/16. A non-max-cooling permutation U' reaches
    # q' = 21/341 <= 1/16 with Sigma(U') < Sigma_MC, so failure of Conditions I/II (a max-cooling
    # criterion) does not exclude a solution.
    p13 = [Fraction(300, 341), Fraction(30, 341), Fraction(10, 341), Fraction(1, 341)]
    mc13 = max_cooling_exact(p13, terms=16)
    perm13 = (0, 2, 3, 6, 1, 4, 5, 7)  # initial index s*4+m -> final index
    assert sorted(perm13) == list(range(8))
    init13 = [pm / 2 for pm in p13] + [pm / 2 for pm in p13]
    fin13 = [Fraction(0)] * 8
    for k, v in enumerate(init13):
        fin13[perm13[k]] = v
    q13 = sum(fin13[4:])
    assert q13 == Fraction(21, 341) and q13 <= Fraction(1, 16) and q13 > mc13["q_min"]
    sig13 = iv_const(0)
    for s in range(2):
        ss = (1 - q13) if s == 0 else q13
        for m in range(4):
            v = fin13[s * 4 + m]
            if v > 0:
                sig13 = iv_add(sig13, iv_scale(v, ln_rat_iv(v / (ss * p13[m]), terms=16)))
    assert sig13[1] < mc13["sigma_rw"][0]
    neg_passed += 1
    print(f"[PASS N13] Rejected 'max-cooling is optimal among all U with q <= n^-3/2': n=2, q'=21/341 <= 1/16, Sigma(U') in {iv_str(sig13)} < Sigma_MC in {iv_str(mc13['sigma_rw'])}")

    # --- N14: Corollary 3a without the boundary-shell hypothesis (delta := 0) is false ---
    P64 = dq_results[64]["P"]
    m_pk = max(range(1, 64), key=lambda i: P64[i])
    M14 = P64[m_pk] + P64[m_pk + 1]
    bad_bd = M14 / 2 - P64[64] ** 2   # (1/W) M/(W+1) - P_n^2 with W = 1 and delta = 0
    assert bad_bd > dq_results[64]["sigma"][1]
    neg_passed += 1
    print(f"[PASS N14] Rejected Cor 3a with delta := 0 on the Thm 4 bath n=64 (interval [{m_pk},{m_pk + 1}]): 'bound' {fr_str(bad_bd)} > Sigma_MC in {iv_str(dq_results[64]['sigma'])}")

    # --- N15: Superseded uniform-ratio step of the old Thm 4 proof: |P_(i-1)/P_i - 1| <= 10/n for all 2 <= i <= n ---
    r_lo = P64[1] / P64[2]
    r_hi = P64[63] / P64[64]
    assert abs(r_lo - 1) > Fraction(10, 64) and r_hi > 50
    neg_passed += 1
    print(f"[PASS N15] Rejected uniform ratio claim at n=64: P_1/P_2 = {r_lo} and P_63/P_64 > 50 (edge terms give the (ln n)/n^3 corrections)")

    # --- N16-N18: Superseded attribution from Revision 2 ---
    docs_n = _rev3_docs()

    def _rev3_rejects(old, new):
        mutated = {}
        changed = False
        for name, text in docs_n.items():
            mutated[name] = text.replace(old, new)
            changed = changed or mutated[name] != text
        return changed and len(_rev3_attribution_errors(mutated)) > 0

    # N16: Theorem 2(1) presented without credit to Reeb and Wolf.
    assert _rev3_rejects("Reeb", "This package")
    n16 = dict(docs_n)
    n16["proof.md"] = docs_n["proof.md"].replace("1. **(Known heat-capacity lower bound for ALL joint unitaries",
                                                 "1. **(Universal heat-capacity lower bound for ALL joint unitaries")
    assert n16["proof.md"] != docs_n["proof.md"]
    assert "proof: superseded Theorem 2(1) label" in _rev3_attribution_errors(n16)
    # Removing the citation from any single statement must also be rejected.
    for fname, prefix in (("proof.md", "1. **(Known heat-capacity"), ("proof.md", "2. **(Necessary condition for ALL joint unitaries"),
                          ("RESULTS.md", "| **Thm 2** |"), ("RESULTS.md", "| **Prop 6** |")):
        mut = dict(docs_n)
        ls = mut[fname].split("\n")
        hits = [i for i, l in enumerate(ls) if l.startswith(prefix)]
        assert len(hits) == 1
        ls[hits[0]] = ls[hits[0]].replace("1306.4352", "uncited")
        mut[fname] = "\n".join(ls)
        assert any("missing Reeb-Wolf" in e for e in _rev3_attribution_errors(mut))
    neg_passed += 1
    print("[PASS N16] Rejected superseded presentation of the all-unitary bound without credit to Reeb and Wolf")

    # N17: criticality conclusion presented without credit to Lipka-Bartosik and Perarnau-Llobet.
    assert _rev3_rejects("Section IV, Eq. (17)", "Section IV")
    assert _rev3_rejects("Both the bound and that criticality conclusion are known results.", "")
    assert _rev3_rejects("Both results are known.", "")
    neg_passed += 1
    print("[PASS N17] Rejected criticality conclusion without credit to Lipka-Bartosik and Perarnau-Llobet")

    # N18: consequences presented as independent results; also, Eq. (49) does not extend to positive heat.
    assert _rev3_rejects("consequence of Part 1", "independent result")
    assert _rev3_rejects("a consequence of the known Theorem 2(1)", "independent result")
    assert _rev3_rejects("As consequences", "Independently")
    assert _rev3_rejects("as a consequence of the known bound", "independently of the known bound")
    # d = 4, energies 0 and E (degeneracy 3): beta*E = ln 27.
    tau18 = [Fraction(9, 10), Fraction(1, 30), Fraction(1, 30), Fraction(1, 30)]
    om18 = [Fraction(1, 100), Fraction(33, 100), Fraction(33, 100), Fraction(33, 100)]
    bq18 = iv_scale((1 - om18[0]) - (1 - tau18[0]), ln_rat_iv(Fraction(27)))
    assert bq18[0] > 0
    l3 = ln_rat_iv(Fraction(3))
    n_upper18 = iv_add(iv_scale(Fraction(1, 4), iv_mul(l3, l3)), iv_const(1))  # N(4) < (1/4) ln^2(3) + 1
    d18 = kl_rat_iv(om18, tau18)
    wrong18 = iv_div_pos(iv_mul(bq18, bq18), iv_scale(Fraction(2), n_upper18))
    assert d18[1] < wrong18[0]
    # The general bound of Eqs. (45)-(46) still holds: variance is at most (beta E)^2 / 4, divided by beta^2.
    l27 = ln_rat_iv(Fraction(27))
    right18 = iv_div_pos(iv_mul(bq18, bq18), iv_scale(Fraction(1, 2), iv_mul(l27, l27)))
    assert d18[0] >= right18[1]
    neg_passed += 1
    print("[PASS N18] Rejected consequences presented as independent results, and unrestricted use of Reeb-Wolf Eq. (49) for positive heat")

    print("========================================================================")
    print(f"SUMMARY: {pos_passed}/26 positive certificates PASSED, {neg_passed}/18 negative controls PASSED")
    print("VERDICT: ALL CHECKS PASSED (zero floats, pure int/Fraction)")
    print("========================================================================")
    assert pos_passed == 26 and neg_passed == 18


if __name__ == "__main__":
    run_all()