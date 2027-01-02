#!/usr/bin/env python3
"""Exact certificate for the PC-5543 partial result.

Standard library only. Exact rational arithmetic. No clocks.
Exits 2 under python -O. Exits 0 after every check, including
negative controls that must reject deliberately wrong inputs.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def factorial(n):
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def poly_mul(p, q):
    r = {}
    for a, c1 in p.items():
        for b, c2 in q.items():
            m = (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])
            r[m] = r.get(m, Fraction(0)) + c1 * c2
    return r


def poly_add(p, q, scale=Fraction(1)):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, Fraction(0)) + scale * c
        if r[m] == 0:
            del r[m]
    return r


def mon(exps, coeff=1):
    return {exps: Fraction(coeff)}


def linear(coeffs):
    r = {}
    basis = (
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
    )
    for ex, cf in zip(basis, coeffs):
        r = poly_add(r, mon(ex), Fraction(cf))
    return r


def simplex_integral(poly, density):
    """Integral of a polynomial against density * da db dc on a+b+c+d=1, a,b,c,d>=0.
    For the uniform law, density = 6 = 3!.
    """
    total = Fraction(0)
    for (k, m, n, p), c in poly.items():
        deg = k + m + n + p
        moment = (
            Fraction(density)
            * factorial(k)
            * factorial(m)
            * factorial(n)
            * factorial(p)
            / factorial(deg + 3)
        )
        total += c * moment
    return total


def pair_quadratics():
    zi2 = poly_mul(linear((1, 1, -1, -1)), linear((1, 1, -1, -1)))
    iz2 = poly_mul(linear((1, -1, 1, -1)), linear((1, -1, 1, -1)))
    zz2 = poly_mul(linear((1, -1, -1, 1)), linear((1, -1, -1, 1)))
    s2 = poly_add(zi2, iz2)
    return s2, zz2


def moment_EW(t, kmax):
    """Raw moments E[W^k] for k=0..kmax, W = 1 + t(ZI^2+IZ^2) + t^2 ZZ^2."""
    s2, zz2 = pair_quadratics()
    wpoly = poly_add(mon((0, 0, 0, 0), 1), s2, t)
    wpoly = poly_add(wpoly, zz2, t * t)
    moments = [Fraction(1)]
    acc = mon((0, 0, 0, 0), 1)
    for _ in range(kmax):
        acc = poly_mul(acc, wpoly)
        moments.append(simplex_integral(acc, 6))
    return moments


def closed_mean_factor(t):
    return Fraction(1) + t * (2 + t) / 5


def closed_second_moment(t):
    # Derived in the proof from the same Dirichlet integrals. Recomputed below.
    return (
        1
        + Fraction(4, 5) * t
        + Fraction(2, 3) * t * t
        + Fraction(4, 21) * t ** 3
        + Fraction(3, 35) * t ** 4
    )


def evolve_occupation(n, layers, t):
    """Exact occupation-mass evolution. Returns (m, S, coeff list of m if t is None)."""
    size = 1 << n
    state = [Fraction(1)] * size
    for ell in range(layers):
        bonds = [((ell % 2 + 2 * k) % n, (ell % 2 + 2 * k + 1) % n) for k in range(n // 2)]
        cur = state
        for a, b in bonds:
            nxt = [Fraction(0)] * size
            ma, mb = 1 << a, 1 << b
            for mask, mass in enumerate(cur):
                if mass == 0:
                    continue
                ba = (mask >> a) & 1
                bb = (mask >> b) & 1
                base = mask & ~ma & ~mb
                if ba == 0 and bb == 0:
                    nxt[base] += mass
                else:
                    nxt[base | mb] += (t * mass) / 5
                    nxt[base | ma] += (t * mass) / 5
                    nxt[base | ma | mb] += (3 * t * t * mass) / 5
            cur = nxt
        state = cur
    excess = Fraction(0)
    occupied = Fraction(0)
    for mask, mass in enumerate(state):
        if mask == 0:
            continue
        occupied += mass
        excess += mass / (Fraction(3) ** mask.bit_count())
    return excess, occupied


def evolve_leading_coefficient(n, layers):
    """Coefficient of t^L in m, by keeping only powers <= L."""
    size = 1 << n
    width = layers + 1

    def zero():
        return [Fraction(0)] * width

    state = [zero() for _ in range(size)]
    for mask in range(size):
        state[mask][0] = Fraction(1)

    def add_shift(dst, src, num, den, shift):
        scale = Fraction(num, den)
        for i, c in enumerate(src):
            j = i + shift
            if c != 0 and j <= layers:
                dst[j] += c * scale

    for ell in range(layers):
        bonds = [((ell % 2 + 2 * k) % n, (ell % 2 + 2 * k + 1) % n) for k in range(n // 2)]
        cur = state
        for a, b in bonds:
            nxt = [zero() for _ in range(size)]
            ma, mb = 1 << a, 1 << b
            for mask in range(size):
                mass = cur[mask]
                ba = (mask >> a) & 1
                bb = (mask >> b) & 1
                base = mask & ~ma & ~mb
                if ba == 0 and bb == 0:
                    for i, c in enumerate(mass):
                        nxt[base][i] += c
                else:
                    add_shift(nxt[base | mb], mass, 1, 5, 1)
                    add_shift(nxt[base | ma], mass, 1, 5, 1)
                    add_shift(nxt[base | ma | mb], mass, 3, 5, 2)
            cur = nxt
        state = cur
    coeff = zero()
    for mask in range(size):
        if mask == 0:
            continue
        den = Fraction(3) ** mask.bit_count()
        for i, c in enumerate(state[mask]):
            coeff[i] += c / den
    return coeff


def character_sum_ok(n, t):
    """Check sum_z t^{wt(z)} chi_z(v) = (1+t)^{n-d} (1-t)^d for every v."""
    for v in range(1 << n):
        d = v.bit_count()
        predicted = (1 + t) ** (n - d) * (1 - t) ** d
        got = Fraction(0)
        for z in range(1 << n):
            wt = z.bit_count()
            sign = 1
            overlap = z & v
            if overlap.bit_count() % 2 == 1:
                sign = -1
            got += (t ** wt) * sign
        if got != predicted:
            return False
    return True


def pure_state_second_moment():
    """E[<psi|R|psi>^2] = Tr(R^2)/(d(d+1)) for traceless R on C^4."""
    d = 4
    tr_r2 = 4  # Pauli square is I, trace d
    return Fraction(tr_r2, d * (d + 1))


def taylor_gap(t):
    """gamma = Var(W) / (2 M^2), with M = 1 + t(2+t)."""
    moments = moment_EW(t, 2)
    mu = moments[1]
    var = moments[2] - mu * mu
    u = t * (2 + t)
    big_m = 1 + u
    gamma = var / (2 * big_m * big_m)
    return mu, var, u, big_m, gamma


def series_gap_bounds(t, kmax):
    """Certified enclosure of log(mu) - E[log W] via the Taylor series of log(1+z).
    Returns (lower, upper) as Fractions. Valid when the range of z = (W-mu)/mu
    lies in (-1, 1), which holds for t <= 1/2.
    """
    moments = moment_EW(t, kmax + 2)
    mu = moments[1]
    z_lo = (1 - mu) / mu
    z_hi = ((1 + t * (2 + t)) - mu) / mu
    if not (Fraction(-1) < z_lo <= z_hi < 1):
        raise ValueError("series radius")
    base = 1 + z_lo  # 1+xi >= W_min/mu = 1/mu

    def ez(k):
        s = Fraction(0)
        for j in range(k + 1):
            s += (
                Fraction(factorial(k), factorial(j) * factorial(k - j))
                * moments[j]
                * ((-mu) ** (k - j))
            )
        return s / (mu ** k)

    acc = Fraction(0)
    last = kmax
    for k in range(2, last + 1):
        acc += ((-1) ** (k + 1)) * ez(k) / k
    # Lagrange remainder after terms through `last`: |R| <= |z|^{last+1} / ((last+1) base^{last+1})
    power = last + 1
    if power % 2 == 0:
        eabs = ez(power)
    else:
        eabs = (ez(power - 1) + ez(power + 1)) / 2
    rem = eabs / (power * (base ** power))
    # E[log(1+z)] is within rem of acc, and the gap is -E[log(1+z)]
    return -acc - rem, -acc + rem


def rate_pieces(t):
    mu, var, u, big_m, gamma = taylor_gap(t)
    # eta = gamma/2 is the per-pair deviation used for large N.
    # Bernstein rate per pair, with s = eta/(3 var) and e^{s u} <= 3 when s u <= 1:
    eta = gamma / 2
    s_star = eta / (3 * var)
    uses_variance_branch = s_star * u <= 1
    if uses_variance_branch:
        rate = eta * eta / (6 * var)
    else:
        rate = eta / u - 3 * var / (2 * u * u)
    return {
        "mu": mu,
        "var": var,
        "u": u,
        "M": big_m,
        "gamma": gamma,
        "rate_per_pair": rate,
        "variance_branch": uses_variance_branch,
    }


def expect_true(name, cond, lines):
    if not cond:
        raise SystemExit("CHECK FAILED: " + name)
    lines.append("PASS " + name)


def negative_leading_coefficient_is_rejected():
    """A shifted leading coefficient must not match the occupation polynomial."""
    n, layers = 4, 3
    coeff = evolve_leading_coefficient(n, layers)
    claimed = n * Fraction(2) ** (layers - 1) / Fraction(5) ** (layers - 1)
    return coeff[layers] != claimed


def negative_mass_bound_is_rejected():
    """Replacing lambda_0 by 2t/5 is too small at t=1/2, n=4, L=3."""
    n, layers, t = 4, 3, Fraction(1, 2)
    _m, occupied = evolve_occupation(n, layers, t)
    too_small = (2 ** n - 1) * (2 * t / 5) ** layers
    return occupied > too_small


def negative_dirichlet_density_is_rejected():
    s2, _zz2 = pair_quadratics()
    wrong = simplex_integral(s2, 5)
    return wrong != Fraction(2, 5)


def negative_depth_one_mean_is_rejected():
    n, t = 6, Fraction(2, 5)
    m, _s = evolve_occupation(n, 1, t)
    wrong = (1 + t) ** (n // 2) - 1
    return m != wrong


def main():
    lines = []
    lines.append("PC-5543 certificate")
    lines.append("arithmetic: Fraction")

    # Independent pure-state check of the 1/15 gate factor.
    slot = pure_state_second_moment()
    expect_true("pure-state Pauli slot equals 1/5", slot == Fraction(1, 5), lines)
    # Fifteen traceless Paulis then carry total mass 15*(1/5)=3, matching d*Tr(rho^2)-1=3.
    expect_true("fifteen slots sum to 3", 15 * slot == 3, lines)

    s2, zz2 = pair_quadratics()
    e_s = simplex_integral(s2, 6)
    e_z = simplex_integral(zz2, 6)
    expect_true("E[ZI^2+IZ^2]=2/5", e_s == Fraction(2, 5), lines)
    expect_true("E[ZZ^2]=1/5", e_z == Fraction(1, 5), lines)

    # Moment polynomial identity, several rational noise values.
    for t in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5), Fraction(1)):
        moms = moment_EW(t, 2)
        expect_true(
            "depth-one mean factor at t=%s" % t,
            moms[1] == closed_mean_factor(t),
            lines,
        )
        expect_true(
            "depth-one second moment at t=%s" % t,
            moms[2] == closed_second_moment(t),
            lines,
        )
        pieces = rate_pieces(t)
        expect_true(
            "taylor gap positive at t=%s" % t,
            pieces["gamma"] > 0 and pieces["rate_per_pair"] > 0,
            lines,
        )
        expect_true(
            "variance branch of Bernstein at t=%s" % t,
            pieces["variance_branch"] is True,
            lines,
        )

    # Depth-one closed form against the occupation transfer, and the maximum.
    for n in (2, 4, 6, 8):
        for t in (Fraction(1, 5), Fraction(1, 2), Fraction(1)):
            m, _s = evolve_occupation(n, 1, t)
            factor = closed_mean_factor(t)
            expect_true(
                "L=1 mean n=%d t=%s" % (n, t),
                m == factor ** (n // 2) - 1,
                lines,
            )

    # Leading coefficient and nonnegative polynomial, every tested depth.
    leading_hits = 0
    for n in (2, 4, 6):
        for layers in (1, 2, 3, 4, 5):
            coeff = evolve_leading_coefficient(n, layers)
            lead = n * Fraction(2) ** (layers - 1) / Fraction(5) ** layers
            expect_true(
                "leading t^L n=%d L=%d" % (n, layers),
                coeff[layers] == lead and lead > 0,
                lines,
            )
            expect_true(
                "lower powers vanish n=%d L=%d" % (n, layers),
                all(coeff[i] == 0 for i in range(layers)),
                lines,
            )
            expect_true(
                "stored coefficients nonnegative n=%d L=%d" % (n, layers),
                all(c >= 0 for c in coeff),
                lines,
            )
            leading_hits += 1
    expect_true("leading grid size 15", leading_hits == 15, lines)

    # lambda_0 mass bound.
    for n in (2, 4, 6):
        for layers in (1, 2, 4):
            for t in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5), Fraction(1)):
                _m, occupied = evolve_occupation(n, layers, t)
                lam = t * (2 + 3 * t) / 5
                cap = (2 ** n - 1) * lam ** layers
                expect_true(
                    "mass bound n=%d L=%d t=%s" % (n, layers, t),
                    occupied <= cap and lam <= 1,
                    lines,
                )

    # Character-sum identity behind the pathwise bound.
    for n in (1, 2, 3, 4, 5):
        for t in (Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(1)):
            expect_true(
                "character sum n=%d t=%s" % (n, t),
                character_sum_ok(n, t),
                lines,
            )

    # Concrete depth-one tail constants at t=1/2, delta=1/2.
    t = Fraction(1, 2)
    delta = Fraction(1, 2)
    pieces = rate_pieces(t)
    mu = pieces["mu"]
    var = pieces["var"]
    gamma = pieces["gamma"]
    rate = pieces["rate_per_pair"]
    expect_true("t=1/2 mu is 5/4", mu == Fraction(5, 4), lines)
    expect_true("t=1/2 var is 1/30", var == Fraction(1, 30), lines)
    expect_true("t=1/2 gamma is 4/1215", gamma == Fraction(4, 1215), lines)
    expect_true("t=1/2 pair rate is 20/1215^2", rate == Fraction(20, 1215 ** 2), lines)
    # Pair count N must satisfy N*gamma/2 >= delta/(1-delta) and mu^N >= 2.
    need = 2 * (delta / (1 - delta)) / gamma
    n_pairs_min = int(need) + 1
    expect_true("mu^4 exceeds 2", mu ** 4 > 2, lines)
    expect_true("mu at the pair threshold exceeds 2", mu ** n_pairs_min > 2, lines)
    expect_true(
        "pair threshold meets the deviation budget",
        Fraction(n_pairs_min) * gamma / 2 >= delta / (1 - delta)
        and Fraction(n_pairs_min - 1) * gamma / 2 < delta / (1 - delta),
        lines,
    )
    lines.append("VALUE pair_threshold %s" % n_pairs_min)
    lines.append("VALUE gamma_1/2 %s" % gamma)
    lines.append("VALUE rate_per_pair_1/2 %s" % rate)
    lines.append("VALUE second_over_mean_sq_1/2 %s" % (moment_EW(t, 2)[2] / (mu * mu)))

    lo, hi = series_gap_bounds(Fraction(1, 2), 12)
    expect_true("series gap above 9/1000 at t=1/2", lo > Fraction(9, 1000), lines)
    expect_true("series gap below 11/1000 at t=1/2", hi < Fraction(11, 1000), lines)
    expect_true("series gap above taylor gap", lo > gamma, lines)
    lines.append("VALUE series_gap_low_1/2 %s" % lo)
    lines.append("VALUE series_gap_high_1/2 %s" % hi)

    # Negative controls. Each must reject its bad input.
    expect_true(
        "negative control leading coefficient",
        negative_leading_coefficient_is_rejected(),
        lines,
    )
    expect_true(
        "negative control mass bound",
        negative_mass_bound_is_rejected(),
        lines,
    )
    expect_true(
        "negative control Dirichlet density",
        negative_dirichlet_density_is_rejected(),
        lines,
    )
    expect_true(
        "negative control depth-one mean",
        negative_depth_one_mean_is_rejected(),
        lines,
    )

    lines.append("ALL CHECKS PASSED")
    lines.append("negative_controls 4")
    text = "\n".join(lines) + "\n"
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
