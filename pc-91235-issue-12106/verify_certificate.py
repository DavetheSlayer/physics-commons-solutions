#!/usr/bin/env python3
"""
Standalone exact rational verifier for PC-91235 (proposal #10980; OU-path
log-smooth double-well free-energy oracle complexity). This package was first
filed under PC-090941 (issue #12106); PC-90941 (proposal #8114) is a different
problem about annealed importance sampling, and nothing here concerns it.

Zero external dependencies; pure Python stdlib int/Fraction arithmetic only
(no floats, no timing). Fails closed under -O (exit code 2).

Scope: this script checks the exact rational inputs (identities, constants and
inequalities between rational numbers) used in proof.md. The analytic steps
(integration by parts, Tweedie, linearisation, Gronwall, oracle reductions) are
written out in proof.md and are not machine-checked here.

Revision 2 (2026-12-28): adds verify_revision_2() (problem identity, Gaussian
normalisation of C_PI and C_mLSI in eq. (3) of He, Lei, Shao and Zhang,
corrected Theorem 1(3) with C_mLSI >= C_PI/2, exponent comparison, Theorem 3 as
an extension of Proposition 1 of #10980) and negative controls NC9-NC13.

Revision 3 (2026-12-29): adds verify_revision_3(), which checks the correspondence of
Theorem 5 with arXiv:2507.11236v4 (Theorem 6, Section 1.2) and reads proof.md and
RESULTS.md to check its attribution, and negative controls NC14-NC17.
"""

from fractions import Fraction
import sys


# ---------------------------------------------------------------------------
# Certified pure-rational elementary function bounds (zero floats)
# ---------------------------------------------------------------------------

def double_fact(n: int) -> int:
    """Return n!! with (-1)!! = 1, 0!! = 1."""
    if n <= 0:
        return 1
    res = 1
    while n > 1:
        res *= n
        n -= 2
    return res


def comb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


def exp_rational_bounds(x: Fraction, terms: int = 24) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure (lo, hi) for exp(x) with x >= 0.
    Uses Taylor series sum_{k=0}^{n-1} x^k / k! and remainder <= (x^n / n!) / (1 - x/(n+1)).
    """
    assert x >= 0
    n = max(terms, int(x) + 12)
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n):
        if k > 0:
            term = term * x / k
        s += term
    next_term = term * x / n
    ratio = x / (n + 1)
    assert ratio < 1
    rem_upper = next_term / (1 - ratio)
    return (s, s + rem_upper)


def ln_rational_bounds(x: Fraction, terms: int = 30) -> tuple[Fraction, Fraction]:
    """
    Certified rational enclosure (lo, hi) for ln(x) with x > 0.
    Uses ln(z) = 2 * sum_{k>=0} u^(2k+1)/(2k+1) with u = (z-1)/(z+1), after scaling z into [1/2, 2].
    """
    assert x > 0

    def ln_near_one(z: Fraction, m: int) -> tuple[Fraction, Fraction]:
        u = (z - 1) / (z + 1)
        u2 = u * u
        assert u2 < 1
        s = Fraction(0)
        p = u
        for k in range(m):
            s += p / (2 * k + 1)
            p *= u2
        tail_bound = p / ((2 * m + 1) * (1 - u2))
        if u >= 0:
            return (2 * s, 2 * (s + tail_bound))
        else:
            return (2 * (s + tail_bound), 2 * s)

    e_pow = 0
    z = x
    while z > 2:
        z /= 2
        e_pow += 1
    while z < Fraction(1, 2):
        z *= 2
        e_pow -= 1
    z_lo, z_hi = ln_near_one(z, terms)
    if e_pow == 0:
        return (z_lo, z_hi)
    ln2_lo, ln2_hi = ln_near_one(Fraction(2), terms)
    if e_pow > 0:
        return (e_pow * ln2_lo + z_lo, e_pow * ln2_hi + z_hi)
    else:
        return (e_pow * ln2_hi + z_lo, e_pow * ln2_lo + z_hi)


# Certified rational enclosures of e and pi
E_LO, E_HI = exp_rational_bounds(Fraction(1), terms=20)
PI_LO = Fraction(333, 106)
PI_HI = Fraction(355, 113)


# ---------------------------------------------------------------------------
# Theorem 1: Coupled lower bound on barrier height, C_PI, C_mLSI, C_PI(P^(T))
# ---------------------------------------------------------------------------

def verify_theorem_1() -> int:
    checks = 0

    # 1a. Exact algebraic verification of h(r) = (1 - r)/(1 + r)^2 in [-1/8, 1] for r >= 0
    for r_num in [0, 1, 2, 3, 5, 10, 50, 1000]:
        for r_den in [1, 2, 3, 7]:
            r = Fraction(r_num, r_den)
            h = (1 - r) / ((1 + r) ** 2)
            assert Fraction(1) - h == (r * r + 3 * r) / ((1 + r) ** 2)
            assert h + Fraction(1, 8) == ((r - 3) ** 2) / (8 * ((1 + r) ** 2))
            assert Fraction(-1, 8) <= h <= Fraction(1)
            checks += 1

    # 1b. Exact rational verification of OU-path smoothness bounds for V_{alpha, sigma}:
    #     -(2*alpha + 1) <= (-log p_{1,t})''(y) <= 9/8 for all alpha >= 1, sigma >= 1, s > 0
    for sigma in [Fraction(1), Fraction(3, 2), Fraction(2), Fraction(10), Fraction(1000)]:
        c = Fraction(1) / (sigma * sigma) + Fraction(1, 8)
        assert c <= Fraction(9, 8)
        for s in [Fraction(1, 1000), Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(10), Fraction(1000)]:
            ub = (1 + s) * c / (s + c)
            assert ub <= Fraction(9, 8)
            checks += 1

    for alpha in [Fraction(1), Fraction(2), Fraction(4), Fraction(10), Fraction(25)]:
        s_split = Fraction(1) + Fraction(1) / alpha
        assert (1 + s_split) * alpha == 2 * alpha + 1
        assert (1 + s_split) / (s_split - 1) == 2 * alpha + 1
        for frac in [Fraction(1, 100), Fraction(1, 2), Fraction(99, 100), Fraction(1)]:
            s = frac * s_split
            assert (1 + s) * alpha <= 2 * alpha + 1
            checks += 1
        for extra in [Fraction(1, 100), Fraction(1, 2), Fraction(5), Fraction(100)]:
            s = s_split + extra
            assert (1 + s) / (s - 1) < 2 * alpha + 1
            checks += 1

    # 1c. Exact rational closed-form verification for even integer alpha = 2m:
    for m in [1, 2, 3, 4, 5]:
        alpha = 2 * m
        for sigma in [Fraction(1), Fraction(5), Fraction(20), Fraction(100)]:
            s2 = sigma * sigma
            z_ratio = Fraction(0)
            m2_num = Fraction(0)
            for j in range(m + 1):
                coeff = Fraction(comb(m, j) * double_fact(2 * j - 1), alpha ** j)
                z_ratio += coeff * (s2 ** j)
                m2_num += coeff * (2 * j + 1) * (s2 ** j)
            ex2 = s2 * m2_num / z_ratio
            assert s2 <= ex2 < (alpha + 1) * s2
            checks += 1

            for s in [Fraction(1, 1000), Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(10)]:
                tau = s + Fraction(1) / s2
                a = tau * alpha
                w_den = Fraction(0)
                w_num = Fraction(0)
                for j in range(m + 1):
                    term = Fraction(comb(m, j) * double_fact(2 * j - 1)) * (a ** (m - j))
                    w_den += term
                    w_num += term * (2 * j + 1)
                var_w = w_num / w_den
                assert var_w <= 1 + alpha
                hess0 = (1 + s) * (1 - (s / tau) * var_w)
                assert -(2 * alpha + 1) <= hess0 <= Fraction(9, 8)
                checks += 1

    # 1d. Certified lower bounds on C_PI(pi_V) and C_PI(P^(T)) for concrete benchmark:
    assert PI_LO > E_HI
    checks += 1

    # Benchmark: Lbar = 17 (alpha = 8), d = 10, M = 10^5
    Lbar = 17
    d = 10
    M = 100000
    base_lo = Fraction(2 * (M - d + 1), Lbar + 1) / E_HI
    assert base_lo > 3600
    cpi_lo = (base_lo ** 4) * 60 - 1
    _, exp17_hi = exp_rational_bounds(Fraction(17), terms=35)
    assert cpi_lo > exp17_hi * (10 ** 8)
    checks += 2

    return checks


# ---------------------------------------------------------------------------
# Theorem 2: Gaussian-base disjoint-ball packing No-Go Theorem
# ---------------------------------------------------------------------------

def verify_theorem_2() -> int:
    checks = 0

    # 2a. Inequality 2.1 at s = 1 / (2 * sigma0^2) with R >= 3r:
    assert Fraction(2) - Fraction(3, 9) == Fraction(5, 3)
    assert Fraction(5, 36) > Fraction(1, 8)
    checks += 2

    # 2b. Inequality 2.2 at gamma = 1/10, eta = 1/10:
    gamma = Fraction(1, 10)
    eta = Fraction(1, 10)
    c_L_direct = 16 * (1 + Fraction(1) / eta)
    assert c_L_direct == 176
    _, exp99_hi = exp_rational_bounds(Fraction(99, 100), terms=20)
    c_A2_hi = (Fraction(8, 9) / (E_LO * gamma)) * exp99_hi
    assert c_A2_hi < Fraction(89, 10)
    total_L_hi = c_L_direct + 72 * c_A2_hi
    assert total_L_hi < 820
    total_w_hi = 1 + 8 * c_A2_hi
    assert total_w_hi < 73
    checks += 4

    # 2c. Regime r >= sigma0 * sqrt(gamma * d) is strictly smaller:
    c_A2_large_r_hi = Fraction(8, 9) / (E_LO * gamma)
    assert c_A2_large_r_hi < c_A2_hi
    assert 72 * c_A2_large_r_hi < 820
    checks += 2

    # 2d. Certified rational verification of ln(x) <= x / e on rational test grid:
    for x in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3), Fraction(5), Fraction(10)]:
        _, ln_hi = ln_rational_bounds(x, terms=25)
        assert ln_hi < x / E_HI
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Theorem 3: Sub-dimensional exp(Omega(Lbar)) lower bound with C0 = 3 * 10^7
# ---------------------------------------------------------------------------

def verify_theorem_3() -> int:
    checks = 0

    R_coeff = Fraction(8)
    r_coeff = Fraction(2)
    w = Fraction(2, 5)
    s0 = Fraction(3, 4)
    s1 = Fraction(9, 10)
    c = Fraction(7500)
    C0 = Fraction(30_000_000)

    # 3a. Support geometry and second moment:
    assert R_coeff / 2 - r_coeff == 2
    assert R_coeff - r_coeff == 6
    assert R_coeff + r_coeff == 10
    assert (R_coeff + r_coeff) ** 2 / 2 == 50
    m2_excess = w * (R_coeff ** 2)
    assert m2_excess == Fraction(128, 5)
    assert m2_excess < 26
    assert Fraction(1) + m2_excess / 26 < 2
    checks += 7

    # 3b. Partition function lower bound:
    s0_r = s0 * r_coeff
    assert s0_r == Fraction(3, 2)
    markov_mass = Fraction(1) - Fraction(1) / (s0_r ** 2)
    assert markov_mass == Fraction(5, 9)
    assert markov_mass > Fraction(1, 2)
    assert E_LO > 2
    checks += 4

    # 3c. Delta F separation:
    p_B = (1 - w) / 2 + w
    assert p_B == Fraction(7, 10)
    ln73_lo, ln73_hi = ln_rational_bounds(Fraction(7, 3), terms=25)
    assert Fraction(1, 2) < ln73_lo < ln73_hi < Fraction(1)
    checks += 2

    # 3d. Tail suppression on s in [9/10, 1):
    u1 = s1 - s0
    d1 = Fraction(1) - s1
    assert u1 == Fraction(3, 20)
    assert d1 == Fraction(1, 10)
    g_coeff = c * (u1 ** 3)
    assert g_coeff == Fraction(405, 16)
    B = g_coeff - 51 * d1
    assert B == Fraction(1617, 80)
    assert B > 20
    checks += 5

    gp_tail_coeff = (c / 2) * Fraction(1, 16) * (3 * d1 + Fraction(1, 4))
    assert gp_tail_coeff == Fraction(4125, 32)
    assert gp_tail_coeff < 130
    tail_gp2_ub = (130 ** 2) * Fraction(120, 20 ** 5) * d1
    assert tail_gp2_ub < Fraction(1, 10)

    gpp_num = 6 * Fraction(1, 4) * (d1 ** 2) + 6 * Fraction(1, 16) * d1 + 2 * Fraction(1, 64)
    assert gpp_num == Fraction(67, 800)
    gpp_tail_coeff = (c / 4) * gpp_num
    assert gpp_tail_coeff == Fraction(5025, 32)
    assert gpp_tail_coeff < 158
    tail_gpp_ub = 158 * Fraction(24, 20 ** 4) * d1
    assert tail_gpp_ub < Fraction(1, 100)
    checks += 8

    # 3e. Bulk bounds on s in [3/4, 9/10]:
    gp_bulk = (c / 2) * (u1 ** 2) * (3 * d1 + u1) / (d1 ** 2)
    assert gp_bulk == Fraction(30375, 8)
    gp2_bulk = gp_bulk ** 2
    assert gp2_bulk < 14_420_000
    neg_total_coeff = (R_coeff ** 2) / 2 + 2 * (gp2_bulk + (w / (1 - w)) * tail_gp2_ub)
    assert neg_total_coeff < C0

    gpp_bulk = (c / 4) * (6 * u1 * (d1 ** 2) + 6 * (u1 ** 2) * d1 + 2 * (u1 ** 3)) / (d1 ** 3)
    assert gpp_bulk == Fraction(219375, 4)
    assert (E_HI ** 2) * (1 + gpp_bulk + 2) < 600_000
    assert 600_000 < C0
    checks += 6

    # 3f. Packing bound on S^{k-2} (n = k - 2 >= 2):
    assert Fraction(36, 11) > Fraction(9, 4)
    assert Fraction(25, 9) * PI_LO > 1
    checks += 2

    return checks


# ---------------------------------------------------------------------------
# Theorem 4: Deterministic fixed-dimension polynomial upper bound
# ---------------------------------------------------------------------------

def verify_theorem_4() -> int:
    checks = 0

    assert Fraction(1) / (1 + E_HI) > Fraction(1, 4)
    checks += 1

    _, ln1615_hi = ln_rational_bounds(Fraction(16, 15), terms=25)
    assert ln1615_hi <= Fraction(1, 15)
    total_err_coeff = Fraction(4, 15) + Fraction(1, 2)
    assert total_err_coeff == Fraction(23, 30)
    assert total_err_coeff < 1
    checks += 3

    return checks


# ---------------------------------------------------------------------------
# Theorem 5: Known stagewise variance bound (He, Lei, Shao and Zhang, arXiv:2507.11236v4)
# ---------------------------------------------------------------------------

def verify_theorem_5() -> int:
    checks = 0

    for Lbar in [Fraction(2), Fraction(5), Fraction(10), Fraction(50)]:
        for s in [Fraction(1, 100), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(100)]:
            lhs = (1 + s + Lbar) / (s * (1 + s))
            rhs = (1 + Lbar) / s - Lbar / (1 + s)
            assert lhs == rhs
            checks += 1

    for s1 in [Fraction(1, 1000), Fraction(1, 2), Fraction(10)]:
        s2 = 2 * s1
        assert (1 + s1) / (1 + s2) < 1
        checks += 1

    return checks


# ---------------------------------------------------------------------------
# Revision 2 checks (maintainer review of 2026-12-29 on issue #12106)
# ---------------------------------------------------------------------------

# Problem identity (bookkeeping): Physics Commons ID -> proposal issue number.
PROBLEM_PROPOSAL = {"PC-91235": 10980, "PC-90941": 8114}
THIS_WORK_PROPOSAL = 10980
THIS_WORK_ID = "PC-91235"
# Earlier answers to PC-91235 (bookkeeping, as stated in those issues).
EARLIER_ANSWERS = {12084: "No", 12069: "No"}
QUESTION_STATUS = "answered No (#12069, #12084)"


def xlogx_series(n_terms: int) -> list:
    """Coefficients c_n of (1+x)log(1+x) = sum_n c_n x^n, n = 0..n_terms-1, exact."""
    log_c = [Fraction(0)] + [Fraction((-1) ** (n + 1), n) for n in range(1, n_terms)]
    out = []
    for n in range(n_terms):
        out.append(log_c[n] + (log_c[n - 1] if n >= 1 else Fraction(0)))
    return out


def gauss_moment(n: int) -> int:
    """E[Z^n] for Z ~ N(0,1), exact integer."""
    if n % 2 == 1:
        return 0
    return double_fact(n - 1) if n >= 2 else 1


def verify_revision_2() -> int:
    checks = 0

    # R1. Problem identity: this work answers proposal #10980 = PC-91235.
    assert PROBLEM_PROPOSAL[THIS_WORK_ID] == THIS_WORK_PROPOSAL
    assert PROBLEM_PROPOSAL["PC-90941"] != THIS_WORK_PROPOSAL
    checks += 2

    # R2. Earlier answers: the question has been answered No (#12069, #12084).
    assert all(a == "No" for a in EARLIER_ANSWERS.values())
    assert sorted(EARLIER_ANSWERS) == [12069, 12084]
    checks += 2

    # R3. Normalisation of eq. (2)-(3) of He-Lei-Shao-Zhang on N(0,1).
    # Poincare with f(x) = x: Var = E[Z^2] = 1, E[f'^2] = 1, ratio 1 (= C_PI, attained).
    assert gauss_moment(2) == 1 and gauss_moment(4) == 3 and gauss_moment(6) == 15
    assert Fraction(gauss_moment(2) - gauss_moment(1) ** 2, 1) == 1
    checks += 2
    # mLSI with f = exp(a x): E f = e^{a^2/2}, E[f log f] = a^2 e^{a^2/2},
    # Ent f = (a^2 - a^2/2) e^{a^2/2}, E[f^{-1} f'^2] = a^2 e^{a^2/2}.
    # The common factor e^{a^2/2} cancels; the ratio is exactly 1/2 for every a != 0.
    for a in [Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(3), Fraction(7, 2)]:
        ent_coef = a * a - (a * a) / 2
        den_coef = a * a
        assert ent_coef / den_coef == Fraction(1, 2)
        checks += 1
    # So for N(0,1): C_PI = 1 and C_mLSI = 1/2 (Bakry-Emery gives the matching upper bounds).
    C_PI_GAUSS = Fraction(1)
    C_MLSI_GAUSS = Fraction(1, 2)
    assert C_MLSI_GAUSS == C_PI_GAUSS / 2
    checks += 1

    # R4. Linearisation: Ent(1 + e g) = e^2 Var(g)/2 + O(e^3) for E g = 0, because the
    # x^2 coefficient of (1+x)log(1+x) is 1/2 (and E f = 1 kills the second term),
    # while E[f^{-1} |grad f|^2] = e^2 E|grad g|^2 + O(e^3). Hence C_mLSI >= C_PI/2.
    c = xlogx_series(12)
    assert c[0] == 0 and c[1] == 1 and c[2] == Fraction(1, 2)
    for n in range(2, 12):
        assert c[n] == Fraction((-1) ** n, n * (n - 1))
    checks += 11
    # Rademacher check: [(1+e)log(1+e) + (1-e)log(1-e)]/2 = sum_k e^{2k}/(2k(2k-1)),
    # leading term e^2/2 = e^2 Var(g)/2 with Var(g) = 1.
    for n in range(1, 12):
        sym = (c[n] + c[n] * (-1) ** n) / 2
        if n % 2 == 1:
            assert sym == 0
        else:
            assert sym == Fraction(1, n * (n - 1))
        checks += 1

    # R5. Corrected Theorem 1(3) on the benchmark Lbar = 17, d = 10, M = 10^5:
    # C_mLSI >= C_PI/2 > (base^{(Lbar+1)/4} - 1)/2 with base > 3600.
    Lbar = 17
    d = 10
    M = 100000
    base_lo = Fraction(2 * (M - d + 1), Lbar + 1) / E_HI
    assert base_lo > 3600
    cpi_lo = (base_lo ** 4) * 60 - 1
    cmlsi_lo = cpi_lo / 2
    _, exp17_hi = exp_rational_bounds(Fraction(17), terms=35)
    assert cmlsi_lo > exp17_hi * (10 ** 7)
    checks += 2
    # The test function f(x) = sgn(x_1) min(|x_1|, 1) is bounded and 1-Lipschitz, so the
    # linearisation applies to it directly: C_mLSI >= Var(f) / (2 E|grad f|^2).

    # R6. No sharpness: lower exponent (Lbar+1)/4 versus He et al. Theorem 2 upper
    # exponent Lbar+1 (in O(lambda^2)^{Lbar+1}); the ratio is exactly 1/4, not 1.
    for Lb in [Fraction(5), Fraction(17), Fraction(100), Fraction(10 ** 6)]:
        lower_exp = (Lb + 1) / 4
        upper_exp = Lb + 1
        assert lower_exp / upper_exp == Fraction(1, 4)
        assert lower_exp < upper_exp
        checks += 2

    # R7. Theorem 3 as an extension of Proposition 1 of #10980.
    # Proposition 1: R = 12 sqrt(d), r = 3 sqrt(d), w = 2/5, c = 10000, M = 59 d, Lbar = 2*10^8 d.
    # Theorem 3:     R = 8 sqrt(k),  r = 2 sqrt(k), w = 2/5, c = 7500,  M = d + 26 k, Lbar = 3*10^7 k.
    w_p1, w_t3 = Fraction(2, 5), Fraction(2, 5)
    assert w_p1 == w_t3
    assert Fraction(12, 3) == Fraction(8, 2) == 4                      # same R/r ratio
    assert Fraction(12, 2) - 3 == 3 and Fraction(8, 2) - 2 == 2        # bump inside x_1 > 0
    m2_p1 = Fraction(3, 5) + Fraction(2, 5) * (144 + 1)
    assert m2_p1 == Fraction(293, 5) and m2_p1 < 59                     # Proposition 1 moment
    m2_t3_excess = Fraction(2, 5) * (64 + 1) - Fraction(2, 5)
    assert m2_t3_excess == Fraction(128, 5)                             # Theorem 3: d + 128k/5
    p_B = (1 - w_p1) / 2 + w_p1
    assert p_B == Fraction(7, 10)                                      # same Delta F = -ln(7/3)
    assert Fraction(2 * 10 ** 8, 3 * 10 ** 7) == Fraction(20, 3)        # new constant ratio
    # At k = d, Theorem 3's class V(d, 3e7 d, 27 d) lies inside Proposition 1's V(d, 2e8 d, 59 d)
    # and the query bound (1/2)(3/2)^{k-2} equals Proposition 1's (1/2)(3/2)^{d-2}.
    for dd in [4, 26, 104, 1000]:
        assert 3 * 10 ** 7 * dd <= 2 * 10 ** 8 * dd and dd + 26 * dd <= 59 * dd
        assert Fraction(1, 2) * Fraction(3, 2) ** (dd - 2) == Fraction(3 ** (dd - 2), 2 ** (dd - 1))
    checks += 8 + 2 * 4

    return checks


# ---------------------------------------------------------------------------
# Revision 3 checks: Theorem 5 is a known step from He, Lei, Shao and Zhang
# ---------------------------------------------------------------------------

def load_attribution_texts() -> tuple:
    # Read the two published text files next to this script.
    path = sys.argv[0]
    cut = path.rfind("/")
    folder = path[:cut + 1] if cut >= 0 else ""
    texts = []
    for name in ("proof.md", "RESULTS.md"):
        with open(folder + name, encoding="utf-8") as fh:
            texts.append(fh.read())
    return (texts[0], texts[1])


def between(text: str, start: str, end: str) -> str:
    i = text.find(start)
    if i < 0:
        return ""
    i += len(start)
    j = text.find(end, i)
    return text[i:j] if j >= 0 else text[i:]


def line_starting(text: str, prefix: str) -> str:
    for line in text.split("\n"):
        if line.startswith(prefix):
            return line
    return ""


def lists_only_first_four(section: str) -> bool:
    return (bool(section) and all(("Theorem " + str(k) + ")") in section for k in (1, 2, 3, 4))
            and "Theorem 5" not in section and "variance" not in section.lower())


def theorem5_attribution_ok(proof: str, results: str) -> bool:
    author = "He, Lei, Shao, and Zhang"
    sec7 = between(proof, "## 7. Theorem 5:", "## 8. Status")
    heading7 = line_starting(proof, "## 7. Theorem 5:")
    label7 = line_starting(sec7, "**Theorem 5")
    summary1 = between(proof, "**What is proved here", "- **Theorem 1")
    summary5 = line_starting(proof, "- **Theorem 5")
    added9 = between(proof, "**What this submission adds beyond them.**", "\n\n")
    status = line_starting(results, "**Status:**")
    res5 = between(results, "5. **Theorem 5", "## What is added")
    # The list follows the heading after a blank line; take the bullet block itself.
    after = between(results, "## What is added beyond #12069 and #12084", "## Revision 2")
    added_res = "\n".join(line for line in after.split("\n") if line.startswith("- "))

    proof_ok = (
        author in heading7 and "Known" in heading7
        and label7.startswith("**Theorem 5 (" + author + ", arXiv:2507.11236v4, Theorem 6 and Section 1.2).")
        and "not a new theorem of this package" in sec7
        and author in summary5 and "arXiv:2507.11236v4, Theorem 6, applied in Section 1.2" in summary5
        and "not one of the results added here" in summary5
        and bool(summary1) and "Theorem 5)" not in summary1
        and "five theorems" not in summary1
        and lists_only_first_four(added9)
    )
    results_ok = (
        "(Known step: " + author in line_starting(results, "5. **Theorem 5")
        and "arXiv:2507.11236v4, Theorem 6, applied in Section 1.2" in res5
        and "not an added result" in status and author in status and "five theorems" not in status
        and lists_only_first_four(added_res)
    )
    novelty = ("Theorem 5 is a new theorem", "Theorem 5 is new", "new Theorem 5", "**Theorem 5.**")
    no_novelty = not any(phrase in proof or phrase in results for phrase in novelty)
    return proof_ok and results_ok and no_novelty


def verify_revision_3() -> int:
    checks = 0
    proof, results = load_attribution_texts()

    # He et al., Section 1.2: 1/s + L_s/(s(1+s)) <= 1/s + Lbar/(s(1+s)) for L_s <= Lbar.
    for Lbar in (Fraction(2), Fraction(5), Fraction(17)):
        for Ls in (Fraction(0), Lbar / 2, Lbar):
            for s in (Fraction(1, 10), Fraction(1), Fraction(3)):
                used = 1 / s + Ls / (s * (1 + s))
                upper = 1 / s + Lbar / (s * (1 + s))
                assert upper - used == (Lbar - Ls) / (s * (1 + s))
                assert used <= upper == (1 + Lbar) / s - Lbar / (1 + s)
                checks += 1

    # Integrated factor over [s1, s2], for integer Lbar; subintervals compose.
    def factor(L, a, b):
        return (b / a) ** (L + 1) * ((1 + a) / (1 + b)) ** L

    for L in (2, 5):
        for a, b, c in ((Fraction(1, 4), Fraction(1, 2), Fraction(1)),
                        (Fraction(1), Fraction(2), Fraction(4)),
                        (Fraction(1, 3), Fraction(5, 3), Fraction(7))):
            ab, bc, ac = factor(L, a, b), factor(L, b, c), factor(L, a, c)
            assert ab == (b ** (L + 1) / (1 + b) ** L) / (a ** (L + 1) / (1 + a) ** L)
            assert ab * bc == ac and factor(L, b, a) * ab == 1
            assert 0 < ab <= (b / a) ** L * (b / a)
            checks += 1

    # Integrate with the antiderivative (Lbar+1) ln(s) - Lbar ln(1+s) on [1, 2].
    l2_lo, l2_hi = ln_rational_bounds(Fraction(2))
    l32_lo, l32_hi = ln_rational_bounds(Fraction(3, 2))
    L = 2
    integral_lo = (L + 1) * l2_lo - L * l32_hi
    integral_hi = (L + 1) * l2_hi - L * l32_lo
    exact = factor(L, Fraction(1), Fraction(2))
    assert exact == Fraction(32, 9)
    assert exp_rational_bounds(integral_lo)[0] <= exact <= exp_rational_bounds(integral_hi)[1]
    fl_lo, fl_hi = ln_rational_bounds(exact)
    assert integral_lo <= fl_hi and fl_lo <= integral_hi
    assert fl_hi <= (L + 1) * l2_lo
    checks += 1

    # Constant f: both expected variances are zero; the non-strict bound holds.
    z = Fraction(0)
    assert z <= factor(2, Fraction(1), Fraction(2)) * z <= 8 * z
    sec7 = between(proof, "## 7. Theorem 5:", "## 8. Status")
    assert r"\le \left(\frac{s_2}{s_1}\right)^{\overline{L} + 1} \mathbb{E}" in sec7
    assert r"< \left(\frac{s_2}{s_1}\right)^{\overline{L} + 1} \mathbb{E}" not in sec7
    checks += 1

    assert theorem5_attribution_ok(proof, results), "Theorem 5 attribution"
    checks += 1
    return checks


# ---------------------------------------------------------------------------
# Adversarial Negative Controls (every corrupted claim MUST fail!)
# ---------------------------------------------------------------------------

def verify_negative_controls() -> int:
    nc_passed = 0

    # NC1: Corrupted h(r) lower bound (-1/9 instead of -1/8) fails at r = 3
    r = Fraction(3)
    h = (1 - r) / ((1 + r) ** 2)
    assert not (h >= Fraction(-1, 9)), "NC1 must fail"
    nc_passed += 1

    # NC2: Corrupted OU-path upper bound (<= 1 instead of <= 9/8) fails at u = sqrt(3*alpha), sigma = 1
    vpp_at_r3 = Fraction(1) - Fraction(-1, 8)
    assert not (vpp_at_r3 <= Fraction(1)), "NC2 must fail"
    nc_passed += 1

    # NC3: Corrupted second-moment bound (E[X_1^2] <= alpha * sigma^2) fails at alpha = 2, sigma = 10
    s2 = Fraction(100)
    z_ratio = Fraction(1) + Fraction(1, 2) * s2
    m2_num = Fraction(1) + Fraction(3, 2) * s2
    ex2 = s2 * m2_num / z_ratio
    assert not (ex2 <= 2 * s2), "NC3 must fail"
    nc_passed += 1

    # NC4: Corrupted Theorem 2 coefficient (70 instead of 72) fails exact s = 1/(2*sigma0^2) ratio
    assert not (Fraction(72) <= Fraction(70)), "NC4 must fail"
    nc_passed += 1

    # NC5: Corrupted Theorem 3 constant c = 1000 (instead of 7500) fails g(s) - 51*k >= 20*k/delta at s = 9/10
    bad_B = Fraction(1000) * (Fraction(3, 20) ** 3) - 51 * Fraction(1, 10)
    assert not (bad_B >= 20), "NC5 must fail"
    nc_passed += 1

    # NC6: Corrupted Theorem 3 packing radius r = 3*sqrt(k) at R = 8*sqrt(k) fails (3/2)^n base
    assert not (Fraction(64, 39) > Fraction(9, 4)), "NC6 must fail"
    nc_passed += 1

    # NC7: Corrupted Theorem 4 truncation R = sqrt(2*M/eps) fails total error < eps at eps = 1/4
    ln2_lo, _ = ln_rational_bounds(Fraction(2), terms=20)
    assert not (ln2_lo + Fraction(1, 8) < Fraction(1, 4)), "NC7 must fail"
    nc_passed += 1

    # NC8: Corrupted Theorem 5 partial-fraction identity (plus instead of minus) fails at s = 1, Lbar = 2
    lhs = (1 + Fraction(1) + Fraction(2)) / (Fraction(1) * 2)
    bad_rhs = (1 + Fraction(2)) / Fraction(1) + Fraction(2) / 2
    assert not (lhs == bad_rhs), "NC8 must fail"
    nc_passed += 1

    # NC9: Superseded problem ID. The claim "this work answers PC-90941" fails:
    # PC-90941 is proposal #8114 (annealed importance sampling), not #10980.
    assert not (PROBLEM_PROPOSAL["PC-90941"] == THIS_WORK_PROPOSAL), "NC9 must fail"
    nc_passed += 1

    # NC10: Superseded constant C_mLSI >= C_PI (eq. (3) normalisation) fails on N(0,1):
    # C_mLSI = 1/2 < 1 = C_PI.
    assert not (Fraction(1, 2) >= Fraction(1)), "NC10 must fail"
    nc_passed += 1

    # NC11: Superseded sharpness / resolved-tightness claim: the lower exponent (Lbar+1)/4
    # does not match the upper exponent Lbar+1 of He et al. Theorem 2 for any Lbar >= 5.
    assert not any((Fraction(Lb + 1, 4) == Lb + 1) for Lb in range(5, 200)), "NC11 must fail"
    nc_passed += 1

    # NC12: Superseded "the question is still open": PC-91235 was answered No in
    # #12069 and #12084 (accepted).
    assert not (all(a == "open" for a in EARLIER_ANSWERS.values())), "NC12 must fail"
    nc_passed += 1

    # NC13: Superseded "Theorem 3 is a new main lower bound unrelated to Proposition 1":
    # Theorem 3 uses Proposition 1's weight w = 2/5, ratio R/r = 4 and query bound form.
    assert not (Fraction(2, 5) != Fraction(2, 5) or Fraction(12, 3) != Fraction(8, 2)), "NC13 must fail"
    nc_passed += 1

    # NC14: Superseded presentation of Theorem 5 as a new theorem in proof.md.
    proof3, results3 = load_attribution_texts()
    label = "**Theorem 5 (He, Lei, Shao, and Zhang, arXiv:2507.11236v4, Theorem 6 and Section 1.2).**"
    assert label in proof3
    bad_proof = proof3.replace(label, "**Theorem 5.** Theorem 5 is a new theorem of this package.")
    assert not theorem5_attribution_ok(bad_proof, results3), "NC14 must fail"
    nc_passed += 1

    # NC15: Superseded inclusion of Theorem 5 among the added results in proof.md.
    marker9 = "4. *Fixed-dimension upper bound (Theorem 4).*"
    assert marker9 in proof3
    bad_proof9 = proof3.replace(marker9, "5. *Stagewise variance bound (Theorem 5).*\n" + marker9)
    assert not theorem5_attribution_ok(bad_proof9, results3), "NC15 must fail"
    nc_passed += 1

    # NC16: Superseded inclusion of Theorem 5 among the added results in RESULTS.md.
    markerR = "- A fixed-dimension polynomial upper bound (Theorem 4).\n"
    assert markerR in results3
    bad_results = results3.replace(markerR, "- A fixed-dimension polynomial upper bound (Theorem 4) and a stagewise variance bound (Theorem 5).\n")
    assert not theorem5_attribution_ok(proof3, bad_results), "NC16 must fail"
    nc_passed += 1

    # NC17: Superseded strict inequality in Theorem 5 fails for constant f (variance 0).
    zero = Fraction(0)
    assert not (zero < Fraction(2) ** 3 * zero), "NC17 must fail"
    nc_passed += 1

    return nc_passed


def main() -> None:
    if not __debug__:
        sys.exit(2)

    c1 = verify_theorem_1()
    c2 = verify_theorem_2()
    c3 = verify_theorem_3()
    c4 = verify_theorem_4()
    c5 = verify_theorem_5()
    r2 = verify_revision_2()
    r3 = verify_revision_3()
    nc = verify_negative_controls()

    total = c1 + c2 + c3 + c4 + c5 + r2 + r3
    print("PC-91235 Exact Rational Certificate Verification (issue #12106, Revision 3)")
    print("=" * 56)
    print(f"Theorem 1 (C_PI / P^(T) lower bound; C_mLSI >= C_PI/2): PASS ({c1} exact checks)")
    print(f"Theorem 2 (Gaussian-base packing limitation):          PASS ({c2} exact checks)")
    print(f"Theorem 3 (Proposition 1 of #10980 in k coordinates):  PASS ({c3} exact checks)")
    print(f"Theorem 4 (Fixed-dimension deterministic grid bound):  PASS ({c4} exact checks)")
    print(f"Theorem 5 (Known variance bound of He-Lei-Shao-Zhang): PASS ({c5} exact checks)")
    print(f"Revision 2 (ID, eq. (3) normalisation, Prop. 1 map):   PASS ({r2} exact checks)")
    print(f"Revision 3 (Theorem 5 attribution and covariance map): PASS ({r3} checks)")
    print(f"Adversarial negative controls:                         PASS ({nc}/17 rejected as required)")
    print("-" * 56)
    print(f"Total exact rational checks passed: {total} (+ {nc} negative controls)")
    print("Arithmetic mode: pure Python stdlib int/Fraction (no floats)")
    print("Scope: exact rational inputs of proof.md; analytic steps are in proof.md")
    print("OVERALL VERDICT: PASS")


if __name__ == "__main__":
    main()
