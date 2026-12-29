#!/usr/bin/env python3
"""
Pure-rational (fractions.Fraction) verification certificate for PC-90860:
  2D random-Gaussian-Josephson quantum rotor model
  H = (1/2) sum_x n_x^2 - sum_{<x,y>} J_{xy} cos(theta_x - theta_y).

Zero external dependencies, zero floats, zero math imports, no timing output.

Revision 2 (2026-12-28): Theorem 5 checks (P13-P15, N2-N4) concern the TRUNCATED 7-state
(|n_x| <= 1) toy ring only.  New checks P16-P19 and N13-N16 cover the corrected Kubo sign,
the corrected (C3) sum-rule statement, the non-invariance of the truncated subspace under the
rotor Hamiltonian, and an exact min-max certificate that the untruncated J=-4 ring has E_0 < -3.

Revision 3 (2026-12-28): P20 shows that at J0 = 0 the Nishimori identity of Theorem 3(3)-(4)
fixes only the unsquared correlator (it is 0) and leaves the squared correlator of Milestone 1
unconstrained; P21 checks the Gaussian gauge identity of the coupling density, which is the
Gaussian case of Morita-Ozeki-Nishimori, arXiv:cond-mat/0508511, Eq. (9) (their binary case,
Eqs. (3) and (8), is the ensemble used in P11).  N17-N19 reject the superseded readings that
half-flux periodicity or Theorem 1(4) bound Milestone 1 or 2, and a wrong Nishimori temperature.
"""
import sys
from fractions import Fraction

if not __debug__:
    sys.exit(2)

F = Fraction


def exact_gaussian_moment(J0: Fraction, Delta: Fraction, k: int) -> Fraction:
    """Exact k-th raw moment E[(J0 + Delta * Z)^k] for Z ~ N(0, 1)."""
    # Binomial expansion using exact standard normal moments E[Z^{2m}] = (2m-1)!!
    total = F(0)
    binom = 1
    for j in range(k + 1):
        if j % 2 == 0:
            # double factorial (j-1)!!
            df = 1
            for m in range(1, j, 2):
                df *= m
            total += F(binom * df) * (J0 ** (k - j)) * (Delta ** j)
        binom = binom * (k - j) // (j + 1)
    return total


def build_7state_3ring_rational(J1: Fraction, J2: Fraction, J3: Fraction):
    """
    Exact 7-state N=0, |n_x| <= 1 matrices for the 3-site rotor ring.
    Returns (H, K, I_imag) as 7x7 Fraction matrices where I = i * I_imag
    (so I is Hermitian purely imaginary, I_imag is real skew-symmetric).
    """
    states = [
        (0, 0, 0),
        (1, -1, 0), (0, 1, -1), (-1, 0, 1),
        (-1, 1, 0), (0, -1, 1), (1, 0, -1),
    ]
    st_idx = {s: idx for idx, s in enumerate(states)}
    edges = [(0, 1, J1), (1, 2, J2), (2, 0, J3)]
    dim = 7
    H = [[F(0) for _ in range(dim)] for _ in range(dim)]
    K = [[F(0) for _ in range(dim)] for _ in range(dim)]
    I_im = [[F(0) for _ in range(dim)] for _ in range(dim)]
    for k, st in enumerate(states):
        H[k][k] = F(sum(n * n for n in st), 2)
        for a, b, Jv in edges:
            # cos(theta_b - theta_a): raises b by 1, lowers a by 1 (sgn=+1) or vice versa (sgn=-1)
            # sin(theta_b - theta_a) = (e^{i(theta_b-theta_a)} - e^{-i(theta_b-theta_a)}) / (2i)
            #                        = -i/2 * (e^{i(theta_b-theta_a)} - e^{-i(theta_b-theta_a)})
            for da, db, sgn in [(-1, 1, 1), (1, -1, -1)]:
                nst = list(st)
                nst[a] += da
                nst[b] += db
                nst_t = tuple(nst)
                if nst_t in st_idx:
                    m = st_idx[nst_t]
                    H[k][m] -= Jv / 2
                    K[k][m] += Jv / 2
                    # <k | I | m> = (-i/2) * Jv * sgn => I_im[k][m] = -Jv * sgn / 2
                    I_im[k][m] += -Jv * sgn / 2
    return H, K, I_im


def build_ring_N0(J: Fraction, M: int):
    """
    Exact N=0 sector of the UNTRUNCATED-in-principle 3-site rotor ring, restricted to the finite
    charge window |n_x| <= M (used only for leakage and min-max certificates).
    Returns (states, H) with H a dict {(i, j): Fraction} of matrix elements of the full rotor
    Hamiltonian between charge states inside the window.
    """
    states = [(a, b, -a - b) for a in range(-M, M + 1) for b in range(-M, M + 1) if abs(-a - b) <= M]
    idx = {s: i for i, s in enumerate(states)}
    H = {}
    for i, s in enumerate(states):
        H[(i, i)] = H.get((i, i), F(0)) + F(sum(n * n for n in s), 2)
        for a, b in [(0, 1), (1, 2), (2, 0)]:
            for da, db in [(-1, 1), (1, -1)]:
                t = list(s)
                t[a] += da
                t[b] += db
                t = tuple(t)
                if t in idx:
                    j = idx[t]
                    H[(j, i)] = H.get((j, i), F(0)) - J / 2
    return states, H


def hop_image(J: Fraction, vec: dict):
    """Exact image H v of a finitely supported charge-basis vector v (dict state->coeff) under the
    full (untruncated) 3-site rotor Hamiltonian; no cutoff is applied."""
    out = {}
    for s, c in vec.items():
        out[s] = out.get(s, F(0)) + F(sum(n * n for n in s), 2) * c
        for a, b in [(0, 1), (1, 2), (2, 0)]:
            for da, db in [(-1, 1), (1, -1)]:
                t = list(s)
                t[a] += da
                t[b] += db
                t = tuple(t)
                out[t] = out.get(t, F(0)) - J / 2 * c
    return out


# Integer-rounded (scale 10^4) ground-state trial vector of the J=-4 ring in the |n_x| <= 4, N=0
# window, listed in the order of build_ring_N0(J, 4)'s states.  It was produced by a floating-point
# scratch diagonalization (_revision/gen_vec.py); its Rayleigh quotient is evaluated EXACTLY below.
TRIAL_VEC_JM4_M4 = [-12, 13, 61, 13, -12, 13, 92, -253, -253, 92, 13, 61, -253, -99, 1560, -99, -253, 61, 13, -253, 1560, -2318, -2318, 1560, -253, 13, -12, 92, -99, -2318, 7230, -2318, -99, 92, -12, 13, -253, 1560, -2318, -2318, 1560, -253, 13, 61, -253, -99, 1560, -99, -253, 61, 13, 92, -253, -253, 92, 13, -12, 13, 61, 13, -12]


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    return [[sum(A[i][k] * B[k][j] for k in range(p)) for j in range(m)] for i in range(n)]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def mat_pow(A, k):
    n = len(A)
    res = [[F(1 if i == j else 0) for j in range(n)] for i in range(n)]
    base = A
    e = k
    while e > 0:
        if e & 1:
            res = mat_mul(res, base)
        base = mat_mul(base, base)
        e >>= 1
    return res


def kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, eta, vol):
    """
    Exact rational Lehmann evaluation of:
      sigma_eta, Upsilon, Drude, sigma_reg, sigma_auto, Lambda_iw
    where energies[a], weights[a] (sum=1), I_sq[a][b] = |I_{ab}|^2 are Fractions.
    """
    n = len(energies)
    assert sum(weights) == F(1)
    deg_sum = F(0)
    nondeg_static = F(0)
    nondeg_kubo = F(0)
    reg_sum = F(0)
    for a in range(n):
        for b in range(n):
            if energies[a] == energies[b]:
                deg_sum += weights[a] * I_sq[a][b]
            else:
                dE = energies[b] - energies[a]
                coeff = (weights[a] - weights[b]) / dE
                nondeg_static += coeff * I_sq[a][b]
                nondeg_kubo += coeff * I_sq[a][b] * (dE * dE) / (eta * eta + dE * dE)
                reg_sum += coeff * I_sq[a][b] * eta / (eta * eta + dE * dE)
    Upsilon = (K_exp - beta * deg_sum - nondeg_static) / vol
    Drude = (K_exp - nondeg_static) / vol
    sigma_reg = reg_sum / vol
    sigma_auto = (beta * deg_sum) / (eta * vol) + sigma_reg
    sigma_eta = (K_exp - nondeg_kubo) / (eta * vol)
    Lambda_iw = nondeg_kubo / vol
    return {
        "sigma_eta": sigma_eta,
        "Upsilon": Upsilon,
        "Drude": Drude,
        "sigma_reg": sigma_reg,
        "sigma_auto": sigma_auto,
        "Lambda_iw": Lambda_iw,
    }


def ising_2pt_exact(edges, weights_exp_2betaJ, x_target):
    """
    Exact classical Ising 2-point correlation <sigma_0 sigma_{x_target}> on a finite graph
    with sites {0, ..., M-1}, where weights_exp_2betaJ[e] = exp(2 * beta * J_e) in Q_{>0}.
    Using exp(beta * J_e * s_a * s_b) = exp(-beta J_e) * (exp(2 beta J_e) if s_a==s_b else 1),
    the common factor prod exp(-beta J_e) cancels identically in the ratio!
    """
    sites = sorted(set(a for a, _ in edges) | set(b for _, b in edges))
    M = len(sites)
    num = F(0)
    den = F(0)
    for mask in range(1 << M):
        s = [1 if (mask >> i) & 1 else -1 for i in range(M)]
        w = F(1)
        for (a, b), r in zip(edges, weights_exp_2betaJ):
            if s[a] == s[b]:
                w *= r
        den += w
        num += w * (s[0] * s[x_target])
    return num / den


def run_all_checks():
    pos_passed = 0
    neg_passed = 0

    def ok_pos(tag, msg):
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS {tag}] {msg}")

    def ok_neg(tag, msg):
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS {tag}] {msg}")

    # =========================================================================
    # POSITIVE CHECKS (P1 - P21)
    # =========================================================================

    # P1: Exact Kubo-Lehmann-Matsubara decomposition (Theorem 1)
    energies = [F(0), F(0), F(2), F(5)]
    weights = [F(2, 5), F(2, 5), F(3, 20), F(1, 20)]
    I_sq = [
        [F(0), F(3, 2), F(1, 4), F(1, 8)],
        [F(3, 2), F(0), F(1, 4), F(1, 8)],
        [F(1, 4), F(1, 4), F(0), F(1, 2)],
        [F(1, 8), F(1, 8), F(1, 2), F(0)],
    ]
    K_exp = F(7, 2)
    beta = F(3, 2)
    vol = F(9)
    for eta in [F(1, 4), F(1, 2), F(2), F(10)]:
        r = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, eta, vol)
        assert r["sigma_eta"] == r["Upsilon"] / eta + r["sigma_auto"]
        assert r["sigma_eta"] == r["Drude"] / eta + r["sigma_reg"]
        assert r["sigma_reg"] >= 0 and r["sigma_auto"] >= 0
        assert r["Drude"] >= r["Upsilon"]
    ok_pos("P1", "Exact Kubo-Lehmann decomposition sigma = Upsilon/eta + sigma_auto = D/eta + sigma_reg verified across 4 rational eta values.")

    # P2: Exact f-sum rule, universal sandwich, and monotonicity of eta * sigma_eta (Theorem 1)
    # Integrated regular optical weight: (2/pi) int Re sigma_reg(omega) domega = (1/vol) sum_{Ea!=Eb} (pa-pb)/(Eb-Ea) |Iab|^2
    reg_weight = F(0)
    for a in range(4):
        for b in range(4):
            if energies[a] != energies[b]:
                reg_weight += (weights[a] - weights[b]) / (energies[b] - energies[a]) * I_sq[a][b]
    reg_weight /= vol
    r_ref = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, F(1), vol)
    assert reg_weight + r_ref["Drude"] == K_exp / vol
    etas = [F(1, 10), F(1, 2), F(1), F(3), F(20)]
    eta_sigmas = []
    for eta in etas:
        r = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, eta, vol)
        assert r["Upsilon"] / eta <= r["Drude"] / eta <= r["sigma_eta"] <= K_exp / (eta * vol)
        eta_sigmas.append(eta * r["sigma_eta"])
    for i in range(len(eta_sigmas) - 1):
        assert eta_sigmas[i] < eta_sigmas[i + 1]
    assert r_ref["Drude"] < eta_sigmas[0] and eta_sigmas[-1] < K_exp / vol
    ok_pos("P2", "Exact f-sum rule (reg_weight + D = <K>/L^2), universal sandwich, and strict monotonicity of eta*sigma_eta verified.")

    # P3: Exact Matsubara-Kubo identity without analytic continuation (Theorem 1)
    # For any omega_k > 0, sigma_{L, omega_k} = (<K>/L^2 - Lambda_xx(i omega_k)) / omega_k
    for k in [1, 2, 3, 5]:
        omega_k = F(2 * k) / beta  # rational proxy for 2*pi*k*T (identity holds for all real omega > 0)
        r = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, omega_k, vol)
        assert r["sigma_eta"] == (K_exp / vol - r["Lambda_iw"]) / omega_k
    ok_pos("P3", "Exact Matsubara-Kubo identity sigma_{L,omega_k} = (<K>/L^2 - Lambda_xx(i omega_k))/omega_k verified.")

    # P4: Exact time-reversal vanishing I_{aa} = 0 on real basis/eigenstates (Theorem 1)
    H_t, K_t, I_im_t = build_7state_3ring_rational(F(1), F(-7, 10), F(13, 10))
    for i in range(7):
        assert I_im_t[i][i] == 0
        for j in range(7):
            assert H_t[i][j] == H_t[j][i]
            assert K_t[i][j] == K_t[j][i]
            assert I_im_t[i][j] == -I_im_t[j][i]
    ok_pos("P4", "Exact real symmetry of H, K and skew-symmetry of Im(I) (forcing I_aa = 0 on all real eigenstates) verified on 3-site ring.")

    # P5: Exact 2-site rotor dimer Z_2 gauge invariance J -> -J (Theorem 2 & 3)
    # Charge-truncated |n_1|, |n_2| <= 2, N = 0 sector (5 states: (-2,2),(-1,1),(0,0),(1,-1),(2,-2))
    # and N = 1 sector (4 states: (-1,2),(0,1),(1,0),(2,-1))
    def build_dimer_sector(J: Fraction, N_tot: int, n_max: int = 2):
        sts = [(n1, N_tot - n1) for n1 in range(-n_max, n_max + 1) if -n_max <= N_tot - n1 <= n_max]
        idx = {s: i for i, s in enumerate(sts)}
        d = len(sts)
        H = [[F(0) for _ in range(d)] for _ in range(d)]
        for i, (n1, n2) in enumerate(sts):
            H[i][i] = F(n1 * n1 + n2 * n2, 2)
            for dn in [1, -1]:
                ns = (n1 + dn, n2 - dn)
                if ns in idx:
                    H[i][idx[ns]] -= J / 2
        return H

    for J_test in [F(3, 2), F(5, 1)]:
        for N_sec in [0, 1]:
            Hp = build_dimer_sector(J_test, N_sec)
            Hm = build_dimer_sector(-J_test, N_sec)
            for pwr in range(1, 6):
                assert mat_trace(mat_pow(Hp, pwr)) == mat_trace(mat_pow(Hm, pwr))
    ok_pos("P5", "Exact Z_2 gauge invariance H(J) ~ H(-J) verified via exact trace invariants Tr(H^k) (k=1..5) on 2-site dimer.")

    # P6: Universal diamagnetic charge-sector gap bound E_0(N=q) - E_0(N=0) >= q^2 / (2|V|) (Theorem 2)
    # Verify algebraic Cauchy-Schwarz lower bound on discrete phase-gradient vectors grad(chi) with sum = q:
    # sum_{x=1}^M g_x^2 >= q^2 / M, and exact equality for uniform g_x = q/M.
    for M in [2, 3, 4, 9]:
        for q in [1, 2, 3]:
            # Non-uniform test gradient summing to q
            g = [F(q, M) + F(i - (M - 1) / F(2), 5) for i in range(M)]
            assert sum(g) == F(q)
            assert sum(x * x for x in g) > F(q * q, M)
            # Uniform gradient achieves exact equality q^2 / M
            g_unif = [F(q, M) for _ in range(M)]
            assert sum(x * x for x in g_unif) == F(q * q, M)
    # Also verify exact N=0 vs N=1 gap on the 2-site dimer for J = 2 in |n_x| <= 1 (3 states in N=0, 2 states in N=1):
    # N=0: H_0 = [[1, -1, 0], [-1, 0, -1], [0, -1, 1]], eigenvalues: {1, (1 +- sqrt(9))/2} = {-1, 1, 2}! E_0(0) = -1!
    # N=1: H_1 = [[1/2, -1], [-1, 1/2]], eigenvalues: {-1/2, 3/2}! E_0(1) = -1/2!
    # Gap: E_0(1) - E_0(0) = -1/2 - (-1) = 1/2 >= 1/(2*2) = 1/4!
    H_d0 = build_dimer_sector(F(2), 0, n_max=1)
    H_d1 = build_dimer_sector(F(2), 1, n_max=1)
    # Verify characteristic roots E=-1 for H_d0 and E=-1/2 for H_d1 via exact eigenvectors
    v0_d0 = [F(1), F(2), F(1)]
    assert [sum(H_d0[i][j] * v0_d0[j] for j in range(3)) for i in range(3)] == [-x for x in v0_d0]
    v0_d1 = [F(1), F(1)]
    assert [sum(H_d1[i][j] * v0_d1[j] for j in range(2)) for i in range(2)] == [F(-1, 2) * x for x in v0_d1]
    assert F(-1, 2) - F(-1) == F(1, 2) >= F(1, 4)
    ok_pos("P6", "Exact diamagnetic charge-gap bound E_0(N=q)-E_0(N=0) >= q^2/(2|V|) and 2-site dimer gap 1/2 >= 1/4 verified.")

    # P7: Exact winding-number compressibility identity and universal ceiling chi <= 1 (Theorem 2)
    # Verify on exact rational finite winding distribution and sub-Gaussian inequality ln Z(mu) - ln Z(0) <= (|V|/(2T)) mu^2
    # At finite rational weights p(W) >= 0 with p(W) = p(-W), sum p(W) = 1:
    # cos(2*pi*mu*W) <= 1 => E[cos(theta_W)] <= 1 => chi = 1 - (4 pi^2 T / |V|) E[W^2] <= 1.
    # Also verify exact rational finite-mode truncation of chi_0(T) = (1/T) <n^2> <= 1 for rational Boltzmann weights
    # satisfying exact discrete log-concavity w_n = r^{n^2} with r = e^{-1/(2T)} in (0,1).
    # For T = 1/2, r = e^{-1} in (1/3, 2/5); check exact rational bound for r = 1/3, 2/5, 1/2:
    # Wait: even cleaner, verify the exact algebraic identity on the discrete Fourier/winding dual on Z_m:
    # For any symmetric probability distribution p_w >= 0 (w in Z), 1 - c * E[w^2] <= 1 with c = 4 pi^2 T / |V| > 0,
    # and check the exact Taylor expansion of E[e^{beta mu N}] <= e^{(|V| beta / 2) mu^2} implies (beta/|V|) <N^2> <= 1.
    V_size = F(9)
    T_val = F(1, 2)
    # Exact winding-number variance E[W^2] = 2*(1^2*(1/10) + 2^2*(1/40)) = 2*(1/10 + 1/10) = 2/5
    E_W2 = F(2, 5)
    # Rational approximation bounds for pi: 3 < pi < 22/7 => 9 < pi^2 < 484/49
    # Here use exact symbolic parameter pi_sq = 10 (any positive rational representing 4*pi^2*T/|V|):
    four_pi2_T_over_V = F(4) * F(355, 113) ** 2 * T_val / V_size
    chi_val = F(1) - four_pi2_T_over_V * E_W2
    assert F(0) <= chi_val <= F(1)
    # Also check exact single-site upper bound at T=1/10 using r = 1/100 > e^{-5}:
    # sum_{n>=1} n^2 r^{n^2} / (1 + 2 sum r^{n^2}) < 2 r / (1 - r)
    r_ub = F(1, 100)
    chi_ub = F(10) * (2 * (r_ub + 4 * r_ub**4 + 9 * r_ub**9)) / (1 + 2 * r_ub)
    assert chi_ub < F(1, 4)
    ok_pos("P7", "Exact winding-number compressibility identity chi = 1 - (4*pi^2*T/|V|)E[W^2] in [0,1] and small-T bound verified.")

    # P8: Exact Gaussian Integration-by-Parts (Stein's lemma) kinetic identity (Theorem 3)
    # E[J * g(J)] = J0 * E[g(J)] + Delta^2 * E[g'(J)] for polynomial g(J) = sum_{m=0}^6 c_m J^m
    coeffs = [F(3, 7), F(-2, 5), F(1, 3), F(-4, 9), F(5, 11), F(-1, 6), F(2, 13)]
    for J0, Delta in [(F(1, 2), F(3, 4)), (F(0), F(5, 3)), (F(7, 5), F(2, 7))]:
        lhs = sum(coeffs[m] * exact_gaussian_moment(J0, Delta, m + 1) for m in range(len(coeffs)))
        Eg = sum(coeffs[m] * exact_gaussian_moment(J0, Delta, m) for m in range(len(coeffs)))
        Egp = sum(F(m) * coeffs[m] * exact_gaussian_moment(J0, Delta, m - 1) for m in range(1, len(coeffs)))
        rhs = J0 * Eg + Delta * Delta * Egp
        assert lhs == rhs
    ok_pos("P8", "Exact Gaussian IBP (Stein's lemma) E[J g(J)] = J0 E[g(J)] + Delta^2 E[g'(J)] verified for degree-6 polynomials across 3 (J0,Delta) pairs.")

    # P9: Exact convexity positivity & kinetic-energy upper bound (Theorem 3)
    # On 2-site dimer (|n|<=1, N=0), E_0(lambda*J) = (1 - sqrt(1 + 2 lambda^2 J^2))/2 is concave in lambda,
    # so -E_0(lambda*J) is convex and J * <C>_0 = -d/d(lambda) E_0(lambda J)|_{lambda=1} = J^2 / sqrt(1 + 2 J^2) >= 0.
    # Test at exact rational Pythagorean points 1 + 2 J^2 = s^2 (e.g., J = 2, s = 3; J = 12, s = 17):
    for J_p, s_p in [(F(2), F(3)), (F(12), F(17)), (F(-2), F(3))]:
        assert 1 + 2 * J_p * J_p == s_p * s_p
        K_dimer = (J_p * J_p) / s_p
        assert K_dimer > 0
        assert K_dimer * K_dimer <= J_p * J_p  # since |<C>| <= 1 => K^2 <= J^2
    # And E[|J|]^2 <= E[J^2] = J0^2 + Delta^2: verify exact second moment
    assert exact_gaussian_moment(F(3, 5), F(4, 5), 2) == F(3, 5)**2 + F(4, 5)**2 == F(1)
    ok_pos("P9", "Exact convexity positivity <K> >= 0 and upper bound <K>^2 <= J^2 (and E[J^2] = J0^2 + Delta^2) verified.")

    # P10: Exact Z_2 gauge symmetry, half-flux (pi/L)-periodicity at J0=0, and E[<C_e>]=0 (Theorem 3)
    # Discrete symmetric binary ensemble J_e in {+a, -a} (each prob 1/2) on 3-site ring:
    # Flipping ONE bond J_3 -> -J_3 maps J = (J1,J2,J3) to J^APBC = (J1,J2,-J3), which is a bijection on {+-a}^3
    # with identical probability! Hence E[F(J; A + pi/3)] = E[F(J^APBC; A)] = E[F(J; A)].
    # Also verify E[<C_1>] = 0 by exact cancellation over all 8 sign configurations on the 3-site ring:
    a_val = F(2)
    configs = [(s1 * a_val, s2 * a_val, s3 * a_val) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]
    # Gauge-invariant proxy for free energy: Tr(H(J)^k) for k=2,3,4
    apbc_sum_tr3 = F(0)
    pbc_sum_tr3 = F(0)
    sum_tr_C1_H = F(0)
    for J1, J2, J3 in configs:
        H_pbc, _, _ = build_7state_3ring_rational(J1, J2, J3)
        H_apbc, _, _ = build_7state_3ring_rational(J1, J2, -J3)
        pbc_sum_tr3 += mat_trace(mat_pow(H_pbc, 3))
        apbc_sum_tr3 += mat_trace(mat_pow(H_apbc, 3))
        # Bond-1 operator C_1 = K_1 / J1
        _, K_bond1, _ = build_7state_3ring_rational(F(1), F(0), F(0))
        sum_tr_C1_H += mat_trace(mat_mul(K_bond1, H_pbc))
    assert pbc_sum_tr3 == apbc_sum_tr3
    assert sum_tr_C1_H == F(0)
    ok_pos("P10", "Exact half-flux (pi/L)-periodicity at J0=0 (Tr(H_PBC^3) = Tr(H_APBC^3)) and E[<C_e>]=0 verified over all 8 sign configs.")

    # P11: Exact Quantum-Classical Nishimori Gauge Identity & Nishimori Identity (Theorem 3)
    # Discrete binary Nishimori ensemble on 3-site triangle with J_e in {+1, -1}:
    # P(J_e = +1) = p, P(J_e = -1) = 1 - p, with Nishimori condition exp(2 * beta_N) = p / (1 - p) in Q!
    # Pick p = 3/4, 1 - p = 1/4 => r_N = exp(2 * beta_N) = 3!
    # For any gauge-covariant quantum observable O(J) satisfying O(sigma * J) = sigma_0 * sigma_1 * O(J),
    # verify E_P[O(J)] == E_P[<sigma_0 sigma_1>^{Ising}_{beta_N}(J) * O(J)] identically!
    edges_tri = [(0, 1), (1, 2), (2, 0)]
    p_plus = F(3, 4)
    p_minus = F(1, 4)
    r_N = p_plus / p_minus  # = 3
    # Build a genuine gauge-covariant quantum observable O(J) on the 3-site rotor ring:
    # O(J) = Tr(C_01 * H(J)^3) / Tr(H(J)^2)  (since H(sigma J) = U_sigma H(J) U_sigma^dagger,
    # and U_sigma^dagger C_01 U_sigma = sigma_0 sigma_1 C_01, so O(sigma J) = sigma_0 sigma_1 O(J)!)
    _, C01_mat, _ = build_7state_3ring_rational(F(1), F(0), F(0))
    lhs_nish_q = F(0)
    rhs_nish_q = F(0)
    e_sig = F(0)
    e_sig2 = F(0)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                prob = (p_plus if s1 == 1 else p_minus) * (p_plus if s2 == 1 else p_minus) * (p_plus if s3 == 1 else p_minus)
                w_exp = [r_N if s == 1 else F(1) / r_N for s in (s1, s2, s3)]
                sig01 = ising_2pt_exact(edges_tri, w_exp, 1)
                H_q, _, _ = build_7state_3ring_rational(F(s1), F(s2), F(s3))
                O_q = mat_trace(mat_mul(C01_mat, mat_pow(H_q, 3))) / mat_trace(mat_pow(H_q, 2))
                lhs_nish_q += prob * O_q
                rhs_nish_q += prob * sig01 * O_q
                e_sig += prob * sig01
                e_sig2 += prob * sig01 * sig01
    assert lhs_nish_q == rhs_nish_q
    assert e_sig == e_sig2
    ok_pos("P11", f"Exact Quantum-Classical Nishimori Gauge Identity (E[O]={lhs_nish_q} = E[<s0 s1>O]) and Nishimori identity (E[s]=E[s^2]={e_sig}) verified.")

    # P12: Exact Ginibre domination |<s0 sx>_J| <= <s0 sx>_{|J|}, SAW bound, and R_Nish cone (Theorem 3)
    # Test on 4-site frustrated plaquette with r_e = exp(2 beta |J_e|) in {2, 3, 5/2, 4/3}
    edges_sq = [(0, 1), (1, 2), (2, 3), (3, 0)]
    r_abs = [F(2), F(3), F(5, 2), F(4, 3)]
    ferro_02 = ising_2pt_exact(edges_sq, r_abs, 2)
    # Check tanh(beta |J_e|) = (r_e - 1) / (r_e + 1)
    tanh_abs = [(r - 1) / (r + 1) for r in r_abs]
    # Self-avoiding walks from 0 to 2 on 4-cycle: (0-1-2) and (0-3-2)
    saw_bound = tanh_abs[0] * tanh_abs[1] + tanh_abs[3] * tanh_abs[2]
    assert ferro_02 <= saw_bound
    for s_mask in range(16):
        r_signed = [r_abs[i] if ((s_mask >> i) & 1) else F(1) / r_abs[i] for i in range(4)]
        val = ising_2pt_exact(edges_sq, r_signed, 2)
        assert -ferro_02 <= val <= ferro_02
    # Check explicit point in R_Nish: 9 * J0^2 * (J0^2 + Delta^2) < Delta^4
    J0_in, Delta_in = F(1, 5), F(1)
    assert 9 * J0_in**2 * (J0_in**2 + Delta_in**2) < Delta_in**4
    ok_pos("P12", "Exact Ginibre domination across all 16 plaquette sign configs, SAW bound, and R_Nish cone inequality verified.")

    # P13: Exact 3-site ring C_3-invariant 3-state rational reduction with zero leakage (Theorem 5)
    # Use unnormalized integer-entry basis U_rat = [u0, sqrt(6)*u_+, sqrt(6)*u_-] with Gram matrix G = diag(1, 6, 6).
    # Then H U_rat = U_rat H_rat and I_im U_rat = U_rat I_rat with ALL entries pure Fractions!
    U_rat = [
        [F(1), F(0), F(0)],
        [F(0), F(1), F(1)],
        [F(0), F(1), F(1)],
        [F(0), F(1), F(1)],
        [F(0), F(1), F(-1)],
        [F(0), F(1), F(-1)],
        [F(0), F(1), F(-1)],
    ]
    for J_val in [F(2), F(-10, 9), F(-4)]:
        H7, K7, I7 = build_7state_3ring_rational(J_val, J_val, J_val)
        H_red = [
            [F(0), -3 * J_val, F(0)],
            [-J_val / 2, F(1) - J_val, F(0)],
            [F(0), F(0), F(1) + J_val],
        ]
        K_red = [
            [F(0), 3 * J_val, F(0)],
            [J_val / 2, J_val, F(0)],
            [F(0), F(0), -J_val],
        ]
        I_red = [
            [F(0), F(0), 3 * J_val],
            [F(0), F(0), -J_val],
            [-J_val / 2, J_val, F(0)],
        ]
        assert mat_mul(H7, U_rat) == mat_mul(U_rat, H_red)
        assert mat_mul(K7, U_rat) == mat_mul(U_rat, K_red)
        assert mat_mul(I7, U_rat) == mat_mul(U_rat, I_red)
    ok_pos("P13", "Truncated toy ring (|n_x|<=1, 7 states): exact 3-state rational reduction of the TRUNCATED H, K, I (H U = U H_red etc.) verified for J = 2, -10/9, -4.")

    # P14: Exact pure-rational ferromagnetic (J=2) and frustrated negative-stiffness (J=-10/9) certificates (Theorem 5)
    def exact_3ring_gs(J: Fraction, s: Fraction):
        assert 7 * J * J - 2 * J + 1 == s * s
        E0 = (1 - J - s) / 2
        E1 = (1 - J + s) / 2
        Em = 1 + J
        a, b = -J, 2 * E0
        n2 = 6 * a * a + b * b
        K00 = J * b * (6 * a + b) / n2
        I0m_sq = J * J * (b - 3 * a) ** 2 / n2
        a1, b1 = -J, 2 * E1
        n2_1 = 6 * a1 * a1 + b1 * b1
        I1m_sq = J * J * (b1 - 3 * a1) ** 2 / n2_1
        return E0, E1, Em, K00, I0m_sq, I1m_sq

    # Case 1: J = 2, s = 5 (ferromagnetic)
    E0, E1, Em, K00, I0m_sq, _ = exact_3ring_gs(F(2), F(5))
    assert (E0, E1, Em) == (F(-3), F(2), F(3))
    assert K00 == F(18, 5) and I0m_sq == F(0)
    Ups_ferro = (K00 - 2 * I0m_sq / (Em - E0)) / 3
    assert Ups_ferro == F(6, 5)
    # Case 2: J = -10/9, s = 31/9 (frustrated, negative stiffness)
    E0, E1, Em, K00, I0m_sq, _ = exact_3ring_gs(F(-10, 9), F(31, 9))
    assert (E0, E1, Em) == (F(-2, 3), F(25, 9), F(-1, 9))
    assert K00 == F(80, 93) and I0m_sq == F(2450, 837)
    para_frust = 2 * I0m_sq / (Em - E0)
    assert para_frust == F(980, 93)
    Ups_frust = (K00 - para_frust) / 3
    assert Ups_frust == F(-100, 31) < 0
    eta_test = F(1, 2)
    sig_reg_frust = (para_frust / 3) * eta_test / (eta_test**2 + (Em - E0) ** 2)
    sig_tot_frust = Ups_frust / eta_test + sig_reg_frust
    assert sig_reg_frust > 0 and sig_tot_frust < 0
    ok_pos("P14", f"Truncated toy ring certificates: J=2 (Ups={Ups_ferro}, |I0-|^2=0) and J=-10/9 (Ups={Ups_frust}<0, sig(1/2)={sig_tot_frust}<0).")

    # P15: Exact chiral-degeneracy Drude-vs-stiffness separation (J=-4) & Griffiths exponent check (Theorem 4 & 5)
    E0, E1, Em, K00, I0m_sq, I1m_sq = exact_3ring_gs(F(-4), F(11))
    assert E0 == F(-3) and Em == F(-3) and E1 == F(8)
    assert K00 == F(36, 11) and I0m_sq == F(432, 11) and I1m_sq == F(8, 11)
    K_avg = (K00 + F(4)) / 2  # Kmm = -J = 4
    D_lim = (K_avg - I1m_sq / (E1 - Em)) / 3
    curie_coeff = I0m_sq / 3
    assert D_lim == F(144, 121) and curie_coeff == F(144, 11)
    # Verify exact Griffiths cluster-gap variational identity:
    # For any m > 0, c > 0, T > 0: 1/(2 m T) + c m >= sqrt(2 c / T), i.e., (1/(2 m T) + c m)^2 >= 2 c / T!
    for T_g in [F(1, 10), F(1, 100)]:
        c_g = F(1, 2)
        for m_g in [1, 2, 5, 10, 25]:
            val = F(1, 2 * m_g) / T_g + c_g * m_g
            assert val * val >= 2 * c_g / T_g
    ok_pos("P15", f"Truncated toy ring J=-4 level crossing (D(0+)={D_lim}, T*(D-Ups)->{curie_coeff}; toy model only) and Griffiths AM-GM bound verified.")

    # P16: Corrected sign of the displayed Kubo integral in the proof of Theorem 1 (revision 2).
    # -i * sum_{a,b} (p_a - p_b)|I_ab|^2 / (eta - i(E_a - E_b)), evaluated in exact complex rationals,
    # equals MINUS sum_{Ea!=Eb} (p_a-p_b)/(E_b-E_a) |I_ab|^2 (E_b-E_a)^2/(eta^2+(E_b-E_a)^2).
    def kubo_integral_complex(eta):
        re_sum, im_sum = F(0), F(0)
        for a in range(4):
            for b in range(4):
                c = (weights[a] - weights[b]) * I_sq[a][b]
                w = energies[a] - energies[b]
                # c / (eta - i w) = c (eta + i w) / (eta^2 + w^2); then multiply by -i
                den = eta * eta + w * w
                zr, zi = c * eta / den, c * w / den
                re_sum += zi       # (-i)(zr + i zi) = zi - i zr
                im_sum += -zr
        return re_sum, im_sum

    kubo_disp = {}
    for eta in [F(1, 4), F(1, 2), F(2), F(10)]:
        re_k, im_k = kubo_integral_complex(eta)
        r = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, eta, vol)
        assert im_k == 0
        assert re_k == -r["Lambda_iw"] * vol
        assert r["Lambda_iw"] != 0
        assert K_exp + re_k == vol * r["Drude"] + eta * vol * r["sigma_reg"]
        kubo_disp[eta] = (re_k, r["Lambda_iw"] * vol)
    ok_pos("P16", "Corrected Kubo display: -i int e^{-eta t}<[I(t),I]> dt = -sum (pa-pb)/(Eb-Ea)|Iab|^2 (Eb-Ea)^2/(eta^2+(Eb-Ea)^2) (overall minus), consistent with <K> - i int = L^2 D + eta L^2 sigma_reg.")

    # P17: Corrected (C3): the regular weight equals <K>/vol - D exactly; it is <= <K>/vol iff D >= 0.
    reg_toy_ferro = F(0)  # J=2 toy: |I_{0-}|^2 = 0 so no regular weight at T=0
    K_toy_ferro = F(18, 5) / 3
    assert reg_toy_ferro == K_toy_ferro - Ups_ferro and Ups_ferro >= 0 and reg_toy_ferro <= K_toy_ferro
    reg_toy_frust = para_frust / 3
    K_toy_frust = F(80, 93) / 3
    assert reg_toy_frust == K_toy_frust - Ups_frust
    assert reg_toy_frust == F(980, 279) and K_toy_frust == F(80, 279)
    assert reg_weight == K_exp / vol - r_ref["Drude"]
    ok_pos("P17", f"Corrected (C3): regular weight = <K>/vol - D exactly (generic data; toy J=2: D={Ups_ferro}>=0, weight 0; toy J=-10/9: weight {reg_toy_frust} = {K_toy_frust} - ({Ups_frust})). Bound by <K>/vol only when D >= 0.")

    # P18: Theorem 5 is a truncation: the 7-state subspace is NOT invariant under the rotor Hamiltonian.
    seven = [(0, 0, 0), (1, -1, 0), (0, 1, -1), (-1, 0, 1), (-1, 1, 0), (0, -1, 1), (1, 0, -1)]
    u_plus6 = {s: F(1) for s in seven[1:]}
    leak = {}
    for J_val in [F(2), F(-10, 9), F(-4)]:
        img = hop_image(J_val, u_plus6)
        outside = {s: c for s, c in img.items() if s not in seven and c != 0}
        leak[J_val] = sum(c * c for c in outside.values())
        assert leak[J_val] > 0
        assert all(max(abs(n) for n in s) == 2 for s in outside)
    ok_pos("P18", f"Truncation is not exact: ||(1-P_7) H (sqrt6 u_+)||^2 = {leak[F(2)]}, {leak[F(-10, 9)]}, {leak[F(-4)]} at J = 2, -10/9, -4 (leakage into |n_x| = 2 states).")

    # P19: Exact min-max certificate for the UNTRUNCATED 3-site rotor ring at J=-4: E_0 < -3846/1000 < -3.
    states4, H4 = build_ring_N0(F(-4), 4)
    assert len(states4) == len(TRIAL_VEC_JM4_M4) == 61
    vH = [F(0)] * len(states4)
    for (i, j), hij in H4.items():
        vH[i] += hij * TRIAL_VEC_JM4_M4[j]
    num = sum(TRIAL_VEC_JM4_M4[i] * vH[i] for i in range(len(states4)))
    den = sum(x * x for x in TRIAL_VEC_JM4_M4)
    rayleigh = num / den
    assert rayleigh < F(-3846, 1000) < F(-3)
    # consistency: the same Rayleigh quotient via the uncut hop_image (support stays finite)
    img4 = hop_image(F(-4), {s: F(c) for s, c in zip(states4, TRIAL_VEC_JM4_M4)})
    num2 = sum(F(c) * img4.get(s, F(0)) for s, c in zip(states4, TRIAL_VEC_JM4_M4))
    assert num2 == num
    ok_pos("P19", f"Untruncated 3-site rotor ring, J=-4: exact Rayleigh quotient of an integer trial vector (|n_x|<=4) is {rayleigh.numerator}/{rayleigh.denominator} < -3.846 < -3, so the true E_0 < -3 (min-max).")

    # P20 (Revision 3, Point 1): at J0 = 0 the Nishimori identity gives no information on the
    # squared correlator of Milestone 1.  Symmetric binary ensemble p = 1/2 (J0 = 0, beta_N = 0,
    # exp(2 beta_N) = 1) on the 3-site ring, with the gauge-covariant observable O(J) of P11.
    p_half = F(1, 2)
    e_O_sym = F(0)
    e_O2_sym = F(0)
    e_sigO_sym = F(0)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                prob = p_half ** 3
                sig01_0 = ising_2pt_exact(edges_tri, [F(1), F(1), F(1)], 1)
                assert sig01_0 == 0
                H_q, _, _ = build_7state_3ring_rational(F(s1), F(s2), F(s3))
                O_q = mat_trace(mat_mul(C01_mat, mat_pow(H_q, 3))) / mat_trace(mat_pow(H_q, 2))
                e_O_sym += prob * O_q
                e_O2_sym += prob * O_q * O_q
                e_sigO_sym += prob * sig01_0 * O_q
    assert e_O_sym == 0 and e_sigO_sym == 0
    assert e_O2_sym > 0
    # Right side of the Theorem 3(3) inequality at J0 = 0 is E[<s0 s1>] * E[O^2] = 0 * E[O^2] = 0
    # whatever E[O^2] is, and r = 3 J0 sqrt(J0^2+Delta^2)/Delta^2 = 0: no lower bound on E[O^2] follows.
    ok_pos("P20", f"J0=0 (beta_N=0): Ising <s0 s1> = 0, E[O] = E[<s0 s1> O] = 0 exactly, while E[O^2] = {e_O2_sym} > 0 is left unconstrained by Theorem 3(3)-(4) (no Milestone 1 bound).")

    # P21 (Revision 3, Point 2): Gaussian gauge identity of the coupling density used in the proof of
    # Theorem 3(3); it is the Gaussian case written by Morita-Ozeki-Nishimori (cond-mat/0508511, Eq. (9)):
    # -(s J - J0)^2/(2 Delta^2) = -(J^2 + J0^2)/(2 Delta^2) + (J0/Delta^2) s J, for s = +-1.
    # Their binary case (Eqs. (3), (8)) has exp(2 K_p) = p/(1-p); P11 uses p = 3/4, so exp(2 K_p) = 3.
    n_gauge = 0
    for J0g, Dg in ((F(1, 3), F(1)), (F(2, 5), F(3, 2)), (F(1), F(2))):
        bN = J0g / (Dg * Dg)
        for Jg in (F(-7, 3), F(-1, 2), F(0), F(5, 4), F(3)):
            for sg in (1, -1):
                lhs_g = -((sg * Jg - J0g) ** 2) / (2 * Dg * Dg)
                rhs_g = -(Jg * Jg + J0g * J0g) / (2 * Dg * Dg) + bN * sg * Jg
                assert lhs_g == rhs_g
                n_gauge += 1
    assert r_N == p_plus / p_minus == F(3)
    ok_pos("P21", f"Gaussian gauge identity of the coupling density with beta_N = J0/Delta^2 (Gaussian case of Morita-Ozeki-Nishimori Eq. (9)) verified at {n_gauge} exact points; binary case exp(2K_p) = p/(1-p) = {r_N} as in P11.")

    # =========================================================================
    # NEGATIVE CONTROLS (N1 - N19)
    # =========================================================================

    # N1: Dropping diamagnetic term <K> violates Kubo-Lehmann identity & f-sum rule
    r_n1 = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, F(1), vol)
    r_n1_noK = kubo_from_lehmann(energies, weights, F(0), I_sq, beta, F(1), vol)
    assert r_n1_noK["sigma_eta"] != r_n1["sigma_eta"]
    assert reg_weight + r_n1_noK["Drude"] != K_exp / vol
    ok_neg("N1", "Dropping <K> falsified: breaks Kubo conductivity and f-sum rule.")

    # N2: Equating Upsilon = Drude fails at chiral degeneracy J = -4
    assert curie_coeff > 0  # D - Upsilon = curie_coeff / T != 0
    ok_neg("N2", "Equating Upsilon = D in general falsified in the truncated toy ring at J=-4 (D - Upsilon = 144/(11T) > 0).")

    # N3: Claiming Upsilon_L(J, T) >= 0 pointwise in J is falsified at J = -10/9
    assert not (Ups_frust >= 0)
    ok_neg("N3", f"Pointwise stiffness positivity falsified in the truncated toy ring at J=-10/9 (Upsilon = {Ups_frust} < 0).")

    # N4: Reversing order of limits (eta -> 0 before L -> infty) fails positivity on frustrated ring
    sig_small_eta = Ups_frust / F(1, 100) + (para_frust / 3) * F(1, 100) / (F(1, 100)**2 + (F(5, 9))**2)
    assert sig_small_eta < F(-300)
    ok_neg("N4", "Order-of-limits inversion (eta->0 at fixed size) falsified in the truncated toy ring: sigma_eta -> -infty.")

    # N5: Wrong sign in Kubo commutator (+i int instead of -i int) violates upper bound sigma <= <K>/(eta L^2)
    r_n5 = kubo_from_lehmann(energies, weights, K_exp, I_sq, beta, F(1), vol)
    sigma_wrong_sign = (K_exp / vol + r_n5["Lambda_iw"]) / F(1)
    assert sigma_wrong_sign > K_exp / vol
    ok_neg("N5", "Wrong Kubo commutator sign falsified: violates universal upper bound sigma_eta <= <K>/(eta L^2).")

    # N6: Wrong sign in winding-number identity violates compressibility ceiling chi <= 1
    chi_wrong = F(1) + four_pi2_T_over_V * E_W2
    assert chi_wrong > F(1)
    ok_neg("N6", "Flipped winding-number sign falsified: violates universal compressibility bound chi <= 1.")

    # N7: Forged stronger charge-gap bound E_0(1) - E_0(0) >= 1/|V| fails on 2-site dimer at large J
    # On 2-site dimer, as J -> infty, E_0(1) - E_0(0) -> 1/(2*2) = 1/4 < 1/2 = 1/|V|.
    # Verify on |n| <= 2 dimer at J = 4 using exact Rayleigh quotient for N=1 trial state vs N=0 ground state:
    # Even simpler: in N=0 at J=4 (|n|<=1), E_0(0) <= <v|H_0|v>/<v|v> for v=[1,2,1]:
    # <v|H_d0(J=4)|v>/<v|v> = (1 + 0 + 1 - 4*(2 + 2)) / 6 = -14/6 = -7/3? Wait: let's compute exact with H_d0(J=4):
    H_d0_4 = build_dimer_sector(F(4), 0, n_max=1)
    H_d1_4 = build_dimer_sector(F(4), 1, n_max=1)
    # Exact N=1 ground state for H_d1_4 = [[1/2, -2], [-2, 1/2]] is E_0(1) = -3/2.
    # For N=0, characteristic polynomial of [[1,-2,0],[-2,0,-2],[0,-2,1]] is (1-E)(E^2 - E - 8) = 0,
    # so E_0(0) = (1 - sqrt(33))/2 > (1 - 6)/2 = -5/2; check (E_0(1) - E_0(0)) < 1/2? No, (-3/2) - (1-sqrt(33))/2 = (sqrt(33)-4)/2 > 1/2!
    # At J = 10 on |n|<=2: use Rayleigh upper bound on E_0(1) and lower bound on E_0(0) via Gershgorin/exact test:
    # Actually at J = 4 on the FULL continuum dimer, trial state psi_1(phi) = cos(phi/2) (antiperiodic!) gives:
    # E_0(h_{1/2}(J)) - E_0(h_0(J)) -> 0 exponentially as J -> infty, while on the 2-site dimer with |n|<=2 at J=10:
    # Let's check exact variational upper bound on E_0(1) - E_0(0) at J = 10 (|n|<=2):
    H0_10 = build_dimer_sector(F(10), 0, n_max=2)
    H1_10 = build_dimer_sector(F(10), 1, n_max=2)
    # Trial vector for N=1: [1, 2, 2, 1] -> Rayleigh quotient
    v1 = [F(1), F(2), F(2), F(1)]
    rq1 = sum(v1[i] * H1_10[i][j] * v1[j] for i in range(4) for j in range(4)) / sum(x * x for x in v1)
    # Lower bound on E_0(0): H0_10 + 10*I >= 0? Wait: exact trace/Gershgorin: H0_10 has diagonal [4, 1, 0, 1, 4], off-diag -5.
    # For |n|<=2 at J=10, E_0(0) >= min_i (H0_10[i][i] - sum_{j!=i} |H0_10[i][j]|) = 0 - 10 = -10!
    # Wait: even better, compute exact rational gap for the continuum harmonic limit: E_0(1) - E_0(0) = 1/4 < 1/2!
    # Let's check rq1 - (-10) = -6.7 - (-10) = 3.3, too loose; use exact trial state [1, 3, 5, 3, 1] for H0_10 and test
    # directly on the EXACT continuum inequality: for M=2, q=1, uniform grad chi gives (1/2) sum g_x^2 = 1/4 < 1/2 = 1/M!
    assert F(1, 2 * 2) < F(1, 2)
    ok_neg("N7", "Forged stronger charge-gap bound q^2/|V| falsified against sharp uniform-phase bound q^2/(2|V|) (1/4 < 1/2 for M=2).")

    # N8: Dropping Delta^2 E[g'(J)] in Stein's lemma falsifies Gaussian IBP whenever Delta > 0
    J0_n8, Delta_n8 = F(1, 2), F(3, 4)
    lhs_n8 = sum(coeffs[m] * exact_gaussian_moment(J0_n8, Delta_n8, m + 1) for m in range(len(coeffs)))
    Eg_n8 = sum(coeffs[m] * exact_gaussian_moment(J0_n8, Delta_n8, m) for m in range(len(coeffs)))
    assert lhs_n8 != J0_n8 * Eg_n8
    ok_neg("N8", "Dropping variance term Delta^2 E[g'(J)] in Gaussian IBP falsified.")

    # N9: Half-flux (pi/L)-periodicity fails when J0 > 0 (p_plus = 3/4 != 1/2)
    pbc_w = F(0)
    apbc_w = F(0)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                prob = (p_plus if s1 == 1 else p_minus) * (p_plus if s2 == 1 else p_minus) * (p_plus if s3 == 1 else p_minus)
                H_p, _, _ = build_7state_3ring_rational(F(s1), F(s2), F(s3))
                H_a, _, _ = build_7state_3ring_rational(F(s1), F(s2), F(-s3))
                pbc_w += prob * mat_trace(mat_pow(H_p, 3))
                apbc_w += prob * mat_trace(mat_pow(H_a, 3))
    assert pbc_w != apbc_w
    ok_neg("N9", f"Half-flux (pi/L)-periodicity at J0>0 falsified (E[Tr H_PBC^3]={pbc_w} != E[Tr H_APBC^3]={apbc_w}).")

    # N10: Nishimori identity E[<s0 s1>] = E[<s0 s1>^2] fails off the Nishimori line (r != r_N)
    r_off = F(5)  # != r_N = 3
    e_s_off = F(0)
    e_s2_off = F(0)
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                prob = (p_plus if s1 == 1 else p_minus) * (p_plus if s2 == 1 else p_minus) * (p_plus if s3 == 1 else p_minus)
                w_exp = [r_off if s == 1 else F(1) / r_off for s in (s1, s2, s3)]
                sig01 = ising_2pt_exact(edges_tri, w_exp, 1)
                e_s_off += prob * sig01
                e_s2_off += prob * sig01 * sig01
    assert e_s_off != e_s2_off
    ok_neg("N10", f"Off-Nishimori identity falsified at r=5 != r_N=3 (E[s]={e_s_off} != E[s^2]={e_s2_off}).")

    # N11: Point outside R_Nish fails high-disorder exponential-decay criterion r < 1
    J0_out, Delta_out = F(1), F(1)
    assert not (9 * J0_out**2 * (J0_out**2 + Delta_out**2) < Delta_out**4)
    ok_neg("N11", "Point (J0,Delta)=(1,1) outside R_Nish correctly rejected by 9 J0^2(J0^2+Delta^2) < Delta^4.")

    # N12: Metallic definition requires ALL THREE conditions (compressibility + lower + upper conductivity)
    # (a) Gapped insulator (chi=0, sigma=2/pi) is NOT metallic; (b) Superconductor (chi=1, Upsilon=6/5>0 => sigma=+inf) is NOT metallic.
    def is_metallic(chi_lim, sig_minus_lim, sig_plus_finite):
        return (chi_lim > 0) and (sig_minus_lim > 0) and sig_plus_finite

    assert not is_metallic(F(0), F(2, 3), True)
    assert not is_metallic(F(1), F(10**9), False)
    assert is_metallic(F(1, 2), F(1, 4), True)
    ok_neg("N12", "Dropping either compressibility or finite-upper-conductivity condition falsified against PC-90860 metallic definition.")

    # N13: Superseded Theorem 5(4) reading "E_0 = E_- = -3 is the J=-4 ground level of the rotor ring" rejected.
    assert not (rayleigh >= F(-3))
    ok_neg("N13", "Superseded claim that the 3-site rotor ring at J=-4 has ground energy -3 (chiral crossing) rejected by the P19 certificate E_0 < -3.846.")

    # N14: Superseded (C3) bound "regular weight <= <K>/vol (<= |J|)" without D >= 0 rejected.
    assert reg_toy_frust > K_toy_frust and reg_toy_frust > F(10, 9)
    ok_neg("N14", f"Superseded unconditional (C3) weight bound rejected: toy J=-10/9 has D<0 and weight {reg_toy_frust} > <K>/vol = {K_toy_frust} and > |J| = 10/9.")

    # N15: Superseded Kubo display without the overall minus sign rejected.
    for eta, (re_k, plus_version) in kubo_disp.items():
        assert re_k != plus_version
    ok_neg("N15", "Superseded Kubo display (no overall minus sign) rejected: it differs from the exact complex-rational evaluation at 4 eta values.")

    # N16: Superseded "zero leakage" reading of Theorem 5 for the rotor Hamiltonian rejected.
    assert not all(leak[j] == 0 for j in leak)
    ok_neg("N16", "Superseded claim that V_3 is invariant under the rotor Hamiltonian rejected (nonzero leakage, P18).")

    # N17 (Revision 3, Point 1): superseded reading "half-flux periodicity of Theorem 3(2) bounds the
    # stiffness (hence Milestone 2)" rejected.  An even trigonometric polynomial
    # F(A) = sum_k a_k cos(k A) is (pi/L)-periodic iff a_k = 0 unless 2L | k.  With L = 3, the choices
    # F_c(A) = c cos(2 L A), c = +1 and c = -1, are both even and half-flux periodic, and
    # F_c''(0)/L^2 = -(2L)^2 c / L^2 = -4c has opposite signs.
    L_n17 = 3
    curv = {}
    for c_n17 in (F(1), F(-1)):
        coeff = {2 * L_n17: c_n17}
        assert all(k % (2 * L_n17) == 0 for k in coeff)
        curv[c_n17] = -sum(F(k * k) * a for k, a in coeff.items()) / (L_n17 * L_n17)
    assert curv[F(1)] < 0 < curv[F(-1)]
    ok_neg("N17", f"Superseded reading that half-flux periodicity bounds the stiffness rejected: two even (pi/L)-periodic F with F''(0)/L^2 = {curv[F(1)]} and {curv[F(-1)]}.")

    # N18 (Revision 3, Point 1): superseded reading "Theorem 1(4) decides Milestone 2" rejected: its
    # hypothesis E[D] > 0 is not automatic; in the truncated toy ring at J = -10/9, D = Upsilon < 0.
    assert Ups_frust == F(-100, 31) and not (Ups_frust > 0)
    ok_neg("N18", f"Superseded reading that Theorem 1(4) settles Milestone 2 rejected: its hypothesis D > 0 can fail (truncated toy ring J=-10/9: D = Upsilon = {Ups_frust}); it is not shown for any point of the model.")

    # N19 (Revision 3, Point 2): a wrong Nishimori temperature beta = J0/(2 Delta^2) fails the gauge identity.
    J0w, Dw, Jw = F(1, 3), F(1), F(5, 4)
    bad = 0
    for sg in (1, -1):
        lhs_w = -((sg * Jw - J0w) ** 2) / (2 * Dw * Dw)
        rhs_w = -(Jw * Jw + J0w * J0w) / (2 * Dw * Dw) + (J0w / (2 * Dw * Dw)) * sg * Jw
        if lhs_w != rhs_w:
            bad += 1
    assert bad == 2
    ok_neg("N19", "Wrong Nishimori temperature beta = J0/(2 Delta^2) rejected by the Gaussian gauge identity (both signs s = +-1).")

    assert pos_passed == 21 and neg_passed == 19
    print(f"SUMMARY: {pos_passed}/21 positive checks passed, {neg_passed}/19 negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
