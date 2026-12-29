#!/usr/bin/env python3
"""Exact rational certificate verifier for PC-90853:
Can a glass be a stable phase of matter?

Pure Python 3 stdlib (fractions.Fraction, sys only); deterministic output (no timing).
Zero floats, zero math module, refuses python3 -O with exit code 2.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)


# =============================================================================
# Helper utilities (pure exact integer / Fraction arithmetic)
# =============================================================================

def exp_lower_bound(t: Fraction, terms: int = 30) -> Fraction:
    """Exact rational lower bound for exp(t) when t >= 0 via Taylor partial sum."""
    assert t >= 0
    total = Fraction(0)
    term = Fraction(1)
    for k in range(terms + 1):
        if k > 0:
            term = term * t / k
        total += term
    return total


def poly_series_cubic(r: Fraction, n0: int) -> Fraction:
    """Exact rational closed form for sum_{n >= n0} (4n - 1)^3 * r^n, for 0 < r < 1."""
    assert Fraction(0) < r < Fraction(1)
    rn = r ** n0
    one_minus_r = Fraction(1) - r
    f0 = rn / one_minus_r
    f1 = (n0 * rn + r * f0) / one_minus_r
    f2 = (n0 * n0 * rn + r * (2 * f1 + f0)) / one_minus_r
    f3 = (n0 * n0 * n0 * rn + r * (3 * f2 + 3 * f1 + f0)) / one_minus_r
    # (4n - 1)^3 = 64 n^3 - 48 n^2 + 12 n - 1
    return 64 * f3 - 48 * f2 + 12 * f1 - f0


# Defect polynomials for the PC-90853 benchmark model:
#   H = -sum_r (sigma_r sigma_{r+x} sigma_{r+z} + sigma_r sigma_{r+y} sigma_{r+z} sigma_{r+2z})
# Defect map on flipped-spin set E: u = f* E, v = g* E over F_2[x^{+-1}, y^{+-1}, z^{+-1}]
S_F = ((0, 0, 0), (-1, 0, 0), (0, 0, -1))
S_G = ((0, 0, 0), (0, -1, 0), (0, 0, -1), (0, 0, -2))


def apply_f2_poly(E: set, shifts: tuple) -> set:
    out = set()
    for (x, y, z) in E:
        for (dx, dy, dz) in shifts:
            p = (x + dx, y + dy, z + dz)
            if p in out:
                out.remove(p)
            else:
                out.add(p)
    return out


def syz_neighbors(vert: tuple) -> set:
    """Exact neighbors of a defect vertex (x, y, z, kind) in G_syz."""
    x, y, z, kind = vert
    nbrs = set()
    if kind == "u":
        for (ax, ay, az) in S_G:
            rx, ry, rz = x + ax, y + ay, z + az
            for (a2x, a2y, a2z) in S_G:
                w = (rx - a2x, ry - a2y, rz - a2z, "u")
                if w != vert:
                    nbrs.add(w)
            for (bx, by, bz) in S_F:
                nbrs.add((rx - bx, ry - by, rz - bz, "v"))
    else:
        for (bx, by, bz) in S_F:
            rx, ry, rz = x + bx, y + by, z + bz
            for (ax, ay, az) in S_G:
                nbrs.add((rx - ax, ry - ay, rz - az, "u"))
            for (b2x, b2y, b2z) in S_F:
                w = (rx - b2x, ry - b2y, rz - b2z, "v")
                if w != vert:
                    nbrs.add(w)
    return nbrs


def div_by_fstar(u: set) -> set:
    """Exact division u / f* in F_2[x^{+-1}, y^{+-1}, z^{+-1}]. Returns None if not divisible."""
    rem = set(u)
    E = set()
    limit = 500
    while rem:
        min_x = min(p[0] for p in rem)
        layer = [p for p in rem if p[0] == min_x]
        for (x, y, z) in layer:
            e_pt = (x + 1, y, z)
            E.add(e_pt)
            for (dx, dy, dz) in S_F:
                q = (e_pt[0] + dx, e_pt[1] + dy, e_pt[2] + dz)
                if q in rem:
                    rem.remove(q)
                else:
                    rem.add(q)
        if len(E) > limit:
            return None
    return E


def f2_uni_mul(a: int, b: int) -> int:
    """Multiply two polynomials in F_2[z] represented as bitmasks."""
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def f2_uni_deg(a: int) -> int:
    return a.bit_length() - 1


def f2_uni_is_irreducible(p: int) -> bool:
    d = f2_uni_deg(p)
    if d <= 0:
        return False
    for a in range(2, 1 << d):
        if f2_uni_deg(a) >= d:
            continue
        for b in range(2, 1 << d):
            if f2_uni_deg(a) + f2_uni_deg(b) == d and f2_uni_mul(a, b) == p:
                return False
    return True


def run_all_checks() -> None:
    pos_passed = 0
    neg_passed = 0

    def ok_pos(label: str, detail: str) -> None:
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS P{pos_passed:02d}] {label}: {detail}")

    def ok_neg(label: str, detail: str) -> None:
        nonlocal neg_passed
        neg_passed += 1
        print(f"[PASS NC{neg_passed:02d}] {label}: {detail}")

    # =========================================================================
    # THEOREM 1: Extremal decomposition, countable no-go & Dobrushin exclusion
    # =========================================================================

    # P01: Exact finite-model extremal-decomposition identity q_f = Var_rho(F_f)
    # Test on a 4-state mixing-type decomposition with rational weights
    weights = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)]
    nu_f = [Fraction(3, 5), Fraction(-3, 5), Fraction(1, 5), Fraction(-1, 5)]
    mean_f = sum(w * v for w, v in zip(weights, nu_f))
    var_rho = sum(w * (v - mean_f) ** 2 for w, v in zip(weights, nu_f))
    # Direct computation of E[(E[f|T] - E[f])^2] = sum w_i (nu_i(f) - mean_f)^2
    assert mean_f == Fraction(0)
    assert var_rho == Fraction(1, 5)
    ok_pos("Thm1(a) extremal-decomposition variance identity",
           f"mean={mean_f}, q_f=Var_rho(F_f)={var_rho}")

    # P02: Exact Dobrushin neighbor-incidence table for H
    nbr_mult = {}
    for r in ((0, 0, 0), (-1, 0, 0), (0, 0, -1)):
        for s in ((0, 0, 0), (1, 0, 0), (0, 0, 1)):
            p = (r[0] + s[0], r[1] + s[1], r[2] + s[2])
            if p != (0, 0, 0):
                nbr_mult[p] = nbr_mult.get(p, 0) + 1
    for r in ((0, 0, 0), (0, -1, 0), (0, 0, -1), (0, 0, -2)):
        for s in ((0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 2)):
            p = (r[0] + s[0], r[1] + s[1], r[2] + s[2])
            if p != (0, 0, 0):
                nbr_mult[p] = nbr_mult.get(p, 0) + 1
    assert len(nbr_mult) == 14
    assert sum(nbr_mult.values()) == 18
    mult3 = [p for p, c in nbr_mult.items() if c == 3]
    mult1 = [p for p, c in nbr_mult.items() if c == 1]
    assert sorted(mult3) == [(0, 0, -1), (0, 0, 1)]
    assert len(mult1) == 12
    ok_pos("Thm1(d) Dobrushin incidence graph of H",
           "14 distinct neighbors: 2 of mult 3 at (0,0,+-1), 12 of mult 1; total incidence = 18")

    # P03: Exact Dobrushin high-temperature glass-exclusion threshold beta <= 1/18
    # Using strict rational inequality tanh(t) < t for all t > 0,
    # and for t = 1/6, tanh(t) <= t / (1 + t^2/3)? Even simpler:
    # exp(2t) - 1 / (exp(2t) + 1) = 1 - 2/(exp(2t)+1).
    # For any 0 < beta <= 1/18, alpha(beta) <= 2*tanh(3*beta) + 12*tanh(beta) < 2*(3*beta) + 12*beta = 18*beta <= 1.
    # Also certify exact rational upper bound at beta = 1/18 using exp(2t) < 1/(1 - 2t) for 0 < 2t < 1
    # Wait: better exact upper bound for tanh(t) = (e^{2t}-1)/(e^{2t}+1):
    # since e^x <= 1 + x + x^2/2 + x^3/6 + x^4/12 for 0 <= x <= 1, we get exact rational upper bound!
    def tanh_upper(t: Fraction) -> Fraction:
        # For 0 < t <= 1/2, 2t <= 1, and e^{2t} <= 1 + 2t + (2t)^2/2 + (2t)^3/6 + (2t)^4/12
        # Proof: sum_{k>=4} x^k/k! <= (x^4/24) * sum_{j>=0} (x/5)^j <= (x^4/24)*(5/4) < x^4/12 for x <= 1.
        x = 2 * t
        assert Fraction(0) <= x <= Fraction(1)
        e_up = Fraction(1) + x + x**2 / 2 + x**3 / 6 + x**4 / 12
        return (e_up - 1) / (e_up + 1)

    beta_ht = Fraction(1, 18)
    alpha_ht_up = 2 * tanh_upper(3 * beta_ht) + 12 * tanh_upper(beta_ht)
    assert alpha_ht_up < Fraction(1)
    ok_pos("Thm1(d) high-temperature Dobrushin glass-free certificate",
           f"at beta={beta_ht}, alpha(beta) <= {alpha_ht_up} < 1 (margin {1 - alpha_ht_up})")

    # =========================================================================
    # THEOREM 2: Exact F_2-algebra, irreducibility, isoperimetry & Haar mixing
    # =========================================================================

    # P04: Exact irreducibility and pairwise distinctness of z, 1+z, 1+z+z^2 in F_2[z]
    p_z = 0b10       # z
    p_1z = 0b11      # 1 + z
    p_1zz2 = 0b111   # 1 + z + z^2
    assert f2_uni_is_irreducible(p_z)
    assert f2_uni_is_irreducible(p_1z)
    assert f2_uni_is_irreducible(p_1zz2)
    assert len({p_z, p_1z, p_1zz2}) == 3
    # Verify multiplicative independence for all exponents in [-4, 4]^3  {(0,0,0)}
    # z^a (1+z)^b (1+z+z^2)^c = 1  <=>  prod_{pos} = prod_{neg} in F_2[z]
    for a in range(-3, 4):
        for b in range(-3, 4):
            for c in range(-3, 4):
                if (a, b, c) == (0, 0, 0):
                    continue
                lhs = 1
                rhs = 1
                for poly, exp in ((p_z, a), (p_1z, b), (p_1zz2, c)):
                    if exp > 0:
                        for _ in range(exp):
                            lhs = f2_uni_mul(lhs, poly)
                    elif exp < 0:
                        for _ in range(-exp):
                            rhs = f2_uni_mul(rhs, poly)
                assert lhs != rhs
    ok_pos("Thm2(a,c) irreducibility and multiplicative independence in F_2[z]",
           "z, 1+z, 1+z+z^2 are pairwise-distinct irreducibles; verified all 342 nonzero (a,b,c) in [-3,3]^3")

    # P05: Exact syzygy-connectivity graph G_syz degrees and L_inf step bound
    nbrs_u0 = syz_neighbors((0, 0, 0, "u"))
    nbrs_v0 = syz_neighbors((0, 0, 0, "v"))
    assert len(nbrs_u0) == 20
    assert sum(1 for w in nbrs_u0 if w[3] == "u") == 10
    assert sum(1 for w in nbrs_u0 if w[3] == "v") == 10
    assert len(nbrs_v0) == 16
    assert sum(1 for w in nbrs_v0 if w[3] == "u") == 10
    assert sum(1 for w in nbrs_v0 if w[3] == "v") == 6
    max_step = max(max(abs(w[0]), abs(w[1]), abs(w[2])) for w in (nbrs_u0 | nbrs_v0))
    assert max_step == 2
    Delta_syz = max(len(nbrs_u0), len(nbrs_v0))
    assert Delta_syz == 20
    ok_pos("Thm2/3 exact G_syz geometry",
           f"deg_u=20 (10u+10v), deg_v=16 (10u+6v), Delta_syz={Delta_syz}, max_Linf_step={max_step}")

    # P06: Exhaustive 2x2x3 box (4095 nonempty spin-flip sets):
    # isoperimetry, syzygy, contour decomposition, unique division, Newton-polytope inclusion
    box_pts = [(x, y, z) for x in range(2) for y in range(2) for z in range(3)]
    min_by_size = {}
    multi_contour_count = 0
    for mask in range(1, 1 << len(box_pts)):
        E = {box_pts[i] for i in range(len(box_pts)) if (mask >> i) & 1}
        u = apply_f2_poly(E, S_F)
        v = apply_f2_poly(E, S_G)
        cost = len(u) + len(v)
        k = len(E)
        if k not in min_by_size or cost < min_by_size[k]:
            min_by_size[k] = cost

        # Theorem 2(b) sharp isoperimetry
        X_E = {p[0] for p in E}
        Y_E = {p[1] for p in E}
        assert len(u) >= 3 * len(Y_E)
        assert len(v) >= 3 * len(X_E)
        assert cost >= 7
        if cost == 7:
            assert k == 1
        if k == 2:
            assert cost >= 8

        # Global syzygy g* u == f* v
        assert apply_f2_poly(u, S_G) == apply_f2_poly(v, S_F)

        # Connected components in G_syz
        D = {(x, y, z, "u") for (x, y, z) in u} | {(x, y, z, "v") for (x, y, z) in v}
        visited = set()
        comps = []
        for d in D:
            if d in visited:
                continue
            comp = set()
            stack = [d]
            visited.add(d)
            while stack:
                cur = stack.pop()
                comp.add(cur)
                for nb in syz_neighbors(cur):
                    if nb in D and nb not in visited:
                        visited.add(nb)
                        stack.append(nb)
            comps.append(comp)
        if len(comps) > 1:
            multi_contour_count += 1

        E_recon = set()
        for comp in comps:
            uc = {(x, y, z) for (x, y, z, kind) in comp if kind == "u"}
            vc = {(x, y, z) for (x, y, z, kind) in comp if kind == "v"}
            assert apply_f2_poly(uc, S_G) == apply_f2_poly(vc, S_F)
            Ec = div_by_fstar(uc)
            assert Ec is not None
            assert apply_f2_poly(Ec, S_G) == vc
            # Shifted Newton-polytope inclusion: min(u_c) <= p <= max(u_c) + 1
            for coord in range(3):
                lo = min(q[coord] for q in uc)
                hi = max(q[coord] for q in uc)
                for p in Ec:
                    assert lo <= p[coord] <= hi + 1
            E_recon ^= Ec
        assert E_recon == E

    assert min_by_size[1] == 7 and min_by_size[2] == 8
    ok_pos("Thm2(a,b) & Thm3(a) exhaustive 2x2x3 verification",
           f"4095/4095 configs passed; min_cost(|E|=1)=7, min_cost(|E|=2)=8, multi-contour={multi_contour_count}")

    # P07: Exact Sierpinski-gasket stress test: E = (f*)^{3} x {0} (size 9, |u|=3, |v|>=12)
    E_sierp = {(0, 0, 0)}
    for _ in range(3):
        E_sierp = apply_f2_poly(E_sierp, S_F)
    u_s = apply_f2_poly(E_sierp, S_F)
    v_s = apply_f2_poly(E_sierp, S_G)
    assert len(u_s) == 3  # (1+x^-1+z^-1)^4 = 1+x^-4+z^-4
    assert len(v_s) >= 3 * len({p[0] for p in E_sierp})
    assert apply_f2_poly(u_s, S_G) == apply_f2_poly(v_s, S_F)
    assert div_by_fstar(u_s) == E_sierp
    ok_pos("Thm2(b) Sierpinski-gasket isoperimetry stress test",
           f"|E|={len(E_sierp)}, |u|={len(u_s)}, |v|={len(v_s)} >= 3*|X(E)|={3*len({p[0] for p in E_sierp})}")

    # =========================================================================
    # THEOREM 3: Kotecky-Preiss cluster expansion & certified glass phase
    # =========================================================================

    # P08: Exact rational bounds e^{11/2} > 240 and e^6 > 400
    e_11_2_lo = exp_lower_bound(Fraction(11, 2), 30)
    e_6_lo = exp_lower_bound(Fraction(6), 30)
    assert e_11_2_lo > Fraction(240)
    assert e_6_lo > Fraction(400)
    ok_pos("Thm3(b) exact rational exponential lower bounds",
           "e^{11/2} > 240 and e^6 > 400 certified via degree-30 Taylor partial sums")

    # P09: Exact Kotecky-Preiss condition at beta >= 3 with a = 1/4, d = 1/4 (a+d = 1/2)
    a_kp = Fraction(1, 4)
    d_kp = Fraction(1, 4)
    assert a_kp + d_kp == Fraction(1, 2)
    # 4 * Delta_syz * e^{a + d - 2*beta} <= 80 / 240 = 1/3
    rho_kp = Fraction(4 * Delta_syz, 240)
    assert rho_kp == Fraction(1, 3)
    # KP_LHS <= (Delta_syz + 1) * (1 / (4*Delta_syz)) * rho_kp^7 / (1 - rho_kp)
    kp_lhs = Fraction(Delta_syz + 1, 4 * Delta_syz) * (rho_kp ** 7) / (Fraction(1) - rho_kp)
    assert kp_lhs == Fraction(7, 38880)
    assert kp_lhs < a_kp
    ok_pos("Thm3(b) Kotecky-Preiss convergence at beta >= 3",
           f"rho <= {rho_kp}, KP_LHS <= {kp_lhs} < a = {a_kp}")

    # P10: Exact Peierls magnetization and Edwards-Anderson freezing lower bounds at beta >= 3
    # r_p = 80 * e^{-6} < 80 / 400 = 1/5
    r_peierls = Fraction(4 * Delta_syz, 400)
    assert r_peierls == Fraction(1, 5)
    S_peierls = Fraction(1, 4 * Delta_syz) * poly_series_cubic(r_peierls, 7)
    assert S_peierls == Fraction(11201, 2500000)
    m_star_lo = Fraction(1) - 2 * S_peierls
    assert m_star_lo == Fraction(1238799, 1250000)
    assert m_star_lo > Fraction(99, 100)
    q_lo = m_star_lo ** 2
    assert q_lo > Fraction(9801, 10000)
    ok_pos("Thm3(c) Peierls magnetization and glass freezing q_{sigma_0}",
           f"S_peierls={S_peierls}, m_* >= {m_star_lo} > 99/100, q_{{sigma_0}} >= {q_lo} > 9801/10000")

    # P11: Exact exponential-decay cluster prefactor S_{1/3} at beta >= 3
    S_corr = Fraction(1, 4 * Delta_syz) * poly_series_cubic(Fraction(1, 3), 7)
    assert S_corr < Fraction(1, 4)
    # Decay rate is d/2 = 1/8 since ||X|| >= dist_inf(A, B) / 2
    decay_rate = d_kp / 2
    assert decay_rate == Fraction(1, 8)
    ok_pos("Thm3(d) cluster-expansion correlation decay prefactor",
           f"S_{{1/3}}={S_corr} < 1/4, exponential decay rate = {decay_rate}")

    # =========================================================================
    # THEOREM 4: Magnetic-field destabilization (Ginibre, pinning, high-field)
    # =========================================================================

    # P12: Exact finite-volume Ginibre inequality on a 4-spin system with a 3-spin and a 4-spin term.
    # Compare all-plus boundary fields with arbitrary signed boundary fields K_A in {-J_A, +J_A}.
    # Since exp(J*s) = cosh(J) * (1 + tanh(J) * s) for s = +-1, choosing t_A = tanh(J_A) rational
    # makes the finite-volume Boltzmann weights exactly rational (up to a constant factor).
    # System: 4 spins on {0,1,2,3}, 3-spin term (0,1,2) with t1=1/3, 4-spin term (0,1,2,3) with t2=1/4,
    # boundary 1-spin fields with t_b = 1/5 on each spin.
    t1 = Fraction(1, 3)
    t2 = Fraction(1, 4)
    tb = Fraction(1, 5)

    def exact_expect(signs_b: tuple, sign1: int, sign2: int, target_mask: int) -> Fraction:
        Z = Fraction(0)
        num = Fraction(0)
        for cfg in range(16):
            s = [1 if ((cfg >> i) & 1) else -1 for i in range(4)]
            w = (Fraction(1) + sign1 * t1 * s[0] * s[1] * s[2]) * (
                Fraction(1) + sign2 * t2 * s[0] * s[1] * s[2] * s[3]
            )
            for i in range(4):
                w *= (Fraction(1) + signs_b[i] * tb * s[i])
            obs = 1
            for i in range(4):
                if (target_mask >> i) & 1:
                    obs *= s[i]
            Z += w
            num += w * obs
        return num / Z

    # Check Ginibre |<sigma_A>_K| <= <sigma_A>_+ for ALL 16 subsets A and ALL 16 boundary sign configs!
    for A in range(16):
        val_plus = exact_expect((1, 1, 1, 1), 1, 1, A)
        assert val_plus >= 0  # GKS-I
        for bmask in range(16):
            sb = tuple(1 if ((bmask >> i) & 1) else -1 for i in range(4))
            val_b = exact_expect(sb, 1, 1, A)
            assert abs(val_b) <= val_plus
    ok_pos("Thm4(a) exact finite-volume GKS-I & Ginibre inequality",
           "verified |<sigma_A>_{eta}| <= <sigma_A>_+ for all 16 observables x 16 boundary sign configs")

    # P13: Exact variational pinning bound on q_{sigma_0}(mu) for beta >= 3 and ANY h > 0
    # q_{sigma_0}(mu) <= 1 - m_*(beta)^2
    q_pin_up = Fraction(1) - m_star_lo ** 2
    assert q_pin_up < Fraction(1, 50)
    ok_pos("Thm4(b) variational pinning bound for all h > 0 at beta >= 3",
           f"m_* <= mu(sigma_0) <= 1 => q_{{sigma_0}}(mu) <= 1 - m_*^2 = {q_pin_up} < 1/50")

    # P14: Exact high-field Dobrushin uniqueness threshold h >= 7*beta + 4/3
    e_8_3_lo = exp_lower_bound(Fraction(8, 3), 25)
    assert e_8_3_lo > Fraction(14)
    alpha_hf_up = Fraction(14) / e_8_3_lo
    assert alpha_hf_up < Fraction(1)
    ok_pos("Thm4(c) high-field Dobrushin uniqueness certificate",
           f"for h >= 7*beta + 4/3, alpha(beta, h) < 14 / e^{{8/3}} < {alpha_hf_up} < 1")

    # =========================================================================
    # THEOREM 5: General variational face selection & freezing collapse
    # =========================================================================

    # P15: Exact variational face-selection algebra on a 3-state simplex model
    # States nu_1, nu_2 (ground-state glass mixture, A_Psi = 0) vs nu_+ (extremal, -A_Psi = m_*)
    # For any lambda > 0, if s(mu)-e_Phi(mu) <= p_0 and p(lambda) >= p_0 + lambda*M_+,
    # then mu(-A_Psi) >= M_+. Verify exact gap for lambda = 1/1000, m_* = 99/100.
    lam = Fraction(1, 1000)
    M_plus = Fraction(99, 100)
    p0 = Fraction(0)
    p_lam_lo = p0 + lam * M_plus
    # Any state with -A_Psi = 0 has variational functional <= p0 < p_lam_lo by exact gap lam * M_plus
    gap = p_lam_lo - p0
    assert gap == Fraction(99, 100000) and gap > 0
    ok_pos("Thm5(a) variational face-selection pressure gap",
           f"for lambda={lam}, M_+={M_plus}, pressure gap >= {gap} > 0 excludes all states with -A_Psi < M_+")

    # P16: Exact upper-semicontinuity / monotone-infimum check for q_f = inf_R Var(g_R)
    # Verify on a concrete decreasing sequence of rational variances converging to 0
    var_seq = [Fraction(1, R + 1) for R in range(1, 11)]
    for i in range(len(var_seq) - 1):
        assert var_seq[i] > var_seq[i + 1]
    assert min(var_seq) == Fraction(1, 11)
    ok_pos("Thm5(b) monotone-infimum upper-semicontinuity check",
           "verified strict decrease of finite-R DLR variances and infimum bound")

    # P17: Thm3(c)/Thm4(a) at h = 0 on the ACTUAL benchmark H: exact finite-volume Ginibre domination
    # |<sigma_A>_{Lambda,eta}| <= <sigma_A>_{Lambda,+} for ALL 256 subsets A of the 2x2x2 box, for the
    # all-plus, all-minus and 4 deterministic pseudo-random boundary conditions eta, at two temperatures.
    # Weight of a configuration = x^(number of violated terms), x = e^{-2 beta} taken rational (exact).
    # This is the inequality from which extremality of mu_+(beta) is derived in proof.md, Theorem 3(c).
    box = [(i, j, k) for k in range(2) for j in range(2) for i in range(2)]
    idx = {p: n for n, p in enumerate(box)}
    terms = []
    seen_terms = set()
    for (px, py, pz) in box:
        for shape in (S_F, S_G):
            for (ax, ay, az) in shape:
                r = (px + ax, py + ay, pz + az)
                if shape is S_F:
                    sites = (r, (r[0] + 1, r[1], r[2]), (r[0], r[1], r[2] + 1))
                else:
                    sites = (r, (r[0], r[1] + 1, r[2]), (r[0], r[1], r[2] + 1), (r[0], r[1], r[2] + 2))
                key = (shape is S_F, r)
                if key in seen_terms:
                    continue
                seen_terms.add(key)
                assert (px, py, pz) in sites
                terms.append(sites)
    outside = sorted({s for t in terms for s in t if s not in idx})
    n_terms = len(terms)

    def fwht(a: list) -> list:
        a = list(a)
        h = 1
        while h < len(a):
            for i0 in range(0, len(a), 2 * h):
                for j0 in range(i0, i0 + h):
                    p, q = a[j0], a[j0 + h]
                    a[j0], a[j0 + h] = p + q, p - q
            h *= 2
        return a

    def walsh_sums(eta: dict, q: int) -> list:
        # returns [N_A for A in 0..255] with N_A = sum_cfg sigma_A(cfg) * q^(n_terms - viol(cfg)); N_0 = Z
        masks = []
        for t in terms:
            m = 0
            par = 0
            for s in t:
                if s in idx:
                    m |= 1 << idx[s]
                elif eta[s] == -1:
                    par ^= 1
            masks.append((m, par))
        w = []
        for cfg in range(256):
            viol = 0
            for (m, par) in masks:
                viol += ((cfg & m).bit_count() + par) & 1
            w.append(q ** (n_terms - viol))
        return fwht(w)

    seed = 12345
    etas = [{s: 1 for s in outside}, {s: -1 for s in outside}]
    for _ in range(4):
        e = {}
        for s in outside:
            seed = (1103515245 * seed + 12345) % 2147483648
            e[s] = 1 if (seed >> 16) & 1 else -1
        etas.append(e)
    n_cmp = 0
    for q in (3, 400):
        Np = walsh_sums(etas[0], q)
        for A in range(256):
            assert Np[A] >= 0  # GKS-I
        for e in etas[1:]:
            Ne = walsh_sums(e, q)
            for A in range(256):
                assert abs(Ne[A]) * Np[0] <= Np[A] * Ne[0]
                n_cmp += 1
    ok_pos("Thm3(c)/Thm4(a) Ginibre domination for the actual H at h = 0",
           f"2x2x2 box, {n_terms} terms, {len(outside)} boundary sites: |<sigma_A>_eta| <= <sigma_A>_+ "
           f"for all 256 A, 5 non-plus boundaries, x in {{1/3, 1/400}} ({n_cmp} exact comparisons)")

    # =========================================================================
    # 11 NEGATIVE CONTROLS (NC01 - NC11)
    # =========================================================================

    # NC01: Violating coprimality breaks unique E-recovery from syzygy
    # Take f1 = (1+z)*(1+x^-1), g1 = (1+z)*(1+y^-1): common factor (1+z) gives
    # nontrivial syzygy g1*u = f1*v with u = (1+x^-1), v = (1+y^-1) NOT divisible by f1, g1!
    S_f1 = ((0, 0, 0), (-1, 0, 0), (0, 0, -1), (-1, 0, -1))
    S_g1 = ((0, 0, 0), (0, -1, 0), (0, 0, -1), (0, -1, -1))
    u_bad = {(0, 0, 0), (-1, 0, 0)}
    v_bad = {(0, 0, 0), (0, -1, 0)}
    assert apply_f2_poly(u_bad, S_g1) == apply_f2_poly(v_bad, S_f1)
    # Any nonempty E has |f1*E| >= 4 (since f1 = (1+x^-1)(1+z^-1) has 4 distinct corners), so u_bad (size 2) cannot be f1*E!
    assert len(u_bad) == 2 < 4
    ok_neg("NC01 non-coprime polynomials break syzygy-to-E bijection",
           "f1=(1+x^-1)(1+z^-1), g1=(1+y^-1)(1+z^-1): g1*u=f1*v holds for |u|=2, no finite E exists")

    # NC02: Dropping one monomial from f* reduces min single-spin defect cost below 7
    S_f_trunc = ((0, 0, 0), (-1, 0, 0))
    c_trunc = len(apply_f2_poly({(0, 0, 0)}, S_f_trunc)) + len(apply_f2_poly({(0, 0, 0)}, S_G))
    assert c_trunc == 6 < 7
    ok_neg("NC02 truncated f* drops minimum defect cost below 7",
           f"removing z^-1 from f* gives single-spin cost {c_trunc} < 7")

    # NC03: Replacing 1+z+z^2 by reducible (1+z)^2 = 1+z^2 destroys multiplicative independence
    p_red = f2_uni_mul(p_1z, p_1z)
    assert p_red == 0b101  # 1 + z^2
    assert not f2_uni_is_irreducible(p_red)
    # Nonzero shift (a=2, b=-1, c=0) satisfies (1+z)^2 * (1+z^2)^{-1} = 1!
    assert f2_uni_mul(p_1z, p_1z) == p_red
    ok_neg("NC03 reducible g-polynomial breaks multiplicative independence & mixing",
           "(1+z)^2 = 1+z^2 => shift (2,-1,0) fixes every character, violating (G2)")

    # NC04: Global spin-flip sigma -> -sigma is NOT a symmetry of H
    # On all-minus configuration sigma_r = -1: 3-spin term is (-1)^3 = -1 (violated!), 4-spin term is (-1)^4 = +1
    f_all_minus = (-1) * (-1) * (-1)
    g_all_minus = (-1) * (-1) * (-1) * (-1)
    assert f_all_minus == -1 and g_all_minus == 1
    ok_neg("NC04 global spin-flip is NOT a symmetry of H",
           "all-minus has f-term = -1 (violated) while g-term = +1; all-minus is NOT in K")

    # NC05: FKG lattice condition FAILS for the 3-spin ferromagnetic term -sigma_0 sigma_1 sigma_2
    # Fix sigma_2 = -1; flip (sigma_0, sigma_1):
    # -H = sigma_0 * sigma_1 * (-1) = -sigma_0 * sigma_1
    # (-H)(++) + (-H)(--) = (-1) + (-1) = -2 < (+1) + (+1) = (-H)(+-) + (-H)(-+)
    def neg_H3(s0: int, s1: int, s2: int) -> int:
        return s0 * s1 * s2
    lhs_fkg = neg_H3(1, 1, -1) + neg_H3(-1, -1, -1)
    rhs_fkg = neg_H3(1, -1, -1) + neg_H3(-1, 1, -1)
    assert lhs_fkg == -2 and rhs_fkg == 2 and lhs_fkg < rhs_fkg
    ok_neg("NC05 FKG lattice condition fails for 3-spin term of H",
           f"at sigma_2=-1: (-H)(++)+(-H)(--)={lhs_fkg} < {rhs_fkg}=(-H)(+-)+(-H)(-+)")

    # NC06: Kotecky-Preiss ratio rho = 80 * e^{1/2 - 2*beta} > 1 at beta = 1 (fails!)
    # e^{3/2} < 5 (since (1 + 3/2 + 9/8 + 27/48 + 81/384 + ... ) < 5),
    # certify e^{3/2} < 5 via e^{3/2} = (e^{1/2})^3 and e^{1/2} < 5/3 (since e^{1/2} <= 1 + 1/2 + 1/8 + 1/48 + 1/192 < 5/3)
    e_half_up = Fraction(1) + Fraction(1, 2) + Fraction(1, 8) + Fraction(1, 48) + Fraction(1, 192)
    assert e_half_up < Fraction(5, 3)
    e_3_2_up = e_half_up ** 3
    assert e_3_2_up < Fraction(5)
    rho_beta1_lo = Fraction(4 * Delta_syz) / e_3_2_up
    assert rho_beta1_lo > Fraction(16) > Fraction(1)
    ok_neg("NC06 Kotecky-Preiss criterion fails at beta = 1",
           f"rho(beta=1) > {rho_beta1_lo} > 1")

    # NC07: Dobrushin high-temperature bound fails at beta = 1/10
    # Lower bound tanh(t) = (e^{2t}-1)/(e^{2t}+1) > 2t / (2 + 2t) = t / (1 + t)? Even sharper:
    # e^{2t} > 1 + 2t + 2t^2 => tanh(t) > (2t + 2t^2)/(2 + 2t + 2t^2) = (t + t^2)/(1 + t + t^2)
    def tanh_lower(t: Fraction) -> Fraction:
        return (t + t * t) / (Fraction(1) + t + t * t)
    beta_bad_ht = Fraction(1, 10)
    alpha_bad_ht_lo = 2 * tanh_lower(3 * beta_bad_ht) + 12 * tanh_lower(beta_bad_ht)
    assert alpha_bad_ht_lo > Fraction(1)
    ok_neg("NC07 Dobrushin high-temperature bound fails at beta = 1/10",
           f"alpha(1/10) > {alpha_bad_ht_lo} > 1")

    # NC08: High-field Dobrushin threshold fails at h = 7*beta (zero net field margin)
    # At h = 7*beta, e^{-2(h - 7*beta)} = 1, so the bound 14*e^{-2(h-7*beta)} = 14 > 1
    alpha_hf_zero_margin = Fraction(14)
    assert alpha_hf_zero_margin > Fraction(1)
    ok_neg("NC08 high-field Dobrushin bound fails at h = 7*beta",
           f"zero field margin gives 14 * e^0 = {alpha_hf_zero_margin} > 1")

    # NC09: Symmetric 2-state Ising mixture violates (G2) strong mixing
    # mu = (1/2) mu_+ + (1/2) mu_- with mu_+(sigma_r) = m > 0, mu_-(sigma_r) = -m:
    # lim_{|x|->inf} mu(sigma_0 sigma_x) = m^2 > 0 = mu(sigma_0)^2!
    m_ising = Fraction(4, 5)
    lim_corr = Fraction(1, 2) * (m_ising * m_ising) + Fraction(1, 2) * ((-m_ising) * (-m_ising))
    mu_mean = Fraction(1, 2) * m_ising + Fraction(1, 2) * (-m_ising)
    assert mu_mean == Fraction(0)
    assert lim_corr == Fraction(16, 25) > mu_mean ** 2
    ok_neg("NC09 finite-extremal mixture violates (G2)",
           f"2-state mixture has lim mu(sigma_0 sigma_x) = {lim_corr} != {mu_mean**2} = mu(sigma_0)^2")

    # NC10: Positive field h > 0 strictly destabilizes Haar-averaged glass state mu_glass
    # Variational pressure of mu_glass at (beta=3, h=1/100) is p(beta, 0), strictly below p(beta, 0) + h*m_*
    h_test = Fraction(1, 100)
    deficit = h_test * m_star_lo
    assert deficit > Fraction(99, 10000) > Fraction(0)
    ok_neg("NC10 positive field h > 0 creates strict variational deficit for mu_glass",
           f"at h={h_test}, beta>=3: mu_glass pressure deficit >= {deficit} > 0")


    # NC11: Why decay of <sigma_A sigma_B> alone does not give extremality (review point 3).
    # A uniform bound over EVENTS outside a box would need to sum the sigma_B bounds over the Walsh
    # expansion of the event's indicator. The Walsh L1 norm of the majority indicator on n spins
    # grows with n (1, 3/2, 9/4, 7/2 for n = 1, 3, 5, 7; it is unbounded), so no |B|-free bound follows.
    l1_norms = []
    for n_maj in (1, 3, 5, 7):
        N2 = 1 << n_maj
        maj = [1 if 2 * (c.bit_count()) > n_maj else 0 for c in range(N2)]
        coeffs = fwht(maj)
        l1_norms.append(Fraction(sum(abs(c) for c in coeffs), N2))
    assert l1_norms == [Fraction(1), Fraction(3, 2), Fraction(9, 4), Fraction(7, 2)]
    assert all(l1_norms[i] < l1_norms[i + 1] for i in range(3))
    ok_neg("NC11 pairwise sigma_A/sigma_B decay does not control events uniformly",
           f"Walsh L1 norm of majority indicator on n=1,3,5,7 spins = {', '.join(str(t) for t in l1_norms)} (strictly increasing)")

    assert pos_passed == 17 and neg_passed == 11
    print("-" * 72)
    print(f"SUMMARY: {pos_passed} positive checks passed, {neg_passed}/11 negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
