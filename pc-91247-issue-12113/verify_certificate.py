#!/usr/bin/env python3
"""
Standalone exact rational verifier for the disproof of PC-91247 (proposal #11157):
"Can kites and isosceles triangles maximize added rotational inertia
at prescribed translational added masses?"

Uses ONLY Python standard library exact integer and Fraction arithmetic
(zero floating-point operations in any proof check or certificate).

This package was first filed under the wrong problem number PC-91040
(physics-commons issue #12113); PC-91040 is a different problem (#9296,
three-dimensional added mass and Stokes pressure drag). Check 7 and negative
controls NC7-NC8 record this correction.

The verifier checks the finite exact rational inequalities and identities used
in proof.md; the analytic reductions (limits, majorization, dominated
convergence) are argued in proof.md and are not re-derived here.

Run:
    GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt

Fail-closed under -O:
    python3 -O verify_certificate.py   -> exits with code 2.

No timing is printed, so the output is byte-identical on every run.
"""

import sys
from fractions import Fraction


# Problem bookkeeping (Revision 2, 2026-12-28): the question certified here is
# the one in physics-commons proposal #11157, accepted as PC-91247. It concerns
# compact convex sections in the plane (dimension 2).
PROBLEM = {"id": "PC-91247", "issue": 11157, "dimension": 2}
# Superseded label from the original filing of #12113. PC-91040 is proposal #9296,
# on three-dimensional convex bodies (added mass and Stokes pressure drag).
SUPERSEDED = {"id": "PC-91040", "issue": 9296, "dimension": 3}
# Ambient dimension of every object handled by this certificate (exterior
# conformal maps of planar sections).
CERTIFICATE_DIMENSION = 2
# Registry of the two problem numbers involved (from the physics-commons issues).
REGISTRY = {"PC-91247": (11157, 2), "PC-91040": (9296, 3)}


def check_problem_identity(claim_id, claim_issue):
    """Accept a (problem number, source issue) pair only if it matches the registry
    and the problem's dimension matches the dimension of this certificate."""
    if claim_id not in REGISTRY:
        return False, f"unknown problem number {claim_id}"
    issue, dim = REGISTRY[claim_id]
    if issue != claim_issue:
        return False, f"{claim_id} is proposal #{issue}, not #{claim_issue}"
    if dim != CERTIFICATE_DIMENSION:
        return False, f"{claim_id} concerns dimension {dim}, certificate is planar (dimension {CERTIFICATE_DIMENSION})"
    return True, f"{claim_id} = proposal #{claim_issue}, planar (dimension {dim})"


def poly_add(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def poly_sub(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(n)]


def poly_shift_scale(p, shift, scale):
    return [0] * shift + [c * scale for c in p]


def poly_mul_int(p, q):
    res = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    res[i + j] += a * b
    return res


def frac_str(x, digits=10):
    """Exact decimal truncation of a Fraction using pure integer arithmetic (zero floats)."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10 ** digits
    scaled = (ax.numerator * scale) // ax.denominator
    int_part, frac_part = divmod(scaled, scale)
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


def check_proposition_1_hexagon_algebra(gamma_corrupt=Fraction(0)):
    """
    Verify exact algebraic identities for the centrally symmetric convex hexagon family:
      w_{h,s}(z) = z^2 * (h + c z^2 + z^4) / (1 + c z^2 + h z^4),  c = s*(1 + h),
      D_{h,s}(z) = (1 - z^2)^alpha * (1 + q z^2 + z^4)^gamma,
      q = 1 - h + c,  alpha = (1+h)(1+s)/(3+s-h(1-s)),  gamma = (1-h)/(3+s-h(1-s)).
    Checked over exact rational test grid (sufficient for degree <= 3 polynomial identity).
    """
    test_h = [Fraction(1, 5), Fraction(1, 2), Fraction(4, 5), Fraction(19, 20)]
    test_s = [Fraction(1, 4), Fraction(3, 5), Fraction(9, 10), Fraction(1249, 1250)]
    for h in test_h:
        for s in test_s:
            c = s * (1 + h)
            q = 1 - h + c
            denom = 3 + s - h * (1 - s)
            alpha = (1 + h) * (1 + s) / denom
            gamma = (1 - h) / denom + gamma_corrupt

            # Check positivity and non-degeneracy of prevertices
            if not (alpha > 0 and gamma > 0 and alpha + 2 * gamma == 1 and 0 < q < 2):
                return False, f"Parameter bounds failed at h={h}, s={s}"

            # Identity 1: (1 + c u + h u^2) - u*(h + c u + u^2) == (1 - u)*(1 + q u + u^2)
            lhs1 = [Fraction(1), c - h, h - c, Fraction(-1)]
            rhs1 = [Fraction(1), q - 1, 1 - q, Fraction(-1)]
            if lhs1 != rhs1:
                return False, f"Factorization identity failed at h={h}, s={s}"

            # Identity 2: alpha*(1 + q u + u^2) - gamma*(q + 2 u)*(1 - u) == h + c u + u^2
            # (q + 2u)(1 - u) = q + (2 - q) u - 2 u^2
            lhs2 = [
                alpha - gamma * q,
                alpha * q - gamma * (2 - q),
                alpha + 2 * gamma,
            ]
            rhs2 = [h, c, Fraction(1)]
            if lhs2 != rhs2:
                return False, f"ODE partial-fraction identity failed at h={h}, s={s}"

    return True, "16/16 exact rational (h, s) grid points verified (degree <= 3 polynomial identities)"


def check_lemma_1_constants():
    """Verify exact elementary rational constants in Lemma 1."""
    # Telescoping bound: sum_{k=2}^inf 1/k^3 < 1/8 + (1/2)*(1/2^2) = 1/4
    zeta3_minus_1_ub = Fraction(1, 8) + Fraction(1, 2) * Fraction(1, 4)
    assert zeta3_minus_1_ub == Fraction(1, 4)
    # Upper bound constant: 2/3 + 2 + 3*(3/2 + 1 + 1/4) = 8/3 + 33/4 = 131/12 < 12
    c_upper = Fraction(2, 3) + Fraction(2, 1) + 3 * (Fraction(3, 2) + Fraction(1, 1) + Fraction(1, 4))
    assert c_upper == Fraction(131, 12) and c_upper < 12
    # Lower bound constant: 2 + 2 + 1 = 5 < 6
    c_lower = Fraction(2, 1) + Fraction(2, 1) + Fraction(1, 1)
    assert c_lower == Fraction(5, 1) and c_lower < 6
    return True, f"sum(k^-3, k>=2) < {zeta3_minus_1_ub}, C_upper={c_upper} < 12, C_lower={c_lower} < 6"


def compute_hexagon_lambda_sq_lb(s, M=250):
    """
    Compute exact rational lower bound on Lambda(s)^2 = (2 s^2 / 9) / I(s)
    using exact Chebyshev polynomials T_m(s) up to m = M and the exact
    telescoping tail bound 1 / ((1 + s)^2 * (M - 1)^2).
    """
    assert Fraction(0) < s <= Fraction(1)
    assert M >= 4
    T = [Fraction(1), s]
    for _ in range(1, M):
        T.append(2 * s * T[-1] - T[-2])

    e = [Fraction(0)] * (M + 1)
    for m in range(1, M + 1):
        num = (1 - T[m]) if (m % 2 == 0) else (1 + T[m])
        e[m] = num / (m * (1 + s))

    assert e[1] == Fraction(1)
    assert e[1] - e[2] == s

    I_partial = Fraction(1)
    for m in range(2, M + 1):
        diff = e[m - 1] - e[m]
        I_partial += (diff * diff) / (2 * m - 1)

    tail_ub = Fraction(1, 1) / ((1 + s) ** 2 * (M - 1) ** 2)
    I_ub = I_partial + tail_ub
    lam_sq_lb = (Fraction(2, 9) * s * s) / I_ub
    return I_partial, tail_ub, I_ub, lam_sq_lb


def check_rhombus_partial_fractions(M_check=200):
    """Verify exact partial-fraction identity for the rhombus series I(1) = 2 ln 2."""
    for m in range(M_check + 1):
        lhs = Fraction(1, (4 * m + 1) * (2 * m + 1) ** 2) + Fraction(1, (4 * m + 3) * (2 * m + 1) ** 2)
        rhs = 4 * (Fraction(1, 4 * m + 1) + Fraction(1, 4 * m + 3) - Fraction(2, 4 * m + 2))
        assert lhs == rhs, f"Partial fraction mismatch at m={m}"
    return True, f"Verified for all m = 0..{M_check}"


def build_case1_polynomial(N=64):
    """
    Build exact even polynomial P_N(u) = Phi_N(sqrt(u)) = 1 + sum_{n=3}^N (n-1) bt_n(t)^2
    from the exact ODE recurrence for Case 1 (h = 1 - delta -> 1^-).
    """
    # c_0(t) = 1, c_m(t) = -2 t c_{m-1}(t) + 2 t c_{m-3}(t) + c_{m-4}(t)
    c = [[1]]
    for m in range(1, N - 1):
        p = poly_shift_scale(c[m - 1], 1, -2)
        if m >= 3:
            p = poly_add(p, poly_shift_scale(c[m - 3], 1, 2))
        if m >= 4:
            p = poly_add(p, c[m - 4])
        c.append(p)

    # Cross-check bt_3 and bt_4 and all bt_n(0) against closed-form rhombus values
    P = [Fraction(1)]
    for n in range(3, N + 1):
        if n == 3:
            num, den = [-x for x in c[1]], 3
            assert num == [0, 2] and den == 3
        else:
            num = poly_sub([2 * n * x for x in c[n - 4]], [2 * (n - 2) * x for x in c[n - 2]])
            den = n * (n - 2) * (n - 1)
            if n == 4:
                assert Fraction(num[0], den) == Fraction(1, 3)
                assert num[1] == 0
                assert Fraction(num[2], den) == Fraction(-2, 3)

        # Cross-check constant term bt_n(0) against exact rhombus coefficients
        bt0 = Fraction(num[0], den)
        if n % 2 == 1:
            assert bt0 == 0, f"Odd n={n} has nonzero bt_n(0)={bt0}"
        else:
            if n % 4 == 0:
                j = (n - 4) // 4
                expected = Fraction(1, (4 * j + 3) * (2 * j + 1))
            else:
                j = (n - 2) // 4
                expected = Fraction(-1, (4 * j + 1) * (2 * j + 1))
            assert bt0 == expected, f"bt_{n}(0)={bt0} != {expected}"

        sq = poly_mul_int(num, num)
        for idx in range(1, len(sq), 2):
            assert sq[idx] == 0, f"Unexpected odd power in bt_{n}(t)^2 at degree {idx}"

        scale = Fraction(n - 1, den * den)
        even_len = (len(sq) + 1) // 2
        if len(P) < even_len:
            P.extend([Fraction(0)] * (even_len - len(P)))
        for j in range(even_len):
            if sq[2 * j]:
                P[j] += scale * sq[2 * j]

    return P


def bernstein_coefficients_on_interval(Q_poly, a, b):
    """
    Compute exact coefficients of R(y) = (1 + y)^d * Q((a + b y)/(1 + y))
    for y in [0, inf). Every coefficient strictly positive => Q(u) > 0 for all u in [a, b].
    """
    deg = len(Q_poly) - 1
    R = [Q_poly[deg]]
    p1y = [Fraction(1)]
    for k in range(deg - 1, -1, -1):
        # Multiply p1y by (1 + y)
        new_p1y = [Fraction(0)] * (len(p1y) + 1)
        for i, val in enumerate(p1y):
            new_p1y[i] += val
            new_p1y[i + 1] += val
        p1y = new_p1y

        # Multiply R by (a + b y)
        new_R = [Fraction(0)] * (len(R) + 1)
        for i, val in enumerate(R):
            new_R[i] += val * a
            new_R[i + 1] += val * b

        # Add Q_poly[k] * p1y
        qk = Q_poly[k]
        for i, val in enumerate(p1y):
            new_R[i] += qk * val
        R = new_R
    return R


def check_concave_quadratic_phi4(C_thresh, u_lo, u_hi):
    """
    Check Q_4(u) = Phi_4(sqrt(u)) - C_thresh * (1 - 2 u)^2 > 0 on [u_lo, u_hi],
    where Phi_4(sqrt(u)) = 4/3 - (4/9) u + (4/3) u^2.
    """
    q0 = Fraction(4, 3) - C_thresh
    q1 = Fraction(-4, 9) + 4 * C_thresh
    q2 = Fraction(4, 3) - 4 * C_thresh
    val_lo = q0 + q1 * u_lo + q2 * u_lo * u_lo
    val_hi = q0 + q1 * u_hi + q2 * u_hi * u_hi
    ok = (q2 < 0) and (val_lo > 0) and (val_hi > 0)
    return ok, q2, val_lo, val_hi


def main():
    # Fail closed if Python is invoked with -O (assertions disabled)
    if not __debug__:
        sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
        sys.exit(2)

    print("=== PC-91247 Exact Rational Disproof Certificate Verifier ===")
    print("Arithmetic: pure Python stdlib int / fractions.Fraction (zero floats)")
    print()

    # Shared rational separation thresholds
    # Kite+Isosceles upper bound: Lambda^2 < 16034/100000 = 8017/50000
    # Hexagon lower bound:        Lambda^2 > 16035/100000 = 3207/20000
    THRESH_KITE_SQ = Fraction(16034, 100000)
    THRESH_HEX_SQ = Fraction(16035, 100000)
    C_THRESH = Fraction(2, 9) / THRESH_KITE_SQ  # = 100000 / 72153
    assert C_THRESH == Fraction(100000, 72153)
    assert THRESH_KITE_SQ < THRESH_HEX_SQ

    # -------------------------------------------------------------------------
    # CHECK 1: Proposition 1 (Hexagon algebraic ODE & factorization identities)
    # -------------------------------------------------------------------------
    ok1, msg1 = check_proposition_1_hexagon_algebra()
    assert ok1, msg1
    print(f"[PASS] Check 1 (Proposition 1 - Hexagon exact product formula): {msg1}")

    # -------------------------------------------------------------------------
    # CHECK 2: Lemma 1 (Universal high-anisotropy energy bound constants)
    # -------------------------------------------------------------------------
    ok2, msg2 = check_lemma_1_constants()
    assert ok2, msg2
    print(f"[PASS] Check 2 (Lemma 1 - Elementary energy bound constants): {msg2}")

    # -------------------------------------------------------------------------
    # CHECK 3: Theorem 1 (Hexagon witness s = 1249/1250, M = 250)
    # -------------------------------------------------------------------------
    s_wit = Fraction(1249, 1250)
    M_hex = 250
    I_part, tail_ub, I_ub, lam_hex_sq_lb = compute_hexagon_lambda_sq_lb(s_wit, M_hex)
    assert lam_hex_sq_lb > THRESH_HEX_SQ, "Hexagon lower bound failed threshold!"
    print(f"[PASS] Check 3 (Theorem 1 - Hexagon s={s_wit}, M={M_hex}):")
    print(f"       I_partial(s) = {frac_str(I_part, 10)}")
    print(f"       tail_ub      = {frac_str(tail_ub, 10)}")
    print(f"       I_ub(s)      = {frac_str(I_ub, 10)}")
    print(f"       Lambda(s)^2 >= {frac_str(lam_hex_sq_lb, 10)} > {frac_str(THRESH_HEX_SQ, 10)} = {THRESH_HEX_SQ}")

    # -------------------------------------------------------------------------
    # CHECK 4: Theorem 1 & Case 2 (Rhombus partial fractions & Case 2 bound)
    # -------------------------------------------------------------------------
    ok4, msg4 = check_rhombus_partial_fractions(200)
    assert ok4, msg4
    P64 = build_case1_polynomial(64)
    phi64_0 = P64[0]
    lam_case2_sq_ub = Fraction(2, 9) / phi64_0
    assert lam_case2_sq_ub < THRESH_KITE_SQ, "Case 2 upper bound failed!"
    print(f"[PASS] Check 4 (Theorem 1 & Case 2 - Rhombus identity & h -> -1^+ bound):")
    print(f"       Partial fractions: {msg4}")
    print(f"       Phi_64(0)    = {frac_str(phi64_0, 10)}")
    print(f"       Lambda_2^2  <= {frac_str(lam_case2_sq_ub, 10)} < {frac_str(THRESH_KITE_SQ, 10)} = {THRESH_KITE_SQ}")

    # -------------------------------------------------------------------------
    # CHECK 5: Theorem 2 (Case 1, h -> +1^- on all of t in [0, 1/sqrt(2)])
    # -------------------------------------------------------------------------
    # 5a: Subinterval u = t^2 in [1/64, 1/2] via concave quadratic Phi_4
    ok5a, q2_4, vlo_4, vhi_4 = check_concave_quadratic_phi4(C_THRESH, Fraction(1, 64), Fraction(1, 2))
    assert ok5a, "Concave quadratic check on [1/64, 1/2] failed!"
    print(f"[PASS] Check 5a (Theorem 2 - Case 1 on t in [1/8, 1/sqrt(2)], u in [1/64, 1/2]):")
    print(f"       Q_4 u^2 coeff = {frac_str(q2_4, 10)} < 0 (strictly concave)")
    print(f"       Q_4(1/64)     = {frac_str(vlo_4, 10)} > 0")
    print(f"       Q_4(1/2)      = {frac_str(vhi_4, 10)} > 0")

    # 5b: Subinterval u = t^2 in [0, 1/64] via exact Bernstein certificate on Q_64(u)
    Q64 = list(P64)
    Q64[0] -= C_THRESH
    Q64[1] += 4 * C_THRESH
    Q64[2] -= 4 * C_THRESH
    R64 = bernstein_coefficients_on_interval(Q64, Fraction(0), Fraction(1, 64))
    min_R64 = min(R64)
    assert min_R64 > 0, "Bernstein certificate on [0, 1/64] failed!"
    assert min_R64 > Fraction(1, 10000)
    print(f"[PASS] Check 5b (Theorem 2 - Case 1 on t in [0, 1/8], u in [0, 1/64]):")
    print(f"       Exact degree-{len(Q64)-1} Bernstein certificate on single interval [0, 1/64]:")
    print(f"       All {len(R64)}/{len(R64)} coefficients strictly positive; min = {frac_str(min_R64, 10)} > 0.0001")

    # -------------------------------------------------------------------------
    # CHECK 6: Theorem 3 (Strict separation gap)
    # -------------------------------------------------------------------------
    gap_sq = lam_hex_sq_lb - THRESH_KITE_SQ
    assert gap_sq > Fraction(1, 100000)
    print(f"[PASS] Check 6 (Theorem 3 - Main Disproof Separation):")
    print(f"       sup_{{P in F}} limsup Lambda(P)^2 < {frac_str(THRESH_KITE_SQ, 10)}")
    print(f"       < {frac_str(THRESH_HEX_SQ, 10)} < {frac_str(lam_hex_sq_lb, 10)} <= Lambda(H_{{h,1249/1250}})^2")
    print(f"       Certified strict margin in Lambda^2: +{frac_str(gap_sq, 10)} > 0.00001")

    # -------------------------------------------------------------------------
    # CHECK 7: Problem identity (bookkeeping for the Revision 2 renumbering)
    # -------------------------------------------------------------------------
    ok7, msg7 = check_problem_identity(PROBLEM["id"], PROBLEM["issue"])
    assert ok7, msg7
    assert PROBLEM["dimension"] == CERTIFICATE_DIMENSION
    print(f"[PASS] Check 7 (Problem identity - bookkeeping): {msg7}")
    print()

    # -------------------------------------------------------------------------
    # ADVERSARIAL NEGATIVE CONTROLS (all 8 MUST reject / fail)
    # -------------------------------------------------------------------------
    print("=== Adversarial Negative Controls ===")

    # NC1: Rhombus (s = 1) must NOT clear THRESH_HEX_SQ
    _, _, _, lam_rh_lb = compute_hexagon_lambda_sq_lb(Fraction(1), 250)
    assert not (lam_rh_lb > THRESH_HEX_SQ), "NC1 failed: rhombus should not beat threshold!"
    print(f"[PASS] NC1 (Rhombus s=1 rejected): Lambda(1)^2 lb = {frac_str(lam_rh_lb, 10)} <= {frac_str(THRESH_HEX_SQ, 10)}")

    # NC2: Over-beveled hexagon (s = 995/1000) must NOT clear THRESH_HEX_SQ
    _, _, _, lam_over_lb = compute_hexagon_lambda_sq_lb(Fraction(995, 1000), 250)
    assert not (lam_over_lb > THRESH_HEX_SQ), "NC2 failed: s=995/1000 should not beat threshold!"
    print(f"[PASS] NC2 (Over-beveled s=995/1000 rejected): Lambda^2 lb = {frac_str(lam_over_lb, 10)} <= {frac_str(THRESH_HEX_SQ, 10)}")

    # NC3: Too-tight Case 1 threshold (Lambda^2 < 16030/100000) must FAIL Bernstein certificate
    C_bad = Fraction(2, 9) / Fraction(16030, 100000)
    Q64_bad = list(P64)
    Q64_bad[0] -= C_bad
    Q64_bad[1] += 4 * C_bad
    Q64_bad[2] -= 4 * C_bad
    min_bad = min(bernstein_coefficients_on_interval(Q64_bad, Fraction(0), Fraction(1, 64)))
    assert not (min_bad > 0), "NC3 failed: too-tight threshold should fail!"
    print(f"[PASS] NC3 (Too-tight threshold 16030/100000 rejected): min Bernstein = {frac_str(min_bad, 10)} <= 0")

    # NC4: Too-low truncation N = 20 in Case 1 must FAIL Bernstein certificate against C_THRESH
    P20 = build_case1_polynomial(20)
    Q20 = list(P20)
    Q20[0] -= C_THRESH
    Q20[1] += 4 * C_THRESH
    Q20[2] -= 4 * C_THRESH
    min_20 = min(bernstein_coefficients_on_interval(Q20, Fraction(0), Fraction(1, 64)))
    assert not (min_20 > 0), "NC4 failed: N=20 truncation should fail!"
    print(f"[PASS] NC4 (Insufficient truncation N=20 rejected): min Bernstein = {frac_str(min_20, 10)} <= 0")

    # NC5: Corrupted hexagon exponent gamma + 1/100 must FAIL Proposition 1 ODE identity
    ok_nc5, msg_nc5 = check_proposition_1_hexagon_algebra(gamma_corrupt=Fraction(1, 100))
    assert not ok_nc5, "NC5 failed: corrupted gamma should fail!"
    print(f"[PASS] NC5 (Corrupted gamma+1/100 rejected): {msg_nc5}")

    # NC6: Concave quadratic Phi_4 on full [0, 1/2] must FAIL (since Q_4(0) < 0)
    ok_nc6, _, vlo_nc6, _ = check_concave_quadratic_phi4(C_THRESH, Fraction(0), Fraction(1, 2))
    assert not ok_nc6, "NC6 failed: Phi_4 on [0, 1/2] should fail!"
    print(f"[PASS] NC6 (Phi_4 on full [0, 1/2] rejected): Q_4(0) = {frac_str(vlo_nc6, 10)} < 0")

    # NC7: the superseded filing "PC-91040 (#11157)" must be rejected:
    # PC-91040 is proposal #9296, not #11157.
    ok_nc7, msg_nc7 = check_problem_identity(SUPERSEDED["id"], PROBLEM["issue"])
    assert not ok_nc7, "NC7 failed: superseded label PC-91040 (#11157) should be rejected!"
    print(f"[PASS] NC7 (Superseded filing PC-91040 (#11157) rejected): {msg_nc7}")

    # NC8: the superseded verdict "PC-91040 disproved" must be rejected:
    # PC-91040 (#9296) concerns three-dimensional bodies; this certificate is planar.
    ok_nc8, msg_nc8 = check_problem_identity(SUPERSEDED["id"], SUPERSEDED["issue"])
    assert not ok_nc8, "NC8 failed: a verdict on PC-91040 (#9296) should be rejected!"
    print(f"[PASS] NC8 (Superseded verdict on PC-91040 (#9296) rejected): {msg_nc8}")

    print()
    print("ALL 7 MAIN CHECKS AND 8/8 ADVERSARIAL NEGATIVE CONTROLS PASSED.")
    print("VERDICT: PC-91247 (#11157) answered No for all sufficiently high anisotropy; the exact")
    print("rational inequalities used in proof.md hold (the analytic steps are argued in proof.md).")


if __name__ == "__main__":
    main()
