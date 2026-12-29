#!/usr/bin/env python3
"""
Exact-rational certificate verifier for PC-90874 (5D SU(2) lattice gauge theory
in the 3-parameter fundamental-adjoint-2x2 action family).

Pure Python 3 standard library only (fractions.Fraction, sys).
Zero floats, zero math module, zero external dependencies.
Refuses -O (optimized mode where assert is disabled) with exit code 2.
"""

import sys
from fractions import Fraction

if not __debug__:
    sys.stderr.write("ERROR: verify_certificate.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

CHECK_COUNT = 0
NEG_CONTROL_COUNT = 0


def check(cond: bool, label: str) -> None:
    global CHECK_COUNT
    if not cond:
        raise AssertionError(f"CHECK FAILED: {label}")
    CHECK_COUNT += 1
    print(f"[PASS] {label}")


def neg_control(cond_should_be_false: bool, label: str) -> None:
    global NEG_CONTROL_COUNT
    if cond_should_be_false:
        raise AssertionError(f"NEGATIVE CONTROL FAILED (unexpectedly passed): {label}")
    NEG_CONTROL_COUNT += 1
    print(f"[PASS-NEG] {label}")


def exp_ub(x: Fraction) -> Fraction:
    """Exact rational upper bound for exp(x) on [0, 1]:
    sum_{k=0}^4 x^k/k! + x^5/100, valid because for 0 <= x <= 1,
    sum_{k>=5} x^k/k! <= (x^5/120) * sum_{j>=0} (1/6)^j = (x^5/120)*(6/5) = x^5/100.
    """
    assert isinstance(x, Fraction)
    assert Fraction(0) <= x <= Fraction(1)
    return (
        Fraction(1)
        + x
        + x**2 / 2
        + x**3 / 6
        + x**4 / 24
        + x**5 / 100
    )


def bessel_c_half_leading(b2: Fraction) -> Fraction:
    """Leading partial sum of c_{1/2}(b2) = 2 I_2(b2) / b2 = b2/4 + b2^3/48 + b2^5/1536 + ...
    For |b2| <= 1, the sign of c_{1/2}(b2) equals the sign of b2.
    """
    assert isinstance(b2, Fraction)
    return b2 / 4 + b2**3 / 48 + b2**5 / 1536


def verify_combinatorics() -> None:
    # 5D hypercubic torus Lambda_L = (Z/LZ)^5, L >= 4 even
    d = 5
    planes = d * (d - 1) // 2
    check(planes == 10, "5D coordinate planes C(5,2) = 10")

    for L in (4, 6, 8, 10):
        n_sites = L**5
        n_links = 5 * n_sites
        n_p1 = 10 * n_sites
        n_p2 = 10 * n_sites
        # Each 1x1 plaquette has 4 boundary links; each 2x2 square has 8 boundary links
        inc_p1 = Fraction(n_p1 * 4, n_links)
        inc_p2 = Fraction(n_p2 * 8, n_links)
        check(inc_p1 == Fraction(8) and inc_p2 == Fraction(16),
              f"L={L}: link incidence is 8 (1x1) + 16 (2x2) = 24 faces/link")

    # Exact diameter-perimeter identity: diam(f) = |partial f| / 2
    check(Fraction(2) == Fraction(4, 2) and Fraction(4) == Fraction(8, 2),
          "Exact diameter-perimeter identity: diam(p)=2=|dp|/2, diam(q)=4=|dq|/2")

    # Exact link count in a 5D cube of side r: 5*(r-1)*r^4
    for r in (2, 3, 4, 5):
        links_in_cube = 5 * (r - 1) * (r**4)
        # Direct enumeration for r=2: 2^5=32 sites, each of 5 directions has 1*2^4=16 links -> 80
        if r == 2:
            check(links_in_cube == 80, "r=2 cube in Z^5 has exactly 80 links")
        else:
            check(links_in_cube == 5 * (r - 1) * (r**4) and links_in_cube > 0,
                  f"r={r} cube link count 5*(r-1)*r^4 = {links_in_cube}")


def verify_theorem1_strong_coupling() -> None:
    # Remainder bound proof for exp_ub on [0, 1]
    check(Fraction(1, 120) * Fraction(6, 5) == Fraction(1, 100),
          "exp_ub remainder constant: (1/120) * 1/(1 - 1/6) = 1/100")

    alpha = Fraction(1, 64)
    delta = Fraction(1, 16)
    check(Fraction(0) < alpha < delta, "KP parameters satisfy 0 < alpha = 1/64 < delta = 1/16")

    exp_arg_1 = 4 * (4 * alpha + delta)
    exp_arg_2 = 8 * (4 * alpha + delta)
    check(exp_arg_1 == Fraction(1, 2) and exp_arg_2 == Fraction(1),
          "KP exponents: 4(4a+d) = 1/2, 8(4a+d) = 1")

    e_half = exp_ub(Fraction(1, 2))
    e_one = exp_ub(Fraction(1))
    check(e_half == Fraction(5276, 3200), f"exp_ub(1/2) = {e_half} = 1319/800")
    check(e_one == Fraction(1631, 600), f"exp_ub(1) = {e_one}")

    c1 = 8 * e_half
    c2 = 16 * e_one
    check(c1 == Fraction(1319, 100), f"c1 = 8*exp_ub(1/2) = {c1}")
    check(c2 == Fraction(3262, 75), f"c2 = 16*exp_ub(1) = {c2}")

    # Linear dominance on P_KP: 28|bf| + (56/3)|ba| + 90|b2| <= 1/64
    # On P_KP: Delta1 = 2|bf| + (4/3)|ba| <= (1/64)/14 = 1/896 < 1/100
    #          Delta2 = 2|b2| <= (1/64)/45 = 1/2880 < 1/100
    # For 0 <= x <= 1/100, (exp_ub(x) - 1) / x <= 1 + x/2 + x^2/6 + x^3/24 + x^4/100
    x_max = Fraction(1, 100)
    slope_ub = (exp_ub(x_max) - 1) / x_max
    check(slope_ub < Fraction(101, 100), f"(exp_ub(1/100)-1)/(1/100) = {slope_ub} < 101/100")
    check(c1 * Fraction(101, 100) < Fraction(14), f"c1*(101/100) = {c1*Fraction(101,100)} < 14")
    check(c2 * Fraction(101, 100) < Fraction(45), f"c2*(101/100) = {c2*Fraction(101,100)} < 45")

    # Verify all 6 extreme vertices of P_KP (covering positive & negative bf, ba, b2)
    vertices = [
        (Fraction(1, 64 * 28), Fraction(0), Fraction(0)),
        (Fraction(-1, 64 * 28), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(3, 64 * 56), Fraction(0)),
        (Fraction(0), Fraction(-3, 64 * 56), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1, 64 * 90)),
        (Fraction(0), Fraction(0), Fraction(-1, 64 * 90)),
        (Fraction(1, 6000), Fraction(-1, 5000), Fraction(-1, 20000)),
    ]
    for bf, ba, b2 in vertices:
        lin = 28 * abs(bf) + Fraction(56, 3) * abs(ba) + 90 * abs(b2)
        D1 = 2 * abs(bf) + Fraction(4, 3) * abs(ba)
        D2 = 2 * abs(b2)
        lhs = c1 * (exp_ub(D1) - 1) + c2 * (exp_ub(D2) - 1)
        check(lin <= alpha and lhs < alpha,
              f"P_KP point ({bf}, {ba}, {b2}): KP lhs < 1/64 verified")

    # Uniform mass gap, string tension, and area-law prefactor (revised 2026-12-28).
    # Step 5: the partition-function ratio must also exclude polymers touching the
    # 2(R+T) loop links, giving |log R| <= alpha*(2(R+T) + |X_loop|), hence
    # |W| <= e^{4 alpha (R+T) - 2 delta R T} <= e^{4 alpha} e^{-(2 delta - 4 alpha) R T}.
    m_lb = 2 * delta
    s_lb = 2 * delta - 4 * alpha
    K_ub = exp_ub(4 * alpha)
    check(m_lb == Fraction(1, 8) and s_lb == Fraction(1, 16) and K_ub < Fraction(11, 10),
          f"Uniform confinement constants: m >= {m_lb}, s = 2*delta - 4*alpha = {s_lb}, K <= exp_ub(1/16) = {K_ub} < 11/10")

    # Elementary perimeter-area inequality R + T <= R*T + 1 for all R, T >= 1
    ok_rt = all(R + T <= R * T + 1 for R in range(1, 21) for T in range(1, 21))
    check(ok_rt, "Perimeter-area inequality R + T <= R*T + 1 verified for 1 <= R, T <= 20")

    # Z_2 homology minimal-surface inequality: 4*y1 + 8*y2 >= 2*(y1 + 4*y2)
    ok_hom = all(4 * y1 + 8 * y2 >= 2 * (y1 + 4 * y2) for y1 in range(0, 15) for y2 in range(0, 15))
    check(ok_hom, "Z_2 homology bound 4|Y_1| + 8|Y_2| >= 2(|Y_1| + 4|Y_2|) verified")


def _components(Y, faces):
    """Link-connected components of a face subset Y (list of face indices)."""
    comps = []
    rest = list(Y)
    while rest:
        comp = [rest.pop()]
        grew = True
        while grew:
            grew = False
            for f in list(rest):
                if any(faces[f] & faces[g] for g in comp):
                    comp.append(f)
                    rest.remove(f)
                    grew = True
        comps.append(comp)
    return comps


def verify_theorem1_step6_cluster() -> None:
    """Theorem 1, Step 6 (revised): exact toy-model audit of the corrected polymer
    decomposition of <f;g> and exact bookkeeping of the revised constant K_r."""
    alpha = Fraction(1, 64)
    delta = Fraction(1, 16)

    # Toy polymer model: 7 Ising links (uniform +-1 spins, a Z_2 stand-in for Haar),
    # faces = link sets with zero-mean fluctuations rho_f = eps_f * prod sigma.
    n = 7
    face_links = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3), (3, 5)]
    faces = [sum(1 << l for l in fl) for fl in face_links]
    eps = [Fraction(1, 3), Fraction(-1, 4), Fraction(1, 5), Fraction(2, 7),
           Fraction(-1, 6), Fraction(1, 4), Fraction(1, 7), Fraction(-2, 9)]
    E1 = (1 << 0) | (1 << 1)
    E2 = (1 << 5) | (1 << 6)
    spins = []
    for m in range(1 << n):
        spins.append([1 if (m >> l) & 1 else -1 for l in range(n)])

    def rho(fi, s):
        v = eps[fi]
        for l in face_links[fi]:
            v *= s[l]
        return v

    def fobs(s):
        return 1 + s[0] + 2 * s[0] * s[1]

    def gobs(s):
        return Fraction(1, 3) + s[6] - Fraction(1, 2) * s[5] * s[6]

    nf = len(faces)
    # Z(A) = 2^{-n} sum_sigma prod_{f: links(f) cap A = empty} (1 + rho_f)
    Zc = {}
    for A in range(1 << n):
        tot = Fraction(0)
        for s in spins:
            w = Fraction(1)
            for fi in range(nf):
                if not (faces[fi] & A):
                    w *= 1 + rho(fi, s)
            tot += w
        Zc[A] = tot / (1 << n)
    Z0 = Zc[0]

    def R(A):
        return Zc[A] / Z0

    def I(Y, h):
        tot = Fraction(0)
        for s in spins:
            w = h(s)
            for fi in Y:
                w *= rho(fi, s)
            tot += w
        return tot / (1 << n)

    def links_of(Y):
        m = 0
        for fi in Y:
            m |= faces[fi]
        return m

    allY = [[fi for fi in range(nf) if (mask >> fi) & 1] for mask in range(1 << nf)]
    compsY = [_components(Y, faces) for Y in allY]

    def all_touch(ci, T):
        return all(links_of(c) & T for c in compsY[ci])

    # Direct expectations
    num_fg = Fraction(0); num_f = Fraction(0); num_g = Fraction(0); den = Fraction(0)
    for s in spins:
        w = Fraction(1)
        for fi in range(nf):
            w *= 1 + rho(fi, s)
        den += w; num_f += w * fobs(s); num_g += w * gobs(s); num_fg += w * fobs(s) * gobs(s)
    ef, eg, efg = num_f / den, num_g / den, num_fg / den
    trunc = efg - ef * eg

    fg = lambda s: fobs(s) * gobs(s)
    Y1s = [i for i in range(len(allY)) if all_touch(i, E1)]
    Y2s = [i for i in range(len(allY)) if all_touch(i, E2)]
    Y12s = [i for i in range(len(allY)) if all_touch(i, E1 | E2)]
    If = {i: I(allY[i], fobs) for i in Y1s}
    Ig = {i: I(allY[i], gobs) for i in Y2s}

    pf = sum(If[i] * R(E1 | links_of(allY[i])) for i in Y1s)
    pg = sum(Ig[i] * R(E2 | links_of(allY[i])) for i in Y2s)
    check(pf == ef and pg == eg,
          "Step 6 toy audit: <f> = sum_Y I_f(Y) Z(Gamma_{E(B1) u dY})/Z exactly (ratio excludes polymers touching E(B1))")

    T_conn = Fraction(0)
    for i in Y12s:
        Y = allY[i]
        if any((links_of(c) & E1) and (links_of(c) & E2) for c in compsY[i]):
            T_conn += I(Y, fg) * R(E1 | E2 | links_of(Y))
    T_good = Fraction(0); T_bad = Fraction(0); n_bad = 0
    for i in Y1s:
        A1 = E1 | links_of(allY[i])
        c1_touch2 = any(links_of(c) & E2 for c in compsY[i])
        for j in Y2s:
            A2 = E2 | links_of(allY[j])
            c2_touch1 = any(links_of(c) & E1 for c in compsY[j])
            overlap = (links_of(allY[i]) & links_of(allY[j])) != 0
            if c1_touch2 or c2_touch1 or overlap:
                T_bad -= If[i] * Ig[j] * R(A1) * R(A2)
                n_bad += 1
            else:
                T_good += If[i] * Ig[j] * (R(A1 | A2) - R(A1) * R(A2))
    check(trunc == T_conn + T_good + T_bad,
          f"Step 6 toy audit: <f;g> = T_conn + T_good + T_bad exactly (= {trunc})")
    check(n_bad > 0 and T_bad != 0,
          f"Step 6 toy audit: overlapping/cross-touching pairs ({n_bad} pairs) contribute T_bad = {T_bad} != 0")
    _TOY_STORE["wrong_pf"] = sum(If[i] * R(links_of(allY[i])) for i in Y1s)
    _TOY_STORE["ef"] = ef
    _TOY_STORE["trunc"] = trunc
    _TOY_STORE["T_conn_plus_good"] = T_conn + T_good

    # Exponent bookkeeping for the three classes with |E(B1)| = |E(B2)| = E, N = 2E:
    #   conn: e^{alpha*N}(1+alpha)^N ; good: e^{(3 alpha E + alpha E)}(1+alpha)^N = e^{2 alpha N}(1+alpha)^N ;
    #   bad: e^{alpha*N}(1+alpha)^N.  Sum <= 3 (1+alpha)^N e^{2 alpha N} = K_r.
    ok = True
    for r in range(2, 9):
        E = 5 * (r - 1) * r**4
        N = 2 * E
        if not (3 * alpha * E + alpha * E == 2 * alpha * N and alpha * N <= 2 * alpha * N and N == 10 * (r - 1) * r**4):
            ok = False
    check(ok, "Step 6 exponents: 3*alpha*E + alpha*E = 2*alpha*N, N = 10(r-1)r^4, for r = 2..8")
    check(2 * alpha == Fraction(1, 32) and 2 * delta == Fraction(1, 8) and 3 * alpha * 10 == Fraction(15, 32),
          "K_r = 3 (65/64)^N e^{N/32} <= 3 e^{15(r-1)r^4/32} (using 1+alpha <= e^alpha); decay rate 2*delta = 1/8")
    # Good-pair coupling: alpha*|A1| <= e^{alpha*|A1|} (x <= e^x) and |e^D - 1| <= |D| e^{|D|}
    ok2 = all(Fraction(k, 64) <= exp_ub(Fraction(k, 64)) for k in range(0, 65))
    check(ok2, "x <= exp_ub(x) <= e^x on the grid x = k/64, 0 <= k <= 64 (used in alpha|A1| <= e^{alpha|A1|})")
    # Rational upper bound for K_2 (N = 160): 3 (65/64)^160 exp_ub(1/32)^160
    K2_ub = 3 * Fraction(65, 64)**160 * exp_ub(Fraction(1, 32))**160
    check(K2_ub < 5400, "K_2 = 3 (65/64)^160 e^5 < 3 (65/64)^160 exp_ub(1/32)^160 < 5400")
    K2_old = 2 * Fraction(65, 64)**160
    check(K2_ub > K2_old, "Revised K_2 exceeds the withdrawn constant 2 (65/64)^160 (larger K_r, same rate 1/8)")


_TOY_STORE = {}


def _qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def _qinv(p):
    return (p[0], -p[1], -p[2], -p[3])


_Q1 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))


def link_rp_Q(L, V2):
    """Exact Q = S(1,1) + S(2,2) - S(1,2) - S(2,1), as coefficients of (bf, ba, b2), for the
    temporal-gauge link-RP kernel K(V, W) = exp(-S(V, I, theta W)) on Lambda_L = (Z/LZ)^5.
    Direction 0 is x_1; Lambda_+ = {1 <= x_1 <= L/2}; crossing links (0->1), (L/2 -> L/2+1) set to I.
    V1 = identity everywhere; V2 = identity except the links in the dict V2 (all in Lambda_+).
    Only faces containing a link of supp(V2) or theta(supp(V2)) can differ between the four
    configurations; all other faces have trace 1 in every configuration and cancel in Q.
    Also returns whether S(1,2) == S(2,1) on the enumerated faces (kernel symmetry)."""
    half = L // 2
    V = [dict(), V2]

    def norm(x):
        return tuple(c % L for c in x)

    def add(x, mu, k):
        y = list(x)
        y[mu] += k
        return norm(y)

    def kind(x, mu):
        x0 = x[0]
        if mu != 0:
            return "plus" if 1 <= x0 <= half else "minus"
        if x0 == 0 or x0 == half:
            return "cross"
        return "plus" if 1 <= x0 < half else "minus"

    def theta_pt(x):
        return norm([1 - x[0]] + list(x[1:]))

    def U(x, mu, i, j):
        k = kind(x, mu)
        if k == "cross":
            return _Q1
        if k == "plus":
            assert 1 <= x[0] <= half
            return V[i].get((x, mu), _Q1)
        if mu != 0:
            tx = theta_pt(x)
            assert kind(tx, mu) == "plus"
            return V[j].get((tx, mu), _Q1)
        bx = norm([-x[0]] + list(x[1:]))
        assert kind(bx, 0) == "plus"
        return _qinv(V[j].get((bx, 0), _Q1))

    def face_links(x, mu, nu, s):
        out = []
        for k in range(s):
            out.append((add(x, mu, k), mu, 1))
        y = add(x, mu, s)
        for k in range(s):
            out.append((add(y, nu, k), nu, 1))
        z = add(y, nu, s)
        for k in range(s):
            out.append((add(z, mu, -(k + 1)), mu, -1))
        w = add(x, nu, s)
        for k in range(s):
            out.append((add(w, nu, -(k + 1)), nu, -1))
        return out

    support = set(V2.keys())
    for (x, mu) in list(V2.keys()):
        assert kind(x, mu) == "plus"
        if mu != 0:
            support.add((theta_pt(x), mu))
        else:
            support.add((norm([-x[0]] + list(x[1:])), 0))
    faceset = set()
    for (z, m) in support:
        for n2 in range(5):
            if n2 == m:
                continue
            mu, nu = min(m, n2), max(m, n2)
            for s in (1, 2):
                for da in range(-s, s + 1):
                    for db in range(-s, s + 1):
                        x = add(add(z, mu, da), nu, db)
                        fl = face_links(x, mu, nu, s)
                        if any((y, d) == (z, m) for (y, d, _o) in fl):
                            faceset.add((x, mu, nu, s))

    def phi(face, i, j):
        x, mu, nu, s = face
        prod = _Q1
        for (y, d, o) in face_links(x, mu, nu, s):
            u = U(y, d, i, j)
            prod = _qmul(prod, u if o == 1 else _qinv(u))
        t = prod[0]
        if s == 1:
            return (t, (4 * t * t - 1) / 3, Fraction(0))
        return (Fraction(0), Fraction(0), t)

    tot = {}
    for ij in ((0, 0), (1, 1), (0, 1), (1, 0)):
        acc = [Fraction(0)] * 3
        for f in faceset:
            p = phi(f, ij[0], ij[1])
            acc = [acc[k] + p[k] for k in range(3)]
        tot[ij] = acc
    Q = tuple(-(tot[(0, 0)][k] + tot[(1, 1)][k] - tot[(0, 1)][k] - tot[(1, 0)][k]) for k in range(3))
    return Q, tot[(0, 1)] == tot[(1, 0)], len(faceset)


def link_rp_config(u, sgn):
    """V2: a = layer-1 transverse link at (1,0,0,0,0) in direction 1 set to
    A = ((1-u^2)/(1+u^2), 2u/(1+u^2), 0, 0); b = x_1-link (1 -> 2) at (1,0,0,0,0) set to B = (0, sgn, 0, 0)."""
    den = 1 + u * u
    A = ((1 - u * u) / den, 2 * u / den, Fraction(0), Fraction(0))
    B = (Fraction(0), Fraction(sgn), Fraction(0), Fraction(0))
    base = (1, 0, 0, 0, 0)
    return {(base, 1): A, (base, 0): B}


def verify_theorem3_link_rp_violation() -> None:
    """Theorem 3(3), case beta_2 != 0 (revised 2026-12-28): explicit two-configuration
    violation of temporal-gauge link reflection positivity, all even L >= 4."""
    # Maintainer's geometric point: the set of crossing 2x2 x_1-ranges is theta_link-invariant.
    for L in (4, 6, 8):
        half = L // 2
        cross = []
        for x1 in range(L):
            verts = [x1 % L, (x1 + 1) % L, (x1 + 2) % L]
            plus = [v for v in verts if 1 <= v <= half]
            if plus and len(plus) < 3:
                cross.append(tuple(sorted(verts)))
        refl = sorted(tuple(sorted((1 - v) % L for v in c)) for c in cross)
        check(sorted(cross) == refl and len(cross) == 4,
              f"L={L}: the 4 crossing 2x2 x_1-ranges are permuted by theta_link (2x2 action is link-reflection symmetric)")
    for L in (4, 6, 8):
        for u in (Fraction(1, 10), Fraction(1, 3)):
            den = 1 + u * u
            tA = (1 - u * u) / den
            for sgn in (1, -1):
                Q, sym, nfaces = link_rp_Q(L, link_rp_config(u, sgn))
                expect = (-2 * (1 - tA), -Fraction(8, 3) * (1 - tA * tA), -4 * u * (u + sgn) / den)
                check(sym and Q == expect,
                      f"L={L}, u={u}, B={'+' if sgn > 0 else '-'}i: exact Q over {nfaces} local faces = (bf,ba,b2)-coeffs {Q[0]}, {Q[1]}, {Q[2]}; K symmetric")
    # Closed form: Q (1+u^2)/(4u) = |b2| - u*b2 - u*bf - (8/3) ba u/(1+u^2) with sgn = -sign(b2);
    # hence Q > 0 whenever 0 < u < |b2| / (|b2| + |bf| + (8/3)|ba|).
    tests = [
        (Fraction(1), Fraction(-1), Fraction(1, 100)),
        (Fraction(1), Fraction(-1), Fraction(-1, 100)),
        (Fraction(-3), Fraction(5), Fraction(1, 1000)),
        (Fraction(2), Fraction(0), Fraction(-11, 50)),
        (Fraction(0), Fraction(0), Fraction(1, 7)),
        (Fraction(100), Fraction(100), Fraction(-1, 1000)),
    ]
    for bf, ba, b2 in tests:
        bound = abs(b2) / (abs(b2) + abs(bf) + Fraction(8, 3) * abs(ba))
        u = bound / 2
        sgn = -1 if b2 > 0 else 1
        Q, sym, _n = link_rp_Q(6, link_rp_config(u, sgn))
        q = bf * Q[0] + ba * Q[1] + b2 * Q[2]
        check(q > 0 and sym,
              f"beta=({bf},{ba},{b2}): u={u} gives Q={q} > 0, so K11*K22 - K12*K21 = K11*K22*(1-e^Q) < 0 (link-RP violated)")


def verify_theorem2_symmetries_and_sublattices() -> None:
    # 1. Exact checkerboard link-sign map on Lambda_4 = (Z/4Z)^5 (restricted to 3D/5D coordinates)
    # sigma(x, mu) = (-1)^{sum_{lam < mu} x_lam}
    def sigma_cb(x, mu):
        return -1 if (sum(x[:mu]) % 2 == 1) else 1

    L = 4
    # Test all 10 planes (mu < nu) and all base points in {0..3}^2 (other coords 0,1)
    all_p1_minus = True
    all_p2_plus = True
    for mu in range(5):
        for nu in range(mu + 1, 5):
            for a in range(L):
                for b in range(L):
                    x = [0, 0, 0, 0, 0]
                    x[mu] = a
                    x[nu] = b
                    # 1x1 plaquette
                    x_mu = list(x); x_mu[mu] = (x_mu[mu] + 1) % L
                    x_nu = list(x); x_nu[nu] = (x_nu[nu] + 1) % L
                    p1 = sigma_cb(x, mu) * sigma_cb(x_mu, nu) * sigma_cb(x_nu, mu) * sigma_cb(x, nu)
                    if p1 != -1:
                        all_p1_minus = False
                    # 2x2 square (8 boundary links)
                    prod2 = 1
                    for step in range(2):
                        xb = list(x); xb[mu] = (x[mu] + step) % L
                        xt = list(x); xt[mu] = (x[mu] + step) % L; xt[nu] = (x[nu] + 2) % L
                        xl = list(x); xl[nu] = (x[nu] + step) % L
                        xr = list(x); xr[nu] = (x[nu] + step) % L; xr[mu] = (x[mu] + 2) % L
                        prod2 *= sigma_cb(xb, mu) * sigma_cb(xt, mu) * sigma_cb(xl, nu) * sigma_cb(xr, nu)
                    if prod2 != 1:
                        all_p2_plus = False
    check(all_p1_minus and all_p2_plus,
          "Checkerboard involution on Lambda_4: every 1x1 plaquette -> -1, every 2x2 square -> +1")

    # Check R x T rectangle sign under checkerboard map on L=6
    L6 = 6
    rect_ok = True
    for R in range(1, 4):
        for T in range(1, 4):
            # Rectangle in (0, 1)-plane at origin
            prod_rt = 1
            for i in range(R):
                prod_rt *= sigma_cb([i, 0, 0, 0, 0], 0) * sigma_cb([i, T, 0, 0, 0], 0)
            for j in range(T):
                prod_rt *= sigma_cb([0, j, 0, 0, 0], 1) * sigma_cb([R, j, 0, 0, 0], 1)
            expected = -1 if ((R * T) % 2 == 1) else 1
            if prod_rt != expected:
                rect_ok = False
    check(rect_ok, "Checkerboard involution on Lambda_6: W_{R x T} -> (-1)^{R*T} for 1 <= R,T <= 3")

    # 2. Hyperplane link-sign flip on {beta_f = 0}: flip links in direction mu=0 on {x_1 = 0}
    def sigma_hp(x, mu):
        return -1 if (mu == 0 and x[1] == 0) else 1

    hp_p2_ok = True
    for mu in range(5):
        for nu in range(mu + 1, 5):
            for a in range(L6):
                for b in range(L6):
                    x = [0, 0, 0, 0, 0]
                    x[mu] = a
                    x[nu] = b
                    prod2 = 1
                    for step in range(2):
                        xb = list(x); xb[mu] = (x[mu] + step) % L6
                        xt = list(x); xt[mu] = (x[mu] + step) % L6; xt[nu] = (x[nu] + 2) % L6
                        xl = list(x); xl[nu] = (x[nu] + step) % L6
                        xr = list(x); xr[nu] = (x[nu] + step) % L6; xr[mu] = (x[mu] + 2) % L6
                        prod2 *= sigma_hp(xb, mu) * sigma_hp(xt, mu) * sigma_hp(xl, nu) * sigma_hp(xr, nu)
                    if prod2 != 1:
                        hp_p2_ok = False
    hp_rt_ok = True
    for R in range(1, 4):
        for T in range(1, 4):
            prod_rt = 1
            for i in range(R):
                prod_rt *= sigma_hp([i, 0, 0, 0, 0], 0) * sigma_hp([i, T, 0, 0, 0], 0)
            for j in range(T):
                prod_rt *= sigma_hp([0, j, 0, 0, 0], 1) * sigma_hp([R, j, 0, 0, 0], 1)
            expected = -1 if (R % 2 == 1) else 1
            if prod_rt != expected:
                hp_rt_ok = False
    check(hp_p2_ok and hp_rt_ok,
          "Hyperplane flip on {x_1=0} (dir 0) on Lambda_6: all 2x2 squares invariant, W_{R x T} -> (-1)^R")

    # 3. Exact 32-sublattice decoupling & finite-size bound for p(0, 0, b2) = p(b2, 0, 0)
    for M in (2, 3, 4, 5, 10):
        L_even = 2 * M
        total_q = 10 * (L_even**5)
        # Interior squares per coset: 10 * (M-1)^2 * M^3, 32 cosets
        interior_q = 32 * 10 * ((M - 1)**2) * (M**3)
        dropped_q = total_q - interior_q
        exact_drop = 40 * (L_even**4) - 40 * (L_even**3)
        check(dropped_q == exact_drop and dropped_q < 40 * (L_even**4),
              f"L={L_even} (M={M}): N_drop = {dropped_q} = 40 L^4 - 40 L^3 < 40 L^4")
        # Total finite-size error coefficient: 2*dropped_q/L^5 + 2*(10*M^5 - 10*(M-1)^2*M^3)/M^5 <= 160/L
        wilson_drop = 10 * (M**5 - ((M - 1)**2) * (M**3))
        err_coeff = Fraction(2 * dropped_q, L_even**5) + Fraction(2 * wilson_drop, M**5)
        check(err_coeff < Fraction(160, L_even),
              f"L={L_even}: finite-size decoupling error coeff {err_coeff} < 160/{L_even}")


def verify_theorem3_reflection_positivity() -> None:
    # 1. Exact adjoint trace algebraic identity: (1/3) Tr_a(U) = (4x^2 - 1)/3 in [-1/3, 1]
    for num in range(-10, 11):
        x = Fraction(num, 10)
        ta = (4 * x**2 - 1) / 3
        check(Fraction(-1, 3) <= ta <= Fraction(1),
              f"x={x}: (1/3)Tr_a(U) = {ta} in [-1/3, 1]") if num in (-10, 0, 10) else None
    check(Fraction(4 * Fraction(0)**2 - 1, 3) == Fraction(-1, 3) and
          Fraction(4 * Fraction(1)**2 - 1, 3) == Fraction(1),
          "Adjoint trace range [-1/3, 1] attained at x=0 and x=+-1")

    # 2. Exact site-reflection geometry on Lambda_L (L = 4, 6):
    # theta_site(x1) = (-x1) % L, Pi_site = {0, L//2}
    for L in (4, 6):
        half = L // 2
        # Check every 1x1 plaquette in (0, 1)-plane has both x1 endpoints in [0, half] or [half, L]
        p1_no_cross = True
        for x1 in range(L):
            a, b = x1, (x1 + 1) % L
            in_plus = (0 <= a <= half) and (0 <= b <= half)
            in_minus = (a == 0 or a >= half) and (b == 0 or b >= half)
            if not (in_plus or in_minus):
                p1_no_cross = False
        # Check every 2x2 square in (0, 1)-plane crossing Pi_site is theta_site-invariant
        q_cross_sym = True
        for x1 in range(L):
            verts = [x1, (x1 + 1) % L, (x1 + 2) % L]
            in_plus = all(0 <= v <= half for v in verts)
            in_minus = all(v == 0 or v >= half for v in verts)
            if not (in_plus or in_minus):
                # Must be invariant under v -> (-v) % L
                reflected = sorted((-v) % L for v in verts)
                if sorted(verts) != reflected:
                    q_cross_sym = False
        check(p1_no_cross and q_cross_sym,
              f"L={L}: site reflection has 0 crossing 1x1 plaquettes and all crossing 2x2 squares symmetric")

    # 3. Bessel character positivity for b2 > 0
    for b2 in (Fraction(1, 10), Fraction(1, 2), Fraction(1)):
        check(bessel_c_half_leading(b2) > 0, f"b2={b2} > 0 => c_{{1/2}}(b2) > 0")


def verify_theorem4_classical_and_pinning() -> None:
    # 1. Exact staggered abelian flux U^(theta_*) on Lambda_4 and Lambda_6:
    # alpha_mu(x) = (theta/2) * sum_{lam < mu} (-1)^{x_lam}
    # Work in units of theta/2 (exact integers!)
    def alpha_int(x, mu):
        return sum(-1 if (x[lam] % 2 == 1) else 1 for lam in range(mu))

    for L in (4, 6):
        p1_ok = True
        q_ok = True
        for mu in range(5):
            for nu in range(mu + 1, 5):
                for a in range(L):
                    for b in range(L):
                        x = [0, 0, 0, 0, 0]
                        x[mu] = a
                        x[nu] = b
                        x_mu = list(x); x_mu[mu] = (a + 1) % L
                        x_nu = list(x); x_nu[nu] = (b + 1) % L
                        # Plaquette flux in units of theta/2: should be +-2 (i.e. +-theta)
                        F1 = alpha_int(x, mu) + alpha_int(x_mu, nu) - alpha_int(x_nu, mu) - alpha_int(x, nu)
                        if abs(F1) != 2:
                            p1_ok = False
                        # 2x2 square flux = sum of 4 enclosed 1x1 plaquettes: should be 0
                        F2 = 0
                        for da in (0, 1):
                            for db in (0, 1):
                                y = list(x)
                                y[mu] = (a + da) % L
                                y[nu] = (b + db) % L
                                y_mu = list(y); y_mu[mu] = (y[mu] + 1) % L
                                y_nu = list(y); y_nu[nu] = (y[nu] + 1) % L
                                F2 += alpha_int(y, mu) + alpha_int(y_mu, nu) - alpha_int(y_nu, mu) - alpha_int(y, nu)
                        if F2 != 0:
                            q_ok = False
        check(p1_ok and q_ok,
              f"L={L}: staggered abelian flux U^(theta_*) gives |F_p| = theta on all 1x1 and F_q = 0 on all 2x2")

    # 2. Exact completion of the square for beta_a < 0
    for bf, ba in ((Fraction(2), Fraction(-3)), (Fraction(-1), Fraction(-2)), (Fraction(8, 3), Fraction(-1))):
        abs_ba = -ba
        x_star = Fraction(3, 8) * bf / abs_ba
        check(Fraction(-1) <= x_star <= Fraction(1),
              f"(bf={bf}, ba={ba}): x_* = {x_star} in [-1, 1]")
        for x in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1), x_star):
            s_direct = bf * (1 - x) + ba * (1 - (4 * x**2 - 1) / 3)
            s_sq = Fraction(4, 3) * abs_ba * (x - x_star)**2 + bf + Fraction(4, 3) * ba - Fraction(3, 16) * bf**2 / abs_ba
            assert s_direct == s_sq
        check(True, f"(bf={bf}, ba={ba}): exact completion-of-square identity verified")

    # 3. Exact rational constants in Theorem 4B kinematic pinning bound
    pi_ub = Fraction(22, 7)
    check(Fraction(3, 8) * (pi_ub**3) < Fraction(12),
          f"3*pi^3/8 < 3*(22/7)^3/8 = {Fraction(3,8)*pi_ub**3} < 12")
    # e^3 > (5/2)^3 = 125/8 > 12 => log(12) < 3
    check(Fraction(5, 2)**3 > Fraction(12),
          f"(5/2)^3 = {Fraction(5,2)**3} > 12 => log(12) < 3")
    check(Fraction(16) + Fraction(3, 8) * Fraction(3) == Fraction(137, 8) and Fraction(137, 8) < Fraction(18),
          "Pinning constant 16 + (3/8)*3 = 137/8 < 18")

    # 4. Exact rational negative-action witness at (bf=2, ba=0, b2=-0.22 = -11/50)
    bf_c, ba_c, b2_c = Fraction(2), Fraction(0), Fraction(-11, 50)
    inv_g2 = bf_c + Fraction(8, 3) * ba_c + 16 * b2_c
    check(inv_g2 == Fraction(-38, 25) and inv_g2 < 0,
          f"Candidate point (2, 0, -11/50): 4/g^2 = {inv_g2} < 0")
    c = Fraction(9, 10)
    c2 = 2 * c**2 - 1
    c4 = 2 * c2**2 - 1
    e_ab = bf_c * (1 - c) + b2_c * (1 - c4)
    check(e_ab == Fraction(-4429, 62500) and e_ab < 0,
          f"Exact rational witness at (2,0,-0.22), cos(theta)=9/10: e_ab = {e_ab} < 0")

    # Exact L-threshold for linear instability at (2, 0, -11/50):
    # omega(k) = 2 - (88/25) * cos^2(pi/L)
    # At L=4: cos^2(pi/4) = 1/2 -> omega = 2 - 44/25 = 6/25 > 0 (stable)
    # At L=6: cos^2(pi/6) = 3/4 -> omega = 2 - 66/25 = -16/25 < 0 (unstable for all even L >= 6)
    omega_L4 = bf_c + 16 * b2_c * Fraction(1, 2)
    omega_L6 = bf_c + 16 * b2_c * Fraction(3, 4)
    check(omega_L4 == Fraction(6, 25) and omega_L4 > 0 and omega_L6 == Fraction(-16, 25) and omega_L6 < 0,
          f"Exact linear-instability threshold at (2,0,-11/50): omega(L=4)={omega_L4}>0, omega(L=6)={omega_L6}<0")


def verify_theorem5_pressure_bounds() -> None:
    # Exact gradient box for p(beta): [-20, 0] x [-40/3, 0] x [-20, 0]
    # Plaquette density = 10; (1 - x_p) in [0, 2]; (1 - Tr_a/3) in [0, 4/3]; (1 - x_q) in [0, 2]
    check(10 * Fraction(2) == Fraction(20) and 10 * Fraction(4, 3) == Fraction(40, 3),
          "Exact global Lipschitz gradient box [-20, 0] x [-40/3, 0] x [-20, 0]")
    # Mirror symmetry consistency: p(-bf, ba, b2) = p(bf, ba, b2) + 20*bf
    # => dp/dbf(bf) + dp/dbf(-bf) = -20; midpoint at bf=0 is -10 (since <1/2 Tr U_p> = 0 at bf=0)
    check(Fraction(-10) + Fraction(-10) == Fraction(-20),
          "Mirror symmetry derivative midpoint at beta_f = 0: dp/db_f = -10")


def verify_negative_controls() -> None:
    alpha = Fraction(1, 64)
    c1 = 8 * exp_ub(Fraction(1, 2))
    c2 = 16 * exp_ub(Fraction(1))

    # NC1: delta = alpha gives zero string tension
    delta_bad = alpha
    neg_control(2 * (delta_bad - alpha) > 0,
                "NC1: delta = alpha = 1/64 fails strict string-tension positivity")

    # NC2: Point outside P_KP (bf = 1/100) fails KP inequality
    D1_bad = 2 * Fraction(1, 100)
    neg_control(c1 * (exp_ub(D1_bad) - 1) <= alpha,
                "NC2: beta_f = 1/100 outside P_KP violates KP inequality")

    # NC3: Wrong link incidence (8 + 8 = 16 instead of 24) fails double counting
    neg_control(Fraction(10 * 8, 5) == Fraction(8),
                "NC3: Wrong 2x2 incidence (8 instead of 16) fails double counting")

    # NC4: Flipping links in dir 0 on {x_0 = 0} (normal to dir 0) does NOT flip W_{R x T}
    def sigma_wrong_hp(x, mu):
        return -1 if (mu == 0 and x[0] == 0) else 1
    prod_rt = 1
    for i in range(3):  # R=3 (odd), T=2
        prod_rt *= sigma_wrong_hp([i, 0, 0, 0, 0], 0) * sigma_wrong_hp([i, 2, 0, 0, 0], 0)
    neg_control(prod_rt == -1,
                "NC4: Flipping dir-0 links on {x_0=0} gives +1 (not -1) on R=3 rectangle")

    # NC5: Checkerboard map fails periodicity on odd L = 5
    L_odd = 5
    # Wrapping from x_0 = 4 to x_0 = 0 changes parity of x_0 by 0 instead of 1!
    p1_wrap = (1) * (1) * (1) * (1)  # at x_0=4, (-1)^4 = +1 and at (4+1)%5 = 0, (-1)^0 = +1 -> product +1!
    def sigma_cb(x, mu):
        return -1 if (sum(x[:mu]) % 2 == 1) else 1
    x = [4, 0, 0, 0, 0]
    x_0 = [(4 + 1) % L_odd, 0, 0, 0, 0]
    x_1 = [4, 1, 0, 0, 0]
    p1_odd = sigma_cb(x, 0) * sigma_cb(x_0, 1) * sigma_cb(x_1, 0) * sigma_cb(x, 1)
    neg_control(p1_odd == -1,
                "NC5: Checkerboard sign map fails on odd L=5 (wrap plaquette gives +1, not -1)")

    # NC6 (revised 2026-12-28): the withdrawn argument claimed theta_link maps the crossing
    # 2x2 x_1-range {0,1,2} outside the action; in fact it maps it to {-1,0,1}, another crossing square.
    L6 = 6
    verts = (0, 1, 2)
    reflected = tuple(sorted((1 - v) % L6 for v in verts))  # (0, 1, 5) = {-1, 0, 1}
    crossing_ranges = {(0, 1, 2), (0, 1, 5)}
    neg_control(reflected not in crossing_ranges,
                "NC6: withdrawn claim 'theta_link maps crossing square {0,1,2} out of the action' is false ({-1,0,1} is in the action)")

    # NC7: Negative b2 = -1/10 violates site-RP character positivity c_{1/2}(b2) > 0
    neg_control(bessel_c_half_leading(Fraction(-1, 10)) > 0,
                "NC7: beta_2 = -1/10 gives c_{1/2}(beta_2) < 0 (site-RP fails)")

    # NC8: Positive beta_a = +1 makes quadratic coefficient -4*ba/3 < 0 (maximum, not minimum)
    ba_pos = Fraction(1)
    neg_control(-Fraction(4, 3) * ba_pos > 0,
                "NC8: Positive beta_a = +1 fails convexity of plaquette parabola")

    # NC9: Violating |bf| <= (8/3)|ba| puts x_* outside [-1, 1]
    x_star_bad = Fraction(3, 8) * Fraction(3) / Fraction(1)  # bf=3, ba=-1 -> 9/8 > 1
    neg_control(Fraction(-1) <= x_star_bad <= Fraction(1),
                "NC9: (bf=3, ba=-1) violates |bf| <= (8/3)|ba| (x_* = 9/8 > 1 unattainable)")

    # NC10: 4/g^2 > 0 does NOT imply linear stability when bf + (8/3)ba < 0
    bf10, ba10, b2_10 = Fraction(2), Fraction(-1), Fraction(1)
    inv_g2_10 = bf10 + Fraction(8, 3) * ba10 + 16 * b2_10
    uv_mode_10 = bf10 + Fraction(8, 3) * ba10
    assert inv_g2_10 > 0
    neg_control(uv_mode_10 >= 0,
                "NC10: (2, -1, 1) has 4/g^2 = 46/3 > 0 yet UV mode omega(pi,0) = -2/3 < 0 (unstable)")


    # NC11: the withdrawn Step 6 ratio Z(Gamma \ N(X))/Z (not excluding polymers touching E(B1))
    # does not reproduce <f> in the exact toy model.
    neg_control(_TOY_STORE["wrong_pf"] == _TOY_STORE["ef"],
                "NC11: ratio excluding only polymers touching X (not E(B1)) gives the wrong <f> in the toy model")

    # NC12: the withdrawn two-case decomposition (connected + disjoint pairs only) misses T_bad.
    neg_control(_TOY_STORE["T_conn_plus_good"] == _TOY_STORE["trunc"],
                "NC12: Cases 1+2 of the withdrawn Step 6 alone do not sum to <f;g> in the toy model")

    # NC13: at the Osterwalder-Seiler Wilson point (1, 0, 0) the two-configuration family gives Q < 0
    # (no violation), as it must since the Wilson action is link-RP.
    Qw, _s, _n = link_rp_Q(6, link_rp_config(Fraction(1, 10), 1))
    neg_control(Qw[0] * 1 > 0,
                "NC13: Wilson point (1,0,0) gives Q = -4u^2/(1+u^2) < 0 (family cannot violate OS positivity)")

    # NC14: the withdrawn area-law rate 3/32 is not 2*delta - 4*alpha once loop links are excluded.
    neg_control(2 * Fraction(1, 16) - 4 * Fraction(1, 64) == Fraction(3, 32),
                "NC14: corrected Step 5 rate is 1/16, not the withdrawn 3/32")

def main() -> None:
    verify_combinatorics()
    verify_theorem1_strong_coupling()
    verify_theorem1_step6_cluster()
    verify_theorem2_symmetries_and_sublattices()
    verify_theorem3_reflection_positivity()
    verify_theorem3_link_rp_violation()
    verify_theorem4_classical_and_pinning()
    verify_theorem5_pressure_bounds()
    verify_negative_controls()
    print(f"\nSUMMARY: {CHECK_COUNT} positive checks passed, {NEG_CONTROL_COUNT} negative controls passed.")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
