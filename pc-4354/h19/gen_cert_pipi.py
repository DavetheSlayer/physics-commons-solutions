import sys, time, json
sys.path.insert(0, '/workspace/pc4354-h19')
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
from fractions import Fraction
from fermion_alg import (
    c_ann, c_dag, n_op, mul_ops, add_ops, dagger, translate,
    anticom, commutator_H, canonical_ti_monomial, _sort_modes
)

# Exact certified energy bounds from Physics Commons #5660, #5902, #7031, #7079
E_UP_7_8 = Fraction(-731144, 1000000)       # #7031 (proved rounding)
E_UP_7_8_LEAN = Fraction(-7213446, 10000000) # Foundation Lean exact
E_UP_1   = Fraction(-480223122, 1000000000) # #5902 exact
E_UP_3_4 = Fraction(-868677209, 1000000000) # #5660/#7079 exact
E_UP_1_2 = Fraction(-966073221, 1000000000) # #5902 exact
E_LO_7_8 = Fraction(-85250429, 100000000)   # #5660 exact

# Exact certified mu window:
# mu >= max(8*(E_LO_7_8 - E_UP_3_4), (8/3)*(E_LO_7_8 - E_UP_1_2))
# mu <= 8*(E_UP_1 - E_LO_7_8)
MU_MIN = max(8 * (E_LO_7_8 - E_UP_3_4), Fraction(8, 3) * (E_LO_7_8 - E_UP_1_2))
MU_MAX = 8 * (E_UP_1 - E_LO_7_8)

def E_ub_exact(mu_f, use_lean_only=False):
    e78 = E_UP_7_8_LEAN if use_lean_only else E_UP_7_8
    return min(
        e78,
        E_UP_1 - mu_f / 8,
        E_UP_3_4 + mu_f / 8,
        E_UP_1_2 + Fraction(3, 8) * mu_f,
    )

def build_pipi_data(Ngrid=4, U=8):
    """Build exact rational/Gaussian-rational problem data for q=(pi,pi) 4-op plane-wave bootstrap."""
    U_f = Fraction(U)
    O1 = c_ann(0, 0, 0)
    O2 = mul_ops(c_ann(0, 0, 0), n_op(0, 0, 1))
    O3, O4 = {}, {}
    for dx, dy in [(1,0), (-1,0), (0,1), (0,-1)]:
        O3 = add_ops(O3, mul_ops(c_ann(dx, dy, 0), n_op(0, 0, 1)))
        cur = add_ops(mul_ops(c_dag(dx, dy, 1), c_ann(0, 0, 1)), mul_ops(c_dag(0, 0, 1), c_ann(dx, dy, 1)), Fraction(-1))
        O4 = add_ops(O4, mul_ops(c_ann(0, 0, 0), cur))
    ops = [O1, O2, O3, O4]
    p, pK = 4, 2
    ops_dag = [dagger(o) for o in ops]

    # Exact L_terms: [H - mu N, A_a(k)] = sum_b L(k, mu)_{ab} A_b(k)
    L_terms = [
        [(0,(1,0),1,0), (0,(-1,0),1,0), (0,(0,1),1,0), (0,(0,-1),1,0), (1,(0,0),-U,0), (0,(0,0),0,1)],
        [(1,(0,0),-U,0), (2,(0,0),1,0), (3,(0,0),-1,0), (1,(0,0),0,1)],
    ]

    canon_set = set()
    def decomp(op_d):
        out = {}
        for (cc, aa), val in op_d.items():
            cm, s, sgn = canonical_ti_monomial(cc, aa)
            canon_set.add(cm)
            key = (cm, s)
            out[key] = out.get(key, Fraction(0)) + val * sgn
        return [(cm, s, v) for (cm, s), v in out.items() if v != 0]

    r_range = [(rx, ry) for rx in range(-2, 3) for ry in range(-2, 3)]
    anticom_M = {}
    for a in range(p):
        for b in range(p):
            entries = []
            for rx, ry in r_range:
                ac = anticom(ops[a], translate(ops_dag[b], rx, ry))
                if ac:
                    entries.append(((rx, ry), decomp(ac)))
            anticom_M[(a, b)] = entries

    prod_r_list = [(0,0), (1,0), (0,1)]
    prod_table = {}
    for a in range(p):
        for b in range(p):
            for r in prod_r_list:
                prod_table[(a, b, r)] = decomp(mul_ops(ops_dag[a], translate(ops[b], r[0], r[1])))

    stat_X = [n_op(0,0,0), mul_ops(n_op(0,0,0), n_op(0,0,1))]
    for dx, dy in [(1,0), (0,1), (1,1), (1,-1), (2,0), (0,2)]:
        stat_X.append(add_ops(mul_ops(c_dag(0,0,0), c_ann(dx,dy,0)), mul_ops(c_dag(dx,dy,0), c_ann(0,0,0)), Fraction(-1)))
        stat_X.append(add_ops(mul_ops(c_dag(0,0,0), c_ann(dx,dy,0)), mul_ops(c_dag(dx,dy,0), c_ann(0,0,0)), Fraction(1)))
    stat_decomps = [decomp(commutator_H(X, U_f, Fraction(0))) for X in stat_X]
    stat_decomps = [sd for sd in stat_decomps if sd]

    # Close canon_set under dagger and spin-flip
    for _ in range(3):
        extra = set()
        for cm in list(canon_set):
            for (dc, da) in dagger({cm: Fraction(1)}):
                extra.add(canonical_ti_monomial(dc, da)[0])
            cc, aa = cm
            s1, cc2 = _sort_modes(tuple((x, y, 1-s) for (x, y, s) in cc))
            s2, aa2 = _sort_modes(tuple((x, y, 1-s) for (x, y, s) in aa))
            extra.add(canonical_ti_monomial(cc2, aa2)[0])
        if extra <= canon_set: break
        canon_set |= extra

    canon_list = sorted(canon_set)
    cidx = {m: i for i, m in enumerate(canon_list)}
    nc = len(canon_list)

    # Symmetry orbits for w0 and wq at q=(pi,pi)!
    # At q=(pi,pi), e^{-i q.s} = (-1)^(s_x + s_y) in {+1, -1} (EXACT REAL!)
    # And for real state: w0(A^dag) = w0(A), wq(A^dag) = wq(A), w0(sf(A)) = w0(A), wq(sf(A)) = wq(A),
    # and wq is REAL! (Because e^{i q.x} = (-1)^{x_1+x_2} is REAL and state is REAL!)
    # Let's build exact union-find / equivalence classes for w0 and wq!
    def build_sym_classes(is_q):
        # Each canonical monomial i maps to (rep_class, sign) or (None, 0) if forced 0
        adj = {i: [] for i in range(nc)}
        for i, m in enumerate(canon_list):
            # spin-flip
            cc, aa = m
            s1, cc2 = _sort_modes(tuple((x, y, 1-s) for (x, y, s) in cc))
            s2, aa2 = _sort_modes(tuple((x, y, 1-s) for (x, y, s) in aa))
            cm_sf, sh_sf, sgn_sf = canonical_ti_monomial(cc2, aa2)
            sg = int(sgn_sf * s1 * s2)
            if is_q: sg *= (-1) ** (sh_sf[0] + sh_sf[1])
            j = cidx[cm_sf]
            adj[i].append((j, sg)); adj[j].append((i, sg))
            # dagger (real state)
            dg = dagger({m: Fraction(1)})
            (dm, dv) = next(iter(dg.items()))
            cm_d, sh_d, sgn_d = canonical_ti_monomial(dm[0], dm[1])
            sgd = int(dv) * int(sgn_d)
            if is_q: sgd *= (-1) ** (sh_d[0] + sh_d[1])
            jd = cidx[cm_d]
            adj[i].append((jd, sgd)); adj[jd].append((i, sgd))
        vis = {}
        cls_of = [None] * nc
        sgn_of = [0] * nc
        n_cls = 0
        for i in range(nc):
            if i in vis: continue
            # BFS
            comp = {i: 1}
            stack = [i]
            zero = False
            while stack:
                u = stack.pop()
                for v, sg in adj[u]:
                    ns = comp[u] * sg
                    if v in comp:
                        if comp[v] != ns:
                            zero = True
                    else:
                        comp[v] = ns
                        stack.append(v)
            for u, s in comp.items():
                vis[u] = True
                if not zero:
                    cls_of[u] = n_cls
                    sgn_of[u] = s
            if not zero:
                n_cls += 1
        return n_cls, cls_of, sgn_of

    n0, cls0, sgn0 = build_sym_classes(False)
    nq, clsq, sgnq = build_sym_classes(True)

    # 8 unordered pairs {k, k+(pi,pi)} on 4x4 grid:
    # Represent k by (ix, iy) in {0,1,2,3}^2. Partner is ((ix+2)%4, (iy+2)%4).
    # Canonical rep of pair: ix in {0, 1}! (8 pairs!)
    pairs = []
    for ix in (0, 1):
        for iy in range(4):
            pairs.append(((ix, iy), ((ix + 2) % 4, (iy + 2) % 4)))

    # Exact Gaussian integer exp(i * (2pi/4) * n) = i^(n % 4)
    def gi_exp(n):
        r = n % 4
        if r == 0: return (1, 0)
        if r == 1: return (0, 1)
        if r == 2: return (-1, 0)
        return (0, -1)

    return {
        "p": p, "pK": pK, "U": U, "L_terms": L_terms,
        "anticom_M": anticom_M, "prod_r_list": prod_r_list, "prod_table": prod_table,
        "stat_decomps": stat_decomps, "canon_list": canon_list, "cidx": cidx, "nc": nc,
        "n0": n0, "cls0": cls0, "sgn0": sgn0, "nq": nq, "clsq": clsq, "sgnq": sgnq,
        "pairs": pairs, "gi_exp": gi_exp,
    }

def exact_ldlt_psd(A_frac):
    """Exact Fraction LDL^T factorization for symmetric matrix A_frac. Returns (ok, min_d_float)."""
    n = len(A_frac)
    D = [Fraction(0)] * n
    L = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        L[i][i] = Fraction(1)
        s = A_frac[i][i]
        for k in range(i):
            s -= L[i][k] * L[i][k] * D[k]
        if s < 0:
            return False, float(s)
        D[i] = s
        if s == 0:
            # Check remaining column entries are 0
            for j in range(i + 1, n):
                sj = A_frac[j][i]
                for k in range(i):
                    sj -= L[j][k] * L[i][k] * D[k]
                if sj != 0:
                    return False, -1.0
        else:
            for j in range(i + 1, n):
                sj = A_frac[j][i]
                for k in range(i):
                    sj -= L[j][k] * L[i][k] * D[k]
                L[j][i] = sj / s
    return True, min(float(d) for d in D)

def solve_dual_interval(data, mu1_f, mu2_f, margin=1e-4, solver="CLARABEL"):
    """
    Directly solve the DUAL SDP for q=(pi,pi) on the interval [mu1_f, mu2_f]!
    Returns a floating-point dual solution ready for exact rationalization.
    """
    t0 = time.time()
    p, pK, U = data["p"], data["pK"], data["U"]
    n0, cls0, sgn0 = data["n0"], data["cls0"], data["sgn0"]
    nq, clsq, sgnq = data["nq"], data["clsq"], data["sgnq"]
    cidx = data["cidx"]
    pairs = data["pairs"]
    L_terms = data["L_terms"]
    anticom_M = data["anticom_M"]
    prod_r_list = data["prod_r_list"]
    prod_table = data["prod_table"]
    stat_decomps = data["stat_decomps"]

    mu0 = float((mu1_f + mu2_f) / 2)
    h = float((mu2_f - mu1_f) / 2)
    # Max E_ub on [mu1_f, mu2_f] (assuming no breakpoint inside [mu1_f, mu2_f])
    e_ub_f = max(E_ub_exact(mu1_f), E_ub_exact(mu2_f))
    e_ub = float(e_ub_f)

    # Dual variables:
    # 1. Global:
    #    c_id0 (for w0[id] == 1), alpha (for w0[nup] == 7/16), beta >= 0 (for e_expr <= e_ub)
    #    (Note: wq[id] == 0 is free multiplier c_idq)
    c_id0 = cp.Variable()
    c_idq = cp.Variable()
    alpha = cp.Variable()
    beta = cp.Variable(nonneg=True)

    # 2. Linking multipliers for r in prod_r_list (3 offsets):
    #    Lam0[r] (4x4 Hermitian), Lamq[r] (4x4 complex)
    #    Wait: real state => w0(O^dag T_r O) is REAL, wq(O^dag T_r O) is REAL!
    #    So Lam0[r] and Lamq[r] can be REAL 4x4 matrices!
    Lam0 = [cp.Variable((p, p), complex=True) for _ in prod_r_list]
    Lamq = [cp.Variable((p, p), complex=True) for _ in prod_r_list]

    # 3. Stationarity multipliers for stat_decomps:
    n_st = len(stat_decomps)
    nu0 = cp.Variable(n_st)
    nuq = cp.Variable(n_st)

    # 4. Pair PSD & stationarity dual matrices (8 pairs):
    #    Yp[m], Yh[m] in H_8; Wp[m], Wh[m] in C^{4x4} with Zp = 0.5*(Wp+Wp^H) >> 0, Zh = 0.5*(Wh+Wh^H) >> 0
    #    AND interval PSD: Yp[m] +/- h * iota(Zp[m]) >> margin * I, Yh[m] +/- h * iota(Zh[m]) >> margin * I
    Yp = [cp.Variable((2*p, 2*p), hermitian=True) for _ in range(8)]
    Yh = [cp.Variable((2*p, 2*p), hermitian=True) for _ in range(8)]
    Wp = [cp.Variable((2*pK, 2*pK), complex=True) for _ in range(8)]
    Wh = [cp.Variable((2*pK, 2*pK), complex=True) for _ in range(8)]

    cons = []
    # Embedding matrix E_sub (2p x 2pK) mapping [0,1, 4,5] -> [0,1, 2,3]
    E_sub = np.zeros((2*p, 2*pK))
    for i in range(pK):
        E_sub[i, i] = 1.0
        E_sub[p + i, pK + i] = 1.0

    I8 = np.eye(2*p)
    I4 = np.eye(2*pK)
    for m in range(8):
        Zp = 0.5 * (Wp[m] + Wp[m].H)
        Zh = 0.5 * (Wh[m] + Wh[m].H)
        cons.append(Zp >> margin * I4)
        cons.append(Zh >> margin * I4)
        iot_Zp = E_sub @ Zp @ E_sub.T
        iot_Zh = E_sub @ Zh @ E_sub.T
        if h > 0:
            cons.append(Yp[m] - h * iot_Zp >> margin * I8)
            cons.append(Yp[m] + h * iot_Zp >> margin * I8)
            cons.append(Yh[m] - h * iot_Zh >> margin * I8)
            cons.append(Yh[m] + h * iot_Zh >> margin * I8)
        else:
            cons.append(Yp[m] >> margin * I8)
            cons.append(Yh[m] >> margin * I8)

    # Helper L(k, mu0) as 2x4 complex matrix
    def get_L(ix, iy):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        L = np.zeros((pK, p), dtype=complex)
        for a in range(pK):
            for (c, (dx, dy), cH, cMu) in L_terms[a]:
                L[a, c] += cH * np.exp(-1j * (kx*dx + ky*dy)) + cMu * mu0
        return L

    # Dual equality constraints on G0(k), G0(k'), Gq(k) for each pair m:
    # Primal Lagrangian (to maximize 2*wq[nup]):
    #   L = 2*wq[nup]
    #     + c_id0*(1 - w0[id]) + c_idq*(-wq[id]) + alpha*(7/16 - w0[nup]) + beta*(e_ub - e_expr)
    #     + sum_r <Lam0[r], avg_k e^{-ik.r} G0(k) - w0(prod_r)>
    #     + sum_r <Lamq[r], avg_k e^{-i(k+q).r} Gq(k) - wq(prod_r)>
    #     + sum_s nu0[s] * w0(stat_s) + sum_s nuq[s] * wq(stat_s)
    #     + sum_m ( <Yp[m], Mp(m)> + <Yh[m], Mh(m)> + Re<Wp[m], Kp(m,mu0)> + Re<Wh[m], Kh(m,mu0)> )
    # Wait: for dual to be a VALID UPPER BOUND on 2*wq[nup], every primal variable's coefficient in L must be ZERO!
    # Check inner product convention: <A, B> = Re Tr(A^H B).
    # For Hermitian X: Re Tr(A^H X) = 0 for all Hermitian X iff A + A^H = 0!
    # For general complex Z: Re Tr(A^H Z) = 0 for all complex Z iff A = 0!
    # Let's carefully collect the coefficient A (such that term is Re Tr(A^H X)) for X = G0(k), G0(k'), Gq(k)!

    # Energy coefficients in e_expr:
    # e_expr = (2/16) * sum_k eps(k) Re(G0(k)[0,0]) + (U/16) * sum_k Re(G0(k)[0,1])
    # Wait: Re(G0(k)[0,1]) = 0.5*(G0[0,1] + G0[1,0]) = Re Tr(E_{01,sym} G0(k)) where E_{01,sym}[0,1]=0.5, [1,0]=0.5!
    E01_sym = np.zeros((p, p)); E01_sym[0, 1] = 0.5; E01_sym[1, 0] = 0.5
    E00 = np.zeros((p, p)); E00[0, 0] = 1.0

    # Embedding P_sub: pK x p, top 2 rows: X_{:2,:} = P_sub @ X
    P_sub = np.zeros((pK, p)); P_sub[0, 0] = 1.0; P_sub[1, 1] = 1.0

    for m, ((ix, iy), (ix2, iy2)) in enumerate(pairs):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        kx2, ky2 = 2*np.pi*ix2/4, 2*np.pi*iy2/4
        eps1 = -2*(np.cos(kx) + np.cos(ky))
        eps2 = -2*(np.cos(kx2) + np.cos(ky2))
        L1 = get_L(ix, iy)
        L2 = get_L(ix2, iy2)

        # Extract subblocks of Yp, Yh, Wp, Wh
        Yp00 = Yp[m][:p, :p]; Yp01 = Yp[m][:p, p:]; Yp11 = Yp[m][p:, p:]
        Yh00 = Yh[m][:p, :p]; Yh01 = Yh[m][:p, p:]; Yh11 = Yh[m][p:, p:]
        Wp00 = Wp[m][:pK, :pK]; Wp01 = Wp[m][:pK, pK:]; Wp10 = Wp[m][pK:, :pK]; Wp11 = Wp[m][pK:, pK:]
        Wh00 = Wh[m][:pK, :pK]; Wh01 = Wh[m][:pK, pK:]; Wh10 = Wh[m][pK:, :pK]; Wh11 = Wh[m][pK:, pK:]

        # 1. Coefficient of G0(k) (Hermitian -> we require A + A^H == 0, or equivalently 0.5*(A + A^H) == 0):
        # - From -beta * e_expr: -(beta/16) * (2*eps1*E00 + U*E01_sym)
        # - From Lam0: sum_r (1/16) * Re Tr(Lam0[r]^T * e^{-i k.r} G0(k))
        #   Since Lam0[r] is real: Re Tr( (e^{+i k.r} Lam0[r])^H G0(k) ) -> A = (1/16) * e^{+i k.r} * Lam0[r]!
        #   Wait: CHECK! Lam0[r] is paired with avg_k e^{-ik.r} G0(k) via sum_{ab} Lam0[r]_{ab} Re(e^{-ik.r} G0(k)_{ab})
        #   = Re Tr( Lam0[r]^T e^{-ik.r} G0(k) ) = Re Tr( (e^{+ik.r} Lam0[r])^H G0(k) )! YES!
        # - From <Yp, Mp>: Yp00
        # - From <Yh, Mh>: Re Tr(Yh00 (-G0(k)^T)) = Re Tr((-Yh00^T) G0(k)) -> A = -Yh00^T (since Yh00 is Hermitian, Yh00^T = conj(Yh00) is Hermitian!)
        # - From Re<Wp, Kp>: Re Tr(Wp00^H (P_sub G0(k) L1^T)) = Re Tr((L1^T Wp00^H P_sub) G0(k)) = Re Tr((P_sub^T Wp00 conj(L1))^H G0(k))
        #   -> A = P_sub^T @ Wp00 @ np.conj(L1)
        # - From Re<Wh, Kh>: Kh00 = -(A0 - G0^T)_{:2,:} conj(L1)^T = -A0_{:2,:} L1^H + (P_sub G0^T) L1^H
        #   Re Tr(Wh00^H P_sub G0^T L1^H) = Re Tr((L1^H Wh00^H P_sub) G0^T) = Re Tr((P_sub^T conj(Wh00) conj(L1)) G0)
        #   Wait: Tr(B G0^T) = Tr(B^T G0)! Here B = L1^H Wh00^H P_sub, so B^T = P_sub^T conj(Wh00) conj(L1)!
        #   And Re Tr(B^T G0) = Re Tr( ((B^T)^H)^H G0 ) where (B^T)^H = L1^T @ Wh00^T @ P_sub!
        #   WAIT: check with explicit indices!
        #   Tr(Wh00^H P_sub G0^T L1^H) = sum_{a,b,c,d} conj(Wh00[b,a]) P[b,c] G0[d,c] conj(L1[a,d])
        #   Coeff of G0[d,c] is sum_{a,b} conj(Wh00[b,a]) P[b,c] conj(L1[a,d]).
        #   We want Re Tr(A^H G0) = Re sum_{d,c} conj(A[d,c]) G0[d,c], so conj(A[d,c]) = sum_{a,b} conj(Wh00[b,a]) P[b,c] conj(L1[a,d])
        #   => A[d,c] = sum_{a,b} L1[a,d] Wh00[b,a] P[b,c] = (L1^T @ Wh00^T @ P_sub)[d,c]!! EXACT!!
        A_G0_1 = (
            Yp00 - Yh00.T
            - (beta / 16.0) * (2.0 * eps1 * E00 + U * E01_sym)
            + sum((1.0 / 16.0) * np.exp(1j * (kx*r[0] + ky*r[1])) * Lam0[ir] for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp00 @ np.conj(L1)
            + L1.T @ Wh00.T @ P_sub
        )
        cons.append(A_G0_1 + A_G0_1.H == 0)

        A_G0_2 = (
            Yp11 - Yh11.T
            - (beta / 16.0) * (2.0 * eps2 * E00 + U * E01_sym)
            + sum((1.0 / 16.0) * np.exp(1j * (kx2*r[0] + ky2*r[1])) * Lam0[ir] for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp11 @ np.conj(L2)
            + L2.T @ Wh11.T @ P_sub
        )
        cons.append(A_G0_2 + A_G0_2.H == 0)

        # 2. Coefficient of Gq(k) (general complex 4x4 -> require A == 0!):
        # - From Lamq:
        #   sum_{ab} Lamq[r]_{ab} Re( (1/16) * (e^{-i k2.r} Gq[a,b] + e^{-i k1.r} conj(Gq[b,a])) )
        #   = Re sum_{ab} [ (1/16) Lamq[r]_{ab} e^{-i k2.r} Gq[a,b] + (1/16) Lamq[r]_{ba} e^{+i k1.r} Gq[a,b] ]
        #   (using Re(conj(z)) = Re(z)!)
        #   So conj(A[a,b]) = (1/16) (Lamq[r]_{ab} e^{-i k2.r} + Lamq[r]_{ba} e^{+i k1.r})
        #   => A = (1/16) * (e^{+i k2.r} Lamq[r] + e^{-i k1.r} Lamq[r]^T)!
        # - From <Yp, Mp>: 2 * Re Tr(Yp01^H Gq) -> A = 2 * Yp01!
        # - From <Yh, Mh>: 2 * Re Tr(Yh01^H (-conj(Gq))) = -2 * Re sum_{ab} conj(Yh01[a,b]) conj(Gq[a,b])
        #   = -2 * Re sum_{ab} Yh01[a,b] Gq[a,b] -> conj(A) = -2 * Yh01 => A = -2 * conj(Yh01)!
        # - From Re<Wp, Kp>:
        #   Block (0,1): Re Tr(Wp01^H P_sub Gq L2^T) -> A_1 = P_sub^T @ Wp01 @ np.conj(L2)
        #   Block (1,0): Re Tr(Wp10^H P_sub Gq^H L1^T) = Re Tr(L1^T Wp10^H P_sub Gq^H) = Re Tr((P_sub^T Wp10 conj(L1))^H Gq^H)
        #   Wait: Re Tr(C Gq^H) = Re Tr(Gq C^H) = Re Tr(C^H Gq), so conj(A) = C^H^T = conj(C) => A = C = L1^T @ Wp10^H @ P_sub!
        #   Check with indices: Tr(Wp10^H P_sub Gq^H L1^T) = sum conj(Wp10[b,a]) P[b,c] conj(Gq[d,c]) L1[a,d]
        #   Take conjugate (same Re!): sum Wp10[b,a] P[b,c] Gq[d,c] conj(L1[a,d])
        #   So conj(A[d,c]) = sum Wp10[b,a] P[b,c] conj(L1[a,d]) => A[d,c] = sum conj(Wp10[b,a]) P[b,c] L1[a,d] = (L1^T @ Wp10.H @ P_sub)[d,c]! EXACT!
        # - From Re<Wh, Kh>:
        #   Kh01 = -(Aq - conj(Gq))_{:2,:} conj(L2)^T => +P_sub conj(Gq) L2^H
        #   Re Tr(Wh01^H P_sub conj(Gq) L2^H) = Re sum conj(Wh01[b,a]) P[b,c] conj(Gq[c,d]) conj(L2[a,d])
        #   Take conjugate: sum Wh01[b,a] P[b,c] Gq[c,d] L2[a,d]
        #   So conj(A[c,d]) = sum Wh01[b,a] P[b,c] L2[a,d] => A[c,d] = sum P[b,c] conj(Wh01[b,a]) conj(L2[a,d]) = (P_sub.T @ cp.conj(Wh01) @ np.conj(L2))[c,d]!
        #   Kh10 = -(Aq^H - Gq^T)_{:2,:} conj(L1)^T => +P_sub Gq^T L1^H
        #   Re Tr(Wh10^H P_sub Gq^T L1^H) = Re sum conj(Wh10[b,a]) P[b,c] Gq[d,c] conj(L1[a,d])
        #   So conj(A[d,c]) = sum conj(Wh10[b,a]) P[b,c] conj(L1[a,d]) => A[d,c] = sum L1[a,d] Wh10[b,a] P[b,c] = (L1.T @ Wh10.T @ P_sub)[d,c]!
        A_Gq = (
            2.0 * Yp01 - 2.0 * cp.conj(Yh01)
            + sum((1.0 / 16.0) * (np.exp(1j*(kx2*r[0] + ky2*r[1])) * Lamq[ir] + np.exp(-1j*(kx*r[0] + ky*r[1])) * Lamq[ir].H)
                  for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp01 @ np.conj(L2)
            + L1.T @ Wp10.H @ P_sub
            + P_sub.T @ cp.conj(Wh01) @ np.conj(L2)
            + L1.T @ Wh10.T @ P_sub
        )
        cons.append(A_Gq == 0)

    # Now dual equality constraints on w0 (n0 classes) and wq (nq classes)!
    # Collect linear maps from (c_id0, c_idq, alpha, Lam0, Lamq, nu0, nuq, Yh, Wh) to R^{n0} and R^{nq}!
    # Note: w0 and wq ONLY appear in:
    #   - objective: +2 * wq[nup]
    #   - c_id0*(-w0[id]), c_idq*(-wq[id]), alpha*(-w0[nup])
    #   - -sum_r <Lam0[r], w0(prod_r)> - sum_r <Lamq[r], wq(prod_r)>
    #   - +sum_s nu0[s] w0(stat_s) + sum_s nuq[s] wq(stat_s)
    #   - +sum_m <Yh[m], A_mat(m)> + sum_m Re<Wh[m], -A_mat(m)_{:2,:} L^H>
    # Let's accumulate coefficient vectors using sparse matrices for speed!
    # First, build sparse maps for each dual variable group:
    id_i = cidx[((), ())]
    nup_i = cidx[canonical_ti_monomial(((0,0,0),), ((0,0,0),))[0]]

    # Vector expressions for coeff of w0 (size n0) and wq (size nq):
    # To avoid slow elementwise CVXPY loops, build a single sparse matrix for each variable block!
    def add_dec_to_dict(d, dec, weight, is_q):
        cls_arr = clsq if is_q else cls0
        sgn_arr = sgnq if is_q else sgn0
        for cm, s, coef in dec:
            ci = cidx[cm]
            cl = cls_arr[ci]
            if cl is None: continue
            sg = sgn_arr[ci]
            if is_q: sg *= (-1) ** (s[0] + s[1])
            val = weight * float(coef) * sg
            if abs(val) > 1e-14:
                d[cl] = d.get(cl, 0.0) + val

    # 1. Fixed objective vector for wq: +2 at clsq[nup_i]
    rhs_w0 = np.zeros(n0)
    rhs_wq = np.zeros(nq)
    rhs_wq[clsq[nup_i]] = 2.0 * sgnq[nup_i]

    # Collect terms as list of (sparse_mat @ var) for w0 and wq
    terms_w0 = []
    terms_wq = []

    # c_id0, alpha, c_idq
    e_id0 = np.zeros(n0); e_id0[cls0[id_i]] = -sgn0[id_i]
    e_nup0 = np.zeros(n0); e_nup0[cls0[nup_i]] = -sgn0[nup_i]
    e_idq = np.zeros(nq); e_idq[clsq[id_i]] = -sgnq[id_i]
    terms_w0.append(e_id0 * c_id0)
    terms_w0.append(e_nup0 * alpha)
    terms_wq.append(e_idq * c_idq)

    # Lam0, Lamq: -sum_{a,b} Lam[r]_{a,b} * w(prod_table[a,b,r])
    for ir, r in enumerate(prod_r_list):
        r0, c0, v0, rq, cq, vq = [], [], [], [], [], []
        for a in range(p):
            for b in range(p):
                col = a * p + b
                d0, dq = {}, {}
                add_dec_to_dict(d0, prod_table[(a, b, r)], -1.0, False)
                add_dec_to_dict(dq, prod_table[(a, b, r)], -1.0, True)
                for cl, val in d0.items(): r0.append(cl); c0.append(col); v0.append(val)
                for cl, val in dq.items(): rq.append(cl); cq.append(col); vq.append(val)
        terms_w0.append(sp.csc_matrix((v0, (r0, c0)), shape=(n0, p*p)) @ cp.reshape(cp.real(Lam0[ir]), (p*p,), order='C'))
        terms_wq.append(sp.csc_matrix((vq, (rq, cq)), shape=(nq, p*p)) @ cp.reshape(cp.real(Lamq[ir]), (p*p,), order='C'))

    # nu0, nuq
    r0, c0, v0, rq, cq, vq = [], [], [], [], [], []
    for s_i, sd in enumerate(stat_decomps):
        d0, dq = {}, {}
        add_dec_to_dict(d0, sd, 1.0, False)
        add_dec_to_dict(dq, sd, 1.0, True)
        for cl, val in d0.items(): r0.append(cl); c0.append(s_i); v0.append(val)
        for cl, val in dq.items(): rq.append(cl); cq.append(s_i); vq.append(val)
    terms_w0.append(sp.csc_matrix((v0, (r0, c0)), shape=(n0, n_st)) @ nu0)
    terms_wq.append(sp.csc_matrix((vq, (rq, cq)), shape=(nq, n_st)) @ nuq)

    # Yh[m] and Wh[m] via A0(k), A0(k'), Aq(k)!
    # Recall:
    #   A0(k)_{a,b} = sum_r e^{-i k.r} w0(anticom_M[a,b,r])
    #   Aq(k)_{a,b} = sum_r e^{-i k'.r} wq(anticom_M[a,b,r])  (since w_{-q} = w_q at q=(pi,pi)!)
    # Check <Yh[m], A_mat>:
    #   Re Tr(Yh00 A0(k)) + Re Tr(Yh11 A0(k')) + 2 Re Tr(Yh01^H Aq(k))
    #   = sum_{a,b} Re(conj(Yh00[a,b]) A0(k)_{a,b}) + ... + 2 sum_{a,b} Re(conj(Yh01[a,b]) Aq(k)_{a,b})
    # Check Re<Wh[m], -A_mat_{:2,:} L^H>:
    #   Block (0,0): Re Tr(Wh00^H (-P_sub A0(k) L1^H)) = Re Tr(( -P_sub^T Wh00 L1 )^H A0(k))
    #     Wait: Tr(Wh00^H (-P_sub A0 L1^H)) = Tr((-L1^H Wh00^H P_sub) A0) = Tr((-P_sub^T Wh00 L1)^H A0)! YES!
    #   Block (1,1): coeff of A0(k') is -P_sub^T Wh11 L2
    #   Block (0,1): Re Tr(Wh01^H (-P_sub Aq(k) L2^H)) -> coeff of Aq(k) is -P_sub^T Wh01 L2
    #   Block (1,0): Re Tr(Wh10^H (-P_sub Aq(k)^H L1^H)) = Re Tr((-L1^H Wh10^H P_sub) Aq(k)^H)
    #     = Re Tr((-P_sub^T Wh10 L1)^H Aq(k)^H) = Re Tr((-P_sub^T Wh10 L1) Aq(k)) -> coeff of Aq(k) is -L1^H Wh10^H P_sub!
    #     Let's double-check Block (1,0) with indices:
    #     Tr(Wh10^H (-P_sub Aq^H L1^H)) = -sum conj(Wh10[b,a]) P[b,c] conj(Aq[d,c]) conj(L1[a,d])
    #     Take conjugate: -sum Wh10[b,a] P[b,c] Aq[d,c] L1[a,d]
    #     We want Re sum_{d,c} conj(C[d,c]) Aq[d,c], so conj(C[d,c]) = -sum Wh10[b,a] P[b,c] L1[a,d]
    #     => C[d,c] = -sum conj(L1[a,d]) conj(Wh10[b,a]) P[b,c] = -(L1^H @ Wh10^H @ P_sub)[d,c]!! EXACT!!
    for m, ((ix, iy), (ix2, iy2)) in enumerate(pairs):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        kx2, ky2 = 2*np.pi*ix2/4, 2*np.pi*iy2/4
        L1 = get_L(ix, iy); L2 = get_L(ix2, iy2)
        Yh00 = Yh[m][:p, :p]; Yh01 = Yh[m][:p, p:]; Yh11 = Yh[m][p:, p:]
        Wh00 = Wh[m][:pK, :pK]; Wh01 = Wh[m][:pK, pK:]; Wh10 = Wh[m][pK:, :pK]; Wh11 = Wh[m][pK:, pK:]

        C0_1 = Yh00 - P_sub.T @ Wh00 @ L1
        C0_2 = Yh11 - P_sub.T @ Wh11 @ L2
        Cq_1 = 2.0 * Yh01 - P_sub.T @ Wh01 @ L2 - L1.conj().T @ Wh10.H @ P_sub

        # Map C0_1, C0_2 to w0 and Cq_1 to wq: Re sum_{a,b} conj(C[a,b]) * A[a,b]
        # Since w0, wq are REAL, Re(conj(C[a,b]) * e^{-i k.r}) = Re(C[a,b])*cos(k.r) - Im(C[a,b])*sin(k.r)
        # Wait: conj(a+ib) * (c - i s) = (a - ib)(c - is) = (ac - bs) + i(-as - bc)!
        # Let's check: Re(conj(C) * e^{-ik.r}) = Re(C)*cos(-k.r) + Im(C)*sin(-k.r) = Re(C)*cos(k.r) - Im(C)*sin(k.r)!
        # YES! Wait: conj(a+ib)*(cos(t) - i sin(t)) = (a - ib)(cos t - i sin t) = a cos t - b sin t - i(...). EXACT!
        r0r, c0r, v0r, r0i, c0i, v0i = [], [], [], [], [], []
        r2r, c2r, v2r, r2i, c2i, v2i = [], [], [], [], [], []
        rqr, cqr, vqr, rqi, cqi, vqi = [], [], [], [], [], []
        for a in range(p):
            for b in range(p):
                col = a * p + b
                d1r, d1i, d2r, d2i, dqr, dqi = {}, {}, {}, {}, {}, {}
                for (rx, ry), dec in anticom_M[(a, b)]:
                    t1 = kx*rx + ky*ry
                    t2 = kx2*rx + ky2*ry
                    add_dec_to_dict(d1r, dec, np.cos(t1), False)
                    add_dec_to_dict(d1i, dec, -np.sin(t1), False)
                    add_dec_to_dict(d2r, dec, np.cos(t2), False)
                    add_dec_to_dict(d2i, dec, -np.sin(t2), False)
                    add_dec_to_dict(dqr, dec, np.cos(t2), True)
                    add_dec_to_dict(dqi, dec, -np.sin(t2), True)
                for cl, val in d1r.items(): r0r.append(cl); c0r.append(col); v0r.append(val)
                for cl, val in d1i.items(): r0i.append(cl); c0i.append(col); v0i.append(val)
                for cl, val in d2r.items(): r2r.append(cl); c2r.append(col); v2r.append(val)
                for cl, val in d2i.items(): r2i.append(cl); c2i.append(col); v2i.append(val)
                for cl, val in dqr.items(): rqr.append(cl); cqr.append(col); vqr.append(val)
                for cl, val in dqi.items(): rqi.append(cl); cqi.append(col); vqi.append(val)
        c1_vec = cp.reshape(C0_1, (p*p,), order='C')
        c2_vec = cp.reshape(C0_2, (p*p,), order='C')
        cq_vec = cp.reshape(Cq_1, (p*p,), order='C')
        terms_w0.append(sp.csc_matrix((v0r, (r0r, c0r)), shape=(n0, p*p)) @ cp.real(c1_vec))
        terms_w0.append(sp.csc_matrix((v0i, (r0i, c0i)), shape=(n0, p*p)) @ cp.imag(c1_vec))
        terms_w0.append(sp.csc_matrix((v2r, (r2r, c2r)), shape=(n0, p*p)) @ cp.real(c2_vec))
        terms_w0.append(sp.csc_matrix((v2i, (r2i, c2i)), shape=(n0, p*p)) @ cp.imag(c2_vec))
        terms_wq.append(sp.csc_matrix((vqr, (rqr, cqr)), shape=(nq, p*p)) @ cp.real(cq_vec))
        terms_wq.append(sp.csc_matrix((vqi, (rqi, cqi)), shape=(nq, p*p)) @ cp.imag(cq_vec))

    cons.append(sum(terms_w0) == -rhs_w0)
    cons.append(sum(terms_wq) == -rhs_wq)

    # Objective: minimize c_id0 + (7/16)*alpha + e_ub*beta
    obj = c_id0 + (7.0 / 16.0) * alpha + e_ub * beta
    prob = cp.Problem(cp.Minimize(obj), cons)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL)
    else:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)

    print(f"Dual [{float(mu1_f):.4f}, {float(mu2_f):.4f}] (E_ub={e_ub:.6f}): b={prob.value:.6f} ({prob.status}) [{time.time()-t0:.1f}s]", flush=True)
    if prob.value is None:
        return None
    return {
        "mu1": str(mu1_f), "mu2": str(mu2_f), "e_ub": str(e_ub_f),
        "b_float": float(prob.value), "status": prob.status,
        "c_id0": float(c_id0.value), "c_idq": float(c_idq.value),
        "alpha": float(alpha.value), "beta": float(beta.value),
        "Lam0": [L.value for L in Lam0], "Lamq": [L.value for L in Lamq],
        "nu0": nu0.value, "nuq": nuq.value,
        "Yp": [Y.value for Y in Yp], "Yh": [Y.value for Y in Yh],
        "Wp": [W.value for W in Wp], "Wh": [W.value for W in Wh],
    }

if __name__ == "__main__":
    print(f"Exact certified mu window: [{float(MU_MIN):.8f}, {float(MU_MAX):.8f}] = [{MU_MIN}, {MU_MAX}]", flush=True)
    data = build_pipi_data()
    print(f"nc={data['nc']}, n0={data['n0']}, nq={data['nq']}", flush=True)
    # Test single point mu=1.5 first (h=0) and interval [1.1, 1.5]
    res0 = solve_dual_interval(data, Fraction(3, 2), Fraction(3, 2), margin=1e-4, solver="SCS")
    res1 = solve_dual_interval(data, Fraction(11, 10), Fraction(3, 2), margin=1e-4, solver="SCS")
