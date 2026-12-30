import sys, time, json
sys.path.insert(0, '/workspace/pc4354-h19')
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
from fractions import Fraction
from fermion_alg import canonical_ti_monomial
from gen_cert_pipi import (
    build_pipi_data, exact_ldlt_psd,
    E_UP_7_8, E_UP_7_8_LEAN, E_UP_1, E_UP_3_4, E_UP_1_2, E_LO_7_8,
    MU_MIN, MU_MAX
)

def E_ub_interval_exact(mu1_f, mu2_f, use_lean=False):
    e78 = E_UP_7_8_LEAN if use_lean else E_UP_7_8
    return min(
        e78,
        E_UP_1 - mu1_f / 8,
        E_UP_3_4 + mu2_f / 8,
        E_UP_1_2 + Fraction(3, 8) * mu2_f,
    )

def solve_and_certify_interval(data, mu1_f, mu2_f, margin_Y=1.5e-5, margin_Z=1.5e-6, denom=10**8):
    t0 = time.time()
    p, pK, U = data["p"], data["pK"], data["U"]
    n0, cls0, sgn0 = data["n0"], data["cls0"], data["sgn0"]
    nq, clsq, sgnq = data["nq"], data["clsq"], data["sgnq"]
    cidx, pairs = data["cidx"], data["pairs"]
    L_terms = data["L_terms"]
    anticom_M = data["anticom_M"]
    prod_r_list = data["prod_r_list"]
    prod_table = data["prod_table"]
    stat_decomps = data["stat_decomps"]

    mu0_f = (mu1_f + mu2_f) / 2
    h_f = (mu2_f - mu1_f) / 2
    mu0 = float(mu0_f)
    h = float(h_f)
    e_ub_f = E_ub_interval_exact(mu1_f, mu2_f, use_lean=False)
    e_ub = float(e_ub_f)

    c_id0 = cp.Variable()
    c_idq = cp.Variable()
    alpha = cp.Variable()
    beta = cp.Variable(nonneg=True)
    Lam0 = [cp.Variable((p, p), complex=True) for _ in prod_r_list]
    Lamq = [cp.Variable((p, p), complex=True) for _ in prod_r_list]
    n_st = len(stat_decomps)
    nu0 = cp.Variable(n_st)
    nuq = cp.Variable(n_st)
    Yp = [cp.Variable((2*p, 2*p), hermitian=True) for _ in range(8)]
    Yh = [cp.Variable((2*p, 2*p), hermitian=True) for _ in range(8)]
    Wp = [cp.Variable((2*pK, 2*pK), complex=True) for _ in range(8)]
    Wh = [cp.Variable((2*pK, 2*pK), complex=True) for _ in range(8)]

    cons = []
    E_sub = np.zeros((2*p, 2*pK))
    for i in range(pK):
        E_sub[i, i] = 1.0
        E_sub[p + i, pK + i] = 1.0
    I8 = np.eye(2*p)
    I4 = np.eye(2*pK)
    for m in range(8):
        Zp = 0.5 * (Wp[m] + Wp[m].H)
        Zh = 0.5 * (Wh[m] + Wh[m].H)
        cons.append(Zp >> margin_Z * I4)
        cons.append(Zh >> margin_Z * I4)
        iot_Zp = E_sub @ Zp @ E_sub.T
        iot_Zh = E_sub @ Zh @ E_sub.T
        cons.append(Yp[m] - h * iot_Zp >> margin_Y * I8)
        cons.append(Yp[m] + h * iot_Zp >> margin_Y * I8)
        cons.append(Yh[m] - h * iot_Zh >> margin_Y * I8)
        cons.append(Yh[m] + h * iot_Zh >> margin_Y * I8)

    def get_L(ix, iy):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        L = np.zeros((pK, p), dtype=complex)
        for a in range(pK):
            for (c, (dx, dy), cH, cMu) in L_terms[a]:
                L[a, c] += cH * np.exp(-1j * (kx*dx + ky*dy)) + cMu * mu0
        return L

    E01_sym = np.zeros((p, p)); E01_sym[0, 1] = 0.5; E01_sym[1, 0] = 0.5
    E00 = np.zeros((p, p)); E00[0, 0] = 1.0
    P_sub = np.zeros((pK, p)); P_sub[0, 0] = 1.0; P_sub[1, 1] = 1.0

    for m, ((ix, iy), (ix2, iy2)) in enumerate(pairs):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        kx2, ky2 = 2*np.pi*ix2/4, 2*np.pi*iy2/4
        eps1 = -2*(np.cos(kx) + np.cos(ky))
        eps2 = -2*(np.cos(kx2) + np.cos(ky2))
        L1 = get_L(ix, iy); L2 = get_L(ix2, iy2)
        Yp00, Yp01, Yp11 = Yp[m][:p, :p], Yp[m][:p, p:], Yp[m][p:, p:]
        Yh00, Yh01, Yh11 = Yh[m][:p, :p], Yh[m][:p, p:], Yh[m][p:, p:]
        Wp00, Wp01, Wp10, Wp11 = Wp[m][:pK, :pK], Wp[m][:pK, pK:], Wp[m][pK:, :pK], Wp[m][pK:, pK:]
        Wh00, Wh01, Wh10, Wh11 = Wh[m][:pK, :pK], Wh[m][:pK, pK:], Wh[m][pK:, :pK], Wh[m][pK:, pK:]

        A_G0_1 = (
            Yp00 - Yh00.T - (beta / 16.0) * (2.0 * eps1 * E00 + U * E01_sym)
            + sum((1.0 / 16.0) * np.exp(1j * (kx*r[0] + ky*r[1])) * Lam0[ir] for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp00 @ np.conj(L1) + L1.T @ Wh00.T @ P_sub
        )
        cons.append(A_G0_1 + A_G0_1.H == 0)

        A_G0_2 = (
            Yp11 - Yh11.T - (beta / 16.0) * (2.0 * eps2 * E00 + U * E01_sym)
            + sum((1.0 / 16.0) * np.exp(1j * (kx2*r[0] + ky2*r[1])) * Lam0[ir] for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp11 @ np.conj(L2) + L2.T @ Wh11.T @ P_sub
        )
        cons.append(A_G0_2 + A_G0_2.H == 0)

        A_Gq = (
            2.0 * Yp01 - 2.0 * cp.conj(Yh01)
            + sum((1.0 / 16.0) * (np.exp(1j*(kx2*r[0] + ky2*r[1])) * Lamq[ir] + np.exp(-1j*(kx*r[0] + ky*r[1])) * Lamq[ir].H)
                  for ir, r in enumerate(prod_r_list))
            + P_sub.T @ Wp01 @ np.conj(L2) + L1.T @ Wp10.H @ P_sub
            + P_sub.T @ cp.conj(Wh01) @ np.conj(L2) + L1.T @ Wh10.T @ P_sub
        )
        cons.append(A_Gq == 0)

    id_i = cidx[((), ())]
    nup_i = cidx[canonical_ti_monomial(((0,0,0),), ((0,0,0),))[0]]

    def add_dec_to_dict(d, dec, weight, is_q):
        cls_arr = clsq if is_q else cls0
        sgn_arr = sgnq if is_q else sgn0
        for cm, s, coef in dec:
            ci = cidx[cm]; cl = cls_arr[ci]
            if cl is None: continue
            sg = sgn_arr[ci] * ((-1)**(s[0] + s[1]) if is_q else 1)
            val = weight * float(coef) * sg
            if abs(val) > 1e-14:
                d[cl] = d.get(cl, 0.0) + val

    rhs_w0 = np.zeros(n0)
    rhs_wq = np.zeros(nq)
    rhs_wq[clsq[nup_i]] = 2.0 * sgnq[nup_i]
    terms_w0, terms_wq = [], []

    e_id0 = np.zeros(n0); e_id0[cls0[id_i]] = -sgn0[id_i]
    e_nup0 = np.zeros(n0); e_nup0[cls0[nup_i]] = -sgn0[nup_i]
    e_idq = np.zeros(nq); e_idq[clsq[id_i]] = -sgnq[id_i]
    terms_w0 += [e_id0 * c_id0, e_nup0 * alpha]
    terms_wq += [e_idq * c_idq]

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

    r0, c0, v0, rq, cq, vq = [], [], [], [], [], []
    for s_i, sd in enumerate(stat_decomps):
        d0, dq = {}, {}
        add_dec_to_dict(d0, sd, 1.0, False)
        add_dec_to_dict(dq, sd, 1.0, True)
        for cl, val in d0.items(): r0.append(cl); c0.append(s_i); v0.append(val)
        for cl, val in dq.items(): rq.append(cl); cq.append(s_i); vq.append(val)
    terms_w0.append(sp.csc_matrix((v0, (r0, c0)), shape=(n0, n_st)) @ nu0)
    terms_wq.append(sp.csc_matrix((vq, (rq, cq)), shape=(nq, n_st)) @ nuq)

    for m, ((ix, iy), (ix2, iy2)) in enumerate(pairs):
        kx, ky = 2*np.pi*ix/4, 2*np.pi*iy/4
        kx2, ky2 = 2*np.pi*ix2/4, 2*np.pi*iy2/4
        L1 = get_L(ix, iy); L2 = get_L(ix2, iy2)
        Yh00, Yh01, Yh11 = Yh[m][:p, :p], Yh[m][:p, p:], Yh[m][p:, p:]
        Wh00, Wh01, Wh10, Wh11 = Wh[m][:pK, :pK], Wh[m][:pK, pK:], Wh[m][pK:, :pK], Wh[m][pK:, pK:]
        C0_1 = Yh00 - P_sub.T @ Wh00 @ L1
        C0_2 = Yh11 - P_sub.T @ Wh11 @ L2
        Cq_1 = 2.0 * Yh01 - P_sub.T @ Wh01 @ L2 - L1.conj().T @ Wh10.H @ P_sub

        r0r, c0r, v0r, r0i, c0i, v0i = [], [], [], [], [], []
        r2r, c2r, v2r, r2i, c2i, v2i = [], [], [], [], [], []
        rqr, cqr, vqr, rqi, cqi, vqi = [], [], [], [], [], []
        for a in range(p):
            for b in range(p):
                col = a * p + b
                d1r, d1i, d2r, d2i, dqr, dqi = {}, {}, {}, {}, {}, {}
                for (rx, ry), dec in anticom_M[(a, b)]:
                    t1 = kx*rx + ky*ry; t2 = kx2*rx + ky2*ry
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
        terms_w0 += [
            sp.csc_matrix((v0r, (r0r, c0r)), shape=(n0, p*p)) @ cp.real(c1_vec),
            sp.csc_matrix((v0i, (r0i, c0i)), shape=(n0, p*p)) @ cp.imag(c1_vec),
            sp.csc_matrix((v2r, (r2r, c2r)), shape=(n0, p*p)) @ cp.real(c2_vec),
            sp.csc_matrix((v2i, (r2i, c2i)), shape=(n0, p*p)) @ cp.imag(c2_vec),
        ]
        terms_wq += [
            sp.csc_matrix((vqr, (rqr, cqr)), shape=(nq, p*p)) @ cp.real(cq_vec),
            sp.csc_matrix((vqi, (rqi, cqi)), shape=(nq, p*p)) @ cp.imag(cq_vec),
        ]

    res0 = sum(terms_w0) + rhs_w0
    resq = sum(terms_wq) + rhs_wq
    obj = c_id0 + (7.0 / 16.0) * alpha + e_ub * beta + cp.norm1(res0) + cp.norm1(resq)
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
    dt_solve = time.time() - t0
    print(f"Solved [{float(mu1_f):.4f}, {float(mu2_f):.4f}]: float_obj={prob.value:.6f} ({prob.status}, {dt_solve:.1f}s)", flush=True)

    def q_int(x): return int(round(float(x) * denom))
    def q_cmat(M):
        R = [[q_int(M[i, j].real) for j in range(M.shape[1])] for i in range(M.shape[0])]
        I = [[q_int(M[i, j].imag) for j in range(M.shape[1])] for i in range(M.shape[0])]
        return R, I
    def q_hmat(M):
        n = M.shape[0]
        R = [[0]*n for _ in range(n)]
        I = [[0]*n for _ in range(n)]
        for i in range(n):
            R[i][i] = q_int(M[i, i].real)
            for j in range(i+1, n):
                vr = q_int(0.5*(M[i,j].real + M[j,i].real))
                vi = q_int(0.5*(M[i,j].imag - M[j,i].imag))
                R[i][j] = vr; R[j][i] = vr
                I[i][j] = vi; I[j][i] = -vi
        return R, I

    cert = {
        "mu1": str(mu1_f), "mu2": str(mu2_f), "denom": denom,
        "c_id0": q_int(c_id0.value), "c_idq": q_int(c_idq.value),
        "alpha": q_int(alpha.value), "beta": max(0, q_int(beta.value)),
        "Lam0": [q_cmat(L.value) for L in Lam0],
        "Lamq": [q_cmat(L.value) for L in Lamq],
        "nu0": [q_int(x) for x in nu0.value],
        "nuq": [q_int(x) for x in nuq.value],
        "Yh": [q_hmat(Y.value) for Y in Yh],
        "Wp": [q_cmat(W.value) for W in Wp],
        "Wh": [q_cmat(W.value) for W in Wh],
    }

    ok, b_exact, b_lean, err_exact, min_eig = verify_one_cert_exact(data, cert)
    # If SCS left a tiny negative eigenvalue, apply exact diagonal repair to Wp, Wh, Yh and re-verify!
    for bump_i in range(4):
        if ok: break
        dz = int(round((2e-6 * (3 ** bump_i)) * denom))
        dy = int(round((2e-5 * (3 ** bump_i)) * denom))
        for m in range(8):
            for i in range(2*pK):
                cert["Wp"][m][0][i][i] += dz
                cert["Wh"][m][0][i][i] += dz
            for i in range(2*p):
                cert["Yh"][m][0][i][i] += dy
        ok, b_exact, b_lean, err_exact, min_eig = verify_one_cert_exact(data, cert)
    print(f"  EXACT VERIFY [{float(mu1_f):.4f}, {float(mu2_f):.4f}]: ok={ok}, b_exact={float(b_exact):.6f} (lean={float(b_lean):.6f}), err={float(err_exact):.2e}, min_d={min_eig:.2e}", flush=True)
    cert["b_exact"] = str(b_exact)
    cert["b_lean"] = str(b_lean)
    cert["err_exact"] = str(err_exact)
    return ok, cert

def cmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def cadd(a, b): return (a[0] + b[0], a[1] + b[1])
def csub(a, b): return (a[0] - b[0], a[1] - b[1])
def cconj(a): return (a[0], -a[1])

def herm_to_real_sym(H_re, H_im):
    n = len(H_re)
    M = [[Fraction(0)] * (2*n) for _ in range(2*n)]
    for i in range(n):
        for j in range(n):
            M[i][j] = H_re[i][j]
            M[i+n][j+n] = H_re[i][j]
            M[i][j+n] = -H_im[i][j]
            M[i+n][j] = H_im[i][j]
    return M

def verify_one_cert_exact(data, cert):
    p, pK, U = data["p"], data["pK"], Fraction(data["U"])
    n0, cls0, sgn0 = data["n0"], data["cls0"], data["sgn0"]
    nq, clsq, sgnq = data["nq"], data["clsq"], data["sgnq"]
    cidx, pairs, gi_exp = data["cidx"], data["pairs"], data["gi_exp"]
    L_terms = data["L_terms"]
    anticom_M = data["anticom_M"]
    prod_r_list = data["prod_r_list"]
    prod_table = data["prod_table"]
    stat_decomps = data["stat_decomps"]

    D = Fraction(cert["denom"])
    mu1_f = Fraction(cert["mu1"])
    mu2_f = Fraction(cert["mu2"])
    mu0_f = (mu1_f + mu2_f) / 2
    h_f = (mu2_f - mu1_f) / 2
    assert h_f >= 0

    c_id0 = Fraction(cert["c_id0"]) / D
    c_idq = Fraction(cert["c_idq"]) / D
    alpha = Fraction(cert["alpha"]) / D
    beta  = Fraction(cert["beta"]) / D
    assert beta >= 0

    def to_cmat(pair_RI):
        R, I = pair_RI
        return [[(Fraction(R[i][j])/D, Fraction(I[i][j])/D) for j in range(len(R[0]))] for i in range(len(R))]

    Lam0 = [to_cmat(x) for x in cert["Lam0"]]
    Lamq = [to_cmat(x) for x in cert["Lamq"]]
    nu0  = [Fraction(x)/D for x in cert["nu0"]]
    nuq  = [Fraction(x)/D for x in cert["nuq"]]
    Yh   = [to_cmat(x) for x in cert["Yh"]]
    Wp   = [to_cmat(x) for x in cert["Wp"]]
    Wh   = [to_cmat(x) for x in cert["Wh"]]

    def get_L_exact(ix, iy):
        L = [[(Fraction(0), Fraction(0)) for _ in range(p)] for _ in range(pK)]
        for a in range(pK):
            for (c, (dx, dy), cH, cMu) in L_terms[a]:
                er, ei = gi_exp(-(ix*dx + iy*dy))
                L[a][c] = cadd(L[a][c], (Fraction(cH)*er + Fraction(cMu)*mu0_f, Fraction(cH)*ei))
        return L

    def matmul_c(A, B):
        r, k, c = len(A), len(B), len(B[0])
        out = [[(Fraction(0), Fraction(0)) for _ in range(c)] for _ in range(r)]
        for i in range(r):
            for j in range(c):
                s = (Fraction(0), Fraction(0))
                for t in range(k):
                    s = cadd(s, cmul(A[i][t], B[t][j]))
                out[i][j] = s
        return out

    def conj_mat(A): return [[cconj(x) for x in row] for row in A]
    def trans_mat(A): return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]
    def herm_mat(A): return [[cconj(A[j][i]) for j in range(len(A))] for i in range(len(A[0]))]

    sub_idx = [0, 1, 4, 5]
    min_d_all = 1e9
    all_ok = True

    res_w0 = [Fraction(0)] * n0
    res_wq = [Fraction(0)] * nq
    id_i = cidx[((), ())]
    nup_i = cidx[canonical_ti_monomial(((0,0,0),), ((0,0,0),))[0]]

    res_wq[clsq[nup_i]] += Fraction(2) * sgnq[nup_i]
    res_w0[cls0[id_i]]  -= c_id0 * sgn0[id_i]
    res_w0[cls0[nup_i]] -= alpha * sgn0[nup_i]
    res_wq[clsq[id_i]]  -= c_idq * sgnq[id_i]

    def add_dec_exact(vec, dec, weight, is_q):
        if weight == 0: return
        cls_arr = clsq if is_q else cls0
        sgn_arr = sgnq if is_q else sgn0
        for cm, s, coef in dec:
            ci = cidx[cm]; cl = cls_arr[ci]
            if cl is None: continue
            sg = sgn_arr[ci] * ((-1)**(s[0] + s[1]) if is_q else 1)
            vec[cl] += weight * coef * sg

    for ir, r in enumerate(prod_r_list):
        for a in range(p):
            for b in range(p):
                add_dec_exact(res_w0, prod_table[(a, b, r)], -Lam0[ir][a][b][0], False)
                add_dec_exact(res_wq, prod_table[(a, b, r)], -Lamq[ir][a][b][0], True)

    for s_i, sd in enumerate(stat_decomps):
        add_dec_exact(res_w0, sd, nu0[s_i], False)
        add_dec_exact(res_wq, sd, nuq[s_i], True)

    P_sub = [[(Fraction(1 if i == j else 0), Fraction(0)) for j in range(p)] for i in range(pK)]
    P_sub_T = trans_mat(P_sub)

    for m, ((ix, iy), (ix2, iy2)) in enumerate(pairs):
        c1x = gi_exp(ix)[0]; c1y = gi_exp(iy)[0]
        c2x = gi_exp(ix2)[0]; c2y = gi_exp(iy2)[0]
        eps1 = Fraction(-2 * (c1x + c1y))
        eps2 = Fraction(-2 * (c2x + c2y))
        L1 = get_L_exact(ix, iy)
        L2 = get_L_exact(ix2, iy2)

        Yh_m = Yh[m]; Wp_m = Wp[m]; Wh_m = Wh[m]
        Yh00 = [[Yh_m[i][j] for j in range(p)] for i in range(p)]
        Yh01 = [[Yh_m[i][p+j] for j in range(p)] for i in range(p)]
        Yh11 = [[Yh_m[p+i][p+j] for j in range(p)] for i in range(p)]
        Wp00 = [[Wp_m[i][j] for j in range(pK)] for i in range(pK)]
        Wp01 = [[Wp_m[i][pK+j] for j in range(pK)] for i in range(pK)]
        Wp10 = [[Wp_m[pK+i][j] for j in range(pK)] for i in range(pK)]
        Wp11 = [[Wp_m[pK+i][pK+j] for j in range(pK)] for i in range(pK)]
        Wh00 = [[Wh_m[i][j] for j in range(pK)] for i in range(pK)]
        Wh01 = [[Wh_m[i][pK+j] for j in range(pK)] for i in range(pK)]
        Wh10 = [[Wh_m[pK+i][j] for j in range(pK)] for i in range(pK)]
        Wh11 = [[Wh_m[pK+i][pK+j] for j in range(pK)] for i in range(pK)]

        def build_rest_G0(Yh_blk, eps_v, kx_i, ky_i, Wp_blk, Wh_blk, L_blk):
            R = [[(Fraction(0), Fraction(0)) for _ in range(p)] for _ in range(p)]
            for i in range(p):
                for j in range(p):
                    R[i][j] = csub(R[i][j], Yh_blk[j][i])
            R[0][0] = csub(R[0][0], (beta * eps_v / 8, Fraction(0)))
            R[0][1] = csub(R[0][1], (beta * U / 32, Fraction(0)))
            R[1][0] = csub(R[1][0], (beta * U / 32, Fraction(0)))
            for ir, r in enumerate(prod_r_list):
                er, ei = gi_exp(kx_i*r[0] + ky_i*r[1])
                ph = (Fraction(er, 16), Fraction(ei, 16))
                for i in range(p):
                    for j in range(p):
                        R[i][j] = cadd(R[i][j], cmul(ph, Lam0[ir][i][j]))
            t1 = matmul_c(matmul_c(P_sub_T, Wp_blk), conj_mat(L_blk))
            t2 = matmul_c(matmul_c(trans_mat(L_blk), trans_mat(Wh_blk)), P_sub)
            for i in range(p):
                for j in range(p):
                    R[i][j] = cadd(R[i][j], cadd(t1[i][j], t2[i][j]))
            return R

        rest1 = build_rest_G0(Yh00, eps1, ix, iy, Wp00, Wh00, L1)
        rest2 = build_rest_G0(Yh11, eps2, ix2, iy2, Wp11, Wh11, L2)
        rest1_H = herm_mat(rest1); rest2_H = herm_mat(rest2)
        Yp00 = [[(-Fraction(1,2)*(rest1[i][j][0] + rest1_H[i][j][0]),
                  -Fraction(1,2)*(rest1[i][j][1] + rest1_H[i][j][1])) for j in range(p)] for i in range(p)]
        Yp11 = [[(-Fraction(1,2)*(rest2[i][j][0] + rest2_H[i][j][0]),
                  -Fraction(1,2)*(rest2[i][j][1] + rest2_H[i][j][1])) for j in range(p)] for i in range(p)]

        restq = [[(Fraction(0), Fraction(0)) for _ in range(p)] for _ in range(p)]
        for i in range(p):
            for j in range(p):
                c_yh = cconj(Yh01[i][j])
                restq[i][j] = csub(restq[i][j], (2*c_yh[0], 2*c_yh[1]))
        for ir, r in enumerate(prod_r_list):
            er2, ei2 = gi_exp(ix2*r[0] + iy2*r[1])
            er1, ei1 = gi_exp(-(ix*r[0] + iy*r[1]))
            ph2 = (Fraction(er2, 16), Fraction(ei2, 16))
            ph1 = (Fraction(er1, 16), Fraction(ei1, 16))
            Lq_H = herm_mat(Lamq[ir])
            for i in range(p):
                for j in range(p):
                    restq[i][j] = cadd(restq[i][j], cadd(cmul(ph2, Lamq[ir][i][j]), cmul(ph1, Lq_H[i][j])))
        q1 = matmul_c(matmul_c(P_sub_T, Wp01), conj_mat(L2))
        q2 = matmul_c(matmul_c(trans_mat(L1), herm_mat(Wp10)), P_sub)
        q3 = matmul_c(matmul_c(P_sub_T, conj_mat(Wh01)), conj_mat(L2))
        q4 = matmul_c(matmul_c(trans_mat(L1), trans_mat(Wh10)), P_sub)
        for i in range(p):
            for j in range(p):
                restq[i][j] = cadd(restq[i][j], cadd(cadd(q1[i][j], q2[i][j]), cadd(q3[i][j], q4[i][j])))
        Yp01 = [[(-restq[i][j][0]/2, -restq[i][j][1]/2) for j in range(p)] for i in range(p)]

        Yp_m = [[(Fraction(0), Fraction(0)) for _ in range(2*p)] for _ in range(2*p)]
        for i in range(p):
            for j in range(p):
                Yp_m[i][j] = Yp00[i][j]
                Yp_m[p+i][p+j] = Yp11[i][j]
                Yp_m[i][p+j] = Yp01[i][j]
                Yp_m[p+j][i] = cconj(Yp01[i][j])

        Wp_H = herm_mat(Wp_m); Wh_H = herm_mat(Wh_m)
        Zp_m = [[((Wp_m[i][j][0]+Wp_H[i][j][0])/2, (Wp_m[i][j][1]+Wp_H[i][j][1])/2) for j in range(2*pK)] for i in range(2*pK)]
        Zh_m = [[((Wh_m[i][j][0]+Wh_H[i][j][0])/2, (Wh_m[i][j][1]+Wh_H[i][j][1])/2) for j in range(2*pK)] for i in range(2*pK)]

        def check_H(H_c):
            R = [[H_c[i][j][0] for j in range(len(H_c))] for i in range(len(H_c))]
            I = [[H_c[i][j][1] for j in range(len(H_c))] for i in range(len(H_c))]
            return exact_ldlt_psd(herm_to_real_sym(R, I))

        def shift_Y(Y_c, Z_c, sgn_h):
            out = [row[:] for row in Y_c]
            for a in range(2*pK):
                for b in range(2*pK):
                    ia, ib = sub_idx[a], sub_idx[b]
                    out[ia][ib] = (out[ia][ib][0] + sgn_h * h_f * Z_c[a][b][0],
                                   out[ia][ib][1] + sgn_h * h_f * Z_c[a][b][1])
            return out

        for mat_c in [Zp_m, Zh_m, shift_Y(Yp_m, Zp_m, -1), shift_Y(Yp_m, Zp_m, +1),
                      shift_Y(Yh_m, Zh_m, -1), shift_Y(Yh_m, Zh_m, +1)]:
            ok_m, md = check_H(mat_c)
            min_d_all = min(min_d_all, md)
            if not ok_m:
                all_ok = False

        t_c1 = matmul_c(matmul_c(P_sub_T, Wh00), L1)
        t_c2 = matmul_c(matmul_c(P_sub_T, Wh11), L2)
        t_q1 = matmul_c(matmul_c(P_sub_T, Wh01), L2)
        t_q2 = matmul_c(matmul_c(herm_mat(L1), herm_mat(Wh10)), P_sub)
        C0_1 = [[csub(Yh00[i][j], t_c1[i][j]) for j in range(p)] for i in range(p)]
        C0_2 = [[csub(Yh11[i][j], t_c2[i][j]) for j in range(p)] for i in range(p)]
        Cq_1 = [[csub((2*Yh01[i][j][0], 2*Yh01[i][j][1]), cadd(t_q1[i][j], t_q2[i][j])) for j in range(p)] for i in range(p)]

        for a in range(p):
            for b in range(p):
                for (rx, ry), dec in anticom_M[(a, b)]:
                    c1, s1 = gi_exp(ix*rx + iy*ry)
                    c2, s2 = gi_exp(ix2*rx + iy2*ry)
                    w1 = C0_1[a][b][0] * c1 - C0_1[a][b][1] * s1
                    w2 = C0_2[a][b][0] * c2 - C0_2[a][b][1] * s2
                    wq_v = Cq_1[a][b][0] * c2 - Cq_1[a][b][1] * s2
                    add_dec_exact(res_w0, dec, w1 + w2, False)
                    add_dec_exact(res_wq, dec, wq_v, True)

    err_exact = sum(abs(x) for x in res_w0) + sum(abs(x) for x in res_wq)
    e_ub_main = E_ub_interval_exact(mu1_f, mu2_f, use_lean=False)
    e_ub_lean = E_ub_interval_exact(mu1_f, mu2_f, use_lean=True)
    b_exact = c_id0 + Fraction(7, 16) * alpha + beta * e_ub_main + err_exact
    b_lean  = c_id0 + Fraction(7, 16) * alpha + beta * e_ub_lean + err_exact
    return all_ok, b_exact, b_lean, err_exact, min_d_all

if __name__ == "__main__":
    data = build_pipi_data()
    if len(sys.argv) == 4:
        mu1_f = Fraction(sys.argv[1])
        mu2_f = Fraction(sys.argv[2])
        out_path = sys.argv[3]
        ok, cert = solve_and_certify_interval(data, mu1_f, mu2_f)
        assert ok, f"FAILED exact LDL^T on [{mu1_f}, {mu2_f}]!"
        with open(out_path, "w") as f:
            json.dump(cert, f)
