#!/usr/bin/env python3
"""
verify_h16_pairs.py -- PC-4354 Block H16 (part 3): absence of pair order at half filling.

Stage A  (exact, stdlib only): checks, in exact Gaussian-integer arithmetic on the full
         Fock space of random small graphs, every operator identity used in PROOF.md
         (I1)-(I4), including signs and fermionic ordering.
Stage B  (exact, stdlib only): exact rational arithmetic for the lattice constants and the
         corollary bounds (C(U) at the thresholds, monotonicity in U, U -> infinity limit).
Stage C  (numerical sanity, needs numpy/scipy; skipped if absent; NOT part of the proof):
         (C1) random instances of the general norm bound ||K_B|| <= bound(F,h,U);
         (C2) exact diagonalisation of a 2x4 Hubbard ladder checking the variational
              identity p*a_- + p'*a_+ = <K> and the resulting inequality for P.
Usage: python3 verify_h16_pairs.py [--skip-numeric]
"""
import sys, random, itertools
from fractions import Fraction as Fr

# ---------------------------------------------------------------- Gaussian integers
def gadd(a, b): return (a[0] + b[0], a[1] + b[1])
def gmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def gconj(a): return (a[0], -a[1])
ZERO = (0, 0); ONE = (1, 0)

# ---------------------------------------------------------------- sparse Fock operators
# operator = dict: column(state) -> dict(row(state) -> gaussian int)
class Fock:
    def __init__(self, nsites):
        self.n = nsites; self.nm = 2*nsites; self.dim = 1 << self.nm
    def mode(self, i, s): return 2*i + s          # s=0 up, s=1 down
    def c(self, m):
        op = {}
        for st in range(self.dim):
            if st >> m & 1:
                sgn = -1 if bin(st & ((1 << m) - 1)).count('1') % 2 else 1
                op[st] = {st ^ (1 << m): (sgn, 0)}
        return op
    def cd(self, m):
        op = {}
        for st in range(self.dim):
            if not st >> m & 1:
                sgn = -1 if bin(st & ((1 << m) - 1)).count('1') % 2 else 1
                op[st] = {st | (1 << m): (sgn, 0)}
        return op
    def ident(self): return {st: {st: ONE} for st in range(self.dim)}

def mul(A, B):
    out = {}
    for col, bc in B.items():
        acc = {}
        for k, v in bc.items():
            ak = A.get(k)
            if not ak: continue
            for r, w in ak.items():
                acc[r] = gadd(acc.get(r, ZERO), gmul(w, v))
        acc = {r: x for r, x in acc.items() if x != ZERO}
        if acc: out[col] = acc
    return out
def add(*ops):
    out = {}
    for A in ops:
        for col, ac in A.items():
            d = out.setdefault(col, {})
            for r, v in ac.items(): d[r] = gadd(d.get(r, ZERO), v)
    return clean(out)
def clean(A):
    out = {}
    for col, ac in A.items():
        d = {r: v for r, v in ac.items() if v != ZERO}
        if d: out[col] = d
    return out
def scal(z, A): return clean({col: {r: gmul(z, v) for r, v in ac.items()} for col, ac in A.items()})
def neg(A): return scal((-1, 0), A)
def dag(A):
    out = {}
    for col, ac in A.items():
        for r, v in ac.items(): out.setdefault(r, {})[col] = gconj(v)
    return out
def comm(A, B): return add(mul(A, B), neg(mul(B, A)))
def equal(A, B): return add(A, neg(B)) == {}

def run_stage_A(nsites=4, trials=3, seed=20261230):
    rnd = random.Random(seed)
    fk = Fock(nsites); n = nsites
    C = {(i, s): fk.c(fk.mode(i, s)) for i in range(n) for s in (0, 1)}
    Cd = {(i, s): fk.cd(fk.mode(i, s)) for i in range(n) for s in (0, 1)}
    num = {(i, s): mul(Cd[(i, s)], C[(i, s)]) for i in range(n) for s in (0, 1)}
    I = fk.ident()
    pairop = {(i, j): mul(C[(i, 0)], C[(j, 1)]) for i in range(n) for j in range(n)}   # c_{i up} c_{j dn}
    def gi(): return (rnd.randint(-3, 3), rnd.randint(-3, 3))
    def sym(zero_diag):
        M = [[ZERO]*n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                if i == j and zero_diag: continue
                z = gi(); M[i][j] = z; M[j][i] = z
        return M
    def herm():
        M = [[ZERO]*n for _ in range(n)]
        for i in range(n):
            M[i][i] = (rnd.randint(-3, 3), 0)
            for j in range(i+1, n):
                z = gi(); M[i][j] = z; M[j][i] = gconj(z)
        return M
    def mm(X, Y): return [[ (lambda acc: acc)(sum_g([gmul(X[i][k], Y[k][j]) for k in range(n)])) for j in range(n)] for i in range(n)]
    def sum_g(lst):
        a = ZERO
        for x in lst: a = gadd(a, x)
        return a
    def madd(X, Y): return [[gadd(X[i][j], Y[i][j]) for j in range(n)] for i in range(n)]
    def mneg(X): return [[(-X[i][j][0], -X[i][j][1]) for j in range(n)] for i in range(n)]
    def mconj(X): return [[gconj(X[i][j]) for j in range(n)] for i in range(n)]
    def mdag(X): return [[gconj(X[j][i]) for j in range(n)] for i in range(n)]
    def pi(Fm):
        return add(*[scal(Fm[i][j], pairop[(i, j)]) for i in range(n) for j in range(n) if Fm[i][j] != ZERO]) if any(Fm[i][j] != ZERO for i in range(n) for j in range(n)) else {}
    def dGamma(M, s):
        terms = [scal(M[l][j], mul(Cd[(l, s)], C[(j, s)])) for l in range(n) for j in range(n) if M[l][j] != ZERO]
        return add(*terms) if terms else {}
    def vec_create(coeffs, s):   # sum_k coeffs[k] c^dag_{k s}
        terms = [scal(coeffs[k], Cd[(k, s)]) for k in range(n) if coeffs[k] != ZERO]
        return add(*terms) if terms else {}
    def vec_annih(coeffs, s):    # sum_k coeffs[k] c_{k s}
        terms = [scal(coeffs[k], C[(k, s)]) for k in range(n) if coeffs[k] != ZERO]
        return add(*terms) if terms else {}
    ok = True
    for tr in range(trials):
        # (I1)  [pi(A), pi(G)^dag] = Tr(G^dag A) - dGamma_up(G^dag A) - dGamma_dn(G^dag A), A,G symmetric
        A = sym(False); G = sym(False)
        M = mm(mdag(G), A); trM = sum_g([M[i][i] for i in range(n)])
        lhs = comm(pi(A), dag(pi(G)))
        rhs = add(scal(trM, I), neg(dGamma(M, 0)), neg(dGamma(M, 1)))
        r1 = equal(lhs, rhs); ok &= r1
        # (I2)  [T, pi(F)] = -pi(conj(h) F + F h),  T = sum_{ij s} h_ij c^dag_is c_js
        F = sym(True); h = herm()
        T = add(dGamma(h, 0), dGamma(h, 1))
        PF = pi(F)
        r2 = equal(comm(T, PF), neg(pi(madd(mm(mconj(h), F), mm(F, h))))); ok &= r2
        # (I3)  V = (1/2) sum_i (n_i - 1)^2  (U = 1):  [V, pi(F)] = pi(F) - S,
        #        S = sum_ij F_ij (n_{i dn} + n_{j up}) c_{i up} c_{j dn}
        V2 = add(*[mul(add(num[(i,0)], num[(i,1)], neg(I)), add(num[(i,0)], num[(i,1)], neg(I))) for i in range(n)])  # = 2V
        S = add(*[scal(F[i][j], mul(add(num[(i,1)], num[(j,0)]), pairop[(i, j)])) for i in range(n) for j in range(n) if F[i][j] != ZERO])
        r3 = equal(comm(V2, PF), scal((2, 0), add(PF, neg(S)))); ok &= r3
        # (I4)  [pi(F)^dag, S] = T1 + T2 + T3 + T4 (PROOF.md, Section 3)
        lhs4 = comm(dag(PF), S)
        FFd = mm(F, mdag(F)); FdF = mm(mdag(F), F)
        terms = []
        for i in range(n):
            col_i = [F[k][i] for k in range(n)]              # alpha_i = sum_k F_ki c_{k up}
            row_i = [F[i][j] for j in range(n)]              # beta_i  = sum_j F_ij c_{j dn}
            alpha_i = vec_annih(col_i, 0); beta_i = vec_annih(row_i, 1)
            # T1 = - sum_i c^dag_{i dn} alpha_i^dag c_{i up} beta_i
            terms.append(neg(mul(mul(mul(Cd[(i,1)], dag(alpha_i)), C[(i,0)]), beta_i)))
            # T2 = sum_i n_{i dn} (beta_i^dag beta_i - ||F_i.||^2) + sum_i n_{i dn} (sum_k (F F^dag)_{ik} c^dag_{k up}) c_{i up}
            nrm = sum_g([gmul(F[i][j], gconj(F[i][j])) for j in range(n)])
            terms.append(mul(num[(i,1)], add(mul(dag(beta_i), beta_i), neg(scal(nrm, I)))))
            terms.append(mul(num[(i,1)], mul(vec_create([FFd[i][k] for k in range(n)], 0), C[(i,0)])))
            # T3 = - sum_j beta_j^dag c^dag_{j up} alpha'_j c_{j dn},  alpha'_j = sum_i F_ij c_{i up}
            j = i
            beta_j = vec_annih([F[j][l] for l in range(n)], 1)
            alphap_j = vec_annih([F[k][j] for k in range(n)], 0)
            terms.append(neg(mul(mul(mul(dag(beta_j), Cd[(j,0)]), alphap_j), C[(j,1)])))
            # T4 = sum_j n_{j up} (alpha'_j^dag alpha'_j - ||F_.j||^2) + sum_j n_{j up} (sum_l (F^dag F)_{lj} c^dag_{l dn}) c_{j dn}
            nrmc = sum_g([gmul(F[k][j], gconj(F[k][j])) for k in range(n)])
            terms.append(mul(num[(j,0)], add(mul(dag(alphap_j), alphap_j), neg(scal(nrmc, I)))))
            terms.append(mul(num[(j,0)], mul(vec_create([FdF[l][j] for l in range(n)], 1), C[(j,1)])))
        r4 = equal(lhs4, add(*terms)); ok &= r4
        print("  trial %d: (I1) %s  (I2) %s  (I3) %s  (I4) %s" % (tr, r1, r2, r3, r4))
    return ok

# ---------------------------------------------------------------- Stage B: exact constants
def run_stage_B():
    ok = True
    # lattice data for nearest-neighbour bond pairs on the L x L torus (L >= 3), |w_b| <= 1, |t_ij| <= t:
    #   ||F||_2^2 <= 4 L^2, row/column 2-norms <= 2, ||F||_op <= 4, ||h||_op <= 4t
    KT = 3 * (4 * 4 + 4 * 4)          # 3(||F^dag hbar F||_1 + ||F^dag F h||_1) <= 3*2*||h||*||F||_2^2 -> coefficient of t L^2
    KV = 4 + (4 + 4 + 8) + (4 + 8 + 4)   # U [Tr F^dag F + T1 + T2a + T2b + T3 + T4b + T4a] -> coefficient of U L^2
    print("  ||K_B|| <= (%d t + %d U) L^2 ;  ||K|| = ||K_B||/(8 L^4) <= (%s t + %s U)/L^2" % (KT, KV, Fr(KT, 8), Fr(KV, 8)))
    ok &= (KT == 96 and KV == 36)
    kt, kv = Fr(KT, 8), Fr(KV, 8)
    def Cconst(U, g):          # P_L(q) <= C / L^2 with C = (kt + kv U)/(4 g) + 1/4   (t = 1)
        return (kt + kv * U) / (4 * g) + Fr(1, 4)
    inputs = [
        ("H16 #14701 (ours): all L>=4, complex |t_ij|=t", Fr(1462, 100), Fr(43, 100), Fr(48, 100)),
        ("#5875: all L>=4, complex |t_ij|=t",             Fr(147, 10),  Fr(41, 100), Fr(48, 100)),
        ("#10622 T1: even L>=4, uniform real t",           Fr(119, 10),  Fr(25, 100), Fr(463, 1000)),
        ("#10622 T3: all L>=4, uniform real t",            Fr(12),       Fr(21, 100), Fr(474, 1000)),
    ]
    cert = {"kt_coeff_t": str(kt), "kv_coeff_U": str(kv), "C_at_threshold": {}, "C_infinity": {}}
    for name, U0, a, b in inputs:
        g0 = a
        cert["C_at_threshold"][name] = str(Cconst(U0, g0)); cert["C_infinity"][name] = str(kv / (4 * b) + Fr(1, 4))
        C0 = Cconst(U0, g0)
        # monotonicity: C(U) = (kt + kv U)/(4(a + b(U-U0))) + 1/4 is non-increasing in U for U >= U0 iff
        # kv*(a - b U0) - kt*b <= 0   (derivative numerator)
        mono = kv * (a - b * U0) - kt * b <= 0
        Cinf = kv / (4 * b) + Fr(1, 4)
        ok &= mono and a > 0
        print("  %-48s U0=%-6s g(U0)=%-5s C(U0)=%s ~ %.4f ; non-increasing in U: %s ; C(inf)=%s ~ %.4f" %
              (name, float(U0), float(a), C0, float(C0), mono, Cinf, float(Cinf)))
    # sample values on a grid (exact) for the main corollary
    for U in [Fr(1462, 100), Fr(16), Fr(20), Fr(30), Fr(100)]:
        g = Fr(43, 100) + Fr(48, 100) * (U - Fr(1462, 100))
        print("    H16 input: U=%-7s  g=%-8.4f  P_L(q) <= %.4f / L^2" % (float(U), float(g), float(Cconst(U, g))))
    for U in [Fr(119, 10), Fr(12), Fr(14), Fr(20)]:
        g = Fr(25, 100) + Fr(463, 1000) * (U - Fr(119, 10))
        print("    #10622 T1 input (even L): U=%-6s g=%-7.4f P_L(q) <= %.4f / L^2" % (float(U), float(g), float(Cconst(U, g))))
    import json, os
    cpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_h16_pairs.json")
    if "--write-cert" in sys.argv:
        json.dump(cert, open(cpath, "w"), indent=1); print("  wrote", cpath)
    elif os.path.exists(cpath):
        same = json.load(open(cpath)) == cert
        print("  certificate cert_h16_pairs.json matches exact recomputation:", same); ok &= same
    else:
        print("  cert_h16_pairs.json not found"); ok = False
    return ok

# ---------------------------------------------------------------- Stage C: numerical sanity
def run_stage_C():
    try:
        import numpy as np
        import scipy.sparse as sp
        import scipy.sparse.linalg as spla
    except Exception as e:
        print("  numpy/scipy unavailable -> Stage C skipped (%s)" % e); return True
    rng = np.random.default_rng(7)
    ok = True
    def build_ops(n):
        nm = 2*n; dim = 1 << nm
        states = np.arange(dim)
        cs = {}
        for m in range(nm):
            occ = (states >> m) & 1
            par = np.array([bin(s & ((1 << m) - 1)).count('1') & 1 for s in range(dim)])
            sgn = np.where(par == 1, -1.0, 1.0)
            rows = states[occ == 1] ^ (1 << m); cols = states[occ == 1]
            cs[m] = sp.csr_matrix((sgn[occ == 1], (rows, cols)), shape=(dim, dim)).astype(complex)
        return cs, dim
    # (C1) random instances of the general norm bound
    n = 4
    cs, dim = build_ops(n)
    c = lambda i, s: cs[2*i+s]
    I = sp.identity(dim, dtype=complex, format='csr')
    nop = lambda i, s: c(i, s).getH() @ c(i, s)
    worst = 0.0
    for trial in range(6):
        F = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); F = F + F.T; np.fill_diagonal(F, 0)
        h = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); h = h + h.conj().T
        U = float(rng.uniform(0, 20))
        B = sum(F[i, j] * (c(i, 0) @ c(j, 1)) for i in range(n) for j in range(n) if i != j)
        T = sum(h[i, j] * (c(i, s).getH() @ c(j, s)) for i in range(n) for j in range(n) for s in (0, 1))
        V = 0.5*U*sum((nop(i, 0) + nop(i, 1) - I) @ (nop(i, 0) + nop(i, 1) - I) for i in range(n))
        H = T + V
        HB = H @ B - B @ H
        K = B.getH() @ HB - HB @ B.getH()
        Kn = np.linalg.norm(K.toarray(), 2)
        tn = lambda X: np.linalg.svd(X, compute_uv=False).sum()
        rown = np.linalg.norm(F, axis=1); coln = np.linalg.norm(F, axis=0)
        FFd = F @ F.conj().T; FdF = F.conj().T @ F
        bound = 3*tn(F.conj().T @ (h.conj() @ F + F @ h)) + U*(np.trace(FdF).real + (rown*coln).sum() + (rown**2).sum()
                 + np.linalg.norm(FFd, axis=1).sum() + (rown*coln).sum() + (coln**2).sum() + np.linalg.norm(FdF, axis=0).sum())
        worst = max(worst, Kn/bound)
        ok &= Kn <= bound*(1+1e-9)
    print("  (C1) random F,h,U on 4 sites: max ||K_B||/bound = %.4f (must be <= 1)" % worst)
    # (C2) 2x4 ladder (periodic along length 4, open rungs), U = 8, d-wave bond signs, q = 0
    Lx, Ly = 4, 2; n = Lx*Ly
    cs, dim = build_ops(n)
    c = lambda i, s: cs[2*i+s]
    I = sp.identity(dim, dtype=complex, format='csr')
    site = lambda x, y: x + Lx*y
    bonds = [(site(x, y), site((x+1) % Lx, y), 1.0) for x in range(Lx) for y in range(Ly)] + \
            [(site(x, 0), site(x, 1), -1.0) for x in range(Lx)]
    U = 8.0
    T = sp.csr_matrix((dim, dim), dtype=complex)
    for (i, j, _) in bonds:
        for s in (0, 1):
            T = T - (c(i, s).getH() @ c(j, s) + c(j, s).getH() @ c(i, s))
    nop = lambda i, s: c(i, s).getH() @ c(i, s)
    V = 0.5*U*sum((nop(i, 0) + nop(i, 1) - I) @ (nop(i, 0) + nop(i, 1) - I) for i in range(n))
    H = (T + V).tocsr()
    B = sum(w*(c(i, 0) @ c(j, 1) + c(j, 0) @ c(i, 1)) for (i, j, w) in bonds)
    D = B / (2*np.sqrt(2)*n)       # normalisation as on the torus with L^2 -> number of sites
    states = np.arange(dim)
    Q = np.array([bin(s).count('1') for s in states]) - n
    def ground(q):
        idx = np.where(Q == q)[0]
        Hq = H[idx][:, idx]
        w, v = spla.eigsh(Hq, k=1, which='SA')
        psi = np.zeros(dim, dtype=complex); psi[idx] = v[:, 0]
        return w[0], psi
    E0, psi = ground(0); Em2, _ = ground(-2); Ep2, _ = ground(2)
    Dpsi = D @ psi; Ddpsi = D.getH() @ psi
    p = np.vdot(Dpsi, Dpsi).real; pp = np.vdot(Ddpsi, Ddpsi).real
    HD = H @ D - D @ H
    K = D.getH() @ HD - HD @ D.getH()
    Kexp = np.vdot(psi, K @ psi)
    am, ap = Em2 - E0, Ep2 - E0
    lhs = p*am + pp*ap
    ident = np.vdot(Dpsi, H @ Dpsi).real + np.vdot(Ddpsi, H @ Ddpsi).real - E0*(p + pp)
    print("  (C2) 2x4 ladder U=8: E(0)=%.8f  E(-2)-E(0)=%.6f  E(2)-E(0)=%.6f" % (E0, am, ap))
    print("       p=<D^+D>=%.6e  p'=<DD^+>=%.6e" % (p, pp))
    print("       identity <K> = <D^+ H D> + <D H D^+> - E(0)(p+p'):  %.10f vs %.10f (imag <K> = %.1e)" % (Kexp.real, ident, Kexp.imag))
    print("       variational inequality p*a_- + p'*a_+ <= <K>:       %.8f <= %.8f" % (lhs, Kexp.real))
    print("       resulting bound p <= <K>/(2*min a) - <C>/2:         %.6e <= %.6e" % (p, Kexp.real/(2*min(am, ap)) - (pp - p)/2))
    ok &= abs(ident - Kexp.real) < 1e-9 and abs(Kexp.imag) < 1e-9 and lhs <= Kexp.real + 1e-12 \
          and p <= Kexp.real/(2*min(am, ap)) - (pp - p)/2 + 1e-12
    return ok

if __name__ == "__main__":
    print("Stage A: exact operator identities (Gaussian integers, full Fock space, 4 sites)")
    A = run_stage_A()
    print("Stage A:", "PASS" if A else "FAIL")
    print("Stage B: exact constants (Fractions)")
    Bk = run_stage_B()
    print("Stage B:", "PASS" if Bk else "FAIL")
    Ck = True
    if "--skip-numeric" not in sys.argv:
        print("Stage C: numerical sanity checks (not part of the proof)")
        Ck = run_stage_C()
        print("Stage C:", "PASS" if Ck else "FAIL")
    allok = A and Bk and Ck
    print("ALL CHECKS PASSED" if allok else "SOME CHECK FAILED")
    sys.exit(0 if allok else 1)
