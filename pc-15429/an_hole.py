"""Decompose the averaged product-state signals as hydrodynamic tail + RMT correlation hole:
   dI(t) = I(t)-Ibar ~ A exp(-t/tau) - h0 * b(t/tH),  b = GOE two-level form-factor complement.
tH = 2*pi*rho(E_mid) with Gaussian DOS from the exact sector moments of H (averaged over a few samples)."""
import numpy as np, sys, glob
from scipy.optimize import least_squares
from common import basis, hamiltonian
from analyze import tI, tG
def bgoe(x):
    x = np.asarray(x, float); out = np.empty_like(x)
    m = x <= 1; xm = x[m]; out[m] = 1 - 2*xm + xm*np.log1p(2*xm)
    xp = x[~m]; out[~m] = -1 + xp*np.log((2*xp+1)/(2*xp-1))
    return out
def tH_of(L, W, nsamp=5):
    b = basis(L); rng = np.random.default_rng(1); v = []
    for _ in range(nsamp):
        h = rng.uniform(-W, W, L); H, z = hamiltonian(L, h, b)
        D = H.shape[0]; m1 = H.diagonal().sum()/D; m2 = (H.multiply(H)).sum()/D
        v.append(np.sqrt(m2 - m1**2))
    sig = np.mean(v); D = len(b)
    return 2*np.pi*D/(np.sqrt(2*np.pi)*sig), sig
def load(files):
    zs = [np.load(f) for f in files]; z0 = zs[0]
    cat = lambda k: np.concatenate([z[k] for z in zs])
    return dict(t=z0['times'], L=int(z0['L']), W=float(z0['W']), I=cat('I'), G=cat('G'), Ib=cat('Ibar'), Gb=cat('Gbar'))
def fit(t, y, se, tstart, tH, sign):
    m = (t >= tstart) & (t <= 3*tH)
    def res(p):
        A, ltau, h0 = p
        return (sign*(A*np.exp(-t[m]/np.exp(ltau))) - sign*h0*bgoe(t[m]/tH) - y[m]) / se[m]
    r = least_squares(res, [0.1, np.log(5.0), 1e-3])
    J = r.jac; cov = np.linalg.pinv(J.T @ J) * max(1, (r.fun**2).sum()/(m.sum()-3))
    return r.x, np.sqrt(np.diag(cov)), (r.fun**2).sum()/(m.sum()-3)
if __name__ == '__main__':
    groups = {}
    for f in sys.argv[1:]:
        z = np.load(f); groups.setdefault((float(z['W']), int(z['L'])), []).append(f)
    for (W, L), files in sorted(groups.items()):
        d = load(files); t = d['t']; n = len(d['I'])
        tH, sig = tH_of(L, W)
        dI = d['I'].mean(0) - d['Ib'].mean(); seI = (d['I'] - d['Ib'][:, None]).std(0)/np.sqrt(n) + 1e-7
        dG = d['G'].mean(0) - d['Gb'].mean(); seG = (d['G'] - d['Gb'][:, None]).std(0)/np.sqrt(n) + 1e-7
        ti = tI(t, d['I'].mean(0), d['Ib'].mean()); ge, gr = tG(t, d['G'].mean(0), d['Gb'].mean())
        (A, lt, h0), (sA, slt, sh0), chi = fit(t, dI, seI, 0.5*ti, tH, +1)
        tau = np.exp(lt); tpred = tau*np.log(A/h0) if h0 > 0 else np.inf
        (AG, ltG, hG), (sAG, sltG, shG), chiG = fit(t, dG, seG, 0.5*gr, tH, -1)
        tauG = np.exp(ltG); tpG = tauG*np.log(AG/hG) if hG > 0 else np.inf
        print(f'W={W} L={L} n={n} tH={tH:.0f} | I: t*={ti:.3f} fit A={A:.3g} tau={tau:.3f}+-{tau*slt:.3f} h0={h0:.3g}+-{sh0:.2g} pred={tpred:.3f} chi2={chi:.2f}'
              f' | G: t*ret={gr:.3f} A={AG:.3g} tau={tauG:.3f}+-{tauG*sltG:.3f} h={hG:.3g}+-{shG:.2g} pred={tpG:.3f} chi2={chiG:.2f}')
