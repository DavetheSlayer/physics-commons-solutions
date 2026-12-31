"""Exact (full-ED) product-state quench signals for PC-15429.
For each field sample: dense eigh in the zero-mag sector, select product starts nearest the
mean sector energy, compute site-averaged autocorrelation I(t) and connected NN correlation G(t),
and their exact infinite-time means (with the paired-frequency correction for the product of means).
"""
import sys, time, argparse
import numpy as np, scipy.linalg as sla
import contextlib
def threadpool_limits(n): return contextlib.nullcontext()
from common import basis, hamiltonian

ap = argparse.ArgumentParser()
ap.add_argument('--L', type=int); ap.add_argument('--W', type=float, default=0.5)
ap.add_argument('--n', type=int); ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--frac', type=float, default=0.01); ap.add_argument('--J2', type=float, default=0.0)
ap.add_argument('--threads', type=int, default=1); ap.add_argument('--out')
a = ap.parse_args()
L = a.L
times = np.concatenate([[0.0], np.logspace(np.log10(0.05), np.log10(3e4), 260)])
rng = np.random.default_rng(a.seed)
b = basis(L); D = len(b)
ns = max(1, int(round(a.frac * D)))
res = {k: [] for k in ['I','G','ZZ','PR','Ibar','Gbar','ZZbar','PRbar','PRpair','h','Edev']}
t0 = time.time()
with threadpool_limits(a.threads):
  for r in range(a.n):
    h = rng.uniform(-a.W, a.W, L)
    H, z = hamiltonian(L, h, b, a.J2)
    Hd = H.toarray(); del H
    Ediag = np.diag(Hd).copy(); Emean = Ediag.mean()
    starts = np.argsort(np.abs(Ediag - Emean), kind='stable')[:ns]
    E, V = sla.eigh(Hd, overwrite_a=True, check_finite=False); del Hd
    C = V[starts, :].T.copy()            # (D, ns) amplitudes c_a
    P = C**2                             # p_a
    zf = z.astype(np.float64); z0 = zf[starts]          # (ns, L)
    zz = zf * np.roll(zf, -1, axis=1)                   # Z_i Z_{i+1}
    V2 = V**2
    dZ = V2.T @ zf; dZZ = V2.T @ zz                      # diagonal elements in eigenbasis (D, L)
    M = P.T @ dZ                                          # (ns, L) diagonal-ensemble <Z_i>
    Ibar = np.mean(np.sum(M * z0, axis=1)) / L
    ZZbar = np.mean((P.T @ dZZ).sum(1)) / L
    # paired term  sum_{a!=b} p_a p_b (Z_i)_ab (Z_{i+1})_ab  summed over i, per start
    pair = np.zeros(ns)
    blk = max(16, int(6e7 // (8 * L * D)))
    for s0 in range(0, D, blk):
        sl = slice(s0, min(D, s0 + blk))
        Zb = np.einsum('ni,na,nb->iab', zf, V[:, sl], V, optimize=True) if False else None
        Zs = [ (zf[:, i:i+1] * V[:, sl]).T @ V for i in range(L) ]   # each (blk, D)
        for i in range(L):
            X = Zs[i] * Zs[(i+1) % L]
            pair += np.sum((X @ P) * P[sl, :], axis=0)
        del Zs
    pair -= np.einsum('as,ai,ai->s', P**2, dZ, np.roll(dZ, -1, axis=1))  # remove a=b
    PRbar_vec = (M * np.roll(M, -1, axis=1)).sum(1) + pair
    PRbar = PRbar_vec.mean() / L
    PRpair = pair.mean() / L
    # time evolution
    It = np.zeros(len(times)); ZZt = np.zeros(len(times)); PRt = np.zeros(len(times))
    tch = max(1, int(2.5e7 // (16 * D * ns)))
    for t0i in range(0, len(times), tch):
        tt = times[t0i:t0i+tch]
        ph = np.exp(-1j * np.outer(E, tt))           # (D, nt)
        A = (C[:, :, None] * ph[:, None, :]).reshape(D, -1)
        psi = V @ A.real + 1j * (V @ A.imag)
        pr = (psi.real**2 + psi.imag**2)             # (D, ns*nt)
        Zm = (pr.T @ zf).reshape(ns, len(tt), L)
        ZZm = (pr.T @ zz).reshape(ns, len(tt), L)
        It[t0i:t0i+tch] = np.einsum('sti,si->t', Zm, z0) / (L * ns)
        ZZt[t0i:t0i+tch] = ZZm.sum(2).mean(0) / L
        PRt[t0i:t0i+tch] = (Zm * np.roll(Zm, -1, axis=2)).sum(2).mean(0) / L
    for k, v in [('I', It), ('ZZ', ZZt), ('PR', PRt), ('G', ZZt - PRt), ('Ibar', Ibar), ('ZZbar', ZZbar),
                 ('PRbar', PRbar), ('Gbar', ZZbar - PRbar), ('PRpair', PRpair), ('h', h),
                 ('Edev', np.abs(Ediag[starts] - Emean).max())]:
        res[k].append(v)
    if (r + 1) % 2 == 0 or r == a.n - 1:
        np.savez(a.out, times=times, L=L, W=a.W, J2=a.J2, frac=a.frac, ns=ns, **{k: np.array(v) for k, v in res.items()})
    print(f'L={L} r={r+1}/{a.n} t={time.time()-t0:.0f}s', flush=True)
