"""Final tables for PC-15429: crossings, energy/spin clocks, ratios with bootstrap (independent resampling
of ED field samples and typicality field samples), and tail+hole decomposition."""
import numpy as np, glob, sys
from analyze import tI, tG
from an_typ import tcross
import os
DATA = os.environ.get("DATA", "data") + "/"
rng = np.random.default_rng(2027)
def edload(pat):
    fs = sorted(glob.glob(pat)); zs = [np.load(f) for f in fs]
    c = lambda k: np.concatenate([z[k] for z in zs])
    return zs[0]['times'], c('I'), c('G'), c('Ibar'), c('Gbar')
def clocks(t, X, k):
    return tcross(t, X[k].mean(0), np.exp(-1))
NB = 400
for W, pre_ed, pre_ty in [(0.5, 'ed_L', 'typ_L'), (1.0, 'edW1_L', 'typW1_L')]:
    print(f'\n=== W = {W} ===')
    print(' L | nED | t_I [10,90] | t_C,early | t_C,return [10,90] | nTyp | tau_E [10,90] | tau_S [10,90] | tau_S/tau_E | t_I/tau_E [10,90] | t_C/tau_E [10,90] | D_E=L^2/(4pi^2 tau_E) | D_S')
    for L in [6, 8, 10, 12, 14, 16, 18, 20]:
        edf = glob.glob(DATA+f'{pre_ed}{L}.npz') + glob.glob(DATA+f'{pre_ed}{L}_s*.npz')
        tyf = glob.glob(DATA+f'{pre_ty}{L}.npz')
        if not tyf: continue
        zt = np.load(tyf[0]); tt = zt['times']; AE = zt['AE']; AS = zt['AS']; nT = len(AE)
        tE = clocks(tt, AE, slice(None)); tS = clocks(tt, AS, slice(None))
        bE = []; bS = []
        for _ in range(NB):
            k = rng.integers(0, nT, nT); bE.append(clocks(tt, AE, k)); bS.append(clocks(tt, AS, k))
        bE = np.array(bE); bS = np.array(bS)
        DE = L**2/(4*np.pi**2*tE); DS = L**2/(4*np.pi**2*tS)
        if not edf:
            print(f'{L:2d} |  -  |  -  |  -  |  -  | {nT} | {tE:.3f} [{np.nanpercentile(bE,10):.3f},{np.nanpercentile(bE,90):.3f}] | {tS:.3f} [{np.nanpercentile(bS,10):.3f},{np.nanpercentile(bS,90):.3f}] | {tS/tE:.3f} | - | - | {DE:.3f} | {DS:.3f}')
            continue
        t, I, G, Ib, Gb = edload(DATA+f'{pre_ed}{L}.npz') if glob.glob(DATA+f'{pre_ed}{L}.npz') else edload(DATA+f'{pre_ed}{L}_s*.npz')
        n = len(I)
        ti = tI(t, I.mean(0), Ib.mean()); ge, gr = tG(t, G.mean(0), Gb.mean())
        bi = []; bg = []
        for _ in range(NB):
            k = rng.integers(0, n, n); bi.append(tI(t, I[k].mean(0), Ib[k].mean())); bg.append(tG(t, G[k].mean(0), Gb[k].mean())[1])
        bi = np.array(bi); bg = np.array(bg)
        q = lambda x: (np.nanpercentile(x, 10), np.nanpercentile(x, 90))
        print(f'{L:2d} | {n} | {ti:.3f} [{q(bi)[0]:.3f},{q(bi)[1]:.3f}] | {ge:.3f} | {gr:.3f} [{q(bg)[0]:.3f},{q(bg)[1]:.3f}] | {nT} | {tE:.3f} [{q(bE)[0]:.3f},{q(bE)[1]:.3f}] | {tS:.3f} [{q(bS)[0]:.3f},{q(bS)[1]:.3f}] | {tS/tE:.3f} | {ti/tE:.2f} [{q(bi/bE)[0]:.2f},{q(bi/bE)[1]:.2f}] | {gr/tE:.2f} [{q(bg/bE)[0]:.2f},{q(bg/bE)[1]:.2f}] | {DE:.3f} | {DS:.3f}')
