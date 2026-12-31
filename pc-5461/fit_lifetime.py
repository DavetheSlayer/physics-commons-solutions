#!/usr/bin/env python3
"""Lifetime of the transient pairing excess.
For each run, take the d<=1 connected excess C1(t) (also C0), subtract the alpha=0 reference? No:
we fit C(t) for t >= t_peak to  B + A exp(-t/tau)  (B = finite-size residual), with jackknife errors
by refitting each leave-one-out estimate. Also report t_half: first time C(t)-B falls to half of
C(t_peak)-B."""
import numpy as np, sys, glob, re
from scipy.optimize import curve_fit
sys.path.insert(0, '.'); import ladder

def fit(t, c, tmin):
    m = t >= tmin
    f = lambda t, A, tau, B: B + A * np.exp(-t / tau)
    p0 = [max(c[m][0] - c[m][-1], 1e-3), 10.0, c[m][-1]]
    try:
        p, _ = curve_fit(f, t[m], c[m], p0=p0, bounds=([0, 0.05, -1], [1, 1e4, 1]), maxfev=20000)
    except Exception:
        p = [np.nan] * 3
    return p

def analyze(fn, key='C1'):
    z = np.load(fn); t = z['times']; num = z['num']; den = z['den']; R = len(den)
    full, _ = ladder.observables(num, den, dmax=1)
    c = full[key]
    kp = int(np.argmax(np.where(t <= 6, c, -1)))   # early peak (t<=6)
    tmin = t[kp]
    p = fit(t, c, tmin)
    taus = []
    for r in range(R):
        fr, _ = ladder.observables(num.sum(3, keepdims=True) - num[..., r:r+1], np.array([den.sum() - den[r]]), dmax=1)
        taus.append(fit(t, fr[key], tmin)[1])
    taus = np.array(taus)
    etau = np.sqrt((R - 1) / R * ((taus - taus.mean()) ** 2).sum()) if R > 1 else np.nan
    return dict(L=int(z['L']), J=float(z['J']), alpha=float(z['alpha']), tpeak=tmin, Cpeak=c[kp], A=p[0], tau=p[1], etau=etau, B=p[2], Cend=c[-1], tend=t[-1])

if __name__ == '__main__':
    key = sys.argv[1]
    rows = [analyze(f, key) for f in sys.argv[2:]]
    rows.sort(key=lambda r: (r['J'], r['L'], r['alpha']))
    print(f"key={key}")
    print(" L   J    alpha  tpeak  Cpeak    tau     +-      B(res)   C(tend)  tend  alphaJ*tau")
    for r in rows:
        print(f"{r['L']:2d} {r['J']:4.1f} {r['alpha']:6.3f} {r['tpeak']:5.1f} {r['Cpeak']:.4f} {r['tau']:8.2f} {r['etau']:7.2f} {r['B']:+.4f} {r['Cend']:+.4f} {r['tend']:5.0f} {r['alpha']*r['J']*r['tau']:8.2f}")
