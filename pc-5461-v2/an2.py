#!/usr/bin/env python3
"""v2 analysis helpers: load runs (v1 data/ + v2/data/), merge seed duplicates with identical time grids,
compute C1(t), the exchange-induced decay D(t) = C1_alpha(t) / C1_0(t) (same L, J), and lifetimes."""
import numpy as np, glob, re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', 'pc-5461')
sys.path.insert(0, ROOT); import ladder
PAT = re.compile(r'L(\d+)_J([\d.]+)_a([\d.]+)_R(\d+)_T(\d+)(?:_s(\d+))?\.npz$')
def index():
    runs = {}
    for f in glob.glob(f'{ROOT}/data/L*.npz') + glob.glob(f'{HERE}/data/L*.npz'):
        m = PAT.search(f)
        if not m: continue
        L, J, a = int(m[1]), float(m[2]), float(m[3])
        runs.setdefault((L, J, a), []).append(f)
    return runs
def load(key, runs=None):
    """merge all files for key sharing the time grid of the longest run"""
    runs = runs or index(); fs = runs.get(key)
    if not fs: return None
    zs = [np.load(f) for f in fs]
    best = max(zs, key=lambda z: z['times'][-1])
    same = [z for z in zs if len(z['times']) == len(best['times']) and np.allclose(z['times'], best['times'])]
    num = np.concatenate([z['num'] for z in same], axis=3); den = np.concatenate([z['den'] for z in same])
    return best['times'], num, den
def obs(key, runs=None, keys=('C1',)):
    d = load(key, runs)
    if d is None: return None
    t, num, den = d
    full, err = ladder.observables(num, den, dmax=1)
    return t, full, err, len(den)
def thalf(t, c):
    kp = int(np.argmax(c)); h = c[kp] / 2
    for k in range(kp + 1, len(t)):
        if c[k] < h: return t[kp], c[kp], t[k-1] + (h - c[k-1]) * (t[k] - t[k-1]) / (c[k] - c[k-1])
    return t[kp], c[kp], np.nan
def Dcurve(L, J, a, runs=None):
    A = obs((L, J, a), runs); Z = obs((L, J, 0.0), runs)
    if A is None or Z is None: return None
    t = A[0]; z = np.interp(t, Z[0], Z[1]['C1'], right=np.nan)
    return t, A[1]['C1'] / z, A[1]['C1'], z
def tD(t, D, level=0.5, tmin=1.0):
    for k in range(1, len(t)):
        if t[k] >= tmin and D[k] < level and D[k-1] >= level:
            return t[k-1] + (level - D[k-1]) * (t[k] - t[k-1]) / (D[k] - D[k-1])
    return np.nan
