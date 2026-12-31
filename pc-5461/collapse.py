#!/usr/bin/env python3
"""Scaling-collapse test: C_d(t) and ratio_d(t) vs the scaled time u = alpha*J*t."""
import numpy as np, sys
sys.path.insert(0, '.'); import ladder
key = sys.argv[1]; us = [float(x) for x in sys.argv[2].split(',')]
print(f"{key} at u=alpha*J*t:", us)
for f in sys.argv[3:]:
    z = np.load(f); t = z['times']
    full, err = ladder.observables(z['num'], z['den'], dmax=1)
    aJ = float(z['alpha']) * float(z['J'])
    vals = []
    for u in us:
        tt = u / aJ
        vals.append(np.interp(tt, t, full[key]) if tt <= t[-1] else np.nan)
    e = np.nanmax(err.get(key, np.zeros_like(t)))
    print(f"L={int(z['L'])} J={float(z['J'])} a={float(z['alpha'])}: " + " ".join(f"{v:+.4f}" for v in vals) + f"  (max err {e:.4f})")
