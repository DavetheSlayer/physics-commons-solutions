#!/usr/bin/env python3
import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from an2 import *
runs = index()
J = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
print(f"J={J}:  L alpha  nvec  tpeak  C1peak  t_half(C1)  alpha*t_half  t_D(0.5)  alpha*t_D  C1(tend)  tend")
for a in sorted({k[2] for k in runs if k[1] == J and k[2] > 0}):
    for L in sorted({k[0] for k in runs if k[1] == J and k[2] == a}):
        o = obs((L, J, a), runs); t, full, err, n = o
        tp, cp, th = thalf(t, full['C1'])
        d = Dcurve(L, J, a, runs); td = tD(d[0], d[1]) if d else np.nan
        print(f"      {L:2d} {a:6.4f} {n:3d} {tp:6.1f} {cp:.4f} {th:9.2f} {a*th:9.3f} {td:9.2f} {a*td:9.3f} {full['C1'][-1]:+.4f} {t[-1]:5.0f}")
