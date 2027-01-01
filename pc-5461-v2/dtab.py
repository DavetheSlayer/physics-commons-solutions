import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from an2 import *
runs = index(); J = float(sys.argv[1]); a = float(sys.argv[2]); ts = [float(x) for x in sys.argv[3].split(',')]
print(f"D(t)=C1_a/C1_0  J={J} a={a}  t=", ts)
for L in sorted({k[0] for k in runs if k[1] == J and k[2] == a}):
    d = Dcurve(L, J, a, runs)
    if d is None: print(L, 'no alpha=0 ref'); continue
    t, D, c, z = d
    print(f"L={L:2d} D: " + " ".join(f"{np.interp(x, t, D, right=np.nan):.3f}" for x in ts))
    print(f"     C1: " + " ".join(f"{np.interp(x, t, c, right=np.nan):.4f}" for x in ts))
