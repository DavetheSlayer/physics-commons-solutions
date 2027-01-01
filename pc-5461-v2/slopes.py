"""Local decay diagnostics of D(t) = C1_alpha/C1_0 (same L): power-law exponent p_eff = -dlnD/dlnt and
exponential rate g_eff = -dlnD/dt on windows [t_i, t_{i+1}]. Pure exponential -> g_eff constant; pure
power law -> p_eff constant."""
import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from an2 import *
runs = index(); J = float(sys.argv[1]); a = float(sys.argv[2]); ts = [float(x) for x in sys.argv[3].split(',')]
print(f"J={J} a={a} windows {ts}")
for L in sorted({k[0] for k in runs if k[1] == J and k[2] == a}):
    d = Dcurve(L, J, a, runs)
    if d is None: continue
    t, D, c, z = d
    # smooth: average D over +-10% window in log t to suppress typicality noise
    def Ds(x):
        m = (t >= 0.9 * x) & (t <= 1.1 * x)
        return np.mean(D[m]) if m.sum() else np.interp(x, t, D, right=np.nan)
    v = [Ds(x) for x in ts]
    p = [-(np.log(v[i+1]) - np.log(v[i])) / (np.log(ts[i+1]) - np.log(ts[i])) for i in range(len(ts)-1)]
    g = [-(np.log(v[i+1]) - np.log(v[i])) / (ts[i+1] - ts[i]) for i in range(len(ts)-1)]
    print(f"L={L:2d} D " + " ".join(f"{x:.3f}" for x in v))
    print(f"   p_eff " + " ".join(f"{x:5.2f}" for x in p))
    print(f"   g_eff " + " ".join(f"{x:5.3f}" for x in g))
