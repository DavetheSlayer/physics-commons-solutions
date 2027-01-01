"""Exchange-induced lifetime at several D levels, and stretched-exponential fit of D(t)=exp(-(t/tau)^beta)."""
import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from an2 import *
runs = index()
def tlev(t, D, lev):
    # last downward crossing of lev (robust to early non-monotonic dips)
    k = np.where((D[:-1] >= lev) & (D[1:] < lev))[0]
    if len(k) == 0: return np.nan
    k = k[-1]; return t[k] + (lev - D[k]) * (t[k+1] - t[k]) / (D[k+1] - D[k])
if __name__ != '__main__': mode = None
else: mode = sys.argv[1]
if mode is None: pass
elif mode == 'J':
    a = float(sys.argv[2])
    for L in (6, 7, 8, 9):
        for J in (3., 4., 5., 6., 8.):
            d = Dcurve(L, J, a, runs)
            if d is None: continue
            t, D, c, z = d
            print(f"L{L} J{J:g} a{a}: t(D=.5)={tlev(t,D,.5):6.2f} t(.35)={tlev(t,D,.35):6.2f} t(.25)={tlev(t,D,.25):6.2f}  D(16)={np.interp(16,t,D):.3f} D(40)={np.interp(40,t,D,right=np.nan):.3f}")
else:
    J = 5.0
    for a in (0.05, 0.1, 0.2, 0.3, 0.4):
        for L in (6, 7, 8, 9, 10):
            d = Dcurve(L, J, a, runs)
            if d is None: continue
            t, D, c, z = d
            tmax = float(sys.argv[2]) / a  # fit window in alpha*t
            m = (t >= 2) & (t <= tmax) & np.isfinite(D) & (D > 0.02) & (D < 0.95)
            if m.sum() < 5: continue
            x = np.log(t[m]); y = np.log(-np.log(D[m]))
            b, c0 = np.polyfit(x, y, 1); tau = np.exp(-c0 / b)
            res = np.std(y - (b * x + c0))
            ge = np.polyfit(t[m], np.log(D[m]), 1)[0]; pe = np.polyfit(np.log(t[m]), np.log(D[m]), 1)[0]
            re = np.std(np.log(D[m]) - np.polyval(np.polyfit(t[m], np.log(D[m]), 1), t[m]))
            rp = np.std(np.log(D[m]) - np.polyval(np.polyfit(np.log(t[m]), np.log(D[m]), 1), np.log(t[m])))
            print(f"a{a} L{L}: t(.5)={tlev(t,D,.5):6.2f} a*t={a*tlev(t,D,.5):.3f} a^2*t={a*a*tlev(t,D,.5):.3f} | stretched beta={b:.2f} tau={tau:.2f} a*tau={a*tau:.2f} rms(lnlnD)={res:.3f} | rms lnD: exp {re:.3f} pow {rp:.3f}")
