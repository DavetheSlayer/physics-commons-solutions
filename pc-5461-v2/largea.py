"""Large-alpha check for the #16987 review: C1 peak, half-life, late-time mean C1 (t>=40), t_D, for alpha>=0.9."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from an2 import *
from levels import tlev
runs = index()
for a in (0.9, 1.0, 1.1, 1.5, 2.0, 3.0):
    for L in (6, 7, 8):
        o = obs((L, 5.0, a), runs)
        if o is None: continue
        t, full, err, n = o; c = full['C1']
        m10 = t <= 10; tp, cp, th = thalf(t[m10 | (t > 10)], np.where(t > 10, np.minimum(c, c[m10].max()), c))  # early peak (t<=10)
        late = c[t >= 40].mean(); lerr = err['C1'][t >= 40].mean() if err is not None and 'C1' in err else np.nan
        d = Dcurve(L, 5.0, a, runs); td = tlev(d[0], d[1], .5) if d else np.nan
        mn = c[t > tp].min(); tmn = t[t > tp][np.argmin(c[t > tp])]
        print(f"a{a} L{L} n{n}: peak {cp:.4f}@{tp:.1f}  t_half {th:6.2f}  min after peak {mn:.4f}@{tmn:.0f}  late<C1>(t>=40) {late:.4f}+-{lerr:.4f}  t_D {td:6.2f}  tend {t[-1]:.0f}")
