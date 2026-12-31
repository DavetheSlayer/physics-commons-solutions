#!/usr/bin/env python3
"""Model-independent lifetime: t_peak = argmax of C_d(t); t_half = first time after the peak at which
C_d falls below C_d(t_peak)/2 (linear interpolation). Jackknife error over random vectors."""
import numpy as np, sys
sys.path.insert(0, '.'); import ladder
key = sys.argv[1]
def th(t, c):
    kp = int(np.argmax(c)); half = c[kp] / 2
    for k in range(kp + 1, len(t)):
        if c[k] < half:
            return t[kp], c[kp], t[k-1] + (half - c[k-1]) * (t[k] - t[k-1]) / (c[k] - c[k-1])
    return t[kp], c[kp], np.nan
rows = []
for f in sys.argv[2:]:
    z = np.load(f); t = z['times']; num = z['num']; den = z['den']; R = len(den)
    full, _ = ladder.observables(num, den, dmax=1)
    tp, cp, h = th(t, full[key])
    js = []
    for r in range(R):
        fr, _ = ladder.observables(num.sum(3, keepdims=True) - num[..., r:r+1], np.array([den.sum() - den[r]]), dmax=1)
        js.append(th(t, fr[key])[2])
    js = np.array(js); e = np.sqrt((R-1)/R*((js-js.mean())**2).sum()) if R > 1 else np.nan
    rows.append((float(z['J']), int(z['L']), float(z['alpha']), tp, cp, h, e, t[-1]))
rows.sort()
print(f"key={key}\n  J  L  alpha  tpeak  Cpeak   t_half   +-    aJ*t_half  tmax")
for J, L, a, tp, cp, h, e, tm in rows:
    print(f"{J:4.1f} {L:2d} {a:5.2f} {tp:5.1f} {cp:.4f} {h:7.2f} {e:6.2f} {a*J*h:8.2f} {tm:5.0f}")
