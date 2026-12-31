#!/usr/bin/env python3
"""Late-time (t >= tcut) averaged connected excess on a finite ladder, split into the start rung
(x0,x0), its mirror (L-1-x0, L-1-x0), and the rest of the |x-y|<=1 window."""
import numpy as np, sys
tcut = float(sys.argv[1])
print(" L  J   alpha  tcut   C1_late   start   mirror   rest(|x-y|<=1)   L^2*C1")
for f in sys.argv[2:]:
    z = np.load(f); t = z['times']; L = int(z['L']); x0 = (L - 1) // 2
    P = z['num'].sum(3) / z['den'].sum()
    m = t >= tcut
    if m.sum() == 0: continue
    Pm = P[m]
    C = (Pm - Pm.sum(2)[:, :, None] * Pm.sum(1)[:, None, :]).mean(0)
    X, Y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    w = np.abs(X - Y) <= 1
    c1 = C[w].sum(); s = C[x0, x0]; mi = C[L-1-x0, L-1-x0] if L-1-x0 != x0 else 0.0
    print(f"{L:2d} {float(z['J']):3.0f} {float(z['alpha']):6.3f} {tcut:5.0f} {c1:+.5f} {s:+.5f} {mi:+.5f} {c1-s-mi:+.5f}   {L*L*c1:6.3f}")
