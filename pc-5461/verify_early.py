#!/usr/bin/env python3
"""Reproduce the accepted early-time result of #7427: C_0(s) = J^2 (1+2 alpha^2) s^6 / 48 + O(s^8)
(t_parallel = 1), using the EXACT infinite-temperature trace on an L=7 ladder (light cone wide enough
for order s^6)."""
import numpy as np, sys
sys.path.insert(0, '.'); import ladder
for (J, al) in [(1.0, 0.5), (1.0, 1.0), (2.0, 0.0), (0.7, 1.5)]:
    times = np.array([0.0, 0.05, 0.1, 0.15])
    num, den = ladder.run_exact(7, J, al, times, chunk=32)
    full, _ = ladder.observables(num, den, dmax=0)
    pred = J**2 * (1 + 2 * al**2) / 48
    for k in range(1, len(times)):
        s = times[k]; c = full['C0'][k]
        print(f"J={J} alpha={al} s={s}: C0/s^6 = {c/s**6:.6f}  predicted leading {pred:.6f}  rel.dev {(c/s**6-pred)/pred:+.2e}")
