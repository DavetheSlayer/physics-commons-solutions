#!/usr/bin/env python3
"""Print C_d(t), ratio_d(t), edge weight for npz files."""
import numpy as np, sys, glob
sys.path.insert(0, '.'); import ladder
def load(f):
    z = np.load(f)
    full, err = ladder.observables(z['num'], z['den'], dmax=2)
    return z, full, err
if __name__ == '__main__':
    tshow = [float(x) for x in sys.argv[1].split(',')]
    for f in sys.argv[2:]:
        z, full, err = load(f)
        t = z['times']
        print(f"== {f}  L={int(z['L'])} J={float(z['J'])} alpha={float(z['alpha'])} R={int(z['R'])}")
        print("   t     C0        +-       C1        ratio0   ratio1   Pclose0  rmsA   rms_rel  edge")
        for ts in tshow:
            k = int(np.argmin(np.abs(t - ts)))
            e = err.get('C0', np.zeros_like(t))
            e1 = err.get('C1', np.zeros_like(t))
            print(f"{t[k]:6.2f} {full['C0'][k]:+.5f} {e[k]:.5f} {full['C1'][k]:+.5f}({e1[k]:.5f}) {full['ratio0'][k]:7.3f} {full['ratio1'][k]:7.3f} {full['Pclose0'][k]:.4f} {full['rmsA'][k]:.3f} {full['rms_rel'][k]:.3f} {full['edge'][k]:.2e}")
