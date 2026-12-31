#!/usr/bin/env python3
"""Figures for the PC-5461 package (reads data/*.npz)."""
import numpy as np, sys, glob, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '.'); import ladder
os.makedirs('figs', exist_ok=True)
def get(f, key='C1'):
    z = np.load(f); full, err = ladder.observables(z['num'], z['den'], dmax=1)
    return z['times'], full[key], err.get(key, np.zeros_like(z['times'])), z
def pick(L, J, a):
    fs = sorted(glob.glob(f'data/L{L}_J{J}_a{a}_R*_T*.npz'), key=lambda f: -int(f.split('_T')[1][:-4]))
    return fs[0] if fs else None
# Fig 1: C1(t) at J=5 for several alpha, L=6,7,8, plus alpha=0 long ladder (Ising exact)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
cols = {'0': 'k', '0.05': 'tab:purple', '0.1': 'tab:blue', '0.2': 'tab:green', '0.3': 'tab:olive', '0.5': 'tab:orange', '1.0': 'tab:red'}
ls = {6: ':', 7: '--', 8: '-'}
for a, c in cols.items():
    for L in (6, 7, 8):
        f = pick(L, 5, a)
        if f is None: continue
        t, y, e, z = get(f)
        ax[0].plot(t, y, ls[L], color=c, label=f'α={a}' if L == 6 else None, lw=1.2)
for L, mk in ((32, 'o'), (40, 's')):
    f = f'data/ising_L{L}_J5.npz'
    if os.path.exists(f):
        t, y, e, z = get(f); ax[0].errorbar(t, y, e, fmt=mk, color='k', ms=3, label=f'α=0, L={L} (exact per config)')
ax[0].set_xscale('log'); ax[0].set_xlabel('t · t∥'); ax[0].set_ylabel('C₁(t) = P(|x_A−x_B|≤1) − independent')
ax[0].set_title('J=5t; dotted L=6, dashed L=7, solid L=8'); ax[0].legend(fontsize=7); ax[0].set_xlim(0.2, 220)
# Fig 1b: ratio1 vs alpha*J*t
for a, c in cols.items():
    if a == '0': continue
    for L in (6, 7, 8):
        f = pick(L, 5, a)
        if f is None: continue
        t, y, e, z = get(f, 'ratio1')
        ax[1].plot(float(a) * 5 * t, y, ls[L], color=c, lw=1.2, label=f'α={a}' if L == 7 else None)
ax[1].set_xscale('log'); ax[1].set_xlabel('α J t'); ax[1].set_ylabel('ratio₁ = P_close / P_indep (|r|≤1)'); ax[1].axhline(1, color='gray', lw=0.5)
ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig('figs/fig1_excess_vs_time.png', dpi=130)
print('ok')
