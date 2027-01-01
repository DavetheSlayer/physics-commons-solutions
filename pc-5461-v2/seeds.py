"""Seed-to-seed spread of t_D at L=9 (two independent typicality vectors, seed 0 and seed 1)."""
import os
import numpy as np, sys, glob
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pc-5461')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ladder; from levels import tlev
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', '')
def c1(f):
    z = np.load(f); full, err = ladder.observables(z['num'], z['den'], dmax=1); return z['times'], full['C1']
for a, T in (('0.05', 240), ('0.1', 160), ('0.2', 160), ('0.4', 160)):
    out = []
    for s in ('', '_s1'):
        t, ca = c1(f'{D}L9_J5_a{a}_R1_T{T}{s}.npz'); t0, c0 = c1(f'{D}L9_J5_a0_R1_T160{s}.npz')
        out.append(tlev(t, ca / np.interp(t, t0, c0, right=np.nan), 0.5))
    print(f"L9 a{a}: t_D seed0={out[0]:.2f} seed1={out[1]:.2f}")
