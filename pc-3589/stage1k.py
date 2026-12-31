#!/usr/bin/env python3
"""Momentum survey: lowest states in every momentum sector (translations + spin flip) at a few J2."""
import sys, os, json, numpy as np, time
from fractions import Fraction as F
from edlib import *
name=sys.argv[1]; nev=int(sys.argv[2]); J2s=[float(x) for x in sys.argv[3].split(",")]
t=torus(name); out=f"results/{name}/ksurvey"; os.makedirs(out,exist_ok=True)
ks=t.momenta(); done=[]; todo=[]
for k in ks:
    mk=((-k[0])%1,(-k[1])%1)
    if mk in done: continue
    done.append(k); todo.append(k)
nup=(t.N+1)//2; thr=1 if t.N<=21 else 2
summary=[]
for k in todo:
    kn=f"k{k[0].numerator}_{k[0].denominator}_{k[1].numerator}_{k[1].denominator}"
    cfg=f"{out}/{kn}.cfg"; sector_cfg(t,cfg,k,None,None,1,nup=nup)
    t0=time.time()
    rows,err=run_scan(cfg,[(1,j,0) for j in J2s],nev,f"{out}/{kn}",save=0,tol=1e-6,s2=True,threads=thr)
    print(name,kn,kname(k),err.strip(),f"{time.time()-t0:.0f}s",flush=True)
    for w in rows: summary.append(dict(k=kn,kt=kname(k),J2=J2s[int(w[0])],q=int(w[1]),E=float(w[5]),S2=float(w[7])))
json.dump(summary,open(f"{out}/summary.json","w"),indent=0)
for J in J2s:
    L=sorted([s for s in summary if s['J2']==J],key=lambda s:s['E'])
    print(f"J2={J:+.3f}: "+"; ".join(f"{s['kt']}({s['k']}) E={s['E']:.6f} S2={s['S2']:.2f}" for s in L[:5]))
