#!/usr/bin/env python3
"""Stage 1: Gamma-point ground-state rearrangement on kagome tori.
Sectors: k=0, translations + {E,C2} with C2 parity p, spin-flip even (even N), Sz=0 or 1/2.
"""
import sys, os, json, numpy as np, time
from edlib import *
name=sys.argv[1]; nev=int(sys.argv[2]) if len(sys.argv)>2 else 3
J2s=[-0.10,-0.08,-0.07,-0.065,-0.06,-0.05,-0.04,-0.03,-0.02,-0.01,0.0,0.01,0.02,0.03,0.04,0.05]
if len(sys.argv)>3: J2s=[float(x) for x in sys.argv[3].split(",")]
tag=sys.argv[4] if len(sys.argv)>4 else "main"
t=torus(name); P=t.pointops(); E=np.eye(2,dtype=int)
C2=[Q for Q in P if (Q==-E).all()]
out=f"results/{name}"; os.makedirs(out,exist_ok=True)
nup=(t.N+1)//2
pars=[int(x) for x in os.environ.get("PARS","1,-1").split(",")]
thr=1 if t.N<=21 else 2
for par in pars:
    Qs=[E]+C2; rho=[1,par][:len(Qs)]
    if not C2 and par==-1: continue
    cfg=f"{out}/G_c2{par:+d}.cfg"
    sector_cfg(t,cfg,(0,0),Qs,rho,1,nup=nup)
    t0=time.time()
    rows,err=run_scan(cfg,[(1,j,0) for j in J2s],nev,f"{out}/G_c2{par:+d}_{tag}",save=1,tol=1e-7,s2=True,threads=thr)
    print(name,par,err.strip(),f"{time.time()-t0:.0f}s",flush=True)
json.dump({"J2s":J2s,"meas":"little-group point ops in order of t.pointops() filtered by little(), then flip"},open(f"{out}/G_{tag}.json","w"))
