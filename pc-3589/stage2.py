#!/usr/bin/env python3
"""Stage 2: direct VBS tests on clusters hosting the 12-site diamond-VBS cell (12, 24I).
(a) M-point singlet spectroscopy along J3h=0 and along the path to the Wietek-Lauchli VBS point (J2,J3h)=(-0.4,-0.8)
(b) Gamma ground-state tracking along the same paths (overlaps)
"""
import sys, os, json, numpy as np, time
from fractions import Fraction as F
from edlib import *
name=sys.argv[1]; t=torus(name); out=f"results/{name}/vbs"; os.makedirs(out,exist_ok=True)
line=[(1,j,0) for j in [-0.10,-0.08,-0.065,-0.05,-0.04,-0.03,-0.02,-0.01,0.0,0.01,0.02,0.04]]
path=[(1,-0.04+s*(-0.36),s*(-0.8)) for s in np.linspace(0,1,11)]          # (-0.04,0) -> (-0.4,-0.8)
path2=[(1,0.04+s*(-0.44),s*(-0.8)) for s in np.linspace(0,1,12)]         # (+0.04,0) -> (-0.4,-0.8)
scans={"line":line,"path":path,"path2":path2}
json.dump({k:[list(map(float,x)) for x in v] for k,v in scans.items()},open(f"{out}/scans.json","w"))
ks=[(F(0),F(0)),(F(1,2),F(0)),(F(0),F(1,2)),(F(1,2),F(1,2))]
allk=t.momenta()
for k in ks:
    if k not in allk: print("k not allowed",k); continue
    kn="G" if k==(0,0) else f"M{ks.index(k)}"
    cfg=f"{out}/{kn}.cfg"; sector_cfg(t,cfg,k,None,None,1)
    for sn,Js in scans.items():
        t0=time.time()
        rows,err=run_scan(cfg,Js,3 if kn!="G" else 3,f"{out}/{kn}_{sn}",save=1 if kn=="G" else 0,tol=1e-7,s2=True,threads=2)
        print(name,kn,sn,err.strip(),f"{time.time()-t0:.0f}s",flush=True)
