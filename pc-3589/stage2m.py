#!/usr/bin/env python3
import sys, os, json, numpy as np, time
from fractions import Fraction as F
from edlib import *
name=sys.argv[1]; kn=sys.argv[2]; t=torus(name); out=f"results/{name}/vbs"
scans=json.load(open(f"{out}/scans.json"))
ks={"M1":(F(1,2),F(0)),"M2":(F(0),F(1,2)),"M3":(F(1,2),F(1,2))}
k=ks[kn]; cfg=f"{out}/{kn}.cfg"; sector_cfg(t,cfg,k,None,None,1)
for sn in ["line","path"]:
    Js=scans[sn]; t0=time.time()
    rows,err=run_scan(cfg,Js,2,f"{out}/{kn}_{sn}",save=0,tol=1e-6,s2=True,threads=1)
    print(name,kn,sn,err.strip(),f"{time.time()-t0:.0f}s",flush=True)
