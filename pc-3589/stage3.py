#!/usr/bin/env python3
"""Connected dimer-dimer correlations D_kl (reference NN bond b0) on Gamma GS saved in results/<name>/vbs.
usage: stage3.py name scan:idx[,scan:idx...]"""
import sys, os, json, numpy as np
from edlib import *
name=sys.argv[1]; t=torus(name); out=f"results/{name}/vbs"
scans=json.load(open(f"{out}/scans.json"))
picks=[(p.split(":")[0],int(p.split(":")[1])) for p in sys.argv[2].split(",")]
B=t.J1(); b0=B[0]
quads=[(k,l,b0[0],b0[1]) for (k,l) in B]+[(k,l,-1,-1) for (k,l) in B]
fn=f"{out}/dimer_corr.json"
store=json.load(open(fn)) if os.path.exists(fn) else dict(bonds=B,b0=b0,sites=t.sites,res={})
for sn,li in picks:
    key=f"{sn}:{li}"
    if key in store["res"]: continue
    J=scans[sn][li]; vec=f"{out}/G_{sn}_l{li}_s0.bin"
    vals=corr(f"{out}/G.cfg",vec,quads,f"{out}/corr_{sn}_{li}.txt",threads=1)
    nb=len(B); DD=np.array(vals[:nb]); e=np.array(vals[nb:]); e0=e[0]
    store["res"][key]=dict(J=J,DD=DD.tolist(),e=e.tolist(),D=(DD-e*e0).tolist())
    json.dump(store,open(fn,"w"))
    print(key,J,"<S.S>_b0=%.5f"%e0,flush=True)
