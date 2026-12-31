#!/usr/bin/env python3
"""Symmetry-broken combination of Gamma and M2 ground states on 24I.
Sector: translations with n2 even only (both Gamma and M2=(0,1/2) map to the trivial character) + spin flip.
Computes lowest 2 states at given J2, then bond energies <S_i.S_j> on all NN bonds for psi0, psi1, and (psi0 +- psi1)/sqrt2."""
import sys, os, json, numpy as np
from edlib import *
name="24I"; t=torus(name); out=f"results/{name}/broken"; os.makedirs(out,exist_ok=True)
J2s=[float(x) for x in sys.argv[1].split(",")]
els=[]
for n in t.cells:
    m=np.array(n); # reduce n2 parity using torus: cells are canonical reps; use fractional criterion exp(i pi n2)
    if abs(np.exp(1j*np.pi*n[1])-1)>1e-9: continue
    p=t.perm(None,n); els.append((p,0,1.0+0j)); els.append((p,1,1.0+0j))
check_group(els,t.N)
cfg=f"{out}/sub.cfg"; write_cfg(cfg,t,t.N//2,els,[t.J1(),t.J2(),t.J3h()],[])
rows,err=run_scan(cfg,[(1,j,0) for j in J2s],3,f"{out}/sub",save=1,tol=1e-7,s2=True,threads=1)
print(err.strip(),flush=True)
B=t.J1(); quads=[(k,l,-1,-1) for (k,l) in B]
res={}
for li,J in enumerate(J2s):
    v0=loadvec(f"{out}/sub_l{li}_s0.bin"); v1=loadvec(f"{out}/sub_l{li}_s1.bin")
    E=[float(w[5]) for w in rows if int(w[0])==li]
    for tag,v in [("p",(v0+v1)/np.sqrt(2)),("m",(v0-v1)/np.sqrt(2)),("0",v0)]:
        fn=f"{out}/vec_{li}_{tag}.bin"
        with open(fn,"wb") as f: f.write(np.array([len(v)|(1<<62)],dtype=np.int64).tobytes()); f.write(np.ascontiguousarray(v,dtype=np.float64).tobytes())
        e=corr(cfg,fn,quads,f"{out}/bonds_{li}_{tag}.txt",threads=1)
        res[f"{J}:{tag}"]=e
        print(J,tag,"E=",E,"bond energies min/max %.4f %.4f"%(min(e),max(e)),flush=True)
json.dump(dict(bonds=B,sites=t.sites,res=res),open(f"{out}/bonds.json","w"))
