#!/usr/bin/env python3
import sys, json, numpy as np, os
from edlib import *
name=sys.argv[1]; out=f"results/{name}/vbs"; t=torus(name)
scans=json.load(open(f"{out}/scans.json"))
for sn,Js in scans.items():
    print(f"== {name} scan {sn}")
    G=parse(f"{out}/G_{sn}.dat")
    Ms={}
    for kn in ["M1","M2","M3"]:
        fn=f"{out}/{kn}_{sn}.dat"
        if os.path.exists(fn): Ms[kn]=parse(fn)
    print("  J2      J3h     E0/N       S0  gapG1(S)     " + "  ".join(f"{k}:lowS0  (S of lowest)" for k in Ms))
    prev=None
    for li,J in enumerate(Js):
        g=[w for w in G if int(w[0])==li]; g.sort(key=lambda w: float(w[5]))
        E0=float(g[0][5]); S=lambda w: 0.5*(-1+np.sqrt(1+4*max(float(w[7]),0)))
        s=f"{J[1]:+.3f} {J[2]:+.3f} {E0/t.N:.6f} {S(g[0]):.0f}  {float(g[1][5])-E0:.4f}({S(g[1]):.0f})"
        for kn,M in Ms.items():
            m=[w for w in M if int(w[0])==li]; m.sort(key=lambda w: float(w[5]))
            sing=[w for w in m if float(w[7])<0.5]
            s+=f"   {(float(sing[0][5])-E0) if sing else float('nan'):.4f} ({S(m[0]):.0f})"
        v=loadvec(f"{out}/G_{sn}_l{li}_s0.bin")
        if prev is not None: s+=f"   ovGS(prev)={abs(np.vdot(prev,v)):.4f}"
        prev=v
        print(s)
