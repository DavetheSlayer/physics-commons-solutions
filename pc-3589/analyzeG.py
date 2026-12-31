import sys,json,numpy as np
from edlib import *
name=sys.argv[1]; sn=sys.argv[2]; out=f"results/{name}/vbs"; t=torus(name)
Js=json.load(open(f"{out}/scans.json"))[sn]
rows=parse(f"{out}/G_{sn}.dat"); n=max(int(w[0]) for w in rows)+1
prev=None; vecs={}
for li in range(n):
    g=sorted([w for w in rows if int(w[0])==li],key=lambda w: float(w[5]))
    if len(g)<3 and li==n-1: break
    s=f"J2={Js[li][1]:+.3f} J3={Js[li][2]:+.3f} "
    for w in g:
        S2=float(w[7]); ch="".join("+" if float(x)>0.5 else ("-" if float(x)<-0.5 else "0") for x in w[11:-1:2])
        s+=f" E={float(w[5]):.5f}(S2={S2:.1f},{ch})"
    v=[loadvec(f"{out}/G_{sn}_l{li}_s{int(w[1])}.bin") for w in g]
    if prev is not None:
        M=np.abs(np.array([[np.vdot(a,b) for b in v] for a in prev]))
        s+=f"  |<0prev|0>|={M[0,0]:.4f} |<0prev|1>|={M[0,1]:.4f}"
    prev=v; vecs[li]=v
    print(s)
if sn=="line":
    L=[x[1] for x in Js]
    if -0.05 in L:
        a=L.index(-0.05); 
        for b in [L.index(x) for x in (0.0,0.02,0.04) if x in L]:
            if b in vecs: print(f"|<psi0(-0.05)|psi0({L[b]})>|={abs(np.vdot(vecs[a][0],vecs[b][0])):.4f}")
