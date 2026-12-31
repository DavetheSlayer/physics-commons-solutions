import sys,json,numpy as np,os
from edlib import *
name=sys.argv[1]; sn=sys.argv[2]; out=f"results/{name}/vbs"
Js=json.load(open(f"{out}/scans.json"))[sn]
G=parse(f"{out}/G_{sn}.dat")
Ms={k:parse(f"{out}/{k}_{sn}.dat") for k in ["M1","M2","M3"] if os.path.exists(f"{out}/{k}_{sn}.dat")}
Sof=lambda w: 0.5*(-1+np.sqrt(1+4*max(float(w[7]),0)))
print("J2 J3 | E0 | Gamma: E1-E0 (S) | M_k: lowest two (E-E0, S, chars)")
for li,J in enumerate(Js):
    g=sorted([w for w in G if int(w[0])==li],key=lambda w: float(w[5]))
    if not g: continue
    E0=float(g[0][5]); s=f"{J[1]:+.3f} {J[2]:+.3f} | {E0:.5f} | {float(g[1][5])-E0 if len(g)>1 else float('nan'):.4f}({Sof(g[1]) if len(g)>1 else -1:.0f})"
    for k,M in Ms.items():
        m=sorted([w for w in M if int(w[0])==li],key=lambda w: float(w[5]))
        s+=f" | {k}: "+" ".join(f"{float(w[5])-E0:.4f}(S{Sof(w):.0f},"+"".join("+" if float(x)>0.5 else ("-" if float(x)<-0.5 else "0") for x in w[11:-1:2])+")" for w in m)
    print(s)
