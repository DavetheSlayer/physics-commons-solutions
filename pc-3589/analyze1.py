#!/usr/bin/env python3
import sys, json, numpy as np, os
from edlib import *
name=sys.argv[1]; tag=sys.argv[2] if len(sys.argv)>2 else "main"
t=torus(name); out=f"results/{name}"
J2s=json.load(open(f"{out}/G_{tag}.json"))["J2s"]
P=t.pointops(); npo=len(P)
def lab(Q):
    E=np.eye(2,dtype=int)
    if (Q==E).all(): return "E"
    if (Q==-E).all(): return "C2"
    d=round(np.linalg.det(Q)); tr=np.trace(Q)
    return ("C6" if tr==1 else "C3") if d==1 else "s"
labels=[lab(Q) for Q in P]
data={}
for par in (1,-1):
    fn=f"{out}/G_c2{par:+d}_{tag}.dat"
    if not os.path.exists(fn): continue
    for w in parse(fn):
        li,q=int(w[0]),int(w[1]); E=float(w[5]); res=float(w[6]); S2=float(w[7])
        ch=[float(x) for x in w[11:-1:2]]
        data.setdefault(li,[]).append(dict(par=par,q=q,E=E,S2=S2,res=res,ch=ch))
print(f"cluster {name} N={t.N} minL={t.minlen():.3f} |P|={npo} ops={labels}")
print(" J2      E0/N        sector(par,S,chars)               gap1(any)  gap_same   S2_0")
gs={}
for li,J in enumerate(J2s):
    L=sorted(data[li],key=lambda d:d['E'])
    g=L[0]; gs[li]=g
    same=[d for d in L if d['par']==g['par'] and d is not g]
    gap_same=same[0]['E']-g['E'] if same else float('nan')
    S=0.5*(-1+np.sqrt(1+4*max(g['S2'],0)))
    chs="".join("+" if c>0.5 else ("-" if c<-0.5 else "0") for c in g['ch'])
    print(f"{J:+.3f} {g['E']/t.N:.8f}  par{g['par']:+d} S={S:.1f} ch={chs}  {L[1]['E']-g['E']:.5f}  {gap_same:.5f}  maxres={max(d['res'] for d in L):.1e}")
# overlaps of lowest state in each parity sector across J2
def vec(par,li,q): return loadvec(f"{out}/G_c2{par:+d}_{tag}_l{li}_s{q}.bin")
for par in (1,-1):
    if not any(d['par']==par for d in data[0]): continue
    print(f"parity {par:+d}: lowest-state overlaps |<psi(J2_i)|psi(J2_i+1)>| and fidelity chi_F/N")
    s=""
    vs=[vec(par,li,0) for li in range(len(J2s))]
    for li in range(len(J2s)-1):
        ov=abs(np.vdot(vs[li],vs[li+1])); dJ=J2s[li+1]-J2s[li]
        chi=2*(1-ov)/dJ**2/t.N
        s+=f"  [{J2s[li]:+.3f},{J2s[li+1]:+.3f}] ov={ov:.4f} chiF/N={chi:.2f}\n"
    print(s,end="")
    if -0.05 in J2s and 0.05 in J2s:
        a=J2s.index(-0.05); b=J2s.index(0.05)
        print(f"  |<psi(-0.05)|psi(+0.05)>| = {abs(np.vdot(vs[a],vs[b])):.4f}")
