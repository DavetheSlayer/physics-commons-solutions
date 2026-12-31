import json, numpy as np
d=json.load(open("results/24I/vbs/dimer_corr.json"))
B=[tuple(b) for b in d["bonds"]]; b0=tuple(d["b0"])
far=[i for i,(k,l) in enumerate(B) if len({k,l,*b0})==4]
keys=sorted(d["res"],key=lambda k:(k.split(":")[0],int(k.split(":")[1])))
D={k:np.array(d["res"][k]["D"])[far] for k in keys}
ref="path:10" if "path:10" in D else None
print("n far bonds",len(far))
print("key J  |  sum|D|far  max|D|far  cos(D, ref)  O_ref=(1/N)sum sign(Dref)*D")
for k in keys:
    J=d["res"][k]["J"]; x=D[k]
    s=f"{k:9s} ({J[1]:+.3f},{J[2]:+.3f})  {np.abs(x).sum():.5f}  {np.abs(x).max():.5f}"
    if ref:
        r=D[ref]; s+=f"  {np.dot(x,r)/np.linalg.norm(x)/np.linalg.norm(r):+.3f}  {np.sum(np.sign(r)*x)/24:+.5f}"
    print(s)
names=[k for k in keys]
M=np.array([[np.dot(D[a],D[b])/np.linalg.norm(D[a])/np.linalg.norm(D[b]) for b in names] for a in names])
print("cosine matrix order",names); print(np.round(M,2))
