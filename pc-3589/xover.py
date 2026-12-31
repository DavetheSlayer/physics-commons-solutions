import numpy as np, json
from edlib import *
o="results/24I/vbs/"
L=lambda s,l,q=0: loadvec(f"{o}G_{s}_l{l}_s{q}.bin")
line=[x[1] for x in json.load(open(o+"scans.json"))["line"]]
a=L("path",0); b=L("path2",2); c=L("line",line.index(0.04)); d=L("line",line.index(0.02))
print("|<(-0.04,0)|(-0.04,-0.145)>| =",abs(np.vdot(a,b)))
print("|<(+0.04,0)|(-0.04,-0.145)>| =",abs(np.vdot(c,b)))
for q in (0,1,2):
    print(f"|<(-0.04,-0.145)|(-0.04,0) state{q}>| =",abs(np.vdot(b,L("path",0,q))))
