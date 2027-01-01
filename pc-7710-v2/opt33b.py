# opt33 with ALL particle-number sectors in the objective (v2 fix: (1,1) sector was missing and failed certification at W=2.277)
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
import sys, json, numpy as np
from scipy.optimize import minimize
from opt33 import lmin, allsectors
W=float(sys.argv[1]); secs=allsectors()
def obj(x):
    t=min(lmin(u,d,x,W) for (u,d) in secs); print(json.dumps(dict(x=list(map(float,x)),minl=t)),flush=True); return -t
x0=np.array(json.loads(sys.argv[3])); k=len(x0)
res=minimize(obj,x0,method="Nelder-Mead",options=dict(maxfev=int(sys.argv[2]),initial_simplex=[x0]+[x0+np.eye(k)[i]*float(os.environ.get("STEP","0.005")) for i in range(k)],xatol=1e-6,fatol=1e-8))
print("BEST",json.dumps(dict(x=list(map(float,res.x)),minl=-res.fun,W=W)),flush=True)
