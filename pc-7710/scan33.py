import sys,time; sys.path.insert(0,'.')
from cluster_ps import *
import numpy as np
from scipy.sparse.linalg import eigsh
def fam(we):
    wm=(1-4*we)/2
    return grid_cluster(3,3,lambda o,x,y: wm if ((o=='x' and y==1) or (o=='y' and x==1)) else we)
for we in [float(x) for x in sys.argv[1].split(',')]:
    for W in [float(x) for x in sys.argv[2].split(',')]:
        ns,b=fam(we); H=build(ns,b,W,5,4)
        e=eigsh(H,k=1,which="SA",tol=1e-9)[0][0]
        print(f"we={we} W={W} (5,4) lmin={e:.6f}",flush=True)
