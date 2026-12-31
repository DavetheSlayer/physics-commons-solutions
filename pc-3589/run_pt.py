import sys
from edlib import *
J2,J3,tag=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3]
out="results/24I/vbs"
rows,err=run_scan(f"{out}/G.cfg",[(1,J2,J3)],2,f"{out}/G_pt_{tag}",save=1,tol=1e-7,s2=True,threads=1)
for w in rows: print(J2,J3,w[1],w[5],w[7],w[11:-1],flush=True)
