import sys
from vbc import *
N=int(sys.argv[1]); nm=int(sys.argv[2])
cl=Cluster(*CL[N])
pts=[(0,0,0,0)]
for x in [0.1,0.25,0.5,1.0]: pts+= [(0,x,0,0),(0,0,x,0),(x,0,0,0),(x,x,x,0)]
for th in [0.2,0.5,1.0]: pts+=[(0,0,0,th),(0.25,0.25,0.25,th)]
for k,p in enumerate(pts):
    r=energy(cl,make_t(cl,*p),nm,seed=k)
    print('N',N,'dH %.2f dP %.2f dD %.2f theta %.2f'%p,'E %.6f +- %.6f'%(r[0],r[1]),'tw',r[2],'gap %.4f'%r[3],flush=True)
