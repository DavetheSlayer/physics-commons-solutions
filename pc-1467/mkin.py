
# usage: mkin.py Nsites S bscale lamfac outfile   -> writes VMC input using TL SBMFT fields at S
import numpy as np, sys, os
from sb_setup import *
from kag import Cluster
N=int(sys.argv[1]); S=float(sys.argv[2]); bs=float(sys.argv[3]); lf=float(sys.argv[4]); out=sys.argv[5]
fn='ksbmft_S%.3f_L8.npz'%S
if not os.path.exists(fn):
    A0,B0,lam0,E0,_=ksbmft.run(S,8,iters=40,tol=2e-5,verbose=False); np.savez(fn,A=A0,B=B0,lam=lam0,E=E0)
d=np.load(fn)
cl=Cluster(*CLUSTERS[N]); A,B=map_fields(cl,d['A'],d['B']); B=B*bs
lm=lam_min(cl,A,B); F,g=get_F(cl,A,B,lm*lf)
write_input(out,cl,F); print('N',N,'S',S,'bs',bs,'lam',lm*lf,'gap',g,'TL E_MF',float(d['E']))
