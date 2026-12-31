import sys; sys.path.insert(0,'.')
from certify33 import *
from fractions import Fraction as F
import numpy as np
sys.path.insert(0,'.'); from cluster_ps import build, grid_cluster
we=F(9,100); wm=(1-4*we)/2; S=lcm(we.denominator,wm.denominator); wint={'m':int(wm*S),'e':int(we*S)}
for (Nu,Nd) in [(2,1),(3,2)]:
    for W in [F(236,100),F(200,100)]:
        K,Bs=sector(Nu,Nd,wint,W.numerator,W.denominator)
        # cross blocks vanish?
        cross=max(abs((Bs[a].T@(K@Bs[b])).toarray()).max() if Bs[a].shape[1] and Bs[b].shape[1] else 0 for a in range(4) for b in range(4) if a!=b)
        oks=[rump_certify(((B.T@(K@B)).toarray())) [0] for B in Bs if B.shape[1]]
        # compare with float build of same operator
        wf=lambda o,x,y: float(wm) if ((o=='x' and y==1) or (o=='y' and x==1)) else float(we)
        ns_,b=grid_cluster(3,3,wf)
        Hf=build(ns_,b,float(W),Nu,Nd).toarray(); Ki=K.toarray()/(S*W.denominator)
        print(Nu,Nd,float(W),"cross",cross,"ok",oks,"lmin_float",np.linalg.eigvalsh(Hf)[0],"lmin_int",np.linalg.eigvalsh(Ki)[0])
