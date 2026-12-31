
import numpy as np, sys, json, time
from fvmc import *
from kag import Cluster
CL={24:((2,0),(0,4)),12:((2,0),(0,2)),144:((4,4),(-4,8)),36:((2,2),(-2,4)),48:((4,0),(0,4)),108:((6,0),(0,6)),192:((8,0),(0,8)),300:((10,0),(0,10)),432:((12,0),(0,12))}
res={}
for N in [int(a) for a in sys.argv[1].split(',')]:
    nmeas=int(sys.argv[2]) if len(sys.argv)>2 else 3000
    cl=Cluster(*CL[N]); sg=dirac_signs(cl).astype(complex)
    best=None
    for tw in [(0,0),(0,np.pi),(np.pi,0),(np.pi,np.pi)]:
        H=hop_matrix(cl,sg,tw); Phi,gap,w=orbitals(H,N//2)
        Emf=np.sum(w[:N//2])
        print(N,tw,'gap',gap,'Emf',Emf,flush=True)
        if gap<1e-6: continue
        t0=time.time(); v=VMC(cl,Phi,seed=N+int(tw[0]*10+tw[1])); e,acc=v.run(nmeas,nth=300)
        m,err=binerr(e)
        print('N',N,'tw',tw,'E',m,'+-',err,'acc',acc,'t',time.time()-t0,flush=True)
        res.setdefault(str(N),[]).append(dict(tw=tw,E=m,err=err,gap=gap))
        np.save('dirac_E_N%d_tw%d%d.npy'%(N,int(tw[0]>0),int(tw[1]>0)),e)
    json.dump(res,open('dirac_results_%s.json'%sys.argv[1].replace(',','_'),'w'),indent=1)
