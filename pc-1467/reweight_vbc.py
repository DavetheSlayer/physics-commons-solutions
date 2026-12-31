
"""Correlated-sampling (reweighting) estimate of E(delta)-E(0) for the chiral HVBC family on N=108,
sampling |psi_Dirac|^2 and reweighting to psi_delta. Removes most statistical noise from small energy differences."""
import numpy as np, sys
from vbc import *
N=int(sys.argv[1]); nmeas=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
cl=Cluster(*CL[N]); tw=(0,0)
pars=[(0,0,0,0),(0.05,0,0,0),(0.1,0,0,0),(0,0.1,0,0),(0,0,0.1,0),(0.1,0.1,0.1,0),(0,0,0,0.1),(0.05,0.05,0.05,0)]
Phis=[]
for p in pars:
    H=hop_matrix(cl,make_t(cl,*p),tw); Phi,gap,w=orbitals(H,N//2); Phis.append(Phi)
v=VMC(cl,Phis[0],seed=seed)
aux=[VMC.__new__(VMC) for _ in pars]
for a,Phi in zip(aux,Phis):
    a.cl=cl; a.Phi=Phi; a.N=N; a.n=N//2; a.bonds=cl.bonds
W=[[] for _ in pars]; EL=[[] for _ in pars]
for s in range(200*N): v.step()
for m in range(nmeas):
    for s in range(N): v.step()
    if m%50==0: v.recompute()
    l0=None
    for k,a in enumerate(aux):
        a.up=list(v.up); a.dn=list(v.dn)
        a.recompute()
        su,lu=np.linalg.slogdet(a.Phi[a.up,:]); sd,ld=np.linalg.slogdet(a.Phi[a.dn,:])
        lw=2*(lu+ld)
        if k==0: l0=lw
        W[k].append(lw-l0); EL[k].append(a.eloc())
W=np.array(W); EL=np.real(np.array(EL))
np.savez('reweight_N%d_s%d.npz'%(N,seed),W=W,EL=EL,pars=np.array(pars))
nb=20; L=nmeas//nb*nb
for k,p in enumerate(pars):
    w=np.exp(W[k]-W[k].max())
    # jackknife on blocks for E_k - E_0
    def est(idx): 
        ww=w[idx]; return np.sum(ww*EL[k][idx])/np.sum(ww) - EL[0][idx].mean()
    blocks=np.arange(L).reshape(nb,-1)
    full=est(np.arange(L)); jk=np.array([est(np.delete(blocks,b,0).ravel()) for b in range(nb)])
    err=np.sqrt((nb-1)*np.mean((jk-jk.mean())**2))
    ess=np.sum(w)**2/np.sum(w**2)/len(w)
    print('pars dH dP dD theta',p,'E-E_Dirac = %.6f +- %.6f'%(full,err),'ESS frac %.2f'%ess, 'E_Dirac %.6f'%EL[0][:L].mean(),flush=True)
