
"""Fermionic projected-state VMC on kagome clusters (Gutzwiller-projected Slater determinants).
psi(x) = det(Phi[U,:]) det(Phi[D,:]); H = sum_<ij> S_i.S_j.
Off-diagonal local energy for exchanging up(i)<->down(j): -1/2 * Rup * Rdn (in-place replacement ratios)."""
import numpy as np, itertools
from kag import Cluster, A1, A2, SUB

def wrap_info(cl):
    """for each bond (rule-based), integer winding (a,b) of the partner cell across T1,T2."""
    W=[]
    for b in range(len(cl.bonds)):
        m,n=cl.celllist[b//6]; r=b%6
        partner=[(m,n),(m,n),(m,n),(m+1,n),(m+1,n-1),(m,n+1)][r]
        first=(m,n)
        c=np.array(partner)-np.array(cl.canon(partner))
        f=np.rint(c@cl.Tinv).astype(int)   # c = f @ T
        W.append(f)
    return np.array(W)

def hexagons(cl):
    H=[]
    for (m,n) in cl.celllist:
        S=lambda mm,nn,s: cl.site((mm,nn),s)
        H.append([S(m+1,n,2),S(m,n+1,1),S(m,n+1,0),S(m,n,2),S(m,n,1),S(m+1,n,0)])
    return H
def triangles(cl):
    T=[]
    for (m,n) in cl.celllist:
        S=lambda mm,nn,s: cl.site((mm,nn),s)
        T.append(('u',[S(m,n,0),S(m,n,1),S(m,n,2)]))
        T.append(('d',[S(m+1,n,0),S(m,n,1),S(m+1,n-1,2)]))
    return T

def dirac_signs(cl):
    """sign per bond: period-2 along a2; up/down triangles product +1, hexagon product -1."""
    best=None
    for bits in itertools.product([1,-1],repeat=12):
        s=np.array(bits).reshape(2,6)
        sg=np.array([s[cl.celllist[b//6][1]%2, b%6] for b in range(len(cl.bonds))])
        d={}
        for b,(i,j) in enumerate(cl.bonds): d[(min(i,j),max(i,j))]=sg[b]
        def prod(cyc): return np.prod([d[(min(cyc[k],cyc[(k+1)%len(cyc)]),max(cyc[k],cyc[(k+1)%len(cyc)]))] for k in range(len(cyc))])
        if all(prod(t)==1 for _,t in triangles(cl)) and all(prod(h)==-1 for h in hexagons(cl)):
            return sg
    raise RuntimeError('no pattern')

def hop_matrix(cl,t_bond,twist=(0.0,0.0)):
    W=wrap_info(cl); N=cl.N; H=np.zeros((N,N),complex)
    for b,(i,j) in enumerate(cl.bonds):
        ph=np.exp(1j*(W[b,0]*twist[0]+W[b,1]*twist[1]))
        H[i,j]+=t_bond[b]*ph; H[j,i]+=np.conj(t_bond[b]*ph)
    return H

def orbitals(H,n):
    w,v=np.linalg.eigh(H)
    gap=w[n]-w[n-1]
    return v[:,:n],gap,w

class VMC:
    def __init__(self,cl,Phi,seed=0):
        self.cl=cl; self.Phi=Phi; self.N=cl.N; self.n=self.N//2
        self.rng=np.random.default_rng(seed); self.bonds=cl.bonds
        while True:
            perm=self.rng.permutation(self.N)
            self.up=list(perm[:self.n]); self.dn=list(perm[self.n:])
            if self.recompute(): break
    def recompute(self):
        N=self.N
        Au=self.Phi[self.up,:]; Ad=self.Phi[self.dn,:]
        if abs(np.linalg.det(Au))<1e-200 or abs(np.linalg.det(Ad))<1e-200:
            su,lu=np.linalg.slogdet(Au); sd,ld=np.linalg.slogdet(Ad)
            if su==0 or sd==0: return False
        self.Gu=self.Phi@np.linalg.inv(Au); self.Gd=self.Phi@np.linalg.inv(Ad)
        self.slot_u=-np.ones(N,int); self.slot_d=-np.ones(N,int)
        for a,i in enumerate(self.up): self.slot_u[i]=a
        for a,i in enumerate(self.dn): self.slot_d[i]=a
        return True
    def step(self):
        b=self.rng.integers(len(self.bonds)); i,j=self.bonds[b]
        if self.slot_u[i]>=0 and self.slot_d[j]>=0: pass
        elif self.slot_u[j]>=0 and self.slot_d[i]>=0: i,j=j,i
        else: return False
        a=self.slot_u[i]; c=self.slot_d[j]
        Ru=self.Gu[j,a]; Rd=self.Gd[i,c]
        p=abs(Ru*Rd)**2
        if self.rng.random()<p:
            # up: slot a site i->j ; dn: slot c site j->i
            col=self.Gu[:,a].copy(); row=self.Gu[j,:].copy(); row[a]-=1
            self.Gu-=np.outer(col/Ru,row)
            col=self.Gd[:,c].copy(); row=self.Gd[i,:].copy(); row[c]-=1
            self.Gd-=np.outer(col/Rd,row)
            self.up[a]=j; self.dn[c]=i
            self.slot_u[j]=a; self.slot_u[i]=-1; self.slot_d[i]=c; self.slot_d[j]=-1
            return True
        return False
    def eloc(self):
        i=self.bonds[:,0]; j=self.bonds[:,1]
        ui=self.slot_u[i]>=0; uj=self.slot_u[j]>=0
        par=(ui==uj)
        e=0.25*np.sum(np.where(par,1,-1))
        # i up, j down
        m1=ui&~uj; ii=i[m1]; jj=j[m1]
        r1=self.Gu[jj,self.slot_u[ii]]*self.Gd[ii,self.slot_d[jj]]
        m2=uj&~ui; ii=j[m2]; jj=i[m2]
        r2=self.Gu[jj,self.slot_u[ii]]*self.Gd[ii,self.slot_d[jj]]
        e+= -0.5*(np.sum(r1)+np.sum(r2))
        return e/self.N
    def run(self,nmeas,nth=200,swb=1,recomp=50):
        out=[]; acc=0; tot=0
        for m in range(-nth,nmeas):
            for s in range(swb*self.N):
                acc+=self.step(); tot+=1
            if (m%recomp)==0: self.recompute()
            if m>=0: out.append(self.eloc())
        return np.array(out),acc/tot

def binerr(x,nb=20):
    x=np.real(np.asarray(x)); L=len(x)//nb*nb; b=x[:L].reshape(nb,-1).mean(1)
    return x.mean(), b.std(ddof=1)/np.sqrt(nb)
