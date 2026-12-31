
"""Kagome lattice utilities, cuboc1 classical state, Schwinger-boson mean field (SBMFT)."""
import numpy as np, itertools
A1=np.array([1.0,0.0]); A2=np.array([0.5,np.sqrt(3)/2])
SUB=[np.zeros(2),A1/2,A2/2]

class Cluster:
    """Kagome torus with superlattice vectors T1,T2 given in integer cell coords (m,n): T=m*a1+n*a2."""
    def __init__(self,T1,T2):
        self.T=np.array([T1,T2],dtype=int)  # rows
        det=int(round(np.linalg.det(self.T.astype(float))))
        assert det!=0
        self.ncell=abs(det); self.N=3*self.ncell
        Tinv=np.linalg.inv(self.T.astype(float))
        self.Tinv=Tinv
        cells={}; lst=[]
        R=max(abs(self.T).sum(),2)*2
        for m in range(-R,R+1):
            for n in range(-R,R+1):
                key=self.canon((m,n))
                if key not in cells:
                    cells[key]=len(lst); lst.append(key)
        assert len(lst)==self.ncell,(len(lst),self.ncell)
        self.cells=cells; self.celllist=lst
        self.bonds=[]
        for (m,n) in lst:
            i0,i1,i2=[self.site((m,n),s) for s in range(3)]
            self.bonds += [(i0,i1),(i0,i2),(i1,i2),
                           (i1,self.site((m+1,n),0)),(i1,self.site((m+1,n-1),2)),(self.site((m,n),2),self.site((m,n+1),0))]
        self.bonds=np.array(self.bonds)
        assert len(self.bonds)==2*self.N
    def canon(self,c):
        c=np.array(c,dtype=float); f=c@self.Tinv  # fractional coords: c = f @ T
        f=f-np.floor(f+1e-9)
        cc=f@self.T
        return (int(round(cc[0])),int(round(cc[1])))
    def site(self,c,s):
        return 3*self.cells[self.canon(c)]+s
    def pos(self,i):
        m,n=self.celllist[i//3]; return m*A1+n*A2+SUB[i%3]
    def sub12(self,i):
        """2x2-supercell sublattice index 0..11 (requires T in 2Z^2)."""
        m,n=self.celllist[i//3]; return 3*((m%2)*2+(n%2))+i%3

def cuboc1_vectors():
    """Find assignment of 12 cuboctahedron vertices to the 12 sublattices of the 2x2 supercell:
    every NN triangle sums to zero; hexagon-opposite (J3h) pairs antiparallel."""
    V=[]
    for a,b in [(0,1),(0,2),(1,2)]:
        for s1 in (1,-1):
            for s2 in (1,-1):
                v=np.zeros(3); v[a]=s1; v[b]=s2; V.append(v/np.sqrt(2))
    V=np.array(V)
    # sublattice graph on infinite lattice, mod 2
    def lab(m,n,s): return 3*((m%2)*2+(n%2))+s
    tris=set(); j3h=set()
    for m in range(2):
        for n in range(2):
            tris.add(tuple(sorted([lab(m,n,0),lab(m,n,1),lab(m,n,2)])))
            tris.add(tuple(sorted([lab(m+1,n,0),lab(m,n,1),lab(m+1,n-1,2)])))
    # J3h pairs: distance 1, midpoint not a site
    pts=[]
    for m in range(-3,4):
        for n in range(-3,4):
            for s in range(3): pts.append((m*A1+n*A2+SUB[s],lab(m,n,s)))
    P=np.array([p for p,_ in pts]); L=[l for _,l in pts]
    for a in range(len(pts)):
        for b in range(len(pts)):
            d=np.linalg.norm(P[a]-P[b])
            if abs(d-1)<1e-6:
                mid=(P[a]+P[b])/2
                if np.min(np.linalg.norm(P-mid,axis=1))>1e-6:
                    j3h.add(tuple(sorted([L[a],L[b]])))
    tris=list(tris); j3h=list(j3h)
    assign=[-1]*12
    def ok():
        for t in tris:
            if all(assign[x]>=0 for x in t):
                if np.linalg.norm(sum(V[assign[x]] for x in t))>1e-9: return False
        for (a,b) in j3h:
            if assign[a]>=0 and assign[b]>=0 and np.linalg.norm(V[assign[a]]+V[assign[b]])>1e-9: return False
        return True
    def bt(k,used):
        if k==12: return True
        for v in range(12):
            if v in used: continue
            assign[k]=v
            if ok() and bt(k+1,used|{v}): return True
            assign[k]=-1
        return False
    assert bt(0,frozenset())
    return V[assign], tris, j3h

def spinor(n):
    th=np.arccos(np.clip(n[2],-1,1)); ph=np.arctan2(n[1],n[0])
    return np.array([np.cos(th/2), np.exp(1j*ph)*np.sin(th/2)])

def classical_fields(cl,vecs,S=0.5):
    """A_ij=S(z_i^up z_j^dn - z_i^dn z_j^up), B_ij=S conj(z_i).z_j for each bond (i,j)."""
    Z=np.array([spinor(vecs[cl.sub12(i)]) for i in range(cl.N)])
    A=np.array([S*(Z[i,0]*Z[j,1]-Z[i,1]*Z[j,0]) for i,j in cl.bonds])
    B=np.array([S*np.vdot(Z[i],Z[j]) for i,j in cl.bonds])
    return A,B

def mf_matrix(cl,A,B,lam,J=1.0):
    N=cl.N; h=np.zeros((N,N),complex); D=np.zeros((N,N),complex)
    for k,(i,j) in enumerate(cl.bonds):
        h[j,i]+=J*B[k]/2; h[i,j]+=J*np.conj(B[k])/2
        D[i,j]+=-J*A[k]/2; D[j,i]-=-J*A[k]/2
    h+=lam*np.eye(N)
    M=np.block([[h,D],[D.conj().T,h.T]])
    return M

def bogoliubov(M):
    """Para-diagonalize; return X,Y (particle eigvecs, v=(X;Y), v^dag eta v=1) and omegas."""
    n2=M.shape[0]; N=n2//2
    eta=np.diag(np.r_[np.ones(N),-np.ones(N)])
    # Colpa: M=K^dag K
    K=np.linalg.cholesky(M).conj().T   # M = K^dag K  (raises if not pos-def)
    W=K@eta@K.conj().T
    w,U=np.linalg.eigh(W)
    order=np.argsort(-w); w=w[order]; U=U[:,order]
    L=w  # first N positive
    Mt=eta@np.diag(L)  # diag(+|L|...)
    om=np.abs(L)
    T=np.linalg.solve(K,U@np.diag(np.sqrt(om)))
    return T[:N,:N],T[N:,:N],T,om[:N]

def expectations(cl,T):
    n2=T.shape[0]; N=n2//2
    P=np.diag(np.r_[np.ones(N),np.zeros(N)])
    G=T@P@T.conj().T
    Guu=G[:N,:N]; Gul=G[:N,N:]; Gll=G[N:,N:]
    Aexp=np.array([0.5*(Gul[i,j]-Gul[j,i]) for i,j in cl.bonds])
    Bexp=np.array([0.5*(Guu[j,i]+Gll[i,j]) for i,j in cl.bonds])
    n=np.real(np.diag(Guu)-1+np.diag(Gll))
    return Aexp,Bexp,n

def lam_min(cl,A,B):
    # smallest lam with M positive definite: bisection
    lo,hi=0.0,10.0
    for _ in range(60):
        mid=(lo+hi)/2
        try:
            np.linalg.cholesky(mf_matrix(cl,A,B,mid)); hi=mid
        except np.linalg.LinAlgError: lo=mid
    return hi

def solve_lambda(cl,A,B,S):
    lm=lam_min(cl,A,B)
    def nbar(lam):
        X,Y,T,om=bogoliubov(mf_matrix(cl,A,B,lam)); return expectations(cl,T)[2].mean()
    lo,hi=lm*(1+1e-12)+1e-12,lm+5
    for _ in range(80):
        mid=np.sqrt(lo*hi) if lo>0 else (lo+hi)/2
        if nbar(mid)>2*S: lo=mid
        else: hi=mid
    return (lo+hi)/2

def sbmft(cl,A,B,S,iters=200,mix=0.5,tol=1e-9,verbose=False):
    for it in range(iters):
        lam=solve_lambda(cl,A,B,S)
        X,Y,T,om=bogoliubov(mf_matrix(cl,A,B,lam))
        Ae,Be,n=expectations(cl,T)
        err=max(np.abs(Ae-A).max(),np.abs(Be-B).max())
        A=mix*Ae+(1-mix)*A; B=mix*Be+(1-mix)*B
        if verbose and it%10==0: print(it,err,lam,np.abs(A).mean(),np.abs(B).mean())
        if err<tol: break
    E=2*np.mean(np.abs(B)**2-np.abs(A)**2)
    return A,B,lam,E,err,om.min()

def pairing_F(cl,A,B,lam):
    X,Y,T,om=bogoliubov(mf_matrix(cl,A,B,lam))
    F=np.linalg.solve(X.conj().T,Y.conj().T)
    return F
