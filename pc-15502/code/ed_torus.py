# Exact diagonalization of the t-t'-J model on a 2D torus Z^2/(L1,L2) of the square lattice with
# t on (1,0),(0,1) and t' on the (1,1) diagonal (PC-15502 geometry). Matrix-free Lanczos (scipy eigsh), Sz-resolved.
# Measures S(q)=N^-1 sum_ij e^{iq(ri-rj)} <S_i.S_j>, averaged over the degenerate ground manifold, and total spin.
import sys, json, itertools, numpy as np, time, argparse
from scipy.sparse.linalg import eigsh, LinearOperator
from math import comb
def cluster(L1,L2):
    L1=np.array(L1); L2=np.array(L2); A=np.array([L1,L2]).T; N=int(round(abs(np.linalg.det(A))))
    Ainv=np.linalg.inv(A)
    def red(r):
        f=Ainv@np.array(r,float); f=f-np.floor(f+1e-9); return tuple(np.round(A@f).astype(int))
    sites=[];seen={}
    R=max(abs(L1).max(),abs(L2).max())*2
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            r=red((x,y))
            if r not in seen: seen[r]=len(sites); sites.append(r)
    assert len(sites)==N,(len(sites),N)
    return N,sites,seen,red
def bonds(L1,L2,tp,U,t=1.0):
    N,sites,seen,red=cluster(L1,L2)
    J=0. if U<=0 else 4*t*t/U; Jp=0. if U<=0 else 4*tp*tp/U
    out=[];pairs=set()
    for i,r in enumerate(sites):
        for d,tt,JJ in (((1,0),t,J),((0,1),t,J),((1,1),tp,Jp)):
            j=seen[red((r[0]+d[0],r[1]+d[1]))]
            assert j!=i; p=(min(i,j),max(i,j),d)
            out.append((i,j,tt,JJ))
            pk=(min(i,j),max(i,j))
            assert pk not in pairs,("duplicate bond",pk); pairs.add(pk)
    return N,sites,out
def popcount(x):
    x=x.copy(); c=np.zeros(x.shape,dtype=np.int64)
    while np.any(x): c+=x&1; x>>=1
    return c
class TJ:
    def __init__(s,L1,L2,tp,U,nh,twoSz=None):
        s.N,s.sites,s.bonds=bonds(L1,L2,tp,U); N=s.N; ne=N-nh
        if twoSz is None: twoSz=ne%2
        nup=(ne+twoSz)//2
        ups=[];dns=[]
        for occ in itertools.combinations(range(N),ne):
            om=sum(1<<i for i in occ)
            for u in itertools.combinations(occ,nup):
                us=sum(1<<i for i in u); ups.append(us); dns.append(om^us)
        up=np.array(ups,dtype=np.int64); dn=np.array(dns,dtype=np.int64)
        key=up*(1<<N)+dn; o=np.argsort(key); s.up,s.dn,s.key=up[o],dn[o],key[o]
        s.D=len(s.up); s.occ=s.up|s.dn
        s.diag=np.zeros(s.D); s.hops=[]; s.flips=[]
        for (i,j,tt,JJ) in s.bonds:
            lo,hi=min(i,j),max(i,j); between=((1<<hi)-1)^((1<<(lo+1))-1)
            sg=np.where(popcount(s.occ&between)%2==0,1.,-1.)
            if tt!=0:
                for spin in (0,1):
                    A=s.up if spin==0 else s.dn; B=s.dn if spin==0 else s.up
                    for (p,q) in ((i,j),(j,i)):
                        m=np.nonzero(((A>>p)&1).astype(bool) & ~(((s.occ>>q)&1).astype(bool)))[0]
                        An=A[m]^(1<<p)^(1<<q); Bn=B[m]
                        nk=(An*(1<<N)+Bn) if spin==0 else (Bn*(1<<N)+An)
                        r=np.searchsorted(s.key,nk).astype(np.int32)
                        s.hops.append((m.astype(np.int32),r,(-tt*sg[m]).astype(np.float32)))
            if JJ!=0:
                ui=(s.up>>i)&1; uj=(s.up>>j)&1; di=(s.dn>>i)&1; dj=(s.dn>>j)&1
                s.diag+=JJ*((ui-di)*(uj-dj)/4-(ui+di)*(uj+dj)/4)
                for (mm) in ((uj&di).astype(bool),(ui&dj).astype(bool)):
                    m=np.nonzero(mm)[0]
                    Un=s.up[m]^(1<<i)^(1<<j); Dn=s.dn[m]^(1<<i)^(1<<j)
                    r=np.searchsorted(s.key,Un*(1<<N)+Dn).astype(np.int32)
                    s.hops.append((m.astype(np.int32),r,np.full(len(m),JJ/2,dtype=np.float32)))
    def matvec(s,v):
        v=np.asarray(v).ravel(); w=s.diag*v
        for (m,r,val) in s.hops: np.add.at(w,r,val*v[m]) if False else None
        for (m,r,val) in s.hops: w+=np.bincount(r,weights=val*v[m],minlength=s.D)
        return w
    def ground(s,k=4):
        Hop=LinearOperator((s.D,s.D),matvec=s.matvec,dtype=float)
        w,V=eigsh(Hop,k=min(k,s.D-2),which='SA',tol=1e-10)
        o=np.argsort(w); return w[o],V[:,o]
    def SS(s,v):
        N=s.N; M=np.zeros((N,N))
        sz=[(((s.up>>i)&1)-((s.dn>>i)&1))/2 for i in range(N)]
        for i in range(N):
            for j in range(N):
                if i==j:
                    n=((s.up>>i)&1)+((s.dn>>i)&1); M[i,i]=0.75*np.dot(v*v,n); continue
                zz=np.dot(v*v,sz[i]*sz[j])
                # S^+_i S^-_j : requires dn at i, up at j -> up at i, dn at j (same-site singly occupied, sign +1)
                m=np.nonzero((((s.dn>>i)&1)&((s.up>>j)&1)).astype(bool))[0]
                Un=s.up[m]^(1<<i)^(1<<j); Dn=s.dn[m]^(1<<i)^(1<<j)
                r=np.searchsorted(s.key,Un*(1<<N)+Dn)
                pm=np.dot(v[r],v[m])
                M[i,j]=zz+pm   # <S+S-+S-S+>/2 = pm (real symmetric GS): (pm_ij+pm_ji)/2, pm_ji=pm_ij by symmetry of SS
        M=(M+M.T)/2
        return M
if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("--L1",default="3,3"); ap.add_argument("--L2",default="3,-3")
    ap.add_argument("--tp",type=float); ap.add_argument("--U",type=float,default=0); ap.add_argument("--nh",type=int)
    ap.add_argument("--twoSz",type=int,default=None); ap.add_argument("--out",default=None)
    a=ap.parse_args(); t0=time.time()
    L1=tuple(map(int,a.L1.split(','))); L2=tuple(map(int,a.L2.split(',')))
    h=TJ(L1,L2,a.tp,a.U,a.nh,a.twoSz)
    w,V=h.ground(4)
    deg=[k for k in range(len(w)) if w[k]-w[0]<1e-7]
    Ms=[h.SS(V[:,k]) for k in deg]; M=sum(Ms)/len(Ms)
    R=np.array(h.sites,float)
    S2=float(M.sum()); Stot=(-1+np.sqrt(1+4*S2))/2
    # S(q) on the cluster's allowed momenta along the (th,th) family and all allowed q
    A=np.array([L1,L2]).T.astype(float); B=2*np.pi*np.linalg.inv(A).T   # reciprocal of superlattice
    qs={}
    for m1 in range(-6,7):
        for m2 in range(-6,7):
            q=B@np.array([m1,m2]); q=np.mod(q+1e-9,2*np.pi)-1e-9
            qs[(round(q[0],6),round(q[1],6))]=q
    Sq={}
    for k,q in qs.items():
        ph=np.exp(1j*(R@q)); Sq[k]=float(np.real(ph.conj()@M@ph))/h.N
    best=max(Sq,key=Sq.get)
    rec=dict(L1=L1,L2=L2,N=h.N,tp=a.tp,U=a.U,nh=a.nh,twoSz=a.twoSz,dim=h.D,E=list(map(float,w)),ndeg=len(deg),
             S2=S2,Stot=float(Stot),qpeak=list(best),Speak=Sq[best],Sq=[[k[0],k[1],v] for k,v in sorted(Sq.items())],t=round(time.time()-t0,1))
    print(json.dumps({k:v for k,v in rec.items() if k!='Sq'}),flush=True)
    if a.out:
        with open(a.out,"a") as f: f.write(json.dumps(rec)+"\n")
