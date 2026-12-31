# Independent exact diagonalization of the t-t'-J model on the same cylinder geometry
# (r = a*(1,0)+b*(1,-1), b mod W, open in a), Sz=0 (or given) sector. No TeNPy used.
import sys, numpy as np, itertools, json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def bonds(L,W,tp,U,t=1.0):
    J=0. if U<=0 else 4*t*t/U; Jp=0. if U<=0 else 4*tp*tp/U
    out=[]
    idx=lambda a,b: a*W+(b%W)
    for a in range(L):
        for b in range(W):
            for da,db,tt,JJ in ((1,0,t,J),(1,-1,t,J),(2,-1,tp,Jp)):
                if a+da<L: out.append((idx(a,b),idx(a+da,b+db),tt,JJ))
    return out
def popcount(x):
    x=x.copy(); c=np.zeros_like(x)
    while np.any(x): c+=x&1; x>>=1
    return c
def ed(L,W,tp,U,nh,nup=None,k=1):
    N=L*W; ne=N-nh; nup=ne//2 if nup is None else nup; ndn=ne-nup
    ups=[];dns=[]
    for occ in itertools.combinations(range(N),ne):
        for u in itertools.combinations(occ,nup):
            us=sum(1<<i for i in u); ds=sum(1<<i for i in occ)-us
            ups.append(us); dns.append(ds)
    up=np.array(ups,dtype=np.int64); dn=np.array(dns,dtype=np.int64)
    key=up*(1<<N)+dn; order=np.argsort(key); up,dn,key=up[order],dn[order],key[order]
    D=len(up); rows=[];cols=[];vals=[]
    diag=np.zeros(D)
    occ=up|dn
    for (i,j,tt,JJ) in bonds(L,W,tp,U):
        lo,hi=min(i,j),max(i,j)
        between=((1<<hi)-1)^((1<<(lo+1))-1)
        sgn=np.where(popcount(occ&between)%2==0,1.,-1.)
        for s,(A,B) in enumerate(((up,dn),(dn,up))):
            for (p,q) in ((i,j),(j,i)):   # hop from p to q: -t c^dag_q c_p
                m=((A>>p)&1).astype(bool) & ~(((occ>>q)&1).astype(bool))
                if tt!=0 and m.any():
                    An=A[m]^(1<<p)^(1<<q); Bn=B[m]
                    nk=(An*(1<<N)+Bn) if s==0 else (Bn*(1<<N)+An)
                    r=np.searchsorted(key,nk)
                    rows.append(r); cols.append(np.nonzero(m)[0]); vals.append(-tt*sgn[m])
        if JJ!=0:
            ui=(up>>i)&1; uj=(up>>j)&1; di=(dn>>i)&1; dj=(dn>>j)&1
            szi=(ui-di)/2; szj=(uj-dj)/2; ni=ui+di; nj=uj+dj
            diag+=JJ*(szi*szj-ni*nj/4)
            # S+_i S-_j + h.c. : flip up_j,dn_i -> dn_j,up_i ; sign: exchange of two fermions -> net sign handled below
            m=(uj&di).astype(bool)
            for (mm,src,dst) in ((m,j,i),(((ui&dj)).astype(bool),i,j)):
                if mm.any():
                    Un=up[mm]^(1<<src)^(1<<dst); Dn=dn[mm]^(1<<src)^(1<<dst)
                    r=np.searchsorted(key,Un*(1<<N)+Dn)
                    # S+_dst S-_src = c^dag_{dst,up} c_{dst,dn} c^dag_{src,dn} c_{src,up}: both hops cross same 'between' set
                    # with single occupancy on each site, the two strings cancel; on-site factors give +1.
                    rows.append(r); cols.append(np.nonzero(mm)[0]); vals.append(np.full(mm.sum(),JJ/2))
    rows.append(np.arange(D)); cols.append(np.arange(D)); vals.append(diag)
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(D,D)).tocsr()
    assert abs(H-H.T).max()<1e-12
    w=eigsh(H,k=k,which='SA',return_eigenvectors=False,tol=1e-12)
    return D,np.sort(w)
if __name__=="__main__":
    L,W,tp,U,nh=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5])
    D,w=ed(L,W,tp,U,nh,k=3)
    print(json.dumps(dict(L=L,W=W,tp=tp,U=U,nh=nh,dim=D,E=list(map(float,w)))))
