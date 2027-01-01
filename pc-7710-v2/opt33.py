# Lower bound v2: 3x3 cluster with bond weights (we perimeter, wm=(1-4we)/2 centre) and FREE D4-symmetric site splitting
# of the on-site parts W*n_s and -p_s (per-translate site weights must sum to 4 over the 9 positions).
# K = sum_b w_b (T_b - W n_i n_j) + sum_s ( W a_s n_s - b_s p_s ),  sum over positions of a = sum of b = 4.
# Bond-local (published): a = b = (4wm, wm+2we, 2we) for (centre, edge-mid, corner).
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
import sys, itertools, json, time, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
ns=9
idx=lambda x,y:3*x+y
cls=[0 if (x,y)==(1,1) else (1 if (x==1 or y==1) else 2) for x in range(3) for y in range(3)]   # 0 centre,1 edge-mid,2 corner
bonds=[]
for x in range(3):
    for y in range(3):
        if x+1<3: bonds.append((idx(x,y),idx(x+1,y),'m' if y==1 else 'e'))
        if y+1<3: bonds.append((idx(x,y),idx(x,y+1),'m' if x==1 else 'e'))
def popc(z): return bin(z).count('1')
cache={}
def pieces(Nu,Nd):
    if (Nu,Nd) in cache: return cache[(Nu,Nd)]
    ups=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nu)]
    dns=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nd)]
    iu={u:k for k,u in enumerate(ups)}; idn={d:k for k,d in enumerate(dns)}
    nU,nD=len(ups),len(dns); dim=nU*nD
    nu=np.array([[u>>i&1 for i in range(ns)] for u in ups]); nd=np.array([[d>>i&1 for i in range(ns)] for d in dns])
    n=(nu[:,None,:]+nd[None,:,:]).reshape(dim,ns)
    p=(n==1).astype(float)
    nn={c:sum(n[:,i]*n[:,j] for (i,j,cc) in bonds if cc==c).astype(float) for c in 'me'}
    ncls=[n[:,[s for s in range(ns) if cls[s]==k]].sum(1).astype(float) for k in range(3)]
    pcls=[p[:,[s for s in range(ns) if cls[s]==k]].sum(1) for k in range(3)]
    hop={}
    for c in 'me':
        R=[];C=[];Vv=[]
        for states,index,isup in ((ups,iu,True),(dns,idn,False)):
            r=[];cc_=[];v=[]
            for (i,j,bc) in bonds:
                if bc!=c: continue
                a_,b_=min(i,j),max(i,j); mask=((1<<b_)-1)^((1<<(a_+1))-1)
                for k,s in enumerate(states):
                    for (x,y) in ((a_,b_),(b_,a_)):
                        if s>>y&1 and not s>>x&1:
                            r.append(index[s^(1<<y)^(1<<x)]); cc_.append(k); v.append(-1.0*(-1 if popc(s&mask)%2 else 1))
            r=np.array(r,dtype=np.int64); cc_=np.array(cc_,dtype=np.int64); v=np.array(v)
            if len(r)==0: continue
            if isup: R.append((r[:,None]*nD+np.arange(nD)).ravel()); C.append((cc_[:,None]*nD+np.arange(nD)).ravel()); Vv.append(np.repeat(v,nD))
            else: R.append((np.arange(nU)[:,None]*nD+r).ravel()); C.append((np.arange(nU)[:,None]*nD+cc_).ravel()); Vv.append(np.tile(v,nU))
        hop[c]=coo_matrix((np.concatenate(Vv),(np.concatenate(R),np.concatenate(C))),shape=(dim,dim)).tocsr() if R else None
    cache[(Nu,Nd)]=(dim,nn,ncls,pcls,hop); return cache[(Nu,Nd)]
def params(x):
    we,da0,da1,db0,db1=x[:5]
    wm=(1-4*we)/2
    base=np.array([4*wm,wm+2*we,2*we])
    a=base+np.array([da0,da1,-(da0+4*da1)/4]); b=base+np.array([db0,db1,-(db0+4*db1)/4])
    return we,wm,a,b
def nnw(x):
    # separate weights for the -W n n part (defaults to the hopping weights)
    if len(x)>5: wen=x[5]; return (1-4*wen)/2, wen
    we=x[0]; return (1-4*we)/2, we
def K(Nu,Nd,x,W):
    dim,nn,ncls,pcls,hop=pieces(Nu,Nd); we,wm,a,b=params(x); wmn,wen=nnw(x)
    diag=-W*(wmn*nn['m']+wen*nn['e'])+sum(W*a[k]*ncls[k]-b[k]*pcls[k] for k in range(3))
    H=coo_matrix((diag,(np.arange(dim),np.arange(dim))),shape=(dim,dim)).tocsr()
    if hop['m'] is not None: H=H+wm*hop['m']
    if hop['e'] is not None: H=H+we*hop['e']
    return H
def lmin(Nu,Nd,x,W):
    H=K(Nu,Nd,x,W)
    if H.shape[0]<=1500: return float(np.linalg.eigvalsh(H.toarray())[0])
    return float(eigsh(H,k=1,which="SA",tol=1e-9)[0][0])
def allsectors(): return [(u,d) for u in range(ns+1) for d in range(u,ns+1) if (u,d) not in [(0,0),(ns,ns)]]
def wcoef_ok(x):
    # monotonicity: W-coefficient  -sum w_b n_i n_j + sum a_s n_s >= 0 on all configurations
    we,wm,a,b=params(x); wmn,wen=nnw(x); worst=np.inf
    for conf in itertools.product((0,1,2),repeat=ns):
        v=sum(a[cls[s]]*conf[s] for s in range(ns))-sum((wmn if c=='m' else wen)*conf[i]*conf[j] for (i,j,c) in bonds)
        worst=min(worst,v)
    return worst
if __name__=="__main__":
    W=float(sys.argv[1]); secs=[(4,5),(3,6),(4,4),(5,5),(3,5),(4,6),(3,4),(5,6),(2,7),(2,6),(6,6),(3,3)]
    def obj(x):
        t=min(lmin(u,d,x,W) for (u,d) in secs); print(json.dumps(dict(x=list(map(float,x)),minl=t)),flush=True); return -t
    x0=np.array(json.loads(sys.argv[3])) if len(sys.argv)>3 else np.array([0.104,0,0,0,0])
    k=len(x0)
    res=minimize(obj,x0,method="Nelder-Mead",options=dict(maxfev=int(sys.argv[2]) if len(sys.argv)>2 else 150,initial_simplex=[x0]+[x0+np.eye(k)[i]*0.02 for i in range(k)],xatol=1e-5,fatol=1e-7))
    print("BEST",json.dumps(dict(x=list(map(float,res.x)),minl=-res.fun,W=W)),flush=True)
