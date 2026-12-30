
# Untrusted candidate generator (numpy/scipy). Produces D4-orbit-representative integer
# Perron vectors for hard-core boson box operators. The verifier checks them exactly.
import sys, itertools, zlib, struct, json, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from math import comb
OUT=sys.argv[1]
def images(c,l):
    xs=[(p//l,p%l) for p in c]; m=l-1
    fs=[lambda x,y:(x,y),lambda x,y:(m-x,y),lambda x,y:(x,m-y),lambda x,y:(m-x,m-y),
        lambda x,y:(y,x),lambda x,y:(m-y,x),lambda x,y:(y,m-x),lambda x,y:(m-y,m-x)]
    return [tuple(sorted(a*l+b for a,b in (f(x,y) for x,y in xs))) for f in fs]
def colex(c):
    return sum(comb(ci,i+1) for i,ci in enumerate(c))
def build(l,k):
    N=l*l; M=comb(N,k)
    combs=np.array(list(itertools.combinations(range(N),k)),dtype=np.int64)
    ranks=np.zeros(len(combs),dtype=np.int64)
    for i in range(k):
        # comb(ci, i+1) vectorized
        ci=combs[:,i]; r=np.ones(len(ci),dtype=np.float64)
        val=np.zeros(len(ci),dtype=np.int64)
        from scipy.special import comb as scomb
        val=np.round(scomb(ci,i+1,exact=False)).astype(np.int64)
        ranks+=val
    X=combs//l; Y=combs%l
    rows=[];cols=[];diag=np.zeros(M)
    for i in range(k):
        for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
            nx=X[:,i]+dx; ny=Y[:,i]+dy
            inside=(nx>=0)&(nx<l)&(ny>=0)&(ny<l)
            new=combs.copy(); new[:,i]=np.where(inside,nx*l+ny,combs[:,i])
            coll=np.zeros(len(combs),bool)
            for j in range(k):
                if j!=i: coll|=(new[:,j]==new[:,i])
            diag[ranks]+=inside
            ok=inside&~coll
            s=np.sort(new[ok],axis=1)
            rr=np.zeros(len(s),dtype=np.int64)
            for c in range(k): rr+=np.round(scomb(s[:,c],c+1,exact=False)).astype(np.int64)
            rows.append(ranks[ok]); cols.append(rr)
    r=np.concatenate(rows); c=np.concatenate(cols)
    A=sp.csr_matrix((-np.ones(len(r)),(r,c)),shape=(M,M))+sp.diags(diag)
    if M<2000:
        w,V=np.linalg.eigh(A.toarray()); e=w[0]; v=V[:,0]
    else:
        w,V=sla.eigsh(A,k=1,which='SA',tol=1e-13); e=w[0]; v=V[:,0]
    v=np.abs(v); v/=v.max()
    return e,v,combs,ranks
meta={}
for arg in sys.argv[2:]:
    l,k=map(int,arg.split(','))
    e,v,combs,ranks=build(l,k)
    vals=[]
    for c,rk in zip(map(tuple,combs.tolist()),ranks.tolist()):
        im=images(c,l)
        if c==min(im):
            ims=set(im); avg=sum(v[colex(t)] for t in ims)/len(ims)
            vals.append(max(1,int(round(avg*(1<<30)))))
    raw=struct.pack('<%dI'%len(vals),*vals)
    open(f'{OUT}/box_l{l}_k{k}.bin','wb').write(zlib.compress(raw,9))
    meta[arg]=float(e)
    print(l,k,len(combs),len(vals),repr(float(e)),flush=True)
json.dump(meta,open(f'{OUT}/float_energies_{sys.argv[2]}.json','w'),indent=1)
