# v2: rigorous positivity certificate for the 3x3 cluster operator with GENERAL D4-symmetric splitting (PC-7710, U=8).
# K = sum_b [ wT_b T_b - W wN_b n_i n_j ] + sum_s [ W a_s n_s - b_s p_s ]
#   hopping weights wT: centre bonds (1-4 weT)/2, perimeter weT;  n n weights wN: centre (1-4 weN)/2, perimeter weN;
#   site weights a, b on classes (centre, edge-mid, corner), each summing to 4 over the 9 positions (a_c + 4 a_e + 4 a_k = 4).
# Translates of the block then reproduce sum_bonds h_ij exactly (Kuang's h_ij = T - W n n + W(n_i+n_j) - (p_i+p_j)).
# Exact integer arithmetic, Z2xZ2 orbit-sum reduction, Rump-verified Cholesky: as in certify33.py (v1).
import os
for _v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(_v,'1')
import sys, itertools, json, time
from fractions import Fraction as F
from math import lcm
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix

ns=9
def idx(x,y): return 3*x+y
def coords(i): return divmod(i,3)
bonds=[]
for x in range(3):
    for y in range(3):
        if x+1<3: bonds.append((idx(x,y),idx(x+1,y),'m' if y==1 else 'e'))
        if y+1<3: bonds.append((idx(x,y),idx(x,y+1),'m' if x==1 else 'e'))
perms={'id':lambda x,y:(x,y),'R180':lambda x,y:(2-x,2-y),'Mx':lambda x,y:(2-x,y),'My':lambda x,y:(x,2-y)}
P_site={g:[idx(*f(*coords(i))) for i in range(ns)] for g,f in perms.items()}
chars=[{'id':1,'R180':s1*s2,'Mx':s1,'My':s2} for s1 in (1,-1) for s2 in (1,-1)]
def popc(x): return bin(x).count('1')
def perm_species(mask,pi):
    occ=[i for i in range(ns) if mask>>i&1]
    img=[pi[i] for i in occ]
    inv=sum(1 for a in range(len(img)) for b in range(a+1,len(img)) if img[a]>img[b])
    return sum(1<<j for j in img), (-1 if inv%2 else 1)

CLS=[0 if (x,y)==(1,1) else (1 if (x==1 or y==1) else 2) for x in range(3) for y in range(3)]
def sector(Nu,Nd,wint,Pw,Qw):
    # wint: dict with integer-scaled weights: 'Tm','Te','Nm','Ne' and lists 'a','b' (already multiplied by S)
    ups=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nu)]
    dns=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nd)]
    iu={u:k for k,u in enumerate(ups)}; idn={d:k for k,d in enumerate(dns)}
    nU,nD=len(ups),len(dns); dim=nU*nD
    nu=np.array([[u>>i&1 for i in range(ns)] for u in ups],dtype=np.int64)
    nd=np.array([[d>>i&1 for i in range(ns)] for d in dns],dtype=np.int64)
    diag=np.zeros((nU,nD),dtype=np.int64)
    for (i,j,c) in bonds:
        ni=nu[:,i][:,None]+nd[:,i][None,:]; nj=nu[:,j][:,None]+nd[:,j][None,:]
        diag+=-Pw*wint['N'+c]*ni*nj
    for sidx in range(ns):
        nsit=nu[:,sidx][:,None]+nd[:,sidx][None,:]
        diag+=Pw*wint['a'][CLS[sidx]]*nsit-Qw*wint['b'][CLS[sidx]]*(nsit==1).astype(np.int64)
    R=[np.arange(dim)];C=[np.arange(dim)];Vv=[diag.ravel()]
    def hops(states,index):
        r=[];c_=[];v=[]
        for (i,j,c) in bonds:
            a,b=min(i,j),max(i,j); mask=((1<<b)-1)^((1<<(a+1))-1)
            for k,s in enumerate(states):
                for (x,y) in ((a,b),(b,a)):
                    if s>>y&1 and not s>>x&1:
                        r.append(index[s^(1<<y)^(1<<x)]); c_.append(k); v.append(-Qw*wint['T'+c]*(-1 if popc(s&mask)%2 else 1))
        return np.array(r,dtype=np.int64),np.array(c_,dtype=np.int64),np.array(v,dtype=np.int64)
    ru,cu,vu=hops(ups,iu); rd,cd,vd=hops(dns,idn)
    if len(ru): R.append((ru[:,None]*nD+np.arange(nD)).ravel()); C.append((cu[:,None]*nD+np.arange(nD)).ravel()); Vv.append(np.repeat(vu,nD))
    if len(rd): R.append((np.arange(nU)[:,None]*nD+rd).ravel()); C.append((np.arange(nU)[:,None]*nD+cd).ravel()); Vv.append(np.tile(vd,nU))
    K=coo_matrix((np.concatenate(Vv).astype(np.float64),(np.concatenate(R),np.concatenate(C))),shape=(dim,dim)).tocsr()
    K.sum_duplicates()
    assert np.max(np.abs(K.data))<2**40
    # symmetry images
    img={}
    for g in perms:
        uimg=[perm_species(u,P_site[g]) for u in ups]; dimg=[perm_species(d,P_site[g]) for d in dns]
        img[g]=(uimg,dimg)
    Bs=[]
    for ch in chars:
        cols={}
        seen=set()
        for ku in range(nU):
            for kd in range(nD):
                k=ku*nD+kd
                if k in seen: continue
                vec={}
                for g in perms:
                    (u2,su)=img[g][0][ku]; (d2,sd)=img[g][1][kd]
                    k2=iu[u2]*nD+idn[d2]; seen.add(k2)
                    vec[k2]=vec.get(k2,0)+ch[g]*su*sd
                vec={a:b for a,b in vec.items() if b!=0}
                if vec: cols[len(cols)]=vec
        rows=[];cc=[];vals=[]
        for j,vec in cols.items():
            for a,b in vec.items(): rows.append(a); cc.append(j); vals.append(b)
        Bs.append(csr_matrix((np.array(vals,dtype=np.float64),(rows,cc)),shape=(dim,len(cols))))
    assert sum(B.shape[1] for B in Bs)==dim, "symmetry blocks must span the sector"
    return K,Bs

u=2.0**-53; eta=2.0**-1074
def rump_certify(A):
    n=A.shape[0]
    if n==0: return True,0.0,0.0
    gam=(n+1)*u/(1-(n+1)*u)
    c=2*(gam/(1-2*gam)*np.trace(A)+4*(n+1)*(2*(n+1)+np.max(np.diag(A)))*eta)
    tr=float(np.trace(A))
    A[np.diag_indices(n)]-=c          # in place (A is a private copy); diagonal entries stay exactly representable up to rounding <= u|A_ii|, covered by the factor 2
    import scipy.linalg as sla
    try:
        sla.cholesky(A,lower=True,overwrite_a=True,check_finite=False); ok=True
    except np.linalg.LinAlgError:
        ok=False
    return ok,c,tr

def weights(weT,da0,da1,db0,db1,weN):
    wmT=(1-4*weT)/2; wmN=(1-4*weN)/2
    base=[4*wmT,wmT+2*weT,2*weT]          # bond-local splitting of the hopping weights (v1 choice when deltas = 0)
    a=[base[0]+da0,base[1]+da1,base[2]-(da0+4*da1)/4]
    b=[base[0]+db0,base[1]+db1,base[2]-(db0+4*db1)/4]
    return dict(Tm=wmT,Te=weT,Nm=wmN,Ne=weN,a=a,b=b)
def wcoef_min(w):
    # exact minimum over configurations of the W-coefficient  -sum wN n_i n_j + sum a_s n_s
    best=None
    for conf in itertools.product((0,1,2),repeat=ns):
        v=sum(w['a'][CLS[s]]*conf[s] for s in range(ns))-sum(w['N'+c]*conf[i]*conf[j] for (i,j,c) in bonds)
        best=v if best is None or v<best else best
    return best
if __name__=="__main__":
    prm=[F(x) for x in sys.argv[1].split(',')]; W=F(sys.argv[2]); out=sys.argv[3] if len(sys.argv)>3 else None
    w=weights(*prm)
    assert w['a'][0]+4*w['a'][1]+4*w['a'][2]==4 and w['b'][0]+4*w['b'][1]+4*w['b'][2]==4
    S=1
    for v in [w['Tm'],w['Te'],w['Nm'],w['Ne']]+w['a']+w['b']: S=lcm(S,v.denominator)
    wint={k:int(w[k]*S) for k in ['Tm','Te','Nm','Ne']}; wint['a']=[int(v*S) for v in w['a']]; wint['b']=[int(v*S) for v in w['b']]
    Pw,Qw=W.numerator,W.denominator
    wc=wcoef_min(w)
    print(f"params={[str(p) for p in prm]} W={W} S={S} weights={ {k:str(v) if not isinstance(v,list) else [str(x) for x in v] for k,v in w.items()} } Wcoef_min={wc}",flush=True)
    allok=True; res=[]
    for Nu in range(ns+1):
        for Nd in range(Nu,ns+1):
            if (Nu,Nd) in [(0,0),(ns,ns)]: continue
            t0=time.time()
            K,Bs=sector(Nu,Nd,wint,Pw,Qw)
            for ci,B in enumerate(Bs):
                if B.shape[1]==0: continue
                A=(B.T@(K@B)).toarray()
                assert np.max(np.abs(A))<2**52 and np.all(A==np.round(A))
                A=(A+A.T)/2
                ok,c,tr=rump_certify(A)
                allok&=ok
                res.append(dict(Nu=Nu,Nd=Nd,char=ci,n=A.shape[0],ok=ok,c=c))
                del A
            print(f"sector ({Nu},{Nd}) done {time.time()-t0:.0f}s ok_so_far={allok}",flush=True)
    print("ALL_POSITIVE_DEFINITE" if allok else "FAILED",flush=True)
    if out: json.dump(dict(params=[str(p) for p in prm],W=str(W),Wcoef_min=str(wc),all_ok=bool(allok),blocks=res),open(out,"w"),indent=1)
