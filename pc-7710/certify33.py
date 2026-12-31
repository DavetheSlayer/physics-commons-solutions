# Rigorous positivity certificate for the 3x3 cluster operator K (PC-7710, U=8).
# K = sum_b w_b [ T_b - W n_i n_j + W (n_i+n_j) - (p_i+p_j) ], bond-local splitting (Kuang's h_ij), D4-symmetric weights:
#   middle bonds (centre-edge) wm = (1-4 we)/2, perimeter bonds we.  Translates of the 3x3 block cover every lattice bond with weight 1.
# Exact integer arithmetic: K_int = Q*S*K with we=a/b (S makes all weights integers), W=P/Q.
# Each (Nu,Nd) sector is block-diagonalised with the abelian group {id, R180, Mx, My} via UNNORMALISED integer orbit sums B
# (columns orthogonal, full rank), so K >= 0 on the sector  <=>  B^T K B >= 0 for each character (congruence).
# B^T K B is an exact integer matrix (checked < 2^53). Positive definiteness is certified by floating-point Cholesky of
# (A - c I) with Rump's bound  c >= 2*[ gamma_{n+1}/(1-2gamma_{n+1}) tr(A) + 4(n+1)(2(n+1)+max A_ii) eta ]  (safety factor 2),
# S.M. Rump, BIT 46 (2006) 433-452, Thm. 2.3 / Cor. 2.4.  Success => lambda_min(A) > 0 strictly.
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

def sector(Nu,Nd,wint,Pw,Qw):
    ups=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nu)]
    dns=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nd)]
    iu={u:k for k,u in enumerate(ups)}; idn={d:k for k,d in enumerate(dns)}
    nU,nD=len(ups),len(dns); dim=nU*nD
    nu=np.array([[u>>i&1 for i in range(ns)] for u in ups],dtype=np.int64)
    nd=np.array([[d>>i&1 for i in range(ns)] for d in dns],dtype=np.int64)
    diag=np.zeros((nU,nD),dtype=np.int64)
    for (i,j,c) in bonds:
        w=wint[c]
        ni=nu[:,i][:,None]+nd[:,i][None,:]; nj=nu[:,j][:,None]+nd[:,j][None,:]
        diag+=w*(-Pw*ni*nj+Pw*(ni+nj)-Qw*((ni==1).astype(np.int64)+(nj==1).astype(np.int64)))
    R=[np.arange(dim)];C=[np.arange(dim)];Vv=[diag.ravel()]
    def hops(states,index):
        r=[];c_=[];v=[]
        for (i,j,c) in bonds:
            a,b=min(i,j),max(i,j); mask=((1<<b)-1)^((1<<(a+1))-1)
            for k,s in enumerate(states):
                for (x,y) in ((a,b),(b,a)):
                    if s>>y&1 and not s>>x&1:
                        r.append(index[s^(1<<y)^(1<<x)]); c_.append(k); v.append(-Qw*wint[c]*(-1 if popc(s&mask)%2 else 1))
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

if __name__=="__main__":
    we=F(sys.argv[1]); W=F(sys.argv[2]); out=sys.argv[3] if len(sys.argv)>3 else None
    wm=(1-4*we)/2
    S=lcm(we.denominator,wm.denominator)
    wint={'m':int(wm*S),'e':int(we*S)}
    Pw,Qw=W.numerator,W.denominator
    print(f"we={we} wm={wm} S={S} W={W} wint={wint}",flush=True)
    allok=True; res=[]
    for Nu in range(ns+1):
        for Nd in range(Nu,ns+1):
            if (Nu,Nd) in [(0,0),(ns,ns)]: continue
            if os.environ.get('ONLY') and f"{Nu},{Nd}" not in os.environ['ONLY'].split(';'): continue
            t0=time.time()
            K,Bs=sector(Nu,Nd,wint,Pw,Qw)
            for ci,B in enumerate(Bs):
                if B.shape[1]==0: continue
                A=(B.T@(K@B)).toarray()
                assert np.max(np.abs(A))<2**52 and np.all(A==np.round(A))
                A=(A+A.T)/2
                lam=float(np.linalg.eigvalsh(A)[0]) if A.shape[0]<=600 else None
                ok,c,tr=rump_certify(A)
                allok&=ok
                res.append(dict(Nu=Nu,Nd=Nd,char=ci,n=A.shape[0],ok=ok,c=c,lam_unnorm=lam))
                print(json.dumps(res[-1]),flush=True)
                del A
            print(f"sector ({Nu},{Nd}) done {time.time()-t0:.0f}s",flush=True)
    print("ALL_POSITIVE_DEFINITE" if allok else "FAILED",flush=True)
    if out: json.dump(dict(we=str(we),W=str(W),all_ok=bool(allok),blocks=res),open(out,"w"),indent=1)
