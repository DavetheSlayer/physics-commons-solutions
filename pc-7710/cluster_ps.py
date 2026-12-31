# Cluster positivity test for complete phase separation in the extended Hubbard model at U=8.
# K_C = sum_b w_b [ T_b - W n_i n_j + W(n_i+n_j) - (p_i+p_j) ]  (bond-local splitting of site terms; Kuang's h_ij)
# Complete PS at W  <=  K_C >= 0 on every particle-number sector (translates of C cover each bond with total weight 1).
import numpy as np, itertools, sys, json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import comb

def sector_basis(ns,Nu,Nd):
    ups=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nu)]
    dns=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nd)]
    return ups,dns

def popc(x): return bin(x).count("1")

def build(ns,bonds,W,Nu,Nd,t=1.0):
    # bonds: list of (i,j,w). modes: up i -> bit i of u ; down i -> bit i of d. Ordering: all up modes first, then down.
    ups,dns=sector_basis(ns,Nu,Nd)
    iu={u:k for k,u in enumerate(ups)}; idn={d:k for k,d in enumerate(dns)}
    nU,nD=len(ups),len(dns); dim=nU*nD
    U=np.array(ups,dtype=np.int64); D=np.array(dns,dtype=np.int64)
    # diagonal
    nu=((U[:,None]>>np.arange(ns))&1); nd=((D[:,None]>>np.arange(ns))&1)   # (nU,ns),(nD,ns)
    diag=np.zeros((nU,nD))
    for (i,j,w) in bonds:
        ni=nu[:,i][:,None]+nd[:,i][None,:]; nj=nu[:,j][:,None]+nd[:,j][None,:]
        pi=(ni==1).astype(float); pj=(nj==1).astype(float)
        diag+=w*(-W*ni*nj+W*(ni+nj)-(pi+pj))
    rows=[np.arange(dim)]; cols=[np.arange(dim)]; vals=[diag.ravel()]
    # hopping within one species: sign = (-1)^(occupied modes strictly between i and j in same species) (other species block passes in pairs -> no sign since c^dag c is even)
    def hops(states,index):
        r=[];c=[];v=[]
        for (i,j,w) in bonds:
            a,b=min(i,j),max(i,j); mask=((1<<b)-1)^((1<<(a+1))-1)
            for k,s in enumerate(states):
                for (x,y) in ((a,b),(b,a)):
                    if (s>>y)&1 and not (s>>x)&1:
                        s2=s^(1<<y)^(1<<x); sg=-1 if popc(s&mask)%2 else 1
                        r.append(index[s2]); c.append(k); v.append(-t*w*sg)
        return np.array(r,dtype=np.int64),np.array(c,dtype=np.int64),np.array(v)
    ru,cu,vu=hops(ups,iu); rd,cd,vd=hops(dns,idn)
    # up hop acts on first tensor factor
    for (r,c,v) in [(ru,cu,vu)]:
        if len(r):
            R=(r[:,None]*nD+np.arange(nD)[None,:]).ravel(); C=(c[:,None]*nD+np.arange(nD)[None,:]).ravel()
            rows.append(R); cols.append(C); vals.append(np.repeat(v,nD))
    if len(rd):
        R=(np.arange(nU)[:,None]*nD+rd[None,:]).ravel(); C=(np.arange(nU)[:,None]*nD+cd[None,:]).ravel()
        rows.append(R); cols.append(C); vals.append(np.tile(vd,nU))
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(dim,dim)).tocsr()
    return H

def lmin(ns,bonds,W,dense_max=2500,skip_trivial=True):
    best=(np.inf,None)
    for Nu in range(ns+1):
        for Nd in range(Nu,ns+1):     # spin flip symmetry
            if skip_trivial and ((Nu,Nd)==(0,0) or (Nu,Nd)==(ns,ns)): continue
            H=build(ns,bonds,W,Nu,Nd)
            if H.shape[0]<=dense_max: e=np.linalg.eigvalsh(H.toarray())[0]
            else: e=eigsh(H,k=1,which="SA",tol=1e-10)[0][0]
            if e<best[0]: best=(e,(Nu,Nd))
    return best

def threshold(ns,bonds,lo=1.5,hi=3.0,tol=1e-5):
    # smallest W with lmin>=0 (monotone in W)
    while hi-lo>tol:
        m=(lo+hi)/2
        if lmin(ns,bonds,m)[0]>=-1e-12: hi=m
        else: lo=m
    return hi

def grid_cluster(Lx,Ly,wfun):
    idx=lambda x,y:x*Ly+y
    bonds=[]
    for x in range(Lx):
        for y in range(Ly):
            if x+1<Lx: bonds.append((idx(x,y),idx(x+1,y),wfun('x',x,y)))
            if y+1<Ly: bonds.append((idx(x,y),idx(x,y+1),wfun('y',x,y)))
    return Lx*Ly,bonds
