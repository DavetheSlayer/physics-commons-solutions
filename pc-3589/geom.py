#!/usr/bin/env python3
"""Kagome torus geometry + config writer for ked."""
import numpy as np, itertools, json, math, sys
from fractions import Fraction

SUB = [(0,0),(1,0),(0,1)]          # half-coords of A,B,C in basis (a1/2,a2/2)
C0 = np.array([1,1])               # a hexagon centre (half coords)
R60 = np.array([[0,-1],[1,1]]); MIR = np.array([[0,1],[1,0]])
def pgroup():
    els=[np.eye(2,dtype=int)]
    gens=[R60,MIR]; changed=True
    while changed:
        changed=False
        for a in list(els):
            for g in gens:
                b=g@a
                if not any((b==e).all() for e in els): els.append(b); changed=True
    return els
PG = pgroup(); assert len(PG)==12
def metric(v):  # length^2 in units of a, v in cell coords
    x,y=v; return x*x+x*y+y*y

class Torus:
    def __init__(s,T1,T2,name=None):
        s.T=np.array([T1,T2],dtype=int); s.Nc=abs(int(round(np.linalg.det(s.T)))); s.N=3*s.Nc
        s.name=name or f"{s.N}:{tuple(T1)},{tuple(T2)}"
        s.Tinv=np.linalg.inv(s.T.astype(float))
        # enumerate cells
        cells=[]; keys={}
        rng=range(-2*s.Nc,2*s.Nc+1)
        for i in rng:
            for j in rng:
                k=s.ckey((i,j))
                if k not in keys: keys[k]=len(cells); cells.append((i,j))
                if len(cells)==s.Nc: break
            if len(cells)==s.Nc: break
        assert len(cells)==s.Nc
        s.cells=cells; s.cellidx=keys
        s.sites=[]; s.sidx={}
        for c,(i,j) in enumerate(cells):
            for t,(dx,dy) in enumerate(SUB):
                X=(2*i+dx,2*j+dy); s.sidx[s.hkey(X)]=len(s.sites); s.sites.append(X)
    def ckey(s,v):  # cell coords mod torus -> key
        f=np.array(v,float)@s.Tinv; f=f-np.floor(f+1e-9); return tuple(np.round(f*s.Nc).astype(int)%s.Nc)
    def hkey(s,X):
        X=np.array(X); sub=(int(X[0])%2,int(X[1])%2); assert sub!=(1,1)
        cell=((X[0]-sub[0])//2,(X[1]-sub[1])//2); return (s.ckey(cell),sub)
    def site(s,X): return s.sidx[s.hkey(X)]
    def bonds(s,vecs):
        out=[]
        for i,X in enumerate(s.sites):
            for d in vecs:
                Y=(X[0]+d[0],X[1]+d[1])
                if (Y[0]%2,Y[1]%2)==(1,1): continue
                j=s.site(Y); assert j!=i, "self bond"
                out.append((i,j))
        return out
    def J1(s): return s.bonds([(1,0),(0,1),(1,-1)])     # each bond once (positive half)
    def J2(s): return s.bonds([(1,1),(2,-1),(1,-2)])
    def J3h(s): # across hexagon: length-2 vectors whose midpoint is a hexagon centre
        out=[]
        for i,X in enumerate(s.sites):
            for d in [(2,0),(0,2),(2,-2)]:
                mid=(X[0]+d[0]//2,X[1]+d[1]//2)
                if (mid[0]%2,mid[1]%2)!=(1,1): continue
                out.append((i,s.site((X[0]+d[0],X[1]+d[1]))))
        return out
    def lattice_ok(s,Q):
        for t in s.T:
            v=Q@t; f=v@s.Tinv
            if np.abs(f-np.round(f)).max()>1e-9: return False
        return True
    def pointops(s): return [Q for Q in PG if s.lattice_ok(Q)]
    def perm(s,Q=None,n=(0,0)):
        p=[]
        for X in s.sites:
            Xa=np.array(X)
            if Q is not None: Xa=Q@(Xa-C0)+C0
            Xa=Xa+2*np.array(n); p.append(s.site(tuple(Xa)))
        assert sorted(p)==list(range(s.N)); return p
    def momenta(s):
        ks=[]
        for p in range(s.Nc):
            for q in range(s.Nc):
                kap=np.array([p/s.Nc,q/s.Nc])
                if all(abs(x-round(x))<1e-9 for x in s.T@kap): ks.append((Fraction(p,s.Nc),Fraction(q,s.Nc)))
        return ks
    def minlen(s):
        best=1e9
        for a in range(-4,5):
            for b in range(-4,5):
                if a==0 and b==0: continue
                v=a*s.T[0]+b*s.T[1]; best=min(best,math.sqrt(metric(v)))
        return best

def kname(k):
    k=(k[0]%1,k[1]%1)
    if k==(0,0): return "G"
    if all(x in (0,Fraction(1,2)) for x in k): return "M"
    # K points: kappa = (1/3,1/3)?? check via metric: K satisfy e^{i k.a1}=e^{i k.a2}=e^{-i k.(a2-a1)}... use invariance under R60^T up to sign
    return "K" if is_K(k) else "X"
def is_K(k):
    kk=np.array([float(k[0]),float(k[1])])
    for Q in [R60]:
        v=(Q.T@kk)%1
        w=(np.linalg.matrix_power(Q.T,2)@kk)%1
        if np.allclose(v,kk) or np.allclose(w,kk): return True
    return False
def little(t,k):
    kk=np.array([float(k[0]),float(k[1])])
    out=[]
    for Q in t.pointops():
        # kappa transforms by Q^{-T}; invariance: Q^T kappa = kappa mod 1
        v=(Q.T@kk-kk)
        if np.allclose(v-np.round(v),0): out.append(Q)
    return out

def one_d_irreps(Qs):
    """real 1D irreps (+-1) of the finite matrix group Qs"""
    n=len(Qs); idx=lambda M: next(i for i,Q in enumerate(Qs) if (Q==M).all())
    mul=[[idx(Qs[a]@Qs[b]) for b in range(n)] for a in range(n)]
    irs=[]
    for signs in itertools.product([1,-1],repeat=n):
        if signs[0]!=1: continue
        if all(signs[mul[a][b]]==signs[a]*signs[b] for a in range(n) for b in range(n)): irs.append(signs)
    return irs

def group(t,k,Qs,rho,flip=None):
    """list of (perm,flip,chi). k fraction tuple, Qs point ops (subset of little group, must be a group), rho signs, flip: None or +1/-1 (spin-inversion parity)"""
    els=[]
    for n in t.cells:
        ph=np.exp(2j*np.pi*(float(k[0])*n[0]+float(k[1])*n[1]))
        for Q,r in zip(Qs,rho):
            p=t.perm(Q,n); els.append((p,0,ph*r))
            if flip is not None: els.append((p,1,ph*r*flip))
    return els

def check_group(els,N):
    d={tuple(p)+(f,):c for p,f,c in els}
    for p1,f1,c1 in els:
        for p2,f2,c2 in els[:: max(1,len(els)//24)]:
            p=tuple(p1[p2[i]] for i in range(N)); f=f1^f2
            c=d.get(p+(f,))
            assert c is not None, "not closed"
            assert abs(c-c1*c2)<1e-9, "chi not multiplicative"

def write_cfg(fn,t,nup,els,sets,meas):
    with open(fn,"w") as f:
        f.write(f"{t.N} {nup}\n{len(els)}\n")
        for p,fl,c in els: f.write(f"{fl} {c.real:.15f} {c.imag:.15f} "+" ".join(map(str,p))+"\n")
        f.write(f"{len(sets)}\n")
        for b in sets: f.write(f"{len(b)}\n"+" ".join(f"{i} {j}" for i,j in b)+"\n")
        f.write(f"{len(meas)}\n")
        for p,fl in meas: f.write(f"{fl} "+" ".join(map(str,p))+"\n")

def hnf_canon(T):
    # canonical key of lattice spanned by rows of T under point group
    best=None
    for Q in PG:
        B=(Q@np.array(T).T).T
        # HNF of lattice via brute: find basis (a,0),(b,c) 
        key=hnf(B)
        if best is None or key<best: best=key
    return best
def hnf(B):
    B=[list(map(int,r)) for r in B]
    # column-style HNF on row lattice: make lower-triangular via integer row ops (Euclid on second coordinate)
    a,b=B
    while b[1]!=0:
        q=a[1]//b[1]; a=[a[0]-q*b[0],a[1]-q*b[1]]; a,b=b,a
    # now b=(x,0), a=(u,v)
    if a[1]<0: a=[-a[0],-a[1]]
    x=abs(b[0]); u=a[0]%x if x else a[0]
    return (x,u,a[1])
def all_tori(Nc):
    seen={}
    for a in range(1,Nc+1):
        if Nc%a: continue
        c=Nc//a
        for b in range(a):
            T=[(a,0),(b,c)]
            k=hnf_canon(T)
            if k not in seen: seen[k]=T
    return list(seen.values())
if __name__=="__main__":
    for Nc in [4,6,7,8,9,10,12]:
        for T in all_tori(Nc):
            t=Torus(*T); ks=t.momenta(); names=[kname(k) for k in ks]
            print(f"N={t.N:2d} T={T} minL={t.minlen():.3f} |P|={len(t.pointops()):2d} M={names.count('M')} K={names.count('K')} J1={len(t.J1())} J2={len(t.J2())} J3h={len(t.J3h())} uniqJ2={len(set(tuple(sorted(b)) for b in t.J2()))}")
