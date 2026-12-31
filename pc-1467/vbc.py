
"""Projected fermionic chiral pinwheel HVBC (36-site cell) on top of the Dirac [0,pi] sign structure."""
import numpy as np, pickle, sys, json, time
from kag import Cluster
from fvmc import *
from hvbc import analyze
CL={36:((2,2),(-2,4)),108:((6,0),(0,6)),144:((4,4),(-4,8)),432:((12,0),(0,12)),324:((6,6),(-6,12))}
cl36=Cluster(*CL[36])
ex=pickle.load(open('hvbc_examples.pkl','rb'))
def classes(hand=+1):
    key=[k for k in ex if k[0]==2 and k[1]==1 and k[2]==(hand,)][0]
    cov=ex[key]; perfect,pin=analyze(cl36,cov)
    hx=hexagons(cl36); bondidx={}
    for b,(i,j) in enumerate(cl36.bonds): bondidx[(min(i,j),max(i,j))]=b
    cls=np.zeros(len(cl36.bonds),int)  # 0 other,1 hex,2 pin,3 other dimer
    for h in perfect:
        cyc=hx[h]
        for k in range(6): cls[bondidx[(min(cyc[k],cyc[(k+1)%6]),max(cyc[k],cyc[(k+1)%6]))]]=1
    ph=pin[0][0]; pc=hx[ph]
    for b in cov:
        if cls[b]==1: continue
        i,j=cl36.bonds[b]
        cls[b]=2 if (i in pc or j in pc) else 3
    # triangles adjacent to pinwheel hexagon: each contains one hexagon edge
    tris=[]
    for k in range(6):
        a,c=pc[k],pc[(k+1)%6]
        na=set(x for e in cl36.bonds for x in e if (e[0]==a or e[1]==a))
        for t in range(cl36.N):
            if t in pc: continue
            if (min(a,t),max(a,t)) in bondidx and (min(c,t),max(c,t)) in bondidx: tris.append((a,c,t))
    return cls,tris,pc
def bond_map(cl):
    m=np.zeros(len(cl.bonds),int)
    for b in range(len(cl.bonds)):
        c=cl.celllist[b//6]; m[b]=6*cl36.cells[cl36.canon(c)]+b%6
    return m
def make_t(cl,dH,dP,dD,theta=0.0,hand=+1):
    cls,tris,pc=classes(hand)
    sg=dirac_signs(cl).astype(complex); bm=bond_map(cl)
    d=np.array([0.0,dH,dP,dD])
    t=sg*(1+d[cls[bm]])
    if theta!=0.0:
        # orientation phases on 36-site reference bonds: for each triangle (a->c->t->a) ccw-consistent orientation
        ph=np.zeros(len(cl36.bonds))
        bondidx={}
        for b,(i,j) in enumerate(cl36.bonds): bondidx[(i,j)]=(b,1); bondidx[(j,i)]=(b,-1)
        P36=[cl36.pos(i) for i in range(cl36.N)]
        for (a,c,tt) in tris:
            # orient a->c->tt counterclockwise using geometry (minimal image)
            pa=P36[a]; 
            def mi(p,q):
                best=None
                for x in range(-3,4):
                    for y in range(-3,4):
                        v=q+x*(2*np.array([1,0])+2*np.array([0.5,np.sqrt(3)/2]))+y*(-2*np.array([1,0])+4*np.array([0.5,np.sqrt(3)/2]))-p
                        if best is None or np.linalg.norm(v)<np.linalg.norm(best): best=v
                return best
            v1=mi(pa,P36[c]); v2=mi(pa,P36[tt])
            cyc=(a,c,tt) if (v1[0]*v2[1]-v1[1]*v2[0])>0 else (a,tt,c)
            for k in range(3):
                b,s=bondidx[(cyc[k],cyc[(k+1)%3])]
                ph[b]+=s*theta/3   # hopping f^dag_j f_i along i->j direction convention
        t=t*np.exp(1j*ph[bm])
    return t
def pick_twist(cl,t,tws=((0,0),(0,np.pi),(np.pi,0),(np.pi,np.pi))):
    best=None
    for tw in tws:
        H=hop_matrix(cl,t,tw); w=np.linalg.eigvalsh(H); n=cl.N//2
        gap=w[n]-w[n-1]
        if gap<1e-6: continue
        emf=w[:n].sum()
        if best is None or emf<best[0]-1e-9: best=(emf,tw,gap)
    return best
def energy(cl,t,nmeas=2000,seed=0,tw=None,save=None):
    if tw is None: emf,tw,gap=pick_twist(cl,t)
    H=hop_matrix(cl,t,tw); Phi,gap,w=orbitals(H,cl.N//2)
    v=VMC(cl,Phi,seed=seed); e,acc=v.run(nmeas,nth=300)
    if save: np.save(save,e)
    m,err=binerr(e)
    return (m,err,tw,gap)
if __name__=='__main__':
    cl=Cluster(*CL[108])
    print('dirac check', energy(cl,make_t(cl,0,0,0),1500))
