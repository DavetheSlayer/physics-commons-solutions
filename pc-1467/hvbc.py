
"""Enumerate NN dimer coverings of the 36-site (2sqrt3 x 2sqrt3) kagome torus; classify perfect hexagons and pinwheels."""
import numpy as np, sys
from kag import Cluster
from fvmc import hexagons
sys.setrecursionlimit(10000)
def coverings(cl):
    N=cl.N; nb=[[] for _ in range(N)]
    for b,(i,j) in enumerate(cl.bonds): nb[i].append((j,b)); nb[j].append((i,b))
    match=[-1]*N; used=[]
    out=[]
    def rec():
        try: i=match.index(-1)
        except ValueError:
            out.append(list(used)); return
        for j,b in nb[i]:
            if match[j]==-1 and j!=i:
                match[i]=j; match[j]=i; used.append(b)
                rec()
                used.pop(); match[i]=-1; match[j]=-1
    rec(); return out
def analyze(cl,cov):
    bset=set(cov); bondidx={}
    for b,(i,j) in enumerate(cl.bonds): bondidx[(min(i,j),max(i,j))]=b
    partner={}
    for b in cov:
        i,j=cl.bonds[b]; partner[i]=j; partner[j]=i
    hx=hexagons(cl); perfect=[]; pin=[]
    for h,cyc in enumerate(hx):
        edges=[bondidx[(min(cyc[k],cyc[(k+1)%6]),max(cyc[k],cyc[(k+1)%6]))] for k in range(6)]
        ne=sum(e in bset for e in edges)
        if ne==3: perfect.append(h)
        if ne==0:
            # each vertex v=cyc[k] dimerized outward; determine side: tip shared with cyc[k+1] (ccw) or cyc[k-1] (cw)
            sides=[]
            for k in range(6):
                v=cyc[k]; p=partner[v]
                nxt=cyc[(k+1)%6]; prv=cyc[(k-1)%6]
                adj=lambda a,b: (min(a,b),max(a,b)) in bondidx
                if adj(p,nxt): sides.append(+1)
                elif adj(p,prv): sides.append(-1)
                else: sides.append(0)
            if all(s==1 for s in sides) or all(s==-1 for s in sides): pin.append((h,sides[0]))
    return perfect,pin
if __name__=='__main__':
    cl=Cluster((2,2),(-2,4))
    covs=coverings(cl); print('coverings',len(covs))
    from collections import Counter
    stats=Counter(); ex={}
    for c in covs:
        p,w=analyze(cl,c); key=(len(p),len(w),tuple(sorted(s for _,s in w)))
        stats[key]+=1; ex.setdefault(key,c)
    for k,v in sorted(stats.items(),key=lambda x:(-x[0][0],-x[0][1])): print('perfect',k[0],'pinwheels',k[1],'handedness',k[2],'count',v)
    import pickle; pickle.dump(ex,open('hvbc_examples.pkl','wb'))
