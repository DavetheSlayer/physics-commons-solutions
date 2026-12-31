
import numpy as np, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from kag import Cluster
def ed(cl,k=1):
    N=cl.N; n=N//2
    states=[s for s in range(1<<N) if bin(s).count('1')==n]
    idx={s:a for a,s in enumerate(states)}
    rows=[];cols=[];vals=[]
    for a,s in enumerate(states):
        d=0.0
        for i,j in cl.bonds:
            bi=(s>>i)&1; bj=(s>>j)&1
            if bi==bj: d+=0.25
            else:
                d-=0.25; t=s^((1<<i)|(1<<j)); rows.append(idx[t]); cols.append(a); vals.append(0.5)
        rows.append(a); cols.append(a); vals.append(d)
    H=coo_matrix((vals,(rows,cols)),shape=(len(states),len(states))).tocsr()
    w,v=eigsh(H,k=k,which='SA')
    return np.sort(w)/N, states, H
if __name__=='__main__':
    from sb_setup import CLUSTERS
    cl=Cluster(*CLUSTERS[12]); w,_,_=ed(cl,k=4); print(12, w)
