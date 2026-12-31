
"""Exact scalar chirality of the projected cuboc1 SB state on 12 sites (shows TRS breaking survives projection)."""
import numpy as np, itertools
from scipy.sparse import kron, identity, csr_matrix
import ksbmft
from sb_setup import *
from kag import Cluster
from fvmc import triangles, hexagons
N=12
A0,B0,lam0,E0,gap=ksbmft.run(0.5,8,iters=40,tol=2e-5,verbose=False)
cl=Cluster(*CLUSTERS[N]); A,B=map_fields(cl,A0,B0); lm=lam_min(cl,A,B); F,g=get_F(cl,A,B,lm*1.02)
def perm(M):
    n=M.shape[0]; return sum(np.prod(M[np.arange(n),list(s)]) for s in itertools.permutations(range(n)))
psi=np.zeros(1<<N,complex)
for s in range(1<<N):
    if bin(s).count('1')!=6: continue
    U=[i for i in range(N) if (s>>i)&1]; D=[i for i in range(N) if not (s>>i)&1]
    psi[s]=perm(F[np.ix_(U,D)])
psi/=np.linalg.norm(psi)
sx=csr_matrix(np.array([[0,1],[1,0]])/2); sy=csr_matrix(np.array([[0,-1j],[1j,0]])/2); sz=csr_matrix(np.array([[1,0],[0,-1]])/2)
# bit i = 1 means up; basis index s, bit i -> use ordering with site i as bit i
def op(o,i):
    # kron ordering: most significant first -> site N-1 ... site 0 ; up=bit1 -> state index 1 should be up: use flipped sz basis
    P=np.array([[0,1],[1,0]]); o2=csr_matrix(P@o.toarray()@P)  # basis 0=down,1=up
    m=identity(1,format='csr')
    for k in range(N-1,-1,-1): m=kron(m,o2 if k==i else identity(2),format='csr')
    return m
S=[[op(o,i) for o in (sx,sy,sz)] for i in range(N)]
def chi(i,j,k):
    a,b,c=S[i],S[j],S[k]
    M=a[0]@(b[1]@c[2]-b[2]@c[1])+a[1]@(b[2]@c[0]-b[0]@c[2])+a[2]@(b[0]@c[1]-b[1]@c[0])
    return np.vdot(psi,M@psi)
def ss(i,j): return np.vdot(psi,(S[i][0]@S[j][0]+S[i][1]@S[j][1]+S[i][2]@S[j][2])@psi).real
print('E/N check', sum(ss(i,j) for i,j in cl.bonds)/N)
for kind,t in triangles(cl)[:4]: print('triangle',kind,t,'chi=%.5f'%chi(*t).real, 'imag %.1e'%chi(*t).imag)
h=hexagons(cl)[0]
print('hexagon consecutive', ['%.5f'%chi(h[k],h[(k+1)%6],h[(k+2)%6]).real for k in range(6)])
print('hexagon 2nd-neighbour triangles', '%.5f'%chi(h[0],h[2],h[4]).real, '%.5f'%chi(h[1],h[3],h[5]).real)
