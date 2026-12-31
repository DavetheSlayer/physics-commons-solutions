
"""Cheap verification checks for the PC-1467 package (runs in a few minutes on one core).
1. Momentum-space SBMFT reproduces Messio-Bernu-Lhuillier PRL 108, 207204 Table 1 (cuboc1, S=1/2).
2. Glynn permanent (scalar and 8-lane) agrees with brute force on a random 7x7 matrix.
3. Pairing matrix F is antisymmetric (SU(2) singlet) for the cuboc1 ansatz.
4. 12-site exact enumeration: projected cuboc1 SB energy vs VMC; projected Dirac energy (exact vs VMC); ED.
"""
import numpy as np, subprocess, itertools, os
import ksbmft
from sb_setup import *
from kag import Cluster
from fvmc import dirac_signs, hop_matrix, orbitals, VMC, binerr
from ed import ed
os.makedirs('verify_tmp',exist_ok=True)
A0,B0,lam0,E0,gap=ksbmft.run(0.5,8,iters=40,tol=2e-5,verbose=False)
print('[1] SBMFT S=1/2: E_MF=%.5f (MBL -0.4717)  |A|=%.5f (0.51660)  |B|=%.5f (0.17616)'%(E0,abs(A0).mean(),abs(B0).mean()))
rng=np.random.default_rng(1); M=rng.normal(size=(7,7))+1j*rng.normal(size=(7,7))
p=sum(np.prod([M[i,s[i]] for i in range(7)]) for s in itertools.permutations(range(7)))
class C: pass
c=C(); c.N=14; c.bonds=[(0,1)]; Fm=np.zeros((14,14),complex); Fm[:7,7:]=M
write_input('verify_tmp/p.txt',c,Fm); subprocess.run(['./vmc_perm','verify_tmp/p.txt','2','1','0','0','0','verify_tmp/p.out'])
print('[2] permanent brute',p,' code',open('verify_tmp/p.out').read().strip())
cl=Cluster(*CLUSTERS[12]); A,B=map_fields(cl,A0,B0); lm=lam_min(cl,A,B); F,g=get_F(cl,A,B,lm*1.02)
print('[3] |F+F^T|/|F| =',np.abs(F+F.T).max()/np.abs(F).max())
write_input('verify_tmp/s12.txt',cl,F)
subprocess.run(['./vmc_perm','verify_tmp/s12.txt','1','1','0','0','0','verify_tmp/s12.ex'])
subprocess.run(['./vmc_perm','verify_tmp/s12.txt','0','5','20000','1','100','verify_tmp/s12.vmc'],stderr=subprocess.DEVNULL)
e=np.loadtxt('verify_tmp/s12.vmc')[:,0]
print('[4] 12-site projected cuboc1 SB: exact',open('verify_tmp/s12.ex').read().split()[1],' VMC %.5f +- %.5f'%binerr(e))
sg=dirac_signs(cl).astype(complex); H=hop_matrix(cl,sg,(0,np.pi)); Phi,gp,w=orbitals(H,6)
w0,states,Hs=ed(cl,k=1)
psi=np.array([np.linalg.det(Phi[[i for i in range(12) if (s>>i)&1],:])*np.linalg.det(Phi[[i for i in range(12) if not (s>>i)&1],:])*(-1)**sum(i for i in range(12) if (s>>i)&1) for s in states])
Ed=np.vdot(psi,Hs@psi).real/np.vdot(psi,psi).real/12
v=VMC(cl,Phi,seed=3); ev,acc=v.run(8000,nth=200)
print('    12-site projected Dirac: exact %.5f  VMC %.5f +- %.5f ;  ED ground state %.5f'%(Ed,*binerr(ev),w0[0]))
