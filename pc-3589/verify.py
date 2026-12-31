#!/usr/bin/env python3
"""PC-3589 verification.
Quick mode (default, a few minutes on one core): builds the ED code, checks Lanczos against dense ED on the 12-site torus,
checks the 24-I/24-II nearest-neighbour graph isomorphism, recomputes the 24-I M2 and 24-II Gamma energies at J2=0
(must agree to 1e-8), and prints the energy / spectroscopy / dimer-correlation tables from the stored outputs in results/.
Overlap tables need the eigenvectors (~200 MB, not stored in the repository); in quick mode their stored output
(stored_overlaps.txt) is printed instead. --full reruns every scan, regenerating the eigenvectors (several CPU-hours),
and then recomputes the overlap tables."""
import os, sys, subprocess, json, numpy as np
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
here=os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
def sh(c): print("$",c,flush=True); subprocess.run(c,shell=True,check=True)
sh("gcc -O3 -march=native -fopenmp -o ked ked.c -lm && gcc -O3 -march=native -fopenmp -DREALV -o kedr ked.c -lm")
from edlib import *
from fractions import Fraction as F
os.makedirs("verify_tmp",exist_ok=True)
# 1. dense ED cross-check (12 sites, Gamma sector, J2 in {-0.05,0,0.05})
t=torus('12'); N=t.N
states=[s for s in range(1<<N) if bin(s).count('1')==N//2]; idx={s:i for i,s in enumerate(states)}
def Hd(J2):
    D=len(states); M=np.zeros((D,D))
    for Jk,bs in zip((1,J2),[t.J1(),t.J2()]):
        for (i,j) in bs:
            for a,s in enumerate(states):
                if ((s>>i)^(s>>j))&1: M[a,a]-=0.25*Jk; M[idx[s^(1<<i)^(1<<j)],a]+=0.5*Jk
                else: M[a,a]+=0.25*Jk
    return np.linalg.eigvalsh(M)
sector_cfg(t,"verify_tmp/t12.cfg")
rows,_=run_scan("verify_tmp/t12.cfg",[(1,j,0) for j in (-0.05,0,0.05)],3,"verify_tmp/t12",save=0,tol=1e-9)
for li,J2 in enumerate((-0.05,0,0.05)):
    e=Hd(J2); E=[float(w[5]) for w in rows if int(w[0])==li]
    ok=all(np.min(np.abs(e-x))<1e-8 for x in E)
    print(f"12-site J2={J2:+.2f}: Gamma-sector Lanczos {np.round(E,8)} all in dense spectrum: {ok}"); assert ok
# 2. graph isomorphism
sh("python3 iso24.py")
# 3. twist equivalence at J2=0
a=torus('24I'); b=torus('24II')
sector_cfg(a,"verify_tmp/a.cfg",(F(0),F(1,2)),None,None,1); sector_cfg(b,"verify_tmp/b.cfg",(F(0),F(0)),None,None,1)
ra,_=run_scan("verify_tmp/a.cfg",[(1,0,0)],1,"verify_tmp/a",save=0,tol=1e-9,s2=False)
rb,_=run_scan("verify_tmp/b.cfg",[(1,0,0)],1,"verify_tmp/b",save=0,tol=1e-9,s2=False)
Ea,Eb=float(ra[0][5]),float(rb[0][5]); print(f"24-I M2 lowest {Ea:.12f}   24-II Gamma lowest {Eb:.12f}   diff {abs(Ea-Eb):.1e}"); assert abs(Ea-Eb)<1e-8
full="--full" in sys.argv
if full:
    sh("python3 stage1.py 12 3")
    sh("PARS=1 python3 stage1.py 24III 2 -0.05,-0.03,-0.02,-0.01,0.0,0.01,0.02,0.03,0.05")
    sh("PARS=1 python3 stage1.py 24II 2 -0.05,-0.03,-0.02,-0.01,0.0,0.01,0.02,0.03,0.05")
    sh("python3 stage2.py 24I")
    for j in ("0.08","0.10","0.12"): sh(f"python3 run_pt.py -0.04 -{j} m{j}")
    sh("rm -f results/24I/vbs/dimer_corr.json; python3 stage3.py 24I line:1,line:3,line:6,line:8,line:10,line:11,path:10,path:5,path:4,path:2,path2:11,path2:4,path2:1")
# 4. tables from stored outputs
for c in ["analyzeM.py 24I line","analyzeM.py 24I path","analyze3.py"]:
    print("\n#####",c,flush=True); subprocess.run("python3 "+c,shell=True)
if full or os.path.exists("results/24I/vbs/G_line_l0_s0.bin"):
    for c in ["analyze1.py 12","analyze1.py 24III","analyze1.py 24II","analyzeG.py 24I line","analyzeG.py 24I path","analyzeG.py 24I path2","xover.py","j3ov.py"]:
        print("\n#####",c,flush=True); subprocess.run("python3 "+c,shell=True)
else:
    print("\n##### overlap tables (stored output; rerun with --full to recompute)"); print(open("stored_overlaps.txt").read())
