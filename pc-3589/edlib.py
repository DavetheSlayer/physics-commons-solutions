#!/usr/bin/env python3
import numpy as np, subprocess, os, sys, json
from geom import *
BASE=os.path.dirname(os.path.abspath(__file__))
CL={ '12':[(2,0),(0,2)], '18b':[(2,0),(0,3)], '21':[(7,0),(2,1)], '24I':[(2,0),(0,4)], '24II':[(2,0),(1,4)], '24III':[(4,0),(1,2)],
     '27I':[(3,0),(0,3)], '27II':[(3,0),(1,3)], '30c':[(5,0),(1,2)], '36d':[(6,0),(2,2)] }
def torus(name): return Torus(*CL[name],name=name)
def sector_cfg(t,fn,k=(0,0),Qs=None,rho=None,flip=None,nup=None,sets=None,meas=None):
    if nup is None: nup=t.N//2
    if Qs is None: Qs=[np.eye(2,dtype=int)]; rho=[1]
    if flip is not None and 2*nup!=t.N: flip=None
    els=group(t,k,Qs,rho,flip); check_group(els,t.N)
    if sets is None: sets=[t.J1(),t.J2(),t.J3h()]
    if meas is None:
        meas=[(t.perm(Q),0) for Q in little(t,k)]
        if 2*nup==t.N: meas.append((list(range(t.N)),1))
    write_cfg(fn,t,nup,els,sets,meas); return els
def is_real_cfg(cfg):
    with open(cfg) as f:
        f.readline(); n=int(f.readline())
        for _ in range(n):
            w=f.readline().split()
            if abs(float(w[2]))>1e-9: return False
    return True
def run_scan(cfg,Js,nev,out,save=1,tol=1e-7,s2=True,threads=2):
    sf=out+".scan"; open(sf,"w").write("\n".join(" ".join(f"{x:.6f}" for x in J) for J in Js)+"\n")
    exe="kedr" if is_real_cfg(cfg) else "ked"
    cmd=["nice","-n","19",os.path.join(BASE,exe),"scan",cfg,sf,str(nev),out,str(save),str(tol)]
    env=dict(os.environ); env["OMP_NUM_THREADS"]=str(threads); env["OMP_WAIT_POLICY"]="PASSIVE"
    if not s2: env["NOS2"]="1"
    p=subprocess.run(cmd,capture_output=True,text=True,env=env)
    if p.returncode: raise RuntimeError(p.stderr)
    return parse(out+".dat"), p.stderr
def corr(cfg,vec,quads,out,threads=2):
    qf=out+".quads"; open(qf,"w").write("\n".join(" ".join(map(str,q)) for q in quads)+"\n")
    exe="kedr" if is_real_cfg(cfg) else "ked"
    env=dict(os.environ); env["OMP_NUM_THREADS"]=str(threads); env["OMP_WAIT_POLICY"]="PASSIVE"
    p=subprocess.run(["nice","-n","19",os.path.join(BASE,exe),"corr",cfg,vec,qf,out],capture_output=True,text=True,env=env)
    if p.returncode: raise RuntimeError(p.stderr)
    return [float(l.split()[4]) for l in open(out)]
def parse(fn):
    rows=[]
    for line in open(fn):
        if line.startswith("#"): continue
        w=line.split(); rows.append(w)
    return rows
def loadvec(fn):
    with open(fn,"rb") as f:
        h=int(np.frombuffer(f.read(8),dtype=np.int64)[0]); real=(h>>62)&1; R=h&~(1<<62)
        v=np.frombuffer(f.read(),dtype=np.float64 if real else np.complex128)
    assert len(v)==R; return v
