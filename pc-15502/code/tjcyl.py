import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(k,"1")
# t-t'-J model on the square lattice with t' on the (1,1) diagonal (PC-15502 geometry),
# on a cylinder whose circumference vector is W*(1,-1). Coordinates r = a*(1,0) + b*(1,-1), b mod W.
#   x-bond (1,0)  -> da=1, db=0   (t)
#   y-bond (0,1)  -> da=1, db=-1  (t)
#   diagonal (1,1)-> da=2, db=-1  (t')
# Spiral family q=(th,th) has zero phase around the circumference, so any pitch th fits.
import argparse, json, time, threading, warnings, gc
import numpy as np
warnings.filterwarnings("ignore")
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Lattice
from tenpy.networks.site import SpinHalfHoleSite
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from tenpy.tools import hdf5_io

BASE=os.path.dirname(os.path.abspath(__file__))
def build(L,W,tp,U,t=1.0):
    J=0. if U<=0 else 4*t*t/U
    Jp=0. if U<=0 else 4*tp*tp/U
    class M(CouplingMPOModel):
        def init_sites(self,p): return SpinHalfHoleSite(cons_N='N',cons_Sz='Sz')
        def init_lattice(self,p):
            s=self.init_sites(p)
            return Lattice([L,W],[s],bc=['open','periodic'],bc_MPS='finite',
                           basis=np.array([[1.,0.],[0.,1.]]),positions=np.array([[0.,0.]]))
        def init_terms(self,p):
            for (da,db,tt,JJ) in ((1,0,t,J),(1,-1,t,J),(2,-1,tp,Jp)):
                dx=np.array([da,db])
                if tt!=0:
                    self.add_coupling(-tt,0,'Cdu',0,'Cu',dx,plus_hc=True)
                    self.add_coupling(-tt,0,'Cdd',0,'Cd',dx,plus_hc=True)
                if JJ!=0:
                    self.add_coupling(JJ/2,0,'Sp',0,'Sm',dx,plus_hc=True)
                    self.add_coupling(JJ,0,'Sz',0,'Sz',dx)
                    self.add_coupling(-JJ/4,0,'Ntot',0,'Ntot',dx)
    return M({})

def avail():
    for l in open("/proc/meminfo"):
        if l.startswith("MemAvailable:"): return int(l.split()[1])/1024
def rss():
    for l in open("/proc/self/status"):
        if l.startswith("VmRSS:"): return int(l.split()[1])/1024

def guard(limit):
    while True:
        time.sleep(2)
        if avail()<500 or rss()>limit:
            print(json.dumps(dict(stop="memory",avail=avail(),rss=rss())),flush=True); os._exit(75)

def init_state(lat,L,W,nh,kind):
    N=L*W
    holes=set(int(round((k+0.5)*N/nh)) for k in range(nh))
    st=[]
    for i in range(N):
        a,b,_=lat.mps2lat_idx(i)
        if i in holes: st.append('empty')
        elif kind=='neel': st.append('up' if a%2==0 else 'down')
        elif kind=='domain': st.append('up' if a<L//2 else 'down')
        else: st.append('up' if (a//2)%2==0 else 'down')
    nu=st.count('up'); nd=st.count('down')
    idx=list(range(N))
    for j in idx:
        if nu==nd: break
        if nu>nd and st[j]=='up': st[j]='down'; nu-=1; nd+=1
        elif nd>nu and st[j]=='down': st[j]='up'; nd-=1; nu+=1
    return st

def measure(psi,lat,L,W):
    N=L*W
    a0,a1=L//4, L-L//4   # central half of the columns
    sites=[i for i in range(N) if a0<=lat.mps2lat_idx(i)[0]<a1]
    ops=['Sz','Sp','Sm']
    zz=psi.correlation_function('Sz','Sz',sites1=sites,sites2=sites)
    pm=psi.correlation_function('Sp','Sm',sites1=sites,sites2=sites)
    SS=np.real(zz+0.5*(pm+pm.T))
    nh=1-np.asarray(psi.expectation_value('Ntot'))
    A=np.array([lat.mps2lat_idx(i)[0] for i in sites]); B=np.array([lat.mps2lat_idx(i)[1] for i in sites])
    res={}
    ths=np.linspace(0,np.pi,181)
    for kb in range(W):
        Sq=[]
        for th in ths:
            # q.r with q=(th + 2pi kb/W * ?) : use phase th per a-step and 2pi kb/W per b-step
            ph=np.exp(1j*(th*A+2*np.pi*kb/W*B))
            Sq.append(float(np.real(ph.conj()@SS@ph))/len(sites))
        res[f"Sq_kb{kb}"]=Sq
    full_szsz=None
    hcol=[float(np.mean([nh[i] for i in range(N) if lat.mps2lat_idx(i)[0]==a])) for a in range(L)]
    res['theta_grid']=list(ths)
    res['hole_col']=hcol
    # total spin from full Sz,Sp,Sm on all sites is costly; use S(0) in centre
    return res

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--L",type=int,required=True); ap.add_argument("--W",type=int,default=4)
    ap.add_argument("--tp",type=float,required=True); ap.add_argument("--U",type=float,default=0.0,help="0 means U=inf")
    ap.add_argument("--nh",type=int,required=True); ap.add_argument("--chis",default="200,400,800")
    ap.add_argument("--init",default="neel"); ap.add_argument("--sweeps",type=int,default=10)
    ap.add_argument("--rsslimit",type=float,default=430); ap.add_argument("--tag",default=None)
    ap.add_argument("--outdir",default=BASE+"/runs")
    a=ap.parse_args()
    os.makedirs(a.outdir,exist_ok=True)
    tag=a.tag or f"L{a.L}W{a.W}_tp{a.tp:g}_U{'inf' if a.U<=0 else f'{a.U:g}'}_nh{a.nh}_{a.init}"
    out=f"{a.outdir}/{tag}.jsonl"
    threading.Thread(target=guard,args=(a.rsslimit,),daemon=True).start()
    M=build(a.L,a.W,a.tp,a.U); lat=M.lat
    psi=MPS.from_product_state(lat.mps_sites(),init_state(lat,a.L,a.W,a.nh,a.init),bc='finite')
    t0=time.time(); Eprev=None
    for k,chi in enumerate([int(c) for c in a.chis.split(',')]):
        opts=dict(mixer=True if k==0 else (k<2), max_E_err=1e-8, max_S_err=1e-5,
                  trunc_params=dict(chi_max=chi,svd_min=1e-10),
                  min_sweeps=3, max_sweeps=a.sweeps, combine=True, max_trunc_err=1.0)
        if k==0: opts['mixer_params']=dict(amplitude=1e-3,decay=1.5,disable_after=6)
        info=dmrg.run(psi,M,opts)
        E=float(info['E'])
        trunc=float(np.max(info['sweep_statistics']['max_trunc_err'][-1:])) if 'sweep_statistics' in info else None
        res=measure(psi,lat,a.L,a.W)
        Sq0=np.array(res['Sq_kb0']); ths=np.array(res['theta_grid'])
        rec=dict(tag=tag,L=a.L,W=a.W,tp=a.tp,U=a.U,nh=a.nh,init=a.init,chi=chi,E=E,dE=(None if Eprev is None else E-Eprev),
                 trunc=trunc,maxchi=int(max(psi.chi)),t=round(time.time()-t0,1),rss=rss(),
                 S_peak=float(Sq0.max()),th_peak=float(ths[Sq0.argmax()]),**res)
        with open(out,"a") as f: f.write(json.dumps(rec)+"\n")
        print(json.dumps({k:v for k,v in rec.items() if not isinstance(v,list)}),flush=True)
        Eprev=E; gc.collect()
