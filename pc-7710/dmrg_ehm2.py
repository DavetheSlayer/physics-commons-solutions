# Extended Hubbard (t, U, V) on width-Ly cylinder, memory-light TeNPy DMRG.
# Copied/adapted from /workspace/hubbard-gs/scripts/dmrg_cyl.py and hubbard-stripe-dec30/bench_lowmem.py (originals untouched).
import os, sys, json, time, threading, ctypes, shutil, argparse, warnings
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1")
warnings.filterwarnings("ignore")
ap=argparse.ArgumentParser()
ap.add_argument("--Lx",type=int,required=True); ap.add_argument("--Ly",type=int,default=4)
ap.add_argument("--U",type=float,default=8.); ap.add_argument("--V",type=float,required=True)
ap.add_argument("--Nel",type=int,required=True); ap.add_argument("--twoSz",type=int,default=None)
ap.add_argument("--chis",default="200,400,600"); ap.add_argument("--init",default="stripe8")
ap.add_argument("--tag",required=True); ap.add_argument("--out",default="results.jsonl")
ap.add_argument("--sweeps",type=int,default=10); ap.add_argument("--Eerr",type=float,default=1e-6)
ap.add_argument("--nomeas",action="store_true"); ap.add_argument("--save",action="store_true")
ap.add_argument("--resume",default=None)
ap.add_argument("--edgemf",type=float,default=0.0)  # mean-field for the missing neighbour of the open-end columns: adds V*edgemf*n_i on x=0 and x=Lx-1
a=ap.parse_args()
import numpy as np
from tenpy.tools import hdf5_io
from tenpy.tools.cache import CacheFile
from tenpy.models.hubbard import FermiHubbardModel
from tenpy.networks.mps import MPS
from tenpy.algorithms.dmrg import TwoSiteDMRGEngine
BASE=os.path.dirname(os.path.abspath(__file__))
DATA=os.path.join(BASE,"data"); os.makedirs(DATA,exist_ok=True)
libc=ctypes.CDLL("libc.so.6")
def mem():
    d={}
    for l in open("/proc/self/status"):
        if l.startswith(("VmRSS:","VmHWM:")): d[l.split(":")[0]]=int(l.split()[1])/1024
    av=next(int(l.split()[1])/1024 for l in open("/proc/meminfo") if l.startswith("MemAvailable:"))
    return d,av
cachedir=os.path.join(BASE,"cache",f"{a.tag}_{os.getpid()}")
def guard():
    while True:
        time.sleep(2); d,av=mem()
        if d["VmRSS"]>470 or av<500:
            print(json.dumps(dict(abort="memory",rss=d["VmRSS"],avail=av)),flush=True)
            shutil.rmtree(cachedir,ignore_errors=True); os._exit(75)
threading.Thread(target=guard,daemon=True).start()
Lx,Ly,N=a.Lx,a.Ly,a.Lx*a.Ly
muarr=np.zeros((Lx,Ly))
if a.edgemf: muarr[0,:]=-a.V*a.edgemf; muarr[-1,:]=-a.V*a.edgemf   # FermiHubbardModel adds -mu*Ntot
M=FermiHubbardModel(dict(lattice="Square",Lx=Lx,Ly=Ly,bc_x="open",bc_y="cylinder",bc_MPS="finite",t=1.,U=a.U,V=a.V,mu=muarr,cons_N="N",cons_Sz="Sz"))
lat=M.lat
def site(x,y): return lat.lat2mps_idx((x%Lx,y%Ly,0))
Nh=N-a.Nel
twoSz=a.twoSz if a.twoSz is not None else (a.Nel%2)
# initial product state
cols=list(range(Lx))
if a.init=="stripe8":   # holes in columns x=4,12,20,... (filled lambda=8), AF antiphase across stripes
    order=[]; centres=[c for c in range(4,Lx,8)] or [Lx//2]
    k=0
    while len(order)<Nh:
        for c in centres:
            for y in range(Ly):
                xx=c+((k//1)%2)*(1 if (k//2)%2==0 else -1)*((k+1)//2)
                pass
        break
    # simple: fill holes column-by-column cycling over stripe centres, spreading outward
    cand=[]
    for d in range(Lx):
        for c in centres:
            for xx in ([c] if d==0 else [c-d,c+d]):
                if 0<=xx<Lx:
                    for y in range(Ly): cand.append(site(xx,y))
    seen=[]; [seen.append(i) for i in cand if i not in seen]
    holes=set(seen[:Nh])
elif a.init=="cluster":  # holes clustered at the centre
    cand=sorted(range(N),key=lambda i:(abs(lat.mps2lat_idx(i)[0]-(Lx-1)/2),i)); holes=set(cand[:Nh])
else:                    # uniform
    holes=set(np.round(np.linspace(0,N-1,Nh)).astype(int)) if Nh>0 else set()
dbl=set()
if Nh<0:  # electron doping: doublons spread uniformly
    holes=set(); dbl=set(np.round(np.linspace(0,N-1,-Nh)).astype(int))
states=[]
for i in range(N):
    x,y,_=lat.mps2lat_idx(i)
    if i in holes: states.append("empty"); continue
    if i in dbl: states.append("full"); continue
    s=(x+y)%2
    if a.init=="stripe8": s^=((max(x-4,-1)+8)//8)%2   # antiphase across each stripe
    states.append("up" if s==0 else "down")
nu=states.count("up"); nd=states.count("down")
target_nu=(nu+nd+twoSz)//2
ups=[i for i,s in enumerate(states) if s=="up"]; dns=[i for i,s in enumerate(states) if s=="down"]
while nu>target_nu: states[ups.pop()]="down"; nu-=1
while nu<target_nu: states[dns.pop()]="up"; nu+=1
psi=MPS.from_product_state(lat.mps_sites(),states,bc="finite")
if a.resume: psi=hdf5_io.load(a.resume)["psi"]
def pair(psi,a1,b1,a2,b2,kind):
    # <D^dag_{a1b1} D_{a2b2}>; singlet D_ab=(c_a,dn c_b,up - c_a,up c_b,dn)/sqrt2, triplet(Sz=0) with + sign; onsite a=b: c_dn c_up
    sgn=-1 if kind=="s" else 1
    tot=0.
    for (s1,s2,g1) in (("d","u",1),("u","d",sgn)):
        for (s3,s4,g2) in (("d","u",1),("u","d",sgn)):
            t=[("Cd"+s2,b1),("Cd"+s1,a1),("C"+s3,a2),("C"+s4,b2)]
            tot+=g1*g2*psi.expectation_value_term(t)
    return 0.5*float(np.real(tot))
def onsite(psi,i,j):
    return float(np.real(psi.expectation_value_term([("Cdu",i),("Cdd",i),("Cd",j),("Cu",j)])))
def measure(psi):
    nt=np.real(psi.expectation_value("Ntot")); sz=np.real(psi.expectation_value("Sz")); nn=np.real(psi.expectation_value("NuNd"))
    nxy=[[float(nt[site(x,y)]) for y in range(Ly)] for x in range(Lx)]
    nx=[float(np.mean(r)) for r in nxy]
    ms=[float(np.mean([(-1)**(x+y)*sz[site(x,y)] for y in range(Ly)])) for x in range(Lx)]
    dx=[float(np.mean([nn[site(x,y)] for y in range(Ly)])) for x in range(Lx)]
    res=dict(n_x=nx,n_xy=nxy,stag_sz_x=ms,docc_x=dx,n_tot=float(np.sum(nt)))
    if not a.nomeas:
        x0=max(2,Lx//4); rmax=Lx-x0-2
        phs=[];pht=[];pho=[];phx=[]
        for r in range(1,rmax+1):
            phs.append([r,pair(psi,site(x0,0),site(x0,1),site(x0+r,0),site(x0+r,1),"s")])
            pht.append([r,pair(psi,site(x0,0),site(x0,1),site(x0+r,0),site(x0+r,1),"t")])
            phx.append([r,pair(psi,site(x0,0),site(x0+1,0),site(x0+r,0),site(x0+r+1,0),"s")]) if x0+r+1<Lx else None
            pho.append([r,onsite(psi,site(x0,0),site(x0+r,0))])
        res.update(x0=x0,phi_yy_s=phs,phi_yy_t=pht,phi_xx_s=phx,phi_os=pho)
        # density-density connected correlation along the leg
        cd=[]
        for r in range(1,rmax+1):
            v=float(np.real(psi.expectation_value_term([("Ntot",site(x0,0)),("Ntot",site(x0+r,0))])))-nt[site(x0,0)]*nt[site(x0+r,0)]
            cd.append([r,v])
        res["dens_corr"]=cd
    try: res["S_mid"]=float(psi.entanglement_entropy()[N//2-1])
    except Exception: pass
    return res
t0=time.time()
chis=[int(c) for c in a.chis.split(",")]
os.makedirs(os.path.join(BASE,"cache"),exist_ok=True)
cache=None
try:
    for ic,chi in enumerate(chis):
        if cache is not None: cache.close(); shutil.rmtree(cachedir,ignore_errors=True)
        cache=CacheFile.open(storage_class="PickleStorage",directory=cachedir,delete=True) if chi>=500 else None
        opts=dict(mixer=(ic==0 and not a.resume),max_E_err=a.Eerr,trunc_params=dict(chi_max=chi,svd_min=1e-10),
                  max_sweeps=(a.sweeps+6 if ic==0 else a.sweeps),min_sweeps=3,max_trunc_err=1.,combine=False,max_N_for_ED=50)
        if ic==0 and not a.resume: opts["mixer_params"]=dict(amplitude=1e-4,decay=1.5,disable_after=8)
        eng=TwoSiteDMRGEngine(psi,M,opts,**({"cache":cache} if cache is not None else {}))
        tA=time.time()
        E,_=eng.run(); E=float(E)
        tr=float(eng.sweep_stats["max_trunc_err"][-1]); ns=len(eng.sweep_stats["E"])
        Es=[float(e) for e in eng.sweep_stats["E"]]
        del eng; import gc; gc.collect(); libc.malloc_trim(0)
        # energy variance proxy skipped (memory); record sweep energies
        tB=time.time(); meas=measure(psi); d,av=mem(); tC=time.time()
        Ecorr=E-sum(a.V*a.edgemf*meas["n_xy"][x][y] for x in (0,Lx-1) for y in range(Ly)) if a.edgemf else E
        rec=dict(edgemf=a.edgemf,E_bare=Ecorr,tag=a.tag,Lx=Lx,Ly=Ly,U=a.U,V=a.V,Nel=a.Nel,twoSz=twoSz,init=a.init,chi=chi,E=E,trunc=tr,nsweeps=ns,E_sweeps=Es[-4:],
                 time_s=round(time.time()-t0,1),t_dmrg=round(tB-tA,1),t_meas=round(tC-tB,1),peak_mb=round(d["VmHWM"]),**meas)
        with open(os.path.join(BASE,a.out),"a") as f: f.write(json.dumps(rec)+"\n")
        print(f"{a.tag} dmrg={tB-tA:.0f}s meas={tC-tB:.0f}s chi={chi} E={E:.8f} E/N={E/N:.6f} trunc={tr:.2e} sweeps={ns} t={time.time()-t0:.0f}s peak={d['VmHWM']:.0f}MB ntot={meas['n_tot']:.4f}",flush=True)
        if a.save: hdf5_io.save(dict(psi=psi),os.path.join(DATA,f"{a.tag}_chi{chi}.h5"))
finally:
    if cache is not None: cache.close()
    shutil.rmtree(cachedir,ignore_errors=True)
