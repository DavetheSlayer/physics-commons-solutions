# Upper bound v2: periodic product of identical open Lx x Ly tiles at half filling, each in an MPS state found by DMRG
# of the tile Hamiltonian + mean-field boundary potential. Exact (up to float) energy per site of the product state:
#   e_trial(V) = e0 + s V,  e0 = <T + U D>_tile / N,  s = (sum_int <n_i n_j> + sum_ext <n_i><n_j>)/N
# Complete PS is excluded for all V >= V* = (e0 - U/2)/(4 - s)  (needs s < 4), since e(1) <= e_trial(V) < U/2 + 4V.
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
import sys, json, time, argparse, warnings, numpy as np
warnings.filterwarnings("ignore")
from tenpy.models.hubbard import FermiHubbardModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from tenpy.tools import hdf5_io
ap=argparse.ArgumentParser(); ap.add_argument("--Lx",type=int); ap.add_argument("--Ly",type=int); ap.add_argument("--V",type=float,default=-2.19)
ap.add_argument("--chis",default="200,400"); ap.add_argument("--U",type=float,default=8.); ap.add_argument("--iters",type=int,default=3)
ap.add_argument("--out",default="tile_dmrg.jsonl"); ap.add_argument("--save",action="store_true")
a=ap.parse_args(); Lx,Ly,U,V=a.Lx,a.Ly,a.U,a.V; N=Lx*Ly
BASE=os.path.dirname(os.path.abspath(__file__))
def mk(mu): return FermiHubbardModel(dict(lattice="Square",Lx=Lx,Ly=Ly,bc_x="open",bc_y="open",bc_MPS="finite",t=1.,U=U,V=V,mu=mu,cons_N="N",cons_Sz="Sz"))
def mk0(): return FermiHubbardModel(dict(lattice="Square",Lx=Lx,Ly=Ly,bc_x="open",bc_y="open",bc_MPS="finite",t=1.,U=U,V=0.,mu=0.,cons_N="N",cons_Sz="Sz"))
M=mk(0.); lat=M.lat
site=lambda x,y: lat.lat2mps_idx((x,y,0))
ext=[((Lx-1,y),(0,y)) for y in range(Ly)]+[((x,Ly-1),(x,0)) for x in range(Lx)]
intb=[((x,y),(x+1,y)) for x in range(Lx-1) for y in range(Ly)]+[((x,y),(x,y+1)) for x in range(Lx) for y in range(Ly-1)]
st=["up" if (x+y)%2==0 else "down" for x,y,_ in [lat.mps2lat_idx(i) for i in range(N)]]
psi=MPS.from_product_state(lat.mps_sites(),st,bc="finite")
dens=np.ones((Lx,Ly)); t0=time.time(); best=None
for it in range(a.iters):
    mf=np.zeros((Lx,Ly))
    for (p,q) in ext: mf[p]+=V*dens[q]; mf[q]+=V*dens[p]
    Mmf=mk(-mf)       # FermiHubbardModel adds -mu*Ntot  => +mf*Ntot
    for ic,chi in enumerate(a.chis.split(",")):
        dmrg.run(psi,Mmf,dict(mixer=(it==0 and ic==0),max_E_err=1e-9,trunc_params=dict(chi_max=int(chi),svd_min=1e-11),max_sweeps=20 if ic==0 else 10,min_sweeps=3,max_trunc_err=1.0))
    psi.canonical_form()
    nt=np.real(psi.expectation_value("Ntot"))
    dens=np.array([[nt[site(x,y)] for y in range(Ly)] for x in range(Lx)])
    # exact expectation values of the explicit MPS
    E0=float(np.real(mk0().H_MPO.expectation_value(psi)))          # <T + U D>
    nn_int=0.
    for (p,q) in intb:
        nn_int+=float(np.real(psi.expectation_value_term([("Ntot",site(*p)),("Ntot",site(*q))])))
    nn_ext=sum(dens[p]*dens[q] for (p,q) in ext)
    e0=E0/N; s=(nn_int+nn_ext)/N
    Vstar=(e0-U/2)/(4-s)
    # consistency: full tile energy at V via MPO
    Efull=float(np.real(mk(0.).H_MPO.expectation_value(psi)))
    chk=abs(Efull-(E0+V*nn_int))
    rec=dict(Lx=Lx,Ly=Ly,V_opt=V,iter=it,chi=int(a.chis.split(",")[-1]),maxchi=int(max(psi.chi)),e0=e0,slope=s,Vstar=Vstar,
             margin_at_Vopt=(U/2+4*V)-(e0+s*V),consistency=chk,norm=float(psi.norm),ntot=float(nt.sum()),t=round(time.time()-t0))
    print(json.dumps(rec),flush=True)
    with open(os.path.join(BASE,a.out),"a") as f: f.write(json.dumps(rec)+"\n")
    if best is None or Vstar<best: best=Vstar
    if a.save: hdf5_io.save(dict(psi=psi,V=V,Lx=Lx,Ly=Ly),os.path.join(BASE,f"tile_{Lx}x{Ly}_V{V}.h5"))
