# Independent re-evaluation of the tile-product upper bound from a saved MPS (PC-7710 v2).
# Loads v2/tile_LxxLy_V*.h5, recomputes (with explicit normalisation) e0=<T+UD>/N, internal <n_i n_j>, densities,
# and checks e_trial(V0) < U/2+4V0 with slope s<4  =>  complete PS fails for all V >= V0.
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
import sys, json, warnings, numpy as np
warnings.filterwarnings("ignore")
from tenpy.models.hubbard import FermiHubbardModel
from tenpy.tools import hdf5_io
fn=sys.argv[1]; V0=float(sys.argv[2]); U=8.
d=hdf5_io.load(fn); psi=d["psi"]; Lx,Ly=d["Lx"],d["Ly"]; N=Lx*Ly
M=FermiHubbardModel(dict(lattice="Square",Lx=Lx,Ly=Ly,bc_x="open",bc_y="open",bc_MPS="finite",t=1.,U=U,V=0.,mu=0.,cons_N="N",cons_Sz="Sz"))
lat=M.lat; site=lambda x,y: lat.lat2mps_idx((x,y,0))
nrm2=float(np.real(psi.overlap(psi)))          # <psi|psi> computed by contraction (no canonical-form assumption)
psi.canonical_form(); nrm2c=float(np.real(psi.overlap(psi)))
E0=float(np.real(M.H_MPO.expectation_value(psi)))
nt=np.real(psi.expectation_value("Ntot")); dens=np.array([[nt[site(x,y)] for y in range(Ly)] for x in range(Lx)])
ext=[((Lx-1,y),(0,y)) for y in range(Ly)]+[((x,Ly-1),(x,0)) for x in range(Lx)]
intb=[((x,y),(x+1,y)) for x in range(Lx-1) for y in range(Ly)]+[((x,y),(x,y+1)) for x in range(Lx) for y in range(Ly-1)]
nn_int=sum(float(np.real(psi.expectation_value_term([("Ntot",site(*p)),("Ntot",site(*q))]))) for (p,q) in intb)
nn_ext=sum(dens[p]*dens[q] for (p,q) in ext)
Mv=FermiHubbardModel(dict(lattice="Square",Lx=Lx,Ly=Ly,bc_x="open",bc_y="open",bc_MPS="finite",t=1.,U=U,V=V0,mu=0.,cons_N="N",cons_Sz="Sz"))
Efull=float(np.real(Mv.H_MPO.expectation_value(psi)))
e0=E0/N; s=(nn_int+nn_ext)/N; et=e0+s*V0
out=dict(file=os.path.basename(fn),Lx=Lx,Ly=Ly,V0=V0,norm2_raw=nrm2,norm2_canonical=nrm2c,Ntot=float(nt.sum()),e0=e0,slope_s=s,
  e_trial=et,e_completePS=U/2+4*V0,margin=(U/2+4*V0)-et,Vstar=(e0-U/2)/(4-s),mpo_consistency=abs(Efull-(E0+V0*nn_int)),
  complete_PS_excluded_for_all_V_ge_V0=bool((U/2+4*V0)-et>1e-6 and s<4))
print(json.dumps(out,indent=1))
