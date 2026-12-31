# Upper side: complete phase separation fails for V >= V0 (U=8, t=1).
# Trial: periodic product of identical open 3x3 tiles, each in the ground state (5 up, 4 down) of the tile Hamiltonian
# with a mean-field boundary potential (used only to choose the state). Its exact energy per site at coupling V is
#   e_trial(V) = [<T + U D>_tile + V( sum_int <n_i n_j> + sum_ext <n_i><n_j> )]/9 ,
# which is affine in V with slope s = (sum_int <n_i n_j> + sum_ext <n_i><n_j>)/9 .  Complete PS would force the ground-state
# energy density at n=1 to equal U/2+4V. Since e(1) <= e_trial(V) by the variational principle (thermodynamic limit of
# L x L tori with L divisible by 3, the product state is a legitimate trial state), complete PS fails as soon as
# e_trial(V) < U/2 + 4V.  If this holds at V0 and s < 4 it holds for all V >= V0 (the gap grows like (4-s)(V-V0)).
import sys, numpy as np, json
sys.path.insert(0,'.')
from tile_var import ham
U=8.0; V0=float(sys.argv[1]) if len(sys.argv)>1 else -2.16
Lx,Ly=3,3; ns=9
idx=lambda x,y:x*Ly+y
bonds=[(idx(x,y),idx(x+1,y)) for x in range(Lx-1) for y in range(Ly)]+[(idx(x,y),idx(x,y+1)) for x in range(Lx) for y in range(Ly-1)]
ext=[(idx(Lx-1,y),idx(0,y)) for y in range(Ly)]+[(idx(x,Ly-1),idx(x,0)) for x in range(Lx)]
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
dens=np.full(ns,1.0); best=None
for it in range(6):
    mf=np.zeros(ns)
    for (i,j) in ext: mf[i]+=V0*dens[j]; mf[j]+=V0*dens[i]
    H0,nmat=ham(ns,bonds,U,np.zeros(ns),5,4,0.0)       # T + U D only
    H,_=ham(ns,bonds,U,np.zeros(ns),5,4,V0)             # T + U D + V0 n n (internal)
    Hmf=H+diags(nmat@mf)
    w,vec=eigsh(Hmf,k=1,which="SA",tol=1e-13); psi=vec[:,0]/np.linalg.norm(vec[:,0])
    dens=(psi**2)@nmat
nn_int=sum(float((psi**2)@(nmat[:,i]*nmat[:,j])) for (i,j) in bonds)
nn_ext=sum(dens[i]*dens[j] for (i,j) in ext)
e0=float(psi@(H0@psi))
s=(nn_int+nn_ext)/ns
e_trial=lambda V:(e0+V*(nn_int+nn_ext))/ns
gap=(U/2+4*V0)-e_trial(V0)
resid=float(np.linalg.norm(Hmf@psi-(psi@(Hmf@psi))*psi))
out=dict(V0=V0,e_trial=e_trial(V0),e_completePS=U/2+4*V0,margin=gap,slope_s=s,norm_err=abs(float(psi@psi)-1),resid=resid,
         complete_PS_excluded_for_all_V_ge_V0=bool(gap>1e-9 and s<4))
print(json.dumps(out,indent=1))
