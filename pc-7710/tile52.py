import sys; sys.path.insert(0,'.')
from tile_var import tile_energy
import json, numpy as np
U=8.0
for (Lx,Ly) in [(5,2)]:
    ns=Lx*Ly; Nu=ns//2; Nd=ns//2
    for V in [-2.20,-2.19,-2.18,-2.17,-2.16,-2.15]:
        e,d,res=tile_energy(Lx,Ly,U,V,Nu,Nd,iters=4)
        print(json.dumps(dict(tile=f"{Lx}x{Ly}",V=V,e_var=e,e_PS=U/2+4*V,beats=bool(e<U/2+4*V),resid=res)),flush=True)
