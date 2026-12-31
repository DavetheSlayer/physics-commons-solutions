# Variational upper bound: product of identical rectangular tiles (Lx x Ly, open), each in a fixed-N eigenstate,
# tiled periodically over the plane. Exact energy per site of the product state:
#   e = [<H_tile> + V * sum_{external bonds of one tile, counted once} <n_i><n_j>] / Ntile
# H_tile = -t sum hop + U sum d_i + V sum_{int} n_i n_j + (mean-field boundary field, used only to choose the state).
# Complete PS (energy (U/2+4V) n per site) is excluded whenever e < (U/2+4V)*n_tile.
import sys, itertools, json, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def popc(x): return bin(x).count("1")
def ham(ns,bonds,onsiteU,mf,Nu,Nd,V,t=1.0):
    ups=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nu)]
    dns=[sum(1<<i for i in c) for c in itertools.combinations(range(ns),Nd)]
    iu={u:k for k,u in enumerate(ups)}; idn={d:k for k,d in enumerate(dns)}
    nU,nD=len(ups),len(dns); dim=nU*nD
    Ua=np.array(ups); Da=np.array(dns)
    nu=((Ua[:,None]>>np.arange(ns))&1); nd=((Da[:,None]>>np.arange(ns))&1)
    n=nu[:,None,:]+nd[None,:,:]       # (nU,nD,ns)
    diag=onsiteU*(nu[:,None,:]*nd[None,:,:]).sum(-1)+ (n*np.array(mf)).sum(-1)
    for (i,j) in bonds: diag=diag+V*n[:,:,i]*n[:,:,j]
    rows=[np.arange(dim)];cols=[np.arange(dim)];vals=[diag.ravel().astype(float)]
    def hops(states,index):
        r=[];c=[];v=[]
        for (i,j) in bonds:
            a,b=min(i,j),max(i,j); mask=((1<<b)-1)^((1<<(a+1))-1)
            for k,s in enumerate(states):
                for (x,y) in ((a,b),(b,a)):
                    if (s>>y)&1 and not (s>>x)&1:
                        r.append(index[s^(1<<y)^(1<<x)]); c.append(k); v.append(-t*(-1 if popc(s&mask)%2 else 1))
        return np.array(r,dtype=np.int64),np.array(c,dtype=np.int64),np.array(v,dtype=float)
    ru,cu,vu=hops(ups,iu); rd,cd,vd=hops(dns,idn)
    if len(ru):
        rows.append((ru[:,None]*nD+np.arange(nD)).ravel()); cols.append((cu[:,None]*nD+np.arange(nD)).ravel()); vals.append(np.repeat(vu,nD))
    if len(rd):
        rows.append((np.arange(nU)[:,None]*nD+rd).ravel()); cols.append((np.arange(nU)[:,None]*nD+cd).ravel()); vals.append(np.tile(vd,nU))
    H=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(dim,dim)).tocsr()
    return H,n.reshape(dim,ns)
def tile_energy(Lx,Ly,U,V,Nu,Nd,iters=6):
    idx=lambda x,y:x*Ly+y; ns=Lx*Ly
    bonds=[(idx(x,y),idx(x+1,y)) for x in range(Lx-1) for y in range(Ly)]+[(idx(x,y),idx(x,y+1)) for x in range(Lx) for y in range(Ly-1)]
    # external bonds of one tile counted once: right edge -> left edge of next tile (x), top edge -> bottom edge (y)
    ext=[(idx(Lx-1,y),idx(0,y)) for y in range(Ly)]+[(idx(x,Ly-1),idx(x,0)) for x in range(Lx)]
    dens=np.full(ns,(Nu+Nd)/ns); best=None
    for it in range(iters):
        mf=np.zeros(ns)
        for (i,j) in ext: mf[i]+=V*dens[j]; mf[j]+=V*dens[i]
        H,nmat=ham(ns,bonds,U,np.zeros(ns),Nu,Nd,V)
        Hmf=H+coo_matrix((nmat@mf,(np.arange(H.shape[0]),np.arange(H.shape[0]))),shape=H.shape).tocsr()
        if H.shape[0]<=3000:
            w,vec=np.linalg.eigh(Hmf.toarray()); psi=vec[:,0]
        else:
            w,vec=eigsh(Hmf,k=1,which="SA",tol=1e-12); psi=vec[:,0]
        psi=psi/np.linalg.norm(psi)
        Eint=float(psi@(H@psi)); dens=(psi**2)@nmat
        Eext=V*sum(dens[i]*dens[j] for (i,j) in ext)
        e=(Eint+Eext)/ns
        resid=float(np.linalg.norm(Hmf@psi-(psi@(Hmf@psi))*psi))
        if best is None or e<best[0]: best=(e,dens.tolist(),resid)
    return best
if __name__=="__main__":
    U=8.0
    out=[]
    for (Lx,Ly) in [(2,1),(2,2),(4,2),(3,3)]:
        ns=Lx*Ly; Nu=(ns+1)//2; Nd=ns//2
        for V in np.arange(-2.30,-1.94,0.02):
            e,d,res=tile_energy(Lx,Ly,U,V,Nu,Nd)
            n=(Nu+Nd)/ns; ps=(U/2+4*V)*n
            out.append(dict(tile=f"{Lx}x{Ly}",V=round(V,4),e_var=e,e_PS=ps,beats=bool(e<ps),resid=res))
            print(json.dumps(out[-1]),flush=True)
