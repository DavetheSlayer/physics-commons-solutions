
"""Momentum-space SBMFT for 12-site (2x2) supercell ansatz on kagome."""
import numpy as np, sys
from kag import cuboc1_vectors, spinor
def bondlist():
    out=[]  # (s, t, d1, d2): site s in supercell 0, site t in supercell (d1,d2)
    def lab(m,n,s): return (3*((m%2)*2+(n%2))+s, m//2, n//2)
    for m in range(2):
        for n in range(2):
            rules=[((m,n,0),(m,n,1)),((m,n,0),(m,n,2)),((m,n,1),(m,n,2)),
                   ((m,n,1),(m+1,n,0)),((m,n,1),(m+1,n-1,2)),((m,n,2),(m,n+1,0))]
            for a,b in rules:
                sa,_,_=lab(*a); sb,d1,d2=lab(*b)
                out.append((sa,sb,d1,d2))
    return out
BL=bondlist(); NS=12
def classical(V,S=0.5):
    Z=[spinor(v) for v in V]
    A=np.array([S*(Z[s][0]*Z[t][1]-Z[s][1]*Z[t][0]) for s,t,_,_ in BL])
    B=np.array([S*np.vdot(Z[s],Z[t]) for s,t,_,_ in BL])
    return A,B
def kgrid(L):
    k=2*np.pi*np.arange(L)/L
    K1,K2=np.meshgrid(k,k,indexing='ij'); return K1.ravel(),K2.ravel()
def Mk(A,B,lam,K1,K2,J=1.0):
    nk=len(K1)
    h=np.zeros((nk,NS,NS),complex); hm=np.zeros((nk,NS,NS),complex); D=np.zeros((nk,NS,NS),complex)
    for b,(s,t,d1,d2) in enumerate(BL):
        ph=np.exp(1j*(K1*d1+K2*d2))
        # h_st(dR)+=J B*/2 ; h_ts(-dR)+=J B/2
        h[:,s,t]+=J*np.conj(B[b])/2*ph; h[:,t,s]+=J*B[b]/2*np.conj(ph)
        hm[:,s,t]+=J*np.conj(B[b])/2*np.conj(ph); hm[:,t,s]+=J*B[b]/2*ph
        D[:,s,t]+=-J*A[b]/2*ph; D[:,t,s]+=J*A[b]/2*np.conj(ph)
    I=np.eye(NS)
    top=np.concatenate([h+lam*I,D],axis=2); bot=np.concatenate([np.conj(np.transpose(D,(0,2,1))),np.transpose(hm,(0,2,1))+lam*I],axis=2)
    return np.concatenate([top,bot],axis=1)
def bogo(M):
    N=NS; eta=np.r_[np.ones(N),-np.ones(N)]
    Kc=np.conj(np.transpose(np.linalg.cholesky(M),(0,2,1)))
    W=Kc*eta[None,None,:]@np.conj(np.transpose(Kc,(0,2,1)))
    w,U=np.linalg.eigh(W)
    w=w[:,::-1]; U=U[:,:,::-1]
    om=np.abs(w)
    T=np.linalg.solve(Kc,U*np.sqrt(om)[:,None,:])
    return T,om[:,:N]
def expect(T,K1,K2):
    N=NS; nk=len(K1)
    G=T[:,:,:N]@np.conj(np.transpose(T[:,:,:N],(0,2,1)))
    Guu=G[:,:N,:N]; Gul=G[:,:N,N:]; Gll=G[:,N:,N:]
    Ae=[];Be=[]
    for (s,t,d1,d2) in BL:
        ph=np.exp(1j*(K1*d1+K2*d2))
        bu=np.mean(ph*Guu[:,t,s]); bd=np.mean(np.conj(ph)*Gll[:,s,t])
        Be.append(0.5*(bu+bd))
        a1=np.mean(np.conj(ph)*Gul[:,s,t]); a2=np.mean(ph*Gul[:,t,s])
        Ae.append(0.5*(a1-a2))
    n=np.real(np.mean(np.einsum('kii->ki',Guu)-1+np.einsum('kii->ki',Gll),axis=0))
    return np.array(Ae),np.array(Be),n
def lammin(A,B,K1,K2):
    lo,hi=0.0,5.0
    for _ in range(50):
        mid=(lo+hi)/2
        try: np.linalg.cholesky(Mk(A,B,mid,K1,K2)); hi=mid
        except np.linalg.LinAlgError: lo=mid
    return hi
def solve_lam(A,B,S,K1,K2):
    lm=lammin(A,B,K1,K2); lo=lm*(1+1e-10); hi=lm+5
    for _ in range(60):
        mid=0.5*(lo+hi)
        T,om=bogo(Mk(A,B,mid,K1,K2)); n=expect(T,K1,K2)[2].mean()
        if n>2*S: lo=mid
        else: hi=mid
    return 0.5*(lo+hi),lm
def run(S,L=12,iters=400,mix=0.5,tol=1e-8,A=None,B=None,verbose=True):
    V,_,_=cuboc1_vectors()
    if A is None: A,B=classical(V,S)
    K1,K2=kgrid(L)
    for it in range(iters):
        lam,lm=solve_lam(A,B,S,K1,K2)
        T,om=bogo(Mk(A,B,lam,K1,K2)); Ae,Be,n=expect(T,K1,K2)
        err=max(abs(Ae-A).max(),abs(Be-B).max())
        A=mix*Ae+(1-mix)*A; B=mix*Be+(1-mix)*B
        if verbose and it%5==0:
            print(it,'err %.2e lam %.6f gap %.5f |A| %.5f-%.5f |B| %.5f-%.5f E %.6f'%(err,lam,om.min(),abs(A).min(),abs(A).max(),abs(B).min(),abs(B).max(),2*np.mean(abs(B)**2-abs(A)**2)),flush=True)
        if err<tol: break
    return A,B,lam,2*np.mean(abs(B)**2-abs(A)**2),om.min()
if __name__=='__main__':
    S=float(sys.argv[1]); L=int(sys.argv[2])
    A,B,lam,E,gap=run(S,L)
    print('FINAL S',S,'L',L,'E',E,'lam',lam,'gap',gap,'|A|',abs(A).mean(),'|B|',abs(B).mean())
    np.savez('ksbmft_S%.3f_L%d.npz'%(S,L),A=A,B=B,lam=lam,E=E)
