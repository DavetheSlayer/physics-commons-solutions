import numpy as np, glob, sys
def tcross(t, A, lev):
    i = np.argmax(A < lev)
    if A[i] >= lev: return np.nan
    return t[i-1] + (t[i]-t[i-1])*(A[i-1]-lev)/(A[i-1]-A[i])
def boot(t, X, lev, nb=300, rng=np.random.default_rng(0)):
    n=len(X); v=[tcross(t, X[rng.integers(0,n,n)].mean(0), lev) for _ in range(nb)]
    return np.nanpercentile(v,[10,90])
if __name__ == '__main__':
  pat = sys.argv[1] if len(sys.argv)>1 else 'typ_L*.npz'
  rows=[]
  for fn in sorted(glob.glob(pat), key=lambda s:int(s.split('_L')[1].split('.')[0].split('_')[0])):
      z=np.load(fn); t=z['times']; L=int(z['L']); AE=z['AE']; AS=z['AS']; n=len(AE)
      tE=tcross(t,AE.mean(0),np.exp(-1)); tS=tcross(t,AS.mean(0),np.exp(-1))
      # late plateau of spin wave (finite-size stationary part), mean over last 20% of window
      pS=AS.mean(0)[int(0.8*len(t)):].mean(); pE=AE.mean(0)[int(0.8*len(t)):].mean()
      # plateau-subtracted e^-1 time
      tS2=tcross(t,(AS.mean(0)-pS)/(1-pS),np.exp(-1)); tE2=tcross(t,(AE.mean(0)-pE)/(1-pE),np.exp(-1))
      qE=boot(t,AE,np.exp(-1)); qS=boot(t,AS,np.exp(-1))
      print(f'L={L:2d} n={n:2d} tauE={tE:6.3f} [{qE[0]:.3f},{qE[1]:.3f}] tauS={tS:6.3f} [{qS[0]:.3f},{qS[1]:.3f}] tauS/tauE={tS/tE:5.3f} | late pE={pE:.4f} pS={pS:.4f} sub: tE={tE2:.3f} tS={tS2:.3f} ratio={tS2/tE2:.3f}  maxerr={z["err"].max():.0e}')
