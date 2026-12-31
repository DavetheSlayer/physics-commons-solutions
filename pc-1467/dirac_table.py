
import numpy as np, glob, re
from fvmc import binerr
rows={}
for f in sorted(glob.glob('dirac_E_N*_tw*.npy')):
    N=int(re.search(r'N(\d+)',f).group(1)); e=np.load(f); m,s=binerr(e)
    rows.setdefault(N,[]).append((m,s,f[-8:-4],len(e)))
for N in sorted(rows): print(N, ['%s %.5f(%d) n=%d'%(t,m,round(s*1e5),n) for m,s,t,n in rows[N]])
