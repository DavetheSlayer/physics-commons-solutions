import json,sys,numpy as np
f=sys.argv[1]
rows=[json.loads(l) for l in open(f)]
rows.sort(key=lambda d:(d['U'] if d['U']>0 else 1e9, d['tp']))
for d in rows:
    # find best q on (th,th) family
    fam=[(s[0],s[1],s[2]) for s in d['Sq'] if abs(s[0]-s[1])<1e-4]
    b=max(fam,key=lambda s:s[2]); best=max(d['Sq'],key=lambda s:s[2])
    th=b[0] if b[0]<=np.pi+1e-6 else 2*np.pi-b[0]
    famstr=' '.join(f"{(s[0] if s[0]<=np.pi+1e-6 else 2*np.pi-s[0])/np.pi:.2f}:{s[2]:.2f}" for s in sorted(fam))
    print(f"U={'inf' if d['U']<=0 else d['U']:>4} tp={d['tp']:<4} S={d['Stot']:.2f} ndeg={d['ndeg']} E0={d['E'][0]:.5f} gap={d['E'][1]-d['E'][0]:.4f} th*/pi={th/np.pi:.3f} S(th*)={b[2]:.3f} globalpeak=({best[0]/np.pi:.2f},{best[1]/np.pi:.2f})pi {best[2]:.3f} | {famstr}")
