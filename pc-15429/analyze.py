import numpy as np, sys
def crossings(t, y):
    """return list of (time, direction) of sign changes of y (linear interp)"""
    out = []
    s = np.sign(y)
    for k in range(1, len(y)):
        if s[k-1] > 0 and s[k] <= 0 or s[k-1] < 0 and s[k] >= 0:
            if s[k-1] == 0: continue
            tc = t[k-1] + (t[k]-t[k-1]) * y[k-1] / (y[k-1]-y[k])
            out.append((tc, 'down' if s[k-1] > 0 else 'up'))
    return out
def tI(t, I, Ib):
    c = [x for x in crossings(t[1:], I[1:]-Ib) if x[1]=='down']
    return c[0][0] if c else np.inf
def tG(t, G, Gb):
    c = crossings(t[1:], G[1:]-Gb)
    d = [k for k,x in enumerate(c) if x[1]=='down']
    if not d: return np.nan, np.inf
    e = c[d[0]][0]
    u = [x[0] for x in c[d[0]+1:] if x[1]=='up']
    return e, (u[0] if u else np.inf)
def summary(fn, nb=300, seed=0):
    z = np.load(fn); t = z['times']
    I, G, Ib, Gb = z['I'], z['G'], z['Ibar'], z['Gbar']
    n = len(I)
    est = (tI(t, I.mean(0), Ib.mean()),) + tG(t, G.mean(0), Gb.mean())
    rng = np.random.default_rng(seed); bs = []
    for _ in range(nb):
        k = rng.integers(0, n, n)
        bs.append((tI(t, I[k].mean(0), Ib[k].mean()),) + tG(t, G[k].mean(0), Gb[k].mean()))
    bs = np.array(bs)
    return n, est, np.percentile(bs, [10, 50, 90], axis=0)
if __name__ == '__main__':
    for fn in sys.argv[1:]:
        n, est, q = summary(fn)
        print(fn, 'n=%d'%n, 'tI=%.3f [%.3f,%.3f]'%(est[0], q[0,0], q[2,0]), 'Gearly=%.3f'%est[1], 'Gret=%.3f [%.3f,%.3f]'%(est[2], q[0,2], q[2,2]))
