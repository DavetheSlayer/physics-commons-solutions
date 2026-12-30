#!/usr/bin/env python3
"""PC-4354 / H17: sharper explicit upper bounds on the coexistence endpoint d_*.

Python 3 standard library only. Every inequality used by the proof is checked in exact
integer/rational arithmetic. Floating point appears only in printed summaries.

Usage:  python3 verify_h17.py [--jobs N]
Steps
  1. Certify lower bounds e_k(l) <= lambda_min of the k-particle hard-core box operator
     for every certificate in certs/ (Collatz-Wielandt, exact integers).      [boxcert.py]
  2. Build G_l(n) = max(e_n(l), max_{2<=k<=n} (n/k) e_k(l)), G_l(0)=G_l(1)=0, and the exact
     lower convex hull Phi_l.  P(d) = max_l l/(l-1) * Phi_l(d) (PROOF.md, Lemmas 1-3).
  3. For every table row check strict violation of (E1') at density d for coupling U:
        y = P(d)/d - min(7, 2/d-3, 4/d-9)/w > 0  and  y^2 > 40*(355/113)/w,  w = U-9,
     together with U >= 16 and d^2 >= 5*106/(2*333*w)  (i.e. d >= x(U)).
  4. Compare with the certificate file h17_certificate.json.
"""
import os, sys, json, time
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from boxcert import certify

BOXES = [(4,k) for k in range(2,9)] + [(5,k) for k in range(2,9)] + [(6,k) for k in range(2,7)] \
      + [(7,k) for k in range(2,5)] + [(8,k) for k in range(2,5)] \
      + [(l,k) for l in (9,10,11,12) for k in (2,3)] + [(l,2) for l in (14,16,18,20,24,28,32)]
PI_UP = F(355,113)      # > pi
PI_LO = F(333,106)      # < pi
ROUND = 10**12

def _cert(lk):
    l,k = lk
    t = time.time()
    f = certify(os.path.join(HERE,'certs',f'box_l{l}_k{k}.bin'), l, k)
    # round DOWN to a rational with denominator 10^12 (still a valid lower bound)
    num = (f.numerator * ROUND) // f.denominator
    return l, k, F(num, ROUND), time.time()-t

def run_forked(order, jobs):
    """Pipe-and-fork parallelism (avoids /dev/shm, which multiprocessing needs)."""
    import math
    groups = [[] for _ in range(max(1, jobs))]; load = [0]*len(groups)
    for lk in order:
        g = load.index(min(load)); groups[g].append(lk); load[g] += math.comb(lk[0]**2, lk[1])*lk[1]
    kids = []
    for g in groups:
        if not g: continue
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            os.close(r)
            try:
                out = []
                for lk in g:
                    l, k, f, dt = _cert(lk)
                    out.append('%d %d %d %d %.1f' % (l, k, f.numerator, f.denominator, dt))
                os.write(w, ('\n'.join(out) + '\n').encode())
                os._exit(0)
            except BaseException as e:
                os.write(w, ('ERROR %r\n' % (e,)).encode()); os._exit(1)
        os.close(w); kids.append((pid, r))
    res = []
    for pid, r in kids:
        data = b''
        while True:
            chunk = os.read(r, 65536)
            if not chunk: break
            data += chunk
        os.close(r)
        _, st = os.waitpid(pid, 0)
        assert st == 0, data.decode()
        for line in data.decode().split('\n'):
            if line:
                l, k, n, dd, dt = line.split()
                res.append((int(l), int(k), F(int(n), int(dd)), float(dt)))
    assert len(res) == len(order)
    return res

def row_f_lo(l, j):
    """Exact lower bound for f_l(j) = sum_{p<j} (2 - 2 cos(pi p / l)) = sum_{p<j} 4 sin^2(pi p/(2l)).
    sin is increasing on [0, pi/2] and sin x >= x - x^3/6 >= 0 for 0 <= x <= sqrt(6); we use x = PI_LO p/(2l)."""
    a = []
    for p in range(l):
        x = PI_LO * p / (2*l)
        s_ = x - x**3/6
        assert s_ >= 0
        a.append(4*s_*s_)
    # a_p <= 2 - 2cos(pi p/l); replace by the nondecreasing minorant a'_p = min_{q>=p} a_q,
    # so that the partial sums are convex in j (Jensen step of Lemma 4)
    for p in range(l-2, -1, -1):
        a[p] = min(a[p], a[p+1])
    return sum(a[:j], F(0))

def row_bound_lo(l, n):
    """Lemma 4: E_l(n) >= 2 l fhat_l(n/l), fhat = piecewise-linear interpolation of f_l (convex)."""
    q = F(n, l); j = q.numerator // q.denominator; fr = q - j
    a = row_f_lo(l, j); b = row_f_lo(l, min(j+1, l))
    return 2*l*(a + fr*(b - a))

def hull_points(l, e):
    N = l*l
    # convexity of the exact lower bound sequence row_f_lo(l, .) (needed for the Jensen step)
    seq = [row_f_lo(l, j) for j in range(l+1)]
    assert all(seq[j+1]-seq[j] >= seq[j]-seq[j-1] for j in range(1, l))
    def G(n):
        if n <= 1: return F(0)
        best = row_bound_lo(l, n)
        if n in e: best = max(best, e[n])
        for k,ek in e.items():
            if 2 <= k <= n: best = max(best, F(n,k)*ek)
        return best
    pts = [(F(n,N), G(n)/N) for n in range(N+1)]
    h = []
    for p in pts:
        while len(h) >= 2 and (h[-1][1]-h[-2][1])*(p[0]-h[-2][0]) >= (p[1]-h[-2][1])*(h[-1][0]-h[-2][0]):
            h.pop()
        h.append(p)
    return h

def eval_hull(h, d):
    for a,b in zip(h, h[1:]):
        if a[0] <= d <= b[0]:
            return a[1] + (b[1]-a[1])*(d-a[0])/(b[0]-a[0])
    raise ValueError

def P(d, hulls):
    best, arg = F(0), None
    for l,h in hulls.items():
        v = F(l,l-1)*eval_hull(h, d)
        if v > best: best, arg = v, l
    return best, arg

def violates(d, U, hulls, p=None):
    w = F(U) - 9
    if U < 16: return False
    if d*d < F(5*106, 2*333)/w: return False          # need d >= x = sqrt(5/(2 pi w))
    if p is None: p,_ = P(d, hulls)
    m = min(F(7), 2/d-3, 4/d-9)
    y = p/d - m/w
    return y > 0 and y*y > 40*PI_UP/w

def min_threshold(d, hulls, lo=16, hi=10**13):
    p,_ = P(d, hulls)
    if not violates(d, hi, hulls, p): return None
    while hi - lo > 1:
        mid = (lo+hi)//2
        if violates(d, mid, hulls, p): hi = mid
        else: lo = mid
    return hi

def float_P(d, fh):
    best = 0.0
    for l,h in fh.items():
        for a,b in zip(h, h[1:]):
            if a[0] <= d <= b[0]:
                v = l/(l-1)*(a[1] + (b[1]-a[1])*(d-a[0])/(b[0]-a[0])); best = max(best, v); break
    return best

def check_averaging_identity():
    """Exact check of Lemma 1 on small tori: l(l-1) (4J - T_J) = sum over all V translates of K_box."""
    import itertools
    for L, l, J in [(4,3,1),(4,3,2),(4,3,3),(4,4,2),(5,3,2),(5,4,3),(6,4,2)]:
        V = L*L
        subs = [frozenset(c) for c in itertools.combinations(range(V), J)]
        idx = {s:i for i,s in enumerate(subs)}
        def site(x,y): return (x % L)*L + (y % L)
        tor = set()
        for x in range(L):
            for y in range(L):
                tor.add(frozenset((site(x,y), site(x+1,y)))); tor.add(frozenset((site(x,y), site(x,y+1))))
        def op(bonds):            # sum_b k_b as a dict-of-dicts integer matrix
            M = {}
            for s in subs:
                i = idx[s]; row = M.setdefault(i, {})
                for b in bonds:
                    a, c = tuple(b)
                    na, nc = (a in s), (c in s)
                    row[i] = row.get(i, 0) + na + nc
                    if na != nc:
                        t = (s - {a}) | {c} if na else (s - {c}) | {a}
                        j = idx[t]; row[j] = row.get(j, 0) - 1
            return M
        lhs = op(tor)
        lhs = {i: {j: l*(l-1)*v for j,v in r.items()} for i,r in lhs.items()}
        rhs = {}
        for tx in range(L):
            for ty in range(L):
                bonds = []
                for x in range(l):
                    for y in range(l):
                        if x+1 < l: bonds.append(frozenset((site(tx+x,ty+y), site(tx+x+1,ty+y))))
                        if y+1 < l: bonds.append(frozenset((site(tx+x,ty+y), site(tx+x,ty+y+1))))
                for i,r in op(bonds).items():
                    R = rhs.setdefault(i, {})
                    for j,v in r.items(): R[j] = R.get(j,0) + v
        clean = lambda M: {i: {j:v for j,v in r.items() if v} for i,r in M.items()}
        assert clean(lhs) == clean(rhs), (L,l,J)
        # and 4J - T_J: diagonal 4J, -1 per move to a vacant neighbour
        T = clean(op(tor))
        for s in subs:
            i = idx[s]
            assert T[i][i] == 4*J and all(v == -1 for j,v in T[i].items() if j != i)
    print('Step 0: averaging identity l(l-1)(4J-T_J) = sum_tau K_{B+tau} verified exactly on 7 small cases')

def main():
    check_averaging_identity()
    jobs = 4
    if '--jobs' in sys.argv: jobs = int(sys.argv[sys.argv.index('--jobs')+1])
    t0 = time.time()
    print('Step 1: exact Collatz-Wielandt certificates for', len(BOXES), 'box energies')
    order = sorted(BOXES, key=lambda lk: -__import__('math').comb(lk[0]**2, lk[1]))
    res = run_forked(order, jobs)
    E = {}
    for l,k,f,dt in sorted(res):
        E.setdefault(l,{})[k] = f
        assert f > 0
    for l in sorted(E):
        print('  l=%2d ' % l + '  '.join('e_%d>=%.9f' % (k, float(E[l][k])) for k in sorted(E[l])))
    print('Step 2: exact convex hulls')
    hulls = {l: hull_points(l, E[l]) for l in E}
    fh = {l: [(float(a), float(b)) for a,b in h] for l,h in hulls.items()}
    rows_d = [F(2,5), F(1,4), F(1,5), F(1,8), F(1,10), F(1,20), F(1,30), F(1,50), F(1,100), F(1,200)]
    old_d = {F(2,5):144, F(1,4):825, F(1,5):1951, F(1,8):12220, F(1,10):29537, F(1,20):466431}
    print('Step 3a: thresholds  d_* < d  for all U >= U_d')
    out = {'box_lower_bounds': {f'{l},{k}': str(E[l][k]) for l in E for k in E[l]}, 'rows_density': {}, 'rows_coupling': {}}
    for d in rows_d:
        U = min_threshold(d, hulls)
        assert violates(d, U, hulls) and not violates(d, U-1, hulls)
        p,l = P(d, hulls)
        out['rows_density'][str(d)] = U
        print('  d=%-6s U_d=%-9d (box l=%d, P(d)/d=%.5f)%s' % (d, U, l, float(p/d),
              ('   [#10312: %d]' % old_d[d]) if d in old_d else ''))
    print('Step 3b: endpoint bounds  d_* < d_U  at fixed U (d_U on the grid j/20000, checked exactly)')
    old_U = {10**8: F(7,500), 10**10: F(17,10000)}
    for e10 in range(3, 11):
        U = 10**e10
        # smallest grid density j/100000 with a strict violation (scan coarse then fine)
        # untrusted float search for a candidate; the reported value is then checked exactly
        w = U - 9.0
        import math
        cand = None
        for j in range(1, 20001):
            d = j/20000.0
            if d*d >= 5/(2*math.pi*w) and float_P(d, fh)/d - min(7, 2/d-3, 4/d-9)/w > 2*math.sqrt(10*math.pi/w)*1.0001:
                cand = j; break
        j = cand
        while not violates(F(j, 20000), U, hulls): j += 1
        best = F(j, 20000)
        out['rows_coupling'][str(U)] = str(best)
        print('  U=1e%-2d d_* < %s (=%.5f)%s' % (e10, best, float(best),
              ('   [#10312: %s]' % old_U[U]) if U in old_U else ''))
    ref = os.path.join(HERE, 'h17_certificate.json')
    if os.path.exists(ref) and '--write' not in sys.argv:
        stored = json.load(open(ref))
        assert stored == json.loads(json.dumps(out)), 'certificate mismatch'
        print('Step 4: matches h17_certificate.json')
    else:
        json.dump(out, open(ref,'w'), indent=1); print('Step 4: wrote h17_certificate.json')
    print('ALL CHECKS PASSED (%.0f s)' % (time.time()-t0))

if __name__ == '__main__':
    main()
