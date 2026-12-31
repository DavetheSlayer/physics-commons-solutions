#!/usr/bin/env python3
"""PC-4354 / H17 v2: capacity lower bounds for hard-core bosons in boxes -> sharper asymptotic and
small-density endpoint bounds.  Builds on ../h17 (issue #15541), whose verifier and certificates are reused.

Requires Python 3 and mpmath (pure Python; outward-rounded interval arithmetic).  Exact rationals elsewhere.
Usage:  python3 verify_h17_v2.py [--reuse-v1] [--jobs N] [--write]
  --reuse-v1  take the 40 box lower bounds from ../h17/h17_certificate.json (checked by ../h17/verify_h17.py)
              instead of re-certifying them here (saves ~90 s)
Steps
  1. v1 box certificates (Collatz-Wielandt, exact integers).
  2. Theorem A: certified lam_n(l) <= E_l(n) for many (l, n): interval check of lam < eps_1 and lam*S_l(lam) <= C(n,2).
  3. Exact hulls, P(d) = max_l l/(l-1) Phi_l(d), thresholds (same exact test (E1') as v1).
  4. Constants of the all-l analytic bound (Lemma 7) and of Theorem C, interval-checked.
  5. Compare with h17v2_certificate.json.
"""
import os, sys, json, time, math
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
V1 = os.path.join(HERE, '..', 'h17')
sys.path.insert(0, V1); sys.path.insert(0, HERE)
import verify_h17 as v1
from capbound import lam_lower, check_lambda, S_upper, eps1_lower
import mpmath
from mpmath import iv

L_SMALL = list(range(4, 33))                     # full v1 hull (with Lemma 4 rows)
L_LARGE = list(range(33, 65)) + [72, 80, 90, 100, 113, 128, 144, 160, 180, 200, 226, 256, 288, 320, 360,
           400, 450, 512, 576, 640, 720, 800, 900, 1000, 1130, 1280, 1440, 1600, 1800, 2000]

def reduced_hull(l, g):
    """Exact lower hull for large l.  g: {n: lower bound on E_l(n)} for 2<=n<=nmax.  G(n) for n<=nmax is
    max(g[n], max_k (n/k) g[k]); for nmax < n <= l^2 we use G(n) = sigma*n, sigma = max_k g[k]/k (Lemma 3),
    collinear, so only n = nmax+1 and n = l^2 are needed."""
    N = l*l; nmax = max(g)
    def G(n):
        if n <= 1: return F(0)
        best = g.get(n, F(0))
        for k, gk in g.items():
            if k <= n: best = max(best, F(n, k)*gk)
        return best
    sigma = max(gk/k for k, gk in g.items())
    pts = [(F(n, N), G(n)/N) for n in range(nmax+1)] + [(F(nmax+1, N), sigma*(nmax+1)/N), (F(1), sigma*N/N)]
    h = []
    for p in pts:
        while len(h) >= 2 and (h[-1][1]-h[-2][1])*(p[0]-h[-2][0]) >= (p[1]-h[-2][1])*(h[-1][0]-h[-2][0]):
            h.pop()
        h.append(p)
    return h

def analytic_table(ls):
    out = {}
    for l in ls:
        out[l] = {}
        n = 2
        while True:
            lam = lam_lower(l, n)
            if lam is None: break
            out[l][n] = lam
            if n > 2 and lam == out[l][n-1]: break      # saturated at eps_1: larger n give the same value
            n += 1
    return out

def step4_constants():
    """Lemma 7 / Theorem B / Theorem C constants, outward-rounded."""
    iv.prec = 96
    pi = iv.pi
    a1 = iv.log(1 + iv.sqrt(2))                     # asinh(1)
    assert a1.a > 0.8813
    r = 4*F(8813, 10000)                             # 2*l*theta_p >= 2*(2*0.8813) p  -> exponent 3.5252 p
    kap = iv.mpf(0)
    for p in range(1, 60):
        kap += 1/(p*(iv.exp(iv.mpf(r.numerator)/r.denominator*p) - 1))
    kap += iv.mpf(2)*iv.exp(-iv.mpf(352)*59/100)      # crude tail bound (each further term < 2e^{-3.52 p}/p, p >= 60)
    cstar = pi + iv.log(4/pi) + pi*kap
    assert cstar.b < 3.49, cstar
    # Lemma 7 validity for n = 2 needs 1 < (4/pi^2)(ln l - 1) at l = 33
    assert (4/pi**2*(iv.log(33) - 1)).a > 1
    # Theorem C: d <= 1/545, l = ceil(sqrt(2/d)) >= 34, s = l^2 d in [2, (sqrt2+sqrt d)^2] subset [2, 2.123]
    smax = (iv.sqrt(2) + iv.sqrt(iv.mpf(1)/545))**2
    assert smax.b < 2.123
    fmin = (1 - 1/iv.mpf(2.123))/iv.mpf(2.123)        # (1-1/s)/s is decreasing for s >= 2
    A = 2*pi*fmin                                     # P/d >= A d /(ln l + c* + pi/2)
    B0 = 3.49 + pi/2
    lnfac = iv.log(iv.mpf(2.123))/2                   # ln l <= (1/2) ln(1/d) + (1/2) ln 2.123
    A2 = 2*A; B2 = 2*(B0 + lnfac)                     # P/d >= A2 d /(ln(1/d) + B2)
    assert A2.a >= 3.1310 and B2.b <= 10.875, (A2, B2)
    eta = 7/(2*iv.sqrt(10*pi*100))                    # 7/w <= eta * 2 sqrt(10 pi/w) for w >= 100
    K = 40*pi*(1+eta)**2/iv.mpf(3.1310)**2
    assert eta.b < 0.06245 and K.b < 14.47, (eta, K)
    return dict(c_star='<3.49', kappa=float(kap.b), A2=float(A2.a), B2=float(B2.b), K=float(K.b))

def main():
    t0 = time.time()
    jobs = int(sys.argv[sys.argv.index('--jobs')+1]) if '--jobs' in sys.argv else 2
    # Step 1
    if '--reuse-v1' in sys.argv:
        st = json.load(open(os.path.join(V1, 'h17_certificate.json')))['box_lower_bounds']
        E = {}
        for k, v in st.items():
            l, n = map(int, k.split(',')); E.setdefault(l, {})[n] = F(v)
        print('Step 1: reused 40 v1 box bounds from ../h17/h17_certificate.json')
    else:
        res = v1.run_forked(sorted(v1.BOXES, key=lambda lk: -math.comb(lk[0]**2, lk[1])*lk[1]), jobs)
        E = {}
        for l, k, f, dt in res: E.setdefault(l, {})[k] = f
        print('Step 1: re-certified %d v1 box bounds (exact integers)' % len(res))
    # Step 2
    t1 = time.time()
    A = analytic_table(L_SMALL + L_LARGE)
    nA = sum(len(v) for v in A.values())
    print('Step 2: Theorem A certified %d values lam_n(l) <= E_l(n), l in [4, 2000], n <= %d (%.0f s)'
          % (nA, max(max(v) for v in A.values() if v), time.time()-t1))
    for l in (4, 6, 12, 32, 64, 256, 2000):
        print('   l=%-5d ' % l + '  '.join('n=%d: %.6g' % (n, float(x)) for n, x in sorted(A[l].items()))
              + ('   [v1 certs: ' + ', '.join('%d: %.6g' % (n, float(x)) for n, x in sorted(E[l].items()) if n <= 4) + ']' if l in E else ''))
    # Step 3
    hulls = {}
    for l in L_SMALL:
        e = dict(E.get(l, {}))
        for n, x in A[l].items(): e[n] = max(e.get(n, F(0)), x)
        if e: hulls[l] = v1.hull_points(l, e)
    for l in L_LARGE:
        if A[l]: hulls[l] = reduced_hull(l, A[l])
    hulls_v1 = {l: v1.hull_points(l, E[l]) for l in E}
    print('Step 3a: thresholds  d_* < d  for all U >= U_d   (v1 = issue #15541)')
    rows_d = [F(2,5), F(1,4), F(1,5), F(1,8), F(1,10), F(1,20), F(1,30), F(1,50), F(1,100), F(1,200),
              F(1,500), F(1,1000), F(1,2000), F(1,5000), F(1,10000)]
    out = {'analytic_box_bounds': {'%d,%d' % (l, n): str(x) for l in A for n, x in sorted(A[l].items())},
           'rows_density': {}, 'rows_density_v1': {}, 'rows_coupling': {}}
    for d in rows_d:
        U = v1.min_threshold(d, hulls); Uv1 = v1.min_threshold(d, hulls_v1)
        assert U is not None and v1.violates(d, U, hulls) and not v1.violates(d, U-1, hulls)
        p, l = v1.P(d, hulls)
        out['rows_density'][str(d)] = U; out['rows_density_v1'][str(d)] = Uv1
        print('  d=%-7s U_d=%-12d (l=%-4d P/d=%.6f)   v1: %s' % (d, U, l, float(p/d), Uv1))
    print('Step 3b: endpoint bounds  d_* < d_U  at fixed U (exact check; d_U rounded up to 4 significant digits)')
    fh = {l: [(float(a), float(b)) for a, b in h] for l, h in hulls.items()}
    for e10 in range(3, 13):
        U = 10**e10; w = U - 9.0
        def fv(d): return d*d >= 5/(2*math.pi*w) and v1.float_P(d, fh)/d - min(7, 2/d-3, 4/d-9)/w > 2*math.sqrt(10*math.pi/w)*1.0001
        lo, hi = 1e-7, 0.9
        for _ in range(60):
            mid = math.sqrt(lo*hi)
            if fv(mid): hi = mid
            else: lo = mid
        ex = math.floor(math.log10(hi)) - 3
        j = math.ceil(hi / 10**ex)
        den = 10**(-ex) if ex < 0 else 1
        while not v1.violates(F(j, den) if ex < 0 else F(j*10**ex), U, hulls): j += 1
        best = F(j, den)
        out['rows_coupling'][str(U)] = str(best)
        print('  U=1e%-2d d_* < %-12s (=%.4g)' % (e10, best, float(best)))
    # Step 4
    c = step4_constants()
    print('Step 4: Lemma 7 constant c* < 3.49 (kappa <= %.5f);  Theorem C: P/d >= %.4f d/(ln(1/d)+%.3f) for d <= 1/545,'
          ' U_d <= 9 + 14.47 (ln(1/d)+10.875)^2/d^2  [checked]' % (c['kappa'], c['A2'], c['B2']))
    # sanity: Theorem C threshold versus the exact test at a few densities (Theorem C must be weaker)
    for d in (F(1,1000), F(1,10000)):
        lnd = math.log(float(1/d)); Uc = 9 + 14.47*(lnd + 10.875)**2/float(d)**2
        print('   d=%s: Theorem C gives U_d <= %.3g; exact computation above gives %s' % (d, Uc, out['rows_density'].get(str(d))))
    ref = os.path.join(HERE, 'h17v2_certificate.json')
    if os.path.exists(ref) and '--write' not in sys.argv:
        assert json.load(open(ref)) == json.loads(json.dumps(out)), 'certificate mismatch'
        print('Step 5: matches h17v2_certificate.json')
    else:
        json.dump(out, open(ref, 'w'), indent=1); print('Step 5: wrote h17v2_certificate.json')
    print('ALL CHECKS PASSED (%.0f s)' % (time.time()-t0))

if __name__ == '__main__':
    main()
