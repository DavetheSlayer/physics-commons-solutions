#!/usr/bin/env python3
"""Exact infinite-temperature typicality dynamics of two holes in a two-leg t-J ladder
(t_perp = 0, XXZ exchange J S^z S^z + alpha J/2 (S+S- + h.c.) on leg and rung bonds, open BC).

Squeezed-space basis: (xA, xB, sigma) with xA, xB the hole positions (one hole per leg, holes cannot
change legs) and sigma the 2L-2 remaining spins in squeezed order:
  bits 0..L-2   : leg A spins in order along the leg skipping the hole
  bits L-1..2L-3: leg B spins likewise.
Hole hopping changes only xA (or xB); the squeezed configuration is unchanged (no fermion sign on an
open chain with leg-major ordering). Total S^z is conserved; sectors nup and n-nup are related by the
global spin flip, which commutes with H, so only nup >= n/2 is evolved (weight 2 for nup > n/2).
The infinite-temperature ensemble is sampled with Gaussian random spin vectors (typicality); several
independent vectors give a jackknife error bar.
Units: t_parallel = 1, hbar = 1.
"""
import numpy as np, numba as nb, argparse, time, sys, itertools, json
from math import comb

def sector_basis(n, nup):
    states = np.array([sum(1 << b for b in c) for c in itertools.combinations(range(n), nup)], dtype=np.int64)
    states.sort()
    idx = -np.ones(1 << n, dtype=np.int32)
    idx[states] = np.arange(len(states), dtype=np.int32)
    return states, idx

@nb.njit(cache=True)
def bonds_for(L, xA, xB, out):
    # returns number of bonds; out[k] = (bit_i, bit_j)
    nb_ = 0
    for k in range(L - 2):            # leg A squeezed pairs (k,k+1), except across the hole
        if k != xA - 1:
            out[nb_, 0] = k; out[nb_, 1] = k + 1; nb_ += 1
    for k in range(L - 2):            # leg B
        if k != xB - 1:
            out[nb_, 0] = L - 1 + k; out[nb_, 1] = L - 1 + k + 1; nb_ += 1
    for i in range(L):                # rungs
        if i != xA and i != xB:
            kA = i if i < xA else i - 1
            kB = i if i < xB else i - 1
            out[nb_, 0] = kA; out[nb_, 1] = L - 1 + kB; nb_ += 1
    return nb_

@nb.njit(cache=True, parallel=True)
def apply_H(psi, out, states, idx, L, J, alpha, shift):
    # psi, out: (L, L, D, R). out = (H - shift) psi
    D = psi.shape[2]; R = psi.shape[3]
    jz = 0.25 * J; jxy = 0.5 * alpha * J
    for xx in nb.prange(L * L):
        xA = xx // L; xB = xx % L
        bl = np.empty((3 * L, 2), dtype=np.int64)
        nbd = bonds_for(L, xA, xB, bl)
        for s in range(D):
            st = states[s]
            dg = -shift
            for r in range(R):
                out[xA, xB, s, r] = 0.0
            for b in range(nbd):
                bi = (st >> bl[b, 0]) & 1; bj = (st >> bl[b, 1]) & 1
                if bi == bj:
                    dg += jz
                else:
                    dg -= jz
                    if jxy != 0.0:
                        s2 = idx[st ^ ((1 << bl[b, 0]) | (1 << bl[b, 1]))]
                        for r in range(R):
                            out[xA, xB, s, r] += jxy * psi[xA, xB, s2, r]
            for r in range(R):
                v = dg * psi[xA, xB, s, r]
                if xA > 0: v -= psi[xA - 1, xB, s, r]
                if xA < L - 1: v -= psi[xA + 1, xB, s, r]
                if xB > 0: v -= psi[xA, xB - 1, s, r]
                if xB < L - 1: v -= psi[xA, xB + 1, s, r]
                out[xA, xB, s, r] += v

def lanczos_extremes(Hop, shape, dtype, k=60, seed=1):
    rng = np.random.default_rng(seed)
    v = rng.standard_normal(shape).astype(dtype); v /= np.linalg.norm(v)
    vprev = np.zeros_like(v); w = np.empty_like(v)
    a = []; b = []; beta = 0.0
    for j in range(k):
        Hop(v, w)
        al = np.vdot(v, w).real
        w -= al * v + beta * vprev
        beta = np.linalg.norm(w)
        a.append(al); b.append(beta)
        if beta < 1e-10: break
        vprev, v = v, w / beta
        w = np.empty_like(v)
    T = np.diag(a) + np.diag(b[:-1], 1) + np.diag(b[:-1], -1)
    ev = np.linalg.eigvalsh(T)
    return ev[0], ev[-1]

def cheb_step(Hop, psi, dt, emin, emax, tol=1e-13):
    """psi <- exp(-i H dt) psi via Chebyshev expansion. Hop(v,out) computes H v."""
    from scipy.special import jv
    a = 0.5 * (emax - emin); c = 0.5 * (emax + emin)
    x = a * dt
    K = int(x + 12 * x ** (1/3) + 20)
    coef = np.array([(1 if k == 0 else 2) * ((-1j) ** k) * jv(k, x) for k in range(K + 1)])
    # trim
    nz = np.nonzero(np.abs(coef) > tol)[0]; K = nz[-1]
    phase = np.exp(-1j * c * dt)
    tmp = np.empty_like(psi)
    def Ht(v, out):  # (H - c)/a
        Hop(v, out); out -= c * v; out /= a
    T0 = psi.copy(); res = coef[0] * T0
    T1 = np.empty_like(psi); Ht(T0, T1); res += coef[1] * T1
    for k in range(2, K + 1):
        Ht(T1, tmp); tmp *= 2; tmp -= T0
        res += coef[k] * tmp
        T0, T1, tmp = T1, tmp, T0
    res *= phase
    psi[...] = res
    return K

def run_exact(L, J, alpha, times, x0=None, chunk=64, threads=1, verbose=False):
    """Exact infinite-temperature trace: evolve every spin basis state (identity columns)."""
    nb.set_num_threads(threads)
    n = 2 * L - 2
    if x0 is None: x0 = (L - 1) // 2
    NT = len(times); num = np.zeros((NT, L, L)); den = 0.0
    for nup in range(n // 2, n + 1):
        w = 1.0 if 2 * nup == n else 2.0
        states, idx = sector_basis(n, nup); D = len(states)
        def Hop(v, out):
            apply_H(v, out, states, idx, L, J, alpha, 0.0)
        emin, emax = -(4 + 3 * L * (0.25 + 0.5 * alpha) * abs(J)), (4 + 3 * L * (0.25 + 0.5 * alpha) * abs(J))
        for c0 in range(0, D, chunk):
            cols = np.arange(c0, min(D, c0 + chunk))
            psi = np.zeros((L, L, D, len(cols)), dtype=np.complex128)
            psi[x0, x0, cols, np.arange(len(cols))] = 1.0
            den += w * len(cols)
            tcur = 0.0
            for it, tt in enumerate(times):
                if tt > tcur:
                    cheb_step(Hop, psi, tt - tcur, emin, emax); tcur = tt
                num[it] += w * (np.abs(psi) ** 2).sum((2, 3))
    return num[..., None], np.array([den])

def run(L, J, alpha, R, times, x0=None, seed=0, single=False, threads=1, verbose=True):
    nb.set_num_threads(threads)
    n = 2 * L - 2
    if x0 is None: x0 = (L - 1) // 2
    dtype = np.complex64 if single else np.complex128
    rng = np.random.default_rng(seed)
    NT = len(times)
    num = np.zeros((NT, L, L, R)); den = np.zeros(R)
    nmatvec = 0
    for nup in range(n // 2, n + 1):
        w = 1.0 if 2 * nup == n else 2.0
        states, idx = sector_basis(n, nup)
        D = len(states)
        psi = np.zeros((L, L, D, R), dtype=dtype)
        g = rng.standard_normal((D, R))
        psi[x0, x0] = g
        den += w * (g ** 2).sum(0)
        def Hop(v, out):
            apply_H(v, out, states, idx, L, J, alpha, 0.0)
        if D * L * L > 50:
            emin, emax = lanczos_extremes(Hop, psi.shape, dtype)
            pad = 0.02 * (emax - emin) + 0.05
            emin -= pad; emax += pad
        else:
            emin, emax = -(4 + 3 * L * (0.25 + 0.5 * alpha) * J), (4 + 3 * L * (0.25 + 0.5 * alpha) * J)
        tcur = 0.0
        for it, tt in enumerate(times):
            if tt > tcur:
                nmatvec += cheb_step(Hop, psi, tt - tcur, emin, emax, tol=1e-7 if single else 1e-13)
                tcur = tt
            num[it] += w * (np.abs(psi) ** 2).sum(2)
        if verbose:
            print(f"  L={L} nup={nup} D={D} done, matvecs so far {nmatvec}", file=sys.stderr, flush=True)
    return num, den

def observables(num, den, dmax=3):
    """num: (NT,L,L,R), den: (R,). Returns mean P and jackknife errors for C_d, ratio_d."""
    R = len(den)
    def obs(nm, dn):
        P = nm / dn                       # (NT,L,L)
        PA = P.sum(2); PB = P.sum(1)
        L = P.shape[1]
        X, Y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
        out = {}
        Pind = PA[:, :, None] * PB[:, None, :]
        for d in range(dmax + 1):
            m = (np.abs(X - Y) <= d)
            pc = (P * m).sum((1, 2)); pi = (Pind * m).sum((1, 2))
            out[f'Pclose{d}'] = pc; out[f'Pind{d}'] = pi
            out[f'C{d}'] = pc - pi; out[f'ratio{d}'] = pc / pi
        xs = np.arange(L)
        out['msdA'] = (PA * xs).sum(1)
        out['rmsA'] = np.sqrt((PA * xs ** 2).sum(1) - out['msdA'] ** 2)
        r = X - Y
        out['rms_rel'] = np.sqrt((P * r ** 2).sum((1, 2)))
        out['edge'] = P[:, 0, :].sum(1) + P[:, -1, :].sum(1) + P[:, :, 0].sum(1) + P[:, :, -1].sum(1)
        return out
    full = obs(num.sum(3), den.sum())
    err = {}
    if R > 1:
        jk = [obs(num.sum(3) - num[..., r], den.sum() - den[r]) for r in range(R)]
        for k in full:
            arr = np.array([j[k] for j in jk])
            err[k] = np.sqrt((R - 1) / R * ((arr - arr.mean(0)) ** 2).sum(0))
    return full, err

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--L', type=int, required=True)
    ap.add_argument('--J', type=float, required=True)
    ap.add_argument('--alpha', type=float, required=True)
    ap.add_argument('--R', type=int, default=4)
    ap.add_argument('--tmax', type=float, default=40)
    ap.add_argument('--dt', type=float, default=0.25)
    ap.add_argument('--tfine', type=str, default='')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--single', action='store_true')
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--out', type=str, required=True)
    a = ap.parse_args()
    times = list(np.round(np.arange(a.dt, a.tmax + 1e-9, a.dt), 10))
    if a.tfine:
        times = sorted(set([float(x) for x in a.tfine.split(',')] + times))
    times = np.array([0.0] + times)
    t0 = time.time()
    num, den = run(a.L, a.J, a.alpha, a.R, times, seed=a.seed, single=a.single, threads=a.threads)
    np.savez_compressed(a.out, num=num, den=den, times=times, L=a.L, J=a.J, alpha=a.alpha, R=a.R, seed=a.seed)
    print(f"saved {a.out} in {time.time()-t0:.1f}s", file=sys.stderr)
