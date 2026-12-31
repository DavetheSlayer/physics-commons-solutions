#!/usr/bin/env python3
"""alpha = 0 (Ising) limit on LONG ladders, exactly per spin configuration.
At alpha=0 the squeezed spin configuration sigma is conserved, so for each sigma the two holes are a
single particle on the L x L grid (xA, xB) with potential E_sigma(xA, xB) (leg bonds missing across
each hole, rung bonds between squeezed spins). The infinite-temperature average is the uniform average
over sigma, done here by Monte Carlo over independent uniformly random sigma (unbiased; error bars from
the sample spread). Same observables as ladder.py. Cross-checked against ladder.py at small L."""
import numpy as np, argparse, sys
sys.path.insert(0, '.')

def potential(L, J, s):
    # s: array of 2L-2 spins +-1 in squeezed order (leg A first)
    a = s[:L - 1]; b = s[L - 1:]
    legA = np.array([J / 4 * (np.dot(a[:-1], a[1:]) - (a[xA - 1] * a[xA] if 0 < xA < L - 1 else 0.0)) for xA in range(L)])
    legB = np.array([J / 4 * (np.dot(b[:-1], b[1:]) - (b[xB - 1] * b[xB] if 0 < xB < L - 1 else 0.0)) for xB in range(L)])
    E = legA[:, None] + legB[None, :]
    i = np.arange(L)
    for xA in range(L):
        kA = np.where(i < xA, i, i - 1)
        for xB in range(L):
            kB = np.where(i < xB, i, i - 1)
            m = (i != xA) & (i != xB)
            E[xA, xB] += J / 4 * np.sum(a[kA[m]] * b[kB[m]])
    return E

def hop(L):
    T = np.zeros((L, L))
    for x in range(L - 1): T[x, x + 1] = T[x + 1, x] = -1.0
    I = np.eye(L)
    return np.kron(T, I) + np.kron(I, T)

def run(L, J, times, nsamp, seed, x0=None):
    rng = np.random.default_rng(seed)
    if x0 is None: x0 = (L - 1) // 2
    H0 = hop(L); P = np.zeros((nsamp, len(times), L, L))
    e0 = x0 * L + x0
    for k in range(nsamp):
        s = rng.choice([-1.0, 1.0], size=2 * L - 2)
        H = H0 + np.diag(potential(L, J, s).ravel())
        w, V = np.linalg.eigh(H)
        c = V[e0, :]
        for it, t in enumerate(times):
            amp = V @ (np.exp(-1j * w * t) * c)
            P[k, it] = (np.abs(amp) ** 2).reshape(L, L)
    return P

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--L', type=int); ap.add_argument('--J', type=float)
    ap.add_argument('--n', type=int, default=200); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out')
    a = ap.parse_args()
    times = np.array([0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200])
    P = run(a.L, a.J, times, a.n, a.seed)
    # store as ladder.py-compatible num/den with R groups of samples
    R = 8; g = np.array_split(np.arange(a.n), R)
    num = np.stack([P[gi].sum(0) for gi in g], axis=-1); den = np.array([len(gi) for gi in g], float)
    np.savez_compressed(a.out, num=num, den=den, times=times, L=a.L, J=a.J, alpha=0.0, R=R, seed=a.seed)
