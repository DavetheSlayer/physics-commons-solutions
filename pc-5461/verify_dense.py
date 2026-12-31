#!/usr/bin/env python3
"""Independent check: build the two-hole t-J ladder Hamiltonian in the ORIGINAL site basis
(each of the 2L sites is hole/up/down, one hole per leg), compute the infinite-temperature
P(xA,xB,t) by exact dense evolution, and compare with ladder.py's squeezed-space matrix-free code."""
import numpy as np, itertools, sys
from scipy.linalg import expm
sys.path.insert(0, '.')
import ladder

def full_H(L, J, alpha):
    # site labels: leg A sites 0..L-1, leg B sites L..2L-1; value 0=hole, 1=up(+1/2), 2=down
    states = []
    for xA in range(L):
        for xB in range(L):
            for spins in itertools.product((1, 2), repeat=2 * L - 2):
                s = []; it = iter(spins)
                for i in range(L): s.append(0 if i == xA else next(it))
                for i in range(L): s.append(0 if i == xB else next(it))
                states.append(tuple(s))
    index = {s: k for k, s in enumerate(states)}
    N = len(states); H = np.zeros((N, N))
    bonds = [(i, i + 1) for i in range(L - 1)] + [(L + i, L + i + 1) for i in range(L - 1)] + [(i, L + i) for i in range(L)]
    legbonds = bonds[:2 * (L - 1)]
    sz = {1: 0.5, 2: -0.5}
    for k, s in enumerate(states):
        for (i, j) in bonds:
            if s[i] and s[j]:
                H[k, k] += J * sz[s[i]] * sz[s[j]]
                if s[i] != s[j]:
                    s2 = list(s); s2[i], s2[j] = s[j], s[i]
                    H[index[tuple(s2)], k] += 0.5 * alpha * J
        for (i, j) in legbonds:       # hopping: hole and electron exchange along a leg
            if (s[i] == 0) != (s[j] == 0):
                s2 = list(s); s2[i], s2[j] = s[j], s[i]
                # fermion sign: adjacent sites in leg-major ordering -> no sign
                H[index[tuple(s2)], k] += -1.0
    return H, states

def P_full(L, J, alpha, times):
    H, states = full_H(L, J, alpha)
    x0 = (L - 1) // 2
    init = [k for k, s in enumerate(states) if s[x0] == 0 and s[L + x0] == 0]
    out = []
    pos = np.array([(s.index(0), s[L:].index(0)) for s in states])
    for t in times:
        U = expm(-1j * H * t)
        A = np.abs(U[:, init]) ** 2       # columns = initial spin states
        prob = A.sum(1) / len(init)
        P = np.zeros((L, L)); np.add.at(P, (pos[:, 0], pos[:, 1]), prob)
        out.append(P)
    return np.array(out), H

if __name__ == '__main__':
    worst = 0
    for (L, J, alpha) in [(3, 1.3, 0.7), (4, 1.3, 0.7), (4, 2.0, 0.0), (4, 0.6, 1.9)]:
        times = np.array([0.0, 0.3, 1.1, 2.7])
        Pf, H = P_full(L, J, alpha, times)
        assert np.allclose(H, H.T)
        num, den = ladder.run_exact(L, J, alpha, times)
        Ps = num[..., 0] / den[0]
        diff = np.abs(Pf - Ps).max(); worst = max(worst, diff)
        print(f"L={L} J={J} alpha={alpha}: max|P_full - P_squeezed| = {diff:.2e}; dim={H.shape[0]}")
    print("PASS" if worst < 1e-10 else "FAIL", worst)
