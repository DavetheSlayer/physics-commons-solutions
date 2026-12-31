import numpy as np
import scipy.sparse as sp

def basis(L):
    s = np.arange(2**L, dtype=np.int64)
    pc = np.zeros_like(s)
    t = s.copy()
    for _ in range(L):
        pc += t & 1; t >>= 1
    b = s[pc == L//2]
    return b

def zconf(b, L):
    # Z_j = +1 if bit j set else -1 ; shape (D, L) int8
    return (((b[:, None] >> np.arange(L)[None, :]) & 1) * 2 - 1).astype(np.int8)

def hamiltonian(L, h, b, J2=0.0):
    """H = sum_j S_j.S_{j+1} + J2 sum_j S_j.S_{j+2} + sum_j h_j S^z_j, periodic, zero-mag sector. Returns csr (real)."""
    D = len(b)
    z = zconf(b, L).astype(np.float64)
    diag = 0.5 * (z @ h)
    rows = [np.arange(D)]; cols = [np.arange(D)]; vals = []
    nbrs = [(1, 1.0)] + ([(2, J2)] if J2 != 0 else [])
    for (r, J) in nbrs:
        for j in range(L):
            k = (j + r) % L
            diag = diag + 0.25 * J * z[:, j] * z[:, k]
            m = (1 << j) | (1 << k)
            diff = ((b >> j) & 1) != ((b >> k) & 1)
            src = np.nonzero(diff)[0]
            tgt = np.searchsorted(b, b[src] ^ m)
            rows.append(src); cols.append(tgt); vals.append(np.full(len(src), 0.5 * J))
    vals = [diag] + vals
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    H.sum_duplicates()
    return H, z

def energy_wave(L, h, b, z):
    """B = sum_i e^{iki} h_i S^z_i + sum_i e^{ik(i+1/2)} S_i.S_{i+1}, k=2pi/L. Sparse complex."""
    D = len(b); k = 2*np.pi/L
    diag = (0.5 * z) @ (np.exp(1j*k*np.arange(L)) * h)
    rows = [np.arange(D)]; cols = [np.arange(D)]; vals = []
    for j in range(L):
        jj = (j+1) % L
        ph = np.exp(1j*k*(j+0.5))
        diag = diag + ph * 0.25 * z[:, j] * z[:, jj]
        m = (1 << j) | (1 << jj)
        diff = ((b >> j) & 1) != ((b >> jj) & 1)
        src = np.nonzero(diff)[0]
        tgt = np.searchsorted(b, b[src] ^ m)
        rows.append(src); cols.append(tgt); vals.append(np.full(len(src), 0.5*ph))
    vals = [diag] + vals
    B = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    B.sum_duplicates()
    return B
