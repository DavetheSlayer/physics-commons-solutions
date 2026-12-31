"""Dynamical typicality: infinite-temperature (zero-mag sector) autocorrelations of the longest
energy wave B (k=2pi/L) and the longest spin wave S_k = sum_j e^{ikj} S^z_j, per field sample.
A(t) = Re<r|B^dag(t) B|r> / <r|B^dag B|r>, r random complex in the sector."""
import argparse, time
import numpy as np, scipy.sparse as sp, scipy.linalg as sla
from common import basis, hamiltonian, energy_wave

def lanczos_step(H, v, dt, m=40, tol=1e-12):
    n = np.linalg.norm(v); V = [v / n]; a = []; bta = []
    w = None
    for j in range(m):
        w = H @ V[j]
        if j > 0: w = w - bta[-1] * V[j-1]
        aj = np.vdot(V[j], w).real; a.append(aj); w = w - aj * V[j]
        # full reorth (cheap for m<=40? memory m*D) -> partial: reorth against last two only
        bj = np.linalg.norm(w)
        T = np.diag(a) + np.diag(bta, 1) + np.diag(bta, -1)
        ev, U = np.linalg.eigh(T)
        c = U @ (np.exp(-1j * ev * dt) * U[0].conj())
        if abs(c[-1]) * bj < tol or bj < 1e-14 or j == m - 1:
            out = sum(c[k] * V[k] for k in range(len(V)))
            return n * out, j + 1, abs(c[-1]) * bj
        bta.append(bj); V.append(w / bj)

ap = argparse.ArgumentParser()
ap.add_argument('--L', type=int); ap.add_argument('--W', type=float, default=0.5)
ap.add_argument('--n', type=int); ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--J2', type=float, default=0.0)
ap.add_argument('--dt', type=float, default=0.25); ap.add_argument('--tmax', type=float, default=60)
ap.add_argument('--out')
a = ap.parse_args(); L = a.L
rng = np.random.default_rng(a.seed)
b = basis(L); D = len(b)
nt = int(round(a.tmax / a.dt)); times = a.dt * np.arange(nt + 1)
k = 2 * np.pi / L
AE, AS, hs, errs = [], [], [], []
t0 = time.time()
for r in range(a.n):
    h = rng.uniform(-a.W, a.W, L)
    H, z = hamiltonian(L, h, b, a.J2)
    H = H.astype(np.complex128)
    B = energy_wave(L, h, b, z)
    Sdiag = (0.5 * z) @ np.exp(1j * k * np.arange(L))
    v = rng.normal(size=D) + 1j * rng.normal(size=D); v /= np.linalg.norm(v)
    psi = [v, B @ v, Sdiag * v]
    # subtract mean <B> part: <B^dag(t)B> - |<B>|^2 (tiny); keep simple and record
    cE = np.zeros(nt + 1, complex); cS = np.zeros(nt + 1, complex)
    def meas(i):
        cE[i] = np.vdot(B @ psi[0], psi[1]); cS[i] = np.vdot(Sdiag * psi[0], psi[2])
    meas(0); emax = 0
    for i in range(1, nt + 1):
        for q in range(3):
            psi[q], _, e = lanczos_step(H, psi[q], a.dt); emax = max(emax, e)
        meas(i)
    AE.append((cE / cE[0]).real); AS.append((cS / cS[0]).real); hs.append(h); errs.append(emax)
    np.savez(a.out, times=times, L=L, W=a.W, J2=a.J2, AE=np.array(AE), AS=np.array(AS), h=np.array(hs), err=np.array(errs))
    print(f'L={L} r={r+1}/{a.n} t={time.time()-t0:.0f}s err={emax:.1e}', flush=True)
