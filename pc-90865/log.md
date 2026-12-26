# Research Log — PC-90865 (RMPR 4.0.0-alpha.5)

## Startup & Runtime Binding
- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Project Directory:** `/workspace/yang-mills/rmpr4/pc90865/`
- **RMPR Runtime:** `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Problem Statement:** `/workspace/yang-mills/rmpr4/pc-90865_problem.md` (Physics Commons Issue `#7210`, `PC-90865`).

## Literature Inspection
Opened and inspected primary arXiv abstract pages via HTTP for:
- `arXiv:1502.03446` — D. T. Son (2015), *Is the Composite Fermion a Dirac Particle?*
- `arXiv:1603.03754` — P. T. Zucker & D. E. Feldman (2016), *Particle-hole symmetry without particle-hole symmetry in the quantum Hall effect at $\nu = 5/2$*
- `arXiv:0807.0638` — M. R. Peterson, K. Park, & S. Das Sarma (2008), *Spontaneous Particle-Hole Symmetry Breaking in the $\nu = 5/2$ Fractional Quantum Hall Effect*
- `arXiv:1811.02646` — W. Hutzel et al. (2019), *A Particle-Hole-Symmetric Model for a Paired Fractional Quantum Hall State in a Half-filled Landau Level*
- `arXiv:2003.14227` — C. Sun, K. K. W. Ma, & D. E. Feldman (2020), *PH-Pfaffian order in a translationally and rotationally invariant system*
- `arXiv:2108.01676` — K. Pakrouski (2021), *Approximate two-body generating Hamiltonian for the PH-Pfaffian wavefunction*
- `arXiv:1804.01107` — R. V. Mishmash, D. F. Mross, J. Alicea, & O. I. Motrunich (2018), *Numerical exploration of trial wave functions for the particle-hole-symmetric Pfaffian*
- `arXiv:2008.01087` — M. Yutushui & D. F. Mross (2020), *Large-scale simulations of particle-hole-symmetric Pfaffian trial wavefunctions*
- `arXiv:2103.12026` — E. H. Rezayi, K. Pakrouski, & F. D. M. Haldane (2021), *Energetics of the PH-Pfaffian state and the 5/2-fractional quantum Hall effect*
- `arXiv:1612.04736` — M. V. Milovanović (2017), *Paired states in half-filled Landau levels*
- `arXiv:2210.04925` — L. Herviou & F. Mila (2023), *Possible restoration of particle-hole symmetry in the 5/2 Quantized Hall State at small magnetic field*
- `arXiv:1306.3250` — X. Chen, L. Fidkowski, & A. Vishwanath (2014), *Symmetry Enforced Non-Abelian Topological Order at the Surface of a Topological Insulator*
- `arXiv:2408.08354` — M. Yutushui & D. F. Mross (2025), *Phase diagram of compressible and paired states in the quarter-filled Landau level*

## Derivation & Discovery Trajectory
1. **Symmetry group and character analysis:** Derived the exact commutation/anticommutation relations for $\langle T_1, T_2, \mathcal{I}, R, \Theta \rangle$ on $\mathcal{H}_{N_e}$ ($N = 2N_e$, even $N_e$). Discovered the exact phase $R\Theta = (-1)^{N_e/2} i\,\Theta R$ from Schur's DFT determinant $\det(F_{4m}) = (-1)^m i$, which implies $\mathcal{I}\Theta = -\Theta\mathcal{I}$. Derived the closed-form trace $\mathrm{Tr}_{\mathcal{H}_{N_e}}(T_1^{2r} T_2^{2s}) = (-1)^d \binom{2d}{d}$ ($d = \gcd(r,s,N_e)$) and the Möbius/Jordan-totient sector dimension formula. Proved exact multiplicity divisibility ($4\mathbb{Z}$ in $\Gamma$ via $K_2 = T_2\Theta$ with $K_2^2 = -I$; $2\mathbb{Z}$ in $M$; $4\mathbb{Z}$ in $X \oplus Y$ via $R$; $8\mathbb{Z}$ in non-TRIM), unconditionally excluding odd $D$ (especially $D=1$).
2. **Condition (S) operator-norm equivalence & Automatic-(S) theorem:** Rewrote Condition (S) as $\|P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}}\|_{\mathrm{op}} \to 0$ for Hermitian $\Theta$-odd $B_X = \frac{i^{k-1}}{2}(X - (-1)^k X^\dagger)$. Proved that on any gapped ground-state multiplet supported in $X, Y, M$ with multiplicity $\le 2$ per sector ($D \in \{2, 4, 6}$, including $D = 6$ PH-Pfaffian), diagonal matrix elements of $B_X$ vanish identically at every finite $N_e$ and off-diagonal matrix elements decay exponentially as $O(N_e^k e^{-\pi N_e / (16 k^2)})$, making (S) completely automatic.
3. **Discrete symplectic Fierz identity & even-pseudopotential collapse:** Numerical testing of $L_0$ and $L_2$ on $N_e = 2, 4$ showed machine-zero spectral spread even at finite $N$. Identified and proved the 3-line exact torus Fierz identity $\widehat{A}(m',n') = -A(m',n')$, which via 2D Poisson summation and Laguerre-Gaussian self-duality proves exact scalar collapse $H_{N_e}(4\pi L_{2r}) = c_{2r}(N_e) I$ at every finite $N_e$.
4. **Exact odd-body collapse for Milestone 2:** Investigated $p = 3$ interactions in Milestone 2; caught and resolved the subtle mirror-odd (chiral $SO(2)$-invariant) case by proving that normal-ordered $:\rho(q_1)\cdots\rho(q_p):$ is totally permutation-symmetric and $\Theta$-odd for every odd $p = 2r + 1$ (since $(-1)^{p^2} = -1$). Averaging $H_p = \frac{1}{4}(H_p + H_p^\dagger + \Theta H_p \Theta^{-1} + \Theta H_p^\dagger \Theta^{-1})$ kills the normal-ordered $p$-body part identically for all odd $p$, completely reducing Milestone 2 at $k = 3$ to pure two-body (and explaining Milestone 1's $V_1 = 1, V_3 = 1/3$ reduction).
5. **Exact $N_e = 2$ closed-form spectrum and pure-rational verification:** Derived exact $D_4$-orbit eigenvalues on $N_e = 2$ ($\dim 6$) and built `verify_certificate.py` over exact $\mathbb{Q}$ and $\mathbb{Q}(\zeta_{16})$ (zero floats, zero `math` imports). Initial run caught two genuine field-extension subtleties (real algebraic $\sqrt{2} \in \mathbb{Q}(\zeta_{16})$ in P9 and irrational $\sin(\pi/8)$ in P10 for $q_1 \times q_2 = 1$), both cleanly resolved using exact `Cyc16` arithmetic and $q_1 \times q_2 = 4$ ($\sin(\pi/2) = 1 \in \mathbb{Q}$). Final run passed **14/14 positive checks** and **12/12 negative controls** in `2343.03 ms`, with `-O` exiting code `2`.
