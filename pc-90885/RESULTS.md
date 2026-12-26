# PC-90885 Results Summary

**Problem:** *Is the ground-state one-electron density of every neutral Coulombic molecule strictly positive everywhere in $\mathbb{R}^3$?* (Physics Commons Issue #7724)

**Status:** **Partial progress** (5 unconditional theorems + 1 Exact Conditional Reduction Theorem).

## Proved Theorems

| Theorem | Scope | Core Result | Status |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | All neutral $N=2$ molecules (arbitrary $M \ge 1$, $\sum Z_A = 2$) | Ground state is unique spin-singlet with $\psi_0(\mathbf{r}_1,\mathbf{r}_2) > 0$ everywhere on $\mathbb{R}^6$ (Perron–Frobenius + Aizenman–Simon Harnack); hence $\rho_\Psi(\mathbf{r}) > 0$ for every $\mathbf{r} \in \mathbb{R}^3$. | **Unconditional (Complete for $N=2$)** |
| **Theorem 2** | All neutral molecules ($N \ge 2, M \ge 1$) | Exact atomic-units nuclear-density lower bound $\sum_{A=1}^M Z_A \rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N} > 0$ ($P = \|\sum_j \nabla_j \Psi\| > 0$), proved without regularization hand-waving via Newton's shell theorem. Forces $\rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N^2} > 0$ at every nucleus of any transitive-symmetry homonuclear ground state and every atom ($M=1$). | **Unconditional** |
| **Theorem 3** | All neutral molecules ($N \ge 2, M \ge 1$) | $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ is connected: $\mathcal{Z}_\Psi$ contains no hyperplane, no sphere $S(\mathbf{c},r)$ around any center $\mathbf{c} \in \mathbb{R}^3$, no closed surface, no infinite cylinder, and no open patch of any connected-complement separating real-analytic 2-manifold. Generalizes Fournais et al. (2008) Theorem 1.2 to every center $\mathbf{c} \in \mathbb{R}^3$ in every molecule. | **Unconditional** |
| **Theorem 4** | Spherically symmetric atoms, axially symmetric linear molecules, non-interacting ground states | Complete everywhere positivity for all $SO(3)$-invariant atomic ground states ($L=0$) and all Kato-class non-interacting ground-state Slater determinants ($\rho_\Psi \ge |\varphi_1|^2 > 0$); exact nodal classification for excited determinants ($2p^2$ nodal line, $2p^3$ isolated zero). | **Unconditional** |
| **Theorem 5** | Any off-nuclear zero $\mathbf{r}_0 \in \Omega = \mathbb{R}^3 \setminus \{\mathbf{R}_A\}$ ($N \ge 2, M \ge 1$) | Leading Taylor form $\rho_\Psi(\mathbf{r}_0 + \mathbf{h}) = Q_{2k}(\mathbf{h}) + O(|\mathbf{h}|^{2k+1})$ ($k \ge 1$) is a PSD sum of squares of degree-$k$ harmonic polynomials with $\frac{1}{4\pi}\int_{S^2} \Delta Q_{2k} = 2k(2k+1) \frac{1}{4\pi}\int_{S^2} Q_{2k}$. Exact Pauli kinetic potential $v_P^{(0)}(\mathbf{h}) = \frac{\Delta Q_{2k}}{4Q_{2k}} - \frac{|\nabla Q_{2k}|^2}{8Q_{2k}^2}$ yields $\frac{k(k+1)}{2|\mathbf{h}|^2}$ (isotropic) and forces $v_P \notin L^{3/2}_{\mathrm{loc}}(\mathbb{R}^3)$ for every $k=1$ zero of rank $2$ or $3$. | **Unconditional** |
| **Theorem 6** | All neutral molecules ($N \ge 3$) | **Exact Conditional Reduction Theorem:** (1) $W_\Psi \in K_3^{\mathrm{loc}}(\mathbb{R}^3)$ (e.g. $v_P + E_{\mathrm{cond}} \in L^{3/2+\varepsilon}_{\mathrm{loc}}$) implies $\rho_\Psi > 0$ everywhere; (2) any counterexample to PC-90885 must have $N \ge 3$ and lie in Regime I (single nuclear zero in a heteronuclear molecule) or Regime II (non-separating off-nuclear zero with harmonic SOS leading form and $v_P \notin L^{3/2}_{\mathrm{loc}}$ for rank-2/3 $k=1$ zeros). | **Exact Conditional Reduction** |

## Exact Rational Verification

- Script: `verify_certificate.py` (pure Python 3 stdlib `int`/`fractions.Fraction`, zero floating-point arithmetic, fail-closed on `-O` with exit code `2`).
- Result: **20/20 positive certificates** (`P01`–`P20`) and **14/14 adversarial negative controls** (`N01`–`N14`) passed (**34/34 total, 100%**).
- Exact rational benchmarks certified: Hydrogenic $1s$ margin ratio `3/1`, He-like $1s^2$ (`32` vs `32/3`), Be-like $1s^2 2s^2$ ratio `108/25`, Ne-like $1s^2 2s^2 2p^6$ exact total-momentum squared $P^2 = 670000/2187$ (including exact hypervirial exchange correction $\langle 1s|\partial_x|2p_x\rangle^2 = 512 Z^2 / 6561$), solid spherical harmonic Gram matrices for $\mathcal{H}_1, \mathcal{H}_2$, isotropic centrifugal barrier $\frac{k(k+1)}{2r^2}$ for $k=1..5$, and sharp $L^{3/2}$ integrability thresholds.
