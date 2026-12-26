# PC-90840 Results Summary

**Problem:** Physics Commons **PC-90840** (Issue #6364) — *The U(1) Dirac spin liquid at large N: prove that a two-dimensional compact U(1) lattice gauge theory with many fermion flavours has a ground-state phase with algebraic spin and bond correlations*.

**Status:** Rigorous **Partial progress** (5 unconditional theorems + 1 Exact Conditional Reduction Theorem). Neither the Milestone nor the full Task is claimed as solved.

## Main Theorems Established (`proof.md`)

1. **Theorem 1 (Exact $SU(N)$ Casimir–Gauss Identity, Gauge-Invariant Fierz Kinetic–Bond Identity, and Sharp Universal Bounds):**
   - Exact physical-space Casimir–Gauss identity: $C_L(0) = \frac{N+1}{4N} - \frac{N+1}{N^3}\langle(\operatorname{div} E(0))^2\rangle_L \in [0, \frac{N+1}{4N}]$, plus exact total-Casimir sum rule $\sum_{x \in \Lambda_L} C_L(x) = \frac{1}{N^2 L^2}\langle C_2^{\rm tot}\rangle_L \ge 0$.
   - Exact gauge-invariant Fierz kinetic–bond identity: $D_j(r) = \frac{1}{2N^2}(n_r + n_{r+e_j}) - \frac{1}{N^3} n_r n_{r+e_j} - \frac{1}{2N^2}(K_\ell K_\ell^* + K_\ell^* K_\ell)$.
   - Sharp two-sided operator bounds $-\frac{N+1}{4N} I \le D_j(r) \le \frac{1}{4N} I$ on the full Fock space (both endpoints attained by exact singlet-dimer and aligned half-filled witnesses), and universal bounds $|C_L(x)| \le \frac{N+1}{4N}$, $|B_{L,jk}(x)| \le (\frac{N+1}{4N})^2$.

2. **Theorem 2 (Exact Euclidean Sign-Freeness with Gauss Law and Universal Bipartite Antiferromagnetic Sign Law):**
   - In the Trotterized Euclidean representation of $\operatorname{Tr}_{\mathcal{H}_L^{\rm phys}}(e^{-\beta H_L})$, the Gauss-law projector $P_{\rm phys}$ induces a pure-gauge shift $(dA_0)_\ell$ in the strictly positive compact $U(1)$ heat kernel $K_{\Delta\tau JN/8} > 0$, while the bipartite anti-unitary symmetry $\epsilon U_{\rm tot}^T \epsilon = \overline{U_{\rm tot}}^{-1}$ forces the single-flavour fermion weight $\mathcal{D}(\theta, A_0) = e^{\frac{i}{2}\sum_r A_0(r)}\det(I + U_{\rm tot})$ to be **strictly real** for every $(\theta, A_0)$. Thus $[\mathcal{D}]^N \ge 0$ for every even $N \ge 2$ (sign-problem-free even with exact $Q_r = 0$).
   - The equal-time single-flavour Green's function obeys $\epsilon G^T \epsilon = I - \overline{G}$ (hence $\operatorname{Re} G_{rr} = \frac{1}{2}$ and $-G_{0,x} G_{x,0} = (-1)^{x_1+x_2}|G_{0,x}|^2$), proving the exact universal bipartite antiferromagnetic sign law $(-1)^{x_1+x_2} C_L(x) \ge 0$ for every $x \in \Lambda_L$, even $L \ge 4$, even $N \ge 2$, and $J > 0$.

3. **Theorem 3 (Exact Quantum-Fluctuation Energy Lower Bound, Hellmann–Feynman Concavity, and Flux-Fluctuation Bounds):**
   - Exact plaquette circulation sum-of-squares identity $\frac{1}{2}\sum_\ell E_\ell^2 - \sum_p P_p^2 = \frac{1}{16}\sum_p \sum_{\{\ell,\ell'\}\subset \partial p}(s_{p,\ell} E_\ell - s_{p,\ell'} E_{\ell'})^2 \ge 0$ with $[\Theta_p, P_p] = i$.
   - Combining Lieb's $\pi$-flux theorem with the circle Heisenberg–Robertson inequality gives $e_L(N, J) \ge e_{\pi,L} - \frac{1}{2} + \Delta_{\rm q}(J)$ with closed-form algebraic bound $\Delta_{\rm q}(J) \ge \max(\frac{\sqrt{J}}{4} - \frac{J}{16}, \frac{1}{2} - \frac{1}{J}) > 0$ for all $J > 0$.
   - Concavity and $e_L(N, J) \le 0$ yield $\langle E_\ell^2\rangle_L \le \frac{4}{J}(\frac{1}{2} - e_{\pi,L})$ and strict magnetic flux fluctuation $\langle 1 + \cos\Theta_p\rangle_L > 0$.

4. **Theorem 4 (Exact Strong-Coupling $1/J$ Reduction to the $SU(N)$ Antiferromagnetic Heisenberg Model):**
   - Exact ground subspace $\mathcal{H}_0 = \{E_\ell = 0, n_r = N/2\}$ of $H_0 = H_E$ with spectral gap $\Delta_0 = \frac{JN}{8}$, $P_0 V P_0 = 0$, and exact second-order Schrieffer–Wolff Hamiltonian $H_{\rm eff}^{(2)} = \frac{16 N}{J}\sum_\ell D_\ell - (\frac{8}{J} + \frac{N}{4J}) L^2 P_0$ (including both the fermionic hopping and magnetic plaquette second-order contributions).
   - Exact energy bracket on $\mathcal{H}_0$: $-\frac{1}{J}(\frac{33}{4} + \frac{16}{N}) \le \frac{E_0(H_{\rm eff}^{(2)})}{N L^2} \le -\frac{1}{J}(\frac{9}{4} + \frac{10}{N})$ (Anderson lower bound vs. columnar $SU(N)$-singlet VBS upper bound).

5. **Theorem 5 (Exact Static $J = 0$ $\pi$-Flux Dirac Spin Liquid Baseline):**
   - Exact Landau-gauge $\pi$-flux Green's function $G_\pi(x)$ with exact sublattice-zero law ($G_\pi(x) = 0$ for $x_1 + x_2$ even, $x \neq 0$) and rigorous $O(|x|^{-4})$ remainder asymptotic $G_\pi(x) = (-1)^{(x_1-1)/2 + x_2/2}\frac{x_1}{\pi |x|^3} + O(|x|^{-4})$ ($x_1$ odd, $x_2$ even).
   - Exact algebraic decay with exponent $4$ for both $C_\infty^{(0)}(x) = -(1 - N^{-2})|G_\pi(x)|^2$ (satisfying both Conditions 1 and 2 via the axis witness $x = (2\lfloor R/2\rfloor + 1, 0)$) and $B_{\infty,jk}^{(0)}(x)$ (via exact Wick decomposition with linear density cancellation).

6. **Theorem 6 (Exact Conditional Reduction Theorem):**
   - Using the sign-free Euclidean measure $\mu_{L,\beta}^{(N,J)}$ of Theorem 2 and the law of total covariance $B_{L,jk}(x) = \mathbb{E}[B_{jk}(x;\theta,A_0)] + \operatorname{Cov}(\overline{D}_j(0), \overline{D}_k(x))$, reduces the PC-90840 Milestone and full Task to three explicit uniform-in-$L$ Euclidean moment bounds: **(H1)** 2nd/4th-moment upper bounds on $|G_{0,x}|$, **(H2)** box-maximum lower bound on $\mathbb{E}[|G_{0,x}|^2]$, and **(H3)** decay of the inter-background gauge-field bond covariance $\operatorname{Cov}(\overline{D}_j(0), \overline{D}_k(x))$.

## Exact Rational Verification (`verify_certificate.py` / `check_output.txt`)

- Command: `python3 -I -B verify_certificate.py`
- Pure Python 3 standard library only (`fractions.Fraction`, exact $\mathbb{Q}[i]$ and $\mathbb{Q}[\sqrt{2}]$ arithmetic); zero floating-point arithmetic in any pass/fail check.
- Positive certificates: **16/16 passed** (`P01`–`P16`).
- Adversarial negative controls: **12/12 passed** (`N01`–`N12`).
- Total runtime: **16.258s** (`ALL_CHECKS_PASSED`, exit code `0`).
- `-O` guard verified: `python3 -O -I -B verify_certificate.py` exits with code `2`.
