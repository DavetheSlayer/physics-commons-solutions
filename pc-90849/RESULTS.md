# PC-90849 Results Summary

**Problem:** PC-90849 (OpenRSI Physics Commons Issue #7038) — *Does superconductivity always hide the quantum critical point of a metal? Prove or disprove pair long-range order in the ground state of a sign-problem-free electron-Ising model at every transverse field.*

**Status:** Rigorous unconditional partial progress (5 unconditional theorems) + 1 exact conditional reduction theorem + pure-rational verification certificate (`16/16` positive checks, `12/12` negative controls, `0.1170s`, `ALL_CHECKS_PASSED`, `-O` exit code `2`).

## Unconditional Theorems Proved (`proof.md`)

1. **Theorem 1 (Spin-Reflection Positivity, $\mathfrak{so}(L^2/2, L^2/2)$ Irreducibility, Unique Spin-Singlet Ground State Away from Half-Filling, and Non-Negative Pair Correlations):**
   - Proves the exact polar-factor trace inequality $|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A||B|)\mathrm{Tr}(|A^\dagger||B^\dagger|)} \le \frac{1}{2}(\mathrm{Tr}(|A||B|) + \mathrm{Tr}(|A^\dagger||B^\dagger|))$ and $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$. 
   - Proves $\mathrm{Lie}\{S_b : b \in B_L\} = \mathfrak{so}(L^2/2, L^2/2)$ on $\Lambda_L$ ($L \ge 4$ even), which acts irreducibly on $\bigwedge^k \mathbb{C}^{L^2}$ for all $k \ne L^2/2$ and splits via the Hodge star $\star_\Sigma$ at half-filling $k = L^2/2$.
   - Deduces that for every $t > 0$, $\alpha \ne 0$, $h > 0$, and every even $N = 2k \ne L^2$, the ground state of $H_L$ is **strictly unique**, is a **global spin singlet** ($S_{\mathrm{tot}} = 0$), and satisfies $W(\boldsymbol{\tau}) \succ 0$ for all $\boldsymbol{\tau} \in \{\pm 1\}^{B_L}$.
   - Establishes exact sign-problem-free positivity, on-site pair dominance over all finite-range opposite-spin pair operators, and exact particle-hole duality $S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu)$.

2. **Theorem 2 (Exact Boundary Limits: $h = 0$ Vanishing and $h \to \infty$ Schrieffer-Wolff Attractive Pair-Hopping):**
   - Proves $0 \le S_L(t, \alpha, 0, \mu) = \langle N_\uparrow \rangle_L / L^4 \le L^{-2} \to 0$ unconditionally for every $L \ge 4$ even, $t > 0$, $\alpha, \mu \in \mathbb{R}$.
   - Proves the exact bond operator identity $K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$.
   - Derives the exact second-order Schrieffer-Wolff effective Hamiltonian $H_{\mathrm{eff}}^{(2)}$ at large $h$, exhibiting exact attractive pair-hopping $-\frac{t^2\alpha^2}{h}(\Delta_x^\dagger\Delta_y + \Delta_y^\dagger\Delta_x)$ and antiferromagnetic singlet exchange $+\frac{2t^2\alpha^2}{h}\mathbf{S}_x\cdot\mathbf{S}_y$.

3. **Theorem 3 (Exact Double-Commutator Sum Rule, Quantitative Task $\implies$ Milestone 1 Bound, and Yang Pseudospin Upper Bound):**
   - Computes $[P, [H_L, P^\dagger]] = 2t \sum_b (1 + \alpha \tau_b^z) K_b - 2\mu(L^2 - N)$ with norm $\le (8t(1+|\alpha|) + 2|\mu|) L^2$.
   - Proves $\chi_L \ge (S_L L^2 + 1 - \bar n_L)^2 / (8t(1+|\alpha|) + 2|\mu|)$, giving an explicit constant for Task $\implies$ Milestone 1.
   - Proves the exact $SU(2)$ pseudospin upper bound $S_L \le \frac{\langle N(2L^2 - N + 2)\rangle_L}{4L^4}$ and $S \le 1/4$.

4. **Theorem 4 (Exact Jensen-Propagator Bound, Quantitative Quasiparticle Exclusion, and Cold-Spot Convergence):**
   - Proves $\chi_L(\beta) \ge \sum_x \int_0^\beta G_L(x,\tau)^2 d\tau = \frac{1}{\beta L^2}\sum_{k,n} |\hat G_L(k, i\omega_n)|^2$.
   - Proves quantitatively that any smooth quasiparticle Fermi arc forces logarithmic divergence, so $\sup_L \chi_L < \infty$ excludes quasiparticles on every Fermi arc.
   - Proves by elementary rational calculus that the one-loop Ising-nematic cold-spot bubble is bounded by $16 c_\Sigma^{-3/4} \Lambda^{1/4} < \infty$.

5. **Theorem 5 (Nambu-Banks-Casher Determinant Identity and Pure-Rational Finite-Cluster Certificates):**
   - Proves $\det\begin{pmatrix} M & j I \\ -j I & M^T \end{pmatrix} = \det(M M^T + j^2 I) = \prod_i (\sigma_i(M)^2 + j^2) > 0$.
   - Certifies purely over $\mathbb{Q}$ on the full $36 \times 36$ Hilbert space of the $3$-site L-shaped vertex cluster at $(t, \alpha, h) = (1, 1/2, 1)$: unique ground state $E_0 \in (-5.36003, -5.36002]$, spectral gap $> 0.86$, strict positive definiteness $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$ for all four $\boldsymbol{\tau}$, and strict pairing enhancement $S_3(1, 1/2, 1) > 0.115016 > 1/9 = S_3(1, 1/2, 0)$.

## Conditional Reduction (`proof.md`, Section 7)

- **Theorem 6** reduces the Full Task ($S > 0$) and Milestone 1 ($\chi_L \to \infty$) to a uniform positive lower bound **(H-BC)** on the near-zero singular-value density of $M_\phi = \partial_\tau + h_1(\boldsymbol{\tau}(\tau))$, and reduces Milestone 2 ($h > h_1$) to proving weak-coupling 2D ODLRO away from half-filling for $H_{\mathrm{eff}}^{(2)}$ with uniform remainder control.

## Verification

- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Verdict: `16/16` positive checks passed, `12/12` negative controls passed in `0.1170s`, ending with `ALL_CHECKS_PASSED`.
- Guard check: `python3 -O -I -B verify_certificate.py` exits with code `2`.
