# Results Summary — PC-90877 (Resistively Shunted Josephson Junction)

## Problem Status
- **Main Task (P)** ($\alpha < 1 \Rightarrow \mu_- = 1$, $\alpha > 1 \Rightarrow \mu_+ = 0$ for all $E_J, E_C > 0$): **OPEN**
- **Milestone 1** ($\exists \alpha_1 \in (1/2, 1)$ with $\mu_- = 1$ uniformly in $E_J/E_C$): **OPEN**
- **Milestone 2** ($\exists \alpha_2 \in (1, 2)$ with $\mu_+ = 0$ uniformly in $E_J/E_C$): **OPEN**
- **Beyond (a)** (critical line at $\alpha = 1$): **OPEN** (second-order coefficient $\pi^4 e^{-2\gamma_E}\gamma^2$ of $\Sigma^{(2)}/K$ computed; the weak-coupling slope $\mu(1,\gamma) = 1 - \pi^4 e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$ is **formal second-order perturbation theory, not proved**, and agrees with Paris et al. [8, Eqs. (17)-(18)] after converting $E_C = 4E_C^{[8]}$; self-dual discrete chain value $\mu = 1/2$ proved for the discrete Gaussian witness)
- **Beyond (b)** (finite bath cutoff $\omega_c < \infty$): **PARTIALLY RESOLVED / REDUCED** (unconditional insulator persistence $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for all $\omega_c \in (0, \infty)$ and exact same-$\alpha$ sandwich for $\omega_c > \alpha E_C / \pi$; full unconditional resolution of (P) at finite $\omega_c$ remains **OPEN**)

## Revision 2 (2026-12-28)
Answering the maintainer review on issue #7988 (details in `REVISIONS.md`):
1. Theorem 4(1), IR-relevant case: restricted to $1 < \alpha < 2$. For $\alpha \ge 2$ the zero-temperature second-order self-energy $\Sigma^{(2)}(\omega)$ is infinite (the integral of $(1-\cos s)s^{-2/\alpha}$ diverges at infinity), so no finite $c_\alpha$ exists; at finite $\beta$ the second-order coefficient is finite and grows without bound as $\beta \to \infty$.
2. The expansion $\mu(1,\gamma) = 1 - \pi^4 e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$ is now labelled formal second-order perturbation theory (no remainder bound uniform in $\beta$, $\omega$ is proved), and arXiv:2407.01699, Eqs. (17)-(18), is cited.

## Revision 3 (2026-12-28)
Answering the second maintainer review on issue #7988 (details in `REVISIONS.md`):
1. Theorem 1(3): the $\alpha/(2\pi^2\tau^2)$ current-current tail is no longer said to be forced by $\mu_+ = 0$. It is now a conditional criterion with explicit hypotheses (existence of the zero-temperature current correlation, an $A/\tau^2$ tail, and a uniform integrable bound that justifies taking $\beta \to \infty$ inside the $\tau$ integral), and that step is written out in `proof.md`. These hypotheses are not proved.
2. Theorem 3(3): the claimed non-commutativity of $\omega \downarrow 0$ and $\beta \to \infty$ is withdrawn. Since $0 \le \Sigma_\beta \le K_n$ and $K(0) = 0$, both orders give $\Sigma \to 0$; the old argument compared $\Sigma$ with $\Sigma/K$.
3. Theorem 2: the PC-90877 problem statement (#7215) is credited for the $E_J/E_C$ scaling, the phase-space Ginibre monotonicity, the nonincreasing superconducting boundary with no reentrance, and the persistence of $\mu_- = 1$ as $\alpha$ is lowered. Theorem 2 adds the written-out charge-space covariance proof, the monotonicity of $\Sigma_\beta$ and the quantitative comparison bound. The derivation of the upward-closedness of the superconducting region is corrected (it follows from phase-space monotonicity, not from the comparison bound).

## Five Partial-Progress Theorems on the Exact PC-90877 Model
Theorems 1-3 and 5 and the rigorous parts of Theorem 4 are proved, except that the current-tail statement in Theorem 1(3) is conditional on stated, unproved hypotheses; the weak-coupling expansion of $\mu(1,\gamma)$ in Theorem 4(1) is a formal perturbative statement and is labelled as such. Parts of Theorem 2 re-derive facts already stated in the problem statement (#7215).

1. **Theorem 1 (Ward–Schwinger–Dyson Representation & Strict Positivity of $\langle \cos\varphi \rangle$):**
   - Exact $U(1)$ shift Ward identity ($f$-sum rule): $E_J \langle \cos\varphi(0) \rangle_\beta = \langle |j_0|^2 \rangle_\beta$.
   - Exact non-perturbative Schwinger–Dyson & Coulomb-gas identity: $\langle |\varphi_n|^2 \rangle_\beta = G_0(\omega_n) - G_0(\omega_n)^2 \Sigma_\beta(\omega_n)$ with $\Sigma_\beta(\omega_n) = E_J^2 \int_0^\beta (1 - \cos(\omega_n\tau))\langle\sin\varphi(\tau)\sin\varphi(0)\rangle_\beta\, d\tau = \mathbb{E}_\beta^{\mathrm{CG}}[|\hat{\rho}_n(Q)|^2] \in [0, K_n]$.
   - Exact IR criterion for superconductivity ($\Sigma_\beta/K_n \to 1$).
   - Conditional tail criterion (not proved for the RSJ measure): *if* the zero-temperature current correlation $C(\tau) = \lim_{\beta\to\infty}\langle j(\tau)j(0)\rangle_\beta$ exists, $\tau^2 C(\tau) \to A$, and $|\langle j(\tau)j(0)\rangle_\beta| \le B/\tau^2$ for $\tau_0 \le \tau \le \beta/2$ uniformly in $\beta$ (the bound that justifies taking $\beta \to \infty$ inside the $\tau$ integral), then $\mu_- = \mu_+ = 1 - 2\pi^2 A/\alpha$, so $\mu_+ = 0$ if and only if $A = \frac{\alpha}{2\pi^2}$. With nonnegative finite-$\beta$ correlations instead of the uniform bound, only $A \le \frac{\alpha}{2\pi^2}$ follows.
   - Unconditional proof that $\liminf_{\beta\to\infty} \langle \cos\varphi(0) \rangle_\beta \ge \frac{E_J}{\sqrt{E_C^2 + 2E_J^2} + E_C} > 0$ everywhere in the phase diagram, rigorously confirming [7].

2. **Theorem 2 (Ginibre & Charge-Space Monotonicity and Monotone Phase Boundaries):**
   - Credit: the problem statement (#7215) already gives the scaling reduction, the phase-space Ginibre monotonicity of $\langle|\varphi_n|^2\rangle_\beta$, the nonincreasing superconducting boundary with no reentrance, and the persistence of $\mu_- = 1$ as $\alpha$ is lowered; these are re-derived here for completeness. New here: the written-out charge-space covariance proof, the monotonicity of $\Sigma_\beta$, and the quantitative comparison bound below.
   - Exact time-rescaling invariance $\mu_\pm(\alpha, E_J, E_C) = \mu_\pm(\alpha, \gamma)$ ($\gamma = E_J/E_C$) (as in #7215).
   - Phase-space Ginibre monotonicity (as in #7215) and a written-out proof via the exact Bessel-product factorization $I_{(s+d)/2}(z)I_{(s-d)/2}(z) = \sum_{k\ge 0} \frac{(2z)^k}{k!} c_k(s)c_k(d)$ ($c_k \ge 0$) that $\operatorname{Cov}_\beta^{\mathrm{CG}}(|\hat{\rho}_n|^2, |\hat{\rho}_p|^2) \ge 0$, hence $\Sigma_\beta(\omega_n)$ is nondecreasing in $\alpha$ and nonincreasing in $E_C$.
   - Quantitative comparison bound $1 - \mu_\pm(\alpha_1, \gamma) \le \frac{\alpha_2}{\alpha_1}(1 - \mu_\pm(\alpha_2, \gamma))$ for $0 < \alpha_1 \le \alpha_2$, i.e. $\alpha(1-\mu_\pm)$ is nondecreasing (not implied by phase-space monotonicity alone). It gives the downward-closedness of the insulating region in $\alpha$; the upward-closedness of the superconducting region follows from phase-space monotonicity (derivation corrected in Revision 3). Together these give two nonincreasing phase-boundary curves $0 \le \alpha_I(\gamma) \le \alpha_S(\gamma) \le \infty$ and no reentrant superconducting phase (the qualitative statements are already in #7215).

3. **Theorem 3 (Exact Finite-Cutoff Equivalence for Beyond (b) & Finite-Bath Sharpness):**
   - Exact sum-of-squares kernel sandwich for $K_{\omega_c}(\omega_n) = \frac{\alpha|\omega_n|}{2\pi(1+|\omega_n|/\omega_c)} + \frac{\omega_n^2}{2E_C}$: $K(\omega_n; (1-u^2)\alpha, E_C/(1-\kappa(1-u)^2)) \le K_{\omega_c}(\omega_n) \le K(\omega_n; \alpha, E_C)$ whenever $\kappa(1-u)^2 < 1$ ($\kappa = \alpha E_C / (\pi\omega_c)$).
   - Unconditional insulator persistence: $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for **every** $\omega_c \in (0, \infty)$ (a finite bath cutoff can never destroy an insulating phase in $\mu$).
   - Exact same-$\alpha$ sandwich for all $\omega_c > \alpha E_C/\pi$: $\mu_-^{(\infty)}(\alpha, \gamma) \le \mu_-^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\infty)}(\alpha, (1-\kappa)\gamma)$.
   - Exact finite-mode bath renormalization $E_{C,\mathrm{eff}} < E_C$ (no $|\omega|$ term, $\mu \to \infty$ at $E_J=0$). The earlier claim that $\omega \to 0$ and $\beta \to \infty$ do not commute is withdrawn (Revision 3).

4. **Theorem 4 (Second-Order Small-$E_J$ Infrared Trichotomy, Formal Weak-Coupling Slope at $\alpha = 1$ & Bogoliubov–SCHA Structure):**
   - Infrared trichotomy of the zero-temperature second-order coefficient $\Sigma^{(2)}(\omega)/K(\omega)$ (computed with the $E_J = 0$ measure at $\beta = \infty$; its identification with $\lim_{E_J\downarrow 0}E_J^{-2}\lim_{\beta\to\infty}\Sigma_\beta$ is not proved): $O(\omega^{\min(1, 2/\alpha - 2)}) \to 0$ for $\alpha < 1$; marginal limit $\pi^4 e^{-2\gamma_E}\gamma^2$ at $\alpha = 1$; $c_\alpha \omega^{2/\alpha - 2}(1+o(1)) \to \infty$ with finite $c_\alpha = \frac{2\pi}{\alpha}e^{-2\gamma_E/\alpha}\omega_R^{-2/\alpha}\frac{\pi}{2\Gamma(2/\alpha)\sin(\frac{\pi}{2}(\frac{2}{\alpha}-1))}$ for $1 < \alpha < 2$; and $\Sigma^{(2)}(\omega) = +\infty$ for $\alpha \ge 2$ (no finite $c_\alpha$; at finite $\beta$ the second-order coefficient grows without bound as $\beta \to \infty$).
   - Formal second-order perturbation theory (not proved): $\mu(1,\gamma) = 1 - \pi^4 e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$, the same coefficient as [8, Eqs. (17)-(18)] once $E_C = (2e)^2/(2C) = 4E_C^{[8]}$ is used.
   - Exact Gibbs–Bogoliubov / SCHA variational bound with closed-form $\sigma^2(m)$ and differential identity $I_{\mathrm{KL}}'(m) = -\frac{m}{2}(\sigma^2)'(m)$, explaining mathematically why Gaussian variational approximations yield a bent critical curve for $\alpha < 1$.

5. **Theorem 5 (Exact Discrete-Gaussian Poisson-Summation Duality, Exact $\mu = 1/2$ at $\alpha = 1$, & Pinned-Chain Bound):**
   - Exact mode-by-mode duality $\tilde{K}_n \langle|\hat{m}_n|^2\rangle_{\tilde{K}} + \tilde{K}_n^{\mathrm{dual}}\langle|\widehat{\tilde{m}}_n|^2\rangle_{\tilde{K}^{\mathrm{dual}}} = 1$ with $\tilde{K}_n^{\mathrm{dual}} = 16\pi^2\sin^2(\pi n/N)/\tilde{K}_n$.
   - Exact self-dual Ohmic witness $\tilde{K}_n^{\mathrm{sd}}(\alpha) = 4\pi\alpha\sin(\pi n/N)$ satisfies $\mu_N^{\mathrm{sd}}(\omega_n; \alpha) + \mu_N^{\mathrm{sd}}(\omega_n; 1/\alpha) = 1$ and $\mu_N^{\mathrm{sd}}(\omega_n; 1) = 1/2$ identically for all $N \ge 2$ and $1 \le n \le N-1$.
   - Rigorous Ginibre pinned-chain lower bound isolating the exact short-range bridge weight $W_a(m; E_J, E_C)$ that separates current methods from Milestones 1–2 and Task (P).

## Verification Summary
- Script: `verify_certificate.py` (exact Python `int` / `fractions.Fraction`, zero floats, zero `math` imports)
- Positive checks: **22/22 passed** (Revision 3 adds T1.5, the Fejér identity, folding symmetry and exact witness behind the conditional tail criterion; T2.5, the corrected phase-boundary closure steps; and T3.5, both orders of limits giving $\Sigma \to 0$. Revision 2 added T4.3, the convergence window $2/3 < \alpha < 2$ with a harmonic divergence certificate for $\alpha \ge 2$, and T4.4, the $\alpha = 1$ coefficient and its conversion against [8]; T4.1 now tests only $\alpha < 2$)
- Negative controls: **18/18 passed** (Revision 3 adds NC16, an unconditional interchange of $\beta \to \infty$ and the $\tau$ integral; NC17, the withdrawn non-commutativity claim; and NC18, the old inference of upward-closedness from the comparison bound. Revision 2 added NC13-NC15)
- Output is deterministic (wall-clock timing removed in Revision 2); a rerun is byte-identical to `check_output.txt`
- `-O` guard: `python3 -O verify_certificate.py` exits with code **2**
- Output recorded verbatim in `check_output.txt` (`ALL_CHECKS_PASSED`).

## References added in Revision 2
- [8] N. Paris, L. Giacomelli, R. Daviet, C. Ciuti, N. Dupuis, C. Mora, "Resilience of the quantum critical line in the Schmid transition", *Phys. Rev. B* **111**, 064509 (2025), arXiv:2407.01699, Eqs. (1), (17)-(18).

## References added in Revision 3
- [PS] PC-90877 problem statement, Physics Commons issue #7215: the time-rescaling remark, "Remark: monotonicity" and the "Milestones" paragraph.
