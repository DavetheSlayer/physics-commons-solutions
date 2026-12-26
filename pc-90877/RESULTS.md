# Results Summary — PC-90877 (Resistively Shunted Josephson Junction)

## Problem Status
- **Main Task (P)** ($\alpha < 1 \Rightarrow \mu_- = 1$, $\alpha > 1 \Rightarrow \mu_+ = 0$ for all $E_J, E_C > 0$): **OPEN**
- **Milestone 1** ($\exists \alpha_1 \in (1/2, 1)$ with $\mu_- = 1$ uniformly in $E_J/E_C$): **OPEN**
- **Milestone 2** ($\exists \alpha_2 \in (1, 2)$ with $\mu_+ = 0$ uniformly in $E_J/E_C$): **OPEN**
- **Beyond (a)** (critical line at $\alpha = 1$): **OPEN** (weak-coupling slope $\pi^4 e^{-2\gamma_E}$ and self-dual discrete chain value $\mu = 1/2$ established)
- **Beyond (b)** (finite bath cutoff $\omega_c < \infty$): **PARTIALLY RESOLVED / REDUCED** (unconditional insulator persistence $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for all $\omega_c \in (0, \infty)$ and exact same-$\alpha$ sandwich for $\omega_c > \alpha E_C / \pi$; full unconditional resolution of (P) at finite $\omega_c$ remains **OPEN**)

## Five Proved Partial-Progress Theorems (Unconditional on Exact PC-90877 Model)

1. **Theorem 1 (Ward–Schwinger–Dyson Representation & Strict Positivity of $\langle \cos\varphi \rangle$):**
   - Exact $U(1)$ shift Ward identity ($f$-sum rule): $E_J \langle \cos\varphi(0) \rangle_\beta = \langle |j_0|^2 \rangle_\beta$.
   - Exact non-perturbative Schwinger–Dyson & Coulomb-gas identity: $\langle |\varphi_n|^2 \rangle_\beta = G_0(\omega_n) - G_0(\omega_n)^2 \Sigma_\beta(\omega_n)$ with $\Sigma_\beta(\omega_n) = E_J^2 \int_0^\beta (1 - \cos(\omega_n\tau))\langle\sin\varphi(\tau)\sin\varphi(0)\rangle_\beta\, d\tau = \mathbb{E}_\beta^{\mathrm{CG}}[|\hat{\rho}_n(Q)|^2] \in [0, K_n]$.
   - Exact IR criterion for superconductivity ($\Sigma_\beta/K_n \to 1$, forcing universal $\frac{\alpha}{2\pi^2 \tau^2}$ current-current tail).
   - Unconditional proof that $\liminf_{\beta\to\infty} \langle \cos\varphi(0) \rangle_\beta \ge \frac{E_J}{\sqrt{E_C^2 + 2E_J^2} + E_C} > 0$ everywhere in the phase diagram, rigorously confirming [7].

2. **Theorem 2 (Complete Ginibre & Charge-Space Monotonicity and Monotone Phase Boundaries):**
   - Exact time-rescaling invariance $\mu_\pm(\alpha, E_J, E_C) = \mu_\pm(\alpha, \gamma)$ ($\gamma = E_J/E_C$).
   - Complete proof of phase-space Ginibre monotonicity and self-contained proof via the exact Bessel-product factorization $I_{(s+d)/2}(z)I_{(s-d)/2}(z) = \sum_{k\ge 0} \frac{(2z)^k}{k!} c_k(s)c_k(d)$ ($c_k \ge 0$) that $\operatorname{Cov}_\beta^{\mathrm{CG}}(|\hat{\rho}_n|^2, |\hat{\rho}_p|^2) \ge 0$, hence $\Sigma_\beta(\omega_n)$ is nondecreasing in $\alpha$ and nonincreasing in $E_C$.
   - Quantitative comparison bound $1 - \mu_\pm(\alpha_1, \gamma) \le \frac{\alpha_2}{\alpha_1}(1 - \mu_\pm(\alpha_2, \gamma))$ for $0 < \alpha_1 \le \alpha_2$, yielding two nonincreasing phase-boundary curves $0 \le \alpha_I(\gamma) \le \alpha_S(\gamma) \le \infty$ and ruling out any reentrant superconducting phase.

3. **Theorem 3 (Exact Finite-Cutoff Equivalence for Beyond (b) & Order-of-Limits / Finite-Bath Sharpness):**
   - Exact sum-of-squares kernel sandwich for $K_{\omega_c}(\omega_n) = \frac{\alpha|\omega_n|}{2\pi(1+|\omega_n|/\omega_c)} + \frac{\omega_n^2}{2E_C}$: $K(\omega_n; (1-u^2)\alpha, E_C/(1-\kappa(1-u)^2)) \le K_{\omega_c}(\omega_n) \le K(\omega_n; \alpha, E_C)$ whenever $\kappa(1-u)^2 < 1$ ($\kappa = \alpha E_C / (\pi\omega_c)$).
   - Unconditional insulator persistence: $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for **every** $\omega_c \in (0, \infty)$ (a finite bath cutoff can never destroy an insulating phase in $\mu$).
   - Exact same-$\alpha$ sandwich for all $\omega_c > \alpha E_C/\pi$: $\mu_-^{(\infty)}(\alpha, \gamma) \le \mu_-^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\infty)}(\alpha, (1-\kappa)\gamma)$.
   - Exact finite-mode bath renormalization $E_{C,\mathrm{eff}} < E_C$ (no $|\omega|$ term, $\mu \to \infty$ at $E_J=0$) and non-commutativity of $\omega \to 0$ and $\beta \to \infty$.

4. **Theorem 4 (Exact Small-$E_J$ Criticality at $\alpha = 1$ & Bogoliubov–SCHA Structure):**
   - Exact $O(E_J^2)$ IR trichotomy of $\Sigma^{(2)}(\omega)/K(\omega)$: $O(\omega^{\min(1, 2/\alpha - 2)}) \to 0$ for $\alpha < 1$, exact marginal limit $\pi^4 e^{-2\gamma_E}\gamma^2$ at $\alpha = 1$ (Beyond (a) weak-coupling slope), and $\sim c_\alpha \omega^{2/\alpha - 2} \to \infty$ for $\alpha > 1$.
   - Exact Gibbs–Bogoliubov / SCHA variational bound with closed-form $\sigma^2(m)$ and differential identity $I_{\mathrm{KL}}'(m) = -\frac{m}{2}(\sigma^2)'(m)$, explaining mathematically why Gaussian variational approximations yield a bent critical curve for $\alpha < 1$.

5. **Theorem 5 (Exact Discrete-Gaussian Poisson-Summation Duality, Exact $\mu = 1/2$ at $\alpha = 1$, & Pinned-Chain Bound):**
   - Exact mode-by-mode duality $\tilde{K}_n \langle|\hat{m}_n|^2\rangle_{\tilde{K}} + \tilde{K}_n^{\mathrm{dual}}\langle|\widehat{\tilde{m}}_n|^2\rangle_{\tilde{K}^{\mathrm{dual}}} = 1$ with $\tilde{K}_n^{\mathrm{dual}} = 16\pi^2\sin^2(\pi n/N)/\tilde{K}_n$.
   - Exact self-dual Ohmic witness $\tilde{K}_n^{\mathrm{sd}}(\alpha) = 4\pi\alpha\sin(\pi n/N)$ satisfies $\mu_N^{\mathrm{sd}}(\omega_n; \alpha) + \mu_N^{\mathrm{sd}}(\omega_n; 1/\alpha) = 1$ and $\mu_N^{\mathrm{sd}}(\omega_n; 1) = 1/2$ identically for all $N \ge 2$ and $1 \le n \le N-1$.
   - Rigorous Ginibre pinned-chain lower bound isolating the exact short-range bridge weight $W_a(m; E_J, E_C)$ that separates current methods from Milestones 1–2 and Task (P).

## Verification Summary
- Script: `verify_certificate.py` (exact Python `int` / `fractions.Fraction`, zero floats, zero `math` imports)
- Positive checks: **17/17 passed**
- Negative controls: **12/12 passed**
- Runtime: **0.0118s**
- `-O` guard: `python3 -O -I -B verify_certificate.py` exits with code **2**
- Output recorded verbatim in `check_output.txt` (`ALL_CHECKS_PASSED`).
