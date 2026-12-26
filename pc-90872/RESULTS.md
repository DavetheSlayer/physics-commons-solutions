# RESULTS — Partial Progress on PC-90872 (2D Nonreciprocal XY Model)

## Open-Status Summary
- **Main Task** (existence or non-existence of $(A, T) \in (0, 1] \times (0, \infty)$ with $\liminf_{L\to\infty} Q_L(A, T) > 0$): **OPEN.**
- **Milestone 1** (long-lived order on $\mathbb{Z}^2$ up to $t = e^{c/T}$ as $T \to 0$): **OPEN** (Theorem 3 proves linear spin-wave theory cannot resolve it and isolates the exact transverse Burgers quadratic nonlinearity).
- **Milestone 2** (exponential decay of correlations at some $A \in (0, 1]$ and $T \in (0, 1/2]$): **OPEN** (Theorem 2 proves the exact exponential-decay inequality uniformly in $L \ge 3$ for $T > 8 + (4 + 2\sqrt{2})A$).

## Proved Unconditional Theorems (All Directly on the Exact PC-90872 Model)

1. **Theorem 1 (Symmetry, $A$-Parity, Exact Curl Obstruction, and Exact Fourier–Hodge Entropy-Production Law):**
   - Exact equivariance of the SDE under $\Lambda_L \rtimes D_4$ ($\mathbf{p}(h\cdot\theta) = h\,\mathbf{p}(\theta)$, $d(h\cdot\theta) = (\det h)\,d\theta$), forcing $\mathbb{E}_{\mu_L}[e^{im\theta_x}] = 0$ for $m \not\equiv 0 \pmod{4}$ and $\mathbb{E}_{\mu_L}[\sin(4k\theta_x)] = 0$.
   - Exact global spin-inversion conjugation $\theta \mapsto \theta + \pi\mathbf{1}$ sending $(A, T) \mapsto (-A, T)$, proving $Q_L(-A, T) = Q_L(A, T)$, $\Sigma_L(-A, T) = \Sigma_L(A, T)$, and $\left.\partial_A^{2k+1} Q_L\right|_{A=0} = 0$.
   - Exact nearest-neighbor 2-form curl $\omega_{x, x+\mathbf{a}} = A[\mathbf{a}\cdot(\mathbf{p}(\theta_x) + \mathbf{p}(\theta_{x+\mathbf{a}}))]\cos(\theta_{x+\mathbf{a}} - \theta_x) \not\equiv 0$, proving non-existence of any potential $H$ and strict positivity of the stationary entropy production rate $\Sigma_L(A, T) = \frac{1}{T}\mathbb{E}_{\mu_L}[\|b\|_2^2] + \mathbb{E}_{\mu_L}[\nabla\cdot b] > 0$.
   - Exact closed-form $L^2(m)$ Fourier–Hodge decomposition $b = \nabla v_1 + b_\perp$ with $\nabla\cdot b_\perp \equiv 0$, $\|b\|_{L^2(m)}^2 = (2 + A^2)L^2$, $\|\nabla v_1\|_{L^2(m)}^2 = (2 + \frac{2}{5}A^2)L^2$, $\|b_\perp\|_{L^2(m)}^2 = \frac{3}{5}A^2 L^2$, and exact high-temperature extensive entropy-production limit $\lim_{T\to\infty} \frac{T}{L^2}\Sigma_L(A, T) = \frac{3}{5}A^2$.

2. **Theorem 2 (Unconditional High-Temperature Exponential Decay of Correlations and $O(L^{-2})$ Order-Parameter Collapse):**
   - Smooth-cutoff site-by-site reflection coupling in the chordal metric $f(r) = \sin(r/2)$ yields uniform Wasserstein contraction for all $T > T_0(A) := 8 + (4 + 2\sqrt{2})A$ (rational threshold $T_0^{\mathrm{rat}}(A) = 8 + \frac{41}{6}A$, i.e. $T > \frac{89}{6}$ uniformly over $A \in (0, 1]$).
   - Via the exact non-reversible carré-du-champ covariance identity, for all $L \ge 3$ and $x \in \Lambda_L$:
     $$|\mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_0)]| \le 2T((-M)^{-1})_{0, x} \le \frac{2T}{\gamma(A, T)} e^{-|x|_L/\zeta(A, T)}, \qquad Q_L(A, T) \le \frac{2T}{\gamma(A, T)L^2} \to 0,$$
     with unique infinite-volume stationary measure $\mu_{\infty; A, T}$ on $\mathbb{T}^{\mathbb{Z}^2}$.

3. **Theorem 3 (Linearized Spin-Wave Normality, $(A, \varphi)$-Blindness, and Nonlinearity Obstruction for Milestone 1):**
   - The linearized drift $\mathcal{K}_\varphi = D b(\varphi\mathbf{1})$ has Fourier eigenvalues $-\lambda_{\mathrm{diff}}(k) + 2iA(\cos\varphi\sin k_1 + \sin\varphi\sin k_2)$ and is normal ($\mathcal{K}_\varphi\mathcal{K}_\varphi^T = \mathcal{K}_\varphi^T\mathcal{K}_\varphi$) with symmetric part $\Delta_{\Lambda_L}$ independent of $(A, \varphi)$.
   - Consequently, both the finite-volume stationary Gaussian measure $\nu_{L;T}^{\mathrm{lin}}$ (with exact rational variances $G_L(0) = \frac{2}{9}, \frac{103}{384}, \frac{38}{125}, \frac{3359}{10080}$ for $L = 3, 4, 5, 6$) and the $\mathbb{Z}^2$ finite-time Gaussian variance $\mathrm{Var}(\phi_0(t))$ are identically independent of $(A, \varphi)$, giving $\lim_{T\to 0^+} |\mathbb{E}[e^{i\phi_0(e^{c/T})}]| = e^{-c/(8\pi)} < 1$.
   - Thus linear spin-wave theory cannot prove Milestone 1; any spin-wave suppression must arise from the exact leading transverse Burgers quadratic nonlinearity $b_x^{(2)}(\phi) = A\phi_x[-\sin\varphi(\phi_{x+\mathbf{e}_1} - \phi_{x-\mathbf{e}_1}) + \cos\varphi(\phi_{x+\mathbf{e}_2} - \phi_{x-\mathbf{e}_2})]$.

4. **Theorem 4 (Zero-Temperature Dynamics: Global Half-Circle Consensus, Winding-State Destruction, and $A = 1$ Cloaked-Wall Dichotomy):**
   - Every closed arc of length $< \pi$ is positively invariant and contracts to uniform consensus $\theta_\infty\mathbf{1}$ for all $A \in (0, 1]$ (including $A = 1$, via strong connectivity of the 3-direction positive-weight graph on $\Lambda_L$), while mean-angle conservation fails for all $A > 0$.
   - Pure winding states $\theta_x = k\cdot x + \phi_0$ have exact drift $2A(\cos\theta_x\sin k_1 + \sin\theta_x\sin k_2)$ and survive as equilibria for $A > 0$ iff $k \in \{0, \pi\}^2$.
   - The non-Ising stripe $0^p \pi^q (\pi/2)$ ($p, q \ge 1$, $p + q + 1 = L$) has exact drift $1 - A$ at $x_1 = 0$, $-(1 - A)$ at $x_1 = L - 2$, and $0$ elsewhere, making it an exact backward-cloaked static equilibrium at $A = 1$ (linearly unstable with exact 1D Jacobian eigenvalues $\{0, 2, 4\}$ on $L = 3$) that unpins for every $A \in [0, 1)$.

5. **Theorem 5 (Self-Contained Reciprocal-Limit Mermin–Wagner Collapse and Exact Non-Equilibrium Energy-Balance Identity):**
   - Exact discrete Green-function edge bound $|G_L(y) - G_L(y + \mathbf{a})| \le \frac{1 - L^{-2}}{4} < \frac{1}{4}$ and self-contained McBryan–Spencer bound $\mathbb{E}_{\mu_{L;0,T}}[\cos(\theta_x - \theta_0)] \le \exp(-\min(\frac{5T}{6}, 2)(G_L(0) - G_L(x)))$, giving $Q_L(0, T) \to 0$ for all $T > 0$.
   - Exact non-equilibrium XY energy-balance identity $\mathbb{E}_{\mu_L}[\|b^{(0)}\|_2^2 + A\,b^{(0)}\cdot b^{(1)}] = 4TL^2\,C_1(L; A, T)$ and exact $O(A^2)$ leading entropy-production coefficient $\sigma_2(L, T) > 0$ around $A = 0$.

## Verification Summary
- Verifier: `verify_certificate.py` (pure Python 3 standard library, `fractions.Fraction` only, zero floats, zero `math` imports).
- Result: **18/18** exact positive checks passed, **12/12** negative controls passed (~235 ms), `ALL_CHECKS_PASSED`, exit code `0`.
- Optimization guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.
