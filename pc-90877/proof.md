# Partial Progress on PC-90877: Exact Ward–Schwinger–Dyson Identities, Charge-Space Monotonicity, Finite-Cutoff Equivalence, Second-Order Weak-Coupling Analysis, and Self-Dual Chain Bounds for the Resistively Shunted Josephson Junction

**Problem:** PC-90877 (Physics Commons issue `#7215`) — *Does a large resistor turn a Josephson junction into an insulator?*

**Status Summary:**
- **Main Task (P)** ($\alpha < 1 \Rightarrow \mu_- = 1$ and $\alpha > 1 \Rightarrow \mu_+ = 0$ for all $E_J > 0, E_C > 0$): **OPEN**.
- **Milestone 1** ($\exists \alpha_1 \in (1/2, 1)$ with $\mu_- = 1$ uniformly in $E_J/E_C$): **OPEN**.
- **Milestone 2** ($\exists \alpha_2 \in (1, 2)$ with $\mu_+ = 0$ uniformly in $E_J/E_C$): **OPEN**.
- **Beyond (a)** (critical line at $\alpha = 1$): **OPEN** (the second-order coefficient $\pi^4 e^{-2\gamma_E}\gamma^2$ of $\Sigma^{(2)}/K$ is computed here, but the weak-coupling slope $\mu(1,\gamma) = 1 - \pi^4 e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$ it suggests is **formal second-order perturbation theory, not proved**; the same coefficient appears in [8, Eqs. (17)-(18)]. The self-dual discrete chain value $\mu = 1/2$ is proved here for the discrete Gaussian witness of Theorem 5).

**Revision 2 (2026-12-28), answering the maintainer review on issue #7988:** (1) Theorem 4(1) now restricts the IR-relevant case to $1 < \alpha < 2$; for $\alpha \ge 2$ the zero-temperature second-order self-energy is infinite and no finite $c_\alpha$ exists. (2) The expansion of $\mu(1,\gamma)$ is relabelled as formal second-order perturbation theory, and its coefficient is compared with Paris et al. [8, Eqs. (17)-(18)] after converting $E_C = 4E_C^{[8]}$. Point-by-point details are in `REVISIONS.md`.
- **Beyond (b)** (bath with finite UV cutoff $\omega_c < \infty$): **PARTIALLY RESOLVED / REDUCED** (Theorem 3 proves unconditionally that $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for every $\omega_c \in (0,\infty)$, and that for $\omega_c > \alpha E_C / \pi$ the finite-cutoff mobility is sandwiched at the exact same $\alpha$ between $\omega_c = \infty$ at $E_J/E_C$ and at $(1 - \alpha E_C/(\pi\omega_c)) E_J/E_C$; unconditional resolution of (P) at finite $\omega_c$ remains **OPEN**).

---

## 0. Exact Model and Notation

We work strictly with the exact Caldeira–Leggett / resistively shunted Josephson junction (RSJ) Euclidean measure specified in PC-90877. Fix parameters $\alpha > 0$, $E_J > 0$, $E_C > 0$, and inverse temperature $\beta > 0$ (with $\hbar = k_B = 1$). Let $\omega_n = 2\pi n / \beta$ ($n \in \mathbb{Z}$) be the Matsubara frequencies and define the strictly positive Ohmic-plus-capacitive kernel
$$K_n = K(\omega_n) := \frac{\alpha |\omega_n|}{2\pi} + \frac{\omega_n^2}{2 E_C} \qquad (n \neq 0), \qquad G_0(\omega_n) := K(\omega_n)^{-1},$$
with the classical $RC$ crossover frequency $\omega_R := \alpha E_C / \pi$, so that $K(\omega) = \frac{\alpha |\omega|}{2\pi}(1 + |\omega|/\omega_R)$.

Let $\xi(\tau) = \beta^{-1/2} \sum_{n \neq 0} e^{-i\omega_n \tau} \xi_n$ be the centered real-valued continuous $\beta$-periodic Gaussian process with $\mathbb{E}_0[|\xi_n|^2] = G_0(\omega_n)$ ($n \neq 0$), $\xi_{-n} = \overline{\xi_n}$, and $\xi_0 = 0$. Let $c \sim \mathrm{Unif}[0, 2\pi)$ be independent of $\xi$, and set $\varphi(\tau) := c + \xi(\tau)$. Writing $\mathbb{P}_0 = \frac{dc}{2\pi} \, d\mu_0^\beta(\xi)$ and $V[\varphi] := E_J \int_0^\beta \cos\varphi(\tau)\, d\tau$, the interacting equilibrium probability measure $\langle \cdot \rangle_\beta$ is
$$d\nu_\beta(\varphi) := \frac{1}{Z_\beta} \exp\bigl(V[\varphi]\bigr)\, d\mathbb{P}_0(\varphi), \qquad Z_\beta := \mathbb{E}_0\bigl[\exp(V[\varphi])\bigr].$$
Since $|V[\varphi]| \le \beta E_J$, $Z_\beta \in [e^{-\beta E_J}, e^{\beta E_J}]$ is finite and strictly positive, and $\varphi_n = \xi_n$ for every $n \neq 0$. For $\omega > 0$ and $n = \lceil \beta\omega / (2\pi) \rceil$, the dimensionless mobility is
$$\mu_\beta(\omega) := \frac{\alpha \omega_n}{2\pi} \langle |\varphi_n|^2 \rangle_\beta, \qquad \mu_- := \liminf_{\omega\downarrow 0} \liminf_{\beta\to\infty} \mu_\beta(\omega), \qquad \mu_+ := \limsup_{\omega\downarrow 0} \limsup_{\beta\to\infty} \mu_\beta(\omega).$$
We also write $\gamma := E_J / E_C$, the Josephson supercurrent $j(\tau) := E_J \sin\varphi(\tau)$, and its Fourier modes $j_n := \beta^{-1/2} \int_0^\beta e^{i\omega_n \tau} j(\tau)\, d\tau$.

---

## Theorem 1 (Exact Non-Perturbative Ward–Schwinger–Dyson Representation, Universal $1/\tau^2$ Current-Tail Criterion, and Unconditional Strict Positivity of $\langle \cos\varphi \rangle$)

**Statement.** For every $\alpha > 0$, $E_J > 0$, $E_C > 0$, and $\beta > 0$:

1. **($U(1)$ Shift Ward Identity / $f$-Sum Rule).**
   $$E_J \langle \cos\varphi(0) \rangle_\beta = \langle |j_0|^2 \rangle_\beta = E_J^2 \int_0^\beta \langle \sin\varphi(\tau) \sin\varphi(0) \rangle_\beta \, d\tau.$$
2. **(Exact Non-Perturbative Schwinger–Dyson and Coulomb-Gas Representation).** For every $n \neq 0$,
   $$\langle |\varphi_n|^2 \rangle_\beta = G_0(\omega_n) - G_0(\omega_n)^2 \, \Sigma_\beta(\omega_n),$$
   where the imaginary-frequency Josephson self-energy (admittance kernel) $\Sigma_\beta(\omega_n)$ admits the three exact representations
   $$\Sigma_\beta(\omega_n) = E_J \langle \cos\varphi(0) \rangle_\beta - \langle |j_n|^2 \rangle_\beta = E_J^2 \int_0^\beta \bigl(1 - \cos(\omega_n \tau)\bigr) \langle \sin\varphi(\tau) \sin\varphi(0) \rangle_\beta \, d\tau = \mathbb{E}_\beta^{\mathrm{CG}}\bigl[ |\hat{\rho}_n(Q)|^2 \bigr],$$
   and satisfies $0 \le \Sigma_\beta(\omega_n) \le K_n$. Here $\mathbb{E}_\beta^{\mathrm{CG}}$ is the expectation over neutral charge configurations $Q = \{(\tau_r, \sigma_r)\}_{r=1}^{2m}$ ($\sigma_r \in \{\pm 1\}$, $\sum_r \sigma_r = 0$, $\hat{\rho}_n(Q) = \beta^{-1/2} \sum_r \sigma_r e^{i\omega_n \tau_r}$) with nonnegative grand-canonical weight
   $$dW_\beta(Q) = \frac{(E_J/2)^{2m}}{(2m)!} \exp\left(-\frac{1}{2} \sum_{p \neq 0} G_0(\omega_p) |\hat{\rho}_p(Q)|^2\right) d\tau_1 \cdots d\tau_{2m}.$$
   In particular,
   $$\mu_\beta(\omega_n) = \frac{1}{1 + \omega_n/\omega_R} \left(1 - \frac{\Sigma_\beta(\omega_n)}{K_n}\right) \in \left[0, \, \frac{1}{1 + \omega_n/\omega_R}\right].$$
3. **(Exact Infrared Criteria and Universal $1/\tau^2$ Superconducting Tail).**
   - $\mu_- = 1$ if and only if $\limsup_{\omega\downarrow 0}\limsup_{\beta\to\infty} \Sigma_\beta(\omega_n)/K_n = 0$.
   - $\mu_+ = 0$ if and only if $\lim_{\omega\downarrow 0}\lim_{\beta\to\infty} \Sigma_\beta(\omega_n)/K_n = 1$. In particular, if $\lim_{\beta\to\infty} \langle j(\tau) j(0) \rangle_\beta = C(\tau) \ge 0$ satisfies $C(\tau) \sim A/\tau^2$ as $\tau \to \infty$, then $\mu_+ = 0$ forces the universal amplitude $A = \alpha / (2\pi^2)$.
4. **(Unconditional Strict Positivity of $\langle \cos\varphi(0) \rangle$ Throughout the Phase Diagram).** For every $\alpha > 0$, $E_J > 0$, and $E_C > 0$,
   $$\liminf_{\beta\to\infty} \langle \cos\varphi(0) \rangle_\beta \ge \frac{E_J}{\sqrt{E_C^2 + 2 E_J^2} + E_C} > 0.$$
   Thus $\langle \cos\varphi(0) \rangle$ remains strictly positive everywhere in the $(\alpha, E_J/E_C)$ plane, including throughout the insulating phase $\alpha < 1$, rigorously confirming the numerical finding of Daviet–Dupuis [7].

### Proof of Theorem 1

**Part 1.** For fixed $\xi$, the function $c \mapsto \exp\bigl(E_J \int_0^\beta \cos(c + \xi(\tau))\, d\tau\bigr)$ is smooth and $2\pi$-periodic. Hence
$$0 = \frac{1}{\beta Z_\beta} \mathbb{E}_\xi \left[ \int_0^{2\pi} \frac{dc}{2\pi} \frac{\partial^2}{\partial c^2} e^{V[c+\xi]} \right].$$
Differentiating twice gives
$$\frac{\partial^2}{\partial c^2} e^{V[c+\xi]} = \left[ -E_J \int_0^\beta \cos\varphi(\tau)\, d\tau + \left(E_J \int_0^\beta \sin\varphi(\tau)\, d\tau\right)^2 \right] e^{V[c+\xi]}.$$
Dividing by $\beta Z_\beta$ and using Euclidean time-translation invariance of $d\nu_\beta$ yields
$$E_J \langle \cos\varphi(0) \rangle_\beta = \frac{E_J^2}{\beta} \left\langle \left(\int_0^\beta \sin\varphi(\tau)\, d\tau\right)^2 \right\rangle_\beta = \langle |j_0|^2 \rangle_\beta = E_J^2 \int_0^\beta \langle \sin\varphi(\tau) \sin\varphi(0) \rangle_\beta \, d\tau.$$

**Part 2.** Write $\varphi_n = X_n + i Y_n$ for $n \ge 1$ (so $\varphi_{-n} = X_n - i Y_n$ and $|\varphi_n|^2 = X_n^2 + Y_n^2$). Under $\mu_0^\beta$, $X_n$ and $Y_n$ are independent centered real Gaussians with variance $(2 K_n)^{-1}$, independent of all other modes and of $c$, and
$$\varphi(\tau) = c + \frac{2}{\sqrt{\beta}} \sum_{m=1}^\infty \bigl( X_m \cos(\omega_m \tau) + Y_m \sin(\omega_m \tau) \bigr).$$
For any smooth bounded function $F(X_n)$ with bounded derivatives, Gaussian integration by parts twice gives
$$\mathbb{E}_0[X_n^2 F(X_n)] = \frac{1}{2 K_n} \mathbb{E}_0[F(X_n)] + \frac{1}{4 K_n^2} \mathbb{E}_0[F''(X_n)].$$
Applying this to $F = e^V$ (conditioning on $c$ and all modes other than $X_n$, and noting $\partial_{X_n} V = -2 \operatorname{Re} j_n$, $\partial_{Y_n} V = -2 \operatorname{Im} j_n$) and adding the identical $Y_n$-equation gives
$$\langle |\varphi_n|^2 \rangle_\beta = \frac{1}{K_n} + \frac{1}{4 K_n^2} \left\langle \frac{\partial^2 V}{\partial X_n^2} + \frac{\partial^2 V}{\partial Y_n^2} + \left(\frac{\partial V}{\partial X_n}\right)^2 + \left(\frac{\partial V}{\partial Y_n}\right)^2 \right\rangle_\beta.$$
Now $\cos^2(\omega_n \tau) + \sin^2(\omega_n \tau) = 1$ implies
$$\frac{\partial^2 V}{\partial X_n^2} + \frac{\partial^2 V}{\partial Y_n^2} = -\frac{4 E_J}{\beta} \int_0^\beta \cos\varphi(\tau)\, d\tau, \qquad \left(\frac{\partial V}{\partial X_n}\right)^2 + \left(\frac{\partial V}{\partial Y_n}\right)^2 = 4 |j_n|^2.$$
Using time-translation invariance, $\langle |\varphi_n|^2 \rangle_\beta = K_n^{-1} - K_n^{-2} \bigl(E_J \langle \cos\varphi(0) \rangle_\beta - \langle |j_n|^2 \rangle_\beta\bigr)$. Substituting Part 1 gives
$$\Sigma_\beta(\omega_n) = \langle |j_0|^2 \rangle_\beta - \langle |j_n|^2 \rangle_\beta = E_J^2 \int_0^\beta \bigl(1 - \cos(\omega_n \tau)\bigr) \langle \sin\varphi(\tau) \sin\varphi(0) \rangle_\beta \, d\tau.$$

For the Coulomb-gas representation, expand $\exp(V[\varphi]) = \sum_{k=0}^\infty \frac{(E_J/2)^k}{k!} \sum_{\sigma \in \{\pm 1\}^k} \int_{[0,\beta]^k} e^{i\sum_{r=1}^k \sigma_r \varphi(\tau_r)}\, d\tau_1\cdots d\tau_k$ (absolutely convergent in $L^1(\mathbb{P}_0)$ since $\sum_k (\beta E_J)^k / k! = e^{\beta E_J}$). Integrating over $c \in [0, 2\pi)$ enforces $\sum_r \sigma_r = 0$ (so $k = 2m$ is even). For each neutral configuration $Q$, writing $\sum_r \sigma_r \xi(\tau_r) = \sum_{p \neq 0} \xi_p \hat{\rho}_{-p}(Q)$ and completing the square in the Gaussian integral over $\xi$ yields
$$\mathbb{E}_0\bigl[e^{i \sum_r \sigma_r \xi(\tau_r)}\bigr] = \exp\left(-\frac{1}{2} \sum_{p \neq 0} G_0(\omega_p) |\hat{\rho}_p(Q)|^2\right) > 0,$$
$$\mathbb{E}_0\bigl[|\xi_n|^2 e^{i \sum_r \sigma_r \xi(\tau_r)}\bigr] = \Bigl(G_0(\omega_n) - G_0(\omega_n)^2 |\hat{\rho}_n(Q)|^2\Bigr) \mathbb{E}_0\bigl[e^{i \sum_r \sigma_r \xi(\tau_r)}\bigr].$$
Summing over $Q$ and dividing by $Z_\beta$ yields $\langle |\varphi_n|^2 \rangle_\beta = G_0(\omega_n) - G_0(\omega_n)^2 \mathbb{E}_\beta^{\mathrm{CG}}[|\hat{\rho}_n(Q)|^2]$, so $\Sigma_\beta(\omega_n) = \mathbb{E}_\beta^{\mathrm{CG}}[|\hat{\rho}_n(Q)|^2] \ge 0$. Since $\langle |\varphi_n|^2 \rangle_\beta \ge 0$, we also have $\Sigma_\beta(\omega_n) \le K_n$. Multiplying by $\alpha \omega_n / (2\pi)$ gives the mobility formula since $\frac{\alpha \omega_n / (2\pi)}{K_n} = (1 + \omega_n / \omega_R)^{-1}$.

**Part 3.** Since $(1 + \omega_n/\omega_R)^{-1} \to 1$ as $\beta \to \infty$ and $\omega \downarrow 0$, the characterizations of $\mu_- = 1$ and $\mu_+ = 0$ are immediate. If $C(\tau) \sim A/\tau^2$ as $\tau \to \infty$, then as $\omega \downarrow 0$,
$$\int_{-\infty}^\infty \bigl(1 - \cos(\omega\tau)\bigr) C(\tau)\, d\tau \sim 2 A \int_0^\infty \frac{1 - \cos(\omega\tau)}{\tau^2}\, d\tau = \pi A \omega.$$
Dividing by $K(\omega) \sim \alpha \omega / (2\pi)$ gives $\Sigma(\omega)/K(\omega) \to 2\pi^2 A / \alpha$, which equals $1$ if and only if $A = \alpha / (2\pi^2)$.

**Part 4.** By Ginibre's second inequality (proved rigorously in Theorem 2 below), $\langle \cos\varphi(0) \rangle_{\beta, \alpha, E_J, E_C}$ is nondecreasing in $\alpha \ge 0$, so
$$\langle \cos\varphi(0) \rangle_{\beta, \alpha, E_J, E_C} \ge \langle \cos\varphi(0) \rangle_{\beta, 0, E_J, E_C}.$$
At $\alpha = 0$, define $f_\beta(E_J) := \beta^{-1} \ln Z_\beta(0, E_J, E_C)$. Then $f_\beta(0) = 0$, $f_\beta'(E_J) = \langle \cos\varphi(0) \rangle_{\beta, 0, E_J, E_C}$, and $f_\beta''(E_J) = \beta^{-1} \operatorname{Var}_{\beta, 0}(\int_0^\beta \cos\varphi(\tau)\, d\tau) \ge 0$. By convexity of $f_\beta$,
$$\langle \cos\varphi(0) \rangle_{\beta, 0, E_J, E_C} = f_\beta'(E_J) \ge \frac{f_\beta(E_J)}{E_J}.$$
At $\alpha = 0$, $\mathbb{E}_0[|\xi_n|^2] = 2 E_C / \omega_n^2$ ($n \neq 0$), so $B_\tau := \xi(\tau) - \xi(0)$ has covariance $\mathbb{E}_0[B_\tau B_s] = 2 E_C (\min(\tau, s) - \tau s / \beta)$, which is the Brownian bridge on $[0, \beta]$ with diffusivity $2 E_C$. By the Feynman–Kac formula for the periodic Schrödinger operator $H_{\mathrm{per}} = -E_C \partial_x^2 - E_J \cos x$ on $L^2(\mathbb{R})$, its diagonal heat kernel $K_\beta(x, x) = \langle x | e^{-\beta H_{\mathrm{per}}} | x \rangle$ satisfies
$$K_\beta(x, x) = \frac{1}{\sqrt{4\pi E_C \beta}} \mathbb{E}_0\left[ \exp\left(E_J \int_0^\beta \cos\bigl(x - \xi(0) + \xi(\tau)\bigr)\, d\tau\right) \right].$$
Integrating over $x \in [0, 2\pi)$ and using $2\pi$-periodicity to shift $c = x - \xi(0) \pmod{2\pi}$ yields
$$Z_\beta(0, E_J, E_C) = \frac{\sqrt{4\pi E_C \beta}}{2\pi} \int_0^{2\pi} K_\beta(x, x)\, dx.$$
By Bloch–Floquet decomposition, $\int_0^{2\pi} K_\beta(x, x)\, dx = \int_{-1/2}^{1/2} \operatorname{Tr}_{L^2_k}(e^{-\beta H_{\mathrm{per}}(k)})\, dk \ge \int_{-1/2}^{1/2} e^{-\beta \varepsilon_0(k)}\, dk$, where $\varepsilon_0(k)$ is the lowest eigenvalue of $H_{\mathrm{per}}(k) = E_C(-i\partial_x + k)^2 - E_J \cos x$ on $L^2([0, 2\pi), \text{periodic})$. On the two-dimensional orthonormal subspace spanned by $e_0(x) = (2\pi)^{-1/2}$ and $e_1(x) = \pi^{-1/2}\cos x$, the matrix of $H_{\mathrm{per}}(k)$ is
$$H_{2\times 2}(k) = \begin{pmatrix} E_C k^2 & -E_J / \sqrt{2} \\ -E_J / \sqrt{2} & E_C(1 + k^2) \end{pmatrix},$$
since $\langle e_0 | (-i\partial_x) | e_1 \rangle = 0$. Its smaller eigenvalue is $\lambda_-(k) = E_C k^2 - \Delta_0$, where $\Delta_0 := (\sqrt{E_C^2 + 2 E_J^2} - E_C)/2 > 0$. By the min-max principle, $\varepsilon_0(k) \le E_C k^2 - \Delta_0$ for all $k \in [-1/2, 1/2]$, hence
$$Z_\beta(0, E_J, E_C) \ge \frac{\sqrt{4\pi E_C \beta}}{2\pi} e^{\beta \Delta_0} \int_{-1/2}^{1/2} e^{-\beta E_C k^2}\, dk.$$
Taking $\beta^{-1} \ln(\cdot)$ and letting $\beta \to \infty$ gives $\liminf_{\beta\to\infty} f_\beta(E_J) \ge \Delta_0$. Dividing by $E_J$ yields
$$\liminf_{\beta\to\infty} \langle \cos\varphi(0) \rangle_{\beta, \alpha, E_J, E_C} \ge \frac{\Delta_0}{E_J} = \frac{\sqrt{E_C^2 + 2 E_J^2} - E_C}{2 E_J} = \frac{E_J}{\sqrt{E_C^2 + 2 E_J^2} + E_C} > 0. \qquad \square$$

---

## Theorem 2 (Complete Ginibre & Charge-Expansion Monotonicity, Exact Scaling Reduction, and Phase-Boundary Structure)

**Statement.**

1. **(Exact Scaling Reduction).** For all $\alpha > 0, E_J > 0, E_C > 0$, $\mu_\pm(\alpha, E_J, E_C) = \mu_\pm(\alpha, \gamma)$ depends only on $\alpha$ and $\gamma = E_J / E_C$.
2. **(Phase-Space Ginibre Monotonicity).** For every $\beta > 0$ and $n \neq 0$, $\langle |\varphi_n|^2 \rangle_\beta$ is nonincreasing in $E_J \ge 0$, nonincreasing in $\alpha > 0$, and nondecreasing in $E_C > 0$; $\langle \cos\varphi(0) \rangle_\beta$ is nondecreasing in $E_J \ge 0$, nondecreasing in $\alpha \ge 0$, and nonincreasing in $E_C > 0$.
3. **(Self-Contained Charge-Space Monotonicity via Bessel-Product Factorization).** For every $\beta > 0$ and $n, p \neq 0$,
   $$\operatorname{Cov}_\beta^{\mathrm{CG}}\bigl(|\hat{\rho}_n(Q)|^2, \, |\hat{\rho}_p(Q)|^2\bigr) \ge 0.$$
   Consequently, $\Sigma_\beta(\omega_n)$ is **nondecreasing** in $\alpha > 0$ and **nonincreasing** in $E_C > 0$ (and more generally nondecreasing whenever the Gaussian kernel $K_p$ is raised pointwise for all $p \neq 0$).
4. **(Quantitative Mobility Comparison Bound & Monotone Phase Boundaries).** For every $0 < \alpha_1 \le \alpha_2$ and $\gamma > 0$,
   $$1 - \mu_-(\alpha_1, \gamma) \le \frac{\alpha_2}{\alpha_1} \bigl(1 - \mu_-(\alpha_2, \gamma)\bigr), \qquad 1 - \mu_+(\alpha_1, \gamma) \le \frac{\alpha_2}{\alpha_1} \bigl(1 - \mu_+(\alpha_2, \gamma)\bigr).$$
   In particular, $\alpha \mapsto \alpha(1 - \mu_\pm(\alpha, \gamma))$ is nondecreasing, the insulating region $\mathcal{I} := \{(\alpha, \gamma) : \mu_-(\alpha, \gamma) = 1\}$ is downward-closed in both $\alpha$ and $\gamma$, and the superconducting region $\mathcal{S} := \{(\alpha, \gamma) : \mu_+(\alpha, \gamma) = 0\}$ is upward-closed in both $\alpha$ and $\gamma$. Thus there exist two nonincreasing functions $0 \le \alpha_I(\gamma) \le \alpha_S(\gamma) \le \infty$ such that $\alpha < \alpha_I(\gamma) \Rightarrow (\alpha, \gamma) \in \mathcal{I}$ and $\alpha > \alpha_S(\gamma) \Rightarrow (\alpha, \gamma) \in \mathcal{S}$, unconditionally ruling out any reentrant superconducting phase.

### Proof of Theorem 2

**Part 1.** Rescale Euclidean time $\tilde{\tau} := E_C \tau \in [0, \tilde{\beta}]$ with $\tilde{\beta} := \beta E_C$, $\tilde{\omega}_n := 2\pi n / \tilde{\beta} = \omega_n / E_C$, and $\tilde{\varphi}(\tilde{\tau}) := \varphi(\tilde{\tau}/E_C)$. Then $\tilde{\varphi}_n = \tilde{\beta}^{-1/2}\int_0^{\tilde{\beta}} e^{i\tilde{\omega}_n\tilde{\tau}}\tilde{\varphi}(\tilde{\tau})\, d\tilde{\tau} = E_C^{1/2} \varphi_n$, so
$$K(\omega_n) |\varphi_n|^2 = \left(\frac{\alpha|\tilde{\omega}_n|}{2\pi} + \frac{\tilde{\omega}_n^2}{2}\right) |\tilde{\varphi}_n|^2, \qquad E_J \int_0^\beta \cos\varphi(\tau)\, d\tau = \gamma \int_0^{\tilde{\beta}} \cos\tilde{\varphi}(\tilde{\tau})\, d\tilde{\tau},$$
and $\mu_\beta(\omega) = \frac{\alpha \tilde{\omega}_n}{2\pi} \langle |\tilde{\varphi}_n|^2 \rangle_{\tilde{\beta}}$. Taking $\tilde{\beta} \to \infty$ then $\tilde{\omega} \downarrow 0$ gives $\mu_\pm(\alpha, E_J, E_C) = \mu_\pm(\alpha, \gamma)$.

**Part 2.** Discretize $[0, \beta)$ into $N$ equally spaced points $\tau_j = j\Delta\tau$ ($\Delta\tau = \beta/N$), truncate the Fourier sum to $1 \le |n| \le N/2$, and add a weak harmonic confinement $\frac{1}{2}\varepsilon c^2$ ($\varepsilon > 0$). For each real linear form $\ell(\varphi)$ (namely $\operatorname{Re}\varphi_n, \operatorname{Im}\varphi_n, c$), write $-\frac{1}{2} a \ell(\varphi)^2 = \lim_{M\to\infty} M\bigl(\cos(\sqrt{a/M}\,\ell(\varphi)) - 1\bigr)$. For each finite $M$, the action $-S_{N, \varepsilon, M}$ is a finite sum of nonnegative multiples of cosines of real linear forms in $(\varphi(\tau_0), \dots, \varphi(\tau_{N-1}))$. By Ginibre's inequality [16], for any real linear form $\ell(\varphi)$ and any ferromagnetic cosine coupling $J > 0$, $\partial_J \langle \cos(\lambda \ell(\varphi)) \rangle \ge 0$ for all $\lambda \in \mathbb{R}$. Differentiating twice at $\lambda = 0$ yields $\partial_J \langle \ell(\varphi)^2 \rangle \le 0$. Letting $M \to \infty$, then $N \to \infty$ (by dominated convergence on the continuous Gaussian path space, since $\sum_{n \neq 0} G_0(\omega_n) < \infty$ due to the $\omega_n^2/(2E_C)$ capacitance term), and finally $\varepsilon \downarrow 0$ (using $2\pi$-periodicity of $\cos\varphi$ to fold $c \bmod 2\pi$ to $\mathrm{Unif}[0, 2\pi)$) gives all stated monotonicities.

**Part 3.** Consider the $N$-site time discretization $\tau_j = j\Delta\tau$ ($z := E_J \Delta\tau > 0$) with Fourier-truncated covariance $G_0(\omega_p)$ ($1 \le |p| \le N/2$). Using the Jacobi–Anger expansion $\exp(z \cos\varphi_j) = \sum_{q_j \in \mathbb{Z}} I_{q_j}(z) e^{i q_j \varphi_j}$ (where $I_q(z) > 0$ are modified Bessel functions) and integrating over $\varphi$, the discrete Coulomb-gas weight on neutral integer charge vectors $q \in \mathbb{Z}^N$ ($\sum_{j=0}^{N-1} q_j = 0$) is
$$W_N(q) = \left(\prod_{j=0}^{N-1} I_{q_j}(z)\right) \exp\left(-\frac{1}{2} \sum_{p \neq 0} G_0(\omega_p) |\hat{q}_p|^2\right).$$
Let $q, q'$ be two independent copies drawn from $W_N$, and set $s = q + q'$, $d = q - q'$ (so $s_j \equiv d_j \pmod 2$ and $\sum s_j = \sum d_j = 0$). Then:
1. The Gaussian factor factorizes identically: $\exp(-\frac{1}{2} q^T G_0 q - \frac{1}{2} q'^T G_0 q') = \exp(-\frac{1}{4} s^T G_0 s) \exp(-\frac{1}{4} d^T G_0 d)$.
2. For each site $j$, the product of modified Bessel functions satisfies the **exact Bessel-product factorization**:
   $$I_{(s_j+d_j)/2}(z) I_{(s_j-d_j)/2}(z) = \sum_{k=0}^\infty \frac{(2z)^k}{k!} c_k(s_j) c_k(d_j), \qquad c_k(s) := \begin{cases} 2^{-k} \binom{k}{(k+s)/2}, & |s| \le k, \ s \equiv k \pmod 2, \\ 0, & \text{otherwise.} \end{cases}$$
   Indeed, multiplying by $e^{i m \alpha + i n \beta}$ and summing over $m, n \in \mathbb{Z}$ gives $\exp(z\cos\alpha + z\cos\beta) = \exp(2z\cos u \cos v) = \sum_{k=0}^\infty \frac{(2z)^k}{k!} (\cos u)^k (\cos v)^k$, where $u = (\alpha+\beta)/2, v = (\alpha-\beta)/2$, so $m\alpha + n\beta = (m+n)u + (m-n)v$; expanding $(\cos u)^k = \sum_s c_k(s) e^{isu}$ and equating coefficients yields the identity, with $c_k(s) \ge 0$ and $c_k(-s) = c_k(s)$.

Now for any two real linear forms $a \cdot q$ and $b \cdot q$, observe the exact identity
$$(a \cdot q)^2 \bigl((b \cdot q)^2 - (b \cdot q')^2\bigr) = \frac{1}{4} \bigl((a\cdot s)^2 + 2(a\cdot s)(a\cdot d) + (a\cdot d)^2\bigr) (b\cdot s)(b\cdot d).$$
Summing over $(s, d)$ against $W_N(q) W_N(q') = \sum_{\mathbf{k} \in \mathbb{Z}_{\ge 0}^N} (\prod_j \frac{(2z)^{k_j}}{k_j!}) F_{\mathbf{k}}(s) F_{\mathbf{k}}(d)$, where $F_{\mathbf{k}}(s) := e^{-\frac{1}{4} s^T G_0 s} \prod_j c_{k_j}(s_j) \ge 0$ is **even** ($F_{\mathbf{k}}(-s) = F_{\mathbf{k}}(s)$):
- The terms $(a\cdot s)^2 (b\cdot s) (b\cdot d)$ and $(a\cdot d)^2 (b\cdot s)(b\cdot d)$ are odd in $s$ and $d$, so their sums vanish.
- The cross term gives a sum of nonnegative squares:
  $$Z_N^2 \, \operatorname{Cov}_N\bigl((a\cdot q)^2, (b\cdot q)^2\bigr) = \frac{1}{2} \sum_{\mathbf{k} \in \mathbb{Z}_{\ge 0}^N} \left(\prod_{j=0}^{N-1} \frac{(2z)^{k_j}}{k_j!}\right) \left( \sum_{\substack{s \in \mathbb{Z}^N \\ \sum s_j = 0}} F_{\mathbf{k}}(s) (a\cdot s)(b\cdot s) \right)^2 \ge 0.$$
Taking $a \cdot q = \operatorname{Re}\hat{q}_n, \operatorname{Im}\hat{q}_n$ and $b \cdot q = \operatorname{Re}\hat{q}_p, \operatorname{Im}\hat{q}_p$ and summing the four nonnegative covariances yields $\operatorname{Cov}_N(|\hat{q}_n|^2, |\hat{q}_p|^2) \ge 0$. Differentiating $\Sigma_N(\omega_n) = \mathbb{E}_N[|\hat{q}_n|^2]$ with respect to $K_p$ gives
$$\frac{\partial \Sigma_N(\omega_n)}{\partial K_p} = \frac{1}{2} G_0(\omega_p)^2 \, \operatorname{Cov}_N\bigl(|\hat{q}_n|^2, |\hat{q}_p|^2\bigr) \ge 0.$$
Passing to the continuum limit $N \to \infty$ (as $z = E_J\Delta\tau \to 0$, $Z_N \to Z_\beta$ and $\Sigma_N(\omega_n) \to \Sigma_\beta(\omega_n)$ by dominated convergence) yields $\operatorname{Cov}_\beta^{\mathrm{CG}}(|\hat{\rho}_n|^2, |\hat{\rho}_p|^2) \ge 0$ and the stated monotonicity of $\Sigma_\beta(\omega_n)$ in $\alpha$ and $E_C$ (and under any pointwise increase of $K_p$).

**Part 4.** For $0 < \alpha_1 \le \alpha_2$ at fixed $(E_J, E_C, \beta)$, Part 3 gives $\Sigma_\beta(\omega_n; \alpha_1) \le \Sigma_\beta(\omega_n; \alpha_2)$. By Theorem 1(2),
$$1 - \frac{\mu_\beta(\omega_n; \alpha_1)}{\mu_\beta^{(0)}(\omega_n; \alpha_1)} = \frac{\Sigma_\beta(\omega_n; \alpha_1)}{K(\omega_n; \alpha_1)} \le \frac{K(\omega_n; \alpha_2)}{K(\omega_n; \alpha_1)} \left(1 - \frac{\mu_\beta(\omega_n; \alpha_2)}{\mu_\beta^{(0)}(\omega_n; \alpha_2)}\right),$$
where $\mu_\beta^{(0)}(\omega_n; \alpha) = (1 + \pi\omega_n/(\alpha E_C))^{-1} \to 1$ and $K(\omega_n; \alpha_2)/K(\omega_n; \alpha_1) \to \alpha_2/\alpha_1$ as $\beta \to \infty$ then $\omega \downarrow 0$. Taking $\limsup$ (for $\mu_-$) and $\liminf$ (for $\mu_+$) yields $1 - \mu_\pm(\alpha_1, \gamma) \le (\alpha_2/\alpha_1)(1 - \mu_\pm(\alpha_2, \gamma))$. Setting $\alpha_I(\gamma) := \sup\{\alpha > 0 : \mu_-(\alpha, \gamma) = 1\}$ and $\alpha_S(\gamma) := \inf\{\alpha > 0 : \mu_+(\alpha, \gamma) = 0\}$ completes the proof. $\square$

---

## Theorem 3 (Exact Finite-Cutoff Equivalence for Beyond (b) and Order-of-Limits / Finite-Bath Sharpness)

**Statement.** Consider the bath with finite UV cutoff $\omega_c \in (0, \infty)$ from Beyond (b) (Altimiras et al. [2]):
$$K_{\omega_c}(\omega_n; \alpha, E_C) := \frac{\alpha |\omega_n|}{2\pi (1 + |\omega_n|/\omega_c)} + \frac{\omega_n^2}{2 E_C},$$
with dimensionless cutoff ratio $\kappa := \omega_R / \omega_c = \alpha E_C / (\pi \omega_c) > 0$, and corresponding mobility limits $\mu_\pm^{(\omega_c)}(\alpha, E_J, E_C)$.

1. **(Exact Sum-of-Squares Kernel Sandwich).** For every $\omega_n \neq 0$, every $\omega_c \in (0, \infty)$, and every $u \in [0, 1)$ satisfying $\kappa(1-u)^2 < 1$,
   $$K\bigl(\omega_n; (1-u^2)\alpha, E_C'(\omega_c, u)\bigr) \le K_{\omega_c}(\omega_n; \alpha, E_C) \le K(\omega_n; \alpha, E_C), \qquad E_C'(\omega_c, u) := \frac{E_C}{1 - \kappa(1-u)^2} > E_C.$$
   Moreover, across all $\omega_n \neq 0$, $\inf_{n \neq 0} K_{\omega_c}(\omega_n)/K(\omega_n) \ge \lambda(\kappa) := (1 + 2\sqrt{\kappa})/(1+\sqrt{\kappa})^2 \in (0, 1)$.
2. **(Unconditional Insulator Persistence and Same-$\alpha$ Equivalence for $\omega_c > \omega_R$).**
   - For **every** $\omega_c \in (0, \infty)$ and every $(\alpha, E_J, E_C)$:
     $$\mu_-^{(\omega_c)}(\alpha, E_J, E_C) \ge \mu_-^{(\infty)}(\alpha, E_J / E_C), \qquad \mu_+^{(\omega_c)}(\alpha, E_J, E_C) \ge \mu_+^{(\infty)}(\alpha, E_J / E_C).$$
     In particular, **a finite bath cutoff can never destroy an insulating phase** in the mobility $\mu$: $\mathcal{I}(\infty) \subseteq \mathcal{I}(\omega_c)$ for every $\omega_c \in (0, \infty)$.
   - For **every** $\omega_c > \omega_R = \alpha E_C / \pi$ ($\kappa < 1$), taking $u = 0$ gives the exact same-$\alpha$ sandwich:
     $$\mu_-^{(\infty)}(\alpha, \gamma) \le \mu_-^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\infty)}\!\bigl(\alpha, (1 - \kappa)\gamma\bigr).$$
   - Conditional on Task (P) at $\omega_c = \infty$: for all $\omega_c \in (0, \infty)$, $\alpha < 1 \Rightarrow \mu_-^{(\omega_c)} = 1$; and for all $\alpha > 1$ and $\omega_c > \frac{\alpha E_C}{\pi}(1 - \sqrt{1-1/\alpha})^2$, $\mu_+^{(\omega_c)} = 0$.
3. **(Finite-Mode Bath & Order-of-Limits Sharpness).**
   - If the Ohmic bath is replaced by any finite collection of $M < \infty$ harmonic oscillators with frequencies $\Omega_k > 0$ and couplings $c_k$, then $K_{\mathrm{fin}}(\omega) = \frac{\omega^2}{2 E_C} + \sum_{k=1}^M \frac{c_k^2 \omega^2}{\omega^2 + \Omega_k^2} = \frac{\omega^2}{2 E_{C,\mathrm{eff}}} + O(\omega^4)$ with $E_{C,\mathrm{eff}} := \bigl(E_C^{-1} + 2\sum_{k=1}^M c_k^2/\Omega_k^2\bigr)^{-1} < E_C$. At $E_J = 0$, $\frac{\alpha\omega}{2\pi} K_{\mathrm{fin}}(\omega)^{-1} \sim \frac{\alpha E_{C,\mathrm{eff}}}{\pi\omega} \to +\infty$ as $\omega \downarrow 0$, violating $\mu \le 1$.
   - Taking $\omega = 0$ ($n = 0$) before $\beta \to \infty$ gives $\Sigma_\beta(0) = 0$ identically by Theorem 1(1), whereas in any superconducting regime $\lim_{\omega\downarrow 0}\lim_{\beta\to\infty} \Sigma_\beta(\omega_n)/K_n = 1$; thus $\beta \to \infty$ and $\omega \downarrow 0$ do not commute.

### Proof of Theorem 3

**Part 1.** Set $t := |\omega_n| / \omega_c > 0$. The upper bound $K_{\omega_c}(\omega_n) \le K(\omega_n)$ is immediate since $(1+t)^{-1} \le 1$. For the lower bound, note that
$$\frac{K_{\omega_c}(\omega_n; \alpha, E_C) - K\bigl(\omega_n; (1-u^2)\alpha, E_C'(\omega_c, u)\bigr)}{\alpha |\omega_n| / (2\pi)} = \frac{1}{1+t} - (1-u^2) + (1-u)^2 t = \frac{\bigl((1-u)t - u\bigr)^2}{1+t} \ge 0,$$
since $\frac{1}{2 E_C} - \frac{1}{2 E_C'} = \frac{\kappa(1-u)^2}{2 E_C} = \frac{\alpha (1-u)^2}{2\pi \omega_c}$. For the global ratio bound, set $x := |\omega_n|/\omega_R > 0$ and $s := \sqrt{\kappa} > 0$:
$$\frac{K_{\omega_c}(\omega_n)}{K(\omega_n)} - \frac{1+2s}{(1+s)^2} = 1 - \frac{s^2 x}{(1+x)(1+s^2 x)} - \frac{1+2s}{(1+s)^2} = \frac{s^2 (s x - 1)^2}{(1+s)^2 (1+x)(1+s^2 x)} \ge 0.$$

**Part 2.** By Theorem 2(2) (Ginibre monotonicity under pointwise changes of the quadratic kernel $K_p$), $K_{\omega_c}(\omega_n) \le K(\omega_n)$ implies $\langle |\varphi_n|^2 \rangle_{\beta, \omega_c} \ge \langle |\varphi_n|^2 \rangle_{\beta, \infty}$ for all $n \neq 0$, hence $\mu_\pm^{(\omega_c)}(\alpha, E_J, E_C) \ge \mu_\pm^{(\infty)}(\alpha, \gamma)$. For $\kappa < 1$, taking $u = 0$ in Part 1 gives $K(\omega_n; \alpha, E_C/(1-\kappa)) \le K_{\omega_c}(\omega_n; \alpha, E_C)$ for all $n \neq 0$, so Ginibre monotonicity yields $\langle |\varphi_n|^2 \rangle_{\beta, \omega_c} \le \langle |\varphi_n|^2 \rangle_{\beta, \infty}(\alpha, E_J, E_C/(1-\kappa))$, giving $\mu_+^{(\omega_c)}(\alpha, E_J, E_C) \le \mu_+^{(\infty)}(\alpha, (1-\kappa)\gamma)$. For general $\kappa > 0$ and $\alpha > 1$, choose $u = \sqrt{1 - (1+\delta)/\alpha}$ with $\delta > 0$ small enough that $\kappa(1-u)^2 < 1$ (possible whenever $\omega_c > \frac{\alpha E_C}{\pi}(1 - \sqrt{1-1/\alpha})^2$); then $(1-u^2)\alpha = 1 + \delta > 1$, so $\mu_+^{(\omega_c)}(\alpha, E_J, E_C) \le \frac{1}{1-u^2} \mu_+^{(\infty)}(1+\delta, E_J/E_C') = 0$ under Task (P).

**Part 3.** Direct algebraic expansion of $\frac{\omega^2}{\omega^2 + \Omega_k^2} = \frac{\omega^2}{\Omega_k^2} - \frac{\omega^4}{\Omega_k^2(\omega^2 + \Omega_k^2)}$ gives $K_{\mathrm{fin}}(\omega) = \frac{\omega^2}{2 E_{C,\mathrm{eff}}} - \sum_{k=1}^M \frac{c_k^2 \omega^4}{\Omega_k^2(\omega^2+\Omega_k^2)}$ with $0 < E_{C,\mathrm{eff}} < E_C$, and the $\omega \downarrow 0$ limit at $E_J = 0$ follows immediately. The non-commutativity of $\omega \to 0$ and $\beta \to \infty$ is immediate from Theorem 1(1) and 1(3). $\square$

---

## Theorem 4 (Second-Order Small-$E_J$ Infrared Trichotomy, Formal Weak-Coupling Slope at $\alpha = 1$, and Bogoliubov–SCHA Variational Structure)

*Revision 2 (2026-12-28).* Part 1 now restricts the IR-relevant case to $1 < \alpha < 2$ (for $\alpha \ge 2$ the zero-temperature second-order self-energy is infinite and no finite $c_\alpha$ exists), and the expansion of $\mu(1, \gamma)$ is labelled as formal second-order perturbation theory, not a theorem. The coefficient is compared with Paris et al. [8, Eqs. (17)-(18)]. See `REVISIONS.md`.

**Statement.**

1. **(Free-Propagator Asymptotics and Second-Order Infrared Trichotomy).** In the $\beta \to \infty$ limit at $E_J = 0$, the phase-difference variance $D_0(\tau) := \lim_{\beta\to\infty} D_\beta(\tau)$, $D_\beta(\tau) := \mathbb{E}_0[(\xi(\tau)-\xi(0))^2]$, satisfies
   $$D_0(\tau) = \frac{4}{\alpha} \int_0^\infty \frac{1 - \cos u}{u (1 + u/(\omega_R \tau))}\, du = \frac{4}{\alpha} \Bigl(\ln(\omega_R \tau) + \gamma_E + O\bigl((\omega_R \tau)^{-2}\bigr)\Bigr) \qquad (\tau \to \infty),$$
   where $\gamma_E$ is the Euler–Mascheroni constant. Define the zero-temperature second-order self-energy coefficient
   $$\Sigma^{(2)}(\omega) := \frac{1}{2} \int_{-\infty}^\infty (1 - \cos(\omega\tau)) e^{-D_0(\tau)/2}\, d\tau = \int_0^\infty (1 - \cos(\omega\tau)) e^{-D_0(\tau)/2}\, d\tau \in (0, +\infty],$$
   i.e. the coefficient of $E_J^2$ in $\Sigma$ computed with the Gaussian ($E_J = 0$) measure at $\beta = \infty$. At fixed $\beta$ one has rigorously $\lim_{E_J \downarrow 0} E_J^{-2} \Sigma_\beta(\omega_n) = \Sigma^{(2)}_\beta(\omega_n) := \frac{1}{2} \int_0^\beta (1 - \cos(\omega_n\tau)) e^{-D_\beta(\tau)/2}\, d\tau$. Identifying $\Sigma^{(2)}$ with $\lim_{E_J \downarrow 0} E_J^{-2} \lim_{\beta\to\infty} \Sigma_\beta$ would require interchanging $E_J \downarrow 0$ with $\beta \to \infty$, which is **not** proved here. As $\omega \downarrow 0$, $\Sigma^{(2)}$ obeys the infrared trichotomy:
   - **$\alpha < 1$ (IR-irrelevant):** $\Sigma^{(2)}(\omega) / K(\omega) = O\bigl(\omega^{\min(1, \, 2/\alpha - 2)}\bigr) \to 0$ (specifically $O(\omega)$ for $\alpha < 2/3$, $O(\omega\ln(1/\omega))$ for $\alpha = 2/3$, and $O(\omega^{2/\alpha - 2})$ for $2/3 < \alpha < 1$).
   - **$\alpha = 1$ (marginal):**
     $$\lim_{\omega\downarrow 0} \frac{E_J^2 \, \Sigma^{(2)}(\omega)}{K(\omega)} = \pi^4 e^{-2\gamma_E} \gamma^2 \in (0, \infty).$$
     **Formal consequence (second-order perturbation theory; not proved).** Inserting this coefficient into $\mu = 1 - \Sigma/K + \dots$ suggests the weak-coupling slope $\mu(1, \gamma) = 1 - \pi^4 e^{-2\gamma_E} \gamma^2 + O(\gamma^4)$ on the critical line of Beyond (a). We do **not** prove this expansion: no remainder bound uniform in $\beta$ and $\omega$ is established, so neither the interchange of $E_J \downarrow 0$ with the ordered limits ($\beta \to \infty$, then $\omega \downarrow 0$) nor the size of the remainder is controlled. The same coefficient appears in Paris et al. [8, Eqs. (17)-(18)], where $\mu = \cos^2(\pi g/2)$ and $g \simeq \frac{\pi}{2 e^{\gamma_E}} \frac{E_J}{E_C^{[8]}}$ for $E_J \ll E_C^{[8]}$, with $H = 4E_C^{[8]}\hat{N}^2 - E_J\cos\hat{\varphi} + \dots$, i.e. $E_C^{[8]} = e^2/(2C)$. Since $E_C = (2e)^2/(2C) = 4E_C^{[8]}$ here, $1 - \cos^2(\pi g/2) = (\pi g/2)^2 + O(g^4) = \frac{\pi^4}{16} e^{-2\gamma_E} (E_J/E_C^{[8]})^2 + O(g^4) = \pi^4 e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$. This agreement rests on the boundary-CFT identification of [8] and is likewise not a proof.
   - **$1 < \alpha < 2$ (IR-relevant):** $\Sigma^{(2)}(\omega) / K(\omega) = c_\alpha \omega^{2/\alpha - 2}(1 + o(1)) \to +\infty$ with divergence exponent $2 - 2/\alpha \in (0, 1)$ and finite constant
     $$c_\alpha = \frac{2\pi}{\alpha} e^{-2\gamma_E/\alpha} \omega_R^{-2/\alpha} J(\alpha), \qquad J(\alpha) := \int_0^\infty (1 - \cos s)\, s^{-2/\alpha}\, ds = \frac{\pi}{2\,\Gamma(2/\alpha)\sin\bigl(\frac{\pi}{2}(\frac{2}{\alpha} - 1)\bigr)} \in (0, \infty).$$
   - **$\alpha \ge 2$ (second order infinite):** $\Sigma^{(2)}(\omega) = +\infty$ for every $\omega > 0$, because $(1 - \cos s)\, s^{-2/\alpha}$ is not integrable at $s = \infty$ when $2/\alpha \le 1$; no finite $c_\alpha$ exists. At finite $\beta$, $0 \le \Sigma^{(2)}_\beta(\omega_n) \le \beta$ is finite, and for fixed $\omega > 0$ and $n = \lceil \beta\omega/(2\pi) \rceil$ one has $\liminf_{\beta\to\infty} \Sigma^{(2)}_\beta(\omega_n) = +\infty$. The IR-relevance of the cosine for $\alpha \ge 2$ is therefore visible only as this growth at finite $\beta$, not as a finite power law.
2. **(Exact Bogoliubov–SCHA Free-Energy Bound and Mechanism of Bent Variational Lines).** For every $\alpha > 0, E_J > 0, E_C > 0$, the zero-temperature free energy density $f(\alpha, E_J, E_C) := \lim_{\beta\to\infty} \beta^{-1} \ln Z_\beta$ satisfies the exact Gaussian variational lower bound
   $$f(\alpha, E_J, E_C) \ge \sup_{m > 0} \Phi_{\mathrm{var}}(m), \qquad \Phi_{\mathrm{var}}(m) := E_J e^{-\sigma^2(m)/2} - I_{\mathrm{KL}}(m),$$
   where $\sigma^2(m) = \int_{-\infty}^\infty \frac{d\omega}{2\pi} (K(\omega)+m)^{-1}$ and $I_{\mathrm{KL}}(m) = \frac{1}{2} \int_{-\infty}^\infty \frac{d\omega}{2\pi} \bigl[\ln(1 + m/K(\omega)) - \frac{m}{K(\omega)+m}\bigr]$. For $0 < m < \alpha \omega_R / 8$, $\sigma^2(m)$ evaluates in closed form via the roots $\omega_\pm = \frac{1}{2}(\omega_R \mp \sqrt{\omega_R^2 - 8 E_C m})$:
   $$\sigma^2(m) = \frac{2 E_C}{\pi(\omega_- - \omega_+)} \ln\left(\frac{\omega_-}{\omega_+}\right) = \frac{2}{\alpha} \ln\left(\frac{\alpha^2 E_C}{2\pi^2 m}\right) + o(1) \qquad (m \downarrow 0).$$
   Moreover, $I_{\mathrm{KL}}'(m) = -\frac{m}{2} (\sigma^2)'(m) > 0$, so stationary points of $\Phi_{\mathrm{var}}$ satisfy $m = E_J e^{-\sigma^2(m)/2}$. This equation has a positive solution $m_* > 0$ for **every** $\gamma > 0$ when $\alpha > 1$, for $\gamma > (2\pi^2)^{-1}$ when $\alpha = 1$, and only above a **bent** threshold $\gamma > \gamma_{\mathrm{SCHA}}(\alpha) > 0$ when $\alpha < 1$ — explaining mathematically why Gaussian variational approximations produce a bent critical curve even though Theorem 1(4) proves $f(\alpha, E_J, E_C) > 0$ everywhere.

### Proof of Theorem 4

**Part 1.** At $E_J = 0$, $D_\beta(\tau) = \frac{1}{\beta}\sum_{n \neq 0} \frac{2(1-\cos(\omega_n\tau))}{K(\omega_n)} \to 2 \int_{-\infty}^\infty \frac{d\omega}{2\pi} \frac{1-\cos(\omega\tau)}{K(\omega)} = \frac{4}{\alpha} \int_0^\infty \frac{1-\cos u}{u(1+u/(\omega_R\tau))}\, du$ as $\beta \to \infty$ for each fixed $\tau$ (Riemann sums of the continuous even function $2(1-\cos(\omega\tau))/K(\omega)$, which is $O(|\omega|)$ at $0$ and bounded by the decreasing integrable majorant $4/K(\omega)$ for $|\omega| \ge 1$). Write $\frac{1}{u(1+u/R)} = \frac{1}{u} - \frac{1}{u+R}$ ($R := \omega_R \tau$). For $A > 0$,
$$\int_0^A \frac{1-\cos u}{u}\, du - \int_0^A \frac{1-\cos u}{u+R}\, du = \bigl(\ln A + \gamma_E - \operatorname{Ci}(A)\bigr) - \ln\frac{A+R}{R} + \int_0^A \frac{\cos u}{u+R}\, du,$$
and letting $A \to \infty$ ($\operatorname{Ci}(A) \to 0$) gives $\int_0^\infty \frac{1-\cos u}{u(1+u/R)}\, du = \ln R + \gamma_E + g(R)$ with $g(R) := \int_0^\infty \frac{\cos u}{u+R}\, du$. Integrating by parts, $g(R) = \int_0^\infty \frac{\sin u}{(u+R)^2}\, du = \frac{1}{R^2} - 2\int_0^\infty \frac{\cos u}{(u+R)^3}\, du$, so $|g(R)| \le 1/R$ and $|g(R)| \le 2/R^2$. Hence $D_0(\tau) = \frac{4}{\alpha}(\ln(\omega_R\tau) + \gamma_E + g(\omega_R\tau))$, $e^{-D_0(\tau)/2} = e^{-2\gamma_E/\alpha}(\omega_R\tau)^{-2/\alpha} e^{-2g(\omega_R\tau)/\alpha}$, the function $h(\tau) := \tau^{2/\alpha} e^{-D_0(\tau)/2}$ is continuous and bounded on $(0, \infty)$ with $h(\tau) \to e^{-2\gamma_E/\alpha}\omega_R^{-2/\alpha}$ as $\tau \to \infty$, and $e^{-D_0(\tau)/2} \ge e^{-2(\gamma_E+1)/\alpha}(\omega_R\tau)^{-2/\alpha}$ for $\omega_R\tau \ge 1$.

At $E_J = 0$, $\langle \sin\varphi(\tau)\sin\varphi(0) \rangle_0 = \frac{1}{2} e^{-D_\beta(\tau)/2}$. At fixed $\beta$ the weight $e^{V}$ satisfies $|V| \le \beta E_J$, so $\langle \cdot \rangle_\beta \to \langle \cdot \rangle_0$ on bounded observables as $E_J \downarrow 0$ (dominated convergence), which gives $\lim_{E_J\downarrow 0} E_J^{-2}\Sigma_\beta(\omega_n) = \Sigma^{(2)}_\beta(\omega_n) \le \beta$. For $\Sigma^{(2)}(\omega)$ itself:
- For $\alpha < 2/3$, $\int_0^\infty \tau^2 e^{-D_0(\tau)/2}\, d\tau < \infty$, so $1 - \cos(\omega\tau) \le \frac{1}{2}\omega^2\tau^2$ gives $\Sigma^{(2)}(\omega) = O(\omega^2)$ and $\Sigma^{(2)}(\omega)/K(\omega) = O(\omega)$.
- For $2/3 < \alpha < 2$ (including $\alpha = 1$), the substitution $s = \omega\tau$ gives $\Sigma^{(2)}(\omega) = \omega^{2/\alpha - 1} \int_0^\infty (1-\cos s)\, s^{-2/\alpha}\, h(s/\omega)\, ds$. The integrand is dominated by $\|h\|_\infty (1-\cos s)\, s^{-2/\alpha}$, which is integrable on $(0,\infty)$ exactly when $2/3 < \alpha < 2$: near $0$ it is at most $\frac{1}{2}s^{2-2/\alpha}$ (integrable iff $2 - 2/\alpha > -1$), and near $\infty$ it is at most $2 s^{-2/\alpha}$ (integrable iff $2/\alpha > 1$). Dominated convergence yields $\Sigma^{(2)}(\omega) = \omega^{2/\alpha - 1}\bigl(e^{-2\gamma_E/\alpha}\omega_R^{-2/\alpha} J(\alpha) + o(1)\bigr)$. Integrating by parts and using $\int_0^\infty s^{a-1}\sin s\, ds = \Gamma(a)\sin(\pi a/2)$ ($-1 < a < 1$) with $a = 2 - 2/\alpha$, then the reflection formula, gives the stated closed form of $J(\alpha)$; at $\alpha = 1$, $J(1) = \int_0^\infty \frac{1-\cos s}{s^2}\, ds = \frac{\pi}{2}$. Dividing by $K(\omega) = \frac{\alpha\omega}{2\pi}(1 + \omega/\omega_R)$ gives $O(\omega^{2/\alpha-2}) \to 0$ for $2/3 < \alpha < 1$ and $c_\alpha\omega^{2/\alpha-2}(1+o(1)) \to +\infty$ for $1 < \alpha < 2$. For $\alpha = 1$, $\Sigma^{(2)}(\omega) = \frac{\pi e^{-2\gamma_E}}{2\omega_R^2}\omega(1 + o(1))$, and dividing by $K(\omega) \sim \omega/(2\pi)$ with $\omega_R = E_C/\pi$ yields $\frac{E_J^2 \Sigma^{(2)}(\omega)}{K(\omega)} \to \frac{\pi^2 e^{-2\gamma_E}}{\omega_R^2} E_J^2 = \pi^4 e^{-2\gamma_E} \gamma^2$. (The case $\alpha = 2/3$ is the same computation with a logarithmic factor.) The expansion of $\mu(1, \gamma)$ stated after this limit is only the formal second-order consequence and is not part of what is proved.
- For $\alpha \ge 2$, set $p := 2/\alpha \le 1$. By the lower bound on $e^{-D_0/2}$, $\Sigma^{(2)}(\omega) \ge e^{-2(\gamma_E+1)/\alpha}\omega_R^{-p}\omega^{p-1} \int_{s_0}^\infty (1-\cos s)\, s^{-p}\, ds$ with $s_0 := \omega/\omega_R$. For every integer $k \ge k_0 := \lceil \max(s_0, 1)/(2\pi) \rceil$, on $[2\pi k, 2\pi(k+1)]$ we have $s \ge 1$, so $s^{-p} \ge s^{-1} \ge (2\pi(k+1))^{-1}$, and $\int_{2\pi k}^{2\pi(k+1)} (1-\cos s)\, ds = 2\pi$; summing, $\int_{s_0}^\infty (1-\cos s)\, s^{-p}\, ds \ge \sum_{k \ge k_0} \frac{1}{k+1} = +\infty$. Hence $\Sigma^{(2)}(\omega) = +\infty$ and no finite $c_\alpha$ exists. At finite $\beta$, $\Sigma^{(2)}_\beta(\omega_n) \le \beta$; as $\beta \to \infty$ with $n = \lceil\beta\omega/(2\pi)\rceil$, $\omega_n \to \omega$ and $D_\beta(\tau) \to D_0(\tau)$ pointwise, so Fatou's lemma applied to the nonnegative integrands $\frac{1}{2}(1-\cos(\omega_n\tau)) e^{-D_\beta(\tau)/2}\mathbf{1}_{[0,\beta)}(\tau)$ gives $\liminf_{\beta\to\infty}\Sigma^{(2)}_\beta(\omega_n) \ge \frac{1}{2}\Sigma^{(2)}(\omega) = +\infty$.

**Part 2.** By the Gibbs–Bogoliubov variational principle, for the trial product measure $\mathbb{Q}_{m, \delta} = \mathrm{Unif}[-\delta, \delta](dc) \otimes d\mu_m^\beta(\xi)$ (where $\mu_m^\beta$ is centered Gaussian with variance $(K_n + m)^{-1}$),
$$\frac{1}{\beta} \ln Z_\beta \ge E_J \frac{\sin\delta}{\delta} \exp\left(-\frac{1}{2\beta} \sum_{n \neq 0} \frac{1}{K_n + m}\right) - \frac{1}{2\beta} \sum_{n \neq 0} \left[\ln\left(1 + \frac{m}{K_n}\right) - \frac{m}{K_n + m}\right] - \frac{1}{\beta} \ln\frac{\pi}{\delta}.$$
Letting $\beta \to \infty$ (Riemann sums converge since $K(\omega)^{-1} = O(\omega^{-2})$ at $\infty$ and $\ln(1 + m/K(\omega)) = O(\ln(1/\omega))$ is integrable at $0$) and then $\delta \downarrow 0$ yields $f(\alpha, E_J, E_C) \ge \Phi_{\mathrm{var}}(m)$. For $0 < m < \alpha\omega_R/8$, $K(\omega) + m = \frac{1}{2E_C}(\omega + \omega_+)(\omega + \omega_-)$ for $\omega > 0$, so partial fractions give $\sigma^2(m) = \frac{2E_C}{\pi(\omega_- - \omega_+)} \ln(\omega_- / \omega_+)$. Differentiating under the integral sign using $\frac{d}{dm}[\ln(1 + m/K) - m/(K+m)] = \frac{m}{(K+m)^2} = -m \frac{d}{dm}(K+m)^{-1}$ gives $I_{\mathrm{KL}}'(m) = -\frac{m}{2}(\sigma^2)'(m)$, so $\Phi_{\mathrm{var}}'(m) = \frac{1}{2}(m - E_J e^{-\sigma^2(m)/2}) (\sigma^2)'(m)$. Since $(\sigma^2)'(m) < 0$ and $E_J e^{-\sigma^2(m)/2} / m \sim E_J (2\pi^2 / (\alpha^2 E_C))^{1/\alpha} m^{1/\alpha - 1}$ as $m \downarrow 0$, the three regimes $\alpha > 1$, $\alpha = 1$, and $\alpha < 1$ follow immediately. $\square$

---

## Theorem 5 (Exact Discrete-Gaussian Poisson-Summation Duality, Exact $\alpha = 1$ Self-Dual Mobility $\mu = 1/2$, and Ginibre Pinned-Chain Comparison)

**Statement.**

1. **(Exact Mode-by-Mode Poisson-Summation Duality Sum Rule).** Let $N \ge 2$ and let $\tilde{K} = (\tilde{K}_1, \dots, \tilde{K}_{N-1})$ be any symmetric ($\tilde{K}_{N-n} = \tilde{K}_n > 0$) Fourier kernel on the periodic discrete Gaussian chain $m \in \mathbb{Z}^N$ with $m_0 = 0$ and action $S_{\mathrm{DG}}(m) = \frac{1}{2}\sum_{n=1}^{N-1} \tilde{K}_n |\hat{m}_n|^2$, where $\hat{m}_n = N^{-1/2}\sum_{j=0}^{N-1} e^{2\pi i n j / N} m_j$. Define the dual height kernel
   $$\tilde{K}_n^{\mathrm{dual}} := \frac{16\pi^2 \sin^2(\pi n / N)}{\tilde{K}_n} \qquad (n = 1, \dots, N-1).$$
   Then for **every** $N \ge 2$ and **every** mode $n \in \{1, \dots, N-1\}$,
   $$\tilde{K}_n \langle |\hat{m}_n|^2 \rangle_{\tilde{K}} \;+\; \tilde{K}_n^{\mathrm{dual}} \langle |\widehat{\tilde{m}}_n|^2 \rangle_{\tilde{K}^{\mathrm{dual}}} \;=\; 1.$$
2. **(Exact Self-Dual Ohmic Witness and $\mu = 1/2$ at $\alpha = 1$).** For the Ohmic self-dual kernel $\tilde{K}_n^{\mathrm{sd}}(\alpha) := 4\pi \alpha \sin(\pi n / N)$ (whose infrared scaling $\tilde{K}_n^{\mathrm{sd}}(\alpha) \sim 2\pi \alpha (a |\omega_n|)$ matches the exact PC-90877 Ohmic action $\frac{1}{2} (2\pi)^2 a \frac{\alpha|\omega_n|}{2\pi} |\hat{m}_n|^2$ for $\varphi(ja) = 2\pi m_j$), we have $\bigl(\tilde{K}^{\mathrm{sd}}(\alpha)\bigr)^{\mathrm{dual}} = \tilde{K}^{\mathrm{sd}}(1/\alpha)$ identically. Therefore, writing $\mu_N^{\mathrm{sd}}(\omega_n; \alpha) := \tilde{K}_n^{\mathrm{sd}}(\alpha) \langle |\hat{m}_n|^2 \rangle_{\tilde{K}^{\mathrm{sd}}(\alpha)}$:
   $$\mu_N^{\mathrm{sd}}(\omega_n; \alpha) + \mu_N^{\mathrm{sd}}(\omega_n; 1/\alpha) = 1 \qquad (\forall N \ge 2, \ 1 \le n \le N-1, \ \alpha > 0),$$
   and at the self-dual point $\alpha = 1$:
   $$\mu_N^{\mathrm{sd}}(\omega_n; 1) = \frac{1}{2} \qquad \text{identically for every } N \ge 2 \text{ and every } 1 \le n \le N-1.$$
   Consequently, in the ordered limits $N \to \infty$ then $\omega \downarrow 0$, $\mu_+^{\mathrm{sd}}(\alpha) + \mu_-^{\mathrm{sd}}(1/\alpha) = 1$, so $\mu_-^{\mathrm{sd}}(1/\alpha) = 1 \iff \mu_+^{\mathrm{sd}}(\alpha) = 0$.
3. **(Rigorous Ginibre Pinned-Chain Lower Bound for Continuum PC-90877).** For any lattice spacing $a = \beta / N > 0$ and any $\lambda > 0$, adding the ferromagnetic pinning potential $+\lambda \sum_{j=0}^{N-1} \cos\varphi(ja)$ to $-S[\varphi]$ decreases $\langle |\varphi_n|^2 \rangle_\beta$ by Ginibre's inequality. Letting $\lambda \to +\infty$ pins $\varphi(ja) = 2\pi m_j \in 2\pi\mathbb{Z}$ and yields the lower bound
   $$\langle |\varphi_n|^2 \rangle_{\beta, E_J} \ge \langle |\varphi_n|^2 \rangle_{\beta, \text{pinned}(a, E_J)},$$
   where the pinned integer chain $m \in \mathbb{Z}^N$ ($m_0 = 0$) has exact effective action $S_{\mathrm{eff}}(m) = \frac{1}{2}(2\pi)^2 m^T \mathcal{K}_a m - \ln W_a(m; E_J, E_C)$, with $\mathcal{K}_a = G_a^{-1}$ the exact Schur complement of $G_0$ on the lattice $\{ja\}$ and $W_a(m; E_J, E_C) = \mathbb{E}_\zeta\bigl[\exp(E_J \int_0^\beta \cos(\xi_{\mathrm{harm}}(\tau; m) + \zeta(\tau))\, d\tau)\bigr]$ the short-range bridge weight.

### Proof of Theorem 5

**Part 1.** Applying the $(N-1)$-dimensional Poisson summation formula to $Z(\tilde{K}) = \sum_{m \in \mathbb{Z}^N, \, m_0 = 0} \exp(-\frac{1}{2} \sum_{n=1}^{N-1} \tilde{K}_n |\hat{m}_n|^2)$ (on the lattice $\{m \in \mathbb{Z}^N : m_0 = 0\}$, whose dual lattice in $\mathbb{R}^N / \mathbb{R}\mathbf{1}$ is $\{q \in \mathbb{Z}^N : \sum_{j=0}^{N-1} q_j = 0\}$) gives
$$Z(\tilde{K}) = \left(\prod_{n=1}^{N-1} \sqrt{\frac{2\pi}{\tilde{K}_n}}\right) \sum_{\substack{q \in \mathbb{Z}^N \\ \sum q_j = 0}} \exp\left(-\frac{1}{2} \sum_{n=1}^{N-1} \frac{4\pi^2}{\tilde{K}_n} |\hat{q}_n|^2\right).$$
Define the discrete gradient map $\Delta : \{\tilde{m} \in \mathbb{Z}^N : \tilde{m}_0 = 0\} \to \{q \in \mathbb{Z}^N : \sum_{j=0}^{N-1} q_j = 0\}$ by $q_j = \tilde{m}_j - \tilde{m}_{j-1}$ (indices $\bmod N$). In coordinates $(\tilde{m}_1, \dots, \tilde{m}_{N-1}) \mapsto (q_1, \dots, q_{N-1})$ (with $q_0 = -\sum_{j=1}^{N-1} q_j = -\tilde{m}_{N-1}$ automatically satisfied), $\Delta$ is lower-triangular with $1$'s on the diagonal, hence $\det(\Delta) = 1$ and $\Delta$ is a bijection with explicit prefix-sum inverse $\tilde{m}_j = \sum_{r=1}^j q_r$. Moreover, in Fourier space $\hat{q}_n = (1 - e^{2\pi i n / N}) \widehat{\tilde{m}}_n$, so $|\hat{q}_n|^2 = 4 \sin^2(\pi n / N) |\widehat{\tilde{m}}_n|^2$. Thus
$$Z(\tilde{K}) = \left(\prod_{n=1}^{N-1} \sqrt{\frac{2\pi}{\tilde{K}_n}}\right) Z(\tilde{K}^{\mathrm{dual}}), \qquad \tilde{K}_n^{\mathrm{dual}} = \frac{16\pi^2 \sin^2(\pi n / N)}{\tilde{K}_n}.$$
Differentiating $\ln Z(\tilde{K})$ with respect to $\tilde{K}_n$ (treating $\tilde{K}_n = \tilde{K}_{N-n}$ as a single parameter when $n \neq N/2$, which introduces an identical factor of $2$ on both sides and cancels) gives
$$-\frac{1}{2} \langle |\hat{m}_n|^2 \rangle_{\tilde{K}} = -\frac{1}{2 \tilde{K}_n} + \frac{1}{2} \frac{\tilde{K}_n^{\mathrm{dual}}}{\tilde{K}_n} \langle |\widehat{\tilde{m}}_n|^2 \rangle_{\tilde{K}^{\mathrm{dual}}}.$$
Multiplying by $-2\tilde{K}_n$ yields $\tilde{K}_n \langle |\hat{m}_n|^2 \rangle_{\tilde{K}} + \tilde{K}_n^{\mathrm{dual}} \langle |\widehat{\tilde{m}}_n|^2 \rangle_{\tilde{K}^{\mathrm{dual}}} = 1$.

**Part 2.** Immediate from Part 1 since $\frac{16\pi^2 \sin^2(\pi n/N)}{4\pi\alpha \sin(\pi n/N)} = \frac{4\pi}{\alpha} \sin(\pi n / N) = \tilde{K}_n^{\mathrm{sd}}(1/\alpha)$. At $\alpha = 1$, $2\mu_N^{\mathrm{sd}}(\omega_n; 1) = 1 \implies \mu_N^{\mathrm{sd}}(\omega_n; 1) = 1/2$.

**Part 3.** Adding $+\lambda \sum_{j=0}^{N-1} \cos\varphi(ja)$ to $-S[\varphi]$ is a ferromagnetic cosine perturbation; by Theorem 2(2) (Ginibre's inequality), $\langle |\varphi_n|^2 \rangle_{\beta, E_J, \lambda} \le \langle |\varphi_n|^2 \rangle_{\beta, E_J}$ for all $\lambda > 0$. As $\lambda \to +\infty$, the measure concentrates on $\{\varphi(ja) \in 2\pi\mathbb{Z} : 0 \le j \le N-1\}$ (with $c$ shifted so $\varphi(0) = 0$, i.e. $m_0 = 0$). Conditioning the Gaussian process $\xi$ on its lattice values $\xi(ja) = 2\pi m_j - c$ decomposes $\xi(\tau) = \xi_{\mathrm{harm}}(\tau; m) + \zeta(\tau)$ into the conditional mean (quadratic action $\frac{1}{2}(2\pi)^2 m^T \mathcal{K}_a m$ with $\mathcal{K}_a = G_a^{-1}$) plus an independent Gaussian bridge $\zeta$ vanishing at $\{ja\}$, yielding the stated effective action $S_{\mathrm{eff}}(m)$. $\square$

---

## Summary of Open Gaps Toward Task (P) and Milestones 1–2

1. **Main Task (P) & Milestones 1–2 remain OPEN:** Theorem 5(3) isolates the exact analytic obstruction noted in PC-90877: the pinned integer chain carries the short-range bridge weight $W_a(m; E_J, E_C)$, and controlling the infrared scaling of $\Sigma_\beta(\omega_n)/K_n$ uniformly in $\gamma = E_J/E_C$ for $1/2 < \alpha < 2$ (where no exact free-fermion comparison is known) remains open.
2. **Exact Verification:** Every algebraic identity, Rayleigh–Ritz witness, $U(1)$ Ward series, Gaussian IBP identity, Bessel-product factorization, duplicate-variable sum-of-squares covariance bound, finite-cutoff sum-of-squares sandwich, finite-bath renormalization, perturbative scaling exponent, convergence window $2/3 < \alpha < 2$ of the second-order scaling integral (with a divergence certificate for $\alpha \ge 2$), the $\alpha = 1$ coefficient conversion against [8], SCHA differential identity, and discrete-gradient Poisson-summation duality is independently verified in exact pure-rational arithmetic (`verify_certificate.py`: `19/19` positive checks + `15/15` negative controls, zero floats, zero `math` imports).

## References

- [2] C. Altimiras, D. Esteve, Ç. Girit, H. le Sueur, P. Joyez, "Absence of a dissipative quantum phase transition in Josephson junctions: Theory", arXiv:2312.14754v5 (2025).
- [7] R. Daviet, N. Dupuis, "Nature of the Schmid transition in a resistively shunted Josephson junction", *Phys. Rev. B* **108**, 184514 (2023), arXiv:2307.04835.
- [8] N. Paris, L. Giacomelli, R. Daviet, C. Ciuti, N. Dupuis, C. Mora, "Resilience of the quantum critical line in the Schmid transition", *Phys. Rev. B* **111**, 064509 (2025), arXiv:2407.01699 (v2 read: Eq. (1) for the convention $H = 4E_C\hat{N}^2 - E_J\cos\hat{\varphi} + \dots$, Eqs. (17)-(18) for $\mu = \cos^2(\pi g/2)$ and $g \simeq \frac{\pi}{2e^{\gamma}}\frac{E_J}{E_C}$ at $E_J \ll E_C$).
- [16] J. Ginibre, "General formulation of Griffiths' inequalities", *Commun. Math. Phys.* **16**, 310–328 (1970).
