# Partial Progress on PC-90872: Symmetry, Exact Fourier–Hodge Entropy Production, High-Temperature Reflection-Coupling Contraction, Linearized Spin-Wave Blindness, and Zero-Temperature Defect Dichotomy for the 2D Nonreciprocal XY Model

## 1. Exact Model Definition and Open-Status Statement

Let $L \ge 3$ and let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the periodic square lattice with $|\Lambda_L| = L^2$. Each site $x \in \Lambda_L$ carries a planar spin angle $\theta_x \in \mathbb{T} := \mathbb{R}/2\pi\mathbb{Z}$ with unit vector $\mathbf{p}(\theta) = (\cos\theta, \sin\theta) \in S^1$, and $E = \{\pm \mathbf{e}_1, \pm \mathbf{e}_2\}$ denotes the four nearest-neighbor unit lattice vectors with angles $\alpha_{\mathbf{a}} \in \{0, \pi/2, \pi, 3\pi/2\}$ ($\mathbf{a} = \mathbf{p}(\alpha_{\mathbf{a}})$). For $A \in (0, 1]$ and $T > 0$, the PC-90872 Langevin dynamics is the system of Itô SDEs on $\mathbb{T}^{\Lambda_L}$:
$$
d\theta_x = b_x(\theta)\,dt + \sqrt{2T}\,dW_x, \qquad b_x(\theta) := \sum_{\mathbf{a}\in E} \bigl[1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x)\bigr]\,\sin(\theta_{x+\mathbf{a}} - \theta_x),
$$
with independent standard Brownian motions $\{W_x\}_{x\in\Lambda_L}$. The Markov generator on $C^2(\mathbb{T}^{\Lambda_L})$ is
$$
\mathcal{L}_{A,T} f(\theta) = \sum_{x\in\Lambda_L} b_x(\theta)\,\partial_{\theta_x} f(\theta) + T \sum_{x\in\Lambda_L} \partial_{\theta_x}^2 f(\theta),
$$
with formal $L^2(\mathrm{Leb})$-adjoint (Fokker–Planck operator) $\mathcal{L}_{A,T}^* \rho = -\sum_{x\in\Lambda_L} \partial_{\theta_x}(b_x \rho) + T\sum_{x\in\Lambda_L} \partial_{\theta_x}^2 \rho$. Because $\mathbb{T}^{\Lambda_L}$ is a compact connected smooth manifold, $b \in C^\infty(\mathbb{T}^{\Lambda_L}; \mathbb{R}^{\Lambda_L})$, and the diffusion matrix $2T I$ is uniformly elliptic ($T > 0$), for every $(L, A, T)$ there is a unique stationary probability measure $\mu_L = \mu_{L;A,T}$ with strictly positive $C^\infty$ density $\rho_L(\theta)$ with respect to Lebesgue measure $d\theta$. Let $m(d\theta) = (2\pi)^{-L^2}\,d\theta$ denote normalized Lebesgue measure on $\mathbb{T}^{\Lambda_L}$. The order parameter is
$$
Q_L(A, T) := \mathbb{E}_{\mu_L}\!\left|L^{-2}\sum_{x\in\Lambda_L} e^{i\theta_x}\right|^2 \in [0, 1].
$$

**Explicit status of PC-90872 targets:**
- **Main Task** (whether there exist $A \in (0, 1]$ and $T > 0$ with $\liminf_{L\to\infty} Q_L(A, T) > 0$, or whether $\liminf_{L\to\infty} Q_L(A, T) = 0$ for all $A \in (0, 1]$ and $T > 0$): **REMAINS OPEN.**
- **Milestone 1** (long-lived order on $\mathbb{Z}^2$ up to $t = e^{c/T}$ as $T \to 0$): **REMAINS OPEN** (Theorem 3 proves unconditionally that linear spin-wave theory cannot resolve it and isolates the exact transverse Burgers quadratic nonlinearity responsible for any spin-wave suppression).
- **Milestone 2** (exponential decay of correlations at some $A \in (0, 1]$ and $T \in (0, 1/2]$): **REMAINS OPEN** (Theorem 2 proves the exact exponential-decay inequality uniformly in $L \ge 3$ in the explicit high-temperature regime $T > 8 + (4 + 2\sqrt{2})A$, with rational threshold $T > 8 + \frac{41}{6}A$).

Below we prove five unconditional, self-contained theorems directly on the exact PC-90872 model. Every algebraic identity, matrix computation, rational variance, Lipschitz bound, and exact finite-lattice witness is independently verified in exact `fractions.Fraction` arithmetic (zero floats) by `verify_certificate.py`.

---

## 2. Theorem 1: Joint $D_4$ Symmetry, $A \mapsto -A$ Parity, Exact Curl Obstruction, and Exact $L^2(m)$ Fourier–Hodge Entropy-Production Law

**Theorem 1.** *Let $L \ge 3$, $A \in (0, 1]$, and $T > 0$.*
1. *(Joint lattice–spin equivariance and $A$-parity).* The SDE and generator $\mathcal{L}_{A,T}$ are strictly equivariant under the full semidirect product $G_L = \Lambda_L \rtimes D_4$, where $h \in D_4 \subset O(2)$ acts on $\Lambda_L$ by $x \mapsto hx$ and on spins by $\mathbf{p}(h\cdot\theta) = h\,\mathbf{p}(\theta)$, i.e., $h\cdot\theta \equiv (\det h)\theta + \alpha_h \pmod{2\pi}$. Consequently, $\mu_{L;A,T}$ is $G_L$-invariant,
   $$
   \mathbb{E}_{\mu_L}[e^{im\theta_x}] = 0 \quad \forall m \not\equiv 0 \pmod{4}, \qquad \mathbb{E}_{\mu_L}[\sin(4k\theta_x)] = 0 \quad \forall k \in \mathbb{Z},
   $$
   and $Q_L(A, T) = L^{-2}\sum_{x\in\Lambda_L}\mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_0)]$. Continuous $SO(2)$ spin-rotation invariance is broken for every $A > 0$. Moreover, global spin inversion $\theta \mapsto \theta + \pi\mathbf{1}$ (without rotating $\Lambda_L$) conjugates the SDE at $(A, T)$ to $(-A, T)$, so $Q_L(-A, T) = Q_L(A, T)$, $\Sigma_L(-A, T) = \Sigma_L(A, T)$, and every odd derivative $\left.\partial_A^{2k+1} Q_L(A, T)\right|_{A=0} = 0$.
2. *(Exact curl obstruction and strict irreversibility).* For every directed nearest-neighbor edge $(x, x+\mathbf{a})$ ($\mathbf{a} \in E$),
   $$
   \omega_{x, x+\mathbf{a}}(\theta) := \frac{\partial b_x}{\partial \theta_{x+\mathbf{a}}} - \frac{\partial b_{x+\mathbf{a}}}{\partial \theta_x} = A\,\Bigl[\mathbf{a}\cdot\bigl(\mathbf{p}(\theta_x) + \mathbf{p}(\theta_{x+\mathbf{a}})\bigr)\Bigr]\cos(\theta_{x+\mathbf{a}} - \theta_x).
   $$
   In particular, $\omega_{x, x+\mathbf{e}_1}(0) = 2A \neq 0$, so the drift 1-form $\beta = \sum_x b_x\,d\theta_x$ is not closed ($d\beta \neq 0$), no smooth potential $H$ satisfies $b = -\nabla H$, and $\mu_{L;A,T}$ breaks detailed balance with strictly positive stationary entropy production rate
   $$
   \Sigma_L(A, T) := \frac{1}{T}\int_{\mathbb{T}^{\Lambda_L}} \sum_{x\in\Lambda_L} \frac{|J_x(\theta)|^2}{\rho_L(\theta)}\,d\theta = \frac{1}{T}\mathbb{E}_{\mu_L}[\|b\|_2^2] + \mathbb{E}_{\mu_L}[\nabla\cdot b] > 0,
   $$
   where $J_x = b_x\rho_L - T\partial_{\theta_x}\rho_L$ is the stationary probability current.
3. *(Exact Fourier–Hodge decomposition and high-temperature extensive entropy-production law).* The divergence of $b$ is a sum of exact eigenfunctions of the torus Laplacian $\Delta = \sum_{x\in\Lambda_L}\partial_{\theta_x}^2$:
   $$
   \partial_{\theta_x} b_x(\theta) = -\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x) - A\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}}).
   $$
   Consequently, $b$ admits the exact $L^2(m)$-orthogonal Hodge decomposition $b = \nabla v_1 + b_\perp$ with $\nabla\cdot b_\perp \equiv 0$,
   $$
   v_1(\theta) = \frac{1}{2}\sum_{x\in\Lambda_L}\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x) + \frac{A}{5}\sum_{x\in\Lambda_L}\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}}),
   $$
   $$
   (b_\perp)_x(\theta) = A\sum_{\mathbf{a}\in E}\!\left[\frac{1}{2}\sin(\theta_{x+\mathbf{a}} - \alpha_{\mathbf{a}}) + \frac{1}{10}\sin(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}}) + \frac{1}{5}\sin(\theta_x - 2\theta_{x+\mathbf{a}} + \alpha_{-\mathbf{a}})\right],
   $$
   with exact $L^2(m)$ norms
   $$
   \|b\|_{L^2(m)}^2 = (2 + A^2)L^2, \qquad \|\nabla v_1\|_{L^2(m)}^2 = \Bigl(2 + \frac{2}{5}A^2\Bigr)L^2, \qquad \|b_\perp\|_{L^2(m)}^2 = \frac{3}{5}A^2 L^2,
   $$
   and the exact high-temperature extensive entropy-production limit
   $$
   \lim_{T\to\infty}\frac{T}{L^2}\,\Sigma_L(A, T) = \frac{3}{5}A^2 \qquad \forall L \ge 3,\; A \in (0, 1].
   $$

### Proof of Theorem 1

**Part (1).** Translation invariance under $\Lambda_L$ is immediate since $b_x$ depends only on relative displacements $\mathbf{a} \in E$. For $h \in D_4 \subset O(2)$, define $\tilde{\theta}_x := h\cdot\theta_{h^{-1}x} = (\det h)\theta_{h^{-1}x} + \alpha_h \pmod{2\pi}$. Then $\mathbf{p}(\tilde{\theta}_x) = h\,\mathbf{p}(\theta_{h^{-1}x})$, so $\mathbf{a}\cdot\mathbf{p}(\tilde{\theta}_x) = (h^{-1}\mathbf{a})\cdot\mathbf{p}(\theta_{h^{-1}x})$. Meanwhile, $\tilde{\theta}_{x+\mathbf{a}} - \tilde{\theta}_x = (\det h)(\theta_{h^{-1}x + h^{-1}\mathbf{a}} - \theta_{h^{-1}x})$, so $\sin(\tilde{\theta}_{x+\mathbf{a}} - \tilde{\theta}_x) = (\det h)\sin(\theta_{h^{-1}x + h^{-1}\mathbf{a}} - \theta_{h^{-1}x})$. Since $h^{-1}$ permutes $E$,
$$
b_x(\tilde{\theta}) = (\det h)\,b_{h^{-1}x}(\theta).
$$
Because $d\tilde{\theta}_x = (\det h)\,d\theta_{h^{-1}x}$ and $\{(\det h)W_{h^{-1}x}\}$ has the same law as $\{W_x\}$, the SDE is strictly $G_L$-equivariant. By uniqueness of the stationary law, $\mu_L$ is $G_L$-invariant. Applying the $\pi/2$-rotation ($\theta_x \mapsto \theta_{h^{-1}x} + \pi/2$) yields $\mathbb{E}_{\mu_L}[e^{im\theta_x}] = i^m\,\mathbb{E}_{\mu_L}[e^{im\theta_x}]$, which forces $\mathbb{E}_{\mu_L}[e^{im\theta_x}] = 0$ whenever $m \not\equiv 0 \pmod{4}$. Applying the reflection $(x_1, x_2) \mapsto (x_1, -x_2)$, $\theta \mapsto -\theta$ gives $\mathbb{E}_{\mu_L}[\sin(4k\theta_x)] = -\mathbb{E}_{\mu_L}[\sin(4k\theta_x)] = 0$. Translation invariance gives $Q_L(A, T) = L^{-4}\sum_{x,y}\mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_y)] = L^{-2}\sum_x \mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_0)]$. For continuous spin rotations $\theta \mapsto \theta + \phi\mathbf{1}$, $\left.\partial_\phi b_x(\theta + \phi\mathbf{1})\right|_{\phi=0} = A\sum_{\mathbf{a}\in E}(\mathbf{a}\cdot\mathbf{p}'(\theta_x))\sin(\theta_{x+\mathbf{a}} - \theta_x)$, which is not identically zero for $A > 0$. Finally, under global spin inversion $\hat{\theta}_x = \theta_x + \pi$, we have $\mathbf{p}(\hat{\theta}_x) = -\mathbf{p}(\theta_x)$ and $\sin(\hat{\theta}_{x+\mathbf{a}} - \hat{\theta}_x) = \sin(\theta_{x+\mathbf{a}} - \theta_x)$, so $b_x(\hat{\theta}; A) = b_x(\theta; -A)$. Thus $\mu_{L;-A,T} = (\theta \mapsto \theta + \pi\mathbf{1})_*\mu_{L;A,T}$. Since both $Q_L$ and $\Sigma_L$ are invariant under $\theta \mapsto \theta + \pi\mathbf{1}$, both are even functions of $A$. By uniform ellipticity on the compact manifold $\mathbb{T}^{\Lambda_L}$, $\mu_{L;A,T}$ depends real-analytically on $A \in \mathbb{R}$, so all odd $A$-derivatives of $Q_L$ vanish at $A = 0$.

**Part (2).** For $y = x + \mathbf{a}$ ($\mathbf{a} \in E$), differentiating $b_x$ with respect to $\theta_y$ and $b_y$ with respect to $\theta_x$ (where the vector from $y$ to $x$ is $-\mathbf{a}$) gives
$$
\frac{\partial b_x}{\partial \theta_y} = \bigl[1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x)\bigr]\cos(\theta_y - \theta_x), \qquad \frac{\partial b_y}{\partial \theta_x} = \bigl[1 - A\,\mathbf{a}\cdot\mathbf{p}(\theta_y)\bigr]\cos(\theta_x - \theta_y).
$$
Subtracting yields $\omega_{x, x+\mathbf{a}}(\theta) = A[\mathbf{a}\cdot(\mathbf{p}(\theta_x) + \mathbf{p}(\theta_y))]\cos(\theta_y - \theta_x)$. At $\theta \equiv 0$ and $\mathbf{a} = \mathbf{e}_1$, $\omega_{x, x+\mathbf{e}_1}(0) = 2A > 0$, so $d\beta \neq 0$ and $b$ is not a gradient field. For the stationary probability current $J = b\rho_L - T\nabla\rho_L$, stationarity $\mathcal{L}_{A,T}^*\rho_L = 0$ is $\nabla\cdot J = 0$. Because $\rho_L > 0$ is $C^\infty$ on the compact manifold $\mathbb{T}^{\Lambda_L}$, integration by parts gives
$$
\int_{\mathbb{T}^{\Lambda_L}} \frac{J}{\rho_L}\cdot(T\nabla\log\rho_L)\,\rho_L\,d\theta = T\int_{\mathbb{T}^{\Lambda_L}} J\cdot\nabla(\log\rho_L)\,d\theta = -T\int_{\mathbb{T}^{\Lambda_L}} (\nabla\cdot J)\log\rho_L\,d\theta = 0.
$$
Hence $b = J/\rho_L + T\nabla\log\rho_L$ is an $L^2(\mu_L)$-orthogonal decomposition, so
$$
\Sigma_L(A, T) = \frac{1}{T}\mathbb{E}_{\mu_L}\!\left[\|J/\rho_L\|_2^2\right] = \frac{1}{T}\mathbb{E}_{\mu_L}\!\left[\|b\|_2^2 - b\cdot(T\nabla\log\rho_L)\right] = \frac{1}{T}\mathbb{E}_{\mu_L}[\|b\|_2^2] + \mathbb{E}_{\mu_L}[\nabla\cdot b],
$$
where the last step uses $\int b\cdot\nabla\rho_L\,d\theta = -\int (\nabla\cdot b)\rho_L\,d\theta$. If $\Sigma_L(A, T) = 0$, then $J \equiv 0$, so $b = T\nabla\log\rho_L$ everywhere, contradicting $d\beta \neq 0$. Thus $\Sigma_L(A, T) > 0$.

**Part (3).** Write $\mathbf{a}\cdot\mathbf{p}(\theta_x) = \cos(\theta_x - \alpha_{\mathbf{a}})$ and $\mathbf{a}\cdot\mathbf{p}'(\theta_x) = -\sin(\theta_x - \alpha_{\mathbf{a}})$. By the product-to-sum identity $\cos(v)\sin(u) = \frac{1}{2}[\sin(u+v) + \sin(u-v)]$ with $u = \theta_{x+\mathbf{a}} - \theta_x$ and $v = \theta_x - \alpha_{\mathbf{a}}$,
$$
b_x(\theta) = \sum_{\mathbf{a}\in E}\sin(\theta_{x+\mathbf{a}} - \theta_x) + \frac{A}{2}\sum_{\mathbf{a}\in E}\Bigl[\sin(\theta_{x+\mathbf{a}} - \alpha_{\mathbf{a}}) + \sin(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}})\Bigr].
$$
Differentiating term by term with respect to $\theta_x$ (noting that $\sin(\theta_{x+\mathbf{a}} - \alpha_{\mathbf{a}})$ is independent of $\theta_x$ since $x + \mathbf{a} \neq x$ for $L \ge 3$) gives
$$
\partial_{\theta_x} b_x(\theta) = -\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x) - A\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}}).
$$
On $\mathbb{T}^{\Lambda_L}$, $\cos(\theta_{x+\mathbf{a}} - \theta_x)$ is an eigenfunction of $\Delta$ with eigenvalue $-(1^2 + (-1)^2) = -2$, and $\cos(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}})$ is an eigenfunction of $\Delta$ with eigenvalue $-(1^2 + (-2)^2) = -5$. Therefore $\Delta v_1 = \nabla\cdot b$ identically, so $b_\perp := b - \nabla v_1$ satisfies $\nabla\cdot b_\perp \equiv 0$ and is orthogonal to $\nabla v_1$ in $L^2(m)$. Computing $(\nabla v_1)_x$:
- From the first sum (where each undirected edge $\{x, x+\mathbf{a}\}$ appears twice): $\partial_{\theta_x}\!\left(\frac{1}{2}\sum_{y,\mathbf{a}}\cos(\theta_{y+\mathbf{a}} - \theta_y)\right) = \sum_{\mathbf{a}\in E}\sin(\theta_{x+\mathbf{a}} - \theta_x)$.
- From the second sum: site $x$ appears with coefficient $-2$ in $(x, \mathbf{a})$ (giving $+\frac{2A}{5}\sin(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}})$) and with coefficient $+1$ in $(y, -\mathbf{a})$ where $y = x + \mathbf{a}$ (giving $-\frac{A}{5}\sin(\theta_x - 2\theta_{x+\mathbf{a}} + \alpha_{-\mathbf{a}})$).

Subtracting $(\nabla v_1)_x$ from $b_x$ cancels the $O(1)$ reciprocal term identically and yields the stated formula for $(b_\perp)_x$. Because $L \ge 3$, the four neighbors $\{x + \mathbf{a} : \mathbf{a} \in E\}$ are distinct, so all $12$ trigonometric modes appearing in $(b_\perp)_x$ are pairwise orthogonal in $L^2(m)$ with mean square $\frac{1}{2}$. Summing their squared coefficients gives per-site norm squared
$$
\frac{1}{L^2}\|b_\perp\|_{L^2(m)}^2 = 4\cdot\frac{1}{2}\!\left[\Bigl(\frac{A}{2}\Bigr)^2 + \Bigl(\frac{A}{10}\Bigr)^2 + \Bigl(\frac{A}{5}\Bigr)^2\right] = 2 A^2\!\left(\frac{1}{4} + \frac{1}{100} + \frac{1}{25}\right) = \frac{3}{5}A^2.
$$
Similarly, $\frac{1}{L^2}\|b\|_{L^2(m)}^2 = 4\cdot\frac{1}{2}(1 + \frac{A^2}{2}) = 2 + A^2$, and $\frac{1}{L^2}\|\nabla v_1\|_{L^2(m)}^2 = 2 + \frac{2}{5}A^2$.

For the $T \to \infty$ limit at fixed $(L, A)$, write $\rho_L = (2\pi)^{-L^2}(1 + T^{-1} u_T)$ where $\int u_T\,dm = 0$. The Fokker–Planck equation $\Delta u_T = \nabla\cdot b + T^{-1}\nabla\cdot(b u_T)$ is a uniformly elliptic linear PDE on the compact manifold $\mathbb{T}^{\Lambda_L}$ with spectral gap $1$ on mean-zero functions, so $\|u_T - v_1\|_{H^1(m)} = O(T^{-1})$ as $T \to \infty$. Substituting into $\Sigma_L(A, T) = \frac{1}{T}\int \|b\|_2^2\,\rho_L\,d\theta + \int (\nabla\cdot b)\,\rho_L\,d\theta$ and using $\int (\nabla\cdot b)\,dm = 0$ gives
$$
T\,\Sigma_L(A, T) = \int \|b\|_2^2\,dm + \int (\nabla\cdot b)\,v_1\,dm + O(T^{-1}) = \|b\|_{L^2(m)}^2 - \|\nabla v_1\|_{L^2(m)}^2 + O(T^{-1}) = \|b_\perp\|_{L^2(m)}^2 + O(T^{-1}) = \frac{3}{5}A^2 L^2 + O(T^{-1}),
$$
completing the proof. $\square$

---

## 3. Theorem 2: Unconditional High-Temperature Exponential Decay of Correlations and Absence of Order via Exact Reflection Coupling

**Theorem 2.** *Let $A \in (0, 1]$ and $T > T_0(A) := 8 + (4 + 2\sqrt{2})A$ (in particular, any rational $T > T_0^{\mathrm{rat}}(A) := 8 + \frac{41}{6}A$, e.g. $T > \frac{89}{6}$ uniformly over $A \in (0, 1]$). Set*
$$
\lambda(A, T) := T - 4 - 2\sqrt{2}\,A > 4(1 + A), \qquad \gamma(A, T) := \lambda(A, T) - 4(1 + A) = T - 8 - (4 + 2\sqrt{2})A > 0,
$$
*and let $M := -\lambda(A, T)I + (1 + A)\mathcal{A}_{\Lambda_L}$, where $\mathcal{A}_{\Lambda_L}$ is the nearest-neighbor adjacency matrix of $\Lambda_L$. Then for every $L \ge 3$:*
1. *(Uniform Wasserstein contraction).* For the chordal distance $f(d_{\mathbb{T}}(\theta, \tilde{\theta})) := \sin\!\left(\frac{d_{\mathbb{T}}(\theta, \tilde{\theta})}{2}\right) = \frac{1}{2}|\mathbf{p}(\theta) - \mathbf{p}(\tilde{\theta})|$, there exists a Markov coupling $(\theta(t), \tilde{\theta}(t))$ of the PC-90872 SDE such that $u_x(t) := \mathbb{E}[f(d_{\mathbb{T}}(\theta_x(t), \tilde{\theta}_x(t)))]$ satisfies $u(t) \le e^{t M} u(0)$ entrywise for all $t \ge 0$, and hence
   $$
   \sum_{x\in\Lambda_L} u_x(t) \le e^{-\gamma(A, T)t}\sum_{x\in\Lambda_L} u_x(0).
   $$
2. *(Exponential decay of correlations).* For every $x \in \Lambda_L$,
   $$
   \bigl|\mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_0)]\bigr| \le 2T\,\bigl((-M)^{-1}\bigr)_{0, x} \le \frac{2T}{\gamma(A, T)}\,e^{-|x|_L/\zeta(A, T)}, \qquad \zeta(A, T) := \frac{1}{\ln\!\left(\frac{\lambda(A, T)}{4(1 + A)}\right)} > 0,
   $$
   where $|x|_L$ is the graph distance from $0$ on $\Lambda_L$.
3. *(Absence of order and unique infinite-volume stationary measure).* Summing over $x \in \Lambda_L$ yields
   $$
   Q_L(A, T) \le \frac{2T}{\gamma(A, T)\,L^2} \xrightarrow{L\to\infty} 0,
   $$
   so order fails at every $(A, T)$ with $T > T_0(A)$. Moreover, the same reflection-coupling bound on $\mathbb{Z}^2$ establishes exponential ergodicity and a unique infinite-volume stationary measure $\mu_{\infty; A, T}$ on $\mathbb{T}^{\mathbb{Z}^2}$, with $\mu_{L; A, T} \Rightarrow \mu_{\infty; A, T}$ weakly as $L \to \infty$.

### Proof of Theorem 2

**Step 1: Exact chordal-metric Lipschitz bounds.** For any $\alpha, \beta \in \mathbb{T}$, $|\sin\alpha - \sin\beta| = 2|\sin\frac{\alpha-\beta}{2}\cos\frac{\alpha+\beta}{2}| \le 2 f(d_{\mathbb{T}}(\alpha, \beta))$, and $|\mathbf{p}(\alpha) - \mathbf{p}(\beta)| = 2 f(d_{\mathbb{T}}(\alpha, \beta))$.
- *Neighbor variation:* Fixing $\theta_x$ and varying $\theta_{x+\mathbf{a}}$ to $\tilde{\theta}_{x+\mathbf{a}}$ ($\mathbf{a} \in E$), since $0 \le 1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x) \le 1 + A$,
  $$
  \bigl|(1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x))\bigl(\sin(\theta_{x+\mathbf{a}} - \theta_x) - \sin(\tilde{\theta}_{x+\mathbf{a}} - \theta_x)\bigr)\bigr| \le 2(1 + A)\,f(r_{x+\mathbf{a}}),
  $$
  where $r_w := d_{\mathbb{T}}(\theta_w, \tilde{\theta}_w)$.
- *Self variation:* Fixing all neighbors $\theta_{x+\mathbf{a}}$ and varying $\theta_x$ to $\tilde{\theta}_x$,
  $$
  \bigl|b_x(\theta_x, \theta_{\partial x}) - b_x(\tilde{\theta}_x, \theta_{\partial x})\bigr| \le \sum_{\mathbf{a}\in E}\bigl(1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x)\bigr)\cdot 2 f(r_x) + A\sum_{\mathbf{a}\in E}\bigl|\mathbf{a}\cdot(\mathbf{p}(\theta_x) - \mathbf{p}(\tilde{\theta}_x))\bigr|.
  $$
  The first sum equals $4\cdot 2 f(r_x) = 8 f(r_x)$ because $\sum_{\mathbf{a}\in E} \mathbf{a} = 0$. For any $v = (v_1, v_2) \in \mathbb{R}^2$, $\sum_{\mathbf{a}\in E} |\mathbf{a}\cdot v| = 2(|v_1| + |v_2|) \le 2\sqrt{2}|v|_2$, so the second sum is bounded by $2\sqrt{2}\,A\,|\mathbf{p}(\theta_x) - \mathbf{p}(\tilde{\theta}_x)| = 4\sqrt{2}\,A\,f(r_x)$.

Combining both via the triangle inequality gives
$$
|b_x(\theta) - b_x(\tilde{\theta})| \le (8 + 4\sqrt{2}\,A)\,f(r_x) + 2(1 + A)\sum_{\mathbf{a}\in E} f(r_{x+\mathbf{a}}).
$$

**Step 2: Smooth-cutoff reflection coupling and $C^\infty$ Itô computation.** Fix $\delta \in (0, \pi/2)$ and choose smooth functions $\mathrm{rc}_\delta, \mathrm{sc}_\delta : [0, \pi] \to [0, 1]$ with $\mathrm{rc}_\delta(r)^2 + \mathrm{sc}_\delta(r)^2 = 1$, $\mathrm{rc}_\delta(r) = 0$ for $r \le \delta/2$, and $\mathrm{rc}_\delta(r) = 1$ for $r \ge \delta$. Using two independent families of Brownian motions $\{W_x\}, \{\widehat{W}_x\}$ on $\Lambda_L$, define the coupled SDE
$$
d\theta_x = b_x(\theta)\,dt + \sqrt{2T}\bigl(\mathrm{rc}_\delta(r_x)\,dW_x + \mathrm{sc}_\delta(r_x)\,d\widehat{W}_x\bigr),
$$
$$
d\tilde{\theta}_x = b_x(\tilde{\theta})\,dt + \sqrt{2T}\bigl(-\mathrm{rc}_\delta(r_x)\,dW_x + \mathrm{sc}_\delta(r_x)\,d\widehat{W}_x\bigr).
$$
Since $\mathrm{rc}_\delta^2 + \mathrm{sc}_\delta^2 = 1$, each marginal has the exact PC-90872 law. Let $\Delta_x = \theta_x - \tilde{\theta}_x \in \mathbb{T}$, so $d\langle \Delta_x \rangle_t = 8T\,\mathrm{rc}_\delta(r_x)^2\,dt$. For $\varepsilon > 0$, define the $C^\infty$ function $g_\varepsilon(\Delta) := \sqrt{\varepsilon^2 + \sin^2(\Delta/2)}$ on the entire circle $\mathbb{T}$ (smooth everywhere, including at $\Delta = 0$ and $\Delta = \pi$, so no local-time terms arise). Direct differentiation gives
$$
g_\varepsilon'(\Delta) = \frac{\sin(\Delta/2)\cos(\Delta/2)}{2\sqrt{\varepsilon^2 + \sin^2(\Delta/2)}}, \qquad g_\varepsilon''(\Delta) = \frac{\varepsilon^2\cos\Delta - \sin^4(\Delta/2)}{4(\varepsilon^2 + \sin^2(\Delta/2))^{3/2}}.
$$
Note that $|g_\varepsilon'(\Delta)| \le \frac{1}{2}$ everywhere on $\mathbb{T}$. Applying Itô's formula to $g_\varepsilon(\Delta_x(t))$ and taking expectations yields
$$
\frac{d}{dt}\mathbb{E}[g_\varepsilon(\Delta_x(t))] = \mathbb{E}\!\left[g_\varepsilon'(\Delta_x)(b_x(\theta) - b_x(\tilde{\theta})) + 4T\,\mathrm{rc}_\delta(r_x)^2\,g_\varepsilon''(\Delta_x)\right].
$$
For fixed $\delta > 0$, whenever $\mathrm{rc}_\delta(r_x) > 0$ we have $r_x \ge \delta/2 > 0$, so as $\varepsilon \downarrow 0$, $\mathrm{rc}_\delta(r_x)^2 g_\varepsilon''(\Delta_x) \to -\frac{1}{4}\mathrm{rc}_\delta(r_x)^2 f(r_x)$ uniformly. Using $|g_\varepsilon'| \le \frac{1}{2}$, Step 1, and bounded convergence as $\varepsilon \downarrow 0$ gives, for $u_x^{(\delta)}(t) := \mathbb{E}[f(r_x(t))]$,
$$
u_x^{(\delta)}(t) - u_x^{(\delta)}(0) \le \int_0^t \mathbb{E}\!\left[-T\,\mathrm{rc}_\delta(r_x)^2 f(r_x) + (4 + 2\sqrt{2}\,A)f(r_x) + (1 + A)\sum_{\mathbf{a}\in E} f(r_{x+\mathbf{a}})\right]ds.
$$
Since $0 \le (1 - \mathrm{rc}_\delta(r_x)^2)f(r_x) \le f(\delta) \le \delta/2$, we obtain
$$
u_x^{(\delta)}(t) \le u_x^{(\delta)}(0) + \int_0^t \bigl((M u^{(\delta)}(s))_x + \tfrac{1}{2}T\delta\bigr)\,ds.
$$
Because $M$ is a Metzler matrix (all off-diagonal entries $1 + A \ge 0$), Grönwall's comparison lemma for Metzler systems gives $u^{(\delta)}(t) \le e^{t M} u(0) + \frac{T\delta}{2\gamma(A, T)}\mathbf{1}$. Passing to a weak limit of the tight family of coupling laws as $\delta \downarrow 0$ yields $u(t) \le e^{t M} u(0)$ entrywise. Since every row of $M$ sums to $-\gamma(A, T) < 0$, summing over $x \in \Lambda_L$ gives $\sum_x u_x(t) \le e^{-\gamma(A,T)t}\sum_x u_x(0)$.

**Step 3: Exact non-reversible covariance identity and resolvent bound.** Let $P_t = e^{t\mathcal{L}_{A,T}}$ be the Markov semigroup. For any $F, G \in C^\infty(\mathbb{T}^{\Lambda_L})$, the carré-du-champ identity $\mathcal{L}_{A,T}(uv) = (\mathcal{L}_{A,T} u)v + u(\mathcal{L}_{A,T} v) + 2T\nabla u\cdot\nabla v$ gives
$$
\frac{d}{ds}\mathbb{E}_{\mu_L}\bigl[(P_s F)(P_s G)\bigr] = \mathbb{E}_{\mu_L}\bigl[(\mathcal{L}_{A,T} P_s F)(P_s G) + (P_s F)(\mathcal{L}_{A,T} P_s G) - \mathcal{L}_{A,T}((P_s F)(P_s G))\bigr] = -2T\,\mathbb{E}_{\mu_L}\bigl[\nabla(P_s F)\cdot\nabla(P_s G)\bigr],
$$
where we used $\mathbb{E}_{\mu_L}[\mathcal{L}_{A,T} h] = 0$. Integrating from $s = 0$ to $\infty$ (since $P_s F \to \mathbb{E}_{\mu_L}[F]$ uniformly as $s \to \infty$ by Step 2) yields the exact non-reversible covariance identity
$$
\mathrm{Cov}_{\mu_L}(F, G) = 2T\int_0^\infty \sum_{z\in\Lambda_L} \mathbb{E}_{\mu_L}\bigl[(\partial_{\theta_z} P_s F)(\partial_{\theta_z} P_s G)\bigr]\,ds.
$$
For $F_w(\theta) = \cos\theta_w$ or $\sin\theta_w$, $|F_w(\theta) - F_w(\tilde{\theta})| \le 2 f(r_w)$. Starting the coupling from $\theta(0) = \theta$ and $\tilde{\theta}(0) = \theta + \eta\,\mathbf{e}_z$ gives $u_v(0) = \sin(\eta/2)\,\delta_{v,z}$, so
$$
|P_s F_w(\theta + \eta\,\mathbf{e}_z) - P_s F_w(\theta)| \le 2 (e^{s M})_{w, z}\sin(\eta/2).
$$
Dividing by $\eta$ and letting $\eta \downarrow 0$ gives $\|\partial_{\theta_z} P_s(\cos\theta_w)\|_\infty, \|\partial_{\theta_z} P_s(\sin\theta_w)\|_\infty \le (e^{s M})_{w, z}$. Using $\mathbb{E}_{\mu_L}[\cos\theta_w] = \mathbb{E}_{\mu_L}[\sin\theta_w] = 0$ (Theorem 1(1)) and symmetry $M^T = M$,
$$
\bigl|\mathbb{E}_{\mu_L}[\cos(\theta_x - \theta_0)]\bigr| = \bigl|\mathrm{Cov}_{\mu_L}(\cos\theta_0, \cos\theta_x) + \mathrm{Cov}_{\mu_L}(\sin\theta_0, \sin\theta_x)\bigr| \le 4T\int_0^\infty \sum_{z\in\Lambda_L} (e^{sM})_{0,z}(e^{sM})_{x,z}\,ds = 4T\int_0^\infty (e^{2sM})_{0,x}\,ds = 2T\bigl((-M)^{-1}\bigr)_{0,x}.
$$
Expanding the convergent Neumann series $(-M)^{-1} = \lambda^{-1}\sum_{k=0}^\infty \left(\frac{1+A}{\lambda}\right)^k \mathcal{A}_{\Lambda_L}^k$ and using $(\mathcal{A}_{\Lambda_L}^k)_{0, x} = 0$ for $k < |x|_L$ and $(\mathcal{A}_{\Lambda_L}^k)_{0, x} \le 4^k$ for $k \ge |x|_L$,
$$
\bigl((-M)^{-1}\bigr)_{0, x} \le \frac{1}{\lambda}\sum_{k = |x|_L}^\infty \!\left(\frac{4(1+A)}{\lambda}\right)^k = \frac{1}{\gamma(A, T)}\!\left(\frac{4(1+A)}{\lambda(A, T)}\right)^{|x|_L} = \frac{1}{\gamma(A, T)}\,e^{-|x|_L/\zeta(A, T)}.
$$
Summing over $x \in \Lambda_L$ uses the exact row-sum identity $\sum_{x\in\Lambda_L} ((-M)^{-1})_{0, x} = \gamma(A, T)^{-1}$, yielding $Q_L(A, T) \le \frac{2T}{\gamma(A, T)L^2} \to 0$. On $\mathbb{Z}^2$, the same uniform contraction bound holds on the weighted space $\ell^1(\mathbb{Z}^2, w)$ with $w_x = (1 + |x|)^{-3}$, yielding a unique stationary measure $\mu_{\infty; A, T}$ and weak convergence $\mu_{L; A, T} \Rightarrow \mu_{\infty; A, T}$ as $L \to \infty$. $\square$

---

## 4. Theorem 3: Exact Linearized Spin-Wave Spectrum, Normality, $(A, \varphi)$-Blindness of Gaussian Fluctuations, and Nonlinearity Obstruction for Milestone 1

**Theorem 3.** *Fix any uniform state $\theta_x \equiv \varphi \in \mathbb{T}$ and write $\theta_x(t) = \varphi + \phi_x(t)$.*
1. *(Exact linearized operator and normality).* The exact first-order linearization $\mathcal{K}_\varphi := D b(\varphi\mathbf{1})$ on $\mathbb{R}^{\Lambda_L}$ is
   $$
   (\mathcal{K}_\varphi \phi)_x = (\Delta_{\Lambda_L}\phi)_x + A\cos\varphi\,(\phi_{x+\mathbf{e}_1} - \phi_{x-\mathbf{e}_1}) + A\sin\varphi\,(\phi_{x+\mathbf{e}_2} - \phi_{x-\mathbf{e}_2}).
   $$
   In the Fourier basis $e^{ik\cdot x}$ ($k = (k_1, k_2) \in \Lambda_L^* := \frac{2\pi}{L}(\mathbb{Z}/L\mathbb{Z})^2$), its eigenvalues are
   $$
   \widehat{\mathcal{K}}_\varphi(k) = -\lambda_{\mathrm{diff}}(k) + i\,\omega_\varphi(k), \qquad \lambda_{\mathrm{diff}}(k) = 4\sin^2(k_1/2) + 4\sin^2(k_2/2), \qquad \omega_\varphi(k) = 2A(\cos\varphi\sin k_1 + \sin\varphi\sin k_2).
   $$
   Its symmetric part is $\frac{1}{2}(\mathcal{K}_\varphi + \mathcal{K}_\varphi^T) = \Delta_{\Lambda_L}$ (independent of $A$ and $\varphi$), and $\mathcal{K}_\varphi$ is **normal** ($\mathcal{K}_\varphi\mathcal{K}_\varphi^T = \mathcal{K}_\varphi^T\mathcal{K}_\varphi$) for all $(L, A, \varphi)$.
2. *(Exact $(A, \varphi)$-invariance of finite-volume Gaussian spin waves).* The linearized Ornstein–Uhlenbeck SDE $d\phi = \mathcal{K}_\varphi\phi\,dt + \sqrt{2T}\,dW$ restricted to the zero-mean subspace $\sum_x \phi_x = 0$ has unique stationary Gaussian measure $\nu_{L; T}^{\mathrm{lin}}$ with Fourier variance
   $$
   \mathbb{E}_{\nu_{L; T}^{\mathrm{lin}}}\bigl[|\widehat{\phi}(k)|^2\bigr] = \frac{T}{\lambda_{\mathrm{diff}}(k)} \qquad (k \in \Lambda_L^*\setminus\{0\}),
   $$
   **identically independent of $A \in [0, 1]$ and $\varphi \in \mathbb{T}$**. Its exact single-site variance $\mathrm{Var}_{\nu_{L;T}^{\mathrm{lin}}}(\phi_0) = T\,G_L(0)$ is rational for every $L \ge 3$, taking the exact values
   $$
   G_3(0) = \frac{2}{9}, \qquad G_4(0) = \frac{103}{384}, \qquad G_5(0) = \frac{38}{125}, \qquad G_6(0) = \frac{3359}{10080},
   $$
   and diverges logarithmically as $\frac{1}{2\pi}\ln L + O(1)$ as $L \to \infty$.
3. *(Exact $\mathbb{Z}^2$ finite-time variance and nonlinearity obstruction for Milestone 1).* On $\mathbb{Z}^2$ starting from $\phi(0) = 0$, the exact linearized variance at time $t > 0$ is
   $$
   \mathrm{Var}(\phi_0(t)) = T\int_{[-\pi, \pi]^2} \frac{1 - e^{-2t\lambda_{\mathrm{diff}}(k)}}{\lambda_{\mathrm{diff}}(k)}\,\frac{dk}{(2\pi)^2},
   $$
   identically independent of $(A, \varphi)$, and satisfies for all $t \ge 1$ the elementary lower bound $\mathrm{Var}(\phi_0(t)) \ge \frac{T(1 - e^{-1})}{4\pi}\ln(2\pi^2 t)$ and the sharp limit
   $$
   \lim_{T\to 0^+} \mathrm{Var}\bigl(\phi_0(e^{c/T})\bigr) = \frac{c}{4\pi}, \qquad \lim_{T\to 0^+} \bigl|\mathbb{E}[e^{i\phi_0(e^{c/T})}]\bigr| = e^{-c/(8\pi)} < 1 \qquad \forall c > 0.
   $$
   Hence linear spin-wave theory **cannot** prove Milestone 1 for any $A \in (0, 1]$ or $\varphi \in \mathbb{T}$; any suppression of spin waves must originate from the nonlinear terms, whose exact leading quadratic term is the **transverse Burgers nonlinearity**
   $$
   b_x^{(2)}(\phi) = A\,\phi_x\Bigl[-\sin\varphi\,(\phi_{x+\mathbf{e}_1} - \phi_{x-\mathbf{e}_1}) + \cos\varphi\,(\phi_{x+\mathbf{e}_2} - \phi_{x-\mathbf{e}_2})\Bigr].
   $$

### Proof of Theorem 3

**Part (1).** Expanding $b_x(\varphi + \phi) = \sum_{\mathbf{a}\in E}[1 + A\,\mathbf{a}\cdot\mathbf{p}(\varphi) + A(\mathbf{a}\cdot\mathbf{p}'(\varphi))\phi_x + O(\phi_x^2)][(\phi_{x+\mathbf{a}} - \phi_x) + O(\phi^3)]$, the $O(\phi)$ term is $\sum_{\mathbf{a}\in E}[1 + A\,\mathbf{a}\cdot\mathbf{p}(\varphi)](\phi_{x+\mathbf{a}} - \phi_x) = (\Delta_{\Lambda_L}\phi)_x + A\cos\varphi(\phi_{x+\mathbf{e}_1} - \phi_{x-\mathbf{e}_1}) + A\sin\varphi(\phi_{x+\mathbf{e}_2} - \phi_{x-\mathbf{e}_2})$. Since $\mathcal{K}_\varphi$ is a translation-invariant convolution operator on $\Lambda_L$, it is diagonalized by the unitary discrete Fourier transform with eigenvalues $\widehat{\mathcal{K}}_\varphi(k) = -\lambda_{\mathrm{diff}}(k) + i\omega_\varphi(k)$. Every unitarily diagonalizable matrix is normal ($\mathcal{K}_\varphi\mathcal{K}_\varphi^T = \mathcal{K}_\varphi^T\mathcal{K}_\varphi$), and its symmetric part has real Fourier symbol $-\lambda_{\mathrm{diff}}(k)$, i.e., $\frac{1}{2}(\mathcal{K}_\varphi + \mathcal{K}_\varphi^T) = \Delta_{\Lambda_L}$.

**Part (2).** For the linear SDE $d\phi = \mathcal{K}_\varphi\phi\,dt + \sqrt{2T}\,dW$ on the zero-mean subspace, the stationary covariance matrix $C$ solves the Lyapunov equation $\mathcal{K}_\varphi C + C \mathcal{K}_\varphi^T = -2T P_\perp$ (where $P_\perp$ projects off the constant mode). In the Fourier basis, $(\widehat{\mathcal{K}}_\varphi(k) + \overline{\widehat{\mathcal{K}}_\varphi(k)})\widehat{C}(k) = -2T$, i.e., $-2\lambda_{\mathrm{diff}}(k)\widehat{C}(k) = -2T$, so $\widehat{C}(k) = T/\lambda_{\mathrm{diff}}(k)$, independent of $\omega_\varphi(k)$ and hence of $(A, \varphi)$. Thus $\mathrm{Var}(\phi_0) = T\,G_L(0)$ where $G_L(0) = L^{-2}\sum_{k\in\Lambda_L^*\setminus\{0\}} \lambda_{\mathrm{diff}}(k)^{-1}$. Because $G_L(0)$ is the $(0,0)$-entry of the exact rational matrix $(-\Delta_{\Lambda_L} + L^{-2}\mathbf{1}\mathbf{1}^T)^{-1} (I - L^{-2}\mathbf{1}\mathbf{1}^T)$, $G_L(0) \in \mathbb{Q}$ for every $L \ge 3$; direct evaluation gives $2/9$, $103/384$, $38/125$, and $3359/10080$ for $L = 3, 4, 5, 6$.

**Part (3).** On $\mathbb{Z}^2$ with $\phi(0) = 0$, $\widehat{\phi}(t, k) = \sqrt{2T}\int_0^t e^{(t-s)\widehat{\mathcal{K}}_\varphi(k)}\,d\widehat{W}_s(k)$. Since $|e^{s\widehat{\mathcal{K}}_\varphi(k)}|^2 = e^{-2s\lambda_{\mathrm{diff}}(k)}$ is independent of $\omega_\varphi(k)$, Itô's isometry gives
$$
\mathrm{Var}(\phi_0(t)) = 2T\int_0^t \int_{[-\pi, \pi]^2} e^{-2s\lambda_{\mathrm{diff}}(k)}\,\frac{dk}{(2\pi)^2}\,ds = T\int_{[-\pi, \pi]^2} \frac{1 - e^{-2t\lambda_{\mathrm{diff}}(k)}}{\lambda_{\mathrm{diff}}(k)}\,\frac{dk}{(2\pi)^2}.
$$
The function $u \mapsto (1 - e^{-2tu})/u$ is strictly decreasing on $(0, \infty)$ (its derivative is $(e^{-2tu}(1 + 2tu) - 1)/u^2 < 0$). Since $\lambda_{\mathrm{diff}}(k) \le |k|^2$ on $[-\pi, \pi]^2$ and the disk $\{|k| \le \pi\}$ lies inside $[-\pi, \pi]^2$, switching to polar coordinates gives for $t \ge 1$ and any $\delta \in (0, 1)$ (with $r_0 = \sqrt{\ln(1/\delta)/(2t)} < \pi$ for large $t$):
$$
\mathrm{Var}(\phi_0(t)) \ge \frac{T}{2\pi}\int_{r_0}^\pi \frac{1 - e^{-2tr^2}}{r}\,dr \ge \frac{T(1 - \delta)}{4\pi}\ln\!\left(\frac{2\pi^2 t}{\ln(1/\delta)}\right).
$$
Taking $\delta = e^{-1}$ gives $\mathrm{Var}(\phi_0(t)) \ge \frac{T(1 - e^{-1})}{4\pi}\ln(2\pi^2 t)$ for all $t \ge 1$. For the matching upper bound, $\lambda_{\mathrm{diff}}(k) \ge \frac{4}{\pi^2}|k|^2$ on $[-\pi, \pi]^2$ gives $\mathrm{Var}(\phi_0(t)) \le \frac{T}{4\pi}\ln t + O(T)$. Setting $t = e^{c/T}$, letting $T \to 0^+$, and then $\delta \downarrow 0$ yields $\lim_{T\to 0^+}\mathrm{Var}(\phi_0(e^{c/T})) = \frac{c}{4\pi}$. Since $\phi_0(t)$ is centered Gaussian, $|\mathbb{E}[e^{i\phi_0(t)}]| = e^{-\mathrm{Var}(\phi_0(t))/2} \to e^{-c/(8\pi)} < 1$. Finally, collecting the $O(\phi^2)$ terms in the Taylor expansion of $b_x(\varphi + \phi)$ gives $b_x^{(2)}(\phi) = A\phi_x\sum_{\mathbf{a}\in E}(\mathbf{a}\cdot\mathbf{p}'(\varphi))(\phi_{x+\mathbf{a}} - \phi_x) = A\phi_x[-\sin\varphi(\phi_{x+\mathbf{e}_1} - \phi_{x-\mathbf{e}_1}) + \cos\varphi(\phi_{x+\mathbf{e}_2} - \phi_{x-\mathbf{e}_2})]$, since $\sum_{\mathbf{a}\in E}\mathbf{a} = 0$. $\square$

---

## 5. Theorem 4: Zero-Temperature ($T = 0$) Dynamics — Global Half-Circle Consensus, Winding-State Destruction, and the $A = 1$ Cloaked-Wall Dichotomy

**Theorem 4.** *Consider the deterministic ($T = 0$) PC-90872 ODE $\dot{\theta}_x = b_x(\theta)$ on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($L \ge 3$).*
1. *(Unconditional half-circle phase-cohesion and global consensus for all $A \in (0, 1]$, including $A = 1$).* Every closed arc $[\alpha, \beta] \subset \mathbb{T}$ of length $\beta - \alpha < \pi$ is positively invariant. For every $A \in (0, 1]$ and every initial condition $\theta(0) \in [\alpha, \beta]^{\Lambda_L}$ with $\beta - \alpha < \pi$, the oscillation $\Omega(t) := \max_{x\in\Lambda_L}\theta_x(t) - \min_{x\in\Lambda_L}\theta_x(t)$ is non-increasing and satisfies $\lim_{t\to\infty}\Omega(t) = 0$; hence $\theta(t)$ converges to a uniform ordered state $\theta_\infty\mathbf{1}$. Unlike $A = 0$, the mean angle $L^{-2}\sum_x \theta_x$ is not conserved for $A > 0$.
2. *(Exact winding-state non-existence criterion).* For any pure lattice winding configuration $\theta_x = k_1 x_1 + k_2 x_2 + \phi_0$ with $k = (\frac{2\pi n_1}{L}, \frac{2\pi n_2}{L})$,
   $$
   b_x(\theta) = 2A\bigl(\cos\theta_x\,\sin k_1 + \sin\theta_x\,\sin k_2\bigr).
   $$
   Thus, whereas every winding state is a static equilibrium at $A = 0$, for every $A \in (0, 1]$ a winding state is an equilibrium **if and only if** $\sin k_1 = \sin k_2 = 0$, i.e., $k \in \{(0,0), (\pi, 0), (0, \pi), (\pi, \pi)\}$ (with the $\pi$-modes requiring even $L$).
3. *(Exact Ising walls and the $A = 1$ cloaked non-Ising shock-wall dichotomy).*
   - Every $\mathbb{Z}_2$/Ising configuration $\theta_x \in \{\varphi, \varphi + \pi\}$ ($\varphi \in \mathbb{T}$) is an exact static equilibrium for all $A \in [0, 1]$.
   - For every $L \ge 3$ and any integers $p, q \ge 1$ with $p + q + 1 = L$, the non-Ising 1D-invariant stripe configuration
     $$
     \theta_{(x_1, x_2)} = \begin{cases} 0 & 0 \le x_1 < p, \\ \pi & p \le x_1 < p + q, \\ \pi/2 & x_1 = L - 1 \end{cases}
     $$
     has exact drift $b_{(0, x_2)}(\theta) = 1 - A$, $b_{(L-2, x_2)}(\theta) = -(1 - A)$, and $b_{(x_1, x_2)}(\theta) = 0$ for all other $x_1$. Hence it is an **exact static equilibrium at $A = 1$** (by backward-blindness / defect cloaking) and **strictly fails to be an equilibrium for every $A \in [0, 1)$**. At $L = 3$ and $A = 1$, its 1D-invariant Jacobian is $\begin{pmatrix} 2 & -2 & 0 \\ -2 & 2 & 0 \\ 0 & 0 & 2 \end{pmatrix}$ with exact eigenvalues $\{0, 2, 4\}$, proving linear instability of the cloaked wall.

### Proof of Theorem 4

**Part (1).** Work in the lifted coordinates $\theta_x(t) \in [\alpha, \beta] \subset \mathbb{R}$ with $\delta := \beta - \alpha < \pi$. Let $M(t) := \max_x \theta_x(t)$ and $m(t) := \min_x \theta_x(t)$. At any site $x$ with $\theta_x(t) = M(t)$, every neighbor satisfies $\theta_{x+\mathbf{a}} - \theta_x \in [-\delta, 0] \subset (-\pi, 0]$, so $\sin(\theta_{x+\mathbf{a}} - \theta_x) \le 0$. Because $A \in (0, 1]$, every coupling weight satisfies $w_{x, \mathbf{a}}(\theta_x) := 1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x) \ge 0$. Hence $\dot{\theta}_x \le 0$, so the upper Dini derivative $D^+ M(t) \le 0$. Symmetrically, $D_+ m(t) \ge 0$. Thus $[\alpha, \beta]^{\Lambda_L}$ is positively invariant and $\Omega(t) = M(t) - m(t)$ is non-increasing.

To show $\Omega(t) \to 0$ (even at $A = 1$), apply LaSalle's invariance principle to the compact positively invariant set $[\alpha, \beta]^{\Lambda_L}$ and the continuous Lyapunov function $\Omega(\theta) = \max_x \theta_x - \min_x \theta_x$. Let $\theta(t)$ be any complete trajectory in the $\omega$-limit set on which $\Omega(\theta(t)) \equiv \Omega_\infty > 0$ is constant. Then $M(t) \equiv M_\infty$ and $m(t) \equiv m_\infty$ are both constant (since $M(t)$ is non-increasing, $m(t)$ is non-decreasing, and $M(t) - m(t)$ is constant). Let $S := \{x \in \Lambda_L : \theta_x(0) = M_\infty\}$, a proper nonempty subset of $\Lambda_L$ (since $M_\infty > m_\infty$). Every $x \in S$ has the **same** angle $M_\infty$, hence the **same** set of positive-weight outgoing directions $E_+(M_\infty) := \{\mathbf{a} \in E : 1 + A\,\mathbf{a}\cdot\mathbf{p}(M_\infty) > 0\}$. Because $A \in (0, 1]$, at most one direction in $E$ can have zero weight (and only when $A = 1$ and $M_\infty \in \{0, \pi/2, \pi, 3\pi/2\}$), so $|E_+(M_\infty)| \ge 3$; in particular, $E_+(M_\infty)$ always contains at least one horizontal direction ($\mathbf{e}_1$ or $-\mathbf{e}_1$) and at least one vertical direction ($\mathbf{e}_2$ or $-\mathbf{e}_2$). Since $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ is finite and periodic, repeated steps in a single horizontal direction traverse the entire horizontal cycle of length $L$, and repeated steps in a vertical direction traverse the entire vertical cycle of length $L$; therefore the directed graph $(\Lambda_L, E_+(M_\infty))$ is strongly connected. Consequently, there exists $x \in S$ and $\mathbf{a} \in E_+(M_\infty)$ such that $x + \mathbf{a} \notin S$, i.e., $\theta_{x+\mathbf{a}}(0) < M_\infty$. Then $\sin(\theta_{x+\mathbf{a}}(0) - M_\infty) < 0$ and $w_{x,\mathbf{a}}(M_\infty) > 0$, giving $\dot{\theta}_x(0) < 0$. By continuity, $\theta_x(t) < M_\infty$ for small $t > 0$, so the set $S(t) = \{y : \theta_y(t) = M_\infty\}$ strictly shrinks at $t = 0$. Repeating at most $|\Lambda_L| - 1$ times yields $S(t) = \emptyset$, contradicting $M(t) \equiv M_\infty$. Hence $\Omega_\infty = 0$, and since $M(t)$ and $m(t)$ are monotone and converge to the same limit $\theta_\infty$, $\theta_x(t) \to \theta_\infty$ for all $x \in \Lambda_L$. Non-conservation of the mean angle for $A > 0$ is witnessed explicitly by the configuration $\theta_{(x_1, x_2)} = \varphi_{x_1}$ on $\Lambda_3$ with $\tan(\varphi_0/2) = 0$, $\tan(\varphi_1/2) = 1/4$, $\tan(\varphi_2/2) = 1/2$ (all in $[0, \pi/2)$), where $\sum_x b_x = 0$ at $A = 0$ but $\sum_x b_x \neq 0$ for all $A > 0$ (verified in exact rational arithmetic in `P13`).

**Part (2).** For $\theta_x = k\cdot x + \phi_0$, $\theta_{x+\mathbf{a}} - \theta_x = k\cdot\mathbf{a}$, so
$$
b_x(\theta) = (1 + A\cos\theta_x)\sin k_1 + (1 - A\cos\theta_x)\sin(-k_1) + (1 + A\sin\theta_x)\sin k_2 + (1 - A\sin\theta_x)\sin(-k_2) = 2A(\cos\theta_x\sin k_1 + \sin\theta_x\sin k_2).
$$
For $A > 0$, if $(\sin k_1, \sin k_2) \neq (0, 0)$ then $b_x(\theta)$ cannot vanish for all $x \in \Lambda_L$ (indeed, $\theta_x$ takes at least $3$ distinct values mod $2\pi$ when $k \notin \{0, \pi\}^2$, whereas $\cos\theta\sin k_1 + \sin\theta\sin k_2 = 0$ has only $2$ roots mod $2\pi$). Conversely, if $\sin k_1 = \sin k_2 = 0$, then $b_x \equiv 0$.

**Part (3).** If $\theta_x \in \{\varphi, \varphi + \pi\}$ for all $x$, then $\theta_{x+\mathbf{a}} - \theta_x \in \{0, \pi\}$, so $\sin(\theta_{x+\mathbf{a}} - \theta_x) = 0$ and $b_x \equiv 0$ for all $A$. For the non-Ising stripe $0^p \pi^q (\pi/2)$ ($p, q \ge 1$, $p + q + 1 = L$), vertical neighbors are identical so vertical terms vanish; horizontally:
- At $x_1 = 0$ ($\theta = 0$): right neighbor is $0$ or $\pi$ ($\sin = 0$), left neighbor ($x_1 = L - 1$) is $\pi/2$ ($\sin(\pi/2 - 0) = +1$, weight $1 - A\cos 0 = 1 - A$), giving $b_{(0, x_2)} = 1 - A$.
- At $x_1 = L - 2$ ($\theta = \pi$): left neighbor is $\pi$ or $0$ ($\sin = 0$), right neighbor ($x_1 = L - 1$) is $\pi/2$ ($\sin(\pi/2 - \pi) = -1$, weight $1 + A\cos\pi = 1 - A$), giving $b_{(L-2, x_2)} = -(1 - A)$.
- At $x_1 = L - 1$ ($\theta = \pi/2$): left neighbor is $\pi$ ($\sin(\pi/2) = +1$, weight $1 - A\cos(\pi/2) = 1$), right neighbor is $0$ ($\sin(-\pi/2) = -1$, weight $1 + A\cos(\pi/2) = 1$), giving $1 - 1 = 0$.
- At all interior sites $1 \le x_1 \le L - 3$: both horizontal neighbors lie in $\{0, \pi\}$, so $\sin = 0$.

Thus $b \equiv 0$ if and only if $A = 1$. At $L = 3$ and $A = 1$, direct differentiation of $b_i = (1 + \cos\theta_i)\sin(\theta_{i+1} - \theta_i) + (1 - \cos\theta_i)\sin(\theta_{i-1} - \theta_i)$ at $(\theta_0, \theta_1, \theta_2) = (0, \pi, \pi/2)$ gives $J = \begin{pmatrix} 2 & -2 & 0 \\ -2 & 2 & 0 \\ 0 & 0 & 2 \end{pmatrix}$, with eigenvectors $(1, 1, 0)^T$ ($\lambda = 0$), $(0, 0, 1)^T$ ($\lambda = 2$), and $(1, -1, 0)^T$ ($\lambda = 4$). $\square$

---

## 6. Theorem 5: Self-Contained Reciprocal-Limit ($A = 0$) Mermin–Wagner Collapse and Exact Non-Equilibrium Energy-Balance Identity

**Theorem 5.** *Let $L \ge 3$ and $T > 0$, and let $G_L : \Lambda_L \to \mathbb{R}$ be the unique zero-mean discrete Green function solving $(-\Delta_{\Lambda_L}) G_L(y) = \delta_{y, 0} - L^{-2}$.*
1. *(Exact discrete Green-function edge bound and quantitative Mermin–Wagner collapse at $A = 0$).* For every $y \in \Lambda_L$ and $\mathbf{a} \in E$,
   $$
   \bigl|G_L(y) - G_L(y + \mathbf{a})\bigr| \le \frac{1 - L^{-2}}{4} < \frac{1}{4}.
   $$
   At $A = 0$, where $\mu_{L; 0, T}(d\theta) = Z_{L,T}^{-1}\exp(-H_{\mathrm{XY}}(\theta)/T)\,d\theta$ with $H_{\mathrm{XY}}(\theta) = -\frac{1}{2}\sum_{y\in\Lambda_L}\sum_{\mathbf{a}\in E}\cos(\theta_{y+\mathbf{a}} - \theta_y)$, for every $x \in \Lambda_L$,
   $$
   \mathbb{E}_{\mu_{L; 0, T}}[\cos(\theta_x - \theta_0)] \le \exp\!\left(-\min\!\left(\frac{5T}{6}, 2\right)\bigl(G_L(0) - G_L(x)\bigr)\right).
   $$
   Consequently, $\lim_{L\to\infty} Q_L(0, T) = 0$ for every $T > 0$.
2. *(Exact non-equilibrium XY energy-balance identity and $O(A^2)$ departure from equilibrium).* Write $b = b^{(0)} + A\,b^{(1)}$ where $b^{(0)} = -\nabla H_{\mathrm{XY}}$. For every $L \ge 3$, $A \in (0, 1]$, and $T > 0$,
   $$
   \mathbb{E}_{\mu_{L;A,T}}\!\left[\|b^{(0)}\|_2^2 + A\,b^{(0)}\cdot b^{(1)}\right] = -2T\,\mathbb{E}_{\mu_{L;A,T}}[H_{\mathrm{XY}}] = 4 T L^2\,C_1(L; A, T),
   $$
   where $C_1(L; A, T) := \mathbb{E}_{\mu_{L;A,T}}[\cos(\theta_{\mathbf{e}_1} - \theta_0)]$. Moreover, as $A \to 0$ at fixed $(L, T)$, $\Sigma_L(A, T) = A^2\,\sigma_2(L, T) + O(A^4)$ with $\sigma_2(L, T) = \frac{1}{T}\mathbb{E}_{\mu_{L;0,T}}[\|b^{(1)} - T\nabla u_1\|_2^2] > 0$, where $u_1$ solves the self-adjoint Poisson equation $\mathcal{L}_{0,T} u_1 = \nabla\cdot b^{(1)} + \frac{1}{T} b^{(1)}\cdot b^{(0)}$.

### Proof of Theorem 5

**Part (1).** Fix $\mathbf{a} \in E$ and set $h(y) := G_L(y) - G_L(y + \mathbf{a})$. Then $(-\Delta_{\Lambda_L} h)(y) = \delta_{y, 0} - \delta_{y, -\mathbf{a}}$ (the $L^{-2}$ terms cancel). Hence $h$ is discrete harmonic at every $y \notin \{0, -\mathbf{a}\}$. By the discrete maximum principle on the finite connected graph $\Lambda_L$, $h$ attains its global maximum and minimum on $\{0, -\mathbf{a}\}$. By $D_4$-symmetry of $G_L$, $G_L(\mathbf{a}) = G_L(-\mathbf{a})$ for all $\mathbf{a} \in E$, and $(-\Delta_{\Lambda_L} G_L)(0) = 4(G_L(0) - G_L(\mathbf{a})) = 1 - L^{-2}$, so $h(0) = \frac{1 - L^{-2}}{4}$ and $h(-\mathbf{a}) = -h(0)$. Thus $|G_L(y) - G_L(y + \mathbf{a})| \le \frac{1 - L^{-2}}{4} < \frac{1}{4}$ everywhere.

At $A = 0$, apply the McBryan–Spencer complex translation $\theta_y \mapsto \theta_y + i a_y$ in the holomorphic $2\pi$-periodic integral $\int_{\mathbb{T}^{\Lambda_L}} e^{i(\theta_x - \theta_0)} e^{-H_{\mathrm{XY}}(\theta)/T}\,d\theta$, with $a_y := \alpha\bigl(G_L(x - y) - G_L(y)\bigr)$ and $\alpha \in (0, 2]$. By Cauchy's theorem (shifting each integration contour from $[0, 2\pi]$ to $[0, 2\pi] + i a_y$),
$$
\mathbb{E}_{\mu_{L;0,T}}[\cos(\theta_x - \theta_0)] = \mathrm{Re}\,\mathbb{E}_{\mu_{L;0,T}}[e^{i(\theta_x - \theta_0)}] \le \exp\!\left(-(a_x - a_0) + \frac{1}{T}\sum_{\{y, z\}} \bigl(\cosh(a_y - a_z) - 1\bigr)\right),
$$
where the sum runs over undirected nearest-neighbor edges $\{y, z\}$ of $\Lambda_L$ and we used $\mathrm{Re}\cos(\theta_y - \theta_z + i(a_y - a_z)) = \cos(\theta_y - \theta_z)\cosh(a_y - a_z) \le \cos(\theta_y - \theta_z) + (\cosh(a_y - a_z) - 1)$. By the edge bound above, $|a_y - a_z| \le 2\alpha\cdot\frac{1}{4} = \frac{\alpha}{2} \le 1$ on every edge. For $|u| \le 1$, $\cosh u - 1 = \sum_{n=1}^\infty \frac{u^{2n}}{(2n)!} \le (\cosh 1 - 1) u^2 < \frac{3}{5} u^2$ (verified rationally in `P17`). Now $a_x - a_0 = 2\alpha(G_L(0) - G_L(x))$ and
$$
\sum_{\{y, z\}} (a_y - a_z)^2 = \langle a, (-\Delta_{\Lambda_L}) a \rangle = \alpha^2\langle G_L(x - \cdot) - G_L(\cdot), \delta_x - \delta_0 \rangle = 2\alpha^2\bigl(G_L(0) - G_L(x)\bigr).
$$
Substituting gives
$$
\mathbb{E}_{\mu_{L;0,T}}[\cos(\theta_x - \theta_0)] \le \exp\!\left(\!\left(-2\alpha + \frac{6\alpha^2}{5T}\right)\bigl(G_L(0) - G_L(x)\bigr)\right).
$$
Choosing $\alpha = \min\!\left(\frac{5T}{6}, 2\right) \in (0, 2]$ gives $-2\alpha + \frac{6\alpha^2}{5T} \le -\min\!\left(\frac{5T}{6}, 2\right)$ for all $T > 0$. Since $G_L(0) - G_L(x) = \frac{1}{2\pi}\ln|x|_L + O(1)$ uniformly on $\Lambda_L$, averaging over $x \in \Lambda_L$ yields $Q_L(0, T) \to 0$ as $L \to \infty$ for every $T > 0$. (Notice why this proof fails for $A > 0$: by Theorem 1(2), no potential $H$ exists.)

**Part (2).** Direct differentiation of $H_{\mathrm{XY}}(\theta) = -\frac{1}{2}\sum_x\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x)$ gives $\partial_{\theta_x} H_{\mathrm{XY}} = -\sum_{\mathbf{a}\in E}\sin(\theta_{x+\mathbf{a}} - \theta_x) = -b_x^{(0)}$ and $\partial_{\theta_x}^2 H_{\mathrm{XY}} = \sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x)$, hence $\Delta H_{\mathrm{XY}} = -2 H_{\mathrm{XY}}$. Applying the stationarity identity $\mathbb{E}_{\mu_L}[\mathcal{L}_{A,T} H_{\mathrm{XY}}] = 0$ yields
$$
0 = \mathbb{E}_{\mu_L}\!\left[-\|b^{(0)}\|_2^2 - A\,b^{(0)}\cdot b^{(1)} - 2T H_{\mathrm{XY}}\right],
$$
and by $(\Lambda_L \rtimes D_4)$-invariance (Theorem 1(1)), $-\mathbb{E}_{\mu_L}[H_{\mathrm{XY}}] = 2 L^2\,C_1(L; A, T)$. Finally, expanding $\rho_{L;A,T} = \rho_{L;0,T}(1 + A u_1 + O(A^2))$ in $\mathcal{L}_{A,T}^*\rho_{L;A,T} = 0$ and using self-adjointness $\mathcal{L}_{0,T}^*(\rho_{L;0,T} u_1) = \rho_{L;0,T}\mathcal{L}_{0,T} u_1$ gives $\mathcal{L}_{0,T} u_1 = \rho_{L;0,T}^{-1}\nabla\cdot(b^{(1)}\rho_{L;0,T}) = \nabla\cdot b^{(1)} + \frac{1}{T} b^{(1)}\cdot b^{(0)}$. Then $J/\rho_{L;A,T} = A(b^{(1)} - T\nabla u_1) + O(A^2)$, so $\Sigma_L(A, T) = A^2\,\sigma_2(L, T) + O(A^4)$ with $\sigma_2(L, T) = \frac{1}{T}\mathbb{E}_{\mu_{L;0,T}}[\|b^{(1)} - T\nabla u_1\|_2^2] > 0$ (strictly positive since $b^{(1)}$ is not a gradient by Theorem 1(2)). $\square$

---

## 7. References

Only references present in the PC-90872 problem statement are cited:
1. D. Dopierala, H. Chaté, X.-q. Shi, A. Solon, "Inescapable Anisotropy of Nonreciprocal XY Models", *Phys. Rev. Lett.* **135**, 088302 (2025), arXiv:2503.14466.
2. P. Popli, A. Maitra, S. Ramaswamy, "Ordering and Defect Cloaking in Nonreciprocal Lattice XY Models", *Phys. Rev. Lett.* **135**, 088303 (2025), arXiv:2503.06480.
3. G. Bandini, A. Jelić, A. Gambassi, "Proactivity and pinning in the non-reciprocal XY model with vision anisotropy", arXiv:2606.27310 (2026).
