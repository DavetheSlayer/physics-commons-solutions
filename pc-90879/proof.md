# Partial Progress on PC-90879: Exact Conservation Laws, Modulated-Energy Stability, Zero-Set Obstructions, Bogoliubov Equipartition, and Small-Scale Concentration for the 3D Gross–Pitaevskii Equation in the Joint Semiclassical and Low-Mach Limit

## 0. Setup, Exact Notation, and Honest Open Status

We work directly in the exact setting of **PC-90879** (issue #7242). Let $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ be the three-dimensional flat torus of volume $|\mathbb{T}^3| = (2\pi)^3$. For $\varepsilon > 0$, consider the unforced, conservative three-dimensional Gross–Pitaevskii equation (GPE):

$$i\varepsilon\,\partial_t \psi \;=\; -\frac{\varepsilon^2}{2}\,\Delta\psi \;+\; \frac{1}{\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)\psi, \qquad x \in \mathbb{T}^3, \quad t \in \mathbb{R}, \tag{GPE}$$

with initial datum $\psi(\cdot, 0) = \psi^0 \in H^2(\mathbb{T}^3; \mathbb{C})$. In this joint semiclassical and low-Mach scaling:
- quantum of circulation $\kappa = 2\pi\varepsilon$,
- speed of sound $c = 1/\varepsilon$ (macroscopic Mach number $\mathrm{Ma} = \varepsilon$),
- healing length $\xi = \varepsilon^2/\sqrt{2}$ (so $2\xi^2 = \varepsilon^4$),
- Bogoliubov dispersion relation around $|\psi| = 1$: $\omega_B(k) = (|k|/\varepsilon)\sqrt{1 + \tfrac{1}{2}\xi^2 |k|^2}$.

For every fixed $\varepsilon > 0$ and $\psi^0 \in H^2(\mathbb{T}^3; \mathbb{C})$, (GPE) admits a unique global solution $\psi \in C(\mathbb{R}; H^2(\mathbb{T}^3; \mathbb{C}))$ [17] conserving mass, total momentum, and total energy:

$$M(\psi) := \int_{\mathbb{T}^3} |\psi|^2\,dx, \qquad \mathbf{P}(\psi) := \int_{\mathbb{T}^3} \mathbf{j}(\psi)\,dx, \qquad E_\varepsilon(\psi) := \int_{\mathbb{T}^3}\left(\frac{\varepsilon^2}{2}|\nabla\psi|^2 + \frac{1}{2\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)^2\right)dx,$$

where $\rho := |\psi|^2$ and $\mathbf{j}(\psi) := \varepsilon\operatorname{Im}(\bar\psi\nabla\psi)$. The density-weighted velocity is

$$\mathbf{w}(\psi)(x) := \begin{cases} \mathbf{j}(\psi)(x)/|\psi(x)|, & \psi(x) \neq 0, \\ 0, & \psi(x) = 0. \end{cases}$$

With $\mathbb{P}$ denoting the orthogonal projection in $L^2(\mathbb{T}^3; \mathbb{R}^3)$ onto divergence-free vector fields with zero spatial mean, $\mathbf{w}^i := \mathbb{P}\mathbf{w}$, and $\mathbf{w}^c := \mathbf{w} - \mathbf{w}^i$, Lagrange's identity $\varepsilon^2|\nabla\psi|^2 = |\mathbf{w}(\psi)|^2 + \varepsilon^2|\nabla|\psi||^2$ a.e. splits the energy into four non-negative parts:

$$E_\varepsilon(\psi) \;=\; E_{\mathrm{kin}}^i(\psi) + E_{\mathrm{kin}}^c(\psi) + E_{\mathrm{q}}(\psi) + E_{\mathrm{int}}(\psi),$$

where $E_{\mathrm{kin}}^i = \tfrac{1}{2}\|\mathbf{w}^i\|_{L^2}^2$, $E_{\mathrm{kin}}^c = \tfrac{1}{2}\|\mathbf{w}^c\|_{L^2}^2$, $E_{\mathrm{q}} = \tfrac{\varepsilon^2}{2}\|\nabla|\psi|\|_{L^2}^2$, and $E_{\mathrm{int}} = \tfrac{1}{2\varepsilon^2}\||\psi|^2 - 1\|_{L^2}^2$. We also write $E_{\mathrm{kin}} := E_{\mathrm{kin}}^i + E_{\mathrm{kin}}^c = \tfrac{1}{2}\|\mathbf{w}\|_{L^2}^2$.

A sequence $\{(\varepsilon_k, \psi_k^0)\}_{k=1}^\infty$ with $\varepsilon_k \to 0^+$ and $\psi_k^0 \in H^2(\mathbb{T}^3; \mathbb{C})$ is *admissible* if:
1. $M(\psi_k^0) = (2\pi)^3$ for every $k$;
2. $\mathbf{P}(\psi_k^0) = 0$ for every $k$;
3. there exists a nonzero, divergence-free, zero-mean $\mathbf{w}_0 \in L^2(\mathbb{T}^3; \mathbb{R}^3)$ such that $\|\mathbf{w}(\psi_k^0) - \mathbf{w}_0\|_{L^2(\mathbb{T}^3)} \to 0$ and $E_{\varepsilon_k}(\psi_k^0) \to E_0 := \tfrac{1}{2}\|\mathbf{w}_0\|_{L^2(\mathbb{T}^3)}^2$.

**Explicit Open Status.** Both the **Main Task** (existence or non-existence of an admissible family with $\liminf_{k\to\infty} E_{\mathrm{kin}}^i(\psi_k(T))/E_{\mathrm{kin}}^i(\psi_k^0) \le 1 - c$) and the **Milestone** (existence of an admissible family with weak-$L^2$ flow-energy defect $\tfrac{1}{2}\|\mathbf{w}(T)\|_{L^2}^2 \le (1-c)\tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2$) remain **OPEN**. This package establishes five unconditional, self-contained structural theorems directly on (GPE) and its admissible class.

---

## Theorem 1: Exact Madelung–Korteweg Stress-Tensor Conservation Law and Dissipative Measure-Valued (DMV) 3D Euler Limit

**Statement.**
**(a) Exact local conservation laws and tensor Lagrange identity.** For every solution $\psi \in C(\mathbb{R}; H^2(\mathbb{T}^3; \mathbb{C}))$ of (GPE), the mass density $\rho = |\psi|^2$ and momentum density $\mathbf{j} = \varepsilon\operatorname{Im}(\bar\psi\nabla\psi)$ satisfy (in the sense of distributions, and classically when $\psi \in H^4$)

$$\partial_t \rho + \nabla\cdot\mathbf{j} = 0, \qquad \partial_t j_a + \sum_{b=1}^3 \partial_b \Sigma_{ab} = 0 \quad (a = 1, 2, 3), \tag{1.1}$$

where the symmetric Madelung–Korteweg stress tensor $\Sigma_{ab}$ is

$$\Sigma_{ab} := \varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi) - \frac{\varepsilon^2}{4}\partial_a\partial_b(|\psi|^2) + \left(\frac{1}{2\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)^2 + \frac{1}{\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)\right)\delta_{ab}. \tag{1.2}$$

Moreover, the tensor Lagrange identity

$$\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi) = w_a w_b + \varepsilon^2(\partial_a|\psi|)(\partial_b|\psi|) \tag{1.3}$$

holds almost everywhere on $\mathbb{T}^3$ for all $a, b \in \{1, 2, 3\}$, and the integrated trace satisfies the exact virial identity

$$\int_{\mathbb{T}^3}\operatorname{tr}(\Sigma)\,dx = 2E_{\mathrm{kin}}^i(\psi) + 2E_{\mathrm{kin}}^c(\psi) + 2E_{\mathrm{q}}(\psi) + 3E_{\mathrm{int}}(\psi) + \frac{3}{\varepsilon^2}\bigl(M(\psi) - (2\pi)^3\bigr). \tag{1.4}$$

**(b) Exact divergence-free weak formulation.** For every smooth divergence-free test vector field $\boldsymbol{\Phi} \in C_c^\infty((0, T)\times\mathbb{T}^3; \mathbb{R}^3)$ with $\nabla\cdot\boldsymbol{\Phi} = 0$, the linear pressure, nonlinear pressure, and Korteweg double-derivative terms vanish identically upon integration by parts, yielding

$$\int_0^T\int_{\mathbb{T}^3}\Bigl(\mathbf{j}\cdot\partial_t\boldsymbol{\Phi} + \bigl(\mathbf{w}\otimes\mathbf{w} + \varepsilon^2\nabla|\psi|\otimes\nabla|\psi|\bigr):\nabla\boldsymbol{\Phi}\Bigr)\,dx\,dt = 0. \tag{1.5}$$

**(c) Momentum–velocity coupling and DMV 3D Euler limit.** For every $\psi \in H^1(\mathbb{T}^3; \mathbb{C})$ with finite energy,

$$\|\mathbf{j}(\psi) - \mathbf{w}(\psi)\|_{L^1(\mathbb{T}^3)} \le 2\varepsilon\sqrt{E_{\mathrm{kin}}(\psi)\,E_{\mathrm{int}}(\psi)} \le \varepsilon E_\varepsilon(\psi), \tag{1.6}$$

and whenever $\mathbf{P}(\psi) = 0$, the spatial mean $\overline{\mathbf{w}} := (2\pi)^{-3}\int_{\mathbb{T}^3}\mathbf{w}(\psi)\,dx$ satisfies

$$\frac{1}{2}\|\overline{\mathbf{w}}\|_{L^2(\mathbb{T}^3)}^2 \le \frac{\varepsilon^2}{2(2\pi)^3}E_\varepsilon(\psi)^2. \tag{1.7}$$

Consequently, for any admissible family $\{(\varepsilon_k, \psi_k^0)\}$ with $E_{\varepsilon_k}(\psi_k^0) \to E_0 = \tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2$, along a subsequence:
1. $\mathbf{w}(\psi_k) \rightharpoonup^* \mathbf{w}$ in $L^\infty(0, T; L^2(\mathbb{T}^3; \mathbb{R}^3))$, where $\mathbf{w}(t)$ is divergence-free and zero-mean for a.e. $t \in (0, T)$, and $\mathbf{w}^c(\psi_k) \rightharpoonup^* 0$ in $L^\infty(0, T; L^2(\mathbb{T}^3; \mathbb{R}^3))$;
2. $\mathbf{w}$ is a dissipative measure-valued (DMV) solution of the 3D incompressible Euler equations:

$$\int_0^T\int_{\mathbb{T}^3}\bigl(\mathbf{w}\cdot\partial_t\boldsymbol{\Phi} + (\mathbf{w}\otimes\mathbf{w}):\nabla\boldsymbol{\Phi}\bigr)\,dx\,dt + \int_0^T\int_{\mathbb{T}^3}\nabla\boldsymbol{\Phi}:d\mathcal{R} = 0, \tag{1.8}$$

where $\mathcal{R} = \operatorname{w*-}\lim_{k\to\infty}\bigl((\mathbf{w}_k - \mathbf{w})^{\otimes 2} + \varepsilon_k^2(\nabla|\psi_k|)^{\otimes 2}\bigr)dx\,dt$ is a positive semi-definite symmetric $3\times 3$ matrix-valued Radon measure on $[0, T]\times\mathbb{T}^3$;
3. letting $\mu_{\mathrm{int}} := \operatorname{w*-}\lim_{k\to\infty}\tfrac{1}{2\varepsilon_k^2}(|\psi_k|^2 - 1)^2 dx\,dt$, the exact energy-defect balance holds for every $0 \le t_1 < t_2 \le T$:

$$\frac{1}{2}\operatorname{tr}(\mathcal{R})([t_1, t_2]\times\mathbb{T}^3) + \mu_{\mathrm{int}}([t_1, t_2]\times\mathbb{T}^3) = \int_{t_1}^{t_2}\left(E_0 - \frac{1}{2}\|\mathbf{w}(t)\|_{L^2}^2\right)dt. \tag{1.9}$$

Moreover, the total weak-$L^2$ defect decomposes into an incompressible oscillation defect $\mu_{\mathrm{osc}}^i := \operatorname{w*-}\lim\tfrac{1}{2}|\mathbf{w}_k^i - \mathbf{w}|^2 dx\,dt$ and the non-flow energy defect $\mu_{\mathrm{non\text{-}flow}} := \operatorname{w*-}\lim\bigl(\tfrac{1}{2}|\mathbf{w}_k^c|^2 + \tfrac{\varepsilon_k^2}{2}|\nabla|\psi_k||^2 + \tfrac{1}{2\varepsilon_k^2}(|\psi_k|^2 - 1)^2\bigr)dx\,dt$, so $\tfrac{1}{2}\operatorname{tr}(\mathcal{R}) + \mu_{\mathrm{int}} = \mu_{\mathrm{osc}}^i + \mu_{\mathrm{non\text{-}flow}}$ after spatial integration.

### Proof of Theorem 1

**Step 1 (Mass and momentum conservation).** By density of $H^4(\mathbb{T}^3)$ in $H^2(\mathbb{T}^3)$ and continuous dependence of (GPE) in $H^2$ [17], it suffices to verify (1.1) for smooth solutions $\psi$ and pass to the distributional limit. From (GPE),

$$\partial_t\psi = \frac{i\varepsilon}{2}\Delta\psi - \frac{i}{\varepsilon^3}(\rho - 1)\psi.$$

For mass conservation:

$$\partial_t\rho = 2\operatorname{Re}(\bar\psi\partial_t\psi) = -\varepsilon\operatorname{Im}(\bar\psi\Delta\psi) = -\sum_{a=1}^3\partial_a\bigl(\varepsilon\operatorname{Im}(\bar\psi\partial_a\psi)\bigr) = -\nabla\cdot\mathbf{j},$$

since $\operatorname{Im}(\partial_a\bar\psi\,\partial_a\psi) = \operatorname{Im}(|\partial_a\psi|^2) = 0$.

For momentum conservation, fix $a \in \{1, 2, 3\}$:

$$\partial_t j_a = \varepsilon\operatorname{Im}\bigl(\partial_t\bar\psi\,\partial_a\psi + \bar\psi\,\partial_a\partial_t\psi\bigr).$$

Substituting $\partial_t\psi = \frac{i\varepsilon}{2}\Delta\psi - \frac{i}{\varepsilon^3}(\rho - 1)\psi$, the nonlinear part contributes

$$\varepsilon\operatorname{Im}\left(\frac{i}{\varepsilon^3}(\rho - 1)\bar\psi\partial_a\psi - \frac{i}{\varepsilon^3}\bar\psi\partial_a\bigl((\rho - 1)\psi\bigr)\right) = -\frac{1}{\varepsilon^2}\rho\,\partial_a\rho = -\partial_a\left(\frac{1}{2\varepsilon^2}(\rho - 1)^2 + \frac{1}{\varepsilon^2}(\rho - 1)\right),$$

since $\partial_a\bigl(\tfrac{1}{2}(\rho - 1)^2 + (\rho - 1)\bigr) = (\rho - 1 + 1)\partial_a\rho = \rho\,\partial_a\rho$.

The dispersive part contributes

$$\varepsilon\operatorname{Im}\left(-\frac{i\varepsilon}{2}\Delta\bar\psi\,\partial_a\psi + \frac{i\varepsilon}{2}\bar\psi\,\partial_a\Delta\psi\right) = \frac{\varepsilon^2}{2}\operatorname{Re}\bigl(\bar\psi\,\partial_a\Delta\psi - \Delta\bar\psi\,\partial_a\psi\bigr).$$

Now compute the divergence of the first two terms in $\Sigma_{ab}$:

$$\sum_{b=1}^3\partial_b\bigl(\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi)\bigr) = \varepsilon^2\sum_{b=1}^3\operatorname{Re}(\partial_a\partial_b\bar\psi\,\partial_b\psi) + \varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\Delta\psi),$$

while from $\Delta\rho = 2\operatorname{Re}(\bar\psi\Delta\psi) + 2\sum_{b=1}^3|\partial_b\psi|^2$, differentiating in $x_a$ gives

$$-\frac{\varepsilon^2}{4}\partial_a\Delta\rho = -\frac{\varepsilon^2}{2}\operatorname{Re}(\partial_a\bar\psi\,\Delta\psi + \bar\psi\,\partial_a\Delta\psi) - \varepsilon^2\sum_{b=1}^3\operatorname{Re}(\partial_a\partial_b\bar\psi\,\partial_b\psi).$$

Adding the two expressions cancels the $\partial_a\partial_b\bar\psi\,\partial_b\psi$ sum identically and yields

$$\sum_{b=1}^3\partial_b\left(\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi) - \frac{\varepsilon^2}{4}\partial_a\partial_b\rho\right) = \frac{\varepsilon^2}{2}\operatorname{Re}(\partial_a\bar\psi\,\Delta\psi - \bar\psi\,\partial_a\Delta\psi) = -\frac{\varepsilon^2}{2}\operatorname{Re}(\bar\psi\,\partial_a\Delta\psi - \Delta\bar\psi\,\partial_a\psi).$$

Combining the dispersive and nonlinear parts gives $\partial_t j_a + \sum_{b=1}^3\partial_b\Sigma_{ab} = 0$.

**Step 2 (Tensor Lagrange identity and trace virial).** On the set $\{\psi \neq 0\}$, multiply $\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi)$ by $\rho = \bar\psi\psi$:

$$\rho\,\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi) = \varepsilon^2\operatorname{Re}\bigl((\psi\partial_a\bar\psi)(\bar\psi\partial_b\psi)\bigr) = \varepsilon^2\operatorname{Re}\bigl(\overline{\bar\psi\partial_a\psi}\,(\bar\psi\partial_b\psi)\bigr).$$

Writing $\bar\psi\partial_a\psi = \tfrac{1}{2}\partial_a\rho + \tfrac{i}{\varepsilon}j_a$ gives

$$\rho\,\varepsilon^2\operatorname{Re}(\partial_a\bar\psi\,\partial_b\psi) = \frac{\varepsilon^2}{4}(\partial_a\rho)(\partial_b\rho) + j_a j_b.$$

Dividing by $\rho = |\psi|^2$ and noting that $\partial_a\rho/(2|\psi|) = \partial_a|\psi|$ and $j_a/|\psi| = w_a$ yields (1.3) on $\{\psi \neq 0\}$. On $\{\psi = 0\}$, $\nabla\psi = 0$ and $\nabla|\psi| = 0$ a.e. by Stampacchia's lemma for $H^1(\mathbb{T}^3)$ functions, so both sides of (1.3) vanish a.e. on $\{\psi = 0\}$ as well. Taking the trace of (1.2), integrating over $\mathbb{T}^3$, and noting that $\int_{\mathbb{T}^3}\Delta\rho\,dx = 0$ by periodicity yields (1.4).

**Step 3 (Divergence-free weak formulation).** Testing $\partial_t j_a + \sum_b\partial_b\Sigma_{ab} = 0$ against $\boldsymbol{\Phi} \in C_c^\infty((0, T)\times\mathbb{T}^3; \mathbb{R}^3)$ with $\nabla\cdot\boldsymbol{\Phi} = 0$ and integrating by parts gives

$$\int_0^T\int_{\mathbb{T}^3}\left(\mathbf{j}\cdot\partial_t\boldsymbol{\Phi} + \sum_{a,b=1}^3\Sigma_{ab}\,\partial_b\Phi_a\right)dx\,dt = 0.$$

The isotropic pressure term satisfies $\sum_{a,b}P(\rho)\delta_{ab}\,\partial_b\Phi_a = P(\rho)(\nabla\cdot\boldsymbol{\Phi}) = 0$, and the Korteweg double-derivative term satisfies

$$\sum_{a,b=1}^3\int_{\mathbb{T}^3}\partial_a\partial_b\rho\,\partial_b\Phi_a\,dx = -\sum_{b=1}^3\int_{\mathbb{T}^3}\partial_b\rho\,\partial_b(\nabla\cdot\boldsymbol{\Phi})\,dx = 0.$$

Substituting (1.3) yields (1.5).

**Step 4 (Coupling bounds and DMV Euler limit).** Since $|\mathbf{j} - \mathbf{w}| = |\mathbf{w}|\cdot\bigl||\psi| - 1\bigr|$ a.e. and $\bigl||\psi| - 1\bigr| = \bigl||\psi|^2 - 1\bigr|/(|\psi| + 1) \le \bigl||\psi|^2 - 1\bigr|$, Cauchy–Schwarz and AM–GM give

$$\|\mathbf{j} - \mathbf{w}\|_{L^1(\mathbb{T}^3)} \le \|\mathbf{w}\|_{L^2}\||\psi|^2 - 1\|_{L^2} = \sqrt{2E_{\mathrm{kin}}}\,\sqrt{2\varepsilon^2 E_{\mathrm{int}}} = 2\varepsilon\sqrt{E_{\mathrm{kin}} E_{\mathrm{int}}} \le \varepsilon(E_{\mathrm{kin}} + E_{\mathrm{int}}) \le \varepsilon E_\varepsilon(\psi),$$

proving (1.6). When $\mathbf{P}(\psi) = \int\mathbf{j}\,dx = 0$, $|\int\mathbf{w}\,dx| = |\int(\mathbf{w} - \mathbf{j})\,dx| \le \varepsilon E_\varepsilon(\psi)$, and therefore $\tfrac{1}{2}\|\overline{\mathbf{w}}\|_{L^2}^2 = \tfrac{1}{2}(2\pi)^{-3}|\int\mathbf{w}\,dx|^2 \le \frac{\varepsilon^2}{2(2\pi)^3}E_\varepsilon(\psi)^2$, proving (1.7).

Now let $\{(\varepsilon_k, \psi_k^0)\}$ be admissible with $E_{\varepsilon_k}(\psi_k(t)) = E_{\varepsilon_k}(\psi_k^0) \to E_0$. Then $\{\mathbf{w}_k := \mathbf{w}(\psi_k)\}$ is uniformly bounded in $L^\infty(0, T; L^2(\mathbb{T}^3; \mathbb{R}^3))$, so along a subsequence $\mathbf{w}_k \rightharpoonup^* \mathbf{w}$ in $L^\infty(0, T; L^2(\mathbb{T}^3))$. For any scalar $\eta \in C_c^\infty((0, T)\times\mathbb{T}^3)$, testing $\partial_t\rho_k + \nabla\cdot\mathbf{j}_k = 0$ gives

$$\left|\int_0^T\int_{\mathbb{T}^3}\mathbf{w}_k\cdot\nabla\eta\,dx\,dt\right| \le \left|\int_0^T\int_{\mathbb{T}^3}(\rho_k - 1)\partial_t\eta\,dx\,dt\right| + \left|\int_0^T\int_{\mathbb{T}^3}(\mathbf{w}_k - \mathbf{j}_k)\cdot\nabla\eta\,dx\,dt\right| = O(\varepsilon_k) \to 0,$$

since $\|\rho_k - 1\|_{L^2} \le \sqrt{2}\varepsilon_k E_{\varepsilon_k}^{1/2} = O(\varepsilon_k)$ and $\|\mathbf{w}_k - \mathbf{j}_k\|_{L^1} = O(\varepsilon_k)$. Thus $\nabla\cdot\mathbf{w}(t) = 0$ in $\mathcal{D}'(\mathbb{T}^3)$ for a.e. $t$, and by (1.7) $\int_{\mathbb{T}^3}\mathbf{w}(t)\,dx = 0$ for a.e. $t$. Hence $\mathbb{P}\mathbf{w} = \mathbf{w}$, and since $\mathbb{P}$ is self-adjoint and bounded on $L^2$, $\mathbf{w}_k^i = \mathbb{P}\mathbf{w}_k \rightharpoonup^* \mathbb{P}\mathbf{w} = \mathbf{w}$ and $\mathbf{w}_k^c = (I - \mathbb{P})\mathbf{w}_k \rightharpoonup^* 0$.

The non-negative Radon measures $\bigl((\mathbf{w}_k - \mathbf{w})^{\otimes 2} + \varepsilon_k^2(\nabla|\psi_k|)^{\otimes 2}\bigr)dx\,dt$ and $\tfrac{1}{2\varepsilon_k^2}(\rho_k - 1)^2 dx\,dt$ have total mass bounded uniformly by $2 T E_{\varepsilon_k}(\psi_k^0)$, so passing to a further subsequence they converge weakly-$*$ to a symmetric positive semi-definite matrix-valued Radon measure $\mathcal{R}$ and a non-negative Radon measure $\mu_{\mathrm{int}}$. Expanding $\mathbf{w}_k\otimes\mathbf{w}_k = \mathbf{w}\otimes\mathbf{w} + (\mathbf{w}_k - \mathbf{w})\otimes\mathbf{w} + \mathbf{w}\otimes(\mathbf{w}_k - \mathbf{w}) + (\mathbf{w}_k - \mathbf{w})^{\otimes 2}$ in (1.5) and using $\mathbf{j}_k - \mathbf{w}_k \to 0$ in $L^\infty_t L^1_x$ yields (1.8). Taking the trace of $\mathcal{R}$ and using $\int_{\mathbb{T}^3}|\mathbf{w}_k - \mathbf{w}|^2 dx = \int_{\mathbb{T}^3}|\mathbf{w}_k|^2 dx - \int_{\mathbb{T}^3}|\mathbf{w}|^2 dx + o(1)$ together with conservation of $E_{\varepsilon_k}(\psi_k(t)) = E_{\varepsilon_k}(\psi_k^0) \to E_0$ gives (1.9). Finally, since $\mathbf{w}_k^i - \mathbf{w}$ is orthogonal in $L^2(\mathbb{T}^3)$ to $\mathbf{w}_k^c$, $\|\mathbf{w}_k - \mathbf{w}\|_{L^2}^2 = \|\mathbf{w}_k^i - \mathbf{w}\|_{L^2}^2 + \|\mathbf{w}_k^c\|_{L^2}^2$, yielding the decomposition into $\mu_{\mathrm{osc}}^i$ and $\mu_{\mathrm{non\text{-}flow}}$. $\square$

---

## Theorem 2: Self-Contained Quantitative Modulated-Energy Stability with Explicit $O(\varepsilon^2)$ Propagation Rate and Rate-of-Strain Obstruction

**Statement.** Let $(\mathbf{w}, p)$ be a classical (or Lipschitz) solution of the 3D incompressible Euler equations on $[0, T]\times\mathbb{T}^3$,

$$\partial_t\mathbf{w} + (\mathbf{w}\cdot\nabla)\mathbf{w} + \nabla p = 0, \qquad \nabla\cdot\mathbf{w} = 0, \qquad \int_{\mathbb{T}^3}\mathbf{w}\,dx = 0,$$

with $D\mathbf{w} := \tfrac{1}{2}(\nabla\mathbf{w} + (\nabla\mathbf{w})^T) \in L^1(0, T; L^\infty(\mathbb{T}^3))$, $p \in L^\infty(0, T; L^2(\mathbb{T}^3))$, and $\frac{Dp}{Dt} := \partial_t p + \mathbf{w}\cdot\nabla p \in L^2((0, T)\times\mathbb{T}^3)$. For any solution $\psi \in C([0, T]; H^2(\mathbb{T}^3; \mathbb{C}))$ of (GPE), define the modulated energy and pressure-shifted modulated energy:

$$\mathcal{H}_\varepsilon(t) := \frac{1}{2}\|\varepsilon\nabla\psi(t) - i\psi(t)\mathbf{w}(t)\|_{L^2}^2 + \frac{1}{2\varepsilon^2}\||\psi(t)|^2 - 1\|_{L^2}^2, \qquad \widetilde{\mathcal{H}}_\varepsilon(t) := \mathcal{H}_\varepsilon(t) + \int_{\mathbb{T}^3}\bigl(1 - |\psi(t)|^2\bigr)p(t)\,dx. \tag{2.1}$$

**(a) Exact modulated-energy identity.** Almost everywhere on $[0, T]$,

$$\mathcal{H}_\varepsilon(t) = \frac{1}{2}\|\mathbf{w}(\psi(t)) - |\psi(t)|\mathbf{w}(t)\|_{L^2}^2 + E_{\mathrm{q}}(\psi(t)) + E_{\mathrm{int}}(\psi(t)), \tag{2.2}$$

and

$$\frac{d}{dt}\widetilde{\mathcal{H}}_\varepsilon(t) = -\int_{\mathbb{T}^3}\Bigl(\bigl(\mathbf{w}(\psi) - |\psi|\mathbf{w}\bigr)^{\otimes 2} + \varepsilon^2(\nabla|\psi|)^{\otimes 2}\Bigr):D\mathbf{w}\,dx - \int_{\mathbb{T}^3}\bigl(|\psi|^2 - 1\bigr)\frac{Dp}{Dt}\,dx. \tag{2.3}$$

**(b) Explicit $O(\varepsilon^2)$ Gronwall bound.** Let $\mu(t) := 2\|D\mathbf{w}(t)\|_{L^\infty_{\mathrm{op}}} + 1$, where $\|D\mathbf{w}(x, t)\|_{\mathrm{op}} := \max_{|\mathbf{u}|=1}|\mathbf{u}^T D\mathbf{w}(x, t)\mathbf{u}|$, and set $A(t) := \int_0^t 2\mu(s)\,ds$. Then for all $t \in [0, T]$,

$$\frac{1}{2}\mathcal{H}_\varepsilon(t) - \varepsilon^2\|p(t)\|_{L^2}^2 \;\le\; \widetilde{\mathcal{H}}_\varepsilon(t) \;\le\; \frac{3}{2}\mathcal{H}_\varepsilon(t) + \varepsilon^2\|p(t)\|_{L^2}^2, \tag{2.4}$$

and

$$\mathcal{H}_\varepsilon(t) \;\le\; 2e^{A(t)}\left(\frac{3}{2}\mathcal{H}_\varepsilon(0) + \varepsilon^2\|p(0)\|_{L^2}^2 + \varepsilon^2\int_0^t e^{-A(s)}\left(2\mu(s)\|p(s)\|_{L^2}^2 + \frac{1}{2}\left\|\frac{Dp}{Dt}(s)\right\|_{L^2}^2\right)ds\right) + 2\varepsilon^2\|p(t)\|_{L^2}^2. \tag{2.5}$$

In particular, for any steady planar shear flow $\mathbf{w}(x) = (0, 0, A_0\sin x_1)$ (which satisfies $p \equiv 0$, $Dp/Dt \equiv 0$, and $\|D\mathbf{w}\|_{L^\infty_{\mathrm{op}}} = \tfrac{1}{2}|A_0|$), the exact zero-error bound $\mathcal{H}_\varepsilon(t) \le e^{|A_0|t}\mathcal{H}_\varepsilon(0)$ holds for all $t \ge 0$.

**(c) Non-flow energy control and rate-of-strain obstruction.** For all $t \in [0, T]$,

$$E_{\mathrm{kin}}^c(\psi(t)) + E_{\mathrm{q}}(\psi(t)) + E_{\mathrm{int}}(\psi(t)) \;\le\; 2\bigl(1 + \varepsilon^2\|\mathbf{w}(t)\|_{L^\infty}^2\bigr)\mathcal{H}_\varepsilon(t). \tag{2.6}$$

Consequently, for any admissible family $\{(\varepsilon_k, \psi_k^0)\}$ approximating $\mathbf{w}_0 = \mathbf{w}(0)$, we have $\mathcal{H}_{\varepsilon_k}(0) \to 0$, hence $\mathcal{H}_{\varepsilon_k}(t) \to 0$ and $E_{\mathrm{kin}}^i(\psi_k(t))/E_{\mathrm{kin}}^i(\psi_k^0) \to 1$ uniformly on $[0, T]$. Any positive resolution of the Main Task on $[0, T]$ therefore requires $\int_0^T \|D\mathbf{w}(s)\|_{L^\infty_{\mathrm{op}}}\,ds = +\infty$ (either non-Lipschitz initial datum $\mathbf{w}_0$ or finite-time loss of Lipschitz regularity of 3D incompressible Euler).

### Proof of Theorem 2

**Step 1 (Proof of (2.2) and (2.3)).** Expanding $|\varepsilon\nabla\psi - i\psi\mathbf{w}|^2 = \varepsilon^2|\nabla\psi|^2 - 2\mathbf{j}(\psi)\cdot\mathbf{w} + |\psi|^2|\mathbf{w}|^2$ and applying Lagrange's identity $\varepsilon^2|\nabla\psi|^2 = |\mathbf{w}(\psi)|^2 + \varepsilon^2|\nabla|\psi||^2$ together with $\mathbf{j}(\psi) = |\psi|\mathbf{w}(\psi)$ gives $|\varepsilon\nabla\psi - i\psi\mathbf{w}|^2 = |\mathbf{w}(\psi) - |\psi|\mathbf{w}|^2 + \varepsilon^2|\nabla|\psi||^2$ a.e., which proves (2.2).

Also from the expansion, $\mathcal{H}_\varepsilon(t) = E_\varepsilon(\psi(t)) - \int_{\mathbb{T}^3}\mathbf{j}\cdot\mathbf{w}\,dx + \tfrac{1}{2}\int_{\mathbb{T}^3}\rho|\mathbf{w}|^2\,dx$. Differentiating in time, using $\frac{d}{dt}E_\varepsilon(\psi(t)) = 0$, Theorem 1(a)–(b) (with $\nabla\cdot\mathbf{w} = 0$), and $\partial_t\mathbf{w} = -(\mathbf{w}\cdot\nabla)\mathbf{w} - \nabla p$:

$$\frac{d}{dt}\left(-\int_{\mathbb{T}^3}\mathbf{j}\cdot\mathbf{w}\,dx\right) = -\int_{\mathbb{T}^3}\bigl(w(\psi)_a w(\psi)_b + \varepsilon^2\partial_a|\psi|\,\partial_b|\psi|\bigr)\partial_b w_a\,dx + \int_{\mathbb{T}^3}\mathbf{j}\cdot\bigl((\mathbf{w}\cdot\nabla)\mathbf{w} + \nabla p\bigr)\,dx,$$

$$\frac{d}{dt}\left(\frac{1}{2}\int_{\mathbb{T}^3}\rho|\mathbf{w}|^2\,dx\right) = \frac{1}{2}\int_{\mathbb{T}^3}\mathbf{j}\cdot\nabla(|\mathbf{w}|^2)\,dx - \int_{\mathbb{T}^3}\rho\,\mathbf{w}\cdot\bigl((\mathbf{w}\cdot\nabla)\mathbf{w} + \nabla p\bigr)\,dx.$$

Since $\tfrac{1}{2}\mathbf{j}\cdot\nabla(|\mathbf{w}|^2) = j_b w_a\partial_b w_a$, $\mathbf{j}\cdot((\mathbf{w}\cdot\nabla)\mathbf{w}) = j_a w_b\partial_b w_a$, and $\rho\mathbf{w}\cdot((\mathbf{w}\cdot\nabla)\mathbf{w}) = \rho w_a w_b\partial_b w_a$, summing the velocity-gradient terms yields (using $j_a = |\psi|w(\psi)_a$, $\rho = |\psi|^2$, and symmetry of the tensor product)

$$-\int_{\mathbb{T}^3}\Bigl(\bigl(\mathbf{w}(\psi) - |\psi|\mathbf{w}\bigr)^{\otimes 2} + \varepsilon^2(\nabla|\psi|)^{\otimes 2}\Bigr):D\mathbf{w}\,dx.$$

For the pressure terms, $\frac{d}{dt}\int(1 - \rho)p\,dx = \int(\nabla\cdot\mathbf{j})p\,dx + \int(1 - \rho)\partial_t p\,dx = -\int\mathbf{j}\cdot\nabla p\,dx - \int(\rho - 1)\partial_t p\,dx$. The $\pm\int\mathbf{j}\cdot\nabla p\,dx$ terms cancel identically, and since $\nabla\cdot\mathbf{w} = 0$, $-\int\rho\,\mathbf{w}\cdot\nabla p\,dx = -\int(\rho - 1)\mathbf{w}\cdot\nabla p\,dx$. Adding the two yields (2.3).

**Step 2 (Proof of (2.4) and (2.5)).** By Cauchy–Schwarz and Young's inequality,

$$\left|\int_{\mathbb{T}^3}(1 - \rho)p\,dx\right| \le \|\rho - 1\|_{L^2}\|p\|_{L^2} \le \frac{1}{4\varepsilon^2}\|\rho - 1\|_{L^2}^2 + \varepsilon^2\|p\|_{L^2}^2 = \frac{1}{2}E_{\mathrm{int}} + \varepsilon^2\|p\|_{L^2}^2 \le \frac{1}{2}\mathcal{H}_\varepsilon + \varepsilon^2\|p\|_{L^2}^2,$$

which gives (2.4) and in particular $\mathcal{H}_\varepsilon(t) \le 2\widetilde{\mathcal{H}}_\varepsilon(t) + 2\varepsilon^2\|p(t)\|_{L^2}^2$. In (2.3), the symmetric strain term is bounded by

$$\|D\mathbf{w}(t)\|_{L^\infty_{\mathrm{op}}}\int_{\mathbb{T}^3}\bigl(|\mathbf{w}(\psi) - |\psi|\mathbf{w}|^2 + \varepsilon^2|\nabla|\psi||^2\bigr)dx \le 2\|D\mathbf{w}(t)\|_{L^\infty_{\mathrm{op}}}\mathcal{H}_\varepsilon(t),$$

and the pressure-derivative term is bounded by

$$\left|\int_{\mathbb{T}^3}(\rho - 1)\frac{Dp}{Dt}\,dx\right| \le \frac{1}{2\varepsilon^2}\|\rho - 1\|_{L^2}^2 + \frac{\varepsilon^2}{2}\left\|\frac{Dp}{Dt}\right\|_{L^2}^2 \le \mathcal{H}_\varepsilon(t) + \frac{\varepsilon^2}{2}\left\|\frac{Dp}{Dt}(t)\right\|_{L^2}^2.$$

Thus $\frac{d}{dt}\widetilde{\mathcal{H}}_\varepsilon(t) \le \mu(t)\mathcal{H}_\varepsilon(t) + \tfrac{\varepsilon^2}{2}\|\tfrac{Dp}{Dt}(t)\|_{L^2}^2 \le 2\mu(t)\widetilde{\mathcal{H}}_\varepsilon(t) + \varepsilon^2\bigl(2\mu(t)\|p(t)\|_{L^2}^2 + \tfrac{1}{2}\|\tfrac{Dp}{Dt}(t)\|_{L^2}^2\bigr)$. Applying Gronwall's inequality on $[0, t]$ and substituting (2.4) at $0$ and $t$ gives (2.5). For $\mathbf{w}(x) = (0, 0, A_0\sin x_1)$, $p \equiv 0$, so $\widetilde{\mathcal{H}}_\varepsilon \equiv \mathcal{H}_\varepsilon$ and (2.3) directly gives $\frac{d}{dt}\mathcal{H}_\varepsilon \le 2\|D\mathbf{w}\|_{L^\infty_{\mathrm{op}}}\mathcal{H}_\varepsilon = |A_0|\mathcal{H}_\varepsilon$, as $D\mathbf{w}$ has eigenvalues $\{0, \pm\tfrac{1}{2}A_0\cos x_1\}$.

**Step 3 (Proof of (2.6) and admissibility limit).** Since $\mathbf{w}(t)$ is divergence-free and zero-mean, $(I - \mathbb{P})\mathbf{w}(t) = 0$, so

$$\mathbf{w}^c(\psi) = (I - \mathbb{P})\bigl(\mathbf{w}(\psi) - |\psi|\mathbf{w}\bigr) + (I - \mathbb{P})\bigl((|\psi| - 1)\mathbf{w}\bigr).$$

By $L^2$-contractivity of $I - \mathbb{P}$ and $(a + b)^2 \le 2a^2 + 2b^2$,

$$E_{\mathrm{kin}}^c(\psi) = \frac{1}{2}\|\mathbf{w}^c(\psi)\|_{L^2}^2 \le \|\mathbf{w}(\psi) - |\psi|\mathbf{w}\|_{L^2}^2 + \|\mathbf{w}\|_{L^\infty}^2\||\psi| - 1\|_{L^2}^2 \le 2\bigl(\mathcal{H}_\varepsilon - E_{\mathrm{q}} - E_{\mathrm{int}}\bigr) + 2\varepsilon^2\|\mathbf{w}\|_{L^\infty}^2 E_{\mathrm{int}}.$$

Adding $E_{\mathrm{q}} + E_{\mathrm{int}}$ gives (2.6). Finally, for any admissible sequence with $\mathbf{w}_0 = \mathbf{w}(0) \in L^\infty$, $\mathcal{H}_{\varepsilon_k}(0) = E_{\varepsilon_k}(\psi_k^0) - \int\mathbf{j}(\psi_k^0)\cdot\mathbf{w}_0\,dx + \tfrac{1}{2}\int|\psi_k^0|^2|\mathbf{w}_0|^2 dx \to \tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2 - \|\mathbf{w}_0\|_{L^2}^2 + \tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2 = 0$ by (1.6) and $\|\rho_k^0 - 1\|_{L^2} \to 0$. Thus (2.5)–(2.6) force $E_{\mathrm{kin}}^c + E_{\mathrm{q}} + E_{\mathrm{int}} \to 0$ uniformly on $[0, T]$. $\square$

---

## Theorem 3: Zero-Set Geometric Obstructions for Admissible Families

**Statement.**
**(a) Topological non-vanishing obstruction (mandatory near-zeros).** Let $\psi \in H^2(\mathbb{T}^3; \mathbb{C})$ satisfy $m := \inf_{x\in\mathbb{T}^3}|\psi(x)| > 0$. Then for every smooth divergence-free zero-mean test field $\boldsymbol{\Phi} \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$,

$$\left|\int_{\mathbb{T}^3}\mathbf{w}(\psi)\cdot\boldsymbol{\Phi}\,dx\right| \;\le\; \frac{2\varepsilon}{m(1 + m)}\|\boldsymbol{\Phi}\|_{L^\infty(\mathbb{T}^3)}\sqrt{E_{\mathrm{int}}(\psi)\,E_{\mathrm{kin}}(\psi)}. \tag{3.1}$$

Consequently, for every admissible family $\{(\varepsilon_k, \psi_k^0)\}$ with nonzero limit $\mathbf{w}_0$,

$$\inf_{x\in\mathbb{T}^3}|\psi_k^0(x)| \;=\; O\!\left(\varepsilon_k\sqrt{E_{\mathrm{int}}(\psi_k^0)}\right) \;=\; o(\varepsilon_k) \qquad (k \to \infty). \tag{3.2}$$

In particular, no uniformly non-vanishing sequence can be admissible; and at any time $T > 0$ for which $\mathbf{w}^i(\psi_k(T))$ retains a nonzero weak-$L^2$ limit $\mathbf{w}(T) \neq 0$ with $E_{\mathrm{int}}(\psi_k(T)) \to 0$, one likewise has $\inf_{\mathbb{T}^3}|\psi_k(T)| = o(\varepsilon_k)$.

**(b) Modica–Mortola / Bogomol'nyi obstruction to codimension-1 nodal sheets.** For every $\psi \in H^1(\mathbb{T}^3; \mathbb{C})$,

$$\frac{\varepsilon^2}{2}|\nabla|\psi||^2 + \frac{1}{2\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)^2 \;\ge\; |\nabla|\psi||\,\bigl|1 - |\psi|^2\bigr| \qquad \text{a.e. on } \mathbb{T}^3, \tag{3.3}$$

with pointwise equality iff $\varepsilon|\nabla|\psi|| = \varepsilon^{-1}|1 - |\psi|^2|$ (saturated by the 1D dark soliton profile $r'(y) = \varepsilon^{-2}(1 - r(y)^2)$, i.e. $r(y) = \tanh(y/\varepsilon^2)$). In particular, if $\psi \in H^2(\mathbb{T}^3; \mathbb{C})$ has unit mean density $M(\psi) = (2\pi)^3$ and 1D-dependent modulus $|\psi|(x_1, x_2, x_3) = r(x_1)$ with $m := \min_{x_1\in\mathbb{T}^1} r(x_1) \in [0, 1]$, then

$$E_{\mathrm{q}}(\psi) + E_{\mathrm{int}}(\psi) \;\ge\; \frac{8\pi^2}{3}(1 - m)^2(2 + m), \tag{3.4}$$

and when $m = 0$, $E_{\mathrm{q}}(\psi) + E_{\mathrm{int}}(\psi) \ge \frac{16\pi^2}{3}$ independently of $\varepsilon$. Combining (a) and (b): **no sequence of 1D-modulus states $|\psi_k^0|(x) = r_k(x_1)$ can ever be admissible for PC-90879.**

**(c) Codimension-2 vortex-filament scaling.** By contrast, for a straight unit-winding quantized vortex filament $\psi_{\mathrm{vor}}(r, \theta, x_3) = f(r)e^{i\theta}$ of length $L$ with the piecewise-linear core ansatz $f(r) = \min(r/\xi, 1)$ ($\xi = \varepsilon^2/\sqrt{2}$) on a cylinder of radius $R > \xi$:
- the local core velocity is $v_{\mathrm{core}} = \kappa/(2\pi\xi) = \sqrt{2}/\varepsilon = \sqrt{2}\,c$ (so $\mathrm{Ma}_{\mathrm{loc}} = \sqrt{2}$ is strictly sonic and independent of $\varepsilon$);
- the exact core quantum and internal energies per unit length are $E_{\mathrm{q,core}}/L = \frac{\pi}{2}\varepsilon^2$ and $E_{\mathrm{int,core}}/L = \frac{\pi}{12}\varepsilon^2$ (sum $\frac{7\pi}{12}\varepsilon^2$), while the outer kinetic energy per unit length is $\pi\varepsilon^2\ln(R/\xi) = 2\pi\varepsilon^2|\ln\varepsilon| + O(\varepsilon^2)$.
Hence $N = O(1/\varepsilon)$ filaments of length $2\pi$ carry $O(1)$ macroscopic circulation with excess core energy $O(\varepsilon|\ln\varepsilon|) \to 0$.

### Proof of Theorem 3

**Step 1 (Proof of (a)).** By the Sobolev embedding $H^2(\mathbb{T}^3) \hookrightarrow C^0(\mathbb{T}^3)$, $\psi$ is continuous and satisfies $|\psi(x)| \ge m > 0$ everywhere on $\mathbb{T}^3$. Therefore the continuous map $u := \psi/|\psi| : \mathbb{T}^3 \to S^1$ lifts to $u(x) = \exp\bigl(i(\mathbf{n}\cdot x + \phi(x))\bigr)$ for a unique winding vector $\mathbf{n} \in \mathbb{Z}^3$ and a periodic real-valued function $\phi \in H^2(\mathbb{T}^3; \mathbb{R})$. Differentiating $\psi = |\psi|u$ gives $\mathbf{j}(\psi) = \varepsilon|\psi|^2(\mathbf{n} + \nabla\phi)$ and $\mathbf{w}(\psi) = |\psi|\mathbf{v}$, where $\mathbf{v} := \varepsilon(\mathbf{n} + \nabla\phi)$. Clearly $\|\mathbf{v}\|_{L^2} = \|\mathbf{w}(\psi)/|\psi|\|_{L^2} \le \frac{1}{m}\|\mathbf{w}(\psi)\|_{L^2}$.

For any smooth divergence-free zero-mean $\boldsymbol{\Phi} \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$, integration by parts gives $\int_{\mathbb{T}^3}\mathbf{v}\cdot\boldsymbol{\Phi}\,dx = \varepsilon\mathbf{n}\cdot\int_{\mathbb{T}^3}\boldsymbol{\Phi}\,dx - \varepsilon\int_{\mathbb{T}^3}\phi(\nabla\cdot\boldsymbol{\Phi})\,dx = 0$. Therefore,

$$\left|\int_{\mathbb{T}^3}\mathbf{w}(\psi)\cdot\boldsymbol{\Phi}\,dx\right| = \left|\int_{\mathbb{T}^3}(|\psi| - 1)\mathbf{v}\cdot\boldsymbol{\Phi}\,dx\right| \le \|\boldsymbol{\Phi}\|_{L^\infty}\||\psi| - 1\|_{L^2}\|\mathbf{v}\|_{L^2}.$$

Since $|\psi| \ge m$ implies $\bigl||\psi| - 1\bigr| = \bigl||\psi|^2 - 1\bigr|/(|\psi| + 1) \le \frac{1}{1+m}\bigl||\psi|^2 - 1\bigr|$, we have $\||\psi| - 1\|_{L^2} \le \frac{\sqrt{2}\,\varepsilon}{1+m}\sqrt{E_{\mathrm{int}}(\psi)}$. Multiplying by $\|\mathbf{v}\|_{L^2} \le \frac{\sqrt{2}}{m}\sqrt{E_{\mathrm{kin}}(\psi)}$ yields (3.1).

If $\{(\varepsilon_k, \psi_k^0)\}$ is admissible with nonzero divergence-free zero-mean limit $\mathbf{w}_0$, choose $\boldsymbol{\Phi} \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ divergence-free and zero-mean with $\delta_0 := \int_{\mathbb{T}^3}\mathbf{w}_0\cdot\boldsymbol{\Phi}\,dx > 0$. For all large $k$, $\int\mathbf{w}(\psi_k^0)\cdot\boldsymbol{\Phi}\,dx \ge \delta_0/2$. If $m_k := \inf_{\mathbb{T}^3}|\psi_k^0| > 0$, then (3.1) yields $m_k(1 + m_k) \le \frac{4}{\delta_0}\|\boldsymbol{\Phi}\|_{L^\infty}\varepsilon_k\sqrt{E_{\mathrm{int}}(\psi_k^0) E_{\mathrm{kin}}(\psi_k^0)} = o(\varepsilon_k)$ since $E_{\mathrm{int}}(\psi_k^0) \to 0$ and $E_{\mathrm{kin}}(\psi_k^0) \to E_0$. The same argument applies at $t = T$ whenever $\mathbf{w}^i(\psi_k(T)) \rightharpoonup \mathbf{w}(T) \neq 0$ and $E_{\mathrm{int}}(\psi_k(T)) \to 0$.

**Step 2 (Proof of (b)).** By the diamagnetic inequality, $|\psi| \in H^1(\mathbb{T}^3; \mathbb{R}_{\ge 0})$. Completing the square pointwise gives

$$\frac{\varepsilon^2}{2}|\nabla|\psi||^2 + \frac{1}{2\varepsilon^2}\bigl(|\psi|^2 - 1\bigr)^2 - |\nabla|\psi||\,\bigl|1 - |\psi|^2\bigr| = \frac{1}{2}\left(\varepsilon|\nabla|\psi|| - \frac{|1 - |\psi|^2|}{\varepsilon}\right)^2 \ge 0,$$

proving (3.3). Now assume $|\psi|(x) = r(x_1)$ with $r \in H^1(\mathbb{T}^1; \mathbb{R}_{\ge 0}) \hookrightarrow C^0(\mathbb{T}^1)$ and $M(\psi) = (2\pi)^3$. Then $\frac{1}{2\pi}\int_0^{2\pi} r(x_1)^2 dx_1 = 1$, so $r$ attains some value $\ge 1$ at a point $x_1^1 \in \mathbb{T}^1$, and attains $m = \min r \in [0, 1]$ at some point $x_1^0 \in \mathbb{T}^1$. Set $G(s) := \int_0^s |1 - u^2|\,du$; on $[0, 1]$, $G(s) = s - \frac{1}{3}s^3$, so

$$G(1) - G(m) = \frac{2}{3} - m + \frac{1}{3}m^3 = \frac{1}{3}(1 - m)^2(2 + m).$$

Since $G \circ r$ is absolutely continuous on $\mathbb{T}^1$ with $(G \circ r)'(x_1) = |1 - r(x_1)^2|\,r'(x_1)$ a.e., splitting $\mathbb{T}^1$ into the two arcs between $x_1^0$ and $x_1^1$ gives

$$\int_0^{2\pi}|r'(x_1)|\,|1 - r(x_1)^2|\,dx_1 \ge \left|\int_{x_1^0}^{x_1^1}(G\circ r)'\,dx_1\right| + \left|\int_{x_1^1}^{x_1^0 + 2\pi}(G\circ r)'\,dx_1\right| \ge 2\bigl(G(1) - G(m)\bigr).$$

Integrating over $(x_2, x_3) \in \mathbb{T}^2$ (area $4\pi^2$) yields $E_{\mathrm{q}}(\psi) + E_{\mathrm{int}}(\psi) \ge 8\pi^2(G(1) - G(m)) = \frac{8\pi^2}{3}(1 - m)^2(2 + m)$, proving (3.4). For any sequence of 1D-modulus states with $M(\psi_k^0) = (2\pi)^3$, admissibility would require $m_k = o(\varepsilon_k) \to 0$ by (3.2), which by (3.4) forces $\liminf_{k\to\infty}(E_{\mathrm{q}}(\psi_k^0) + E_{\mathrm{int}}(\psi_k^0)) \ge \frac{16\pi^2}{3} > 0$, contradicting well-preparedness $E_{\mathrm{q}} + E_{\mathrm{int}} \to 0$.

**Step 3 (Proof of (c)).** With $\kappa = 2\pi\varepsilon$, $c = 1/\varepsilon$, and $\xi = \varepsilon^2/\sqrt{2}$, we have $v_{\mathrm{core}} = \kappa/(2\pi\xi) = \varepsilon/\xi = \sqrt{2}/\varepsilon = \sqrt{2}\,c$, so $\mathrm{Ma}_{\mathrm{loc}}^2 = v_{\mathrm{core}}^2/c^2 = 2$. For $f(r) = \min(r/\xi, 1)$ on $[0, R]$, direct radial integration yields:
- $E_{\mathrm{q,core}}/L = \frac{\varepsilon^2}{2}\cdot 2\pi\int_0^\xi \xi^{-2} r\,dr = \frac{\pi}{2}\varepsilon^2$;
- $E_{\mathrm{int,core}}/L = \frac{1}{2\varepsilon^2}\cdot 2\pi\int_0^\xi \bigl(1 - (r/\xi)^2\bigr)^2 r\,dr = \frac{\pi}{\varepsilon^2}\cdot\frac{\xi^2}{2}\int_0^1(1 - u)^2 du = \frac{\pi\xi^2}{6\varepsilon^2} = \frac{\pi}{12}\varepsilon^2$ (using $\xi^2 = \varepsilon^4/2$);
- $E_{\mathrm{kin,outer}}/L = \frac{\varepsilon^2}{2}\cdot 2\pi\int_\xi^R r^{-2} r\,dr = \pi\varepsilon^2\ln(R/\xi) = 2\pi\varepsilon^2|\ln\varepsilon| + \pi\varepsilon^2\ln(\sqrt{2}R)$. $\square$

---

## Theorem 4: Exact Bogoliubov Linearization, Acoustic Equipartition, Galilean Covariance, and Hypothesis-Sharpness Witnesses

**Statement.**
**(a) Exact Bogoliubov dispersion, mode equipartition, and crossover wavenumber.** Linearizing (GPE) around $\psi \equiv 1$ via $\psi = 1 + \eta_R + i\eta_I$ ($\eta_R, \eta_I$ real-valued, zero-mean) yields the Hamiltonian system

$$\partial_t\eta_R = -\frac{\varepsilon}{2}\Delta\eta_I, \qquad \partial_t\eta_I = \frac{\varepsilon}{2}\Delta\eta_R - \frac{2}{\varepsilon^3}\eta_R, \tag{4.1}$$

preserving the quadratic energy $E_{\mathrm{lin}}(\eta) = E_{\mathrm{kin,lin}}^c + E_{\mathrm{q,lin}} + E_{\mathrm{int,lin}}$, where

$$E_{\mathrm{kin,lin}}^c = \frac{\varepsilon^2}{2}\|\nabla\eta_I\|_{L^2}^2, \qquad E_{\mathrm{q,lin}} = \frac{\varepsilon^2}{2}\|\nabla\eta_R\|_{L^2}^2, \qquad E_{\mathrm{int,lin}} = \frac{2}{\varepsilon^2}\|\eta_R\|_{L^2}^2, \qquad E_{\mathrm{kin,lin}}^i \equiv 0.$$

For every Fourier mode $k \in \mathbb{Z}^3 \setminus \{0\}$:
1. the exact dispersion relation is $\omega_B(k)^2 = \frac{|k|^2}{\varepsilon^2} + \frac{\varepsilon^2|k|^4}{4} = \frac{|k|^2}{\varepsilon^2}\bigl(1 + \tfrac{1}{2}\xi^2|k|^2\bigr)$;
2. over one oscillation period $2\pi/\omega_B(k)$, exact kinetic–potential equipartition holds: $\langle E_{\mathrm{kin,lin}}^c(k)\rangle = \langle E_{\mathrm{q,lin}}(k) + E_{\mathrm{int,lin}}(k)\rangle = \tfrac{1}{2}E_{\mathrm{lin}}(k)$;
3. the exact quantum-to-internal energy ratio is $E_{\mathrm{q,lin}}(k)/E_{\mathrm{int,lin}}(k) = \frac{\varepsilon^4|k|^2}{4} = \frac{1}{2}\xi^2|k|^2$, with exact crossover wavenumber $|k_*| = \sqrt{2}/\xi = 2/\varepsilon^2$ where $E_{\mathrm{q,lin}}(k_*) = E_{\mathrm{int,lin}}(k_*)$.

**(b) Exact Galilean covariance and zero-mean Leray invariance.** For every solution $\psi$ of (GPE) on $\mathbb{T}^3$ and every quantized boost $\mathbf{V} \in \varepsilon\mathbb{Z}^3$, the boosted wave function

$$\psi_{\mathbf{V}}(x, t) := \exp\!\left(\frac{i}{\varepsilon}\mathbf{V}\cdot x - \frac{i}{2\varepsilon}|\mathbf{V}|^2 t\right)\psi(x - \mathbf{V}t, t) \tag{4.2}$$

is an exact $2\pi$-periodic solution of (GPE) on $\mathbb{T}^3$ satisfying $M(\psi_{\mathbf{V}}) = M(\psi)$, $\mathbf{P}(\psi_{\mathbf{V}}) = \mathbf{P}(\psi) + M(\psi)\mathbf{V}$, $E_{\mathrm{q}}(\psi_{\mathbf{V}}) = E_{\mathrm{q}}(\psi)$, $E_{\mathrm{int}}(\psi_{\mathbf{V}}) = E_{\mathrm{int}}(\psi)$, and

$$E_\varepsilon(\psi_{\mathbf{V}}) = E_\varepsilon(\psi) + \mathbf{V}\cdot\mathbf{P}(\psi) + \frac{1}{2}M(\psi)|\mathbf{V}|^2. \tag{4.3}$$

With the zero-mean Leray projection $\mathbb{P}$, the flow energy is asymptotically Galilean-invariant:

$$\left|\|\mathbf{w}^i(\psi_{\mathbf{V}})\|_{L^2} - \|\mathbf{w}^i(\psi)\|_{L^2}\right| \;\le\; \sqrt{2}\,\varepsilon\,|\mathbf{V}|\,\sqrt{E_{\mathrm{int}}(\psi)}. \tag{4.4}$$

By contrast, if the zero-mean condition in $\mathbb{P}$ were omitted (replacing $\mathbb{P}$ by $\mathbb{P}_{\mathrm{full}}\mathbf{w} := \mathbb{P}\mathbf{w} + \overline{\mathbf{w}}$), boosting any energy-losing solution by $\mathbf{V} \in \varepsilon\mathbb{Z}^3$ with $|\mathbf{V}| \to \infty$ drives the fractional loss $1 - E_{\mathrm{kin,full}}^i(T)/E_{\mathrm{kin,full}}^i(0)$ to $0$.

**(c) Exact plane-wave witness.** For every $\mathbf{n} \in \mathbb{Z}^3$, $\psi_{\mathbf{n}}(x, t) = \exp\bigl(i(\mathbf{n}\cdot x - \tfrac{\varepsilon}{2}|\mathbf{n}|^2 t)\bigr)$ is an exact global solution of (GPE) with $M = (2\pi)^3$, $\mathbf{P} = (2\pi)^3\varepsilon\mathbf{n}$, $E_{\mathrm{kin}}^i = E_{\mathrm{q}} = E_{\mathrm{int}} = 0$, and $E_{\mathrm{kin}}^c = \tfrac{1}{2}(2\pi)^3\varepsilon^2|\mathbf{n}|^2$, demonstrating that the zero-momentum condition $\mathbf{P} = 0$ and zero-mean projection $\mathbb{P}$ exclude trivial constant-velocity backgrounds.

### Proof of Theorem 4

**Step 1 (Proof of (a)).** Expanding $(|1 + \eta|^2 - 1)(1 + \eta) = 2\eta_R + O(|\eta|^2)$ in (GPE) gives $i\varepsilon\partial_t(\eta_R + i\eta_I) = -\tfrac{\varepsilon^2}{2}\Delta(\eta_R + i\eta_I) + \tfrac{2}{\varepsilon^2}\eta_R$. Separating imaginary and real parts yields (4.1). For a Fourier mode $k \neq 0$, (4.1) becomes $\partial_t\hat\eta_R = a_{12}\hat\eta_I$, $\partial_t\hat\eta_I = a_{21}\hat\eta_R$ with $a_{12} = \tfrac{\varepsilon|k|^2}{2}$ and $a_{21} = -\bigl(\tfrac{\varepsilon|k|^2}{2} + \tfrac{2}{\varepsilon^3}\bigr)$. Hence $\omega_B(k)^2 = -a_{12}a_{21} = \frac{|k|^2}{\varepsilon^2} + \frac{\varepsilon^2|k|^4}{4} = \frac{|k|^2}{\varepsilon^2}(1 + \tfrac{1}{2}\xi^2|k|^2)$. For a standing/traveling mode $\hat\eta_R(t) = A\cos(\omega_B t)$, $\hat\eta_I(t) = B\sin(\omega_B t)$, substitution gives $-\omega_B A = a_{12} B$, so $B^2/A^2 = \omega_B^2/a_{12}^2 = (-a_{21})/a_{12}$. The time-averaged ratio is therefore

$$\frac{\langle E_{\mathrm{kin,lin}}^c(k)\rangle}{\langle E_{\mathrm{q,lin}}(k) + E_{\mathrm{int,lin}}(k)\rangle} = \frac{\tfrac{\varepsilon^2}{2}|k|^2 B^2}{\bigl(\tfrac{\varepsilon^2}{2}|k|^2 + \tfrac{2}{\varepsilon^2}\bigr)A^2} = \frac{\varepsilon a_{12}(-a_{21})/a_{12}}{-\varepsilon a_{21}} = 1.$$

The ratio $E_{\mathrm{q,lin}}(k)/E_{\mathrm{int,lin}}(k) = (\tfrac{\varepsilon^2}{2}|k|^2)/(2/\varepsilon^2) = \tfrac{1}{4}\varepsilon^4|k|^2 = \tfrac{1}{2}\xi^2|k|^2$ equals $1$ precisely at $|k_*|^2 = 4/\varepsilon^4 = 2/\xi^2$. Finally, $\mathbf{w}_{\mathrm{lin}} = \varepsilon\nabla\eta_I$ is a pure gradient, so $\mathbb{P}\mathbf{w}_{\mathrm{lin}} = 0$ and $E_{\mathrm{kin,lin}}^i \equiv 0$.

**Step 2 (Proof of (b) and (c)).** Writing $\Theta(x, t) := \varepsilon^{-1}(\mathbf{V}\cdot x - \tfrac{1}{2}|\mathbf{V}|^2 t)$ and $\tilde\psi(x, t) := \psi(x - \mathbf{V}t, t)$, direct differentiation gives

$$i\varepsilon\partial_t\psi_{\mathbf{V}} = e^{i\Theta}\left(i\varepsilon\partial_t\tilde\psi - i\varepsilon\mathbf{V}\cdot\nabla\tilde\psi + \frac{1}{2}|\mathbf{V}|^2\tilde\psi\right),$$

$$-\frac{\varepsilon^2}{2}\Delta\psi_{\mathbf{V}} = e^{i\Theta}\left(-\frac{\varepsilon^2}{2}\Delta\tilde\psi - i\varepsilon\mathbf{V}\cdot\nabla\tilde\psi + \frac{1}{2}|\mathbf{V}|^2\tilde\psi\right).$$

Since $|\psi_{\mathbf{V}}|^2 = |\tilde\psi|^2$, $\psi_{\mathbf{V}}$ solves (GPE) identically, and $\mathbf{V} \in \varepsilon\mathbb{Z}^3$ ensures $e^{i\mathbf{V}\cdot x/\varepsilon}$ is $2\pi$-periodic on $\mathbb{T}^3$. From $\varepsilon\nabla\psi_{\mathbf{V}} = e^{i\Theta}(\varepsilon\nabla\tilde\psi + i\mathbf{V}\tilde\psi)$ we obtain $\mathbf{j}(\psi_{\mathbf{V}}) = \mathbf{j}(\tilde\psi) + |\tilde\psi|^2\mathbf{V}$, $\mathbf{w}(\psi_{\mathbf{V}}) = \mathbf{w}(\tilde\psi) + |\tilde\psi|\mathbf{V}$, and (4.3). Because $\mathbb{P}\mathbf{V} = 0$,

$$\mathbf{w}^i(\psi_{\mathbf{V}})(x, t) = \mathbb{P}\mathbf{w}(\tilde\psi)(x, t) + \mathbb{P}\bigl((|\tilde\psi| - 1)\mathbf{V}\bigr)(x, t).$$

By the triangle inequality and $L^2$-contractivity of $\mathbb{P}$, $\bigl|\|\mathbf{w}^i(\psi_{\mathbf{V}})\|_{L^2} - \|\mathbf{w}^i(\psi)\|_{L^2}\bigr| \le |\mathbf{V}|\||\psi| - 1\|_{L^2} \le \sqrt{2}\,\varepsilon|\mathbf{V}|\sqrt{E_{\mathrm{int}}(\psi)}$, proving (4.4). Without zero-mean removal, $E_{\mathrm{kin,full}}^i(\psi_{\mathbf{V}}) = E_{\mathrm{kin}}^i(\psi) + \tfrac{1}{2}(2\pi)^3|\mathbf{V}|^2 + O(\varepsilon|\mathbf{V}|)$, so $E_{\mathrm{kin,full}}^i(T)/E_{\mathrm{kin,full}}^i(0) \to 1$ as $|\mathbf{V}| \to \infty$. Part (c) follows by setting $\psi \equiv 1$ and $\mathbf{V} = \varepsilon\mathbf{n}$ in (4.2)–(4.3). $\square$

---

## Theorem 5: Quantitative Diagonal Reduction for the Milestone and Three-Way Small-Scale Concentration for the Main Task

**Statement.**
**(a) Quantitative diagonal reduction from smooth 3D Euler to the Milestone (strict separation from the Main Task).** Suppose there exist $T > 0$, $c \in (0, 1)$, a nonzero divergence-free zero-mean $\mathbf{w}_0 \in L^2(\mathbb{T}^3; \mathbb{R}^3)$, and a sequence of smooth solutions $(\mathbf{w}^n, p^n)$ of 3D incompressible Euler on $[0, T]\times\mathbb{T}^3$ such that $\mathbf{w}^n(0) \to \mathbf{w}_0$ strongly in $L^2(\mathbb{T}^3)$ and $\mathbf{w}^n(T) \rightharpoonup \mathbf{w}(T)$ weakly in $L^2(\mathbb{T}^3)$ with $\tfrac{1}{2}\|\mathbf{w}(T)\|_{L^2}^2 \le (1 - c)\tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2$. Suppose further that each smooth datum $\mathbf{w}^n(0)$ admits an admissible GPE approximating sequence $\{(\varepsilon_{n,j}, \psi_{n,j}^0)\}_{j=1}^\infty$ with $\varepsilon_{n,j} \to 0^+$ and $\mathcal{H}_{\varepsilon_{n,j}}^{(n)}(0) \to 0$ as $j \to \infty$. Let $A_n(t) := \int_0^t (4\|D\mathbf{w}^n(s)\|_{L^\infty_{\mathrm{op}}} + 2)\,ds$ and

$$B_n := \|p^n(0)\|_{L^2}^2 + \|p^n(T)\|_{L^2}^2 + \int_0^T\left(\bigl(4\|D\mathbf{w}^n(s)\|_{L^\infty_{\mathrm{op}}} + 2\bigr)\|p^n(s)\|_{L^2}^2 + \frac{1}{2}\left\|\frac{Dp^n}{Dt}(s)\right\|_{L^2}^2\right)ds.$$

Choose $j(n)$ large enough that $\varepsilon_n := \varepsilon_{n, j(n)} \le \frac{1}{n\max(1, \|\mathbf{w}^n(T)\|_{L^\infty})}$ and

$$\left(\frac{3}{2}\mathcal{H}_{\varepsilon_n}^{(n)}(0) + \varepsilon_n^2 B_n\right)e^{A_n(T)} \le \frac{1}{n^2}, \qquad \|\mathbf{w}(\psi_n^0) - \mathbf{w}^n(0)\|_{L^2} \le \frac{1}{n}, \qquad \left|E_{\varepsilon_n}(\psi_n^0) - \frac{1}{2}\|\mathbf{w}^n(0)\|_{L^2}^2\right| \le \frac{1}{n}. \tag{5.1}$$

Then the diagonal family $\{(\varepsilon_n, \psi_n^0)\}_{n=1}^\infty$ is admissible with limiting datum $\mathbf{w}_0$ and satisfies BOTH:
1. *(Milestone holds)* $\mathbf{w}^i(\psi_n(T)) \rightharpoonup \mathbf{w}(T)$ weakly in $L^2(\mathbb{T}^3)$ with $\tfrac{1}{2}\|\mathbf{w}(T)\|_{L^2}^2 \le (1 - c)\tfrac{1}{2}\|\mathbf{w}_0\|_{L^2}^2$;
2. *(No Main Task flow-energy loss)* $\lim_{n\to\infty} E_{\mathrm{kin}}^i(\psi_n(T))/E_{\mathrm{kin}}^i(\psi_n^0) = 1$, with $E_{\mathrm{kin}}^c(\psi_n(T)) + E_{\mathrm{q}}(\psi_n(T)) + E_{\mathrm{int}}(\psi_n(T)) = O(n^{-2}) \to 0$.

**(b) Exact three-way small-scale concentration necessary condition for the Main Task.** Suppose an admissible family $\{(\varepsilon_k, \psi_k^0)\}$ satisfies the Main Task at time $T > 0$ with constant $c \in (0, 1)$, i.e., $\liminf_{k\to\infty} E_{\mathrm{kin}}^i(\psi_k(T))/E_{\mathrm{kin}}^i(\psi_k^0) \le 1 - c$. Then along a subsequence (still indexed by $k$), for every $\eta \in (0, c)$, at least one of the following three small-scale concentration events occurs for infinitely many $k$:
1. *(High-frequency / fast-oscillating compressible energy)* $E_{\mathrm{kin}}^c(\psi_k(T)) \ge \frac{c - \eta}{3}E_0$, while along the trajectory $\mathbf{w}^c(\psi_k) \rightharpoonup^* 0$ in $L^\infty(0, T; L^2(\mathbb{T}^3))$ (so all time-averaged low-frequency compressible Fourier modes vanish as $k \to \infty$);
2. *(Healing-scale modulus gradient concentration)* $E_{\mathrm{q}}(\psi_k(T)) \ge \frac{c - \eta}{3}E_0$, in which case the effective wavenumber of $|\psi_k(T)| - 1$ satisfies the exact universal lower bound

$$k_{\mathrm{eff}}\bigl(|\psi_k(T)| - 1\bigr)^2 := \frac{\|\nabla|\psi_k(T)|\|_{L^2}^2}{\||\psi_k(T)| - 1\|_{L^2}^2} \;\ge\; \frac{1}{\varepsilon_k^4}\frac{E_{\mathrm{q}}(\psi_k(T))}{E_{\mathrm{int}}(\psi_k(T))} \;=\; \frac{1}{2\xi_k^2}\frac{E_{\mathrm{q}}(\psi_k(T))}{E_{\mathrm{int}}(\psi_k(T))} \;\ge\; \frac{c - \eta}{6\,\xi_k^2}\bigl(1 + o(1)\bigr); \tag{5.2}$$

3. *(Sonic-amplitude density fluctuations)* $E_{\mathrm{int}}(\psi_k(T)) \ge \frac{c - \eta}{3}E_0$, forcing $\||\psi_k(T)|^2 - 1\|_{L^2} \ge \sqrt{\tfrac{2(c-\eta)}{3}E_0}\,\varepsilon_k$.

### Proof of Theorem 5

**Step 1 (Proof of (a)).** Admissibility of $\{(\varepsilon_n, \psi_n^0)\}$ with limit $\mathbf{w}_0$ follows immediately from (5.1) and $\mathbf{w}^n(0) \to \mathbf{w}_0$ in $L^2$. By Theorem 2(b), (5.1) implies

$$\mathcal{H}_{\varepsilon_n}^{(n)}(T) \le \frac{2}{n^2} + 2\varepsilon_n^2\|p^n(T)\|_{L^2}^2 \le \frac{4}{n^2} \to 0.$$

By Theorem 2(c) and $\varepsilon_n\|\mathbf{w}^n(T)\|_{L^\infty} \le 1/n$,

$$E_{\mathrm{kin}}^c(\psi_n(T)) + E_{\mathrm{q}}(\psi_n(T)) + E_{\mathrm{int}}(\psi_n(T)) \le 2\left(1 + \frac{1}{n^2}\right)\mathcal{H}_{\varepsilon_n}^{(n)}(T) \le \frac{16}{n^2} \to 0,$$

which by total energy conservation proves $E_{\mathrm{kin}}^i(\psi_n(T))/E_{\mathrm{kin}}^i(\psi_n^0) \to 1$. Finally, to show $\mathbf{w}^i(\psi_n(T)) \rightharpoonup \mathbf{w}(T)$ weakly in $L^2(\mathbb{T}^3)$, write

$$\mathbf{w}^i(\psi_n(T)) - \mathbf{w}^n(T) = \mathbb{P}\bigl(\mathbf{w}(\psi_n(T)) - |\psi_n(T)|\mathbf{w}^n(T)\bigr) + \mathbb{P}\bigl((|\psi_n(T)| - 1)\mathbf{w}^n(T)\bigr),$$

so by $L^2$-contractivity of $\mathbb{P}$,

$$\|\mathbf{w}^i(\psi_n(T)) - \mathbf{w}^n(T)\|_{L^2} \le \sqrt{2\mathcal{H}_{\varepsilon_n}^{(n)}(T)} + \varepsilon_n\|\mathbf{w}^n(T)\|_{L^\infty}\sqrt{2 E_{\mathrm{int}}(\psi_n(T))} \le \frac{2\sqrt{2}}{n} + \frac{2\sqrt{2}}{n^2} \to 0.$$

Since $\mathbf{w}^n(T) \rightharpoonup \mathbf{w}(T)$ weakly in $L^2(\mathbb{T}^3)$, it follows that $\mathbf{w}^i(\psi_n(T)) \rightharpoonup \mathbf{w}(T)$ weakly in $L^2(\mathbb{T}^3)$, establishing the Milestone while $E_{\mathrm{kin}}^i$ is conserved in the limit.

**Step 2 (Proof of (b)).** Along a subsequence achieving the $\liminf$, total energy conservation and admissibility give

$$E_{\mathrm{kin}}^c(\psi_k(T)) + E_{\mathrm{q}}(\psi_k(T)) + E_{\mathrm{int}}(\psi_k(T)) = E_{\varepsilon_k}(\psi_k^0) - E_{\mathrm{kin}}^i(\psi_k(T)) \ge (c - \eta)E_0$$

for all sufficiently large $k$. By the pigeonhole principle, at least one of the three non-negative terms is $\ge \frac{c - \eta}{3}E_0$ for infinitely many $k$.
- In case 1, $E_{\mathrm{kin}}^c(\psi_k(T)) \ge \frac{c - \eta}{3}E_0$, while by Theorem 1(c) the trajectory satisfies $\mathbf{w}^c(\psi_k) \rightharpoonup^* 0$ in $L^\infty(0, T; L^2(\mathbb{T}^3))$ (so every time-averaged low-frequency compressible Fourier mode $\int_{t_1}^{t_2}\widehat{\mathbf{w}^c}(\psi_k(t))_m\,dt \to 0$ for every fixed $m \in \mathbb{Z}^3$).
- In case 2, we have the exact identity $\|\nabla|\psi|\|_{L^2}^2 = \frac{2}{\varepsilon^2}E_{\mathrm{q}}(\psi)$ and the pointwise bound $\bigl||\psi| - 1\bigr| \le \bigl||\psi|^2 - 1\bigr|$, which gives $\||\psi| - 1\|_{L^2}^2 \le \||\psi|^2 - 1\|_{L^2}^2 = 2\varepsilon^2 E_{\mathrm{int}}(\psi)$. Dividing the two yields

$$\frac{\|\nabla|\psi|\|_{L^2}^2}{\||\psi| - 1\|_{L^2}^2} \ge \frac{2\varepsilon^{-2} E_{\mathrm{q}}(\psi)}{2\varepsilon^2 E_{\mathrm{int}}(\psi)} = \frac{1}{\varepsilon^4}\frac{E_{\mathrm{q}}(\psi)}{E_{\mathrm{int}}(\psi)} = \frac{1}{2\xi^2}\frac{E_{\mathrm{q}}(\psi)}{E_{\mathrm{int}}(\psi)}.$$

Since $E_{\mathrm{int}}(\psi_k(T)) \le E_{\varepsilon_k}(\psi_k^0) = (1 + o(1))E_0$ and $E_{\mathrm{q}}(\psi_k(T)) \ge \frac{c - \eta}{3}E_0$, this yields (5.2).
- In case 3, $\||\psi_k(T)|^2 - 1\|_{L^2}^2 = 2\varepsilon_k^2 E_{\mathrm{int}}(\psi_k(T)) \ge \frac{2(c - \eta)}{3}E_0\varepsilon_k^2$. $\square$

---

## References (Verified from PC-90879)

- **[1]** C. Nore, M. Abid, M. E. Brachet, "Kolmogorov Turbulence in Low-Temperature Superflows", *Phys. Rev. Lett.* **78**, 3896–3899 (1997).
- **[2]** C. Nore, M. Abid, M. E. Brachet, "Decaying Kolmogorov turbulence in a model of superflow", *Phys. Fluids* **9**, 2644–2669 (1997).
- **[8]** V. Shukla, P. D. Mininni, G. Krstulovic, P. Clark di Leoni, M. E. Brachet, "Quantitative estimation of effective viscosity in quantum turbulence", *Phys. Rev. A* **99**, 043605 (2019), arXiv:1811.05374.
- **[12]** S. Serfaty, "Mean field limits of the Gross-Pitaevskii and parabolic Ginzburg-Landau equations", *J. Amer. Math. Soc.* **30**, 713–768 (2017), arXiv:1507.03821.
- **[17]** T. Cazenave, *Semilinear Schrödinger Equations*, Courant Lecture Notes in Mathematics **10**, AMS (2003).
- **[26]** C.-K. Lin, K.-C. Wu, "Anelastic Approximation of the Gross-Pitaevskii equation for General Initial Data", arXiv:1512.00310 (2015).
