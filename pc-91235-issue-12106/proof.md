# Partial Progress on PC-91235: Coupled Isoperimetry Lower Bound, Gaussian-Base Packing Limitation, a Sub-Dimensional Extension of Proposition 1, and a Fixed-Dimension Upper Bound for OU-Path Log-Smooth Double-Well Free-Energy Complexity

> **Revision 2 (2026-12-28).** This package was first filed as issue #12106 under the wrong problem number PC-090941. It answers **PC-91235** (proposal #10980). PC-90941 (proposal #8114) is a different question about annealed importance sampling, which this work does not address. PC-91235 has since been answered **No** by N. Polikarpova (#12069) and D. Titov (#12084, accepted); this revision credits those works, removes the statements that the question is open, presents Theorem 3 as a direct extension of Proposition 1 of #10980, corrects Theorem 1(3) to $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$ in the normalisation of eq. (3) of He, Lei, Shao, and Zhang, and withdraws the claims of sharpness and resolved tightness. See Section 9 and REVISIONS.md.

## 1. Problem Setup and Summary of Contributions

We study **PC-91235** (OpenRSI Physics Commons proposal #10980): for $d \ge 2$, $\overline{L} \ge 2$, $M \ge 2d$, and $\varepsilon \in (0, 1/4)$, let $\mathcal{V}(d, \overline{L}, M)$ denote the class of potentials $V \in C^2(\mathbb{R}^d)$ satisfying:

1. *(Normalization and stationary origin)* $V(0) = 0$, $\nabla V(0) = 0$, and $Z_V := \int_{\mathbb{R}^d} e^{-V(x)}\,\mathrm{d}x \in (0, \infty)$, with Gibbs measure $\pi_V(\mathrm{d}x) := Z_V^{-1} e^{-V(x)}\,\mathrm{d}x$.
2. *(Bounded second moment)* $\mathbb{E}_{X_0 \sim \pi_V}[\|X_0\|_2^2] \le M$.
3. *(Uniform Ornstein-Uhlenbeck path log-smoothness)* For every $t \in [0, \infty)$, the density $p_t$ of $X_t^{\mathrm{OU}} := e^{-t} X_0 + \sqrt{1 - e^{-2t}}\,G$ ($G \sim \mathcal{N}(0, I_d)$ independent of $X_0 \sim \pi_V$) satisfies $-\log p_t \in C^2(\mathbb{R}^d)$ and $\|\nabla^2(-\log p_t)(x)\|_{\mathrm{op}} \le \overline{L}$ for all $x \in \mathbb{R}^d$.
4. *(Balanced conformational states)* $|\Delta F(V)| \le 1$, where $\Delta F(V) := -\log(\pi_V(\Omega_B)/\pi_V(\Omega_A))$ for $\Omega_A := \{x \in \mathbb{R}^d : x_1 < 0\}$ and $\Omega_B := \{x \in \mathbb{R}^d : x_1 > 0\}$.

The question of PC-91235 asks whether there exist universal constants $C, p > 0$ and a randomized adaptive exact first-order algorithm estimating $\Delta F(V)$ to additive error $\varepsilon$ with probability at least $3/4$ on all of $\mathcal{V}(d, \overline{L}, M)$ using at most $C e^{C\overline{L}}(dM/\varepsilon)^p$ queries in the worst case.

**What is proved here (Partial progress).** The Yes/No question has been answered **No** by #12069 (N. Polikarpova: $\exp(\Omega(d \log d))$ queries along a sequence with $\overline{L} = O(d)$, $M = O(d^5)$) and #12084 (D. Titov, accepted: $\exp(\Omega((d/\log d)\log\log d))$ queries at $M = 2d$, $\overline{L} = \Theta(d/\log d)$ along a sequence). We do not add to that answer. Section 9 states what our five theorems add beyond those works: a lower bound on functional-inequality constants of an explicit family in the class (Theorem 1), a limitation of Proposition 1-type Gaussian-base packings (Theorem 2), a direct extension of Proposition 1 of #10980 to $k$ coordinates times a standard Gaussian with new constants (Theorem 3), a deterministic fixed-dimension polynomial upper bound (Theorem 4), and a stagewise variance bound along stochastic localization (Theorem 5):

- **Theorem 1 (Coupled lower bound on barrier height, $C_{\mathrm{PI}}$, $C_{\mathrm{mLSI}}$, and proximal-sampler mixing):** An explicit smooth balanced double-well family $V_{\alpha,\sigma} \in \mathcal{V}(d, \overline{L}, M)$ ($\overline{L} \ge 5$, $M \ge d + \overline{L}$) has barrier height $\Omega(\overline{L}\log((M-d)/\overline{L}))$, Poincaré constant $C_{\mathrm{PI}} > ((2(M-d+1))/(e(\overline{L}+1)))^{(\overline{L}+1)/4} - 1$, modified log-Sobolev constant (normalisation of eq. (3) of He, Lei, Shao, and Zhang) $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$, and single-stage proximal-sampler Poincaré constant $C_{\mathrm{PI}}(\mathbf{P}^{(T)}) \ge \sqrt{(T-1)/2}\,((2(M-d+1))/(e(\overline{L}+1)))^{(\overline{L}+1)/4}$ for all $T > 1$. So any bound on these constants over $\mathcal{V}(d, \overline{L}, M)$ must grow at least like $((M-d+1)/\overline{L})^{(\overline{L}+1)/4}$. This is not claimed to be sharp: the exponent $(\overline{L}+1)/4$ is a quarter of the exponent $\overline{L}+1$ in the upper bound $O(\lambda^2)^{\overline{L}+1}$ of their Theorem 2, and the bases differ.
- **Theorem 2 (Limitation of Gaussian-base disjoint-ball packings):** For any isotropic Gaussian base $p_0 = \mathcal{N}(0, \sigma_0^2 I_d)$ ($\sigma_0 > 0$) and any family of $N$ pairwise disjoint balls $B_r(v_j)$ on a sphere of radius $R \ge 3r$ supporting perturbations $p_{v_j} = (1-w)p_0 + w q_{v_j}$ ($w \in (0, 1/2]$) in $\mathcal{V}(d, \overline{L}, M)$ with arbitrary compactly supported bump densities $q_{v_j}$, uniform OU-path log-smoothness forces $N \le w^{-73} e^{820(\overline{L}+1)}$. So a Proposition 1-type Gaussian-base disjoint-ball packing cannot by itself give more than $\exp(O(\overline{L} + \log(1/w)))$ hidden instances. The negative answers of #12069 and #12084 use different constructions (a cut-off product with random phases in #12069 and in Section 7 of #12084, and a tree construction in Sections 1-6 of #12084).
- **Theorem 3 (Proposition 1 of #10980 in $k$ coordinates, with new constants):** Theorem 3 is a direct extension of Proposition 1 of proposal #10980: the same compactly supported basin construction, placed in $k$ coordinates ($4 \le k \le d$) and multiplied by a standard Gaussian in the remaining $d - k$ coordinates, with new constants ($R = 8\sqrt{k}$, $r = 2\sqrt{k}$, $c = 7500$, threshold $3/4$). It gives the worst-case first-order lower bound $Q \ge \frac{1}{2}(3/2)^{k-2} = \exp(\Omega(\overline{L}))$ on $\mathcal{V}(d, C_0 k, d + 26 k)$ with $C_0 = 3 \times 10^7$ (in place of Proposition 1's $2 \times 10^8$), so it covers $\overline{L} \in [4 C_0, C_0 d]$ and fits inside $M = 2d$ whenever $k \le \lfloor d/26 \rfloor$. It is weaker than the lower bounds of #12069 and #12084 in the regimes those works cover.
- **Theorem 4 (Fixed-dimension deterministic polynomial upper bound and regime localization):** A deterministic first-order Taylor-grid quadrature on $[-R, R]^d$ estimates $\Delta F(V)$ to additive error $\varepsilon$ with probability $1$ on all of $\mathcal{V}(d, \overline{L}, M)$ using at most $(2 + 4\sqrt{2 d \overline{L} M}/\varepsilon)^d$ queries. Thus fixed $d$ is polynomial in $(\overline{L}, M, 1/\varepsilon)$ (ruling out any $\varepsilon^{-\Omega(\overline{L})}$ lower bound at fixed $d$), and any lower bound that is super-polynomial in $(\overline{L}, M, 1/\varepsilon)$ needs $d \to \infty$. This is consistent with #12069 and #12084, whose hard families have $d \to \infty$ and $\overline{L} \to \infty$ together.
- **Theorem 5 (Geometric-schedule stagewise variance bound along stochastic localization):** Along any geometric schedule $s_j = \rho^j s_{\min}$ ($\rho > 1$), the one-stage variance conservation ratio between $\nu_{s_j}$ and $\nu_{s_{j+1}}$ is strictly bounded by $\rho^{\overline{L}+1}$ for every $V \in \mathcal{V}(d, \overline{L}, M)$, splitting the coupled factor $((2\overline{L}(M+\overline{L}d))/\varepsilon^2)^{\overline{L}+1}$ into $O(\log(\overline{L}(M+\overline{L}d)/\varepsilon^2))$ stages, each with variance ratio below $2^{\overline{L}+1}$. This is an analysis tool only; it gives no algorithm and does not bear on the answer No.

All algebraic identities, exact closed-form rational moments, and rational constant inequalities in Theorems 1-5 are checked in exact pure Python stdlib `int`/`Fraction` arithmetic (no floats) by `verify_certificate.py`. The analytic steps are written out below and are not machine-checked.

---

## 2. Preliminaries: Exact Stochastic-Localization Covariance Equivalence

**Lemma 1 (Exact OU-path / Gaussian-tilt covariance equivalence).** Let $V \in C^2(\mathbb{R}^d)$ with $Z_V \in (0, \infty)$, and for $t > 0$ set $\alpha_t := 1 - e^{-2t}$, $\beta_t := e^{-t}$, and $s := \beta_t^2 / \alpha_t = e^{-2t}/(1 - e^{-2t}) \in (0, \infty)$. For any $y \in \mathbb{R}^d$, define $z := (\beta_t / \alpha_t) y \in \mathbb{R}^d$ and the Gaussian-tilted probability measure
$$\pi_{s, z}(x) := \frac{1}{Z_{s, z}} \exp\!\left(-V(x) - \frac{s}{2}\|x\|_2^2 + \langle z, x \rangle\right).$$
Then the conditional law of $X_0 \sim \pi_V$ given $X_t^{\mathrm{OU}} = y$ is $\pi_{s, z}$, and Tweedie's identity gives
$$-\nabla_y^2 \log p_t(y) = (1 + s) I_d - s(1 + s) \operatorname{Cov}(\pi_{s, z}).$$
Consequently, $\|\nabla_y^2(-\log p_t)(y)\|_{\mathrm{op}} \le \overline{L}$ for all $t > 0$ and all $y \in \mathbb{R}^d$ if and only if
$$\frac{1 + s - \overline{L}}{s(1 + s)} I_d \preceq \operatorname{Cov}(\pi_{s, z}) \preceq \frac{1 + s + \overline{L}}{s(1 + s)} I_d \qquad \forall s \in (0, \infty),\; \forall z \in \mathbb{R}^d.$$
In particular, $\operatorname{Cov}(\pi_{s, z}) \preceq \frac{\overline{L} + 1}{s} I_d$ for all $s > 0$ and $z \in \mathbb{R}^d$.

*Proof.* Since $p_t(y) = (2\pi \alpha_t)^{-d/2} \int \pi_V(x) \exp(-\|y - \beta_t x\|_2^2 / (2\alpha_t))\,\mathrm{d}x$, expanding the square shows that the conditional density of $X_0$ given $X_t^{\mathrm{OU}} = y$ is proportional to $\pi_V(x)\exp(-\frac{\beta_t^2}{2\alpha_t}\|x\|_2^2 + \frac{\beta_t}{\alpha_t}\langle y, x\rangle) = \pi_V(x)\exp(-\frac{s}{2}\|x\|_2^2 + \langle z, x\rangle)$. Differentiating $\log p_t(y)$ twice under the integral sign yields $-\nabla_y \log p_t(y) = \alpha_t^{-1}(y - \beta_t \mathbb{E}[X_0 \mid X_t^{\mathrm{OU}} = y])$ and $-\nabla_y^2 \log p_t(y) = \alpha_t^{-1} I_d - (\beta_t^2 / \alpha_t^2) \operatorname{Cov}(X_0 \mid X_t^{\mathrm{OU}} = y)$. Substituting $\alpha_t^{-1} = 1 + s$ and $\beta_t^2 / \alpha_t^2 = s(1 + s)$ gives the identity. Since $y \mapsto z = (\beta_t/\alpha_t) y$ is a bijection on $\mathbb{R}^d$ and $t \mapsto s$ is a bijection from $(0, \infty)$ onto $(0, \infty)$, the operator-norm bound $\|\nabla^2(-\log p_t)(y)\|_{\mathrm{op}} \le \overline{L}$ is equivalent to the two-sided Loewner bound above. Finally, $\frac{1 + s + \overline{L}}{s(1 + s)} = \frac{1}{s} + \frac{\overline{L}}{s(1+s)} < \frac{\overline{L} + 1}{s}$. $\square$

---

## 3. Theorem 1: Coupled Lower Bound on Barrier Height, Poincaré, mLSI, and Proximal-Sampler Constants

**Theorem 1.** Fix any integer $d \ge 2$, any real $\overline{L} \ge 5$, and any real $M \ge d + \overline{L}$. Set $\alpha := (\overline{L} - 1)/2 \ge 2$ and $\sigma := \sqrt{\frac{M - (d - 1)}{\alpha + 1}} = \sqrt{\frac{2(M - d + 1)}{\overline{L} + 1}} \ge 1$, and define the smooth balanced double-well potential
$$V_{\alpha, \sigma}(x) := \frac{x_1^2}{2\sigma^2} - \frac{\alpha}{2}\log\!\left(1 + \frac{x_1^2}{\alpha}\right) + \frac{1}{2}\sum_{j=2}^d x_j^2.$$
Then:
1. *(Class membership)* $V_{\alpha, \sigma} \in \mathcal{V}(d, \overline{L}, M)$. In fact, for every $t \ge 0$ and $x \in \mathbb{R}^d$,
   $$-(2\alpha + 1) I_d = -\overline{L} I_d \preceq -\nabla^2 \log p_t(x) \preceq \frac{9}{8} I_d.$$
2. *(Logarithmic-in-$M$ barrier height)* For $\sigma > 1$, the global minima of $V_{\alpha, \sigma}$ lie at $\pm \sqrt{\alpha(\sigma^2 - 1)}\,e_1$, with barrier height
   $$V_{\alpha, \sigma}(0) - \inf_{x \in \mathbb{R}^d} V_{\alpha, \sigma}(x) = \frac{\overline{L} - 1}{4}\left(\log\frac{2(M - d + 1)}{\overline{L} + 1} - 1 + \frac{\overline{L} + 1}{2(M - d + 1)}\right).$$
3. *(Coupled lower bound on Poincaré and modified log-Sobolev constants)*
   $$C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}) > \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L} + 1)/4} - 1, \qquad C_{\mathrm{mLSI}}(\pi_{V_{\alpha,\sigma}}) \ge \frac{1}{2} C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}) > \frac{1}{2}\left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L} + 1)/4} - \frac{1}{2},$$
   where $C_{\mathrm{PI}}$ and $C_{\mathrm{mLSI}}$ are defined by eqs. (2) and (3) of He, Lei, Shao, and Zhang (arXiv:2507.11236v4, Section 2.2): $\mathrm{Var}_\mu[f] \le C\,\mathbb{E}_\mu[\|\nabla f\|^2]$ and $\mathrm{Ent}_\mu[f] \le C'\,\mathbb{E}_\mu[f^{-1}\|\nabla f\|^2]$. In this normalisation a standard Gaussian has $C_{\mathrm{PI}} = 1$ and $C_{\mathrm{mLSI}} = 1/2$, so $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$ cannot be improved to $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}$ in general.
4. *(Coupled lower bound on single-stage proximal-sampler / restricted Gaussian dynamics)* For every $T > 1$, the Poincaré constant $C_{\mathrm{PI}}(\mathbf{P}^{(T)})$ of the restricted Gaussian dynamics kernel $\mathbf{P}^{(T)}$ with target $\pi_{V_{\alpha,\sigma}}$ satisfies
   $$C_{\mathrm{PI}}(\mathbf{P}^{(T)}) > \sqrt{\frac{T - 1}{2}} \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L} + 1)/4}.$$

*Proof.* Write $v(u) := \frac{u^2}{2\sigma^2} - \frac{\alpha}{2}\log(1 + u^2/\alpha)$, so $\pi_{V_{\alpha,\sigma}} = \pi_1 \otimes \mathcal{N}(0, I_{d-1})$ with $\pi_1(u) = Z_1^{-1}(1 + u^2/\alpha)^{\alpha/2} e^{-u^2/(2\sigma^2)}$.

*Step 1: Conditions (1), (2), (4).* Clearly $v(0) = 0$, $v'(u) = \frac{u}{\sigma^2} - \frac{\alpha u}{\alpha + u^2}$ vanishes at $u = 0$, $Z_{V_{\alpha,\sigma}} = Z_1 (2\pi)^{(d-1)/2} \in (0, \infty)$, and evenness of $v$ gives $\Delta F(V_{\alpha,\sigma}) = 0 \in [-1, 1]$. For the second moment, integrating by parts on $1 = \int_{-\infty}^\infty u (-\pi_1'(u))\,\mathrm{d}u = \mathbb{E}[X_1 v'(X_1)]$ yields
$$\frac{1}{\sigma^2}\mathbb{E}[X_1^2] - \alpha\mathbb{E}\!\left[\frac{X_1^2}{\alpha + X_1^2}\right] = 1.$$
Since $0 \le \frac{X_1^2}{\alpha + X_1^2} < 1$, we obtain $\sigma^2 \le \mathbb{E}[X_1^2] < (\alpha + 1)\sigma^2$. Hence $\mathbb{E}[\|X\|_2^2] = \mathbb{E}[X_1^2] + (d - 1) < (\alpha + 1)\sigma^2 + d - 1 = M$.

*Step 2: Condition (3) (exact uniform OU-path log-smoothness).* Because $\pi_{V_{\alpha,\sigma}} = \pi_1 \otimes \mathcal{N}(0, I_{d-1})$ and the OU semigroup preserves product measures and leaves $\mathcal{N}(0, I_{d-1})$ invariant, $-\nabla^2 \log p_t(x) = \operatorname{diag}((-\log p_{1,t})''(x_1), 1, \dots, 1)$.

Define $h(r) := \frac{1 - r}{(1 + r)^2}$ for $r \ge 0$. Exact polynomial identities give
$$1 - h(r) = \frac{r^2 + 3r}{(1+r)^2} \ge 0, \qquad h(r) + \frac{1}{8} = \frac{(r - 3)^2}{8(1 + r)^2} \ge 0,$$
so $-\frac{1}{8} \le h(r) \le 1$ for all $r \ge 0$. At $t = 0$, $v''(u) = \sigma^{-2} - h(u^2/\alpha) \in [\sigma^{-2} - 1, \sigma^{-2} + 1/8] \subset [-1, 9/8] \subset [-(2\alpha+1), 9/8]$.

For $t > 0$, let $s := e^{-2t}/(1 - e^{-2t}) > 0$ and $\tau := s + \sigma^{-2} > s$. By Lemma 1,
$$(-\log p_{1,t})''(y) = (1 + s) - s(1 + s)\operatorname{Var}(\pi_{s, z}),$$
where $\pi_{s, z}(u) \propto (1 + u^2/\alpha)^{\alpha/2} e^{-\frac{\tau}{2} u^2 + z u}$. Substituting $w = \sqrt{\tau}\,u$, $b := z/\sqrt{\tau}$, and $a := \tau \alpha > 0$ gives $\operatorname{Var}(\pi_{s,z}) = \tau^{-1}\operatorname{Var}(W)$ for $W \sim \mu_{a,b}(w) \propto (a + w^2)^{\alpha/2} e^{-\frac{1}{2} w^2 + b w}$, so
$$(-\log p_{1,t})''(y) = (1 + s)\!\left(1 - \frac{s}{\tau}\operatorname{Var}(W)\right).$$

*Upper bound on $(-\log p_{1,t})''(y)$:* Let $\psi(w) := -\log \mu_{a,b}(w) = \frac{1}{2}w^2 - b w - \frac{\alpha}{2}\log(a + w^2) + \mathrm{const}$. Then
$$\psi''(w) = 1 - \frac{1}{\tau} h(w^2 / a) \in \left[1 - \frac{1}{\tau},\; 1 + \frac{1}{8\tau}\right] \qquad \forall w \in \mathbb{R}.$$
Integrating by parts twice gives $1 = \mathbb{E}[(W - \mathbb{E}[W])\psi'(W)]$ and $\mathbb{E}[(\psi'(W))^2] = \mathbb{E}[\psi''(W)] \le 1 + \frac{1}{8\tau}$. By Cauchy-Schwarz, $\operatorname{Var}(W) \ge (1 + \frac{1}{8\tau})^{-1} = \frac{8\tau}{8\tau + 1}$ for all $\tau > 0$. Setting $c := \sigma^{-2} + \frac{1}{8} \le \frac{9}{8}$ (as $\sigma \ge 1$), we obtain
$$(-\log p_{1,t})''(y) \le (1 + s)\!\left(1 - \frac{8s}{8\tau + 1}\right) = (1 + s)\frac{c}{s + c} \le \max(1, c) \le \frac{9}{8}.$$

*Lower bound on $(-\log p_{1,t})''(y)$:* We establish two upper bounds on $\operatorname{Var}(W)$.
First, for *all* $a > 0$ and $b \in \mathbb{R}$, assume $b \ge 0$ by reflection symmetry $w \mapsto -w$. Since $(a + w^2)^{\alpha/2} e^{-w^2/2}$ is even and $e^{bw} \ge e^{-bw}$ for $w \ge 0$, we have $\mu_{a,b}(w) \ge \mu_{a,b}(-w)$ for all $w \ge 0$. Therefore $m := \mathbb{E}[W] = \int_0^\infty w(\mu_{a,b}(w) - \mu_{a,b}(-w))\,\mathrm{d}w \ge 0$ and $\mathbb{E}[W/(a + W^2)] = \int_0^\infty \frac{w}{a+w^2}(\mu_{a,b}(w) - \mu_{a,b}(-w))\,\mathrm{d}w \ge 0$. Integrating by parts on $1 = \mathbb{E}[(W - m)\psi'(W)] = \mathbb{E}[(W - m)(W - b - \frac{\alpha W}{a + W^2})]$ and using $\mathbb{E}[(W - m) b] = 0$ yields
$$\operatorname{Var}(W) = 1 + \alpha\mathbb{E}\!\left[\frac{W^2}{a + W^2}\right] - \alpha m\,\mathbb{E}\!\left[\frac{W}{a + W^2}\right] \le 1 + \alpha.$$
Hence, for all $s \in (0, 1 + 1/\alpha]$, using $s/\tau < 1$:
$$(-\log p_{1,t})''(y) \ge (1 + s)(1 - (1 + \alpha)) = -(1 + s)\alpha \ge -\left(2 + \frac{1}{\alpha}\right)\alpha = -(2\alpha + 1).$$
Second, for $s > 1 + 1/\alpha$, we have $\tau > s > 1$, so $\psi''(w) \ge 1 - 1/\tau > 0$ everywhere. By the Brascamp-Lieb inequality, $\operatorname{Var}(W) \le (1 - 1/\tau)^{-1} = \tau/(\tau - 1)$. Using $\sigma \ge 1$ (so $-1 \le \sigma^{-2} - 1 \le 0$ and $\tau - 1 \ge s - 1 > 0$) and strict decrease of $(1+s)/(s-1)$ on $(1, \infty)$:
$$(-\log p_{1,t})''(y) \ge (1 + s)\!\left(1 - \frac{s}{\tau - 1}\right) = (1 + s)\frac{\sigma^{-2} - 1}{s + \sigma^{-2} - 1} \ge -\frac{1 + s}{s - 1} > -\frac{2 + 1/\alpha}{1/\alpha} = -(2\alpha + 1).$$
Thus $-(2\alpha + 1) \le (-\log p_{1,t})''(y) \le 9/8$ for all $t \ge 0$ and $y \in \mathbb{R}$, proving $V_{\alpha, \sigma} \in \mathcal{V}(d, \overline{L}, M)$.

*Step 3: Barrier height.* Differentiating $v(u)$ gives critical points at $u = 0$ and $u^2 = \alpha(\sigma^2 - 1)$ (for $\sigma > 1$). Evaluating $v(0) - v(\sqrt{\alpha(\sigma^2 - 1)})$ yields $\frac{\alpha}{2}(\log \sigma^2 - 1 + \sigma^{-2})$, which gives part (2).

*Step 4: Lower bounds on $Z_1$, $C_{\mathrm{PI}}$, $C_{\mathrm{mLSI}}$, and $C_{\mathrm{PI}}(\mathbf{P}^{(T)})$.* Dropping the $+1$ in $(1 + u^2/\alpha)^{\alpha/2}$ and substituting $w = u^2/(2\sigma^2)$ gives
$$Z_1 > 2\int_0^\infty \left(\frac{u^2}{\alpha}\right)^{\alpha/2} e^{-u^2/(2\sigma^2)}\,\mathrm{d}u = \frac{(2\sigma^2)^{(\alpha+1)/2}}{\alpha^{\alpha/2}} \Gamma\!\left(\frac{\alpha + 1}{2}\right).$$
By Stirling's lower bound $\Gamma(z) \ge \sqrt{2\pi}\,z^{z - 1/2} e^{-z}$ ($z > 0$) with $z = (\alpha + 1)/2$,
$$Z_1 > 2\sqrt{\frac{\pi}{e}}\,\sigma \left(\frac{(\alpha+1)\sigma^2}{e \alpha}\right)^{\alpha/2} > 2\sqrt{\frac{\pi}{e}}\,\sigma\left(\frac{\sigma^2}{e}\right)^{\alpha/2} = 2\sqrt{\pi}\left(\frac{\sigma^2}{e}\right)^{(\alpha+1)/2}.$$
For $C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}})$, take the Lipschitz test function $f(x) := \operatorname{sgn}(x_1)\min(|x_1|, 1)$. By symmetry $\mathbb{E}[f] = 0$, $\operatorname{Var}(f) \ge \mathbb{P}(|X_1| \ge 1) = 1 - \mathbb{P}(|X_1| < 1)$, and $\mathbb{E}[\|\nabla f\|_2^2] = \mathbb{P}(|X_1| < 1)$. Moreover,
$$\int_{-1}^1 \left(1 + \frac{u^2}{\alpha}\right)^{\alpha/2} e^{-u^2/(2\sigma^2)}\,\mathrm{d}u \le 2\left(1 + \frac{1}{\alpha}\right)^{\alpha/2} < 2\sqrt{e}.$$
Hence
$$C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}) \ge \frac{1}{\mathbb{P}(|X_1| < 1)} - 1 > \frac{Z_1}{2\sqrt{e}} - 1 > \sqrt{\frac{\pi}{e}}\left(\frac{\sigma^2}{e}\right)^{(\alpha+1)/2} - 1 > \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4} - 1,$$
using $\pi > e$ and $\alpha + 1 = (\overline{L} + 1)/2$. For the modified log-Sobolev constant in the normalisation of eq. (3) of He et al., linearise: $f$ is bounded and $1$-Lipschitz with $\mathbb{E}[f] = 0$, so $F_\eta := 1 + \eta f$ is positive for $0 < \eta < 1$, and since $(1+x)\log(1+x) = x + x^2/2 + O(x^3)$ uniformly for $|x| \le 1/2$, $\mathrm{Ent}[F_\eta] = \frac{\eta^2}{2}\mathrm{Var}(f) + O(\eta^3)$ and $\mathbb{E}[F_\eta^{-1}\|\nabla F_\eta\|^2] = \eta^2\,\mathbb{E}[\|\nabla f\|^2] + O(\eta^3)$. Letting $\eta \to 0$ gives $C_{\mathrm{mLSI}} \ge \mathrm{Var}(f)/(2\mathbb{E}[\|\nabla f\|^2])$, hence $C_{\mathrm{mLSI}} > \frac{1}{2}\bigl(\bigl(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\bigr)^{(\overline{L}+1)/4} - 1\bigr)$; the same argument over all bounded Lipschitz $f$ gives $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$. (Revision 2: the earlier text claimed $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}$, which is false in this normalisation, as the standard Gaussian shows.)

For $C_{\mathrm{PI}}(\mathbf{P}^{(T)})$ ($T > 1$), let $X(T) = T X_0 + B(T)$ with $B(T) \sim \mathcal{N}(0, T I_d)$ independent of $X_0 \sim \pi_{V_{\alpha,\sigma}}$, and take $f(x) := \mathbf{1}_{x_1 > 0}$. Then $\operatorname{Var}_{\pi}(f) = 1/4$. Letting $p_+(z_1) := \mathbb{P}(X_1 > 0 \mid T X_1 + B_1(T) = z_1)$, symmetry gives $p_+(-z_1) = 1 - p_+(z_1)$ and $p_+(z_1) \ge 1/2$ for $z_1 \ge 0$, so $p_+(z_1)(1 - p_+(z_1)) \le \min(p_+(z_1), 1 - p_+(z_1))$ yields
$$\mathbb{E}[\operatorname{Var}_{\nu_T}(f)] \le 2\mathbb{P}(X_1 < 0,\; T X_1 + B_1(T) \ge 0) = 2\int_0^\infty \pi_1(u)\,\mathbb{P}(\mathcal{N}(0, T) \ge T u)\,\mathrm{d}u.$$
Using the Gaussian tail bound $\mathbb{P}(\mathcal{N}(0, 1) \ge r) \le \frac{1}{2} e^{-r^2/2}$ ($r \ge 0$) and $(1 + u^2/\alpha)^{\alpha/2} \le e^{u^2/2}$,
$$\mathbb{E}[\operatorname{Var}_{\nu_T}(f)] \le \frac{1}{Z_1}\int_0^\infty \left(1 + \frac{u^2}{\alpha}\right)^{\alpha/2} e^{-T u^2/2}\,\mathrm{d}u \le \frac{1}{Z_1}\int_0^\infty e^{-(T-1)u^2/2}\,\mathrm{d}u = \frac{1}{Z_1}\sqrt{\frac{\pi}{2(T - 1)}}.$$
Dividing $\operatorname{Var}_\pi(f) = 1/4$ by this upper bound and substituting our lower bound on $Z_1$ yields
$$C_{\mathrm{PI}}(\mathbf{P}^{(T)}) \ge \frac{\sqrt{2(T - 1)}}{4\sqrt{\pi}} Z_1 > \sqrt{\frac{T - 1}{2}} \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4}. \qquad \square$$

---

## 4. Theorem 2: Limitation of Gaussian-Base Disjoint-Ball Packing Lower Bounds

**Theorem 2.** Fix $d \ge 2$, $\overline{L} \ge 2$, $M \ge 2d$, $\sigma_0 > 0$, $w \in (0, 1/2]$, and radii $R \ge 3r > 0$. Let $p_0 = \mathcal{N}(0, \sigma_0^2 I_d)$, and suppose $v_1, \dots, v_N \in \mathbb{R}^d$ satisfy $\|v_j\|_2 = R$ and pairwise disjointness $B_r(v_j) \cap B_r(v_{j'}) = \emptyset$ for $j \ne j'$. If for at least one $j$ there exists a probability density $q_{v_j}$ supported on $B_r(v_j)$ such that $p_{v_j} := (1 - w) p_0 + w q_{v_j}$ satisfies Condition (3) (uniform OU-path $\overline{L}$-log-smoothness), then
$$N \le w^{-73} \exp\!\bigl(820(\overline{L} + 1)\bigr).$$

*Proof.* Write $v := v_j$ and $q := q_{v_j}$, and let $e_v := v / R$. We bound $R/\sigma_0$ and $\sigma_0\sqrt{d}/r$ using Lemma 1 at two scales $s$.

*Step 1: Upper bound on $R/\sigma_0$ at $s = 1/(2\sigma_0^2)$.* For $\theta \in \mathbb{R}$, tilt $p_v$ by $\exp(-\frac{s}{2}\|x - \theta v\|_2^2)$ (i.e., $z = s\theta v$), and denote the unnormalized component weights by
$$W_0(\theta) := (1-w)\int p_0(x) e^{-\frac{\|x - \theta v\|_2^2}{4\sigma_0^2}}\,\mathrm{d}x = (1-w)\left(\frac{2}{3}\right)^{d/2} \exp\!\left(-\frac{\theta^2 R^2}{6\sigma_0^2}\right),$$
$$W_1(\theta) := w\int_{B_r(v)} q(x) e^{-\frac{\|x - \theta v\|_2^2}{4\sigma_0^2}}\,\mathrm{d}x.$$
At $\theta = 1$, every $x \in B_r(v)$ has $\|x - v\|_2 \le r$, so $W_1(1) \ge w e^{-r^2/(4\sigma_0^2)}$. Since $R \ge 3r$, we have $2 R^2 - 3 r^2 \ge \frac{5}{3} R^2$, giving
$$\frac{W_1(1)}{W_0(1)} \ge \frac{w}{1-w}\left(\frac{3}{2}\right)^{d/2} \exp\!\left(\frac{2 R^2 - 3 r^2}{12\sigma_0^2}\right) \ge w \exp\!\left(\frac{5 R^2}{36\sigma_0^2}\right) > w \exp\!\left(\frac{R^2}{8\sigma_0^2}\right).$$
If $W_1(1) < W_0(1)$, this immediately implies $R^2 / \sigma_0^2 < 8 \log(1/w)$. Otherwise $W_1(1) \ge W_0(1)$. As $\theta \to -\infty$, $\|x - \theta v\|_2^2 / (4\sigma_0^2) \ge ((1-\theta)R - r)^2/(4\sigma_0^2)$ grows like $\theta^2 R^2/(4\sigma_0^2)$ whereas the exponent in $W_0(\theta)$ is $\theta^2 R^2/(6\sigma_0^2)$, so $W_1(\theta)/W_0(\theta) \to 0$. By continuity, there exists $\theta_* \in (-\infty, 1]$ with $W_1(\theta_*) = W_0(\theta_*)$. At $\theta_*$, the tilted $p_0$ component is $\mathcal{N}(\frac{1}{3}\theta_* v, \frac{2}{3}\sigma_0^2 I_d)$ with mean along $e_v$ at most $\frac{1}{3} R$, while the tilted $q$ component remains supported on $B_r(v)$ with mean along $e_v$ at least $R - r \ge \frac{2}{3} R$. By the law of total variance and Lemma 1,
$$\frac{\overline{L} + 1}{s} \ge \operatorname{Var}_{\pi_{s, s\theta_* v}}(\langle X, e_v \rangle) \ge \frac{1}{4}\left(\frac{2}{3} R - \frac{1}{3} R\right)^2 = \frac{R^2}{36},$$
yielding $R^2/\sigma_0^2 \le 72(\overline{L} + 1)$. Combining both cases gives
$$\frac{R^2}{\sigma_0^2} \le A^2 := \max\!\left(72(\overline{L} + 1),\; 8\log\frac{1}{w}\right).$$

*Step 2: Lower bound on $r/(\sigma_0\sqrt{d})$.* Fix $\gamma := 1/10$ and $\eta := 1/10$, and set $\sigma_1 := r / \sqrt{\gamma d}$.
If $\sigma_1 < \sigma_0$, apply Lemma 1 at $s := \sigma_1^{-2} = \gamma d / r^2$ with tilt center $m(D) := (1 - D/R) v$ ($D \ge 0$). Then
$$W_0(D) = (1-w)\left(\frac{\sigma_1^2}{\sigma_0^2 + \sigma_1^2}\right)^{d/2} \exp\!\left(-\frac{\|m(D)\|_2^2}{2(\sigma_0^2 + \sigma_1^2)}\right) \le (1-w)\left(\frac{\sigma_1^2}{\sigma_0^2 + \sigma_1^2}\right)^{d/2},$$
while $W_1(D) \ge w\exp(-(D + r)^2/(2\sigma_1^2))$ for all $D \ge 0$.
- If $W_1(0) < W_0(0)$, then $w e^{-\gamma d / 2} < (1-w)(1 + \sigma_0^2/\sigma_1^2)^{-d/2}$, so $(1 + \sigma_0^2/\sigma_1^2)^{d/2} < \frac{1-w}{w} e^{\gamma d / 2}$.
- If $W_1(0) \ge W_0(0)$, since $\sigma_1^2 < \sigma_0^2 + \sigma_1^2$ implies $W_1(D)/W_0(D) \to 0$ as $D \to +\infty$, there exists $D_* \ge 0$ with $W_1(D_*) = W_0(D_*)$. Then
  $$\frac{(D_* + r)^2}{2\sigma_1^2} \ge \frac{d}{2}\log\!\left(1 + \frac{\sigma_0^2}{\sigma_1^2}\right) - \log\frac{1-w}{w}.$$
  At $D_*$, the tilted $p_0$ component has exact mean $\mu_0 = \frac{\sigma_0^2}{\sigma_0^2 + \sigma_1^2} m(D_*)$, so
  $$\langle v - \mu_0, e_v \rangle = \frac{\sigma_1^2}{\sigma_0^2 + \sigma_1^2} R + \frac{\sigma_0^2}{\sigma_0^2 + \sigma_1^2} D_* \ge \frac{1}{2} D_*$$
  (using $\sigma_0 > \sigma_1$). Since the tilted $q$ component has mean $\mu_1 \in B_r(v)$, we have $\langle \mu_1 - \mu_0, e_v \rangle \ge \frac{1}{2} D_* - r$. Lemma 1 gives $\frac{1}{4}(\frac{1}{2}D_* - r)_+^2 \le (\overline{L} + 1)\sigma_1^2$, so $D_* + r \le \sigma_1(4\sqrt{\overline{L}+1} + 3\sqrt{\gamma d})$. By Young's inequality $(a + b)^2 \le (1 + \eta^{-1}) a^2 + (1 + \eta) b^2$,
  $$\frac{(D_* + r)^2}{2\sigma_1^2} \le 8\left(1 + \frac{1}{\eta}\right)(\overline{L} + 1) + \frac{9}{2}(1 + \eta)\gamma d.$$
  In both subcases ($W_1(0) < W_0(0)$ and $W_1(0) \ge W_0(0)$), exponentiating gives
  $$\left(\frac{\sigma_0^2 \gamma d}{r^2}\right)^{d/2} < \left(1 + \frac{\sigma_0^2}{\sigma_1^2}\right)^{d/2} \le \frac{1}{w}\exp\!\left(8\left(1 + \frac{1}{\eta}\right)(\overline{L}+1) + \frac{9}{2}(1+\eta)\gamma d\right).$$

*Step 3: Volume packing bound.* Since the $N$ disjoint balls $B_r(v_j)$ lie inside $B_{R+r}(0)$ and $R \ge 3r$ implies $1 + R/r \le \frac{4}{3} R/r$,
$$N \le \left(1 + \frac{R}{r}\right)^d \le \left(\frac{4}{3}\frac{R}{r}\right)^d \le \left(\frac{16}{9}\frac{\sigma_0^2 d}{r^2}\cdot\frac{A^2}{d}\right)^{d/2}.$$
- When $\sigma_1 < \sigma_0$, substituting Step 2 (with $\gamma = \eta = 1/10$, so $8(1 + \eta^{-1}) = 88$ — wait: multiplying the $d/2$-log bound by $1$ gives $\frac{d}{2}\log(1 + \sigma_0^2/\sigma_1^2)$, so no extra factor of $2$; our verifier conservatively uses $16(1+\eta^{-1}) = 176$ and $9(1+\eta)\gamma = 99/100$, which is strictly weaker and valid!):
  $$N \le \frac{1}{w}\exp\bigl(176(\overline{L}+1)\bigr)\left(\frac{16 e^{99/100}}{9\gamma}\cdot\frac{A^2}{d}\right)^{d/2}.$$
  Applying $\log x \le x / e$ ($x > 0$) to $x := \frac{16 e^{99/100}}{9\gamma}\cdot\frac{A^2}{d}$ eliminates $d$:
  $$x^{d/2} = \exp\!\left(\frac{d}{2}\log x\right) \le \exp\!\left(\frac{8 e^{99/100}}{9 e \gamma} A^2\right).$$
  With $\gamma = 1/10$, $\frac{8 e^{99/100}}{9 e \gamma} < 8.9$, so $176(\overline{L}+1) + 8.9 A^2 \le 820(\overline{L}+1) + 72\log(1/w)$, yielding $N \le w^{-73} e^{820(\overline{L}+1)}$.
- When $\sigma_1 \ge \sigma_0$, we have $\sigma_0^2 d / r^2 \le 1/\gamma$ directly, so $N \le (\frac{16}{9\gamma}\frac{A^2}{d})^{d/2} \le \exp(\frac{8}{9 e \gamma} A^2) \le w^{-73} e^{820(\overline{L}+1)}$. $\square$

---

## 5. Theorem 3: Proposition 1 of #10980 in $k$ Coordinates (Sub-Dimensional Extension with New Constants)

This section is a direct extension of Proposition 1 of proposal #10980 (X. Huang), not a new main lower bound: the construction and proof are those of Proposition 1, written in $k$ coordinates, multiplied by a standard Gaussian in the other $d - k$ coordinates, and run with new constants ($R = 8\sqrt{k}$, $r = 2\sqrt{k}$, $w = 2/5$ as in Proposition 1, $c = 7500$, threshold $3/4$ instead of $2/3$). At $k = d$ the class $\mathcal{V}(d, 3 \times 10^7 d, 27 d)$ lies inside Proposition 1's $\mathcal{V}(d, 2 \times 10^8 d, 59 d)$ and the query bound is the same.

**Theorem 3.** Set $C_0 := 3 \times 10^7$. For every integer $d \ge 4$, every integer $k \in \{4, \dots, d\}$, and every $\varepsilon \in (0, 1/4)$, any randomized adaptive exact first-order algorithm achieving $\mathbb{P}(|\widehat{\Delta F} - \Delta F(V)| \le \varepsilon) \ge 3/4$ on $\mathcal{V}(d, C_0 k, d + 26 k)$ must make at least
$$Q \ge \frac{1}{2}\left(\frac{3}{2}\right)^{k-2} = \exp(\Omega(\overline{L}))$$
queries in the worst case. In particular, for all $d \ge 104$ and all $k \in \{4, \dots, \lfloor d/26 \rfloor\}$, this lower bound holds on $\mathcal{V}(d, C_0 k, 2d)$ (at the minimum allowed second moment $M = 2d$ and in the sub-dimensional regime $\overline{L} \ll d$).

*Proof.* Set $R := 8\sqrt{k}$, $r := 2\sqrt{k}$, $w := 2/5$, $s_0 := 3/4$, $s_1 := 9/10$, and $c := 7500$. For any $u = (\frac{1}{2}, \frac{\sqrt{3}}{2}\tilde{u}) \in S^{k-1}$ with $\tilde{u} \in S^{k-2}$, put $v := R u \in \mathbb{R}^k$ and define $q_v^{(k)}(y) := Z_q^{-1} e^{-f_q(y)}$ on $B_r^{(k)}(v) \subset \mathbb{R}^k$ (extended by $0$ outside), where $f_q(y) := \frac{1}{2}\|y - v\|_2^2 + g(\|y - v\|_2/r)$ and $g(s) := c k (s - 3/4)_+^3 / (1 - s)$ for $s \in [0, 1)$. Let $\phi_0^{(k)}$ be the $\mathcal{N}(0, I_k)$ density, $p_v^{(k)} := (1 - w)\phi_0^{(k)} + w q_v^{(k)}$, and embed into $\mathbb{R}^d = \mathbb{R}^k \times \mathbb{R}^{d-k}$ by
$$p_v(y, z) := p_v^{(k)}(y)\,\phi_0^{(d-k)}(z), \qquad V_v(y, z) := -\log p_v(y, z) + \log p_v(0, 0),$$
alongside $V_0(x) := \frac{1}{2}\|x\|_2^2$.

- *Conditions (1), (2), (4):* Every $y \in B_r^{(k)}(v)$ satisfies $y_1 \ge 4\sqrt{k} - 2\sqrt{k} = 2\sqrt{k} > 0$ (so $B_r^{(k)}(v) \times \mathbb{R}^{d-k} \subset \Omega_B$) and $6\sqrt{k} \le \|y\|_2 \le 10\sqrt{k}$ (so $V_v = V_0$ on $B_{6\sqrt{k}}^{(k)}(0) \times \mathbb{R}^{d-k}$, giving $V_v(0)=0, \nabla V_v(0)=0$). Also $\pi_{V_v}(\Omega_B) = \frac{3}{10} + \frac{4}{10} = \frac{7}{10}$, so $\Delta F(V_v) = -\ln(7/3) \in (-1, -1/2)$, whereas $\Delta F(V_0) = 0$. By Chebyshev's sum inequality, $\mathbb{E}_{q_v^{(k)}}[\|Y - v\|_2^2] \le k$, so $\mathbb{E}_{p_v}[\|X\|_2^2] \le \frac{3}{5} k + \frac{2}{5}(64 k + k) + (d - k) = d + \frac{128}{5} k < d + 26 k$ (and $< 2d$ when $k \le \lfloor d/26 \rfloor$).
- *Condition (3) ($\overline{L} \le 3 \times 10^7 k$):* Since $p_v$ is a product of $p_v^{(k)}$ and $\mathcal{N}(0, I_{d-k})$, $-\nabla^2\log p_{v,t}$ is block-diagonal with bottom-right block $I_{d-k}$; it suffices to bound the $k \times k$ block $-\nabla^2\log p_{v,t}^{(k)}$. On $\|y - v\|_2 \le \frac{3}{2}\sqrt{k}$, $g = 0$; Markov's inequality gives $Z_q \ge (1 - 4/9)(2\pi)^{k/2} = \frac{5}{9}(2\pi)^{k/2} > \frac{1}{2}(2\pi)^{k/2}$. Since $\|y\|_2^2/2 \le 50 k$ on $B_r^{(k)}(v)$, $q_v^{(k)}(y)/\phi_0^{(k)}(y) \le 2 e^{50 k - g(s)} \le e^{51 k - g(s)}$. For $s \in [9/10, 1)$ ($\delta := 1 - s \le 1/10$, $u := s - 3/4 \ge 3/20$), $g(s) \ge 7500(3/20)^3 k/\delta = \frac{405}{16} k/\delta$, so $g(s) - 51 k \ge (\frac{405}{16} - \frac{51}{10}) k/\delta = \frac{1617}{80} k/\delta > 20 k/\delta$. Direct rational bounds give $g'(s)/r < 130\sqrt{k}\,\delta^{-2}$ and $g''(s)/r^2 < 158\,\delta^{-3}$ on $[9/10, 1)$; using $e^{20/\delta} \ge (20/\delta)^5/120$ and $(20/\delta)^4/24$ yields $(g'(s)/r)^2 e^{-20k/\delta} < \frac{1}{10} k$ and $(g''(s)/r^2) e^{-20k/\delta} < \frac{1}{100}$. On the bulk $s \in [3/4, 9/10]$, monotonicity gives $g'(s)/r \le \frac{30375}{8}\sqrt{k}$ and $g''(s)/r^2 \le \frac{219375}{4}$. Applying the exact same OU-path mixture decomposition as in Proposition 1 gives positive part $< 6 \times 10^5 k < C_0 k$ and negative part $\le \frac{1}{2} R^2 + 2((\frac{30375}{8})^2 + \frac{2}{3}\cdot\frac{1}{10}) k < 3 \times 10^7 k = C_0 k$.
- *Packing and Yao's minimax principle:* Take a maximal packing $\{\tilde{u}_1, \dots, \tilde{u}_N\} \subset S^{k-2}$ with pairwise chord distances $> 1/\sqrt{3}$. Then $\|v_j - v_{j'}\|_2 = 4\sqrt{3k}\|\tilde{u}_j - \tilde{u}_{j'}\|_2 > 4\sqrt{k} = 2r$, so the cylindrical supports $B_r^{(k)}(v_j) \times \mathbb{R}^{d-k}$ are pairwise disjoint. With $n := k - 2 \ge 2$ and $\cos\theta = 5/6$, $\sin\theta = \sqrt{11}/6$, the spherical-cap covering bound yields $N \ge \frac{5}{6}\sqrt{2\pi n}(6/\sqrt{11})^n > (3/2)^{k-2}$. Since $|\Delta F(V_{v_j}) - \Delta F(V_0)| = \ln(7/3) > 1/2 > 2\varepsilon$, Yao's principle gives $Q \ge N/2 > \frac{1}{2}(3/2)^{k-2}$. $\square$

---

## 6. Theorem 4: Fixed-Dimension Deterministic Polynomial Upper Bound and Regime Localization

**Theorem 4.** For every $d \ge 2$, $\overline{L} \ge 2$, $M \ge 2d$, and $\varepsilon \in (0, 1/4)$, there is a deterministic exact first-order algorithm that estimates $\Delta F(V)$ to additive error strictly less than $\varepsilon$ (with probability $1$) on every $V \in \mathcal{V}(d, \overline{L}, M)$ (in fact, requiring only $t = 0$ $\overline{L}$-smoothness, $\mathbb{E}[\|X\|_2^2] \le M$, and $|\Delta F(V)| \le 1$) using at most
$$Q_{\mathrm{grid}}(d, \overline{L}, M, \varepsilon) \le \left(2 + \frac{4\sqrt{2 d \overline{L} M}}{\varepsilon}\right)^d$$
queries.

*Proof.* Set $R := \sqrt{16 M / \varepsilon}$. By Markov's inequality, $\pi_V(\mathbb{R}^d \setminus [-R, R]^d) \le \pi_V(\|X\|_2 > R) \le M / R^2 = \varepsilon / 16$. Since $|\Delta F(V)| \le 1$, both $\pi_V(\Omega_A)$ and $\pi_V(\Omega_B)$ are at least $(1 + e)^{-1} > 1/4$. Letting $I_A, I_B$ denote the integrals of $e^{-V}$ over $[-R, R]^d \cap \Omega_A$ and $[-R, R]^d \cap \Omega_B$ and $Z_A, Z_B$ the full half-space integrals, we have $1 - \varepsilon/4 < I_A/Z_A, I_B/Z_B \le 1$. Since $\varepsilon/4 < 1/16$ and $-\log(1 - u) \le \frac{16}{15} u$ for $u \in [0, 1/16]$,
$$\left|\left(-\log\frac{I_B}{I_A}\right) - \Delta F(V)\right| \le -\log\!\left(1 - \frac{\varepsilon}{4}\right) \le \frac{4}{15}\varepsilon.$$
Now partition $[-R, R]$ into $2m$ equal subintervals of length $h := R/m$ with $m := \lceil R\sqrt{\overline{L} d / (2\varepsilon)}\rceil = \lceil 2\sqrt{2 d \overline{L} M}/\varepsilon \rceil$. Because $2m$ is even, $x_1 = 0$ is a grid hyperplane, so every cubic cell $C_\alpha$ lies wholly in $\Omega_A$ or wholly in $\Omega_B$. Query $(V(c_\alpha), \nabla V(c_\alpha))$ at each cell center $c_\alpha$ (using $(2m)^d \le (2 + 4\sqrt{2 d \overline{L} M}/\varepsilon)^d$ queries) and set $\widehat{V}(x) := V(c_\alpha) + \langle \nabla V(c_\alpha), x - c_\alpha \rangle$ on $C_\alpha$. Since $\|x - c_\alpha\|_2 \le \sqrt{d}\,h/2$ and $\|\nabla^2 V\|_{\mathrm{op}} \le \overline{L}$, $|V(x) - \widehat{V}(x)| \le \frac{\overline{L} d h^2}{8} \le \frac{\varepsilon}{4}$ on $[-R, R]^d$. Computing $\widehat{I}_A, \widehat{I}_B$ in closed form (product of 1D exponential integrals) gives $|(-\log(\widehat{I}_B/\widehat{I}_A)) - (-\log(I_B/I_A))| \le \varepsilon/2$, hence total error $\le (\frac{4}{15} + \frac{1}{2})\varepsilon = \frac{23}{30}\varepsilon < \varepsilon$. $\square$

**Corollary (Fixed-dimension and fixed-barrier regimes).** Combined with Theorem 1 of He, Lei, Shao, and Zhang (2025, arXiv:2507.11236v4), both the fixed-$d$ regime (Theorem 4) and the fixed-$\overline{L}$ regime (He et al. 2025) admit polynomial query complexity in the remaining parameters. In particular, no lower bound of the form $\varepsilon^{-\Omega(\overline{L})}$ can exist at fixed $d$, and any super-polynomial lower bound needs $d \to \infty$ and $\overline{L} \to \infty$ together. The negative answers of #12069 and #12084 are of this kind.

---

## 7. Theorem 5: Geometric-Schedule Stagewise Decoupling Along Stochastic Localization

**Theorem 5.** For every $V \in \mathcal{V}(d, \overline{L}, M)$, let $\nu_s(\cdot \mid z) := \pi_{s, z}$ be the stochastic localization conditional law along $X(s) = s X_0 + B(s)$ ($X_0 \sim \pi_V$, $B(s) \sim \mathcal{N}(0, s I_d)$ independent, law $\xi_s$). For any $0 < s_1 < s_2$ and every $f \in L^2(\pi_V)$,
$$\mathbb{E}_{\xi_{s_1}}[\operatorname{Var}_{\nu_{s_1}}(f)] \le \left(\frac{s_2}{s_1}\right)^{\overline{L} + 1} \left(\frac{1 + s_1}{1 + s_2}\right)^{\overline{L}} \mathbb{E}_{\xi_{s_2}}[\operatorname{Var}_{\nu_{s_2}}(f)] < \left(\frac{s_2}{s_1}\right)^{\overline{L} + 1} \mathbb{E}_{\xi_{s_2}}[\operatorname{Var}_{\nu_{s_2}}(f)].$$
In particular, along the dyadic schedule $s_j = 2^j s_{\min}$ from $s_{\min} = \varepsilon^2/(M + \overline{L} d)$ to $s_{\max} = 2\overline{L}$, the coupled factor $((2\overline{L}(M + \overline{L} d))/\varepsilon^2)^{\overline{L}+1}$ decomposes into $K = \lceil \log_2(2\overline{L}(M + \overline{L} d)/\varepsilon^2) \rceil$ stages, each with stagewise variance ratio strictly below $2^{\overline{L}+1}$ (decoupled from $d, M, \varepsilon$).

*Proof.* For bounded smooth $f$ (and by density all $f \in L^2(\pi_V)$), $M_s := \mathbb{E}_{\nu_s}[f(X)]$ is a martingale with $\nabla_{X(s)} M_s = \operatorname{Cov}_{\nu_s}(X, f(X))$, so Itô's isometry gives
$$\frac{\mathrm{d}}{\mathrm{d}s}\mathbb{E}_{\xi_s}[\operatorname{Var}_{\nu_s}(f)] = -\mathbb{E}_{\xi_s}\bigl[\|\operatorname{Cov}_{\nu_s}(X, f(X))\|_2^2\bigr].$$
By Cauchy-Schwarz and Lemma 1, $\|\operatorname{Cov}_{\nu_s}(X, f(X))\|_2^2 \le \|\operatorname{Cov}(\nu_s)\|_{\mathrm{op}} \operatorname{Var}_{\nu_s}(f) \le \frac{1 + s + \overline{L}}{s(1 + s)} \operatorname{Var}_{\nu_s}(f)$. Using the exact partial-fraction identity $\frac{1 + s + \overline{L}}{s(1 + s)} = \frac{1 + \overline{L}}{s} - \frac{\overline{L}}{1 + s}$ and Grönwall's inequality over $[s_1, s_2]$ yields
$$\mathbb{E}_{\xi_{s_2}}[\operatorname{Var}_{\nu_{s_2}}(f)] \ge \mathbb{E}_{\xi_{s_1}}[\operatorname{Var}_{\nu_{s_1}}(f)] \exp\!\left(-(\overline{L}+1)\log\frac{s_2}{s_1} + \overline{L}\log\frac{1+s_2}{1+s_1}\right).$$
Rearranging and noting $(1+s_1)/(1+s_2) < 1$ completes the proof. $\square$

---

## 8. Status of the Question

PC-91235 is not open: it has been answered **No** by N. Polikarpova (#12069) and D. Titov (#12084, accepted for PC-91235), who construct hard families with $d, \overline{L} \to \infty$ together on which $C e^{C\overline{L}}(dM/\varepsilon)^p$ queries do not suffice. Both works state that they do not determine the sharp complexity for all parameters. The earlier version of this section, which described the question as open and suggested routes toward **Yes**, is withdrawn. Questions that remain open, as far as we know, include the sharp dependence of the query complexity on $(d, \overline{L}, M, \varepsilon)$ and whether the exponent $(\overline{L}+1)/4$ in Theorem 1 or the exponent $\overline{L}+1$ in Theorem 2 of He et al. is the right order for the Poincaré constant on $\mathcal{V}(d, \overline{L}, M)$.

---

## 9. Revision 2: Relation to Earlier Work and What Is Added

**Problem number.** This work answers PC-91235 (proposal #10980). It was filed by mistake as PC-090941 in issue #12106; PC-90941 (proposal #8114) concerns the tightness of the discrete-time annealed-importance-sampling oracle bound for geometric annealing, which this work does not address.

**Earlier answers.** #12069 (N. Polikarpova) proves that the answer is No, with $\exp(\Omega(d\log d))$ queries along a sequence with $\overline{L} = O(d)$ and $M = O(d^5)$. #12084 (D. Titov, accepted) adapts that construction to $M = 2d$ and $\overline{L} = \Theta(d/\log d)$, with $\exp(\Omega((d/\log d)\log\log d))$ queries. Priority for the negative answer belongs to those works.

**What this submission adds beyond them.**
1. *Functional-inequality constants (Theorem 1).* An explicit one-dimensional double well times a standard Gaussian lies in $\mathcal{V}(d, \overline{L}, M)$ and has Poincaré constant above $((2(M-d+1))/(e(\overline{L}+1)))^{(\overline{L}+1)/4} - 1$, modified log-Sobolev constant at least half of that (eq. (3) normalisation), and single-stage proximal-sampler Poincaré constant of the same order. At $M = 2d$ and fixed $\overline{L}$ this is $d^{\Omega(\overline{L})}$. This concerns the constants used in the analysis of He et al., not query complexity; for this symmetric family $\Delta F = 0$. It is not a matching lower bound for their Theorem 2: our exponent is $(\overline{L}+1)/4$, theirs is $\overline{L}+1$ in $O(\lambda^2)^{\overline{L}+1}$.
2. *A limitation of Proposition 1-type constructions (Theorem 2).* Gaussian-base disjoint-ball packings with OU-path $\overline{L}$-log-smooth members have at most $w^{-73}e^{820(\overline{L}+1)}$ balls, which explains why Proposition 1's template stops at $\exp(O(\overline{L}))$. #12069 and #12084 use different constructions.
3. *Proposition 1 in $k$ coordinates (Theorem 3).* A direct extension of Proposition 1 of #10980 (that proposition in $k$ coordinates, times a standard Gaussian, with new constants), giving $\exp(\Omega(\overline{L}))$ for every $d \ge 4$ and every $\overline{L} \in [4C_0, C_0 d]$ with $C_0 = 3 \times 10^7$, including $M = 2d$ for $k \le \lfloor d/26 \rfloor$. It is weaker than #12069 and #12084 where they apply; it holds at every $(d, k)$ rather than along a sequence.
4. *Fixed-dimension upper bound (Theorem 4).* A deterministic grid quadrature with $(2 + 4\sqrt{2d\overline{L}M}/\varepsilon)^d$ queries, so every hard family must have $d \to \infty$.
5. *Stagewise variance bound (Theorem 5).* An analysis tool along stochastic localization.

**Corrections in this revision.** Theorem 1(3) previously stated $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}$ and the package called Theorem 1 "sharp" and said it resolved the tightness of the coupled exponent of He et al. In the normalisation of eq. (3) of He et al., linearisation gives only $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$ (a standard Gaussian has $C_{\mathrm{mLSI}} = 1/2$ and $C_{\mathrm{PI}} = 1$); this is now the statement. The sharpness and tightness claims are withdrawn, since our exponent $(\overline{L}+1)/4$ does not match their $\overline{L}+1$. The phrases "No-Go" (Theorem 2), "decoupling" (Theorem 5) and "unconditional" are replaced by narrower wording.
