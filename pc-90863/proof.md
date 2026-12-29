# Exact Scaling, Structural Bounds, Layzer–Irvine Energy Identities, and Pair-Conservation Reduction for Cold-Matter Gravitational Clustering (PC-90863)

## 0. Scope and Honest Status

This note proves six theorems on the exact periodic Einstein–de Sitter Vlasov–Poisson system of Physics Commons problem **PC-90863** (Theorems 1–5, of which Theorem 3(2) is conditional on power-law energy trajectories, plus the Conditional Reduction Theorem 6) on the scaling structure, two-sided bounds and finiteness dichotomy, Layzer–Irvine energy identities and an optimal kinetic $L^{5/3}$ bound, the comoving pair-conservation reduction, and model singularity spectra for the clustering function $C_n^{\pm}(r)$ ($-3 < n \le 0$). Several items are already known; Section 0.1 separates known results from what is added here.

*Revision 2 (2026-12-28).* After review by @Schuture: the sharpness claims for (3.5) and for the kinetic constant are corrected (the optimal kinetic constant $\frac{125}{27}$ is now used), the fixed-$\sigma$ bound (4.5) is stated as an upper bound only and the "$n = -\frac{5}{2}$ threshold" claim is withdrawn, the slab example is restricted to the functional $\mathcal{C}[\varrho]$, the labels $h = 1$ / $h = \frac{2}{3}$ in Theorem 4(3) are corrected, the duplicated prefactor in the proof of (2.4) is removed, and known results are credited. See `REVISIONS.md`.

**What is not claimed:** This submission is **partial progress**, not a full proof or disproof of the PC-90863 Task or Milestones 1–3. Proving (i) finiteness and equality $C_n^+(r) = C_n^-(r) < \infty$ in the ordered four-fold limit $\sigma \to 0$, $a_i \to 0$, $L \to \infty$, $\ell \to 0$, (ii) commutation of those four limits with the pair-conservation flux, and (iii) control of the asymptotic infall ratio $h_n(u) = -v_{12}(u)/(H a r)$ as $u \to 0^+$ across an infinite hierarchy of nonlinear mergers remains open.

### 0.1 Known results and what is added

- **Problem statement (issue #7208).** Its remark "What the exponent means" states the scaling map with $\lambda = s^{2/(3+n)}$, the exact self-similarity $C_n^{\pm}(r, a) = C_n^{\pm}(r a^{-2/(3+n)})$ without assumptions, and the equivalence of the Task with the mean mass within a fixed physical distance being $a^{o(1)}$ (our Theorem 1(2)–(4)). Its section "Elementary bounds" states $C_n(r) \ge c$ for a universal $c > 0$, monotonicity of $r^3 C_n$, the all-or-nothing finiteness dichotomy and the exponent range $[0, 3]$ (our Theorem 2(1)–(3) up to explicit constants). Its remark "The order of limits is essential" notes that folds and $r^{-3/2}$ cusps give only logarithmic growth of $C_n$, and it describes the collapse map $k^n \mapsto k^{-(15+n)/4}$ of [GNEKBS25, App. B] (cf. our Theorem 5). Its Milestone 1 and 2 text gives the exponent $\frac{3(3+n)}{6+n}$ of the relation $\Delta^2_{\mathrm{NL}} \propto \Delta^2_{\mathrm{L}}$ preferred by [S03].
- **Layzer–Irvine equation and virial ratio.** The Layzer–Irvine equation $\frac{d}{dt}(K+W) + H(2K+W) = 0$ is classical (eq. (4) of [DMW97], citing Peebles 1980, eq. [24.7]). The self-similar ratio $K = \frac{4}{7+n}|W|$ of Theorem 3(2) is eq. (5) of [DMW97], which credits Peebles (1980, eq. [74.6]) and Davis & Peebles (1983, eq. [33]); [DMW97] also note the linear-theory value $K/|W| = \frac{2}{3}$.
- **Pair conservation.** The pair-conservation equation is classical (written e.g. as eq. (9) of [M18]). The relation $\gamma = \frac{h d (n+d)}{h(n+d) + 2}$ for constant $h$, derived without assuming stable clustering, is eq. (3.5) of [M18] (journal numbering; it is eq. (13) of the consecutively numbered arXiv v1, the fifth equation of its Section 3); our (5.4) is its $d = 3$ case, written for a variable $h(u)$. The exponent $\gamma = \frac{3\beta(n+3)}{3 + \beta(n+3)}$ for $\Delta^2_{\mathrm{NL}} \propto (\Delta^2_{\mathrm{L}})^{\beta}$ is eq. (43) of [S03].
- **Added here.** The explicit constant $\frac{1}{8}$ and the explicit rational covering constants $M = 461$, $365$; the exact two-slab values showing that the functional $\mathcal{C}[\varrho]$ can be below $1$; the analysis of (3.5) (equality at $q = 1$ and $q = 2$, the exact ratio $\frac{15}{32}$ for a single ball of radius $r$, so the optimal constant is within a factor $\frac{32}{15}$ for every $q$); the derivation of the Layzer–Irvine identity and its two monotone forms for the regularized periodic system (1.1); the optimal kinetic interpolation constant $\frac{125}{27}$ (bathtub principle); the regularized pair-conservation identity (5.3) derived directly from (1.1) for the $C_n$ of the problem, the logarithmic Cesàro formula (5.5), the sandwich (5.6) and the exact correspondence $\beta = \frac{3}{2}h$; the explicit fold and cusp coefficients $\frac{1}{4}$, $\frac{3}{4}$ and the cusp trichotomy; and the Conditional Reduction Theorem 6. The Theorem 1 scaling computations write out the verification of the remark in #7208.

---

## 1. The Exact PC-90863 System

For $L > 0$, let $\mathbb{T}_L = (\mathbb{R}/L\mathbb{Z})^3$ with normalized Lebesgue measure $d\mu(x) = L^{-3}\,dx$. Time is parameterized so that the Einstein–de Sitter scale factor is $a(t) = t^{2/3}$ ($t > 0$), giving $\dot{a} = \frac{2}{3}t^{-1/3} = \frac{2}{3}a^{-1/2}$ and Hubble rate $H(t) = \dot{a}/a = \frac{2}{3}t^{-1} = \frac{2}{3}a^{-3/2}$. The phase-space density $f(t, x, p) \ge 0$ on $\mathbb{T}_L \times \mathbb{R}^3$ obeys
$$\partial_t f + \frac{p}{a^2}\cdot\nabla_x f - \nabla_x\Phi\cdot\nabla_p f = 0, \qquad \Delta_x\Phi = \frac{2}{3a}(\varrho - 1), \qquad \varrho(t, x) = \int_{\mathbb{R}^3} f(t, x, p)\,dp, \tag{1.1}$$
with zero-mean periodic potential $\int_{\mathbb{T}_L} \Phi(t, x)\,dx = 0$.

Fix $n > -3$, $\ell, \sigma > 0$, $0 < a_i < 1$, and the radial bump $g(p) = c\,e^{-1/(1-|p|^2)}\mathbf{1}_{|p|<1}$ with $\int_{\mathbb{R}^3} g\,dp = 1$. Let
$$\delta_1^{(L,\ell)}(x) = L^{-3/2}\sum_{k \in (2\pi/L)\mathbb{Z}^3 \setminus \{0\}} |k|^{n/2} e^{-\ell^2 |k|^2/2}\, c_k\, e^{i k\cdot x}, \qquad c_{-k} = \overline{c_k}, \quad \mathbb{E}|c_k|^2 = 1, \tag{1.2}$$
where $\{c_k\}$ are centered circular complex Gaussians independent up to the reality condition, and set $\psi^{(L,\ell)} = -\nabla\Delta^{-1}\delta_1^{(L,\ell)}$. At $t_i = a_i^{3/2}$ ($a(t_i) = a_i$),
$$f(t_i, x, p) = \varrho_i(x)\,\sigma^{-3} g\!\left(\frac{p - \tfrac{2}{3}a_i^{3/2}\psi^{(L,\ell)}(x)}{\sigma}\right), \qquad \varrho_i = \frac{e^{a_i\delta_1^{(L,\ell)}}}{L^{-3}\int_{\mathbb{T}_L} e^{a_i\delta_1^{(L,\ell)}}\,dx}. \tag{1.3}$$
Because $f(t_i, \cdot, \cdot) \in C_c^\infty(\mathbb{T}_L \times \mathbb{R}^3)$, Rein and Rendall [RR94] guarantee a unique global classical solution $f \in C^1([t_i, \infty) \times \mathbb{T}_L \times \mathbb{R}^3)$ with compact momentum support on every compact time interval and conserved mean density $L^{-3}\int_{\mathbb{T}_L}\varrho(t,x)\,dx = 1$.

For any $0 < r < L/2$ and $a > 0$, let $\chi_{B_r}(z) := \frac{3}{4\pi r^3}\mathbf{1}_{|z|<r}$ on $\mathbb{T}_L$ (where $|z|$ is the torus distance) and define the deterministic clustering functional and its expectation at scale factor $a$:
$$\mathcal{C}[\varrho](r) := \frac{1}{L^3}\int_{\mathbb{T}_L} \varrho(x)\,(\varrho * \chi_{B_r})(x)\,dx, \qquad C_n(r, a; L, \ell, a_i, \sigma) := \mathbb{E}\bigl[\mathcal{C}[\varrho(a^{3/2}, \cdot)](r)\bigr]. \tag{1.4}$$
At $a = 1$, $C_n(r; L, \ell, a_i, \sigma) = C_n(r, 1; L, \ell, a_i, \sigma)$, and the ordered upper and lower limits are
$$C_n^{+}(r, a) := \limsup_{\ell\to 0}\,\limsup_{L\to\infty}\,\limsup_{a_i\to 0}\,\limsup_{\sigma\to 0}\, C_n(r, a; L, \ell, a_i, \sigma),$$
with $C_n^{-}(r, a)$ defined by replacing every $\limsup$ by $\liminf$, and $C_n^{\pm}(r) := C_n^{\pm}(r, 1)$.

---

## 2. Theorem 1: Exact Scaling Group, Assumption-Free Self-Similarity, and Physical-Mass Equivalence

**Theorem 1.** *Let $n > -3$.*
1. *(Exact PDE symmetry.)* *For every $s, \lambda > 0$, if $(f, \Phi)$ solves (1.1) on $\mathbb{T}_{\lambda L}$, then*
   $$\tilde{f}(t, x, p) := (s^{1/2}\lambda)^3 f\bigl(s^{3/2}t, \lambda x, s^{1/2}\lambda p\bigr), \qquad \tilde{\Phi}(t, x) := \frac{s}{\lambda^2}\Phi\bigl(s^{3/2}t, \lambda x\bigr) \tag{2.1}$$
   *solves (1.1) on $\mathbb{T}_L$.*
2. *(Exact Gaussian initial-data covariance and Galilean invariance.)* *Coupling $\lambda = s^{2/(3+n)}$ maps the law of the initial data (1.3) at $(L, \ell, a_i, \sigma)$ identically onto the law at $(\lambda L, \lambda\ell, s a_i, s^{1/2}\lambda\sigma)$. Consequently, for every $r, a > 0$ and all regularizations with $0 < r < L/2$,*
   $$C_n(r, a; L, \ell, a_i, \sigma) = C_n\!\left(r a^{-\frac{2}{3+n}}, 1;\; L a^{-\frac{2}{3+n}}, \ell a^{-\frac{2}{3+n}}, a_i a^{-1}, \sigma a^{-\frac{1}{2}-\frac{2}{3+n}}\right). \tag{2.2}$$
   *Moreover, for any deterministic or random spatially uniform momentum shift $P_0 \in \mathbb{R}^3$, the Galilean boost $(x, p) \mapsto (x + X_0(t), p + P_0)$ with $\dot{X}_0 = P_0/a^2$ leaves (1.1) and $\mathcal{C}[\varrho](r)$ strictly invariant.*
3. *(Self-similarity without assumptions, as stated in the problem.)* *Without assuming any limit exists,*
   $$C_n^{+}(r, a) = C_n^{+}\!\left(r a^{-\frac{2}{3+n}}\right), \qquad C_n^{-}(r, a) = C_n^{-}\!\left(r a^{-\frac{2}{3+n}}\right) \qquad (\forall r, a > 0). \tag{2.3}$$
4. *(Physical-mass equivalence and $(d,\kappa)$ generalization.)* *Let $M_{\mathrm{phys}}^{\pm}(R_{\mathrm{phys}}, a) := \frac{4\pi}{3}(R_{\mathrm{phys}}/a)^3 C_n^{\pm}(R_{\mathrm{phys}}/a, a)$ be the mean mass within fixed physical radius $R_{\mathrm{phys}} > 0$ of a typical particle. Then*
   $$\lim_{a\to\infty}\frac{\ln M_{\mathrm{phys}}^{\pm}(R_{\mathrm{phys}}, a)}{\ln a} = 0 \iff \lim_{r\to 0}\frac{\ln C_n^{\pm}(r)}{\ln(1/r)} = \frac{3(3+n)}{5+n}. \tag{2.4}$$
   *In $d$ spatial dimensions with Poisson coupling $\frac{2\kappa}{3a}(\varrho - 1)$ and linear growing mode $D(a) = a^\nu$ (for $d=3$, $\nu(\kappa) = (\sqrt{1+24\kappa}-1)/4$ from $\beta^2 + \frac{1}{3}\beta - \frac{2\kappa}{3} = 0$ with $\beta_+ = \frac{2}{3}\nu$), the same scaling gives $\gamma_{\mathrm{sc}}(n, d, \nu) = \frac{d(d+n)}{d+n+2\nu}$.*

*Credit.* Items 2–4 (scaling covariance with $\lambda = s^{2/(3+n)}$, exact self-similarity and the physical-mass equivalence) are stated in the remark "What the exponent means" of the problem statement #7208; we write out the verification. At $\nu = 1$ the $d$-dimensional formula is the $h = 1$ case of eq. (3.5) of [M18].

*Proof.*
(1) Set $t' = s^{3/2}t$, $x' = \lambda x$, $p' = s^{1/2}\lambda p$, so $a(t') = (s^{3/2}t)^{2/3} = s a(t)$. Integrating $\tilde{f}$ over $p$ gives $\tilde{\varrho}(t, x) = \int (s^{1/2}\lambda)^3 f(t', x', s^{1/2}\lambda p)\,dp = \varrho(t', x')$. For the Poisson equation, $\Delta_x\tilde{\Phi}(t, x) = (s/\lambda^2)\lambda^2 (\Delta_{x'}\Phi)(t', x') = s \cdot \frac{2}{3 s a(t)}(\varrho(t', x') - 1) = \frac{2}{3a(t)}(\tilde{\varrho}(t, x) - 1)$. For the Vlasov equation, each of the three terms acquires the identical prefactor $s^{3/2}(s^{1/2}\lambda)^3$:
- $\partial_t\tilde{f} = s^{3/2}(s^{1/2}\lambda)^3 \partial_{t'}f$;
- $\frac{p}{a^2}\cdot\nabla_x\tilde{f} = \frac{p'/(s^{1/2}\lambda)}{(a'/s)^2}\cdot \lambda (s^{1/2}\lambda)^3 \nabla_{x'}f = s^{3/2}(s^{1/2}\lambda)^3 \frac{p'}{a'^2}\cdot\nabla_{x'}f$;
- $-\nabla_x\tilde{\Phi}\cdot\nabla_p\tilde{f} = -\frac{s}{\lambda}(\nabla_{x'}\Phi)\cdot (s^{1/2}\lambda)(s^{1/2}\lambda)^3\nabla_{p'}f = -s^{3/2}(s^{1/2}\lambda)^3\nabla_{x'}\Phi\cdot\nabla_{p'}f$.

(2) Under $(L, \ell) \mapsto (\lambda L, \lambda\ell)$, the dual lattice is $k' = k/\lambda \in (2\pi/(\lambda L))\mathbb{Z}^3\setminus\{0\}$. Therefore
$$\delta_1^{(\lambda L, \lambda\ell)}(\lambda x) = (\lambda L)^{-3/2}\sum_k |k/\lambda|^{n/2} e^{-(\lambda\ell)^2 |k/\lambda|^2/2}\, c_k\, e^{i k\cdot x} = \lambda^{-(3+n)/2}\delta_1^{(L,\ell)}(x)$$
in distribution. Hence $s a_i\,\delta_1^{(\lambda L, \lambda\ell)}(\lambda x) \stackrel{d}{=} a_i\delta_1^{(L,\ell)}(x)$ if and only if $s \lambda^{-(3+n)/2} = 1$, i.e., $\lambda = s^{2/(3+n)}$. Simultaneously, $\psi^{(\lambda L, \lambda\ell)}(\lambda x) \stackrel{d}{=} \lambda^{1-(3+n)/2}\psi^{(L,\ell)}(x) = \lambda s^{-1}\psi^{(L,\ell)}(x)$, so $\frac{2}{3}(s a_i)^{3/2}\psi^{(\lambda L, \lambda\ell)}(\lambda x) \stackrel{d}{=} s^{1/2}\lambda\cdot \frac{2}{3}a_i^{3/2}\psi^{(L,\ell)}(x)$, matching $p' = s^{1/2}\lambda p$ and $\sigma' = s^{1/2}\lambda\sigma$. Setting $s = a$ gives (2.2). For the Galilean boost, $f_{\mathrm{boost}}(t, x, p) = f(t, x - X_0(t), p - P_0)$ satisfies $\partial_t f_{\mathrm{boost}} + \frac{p}{a^2}\cdot\nabla_x f_{\mathrm{boost}} = \partial_t f + \frac{p - P_0}{a^2}\cdot\nabla_x f$ because $\dot{X}_0 = P_0/a^2$, while $\Phi_{\mathrm{boost}}(t, x) = \Phi(t, x - X_0(t))$ and $\mathcal{C}[\varrho_{\mathrm{boost}}](r) = \mathcal{C}[\varrho](r)$ by translation invariance on $\mathbb{T}_L$.

(3) For any fixed $a > 0$, each map $\sigma \mapsto \sigma a^{-1/2 - 2/(3+n)}$, $a_i \mapsto a_i a^{-1}$, $L \mapsto L a^{-2/(3+n)}$, $\ell \mapsto \ell a^{-2/(3+n)}$ is a strictly increasing bijection of $(0, \infty)$ onto $(0, \infty)$ preserving $0$ and $\infty$. Applying the four ordered $\limsup$ (resp. $\liminf$) operations to (2.2) yields (2.3).

(4) Substituting (2.3) into $M_{\mathrm{phys}}^{\pm}(R_{\mathrm{phys}}, a)$ gives $M_{\mathrm{phys}}^{\pm}(R_{\mathrm{phys}}, a) = \frac{4\pi}{3}R_{\mathrm{phys}}^3\, a^{-3} C_n^{\pm}(u)$ where $u = R_{\mathrm{phys}} a^{-(5+n)/(3+n)}$. Taking logarithms,
$$\frac{\ln M_{\mathrm{phys}}^{\pm}(R_{\mathrm{phys}}, a)}{\ln a} = -3 + \frac{\ln C_n^{\pm}(u)}{\ln(1/u)}\cdot\frac{\ln(1/u)}{\ln a} + \frac{\ln(\tfrac{4\pi}{3}R_{\mathrm{phys}}^3)}{\ln a},$$
and since $\frac{\ln(1/u)}{\ln a} = \frac{5+n}{3+n} - \frac{\ln R_{\mathrm{phys}}}{\ln a} \to \frac{5+n}{3+n}$ as $a \to \infty$ (equivalently $u \to 0^+$, monotonically and continuously), the left side tends to $0$ if and only if $\frac{\ln C_n^{\pm}(u)}{\ln(1/u)} \to 3\cdot\frac{3+n}{5+n}$, which is (2.4). (Revision 1 displayed the factor $\frac{5+n}{3+n}$ explicitly in addition to the ratio $\frac{\ln(1/u)}{\ln a}$, so it appeared twice; the explicit prefactor is removed; Checks P17, N17.) The linear-mode ODE $\ddot{\delta} + \frac{4}{3t}\dot{\delta} - \frac{2\kappa}{3t^2}\delta = 0$ has indicial polynomial $\beta(\beta-1) + \frac{4}{3}\beta - \frac{2\kappa}{3} = \beta^2 + \frac{1}{3}\beta - \frac{2\kappa}{3} = 0$, giving $\beta_+ = \frac{-1+\sqrt{1+24\kappa}}{6}$ ($\beta_+ = \frac{2}{3}, \beta_- = -1$ at $\kappa=1$) and $\nu = \frac{3}{2}\beta_+$. At $a = a_i$ ($\kappa=1$), the initial momentum $\bar{p}_i = \frac{2}{3}a_i^{3/2}\psi$ satisfies $\partial_t\varrho_i|_{\mathrm{lin}} = -a_i^{-2}\nabla\cdot\bar{p}_i = \frac{2}{3}a_i^{-1/2}\delta_1 = \dot{a}_i\delta_1$ and $\partial_t\bar{p}_i|_{\mathrm{lin}} = \frac{2}{3}\psi = -\nabla\Phi_{\mathrm{lin}}$, projecting strictly onto the growing mode. In $d$ dimensions, $a^{-d} C_{n,d}(R_{\mathrm{phys}} a^{-1 - 2\nu/(d+n)}) = \mathrm{const}$ gives $\gamma_{\mathrm{sc}}(n, d, \nu) = \frac{d(d+n)}{d+n+2\nu}$. $\square$

---

## 3. Theorem 2: Universal Lower Bound, Explicit Rational Doubling Inequality, Finiteness Dichotomy, and $L^q$ Interpolation

**Theorem 2.** *Let $\varrho \ge 0$ be any integrable density on $\mathbb{T}_L$ with $\int_{\mathbb{T}_L}\varrho\,d\mu = 1$.*
1. *(Universal lower bound; the functional $\mathcal{C}[\varrho]$ can be below $1$.)* *For every $0 < r < L/2$,*
   $$\mathcal{C}[\varrho](r) \ge \frac{1}{8}, \qquad \text{hence}\quad C_n^{\pm}(r) \ge \frac{1}{8}\quad (\forall r > 0). \tag{3.1}$$
   *The constant $1$ is not a lower bound for the deterministic functional $\mathcal{C}[\varrho]$: for the two-slab density $\varrho_{\mathrm{slab}}(x_1, x_2, x_3) = 2\cdot\mathbf{1}_{x_1 \in [0, 1/4)\cup[1/2, 3/4)}$ on $\mathbb{T}_1$,*
   $$\mathcal{C}[\varrho_{\mathrm{slab}}]\!\left(\frac{3}{8}\right) = \frac{211}{216} < 1, \qquad \mathcal{C}[\varrho_{\mathrm{slab}}]\!\left(\frac{7}{16}\right) = \frac{5123}{5488} < 1, \qquad \mathcal{C}[\varrho_{\mathrm{slab}}]\!\left(\frac{4}{9}\right) = \frac{22901}{24576} < 1, \tag{3.2}$$
   *and mollifying $\varrho_{\mathrm{slab}}$ yields strictly positive $C^\infty(\mathbb{T}_1)$ densities with $\mathcal{C}[\varrho](3/8) < 1$. This concerns the functional only: it does not decide whether $C_n(r) \ge 1$ for the Gaussian ensemble (1.3), which is left open (we prove only $C_n^{\pm} \ge \frac{1}{8}$).*
2. *(Monotonicity and explicit rational doubling inequality.)* *For all $0 < r_1 \le r_2 < L/2$, $r_1^3\mathcal{C}[\varrho](r_1) \le r_2^3\mathcal{C}[\varrho](r_2)$. Moreover, for all $0 < r < L/4$,*
   $$\frac{1}{8}\,\mathcal{C}[\varrho](r) \le \mathcal{C}[\varrho](2r) \le M\,\mathcal{C}[\varrho](r), \tag{3.3}$$
   *with explicit rational covering constant $M = 461$ (dyadic lattice $\frac{1}{2}\mathbb{Z}^3$, max squared distance $\frac{3}{16} < \frac{1}{4}$), refined to $M = 365$ on $\frac{5}{9}\mathbb{Z}^3$ (max squared distance $\frac{25}{108} < \frac{1}{4}$). The same inequalities hold for $C_n(r; L, \ell, a_i, \sigma)$ and for both $C_n^+(r)$ and $C_n^-(r)$ for all $r > 0$.*
3. *(All-or-nothing finiteness dichotomy and exponent range; both stated in #7208, "Elementary bounds".)* *For every $n > -3$, either $C_n^+(r) < \infty$ for all $r > 0$ or $C_n^+(r) = \infty$ for all $r > 0$, and identically for $C_n^-(r)$. Whenever $C_n^+(r) < \infty$, all four asymptotic exponents satisfy*
   $$0 \le \liminf_{r\to 0}\frac{\ln C_n^{-}(r)}{\ln(1/r)} \le \limsup_{r\to 0}\frac{\ln C_n^{-}(r)}{\ln(1/r)} \le \limsup_{r\to 0}\frac{\ln C_n^{+}(r)}{\ln(1/r)} \le 3. \tag{3.4}$$
   *If $C_n^+(r_0) = \infty$ for any single $r_0 > 0$, then $C_n^+ \equiv \infty$, the Task fails for that $n$, and Milestone 3 holds.*
4. *(Young–Hölder $L^q$ interpolation.)* *For every $q \in [1, 2]$ and $0 < r < L/2$,*
   $$\mathcal{C}[\varrho](r) \le \left(\frac{3 L^3}{4\pi r^3}\right)^{\frac{2-q}{q}} \|\varrho\|_{L^q(\mu)}^2. \tag{3.5}$$
   *The $r$-scaling $r^{-3(2-q)/q}$ is optimal, and the constant is optimal up to a factor at most $\frac{32}{15}$: a single ball of radius $r$ carrying all mass $L^3$ gives exactly $\mathcal{C} = \frac{15}{32}\cdot\frac{3L^3}{4\pi r^3}$ (two independent uniform points of a ball of radius $r$ are closer than $r$ with probability $\frac{15}{32}$), which is $\frac{15}{32}$ times the right side of (3.5) for every $q$, so that ball does not attain (3.5). Equality in (3.5) holds at $q = 1$ (a ball of radius $r/2$ carrying all mass) and at $q = 2$ ($\varrho \equiv 1$). Optimality of the constant for $1 < q < 2$ is not claimed. The inequality recovers the trivial bound $\frac{3L^3}{4\pi r^3}$ at $q = 1$, yields the $L$-independent bound $\mathcal{C}[\varrho](r) \le \|\varrho\|_{L^2(\mu)}^2$ at $q = 2$, and cannot be made $L$-independent for any $q < 2$ (falsified by a sparse gas of clumps of density $\Lambda$ and volume fraction $\Lambda^{-1}$, where $\mathcal{C} \asymp \Lambda$ while $\|\varrho\|_{L^q(\mu)}^2 = \Lambda^{2(q-1)/q} \ll \Lambda$).*

*Proof.*
(1) By the triangle inequality, $(\mathbf{1}_{B_{r/2}} * \mathbf{1}_{B_{r/2}})(w) = |B_{r/2}(0) \cap B_{r/2}(w)|$ vanishes for $|w| \ge r$ and is at most $|B_{r/2}|$ for $|w| < r$. Hence
$$\chi_{B_r}(w) = \frac{1}{|B_r|}\mathbf{1}_{B_r}(w) \ge \frac{|B_{r/2}|}{|B_r|}\left(\chi_{B_{r/2}} * \chi_{B_{r/2}}\right)(w) = \frac{1}{8}\left(\chi_{B_{r/2}} * \chi_{B_{r/2}}\right)(w) \tag{3.6}$$
pointwise on $\mathbb{T}_L$. Integrating against $\varrho(x)\varrho(y) \ge 0$ and using symmetry of $\chi_{B_{r/2}}$ and Jensen's inequality gives
$$\mathcal{C}[\varrho](r) \ge \frac{1}{8}\int_{\mathbb{T}_L} (\varrho * \chi_{B_{r/2}})(z)^2\,d\mu(z) \ge \frac{1}{8}\left(\int_{\mathbb{T}_L} (\varrho * \chi_{B_{r/2}})(z)\,d\mu(z)\right)^2 = \frac{1}{8}.$$
For $\varrho_{\mathrm{slab}}$ on $\mathbb{T}_1$, the 1D marginal of $\chi_{B_r}$ is $K_r(z) = \frac{3}{4r^3}(r^2 - z^2)\mathbf{1}_{|z|<r}$ and the autocorrelation is the period-$1/2$ triangle wave $A(z) = 2 - 8z$ on $[0, 1/4]$, $A(z) = 8z - 2$ on $[1/4, 1/2]$. Integrating $2\int_0^r K_r(z) A(z)\,dz$ in exact rational arithmetic gives (3.2) (checked in `verify_certificate.py`, Check P4).

(2) Monotonicity of $r^3\mathcal{C}[\varrho](r)$ is immediate from $\varrho \ge 0$, yielding $\mathcal{C}[\varrho](2r) \ge \frac{1}{8}\mathcal{C}[\varrho](r)$. For the upper bound, observe that whenever $|u| < r/2$, the ball $B_{r/4}(u/2)$ lies inside $B_{r/2}(0) \cap B_{r/2}(u)$ (by the triangle inequality, $|v - u/2| < r/4 \implies |v| < r/2$ and $|v - u| < r/2$). Hence
$$\mathbf{1}_{B_{r/2}}(u) \le \frac{1}{|B_{r/4}|}(\mathbf{1}_{B_{r/2}} * \mathbf{1}_{B_{r/2}})(u) = 8|B_{r/2}|(\chi_{B_{r/2}} * \chi_{B_{r/2}})(u).$$
Now let $\{z_1, \dots, z_M\}$ be centers of balls of radius $1/2$ covering $B_2(0) \subset \mathbb{R}^3$. Specifically, on the lattice $s\mathbb{Z}^3$, every point in the cube centered at $z_j$ of side $s$ lies within squared distance $3(s/2)^2$ of $z_j$: for $s = 1/2$, $3(1/4)^2 = \frac{3}{16} < \frac{1}{4}$ and exactly $M = 461$ cubes intersect $B_2(0)$; for $s = 5/9$, $3(5/18)^2 = \frac{25}{108} < \frac{1}{4}$ and $M = 365$ cubes intersect $B_2(0)$ (`verify_certificate.py`, Check P5). Scaling by $r$, $\mathbf{1}_{B_{2r}}(x - y) \le \sum_{j=1}^M \mathbf{1}_{B_{r/2}}(x - y - r z_j)$. Integrating against $\varrho(x)\varrho(y)$, applying Cauchy–Schwarz in $L^2(\mathbb{T}_L, \mu)$ to each shifted term $\int (\varrho*\chi_{B_{r/2}})(u)(\varrho*\chi_{B_{r/2}})(u - r z_j)\,d\mu(u) \le \int (\varrho*\chi_{B_{r/2}})^2\,d\mu$, and using $|B_{2r}| = 64|B_{r/2}|$ and (3.6):
$$\mathcal{C}[\varrho](2r) \le M\cdot \frac{8|B_{r/2}|}{|B_{2r}|}\int_{\mathbb{T}_L} (\varrho*\chi_{B_{r/2}})^2\,d\mu = \frac{M}{8}\int_{\mathbb{T}_L} (\varrho*\chi_{B_{r/2}})^2\,d\mu \le M\,\mathcal{C}[\varrho](r).$$
Taking expectations and then the four ordered $\limsup$ or $\liminf$ limits preserves (3.3).

(3) Iterating (3.3) links any two radii $r_1, r_2 > 0$ by finite positive constants, proving the all-or-nothing dichotomy for both $C_n^+$ and $C_n^-$. When $C_n^+(1) < \infty$, for $0 < r < 1$ we have $\frac{1}{8} \le C_n^-(r) \le C_n^+(r) \le r^{-3} C_n^+(1)$, which immediately implies (3.4).

(4) Write $\tilde{\chi}_{B_r} := L^3\chi_{B_r}$ so $\varrho * \chi_{B_r} = \varrho *_\mu \tilde{\chi}_{B_r}$. By Hölder and Young's convolution inequality on $(\mathbb{T}_L, \mu)$ with $1/q' = 1 - 1/q$ and $1/s = 1 + 1/q' - 1/q = 2 - 2/q \in [0, 1]$,
$$\mathcal{C}[\varrho](r) \le \|\varrho\|_{L^q(\mu)}\|\varrho *_\mu \tilde{\chi}_{B_r}\|_{L^{q'}(\mu)} \le \|\tilde{\chi}_{B_r}\|_{L^s(\mu)}\|\varrho\|_{L^q(\mu)}^2 = \left(\frac{L^3}{|B_r|}\right)^{1 - 1/s}\|\varrho\|_{L^q(\mu)}^2,$$
and $1 - 1/s = (2-q)/q$, giving (3.5). For a single ball $\varrho = V\mathbf{1}_{B_r}$, $V = L^3/|B_r|$, we have $\|\varrho\|_{L^q(\mu)}^2 = V^{2(q-1)/q}$, so the right side of (3.5) equals $V$, while $\mathcal{C}[\varrho](r) = V\,\mathbb{P}(|X - Y| < r)$ for independent uniform $X, Y \in B_r$. With the lens volume $|B_1 \cap (B_1 + w)| = \frac{\pi}{12}(4+w)(2-w)^2 = \frac{\pi}{12}(16 - 12w + w^3)$ for $0 \le w \le 2$,
$$\mathbb{P}(|X - Y| < s r) = \frac{1}{|B_1|^2}\int_0^s 4\pi w^2\,|B_1 \cap (B_1 + w)|\,dw = \frac{3}{16}\int_0^s (16w^2 - 12w^3 + w^5)\,dw = s^3 - \frac{9}{16}s^4 + \frac{1}{32}s^6,$$
which equals $\frac{15}{32}$ at $s = 1$ (and $1$ at $s = 2$). For a ball of radius $r/2$ carrying all mass, every pair is closer than $r$, so $\mathcal{C} = V$ equals the right side of (3.5) at $q = 1$; for $\varrho \equiv 1$, $\mathcal{C} = 1 = \|\varrho\|_{L^2(\mu)}^2$. These and the sparse-clump counterexample for $q < 2$ are checked in Checks P6, N5 and N14. $\square$

---

## 4. Theorem 3: Layzer–Irvine Energy Identities, Conditional Self-Similar Virial Ratio, and Optimal Kinetic $L^{5/3}$ Bound

Define the comoving kinetic and potential energy densities per unit volume of a classical solution $(f, \Phi)$ of (1.1) on $\mathbb{T}_L \times \mathbb{R}^3$:
$$K(t) := \frac{1}{2a^2 L^3}\int_{\mathbb{T}_L\times\mathbb{R}^3} |p|^2 f(t,x,p)\,dp\,dx \ge 0, \qquad W(t) := \frac{1}{2L^3}\int_{\mathbb{T}_L}(\varrho(t,x) - 1)\Phi(t,x)\,dx. \tag{4.1}$$

**Theorem 3.** *For every classical solution of (1.1) on $\mathbb{T}_L \times \mathbb{R}^3$:*
1. *(Layzer–Irvine equation (classical; [DMW97] eq. (4), citing Peebles 1980) and dual Lyapunov functionals.)* *$W(t) = -\frac{3a}{4L^3}\int_{\mathbb{T}_L}|\nabla_x\Phi|^2\,dx \le 0$, and*
   $$\frac{d}{dt}(K + W) + H(2K + W) = 0 \iff \frac{d}{da}\bigl(a(K + W)\bigr) = -K \le 0, \qquad \frac{d}{da}\bigl(a^2(K + W)\bigr) = a W \le 0. \tag{4.2}$$
2. *(Self-similar virial ratio, conditional on power-law energies; known: [DMW97] eq. (5), crediting Peebles 1980.)* *Under the Theorem 1 scaling $a \mapsto s a$, $\lambda = s^{2/(3+n)}$, both $K$ and $W$ scale as $s^{\beta_E}$ with $\beta_E := \frac{1-n}{3+n}$. Any self-similar power-law energy trajectory $K(a) = K_0 a^{\beta_E}$, $W(a) = W_0 a^{\beta_E}$ satisfying (4.2) has the exact rational virial ratio*
   $$\frac{2 K_0}{|W_0|} = \frac{2(1 + \beta_E)}{2 + \beta_E} = \frac{8}{7 + n}, \qquad K_0 + W_0 = -\frac{3 + n}{7 + n}|W_0| < 0 \quad (\forall n > -3). \tag{4.3}$$
   *In linear theory ($\beta_{\mathrm{lin}} = 1$), $\frac{2K_{\mathrm{lin}}}{|W_{\mathrm{lin}}|} = \frac{4}{3}$ and $K_{\mathrm{lin}} + W_{\mathrm{lin}} = -\frac{1}{3}|W_{\mathrm{lin}}| < 0$; at $n = 1$ ($\beta_E = 0$), $\frac{2K_0}{|W_0|} = 1$ (classical virial equilibrium).* *This item is conditional: it assumes that $K$ and $W$ are finite and follow exact power laws $K_0 a^{\beta_E}$, $W_0 a^{\beta_E}$. That is not proved here for the limit system for any $n$ (at finite regularization $K$ and $W$ are finite but are not power laws), so (4.3) is not an unconditional statement for every $n > -3$. Equation (4.3) is $K_0 = \frac{4}{7+n}|W_0|$, eq. (5) of [DMW97], who credit Peebles (1980, eq. [74.6]) and Davis & Peebles (1983, eq. [33]); [DMW97] also note the linear-theory value $K/|W| = \frac{2}{3}$. We include the short derivation for completeness.*
3. *(Optimal Liouville–kinetic $L^{5/3}$ interpolation and an upper bound on $\mathcal{C}$.)* *Liouville conservation $\|f(t)\|_{L^\infty} = \|f(t_i)\|_{L^\infty} = \sigma^{-3}\|g\|_{L^\infty}\|\varrho_i\|_{L^\infty}$ yields the pointwise and global bounds*
   $$\varrho(t, x)^{5/3} \le \frac{5}{3}\left(\frac{4\pi}{3}\|f(t_i)\|_{L^\infty}\right)^{2/3}\int_{\mathbb{R}^3} |p|^2 f(t,x,p)\,dp,$$
   $$\|\varrho(t)\|_{L^{5/3}(\mu)}^5 \le \frac{16000\,\pi^2}{243}\, a^6 \|f(t_i)\|_{L^\infty}^2 K(t)^3. \tag{4.4}$$
   *The pointwise constant is optimal: with $A = \frac{4\pi}{3}\|f(t_i)\|_{L^\infty}$ and $B = \int |p|^2 f\,dp$ the bound reads $\varrho^5 \le \frac{125}{27}A^2 B^3$, with equality if and only if $f(t, x, \cdot) = \|f(t_i)\|_{L^\infty}\mathbf{1}_{|p|<P}$ a.e. for some $P$. (The constant $\frac{3125}{108} = \frac{25}{4}\cdot\frac{125}{27}$ of Revision 1 is valid but not optimal, and the global constant $\frac{100000\pi^2}{243}$ improves to $\frac{16000\pi^2}{243}$.) Combined with Theorem 2 (3.5) at $q = 5/3$, at any fixed $(L, \ell, a_i, \sigma)$ with $\sigma > 0$,*
   $$\mathcal{C}[\varrho(t, \cdot)](r) \le \left(\frac{3 L^3}{4\pi r^3}\right)^{1/5} \|\varrho(t)\|_{L^{5/3}(\mu)}^2 = O(r^{-3/5}) \quad (r \to 0). \tag{4.5}$$
   *This is an upper bound only; it does not give $\mathcal{C} \propto r^{-3/5}$. In fact, at fixed $\sigma > 0$ (and fixed $L, \ell, a_i$) the density of each realization is bounded, $\|\varrho(t)\|_{L^\infty} \le \frac{4\pi}{3}\|f(t_i)\|_{L^\infty}P(t)^3 < \infty$, where $P(t)$ bounds the momentum support [RR94], so $\mathcal{C}[\varrho(t, \cdot)](r) \le \|\varrho(t)\|_{L^\infty}$ for every $r$ and the realization-wise exponent is $0$ for every $n > -3$. Hence (4.5) is not sharp at fixed $\sigma$, and $n = -\frac{5}{2}$ (where $\gamma_{\mathrm{sc}}(n) = \frac{3}{5}$) is not a physical threshold; the Revision 1 claim that (4.5) forbids the stable-clustering slope exactly for $n \in (-\frac{5}{2}, 0]$ is withdrawn. This is consistent with the remark in #7208 that at fixed cutoff the limit $r \to 0$ sees only features set by the cutoff.*

*Proof.*
(1) Substituting $\varrho - 1 = \frac{3a}{2}\Delta_x\Phi$ and integrating by parts on $\mathbb{T}_L$ gives $W = -\frac{3a}{4L^3}\int|\nabla_x\Phi|^2\,dx \le 0$. Differentiating $K$ using (1.1) and integrating by parts in $x$ and $p$ gives
$$\frac{dK}{dt} = -2HK - \frac{1}{a^2 L^3}\int_{\mathbb{T}_L} j\cdot\nabla_x\Phi\,dx, \qquad j(t, x) := \int_{\mathbb{R}^3} p\,f(t, x, p)\,dp.$$
Since $\Phi = \frac{2}{3a}\Delta_x^{-1}(\varrho - 1)$ is symmetric in $L^2(\mathbb{T}_L)$ and $\partial_t\varrho = -a^{-2}\nabla_x\cdot j$,
$$\frac{dW}{dt} = -HW + \frac{1}{L^3}\int_{\mathbb{T}_L}(\partial_t\varrho)\Phi\,dx = -HW + \frac{1}{a^2 L^3}\int_{\mathbb{T}_L} j\cdot\nabla_x\Phi\,dx.$$
Summing cancels the force-work term identically, yielding $\frac{d}{dt}(K+W) + H(2K+W) = 0$. Since $\frac{d}{dt} = \dot{a}\frac{d}{da}$ and $aH = \dot{a}$, $\frac{d}{da}(a(K+W)) = (K+W) - (2K+W) = -K \le 0$, and $\frac{d}{da}(a^2(K+W)) = a(K+W) - aK = aW \le 0$.

(2) Under (2.1), $K$ scales as $(s^{1/2}\lambda)^2/s^2 = s^{-1}\lambda^2 = s^{(1-n)/(3+n)}$ and $W$ scales identically via $\Phi' = (\lambda^2/s)\tilde{\Phi}$. Plugging $K = K_0 a^{\beta_E}, W = W_0 a^{\beta_E}$ into $\frac{d}{da}(a(K+W)) = -K$ gives $(1+\beta_E)(K_0 + W_0) = -K_0$, i.e., $(2+\beta_E)K_0 = (1+\beta_E)|W_0|$, yielding (4.3).

(3) Since $\nabla_x\cdot(p/a^2) + \nabla_p\cdot(-\nabla_x\Phi) = 0$, $\|f(t)\|_{L^\infty} = \|f(t_i)\|_{L^\infty} =: F$. Fix $(t, x)$, write $\varrho = \varrho(t, x)$, $B = \int |p|^2 f\,dp$, $A = \frac{4\pi}{3}F$, choose $P$ with $A P^3 = \varrho$ and let $f_* = F\,\mathbf{1}_{|p|<P}$. Then $\int (f - f_*)\,dp = 0$ and $(|p|^2 - P^2)(f - f_*) \ge 0$ pointwise (for $|p| < P$, $f - f_* \le 0$ because $f \le F$; for $|p| \ge P$, $f - f_* = f \ge 0$). Hence (bathtub principle)
$$B \ge \int |p|^2 f_*\,dp = \frac{4\pi F P^5}{5} = \frac{3}{5}A P^5 = \frac{3}{5}A^{-2/3}\varrho^{5/3},$$
that is $\varrho^{5/3} \le \frac{5}{3}A^{2/3}B$, equivalently $\varrho^5 \le \frac{125}{27}A^2B^3$, with equality if and only if $f = f_*$ a.e. (Checks P9, N7, N13). The cutoff argument of Revision 1 ($\varrho \le A R^3 + B R^{-2}$, optimized at $R^5 = \frac{2B}{3A}$) gives the weaker constant $\frac{3125}{108}$. Integrating $\varrho^{5/3}$ over $(\mathbb{T}_L, \mu)$ with $\int B\,d\mu = 2 a^2 K(t)$ and cubing gives $\|\varrho\|_{L^{5/3}(\mu)}^5 \le \frac{125}{27}A^2(2a^2K)^3 = \frac{16000\pi^2}{243}a^6F^2K^3$, which is (4.4). Combining with (3.5) at $q = 5/3$ gives (4.5). Finally $\mathcal{C}[\varrho](r) = \int \varrho\,(\varrho * \chi_{B_r})\,d\mu \le \|\varrho\|_{L^\infty}\int\varrho\,d\mu = \|\varrho\|_{L^\infty}$, and $\varrho(t, x) = \int_{|p| \le P(t)} f\,dp \le \frac{4\pi}{3}F P(t)^3$ (Checks P16, N9, N15). $\square$

---

## 5. Theorem 4: Exact Comoving Pair-Conservation Law and Necessary-and-Sufficient Infall Criterion

For any classical solution of (1.1) and $0 < r < L/2$, define the angle-averaged shell density and the density-weighted mean radial peculiar pair velocity (recall $v_{\mathrm{pec}} = p/a$):
$$S_n(r, a) := \frac{1}{3r^2}\partial_r\bigl(r^3 C_n(r, a)\bigr) = \mathbb{E}\!\left[\frac{1}{L^3}\int_{\mathbb{T}_L}\frac{1}{4\pi r^2}\int_{|y-x|=r}\varrho(x)\varrho(y)\,dS_y\,dx\right], \tag{5.1}$$
$$v_{12}(r, a) := \frac{1}{S_n(r, a)}\,\mathbb{E}\!\left[\frac{1}{L^3}\int_{\mathbb{T}_L}\frac{1}{4\pi r^2}\int_{|y-x|=r}\frac{\varrho(x)j(y) - \varrho(y)j(x)}{a}\cdot\frac{y-x}{r}\,dS_y\,dx\right], \tag{5.2}$$
and the dimensionless infall ratio $h(r, a) := -\frac{v_{12}(r, a)}{H a r}$ (cf. [J97, MEGJ23]).

**Theorem 4.**
1. *(Exact regularized pair-conservation PDE identity.)* *For every classical solution of (1.1) and every $0 < r < L/2$,*
   $$\frac{\partial}{\partial \ln a}\bigl(r^3 C_n(r, a; L, \ell, a_i, \sigma)\bigr) = h(r, a; L, \ell, a_i, \sigma)\,\frac{\partial}{\partial \ln r}\bigl(r^3 C_n(r, a; L, \ell, a_i, \sigma)\bigr). \tag{5.3}$$
2. *(Exact self-similar reduction and logarithmic Cesàro formula.)* *Let $\alpha := \frac{2}{3+n}$. Suppose $C_n(u) \in [\frac{1}{8}, \infty)$ is locally absolutely continuous on $(0, \infty)$ and satisfies the self-similar reduction of (5.3) with measurable infall ratio $h(u) > -\alpha$ a.e. Then the local logarithmic slope $\gamma_{\mathrm{eff}}(u) := -\frac{d\ln C_n(u)}{d\ln u}$ obeys*
   $$\gamma_{\mathrm{eff}}(u) = \frac{3(3+n)\,h(u)}{2 + (3+n)\,h(u)}, \qquad h(u) = \frac{2\,\gamma_{\mathrm{eff}}(u)}{(3+n)(3 - \gamma_{\mathrm{eff}}(u))}, \tag{5.4}$$
   *and for every $0 < r_1 < r_2$,*
   $$\ln\frac{C_n(r_1)}{C_n(r_2)} = \int_{r_1}^{r_2} \frac{3(3+n)\,h(u)}{2 + (3+n)\,h(u)}\,\frac{du}{u}. \tag{5.5}$$
3. *(Exact rational dictionary and monotonicity sandwich.)* *The map $h \mapsto \gamma(n, h) := \frac{3(3+n)h}{2+(3+n)h}$ is strictly increasing and strictly concave on $(-\alpha, \infty)$, with:*
   - *$h = 1 \iff \gamma = \frac{3(3+n)}{5+n}$ (Davis–Peebles stable clustering, i.e. $\Delta_{\mathrm{NL}}^2 \propto (\Delta_{\mathrm{L}}^2)^{3/2}$; PC-90863 Task);*
   - *$h = \frac{2}{3} \iff \gamma = \frac{3(3+n)}{6+n}$ ($\Delta_{\mathrm{NL}}^2 \propto \Delta_{\mathrm{L}}^2$, the nonlinear asymptote preferred by Smith et al. [S03, Sec. 7, conclusion (3)]; discussed under Milestone 1 of #7208);*
   - *$h = 0 \iff \gamma = 0$ (Ginat et al. [GNEKBS25] universal $k^{-3}$ law, Milestone 3 negation);*
   - *$h \to \infty \iff \gamma \to 3$ (point-mass ceiling).*
   *More generally, the exponent $\gamma = \frac{3\beta(n+3)}{3 + \beta(n+3)}$ that [S03, eq. (43)] associates with $\Delta_{\mathrm{NL}}^2 \propto (\Delta_{\mathrm{L}}^2)^{\beta}$ equals $\frac{3(3+n)h}{2+(3+n)h}$ exactly when $\beta = \frac{3}{2}h$ (Check P17; Revision 1 attached the power $\frac{3}{2}$ to $h = \frac{2}{3}$, which was wrong, Check N16).*
   *If $-\alpha < h_- \le h(u) \le h_+$ a.e. on $(0, r_0)$, then*
   $$\frac{3(3+n)h_-}{2+(3+n)h_-} \le \liminf_{r\to 0}\frac{\ln C_n(r)}{\ln(1/r)} \le \limsup_{r\to 0}\frac{\ln C_n(r)}{\ln(1/r)} \le \frac{3(3+n)h_+}{2+(3+n)h_+}. \tag{5.6}$$
   *Moreover, by strict concavity (Jensen), oscillatory infall $h(u)$ with logarithmic average $1$ yields a strictly smaller exponent $\gamma < \gamma_{\mathrm{sc}}(n)$.*

*Credit.* The pair-conservation equation is classical (e.g. eq. (9) of [M18], with $h = -v/(\dot{a}x)$). For constant $h$, the relation $\gamma = \frac{hd(n+d)}{h(n+d)+2}$ is derived in [M18], eq. (3.5) (eq. (13) of arXiv v1), without assuming stable clustering, in the regime $1 + \bar{\xi} \approx \bar{\xi}$; our (5.4) is its $d = 3$ case for a variable $h(u)$, with $C_n = 1 + \bar{\xi}$ exactly. Added here: the identity (5.3) at finite regularization derived directly from (1.1) for the $C_n$ of the problem, the Cesàro formula (5.5), the sandwich (5.6) and the correspondence $\beta = \frac{3}{2}h$.

*Proof.*
(1) Differentiating $r^3 C_n(r, a) = \frac{3}{4\pi}\mathbb{E}[L^{-3}\int_{\mathbb{T}_L}\int_{|y-x|<r}\varrho(t,x)\varrho(t,y)\,dy\,dx]$ in $t$ (justified by Rein–Rendall $C^1$ regularity and compact momentum support), substituting $\partial_t\varrho = -a^{-2}\nabla\cdot j$, and integrating by parts on $|y - x| < r$ gives
$$\partial_t\bigl(r^3 C_n\bigr) = -\frac{3}{4\pi a^2}\mathbb{E}\!\left[\frac{1}{L^3}\int_{\mathbb{T}_L}\int_{|y-x|=r}\bigl(\varrho(x)j(y) - \varrho(y)j(x)\bigr)\cdot\frac{y-x}{r}\,dS_y\,dx\right] = -\frac{3 r^2}{a} S_n v_{12}.$$
Using $3r^2 S_n = \partial_r(r^3 C_n) = r^{-1}\partial_{\ln r}(r^3 C_n)$ and $\partial_t = H\partial_{\ln a}$ yields (5.3).

(2) Substituting $C_n(r, a) = C_n(u)$ with $u = r a^{-\alpha}$ into (5.3), $\partial_{\ln a}\ln(r^3 C_n) = 3\alpha - \alpha\frac{d\ln(u^3 C_n)}{d\ln u}$ and $\partial_{\ln r}\ln(r^3 C_n) = \frac{d\ln(u^3 C_n)}{d\ln u}$. Equating gives $3\alpha = (\alpha + h(u))(3 - \gamma_{\mathrm{eff}}(u))$, which rearranges to (5.4) and integrates to (5.5).

(3) Direct differentiation gives $\partial_h\gamma = \frac{6(3+n)}{(2+(3+n)h)^2} > 0$ and $\partial_h^2\gamma = -\frac{12(3+n)^2}{(2+(3+n)h)^3} < 0$ on $h > -\alpha$. Substituting $h = 1, \frac{2}{3}, 0$ gives the exact dictionary, and integrating (5.5) gives (5.6) and the strict Jensen deficit (Check P12). Finally $\frac{3\beta(n+3)}{3+\beta(n+3)} = \frac{3(3+n)h}{2+(3+n)h}$ iff $\beta(2 + (3+n)h) = h(3 + \beta(3+n))$ iff $2\beta = 3h$. $\square$

---

## 6. Theorem 5: Singularity-Spectrum Classification, Linear-Theory Crossover, and Fixed-Cutoff / Ginat-Map Obstructions

**Theorem 5.**
1. *(Fold-caustic obstruction.)* *For the 1D fold-caustic density $\varrho_{\mathrm{fold}}(x) = \frac{1}{2}x^{-1/2}$ on $(0, 1]$ (and identically for a planar fold sheet $\frac{1}{2}x_1^{-1/2}$ on $(0, 1]^3$),*
   $$\lim_{r\to 0}\frac{C_{\mathrm{fold}}^{(1)}(r)}{\ln(1/r)} = \frac{1}{4}, \qquad \lim_{r\to 0}\frac{\ln C_{\mathrm{fold}}(r)}{\ln(1/r)} = 0. \tag{6.1}$$
2. *(3D power-law cusp trichotomy.)* *For $\varrho_\alpha(x) = \frac{3-\alpha}{3}|x|^{-\alpha}$ on $B_1(0) \subset \mathbb{R}^3$ ($\alpha \in (0, 3)$, unit mean density on $B_1(0)$):*
   - *$\alpha \in (0, \frac{3}{2})$: $\varrho_\alpha \in L^2(B_1)$ and $C_\alpha(r) \le \frac{(3-\alpha)^2}{3(3-2\alpha)} = O(1)$ (exponent $0$);*
   - *$\alpha = \frac{3}{2}$ (prompt cusp): $C_{3/2}(r) = \frac{3}{4}\ln(1/r) + O(1)$ (exponent $0$);*
   - *$\alpha \in (\frac{3}{2}, 3)$: $\lim_{r\to 0}\frac{\ln C_\alpha(r)}{\ln(1/r)} = 2\alpha - 3 \in (0, 3)$.*
   *Matching $2\alpha - 3 = \gamma_{\mathrm{sc}}(n)$ selects the critical cusp slope $\alpha_{\mathrm{sc}}(n) = \frac{3(4+n)}{5+n} \in (\frac{3}{2}, \frac{12}{5}]$, with $\alpha_{\mathrm{sc}}(-2) = 2$ (singular isothermal sphere) and $\lim_{n\to -3^+}\alpha_{\mathrm{sc}}(n) = \frac{3}{2}$.*
3. *(Linear-theory crossover and Ginat et al. contraction map.)* *In linear theory ($\varrho_{\mathrm{lin}}(1, x) = 1 + \delta_1$), $\gamma_{\mathrm{lin}}(n) = 3 + n$ for $-3 < n \le 0$, and*
   $$\gamma_{\mathrm{sc}}(n) - \gamma_{\mathrm{lin}}(n) = -\frac{(3+n)(2+n)}{5+n}, \tag{6.2}$$
   *which is strictly positive for $-3 < n < -2$, zero at $n = -2$, and strictly negative for $-2 < n \le 0$. Meanwhile, the collapse map $T(n) := -\frac{15+n}{4}$ of [GNEKBS25, App. B] is a strict contraction ($T'(n) = -\frac{1}{4}$) with unique fixed point $n^* = -3$ and maps every $n > -3$ to $T(n) < -3$ (UV-convergent variance, real-space clustering exponent $0$).*

*Credit.* The problem statement (#7208, remark "The order of limits is essential") already notes that folds and $r^{-3/2}$ cusps give only logarithmic growth of $C_n$ (exponent $0$), and describes the collapse map $k^n \mapsto k^{-(15+n)/4}$ of [GNEKBS25, App. B]. Added here: the explicit coefficients $\frac{1}{4}$ and $\frac{3}{4}$, the cusp trichotomy, $\alpha_{\mathrm{sc}}(n)$ and the elementary properties of $T$.

*Proof.*
(1) For $x \in (r, 1-r)$, $\frac{1}{2r}\int_{x-r}^{x+r}\frac{1}{2}y^{-1/2}\,dy = \frac{1}{\sqrt{x+r}+\sqrt{x-r}}$. For any $\varepsilon > 0$ and $x \ge r/\varepsilon$, $\frac{1}{2\sqrt{x}}(1 - O(\varepsilon)) \le \frac{1}{\sqrt{x+r}+\sqrt{x-r}} \le \frac{1}{2\sqrt{x}}(1 + O(\varepsilon))$. Multiplying by $\frac{1}{2}x^{-1/2}$ and integrating over $[r/\varepsilon, 1-r]$ gives $\frac{1}{4}\ln(1/r) + O_\varepsilon(1)$, while the boundary intervals $[0, r/\varepsilon]$ and $[1-r, 1]$ contribute $O_\varepsilon(1)$, proving (6.1).

(2) For $\alpha < 3/2$, $\|\varrho_\alpha\|_{L^2(\mu)}^2 = \frac{3}{4\pi}\int_{B_1}\frac{(3-\alpha)^2}{9}|x|^{-2\alpha}\,dx = \frac{(3-\alpha)^2}{3(3-2\alpha)} < \infty$ and Theorem 2 (3.5) at $q=2$ gives $C_\alpha(r) \le \|\varrho_\alpha\|_{L^2(\mu)}^2$. For $\alpha = 3/2$, on $r/\varepsilon \le |x| \le 1-r$ every $y \in B_r(x)$ satisfies $(1-\varepsilon)|x| \le |y| \le (1+\varepsilon)|x|$, so the ball average equals $(1+O(\varepsilon))\varrho_{3/2}(x)$ and $\frac{3}{4\pi}\int_{r/\varepsilon \le |x| \le 1-r}\frac{1}{4}|x|^{-3}\,dx = \frac{3}{4}\ln(1/r) + O_\varepsilon(1)$, while $|x| \le r/\varepsilon$ contributes $O_\varepsilon(1)$. For $\alpha \in (3/2, 3)$, on $2r \le |x| \le 1-r$ the ball average lies between $(2/3)^\alpha \varrho_\alpha(x)$ and $2^\alpha \varrho_\alpha(x)$, giving $\Theta(r^{-(2\alpha-3)})$, while $|x| \le 2r$ also contributes $O(r^{-(2\alpha-3)})$. Solving $2\alpha - 3 = \frac{3(3+n)}{5+n}$ yields $\alpha_{\mathrm{sc}}(n) = \frac{3(4+n)}{5+n}$.

(3) Direct rational algebra (Check P14). $\square$

---

## 7. Theorem 6: Exact Conditional Reduction of PC-90863

**Theorem 6 (Conditional Reduction).** *Fix $n \in (-3, 0]$.*
1. *(Blowup branch, as noted in #7208.)* *If $C_n^+(r_0) = \infty$ for any $r_0 > 0$, then $C_n^+(r) = \infty$ for all $r > 0$; the PC-90863 Task is disproved for this $n$, and Milestone 3 holds.*
2. *(Conditional finite-limit reduction.)* *Assume $C_n^+(r) = C_n^-(r) =: C_n(r) \in [\frac{1}{8}, \infty)$ is locally absolutely continuous on $(0, \infty)$ and satisfies the self-similar pair-conservation law (5.4)–(5.5) with measurable $h_n(u) > -\frac{2}{3+n}$. Then:*
   - *The **PC-90863 Task** holds at $n$ if and only if*
     $$\lim_{r\to 0}\frac{1}{\ln(1/r)}\int_r^1 \frac{3(3+n)\,h_n(u)}{2 + (3+n)\,h_n(u)}\,\frac{du}{u} = \frac{3(3+n)}{5+n}; \tag{7.1}$$
     *in particular, it holds if $\lim_{u\to 0} h_n(u) = 1$, and fails if $\limsup_{u\to 0} h_n(u) < 1$ or $\liminf_{u\to 0} h_n(u) > 1$.*
   - ***Milestone 3** holds at $n$ if and only if $\limsup_{r\to 0}\frac{1}{\ln(1/r)}\int_r^1 \frac{3(3+n)h_n(u)}{2+(3+n)h_n(u)}\frac{du}{u} > 0$ (in particular, whenever $\liminf_{u\to 0} h_n(u) > 0$).*
   - ***Milestone 2 (Memory)** holds whenever there exist $n_1, n_2 \in (-3, 0]$ with $(3+n_1)\limsup_{u\to 0} h_{n_1}(u) < (3+n_2)\liminf_{u\to 0} h_{n_2}(u)$. Conversely, Milestone 3 does NOT imply Milestone 2: $h_n(u) \equiv \frac{c}{3+n}$ ($c > 0$) produces the strictly positive $n$-independent exponent $\gamma = \frac{3c}{2+c} \in (0, 3)$ (Check N12).*

*Proof.* Immediate from Theorems 1, 2, and 4 and the strict monotonicity of $X \mapsto \frac{3X}{2+X}$ for $X = (3+n)h > -2$. $\square$

---

## 8. References (Directly Inspected Primary Sources)

- **[RR94]** G. Rein, A. D. Rendall, *Global existence of classical solutions to the Vlasov–Poisson system in a three-dimensional, cosmological setting*, Arch. Rational Mech. Anal. **126**, 183–201 (1994), `arXiv:gr-qc/9306021`.
- **[P7208]** Physics Commons problem PC-90863, OpenRSI-Foundation/physics-commons issue #7208 (problem statement; read in full via the GitHub API).
- **[DMW97]** M. Davis, A. Miller, S. D. M. White, *A galaxy-weighted measure of the relative peculiar velocity dispersion*, `arXiv:astro-ph/9705224` (eqs. (4) and (5) checked in the arXiv text).
- **[M18]** D. Munshi, *The stable clustering ansatz, consistency relations and gravity dual of large-scale structure*, JCAP 02 (2018) 051, `arXiv:1707.01835` (arXiv v1 opened; its eqs. (9)–(13) form Section 3, so eq. (13) of v1 is eq. (3.5) in the journal's section numbering).
- **[J97]** B. Jain, *Does gravitational clustering stabilize on small scales?*, MNRAS **287**, 687–698 (1997), `arXiv:astro-ph/9605192`.
- **[MF00]** C.-P. Ma, J. N. Fry, *What does it take to stabilize gravitational clustering?*, ApJ **538**, L107–L111 (2000), `arXiv:astro-ph/0005233`.
- **[S03]** R. E. Smith et al., *Stable clustering, the halo model and non-linear cosmological power spectra*, MNRAS **341**, 1311–1332 (2003), `arXiv:astro-ph/0207664`.
- **[W09]** L. M. Widrow et al., *Power spectrum for the small-scale Universe*, MNRAS **397**, 1275–1285 (2009), `arXiv:0901.4576`.
- **[BJS13]** D. Benhaiem, M. Joyce, F. Sicard, *Exponents of non-linear clustering in scale-free one-dimensional cosmological simulations*, MNRAS **429**, 3423–3432 (2013), `arXiv:1211.6642`.
- **[BJM14]** D. Benhaiem, M. Joyce, B. Marcos, *Self-similarity and stable clustering in a family of scale-free cosmologies*, MNRAS **443**, 2126–2153 (2014), `arXiv:1309.2753`.
- **[BJSL17]** D. Benhaiem, M. Joyce, F. Sylos Labini, *Stable clustering and the resolution of dissipationless cosmological N-body simulations*, MNRAS **470**, 4099–4111 (2017), `arXiv:1609.04580`.
- **[MEGJ22]** S. Maleubre, D. Eisenstein, L. H. Garrison, M. Joyce, *Accuracy of power spectra in dissipationless cosmological simulations*, MNRAS **512**, 1829–1842 (2022), `arXiv:2109.04397`.
- **[KB22]** S. Konrad, M. Bartelmann, *On the asymptotic behaviour of cosmic density-fluctuation power spectra*, MNRAS **515**, 2578–2590 (2022), `arXiv:2110.07427`.
- **[MEGJ23]** S. Maleubre, D. J. Eisenstein, L. H. Garrison, M. Joyce, *Constraining accuracy of the pairwise velocities in N-body simulations using scale-free models*, MNRAS **525**, 1039–1052 (2023), `arXiv:2211.07607`.
- **[GNEKBS25]** Y. B. Ginat, M. L. Nastac, R. J. Ewart, S. Konrad, M. Bartelmann, A. A. Schekochihin, *Gravitational turbulence: The small-scale limit of the cold-dark-matter power spectrum*, Phys. Rev. D **112**, 063501 (2025), `arXiv:2501.01524`.
