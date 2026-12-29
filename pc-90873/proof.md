# Rigorous Structural, Linearized-Obstruction, Exact-Witness, and Baire-Topology Theorems for Smooth Nested Magnetic Surfaces (`PC-90873`, Issue `#7236`)

**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Status:** Partial progress, revised after review (revision 2; 5 self-contained theorems, proofs written in full and certified by exact rational arithmetic in `verify_certificate.py`). The **Main Task** (whether $\mathcal{E}$ is meagre in $\mathcal{D}$), **Milestone 1** (meagreness of $\mathcal{E}(P_0, \iota_0)$ for every fixed $(P_0, \iota_0)$), and **Milestone 2** (non-interior of $\mathcal{E}$ at axisymmetric equilibria without smooth/Lipschitz branch assumptions) remain **OPEN**.

---

## 0. Exact Model Setup and Conventions (`PC-90873`)

We follow the exact definitions of Physics Commons `PC-90873` (Issue `#7236`):

- **Space of domains $\mathcal{D}$:** Fix $T_0 := \overline{\mathbb{D}^2} \times \mathbb{S}^1$ ($\mathbb{S}^1 = \mathbb{R}/2\pi\mathbb{Z}$), embedded as the round unknotted solid torus $\{((2+y_1)\cos\varphi, (2+y_1)\sin\varphi, y_2) : (y_1, y_2) \in \overline{\mathbb{D}^2},\; \varphi \in \mathbb{S}^1\} \subset \mathbb{R}^3$. Let $\mathcal{D}$ be the set of $C^\infty$ closed solid tori $\Omega = \Phi(T_0) \subset \mathbb{R}^3$ isotopic to the standard inclusion, equipped with the $C^\infty$ Fréchet manifold topology via normal graphs $\Sigma_h = \{x + h(x) n_0(x) : x \in \Sigma_0 = \partial\Omega_0\}$ ($h \in C^\infty(\Sigma_0)$ in a small $C^1$-open neighborhood of $0$).
- **Static ideal MHD equilibrium:** On $\Omega \in \mathcal{D}$, $(B, p) \in C^\infty(\Omega, \mathbb{R}^3) \times C^\infty(\Omega, \mathbb{R})$ solves
  $$(\nabla \times B) \times B = \nabla p, \qquad \nabla \cdot B = 0 \quad \text{in } \Omega, \qquad B \cdot n = 0 \quad \text{on } \partial\Omega.$$
  Write $J := \nabla \times B$.
- **Admissible class $\mathcal{A}(\Omega)$:** $(B, p) \in \mathcal{A}(\Omega)$ iff:
  1. $|B(x)| > 0$ for every $x \in \Omega$.
  2. There is a $C^\infty$ diffeomorphism $\Psi : T_0 \to \Omega$ with $\psi := |y|^2 \circ \Psi^{-1} \in C^\infty(\Omega, [0,1])$ and $p = P \circ \psi$ for some $P \in C^\infty([0,1], \mathbb{R})$, so $\gamma := \psi^{-1}(0) \subset \operatorname{int}\Omega$ is a single smooth closed magnetic axis with positive-definite transverse Hessian of $\psi$, $\psi^{-1}(1) = \partial\Omega$, $\nabla\psi \neq 0$ on $\Omega\setminus\gamma$, and $T_c := \psi^{-1}(c)$ ($c \in (0,1]$) are smooth nested $2$-tori.
  3. $P'(c) < 0$ for every $c \in (0,1)$.
  4. On each $T_c$ ($c \in (0,1]$), oriented as $\partial\{\psi \le c\}$ with positively oriented homology basis $([\mu], [\lambda])$ ($[\mu]\cdot[\lambda] = +1$, $\mu$ bounding a disk in $\Omega$, $\lambda$ null-homologous in $\mathbb{R}^3 \setminus \operatorname{int}\Omega$), let $\omega_c := (i_X dV)|_{T_c}$ for any $X$ with $X(\psi) = 1$, and $\alpha_c := (i_B \omega_c)|_{T_c}$. The rotational transform
     $$\iota(c) := \left[\int_\lambda \alpha_c : -\int_\mu \alpha_c\right] \in \mathbb{RP}^1 = \mathbb{R} \cup \{\infty\}$$
     is smooth on $(0,1]$ and **non-constant on every non-empty open subinterval of $(0,1)$**.
- **Accommodating domains:** $\mathcal{E} := \{\Omega \in \mathcal{D} : \mathcal{A}(\Omega) \neq \emptyset\}$. For a fixed pair $(P_0, \iota_0)$ with $P_0(1) = 0$, $P_0' < 0$ on $(0,1)$, and $\iota_0$ sheared on $(0,1)$, $\mathcal{E}(P_0, \iota_0)$ is the set of $\Omega \in \mathcal{D}$ admitting $(B, p) \in \mathcal{A}(\Omega)$ with $p - p|_{\partial\Omega} = P_0 \circ \psi$ and $\iota \equiv \iota_0$.

### Scope and Attribution
Classical components of MHD equilibrium geometry (Arnold's structure theorem for steady Euler/MHD flows, Kruskal–Kulsrud / Hamada flux–current identities, Boozer coordinates, Newcomb–Suydam cylindrical stability equations, Solov'ev Grad–Shafranov solutions, and the Shafranov virial identity) are standard in plasma physics and mathematical hydrodynamics; we cite prior works [1]–[16] from the `PC-90873` statement wherever relevant. What is proved here is a **self-contained, 100% rigorous synthesis and sharpening directly in the exact `PC-90873` framework**, including:
- Exact global Boozer Pfirsch–Schlüter Fourier obstruction and Cauchy–Schwarz dual closed-orbit length bound directly from Conditions (1)–(4) of $\mathcal{A}(\Omega)$ (Theorem 1),
- A **unified, analyticity-free $C^2$ Liouville–energy vanishing proof** for the cylindrical Newcomb–Suydam equation covering **both Suydam-stable ($0 < D_S \le 1/4$) and Suydam-unstable ($D_S > 1/4$) regimes simultaneously**, proving infinite-codimension nowhere-density of admissible linearized boundary perturbations (Theorem 2),
- A complete exact closed-form analysis of a 5-parameter real-analytic axisymmetric Solov'ev witness family in $\mathcal{A}(\Omega)$ with **exact global shear trichotomy** $a_1 a_2 R_0^6 \gtreqless 4 F_0^2$ and pure-rational certification (Theorem 3),
- Complete proof of the Fréchet-topology analyticity ($\mathbf{\Sigma}^1_1$) / Baire-property dichotomy and $C^3$-bounded slice compactness with persistence of rational-surface Hamada and Boozer obstructions (Theorem 4),
- Exact Shafranov virial lower bounds and quantitative sharpness proofs (including Diophantine Hurwitz–Fibonacci solvability bounds) for Conditions (3) and (4) (Theorem 5).

---

## 1. Theorem 1: Exact Flux-Surface Cohomology, Arnold–Hamada Identities, Dual Closed-Orbit Constancy, and Dense Boozer Pfirsch–Schlüter Obstructions

**Theorem 1.** *Let $\Omega \in \mathcal{D}$ and $(B, p) \in \mathcal{A}(\Omega)$ with $J = \nabla \times B$. Then for every $c \in (0, 1)$:*

1. *(Commuting area-preserving structure.)* $B \cdot \nabla\psi = 0$, $J \cdot \nabla\psi = 0$, $[B, J] = 0$, and on $T_c$ the area $2$-form $\omega_c = (i_X dV)|_{T_c}$ satisfies the exact constant-value identity
   $$\omega_c(B, J) = -P'(c) > 0.$$
   Hence $B$ and $J$ are everywhere linearly independent, commuting, $\omega_c$-preserving vector fields spanning $T(T_c)$.
2. *(Exact flux–current period determinant identity.)* Define the closed $1$-forms $\alpha_c := (i_B \omega_c)|_{T_c}$ and $\beta_c := (i_J \omega_c)|_{T_c}$, with period derivatives $\Phi'(c) := -\int_\mu \alpha_c$, $\chi'(c) := \int_\lambda \alpha_c$, $I_t'(c) := -\int_\mu \beta_c$, and $I_p'(c) := \int_\lambda \beta_c$. Let $V(c) := \operatorname{Vol}(\{\psi \le c\})$. Then
   $$-P'(c)\, V'(c) = \int_{T_c} \alpha_c \wedge \beta_c = \chi'(c)\, I_t'(c) - \Phi'(c)\, I_p'(c) > 0.$$
3. *(Dual closed-orbit constancy & Cauchy–Schwarz length bound.)* On every rational surface $T_c$ with $\iota(c) = n/m \in \mathbb{Q}$ ($\gcd(m, n) = 1$, $m \ge 1$, assuming $\Phi'(c) \neq 0$), every field line $\gamma$ of $B$ on $T_c$ is periodic and **both** the Hamada return time $\oint_\gamma \frac{d\ell}{|B|}$ and the covariant circulation $\oint_\gamma |B|\, d\ell = \oint_\gamma B^\flat$ are constant across all closed field lines $\gamma \subset T_c$. Consequently, every closed field line $\gamma \subset T_c$ satisfies
   $$L(\gamma)^2 := \left(\oint_\gamma d\ell\right)^2 \le \left(\oint_\gamma |B|\, d\ell\right)\left(\oint_\gamma \frac{d\ell}{|B|}\right) = \operatorname{const}(c),$$
   with equality if and only if $|B|$ is constant along $\gamma$.
4. *(Exact Boozer energy identity & Pfirsch–Schlüter Fourier obstruction.)* On every interior surface $T_c$ ($c \in (0, 1)$) with $\Phi'(c) \neq 0$, there exist global smooth Boozer angles $(\theta_B, \zeta_B) \in (\mathbb{R}/2\pi\mathbb{Z})^2$ with homology basis $([\mu], [\lambda])$ in which
   $$B = \frac{\Phi'(c)}{2\pi}\,\nabla\psi \times \big(\nabla\theta_B - \iota(c)\nabla\zeta_B\big) = G(c)\nabla\zeta_B + I(c)\nabla\theta_B + K(\psi,\theta_B,\zeta_B)\nabla\psi,$$
   with Jacobian $\mathcal{J}_B = \frac{(\Phi'(c)/2\pi)(G(c) + \iota(c)I(c))}{|B|^2}$ and exact Boozer energy identity
   $$\int_{T_c} |B|^2\,\omega_c = 2\pi\,\Phi'(c)\,\big(G(c) + \iota(c)I(c)\big) > 0.$$
   Writing $\sigma := \frac{J \cdot B}{|B|^2} \in C^\infty(\Omega)$, its Boozer Fourier coefficients $\hat{\sigma}_{m,-n}(c) := \frac{1}{4\pi^2}\int_{\mathbb{T}^2} \sigma\, e^{-i(m\theta_B - n\zeta_B)}\, d\theta_B\, d\zeta_B$ satisfy the **exact algebraic identity** for every $(m, n) \in \mathbb{Z}^2$:
   $$\frac{\Phi'(c)}{2\pi}\big(m\iota(c) - n\big)\,\hat{\sigma}_{m,-n}(c) = -P'(c)\,\big(m G(c) + n I(c)\big)\,\widehat{(1/|B|^2)}_{m,-n}(c).$$
   In particular, on **every rational surface** $T_{c_*}$ with $m\iota(c_*) = n$ ($m \neq 0$), we have $m G(c_*) + n I(c_*) = m(G(c_*) + \iota(c_*) I(c_*)) \neq 0$ and $P'(c_*) < 0$, forcing the exact vanishing
   $$\widehat{(1/|B|^2)}_{m,-n}(c_*) = 0.$$
   By Condition (4) of $\mathcal{A}(\Omega)$, the set $Q_{\rm rat} := \{c \in (0, 1) : \iota(c) \in \mathbb{Q}\}$ is **dense in $(0, 1)$**, giving a dense countable infinity of exact non-local Boozer-harmonic obstructions. Moreover, if a candidate field has $\widehat{(1/|B|^2)}_{m,-n}(c_*) \neq 0$ at $m\iota(c_*) = n$, then any smooth solution of $B \cdot \nabla\sigma = -\nabla \cdot J_\perp$ away from $c_*$ obeys the quantitative small-divisor blow-up $\|\sigma\|_{L^2(\mathbb{T}^2)}(c) \ge |\hat{\sigma}_{m,-n}(c)| \sim \frac{C}{|m\iota(c) - n|} \to \infty$ as $c \to c_*$.

### Proof of Theorem 1

**(1)** From $J \times B = \nabla p = P'(\psi)\nabla\psi$, taking inner products with $B$ and $J$ yields $P'(\psi)(B \cdot \nabla\psi) = 0$ and $P'(\psi)(J \cdot \nabla\psi) = 0$. Since $P'(c) < 0$ on $(0, 1)$, both $B$ and $J$ are tangent to $T_c$ for all $c \in (0, 1)$ (and by continuity on $T_1 = \partial\Omega$). Since $\nabla \cdot B = 0$ and $\nabla \cdot J = \nabla \cdot (\nabla \times B) = 0$, the standard vector calculus identity $\nabla \times (J \times B) = J(\nabla\cdot B) - B(\nabla\cdot J) + (B\cdot\nabla)J - (J\cdot\nabla)B = [B, J]$ gives
$$[B, J] = \nabla \times (\nabla p) = 0.$$
For any vector field $X$ with $X(\psi) = 1$,
$$\omega_c(B, J) = dV(X, B, J) = X \cdot (B \times J) = X \cdot (-\nabla p) = -P'(c)\, X(\psi) = -P'(c) > 0.$$
Because $\mathcal{L}_B dV = (\nabla\cdot B) dV = 0$ and $B(\psi) = 0$, we have $\mathcal{L}_B \omega_c = 0$ on $T_c$, and identically $\mathcal{L}_J \omega_c = 0$.

**(2)** Since $d_{T_c}\alpha_c = 0$ (Remark (i) of `PC-90873`) and likewise $d_{T_c}\beta_c = 0$ (from $\nabla\cdot J = 0$ and $J\cdot\nabla\psi = 0$), both $\alpha_c$ and $\beta_c$ are closed $1$-forms on $T_c$. Evaluating $\alpha_c \wedge \beta_c$ on the basis $(B, J)$ of $T(T_c)$:
$$(\alpha_c \wedge \beta_c)(B, J) = \alpha_c(B)\beta_c(J) - \alpha_c(J)\beta_c(B) = 0 - \omega_c(B, J)\,\omega_c(J, B) = \big(\omega_c(B, J)\big)^2 = (-P'(c))^2 = -P'(c)\,\omega_c(B, J).$$
Since $\omega_c$ is a non-vanishing $2$-form on $T_c$, $\alpha_c \wedge \beta_c = -P'(c)\,\omega_c$ identically on $T_c$. Integrating over $T_c$ and using the coarea formula $V'(c) = \int_{T_c} \frac{dS}{|\nabla\psi|} = \int_{T_c} \omega_c$ together with the standard cup-product formula on an oriented $2$-torus with $[\mu]\cdot[\lambda] = +1$,
$$\int_{T_c} \alpha_c \wedge \beta_c = \left(\int_\mu \alpha_c\right)\left(\int_\lambda \beta_c\right) - \left(\int_\lambda \alpha_c\right)\left(\int_\mu \beta_c\right) = (-\Phi'(c))\,I_p'(c) - \chi'(c)\,(-I_t'(c)) = \chi'(c) I_t'(c) - \Phi'(c) I_p'(c),$$
yields $-P'(c)\, V'(c) = \chi'(c) I_t'(c) - \Phi'(c) I_p'(c) > 0$.

**(3)** On $T_c$, since $B$ and $J$ are linearly independent commuting vector fields spanning $T(T_c)$, the Liouville–Arnold theorem on the compact $2$-torus $T_c$ yields global action-angle (Hamada) coordinates $(\theta_H, \zeta_H) \in (\mathbb{R}/2\pi\mathbb{Z})^2$ in which both $B$ and $J$ have **constant** components: $B = \omega_1 \partial_{\theta_H} + \omega_2 \partial_{\zeta_H}$ with $\omega_1 / \omega_2 = \iota(c)$. In particular, if $\iota(c) = n/m \in \mathbb{Q}$ ($\gcd(m,n) = 1$, $m \ge 1$), then every orbit $\gamma$ of $B$ closes in the exact **same** parameter time $T_B(c) = 2\pi m / |\omega_2|$. Since $d\ell = |B|\, dt$ along an orbit $\dot{x} = B(x)$ of $B$, the parameter time is precisely the Hamada integral:
$$\oint_\gamma \frac{d\ell}{|B|} = \int_0^{T_B(c)} dt = T_B(c) = \operatorname{const}(c)$$
independent of the choice of closed field line $\gamma \subset T_c$.

Second, let $B^\flat = B \cdot dx$ be the Euclidean metric dual $1$-form of $B$. Its exterior derivative is $d(B^\flat) = i_J dV$. Restricting to $T_c$: since $J$ is tangent to $T_c$, for any two tangent vectors $u, v \in T(T_c)$ the triple $(J, u, v)$ is linearly dependent, so $dV(J, u, v) = 0$. Hence $(d B^\flat)|_{T_c} = 0$: $B^\flat|_{T_c}$ is a closed $1$-form on $T_c$. Therefore its integral around any closed curve $\gamma \subset T_c$ depends only on the homology class $[\gamma] \in H_1(T_c; \mathbb{Z})$. Because all closed field lines $\gamma \subset T_c$ share the same homology class $\pm(m[\lambda] + n[\mu])$, the covariant circulation
$$\oint_\gamma |B|\, d\ell = \oint_\gamma B^\flat = \pm\left(m\int_\lambda B^\flat + n\int_\mu B^\flat\right) = \operatorname{const}(c)$$
is also strictly constant across all closed field lines $\gamma \subset T_c$. Applying Cauchy–Schwarz to $\oint_\gamma d\ell = \oint_\gamma |B|^{1/2} |B|^{-1/2}\, d\ell$ gives
$$L(\gamma)^2 \le \left(\oint_\gamma |B|\, d\ell\right)\left(\oint_\gamma \frac{d\ell}{|B|}\right) = \operatorname{const}(c),$$
with equality iff $|B|^{1/2}$ is a constant multiple of $|B|^{-1/2}$ along $\gamma$, i.e., iff $|B|$ is constant along $\gamma$.

**(4)** Since $B^\flat|_{T_c}$ is closed on $T_c$, it is cohomologous to $G(c)\, d\zeta_H + I(c)\, d\theta_H$ where $G(c) = \frac{1}{2\pi}\int_\lambda B^\flat$ and $I(c) = \frac{1}{2\pi}\int_\mu B^\flat$: there exists a single-valued smooth potential $\phi_B \in C^\infty(\Omega\setminus\gamma)$ such that $B^\flat|_{T_c} = G(c)\, d\zeta_H + I(c)\, d\theta_H + d_{T_c}\phi_B$. Defining Boozer angles $\theta_B := \theta_H + \iota(c)\,\eta$, $\zeta_B := \zeta_H + \eta$ where $\eta(\psi, \theta_H, \zeta_H) := \frac{\phi_B}{G(c) + \iota(c)I(c)}$ preserves the straight-field-line combination $\theta_B - \iota(c)\zeta_B = \theta_H - \iota(c)\zeta_H$ and brings $B$ simultaneously into contravariant and covariant Boozer forms:
$$B = \frac{\Phi'(c)}{2\pi}\,\nabla\psi \times \big(\nabla\theta_B - \iota(c)\nabla\zeta_B\big) = G(c)\nabla\zeta_B + I(c)\nabla\theta_B + K\,\nabla\psi.$$
Note that $G(c) + \iota(c) I(c)$ cannot vanish because taking the inner product of the contravariant and covariant expressions gives
$$|B|^2 = B \cdot B = \frac{\Phi'(c)}{2\pi\,\mathcal{J}_B}\big(G(c) + \iota(c)I(c)\big) \implies \mathcal{J}_B |B|^2 = \frac{\Phi'(c)}{2\pi}\big(G(c) + \iota(c)I(c)\big).$$
Since $|B| > 0$ on $T_c$ and $\omega_c = \mathcal{J}_B\, d\theta_B \wedge d\zeta_B$, integrating over $T_c$ yields the exact Boozer energy identity
$$\int_{T_c} |B|^2\,\omega_c = \int_0^{2\pi}\!\!\int_0^{2\pi} \mathcal{J}_B |B|^2\, d\theta_B\, d\zeta_B = 2\pi\,\Phi'(c)\big(G(c) + \iota(c)I(c)\big) > 0.$$
In particular, both $\Phi'(c) \neq 0$ and $G(c) + \iota(c) I(c) \neq 0$ (they have the same sign).

Finally, decompose $J = \sigma B + J_\perp$ where $\sigma = \frac{J\cdot B}{|B|^2}$ and $J_\perp = \frac{B \times \nabla p}{|B|^2} = P'(c)\frac{B \times \nabla\psi}{|B|^2}$. Using $0 = \nabla \cdot J = B \cdot \nabla\sigma + P'(c)\nabla \cdot\!\left(\frac{B \times \nabla\psi}{|B|^2}\right)$:
- In Boozer coordinates, $B \cdot \nabla\sigma = \frac{\Phi'(c)}{2\pi\,\mathcal{J}_B}\left(\partial_{\zeta_B} + \iota(c)\partial_{\theta_B}\right)\sigma$.
- From the covariant form, $B \times \nabla\psi = \big(G(c)\nabla\zeta_B + I(c)\nabla\theta_B\big) \times \nabla\psi = \frac{1}{\mathcal{J}_B}\big(G(c)\, e_{\theta_B} - I(c)\, e_{\zeta_B}\big)$, where $(e_\psi, e_{\theta_B}, e_{\zeta_B})$ is the coordinate basis dual to $(\nabla\psi, \nabla\theta_B, \nabla\zeta_B)$.
- Hence $\nabla \cdot\!\left(\frac{B \times \nabla\psi}{|B|^2}\right) = \frac{1}{\mathcal{J}_B}\left(G(c)\,\partial_{\theta_B}\!\left(\frac{1}{|B|^2}\right) - I(c)\,\partial_{\zeta_B}\!\left(\frac{1}{|B|^2}\right)\right)$.

Multiplying $\nabla \cdot J = 0$ by $\mathcal{J}_B$ gives the exact PDE on $T_c$:
$$\frac{\Phi'(c)}{2\pi}\big(\partial_{\zeta_B} + \iota(c)\partial_{\theta_B}\big)\sigma = -P'(c)\left(G(c)\,\partial_{\theta_B}\!\left(\frac{1}{|B|^2}\right) - I(c)\,\partial_{\zeta_B}\!\left(\frac{1}{|B|^2}\right)\right).$$
Taking the $(m, -n)$ Fourier mode ($\partial_{\theta_B} \mapsto im$, $\partial_{\zeta_B} \mapsto -in$) and dividing by $i$ gives
$$\frac{\Phi'(c)}{2\pi}\big(m\iota(c) - n\big)\,\hat{\sigma}_{m,-n}(c) = -P'(c)\big(m G(c) + n I(c)\big)\,\widehat{(1/|B|^2)}_{m,-n}(c).$$
At any rational surface $m\iota(c_*) = n$ ($m \neq 0$), the LHS vanishes, while on the RHS $-P'(c_*) > 0$ and $m G(c_*) + n I(c_*) = m(G(c_*) + \iota(c_*)I(c_*)) \neq 0$, forcing $\widehat{(1/|B|^2)}_{m,-n}(c_*) = 0$. Since $\iota$ is continuous and non-constant on every non-empty open subinterval of $(0, 1)$, by the Intermediate Value Theorem $\iota((a, b))$ contains a non-empty open interval of $\mathbb{R}$, hence a rational number, for every $(a, b) \subset (0, 1)$; thus $Q_{\rm rat}$ is dense in $(0, 1)$. $\blacksquare$

---

## 2. Theorem 2: Exact Cylindrical Newcomb–Suydam Rigidity and Infinite-Codimension Nowhere-Dense Linearized Boundary Obstruction (Unified $C^2$ Liouville–Energy Proof)

To illuminate the exact mechanism of **Milestone 2** (non-interior at axisymmetric equilibria), we analyze the linearized ideal MHD equilibrium system in the periodic cylinder $\Omega_a := \{(r, \theta, z) : 0 \le r \le a,\; \theta \in \mathbb{R}/2\pi\mathbb{Z},\; z \in \mathbb{R}/2\pi R_0\mathbb{Z}\}$ (the exact large-aspect-ratio limit of axisymmetric toroidal equilibria).

**Theorem 2.** *Let $(B_0, p_0)$ be a smooth ($C^4$) cylindrical ideal MHD equilibrium on $\Omega_a$ with $B_0(r) = (0, B_\theta(r), B_z(r))$, $B_z(r) \neq 0$, radial force balance $p_0'(r) = -B_z B_z' - B_\theta (r B_\theta)'/r < 0$ on $(0, a)$, and sheared rotational transform $\iota_0(r) := \frac{R_0 B_\theta(r)}{r B_z(r)}$ with $\iota_0'(r) \neq 0$ on $(0, a)$. Let $(B_1, p_1) \in C^2(\Omega_a)$ solve the linearized static ideal MHD equilibrium equations*
$$(\nabla \times B_1) \times B_0 + (\nabla \times B_0) \times B_1 = \nabla p_1, \qquad \nabla \cdot B_1 = 0.$$
*Expand $(B_1, p_1)$ in helical Fourier modes $e^{i(m\theta - n z/R_0)}$ ($k := -n/R_0$), and define the radial flux-surface displacement $\xi_{m,n}(r) := -p_{1,m,n}(r)/p_0'(r)$. Then for every resonant mode $(m, n) \in \mathcal{R} := \{(m, n) \in \mathbb{Z}^2 : m \neq 0,\; n \neq 0,\; \exists r_* \in (0, a),\; \iota_0(r_*) = n/m\}$:*

1. *(Exact resonant radial-field annihilation.)* $b_{r,m,n}(r) = i F_{m,n}(r)\,\xi_{m,n}(r)$, where $F_{m,n}(r) := \frac{m B_\theta(r)}{r} + k B_z(r)$, so $b_{r,m,n}(r_*) = 0$ automatically.
2. *(Exact self-adjoint Newcomb–Suydam ODE.)* On $(0, a)$, $\xi := \xi_{m,n}$ satisfies
   $$\frac{d}{dr}\!\left(f_+(r)\,\frac{d\xi}{dr}\right) - g_+(r)\,\xi(r) = 0, \qquad f_+(r) = \frac{r^3 F_{m,n}(r)^2}{k^2 r^2 + m^2},$$
   with $f_+(r) = f_2(r - r_*)^2(1 + O(r - r_*))$, $f_2 = \frac{r_*^3 F_{m,n}'(r_*)^2}{k^2 r_*^2 + m^2} > 0$, and
   $$g_+(r_*) = \frac{2 k^2 r_*^2 p_0'(r_*)}{k^2 r_*^2 + m^2} < 0, \qquad D_S(r_*) := -\frac{g_+(r_*)}{f_2} = \frac{-2 p_0'(r_*)}{r_* B_z(r_*)^2 \left(\frac{\iota_0'(r_*)}{\iota_0(r_*)}\right)^2} > 0.$$
3. *(Unified $C^2$ vanishing theorem — no analyticity required.)* For **every** $D_S(r_*) > 0$ (covering **both** the Suydam-stable regime $0 < D_S \le \frac{1}{4}$ and the Suydam-unstable regime $D_S > \frac{1}{4}$ simultaneously), the **only** $C^2$ solution $\xi$ on $[0, a]$ is $\xi_{m,n} \equiv 0$; in particular, the normal boundary displacement satisfies $\xi_{m,n}(a) = 0$.
4. *(Infinite-codimension nowhere-dense boundary obstruction.)* Because $\iota_0$ is non-constant on $(0, a)$, $\iota_0((0,a))$ contains infinitely many non-zero rationals, so $\mathcal{R}$ is countably infinite, so the set of normal boundary perturbations $h \in C^\infty(\partial\Omega_a)$ admitting a $C^2$ linearized ideal MHD equilibrium is contained in the closed, infinite-codimension, **nowhere-dense** subspace
   $$\mathcal{H}_{\rm adm} \subseteq \left\{h \in C^\infty(\mathbb{T}^2) : \hat{h}_{m,n} = 0 \;\; \forall (m, n) \in \mathcal{R}\right\}.$$

*Why $n = 0$ is excluded (revision 2).* If $\iota_0(r_*) = 0$ at an interior radius (i.e. $B_\theta(r_*) = 0$), the mode $(m, 0)$ has $k = 0$, so $g_+(r_*) = 0$ and $D_S(r_*) = 0$, and part (3) fails: the rigid sideways shift $B_1 = -\partial_x B_0$, $p_1 = -\partial_x p_0$ solves the linearized equations and has $\xi_{\pm 1, 0} \equiv \frac{1}{2} \neq 0$ (since $p_1 = -p_0'(r)\cos\theta$). An explicit example satisfying all other hypotheses is $B_\theta = r(r - \frac{1}{2})$, $B_z = 1 + r^2$ on $(0, 1)$, where $p_0' = -r(5r^2 - \frac{5}{2}r + \frac{5}{2}) < 0$ and $\iota_0 = R_0(r - \frac{1}{2})/(1 + r^2)$ has $\iota_0' > 0$ and $\iota_0(\frac{1}{2}) = 0$ (verifier T2.7, NC11). The first submitted version allowed $n = 0$ in $\mathcal{R}$, which was incorrect. If $\iota_0$ has no zero on $(0, a)$, no mode with $n = 0$ is resonant and nothing changes.

*Scope note:* Theorem 2 proves the linearized / $C^1$-branch obstruction in the periodic cylinder (and connects to [14] on rigidity near resonant surfaces). Nonlinear **Milestone 2** on toroidal domains without smooth/Lipschitz branch assumptions remains **OPEN**.

### Proof of Theorem 2

**(1)** Taking the inner product of $J_1 \times B_0 + J_0 \times B_1 = \nabla p_1$ with $B_0$ gives $B_0 \cdot (J_0 \times B_1) = B_0 \cdot \nabla p_1$. Using $B_0 \cdot (J_0 \times B_1) = -(J_0 \times B_0) \cdot B_1 = -\nabla p_0 \cdot B_1 = -p_0'(r) b_r$ and $B_0 \cdot \nabla p_1 = i F_{m,n}(r) p_{1,m,n}$, we obtain $i F_{m,n}(r) p_{1,m,n} = -p_0'(r) b_{r,m,n}$, i.e., $b_{r,m,n} = i F_{m,n} \xi_{m,n}$. At $r = r_*$ where $F_{m,n}(r_*) = 0$, $b_{r,m,n}(r_*) = 0$.

**(2)** For a single helical mode $e^{i(m\theta + kz)}$, $\nabla \cdot B_1 = 0$ is $\frac{1}{r}(r b_r)' + \frac{im}{r} b_\theta + i k b_z = 0$, and the $z$-component of force balance is $J_{1,r} B_\theta - J_{0,\theta} b_r = i k p_1$ with $J_{1,r} = \frac{im}{r} b_z - i k b_\theta$ and $J_{0,\theta} = -B_z'$. Solving this non-degenerate $2 \times 2$ linear algebraic system (determinant proportional to $k^2 r^2 + m^2 > 0$) for $(b_\theta, b_z)$ in terms of $(b_r, b_r', p_1)$, substituting $b_r = i F_{m,n}\xi$ and $p_1 = -p_0'\xi$ into the radial force balance $F_r = (J_{1,\theta} B_z - J_{1,z} B_\theta) + (J_{0,\theta} b_z - J_{0,z} b_\theta) - p_1' = 0$, and multiplying by $r$ yields the exact self-adjoint Newcomb equation $(f_+ \xi')' - g_+ \xi = 0$ with $f_+(r) = \frac{r^3 F_{m,n}(r)^2}{k^2 r^2 + m^2}$. Evaluating $g_+(r)$ at $F_{m,n}(r_*) = 0$ (i.e. $k = -m B_\theta(r_*)/(r_* B_z(r_*))$) gives $g_+(r_*) = \frac{2 k^2 r_*^2 p_0'(r_*)}{k^2 r_*^2 + m^2} < 0$. Since $F_{m,n}(r) = B_z(r)(m\iota_0(r)/R_0 + k)$ vanishes at $r_*$, $F_{m,n}'(r_*) = B_z(r_*) m \iota_0'(r_*)/R_0 = -k B_z(r_*)\iota_0'(r_*)/\iota_0(r_*)$, giving $D_S(r_*) = -g_+(r_*)/f_2 = \frac{-2 p_0'(r_*)}{r_* B_z(r_*)^2 (\iota_0'(r_*)/\iota_0(r_*))^2} > 0$.

**(3)** Let $\xi \in C^2([0, a])$ solve $(f_+ \xi')' - g_+ \xi = 0$. Since $f_+(r_*) = f_+'(r_*) = 0$, evaluating the ODE at $r = r_*$ yields $-g_+(r_*)\xi(r_*) = 0$, hence $\xi(r_*) = 0$ (because $g_+(r_*) < 0$). (If $\xi \in C^\infty$, differentiating $k$ times at $r_*$ yields $(k(k+1)f_2 - g_+(r_*))\xi^{(k)}(r_*) = 0$ with $k(k+1)f_2 - g_+(r_*) \ge -g_+(r_*) > 0$, forcing $\xi^{(k)}(r_*) = 0$ for all $k \ge 0$.)

To prove $\xi \equiv 0$ on $[r_*, a]$ for any $\xi \in C^2([0, a])$ **without analyticity**, change variables on $(r_*, r_* + \varepsilon]$ to $x := -\ln(r - r_*) \in [x_0, \infty)$ ($r - r_* = e^{-x}$, $\frac{d}{dr} = -e^x \frac{d}{dx}$). Since $B_0, p_0 \in C^4$, we have $f_+(r) = f_2 e^{-2x}(1 + h_1(x))$ and $g_+(r) = -f_2(D_S + h_2(x))$ where $h_1, h_1', h_1'', h_2 = O(e^{-x})$ as $x \to +\infty$ and $1 + h_1(x) \ge \frac{1}{2}$ on $[x_0, \infty)$. The ODE becomes
$$e^x \frac{d}{dx}\!\left(e^{-x}(1 + h_1(x))\frac{d\xi}{dx}\right) + (D_S + h_2(x))\xi = 0.$$
Apply the exact Liouville transformation $W(x) := e^{-x/2}\sqrt{1 + h_1(x)}\,\xi(r_* + e^{-x})$. Direct differentiation eliminates the $W'$ term identically:
$$W''(x) - \left(\frac{1}{4} - D_S + q(x)\right) W(x) = 0,$$
where $q(x) = \frac{4 D_S h_1(1 + h_1) - 4 h_2(1 + h_1) - 2(1 + h_1)(h_1' - h_1'') - (h_1')^2}{4(1 + h_1)^2} = O(e^{-x})$ as $x \to +\infty$. Now set $Z(x) := e^x W(x) = e^{x/2}\sqrt{1 + h_1(x)}\,\xi(r_* + e^{-x})$. Because $\xi \in C^2([r_*, r_* + \varepsilon])$ and $\xi(r_*) = 0$, $|\xi(r_* + e^{-x})| \le M e^{-x}$ and $|\frac{d}{dx}\xi(r_* + e^{-x})| \le M e^{-x}$, whence
$$|Z(x)| \le C e^{-x/2} \to 0, \qquad |Z'(x)| \le C e^{-x/2} \to 0 \qquad (x \to +\infty).$$
Substituting $W = e^{-x} Z$ yields
$$Z''(x) - 2 Z'(x) + \left(\frac{3}{4} + D_S - q(x)\right) Z(x) = 0.$$
Define the positive-definite energy functional (valid for **all** $D_S > 0$, indeed all $D_S > -3/4$):
$$\mathcal{E}(x) := (Z'(x))^2 + \left(\frac{3}{4} + D_S\right) Z(x)^2 \ge 0.$$
Multiplying the $Z$-ODE by $2 Z'(x)$ gives the exact energy identity
$$\mathcal{E}'(x) = 4 (Z'(x))^2 + 2 q(x) Z(x) Z'(x) \ge -C_2 e^{-x} \mathcal{E}(x) \qquad \forall x \ge x_0,$$
where $C_2 := \sup_{x \ge x_0} \frac{e^x |q(x)|}{\sqrt{3/4 + D_S}} < \infty$. Therefore
$$\frac{d}{dx}\!\left(\exp\!\left(-C_2 e^{-x}\right) \mathcal{E}(x)\right) = \exp\!\left(-C_2 e^{-x}\right)\big(\mathcal{E}'(x) + C_2 e^{-x}\mathcal{E}(x)\big) \ge 0 \qquad \forall x \ge x_0.$$
Hence $\exp(-C_2 e^{-x})\mathcal{E}(x) \ge 0$ is non-decreasing on $[x_0, \infty)$ while tending to $0$ as $x \to +\infty$. Consequently $\mathcal{E}(x) \equiv 0$ on $[x_0, \infty)$, so $\xi \equiv 0$ on $[r_*, r_* + \varepsilon]$. Because $f_+(r) > 0$ is smooth and non-degenerate on $(r_*, a]$, standard ODE uniqueness propagates $\xi \equiv 0$ to all of $[r_*, a]$ (and the identical argument on $[r_* - \varepsilon, r_*]$ gives $\xi \equiv 0$ on $[0, a]$).

**(4)** Since $\iota_0'(r) \neq 0$ on $(0, a)$, $\iota_0((0, a))$ is a non-empty open interval, containing infinitely many non-zero rationals $n/m$ ($\gcd(m, n) = 1$, $m \ge 1$, $n \neq 0$), each giving a mode in $\mathcal{R}$ (for these $k \neq 0$, so $g_+(r_*) < 0$ and part (3) applies). For each $(m, n) \in \mathcal{R}$, the linear functional $h \mapsto \hat{h}_{m,n}$ is continuous and non-zero on $C^\infty(\mathbb{T}^2)$, so $\bigcap_{(m,n)\in\mathcal{R}} \ker(\hat{\cdot}_{m,n})$ is a closed proper (infinite-codimension) subspace of $C^\infty(\mathbb{T}^2)$, hence nowhere dense. $\blacksquare$

---

## 3. Theorem 3: Explicit Real-Analytic Axisymmetric Solov'ev Witness Family in $\mathcal{A}(\Omega)$ with Exact Shear Trichotomy

**Theorem 3.** *Let $(R_0, a_1, a_2, F_0, \delta) \in \mathbb{R}_{>0}^5$ satisfy $0 < \delta < \min\!\left(\frac{a_1 R_0^4}{8},\; \frac{F_0^2}{2 a_2 R_0^2}\right)$. In cylindrical coordinates $(R, \varphi, Z)$ on $\mathbb{R}^3$, define*
$$\Psi(R, Z) := \frac{a_1}{8}(R^2 - R_0^2)^2 + \frac{a_2}{2} R_0^2 Z^2, \qquad p := p_0 - a_1 \Psi, \qquad F(\Psi) := \sqrt{F_0^2 - 2 a_2 R_0^2 \Psi},$$
$$B := \nabla\Psi \times \nabla\varphi + F(\Psi)\nabla\varphi, \qquad \Omega_\delta := \{\Psi \le \delta\}.$$
*Then:*
1. $\Omega_\delta \in \mathcal{D}$ is a smooth unknotted closed solid torus with $R_{\min}^2 = R_0^2 - \sqrt{8\delta/a_1} > 0$, magnetic axis $\gamma = \{(R_0\cos\varphi, R_0\sin\varphi, 0)\}$, and positive-definite transverse Hessian $\operatorname{Hess}\Psi(R_0, 0) = \operatorname{diag}(a_1 R_0^2, a_2 R_0^2) \succ 0$.
2. $(B, p)$ is an exact real-analytic static ideal MHD equilibrium on $\Omega_\delta$ with $|B|^2 \ge \frac{F_0^2 - 2 a_2 R_0^2 \delta}{R_0^2 + \sqrt{8\delta/a_1}} > 0$ everywhere and $P'(c) = -a_1 \delta < 0$ (in normalized label $\psi = \Psi/\delta$).
3. The enclosed volume is **exactly linear** in $c = \Psi$: $V(c) = \frac{4\pi^2 c}{R_0\sqrt{a_1 a_2}}$ ($V'(c) = \frac{4\pi^2}{R_0\sqrt{a_1 a_2}}$).
4. The rotational transform satisfies the **exact closed-form algebraic law**
   $$\iota(c)^2 = \frac{a_1 a_2 R_0^2\left(R_0^4 - \frac{8c}{a_1}\right)}{F_0^2 - 2 a_2 R_0^2 c}, \qquad \frac{d(\iota^2)}{dc} = \frac{2 a_2 R_0^2\left(a_1 a_2 R_0^6 - 4 F_0^2\right)}{\left(F_0^2 - 2 a_2 R_0^2 c\right)^2}.$$
   Consequently, $(B, p) \in \mathcal{A}(\Omega_\delta)$ **if and only if** $a_1 a_2 R_0^6 \neq 4 F_0^2$:
   - **Negative shear** ($\iota'(c) < 0$ everywhere on $[0, \delta]$) $\iff a_1 a_2 R_0^6 < 4 F_0^2$,
   - **Positive shear** ($\iota'(c) > 0$ everywhere on $[0, \delta]$) $\iff a_1 a_2 R_0^6 > 4 F_0^2$,
   - **Zero shear** ($\iota(c) \equiv 2$ identically on $[0, \delta]$) $\iff a_1 a_2 R_0^6 = 4 F_0^2$.
5. *(Exact pure-rational benchmark.)* At $(R_0, a_1, a_2, F_0, \delta) = (2, 1, 4, \frac{29}{2}, \frac{7}{8})$, we have $a_1 a_2 R_0^6 - 4 F_0^2 = -585 < 0$, $R_{\min}^2 > 1$, $|B|^2 > \frac{729}{28} > 26$, $\iota(0) = \frac{32}{29}$, $\iota(\frac{7}{8}) = \frac{8}{9}$, and the exact $\iota = 1$ rational surface occurs at $c_* = \frac{61}{128} \in (0, \frac{7}{8})$.

### Proof of Theorem 3

**(1)–(2)** Setting $u := R^2 - R_0^2$, the level set $\Psi \le \delta$ is the exact ellipse $\frac{a_1}{8}u^2 + \frac{a_2}{2}R_0^2 Z^2 \le \delta$ in the $(u, Z)$ half-plane, with $|u| \le \sqrt{8\delta/a_1} < R_0^2$, so $R = \sqrt{R_0^2 + u} \ge \sqrt{R_0^2 - \sqrt{8\delta/a_1}} > 0$ everywhere on $\Omega_\delta$. Thus $(y_1, y_2, \varphi) \mapsto (\sqrt{R_0^2 + \sqrt{8\delta/a_1}\,y_1}\cos\varphi, \sqrt{R_0^2 + \sqrt{8\delta/a_1}\,y_1}\sin\varphi, \sqrt{2\delta/(a_2 R_0^2)}\,y_2)$ is a real-analytic diffeomorphism $T_0 \to \Omega_\delta$ isotopic to the standard unknotted inclusion, with $\Psi = \delta |y|^2$. Since $\Delta^*\Psi := R\partial_R(R^{-1}\partial_R\Psi) + \partial_Z^2\Psi = a_1 R^2 + a_2 R_0^2 = -R^2 p'(\Psi) - F(\Psi) F'(\Psi)$, $(B, p)$ solves $(\nabla \times B) \times B = \nabla p$ and $\nabla \cdot B = 0$ identically, with $B \cdot \nabla\Psi = 0$ (hence $B \cdot n = 0$ on $\partial\Omega_\delta$). Everywhere on $\Omega_\delta$, $|B|^2 = \frac{|\nabla\Psi|^2 + F(\Psi)^2}{R^2} \ge \frac{F(\delta)^2}{R_{\max}^2} > 0$.

**(3)–(4)** In coordinates $(c, t, \varphi)$ defined by $u = \sqrt{8c/a_1}\cos t$, $Z = \sqrt{2c/(a_2 R_0^2)}\sin t$, we have $dV = R\, dR \wedge d\varphi \wedge dZ = \frac{1}{2}\, du \wedge d\varphi \wedge dZ = \frac{1}{R_0\sqrt{a_1 a_2}}\, dc \wedge d\varphi \wedge dt$. Hence $V(c) = \frac{4\pi^2 c}{R_0\sqrt{a_1 a_2}}$. The field components are $B^c = 0$, $B^\varphi = \frac{F(c)}{R^2}$, and $B^t = \frac{B_Z}{\partial Z/\partial t} = R_0\sqrt{a_1 a_2}$ (constant). Thus $\alpha_c = \frac{F(c)}{R_0\sqrt{a_1 a_2}(R_0^2 + \sqrt{8c/a_1}\cos t)}\, dt - d\varphi$. Using the elementary Poisson integral $\frac{1}{2\pi}\int_0^{2\pi} \frac{dt}{A + B\cos t} = \frac{1}{\sqrt{A^2 - B^2}}$ ($A > |B|$) with $A = R_0^2$ and $B = \sqrt{8c/a_1}$ yields $\Phi'(c) = \frac{2\pi F(c)}{R_0\sqrt{a_1 a_2}\sqrt{R_0^4 - 8c/a_1}}$ and $\chi'(c) = 2\pi$ (up to orientation sign), giving the exact formula for $\iota(c)^2 = (\chi'/\Phi')^2$ and its derivative $\frac{d(\iota^2)}{dc}$. Since $a_2, R_0 > 0$, $\frac{d(\iota^2)}{dc}$ has constant sign on $[0, \delta]$ determined solely by $a_1 a_2 R_0^6 - 4 F_0^2$. Note that when $a_1 a_2 R_0^6 = 4 F_0^2$, $\iota(c)^2 = \frac{4 F_0^2 (1 - 8c/(a_1 R_0^4))}{F_0^2(1 - 8c/(a_1 R_0^4))} \equiv 4$, so $\iota(c) \equiv 2$ identically! Substituting $(2, 1, 4, \frac{29}{2}, \frac{7}{8})$ gives (5) (certified in `verify_certificate.py`, Checks `T3.1–T3.6`). $\blacksquare$

---

## 4. Theorem 4: Exact Fréchet-Topology Analyticity ($\mathbf{\Sigma}^1_1$), Baire-Property Dichotomy, and $C^3$-Bounded Slice Compactness & Hamada Persistence

**Theorem 4.** *Let $\mathcal{D}$ carry its $C^\infty$ Fréchet manifold topology.*
1. *(Analyticity and Baire-property dichotomy.)* In every normal-graph chart $W \subset C^\infty(\Sigma_0)$, both $\mathcal{E} \cap W$ and $\mathcal{E}(P_0, \iota_0) \cap W$ are continuous projections of explicit $G_\delta$ subsets of the Polish Fréchet product $\mathcal{P}_W := W \times C^\infty(T_0, \mathbb{R}^3) \times C^\infty(T_0, \mathbb{R}^3) \times C^\infty([0, 1], \mathbb{R})$. Hence both $\mathcal{E}$ and every $\mathcal{E}(P_0, \iota_0)$ are analytic ($\mathbf{\Sigma}^1_1$) in each chart and have the **property of Baire** in $\mathcal{D}$ (by the Lusin–Sierpiński theorem): each is either **meagre in $\mathcal{D}$** or **comeagre in some non-empty open subset of $\mathcal{D}$**.
2. *(Countable $C^3$-bounded slice decomposition & $C^2$-precompactness.)* For integers $M \ge 2$, $j \ge 3$ and rationals $0 < r < s < 1$, let $\mathcal{E}_{M, j, r, s} \subset \mathcal{E}$ be the set of domains $\Omega \in \mathcal{D}$ admitting a witness $(\Psi, \tilde{B}, P)$ ($\tilde{B} = B \circ \Psi$) satisfying
   $$\|\Psi\|_{C^3(T_0)} + \|\Psi^{-1}\|_{C^3(\Omega)} + \|\tilde{B}\|_{C^3(T_0)} + \|P\|_{C^3([0,1])} \le M, \qquad \min_{T_0} |\tilde{B}| \ge \frac{1}{M},$$
   $$\max_{c \in [1/j, 1 - 1/j]} P'(c) \le -\frac{1}{M}, \qquad |\iota(r) - \iota(s)|_{\mathbb{RP}^1} \ge \frac{1}{M}.$$
   Then $\mathcal{E} = \bigcup_{M=2}^\infty \bigcup_{j=3}^\infty \bigcup_{r < s \in \mathbb{Q} \cap (0,1)} \mathcal{E}_{M, j, r, s}$ is a countable union, and for every sequence $\Omega_i \in \mathcal{E}_{M, j, r, s}$ converging to $\Omega \in \mathcal{D}$ in the $C^\infty$ topology, the witness sequence $(\Psi_i, \tilde{B}_i, P_i)$ has a subsequence converging in $C^2$ to a $C^2$ nested-torus ideal MHD equilibrium $(B, p)$ on $\Omega$ with $|B| \ge 1/M$, $P' \le -1/M$ on $[1/j, 1-1/j]$, and $|\iota(r) - \iota(s)|_{\mathbb{RP}^1} \ge 1/M$.
3. *(Persistence of rational-surface Hamada & Boozer obstructions under $C^2$ slice limits.)* For every limit $(B, p)$ obtained in (2) and every rational surface $T_{c_*}$ of $(B, p)$ with $c_* \in (1/j, 1 - 1/j)$ and $\iota(c_*) = n/m \in \mathbb{Q}$ ($\gcd(m, n) = 1$, $m \ge 1$), both the Hamada return time $\oint_\gamma \frac{d\ell}{|B|}$ and the covariant circulation $\oint_\gamma |B|\, d\ell$ remain strictly constant across all closed field lines $\gamma \subset T_{c_*}$, and the Boozer harmonic vanishes: $\widehat{(1/|B|^2)}_{m,-n}(c_*) = 0$.

   *(Revision 2.)* The first submitted version used the single integer $M$ also for the pressure interval, $\max_{[1/M, 1-1/M]} P' \le -1/M$. That family misses equilibria whose $P'$ vanishes to second order at an endpoint: for $P(c) = (1-c)^3$ the $C^3$ bound forces $M \ge 6$, while $P'(1 - 1/M) = -3/M^2 > -1/M$ for every $M > 3$. With the separate index $j$, $P = (1-c)^3$ lies in a slice with $j = 4$, $M = 6$ as far as the pressure conditions are concerned (verifier T4.3, NC12). Persistence in (3) is proved for rational surfaces with $c_* \in (1/j, 1 - 1/j)$ of limits of the slice $\mathcal{E}_{M, j, r, s}$, not for every interior rational surface of each limit.

### Proof of Theorem 4

**(1)** In a normal-graph chart $W \subset C^\infty(\Sigma_0)$, encode a candidate equilibrium by $(h, \Psi, \tilde{B}, P) \in \mathcal{P}_W$ where $\tilde{B} = B \circ \Psi$ and $\Omega_h$ is the solid torus bounded by $\Sigma_h$. Each condition defining $\mathcal{A}(\Omega_h)$ is open, closed, or $G_\delta$ in the Polish Fréchet space $\mathcal{P}_W$:
- $\Psi : T_0 \to \mathbb{R}^3$ is a smooth embedding with $\Psi(\partial T_0) = \Sigma_h$ and $\Psi(T_0) = \Omega_h$: immersivity ($\det D\Psi \neq 0$) and injectivity on compact $T_0$ are $C^1$-open; $\Psi(\partial T_0) \subset \Sigma_h$ and $\Psi(T_0) \subset \Omega_h$ are $C^0$-closed; isotopy class is $C^1$-open-and-closed.
- The MHD PDEs $(\nabla \times B)\times B = \nabla(P \circ \psi)$, $\nabla \cdot B = 0$ on $\Omega_h$ and $B \cdot n = 0$ on $\Sigma_h$ are $C^1$-closed (continuous in $(h, \Psi, \tilde{B}, P)$).
- $\min_{T_0} |\tilde{B}| > 0$ is $C^0$-open.
- $P'(c) < 0$ on $(0, 1)$ is the countable intersection $\bigcap_{m=2}^\infty \{P : \max_{[1/m, 1-1/m]} P' < 0\}$, hence $G_\delta$.
- Non-constancy of $\iota$ on every non-empty open subinterval of $(0, 1)$ is equivalent (by continuity of $\iota$) to $\bigcap_{r < s \in \mathbb{Q} \cap (0,1)} \bigcup_{q_1, q_2 \in \mathbb{Q} \cap (r, s)} \{\iota(q_1) \neq \iota(q_2)\}$, a countable intersection of open sets (since $(h, \Psi, \tilde{B}) \mapsto \iota(q) \in \mathbb{RP}^1$ is continuous in $C^1$), hence $G_\delta$.
- For $\mathcal{E}(P_0, \iota_0)$, the additional constraints $P - P(1) = P_0$ and $\iota \equiv \iota_0$ on $\mathbb{Q} \cap (0, 1]$ are closed.

Thus the witness set is $G_\delta$ in the Polish space $\mathcal{P}_W$ (hence Polish), and its projection onto $W$ is analytic ($\mathbf{\Sigma}^1_1$). By the Lusin–Sierpiński theorem, every analytic subset of a Polish space has the property of Baire; because $\mathcal{D}$ is second-countable and locally Polish, both $\mathcal{E}$ and $\mathcal{E}(P_0, \iota_0)$ have the property of Baire in $\mathcal{D}$, yielding the exact meagre vs. locally comeagre dichotomy.

**(2)** Any $(B, p) \in \mathcal{A}(\Omega)$ is smooth on compact $\Omega$ with $|B| > 0$, $P' < 0$ on $(0,1)$, and non-constant $\iota$, so it belongs to $\mathcal{E}_{M, j, r, s}$ for some integers $M \ge 2$, $j \ge 3$ and rationals $r < s$: fix any $j \ge 3$; since $P'$ is continuous and negative on the compact interval $[1/j, 1 - 1/j]$, $\max_{[1/j, 1-1/j]} P' = -\delta_j < 0$, and it suffices to take $M \ge 1/\delta_j$ together with the $C^3$, $|\tilde B|$ and shear bounds. By Arzelà–Ascoli, bounded subsets of $C^3(T_0)$ are precompact in $C^2(T_0)$, so every sequence in $\mathcal{E}_{M, j, r, s}$ with $\Omega_j \to \Omega$ in $C^\infty$ has a $C^2$-convergent subsequence $(\Psi_j, \tilde{B}_j, P_j) \to (\Psi, \tilde{B}, P)$. Since the PDEs, boundary tangency, lower bounds $|B| \ge 1/M$, $P' \le -1/M$ on $[1/j, 1-1/j]$, and the continuous map $\iota \in \mathbb{RP}^1$ pass to the $C^2$ limit, $(B, p)$ is a $C^2$ nested-torus ideal MHD equilibrium on $\Omega$.

**(3)** Every step in the proof of Theorem 1 uses at most two derivatives of $(B, p, \Psi)$ (specifically, $B, J = \nabla\times B \in C^1$, $[B, J] = 0$ in $C^0$, $\omega_c(B, J) = -P'(c) > 0$, and $d(B^\flat)|_{T_c} = 0$). Therefore Theorem 1(3)–(4) holds verbatim for the $C^2$ limit $(B, p)$ on every rational surface $T_{c_*}$ of the limit with $c_* \in (1/j, 1-1/j)$, where $\omega_{c_*} = -P'(c_*) \ge 1/M > 0$. $\blacksquare$

---

## 5. Theorem 5: Exact Shafranov Virial Identity, Quantitative $|B|^2$ Lower Bounds, and Sharpness of Conditions (3) and (4)

**Theorem 5.**
1. *(Exact Shafranov virial identity & boundary $|B|^2$ lower bound.)* For every $\Omega \in \mathcal{D}$, every $(B, p) \in \mathcal{A}(\Omega)$, and every $c \in (0, 1]$, let $\Omega_c := \{\psi \le c\}$. Then
   $$\int_{\Omega_c} \left(3\big(p - P(c)\big) + \frac{1}{2}|B|^2\right) dV = \frac{1}{2}\int_{T_c} |B|^2 (x \cdot n)\, dS.$$
   In particular, since $P' < 0$ on $(0, 1)$ and $|B| > 0$,
   $$\int_{T_c} |B|^2 (x \cdot n)\, dS = 6\int_0^c V(s)(-P'(s))\, ds + \int_{\Omega_c} |B|^2\, dV > 0,$$
   and hence
   $$\max_{T_c} |B|^2 \ge \frac{6\int_0^c V(s)(-P'(s))\, ds + \int_{\Omega_c} |B|^2\, dV}{\int_{T_c} (x \cdot n)_+\, dS}.$$
2. *(Sharpness of Condition (3): $P' < 0$.)* If $P'(c) \equiv 0$ on an open interval $(c_1, c_2)$ (flat-pressure / Beltrami zone), then $\omega_c(B, J) = -P'(c) \equiv 0$ ($J = \lambda B$), the RHS of the Boozer Pfirsch–Schlüter identity in Theorem 1(4) vanishes identically even when $\widehat{(1/|B|^2)}_{m,-n}(c_*) \neq 0$, and the Suydam parameter $D_S(r_*)$ in Theorem 2 vanishes identically (allowing regular non-zero Frobenius solutions with $\nu_+ = 0$, $\xi(r_*) = 1 \neq 0$).
3. *(Sharpness of Condition (4): shear on every open subinterval.)* If $\iota(c) \equiv \iota_0 \in \mathbb{R}\setminus\mathbb{Q}$ is constant Diophantine with $|m\iota_0 - n| \ge \gamma m^{-\tau}$ for all $m \ge 1, n \in \mathbb{Z}$ ($\gamma > 0, \tau \ge 1$), then $Q_{\rm rat} = \emptyset$ and on every $T_c$ the magnetic differential equation $B \cdot \nabla u = f$ (for any $f \in C^\infty(T_c)$ with $\int_{T_c} f\omega_c = 0$) admits a unique zero-mean $C^\infty$ solution $u$ obeying the explicit Boozer-Sobolev estimate
   $$\|u\|_{H^s(\mathbb{T}^2)} \le \frac{2\pi}{\gamma |\Phi'(c)|}\,\|\mathcal{J}_B f\|_{H^{s+\tau}(\mathbb{T}^2)} \qquad (\forall s \ge 0).$$
   For the golden ratio $\iota_0 = \frac{\sqrt{5}-1}{2}$, exact quadratic-field norms $|m^2 - mn - n^2| \ge 1$ certify $\tau = 1$ and $\gamma = \frac{1}{5}$.

### Proof of Theorem 5

**(1)** Define the symmetric MHD stress tensor $T_{ij} := B_i B_j - \left((p - P(c)) + \frac{1}{2}|B|^2\right)\delta_{ij}$. Using $\nabla \cdot B = 0$ and $(\nabla \times B)\times B = (B\cdot\nabla)B - \nabla(\frac{1}{2}|B|^2) = \nabla p$, we have $\partial_j T_{ij} = 0$ identically in $\Omega_c$. Multiplying by $x_i$ and integrating by parts over $\Omega_c$:
$$0 = \int_{\Omega_c} x_i \partial_j T_{ij}\, dV = \int_{T_c} x_i T_{ij} n_j\, dS - \int_{\Omega_c} \delta_{ij} T_{ij}\, dV.$$
In the volume integral, $\operatorname{tr}(T) = |B|^2 - 3(p - P(c)) - \frac{3}{2}|B|^2 = -3(p - P(c)) - \frac{1}{2}|B|^2$. On the boundary $T_c$, $B \cdot n = 0$ and $p - P(c) = 0$, so $x_i T_{ij} n_j = -\frac{1}{2}|B|^2 (x \cdot n)$. Rearranging gives the exact Shafranov virial identity. Integration by parts in $s \in [0, c]$ gives $\int_{\Omega_c} (p - P(c))\, dV = \int_0^c (P(s) - P(c)) V'(s)\, ds = \int_0^c V(s)(-P'(s))\, ds > 0$. Bounding $\int_{T_c} |B|^2(x\cdot n)\, dS \le (\max_{T_c}|B|^2)\int_{T_c}(x\cdot n)_+\, dS$ yields the quantitative lower bound. (Exact rational verification on the Solov'ev family: `verify_certificate.py`, Checks `T5.1–T5.4`.)

**(2)** Immediate from Theorem 1(1,4) and Theorem 2(2): setting $P'(c) = 0$ annihilates $\omega_c(B, J)$, the RHS of the Boozer Pfirsch–Schlüter Fourier identity, and $g_+(r_*)$ (hence $D_S(r_*) = 0$), so $\nu(\nu + 1) = 0$ admits the smooth root $\nu_+ = 0$.

**(3)** In straight-field-line Boozer coordinates $(\theta_B, \zeta_B)$ on $T_c$, $B \cdot \nabla u = f$ reads $\frac{\Phi'(c)}{2\pi}(\partial_{\zeta_B} + \iota_0 \partial_{\theta_B}) u = \mathcal{J}_B f =: \tilde{f}$ with $\hat{\tilde{f}}_{0,0} = \frac{1}{4\pi^2}\int_{T_c} f\omega_c = 0$. On Fourier modes $(m, -n) \neq (0, 0)$, $\hat{u}_{m,-n} = \frac{2\pi\,\hat{\tilde{f}}_{m,-n}}{i\Phi'(c)(m\iota_0 - n)}$. When $m = 0$, $|m\iota_0 - n| = |n| \ge 1$; when $m \neq 0$, $|m\iota_0 - n| \ge \gamma |m|^{-\tau} \ge \gamma (1 + m^2 + n^2)^{-\tau/2}$. Summing $(1 + m^2 + n^2)^s |\hat{u}_{m,-n}|^2$ yields $\|u\|_{H^s} \le \frac{2\pi}{\gamma |\Phi'(c)|}\|\tilde{f}\|_{H^{s+\tau}}$. For $\iota_0 = \frac{\sqrt{5}-1}{2}$ (which satisfies $\iota_0^2 + \iota_0 - 1 = 0$), for any integers $m \ge 1, n \in \mathbb{Z}$, $m^2 - mn - n^2 = (m\iota_0 - n)(-m(\iota_0 + 1) - n)$ is a non-zero integer, so $|m^2 - mn - n^2| \ge 1$. For $|n - m\iota_0| < 1$, $|m(\iota_0 + 1) + n| < m(2\iota_0 + 1) + 1 = \sqrt{5}\,m + 1 < 5m$, giving $|m\iota_0 - n| > \frac{1}{5m}$ (certified in `verify_certificate.py`, Check `T5.5`). $\blacksquare$

---

## 6. Exact Verification Summary and Open Targets

Running `python3 -I -B verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math` imports) returns `ALL_CHECKS_PASSED` with **31 exact positive checks and 12/12 negative controls** (revision 2), and `python3 -O -I -B verify_certificate.py` exits with code `2`.

**Explicitly OPEN targets in `PC-90873`:**
- **Main Task:** Prove or disprove that $\mathcal{E}$ is meagre in $\mathcal{D}$ in the $C^\infty$ topology.
- **Milestone 1:** Prove that $\mathcal{E}(P_0, \iota_0)$ is meagre in $\mathcal{D}$ for every fixed admissible pair $(P_0, \iota_0)$.
- **Milestone 2:** Prove that no axisymmetric equilibrium domain $\Omega_0$ lies in $\operatorname{int}(\mathcal{E})$ in $\mathcal{D}$, without assuming smooth or Lipschitz branch dependence.
