# Rigorous Partial Progress on PC-90882: Exact Free-Boundary Stokes Identities, Certified Pure-Rational Enclosures of the Bretherton Constants $\kappa$ and $\beta$, and Global Existence and Asymptotics of the Convex-Neck Collar Recursion

**Problem:** Physics Commons `PC-90882` (issue `#7307`: *Bretherton's law for monotone bubbles*)  
**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Status:** Rigorous partial progress (5 complete, self-contained theorems; pure-rational verifier `verify_certificate.py` passes 12 positive checks and 10/10 negative controls in `0.7986s`). The Main Task **(E-mono)** and **(L-mono)**, **Milestone 1**, **Milestone 2**, **Beyond Item 1**, and the PDE construction and uniqueness/small-$j$ parts of **Beyond Item 2** remain **OPEN**.

---

## 0. Scope, Conventions, and Attribution

We adopt the exact notation and definitions of `PC-90882` (`#7307`):
- Cylindrical coordinates $(r, \theta, z)$ in the unit tube $T = \{r < 1\}$, capillary number $\mathrm{Ca} = \mu U / \gamma > 0$, film thickness $h_\infty \in (0, 1)$, bubble profile $\Gamma = c([0, \infty))$ rotated to a $C^\infty$ axisymmetric surface $\Sigma$ separating $T$ into the bubble $B$ and liquid domain $\Omega$.
- The axisymmetric swirl-free Stokes flow $(u, p) \in (C^2(\Omega) \cap C^1(\overline{\Omega})) \times (C^1(\Omega) \cap C^0(\overline{\Omega}))$ satisfies
  $$-\mathrm{Ca}\,\Delta u + \nabla p = 0, \qquad \nabla \cdot u = 0 \quad \text{in } \Omega, \qquad u = -e_z \quad \text{on } \{r = 1\},$$
  $$u \cdot n = 0, \qquad \sigma n := \bigl(-p I + \mathrm{Ca}(\nabla u + \nabla u^T)\bigr)n = -(\operatorname{div}_\Sigma n)\,n \quad \text{on } \Sigma,$$
  where $n$ is the unit normal on $\Sigma$ pointing from $\Omega$ into $B$, with uniform cross-sectional far-field limits $u \to -e_z$, $p \to -(1 - h_\infty)^{-1}$ as $z \to -\infty$, and $u \to (-1 + 2(1 - h_\infty)^2(1 - r^2))e_z$, $\nabla p \to -8\,\mathrm{Ca}(1 - h_\infty)^2 e_z$ as $z \to +\infty$.
- The Bretherton–Landau–Levich ODE (Landau–Levich [3], Bretherton [1], Favreau et al. [2]) is
  $$H''' = \frac{H - 1}{H^3}, \qquad H > 1, \qquad \lim_{x \to -\infty} H(x) = 1,$$
  with universal constants
  $$\kappa := \lim_{x \to +\infty} H''(x), \qquad Q_\infty := \lim_{x \to +\infty}\Bigl(H H'' - \frac{1}{2}(H')^2\Bigr) = \int_{-\infty}^{\infty} \frac{H(x) - 1}{H(x)^2}\,dx, \qquad \beta := \frac{Q_\infty}{\kappa}.$$
- For **Beyond Item 2**, a convex neck solution $H_2(\cdot; M, a)$ solves $H''' = (H - 1)/H^3$ with $H(0) = M > 1$, $H'(0) = 0$, $H''(0) = a > 0$, and asymptotic curvatures/offsets $(A_\pm, Q_\pm)(M, a) = \lim_{x \to \pm\infty}(H_2'', H_2 H_2'' - \frac{1}{2}(H_2')^2)$ whenever $H_2'' > 0$ globally on $\mathbb{R}$.

**Exact attribution and honesty on what is new vs. known:**
- The formal matched-asymptotic prediction $h_\infty \sim \kappa(3\mathrm{Ca})^{2/3}$ is due to Bretherton [1] (with the same ODE arising in Landau–Levich [3]; see also Favreau et al. [2]). High-precision decimal computations of $\kappa, \beta, \alpha_1, \alpha_2, \alpha_3$ and the conjectured large-$N$ scalings $Q_N \sim (3\pi/\sqrt{2})^{2/3} N^{2/3}$ and $\alpha_N \sim c_\alpha N^{1/3}$ appear in the problem statement of `PC-90882`. Related rigorous thin-film / traveling-wave PDE works are Günther–Prokert [5], Giacomelli–Otto [6], and Leoni–Tice [4]; submission `#6921` (status "AI-checked", not refereed by experts) treated the unconditioned class of `#5708`.
- **What this work proves rigorously:**
  1. **Theorem 1:** Exact geometric first integral and mandatory factor-of-2 curvature-drop law for every smooth monotone bubble profile, together with exact Stokes PDE flux, finite-slab axial momentum and viscous-dissipation identities (with universal total capillary force $-2\pi(1 - h_\infty)$) and a direct PDE proof of static ($\mathrm{Ca} = 0$) non-existence without Delaunay's classification.
  2. **Theorem 2:** Elementary real-variable algebraic majorant ($W_* = 1/8$, $z_* = 295/4096 > 1/14$) proving absolute convergence of the unstable-manifold exponential series $H(x) = 1 + \sum_{n=1}^\infty c_n e^{nx}$, global monotonicity, uniqueness up to translation, and exact far-field asymptotic expansion.
  3. **Theorem 3:** First pure-rational certified enclosures (zero floating-point arithmetic, zero `math` library) of $\kappa$, $2\kappa$, $Q_\infty = \kappa\beta$, and $\beta$:
     $$\frac{643029}{1000000} < \kappa < \frac{643052}{1000000}, \qquad \frac{1286058}{1000000} < 2\kappa < \frac{1286104}{1000000},$$
     $$\frac{186438}{100000} < Q_\infty < \frac{186481}{100000}, \qquad \frac{289927}{100000} < \beta < \frac{290003}{100000}.$$
  4. **Theorem 4:** Explicit global-convexity domain ($(Ma)^{3/2} > \frac{3\sqrt{3}\pi}{4\sqrt{2}}$, in particular $Ma \ge 9/4$), explicit inflection obstruction ($(Ma)^{3/2} \ge \frac{\pi}{2\sqrt{2}}(1 - 1/M)$), exact two-sided jump and ratio bounds for every global convex neck $H_2(\cdot; M, a)$, and rigorous proof of the sub-unit ($0 < M \le 1/4$) negative-jump phenomenon explaining why necks with $H_2 \le 1$ must be excluded in Beyond Item 2.
  5. **Theorem 5:** Proof via the Poincaré–Miranda theorem that the explicit cone $\mathcal{K}_6 = \{(A, Q) : Q \ge 4,\; Q/A \ge 6\}$ is forward-invariant under the Beyond Item 2 convex-neck recursion (establishing global existence of infinite convex-neck chains from any point in $\mathcal{K}_6$), together with rigorous proofs of the exact asymptotic laws $\lim_{N\to\infty} Q_N / N^{2/3} = (3\pi/\sqrt{2})^{2/3}$ and $\lim_{N\to\infty} A_N / N^{1/3} = c_\alpha \in (0, \infty)$.

---

## 1. Theorem 1: Exact Axisymmetric Geometry, Mandatory Curvature Drop, and Free-Boundary Stokes Conservation Identities

**Theorem 1.**
*(a) (Exact Geometric First Integral and Mandatory Curvature Drop.)* Let $\Gamma = c([0, \infty))$ be any smooth bubble profile in the `PC-90882` class with film thickness $h_\infty \in (0, 1)$, parameterized by arclength $s \ge 0$ with $c(s) = (r(s), z(s))$, tangent angle $\theta(s)$ satisfying $r'(s) = \cos\theta(s)$, $z'(s) = \sin\theta(s)$, $\theta(0) = 0$, and $\lim_{s\to\infty}\theta(s) = -\pi/2$. Let $K(s) := -\operatorname{div}_\Sigma n$ be the mean curvature of $\Sigma$ (normalized so $K = +(1 - h_\infty)^{-1}$ on the cylinder $r = 1 - h_\infty$). Then:
1. For every $s \ge 0$,
   $$-r(s)\sin\theta(s) = \int_0^s K(\tau)\,r(\tau)\,r'(\tau)\,d\tau.$$
2. Letting $s \to \infty$, the total axial capillary force exerted by $\Sigma$ on the liquid is independent of $\Gamma$:
   $$\lim_{Z \to -\infty} \int_{\Sigma \cap \{z \ge Z\}} \bigl(-(\operatorname{div}_\Sigma n)(n \cdot e_z)\bigr)\,dS = -2\pi \int_0^\infty K(s)\,r(s)\,r'(s)\,ds = -2\pi(1 - h_\infty).$$
3. If $\Gamma$ is **monotone** ($r'(s) \ge 0$ and $z'(s) \le 0$ for all $s \ge 0$), then the disk-averaged mean curvature over $r \in [0, 1 - h_\infty]$ is exact and universal:
   $$\frac{1}{\pi(1 - h_\infty)^2}\int_0^{1-h_\infty} K\,2\pi r\,dr = \frac{2}{1 - h_\infty} = 2\,K(\infty).$$
   Consequently, no constant-mean-curvature surface ($K \equiv K_0$) can be a monotone bubble profile for any $h_\infty \in (0, 1)$, and every monotone bubble profile satisfies $\sup_\Sigma K \ge \frac{2}{1 - h_\infty}$ (strictly greater since $K(s) \to \frac{1}{1 - h_\infty}$).

*(b) (Exact Free-Boundary Stokes Conservation Laws and Static Non-Existence.)* Let $(\Gamma, h_\infty, u, p)$ be any solution of the `PC-90882` free-boundary Stokes problem at capillary number $\mathrm{Ca} > 0$, with stress tensor $\sigma = -p I + 2\mathrm{Ca}\,D(u)$, $D(u) = \frac{1}{2}(\nabla u + \nabla u^T)$, and shifted velocity $v := u + e_z$. Denote $R := 1 - h_\infty$, $S_z := \Omega \cap \{\text{height } z\}$, and $\Omega_{Z_-, Z_+} := \Omega \cap \{Z_- < z < Z_+\}$. Then:
1. *(Exact Volume Flux.)* For every $z \in \mathbb{R}$,
   $$Q_{\mathrm{vol}} := \int_{S_z} u_z\,dA = -\pi\bigl(1 - R^2\bigr) = -\pi h_\infty(2 - h_\infty).$$
2. *(Exact Finite-Slab Axial Momentum Balance.)* For every $Z_- < 0 < Z_+$,
   $$\int_{S_{Z_+}} \sigma_{zz}\,dA - \int_{S_{Z_-}} \sigma_{zz}\,dA + 2\pi\,\mathrm{Ca}\int_{Z_-}^{Z_+} \partial_r u_z(1, z)\,dz + \int_{\Sigma \cap \{z \ge Z_-\}} \bigl(-(\operatorname{div}_\Sigma n)(n \cdot e_z)\bigr)\,dS = 0.$$
   Averaging over $Z_- \in [Z - 1, Z]$ eliminates the viscous normal stress $\int_{Z-1}^Z \int_{S_z} 2\mathrm{Ca}\,\partial_z u_z\,dA\,dz$ via the divergence theorem and uniform convergence $u \to -e_z$, yielding as $Z \to -\infty$:
   $$\int_{S_{Z_+}} \sigma_{zz}\,dA + 2\pi\,\mathrm{Ca}\lim_{Z\to-\infty}\frac{1}{1}\int_{Z-1}^Z \!\left(\int_z^{Z_+} \partial_r u_z(1, \zeta)\,d\zeta\right)dz = \pi\frac{1 - R^2}{R} + 2\pi R = \pi\frac{1 + R^2}{R}.$$
3. *(Exact Finite-Slab Viscous Dissipation Identity.)* For every $Z_- < 0 < Z_+$,
   $$\int_{\Omega_{Z_-, Z_+}} 2\mathrm{Ca}\,|D(u)|^2\,dx = \int_{S_{Z_+}} (\sigma v)\cdot e_z\,dA - \int_{S_{Z_-}} (\sigma v)\cdot e_z\,dA + \int_{\Sigma \cap \{z \ge Z_-\}} \bigl(-(\operatorname{div}_\Sigma n)(n \cdot e_z)\bigr)\,dS.$$
   The wall $\{r = 1\}$ contributes identically zero since $v = 0$ on $\{r = 1\}$, and the Poiseuille dissipation rate ahead of the bubble is $8\pi\,\mathrm{Ca}\,R^4$ per unit axial length.
4. *(Direct PDE Proof of Static Non-Existence.)* At $\mathrm{Ca} = 0$, the PDE reduces to $\nabla p = 0$ in $\Omega$ with $p \to -R^{-1}$ as $z \to -\infty$, hence $p \equiv -R^{-1}$ everywhere in $\Omega$, and $\sigma = R^{-1} I$. Substituting into the exact slab identity (3) on $\Omega_{Z_-, Z_+}$ (for any divergence-free $v$ with $v = 0$ on $\{r=1}$, $v \cdot n = e_z \cdot n$ on $\Sigma$, $v \to 0$ as $z \to -\infty$, and $\int_{S_{Z_+}} v_z\,dA = \pi R^2$) yields in the limit $Z_- \to -\infty$:
   $$0 = R^{-1}(\pi R^2) - 0 - 2\pi R = -\pi R < 0,$$
   a contradiction. Hence no static ($\mathrm{Ca} = 0$) solution exists for any $h_\infty \in (0, 1)$.

### Proof of Theorem 1

**Part (a).** Along the arclength-parameterized meridian $c(s) = (r(s), z(s))$, the unit tangent is $t(s) = (\cos\theta(s), \sin\theta(s))$ and the unit normal pointing from $\Omega$ into $B$ is $n(s) = (\sin\theta(s), -\cos\theta(s))$ (check: at the nose $s = 0$, $\theta(0) = 0$ gives $n(0) = (0, -1) = -e_z$; as $s \to \infty$, $\theta(s) \to -\pi/2$ gives $n(\infty) = (-1, 0) = -e_r$, matching the problem statement). The two principal curvatures of the surface of revolution $\Sigma$ with respect to $n$ are $\kappa_1 = \theta'(s)$ and $\kappa_2 = \frac{\sin\theta(s)}{r(s)}$, so
$$K(s) := -\operatorname{div}_\Sigma n = -\theta'(s) - \frac{\sin\theta(s)}{r(s)}.$$
(Check: on the cylinder $r = R$, $\theta \equiv -\pi/2$ gives $K = +1/R$; on the upper hemisphere $r(s) = R\sin(s/R)$, $z(s) = R(\cos(s/R) - 1)$, $\theta(s) = -s/R$ gives $K = 2/R$.) Differentiating $-r(s)\sin\theta(s)$ gives
$$\frac{d}{ds}\bigl(-r(s)\sin\theta(s)\bigr) = -r'(s)\sin\theta(s) - r(s)\cos\theta(s)\,\theta'(s) = r(s)\,r'(s)\left(-\frac{\sin\theta(s)}{r(s)} - \theta'(s)\right) = K(s)\,r(s)\,r'(s).$$
Since $r(0) = 0$ and $\Sigma$ is $C^\infty$ at the nose (so $K$ is smooth up to $s = 0$), integrating from $0$ to $s$ yields (1).

For (2), on $\Sigma$ the area element is $dS = 2\pi r(s)\,ds$ and $n \cdot e_z = -\cos\theta(s) = -r'(s)$, so
$$\int_{\Sigma \cap \{z \ge Z\}} \bigl(-(\operatorname{div}_\Sigma n)(n \cdot e_z)\bigr)\,dS = -2\pi \int_0^{s(Z)} K(s)\,r(s)\,r'(s)\,ds = 2\pi\,r(s(Z))\sin\theta(s(Z)).$$
As $Z \to -\infty$, $s(Z) \to \infty$, $r(s(Z)) \to 1 - h_\infty$, and $\sin\theta(s(Z)) \to -1$, giving $-2\pi(1 - h_\infty)$.

For (3), when $\Gamma$ is monotone, $r'(s) \ge 0$ and $r$ increases from $0$ to $R = 1 - h_\infty$, so changing variables $dr = r'(s)\,ds$ in (1) as $s \to \infty$ gives $\int_0^R K\,r\,dr = R$, hence $\frac{1}{\pi R^2}\int_0^R K\,2\pi r\,dr = \frac{2}{R} = 2 K(\infty)$. If $K \equiv K_0$ were constant, then $K_0 = 2/R$, contradicting $K(s) \to 1/R$ as $s \to \infty$. Since $K$ is continuous and approaches $1/R < 2/R$ as $s \to \infty$, its maximum on $\Sigma$ must strictly exceed $2/R$ if $K$ is nonconstant, and hence $\sup_\Sigma K > 2/R$.

**Part (b).**
1. Since $\nabla \cdot u = 0$ in $\Omega$, $u \cdot e_r = 0$ on $\{r = 1\}$, and $u \cdot n = 0$ on $\Sigma$, the divergence theorem on $\Omega_{z_1, z_2}$ gives $\int_{S_{z_2}} u_z\,dA = \int_{S_{z_1}} u_z\,dA$ for all $z_1 < z_2$. Letting $z_1 \to -\infty$ where $u \to -e_z$ uniformly on the annulus $S_{z_1}$ (whose area tends to $\pi(1 - R^2)$) gives $Q_{\mathrm{vol}} = -\pi(1 - R^2)$. (Ahead of the bubble, $\int_0^1 (-1 + 2R^2(1-r^2))2\pi r\,dr = -\pi(1 - R^2)$, in exact agreement.)
2. Since $\operatorname{div}\sigma = -\nabla p + \mathrm{Ca}\,\Delta u = 0$ in $\Omega$ (as $\nabla\cdot u = 0$), applying the divergence theorem to $\sigma e_z$ on $\Omega_{Z_-, Z_+}$ gives the exact finite-slab axial momentum balance, using $\sigma n = -(\operatorname{div}_\Sigma n)n$ on $\Sigma$ and $\sigma_{rz} = \mathrm{Ca}(\partial_r u_z + \partial_z u_r) = \mathrm{Ca}\,\partial_r u_z$ on $\{r = 1\}$ (where $u_r \equiv 0$). On $S_{Z_-}$, $\sigma_{zz} = -p + 2\mathrm{Ca}\,\partial_z u_z$. Averaging $Z_-$ over $[Z-1, Z]$ gives
   $$\int_{Z-1}^Z \!\left(\int_{S_z} 2\mathrm{Ca}\,\partial_z u_z\,dA\right)dz = 2\mathrm{Ca}\int_{\Omega_{Z-1, Z}} \partial_z u_z\,dx.$$
   Wait: by the divergence theorem on $\Omega_{Z-1, Z}$ applied to $(u_z + 1) e_z$,
   $$\int_{\Omega_{Z-1, Z}} \partial_z u_z\,dx = \int_{S_Z} (u_z + 1)\,dA - \int_{S_{Z-1}} (u_z + 1)\,dA + \int_{\Sigma \cap \{Z-1 \le z \le Z\}} (u_z + 1)(n \cdot e_z)\,dS \xrightarrow{Z \to -\infty} 0,$$
   because $u_z + 1 \to 0$ uniformly on $\Omega \cap \{z \le Z\}$ and the surface area of $\Sigma \cap \{Z-1 \le z \le Z\}$ tends to $2\pi R$. Meanwhile $\int_{Z-1}^Z \int_{S_z} (-p)\,dA\,dz \to R^{-1}\pi(1 - R^2)$ as $Z \to -\infty$, and by Part (a)(2) the capillary integral tends to $-2\pi R$. Moving these two terms to the right-hand side yields $\pi\frac{1-R^2}{R} + 2\pi R = \pi\frac{1+R^2}{R}$.
3. Since $\nabla \cdot v = 0$, $\operatorname{div}\sigma = 0$, and $\sigma$ is symmetric, $\operatorname{div}(\sigma v) = \sigma : \nabla v = 2\mathrm{Ca}|D(u)|^2$ in $\Omega$. Integrating over $\Omega_{Z_-, Z_+}$ gives (3): on $\{r = 1\}$, $v = 0$; on $\Sigma$, $u \cdot n = 0 \implies v \cdot n = e_z \cdot n$, so $(\sigma v) \cdot n = (\sigma n) \cdot v = -(\operatorname{div}_\Sigma n)(n \cdot e_z)$. For Poiseuille flow $u_{\mathrm{Pois}} = (-1 + 2R^2(1-r^2))e_z$, $\partial_r u_{\mathrm{Pois}, z} = -4R^2 r$, so $2|D(u_{\mathrm{Pois}})|^2 = 16 R^4 r^2$, whose cross-sectional integral is $2\pi\mathrm{Ca}\int_0^1 16 R^4 r^3\,dr = 8\pi\mathrm{Ca} R^4$.
4. At $\mathrm{Ca} = 0$, $\sigma = -p I = R^{-1} I$ everywhere, so $2\mathrm{Ca}|D(u)|^2 \equiv 0$, $\int_{S_{Z_+}}(\sigma v)\cdot e_z\,dA = R^{-1}\int_{S_{Z_+}} (u_z + 1)\,dA = R^{-1}(\pi - \pi(1-R^2)) = \pi R$, $\int_{S_{Z_-}}(\sigma v)\cdot e_z\,dA \to 0$ as $Z_- \to -\infty$, and the capillary integral tends to $-2\pi R$, yielding $0 = \pi R - 2\pi R = -\pi R < 0$. $\square$

---

## 2. Theorem 2: Unstable-Manifold Series, Elementary Algebraic Majorant, and Global Monotonicity of $H''' = (H - 1)/H^3$

**Theorem 2.** Consider the Bretherton–Landau–Levich ODE
$$H''' = f(H) := \frac{H - 1}{H^3}.$$
1. *(Exact Peak.)* On $[1, \infty)$, $f'(y) = \frac{3 - 2y}{y^4}$, so $f$ is strictly increasing on $[1, \frac{3}{2}]$, strictly decreasing on $[\frac{3}{2}, \infty)$, and attains its unique global maximum $f(\frac{3}{2}) = \frac{4}{27}$.
2. *(Exact Exponential Series and Elementary Real-Variable Majorant.)* Define rational coefficients $c_1 := 1$ and, for $n \ge 2$,
   $$c_n := -\frac{1}{n^3 - 1} \sum_{\substack{i+j+k+\ell = n \\ i,j,k \ge 0,\; 1 \le \ell < n}} \tilde{c}_i\,\tilde{c}_j\,\tilde{c}_k\,\ell^3 c_\ell \qquad (\tilde{c}_0 := 1,\; \tilde{c}_m := c_m \text{ for } m \ge 1).$$
   Set $W_* := \frac{1}{8}$ and $z_* := W_*\bigl(2 - (1 + W_*)^3\bigr) = \frac{295}{4096} > \frac{1}{14}$. Then for every $n \ge 1$,
   $$|c_n| \le \frac{1}{8}\,z_*^{-n}.$$
   Consequently, $H(x) := 1 + \sum_{n=1}^\infty c_n e^{nx}$ converges absolutely (together with all derivatives) on $(-\infty, \ln z_*)$ to a real-analytic solution of $H''' = (H - 1)/H^3$ with $H(x) > 1$ and $\lim_{x\to-\infty} H(x) = 1$.
3. *(Global Existence, Strict Monotonicity, Uniqueness, and Asymptotics.)* This solution extends uniquely to a global $C^\infty$ solution on $\mathbb{R}$ with $H > 1$, $H' > 0$, $H'' > 0$, $H''' > 0$, and $Q(x) := H(x)H''(x) - \frac{1}{2}H'(x)^2 > 0$ strictly increasing everywhere ($Q'(x) = \frac{H(x)-1}{H(x)^2}$, $Q(-\infty) = 0$). Up to translation $x \mapsto x + x_0$, it is the unique solution of $H''' = (H-1)/H^3$ with $H > 1$ and $\lim_{x\to-\infty} H(x) = 1$. Moreover, $\kappa = \lim_{x\to+\infty} H''(x) \in (0, \infty)$ and $Q_\infty = \kappa\beta = \int_{-\infty}^\infty \frac{H-1}{H^2}\,dx \in (0, \infty)$ exist, and there is a unique shift $x_* \in \mathbb{R}$ such that as $x \to +\infty$,
   $$H''(x) = \kappa - \frac{4}{3\kappa^2 x^3} + O(x^{-4}), \qquad H'(x) = \kappa(x + x_*) + \frac{2}{3\kappa^2 x^2} + O(x^{-3}), \qquad H(x) = \frac{\kappa}{2}(x + x_*)^2 + \beta - \frac{2}{3\kappa^2 x} + O(x^{-2}).$$

### Proof of Theorem 2

**Part 1.** Direct differentiation gives $f'(y) = \frac{y^3 - 3y^2(y-1)}{y^6} = \frac{3 - 2y}{y^4}$, which vanishes uniquely at $y = 3/2$ where $f(3/2) = \frac{1/2}{27/8} = \frac{4}{27}$.

**Part 2.** Setting $u(x) = H(x) - 1 = \sum_{n=1}^\infty c_n z^n$ ($z = e^x$), the ODE $(1 + u)^3 u''' = u$ becomes $\sum_{n=1}^\infty ([z^n]((1+u)^3 u''')) z^n = \sum_{n=1}^\infty c_n z^n$. For $n = 1$, $1^3 c_1 = c_1$ is satisfied by $c_1 = 1$. For $n \ge 2$, isolating the $(i,j,k) = (0,0,0), \ell = n$ term $n^3 c_n$ gives the stated recurrence (e.g., $c_2 = -3/7$, $c_3 = 30/91$).

Define the positive majorant sequence $w_1 := 1$ and, for $n \ge 2$,
$$w_n := \sum_{\substack{i+j+k+\ell = n \\ (i,j,k) \ne (0,0,0),\; \ell \ge 1}} \tilde{w}_i\,\tilde{w}_j\,\tilde{w}_k\,w_\ell \qquad (\tilde{w}_0 := 1,\; \tilde{w}_m := w_m).$$
Since $\frac{\ell^3}{n^3 - 1} \le \frac{(n-1)^3}{n^3 - 1} < 1$ for every $1 \le \ell \le n - 1$, strong induction on $n$ gives $|c_n| \le w_n$ for all $n \ge 1$.

Now set $S_M := \sum_{n=1}^M w_n z_*^n$ for $M \ge 1$. We prove $S_M < W_* = \frac{1}{8}$ by induction on $M$:
- For $M = 1$: $S_1 = z_* = \frac{295}{4096} < \frac{512}{4096} = \frac{1}{8}$.
- For $M \ge 2$: every index tuple $(i, j, k, \ell)$ with $i + j + k + \ell \le M$, $(i, j, k) \ne (0, 0, 0)$, and $\ell \ge 1$ satisfies $i, j, k, \ell \le M - 1$. Since all $w_m > 0$,
  $$S_M = z_* + \sum_{n=2}^M w_n z_*^n \le z_* + \bigl((1 + S_{M-1})^3 - 1\bigr) S_{M-1} < z_* + \bigl((1 + W_*)^3 - 1\bigr) W_* = \frac{295}{4096} + \frac{217}{4096} = \frac{1}{8} = W_*.$$
Therefore $\sum_{n=1}^\infty w_n z_*^n \le W_* = \frac{1}{8}$. Since every term is positive, $w_n z_*^n \le \frac{1}{8}$ for every $n \ge 1$, hence $|c_n| \le w_n \le \frac{1}{8} z_*^{-n}$. On $0 < z < z_*$, termwise differentiation is valid and $H(x) = 1 + \sum_{n=1}^\infty c_n e^{nx}$ solves $(1+u)^3 u''' = u$; moreover, since $c_1 = 1$, for sufficiently small $z > 0$ we have $H(x) > 1$, $H'(x) > 0$, and $H''(x) > 0$.

**Part 3.** Starting from any $x_0 < \ln z_*$ where $H(x_0) > 1$, $H'(x_0) > 0$, $H''(x_0) > 0$, the ODE $H''' = (H-1)/H^3 \in (0, 4/27]$ keeps $H''$, $H'$, $H$ strictly increasing with $H''' \le 4/27$, so no finite-time blow-up can occur and $H$ extends globally to $[x_0, \infty)$ with $H, H', H'', H''' > 0$ everywhere. In particular $H(x) \ge H(x_0) + H'(x_0)(x - x_0) + \frac{1}{2}H''(x_0)(x - x_0)^2$ for $x \ge x_0$, so $(H-1)/H^3$ and $(H-1)/H^2$ are integrable on $[x_0, \infty)$. Hence $\kappa = \lim_{x\to+\infty} H''(x) \in (0, \infty)$ and $Q_\infty = \lim_{x\to+\infty} Q(x) = \int_{-\infty}^\infty \frac{H-1}{H^2}\,dx \in (0, \infty)$ exist (noting $Q' = H H''' = (H-1)/H^2 > 0$ and $Q(-\infty) = 0$).

For uniqueness up to translation: let $\tilde{H}$ be any solution with $\tilde{H} > 1$ and $\tilde{H}(-\infty) = 1$, and set $u = \tilde{H} - 1 > 0$. Since $u''' > 0$, $u''$ is strictly increasing; if $\lim_{x\to-\infty} u''(x) = c \neq 0$, then integrating twice contradicts $u(-\infty) = 0$. Hence $u''(-\infty) = 0$, $u'' > 0$, and similarly $u'(-\infty) = 0$, $u' > 0$. Thus $(u, u', u'') \to (0, 0, 0)$ as $x \to -\infty$. The linearisation at $(0, 0, 0)$ has eigenvalues $\lambda_1 = 1 > 0$ and $\lambda_{2,3} = -\frac{1}{2} \pm i\frac{\sqrt{3}}{2}$ ($\operatorname{Re}\lambda_{2,3} < 0$), so by the unstable manifold theorem the set of orbits tending to $(0, 0, 0)$ as $x \to -\infty$ is a one-dimensional real-analytic curve $W^u(0)$ tangent to $(1, 1, 1)$. Its $u > 0$ half-branch is therefore a single orbit under translation, coinciding with the series solution of Part 2.

Finally, since $H''(x) \to \kappa$, $H'(x) - \kappa x$ has derivative $H''(x) - \kappa = -\int_x^\infty \frac{H-1}{H^3}\,ds = O(x^{-3})$, which is integrable on $[1, \infty)$; thus $x_* := \frac{1}{\kappa}\lim_{x\to+\infty}(H'(x) - \kappa x)$ exists. Then $H(x) = \frac{\kappa}{2}(x + x_*)^2 + O(1)$, so $\frac{H(s)-1}{H(s)^3} = \frac{4}{\kappa^2 s^4} + O(s^{-5})$. Integrating from $x$ to $\infty$ gives $H''(x) = \kappa - \frac{4}{3\kappa^2 x^3} + O(x^{-4})$, $H'(x) = \kappa(x + x_*) + \frac{2}{3\kappa^2 x^2} + O(x^{-3})$, and substituting into $Q(x) = H H'' - \frac{1}{2}(H')^2 = \kappa\beta - \int_x^\infty \frac{H-1}{H^2}\,ds = \kappa\beta - \frac{2}{\kappa x} + O(x^{-2})$ yields $H(x) = \frac{\kappa}{2}(x + x_*)^2 + \beta - \frac{2}{3\kappa^2 x} + O(x^{-2})$. $\square$

---

## 3. Theorem 3: Certified Pure-Rational Enclosures of $\kappa$, $2\kappa$, $Q_\infty = \kappa\beta$, and $\beta$

**Theorem 3.** The universal Bretherton–Landau–Levich constants $\kappa$, $2\kappa$, $Q_\infty = \kappa\beta$, and $\beta$ satisfy the exact rational enclosures
$$\frac{643029}{1000000} < \kappa < \frac{643052}{1000000}, \qquad \frac{1286058}{1000000} < 2\kappa < \frac{1286104}{1000000},$$
$$\frac{186438}{100000} < Q_\infty = \kappa\beta < \frac{186481}{100000}, \qquad \frac{289927}{100000} < \beta < \frac{290003}{100000}.$$
In particular, $\kappa = 0.6430\ldots$, $2\kappa = 1.286\ldots$ (certifying Bretherton's classical $1.29$ rounded to two decimal places and Favreau et al.'s $0.643$ rounded to three decimal places), and $\beta = 2.899\ldots$ (or $2.900$ to three decimal places).

### Proof of Theorem 3 (Certified Pure-Rational Interval Scheme)

The proof consists of three finite, purely rational steps, every arithmetic operation of which is executed and verified in `verify_certificate.py` using Python's exact `fractions.Fraction` with outward rounding to denominator $2^{60}$ (zero floating-point operations, zero `math` module):

1. **Initial enclosure at $z_0 = e^{x_0} = \frac{1}{32}$.** Setting $N = 26$ and $r := z_0 / z_* = \frac{128}{295} < \frac{1}{2}$, Theorem 2(2) gives $|c_n| \le \frac{1}{8} z_*^{-n}$, so the series remainders for $H(x_0)$, $H'(x_0)$, $H''(x_0)$ are bounded strictly by the exact geometric-series sums ($M := N + 1 = 27$):
   $$\varepsilon_0 = \frac{r^M}{8(1-r)}, \qquad \varepsilon_1 = \frac{(M - (M-1)r)r^M}{8(1-r)^2}, \qquad \varepsilon_2 = \frac{(M^2 - (2M^2-2M-1)r + (M-1)^2 r^2)r^M}{8(1-r)^3}.$$
   Evaluating the exact rational partial sums $\sum_{n=1}^{26} n^k c_n z_0^n$ ($k = 0, 1, 2$) and adding $\pm\varepsilon_k$ yields certified closed rational intervals for $H(x_0)$, $H'(x_0)$, $H''(x_0)$, and $Q(x_0) = H(x_0)H''(x_0) - \frac{1}{2}H'(x_0)^2$, all strictly positive (and $H(x_0) > 1$).

2. **Rigorous degree-$6$ interval Taylor propagation on $[x_0, x_0 + 70]$.** On each step $[t, t+h]$ (schedule: $128$ steps of $h = 1/16$, $88$ steps of $h = 1/4$, $80$ steps of $h = 1/2$; $296$ steps total, length $L = 70$):
   - Since $H > 1$, $H' > 0$, $H'' > 0$, Theorem 2(1) gives $0 < H'''(s) \le M_3(H_{\mathrm{lo}})$ on $[t, t+h]$, where $M_3(y) = \frac{4}{27}$ if $y < \frac{3}{2}$ and $M_3(y) = \frac{y-1}{y^3}$ if $y \ge \frac{3}{2}$. Integrating thrice from $t$ gives an exact a priori enclosure box $(\mathbf{H}_{\mathrm{box}}, \mathbf{H}'_{\mathrm{box}}, \mathbf{H}''_{\mathrm{box}})$ containing $(H(s), H'(s), H''(s))$ for all $s \in [t, t+h]$.
   - From $(H^3)(t+s) H'''(t+s) = H(t+s) - 1$ and $Q'(t+s) = H(t+s) H'''(t+s)$, the Taylor coefficients $a_k = H^{(k)}/k!$ ($0 \le k \le 7$) and $q_k = Q^{(k)}/k!$ ($1 \le k \le 5$) are rational functions of $(H, H', H'')$ with positive denominators $H^3 > 1$.
   - By Taylor's theorem with Lagrange remainder,
     $$H(t+h) \in \sum_{k=0}^6 a_k(t) h^k + \mathbf{a}_7(\text{box})\,h^7, \qquad H'(t+h) \in \sum_{k=1}^6 k a_k(t) h^{k-1} + 7\,\mathbf{a}_7(\text{box})\,h^6,$$
     $$H''(t+h) \in \sum_{k=2}^6 k(k-1) a_k(t) h^{k-2} + 42\,\mathbf{a}_7(\text{box})\,h^5, \qquad Q(t+h) \in Q(t) + \sum_{k=1}^4 q_k(t) h^k + \mathbf{q}_5(\text{box})\,h^5.$$
   Outward rational rounding at each step preserves certified containment.

3. **Exact pure-rational perfect-square tail bounds on $[x_1, \infty)$ ($x_1 = x_0 + 70$).** At $x_1$, the verifier certifies $H_1 \in [H_{\mathrm{lo}}, H_{\mathrm{hi}}]$ with $H_{\mathrm{lo}} > 1432 > \frac{3}{2}$, $p_1 \in [p_{\mathrm{lo}}, p_{\mathrm{hi}}]$, $q_1 \in [q_{\mathrm{lo}}, q_{\mathrm{hi}}]$, and $H_{\mathrm{lo}} \ge p_{\mathrm{lo}}^2 / (2 q_{\mathrm{lo}})$. Setting $c_{\mathrm{lo}} := p_{\mathrm{lo}} / q_{\mathrm{lo}}$, for all $s \ge 0$:
   $$H(x_1 + s) \ge H_{\mathrm{lo}} + p_{\mathrm{lo}} s + \frac{q_{\mathrm{lo}}}{2} s^2 \ge \frac{q_{\mathrm{lo}}}{2}(s + c_{\mathrm{lo}})^2.$$
   Using $\frac{H-1}{H^3} < \frac{1}{H^2}$ and $\frac{H-1}{H^2} < \frac{1}{H}$, exact integration gives the upper tail bounds:
   $$\kappa - H''(x_1) \le \frac{4}{q_{\mathrm{lo}}^2}\int_{c_{\mathrm{lo}}}^\infty \frac{du}{u^4} = \frac{4 q_{\mathrm{lo}}}{3 p_{\mathrm{lo}}^3}, \qquad Q_\infty - Q(x_1) \le \frac{2}{q_{\mathrm{lo}}}\int_{c_{\mathrm{lo}}}^\infty \frac{du}{u^2} = \frac{2}{p_{\mathrm{lo}}}.$$
   Setting $\kappa_{\mathrm{hi}} := q_{\mathrm{hi}} + \frac{4 q_{\mathrm{lo}}}{3 p_{\mathrm{lo}}^3}$, we have $H''(x) \le \kappa_{\mathrm{hi}}$ for all $x \ge x_1$. Choosing a rational $c_{\mathrm{up}}$ (computed via pure-integer Newton square root) satisfying $c_{\mathrm{up}} \ge p_{\mathrm{hi}} / \kappa_{\mathrm{hi}}$ and $\kappa_{\mathrm{hi}} c_{\mathrm{up}}^2 \ge 2 H_{\mathrm{hi}}$, we obtain $H(x_1 + s) \le \frac{\kappa_{\mathrm{hi}}}{2}(s + c_{\mathrm{up}})^2$ for all $s \ge 0$. Since $1 - H^{-1} \ge 1 - H_{\mathrm{lo}}^{-1}$, exact integration gives the lower tail bounds:
   $$\kappa - H''(x_1) \ge \left(1 - \frac{1}{H_{\mathrm{lo}}}\right)\frac{4}{3\kappa_{\mathrm{hi}}^2 c_{\mathrm{up}}^3}, \qquad Q_\infty - Q(x_1) \ge \left(1 - \frac{1}{H_{\mathrm{lo}}}\right)\frac{2}{\kappa_{\mathrm{hi}} c_{\mathrm{up}}}.$$
   Dividing $[Q_{\infty,\mathrm{lo}}, Q_{\infty,\mathrm{hi}}]$ by $[\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}]$ yields the certified enclosures in the statement (check `[PASS +07]` in `check_output.txt`). $\square$

---

## 4. Theorem 4: Global Convexity Domain, Inflection Obstruction, Two-Sided Jump Bounds, and Sub-Unit Sign Reversal for Convex Necks

**Theorem 4.** For $M > 0$ and $a > 0$, let $H_2(\cdot; M, a)$ denote the maximal solution of $H''' = (H - 1)/H^3$ with $H(0) = M$, $H'(0) = 0$, $H''(0) = a$.

*(a) (Explicit Global-Convexity Domain for $M > 1$.)* Let $M > 1$, $a > 0$, and $\lambda \in (0, 1)$. If
$$(Ma)^{3/2} > \frac{\pi}{2\sqrt{2}\,\lambda^{1/2}(1 - \lambda)},$$
then $H_2(\cdot; M, a)$ exists globally on $\mathbb{R}$, satisfies $H_2(x) \ge M > 1$ and $H_2''(x) > \lambda a > 0$ for all $x \in \mathbb{R}$, and has finite limits
$$0 < \lambda a \le A_-(M, a) < a < A_+(M, a) < \infty, \qquad Q_-(M, a) < Ma < Q_+(M, a) < \infty.$$
At the optimal choice $\lambda = \frac{1}{3}$, this holds whenever $(Ma)^{3/2} > \frac{3\sqrt{3}\,\pi}{4\sqrt{2}}$, and in particular for all $Ma \ge \frac{9}{4}$.

*(b) (Inflection Obstruction / Necessary Condition.)* Conversely, if $M > 1$ and $H_2(\cdot; M, a)$ is globally convex on $\mathbb{R}$ with $A_-(M, a) \ge 0$, then
$$(Ma)^{3/2} \ge \frac{\pi}{2\sqrt{2}}\left(1 - \frac{1}{M}\right).$$
In particular, for every $M > 1$, all $a \in \bigl(0, \frac{1}{M}(\frac{\pi}{2\sqrt{2}}(1 - M^{-1}))^{2/3}\bigr)$ lose convexity ($H_2''$ changes sign) at a finite $x_* < 0$.

*(c) (Exact Two-Sided Jump and Ratio Bounds.)* For every $M > 1$, $a > 0$ such that $H_2(\cdot; M, a)$ is globally convex with $A_- := A_-(M, a) > 0$, $A_+ := A_+(M, a)$, $Q_\pm := Q_\pm(M, a)$:
$$\left(1 - \frac{1}{M}\right)\frac{\pi}{\sqrt{2M}}\left(\frac{1}{\sqrt{a}} + \frac{1}{\sqrt{A_+}}\right) \le Q_+ - Q_- \le \frac{\pi}{\sqrt{2M}}\left(\frac{1}{\sqrt{A_-}} + \frac{1}{\sqrt{a}}\right),$$
$$\left(1 - \frac{1}{M}\right)\frac{\pi}{2\sqrt{2}\,M^{3/2}}\left(\frac{1}{\sqrt{a}} + \frac{1}{\sqrt{A_+}}\right) \le A_+ - A_- \le \frac{\pi}{2\sqrt{2}\,M^{3/2}}\left(\frac{1}{\sqrt{A_-}} + \frac{1}{\sqrt{a}}\right),$$
$$0 < \frac{A_+ - A_-}{Q_+ - Q_-} \le \frac{1}{M}, \qquad \frac{1 - M^{-1}}{2 M}\sqrt{\frac{A_-}{A_+}} \le \frac{A_+ - A_-}{Q_+ - Q_-} \le \frac{1}{2(M - 1)}\sqrt{\frac{A_+}{A_-}}.$$

*(d) (Sub-Unit Neck $0 < M \le \frac{1}{4}$ Sign-Reversal Phenomenon.)* For every $M \in (0, \frac{1}{4}]$ and every $a > (4 / M^3)^{2/3}$, the solution $H_2(\cdot; M, a)$ is globally defined and strictly convex on all of $\mathbb{R}$ (with $H_2(0) = M < 1$, crossing $H_2 = 1$ twice), yet satisfies
$$A_+(M, a) - A_-(M, a) < 0,$$
in sharp contrast to $A_+ - A_- > 0$ for every $M > 1$ neck.

### Proof of Theorem 4

We use the two elementary integrals, valid for all $M > 0$ and $b > 0$ (via $x = \sqrt{2M/b}\tan\phi$):
$$\int_0^\infty \frac{dx}{M + \frac{b}{2}x^2} = \frac{\pi}{\sqrt{2 M b}}, \qquad \int_0^\infty \frac{dx}{(M + \frac{b}{2}x^2)^2} = \frac{\pi}{2\sqrt{2}\,M^{3/2} b^{1/2}}.$$

**Part (a).** For $x \ge 0$, since $H(0) = M > 1$, $H'(0) = 0$, $H''(0) = a > 0$, $H''' = (H-1)/H^3 \in (0, 4/27]$ keeps $H'' \ge a$, $H' \ge ax$, and $H \ge M + \frac{a}{2}x^2$ globally on $[0, \infty)$, so $A_+ \in (a, \infty)$ and $Q_+ \in (Ma, \infty)$ exist.

For $x \le 0$, let $I_- = (x_{\min}, 0]$ be the maximal backward interval of existence and set $S := \{x \in I_- : H''(s) > \lambda a \text{ for all } s \in [x, 0]\}$. Clearly $0 \in S$ and $S$ is open in $I_-$. On $S$, $H'(s) < 0$ for $s < 0$ and $H(s) \ge M + \frac{\lambda a}{2} s^2 > 1$, so $0 < H'''(s) < H(s)^{-2} \le (M + \frac{\lambda a}{2} s^2)^{-2}$. For any $x \in S$,
$$H''(x) = a - \int_x^0 \frac{H(s)-1}{H(s)^3}\,ds > a - \int_0^\infty \frac{ds}{(M + \frac{\lambda a}{2} s^2)^2} = a - \frac{\pi}{2\sqrt{2}\,M^{3/2}(\lambda a)^{1/2}} > a - (1 - \lambda)a = \lambda a,$$
where the last strict inequality is precisely our hypothesis $(Ma)^{3/2} > \frac{\pi}{2\sqrt{2}\,\lambda^{1/2}(1-\lambda)}$. Because $H''$ is bounded between $\lambda a$ and $a$ on $S$, $H$ cannot blow up or hit $0$ at $\inf S$, so $x_{\min} = -\infty$ and $S = (-\infty, 0]$. For $\lambda = 1/3$, $\lambda^{1/2}(1-\lambda) = \frac{2}{3\sqrt{3}}$, and $(9/4)^3 = \frac{729}{64} > \frac{27}{32}(\frac{22}{7})^2 > \frac{27\pi^2}{32}$ (where $\pi < \frac{22}{7}$ follows from the exact polynomial identity $\int_0^1 \frac{x^4(1-x)^4}{1+x^2}\,dx = \frac{22}{7} - \pi > 0$, verified in `verify_certificate.py`).

**Part (b).** If $H''(x) \ge 0$ for all $x \le 0$, then $H''' > 0$ implies $H''(x) \le a$ on $(-\infty, 0]$, so $H(x) \le M + \frac{a}{2} x^2$ for all $x \le 0$. Since $H(x) \ge M > 1$, we have $\frac{H-1}{H^3} = (1 - H^{-1})H^{-2} \ge (1 - M^{-1})(M + \frac{a}{2} x^2)^{-2}$, hence
$$a \ge a - A_- = \int_{-\infty}^0 \frac{H-1}{H^3}\,dx \ge \left(1 - \frac{1}{M}\right)\frac{\pi}{2\sqrt{2}\,M^{3/2} a^{1/2}},$$
which rearranges to $(Ma)^{3/2} \ge \frac{\pi}{2\sqrt{2}}(1 - M^{-1})$.

**Part (c).** Since $H''' > 0$ globally, $A_- \le H''(x) \le a$ on $(-\infty, 0]$ and $a \le H''(x) \le A_+$ on $[0, \infty)$. Integrating twice from $0$ gives
$$M + \frac{A_-}{2} x^2 \le H(x) \le M + \frac{a}{2} x^2 \quad (x \le 0), \qquad M + \frac{a}{2} x^2 \le H(x) \le M + \frac{A_+}{2} x^2 \quad (x \ge 0).$$
Substituting these quadratic envelopes into $Q_+ - Q_- = \int_{-\infty}^\infty \frac{H-1}{H^2}\,dx$ and $A_+ - A_- = \int_{-\infty}^\infty \frac{H-1}{H^3}\,dx$ using $(1 - M^{-1}) H^{-k} \le (H-1)/H^{k+1} < H^{-k}$ ($k = 1, 2$) yields the two-sided jump bounds. Since $H(x) \ge M$ everywhere, $\frac{H-1}{H^3} \le \frac{1}{M}\frac{H-1}{H^2}$, giving $\frac{A_+ - A_-}{Q_+ - Q_-} \le \frac{1}{M}$. Using $M + \frac{A_-}{2}x^2 \le H(x) \le M + \frac{A_+}{2}x^2$ on all of $\mathbb{R}$ gives
$$\left(1 - \frac{1}{M}\right)\frac{\pi}{\sqrt{2}\,M^{3/2} A_+^{1/2}} \le A_+ - A_- \le \frac{\pi}{\sqrt{2}\,M^{3/2} A_-^{1/2}}, \qquad \left(1 - \frac{1}{M}\right)\frac{\pi\sqrt{2}}{M^{1/2} A_+^{1/2}} \le Q_+ - Q_- \le \frac{\pi\sqrt{2}}{M^{1/2} A_-^{1/2}};$$
dividing the two-sided bounds yields the stated ratio inequalities.

**Part (d).** Let $0 < M \le \frac{1}{4}$ and $a > (4/M^3)^{2/3}$ (note $4/M^3 \ge 256 > \frac{3\sqrt{3}\pi}{4\sqrt{2}}$).
- *Forward ($x \ge 0$):* As long as $H \le 1$ and $H'' > \frac{a}{2}$, we have $H(x) \ge M + \frac{a}{4} x^2$, so $H$ reaches $1$ at a first point $x_1 \le 2\sqrt{(1-M)/a} < 2/\sqrt{a}$. On $[0, x_1]$, $0 \ge H''' \ge -M^{-3}$, so $H''(x) \ge a - M^{-3} x_1 > a - 2/(M^3\sqrt{a}) > \frac{a}{2}$ since $a^{3/2} > 4/M^3$. By the same open-closed bootstrap as in Part (a), $H''(x) > \frac{a}{2}$ on $[0, x_1]$. For $x \ge x_1$, $H(x) \ge 1 + \frac{a}{4}(x - x_1)^2$ and $H''' > 0$, so $H''(x) > \frac{a}{2}$ for all $x \ge 0$.
- *Backward ($x \le 0$):* While $H \le 1$, $H''' \le 0$, so going backward from $0$, $H''(x)$ *increases*: $H''(x) \ge a$ until $H$ first hits $1$ at $x_{-1} < 0$, with $H'(x_{-1}) < 0$ and $H''(x_{-1}) \ge a$. For $x \le x_{-1}$, $H > 1$ and $H''(x_{-1}) \ge a$ with $a^{3/2} > 4/M^3 > \frac{3\sqrt{3}\pi}{4\sqrt{2}}$; repeating the $\lambda = 1/3$ bootstrap from Part (a) on $(-\infty, x_{-1}]$ (with $M$ replaced by $1$) gives $H''(x) > \frac{a}{3}$ and $H(x) \ge 1 + \frac{a}{6}(x - x_{-1})^2$ for all $x \le x_{-1}$. Thus $H_2(\cdot; M, a)$ is globally strictly convex on $\mathbb{R}$.
- *Negative jump:* Outside $[x_{-1}, x_1]$, $H > 1$, so the positive contribution to $A_+ - A_- = \int_{-\infty}^\infty \frac{H-1}{H^3}\,dx$ is bounded above by
  $$\int_0^\infty \frac{ds}{(1 + \frac{a}{4}s^2)^2} + \int_0^\infty \frac{ds}{(1 + \frac{a}{6}s^2)^2} = \frac{(2 + \sqrt{6})\pi}{4\sqrt{a}} < \frac{4}{\sqrt{a}}$$
  (using $\sqrt{6} < 5/2$ and $\pi < 22/7$: $(2 + 5/2)(22/7)/4 = 99/28 < 4$). On $[0, x_1]$, $H''' \le 0$ implies $H'' \le a$, so $H(x) \le M + \frac{a}{2}x^2$. On $[0, \sqrt{M/a}]$, $H(x) \le \frac{3}{2}M \le \frac{3}{8} < \frac{1}{2}$ (hence $[0, \sqrt{M/a}] \subset [0, x_1]$), so $\frac{1 - H}{H^3} \ge \frac{1/2}{(3M/2)^3} = \frac{4}{27 M^3}$. Thus the negative contribution on $[0, x_1]$ has magnitude at least
  $$\int_0^{\sqrt{M/a}} \frac{1 - H}{H^3}\,dx \ge \frac{4}{27 M^{5/2}\sqrt{a}} \ge \frac{128}{27\sqrt{a}} > \frac{4}{\sqrt{a}},$$
  since $M \le 1/4 \implies M^{5/2} \le 1/32$. Hence $A_+ - A_- < 0$. $\square$

---

## 5. Theorem 5: Forward-Invariant Cone, Global Existence of the Convex-Neck Recursion, and Exact $N^{2/3}$ / $N^{1/3}$ Asymptotics

**Theorem 5.** Define the closed cone
$$\mathcal{K}_6 := \left\{(A, Q) \in (0, \infty)^2 \;:\; Q \ge 4, \quad \frac{Q}{A} \ge 6\right\}.$$

*(a) (Global Existence and Forward Invariance.)* For every $(A, Q) \in \mathcal{K}_6$, there exists $(M, a) \in (0, \infty)^2$ with $M \ge \frac{24}{5} > 4$, $a \in (A, \frac{5}{4}A)$, and $Ma \in \bigl(Q, Q + \frac{\sqrt{5}\,\pi}{2\sqrt{2Q}}\bigr)$ such that $H_2(\cdot; M, a)$ is globally strictly convex on $\mathbb{R}$ ($H_2 \ge M > 1$ everywhere), satisfies the left matching condition
$$(A_-, Q_-)(M, a) = (A, Q),$$
and maps into the cone: $(A_+, Q_+)(M, a) \in \mathcal{K}_6$ with $A_+ > A$ and $Q_+ > Q$. Consequently, starting from any $(A_{j_0}, Q_{j_0}) \in \mathcal{K}_6$, the Beyond Item 2 convex-neck recursion $(A_j, Q_j) = (A_+, Q_+)(M_j, a_j)$ extends globally to an infinite sequence for all $j \ge j_0$.

*(b) (Exact Asymptotic Laws.)* Let $\{(A_j, Q_j)\}_{j \ge 0} \subset \mathcal{K}_6$ be any infinite sequence generated by Part (a) (with $a_j \in (A_{j-1}, \frac{5}{4}A_{j-1})$ and $M_j a_j \in (Q_{j-1}, Q_{j-1} + \frac{\sqrt{5}\,\pi}{2\sqrt{2 Q_{j-1}}})$). Then:
1. $Q_j \to +\infty$, $A_j \to +\infty$, and $M_j \to +\infty$;
2. the offset sequence obeys the exact asymptotic law conjectured in Beyond Item 2 of `PC-90882`:
   $$\lim_{N \to \infty} \frac{Q_N}{N^{2/3}} = \left(\frac{3\pi}{\sqrt{2}}\right)^{2/3};$$
3. the series $\sum_{j=1}^\infty \bigl|\ln(A_j^2/Q_j) - \ln(A_{j-1}^2/Q_{j-1})\bigr|$ converges, and hence the curvature scaling constant
   $$c_\alpha := \lim_{N \to \infty} \frac{A_N}{N^{1/3}} \in (0, \infty)$$
   exists, is finite, and is strictly positive.

### Proof of Theorem 5

**Part (a).** Fix $(A, Q) \in \mathcal{K}_6$ and introduce coordinates $(a, P)$ with $P = Ma$ ($M = P/a$) on the compact rectangle
$$\mathcal{R} := \left[A, \frac{5}{4}A\right] \times \bigl[Q, Q + \Delta\bigr], \qquad \Delta := \frac{\sqrt{5}\,\pi}{2\sqrt{2Q}}.$$
On $\mathcal{R}$, $P \ge Q \ge 4$ and $M = P/a \ge \frac{4}{5}\frac{Q}{A} \ge \frac{24}{5} > 4$. Applying Theorem 4(a) with $\lambda = \frac{4}{5}$:
$$\frac{\pi}{2\sqrt{2}\,\lambda^{1/2}(1-\lambda)} = \frac{5\sqrt{5}\,\pi}{4\sqrt{2}} < 8 = 4^{3/2} \le P^{3/2},$$
since $(\frac{\sqrt{5}\pi}{32\sqrt{2}})^2 < \frac{5(22/7)^2}{2048} = \frac{2420}{100352} < \frac{1}{25} = (\frac{1}{5})^2$ (verified in `verify_certificate.py`). Hence for every $(a, P) \in \mathcal{R}$, $H_2(\cdot; P/a, a)$ is globally strictly convex with $H_2''(x) > \frac{4}{5}a \ge \frac{4}{5}A$ and $H_2(x) \ge 1 + \frac{2}{5}A x^2$ uniformly on $\mathbb{R}$. By continuous dependence of ODE solutions on initial data on compact intervals $[-R, 0]$ and uniform integrability of $(1 + \frac{2}{5}A x^2)^{-k}$ ($k = 1, 2$), the map $F(a, P) := (A_-(P/a, a) - A,\; Q_-(P/a, a) - Q)$ is continuous on $\mathcal{R}$.

Check the boundary signs of $F = (F_1, F_2)$ on $\partial\mathcal{R}$:
- On $a = A$: $A_- < a = A \implies F_1(A, P) < 0$.
- On $a = \frac{5}{4}A$: $A_- > \frac{4}{5}a = A \implies F_1(\frac{5}{4}A, P) > 0$.
- On $P = Q$: $Q_- < P = Q \implies F_2(a, Q) < 0$.
- On $P = Q + \Delta$: since $H_2(x) \ge M + \frac{2}{5}a x^2$ on $(-\infty, 0]$,
  $$P - Q_- = \int_{-\infty}^0 \frac{H_2 - 1}{H_2^2}\,dx < \int_0^\infty \frac{dx}{M + \frac{2}{5}a x^2} = \frac{\sqrt{5}\,\pi}{2\sqrt{2P}} < \frac{\sqrt{5}\,\pi}{2\sqrt{2Q}} = \Delta,$$
  so $Q_- > (Q + \Delta) - \Delta = Q \implies F_2(a, Q + \Delta) > 0$.

By the Poincaré–Miranda theorem on $\mathcal{R}$, there exists $(a, P)$ in the interior of $\mathcal{R}$ with $F(a, P) = (0, 0)$, i.e. $(A_-, Q_-)(P/a, a) = (A, Q)$.

To verify forward invariance $(A_+, Q_+) \in \mathcal{K}_6$: clearly $Q_+ > Q_- = Q \ge 4$. On $x \ge 0$, $H_2(x) \ge M + \frac{a}{2}x^2$, so
$$A_+ - a = \int_0^\infty \frac{H_2 - 1}{H_2^3}\,dx < \frac{\pi}{2\sqrt{2}\,M^{3/2}a^{1/2}} = \frac{\pi a}{2\sqrt{2}\,P^{3/2}} \le \frac{\pi a}{16\sqrt{2}} < \frac{a}{7},$$
since $(\frac{\pi}{16\sqrt{2}})^2 < \frac{(22/7)^2}{512} = \frac{484}{25088} < \frac{1}{49}$ (verified in `verify_certificate.py`). Hence $A_+ < \frac{8}{7}a$, while $A_- = A > \frac{4}{5}a$, so $\frac{A_+}{A_-} < \frac{10}{7}$. By Theorem 4(c) and $M \ge \frac{24}{5}$,
$$\frac{Q_+ - Q_-}{A_+ - A_-} \ge 2(M - 1)\sqrt{\frac{A_-}{A_+}} > 2\left(\frac{24}{5} - 1\right)\sqrt{\frac{7}{10}} = \sqrt{\frac{40432}{1000}} > 6.$$
Since $Q_- \ge 6 A_-$ and $Q_+ - Q_- > 6(A_+ - A_-)$, adding gives $Q_+ > 6 A_+$, so $(A_+, Q_+) \in \mathcal{K}_6$.

**Part (b).** Along any infinite chain in $\mathcal{K}_6$ from Part (a), set $\Delta Q_j := Q_j - Q_{j-1}$ and $\Delta A_j := A_j - A_{j-1}$.

*Step 1 ($Q_N = \Theta(N^{2/3})$).* From Theorem 4(c), $M_j \ge 24/5$, $Q_{j-1} < M_j a_j < Q_j$, $a_j / A_{j-1} \in (1, 5/4)$, and $A_j / a_j \in (1, 8/7)$, there exist explicit constants $0 < c_1 < c_2$ such that
$$\frac{c_1}{\sqrt{Q_j}} \le \Delta Q_j \le \frac{c_2}{\sqrt{Q_{j-1}}} \qquad \forall j \ge 1.$$
Since $Q_{j-1} \ge 4$, $Q_j / Q_{j-1} \le 1 + c_2 / 8$ is uniformly bounded. By the Mean Value Theorem, $Q_j^{3/2} - Q_{j-1}^{3/2} = \frac{3}{2}\xi_j^{1/2}\Delta Q_j$ with $\xi_j \in (Q_{j-1}, Q_j)$, which is therefore bounded above and below by positive constants $0 < c_3 \le Q_j^{3/2} - Q_{j-1}^{3/2} \le c_4$. Summing over $j = 1, \dots, N$ yields $Q_N = \Theta(N^{2/3})$, $\Delta Q_j = \Theta(j^{-1/3})$, and $Q_j / Q_{j-1} = 1 + O(j^{-1})$.

*Step 2 ($A_j / A_{j-1} = 1 + O(j^{-1})$ and $M_j \to +\infty$).* By Theorem 4(c), $\Delta A_j \le \frac{\pi}{2\sqrt{2}\,M_j^{3/2}}(\frac{1}{\sqrt{A_{j-1}}} + \frac{1}{\sqrt{a_j}}) = O(A_{j-1} Q_{j-1}^{-3/2}) = O(j^{-1}) A_{j-1}$, so $A_j / A_{j-1} = 1 + O(j^{-1})$, $a_j / A_{j-1} = 1 + O(j^{-1})$, and $A_j / a_j = 1 + O(j^{-1})$. From Theorem 4(c) and $M_j = (M_j a_j)/a_j > Q_{j-1}/a_j$,
$$\frac{\Delta A_j}{A_{j-1}} \le \frac{\Delta Q_j}{Q_{j-1}} \cdot \frac{Q_{j-1}}{A_{j-1}} \cdot \frac{1}{2(M_j - 1)}\sqrt{\frac{A_j}{A_{j-1}}} \le \frac{\Delta Q_j}{Q_{j-1}} \cdot \frac{1}{2}\frac{a_j}{A_{j-1}}\frac{M_j}{M_j - 1}\sqrt{\frac{A_j}{A_{j-1}}}.$$
Since $M_j \ge 24/5$ ($\frac{M_j}{M_j-1} \le \frac{24}{19}$) and $a_j/A_{j-1}, A_j/A_{j-1} \to 1$, for all sufficiently large $j \ge j_1$ the prefactor is at most $\frac{7}{8}$, whence $\ln(A_j/A_{j-1}) \le \frac{7}{8}\ln(Q_j/Q_{j-1}) + O(j^{-2})$. Summing yields $A_N \le C Q_N^{7/8}$, so $M_N > Q_{N-1}/a_N \ge c Q_N^{1/8} = \Omega(N^{1/12}) \to +\infty$.

*Step 3 (Exact $N^{2/3}$ law for $Q_N$).* Since $M_j \to +\infty$, $a_j/A_{j-1} \to 1$, $A_j/a_j \to 1$, and $M_j a_j / Q_j \to 1$, the two-sided bound of Theorem 4(c) gives $\Delta Q_j = \frac{\pi\sqrt{2}}{\sqrt{Q_j}}(1 + o(1))$, hence $Q_j^{3/2} - Q_{j-1}^{3/2} = \frac{3\pi}{\sqrt{2}}(1 + o(1))$. By Cesàro summation, $\lim_{N\to\infty} Q_N / N^{2/3} = (3\pi/\sqrt{2})^{2/3}$.

*Step 4 (Bootstrap to $M_j = \Omega(j^{4/15})$ and existence of $c_\alpha$).* Since $M_j \to +\infty$, the prefactor in Step 2 tends to $\frac{1}{2}$, so for all $j \ge j_2$ it is at most $\frac{3}{5}$, giving $A_N \le C Q_N^{3/5}$ and $M_N \ge c Q_N^{2/5} = \Omega(N^{4/15})$. From the two-sided ratio bound of Theorem 4(c),
$$\frac{1 - M_j^{-1}}{2 M_j}\sqrt{\frac{A_{j-1}}{A_j}} \le \frac{\Delta A_j}{\Delta Q_j} \le \frac{1}{2(M_j - 1)}\sqrt{\frac{A_j}{A_{j-1}}}.$$
Substituting $M_j = \frac{Q_{j-1}}{A_{j-1}}(1 + O(j^{-1}))$ and $\frac{\Delta Q_j}{Q_{j-1}} = O(j^{-1})$ yields
$$2\frac{\Delta A_j}{A_{j-1}} - \frac{\Delta Q_j}{Q_{j-1}} = O\left(\frac{1}{j M_j} + \frac{1}{j^2}\right) = O\bigl(j^{-19/15}\bigr).$$
Using $\ln(1 + t) = t + O(t^2)$ with $t = O(j^{-1})$ gives
$$\left|\ln\frac{A_j^2}{Q_j} - \ln\frac{A_{j-1}^2}{Q_{j-1}}\right| = O\bigl(j^{-19/15}\bigr).$$
Since $\frac{19}{15} > 1$, the telescoping series converges absolutely, so $L := \lim_{N\to\infty} \ln(A_N^2 / Q_N) \in \mathbb{R}$ exists. Consequently,
$$\lim_{N\to\infty} \frac{A_N}{N^{1/3}} = e^{L/2}\left(\frac{3\pi}{\sqrt{2}}\right)^{1/3} \in (0, \infty),$$
and *a posteriori* $M_N = \Theta(N^{1/3})$ (so the step error is $O(j^{-4/3})$). $\square$

---

## 6. What Remains Open

The following parts of `PC-90882` remain **OPEN** and are not claimed by this submission:
1. **Milestone 1 / (E-mono):** Existence of a monotone solution $(\Gamma, h_\infty, u, p)$ of the full axisymmetric free-boundary Stokes PDE for all $\mathrm{Ca} \in (0, \mathrm{Ca}_0)$ with $h_\infty(\mathrm{Ca}) / (3\mathrm{Ca})^{2/3} \to \kappa$ (and certifying both monotonicity conditions along the entire interface, including far along the film).
2. **Milestone 2 / (L-mono):** A priori proof that every sequence of monotone thin-film solutions of the full free-boundary Stokes PDE with $\mathrm{Ca}_n \to 0^+$ and $h_n \to 0$ satisfies $h_n / (3\mathrm{Ca}_n)^{2/3} \to \kappa$ (or an explicit disproof).
3. **Beyond Item 1:** Dropping the hypothesis $h_n \to 0$ in (L-mono).
4. **Beyond Item 2 (remaining parts):** Uniqueness of $(M_j, a_j)$ at each step, certifying the initial steps $j = 1, 2, 3$ entering $\mathcal{K}_6$ from $(A_0, Q_0) = (\kappa, \kappa\beta)$, and constructing/classifying the corresponding $N$-collar solutions of the full free-boundary Stokes PDE.

---

## References

1. F. P. Bretherton, "The motion of long bubbles in tubes", *J. Fluid Mech.* **10**, 166–188 (1961), doi:10.1017/S0022112061000160.
2. P. Favreau, A. Duchesne, F. Zoueshtiagh, and M. Baudoin, "Motion of long levitating drops in tubes in an anti-Bretherton configuration", *Phys. Rev. Lett.* **125**, 194501 (2020), doi:10.1103/PhysRevLett.125.194501, arXiv:2002.12839v1.
3. L. Landau and B. Levich, "Dragging of a liquid by a moving plate", *Acta Physicochim. URSS* **17**, 42–54 (1942); reprinted in *Dynamics of Curved Fronts* (Academic Press, 1988), pp. 141–153, doi:10.1016/B978-0-08-092523-3.50016-2.
4. G. Leoni and I. Tice, "Traveling wave solutions to the free boundary incompressible Navier–Stokes equations", *Comm. Pure Appl. Math.* **76**, 2474–2576 (2023), doi:10.1002/cpa.22084, arXiv:1912.10091.
5. M. Günther and G. Prokert, "A justification for the thin film approximation of Stokes flow with surface tension", *J. Differential Equations* **245**, 2802–2845 (2008), doi:10.1016/j.jde.2008.03.021.
6. L. Giacomelli and F. Otto, "Rigorous lubrication approximation", *Interfaces Free Bound.* **5**, 483–529 (2003), doi:10.4171/ifb/88.
7. E. A. Coddington and N. Levinson, *Theory of Ordinary Differential Equations* (McGraw–Hill, 1955) (for the unstable manifold theorem).
8. C. Miranda, "Un'osservazione su un teorema di Brouwer", *Boll. Un. Mat. Ital.* (2) **3**, 5–7 (1940) (for the Poincaré–Miranda theorem).
