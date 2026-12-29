# PC-91243: Non-Circular Solid-Angle Ceiling, Sub-Taylor Tip Rigidity, and Subcritical Symmetry Breaking of the Charged Convex Drop

## 1. Problem Formulation and Main Results

Let $\mathcal{K}_{\pi/3}$ denote the class of compact convex bodies $K \subset \mathbb{R}^3$ with Lebesgue volume $|K| = \pi/3$. For any finite dimensionless charge $Q > 0$, consider the conducting-drop energy functional
$$
F_Q(K) = P(K) + Q^2 I(K), \qquad
P(K) = \mathcal{H}^2(\partial K), \qquad
I(K) = \min_{\mu \in \mathcal{P}(K)} \iint \frac{d\mu(x)\,d\mu(y)}{|x-y|} = \frac{1}{\operatorname{Cap}(K)},
$$
where $\mathcal{P}(K)$ is the set of Borel probability measures supported on $K$ and $\operatorname{Cap}(K)$ is the Newtonian capacity of $K$ normalized so that $\operatorname{Cap}(B_R) = R$. A boundary point $x \in \partial K$ is a **pointed tip** if the closed tangent cone
$$
C_x = \overline{\bigcup_{s > 0} s(K - x)}
$$
contains no straight line. Equivalently, there exist a unit vector $e_* \in S^2$ and $\beta > 0$ such that $e_* \cdot z \ge \beta |z|$ for all $z \in C_x$.

In the baseline analysis of Zhang and Cui (pinned commit `1493f1277952d5e212ff244cc4e0d95d7a96266c`), it was proved that:
1. At any pointed tip $x \in \partial K$ of a global minimizer $K$, the first Dirichlet eigenvalue of $-\Delta_{S^2}$ on $\Lambda = S^2 \setminus C_x$ satisfies $\lambda_1(\Lambda) \le 3/4$ (giving $\theta \le \theta_* \in (49.29008929210^\circ, 49.29008929211^\circ)$ for circular cones, verified via `python-flint`);
2. As $Q \to \infty$, anisotropically rescaled global minimizers converge to a single circular cone with a unit disk base.

In this work we present four theorems with exact rational certificates, building on the baseline and, for the prolate-spheroid part of Theorem 3, on the known results cited there:

- **Theorem 1 (Universal Non-Circular Solid-Angle Ceiling, Polyhedral Cone Exclusions, and 20-Digit Pure-Python Rational Certificate).** At every pointed tip $x \in \partial K$ of any global minimizer $K$ at any finite $Q > 0$ -- with **no circularity or symmetry assumption** -- the solid angle $\Omega(C_x) = \mathcal{H}^2(C_x \cap S^2)$ satisfies
  $$
  \Omega(C_x) \le \Omega_* := 2\pi(1 - \cos\theta_*) \in (2.185106294997436, 2.185106294997437)\text{ sr},
  $$
  with equality if and only if $C_x$ is congruent to the circular Taylor cone of half-angle $\theta_*$. Here $\theta_*$ is certified to 20 decimal digits in pure-Python exact rational arithmetic:
  $$
  \theta_* \in (49.290089292100007080^\circ, 49.290089292100007081^\circ), \qquad
  \cos\theta_* \in (0.65222953196994067234, 0.65222953196994067236).
  $$
  We deduce explicit closed-form exclusions for non-circular rectangular pyramids and regular $n$-gonal pyramids ($n = 3, 4, 6$).

- **Theorem 2 (Rigidity of Strictly Sub-Taylor Pointed Tips under Axisymmetry or Two-Sided Power-Law Detachment).** Suppose $K$ is a global minimizer of $F_Q$ at any finite $Q > 0$, and $x \in \partial K$ is a pointed tip with strictly sub-Taylor exterior eigenvalue $\lambda_1(S^2 \setminus C_x) < 3/4$.
  - **(a) Axisymmetric Rigidity:** If $K$ is locally axisymmetric around an axis $e \in \operatorname{int}(C_x)$ near $x$ (with no smoothness assumption beyond convexity), then $\partial K$ **must contain a non-degenerate straight conical frustum** $C_x \cap B_{r_0}(x)$ ($r_0 > 0$). Equivalently, every non-conical pointed tip of an axisymmetric global minimizer has **exact** half-angle $\theta = \theta_*$.
  - **(b) General 3D Power-Law Rigidity (No Symmetry):** Without any symmetry assumption, if $K$ detaches from $C_x$ in graph coordinates $e \cdot z = g(y)$ with two-sided power-law bounds $c_1 |y|^{1+\alpha} \le g(y) - g_0(y) \le c_2 |y|^{1+\alpha}$ ($\alpha > 0$, $0 < c_1 \le c_2$) near $x$, then necessarily $\lambda_1(S^2 \setminus C_x) = 3/4$ **exactly**.

- **Theorem 3 (Exact Rayleigh Instability Threshold, Analytic Subcriticality, Certified Prolate-Spheroid Bound, and Affine Virial Identity).** The existence of a prolate-spheroid transition below the Rayleigh charge is a known result: Kantor and Kardar (arXiv:cond-mat/9409003, 1994, Appendix B) report that, within the family of spheres and prolate spheroids, an elongated spheroid becomes the global minimum above $0.899$ of the Rayleigh value of $Q^2$, and they credit Ailam and Gallily (1962) with the earlier observation of a local minimum below the Rayleigh limit. In our normalization this ratio is $0.899\cdot 2\pi$, consistent with the value near $5.649$ below. The additions here are the exact series coefficients of this ratio and the exact rational certification at $e=189/200$. For the ball $B_R \in \mathcal{K}_{\pi/3}$ ($R = 4^{-1/3}$), the exact second-variation stability threshold for volume-preserving spherical harmonic mode $\ell \ge 2$ is $Q_\ell^2 = \frac{\ell + 2}{2}\pi$, with first unstable mode $\ell = 2$ at $Q_{\mathrm{Rayleigh}}^2 = 2\pi$. Along the 1-parameter family of volume-normalized prolate spheroids $E_e$ ($e \in (0,1)$), the critical charge ratio $Q_{\mathrm{sph}}^2(e) = (P(E_e)-P(B_R))/(I(B_R)-I(E_e))$ satisfies the exact expansion
  $$
  \frac{Q_{\mathrm{sph}}^2(e)}{2\pi} = 1 - \frac{2}{21} e^2 - \frac{59}{2646} e^4 - \frac{7330}{916839} e^6 + O(e^8),
  $$
  proving strict subcriticality of the Rayleigh bifurcation. At the exact rational eccentricity $e = 189/200$, exact rational interval arithmetic certifies
  $$
  Q_{\mathrm{ball}}^2 \le Q_{\mathrm{sph}}^2\!\left(\frac{189}{200}\right) \in (5.649028358648, 5.649028358649) < 2\pi = Q_{\mathrm{Rayleigh}}^2,
  $$
  so this certifies the known conclusion that the ball ceases to be a global minimizer strictly below the Rayleigh threshold. We also derive the exact 3-axis volume-preserving affine virial identity for all global minimizers.

- **Theorem 4 (Exact Rational Certification of the Large-Charge Selection Functional).** We certify the axial variance functional $V(a) = \frac{\pi^2}{3} - 4\ln(a)\ln(1-a)$ and its cone-versus-double-cone energy-splitting gap $\Delta V = V(0) - V(1/2) = 4(\ln 2)^2 \in (1.9218120556728, 1.9218120556729)$ in 100% exact rational arithmetic, replacing the floating-point quadrature check of the baseline.

---

## 2. Proof of Theorem 1 (Non-Circular Solid-Angle Ceiling and Polyhedral Exclusions)

### 2.1. Spherical Faber-Krahn Bound

Let $x \in \partial K$ be a pointed tip of a global minimizer $K$ of $F_Q$, with closed tangent cone $C = C_x$ and open spherical complement $\Lambda = S^2 \setminus C$. By the cut-and-transfer theorem (Zhang and Cui, Theorem 1), $\lambda_1(\Lambda) \le 3/4$.

Let $\Omega(C) = \mathcal{H}^2(C \cap S^2) \in (0, 2\pi)$ be the solid angle of $C$, so that $\mathcal{H}^2(\Lambda) = 4\pi - \Omega(C)$. Let $B^*_{\Lambda} \subset S^2$ be the open geodesic spherical cap of the same spherical area $\mathcal{H}^2(B^*_{\Lambda}) = \mathcal{H}^2(\Lambda)$. Its angular radius $\pi - \theta_{\mathrm{eq}}$ satisfies
$$
2\pi(1 - \cos\theta_{\mathrm{eq}}) = \Omega(C).
$$
By Sperner's spherical symmetrization theorem (Sperner 1973, Math. Z. 134, 317-328), the spherical Dirichlet rearrangement of the positive first eigenfunction $\phi \in H_0^1(\Lambda)$ preserves the $L^2(S^2)$ norm and does not increase the Dirichlet energy $\int_{S^2} |\nabla_{S^2} \phi|^2\,d\mathcal{H}^2$. Therefore,
$$
\lambda_1(B^*_{\Lambda}) \le \lambda_1(\Lambda) \le \frac{3}{4}.
$$
Now let $\theta_* \in (0, \pi/2)$ be the unique root of $P_{1/2}(-\cos\theta_*) = 0$, where $P_{1/2}$ is the Legendre function of degree $1/2$. On the spherical cap $B_{\pi - \theta_*}$ of angular radius $\pi - \theta_*$ centered at the south pole, $\psi \mapsto P_{1/2}(\cos\psi)$ is positive on $[0, \pi - \theta_*)$, vanishes on $\partial B_{\pi - \theta_*}$, and solves $-\Delta_{S^2} u = \frac{3}{4} u$, hence $\lambda_1(B_{\pi - \theta_*}) = 3/4$. By strict domain monotonicity of the first Dirichlet eigenvalue of spherical caps, $\lambda_1(B^*_{\Lambda}) \le 3/4 = \lambda_1(B_{\pi - \theta_*})$ implies $\pi - \theta_{\mathrm{eq}} \ge \pi - \theta_*$, i.e., $\theta_{\mathrm{eq}} \le \theta_*$, and hence
$$
\Omega(C) = 2\pi(1 - \cos\theta_{\mathrm{eq}}) \le 2\pi(1 - \cos\theta_*) =: \Omega_*.
$$
Equality $\Omega(C) = \Omega_*$ forces $\lambda_1(\Lambda) = \lambda_1(B^*_{\Lambda}) = 3/4$, which by the equality case of spherical symmetrization holds if and only if $\Lambda$ is a spherical cap of radius $\pi - \theta_*$, i.e., $C$ is congruent to the circular Taylor cone of half-angle $\theta_*$.

Moreover, if $C$ contains a circular cone of half-angle $\theta_{\mathrm{in}}$ (the spherical inradius of $C \cap S^2$), then $\Lambda$ is contained in a spherical cap of radius $\pi - \theta_{\mathrm{in}}$, so domain monotonicity immediately yields $\theta_{\mathrm{in}} \le \theta_*$.

### 2.2. Exact Rational Certification of $\theta_*$ and $\Omega_*$

Write $x = (1 + \cos\theta)/2 \in (0, 1)$. The hypergeometric representation of $P_{1/2}(-\cos\theta) = {}_2F_1(-1/2, 3/2; 1; x)$ is
$$
P_{1/2}(-\cos\theta) = \sum_{k=0}^{\infty} u_k(x), \qquad u_0 = 1, \qquad
u_k = u_{k-1} \, x \, \frac{(2k-3)(2k+1)}{4k^2} \quad (k \ge 1).
$$
For $k = 1$, $u_1 = -\frac{3}{4} x < 0$. For every $k \ge 2$, the multiplier satisfies
$$
0 < \frac{(2k-3)(2k+1)}{4k^2} = \frac{4k^2 - 4k - 3}{4k^2} < 1,
$$
so $u_k < 0$ for all $k \ge 1$ and $0 < |u_k| < |u_n| x^{k-n}$ for all $k > n \ge 1$. Consequently:
1. $x \mapsto P_{1/2}(-(2x-1))$ is strictly decreasing on $(0, 1)$, so $\theta \mapsto P_{1/2}(-\cos\theta)$ is strictly increasing on $(0, \pi/2)$.
2. For every $n \ge 2$, the exact tail satisfies
   $$
   \frac{u_n(x)\,x}{1 - x} < \sum_{k=n+1}^{\infty} u_k(x) < 0.
   $$
Evaluating this bracket with exact outward-rounded rational arithmetic (`fractions.Fraction`) at $n = 320$ together with Machin's formula $\pi = 16\arctan(1/5) - 4\arctan(1/239)$ and the alternating Taylor series for $\cos\theta$ certifies (`verify_certificate.py`, Block 2):
$$
x_* \in (0.82611476598497033617, 0.82611476598497033618),
$$
$$
\cos\theta_* \in (0.65222953196994067234, 0.65222953196994067236),
$$
$$
\theta_* \in (49.290089292100007080^\circ, 49.290089292100007081^\circ),
$$
$$
\Omega_* \in (2.185106294997436, 2.185106294997437)\text{ sr}, \qquad
\frac{\Omega_*}{4\pi} \in (0.1738852340150, 0.1738852340151).
$$

### 2.3. Closed-Form Non-Circular Polyhedral Cone Exclusions

1. **Rectangular pyramids:** Consider the convex polyhedral cone $C_{t_1, t_2} = \{(x_1, x_2, x_3) : |x_1| \le t_1 x_3,\ |x_2| \le t_2 x_3,\ x_3 \ge 0\}$ with $t_1, t_2 > 0$. Integrating the solid-angle element $(1 + u^2 + v^2)^{-3/2}\,du\,dv$ over $[-t_1, t_1] \times [-t_2, t_2]$ gives the exact closed form
   $$
   \Omega(C_{t_1, t_2}) = 4 \arctan\!\left(\frac{t_1 t_2}{\sqrt{1 + t_1^2 + t_2^2}}\right)
   = 4 \arcsin\!\left(\frac{t_1 t_2}{\sqrt{(1 + t_1^2)(1 + t_2^2)}}\right).
   $$
   By Theorem 1, $C_{t_1, t_2}$ is unconditionally excluded as a tangent cone whenever $\Omega(C_{t_1, t_2}) > \Omega_*$. In `verify_certificate.py`, we certify exclusion for $(t_1, t_2) \in \{(21/20, 21/20), (11/10, 11/10), (2, 4/5), (3/2, 9/10), (3, 7/10), (5/4, 1)\}$, while confirming that the right square pyramid $(1, 1)$ has $\Omega = 2\pi/3 < \Omega_*$.

2. **Regular $n$-gonal pyramids ($n \ge 3$):** Let each of the $n$ lateral faces make angle $\alpha \in (0, \pi/2)$ with the central axis $e$, so the outer unit face normals are $n_j = (\cos\alpha\cos\frac{2\pi j}{n}, \cos\alpha\sin\frac{2\pi j}{n}, -\sin\alpha)$. Adjacent normals satisfy $n_j \cdot n_{j+1} = 1 - 2\cos^2\alpha\sin^2(\pi/n)$, so the exterior dihedral angle is $\pi - \phi = 2\arcsin(\cos\alpha\sin(\pi/n))$. By Girard's spherical excess theorem on the spherical $n$-gon $C \cap S^2$,
   $$
   \Omega_n(\alpha) = n\phi - (n-2)\pi = 2\pi - 2n\arcsin\!\left(\cos\alpha\sin\frac{\pi}{n}\right).
   $$
   Exact rational interval verification excludes, for example, regular triangular pyramids with $\cos\alpha = 1/2$ and $\cos\alpha = 5/8$, regular square pyramids with $\cos\alpha = 3/5$, and regular hexagonal pyramids with $\cos\alpha = 3/5$. $\square$

---

## 3. Proof of Theorem 2 (Rigidity of Strictly Sub-Taylor Pointed Tips)

Translate the pointed tip $x$ to $0 \in \partial K$. Let $C = C_0$, $\Lambda = S^2 \setminus C$, and suppose
$$
\lambda_1(\Lambda) = \sigma(\sigma + 1) < \frac{3}{4}, \qquad \text{so } 0 < \sigma < \frac{1}{2}.
$$
Let $\phi \in H_0^1(\Lambda) \cap C^\infty(\Lambda)$ be the positive first Dirichlet eigenfunction normalized by $\max_{\Lambda} \phi = 1$. Let $u(z) = U(z)/I(K)$ be the capacitary potential of $K$ ($u = 1$ on $K$, $\Delta u = 0$ on $\mathbb{R}^3 \setminus K$, $u(z) \to 0$ as $|z| \to \infty$), and set $v(z) = 1 - u(z)$.

### Lemma 2.1 (Interior Dual-Cone Axis)
*For every pointed closed convex cone $C \subset \mathbb{R}^3$ with nonempty interior, $\operatorname{int}(C) \cap \operatorname{int}(C^*) \neq \emptyset$, where $C^* = \{w \in \mathbb{R}^3 : w \cdot z \ge 0\ \forall z \in C\}$.*

**Proof.** Since $C$ is pointed, $D := C \cap S^2$ lies inside an open hemisphere, so the minimal enclosing geodesic cap $B_{\theta_{\mathrm{out}}}(e_c) \supset D$ has radius $\theta_{\mathrm{out}} < \pi/2$. For every $z \in C$, $e_c \cdot z \ge (\cos\theta_{\mathrm{out}})|z| > 0$, so $e_c \in \operatorname{int}(C^*)$. By spherical convexity of $D$, the circumcenter $e_c$ of the minimal enclosing cap lies in the spherical convex hull of the contact points $D \cap \partial B_{\theta_{\mathrm{out}}}(e_c) \subset D$, hence $e_c \in C$. Since $\operatorname{int}(C^*)$ is open and $\operatorname{int}(C) \neq \emptyset$, a sufficiently small perturbation of $e_c$ into $\operatorname{int}(C)$ lies in $\operatorname{int}(C) \cap \operatorname{int}(C^*)$. $\square$

Fix $e \in \operatorname{int}(C) \cap \operatorname{int}(C^*) \cap S^2$ (in the axisymmetric case of Theorem 2(a), the symmetry axis $e$ automatically lies in $\operatorname{int}(C) \cap \operatorname{int}(C^*)$). Thus there exist $\delta_0 \in (0, \pi/2)$ and $\beta \in (0, 1)$ such that $B_{\delta_0}(e) \subset C \cap S^2$ and $e \cdot z \ge \beta |z|$ for all $z \in C$.

### Lemma 2.2 (Uniform Hopf Lower Bound for $\phi$ on $\Lambda$)
*There exists $c_0 > 0$ (depending only on $C$) such that $\phi(\omega) \ge c_0 \operatorname{dist}_{S^2}(\omega, \partial\Lambda)$ for all $\omega \in \Lambda$.*

**Proof.** At every boundary point $\omega_0 \in \partial\Lambda = \partial(C \cap S^2)$, let $\{n \cdot z = 0\}$ ($|n| = 1$) be a supporting hyperplane to $C$ with $C \subset \{n \cdot z \le 0\}$. Then the open hemisphere $H_n = \{\omega \in S^2 : n \cdot \omega > 0\}$ is contained in $\Lambda$ and touches $\partial\Lambda$ at $\omega_0$. Since $n \cdot \omega \le 0$ on $C \cap S^2$, we have $\operatorname{dist}_{S^2}(n, \partial\Lambda) \ge \pi/2$, so $\overline{B_{\pi/4}(n)} \subset \{\omega \in \Lambda : \operatorname{dist}_{S^2}(\omega, \partial\Lambda) \ge \pi/4\} \Subset \Lambda$. By positivity and continuity of $\phi$ on $\Lambda$,
$$
m_1 := \inf\{\phi(\omega) : \omega \in \Lambda,\ \operatorname{dist}_{S^2}(\omega, \partial\Lambda) \ge \pi/4\} > 0.
$$
On the spherical annulus $A_n = H_n \setminus \overline{B_{\pi/4}(n)}$ (colatitude $\theta = \arccos(n \cdot \omega) \in (\pi/4, \pi/2)$ from $n$), define
$$
b_n(\omega) := \frac{m_1}{\ln(1 + \sqrt{2})} \ln\cot\frac{\theta}{2}.
$$
Since $\Delta_{S^2}(\ln\cot(\theta/2)) = \frac{1}{\sin\theta}\frac{d}{d\theta}(\sin\theta \cdot (-\csc\theta)) = 0$, $b_n$ is harmonic on $A_n$, while $\Delta_{S^2} \phi = -\lambda_1 \phi \le 0$, so $\phi - b_n$ is superharmonic on $A_n$. On $\theta = \pi/2$ we have $b_n = 0 \le \phi$, and on $\theta = \pi/4$ we have $\cot(\pi/8) = 1 + \sqrt{2}$, so $b_n = m_1 \le \phi$. By the maximum principle, $\phi \ge b_n$ on $A_n$. For $t = \cos\theta \in (0, 1)$, $\ln\cot(\theta/2) = \frac{1}{2}\ln\frac{1+t}{1-t} = \operatorname{artanh}(t) \ge t = n \cdot \omega$. Hence for any $\omega \in \Lambda$ with $d := \operatorname{dist}_{S^2}(\omega, \partial\Lambda) < \pi/4$, taking $\omega_0 \in \partial\Lambda$ closest to $\omega$ and the supporting normal $n$ along the geodesic $\omega_0 \to \omega$ yields $n \cdot \omega = \sin d \ge \frac{2}{\pi} d$, giving $\phi(\omega) \ge c_0 d$ with $c_0 = \frac{2 m_1}{\pi \ln(1+\sqrt{2})} > 0$ (and adjusting $c_0$ for $d \ge \pi/4$ via $m_1$). $\square$

### Lemma 2.3 (Exterior Potential Lower Bound)
*Suppose $K \cap \partial C = \{0\}$ (i.e., $\partial K$ contains no non-degenerate line segment $[0, y]$ starting at $0$). Fix $R > 0$. Then there exists $c_2 > 0$ such that for all $r \in (0, R]$ and $\omega \in \Lambda$,*
$$
1 - u(r\omega) = v(r\omega) \ge c_2 r^\sigma \operatorname{dist}_{S^2}(\omega, \partial\Lambda).
$$

**Proof.** Since $K \cap \partial C = \{0\}$, the compact set $\partial B_R \cap \overline{\mathbb{R}^3 \setminus C}$ is disjoint from $K$. Because $v > 0$ on $\mathbb{R}^3 \setminus K$ and $v$ is continuous, $m_R := \min_{\omega \in \overline{\Lambda}} v(R\omega) > 0$. On the truncated exterior cone $W_R = \{r\omega : 0 < r < R,\ \omega \in \Lambda\} \subset \mathbb{R}^3 \setminus K$, both $v$ and $w(r\omega) := m_R (r/R)^\sigma \phi(\omega)$ are harmonic. On $\partial C \cap B_R$ we have $w = 0 \le v$; at $r = 0$, $w(0) = 0 = v(0)$; and on $\partial B_R \cap \Lambda$, $w(R\omega) = m_R \phi(\omega) \le m_R \le v(R\omega)$. By the maximum principle, $v \ge w$ on $W_R$, and Lemma 2.2 yields the claim with $c_2 = c_0 m_R R^{-\sigma}$. $\square$

### Lemma 2.4 (Outward Convex-Hull Area and Volume Bounds)
*For $h > 0$, define the outward spike perturbation $K_h^+ := \operatorname{conv}(K \cup \{-h e\})$. Let $r_{\max}(h) := \sup\{|y| : y \in \partial K \text{ is visible from } -he\}$ (so $\partial K_h^+ \setminus \partial K$ is a cone with apex $-he$ over a shadow boundary contained in $\overline{B_{r_{\max}(h)}}$). Then:*
1. $P(K_h^+) - P(K) \le 4 h\, r_{\max}(h)$.
2. $3\,|K_h^+ \setminus K| \le h\,\mathcal{H}^2(\partial K_h^+ \setminus \partial K) \le 4\pi h\,(r_{\max}(h) + h)^2$.

**Proof.**
1. By Cauchy's surface area formula, $P(L) = \frac{1}{\pi} \int_{S^2} \operatorname{Area}(\pi_u(L))\,d\mathcal{H}^2(u)$ where $\pi_u$ is orthogonal projection onto $u^\perp$. For each $u \in S^2$, set $A = \pi_u(K)$ and $p = \pi_u(-he)$, so $0 \in A$, $|p| \le h$, and $\pi_u(K_h^+) = \operatorname{conv}(A \cup \{p\})$. If $p \in A$ the area difference is $0$. If $p \notin A$, the two tangent lines from $p$ to $A$ touch $\partial A$ at points $a_1, a_2$ whose lifts $y_1, y_2 \in \partial K$ have supporting planes separating $K$ from $-he$, hence are visible from $-he$, so $|a_i| \le |y_i| \le r_{\max}(h)$. Since $0, a_1, a_2 \in A$, the region $\operatorname{conv}(A \cup \{p\}) \setminus A$ is contained in $\triangle(p, a_1, a_2) \setminus \triangle(0, a_1, a_2)$ when $0 \in \triangle(p, a_1, a_2)$ (giving area $\le \operatorname{Area}(\triangle(p,0,a_1)) + \operatorname{Area}(\triangle(p,0,a_2)) \le \frac{1}{2}|p|(|a_1|+|a_2|) \le h r_{\max}(h)$), or else $[p,0]$ crosses $[a_1,a_2]$ at some point $m$ with $|p-m| \le |p| \le h$, giving $\operatorname{Area}(\triangle(p,a_1,a_2)) \le \frac{1}{2}|p-m|(|a_1|+|a_2|) \le h r_{\max}(h)$. Integrating over $S^2$ (area $4\pi$) and dividing by $\pi$ yields $P(K_h^+) - P(K) \le 4 h r_{\max}(h)$.
2. Apply the divergence theorem to $F(z) = z$ on $U = K_h^+ \setminus K$, whose boundary consists of $S_h^+ = \partial K_h^+ \setminus \partial K$ (outer normal $\nu$) and $S_h = \partial K \setminus \partial K_h^+$ (outer normal to $K$ is $\nu$, pointing into $U$):
   $$
   3|K_h^+ \setminus K| = \int_{S_h^+} z \cdot \nu\,dS - \int_{S_h} z \cdot \nu\,dS.
   $$
   Since $S_h^+$ is ruled by segments from $-he$, every supporting plane at $z \in S_h^+$ contains $-he$, so $(z + he) \cdot \nu = 0$, hence $z \cdot \nu = -h(e \cdot \nu) \le h$. Since $0 \in K$ and $K$ is convex, $z \cdot \nu \ge 0$ on $S_h$. Thus $3|K_h^+ \setminus K| \le h\,\mathcal{H}^2(S_h^+)$. Finally, $S_h^+$ is part of the boundary of the convex set $\operatorname{conv}((K \cap \overline{B_{r_{\max}(h)}}) \cup \{-he\}) \subset \overline{B_{r_{\max}(h) + h}}$, whose surface area is at most $4\pi(r_{\max}(h) + h)^2$. $\square$

### Lemma 2.5 (Exact $\dot{H}^1$ Capacity Gain Lower Bound)
*Write $z = (y, t)$ with $y \in e^\perp \cong \mathbb{R}^2$ and $t = e \cdot z$. Near $0$, $\partial K$ is the graph $t = g(y)$ and $\partial C$ is the graph $t = g_0(y)$ (positively $1$-homogeneous, $c_-|y| \le g_0(y) \le c_+|y|$). For each $\omega \in S^1$, set $\psi_\omega(\rho) := g(\rho\omega) - g_0(\rho\omega)$, which is convex in $\rho \ge 0$ with $\psi_\omega(0) = \psi_\omega'(0^+) = 0$. Define the directional horizon $\rho_h(\omega) := \sup\{s \in (0, r_0] : s\psi_{\omega,-}'(s) - \psi_\omega(s) \le h\}$ (where $r_0>0$ is a local radius on which the graphs are defined) and*
$$
\rho_1(\omega) := \rho_h(\omega)\,\frac{h}{\psi_\omega(\rho_h(\omega)) + h}.
$$
*If $K \cap \partial C = \{0\}$, then there exists $c_6 > 0$ (independent of $h$) such that for all sufficiently small $h > 0$,*
$$
4\pi\big(\operatorname{Cap}(K_h^+) - \operatorname{Cap}(K)\big) \ge \frac{c_6}{2\sigma}\,h \int_{S^1} \left(\Big(\tfrac{1}{2}\rho_1(\omega)\Big)^{2\sigma} - h^{2\sigma}\right)_+ d\omega.
$$

**Proof.** Let $u_h$ be the capacitary potential of $K_h^+ \supset K$. Since $u_h - u \in \dot{H}_0^1(\mathbb{R}^3 \setminus K)$ and $\Delta u = 0$ on $\mathbb{R}^3 \setminus K$, integration by parts gives the exact orthogonality identity
$$
4\pi\big(\operatorname{Cap}(K_h^+) - \operatorname{Cap}(K)\big) = \int_{\mathbb{R}^3} |\nabla u_h|^2\,dx - \int_{\mathbb{R}^3} |\nabla u|^2\,dx = \int_{\mathbb{R}^3} |\nabla(u_h - u)|^2\,dx.
$$
Let $t = g_h(y)$ be the lower boundary of $K_h^+$ near $0$. By convexity of $K_h^+$, along each ray $y = \rho\omega$ ($0 \le \rho \le \rho_h(\omega)$), $g_h(\rho\omega)$ lies at or below the chord from $(0, -h)$ to $(\rho_h(\omega)\omega, g(\rho_h(\omega)\omega))$:
$$
g_h(\rho\omega) \le g_0(\rho\omega) - h + \frac{\rho}{\rho_h(\omega)}\big(\psi_\omega(\rho_h(\omega)) + h\big) = g_0(\rho\omega) - h\left(1 - \frac{\rho}{\rho_1(\omega)}\right).
$$
On the other hand, since $g \ge g_0$ and $g_0$ is positively $1$-homogeneous, every chord from $(0, -h)$ to $(s\omega, g(s\omega))$ ($s \ge \rho$) satisfies $-h + \frac{\rho}{s}(g(s\omega) + h) \ge g_0(\rho\omega) - h$, whence $g_0(\rho\omega) - g_h(\rho\omega) \le h$ everywhere.

Now fix $\omega \in S^1$ and $\rho \in [h, \frac{1}{2}\rho_1(\omega)]$. Then:
1. $g_0(\rho\omega) - g_h(\rho\omega) \ge h/2$, so $z_- := (\rho\omega, g_h(\rho\omega)) \in K_h^+ \setminus C$ lies at vertical distance $\ge h/2$ below $\partial C$. Since $g_0$ is Lipschitz with constant $c_+$ and $|z_-| \asymp \rho$ for $\rho \ge h$, we have $\operatorname{dist}_{S^2}(z_-/|z_-|, \partial\Lambda) \ge c_4 h/\rho$. By Lemma 2.3,
   $$
   (u_h - u)(z_-) = 1 - u(z_-) \ge c_2 |z_-|^\sigma \operatorname{dist}_{S^2}(z_-/|z_-|, \partial\Lambda) \ge c_5 h \rho^{\sigma - 1}.
   $$
2. At $z_+ := (\rho\omega, g(\rho\omega)) \in \partial K$, $(u_h - u)(z_+) = 0$.
3. By convexity of $\psi_\omega$ with $\psi_\omega(0) = 0$,
   $$
   \psi_\omega(\rho) \le \frac{\rho}{\rho_h(\omega)} \psi_\omega(\rho_h(\omega)) \le \frac{\rho_1(\omega)}{2\rho_h(\omega)} \psi_\omega(\rho_h(\omega)) = \frac{1}{2}\,\frac{h\,\psi_\omega(\rho_h(\omega))}{\psi_\omega(\rho_h(\omega)) + h} < \frac{h}{2}.
   $$
   Therefore the length $\ell = g(\rho\omega) - g_h(\rho\omega) = \psi_\omega(\rho) + (g_0(\rho\omega) - g_h(\rho\omega))$ of the vertical segment $I_{\rho,\omega} = \{(\rho\omega, t) : g_h(\rho\omega) \le t \le g(\rho\omega)\} \subset K_h^+ \setminus K$ satisfies $\ell < \frac{3}{2} h$ universally.

Applying the 1D Cauchy-Schwarz inequality along each vertical segment $I_{\rho,\omega}$ gives
$$
\int_{g_h(\rho\omega)}^{g(\rho\omega)} |\partial_t(u_h - u)(\rho\omega, t)|^2\,dt \ge \frac{(1 - u(z_-))^2}{\ell} \ge \frac{(c_5 h \rho^{\sigma - 1})^2}{\frac{3}{2} h} = c_6 h \rho^{2\sigma - 2}.
$$
Integrating in cylindrical coordinates $\rho\,d\rho\,d\omega$ over $\rho \in [h, \frac{1}{2}\rho_1(\omega)]$ and $\omega \in S^1$ yields the stated bound. $\square$

### Lemma 2.6 (Logarithmic Integrability Lemma for Convex Detachment)
*Let $\psi : [0, r_0] \to [0, \infty)$ be convex with $\psi(0) = 0$, $\psi'(0^+) = 0$, and $\psi(\rho) > 0$ for all $\rho \in (0, r_0]$. For any $\gamma > 0$, there exists a sequence $\rho_k \to 0^+$ such that*
$$
1 - \frac{\psi(\rho_k)}{\rho_k \psi_-'(\rho_k)} > \rho_k^\gamma.
$$

**Proof.** Suppose for contradiction that $1 - \frac{\psi(\rho)}{\rho \psi_-'(\rho)} \le \rho^\gamma$ for all $\rho \in (0, r_1]$ (with $r_1 \le r_0$ and $r_1^\gamma \le 1/2$). Since $\psi$ is locally Lipschitz and convex, $q(\rho) := \psi(\rho)/\rho$ is locally Lipschitz, positive, and nondecreasing on $(0, r_1]$, with $q(\rho) \to \psi'(0^+) = 0$ as $\rho \to 0^+$. For a.e. $\rho \in (0, r_1]$,
$$
\frac{d}{d\rho} \ln q(\rho) = \frac{1}{\rho}\left(\frac{\rho \psi'(\rho)}{\psi(\rho)} - 1\right) \le \frac{1}{\rho}\,\frac{\rho^\gamma}{1 - \rho^\gamma} \le 2 \rho^{\gamma - 1}.
$$
Integrating from $\varepsilon \in (0, r_1)$ to $r_1$ gives $\ln q(r_1) - \ln q(\varepsilon) \le \frac{2}{\gamma} r_1^\gamma < \infty$, contradicting $\ln q(\varepsilon) \to -\infty$ as $\varepsilon \to 0^+$. $\square$

**Remark (the former choice of $h$ fails on affine pieces).** Following the maintainer's example, let $r_0=1/10$, $r_{n+1}=r_n^3$, and let $\psi(0)=0$ with slope $m_n=10^{-n}$ on $[r_{n+1},r_n]$ for $n\ge0$. Explicitly, $\psi(x)=\int_0^x m(t)\,dt$. The slopes are positive and nondecreasing as $x$ increases, so $\psi$ is convex, and $0<\psi(x)/x\le m_n$ for $0<x\le r_n$, so $\psi'(0^+)=0$. Write $H(s):=s\psi'_-(s)-\psi(s)$. For $n\ge1$, $H$ equals the constant $c_n=m_nr_{n+1}-\psi(r_{n+1})$ on $(r_{n+1},r_n]$, and
$$
m_{n+1}(r_{n+1}-r_{n+2})\le\psi(r_{n+1})\le m_{n+1}r_{n+1},
$$
whence $\frac9{10}m_nr_{n+1}\le c_n<m_nr_{n+1}$. Let $\gamma=1/2$ and $s_n=2r_{n+1}\in(r_{n+1},r_n)$. Then
$$
1-\frac{\psi(s_n)}{s_n\psi'_-(s_n)}=\frac{c_n}{2m_nr_{n+1}}\ge\frac9{20}>s_n^{1/2},
$$
so $s_n$ is admissible for Lemma 2.6. But on $(r_n,r_{n-1}]$ the next value is $c_{n-1}\ge\frac9{10}m_{n-1}r_n=9m_nr_n>c_n$. Hence $h=H(s_n)$ gives $\rho_h=r_n$, and
$$
\frac{h}{\psi(r_n)+h}=\frac{c_n}{m_nr_n}<\frac{r_{n+1}}{r_n}=r_n^2<r_n^{1/2}.
$$
Thus moving to the right endpoint of an affine piece need not preserve the inequality. In this example, however, the smaller value $\widetilde h_n=\frac45m_nr_{n+1}$ lies strictly between $c_{n+1}<m_{n+1}r_{n+2}$ and $c_n$, so $\rho_{\widetilde h_n}=r_{n+1}$ and
$$
\frac{\widetilde h_n}{\psi(r_{n+1})+\widetilde h_n}\ge\frac{4/5}{1/10+4/5}=\frac89>r_{n+1}^{1/2}.
$$

### Lemma 2.7 (Selection of the Outward Perturbation)
*Under the hypotheses of Lemma 2.6, set $H(s):=s\psi'_-(s)-\psi(s)$ for $s\in(0,r_0]$ and $\rho_h:=\sup\{s\in(0,r_0]:H(s)\le h\}$. For any $\gamma>0$, there exists a sequence $h_k\to0^+$ such that*
$$
\frac{h_k}{\psi(\rho_{h_k})+h_k}>\rho_{h_k}^{\gamma}.
$$

**Proof.** We first record the properties of $H$. Convexity gives, for $s\in(0,r_0]$ and $t\in[0,r_0]$, the supporting inequality $\psi(t)\ge\psi(s)+\psi'_-(s)(t-s)$. Taking $t=0$ gives $H(s)\ge0$. If $H(s)=0$, then $\psi(t)\ge(t/s)\psi(s)$ for $0<t<s$; the reverse inequality follows from $\psi(t)\le(t/s)\psi(s)$, so $\psi'(0^+)=\psi(s)/s>0$, a contradiction. Thus $H(s)>0$.

For $0<a<b\le r_0$, $\psi(b)-\psi(a)\le\psi'_-(b)(b-a)$, and therefore
$$
H(b)-H(a)\ge b\psi'_-(b)-a\psi'_-(a)-\psi'_-(b)(b-a)=a\big(\psi'_-(b)-\psi'_-(a)\big)\ge0.
$$
Also, for $0<2s\le r_0$, $\psi'_-(s)\le(\psi(2s)-\psi(s))/s$, hence $H(s)\le\psi(2s)-2\psi(s)<\psi(2s)$. In particular $H(s)\to0$ as $s\to0^+$.

Next, $H$ is left-continuous. Fix $x\in(0,r_0]$ and let $L=\lim_{a\to x^-}\psi'_-(a)\le\psi'_-(x)$. For $0<y<a<x$, $(\psi(a)-\psi(y))/(a-y)\le\psi'_-(a)$. Letting $a\to x^-$ and then $y\to x^-$ gives $L\ge\psi'_-(x)$. So $\psi'_-$ and $H$ are left-continuous.

Consequently, for $0<h<H(r_0)$, $0<\rho_h<r_0$, every $t\in(0,\rho_h)$ satisfies $H(t)\le h$, and $H(\rho_h)\le h$, while $H(t)>h$ for all $t\in(\rho_h,r_0]$. Moreover, $\rho_h\to0$ as $h\to0^+$: for fixed $\delta\in(0,r_0)$ and $0<h<H(\delta)$, one has $\rho_h<\delta$. For all sufficiently small $h$,
$$
h<H(2\rho_h)<\psi(4\rho_h),
$$
so $h/\rho_h\to0$.

Now suppose for contradiction that no such sequence exists. Then there is $h_*\in(0,H(r_0))$ such that
$$
\frac{h}{\psi(\rho_h)+h}\le\rho_h^{\gamma}\qquad\text{for every }0<h\le h_*.
$$
Fix a sufficiently small $s\in(0,r_0)$ with $s<1$, $s^\gamma\le1/2$ and $c:=H(s)\le h_*$. Choose $h^{(j)}$ with $0<h^{(j)}<c$ increasing to $c$, and set $\ell_j:=\rho_{h^{(j)}}$. Then $(\ell_j)$ is nondecreasing and $\ell_j<s$, since $H(\ell_j)\le h^{(j)}<H(s)$. Pick $\delta\in(0,s)$ with $H(\delta)<c$; for all large $j$, $h^{(j)}\ge H(\delta)$, hence $\ell_j\ge\delta$. Thus $\ell:=\lim_j\ell_j$ exists and $0<\ell\le s$. Passing to the limit in the assumed inequality,
$$
\frac{c}{\psi(\ell)+c}\le\ell^\gamma.
$$
Since $\psi$ is increasing,
$$
1-\frac{\psi(s)}{s\psi'_-(s)}=\frac{H(s)}{\psi(s)+H(s)}=\frac{c}{\psi(s)+c}\le\frac{c}{\psi(\ell)+c}\le\ell^\gamma\le s^\gamma.
$$
Equivalently, $H(s)\le\frac{s^\gamma}{1-s^\gamma}\psi(s)\le2s^\gamma\psi(s)$. As in Lemma 2.6, $q(s)=\psi(s)/s$ then satisfies, for almost every sufficiently small $s$,
$$
\frac{d}{ds}\ln q(s)=\frac{H(s)}{s\,\psi(s)}\le2s^{\gamma-1},
$$
so integrating toward $0$ contradicts $q(s)\to0$. Therefore a sequence $h_k\to0^+$ with the stated property exists. (Approaching $c$ from below is essential: if $H$ is constant immediately to the right of $s$, the value $h=c$ itself may fail, as in the remark above.) $\square$

### Completion of Proof of Theorem 2

Restore volume by setting $\widetilde{K}_h := \lambda_h K_h^+$ with $\lambda_h = (|K|/|K_h^+|)^{1/3} < 1$. Then $P(\widetilde{K}_h) = \lambda_h^2 P(K_h^+) \le P(K_h^+)$, while
$$
I(\widetilde{K}_h) - I(K) = \frac{\lambda_h^{-1}}{\operatorname{Cap}(K_h^+)} - \frac{1}{\operatorname{Cap}(K)} \le \frac{I(K)}{3|K|} |K_h^+ \setminus K| - c_7\big(\operatorname{Cap}(K_h^+) - \operatorname{Cap}(K)\big)
$$
for small $h$ (using $(1 + x)^{1/3} \le 1 + x/3$ and $\operatorname{Cap}(K_h^+) \to \operatorname{Cap}(K)$). Combining with Lemma 2.4,
$$
F_Q(\widetilde{K}_h) - F_Q(K) \le 4 h\, r_{\max}(h) + C_V Q^2 h\,(r_{\max}(h) + h)^2 - c_7 Q^2\big(\operatorname{Cap}(K_h^+) - \operatorname{Cap}(K)\big).
$$

- **Case (a) (Axisymmetric near $0$):** Suppose for contradiction that $\partial K$ contains no non-degenerate conical frustum $C \cap B_{r_0}(0)$. By axisymmetry, $\psi_\omega(\rho) = \psi(\rho) > 0$ for all $\rho > 0$, so $K \cap \partial C = \{0\}$, and $r_{\max}(h) \le C_0 \rho_h$ (since $g_0(\rho) = c_0 \rho$). Choose $\gamma := \frac{1 - 2\sigma}{4\sigma} > 0$, and let $h_k \to 0^+$ be the sequence from Lemma 2.7. Set $\rho_k := \rho_{h_k}$; by Lemma 2.7, $\rho_k \to 0^+$ and $h_k = o(\rho_k)$. Then
  $$
  \frac{\rho_1(h_k)}{\rho_k} = \frac{h_k}{\psi(\rho_k) + h_k} > \rho_k^\gamma,
  $$
  so $\rho_1(h_k)^{2\sigma} > \rho_k^{2\sigma(1+\gamma)} = \rho_k^{(1+2\sigma)/2}$. Furthermore,
  $$
  \frac{h_k}{\rho_1(h_k)} = \frac{\psi(\rho_k)+h_k}{\rho_k} \to 0,
  $$
  so the subtracted term $h_k^{2\sigma}$ in Lemma 2.5 is at most half of $(\frac12\rho_1(h_k))^{2\sigma}$ for large $k$. Since $0 < \sigma < 1/2$, we have $(1 + 2\sigma)/2 < 1$, so by Lemma 2.5:
  $$
  \frac{\operatorname{Cap}(K_{h_k}^+) - \operatorname{Cap}(K)}{h_k \rho_k} \ge c_8 \rho_k^{(1+2\sigma)/2 - 1} = c_8 \rho_k^{-(1-2\sigma)/2} \to +\infty.
  $$
  After division by $h_k\rho_k$, the area term is bounded and the volume term tends to $0$. Hence $F_Q(\widetilde{K}_{h_k}) < F_Q(K)$ for large $k$, contradicting global minimality of $K$.

- **Case (b) (General 3D with two-sided power-law detachment):** Suppose $c_1 |y|^{1+\alpha} \le g(y) - g_0(y) \le c_2 |y|^{1+\alpha}$ for $|y| \le r_0$ ($\alpha > 0$, $0 < c_1 \le c_2$). Then $K \cap \partial C = \{0\}$. For every $\omega \in S^1$, convexity of $\psi_\omega$ gives for $\lambda = 2$:
  $$
  \rho \psi_{\omega,-}'(\rho) - \psi_\omega(\rho) \le \psi_\omega(2\rho) - 2\psi_\omega(\rho) \le 2^{1+\alpha} c_2 \rho^{1+\alpha},
  $$
  and for $\lambda_0 = (c_1/(2c_2))^{1/\alpha} \in (0, 1)$:
  $$
  \rho \psi_{\omega,-}'(\rho) - \psi_\omega(\rho) \ge \frac{\lambda_0 \psi_\omega(\rho) - \psi_\omega(\lambda_0 \rho)}{1 - \lambda_0} \ge \frac{\lambda_0 c_1}{2(1 - \lambda_0)} \rho^{1+\alpha}.
  $$
  Thus $\rho_h(\omega) \asymp h^{1/(1+\alpha)}$ and $\rho_1(\omega) \asymp h^{1/(1+\alpha)}$ uniformly in $\omega \in S^1$, and $r_{\max}(h) \asymp h^{1/(1+\alpha)}$. Therefore
  $$
  F_Q(\widetilde{K}_h) - F_Q(K) \le C_1 h^{1 + \frac{1}{1+\alpha}} + C_2 Q^2 h^{1 + \frac{2}{1+\alpha}} - c_9 Q^2 h^{1 + \frac{2\sigma}{1+\alpha}} < 0
  $$
  for all sufficiently small $h > 0$, because $2\sigma < 1 < 2$. This contradicts global minimality, forcing $\lambda_1(\Lambda) = 3/4$. $\square$

---

## 4. Proof of Theorem 3 (Rayleigh Threshold, Subcriticality, and Virial Identity)

### 4.1. Exact Spherical-Harmonic Rayleigh Thresholds

For the ball $B_R$ of volume $\frac{4}{3}\pi R^3 = \frac{\pi}{3}$, we have $R = 4^{-1/3}$, $P(B_R) = 4\pi R^2 = 4^{1/3}\pi$, and $I(B_R) = R^{-1} = 4^{1/3}$. Consider a volume-preserving spherical-harmonic perturbation $r(\omega) = R(1 + \varepsilon Y_\ell(\omega) + \varepsilon^2 c)$ with $\ell \ge 2$, $\int_{S^2} Y_\ell = 0$, $\int_{S^2} Y_\ell^2 = 1$, and $c = -\frac{1}{4\pi}$ (so $\frac{1}{3}\int_{S^2} r^3 = \frac{4}{3}\pi R^3 + O(\varepsilon^3)$). Standard second-variation expansions (Rayleigh 1882) give:
$$
P(\varepsilon) - P(0) = \frac{1}{2}\varepsilon^2 R^2 (\ell - 1)(\ell + 2) + O(\varepsilon^3), \qquad
I(\varepsilon) - I(0) = -\frac{\varepsilon^2}{4\pi R}(\ell - 1) + O(\varepsilon^3).
$$
Thus
$$
F_Q(\varepsilon) - F_Q(0) = \varepsilon^2 (\ell - 1)\left(\frac{1}{2} R^2 (\ell + 2) - \frac{Q^2}{4\pi R}\right) + O(\varepsilon^3)
= \frac{\varepsilon^2 (\ell - 1)}{4\pi R}\left(\frac{\ell + 2}{2}\pi - Q^2\right) + O(\varepsilon^3),
$$
using $2\pi R^3 = \pi/2$. Hence the exact linear stability threshold for mode $\ell \ge 2$ is $Q_\ell^2 = \frac{\ell + 2}{2}\pi$, minimized uniquely at the quadrupole mode $\ell = 2$ with $Q_{\mathrm{Rayleigh}}^2 = 2\pi$.

### 4.2. Analytic Subcriticality and Exact Rational Prolate-Spheroid Bound

Kantor and Kardar (arXiv:cond-mat/9409003, 1994, Appendix B) studied the same comparison between a conducting sphere and volume-preserving prolate spheroids. Their energy (B3) has the same normalized area and electrostatic terms as the formulas below. They report that a new local minimum first appears at $\alpha=0.887$, where $\alpha=Q^2/Q_{\mathrm{Rayleigh}}^2$, and that this elongated spheroid becomes the global minimum within the spheroidal family for $\alpha>0.899$, at eccentricity $e=0.95$. They also record that Ailam and Gallily (1962) had earlier noted a local minimum at $e\ne0$ below the Rayleigh limit, without determining that range accurately. Thus the transition below the Rayleigh charge was known before this work. The exact coefficients and the rational interval certificate below add quantitative information to that known result.


Let $E_e \in \mathcal{K}_{\pi/3}$ be the prolate spheroid of semi-axes $a > b = c$ and eccentricity $e = \sqrt{1 - b^2/a^2} \in (0, 1)$, so $ab^2 = 1/4$ and $a = (4(1-e^2))^{-1/3}$. Its exact surface area and Newtonian inverse capacity are
$$
P(E_e) = 2\pi b^2\left(1 + \frac{\arcsin e}{e\sqrt{1-e^2}}\right), \qquad
I(E_e) = \frac{1}{2ae}\ln\frac{1+e}{1-e}.
$$
Setting $u = e^2$ and dividing by $P(B_R) = 4^{1/3}\pi$ and $I(B_R) = 4^{1/3}$ gives
$$
\frac{P(E_e)}{P(B_R)} = (1 - u)^{1/3}\cdot\frac{1}{2}\left(1 + \sum_{k=0}^{\infty} a_k u^k\right), \qquad
\frac{I(E_e)}{I(B_R)} = (1 - u)^{1/3} \sum_{k=0}^{\infty} \frac{u^k}{2k+1},
$$
where $a_0 = 1$ and $a_k = \frac{2k}{2k+1} a_{k-1}$ (from $(1-e^2)y' - ey = 1$ for $y = \arcsin(e)/\sqrt{1-e^2}$). Expanding in exact rational arithmetic (`verify_certificate.py`, Block 4) yields
$$
\frac{P(E_e)}{P(B_R)} = 1 + \frac{2}{45} u^2 + \frac{116}{2835} u^3 + \frac{101}{2835} u^4 + O(u^5), \qquad
\frac{I(E_e)}{I(B_R)} = 1 - \frac{1}{45} u^2 - \frac{64}{2835} u^3 - \frac{58}{2835} u^4 + O(u^5).
$$
Since $P(B_R)/I(B_R) = \pi$, the exact charge squared at which $F_Q(E_e) = F_Q(B_R)$ is
$$
\frac{Q_{\mathrm{sph}}^2(e)}{2\pi} = \frac{P(E_e)/P(B_R) - 1}{2(1 - I(E_e)/I(B_R))} = 1 - \frac{2}{21} e^2 - \frac{59}{2646} e^4 - \frac{7330}{916839} e^6 + O(e^8).
$$
Because $-2/21 < 0$, the bifurcation at $Q_{\mathrm{Rayleigh}} = \sqrt{2\pi}$ is strictly subcritical within this family. Evaluating $Q_{\mathrm{sph}}^2(189/200)$ in exact rational interval arithmetic certifies
$$
Q_{\mathrm{ball}}^2 \le Q_{\mathrm{sph}}^2\!\left(\frac{189}{200}\right) \in (5.649028358648, 5.649028358649) < 2\pi \in (6.283185307179, 6.283185307180).
$$

### 4.3. Exact 3-Axis Volume-Preserving Affine Virial Identity

For any global minimizer $K \in \mathcal{K}_{\pi/3}$ and any orthonormal basis $(e_1, e_2, e_3)$, the volume-preserving affine family $K_t = T_t(K)$ with $T_t = \operatorname{diag}(e^{2t}, e^{-t}, e^{-t})$ preserves convexity and $|K_t| = \pi/3$. Differentiating $P(K_t) = \int_{\partial K} \sqrt{e^{-4t}\nu_1^2 + e^{2t}(\nu_2^2 + \nu_3^2)}\,dS$ and $I(K_t) \le \iint |T_t(x-y)|^{-1}\,d\mu(x)\,d\mu(y)$ at $t = 0$ (where the equilibrium measure $\mu$ is stationary by the envelope theorem for $I$) yields the exact virial identity for every $i \in \{1, 2, 3\}$:
$$
\int_{\partial K} (1 - 3\nu_i^2)\,d\mathcal{H}^2 = Q^2 \iint \frac{3(x_i - y_i)^2 - |x - y|^2}{|x - y|^3}\,d\mu(x)\,d\mu(y).
$$
Summing over $i = 1, 2, 3$ gives $0 = 0$ identically; along the diameter axis $e_1$, this directly balances axial surface-normal alignment against axial electrostatic stretching at every finite $Q > 0$. $\square$

---

## 5. Proof of Theorem 4 (Exact Rational Certification of the Large-Charge Selection Variance)

For the tent radius profile $r_a(x) = \min(x/a, (1-x)/(1-a))$ ($a \in (0, 1)$, with $r_0(x) = 1 - x$ and $r_1(x) = x$), the axial log-potential fluctuation $f_a(x) = \ln(x(1-x)/r_a(x)^2)$ has mean zero ($\int_0^1 f_a(x)\,dx = 0$) and variance
$$
V(a) = \int_0^1 f_a(x)^2\,dx = \frac{\pi^2}{3} - 4\ln(a)\ln(1-a) \quad (0 < a < 1), \qquad V(0) = V(1) = \frac{\pi^2}{3}.
$$
Indeed, on $[0, a]$ we have $f_a(x) = \ln(1-x) - \ln x + 2\ln a$, and substituting $u = x/a$ on $[0, a]$ and $v = (1-x)/(1-a)$ on $[a, 1]$ with $\int_0^1 (\ln u)^2\,du = 2$ and $\int_0^1 \ln u \ln(1-u)\,du = 2 - \pi^2/6$ yields $V(a) = \frac{\pi^2}{3} - 4\ln(a)\ln(1-a)$ directly. Since $\frac{d}{da}(-\ln(a)\ln(1-a)) = \frac{\ln a}{1-a} - \frac{\ln(1-a)}{a}$ is strictly negative on $(0, 1/2)$ and strictly positive on $(1/2, 1)$, $V$ is symmetric ($V(a) = V(1-a)$), strictly decreasing on $(0, 1/2]$, minimized uniquely at the symmetric double cone $a = 1/2$ with $V(1/2) = \frac{\pi^2}{3} - 4(\ln 2)^2$, and maximized at the single cones $a \in \{0, 1\}$.

In `verify_certificate.py` (Block 5), pure-Python exact rational interval arithmetic certifies:
$$
V(0) = V(1) = \frac{\pi^2}{3} \in (3.2898681336964, 3.2898681336965),
$$
$$
\Delta V = 4(\ln 2)^2 \in (1.9218120556728, 1.9218120556729), \qquad
V(1/2) \in (1.3680560780236, 1.3680560780237),
$$
together with strict monotonicity $V(1/10) > V(1/4) > V(1/3) > V(1/2)$ and exact symmetry $V(1/4) = V(3/4)$. $\square$

---

## 6. Scope and Remaining Open Gap

These theorems narrow the geometry of any putative pointed tip at finite charge $Q > 0$:
1. Its solid angle must satisfy $\Omega(C_x) \le \Omega_* \approx 2.185106$ sr (ruling out all wide non-circular and polyhedral cones).
2. Theorem 2 restricts strictly sub-Taylor tips ($\lambda_1(S^2\setminus C_x)<3/4$) only in two cases: (a) if $K$ is locally axisymmetric near $x$, the tip must contain a straight conical frustum; (b) if $K$ detaches from $C_x$ with two-sided power-law bounds $c_1|y|^{1+\alpha}\le g(y)-g_0(y)\le c_2|y|^{1+\alpha}$, such a tip cannot be strictly sub-Taylor. Other non-axisymmetric strictly sub-Taylor tips, including non-conical tips whose detachment does not satisfy such two-sided power-law bounds, are not excluded by this package.
3. As is known from Kantor and Kardar (arXiv:cond-mat/9409003, 1994, Appendix B), the ball loses global minimality strictly below $Q_{\mathrm{Rayleigh}} = \sqrt{2\pi}$; Theorem 3 gives a rational certificate that this occurs already before $Q^2 = 5.6491$.

The full open question of Goldman and Ruffini section 4(ii) -- whether there exists a finite $Q > 0$ at which a global minimizer actually exhibits a pointed tip (either with $\lambda_1(S^2 \setminus C_x) = 3/4$, with a straight conical frustum and $\lambda_1(S^2 \setminus C_x) < 3/4$, or with a non-axisymmetric strictly sub-Taylor tip not covered by Theorem 2(b)) -- remains open.

## 7. References

- M. Goldman and B. Ruffini, *Equilibrium shapes of charged droplets and related problems: (mostly) a review*, Geometric Flows 2 (2017), 94-104, https://arxiv.org/abs/1709.04660.
- M. Goldman, M. Novaga, and B. Ruffini, *On minimizers of an isoperimetric problem with long-range interactions under a convexity constraint*, Analysis & PDE 11 (2018), 1113-1142, https://arxiv.org/abs/1603.01240.
- R. Prunier, *Fuglede-type arguments for isoperimetric problems and applications to stability among convex shapes*, SIAM J. Math. Anal. (2024), https://arxiv.org/abs/2304.12157.
- J. Lamboley and R. Prunier, *Regularity in shape optimization under convexity constraint*, https://arxiv.org/abs/2204.09317.
- E. Sperner Jr., *Zur Symmetrisierung von Funktionen auf Spharen*, Math. Z. 134 (1973), 317-328, https://doi.org/10.1007/BF01214695.
- Y. Kantor and M. Kardar, *Instabilities of Charged Polyampholytes*, arXiv:cond-mat/9409003 (1994), Appendix B, https://arxiv.org/abs/cond-mat/9409003.
- G. Ailam (Volinez) and I. Gallily, Phys. Fluids 5, 575 (1962), as cited by Kantor and Kardar, Appendix B, reference [25].
- Lord Rayleigh, *On the equilibrium of liquid conducting masses charged with electricity*, Phil. Mag. 14 (1882), 184-186, https://doi.org/10.1080/14786448208628425.
- X. Zhang and Z. Cui, *Can a charged convex drop have a tip?* (proposer baseline, https://github.com/DelicateNorman/convex-coulomb-drop-tip/tree/1493f1277952d5e212ff244cc4e0d95d7a96266c).
