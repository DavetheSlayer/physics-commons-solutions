# Certified Partial Progress on PC-91206: Bravais Moduli Reduction, Local Optimality, Identical Scaled-Cluster Splitting and Pure Weight Modulation, and the Subadditivity Barrier for Pulsar Timing Array Triangular Grouping

## 1. Problem Setup and Notation

We study the planar periodic optimization problem established in Section 7 of Zhang and Cui's pinned note (Physics Commons Issue #10781, commit `b8a825101570e6a99c6fae3ffa99285d13c577a5`), which is proved there to equal the asymptotic normalized Fisher information $\lim_{N\to\infty} 2 I_N / \sqrt{3N/2}$ for the Hellings--Downs Earth-term common power at $a = b = 1$.

Let $\Lambda \subset \mathbb{R}^2$ be a planar lattice of cell area $V > 0$, with reciprocal lattice $\Lambda^* = \{g \in \mathbb{R}^2 : g \cdot z \in 2\pi\mathbb{Z}\ \forall z \in \Lambda\}$ and reciprocal fundamental cell $Q$ of area $|Q| = (2\pi)^2 / V$. Given $D \ge 1$ sites $x_1, \dots, x_D \in \mathbb{R}^2 / \Lambda$ with positive weights $p_1, \dots, p_D > 0$ summing to $\sum_{i=1}^D p_i = 1$ (unit density $\rho = 1$), define the $D \times D$ Hermitian positive semidefinite matrix
$$
B(\xi) = \sum_{g \in \Lambda^*} |\xi + g|^{-4} v_g v_g^*,
\qquad (v_g)_i = \sqrt{p_i}\, e^{i g \cdot x_i},
$$
and the spectral Fisher score
$$
S(\Lambda, \{x_i, p_i\}) = \frac{1}{\pi} \int_Q \operatorname{tr} F\big(B(\xi)\big)\,d\xi,
\qquad F(x) = \left(\frac{x}{1+x}\right)^2.
$$
Note that $\|v_g\|^2 = \sum_{i=1}^D p_i = 1$, so $\operatorname{tr} B(\xi) = Z_{\Lambda^*}(\xi) := \sum_{g \in \Lambda^*} |\xi + g|^{-4}$ for every $D \ge 1$. For a Bravais lattice ($D = 1$), $B(\xi) = Z_{\Lambda^*}(\xi)$ is scalar and $S(\Lambda) = \frac{1}{\pi} \int_Q F(Z_{\Lambda^*}(\xi))\,d\xi$.

For the triangular reciprocal lattice $\Lambda_\triangle^*(s) = \sqrt{s}\,(\mathbb{Z} e + \mathbb{Z} h)$ with $e = (1, 0)$, $h = (1/2, \sqrt{3}/2)$, and squared spacing $s > 0$ (cell area $A = |Q| = \frac{\sqrt{3}}{2} s$), the score is
$$
T(s) = \frac{\sqrt{3}\, s}{2\pi} \int_0^1 \int_0^1 F\!\left(\frac{Z(u, v)}{s^2}\right) du\,dv,
\qquad Z(u, v) = \sum_{m, n \in \mathbb{Z}} \big|(u+m)e + (v+n)h\big|^{-4},
$$
with $C_\triangle := \sup_{s > 0} T(s)$.

We record the elementary derivatives of $F$ on $[0, \infty)$:
$$
F'(x) = \frac{2x}{(1+x)^3} > 0 \quad (x > 0),
\qquad \sup_{x \ge 0} F'(x) = F'\!\left(\frac{1}{2}\right) = \frac{8}{27},
\qquad F''(x) = \frac{2(1 - 2x)}{(1+x)^4}.
$$

---

## 2. Theorem 1: Exact 1D-Stripe Limit and Complete Analytical Reduction of the Bravais Moduli Space

### Statement (Theorem 1)

1. **(1D-stripe limit)** Consider parallel continuous lines of pulsars with unit planar density and reciprocal line spacing $\beta > 0$, whose score is
   $$
   S_{\mathrm{1D}}(\beta) := \frac{1}{\pi} \int_{-\beta/2}^{\beta/2} \int_{-\infty}^{\infty} F\!\left(\sum_{n \in \mathbb{Z}} \big(\xi_1^2 + (\xi_2 + n\beta)^2\big)^{-2}\right) d\xi_1\,d\xi_2
   = \frac{4\beta^2}{\pi} \int_0^{1/2} \int_0^\infty F\!\left(\frac{Z_{\mathrm{1D}}(t, u)}{\beta^4}\right) dt\,du.
   $$
   The 1D Epstein sum has the exact closed form
   $$
   Z_{\mathrm{1D}}(t, u) := \sum_{n \in \mathbb{Z}} \frac{1}{(t^2 + (u+n)^2)^2}
   = \frac{\pi \sinh(2\pi t)}{2 t^3 (\cosh(2\pi t) - \cos(2\pi u))}
     - \frac{\pi^2 (1 - \cosh(2\pi t)\cos(2\pi u))}{t^2 (\cosh(2\pi t) - \cos(2\pi u))^2}
   \qquad (t > 0),
   $$
   and its supremum $C_{\mathrm{1D}} := \sup_{\beta > 0} S_{\mathrm{1D}}(\beta)$ satisfies the pure-rational certified enclosure
   $$
   \frac{\pi}{4} < 0.798446 < C_{\mathrm{1D}} < 0.844997 < C_\triangle.
   $$

2. **(Complete analytical elimination of extreme Bravais lattices)** Parameterize every 2D Bravais reciprocal lattice $\Lambda^*$ up to isometry by its shortest nonzero vector length $\lambda_1 > 0$ and modular parameter $\tau = x + iy$ in the reduced fundamental domain
   $$
   \mathcal{F} = \left\{(x, y) \in \mathbb{R}^2 : 0 \le x \le \frac{1}{2},\ x^2 + y^2 \ge 1\right\},
   $$
   with basis $\lambda_1(1, 0)$ and $\lambda_1(x, y)$ and cell area $A = |Q| = \lambda_1^2 y$. Every Bravais lattice satisfying any of the three conditions
   - (Small area) $A \le \frac{2705}{1000}$,
   - (Large shortest vector) $\lambda_1^2 \ge \frac{157}{10}$, or
   - (Elongated aspect ratio) $A y \ge 37$ (in particular, every $y \ge \frac{37000}{2705} \approx 13.68$),
   strictly satisfies $S(\Lambda) < 0.8611 < C_\triangle$. Consequently, the entire Bravais supremum $\sup_{\Lambda} S(\Lambda)$ is localized to the compact region
   $$
   \mathcal{K} = \left\{(x, y, A) \in \mathcal{F} \times (0, \infty) : \frac{2705}{1000} \le A \le \min\!\left(\frac{157}{10}\, y,\ \frac{37}{y}\right)\right\}.
   $$

### Proof

**Part 1.** Start from the standard partial-fraction identity
$$
\sum_{n \in \mathbb{Z}} \frac{1}{t^2 + (u+n)^2} = \frac{\pi \sinh(2\pi t)}{t (\cosh(2\pi t) - \cos(2\pi u))}
=: \frac{f(t)}{t} \qquad (t > 0).
$$
Differentiating termwise with respect to $t$ (justified by uniform convergence on compact subsets of $t > 0$) gives
$$
Z_{\mathrm{1D}}(t, u) = -\frac{1}{2t} \frac{\partial}{\partial t} \left(\frac{f(t)}{t}\right)
= \frac{f(t)}{2 t^3} - \frac{f'(t)}{2 t^2},
$$
where
$$
f'(t) = 2\pi^2 \frac{\cosh(2\pi t)(\cosh(2\pi t) - \cos(2\pi u)) - \sinh^2(2\pi t)}{(\cosh(2\pi t) - \cos(2\pi u))^2}
= \frac{2\pi^2 (1 - \cosh(2\pi t)\cos(2\pi u))}{(\cosh(2\pi t) - \cos(2\pi u))^2},
$$
yielding the stated closed form.

For the global bounds on $S_{\mathrm{1D}}(\beta)$:
- **Large $\beta$ ($\beta \ge 21/5$):** Keeping the $n = 0$ term in the strip $[-\beta/2, \beta/2] \times \mathbb{R}$ gives at most the whole-plane diffuse integral $\frac{1}{\pi}\int_{\mathbb{R}^2} F(|\xi|^{-4})\,d\xi = \frac{\pi}{4}$. Since $\sup F' = 8/27$, all $n \ne 0$ terms unfold to the complement $|\xi_2| \ge \beta/2$ and add at most
  $$
  \frac{8}{27\pi} \int_{|\xi_2| \ge \beta/2} \int_{-\infty}^{\infty} (\xi_1^2 + \xi_2^2)^{-2}\,d\xi_1\,d\xi_2
  = \frac{8}{27\pi} \cdot 2 \int_{\beta/2}^\infty \frac{\pi}{2 t^3}\,dt
  = \frac{16}{27\beta^2}.
  $$
  At $\beta \ge 21/5$, $\frac{\pi}{4} + \frac{16}{27(21/5)^2} < 0.8225$.
- **Small $\beta$ ($\beta \le 4/5$):** For every $\xi_1 > 0$ and $u \in [0, 1/2]$, separating the nearest term and comparing the remaining terms to the integral $\int_{-\infty}^\infty (\xi_1^2 + x^2)^{-2}\,dx = \frac{\pi}{2\xi_1^3}$ gives
  $$
  \frac{Z_{\mathrm{1D}}(\xi_1/\beta, u)}{\beta^4} \le \frac{1}{\xi_1^4} + \frac{\pi}{2\beta \xi_1^3}.
  $$
  Substituting $\xi_1 = (\pi / (2\beta))^{1/3} w$ yields
  $$
  S_{\mathrm{1D}}(\beta) \le \left(\frac{2\beta}{\pi}\right)^{2/3} \int_0^\infty F\!\left(w^{-3} + \left(\frac{2\beta}{\pi}\right)^{4/3} w^{-4}\right) dw.
  $$
  For $\beta \le 4/5$, $c = 2\beta/\pi < 1$ so $c^{4/3} < c$, and exact rational quadrature on $[0, 4]$ plus $F(x) \le x^2$ on $[4, \infty)$ certifies $S_{\mathrm{1D}}(\beta) < 0.8225$.
- **Compact range $\beta \in [4/5, 21/5]$:** Monotone exact integer Riemann bounds on $[0, 1/2] \times [0, 3]$ with tail $F(Z_{\mathrm{1D}}/\beta^4) \le 4/(\beta^8 t^6)$ on $[3, \infty)$ and adaptive bisection in $\beta$ certify $0.798446 < C_{\mathrm{1D}} < 0.844997$ (verified in `verify_certificate.py`).

**Part 2.** Let $\Lambda^*$ have basis $\lambda_1(1, 0), \lambda_1(x, y)$ with $(x, y) \in \mathcal{F}$ and $A = |Q| = \lambda_1^2 y$.
1. Since $F \le 1$, $S(\Lambda) \le A/\pi$. For $A \le 2705/1000$, $A/\pi < 0.8611 < C_\triangle$.
2. The Voronoi cell of $\Lambda^*$ contains the open disk of radius $\lambda_1/2$. Keeping the central term $g = 0$ gives at most $\pi/4$, and using $\sup F' = 8/27$ on all $g \ne 0$ unfolds outside $|\xi| \ge \lambda_1/2$:
   $$
   S(\Lambda) \le \frac{\pi}{4} + \frac{8}{27\pi} \int_{|\xi| \ge \lambda_1/2} |\xi|^{-4}\,d\xi = \frac{\pi}{4} + \frac{32}{27\lambda_1^2}.
   $$
   For $\lambda_1^2 \ge 157/10$, this is $< 0.8611 < C_\triangle$.
3. Parameterize $Q$ as the fundamental strip $\xi_1 \in [-\lambda_1/2, \lambda_1/2]$, $\xi_2 \in [-\lambda_1 y/2, \lambda_1 y/2]$. Keeping only the $n = 0$ row ($m \in \mathbb{Z}$) gives a partial sum $Z_{\mathrm{row},0}(\xi) = \sum_{m \in \mathbb{Z}} ((\xi_1 + m\lambda_1)^2 + \xi_2^2)^{-2}$, whose integral over $Q$ is bounded above by the full-strip integral $S_{\mathrm{1D}}(\lambda_1) \le C_{\mathrm{1D}}$. Every $n \ne 0$ term satisfies $|\xi_2 + n\lambda_1 y| \ge \lambda_1 y/2$; by $\sup F' = 8/27$ and unfolding over $m \in \mathbb{Z}$, $n \ne 0$:
   $$
   S(\Lambda) \le C_{\mathrm{1D}} + \frac{8}{27\pi} \int_{|\xi_2| \ge \lambda_1 y / 2} \int_{-\infty}^{\infty} (\xi_1^2 + \xi_2^2)^{-2}\,d\xi_1\,d\xi_2
   = C_{\mathrm{1D}} + \frac{16}{27 \lambda_1^2 y^2}
   = C_{\mathrm{1D}} + \frac{16}{27 A y}.
   $$
   Using our certified upper bound $C_{\mathrm{1D}} < 0.844997$, every lattice with $A y \ge 37$ satisfies $S(\Lambda) < 0.844997 + \frac{16}{999} < 0.8611 < C_\triangle$. $\square$

---

## 3. Theorem 2: Exact $D_6$ Stationarity, Certified Local Optimality of the Triangular Lattice, and Global Strict Separation $C_\square < C_\triangle$

### Statement (Theorem 2)

Write $S(x, y, A)$ for the Bravais score in area-preserving coordinates $(x, y, A) \in \mathcal{F} \times (0, \infty)$, where $B(u, v; x, y, A) = (y^2 / A^2) Z_{x, y}(u, v)$ and
$$
Z_{x, y}(u, v) = \sum_{m, n \in \mathbb{Z}} \big((u + m + x(v+n))^2 + y^2(v+n)^2\big)^{-2}.
$$
1. **(Exact $D_6$ stationarity and isotropy)** For every fixed cell area $A > 0$, the triangular point $\tau_\triangle = (1/2, \sqrt{3}/2)$ satisfies
   $$
   \partial_x S(\tau_\triangle, A) = \partial_y S(\tau_\triangle, A) = 0, \qquad
   \partial_{xy} S(\tau_\triangle, A) = \partial_{xA} S(\tau_\triangle, A) = \partial_{yA} S(\tau_\triangle, A) = 0, \qquad
   \partial_{xx} S(\tau_\triangle, A) = \partial_{yy} S(\tau_\triangle, A).
   $$
2. **(Exact closed-form scale and shape derivatives)** For any Bravais lattice,
   $$
   \partial_A S(x, y, A) = \frac{1}{\pi} \int_{[0,1]^2} \frac{B^2 (B - 3)}{(1 + B)^3}\,du\,dv,
   \qquad
   \partial_{AA} S(x, y, A) = \frac{12}{\pi A} \int_{[0,1]^2} \frac{B^2 (1 - B)}{(1 + B)^4}\,du\,dv,
   $$
   and at fixed $(y, A)$,
   $$
   \partial_{xx} S(x, y, A) = \frac{A}{\pi} \int_{[0,1]^2} \big(F''(B) B_x^2 + F'(B) B_{xx}\big)\,du\,dv,
   $$
   whose integrand vanishes to fourth order $O(r^4)$ at the pole $(0, 0)$.
3. **(Certified triangular enclosure and strict 3D local optimality)** Pure-rational exact arithmetic certifies
   $$
   0.8611323 < C_\triangle < 0.8611584, \qquad s_* \in [7.7812, 8.0000],
   $$
   with $\partial_A S(\tau_\triangle, A(7.85)) > 0$, $\partial_A S(\tau_\triangle, A(7.95)) < 0$, and at $s = 79/10$:
   $$
   \partial_{AA} S(\tau_\triangle, A(7.9)) \le -0.006748 < 0,
   \qquad
   \partial_{xx} S(\tau_\triangle, A(7.9)) = \partial_{yy} S(\tau_\triangle, A(7.9)) \le -0.059131 < 0.
   $$
   Moreover, for every $s \in [7.7812, 8.0000]$,
   $$
   \partial_{AA} S(\tau_\triangle, A(s)) \le -0.006165 < 0,
   \qquad
   \partial_{xx} S(\tau_\triangle, A(s)) = \partial_{yy} S(\tau_\triangle, A(s)) \le -0.036405 < 0.
   $$
   Consequently, the triangular family has a unique maximiser, and it lies in $(7.85, 7.95)$. The 3D Hessian of $S$ at the triangular optimum is strictly negative definite, so the triangular lattice is a strict local maximizer in the Bravais moduli space $\mathcal{F} \times (0, \infty)$.
4. **(Global strict separation of the square lattice)** For the square Bravais lattice ($x = 0, y = 1$), $C_\square := \sup_{s > 0} S_\square(s)$ satisfies the pure-rational global enclosure
   $$
   0.858641 < C_\square < 0.859295 < 0.8611323 < C_\triangle,
   $$
   giving a certified strict separation $C_\triangle - C_\square \ge 0.001836$ across all scales $s > 0$.

### Proof

**Part 1.** At fixed cell area $A$, $S(\tau, A)$ is an $\mathrm{SL}(2, \mathbb{Z})$-invariant real-analytic function of $\tau = x + iy$ on the upper half-plane $\mathbb{H}$. The stabilizer of $\tau_\triangle = e^{i\pi/3}$ in $\mathrm{PSL}(2, \mathbb{Z})$ is cyclic of order $3$, acting on the tangent space $T_{\tau_\triangle} \mathbb{H}$ by rotation through $2\pi/3$ (and with reflection $\tau \mapsto 1 - \bar{\tau}$ generating $D_3$ on the tangent plane). The only $C_3$-invariant linear functional on $\mathbb{R}^2$ is zero, forcing $\nabla_{(x,y)} S(\tau_\triangle, A) = 0$ for all $A > 0$. Differentiating this identity in $A$ yields $\partial_{xA} S = \partial_{yA} S = 0$. The only $C_3$-invariant symmetric bilinear forms on $\mathbb{R}^2$ are scalar multiples of the Euclidean metric, forcing $\partial_{xx} S = \partial_{yy} S$ and $\partial_{xy} S = 0$.

**Part 2.** Since $B(u, v; x, y, A) = A^{-2} y^2 Z_{x,y}(u, v)$, we have $\partial_A B = -2B/A$. Differentiating $A F(B)$ in $A$ gives
$$
\partial_A [A F(B)] = F(B) - 2 B F'(B) = \frac{B^2}{(1+B)^2} - \frac{4 B^2}{(1+B)^3} = \frac{B^2(B - 3)}{(1+B)^3}.
$$
Differentiating a second time gives
$$
\partial_{AA} [A F(B)] = \big(F'(B) - 2 F'(B) - 2 B F''(B)\big)\left(-\frac{2B}{A}\right)
= \frac{2}{A} \big(B F'(B) + 2 B^2 F''(B)\big)
= \frac{12 B^2 (1 - B)}{A (1+B)^4}.
$$
For the $x$-derivative at fixed $(y, A)$, writing $\alpha_{m,n} = u + m + x(v+n)$, $\beta_{m,n} = v + n$, and $r_{m,n}^2 = \alpha_{m,n}^2 + y^2 \beta_{m,n}^2$:
$$
\partial_x (r^{-4}) = -4 \alpha \beta r^{-6}, \qquad
\partial_{xx} (r^{-4}) = 4 \beta^2 (6 \alpha^2 - r^2) r^{-8}.
$$
Near $(u, v) = (0, 0)$, the $(0,0)$ term has $B \sim r^{-4}$, $B_x = O(r^{-4})$, $B_{xx} = O(r^{-4})$, while $F'(B) = O(r^{8})$ and $F''(B) = O(r^{12})$, so $F''(B) B_x^2 + F'(B) B_{xx} = O(r^4) \to 0$. This order cannot be improved in general: the rescaled formulas of the near case below give, along every fixed real direction approaching the pole with $\beta \ne 0$,
$$
F''(B)B_x^2 + F'(B)B_{xx} = 2s^2\bigl(-8\alpha^2\beta^2 - 4\beta^2 r^2\bigr) + o(r^4),
$$
where $\alpha = u + v/2$ and $\beta = v$ are the coordinates of the nearest term.

**Parts 3 & 4.** On the complex strips $|\operatorname{Im} u| \le 1/25$ and $|\operatorname{Im} v| \le 1/25$, Zhang and Cui's strip estimate (Section 17 of the pinned note) establishes $|Z/(Z+s^2)| \le 2$ for $3 \le s \le 17$, whence $|s^2/(Z+s^2)| = |1 - Z/(Z+s^2)| \le 3$. Thus on these strips:
- $|F(B)| \le 4$,
- $|B^2(B-3)/(1+B)^3| \le 4(2 + 9) = 44$,
- $|12 B^2(1-B)/(1+B)^4| \le 12 \cdot 4 \cdot 3 \cdot 5 = 720$,
- $|F''(B) B_x^2 + F'(B) B_{xx}| \le 2000$ (derived in the shape-strip lemma below).

The first three bounds follow by writing $p_0 = Z/(Z+s^2)$ and $t_0 = s^2/(Z+s^2)$, so that $|p_0| \le 2$ and $|t_0| \le 3$:
$$
\frac{B^2(B-3)}{(1+B)^3} = p_0^2 (p_0 - 3t_0),
\qquad
\frac{12 B^2(1-B)}{(1+B)^4} = 12 p_0^2 t_0 (t_0-p_0).
$$

**Lemma (shape second derivative on the strips).** Fix $3 \le s \le 17$. As in Section 17 of Zhang and Cui, let one of the coordinates $u, v$ have imaginary part of absolute value at most $\varepsilon = 1/25$, and let the other coordinate be real. For every such point,
$$
\mathcal{H} := F''(B) B_x^2 + F'(B) B_{xx}, \qquad |\mathcal{H}| \le 2000,
$$
where removable singularities are understood and the derivatives in $x$ are taken at the triangular shape with $y$ and $A$ fixed.

*Coordinate estimates.* Both basis vectors $e$ and $h$ have unit length. For each $(m,n)$, the continued vector is therefore $w + i d$, with $w, d \in \mathbb{R}^2$ and $|d| \le \varepsilon$. Set $r = |w|$ and write $w+id = (X,Y)$, so that $\alpha = X$, $\beta = 2Y/\sqrt{3}$ and $q = X^2+Y^2 = r^2-|d|^2+2i\,w\cdot d$. Then $|X|^2+|Y|^2 = r^2+|d|^2 \le r^2+\varepsilon^2$. Since $2|X||Y| \le |X|^2+|Y|^2$ and $1/\sqrt{3} < k := 7/12$,
$$
|\alpha\beta| \le k\,(r^2+\varepsilon^2), \qquad |\beta|^2 \le \tfrac43 (r^2+\varepsilon^2), \qquad |q| \le (r+\varepsilon)^2.
$$
For an individual term $z=q^{-2}$,
$$
z_x = -4\alpha\beta\,q^{-3}, \qquad z_{xx}=24\alpha^2\beta^2\,q^{-4}-4\beta^2\,q^{-3}.
$$
Excluding at most one central term, each remaining term is associated with a nonzero lattice vector as in Section 17 of Zhang and Cui, and the series for $Z$, $Z_x$ and $Z_{xx}$ over these terms converge locally uniformly, since their terms decay as $|g|^{-4}$. The two regions are separated by the threshold $1/8$ for the real distances.

*Far region.* Suppose every term has $r \ge 1/8$. Then $\operatorname{Re} q \ge r^2-\varepsilon^2 > 0$ and $|q| \ge r^2-\varepsilon^2$. Both functions
$$
\frac{2\varepsilon r}{r^2-\varepsilon^2}, \qquad \frac{r^2+\varepsilon^2}{r^2-\varepsilon^2}
$$
decrease for $r>\varepsilon$ (the derivative of the first has numerator $-2\varepsilon(r^2+\varepsilon^2)$). Hence, writing $q=a+ib$,
$$
\frac{|b|}{a} \le \frac{2\varepsilon/8}{1/64-\varepsilon^2} = \frac{400}{561} =: \tau < 1,
\qquad
\frac{r^2+\varepsilon^2}{|q|} \le \frac{1/64+\varepsilon^2}{1/64-\varepsilon^2}=\frac{689}{561}=:\sigma.
$$
For each term,
$$
\frac{\operatorname{Re} z}{|z|}=\frac{a^2-b^2}{a^2+b^2}\ge\frac{1-\tau^2}{1+\tau^2}=:c=\frac{154721}{474721}>0,
$$
because $(1-\chi)/(1+\chi)$ decreases in $\chi$. Thus $|Z|\ge\operatorname{Re} Z\ge c\sum |z_{m,n}|>0$, where the sum is over all lattice terms. Termwise,
$$
\left|\frac{z_x}{z}\right|=\frac{4|\alpha\beta|}{|q|}\le 4k\sigma,
\qquad
\left|\frac{z_{xx}}{z}\right|\le 24\frac{|\alpha\beta|^2}{|q|^2}+4\frac{|\beta|^2}{|q|}
\le 24k^2\sigma^2+\frac{16}{3}\sigma.
$$
Summing absolute values of the derivative terms and dividing by $|Z|$ gives
$$
\left|\frac{Z_x}{Z}\right|\le\frac{4k\sigma}{c}<9,
\qquad
\left|\frac{Z_{xx}}{Z}\right|\le\frac{24k^2\sigma^2+\frac{16}{3}\sigma}{c}<58.
$$
In this region the bounds on $p_0$ and $t_0$ improve. Since $\operatorname{Re} Z>0$,
$$
|Z+s^2|^2-|Z|^2=2s^2\operatorname{Re} Z+s^4>0,
\qquad |Z+s^2|\ge\operatorname{Re}(Z+s^2)>s^2,
$$
so $|p_0|<1$ and $|t_0|<1$. Also $|(s^2-2Z)/(Z+s^2)|=|t_0-2p_0|<3$. Using
$$
F'(B)B_{xx}=2\left(\frac{Z}{Z+s^2}\right)^2\left(\frac{s^2}{Z+s^2}\right)\frac{Z_{xx}}{Z},
\qquad
F''(B)B_x^2=2\left(\frac{Z}{Z+s^2}\right)^2\left(\frac{s^2}{Z+s^2}\right)\left(\frac{s^2-2Z}{Z+s^2}\right)\left(\frac{Z_x}{Z}\right)^2,
$$
we obtain $|\mathcal H|\le 2\cdot 3\cdot 9^2+2\cdot 58=602$.

*Near region.* Suppose some term has $r<1/8$. This term is unique because nonzero triangular lattice vectors have length at least $1$. By periodicity, take it to be $(m,n)=(0,0)$, and write $q_0$, $\alpha$, $\beta$ for its quantities. Let $Z_{\mathrm{rest}}$, $Z_{\mathrm{rest},x}$ and $Z_{\mathrm{rest},xx}$ denote the sums over the remaining terms. These and the central term satisfy, wherever $q_0\ne0$,
$$
\frac{Z_x}{Z}=\frac{-4\alpha\beta\,q_0^{-3}+Z_{\mathrm{rest},x}}{q_0^{-2}+Z_{\mathrm{rest}}},
\qquad
\frac{Z_{xx}}{Z}=\frac{24\alpha^2\beta^2\,q_0^{-4}-4\beta^2\,q_0^{-3}+Z_{\mathrm{rest},xx}}{q_0^{-2}+Z_{\mathrm{rest}}}.
$$
In the integrand these singular factors cancel against $Z+s^2$, as follows.

For a remaining vector $g=me+nh\ne0$, let $j=\max(|m|,|n|)$. There are $8j$ vectors on the shell $j$, and
$$
\frac{j^2}{2}\le |g|^2=m^2+mn+n^2\le 3j^2.
$$
The real distance $r_g$ of that term obeys
$$
r_g\ge |g|-\frac18\ge\frac78|g|,
\qquad
r_g\le |g|+\frac18\le\frac74 j+\frac18\le\frac{15}{8}j.
$$
Therefore
$$
\operatorname{Re} q_g\ge\left(\frac{49}{64}-\frac1{625}\right)|g|^2
\ge\frac34|g|^2\ge Cj^2,\qquad C=\frac38,
$$
and $r_g^2+\varepsilon^2\le \mathcal A j^2$ with $\mathcal A=(15/8)^2+\varepsilon^2$. Summing over the shell gives bounds of the form constant times $j^{-3}$:
$$
\begin{aligned}
\sum_{g\ne0}|z_g|&\le 57\sum_{j\ge1}j^{-3}\le\frac54\cdot57\le72,\\
\sum_{g\ne0}|\partial_x z_g|&\le1250\sum_{j\ge1}j^{-3}\le\frac54\cdot1250\le1600,\\
\sum_{g\ne0}|\partial_{xx}z_g|&\le43800\sum_{j\ge1}j^{-3}\le\frac54\cdot43800\le55000.
\end{aligned}
$$
Indeed the exact shell coefficients are
$$
\frac{8}{C^2}<57,\qquad
\frac{32k\mathcal A}{C^3}<1250,\qquad
8\left(\frac{24k^2\mathcal A^2}{C^4}+\frac{16\mathcal A}{3C^3}\right)<43800,
$$
and $\sum_{j\ge1}j^{-3}\le1+\frac18+\int_2^\infty x^{-3}\,dx=\frac54$.

Now set $D=Z+s^2$ and define the rescaled quantities
$$
U=q_0^2 Z,\qquad W=q_0^2D,\qquad
\mathcal V_x=q_0^3Z_x,\qquad \mathcal V_{xx}=q_0^4Z_{xx}.
$$
Direct substitution of $B=Z/s^2$ into $F'$ and $F''$ yields
$$
F''(B)B_x^2=\frac{2s^2(s^2-2Z)Z_x^2}{D^4}
=\frac{2s^2(s^2q_0^2-2U)\mathcal V_x^2}{W^4},
$$
$$
F'(B)B_{xx}=\frac{2s^2 Z Z_{xx}}{D^3}
=\frac{2s^2 U\mathcal V_{xx}}{W^3}.
$$
The right-hand sides extend holomorphically through $q_0=0$, because
$$
\begin{aligned}
U&=1+q_0^2Z_{\mathrm{rest}},&
W&=1+q_0^2(Z_{\mathrm{rest}}+s^2),\\
\mathcal V_x&=-4\alpha\beta+q_0^3Z_{\mathrm{rest},x},&
\mathcal V_{xx}&=24\alpha^2\beta^2-4\beta^2q_0+q_0^4Z_{\mathrm{rest},xx}.
\end{aligned}
$$
Use $|q_0|\le (1/8+1/25)^2=1089/40000=:Q_0$, $|\alpha\beta|\le kQ_0$, $|\beta|^2\le\frac43 Q_0$ and $s^2\le289$. The tail bounds above give
$$
\begin{aligned}
|W|&\ge1-Q_0^2(72+289)\ge\frac{73}{100},&
|U|&\le1+72Q_0^2\le\frac{106}{100},\\
|\mathcal V_x|&\le4kQ_0+1600Q_0^3\le\frac1{10},&
|\mathcal V_{xx}|&\le24k^2Q_0^2+\frac{16}{3}Q_0^2+55000Q_0^4\le\frac{41}{1000}.
\end{aligned}
$$
Consequently,
$$
|F''(B)B_x^2|\le
\frac{2\cdot289\left(289Q_0^2+2\cdot\frac{106}{100}\right)\left(\frac1{10}\right)^2}{\left(\frac{73}{100}\right)^4}<48,
\qquad
|F'(B)B_{xx}|\le
\frac{2\cdot289\cdot\frac{106}{100}\cdot\frac{41}{1000}}{\left(\frac{73}{100}\right)^3}<65.
$$
Thus $|\mathcal H|<113$ in the near region, and $|\mathcal H|\le602\le2000$ on both strips. All numerical comparisons in this lemma are checked with exact rational arithmetic in `check_strip_shape` of `verify_certificate.py`.

*The separate logarithmic ratios on the whole strip.* Uniform bounds on $Z_x/Z$ and $Z_{xx}/Z$ cannot hold throughout the complex strips. For example, take the physical vector with real part $(0,1/25)$ and imaginary shift of $u$ by $i/25$. Then $\alpha=i/25$, $\beta=2/(25\sqrt3)$ and $q_0=0$, while $\alpha\beta\ne0$. Approaching this point,
$$
q_0^2 Z\to1,\qquad q_0^3Z_x\to-4\alpha\beta,\qquad q_0^4Z_{xx}\to24\alpha^2\beta^2,
$$
so both ratios are unbounded there. The near-region argument above bounds their combined contribution to $\mathcal H$ without asserting separate uniform bounds on these ratios. As a real point tends to the pole, the rescaled formulas also give the fourth-order vanishing stated in Part 2: substituting $U,W\to1$ yields the leading expression
$$
2s^2\bigl[-2(16\alpha^2\beta^2)+24\alpha^2\beta^2-4\beta^2r^2\bigr]
=2s^2(-8\alpha^2\beta^2-4\beta^2r^2).
$$

**Whole-interval certificate for the Hessian.** Let $I=[7.7812,8.0000]$. The verifier computes the enclosure of $C_\triangle$ and a bracket, contained in $I$, for every maximising $s_*$. To certify the Hessian throughout $I$, use the same $64\times64$ grids and the same enclosures of $Z$, $Z_x$ and $Z_{xx}$ as for the point evaluations. For each non-pole grid point, let $[Z^-,Z^+]$ be its enclosure, with $Z^->0$. For all $s\in I$,
$$
B\in\left[\frac{Z^-}{8^2},\frac{Z^+}{(7.7812)^2}\right],
\qquad \omega:=\frac{B}{1+B}\in[\omega^-,\omega^+]\subset[0,1].
$$
The integrands become polynomials:
$$
\begin{aligned}
\frac{12B^2(1-B)}{(1+B)^4}&=G(\omega):=12\omega^2-36\omega^3+24\omega^4,\\
F''(B)B_x^2+F'(B)B_{xx}&=\lambda^2 H_1(\omega)+\mu H_2(\omega),\\
H_1(\omega)&=2\omega^2-8\omega^3+6\omega^4,\qquad H_2(\omega)=2\omega^2-2\omega^3,
\end{aligned}
$$
where $\lambda=Z_x/Z$ and $\mu=Z_{xx}/Z$ do not depend on $s$. Indeed $H_1=B^2F''(B)$ and $H_2=BF'(B)$. At the pole all these integrands are zero.

The quotient of two real intervals with a positive denominator interval has its extrema among the four quotients of endpoints. This encloses $\lambda$ and $\mu$, and hence $\lambda^2$. Let $\lambda^2\in[\Lambda^-,\Lambda^+]$ and $\mu\le\mu^+$, and choose a rational centre $\lambda_c$ with $|\lambda^2-\lambda_c|\le\varrho$. Since $H_2\ge0$ on $[0,1]$ and the degree-16 Bernstein coefficients of $H_1$ on $[0,1]$ lie in $[-9/20,9/20]$,
$$
\lambda^2H_1(\omega)+\mu H_2(\omega)
\le \lambda_cH_1(\omega)+\mu^+H_2(\omega)+\frac9{20}\varrho.
$$
For a polynomial $P$ written as degree at most $N$ on an interval $[\omega^-,\omega^+]$, substitute $\omega=\omega^-+(\omega^+-\omega^-)t$. If $P=\sum_{j=0}^N c_jt^j$, its Bernstein coefficients are
$$
b_k=\sum_{j=0}^k\frac{\binom{k}{j}}{\binom{N}{j}}c_j,\qquad k=0,\dots,N.
$$
The Bernstein basis functions are nonnegative and sum to one on $[0,1]$, so $P\le\max_k b_k$ on that interval. The verifier applies this to $G$ and to $\lambda_cH_1+\mu^+H_2$ at every grid point, averaging the shape integrand over the three rotations as before and rounding every grid upper bound upward.

Adding the quadrature errors, which hold uniformly for $s\in I$, gives an upper bound $M_{AA}<0$ for the integral of $G(\omega)$ and an upper bound $M_{xx}<0$ for the integral of the shape integrand. For every $s\in I$, therefore,
$$
\partial_{AA}S\le\frac{M_{AA}}{\pi_{\mathrm{hi}} A_{\mathrm{hi}}}\le-0.006165,
\qquad
\partial_{xx}S\le\frac{A_{\mathrm{lo}}M_{xx}}{\pi_{\mathrm{hi}}}\le-0.036405,
$$
where $\pi_{\mathrm{hi}}$ is the upper rational bound for $\pi$, and $A_{\mathrm{lo}}$ and $A_{\mathrm{hi}}$ are respectively a lower bound for $\frac{\sqrt3}{2}\,7.7812$ and an upper bound for $\frac{\sqrt3}{2}\,8$.

As $A=\frac{\sqrt3}{2}s$ increases with $s$, the function $A\mapsto\partial_AS(\tau_\triangle,A)$ is strictly decreasing on the image of $I$. It changes from positive at $s=7.85$ to negative at $s=7.95$, so it has exactly one zero there. Every global maximiser of $T$ lies in $I$ and is stationary, hence the maximiser is unique. Part 1 and the two negative diagonal bounds then show that its 3D Hessian is negative definite.

The exact same strip bound $|F(B)| \le 4$ holds for the square lattice ($|m e_1 + n e_2|^2 = m^2 + n^2 \ge \max(|m|, |n|)^2$). By the 2D periodic trapezoidal error bound $\frac{4 M}{e^{2\pi n / 25} - 1}$ and $D_6$ (resp. $D_4$) orbit reduction, `verify_certificate.py` certifies all stated enclosures and inequalities in pure integer/rational arithmetic. $\square$

---

## 4. Theorem 3: Non-Analytic Cusp Penalty for Identical Scaled-Cluster Splitting at Every Site of a Bravais Lattice ($D \ge 2$)

### Statement (Theorem 3)

Let $\Lambda \subset \mathbb{R}^2$ be any Bravais lattice with reciprocal cell $Q$, and let $\mu = \sum_{i=1}^D p_i \delta_{y_i}$ ($D \ge 2$, $p_i > 0$, $\sum_i p_i = 1$) be any non-degenerate finite probability measure centered at $\sum_i p_i y_i = 0$ with positive trace covariance $\operatorname{tr}(\operatorname{Cov}(\mu)) = \sum_{i=1}^D p_i |y_i|^2 > 0$. Let $\mu_\delta = \sum_{i=1}^D p_i \delta_{\delta y_i}$ be the scaled cluster replacing each lattice site $z \in \Lambda$ by $\{z + \delta y_i\}_{i=1}^D$. Then as $\delta \downarrow 0$:
$$
S(\Lambda, \mu_\delta) - S(\Lambda)
= -\kappa(\Lambda)\, \operatorname{tr}(\operatorname{Cov}(\mu))\, \delta^2 \log\frac{1}{\delta} + O(\delta^2),
$$
where the strictly positive lattice constant is
$$
\kappa(\Lambda) := \frac{1}{|Q|} \int_Q F'\!\big(Z_{\Lambda^*}(\xi)\big)\,d\xi > 0.
$$
In particular, replacing every site of any Bravais lattice by the same sufficiently small scaled cluster $\mu_\delta$ ($D \ge 2$) strictly decreases the Fisher score for all sufficiently small $\delta > 0$. For the optimal triangular lattice ($s_* \in [7.7812, 8.0000]$), pure-rational arithmetic certifies
$$
0.186997 < \kappa_\triangle < 0.190982.
$$

### Proof

Let $u_0 = (\sqrt{p_1}, \dots, \sqrt{p_D})^\top \in \mathbb{C}^D$ ($\|u_0\| = 1$) and let $P_\perp = I - u_0 u_0^*$. Writing $S_\mu(k) = \sum_{i=1}^D p_i e^{i k \cdot y_i}$ for the characteristic function of $\mu$, we have $\langle u_0, v_g \rangle = S_\mu(\delta g)$ (conjugating out the diagonal $\xi$-phase, which does not change the spectrum of $B(\xi)$). In the orthogonal decomposition $\mathbb{C}^D = \mathbb{C} u_0 \oplus u_0^\perp$,
$$
B(\xi) = \begin{pmatrix} a(\xi) & c(\xi)^* \\ c(\xi) & D_\perp(\xi) \end{pmatrix},
$$
where $a(\xi) = \sum_{g \in \Lambda^*} |\xi+g|^{-4} |S_\mu(\delta(\xi+g))|^2 = Z(\xi) - \operatorname{tr} D_\perp(\xi)$, and
$$
\operatorname{tr} D_\perp(\xi) = \sum_{g \in \Lambda^*} |\xi+g|^{-4} \big(1 - |S_\mu(\delta(\xi+g))|^2\big).
$$
Since $\sum_i p_i y_i = 0$, Taylor expansion gives $1 - |S_\mu(k)|^2 = \sum_i p_i (k \cdot y_i)^2 + O(|k|^4)$ for $|k| \le 1$ and $0 \le 1 - |S_\mu(k)|^2 \le 1$ everywhere. Splitting the sum at $|\xi+g| \le 1/\delta$ and comparing the lattice sum to the radial integral $\frac{1}{|Q|} \int_1^{1/\delta} r^{-4} \cdot \frac{1}{2} r^2 \operatorname{tr}(\operatorname{Cov}(\mu)) \cdot 2\pi r\,dr$ yields, uniformly for $\xi \in Q$,
$$
\operatorname{tr} D_\perp(\xi) = \frac{\pi}{|Q|} \operatorname{tr}(\operatorname{Cov}(\mu))\, \delta^2 \log\frac{1}{\delta} + O(\delta^2).
$$
For the off-diagonal block $c(\xi) = \sum_g |\xi+g|^{-4} \overline{S_\mu(\delta(\xi+g))}\, P_\perp v_g$, we have $\|P_\perp v_g\| \le \min(1, C \delta |\xi+g|)$, whence $\|c(\xi)\| = O(\delta)$ uniformly away from $\xi = 0$ and $\|c(\xi)\| = O(\delta |\xi|^{-3})$ near $\xi = 0$. By the Schur complement for the largest eigenvalue $\lambda_1(\xi)$ of $B(\xi)$,
$$
0 \le \lambda_1(\xi) - a(\xi) = O\!\left(\frac{\|c(\xi)\|^2}{a(\xi) - \|D_\perp(\xi)\|}\right)
= \begin{cases} O(\delta^2) & (|\xi| \ge r_0), \\ O(\delta^2 |\xi|^{-2}) & (|\xi| < r_0). \end{cases}
$$
Since $F'(Z(\xi)) = O(|\xi|^{12})$ near $\xi = 0$, the product $F'(Z(\xi))(\lambda_1(\xi) - a(\xi)) = O(\delta^2)$ is uniformly integrable on $Q$. Moreover, $\sum_{j \ge 2} \lambda_j(\xi) = Z(\xi) - \lambda_1(\xi) = \operatorname{tr} D_\perp(\xi) + O(\lambda_1 - a)$, and since $F(x) \le x^2$ on $[0, \infty)$,
$$
0 \le \sum_{j \ge 2} F(\lambda_j(\xi)) \le \left(\sum_{j \ge 2} \lambda_j(\xi)\right)^2 = O\big(\delta^4 \log^2(1/\delta)\big)
$$
away from $\xi = 0$ (and bounded by $D$ on $|\xi| < \delta$, which has area $O(\delta^2)$). Expanding $F(\lambda_1(\xi)) - F(Z(\xi)) = -F'(Z(\xi)) \operatorname{tr} D_\perp(\xi) + O(F'(Z)(\lambda_1 - a)) + O(\delta^4 \log^2(1/\delta))$ and integrating $\frac{1}{\pi} \int_Q (\cdots)\,d\xi$ cancels the factor of $\pi$ and yields
$$
S(\Lambda, \mu_\delta) - S(\Lambda) = -\left(\frac{1}{|Q|} \int_Q F'(Z(\xi))\,d\xi\right) \operatorname{tr}(\operatorname{Cov}(\mu))\, \delta^2 \log\frac{1}{\delta} + O(\delta^2).
$$
On the complex strip $|\operatorname{Im} u|, |\operatorname{Im} v| \le 1/25$, $|F'(B)| = 2|Z/(Z+s^2)||s^2/(Z+s^2)|^2 \le 36$, and `verify_certificate.py` certifies $\kappa_\triangle \in (0.186997, 0.190982)$ across $s \in [7.7812, 8.0000]$. $\square$

---

## 5. Theorem 4: Pure Weight Modulation at Fixed Sites Across All Supercells $M \ge 2$

### Statement (Theorem 4)

Let $\tilde{\Lambda} \subset \Lambda_\triangle$ be **any** sublattice (supercell) of the optimal triangular lattice $\Lambda_\triangle$ of arbitrary finite index $M = [\Lambda_\triangle : \tilde{\Lambda}] \ge 2$, with sites $\{x_1, \dots, x_M\} = \Lambda_\triangle / \tilde{\Lambda}$. Consider any smooth mass-preserving weight perturbation $p_j(t) = \frac{1}{M}(1 + t \varepsilon_j)$ with $\sum_{j=1}^M \varepsilon_j = 0$ and $\varepsilon \not\equiv 0$.

1. **(Exact Bloch-diagonalized second variation)** Writing $\hat{\varepsilon}_\eta = \frac{1}{M} \sum_{j=1}^M \varepsilon_j e^{-i \eta \cdot x_j}$ for $\eta \in (\tilde{\Lambda}^* / \Lambda_\triangle^*) \setminus \{0\}$, the first variation vanishes and the second variation decouples exactly as
   $$
   \left.\frac{d^2 S}{dt^2}\right|_{t=0}
   = \sum_{\eta \in (\tilde{\Lambda}^* / \Lambda_\triangle^*) \setminus \{0\}} |\hat{\varepsilon}_\eta|^2\, \mathcal{M}(\eta),
   $$
   where, for every wave-vector $\eta \in \mathbb{R}^2 / \Lambda_\triangle^*$,
   $$
   \mathcal{M}(\eta) := \frac{1}{\pi} \int_Q \mathcal{K}\big(B(\xi), B(\xi + \eta)\big)\,d\xi,
   \qquad
   \mathcal{K}(a, b) := a b\, \frac{F'(a) - F'(b)}{a - b}
   = \frac{2 a b\big(1 - a b (3 + a + b)\big)}{(1+a)^3 (1+b)^3}.
   $$

2. **(Uniform negativity across all $\eta$ and all $M \ge 2$)** Across the entire optimal scale bracket $s \in [7.7812, 8.0000]$, pure-rational exact arithmetic certifies $B_{\min} := \min_{\xi \in Q} B(\xi) > b_0 := \frac{45}{100}$ (specifically $B_{\min} \ge 0.454168$) and
   $$
   \sup_{\eta \in \mathbb{R}^2 / \Lambda_\triangle^*} \mathcal{M}(\eta)
   \le \frac{1}{\pi} \int_Q \psi_{b_0}\big(B(\xi)\big)\,d\xi
   \le -0.035566 < 0,
   $$
   where $\psi_{b_0}(a) = \frac{2a(c_0 - c_1 a)}{(1+a)^3}$ with $c_0 = \frac{b_0}{(1+b_0)^3}$ and $c_1 = \frac{b_0^2(3+b_0)}{(1+b_0)^3}$. Thus **no** pure weight modulation, with all sites kept fixed, in any finite supercell of any index $M \ge 2$ can locally improve upon the triangular lattice.

### Proof

**Part 1.** In the site basis of $\Lambda_\triangle / \tilde{\Lambda}$, $B(\xi; t) = D(t) B_0(\xi) D(t)$ where $D(t) = \operatorname{diag}(\sqrt{1 + t \varepsilon_j}) = I + \frac{t}{2} E - \frac{t^2}{8} E^2 + O(t^3)$ with $E = \operatorname{diag}(\varepsilon_j)$. Passing to the unitary discrete Fourier basis $\{|\kappa\rangle : \kappa \in \tilde{\Lambda}^* / \Lambda_\triangle^*\}$, $B_0(\xi)$ is diagonal with eigenvalues $B_\kappa = B(\xi + \kappa)$, while $E_{\kappa, \kappa'} = \hat{\varepsilon}_{\kappa - \kappa'}$ with $E_{\kappa, \kappa} = \hat{\varepsilon}_0 = 0$. Expanding $B(\xi; t) = B_0 + t B_1 + t^2 B_2 + O(t^3)$ gives
$$
B_1 = \frac{1}{2}(E B_0 + B_0 E), \qquad B_2 = \frac{1}{4} E B_0 E - \frac{1}{8}(E^2 B_0 + B_0 E^2).
$$
Since $(B_1)_{\kappa, \kappa} = 0$, the first variation vanishes. By the Daleckii--Krein second-derivative formula for spectral traces,
$$
\left.\frac{d^2}{dt^2} \operatorname{tr} F\big(B(\xi; t)\big)\right|_{t=0}
= 2 \operatorname{tr}\big(F'(B_0) B_2\big) + \sum_{\kappa, \kappa'} \frac{F'(B_\kappa) - F'(B_{\kappa'})}{B_\kappa - B_{\kappa'}} \big|(B_1)_{\kappa, \kappa'}\big|^2.
$$
Substituting $(B_1)_{\kappa, \kappa'} = \frac{1}{2}(B_\kappa + B_{\kappa'})\hat{\varepsilon}_{\kappa - \kappa'}$ and $(B_2)_{\kappa, \kappa} = \frac{1}{4} \sum_{\kappa'} (B_{\kappa'} - B_\kappa) |\hat{\varepsilon}_{\kappa - \kappa'}|^2$, and symmetrizing the first sum over $(\kappa, \kappa')$, we obtain
$$
2 \operatorname{tr}\big(F'(B_0) B_2\big) = -\frac{1}{4} \sum_{\kappa, \kappa'} (F'(B_\kappa) - F'(B_{\kappa'}))(B_\kappa - B_{\kappa'}) |\hat{\varepsilon}_{\kappa - \kappa'}|^2.
$$
Combining both terms via $(B_\kappa + B_{\kappa'})^2 - (B_\kappa - B_{\kappa'})^2 = 4 B_\kappa B_{\kappa'}$ yields
$$
\left.\frac{d^2}{dt^2} \operatorname{tr} F\big(B(\xi; t)\big)\right|_{t=0}
= \sum_{\kappa, \kappa'} |\hat{\varepsilon}_{\kappa - \kappa'}|^2\, \mathcal{K}(B_\kappa, B_{\kappa'}).
$$
Integrating over the supercell Brillouin zone $\tilde{Q}$ (of area $|Q|/M$) and unfolding the sum over $\kappa \in \tilde{\Lambda}^*/\Lambda_\triangle^*$ to $Q$ gives the stated formula. The algebraic identity for $\mathcal{K}(a, b)$ follows directly from
$$
a(1+b)^3 - b(1+a)^3 = (a - b)\big(1 - 3ab - ab(a+b)\big).
$$

**Part 2.** Differentiating $\mathcal{K}(a, b)$ in $b$ gives
$$
\frac{\partial}{\partial b} \left(\frac{b(1 - 3ab - a^2 b - a b^2)}{(1+b)^3}\right)
= \frac{a^2 b^2 - 2(1 + 3a + a^2) b + 1}{(1+b)^4}
=: \frac{N(a, b)}{(1+b)^4}.
$$
For $a \ge b_0 = 9/20$, $N(a, b_0) = a^2 b_0(b_0 - 2) - 6 a b_0 + (1 - 2b_0) \le N(b_0, b_0) < -1 < 0$. Since $N(a, b)$ is a convex quadratic in $b$ with positive leading coefficient $a^2$, it changes sign from negative to positive exactly once on $(b_0, \infty)$, so for every $a \ge b_0$,
$$
\sup_{b \ge b_0} \mathcal{K}(a, b) = \max\big(\mathcal{K}(a, b_0),\ \mathcal{K}(a, \infty)\big).
$$
Now compare both endpoints to $\psi_{b_0}(a) = \frac{2a(c_0 - c_1 a)}{(1+a)^3}$:
- $\mathcal{K}(a, b_0) = \psi_{b_0}(a) - \frac{2 b_0^2 a^3}{(1+b_0)^3 (1+a)^3} < \psi_{b_0}(a)$ for all $a > 0$;
- $\mathcal{K}(a, \infty) = -\frac{2a^2}{(1+a)^3} < \psi_{b_0}(a)$ for all $a > 0$ because $c_0 > 0$ and $c_1 < 1$.

Thus $\mathcal{K}(a, b) \le \psi_{b_0}(a)$ for all $a, b \ge b_0$. In `verify_certificate.py`, we certify $B_{\min} \ge 0.454168 > 0.45 = b_0$ across $s \in [7.7812, 8.0000]$ via a $96 \times 48$ exact integer cover of $[0, 1] \times [0, 1/2]$, and certify $\frac{1}{\pi} \int_Q \psi_{b_0}(B(\xi))\,d\xi \le -0.035566 < 0$ via exact $D_6$ strip quadrature (using $|\psi_{b_0}(B)| \le 12$ on $|\operatorname{Im}| \le 1/25$ and exact unimodality of $\psi_{b_0}$ on $[b_0, \infty)$). $\square$

**Scope of Theorems 3 and 4.** These theorems cover only identical scaled-cluster splitting at every site (Theorem 3) and pure weight modulation at fixed sites (Theorem 4). Displacements of sites within a supercell and site-dependent splittings remain open.

---

## 6. Theorem 5: Exact Multi-Site Subadditivity Barrier (Sharp Threshold $\sqrt{2}$)

### Statement (Theorem 5)

1. **(Exact algebraic identity)** For all $a, b \ge 0$ with $s = a + b$ and $p = a b$,
   $$
   F(a) + F(b) - F(a + b)
   = \frac{p\big(p (s^2 + 4s + 2) - 2(1 + s)\big)}{(1+a)^2 (1+b)^2 (1+s)^2},
   $$
   and at the AM--GM boundary $p = s^2/4$,
   $$
   \frac{s^2}{4}(s^2 + 4s + 2) - 2(1 + s) = \frac{1}{4}(s^2 - 2)(s + 2)^2.
   $$
2. **(Universal spectral subadditivity below $\sqrt{2}$)** For every $D \ge 1$ and every $D \times D$ positive semidefinite matrix $B$ with $\operatorname{tr}(B) \le \sqrt{2}$,
   $$
   \operatorname{tr} F(B) \le F(\operatorname{tr} B),
   $$
   with strict inequality whenever $\operatorname{rank}(B) \ge 2$ and $\operatorname{tr}(B) < \sqrt{2}$. The threshold $\sqrt{2}$ is sharp: for $a = b = s/2$ with $s > \sqrt{2}$, $F(a) + F(b) > F(a + b)$.
3. **(Brillouin-zone dominance on $\Lambda_\triangle$)** For every multi-site motif ($D \ge 2$) supported on a periodic lattice with reciprocal lattice $\Lambda^*$ and every $\xi \in Q$ where $Z_{\Lambda^*}(\xi) \le \sqrt{2}$, the single-site Bravais motif pointwise dominates: $\operatorname{tr} F(B(\xi)) \le F(Z_{\Lambda^*}(\xi))$. On the optimal triangular lattice across $s \in [7.7812, 8.0000]$, pure-rational exact arithmetic certifies that this $D = 1$ dominance region covers at least $101/192 > 52.6\%$ of the entire Brillouin zone $Q$.

### Proof

With $s = a + b$ and $p = ab$, $(1+a)(1+b) = 1 + s + p$ and
$$
a^2(1+b)^2 + b^2(1+a)^2 = (s + 2p)^2 - 2p(1 + s + p) = s^2 + p(2s - 2) + 2p^2.
$$
Multiplying by $(1+s)^2$ and subtracting $s^2(1+s+p)^2$ yields
$$
p\big[(2s - 2)(1+s)^2 - 2s^2(1+s) + p(2(1+s)^2 - s^2)\big]
= p\big[p(s^2 + 4s + 2) - 2(1 + s)\big].
$$
Since $p \le s^2/4$ and $s^2 + 4s + 2 > 0$, the numerator is at most $\frac{p}{4}(s^2 - 2)(s + 2)^2 \le 0$ whenever $s \le \sqrt{2}$, proving $F(a) + F(b) \le F(a + b)$. Induction on $D$ immediately yields $\sum_{j=1}^D F(\lambda_j) \le F(\sum_{j=1}^D \lambda_j)$ for any nonnegative eigenvalues $\lambda_1, \dots, \lambda_D$ summing to $\operatorname{tr}(B) \le \sqrt{2}$. Applying this to $B(\xi)$ (which has $\operatorname{tr} B(\xi) = Z_{\Lambda^*}(\xi)$) and certifying $\operatorname{meas}\{\xi \in Q : Z(\xi)/s_{\mathrm{lo}}^2 \le \sqrt{2}\} / |Q| \ge 101/192$ via a $48 \times 24$ exact integer cover in `verify_certificate.py` completes the proof. $\square$

---

## 7. Remaining Open Gap

Two complementary problems remain open to achieve a full proof of $C = C_\triangle$:
1. **Bravais global closure on $\mathcal{K}$:** Ruling out secondary Bravais maxima inside the compact 3D region $\mathcal{K}$ away from the certified local basin of $(\tau_\triangle, A_*)$ and the square lattice.
2. **Global multi-site upper bound:** Extending the local results for identical scaled-cluster splitting and pure weight modulation (Theorems 3--4) and the weak-mode subadditivity barrier (Theorem 5) to a global upper bound $S(\Lambda, \{x_i, p_i\}) \le C_\triangle$ over arbitrary finite-site periodic motifs ($D \ge 2$) in the strong-mode pole region $Z_{\Lambda^*}(\xi) > \sqrt{2}$.

Displacements of sites within a supercell and site-dependent splittings remain open; neither Theorem 3 nor Theorem 4 addresses these perturbations.
