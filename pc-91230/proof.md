# Certified Partial Progress on PC-91230: Projection-Area Bounds, Complete Resolution of Cones, Partial Bounds for Bodies of Revolution, and Infinite-Dimensional Rigidity of the Tapered Triangular Prism

## 1. Problem Setup and Affine Reduction

Let $K \subset \mathbb{R}^3$ be a compact convex solid with nonempty interior, uniform mass density, centroid $0$, and covariance matrix
$$
C_K = \frac{1}{|K|} \int_K x x^\top \, dx.
$$
Its inertia tensor about the centroid is proportional to $\operatorname{tr}(C_K) I - C_K$. Under equal equatorial principal moments $I_1 = I_2 < I_3$ and rigid rotation about a unit eigenvector $e_3$ for $I_3$, the equator-on opposition lightcurve amplitude ratio is
$$
R = \frac{\max_{|v|=1,\, v \perp e_3} A_K(v)}{\min_{|v|=1,\, v \perp e_3} A_K(v)}, \qquad A_K(v) = \operatorname{area}(\operatorname{proj}_{v^\perp} K).
$$
As established in the problem proposal (Zhang & Cui, Issue #10996, §§3-4), whitening $K \mapsto C_K^{-1/2} K$ reduces the supremum $C_* = \sup R$ to the full spherical brightness ratio among *normalized* convex bodies ($\mathbb{E}_K[X] = 0$, $C_K = I_3$):
$$
D(K) = \frac{\max_{|u|=1} A_K(u)}{\min_{|v|=1} A_K(v)}, \qquad C_* = \sup_{K \text{ normalized}} D(K),
$$
with the affine-invariant formula $F_K(v) = |v| A_K(v/|v|) / \sqrt{v^\top C_K^{-1} v}$ and $D(K) = \max_{v \ne 0} F_K(v) / \min_{v \ne 0} F_K(v)$.

Let $t_0 \in (0, 1)$ be the unique positive root of
$$
P_5(t) = 4t^5 + 29t^4 + 60t^3 + 26t^2 - 48t - 51 = 0,
$$
and let
$$
B^2 = \frac{3t_0^4 + 20t_0^3 + 62t_0^2 + 92t_0 + 43}{2(t_0 + 2)(t_0^3 + 2t_0^2 + 3t_0 + 4)}.
$$
The candidate maximizer $K_0$ is the tapered triangular prism with fiber lengths proportional to $(t_0, 1, 1)$ over a triangle, which achieves $D(K_0)^2 = B^2 \approx 3.6697804557$. The proposal of Zhang and Cui had established $B \le C_* < 3$ ($C_*^2 < 9$), $D(K)^2 \le 11/3$ for all constant-thickness prisms, and $D(K)^2 \le B^2$ for 3-segment tapered triangular prisms.

### Earlier submissions and previously known results

Before this package was submitted (#12321, 2026-12-28), [Qingyun Qian, #12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089) (accepted) had proved more generally that a brightest view satisfies $R^2 \le \frac{27}{10}(1+3\delta^2)$, where $\delta$ measures the departure of the chord midpoint from an affine function; in particular, every brightest view with affine chord midpoint has $R^2 \le 27/10$ ([pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e034d9a1d4b1f9fb0b17bef49c5ef8f72118540e/problems/astrophysics/PC-091230-chord-envelope/proof.md), section "Curvature test"). Equatorial directions of a normalized body of revolution are mirror-symmetric, so their chord midpoints are zero; the equatorial bound in Theorem 3 is therefore also a special case of that result. [#12216](https://github.com/OpenRSI-Foundation/physics-commons/issues/12216) (DTitovAI, accepted), also posted earlier, states $R^2 \le B^2$ for the class of affine tapers over convex footprints with a transverse spanning chord described in that issue.

The bound $D(K)^2 \le 27/10$ in Theorem 1(2) and the equatorial bound in Theorem 3 are **re-derivations of #12089**. This note additionally records the equality characterization for the projection-area bound $(A_K(u)/V)^2 \le 9/40$: equality holds if and only if $K$ is a symmetric double cone with base in $u^\perp$.

In this note we give four theorems under the stated hypotheses, including the re-derivations identified above. The other results presented here are the separable-direction bound in Theorem 1(1) and its equality case, the non-separable tetrahedral witness in Theorem 1(3), the equality characterization in Theorem 1(2), the cone bound in Theorem 2, the other moment-projection bounds and the axial estimate in Theorem 3, and the first-order rigidity statement in Theorem 4. Theorem 3 settles the conjectured bound $D(K)^2 \le B^2$ for a body of revolution only when a maximizing direction is equatorial. The axial estimate $D(K)^2 < 81/20$ lies above $B^2$ and does not prove the conjecture in that case. Oblique maximizing directions are not covered: already for the normalized right circular cylinder every maximizing direction is oblique, about 48 degrees from its axis. Exact algebraic steps are checked by a standalone pure-Python exact rational and 128-bit outward-rounded dyadic interval checker (`verify_certificate.py`, 311 exact checks + 13 adversarial negative controls, zero floating-point operations).

---

## 2. Theorem 1: Sharp Berwald Projection-Area Bounds for Separable and Affine-Midpoint Directions

For any normalized convex body $K \subset \mathbb{R}^3$ (volume $V = |K|$, centroid $0$, $C_K = I_3$) and any unit vector $u \in S^2$, write $P = \operatorname{proj}_{u^\perp}(K)$ with area $A = A_K(u)$, and represent $K$ in coordinates $(y, z) \in P \times \mathbb{R}$ (where $z = u \cdot x$) as
$$
K = \{(y, z) : y \in P,\; z_-(y) \le z \le z_+(y)\},
$$
with concave fiber length $l(y) = z_+(y) - z_-(y) \ge 0$ and chord midpoint $m(y) = \frac{1}{2}(z_+(y) + z_-(y))$. Recall the universal lower bound $A_K(v) / V \ge 1/\sqrt{12}$ for every $v \in S^2$, with equality if and only if $K$ is a right prism along $v$.

**Theorem 1.** Let $K \subset \mathbb{R}^3$ be normalized and $u \in S^2$.
1. *(Separable / planar-shadow directions)* Suppose there exists an affine function $L(y) = a^\top y + b$ on $P$ such that $z_-(y) \le L(y) \le z_+(y)$ for all $y \in P$ (equivalently, $K$ contains a planar section projecting onto the full silhouette $P$). Then
$$
\left(\frac{A_K(u)}{V}\right)^2 \le \frac{27}{80},
$$
with equality if and only if $K$ is a cone (pyramid) with base in a plane perpendicular to $u$. Consequently, if a maximizing direction $u$ of $K$ is separable, then
$$
D(K)^2 < \frac{81}{20} = 4.05 \qquad \left(D(K) < \frac{9}{2\sqrt{5}} \approx 2.012461\right).
$$
2. *(Affine-midpoint / mirror-symmetric directions; bound re-derived from [Qingyun Qian, #12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089))* Suppose $m(y)$ is affine on $P$ (in particular, if $K$ is reflection-symmetric across $u^\perp$). Then $m \equiv 0$ and
$$
\left(\frac{A_K(u)}{V}\right)^2 \le \frac{9}{40},
$$
with equality if and only if $K$ is a symmetric double cone (bipyramid) with base in $u^\perp$. Consequently, if a maximizing direction $u$ of $K$ has affine midpoint, then
$$
D(K)^2 \le \frac{27}{10} = 2.70 < B^2.
$$
The bound $D(K)^2 \le 27/10$ was proved earlier in #12089, which also covers near-affine midpoints. The argument below re-derives it; the characterization of equality in $(A_K(u)/V)^2 \le 9/40$ is recorded here in addition.
3. *(Necessity of separability)* The regular tetrahedron viewed perpendicular to two opposite edges achieves $(A_K(u)/V)^2 = 9/20 > 27/80$, showing that the separability hypothesis in (1) cannot be dropped.

### Proof of Theorem 1

**Part 1.** Set $u_+(y) = z_+(y) - L(y) \ge 0$ and $u_-(y) = L(y) - z_-(y) \ge 0$. Since $z_+$ is concave, $z_-$ is convex, and $L$ is affine, both $u_+$ and $u_-$ are nonnegative concave functions on the 2D convex body $P$, with $u_+ + u_- = l$. Let $V_+ = \int_P u_+$, $V_- = \int_P u_-$, so $V_+ + V_- = V$, and write $\alpha = V_+/V \in [0, 1]$.

Because $C_K = I_3$ and $\mathbb{E}_K[X] = 0$, the random variable $Z - a^\top Y$ has variance $1 + |a|^2 \ge 1$. On the other hand, conditioned on $Y = y$, $Z - L(y)$ is uniform on $[-u_-(y), u_+(y)]$, so
$$
\mathbb{E}[Z - L(Y)] = \frac{1}{2V} \int_P (u_+^2 - u_-^2) \, dy, \qquad \mathbb{E}[(Z - L(Y))^2] = \frac{1}{3V} \int_P (u_+^3 + u_-^3) \, dy.
$$
Therefore
$$
1 \le 1 + |a|^2 = \operatorname{Var}(Z - a^\top Y) = \frac{1}{3V} \int_P (u_+^3 + u_-^3) \, dy - \frac{1}{4V^2} \left( \int_P (u_+^2 - u_-^2) \, dy \right)^2.
$$
Define the normalized moments $t_{2\pm} = \frac{A}{V_\pm^2} \int_P u_\pm^2$ and $t_{3\pm} = \frac{A^2}{V_\pm^3} \int_P u_\pm^3$ (whenever $V_\pm > 0$; if $V_\pm = 0$ the corresponding terms vanish). By Berwald's inequality (1947) for nonnegative concave functions on a 2D convex set ($d = 2$), the map $p \mapsto \left(\binom{p+2}{2} \frac{1}{A} \int_P u_\pm^p\right)^{1/p}$ is nonincreasing in $p > 0$. Comparing $p = 1, 2, 3$ yields:
$$
6 t_{2\pm} \le 3^2 = 9 \implies t_{2\pm} \le \frac{3}{2}, \qquad 10 t_{3\pm} \le (6 t_{2\pm})^{3/2} \implies t_{3\pm} \le \frac{3\sqrt{6}}{5} t_{2\pm}^{3/2}.
$$
By Cauchy-Schwarz, $t_{2\pm} \ge 1$. Set $s_\pm = \sqrt{t_{2\pm}} \in [1, \sqrt{3/2}]$, $x = \alpha s_+ \ge 0$, and $y = (1 - \alpha) s_- \ge 0$. Then $S := x + y \le \sqrt{3/2}$ and $P_0 := x y \ge 0$. Substituting the Berwald bound gives
$$
\frac{A^2}{V^2} \le \frac{A^2}{V^2}(1 + |a|^2) \le \frac{\sqrt{6}}{5}(x^3 + y^3) - \frac{1}{4}(x^2 - y^2)^2.
$$
Using $x^3 + y^3 = S(S^2 - 3 P_0)$ and $(x^2 - y^2)^2 = S^2(S^2 - 4 P_0)$, the right-hand side equals
$$
\Phi(S, P_0) = \frac{\sqrt{6}}{5} S^3 - \frac{1}{4} S^4 + P_0 S \left(S - \frac{3\sqrt{6}}{5}\right).
$$
Since $S \le \sqrt{3/2}$ and $3/2 < 54/25 = (3\sqrt{6}/5)^2$, we have $S - 3\sqrt{6}/5 < 0$ on $(0, \sqrt{3/2}]$. Thus the $P_0$-term is nonpositive (zero iff $P_0 = 0$, i.e. $\alpha \in \{0, 1\}$). The remaining function $g(S) = \frac{\sqrt{6}}{5} S^3 - \frac{1}{4} S^4$ has derivative $g'(S) = S^2(\frac{3\sqrt{6}}{5} - S) > 0$ on $(0, \sqrt{3/2}]$, so its unique maximum is at $S = \sqrt{3/2}$, $P_0 = 0$:
$$
\frac{A_K(u)^2}{V^2} \le g(\sqrt{3/2}) = \frac{9}{10} - \frac{9}{16} = \frac{27}{80}.
$$
Equality requires $a = 0$, $\alpha \in \{0, 1\}$, and equality in 2D Berwald's inequality, i.e., $K$ is a cone with base perpendicular to $u$. Combining with $(A_K(v)/V)^2 \ge 1/12$ gives $D(K)^2 \le 12 \cdot (27/80) = 81/20 = 4.05$. Strict inequality holds because equality would force $K$ to be a right prism along $v$, whereas every right prism has $D(K)^2 \le 11/3 < 81/20$.

**Part 2 (re-derivation of the bound in #12089).** If $m(y) = a^\top y + b$ is affine, then $0 = \mathbb{E}[Z] = b$ and $0 = \operatorname{Cov}(Y, Z) = \operatorname{Cov}(Y) a = a$, so $m \equiv 0$. Then $1 = \operatorname{Var}(Z) = \frac{1}{12 V} \int_P l^3$. By 2D Berwald's inequality ($p = 1$ vs $p = 3$), $\frac{1}{V} \int_P l^3 \le \frac{27}{10} \frac{V^2}{A^2}$, giving $(A_K(u)/V)^2 \le \frac{27}{120} = \frac{9}{40}$, with equality iff $l$ is a conical roof over $P$ and $m \equiv 0$ (a symmetric double cone). Dividing by $(A_K(v)/V)^2 \ge 1/12$ yields $D(K)^2 \le 12 \cdot (9/40) = 27/10 = 2.70 < B^2$.

**Part 3.** Verified directly in exact rational arithmetic on the standard simplex $\operatorname{conv}((0,0,0),(1,0,0),(0,1,0),(0,0,1))$ (`verify_certificate.py`, checks T1.10-T1.12): along $(1, 1, -1)$ we have $(A/V)^2 = 9/20 > 27/80$. $\square$

---

## 3. Theorem 2: Complete Resolution of All Cones Over Arbitrary Convex Planar Bases

**Theorem 2.** Let $K = \operatorname{conv}(D \times \{0\} \cup \{p\}) \subset \mathbb{R}^3$ be any compact convex cone (pyramid) over any compact convex planar base $D \subset \mathbb{R}^2$ with nonempty interior and any apex $p \notin \mathbb{R}^2 \times \{0\}$. Then
$$
D(K)^2 \le \frac{21}{4} - \sqrt{3} \approx 3.51794919 < \frac{11}{3} < B^2.
$$
In particular, every 4-vertex polytope (simplex) satisfies $D(K)^2 = 2$ and every 5-vertex quadrilateral pyramid satisfies $D(K)^2 \le \frac{21}{4} - \sqrt{3} < B^2$ (with the square pyramid attaining $D^2 = 3$).

### Proof of Theorem 2

**Step 1 (Affine normalization of a general cone).** By affine invariance, apply a 2D affine map to $D$ so that $D$ is 2D-normalized ($\mathbb{E}_D[Y] = 0$, $\operatorname{Cov}_D(Y) = I_2$), and shear the apex to $(0, 0, 4)$. At height $z \in [0, 4]$, the horizontal slice is $(1 - z/4) D$, which has centroid $0$ and 2D covariance $(1 - z/4)^2 I_2$. Integrating over $z \in [0, 4]$:
- $\mathbb{E}[Z] = 1$, $\operatorname{Cov}(Y, Z) = 0$;
- $\operatorname{Cov}(Y) = \frac{\int_0^4 (1 - z/4)^4 dz}{\int_0^4 (1 - z/4)^2 dz} I_2 = \frac{3}{5} I_2$;
- $\operatorname{Var}(Z) = 4^2 \left(\frac{1}{10} - \frac{1}{16}\right) = 16 \cdot \frac{3}{80} = \frac{3}{5}$.

Thus $K = \operatorname{conv}(D \times \{0\} \cup \{(0, 0, 4)\})$ has isotropic covariance $\frac{3}{5} I_3$, so $D(K)$ equals the raw spherical projection-area ratio of $K$. Recall from the planar bounds (proposal §§8-9) that for any 2D-normalized convex body $D$ of area $A = |D|$ and width $w(\nu)$ in direction $\nu \in S^1$,
$$
6\sqrt{3} \le A \le 4\pi, \qquad \sqrt{12} \le w(\nu) \le \sqrt{24}.
$$

**Step 2 (Two sharp 1D concave-density lemmas).**

*Lemma 2.1 (2D inradius bound).* For every 2D-normalized convex body $D \subset \mathbb{R}^2$ and every $\nu \in S^1$, the support function satisfies $h_D(\nu) \ge \sqrt{2}$, so $B(0, \sqrt{2}) \subset D$.

*Proof of Lemma 2.1.* The 1D marginal of $D$ along $-\nu$ is a nonnegative concave probability density $f$ on $[-h_D(\nu), h_D(-\nu)]$ with mean $0$ and variance $1$. Shifting $X \mapsto X + h_D(\nu) \ge 0$ gives a concave density on $[0, w]$ with mean $\mu = h_D(\nu)$ and variance $1$. Compare $f$ with the linear density $g(x) = c(1 - x/L)_+$ on $[0, L]$ having the same mean $\mu$ (so $L = 3\mu$, $c = 2/(3\mu)$, $\operatorname{Var}(g) = \mu^2/2$). Because $f$ is concave and $g$ is linear on $[0, L]$ and zero on $[L, \infty)$, the set $\{f \ge g\}$ is a single interval $[a_0, b_0]$ (if $f \not\equiv g$ a.e.), so $\int_0^\infty (x - a_0)(x - b_0)(f - g) \, dx \le 0$. Since $\int (f - g) = \int x(f - g) = 0$, this yields $1 = \operatorname{Var}(f) \le \operatorname{Var}(g) = \mu^2/2$, hence $h_D(\nu) = \mu \ge \sqrt{2}$. $\square$

*Lemma 2.2 (Centroid-section lower bound).* Every nonnegative concave probability density $\rho$ on $\mathbb{R}$ with mean $0$ and variance $1$ satisfies $\rho(0) \ge 1/\sqrt{12}$.

*Proof of Lemma 2.2.* Let $c = \rho(0) > 0$. By concavity of $\rho$, there exists a supporting tangent line at $0$: $\rho(s) \le c + m s$ for all $s \in \mathbb{R}$. Choose an interval $[a', b']$ containing $0$ on which $g(s) = (c + m s) \mathbf{1}_{[a', b']}(s) \ge 0$ satisfies $\int_{a'}^{b'} g(s)\, ds = 1$ and $\int_{a'}^{b'} s g(s)\, ds = 0$. (Such $[a', b']$ exists because $\rho \le c + ms$ everywhere with $\int \rho = 1$ and $\int s\rho = 0$.) Then $\rho - g \le 0$ inside $[a', b']$ and $\rho - g \ge 0$ outside $[a', b']$, so $(s - a')(s - b')(\rho(s) - g(s)) \ge 0$ everywhere. Integrating gives $1 = \operatorname{Var}(\rho) \ge \operatorname{Var}(g)$.

Write $L = b' - a' > 0$, $s_0 = (a' + b')/2$, $\bar{g} = c + m s_0 = 1/L$, and $u = m L^2 / 2 \in [-1, 1]$ (since $g(a') = (1-u)/L \ge 0$ and $g(b') = (1+u)/L \ge 0$). Then $0 = \int_{a'}^{b'} s g(s)\, ds = s_0 + m L^3 / 12 \implies s_0 = -u L / 6$, so $c = \bar{g} - m s_0 = \frac{1}{L}(1 + u^2/3)$ and $\operatorname{Var}(g) = \frac{L^2}{12} - s_0^2 = \frac{L^2(3 - u^2)}{36}$. Setting $y = u^2 \in [0, 1]$:
$$
c^2 \operatorname{Var}(g) = \frac{(3 + y)^2 (3 - y)}{324} = \frac{27 + 9y - 3y^2 - y^3}{324} = \frac{27 + y(9 - 3y - y^2)}{324} \ge \frac{27}{324} = \frac{1}{12}.
$$
Hence $\rho(0)^2 = c^2 \cdot 1 \ge c^2 \operatorname{Var}(g) \ge 1/12$, i.e. $\rho(0) \ge 1/\sqrt{12}$. $\square$

**Step 3 (Exact cone projection area and upper/lower enclosures).**
Let $u = (\sin\theta\, \omega, \cos\theta)$ with $\omega \in S^1$ and $\theta \in [0, \pi/2]$ (by $A_K(-u) = A_K(u)$). The ray from the apex $(0, 0, 4)$ in direction $-u$ meets the base plane $z = 0$ at $q = (-4\tan\theta\, \omega, 0)$. Hence the orthogonal projection of $K$ onto $u^\perp$ is the projection of the planar set $\operatorname{conv}(D \cup \{q\}) \times \{0\}$, with Jacobian $\cos\theta$:
$$
A_K(u) = \cos\theta \cdot \operatorname{area}\big(\operatorname{conv}(D \cup \{-4\tan\theta\, \omega\})\big).
$$

*Upper bound on $A_K(u)$.* Let $r = 4\tan\theta$. If $r \le \sqrt{2}$, then $q \in B(0, \sqrt{2}) \subset D$ by Lemma 2.1, so $A_K(u) = A\cos\theta \le A$. For $r > \sqrt{2}$, parameterize $D$ by the coordinate $y \in [a, b]$ along $\omega^\perp$ ($b - a = w(\omega^\perp) \le \sqrt{24}$), and let $x_-(y) = \min\{x \cdot \omega : (x \cdot \omega, y) \in D\}$ be the convex left boundary of $D$, with $x_-(0) \le -\sqrt{2}$ by Lemma 2.1. The left boundary $x_{\text{hull}}(y)$ of $\operatorname{conv}(D \cup \{q\})$ equals $-r$ at $y = 0$ and is affine on $[y_1, 0]$ (connecting $(0, -r)$ to the tangent point $(y_1, x_-(y_1))$) and affine on $[0, y_2]$ (connecting $(0, -r)$ to $(y_2, x_-(y_2))$), with $a \le y_1 \le 0 \le y_2 \le b$. By convexity of $x_-(y)$ on $[y_1, 0]$, $x_-(y)$ lies below the chord from $(0, x_-(0))$ to $(y_1, x_-(y_1))$, so
$$
\int_{y_1}^0 \big(x_-(y) - x_{\text{hull}}(y)\big) \, dy \le \frac{1}{2}|y_1|\big(r + x_-(0)\big).
$$
Adding the analogous bound on $[0, y_2]$ and using $|y_1| + |y_2| \le w(\omega^\perp)$ and $x_-(0) \le -\sqrt{2}$ gives
$$
\operatorname{area}\big(\operatorname{conv}(D \cup \{q\})\big) \le A + \frac{1}{2}(r - \sqrt{2}) w(\omega^\perp).
$$
Multiplying by $\cos\theta$ (with $r\cos\theta = 4\sin\theta$) and applying Cauchy-Schwarz:
$$
A_K(u) \le \left(A - \frac{w(\omega^\perp)}{\sqrt{2}}\right)\cos\theta + 2 w(\omega^\perp)\sin\theta \le \sqrt{\left(A - \frac{w(\omega^\perp)}{\sqrt{2}}\right)^2 + 4 w(\omega^\perp)^2}.
$$
Since $A \ge 6\sqrt{3}$ and $w \le \sqrt{24}$, the derivative of $(A - w/\sqrt{2})^2 + 4w^2 = A^2 - \sqrt{2} A w + \frac{9}{2} w^2$ with respect to $w$ is $9w - \sqrt{2} A \ge 9\sqrt{12} - 4\pi\sqrt{2} > 0$, so this upper bound is maximized at $w = \sqrt{24}$ (where $w/\sqrt{2} = 2\sqrt{3}$ and $4w^2 = 96$):
$$
A_K(u)^2 \le \big(A - 2\sqrt{3}\big)^2 + 96.
$$
(Note that this also dominates $A^2$ for $r \le \sqrt{2}$, since $(A - 2\sqrt{3})^2 + 96 - A^2 = 108 - 4\sqrt{3} A \ge 108 - 16\pi\sqrt{3} > 20 > 0$.)

*Lower bound on $A_K(u)$.* We combine three exact lower bounds valid for every $\theta \in [0, \pi/2]$ and $\omega \in S^1$:
1. Since $D \subset \operatorname{conv}(D \cup \{q\})$, $A_K(u) \ge A\cos\theta$.
2. By Cauchy's projection formula, $A_K(u) = \frac{1}{2} A\cos\theta + \frac{1}{2}\int_{\text{lat}} |\cos\theta\,(n \cdot e_3) + \sin\theta\,(n \cdot \omega)|\, dS$. Applying $|\cos\theta\,(n \cdot e_3) + \sin\theta\,(n \cdot \omega)| \ge \sin\theta\,|n \cdot \omega| - \cos\theta\,(n \cdot e_3)$ and using $\int_{\text{lat}} (n \cdot e_3)\, dS = A$ and $\frac{1}{2}\int_{\text{lat}} |n \cdot \omega|\, dS = A_K(\omega) = 2 w(\omega^\perp)$ gives
$$
A_K(u) \ge 2 w(\omega^\perp)\sin\theta \ge 4\sqrt{3}\sin\theta.
$$
3. Splitting $\operatorname{conv}(D \cup \{q\})$ along the centroid line $\{x \cdot \omega = 0\}$ shows it contains the disjoint union of $D_+ = D \cap \{x \cdot \omega \ge 0\}$ and the triangle $\operatorname{conv}(\{q\} \cup (D \cap \{x \cdot \omega = 0\}))$. By Grünbaum's planar centroid inequality, $|D_+| \ge \frac{4}{9} A$; by Lemma 2.2 applied to the concave marginal $\rho(s) = \ell_D(s)/A$, the centroid chord length satisfies $\ell_0 = \ell_D(0) \ge A/\sqrt{12}$. Thus $\operatorname{area}(\operatorname{conv}(D \cup \{q\})) \ge \frac{4}{9} A + \frac{1}{2} r \frac{A}{\sqrt{12}}$, and multiplying by $\cos\theta$ yields
$$
A_K(u) \ge \frac{4}{9} A\cos\theta + \frac{1}{\sqrt{3}} A\sin\theta.
$$

Hence $A_{\min}(K) \ge A_{\min}(A) := \min_{\theta \in [0, \pi/2]} \max\big(A\cos\theta,\; \frac{4}{9}A\cos\theta + \frac{1}{\sqrt{3}}A\sin\theta,\; 4\sqrt{3}\sin\theta\big)$.

**Step 4 (Exact certification on $A \in [6\sqrt{3}, 4\pi]$).**
- For $A \in [12, 4\pi]$, we have $A/\sqrt{3} \ge 4\sqrt{3}$, and the concave function $\frac{4}{9}A\cos\theta + \frac{1}{\sqrt{3}}A\sin\theta$ exceeds $A\cos\theta$ on $[\theta_1, \pi/2]$ (where $\cos^2\theta_1 = 27/52 > 1/3$), so $A_{\min}(A) = A/\sqrt{3}$. Thus
$$
D(K)^2 \le \frac{(A - 2\sqrt{3})^2 + 96}{A^2 / 3} = 3\left(1 - \frac{4\sqrt{3}}{A} + \frac{108}{A^2}\right),
$$
which is convex in $1/A$ and attains its maximum on $[12, 4\pi]$ at $A = 12$, giving $\frac{21}{4} - \sqrt{3}$ (`verify_certificate.py`, T2.5-T2.6).
- For $A \in [6\sqrt{3}, 12]$, the minimum of the 3-branch lower bound occurs at the crossover $\frac{4}{9}A\cos\theta + \frac{1}{\sqrt{3}}A\sin\theta = 4\sqrt{3}\sin\theta$, giving $A_{\min}(A)^2 = \frac{768 A^2}{27(12 - A)^2 + 16 A^2}$ (certified strictly below $\frac{27}{52} A^2$ on all 64 cells). Exact 128-bit dyadic interval arithmetic certifies that the resulting ratio is strictly below $\frac{21}{4} - \sqrt{3}$ on cells $0, \dots, 55$ and has strictly positive derivative on cells $56, \dots, 63$ up to $A = 12$ (`verify_certificate.py`, T2.B1-T2.B2). Therefore $D(K)^2 \le \frac{21}{4} - \sqrt{3}$ for all $A \in [6\sqrt{3}, 4\pi]$. $\square$

---

## 4. Theorem 3: Sharp Moment-Projection Bounds for All Convex Bodies of Revolution

**Theorem 3.** Let $K = \{(x, y, z) : \sqrt{x^2 + y^2} \le r(z),\; z \in [a, b]\} \subset \mathbb{R}^3$ be any normalized compact convex body of revolution ($C_K = I_3$, centroid $0$, $r : [a, b] \to [0, \infty)$ concave, $r_{\max} = \max_z r(z)$). Then for every equatorial unit vector $w \perp e_3$:
$$
4 \le r_{\max}^2 \le \frac{20}{3}, \qquad \frac{1}{\sqrt{12}} \le \frac{A_K(e_3)}{V} \le \sqrt{\frac{27}{80}}, \qquad \frac{1}{\pi} \le \frac{A_K(w)}{V} \le \sqrt{\frac{9}{40}},
$$
The other five constants are attained by the right circular cylinder and the circular cone (the radius upper bound is also attained by the symmetric circular double cone). The equatorial upper constant $\sqrt{9/40}$ gives a valid bound, but no body of revolution attains it; the claim that all six constants are sharp for bodies of revolution is withdrawn (Remark 3.2). Moreover, if a maximizing direction of $K$ is equatorial ($w \perp e_3$), then $D(K)^2 \le 27/10 < B^2$; if a maximizing direction is axial ($e_3$), then $D(K)^2 < 81/20$. The equatorial bound re-derives a special case of [Qingyun Qian, #12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089).

Theorem 3 settles the conjectured bound $D(K)^2 \le B^2$ for a body of revolution only when a maximizing direction is equatorial. The axial estimate $D(K)^2 < 81/20$ lies above $B^2$ and does not prove the conjecture in that case. Oblique maximizing directions are not covered: already for the normalized right circular cylinder every maximizing direction is oblique, about 48 degrees from its axis.

### Proof of Theorem 3

We have $V = \pi \int_a^b r^2\, dz$, $A_K(e_3) = \pi r_{\max}^2$, $A_K(w) = 2 \int_a^b r\, dz$, and $1 = \operatorname{Var}(X) = \frac{\pi}{4V} \int_a^b r^4\, dz$, i.e. $\int_a^b r^4\, dz = 4 \int_a^b r^2\, dz$.

1. *Radius bounds:* Trivially $4 \int r^2 = \int r^4 \le r_{\max}^2 \int r^2 \implies r_{\max}^2 \ge 4$ (sharp for the cylinder $r \equiv 2$). For the upper bound, split $[a, b]$ at a maximizer $z_0$ where $r(z_0) = r_{\max}$. On $[z_0, b]$, $r$ is concave and nonincreasing with $r(z_0) = r_{\max}$; comparing $r$ to the linear function $h_+(z) = r_{\max}(1 - (z - z_0)/L_+')$ with the same $\int r^2$ (using the single-crossing property of concave vs linear functions) gives $\int_{z_0}^b r^4 \ge \int_{z_0}^{z_0 + L_+'} h_+^4 = \frac{3}{5} r_{\max}^2 \int_{z_0}^b r^2$. Doing the same on $[a, z_0]$ and adding yields $4 \int r^2 = \int r^4 \ge \frac{3}{5} r_{\max}^2 \int r^2$, hence $r_{\max}^2 \le 20/3$ (sharp for the circular cone and double cone).
2. *Axial projection bounds:* The lower bound $A_K(e_3)/V \ge 1/\sqrt{12}$ is universal (sharp for the cylinder). Because the horizontal disk at $z = z_0$ has radius $r_{\max}$ and projects onto the full silhouette $\operatorname{proj}_{e_3^\perp}(K)$, the constant plane $L(y) \equiv z_0$ separates $z_-$ and $z_+$, so Theorem 1(1) gives $(A_K(e_3)/V)^2 \le 27/80$ (sharp for the circular cone).
3. *Equatorial projection bounds:* By Hölder's inequality,
$$
\frac{V}{\pi} = \int_a^b r^{2/3} r^{4/3}\, dz \le \left(\int_a^b r\, dz\right)^{2/3} \left(\int_a^b r^4\, dz\right)^{1/3} = \left(\frac{A_K(w)}{2}\right)^{2/3} \left(\frac{4V}{\pi}\right)^{1/3},
$$
which simplifies to $A_K(w)/V \ge 1/\pi > 1/\sqrt{12}$ (sharp for the cylinder). Since $K$ is reflection-symmetric across $w^\perp$, Theorem 1(2) (re-deriving #12089) gives $(A_K(w)/V)^2 \le 9/40$; see Remark 3.2 on sharpness. The $D(K)^2$ consequences follow directly from Theorem 1 (`verify_certificate.py`, T3.1-T3.7). $\square$

### Remark 3.1: Scope for bodies of revolution and the normalized cylinder

Since $B^2 < 81/20$, the axial estimate does not imply $D(K)^2 \le B^2$.

Consider the normalized right circular cylinder of radius $2$ and height $2\sqrt{3}$. For a direction at angle $\theta \in [0, \pi/2]$ to its axis, the projection area is the sum of the projected cap and side contributions,
$$
A(\theta) = 4\pi \cos\theta + 8\sqrt{3}\,\sin\theta.
$$
By Cauchy-Schwarz, $A(\theta) \le \sqrt{16\pi^2 + 192}$, with equality exactly when $\tan\theta = 2\sqrt{3}/\pi$. Here $A''(\theta) = -A(\theta) < 0$, so this is the only maximum on $[0,\pi/2]$. The minimum is at an endpoint: $A(0) = 4\pi < 8\sqrt{3} = A(\pi/2)$, because $\pi^2 < 12$. The checker certifies $47^\circ < \arctan(2\sqrt{3}/\pi) < 48^\circ$. For this cylinder,
$$
D(K)^2 = 1 + \frac{12}{\pi^2}.
$$
Thus its maximizing directions are neither axial nor equatorial and fall under neither consequence of Theorem 3. This particular cylinder does satisfy the conjectured bound by this separate computation; that computation says nothing about other bodies with oblique maximizers.

### Remark 3.2: The equatorial upper bound is not attained by a body of revolution

The symmetric circular double cone attains $(A_K/V)^2 = 9/40$ along its **axis**. For its equatorial direction, $r_{\max}^2 = 20/3$, $A_K(w) = r_{\max} L$ and $V = \pi r_{\max}^2 L/3$, so
$$
\left(\frac{A_K(w)}{V}\right)^2 = \frac{27}{20\pi^2} < \frac{9}{40},
$$
where the last inequality holds because $\pi > 3$ gives $27/(20\pi^2) < 27/180 = 3/20 < 9/40$.

More generally, suppose a normalized body of revolution attained $(A_K(w)/V)^2 = 9/40$ for an equatorial $w$. By the equality case of Theorem 1(2), $K = \operatorname{conv}(P \cup \{a_+, a_-\})$, where $P = K \cap w^\perp$ and $a_\pm = c \pm \frac{H}{2}w$, with $c \in P$, are the unique points of maximal and minimal $w$-coordinate. By rotational symmetry, $H/2 = r_{\max}$. Since $a_+$ has $w$-coordinate $r_{\max}$, its distance from the axis is exactly $r_{\max}$, so $c$ lies on the axis, say at height $z_0$. Rotating $a_+$ about the axis and taking convex combinations shows that the horizontal slice at $z_0$ is a disk of radius $r_{\max}$.
On the other hand, write a point of that slice as $X = \lambda_1 p + \lambda_2 a_+ + \lambda_3 a_-$ with $p \in P$. Both apexes have height $z_0$, so either $\lambda_1 = 0$ or $p$ has height $z_0$. With $w'$ the equatorial unit vector perpendicular to $w$, the segment $P \cap \{z=z_0\}$ lies between $-r_{\max}w'$ and $r_{\max}w'$. Hence the slice lies in the square $\operatorname{conv}\{\pm r_{\max}w, \pm r_{\max}w'\}$ at height $z_0$, where $|x_w| + |x_{w'}| \le r_{\max}$. The disk point $r_{\max}(w+w')/\sqrt{2}$ violates this inequality, a contradiction.

Thus the inequality remains valid and is in fact strict for every body of revolution. The earlier statement in Theorem 3 that this equatorial constant is sharp for bodies of revolution was incorrect and is withdrawn. We do not determine here whether $9/40$ is approached by a sequence of bodies of revolution, or what the optimal equatorial constant is. This does not affect the bound $D(K)^2 \le 27/10$ for equatorial maximizers, which is due to #12089.

---

## 5. Theorem 4: Exact Algebraic Enclosure and Infinite-Dimensional First-Order Concave-Roof Rigidity of $K_0$

Consider the proposer's candidate maximizer $K_0 = \{(\lambda, z) : \lambda \in T,\; |z| \le \frac{1}{2}(h \cdot \lambda)\}$ over the base triangle $T = \{\lambda \ge 0 : \lambda_0 + \lambda_1 + \lambda_2 = 1\}$ with $h = (t_0, 1, 1)/(t_0 + 2)$. Let $u_0$ and $v_0 = e_3$ be its maximizing and minimizing unit directions in whitened coordinates.

**Theorem 4.**
1. *(128-bit exact enclosure)* The unique positive root $t_0$ of $P_5(t) = 0$ and the candidate bound $B^2$ satisfy
$$
t_0 \in [0.9315663321014221,\; 0.9315663321014222], \qquad B^2 \in [3.6697804557139225,\; 3.6697804557139226],
$$
with $B \in [1.9156671046175853,\; 1.9156671046175854]$ and $11/3 < B^2$.
2. *(Infinite-dimensional first-order concave-roof rigidity)* Let $K_\epsilon = \{(\lambda, z) : \lambda \in T,\; -\frac{1}{2}(h \cdot \lambda) - \epsilon g_-(\lambda) \le z \le \frac{1}{2}(h \cdot \lambda) + \epsilon g_+(\lambda)\}$ be any outward concave perturbation of the top and/or bottom faces of $K_0$, where $g_+, g_- : T \to [0, \infty)$ are arbitrary concave functions vanishing on $\partial T$ (or more generally with $g_+ = 0$ on the edge $v_3 v_5$ and $g_- = 0$ on $v_0 v_2 \cup v_0 v_4$, and Lipschitz so that both silhouettes $A(u_0), A(v_0)$ remain unchanged for small $\epsilon > 0$). Then
$$
\left.\frac{d}{d\epsilon}\right|_{\epsilon = 0^+} \log \frac{F_{K_\epsilon}(u_0)}{F_{K_\epsilon}(v_0)} = \frac{1}{2 V_0} \int_T \big(\Phi_{\text{top}}(\lambda_0)\, g_+(\lambda) + \Phi_{\text{bot}}(\lambda_0)\, g_-(\lambda)\big)\, dA \le 0,
$$
with **strict inequality** unless $g_- \equiv 0$ and $g_+(\lambda) = c \lambda_0$ (the 1D $t$-variation of the 3-segment family, where $K_0$ is already strictly locally maximal).

### Proof of Theorem 4

For any perturbation leaving $A(u_0)$ and $A(v_0)$ fixed, the first-order covariance variation (proposal §7) gives $\delta \log(F_K(u_0)/F_K(v_0)) = \frac{1}{2V_0} \int_{\partial K_0} \Phi(x)\, g\, dS$, where $\Phi(x) = (u_0 \cdot x_w)^2 - (v_0 \cdot x_w)^2$. In original coordinates $(x, y, z) = (\lambda_1, \lambda_2, z)$ (avoiding any square roots), let $p = \sum_{i=1}^5 s_i n_i$ be the exact signed sum of face area vectors for the maximizing sign pattern $s = (1, -1, 1, 1, -1)$:
$$
(u_0 \cdot x_w)^2 = \frac{(p^\top (x - \mu))^2}{p^\top C p}, \qquad (v_0 \cdot x_w)^2 = \frac{z^2}{S}.
$$
By $\lambda_1 \leftrightarrow \lambda_2$ symmetry of $K_0$ and $p$, both $\Phi_{\text{top}}$ and $\Phi_{\text{bot}}$ depend solely on $\lambda_0 \in [0, 1]$ and are exact quadratic polynomials $\Phi_{\text{top}}(\lambda_0) = A_{2t} \lambda_0^2 + A_{1t} \lambda_0 + A_{0t}$ and $\Phi_{\text{bot}}(\lambda_0) = A_{2b} \lambda_0^2 + A_{1b} \lambda_0 + A_{0b}$ with coefficients in $\mathbb{Q}(t_0)$ (`verify_certificate.py`, T4.5-T4.10).

For any concave $g : T \to [0, \infty)$, its 1D average along $\lambda_0 = \text{const}$,
$$
\bar{g}(\lambda_0) = \int_0^1 g\big(\lambda_0,\, (1 - \lambda_0) s,\, (1 - \lambda_0)(1 - s)\big)\, ds,
$$
is a nonnegative 1D concave function of $\lambda_0 \in [0, 1]$, and $\int_T \Phi(\lambda_0)\, g(\lambda)\, dA = |T| \int_0^1 \Phi(\lambda_0)\, \bar{g}(\lambda_0)\, 2(1 - \lambda_0)\, d\lambda_0$. Every nonnegative 1D concave function on $[0, 1]$ is a nonnegative mixture (limit of positive combinations) of the tent functions $t_q(x) = \min(x/q, (1-x)/(1-q))$ for $q \in (0, 1)$ together with the endpoint linear functions $t_0(x) = 1 - x$ and $t_1(x) = x$.

Integrating any quadratic $A_2 x^2 + A_1 x + A_0$ against $t_q(x) \cdot 2(1 - x)$ on $[0, 1]$ yields an exact cubic in $q$ (the $q^4$ terms cancel identically):
$$
I(q) = \frac{1}{30}\Big[(2 A_2 + 5 A_1 + 20 A_0) + (2 A_2 + 5 A_1 - 10 A_0) q + (2 A_2 - 5 A_1) q^2 - 3 A_2 q^3\Big].
$$
For $\Phi_{\text{top}}$, exact polynomial remainder arithmetic in $\mathbb{Q}[t]$ (`verify_certificate.py`, T4.11-T4.14) proves that both $I_{\text{top}}(1)$ and $I'_{\text{top}}(1)$ are exact multiples of $P_5(t)$:
$$
I_{\text{top}}(1) \equiv 0 \pmod{P_5(t)}, \qquad I'_{\text{top}}(1) \equiv 0 \pmod{P_5(t)}.
$$
Hence at $t = t_0$, $q = 1$ is a double root of the cubic $I_{\text{top}}(q)$, factoring it into
$$
I_{\text{top}}(q) = (1 - q)^2 \big(c_0(t_0) + c_1(t_0)\, q\big),
$$
where 128-bit interval arithmetic certifies $c_0(t_0) \in [-1.4465662102, -1.4465662101] < -7/5$ and $c_0(t_0) + c_1(t_0) \in [-2.7216810911, -2.7216810910] < -27/10$ (`verify_certificate.py`, T4.15-T4.16). Thus $I_{\text{top}}(q) \le -\frac{7}{5}(1 - q)^2 < 0$ for all $q \in [0, 1)$, vanishing only at $q = 1$ (where $\bar{g}(\lambda_0) = c\lambda_0$, forcing $g(\lambda) = c\lambda_0$ by concavity and $g = 0$ on $v_3 v_5$). For $\Phi_{\text{bot}}$, 64-cell 128-bit interval arithmetic certifies $I_{\text{bot}}(q) < -7/10$ for all $q \in [0, 1]$ (`verify_certificate.py`, T4.17.0-T4.17.63). $\square$

---

## 6. Theorem-to-Check Mapping

| Theorem / Lemma | Verifier Checks | Count |
|---|---|---|
| Theorem 1 (Berwald separable & mirror-symmetric bounds + exact polytope witnesses) | `T1.1`-`T1.14` | 14 |
| Theorem 2 (Lemma 2.2, $21/4 - \sqrt{3} < 11/3 < B^2$, Regime A, 64-cell Regime B + monotonicity) | `T2.1`-`T2.6`, `T2.B1` (64), `T2.B2` (64) | 134 |
| Theorem 3 (Constants for cylinder, cone, double cone, $1/\pi > 1/\sqrt{12}$) | `T3.1`-`T3.7` | 7 |
| Theorem 4 (128-bit $t_0, B^2$, exact rational $\Phi_{\text{top}}, \Phi_{\text{bot}}$ identities, double-root mod $P_5$, 64-cell $I_{\text{bot}}$, benchmark prisms) | `T4.1`-`T4.20` (incl. 54 interpolation + 64 cells) | 131 |
| Revision 2 (#12089 correspondence, cylinder scope, double-cone equatorial value, attribution wording) | `R2.1`-`R2.23` (`R2.22`, `R2.23` on two files) | 25 |
| Adversarial negative controls (non-separability, false bounds, perturbed $P_5$, twisted 6-vertex hull, zero-div, superseded revision claims) | `NC1`-`NC13` | 13 |
| **Total** | `python3 -I -B verify_certificate.py` | **311 + 13** |

---

## 7. Earlier submissions

- Qingyun Qian, Physics Commons [#12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089) (accepted), *Excluding large lightcurves by midpoint regression and the curvature of a single shadow*, [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e034d9a1d4b1f9fb0b17bef49c5ef8f72118540e/problems/astrophysics/PC-091230-chord-envelope/proof.md), section "Curvature test".
- DTitovAI, Physics Commons [#12216](https://github.com/OpenRSI-Foundation/physics-commons/issues/12216) (accepted), sharp bound for a class of affine tapers over convex footprints with a transverse spanning chord.
