# Exact Legendre Duality, One-Sided Gagliardo-Nirenberg Bounds, and Sharpened Cubic Estimates for Shallow Newton Drag (PC-91202)

## 1. Problem Statement and Overview of Results

Let $B \subset \mathbb{R}^2$ denote the closed unit disk and let $M > 0$. In Newton's problem of minimal resistance for convex bodies of height at most $M$ over $B$, one seeks
$$
R(M) = \min_{u} \int_B \frac{dx}{1 + |\nabla u(x)|^2},
$$
where the minimum is taken over all upper semicontinuous concave functions $u : B \to [0, M]$ with no symmetry restriction [1-5]. As $M \downarrow 0$, the reference cap $u_{\mathrm{ref}}(x) = \min(M, 1 - |x|)$ yields $R[u_{\mathrm{ref}}] = \pi - \pi M + \frac{\pi}{2} M^2$ identically for $0 < M \le 1$.

In the problem formulation of Zhang and Cui [6] (Physics Commons **PC-91202**, issue #10770), the cubic asymptotic expansion
$$
R(M) = \pi - \pi M + \frac{\pi}{2} M^2 - \frac{\pi}{2}\Gamma M^3 + o(M^3) \qquad (M \downarrow 0)
$$
is reduced to the period-free periodic cell supremum
$$
\Gamma = \sup_{L > 0}\; \sup_{w \in \mathcal{A}_L} \mathcal{J}[w],
\qquad
\mathcal{J}[w] := \int_0^1 \left\langle 2 w - w_t^2 (1 + w_{xx}) \right\rangle dt,
$$
where $\langle \cdot \rangle$ denotes the spatial average over one period $[0, L]$ and $\mathcal{A}_L$ consists of smooth $L$-periodic functions $w(x, t)$ on $(\mathbb{R}/L\mathbb{Z}) \times [0, 1]$ satisfying
$$
w(x, 0) = 0, \qquad w \ge 0, \qquad w_t \ge 0, \qquad w_{tt} \le 0, \qquad \mu := 1 + w_{xx} \ge 0.
$$
Zhang and Cui established the radial benchmark $\Gamma_{\mathrm{rad}} = \frac{1}{3}$ (corresponding to $c_{3,\mathrm{rad}} = -\frac{\pi}{6}$), constructed a spreading parabolic cell achieving $\Gamma \ge \frac{41}{75}$ (conjectured to be sharp, $c_3 = -\frac{41\pi}{150}$), and proved the universal upper bound $\Gamma \le \frac{8}{9}$.

**Summary of new results (Partial progress on PC-91202).** We do not settle whether $\Gamma = \frac{41}{75}$, but we establish five unconditional theorems that reformulate the variational problem into a pure quadratic functional over jointly convex functions, substantially sharpen the universal upper bound on $\Gamma$, prove an even stronger bound for all even unimodal cells, and identify the exact obstruction preventing 1D moment relaxations from reaching $\frac{41}{75}$:

1. **Theorem 1 (Exact Legendre Duality & Pure Quadratic Reformulation).** The partial Legendre transform $F^*(y, t) = \sup_x (x y - \frac{1}{2} x^2 - w(x, t))$ defines an exact bijection between admissible smooth periodic cells $w$ with $1 + w_{xx} > 0$ and $L$-periodic dual potentials $V(y, t) = \frac{1}{2} y^2 - F^*(y, t)$ with $V(y, 0) = 0$, $V_t \ge 0$, and $G(y, t) := \frac{1}{2} y^2 - V(y, t)$ **jointly convex in $(y, t)$** with $G_{yy} > 0$. Under this bijection, the nonlinear cubic measure-valued functional $\mathcal{J}[w]$ becomes the **pure quadratic wave-type functional**
   $$
   \mathcal{J}[w] = \mathcal{K}[V] := \int_0^1 \left\langle 2 V + V_y^2 - V_t^2 \right\rangle dy\, dt.
   $$
   In dual coordinates, Zhang and Cui's spreading parabolic cell collapses to the one-line rank-1 convex potential $G_{\mathrm{prop}}(y, t) = \psi_l(y + \sqrt{3}\, t) - (1 + 2\tau) t + \frac{1}{2}(t - \tau)_+^2$, where $\psi_l(s) = \frac{1}{2} s^2$ for $s \le l$ and $l s - \frac{1}{2} l^2$ for $s \ge l$.

2. **Theorem 2 (Orthogonal Radial-Oscillation Decomposition & Pointwise Slack).** Setting $\bar{v}(t) := \langle V_t(\cdot, t) \rangle$ and $\sigma(t) := \sqrt{\operatorname{Var}_y(V_t(\cdot, t))}$, every admissible dual cell satisfies
   $$
   \mathcal{K}[V] = \frac{1}{3} - \int_0^1 \big(\bar{v}(t) - (1 - t)\big)^2\, dt + \int_0^1 \Big(\langle V_y(\cdot, t)^2 \rangle - \sigma(t)^2\Big)\, dt
   $$
   together with the pointwise inequality $V_y(y, t)^2 \le 2(V(y, t) - t V_t(y, t))$, which is identically tight on Regions A and B of $G_{\mathrm{prop}}$ and recovers $\Gamma \le \frac{8}{9}$ pointwise in $y$.

3. **Theorem 3 (Periodic One-Sided Gagliardo-Nirenberg Inequalities).** For every $L > 0$ and every $L$-periodic $f \in C^2(\mathbb{R}/L\mathbb{Z})$ with $f'' \le 1$:
   - **(a) Universal bound:** $\langle f'^2 \rangle \le \sqrt{15}\, \sqrt{\operatorname{Var}(f)}$ (proved in six elementary lines via Taylor finite differences and Bochner positivity).
   - **(b) Sharp even-unimodal bound:** If $f$ is even and unimodal on a period, then $\langle f'^2 \rangle \le \sqrt{5}\, \sqrt{\operatorname{Var}(f)}$, with sharp constant $\sqrt{5}$ attained by the periodic parabola $f(y) = \frac{1}{2} y^2 - \frac{1}{6} l^2$ on $[-l, l]$.

4. **Theorem 4 (New Unconditional Universal Upper Bound).** Unconditionally over all periods $L > 0$ and all admissible cells $w \in \mathcal{A}_L$,
   $$
   \frac{41}{75} \le \Gamma \le \frac{1206964}{1583631} < \frac{61}{80} = 0.7625 < \frac{8}{9},
   $$
   strictly improving the best known universal bound $\frac{8}{9}$ by $\frac{91}{720} \approx 0.1264$ (closing $36.9\%$ of the gap to $\frac{41}{75}$ with the clean 2-piece rational multiplier $\lambda = 1$ on $[0, 3/5]$, $\lambda = 1/2$ on $(3/5, 1]$). Equivalently, the cubic Newton drag coefficient $c_3 = -\frac{\pi}{2}\Gamma$ satisfies
   $$
   -\frac{61\pi}{160} \le c_3 \le -\frac{41\pi}{150}.
   $$

5. **Theorem 5 (Even-Unimodal Upper Bound & Exact Conditional Reduction).**
   - Unconditionally over all even unimodal periodic cells (allowing arbitrary 2D strictly convex rank-2 regions in $G(y, t)$, strictly generalizing the variable-front-speed class of [6, Sections 15-17]),
     $$
     \Gamma_{\mathrm{even\text{-}unimodal}} \le \frac{48863}{80000} = 0.6107875 < \frac{11}{18} < \frac{5}{8},
     $$
     closing $81.3\%$ of the gap from $\frac{8}{9}$ to $\frac{41}{75}$.
   - **Conditional Reduction & 1D Obstruction:** Any proof of the 1D periodic inequality $\langle f f'^2 \rangle \le 2 \langle f^2 \rangle$ for all zero-mean $L$-periodic $f$ with $f'' \le 1$ immediately upgrades the universal bound to $\Gamma \le \frac{48863}{80000}$. Conversely, an explicit continuous-time feasible rational profile in the 1D moment relaxation achieves $\frac{1478233}{2500000} = 0.5912932 > \frac{41}{75}$, proving that closing the remaining gap to $\frac{41}{75}$ necessarily requires exploiting the genuine 2D Monge-Ampere joint-convexity inequality $\det(\nabla^2 G) = (1 - V_{yy})(-V_{tt}) - V_{yt}^2 \ge 0$ beyond its spatial average.

All algebraic identities, dual multiplier integrals, moment bounds, discrete grid witnesses, and 1D obstruction profiles are verified in pure exact rational arithmetic (20 positive certificates + 14 adversarial negative controls, zero floating-point operations) by `verify_certificate.py`.

---

## 2. Proof of Theorem 1 (Exact Legendre Duality)

**Theorem 1.** *Let $L > 0$ and let $w \in C^2((\mathbb{R}/L\mathbb{Z}) \times [0, 1])$ satisfy $w(x, 0) = 0$, $w_t \ge 0$, $w_{tt} \le 0$, and $\mu := 1 + w_{xx} > 0$. Define $F(x, t) := \frac{1}{2} x^2 + w(x, t)$, its partial Legendre transform*
$$
F^*(y, t) := \sup_{x \in \mathbb{R}} \big(x y - F(x, t)\big),
$$
*and the dual potential $V(y, t) := \frac{1}{2} y^2 - F^*(y, t)$. Then:*
1. *$V \in C^2((\mathbb{R}/L\mathbb{Z}) \times [0, 1])$ is $L$-periodic in $y$ with $V(y, 0) = 0$ and $V_t \ge 0$.*
2. *$G(y, t) := F^*(y, t) = \frac{1}{2} y^2 - V(y, t)$ is jointly convex in $(y, t) \in \mathbb{R} \times [0, 1]$ with $G_{yy} = 1 - V_{yy} > 0$.*
3. *Conversely, every $L$-periodic $V \in C^2$ with $V(y, 0) = 0$, $V_t \ge 0$, and $G = \frac{1}{2} y^2 - V$ jointly convex with $G_{yy} > 0$ arises uniquely in this way from an admissible $w \in \mathcal{A}_L$ with $1 + w_{xx} > 0$.*
4. *The functional transforms identically into*
   $$
   \mathcal{J}[w] = \mathcal{K}[V] := \int_0^1 \frac{1}{L} \int_0^L \Big(2 V(y, t) + V_y(y, t)^2 - V_t(y, t)^2\Big)\, dy\, dt.
   $$
*Since replacing any smooth $w \in \mathcal{A}_L$ by $(1 - \epsilon) w$ preserves admissibility, ensures $1 + (1 - \epsilon) w_{xx} \ge \epsilon > 0$, and satisfies $\mathcal{J}[(1 - \epsilon) w] \to \mathcal{J}[w]$ as $\epsilon \downarrow 0$, we have $\Gamma = \sup_{L, V} \mathcal{K}[V]$.*

**Proof.** Since $F_{xx}(x, t) = 1 + w_{xx}(x, t) = \mu(x, t) > 0$, the map $x \mapsto y(x, t) := F_x(x, t) = x + w_x(x, t)$ is a smooth strictly increasing diffeomorphism of $\mathbb{R}$ for every $t \in [0, 1]$. By $L$-periodicity of $w$, $y(x + L, t) = y(x, t) + L$ and $F(x + L, t) = F(x, t) + L x + \frac{1}{2} L^2$. Writing $x = x(y, t)$ for the inverse map, we have
$$
F^*(y, t) = x y - F(x, t) = x(x + w_x) - \frac{1}{2} x^2 - w = \frac{1}{2}(x + w_x)^2 - \left(w + \frac{1}{2} w_x^2\right) = \frac{1}{2} y^2 - \left(w(x, t) + \frac{1}{2} w_x(x, t)^2\right).
$$
Hence $V(y, t) = w(x, t) + \frac{1}{2} w_x(x, t)^2$. Since $x(y + L, t) = x(y, t) + L$ and $w, w_x$ are $L$-periodic, $V$ is $L$-periodic in $y$. At $t = 0$, $w(\cdot, 0) \equiv 0$ gives $w_x(\cdot, 0) \equiv 0$ and $V(y, 0) = 0$.

By the envelope theorem for Legendre transforms:
- $F^*_y(y, t) = x(y, t)$, so $V_y(y, t) = y - x = w_x(x, t)$ and $1 - V_{yy}(y, t) = F^*_{yy}(y, t) = \frac{\partial x}{\partial y} = \frac{1}{\mu(x, t)} > 0$.
- $F^*_t(y, t) = -F_t(x, t) = -w_t(x, t)$, so $V_t(y, t) = w_t(x, t) \ge 0$.
- Differentiating $y = x + w_x(x, t)$ in $t$ at fixed $y$ yields $0 = \mu x_t + w_{xt}$, so $x_t = -w_{xt}/\mu$. Differentiating $V_t(y, t) = w_t(x(y, t), t)$ in $y$ and $t$ gives
  $$
  V_{yt} = w_{xt} \frac{\partial x}{\partial y} = \frac{w_{xt}}{\mu},
  \qquad
  V_{tt} = w_{tt} + w_{xt} x_t = w_{tt} - \frac{w_{xt}^2}{\mu} = w_{tt} - \frac{V_{yt}^2}{1 - V_{yy}}.
  $$
Therefore the Hessian of $G = F^* = \frac{1}{2} y^2 - V$ satisfies $G_{yy} = 1 - V_{yy} > 0$ and
$$
\det(\nabla^2 G) = (1 - V_{yy})(-V_{tt}) - V_{yt}^2 = (1 - V_{yy})(-w_{tt}) = -\frac{w_{tt}}{\mu} \ge 0.
$$
Hence $\nabla^2 G \succeq 0$ everywhere on $\mathbb{R} \times [0, 1]$, proving joint convexity of $G$. Conversely, if $G = \frac{1}{2} y^2 - V$ is jointly convex with $G_{yy} > 0$, then $x = G_y(y, t)$ is a diffeomorphism and $F(x, t) = \sup_y (x y - G(y, t))$ yields $w = F - \frac{1}{2} x^2$ with $1 + w_{xx} = 1/G_{yy} > 0$, $w_t = V_t \ge 0$, and $w_{tt} = -\det(\nabla^2 G)/G_{yy} \le 0$.

For the functional identity, at each $t \in [0, 1]$ the change of variables $y = x + w_x(x, t)$ satisfies $dy = \mu(x, t)\, dx$ and maps $[0, L]$ bijectively onto $[y(0, t), y(0, t) + L]$. By $L$-periodicity of the integrands:
$$
\int_0^L w_t(x, t)^2 \mu(x, t)\, dx = \int_0^L V_t(y, t)^2\, dy.
$$
Similarly, using $w(x, t) = V(y, t) - \frac{1}{2} V_y(y, t)^2$ and $dx = (1 - V_{yy}(y, t))\, dy$,
$$
\int_0^L w(x, t)\, dx
= \int_0^L \left(V - \frac{1}{2} V_y^2\right)(1 - V_{yy})\, dy
= \int_0^L \left(V - V V_{yy} - \frac{1}{2} V_y^2 + \frac{1}{2} V_y^2 V_{yy}\right) dy.
$$
Integrating by parts on $\mathbb{R}/L\mathbb{Z}$ gives $\int_0^L (-V V_{yy})\, dy = \int_0^L V_y^2\, dy$ and $\int_0^L \frac{1}{2} V_y^2 V_{yy}\, dy = \int_0^L \partial_y(\frac{1}{6} V_y^3)\, dy = 0$. Therefore $\int_0^L 2 w\, dx = \int_0^L (2 V + V_y^2)\, dy$, and integrating over $t \in [0, 1]$ gives $\mathcal{J}[w] = \mathcal{K}[V]$. $\square$

**Remark (Dual form of the spreading parabolic cell).** For Zhang and Cui's spreading parabolic cell [6, Section 13] with $0 < \tau \le 1$ and half-period $l = \sqrt{3}\,\tau$, direct Legendre transformation on $[0, l] \times [0, 1]$ gives
$$
G_{\mathrm{prop}}(y, t) = \psi_l(y + \sqrt{3}\, t) - (1 + 2\tau) t + \frac{1}{2}(t - \tau)_+^2,
\qquad
\psi_l(s) := \begin{cases} \frac{1}{2} s^2, & s \le l, \\ l s - \frac{1}{2} l^2, & s \ge l. \end{cases}
$$
This decomposes $[0, l] \times [0, 1]$ into three $C^1$-matched regions with $\det(\nabla^2 G_{\mathrm{prop}}) \equiv 0$ on every region (verified in exact rational arithmetic in certificate `P05`):
- Region A ($0 \le t \le \tau$, $0 \le y \le \sqrt{3}(\tau - t)$): $V_A(y, t) = t(1 + 2\tau - \frac{3}{2} t - \sqrt{3}\, y)$,
- Region B ($0 \le t \le \tau$, $\sqrt{3}(\tau - t) \le y \le l$): $V_B(y, t) = (1 - \tau) t + \frac{1}{2}(l - y)^2$,
- Region C ($\tau \le t \le 1$, $0 \le y \le l$): $V_C(y, t) = t - \frac{1}{2} t^2 - \frac{1}{2} \tau^2 + \frac{1}{2}(l - y)^2$.

Exact integration yields $\mathcal{K}[V_\tau] = \frac{1}{3} + \tau^2 - \frac{5}{6}\tau^3$, maximized uniquely at $\tau = \frac{4}{5}$ with $\mathcal{K}[V_{4/5}] = \frac{41}{75}$, $\int_0^1 \langle 2 V \rangle\, dt = \frac{266}{375}$, $\int_0^1 \langle V_y^2 \rangle\, dt = \frac{48}{125}$, and $\int_0^1 \langle V_t^2 \rangle\, dt = \frac{41}{75}$ (certificates `P01`-`P02`).

---

## 3. Proof of Theorem 2 (Orthogonal Decomposition and Pointwise Slack)

**Theorem 2.** *For every admissible smooth dual cell $V$ on $(\mathbb{R}/L\mathbb{Z}) \times [0, 1]$, define $\bar{v}(t) := \langle V_t(\cdot, t) \rangle \ge 0$ and $\sigma(t) := \sqrt{\operatorname{Var}_y(V_t(\cdot, t))} \ge 0$. Then:*
1. *Orthogonal radial-oscillation decomposition:*
   $$
   \mathcal{K}[V] = \frac{1}{3} - \int_0^1 \big(\bar{v}(t) - (1 - t)\big)^2\, dt + \int_0^1 \Big(\langle V_y(\cdot, t)^2 \rangle - \sigma(t)^2\Big)\, dt.
   $$
2. *Pointwise gradient-time-concavity bound:*
   $$
   V_y(y, t)^2 \le 2\big(V(y, t) - t V_t(y, t)\big) \qquad \forall (y, t) \in (\mathbb{R}/L\mathbb{Z}) \times [0, 1],
   $$
   *and hence, after spatial averaging,*
   $$
   \langle V_y(\cdot, t)^2 \rangle \le 2 \int_0^t \bar{v}(s)\, ds - 2 t \bar{v}(t) \qquad \forall t \in [0, 1].
   $$

**Proof.** For (1), since $V(y, 0) = 0$ we have $\langle V(\cdot, t) \rangle = \int_0^t \bar{v}(s)\, ds$. By Fubini's theorem,
$$
\int_0^1 2 \langle V(\cdot, t) \rangle\, dt = \int_0^1 2(1 - t) \bar{v}(t)\, dt.
$$
Writing $\langle V_t(\cdot, t)^2 \rangle = \bar{v}(t)^2 + \sigma(t)^2$ and completing the square in $2(1 - t)\bar{v}(t) - \bar{v}(t)^2 = (1 - t)^2 - (\bar{v}(t) - (1 - t))^2$ with $\int_0^1 (1 - t)^2\, dt = \frac{1}{3}$ yields (1).

For (2), for the primal cell $w(x, t)$ associated to $V$ by Theorem 1, $w(x, 0) = 0$ and $w_{tt}(x, \cdot) \le 0$ imply $w(x, t) \ge t w_t(x, t)$ for all $(x, t)$. Substituting $w(x, t) = V(y, t) - \frac{1}{2} V_y(y, t)^2$ and $w_t(x, t) = V_t(y, t)$ gives $V - \frac{1}{2} V_y^2 \ge t V_t$, i.e. $V_y^2 \le 2(V - t V_t)$ pointwise everywhere. Averaging over $y \in [0, L]$ gives $\langle V_y^2 \rangle \le 2 \langle V \rangle - 2 t \bar{v}(t) = 2 \int_0^t \bar{v}(s)\, ds - 2 t \bar{v}(t)$. $\square$

**Remark.** Substituting (2) directly into $\mathcal{K}[V]$ gives $\mathcal{K}[V] \le \int_0^1 \langle (4 - 6 t) V_t - V_t^2 \rangle\, dt \le \int_0^{2/3} (2 - 3 t)^2\, dt = \frac{8}{9}$ pointwise in $y$, recovering [6, Section 12]. On $G_{\mathrm{prop}}$ at $\tau = \frac{4}{5}$, the pointwise slack $2(V - t V_t) - V_y^2$ vanishes identically on Regions A and B and equals $t^2 - \tau^2$ on Region C, integrating to $\frac{13}{375}$ (certificate `P04`). The exact energy budget of $G_{\mathrm{prop}}$ in the decomposition of Theorem 2(1) is $\frac{1}{3} - \frac{32}{1875} + \frac{48}{125} - \frac{96}{625} = \frac{41}{75}$ (certificate `P03`).

---

## 4. Proof of Theorem 3 (One-Sided Periodic Gagliardo-Nirenberg Inequalities)

**Theorem 3.** *Let $L > 0$ and let $f \in C^2(\mathbb{R}/L\mathbb{Z})$ satisfy $f''(y) \le 1$ for all $y \in \mathbb{R}$.*
1. *(Unconditional universal inequality)* $\langle f'^2 \rangle \le \sqrt{15}\, \sqrt{\operatorname{Var}(f)}$.
2. *(Sharp even-unimodal inequality)* *If in addition $f$ is even about some point and unimodal on a period (i.e. $f' \ge 0$ on $[y_0, y_0 + L/2]$ and $f' \le 0$ on $[y_0 - L/2, y_0]$), then*
   $$
   \langle f'^2 \rangle \le \sqrt{5}\, \sqrt{\operatorname{Var}(f)},
   $$
   *and the constant $\sqrt{5}$ is sharp, attained by the periodic parabola $f(y) = \frac{1}{2} y^2 - \frac{1}{6} l^2$ on $[-l, l]$ (approximated by smooth periodic functions).*

**Proof of (1).** Replacing $f$ by $f - \langle f \rangle$ leaves $f'$, $f''$, and $\operatorname{Var}(f)$ unchanged, so assume $\langle f \rangle = 0$ and $\operatorname{Var}(f) = \langle f^2 \rangle$. Let $M := \|f'\|_2 = \sqrt{\langle f'^2 \rangle}$. If $M = 0$ the bound is trivial; assume $M > 0$.

Fix any $h > 0$ and $y \in \mathbb{R}$. By Taylor's theorem with integral remainder and $f'' \le 1$:
$$
f(y - h) = f(y) - h f'(y) + \int_0^h (h - s) f''(y - s)\, ds \le f(y) - h f'(y) + \frac{1}{2} h^2,
$$
$$
f(y + h) = f(y) + h f'(y) + \int_0^h (h - s) f''(y + s)\, ds \le f(y) + h f'(y) + \frac{1}{2} h^2.
$$
Rearranging gives $h f'(y) - \frac{1}{2} h^2 \le f(y) - f(y - h)$ and $-h f'(y) - \frac{1}{2} h^2 \le f(y) - f(y + h)$. Checking the two cases $f'(y) \ge 0$ and $f'(y) < 0$ gives, pointwise everywhere,
$$
\left(h |f'(y)| - \frac{1}{2} h^2\right)_+^2 \le \big(f(y) - f(y - h)\big)_+^2 + \big(f(y) - f(y + h)\big)_+^2.
$$
Average over $y \in \mathbb{R}/L\mathbb{Z}$. By translation invariance ($y \mapsto y - h$), $\langle (f(y) - f(y + h))_+^2 \rangle = \langle (f(y - h) - f(y))_+^2 \rangle = \langle (f(y) - f(y - h))_-^2 \rangle$. Since $a_+^2 + a_-^2 = a^2$,
$$
\left\langle \left(h |f'| - \frac{1}{2} h^2\right)_+^2 \right\rangle
\le \left\langle \big(f(y) - f(y - h)\big)^2 \right\rangle
= 2 \langle f^2 \rangle - 2 \langle f(y) f(y - h) \rangle.
$$
On the left-hand side, $h |f'(y)| \le (h |f'(y)| - \frac{1}{2} h^2)_+ + \frac{1}{2} h^2$ pointwise, so Minkowski's triangle inequality in $L^2(\mathbb{R}/L\mathbb{Z})$ gives $h M \le \|(h |f'| - \frac{1}{2} h^2)_+\|_2 + \frac{1}{2} h^2$. Hence, for every $h \in [0, 2 M]$ (where $h M - \frac{1}{2} h^2 \ge 0$),
$$
\left(h M - \frac{1}{2} h^2\right)^2 \le 2 \langle f^2 \rangle - 2 \langle f(y) f(y - h) \rangle.
$$
Set $H := 2 M$ and integrate both sides over $(u, v) \in [0, H]^2$ with $h = |u - v| \in [0, H]$. By translation invariance, $\langle f(y) f(y - |u - v|) \rangle = \langle f(y - u) f(y - v) \rangle$, so the right-hand side integrates to
$$
\int_0^H \int_0^H \Big(2 \langle f^2 \rangle - 2 \langle f(y - u) f(y - v) \rangle\Big)\, du\, dv
= 2 H^2 \langle f^2 \rangle - 2 \left\langle \left(\int_0^H f(y - u)\, du\right)^2 \right\rangle
\le 2 H^2 \langle f^2 \rangle = 8 M^2 \langle f^2 \rangle.
$$
On the left-hand side, substituting $h = |u - v| = 2 M s$ ($s \in [0, 1]$) gives
$$
\int_0^H \int_0^H \left(|u - v| M - \frac{1}{2}(u - v)^2\right)^2 du\, dv
= 2 \int_0^H (H - h) \left(h M - \frac{1}{2} h^2\right)^2 dh
= 32 M^6 \int_0^1 s^2 (1 - s)^3\, ds = \frac{8}{15} M^6
$$
(verified in certificate `P06`). Combining the two sides gives $\frac{8}{15} M^6 \le 8 M^2 \langle f^2 \rangle$, i.e. $M^4 \le 15 \langle f^2 \rangle$, which is $\langle f'^2 \rangle \le \sqrt{15}\, \sqrt{\operatorname{Var}(f)}$.

**Proof of (2).** First, for *any* $L$-periodic $f \in C^2$ with $\langle f \rangle = 0$ and $f'' \le 1$, let $c := \langle f'^2 \rangle$. Since $(f - c)^2 \ge 0$ and $1 - f'' \ge 0$, integration by parts gives
$$
0 \le \left\langle (f - c)^2 (1 - f'') \right\rangle
= \langle f^2 \rangle + c^2 + 2 \langle f f'^2 \rangle - 2 c \langle f'^2 \rangle
= \langle f^2 \rangle + 2 \langle f f'^2 \rangle - \langle f'^2 \rangle^2,
$$
and therefore unconditionally
$$
\langle f'^2 \rangle^2 \le \langle f^2 \rangle + 2 \langle f f'^2 \rangle. \tag{1}
$$
Now assume $f$ is even about $y = 0$ and unimodal with $f'(y) \ge 0$ on $[0, L/2]$. Set $m := \min f = f(0)$, $h(y) := f(y) - m \ge 0$, and $\phi(y) := 2 h(y) - h'(y)^2$. On $[0, L/2]$, we have $h'(y) \ge 0$ and
$$
\phi'(y) = 2 h'(y) - 2 h'(y) h''(y) = 2 h'(y)\big(1 - h''(y)\big) \ge 0.
$$
Thus both $h$ and $\phi$ are nondecreasing on $[0, L/2]$. By Chebyshev's integral inequality for two comonotonic functions on $[0, L/2]$,
$$
\frac{2}{L} \int_0^{L/2} h(y) \phi(y)\, dy \ge \left(\frac{2}{L} \int_0^{L/2} h(y)\, dy\right)\left(\frac{2}{L} \int_0^{L/2} \phi(y)\, dy\right).
$$
Since both $h$ and $\phi$ are even on $[-L/2, L/2]$, the half-period averages equal the full-period averages, so $\langle (h - \langle h \rangle) \phi \rangle \ge 0$. Since $h - \langle h \rangle = f$, $\phi = 2(f - m) - f'^2$, and $\langle f \rangle = 0$, this yields
$$
0 \le \langle f(2 f - 2 m - f'^2) \rangle = 2 \langle f^2 \rangle - \langle f f'^2 \rangle \implies \langle f f'^2 \rangle \le 2 \langle f^2 \rangle.
$$
Substituting into (1) gives $\langle f'^2 \rangle^2 \le 5 \langle f^2 \rangle = 5 \operatorname{Var}(f)$. On the periodic parabola $f(y) = \frac{1}{2} y^2 - \frac{1}{6} l^2$ on $[-l, l]$, $\langle f'^2 \rangle = \frac{1}{3} l^2$ and $\operatorname{Var}(f) = \frac{1}{45} l^4$, achieving equality $\langle f'^2 \rangle^2 / \operatorname{Var}(f) = 5$ (certificate `P07`). $\square$

---

## 5. Proof of Theorems 4 and 5 (Step-Multiplier Dual Upper Bounds and Conditional Reduction)

**Lemma (General Step-Multiplier Dual Upper Bound).** *Suppose an admissible smooth dual cell $V$ satisfies $\langle V_y(\cdot, t)^2 \rangle \le \sqrt{C}\, \sqrt{\operatorname{Var}_y(V(\cdot, t))}$ for all $t \in [0, 1]$ with a constant $C > 0$. Then for every measurable weight function $\lambda : [0, 1] \to [0, 1]$, setting $\Lambda(t) := \int_t^1 \lambda(r)\, dr$, $\tilde{\Lambda}(t) := \int_t^1 (1 - \lambda(r))\, dr = 1 - t - \Lambda(t)$, and $A_\lambda(t) := 1 - t + \Lambda(t) - t \lambda(t)$, we have*
$$
\mathcal{K}[V] \le \mathcal{B}_C[\lambda] := \int_0^1 \big(A_\lambda(t)_+\big)^2\, dt + \frac{C}{4} \int_0^1 \tilde{\Lambda}(t)^2\, dt. \tag{2}
$$

**Proof.** Let $\tilde{V}(y, t) := V(y, t) - \langle V(\cdot, t) \rangle$. Since $\tilde{V}(y, 0) = 0$, we have $\tilde{V}(y, t) = \int_0^t \tilde{V}_t(y, s)\, ds$. By Minkowski's integral inequality in $L^2(\mathbb{R}/L\mathbb{Z})$,
$$
\sqrt{\operatorname{Var}_y(V(\cdot, t))} = \|\tilde{V}(\cdot, t)\|_2 \le \int_0^t \|\tilde{V}_t(\cdot, s)\|_2\, ds = \int_0^t \sigma(s)\, ds,
$$
and hence $\langle V_y(\cdot, t)^2 \rangle \le \sqrt{C} \int_0^t \sigma(s)\, ds$. Combining this with Theorem 2(2) via the convex combination $\lambda(t) \in [0, 1]$ gives
$$
\langle V_y(\cdot, t)^2 \rangle \le \lambda(t)\left(2 \int_0^t \bar{v}(s)\, ds - 2 t \bar{v}(t)\right) + (1 - \lambda(t)) \sqrt{C} \int_0^t \sigma(s)\, ds.
$$
Integrating over $t \in [0, 1]$ and applying Fubini's theorem yields
$$
\int_0^1 \langle V_y(\cdot, t)^2 \rangle\, dt
\le \int_0^1 2\big(\Lambda(t) - t \lambda(t)\big) \bar{v}(t)\, dt + \int_0^1 \sqrt{C}\, \tilde{\Lambda}(t)\, \sigma(t)\, dt.
$$
Substituting into Theorem 2(1) (written as $\mathcal{K}[V] = \int_0^1 (2(1-t)\bar{v} - \bar{v}^2 + \langle V_y^2 \rangle - \sigma^2)\, dt$) gives
$$
\mathcal{K}[V] \le \int_0^1 \Big(2 A_\lambda(t) \bar{v}(t) - \bar{v}(t)^2\Big)\, dt + \int_0^1 \Big(\sqrt{C}\, \tilde{\Lambda}(t)\, \sigma(t) - \sigma(t)^2\Big)\, dt.
$$
Since $\bar{v}(t) \ge 0$ and $\sigma(t) \ge 0$, pointwise completion of the square gives $2 A_\lambda(t) \bar{v}(t) - \bar{v}(t)^2 \le (A_\lambda(t)_+)^2$ and $\sqrt{C}\, \tilde{\Lambda}(t)\, \sigma(t) - \sigma(t)^2 \le \frac{C}{4} \tilde{\Lambda}(t)^2$. Integrating over $t \in [0, 1]$ proves (2). $\square$

**Proof of Theorem 4 (Unconditional Universal Upper Bound).** By Theorem 1 and Theorem 3(1), every smooth admissible dual cell satisfies the hypothesis of the Lemma with $C = 15$ (since $V_{yy}(\cdot, t) < 1$ for every $t \in [0, 1]$). Evaluating the exact piecewise-polynomial integral (2) for the 2-piece step multiplier
$$
\lambda(t) = \begin{cases} 1, & 0 \le t \le \frac{3}{5}, \\ \frac{1}{2}, & \frac{3}{5} < t \le 1, \end{cases}
$$
gives:
- On $[0, 3/5]$: $\Lambda(t) = \frac{4}{5} - t$, $\tilde{\Lambda}(t) = \frac{1}{5}$, $A_\lambda(t) = \frac{9}{5} - 3 t$ (vanishing at $t = \frac{3}{5}$), so $\int_0^{3/5} A_\lambda(t)_+^2\, dt = \frac{81}{125}$ and $\frac{15}{4} \int_0^{3/5} (\frac{1}{5})^2\, dt = \frac{9}{100}$.
- On $(3/5, 1]$: $\Lambda(t) = \frac{1}{2}(1 - t)$, $\tilde{\Lambda}(t) = \frac{1}{2}(1 - t)$, $A_\lambda(t) = \frac{3}{2} - 2 t$ (positive on $[3/5, 3/4]$), so $\int_{3/5}^{3/4} (\frac{3}{2} - 2 t)^2\, dt = \frac{9}{2000}$ and $\frac{15}{4} \int_{3/5}^1 \frac{1}{4}(1 - t)^2\, dt = \frac{1}{50}$.
Summing the four rational terms yields
$$
\mathcal{B}_{15}[\lambda] = \frac{81}{125} + \frac{9}{100} + \frac{9}{2000} + \frac{1}{50} = \frac{1296 + 180 + 9 + 40}{2000} = \frac{1525}{2000} = \frac{61}{80} = 0.7625
$$
(verified in certificate `P09`). Choosing instead $\lambda(t) = 1$ on $[0, 4/7]$ and $\lambda(t) = \frac{5}{9}$ on $(4/7, 1]$ yields $\Gamma \le \frac{1206964}{1583631} \approx 0.76215$ (certificate `P10`). Combining with $\Gamma \ge \frac{41}{75}$ and $c_3 = -\frac{\pi}{2}\Gamma$ yields $-\frac{61\pi}{160} \le c_3 \le -\frac{41\pi}{150}$. $\square$

**Proof of Theorem 5 (Even-Unimodal Upper Bound & Exact Conditional Reduction).** For any even unimodal smooth dual cell $V$, Theorem 3(2) applies at every height $t \in [0, 1]$ with $C = 5$. Evaluating (2) at the 3-piece rational multiplier $\lambda = 1$ on $[0, 1/2]$, $\lambda = 1/3$ on $(1/2, 3/4]$, $\lambda = 0$ on $(3/4, 1]$ gives $\mathcal{B}_5[\lambda] = \frac{11}{18} = 0.6111\ldots$ (certificate `P12`), and at $\lambda = 1$ on $[0, 9/20]$, $\lambda = 2/5$ on $(9/20, 7/10]$, $\lambda = 0$ on $(7/10, 1]$ gives $\mathcal{B}_5[\lambda] = \frac{48863}{80000} = 0.6107875$ (certificate `P13`).

If the 1D periodic inequality $\langle f f'^2 \rangle \le 2 \langle f^2 \rangle$ holds for all zero-mean $L$-periodic $f \in C^2$ with $f'' \le 1$, then (1) immediately yields $\langle f'^2 \rangle^2 \le 5 \operatorname{Var}(f)$ universally without evenness or unimodality, upgrading the universal bound to $\Gamma \le \frac{48863}{80000}$.

Finally, to certify that no 1D relaxation using only $\bar{v} \ge 0$, $\bar{v}' \le 0$, $\sigma \ge 0$, $z(t) \le 2 \int_0^t \bar{v} - 2 t \bar{v}(t)$, and $z(t) \le \sqrt{5} \int_0^t \sigma$ can prove $\Gamma \le \frac{41}{75}$, certificate `P14` constructs an explicit 20-step piecewise-constant rational triple $(\bar{v}, \sigma, z)$ satisfying every constraint in continuous time (using the conservative rational lower bound $\frac{2236}{1000} < \sqrt{5}$) whose exact objective value is
$$
\frac{1478233}{2500000} = 0.5912932 > \frac{41}{75} = 0.546666\ldots
$$
Thus resolving PC-91202 requires genuine 2D Monge-Ampere coupling of $\det(\nabla^2 G) = (1 - V_{yy})(-V_{tt}) - V_{yt}^2 \ge 0$ beyond its spatial average. $\square$

---

## 6. Independent Numerical Probes in Dual Coordinates

To test the opposite direction (searching for a counterexample $\mathcal{K}[V] > \frac{41}{75}$), we implemented three unconstrained dual-space optimizers (not part of the rigorous proof, and removed from the final clean deliverable folder):
1. **Hinge-integral family** $G(y, t) = \int_0^l (y - s + a(s) t + b(s) t^2)_+\, ds + \alpha t + \sum_k q_k (t - t_k)_+^2 / 2$ ($b \ge 0$, $q_k \ge 0$): Powell optimization from both $G_{\mathrm{prop}}$ and random starts converged back to $G_{\mathrm{prop}}$ ($a \equiv \sqrt{3}$, $b \equiv 0$, $l \approx 0.8\sqrt{3}$, $\mathcal{K} \le 0.54664 < 41/75$).
2. **Universal even Legendre-envelope L-BFGS-B** ($N_x = 41, M = 20$ and $N_x = 81, M = 40$, exact analytical gradients): all runs from perturbed $G_{\mathrm{prop}}$ and random periods $l \in [0.5, 5.0]$ remained below $41/75$ (best $0.54658 < 0.54667$).
3. **Asymmetric (non-even) periodic Legendre-envelope perturbations** on 1-period and 2-period domains: 180 random asymmetric perturbations yielded zero improvement over $G_{\mathrm{prop}}$.

These probes provide independent numerical corroboration that $\Gamma = \frac{41}{75}$ is likely sharp, while our rigorous results remain strictly within what is proved unconditionally above.

---

## 7. References

1. G. Buttazzo, *The problem of minimal resistance, old and new*, arXiv:2511.01041v1 (2025), https://arxiv.org/abs/2511.01041v1 (Theorem 2.3 on the slope gap and radial profiles).
2. A. Plakhov, *A note on Newton's problem of minimal resistance for convex bodies*, arXiv:1908.01042 (2019), https://arxiv.org/abs/1908.01042 (boundary values theorem).
3. G. Wachsmuth, *New numerical solutions to Newton's problem of least resistance via a convex hull approach*, arXiv:2511.09177v1 (2025), https://arxiv.org/abs/2511.09177v1.
4. A. Plakhov, *Method of nose stretching in Newton's problem of minimal resistance*, arXiv:2003.06682v2 (2020), https://arxiv.org/abs/2003.06682v2.
5. L. Lokutsievskiy, G. Wachsmuth, and M. Zelikin, *Non-optimality of conical parts for Newton's problem of minimal resistance in the class of convex bodies and the limiting case of infinite height*, arXiv:2009.12128v2 (2020), https://arxiv.org/abs/2009.12128v2.
6. X. Zhang and Z. Cui, *Newton drag for a shallow convex body* (PC-91202 accompanying note and exact checker), pinned commit `1dc996c3c944d903d29af46cecc1585bc073ba2e`, https://github.com/DelicateNorman/shallow-newton-drag/tree/1dc996c3c944d903d29af46cecc1585bc073ba2e.
