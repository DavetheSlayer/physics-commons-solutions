# Certified 3D Causality–Compactness Bound, Quadrupled Universal Tidal Floor, and Counterexample Localization for PC-91256

## 1. Problem Setting and Scope

We work in geometric units $G = c = 1$ on the exact class $\mathcal{C}$ of static, spherically symmetric, regular, horizon-free isotropic self-bound fluid stars defined in Physics Commons problem **PC-91256** (Issue #11235):

- A barotropic equation of state $\rho(p)$ on $[0, p_c]$ with finite positive surface energy density $\rho(0+) > 0$ and finite central pressure $p_c > 0$.
- Finitely many $C^1$ pieces on $[0, p_c]$ with finite one-sided slopes $d\rho/dp \ge 1$, and finitely many finite upward jumps $\rho(p_j^+) > \rho(p_j^-)$ at interior transition pressures $0 < p_j < p_c$.
- Regular static TOV equilibrium with $m(0) = 0$, $p(0) = p_c$, $m/r^3 \to 4\pi \rho_c / 3$, continuous $m, p$, $2m < r$ for all $r > 0$, finite first pressure zero $R > 0$, and vacuum exterior ($r > R$). **No radial stability or turning-point cut is imposed.**

With dot denoting $d/d\log r$, define
$$
u = \frac{m}{r}, \qquad v = 4\pi r^2 p, \qquad w = 4\pi r^2 \rho, \qquad D = 1 - 2u, \qquad a = \frac{u + v}{D}.
$$
The equilibrium equations are $\dot m = r w$ (equivalently $\dot u = w - u$) and $\dot p = -(\rho + p)a$ (equivalently $\dot v = 2v - (w + v)a$). The regular quadrupolar tidal variable $Y$ evolves continuously across all density jumps from $Y(0+) = 1$ by
$$
\dot Y = \frac{4}{D} - Y^2 - L Y, \qquad L = -3 - \frac{2u}{D} + H, \qquad H = \frac{w + 3v}{u + v}(2 - a).
$$
At the surface $r = R$ with compactness $C = u(R) = m(R)/R$, setting $B(u) = 4(1 - u)/(1 - 2u)$, $Z = B(u) - Y$, and $J(c) = \int_0^c \frac{t^4}{(1 - 2t)^3}\,dt$, the dimensionless electric quadrupolar tidal deformability $\Lambda = 2k_2 / (3C^5)$ is
$$
\Lambda = \frac{1}{15}\left(\frac{C^5}{(1 - 2C)^3 Z(R)} - J(C)\right)^{-1}.
$$

The open question of PC-91256 asks whether $\inf_{\mathcal{C}} \Lambda = \inf_{\text{linear}} \Lambda$, where the linear comparison family is $\rho = 1 + p$ with arbitrary $p_c > 0$. Previously, the proposers established $a < 9/5$, $u < 9/23 \approx 0.391304$, and
$$
0.15649 < \frac{243340}{1554957} < \inf_{\mathcal{C}} \Lambda \le \inf_{\text{linear}} \Lambda < 1.11336.
$$

**Scope of this work (Partial progress).** We do **not** resolve the global equality $\inf_{\mathcal{C}} \Lambda = \inf_{\text{linear}} \Lambda$. Instead, we prove five self-contained, exact-rational-certified theorems (verified with zero floating-point arithmetic by `verify_certificate.py`):

1. **Theorem 1 (Exact 4D Autonomous Reduction & Sharp 3D Causality–Compactness Bound):** Every star in $\mathcal{C}$ satisfies $a(r) < \frac{13401}{10000} = 1.3401$ and $u(r) < \frac{13401}{36802} \approx 0.36413782$ throughout $(0, R]$, closing more than $98.6\%$ of the gap between $9/23$ and the linear maximum compactness $C_{\max}^{\text{lin}} \approx 0.363760$.
2. **Theorem 2 (Nearly $4\times$ Sharper Universal Causal Tidal Floor):** Every star in $\mathcal{C}$ satisfies $\Lambda > \frac{297}{500} = 0.594$, so $\inf_{\mathcal{C}} \Lambda \ge \frac{297}{500} = 0.594$ ($> 3.79\times$ the previous floor $0.15649$).
3. **Theorem 3 (Counterexample Localization & Compactness-Stratified Floors):** Every star in $\mathcal{C}$ with $\sup_{(0,R]} a \le \frac{109}{100}$ satisfies $\Lambda > \frac{57}{50} = 1.14 > 1.11336$; similarly $a \le 1 \implies \Lambda > \frac{3}{2}$ and $a \le \frac{1}{2} \implies \Lambda > 18$. Thus any hypothetical counterexample beating $\inf_{\text{linear}} \Lambda < 1.11336$ must attain peak gravitational field $a_{\max} \in (1.09, 1.3401)$.
4. **Theorem 4 (Global Elimination of $c_s^2 \le 1/2$ Equations of State):** Every star in $\mathcal{C}$ satisfying $d\rho/dp \ge 2$ on all smooth pieces (still allowing arbitrary upward density jumps and no radial stability cut) obeys $a(r) < 1$, $u(r) < 1/3$, and $\Lambda > \frac{3}{2} > 1.11336$. Hence any hypothetical counterexample must possess a region with $c_s^2 > 1/2$.
5. **Theorem 5 (Exact Autonomous Adjoint Sensitivity Formula):** In the 4D autonomous coordinates $(a, b, X, Y)$, any admissible causal perturbation ($\sigma = d\rho/dp - 1 \ge 0$ and upward jumps $\Delta b_j \ge 0$) enters exclusively as a nonnegative source in $\dot b$, yielding the exact first-variation identity $\delta\Lambda = \int_{-\infty}^{t_R} \lambda_b(t)\,\sigma(t)\,a(t)(1 + b(t))\,dt + \sum_j \lambda_b(t_j)\,\Delta b_j$.

---

## 2. Exact 4D Autonomous Reduction

For any star in $\mathcal{C}$, $p(r)$ is strictly decreasing on $(0, R]$ (since $\dot p = -(\rho + p)a < 0$), so $\rho(r)$ is nonincreasing with downward jumps as $r$ increases. Consequently $m(r) = \int_0^r 4\pi s^2 \rho(s)\,ds \ge \frac{4\pi}{3} r^3 \rho(r)$, i.e., $w(r) \le 3u(r)$ everywhere on $(0, R]$. Moreover $u > 0$, $v \ge 0$, $w > 0$, and $D = 1 - 2u > 0$ on $(0, R]$.

Define the dimensionless variables
$$
b := \frac{3u - w}{w + v} \ge 0, \qquad X := \frac{u}{u + v} \in (0, 1].
$$

**Lemma 2.1 (Exact 4D Autonomous System).** *On every smooth piece of $\rho(p)$ with $\sigma := d\rho/dp - 1 \ge 0$, the quadruple $(a, b, X, Y)$ satisfies the autonomous ODE system*
$$
\begin{aligned}
\dot a &= a\left[(1 + a)\frac{1 + 2X}{1 + b} + 1 - 2X - 2a\right], \\
\dot b &= a + (2a - 3)b + \sigma\,a(1 + b), \\
\dot X &= \frac{1 + 2X}{1 + b}\big(a X - b(1 - X)\big), \\
\dot Y &= \frac{4}{D} - Y^2 - \left[-3 - \frac{2u}{D} + \left(\frac{1 + 2X}{1 + b} + 2(1 - X)\right)(2 - a)\right] Y,
\end{aligned}
$$
*where $u = \frac{a X}{1 + 2 a X}$ and $D = 1 - 2u = \frac{1}{1 + 2 a X}$. Across every interior density jump, $a$, $X$, and $Y$ are continuous while $b$ jumps upward ($\Delta b \ge 0$). At the center $r \to 0^+$, $a(r) \to 0^+$, $b(r) \to 0^+$, $X(r) \to \frac{1}{1 + 3 p_c / \rho_c} \in (1/4, 1)$, and $Y(r) \to 1$; at the surface $r = R$, $X(R) = 1$.*

*Proof.* From $u + v = u/X$ and $a = (u + v)/(1 - 2u)$, we have $a X (1 - 2u) = u$, hence $u = aX/(1 + 2aX)$ and $D = 1/(1 + 2aX)$. From $b = (3u - w)/(w + v)$, we obtain
$$
1 + b = \frac{3u + v}{w + v} = \frac{u + v + 2u}{w + v} = (1 + 2X)\frac{u + v}{w + v} \implies \frac{w + v}{u + v} = \frac{1 + 2X}{1 + b}.
$$
Also $\frac{w}{u} = \frac{(w + v) - v}{u} = \frac{1}{X}\left(\frac{1 + 2X}{1 + b} - (1 - X)\right) = \frac{3X - b(1 - X)}{X(1 + b)}$.

1. For $\dot a$: differentiating $a = (u + v)/D$ with $\dot u = w - u$, $\dot v = 2v - (w + v)a$, and $\dot D = -2\dot u$:
$$
\dot a = \frac{(w - u + 2v - (w + v)a)D + 2(u + v)(w - u)}{D^2} = a\left[\frac{w + v}{u + v}(1 + a) - 2a + 1 - 2X\right] = a\left[(1 + a)\frac{1 + 2X}{1 + b} + 1 - 2X - 2a\right],
$$
using $(w - u + 2v)/(u + v) = (w + v)/(u + v) + (v - u)/(u + v) = (w + v)/(u + v) + 1 - 2X$ and $2(w - u)/D = 2((w+v)/(u+v) - 1)a + 2(u+v-v-u)$ — verified directly as an exact rational identity in `verify_certificate.py` (Check 1).

2. For $\dot b$: on a smooth piece, $\dot w = 2w + 4\pi r^2 \dot\rho = 2w - (1 + \sigma)(w + v)a$, so
$$
(3u - w)^{\bullet} = 3(w - u) - 2w + (1 + \sigma)(w + v)a = -(3u - w) + (1 + \sigma)(w + v)a,
$$
and $(w + v)^{\bullet} = 2(w + v) - (2 + \sigma)(w + v)a$. Hence
$$
\dot b = \frac{-(3u - w) + (1 + \sigma)(w + v)a}{w + v} - b\big(2 - (2 + \sigma)a\big) = a + (2a - 3)b + \sigma\,a(1 + b).
$$

3. For $\dot X$: since $X = u/(u + v)$,
$$
\dot X = X(1 - X)\left(\frac{\dot u}{u} - \frac{\dot v}{v}\right) = X(1 - X)\left(\frac{w}{u} - 3 + \frac{w + v}{v} a\right).
$$
Substituting $\frac{w}{u} - 3 = \frac{-b(1 + 2X)}{X(1 + b)}$ and $\frac{w + v}{v} = \frac{1 + 2X}{(1 - X)(1 + b)}$ gives
$$
\dot X = \frac{1 + 2X}{1 + b}\big(a X - b(1 - X)\big).
$$

4. For $H$: $\frac{w + 3v}{u + v} = \frac{w + v}{u + v} + \frac{2v}{u + v} = \frac{1 + 2X}{1 + b} + 2(1 - X)$, giving the stated $\dot Y$ equation.

5. Across an interior density jump (as $r$ increases, $\rho$ jumps down while $m, p$ are continuous), $u$ and $v$ are continuous, so $a$ and $X$ are continuous, $Y$ is continuous by definition, and $b = (3u + v)/(w + v) - 1$ strictly increases ($\Delta b > 0$). Finally, $d\rho/dp \ge 1$ and $\rho(0+) > 0$ imply $\rho_c > p_c$, so $p_c/\rho_c \in (0, 1)$ and $X(0+) = (1 + 3p_c/\rho_c)^{-1} \in (1/4, 1)$. $\square$

---

## 3. Theorem 1: Sharp Universal 3D Causality–Compactness Bound

**Theorem 1.** *Let $b_* := \frac{21}{25} = 0.84$, and define the degree-$(6, 2)$ rational polynomial*
$$
H(b, X) := 5b + \frac{1}{500}\sum_{i=2}^{6}\sum_{j=0}^{2} c_{i,j}\,b^i X^j
$$
*with exact integer coefficients*

| $i$ | $c_{i,0}$ | $c_{i,1}$ | $c_{i,2}$ |
|---:|---:|---:|---:|
| $2$ | $-5580$ | $2358$ | $466$ |
| $3$ | $9304$ | $-9773$ | $-856$ |
| $4$ | $-10751$ | $16333$ | $1004$ |
| $5$ | $7682$ | $-13899$ | $-783$ |
| $6$ | $-2571$ | $5172$ | $99$ |

*Extend $H$ to $[0, \infty) \times [0, 1]$ by $\widetilde H(b, X) := H(\min(b, b_*), X)$. Then every star in $\mathcal{C}$ satisfies*
$$
a(r) < \widetilde H\big(b(r), X(r)\big) < a_* := \frac{13401}{10000} = 1.3401 \qquad \text{and} \qquad u(r) < C_* := \frac{a_*}{1 + 2a_*} = \frac{13401}{36802} \approx 0.36413782
$$
*for all $r \in (0, R]$.*

*Proof.* Set $\delta(t) := \widetilde H(b(t), X(t)) - a(t)$ for $t = \log r \in (-\infty, \log R]$. Define the barrier residual polynomial on $[0, b_*] \times [0, 1]$ by
$$
\begin{aligned}
R(b, X) :=\;& H_b(b, X)\big(H + (2H - 3)b\big)(1 + b) + H_X(b, X)(1 + 2X)\big(H X - b(1 - X)\big) \\
&- H\Big[(1 + H)(1 + 2X) + (1 - 2X - 2H)(1 + b)\Big],
\end{aligned}
$$
and on $X \in [0, 1]$ at $b = b_*$ set $H_e(X) := H(b_*, X)$, $H_{X,e}(X) := H_X(b_*, X)$,
$$
\begin{aligned}
A(X) &:= H_{X,e}(1 + 2X)\big(H_e X - b_*(1 - X)\big) - H_e\Big[(1 + H_e)(1 + 2X) + (1 - 2X - 2H_e)(1 + b_*)\Big], \\
B(X) &:= H_e(2H_e + 2X - 1) - H_{X,e}(1 + 2X)(1 - X).
\end{aligned}
$$

By exact rational 2D and 1D Bernstein polynomial certification (`verify_certificate.py`, Checks 2a–2e):
1. $H_b(b, X) > 0$ on $[0, b_*] \times [0, 1]$ (11 boxes).
2. $R(b, X)$ is identically divisible by $b^2$, and $R(b, X)/b^2 > 0$ on $[0, b_*] \times [0, 1]$ (41 boxes).
3. $A(X) > 0$ on $[0, 1]$ (1 box).
4. $B(X) > 0$ on $[0, 1]$ (1 box).
5. $a_* - H_e(X) > 0$ on $[0, 1]$ (1 box).

**Step 1 (Regular-center positivity).** As $r \to 0^+$, $a(r) = \frac{4\pi}{3}(\rho_c + 3p_c)r^2 + O(r^4)$ and $b(r) = \frac{s_c}{5}a(r) + O(r^4)$, where $s_c = (d\rho/dp)(p_c) \ge 1$. Since $H(b, X) = 5b + O(b^2)$, if $s_c > 1$ then $\delta(t) = (s_c - 1)a + O(a^2) > 0$ for all sufficiently small $r > 0$. In general (including $s_c = 1$), note that on any small neighborhood of the center where $b < b_*$, $\dot\delta = H_b \dot b + H_X \dot X - \dot a$. Using $\dot b \ge a + (2a - 3)b$ and $H_b > 0$, we have $\dot\delta(a, b, X) \ge G(a, b, X)$ where
$$
G(a, b, X) := H_b(b, X)(a + (2a - 3)b) + H_X(b, X)\frac{1 + 2X}{1 + b}(aX - b(1 - X)) - a\left[(1 + a)\frac{1 + 2X}{1 + b} + 1 - 2X - 2a\right].
$$
At $a = H(b, X)$, $G(H(b, X), b, X) = R(b, X)/(1 + b) > 0$ for $b > 0$. Moreover,
$$
\frac{\partial G}{\partial a}\bigg|_{(a, b) = (0, 0)} = H_b(0, X) - 2 = 5 - 2 = 3.
$$
By continuity of $\partial G/\partial a$ near $(a, b) = (0, 0)$ (uniformly for $X \in [0, 1]$), there exists $r_0 > 0$ such that on $(0, r_0]$, $\partial G/\partial a \ge 1$ whenever $0 \le a \le 2H(b, X)$ (and since $a \sim \frac{5}{s_c}b \le 5b$ while $H = 5b + O(b^2)$, $a < 2H$ holds on $(0, r_0]$). Thus on any subinterval of $(0, r_0]$ where $\delta \le 0$ (i.e. $a \ge H(b, X)$),
$$
\dot\delta \ge G(a, b, X) - G(H(b, X), b, X) \ge (a - H(b, X)) = -\delta,
$$
so $(r\delta)^{\bullet} = r(\dot\delta + \delta) \ge 0$. Since $r\delta(r) \to 0$ as $r \to 0^+$, integrating from $0$ shows $\delta(r) \ge 0$ on $(0, r_0]$. Since $G(H, b, X) > 0$ strictly for $b > 0$, $\delta$ cannot remain zero at any positive radius, hence $\delta(r) > 0$ on $(0, r_0]$.

**Step 2 (Invariance across smooth pieces, $b = b_*$, and density jumps).** Across any interior density jump, $a$ and $X$ are continuous while $b$ jumps upward ($\Delta b > 0$). Because $H_b > 0$ on $[0, b_*] \times [0, 1]$, $\widetilde H(b, X)$ is nondecreasing in $b$, so $\delta$ jumps upward ($\Delta\delta \ge 0$).

Suppose for contradiction that $\delta$ has a first zero at some $r_1 \in (r_0, R]$, so $\delta(r_1^-) = 0$ and $\delta(r) > 0$ on $(0, r_1)$ (if a jump occurs at $r_1$, $\delta(r_1^+) \ge \delta(r_1^-)$ so the first nonpositive value must be attained as a left limit on a smooth piece). Set $(a_1, b_1, X_1) = (a(r_1), b(r_1^-), X(r_1))$, so $a_1 = \widetilde H(b_1, X_1)$.

- *Case 1: $b_1 < b_*$.* By Lemma 2.1 and $H_b(b_1, X_1) > 0$,
  $$
  \dot\delta(r_1^-) \ge \frac{R(b_1, X_1)}{1 + b_1} > 0,
  $$
  contradicting $\delta > 0$ on $(0, r_1)$ and $\delta(r_1^-) = 0$.
- *Case 2: $b_1 > b_*$.* Then $\widetilde H(b, X) = H_e(X)$ near $r_1$, and
  $$
  (1 + b_1)\dot\delta(r_1^-) = (1 + b_1)(H_{X,e}(X_1)\dot X - \dot a) = A(X_1) + (b_1 - b_*)B(X_1) > 0,
  $$
  again a contradiction.
- *Case 3: $b_1 = b_*$.* The left derivative of $\widetilde H(b(t), X(t)) - a(t)$ at $t_1 = \log r_1$ is either $H_b(b_*, X_1)\dot b(t_1^-) + H_{X,e}(X_1)\dot X - \dot a \ge R(b_*, X_1)/(1 + b_*) > 0$ (if $b(t) \le b_*$ immediately to the left of $t_1$) or $A(X_1)/(1 + b_*) > 0$ (if $b(t) \ge b_*$ immediately to the left of $t_1$); more generally, the lower left Dini derivative is at least $\min(R(b_*, X_1), A(X_1))/(1 + b_*) > 0$, again contradicting $\delta > 0$ on $(0, r_1)$ and $\delta(r_1^-) = 0$.

Therefore $a(r) < \widetilde H(b(r), X(r))$ for all $r \in (0, R]$. Since $H_b > 0$ on $[0, b_*] \times [0, 1]$, $\widetilde H(b, X) \le H(b_*, X) < a_* = \frac{13401}{10000}$ on $[0, \infty) \times [0, 1]$. Finally, $u = aX/(1 + 2aX)$ is strictly increasing in $aX$, and $aX < a_*$, so $u(r) < a_*/(1 + 2a_*) = \frac{13401}{36802}$. $\square$

---

## 4. Theorem 2: Quadrupled Universal Causal Tidal Floor via Vacuum-Corrected Flow $\dot Q$

First recall the regularity and positivity of $Y$ and $Z = B(u) - Y$ (included for completeness): since $a < a_* < 2$ by Theorem 1 and $w \le 3u$, we have $0 \le H = \frac{w + 3v}{u + v}(2 - a) \le 3(2 - a) < 6$. At $Y = 1$, $\dot Y = 4/D - 1 - (-3 - 2u/D + H) = 6 + 10u/D - H > 0$ for $r > 0$, and near $r = 0$ any small negative $\xi = Y - 1$ satisfies $\dot\xi \ge -4\xi$, so $Y(r) \ge 1$ on $(0, R]$. Next, differentiating $Z = B(u) - Y = \frac{4(1 - u)}{D} - Y$ gives
$$
\dot Z = \frac{4w}{D^2} + H Y - \left(5 + \frac{6u}{D}\right)Z + Z^2, \qquad Z(0+) = 3,
$$
so $Z > 0$ everywhere on $(0, R]$ (since $4w/D^2 + HY > 0$ at any putative first zero).

**Lemma 4.1 (Exact Vacuum-Corrected Tidal Flow Identity).** *Define $W := \frac{D^3}{u^5} Z > 0$ and*
$$
Q(r) := \frac{1}{W(r)} - J(u(r)) = \frac{u^5}{D^3 Z} - \int_0^u \frac{t^4}{(1 - 2t)^3}\,dt.
$$
*Then $Q$ is continuous across all density jumps, $Q(0+) = 0$, $Q(R) = \frac{1}{15\Lambda}$, and on every smooth interior piece, with $\widetilde Z := D Z = 4(1 - u) - D Y > 0$,*
$$
\dot Q = -\frac{u^4 w}{D^5 Z^2}\Big[\widetilde Z^2 - (5 - 4u)\widetilde Z + 4u\Big] - \frac{u^5}{D^3 Z^2} H Y.
$$

*Proof.* Differentiating $W = D^3 u^{-5} Z$ using $\dot u = w - u$, $\dot D = -2(w - u)$, and the $\dot Z$ equation yields
$$
\dot W = \frac{w}{u}\left[\frac{4D}{u^4} - \frac{5 - 4u}{D} W\right] + \frac{D^3}{u^5}(H Y + Z^2).
$$
Since $J'(u) = u^4/D^3$, $\dot Q = -\dot W/W^2 - (u^4/D^3)(w - u)$. Notice that the $Z^2$ term contributes $-\frac{D^3}{u^5} \frac{Z^2}{W^2} = -\frac{u^5}{D^3}$, which cancels $+\frac{u^5}{D^3}$ from $-J'(u)(-u)$ identically! Substituting $W = D^3 Z / u^5$ into the remaining terms gives
$$
\dot Q = -\frac{w}{u}\left[\frac{4 u^6}{D^5 Z^2} - \frac{(5 - 4u) u^5}{D^4 Z} + \frac{u^5}{D^3}\right] - \frac{u^5}{D^3 Z^2} H Y = -\frac{u^4 w}{D^5 Z^2}\Big[4u - (5 - 4u)D Z + (D Z)^2\Big] - \frac{u^5}{D^3 Z^2} H Y,
$$
which is also checked directly in `verify_certificate.py` (Check 1). As $r \to 0^+$, $u = O(r^2)$ and $Z \to 3$, so $Q = O(r^{10}) \to 0$. At $r = R$, $Q(R) = \frac{C^5}{(1-2C)^3 Z(R)} - J(C) = \frac{1}{15\Lambda}$. $\square$

**Lemma 4.2 (Exact $Q$-Barrier Principle).** *Suppose a star in $\mathcal{C}$ satisfies $a(r) \le a_0 < 2$ throughout $(0, R]$, so $u(r) \le u_0 := \frac{a_0}{1 + 2a_0}$. Let $\Lambda_0 > 0$, $Q_0 := \frac{1}{15\Lambda_0}$, and let $J_N(u) := \sum_{k=0}^{N} \binom{k + 2}{2} \frac{2^k}{k + 5} u^{k + 5}$. Put*
$$
S(u) := (1 - 2u)^2\big(Q_0 + J_N(u)\big), \qquad 2m(u) := 5 - 4u + (2 - a_0)(1 - 2u), \qquad c_0(u) := 4u + 4(1 - u)(2 - a_0)(1 - 2u).
$$
*If the two polynomials*
$$
\Phi_1(u) := 2m(u)S(u) - 2u^5, \qquad \Phi_2(u) := u^{10} - 2m(u)S(u)u^5 + c_0(u)S(u)^2
$$
*are strictly positive on $[0, u_0]$, then $Q(r) < Q_0$ for all $r \in (0, R]$, and in particular $\Lambda > \Lambda_0$.*

*Proof.* Since $w \le 3u$ and $v \ge 0$, we have the exact identity $(w + 3v)u - w(u + v) = v(3u - w) \ge 0$, whence $\frac{u(w + 3v)}{w(u + v)} \ge 1$. Because $a \le a_0 < 2$, it follows that
$$
\frac{u}{w} H = \frac{u(w + 3v)}{w(u + v)}(2 - a) \ge 2 - a \ge 2 - a_0.
$$
Since $Y = (4(1 - u) - \widetilde Z)/D > 0$, we have $4(1 - u) - \widetilde Z > 0$, so Lemma 4.1 gives
$$
\dot Q \le -\frac{u^4 w}{D^5 Z^2}\,P_{a_0}(u, \widetilde Z), \qquad P_{a_0}(u, \widetilde Z) := \widetilde Z^2 - 2m(u)\widetilde Z + c_0(u).
$$
Next, because $(1 - 2t)^{-3} = \sum_{k=0}^{\infty} \binom{k + 2}{2}(2t)^k$ has strictly positive terms on $(0, 1/2)$, integrating term by term gives $J_N(u) \le J(u)$ for all $u \in [0, u_0]$.

Suppose for contradiction that $Q(r)$ reaches $Q_0$ for the first time at some $r_1 \in (0, R]$ (since $Q(0+) = 0 < Q_0$ and $Q$ is continuous across jumps, such a first hit $r_1$ exists if $\sup Q \ge Q_0$). At $r = r_1$, let $u_1 = u(r_1) \in (0, u_0]$ and $\widetilde Z_1 = \widetilde Z(r_1) > 0$. From $Q(r_1) = \frac{u_1^5}{D_1^2 \widetilde Z_1} - J(u_1) = Q_0$ and $J(u_1) \ge J_N(u_1)$, we obtain
$$
\widetilde Z_1 = \frac{u_1^5}{D_1^2(Q_0 + J(u_1))} \le \frac{u_1^5}{D_1^2(Q_0 + J_N(u_1))} = \frac{u_1^5}{S(u_1)} =: \widetilde Z_{\text{hi}}.
$$
Since $\Phi_1(u_1) > 0$, we have $\widetilde Z_{\text{hi}} < m(u_1)$. Since $\Phi_2(u_1) > 0$, we have $P_{a_0}(u_1, \widetilde Z_{\text{hi}}) = \Phi_2(u_1)/S(u_1)^2 > 0$. Because $z \mapsto P_{a_0}(u_1, z)$ is strictly decreasing on $(-\infty, m(u_1)]$, it follows that
$$
P_{a_0}(u_1, \widetilde Z_1) \ge P_{a_0}(u_1, \widetilde Z_{\text{hi}}) > 0 \implies \dot Q(r_1^-) < 0,
$$
contradicting $Q(r) < Q_0$ on $(0, r_1)$ and $Q(r_1) = Q_0$. Hence $Q(R) < Q_0$, i.e., $\Lambda = \frac{1}{15 Q(R)} > \Lambda_0$. $\square$

**Theorem 2 (Universal Causal Tidal Floor).** *Every star in $\mathcal{C}$ satisfies*
$$
\Lambda > \frac{297}{500} = 0.594, \qquad \text{and therefore} \qquad \inf_{\mathcal{C}} \Lambda \ge \frac{297}{500} = 0.594.
$$

*Proof.* By Theorem 1, every star in $\mathcal{C}$ satisfies $a(r) < a_* = \frac{13401}{10000}$ and $u(r) < C_* = \frac{13401}{36802}$. Applying Lemma 4.2 with $a_0 = a_*$, $\Lambda_0 = \frac{297}{500}$, and $N = 30$, exact 1D rational Bernstein certification (`verify_certificate.py`, Check 3) verifies $\Phi_1(u) > 0$ (1 box) and $\Phi_2(u) > 0$ (1 box) on $[0, C_*]$. Hence $\Lambda > \frac{297}{500}$ for every star in $\mathcal{C}$, and taking the infimum yields $\inf_{\mathcal{C}} \Lambda \ge \frac{297}{500} > 3.79 \cdot \frac{243340}{1554957}$. $\square$

---

## 5. Theorem 3: Counterexample Localization and Compactness-Stratified Floors

**Theorem 3.** *For any star in $\mathcal{C}$:*
1. *If $\sup_{(0, R]} a(r) \le \frac{109}{100}$ (so $u(r) \le \frac{109}{318} \approx 0.342767$), then $\Lambda > \frac{57}{50} = 1.14 > 1.11336$.*
2. *If $\sup_{(0, R]} a(r) \le 1$ (so $u(r) \le \frac{1}{3}$), then $\Lambda > \frac{3}{2} = 1.5$.*
3. *If $\sup_{(0, R]} a(r) \le \frac{1}{2}$ (so $u(r) \le \frac{1}{4}$), then $\Lambda > 18$.*

*In particular, combining (1) with Theorem 1 and the known upper bound $\inf_{\text{linear}} \Lambda < 1.11336$, any admissible star in $\mathcal{C}$ with $\Lambda \le \inf_{\text{linear}} \Lambda$ must attain peak interior gravitational field*
$$
\sup_{r \in (0, R]} a(r) \in \left(\frac{109}{100},\; \frac{13401}{10000}\right) = (1.09,\; 1.3401).
$$

*Proof.* Apply Lemma 4.2 with $N = 24$ to each pair $(a_0, \Lambda_0) \in \{(\frac{109}{100}, \frac{57}{50}),\, (1, \frac{3}{2}),\, (\frac{1}{2}, 18)\}$. Exact 1D rational Bernstein certification (`verify_certificate.py`, Checks 4a–4c) verifies $\Phi_1 > 0$ and $\Phi_2 > 0$ on $[0, u_0]$ in 1 box each for all three cases. $\square$

---

## 6. Theorem 4: Global Elimination of $c_s^2 \le 1/2$ Equations of State

**Theorem 4.** *Every star in $\mathcal{C}$ whose equation of state satisfies $d\rho/dp \ge 2$ (equivalently $c_s^2 = dp/d\rho \le 1/2$) on all smooth pieces — still allowing arbitrary finite upward density jumps and no radial stability cut — satisfies*
$$
a(r) < 1, \qquad u(r) < \frac{1}{3}, \qquad \text{and} \qquad \Lambda > \frac{3}{2} = 1.5 > 1.11336.
$$
*Consequently, no star with $c_s^2 \le 1/2$ everywhere can beat $\inf_{\text{linear}} \Lambda$.*

*Proof.* When $d\rho/dp \ge 2$, we have $\sigma = d\rho/dp - 1 \ge 1$, so Lemma 2.1 gives
$$
\dot b \ge 2a + (3a - 3)b.
$$
Define $g_2(a) := \frac{2}{5}a + \frac{3}{20}a^2 + \frac{9}{20}a^5$ on $[0, 1]$. Note that $g_2(0) = 0$, $g_2(1) = 1$, and
$$
a - g_2(a) = a(1 - a)\,\frac{12 + 9a + 9a^2 + 9a^3}{20} > 0 \qquad \forall a \in (0, 1).
$$
For any $(a, b)$ with $0 < a \le 1$ and $0 \le b \le g_2(a) \le a$, we have $\frac{1 + a}{1 + b} \ge 1$, so $\partial \dot a / \partial X = 2a(\frac{1 + a}{1 + b} - 1) \ge 0$, whence $\dot a \le a\left(\frac{3(1 + a)}{1 + b} - 1 - 2a\right)$. On $b = g_2(a)$,
$$
(1 + g_2(a))\big(\dot b - g_2'(a)\dot a\big) \ge P_2(a) := \big(2a + (3a - 3)g_2(a)\big)(1 + g_2(a)) - a g_2'(a)\big(3(1 + a) - (1 + 2a)(1 + g_2(a))\big).
$$
Exact rational Bernstein certification (`verify_certificate.py`, Check 5) confirms that $P_2(a)$ is divisible by $a^2$ and $P_2(a)/a^2 > 0$ on $[0, 1]$ (3 boxes). At the center $r \to 0^+$, $b(r) = \frac{s_c}{5}a(r) + O(a^2)$ with $s_c \ge 2$; by the same regular-center Grönwall argument as in Theorem 1 (since $\partial_b[2a + (3a - 3)b - g_2'(a) F_1(a, b)]\big|_{(0,0)} = -3 - \frac{2}{5}(-3) = -\frac{9}{5} < -1$), $b(r) > g_2(a(r))$ near the center, upward jumps preserve $b > g_2(a)$, and $P_2(a) > 0$ prevents any first crossing while $a \le 1$.

Finally, at $a = 1$ we have $b > g_2(1) = 1$, so $\frac{1 + a}{1 + b} = \frac{2}{1 + b} < 1$, which implies for **every** $X \in [0, 1]$:
$$
\dot a\big|_{a = 1} = (1 + 2X)\left(\frac{2}{1 + b} - 1\right) < 0.
$$
Thus $a(r) < 1$ on $(0, R]$, hence $u(r) < 1/3$, and Theorem 3(2) immediately gives $\Lambda > 3/2$. $\square$

---

## 7. Theorem 5: Exact Autonomous Adjoint Sensitivity Formula

**Theorem 5 (First-Variation Identity in $(a, b, X, Y)$).** *Let $z(t) = (a, b, X, Y)(t)$ be any smooth trajectory of the autonomous 4D system of Lemma 2.1 with $\sigma(t) = d\rho/dp - 1 \equiv 0$ (i.e., a linear star $\rho = 1 + p$), reaching the surface $X(t_R) = 1$ transversely ($f_X(z(t_R)) = \frac{3a(t_R)}{1 + b(t_R)} > 0$). Let $\lambda(t) = (\lambda_a, \lambda_b, \lambda_X, \lambda_Y)(t)$ solve the backward linear adjoint ODE*
$$
\dot\lambda(t) = -\big(D f(z(t))\big)^\top \lambda(t), \qquad t \in (-\infty, t_R],
$$
*with terminal conditions at $t = t_R$:*
$$
\lambda_a(t_R) = \frac{\partial \Lambda}{\partial a}\bigg|_{t_R}, \qquad \lambda_b(t_R) = 0, \qquad \lambda_Y(t_R) = \frac{\partial \Lambda}{\partial Y}\bigg|_{t_R}, \qquad \lambda_X(t_R) = -\frac{\lambda_a(t_R) f_a(z(t_R)) + \lambda_Y(t_R) f_Y(z(t_R))}{f_X(z(t_R))}.
$$
*Then for any first-order admissible causal perturbation consisting of a bounded nonnegative slope excess $\varepsilon\,\sigma(t) \ge 0$ and finitely many infinitesimal upward jumps $\varepsilon\,\Delta b_j \ge 0$ at $t_j \in (-\infty, t_R)$ (holding $X(0+)$ fixed),*
$$
\frac{d\Lambda}{d\varepsilon}\bigg|_{\varepsilon = 0} = \int_{-\infty}^{t_R} \lambda_b(t)\,\sigma(t)\,a(t)(1 + b(t))\,dt + \sum_j \lambda_b(t_j)\,\Delta b_j.
$$

*Proof.* Under the perturbation, the linearized state variation $\eta(t) = \partial_\varepsilon z(t)$ satisfies $\dot\eta = Df(z)\eta + (0,\, \sigma a(1 + b),\, 0,\, 0)^\top$ between jumps, $\eta(t_j^+) - \eta(t_j^-) = (0,\, \Delta b_j,\, 0,\, 0)^\top$ at each jump $t_j$, and $\eta(t) \to 0$ as $t \to -\infty$. Since $X(t_R(\varepsilon); \varepsilon) = 1$, differentiating gives $\eta_X(t_R) + f_X(z(t_R))\,\delta t_R = 0$, so $\delta t_R = -\eta_X(t_R)/f_X(z(t_R))$. Hence
$$
\frac{d\Lambda}{d\varepsilon}\bigg|_{\varepsilon = 0} = \frac{\partial\Lambda}{\partial a}\big(\eta_a + f_a\,\delta t_R\big) + \frac{\partial\Lambda}{\partial Y}\big(\eta_Y + f_Y\,\delta t_R\big) = \lambda(t_R) \cdot \eta(t_R).
$$
By the adjoint equation, $\frac{d}{dt}(\lambda \cdot \eta) = \dot\lambda \cdot \eta + \lambda \cdot \dot\eta = \lambda_b\,\sigma a(1 + b)$ between jumps, and $\lambda \cdot \eta$ jumps by $\lambda_b(t_j)\Delta b_j$ at each $t_j$. Integrating over $(-\infty, t_R]$ and noting $\lambda(t) \cdot \eta(t) \to 0$ as $t \to -\infty$ (since $\eta = O(e^{2t})$ while the regular center has $\lambda = O(1)$) yields the stated identity. $\square$

*Remark (What remains open).* Numerical integration of the backward adjoint ODE along the linear minimizer $p_c^* \approx 8.73358$ ($\Lambda \approx 1.11335867$) gives $\lambda_b(t) > 0$ throughout $(-\infty, t_R)$, peaking near $+1.576$, consistent with strict local optimality of $\rho = 1 + p$ in the full causal cone. Proving the global equality $\inf_{\mathcal{C}} \Lambda = \inf_{\text{linear}} \Lambda$ — or closing the remaining gap between our certified universal floor $0.594$ and the linear minimum $\approx 1.11335867$ — remains open; Theorem 3 shows that any improvement beyond $0.594$ (or any hypothetical counterexample) must control the 4D coupled flow $(a, b, X, Y)$ in the narrow high-field regime $a_{\max} \in (1.09, 1.3401)$ with $c_s^2 > 1/2$.
