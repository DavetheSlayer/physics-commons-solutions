# Partial Results on PC-91249: Global Soft-Floor Lower Bound, Complex-Sector Soft-End Local Log-Convexity, and Pure-Python Certified Rigid-End Convexity

## 0. Setup, Notation, and Summary of Results

For each compliance parameter $\mu \ge 0$, define $f(u) = \frac{u}{(1+u)^3}$ on $u \ge 0$ and consider the autonomous ODE system
$$
u' = p - \mu f(u), \qquad p' = q, \qquad q' = f(u).
\tag{1}
$$
Let $\lambda = \lambda(\mu) > 0$ be the unique positive root of $\lambda^3 + \mu \lambda^2 = 1$. On the unique positive outgoing branch of the one-dimensional unstable manifold of $(0,0,0)$, normalized by
$$
(u, p, q) \sim e^{\lambda x}(1, \lambda^{-2}, \lambda^{-1}) \qquad (x \to -\infty),
\tag{2}
$$
the quantities $u(x), p(x), q(x)$ and $d(x) := u'(x) = p(x) - \mu f(u(x))$ are strictly positive and strictly increasing for all $x \in \mathbb{R}$, and the terminal curvature
$$
G(\mu) := \lim_{x \to +\infty} q(x) \in (0, \infty)
$$
exists and is real analytic on $[0, \infty)$ (see the proposer's analysis [1, Sec. 3] and the self-contained construction in Sections 2 and 3 below). Set
$$
g(t) := \log G(e^t) \quad (t \in \mathbb{R}), \qquad
F := f(1/2) = \frac{4}{27}, \qquad
b_* := \frac{|a_1|}{9^{1/3}},
$$
where $a_1 \approx -2.33810741$ is the largest negative zero of the Airy function $\operatorname{Ai}$. The global conjecture of PC-91249 asks whether $G(\mu)^2 < G(\mu/r)G(r\mu)$ for every $\mu > 0$ and $r > 1$, equivalently whether $g$ is strictly convex on $\mathbb{R}$. By real analyticity of $g$ and its distinct asymptotic slopes $0$ ($t \to -\infty$) and $1/2$ ($t \to +\infty$), strict convexity is equivalent to $g''(t) \ge 0$ for all $t \in \mathbb{R}$. Writing $\Phi(\mu) := G(\mu)G'(\mu) + \mu\big(G(\mu)G''(\mu) - G'(\mu)^2\big)$, we have the exact identity
$$
g''(\log \mu) = \frac{\mu}{G(\mu)^2}\,\Phi(\mu), \qquad g'(\log \mu) = \frac{\mu G'(\mu)}{G(\mu)}.
\tag{3}
$$

We prove three main theorems, which show soft-end local log-convexity, including arbitrarily close triples (Corollary 2.2), establish the universal global soft-floor inequality, and certify continuous strict log-convexity on an explicit rigid-end interval $(0, 1/16]$ using standalone zero-float pure-Python exact arithmetic:

- **Theorem 1 (Universal Global Soft-Floor and Rigid-End Analytic Lower Bounds).** For every $\mu > 0$,
  $$
  G(\mu) > \frac{4}{27}\sqrt{\mu} \qquad \text{and} \qquad G(\mu) > \frac{\sqrt{1 + \frac{64}{729}\mu^3} - 1}{2\mu}.
  $$
  In particular, the reduced film thickness $Y = 1/(\mu G) = \sqrt{S B_\infty}$ strictly exceeds the soft-limit leading power law $\sqrt{F S}$ at every reduced speed $S > 0$. At $\mu = 0$, $G(0) > \big(\frac{\pi}{8\sqrt{2}}\big)^{2/3} > \frac{21}{50}$.
- **Theorem 2 (Complex-Sector Holomorphy and All-Order Soft-End Derivative Asymptotics).** For every $\alpha \in (0, \pi/12)$, there exists $r_0 = r_0(\alpha) > 0$ such that $B_\infty(\varepsilon) := \varepsilon G(\varepsilon^{-2})$ extends holomorphically to the sector $S(\alpha, r_0) = \{\varepsilon \in \mathbb{C} : 0 < |\varepsilon| \le r_0,\ |\arg \varepsilon| \le \alpha\}$ and satisfies
  $$
  B_\infty(\varepsilon) = F + b_* \varepsilon^2 + o(|\varepsilon|^2) \qquad (\varepsilon \to 0,\ \varepsilon \in S(\alpha, r_0))
  $$
  uniformly on $S(\alpha, r_0)$. By Cauchy's integral formula, for every integer $k \ge 1$,
  $$
  \frac{d^k}{d\mu^k}\Big(\frac{G(\mu)}{\sqrt{\mu}}\Big) = (-1)^k k!\,\frac{b_*}{\mu^{k+1}} + o(\mu^{-k-1}) \qquad (\mu \to +\infty),
  $$
  whence $g'(t) = \frac{1}{2} - \frac{b_*}{F}e^{-t} + o(e^{-t})$ and $g''(t) = \frac{b_*}{F}e^{-t} + o(e^{-t})$ as $t \to +\infty$. Consequently, there exists $\mu_\infty < \infty$ such that $g''(t) > 0$ and $0 < g'(t) < \frac{1}{2}$ for all $\mu = e^t \ge \mu_\infty$.
- **Corollary 2.2 (Soft-End Geometric Midpoint Inequality).** For every $\mu \ge \mu_\infty$ and $r > 1$ with $\mu/r \ge \mu_\infty$, $G(\mu)^2 < G(\mu/r)G(r\mu)$. Moreover, there exists a finite $\mu_* \ge \mu_\infty$ such that the same inequality holds for every $\mu \ge \mu_*$ and every $r > 1$. Neither threshold is given numerically.
- **Theorem 3 (Pure-Python Certified Continuous Rigid-End Strict Log-Convexity on $(0, 1/16]$ and Pointwise Crossover Curvature).** Using standalone exact fixed-scale integer interval arithmetic (zero floats, zero external dependencies, `verify_certificate.py`):
  1. $g''(t) > 0$ and $0 < g'(t) < \frac{1}{2}$ hold **continuously for every** $\mu = e^t \in (0, 1/16]$, certified over 6 contiguous interval boxes covering $[0, 1/16]$;
  2. At $\mu = 0$, $G(0) \in [0.643001, 0.643088]$, $G'(0) \in [0.024860, 0.025013] > 0$, $G''(0) \in [-0.005294, -0.004870] < 0$ (certifying strict concavity of $G$ at the rigid end), and $\Phi(0) \in [0.015985, 0.016086] > 0$;
  3. At $\mu = 1/8$ and $\mu = 1/4$, local strict log-convexity is certified pointwise: $g''(\log(1/8)) \in [0.004541, 0.004601] > 0$ (with $G''(1/8) \in [-0.005119, -0.004234] < 0$) and $g''(\log(1/4)) \in [0.007434, 0.009878] > 0$.

**Exact scope of what remains open.** Theorems 2 and 3 together establish $g''(t) > 0$ on $(0, 1/16] \cup [\mu_\infty, \infty)$. To prove the full global conjecture of PC-91249, it would suffice to prove $g''(t) \ge 0$ for $\mu = e^t$ in the compact intermediate interval $[1/16, \mu_\infty]$.

---

## 1. Proof of Theorem 1 (Global Soft-Floor and Rigid-End Lower Bounds)

Parametrizing the positive outgoing branch by $u \in (0, \infty)$ (valid since $u'(x) = p - \mu f(u) > 0$), system (1) becomes
$$
p_u = \frac{q}{p - \mu f(u)}, \qquad q_u = \frac{f(u)}{p - \mu f(u)}, \qquad \lim_{u \to 0^+}(p(u), q(u)) = (0, 0).
\tag{4}
$$
Multiplying the first equation by $p(p - \mu f(u))$ and using $q_u = f(u)/(p - \mu f(u))$ yields $p p_u = q + \mu q q_u$. Integrating from $0$ to $u$ gives the exact first integral
$$
p(u)^2 = \mu q(u)^2 + 2\int_0^u q(v)\,dv \qquad (u \ge 0).
\tag{5}
$$

### Proof of Part (b) (Algebraic and Rigid-End Lower Bounds)

At $u = 1/2$, positivity of $u'$ gives $p(1/2) > \mu f(1/2) = \frac{4}{27}\mu$. Since $q$ is strictly increasing on $[0, 1/2]$, $\int_0^{1/2} q(v)\,dv \le \frac{1}{2}q(1/2)$. Substituting into (5) yields
$$
\mu q(1/2)^2 + q(1/2) \ge p(1/2)^2 > \frac{16}{729}\mu^2.
$$
Solving this quadratic inequality for $q(1/2) > 0$ and using $G(\mu) > q(1/2)$ gives
$$
G(\mu) > q(1/2) > \frac{\sqrt{1 + \frac{64}{729}\mu^3} - 1}{2\mu} \qquad (\forall \mu > 0).
$$
For $\mu = 0$, $p(u)^2 = 2\int_0^u q(v)\,dv < 2 G(0) u$ for all $u > 0$, so $p(u) < \sqrt{2 G(0) u}$. Integrating $q_u = f(u)/p(u)$ over $(0, \infty)$ gives
$$
G(0) > \frac{1}{\sqrt{2 G(0)}}\int_0^\infty \frac{u^{1/2}}{(1+u)^3}\,du = \frac{1}{\sqrt{2 G(0)}} B\Big(\frac{3}{2}, \frac{3}{2}\Big) = \frac{\pi}{8\sqrt{2 G(0)}},
$$
where $B(3/2, 3/2) = \Gamma(3/2)^2/\Gamma(3) = (\pi/4)/2 = \pi/8$. Hence $G(0) > (\frac{\pi}{8\sqrt{2}})^{2/3}$. Using $\pi > \frac{314}{100}$, we have $\frac{\pi^2}{128} > \frac{314^2}{128 \cdot 10^4} > (\frac{21}{50})^3$ (verified in `verify_certificate.py`, Section A4), so $G(0) > \frac{21}{50}$.

### Proof of Part (a) (Universal Soft-Floor Inequality $G(\mu) > \frac{4}{27}\sqrt{\mu}$)

Fix any $\mu > 0$ and introduce the soft-scaled variables
$$
\varepsilon := \mu^{-1/2}, \qquad \eta := \varepsilon^3 = \mu^{-3/2}, \qquad P(u) := \frac{p(u)}{\mu}, \qquad B(u) := \frac{q(u)}{\sqrt{\mu}}, \qquad B_\infty := \frac{G(\mu)}{\sqrt{\mu}}.
$$
Then (4)-(5) become
$$
P_u = \frac{\eta B}{P - f(u)}, \qquad B_u = \frac{\eta f(u)}{P - f(u)}, \qquad P(u)^2 - B(u)^2 = 2\eta\int_0^u B(v)\,dv.
\tag{6}
$$
We also record the exact rational factorization
$$
F - f(u) = \frac{4}{27} - \frac{u}{(1+u)^3} = \frac{4u^3 + 12u^2 - 15u + 4}{27(1+u)^3} = \frac{(2u - 1)^2(u + 4)}{27(1+u)^3}.
\tag{7}
$$
Suppose for contradiction that $B_\infty \le F$. Since $B(u)$ is strictly increasing with limit $B_\infty$, we have $0 < B(u) < F$ for all $u > 0$. By (6),
$$
P(u)^2 = B(u)^2 + 2\eta\int_0^u B(v)\,dv < F^2 + 2\eta F u \qquad (\forall u > 0),
\tag{8}
$$
and since $(F + \eta u)^2 = F^2 + 2\eta F u + \eta^2 u^2 > F^2 + 2\eta F u$, it follows that
$$
P(u) < F + \eta u \qquad (\forall u > 0).
\tag{9}
$$
We split into two exhaustive cases.

**Case 1: $\eta \le F = \frac{4}{27}$.**
At $u = 1/2$, $P(1/2) > f(1/2) = F$, so (6) and $B < F$ give
$$
B(1/2)^2 = P(1/2)^2 - 2\eta\int_0^{1/2} B(v)\,dv > F^2 - 2\eta \cdot \frac{1}{2} F = F(F - \eta) \ge 0.
$$
Since $0 < B(1/2) < F$, we obtain
$$
F - B(1/2) = \frac{F^2 - B(1/2)^2}{F + B(1/2)} < \frac{\eta F}{F} = \eta.
\tag{10}
$$
On the other hand, for every $u \ge 1/2$, (9) and $\eta \le F$ give $P(u) - f(u) < (F - f(u)) + \eta u \le F(1+u) - f(u)$. Integrating $B_u$ over $[1/2, \infty)$ yields
$$
B_\infty - B(1/2) = \eta\int_{1/2}^\infty \frac{f(u)}{P(u) - f(u)}\,du > \eta\int_{1/2}^\infty \frac{f(u)}{F(1+u) - f(u)}\,du = \eta\,I_A,
$$
where
$$
I_A := \int_{1/2}^\infty h(u)\,du, \qquad h(u) := \frac{27u}{4(1+u)^4 - 27u}.
$$
Let $D(u) := 4(1+u)^4 - 27u$. At $u = 1/2$, $D(1/2) = \frac{27}{4} > 0$, and $D'(u) = 16(1+u)^3 - 27 \ge 16(27/8) - 27 = 27 > 0$ on $[1/2, \infty)$, so $D(u) > 0$. Moreover,
$$
h'(u) = \frac{27 D(u) - 27u D'(u)}{D(u)^2} = \frac{108(1+u)^3(1 - 3u)}{D(u)^2} < 0 \qquad (\forall u \ge 1/2),
$$
so $h$ is strictly positive and strictly decreasing on $[1/2, \infty)$. Consequently, for any partition $1/2 = u_0 < u_1 < \cdots < u_m$, the right-endpoint Riemann sum $\sum_{k=1}^m h(u_k)(u_k - u_{k-1})$ is a strict lower bound for $I_A$. Taking uniform step $1/8$ on $[1/2, 4]$ ($m = 28$ subintervals), exact rational arithmetic (`verify_certificate.py`, Section A2) certifies $I_A > 1.0830 > 1$. Combining with (10) yields $B_\infty > B(1/2) + \eta > F$, contradicting $B_\infty \le F$.

**Case 2: $\eta > F = \frac{4}{27}$.**
Using $0 < P(u) - f(u) < P(u) < \sqrt{F^2 + 2\eta F u}$ from (8), together with $\eta/F > 1$ and $F/\eta < 1$, we obtain
$$
B_\infty = \eta\int_0^\infty \frac{f(u)}{P(u) - f(u)}\,du
> \eta\int_0^\infty \frac{f(u)}{\sqrt{F^2 + 2\eta F u}}\,du
= \sqrt{\frac{\eta}{F}}\int_0^\infty \frac{f(u)}{\sqrt{F/\eta + 2u}}\,du
> \int_0^\infty \frac{f(u)}{\sqrt{1 + 2u}}\,du =: I_B.
$$
Substituting $w = \sqrt{1 + 2u}$ ($u = (w^2 - 1)/2$, $du = w\,dw$, $1 + u = (w^2 + 1)/2$) evaluates $I_B$ in closed form:
$$
I_B = 4\int_1^\infty \frac{w^2 - 1}{(w^2 + 1)^3}\,dw
= 4\left(\int_1^\infty \frac{dw}{(w^2+1)^2} - 2\int_1^\infty \frac{dw}{(w^2+1)^3}\right)
= 4\left[\Big(\frac{\pi}{8} - \frac{1}{4}\Big) - 2\Big(\frac{3\pi}{32} - \frac{1}{4}\Big)\right]
= 1 - \frac{\pi}{4}.
$$
Since $\pi < \frac{22}{7}$, we have $I_B = 1 - \frac{\pi}{4} > 1 - \frac{22}{28} = \frac{3}{14} > \frac{4}{27} = F$ (since $81 > 56$, verified in `verify_certificate.py`, Section A3). Thus $B_\infty > F$, again contradicting $B_\infty \le F$. This completes the proof of Theorem 1. $\square$

---

## 2. Proof of Theorem 2 (Complex-Sector Holomorphy and Soft-End Derivative Asymptotics)

Fix any angle $\alpha \in (0, \pi/12)$. Throughout this section, $\varepsilon \in S(\alpha, r_0) := \{0 < |\varepsilon| \le r_0,\ |\arg \varepsilon| \le \alpha\}$ and $\eta := \varepsilon^3$ satisfies $|\arg \eta| \le 3\alpha < \pi/4$, so $\Re(1/\eta) \ge \frac{\cos(3\alpha)}{|\eta|} > \frac{1}{\sqrt{2}|\eta|} > 0$. We analytically continue the soft-scaled system (6) along four explicit stages in the complex plane, obtaining a uniform $o(|\varepsilon|^2)$ expansion of $B_\infty(\varepsilon) - F - b_*\varepsilon^2$ on $S(\alpha, r_0)$.

### Stage 2.1: Holomorphic Local Unstable Manifold Near $u = 0$

In $(w, v)$ coordinates where $w(u) := \frac{P(u) - f(u)}{\eta u}$ and $v(u) := \frac{B(u)}{u}$, system (6) takes the form
$$
u w_u + w = \frac{v/w - f'(u)}{\eta}, \qquad u v_u + v = \frac{(1+u)^{-3}}{w},
\tag{11}
$$
with initial value $(w(0), v(0)) = (\gamma(\eta), 1/\gamma(\eta))$, where $\gamma(\eta)$ is the unique root of $\eta \gamma^3 + \gamma^2 = 1$ near $1$. For $|\eta| \le 1/8$, Rouché's theorem on $|\gamma - 1| = 1/4$ (comparing $\gamma^2 - 1$ with $\eta \gamma^3$) yields a unique holomorphic root $\gamma(\eta) = 1 - \frac{1}{2}\eta + O(|\eta|^2)$ with $|\gamma - 1| < 1/4$.

Substituting power series $w(u) = \sum_{n=0}^\infty w_n u^n$, $v(u) = \sum_{n=0}^\infty v_n u^n$ into (11) gives, for each $n \ge 1$, a linear system for $(w_n, v_n)$ with determinant
$$
D_n(\eta) = (n+1)^2 + \frac{n+2}{\eta \gamma^3}.
$$
Since $|\arg(\eta \gamma^3)| < \pi/4 + O(|\eta|) < \pi/2$, we have $\Re(1/(\eta \gamma^3)) > 0$, hence $D_n(\eta) \ne 0$ for all $n \ge 1$. Standard Cauchy majorants (identical in structure to Section 3.1 below) show that the series converge on a disk $|u| \le \rho(\eta)$ and define holomorphic functions $(w(u;\varepsilon), v(u;\varepsilon))$ (hence $(P(u;\varepsilon), B(u;\varepsilon))$) agreeing with the real positive outgoing branch on $\varepsilon \in (0, r_0]$. Moreover, the exact first integral (6) persists by analytic continuation:
$$
P(u;\varepsilon)^2 - B(u;\varepsilon)^2 = 2\eta\int_0^u B(t;\varepsilon)\,dt.
\tag{12}
$$

### Stage 2.2: Incoming Slow Manifold on Real $u \in (0, u_c - \delta]$

Fix a small real $\delta \in (0, 1/8)$ (independent of $\varepsilon$, e.g. $\delta = 1/10$). Define the exact slow manifold on $[0, u_c - \delta]$:
$$
v_*(u) := \frac{f(u)}{u} = (1+u)^{-3}, \qquad w_*(u) := \frac{v_*(u)}{f'(u)} = \frac{1+u}{1-2u}.
$$
Note the exact identity $(u v_*)' = f'(u) = (1+u)^{-3}/w_*(u)$ (verified on 10 nodes in `verify_certificate.py`, Section B2). Setting $e_w := w - w_*$ and $e_v := v - v_*$, subtracting the slow-manifold identities from (11) yields
$$
u e_w' + e_w = \frac{1}{\eta w}\big(e_v - f'(u) e_w\big) - (u w_*' + w_*),
\qquad
u e_v' + e_v = -\frac{(1+u)^{-3}}{w w_*} e_w.
\tag{13}
$$
At $u = 0$, $v_*(0) = w_*(0) = 1$, so $|e_w(0)| = |\gamma - 1| = O(|\eta|)$ and $|e_v(0)| = |1/\gamma - 1| = O(|\eta|)$.

We apply a bootstrap on $[0, u_c - \delta]$: assume $|e_w(u)| \le \frac{1}{4} w_*(u)$ and $|e_v(u)| \le \frac{1}{4} v_*(u)$ on $[0, u_*]$. On $[0, u_c - \delta]$, $v_*(u) \ge (3/2)^{-3} = \frac{8}{27}$, $w_*(u) \in [1, \frac{3/2 - \delta}{2\delta}]$, $f'(u) \ge c_\delta > 0$, and $|u w_*' + w_*| \le M_\delta$. Dividing the first integral (12) by $u^2$ and writing $P/u = v_* + \eta w$ gives
$$
(v_* + \eta w)^2 - v^2 = \frac{2\eta}{u^2}\int_0^u t\,v(t)\,dt.
$$
Since $|v_* + v| \ge \frac{7}{4} v_* \ge \frac{14}{27}$ and $|w| \le \frac{5}{4} w_*$, $|v| \le \frac{5}{4} v_*$, this immediately gives
$$
|e_v(u)| = |v(u) - v_*(u)| \le C_{1,\delta}|\eta| \qquad (u \in [0, u_*]).
\tag{14}
$$
Now multiply the $e_w$ equation in (13) by $\overline{e_w}$ and take real parts. Because $|e_w| \le \frac{1}{4} w_*$, we have $|\arg w| \le \arcsin(1/4) < \pi/12$, hence $|\arg(\eta w)| < 3\alpha + \pi/12 < \pi/3$, so $\Re\big(\frac{f'(u)}{\eta w}\big) \ge \frac{c_{2,\delta}}{|\eta|} > 0$. Therefore, wherever $|e_w| > 0$,
$$
u\frac{d}{du}|e_w| + |e_w| \le -\frac{c_{2,\delta}}{|\eta|}|e_w| + \frac{C_{3,\delta}}{|\eta|}|e_v| + M_\delta
\le -\frac{c_{2,\delta}}{|\eta|}|e_w| + (C_{3,\delta} C_{1,\delta} + M_\delta),
$$
where the factor $1/|\eta|$ cancels completely against (14). At any point where $|e_w(u)| = K_\delta |\eta|$ with $K_\delta := \frac{2(C_{3,\delta} C_{1,\delta} + M_\delta)}{c_{2,\delta}} + 2\sup|\frac{\gamma - 1}{\eta}|$, the right-hand side is strictly negative. Thus the ball $|e_w(u)| \le K_\delta |\eta|$ is forward-invariant for all $u \in (0, u_c - \delta]$, closing the bootstrap strictly for all $|\varepsilon| \le r_1(\delta, \alpha)$. In particular, at $u_1 := u_c - \delta$,
$$
P_1 := P(u_1;\varepsilon) = f(u_1) + O_\delta(|\varepsilon|^3), \qquad B_1 := B(u_1;\varepsilon) = f(u_1) + O_\delta(|\varepsilon|^3),
\tag{15}
$$
holomorphically in $\varepsilon \in S(\alpha, r_1)$.

### Stage 2.3: Approach to the Fold Along a Straight $P$-Segment and Airy-Riccati Matching

Fix any $M \ge 4$ (large) and any $A > 0$ (large, chosen after $M$). Let $P_2 := F - A\varepsilon^2$, and parametrize the straight line segment in $\mathbb{C}$ from $P_1$ to $P_2$ by $P(t) = (1-t)P_1 + t P_2$, $t \in [0, 1]$. Using $P$ as independent variable, (6) reads
$$
\frac{du}{dt} = \frac{P'(t)}{\varepsilon^3 B}(P(t) - f(u)), \qquad \frac{dB}{dt} = \frac{P'(t) f(u)}{B},
\tag{16}
$$
where $P'(t) = P_2 - P_1 = (F - f(u_1)) - A\varepsilon^2 + O_\delta(|\varepsilon|^3) > 0$ up to $O_{A,\delta}(|\varepsilon|^2)$. Since $F - P_1 = F - f(u_1) + O(|\varepsilon|^3)$ is positive real up to $O(|\varepsilon|^3)$ and $F - P_2 = A\varepsilon^2$ has argument $2\arg\varepsilon \in [-2\alpha, 2\alpha]$, every convex combination $F - P(t) = (1-t)(F - P_1) + t A\varepsilon^2$ satisfies
$$
|\arg(F - P(t))| \le 2\alpha + O(|\varepsilon|), \qquad |F - P(t)| \ge c_0\big((1-t)\delta^2 + t A|\varepsilon|^2\big).
$$
For $\delta$ sufficiently small, the left branch $u_*(t) = f_-^{-1}(P(t))$ of $f(u) = P(t)$ is holomorphic on this segment and satisfies $u_c - u_*(t) = \sqrt{(F - P(t))/a}\,(1 + O(\delta))$ with $a = \frac{16}{81}$, $|\arg(u_c - u_*(t))| \le \alpha + O(\delta)$, and
$$
f'(u_*(t)) = 2a(u_c - u_*(t))(1 + O(\delta)), \qquad |\arg f'(u_*(t))| \le \alpha + O(\delta).
$$
Writing $e_u(t) := u(t) - u_*(t)$, equation (16) gives
$$
e_u' = -\frac{P'(t) f'(u_*(t))}{\varepsilon^3 B} e_u + \frac{P'(t)}{\varepsilon^3 B} O(|e_u|^2) - u_*'(t).
$$
Because $|\arg(\varepsilon^3)| \le 3\alpha$, $|\arg f'(u_*)| \le \alpha + O(\delta)$, and $\arg(P'/B) = O(|\varepsilon|^2)$, the contraction rate $\lambda_{\rm fast}(t) := -\frac{P'(t) f'(u_*(t))}{\varepsilon^3 B}$ has argument within $4\alpha + O(\delta) < \pi/3 + O(\delta) < \pi/2$ of $-\pi$, so $\Re(\lambda_{\rm fast}(t)) \le -c_1 \frac{|u_c - u_*(t)|}{|\varepsilon|^3}$. Meanwhile $|u_*'(t)| = |P'(t)/f'(u_*(t))| \le C_1 / |u_c - u_*(t)|$. Setting $\rho(t) := K_1 |\varepsilon|^3 / |u_c - u_*(t)|^2$ (note $\rho(t) \ll |u_c - u_*(t)|$ since $|u_c - u_*(t)| \ge c\sqrt{A}|\varepsilon|$ and $A$ is large), we have $\rho'(t) \ge 0$ and the quadratic term $O(|e_u|^2/|\varepsilon|^3) \le O(K_1^2 |\varepsilon|^3/|u_c - u_*|^4)$ is dominated by $\frac{1}{2}|\Re(\lambda_{\rm fast})|\rho(t)$ for $A$ large. Since $|e_u(0)| = O_\delta(|\varepsilon|^3) < \rho(0)$, the disk $|e_u(t)| \le \rho(t)$ is forward-invariant on $[0, 1]$. Evaluating at $t = 1$ (where $P(1) = F - A\varepsilon^2$ and $u_*(1) = u_c - \varepsilon\sqrt{A/a} + O_A(|\varepsilon|^2)$) and setting $Z_\varepsilon(y) := (u - u_c)/\varepsilon$ at $P = F + \varepsilon^2 y$ yields
$$
\big|Z_\varepsilon(-A) + \sqrt{A/a}\big| \le \frac{C_2}{A} + O_A(|\varepsilon|), \qquad |B(-A) - F| \le C_3 A|\varepsilon|^2.
\tag{17}
$$

Now evolve $y$ along the **real** interval $[-A, y_M]$, where $Z(y) := \frac{Fb}{a}\frac{\operatorname{Ai}'(-by)}{\operatorname{Ai}(-by)}$ ($b = 9^{1/3}$) is the unique real solution of $Z' = (y + a Z^2)/F$ that stays negative on $(-\infty, 0]$ (with first pole at $y = b_* = |a_1|/b$), and $y_M \in (0, b_*)$ is the unique point with $Z(y_M) = M$. Along real $y$, (6) becomes
$$
\frac{dZ_\varepsilon}{dy} = \frac{y + \varepsilon^{-2}[F - f(u_c + \varepsilon Z_\varepsilon)]}{B}, \qquad \frac{dB}{dy} = \frac{\varepsilon^2 f(u_c + \varepsilon Z_\varepsilon)}{B}.
\tag{18}
$$
Recall that $Z(y) < 0$ on $(-\infty, 0]$ with $c_0 := \inf_{(-\infty, 0]} |Z(y)| > 0$ (since $Z(0) < 0$ and $Z(y) \sim -\sqrt{-y/a} \to -\infty$ as $y \to -\infty$), and $Z(-A) = -\sqrt{A/a} + O(A^{-1})$. Let $E(y) := Z_\varepsilon(y) - Z(y)$. Inside any tube $|E(y)| \le \min(1, c_0/2)$, we have $|B(y) - F| \le C_{A,M}|\varepsilon|^2$ and $\varepsilon^{-2}[F - f(u_c + \varepsilon Z_\varepsilon)] = a Z_\varepsilon^2 + O_{A,M}(|\varepsilon|)$, so
$$
E'(y) = \frac{2a Z(y)}{F} E(y) + \frac{a}{F} E(y)^2 + O_{A,M}(|\varepsilon|).
\tag{19}
$$
- **Contraction on $[-A, 0]$:** Because $Z(y) \le -c_0 < 0$ and $|E(y)| \le c_0/2 \le |Z(y)|/2$, we have $\frac{2a Z(y)}{F}|E| + \frac{a}{F}|E|^2 \le \frac{a Z(y)}{F}|E| < 0$, so
  $$
  \frac{d}{dy}|E(y)| \le \frac{a Z(y)}{F}|E(y)| + C_{A,M}|\varepsilon| \le C_{A,M}|\varepsilon|.
  $$
  Hence $|E(y)|$ does **not** grow with $A$ on $[-A, 0]$: $|E(0)| \le |E(-A)| + A C_{A,M}|\varepsilon| \le \frac{C_4}{A} + O_A(|\varepsilon|)$.
- **Finite Grönwall on $[0, y_M]$:** On $[0, y_M]$ (independent of $A$), $Z$ is bounded by $M_1(M) := \sup_{[0, y_M]} |Z(y)|$, so Grönwall's inequality gives
  $$
  |E(y_M)| \le K(M)\Big(\frac{C_4}{A} + O_{A,M}(|\varepsilon|)\Big), \qquad K(M) := \exp\Big(\frac{2a(M_1(M)+1) y_M}{F}\Big).
  $$
For any fixed $M \ge 4$, choose $A = A(M)$ so large that $K(M) C_4 / A \le 1/4$ (and $C_4/A \le c_0/4$), and then $r_2(M, \alpha) > 0$ so small that the $O_{A,M}(|\varepsilon|)$ term is $\le 1/4$. Then for all $\varepsilon \in S(\alpha, r_2(M, \alpha))$,
$$
|Z_\varepsilon(y_M) - M| \le \frac{1}{2}, \qquad P(y_M) = F + \varepsilon^2 y_M, \qquad B(y_M) = F + \varepsilon^2 y_M + O_M(|\varepsilon|^3),
\tag{20}
$$
where the estimate on $B(y_M) - P(y_M)$ follows directly from the exact first integral (12) since $u(y_M) = u_c + O_M(|\varepsilon|)$ is bounded.

### Stage 2.4: Outgoing Bath Tail Along $u(t) = u(y_M) + t$ ($t \ge 0$) and Cauchy Derivatives

Starting from $u_0 := u(y_M) = u_c + \varepsilon Z_\varepsilon(y_M)$, $P_0 := P(y_M)$, $B_0 := B(y_M)$, integrate (6) along the half-line $u(t) = u_0 + t$, $t \in [0, \infty)$:
$$
P_t = \frac{\varepsilon^3 B}{P - f(u(t))}, \qquad B_t = \frac{\varepsilon^3 f(u(t))}{P - f(u(t))}.
\tag{21}
$$
1. **Near-fold segment $t \in [0, 1]$:** Since $|Z_\varepsilon(y_M) - M| \le 1/2$ and $M \ge 4$, we have $|\arg(\varepsilon Z_\varepsilon(y_M))| \le \alpha + \arcsin(1/(2M)) < \pi/8$, so for all $t \ge 0$, $|\arg(u(t) - u_c)| < \pi/8$. By the exact factorization (7), for $|\varepsilon| M$ small, $|\arg(F - f(u(t)))| \le 2(\alpha + \arcsin(1/(2M))) + O(|\varepsilon| M) < \pi/4$, whence
   $$
   \Re(F - f(u(t))) \ge c_5\,\frac{|\varepsilon|^2 M^2 + t^2}{(1+t)^2} \qquad (t \in [0, 1]).
   $$
   Also $\Re(P_0 - F) = y_M \Re(\varepsilon^2) \ge y_M \cos(2\alpha)|\varepsilon|^2 > 0$. Under the bootstrap $|B(t) - F| \le F/2$ and $\Re(P(t) - f(u(t))) \ge \frac{1}{2}\Re(P_0 - F + F - f(u(t)))$ on $[0, 1]$, integrating (21) yields
   $$
   |P(t) - P_0| \le |\varepsilon|^3\int_0^1 \frac{3F/2}{\frac{1}{2} c_5(|\varepsilon|^2 M^2 + s^2)/(1+s)^2}\,ds \le \frac{C_6}{M}|\varepsilon|^2,
   $$
   and likewise $|B(t) - B_0| \le \frac{C_6}{M}|\varepsilon|^2$. Choosing $M$ large enough that $C_6/M \le \frac{1}{4} y_M \cos(2\alpha)$ (note $y_M \to b_* > 1$), we get $|P(t) - P_0| \le \frac{1}{4}\Re(P_0 - F)$, closing the bootstrap strictly on $[0, 1]$.

2. **Far-bath segment $t \in [1, \infty)$:** At $t = 1$, $u(1) = 3/2 + O_M(|\varepsilon|)$, $P(1) = F + O_M(|\varepsilon|^2)$, and $B(1) = F + O_M(|\varepsilon|^2)$. By the exact first integral (12),
   $$
   P(t)^2 = P(1)^2 + 2\varepsilon^3\int_1^t B(s)\,ds + (B(t)^2 - B(1)^2).
   $$
   Under the bootstrap $|B(t) - F| \le C_7 |\varepsilon|^2$ on $[1, \infty)$ (with $C_7$ chosen after $M$, independent of $\varepsilon$), we have $P(t)^2 = F^2 + 2F\varepsilon^3(t-1)(1 + O(|\varepsilon|^2)) + O(|\varepsilon|^2)$, which lies in $|\arg(P(t)^2)| \le 3\alpha + O(|\varepsilon|^2)$. Its principal square root satisfies
   $$
   |\arg P(t)| \le \frac{3}{2}\alpha + O(|\varepsilon|^2) < 2\alpha, \qquad \Re(P(t)) \ge \cos(2\alpha)\sqrt{F^2 + c_8|\varepsilon|^3(t-1)}.
   $$
   Meanwhile, for all $t \ge 1$ and $|\varepsilon| M$ small, $|f(u(t))| \le f(3/2) + O_M(|\varepsilon|) = \frac{12}{125} + O_M(|\varepsilon|)$ and $|f(u(t))| \le 2(1+t)^{-2}$. Since $\alpha < \pi/12$, we have $\cos(2\alpha) > \frac{\sqrt{3}}{2} > \frac{866}{1000}$, and exact rational arithmetic (`verify_certificate.py`, Section B3) confirms
   $$
   \cos(2\alpha)\,F > \frac{866}{1000}\cdot\frac{4}{27} > \frac{12}{125} + \frac{3}{100}.
   $$
   Hence $\Re(P(t) - f(u(t))) \ge \frac{1}{50} > 0$ for all $t \ge 1$, so the integral in (21) converges absolutely and uniformly on $S(\alpha, r_2(M, \alpha))$ with
   $$
   \left|\varepsilon^3\int_1^\infty \frac{f(u(t))}{P(t) - f(u(t))}\,dt\right| \le 100\,|\varepsilon|^3\int_1^\infty \frac{dt}{(1+t)^2} = 50\,|\varepsilon|^3.
   $$
   This strictly closes the bootstrap $|B(t) - F| \le C_7 |\varepsilon|^2$ for small $|\varepsilon|$, proves that $B_\infty(\varepsilon) = \lim_{t\to\infty} B(t;\varepsilon)$ is **holomorphic** on $S(\alpha, r_0)$ (as a locally uniform limit of holomorphic functions), and yields
   $$
   \left|\frac{B_\infty(\varepsilon) - F}{\varepsilon^2} - b_*\right| \le (b_* - y_M) + \frac{C_6}{M} + C_M |\varepsilon|.
   $$
   Taking $\limsup_{\varepsilon \to 0}$ in $S(\alpha, r_0)$ and then letting $M \to \infty$ (so $y_M \uparrow b_*$) establishes $B_\infty(\varepsilon) = F + b_*\varepsilon^2 + o(|\varepsilon|^2)$ uniformly on $S(\alpha, r_0)$.

### Proof of Corollaries 2.1 and 2.2 (Cauchy Derivatives and Soft-End Local Convexity)

Setting $\mu = \varepsilon^{-2}$, the function $h(\mu) := B_\infty(\mu) - F - \frac{b_*}{\mu}$ is holomorphic on $\Sigma(2\alpha, R_0) = \{|\mu| \ge R_0,\ |\arg \mu| \le 2\alpha\}$ ($R_0 = r_0^{-2}$) and satisfies $|h(\mu)| = o(1/|\mu|)$ uniformly there. For any real $\mu \ge R_0 / (1 - \rho)$ where $\rho := \sin(2\alpha) > 0$, the closed disk $\{z \in \mathbb{C} : |z - \mu| \le \rho\mu\}$ lies inside $\Sigma(2\alpha, R_0)$. By Cauchy's integral formula, for every integer $k \ge 1$,
$$
|h^{(k)}(\mu)| \le \frac{k!}{(\rho\mu)^k} \sup_{|z - \mu| = \rho\mu} |h(z)| = o(\mu^{-k-1}) \qquad (\mu \to +\infty).
$$
Since $\frac{d^k}{d\mu^k}(F + b_*/\mu) = (-1)^k k!\, b_* \mu^{-k-1}$, this gives Corollary 2.1 immediately. Substituting into $g(t) = \frac{1}{2}t + \log B_\infty(e^t)$ gives
$$
g'(t) = \frac{1}{2} + \mu\frac{B_\infty'(\mu)}{B_\infty(\mu)} = \frac{1}{2} - \frac{b_*}{F}\mu^{-1} + o(\mu^{-1}),
$$
$$
g''(t) = \mu\frac{B_\infty'(\mu)}{B_\infty(\mu)} + \mu^2\left(\frac{B_\infty''(\mu)}{B_\infty(\mu)} - \frac{B_\infty'(\mu)^2}{B_\infty(\mu)^2}\right) = \frac{b_*}{F}\mu^{-1} + o(\mu^{-1}) \qquad (\mu = e^t \to +\infty).
$$
Because $b_*/F > 0$, there exists $0 < \mu_\infty < \infty$ such that $g''(t) > 0$ and $0 < g'(t) < 1/2$ for all $\mu = e^t \ge \mu_\infty$.

**Corollary 2.2.** For every $\mu \ge \mu_\infty$ and $r > 1$ with $\mu/r \ge \mu_\infty$, $G(\mu)^2 < G(\mu/r)G(r\mu)$. Moreover, there exists a finite $\mu_* \ge \mu_\infty$ such that the same inequality holds for every $\mu \ge \mu_*$ and every $r > 1$.

*Proof.* **(a) Triples contained in the soft-end half-line.** If $\mu/r \ge \mu_\infty$ and $r > 1$, then $\mu_\infty \le \mu/r < \mu < r\mu$. A twice differentiable function with $g'' > 0$ on an interval is strictly convex there. Taking the midpoint of $\log\mu - \log r$ and $\log\mu + \log r$ gives
$$
2g(\log\mu) < g(\log\mu - \log r) + g(\log\mu + \log r).
$$
Exponentiating proves the inequality in this case. For every fixed $\mu > \mu_\infty$, this includes all $r > 1$ sufficiently close to $1$, so it covers arbitrarily close triples. This convexity argument says nothing when $\mu/r < \mu_\infty$.

**(b) A larger threshold, uniform in $r$.** Following the reviewer's suggestion, define
$$
\beta(\mu) := \frac{G(\mu)}{\frac{4}{27}\sqrt{\mu}} = \frac{G(\mu)}{F\sqrt{\mu}} \qquad (\mu > 0).
$$
Since $\sqrt{\mu/r}\,\sqrt{r\mu} = \mu$, for every $\mu > 0$ and $r > 1$,
$$
\frac{G(\mu/r)\,G(r\mu)}{G(\mu)^2}
= \frac{\beta(\mu/r)\,\beta(r\mu)}{\beta(\mu)^2}.
$$
The function $\beta$ is continuous on $(0,\infty)$. By Theorem 1, $\beta(\mu) > 1$ for every $\mu > 0$. As $\mu \downarrow 0$, $G(\mu) \to G(0) > 0$, so $\beta(\mu) \to +\infty$. By Theorem 2, $\beta(\mu) \to 1$ as $\mu \to +\infty$.

Choose $\delta \in (0,\mu_\infty)$ such that $\beta(\nu) \ge 2$ for all $0 < \nu \le \delta$. On the compact interval $[\delta,\mu_\infty]$, $\beta$ attains a minimum $m_1$, and $m_1 > 1$ because the minimum is a value of $\beta$. Set $m := \min(2,m_1) > 1$. Then
$$
\beta(\nu) \ge m > 1 \qquad \text{for every } 0 < \nu \le \mu_\infty.
$$
Since $\beta(\mu)^2 \to 1 < m$ as $\mu \to +\infty$, there exists a finite $\mu_* \ge \mu_\infty$ such that $\beta(\mu)^2 < m$ for every $\mu \ge \mu_*$.

Now fix $\mu \ge \mu_*$ and $r > 1$. If $\mu/r \ge \mu_\infty$, apply (a). If $\mu/r < \mu_\infty$, then $\beta(\mu/r) \ge m$ and $\beta(r\mu) > 1$, hence
$$
\beta(\mu/r)\,\beta(r\mu) > m > \beta(\mu)^2.
$$
This proves both parts. $\square$

The proposers ([1, Section 2]; [2]) previously obtained the inequality at the soft end for each fixed $r > 1$. Part (a) adds arbitrarily close triples, and part (b) gives one threshold that works for all $r > 1$.

Local convexity alone does not justify the unrestricted statement at the same threshold $\mu_\infty$. To illustrate this, consider the continuous abstract function
$$
\tilde\beta(\mu) =
\begin{cases}
\frac{1}{10}+\frac{1}{4\mu}, & 0 < \mu \le \frac14,\\
\frac{11}{10}+\frac{8}{15}\left(\mu-\frac14\right), & \frac14 \le \mu \le 1,\\
1+\frac{1}{2\mu}, & \mu \ge 1,
\end{cases}
\qquad \tilde G(\mu) = F\sqrt{\mu}\,\tilde\beta(\mu).
$$
Here $\tilde\beta > 1$, $\tilde\beta(\mu)\to+\infty$ as $\mu\downarrow 0$, and $\tilde\beta(\mu)\to 1$ as $\mu\to+\infty$. For $\tilde g(t)=\log\tilde G(e^t)$ and $z=e^{-t}$, when $\mu\ge 1$,
$$
\tilde g'(t)=\frac12-\frac{z}{2+z}\in(0,\tfrac12),\qquad
\tilde g''(t)=\frac{2z}{(2+z)^2}>0.
$$
However, at $\mu=1$ and $r=4$,
$$
\tilde\beta(\tfrac14)\tilde\beta(4)=\frac{11}{10}\cdot\frac98=\frac{99}{80}
< \frac94=\tilde\beta(1)^2.
$$
For this function the minimum on $(0,1]$ is $11/10$, and $\tilde\beta(\mu)^2 < 11/10$ for all $\mu\ge 11$ (since $\tilde\beta$ decreases there and $(23/22)^2=529/484<11/10$), so part (b) applies with threshold $11$. This example only shows that the original inference is invalid; it is not a counterexample for the physical function $G$. These identities and sample values are checked in `verify_certificate.py`, Sections E and F.

*Remark (subleading soft-end structure).* A formal perturbation of the Riccati equation (18) by the cubic term $-c_3 \varepsilon Z^3$ of $F - f(1/2 + h) = \frac{16}{81}h^2 - \frac{256}{729}h^3 + O(h^4)$ predicts a pole shift $\delta y \sim \frac{c_3 F}{a^2}\varepsilon\log(1/\varepsilon) = \frac{4}{3}\varepsilon\log(1/\varepsilon)$, corresponding to a subleading term $+\frac{2}{3}\frac{\log\mu}{\mu^{3/2}}$ in $B_\infty(\mu)$ (exact rational identity $\frac{c_3 F}{2 a^2} = \frac{2}{3}$ checked in Section B1; not used in any theorem above).

---

## 3. Proof of Theorem 3 (Certified Continuous Rigid-End Strict Log-Convexity)

To certify $\Phi(\mu) > 0$ and $0 < g'(\log\mu) < 1/2$ on continuous parameter intervals $[\mu_a, \mu_b]$ and at crossover points, we propagate the 6-variable variational ODE system for $y(u;\mu) = (p, q, \dot{p}, \dot{q}, \ddot{p}, \ddot{q})$ (where dots denote $\partial_\mu$ at fixed $u$) in exact fixed-scale integer interval arithmetic (`BITS = 60`, representing $[a/2^{60}, b/2^{60}]$ with exact outward rounding via integer shifts and floor division; zero floats).

### 3.1. Start Series and Exact Cauchy-Nagumo Majorant at $u = u_0$

Near $u = 0$, $p(u) = \sum_{n=1}^\infty a_n u^n$ and $q(u) = \sum_{n=1}^\infty b_n u^n$ with $a_1 = \lambda^{-2}$, $b_1 = \lambda^{-1}$, $d_1 = \lambda$, $f_n = (-1)^{n-1}\frac{n(n+1)}{2}$, and $d_n = a_n - \mu f_n$ ($n \ge 2$). Comparing coefficients of $u^n$ in $d p_u = q$ and $d q_u = f$ yields the exact recurrence for $n \ge 2$:
$$
\Delta_n a_n = (\lambda + (n+1)\mu)f_n - \lambda^2 n S_{a,n} - \lambda S_{b,n},
\qquad
b_n = (\lambda n + a_1)a_n - \mu a_1 f_n + S_{a,n},
\tag{22}
$$
where $\Delta_n := \lambda^3 n^2 + n + 1$, $S_{a,n} := \sum_{k=2}^{n-1} k a_k d_{n+1-k}$, and $S_{b,n} := \sum_{k=2}^{n-1} k b_k d_{n+1-k}$. Differentiating (22) once and twice in $\mu$ gives exact recurrences for $(\dot{a}_n, \dot{b}_n)$ and $(\ddot{a}_n, \ddot{b}_n)$.

**Lemma 3.1 (Elementary Convolution Bounds).** For every integer $n \ge 3$,
$$
\sum_{j=2}^{n-1} \frac{1}{j^2} < 1 \qquad \text{and} \qquad \sum_{k=2}^{n-1} \frac{1}{k(n+1-k)^2} < \frac{2}{n}.
$$
*Proof.* First, $\sum_{j=2}^{n-1} \frac{1}{j^2} < \sum_{j=2}^{n-1} \frac{1}{(j-1)j} = 1 - \frac{1}{n-1} < 1$. Second, writing $j = n + 1 - k$, the partial-fraction identity $\frac{1}{k j^2} = \frac{1}{(n+1)^2}(\frac{1}{k} + \frac{1}{j}) + \frac{1}{(n+1)j^2}$ together with $\frac{1}{k} \le \frac{1}{2}$ gives
$$
\sum_{k=2}^{n-1} \frac{1}{k(n+1-k)^2} \le \frac{2}{(n+1)^2}\cdot\frac{n-2}{2} + \frac{1}{n+1}\cdot 1 = \frac{2n - 1}{(n+1)^2} < \frac{2}{n}. \qquad \square
$$

**Lemma 3.2 (Cauchy-Nagumo Inductive Majorant).** Fix $N \ge 14$ and $R \ge 8$ with $R u_0 < 1$. If nonnegative constants $(A_0, B_0, D_0)$, $(A_1, B_1, D_1)$, $(A_2, B_2, D_2)$ satisfy the base inequalities $|a_n^{(j)}| \le A_j R^{n-1}/n^2$, $|b_n^{(j)}| \le B_j R^{n-1}/n$, $|d_n^{(j)}| \le D_j R^{n-1}/n^2$ for $2 \le n \le N$ ($j \in \{0, 1, 2\}$) together with the finite algebraic inequalities checked in `start_series_certified` (which bound each term of (22) and its first two $\mu$-derivatives using $\Delta_n \ge \lambda^3 n^2$ and Lemma 3.1), then those bounds hold by induction for **all** $n \ge 2$. Consequently, the truncation errors at $u = u_0$ satisfy
$$
\left|\sum_{n=N+1}^\infty a_n^{(j)} u_0^n\right| \le \frac{A_j u_0 (R u_0)^N}{(N+1)^2(1 - R u_0)},
\qquad
\left|\sum_{n=N+1}^\infty b_n^{(j)} u_0^n\right| \le \frac{B_j u_0 (R u_0)^N}{(N+1)(1 - R u_0)}.
$$
*Proof.* Direct induction on $n \ge N+1$ using Lemma 3.1, $\Delta_n \ge \lambda^3 n^2$, and the monotonicity of $n^p(n+1)/R^{n-1}$ for $n \ge N+1$ (checked via $(\frac{N+2}{N+1})^5 \frac{N+3}{N+2} < R$). Summing the geometric series $\sum_{n=N+1}^\infty (R u_0)^{n-1}$ yields the stated tail bounds. $\square$

### 3.2. Validated Taylor Stepping with Centered-Form Parameter Tightening

On each step $[u_k, u_k + h]$, `taylor_step` first constructs an interval box $Y$ satisfying the Picard-Lindelöf inclusion $y(u_k) + [0, h]\cdot F([u_k, u_k+h], Y) \subseteq Y$, which certifies that the exact solution remains inside $Y$ throughout $[u_k, u_k+h]$. Evaluating the exact Taylor recursion of order $M$ at $(u_k, y(u_k))$ for coefficients $0, \dots, M-1$ and on $([u_k, u_k+h], Y)$ for the $M$-th coefficient encloses $y(u_k + h)$ rigorously by Taylor's theorem with Lagrange remainder.

For a parameter interval $\mu \in [\mu_a, \mu_b]$ with midpoint $\mu_c = (\mu_a + \mu_b)/2$ and half-width $r = (\mu_b - \mu_a)/2$, we simultaneously propagate the point trajectory $y_c(u) = y(u; \mu_c)$ and the interval trajectory $y(u) \ni y(u; [\mu_a, \mu_b])$. By Taylor's theorem in $\mu$ at fixed $u$, every $\mu \in [\mu_a, \mu_b]$ satisfies
$$
p(u;\mu) \in p(u;\mu_c) + \dot{p}(u;\mu_c)[-r, r] + \tfrac{1}{2}\ddot{p}(u;[\mu_a, \mu_b])[0, r^2], \qquad
\dot{p}(u;\mu) \in \dot{p}(u;\mu_c) + \ddot{p}(u;[\mu_a, \mu_b])[-r, r],
$$
and identically for $q$ and $\dot{q}$. Intersecting $y$ with these centered enclosures at each step eliminates parameter wrapping in $(p, q, \dot{p}, \dot{q})$ with zero loss of rigor.

### 3.3. Exact Algebraic Bath-Tail Bootstrap at $u = U$

At $u = U \ge 48$, we rigorously bound $G - q(U)$, $G' - \dot{q}(U)$, and $G'' - \ddot{q}(U)$:
1. **0th order:** From (5), $p(u)^2 \ge p(U)^2 + 2 q(U)(u - U) \ge c_p^2 u$ for all $u \ge U$, where $c_p := \min(p(U)/\sqrt{U}, \sqrt{2q(U)})$. Thus $d(u) = p(u) - \mu f(u) \ge c_d \sqrt{u}$ with $c_d := c_p - \mu f(U)/\sqrt{U} > 0$, giving $0 < G - q(U) \le \frac{2}{3 c_d U^{3/2}} =: \Delta_0^+$. Conversely, $d(u) < p(u) \le \sqrt{\mu G_+^2 + 2 G_+ u} \le c_{\rm up}\sqrt{u}$ (with $G_+ = q(U)_+ + \Delta_0^+$ and $c_{\rm up} = \sqrt{\mu G_+^2/U + 2 G_+}$) and $f(u) \ge u^{-2}(1 + 1/U)^{-3}$ give $G - q(U) \ge \frac{2}{3(1+1/U)^3 c_{\rm up} U^{3/2}} =: \Delta_0^-$.
2. **1st order:** Differentiating (5) once in $\mu$ and subtracting at $u = U$ gives
   $$
   2 p(u)\dot{p}(u) - 2 p(U)\dot{p}(U) = (q(u)^2 - q(U)^2) + 2\mu(q(u)\dot{q}(u) - q(U)\dot{q}(U)) + 2\int_U^u \dot{q}(v)\,dv.
   $$
   If $|\dot{q}(u) - \dot{q}(U)| \le \Delta_1$ on $[U, \infty)$, dividing by $2p(u) \ge 2\max(p(U), c_p\sqrt{u})$ yields $|\dot{p}(u)| \le A_{1,p} + B_{1,p}\sqrt{u}$, hence $|\dot{d}(u)| \le (A_{1,p} + f(U)) + B_{1,p}\sqrt{u}$. Integrating $|\dot{q}_u| = f|\dot{d}|/d^2$ over $[U, \infty)$ gives
   $$
   |\dot{q}(u) - \dot{q}(U)| \le \frac{A_{1,p} + f(U)}{2 c_d^2 U^2} + \frac{2 B_{1,p}}{3 c_d^2 U^{3/2}}.
   $$
   Whenever this right-hand side is strictly less than $\Delta_1$, a standard continuity/bootstrap argument certifies $|G' - \dot{q}(U)| \le \Delta_1$.
3. **2nd order:** Differentiating (5) twice in $\mu$ and subtracting at $u = U$ gives
   $$
   2p\ddot{p} - 2p(U)\ddot{p}(U) = -2(\dot{p}^2 - \dot{p}(U)^2) + 4(q\dot{q} - q(U)\dot{q}(U)) + 2\mu(\dot{q}^2 + q\ddot{q} - \dot{q}(U)^2 - q(U)\ddot{q}(U)) + 2\int_U^u \ddot{q}(v)\,dv.
   $$
   Using $\dot{p}^2 \le 2 A_{1,p}^2 + 2 B_{1,p}^2 u$ and assuming $|\ddot{q}(u) - \ddot{q}(U)| \le \Delta_2$, dividing by $2p(u)$ yields $|\ddot{p}(u)| \le A_{2,p} + B_{2,p}\sqrt{u}$. Integrating $|\ddot{q}_u| \le f|\ddot{p}|/d^2 + 2 f \dot{d}^2/d^3$ over $[U, \infty)$ yields an explicit $O(U^{-3/2})$ upper bound; whenever it is strictly less than $\Delta_2$, the bootstrap certifies $|G'' - \ddot{q}(U)| \le \Delta_2$.

### 3.4. Certified Outcomes (`verify_certificate.py`)

Running `python3 verify_certificate.py` executes 221 exact positive checks plus 10/10 adversarial negative controls (zero floats), certifying:
- **Corollary 2.2 identities and an abstract countermodel:** 38 checks, including $\beta > 2$ throughout $(0, 1/16]$ for the actual $G$;
- **6 contiguous boxes covering $[0, 1/16]$:** $\Phi(\mu) \ge 0.003707 > 0$ and $g'(\log\mu) \le 0.002511 < 1/2$ throughout $[0, 1/16]$, proving $g''(t) > 0$ and $0 < g'(t) < 1/2$ for every $\mu = e^t \in (0, 1/16]$;
- **Pointwise enclosures:** at $\mu = 0$, $G(0) \in [0.643001, 0.643088]$, $G'(0) \in [0.024860, 0.025013]$, $G''(0) \in [-0.005294, -0.004870] < 0$, $\Phi(0) \in [0.015985, 0.016086]$; at $\mu = 1/8$, $g''(\log(1/8)) \in [0.004541, 0.004601] > 0$ with $G''(1/8) \in [-0.005119, -0.004234] < 0$; at $\mu = 1/4$, $g''(\log(1/4)) \in [0.007434, 0.009878] > 0$.

This completes the proof of Theorem 3 and Corollary 3.1. $\square$

---

## References

1. X. Zhang and Z. Cui, *How does a soft plate pick up liquid?* (PC-91249 problem package, commit `8baf5bdfec534fe37ece16742bb963569dcfb334`), `README.md` and `proof.md`, https://github.com/DelicateNorman/soft-dip-coating/tree/8baf5bdfec534fe37ece16742bb963569dcfb334 (opened and inspected).
2. Physics Commons Issue #11184 (PC-91249), https://github.com/OpenRSI-Foundation/physics-commons/issues/11184 (opened and inspected).
