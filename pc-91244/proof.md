# Certified Partial Progress on PC-91244: Exact Random-Acceleration Envelopes, Unconditional Non-Asymptotic Strict Concavity, and Sharpened Small-Dimension Valley Constant

## 1. Problem Statement and Baseline

For every real $d > 0$, let $X_d$ be the continuous stationary centered real Gaussian process of unit variance with covariance
$$
r_d(t) = \mathbb{E}[X_d(0) X_d(t)] = \operatorname{sech}^{d/2}(t/2) = \exp\!\left(-\frac{d}{2}\log\cosh\frac{t}{2}\right).
$$
Its zero-level persistence exponent is
$$
\theta(d) = -\lim_{T \to \infty} \frac{1}{T} \log \Pr\!\left\{\min_{0 \le t \le T} X_d(t) > 0\right\}.
$$
The open question (Physics Commons Issue #11131) asks whether $\theta$ is concave on $(0, \infty)$, i.e., whether $\theta(d+2h) - \theta(d+h) \le \theta(d+h) - \theta(d)$ for all $d, h > 0$.

### Baseline results in the literature
1. **Dembo and Mukherjee (2015, Lemma 1.1, with $\alpha = d/2 - 1$):** The limit $\theta(d)$ exists for all $d > 0$, $\theta(d)/d$ is nonincreasing with $\lim_{d\downarrow 0} \theta(d)/d = 1/4$, and $\theta(d)/\sqrt{d}$ is nondecreasing with $\lim_{d\to\infty} \theta(d)/\sqrt{d} = c_\infty \in (0, \infty)$.
2. **Poplavskyi and Schehr (2018, Eq. (4)):** Exact planar value $\theta(2) = 3/16$. Combined with Dembo--Mukherjee, this gives the baseline benchmark envelope
   $$
   \frac{3}{32}\,d \le \theta(d) \le \min\!\left(\frac{d}{4},\, \frac{3}{16\sqrt{2}}\sqrt{d}\right) \quad (0 < d \le 2), \qquad
   \frac{3}{16\sqrt{2}}\sqrt{d} \le \theta(d) \le \frac{3}{32}\,d \quad (d \ge 2).
   $$
3. **Matuzas (2026, Zenodo 25109913, Theorems 1.1--1.2):** Smoothness of $\theta$ on $(0,\infty)$ and local strict concavity $\theta''(2) < 0$ at $d = 2$ with $\theta'(2) = (6G-1)/(8\pi^2)$.
4. **Zhang and Cui (2026, proposer baseline):** Small-$d$ expansion $\theta(d) = d/4 - C d^{3/2} + o(d^{3/2})$ with $C = \ell / (4\sqrt{\pi})$, $\ell = \mathbb{E}[\inf_{v \in \mathbb{R}} \int R(v+z)\,\nu(dz)]$, and the conditional enclosure
   $$
   \frac{M}{2\pi} \le C \le \frac{M}{\sqrt{2}\,\pi}, \qquad 0.13993 < C < 0.19790,
   $$
   where $M = \int \sqrt{|z|}\,\nu(dz)$, separating $C$ from the first-order covariance perturbation value $C_{\mathrm{pert}} = (1-\sqrt{2})\zeta(1/2)/\sqrt{8\pi} \approx 0.12066$ of Hilhorst (2000, Eq. (9)). This yields asymptotic strict concavity for fixed triples $(sa, sb, sc)$ at sufficiently small or sufficiently large $s > 0$, but leaves all explicit finite-scale triples open.

---

## 2. Theorem 1: Exact Global Random-Acceleration Slepian Lower Envelope

**Theorem 1.** *For every $d > 0$,*
$$
\theta(d) \ge \begin{cases}
\dfrac{d}{8}, & 0 < d \le \dfrac{2}{3}, \\[10pt]
\dfrac{\sqrt{d}}{4\sqrt{6}}, & d \ge \dfrac{2}{3}.
\end{cases}
$$
*In particular, this strictly improves the Dembo--Mukherjee + Poplavskyi--Schehr lower bound $\theta(d) \ge \frac{3}{32} d$ for every $d \in (0, 32/27)$: by $+33.3\%$ on $(0, 2/3]$, and at the physical 1D diffusion dimension $d = 1$ to*
$$
\theta(1) \ge \frac{1}{4\sqrt{6}} = 0.10206207\ldots > \frac{3}{32} = 0.09375 \quad (+8.87\%).
$$

### Proof

Consider the integrated Brownian motion (random acceleration) process $Y(s) = \int_0^s B(u)\,du$ for $s > 0$. For $0 < s_1 \le s_2$, $\mathbb{E}[Y(s_1)Y(s_2)] = s_1^2(3s_2 - s_1)/6$ and $\mathbb{E}[Y(s)^2] = s^3/3$. Normalizing to unit variance and passing to logarithmic time $s = e^t$ yields the stationary centered unit-variance Gaussian process $Z_{\mathrm{RA}}(t)$ with covariance
$$
r_{\mathrm{RA}}(t) = \frac{3}{2} e^{-|t|/2} - \frac{1}{2} e^{-3|t|/2}.
$$
By Sinai (1992) and Burkhardt (1993) (see also Bray--Majumdar--Schehr 2013), the zero-level persistence exponent of $Z_{\mathrm{RA}}$ is exactly $\theta_{\mathrm{RA}} = 1/4$. Consequently, the rescaled process $Z_{\mathrm{RA}}(ct)$ ($c > 0$) has covariance $r_{\mathrm{RA}}(ct)$ and exact persistence exponent $\theta_{\mathrm{RA}}(c) = c/4$.

**Step 1 (Single-point comparison at $d = 2/3$).** We claim that for all $u \ge 0$,
$$
r_{\mathrm{RA}}(u) = \frac{3}{2} e^{-u/2} - \frac{1}{2} e^{-3u/2} \ge \operatorname{sech}^{1/3}\!\left(\frac{3u}{2}\right).
$$
Both sides are positive for $u \ge 0$. Set $x = e^{-u/2} \in (0, 1]$ and $y = x^2 = e^{-u} \in (0, 1]$. Then $r_{\mathrm{RA}}(u)^3 = x^3 (3 - y)^3 / 8$, while $\operatorname{sech}(3u/2) = 2 x^3 / (1 + y^3)$. Dividing by $x^3 > 0$, the desired inequality is equivalent to
$$
P_1(y) := (3 - y)^3 (1 + y^3) - 16 \ge 0 \qquad \forall y \in [0, 1].
$$
Substituting $s = 1 - y \in [0, 1]$ gives the exact algebraic identity
$$
P_1(1 - s) = (2 + s)^3 \bigl(1 + (1 - s)^3\bigr) - 16 = s^3 (12 + 3s - 3s^2 - s^3) = s^3 \bigl(11 + (1 - s^3) + 3s(1 - s)\bigr).
$$
Every summand inside the parentheses is nonnegative on $[0, 1]$ and $11 > 0$, so $P_1(y) > 0$ for all $y \in [0, 1)$ and $P_1(1) = 0$ (exact triple root at $u = 0$).

**Step 2 (Extension to all $d > 0$ by scaling monotonicity).** Let $f(x) = \log\cosh(x)$ for $x > 0$. Since $f(0) = 0$ and $f''(x) = \operatorname{sech}^2(x) > 0$ is strictly decreasing on $(0, \infty)$, the ratio $f(x)/x$ is strictly increasing while $f(x)/x^2$ is strictly decreasing on $(0, \infty)$.
- For $0 < d \le 2/3$, set $c = d/2$ and $u = ct$. Then $r_d(t) = \exp(-\frac{d}{2} f(u/d))$. Because $f(x)/x$ is increasing, $d \mapsto \frac{d}{2} f(u/d) = \frac{u}{2} \frac{f(u/d)}{u/d}$ is decreasing, so $r_d(u/c)$ is increasing in $d$. Hence for all $0 < d \le 2/3$ and $u \ge 0$,
  $$
  r_d\!\left(\frac{2u}{d}\right) \le r_{2/3}(3u) = \operatorname{sech}^{1/3}\!\left(\frac{3u}{2}\right) \le r_{\mathrm{RA}}(u).
  $$
- For $d \ge 2/3$, set $c = \sqrt{d/6}$ and $u = ct$. Then $r_d(t) = \exp(-\frac{d}{2} f(\sqrt{3/(2d)}\,u))$. Because $f(x)/x^2$ is decreasing, $d \mapsto \frac{d}{2} f(\sqrt{3/(2d)}\,u)$ is increasing, so $r_d(u/c)$ is decreasing in $d$. Hence for all $d \ge 2/3$ and $u \ge 0$,
  $$
  r_d\!\left(\frac{u}{\sqrt{d/6}}\right) \le r_{2/3}(3u) = \operatorname{sech}^{1/3}\!\left(\frac{3u}{2}\right) \le r_{\mathrm{RA}}(u).
  $$

**Step 3 (Slepian's lemma).** In both regimes, $r_d(t) \le r_{\mathrm{RA}}(c(d) t)$ for all $t \in \mathbb{R}$, with $c(d) = \min(d/2, \sqrt{d/6})$. By Slepian's comparison lemma (Slepian 1962), $\Pr(\min_{[0,T]} X_d > 0) \le \Pr(\min_{[0,T]} Z_{\mathrm{RA}}(c(d)\cdot) > 0)$ for every $T > 0$, whence $\theta(d) \ge \theta_{\mathrm{RA}}(c(d)) = c(d)/4$. Finally, $\sqrt{d}/(4\sqrt{6}) > 3d/32 \iff d/96 > 9d^2/1024 \iff d < 32/27$. $\square$

---

## 3. Theorem 2: Exact Random-Acceleration Slepian Upper Envelope

**Theorem 2.** *The reverse Slepian comparison $r_{\mathrm{RA}}(c_d t) \le r_d(t)$ holds for all $t \ge 0$ at the following rational pairs $(d, c_d)$, yielding the exact upper bounds:*
1. *$d = 1/2$, $c_{1/2} = 1/3$:* $\theta(1/2) \le \dfrac{1}{12} = 0.083333\ldots < \dfrac{3}{32} = 0.09375$.
2. *$d = 2/3$, $c_{2/3} = 2/5$:* $\theta(2/3) \le \dfrac{1}{10} = 0.1$, and *sharper* $c_{2/3}^\sharp = 7/18$: $\theta(2/3) \le \dfrac{7}{72} = 0.097222\ldots < \dfrac{\sqrt{3}}{16} = 0.108253\ldots$.
3. *$d = 1$, $c_1 = 13/25$:* $\theta(1) \le \dfrac{13}{100} = 0.13 < \dfrac{3}{16\sqrt{2}} = 0.132582\ldots$.

*Combining Theorems 1 and 2 yields the unconditionally certified 1D diffusion persistence bracket*
$$
0.102062\ldots = \frac{1}{4\sqrt{6}} \le \theta(1) \le \frac{13}{100} = 0.13,
$$
*strictly narrowing the Dembo--Mukherjee + Poplavskyi--Schehr bracket $[0.09375, 0.132583]$ on both sides. Moreover, by Dembo--Mukherjee monotonicity of $\theta(d)/\sqrt{d}$,*
$$
\theta(d) \le \frac{\sqrt{2}}{12}\sqrt{d} \quad (0 < d \le 1/2), \qquad
\theta(d) \le \frac{7\sqrt{6}}{144}\sqrt{d} \quad (0 < d \le 2/3), \qquad
\theta(d) \le \frac{13}{100}\sqrt{d} \quad (0 < d \le 1).
$$

### Proof

For each rational pair $(d, c)$ with $d = 2/m$ ($m \in \{2, 3, 4\}$) and $c = p/q$, the inequality $r_{\mathrm{RA}}(ct) \le \operatorname{sech}^{1/m}(t/2)$ for $t \ge 0$ is equivalent, upon raising to the $m$-th power and substituting $x = e^{-t/(2q)} \in (0, 1]$ (so $e^{-t/2} = x^q$, $e^{-t} = x^{2q}$, $e^{-ct/2} = x^p$, $e^{-3ct/2} = x^{3p}$), to
$$
\left(\frac{3 x^p - x^{3p}}{2}\right)^m \le \frac{2 x^q}{1 + x^{2q}} \iff
2^{m+1} - x^{mp - q}(3 - x^{2p})^m (1 + x^{2q}) \ge 0 \qquad \forall x \in [0, 1].
$$
Specifically:
- $(d, c) = (1/2, 1/3)$ ($m=4, p=1, q=3$): $P_{1/2}(x) = 32 - x(3 - x^2)^4(1 + x^6) \ge 0$ on $[0, 1]$.
- $(d, c) = (2/3, 2/5)$ ($m=3, p=2, q=5$): $P_{2/3}(x) = 16 - x(3 - x^4)^3(1 + x^{10}) \ge 0$ on $[0, 1]$.
- $(d, c) = (2/3, 7/18)$ ($m=3, p=7, q=18$): $P_{2/3}^\sharp(x) = 16 - x^3(3 - x^{14})^3(1 + x^{36}) \ge 0$ on $[0, 1]$.
- $(d, c) = (1, 13/25)$ ($m=2, p=13, q=25$): $P_1(x) = 8 - x(3 - x^{26})^2(1 + x^{50}) \ge 0$ on $[0, 1]$.

Each polynomial vanishes to exact multiplicity $2$ at $x = 1$. Factoring out $(1 - x)^2$ produces a quotient $Q(x) \in \mathbb{Z}[x]$ with $Q(0) > 0$ and $Q(1) > 0$. Exact rational Sturm's theorem (`verify_certificate.py`) certifies that each quotient $Q$ has $0$ real roots in $(0, 1]$, proving $P(x) \ge 0$ on $[0, 1]$. By Slepian's lemma, $\theta(d) \le c/4$. $\square$

---

## 4. Theorem 3: Unconditional Non-Asymptotic Strict Concavity

**Theorem 3.** *(a) Equally-spaced strict concavity.* *For every equally-spaced triple $(d, d+h, d+2h)$ with $d_2 = d + h \in (9/16, 2/3]$ and*
$$
\frac{9 + \sqrt{81 + 1152\, d_2}}{64} < h < d_2,
$$
*as well as for every equally-spaced triple with $d_2 \in [2/3, 32/27)$ and $0 < h < \min(d_2, 2 - d_2)$ satisfying*
$$
\frac{d_2 - h}{4} + \frac{3}{16\sqrt{2}}\sqrt{d_2 + h} < \frac{\sqrt{d_2}}{2\sqrt{6}},
$$
*the strict midpoint concavity inequality*
$$
\theta(d + 2h) - \theta(d + h) < \theta(d + h) - \theta(d)
$$
*holds unconditionally. Explicit certified triples include $(1/30, 2/3, 13/10)$, $(1/15, 2/3, 19/15)$, $(1/50, 3/5, 59/50)$, $(1/20, 1, 39/20)$, and $(1/40, 9/10, 71/40)$.*

*(b) Elementary upper bound on $c_\infty$ and non-equally-spaced strict concavity across $d = 2$.* *The large-dimension Gaussian persistence constant satisfies*
$$
c_\infty = \lim_{d \to \infty} \frac{\theta(d)}{\sqrt{d}} \le \frac{3 \log 6}{4\pi\sqrt{2}} < 0.302466 < \frac{303}{1000}.
$$
*Consequently, for every triple $(d_1, 2, d_3)$ with $0 < d_1 < 2 < d_3$ whose chord upper bound using $\theta(d_1) \le \bar{\theta}(d_1)$ and $\theta(d_3) \le c_\infty\sqrt{d_3}$ is strictly less than $\theta(2) = 3/16$, strict concavity holds unconditionally; explicit certified triples include $(1/2, 2, 25)$ and $(2/3, 2, 36)$.*

### Proof

**(a)** For any $d_1 = d_2 - h > 0$ and $d_3 = d_2 + h \le 2$, Dembo--Mukherjee and Poplavskyi--Schehr give $\theta(d_1) \le d_1/4$ and $\theta(d_3) \le \frac{3}{16\sqrt{2}}\sqrt{d_3}$.
- When $d_2 \le 2/3$, Theorem 1 gives $2\theta(d_2) \ge d_2/4$. Thus $\theta(d_1) + \theta(d_3) < 2\theta(d_2)$ holds whenever $\frac{d_2 - h}{4} + \frac{3}{16\sqrt{2}}\sqrt{d_2 + h} < \frac{d_2}{4}$, which simplifies to $\frac{3}{16\sqrt{2}}\sqrt{d_2 + h} < \frac{h}{4} \iff h^2 > \frac{9}{32}(d_2 + h) \iff h > (9 + \sqrt{81 + 1152 d_2})/64$. Requiring $h < d_2$ requires $d_2^2 > \frac{9}{32}(2 d_2) \iff d_2 > 9/16$.
- When $d_2 \in [2/3, 32/27)$, Theorem 1 gives $2\theta(d_2) \ge \sqrt{d_2}/(2\sqrt{6})$, yielding the stated condition directly.

**(b)** Let $Y$ be the stationary centered unit-variance Gaussian process with covariance $r(t) = e^{-t^2/16}$, whose persistence exponent is $c_\infty$. Because $r(t) \ge 0$ for all $t$, Slepian's lemma implies supermultiplicativity $P_{T_1 + T_2} \ge P_{T_1} P_{T_2}$ for $P_T = \Pr(\min_{[0,T]} Y > 0)$, so by Fekete's lemma $c_\infty = \inf_{L>0}(-L^{-1}\log P_L) \le -L^{-1}\log P_L$ for every $L > 0$. Since $Y$ is $C^1$ with spectral moment $\lambda_2 = -r''(0) = 1/8$, Rice's formula gives the exact expected number of zero downcrossings on $[0, L]$ as $\mathbb{E}[N_0^-(L)] = \frac{L}{2\pi}\sqrt{\lambda_2} = \frac{L}{4\pi\sqrt{2}}$. By Markov's inequality,
$$
P_L = 1 - \Pr\!\left(\{Y(0) \le 0\} \cup \{N_0^-(L) \ge 1\}\right) \ge \frac{1}{2} - \frac{L}{4\pi\sqrt{2}}.
$$
Choosing $L = \frac{4\pi\sqrt{2}}{3}$ gives $P_L \ge \frac{1}{2} - \frac{1}{3} = \frac{1}{6}$, hence $c_\infty \le \frac{3\log 6}{4\pi\sqrt{2}}$. Combining $\theta(d_3) \le c_\infty\sqrt{d_3}$ (Dembo--Mukherjee) with $\theta(2) = 3/16$ and Theorem 2's upper bounds $\theta(1/2) \le 1/12$ and $\theta(2/3) \le 7/72$ certifies strict concavity at $(1/2, 2, 25)$ and $(2/3, 2, 36)$ via exact rational arithmetic. $\square$

---

## 5. Theorem 4: Structural Sharpness of Slepian Scaling and Universal $r_1^d$ Obstruction

**Theorem 4.** *(a) Exact sharpness of Dembo--Mukherjee power-law scaling ratios.* *Let $g : (0,\infty) \to (0,\infty)$ be $C^1$. The rescaled covariance $r_d(t/g(d)) = \exp(-\frac{d}{2}\log\cosh(\frac{t}{2g(d)}))$ is nondecreasing in $d$ for all $t > 0$ (implying $\theta(d)/g(d)$ nonincreasing by Slepian) if and only if $d g'(d)/g(d) \ge 1$ for all $d > 0$, and nonincreasing in $d$ for all $t > 0$ (implying $\theta(d)/g(d)$ nondecreasing) if and only if $d g'(d)/g(d) \le 1/2$ for all $d > 0$.*

*(b) Finite-dimensional log-convexity versus global convexity obstruction.* *For every positive-definite correlation $r_d(t) = r_1(t)^d$ with $r_1(t) \in (0, 1]$, the 2-point and 3-point orthant probabilities $P_2(d) = \Pr(X_d(0)>0, X_d(\Delta)>0)$ and $P_3(d) = \Pr(X_d(0)>0, X_d(\Delta)>0, X_d(2\Delta)>0)$ are strictly log-convex in $d > 0$. Nevertheless, for the symmetric $\alpha$-stable family $r_d(t) = e^{-d|t|^\alpha}$ with $0 < \alpha < 1$, the continuous-time persistence exponent $\theta_\alpha(d) = c_\alpha d^{1/\alpha}$ is strictly convex on $(0, \infty)$.*

### Proof

**(a)** With $f(x) = \log\cosh(x)$ and $y = t/(2g(d))$,
$$
\frac{\partial}{\partial d}\left[d f\!\left(\frac{t}{2g(d)}\right)\right] = f(y) - \frac{d g'(d)}{g(d)}\, y f'(y).
$$
Since $f'(y) = \tanh(y)$, the ratio $y f'(y)/f(y)$ maps $(0, \infty)$ strictly onto $(1, 2)$ (tending to $2$ as $y \downarrow 0$ and to $1$ as $y \to \infty$). Thus the derivative has constant sign for all $y > 0$ if and only if $d g'(d)/g(d) \le 1/2$ or $d g'(d)/g(d) \ge 1$.

**(b)** By Sheppard's formula and the trivariate orthant identity,
$$
P_2(d) = \frac{1}{4} + \frac{1}{2\pi}\arcsin(e^{-\alpha d}), \qquad
P_3(d) = \frac{1}{8} + \frac{1}{4\pi}\bigl(2\arcsin(e^{-\alpha d}) + \arcsin(e^{-\beta d})\bigr),
$$
with $\alpha, \beta > 0$. Because sums of log-convex functions are log-convex, it suffices to show that $x \mapsto \arcsin(e^{-x})$ is strictly log-convex on $(0, \infty)$. Setting $u = e^{-x} \in (0, 1)$,
$$
\frac{d}{dx}\log\arcsin(e^{-x}) = -\frac{u}{\sqrt{1-u^2}\arcsin(u)} =: -g(u).
$$
Differentiating $g(u)$ gives $g'(u) > 0 \iff H(u) := \arcsin(u) - u\sqrt{1-u^2} > 0$ on $(0, 1)$. Since $H(0) = 0$ and $H'(u) = \frac{1}{\sqrt{1-u^2}} - \frac{1-2u^2}{\sqrt{1-u^2}} = \frac{2u^2}{\sqrt{1-u^2}} > 0$ on $(0, 1)$, $g$ is strictly increasing in $u$, hence $-g(e^{-x})$ is strictly increasing in $x$, proving strict log-convexity of $\arcsin(e^{-x})$. On the other hand, for $r_d(t) = e^{-d|t|^\alpha}$ ($0 < \alpha < 1$), time scaling $t \mapsto t/d^{1/\alpha}$ gives $X_d(t) \stackrel{d}{=} X_1(d^{1/\alpha} t)$, so $\theta_\alpha(d) = d^{1/\alpha}\theta_\alpha(1)$ is strictly convex since $1/\alpha > 1$. Thus global concavity of $\theta(d)$ cannot follow from infinite divisibility or 2-/3-point log-convexity alone. $\square$

---

## 6. Theorem 5: Pure-Rational Certification of $M$ and Strict Sharpening of the Small-$d$ Valley Constant $C$

Recall from Zhang and Cui (2026) that the small-$d$ valley constant is $C = \ell / (4\sqrt{\pi})$, where
$$
\ell = \mathbb{E}\!\left[\inf_{v \in \mathbb{R}} F(v)\right], \qquad
F(v) = \int_{-\infty}^{\infty} R(v+z)\,\nu(dz),
$$
$R(t) = R^+(t)\mathbf{1}_{t\ge 0} + R^-(-t)\mathbf{1}_{t<0}$ consists of two independent 3D Bessel processes ($\operatorname{BES}(3)$) started at $0$, and $\nu$ is the symmetric probability measure with characteristic function $\widehat{\nu}(w) = \sqrt{\pi w / \sinh(\pi w)}$.

**Theorem 5.**
1. *(Exact $\operatorname{BES}(3)$ exponential-tilt identity).* *For independent standard 3D Gaussian vectors $X_1, X_2, Y_1, Y_2 \sim N(0, I_3)$, any $r \in [0, 1]$ with $s = \sqrt{1-r^2}$, and any $\beta > 0$,*
   $$
   k_\beta(r) := \mathbb{E}\!\left[\bigl(\|r X_1 + s Y_1\| - \|r X_2 + s Y_2\|\bigr)\bigl(e^{-\beta\|X_2\|^2/2} - e^{-\beta\|X_1\|^2/2}\bigr)\right]
   = 4\sqrt{\frac{2}{\pi}}\, (1+\beta)^{-3/2}\left(1 - \sqrt{1 - \frac{\beta r^2}{1+\beta}}\right).
   $$
2. *(Exact variational upper bound).* *For every $a > 0$, $t_0 > 0$, and $\beta > 0$,*
   $$
   \ell \le 2\sqrt{\frac{2}{\pi}}\, M(a) - \frac{1}{2}\int_0^\infty \sqrt{u}\, k_\beta\!\left(\sqrt{\frac{\min(u, t_0)}{\max(u, t_0)}}\right)\bigl(\nu(u-a) - \nu(u+a)\bigr)\,du,
   $$
   *where $M(a) - M(0) = \sqrt{\frac{2}{\pi}} \int_0^\infty \frac{(1 - \cos(a x^2))\,\widehat{\nu}(x^2)}{x^2}\,dx$.*
3. *(Pure-rational certification and strict sharpening).* *Using 100% pure-Python exact rational interval arithmetic (`fractions.Fraction`, zero floats), we certify:*
   - $0.877743 < M < 0.880700$, *yielding $C \ge M/(2\pi) > 0.139697 > 0.12066 > C_{\mathrm{pert}}$ independently of floating-point arithmetic;*
   - *At $(a, t_0, \beta) = (1/10, 3/2, 4/5)$, the strict improvement over the proposer's $v=0$ upper bound $C_0 = M/(\sqrt{2}\pi)$:*
     $$
     \ell - 2\sqrt{\frac{2}{\pi}}\,M \le -0.002076 < -0.002, \qquad
     C - \frac{M}{\sqrt{2}\,\pi} \le -0.000292 < -0.00029.
     $$
     *Combined with $M < 0.87921687$ (Zhang--Cui 2026), this strictly sharpens the upper bound to $C < 0.19761$ (below $0.197893$).*

### Proof

**Part 1.** By symmetry of $(X_1, Y_1)$ and $(X_2, Y_2)$,
$$
k_\beta(r) = 2\,\mathbb{E}[\|r X_1 + s Y_1\|]\,\mathbb{E}[e^{-\beta\|X_2\|^2/2}] - 2\,\mathbb{E}\!\left[\|r X_1 + s Y_1\|\, e^{-\beta\|X_1\|^2/2}\right].
$$
For $X \sim N(0, I_3)$, $\mathbb{E}[e^{-\beta\|X\|^2/2}] = (1+\beta)^{-3/2}$, and under the exponentially tilted measure $e^{-\beta\|x\|^2/2}(2\pi)^{-3/2} e^{-\|x\|^2/2}\,dx$, $X$ has law $(1+\beta)^{-3/2} \cdot N(0, (1+\beta)^{-1} I_3)$. Hence $r X_1 + s Y_1$ under this tilted measure is centered 3D Gaussian with isotropic variance $r^2/(1+\beta) + (1 - r^2) = 1 - \beta r^2/(1+\beta)$. Using $\mathbb{E}[\|Z\|] = 2\sqrt{2/\pi}$ for $Z \sim N(0, I_3)$ gives the stated closed form immediately.

**Part 2.** Since $\inf_{v \in \mathbb{R}} F(v) \le \min(F(-a), F(a)) = \frac{1}{2}(F(a) + F(-a) - |F(a) - F(-a)|)$, taking expectations gives $\ell \le 2\sqrt{2/\pi}\,M(a) - \frac{1}{2}\mathbb{E}[|D_a|]$ where
$$
D_a = F(a) - F(-a) = \int_0^\infty \bigl(R^+(u) - R^-(u)\bigr)\bigl(\nu(u-a) - \nu(u+a)\bigr)\,du.
$$
Because $\widehat{\nu}(w) = \prod_{n=1}^\infty (1 + w^2/n^2)^{-1/2}$, $\nu$ is the law of $\sqrt{V_0} Z$ with $V_0 = \sum_{n=1}^\infty \xi_n^2 / n^2$ and independent $Z \sim N(0, 1)$, so its density $\nu(u)$ is strictly decreasing on $[0, \infty)$ and $g_a(u) := \nu(u-a) - \nu(u+a) \ge 0$ for all $u \ge 0$. Set $h_\beta = e^{-\beta R^-(t_0)^2/(2t_0)} - e^{-\beta R^+(t_0)^2/(2t_0)} \in [-1, 1]$. Then $\mathbb{E}[|D_a|] \ge \mathbb{E}[D_a h_\beta]$. For each $u > 0$, $(R^+(u)/\sqrt{u}, R^+(t_0)/\sqrt{t_0})$ has the same joint law as $(\|r X_1 + s Y_1\|, \|X_1\|)$ with $r = \sqrt{\min(u,t_0)/\max(u,t_0)}$, so Part 1 and Tonelli's theorem yield the stated integral lower bound on $\mathbb{E}[|D_a|]$. The formula for $M(a) - M(0)$ follows directly from $\sqrt{|z+a|} - \sqrt{|z|} = (2\pi)^{-1/2}\int_0^\infty (\cos(wz) - \cos(w(z+a))) w^{-3/2}\,dw$ and symmetry of $\nu$.

**Part 3.** Because $g_a(u) \ge 0$ everywhere, replacing $\sqrt{u}\,k_\beta(r(u,t_0))$ by any nonnegative piecewise-constant step function $\phi(u) = \sum_{j=1}^K c_j \mathbf{1}_{[u_j, u_{j+1}]}(u) \le \sqrt{u}\,k_\beta(r(u,t_0))$ gives, via Fourier inversion $g_a(u) = \frac{2}{\pi}\int_0^\infty \sin(wa)\sin(wu)\widehat{\nu}(w)\,dw$ and integration over $[u_j, u_{j+1}]$, the single 1D integral lower bound
$$
\int_0^\infty \phi(u)\,g_a(u)\,du = \frac{2}{\pi} \int_0^\infty \frac{\sin(wa)}{w}\,\widehat{\nu}(w) \sum_{j=1}^K c_j\bigl(\cos(w u_j) - \cos(w u_{j+1})\bigr)\,dw.
$$
Evaluating $M$, $M(a)-M(0)$, and this 1D integral with exact rational interval arithmetic and elementary exponential tail bounds (`verify_certificate.py`) certifies all stated inequalities with zero floating-point operations. $\square$

---

## 7. References

- A. J. Bray, S. N. Majumdar, and G. Schehr, *Persistence and first-passage properties in non-equilibrium systems*, Adv. Phys. 62 (2013), 225--361, [arXiv:1304.1195](https://arxiv.org/abs/1304.1195).
- T. W. Burkhardt, *Semiflexible polymer in the half plane and statistics of the integral of a Brownian curve*, J. Phys. A: Math. Gen. 26 (1993), L1157, [doi:10.1088/0305-4470/26/22/005](https://doi.org/10.1088/0305-4470/26/22/005).
- A. Dembo and S. Mukherjee, *No zero-crossings for random polynomials and the heat equation*, Ann. Probab. 43 (2015), 85--118, [arXiv:1208.2382](https://arxiv.org/abs/1208.2382).
- H. J. Hilhorst, *Persistence exponent of the diffusion equation in $\epsilon$ dimensions*, Physica A 277 (2000), 124--135, [arXiv:cond-mat/9911138](https://arxiv.org/abs/cond-mat/9911138).
- J. Matuzas, *Smoothness and curvature of the diffusion persistence exponent*, Zenodo preprint (2026), [doi:10.5281/zenodo.25109913](https://doi.org/10.5281/zenodo.25109913).
- M. Poplavskyi and G. Schehr, *Exact persistence exponent for the $2d$-diffusion equation and related Kac polynomials*, Phys. Rev. Lett. 121 (2018), 150601, [arXiv:1806.11275](https://arxiv.org/abs/1806.11275).
- Ya. G. Sinai, *Distribution of some functionals of the integral of a random walk*, Theor. Math. Phys. 90 (1992), 219--241, [doi:10.1007/BF01036528](https://doi.org/10.1007/BF01036528).
- D. Slepian, *The one-sided barrier problem for Gaussian noise*, Bell Syst. Tech. J. 41 (1962), 463--501, [doi:10.1002/j.1538-7305.1962.tb02419.x](https://doi.org/10.1002/j.1538-7305.1962.tb02419.x).
- X. Zhang and Z. Cui, *Does the persistence cost of diffusion have diminishing increments?*, Physics Commons Issue #11131 materials, commit `e602c02f577bfed67da510098709b4f6724c6d4f` ([GitHub](https://github.com/DelicateNorman/diffusion-persistence-concavity/tree/e602c02f577bfed67da510098709b4f6724c6d4f)).
