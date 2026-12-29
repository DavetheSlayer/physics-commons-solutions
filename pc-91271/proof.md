# Certified Partial Progress on PC-91271: Global Wick-Rotated Volterra Contraction, Explicit Large-Opacity and Small-Abundance Thresholds, and the Collisionless Indicial Phase Transition

## 1. Problem Setup and Notation

Consider the radiation-dominated primordial gravitational-wave integro-differential equation (PC-91271 / Issue #11399) for parameters $0 < f \le 1$, $0 < p \le 1$, and $a \ge 0$:
$$
x^2 h_a''(x) + 2 x h_a'(x) + x^2 h_a(x)
= -24 f \int_0^x K(x - v)\, e^{-a(v^{-p} - x^{-p})} h_a'(v)\,dv,
\tag{1}
$$
with regular initial conditions $h_a(0) = 1$, $h_a'(x) = O(x)$ as $x \to 0^+$, and anisotropic-stress memory kernel
$$
K(t) = \frac{1}{16} \int_{-1}^1 (1 - \mu^2)^2 \cos(\mu t)\,d\mu
     = \frac{(3 - t^2)\sin t - 3 t \cos t}{t^5}.
\tag{2}
$$
The late-time complex amplitude $Z_a \in \mathbb{C}$ and tensor power $\mathcal{P}_a \ge 0$ are defined by
$$
x h_a(x) = \Re(Z_a)\sin x + \Im(Z_a)\cos x + o(1) \quad (x \to +\infty),
\qquad \mathcal{P}_a = |Z_a|^2.
\tag{3}
$$
The baseline $a = 0$ has real amplitude $Z_0 = Z_0(f) \in (0, 1)$ and power $\mathcal{P}_0 = Z_0(f)^2$. The open question asks whether $\mathcal{P}_a \ge \mathcal{P}_0$ holds for all $(f, p, a) \in (0, 1] \times (0, 1] \times (0, \infty)$.

### Summary of Main Theorems

We prove four theorems below. The standalone pure-stdlib integer/rational-interval checker `verify_certificate.py` verifies the algebraic identities and numerical inequalities used in these proofs (378 theorem checks + 13 adversarial negative controls = 391 total, zero floating-point literals or references).

- **Theorem 1 (Global Wick-Rotated Volterra Contraction & Exact $Z_0(f)$ Enclosures).** On the negative imaginary axis $x = -i t$ ($t > 0$), the scaled derivative $g_a(t) = 2 t e^{-t} \frac{d}{dt} h_a(-i t)$ solves $(I + \mathcal{Q}_a) g_a = g_{\mathrm{free}}$ with $\lim_{t\to\infty} g_a(t) = Z_a$ (Lemma 2.0 and Lemma 2.1(1)). The collisionless operator $\mathcal{Q}_0$ has strictly positive kernel and exact operator norm
  $$
  \|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = \frac{5}{9} f \le \frac{5}{9} < 1 \qquad \forall f \in (0, 1],
  $$
  and for every $(f, p, a) \in (0, 1] \times (0, 1] \times [0, \infty)$,
  $$
  \|\mathcal{Q}_a\|_{g_{\mathrm{free}}} \le \frac{5}{9} f \le \frac{5}{9} < 1,
  \qquad
  \|\mathcal{Q}_a\|_{w_1} \le \frac{5}{6} f \le \frac{5}{6} < 1,
  $$
  where $w_1(t) = g_{\mathrm{free}}(t)(3 + t^{-1})$. Consequently, $g_0(t) > 0$ for all $t > 0$, $|g_a(t)| \le (1 - \frac{5}{9} f)^{-1} g_{\mathrm{free}}(t)$ uniformly, and
  $$
  1 - \frac{5}{9} f \le Z_0(f) \le 1 - \frac{5}{9} f + \frac{25}{81} f^2,
  \qquad 1 - Z_0(f) \ge \frac{20}{81} f \qquad \forall f \in (0, 1].
  $$
- **Theorem 2 (Explicit Uniform-in-$f$ Large-Opacity Resolution for All $0 < p \le 1$).** For every $0 < f \le 1$ and every $0 < p \le 1$ (including the critical exponent $p = 1$), $\mathcal{P}_a > \mathcal{P}_0$ holds unconditionally whenever
  $$
  a \ge \frac{228}{p} \left( \frac{2 \cdot 18^p}{15 p} + \frac{97}{100} \right).
  $$
  In particular, at $p = 1$, $a \ge 660$ implies $\mathcal{P}_a > \mathcal{P}_0$ for all $0 < f \le 1$; at $p = 1/2$, $a \ge 960$ implies $\mathcal{P}_a > \mathcal{P}_0$ for all $0 < f \le 1$.
- **Theorem 3 (Explicit Small-Abundance Resolution for All $0 < p < 1$, All $a > 0$, and Critical $p = 1$, $a \ge 1$).**
  - **(3a)** For every $0 < p < 1$, every $a > 0$, and every
    $$
    0 < f \le \frac{1}{64} \, 4^{-p} (2^p - 1) \cos\!\left(\frac{\pi p}{2}\right),
    $$
    we have $\Re(Z_a) > Z_0(f) > 0$ and hence $\mathcal{P}_a > \mathcal{P}_0$.
  - **(3b)** At the critical exponent $p = 1$, for every $a \ge 1$ and every $0 < f \le \frac{1}{3000}$, we have $\Re(Z_a) > Z_0(f) > 0$ and hence $\mathcal{P}_a > \mathcal{P}_0$.
- **Theorem 4 (Exact Collisionless Indicial Phase Transition at $f_{\mathrm{crit}} = \frac{5}{32}$ and $2 \times 2$ Volterra Barrier).** The collisionless equation has small-$t$ indicial polynomial $r^2 + r + \frac{8f}{5} = 0$ with exact discriminant $1 - \frac{32f}{5}$, transitioning from real roots ($0 < f \le \frac{5}{32}$) to complex-conjugate roots $-\frac{1}{2} \pm i \omega(f)$ ($\frac{5}{32} < f \le 1$, including the physical neutrino abundance $f = 0.40523$). The transition concerns these roots only; it does not establish that an adjoint Green's function oscillates (see the heuristic remark in Section 6). Moreover, an explicit $2 \times 2$ Volterra matrix witness with $\|Q_0\|_\infty = \frac{1}{2} < \frac{5}{9}$ and $|E_{ij}| = 1$ achieves $Z_a = \frac{8}{15} < \frac{16}{25} = Z_0$, proving that $|E_a| \le 1$ and $\|\mathcal{Q}_0\| \le \frac{5}{9}$ alone do not force $|Z_a| \ge Z_0$ without using the multiplicative/oscillatory structure of $E_a$.

---

## 2. Wick-Rotated Volterra Formulation

Set $z = e^{-i\theta} t$ ($t > 0$, $\theta \in [0, \pi/2]$) in the closed fourth quadrant $\overline{Q_4} \setminus \{0\}$. For $0 < p \le 1$, the principal branch of $z^{-p}$ satisfies $\Re(z^{-p}) = t^{-p} \cos(p\theta) \ge t^{-p} \cos(\pi p/2) \ge 0$. Hence for $0 < s < t$,
$$
E_a(e^{-i\theta} s, e^{-i\theta} t) := \exp\!\big(-a e^{i p \theta}(s^{-p} - t^{-p})\big)
\quad \text{satisfies} \quad
|E_a(e^{-i\theta} s, e^{-i\theta} t)| = e^{-a\cos(p\theta)(s^{-p} - t^{-p})} \le 1.
\tag{4}
$$
On the negative imaginary ray $x = -i t$ ($\theta = \pi/2$), define $H_a(t) := h_a(-i t)$ and $U_a(t) := t H_a(t)$. Since $x \frac{d}{dx} = t \frac{d}{dt}$, $x^2 = -t^2$, and $h_a'(v)\,dv = H_a'(s)\,ds$, Eq. (1) transforms to
$$
U_a''(t) - U_a(t) = F_a(t) := -\frac{24 f}{t} \int_0^t K(-i(t - s))\, E_a(-i s, -i t)\, H_a'(s)\,ds,
\qquad U_a(0) = 0, \quad U_a'(0) = 1.
\tag{5}
$$
Variation of parameters gives $U_a(t) = \sinh t + \int_0^t \sinh(t - \tau) F_a(\tau)\,d\tau$. Dividing by $t$ and differentiating in $t$ (the boundary term at $\tau = t$ vanishes because $\sinh(0) = 0$) yields
$$
H_a'(t) = J(t) - 24 f \int_0^t \frac{t\cosh(t - \tau) - \sinh(t - \tau)}{t^2 \tau}
          \int_0^\tau K(-i(\tau - s))\, E_a(-i s, -i \tau)\, H_a'(s)\,ds\,d\tau,
\tag{6}
$$
where $J(t) := \frac{d}{dt}\left(\frac{\sinh t}{t}\right) = \frac{t\cosh t - \sinh t}{t^2} = \int_0^1 \nu \sinh(\nu t)\,d\nu > 0$.

Now introduce the exponentially scaled variables
$$
g_a(t) := 2 t e^{-t} H_a'(t), \qquad
g_{\mathrm{free}}(t) := 2 t e^{-t} J(t) = \frac{(t - 1) + (t + 1) e^{-2t}}{t},
\tag{7}
$$
and the scaled positive kernel
$$
K_I(w) := e^{-w} K(-i w) = \frac{1}{16} \int_{-1}^1 (1 - \mu^2)^2 e^{-w} \cosh(\mu w)\,d\mu
       = \frac{(w^2 - 3w + 3) - (w^2 + 3w + 3) e^{-2w}}{2 w^5} > 0.
\tag{8}
$$
Substituting $H_a'(s) = \frac{e^s}{2 s} g_a(s)$ into (6) and multiplying by $2 t e^{-t}$ gives the pure Volterra integral equation of the second kind:
$$
g_a(t) + (\mathcal{Q}_a g_a)(t) = g_{\mathrm{free}}(t),
\tag{9}
$$
where
$$
(\mathcal{Q}_a g)(t) := 24 f \int_0^t M(t, \tau) \int_0^\tau K_I(\tau - s)\, E_a(-i s, -i \tau)\, \frac{g(s)}{s}\,ds\,d\tau,
\qquad
M(t, \tau) := \frac{(t - 1) + (t + 1) e^{-2(t - \tau)}}{2 t \tau} > 0.
\tag{10}
$$

#### Lemma 2.0 (Analytic Continuation and Uniform Sector Bounds for the Full Solution)
Fix $0 < f \le 1$, $0 < p \le 1$, and $a \ge 0$. Let
$$
\Sigma := \{z \in \mathbb{C} : z \ne 0,\ -\pi/2 \le \arg z \le 0\},
\qquad
\Sigma^{\circ} := \{z \in \mathbb{C} : z \ne 0,\ -\pi/2 < \arg z < 0\},
$$
with the branch of $z^{-p} = \exp(-p\,\mathrm{Log}\,z)$ that is real and positive on the positive real axis. The unique regular solution $h_a$ of (1) extends to a function holomorphic on $\Sigma^{\circ}$, and $h_a$ and $h_a'$ are continuous on $\Sigma$ (on the boundary rays, $h_a'$ denotes this continuous extension, which agrees with the derivative along the ray). The limits $h_a(z) \to 1$ and $h_a'(z) \to 0$ hold as $z \to 0$ in $\Sigma$. There is a constant $C = C(f, p, a) < \infty$, independent of $\arg z$, such that for every $z \in \Sigma$
$$
|h_a'(z)| \le C\,\frac{e^{|\Im z|}}{1 + |z|},
\qquad
|\mathcal{I}_a(z)| \le C\min\!\left(|z|,\ \frac{1}{|z|^2}\right),
\tag{10a}
$$
where
$$
\mathcal{I}_a(z) := \frac{e^{-iz}}{z}\int_0^z K(z-v)\,E_a(v,z)\,h_a'(v)\,dv,
\qquad E_a(v,z)=\exp\!\big(-a(v^{-p}-z^{-p})\big),
$$
the integral being taken along the straight segment from $0$ to $z$.

*Proof.* Write $\omega = e^{-i\theta}$ and $z = \omega t$, with $t > 0$ and $\theta \in [0, \pi/2]$. For $0 < \rho \le 1$,
$$
\left|\exp\!\big(-a(z\rho)^{-p}(\sigma^{-p}-1)\big)\right| \le 1 \qquad (0 < \sigma \le 1),
$$
because $(z\rho)^{-p} = (t\rho)^{-p}e^{ip\theta}$ and $\Re e^{ip\theta} = \cos(p\theta) \ge 0$. $K$ is entire, and (2) gives $|K(w)| \le e^{|w|}/15$ for all $w \in \mathbb{C}$.

**1. Construction and analyticity.** Since $x^2h'' + 2xh' = (x^2h')'$, integrating (1) once from $0$ and writing $h'(z) = z\,b(z)$ yields the equivalent system
$$
\begin{aligned}
h(w) &= 1 + w^2\int_0^1 u\,b(wu)\,du,\\
(\mathcal{T}b)(z) &= -\int_0^1 \rho^2 h(z\rho)\,d\rho
-24f\int_0^1\rho^2\int_0^1 K\!\big(z\rho(1-\sigma)\big)\,
\exp\!\big[-a(z\rho)^{-p}(\sigma^{-p}-1)\big]\,
\sigma\,b(z\rho\sigma)\,d\sigma\,d\rho .
\end{aligned}
\tag{10b}
$$
(Here the outer variable is $\zeta = z\rho$ and the inner one is $v = z\rho\sigma$, so that $v^{-p}-\zeta^{-p} = (z\rho)^{-p}(\sigma^{-p}-1)$.) Set $b_0 = 0$ and $b_{n+1} = \mathcal{T}b_n$. Then $b_1 = -1/3$. Suppose $b_n$ is holomorphic on $\Sigma^{\circ}$, continuous on $\Sigma$, and bounded on every bounded subset of $\Sigma$. The same holds for $b_{n+1}$. Indeed, continuity follows by dominated convergence, using $|\exp(\cdots)| \le 1$ and the bound on $K$. For holomorphy, integrate over any closed triangle in $\Sigma^{\circ}$: for each fixed $\rho, \sigma \in (0,1]$ the integrand is holomorphic in $z$, and Fubini's theorem and Morera's theorem give the claim.

For $0 < |z| \le 1/2$, $|K| \le e^{1/2}/15 < 2/15$ throughout the integrals. The difference of two values is therefore bounded by
$$
|\mathcal{T}b - \mathcal{T}\tilde b|(z)
\le \left(\frac{|z|^2}{2}\int_0^1\rho^4\,d\rho + 24f\cdot\frac{2}{15}\cdot\frac13\cdot\frac12\right)
\sup_{0<|w|\le 1/2}|b-\tilde b|
\le \left(\frac1{40}+\frac8{15}\right)\sup_{0<|w|\le 1/2}|b-\tilde b|
= \frac{67}{120}\sup_{0<|w|\le 1/2}|b-\tilde b| .
$$
Hence, with $\kappa = 67/120$ and $\varepsilon_n := \sup_{\Sigma,\ |z|\le 1/2}|b_n-b_{n-1}|$, we have $\varepsilon_n \le \frac13\kappa^{n-1}$ for $n \ge 1$. This uses causality: the value of $\mathcal{T}b$ at $z$ depends only on values at points $z\rho$ with $0 < \rho \le 1$.

Now fix $R \ge 1$ and consider $1/2 \le t = |z| \le R$. Let $\Delta = b-\tilde b$, $m(t) := \sup_{\Sigma,\ 0<|w|\le t}|\Delta(w)|$, and $L_R := e^R/15$. Changing to radial variables $\tau = t\rho$ and $v = \tau\sigma$, the modulus of the linear difference satisfies, for $t > 0$,
$$
\begin{aligned}
|\mathcal{T}b(z)-\mathcal{T}\tilde b(z)|
&\le \int_0^1\rho^2\left(\int_0^{t\rho}v\,m(v)\,dv\right)d\rho
+\frac{24fL_R}{t^3}\int_0^t\int_0^\tau v\,m(v)\,dv\,d\tau\\
&\le \int_0^t v\,m(v)\,dv+\frac{24fL_R}{t^2}\int_0^t v\,m(v)\,dv .
\end{aligned}
$$
Splitting at $1/2$, if $\epsilon := m(1/2)$, then for $1/2 \le t \le R$
$$
\int_0^t v\,m(v)\,dv \le \frac18\epsilon + R\int_{1/2}^t m(v)\,dv,
\qquad
\frac1{t^2}\int_0^t v\,m(v)\,dv \le \frac12\epsilon + 2\int_{1/2}^t m(v)\,dv .
$$
Thus with $C_R := 48L_R + R + 1$, the quantities $m_n(t) := \sup_{\Sigma,\ 0<|w|\le t}|b_n-b_{n-1}|$ satisfy, for $1/2 \le t \le R$,
$$
m_{n+1}(t) \le \varepsilon_{n+1}+C_R\varepsilon_n+C_R\int_{1/2}^t m_n(v)\,dv .
$$
The partial sums $\mathcal{S}_N(t) := \sum_{n=1}^N m_n(t)$ consequently obey
$$
\mathcal{S}_N(t)\le \frac13+\sum_{n\ge1}\left(\varepsilon_{n+1}+C_R\varepsilon_n\right)+C_R\int_{1/2}^t\mathcal{S}_N(v)\,dv .
$$
Gronwall's inequality bounds $\mathcal{S}_N$ independently of $N$. Since $R$ is arbitrary, $b_n$ converges uniformly on every bounded subset of $\Sigma$ to a fixed point $b$ of $\mathcal{T}$, holomorphic on $\Sigma^{\circ}$ and continuous on $\Sigma$. Define $h_a$ by (10b). Differentiating $h_a(\omega t) = 1+\omega^2\int_0^t s\,b(\omega s)\,ds$ along rays shows that $h_a'(z)=z\,b(z)$ in the sense stated. Substituting back and differentiating $z^3b(z)$ along each ray recovers (1). Boundedness of $b$ near $0$ gives $h_a(z)=1+O(|z|^2)$ and $h_a'(z)=O(|z|)$.

On the positive axis, any regular solution with $h(0)=1$ and $h'(x)=O(x)$ has $x^2h'(x)\to0$, hence satisfies (10b). By the contraction it agrees with $h_a$ on $(0,1/2]$. The difference beyond $1/2$ satisfies $m(t)\le C_R\int_{1/2}^tm(v)\,dv$, so Gronwall's inequality gives uniqueness on every $(0,R]$. All iterates are real on the positive axis, so $h_a$ is real there. Taking $\theta=\pi/2$, this identifies the function used in (5)-(10) with the continuation of the physical solution.

**2. Kernel estimate.** For $w\in\Sigma\cup\{0\}$,
$$
\left|e^{-iw}K(w)\right|\le 56\,(1+|w|)^{-3}.
\tag{10c}
$$
For $w\ne0$, the closed form in (2) gives
$$
e^{-iw}K(w)=\frac1{w^5}\left[
\frac{3-w^2}{2i}-\frac{3w}{2}
+e^{-2iw}\left(-\frac{3-w^2}{2i}-\frac{3w}{2}\right)\right].
$$
Here $|e^{-2iw}|=e^{2\Im w}\le1$. If $|w|\ge1$, the modulus is at most $(|w|^2+3|w|+3)/|w|^5\le7/|w|^3\le56/(1+|w|)^3$. If $|w|\le1$, it is at most $e^2/15<1\le8/(1+|w|)^3$; the case $w=0$ follows directly from $K(0)=1/15$.

**3. Scaled equations along each ray.** Fix $\theta$ and put $H(t):=h_a(\omega t)$ and $U(t):=tH(t)$. Since $z(Y''+Y)=z^2h''+2zh'+z^2h$ for $Y=zh$, and $Y(\omega t)=\omega U(t)$, equation (1) becomes
$$
U''(t)+\omega^2U(t)=F_\theta(t):=-\frac{24f}{t}\int_0^tK\big(\omega(t-s)\big)E_a(\omega s,\omega t)H'(s)\,ds .
$$
Near $t=0$, $H'(t)=O(t)$ and $F_\theta(t)=O(t)$, while $U(t)\to0$ and $U'(t)=H(t)+tH'(t)\to1$. Define
$$
\mathcal{A}_\theta(t):=e^{-i\omega t}\big(U'+i\omega U\big),
\qquad
\mathcal{B}_\theta(t):=e^{i\omega t}\big(U'-i\omega U\big).
$$
Differentiating gives
$$
\mathcal{A}_\theta(t)=1+\int_0^t e^{-i\omega\tau}F_\theta(\tau)\,d\tau,
\qquad
\mathcal{B}_\theta(t)=1+\int_0^t e^{i\omega\tau}F_\theta(\tau)\,d\tau .
$$
Solving for $U$ and $U'$,
$$
U'=\frac{e^{iz}\mathcal{A}_\theta+e^{-iz}\mathcal{B}_\theta}{2},
\qquad
U=\frac{e^{iz}\mathcal{A}_\theta-e^{-iz}\mathcal{B}_\theta}{2i\omega}.
$$
Therefore, with $q_\theta(t):=e^{-i\omega t}H'(t)$ and $\widetilde{\mathcal B}_\theta(t):=e^{-2i\omega t}\mathcal B_\theta(t)$,
$$
2t\,q_\theta(t)
=\mathcal A_\theta(t)\left(1-\frac1{iz}\right)
+\widetilde{\mathcal B}_\theta(t)\left(1+\frac1{iz}\right),
\tag{10d}
$$
$$
\widetilde{\mathcal B}_\theta(t)
=e^{-2i\omega t}+\int_0^t e^{-2i\omega(t-\tau)}\,e^{-i\omega\tau}F_\theta(\tau)\,d\tau .
$$
The factors $e^{-2i\omega(t-\tau)}$ for $0\le\tau\le t$ have modulus $\exp(-2\sin\theta\,(t-\tau))\le1$.

**4. Gronwall estimate uniform in the angle.** Set
$$
N_\theta(t):=e^{-i\omega t}\int_0^tK\big(\omega(t-s)\big)E_a(\omega s,\omega t)H'(s)\,ds
=\int_0^t e^{-i\omega(t-s)}K\big(\omega(t-s)\big)E_a(\omega s,\omega t)q_\theta(s)\,ds .
$$
Then $|e^{-i\omega t}F_\theta(t)|=24f\,|N_\theta(t)|/t$ and $|\mathcal I_a(\omega t)|=|N_\theta(t)|/t$. By (4) and (10c),
$$
|N_\theta(t)|\le56\int_0^t(1+t-s)^{-3}|q_\theta(s)|\,ds .
$$
Let
$$
\mathfrak M(t):=\sup_{\theta\in[0,\pi/2]}\ \sup_{0<s\le t}(1+s)|q_\theta(s)|,
$$
which is finite for each $t$ by step 1, and let $B_1<\infty$ be a bound for $|b|$ on $\Sigma\cap\{|z|\le1\}$, so that $|q_\theta(s)|\le B_1s$ for $0<s\le1$. For $0<t\le1$,
$$
|N_\theta(t)|\le28B_1t^2,\qquad |\mathcal I_a(\omega t)|\le28B_1t .
$$
For every $t>0$, the inequalities $(1+t)\le(1+t-s)(1+s)$ and $\int_0^\infty(1+u)^{-2}du=1$ give
$$
|N_\theta(t)|\le\frac{56\,\mathfrak M(t)}{1+t}\int_0^t(1+t-s)^{-2}\,ds
\le\frac{56\,\mathfrak M(t)}{1+t}.
$$
For $t\ge1$, (10d) and $1+t\le2t$ imply
$$
\begin{aligned}
(1+t)|q_\theta(t)|
&\le 2t|q_\theta(t)|
\le2\big(|\mathcal A_\theta(t)|+|\widetilde{\mathcal B}_\theta(t)|\big)
\le4+96\int_0^t\frac{|N_\theta(\tau)|}{\tau}\,d\tau\\
&\le4+2688B_1+5376\int_1^t\frac{\mathfrak M(\tau)}{\tau^2}\,d\tau .
\end{aligned}
$$
The right-hand side increases with $t$. Enlarging the constant by $\mathfrak M(1)$ to cover $0<s\le1$, we obtain
$$
\mathfrak M(t)\le C_0+5376\int_1^t\frac{\mathfrak M(\tau)}{\tau^2}\,d\tau,
\qquad C_0:=\mathfrak M(1)+4+2688B_1 .
$$
By Gronwall's inequality,
$$
\mathfrak M(t)\le C_0\exp\left(5376\int_1^t\tau^{-2}\,d\tau\right)\le C_0e^{5376}=:C_*.
$$
Since $|h_a'(z)|=e^{|\Im z|}|q_\theta(t)|$, this proves the first bound in (10a), and $|\mathcal I_a(z)|\le56C_*/[t(1+t)]$ for all $t>0$. Combining with the small-$t$ estimate proves the second bound. $\square$

### Lemma 2.1 (Amplitude Extraction and Elementary Kernel Identities)
1. **Amplitude limit:** By Lemma 2.0, $\mathcal I_a$ is holomorphic on $\Sigma^{\circ}$ and continuous on $\Sigma$. On the positive real axis, $\theta=0$, $Y=xh_a$ is real, and
   $$
   \mathcal A_0(x)=e^{-ix}(Y'+iY),\qquad \mathcal B_0(x)=\overline{\mathcal A_0(x)},\qquad
   \mathcal A_0'(x)=-24f\,\mathcal I_a(x).
   $$
   By (10a), $\mathcal I_a$ is absolutely integrable on $(0,\infty)$, so $\mathcal A_0(x)$ converges to $1-24f\int_0^\infty\mathcal I_a(x)\,dx$. Since
   $$
   Y(x)=\frac{e^{ix}\mathcal A_0(x)-e^{-ix}\overline{\mathcal A_0(x)}}{2i},
   $$
   passing to the limit and comparing with (3) (the two coefficients of $\sin x$ and $\cos x$ in such an expansion are unique) gives
   $$
   Z_a=1-24f\int_0^\infty\mathcal I_a(x)\,dx.
   $$

   Integrate $\mathcal I_a$ over the quarter-annulus $0<\varepsilon\le|z|\le R$, $-\pi/2\le\arg z\le0$. The integral over its boundary is zero. To see this, apply Cauchy's theorem to the reduced contours with radii $\varepsilon+\eta$, $R-\eta$ and angles $-\eta$, $-\pi/2+\eta$, which lie in $\Sigma^{\circ}$, and let $\eta\to0^+$; uniform continuity of $\mathcal I_a$ on the closed quarter-annulus gives the limit. By (10a),
   $$
   \left|\int_{|z|=R,\ z\in\Sigma}\mathcal I_a(z)\,dz\right|\le\frac{\pi}{2}\frac{C}{R}\longrightarrow0,
   \qquad
   \left|\int_{|z|=\varepsilon,\ z\in\Sigma}\mathcal I_a(z)\,dz\right|\le\frac{\pi}{2}C\varepsilon^2\longrightarrow0.
   $$
   The bound in (10a) also gives absolute convergence on the negative imaginary ray. Therefore
   $$
   \int_0^\infty\mathcal I_a(x)\,dx=-i\int_0^\infty\mathcal I_a(-i\tau)\,d\tau.
   $$
   On that ray, $H_a'(s)=e^sg_a(s)/(2s)$, and
   $$
   -24f\,(-i)\mathcal I_a(-i\tau)
   =-\frac{12f}{\tau}\int_0^\tau K_I(\tau-s)\,E_a(-is,-i\tau)\,\frac{g_a(s)}{s}\,ds.
   $$
   The same quantity equals $e^{-\tau}F_a(\tau)$, so $\mathcal A_{\pi/2}(\infty)=Z_a$. On $\theta=\pi/2$, (10d) reads
   $$
   g_a(t)=\mathcal A_{\pi/2}(t)\left(1-\frac1t\right)
   +\widetilde{\mathcal B}_{\pi/2}(t)\left(1+\frac1t\right).
   $$
   The second term tends to zero: $e^{-2t}\to0$, and splitting the remaining integral at $t/2$,
   $$
   \left|\int_0^t e^{-2(t-\tau)}e^{-\tau}F_a(\tau)\,d\tau\right|
   \le e^{-t}\int_0^{t/2}e^{-\tau}|F_a(\tau)|\,d\tau
   +\int_{t/2}^\infty e^{-\tau}|F_a(\tau)|\,d\tau\longrightarrow0,
   $$
   because $e^{-\tau}F_a(\tau)$ is absolutely integrable. Hence
   $$
   Z_a = 1 - 12 f \int_0^\infty \frac{1}{\tau} \int_0^\tau K_I(\tau - s)\, E_a(-i s, -i \tau)\, \frac{g_a(s)}{s}\,ds\,d\tau
       = \lim_{t \to \infty} g_a(t).
   \tag{11}
   $$
   This rotation applies to the full solution $h_a$ for every $0<f\le1$, $0<p\le1$ and $a\ge0$. The decay of $K$ in the fourth quadrant was used by the proposers, Zhang and Cui, in the section "Small abundance at any fixed interaction strength" of their analysis ([pinned version](https://github.com/DelicateNorman/tensor-damping-overshoot/blob/dd0732332d129e65821e46ea4a3e49f16e8711b2/proof.md)); there the contour rotation concerns the first-order-in-$f$ term. The argument above establishes the continuation and the bounds needed for the full solution.
2. **Exact integral and monotonicity of $K_I$:** For all $w \ge 0$, $K_I(w)$ is strictly decreasing with $K_I(0) = \frac{1}{15}$,
   $$
   \int_0^\infty K_I(w)\,dw = \frac{1}{8} \int_0^1 (1 - \mu^2)^2 \cdot \frac{1}{1 - \mu^2}\,d\mu = \frac{1}{8} \cdot \frac{2}{3} = \frac{1}{12},
   \tag{12}
   $$
   and $K_I(w) \le \frac{1}{2 w^3}$ for all $w \ge 1$ (since $w^2 - 3w + 3 \le w^2$ for $w \ge 1$ and $(w^2 + 3w + 3)e^{-2w} > 0$).
3. **Monotonicity and bounds for $e^{-s} J(s)$:** For all $s > 0$,
   $$
   \frac{e^{-s} J(s)}{s} = \int_0^1 \nu^2 \int_{-1}^1 \frac{1}{2} e^{-(1 - u \nu) s}\,du\,d\nu
   $$
   is strictly decreasing in $s$ with limit $\frac{1}{3}$ at $s = 0^+$. Moreover, for all $s > 0$,
   $$
   0 < e^{-s} J(s) \le \min\!\left(\frac{s}{3}, \frac{1}{2 s}\right) \le \frac{1}{2},
   $$
   and for $s \ge 1$, $e^{-s} J(s) > \frac{s - 1}{2 s^2}$.
   *Proof:* $e^{-s} J(s) = s \cdot (e^{-s} J(s)/s) \le s/3$. Also $(s-1) + (s+1)e^{-2s} \le s \iff s + 1 \le e^{2s}$, true for all $s \ge 0$ since $e^{2s} \ge 1 + 2s \ge 1 + s$, giving $e^{-s} J(s) \le \frac{1}{2s}$. For $s > 0$, $\min(s/3, 1/(2s)) \le 1/\sqrt{6} < 1/2$. Finally $(s+1)e^{-2s} > 0$ gives $e^{-s} J(s) > (s-1)/(2s^2)$. $\square$
4. **Monotonicity of $\Phi(t, \tau) e^\tau$:** Define $\Phi(t, \tau) := \frac{t\cosh(t - \tau) - \sinh(t - \tau)}{t\cosh t - \sinh t}$ for $0 \le \tau \le t$. Then
   $$
   \Phi(t, \tau) e^\tau
   = \frac{(t - 1) + (t + 1) e^{-2(t - \tau)}}{(t - 1) + (t + 1) e^{-2 t}}
   = 1 + \frac{e^{2\tau} - 1}{\frac{t - 1}{t + 1} e^{2t} + 1}.
   \tag{13}
   $$
   Since $\frac{d}{dt}\left(\frac{t - 1}{t + 1} e^{2t}\right) = \frac{2 t^2}{(t + 1)^2} e^{2t} > 0$, $\Phi(t, \tau) e^\tau$ is strictly increasing in $\tau$ and strictly decreasing in $t$ on $0 < \tau < t$. On the diagonal $\tau = t$, $\Phi(t, t) e^t = \frac{2}{g_{\mathrm{free}}(t)}$ is strictly decreasing in $t$ because $g_{\mathrm{free}}'(t) = \frac{1 - (1 + 2t + 2t^2)e^{-2t}}{t^2} > 0$ for all $t > 0$.

---

## 3. Proof of Theorem 1 (Global Contraction and Exact $Z_0(f)$ Enclosures)

### Theorem 1a (Exact Frullani Evaluation $\kappa_0 = \frac{5}{9}$)
Define
$$
\kappa_0 := \lim_{t \to \infty} \frac{(\mathcal{Q}_0 g_{\mathrm{free}})(t)}{f \, g_{\mathrm{free}}(t)}
          = 24 \int_0^\infty \frac{e^{-\tau}}{\tau} \int_0^\tau K(-i(\tau - s)) J(s)\,ds\,d\tau.
$$
Then $\kappa_0 = \frac{5}{9}$ exactly.

*Proof.* Substitute $K(-i w) = \frac{1}{8}\int_0^1 (1 - \mu^2)^2 \cosh(\mu w)\,d\mu$ and $J(s) = \int_0^1 \nu \sinh(\nu s)\,d\nu$. By Fubini's theorem (all integrands are positive), the inner $s$-integral evaluates to
$$
\int_0^\tau \cosh(\mu(\tau - s))\sinh(\nu s)\,ds = \frac{\nu(\cosh(\mu\tau) - \cosh(\nu\tau))}{\mu^2 - \nu^2}.
$$
Next, by Frullani's integral for $0 \le \mu, \nu < 1$,
$$
\int_0^\infty \frac{e^{-\tau}}{\tau} \big(\cosh(\mu\tau) - \cosh(\nu\tau)\big)\,d\tau
= \frac{1}{2} \log\!\left(\frac{1 - \nu^2}{1 - \mu^2}\right).
$$
Hence
$$
\kappa_0 = \frac{3}{2} \int_0^1 \int_0^1 (1 - \mu^2)^2 \nu^2 \, \frac{\log(1 - \nu^2) - \log(1 - \mu^2)}{\mu^2 - \nu^2}\,d\mu\,d\nu.
$$
Expand $\frac{\log(1 - \nu^2) - \log(1 - \mu^2)}{\mu^2 - \nu^2} = \sum_{n=1}^\infty \frac{1}{n} \sum_{k=0}^{n-1} \mu^{2k} \nu^{2(n-1-k)}$ and integrate term-by-term (all terms are nonnegative): using $\int_0^1 (1-\mu^2)^2 \mu^{2k}\,d\mu = \frac{8}{(2k+1)(2k+3)(2k+5)}$ and $\int_0^1 \nu^{2m+2}\,d\nu = \frac{1}{2m+3}$ (with $m = n - 1 - k \ge 0$),
$$
\kappa_0 = 12 \sum_{k=0}^\infty \frac{1}{(2k+1)(2k+3)(2k+5)} S_k,
\qquad S_k := \sum_{m=0}^\infty \frac{1}{(k + m + 1)(2m + 3)}.
$$
For every $k \ge 0$, partial fractions give
$$
S_k = \frac{2}{2k - 1} \sum_{m=0}^\infty \left(\frac{1}{2m + 3} - \frac{1}{2m + 2k + 2}\right)
    = \frac{2}{2k - 1} \left(\log 2 - 1 + \frac{1}{2} H_k\right),
$$
where $H_k = \sum_{j=1}^k \frac{1}{j}$ ($H_0 = 0$). Set $a_k := \frac{1}{(2k+1)(2k+3)(2k+5)}$ (with $a_{-1} = -\frac{1}{3}$). Using the exact telescoping identity $\frac{6}{(2k-1)(2k+1)(2k+3)(2k+5)} = a_{k-1} - a_k$:
1. Constant part:
   $$
   s_C = 24(\log 2 - 1) \cdot \frac{1}{6} \sum_{k=0}^\infty (a_{k-1} - a_k) = 4(\log 2 - 1) a_{-1} = -\frac{4}{3} \log 2 + \frac{4}{3}.
   $$
2. Harmonic part (by summation by parts, since $a_k H_k \to 0$):
   $$
   s_H = 12 \cdot \frac{1}{6} \sum_{k=1}^\infty (a_{k-1} - a_k) H_k = 2 \sum_{k=1}^\infty \frac{a_{k-1}}{k}
       = 2 \sum_{k=1}^\infty \frac{1}{k(2k-1)(2k+1)(2k+3)}.
   $$
   By exact partial fractions,
   $$
   \frac{1}{k(2k-1)(2k+1)(2k+3)} = -\frac{1}{3k} + \frac{1}{4(2k-1)} + \frac{1}{2(2k+1)} - \frac{1}{12(2k+3)}.
   $$
   Summing $k = 1, \dots, N$ and letting $N \to \infty$ (using $\sum_{k=1}^N (\frac{1}{2k-1} - \frac{1}{2k}) \to \log 2$) yields
   $$
   \sum_{k=1}^\infty \frac{1}{k(2k-1)(2k+1)(2k+3)} = \frac{2}{3} \log 2 - \frac{1}{2} + \frac{1}{9} = \frac{2}{3} \log 2 - \frac{7}{18},
   $$
   so $s_H = \frac{4}{3} \log 2 - \frac{7}{9}$.

Adding $s_C + s_H$, the $\log 2$ terms cancel identically and $\kappa_0 = \frac{4}{3} - \frac{7}{9} = \frac{5}{9}$. $\square$

### Theorem 1b (Global $g_{\mathrm{free}}$-Contraction $\|\mathcal{Q}_a\|_{g_{\mathrm{free}}} \le \|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = \frac{5}{9} f$)
For $g \in C((0, \infty), \mathbb{C})$ define $\|g\|_{g_{\mathrm{free}}} := \sup_{t > 0} \frac{|g(t)|}{g_{\mathrm{free}}(t)}$. Since $|E_a(-i s, -i \tau)| \le 1$ for all $0 < p \le 1$ and $a \ge 0$, we have $|Q_a(t, s)| \le Q_0(t, s)$ pointwise, hence $\|\mathcal{Q}_a\|_{g_{\mathrm{free}}} \le \|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = f \sup_{t > 0} R(t)$, where
$$
R(t) := \frac{(\mathcal{Q}_0 g_{\mathrm{free}})(t)}{f\, g_{\mathrm{free}}(t)}
      = 24 \int_0^t \Phi(t, \tau) \frac{F(\tau)}{\tau}\,d\tau,
\qquad F(\tau) := \int_0^\tau K(-i(\tau - s)) J(s)\,ds.
$$
We prove $R(t) < \frac{5}{9}$ for all $t > 0$ (hence $\sup_{t>0} R(t) = \lim_{t\to\infty} R(t) = \frac{5}{9}$) in three disjoint regimes:

1. **Small $t \in (0, 1/2]$ (analytic):** For $0 < s < \tau < t \le 1/2$, we have $K(-i(\tau - s)) \le \frac{1}{15}\cosh(\tau - s) \le \frac{1}{15}\cosh t$ and $J(s) \le \frac{s}{3}\cosh s \le \frac{s}{3}\cosh t$ (since $\frac{2n}{(2n+1)!} \le \frac{1}{3(2n-2)!}$ for all $n \ge 1$), giving $F(\tau) \le \frac{\tau^2}{90} \cosh^2 t$. Likewise, $t\cosh(t-\tau) - \sinh(t-\tau) = \tau\cosh(t-\tau) + (t-\tau)\cosh(t-\tau) - \sinh(t-\tau) \le (\tau + \frac{(t-\tau)^3}{3})\cosh t$, while $t\cosh t - \sinh t \ge \frac{t^3}{3}$. Integrating over $\tau \in [0, t]$ yields
   $$
   R(t) \le \frac{4}{15} \cosh^3(t)\left(1 + \frac{t^2}{20}\right)
        \le \frac{4}{15} \cosh^3\!\left(\frac{1}{2}\right) \cdot \frac{81}{80}
        \in [0.387131, 0.387132] < \frac{5}{9}.
   $$
2. **Compact interval $t \in [1/2, 15]$ (certified dyadic interval arithmetic):** Using Lemma 2.1(4), on a graded exact dyadic partition of $[0, 15]$ (144 cells: step $1/32$ on $[0, 1/2]$, $1/16$ on $[1/2, 2]$, $1/8$ on $[2, 15]$, with $M_u = 64$ subintervals for the inner integral), `verify_certificate.py` certifies $R(t) \le 0.544477 < \frac{5}{9}$ on every subinterval of $[1/2, 15]$.
3. **Analytic tail $t \ge 15$:** Using $\kappa_0 = 24 \int_0^\infty e^{-\tau} \frac{F(\tau)}{\tau}\,d\tau = \frac{5}{9}$ and (13),
   $$
   R(t) - \frac{5}{9} = 24\big(\mathrm{LHS}(t) - \mathrm{RHS}(t)\big),
   $$
   where $\mathrm{LHS}(t) = \frac{2(t+1)}{(t-1)e^{2t} + (t+1)} \int_0^t \sinh(\tau) \frac{F(\tau)}{\tau}\,d\tau$ and $\mathrm{RHS}(t) = \int_t^\infty e^{-\tau} \frac{F(\tau)}{\tau}\,d\tau$.
   - *Upper bound on $\mathrm{LHS}(t)$:* By Lemma 2.1(2)–(3), $e^{-\tau} F(\tau) \le \frac{1}{12}\cdot\frac{1}{2} = \frac{1}{24}$ for all $\tau > 0$; and for $\tau \ge 2$, splitting at $s = \tau/2$ gives $e^{-\tau} F(\tau) \le \frac{4}{\tau^3}\cdot\frac{\tau}{4} + \frac{1}{\tau}\cdot\frac{1}{12} = \frac{1}{12\tau} + \frac{1}{\tau^2}$. Using $\sinh(\tau) \le \frac{1}{2} e^\tau$ and splitting $\int_0^t$ at $\tau = t/2$ gives
     $$
     t \cdot \mathrm{LHS}(t) \le \frac{2(t + 1)}{t - 1} \left(\frac{t}{96} e^{-t} + \frac{1}{12 t} + \frac{2}{t^2}\right),
     $$
     which is strictly decreasing for $t \ge 15$.
   - *Lower bound on $\mathrm{RHS}(t)$:* For $\tau \ge 4$, integrating over $s \in [\tau/2, \tau]$ and using Lemma 2.1(2)–(3) gives $e^{-\tau} F(\tau) \ge \frac{\tau - 1}{2\tau^2}(\frac{1}{12} - \frac{1}{\tau^2})$, so for all $t \ge 4$,
     $$
     t \cdot \mathrm{RHS}(t) \ge \frac{1}{2} \left(1 - \frac{1}{t}\right)\left(\frac{1}{12} - \frac{1}{t^2}\right),
     $$
     which is strictly increasing for $t \ge 15$.
   At $t = 15$, `verify_certificate.py` certifies $15 \cdot \mathrm{LHS}_{\mathrm{ub}}(15) < 15 \cdot \mathrm{RHS}_{\mathrm{lb}}(15)$, proving $R(t) < \frac{5}{9}$ for all $t \ge 15$. $\square$

### Theorem 1c (Global $w_1$-Contraction $\|\mathcal{Q}_a\|_{w_1} \le \frac{5}{6} f$)
Define the $p$-independent weight $w_1(t) := g_{\mathrm{free}}(t)(3 + t^{-1})$. Then $\|\mathcal{Q}_a\|_{w_1} \le \|\mathcal{Q}_0\|_{w_1} = f \sup_{t > 0} R_{w_1}(t) \le \frac{5}{6} f < 1$ for all $(f, p, a) \in (0, 1] \times (0, 1] \times [0, \infty)$, where $R_{w_1}(t) = \frac{3 R(t) + R_{\mathrm{inv}}(t)}{3 + 1/t}$ and $R_{\mathrm{inv}}(t) := \frac{1}{f\,g_{\mathrm{free}}(t)} (\mathcal{Q}_0(g_{\mathrm{free}}/s))(t)$.

*Proof.*
1. **Small $t \in (0, 1/2]$:** The same elementary bounds as in Theorem 1b give $R_{\mathrm{inv}}(t) \le \frac{4}{5 t}\cosh^3(t)(1 + \frac{t^2}{6})$, hence
   $$
   R_{w_1}(t) \le \frac{4}{5} \cosh^3(t) \cdot \frac{1 + t + t^2/6 + t^3/20}{1 + 3t}.
   $$
   Since $(1+t)/(1+3t)$ is decreasing in $t$, checking 4 subintervals of $[0, 1/2]$ in `verify_certificate.py` certifies $R_{w_1}(t) \le 0.821135 < \frac{5}{6}$.
2. **Compact interval $t \in [1/2, 15]$:** The combined dyadic interval pass certifies $R_{w_1}(t) \le 0.745552 < \frac{5}{6}$ on all cells of $[1/2, 15]$.
3. **Analytic tail $t \ge 15$:** Since $R(t) < \frac{5}{9}$, we have $R_{w_1}(t) < \frac{5}{9} + \frac{1}{3} R_{\mathrm{inv}}(t)$, so $R_{\mathrm{inv}}(t) < \frac{5}{6}$ suffices. Splitting $\Phi(t, \tau) e^\tau = 1 + \frac{2(t+1)\sinh\tau}{(t-1)e^{2t}+(t+1)}$:
   - The first part is bounded by $\kappa_1^{\mathrm{inv}} := 24 \int_0^\infty \frac{1}{\tau} \int_0^\tau K_I(\tau - s) \frac{e^{-s} J(s)}{s}\,ds\,d\tau$. On $[0, 15]$ the dyadic sum gives $\le 0.6525$; on $[15, \infty)$, splitting at $s = \tau/2$ yields $e^{-\tau} F_{\mathrm{inv}}(\tau) \le \frac{5}{6\tau^2}$, whose integral $24 \int_{15}^\infty \frac{5}{6\tau^3}\,d\tau = \frac{2}{45}$, certifying $\kappa_1^{\mathrm{inv}} \le 0.696907 < \frac{11}{15}$.
   - The $\Phi$-excess for $t \ge 15$ is bounded by $\frac{48(t+1)}{t-1}(\frac{1}{180} e^{-t} + \frac{5}{3 t^3})$ (strictly decreasing for $t \ge 15$), which at $t = 15$ yields $R_{\mathrm{inv}}(t) \le 0.723997 < \frac{5}{6}$. $\square$

### Corollary 1d (Positivity of $g_0$ and Two-Sided Rational Bounds on $Z_0(f)$)
For all $f \in (0, 1]$:
1. From $(I - \mathcal{Q}_0^2) g_0 = (I - \mathcal{Q}_0) g_{\mathrm{free}} \ge (1 - \frac{5}{9} f) g_{\mathrm{free}} > 0$ and $\mathcal{Q}_0 \ge 0$ with $\|\mathcal{Q}_0^2\|_{g_{\mathrm{free}}} \le (\frac{5}{9} f)^2 < 1$, the convergent positive series $g_0 = \sum_{k=0}^\infty \mathcal{Q}_0^{2k} (I - \mathcal{Q}_0) g_{\mathrm{free}}$ proves $g_0(t) \ge (1 - \frac{5}{9} f) g_{\mathrm{free}}(t) > 0$ for all $t > 0$.
2. Since $g_0 > 0$ and $\mathcal{Q}_0 \ge 0$, $g_0 = g_{\mathrm{free}} - \mathcal{Q}_0 g_0 \le g_{\mathrm{free}}$; feeding $(1 - \frac{5}{9} f) g_{\mathrm{free}} \le g_0 \le g_{\mathrm{free}}$ back into $Z_0(f) = 1 - (\mathcal{Q}_0 g_0)(\infty)$ yields
   $$
   1 - \frac{5}{9} f \le Z_0(f) \le 1 - \frac{5}{9} f\left(1 - \frac{5}{9} f\right) = 1 - \frac{5}{9} f + \frac{25}{81} f^2,
   \qquad 1 - Z_0(f) \ge \frac{20}{81} f.
   $$
3. For all $(f, p, a) \in (0, 1] \times (0, 1] \times [0, \infty)$, $|g_a(t)| \le (1 - \frac{5}{9} f)^{-1} g_{\mathrm{free}}(t) \le \frac{9}{4} g_{\mathrm{free}}(t)$. $\square$

---

## 4. Proof of Theorem 2 (Explicit Uniform-in-$f$ Large-Opacity Resolution)

*Proof.* By (11) and Fubini's theorem,
$$
1 - Z_a = 12 f \int_0^\infty \frac{g_a(s)}{s} e^{-a e^{i\pi p/2} s^{-p}} \mathcal{I}_a(s)\,ds,
\qquad \mathcal{I}_a(s) := \int_s^\infty \frac{K_I(\tau - s)}{\tau} e^{a e^{i\pi p/2} \tau^{-p}}\,d\tau.
$$
Fix $T \ge 1$ and split $\int_0^\infty ds = \int_0^T ds + \int_T^\infty ds$.
1. **Tail $s \ge T$:** Since $|e^{-a e^{i\pi p/2}(s^{-p} - \tau^{-p})}| \le 1$ for $\tau \ge s$ and $\int_0^\infty K_I(w)\,dw = \frac{1}{12}$, we have $|e^{-a e^{i\pi p/2} s^{-p}} \mathcal{I}_a(s)| \le \frac{1}{12 s}$. Using $|g_a(s)/s| \le (1 - \frac{5}{9}f)^{-1} \frac{1}{s}$,
   $$
   \left|12 f \int_T^\infty \cdots ds\right| \le \frac{12 f}{1 - \frac{5}{9} f} \int_T^\infty \frac{ds}{12 s^2} = \frac{f}{(1 - \frac{5}{9} f) T}.
   $$
2. **Bulk $0 < s \le T$:** Integrate $\mathcal{I}_a(s)$ by parts once in $\tau$ using $e^{a e^{i\pi p/2}\tau^{-p}} = -\frac{\tau^{p+1}}{a p e^{i\pi p/2}} \frac{d}{d\tau}(e^{a e^{i\pi p/2}\tau^{-p}})$:
   $$
   \mathcal{I}_a(s) = \frac{s^p K_I(0)}{a p e^{i\pi p/2}} e^{a e^{i\pi p/2} s^{-p}}
                      + \frac{1}{a p e^{i\pi p/2}} \int_s^\infty e^{a e^{i\pi p/2}\tau^{-p}} \frac{d}{d\tau}\big(\tau^p K_I(\tau - s)\big)\,d\tau.
   $$
   Since $|e^{-a e^{i\pi p/2}(s^{-p} - \tau^{-p})}| \le 1$, $K_I > 0$, $K_I' < 0$, and $(s + w)^p \le s^p + w^p$ for $0 < p \le 1$:
   - $\int_0^\infty p (s+w)^{p-1} K_I(w)\,dw \le p \int_0^\infty w^{p-1} K_I(w)\,dw = \int_0^\infty w^p |K_I'(w)|\,dw$,
   - $\int_0^\infty (s+w)^p |K_I'(w)|\,dw \le s^p K_I(0) + \int_0^\infty w^p |K_I'(w)|\,dw$,
   - For $p = 1$: $\int_0^\infty w |K_I'(w)|\,dw = \int_0^\infty K_I(w)\,dw = \frac{1}{12}$, giving $C_1 = 2 \cdot \frac{1}{12} = \frac{1}{6}$;
   - For $0 < p < 1$: $w^p \le 1 + w$, so $\int_0^\infty w^p |K_I'(w)|\,dw \le K_I(0) + \int_0^\infty K_I(w)\,dw = \frac{1}{15} + \frac{1}{12} = \frac{3}{20}$, giving $C_p = 2 \cdot \frac{3}{20} = \frac{3}{10}$.
   Hence $|e^{-a e^{i\pi p/2} s^{-p}} \mathcal{I}_a(s)| \le \frac{1}{a p}(\frac{2}{15} s^p + C_p)$.
   Integrating against $|g_a(s)/s| \le (1 - \frac{5}{9} f)^{-1} \min(\frac{2s}{3}, \frac{1}{s})$ over $s \in [0, T]$ gives
   $$
   \int_0^T \frac{g_{\mathrm{free}}(s)}{s} s^p\,ds \le \frac{T^p}{p},
   \qquad
   \int_0^T \frac{g_{\mathrm{free}}(s)}{s}\,ds \le \int_0^1 \frac{2 s}{3}\,ds + \int_1^T \frac{ds}{s} = \frac{1}{3} + \log T.
   $$
Combining bulk and tail, for all $(f, p, a) \in (0, 1] \times (0, 1] \times (0, \infty)$ and $T \ge 1$:
$$
|1 - Z_a| \le \frac{f}{1 - \frac{5}{9} f} \left[\frac{1}{T} + \frac{12}{a p} \left(\frac{2 T^p}{15 p} + C_p\left(\frac{1}{3} + \log T\right)\right)\right].
\tag{14}
$$
Since $1 - Z_0(f) \ge \frac{20}{81} f$ and $1 - \frac{5}{9} f \ge \frac{4}{9}$ for all $f \in (0, 1]$, the factor $f$ cancels completely: whenever the bracket in (14) is strictly less than $\frac{4}{9} \cdot \frac{20}{81} = \frac{80}{729}$, we have $|1 - Z_a| < 1 - Z_0(f)$, hence $|Z_a| \ge 1 - |1 - Z_a| > Z_0(f) > 0$ and $\mathcal{P}_a > \mathcal{P}_0$. Choosing $T = 18$ and using the certified bound $\log 18 < \frac{29}{10}$ (since $e^{29/10} > 18$) and $\frac{80}{729} - \frac{1}{18} = \frac{79}{1458} > \frac{1}{19}$ yields the stated thresholds, verified in Section 5 of `verify_certificate.py`. $\square$

---

## 5. Proof of Theorem 3 (Explicit Small-Abundance Resolution)

From $(I + \mathcal{Q}_a) g_a = (I + \mathcal{Q}_0) g_0 = g_{\mathrm{free}}$, write $\Delta := (\mathcal{Q}_0 - \mathcal{Q}_a) g_0$. Then
$$
g_a - g_0 = (I + \mathcal{Q}_a)^{-1} \Delta = \Delta - \mathcal{Q}_a (I + \mathcal{Q}_a)^{-1} \Delta,
\qquad
\Re(Z_a - Z_0) = \Re \Delta(\infty) - \Re\Big(\Lambda\big(\mathcal{Q}_a (I + \mathcal{Q}_a)^{-1} \Delta\big)\Big).
\tag{15}
$$

### Lemma 5.1 (Uniform $w_1$-Remainder Bound and One-Line Angle Inequality)
1. For all $(f, p, a) \in (0, 1] \times (0, 1] \times (0, \infty)$, $\|\Delta\|_{w_1} \le \frac{5}{6} f \min(a, 1)$ and
   $$
   \left|\Lambda\big(\mathcal{Q}_a (I + \mathcal{Q}_a)^{-1} \Delta\big)\right|
   \le \frac{2 f^2}{1 - \frac{5}{6} f} \min(a, 1).
   \tag{16}
   $$
   *Proof.* For $a \le 1$, $|1 - E_a(-i s, -i \tau)| \le a (s^{-p} - \tau^{-p}) \le a s^{-p} \le a(1 + s^{-1}) < a(3 + s^{-1})$, so $|\Delta(t)| \le a (\mathcal{Q}_0 w_1)(t) \le \frac{5}{6} f a\, w_1(t)$. For $a > 1$, $|1 - E_a| \le 2$, so $|\Delta(t)| \le 2 (\mathcal{Q}_0 g_{\mathrm{free}})(t) \le \frac{10}{9} f g_{\mathrm{free}}(t) \le \frac{10}{27} f w_1(t) < \frac{5}{6} f w_1(t)$. Since $\|\mathcal{Q}_a\|_{w_1} \le \frac{5}{6} f$ and $(\mathcal{Q}_0 w_1)(\infty) = f(3 \cdot \frac{5}{9} + \kappa_1^{\mathrm{inv}}) < f(\frac{5}{3} + \frac{11}{15}) = \frac{12}{5} f$, we get $|\Lambda(\mathcal{Q}_a (I + \mathcal{Q}_a)^{-1} \Delta)| \le \frac{(12/5) f}{1 - 5f/6} \cdot \frac{5}{6} f \min(a, 1) = \frac{2 f^2}{1 - 5f/6} \min(a, 1)$. $\square$
2. **One-line angle inequality:** For all $0 < p < 1$, $a > 0$, and $0 < s < \tau$,
   $$
   |1 - E_a(-i s, -i \tau)| \le \sec\!\left(\frac{\pi p}{2}\right) \Re\big(1 - E_a(-i s, -i \tau)\big).
   $$
   *Proof.* Writing $u = a(s^{-p} - \tau^{-p})\cos(\pi p/2) > 0$ and $v = u\tan(\pi p/2) > 0$, the inequality is equivalent to $e^{-u}|\sin v| \le \frac{v}{u}(1 - e^{-u}\cos v) \iff \cos v + u\frac{|\sin v|}{v} \le e^u$, which holds because $\cos v \le 1$, $|\sin v|/v \le 1$, and $1 + u < e^u$ for all $u > 0$. $\square$

### Proof of Theorem 3a ($0 < p < 1$, all $a > 0$)
Using $g_0(s) \ge (1 - \frac{5}{9} f) g_{\mathrm{free}}(s)$ and $1 - e^{-b\cos\theta}\cos(b\sin\theta) \ge 1 - e^{-b\cos\theta} \ge \frac{b\cos\theta}{1 + b\cos\theta}$ (with $\theta = \pi p / 2$, $b = a(s^{-p} - \tau^{-p})$), restrict the double integral for $\Re \Delta(\infty)$ to $\tau \in [1/2, 4]$ and $s = \tau r$ with $r \in [1/4, 1/2]$. On this box, $s^{-p} - \tau^{-p} = \tau^{-p}(r^{-p} - 1) \ge 4^{-p}(2^p - 1) \le \frac{1}{4}$, so $\frac{b\cos\theta}{1 + b\cos\theta} \ge \frac{4}{5} \cdot 4^{-p}(2^p - 1)\cos(\pi p/2)\min(a, 1)$ for all $a > 0$. Section 6 of `verify_certificate.py` certifies $24 \int_{1/2}^4 \int_{1/4}^{1/2} K_I(\tau(1-r)) e^{-\tau r} J(\tau r)\,dr\,d\tau > \frac{1}{25}$, giving
$$
\Re \Delta(\infty) > \left(1 - \frac{5}{9} f\right) f \cdot \frac{4}{125} \cdot 4^{-p}(2^p - 1)\cos\!\left(\frac{\pi p}{2}\right) \min(a, 1).
$$
Comparing with (16), for $0 < f \le \frac{1}{64} 4^{-p}(2^p - 1)\cos(\pi p/2) \le \frac{1}{256}$, Section 6 certifies $\Re(Z_a - Z_0) > 0$, hence $\mathcal{P}_a > \mathcal{P}_0$. $\square$

### Proof of Theorem 3b (Critical Exponent $p = 1$, all $a \ge 1$)
At $p = 1$, $\Re(1 - E_a(-i s, -i \tau)) = 1 - \cos(a(s^{-1} - \tau^{-1})) \ge 0$. Restrict to $\tau \in [1, 2]$ and substitute $v = 1/s \in [1, 5]$ ($ds = dv / v^2$, noting $s = 1/v \in [1/5, 1] \le \tau$). On this box, $\tau - 1/v \le \frac{9}{5}$ and $\frac{2 e^{-1/v} J(1/v)}{v^2} \ge \frac{2 e^{-1/5} J(1/5)}{25}$, so the weight is bounded below by $m_1 := \frac{1}{25} K_I(9/5) e^{-1/5} J(1/5)$. For every $a \ge 1$ and every $\tau \in [1, 2]$,
$$
\int_1^5 \big(1 - \cos(a(v - \tau^{-1}))\big)\,dv
= 4 - \frac{\sin(a(5 - \tau^{-1})) - \sin(a(1 - \tau^{-1}))}{a} \ge 4 - \frac{2}{a} \ge 2.
$$
Hence $\Re \Delta(\infty) \ge (1 - \frac{5}{9} f) \cdot 24 m_1 f$. Section 6 of `verify_certificate.py` certifies $24 m_1 > \frac{7}{10000}$ and $\frac{2 f}{1 - 5f/6} < (1 - \frac{5}{9} f) \frac{7}{10000}$ for $0 < f \le \frac{1}{3000}$, proving $\Re(Z_a) > Z_0 > 0$ and $\mathcal{P}_a > \mathcal{P}_0$ for all $a \ge 1$. $\square$

---

## 6. Proof of Theorem 4 (Indicial Phase Transition and $2 \times 2$ Barrier)

1. **Exact indicial phase transition at $f_{\mathrm{crit}} = \frac{5}{32}$:** As $t \to 0^+$, $K(-i(t - s)) = \frac{1}{15} + O((t-s)^2)$, so the leading small-$t$ collisionless operator in (5) is
   $$
   t^2 H'' + 2 t H' + \frac{8 f}{5} (H - H(0)) = 0.
   $$
   Substituting $H(t) = t^r$ into the homogeneous part $t^2 H'' + 2 t H' + \frac{8f}{5} H = 0$ yields the indicial equation $r(r - 1) + 2r + \frac{8f}{5} = r^2 + r + \frac{8f}{5} = 0$, with roots
   $$
   r_\pm(f) = \frac{-1 \pm \sqrt{1 - 32f/5}}{2}.
   $$
   The discriminant $1 - \frac{32 f}{5}$ vanishes at $f_{\mathrm{crit}} = \frac{5}{32} = 0.15625$. For $f > \frac{5}{32}$ (including $f = 0.40523$ and $f = 1$), $r_\pm(f) = -\frac{1}{2} \pm i \omega(f)$ with $\omega(f) = \frac{1}{2}\sqrt{32f/5 - 1} > 0$. $\square$
   *Heuristic remark (not part of Theorem 4 or of the proved results):* The previous version asserted that a collisionless adjoint Green's function $\Psi_0(\tau)$ oscillates infinitely often as $\tau\to0^+$ for every $f>\frac5{32}$. The indicial roots do not imply this: they only show that the leading Euler equation admits oscillatory modes, not that a particular adjoint Green's function contains a nonzero multiple of them. That function was not defined there, and whether it oscillates can depend on the choice of forcing. The oscillation is retained here only as an unproved heuristic observation and is withdrawn as a proved result. This withdrawal does not affect Theorems 1-3 or the matrix witness below.

2. **Exact $2 \times 2$ Volterra barrier witness:** Take $Q_0 = \begin{pmatrix} 1/4 & 0 \\ 1/4 & 1/4 \end{pmatrix}$ (so $\|Q_0\|_\infty = \frac{1}{2} < \frac{5}{9}$) and $Q_a = \begin{pmatrix} -1/4 & 0 \\ 1/4 & 1/4 \end{pmatrix}$ (so $|(Q_a)_{ij}| = (Q_0)_{ij}$). With $g_{\mathrm{free}} = (1, 1)^\top$, the second component of $(I + Q)^{-1} g_{\mathrm{free}}$ gives
   $$
   Z_0 = \frac{1}{1 + 1/4}\left(1 - \frac{1/4}{1 + 1/4}\right) = \frac{16}{25},
   \qquad
   Z_a = \frac{1}{1 + 1/4}\left(1 - \frac{1/4}{1 - 1/4}\right) = \frac{8}{15} < \frac{16}{25}.
   $$
   Hence any global proof of $\mathcal{P}_a \ge \mathcal{P}_0$ for all $f \in (0, 1]$ must exploit structural properties of $E_a$ beyond $|E_a| \le 1$ and $\|\mathcal{Q}_0\| \le \frac{5}{9}$. $\square$

---

## 7. Theorem-to-Check Mapping

| Theorem / Item | Verification Section in `verify_certificate.py` | Exact Checks |
|---|---|---|
| Theorem 1a ($\kappa_0 = 5/9$) | Section 1: Frullani, moment, telescoping, partial-fraction, $\log 2$ cancellation | 69 |
| Theorem 1b ($\|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = 5f/9$) | Section 2: analytic $(0, 1/2]$, 128 dyadic cells on $[1/2, 15]$, analytic tail $t \ge 15$ | 130 |
| Theorem 1c ($\|\mathcal{Q}_0\|_{w_1} \le 5f/6$) | Section 3: analytic $(0, 1/2]$ (4 subintervals), 128 dyadic cells on $[1/2, 15]$, $\kappa_1^{\mathrm{inv}} < 11/15$, tail $t \ge 15$ | 134 |
| Corollary 1d ($Z_0(f)$ rational bounds) | Section 4: $20/81$ lower bound + Weinberg $f = 0.40523$ enclosure | 2 |
| Theorem 2 (Large-$a$ uniform in $f$) | Section 5: $\log 18 < 29/10$, $p=1$ ($a \ge 660$), $p=1/2$ ($a \ge 960$), general $p \in (0, 1]$ | 7 |
| Theorem 3a & 3b (Small-$f$ explicit) | Section 6: 2D dyadic box lower bound ($> 1/25$), remainder $= 2$, $f_*(p)$, $24 m_1 > 7/10000$, $f_*(1) = 1/3000$ | 6 |
| Theorem 4 (Indicial $f_{\mathrm{crit}} = 5/32$ & $2\times 2$ barrier) | Section 7: exact discriminant sign + $8/15 < 16/25$ witness | 6 |
| Lemma 2.0 and Lemma 2.1(1) (Continuation and amplitude identity) | Section 7b: local contraction, kernel decomposition, radial and amplitude identities, rotation factors | 24 |
| Adversarial negative controls | Section 8: NC1–NC13 (perturbed $\kappa_0$, $t=12$ tail, $p=3/2 > 1$, $u < 0$, $a=100$, $f=1/100$, barrier control, inverted interval, and Revision 2 controls NC9-NC13) | 13 |
| **Total** | **378 theorem checks + 13 negative controls** | **391** |
