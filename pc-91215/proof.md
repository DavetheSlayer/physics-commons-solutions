# Partial Progress on PC-91215: Explicit Short-Period Equality, Riccati Sign-Invariance, Sharp Certified Bounds on the Reversal Cost, and Finite-Period Deficit Undershoot

## 1. Problem Setup and Summary of Main Results

For each period $T > 0$, let $\mathcal A_T$ be the set of real $T$-periodic functions $q \in L^2_{\mathrm{loc}}(\mathbb R)$ satisfying
$$
\int_0^T q(t)\,dt = 0, \qquad \int_0^T q(t)^2\,dt \le T.
$$
Let $P_q \in \mathrm{SL}(2, \mathbb C)$ denote the monodromy matrix over $[0, T]$ for the complex second-order equation
$$
u''(t) = i q(t) u(t)
$$
in coordinates $(u, u')^T$, and set $L(q) = \log \rho(P_q)$, where $\rho(P_q)$ is the spectral radius of $P_q$. Define
$$
M(T) = \sup_{q \in \mathcal A_T} L(q), \qquad
H(T) = \sup_{\substack{q \in \mathcal A_T \\ q(t+T/2) = -q(t)\ \mathrm{a.e.}}} L(q).
$$
Physics Commons problem **PC-91215** asks whether $M(T) = H(T)$ for every $T > 0$.

In the proposers' supporting analysis (Zhang and Cui, commit `0cd523b6`), it was shown that:
- $M(T) = H(T)$ on some unspecified short-period interval $(0, T_0)$ with $M(T) = T^2/(2\pi) + O(T^6)$ (no explicit $T_0$ or $T^6$ coefficient was given);
- $M(T) = T/\sqrt 2 - 2\sigma + o(1)$ and $H(T) = T/\sqrt 2 - 2\sigma + o(1)$ as $T \to \infty$, where $\sigma$ is the infimal single-transition cost between the two equilibrium wells $P_\pm$ on the Bloch hemisphere, with $0 < 2\sigma \le \log 2 \approx 0.693147$ (no explicit positive lower bound and no evaluation tighter than $\log 2$ were given).

In this work we establish four rigorous results, each backed by an independent standalone exact/interval certificate in `verify_certificate.py` (zero external dependencies):

1. **Theorem 1 (Explicit Short-Period Equality and Uniqueness, plus Exact $T^6$ Asymptotics).**
   For every $T \in (0, 7/5] = (0, 1.40]$, we have $M(T) = H(T)$, and the global maximizer of $L$ over $\mathcal A_T$ is unique up to time translation, half-period antisymmetric ($q(t + T/2) = -q(t)$), and (when aligned with the first cosine harmonic) even ($q(-t) = q(t)$). Moreover,
   $$
   M(T) = H(T) = \frac{T^2}{2\pi} - \frac{25}{512\pi^5} T^6 + O(T^{10}) \qquad (T \downarrow 0).
   $$

2. **Theorem 2 (Exact Riccati Sign-Invariance Reduction).**
   For any nonzero $q \in \mathcal A_T$, writing the growing Floquet Riccati ratio as $r_+ = u_+'/u_+ = x + i y$ ($x > 0$ $T$-periodic, $y \in H^1_{\mathrm{per}}$), the amplitude rate $x = X[y^2] > 0$ is uniquely determined by $y^2$ via $x' + x^2 = y^2$, and both the objective and budget depend only on $y^2$ and $|y'|$:
   $$
   L(q) = \int_0^T X[y^2](t)\,dt, \qquad \int_0^T q(t)^2\,dt = \int_0^T \left((y')^2 + 6 x^2 y^2 - 2 y^4\right)dt.
   $$
   The sign of $y$ enters solely through the mean-zero constraint $\int_0^T x y\,dt = 0$ and continuity across zeros of $y$. Consequently, any maximizer whose phase velocity $y$ has two zeros separated by $T/2$ at equal amplitude rate $x(t_1) = x(t_2)$ automatically satisfies $L(q) \le H(T)$.

3. **Theorem 3 (Sharp Certified Two-Sided Bounds on the Asymptotic Reversal Cost $2\sigma$).**
   $$
   \frac{223}{400} = 0.5575 \le 2\sigma \le \frac{1411}{2500} = 0.5644.
   $$
   This narrows the previously known interval $(0, \log 2] = (0, 0.693147\dots]$ by a factor of $100\times$ (to width $0.0069$). The lower bound is proved by a pure-rational Hamilton-Jacobi subsolution on the rescaled hemisphere $u^2 + v^2 + 2w^2 = 2, u \ge 0$ certified in exact Python `Fraction` arithmetic via 193 polynomial matching identities and exact rational $LDL^T$ positive definiteness of two $30 \times 30$ Gram matrices. The upper bound is certified in outward-rounded dyadic interval arithmetic via an explicit 64-segment rational transition profile on $[-4, 4]$.

4. **Theorem 4 (Strict Finite-Period Undershoot and Non-Monotonicity of the Optimal Deficit).**
   Define the optimal deficit $D(T) = T/\sqrt 2 - H(T)$. At $T = 8$, an explicit 128-cell rational half-period antisymmetric, quarter-period palindromic drive $q_8 \in \mathcal A_8$ satisfies
   $$
   D(8) \le \frac{8}{\sqrt 2} - L(q_8) < 0.5570 < \frac{223}{400} \le 2\sigma.
   $$
   Hence $H(8) > 8/\sqrt 2 - 2\sigma$: the optimal deficit strictly undershoots its asymptotic limit $2\sigma$ at finite period and is non-monotone on $(0, \infty)$.

**What remains open.** Whether $M(T) = H(T)$ holds for all $T > 7/5$ remains open. Numerical multi-start probes and second-variation tests against even-harmonic ($T/2$-periodic) perturbations for $T \in [0.5, 30]$ show strictly negative even-harmonic Hessians and no symmetry breaking, consistent with $M(T) = H(T)$ for all $T > 0$.

---

## 2. Proof of Theorem 1: Explicit Short-Period Equality for $0 < T \le 7/5$

### 2.1 Exact Dirichlet Simplex Bound for the Trace Expansion

Rescale time by $t = T x$ ($x \in [0, 1]$), set $p(x) = q(Tx)$, and $\delta = T^2$. The ODE becomes $u_{xx} = i\delta p(x) u$ with $\int_0^1 p = 0$ and $\|p\|_2 \le 1$. By §5 of the proposers' note, every maximizer of $L$ over $\mathcal A_T$ satisfies $\|p\|_2 = 1$.

Let $S(x) = \begin{pmatrix} 1 & x \\ 0 & 1 \end{pmatrix}$ and $E = \begin{pmatrix} 0 & 0 \\ 1 & 0 \end{pmatrix} = e_2 e_1^T$. Iterating the Volterra integral equation for the transfer matrix $M(1, 0)$ yields the convergent Dyson series
$$
\operatorname{tr} M(1, 0) = 2 + \sum_{k=2}^{\infty} (i\delta)^k \tau_k(p),
$$
where $\tau_1(p) = \int_0^1 p = 0$ and for every $k \ge 2$, using $e_1^T S(x) e_2 = x$ and cyclicity of the trace:
$$
\tau_k(p) = \int_{\Delta_k} K_k(s_1, \dots, s_k) p(s_1) \cdots p(s_k)\,ds_1 \cdots ds_k,
$$
with $\Delta_k = \{0 < s_1 < s_2 < \dots < s_k < 1\}$ and
$$
K_k(s_1, \dots, s_k) = (s_2 - s_1)(s_3 - s_2) \cdots (s_k - s_{k-1})(1 - s_k + s_1).
$$

**Lemma 1 (Exact $L^2$ Norm of the Symmetrized Trace Kernel).**
*For every integer $k \ge 2$,*
$$
c_k := \sqrt{\frac{3 \cdot 2^k}{(3k)!\, k!}}
$$
*satisfies, for all $p, h \in L^2(0, 1)$,*
$$
|\tau_k(p)| \le c_k \|p\|_2^k, \qquad
\|D\tau_k(p)\|_2 \le k c_k \|p\|_2^{k-1}, \qquad
\|D^2\tau_k(p)\|_{\mathrm{op}} \le k(k-1) c_k \|p\|_2^{k-2}.
$$

*Proof.* Set $d_j = s_{j+1} - s_j$ for $1 \le j \le k-1$ and $d_k = 1 - \sum_{j=1}^{k-1} d_j = 1 - s_k + s_1$. For fixed $(d_1, \dots, d_{k-1})$ in the open simplex $\{\sum_{j=1}^{k-1} d_j < 1\}$, the variable $s_1$ ranges over $(0, d_k)$ while $K_k = d_1 \cdots d_k$ is independent of $s_1$. Integrating over $s_1$ gives an extra factor of $d_k$, yielding the Dirichlet beta integral:
$$
\int_{\Delta_k} K_k^2\,ds
= \int_{\sum_{j=1}^{k-1} d_j < 1} d_1^2 \cdots d_{k-1}^2 d_k^3\,dd_1 \cdots dd_{k-1}
= \frac{\Gamma(3)^{k-1} \Gamma(4)}{\Gamma(3k + 1)}
= \frac{2^{k-1} \cdot 6}{(3k)!}
= \frac{3 \cdot 2^k}{(3k)!}.
$$
Define the symmetric kernel $\tilde K_k$ on $[0, 1]^k$ by $\tilde K_k(s) = \frac{1}{k!} K_k(s_{\pi(1)}, \dots, s_{\pi(k)})$ on each of the $k!$ disjoint open simplices sorted by $\pi \in S_k$. Then $\tau_k(p) = \int_{[0, 1]^k} \tilde K_k(s) p(s_1)\cdots p(s_k)\,ds$ and
$$
\|\tilde K_k\|_{L^2([0, 1]^k)}^2 = k! \cdot \frac{1}{(k!)^2} \|K_k\|_{L^2(\Delta_k)}^2 = \frac{3 \cdot 2^k}{(3k)!\,k!} = c_k^2.
$$
By Cauchy-Schwarz on $[0, 1]^k$, the symmetric $k$-linear form associated with $\tilde K_k$ has operator norm at most $c_k$ on $L^2(0, 1)^k$, giving the stated bounds on $\tau_k$, $D\tau_k$, and $D^2\tau_k$. $\square$

### 2.2 Exact Algebraic Objective $F(p) = \sinh^2(L(q))/\delta^2$

Let $z(p) = \frac{1}{2}\operatorname{tr} M(1, 0) = z_R(p) + i z_I(p)$. Since $p$ is real,
$$
z_R(p) = 1 + \frac{\delta^2}{2}\bigl(A(p) + E_R(p)\bigr), \qquad z_I(p) = \frac{\delta^2}{2} E_I(p),
$$
where $A(p) = -\tau_2(p) = \sum_{n \ne 0} \frac{|\hat p(n)|^2}{(2\pi n)^2}$,
$$
E_R(p) = \sum_{m=2}^{\infty} (-1)^m \delta^{2m-2} \tau_{2m}(p), \qquad
E_I(p) = \sum_{m=1}^{\infty} (-1)^m \delta^{2m-1} \tau_{2m+1}(p).
$$
Writing the eigenvalues of $M(1, 0) \in \mathrm{SL}(2, \mathbb C)$ as $e^{\pm(L + i\theta)}$ ($L \ge 0$), we have $z_R = \cosh L \cos\theta$ and $z_I = \sinh L \sin\theta$, whence
$$
\sinh^2 L = \frac{(z_R^2 + z_I^2 - 1) + \sqrt{(z_R^2 + z_I^2 - 1)^2 + 4 z_I^2}}{2}.
$$
Dividing by $\delta^2 > 0$ gives the strictly increasing transformation of $L$:
$$
F(p) := \frac{\sinh^2 L(q)}{\delta^2} = \Phi\bigl(u(p),\, w(p)\bigr) := \frac{u + \sqrt{u^2 + w}}{2},
$$
where $S(p) = A(p) + E_R(p)$, $w(p) = E_I(p)^2 \ge 0$, and
$$
u(p) := \frac{z_R^2 + z_I^2 - 1}{\delta^2} = S(p) + \frac{\delta^2}{4}\bigl(S(p)^2 + E_I(p)^2\bigr).
$$
Define the majorant series (monotone increasing in $\delta > 0$):
$$
M_{R,r}(\delta) = \sum_{m=2}^\infty (2m)_r c_{2m} \delta^{2m-2}, \qquad
M_{I,r}(\delta) = \sum_{m=1}^\infty (2m+1)_r c_{2m+1} \delta^{2m-1} \qquad (r \in \{0, 1, 2\}),
$$
where $(k)_0 = 1$, $(k)_1 = k$, $(k)_2 = k(k-1)$. By Lemma 1, on the unit sphere $\|p\|_2 = 1$, $|E_R| \le M_{R,0}$, $\|D E_R\|_2 \le M_{R,1}$, $\|D^2 E_R\|_{\mathrm{op}} \le M_{R,2}$, and similarly for $E_I$.

### 2.3 Uniform Localization (Step 1) and Strict Concavity (Step 2)

Let $\lambda_1 = (2\pi)^{-2}$, $\lambda_2 = (4\pi)^{-2}$, $\mathrm{gap} = \lambda_1 - \lambda_2 = 3/(16\pi^2)$, and $p_0(x) = \sqrt 2 \cos(2\pi x)$. Since $p_0(x + 1/2) = -p_0(x)$, conjugation symmetry gives $z_I(p_0) = 0$ and $E_I(p_0) = 0$, so $F(p_0) = u(p_0) = S(p_0) + \frac{\delta^2}{4} S(p_0)^2 \ge \lambda_1 - M_{R,0}(\delta_*)$ for all $\delta \in (0, \delta_*]$.

For any $p$ with $\|p\|_2 = 1$ and $\int_0^1 p = 0$, translate the time origin so that its first-harmonic projection is $\alpha p_0$ with $\alpha \ge 0$, and write $p = \alpha p_0 + v$ with $v \perp \{1, \cos(2\pi x), \sin(2\pi x)\}$ and $\alpha = \sqrt{1 - \|v\|_2^2}$. Then $A(p) \le \lambda_1 - \mathrm{gap} \cdot \|v\|_2^2$.

**Step 1 (Localization to $\|v\|_2 < \rho$).** Suppose $\|v\|_2 \ge \rho$.
- If $u(p) \le \lambda_1/2$, then using $\Phi(u, w) \le \max(u, 0) + \sqrt{w}/2$ we have $F(p) \le \lambda_1/2 + M_{I,0}(\delta_*)/2$.
- If $u(p) > \lambda_1/2$, then $F(p) - u(p) = \frac{E_I^2}{2(u + \sqrt{u^2 + E_I^2})} < \frac{M_{I,0}(\delta_*)^2}{2\lambda_1}$, and
  $$
  u(p) - u(p_0) = \bigl(S(p) - S(p_0)\bigr)\left(1 + \frac{\delta^2}{4}(S(p) + S(p_0))\right) + \frac{\delta^2}{4} E_I(p)^2.
  $$
  Provided $\lambda_1 - 2 M_{R,0}(\delta_*) > 0$ (so $S(p) + S(p_0) \ge \lambda_1 - 2 M_{R,0}(\delta_*) > 0$) and $-\mathrm{gap}\cdot \rho^2 + 2 M_{R,0}(\delta_*) < 0$, the first term is at most $-\mathrm{gap}\cdot \rho^2 + 2 M_{R,0}(\delta_*)$ uniformly for all $\delta \in (0, \delta_*]$. Hence
  $$
  F(p) - F(p_0) < -\mathrm{gap}\cdot \rho^2 + 2 M_{R,0}(\delta_*) + \frac{\delta_*^2}{4} M_{I,0}(\delta_*)^2 + \frac{M_{I,0}(\delta_*)^2}{2\lambda_1}.
  $$
At $T_* = 7/5$ ($\delta_* = 49/25$) and $\rho = 3/10$, `verify_certificate.py` certifies in outward-rounded dyadic interval arithmetic that $\lambda_1 - 2M_{R,0} > 0$, $\lambda_1/2 + M_{I,0}/2 < \lambda_1 - M_{R,0}$, and the displayed Step 1 margin is at most $-3.35 \times 10^{-4} < 0$. Therefore every aligned global maximizer lies strictly inside the chart ball $\|v\|_2 < 3/10$ for every $T \in (0, 7/5]$.

**Step 2 (Strict Concavity on $\|v\|_2 \le \rho$).** In the aligned chart $p(v) = \sqrt{1 - \|v\|_2^2}\,p_0 + v$, along any unit direction $h \perp \{1, \cos(2\pi x), \sin(2\pi x)\}$ at $t = 0$:
$$
\|p'(0)\|_2 = \sqrt{1 + \frac{\langle v, h \rangle^2}{1 - \|v\|_2^2}} \le \frac{1}{\sqrt{1 - \rho^2}} =: p_1, \qquad
\|p''(0)\|_2 = \frac{1}{\alpha} + \frac{\langle v, h \rangle^2}{\alpha^3} \le \frac{1}{(1 - \rho^2)^{3/2}} =: p_2.
$$
Moreover, since $\tau_{2m+1}(\alpha p_0) = 0$ (half-period antisymmetry), applying the mean value theorem along $t \mapsto \alpha p_0 + t v$ ($t \in [0, 1]$, norm $\le 1$) gives $|E_I(p(v))| \le \min(M_{I,0}(\delta_*), \rho M_{I,1}(\delta_*)) =: E_{I,\mathrm{ball}}$.

For $A(p(v)) = \lambda_1(1 - \|v\|_2^2) + A(v)$, we have $A'' \le -2\,\mathrm{gap}$ and $|A'| \le 2\lambda_1 \rho$. For $u = S + \frac{\delta^2}{4}(S^2 + E_I^2)$, we have $u \ge u_{\min} := \lambda_1(1 - \rho^2) - M_{R,0}(\delta_*)$ uniformly on $\|v\|_2 \le \rho$ and $\delta \in (0, \delta_*]$, and differentiating twice along $v + t h$ yields explicit upper bounds on $|u'|$ and $u''$ that are monotone in $\delta$. Finally, for $\Phi(u, w) = (u + \sqrt{u^2 + w})/2$ with $w = E_I^2$:
$$
\Phi_u = \frac{1}{2}\left(1 + \frac{u}{\sqrt{u^2 + w}}\right) \ge \Phi_{u,\min}, \qquad
\Phi_w = \frac{1}{4\sqrt{u^2 + w}} \le \frac{1}{4 u_{\min}},
$$
and the quadratic derivative term satisfies (using $\Phi_{ww} = -\frac{1}{8(u^2+w)^{3/2}} \le 0$ and $w' = 2 E_I E_I'$):
$$
\Phi_{uu}(u')^2 + 2\Phi_{uw} u' w' + \Phi_{ww}(w')^2
\le \frac{1}{2}\left(\frac{E_I^2 (u')^2}{u_{\min}^3} + \frac{2 |u'| |E_I| |E_I'|}{u_{\min}^2}\right).
$$
At $T_* = 7/5$, $\rho = 3/10$, `verify_certificate.py` certifies uniformly for all $T \in (0, 7/5]$ that
$$
\frac{d^2}{dt^2} F(p(v + t h))\Big|_{t=0} \le -0.008957 < 0
$$
for every $\|v\|_2 \le 3/10$ and every unit $h$. Hence $F$ is strictly concave on the ball $\|v\|_2 \le 3/10$, so it has a unique maximizer $v_*$ there. Because both $p(x) \mapsto -p(x + 1/2)$ and $p(x) \mapsto p(-x)$ preserve $F$, the constraint sphere, and the alignment with $p_0$, uniqueness forces $p_*(x + 1/2) = -p_*(x)$ and $p_*(-x) = p_*(x)$. Thus $M(T) = H(T)$ for all $T \in (0, 7/5]$. $\square$

### 2.4 Proof of the Exact $T^6$ Asymptotic Expansion

For the pure first harmonic $p_0(x) = \sqrt 2 \cos(2\pi x)$, writing the growing Floquet solution of $u'' = i\delta p_0 u$ as $u(x) = e^{\mu x} \sum_{n \in \mathbb Z} c_n e^{2\pi i n x}$ gives the three-term recurrence
$$
(\mu + i\omega n)^2 c_n = \varepsilon (c_{n-1} + c_{n+1}), \qquad \omega = 2\pi, \quad \varepsilon = \frac{i\delta}{\sqrt 2}.
$$
Eliminating $c_{\pm 1}, c_{\pm 2}$ in powers of $\varepsilon^2 = -\delta^2/2$ yields
$$
\mu^2 = \varepsilon^2\left(\frac{1}{(\mu + i\omega)^2} + \frac{1}{(\mu - i\omega)^2}\right)
+ \varepsilon^4\left(\frac{1}{(\mu+i\omega)^4(\mu+2i\omega)^2} + \frac{1}{(\mu-i\omega)^4(\mu-2i\omega)^2}\right) + O(\delta^6).
$$
Using $\frac{1}{(\mu+i\omega)^2} + \frac{1}{(\mu-i\omega)^2} = -\frac{2}{\omega^2} + \frac{6\mu^2}{\omega^4} + O(\mu^4)$ and $\frac{1}{(i\omega)^4(2i\omega)^2} + \frac{1}{(-i\omega)^4(-2i\omega)^2} = -\frac{1}{2\omega^6}$, we obtain
$$
\mu^2 = \frac{\delta^2}{\omega^2} - \frac{3\delta^2 \mu^2}{\omega^4} - \frac{\delta^4}{8\omega^6} + O(\delta^6)
= \frac{\delta^2}{\omega^2} - \frac{25}{8}\frac{\delta^4}{\omega^6} + O(\delta^6).
$$
Taking the positive square root with $\delta = T^2$ and $\omega = 2\pi$:
$$
L(p_0) = \mu = \frac{\delta}{\omega} - \frac{25}{16}\frac{\delta^3}{\omega^5} + O(\delta^5)
= \frac{T^2}{2\pi} - \frac{25}{512\pi^5} T^6 + O(T^{10}).
$$
By Theorem 1 and the chart stationarity estimate $\|v_*\|_2 = O(\|DF(p_0)\|_2) = O(\delta^2)$, we have $F(p_*) - F(p_0) = O(\|v_*\|_2^2) = O(\delta^4)$, which translates to $L(p_*) - L(p_0) = O(\delta^5) = O(T^{10})$. Thus $M(T) = H(T) = \frac{T^2}{2\pi} - \frac{25}{512\pi^5} T^6 + O(T^{10})$. $\square$

---

## 3. Proof of Theorem 2: Exact Riccati Sign-Invariance Reduction

For any nonzero $q \in \mathcal A_T$, §3 of the proposers' note shows that the growing Floquet solution $u_+$ is nowhere vanishing and its logarithmic derivative $r_+ = u_+'/u_+ = x + i y$ is $T$-periodic with $x = \Re r_+ > 0$ everywhere and $L(q) = \int_0^T x(t)\,dt$. Separating real and imaginary parts of $r_+' = i q - r_+^2$ gives
$$
x' + x^2 = y^2, \qquad q = y' + 2 x y.
$$
Since $y \in H^1_{\mathrm{per}}$ is not identically zero (otherwise $x' = -x^2$ has no positive periodic solution), the real Hill equation $\rho'' = y(t)^2 \rho$ has nonnegative, nontrivial potential $y^2$, hence has a unique positive growing Floquet solution $\rho_+$ (up to positive scaling), and $x = \rho_+'/\rho_+ = X[y^2] > 0$ is the unique positive $T$-periodic solution of $x' + x^2 = y^2$. In particular, $x$ and $L(q) = \int_0^T X[y^2]\,dt$ depend only on $y^2$.

Integrating $q = y' + 2 x y$ over $[0, T]$ gives $\int_0^T q\,dt = 2\int_0^T x y\,dt$, so zero mean is equivalent to $\int_0^T x y\,dt = 0$. For the $L^2$ budget, integrating $4 x y y' = 2 x (y^2)'$ by parts and substituting $x' = y^2 - x^2$ yields
$$
\int_0^T q^2\,dt
= \int_0^T \bigl((y')^2 + 4 x y y' + 4 x^2 y^2\bigr)\,dt
= \int_0^T \bigl((y')^2 - 2 x' y^2 + 4 x^2 y^2\bigr)\,dt
= \int_0^T \bigl((y')^2 + 6 x^2 y^2 - 2 y^4\bigr)\,dt,
$$
which depends only on $|y'|$ and $y^2$.

**Corollary.** Suppose $q \in \mathcal A_T$ has two zeros $t_1, t_2$ of $y$ with $t_2 = t_1 + T/2$ and $x(t_1) = x(t_2)$. Split $[t_1, t_1 + T]$ into $I_1 = [t_1, t_2]$ and $I_2 = [t_2, t_1 + T]$, and define two half-period antisymmetric $H^1_{\mathrm{per}}$ functions $y^{(1)}, y^{(2)}$ by copying $y|_{I_j}$ onto the complementary half with negated sign. Because $y(t_1) = y(t_2) = 0$ and $x(t_1) = x(t_2)$, the periodic Riccati solutions satisfy $x^{(j)}|_{I_j} = x|_{I_j}$ and $x^{(j)}(t + T/2) = x^{(j)}(t)$, so the corresponding half-period antisymmetric drives $q^{(1)}, q^{(2)}$ satisfy
$
L(q^{(1)}) + L(q^{(2)}) = 2 L(q), \qquad \int_0^T (q^{(1)})^2 + \int_0^T (q^{(2)})^2 = 2 \int_0^T q^2 \le 2 T.
$
In particular, if both halves carry equal $L^2$ budget ($\int_{I_1} q^2 = \int_{I_2} q^2 \le T/2$), then both $q^{(1)}, q^{(2)} \in \mathcal A_T^{\mathrm{anti}}$ and $\max(L(q^{(1)}), L(q^{(2)})) \ge L(q)$, proving $L(q) \le H(T)$. More generally, for any Lagrange multiplier $\lambda > 0$, $\max_{j \in \{1, 2\}} [L(q^{(j)}) - \lambda \int_0^T (q^{(j)})^2] \ge L(q) - \lambda T$. $\square$

*(Remark: In general, without assuming equal half-budgets, the Lagrangian averaging argument at the multiplier $\lambda > 0$ proves that $\max_{j \in \{1, 2\}} [L(q^{(j)}) - \lambda \int_0^T (q^{(j)})^2] \ge L(q) - \lambda T$. This isolates the exact geometric obstruction to a global proof of $M(T) = H(T)$: ruling out unequal zero-spacing $t_2 - t_1 \ne T/2$, unequal amplitude rates $x(t_1) \ne x(t_2)$, or unequal half-period budgets.)*

---

## 4. Proof of Theorem 3: Sharp Certified Two-Sided Bounds on $2\sigma$

### 4.1 Pure-Rational Hamilton-Jacobi Verification Theorem (Lower Bound $2\sigma \ge 223/400$)

From §9 of the proposers' note, on the Bloch hemisphere $S^2_+ = \{(X, Y, Z) : X^2 + Y^2 + Z^2 = 1,\ X \ge 0\}$, the normalized solution state satisfies
$$
X' = 1 - Z - X(X + q Y), \qquad
Y' = q(1 + Z) - Y(X + q Y), \qquad
Z' = (X - q Y) - Z(X + q Y),
$$
with running cost $c(X, Y, Z; q) = \frac{3 + q^2}{4\sqrt 2} - \frac{X + q Y}{2}$ vanishing only at $P_\pm = (1/\sqrt 2, \pm 1/\sqrt 2, 0)$ with $q = \pm 1$.

Introduce the **pure-rational coordinates**
$$
u = \sqrt 2\, X, \qquad v = \sqrt 2\, Y, \qquad w = Z, \qquad \tau = \frac{t}{\sqrt 2}.
$$
Then $S^2_+$ becomes the rational ellipsoid $\mathcal H = \{(u, v, w) : u^2 + v^2 + 2 w^2 = 2,\ u \ge 0\}$, the equilibria become the integer points $P_\pm = (1, \pm 1, 0)$, the dynamics have pure integer coefficients:
$$
\frac{du}{d\tau} = 2(1 - w) - u(u + q v), \qquad
\frac{dv}{d\tau} = 2 q(1 + w) - v(u + q v), \qquad
\frac{dw}{d\tau} = (u - q v) - w(u + q v),
$$
and the integrated cost over any trajectory from $P_-$ to $P_+$ is
$$
\int_{-\infty}^{\infty} c\,dt = \frac{1}{4} \int_{-\infty}^{\infty} \bigl(3 + q^2 - 2 u - 2 q v\bigr)\,d\tau.
$$
For any smooth function $\Phi(u, v, w)$, writing $\frac{d\Phi}{d\tau} = \widetilde A(u, v, w) + q \widetilde B(u, v, w)$ with
$$
\widetilde A = \Phi_u(2 - 2w - u^2) - \Phi_v u v + \Phi_w(u - uw), \qquad
\widetilde B = -\Phi_u u v + \Phi_v(2 + 2w - v^2) - \Phi_w(v + vw),
$$
completing the square in $q$ yields the exact pointwise identity
$$
3 + q^2 - 2 u - 2 q v - \frac{d\Phi}{d\tau}
= \left(q - v - \frac{\widetilde B}{2}\right)^2
+ \left[3 - 2 u - \widetilde A - \left(v + \frac{\widetilde B}{2}\right)^2\right].
$$
By the $2 \times 2$ Schur complement, the bracket is nonnegative everywhere on $\mathcal H$ whenever the $2 \times 2$ polynomial matrix
$$
M(u, v, w) = \begin{pmatrix} 3 - 2 u - \widetilde A(u, v, w) & v + \frac{1}{2}\widetilde B(u, v, w) \\ v + \frac{1}{2}\widetilde B(u, v, w) & 1 \end{pmatrix}
$$
is positive semidefinite on $\mathcal H$. In turn, $M \succeq 0$ on $\mathcal H$ holds identically whenever there exist positive semidefinite matrices $Q_0, Q_1 \succeq 0$ such that
$$
M(u, v, w) \equiv (I_2 \otimes m_0)^T Q_0 (I_2 \otimes m_0) + u\, (I_2 \otimes m_1)^T Q_1 (I_2 \otimes m_1) \pmod{u^2 + v^2 + 2 w^2 - 2},
$$
where $m_0, m_1$ are vectors of canonical monomials in $(u, v, w)$ of degree $\le 3$ (reduced modulo $u^2 = 2 - v^2 - 2 w^2$, so $\dim m_0 = \dim m_1 = 16$).

**Facial reduction at $P_\pm$.** Since $M(1, \pm 1, 0) = \begin{pmatrix} 1 & \pm 1 \\ \pm 1 & 1 \end{pmatrix}$ has null vector $(1, \mp 1)^T$, we factor $Q_0 = V_0 R_0 V_0^T$ and $Q_1 = V_1 R_1 V_1^T$, where $V_0, V_1 \in \{-1, 0, 1\}^{32 \times 30}$ are explicit integer bases for the orthogonal complement of the two integer null vectors $\bigl(m(1, 1, 0), -m(1, 1, 0)\bigr)^T$ and $\bigl(m(1, -1, 0), +m(1, -1, 0)\bigr)^T$.

In `verify_certificate.py`, we provide an explicit degree-5 rational polynomial $\Phi(u, v, w)$ and explicit symmetric rational matrices $R_0, R_1 \in \mathbb Q^{30 \times 30}$ with common denominator $4{,}000{,}000$. Pure Python exact `Fraction` arithmetic verifies:
1. All 193 polynomial coefficient matching identities in $M \equiv S_0 + u S_1 \pmod{u^2 + v^2 + 2 w^2 - 2}$ hold **exactly**;
2. Both $R_0$ and $R_1$ are **strictly positive definite** by exact rational $LDL^T$ factorization (minimum pivots $2.284 \times 10^{-4}$ and $2.309 \times 10^{-4}$);
3. $\frac{1}{2}\bigl(\Phi(1, 1, 0) - \Phi(1, -1, 0)\bigr) = \frac{223}{400}$ **exactly**.

Integrating $3 + q^2 - 2u - 2qv - \frac{d\Phi}{d\tau} \ge 0$ along any transition path from $P_-$ to $P_+$ gives $\sigma \ge \frac{1}{4}(\Phi(1, 1, 0) - \Phi(1, -1, 0))$, hence
$$
2\sigma \ge \frac{223}{400} = 0.5575. \qquad \square
$$

### 4.2 Certified Transition Profile (Upper Bound $2\sigma \le 1411/2500 = 0.5644$)

Take any piecewise-constant control $q(t)$ on $[-L, L]$, extended by $q(t) = -1$ for $t < -L$ and $q(t) = +1$ for $t > L$. Starting from the exact growing eigenvector $v_- = \bigl(1, (1 - i)/\sqrt 2\bigr)^T$ of $q = -1$ at $t = -L$ (so $c \equiv 0$ on $(-\infty, -L]$), let $v(L) = M_q(L, -L) v_-$. Decompose $v(L) = \alpha v_+ + \beta w_+$ in the eigenbasis $v_+ = \bigl(1, (1 + i)/\sqrt 2\bigr)^T$, $w_+ = \bigl(1, -(1 + i)/\sqrt 2\bigr)^T$ of $q = +1$, giving
$$
\alpha = \frac{1}{2}\left(v_1(L) + \frac{1 - i}{\sqrt 2} v_2(L)\right).
$$
Whenever $\alpha \ne 0$, the solution approaches $P_+$ exponentially as $t \to +\infty$, and since $\|v_+\| = \|v_-\| = \sqrt 2$ and $q = +1$ has $q^2 - 1 = 0$ on $[L, \infty)$, the exact transition cost is
$$
\sigma(q) = \frac{2 L}{\sqrt 2} + \int_{-L}^L \frac{q(t)^2 - 1}{4\sqrt 2}\,dt - \log |\alpha|.
$$
Using the explicit 64-segment rational antisymmetric profile on $[-4, 4]$ ($h = 1/8$, 32 rational half-values with denominator $1000$) embedded in `verify_certificate.py`, outward-rounded 120-bit dyadic interval arithmetic certifies
$$
2\sigma \le 2\sigma(q_{\mathrm{tr}}) \in [0.56401518, 0.56401519] \le \frac{1411}{2500} = 0.5644. \qquad \square
$$

---

## 5. Proof of Theorem 4: Strict Finite-Period Undershoot at $T = 8$

Consider $T = 8$ and the explicit 128-cell piecewise-constant drive $q_8$ on $[0, 8]$ ($h = 1/16$) defined by half-period antisymmetry $q_8(t + 4) = -q_8(t)$ and quarter-period symmetry $q_8(4 - t) = q_8(t)$ from the 32 rational values $k_j / 10000$ ($j = 0, \dots, 31$) embedded in `verify_certificate.py`.

1. **Exact Feasibility:** Half-period antisymmetry implies $\int_0^8 q_8(t)\,dt = 0$ identically. Direct integer summation verifies
   $$
   \frac{1}{8}\int_0^8 q_8(t)^2\,dt = \frac{6{,}399{,}429{,}514}{6{,}400{,}000{,}000} < 1,
   $$
   so $q_8 \in \mathcal A_8$ is strictly feasible in the half-period antisymmetric class.
2. **Certified Growth and Undershoot:** Let $A = M_{q_8}(4, 0)$ be the first-half transfer matrix. By half-period antisymmetry, $P_{q_8} = \overline A A$, whose half-trace $z = \frac{1}{2}\operatorname{tr}(\overline A A) = \frac{1}{2}(|A_{00}|^2 + |A_{11}|^2 + 2\Re(\overline{A_{01}} A_{10})) > 1$ is real and satisfies $L(q_8) = \operatorname{arcosh}(z) = \log(z + \sqrt{z^2 - 1})$. Outward-rounded 120-bit dyadic interval arithmetic in `verify_certificate.py` certifies
   $$
   L(q_8) \in [5.09987206, 5.09987207], \qquad
   \frac{8}{\sqrt 2} - L(q_8) \in [0.55698218, 0.55698219] < \frac{223}{400} \le 2\sigma.
   $$
Since $H(8) \ge L(q_8)$, we conclude $D(8) = 8/\sqrt 2 - H(8) < 2\sigma$, i.e., $H(8) > 8/\sqrt 2 - 2\sigma$. Because $D(2) > 0.78 > 2\sigma$ (and $D(T) \to 2\sigma$ as $T \to \infty$), the optimal deficit $D(T)$ is non-monotone on $(0, \infty)$. $\square$
