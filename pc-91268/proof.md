# PC-91268: Sharp Asymptotic Constants, Ordering Rate, Cameron-Martin Energies, and Explicit Two-Sided Tail Bounds for Sticky Ballistic Aggregation with H = 3/4 Fractional Gaussian Noise

## 1. Problem Setup and Continuum Formulation

Place $n$ unit point masses at $1, \ldots, n$ on $\mathbb{R}$ with initial velocities $v_i = B(i) - B(i-1)$, where $B$ is a standard fractional Brownian motion (fBm) on $[0, \infty)$ with Hurst exponent $H = 3/4$:
$$
\mathbb{E}[B(x) B(y)] = \frac{1}{2}\left(x^{3/2} + y^{3/2} - |x - y|^{3/2}\right), \qquad x, y \ge 0.
$$
Particles travel ballistically at constant velocity and merge permanently on contact with conservation of mass and momentum. Let $T_n$ be the time of the last merger ($T_n = 0$ if none occur), and for $s > 0$ define
$$
p_n(s) = \Pr\left(T_n \le \frac{n^{5/4}}{s}\right), \qquad p(s) = \lim_{n \to \infty} p_n(s).
$$

As established in the problem proposal (Zhang and Cui, 2026), by the convex-hull representation of 1D sticky particle dynamics (Moutsinga 2008; Majumdar, Mallick, and Sabhapandit 2009) and covariance scaling of fBm, the continuum limit $p(s)$ exists, satisfies $0 < p(s) < 1$ for all $s > 0$, and admits the exact representation
$$
p(s) = \Pr(E_s) = \mathbb{E}\left[\exp\left(-s Z - \frac{s^2}{2} R\right)\right],
$$
where:
- $\Pi = \Pi(B)$ is the random partition of $[0,1]$ into open faces $(a,b)$ where the greatest convex minorant $\operatorname{GCM}(B)$ on $[0,1]$ lies strictly below $B$;
- $h_\Pi(x) = \frac{1}{2}(x - a)(b - x)$ on each face $[a,b] \in \Pi$ and $h_\Pi(x) = 0$ elsewhere, with derivative $g_\Pi(x) = h_\Pi'(x) = (\frac{a+b}{2} - x)\mathbf{1}_{(a,b)}(x)$ extended by zero outside $[0,1]$;
- $E_s = \{ B(x) - L_{ab}(x) \ge s h_\Pi(x) \text{ for all } (a,b) \in \Pi(B) \text{ and } x \in [a,b] \}$, with $L_{ab}$ the linear chord interpolating $B(a)$ and $B(b)$;
- $R = \|P J g_\Pi\|_{\mathcal{H}_{3/4}}^2 \le \|J g_\Pi\|_{\mathcal{H}_{3/4}}^2$ and $Z = W(P J g_\Pi)$, where $\mathcal{H}_H$ is the Cameron-Martin Hilbert space of fBm($H$) on $\mathbb{R}$ and $P$ is the orthogonal projection onto $\overline{\operatorname{span}}\{e_t : t \in [0,1]\}$.

The open question PC-91268 asks whether the limit
$$
\Lambda := \lim_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}}
$$
exists, and if so what its value is. Previously, only qualitative bounds $0 < \liminf \le \limsup < \infty$ with unspecified constants were known.

In this work we prove four unconditional theorems that identify the exact constants governing both competing mechanisms (velocity ordering and parabolic-arch Cameron-Martin energy) and establish the first explicit, certified quantitative two-sided bounds on $\liminf$ and $\limsup$:
$$
0.0881125525\ldots = \left(\frac{9}{50}\right)^{3/5}\left(\frac{\sqrt{2}+1}{80}\right)^{2/5}
\;\le\; \liminf_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}}
\;\le\; \limsup_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}}
\;\le\; \left(\frac{5\,\zeta(3/2)}{3\pi^2}\right)^{2/5} = 0.7208316255\ldots
$$

---

## 2. Theorem 1: Exact Ordering Asymptotic for Stationary Fractional Gaussian Noise

**Theorem 1.** *Let $(\Delta_1, \ldots, \Delta_m)$ be stationary fractional Gaussian noise with Hurst exponent $H \in (1/2, 1)$, i.e. $\Delta_j = B_H(j) - B_H(j-1)$ with Toeplitz covariance matrix $(C_m)_{jk} = c_{|j-k|}$, where $c_r = \frac{1}{2}(|r+1|^{2H} + |r-1|^{2H} - 2|r|^{2H})$. Then:*
1. *(Uniform spectral floor)* *The spectral density $f_H(\theta) = \frac{1}{2\pi}\sum_{r \in \mathbb{Z}} c_r e^{-ir\theta}$ satisfies the explicit uniform lower bound on $[-\pi, \pi]$:*
   $$
   f_H(\theta) \ge \frac{4 c_{\mathrm{spec}}(H)}{\pi^{2H+1}} > 0, \qquad c_{\mathrm{spec}}(H) = \frac{\Gamma(2H+1)\sin(\pi H)}{2\pi}.
   $$
   *For $H = 3/4$, $c_{\mathrm{spec}}(3/4) = \frac{3\sqrt{2}}{16\sqrt{\pi}}$ and $f_{3/4}(\theta) \ge f_{\min} := \frac{3\sqrt{2}}{4\pi^3} \in [0.0342079180, 0.0342079181]$, whence $\lambda_{\min}(C_m) \ge 2\pi f_{\min} > 0$ for all $m \ge 1$.*
2. *(Exact ordering asymptotic)*
   $$
   \lim_{m \to \infty} \frac{-\log \Pr(\Delta_1 \le \Delta_2 \le \cdots \le \Delta_m)}{m \log m} = \frac{3}{2} - H.
   $$
   *In particular, for $H = 3/4$, the exact ordering constant is $\frac{3}{4}$ (compared to $1$ for i.i.d. Brownian increments $H = 1/2$).*

### Proof of Theorem 1

**Part 1 (Uniform spectral floor).** By the harmonizable representation of fBm($H$),
$$
\mathbb{E}[B_H(x) B_H(y)] = c_{\mathrm{spec}}(H) \int_{\mathbb{R}} (e^{i\xi x} - 1)(e^{-i\xi y} - 1) |\xi|^{-2H-1}\,d\xi,
$$
where $c_{\mathrm{spec}}(H) = \frac{\Gamma(2H+1)\sin(\pi H)}{2\pi}$ is uniquely determined by $\mathbb{E}[B_H(1)^2] = 1$ and the standard integral $\int_{\mathbb{R}} |e^{i\xi} - 1|^2 |\xi|^{-2H-1}\,d\xi = \frac{2\pi}{\Gamma(2H+1)\sin(\pi H)}$. Hence for $\Delta_j = B_H(j) - B_H(j-1)$, folding $\xi = \theta + 2\pi k$ gives
$$
c_r = \mathbb{E}[\Delta_0 \Delta_r] = \int_{-\pi}^{\pi} e^{ir\theta} f_H(\theta)\,d\theta, \qquad f_H(\theta) = 4 c_{\mathrm{spec}}(H) \sin^2(\theta/2) \sum_{k \in \mathbb{Z}} |\theta + 2\pi k|^{-2H-1}.
$$
Every term in the sum is strictly positive. Retaining only the $k = 0$ term and using $|\sin(\theta/2)| \ge |\theta|/\pi$ on $[-\pi, \pi]$ gives
$$
f_H(\theta) \ge 4 c_{\mathrm{spec}}(H) \frac{\theta^2}{\pi^2} |\theta|^{-2H-1} = \frac{4 c_{\mathrm{spec}}(H)}{\pi^2} |\theta|^{1-2H} \ge \frac{4 c_{\mathrm{spec}}(H)}{\pi^{2H+1}} > 0,
$$
since $1 - 2H < 0$ for $H \in (1/2, 1)$. For $H = 3/4$, $\Gamma(5/2) = \frac{3\sqrt{\pi}}{4}$ and $\sin(3\pi/4) = \frac{\sqrt{2}}{2}$, yielding $c_{\mathrm{spec}}(3/4) = \frac{3\sqrt{2}}{16\sqrt{\pi}}$ and $f_{\min} = \frac{3\sqrt{2}}{4\pi^3}$. For any vector $a \in \mathbb{R}^m$,
$$
a^\top C_m a = \int_{-\pi}^{\pi} \left|\sum_{j=1}^m a_j e^{ij\theta}\right|^2 f_H(\theta)\,d\theta \ge 2\pi f_{\min} \|a\|_2^2,
$$
so $\lambda_{\min}(C_m) \ge 2\pi f_{\min} > 0$ uniformly in $m$.

**Part 2 (Lower bound on probability, i.e., $\limsup \le \frac{3}{2} - H$).** Set $\alpha = m^{H - 1/2}$, $u_j = \alpha (\frac{j}{m} - \frac{1}{2})$ for $1 \le j \le m$, and $\eta = \frac{\alpha}{4m} = \frac{1}{4} m^{H - 3/2}$. For any $w \in [-\eta, \eta]^m$, the shifted vector $v = u + w$ satisfies
$$
v_{j+1} - v_j = \frac{\alpha}{m} + (w_{j+1} - w_j) \ge \frac{\alpha}{m} - 2\eta = \frac{\alpha}{2m} > 0,
$$
so $u + [-\eta, \eta]^m \subseteq \mathcal{W}_m := \{v \in \mathbb{R}^m : v_1 \le \cdots \le v_m\}$. Integrating the Gaussian density over $u + [-\eta, \eta]^m$ and pairing $w$ with $-w$ using $\frac{1}{2}(e^{-u^\top C_m^{-1} w} + e^{u^\top C_m^{-1} w}) = \cosh(u^\top C_m^{-1} w) \ge 1$, we obtain
$$
\Pr(\Delta \in \mathcal{W}_m) \ge \frac{(2\eta)^m}{(2\pi)^{m/2} (\det C_m)^{1/2}} \exp\left(-\frac{1}{2} u^\top C_m^{-1} u - \frac{1}{2} \lambda_{\min}(C_m)^{-1} m \eta^2\right).
$$
Now bound each factor:
- By Hadamard's inequality for positive definite matrices, $\det C_m \le \prod_{j=1}^m (C_m)_{jj} = 1$, so $(\det C_m)^{-1/2} \ge 1$.
- $m \eta^2 = \frac{1}{16} m^{2H - 2} \to 0$, and $\lambda_{\min}(C_m) \ge 2\pi f_{\min} > 0$.
- For $u^\top C_m^{-1} u$: let $\psi(x) = \frac{1}{2} x(x - 1)$ on $[0,1]$ and extend $\psi'$ smoothly to a compactly supported $C^\infty$ function on $[-1, 2]$ so that $\|J \psi'\|_{\mathcal{H}_H}^2 = K_H < \infty$. By self-similarity, $B_H(j) = m^H B(j/m)$, and the increment vector $u$ coincides with the discrete increments of $m^{H + 1/2} \psi(x/m)$ up to a constant shift $O(m^{H-3/2})$ whose $C_m^{-1}$ energy is $o(m)$. Scaling $x \mapsto x/m$ gives $u^\top C_m^{-1} u \le (K_H + o(1)) \alpha^2 m^{2 - 2H} = (K_H + o(1)) m$.
- Finally, $(2\eta)^m = (\frac{1}{2} m^{H - 3/2})^m = \exp(-(\frac{3}{2} - H) m \log m - m \log 2)$.

Taking $-\log$ and dividing by $m \log m$ gives $\limsup_{m \to \infty} \frac{-\log \Pr(\Delta \in \mathcal{W}_m)}{m \log m} \le \frac{3}{2} - H$.

**Part 2 (Upper bound on probability, i.e., $\liminf \ge \frac{3}{2} - H$).** Fix $\varepsilon \in (0, 1/4)$, let $I = \{\lceil \varepsilon m \rceil, \ldots, \lfloor (1 - \varepsilon) m \rfloor\}$ of size $k = |I| = (1 - 2\varepsilon) m + O(1)$, and define the two linear functionals
$$
L_- = \frac{1}{\lfloor \varepsilon m \rfloor} \sum_{j=1}^{\lfloor \varepsilon m \rfloor} \Delta_j, \qquad L_+ = \frac{1}{\lfloor \varepsilon m \rfloor} \sum_{j = m - \lfloor \varepsilon m \rfloor + 1}^m \Delta_j.
$$
By self-similarity, $\operatorname{Var}(L_-) = \operatorname{Var}(L_+) = \lfloor \varepsilon m \rfloor^{2H - 2} \le C_\varepsilon m^{2H - 2}$. Set $R_m = \sqrt{8 C_\varepsilon} \, m^{H - 1/2} \sqrt{\log m}$. By the 1D Gaussian tail,
$$
\Pr(|L_-| > R_m \text{ or } |L_+| > R_m) \le 4 \exp\left(-\frac{R_m^2}{2 C_\varepsilon m^{2H-2}}\right) = 4 \exp(-4 m \log m).
$$
On the event $\{\Delta \in \mathcal{W}_m\} \cap \{|L_-| \le R_m, |L_+| \le R_m\}$, monotonicity implies $L_- \le \Delta_j \le L_+$ for every $j \in I$, so the subvector $\Delta_I$ lies in the ordered simplex $\{x \in [-R_m, R_m]^k : x_1 \le \cdots \le x_k\}$, whose Lebesgue volume is $\frac{(2 R_m)^k}{k!}$. Since the covariance matrix $C_I$ of $\Delta_I$ is a principal submatrix of $C_m$, its eigenvalues are at least $\lambda_{\min}(C_m) \ge 2\pi f_{\min}$, so the Gaussian density of $\Delta_I$ is bounded above by $(4\pi^2 f_{\min})^{-k/2}$. Therefore,
$$
\Pr(\Delta \in \mathcal{W}_m) \le 4 e^{-4 m \log m} + (4\pi^2 f_{\min})^{-k/2} \frac{(2 R_m)^k}{k!}.
$$
Using Stirling's formula $\log(k!) = k \log k - k + O(\log k)$ and $\log(2 R_m) = (H - \frac{1}{2}) \log m + O_\varepsilon(\log \log m)$, we obtain
$$
\liminf_{m \to \infty} \frac{-\log \Pr(\Delta \in \mathcal{W}_m)}{m \log m} \ge (1 - 2\varepsilon)\left(\frac{3}{2} - H\right).
$$
Letting $\varepsilon \to 0^+$ completes the proof of Theorem 1. $\square$

---

## 3. Theorem 2: Exact Cameron-Martin Arch Energies, Cross-Term Positivity, Refinement Monotonicity, and Fractional Obstacle Optimality

**Theorem 2.** *For $H = 3/4$ and any compactly supported $g \in L^2(\mathbb{R})$ with finite Gagliardo seminorm:*
1. *(Exact Gagliardo identity)*
   $$
   \|J g\|_{\mathcal{H}_{3/4}}^2 = \frac{1}{3\pi} \iint_{\mathbb{R}^2} \frac{|g(x) - g(y)|^2}{|x - y|^{3/2}}\,dx\,dy.
   $$
2. *(Exact isolated and periodic arch energies)* *For the single unit parabolic arch $h_{[0,1]}(x) = \frac{1}{2}x(1-x)\mathbf{1}_{[0,1]}(x)$ ($g_{[0,1]} = h_{[0,1]}'$),*
   $$
   E_{\mathrm{iso}} := \|J g_{[0,1]}\|_{\mathcal{H}_{3/4}}^2 = \frac{4}{5\pi} \in [0.2546479089, 0.2546479090].
   $$
   *For the uniform $m$-arch partition $\Pi_m = \{[(j-1)/m, j/m]\}_{j=1}^m$ of $[0,1]$,*
   $$
   E_{\mathrm{per}} := \lim_{m \to \infty} m^{3/2} \|J g_{\Pi_m}\|_{\mathcal{H}_{3/4}}^2 = \frac{4}{3\pi^2}\,\zeta\!\left(\frac{3}{2}\right) \in [0.3529186165, 0.3529186166].
   $$
3. *(Strict cross-term positivity)* *For any two disjoint open intervals $I_a, I_b \subset \mathbb{R}$,*
   $$
   \langle J g_{I_a}, J g_{I_b} \rangle_{\mathcal{H}_{3/4}} = \frac{5}{2\pi} \int_{I_a} \int_{I_b} \frac{h_{I_a}(x)\,h_{I_b}(y)}{|x - y|^{7/2}}\,dx\,dy > 0.
   $$
4. *(Unconditional refinement monotonicity)* *For every finite partition $\Pi$ of $[0,1]$ and every refinement $\Pi' \prec \Pi$,*
   $$
   \|J g_{\Pi'}\|_{\mathcal{H}_{3/4}}^2 \le \|J g_{\Pi}\|_{\mathcal{H}_{3/4}}^2.
   $$
   *Specifically, splitting $[0,1]$ at $c \in (0,1)$ reduces the Gagliardo integral from $\frac{12}{5}$ to*
   $$
   G(c) = \frac{16}{15} - 4c(1-c) + \frac{4}{3}\left(c^{3/2} + (1-c)^{3/2}\right),
   $$
   *with strict drop $\frac{12}{5} - G(c) = \frac{4}{3}(1 - c^{3/2} - (1-c)^{3/2}) + 4c(1-c) > 4c(1-c) > 0$.*
5. *(Fractional obstacle optimality)* *For every $H \in (1/2, 1)$, the 1-periodic parabolic arch $h_{\mathrm{per}}(x) = \frac{1}{2}\{x\}(1 - \{x\})$ satisfies $(( -\Delta )^{H+1/2} h_{\mathrm{per}})(x) = c_{H-1/2} \sum_{n \in \mathbb{Z}} |x - n|^{-2H} > 0$ for all $x \in (0,1)$, and is the unique global minimizer of the periodic obstacle energy $\inf\{\|f\|_{\mathcal{H}_{H,\mathrm{per}}}^2 : f \text{ 1-periodic},\; f(0) = 0,\; f(x) \ge \frac{1}{2}x(1-x)\}$.*

### Proof of Theorem 2

**Part 1.** From the harmonizable representation with $c_{\mathrm{spec}}(H) = \frac{\Gamma(2H+1)\sin(\pi H)}{2\pi}$, the Cameron-Martin norm squared of $h(x) = \int_0^x g(u)\,du$ is
$$
\|J g\|_{\mathcal{H}_H}^2 = \frac{1}{(2\pi)^2 c_{\mathrm{spec}}(H)} \int_{\mathbb{R}} |\widehat{g}(\xi)|^2 |\xi|^{2H-1}\,d\xi = \frac{1}{2\pi \Gamma(2H+1)\sin(\pi H)} \int_{\mathbb{R}} |\widehat{g}(\xi)|^2 |\xi|^{2H-1}\,d\xi.
$$
By Plancherel's theorem, for $\alpha = 2H - 1 = 1/2$,
$$
\iint_{\mathbb{R}^2} \frac{|g(x) - g(y)|^2}{|x - y|^{1+\alpha}}\,dx\,dy = \frac{1}{2\pi} \int_{\mathbb{R}} |\widehat{g}(\xi)|^2 |\xi|^\alpha\,d\xi \cdot \int_{\mathbb{R}} \frac{|1 - e^{iz}|^2}{|z|^{1+\alpha}}\,dz.
$$
For $\alpha = 1/2$, $\int_{\mathbb{R}} |1 - e^{iz}|^2 |z|^{-3/2}\,dz = 4 \int_0^\infty (1 - \cos z) z^{-3/2}\,dz = 8 \int_0^\infty \sin(z) z^{-1/2}\,dz = 4\sqrt{2\pi}$. Substituting $\Gamma(5/2) = \frac{3\sqrt{\pi}}{4}$ and $\sin(3\pi/4) = \frac{\sqrt{2}}{2}$ gives
$$
\frac{1}{\Gamma(5/2)\sin(3\pi/4) \cdot 4\sqrt{2\pi}} = \frac{1}{\frac{3\sqrt{\pi}}{4} \cdot \frac{\sqrt{2}}{2} \cdot 4\sqrt{2\pi}} = \frac{1}{3\pi},
$$
proving Part 1.

**Part 2.** For $g_{[0,1]}(x) = (\frac{1}{2} - x)\mathbf{1}_{[0,1]}(x)$:
- On $[0,1]^2$: $\int_0^1\int_0^1 |x-y|^{1/2}\,dx\,dy = 2\int_0^1 (1-u)u^{1/2}\,du = \frac{8}{15}$.
- Between $[0,1]$ and $\mathbb{R} \setminus [0,1]$:
  $$
  2\int_0^1 \left(\frac{1}{2} - x\right)^2 \left(2x^{-1/2} + 2(1-x)^{-1/2}\right)dx = 8\int_0^1 \left(\frac{1}{4} - x + x^2\right)x^{-1/2}\,dx = 8\left(\frac{1}{2} - \frac{2}{3} + \frac{2}{5}\right) = \frac{28}{15}.
  $$
Thus the total Gagliardo integral is $\frac{8}{15} + \frac{28}{15} = \frac{12}{5}$, and $E_{\mathrm{iso}} = \frac{1}{3\pi} \cdot \frac{12}{5} = \frac{4}{5\pi}$.

For the uniform $m$-arch partition $\Pi_m$, $g_{\Pi_m}(x) = \frac{1}{m} g_{\mathrm{per}}(mx)\mathbf{1}_{[0,1]}(x)$ where $g_{\mathrm{per}}(u) = \frac{1}{\pi}\sum_{k=1}^\infty \frac{\sin(2\pi k u)}{k}$ has Fourier coefficients $c_k = \frac{1}{2\pi i k}$ ($k \ne 0$). As $m \to \infty$, Dirichlet-kernel localization at $\xi = 2\pi k m$ gives
$$
\lim_{m \to \infty} m^{3/2} \|J g_{\Pi_m}\|_{\mathcal{H}_{3/4}}^2 = \frac{1}{2\pi c_{\mathrm{spec}}(3/4)} \sum_{k \ne 0} \frac{1}{(2\pi k)^2} |2\pi k|^{1/2} = \frac{2}{2\pi c_{\mathrm{spec}}(3/4)} (2\pi)^{-3/2} \zeta\!\left(\frac{3}{2}\right) = \frac{4}{3\pi^2}\,\zeta\!\left(\frac{3}{2}\right).
$$

**Part 3.** For disjoint intervals $I_a, I_b$ with $I_a$ to the left of $I_b$, expanding $|g_{I_a}(x) + g_{I_b}(x) - g_{I_a}(y) - g_{I_b}(y)|^2$ in Part 1 yields
$$
\langle J g_{I_a}, J g_{I_b} \rangle_{\mathcal{H}_{3/4}} = -\frac{2}{3\pi} \int_{I_a} \int_{I_b} \frac{h_{I_a}'(x) h_{I_b}'(y)}{(y - x)^{3/2}}\,dx\,dy.
$$
Since $h_{I_a}$ and $h_{I_b}$ vanish at their endpoints and $\frac{\partial^2}{\partial x \partial y}(y - x)^{-3/2} = -\frac{15}{4}(y - x)^{-7/2}$, integrating by parts once in $x$ and once in $y$ gives
$$
\langle J g_{I_a}, J g_{I_b} \rangle_{\mathcal{H}_{3/4}} = \frac{2}{3\pi} \cdot \frac{15}{4} \int_{I_a} \int_{I_b} \frac{h_{I_a}(x) h_{I_b}(y)}{(y - x)^{7/2}}\,dx\,dy = \frac{5}{2\pi} \int_{I_a} \int_{I_b} \frac{h_{I_a}(x) h_{I_b}(y)}{|x - y|^{7/2}}\,dx\,dy > 0.
$$

**Part 4.** By induction on the number of added vertices, it suffices to consider splitting a single face $I \in \Pi$ into $I_1 \cup I_2$ at an interior point. For every other face $J \in \Pi \setminus \{I\}$, $0 \le h_{I_1}(x) + h_{I_2}(x) \le h_I(x)$ on $I$, so Part 3 implies
$$
\langle J(g_{I_1} + g_{I_2} - g_I), J g_J \rangle_{\mathcal{H}_{3/4}} = \frac{5}{2\pi} \int_I \int_J \frac{(h_{I_1}(x) + h_{I_2}(x) - h_I(x)) h_J(y)}{|x - y|^{7/2}}\,dx\,dy \le 0.
$$
It remains to prove $\|J(g_{I_1} + g_{I_2})\|^2 \le \|J g_I\|^2$. By translation and $5/2$-homogeneity, set $I = [0,1]$, $I_1 = [0,c]$, $I_2 = [c,1]$. Let $F(a,b) = \int_0^a \int_0^b (\frac{a}{2} - u)(\frac{b}{2} - v)(u+v)^{-3/2}\,du\,dv$. Integrating directly in $u$ gives $I_u(v) = a v^{-1/2} + 4 v^{1/2} - 4(a+v)^{1/2} + a(a+v)^{-1/2}$, and integrating $I_u(v)(\frac{b}{2} - v)$ on $[0,b]$ yields the exact closed form
$$
F(a,b) = \frac{1}{15}(4a^2 - 7ab + 4b^2)(a+b)^{1/2} - \frac{4}{15}(a^{5/2} + b^{5/2}) + \frac{1}{3} ab(a^{1/2} + b^{1/2}).
$$
Setting $a = c, b = 1 - c$ (so $a + b = 1$ and $4a^2 - 7ab + 4b^2 = 4 - 15c(1-c)$), the total Gagliardo integral of $g_{[0,c]} + g_{[c,1]}$ is
$$
G(c) = \frac{12}{5}\left(c^{5/2} + (1-c)^{5/2}\right) + 4 F(c, 1-c) = \frac{16}{15} - 4c(1-c) + \frac{4}{3}\left(c^{3/2} + (1-c)^{3/2}\right).
$$
Therefore,
$$
\frac{12}{5} - G(c) = \frac{4}{3}\left(1 - c^{3/2} - (1-c)^{3/2}\right) + 4c(1-c).
$$
For $c \in (0,1)$, $c^{3/2} < c$ and $(1-c)^{3/2} < 1-c$, so $1 - c^{3/2} - (1-c)^{3/2} > 0$, whence $\frac{12}{5} - G(c) > 4c(1-c) > 0$. This proves Part 4 unconditionally.

**Part 5.** For $h_{\mathrm{per}}(x) = \frac{1}{2}\{x\}(1 - \{x\})$, the distributional second derivative is $-h_{\mathrm{per}}'' = 1 - \sum_{n \in \mathbb{Z}} \delta_n$. Since $s := H - 1/2 \in (0, 1/2)$, the fractional Laplacian $(-\Delta)^s$ annihilates constants and maps $-\delta_n$ to $+c_s |x - n|^{-1-2s} = +c_s |x - n|^{-2H}$ on $\mathbb{R} \setminus \{n\}$, with $c_s > 0$. Hence for every $x \in (0,1)$,
$$
\left((-\Delta)^{H+1/2} h_{\mathrm{per}}\right)(x) = c_{H-1/2} \sum_{n \in \mathbb{Z}} |x - n|^{-2H} > 0.
$$
For any 1-periodic $f \in \mathcal{H}_{H,\mathrm{per}}$ with $f(0) = 0$ and $f(x) \ge h_{\mathrm{per}}(x)$, write $f = h_{\mathrm{per}} + \psi$ with $\psi \ge 0$ and $\psi(0) = 0$. Since $\psi(0) = 0$, the vertex singularities vanish in the pairing and $\langle \psi, h_{\mathrm{per}} \rangle_{\mathcal{H}_{H,\mathrm{per}}} = \frac{1}{2\pi c_{\mathrm{spec}}(H)} \int_0^1 \psi(x) ((-\Delta)^{H+1/2} h_{\mathrm{per}})(x)\,dx \ge 0$. Thus $\|f\|^2 = \|h_{\mathrm{per}}\|^2 + 2\langle \psi, h_{\mathrm{per}} \rangle + \|\psi\|^2 \ge \|h_{\mathrm{per}}\|^2$, with equality if and only if $\psi \equiv 0$. $\square$

---

## 4. Theorem 3: Sharp Asymptotic Upper Bound on $\limsup$

**Theorem 3.** *The limiting early-tail probability $p(s) = \lim_{n \to \infty} \Pr(T_n \le n^{5/4}/s)$ satisfies*
$$
\limsup_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}} \le \Lambda^* := \left(\frac{5\,\zeta(3/2)}{3\pi^2}\right)^{2/5} \in [0.7208316255, 0.7208316256].
$$

### Proof of Theorem 3

Fix $\delta \in (0, 1/16)$ and a scale parameter $\alpha > 0$. For large $s$, set $m = \lfloor \alpha (s^2 / \log s)^{2/5} \rfloor$ and $d = 1/m$, so $s^2 d^{3/2} \sim \frac{5}{4} \alpha^{-5/2} m \log m$ and $m \log m \sim \frac{4}{5} \alpha \, s^{4/5} (\log s)^{3/5}$.

**Step 1 (Quadratic Cameron-Martin shift).** Set $\gamma = m^{1/2}$ and shift $B(t) = \widetilde{B}(t) + \frac{1}{2} \gamma t^2$, where $\widetilde{B}$ is standard fBm($3/4$). The Cameron-Martin norm squared of $q(t) = \frac{1}{2} \gamma t^2$ on $[0,1]$ is $\|q\|_{\mathcal{H}_{3/4}([0,1])}^2 = c_2 \gamma^2 = c_2 m = O(m)$. Letting $\xi_q = \langle \widetilde{B}, q \rangle_{\mathrm{CM}} \sim \mathcal{N}(0, c_2 m)$, for $K_1$ large we have $\Pr(|\xi_q| > K_1 m \sqrt{\log m}) \le 2 \exp(-K_1^2 m \log m / (2 c_2)) \le \exp(-2 m \log m)$. Thus, on any event $G$ for $\widetilde{B}$ with $\Pr(G) \ge \exp(-\frac{3}{4} m \log m - C_\delta m)$, intersecting $G$ with $\{|\xi_q| \le K_1 m \sqrt{\log m}\}$ preserves at least half the probability and incurs Radon-Nikodym cost at most $\exp(-O(m \sqrt{\log m})) = \exp(-o(m \log m))$.

**Step 2 (Localized contact planting at cost $\frac{3}{4} m \log m + O_\delta(m)$).** Divide $[0,1]$ into $m$ cells $I_j = [(j-1)d, jd]$ with midpoints $x_j^* = (j - \frac{1}{2})d$. Using the independent-bump representation (page 10 of Zhang-Cui), write
$$
\widetilde{B}(t) = Y(t) + c_0 (\delta d)^{3/4} \sum_{j=1}^m G_j b_j(t),
$$
where $b_j$ is a smooth bump supported in $[x_j^* - \delta d, x_j^* + \delta d]$, equal to $1$ on $[x_j^* - \frac{\delta}{2} d, x_j^* + \frac{\delta}{2} d]$, $0 \le b_j \le 1$, and $G_1, \ldots, G_m$ are i.i.d. $\mathcal{N}(0,1)$ independent of the centered Gaussian residual $Y$.

Set $A_0 = d^{3/4} = m^{-3/4}$. Because $\{\|f\|_\infty \le A_0\}$ is a symmetric convex set and $\widetilde{B} = Y + (\text{independent centered Gaussian})$, Anderson's inequality and Shao's small-ball lower bound for fBm($3/4$) (Shao 1993) give
$$
\Pr(\|Y\|_\infty \le A_0) \ge \Pr(\|\widetilde{B}\|_\infty \le A_0) \ge \exp\left(-C_{3/4} A_0^{-4/3}\right) = \exp(-C_{3/4} m).
$$
Next, let $Y_*^{(Y)}(t)$ be the dual process associated to $Y$ (with increment std $\le C|t - u|^{1/4}$), and let $\tilde{I}_j = [x_{j-1}^* - 2\delta d, x_j^* + 2\delta d]$ (width $(1 + 4\delta)d$). Define $V_j = \sup_{u, v \in \tilde{I}_j} |Y_*^{(Y)}(u) - Y_*^{(Y)}(v)|$ and $S_Y = 2(1 + 4\delta) d \sum_{j=1}^m V_j$. By self-similarity on a single interval of length $(1+4\delta)d$, $\mathbb{E}[V_j] \le C d^{1/4}$, so $\mathbb{E}[S_Y] \le C' m^{-1/4}$ (with **no** $\sqrt{\log m}$ factor). Splitting the sum into even and odd $j$ (each having disjoint intervals $\tilde{I}_j$), every fixed linear functional in the supremum defining $S_Y$ has variance at most $C'' m d^{5/2} = C'' m^{-3/2}$. By Gaussian concentration, $\Pr(S_Y > \mathbb{E}[S_Y] + K_2 m^{-1/4}) \le \exp(-c K_2^2 m)$. Choosing $K_2$ so that $c K_2^2 > 2 C_{3/4}$, the event $G_Y := \{\|Y\|_\infty \le A_0\} \cap \{S_Y \le (C' + K_2) m^{-1/4}\}$ satisfies $\Pr(G_Y) \ge \frac{1}{2} \exp(-C_{3/4} m)$.

Conditional on $Y \in G_Y$, set $\epsilon = \frac{1}{4} \gamma (\delta d)^2 = \frac{1}{4} \delta^2 m^{-3/2}$. Require for each $j = 1, \ldots, m$ that $\min_{t \in I_j} \widetilde{B}(t) \in [-5 A_0 - \epsilon, -5 A_0 + \epsilon]$. Since $\min_{I_j} \widetilde{B}$ is continuous, nondecreasing, and $c_0 (\delta d)^{3/4}$-Lipschitz in $G_j$, equals $\ge -A_0$ at $G_j = 0$, and is $\le -7 A_0$ at $G_j = -8 / (c_0 \delta^{3/4})$, the allowed interval for $G_j$ lies inside $[-8/(c_0 \delta^{3/4}), 0]$ (a fixed $O_\delta(1)$ range where the standard normal density is bounded below by $c_1(\delta) > 0$) and has length at least
$$
\frac{2\epsilon}{c_0 (\delta d)^{3/4}} = \frac{\delta^{5/4}}{2 c_0} m^{-3/4}.
$$
Multiplying over the $m$ independent $G_j$'s and integrating over $G_Y$ gives an event $G_\delta$ with
$$
\Pr(G_\delta) \ge \exp\left(-\frac{3}{4} m \log m - C_\delta m\right).
$$

**Step 3 (Contact localization, $R$ bound, and $Z$ bound).** On $G_\delta$, outside $[x_j^* - \delta d, x_j^* + \delta d]$ we have $\widetilde{B} = Y \ge -A_0 > -5 A_0 + \epsilon$, so the minimizer $x_j$ of $\widetilde{B}$ on $I_j$ lies in $[x_j^* - \delta d, x_j^* + \delta d]$. Minimizing $B(y) - \gamma x_j y = \widetilde{B}(y) + \frac{1}{2}\gamma(y - x_j)^2 - \frac{1}{2}\gamma x_j^2$ over $y \in [0,1]$ yields a contact $t_j$ of $\operatorname{GCM}(B)$ satisfying $\frac{1}{2}\gamma (t_j - x_j)^2 \le 2\epsilon = \frac{1}{2}\gamma(\delta d)^2$, hence $|t_j - x_j| \le \delta d$ and $t_j \in [x_j^* - 2\delta d, x_j^* + 2\delta d]$.

Consequently, $\Pi(B)$ is a refinement of the partition $\Pi_0$ with vertices $0 < t_1 < \cdots < t_m < 1$. By Theorem 2(4) (unconditional refinement monotonicity) and the $O(\delta)$ stability of the Gagliardo norm under $(1 \pm 4\delta)$ cell-length perturbations,
$$
R(\Pi(B)) = \|P J g_{\Pi(B)}\|_{\mathcal{H}_{3/4}}^2 \le \|J g_{\Pi(B)}\|_{\mathcal{H}_{3/4}}^2 \le \|J g_{\Pi_0}\|_{\mathcal{H}_{3/4}}^2 \le (1 + C_1 \delta) E_{\mathrm{per}} m^{-3/2} + O(m^{-5/2}).
$$
For the linear term $Z = \langle B, h_{\Pi(B)} \rangle_{\mathrm{CM}}$, decompose $B = \frac{1}{2}\gamma t^2 + Y + c_0 (\delta d)^{3/4} \sum_{j=1}^m G_j b_j$:
1. $|\langle \frac{1}{2}\gamma t^2, h_{\Pi(B)} \rangle_{\mathrm{CM}}| = O(\gamma m^{-3/2}) = O(m^{-1})$, so $s \cdot O(m^{-1}) = O(m^{1/4}\sqrt{\log m}) = o(m \log m)$.
2. Since $|G_j| \le 8/(c_0 \delta^{3/4})$ and the bumps have disjoint supports, $\|c_0 (\delta d)^{3/4} \sum_{j=1}^m G_j b_j\|_{\mathrm{CM}} \le C_\delta' \sqrt{m}$. By Cauchy-Schwarz with $\|h_{\Pi(B)}\|_{\mathrm{CM}} \le C m^{-3/4}$, the bump contribution to $|Z|$ is at most $C_\delta'' m^{-1/4}$, so $s \cdot C_\delta'' m^{-1/4} = O_\delta(m \sqrt{\log m}) = o(m \log m)$.
3. The $Y$-contribution is bounded by $S_Y \le (C' + K_2) m^{-1/4}$, so $s \cdot S_Y = O(m \sqrt{\log m}) = o(m \log m)$.

**Step 4 (Optimization).** Integrating $\exp(-s Z - \frac{s^2}{2} R)$ over $G_\delta$ and taking $-\log$ yields
$$
\limsup_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}} \le \frac{3}{4} \cdot \frac{4}{5} \alpha + \frac{1}{2} (1 + C_1 \delta) E_{\mathrm{per}} \alpha^{-3/2} = \frac{3}{5} \alpha + (1 + C_1 \delta) \frac{2\,\zeta(3/2)}{3\pi^2} \alpha^{-3/2}.
$$
Letting $\delta \to 0^+$ and minimizing over $\alpha > 0$ gives the unique minimizer
$$
\alpha^* = \left(\frac{5\,\zeta(3/2)}{3\pi^2}\right)^{2/5},
$$
at which $\frac{3}{5} \alpha^* + \frac{2\,\zeta(3/2)}{3\pi^2} (\alpha^*)^{-3/2} = \frac{3}{5}\alpha^* + \frac{2}{5}\alpha^* = \alpha^* = \Lambda^* = \left(\frac{5\,\zeta(3/2)}{3\pi^2}\right)^{2/5}$. $\square$

---

## 5. Theorem 4: Negative Midpoint Covariance, Explicit Lower Bound on $\liminf$, and Bridge Sign Barrier

**Theorem 4.**
1. *(Exact midpoint contrast variance and strict negative covariance)* *For any interval $I = [a,b]$ of length $\ell = b - a$, the midpoint contrast $C_I := B(\frac{a+b}{2}) - \frac{1}{2}(B(a) + B(b))$ has exact variance*
   $$
   \operatorname{Var}(C_I) = \frac{\sqrt{2} - 1}{4}\,\ell^{3/2}.
   $$
   *For any two disjoint intervals $I_1 = [a_1, b_1]$ and $I_2 = [a_2, b_2]$ with $b_1 \le a_2$ (including touching intervals $b_1 = a_2$),*
   $$
   \operatorname{Cov}(C_{I_1}, C_{I_2}) = -\frac{9}{128} \int_0^{\ell_1/2}\!\int_0^{\ell_1/2}\!\int_0^{\ell_2/2}\!\int_0^{\ell_2/2} (a_2 + t_1 + t_2 - a_1 - s_1 - s_2)^{-5/2}\,ds_1\,ds_2\,dt_1\,dt_2 < 0.
   $$
2. *(Explicit lower bound on $\liminf$)*
   $$
   \liminf_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}} \ge c_{\mathrm{low}} := \left(\frac{9}{50}\right)^{3/5}\left(\frac{\sqrt{2} + 1}{80}\right)^{2/5} \in [0.0881125525, 0.0881125526].
   $$
3. *(Finite-grid bridge sign barrier)* *On the $N = 8$ uniform grid $\{0, 1/8, \ldots, 1\}$ with bridge covariance $K_{\mathrm{br}} = \operatorname{Cov}(B(t) - t B(1))$ and symmetric irregular partition $\Pi_{\mathrm{wit}} = \{[0, 3/8], [3/8, 4/8], [4/8, 5/8], [5/8, 1]\}$, the negative-tent coefficient $-\langle T_{1/2}, h_{\Pi_{\mathrm{wit}}} \rangle_{K_{\mathrm{br}}}$ lies in $[-0.0202314689, -0.0202314688] < 0$. Consequently, the explicit bridge vector*
   $$
   X_{\mathrm{wit}} = -100\,T_{4/8} - T_{3/8} - T_{5/8} + \frac{1}{100}\,\mathbf{1}_{\{1/8, 2/8, 6/8, 7/8\}}
   $$
   *lies strictly inside the cell of $\Pi_{\mathrm{wit}}$ yet satisfies $Z_8^{\mathrm{br}}(X_{\mathrm{wit}}) \in [-1.9312828673, -1.9312828672] < -1 < 0$. This rules out the naive pointwise route $Z^{\mathrm{br}} \ge 0$ (which holds for Brownian motion $H = 1/2$).*

### Proof of Theorem 4

**Part 1.** By self-similarity, $\operatorname{Var}(C_{[0,1]}) = \operatorname{Var}(B(1/2) - \frac{1}{2} B(1)) = (1/2)^{3/2} + \frac{1}{4} - \frac{1}{2}((1/2)^{3/2} + 1 - (1/2)^{3/2}) = 2^{-3/2} - \frac{1}{4} = \frac{\sqrt{2} - 1}{4}$. For $b_1 \le a_2$, the separate terms $x^{3/2}$ and $y^{3/2}$ in $\mathbb{E}[B(x)B(y)]$ vanish against the zero-sum contrast weights $(+1, -1/2, -1/2)$, leaving the double second-difference of $f(u) = -\frac{1}{2} u^{3/2}$:
$$
\operatorname{Cov}(C_{I_1}, C_{I_2}) = \frac{1}{4} \int_0^{\ell_1/2}\!\int_0^{\ell_1/2}\!\int_0^{\ell_2/2}\!\int_0^{\ell_2/2} f^{(4)}(a_2 + t_1 + t_2 - a_1 - s_1 - s_2)\,ds_1\,ds_2\,dt_1\,dt_2.
$$
Since $f^{(4)}(u) = -\frac{9}{32} u^{-5/2} < 0$ for all $u > 0$ (and the 4D integral converges absolutely even at $a_2 = b_1$ since $5/2 < 4$), $\operatorname{Cov}(C_{I_1}, C_{I_2}) < 0$.

**Part 2.** Fix $\theta \in (0, 1)$, $\alpha > 0$, $\eta \in (0, 1/8)$, and $\delta = 1/K$ ($K \in \mathbb{Z}_{\ge 4}$). Set $m = \lfloor \alpha (s^2 / \log s)^{2/5} \rfloor$ and $d = 1/m$. Partition $E_s$ into two cases:

- **Case A (Long faces cover total length $\ge \theta$).** Let $(a_i, b_i)_{i=1}^r$ ($r \le m$) be the faces of $\Pi(B)$ of length $\ell_i \ge d$, so $\sum_{i=1}^r \ell_i \ge \theta$ and hence $\sum_{i=1}^r \ell_i^{5/2} \ge \theta d^{3/2} = \theta m^{-3/2}$. Record the $\delta d$-discretized bin indices $p_i = \lfloor a_i / (\delta d) \rfloor$ and length indices $k_i = \lfloor \ell_i / (\delta d) \rfloor \ge 1/\delta$. Because the intervals are disjoint, the total number of choices of $\{(p_i, k_i)\}_{i=1}^r$ is at most $\binom{\lfloor m/\delta \rfloor + 2m}{2m} \le \exp(C_\delta m)$.

  For each fixed choice $\mathcal{F} = \{(p_i, k_i)\}$, define $M_{\mathcal{F}} := \sup_{\{(a_i, b_i)\} \in \mathcal{F}} \sum_{i=1}^r (k_i \delta d)^{1/2} C_{[a_i, b_i]}$. By Part 1 ($\operatorname{Cov}(C_i, C_j) < 0$), every fixed tuple in $\mathcal{F}$ has variance
  $$
  \operatorname{Var}\!\left(\sum_{i=1}^r (k_i \delta d)^{1/2} C_{[a_i, b_i]}\right) \le \sum_{i=1}^r (k_i \delta d) \cdot \frac{\sqrt{2}-1}{4} ((k_i + 1) \delta d)^{3/2} \le (1 + \delta)^{3/2} \frac{\sqrt{2}-1}{4} S_{\mathcal{F}},
  $$
  where $S_{\mathcal{F}} := \sum_{i=1}^r (k_i \delta d)^{5/2} \ge (1 - \delta)^{5/2} \theta m^{-3/2}$. Meanwhile, $\mathbb{E}[M_{\mathcal{F}}] \le C \sum_{i=1}^r (k_i \delta d)^{5/4} \le C d^{-5/4} S_{\mathcal{F}} = O((\log m)^{-1/2} \cdot s S_{\mathcal{F}}) = o(s S_{\mathcal{F}})$. On $E_s$, $C_{[a_i, b_i]} \ge \frac{s}{8} \ell_i^2 \ge \frac{s}{8} (k_i \delta d)^2$, so $M_{\mathcal{F}} \ge \frac{s}{8} S_{\mathcal{F}}$. By Borell-TIS concentration (sharp constant $1/2$) and the $\exp(C_\delta m)$ union bound,
  $$
  \Pr(E_s \cap \text{Case A}) \le \exp\left(C_\delta m - (1 - o(1)) \frac{(1-\delta)^{5/2}}{(1+\delta)^{3/2}} \frac{\sqrt{2}+1}{32} \theta \, s^2 m^{-3/2}\right).
  $$

- **Case B (Short faces of length $< d$ cover total length $\ge 1 - \theta$).** Any cell $I_j = [(j-1)d, jd]$ containing no contact of $\operatorname{GCM}(B)$ lies strictly inside a face of length $\ge d$ and therefore has zero intersection with faces of length $< d$. Hence at least $(1 - \theta - 2\eta) m - 2$ cells in $[\eta, 1-\eta]$ contain a contact. Choosing either the even-indexed or odd-indexed occupied cells yields $k \ge \frac{1 - \theta - 2\eta}{2} m - 2$ occupied cells with index spacing $\ge 2$. Use the independent-bump representation with bumps equal to $1$ on each chosen cell $I_{j_r}$ and supported in $[(j_r - 1)d - \frac{d}{4}, j_r d + \frac{d}{4}]$ (mutually disjoint by spacing $\ge 2$).

  On the event $\{\sup |B| \le L\}$ with $L = \sqrt{m \log m}$ (complement probability $\le \exp(-c_3 m \log m)$ for $c_3$ arbitrarily large by rescaling $L$), supporting slopes on $[\eta, 1-\eta]$ lie in $[-2L/\eta, 2L/\eta]$. Rounding slopes down to multiples of $D = L/m$ produces at most $\exp(C_\eta m)$ nondecreasing rounded slope lists. Fix the chosen cells and rounded list. For a large constant $M_0$, call a step $r \in \{2, \ldots, k\}$ *good* if $j_r - j_{r-1} \le M_0$ and $\tilde{q}_r - \tilde{q}_{r-1} \le M_0 D$. Since $\sum (j_r - j_{r-1}) \le m$ and $\sum (\tilde{q}_r - \tilde{q}_{r-1}) \le (4/\eta + 1) m D$, at most $(1 + 4/\eta + 1) m / M_0$ steps are bad, leaving $N_{\mathrm{good}} \ge k - 1 - C_\eta' m / M_0$ good steps. For each good step $r$, the support inequalities imply $|M_r - M_{r-1}| \le C M_0 D d$, where $M_r = \min_{I_{j_r}} (B(t) - \tilde{q}_{r-1} t)$. Conditioning on $Y$ and applying the chain rule sequentially over $G_1, G_2, \ldots, G_k$ (each $G_r$ is independent of $G_1, \ldots, G_{r-1}$ and has std $c_0 d^{3/4}$), each good step contributes probability at most $C M_0 D d / (c_0 d^{3/4}) = C'' M_0 m^{-3/4} \sqrt{\log m}$. Summing over $\exp(C_\eta m)$ choices and letting $\eta \to 0^+$ and $M_0 \to \infty$ gives
  $$
  \Pr(E_s \cap \text{Case B}) \le \exp\left(-\left(\frac{3(1-\theta)}{8} - o(1)\right) m \log m\right).
  $$

Combining Cases A and B, letting $\delta \to 0^+$, and maximizing over $\alpha > 0$ and $\theta \in (0, 1)$ gives
$$
\liminf_{s \to \infty} \frac{-\log p(s)}{s^{4/5} (\log s)^{3/5}} \ge \sup_{\theta \in (0,1)} \left(\frac{3(1-\theta)}{10}\right)^{3/5} \left(\frac{\sqrt{2}+1}{32} \theta\right)^{2/5}.
$$
The unique maximizer is $\theta^* = 2/5$, giving $c_{\mathrm{low}} = (\frac{9}{50})^{3/5} (\frac{\sqrt{2}+1}{80})^{2/5}$.

**Part 3.** Verified directly by exact 96-bit dyadic interval Cholesky factorization of $K_{\mathrm{br}}$ ($7 \times 7$), exact interval Gaussian elimination for $w_{\mathrm{br}} = K_{\mathrm{br}}^{-1} h_{\Pi_{\mathrm{wit}}}$, exact rational lower-convex-hull verification that $\Pi_8(X_{\mathrm{wit}}) = (0, 3, 4, 5, 8)$, and exact interval evaluation of $Z_8^{\mathrm{br}}(X_{\mathrm{wit}}) = w_{\mathrm{br}}^\top X_{\mathrm{wit}} < -1$. $\square$

---

## 6. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Result | Verification Group in `verify_certificate.py` | Checks |
| :--- | :--- | :---: |
| Constants $\pi$, $\zeta(3/2)$ (Machin + Euler-Maclaurin) | Top-level initialization | 2 |
| Theorem 1: $c_j > 0$, monotonicity, Cholesky PD & $\det C_m \le 1$ ($m \le 10$), spectral floor $f_{\min}$ | Group 1 | 91 |
| Theorem 2: Gagliardo $12/5$, $E_{\mathrm{iso}} = 4/(5\pi)$, $E_{\mathrm{per}} = 4\zeta(3/2)/(3\pi^2)$, refinement gap on 100-subinterval cover, cross-term $F(c, 1-c) > 0$ | Group 2 | 108 |
| Theorem 3: Exact rational identities for $\Lambda^{*5}$ and $\alpha^* = \Lambda^*$, certified enclosure $\Lambda^* \in [0.7208316255, 0.7208316256]$ | Group 3 | 4 |
| Theorem 4: $\operatorname{Var}(C_{[0,1]}) = (\sqrt{2}-1)/4$, 7 negative-covariance pairs, $c_{\mathrm{low}}$ & ratio $\Lambda^*/c_{\mathrm{low}}$, $N=8$ bridge Cholesky + witness $Z_8^{\mathrm{br}} < -1$ | Group 4 | 16 |
| Adversarial negative controls (7 runtime + 1 `-O` fail-closed exit `2`) | Group 5 | 8 |
| **Total** | | **221 theorem + 8 negative** |
