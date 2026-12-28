# Effective Global Root-Trapping, Explicit Spectral Bounds, and Certified Half-Line Constant for Knudsen Tube Transmission vs. Escape Lengths

**Problem:** Physics Commons **PC-91254** (Issue #11226: *Do transmission and escape give the same effective vacuum tube length exactly once?*).

**Status:** Certified **Partial progress** (5 unconditional theorems verified by 41/41 exact 96-bit dyadic rational-interval checks and 6/6 adversarial negative controls in `verify_certificate.py`).

---

## 1. Setup and Notation

Consider the open unit-radius right circular cylinder $(0, L) \times B_1(0) \subset \mathbb{R}^3$ of length $L > 0$, with absorbing ends at $x = 0, L$ and diffuse cosine-law side reflections at unit speed. Between side collisions, the signed axial displacement $s \in \mathbb{R}$ and azimuth change $\phi \in [0, 2\pi)$ have chord length $b = 2\sin(\phi/2)$, flight time $d = \sqrt{s^2 + b^2}$, and joint density
$$
w(s, \phi) = \frac{b^4}{4\pi (s^2 + b^2)^2}.
$$
The marginal axial density $p(s)$ and its first two tail integrals $q(s), g(s)$ for $s \ge 0$ (with $t = \sqrt{s^2 + 4}$) are
$$
p(s) = \frac{1}{2}\!\left(1 - \frac{s(s^2 + 6)}{t^3}\right), \qquad
q(s) = \int_s^\infty p(y)\,dy = \frac{2g(s)}{t}, \qquad
g(s) = \int_s^\infty (y - s)p(y)\,dy = \frac{2}{(s + t)^2}.
$$
The flight moments are $\mathbb{E}[d] = 2$, $\mathbb{E}[d^2] = 16/3$, $\mathbb{E}[s^2] = 8/3$, so $a := \mathbb{E}[s^2]/2 = 4/3$ and the infinite-tube diffusivity is $D = a / \mathbb{E}[d] = 2/3$.

For $u \in L^2_{\mathrm{loc}}(\mathbb{R})$, define the nonlocal Dirichlet energy
$$
\mathcal{E}(u) = \int_0^\infty p(s) \int_{\mathbb{R}} (u(x + s) - u(x))^2\,dx\,ds = \frac{1}{2}\iint_{\mathbb{R}^2} p(x - y)(u(x) - u(y))^2\,dx\,dy.
$$
Let $K$ be convolution with $p$ restricted to $L^2(0, L)$, and $A = I - K$.
- **Steady transmission:** $T(L) = 2 E_L$, where $E_L = \min\{\mathcal{E}(u) : u = 0 \text{ on } (-\infty, 0),\; u = 1 \text{ on } (L, \infty)\}$, and $\ell_s(L) = \frac{4D}{T(L)} = \frac{a}{E_L}$.
- **Late-time escape:** For $\lambda \ge 0$, let $K_\lambda$ on $L^2(0, L)$ have kernel $k_\lambda(s) = \int_0^{2\pi} w(s, \phi) e^{\lambda d}\,d\phi$, with spectral radius $\rho_L(\lambda)$. The escape rate $\gamma(L)$ is the unique positive root of $\rho_L(\gamma(L)) = 1$, and $\ell_e(L) = \pi\sqrt{D/\gamma(L)}$.
- **Effective-length difference:** $\Delta(L) := \ell_e(L) - \ell_s(L)$. Defining $\lambda_s(L) := \frac{\pi^2 D}{\ell_s(L)^2} = \frac{3\pi^2}{8} E_L^2$, strict increase of $\rho_L(\lambda)$ gives
$$
\Delta(L) > 0 \iff \rho_L(\lambda_s(L)) > 1, \qquad
\Delta(L) < 0 \iff \rho_L(\lambda_s(L)) < 1.
$$
- **Half-line boundary constant:** On the completion of compactly supported $L^2(0, \infty)$ functions (extended by zero to $(-\infty, 0)$) under the norm $\mathcal{E}^{1/2}$, let $G(u) := \int_0^\infty g(x) u(x)\,dx$ and define
$$
B := \|G\|_{\mathcal{E}^*(\mathbb{R}_+)}^2 = \sup_{u \neq 0} \frac{G(u)^2}{\mathcal{E}(u)} = \sup_{u} \big(2G(u) - \mathcal{E}(u)\big).
$$
- **Unit-slope trials:** $f(x) = \min(L, \max(0, x))$ and $v(x) = \frac{L}{\pi}\sin(\pi x/L)\mathbf{1}_{(0, L)}(x)$, with $G_l(u) = \int_0^L g(x) u(x)\,dx$ and $G_r(u) = \int_0^L g(L - x) u(x)\,dx$ on $L^2(0, L)$.

In the proposers' baseline analysis (Zhang and Cui, commit `3203579`), $\Delta(L)$ is shown to be real analytic on $(0, \infty)$, negative on $(0, 1/4]$, with $\lim_{L\to\infty}\Delta(L) = C_\infty \in (0.19555, 0.19556)$ via a non-constructive compactness argument, and opposite strict signs at $L = 86$ and $L = 87$. No explicit upper cutoff $L_{\mathrm{hi}}$ above which $\Delta(L) > 0$ was established, no explicit lower bound on eigenvalues $\mu_k(L)$ was proved, and no two-sided bound on $B$ was known. The five theorems below resolve all of these analytic bottlenecks unconditionally.

---

## 2. Theorem 1: Exact Fourier Symbol and Explicit Global Spectral Lower Bounds

**Theorem 1.** *Let $P(\xi) = \int_{\mathbb{R}} p(s) e^{i\xi s}\,ds$ be the Fourier transform of $p$. Then:*
1. *(Exact closed form)* *For all $\xi \in \mathbb{R}$,*
$$
1 - P(\xi) = \frac{1}{8}\int_0^{2\pi} b\big(1 - (1 + b|\xi|)e^{-b|\xi|}\big)\,d\phi, \qquad b = 2\sin(\phi/2).
$$
2. *(Rational lower bound)* *For all $\xi \in \mathbb{R}$ and every $\varepsilon > 0$, setting $c_\varepsilon := 2 + \frac{4}{9\varepsilon}$,*
$$
1 - P(\xi) \ge \frac{a\xi^2}{1 + \frac{4}{3}|\xi| + 2\xi^2} \ge \frac{a\xi^2}{(1 + \varepsilon) + c_\varepsilon \xi^2}.
$$
3. *(Explicit global eigenvalue bounds)* *For every $L > 0$, every $k \ge 1$, and every $\varepsilon > 0$, the $k$-th smallest eigenvalue $\mu_k(L)$ of $A = I - K$ on $L^2(0, L)$ satisfies*
$$
\mu_k(L) \ge \frac{a \omega_k^2}{(1 + \varepsilon) + c_\varepsilon \omega_k^2}, \qquad \text{where } \omega_k \ge \frac{k\pi}{L + 2\alpha_\varepsilon}, \quad \alpha_\varepsilon := \sqrt{\frac{c_\varepsilon}{1 + \varepsilon}}.
$$

**Proof.**
1. For fixed $b > 0$, the standard contour integral $\int_{\mathbb{R}} \frac{e^{i\xi s}}{s^2 + b^2}\,ds = \frac{\pi}{b}e^{-b|\xi|}$ differentiated with respect to $b$ gives
$$
\int_{\mathbb{R}} \frac{-2b\,e^{i\xi s}}{(s^2 + b^2)^2}\,ds = -\frac{\pi}{b^2}(1 + b|\xi|)e^{-b|\xi|}
\implies
\int_{\mathbb{R}} \frac{b^4 e^{i\xi s}}{4\pi(s^2 + b^2)^2}\,ds = \frac{b}{8}(1 + b|\xi|)e^{-b|\xi|}.
$$
Integrating over $\phi \in [0, 2\pi)$ by Fubini's theorem (valid since $w \in L^1$) yields $P(\xi) = \frac{1}{8}\int_0^{2\pi} b(1 + b|\xi|)e^{-b|\xi|}\,d\phi$. Since $\frac{1}{8}\int_0^{2\pi} 2\sin(\phi/2)\,d\phi = 1$, subtracting from $1$ gives (1).

2. For all $u \ge 0$, expanding the exponential series gives the exact identity
$$
e^u\!\left(1 + \frac{2}{3}u\right) - (1 + u)\!\left(1 + \frac{2}{3}u + \frac{1}{2}u^2\right) = \sum_{k=4}^\infty \left(\frac{1}{k!} + \frac{2}{3(k - 1)!}\right) u^k \ge 0.
$$
Rearranging yields $(e^u - 1 - u)\!\left(1 + \frac{2}{3}u + \frac{1}{2}u^2\right) \ge \frac{1}{2}u^2 e^u$, hence
$$
1 - (1 + u)e^{-u} \ge \frac{u^2 / 2}{1 + \frac{2}{3}u + \frac{1}{2}u^2} \qquad (\forall\, u \ge 0).
$$
Since $0 \le b = 2\sin(\phi/2) \le 2$, we have $u = b|\xi| \le 2|\xi|$ and therefore $1 + \frac{2}{3}u + \frac{1}{2}u^2 \le 1 + \frac{4}{3}|\xi| + 2\xi^2$ uniformly in $\phi$. Integrating over $\phi \in [0, 2\pi)$ and using $\frac{1}{16}\int_0^{2\pi} b^3\,d\phi = \frac{1}{2}\int_0^{2\pi}\sin^3(\phi/2)\,d\phi = \frac{4}{3} = a$ gives the first inequality in (2). The second follows from AM-GM: $\frac{4}{3}|\xi| \le \varepsilon + \frac{4}{9\varepsilon}\xi^2$.

3. Put $\alpha = \alpha_\varepsilon = \sqrt{c_\varepsilon/(1 + \varepsilon)}$. Then
$$
\frac{a\xi^2}{(1 + \varepsilon) + c_\varepsilon\xi^2} = \frac{a}{c_\varepsilon}\!\left(1 - \frac{1}{1 + \alpha^2\xi^2}\right).
$$
For any $u \in L^2(0, L)$ extended by zero outside $(0, L)$, Plancherel's theorem gives
$$
\langle u, A u\rangle = \mathcal{E}(u) = \int_{\mathbb{R}} |\widehat{u}(\xi)|^2 (1 - P(\xi))\,d\xi \ge \frac{a}{c_\varepsilon}\big(\|u\|_2^2 - \langle u, T_\alpha u\rangle\big),
$$
where $(T_\alpha u)(x) = \frac{1}{2\alpha}\int_0^L e^{-|x - y|/\alpha} u(y)\,dy$ is the restriction to $L^2(0, L)$ of $(I - \alpha^2\Delta_{\mathbb{R}})^{-1}$. Any eigenfunction $\psi \in L^2(0, L)$ of the compact symmetric positive operator $T_\alpha$ with eigenvalue $\nu \in (0, 1)$ is smooth on $[0, L]$ and satisfies the Robin Sturm-Liouville problem
$$
-\psi'' = \omega^2 \psi \quad \text{on } (0, L), \qquad \alpha\psi'(0) = \psi(0), \qquad \alpha\psi'(L) = -\psi(L),
$$
where $\nu = (1 + \alpha^2\omega^2)^{-1}$. The general solution satisfying $\alpha\psi'(0) = \psi(0)$ is $\psi(x) = \cos(\omega x) + (\alpha\omega)^{-1}\sin(\omega x)$, and the right boundary condition becomes $\tan(\omega L) = \frac{2\alpha\omega}{\alpha^2\omega^2 - 1} = -\tan(2\arctan(\alpha\omega))$. Thus the $k$-th positive root $\omega_k$ satisfies
$$
\omega_k L + 2\arctan(\alpha\omega_k) = k\pi \qquad (k = 1, 2, \dots).
$$
Since $\arctan(t) \le t$ for all $t \ge 0$, we obtain $k\pi \le \omega_k(L + 2\alpha)$, i.e. $\omega_k \ge \frac{k\pi}{L + 2\alpha}$. By the Courant-Fischer min-max theorem and monotonicity of $\omega \mapsto \frac{a\alpha^2\omega^2}{c_\varepsilon(1 + \alpha^2\omega^2)} = \frac{a\omega^2}{(1 + \varepsilon) + c_\varepsilon\omega^2}$, the bound (3) follows. $\square$

---

## 3. Theorem 2: Exact Global Antisymmetric Lower Bound on $E_L$

**Theorem 2.** *For every $L > 0$,*
$$
\|-G_l + G_r\|_{\mathcal{E}^*(0, L)}^2 < 2B, \qquad \text{and hence} \qquad L^2 E_L = \mathcal{E}(f) - \|-G_l + G_r\|_{\mathcal{E}^*(0, L)}^2 > \mathcal{E}(f) - 2B.
$$

**Proof.**
Recall the exact completion-of-the-square identity $L^2 E_L = \mathcal{E}(f) - \|-G_l + G_r\|_{\mathcal{E}^*(0, L)}^2$. The unique maximizer $w^* \in L^2(0, L)$ of $\frac{((G_l - G_r)(w))^2}{\mathcal{E}(w)}$ (normalized by $(I - K)w^* = g(x) - g(L - x)$ on $(0, L)$) is antisymmetric about $L/2$: $w^*(L - x) = -w^*(x)$, since $K$ commutes with $x \mapsto L - x$ and $g(x) - g(L - x)$ is odd. Restricting to $(0, L/2)$, $w^*$ satisfies
$$
(I - K_{\mathrm{odd}}) w^* = g(x) - g(L - x) \quad \text{on } (0, L/2),
$$
where $K_{\mathrm{odd}}$ has kernel $k_{\mathrm{odd}}(x, y) := p(x - y) - p(L - x - y)$ on $(0, L/2)^2$.

For all $s > 0$, direct differentiation gives $p'(s) = -12(s^2 + 4)^{-5/2} < 0$, so $p$ is strictly decreasing on $[0, \infty)$. For every $x, y \in (0, L/2)$ we have $0 \le |x - y| < L - x - y$, hence $k_{\mathrm{odd}}(x, y) > 0$ everywhere on $(0, L/2)^2$. Moreover, $\int_0^{L/2} k_{\mathrm{odd}}(x, y)\,dy < \int_0^{L/2} p(x - y)\,dy \le 1 - 2q(L/2) < 1$, so $\|K_{\mathrm{odd}}\|_{L^2(0, L/2)} < 1$ and the Neumann series $(I - K_{\mathrm{odd}})^{-1} = \sum_{m=0}^\infty K_{\mathrm{odd}}^m$ is entrywise nonnegative (with leading term $I$). Since $g'(s) = -q(s) < 0$, we have $g(x) - g(L - x) > 0$ on $(0, L/2)$, and therefore $w^*(x) > 0$ for all $x \in (0, L/2)$.

Now set $\tilde w(x) := w^*(x)\mathbf{1}_{(0, L/2)}(x)$ on $\mathbb{R}$. Partitioning $\mathbb{R}^2$ into the four quadrants around $(L/2, L/2)$ and using $w^*(L - x) = -w^*(x)$:
- On $(-\infty, L/2)^2$ and $(L/2, \infty)^2$, the energy integrals of $w^*$ each equal the $(-\infty, L/2)^2$ integral of $\tilde w$.
- On $(-\infty, L/2) \times (L/2, \infty)$, $w^*(x) = \tilde w(x) \ge 0$ and $w^*(y) = -\tilde w(L - y) \le 0$, so
$$
(w^*(x) - w^*(y))^2 = (\tilde w(x) + \tilde w(L - y))^2 = \tilde w(x)^2 + \tilde w(L - y)^2 + 2\tilde w(x)\tilde w(L - y) \ge \tilde w(x)^2 + \tilde w(L - y)^2,
$$
with strict inequality on $(0, L/2) \times (L/2, L)$. Integrating $\tilde w(x)^2$ over $x < L/2 < y$ and $\tilde w(L - y)^2$ over $x < L/2 < y$ recovers twice the cross-boundary energy of $\tilde w$ across $L/2$. Thus
$$
\mathcal{E}(w^*) > 2\mathcal{E}(\tilde w).
$$
Meanwhile, since $g(L - x) > 0$ and $w^*(x) > 0$ on $(0, L/2)$,
$$
(G_l - G_r)(w^*) = 2\int_0^{L/2} \big(g(x) - g(L - x)\big) w^*(x)\,dx < 2\int_0^{L/2} g(x)\tilde w(x)\,dx = 2G(\tilde w).
$$
Therefore
$$
\|-G_l + G_r\|_{\mathcal{E}^*(0, L)}^2 = \frac{((G_l - G_r)(w^*))^2}{\mathcal{E}(w^*)} < \frac{(2G(\tilde w))^2}{2\mathcal{E}(\tilde w)} = 2\frac{G(\tilde w)^2}{\mathcal{E}(\tilde w)} \le 2B. \qquad \square
$$

---

## 4. Theorem 3: Certified Two-Sided Primal-Dual Enclosure of $B$

**Theorem 3.** *The half-line boundary constant $B = \|G\|_{\mathcal{E}^*(\mathbb{R}_+)}^2$ satisfies the certified rational enclosure*
$$
B \in [B_{\mathrm{lo}},\, B_{\mathrm{hi}}] \subset [0.95735209,\; 0.99257524], \qquad 2(B_{\mathrm{hi}} - B_{\mathrm{lo}}) < 0.07044628.
$$

**Proof.**
Fix $R = 32$, $n = 64$, $h = R/n = 1/2$, cells $I_j = [jh, (j+1)h)$ ($j = 0, \dots, n - 1$), and $I_n = [R, \infty)$. Consider the $(n+1)$-dimensional trial space spanned by $\mathbf{1}_{I_0}, \dots, \mathbf{1}_{I_{n-1}}, \mathbf{1}_{I_n}$ (extended by zero on $(-\infty, 0)$). Using the exact second primitive $F_0(s) = g(|s|) + |s|/2$ of $p$, the exact antiderivative $G_1(s) = \frac{s^3 + 6s - (s^2+4)^{3/2}}{12} = -\frac{12s^2 + 64}{12(s(s^2+6) + (s^2+4)^{3/2})}$ of $g$, and $\mathcal{E}(\mathbf{1}_{[R,\infty)}) = g(0) = 1/2$, the energy Gram matrix $A_{\mathrm{ext}} \in \mathbb{R}^{(n+1)\times(n+1)}$ and load vector $G_{\mathrm{vec}} \in \mathbb{R}^{n+1}$ are known in closed form.

Let $w = (w_0, \dots, w_n) \in \mathbb{Q}^{n+1}$ be the explicit 96-bit dyadic rational solution to $A_{\mathrm{ext}} w \approx G_{\mathrm{vec}}$ computed in `verify_certificate.py`, and let $w_0(x) = \sum_{j=0}^n w_j \mathbf{1}_{I_j}(x)$. The verifier certifies $0 < w_0 < w_1 < \dots < w_n \in [2.33178344, 2.33178345]$ and discrete residual $\|\delta\|_2 := \|G_{\mathrm{vec}} - A_{\mathrm{ext}} w\|_2 < 2^{-40}$.

**Primal lower bound.** By the variational definition of $B$,
$$
B \ge B_{\mathrm{lo}} := 2G(w_0) - \mathcal{E}(w_0) = 2 w^\top G_{\mathrm{vec}} - w^\top A_{\mathrm{ext}} w \ge 0.95735209.
$$

**Dual upper bound.** Let $w^* \in \mathcal{E}(\mathbb{R}_+)$ be the Riesz representer of $G$ (so $B = \mathcal{E}(w^*)$), and define the pointwise residual $r(x) := g(x) - ((I - K)w_0)(x)$ for $x > 0$. By orthogonality in the $\mathcal{E}$-inner product,
$$
B - B_{\mathrm{lo}} = \mathcal{E}(w^* - w_0) = \sup_{u \neq 0} \frac{\big(\int_0^\infty r(x) u(x)\,dx\big)^2}{\mathcal{E}(u)}.
$$
For any $u \in \mathcal{E}(\mathbb{R}_+)$, let $\bar u_j := h^{-1}\int_{I_j} u$ be its cell average on $I_j$ ($j < n$). Fix $s_0 = 4$, $A_0 := \int_0^{s_0} s^2 p(s)\,ds$, and define the weighted sliding average on $[R, \infty)$:
$$
u_{\mathrm{avg}}(x) := \int_0^{s_0} \frac{s^2 p(s)}{A_0}\left(\frac{1}{s}\int_x^{x+s} u(t)\,dt\right) ds \qquad (x \ge R).
$$
Let $F_r(x) := \int_x^\infty r(t)\,dt$ for $x \ge R$; note that $F_r(R) = \delta_n$ and $\int_{I_j} r(x)\,dx = \delta_j$ ($j < n$). Decomposing $\int_0^\infty r u$ into cell fluctuations, tail average, tail fluctuation, and discrete residual:
$$
\int_0^\infty r(x) u(x)\,dx = \sum_{j=0}^{n-1} \int_{I_j} (r - \bar r_j)(u - \bar u_j)\,dx + \int_R^\infty F_r(x) u_{\mathrm{avg}}'(x)\,dx + \int_R^\infty r(x)(u - u_{\mathrm{avg}})\,dx + \sum_{j=0}^{n-1} \delta_j \bar u_j + \delta_n u_{\mathrm{avg}}(R),
$$
where $\bar r_j = \delta_j / h$. We bound each part in terms of $\mathcal{E}(u)$:

1. *Cell fluctuations on $\bigcup_{j=0}^{n-1} I_j \times I_j$:* On each cell $I_j$, since $p(x-y) \ge p(h)$ for $x, y \in I_j$,
$$
\int_{I_j} (u - \bar u_j)^2\,dx = \frac{1}{2h}\iint_{I_j \times I_j} (u(x) - u(y))^2\,dx\,dy \le \frac{1}{h p(h)} \mathcal{E}_{I_j}(u),
$$
where $\mathcal{E}_S(u) := \frac{1}{2}\iint_{S \times S} p(x-y)(u(x)-u(y))^2\,dx\,dy$. Using $\|r - \bar r_j\|_{L^2(I_j)}^2 \le \|r\|_{L^2(I_j)}^2$, Cauchy-Schwarz gives
$$
\left|\sum_{j=0}^{n-1}\int_{I_j}(r - \bar r_j)(u - \bar u_j)\,dx\right| \le \sqrt{E_{\mathrm{cells}}}\left(\sum_{j=0}^{n-1}\mathcal{E}_{I_j}(u)\right)^{1/2}, \qquad E_{\mathrm{cells}} := \frac{1}{h p(h)}\sum_{j=0}^{n-1}\|r\|_{L^2(I_j)}^2.
$$
2. *Tail terms on $[R, \infty)^2$:* Differentiating $u_{\mathrm{avg}}$ gives $u_{\mathrm{avg}}'(x) = \int_0^{s_0} \frac{s p(s)}{A_0}(u(x+s) - u(x))\,ds$. Cauchy-Schwarz in $s$ with weight $p(s)$ yields
$$
\int_R^\infty (u_{\mathrm{avg}}'(x))^2\,dx \le \frac{1}{A_0}\int_0^{s_0} p(s)\int_R^\infty (u(x+s)-u(x))^2\,dx\,ds \le \frac{1}{A_0}\mathcal{E}_{[R,\infty)}(u).
$$
For $u - u_{\mathrm{avg}}$, two applications of Jensen's inequality (with probability measures $\frac{s^2 p(s)}{A_0}\,ds$ and $\frac{1}{s}\,dt$) and Fubini's theorem give
$$
\int_R^\infty (u(x) - u_{\mathrm{avg}}(x))^2\,dx \le C_{\mathrm{diff}}\,\mathcal{E}_{[R,\infty)}(u), \qquad C_{\mathrm{diff}} := \frac{1}{A_0}\sup_{t \in [0, s_0]} \frac{\int_t^{s_0} s p(s)\,ds}{p(t)}.
$$
Hence the tail integral is bounded by $\sqrt{E_{\mathrm{tail}}}\,\mathcal{E}_{[R,\infty)}(u)^{1/2}$, where
$$
\sqrt{E_{\mathrm{tail}}} := \frac{\|F_r\|_{L^2(R,\infty)}}{\sqrt{A_0}} + \|r\|_{L^2(R,\infty)}\sqrt{C_{\mathrm{diff}}}.
$$
3. *Disjointness:* The sets $I_0 \times I_0, \dots, I_{n-1} \times I_{n-1}$, and $[R, \infty)^2$ are pairwise disjoint subsets of $\mathbb{R}^2$, so $\sum_{j=0}^{n-1}\mathcal{E}_{I_j}(u) + \mathcal{E}_{[R,\infty)}(u) \le \mathcal{E}(u)$. By Cauchy-Schwarz, the sum of (1) and (2) is bounded by $\sqrt{E_{\mathrm{cells}} + E_{\mathrm{tail}}}\,\sqrt{\mathcal{E}(u)}$.
4. *Discrete residual:* Telescoping cell averages from $\bar u_{-1} = 0$ on $[-h, 0)$ across $I_0, \dots, I_{71}$ covering $[0, R + s_0] = [0, 36]$ with $p(x - y) \ge p(2h) = p(1)$ on adjacent cells gives $\left(\sum_{j=0}^{n-1} \bar u_j^2 + u_{\mathrm{avg}}(R)^2\right)^{1/2} \le C_{\mathrm{disc}}\sqrt{\mathcal{E}(u)}$ with $C_{\mathrm{disc}} = \frac{\sqrt{73\cdot 37}}{h\sqrt{p(1)}}$.

Thus $B \le B_{\mathrm{hi}} := B_{\mathrm{lo}} + \left(\sqrt{E_{\mathrm{cells}} + E_{\mathrm{tail}}} + C_{\mathrm{disc}}\|\delta\|_2\right)^2$. In `verify_certificate.py`:
- $\|r\|_{L^2(I_j)}^2$ is rigorously enclosed on $M = 8$ subintervals per cell via exact midpoint evaluation plus the mean-value slope bound $r'(x) = -q(x) + \sum_{k=0}^n (w_k - w_{k-1})p(x - kh)$ (obtained by summation by parts);
- $\|F_r\|_{L^2(R,\infty)}^2$ and $\|r\|_{L^2(R,\infty)}^2$ are enclosed by exact monotone-difference intervals on $64$ subintervals of $[32, 160]$ plus the analytic tail bounds $|F_r(x)| \le \frac{1}{2x}$ and $|r(x)| \le \frac{1}{2x^2}$ on $[160, \infty)$;
- $A_0$ is evaluated in closed form and $C_{\mathrm{diff}}$ is enclosed over $32$ subintervals of $[0, 4]$.

This yields the certified enclosure $B \in [0.95735209,\; 0.99257524]$ and $2(B_{\mathrm{hi}} - B_{\mathrm{lo}}) \in [0.07044627, 0.07044628]$. $\square$

---

## 5. Theorem 4: Closed-Form Ramp Energy, Non-Asymptotic Sine-Ramp Gap, and 12-Digit Certified $C_\infty$

**Theorem 4.** *For all $L > 0$, setting $t = \sqrt{L^2 + 4}$:*
1. *(Closed-form ramp energy)*
$$
\mathcal{E}(f) = 2\int_0^L (L - s) g(s)\,ds = \frac{4}{3}L - \operatorname{arsinh}\!\left(\frac{L}{2}\right) - \frac{36 L^4 + 400 L^2}{24\big(L^4 + 12 L^2 + L t(L^2 + 10)\big)}.
$$
*In particular, $\mathcal{E}(f) < \frac{4}{3}L$ for all $L > 0$, and $\mathcal{E}(f) \ge \frac{4}{3}L - \log L - \frac{3}{4} - \frac{13}{12 L^2}$ for all $L \ge 1$ (hence $\mathcal{E}(f) \ge \frac{4}{3}L - \log L - 1$ for all $L \ge 3$).*
2. *(Exact sine energy and non-asymptotic gap)*
$$
\mathcal{E}(v) = \int_0^L g(s)\left[(L - s)\cos\!\left(\frac{\pi s}{L}\right) - \frac{L}{\pi}\sin\!\left(\frac{\pi s}{L}\right)\right]ds,
$$
*and for every $L > 0$,*
$$
\big(\mathcal{E}(f) - \tfrac{2}{3}L\big) - \mathcal{E}(v) > a C_\infty - \frac{8\pi^2}{15 L},
$$
*where $C_\infty = \frac{3}{8}\int_0^1 \frac{2(\cos(\pi t) - 1) + \pi(1 - t)\sin(\pi t)}{t}\,dt$ satisfies the certified rational enclosure*
$$
C_\infty \in [0.195553710003,\; 0.195553710004].
$$

**Proof.**
1. For $f(x) = \min(L, \max(0, x))$, the increment integral $h_f(s) := \int_{\mathbb{R}} (f(x+s)-f(x))^2\,dx$ satisfies $h_f(0) = h_f'(0) = 0$ and $h_f''(s) = 2(L - s)\mathbf{1}_{(0, L)}(s)$. Integrating by parts twice against $p(s) = -q'(s) = g''(s)$ gives $\mathcal{E}(f) = 2\int_0^L (L - s)g(s)\,ds$. Using $g(s) = \frac{s^2 + 2 - s\sqrt{s^2+4}}{4}$ and the exact primitives
$$
\int_0^L g(s)\,ds = \frac{2}{3} + \frac{L^3 + 6L - t^3}{12}, \qquad
\int_0^L s\,g(s)\,ds = \frac{L^4 + 4L^2 - L t^3 + 2 L t + 8\operatorname{arsinh}(L/2)}{16},
$$
combining $2L\int_0^L g - 2\int_0^L s g$ gives $\frac{4}{3}L - \operatorname{arsinh}(L/2) + \frac{L^4 + 12 L^2 - L t(L^2 + 10)}{24}$. Rationalizing the numerator via $(L^4 + 12 L^2)^2 - L^2(L^2+4)(L^2+10)^2 = -36 L^4 - 400 L^2$ yields the stated formula. Since $t > L$, the denominator exceeds $24(2L^4 + 22L^2) = 48L^2(L^2 + 11)$, so the algebraic fraction is bounded below by $-\frac{36L^2 + 400}{48L^2 + 528} = -\frac{3}{4} - \frac{4}{48L^2 + 528} > -\frac{3}{4} - \frac{1}{12 L^2}$. Meanwhile $\operatorname{arsinh}(L/2) - \log L = \log\frac{1 + \sqrt{1 + 4/L^2}}{2} \le \log(1 + L^{-2}) \le L^{-2}$, giving $\mathcal{E}(f) \ge \frac{4}{3}L - \log L - \frac{3}{4} - \frac{13}{12 L^2}$. Finally, $\mathcal{E}(f) < 2L\int_0^\infty g(s)\,ds = \frac{4}{3}L$.

2. For $v(x) = \frac{L}{\pi}\sin(\pi x/L)\mathbf{1}_{(0, L)}(x)$, the increment integral $h_v(s) = L^3 F_v(s/L)$ has $h_v(0) = h_v'(0) = 0$ and $h_v''(s) = \big((L - s)\cos(\pi s/L) - \frac{L}{\pi}\sin(\pi s/L)\big)\mathbf{1}_{(0, L)}(s)$, so two integrations by parts against $p = g''$ give the formula for $\mathcal{E}(v)$. Using $\frac{2}{3}L = L\int_0^\infty g(s)\,ds$,
$$
\big(\mathcal{E}(f) - \tfrac{2}{3}L\big) - \mathcal{E}(v) = \int_0^L L\, g(s) \Psi(s/L)\,ds - L\int_L^\infty g(s)\,ds,
$$
where $\Psi(\tau) := (1 - \tau)(1 - \cos(\pi\tau)) - \big(\tau - \frac{\sin(\pi\tau)}{\pi}\big)$ on $[0, 1]$. Writing $g(s) = \frac{1}{2s^2} - r_g(s)$ with $r_g(s) > 0$, we have $\int_0^1 \frac{\Psi(\tau)}{2\tau^2}\,d\tau - \frac{1}{2} = a C_\infty$, hence
$$
\big(\mathcal{E}(f) - \tfrac{2}{3}L\big) - \mathcal{E}(v) = a C_\infty - \int_0^L L\, r_g(s)\Psi(s/L)\,ds + L\int_L^\infty r_g(s)\,ds.
$$
On $[0, 1]$, $\tau - \frac{\sin(\pi\tau)}{\pi} \ge 0$ and $(1 - \tau)(1 - \cos(\pi\tau)) \le 1 - \cos(\pi\tau) \le \frac{\pi^2}{2}\tau^2$, so $\Psi(\tau) \le \frac{\pi^2}{2}\tau^2$. Dropping $+L\int_L^\infty r_g(s)\,ds > 0$ gives
$$
\big(\mathcal{E}(f) - \tfrac{2}{3}L\big) - \mathcal{E}(v) > a C_\infty - \frac{\pi^2}{2L}\int_0^\infty s^2 r_g(s)\,ds.
$$
Substituting $s = 2\sinh u$ (so $g(s) = \frac{1}{2}e^{-2u}$, $\frac{1}{2} - s^2 g(s) = e^{-2u} - \frac{1}{2}e^{-4u}$, $ds = (e^u + e^{-u})\,du$) gives the exact value
$$
\int_0^\infty s^2 r_g(s)\,ds = \int_0^\infty \left(e^{-u} + \frac{1}{2}e^{-3u} - \frac{1}{2}e^{-5u}\right)du = 1 + \frac{1}{6} - \frac{1}{10} = \frac{16}{15},
$$
so $\frac{\pi^2}{2L}\cdot\frac{16}{15} = \frac{8\pi^2}{15 L}$. The 12-digit bracket of $C_\infty$ is certified in `verify_certificate.py` from the alternating series $C_\infty = \frac{3}{8}\big(-2 + \sum_{k=1}^\infty (-1)^{k+1}\frac{\pi^{2k}}{(2k)!}(\frac{2k}{2k-1} - \frac{1}{k})\big)$ truncated at $k = 17$ with certified alternating remainder at $k = 18$. $\square$

---

## 6. Theorem 5: Effective Global Root-Trapping ($L \in (3/2, 1800)$)

**Theorem 5.** *The effective-length difference $\Delta(L) = \ell_e(L) - \ell_s(L)$ satisfies:*
- *(a) Effective long-tube exclusion:* $\Delta(L) > 0$ *for every real $L \ge 1800$.*
- *(b) Effective short-tube exclusion:* $\Delta(L) < 0$ *for every real $0 < L \le 3/2$.*
- *(c) Global compact root enclosure:* *Every real $L > 0$ with $\Delta(L) = 0$ lies strictly inside $(3/2,\; 1800)$.*

**Proof of (a).**
Let $L \ge 1800$. Using the positive, monotone piecewise-constant function $w_0$ ($R = 32$, $w_n \in [2.33178344, 2.33178345]$) from Theorem 3, define the symmetric positive trial function on $(0, L)$:
$$
z_L(x) := w_0(\min(x, L - x))\,\mathbf{1}_{(0, L)}(x), \qquad \tilde v(x) := v(x) + z_L(x).
$$
Since $K_{\lambda_s} \ge K + \lambda_s J_1$ entrywise (as $e^{\lambda_s d} \ge 1 + \lambda_s d$) and $J_1(s) = \int_0^{2\pi} d\,w(s,\phi)\,d\phi$ has total mass $\int_{\mathbb{R}} J_1(s)\,ds = 2$, proving $\mathcal{Q}(L) := \langle \tilde v, (K + \lambda_s J_1 - I)\tilde v\rangle > 0$ implies $\rho_L(\lambda_s) > 1$, i.e. $\Delta(L) > 0$. Expanding:
$$
\mathcal{Q}(L) = -\mathcal{E}(v) - 2\mathcal{E}(v, z_L) - \mathcal{E}(z_L) + \lambda_s\big(2\|\tilde v\|_2^2 - \mathcal{E}_{J_1}(\tilde v)\big).
$$
We bound each contribution explicitly:
1. *Main term $2\lambda_s\|v\|_2^2$:* Since $\|v\|_2^2 = \frac{L^3}{2\pi^2}$ and $\lambda_s = \frac{3\pi^2}{8}E_L^2$, we have $2\lambda_s\|v\|_2^2 = \frac{(L^2 E_L)^2}{2 a L}$. Writing $L^2 E_L = a L - X$ with $X \le a L - \mathcal{E}(f) + 2 B_{\mathrm{hi}}$ (Theorem 2) and noting $(a L - X)^2 / (2 a L) = \frac{a}{2}L - X + \frac{X^2}{2aL} \ge \mathcal{E}(f) - \frac{a}{2}L - 2 B_{\mathrm{hi}}$, Theorem 4 gives
$$
2\lambda_s\|v\|_2^2 - \mathcal{E}(v) > a C_\infty - 2 B_{\mathrm{hi}} - \frac{8\pi^2}{15 L}.
$$
2. *Self-energy $\mathcal{E}(z_L)$:* Splitting $\mathbb{R}^2$ into the four quadrants around $(L/2, L/2)$, $z_L(x) = w_0(x)$ on $(-\infty, L/2]$, $z_L(y) = w_n = w_0(y)$ on $[L/2, L - R]$, and $(z_L(x) - z_L(y))^2 \le w_n^2$ on $(0, L/2) \times (L - R, \infty)$, so
$$
\mathcal{E}(z_L) \le 2\mathcal{E}(w_0) + w_n^2\int_0^{L/2} q(L - R - x)\,dx \le 2\mathcal{E}(w_0) + w_n^2 g(L/2 - R) \le 2\mathcal{E}(w_0) + \frac{w_n^2}{(L/2 - R)^2}.
$$
3. *Cross-term $-2\mathcal{E}(v, z_L) + 4\lambda_s\langle v, z_L\rangle$:* Extending $v_{\mathrm{full}}(x) = \frac{L}{\pi}\sin(\pi x/L)$ to $\mathbb{R}$, we have $(I - K)v = (1 - P(\pi/L))v + \int_{-\infty}^0 p(\cdot - y)v_{\mathrm{full}}(y)\,dy + \int_L^\infty p(\cdot - y)v_{\mathrm{full}}(y)\,dy$ on $(0, L)$.
   - Using $1 - P(\pi/L) \le a\pi^2/L^2$, $\frac{L^2 E_L}{a L} \ge 1 - \frac{\log L + 1 + 2 B_{\mathrm{hi}}}{a L}$ (Theorems 2, 4), and $\langle v, z_L\rangle \le \frac{2 w_n L^2}{\pi^2}$,
     $$
     \big(2(1 - P(\pi/L)) - 4\lambda_s\big)\langle v, z_L\rangle \le \frac{8 w_n(\log L + 1 + 2 B_{\mathrm{hi}})}{L}.
     $$
   - Using $\frac{L}{\pi}\sin(\pi t/L) \ge t - \frac{\pi^2 t^3}{6 L^2}$ on $[0, L]$ and $\ge -\frac{L}{\pi}$ on $(L, \infty)$, together with $t^3 q(t) < 1$ for all $t \ge 0$ and $q(t) < t^{-3}$,
     $$
     -2\mathcal{E}(v, z_L) + 4\lambda_s\langle v, z_L\rangle \ge 4 G(w_0) - \frac{4 w_n}{L} - \frac{8 w_n(\log L + 1 + 2 B_{\mathrm{hi}})}{L} - 4 w_n\!\left(\frac{\pi^2}{6L} + \frac{1 + \frac{1}{2\pi}}{L}\right).
     $$
   Combining $4 G(w_0) - 2\mathcal{E}(w_0) = 2 B_{\mathrm{lo}}$ with $-2 B_{\mathrm{hi}}$ leaves the primal-dual gap $-2(B_{\mathrm{hi}} - B_{\mathrm{lo}})$.
4. *Clock energy $-\lambda_s\mathcal{E}_{J_1}(\tilde v)$:* Since $E_L \le \mathcal{E}(f)/L^2 < a/L$, we have $\lambda_s < \frac{2\pi^2}{3 L^2}$. Using $J_1(s) \le \min(2/\pi, 3/s^3)$ and $\int_0^\infty J_1(s)\,ds = 1$:
   - $F_v''(\tau) = (1 - \tau)\cos(\pi\tau) - \frac{\sin(\pi\tau)}{\pi} \le 1$ on $[0, 1]$ gives $\int_{\mathbb{R}} (v(x+s)-v(x))^2\,dx \le \min(\frac{1}{2}L s^2, \frac{L^3}{\pi^2})$, hence
     $$
     \mathcal{E}_{J_1}(v) \le \frac{L}{2}\!\left(\frac{16}{3\pi} + 3\log(L/2)\right) + \frac{3L}{2\pi^2}.
     $$
   - Since $z_L \in [0, w_n]$ is constant $w_n$ on $[R, L - R]$ and vanishes outside $(0, L)$, $\int_{\mathbb{R}} (z_L(x+s)-z_L(x))^2\,dx \le w_n^2\min(2R + 2s, 2L)$, hence
     $$
     \mathcal{E}_{J_1}(z_L) \le w_n^2\!\left(2R + \frac{8}{\pi} + 3\right).
     $$
   By the triangle inequality, $\lambda_s\mathcal{E}_{J_1}(\tilde v) \le \big(\sqrt{\lambda_s\mathcal{E}_{J_1}(v)} + \sqrt{\lambda_s\mathcal{E}_{J_1}(z_L)}\big)^2$.

Dropping $+2\lambda_s\|z_L\|_2^2 \ge 0$, every subtracted error term in the resulting lower bound for $\mathcal{Q}(L)$ is strictly decreasing in $L$ for all $L \ge 1800$. In `verify_certificate.py`, evaluating at $L = 1800$ certifies $\mathcal{Q}(1800) \ge [0.00609130, 0.00609131] > 0$, hence $\Delta(L) > 0$ for all $L \ge 1800$.

**Proof of (b).**
Testing $u \equiv 1/2$ on $(0, L)$ in the steady energy gives the exact closed-form upper bound
$$
E_L \le \mathcal{E}(\tfrac{1}{2}\mathbf{1}_{(0, L)} + \mathbf{1}_{(L, \infty)}) = \frac{1}{4} + \frac{1}{2}g(L) =: E_{\mathrm{const}}(L) \qquad (\forall\, L > 0),
$$
which is strictly decreasing in $L$. On any subinterval $[L_1, L_2] \subset (0, 3/2]$, we have $\lambda_s(L) \le \lambda_{\mathrm{ub}}(L_1) := \frac{3\pi^2}{8} E_{\mathrm{const}}(L_1)^2$. Whenever $\lambda\sqrt{L_2^2 + 4} \le 4$, differentiating the angular integrand shows $k_\lambda'(s) \le 0$ for $s \in [0, L_2]$, so the maximum row sum of $K_\lambda$ on $(0, L)$ ($L \le L_2$) is achieved at $x = L/2$ and bounded by $2\int_0^{L_2/2} k_\lambda(s)\,ds$. Setting $H_{1/2} := \sqrt{(L_2/2)^2 + 4}$ and using $d \le H_{1/2}$ on $[0, L_2/2]$, the monotonicity of $d \mapsto (e^{\lambda d} - 1 - \lambda d - \frac{1}{2}\lambda^2 d^2)/d^2$ gives
$$
\rho_L(\lambda) \le 2\int_0^{L_2/2} k_\lambda(s)\,ds \le 2\!\left[\left(\tfrac{1}{2} - q(L_2/2)\right) + \lambda\int_0^{L_2/2} J_1(s)\,ds + \left(\tfrac{1}{2}\lambda^2 + \frac{e^{\lambda H_{1/2}} - 1 - \lambda H_{1/2} - \frac{1}{2}\lambda^2 H_{1/2}^2}{H_{1/2}^2}\right)\int_0^{L_2/2} J_2(s)\,ds\right].
$$
Here $\int_0^a J_1(s)\,ds = \frac{a t}{\pi}\big(\mathbf{E}(m) - (1 - m)\mathbf{K}(m)\big)$ ($t = \sqrt{a^2+4}$, $m = 4/t^2$) and $\int_0^a J_2(s)\,ds = a - \frac{a^3}{6} + \frac{t^3}{6} - 2t + \frac{8}{3}$. Partitioning $(0, 3/2]$ into 8 exact rational subintervals $[0, \frac{1}{2}], [\frac{1}{2}, \frac{3}{4}], [\frac{3}{4}, 1], [1, \frac{23}{20}], [\frac{23}{20}, \frac{5}{4}], [\frac{5}{4}, \frac{27}{20}], [\frac{27}{20}, \frac{29}{20}], [\frac{29}{20}, \frac{3}{2}]$, `verify_certificate.py` certifies $\lambda_{\mathrm{ub}}(L_1)\sqrt{L_2^2+4} < 4$ and $\rho_L(\lambda_{\mathrm{ub}}(L_1)) \le 0.98133077 < 1$ on every subinterval. Thus $\Delta(L) < 0$ for all $0 < L \le 3/2$. Part (c) follows immediately from (a) and (b). $\square$

---

## 7. Theorem-to-Check Mapping

| Theorem / Result | Verifier Function in `verify_certificate.py` | Exact Checks | Certified Output |
| :--- | :--- | :---: | :--- |
| Theorem 1 (Fourier symbol & spectral bounds) | `verify_theorem_1` | 15 | Taylor identity ($k=0..11$); $\mu_1(L), \mu_2(L)$ at $L=1,10,100$ |
| Theorems 2-3 (Antisymmetric bound & $B$ enclosure) | `verify_theorem_2_and_3` | 8 | $B \in [0.95735209, 0.99257524]$, $2(B_{\mathrm{hi}}-B_{\mathrm{lo}}) < 0.07045$ |
| Theorem 4 (Closed-form $\mathcal{E}(f)$, $16/15$, $C_\infty$) | `verify_theorem_4` | 8 | $C_\infty \in [0.195553710003, 0.195553710004]$ |
| Theorem 5a (Large-$L$ exclusion $L \ge 1800$) | `verify_theorem_5_large_L` | 2 | Margin $[0.00609130, 0.00609131] > 0$ at $L = 1800$ |
| Theorem 5b (Short-tube exclusion $0 < L \le 3/2$) | `verify_theorem_5_short_tube` | 8 | Max row-sum upper bound $[0.98133076, 0.98133077] < 1$ |
| Adversarial negative controls | `verify_negative_controls` | 6 | 6/6 false claims rejected (NC1-NC6) |
