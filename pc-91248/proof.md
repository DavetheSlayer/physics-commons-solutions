# Certified Partial Progress on PC-91248: Exact Obliquity Trichotomy, M-Matrix Spectral Structure, Universal Large-Diffusion and Weak-Contrast Rigidity, and Seven Strictly Stable Climates for a Monotone-Hemisphere Forcing

## 1. Problem Setup and Legendre Coordinate Reduction

Let $\phi \in [-\pi/2, \pi/2]$ be latitude, $w(\phi) = \cos\phi$, and $0 < \beta < \pi/2$ be planetary obliquity, with $s = \sin\beta$ and $t = \cos\beta$. The exact normalized annual insolation is
$$
S(\phi) = \frac{2}{\pi^2} \int_0^{2\pi} \sqrt{1 - (\cos\phi\, s \cos\gamma - \sin\phi\, t)^2}\, d\gamma.
$$
For $0 < c < 1$, $h > 0$, and $d > 0$, a stationary zonal temperature profile $U$ satisfies
$$
\mathcal{L}_0 U := -\frac{d^2}{w}(w U')' + U = S(\phi)\,[c + (1-c)\mathbf{1}_{\{U > h\}}],
\tag{1}
$$
with $U$ bounded, $C^1$ on $[-\pi/2, \pi/2]$, regular at both poles ($U'(\pm\pi/2) = 0$), classical away from the finite set of simple interior crossings $\{U = h\} = \{a_1 < \cdots < a_m\} \subset (-\pi/2, \pi/2)$. Strict stability is defined by positivity, for every nonzero real locally absolutely continuous test function $f$ with finite energy, of
$$
Q[f] = \int_{-\pi/2}^{\pi/2} w\,(d^2 |f'|^2 + f^2)\, d\phi - \sum_{i=1}^m \frac{w(a_i)(1-c) S(a_i)}{|U'(a_i)|} f(a_i)^2 > 0.
\tag{2}
$$

**Legendre coordinate $x = \sin\phi \in [-1, 1]$.** Under $x = \sin\phi$, we have $dx = w\,d\phi$, $\frac{d}{d\phi} = w \frac{d}{dx}$, and $U'(\phi) = w U'(x)$. Thus (1) and (2) become
$$
\mathcal{L}_0 U = -d^2 \frac{d}{dx}\!\left((1 - x^2) U'(x)\right) + U(x) = \alpha(x) S(x),
\qquad \alpha(x) := c + (1-c)\mathbf{1}_{\{U(x) > h\}},
\tag{1'}
$$
and
$$
Q[f] = \int_{-1}^1 \left(d^2 (1-x^2) |f'(x)|^2 + f(x)^2\right) dx - \sum_{i=1}^m \frac{(1-c) S(x_i)}{|U'(x_i)|} f(x_i)^2 > 0,
\tag{2'}
$$
where $x_i = \sin a_i \in (-1, 1)$ and $U'(x_i) = \frac{dU}{dx}(x_i)$. Notice that the latitude weight $w(a_i)$ cancels identically in the boundary sum.

We denote the two regular positive Green kernels (relative to $dx = w\,d\phi$) of $\mathcal{L}_0$ and $\mathcal{L}_1 := \mathcal{L}_0 + \frac{d^2}{1 - x^2}$ by $G_0(x, y)$ and $G_1(x, y)$, respectively. Writing $P_i := (1-c) S(x_i)$ and $\sigma_i := \operatorname{sign}(U'(x_i)) \in \{\pm 1\}$, strict stability (2') is equivalent (by Riesz representation of interior evaluation in the $\mathcal{L}_0$-energy space) to positive definiteness of the $m \times m$ symmetric matrix
$$
M_{ij} = \delta_{ij} \frac{|U'(x_i)|}{P_i} - G_0(x_i, x_j).
\tag{3}
$$

---

## 2. Theorem 1: Exact Obliquity Trichotomy and Complete Elliptic Characterization

**Theorem 1 (Exact Obliquity Trichotomy).** *For $0 < \beta < \pi/2$ and $s = \sin\beta$, let $K(m) = \int_0^{\pi/2} (1 - m\sin^2\theta)^{-1/2}\,d\theta$ and $E(m) = \int_0^{\pi/2} (1 - m\sin^2\theta)^{1/2}\,d\theta$ be the complete elliptic integrals of the first and second kinds. Then:*
1. *At the equator $\phi = 0$,*
   $$
   S(0) = \frac{8}{\pi^2} E(s^2), \qquad S'(0) = 0, \qquad S''(0) = \frac{8}{\pi^2}\bigl(K(s^2) - 2 E(s^2)\bigr).
   $$
2. *The function $g(m) := \frac{2}{\pi}(K(m) - 2 E(m))$ has the exact power series*
   $$
   g(m) = -1 + \sum_{n=1}^{\infty} a_n \frac{2n+1}{2n-1} m^n, \qquad a_n := \left(\frac{(2n-1)!!}{(2n)!!}\right)^2 > 0,
   $$
   *so $g$ is strictly increasing and strictly convex on $[0, 1)$, with $g(0) = -1 < 0$ and $\lim_{m\to 1^-} g(m) = +\infty$. Hence $K(m) = 2 E(m)$ has a unique root $m_2 = s_2^2 \in (0, 1)$, certified to satisfy*
   $$
   m_2 \in \left[\frac{82611476}{10^8},\, \frac{82611477}{10^8}\right], \qquad s_2 \in \left[\frac{90890855}{10^8},\, \frac{90890856}{10^8}\right] \quad (\beta_2 \approx 65.3550^\circ).
   $$
3. *Combined with the convexity/concavity of $B(z) = \frac{1}{2}\sqrt{1+z^2}\, S'(\arctan z)$ (Zhang--Cui) and $\lim_{z\to\infty} B(z) = \frac{2s^2 - 1}{\pi s}$, the monotonicity of $S(\phi)$ on $[-\pi/2, \pi/2]$ obeys an exact trichotomy:*
   - *$0 < \beta \le \pi/4$ ($s \le 1/\sqrt{2}$): $S$ is strictly decreasing on $[0, \pi/2]$; $S'$ has signs $(+, -)$. Every strictly stable profile has $m \le 2$ margins and no `101` profile exists.*
   - *$\pi/4 < \beta < \beta_2$ ($1/\sqrt{2} < s < s_2$): $S$ has a unique interior minimum on $(0, \pi/2)$; $S'$ has signs $(-, +, -, +)$. Every strictly stable profile has $m \le 4$ margins and no `01010` profile exists. In particular, the benchmark $s = 4/5$ ($m = 16/25 > 1/2$) satisfies $g(16/25) < 0$ and lies strictly in this regime.*
   - *$\beta_2 \le \beta < \pi/2$ ($s \ge s_2$): $S$ is strictly increasing on $[0, \pi/2]$; $S'$ has signs $(-, +)$. Every strictly stable profile has $m \le 2$ margins and no `010` profile exists.*

**Proof.** Let $u(\phi, \gamma) := \cos\phi\, s \cos\gamma - \sin\phi\, t$ and $F(\phi, \gamma) := \sqrt{1 - u^2}$. At $\phi = 0$, $u = s\cos\gamma$, $u_\phi = -t$, and $u_{\phi\phi} = -s\cos\gamma = -u$. By symmetry of $\cos\gamma$ over $[0, 2\pi]$, $S(0) = \frac{8}{\pi^2}\int_0^{\pi/2} \sqrt{1 - s^2\cos^2\gamma}\,d\gamma = \frac{8}{\pi^2} E(s^2)$ and $S'(0) = 0$. Differentiating $F$ twice in $\phi$ at $\phi = 0$ (where $|u| \le s < 1$, so differentiation under the integral sign is justified) yields
$$
F_{\phi\phi}(0, \gamma) = -\frac{t^2 - u^2}{(1-u^2)^{1/2}} - \frac{t^2 u^2}{(1-u^2)^{3/2}} = \frac{u^2(1-u^2) - t^2}{(1-u^2)^{3/2}} = \frac{u^2}{(1-u^2)^{1/2}} - \frac{t^2}{(1-u^2)^{3/2}}.
$$
Using the standard identities $\int_0^{\pi/2} \frac{s^2\cos^2\gamma}{\sqrt{1-s^2\cos^2\gamma}}\,d\gamma = K(s^2) - E(s^2)$ and $\int_0^{\pi/2} \frac{1-s^2}{(1-s^2\cos^2\gamma)^{3/2}}\,d\gamma = E(s^2)$ (obtained by integrating $\frac{d}{d\gamma}\frac{s^2\sin\gamma\cos\gamma}{\sqrt{1-s^2\cos^2\gamma}}$), we obtain
$$
S''(0) = \frac{8}{\pi^2}\bigl[(K(s^2) - E(s^2)) - E(s^2)\bigr] = \frac{8}{\pi^2}\bigl(K(s^2) - 2 E(s^2)\bigr).
$$
From the binomial expansions $K(m) = \frac{\pi}{2}\sum_{n=0}^\infty a_n m^n$ and $E(m) = \frac{\pi}{2}\sum_{n=0}^\infty \frac{a_n}{1-2n} m^n$, we get
$$
g(m) = \frac{2}{\pi}(K(m) - 2 E(m)) = -1 + \sum_{n=1}^\infty a_n \left(1 + \frac{2}{2n-1}\right) m^n = -1 + \sum_{n=1}^\infty a_n \frac{2n+1}{2n-1} m^n.
$$
Every coefficient for $n \ge 1$ is strictly positive, proving strict monotonicity and convexity. Moreover, the ratio of consecutive coefficients is
$$
\frac{a_{n+1}(2n+3)/(2n+1)}{a_n (2n+1)/(2n-1)} = \frac{(2n+1)^2}{(2n+2)^2} \cdot \frac{(2n+3)(2n-1)}{(2n+1)^2} = \frac{4n^2 + 4n - 3}{4n^2 + 8n + 4} < 1,
$$
so for any $N \ge 1$ and $m \in [0, 1)$, the series tail is bounded rigorously by $0 \le \sum_{n=N+1}^\infty a_n \frac{2n+1}{2n-1} m^n \le a_{N+1}\frac{2N+3}{2N+1}\frac{m^{N+1}}{1-m}$. Evaluating this enclosure in outward-rounded dyadic rational arithmetic (`verify_certificate.py`, Section 1) certifies $g(82611476/10^8) < 0 < g(82611477/10^8)$ and $g(16/25) < 0$.

For part 3: $B(0) = 0$, $B'(0) = \frac{1}{2} S''(0)$, and $B$ is strictly convex on $[0, z_0]$ ($z_0 = t/s$) and strictly concave and strictly increasing on $[z_0, \infty)$ with limit $\frac{2s^2-1}{\pi s}$.
- If $s \le 1/\sqrt{2}$, then $\lim_{z\to\infty} B(z) \le 0$, so $B(z) < 0$ on $(z_0, \infty)$ (strictly increasing to a nonpositive limit) and hence $B(z_0) < 0$; strict convexity on $[0, z_0]$ with $B(0) = 0$ then forces $B(z) < 0$ on $(0, \infty)$, so $S' < 0$ on $(0, \pi/2)$.
- If $s \ge s_2$, then $B'(0) = \frac{1}{2} S''(0) \ge 0$; strict convexity on $[0, z_0]$ forces $B(z) > 0$ on $(0, z_0]$, and strict increase on $[z_0, \infty)$ keeps $B(z) > 0$ on $(0, \infty)$, so $S' > 0$ on $(0, \pi/2)$.
- If $1/\sqrt{2} < s < s_2$, then $B'(0) < 0$ and $\lim_{z\to\infty} B(z) > 0$, so $B$ has a unique zero on $(0, \infty)$, changing sign from $-$ to $+$. By evenness of $S$, the sign sequence of $S'$ on $(-\pi/2, \pi/2)$ is $(-, +, -, +)$, and Zhang--Cui's Theorem 1 restricts the crossing signs $(\sigma_1, \dots, \sigma_m)$ of any strictly stable profile to alternating subsequences of the sign sequence of $S'$. $\square$

---

## 3. Theorem 2: Exact Spectral Representation, Positive Power Series for $G_0$, M-Matrix Structure, and Bifurcation Constraints

**Theorem 2 (Spectral Representation, M-Matrix Structure, and Symmetry Rigidity).**
1. *In $x = \sin\phi \in [-1, 1]$, the Legendre polynomials $\{P_n(x)\}_{n \ge 0}$ form a complete orthogonal eigenbasis of $\mathcal{L}_0$ with eigenvalues $\lambda_n = 1 + d^2 n(n+1)$ ($n \ge 0$), and the associated Legendre functions $\{P_n^1(x) = -\sqrt{1-x^2}\,P_n'(x)\}_{n \ge 1}$ form a complete orthogonal eigenbasis of $\mathcal{L}_1 = \mathcal{L}_0 + \frac{d^2}{1-x^2}$ with the exact same eigenvalues $\lambda_n = 1 + d^2 n(n+1)$ ($n \ge 1$). Consequently,*
   $$
   G_0(x, y) = \frac{1}{2} + \sum_{n=1}^{\infty} \frac{2n+1}{2(1 + d^2 n(n+1))} P_n(x) P_n(y),
   \qquad
   G_1(x, y) = \sum_{n=1}^{\infty} \frac{2n+1}{2n(n+1)(1 + d^2 n(n+1))} P_n^1(x) P_n^1(y).
   $$
2. *Let $\lambda := d^{-2} > 0$. The unique regular homogeneous solution $l(x)$ of $\mathcal{L}_0 l = 0$ on $[-1, 1)$ normalized by $l(-1) = 1$ has the globally convergent positive-coefficient power series*
   $$
   l(x) = \sum_{k=0}^{\infty} c_k \left(\frac{1+x}{2}\right)^k, \qquad c_0 = 1, \qquad c_{k+1} = \frac{k(k+1) + \lambda}{(k+1)^2} c_k.
   $$
   *Its reflection $r(x) := l(-x)$ is regular at $x = 1$; the constant Wronskian is $W_0 = d^2(1-x^2)(l'r - lr') = 2 d^2 l(0) l'(0) > 0$; and $G_0(x, y) = \frac{1}{W_0} l(\min(x,y)) r(\max(x,y))$. Moreover, for every integer $N \ge \lceil \lambda \rceil$, $(c_k)_{k \ge N}$ is strictly decreasing, so for every $t = \frac{1+x}{2} \in [0, 1)$,*
   $$
   0 < \sum_{k=N+1}^{\infty} c_k t^k \le \frac{c_N t^{N+1}}{1 - t},
   \qquad
   0 < \frac{1}{2} \sum_{k=N+1}^{\infty} k c_k t^{k-1} \le \frac{c_N (N+1) t^N}{2(1 - t)^2}.
   $$
3. *(M-Matrix Structure.) At every strictly stable profile with $m \ge 1$ margins, the stability matrix $M$ in (3) is a symmetric positive-definite Z-matrix ($M_{ij} < 0$ for $i \ne j$), hence a nonsingular M-matrix with strictly positive inverse $M^{-1} > 0$ entrywise.*
4. *(Strict Monotonicity in $h$.) Along every strictly stable branch $x(h) = (x_1(h), \dots, x_m(h))$ continued by the implicit function theorem, $\sigma_i \frac{dx_i}{dh} = \frac{1}{P_i}\sum_{j=1}^m (M^{-1})_{ij} > 0$ for all $i = 1, \dots, m$. Thus the open-water set $\{U > h\}$ shrinks strictly monotonically as $h$ increases.*
5. *(No Symmetry-Breaking Pitchfork Bifurcation.) Let $U$ be an even strictly stable profile ($U(-x) = U(x)$, $m \in \{2, 4\}$, $x_{m+1-i} = -x_i$). Then the smallest eigenvalue $\lambda_{\min}(M)$ is simple and its eigenvector is strictly positive, hence even. Every antisymmetric eigenvalue of $M$ is strictly larger than $\lambda_{\min}(M)$; in particular, no symmetric strictly stable climate can undergo a symmetry-breaking pitchfork bifurcation while remaining stable.*

**Proof.**
1. The Legendre ODE $-((1-x^2) P_n')' = n(n+1) P_n$ immediately gives $\mathcal{L}_0 P_n = (1 + d^2 n(n+1)) P_n$ with $\|P_n\|_{L^2(-1,1)}^2 = \frac{2}{2n+1}$. Differentiating $\mathcal{L}_0 P_n(\sin\phi) = \lambda_n P_n(\sin\phi)$ in $\phi$ yields $\mathcal{L}_1 (\frac{d}{d\phi} P_n(\sin\phi)) = \lambda_n (\frac{d}{d\phi} P_n(\sin\phi))$, and $\frac{d}{d\phi} P_n(\sin\phi) = \cos\phi\, P_n'(\sin\phi) = -P_n^1(x)$ with $\|P_n^1\|_{L^2(-1,1)}^2 = \frac{2n(n+1)}{2n+1}$. Completeness gives the stated Green expansions.
2. Setting $t = \frac{1+x}{2} \in [0, 1)$, we have $1-x^2 = 4t(1-t)$ and $\frac{d}{dx}((1-x^2)\frac{d}{dx}) = \frac{d}{dt}(t(1-t)\frac{d}{dt}) = t(1-t)\frac{d^2}{dt^2} + (1-2t)\frac{d}{dt}$. Substituting $l = \sum_{k=0}^\infty c_k t^k$ into $t(1-t) l'' + (1-2t) l' - \lambda l = 0$ equates the coefficient of $t^k$ to $(k+1)^2 c_{k+1} - (k(k+1) + \lambda) c_k = 0$. Since $c_0 = 1$ and $\lambda > 0$, all $c_k > 0$. For $k \ge \lambda$, $\frac{c_{k+1}}{c_k} = \frac{k^2 + k + \lambda}{k^2 + 2k + 1} = 1 - \frac{k + 1 - \lambda}{(k+1)^2} < 1$, so $(c_k)_{k \ge N}$ is strictly decreasing for $N \ge \lceil \lambda \rceil$, yielding the two geometric tail bounds immediately. Evaluating $W_0 = d^2(1-x^2)(l'r - lr')$ at $x = 0$ (where $r(0) = l(0)$ and $r'(0) = -l'(0)$) gives $W_0 = 2 d^2 l(0) l'(0) > 0$.
3. Since $G_0(x, y) > 0$ on $(-1, 1)^2$, $M_{ij} = -G_0(x_i, x_j) < 0$ for $i \ne j$, so $M$ is an irreducible symmetric Z-matrix. Pick $\mu > \max_i M_{ii}$ so that $B := \mu I - M$ has strictly positive entries. Since $M$ is symmetric positive definite, every eigenvalue of $B$ is strictly less than $\mu$, so its spectral radius satisfies $\rho(B) < \mu$. Thus the Neumann series $M^{-1} = \mu^{-1}\sum_{r=0}^\infty (\mu^{-1} B)^r$ converges and is strictly positive entrywise.
4. For the prescribed-step map $F_i(x; h) = U_x(x_i) - h$, the Jacobian is $D_x F = M \operatorname{diag}(P_j \sigma_j)$ (Zhang--Cui, eqs. (8)--(10)). Differentiating $F(x(h); h) = 0$ gives $D_x F \cdot \frac{dx}{dh} = \mathbf{1}$, so $\sigma_i \frac{dx_i}{dh} = \frac{1}{P_i}\sum_{j=1}^m (M^{-1})_{ij} > 0$.
5. For an even profile, the reversal permutation $J$ ($J_{i, m+1-i} = 1$) commutes with $M$ and hence with $B = \mu I - M > 0$. By the Perron--Frobenius theorem, the largest eigenvalue $\rho(B) = \mu - \lambda_{\min}(M)$ is simple with a strictly positive eigenvector $v > 0$. Since $J v$ is also a strictly positive eigenvector for $\rho(B)$ with $\|Jv\| = \|v\|$, simplicity forces $J v = v$ (even). Every antisymmetric eigenvector ($J w = -w$) is orthogonal to $v$ and therefore has eigenvalue strictly larger than $\lambda_{\min}(M)$. $\square$

---

## 4. Theorem 3: Universal Large-Diffusion Rigidity

**Theorem 3 (Universal Large-Diffusion Rigidity).** *Let $S$ be any bounded measurable forcing on $[-1, 1]$ with $0 < S_{\min} \le S(x) \le S_{\max}$, and let $0 < c < 1$, $h > 0$, $d > 0$. Then:*
1. *Every regular stationary solution $U$ of (1') satisfies the uniform gradient bound*
   $$
   |U'(x)| \le \frac{S_{\max} - c S_{\min}}{d^2} \qquad \text{for all } x \in (-1, 1).
   $$
2. *Every strictly stable profile with $m$ margins satisfies*
   $$
   m < \frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min}\, d^2}.
   $$
3. *In particular, whenever*
   $$
   d^2 \ge \frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min}},
   $$
   *no strictly stable profile can have $m \ge 1$ margins, so at most $2$ strictly stable climates coexist (all-ice and all-water). For the orbital benchmark $\sin\beta = 4/5$, $c = 1/2$ (where $S_{\min} \ge 96/100$ and $S_{\max} \le 104/100$), $d^2 \ge 7/3$ ($d \ge \sqrt{7/3} \approx 1.5275$) forces $m = 0$ and at most $2$ climates.*

**Proof.** By the maximum principle on (1'), $c S_{\min} \le U(x) \le S_{\max}$ everywhere on $[-1, 1]$, hence $|\alpha(x) S(x) - U(x)| \le S_{\max} - c S_{\min} =: \Delta$. Integrating $-d^2((1-x^2) U')' = \alpha S - U$ from $-1$ to $x$ (using zero flux at $x = \pm 1$) gives $-d^2(1-x^2) U'(x) = H(x) := \int_{-1}^x (\alpha S - U)\,dy$, with $H(-1) = H(1) = 0$ and $|H'(x)| \le \Delta$. Thus $|H(x)| \le \Delta(1+x)$ and $|H(x)| = |\int_x^1 (\alpha S - U)\,dy| \le \Delta(1-x)$, so $|H(x)| \le \Delta \min(1+x, 1-x)$. Dividing by $d^2(1-x^2) = d^2(1-x)(1+x)$ yields
$$
|U'(x)| = \frac{|H(x)|}{d^2(1-x^2)} \le \frac{\Delta}{d^2 \max(1+x, 1-x)} \le \frac{\Delta}{d^2}.
$$
For part 2, test strict stability (2') with the nonzero constant function $f \equiv 1$:
$$
0 < Q[1] = 2 - \sum_{i=1}^m \frac{(1-c) S(x_i)}{|U'(x_i)|} \le 2 - m \cdot \frac{(1-c) S_{\min}\, d^2}{S_{\max} - c S_{\min}},
$$
which rearranges immediately to $m < \frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min}\, d^2}$. Part 3 follows because $m \in \mathbb{Z}_{\ge 0}$ and $m < 1$ forces $m = 0$, leaving only the two linear constant-phase solutions $U = c\mathcal{L}_0^{-1} S$ and $U = \mathcal{L}_0^{-1} S$. $\square$

---

## 5. Theorem 4: Exact Monotonicity Preservation of $U_1$ and Weak-Contrast Uniqueness

**Theorem 4 (Exact Variation-Diminishing Property of $U_1$ and Weak-Contrast Uniqueness).**
1. *For every $(\beta, d)$, the all-water temperature $U_1 = \mathcal{L}_0^{-1} S$ is even and preserves the obliquity trichotomy of $S$:*
   - *If $0 < \beta \le \pi/4$, then $U_1'(\phi) < 0$ on $(0, \pi/2)$.*
   - *If $\beta_2 \le \beta < \pi/2$, then $U_1'(\phi) > 0$ on $(0, \pi/2)$.*
   - *If $\pi/4 < \beta < \beta_2$, then $U_1'(\phi)$ changes sign at most once on $(0, \pi/2)$ (from $-$ to $+$), so $U_1$ has at most $4$ monotone intervals on $[-\pi/2, \pi/2]$ with signs a subsequence of $(-, +, -, +)$.*
2. *Fix $(\beta, d, h)$ such that $h$ is a regular value of $U_1$, with simple roots $r_1 < \cdots < r_k$ ($k \le 4$; $k \le 2$ if $\beta \le \pi/4$ or $\beta \ge \beta_2$). Choose disjoint closed intervals $I_j = [r_j - \rho, r_j + \rho] \subset (-1, 1)$, with $\rho > 0$, on which $|U_1'(x)| \ge \mu > 0$, let $\eta := \inf_{x \notin \bigcup_j I_j} |U_1(x) - h| > 0$, and let $G_0^{\max} := \max_{x \in \bigcup_j I_j} G_0(x, x)$. Then for every $c \in (0, 1)$ satisfying*
   $$
   1 - c < \min\!\left(\frac{\eta}{S_{\max}},\; \frac{\mu\, d^2}{2 S_{\max}},\; \frac{\mu}{8 S_{\max} G_0^{\max}}\right),
   $$
   *every stationary solution $U$ in the class of Section 1 has exactly one margin in each interval $I_j$ and none elsewhere, with crossing sign $\sigma_j = \operatorname{sign}(U_1'(r_j))$. Thus every such solution has the same phase pattern as $U_1$, and there is at most one stationary solution; if it exists, it is strictly stable. If $k=0$, the condition on $c$ is replaced by $1-c < \eta/S_{\max}$, and the same conclusion holds with no margins.*

**Proof.**
1. Set $v_1(\phi) := U_1'(\phi)$. Since $U_1$ is even and regular at the poles, $v_1(0) = v_1(\pi/2) = 0$, and $\mathcal{L}_1 v_1 = S'$ on $(0, \pi/2)$ with $\mathcal{L}_1 = -\frac{d^2}{w}(w \cdot')' + 1 + \frac{d^2}{w^2}$. If $S' > 0$ on $(0, \pi/2)$, then $v_1$ cannot attain a nonpositive interior minimum on $(0, \pi/2)$, so $v_1 > 0$ on $(0, \pi/2)$ by the strong maximum principle; symmetrically, $S' < 0$ implies $v_1 < 0$. If $\pi/4 < \beta < \beta_2$, then $S' < 0$ on $(0, \phi_{\min})$ and $S' > 0$ on $(\phi_{\min}, \pi/2)$. On $(0, \phi_{\min}]$, $v_1$ cannot have a positive interior maximum, and since $v_1(0) = 0$, if $v_1(\phi_{\min}) \le 0$ then $v_1 \le 0$ on $[0, \phi_{\min}]$ (and $v_1 < 0$ on $(0, \phi_{\min})$); if $v_1(\phi_{\min}) > 0$, then $v_1$ is strictly positive on $(\phi_{\min}, \pi/2)$ (no nonpositive interior minimum) and changes sign at most once on $(0, \phi_{\min})$. Similarly if $v_1(\phi_{\min}) \le 0$, then on $(\phi_{\min}, \pi/2)$ $v_1$ has no nonpositive interior minimum and $v_1(\pi/2) = 0$, so $v_1$ changes sign at most once (from $-$ to $+$).
2. Let $U$ be any stationary solution and set $W := U_1 - U$. Then $\mathcal{L}_0 W = (1-c) S(x) \mathbf{1}_{\{U \le h\}} \in [0, (1-c) S_{\max}]$. By the maximum principle, $0 \le W(x) \le (1-c) S_{\max}$, and by the flux-integral slope bound of Theorem 3.1 applied to $W$ (since $|\mathcal{L}_0 W - W| \le (1-c) S_{\max}$), $|W'(x)| \le \frac{(1-c) S_{\max}}{d^2}$ on $(-1, 1)$. The same estimates hold for every prescribed-step temperature $U_x$. These estimates do not use stability.
   - Outside $\bigcup_j I_j$: $0 \le W(x) \le (1-c) S_{\max} < \eta \le |U_1(x) - h|$, so $U(x) - h$ has the same strict sign as $U_1(x) - h$. Hence every margin of $U$ lies in $\bigcup_j I_j$. Since the intervals $I_j$ are disjoint and closed, each endpoint is a limit of points outside their union. By continuity, $|U_1(x) - h| \ge \eta$ at these endpoints, and $U(x) - h$ has the same strict sign as $U_1(x) - h$ there as well.
   - On each $I_j$: $|U'(x) - U_1'(x)| \le \frac{(1-c) S_{\max}}{d^2} < \frac{\mu}{2}$, so $\operatorname{sign}(U'(x)) = \operatorname{sign}(U_1'(r_j)) = \sigma_j$ and $|U'(x)| > \frac{\mu}{2}$ throughout $I_j$. Since $U_1$ is strictly monotone on $I_j$ and $U_1(r_j) = h$, the values of $U_1 - h$ at the two endpoints of $I_j$ have opposite signs. The same holds for $U - h$. By the intermediate value theorem, $U - h$ has a zero in $I_j$; by strict monotonicity of $U$, this zero is unique and simple.
   - Inside each $I_j$, this margin separates the phases at its two endpoints. Hence $U$ has the same phase pattern as $U_1$: the phase of $U_1(-1)$ on the left, followed by a switch at one margin in each $I_j$.
   - If $k = 0$, the solution has no margins and its phase is the constant phase of $U_1$, so it is uniquely determined as either $c U_1$ or $U_1$, and it is strictly stable by positivity of the energy form. Now let $k \ge 1$, and fix this single phase pattern on the convex product box $B = \prod_{r=1}^k I_r$. For every $x \in B$, the prescribed-step temperature $U_x$ satisfies $|U_x'(x_r)| > \frac{\mu}{2}$. From Theorem 2(2), $G_0(x,y) \le G_0(x,x)$, because $l$ is increasing and $r$ is decreasing (both positive). Thus the diagonal of $M(x)$ satisfies
     $$
     M_{rr}(x) = \frac{|U_x'(x_r)|}{(1-c) S(x_r)} - G_0(x_r, x_r) > \frac{\mu}{2(1-c) S_{\max}} - G_0^{\max} > 3 G_0^{\max} \ge \sum_{s \ne r} G_0(x_r, x_s) = \sum_{s \ne r} |M_{rs}(x)|,
     $$
     where the comparison with $3 G_0^{\max}$ uses $k - 1 \le 3$. Thus $M(x)$ is strictly diagonally dominant with positive diagonal on $B$, so $M(x)$ is positive definite and every principal minor of $M(x)$ is strictly positive ($M(x)$ is a P-matrix on the rectangular domain $B$). Since $D_x F(x) = M(x)\operatorname{diag}(P_s \sigma_s)$, the rescaled map $\widetilde{F}(y) := F(\sigma_1 y_1, \dots, \sigma_k y_k)$ has Jacobian $M\operatorname{diag}(P_s)$ throughout the rectangle $\widetilde{B}$. As every $P_s > 0$, each principal minor of this Jacobian equals the corresponding principal minor of $M$ multiplied by a positive factor, so this Jacobian is also a P-matrix. By the Gale--Nikaido global univalence theorem, $\widetilde{F}$ (and hence $F$) is injective on $B$. Therefore $F(x) = 0$ has at most one solution in $B$. The phase pattern and the margins determine $U$, so there is at most one stationary solution. Positive definiteness of $M$ shows that this solution, if it exists, is strictly stable. $\square$

---

## 6. Theorem 5: Multiple Strictly Stable Climates for a Monotone-Hemisphere Forcing

**Theorem 5 (Seven Strictly Stable Climates for a Degree-6 Monotone-Hemisphere Forcing).** *Consider the explicit degree-6 even polynomial forcing on $[-1, 1]$:*
$$
S(x) = \frac{1}{5} + \frac{(x^2 - \frac{9}{25})^3 + (\frac{9}{25})^3}{3} + \frac{x^2}{1000} = \frac{1}{5} + \frac{653}{5000} x^2 - \frac{9}{25} x^4 + \frac{1}{3} x^6.
$$
*Then:*
1. *$S$ is strictly positive and strictly increasing on $(0, 1]$, with*
   $$
   S'(x) = 2x\left[\left(x^2 - \frac{9}{25}\right)^2 + \frac{1}{1000}\right] > 0 \quad \forall x \in (0, 1],
   \qquad
   S_{\min} = S(0) = \frac{1}{5}, \qquad S_{\max} = S(1) = \frac{4559}{15000}.
   $$
   *In particular, $S'$ has only two sign intervals $(-, +)$ on $(-1, 1)$, matching the high-obliquity orbital regime $\beta \ge \beta_2$ (whose naive sign-pattern count is $5$).*
2. *At the single rational parameter tuple*
   $$
   d = \frac{1}{5}, \qquad c = \frac{1}{20}, \qquad h = \frac{543}{5000},
   $$
   *there coexist at least **seven (7)** distinct strictly stable zonal ice climates:*
   - *Climate 1 (all-ice `0`): $U = c U_1 < h$ on $[-1, 1]$.*
   - *Climate 2 (all-water `1`): $U = U_1 > h$ on $[-1, 1]$.*
   - *Climate 3 (1-margin `01` #1): unique strictly stable margin $a_1 \in [\frac{2065}{10000}, \frac{2070}{10000}]$.*
   - *Climate 4 (1-margin `01` #2): unique strictly stable margin $a_2 \in [\frac{7070}{10000}, \frac{7075}{10000}]$.*
   - *Climate 5 (1-margin `10` #1): reflection $-a_1 \in [-\frac{2070}{10000}, -\frac{2065}{10000}]$.*
   - *Climate 6 (1-margin `10` #2): reflection $-a_2 \in [-\frac{7075}{10000}, -\frac{7070}{10000}]$.*
   - *Climate 7 (symmetric 2-margin `101`): margins $(-a_*, +a_*)$ with $a_* \in [\frac{7030}{10000}, \frac{7035}{10000}]$ and $\lambda_{\min}(M) \ge 0.04299 > 0$.*

**Proof.**
*Step 1 (Algebraic monotonicity and global phase-consistency bracket).* Direct polynomial differentiation gives $S'(x) = 2x[(x^2 - 9/25)^2 + 1/1000] > 0$ on $(0, 1]$, so $S_{\min} = S(0) = 1/5$ and $S_{\max} = S(1) = 4559/15000$. Moreover,
$$
c S_{\max} = \frac{4559}{300000} < \frac{543}{5000} = h < \frac{1}{5} = S_{\min}.
\tag{4}
$$
This single inequality simultaneously proves: (i) the all-ice profile $c U_1 \le c S_{\max} < h$ and the all-water profile $U_1 \ge S_{\min} > h$ are both admissible and strictly stable (Climates 1 and 2); and (ii) for **any** prescribed-step solution $U$ that satisfies $U(x_i) = h$ at its prescribed margins, global phase consistency ($U < h$ on every open ice region and at any icy pole; $U > h$ on every open water region and at any open-water pole) holds **automatically** by the strong maximum principle on $\mathcal{L}_0(U - h) = c S - h < 0$ (ice) and $\mathcal{L}_0(U - h) = S - h > 0$ (water).

*Step 2 (Exact Green-function formulas).* For $d = 1/5$ ($\lambda = 25$), Theorem 2.2 gives $l(x) = \sum_{k=0}^\infty c_k (\frac{1+x}{2})^k$, $r(x) = l(-x)$, $W_0 = \frac{2}{25} l(0) l'(0)$, and $I(x) := \int_{-1}^x l(y) S(y)\,dy = 2 \sum_{k=0}^\infty c_k \sum_{j=0}^6 b_j \frac{t^{k+j+1}}{k+j+1}$ where $S(2t - 1) = \sum_{j=0}^6 b_j t^j$. By evenness of $S$, $\int_a^1 r(y) S(y)\,dy = I(-a)$.
- For 1-margin `01` (ice on $[-1, a)$, water on $(a, 1]$):
  $$
  F(a) := U_a(a) - h = \frac{c\, r(a) I(a) + l(a) I(-a)}{W_0} - h,
  \qquad
  U_a'(a) = \frac{c\, r'(a) I(a) + l'(a) I(-a)}{W_0},
  $$
  and strict stability $M_{11} > 0$ is equivalent to $F'(a) = U_a'(a) - (1-c) S(a) \frac{l(a) r(a)}{W_0} > 0$.
- For symmetric 2-margin `101` (ice on $(-a, a)$, water on $[-1, -a) \cup (a, 1]$): $U_{-a, a}(x) = U_1(x) - (1-c)\int_{-a}^a G_0(x, y) S(y)\,dy$, so at $x = a$,
  $$
  F_{\mathrm{sym}}(a) := U_{-a,a}(a) - h = U_1(a) - (1-c)\frac{r(a)}{W_0}\bigl(I(a) - I(-a)\bigr) - h,
  $$
  $$
  U_{-a,a}'(a) = U_1'(a) - (1-c)\frac{r'(a)}{W_0}\bigl(I(a) - I(-a)\bigr),
  $$
  where $U_1 = \mathcal{L}_0^{-1} S$ is an exact degree-6 rational polynomial via the Legendre eigenbasis of Theorem 2.1. The symmetric $2 \times 2$ stability matrix has $M_{11} = M_{22} = \frac{U_{-a,a}'(a)}{(1-c) S(a)} - \frac{l(a) r(a)}{W_0}$ and $M_{12} = M_{21} = -\frac{r(a)^2}{W_0} < 0$, so its eigenvalues are $\lambda_{\min}(M) = M_{11} + M_{12} = \frac{F_{\mathrm{sym}}'(a)}{(1-c) S(a)}$ and $\lambda_{\mathrm{antisym}}(M) = M_{11} - M_{12} = \lambda_{\min}(M) + \frac{2 r(a)^2}{W_0} > \lambda_{\min}(M)$.

*Step 3 (Certified interval enclosures).* Outward-rounded 112-bit dyadic rational interval arithmetic (`verify_certificate.py`, Section 4) with $N = 240$ power-series terms and rigorous geometric tail bounds certifies:
- $F(2065/10000) < 0 < F(2070/10000)$ with $U_a'(a) > 0$ and $F'(a) > 0$ on all 5 subintervals of $[2065/10000, 2070/10000]$ (Climate 3; reflection gives Climate 5).
- $F(7070/10000) < 0 < F(7075/10000)$ with $U_a'(a) > 0$ and $F'(a) > 0$ on all 5 subintervals of $[7070/10000, 7075/10000]$ (Climate 4; reflection gives Climate 6).
- $F_{\mathrm{sym}}(7030/10000) < 0 < F_{\mathrm{sym}}(7035/10000)$ with $U_{-a,a}'(a) > 0$, $M_{11} > 0$, $M_{12} < 0$, and $\lambda_{\min}(M) \ge 0.04299 > 0$ on all 5 subintervals of $[7030/10000, 7035/10000]$ (Climate 7).
The brackets of Climates 3 and 4 are disjoint ($2070/10000 < 7070/10000$), and all 7 climates have pairwise distinct open-water sets, completing the proof. $\square$

**Remark (Significance for PC-91248).** The seven strictly stable climates of Theorem 5, for a forcing with slope pattern $(-, +)$, rule out a general bound of at most five strictly stable climates for forcings with this slope pattern. They also rule out the general claim that each phase pattern admits at most one strictly stable climate, since each of the patterns 01 and 10 occurs twice. Seven climates are consistent with the conjectured bound of at most thirteen, and this example does not show that a proof of that bound must use more than the monotonicity sign pattern of $S$. The bifurcation mechanism is explicit: across a low-slope shelf of $S$ (here around $x^2 = 9/25$), the positive forcing term $R_a(a) = (\mathcal{L}_1^{-1}(\alpha_a S'))(a)$ dips below the strictly positive spherical curvature defect $(1-c) S(a)(G_0(a,a) - G_1(a,a))$, causing $F'(a)$ to change sign $(+, -, +)$ inside a single increasing interval of $S$.

---

## 7. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Component | Verification Function | Exact Checks | Negative Controls |
|---|---|---|---|
| Theorem 1 (Elliptic $K - 2E$, $m_2$, $s_2$, $s=4/5$) | `run_section_1()` | 25 | 2 (NC5a, NC5b) |
| Theorem 2 (Legendre eigenbasis, power-series ODE) | `run_section_2()` | 42 | 1 (NC6) |
| Theorem 3 (Flux bound, large-$d$ thresholds) | `run_section_3()` | 42 | 1 (NC8) |
| Theorem 5 (7-climate degree-6 certified counterexample + M-matrix checks) | `run_section_4()` | 71 | 5 (NC1--NC4, NC7) |
| Revision 2 (Theorems 4(2) and 5) | `run_section_6()` | 54 | 7 (NC9--NC13) |
| **Total** | **`main()`** | **234** | **16 (250 total)** |
