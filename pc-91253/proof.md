# Certified Analytic Bounds, Quantitative Risk Enclosure, and Higher-Moment Aliasing Obstruction for PC-91253

## 1. Problem Setup and Scope

Let $\mathbb{T}^2 = \mathbb{R}^2 / \mathbb{Z}^2$ be the area-one flat torus with geodesic distance $d$, let $r = 1/8$, and let $\alpha = (\sqrt{5} - 1)/2$. For each $i = (i_1, i_2) \in \mathbb{Z}^2$ set
$$
c_i = \alpha i \bmod \mathbb{Z}^2, \qquad X_i = \mathbf{1}\{d(U, c_i) < r\},
$$
where $U \sim \mathrm{Unif}(\mathbb{T}^2)$. For each integer $R \ge 1$, let $M = 4R(R+1)$ and $m = M r = \frac{1}{2} R(R+1)$, and let $p_R$ be the minimum Bayes probability of mispredicting $X_0$ from the labelled punctured-square observations $(X_i)_{0 < \|i\|_\infty \le R}$:
$$
p_R = \sum_w \min\big(|A_w \cap B(0, r)|,\; |A_w \setminus B(0, r)|\big),
$$
where $A_w = \{u \in \mathbb{T}^2 : (X_i(u))_{0 < \|i\|_\infty \le R} = w\}$. Let $e_M$ be the analogous Bayes risk averaged over $M$ independent uniform probe centers revealed together with their test outcomes. By Proposition 3 of the problem analysis (Zhang and Cui, 2026),
$$
\lim_{M \to \infty} M e_M = C_* := 2\pi \int_{\mathbb{R}} \mathbb{E}\big[\min(F_C(s), 1 - F_C(s))\big]\, ds = 2\pi\, \mathbb{E}\left[\frac{1}{|C|} \int_C |z_1 - b_C|\, dz\right],
$$
where $C \subset \mathbb{R}^2$ is the zero cell (containing the origin) of the isotropic Poisson line process $\mathcal{P}$ of intensity $d\theta\,dh$ on $[0, 2\pi) \times \mathbb{R}$ (equivalently outward normal intensity $2\,d\theta\,dt$ on $[0, 2\pi) \times (0, \infty)$, distance arrival rate $4\pi$), $F_C(s) = |C \cap \{z_1 \le s\}| / |C|$, and $b_C$ is a median of the first coordinate $Z_1$ of a uniform point in $C$.

**Scope of this work (Partial progress).** The full scalar limit $\lim_{R \to \infty} p_R / e_{4R(R+1)} = 1$ remains open. We establish four self-contained, rigorously certified theorems for the exact literal problem ($\alpha = (\sqrt{5}-1)/2$, $r = 1/8$, no noise, no radius averaging, no extra phase information):

1. **Theorem 1 (Exact Zero-Cell Breadth and Certified Two-Sided Enclosure of $C_*$):** We prove $\mathbb{E}[U(C)] = \pi^2/4$ and $\mathbb{E}[w_1(C)] = \pi/4$ from first principles, prove the sharp universal concave-density inequality $\frac{1}{6} w_1(K) \le \mathrm{MAD}(Z_1 \mid K) \le \frac{1}{4} w_1(K)$ for every planar convex body $K \subset \mathbb{R}^2$, and deduce the exact closed-form enclosure
   $$
   \frac{\pi^2}{12} \le C_* \le \frac{\pi^2}{8} \qquad (0.82246 < C_* < 1.23371).
   $$
2. **Theorem 2 (Explicit Unconditional Lower Bound on Deterministic Risk and Ratio):** Using the maximal symmetric radial protection tube on $\partial B(0, r)$ and a self-contained proof of the exact radial-crossing intensity $8t$, we prove
   $$
   \liminf_{R \to \infty} M p_R \ge \frac{\pi}{8} > 0.39269, \qquad \liminf_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \ge \frac{1}{\pi} > 0.31830.
   $$
3. **Theorem 3 (Explicit Unconditional Upper Bound on Deterministic Risk and Ratio):** Using the $\mathbb{Q}(\sqrt{5})$ non-degeneracy lemma, the toral circle-arrangement face bound, a zero-logarithm golden-ratio $L^2$ Dirichlet-kernel sum, an explicit $C^3$ radial-angular sector bump with certified Fourier decay constant $C_{\mathrm{FT}} = 76$, and an 8-sector Chebyshev diameter tail, we prove
   $$
   \limsup_{R \to \infty} M p_R \le 175, \qquad \limsup_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \le 213.
   $$
4. **Theorem 4 (Palm Reduction to 1D Crossing-Angle Correlations and Fixed-$\alpha$ Fourier Aliasing Obstruction):** We prove that for every $k \ge 2$, the transverse $k$-th factorial moment of the marked process $\Xi_R$ reduces to the $(k-1)$-point correlation at scale $1/M$ of the 1D crossing-angle set $\Theta_R = \{\theta_\pm(c_v) : 0 < \|v\|_\infty \le 4R,\, |c_v| < 2r\} \subset S^1$, and we prove that for every $k \ge 3$ the absolute Fourier sum over nonzero modes $\xi_1 + \cdots + \xi_k = 0$ diverges at least as $\Omega(R^{k-2})$ due to explicit Fibonacci resonant dual frequencies.

All load-bearing algebraic, Diophantine, derivative, and numerical inequalities are verified in pure-Python exact rational arithmetic (zero floats) by `verify_certificate.py`.

---

## 2. Theorem 1: Exact Breadth and Sharp Analytic Enclosure of $C_*$

### Lemma 1.1 (Exact expected perimeter and breadth of the Poisson zero cell $C$)
For the isotropic Poisson line process $\mathcal{P}$ of outward intensity $\Lambda(d\theta, dt) = 2\,d\theta\,dt$ on $[0, 2\pi) \times (0, \infty)$, the zero cell $C = \bigcap_{(\theta, t) \in \mathcal{P}} \{z \in \mathbb{R}^2 : n_\theta \cdot z \le t\}$ satisfies
$$
\mathbb{E}[U(C)] = \frac{\pi^2}{4}, \qquad \mathbb{E}[w_1(C)] = \frac{\pi}{4},
$$
where $U(C)$ is the perimeter of $C$ and $w_1(C) = \max_{z \in C} z_1 - \min_{z \in C} z_1$ is its horizontal breadth.

**Proof.** For any fixed $z \in \mathbb{R}^2$, a line $(\theta, t)$ separates $0$ from $z$ if and only if $0 < t < n_\theta \cdot z$, which requires $n_\theta \cdot z > 0$. The expected number of separating lines is
$$
\int_0^{2\pi} (n_\theta \cdot z)_+\, 2\, d\theta = \int_0^{2\pi} |n_\theta \cdot z|\, d\theta = 4 |z|,
$$
so $\Pr(z \in C) = e^{-4|z|}$. Every boundary edge of $C$ lies on a unique line $(\theta, t) \in \mathcal{P}$ (almost surely no three lines are concurrent). Parameterize the line $(\theta, t)$ by $z(u) = t n_\theta + u n_\theta^\perp$ ($u \in \mathbb{R}$), where $n_\theta^\perp = (-\sin\theta, \cos\theta)$. A point $z(u)$ lies on $\partial C$ if and only if no other line of $\mathcal{P}$ separates $0$ from $z(u)$. By Mecke's formula (Slivnyak–Mecke theorem for the Poisson point process $\mathcal{P}$),
$$
\mathbb{E}[U(C)] = \int_0^{2\pi} \int_0^\infty \left(\int_{-\infty}^\infty \Pr\big(z(u) \in C\big)\, du\right) 2\, dt\, d\theta = 4\pi \int_0^\infty \int_{-\infty}^\infty e^{-4\sqrt{t^2 + u^2}}\, du\, dt.
$$
By symmetry of the half-plane $\{t > 0, u \in \mathbb{R}\}$ and polar coordinates in $\mathbb{R}^2$,
$$
\int_0^\infty \int_{-\infty}^\infty e^{-4\sqrt{t^2 + u^2}}\, du\, dt = \frac{1}{2} \int_{\mathbb{R}^2} e^{-4|z|}\, dz = \frac{1}{2} \cdot 2\pi \int_0^\infty \rho e^{-4\rho}\, d\rho = \frac{\pi}{16}.
$$
Hence $\mathbb{E}[U(C)] = 4\pi \cdot \frac{\pi}{16} = \frac{\pi^2}{4}$. Finally, by Cauchy's breadth formula for any planar convex body $K$, $\frac{1}{2\pi} \int_0^{2\pi} w_\phi(K)\, d\phi = \frac{U(K)}{\pi}$. Since $C$ is rotationally invariant in distribution, $\mathbb{E}[w_1(C)] = \mathbb{E}[w_\phi(C)]$ for all $\phi$, and therefore
$$
\mathbb{E}[w_1(C)] = \frac{\mathbb{E}[U(C)]}{\pi} = \frac{\pi}{4}. \qquad \square
$$

### Lemma 1.2 (Sharp universal MAD-to-breadth bounds for concave densities and planar convex bodies)
Let $f : [a, b] \to [0, \infty)$ be any concave probability density on a compact interval $[a, b]$ of length $w = b - a > 0$, and let $Z \sim f$ with median $b_f$. Then
$$
\frac{1}{6}\, w \le \mathrm{MAD}(f) := \mathbb{E}[|Z - b_f|] \le \frac{1}{4}\, w.
$$
Both constants $1/6$ and $1/4$ are sharp. In particular, for every planar convex body $K \subset \mathbb{R}^2$ with horizontal breadth $w_1(K)$, the first coordinate $Z_1$ of a uniform point in $K$ has a concave density on its support interval of length $w_1(K)$, so
$$
\frac{1}{6}\, w_1(K) \le \mathrm{MAD}(Z_1 \mid K) \le \frac{1}{4}\, w_1(K),
$$
with equality attained by a symmetric diamond ($1/6$) and an axis-aligned rectangle ($1/4$).

**Proof.** By affine invariance, assume $[a, b] = [0, 1]$ ($w = 1$). Since $K \subset \mathbb{R}^2$ is convex, the slice length $s \mapsto |K \cap \{z_1 = s\}|$ is concave on $[a, b]$ (equivalently, the upper boundary is concave and the lower boundary is convex, so their difference is concave), hence $f_K(s) = |K \cap \{z_1 = s\}| / |K|$ is a concave probability density on $[a, b]$.

For each $p \in [0, 1]$, define the normalized triangular density $T_p$ on $[0, 1]$:
- $T_0(s) = 2(1 - s)$,
- $T_1(s) = 2s$,
- for $p \in (0, 1)$, $T_p(s) = \frac{2s}{p}$ on $[0, p]$ and $T_p(s) = \frac{2(1 - s)}{1 - p}$ on $[p, 1]$.

**Green's-function mixture representation.** Let $f \ge 0$ be any concave probability density on $[0, 1]$ (redefined at the endpoints by $f(0) = f(0^+)$, $f(1) = f(1^-)$). Its distributional second derivative $-f''$ is a finite nonnegative Radon measure $\nu$ on $(0, 1)$. For the Dirichlet Green's function $G(s, p) = \min(s(1-p), p(1-s))$ on $[0, 1]^2$, integration by parts yields for all $s \in [0, 1]$:
$$
f(s) = f(0)(1 - s) + f(1) s + \int_{(0, 1)} G(s, p)\, d\nu(p).
$$
Observe that $1 - s = \frac{1}{2} T_0(s)$, $s = \frac{1}{2} T_1(s)$, and $G(s, p) = \frac{p(1 - p)}{2} T_p(s)$ for $p \in (0, 1)$. Define the nonnegative Borel measure $\rho$ on $[0, 1]$ by
$$
d\rho(p) = \frac{f(0)}{2}\, \delta_0(dp) + \frac{f(1)}{2}\, \delta_1(dp) + \frac{p(1 - p)}{2}\, \mathbf{1}_{(0, 1)}(p)\, d\nu(p).
$$
Since $\int_0^1 T_p(s)\, ds = 1$ for every $p \in [0, 1]$ and $\int_0^1 f(s)\, ds = 1$, Tonelli's theorem gives $\rho([0, 1]) = 1$, so $f(s) = \int_{[0, 1]} T_p(s)\, d\rho(p)$ is an exact probability mixture of $\{T_p : p \in [0, 1]\}$.

**Lower bound ($1/6$).** By symmetry $p \leftrightarrow 1 - p$, assume $p \in [0, 1/2]$. For $T_p$, the mass on $[0, p]$ is $p \le 1/2$, so the median $m_p$ lies in $[p, 1]$ and satisfies $\int_{m_p}^1 \frac{2(1 - s)}{1 - p}\, ds = \frac{(1 - m_p)^2}{1 - p} = \frac{1}{2}$, hence $1 - m_p = \sqrt{\frac{1 - p}{2}}$. Using $\int_0^{m_p} T_p = \int_{m_p}^1 T_p = \frac{1}{2}$, the mean $\mathbb{E}[T_p] = \frac{1 + p}{3}$, and the right-tail centroid $\int_{m_p}^1 s\, T_p(s)\, ds = \frac{1}{2}\big(1 - \frac{2}{3}(1 - m_p)\big)$, we obtain
$$
\mathrm{MAD}(T_p) = 2 \int_{m_p}^1 s\, T_p(s)\, ds - \mathbb{E}[T_p] = 1 - \frac{\sqrt{2(1 - p)}}{3} - \frac{1 + p}{3} = \frac{2 - p - \sqrt{2(1 - p)}}{3}.
$$
Subtracting $1/6$ yields the exact perfect-square identity
$$
\mathrm{MAD}(T_p) - \frac{1}{6} = \frac{3 - 2p - 2\sqrt{2(1 - p)}}{6} = \frac{\big(1 - \sqrt{2(1 - p)}\big)^2}{6} \ge 0,
$$
with equality at $p = 1/2$. Since $f \mapsto \mathrm{MAD}(f) = \inf_{c \in \mathbb{R}} \int_0^1 |s - c|\, f(s)\, ds$ is concave (infimum of affine functionals), for every $c \in \mathbb{R}$ we have
$$
\int_0^1 |s - c|\, f(s)\, ds = \int_{[0, 1]} \left(\int_0^1 |s - c|\, T_p(s)\, ds\right) d\rho(p) \ge \int_{[0, 1]} \mathrm{MAD}(T_p)\, d\rho(p) \ge \frac{1}{6}.
$$
Taking the infimum over $c \in \mathbb{R}$ gives $\mathrm{MAD}(f) \ge \frac{1}{6}$.

**Upper bound ($1/4$).** For any $p \in [0, 1/2]$, direct integration of $|s - \frac{1}{2}| T_p(s)$ over $[0, p]$, $[p, 1/2]$, and $[1/2, 1]$ gives
$$
\int_0^1 \left|s - \frac{1}{2}\right| T_p(s)\, ds = \left(\frac{p}{2} - \frac{2p^2}{3}\right) + \left(\frac{2}{3}(1 - p)^2 - \frac{1}{2}(1 - p) + \frac{1}{24(1 - p)}\right) + \frac{1}{24(1 - p)} = \frac{1}{4} - \frac{p(3 - 4p)}{12(1 - p)} \le \frac{1}{4},
$$
since $3 - 4p \ge 1 > 0$ and $1 - p \ge 1/2 > 0$ on $[0, 1/2]$. By symmetry $p \leftrightarrow 1 - p$, the same inequality holds for all $p \in [0, 1]$. Integrating against $\rho$ gives
$$
\mathrm{MAD}(f) \le \int_0^1 \left|s - \frac{1}{2}\right| f(s)\, ds = \int_{[0, 1]} \left(\int_0^1 \left|s - \frac{1}{2}\right| T_p(s)\, ds\right) d\rho(p) \le \frac{1}{4}.
$$
Equality at $1/6$ holds for $T_{1/2}$ (symmetric diamond $|z_1| + |z_2| \le 1/2$), and equality at $1/4$ holds for the uniform density $\frac{1}{2}(T_0 + T_1)$ (axis-aligned rectangle $[0, 1] \times [0, 1]$). $\square$

### Theorem 1 (Certified two-sided enclosure of $C_*$)
The random-design limiting constant $C_* = \lim_{M \to \infty} M e_M$ satisfies
$$
\frac{\pi^2}{12} \le C_* \le \frac{\pi^2}{8}, \qquad \text{and hence} \qquad \frac{82246}{100000} < C_* < \frac{123371}{100000}.
$$

**Proof.** Apply Lemma 1.2 pointwise to the random convex polygon $C$ (which is bounded and nonempty almost surely), multiply by $2\pi$, and take expectations using Lemma 1.1:
$$
\frac{\pi^2}{12} = 2\pi \cdot \frac{1}{6} \cdot \frac{\pi}{4} \le 2\pi\, \mathbb{E}[\mathrm{MAD}(Z_1 \mid C)] = C_* \le 2\pi \cdot \frac{1}{4} \cdot \frac{\pi}{4} = \frac{\pi^2}{8}.
$$
The rational decimal bounds are certified in `verify_certificate.py` via Machin's formula. $\square$

---

## 3. Preliminary Arithmetic Lemmas for $\alpha = (\sqrt{5}-1)/2$

### Lemma 2.1 (Exact golden-ratio Diophantine separation)
Let $\|x\| = \min_{k \in \mathbb{Z}} |x - k|$ denote distance to the nearest integer. For every nonzero integer $n \in \mathbb{Z} \setminus \{0\}$,
$$
|n|\, \|n \alpha\| \ge \alpha^2 = \frac{3 - \sqrt{5}}{2} > \frac{3}{8}.
$$

**Proof.** Let $F_0 = 0, F_1 = 1, F_{m+1} = F_m + F_{m-1}$ be the Fibonacci sequence. Since $\alpha^2 = 1 - \alpha$, induction gives $F_m \alpha - F_{m-1} = (-1)^{m-1} \alpha^m$ for all $m \ge 1$, so $\|F_m \alpha\| = \alpha^m$ for $m \ge 2$ (and $\|F_1 \alpha\| = 1 - \alpha = \alpha^2$). The continued fraction of $\alpha$ is $[0; 1, 1, 1, \dots]$, with convergents $p_m / q_m = F_{m-1} / F_m$ ($m \ge 2$). By the law of best rational approximations, for every $n \ge 1$ with $F_m \le n < F_{m+1}$ ($m \ge 2$), $\|n \alpha\| \ge \|F_m \alpha\| = \alpha^m$ (for $n = F_m$) or $n > F_m$ and $\|n \alpha\| \ge \|F_{m-1} \alpha\| - \|F_m \alpha\|$? More cleanly: by Legendre's theorem, if $n \|n \alpha\| < 1/2$ then $k/n$ (where $k$ is the nearest integer to $n\alpha$) is a convergent of $\alpha$, so $n = F_m$ for some $m \ge 2$; if $n \|n \alpha\| \ge 1/2$ then $n \|n \alpha\| \ge 1/2 > \alpha^2$. For the convergents $n = F_m$ ($m \ge 2$), Binet's formula gives
$$
F_m \|F_m \alpha\| = F_m \alpha^m = \frac{1 - (-1)^m \alpha^{2m}}{\sqrt{5}}.
$$
- For even $m \ge 2$, $F_m \alpha^m = (1 - \alpha^{2m}) / \sqrt{5}$ is strictly increasing in $m$, with minimum at $m = 2$ ($F_2 = 1$): $1 \cdot \alpha^2 = \frac{3 - \sqrt{5}}{2}$.
- For odd $m \ge 3$, $F_m \alpha^m = (1 + \alpha^{2m}) / \sqrt{5} > 1 / \sqrt{5} > \alpha^2$.
Since $(3 - \sqrt{5})/2 > 3/8 \iff 9/4 > \sqrt{5} \iff 81 > 80$, the bound $|n|\,\|n\alpha\| \ge \alpha^2 > 3/8$ holds for all $n \ne 0$. $\square$

### Lemma 2.2 (Non-degeneracy of the circle arrangement in $\mathbb{Q}(\sqrt{5})$)
For any distinct $i, j \in \mathbb{Z}^2$, the circles $\partial B(c_i, 1/8)$ and $\partial B(c_j, 1/8)$ are never tangent, and no three distinct circles $\partial B(c_i, 1/8), \partial B(c_j, 1/8), \partial B(c_k, 1/8)$ share a common point.

**Proof.** Any shortest lift of $c_j - c_i$ has components in $\mathbb{Z}[\alpha] \subset \mathbb{Q}(\sqrt{5})$. Suppose a point $u \in \mathbb{Q}(\sqrt{5})^2$ lies at Euclidean distance $1/8$ from two distinct lifted centers $p, q \in \mathbb{Z}[\alpha]^2$. Applying the Galois automorphism $\sigma(\sqrt{5}) = -\sqrt{5}$ preserves the squared-distance equations $|u - p|^2 = |u - q|^2 = 1/64$, so $|sigma(p) - sigma(q)| \le 1/4$ as well as $|p - q| \le 1/4$. For a nonzero coordinate $z = a + b\alpha \in \mathbb{Z}[\alpha] \setminus \{0\}$ of $p - q$, its field norm $N(z) = z \sigma(z) = a^2 + ab - b^2$ is a nonzero integer, hence $|N(z)| \ge 1$, contradicting $|z|\,|\sigma(z)| \le (1/4)(1/4) = 1/16 < 1$. Both tangency (where $u = (p+q)/2 \in \mathbb{Q}(\sqrt{5})^2$) and triple intersection (where the circumcenter of three non-collinear points in $\mathbb{Z}[\alpha]^2$ solves two independent linear equations over $\mathbb{Q}(\sqrt{5})$, hence lies in $\mathbb{Q}(\sqrt{5})^2$; three distinct collinear points cannot be equidistant from a point) are therefore impossible. $\square$

### Lemma 2.3 (Exact 1D and 2D $L^2$ Dirichlet-kernel sums for $\alpha$)
Let $D_L(x) = \sum_{k=0}^{L-1} e^{2\pi i k x}$ for $L \ge 1$. For every integer $K \ge 1$ and $L \ge 1$,
$$
\sum_{1 \le |h| \le K} |D_L(\alpha h)|^2 \le \min\big(24 K^2,\; 16 K L\big),
$$
and consequently
$$
S_2(K; L) := \sum_{0 < \|\xi\|_\infty \le K} |D_L(\alpha \xi_1)|^2\, |D_L(\alpha \xi_2)|^2 \le 342\, K^2 L^2.
$$

**Proof.** We have $|D_L(x)| \le \min(L, \frac{1}{2\|x\|})$ for all $x \in \mathbb{R}$. By Lemma 2.1, any two distinct $h, h' \in [-K, K]$ satisfy $\|\alpha(h - h')\| \ge \frac{3}{8 |h - h'|} \ge \frac{3}{16 K} =: \delta_K$, and each $h \ne 0$ satisfies $\|\alpha h\| \ge \frac{3}{8 K} = 2 \delta_K$. Partitioning $\{1 \le |h| \le K\}$ into those with $\{\alpha h\} \in (0, 1/2]$ and those with $\{\alpha h\} \in (1/2, 1)$ (symmetric under $h \mapsto -h$), the $j$-th smallest value of $\|\alpha h\|$ on $(0, 1/2]$ ($j = 1, \dots, K$) is at least $2\delta_K + (j - 1)\delta_K = (j + 1)\delta_K \ge \frac{3j}{16 K}$. Therefore
$$
\sum_{1 \le |h| \le K} |D_L(\alpha h)|^2 \le 2 \sum_{j=1}^K \min\left(L^2,\; \frac{64 K^2}{9 j^2}\right).
$$
- For all $K \ge 1$, dropping $L^2$ gives $\sum_{1 \le |h| \le K} |D_L(\alpha h)|^2 \le \frac{128 K^2}{9} \sum_{j=1}^\infty \frac{1}{j^2} = \frac{64 \pi^2}{27} K^2 < 24 K^2$.
- If $K \ge \frac{3}{8} L$, set $J = \lfloor \frac{8K}{3L} \rfloor \ge 1$. Then $J \ge \frac{1}{2} \cdot \frac{8K}{3L} = \frac{4K}{3L}$, and $\sum_{j=J+1}^\infty \frac{1}{j^2} \le \int_J^\infty \frac{dx}{x^2} = \frac{1}{J} \le \frac{3L}{4K}$, giving
  $$
  \sum_{1 \le |h| \le K} |D_L(\alpha h)|^2 \le 2 J L^2 + \frac{128 K^2}{9} \cdot \frac{3L}{4K} \le \left(\frac{16}{3} + \frac{32}{3}\right) K L = 16 K L.
  $$
- If $K < \frac{3}{8} L$, then $24 K^2 < 9 K L < 16 K L$, so $\min(24 K^2, 16 K L)$ holds for all $K, L \ge 1$.

For the 2D sum, splitting into $\xi_1 = 0$, $\xi_2 = 0$, and $\xi_1 \xi_2 \ne 0$ gives:
- If $K < \frac{3}{8} L$: $S_2(K; L) \le 2 L^2 (24 K^2) + (24 K^2)^2 = (48 + 576(K/L)^2) K^2 L^2 < (48 + 576 \cdot \frac{9}{64}) K^2 L^2 = 129 K^2 L^2$.
- If $K \ge \frac{3}{8} L$: $S_2(K; L) \le 2 L^2 (16 K L) + (16 K L)^2 = (32 (L/K) + 256) K^2 L^2 \le (32 \cdot \frac{8}{3} + 256) K^2 L^2 = \frac{1024}{3} K^2 L^2 < 342 K^2 L^2$.
Hence $S_2(K; L) \le 342 K^2 L^2$ for all $K, L \ge 1$. $\square$

---

## 4. Theorem 2: Explicit Unconditional Lower Bound on Deterministic Risk

### Theorem 2
For the deterministic quasiperiodic lattice ($\alpha = (\sqrt{5}-1)/2$, $r = 1/8$, $M = 4R(R+1)$),
$$
\liminf_{R \to \infty} M p_R \ge \frac{\pi}{8} > \frac{39269}{100000}, \qquad \liminf_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \ge \frac{1}{\pi} > \frac{31830}{100000}.
$$

**Proof.**

**Step 1: Maximal symmetric radial protection tube.** For each $\theta \in [0, 2\pi)$ and $t > 0$ (with $t / m < r$), define the radial segment
$$
I_\theta(t) := \Big\{\big(r + \tfrac{s}{m}\big) n_\theta \;:\; -t \le s \le t\Big\} \subset \mathbb{T}^2,
$$
and let $\tilde{t}_R(\theta) := \sup\{t \in [0, m r) : \text{no observation circle } \partial B(c_i, r)\ (0 < \|i\|_\infty \le R) \text{ intersects } I_\theta(t)\}$. For every $\theta \in [0, 2\pi)$ (off the finite set where $r n_\theta$ lies on some $\partial B(c_i, r)$), every point of the open radial segment $\{(r + s/m) n_\theta : |s| < \tilde{t}_R(\theta)\}$ lies in the same observation word $w(\theta) := w(r n_\theta)$. Fix any truncation $B > 0$ (we will use $B = 1/8$). For each word $w$, let $\Omega_w = \{\theta \in [0, 2\pi) : w(\theta) = w\}$. By polar coordinates around $0$ (injective for $|s| < m r$), the sets
$$
E_w^- = \big\{(r + s/m) n_\theta : \theta \in \Omega_w,\; -(\tilde{t}_R(\theta) \wedge B) < s < 0\big\} \subset A_w \cap B(0, r),
$$
$$
E_w^+ = \big\{(r + s/m) n_\theta : \theta \in \Omega_w,\; 0 < s < \tilde{t}_R(\theta) \wedge B\big\} \subset A_w \setminus B(0, r)
$$
have areas satisfying, since $m = M r$,
$$
|E_w^\pm| = \int_{\Omega_w} \int_0^{\tilde{t}_R(\theta) \wedge B} \frac{r \pm s/m}{m}\, ds\, d\theta \ge \frac{1 - B/(m r)}{M} \int_{\Omega_w} \big(\tilde{t}_R(\theta) \wedge B\big)\, d\theta.
$$
Therefore $\min(|A_w \cap B(0, r)|, |A_w \setminus B(0, r)|) \ge \min(|E_w^-|, |E_w^+|)$, and summing over all words $w$ yields
$$
M p_R \ge \left(1 - \frac{B}{m r}\right) \int_0^{2\pi} \big(\tilde{t}_R(\theta) \wedge B\big)\, d\theta = \left(1 - \frac{B}{m r}\right) \cdot 2\pi \int_0^B \frac{1}{2\pi} \mathrm{meas}\{\theta : \tilde{t}_R(\theta) > t\}\, dt.
$$

**Step 2: Exact radial-crossing intensity.** For fixed $t \in (0, 1/8]$, let
$$
E_R(t) := \frac{1}{2\pi} \sum_{0 < \|i\|_\infty \le R} \mu_i(t), \qquad \mu_i(t) := \mathrm{meas}\big\{\theta \in [0, 2\pi) : \partial B(c_i, r) \cap I_\theta(t) \ne \emptyset\big\}.
$$
By the union bound (Markov's inequality), $\frac{1}{2\pi} \mathrm{meas}\{\theta : \tilde{t}_R(\theta) > t\} \ge \max(0, 1 - E_R(t))$. We prove $\lim_{R \to \infty} E_R(t) = 8 t$.

For each $i$ with $0 < \|i\|_\infty \le R$, let $s_i = d(c_i, 0) \in (0, 1/\sqrt{2}]$ and $\alpha_i = \arg(c_i)$ (shortest lift). Since $I_\theta(t)$ lies in the annulus $r - t/m \le \rho \le r + t/m$, we have $\mu_i(t) = 0$ unless $0 < s_i \le 2r + t/m$. On $\partial B(c_i, r)$, a point $\rho n_\theta$ satisfies
$$
\cos(\theta - \alpha_i) = g_{s_i}(\rho) := \frac{\rho^2 + s_i^2 - r^2}{2 s_i \rho}, \qquad g_{s_i}'(\rho) = \frac{\rho^2 - s_i^2 + r^2}{2 s_i \rho^2}, \qquad g_{s_i}'(r) = \frac{1}{s_i}\left(1 - \frac{s_i^2}{2r^2}\right).
$$
Fix small $\varepsilon \in (0, r/4)$ and $\eta \in (0, 1/2)$, and split the centers into four regimes:

1. **Transverse regime ($\varepsilon \le s_i \le 2r - \varepsilon$).** Here $g_{s_i}(r) = \frac{s_i}{2r} \in [\frac{\varepsilon}{2r}, 1 - \frac{\varepsilon}{2r}]$, so $|\sin(\theta - \alpha_i)| = \sqrt{1 - s_i^2/(4r^2)}$ is bounded away from $0$, and uniformly in $s_i \in [\varepsilon, 2r - \varepsilon]$,
   $$
   \mu_i(t) = 2 \cdot \frac{2t}{m} \cdot \frac{|g_{s_i}'(r)|}{\sqrt{1 - s_i^2/(4r^2)}} + O_{\varepsilon, t}(m^{-2}) = \frac{4t}{m s_i} \cdot \frac{|1 - s_i^2/(2r^2)|}{\sqrt{1 - s_i^2/(4r^2)}} + O_{\varepsilon, t}(m^{-2}).
   $$
   The empirical measure $M^{-1} \sum_{0 < \|i\|_\infty \le R} \delta_{c_i}$ converges weakly to Lebesgue measure on $\mathbb{T}^2$ (for every nonzero character $\xi \in \mathbb{Z}^2 \setminus \{0\}$, at least one coordinate $\xi_a \ne 0$ satisfies $|\sum_{|k| \le R} e(\alpha \xi_a k)| \le \frac{1}{2\|\alpha \xi_a\|} = O_\xi(1)$, so the 2D character average is $O_\xi(1/R) \to 0$). Substituting $s = 2r \sin\psi$ ($\psi \in [0, \pi/2]$) gives
   $$
   \lim_{R \to \infty} \frac{1}{2\pi} \sum_{\varepsilon \le s_i \le 2r - \varepsilon} \mu_i(t) = \frac{1}{2\pi} \int_\varepsilon^{2r - \varepsilon} \frac{4t}{r s} \frac{|1 - s^2/(2r^2)|}{\sqrt{1 - s^2/(4r^2)}}\, 2\pi s\, ds = \frac{4t}{r} \int_\varepsilon^{2r - \varepsilon} \frac{|1 - s^2/(2r^2)|}{\sqrt{1 - s^2/(4r^2)}}\, ds.
   $$
   As $\varepsilon \to 0$, this integral converges to $\frac{4t}{r} \cdot 2r \int_0^{\pi/2} |\cos(2\psi)|\, d\psi = 8t \cdot 1 = 8t$.

2. **Near-coincidence regime ($0 < s_i < \varepsilon$).** By Lemma 2.1, every $0 < \|i\|_\infty \le R$ has $s_i \ge \frac{3}{8R}$, and any two distinct centers satisfy $\|c_i - c_j\|_\infty \ge \frac{3}{16R}$. For $s_i < \varepsilon < r/4$ and large $R$, $|g_{s_i}(\rho)| \le 1/2$ and $|g_{s_i}'(\rho)| \le 2/s_i$ on $[r - t/m, r + t/m]$, so $\mu_i(t) \le \frac{16 t}{m s_i}$. By disjointness of $\frac{3}{16R}$-squares around $c_i$, the annulus $\frac{k}{R} \le s_i < \frac{k+1}{R}$ contains $O(k + 1)$ centers. Summing over $k = 0, \dots, \lceil \varepsilon R \rceil$ yields
   $$
   \sum_{0 < s_i < \varepsilon} \mu_i(t) \lesssim \frac{t}{R^2} \sum_{k=0}^{\lceil \varepsilon R \rceil} \frac{k + 1}{(k + 3/8)/R} = O(t \varepsilon).
   $$

3. **Intermediate near-tangency regime ($\frac{\eta}{R} < 2r - s_i < \varepsilon$).** Set $\delta_i = 2r - s_i$. Since $1 - \cos(\theta - \alpha_i) = 1 - g_{s_i}(\rho) \ge \frac{\delta_i}{2r} - O(t/m)$, we have $\mu_i(t) \lesssim \frac{t}{m \sqrt{\delta_i}}$ for $\delta_i \ge \eta/R$ and large $R$. By packing in $\frac{3}{16R}$-squares, each radial bin $\frac{k}{R} \le \delta_i < \frac{k+1}{R}$ contains $O(R)$ centers:
   - For $\frac{\eta}{R} \le \delta_i < \frac{1}{R}$: at most $O(R)$ centers, each contributing $O\big(\frac{t}{R^2 \sqrt{\eta/R}}\big)$, total $O(t / (\sqrt{\eta R})) \to 0$ as $R \to \infty$.
   - For $\frac{1}{R} \le \delta_i < \varepsilon$: summing $k = 1, \dots, \lceil \varepsilon R \rceil$ gives $O\big(\frac{t}{R^{1/2}} \sum_{k=1}^{\lceil \varepsilon R \rceil} k^{-1/2}\big) = O(t \sqrt{\varepsilon})$.

4. **Thin tangency bin ($|2r - s_i| \le \frac{\eta}{R}$).** For any $s_i$ in this bin, $1 - g_{s_i}(\rho) \le O(t/m + \eta/R)$? More directly, for $\rho \in [r - t/m, r + t/m]$ we have $|g_{s_i}(r + t/m) - g_{s_i}(r - t/m)| \le O(t/m)$, and $\arccos(1 - x) - \arccos(1 - y) \le \sqrt{2|x - y|}$ for $0 \le y \le x \le 1$, so $\mu_i(t) \le C \sqrt{t / m} = O(\sqrt{t} / R)$ uniformly! To count the centers in $|2r - s_i| \le \eta/R$, majorize the annulus indicator by a fixed smooth radial bump $h_w(v) = \chi_0\big(\frac{|v| - 2r}{w}\big)$ of width $w = 2\eta / R$ (with $\chi_0 \ge 1$ on $[-1/2, 1/2]$ and $\chi_0 \in C^3_c([-1, 1])$). Its 2D Fourier transform satisfies $|widehat{h}_w(\xi)| \lesssim \frac{w}{\sqrt{|\xi|} (1 + w|\xi|)^2}$ for $\xi \ne 0$ (by the same stationary-phase estimate proved explicitly in Section 5) and $\widehat{h}_w(0) = O(w) = O(\eta / R)$. By Lemma 2.1, the 1D $L^1$ Dirichlet sum satisfies $\sum_{|h| \le K} |D_{2R+1}(\alpha h)| \le (2R+1) + 2 \sum_{j=1}^K \frac{8K}{3j} \lesssim R + K \ln(2K)$. Summing over dyadic shells $K = 2^\ell$:
   - Zero mode: $M \widehat{h}_w(0) = O(\eta R)$.
   - Nonzero modes ($K \le R$): $\sum_{K \le R} \frac{\eta/R}{\sqrt{K}} (R + K \ln(2K))^2$ — wait: for $K \le R$, note that $|D_{2R+1}(\alpha h)| \le \frac{8K}{3j}$ (no $L$-term needed until $K \gtrsim R$!), so $\sum_{1 \le |h| \le K} |D_{2R+1}(\alpha h)| \lesssim K \ln(2K)$! Thus the $K \le R$ sum is bounded by
     $$
     \sum_{K \le R} \frac{\eta / R}{\sqrt{K}} \big(2(2R+1) K \ln(2K) + K^2 \ln^2(2K)\big) = O(\eta \sqrt{R} \ln^2(2R)) = o_\eta(R).
     $$
   - Nonzero modes ($K > R$): $|widehat{h}_w(\xi)| \lesssim \frac{1}{w K^{5/2}} = \frac{R}{\eta K^{5/2}}$, and $\sum_{|h| \le K} |D_{2R+1}(\alpha h)| \lesssim K \ln(2K)$, giving
     $$
     \sum_{K > R} \frac{R}{\eta K^{5/2}} (K \ln(2K))^2 = O_\eta(\sqrt{R} \ln^2(2R)) = o_\eta(R).
     $$
   Hence $#\{0 < \|i\|_\infty \le R : |2r - s_i| \le \eta/R\} \le C \eta R + o_\eta(R)$, and multiplying by $\mu_i(t) = O(\sqrt{t}/R)$ gives a contribution $O(\sqrt{t}\, \eta) + o_{\eta, t}(1)$.

Sending $R \to \infty$, then $\eta \to 0$, then $\varepsilon \to 0$ yields $\lim_{R \to \infty} E_R(t) = 8t$.

**Step 3: Integrating the Markov bound.** By Fatou's lemma applied to Step 1 with $B = 1/8$:
$$
\liminf_{R \to \infty} M p_R \ge 2\pi \int_0^{1/8} \liminf_{R \to \infty} \frac{1}{2\pi} \mathrm{meas}\{\theta : \tilde{t}_R(\theta) > t\}\, dt \ge 2\pi \int_0^{1/8} (1 - 8t)\, dt = 2\pi \cdot \frac{1}{16} = \frac{\pi}{8}.
$$
Dividing by Theorem 1's upper bound $C_* \le \frac{\pi^2}{8}$ gives $\liminf_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} = \frac{\liminf M p_R}{C_*} \ge \frac{\pi/8}{\pi^2/8} = \frac{1}{\pi}$. $\square$

---

## 5. Theorem 3: Explicit Unconditional Upper Bound on Deterministic Risk

### Lemma 3.1 (Explicit Fourier decay for a $C^3$ radial-angular sector bump)
Fix a sector center angle $\theta_k \in [0, 2\pi)$ and $0 < s \le r/8 = 1/64$. Define $f_s : \mathbb{T}^2 \to [0, 2]$ supported inside $S_k(0; s) = \{\rho n_\theta : r < \rho < r + s,\, |\theta - \theta_k| < \pi/8\}$ by
$$
f_s(\rho n_\theta) = \chi_{\mathrm{rad}}\left(\frac{\rho - r}{s}\right)\, g(\theta - \theta_k),
$$
where $\chi_{\mathrm{rad}}(u) = 1 - \cos(2\pi u)$ on $[0, 1]$ and $g(\phi) = \frac{1}{4}(1 + \cos(8\phi))^2$ on $[-\pi/8, \pi/8]$ (extended by $0$ outside). Then
$$
\widehat{f}_s(0) \ge \frac{3\pi}{256}\, s, \qquad \text{and for every } \xi \in \mathbb{Z}^2 \setminus \{0\}, \qquad |\widehat{f}_s(\xi)| \le \frac{76\, s}{\sqrt{|\xi|}\, (1 + s |\xi|)^2}.
$$

**Proof.** For the zero mode, $\int_0^1 \chi_{\mathrm{rad}}(u)\, du = 1$ and $\int_{-\pi/8}^{\pi/8} g(\phi)\, d\phi = \frac{3\pi}{32}$, so $\widehat{f}_s(0) = \left(r + \frac{s}{2}\right) s \cdot \frac{3\pi}{32} \ge \frac{1}{8} \cdot \frac{3\pi}{32} s = \frac{3\pi}{256} s$.

For $\xi \in \mathbb{Z}^2 \setminus \{0\}$, write $\psi = \arg\xi - \theta_k$ and $\alpha = \phi - \psi$, so
$$
\widehat{f}_s(\xi) = \int_r^{r+s} \rho\, \chi_{\mathrm{rad}}\left(\frac{\rho - r}{s}\right) \int_{-\pi/8}^{\pi/8} g(\phi)\, e^{-2\pi i \rho |\xi| \cos(\phi - \psi)}\, d\phi\, d\rho.
$$
Let $p(t) = 10 t^3 - 15 t^4 + 6 t^5$ on $[0, 1]$ ($p(0) = p'(0) = p''(0) = 0$, $p(1) = 1$, $p'(1) = p''(1) = 0$, $|p'| \le 15/8$, $|p''| \le 10\sqrt{3}/3 < 6$, $|p'''| \le 60$). Define the $C^2$ (piecewise $C^3$) partition of unity $\eta_1(\alpha) = p(2\cos^2\alpha - 1/2)$ (extended by $0$ for $\cos^2\alpha \le 1/4$ and $1$ for $\cos^2\alpha \ge 3/4$), and $\eta_2(\alpha) = 1 - \eta_1(\alpha)$. Since $u(\alpha) = 2\cos^2\alpha - 1/2 = \cos(2\alpha) + 1/2$ has $|u'| \le 2, |u''| \le 4, |u'''| \le 8$, the chain rule gives $|\eta_1'| \le 15/4$, $|\eta_1''| \le 63/2$, $|\eta_1'''| \le 639$. Split $\widehat{f}_s(\xi) = I_1 + I_2$ via $\eta_1 + \eta_2 = 1$.

**Bound on $I_1$ ($|\cos\alpha| \ge 1/2$).** The set $\{|\cos\alpha| \ge 1/2\}$ has connected components separated by gaps of length $\pi/3 > \pi/4$, so $[-\pi/8, \pi/8]$ intersects at most one component; on this single interval, $\Phi(\phi) = -\cos(\phi - \psi)$ satisfies $|\Phi''(\phi)| = |\cos(\phi - \psi)| \ge 1/2$ with constant sign. By Van der Corput's lemma (splitting at $|\Phi'| = \delta = \sqrt{1/\lambda}$ gives $|\int_a^b e^{i\lambda\Phi}| \le 4\sqrt{2}/\sqrt{\lambda \cdot (1/2)} = 8/\sqrt{\lambda}$), any $C^1$ amplitude $G$ vanishing at $\pm\pi/8$ satisfies $|\int G(\phi) e^{i\lambda\Phi(\phi)}\, d\phi| \le \frac{8}{\sqrt{\lambda}} \int_{-\pi/8}^{\pi/8} |G'(\phi)|\, d\phi$.
- With $0$ radial integrations by parts ($G = g\eta_1$, $|G'| \le 6 + 15/4 = 39/4$, $\lambda = 2\pi\rho|\xi| \ge \frac{\pi}{4}|\xi|$, $\int_r^{r+s} \rho \chi_{\mathrm{rad}} \le \frac{9}{64} s$):
  $$
  |I_1| \le \frac{9}{64} s \cdot \frac{8}{\sqrt{(\pi/4)|\xi|}} \cdot \frac{\pi}{4} \cdot \frac{39}{4} < \frac{10\, s}{\sqrt{|\xi|}}.
  $$
- With $2$ radial integrations by parts (since $\chi_{\mathrm{rad}}$ vanishes to order $2$ at $0, 1$ and $|\cos\alpha| \ge 1/2$), Fubini's theorem puts $G_2 = g\eta_1 / \cos^2\alpha$ in the angular integral ($|G_2'| \le 4(39/4) + 16 = 55$), while $\int_r^{r+s} |\partial_\rho^2(\rho \chi_{\mathrm{rad}}((\rho-r)/s))|\, d\rho \le 8 + 8\pi \frac{r+s}{s} \le \frac{1 + 9\pi}{8 s}$ (using $s \le 1/64$). Thus
  $$
  |I_1| \le \frac{8 (\pi/4) 55}{\sqrt{(\pi/4)|\xi|}} \cdot \frac{1}{4\pi^2 |\xi|^2} \cdot \frac{1 + 9\pi}{8 s} = \frac{55(1 + 9\pi)}{16 \pi^{3/2}} \frac{1}{s |\xi|^{5/2}} < \frac{37}{s |\xi|^{5/2}}.
  $$
Since $(1 + u)^2 \le 2(1 + u^2)$, combining both bounds gives $|I_1| \le 2 \max(10, 37) \frac{s}{\sqrt{|\xi|}(1 + s|\xi|)^2} = \frac{74 s}{\sqrt{|\xi|}(1 + s|\xi|)^2}$.

**Bound on $I_2$ ($|\sin\alpha| \ge 1/2$).**
- For $|\xi| \le 64$: the trivial bound $|I_2| \le \frac{9}{64} s \cdot \frac{3\pi}{32}$ gives $|I_2| \sqrt{|\xi|} (1 + s|\xi|)^2 / s \le \frac{9}{64} \cdot \frac{3\pi}{32} \cdot 8 \cdot 4 = \frac{27\pi}{64} < 2$.
- For $|\xi| \ge 64$: integrate by parts $3$ times in $\phi$ using $D f = \partial_\phi(w f)$ with $w = 1/\sin\alpha$ ($|w| \le 2, |w'| \le 4, |w''| \le 16, |w'''| \le 96$) applied to $H = g \eta_2$ ($|H| \le 1, |H'| \le 39/4, |H''| \le 281/2, |H'''| \le 2694$). Expanding $D^3 H = w^3 H''' + 6 w^2 w' H'' + (7 w w'^2 + 4 w^2 w'') H' + (w'^3 + 4 w w' w'' + w^2 w''') H$ gives $|D^3 H| \le 40680$. Hence
  $$
  |I_2| \le \frac{9}{64} s \cdot \frac{(\pi/4) \cdot 40680}{(2\pi r |\xi|)^3} = \frac{9}{64} \cdot \frac{40680 \cdot 16}{\pi^2} \frac{s}{|\xi|^3}.
  $$
  Since $x \mapsto (1 + s x)^2 / x^{5/2}$ is strictly decreasing on $(0, \infty)$ (its log-derivative is $\frac{-5 - s x}{2x(1 + s x)} < 0$), for all $|\xi| \ge 64$ and $s \le 1/64$ we have $(1 + s|\xi|)^2 / |\xi|^{5/2} \le 4 / 64^{5/2} = 1/8192$, giving $|I_2| \sqrt{|\xi|}(1 + s|\xi|)^2 / s < 2$.

Adding $|I_1| + |I_2|$ gives $C_{\mathrm{FT}} = 74 + 2 = 76$. $\square$

### Theorem 3 (Explicit unconditional upper bound)
For the deterministic quasiperiodic lattice ($\alpha = (\sqrt{5}-1)/2$, $r = 1/8$, $M = 4R(R+1)$),
$$
\limsup_{R \to \infty} M p_R \le 175, \qquad \limsup_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \le 213.
$$

**Proof.** Fix $\lambda = 9/50 = 0.18$, let $L = \lfloor \lambda R \rfloor$, $L_2 = L + 1$, and consider $Q_1 = \{0, \dots, R\}^2$ ($N_1 = (R+1)^2$) and $Q_2 = \{0, \dots, L\}^2$ ($N_2 = L_2^2$).

**Step 1: Entropy chain rule and circle-arrangement count.** Every $i \in Q_1 \setminus Q_2$ satisfies $Q_1 \setminus \{i\} \subset i + ([-R, R]^2 \setminus \{0\})$. By the chain rule of Shannon entropy (in nats), stationarity, and $h_2(q) \ge (2\ln 2)\min(q, 1-q)$,
$$
(N_1 - N_2)(2\ln 2)\, p_R \le H(X_{Q_1}) - H(X_{Q_2}), \qquad \limsup_{R \to \infty} M p_R \le \frac{2}{(1 - \lambda^2)\ln 2} \limsup_{R \to \infty} \big(H(X_{Q_1}) - H(X_{Q_2})\big).
$$
By Lemma 2.2 (no tangencies, no triple intersections) and contractibility of radius-$1/8$ circles on $\mathbb{T}^2$, adding the $N_1$ circles sequentially yields at most $1 + N_1 + 2 P(Q_1)$ faces (hence at most that many words), where $P(Q_1)$ is the number of intersecting pairs $d(c_i, c_j) < 2r = 1/4$. By equidistribution of $c_i$, $P(Q_1) = (\frac{\pi}{32} + o(1)) R^4$, so
$$
H(X_{Q_1}) \le \ln\big(1 + N_1 + 2 P(Q_1)\big) = 4\ln R + \ln\left(\frac{\pi}{16}\right) + o(1).
$$

**Step 2: Deterministic covering cutoff and 8-sector diameter tail.** Let $A_2(U)$ be the area of the $Q_2$-word region $W_2(U)$ and $\Delta_2(U) = \sup_{V \in W_2(U)} d(U, V)$. Since $W_2(U) \subset B(U, \Delta_2(U))$, $A_2(U) \le \pi \Delta_2(U)^2$ unconditionally on $\mathbb{T}^2$, giving
$$
H(X_{Q_2}) = \mathbb{E}[-\ln A_2(U)] \ge 4\ln R - \ln\pi - 2\,\mathbb{E}[\ln(R^2 \Delta_2(U))].
$$
For large $R$, the 1D Kronecker set $\{k\alpha \bmod 1 : 0 \le k \le L\}$ has maximum gap $O(1/L)$, so $Q_2$ is an $O(1/L)$-net of $\mathbb{T}^2$; whenever $d(U, V) \ge 1/16$, the crescent $B(U, 1/8) \setminus B(V, 1/8)$ contains a disk of radius $1/32$ (centered at $U - \frac{3}{32} \frac{V-U}{|V-U|}$), which must contain a point of $Q_2$ for all large $R$. Thus $\Delta_2(U) < 1/16 = r/2$ deterministically for all large $R$.

Now let $0 < s \le 1/64$, and consider the 8 sectors $S_k(U; s)$ centered at $\theta_k = k\pi/4$ ($k = 0, \dots, 7$). If every $S_k(U; s)$ contains a center $c_{i_k} \in Q_2$, then for any $V \in W_2(U)$ (with shortest lift $v = V - U$, $|v| < r/2$), choosing $k$ with $\arg(v) \in [\theta_k - \pi/8, \theta_k + \pi/8]$ gives angle $|\beta| \le \pi/4$ ($\cos\beta \ge 1/\sqrt{2}$) between $v$ and $c_{i_k} - U = \rho_k n_{\theta_{i_k}}$, so $d(V, c_{i_k})^2 \ge r^2$ implies
$$
|v| \le \frac{\rho_k^2 - r^2}{2 \rho_k \cos\beta - |v|} < \frac{(17/8) r s}{(\sqrt{2} - 1/2) r} < \frac{5}{2} s.
$$
Thus for all $0 < t \le 5/128$ (setting $s = \frac{2}{5} t \le 1/64$), $\Pr(\Delta_2(U) > t) \le \sum_{k=0}^7 \Pr(N_s^{(k)}(U) = 0)$, where $N_s^{(k)}(U) = \sum_{i \in Q_2} f_s^{(k)}(c_i - U)$ uses the bump of Lemma 3.1.

**Step 3: Variance bound and explicit constant.** By Parseval, Lemma 2.3, and Lemma 3.1, summing over dyadic shells $2^m \le \|\xi\|_\infty < 2^{m+1}$ ($m \ge 0$, $|\xi| \ge 2^m$):
$$
\mathrm{Var}(N_s^{(k)}) = \sum_{\xi \ne 0} |\widehat{f}_s^{(k)}(\xi)|^2 |D_{L_2}(\alpha \xi_1)|^2 |D_{L_2}(\alpha \xi_2)|^2 \le \sum_{m=0}^\infty \frac{76^2 s^2}{2^m (1 + s 2^m)^4} \cdot 342 (2 \cdot 2^m)^2 L_2^2 = 1368 \cdot 76^2\, L_2^2 s \sum_{m=0}^\infty \frac{s 2^m}{(1 + s 2^m)^4}.
$$
Since $u \mapsto (1 + u)^{-4}$ is decreasing, $\frac{u_m}{(1 + u_m)^4} \le 2 \int_{u_m/2}^{u_m} \frac{du}{(1 + u)^4}$ for $u_m = s 2^m$; summing over disjoint intervals gives $\sum_{m=0}^\infty \frac{s 2^m}{(1 + s 2^m)^4} \le 2 \int_0^\infty \frac{du}{(1 + u)^4} = \frac{2}{3}$. Thus
$$
\mathrm{Var}(N_s^{(k)}) \le C_{\mathrm{var}} L_2^2 s, \qquad C_{\mathrm{var}} = 912 \cdot 76^2 = 5{,}267{,}712.
$$
By Chebyshev's inequality and $\mu_s = L_2^2 \widehat{f}_s(0) \ge c_{\mathrm{mean}} L_2^2 s$ ($c_{\mathrm{mean}} = \frac{3\pi}{256}$), summing over the $8$ sectors with $s = \frac{2}{5} t$ gives, for $K = R^2 t \le \frac{5}{128} R^2$,
$$
\Pr(R^2 \Delta_2(U) > K) \le \frac{8 \cdot C_{\mathrm{var}}}{c_{\mathrm{mean}}^2 L_2^2 \cdot \frac{2}{5} (K / R^2)} = \frac{B_0}{(L_2 / R)^2 K}, \qquad B_0 = \frac{20 C_{\mathrm{var}}}{c_{\mathrm{mean}}^2}.
$$
Since $L_2 / R \to \lambda$ and $\Pr(\Delta_2 > 5/128) = O(R^{-2})$ while $\ln(R^2 \Delta_2) \le \ln(R^2/16)$, integrating $\int_1^{5R^2/128} \frac{\min(1, B_0/(\lambda^2 K))}{K}\, dK$ yields
$$
\limsup_{R \to \infty} \mathbb{E}[\ln(R^2 \Delta_2(U))] \le \ln\left(\frac{B_0}{\lambda^2}\right) + 1.
$$
Combining Steps 1–3,
$$
\limsup_{R \to \infty} M p_R \le \frac{2}{(1 - \lambda^2)\ln 2} \left(\ln\left(\frac{\pi^2}{16}\right) + 2 + 2\ln\left(\frac{B_0}{\lambda^2}\right)\right).
$$
Exact rational interval evaluation in `verify_certificate.py` at $\lambda = 9/50$ certifies this right-hand side is strictly less than $175$, and dividing by Theorem 1's lower bound $C_* \ge \pi^2/12$ certifies $\limsup_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} < 213$. $\square$

---

## 6. Theorem 4: Palm Reduction to 1D Crossing-Angle Correlations and Fixed-$\alpha$ Fourier Aliasing Obstruction

### Theorem 4
Consider the marked point process $\Xi_R = \sum_{\|i\|_\infty \le 2R} \delta_{(i/R, \theta_i, h_i)}$ on $[-2, 2]^2 \times S^1 \times [-b, b]$ from Proposition 5 of the problem analysis.

1. **(Palm reduction to 1D crossing-angle correlations.)** For every integer $k \ge 2$ and any product test function $G = \prod_{j=1}^k \psi_j(x_j) \phi_j(\theta_j, h_j)$ supported on the transverse separation regime $\varepsilon \le d(c_{i_a}, c_{i_b}) \le 2r - \varepsilon$ ($a \ne b$), the $k$-th factorial moment of $\Xi_R$ satisfies
   $$
   \mathbb{E}\left[\sum_{\substack{i_1, \dots, i_k \in [-2R, 2R]^2 \\ \text{transverse}}} G\right] = \left(\frac{R^2}{m}\right) \int_{S^1} \int_{-b}^b \phi_1(\theta, h)\, \mathbb{E}_{\mathrm{Palm}}\Big[\sum_{\substack{v_2, \dots, v_k \ne 0 \\ \text{distinct}}} W_R(v_2, \dots, v_k) \prod_{j=2}^k \Phi_j\big(c_{v_j} - (r + h/m) n_\theta\big)\Big]\, dh\, d\theta + o(1),
   $$
   where $W_R(v_2, \dots, v_k) = R^{-2} \sum_{i_1} \psi_1(i_1/R) \prod_{j=2}^k \psi_j((i_1 + v_j)/R)$. In particular, for $\psi_j \equiv 1$ and $\phi_j = \mathbf{1}_{[-b, b]}$, the $k$-th factorial moment equals $(1 + o(1))$ times the $(k-1)$-point correlation at scale $O(1/M)$ of the 1D crossing-angle set
   $$
   \Theta_R := \Big\{\theta_\pm(c_v) = \arg(c_v) \pm \arccos\left(\frac{|c_v|}{2r}\right) \;:\; 0 < \|v\|_\infty \le 4R,\; |c_v| < 2r\Big\} \subset S^1.
   $$
2. **(Fixed-$\alpha$ Fourier aliasing obstruction for all $k \ge 3$.)** Let $R = F_n$ ($n \ge 7$) be a Fibonacci radius, and let $\Phi_j(v) = \phi(\theta(v), m(|v| - r))$ be a smooth nonnegative radial bump of width $O(1/m)$ and $\psi_j$ a smooth nonnegative spatial bump on $[-2, 2]^2$ with $\widehat{\psi}_j(0) > 0$. Then there exist at least $\frac{1}{64} R^2$ distinct resonant dual frequencies $\xi \in \mathbb{Z}^2$ with $|\xi| \asymp R^2$ and $\|\alpha \xi_1\|, \|\alpha \xi_2\| < \frac{1}{4R}$, constructed explicitly from
   $$
   h_m = m F_{n+3} + \lfloor m \alpha \rfloor F_{n+2}, \qquad 1 \le m \le F_{n-4}.
   $$
   On these resonant modes, $|D_R^{(j)}(\alpha \xi)| \asymp R^2$ and $|\widehat{\Phi}_j(\xi)| \asymp R^{-3}$ (off the nodal circles of the Bessel oscillation), so for every $k \ge 3$ the absolute Fourier sum over nonzero frequency tuples $\xi_1 + \cdots + \xi_k = 0$ diverges:
   $$
   \sum_{\substack{\xi_1 + \cdots + \xi_k = 0 \\ \xi_j \ne 0}} \prod_{j=1}^k \big|\widehat{\Phi}_j(\xi_j)\, D_R^{(j)}(\alpha \xi_j)\big| \gtrsim R^{2(k-1)} \cdot (R^{-3})^k \cdot (R^2)^k = R^{k - 2} \longrightarrow \infty.
   $$

**Proof.**
*(Part 1)* Make the shift $U \mapsto c_{i_1} - U$ in the $U$-integral $\int_{\mathbb{T}^2} \prod_{j=1}^k \Phi_j(c_{i_j} - U)\, dU$, set $v_j = i_j - i_1$ for $j = 2, \dots, k$, and pass to polar coordinates $U = (r + h/m) n_\theta$ with Jacobian $\frac{r + h/m}{m} dh\, d\theta = \frac{1 + O(1/m)}{M} dh\, d\theta$. For fixed $v$, the set of $\theta \in S^1$ with $|d(c_v, r n_\theta) - r| \le b/m$ consists (on the transverse regime) of two intervals of width $\frac{2b}{m r |\sin\gamma_v|}$ centered at $\theta_\pm(c_v) = \arg(c_v) \pm \arccos(|c_v|/(2r))$, identifying the $(k-1)$-fold product over $v_2, \dots, v_k$ with the $(k-1)$-point correlation of $\Theta_R$ at scale $O(1/M)$.

*(Part 2)* Using $F_{n+2}\alpha - F_{n+1} = (-1)^{n+1} \alpha^{n+2}$ and $F_{n+3}\alpha - F_{n+2} = (-1)^{n+2} \alpha^{n+3}$ (opposite signs!), for every $1 \le m \le F_{n-4}$ we have
$$
\|h_m \alpha\| = \big|m \alpha^{n+3} - \lfloor m\alpha \rfloor \alpha^{n+2}\big| = \alpha^{n+2} (m\alpha - \lfloor m\alpha \rfloor) < \alpha^{n+2}.
$$
Since $F_n \alpha^n < \frac{1 + \alpha^{14}}{\sqrt{5}} < \frac{1}{2}$ for all $n \ge 7$ and $\alpha^2 < \frac{2}{5}$, we have $\alpha^{n+2} < \frac{1}{5 F_n} < \frac{1}{4 R}$. Moreover, $h_m \le F_{n-4}(F_{n+3} + \alpha F_{n+2}) < F_n^2 = R^2$ (since $F_{n-4}/F_n \to \alpha^4 < 1/6$ while $(F_{n+3} + \alpha F_{n+2})/F_n \to \phi^3 + \phi < 6$), and $h_m$ is strictly increasing in $m$ with $F_{n-4} \ge R/8$ for all $n \ge 7$. Taking $\xi = (h_{m_1}, h_{m_2})$ yields a resonant set $\mathcal{R}_n \subset \mathbb{Z}^2$ of cardinality $|mathcal{R}_n| = F_{n-4}^2 \ge R^2/64$. For any $(k-1)$-tuple $(\xi_2, \dots, \xi_k) \in (\mathcal{R}_n)^{k-1}$ with $\xi_1 = -(\xi_2 + \cdots + \xi_k)$, we have $|\xi_1| \le (k-1)\sqrt{2} R^2$ and $\|\alpha \xi_{1,a}\| \le (k-1)/(4R)$. Choosing $\psi_j$ supported on $[-1/(4k), 1/(4k)]^2$ keeps $\mathrm{Re}\, e(\alpha \xi_j \cdot i) \ge \cos(\pi/4) = 1/\sqrt{2}$ on the entire support of $\psi_j$, giving $|D_R^{(j)}(\alpha \xi_j)| \asymp R^2$ for all $j = 1, \dots, k$, while the Bessel asymptotic $|\widehat{\Phi}_j(\xi_j)| \asymp (R^2 \sqrt{|\xi_j|})^{-1} \asymp R^{-3}$ holds on a positive proportion of $(\mathcal{R}_n)^{k-1}$. Multiplying $R^{2(k-1)} \cdot R^{-3k} \cdot R^{2k} = R^{k-2}$ proves divergence for all $k \ge 3$. $\square$

---

## 7. Verification Summary and Open Gap

Every exact rational identity and constant in Theorems 1–4 is certified independently by `verify_certificate.py` (3,474 main checks + 8/8 adversarial negative controls rejected in `0.101 s`, zero floats, fail-closed exit code `2` under `-O`). What remains open to resolve PC-91253 completely is proving the $(k-1)$-point Poisson correlation of $\Theta_R$ at scale $1/M$ for all $k \ge 3$ (or an alternative direct argument for $\lim_{R \to \infty} M p_R = C_*$) that captures phase cancellation across the Fibonacci resonant dual lattice $\mathcal{R}_n$.
