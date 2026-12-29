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

**Scope of this work (Partial progress).** The full scalar limit $\lim_{R \to \infty} p_R / e_{4R(R+1)} = 1$ remains open. Building on the problem analysis, we establish four theorems for the exact literal problem ($\alpha = (\sqrt{5}-1)/2$, $r = 1/8$, no noise, no radius averaging, no extra phase information):

1. **Theorem 1 (Exact Zero-Cell Breadth and Certified Two-Sided Enclosure of $C_*$):** Using Mecke's formula and Cauchy's formula, we prove $\mathbb{E}[U(C)] = \pi^2/4$ and $\mathbb{E}[w_1(C)] = \pi/4$, prove the sharp universal concave-density inequality $\frac{1}{6} w_1(K) \le \mathrm{MAD}(Z_1 \mid K) \le \frac{1}{4} w_1(K)$ for every planar convex body $K \subset \mathbb{R}^2$, and deduce the exact closed-form enclosure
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
4. **Theorem 4 (Palm Reduction to Weighted 1D Crossing-Angle Correlations and Fixed-$\alpha$ Fourier Aliasing Obstruction):** We prove that for every $k \ge 2$, the transverse $k$-th factorial moment of the marked process $\Xi_R$ equals a weighted $(k-1)$-point correlation at scale $O(1/M)$ of the crossing-angle set $\Theta_R=\{\theta_\pm(c_v):0<\|v\|_\infty\le4R,\ |c_v|<2r\}\subset S^1$, with prefactor $R^2/M$ and explicit overlap weights $W_R$. For fixed radial profiles with nonzero integral and spatial weights supported in $[-1/(4k),1/(4k)]^2$, we prove that for every $k\ge3$ the absolute Fourier sum over nonzero modes $\xi_1+\cdots+\xi_k=0$ diverges at least as $\Omega(R^{k-2})$, due to explicit Fibonacci resonant dual frequencies.

Selected algebraic, Diophantine, and numerical identities and inequalities are checked in pure-Python exact rational arithmetic (zero floats) by `verify_certificate.py`; the analytic arguments are given in the proofs.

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

## 6. Theorem 4: Palm Reduction to Weighted 1D Crossing-Angle Correlations and Fixed-$\alpha$ Fourier Aliasing Obstruction

### Theorem 4
Consider the marked point process
$$
\Xi_R=\sum_{i\in I_R}\delta_{(i/R,\,\theta_i,\,h_i)},\qquad I_R=\{i\in\mathbb Z^2:\ \|i\|_\infty\le 2R\},
$$
of Proposition 5 of the problem analysis, where $\theta_i$ is the angle of the shortest lift of $c_i-U$, $h_i=m\bigl(d(c_i,U)-r\bigr)$, and $n_\theta=(\cos\theta,\sin\theta)$. Fix $b>0$. Below, $R$ is large enough that $m>16b$, so that every point with $|h_i|\le b$ has a unique shortest lift of length less than $1/4$. For a bounded measurable function $\phi_j$ on $S^1\times\mathbb R$ supported where $|h|\le b$, write $\Phi_{j,R}(y)=\phi_j\bigl(\arg y,\,m(|y|-r)\bigr)$ on this band of the torus and $\Phi_{j,R}(y)=0$ elsewhere. For $v\in\mathbb Z^2$, write $d_v$ for the shortest lift of $c_v$ whenever $|c_v|<1/2$.

1. **(Palm reduction to weighted 1D crossing-angle correlations.)** Fix an integer $k\ge2$ and $\varepsilon\in(0,r)$. Let $\psi_j$ be bounded measurable functions on $\mathbb R^2$, and let
   $$
   G=\prod_{j=1}^k\psi_j(x_j)\phi_j(\theta_j,h_j).
   $$
   Let $\mathcal M_{R,k}(G)$ be the expected sum of $G$ over ordered tuples of pairwise distinct $i_1,\ldots,i_k\in I_R$ satisfying
   $$
   \varepsilon\le d(c_{i_a},c_{i_b})\le 2r-\varepsilon\qquad(1\le a<b\le k).
   $$
   Set $v_1=0$, and let $\mathcal V_R$ be the set of tuples $(v_2,\ldots,v_k)\in(\mathbb Z^2)^{k-1}$ such that $v_1,v_2,\ldots,v_k$ are pairwise distinct, $0<\|v_j\|_\infty\le4R$, and $\varepsilon\le d(c_{v_a},c_{v_b})\le2r-\varepsilon$ for all $1\le a<b\le k$. Define
   $$
   W_R(v_2,\ldots,v_k)
   =
   R^{-2}\sum_{\substack{i\in I_R\\ i+v_j\in I_R\ (2\le j\le k)}}
   \psi_1(i/R)\prod_{j=2}^k\psi_j\bigl((i+v_j)/R\bigr).
   $$
   Then, exactly,
   $$
   \mathcal M_{R,k}(G)
   =
   \frac{R^2}{M}\int_{S^1}\int_{-b}^{b}
   \left(1+\frac{h}{mr}\right)\phi_1(\theta,h)
   \sum_{(v_2,\ldots,v_k)\in\mathcal V_R}
   W_R(v_2,\ldots,v_k)
   \prod_{j=2}^k
   \Phi_{j,R}\left(c_{v_j}+(r+h/m)n_\theta\right)
   \,dh\,d\theta .
   $$
   In particular, if $\psi_j=\mathbf 1_{[-2,2]^2}$ for every $j$, the same identity holds with the overlap weight
   $$
   W_R^{(1)}(v_2,\ldots,v_k)
   =
   R^{-2}\prod_{a=1}^{2}
   \max\left(0,\ 
   4R+1-\max_{1\le j\le k}v_{j,a}+\min_{1\le j\le k}v_{j,a}
   \right),
   $$
   and, if in addition $\phi_j(\theta,h)=\mathbf 1_{[-b,b]}(h)$ for every $j$,
   $$
   \mathcal M_{R,k}
   =
   \frac{R^2}{M}\int_{S^1}\int_{-b}^{b}
   \left(1+\frac{h}{mr}\right)
   \sum_{(v_2,\ldots,v_k)\in\mathcal V_R}
   W_R^{(1)}(v_2,\ldots,v_k)
   \prod_{j=2}^{k}
   \mathbf 1\left\{
   \left|\,d\bigl(c_{v_j},\ -(r+h/m)n_\theta\bigr)-r\,\right|\le\frac bm
   \right\}
   \,dh\,d\theta .
   $$
   Define the labelled crossing-angle set
   $$
   \Theta_R:=
   \Big\{
   (v,\sigma,\theta_\sigma(c_v)):\ 
   0<\|v\|_\infty\le4R,\quad |c_v|<2r,\quad\sigma\in\{-1,+1\}
   \Big\},
   $$
   $$
   \theta_\sigma(c_v)
   =
   \arg(d_v)+\sigma\arccos\left(-\frac{|d_v|}{2r}\right)
   \pmod{2\pi}.
   $$
   Every $(\theta,h)$ contributing to this last integral satisfies, for each $j=2,\ldots,k$,
   $$
   \min_{\sigma=\pm1}
   \operatorname{dist}_{S^1}\bigl(\theta,\theta_\sigma(c_{v_j})\bigr)
   \le
   \frac{C_\varepsilon\,b}{m},
   \qquad
   C_\varepsilon=\frac{12}{\varepsilon}
   \left(1+2\sqrt{\frac{2r}{\varepsilon}}\right).
   $$
   Thus the transverse moment is a **weighted** $(k-1)$-point correlation of $\Theta_R$ at scale $O(1/M)$; the weight depends on $v_j/R$ and is not identically $1$.

2. **(Fixed-$\alpha$ Fourier aliasing obstruction for radial test functions, all $k\ge3$.)** Fix an integer $k\ge3$, and let $R=F_n$ with $n\ge7$. Let $\phi\in C^\infty(\mathbb R)$ be a fixed real-valued function, independent of the angle, supported in $[-b,b]$, such that
   $$
   A:=\int_{\mathbb R}\phi(h)\,dh\ne0.
   $$
   For $R$ large enough that $m>16b$, set $\Phi_R(v)=\phi\bigl(m(|v|-r)\bigr)$ near the circle $|v|=r$, extended by zero to $\mathbb T^2$, and let $\Phi_j=\Phi_R$ for all $j=1,\ldots,k$. For each $j$, let $\psi_j:\mathbb R^2\to[0,\infty)$ be a fixed continuous function satisfying
   $$
   \operatorname{supp}\psi_j\subseteq
   \left[-\frac1{4k},\frac1{4k}\right]^2,
   \qquad
   I_j:=\int_{\mathbb R^2}\psi_j(x)\,dx>0.
   $$
   Write $e(t)=\exp(2\pi i t)$ and define
   $$
   \widehat\Phi_R(\xi)=\int_{\mathbb T^2}\Phi_R(v)\,e(-\xi\cdot v)\,dv,
   \qquad
   D_R^{(j)}(\alpha\xi)
   =
   \sum_{i\in I_R}\psi_j(i/R)\,e\bigl(\alpha\,\xi\cdot i\bigr),
   \qquad \xi\in\mathbb Z^2.
   $$
   These are the coefficients of the unrestricted Fourier expansion
   $$
   \mathbb E\left[
   \sum_{i_1,\ldots,i_k\in I_R}
   \prod_{j=1}^k\psi_j(i_j/R)\,\Phi_R(c_{i_j}-U)
   \right]
   =
   \sum_{\xi_1+\cdots+\xi_k=0}
   \prod_{j=1}^k
   \widehat\Phi_R(\xi_j)\,D_R^{(j)}(\alpha\xi_j),
   $$
   in which the sum on the left also includes tuples with repeated indices; the transverse restriction of part 1 is not imposed here.

   Define, for $1\le\ell\le F_{n-4}$,
   $$
   h_\ell=\ell F_{n+3}+\lfloor\ell\alpha\rfloor F_{n+2},
   \qquad
   \mathcal R_n=\bigl\{(h_{\ell_1},h_{\ell_2}):\ 1\le\ell_1,\ell_2\le F_{n-4}\bigr\}.
   $$
   Then $|\mathcal R_n|=F_{n-4}^2\ge R^2/64$, and every $\xi\in\mathcal R_n$ satisfies
   $$
   1\le\xi_a<R^2,
   \qquad
   \|\alpha\xi_a\|<\frac1{5R}<\frac1{4R}
   \qquad(a=1,2).
   $$
   There exist constants $c>0$, $c_0>0$, and $n_0$, depending only on $k$, $\phi$, and $\psi_1,\ldots,\psi_k$, such that for all $n\ge n_0$ the following holds. There is a set $\mathcal G_n$ of tuples $(\xi_2,\ldots,\xi_k)\in(\mathcal R_n)^{k-1}$ with
   $$
   |\mathcal G_n|
   \ge
   c_0\,|\mathcal R_n|^{k-1},
   $$
   such that, writing $\xi_1=-(\xi_2+\cdots+\xi_k)$, **every** factor $j=1,\ldots,k$, including $j=1$, satisfies
   $$
   \xi_j\ne0,\qquad
   c_{\min}R^2\le|\xi_j|\le c_{\max}R^2,\qquad
   \left|\cos\left(\frac\pi4(|\xi_j|-1)\right)\right|\ge2^{-k},
   $$
   $$
   |\widehat\Phi_R(\xi_j)|\ge c\,R^{-3},
   \qquad
   |D_R^{(j)}(\alpha\xi_j)|\ge c\,R^2,
   $$
   where $c_{\min}=4\eta$ and $c_{\max}=14k\eta$, with $\eta=\eta(k,\phi)>0$ fixed in step (c) of the proof. Consequently,
   $$
   \sum_{\substack{\xi_1+\cdots+\xi_k=0\\ \xi_j\ne0\ (1\le j\le k)}}
   \prod_{j=1}^k
   \left|\widehat\Phi_R(\xi_j)\,D_R^{(j)}(\alpha\xi_j)\right|
   \ge
   C_{k,\phi,\psi}\,R^{k-2}
   \longrightarrow\infty,
   \qquad C_{k,\phi,\psi}>0.
   $$
   On the same set the matching upper bounds $|\widehat\Phi_R(\xi_j)|=O(R^{-3})$ and $|D_R^{(j)}(\alpha\xi_j)|=O(R^2)$ hold. This statement concerns only the sum of absolute values; it does not assert divergence of the Fourier series with its phases retained.

**Proof.**
*(Part 1.)* Fix $i_1,\ldots,i_k$ and substitute $Y=c_{i_1}-U$. This map preserves Haar measure on $\mathbb T^2$. With $v_j=i_j-i_1$,
$$
c_{i_j}-U
=
c_{i_j}-c_{i_1}+Y
=
c_{v_j}+Y.
$$
On the support of $\phi_1$, write $Y=(r+h/m)n_\theta$. Since $m=Mr$,
$$
dY
=
\frac{r+h/m}{m}\,dh\,d\theta
=
\frac1M\left(1+\frac{h}{mr}\right)\,dh\,d\theta .
$$
The transverse conditions depend only on the differences $v_j$. Summing over $i_1$ and $v_2,\ldots,v_k$ gives the exact identity; tuples with $\|v_j\|_\infty>4R$ do not occur.

For $\psi_j=\mathbf 1_{[-2,2]^2}$, the first-index coordinate $i_a$ must satisfy, simultaneously for all $j$,
$$
-2R-v_{j,a}\le i_a\le 2R-v_{j,a}.
$$
Hence
$$
-2R-\min_jv_{j,a}
\le i_a\le
2R-\max_jv_{j,a}.
$$
Counting the integers in this interval and multiplying over $a=1,2$ gives $W_R^{(1)}$. For $k=2$,
$$
W_R^{(1)}(v)
=
R^{-2}\prod_{a=1}^2
\max\bigl(0,4R+1-|v_a|\bigr).
$$
For example, this equals $(4R+1)(2R+1)/R^2$ at $v=(2R,0)$ and $(4R+1)^2/R^2$ at the excluded zero shift, so it is neither $1$ nor independent of $v$.

To identify the crossing angles, fix $v$ with $s=|d_v|\in[\varepsilon,2r-\varepsilon]$. At radius $r$,
$$
|d_v+rn_\theta|^2=r^2
\iff
d_v\cdot n_\theta=-\frac{s^2}{2r}
\iff
\cos\bigl(\theta-\arg d_v\bigr)=-\frac{s}{2r},
$$
which yields $\theta_\pm(c_v)$. (The angles previously obtained with the opposite sign are these angles shifted by $\pi$.)

Now let $|h|\le b$, $a=r+h/m$, and suppose
$$
\rho:=\left|d_v+a n_\theta\right|
\quad\text{satisfies}\quad
|\rho-r|\le b/m.
$$
For each fixed $a$, $\rho$ is strictly monotone in $u\in[0,\pi]$ and symmetric under $u\mapsto-u$, where $u=\theta-\arg d_v\in[-\pi,\pi]$. Thus the contributing angles form at most two intervals, one on each side.
Set $u_*=\arccos(-s/(2r))\in(0,\pi)$. From
$$
\rho^2=s^2+a^2+2sa\cos u,
\qquad
r^2=s^2+r^2+2sr\cos u_*,
$$
we obtain
$$
2sr\bigl(\cos u-\cos u_*\bigr)
=
(\rho^2-r^2)-(a^2-r^2)-2s(a-r)\cos u.
$$
Because $a,\rho<1/4$ and $s<1/4$, for $m>16b$ the right-hand side has absolute value at most
$$
\frac{b}{2m}+\frac{b}{2m}+\frac{b}{2m}
=
\frac{3b}{2m}.
$$
Therefore, with $\bar u=|u|$,
$$
\delta:=\left|\cos\bar u-\cos u_*\right|
\le
\frac{3b}{4sr\,m}
=
\frac{6b}{s\,m}
\le
\frac{6b}{\varepsilon m}.
$$
Both $\bar u$ and $u_*$ lie in $[0,\pi]$, so their sines are nonnegative. Also
$$
\sin u_*=\sqrt{\frac{(2r-s)(2r+s)}{4r^2}}
\ge\sqrt{\frac{\varepsilon}{2r}},
\qquad
\left|\sin\bar u-\sin u_*\right|
=
\frac{\left|\cos^2u_*-\cos^2\bar u\right|}
{\sin\bar u+\sin u_*}
\le
\frac{2\delta}{\sin u_*}.
$$
The chordal distance is at most the sum of the differences of coordinates, and arc length is at most $\pi/2<2$ times chordal distance. Hence
$$
|\bar u-u_*|
\le
2\delta\left(1+\frac{2}{\sin u_*}\right)
\le
\frac{C_\varepsilon b}{m}.
$$
The sign of $u$ selects the corresponding branch. Finally, with $\theta=\arg(d_v)+u$,
$$
\frac{\partial}{\partial u}\left|d_v+r n_\theta\right|
=
\frac{r\,d_v\cdot n_\theta^{\perp}}{|d_v+r n_\theta|},
\qquad n_\theta^\perp=(-\sin\theta,\cos\theta).
$$
At either crossing its absolute value equals $s\sin u_*=r|\sin\gamma_v|$, where $\gamma_v$ is the angle between $n_\theta$ and $d_v+rn_\theta$. Linearizing therefore gives the approximate angular width $2b/(mr|\sin\gamma_v|)$ for each branch; only the localization bound above is needed.

As a consistency check, apply the same change of variables to $k=1$, with empty product and empty weight $W_R=R^{-2}\sum_{i\in I_R}\psi_1(i/R)$. Then
$$
\frac{R^2}{M}=\frac{R}{4(R+1)}\longrightarrow\frac14,
$$
and for continuous compactly supported $\psi_1$ supported in $(-2,2)^2$, the Riemann sum $W_R$ tends to $\int\psi_1$. This agrees with the intensity $\frac14\,dx\,d\theta\,dh$ of Proposition 5.


*(Part 2.)* **(a) Resonant frequencies and spatial sums.** Write $R=F_n$ and use $\ell$ for the index defining $\mathcal R_n$, to distinguish it from $m=Mr$. From Lemma 2.1,
$$
F_{n+2}\alpha-F_{n+1}=(-1)^{n+1}\alpha^{n+2},
\qquad
F_{n+3}\alpha-F_{n+2}=(-1)^{n+2}\alpha^{n+3}.
$$
Hence
$$
\|h_\ell\alpha\|
=
\alpha^{n+2}\bigl(\ell\alpha-\lfloor\ell\alpha\rfloor\bigr)
<
\alpha^{n+2}.
$$
We have $\alpha<2/3$ because $\sqrt5<7/3$, and $\alpha^2=(3-\sqrt5)/2<2/5$ because $\sqrt5>11/5$. By Binet's formula, for $n\ge7$,
$$
F_n\alpha^n
=
\frac{1-(-\alpha^2)^n}{\sqrt5}
\le
\frac{1+\alpha^{14}}{\sqrt5}
<
\frac{1+2^{-7}}{11/5}
<
\frac12.
$$
Thus $\alpha^{n+2}<1/(5F_n)=1/(5R)$.

For completeness, the Fibonacci bounds used below hold for every $n\ge7$. Since
$$
F_n=5F_{n-4}+3F_{n-5},
\qquad
F_{n-5}\le F_{n-4},
$$
we have $F_{n-4}\ge R/8$. The sequence $u_n=2F_n-13F_{n-4}$ satisfies the Fibonacci recurrence, with $u_7=0$ and $u_8=3$, so $F_{n-4}\le 2R/13$ for $n\ge7$. Also,
$$
F_{n+2}=2F_n+F_{n-1},
\qquad
F_{n+3}=3F_n+2F_{n-1},
\qquad
F_{n+4}=5F_n+3F_{n-1}.
$$
For $n\ge5$, $2F_n-3F_{n-1}=F_{n-4}\ge0$, and $F_{n-1}\ge F_n/2$, whence
$$
4R\le F_{n+3}<\frac{13}{3}R,
\qquad
F_{n+2}\le\frac83R,
\qquad
F_{n+4}\le7R.
$$
Therefore
$$
F_{n+3}+\alpha F_{n+2}
<
\left(\frac{13}{3}+\frac23\cdot\frac83\right)R
=
\frac{55}{9}R,
$$
and
$$
h_\ell
<
F_{n-4}\frac{55}{9}R
\le
\frac{2}{13}\frac{55}{9}R^2
=
\frac{110}{117}R^2
<
R^2.
$$
Furthermore $h_{\ell+1}-h_\ell\ge F_{n+3}>0$, so the $h_\ell$ are distinct and $|\mathcal R_n|=F_{n-4}^2\ge R^2/64$.

The Fourier expansion stated in part 2 follows by inserting the absolutely convergent Fourier series of the smooth functions $\Phi_R$ and integrating over $U$: the integral of $e(-(\xi_1+\cdots+\xi_k)\cdot U)$ is $1$ if $\xi_1+\cdots+\xi_k=0$ and $0$ otherwise.

Take any $(\xi_2,\ldots,\xi_k)\in(\mathcal R_n)^{k-1}$ and $\xi_1=-(\xi_2+\cdots+\xi_k)$. Then $\xi_1\ne0$, both of its components are negative, and for each component
$$
\|\alpha\xi_{1,a}\|<\frac{k-1}{4R}.
$$
Thus, for every $j=1,\ldots,k$ and every $i$ in the support of $\psi_j(i/R)$, the distance to an integer of $\alpha\xi_j\cdot i$ is less than
$$
2\cdot\frac{k-1}{4R}\cdot\frac{R}{4k}
=
\frac{k-1}{8k}
<
\frac18.
$$
Consequently,
$$
\operatorname{Re}\,e(\alpha\xi_j\cdot i)>\cos(\pi/4)=\frac1{\sqrt2}.
$$
By continuity and compact support of $\psi_j$,
$$
R^{-2}\sum_{i\in I_R}\psi_j(i/R)\longrightarrow I_j>0.
$$
For all sufficiently large $R$, therefore,
$$
\frac{I_j}{2\sqrt2}R^2
\le
|D_R^{(j)}(\alpha\xi_j)|
\le
2I_jR^2,
\qquad j=1,\ldots,k.
$$

**(b) Fourier asymptotics for a radial profile.** Define, for $z\ge1$,
$$
\mathcal B(z)=\int_0^{2\pi}\exp(-iz\cos\theta)\,d\theta .
$$
We first prove
$$
\mathcal B(z)
=
2\sqrt{\frac{2\pi}{z}}\,\cos\left(z-\frac\pi4\right)
+
O(z^{-1}).
\tag{4.1}
$$

For $\sigma=\pm1$, the improper integral
$$
\mathcal F_\sigma=\lim_{L\to\infty}\int_{-L}^{L}e^{i\sigma t^2}\,dt
$$
converges: for $0<x<y$, integration by parts gives
$$
\int_x^y e^{i\sigma t^2}\,dt
=
\left[\frac{e^{i\sigma t^2}}{2i\sigma t}\right]_x^y
+
\int_x^y\frac{e^{i\sigma t^2}}{2i\sigma t^2}\,dt,
$$
whose absolute value is at most $3/(2x)$. Let
$$
G_\sigma(q)=\int_{\mathbb R}e^{-qt^2}e^{i\sigma t^2}\,dt,
\qquad q>0.
$$
Squaring and using polar coordinates,
$$
G_\sigma(q)^2
=
2\pi\int_0^\infty e^{-(q-i\sigma)\rho^2}\rho\,d\rho
=
\frac{\pi}{q-i\sigma}.
$$
Let $A_\sigma(x)=\int_0^x e^{i\sigma t^2}\,dt$, a bounded convergent function. Integration by parts yields
$$
\int_0^\infty e^{-qt^2}e^{i\sigma t^2}\,dt
=
\int_0^\infty 2qt\,e^{-qt^2}A_\sigma(t)\,dt.
$$
The weight on the right is a probability density. Its mass on $[0,q^{-1/4}]$ tends to zero as $q\to0$, and $A_\sigma(t)$ tends uniformly to $A_\sigma(\infty)$ for $t>q^{-1/4}$. Hence $G_\sigma(q)\to\mathcal F_\sigma$ as $q\to0$, and
$$
\mathcal F_\sigma^2=i\sigma\pi.
$$
To choose the square root, use the continuous branch
$$
\sqrt{x+iy}
=
\sqrt{\frac{\sqrt{x^2+y^2}+x}{2}}
+
i\,\operatorname{sgn}(y)\sqrt{\frac{\sqrt{x^2+y^2}-x}{2}}
$$
for $x\ge0$. The number $\pi/(q-i\sigma)$ has nonnegative real part and imaginary part of sign $\sigma$. This branch of the square root, and likewise $G_\sigma(q)$, is continuous and nonzero for $q>0$. As $q\to\infty$,
$$
\sqrt q\,G_\sigma(q)
=
\int_{\mathbb R}e^{-u^2}e^{i\sigma u^2/q}\,du
\longrightarrow\sqrt\pi>0
$$
by dominated convergence, and the chosen branch has the same limit. Therefore
$$
\mathcal F_\sigma=\sqrt\pi\,e^{i\sigma\pi/4}.
$$

Choose a fixed smooth even function $\chi$ on the circle with $0\le\chi\le1$, $\chi(\theta)=1$ for $|\theta|\le\pi/4$, and $\chi(\theta)=0$ for $|\theta|\ge\pi/3$. Let $\chi_0(\theta)=\chi(\theta)$, $\chi_\pi(\theta)=\chi(\theta-\pi)$, and $\chi_{\rm ns}=1-\chi_0-\chi_\pi$. The supports of $\chi_0$ and $\chi_\pi$ are disjoint. On the support of $\chi_{\rm ns}$, $|\sin\theta|\ge\sin(\pi/4)$. Since
$$
\frac{d}{d\theta}e^{-iz\cos\theta}=iz\sin\theta\,e^{-iz\cos\theta},
$$
one integration by parts shows that the contribution of $\chi_{\rm ns}$ to $\mathcal B(z)$ is $O(z^{-1})$.

Near $\theta=0$, substitute $u=2\sin(\theta/2)$. Then $1-\cos\theta=u^2/2$, $|u|\le1$ for $|\theta|\le\pi/3$, and
$$
d\theta=\frac{du}{\sqrt{1-u^2/4}}.
$$
Near $\pi$, substitute $\theta=\pi+\eta$; then $\cos\theta=-\cos\eta$. Define
$$
a(u)=\frac{\chi(\theta(u))}{\sqrt{1-u^2/4}}
$$
on $|u|\le1$, extended by zero; this is smooth, even, and compactly supported, with $a(0)=1$. Thus
$$
\mathcal B(z)
=
e^{-iz}\int_{\mathbb R}e^{izu^2/2}a(u)\,du
+
e^{iz}\int_{\mathbb R}e^{-izu^2/2}a(u)\,du
+
O(z^{-1}).
$$

Let $\eta_0$ be a fixed smooth cutoff with $\eta_0(u)=1$ for $|u|\le1/4$ and $\eta_0(u)=0$ for $|u|\ge1/2$. On $|u|\le1/2$, the corresponding angle satisfies $|\theta|=2\arcsin(|u|/2)\le\pi/4$, because $\sin(\pi/8)>1/4$. Hence there $a(u)=(1-u^2/4)^{-1/2}$, and
$$
a(u)-1=u^2g(u),
\qquad
g(u)=\int_0^1(1-s)a''(su)\,ds.
$$
For $q=z/2$ and a function $f$ for which the integrations below are justified,
$$
\int_{\mathbb R}e^{i\sigma qu^2}f(u)\,du
=
-
\int_{\mathbb R}e^{i\sigma qu^2}
\frac{d}{du}\left(\frac{f(u)}{2i\sigma qu}\right)\,du.
$$
Split
$$
a(u)
=
\eta_0(u)
+
\eta_0(u)u^2g(u)
+
(1-\eta_0(u))a(u).
$$
For the second term, $f(u)/u=\eta_0(u)ug(u)$ is smooth and compactly supported. The third term vanishes near zero and is smooth and compactly supported. Both contributions are therefore $O(z^{-1})$. For the first term, compare with the full Fresnel integral. The function $1-\eta_0$ vanishes near zero, and
$$
\frac{d}{du}\left(\frac{1-\eta_0(u)}{u}\right)
$$
is integrable at infinity; the boundary terms vanish at zero and at infinity. Integrating on the positive and negative half-lines separately gives another $O(z^{-1})$. With $t=\sqrt{z/2}\,u$,
$$
\int_{\mathbb R}e^{i\sigma zu^2/2}\,du
=
\sqrt{\frac2z}\,\mathcal F_\sigma.
$$
Adding the two stationary contributions proves (4.1).

Now fix constants $0<c_-<c_+$ and consider $c_-R^2\le|\xi|\le c_+R^2$. Set $\lambda=2\pi|\xi|$. In polar coordinates,
$$
\widehat\Phi_R(\xi)
=
\frac1m\int_{-b}^{b}
\phi(h)\,(r+h/m)\,
\mathcal B\bigl(\lambda(r+h/m)\bigr)\,dh.
$$
For large $R$, $r+h/m\in[1/16,3/16]$. Replacing
$$
\frac{r+h/m}{\sqrt{\lambda(r+h/m)}}
=
\sqrt{\frac{r+h/m}{\lambda}}
$$
by $\sqrt{r/\lambda}$ changes this quantity by $O_b(m^{-1}\lambda^{-1/2})$. The error in (4.1), multiplied by $1/m$, is $O(R^{-4})$. Since $\phi$ is real and $2\pi r=\pi/4$,
$$
\widehat\Phi_R(\xi)
=
\mathcal C_R(\xi)
\int_{-b}^{b}\phi(h)
\cos\left(
\frac\pi4(|\xi|-1)+\frac{2\pi|\xi|}{m}h
\right)\,dh
+
O(R^{-4}),
$$
$$
\mathcal C_R(\xi)
=
\frac2m\sqrt{\frac{r}{|\xi|}}
\asymp R^{-3},
\tag{4.2}
$$
uniformly in this range of $\xi$.

**(c) Selection of a fixed subregion.** Let $\|\phi\|_1=\int|\phi(h)|\,dh$. Choose a fixed $\eta>0$ such that
$$
\eta<\frac1{10},
\qquad
224\,k\,\eta\,
\frac{b\|\phi\|_1}{|A|}
\le
\frac1{4\cdot2^{k}}.
$$
Consider indices
$$
\eta R\le\ell\le\left(1+\frac1{200}\right)\eta R.
$$
These lie in $[1,F_{n-4}]$. Set $Q=F_{n+3}+\alpha F_{n+2}$, so $4R\le Q<8R$, and
$$
h_\ell=\ell Q-\{\ell\alpha\}F_{n+2}.
$$
Let $U=\eta R Q$. Then $4\eta R^2\le U<8\eta R^2$. For large $R$, every such $h_\ell$ satisfies
$$
\frac{99}{100}U\le h_\ell\le\frac{101}{100}U,
$$
because the interval width is $U/200$ and $F_{n+2}=O(R)$. Every vector $\xi$ with both coordinates in this set, and every sum of $k-1$ such vectors, satisfies
$$
4\eta R^2\le|\xi|\le 14k\eta R^2,
$$
where for a single vector the upper bound improves to $14\eta R^2$. Since $m\ge R^2/2$ and $\pi<4$,
$$
\frac{2\pi|\xi|}{m}
\le
16\frac{|\xi|}{R^2}
\le
224k\eta.
$$
Using $|\cos(x+y)-\cos x|\le|y|$ in (4.2), we obtain, uniformly for all these vectors, including $\xi_1$,
$$
\frac{\widehat\Phi_R(\xi)}{\mathcal C_R(\xi)\,A}
=
\cos\left(\frac\pi4(|\xi|-1)\right)
+
\mathcal E_R(\xi),
\qquad
|\mathcal E_R(\xi)|\le\frac1{2\cdot2^k},
\tag{4.3}
$$
for all sufficiently large $R$.

**(d) Linear progressions inside the resonant set.** For large $n$, let $j\ge3$ be the largest integer such that $F_j^{12}\le R$, and set
$$
S=F_j,\qquad
T=\left\lfloor\frac S8\right\rfloor,\qquad
\tau=\left\lfloor\frac T2\right\rfloor.
$$
Then $S\to\infty$, $S^{12}\le R$, and $\tau\asymp S$; explicitly, $\tau\ge S/64$ for $S\ge16$. Also
$$
F_j\alpha^j
=
\frac{1-(-\alpha^2)^j}{\sqrt5}
<
\frac{2}{\sqrt5}<1,
$$
so $T\alpha^j<1/8$.

Partition the positive integers $\ell$ into cycles indexed by integers $c\ge0$. Cycle $c$ consists of the $TS$ integers
$$
1+cTS,\ldots,(c+1)TS.
$$
It contains $S$ blocks, one for each residue $0\le a<S$,
$$
\ell_{c,a,t}=1+a+cTS+tS,
\qquad t=0,\ldots,T-1.
$$
Retain every cycle contained entirely in $[\eta R,(1+1/200)\eta R]$. At most two cycles are discarded at the two ends. The number $N_c$ of retained cycles satisfies
$$
N_c
\ge
\frac{\eta R}{200S^2}-2,
\qquad
N_c=O\left(\frac{\eta R}{S^2}\right),
$$
because $S^2/16\le TS\le S^2$ for $S\ge16$.

Along a block,
$$
(\ell_0+tF_j)\alpha
=
\ell_0\alpha
+
tF_{j-1}
+
t(-1)^{j-1}\alpha^j.
$$
The total variation of the last term is less than $1/8$, so the fractional part crosses an integer at most once. Consequently the block splits into at most two contiguous pieces on each of which
$$
\lfloor(\ell_0+tF_j)\alpha\rfloor
$$
increases by exactly $F_{j-1}$ when $t$ increases by one. Retain the first $\tau$ elements of a longest piece. On this retained progression,
$$
h_{\ell_0+(t+1)S}-h_{\ell_0+tS}
=
D,
\qquad
D=F_jF_{n+3}+F_{j-1}F_{n+2},
\qquad
4SR\le D\le7SR.
$$
Let $\mathcal X$ be the set of all $h_\ell$ belonging to retained progressions, and let
$$
\mathcal Q=\mathcal X\times\mathcal X\subseteq\mathcal R_n.
$$
Each retained cycle contributes $S\tau$ elements, so
$$
|\mathcal X|=N_cS\tau
\ge
\frac{\eta R}{25600}
$$
for large $R$. Thus $|\mathcal Q|\asymp_{\eta}R^2$, and $|\mathcal Q|$ is a fixed positive proportion of $|\mathcal R_n|$.

**(e) Averaging over the oscillatory factors.** Define
$$
c(\xi)=\cos\left(\frac\pi4(|\xi|-1)\right),
\qquad
P(\xi_2,\ldots,\xi_k)=\prod_{j=1}^k c(\xi_j)^2.
$$
Expand
$$
c(\xi)^2
=
\frac12
+
\frac14\exp\left(i\frac\pi2(|\xi|-1)\right)
+
\frac14\exp\left(-i\frac\pi2(|\xi|-1)\right).
$$
The product expands into a constant term $2^{-k}$ and finitely many terms indexed by $\varepsilon=(\varepsilon_1,\ldots,\varepsilon_k)\in\{-1,0,1\}^k\setminus\{0\}$, each a constant multiple of
$$
\exp\left(
2\pi i\cdot\frac14
\sum_{j=1}^k\varepsilon_j|\xi_j|
\right).
$$
We show that the average of every such nonconstant term over $(\xi_2,\ldots,\xi_k)\in\mathcal Q^{k-1}$ tends to zero.

Fix a nonconstant $\varepsilon$. Choose $q\in\{2,\ldots,k\}$ with $\varepsilon_q\ne0$ if one exists, and choose $q=2$ otherwise. Fix $\xi_j\in\mathcal Q$ for all $j\in\{2,\ldots,k\}\setminus\{q\}$, and fix the second coordinate $Y$ of $\xi_q$. Let the first coordinate of $\xi_q$ run through a retained progression:
$$
\xi_q(t)=(X+tD,\ Y),\qquad 0\le t<\tau.
$$
Let $V=\sum_{j\ge2,\,j\ne q}\xi_j$. There are $k-2\ge1$ summands in $V$. Up to an additive constant independent of $t$, the phase in cycles is
$$
f(t)
=
\frac14
\left[
\varepsilon_q\,|\xi_q(t)|
+
\varepsilon_1\,|V+\xi_q(t)|
\right].
$$
For a vector $(x+tD,y)$, writing $r(t)=\sqrt{(x+tD)^2+y^2}$,
$$
r''(t)=D^2K(x+tD,y),
\qquad
K(x,y)=\frac{y^2}{(x^2+y^2)^{3/2}},
$$
$$
|r'''(t)|\le\frac{3D^3}{r(t)^2},
\qquad
\partial_xK(x,y)=-\frac{3xy^2}{(x^2+y^2)^{5/2}}.
$$
Set
$$
K_0=\frac1{2\sqrt2\,U},
\qquad
K_0'=\frac{3}{4\sqrt2\,U^2}.
$$
If both coordinates of $(x,y)$ lie in $[99U/100,101U/100]$, then
$$
\frac9{10}K_0\le K(x,y)\le\frac{11}{10}K_0,
\qquad
\frac9{10}K_0'\le-\partial_xK(x,y)\le\frac{11}{10}K_0'.
$$
Indeed,
$$
\frac{(101/100)^2}{(99/100)^3}<\frac{11}{10},
\quad
\frac{(99/100)^2}{(101/100)^3}>\frac9{10},
\quad
\frac{(101/100)^3}{(99/100)^5}<\frac{11}{10},
\quad
\frac{(99/100)^3}{(101/100)^5}>\frac9{10}.
$$
The coordinates of $V+\xi_q$ lie in $(k-1)[99U/100,101U/100]$. Since
$$
K(cx,cy)=c^{-1}K(x,y),
\qquad
\partial_xK(cx,cy)=c^{-2}\partial_xK(x,y),
$$
the corresponding bounds for $V+\xi_q$ are divided by $k-1$ and $(k-1)^2$, respectively.
Write
$$
C(X,Y)=\varepsilon_qK(X,Y)+\varepsilon_1K\bigl((X,Y)+V\bigr).
$$
Using $k-1\ge2$, in all cases $\varepsilon_q\ne0$ or $\varepsilon_q=0$ (when necessarily $\varepsilon_1\ne0$),
$$
|C(X,Y)|
\ge
\min\left(
\frac9{10}-\frac{11}{20},\ 
\frac9{10(k-1)}
\right)K_0
\ge
\frac{7}{20(k-1)}K_0
>0.
$$
Likewise $\partial_xC$ has a constant sign throughout the region and
$$
\frac{c_k}{U^2}
\le
|\partial_xC(X,Y)|
\le
\frac{C'}{U^2},
\qquad c_k>0,
$$
because the coefficient of the difference in the case $\varepsilon_q\ne0$ is at least
$$
\frac9{10}-\frac{11}{10(k-1)^2}
\ge
\frac9{10}-\frac{11}{40}>0.
$$
These estimates remain valid at every point of the progression.

Taylor expansion gives
$$
f(t)=f(0)+f'(0)t+Bt^2+E(t),
\qquad
B=\frac{D^2}{8}C(X,Y),
$$
where
$$
|E(t)|
\le
\frac{\tau^3}{6}\sup|f'''|
\le
C_{\eta}\,
\frac{S^6}{R}
\le
C_{\eta}R^{-1/2}.
$$
Thus replacing $e(f(t))$ by $e(f(0)+f'(0)t+Bt^2)$ changes the sum over the progression by $o(\tau)$, uniformly.

**(f) Quadratic exponential sums.** Let
$$
z_t=e(Bt^2+at),\qquad a=f'(0),\qquad
Z=\sum_{t=0}^{\tau-1}z_t,
$$
and set $z_t=0$ outside $0\le t<\tau$. Then
$$
\tau Z=\sum_{u\in\mathbb Z}\sum_{a=0}^{\tau-1}z_{u+a},
$$
with fewer than $2\tau$ values of $u$ contributing. Cauchy–Schwarz and expansion give
$$
|Z|^2
\le
\frac{2}{\tau}
\sum_{|h|<\tau}
(\tau-|h|)
\left|
\sum_t z_{t+h}\overline{z_t}
\right|.
$$
Here
$$
z_{t+h}\overline{z_t}
=
e(2Bht+Bh^2+ah).
$$
For any real $\theta$,
$$
\left|\sum_{t=0}^{L-1}e(\theta t)\right|
\le
\min\left(L,\frac1{2\|\theta\|}\right),
$$
since $|1-e(\theta)|=2|\sin(\pi\theta)|\ge4\|\theta\|$. The term $h=0$ is at most $\tau$. Therefore
$$
\frac{|Z|^2}{\tau^2}
\le
\frac2\tau+
\frac2\tau
\sum_{0<|h|<\tau}g_h(B),
\qquad
g_h(B)=
\min\left(1,\frac1{\tau\|2hB\|}\right).
\tag{4.4}
$$

It remains to average $g_h(B)$ over the retained progressions, with $Y$ and all other vectors fixed. Treat $B=B(X,Y)$ as a function of real $X$. For each retained cycle $c$, use the auxiliary starting frequency
$$
X_c^*=h_{\ell_c^*},
\qquad
\ell_c^*=1+cTS.
$$
For integers $\ell'>\ell$,
$$
4R(\ell'-\ell)
\le
h_{\ell'}-h_\ell
\le
7R(\ell'-\ell),
$$
because
$$
0\le\lfloor\ell'\alpha\rfloor-\lfloor\ell\alpha\rfloor\le\ell'-\ell.
$$
Every retained progression in cycle $c$ starts fewer than $TS$ indices after $\ell_c^*$, and consecutive auxiliary starts differ by $TS$. As $B$ is monotone in $X$,
$$
c_{k,\eta}\frac{S^4}{R}
\le
\left|B(X_{c+1}^*,Y)-B(X_c^*,Y)\right|
\le
C_{k,\eta}\frac{S^4}{R},
$$
and the value of $B$ for every progression in cycle $c$ differs from $B(X_c^*,Y)$ by at most $C_{k,\eta}S^4/R$. These bounds follow from $D\asymp SR$, $T\asymp S$, $U\asymp_\eta R^2$, and the bounds on $\partial_xC$. The lower and upper constants here are uniform for all fixed choices of the other parameters. Over the whole range of $X$, which has length at most $O(\eta R^2)$, the range of $B$ has length $O_{k,\eta}(S^2)$.

Fix $0<|h|<\tau$ and $\delta>0$. Consider
$$
\theta(X)=2hB(X,Y).
$$
Its range has length $L_\theta=O_{k,\eta}(|h|S^2)$. Associate to each retained cycle, except the last one, the interval of $\theta$-values between its auxiliary point and that of the next cycle. These intervals have disjoint interiors and length at least
$$
c'_{k,\eta}\,|h|\frac{S^4}{R}.
$$
If some progression in the cycle satisfies $\|2hB\|<\delta$, the entire associated interval is contained in
$$
\{\theta:\ \|\theta\|<\delta'\},
\qquad
\delta'
=
\delta+C''_{k,\eta}|h|\frac{S^4}{R}.
$$
If $\delta'<1$, the total length of this set within an interval of length $L_\theta$ is at most $2\delta'(L_\theta+4)$: at most $L_\theta+4$ integers lie within distance less than $1$ of an interval of length $L_\theta$. Hence the number of such cycles is at most
$$
1+
C'''_{k,\eta}\frac{R}{S^2}\delta',
$$
where $|h|\ge1$ was used. Dividing by $N_c\ge c\eta R/S^2$ gives a fraction at most
$$
C_{k,\eta}^{(4)}
\left(\frac{S^2}{R}+\delta'\right).
$$
If $\delta'\ge1$, the same bound holds after increasing the constant to at least $1$. Every retained cycle contains exactly $S$ progressions, so this is also the fraction of progressions.

Use
$$
g_h(B)=\int_0^1\mathbf 1\{g_h(B)>t\}\,dt.
$$
If $g_h(B)>t>0$, then $\|2hB\|<1/(\tau t)$. Integrate the preceding estimate with $\delta=1/(\tau t)$, bounding the fraction by $1$ on $0<t<\tau^{-1/2}$. Since $|h|<\tau\le S$ and $S^{12}\le R$,
$$
\operatorname{Avg}_{\rm progressions}g_h(B)
\le
\tau^{-1/2}
+
C_{k,\eta}^{(5)}
\left(
\frac{S^5}{R}
+
\frac{\log\tau}{2\tau}
\right)
\longrightarrow0,
$$
uniformly in $h$ and in the fixed other parameters. Averaging (4.4), then applying Cauchy–Schwarz to pass from the average of $|Z|^2/\tau^2$ to the average of $|Z|/\tau$, shows that each nonconstant term has average tending to zero. The chosen progressions and the fixed other coordinates partition all of $\mathcal Q^{k-1}$.

Therefore
$$
\operatorname{Avg}_{\mathcal Q^{k-1}}P
\longrightarrow 2^{-k}.
$$
Let $\mathcal G_n$ be the set of tuples in $\mathcal Q^{k-1}$ for which $P\ge2^{-2k}$. Since $0\le P\le1$, for large $R$
$$
\frac{|\mathcal G_n|}{|\mathcal Q|^{k-1}}
\ge
2^{-k-1}-2^{-2k}
\ge
2^{-k-2}.
$$
As $|\mathcal Q|/|\mathcal R_n|$ is bounded below by a positive constant depending only on $k$ and $\phi$, this proves the asserted positive proportion. For every tuple in $\mathcal G_n$ and every $j=1,\ldots,k$,
$$
|c(\xi_j)|
\ge
\prod_{j'=1}^k|c(\xi_{j'})|
=
\sqrt P
\ge
2^{-k},
$$
because each factor $|c|\le1$. Equation (4.3) then gives
$$
|\widehat\Phi_R(\xi_j)|
\ge
\frac{|A|}{2^{k+1}}\,\mathcal C_R(\xi_j)
\ge
cR^{-3},
$$
including for $\xi_1$. The matching upper bound also follows from (4.3).

Distinct tuples in $\mathcal G_n$ determine distinct full tuples $(\xi_1,\ldots,\xi_k)$. Summing over $\mathcal G_n$,
$$
\sum_{\rm good}
\prod_{j=1}^k
\left|\widehat\Phi_R(\xi_j)D_R^{(j)}(\alpha\xi_j)\right|
\ge
c'\,R^{2(k-1)}\,R^{-3k}\,R^{2k}
=
c'\,R^{k-2}.
$$
This completes the proof. $\square$

**Remark (angular dependence).** The radial hypothesis in part 2 cannot be omitted. Suppose $\phi(\theta,h)$ is smooth and supported where $\theta\in[\pi/2+\delta,\pi-\delta]$ for some $\delta\in(0,\pi/4)$. For every $\xi\in\mathcal R_n$, write $\xi=|\xi|(\cos\beta,\sin\beta)$ with $\beta\in(0,\pi/2)$. Then
$$
\frac{d}{d\theta}\left(\xi\cdot n_\theta\right)
=
|\xi|\sin(\beta-\theta),
\qquad
\theta-\beta\in[\delta,\pi-\delta],
$$
so
$$
\left|\sin(\beta-\theta)\right|\ge\sin\delta.
$$
The same lower bound holds for $\xi_1=-(\xi_2+\cdots+\xi_k)$, whose direction differs by $\pi$. Repeated integration by parts in $\theta$, with radius in $[1/16,3/16]$, yields
$$
|\widehat\Phi_j(\xi)|
\le
C_N\,|\xi|^{-N}
\quad\text{for every integer }N\ge1,
$$
uniformly on these frequencies. Thus the lower bound of order $R^{-3}$ fails for such angular tests.

---

## 7. Verification Summary and Open Gap

Selected algebraic identities and finite instances of the estimates in Theorems 1–4 are checked by \`verify_certificate.py\` (3,821 main checks, including 347 added in Revision 2, and 18/18 adversarial negative controls rejected; zero floats, fail-closed exit code \`2\` under \`-O\`). The finite checks do not replace the analytic proof of Theorem 4. What remains open to resolve PC-91253 is proving the weighted $(k-1)$-point Poisson correlation of $\Theta_R$ at scale $1/M$ for all $k \ge 3$ (or an alternative direct argument for $\lim_{R \to \infty} M p_R = C_*$) that captures phase cancellation across the Fibonacci resonant dual lattice $\mathcal{R}_n$.
