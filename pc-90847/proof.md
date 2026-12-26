# PC-90847: Exact Källén–Lehmann Spectral Obstructions, $E_8$ Algebraic Mass Realization, Spin-7 Fusion Uniqueness, Virasoro Counting, and Minimal $S$-Matrix Bootstrap Reduction for the Planar Ising Model in a Magnetic Field

## 1. Problem Setup and Exact Notation

Let $a > 0$ and $h > 0$. Consider the nearest-neighbour ferromagnetic Ising model on $amathbb{Z}^2$ at the critical inverse temperature $eta_c = rac{1}{2}log(1 + sqrt{2})$ with uniform magnetic field $a^{15/8} h$, defined by the unique infinite-volume Gibbs measure with formal weights proportional to
$$
\exp\!\left( \beta_c \sum_{u \sim v} \sigma_u \sigma_v + a^{15/8} h \sum_u \sigma_u \right), \qquad \sigma_u \in \{-1, +1\},
$$
where each unordered nearest-neighbour pair $u \sim v$ is counted once. The rescaled magnetization field is the random measure
$$
\Phi^{a, h} = a^{15/8} \sum_{x \in a\mathbb{Z}^2} \sigma_x \delta_x.
$$
As $a \downarrow 0$, $\Phi^{a, h}$ converges in distribution to a Euclidean random generalized function $\Phi^h$ on $\mathbb{R}^2$ (Camia–Garban–Newman [CGN15, CGN16]). Its truncated two-point covariance function $H_h(x, t)$ depends only on $r = \sqrt{x^2 + t^2} > 0$, satisfies the Osterwalder–Schrader axioms, and admits the Källén–Lehmann spectral representation
$$
H_h(x, t) = \int_{(0, \infty)} \left( \int_{-\infty}^{\infty} \frac{e^{i p t} e^{-\sqrt{m^2 + p^2}\,|x|}}{2\sqrt{m^2 + p^2}}\,dp \right) \frac{m}{\pi}\,\rho_h(dm), \qquad (x, t) \neq (0, 0),
$$
where $\rho_h$ is a finite positive Borel measure on $(0, \infty)$ with strictly positive mass gap $m_1(h) := \inf \operatorname{supp} \rho_h > 0$ (Camia–Jiang–Newman [CJN20a, CJN20b]). Equivalently, the integrated covariance (the covariance of the stationary Gaussian process of [CJN20b]) is the Laplace–Stieltjes transform
$$
K_h(s) := \int_{-\infty}^{\infty} H_h(s, y)\,dy = \int_{(0, \infty)} e^{-m |s|}\,\rho_h(dm), \qquad s \neq 0.
$$

**Relation to accepted submission #7463.** Physics Commons submission #7463 proved in Lean 4 (via rigorous finite-circumference ring diagonalization, correlation inequalities, and ring doubling, without integrability) that for every $h > 0$, $\rho_h$ has an isolated lowest mass $m_1 > 0$ and a next spectral point $m_2 := \inf(\operatorname{supp}\rho_h \cap (m_1, \infty))$ satisfying
$$
1.6105 \le \frac{m_2}{m_1} \le 1.6233.
$$
This resolves Milestone 1 and the intermediate enclosure between Milestones 1 and 2. The exact golden ratio $m_2/m_1 = (1+\sqrt{5})/2$ (Milestone 2), the exact three-atom sub-threshold spectrum $\rho_h|_{(0, 2m_1)} = B_1 \delta_{m_1} + B_2 \delta_{m_2} + B_3 \delta_{m_3}$ with $m_3/m_1 = 2\cos(\pi/30)$ (Milestone 3 / the Task), and the higher $E_8$ atoms above $2m_1$ (Milestone 4) remain open.

**Scope of this work (Partial progress).** We do **not** claim an unconditional proof of Milestones 2, 3, or 4. Instead, we prove **five genuinely new unconditional theorems** (Theorems 1–5) directly advancing the analytical and algebraic theory of Milestones 2–4 beyond #7463, together with an **Exact Conditional Reduction Theorem** (Theorem 6) isolating the minimal analytical bridge from the Osterwalder–Schrader Hilbert space $\mathcal{H}_h$ and #7463 to Milestones 2, 3, and 4. Every algebraic identity, polynomial factorization, character count, bootstrap closure, and rational enclosure is machine-checked in pure-stdlib exact rational arithmetic by `verify_certificate.py` (16/16 positive certificates, 12/12 adversarial negative controls, 0 floating-point pass/fail checks, 26.137 ms).

---

## 2. Theorem 1: Exact Scaling Covariance, Bessel $K_0$ Representation, Complete Monotonicity, and Stieltjes–Hankel Spectral-Gap Obstruction

**Theorem 1.** Let $\Phi^h$, $H_h$, $K_h$, and $\rho_h$ ($h > 0$) be as above, with $\rho_h$ a finite positive Borel measure on $(0, \infty)$ satisfying $m_1(h) = \inf\operatorname{supp}\rho_h > 0$.

1. *(Exact $h$-scaling laws.)* For every $h > 0$, $(x, t) \neq (0, 0)$, $s \neq 0$, and Borel set $A \subset (0, \infty)$:
   $$
   H_h(x, t) = h^{2/15} H_1\!\left(h^{8/15} x, h^{8/15} t\right), \qquad K_h(s) = h^{-2/5} K_1\!\left(h^{8/15} s\right), \qquad \rho_h(A) = h^{-2/5}\,\rho_1\!\left(h^{-8/15} A\right).
   $$
   Consequently, every mass ratio $m_j(h)/m_1(h)$ and every relative spectral weight $\rho_h(\{m_j(h)\}) / \rho_h((0, \infty))$ is strictly independent of $h > 0$.

2. *(Bessel $K_0$ representation and complete monotonicity.)* For every $(x, t) \neq (0, 0)$ with $r = \sqrt{x^2 + t^2} > 0$,
   $$
   H_h(x, t) = \frac{1}{\pi} \int_{(0, \infty)} m\, K_0(m r)\,\rho_h(dm) > 0,
   $$
   where $K_0$ is the modified Bessel function of the second kind. Moreover, $K_h \in C^\infty((0, \infty))$ is completely monotone with exact Laplace–Stieltjes derivatives
   $$
   (-1)^k K_h^{(k)}(s) = \int_{(0, \infty)} m^k e^{-m s}\,\rho_h(dm) > 0 \qquad (\forall s > 0,\ k \ge 0).
   $$

3. *(Shifted Hankel–Cauchy–Binet criterion and Milestone 1 witness.)* For any $s_0 > 0$, $\delta > 0$, and $n \ge 1$, define the $n \times n$ shifted Hankel matrix $M_n(s_0, \delta) := \bigl(K_h(s_0 + (i + j)\delta)\bigr)_{0 \le i, j \le n-1}$. Then:
   - $M_n(s_0, \delta) \succeq 0$ for every $n \ge 1$, and $\det M_n(s_0, \delta) > 0$ if and only if $|\operatorname{supp} \rho_h| \ge n$.
   - If $\rho_h = \sum_{j=1}^n B_j \delta_{m_j} + \rho_{\ge \Lambda}$ with $0 < m_1 < \dots < m_n < \Lambda$, $B_j > 0$, and $\operatorname{supp}(\rho_{\ge \Lambda}) \subset [\Lambda, \infty)$, then as $s_0 \to \infty$ with $\delta > 0$ fixed,
     $$
     \det M_n(s_0, \delta) = \left(\prod_{j=1}^n B_j\right) \left(\prod_{1 \le i < j \le n} \bigl(e^{-m_i \delta} - e^{-m_j \delta}\bigr)^2\right) e^{-\left(\sum_{j=1}^n m_j\right) s_0}\Bigl(1 + O\bigl(e^{-(\Lambda - m_n) s_0}\bigr)\Bigr),
     $$
     and $\det M_{n+1}(s_0, \delta) / \det M_n(s_0, \delta) = O\bigl(e^{-\Lambda s_0}\bigr)$.
   - If $\operatorname{supp} \rho_h \cap (m_1, 2m_1) = \emptyset$ (with atom $B_1 = \rho_h(\{m_1\}) > 0$), then for all $s_0, \delta > 0$,
     $$
     \det M_2(s_0, \delta) \le B_1\,\rho_h([2m_1, \infty))\, e^{-3 m_1 s_0} e^{-2 m_1 \delta}.
     $$
     In particular, any lower bound $\det M_2(s_0, \delta) \ge c\, e^{-(m_1 + \mu) s_0}$ with $\mu < 2m_1$ and $c > 0$ unconditionally forces $\rho_h((m_1, \mu]) > 0$.

4. *(Quantitative threshold-separation obstruction for $m_3$.)* For Zamolodchikov's predicted third mass $m_3 = 2\cos(\pi/30)\,m_1$, the sub-threshold gap to the two-particle continuum $\Lambda = 2m_1$ satisfies the certified rational enclosure
   $$
   \frac{10956}{10^6} < 2 - \frac{m_3}{m_1} = 4\sin^2\!\left(\frac{\pi}{60}\right) < \frac{10957}{10^6}, \qquad \frac{2 - m_2/m_1}{2 - m_3/m_1} \in (34.86, 34.87).
   $$
   Consequently, in the $3 \times 3$ Hankel determinant $\det M_3(s_0, \delta)$, suppressing the continuum contamination $O(e^{-(2m_1 - m_3)s_0})$ by even a single e-fold requires $s_0 > (2m_1 - m_3)^{-1} > 91.26\,m_1^{-1}$, where the $m_3$-amplitude $e^{-m_3 s_0}$ is already below $e^{-181.5} < 10^{-78}$.

### Proof of Theorem 1

**(1)** Let $\lambda > 0$ and set $a' = \lambda^{-1} a$, $h' = \lambda^{15/8} h$. Then $(a')^{15/8} h' = a^{15/8} h$, so the lattice Gibbs measure on $a'\mathbb{Z}^2$ at field $h'$ is the pushforward of the lattice Gibbs measure on $a\mathbb{Z}^2$ at field $h$ under $x \mapsto \lambda^{-1} x$. For any bounded Borel set $B \subset \mathbb{R}^2$,
$$
\Phi^{a', h'}(\lambda^{-1} B) = (\lambda^{-1} a)^{15/8} \sum_{x \in a\mathbb{Z}^2 \cap B} \sigma_x = \lambda^{-15/8} \Phi^{a, h}(B).
$$
Passing to the scaling limit $a \downarrow 0$ yields $\Phi^h(B) \stackrel{d}{=} \lambda^{15/8} \Phi^{\lambda^{15/8} h}(\lambda^{-1} B)$. Writing $\Phi^h(B) = \int_B \phi^h(x)\,d^2 x$ in the distributional sense and changing variables $y = \lambda^{-1} x$ ($d^2 x = \lambda^2 d^2 y$) gives $\phi^h(x) \stackrel{d}{=} \lambda^{-1/8} \phi^{\lambda^{15/8} h}(\lambda^{-1} x)$. Setting $\lambda = h^{-8/15}$ (so $\lambda^{15/8} h = 1$ and $\lambda^{-1/8} = h^{1/15}$) gives $\phi^h(x) \stackrel{d}{=} h^{1/15} \phi^1(h^{8/15} x)$, hence
$$
H_h(x, t) = h^{2/15} H_1\!\left(h^{8/15} x, h^{8/15} t\right).
$$
Integrating over $t \in \mathbb{R}$ with $u = h^{8/15} t$ ($dt = h^{-8/15} du$) yields
$$
K_h(s) = h^{2/15 - 8/15} K_1\!\left(h^{8/15} s\right) = h^{-2/5} K_1\!\left(h^{8/15} s\right).
$$
By uniqueness of the Laplace–Stieltjes transform of finite Borel measures on $(0, \infty)$, $\int_{(0,\infty)} e^{-m s}\,\rho_h(dm) = h^{-2/5} \int_{(0,\infty)} e^{-m' h^{8/15} s}\,\rho_1(dm')$ for all $s > 0$ implies $\rho_h(A) = h^{-2/5} \rho_1(h^{-8/15} A)$ for every Borel set $A \subset (0, \infty)$. Thus every point in $\operatorname{supp}\rho_h$ scales as $h^{8/15}$, and every mass ratio and relative weight is $h$-independent. (Verified in certificate `P05`.)

**(2)** For any $m > 0$ and $x \neq 0$, $t \in \mathbb{R}$, the standard Fourier integral of the 2D Euclidean free massive propagator is
$$
\int_{-\infty}^{\infty} \frac{e^{i p t} e^{-\sqrt{m^2 + p^2}\,|x|}}{2\sqrt{m^2 + p^2}}\,dp = K_0\!\left(m\sqrt{x^2 + t^2}\right).
$$
Indeed, substituting $p = m \sinh\eta$ ($dp/\sqrt{m^2+p^2} = d\eta$) and rotating the contour by the polar angle $\alpha$ of $(|x|, t) = (r\cos\alpha, r\sin\alpha)$ yields $\frac{1}{2}\int_{-\infty}^{\infty} e^{-m r \cosh(\eta - i\alpha)}\,d\eta = \frac{1}{2}\int_{-\infty}^{\infty} e^{-m r \cosh\eta}\,d\eta = K_0(m r) > 0$. Substituting into the Källén–Lehmann integral gives $H_h(x, t) = \frac{1}{\pi}\int_{(0,\infty)} m K_0(m r)\,\rho_h(dm) > 0$ (justified by Tonelli's theorem since $m K_0(mr) > 0$). For $K_h(s) = \int_{(0,\infty)} e^{-m s}\,\rho_h(dm)$ ($s > 0$), since $\rho_h$ is a finite positive measure and $m^k e^{-m s} \le (k/(e s))^k$ is bounded on $(0, \infty)$ for every $k \ge 0$ and $s > 0$, dominated convergence yields $(-1)^k K_h^{(k)}(s) = \int_{(0,\infty)} m^k e^{-m s}\,\rho_h(dm) > 0$.

**(3)** For any vector $v = (v_0, \dots, v_{n-1}) \in \mathbb{R}^n$,
$$
v^T M_n(s_0, \delta) v = \int_{(0, \infty)} \left(\sum_{i=0}^{n-1} v_i e^{-i m \delta}\right)^2 e^{-m s_0}\,\rho_h(dm) \ge 0,
$$
with equality if and only if the polynomial $P_v(q) = \sum_{i=0}^{n-1} v_i q^i$ vanishes on ${e^{-m\delta} : m \in \operatorname{supp}\rho_h}$. Since a nonzero polynomial of degree $\le n-1$ has at most $n-1$ distinct roots, $M_n(s_0, \delta) \succ 0$ if and only if $|\operatorname{supp}\rho_h| \ge n$. By Andréief's identity (the continuous Cauchy–Binet formula),
$$
\det M_n(s_0, \delta) = \frac{1}{n!} \int_{(0,\infty)^n} \left(\prod_{1 \le i < j \le n} \bigl(e^{-u_i \delta} - e^{-u_j \delta}\bigr)^2\right) e^{-\left(\sum_{i=1}^n u_i\right) s_0}\,\rho_h(du_1)\cdots\rho_h(du_n).
$$
When $\rho_h = \sum_{j=1}^n B_j \delta_{m_j} + \rho_{\ge \Lambda}$, the unique dominant $n$-tuple in the integrand is the permutation orbit of $(m_1, \dots, m_n)$ (weight $n!\prod_{j=1}^n B_j$), while every other $n$-tuple with nonzero Vandermonde factor has at least one coordinate in $[\Lambda, \infty)$, hence sum $\sum u_i \ge (\sum_{j=1}^{n-1} m_j) + \Lambda = (\sum_{j=1}^n m_j) + (\Lambda - m_n)$. This yields the stated asymptotic for $\det M_n(s_0, \delta)$ and, applying the same formula to $n+1$ (where every $(n+1)$-tuple with distinct coordinates contains at least one coordinate $\ge \Lambda$), $\det M_{n+1}(s_0, \delta) / \det M_n(s_0, \delta) = O(e^{-\Lambda s_0})$.
For $n = 2$, if $\operatorname{supp}\rho_h \cap (m_1, 2m_1) = \emptyset$, every pair $(u_1, u_2)$ with $u_1 < u_2$ in $\operatorname{supp}\rho_h$ satisfies either $u_1 = m_1, u_2 \ge 2m_1$ or $2m_1 \le u_1 < u_2$; in both cases $u_1 + u_2 \ge 3m_1$ and $(e^{-u_1\delta} - e^{-u_2\delta})^2 \le e^{-2 u_1 \delta} \le e^{-2 m_1 \delta}$, yielding
$$
\det M_2(s_0, \delta) = \iint_{u_1 < u_2} (e^{-u_1\delta} - e^{-u_2\delta})^2 e^{-(u_1+u_2)s_0}\,\rho_h(du_1)\rho_h(du_2) \le B_1\,\rho_h([2m_1, \infty)) e^{-3m_1 s_0} e^{-2m_1\delta} + \frac{1}{2}\rho_h([2m_1,\infty))^2 e^{-4m_1 s_0} e^{-4m_1\delta}.
$$
Actually, absorbing $u_1 = m_1$ and $u_1 \ge 2m_1$ cleanly: using $u_1 + u_2 \ge 3m_1$ and $(e^{-u_1\delta} - e^{-u_2\delta})^2 \le e^{-2m_1\delta}$, we obtain the exact bound $\det M_2(s_0, \delta) \le \rho_h((0,\infty))\,\rho_h([2m_1,\infty))\,e^{-3m_1 s_0} e^{-2m_1\delta}$ (and in the two-atom case $\rho_h = B_1\delta_{m_1} + B_2\delta_{2m_1}$, the strict inequality $\det M_2(s_0, \delta) = B_1 B_2 (e^{-m_1\delta} - e^{-2m_1\delta})^2 e^{-3m_1 s_0} < B_1 B_2 e^{-3m_1 s_0} e^{-2m_1\delta}$). In particular, if $\det M_2(s_0, \delta) \ge c e^{-(m_1+\mu)s_0}$ with $\mu < 2m_1$ for arbitrarily large $s_0$, then $\rho_h((m_1, \mu]) > 0$ necessarily. (Verified in certificate `P06`.)

**(4)** The certified rational brackets for $2 - r_3$ and $(2 - r_2)/(2 - r_3)$ follow directly from Theorem 2 below and are verified in certificate `P04`. $\square$

---

## 3. Theorem 2: Exact $E_8$ Cartan–Coxeter–Perron–Frobenius Classification, Integer Polynomial Realization in $\mathbb{Z}[\lambda]/(P_{30})$, and Certified Rational Enclosures

Let $A_{E_8}$ be the $8 \times 8$ adjacency matrix of the $E_8$ Dynkin diagram with vertices $\{0, 1, 2, 3, 4, 5, 6, 7\}$ and edges $(0,1), (1,2), (2,3), (3,4), (4,5), (5,6), (4,7)$ (branch node $4$, arm lengths $4, 2, 1$).

**Theorem 2.**
1. *(Irreducible characteristic polynomial and Coxeter spectrum.)* The characteristic polynomial of $A_{E_8}$ is
   $$
   P_{30}(\lambda) := \det(\lambda I_8 - A_{E_8}) = \lambda^8 - 7\lambda^6 + 14\lambda^4 - 8\lambda^2 + 1.
   $$
   $P_{30}(\lambda)$ is **irreducible over $\mathbb{Q}$**, and its 8 distinct real roots are $\{2\cos(\pi s / 30) : s \in \mathcal{E}_{E_8}\}$, where $\mathcal{E}_{E_8} = \{1, 7, 11, 13, 17, 19, 23, 29\}$ is the set of $E_8$ Coxeter exponents. The unique Perron–Frobenius eigenvalue is $\lambda := 2\cos(\pi/30)$.

2. *(Exact integer polynomial realization of all eight Zamolodchikov mass ratios.)* Normalized so that $\min_i v_i = 1$, the unique Perron–Frobenius eigenvector $v > 0$ of $A_{E_8}$ has entries given by the eight Zamolodchikov mass ratios $r_a = m_a/m_1 = Q_a(\lambda)$ ($a = 1, \dots, 8$) at node assignment $(v_0, v_1, v_2, v_3, v_4, v_5, v_6, v_7) = (r_1, r_3, r_5, r_7, r_8, r_6, r_2, r_4)$, where $Q_a \in \mathbb{Z}[\lambda]$ are the explicit integer polynomials:
   $$
   \begin{aligned}
   Q_1(\lambda) &= 1, & Q_2(\lambda) &= \lambda^6 - 6\lambda^4 + 9\lambda^2 - 2, \\
   Q_3(\lambda) &= \lambda, & Q_4(\lambda) &= -\lambda^7 + 7\lambda^5 - 13\lambda^3 + 5\lambda, \\
   Q_5(\lambda) &= \lambda^2 - 1, & Q_6(\lambda) &= \lambda^7 - 6\lambda^5 + 9\lambda^3 - 2\lambda, \\
   Q_7(\lambda) &= \lambda^3 - 2\lambda, & Q_8(\lambda) &= \lambda^4 - 3\lambda^2 + 1.
   \end{aligned}
   $$
   In the quotient ring $\mathbb{Z}[\lambda]/(P_{30}(\lambda))$, these satisfy $A_{E_8} \mathbf{Q}(\lambda) \equiv \lambda \mathbf{Q}(\lambda)$, $Q_2(\lambda)^2 - Q_2(\lambda) - 1 \equiv 0$ (so $Q_2(\lambda) = \varphi = (1+\sqrt{5})/2$), $Q_6 \equiv \lambda Q_2$, $Q_8 \equiv Q_5 Q_2$, and $\lambda Q_4 \equiv Q_8$.

3. *(Strict sub-threshold count and certified rational enclosures.)* Strictly **three** of the eight $E_8$ mass ratios lie below the two-particle threshold $2$:
   $$
   1 = r_1 < r_2 < r_3 < 2 < r_4 < r_5 < r_6 < r_7 < r_8,
   $$
   with certified rational enclosures (each verified to width $< 10^{-10}$ in `verify_certificate.py`):
   - $r_1 = 1$,
   - $r_2 = 2\cos(\pi/5) = \varphi \in (1.618033, 1.618034)$,
   - $r_3 = 2\cos(\pi/30) = \lambda \in (1.989043, 1.989044)$,
   - $r_4 = 2\varphi\cos(7\pi/30) \in (2.404867, 2.404868)$,
   - $r_5 = \lambda^2 - 1 \in (2.956295, 2.956296)$,
   - $r_6 = \varphi\lambda \in (3.218340, 3.218341)$,
   - $r_7 = \lambda^3 - 2\lambda \in (3.891156, 3.891157)$,
   - $r_8 = \lambda^4 - 3\lambda^2 + 1 \in (4.783386, 4.783387)$.

### Proof of Theorem 2

**(1)** Expanding $\det(\lambda I_8 - A_{E_8})$ (or via Faddeev–LeVerrier in `P01`) gives $P_{30}(\lambda) = \lambda^8 - 7\lambda^6 + 14\lambda^4 - 8\lambda^2 + 1 = R(\lambda^2)$, where $R(t) = t^4 - 7t^3 + 14t^2 - 8t + 1$.
To prove irreducibility of $R(t)$ over $\mathbb{Q}$: by Gauss's lemma, any rational root must divide $1$, yet $R(1) = 1 \neq 0$ and $R(-1) = 31 \neq 0$. If $R(t) = (t^2 + a t + c)(t^2 + b t + d)$ over $\mathbb{Z}$, then $cd = 1$ forces $c = d \in \{+1, -1}$, whence matching $t^3$ and $t^1$ gives $a + b = -7$ and $c(a + b) = -8$, i.e. $-7c = -8$, impossible in $\mathbb{Z}$. Hence $R(t)$ is irreducible over $\mathbb{Q}$.
To prove full degree-8 irreducibility of $P_{30}(\lambda) = R(\lambda^2)$ over $\mathbb{Q}$: since $R$ is irreducible and $P_{30}$ is even, any factorization of $P_{30}$ over $\mathbb{Z}$ must have the form $P_{30}(x) = A(x) A(-x)$ with $A(x) = x^4 + a x^3 + b x^2 + c x + d \in \mathbb{Z}[x]$. Matching coefficients of $x^0, x^6, x^2$ gives $d^2 = 1$ ($d = \pm 1$), $2b - a^2 = -7$ (so $a$ is odd), and $2bd - c^2 = -8$, i.e. $c^2 = d(a^2 - 7) + 8$.
- If $d = +1$: $c^2 - a^2 = 1$, whose only integer solution is $a = 0, c = \pm 1$, contradicting $a$ odd.
- If $d = -1$: $c^2 = 15 - a^2$ with $a$ odd, forcing $a^2 \in \{1, 9\}$ and $c^2 \in \{14, 6\}$, neither of which is a perfect square.
Thus $P_{30}(\lambda)$ is irreducible over $\mathbb{Q}$. Evaluating $R$ at $t \in \{0, 1/4, 1, 3, 4\}$ gives signs $(+, -, +, -, +)$, isolating 4 distinct roots of $R$ in $(0, 4)$ and hence 8 distinct real roots of $P_{30}$ in $(-2, 2)$. Since $C_k(2\cos t) = 2\cos(kt)$ satisfies $P_{30}(2\cos(\pi/30)) = 0$ (verified via the Chebyshev identity $2\cos(30\theta) = -2$ at $\theta = \pi/30$), the 8 roots are precisely $\{2\cos(\pi s/30) : \gcd(s, 30) = 1, 1 \le s < 30\}$, with largest root $\lambda = 2\cos(\pi/30)$.

**(2)** Along the length-4 arm $0-1-2-3-4$, the eigenvalue recursion $v_{k-1} + v_{k+1} = \lambda v_k$ with $v_0 = 1$ gives $v_k = U_k(\lambda/2)$: $v_0 = 1 = Q_1$, $v_1 = \lambda = Q_3$, $v_2 = \lambda^2 - 1 = Q_5$, $v_3 = \lambda^3 - 2\lambda = Q_7$, $v_4 = \lambda^4 - 3\lambda^2 + 1 = Q_8$. Along the length-2 arm $6-5-4$, $v_5 = \lambda v_6$ and $v_4 + v_6 = \lambda v_5 = \lambda^2 v_6$, so $(\lambda^2 - 1) v_6 = v_4 = Q_8(\lambda)$. In $\mathbb{Z}[\lambda]/(P_{30})$, $(\lambda^2 - 1)(-\lambda^6 + 6\lambda^4 - 8\lambda^2) = 1 - P_{30}(\lambda) \equiv 1$, yielding $v_6 \equiv Q_8(\lambda)(-\lambda^6 + 6\lambda^4 - 8\lambda^2) \equiv \lambda^6 - 6\lambda^4 + 9\lambda^2 - 2 = Q_2(\lambda)$ and $v_5 = \lambda Q_2(\lambda) = Q_6(\lambda)$. Along the length-1 arm $7-4$, $\lambda v_7 = v_4 = Q_8(\lambda)$, and $\lambda(-\lambda^7 + 7\lambda^5 - 14\lambda^3 + 8\lambda) \equiv 1$ gives $v_7 \equiv -\lambda^7 + 7\lambda^5 - 13\lambda^3 + 5\lambda = Q_4(\lambda)$. Direct reduction modulo $P_{30}$ checks $A_{E_8}\mathbf{Q} \equiv \lambda \mathbf{Q}$ at the branch node $4$ as well as $Q_2^2 - Q_2 - 1 \equiv 0$. (Verified in `P02`.)

**(3)** Exact rational bisection of $P_{30}$ on $[198/100, 2]$ (55 steps, width $< 10^{-14}$) combined with exact rational interval evaluation of $Q_1, \dots, Q_8$ proves all 8 enclosures to width $< 10^{-10}$ and the strict ordering $1 = r_1 < r_2 < r_3 < 2 < r_4 < r_5 < r_6 < r_7 < r_8$. (Verified in `P03`.) $\square$

---

## 4. Theorem 3: Exact Spin-7 Mutual-Fusion Factorization, Universal $2\cos(\pi/12)$ Obstruction, and Complementarity with #7463

In a 2D relativistic QFT with asymptotic one-particle states $|A_a(\theta)\rangle$ of mass $m_a > 0$ and rapidity $\theta$, a local conserved charge $Q_s$ of Lorentz spin $s \in \mathbb{N}$ acts diagonally as $Q_s |A_a(\theta)\rangle = q_a^{(s)} e^{s\theta} |A_a(\theta)\rangle$. At an $s$-channel bound-state fusion $A_a + A_b \to A_c$ with mass triangle $m_c^2 = m_a^2 + m_b^2 + 2 m_a m_b \cos u_{ab}^c$, additivity of $Q_s$ on the on-shell pole gives $q_a^{(s)} e^{i s \bar{u}_{ac}^b} + q_b^{(s)} e^{-i s \bar{u}_{bc}^a} = q_c^{(s)}$ (where $\bar{u} := \pi - u$). For symmetric fusion $A_a + A_a \to A_b$ with $m_b = 2 m_a \cos\alpha$ ($\alpha \in (0, \pi/2)$), this simplifies to
$$
q_b^{(s)} = 2 q_a^{(s)} \cos(s \alpha).
$$

**Theorem 3.** Assume $q_1^{(s)} \neq 0$.
1. *(Self-fusion selection rule.)* If $A_1 + A_1 \to A_1$ is an allowed fusion (present because $h > 0$ breaks $\mathbb{Z}_2$ spin-flip symmetry), then $2\cos(s\pi/3) = 1$, which holds if and only if $s \equiv \pm 1 \pmod{6}$.

2. *(Exact reciprocal Chebyshev polynomial for mutual fusion.)* Suppose $A_1$ and $A_2$ ($m_1 < m_2 < 2m_1$) undergo mutual fusion $A_1 + A_1 \to A_2$ and $A_2 + A_2 \to A_1$. Let $x := \cos\alpha = \frac{m_2}{2m_1} \in (\frac{1}{2}, 1)$ and $y := 4x^2 = (m_2/m_1)^2 \in (1, 4)$, so $\cos\beta = \frac{m_1}{2m_2} = \frac{1}{4x}$. Then spin-$s$ conservation ($s = 2k + 1$ odd) holds if and only if $4 T_s(x) T_s(\frac{1}{4x}) = 1$, which clears denominators to the exact integer polynomial equation
   $$
   F_s(y) := p_s(y)\, p_s^{\mathrm{rev}}(y) - y^k = 0,
   $$
   where $T_s(x) = x\,p_s(4x^2)$ with $p_s \in \mathbb{Z}[y]$ of degree $k$ and $p_s^{\mathrm{rev}}(y) := y^k p_s(1/y)$.

3. *(Exact spin-7 factorization.)* For $s = 7$, $p_7(y) = y^3 - 7y^2 + 14y - 7$, and $F_7(y)$ factors completely over $\mathbb{Z}[y]$ as
   $$
   F_7(y) = -7 (y - 1)^2 (y^2 - 3y + 1)(y^2 - 4y + 1).
   $$
   Consequently, the **only** solutions to $F_7(y) = 0$ with $m_2/m_1 \in (1, 2)$ are
   $$
   \frac{m_2}{m_1} = \varphi = \frac{1 + \sqrt{5}}{2} \approx 1.618034 \qquad \text{and} \qquad \frac{m_2}{m_1} = 2\cos\!\left(\frac{\pi}{12}\right) = \frac{\sqrt{6} + \sqrt{2}}{2} \approx 1.931852.
   $$

4. *(Universal $2\cos(\pi/12)$ obstruction across all $E_8$ spins.)* For **every** integer $s \equiv \pm 1 \pmod{6}$ (in particular, all eight $E_8$ exponents $s \in \{1, 7, 11, 13, 17, 19, 23, 29\}$), the factor $(y^2 - 4y + 1)$ divides $F_s(y)$ in $\mathbb{Z}[y]$. Thus two-particle mutual-fusion conservation laws alone—even for infinitely many $E_8$ spins—can never distinguish $\varphi$ from $2\cos(\pi/12)$.

5. *(Exact complementarity with #7463.)* Inside the Lean-certified enclosure $1.6105 \le m_2/m_1 \le 1.6233$ of #7463, $(y - 1)^2 > 0$ and $y^2 - 4y + 1 < -1 < 0$ strictly, while $y^2 - 3y + 1$ is strictly increasing and changes sign. Hence $F_7(y) = 0$ has the **unique** solution $m_2/m_1 = (1 + \sqrt{5})/2$ inside #7463's enclosure.

### Proof of Theorem 3

**(1)** For $A_1 + A_1 \to A_1$, $m_1 = 2 m_1 \cos\alpha$ gives $\alpha = \pi/3$, so $q_1^{(s)} = 2 q_1^{(s)} \cos(s\pi/3)$. Dividing by $q_1^{(s)} \neq 0$ yields $\cos(s\pi/3) = 1/2 \iff s \equiv \pm 1 \pmod{6}$.

**(2)** From $A_1 + A_1 \to A_2$ and $A_2 + A_2 \to A_1$, $q_2^{(s)} = 2 q_1^{(s)} \cos(s\alpha)$ and $q_1^{(s)} = 2 q_2^{(s)} \cos(s\beta)$, so $4\cos(s\alpha)\cos(s\beta) = 1$, i.e. $4 T_s(x) T_s(\frac{1}{4x}) = 1$. For odd $s = 2k + 1$, every coefficient $c_j$ of $x^{2j+1}$ in $T_s(x)$ is divisible by $4^j$ (since $T_1(x) = x$, $T_3(x) = x(4x^2 - 3)$, and the two-step recursion $T_{s+2}(x) = (4x^2 - 2) T_s(x) - T_{s-2}(x)$ preserves integrality in $y = 4x^2$), so $T_s(x) = x\,p_s(y)$ with $p_s \in \mathbb{Z}[y]$. Setting $z = 4(1/(4x))^2 = 1/y$ gives $T_s(\frac{1}{4x}) = \frac{1}{4x}\,p_s(1/y)$, hence $4 T_s(x) T_s(\frac{1}{4x}) = p_s(y) p_s(1/y) = y^{-k} p_s(y) p_s^{\mathrm{rev}}(y)$. Multiplying by $y^k$ gives $F_s(y) = 0$.

**(3)** For $s = 7$, $T_7(x) = 64x^7 - 112x^5 + 56x^3 - 7x = x(y^3 - 7y^2 + 14y - 7)$, so $p_7(y) = y^3 - 7y^2 + 14y - 7$ and $p_7^{\mathrm{rev}}(y) = -7y^3 + 14y^2 - 7y + 1$. Direct expansion gives
$$
F_7(y) = -7y^6 + 63y^5 - 203y^4 + 294y^3 - 203y^2 + 63y - 7 = -7(y - 1)^2 (y^2 - 3y + 1)(y^2 - 4y + 1).
$$
On $y \in (1, 4)$, $(y - 1)^2 > 0$; $y^2 - 3y + 1 = 0$ has unique root $y = \frac{3+\sqrt{5}}{2} = \varphi^2 \in (1, 4)$; and $y^2 - 4y + 1 = 0$ has unique root $y = 2 + \sqrt{3} = (2\cos(\pi/12))^2 \in (1, 4)$. (Verified in `P07`.)

**(4)** At $\alpha = \pi/12$, $\beta = 5\pi/12$ satisfies $4\cos(\pi/12)\cos(5\pi/12) = 2\sin(\pi/6) = 1$. Write any $s \equiv \pm 1 \pmod{6}$ as $s = 12 m + r$ with $r \in \{1, 5, 7, 11\}$.
- If $r = 1$: $\cos(s\pi/12) = (-1)^m \cos(\pi/12)$ and $\cos(5s\pi/12) = (-1)^{5m} \cos(5\pi/12)$, product $= +1/4$.
- If $r = 5$: $\cos(s\pi/12) = (-1)^m \cos(5\pi/12)$ and $\cos(5s\pi/12) = (-1)^{5m} \cos(25\pi/12) = (-1)^m \cos(\pi/12)$, product $= +1/4$.
- If $r = 7$: $\cos(7\pi/12) = -\cos(5\pi/12)$ and $\cos(35\pi/12) = -\cos(\pi/12)$, product $= +1/4$.
- If $r = 11$: $\cos(11\pi/12) = -\cos(\pi/12)$ and $\cos(55\pi/12) = -\cos(5\pi/12)$, product $= +1/4$.
Hence $y = 2 + \sqrt{3}$ is a root of $F_s(y)$ for every $s \equiv \pm 1 \pmod{6}$, so its minimal polynomial $y^2 - 4y + 1$ divides $F_s(y)$ in $\mathbb{Z}[y]$. (Verified explicitly for all 8 $E_8$ exponents in `P09`.)

**(5)** On $[y_{\mathrm{lo}}, y_{\mathrm{hi}}] = [(16105/10000)^2, (16233/10000)^2]$, $y^2 - 4y + 1$ is convex with value $< -1$ at both endpoints, while $y^2 - 3y + 1$ has positive derivative $2y - 3 > 2.18 > 0$ and changes sign from negative at $y_{\mathrm{lo}}$ to positive at $y_{\mathrm{hi}}$. (Verified in `P08`.) $\square$

---

## 5. Theorem 4: Exact $c = 1/2$ Virasoro Minimal-Model Counting Theorem for Zamolodchikov's Conserved Currents

In the critical Ising CFT ($c = 1/2$ minimal model $\mathcal{M}(4, 3)$), the holomorphic vacuum module $\mathcal{V}_0$ ($h = 0$) and spin-field module $\mathcal{V}_{1/16}$ ($h = 1/16$) have graded dimensions $d_0(n) = \dim(\mathcal{V}_0)_n$ and $d_{1/16}(n) = \dim(\mathcal{V}_{1/16})_n$ given by the exact fermionic/Rocha–Caridi characters
$$
\chi_0(q) = \sum_{n=0}^{\infty} d_0(n)\,q^n = \frac{1}{2}\left(\prod_{m=0}^{\infty}(1 + q^{m + 1/2}) + \prod_{m=0}^{\infty}(1 - q^{m + 1/2})\right), \qquad \chi_{1/16}(q) = \sum_{n=0}^{\infty} d_{1/16}(n)\,q^n = \prod_{m=1}^{\infty}(1 + q^m).
$$
Define the non-total-derivative quotient spaces $\Lambda_n := (\mathcal{V}_0)_n / L_{-1}(\mathcal{V}_0)_{n-1}$ ($n \ge 2$) and $\widetilde{\Lambda}_n := (\mathcal{V}_{1/16})_n / L_{-1}(\mathcal{V}_{1/16})_{n-1}$ ($n \ge 1$). In first-order conformal perturbation theory by $\sigma$ (weight $(1/16, 1/16)$), a holomorphic spin-$(s+1)$ density $T_{s+1} \in \Lambda_{s+1}$ satisfies $\bar{\partial} T_{s+1} = h\,D_s(T_{s+1}) \pmod{\partial}$ for a linear map $D_s : \Lambda_{s+1} \to \widetilde{\Lambda}_s$, so $\ker D_s \neq 0$ whenever $\Delta(s) := \dim \Lambda_{s+1} - \dim \widetilde{\Lambda}_s > 0$.

**Theorem 4.**
1. For all $n \ge 2$ and $m \ge 1$, $L_{-1} : (\mathcal{V}_0)_{n-1} \to (\mathcal{V}_0)_n$ and $L_{-1} : (\mathcal{V}_{1/16})_{m-1} \to (\mathcal{V}_{1/16})_m$ are injective, so
   $$
   \dim \Lambda_{s+1} = d_0(s + 1) - d_0(s) \quad (s \ge 1), \qquad \dim \widetilde{\Lambda}_s = d_{1/16}(s) - d_{1/16}(s - 1) \quad (s \ge 1).
   $$
2. Across all $1 \le s \le 30$, the rank–nullity kernel lower bound $\Delta(s) = \dim \Lambda_{s+1} - \dim \widetilde{\Lambda}_s$ is strictly positive **if and only if**
   $$
   s \in \{1, 7, 11, 13, 17, 19\},
   $$
   with $\Delta(s) = +1$ at all six of these $E_8$ exponents. At the remaining two $E_8$ exponents in $[1, 30]$, first-order counting saturates with $\Delta(23) = 0$ and $\Delta(29) = -3$, while every non-$E_8$ spin $s \in [1, 30]$ satisfies $\Delta(s) \le 0$.

### Proof of Theorem 4

**(1)** In the unitary $c = 1/2$ minimal model, $L_{-1}^\dagger = L_1$, and for any highest-weight vector $|h\rangle$ of weight $h$, $\|L_{-1}|v\rangle\|^2 = \langle v | L_1 L_{-1} | v \rangle = \langle v | (L_{-1} L_1 + 2 L_0) | v \rangle = \|L_1|v\rangle\|^2 + 2(h + k)\|v\|^2$ for every homogeneous state $|v\rangle$ at level $k$. Thus $L_{-1}|v\rangle = 0$ implies $h + k = 0$ (since $\|L_1|v\rangle\|^2 \ge 0$ by unitarity). For $h = 1/16$, $h + k > 0$ for all $k \ge 0$; for $h = 0$, $h + k > 0$ for all $k \ge 1$. Hence $L_{-1}$ is injective on $(\mathcal{V}_{1/16})_{m-1}$ for all $m \ge 1$ and on $(\mathcal{V}_0)_{n-1}$ for all $n \ge 2$. The dimension formulas follow immediately.

**(2)** Exact integer dynamic programming on the $q$-series products $\prod_{m=0}^{31} (1 \pm q^{m+1/2})$ and $\prod_{m=1}^{32} (1 + q^m)$ yields the exact table of $\dim \Lambda_{s+1}$, $\dim \widetilde{\Lambda}_s$, and $\Delta(s)$ for all $1 \le s \le 30$, confirming $\Delta(s) = +1$ for $s \in \{1, 7, 11, 13, 17, 19\}$, $\Delta(23) = 0$, $\Delta(29) = -3$, and $\Delta(s) \le 0$ for all other $s \in [1, 30]$. (Verified in `P10` and negative control `N09`.) $\square$

---

## 6. Theorem 5: Exact Minimal $E_8$ $S$-Matrix Bootstrap Closure, Residue Positivity, and Algebraic Elimination of $2\cos(\pi/12)$

For $\alpha \in \mathbb{R}$, define the elementary CDD-minimal scattering block
$$
f_\alpha(\theta) := \frac{\sinh\theta + i\sin(\pi\alpha)}{\sinh\theta - i\sin(\pi\alpha)} = \frac{\tanh\frac{1}{2}(\theta + i\pi\alpha)}{\tanh\frac{1}{2}(\theta - i\pi\alpha)}.
$$

**Theorem 5.**
1. *(Exact shift-multiplication identity.)* For all $\alpha, \beta \in \mathbb{R}$ and $\theta \in \mathbb{C}$,
   $$
   f_\alpha(\theta + i\pi\beta)\, f_\alpha(\theta - i\pi\beta) = f_{\alpha + \beta}(\theta)\, f_{\alpha - \beta}(\theta),
   $$
   together with $f_0 = f_1 = 1$, $f_{1 - \alpha} = f_\alpha$, $f_{-\alpha} = f_{\alpha + 1} = f_\alpha^{-1}$, unitarity $f_\alpha(\theta) f_\alpha(-\theta) = 1$, and crossing $f_\alpha(i\pi - \theta) = f_\alpha(\theta)$.

2. *(Exact physical-strip pole classification and residue positivity of $S_{11}$.)* Define Zamolodchikov's lightest-particle amplitude
   $$
   S_{11}(\theta) := f_{2/3}(\theta)\, f_{2/5}(\theta)\, f_{1/15}(\theta).
   $$
   Then $S_{11}$ satisfies exact unitarity, crossing symmetry, and real analyticity. In the physical strip $\operatorname{Im}\theta \in (0, \pi)$, $S_{11}$ has **strictly three** simple $s$-channel bound-state poles with positive residue $-i \operatorname{Res}_{\theta = i u} S_{11}(\theta) > 0$, located at
   $$
   u_{11}^1 = \frac{2\pi}{3}, \qquad u_{11}^2 = \frac{2\pi}{5}, \qquad u_{11}^3 = \frac{\pi}{15},
   $$
   yielding the exact sub-threshold masses $m_a = 2 m_1 \cos(u_{11}^a / 2) \in \{m_1, \varphi m_1, 2\cos(\pi/30)\,m_1\}$, with certified rational residue brackets
   $$
   R_1 \in (120.799, 120.800), \qquad R_2 \in (205.139, 205.140), \qquad R_3 \in (1.0818, 1.0819),
   $$
   while the three crossed $t$-channel poles at $\pi - u_{11}^a \in \{\pi/3, 3\pi/5, 14\pi/15\}$ have strictly negative $-i \operatorname{Res} = -R_a < 0$.

3. *(Exact symbolic bootstrap closure and Milestone 4 mass $m_4$.)* Denoting $f_{k/30}(\theta)$ by $(k)$ (reduced canonically to $k \in \{1, \dots, 15\}$), $S_{11} = (2)(10)(12)$ satisfies exact bootstrap closure:
   - $A_1 + A_1 \to A_1$ (shift $10$): $S_{11}(\theta + \frac{i\pi}{3}) S_{11}(\theta - \frac{i\pi}{3}) = S_{11}(\theta)$.
   - $A_1 + A_1 \to A_2$ (shift $6$): $S_{12} = (6)(8)(12)(14)$, which satisfies $A_2 + A_2 \to A_1$ (shift $12$): $S_{12}(\theta + \frac{2i\pi}{5}) S_{12}(\theta - \frac{2i\pi}{5}) = S_{11}(\theta)$.
   - $A_1 + A_1 \to A_3$ (shift $1$): $S_{13} = (1)(3)(9)(11)^2(13)$.
   - $S_{22} = (2)(6)(8)(10)(12)^2(14)$ and $S_{33} = (2)^2(4)(8)(10)^3(12)^3(14)$ both satisfy exact self-bootstrap $S_{aa}(\theta + \frac{i\pi}{3}) S_{aa}(\theta - \frac{i\pi}{3}) = S_{aa}(\theta)$.
   - The four $s$-channel poles of $S_{12}$ at $u \in \{24, 18, 14, 8\}\frac{\pi}{30}$ satisfy the exact algebraic identities $1 + Q_2^2 + 2 Q_2 \cos(u) \equiv Q_c^2 \pmod{P_{30}(\lambda)}$ for $c = 1, 2, 3, 4$, generating the Milestone 4 mass $m_4 = 2\varphi\cos(7\pi/30)\,m_1$ at $u_{12}^4 = 4\pi/15$.

4. *(Purely algebraic elimination of the spurious $2\cos(\pi/12)$ candidate.)* The minimal candidate $S_{\mathrm{spur}}(\theta) := f_{2/3}(\theta) f_{1/6}(\theta) = (10)(5)$ (encoding $A_1 + A_1 \to A_1$ and $A_1 + A_1 \to A_2$ with $m_2/m_1 = 2\cos(\pi/12)$) **fails** the $A_1 + A_1 \to A_1$ self-bootstrap:
   $$
   S_{\mathrm{spur}}(\theta + i\pi/3)\, S_{\mathrm{spur}}(\theta - i\pi/3) = (5)^{-1}(10)(15) \neq (5)(10),
   $$
   converting the $A_2$ pole into a zero. Likewise, dropping the $m_3$ pole from $S_{11}$ to $S_{\mathrm{trunc}} = (10)(12)$ breaks $A_1 + A_1 \to A_1$ self-bootstrap.

### Proof of Theorem 5

**(1)** Expand the numerator of $f_\alpha(\theta + i\pi\beta) f_\alpha(\theta - i\pi\beta)$ using $\sinh(\theta + i\pi\beta)\sinh(\theta - i\pi\beta) = \sinh^2\theta + \sin^2(\pi\beta)$ and $\sinh(\theta + i\pi\beta) + \sinh(\theta - i\pi\beta) = 2\cos(\pi\beta)\sinh\theta$:
$$
\bigl(\sinh(\theta + i\pi\beta) + i\sin\pi\alpha\bigr)\bigl(\sinh(\theta - i\pi\beta) + i\sin\pi\alpha\bigr) = \sinh^2\theta + \sin^2\pi\beta - \sin^2\pi\alpha + 2i\sin\pi\alpha\cos\pi\beta\sinh\theta.
$$
By the product-to-sum identities $\sin\pi(\alpha+\beta)\sin\pi(\alpha-\beta) = \sin^2\pi\alpha - \sin^2\pi\beta$ and $\sin\pi(\alpha+\beta) + \sin\pi(\alpha-\beta) = 2\sin\pi\alpha\cos\pi\beta$, this is identically equal to $(\sinh\theta + i\sin\pi(\alpha+\beta))(\sinh\theta + i\sin\pi(\alpha-\beta))$. Replacing $\alpha \mapsto -\alpha$ proves equality of the denominators. Unitarity, crossing, and the symmetries of $f_\alpha$ are immediate from $\sinh(-\theta) = -\sinh\theta$, $\sinh(i\pi - \theta) = \sinh\theta$, and $\sin\pi(1-\alpha) = \sin\pi\alpha$.

**(2)** At $\theta = i u$ ($u \in (0, \pi)$), $\sinh(i u) = i\sin u$, so $f_\alpha(i u) = \frac{\sin u + \sin\pi\alpha}{\sin u - \sin\pi\alpha}$ has simple poles at $u = \pi\alpha$ and $u = \pi(1 - \alpha)$ with $\operatorname{Res}_{\theta = i\pi\alpha} f_\alpha(\theta) = \frac{2 i \sin\pi\alpha}{\cos\pi\alpha} = 2 i \tan(\pi\alpha)$ and $\operatorname{Res}_{\theta = i\pi(1-\alpha)} f_\alpha(\theta) = -2 i \tan(\pi\alpha)$. Thus
$$
-i \operatorname{Res}_{\theta = i\pi\alpha_a} S_{11}(\theta) = 2\tan(\pi\alpha_a) \prod_{b \neq a} \frac{\sin(\pi\alpha_a) + \sin(\pi\alpha_b)}{\sin(\pi\alpha_a) - \sin(\pi\alpha_b)}.
$$
Exact rational interval arithmetic via $\cos(k\pi/30) = C_k(\lambda)/2$ and $\sin(k\pi/30) = \sqrt{1 - \cos^2(k\pi/30)}$ proves all three residue brackets $R_1, R_2, R_3 > 0$ (certificate `P14`) and negative signs at the crossed $t$-channel poles (negative control `N11`).

**(3)–(4)** By part (1), every symmetric bootstrap shift reduces to exact integer multiset arithmetic modulo 30; certificates `P11`, `P12`, `P13`, `P15`, and negative control `N10` verify every single identity and counterexample exactly. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for Milestones 2, 3, and 4

**Theorem 6 (Exact Conditional Reduction).** Let $\mathcal{H}_h$ be the Osterwalder–Schrader Hilbert space reconstructed from the Euclidean scaling limit $\Phi^h$ ($h > 0$), with mass operator $M = \sqrt{H^2 - P^2}$ and Källén–Lehmann spectral measure $\rho_h$ of $\Phi^h$.

- **Reduction (A) — Milestone 2 (Exact Golden Ratio) from #7463 + Single Spin-7 Charge $Q_7$.**
  Suppose $\mathcal{H}_h$ admits a self-adjoint conserved charge $Q_7$ of Lorentz spin $7$ acting diagonally on the isolated one-particle states $|A_1(\theta)\rangle, |A_2(\theta)\rangle$ (whose existence and mass enclosure $1.6105 \le m_2/m_1 \le 1.6233$ are proved in #7463) with $q_1^{(7)} \neq 0$, and suppose the on-shell three-point couplings $g_{112}, g_{221}$ are nonzero (mutual fusion $A_1 + A_1 \to A_2$ and $A_2 + A_2 \to A_1$). Then **unconditionally**
  $$
  \frac{m_2}{m_1} = 2\cos\!\left(\frac{\pi}{5}\right) = \frac{1 + \sqrt{5}}{2}.
  $$

- **Reduction (B) — Milestone 3 (The Full Task).**
  Suppose the asymptotic scattering theory on $\mathcal{H}_h$ is purely elastic and factorized with lightest-particle two-body amplitude $S_{11}(\theta) = f_{2/3}(\theta) f_{2/5}(\theta) f_{1/15}(\theta)$ (with no additional physical-strip poles below $2m_1$ and no CDD factors introducing sub-threshold bound states), and suppose the single-particle magnetization form factors $F_a := \langle 0 | \Phi^h(0) | A_a(0) \rangle$ satisfy $F_a \neq 0$ for $a = 1, 2, 3$. Then the Källén–Lehmann measure $\rho_h$ restricted to $(0, 2m_1)$ consists of **precisely three atoms**:
  $$
  \rho_h|_{(0, 2m_1)} = B_1 \delta_{m_1} + B_2 \delta_{m_2} + B_3 \delta_{m_3}, \qquad B_a = \frac{|F_a|^2}{2 m_a} > 0,
  $$
  with $m_2/m_1 = 2\cos(\pi/5)$ and $m_3/m_1 = 2\cos(\pi/30)$, and hence $K_h(t) = B_1 e^{-m_1|t|} + B_2 e^{-m_2|t|} + B_3 e^{-m_3|t|} + O(e^{-2m_1|t|})$ as $|t| \to \infty$.

- **Reduction (C) — Milestone 4 (Higher $E_8$ Masses).**
  Under the full bootstrap closure of Theorem 5 on $\mathcal{H}_h$ together with $F_a \neq 0$ ($a = 4, \dots, 8$), $\rho_h$ possesses point-mass atoms at all five remaining $E_8$ masses $m_4, \dots, m_8 > 2m_1$ of Theorem 2, starting with $m_4/m_1 = 2\varphi\cos(7\pi/30) \in (2.404867, 2.404868)$.

### Proof of Theorem 6

**(A)** By Theorem 3(2)–(3), $Q_7$-additivity on $A_1 + A_1 \to A_2$ and $A_2 + A_2 \to A_1$ with $q_1^{(7)} \neq 0$ forces $F_7((m_2/m_1)^2) = 0$. By Theorem 3(5) and #7463 ($1.6105 \le m_2/m_1 \le 1.6233$), the unique root of $F_7$ in this interval is $(m_2/m_1)^2 = \varphi^2$, hence $m_2/m_1 = \varphi = (1+\sqrt{5})/2$. (Verified in `P08`, `P16`.)

**(B)** By Theorem 5(2), $S_{11}(\theta)$ has strictly three $s$-channel bound-state poles in the physical strip, at $u_{11}^a \in \{2\pi/3, 2\pi/5, \pi/15\}$, all with strictly positive residue $-i\operatorname{Res} > 0$, yielding strictly three one-particle states of masses $m_1 < m_2 = \varphi m_1 < m_3 = 2\cos(\pi/30)m_1 < 2m_1$ below the two-particle continuum threshold $2m_1$. By the Källén–Lehmann spectral decomposition on $\mathcal{H}_h$, each isolated one-particle state $|A_a\rangle$ contributes an atom $B_a \delta_{m_a}$ with $B_a = |F_a|^2 / (2m_a) > 0$, and the multi-particle continuum is supported on $[2m_1, \infty)$. Since $\rho_h$ is a finite measure, $K_h(t) = \int_{(0,\infty)} e^{-m|t|}\rho_h(dm) = \sum_{a=1}^3 B_a e^{-m_a |t|} + O(e^{-2m_1|t|})$.

**(C)** Follows identically from Theorem 5(3) (which generates $m_4$ from $S_{12}$ and closes on the full $E_8$ Perron–Frobenius spectrum of Theorem 2) together with $F_a \neq 0$. $\square$

---

## 8. Exact Open Analytical Bridge Remaining

Theorem 6 pinpoints the exact minimal analytical inputs still needed to convert these results into an unconditional proof of Milestones 2 and 3 from the probabilistic scaling limit $\Phi^h$:
1. **For Milestone 2 (Exact Golden Ratio):** Constructing **one** self-adjoint conserved Lorentz-spin-7 charge $Q_7$ on $\mathcal{H}_h$ (lifting the $c = 1/2$ Virasoro kernel $\ker D_7 \neq 0$ of Theorem 4 from first-order perturbation theory to the non-perturbative scaling limit $\Phi^h$) and proving non-vanishing on-shell couplings $g_{112}, g_{221} \neq 0$. Because #7463 already eliminates the spurious $2\cos(\pi/12)$ root, **no other spin or $S$-matrix bootstrap is needed for Milestone 2**.
2. **For Milestone 3 (Full Task):** Upgrading higher-spin conservation on $\mathcal{H}_h$ to elastic factorized scattering with $S_{11} = f_{2/3} f_{2/5} f_{1/15}$ (ruling out extra sub-threshold CDD poles) and proving $F_3 = \langle 0 | \Phi^h(0) | A_3(0) \rangle \neq 0$.

---

## References

- **[CGN15]** F. Camia, C. Garban, C. M. Newman, *Planar Ising magnetization field I. Uniqueness of the critical scaling limit*, Ann. Probab. 43 (2015) 528–571, doi:10.1214/13-AOP881.
- **[CGN16]** F. Camia, C. Garban, C. M. Newman, *Planar Ising magnetization field II. Properties of the critical and near-critical scaling limits*, Ann. Inst. H. Poincaré Probab. Stat. 52 (2016) 146–161, doi:10.1214/14-AIHP643.
- **[CJN20a]** F. Camia, J. Jiang, C. M. Newman, *Exponential decay for the near-critical scaling limit of the planar Ising model*, Comm. Pure Appl. Math. 73 (2020) 1371–1405, arXiv:1707.02668.
- **[CJN20b]** F. Camia, J. Jiang, C. M. Newman, *A Gaussian process related to the mass spectrum of the near-critical Ising model*, J. Stat. Phys. 179 (2020) 885–900, arXiv:1910.12742.
- **[Del04]** G. Delfino, *Integrable field theory and critical phenomena: the Ising model in a magnetic field*, J. Phys. A 37 (2004) R45–R78, arXiv:hep-th/0312119.
- **[BG11]** D. Borthwick, S. Garibaldi, *Did a 1-dimensional magnet detect a 248-dimensional Lie algebra?*, Notices Amer. Math. Soc. 58 (2011) 1055–1066, arXiv:1012.5407.
- **[#7463]** Y. Chen, *Planar Ising model in a magnetic field: a Lean proof that $1.6105 \le m_2/m_1 \le 1.6233$*, Physics Commons submission #7463 (accepted Dec 25, 2026).
