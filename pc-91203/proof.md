# Exact Topological-Geometric Defect Decomposition, Certified Mobility Bounds, and Conditional Reduction for Zero-Temperature 2D Ising Disk Extinction (PC-91203)

**Status:** Partial progress (five theorems + Exact Conditional Reduction Theorem; full Gaussian extinction CLT remains open pending mesoscopic non-fragmentation / lower-tail tightness at scale $L^{3/2}$).

**Revision 2 (2026-12-28):** In Theorem 4(3) the claim that the annulus bound $4r - 2\sqrt{2}R$ is sharp and attained on symmetric octagons is withdrawn (Remark 4.1), and the proof of the inequality is repaired (it no longer assumes that the first-quadrant boundary arc is monotone). The inequality itself, and hence the $V(T)$ enclosure in Theorem 4(5), is unchanged. See `REVISIONS.md`.

---

## 1. Problem Setup and Notation

For each positive integer $L$, let $\Lambda = (\mathbb{Z} + 1/2)^2$ be the dual square lattice, and identify each site $x = (x_1, x_2) \in \Lambda$ with its closed unit square
$$
Q_x := [x_1 - 1/2, x_1 + 1/2] \times [x_2 - 1/2, x_2 + 1/2] \subset \mathbb{R}^2.
$$
Start the continuous-time zero-temperature Glauber (heat-bath) dynamics $(X_t)_{t \ge 0}$ on finite subsets $S \subset \Lambda$ (recording the set of minus spins) from the discrete Euclidean disk
$$
X_0 = X_L(0) := \{x \in \Lambda : x_1^2 + x_2^2 \le L^2\}.
$$
Each site $x \in \Lambda$ carries an independent rate-$1$ Poisson clock. When the clock at $x$ rings, its spin is replaced by the majority of its four nearest neighbors in $\Lambda$, using an independent fair coin on a $2$--$2$ tie. Equivalently, if $n_S(x) := |\{y \in S : \|y - x\|_1 = 1\}| \in \{0, 1, 2, 3, 4\}$ is the number of occupied (minus) nearest neighbors of $x$, the flip rate $r(x, S)$ is:
- For $x \in S$ (deletion $S \to S \setminus \{x\}$): $r_-(x, S) = 0$ if $n_S(x) \in \{3, 4\}$, $r_-(x, S) = 1/2$ if $n_S(x) = 2$, and $r_-(x, S) = 1$ if $n_S(x) \in \{0, 1\}$.
- For $x \notin S$ (addition $S \to S \cup \{x\}$): $r_+(x, S) = 0$ if $n_S(x) \in \{0, 1\}$, $r_+(x, S) = 1/2$ if $n_S(x) = 2$, and $r_+(x, S) = 1$ if $n_S(x) \in \{3, 4\}$.

Let $A(t) := |X_t|$ be the number of minus spins, $P(S) := |\{\{x, y\} : \|x - y\|_1 = 1, x \in S, y \notin S\}|$ the edge perimeter of $S$, and $\tau_L := \inf\{t \ge 0 : A(t) = 0\}$ the extinction time. Splits and disconnected configurations are allowed, and sites with $3$ or $4$ opposite neighbors wait for their rate-$1$ clocks.

Let $D_t \subset \mathbb{R}^2$ denote the deterministic convex anisotropic curve-shortening flow starting from the unit disk $D_0 = B(0, 1)$ with inward normal velocity
$$
v_n = \frac{\kappa}{2(|\cos\theta| + |\sin\theta|)^2},
$$
where $\kappa$ is the curvature of $\partial D_t$ and $\theta$ is the tangent angle. Set $T = \pi/2$, and define the local mobility $\mu(\theta)$ and integrated interface mobility $V(t)$ by
$$
\mu(\theta) := \frac{|\cos\theta \sin\theta|}{|\cos\theta| + |\sin\theta|},
\qquad
V(t) := \int_0^t \int_{\partial D_s} \mu(\theta)\, d\ell\, ds \qquad (0 \le t \le T),
$$
with $V(T) = \lim_{t \uparrow T} V(t)$ and $d\ell$ Euclidean arclength.

**Conjecture (PC-91203).** Prove or disprove the convergence in distribution
$$
\frac{\tau_L - T L^2}{L^{3/2}} \Longrightarrow \mathcal{N}(0, V(T)/4).
\tag{1}
$$

By Lacoin, Simenhaus, and Toninelli [1, Theorems 2.1--2.2], the rescaled droplet $L^{-1} X_{t L^2}$ converges uniformly on compact intervals $[0, t_0]$ ($t_0 < T$) in Hausdorff distance to $D_t$, and $\tau_L / L^2 \to T$ in probability. Building on [1, 2, 3], the proposers Zhang and Cui [6, Sections 19--22] proved the fixed-interval functional central limit theorem
$$
\left(\frac{A(t L^2) - A(0) + 2 t L^2}{L^{3/2}}\right)_{0 \le t \le t_0} \Longrightarrow \big(W(V(t))\big)_{0 \le t \le t_0}
\tag{2}
$$
and the one-sided Gaussian upper-tail bound
$$
\limsup_{L \to \infty} \Pr\!\left(\frac{\tau_L - T L^2}{L^{3/2}} > z\right) \le \Pr\!\left(W(V(T))/2 > z\right)
\qquad (z \in \mathbb{R}),
\tag{3}
$$
and showed that (1) is equivalent to the one-sided time-deficit condition
$$
\lim_{\delta \downarrow 0} \limsup_{L \to \infty} \Pr(R_{L,\delta} > \eta) = 0 \qquad (\forall \eta > 0),
\qquad
R_{L,\delta} := \frac{(T - \delta) L^2 + A((T - \delta) L^2)/2 - \tau_L}{L^{3/2}}.
\tag{4}
$$

---

## 2. Main Results

### Lemma 1 (Exact Initial Disk Perimeter)

For every positive integer $L$, the initial disk $X_L(0)$ is interval-shaped (its intersection with every row and column is a contiguous interval or empty), occupies exactly $2L$ rows and $2L$ columns, and has exact edge perimeter
$$
P(X_L(0)) = 8 L.
$$

*Proof.* Convexity of the Euclidean disk $\{x_1^2 + x_2^2 \le L^2\}$ implies that every horizontal and vertical line intersects $X_L(0)$ in an interval. The extreme $x_1$-coordinate of a site $(x_1, x_2) \in (\mathbb{Z}+1/2)^2$ occurs at $|x_2| = 1/2$. For $|x_1| = L - 1/2$,
$$
(L - 1/2)^2 + (1/2)^2 = L^2 - L + 1/2 \le L^2 \qquad (L \ge 1),
$$
whereas for $|x_1| = L + 1/2$,
$$
(L + 1/2)^2 + (1/2)^2 = L^2 + L + 1/2 > L^2.
$$
Thus $x_1$ takes exactly the $2L$ values $\{\pm 1/2, \pm 3/2, \dots, \pm(L - 1/2)\}$, and by symmetry $x_2$ takes the same $2L$ values. Every nonempty row contributes $2$ vertical boundary edges and every nonempty column contributes $2$ horizontal boundary edges, yielding $P(X_L(0)) = 2(2L + 2L) = 8L$. $\square$

---

### Theorem 1 (Exact Topological-Geometric Generator Identities for Actual Glauber Dynamics)

For any nonempty finite configuration $S \subset \Lambda$, let $S_{\mathrm{closed}} := \bigcup_{x \in S} Q_x \subset \mathbb{R}^2$ be the union of closed unit squares. Let $b_0(S_{\mathrm{closed}})$ be the number of $8$-connected components of $S$, $b_1(S_{\mathrm{closed}})$ be the number of bounded $4$-connected components of $\Lambda \setminus S$ (holes), and $\chi(S_{\mathrm{closed}}) := b_0(S_{\mathrm{closed}}) - b_1(S_{\mathrm{closed}})$ be the Euler characteristic of $S_{\mathrm{closed}}$. For each vertex $v \in \mathbb{Z}^2$ of the square tiling, let $k(v) \in \{0, 1, 2, 3, 4\}$ be the number of squares $Q_x$ ($x \in S$) containing $v$, and define:
- $K_1(S) := |\{v \in \mathbb{Z}^2 : k(v) = 1\}|$ (convex corners),
- $K_3(S) := |\{v \in \mathbb{Z}^2 : k(v) = 3\}|$ (concave corners),
- $K_2^{\mathrm{diag}}(S) := |\{v \in \mathbb{Z}^2 : k(v) = 2 \text{ with two diagonally opposite squares in } S\}|$ (checkerboard / pinch vertices),
- $N_{\mathrm{bridge}}(S) := |\{x \in S : n_S(x) = 2 \text{ with opposite occupied neighbors}\}|$,
- $N_{\mathrm{cleft}}(S) := |\{x \notin S : n_S(x) = 2 \text{ with opposite occupied neighbors}\}|$,
- $N_{\mathrm{tip}}(S) := |\{x \in S : n_S(x) = 1\}|$, $N_{\mathrm{bay}}(S) := |\{x \notin S : n_S(x) = 3\}|$,
- $N_{\mathrm{sing}}(S) := |\{x \in S : n_S(x) = 0\}|$, $N_{\mathrm{iso}+}(S) := |\{x \notin S : n_S(x) = 4\}|$.

Then the generator $\mathcal{G}$ of the **actual** zero-temperature Glauber dynamics satisfies the following six exact identities and bounds for EVERY finite $S \neq \varnothing$:

1. **Discrete Gauss-Bonnet with Checkerboard Pinch Defects:**
   $$
   K_1(S) - K_3(S) = 4\chi(S_{\mathrm{closed}}) + 2 K_2^{\mathrm{diag}}(S).
   $$
2. **Exact Area Drift Identity:**
   $$
   \mathcal{G} A(S) = -2\chi(S_{\mathrm{closed}}) - K_2^{\mathrm{diag}}(S) - \frac{1}{2} N_{\mathrm{bridge}}(S) + \frac{1}{2} N_{\mathrm{cleft}}(S) + N_{\mathrm{sing}}(S) - N_{\mathrm{iso}+}(S).
   $$
3. **Monotone Perimeter and Exact Perimeter Drift:** Every transition with $d \in \{2, 3, 4\}$ opposite neighbors changes $P(S)$ by $4 - 2d \in \{0, -2, -4\} \le 0$. Hence $P(X_t)$ is almost surely non-increasing, and
   $$
   \mathcal{G} P(S) = -2 N_{\mathrm{tip}}(S) - 2 N_{\mathrm{bay}}(S) - 4 N_{\mathrm{sing}}(S) - 4 N_{\mathrm{iso}+}(S) \le 0.
   $$
4. **Exact Area-plus-Perimeter Lyapunov Identity:** For $F_{1/4}(S) := A(S) + \frac{1}{4} P(S)$, $N_{\mathrm{sing}}(S)$ cancels identically:
   $$
   \mathcal{G} F_{1/4}(S) = -2\chi(S_{\mathrm{closed}}) - K_2^{\mathrm{diag}}(S) - \frac{1}{2}\big(N_{\mathrm{bridge}}(S) + N_{\mathrm{tip}}(S) + N_{\mathrm{bay}}(S) - N_{\mathrm{cleft}}(S)\big) - 2 N_{\mathrm{iso}+}(S).
   $$
5. **Exact Quadratic Variation Rate and Universal Perimeter Bound:** The predictable quadratic variation rate $\Gamma(S) := \sum_{x \in \Lambda} r(x, S)$ of $A(t)$ satisfies
   $$
   \Gamma(S) = \frac{1}{2}\big(K_1(S) + K_3(S)\big) + 2 K_2^{\mathrm{diag}}(S) + \frac{1}{2}\big(N_{\mathrm{bridge}}(S) + N_{\mathrm{cleft}}(S)\big) - N_{\mathrm{sing}}(S) - N_{\mathrm{iso}+}(S) \le \frac{2}{3} P(S).
   $$
6. **Exact Positive Acceleration Defect Bound:** Defining the acceleration defect $\Delta(S) := -2 - \mathcal{G} A(S)$, we have $N_{\mathrm{iso}+}(S) \le b_1(S_{\mathrm{closed}})$ and hence
   $$
   \Delta(S) \le \Delta_{\mathrm{acc}}(S) := 2\big(b_0(S_{\mathrm{closed}}) - 1\big) + K_2^{\mathrm{diag}}(S) + \frac{1}{2} N_{\mathrm{bridge}}(S).
   $$
   In particular, for every simply-connected ($b_1 = 0$), $8$-connected ($b_0 = 1$), pinch-free ($K_2^{\mathrm{diag}} = 0$), bridge-free ($N_{\mathrm{bridge}} = 0$), cleft-free ($N_{\mathrm{cleft}} = 0$), non-singleton ($N_{\mathrm{sing}} = 0$) configuration $S$ (including non-convex and non-interval-shaped configurations), $\mathcal{G} A(S) = -2$ identically.

*Proof.*
**(1)** Regard $S_{\mathrm{closed}}$ as a $2$-dimensional CW complex with $F = |S|$ closed unit squares, $E$ unit edges, and $V$ vertices. Let $K_2^{\mathrm{adj}}$ and $K_4$ count vertices with $k(v)=2$ (adjacent squares) and $k(v)=4$. Counting incident square-corners gives $4F = K_1 + 2 K_2^{\mathrm{adj}} + 2 K_2^{\mathrm{diag}} + 3 K_3 + 4 K_4$. Counting vertex degrees in the $1$-skeleton of $S_{\mathrm{closed}}$ gives $2E = 2 K_1 + 3 K_2^{\mathrm{adj}} + 4 K_2^{\mathrm{diag}} + 4 K_3 + 4 K_4$ (since a vertex with $k=1$ meets $2$ edges; $k=2$ adjacent meets $3$ edges; $k=2$ diagonal, $k=3$, and $k=4$ each meet $4$ edges). Since $V = K_1 + K_2^{\mathrm{adj}} + K_2^{\mathrm{diag}} + K_3 + K_4$ and $\chi(S_{\mathrm{closed}}) = V - E + F$,
$$
4\chi(S_{\mathrm{closed}}) = 4V - 2(2E) + 4F = K_1 - 2 K_2^{\mathrm{diag}} - K_3,
$$
which is (1).

**(2) & (5)** For $x \in S$, let $c_-(x)$ be the number of perpendicular pairs of empty nearest neighbors of $x$; for $x \notin S$, let $c_+(x)$ be the number of perpendicular pairs of occupied nearest neighbors of $x$. Each perpendicular pair at $x \in S$ points to a dual vertex $v \in Q_x$ whose two squares adjacent to $Q_x$ are empty, so either $k(v) = 1$ (contributing $1$ to $K_1$) or $k(v) = 2$ diagonally opposite (contributing $1$ for each of the two occupied squares at $v$, i.e., $2$ in total per vertex in $K_2^{\mathrm{diag}}$). Hence
$$
\sum_{x \in S} c_-(x) = K_1(S) + 2 K_2^{\mathrm{diag}}(S),
\qquad
\sum_{x \notin S} c_+(x) = K_3(S) + 2 K_2^{\mathrm{diag}}(S).
$$
Comparing $r_-(x, S)$ with $\frac{1}{2} c_-(x)$ case by case on $n_S(x) \in \{0, 1, 2, 3, 4\}$:
- $n_S(x) \in \{3, 4\}$: $r_- = 0$, $\frac{1}{2}c_- = 0$.
- $n_S(x) = 2$ perpendicular: $r_- = 1/2$, $\frac{1}{2}c_- = 1/2$.
- $n_S(x) = 2$ opposite (bridge): $r_- = 1/2$, $\frac{1}{2}c_- = 0$ (excess $+1/2$).
- $n_S(x) = 1$ (tip): $r_- = 1$, $\frac{1}{2}c_- = 1$.
- $n_S(x) = 0$ (singleton): $r_- = 1$, $\frac{1}{2}c_- = 2$ (deficit $-1$).

Thus
$$
\sum_{x \in S} r_-(x, S) = \frac{1}{2} K_1(S) + K_2^{\mathrm{diag}}(S) + \frac{1}{2} N_{\mathrm{bridge}}(S) - N_{\mathrm{sing}}(S).
$$
By spin-flip symmetry,
$$
\sum_{x \notin S} r_+(x, S) = \frac{1}{2} K_3(S) + K_2^{\mathrm{diag}}(S) + \frac{1}{2} N_{\mathrm{cleft}}(S) - N_{\mathrm{iso}+}(S).
$$
Taking the difference $\mathcal{G} A(S) = \sum_{x \notin S} r_+ - \sum_{x \in S} r_-$ and substituting (1) gives (2). Taking the sum $\Gamma(S) = \sum_{x \in S} r_- + \sum_{x \notin S} r_+$ gives the identity in (5). For the universal upper bound in (5), let $d(x) \in \{0, 1, 2, 3, 4\}$ be the number of boundary edges incident to $x \in \Lambda$. For every $x$, $r(x, S) / d(x)$ equals $0$ ($d \le 1$), $1/4$ ($d = 2$ or $4$), or $1/3$ ($d = 3$); hence $r(x, S) \le \frac{1}{3} d(x)$. Summing over all $x \in \Lambda$ and noting $\sum_{x \in \Lambda} d(x) = 2 P(S)$ yields $\Gamma(S) \le \frac{2}{3} P(S)$.

**(3) & (4)** Flipping a site with $d$ opposite neighbors removes $d$ boundary edges and creates $4 - d$ boundary edges, for net change $4 - 2d$. Since flips occur only for $d \in \{2, 3, 4\}$, the perimeter change is $0$ ($d=2$), $-2$ ($d=3$, rate $1$ at tips and bays), or $-4$ ($d=4$, rate $1$ at singletons and isolated $+$ sites). This proves (3), and adding $\frac{1}{4}$ times (3) to (2) gives (4).

**(6)** Every isolated $+$ site $x \notin S$ has all $4$ neighbors in $S$, so $\{x\}$ is its own bounded $4$-connected component of $\Lambda \setminus S$; hence $N_{\mathrm{iso}+}(S) \le b_1(S_{\mathrm{closed}})$ and $-2 b_1 + N_{\mathrm{iso}+} \le -b_1 \le 0$. Also $-\frac{1}{2} N_{\mathrm{cleft}} - N_{\mathrm{sing}} \le 0$. Dropping these nonpositive terms from
$$
\Delta(S) = -2 - \mathcal{G} A(S) = 2(b_0 - 1) - 2 b_1 + K_2^{\mathrm{diag}} + \frac{1}{2} N_{\mathrm{bridge}} - \frac{1}{2} N_{\mathrm{cleft}} - N_{\mathrm{sing}} + N_{\mathrm{iso}+}
$$
yields $\Delta(S) \le \Delta_{\mathrm{acc}}(S)$. $\square$

---

### Theorem 2 (Exact Residual Decomposition and Uniform $L^2$ Martingale Tail Bound)

Let $M_A(t) := A(t) - A(0) - \int_0^t \mathcal{G} A(X_u)\, du$ be the area martingale of the actual process $X$. Then:

1. **Exact Residual Decomposition:** For every $L \ge 1$, every $0 < \delta < T$, and $s := (T - \delta) L^2$, on the event $\{\tau_L > s\}$ the time-deficit residual $R_{L,\delta}$ of (4) satisfies the exact identity
   $$
   R_{L,\delta} = \frac{s + A(s)/2 - \tau_L}{L^{3/2}} = \frac{1}{2 L^{3/2}} \int_s^{\tau_L} \Delta(X_u)\, du - \frac{M_A(\tau_L) - M_A(s)}{2 L^{3/2}}.
   $$
2. **Uniform $L^2$ Martingale Bound:** For every $L \ge 1$ and $0 < \delta < T$,
   $$
   \mathbb{E}\!\left[ \sup_{s \le u \le (T + \delta) L^2} \left( \frac{M_A(u) - M_A(s)}{2 L^{3/2}} \right)^2 \right] \le \frac{32}{3} \delta.
   $$
3. **Exact Expected Extinction Time Identity:** For every $L \ge 1$,
   $$
   \mathbb{E}[\tau_L] = \frac{A(0)}{2} - \frac{1}{2} \mathbb{E}\!\left[ \int_0^{\tau_L} \Delta(X_u)\, du \right],
   \qquad
   \mathbb{E}[\tau_L] \le \frac{A(0)}{2} + L.
   $$

*Proof.*
**(1)** By definition of $\Delta(S) = -2 - \mathcal{G} A(S)$ for $S \neq \varnothing$, evaluating $M_A(t)$ at $t = \tau_L$ (where $A(\tau_L) = 0$) and subtracting $M_A(s)$ on $\{\tau_L > s\}$ gives
$$
-A(s) = -2(\tau_L - s) - \int_s^{\tau_L} \Delta(X_u)\, du + M_A(\tau_L) - M_A(s).
$$
Dividing by $2 L^{3/2}$ and rearranging gives (1).

**(2)** Every jump of $A(t)$ has size $\pm 1$, so $\langle M_A \rangle_t = \int_0^t \Gamma(X_u)\, du$. By Theorem 1(3),(5) and Lemma 1, $\Gamma(X_u) \le \frac{2}{3} P(X_u) \le \frac{2}{3} P(X_0) = \frac{16}{3} L$ almost surely for all $u \ge 0$. Applying Doob's $L^2$ maximal inequality to the martingale $u \mapsto M_A(u) - M_A(s)$ on $[s, (T + \delta) L^2]$ (an interval of length $2\delta L^2$) gives
$$
\mathbb{E}\!\left[ \sup_{s \le u \le (T + \delta) L^2} \big(M_A(u) - M_A(s)\big)^2 \right] \le 4 \mathbb{E}\!\left[ \int_s^{(T + \delta) L^2} \Gamma(X_u)\, du \right] \le 4 \cdot \frac{16}{3} L \cdot 2\delta L^2 = \frac{128}{3} \delta L^3.
$$
Dividing by $(2 L^{3/2})^2 = 4 L^3$ yields $\frac{32}{3} \delta$.

**(3)** By the enclosing process $U \supset X$ of [6, Sections 4--6], $\mathbb{E}[\tau_L] \le \mathbb{E}[\tau_U] \le \frac{A(0)}{2} + \frac{P_0}{8} = \frac{A(0)}{2} + L < \infty$. Since $M_A$ has uniformly bounded jump rate $\Gamma(X_u) \le \frac{16}{3} L$ and $\mathbb{E}[\tau_L] < \infty$, optional stopping gives $\mathbb{E}[M_A(\tau_L)] = 0$, and the identity in (3) follows by taking expectations in $0 - A(0) = -2\tau_L - \int_0^{\tau_L} \Delta(X_u)\, du + M_A(\tau_L)$. $\square$

---

### Theorem 3 (Exact Conditional Reduction Theorem for PC-91203)

Assume the macroscopic convergence $\tau_L / L^2 \to T$ in probability [1, Theorem 2.2] and the fixed-interval functional CLT (2) and upper-tail bound (3) [6, Sections 19--22]. Then:

1. **Exact Topological-Defect Equivalence:** The Gaussian extinction CLT (1) holds **if and only if**
   $$
   \lim_{\delta \downarrow 0} \limsup_{L \to \infty} \Pr\!\left( \int_{(T - \delta) L^2}^{\tau_L} \Delta(X_u)\, du > \eta L^{3/2} \right) = 0
   \qquad (\forall \eta > 0).
   \tag{5}
   $$
2. **Sufficient Three-Defect Criterion (directly on the actual process $X$):** If
   $$
   \lim_{\delta \downarrow 0} \limsup_{L \to \infty} \frac{1}{L^{3/2}} \mathbb{E}\!\left[ \int_{(T - \delta) L^2}^{\tau_L \wedge (T + \delta) L^2} \Big( 2\big(b_0(X_u) - 1\big) + K_2^{\mathrm{diag}}(X_u) + \frac{1}{2} N_{\mathrm{bridge}}(X_u) \Big)\, du \right] = 0,
   \tag{6}
   $$
   then (1) holds.
3. **Scale-Matching Lower-Tail Tightness Criterion:** Let $\tilde{L} := \sqrt{\delta} L$ be the linear scale of the droplet at time $s = (T - \delta) L^2$. If there exists $\delta_0 > 0$ such that
   $$
   \lim_{M \to \infty} \sup_{0 < \delta \le \delta_0} \limsup_{L \to \infty} \Pr\!\left( s + \frac{A(s)}{2} - \tau_L > M \tilde{L}^{3/2} \right) = 0,
   \tag{7}
   $$
   then (4) and hence (1) hold.

*Proof.*
**(1)** By [6, Section 22], (1) is equivalent to (4). Let $E_{L,\delta} := \{(T - \delta) L^2 < \tau_L \le (T + \delta) L^2\}$; by [1, Theorem 2.2], $\Pr(E_{L,\delta}^c) \to 0$ as $L \to \infty$ for every fixed $\delta > 0$. On $E_{L,\delta}$, Theorem 2(1) gives $R_{L,\delta} = \mathcal{I}_{L,\delta} - \mathcal{M}_{L,\delta}$, where $\mathcal{I}_{L,\delta} = \frac{1}{2 L^{3/2}} \int_s^{\tau_L} \Delta(X_u)\, du$ and $\mathcal{M}_{L,\delta} = \frac{M_A(\tau_L) - M_A(s)}{2 L^{3/2}}$. By Theorem 2(2) and Markov's inequality, for every $\varepsilon > 0$,
$$
\limsup_{L \to \infty} \Pr\big(E_{L,\delta} \cap \{|\mathcal{M}_{L,\delta}| > \varepsilon\}\big) \le \frac{32 \delta}{3 \varepsilon^2} \xrightarrow{\delta \downarrow 0} 0.
$$
Hence $\lim_{\delta \downarrow 0} \limsup_{L \to \infty} \Pr(R_{L,\delta} > \eta) = 0$ for all $\eta > 0$ if and only if $\lim_{\delta \downarrow 0} \limsup_{L \to \infty} \Pr(\mathcal{I}_{L,\delta} > \eta) = 0$ for all $\eta > 0$, which is (5).

**(2)** Immediate from (1), Theorem 1(6) ($\Delta(S) \le \Delta_{\mathrm{acc}}(S)$), $\Pr(E_{L,\delta}^c) \to 0$, and Markov's inequality.

**(3)** For fixed $\eta > 0$ and $0 < \delta \le \delta_0$, $\eta L^{3/2} = (\eta \delta^{-3/4}) \tilde{L}^{3/2}$. Thus
$$
\limsup_{L \to \infty} \Pr(R_{L,\delta} > \eta) = \limsup_{L \to \infty} \Pr\!\left( s + \frac{A(s)}{2} - \tau_L > (\eta \delta^{-3/4}) \tilde{L}^{3/2} \right).
$$
Since $\eta \delta^{-3/4} \to +\infty$ as $\delta \downarrow 0$, (7) implies (4) and therefore (1). $\square$

---

### Theorem 4 (Exact Analytical Properties and Certified Rational Bounds for $D_t$ and $V(T)$)

For the anisotropic curve-shortening flow $D_t$ starting from $D_0 = B(0, 1)$ with $v_n = \kappa / [2(|\cos\theta| + |\sin\theta|)^2]$:

1. **Universal Area Decay Law:** For any smooth strictly convex closed curve evolving by $v_n$,
   $$
   \frac{d}{dt} \mathrm{Area}(D_t) = -\int_0^{2\pi} \frac{d\theta}{2(|\cos\theta| + |\sin\theta|)^2} = -4 \int_0^1 \frac{du}{(1+u)^2} = -2,
   $$
   so $\mathrm{Area}(D_t) = \pi - 2t$ and $T = \pi/2$.
2. **Isotropic Comparison Enclosure:** Since $1 \le (|\cos\theta| + |\sin\theta|)^2 \le 2$ for all $\theta$, we have $\frac{\kappa}{4} \le v_n \le \frac{\kappa}{2}$. By the parabolic avoidance/comparison principle against isotropic shrinking circles ($\dot{R} = -\frac{1}{2R}$ and $\dot{R} = -\frac{1}{4R}$),
   $$
   B\big(0, \sqrt{1 - t}\big) \subseteq D_t \subseteq B\big(0, \sqrt{1 - t/2}\big),
   $$
   where the inner inclusion holds for $t \in [0, 1]$ and the outer inclusion holds for all $t \in [0, \pi/2]$.
3. **Convex Annulus Mobility Lower Bound:** For any convex body $D \subset \mathbb{R}^2$ satisfying $B(0, r) \subseteq D \subseteq B(0, R)$,
   $$
   \oint_{\partial D} \mu(\theta)\, d\ell \ge 4r - 2\sqrt{2} R,
   $$
   which is positive when $R < \sqrt{2} r$. (Revision 2: the earlier claim that this bound is sharp and attained with equality by symmetric octagons is withdrawn; see Remark 4.1. Part (5) uses only the inequality.)
4. **Universal $\ell^1$-Perimeter Mobility Upper Bound:** For any convex body $D \subseteq B(0, R)$,
   $$
   \oint_{\partial D} \mu(\theta)\, d\ell \le \frac{1}{4} P_1(D) \le 2 R,
   $$
   where $P_1(D) := \oint_{\partial D} (|\cos\theta| + |\sin\theta|)\, d\ell$.
5. **Closed-Form and Certified Rational Enclosure for $V(T)$ and $V(T)/4$:**
   $$
   V_{\mathrm{low}} := \frac{8}{3}\!\left(1 + \frac{1}{\sqrt{3}} - \sqrt{2}\right) \le V(T) \le \frac{8}{3}\!\left(1 - \left(1 - \frac{\pi}{4}\right)^{3/2}\right) =: V_{\mathrm{high}},
   $$
   which yields the certified pure-rational enclosure
   $$
   \frac{43}{100} < V_{\mathrm{low}} \le V(T) \le V_{\mathrm{high}} < \frac{241}{100},
   \qquad
   \frac{43}{400} < \frac{V(T)}{4} < \frac{241}{400}.
   $$
6. **Exact Circle Reference Mobility:** For a circle of radius $R$, $\oint_{S^1(R)} \mu(\theta)\, d\ell = R\big(4 - 2\sqrt{2}\ln(\sqrt{2}+1)\big)$, where $2\sqrt{2}\ln(\sqrt{2}+1) = 2\sum_{k=0}^\infty \frac{1}{(2k+1) 2^k}$. Integrating along the area-matched circular ansatz $R(t) = \sqrt{1 - 2t/\pi}$ gives $V_{\mathrm{circ}} = \frac{\pi}{3}\big(4 - 2\sqrt{2}\ln(\sqrt{2}+1)\big) \in \big(\frac{157}{100}, \frac{158}{100}\big)$.

*Proof.*
**(1)** For any smooth convex curve, $\kappa\, d\ell = d\theta$. By $8$-fold symmetry and the substitution $u = \tan\theta$,
$$
\int_0^{2\pi} \frac{d\theta}{2(|\cos\theta| + |\sin\theta|)^2} = 4 \int_0^{\pi/4} \frac{d\theta}{(\cos\theta + \sin\theta)^2} = 4 \int_0^1 \frac{du}{(1+u)^2} = 4\left[-\frac{1}{1+u}\right]_0^1 = 2.
$$
**(2)** Immediate from $\frac{\kappa}{4} \le v_n \le \frac{\kappa}{2}$ and the exact circular solutions $R(t) = \sqrt{1 - t}$ (for $v_n = \kappa/2$) and $R(t) = \sqrt{1 - t/2}$ (for $v_n = \kappa/4$).

**(3)** (Revision 2: repaired. The previous version ran the estimate on the arc from $(0, b)$ to $(a, 0)$ and assumed it is monotone; this fails when a topmost point of $D$ has $x \ne 0$, e.g. for the tilted octagon of certificate N17. The estimate is now run between extreme points.) Parametrize the closed convex curve $\partial D$ clockwise by arclength; $x$ and $y$ are Lipschitz and, with $u = |dx|$, $v = |dy|$, we have $\mu(\theta)\, d\ell = \frac{u v}{u + v}$ (corners carry no length). Choose a topmost point $T = (x_T, y_T)$ of $D$, let $E = (x_E, y_E)$ be the first rightmost point met clockwise after $T$, let $S$ be the first bottommost point after $E$ and $W$ the first leftmost point after $S$. The four clockwise arcs $T \to E$, $E \to S$, $S \to W$, $W \to T$ cover $\partial D$ and overlap only at their endpoints (an arc may degenerate to a point).

Consider the arc $\Gamma$ from $T$ to $E$. Moving clockwise along a convex curve, the outward normal angle is non-increasing; it starts at $\pi/2$ (a supporting line at $T$ is horizontal) and ends at $0$ (a supporting line at $E$ is vertical). Hence every outward normal $(n_1, n_2)$ along $\Gamma$ has $n_1, n_2 \ge 0$, so along $\Gamma$ we have $dx \ge 0$, $dy \le 0$, and the ratio $v/u = n_1/n_2$ is non-decreasing. So there is a point $(x_0, y_0) \in \Gamma$ with $v \le u$ on the part of $\Gamma$ before it and $u \le v$ after it. Using $\frac{uv}{u+v} \ge \frac{1}{2}\min(u, v)$ on each part and integrating,
$$
\int_{\Gamma} \mu(\theta)\, d\ell \ge \frac{1}{2}(y_T - y_0) + \frac{1}{2}(x_E - x_0) = \frac{1}{2}(y_T + x_E) - \frac{1}{2}(x_0 + y_0).
$$
Since $B(0, r) \subseteq D$, we have $y_T \ge r$ and $x_E \ge r$; since $(x_0, y_0) \in D \subseteq B(0, R)$, Cauchy-Schwarz gives $x_0 + y_0 \le \sqrt{2} R$. Hence $\int_{\Gamma} \mu\, d\ell \ge r - R/\sqrt{2}$. (If $\Gamma$ is a single point, then $(x_0, y_0) = T = E$ and the same chain reads $0 \ge r - R/\sqrt{2}$, which holds because $T$ then satisfies $x_T, y_T \ge r$ and $|T| \le R$.) Rotation by $-\pi/2$ about the origin maps $D$ to a convex body in the same annulus, preserves clockwise order and $\mu$ (since $\mu(\theta + \pi/2) = \mu(\theta)$), and maps the arcs $E \to S$, $S \to W$, $W \to T$ successively to arcs of the same type (from a topmost point to the first rightmost point after it); so each of the four arcs contributes at least $r - R/\sqrt{2}$. Summing gives $\oint_{\partial D} \mu(\theta)\, d\ell \ge 4r - 2\sqrt{2} R$. Certificate P21 checks every step of this argument (monotonicity, slope order, the split estimate, $y_T, x_E \ge r$, $x_0 + y_0 \le \sqrt{2}R$, and that the four arcs sum to the full mobility) on 65 convex rational polygons and their rotations; P17 checks the final inequality on the same polygons.

**(4)** Since $(|\cos\theta| + |\sin\theta|)^2 - 4|\cos\theta\sin\theta| = (|\cos\theta| - |\sin\theta|)^2 \ge 0$, we have $\mu(\theta) \le \frac{1}{4}(|\cos\theta| + |\sin\theta|)$. For any convex $D \subseteq B(0, R)$, its horizontal and vertical widths are at most $2R$, so $P_1(D) \le 8R$ and $\oint_{\partial D} \mu(\theta)\, d\ell \le \frac{1}{4} P_1(D) \le 2R$.

**(5)** Since $\sqrt{1 - t/2} < \sqrt{2}\sqrt{1 - t}$ holds precisely on $t \in [0, 2/3)$, integrating (3) over $[0, 2/3]$ gives
$$
V(T) \ge \int_0^{2/3} \big(4\sqrt{1 - t} - 2\sqrt{2}\sqrt{1 - t/2}\big)\, dt = \frac{8}{3}\left(1 - \frac{1}{3\sqrt{3}}\right) - \frac{8\sqrt{2}}{3}\left(1 - \left(\frac{2}{3}\right)^{3/2}\right) = \frac{8}{3}\left(1 + \frac{1}{\sqrt{3}} - \sqrt{2}\right) = V_{\mathrm{low}},
$$
using $\frac{8\sqrt{2}}{3}\cdot\frac{2\sqrt{2}}{3\sqrt{3}} = \frac{32}{9\sqrt{3}}$ and $\frac{32 - 8}{9\sqrt{3}} = \frac{8}{3\sqrt{3}}$. Integrating (4) over $[0, \pi/2]$ gives
$$
V(T) \le \int_0^{\pi/2} 2\sqrt{1 - t/2}\, dt = \frac{8}{3}\left(1 - \left(1 - \frac{\pi}{4}\right)^{3/2}\right) = V_{\mathrm{high}}.
$$
The rational enclosures are certified by exact integer-squared brackets and Machin's formula in verify_certificate.py (Certificate P18).

**(6)** With $\phi = \pi/4 - \theta$,
$$
8 \int_0^{\pi/4} \frac{\cos\theta\sin\theta}{\cos\theta + \sin\theta}\, d\theta = 2\sqrt{2} \int_0^{\pi/4} \frac{2\cos^2\phi - 1}{\cos\phi}\, d\phi = 2\sqrt{2}\big[2\sin\phi - \ln(\sec\phi + \tan\phi)\big]_0^{\pi/4} = 4 - 2\sqrt{2}\ln(\sqrt{2} + 1).
$$
Since $\ln(\sqrt{2}+1) = \mathrm{atanh}(1/\sqrt{2}) = \frac{1}{\sqrt{2}}\sum_{k=0}^\infty \frac{1}{(2k+1) 2^k}$, multiplying by $2\sqrt{2}$ eliminates $\sqrt{2}$ identically. Integrating $R(t) = \sqrt{1 - 2t/\pi}$ over $[0, \pi/2]$ gives $\pi/3$. $\square$

**Remark 4.1 (Revision 2: sharpness withdrawn).** The earlier version claimed that the bound in (3) is sharp and attained by the symmetric octagon with first-quadrant vertices $(0, r), (\sqrt{2}R - r, r), (r, \sqrt{2}R - r), (r, 0)$. This is false, as the maintainer pointed out: the vertex $(\sqrt{2}R - r, r)$ has squared norm $(\sqrt{2}R - r)^2 + r^2 = R^2 + (R - \sqrt{2} r)^2$, which exceeds $R^2$ whenever $R \ne \sqrt{2} r$, so the octagon is not contained in $B(0, R)$ in the range $R < \sqrt{2} r$ where the bound is positive (certificate N15). At $R = r$ the only admissible body is the disk $B(0, r)$, whose mobility is $r(4 - 2\sqrt{2}\ln(\sqrt{2}+1)) \in (1.507r, 1.508r)$ by (6), while $4r - 2\sqrt{2}r \in (1.171r, 1.172r)$ (certificate N16). We make no claim about the optimal constant in (3). Parts (5) and (6) use only the inequality and are unchanged.

---

### Theorem 5 (Exact Rational Finite-Size Extinction Moments and Strict Acceleration Gap)

By Theorem 1(3), the continuous-time Markov chain generator $Q$ modulo $D_4 \ltimes \mathbb{Z}^2$ is block-upper-triangular with respect to perimeter $P(S)$. Solving the exact rational linear systems $-Q m_1 = \mathbf{1}$, $-Q m_2 = 2 m_1$, and $-Q h_\Delta = \Delta$ block by block yields:

| Configuration | $|S|$ | $P(S)$ | Orbits ($X$) | Exact $\mathbb{E}[\tau_X]$ | $\mathbb{E}[\tau_X]$ (dec.) | Exact $\mathrm{Var}(\tau_X)$ | $\mathbb{E}[\tau_U] - \mathbb{E}[\tau_X]$ |
| :--- | :---: | :---: | :---: | :--- | :---: | :--- | :---: |
| $L=1$ disk ($2\times 2$) | $4$ | $8$ | $6$ | $71/28$ | $2.53571429$ | $215/112$ | $0$ |
| $2\times 3$ rectangle | $6$ | $10$ | $16$ | $1861021/531468$ | $3.50166144$ | $727166458175/282458235024$ | $> 0$ ($\approx 0.030889$) |
| $3\times 3$ square | $9$ | $12$ | $45$ | $44522680946961047527493 / 8930382378418504225152$ | $4.98552907$ | exact (45-digit num.) | $> 0$ ($\approx 0.043216$) |
| $3\times 3$ hollow ring | $8$ | $16$ | $84$ | exact (57-digit num.) | $4.13329650$ | exact (114-digit num.) | N/A (not interval-shaped) |

In every case, $\mathbb{E}[\tau_X] = \frac{A(0)}{2} - \frac{1}{2} h_\Delta(X_0)$ holds identically, and on both the $2\times 3$ rectangle and $3\times 3$ square the actual process $X$ satisfies the **strict acceleration gap** $\mathbb{E}[\tau_X] < \mathbb{E}[\tau_U] \le \frac{A(0)}{2} + \frac{P(0)}{8}$ relative to the bridge-suppressed enclosing process $U$ of [6, Section 4].

---

## 3. Exact Obstruction Remaining for Full Resolution of PC-91203

Theorem 3 reduces the full Gaussian extinction law (1) to ruling out a macroscopic $L^{3/2}$-scale time saving from the integrated three-defect functional
$$
\mathcal{I}_{L,\delta} = \frac{1}{2 L^{3/2}} \int_{(T - \delta) L^2}^{\tau_L} \Delta(X_u)\, du,
\qquad
\Delta(S) \le 2(b_0(S_{\mathrm{closed}}) - 1) + K_2^{\mathrm{diag}}(S) + \frac{1}{2} N_{\mathrm{bridge}}(S).
$$
Why this remains genuinely open:
- At $s = (T - \delta) L^2$, the droplet has linear scale $\tilde{L} \asymp \sqrt{\delta} L$ and area $\approx 2\delta L^2$.
- Existing macroscopic theorems [1, 2] control the shape up to $o(L)$ Hausdorff error on $[0, (T-\delta)L^2]$ and give $\tau_L / L^2 \to T$ in probability, but do not provide quantitative $L^{3/2}$-scale lower-tail bounds on $\tau_L$ or non-fragmentation bounds down to mesoscopic areas of order $L^{3/2}$ (linear scale $L^{3/4}$).
- If a shrinking droplet splits into two components of area $\asymp \eta L^{3/2}$, then $b_0(X_u) - 1 \ge 1$ persists for time $\asymp \eta L^{3/2}$, producing $\int \Delta(X_u)\, du \ge 2\eta L^{3/2}$ and shifting $\tau_L$ earlier by $\Omega(L^{3/2})$.
- Closing (5), (6), or (7) therefore requires multiscale hydrodynamic/fluctuation control of shrinking droplets across scales from $\sqrt{\delta} L$ down to $L^{3/4}$.

---

## 4. Verification Summary

All algebraic identities, exhaustive combinatorial checks (all $4095$ nonempty subsets of the $3 \times 4$ grid), exact rational CTMC linear solves, and pure-rational enclosures for $V_{\mathrm{low}}, V_{\mathrm{high}}, V_{\mathrm{circ}}$ are independently verified in `verify_certificate.py` using pure Python 3 `int` and `fractions.Fraction` arithmetic (zero floating-point operations; fails closed under `-O`). All **21 positive certificates** and **17 adversarial negative controls** pass ($38/38$). Revision 2 replaced the old sharpness certificate P17 by an inequality check on a convex rational polygon family, added P21 (the repaired proof step of Theorem 4(3)), and added negative controls N15--N17 rejecting the withdrawn sharpness claim and the old monotone-arc step.

---

## 5. References

1. H. Lacoin, F. Simenhaus, and F. L. Toninelli, *Zero-temperature 2D stochastic Ising model and anisotropic curve-shortening flow*, J. Eur. Math. Soc. (JEMS) **16** (2014), 2557--2615. arXiv: [1112.3160v2](https://arxiv.org/abs/1112.3160v2), DOI: [10.4171/JEMS/493](https://doi.org/10.4171/JEMS/493).
2. H. Lacoin, F. Simenhaus, and F. L. Toninelli, *The heat equation shrinks Ising droplets to points*, arXiv: [1306.4507v1](https://arxiv.org/abs/1306.4507v1) (2013).
3. B. Dagallier, *Motion by curvature and large deviations for an interface dynamics on $\mathbb{Z}^2$*, arXiv: [2005.12581v3](https://arxiv.org/abs/2005.12581v3) (2024).
4. L. Chayes, R. H. Schonmann, and G. Swindle, *Lifshitz' law for the volume of a two-dimensional droplet at zero temperature*, J. Stat. Phys. **79** (1995), 821--831. DOI: [10.1007/bf02181205](https://doi.org/10.1007/bf02181205).
5. H. Spohn, *Interface motion in models with stochastic dynamics*, J. Stat. Phys. **71** (1993), 1081--1132. DOI: [10.1007/bf01049962](https://doi.org/10.1007/bf01049962).
6. X. Zhang and Z. Cui, *When does the last Ising spin disappear?* (PC-91203 proposer note, pinned commit `3a9c88868c87fcd75ca10cf296c49499bff0e353`), [GitHub repository](https://github.com/DelicateNorman/ising-droplet-clock/tree/3a9c88868c87fcd75ca10cf296c49499bff0e353).
