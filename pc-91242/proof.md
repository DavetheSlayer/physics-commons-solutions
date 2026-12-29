# Fixed-Point Uniqueness Regions for Asymmetric Ballistic Annihilation (PC-91242)

## 1. Setup and Summary of Results

We study the fixed-point uniqueness problem of Junge and Lyu [JL, p. 4, after (5)] in the atomless-spacing setting formulated in Physics Commons problem PC-91242 (issue #11094) and analyzed in [ZC].

Place a particle at $0 \in \mathbb{R}$, with i.i.d. positive gaps on either side drawn from a common atomless probability law $\mu$ on $(0, \infty)$. Independently of the gaps, assign each particle velocity $+1$, $0$, or $-v$ ($v > 0$) with probabilities
$$
R = \lambda(1-p), \qquad p, \qquad L = (1-\lambda)(1-p),
$$
where $0 < \lambda, p < 1$. All particles move ballistically at constant velocity and mutually annihilate upon collision; because $\mu$ is atomless, triple collisions and ties of finite arrival times have probability zero.

Removing the origin particle and running the two open half-lines independently, let $\tau_R$ be the first arrival time at $0$ of a $+1$-mover from the left half-line and $\tau_L$ the first arrival time at $0$ of a $-v$-mover from the right half-line (with $\infty$ for no arrival). Let $I, J \in (2\mathbb{Z}_{\ge 0} + 1) \cup \{\infty\}$ be the corresponding arrival indices, $r = \Pr(\tau_R < \infty)$, $l = \Pr(\tau_L < \infty)$, and
$$
\alpha = \Pr(\tau_R < \tau_L \mid \tau_R, \tau_L < \infty) \in (0, 1),
$$
$$
F(p) = \max\{ F_1(\alpha),\, F_2(\alpha) \},
\qquad
F_1(\alpha) := \frac{2\lambda - \alpha}{2\lambda + 2 - 2\alpha},
\qquad
F_2(\alpha) := \frac{2(1-\lambda) - (1-\alpha)}{2(1-\lambda) + 2\alpha},
$$
where $\alpha = \alpha(p)$ is evaluated at the same $p$.

The open question of PC-91242 asks: **for every fixed atomless $\mu$, $\lambda \in (0,1)$, and $v > 0$, does $p = F(p)$ have a unique solution in $(0,1)$?**

### Background from [JL] and [ZC]

For $0 < z < 1$, define the index generating functions
$$
g(z) = \mathbb{E}[z^I; I < \infty], \qquad f(z) = \mathbb{E}[z^J; J < \infty],
$$
$$
H(z) = \mathbb{E}[z^{I+J}; \tau_R < \tau_L < \infty], \qquad K(z) = \mathbb{E}[z^{I+J}; \tau_L < \tau_R < \infty],
$$
so $H(z) + K(z) = g(z) f(z)$, $g(1) = r$, $f(1) = l$, $H(1) = \alpha r l$, and $K(1) = (1-\alpha) r l$. With $X(z) = R + p K(z)$ and $Y(z) = L + p H(z)$, the first-particle and pair decompositions ([HT, Prop. 4], [JL, Section 2], [ZC, Sections 4-10]) yield:
1. $g(z) = z[g(z)^2 + X(z)(1 - g(z)^2)]$ and $f(z) = z[f(z)^2 + Y(z)(1 - f(z)^2)]$ for $z \in (0, 1)$.
2. $X(1) \ge r/(1+r)$ and $Y(1) \ge l/(1+l)$, with equality whenever $r < 1$ (resp. $l < 1$).
3. The product constraint $p(1+r)(1+l) \le 1$, with equality when $r, l < 1$.
4. Continuity of $r, l, \alpha, F$ in $p$, existence of at least one fixed point in $[1/4, 1/2)$, and for every $p \in [1/4, 1/2)$:
   $$
   p > F(p) \iff 2p(1 + \min(r, l)) > 1 \iff r < 1 \text{ and } l < 1,
   $$
   $$
   p < F(p) \iff \max(X(1), Y(1)) > 1/2, \qquad
   p = F(p) \iff \max(X(1), Y(1)) = 1/2.
   $$
   Moreover, $p = F(p)$ implies $\max(r, l) = 1$ and $2p(1 + \min(r, l)) = 1$.

### Main Results Proved in This Work

We establish four theorems (and Corollary 2.1) giving fixed-point uniqueness, within the stated parameter regions and using the background from [ZC], across broad, continuous, genuinely asymmetric families of $(\mu, \lambda, v)$:

- **Theorem 1 (Universal Structural Bounds, Exact Secant Identity, and $H$-Moment Uniqueness Criterion):** Holds for **every** atomless $\mu$, **every** $\lambda \in (0,1)$, and **every** $v > 0$. It proves the global $3/8$-Lipschitz bound on $F(\alpha)$, exact branch separation for $\lambda > 2/3$ and $l < r$ for $\lambda > 5/7$, the exact secant identity $p_1 H(1; p_1) - p_2 H(1; p_2) = (\lambda + 1)(p_2 - p_1)$ at any two $r=1$ fixed points $p_1 < p_2$, a zero-regularity-debt integral bound via $H'(1; p) = \mathbb{E}_p[(I+J)\mathbf{1}_{\{\tau_R < \tau_L < \infty\}}]$, and an exact $z \in (0,1)$ generating-function moment inequality closing the $f'(1)$-$H'(1)$ bootstrap without a priori finiteness assumptions.
- **Theorem 2 (Universal Uniqueness for ALL Bounded-Support Atomless Gap Laws):** For **every** atomless law $\mu$ supported on $[a, b] \subset (0, \infty)$ with gap ratio $\kappa = b/a \ge 1$, $p = F(p)$ has a **unique** solution in $(0,1)$ for every real $\lambda \in [1/2, 1)$ whenever $v/\kappa \ge M_0(\lambda)$, where
  $$
  M_0(\lambda) = \begin{cases}
  23 & \lambda \in [1/2, 11/20], \\
  11 & \lambda \in [11/20, 3/5], \\
  7 & \lambda \in [3/5, 13/20], \\
  5 & \lambda \in [13/20, 7/10], \\
  3 & \lambda \in [7/10, 1),
  \end{cases}
  $$
  and symmetrically for $\lambda \in (0, 1/2]$ whenever $v\kappa \le 1 / M_0(1-\lambda)$.
- **Corollary 2.1 (Zhang-Cui Narrow-Gap Benchmark):** For $\mu = \mathrm{Unif}[1, 2]$, $\lambda = 1/2$, $v = 512$ (where $\kappa = 2$, $v/\kappa = 256 \ge 23$), $p = F(p)$ has a **unique** solution $p_* \in (0,1)$, certified to satisfy
  $$
  \frac{1}{3} - \frac{1}{2{,}000{,}000} < p_* < \frac{1}{3}
  \qquad (\text{specifically } 1/3 - p_* \le 3.29 \times 10^{-7}).
  $$
- **Theorem 3 (Closed-Form Universal Uniqueness for ALL Integer $\mathrm{Gamma}(s)$ Laws, $s \ge 1$):** Using a 3-line Poisson-process Markov inequality $i \cdot w_{i,j}(v, s) \le j / v$ (valid for all integer $s \ge 1$, all $i, j \ge 1$, all $v > 0$) and only $g_1 = R$ and the bounds $(p+L)R^2 \le g_3 \le (p+L)R^2 + pRL$, $p = F(p)$ has a **unique** solution in $(0,1)$ for **every** integer $s \ge 1$ simultaneously on:
  - $\lambda \in [23/25, 1)$ and all $v \ge 4/5$ (including equal speeds $v = 1$),
  - $\lambda \in [9/10, 1)$ and all $v \ge 11/10$,
  - $\lambda \in [19/20, 1)$ and all $v \ge 3/5$,
  and their reflected duals $(\lambda, v) \mapsto (1-\lambda, 1/v)$.
- **Theorem 4 (Two-Stage Exact Certificates for Exponential Gaps / Poisson Point Process, $s = 1$):** For $\mu = \mathrm{Exp}(1)$:
  - **4A (Equal speeds $v = 1$):** Unique fixed point for **all real** $\lambda \in (0, 3/10] \cup [7/10, 1)$.
  - **4B (Equal densities $\lambda = 1/2$):** Unique fixed point for **all real** $v \in (0, 1/50] \cup [50, \infty)$.
  - **4C (Concrete benchmarks with certified unique-root brackets):** Unique fixed point at $(\lambda, v) = (1/2, 20)$, $(1/2, 512)$ (Zhang-Cui Section 18 exponential benchmark), $(3/5, 2)$ (co-directional asymmetry), and $(4/5, 1/2)$ (opposite-direction asymmetry: right movers simultaneously denser and faster).

### What Remains Open

Uniqueness remains open in the interior near-symmetric regimes not covered by Theorems 2-4, notably:
- Equal-speed Poisson ballistic annihilation ($s=1, v=1$) for $\lambda \in (3/10, 7/10) \setminus \{1/2\}$.
- Equal-density Poisson ballistic annihilation ($s=1, \lambda=1/2$) for $v \in (1/50, 50) \setminus \{1\}$ (other than certified points such as $v=20$).
- General unbounded non-Gamma atomless laws $\mu$ (such as heavy-tailed or bimodal laws with $\kappa = \infty$), where conditioning on $I=i$ can bias the gap distribution and where $X_i$ is not deterministically bounded below by $a i$.

---

## 2. Proof of Theorem 1 (Universal Structural Bounds and $H$-Moment Criterion)

**Theorem 1.** *Let $\mu$ be any atomless probability law on $(0, \infty)$, $\lambda \in (0, 1)$, and $v > 0$.*

*(a) (Universal Lipschitz and window bounds.) For every $\alpha \in [0, 1]$, $F_1'(\alpha) < 0 < F_2'(\alpha)$, and*
$$
|F'(\alpha)| \le \frac{3}{8} \quad (\text{a.e. on } [0, 1]), \qquad |F'(\alpha)| \le \frac{1}{4} \text{ when } \lambda = \frac{1}{2}.
$$
*All fixed points of $F$ lie in $I(\lambda) := [p_{\min}(\lambda), p_{\max}(\lambda)]$, where*
$$
p_{\min}(\lambda) = \max\left\{\frac{1}{4},\, \frac{2\lambda - 1}{2\lambda},\, \frac{1 - 2\lambda}{2(1-\lambda)}\right\},
\qquad
p_{\max}(\lambda) = \max\left\{\frac{\lambda}{1+\lambda},\, \frac{1-\lambda}{2-\lambda}\right\}.
$$
*If $\lambda \in (2/3, 1)$, then $I(\lambda) = [\frac{2\lambda-1}{2\lambda}, \frac{\lambda}{1+\lambda}]$, and $Y(1; p) < 1/2$, $l(p) < 1$ hold unconditionally for all $p \in [p_{\min}(\lambda), 1/2)$. If $\lambda \in (5/7, 1)$, then $l(p) < r(p)$ and $l(p) < p^{-1/2} - 1$ hold unconditionally on $I(\lambda)$.*

*(b) (Exact secant identity.) Suppose $p_1 < p_2$ are two fixed points of $F$ in $[1/4, 1/2)$ with $r(p_1) = r(p_2) = 1$ (automatic whenever $l(p_1), l(p_2) < 1$). Then*
$$
p_1 H(1; p_1) - p_2 H(1; p_2) = (\lambda + 1)(p_2 - p_1).
$$
*Dually, if $l(p_1) = l(p_2) = 1$, then $p_1 K(1; p_1) - p_2 K(1; p_2) = (2 - \lambda)(p_2 - p_1)$.*

*(c) (Zero-regularity-debt integral inequality.) Let $H'(1; p) := \sum_{i, j \text{ odd}} (i + j) h_{i, j}(p) = \mathbb{E}_p[(I+J)\mathbf{1}_{\{\tau_R < \tau_L < \infty\}}] \in [0, \infty]$, where $h_{i,j}(p) = \Pr_p(I = i, J = j, \tau_R < \tau_L)$, and let $H_{M_0}(p) := \sum_{i+j \le 2M_0} h_{i,j}(p)$ for any integer $M_0 \ge 0$ (with $H_0 \equiv 0$). If $0 < p_1 < p_2 < 1$ and there is a constant $B_{\max} < \infty$ such that*
$$
\frac{p}{1 - p} H'(1; p) - H_{M_0}(p) \le B_{\max} \qquad \text{for all } p \in [p_1, p_2],
$$
*then*
$$
p_1 H(1; p_1) - p_2 H(1; p_2) \le B_{\max}(p_2 - p_1).
$$
*Consequently, if all fixed points of $F$ lie in a closed interval $[p_a, p_b] \subset [1/4, 1/2)$ on which $l(p) < 1$ and $\sup_{p \in [p_a, p_b]} (\frac{p}{1-p} H'(1; p) - H_{M_0}(p)) < \lambda + 1$, then $p = F(p)$ has a **unique** solution in $(0, 1)$.*

*(d) (Exact $z \in (0, 1)$ generating-function moment inequality.) Whenever $l(p) < 1$, for every $z \in (0, 1)$ both $f'(z)$ and $H'(z)$ are finite and satisfy*
$$
f'(z) < \frac{l(1+l)}{z(1 - l)} + (1 + l)^2 p H'(z).
$$

### Proof of Theorem 1

**(a)** Direct differentiation gives
$$
F_1'(\alpha) = \frac{-(1 - \lambda)}{2(\lambda + 1 - \alpha)^2} < 0, \qquad
F_2'(\alpha) = \frac{\lambda}{2(1 - \lambda + \alpha)^2} > 0.
$$
By reflection symmetry $(\lambda, \alpha) \mapsto (1-\lambda, 1-\alpha)$, it suffices to bound $|F_1'(\alpha)|$ when $F_1(\alpha) \ge F_2(\alpha)$. Direct comparison shows $F_1(\alpha) = F_2(\alpha) = 1/4$ at $\alpha = 3\lambda - 1$.
- If $\lambda \ge 2/3$, then $F_1(\alpha) \ge F_1(1) = \frac{2\lambda-1}{2\lambda} \ge \frac{1}{4} \ge \frac{1-\lambda}{2-\lambda} = F_2(1) \ge F_2(\alpha)$ for all $\alpha \in [0, 1]$ (strictly for $\lambda > 2/3$). Since $\alpha \le 1$, $\lambda + 1 - \alpha \ge \lambda$, so $|F_1'(\alpha)| \le \frac{1-\lambda}{2\lambda^2} \le \frac{1/3}{8/9} = \frac{3}{8}$.
- If $1/3 < \lambda < 2/3$, then $F_1(\alpha) \ge F_2(\alpha) \iff \alpha \le 3\lambda - 1$, which implies $\lambda + 1 - \alpha \ge 2(1 - \lambda)$ and hence $|F_1'(\alpha)| \le \frac{1-\lambda}{8(1-\lambda)^2} = \frac{1}{8(1-\lambda)} < \frac{3}{8}$. At $\lambda = 1/2$, $\frac{1}{8(1-1/2)} = \frac{1}{4}$.
- If $\lambda \le 1/3$, then $F_2(\alpha) \ge F_1(\alpha)$ for all $\alpha \in [0, 1]$.

The window $I(\lambda)$ follows immediately from the monotonicity of $F_1$ and $F_2$ on $[0, 1]$. When $\lambda > 2/3$ and $p \ge p_{\min}(\lambda) = \frac{2\lambda-1}{2\lambda}$, if $Y(1; p) \ge 1/2$ then by the [ZC, Section 9] classification (valid for $p \ge 1/4$) we would have $l(p) = 1$ and $p \le F_2(\alpha) \le \frac{1-\lambda}{2-\lambda} < \frac{1}{4} < p_{\min}(\lambda)$, a contradiction. Hence $Y(1; p) < 1/2$ and $l(p) < 1$.

Now suppose $\lambda > 5/7$ and $p \in I(\lambda)$. If $l(p) \ge r(p)$, then first $p(1+r)^2 \le p(1+r)(1+l) \le 1$ gives $r \le p^{-1/2} - 1$, so $p r \le \sqrt{p} - p \le 1/4$ (since $\max_{t \ge 0}(t - t^2) = 1/4$). Second, $l \ge r$ implies $Y(1) \ge X(1)$ (as $x/(1+x)$ is increasing, $l < 1$ gives $Y(1) = l/(1+l)$, and $X(1) \ge r/(1+r)$ with equality for $r < 1$). Thus
$$
L + p H(1) = Y(1) \ge X(1) = R + p K(1) \implies p(H(1) - K(1)) \ge R - L = (2\lambda - 1)(1 - p).
$$
Since $H(1) - K(1) \le H(1) \le r l < r$, we get
$$
\frac{1}{4} \ge p r > (2\lambda - 1)(1 - p) \ge (2\lambda - 1)\left(1 - \frac{\lambda}{1+\lambda}\right) = \frac{2\lambda - 1}{1 + \lambda}.
$$
However, $\frac{2\lambda - 1}{1 + \lambda} > \frac{1}{4} \iff 8\lambda - 4 > 1 + \lambda \iff \lambda > 5/7$, a contradiction. Thus $l(p) < r(p)$ on $I(\lambda)$, and hence $p(1+l)^2 < p(1+r)(1+l) \le 1 \implies l(p) < p^{-1/2} - 1$.

**(b)** At any fixed point $p_k \in [1/4, 1/2)$ with $r(p_k) = 1$, the [ZC, Sections 8-9] fixed-point characterization gives $X(1; p_k) = 1/2$ and $2 p_k (1 + l(p_k)) = 1$, so $p_k r(p_k) l(p_k) = p_k l(p_k) = \frac{1}{2} - p_k$. Substituting $K(1) = r l - H(1)$ into $X(1) = \lambda(1 - p) + p K(1)$ yields
$$
\frac{1}{2} = \lambda(1 - p_k) + \frac{1}{2} - p_k - p_k H(1; p_k) \implies p_k H(1; p_k) = \lambda - (\lambda + 1) p_k.
$$
Subtracting the identity at $p_2$ from that at $p_1$ gives $p_1 H(1; p_1) - p_2 H(1; p_2) = (\lambda + 1)(p_2 - p_1)$. Reflection gives the $K$-identity.

**(c)** Fix odd $i, j \ge 1$. By finite-cone shielding ([ZC, Section 3]), the event $E_{i,j} = \{I = i, J = j, \tau_R < \tau_L\}$ depends only on the first $i$ sites on the left and the first $j$ sites on the right ($n = i + j$ sites in total). Conditioned on the $n$ gaps $\mathbf{x}$, $\Pr_p(E_{i,j} \mid \mathbf{x})$ is a finite sum over velocity words $w \in \{+1, 0, -v\}^n$ belonging to $E_{i,j}(\mathbf{x})$:
$$
\Pr_p(E_{i,j} \mid \mathbf{x}) = \sum_{w \in E_{i,j}(\mathbf{x})} p^{k_0(w)} (1-p)^{n - k_0(w)} \lambda^{k_+(w)} (1-\lambda)^{k_-(w)},
$$
where $k_0(w) \ge 0$ is the number of stationary particles in $w$. For each word $w$,
$$
\frac{d}{dp}\left[ p \cdot p^{k_0} (1-p)^{n - k_0} \right]
= \left( k_0 + 1 - \frac{p(n - k_0)}{1 - p} \right) p^{k_0} (1-p)^{n - k_0}
\ge \left( 1 - \frac{p n}{1 - p} \right) p^{k_0} (1-p)^{n - k_0}.
$$
Since there are at most $3^n$ words, integrating over $\mu^{\otimes n}$ commutes with $\frac{d}{dp}$ and yields
$$
\frac{d}{dp}[p \, h_{i,j}(p)] \ge h_{i,j}(p) - \frac{p}{1 - p}(i + j) h_{i,j}(p).
$$
For any integer $M \ge M_0$, $H_M(p) = \sum_{i+j \le 2M} h_{i,j}(p)$ is a finite polynomial in $p$. By the Fundamental Theorem of Calculus,
$$
p_1 H_M(p_1) - p_2 H_M(p_2)
= -\int_{p_1}^{p_2} \frac{d}{dp}[p H_M(p)] \, dp
\le \int_{p_1}^{p_2} \left( \frac{p}{1 - p} \sum_{i+j \le 2M} (i + j) h_{i,j}(p) - H_M(p) \right) dp.
$$
Since $H_M(p) \ge H_{M_0}(p)$ and $\sum_{i+j \le 2M} (i+j) h_{i,j}(p) \le H'(1; p)$, the integrand is bounded above by $B_{\max}$ for every $p \in [p_1, p_2]$ and every $M \ge M_0$. Hence
$$
p_1 H_M(p_1) - p_2 H_M(p_2) \le B_{\max}(p_2 - p_1) \qquad \text{for all } M \ge M_0.
$$
Letting $M \to \infty$ (since $H_M(p_k) \uparrow H(1; p_k)$) gives $p_1 H(1; p_1) - p_2 H(1; p_2) \le B_{\max}(p_2 - p_1)$. If $B_{\max} < \lambda + 1$ on $[p_a, p_b]$ and $l(p) < 1$ on $[p_a, p_b]$, then any two fixed points $p_1 < p_2$ lie in $[p_a, p_b]$, satisfy $r(p_1) = r(p_2) = 1$, and violate part (b). Existence of at least one fixed point ([ZC, Section 10]) then yields uniqueness.

**(d)** Since $f(z)$ and $H(z)$ are power series with nonnegative coefficients converging at $z = 1$ ($f(1) = l < 1$, $H(1) \le 1$), both $f'(z)$ and $H'(z)$ are finite for every $z \in (0, 1)$. Differentiating $f(z) = z[f(z)^2 + Y(z)(1 - f(z)^2)]$ with $Y(z) = L + p H(z)$ gives
$$
\Big( 1 - 2 z f(z)(1 - Y(z)) \Big) f'(z) = \frac{f(z)}{z} + z (1 - f(z)^2) p H'(z).
$$
By [ZC, Section 7], for $z \in (0, 1)$,
$$
Y(z) = \frac{f(z)}{1 + f(z)} + \left(\frac{1}{z} - 1\right) \frac{f(z)}{1 - f(z)^2} > \frac{f(z)}{1 + f(z)},
$$
so $1 - Y(z) < \frac{1}{1 + f(z)}$ and therefore
$$
1 - 2 z f(z)(1 - Y(z)) > 1 - \frac{2 f(z)}{1 + f(z)} = \frac{1 - f(z)}{1 + f(z)} > 0.
$$
Dividing by $1 - 2 z f(z)(1 - Y(z)) > \frac{1 - f(z)}{1 + f(z)}$ and using $0 < f(z) < l < 1$ and $z < 1$:
$$
f'(z) < \frac{f(z)(1 + f(z))}{z(1 - f(z))} + z (1 + f(z))^2 p H'(z) < \frac{l(1 + l)}{z(1 - l)} + (1 + l)^2 p H'(z). \qquad \square
$$

---

## 3. Proof of Theorem 2 and Corollary 2.1 (Bounded-Support Atomless Laws)

**Theorem 2.** *Let $\mu$ be any atomless probability law supported on $[a, b] \subset (0, \infty)$ with $\kappa := b/a \ge 1$. For every real $\lambda \in [1/2, 1)$ and every real $v > 0$ satisfying $v / \kappa \ge M_0(\lambda)$, where*
$$
M_0(\lambda) = \begin{cases}
23 & \lambda \in [1/2, 11/20], \\
11 & \lambda \in [11/20, 3/5], \\
7 & \lambda \in [3/5, 13/20], \\
5 & \lambda \in [13/20, 7/10], \\
3 & \lambda \in [7/10, 1),
\end{cases}
$$
*the equation $p = F(p)$ has a **unique** solution in $(0, 1)$. By reflection symmetry $(\lambda, v) \mapsto (1-\lambda, 1/v)$, the same holds for all $\lambda \in (0, 1/2]$ with $v \kappa \le 1 / M_0(1 - \lambda)$.*

### Proof of Theorem 2

Fix an odd integer $M \ge 3$ and suppose $v / \kappa \ge M$. On any realization of the event $\{I = i, J = j, \tau_R < \tau_L\}$, the deterministic support bounds $X_i \ge a i$ and $Y_j \le b j$ force
$$
a i \le X_i < \frac{Y_j}{v} \le \frac{b}{v} j \implies i < \frac{\kappa}{v} j \le \frac{j}{M}.
$$
In particular:
1. $h_{i, j}(p) = 0$ whenever $j \le M$ (since $i \ge 1$), and hence $H_m = [z^m] H(z) = 0$ for all even $m \le M + 1$.
2. Because $H_m = 0$ for $m \le M + 1$, the exact generating-function recurrences $D = z f(R - p H)$ and $f = z(L + p f^2 + p H) + D f$ reduce through degree $M$ to $f(z) \equiv z[L + (1-L) f(z)^2] \pmod{z^{M+2}}$ and $g(z) \equiv z[R + p g(z)^2 + (p+R) f(z) g(z)] \pmod{z^{M+2}}$ (compare [ZC, Section 12]). Therefore, for every odd $j \le M$, $f_j = c_j(L) := \frac{1}{(j+1)/2}\binom{j-1}{(j-1)/2} L^{(j+1)/2}(1-L)^{(j-1)/2}$, where $f_0(z) = \sum_{j \text{ odd}} c_j(L) z^j$ satisfies $f_0(1) = l_0 := \frac{L}{1-L}$ and $f_0'(1) = \frac{l_0(1+l_0)}{1-l_0}$ (for $L < 1/2$).
3. Summing $h_{i, j} \le \Pr(I = i, J = j) = g_i f_j$ over $i < j/M$ and $j > M$ yields
   $$
   H(1) \le r \sum_{j > M} f_j = r \left( l - \sum_{j \le M} c_j(L) \right).
   $$
4. **Ruling out $l \ge r$ (and hence $l = 1$):** For $\lambda \ge 1/2$ ($R \ge L$), if $l \ge r$, then $Y(1) \ge X(1)$ gives $2 p H(1) \ge (R - L) + p r l$. Combining with $H(1) \le r(l - S_M)$ (where $S_M := \sum_{j \le M} c_j(L)$) gives $p r(l - 2 S_M) \ge R - L \ge 0$, so $l \ge l_{\min} := 2 S_M + (R - L)/p$. If $l_{\min} > 1$, this is already impossible. Otherwise $p(1+r)(1+l) \le 1$ forces $r \le \frac{1}{p(1 + l_{\min})} - 1$, which is contradicted whenever the exact prefix $r_{\mathrm{lb}} = \sum_{j \le \min(M, 21)} g_j$ exceeds $\frac{1}{p(1 + l_{\min})} - 1$. Once $l < r$ is established, $l < 1$, $Y(1) = l/(1+l) < 1/2$, and $p(1+l)^2 < p(1+r)(1+l) \le 1 \implies l < p^{-1/2} - 1$.
5. **Self-consistent contraction for $H(1)$ and $l$:** Write $T_M(L) := l_0 - S_M = \sum_{j > M} c_j(L)$. Since $l = \frac{L + p H(1)}{1 - L - p H(1)}$,
   $$
   l - l_0 = \frac{p H(1)}{(1 - L)(1 - L - p H(1))}.
   $$
   Thus $H(1) \le \phi(H(1))$, where $\phi(h) := \frac{p h}{(1-L)(1-L-ph)} + T_M(L)$ is strictly convex on $[0, (1/2 - L)/p)$ with $\phi(0) = T_M(L) > 0$. We already have $H(1) \le h_{\mathrm{cap}} := (p^{-1/2} - 1) - S_M$. Whenever $\phi(h_{\mathrm{cap}}) < h_{\mathrm{cap}}$ (and $L + p h_{\mathrm{cap}} < 1/2$), strict convexity implies $\phi$ has a unique fixed point $h_* \in (0, h_{\mathrm{cap}})$ and $\phi(h) < h$ on $(h_*, h_{\mathrm{cap}}]$; therefore $H(1) \le h_*$ and iterating $h_{k+1} = \phi(h_k)$ from $h_0 = h_{\mathrm{cap}}$ produces a rigorous decreasing sequence of upper bounds $h_{\mathrm{ub}} \ge H(1)$ and $l_{\mathrm{ub}} = \frac{L + p h_{\mathrm{ub}}}{1 - L - p h_{\mathrm{ub}}} \ge l$. Notice that both $\frac{ph}{(1-L)(1-L-ph)}$ and $T_M(L)$ (since $c_{2k+1}(L)$ is strictly increasing in $L$ on $(0, 1/2)$) are strictly increasing in $(L, p)$, so evaluating $\phi$ at $(L_{\mathrm{hi}}, p_{\mathrm{hi}})$ gives a valid upper bound across an entire $(\lambda, p)$ cell.
6. **Self-consistent $z \uparrow 1^-$ bound on $H'(1)$:** For every $z \in (0, 1)$, since $i < j/M$ implies $i + j < (1 + 1/M) j$ and $z^{i+j-1} \le z^{j-1}$,
   $$
   H'(z) = \sum_{j > M} \sum_{i < j/M} (i + j) h_{i,j} z^{i+j-1}
   \le \left(1 + \frac{1}{M}\right) \left( f'(z) - \sum_{j \le M} j c_j(L) z^{j-1} \right).
   $$
   Substituting Theorem 1(d) (where both $f'(z)$ and $H'(z)$ are finite for $z \in (0, 1)$):
   $$
   \left(1 - \left(1 + \frac{1}{M}\right)(1 + l)^2 p\right) H'(z)
   \le \left(1 + \frac{1}{M}\right) \left( \frac{l(1+l)}{z(1-l)} - \sum_{j \le M} j c_j(L) z^{j-1} \right).
   $$
   Whenever the left-hand factor is strictly positive, dividing and letting $z \uparrow 1^-$ by Monotone Convergence gives
   $$
   H'(1) \le \frac{\left(1 + \frac{1}{M}\right) \left[ (g(l) - g(l_0)) + \sum_{j > M} j c_j(L) \right]}{1 - \left(1 + \frac{1}{M}\right)(1 + l)^2 p},
   \qquad g(x) := \frac{x(1+x)}{1-x}.
   $$
   Since $g'(x) = \frac{1 + 2x - x^2}{(1-x)^2}$ is strictly increasing on $(0, 1)$, $g(l) - g(l_0) \le g'(l_{\mathrm{ub}})(l - l_0) \le g'(l_{\mathrm{ub}}) \frac{p h_{\mathrm{ub}}}{(1-L)(1-L-p h_{\mathrm{ub}})}$.

In Check Group 2 of `verify_certificate.py`, outward-rounded 80-bit dyadic interval arithmetic verifies every step above (including $l < r$, strict contraction of $\phi$, positive denominator, and $\frac{p}{1-p} H'(1) < \lambda + 1$) across 1,184 continuous $(\lambda, p)$ cells covering **all real** $\lambda \in [1/2, 1)$ and $p \in I(\lambda)$ with the stated $M_0(\lambda)$. By Theorem 1(c), $p = F(p)$ has a unique solution in $(0, 1)$. $\square$

**Proof of Corollary 2.1.** For $\mu = \mathrm{Unif}[1, 2]$, $\kappa = 2$, so at $\lambda = 1/2, v = 512$ we have $v/\kappa = 256 \ge 23$. Uniqueness follows from Theorem 2. Running the same exact dyadic interval check at $M = 256$ over 20 cells covering $[1/4, 1/3]$ certifies $H(1; p) \le 1.480 \times 10^{-6}$ throughout $[1/4, 1/3]$. At the unique fixed point $p_*$, Theorem 1(b) gives $p_* = \frac{1}{3} - \frac{2}{3} p_* H(1; p_*)$; since $0 < p_* < 1/3$,
$$
0 < \frac{1}{3} - p_* < \frac{2}{9} H(1; p_*) \le 3.29 \times 10^{-7} < \frac{1}{2{,}000{,}000}. \qquad \square
$$

---

## 4. Proof of Theorem 3 (Closed-Form Universal Uniqueness for ALL Integer $\mathrm{Gamma}(s)$ Laws)

**Lemma 3.1 (Universal Poisson-Markov Bound).** *Let $\mu = \mathrm{Gamma}(s, \beta)$ for any integer $s \ge 1$ and scale $\beta > 0$. Then for every $i, j \ge 1$ and every $v > 0$,*
$$
i \cdot w_{i, j}(v, s) \le \frac{j}{v},
\qquad
(i + j) \cdot w_{i, j}(v, s) \le \left(1 + \frac{1}{v}\right) j,
$$
*where $w_{i, j}(v, s) = \Pr(X_i < Y_j / v)$ with independent $X_i \sim \mathrm{Gamma}(si, 1)$, $Y_j \sim \mathrm{Gamma}(sj, 1)$.*

*Proof.* By scale invariance we set $\beta = 1$. Let $(N(t))_{t \ge 0}$ be a rate-$1$ Poisson process independent of $Y_j \sim \mathrm{Gamma}(sj, 1)$. Because $X_i \sim \mathrm{Gamma}(si, 1)$ has the distribution of the $(si)$-th arrival time of $N$, the event $\{X_i < Y_j / v\}$ coincides in probability with $\{N(Y_j / v) \ge s i\}$. By Markov's inequality,
$$
s i \cdot w_{i, j}(v, s) = s i \cdot \Pr(N(Y_j / v) \ge s i) \le \mathbb{E}[N(Y_j / v)] = \mathbb{E}[Y_j / v] = \frac{s j}{v}.
$$
Dividing by $s$ yields $i \cdot w_{i, j}(v, s) \le j / v$, and adding $j \cdot w_{i, j}(v, s) \le j$ gives $(i + j) w_{i, j}(v, s) \le (1 + 1/v) j$. $\square$

**Theorem 3.** *Let $\mu$ be any $\mathrm{Gamma}(s, \beta)$ gap law with integer shape $s \ge 1$ and scale $\beta > 0$. Then $p = F(p)$ has a **unique** solution in $(0, 1)$ whenever $(\lambda, v)$ lies in any of the following regions (or their reflected duals $(\lambda, v) \mapsto (1-\lambda, 1/v)$):*
1. *$\lambda \in [23/25, 1)$ and $v \ge 4/5$ (in particular, equal speeds $v = 1$ for all integer $s \ge 1$),*
2. *$\lambda \in [9/10, 1)$ and $v \ge 11/10$,*
3. *$\lambda \in [19/20, 1)$ and $v \ge 3/5$.*

### Proof of Theorem 3

By scale invariance of the Gamma/Dirichlet decomposition ([HT, Theorem 5], [ZC, Section 17]), conditional on $\{I = i, J = j\}$ the distances $X_i, Y_j$ are independent with laws $\mathrm{Gamma}(si, \beta)$ and $\mathrm{Gamma}(sj, \beta)$, so $h_{i,j}(p) = g_i(p) f_j(p) w_{i,j}(v, s)$.

For $\lambda \ge 9/10 > 5/7$ and $p \in I(\lambda) = [\frac{2\lambda-1}{2\lambda}, \frac{\lambda}{1+\lambda}]$, Theorem 1(a) gives $l(p) < r(p)$ and $l(p) < p^{-1/2} - 1$ unconditionally. Moreover, $Y(1) = \frac{l}{1+l} = L + p H(1) \le L + p l$ rearranges to $p l^2 - R l + L \ge 0$ (using $1 - p - L = R$). Whenever the discriminant $\Delta = R^2 - 4 p L > 0$ and the larger root $r_2 = \frac{R + \sqrt{\Delta}}{2p}$ exceeds $p^{-1/2} - 1$, $l < p^{-1/2} - 1 < r_2$ forces $l \le r_1 = \frac{2L}{R + \sqrt{\Delta}}$.

Next, number the particles of the left half-line from the origin outward. The first coefficient is $g_1 = R$, independently of $\mu$ and $v$. For $I = 3$, particle 3 must have velocity $+1$. By the finite-cone property ([ZC, Section 3]), it suffices to consider particles 1, 2, and 3. Let $d_2$ be the gap between particles 1 and 2 and $d_3$ the gap between particles 2 and 3, and write the velocities of particles 1 and 2 as a pair.
- $(+1, \cdot)$: particle 1 reaches the origin first, so $I = 1$.
- $(0, +1)$ and $(-v, +1)$: particles 1 and 2 collide with each other, and particle 3 then reaches the origin. These cases always give $I = 3$ and have total probability $(p + L) R^2$.
- $(-v, 0)$: particle 1 reaches the stationary particle 2 at time $d_2 / v$, while particle 3 reaches particle 2 at time $d_3$. If $d_2 / v < d_3$, particles 1 and 2 annihilate and particle 3 reaches the origin. If $d_3 < d_2 / v$, particles 2 and 3 annihilate and particle 1 continues to the left. This case has probability $p R L q$, where
  $$
  q := \Pr(d_2 / v < d_3) \in [0, 1].
  $$
- $(0, 0)$, $(0, -v)$, and $(-v, -v)$: particle 3 collides with particle 2 and is annihilated, so $I \ne 3$. (In the last case particles 1 and 2 move left at the same speed and never meet.)

Hence, for every atomless gap law,
$$
g_3 = (p + L) R^2 + p R L q,
\qquad
g_3^{\mathrm{lo}} := (p + L) R^2 \le g_3 \le (p + L) R^2 + p R L =: g_3^{\mathrm{up}}.
$$
In general $g_3$ depends on $\mu$ and $v$; for exponential gaps, $q = v/(1+v)$. Let $r_3^{\mathrm{lo}} := R + g_3^{\mathrm{lo}} \le g_1 + g_3$ and $\overline{A}_3 := R + 3 g_3^{\mathrm{up}} \ge g_1 + 3 g_3$. For every $z \in (0, 1)$ and every odd $j \ge 1$, split $(i+j) g_i w_{i,j}$ into its two terms. The terms with factor $j$ sum to at most $j$, because $\sum_i g_i w_{i,j} \le 1$. For the terms with factor $i$, bound $w_{1,j}, w_{3,j} \le 1$ and apply Lemma 3.1 to every $i \ge 5$. Since $\sum_{i \ge 5} g_i \le 1 - r_3^{\mathrm{lo}}$,
$$
\begin{aligned}
\sum_{i \text{ odd}} (i + j) g_i w_{i, j}(v, s) z^i
&\le j + g_1 + 3 g_3 + \frac{j}{v} \sum_{i \ge 5} g_i \\
&\le \overline{A}_3 + C_{\mathrm{eff}} \, j,
\end{aligned}
$$
where $C_{\mathrm{eff}} := 1 + \frac{1 - r_3^{\mathrm{lo}}}{v}$. Multiplying by $f_j z^{j-1}$ and summing over odd $j \ge 1$:
$$
H'(z) \le \overline{A}_3 \frac{f(z)}{z} + C_{\mathrm{eff}} f'(z) \le \frac{\overline{A}_3 l}{z} + C_{\mathrm{eff}} f'(z).
$$
Substituting Theorem 1(d), solving for $H'(z)$ whenever $C_{\mathrm{eff}}(1 + l)^2 p < 1$, and taking $z \uparrow 1^-$ by Monotone Convergence yields
$$
H'(1) \le \frac{\overline{A}_3 l + C_{\mathrm{eff}} \frac{l(1+l)}{1-l}}{1 - C_{\mathrm{eff}}(1+l)^2 p}.
$$
Check Group 3 of `verify_certificate.py` certifies $l < r$, $\Delta > 0$, $r_2 > p^{-1/2} - 1$, $1 - C_{\mathrm{eff}}(1+l)^2 p > 0$, and $\frac{p}{1-p} H'(1) < \lambda + 1$ across 480 continuous $(\lambda, p)$ cells covering all three regions all the way to $\lambda = 1$ (with $v \ge v_{\min}$ monotonic in $C_{\mathrm{eff}}$). Theorem 1(c) completes the proof. $\square$

---

## 5. Proof of Theorem 4 (Two-Stage Exact Certificates for Exponential Gaps, $s = 1$)

**Theorem 4.** *Let $\mu = \mathrm{Exp}(\beta)$ ($s = 1$, Poisson point process on $\mathbb{R}$). Then $p = F(p)$ has a **unique** solution in $(0, 1)$ in all of the following cases:*
- *(4A — Equal speeds $v = 1$): For every real $\lambda \in (0, 3/10] \cup [7/10, 1)$.*
- *(4B — Equal densities $\lambda = 1/2$): For every real $v \in (0, 1/50] \cup [50, \infty)$.*
- *(4C — Concrete benchmarks): At $(\lambda, v) \in \{(1/2, 20),\, (1/2, 512),\, (3/5, 2),\, (4/5, 1/2)\}$, with the certified unique-root brackets recorded in `check_output.txt`.*

### Proof of Theorem 4

For $s = 1$, $w_{i,j}(v) = \sum_{h=i}^{i+j-1} \binom{i+j-1}{h} \frac{v^{i+j-1-h}}{(1+v)^{i+j-1}}$ is strictly decreasing in both $i$ and $v$. Given a finite odd cutoff $J_0$ and a parameter cell $\lambda \in [\lambda_1, \lambda_2]$, $p \in [p_1, p_2]$, $v \in [v_1, v_2]$ (with $v_2 = \infty$ allowed via $w_{\mathrm{lo}} = 0$), we compute outward-rounded 80-bit dyadic intervals for $f_j, g_i, H_m, K_m, D_m$ ($i, j \le J_0$) using the exact coupled recurrence ([ZC, Sections 4, 17]), clamping $D_m \ge 0$ (which is exact since $D_m$ is a probability).

For each cell we apply a **two-stage certificate**:
- **Stage 1 (Strict phase exclusion):** If $R + p \sum_{m \le J_0-1} K_m > 1/2$ on the cell, then $X(1) > 1/2$ and hence $p < F(p)$ (strict fluctuation `FLUCT`, no fixed point in the cell). If $2p(1 + \min(r_{J_0}, l_{J_0})) > 1$ on the cell (where $r_{J_0} = \sum_{i \le J_0} g_i$, $l_{J_0} = \sum_{j \le J_0} f_j$), then $p > F(p)$ (strict fixation `FIXAT`, no fixed point in the cell).
- **Stage 2 (Prefix-sharpened $H'(1)$ uniqueness bound, `UNIQ`):** On any cell not excluded by Stage 1, we bound:
  1. For each odd $j \le J_0$, $\sum_{i \text{ odd}} g_i w_{i,j} \le \sum_{i \le J_0} g_i w_{i,j} + (1 - r_{J_0}) w_{J_0+2, j} =: \overline{w}_j$, using monotonicity $w_{i,j} \le w_{J_0+2, j}$ for $i \ge J_0 + 2$. Here sums over $i$ and $j$ run over odd indices, and $r_{J_0}$ may be replaced by any certified lower bound $\underline{r}_{J_0}$ with $0 < \underline{r}_{J_0} \le r_{J_0} \le r$, as is done by the verifier; write $\rho$ for this certified value and use $\rho$ in place of $r_{J_0}$ in the definition of $\overline{w}_j$. Define
     $$
     S_{\neg H} := \sum_{j \le J_0} f_j \left(1 - \min(1, \overline{w}_j)\right),
     \qquad
     S_{\mathrm{excl}} := \sum_{j \le J_0} f_j \max\left(0,\, 1 - \frac{\overline{w}_j}{\rho}\right).
     $$
     For every odd $j$, $\sum_i g_i w_{i,j} \le r$. Therefore $\sum_i g_i w_{i,j} \le \min(1, \overline{w}_j)$ for $j \le J_0$, and summing against $f_j$ gives the contraction bound
     $$
     H(1) \le l - S_{\neg H}.
     $$
     Moreover, $\overline{w}_j = \rho \, (\overline{w}_j / \rho) \le r \, (\overline{w}_j / \rho)$, so for $j \le J_0$
     $$
     \sum_i g_i w_{i,j} \le r \min\left(1, \frac{\overline{w}_j}{\rho}\right) = r \left[1 - \max\left(0, 1 - \frac{\overline{w}_j}{\rho}\right)\right].
     $$
     For $j > J_0$ use $\sum_i g_i w_{i,j} \le r$. This gives the exclusion bound
     $$
     H(1) \le r \left(l - S_{\mathrm{excl}}\right).
     $$
  2. All cells of Check Group 4 have $\lambda \ge 1/2$, so $R \ge L$. If $l \ge r$, then $Y(1) \ge X(1)$: if $r < 1$, $X(1) = r/(1+r) \le l/(1+l) \le Y(1)$; if $r = 1$, then $l = 1$ and $X(1) = Y(1) = 1/2$ ([ZC, Section 8]). Since $K(1) = rl - H(1)$, this yields $2p H(1) \ge (R - L) + p r l$. Combining with the exclusion bound,
     $$
     p r \left(l - 2 S_{\mathrm{excl}}\right) \ge R - L \ge 0.
     $$
     The left factor $p r$ is positive and at most $p$, so $l - 2 S_{\mathrm{excl}} \ge 0$ and $l \ge l_{\min} := 2 S_{\mathrm{excl}} + (R - L)/p$. If $l_{\min} > 1$, this is impossible. Otherwise $p(1+r)(1+l) \le 1$ gives $r \le \frac{1}{p(1+l_{\min})} - 1$. Thus $l \ge r$ is ruled out when $r_{J_0} > \frac{1}{p(1 + l_{\min})} - 1$. Once $l < r$, we have $l < 1$, $l < p^{-1/2} - 1$, and $l = \frac{L + p H(1)}{1 - L - p H(1)}$. Starting from $h_0 = \max(0, p^{-1/2} - 1 - S_{\neg H})$, the contraction bound gives the iteration
     $$
     h_{k+1} = \max\left(0,\, \frac{L + p h_k}{1 - L - p h_k} - S_{\neg H}\right),
     $$
     as long as the computed value of $L + p h_k$ is below $1/2$. Each iterate is an upper bound on $H(1)$, giving upper bounds $h_{\mathrm{ub}} \ge H(1)$ and $l_{\mathrm{ub}} = \frac{L + p h_{\mathrm{ub}}}{1 - L - p h_{\mathrm{ub}}} \ge l$.
  3. For $H'(z)$ ($z \in (0, 1)$), set $C_{\mathrm{eff}} := 1 + \frac{1 - r_{J_0}}{v_1}$ and $A := \sum_{i \le J_0} i g_i$. For $j > J_0$, Lemma 3.1 gives $\sum_i (i+j) g_i w_{i,j} \le A + C_{\mathrm{eff}} j$. For $j \le J_0$, Lemma 3.1 and $w_{i,j} \le w_{J_0+2, j}$ ($i \ge J_0+2$) give
     $$
     \sum_{i \text{ odd}} (i + j) g_i w_{i,j} \le \sum_{i \le J_0} (i+j) g_i w_{i,j} + (1 - r_{J_0})\left(\frac{j}{v_1} + j w_{J_0+2, j}\right) =: T_j.
     $$
     Summing over all odd $j$, applying Theorem 1(d), solving for $H'(z)$ when $C_{\mathrm{eff}}(1+l_{\mathrm{ub}})^2 p < 1$, and taking $z \uparrow 1^-$ by Monotone Convergence yields
     $$
     H'(1) \le \frac{C_{\mathrm{eff}} \frac{l_{\mathrm{ub}}(1+l_{\mathrm{ub}})}{1-l_{\mathrm{ub}}} + A (l_{\mathrm{ub}} - l_{J_0})_+ - \sum_{j \le J_0} (C_{\mathrm{eff}} j - T_j) f_j}{1 - C_{\mathrm{eff}}(1+l_{\mathrm{ub}})^2 p}.
     $$
  4. Finally, we certify $\frac{p}{1-p} H'(1) - H_{J_0 - 1}(p) < \lambda + 1$.

In Check Group 4 of `verify_certificate.py`, we explicitly assert monotonic phase ordering `FLUCT -> UNIQ -> FIXAT` across every $p$-partition so that all Stage-2 (`UNIQ`) cells form a single contiguous interval $[p_a, p_b]$ containing all fixed points, flanked strictly by `FLUCT` below $p_a$ and `FIXAT` above $p_b$. All 2,264 cells pass, proving (4A) $\lambda \in [7/10, 23/25]$ at $v = 1$ (combining with Theorem 3 on $[23/25, 1)$ and reflection symmetry to cover $(0, 3/10] \cup [7/10, 1)$), (4B) $v \in [50, \infty)$ at $\lambda = 1/2$ (and $(0, 1/50]$ by symmetry), and (4C) the four concrete benchmarks. $\square$

---

## 6. References

- **[JL]** M. Junge and H. Lyu, *The phase structure of asymmetric ballistic annihilation*, Annals of Applied Probability 32 (2022), 3797-3816; [arXiv:1811.08378v10](https://arxiv.org/abs/1811.08378v10).
- **[HT]** J. Haslegrave and L. Tournier, *Combinatorial universality in three-speed ballistic annihilation*, in *In and Out of Equilibrium 3* (2021); [arXiv:2004.09119v1](https://arxiv.org/abs/2004.09119v1).
- **[ZC]** X. Zhang and Z. Cui, *One crossing in an asymmetric gas?*, supporting analysis for Physics Commons PC-91242 (#11094), pinned commit `63cf68602d8530ce6c0ae00ffc8ffe2bf4c1e8e2` (Dec 27, 2026).
