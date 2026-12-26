# Partial Progress on PC-90898: Full-Regime Polynomial Transience Bounds, Persistent-Cube Obstructions, Absorbing-State Entropy, and Exact Non-Equilibrium Dynamics for the Higher-Dimensional Facilitated Exclusion Process

**Problem:** Physics Commons PC-90898 ([Issue #7729](https://github.com/OpenRSI-Foundation/physics-commons/issues/7729)), originating from Kim, Lee, and Seo (2026), *Facilitated Exclusion Process in Higher Dimensions: Recurrent Structure and Transient Dynamics*, [arXiv:2609.18885v1](https://arxiv.org/abs/2609.18885), Section 2.3, Remark 2.6, eq. (2.7).

**Status:** Rigorous **partial progress** (6 unconditional theorems + 1 Exact Conditional Reduction Theorem, backed by 18 exact rational/integer positive certificates and 12 adversarial negative controls in `verify_certificate.py`). In particular, **Theorem 1 completely closes the $[3/4, 1 - 2^{-d})$ density gap** in Kim, Lee, and Seo (2026) Theorem 2.5 for all $d \ge 3$ (even $N$), extending the $\Omega(N / \log N)$ transience-time lower bound to the entire intermediate regime $(1/2, 1 - 2^{-d})$. The full volume-exponential scaling $e^{c N^d}$ and the odd-$N$ super-poly-logarithmic lower bound remain open; Theorem 2 identifies the exact topological obstruction for odd $N$, and Theorem 7 isolates the minimal remaining dynamical input required for $e^{c N^d}$.

---

## 0. Model Setup and Notation

Fix an integer dimension $d \ge 2$ and torus side length $N \ge 3$. Let $\mathbb{T}_N^d = (\mathbb{Z}/N\mathbb{Z})^d = \{0, 1, \dots, N-1\}^d$ (with coordinate arithmetic modulo $N$), and let $\mathcal{V} = \{\pm \mathbf{e}_1, \dots, \pm \mathbf{e}_d\}$ be the $2d$ signed unit lattice vectors. On $\Sigma_N := \{0, 1\}^{\mathbb{T}_N^d}$, the **directional facilitated exclusion process (FEP)** $(\eta_t^N)_{t \ge 0}$ is the continuous-time Markov chain with infinitesimal generator
$$\mathcal{L}_N f(\eta) = \sum_{\mathbf{x} \in \mathbb{T}_N^d} \sum_{\mathbf{v} \in \mathcal{V}} \eta(\mathbf{x} - \mathbf{v})\, \eta(\mathbf{x})\, \bigl(1 - \eta(\mathbf{x} + \mathbf{v})\bigr)\, \bigl(f(\eta^{\mathbf{x}, \mathbf{x}+\mathbf{v}}) - f(\eta)\bigr),$$
where $\eta^{\mathbf{x}, \mathbf{y}}$ exchanges occupations at $\mathbf{x}$ and $\mathbf{y}$. Total particle number $|\eta| = \sum_{\mathbf{x} \in \mathbb{T}_N^d} \eta(\mathbf{x})$ is conserved, partitioning $\Sigma_N$ into sectors $\Sigma_{N, K} = \{\eta \in \Sigma_N : |\eta| = K\}$.

We write $\eta \rightsquigarrow \xi$ if a finite (possibly empty) sequence of legal jumps carries $\eta$ to $\xi$. Let $\Sigma_N^{\mathrm{abs}} := \{\eta \in \Sigma_N : \mathcal{L}_N f(\eta) = 0\; \forall f\}$ be the set of absorbing states, $\Sigma_N^{\mathrm{rec}}$ the union of all closed irreducible communicating classes (recurrent states), $\Sigma_N^{\mathrm{tr}} := \Sigma_N \setminus \Sigma_N^{\mathrm{rec}}$ the transient states, and
$$\tau_{\mathrm{tr}}^N := \inf\{t \ge 0 : \eta_t^N \in \Sigma_N^{\mathrm{rec}}\}$$
the transience time. For $\rho \in (0, 1)$, $\nu_\rho^N := \bigotimes_{\mathbf{x} \in \mathbb{T}_N^d} \mathrm{Bernoulli}(\rho)$, and $\rho_\star^{\mathrm{st}}(d) := 1 - 2^{-d}$. For $\mathbf{y} \in \mathbb{T}_N^{d-1}$, define the periodic $x_1$-line $L_{\mathbf{y}} := \{(x, \mathbf{y}) : x \in \mathbb{T}_N\}$ and its particle count $k_{\mathbf{y}}(\eta) := \sum_{x \in \mathbb{T}_N} \eta(x, \mathbf{y})$.

---

## 1. Theorem 1: Extension of the $\Omega(N / \log N)$ Transience-Time Lower Bound to the Entire Intermediate Regime $(1/2, 1 - 2^{-d})$ for All $d \ge 2$

Kim, Lee, and Seo (2026, Theorem 2.5 and Theorem 5.1) proved a super-poly-logarithmic lower bound $\tau_{\mathrm{tr}}^N > c N / \log N$ only for $\rho \in (1/2, 3/4)$ (even $N$), because their deterministic transience criterion (Lemma 5.4) operated on 2D slices and emptied the 2-coordinate even sublattice $\mathbb{H}_2 = \{\mathbf{x} : x_1, x_2 \text{ even}\}$ of density $1/4$. For $d \ge 3$, the entire interval $[3/4, 1 - 2^{-d})$ had no super-poly-logarithmic lower bound. We close this gap completely by introducing the full $d$-dimensional even sublattice $\mathbb{H}_d$ and a $2^{d-1}$-hypercube reverse-cascade construction.

### Theorem 1 (Full-$(1/2, 1 - 2^{-d})$ Transience Criterion and Quantitative Lower Bound)

Fix an integer $d \ge 2$ and an even integer $N \ge 4$. Define the full even sublattice and its vacant-sublattice configuration set
$$\mathbb{H}_d := \bigl\{\mathbf{x} \in \mathbb{T}_N^d : x_1, \dots, x_d \text{ are all even}\bigr\}, \qquad \Lambda_N^{(d)} := \bigl\{\eta \in \Sigma_N : \eta(\mathbf{z}) = 0 \text{ for all } \mathbf{z} \in \mathbb{H}_d\bigr\}.$$
Partition $\mathbb{T}_N^{d-1}$ into $(N/2)^{d-1}$ disjoint $2^{d-1}$-line blocks $B_{\mathbf{i}} := \prod_{m=2}^d \{2 i_m, 2 i_m + 1\}$ indexed by $\mathbf{i} = (i_2, \dots, i_d) \in \{0, \dots, N/2 - 1\}^{d-1}$.

**(a) Closedness and Hypercube-Cascade Deterministic Transience Criterion.**
1. $\Lambda_N^{(d)}$ is closed under $\mathcal{L}_N$: no legal jump from any $\xi \in \Lambda_N^{(d)}$ can enter $\mathbb{H}_d$.
2. Suppose $\eta \in \Sigma_N$ satisfies:
   - $k_{\mathbf{y}}(\eta) > N/2$ for every $\mathbf{y} \in \mathbb{T}_N^{d-1}$, and
   - $\sum_{\mathbf{y} \in B_{\mathbf{i}}} k_{\mathbf{y}}(\eta) \le \bigl(2^{d-1} - \tfrac{1}{2}\bigr) N = 2^{d-1}(1 - 2^{-d}) N$ for every block $B_{\mathbf{i}}$.

   (In particular, this holds whenever $\frac{1}{2} < \frac{k_{\mathbf{y}}(\eta)}{N} \le 1 - 2^{-d}$ for every $\mathbf{y} \in \mathbb{T}_N^{d-1}$.) Then $\eta \notin \Lambda_N^{(d)}$ and there exists an explicit finite sequence of legal jumps carrying $\eta$ into $\Lambda_N^{(d)}$. Consequently, **$\eta \notin \Sigma_N^{\mathrm{rec}}$**.

**(b) Quantitative Transience-Time Lower Bound Throughout $(1/2, 1 - 2^{-d})$.**
For every integer $d \ge 2$ and every $\rho \in (\tfrac{1}{2}, 1 - 2^{-d})$, set
$$\gamma_{d,\rho} := \frac{1}{2}\min\Bigl\{\rho - \frac{1}{2},\; 1 - 2^{-d} - \rho\Bigr\} > 0, \qquad c_{d,\rho} := \frac{\gamma_{d,\rho}^2}{(384 e)\, d(d+2)} > 0.$$
Then for all sufficiently large even $N$,
$$\mathbb{P}_{\nu_\rho}^N\!\left(\tau_{\mathrm{tr}}^N \le c_{d,\rho}\frac{N}{\log N}\right) \le N^{-4} + 2 N^{-3}.$$
In particular, $\lim_{N \to \infty,\, N \text{ even}} \mathbb{P}_{\nu_\rho}^N\bigl[\tau_{\mathrm{tr}}^N > c_{d,\rho} N / \log N\bigr] = 1$.

### Proof of Theorem 1

**Proof of (a)(1) (Closedness of $\Lambda_N^{(d)}$).**
Let $\xi \in \Lambda_N^{(d)}$ and suppose a jump $\mathbf{x} \to \mathbf{x} + \mathbf{v}$ enters $\mathbb{H}_d$, so $\mathbf{z} := \mathbf{x} + \mathbf{v} \in \mathbb{H}_d$. Since $N$ is even and $2\mathbf{v}$ shifts a single coordinate by $\pm 2 \equiv 0 \pmod 2$, the facilitator site $\mathbf{x} - \mathbf{v} = \mathbf{z} - 2\mathbf{v}$ also has all coordinates even, hence $\mathbf{x} - \mathbf{v} \in \mathbb{H}_d$. Therefore $\xi(\mathbf{x} - \mathbf{v}) = 0$, so the jump is illegal. Thus $\Lambda_N^{(d)}$ is closed under $\mathcal{L}_N$.

**Proof of (a)(2) (Hypercube Reverse-Cascade).**
Recall that on the 1D ring $\mathbb{T}_N$, for $N/2 < k < N$, the set $\mathcal{E}_{N, k}$ of configurations with $k$ particles and no two adjacent vacancies is the unique active recurrent class of the 1D FEP, reachable from any $k$-particle configuration on $\mathbb{T}_N$ by $\pm \mathbf{e}_1$ jumps, and irreducible under $\pm \mathbf{e}_1$ jumps (Blondel, Erignoux, Sasada, and Simon 2020; Kim, Lee, and Seo 2026, Lemma 5.3). In particular, from any state in $\mathcal{E}_{N, k}$ ($N/2 < k < N$), one can place a particle or a vacancy at any prescribed site $x_0 \in \mathbb{T}_N$ using only $\pm \mathbf{e}_1$ jumps; if $k = N$, every site already holds a particle.

First, on every line $L_{\mathbf{y}}$ with $N/2 < k_{\mathbf{y}}(\eta) < N$, apply $\pm \mathbf{e}_1$ jumps to bring $L_{\mathbf{y}}$ into $\mathcal{E}_{N, k_{\mathbf{y}}(\eta)}$. Full lines ($k_{\mathbf{y}} = N$) already have no adjacent vacancies.

Next, process the $(N/2)^{d-1}$ blocks $B_{\mathbf{i}}$ in any fixed order, maintaining the following **loop invariant** after each block is processed:
- For every already-processed block $B_{\mathbf{i}'}$, its $\mathbf{0}$-line $\mathbf{y}_{\mathbf{0}}' := (2i'_2, \dots, 2i'_d)$ has all $N/2$ even-$x_1$ sites vacant (so $B_{\mathbf{i}'} \cap \mathbb{H}_d$ is completely vacant), and every non-$\mathbf{0}$ line $\mathbf{y} \in B_{\mathbf{i}'} \setminus \{\mathbf{y}_{\mathbf{0}}'\}$ has particle count $k(\mathbf{y}) \in (N/2, N]$ and no adjacent vacancies.
- For every unprocessed block $B_{\mathbf{i}''}$, every line has its initial count $k(\mathbf{y}) \in (N/2, N]$ and no adjacent vacancies.

The invariant holds before the first block. Now fix the current block $B_{\mathbf{i}}$ with $\mathbf{0}$-line $\mathbf{y}_{\mathbf{0}} = (2i_2, \dots, 2i_d)$ and count $k_{\mathbf{0}} := k_{\mathbf{y}_{\mathbf{0}}}(\eta) \in (N/2, N]$. Set $b := k_{\mathbf{0}} - N/2 \in \{1, \dots, N/2\}$. If $k_{\mathbf{0}} < N$, rearrange $L_{\mathbf{y}_{\mathbf{0}}}$ horizontally (via $\pm \mathbf{e}_1$ jumps) so that all $N/2$ odd-$x_1$ sites and exactly $b$ even-$x_1$ sites are occupied (this target has no adjacent vacancies because every odd-$x_1$ site is occupied); if $k_{\mathbf{0}} = N$, all $N/2$ odd-$x_1$ and all $b = N/2$ even-$x_1$ sites are already occupied. Let $Q \subseteq \{0, 2, \dots, N-2\}$ be the set of $b$ occupied even-$x_1$ sites of $L_{\mathbf{y}_{\mathbf{0}}}$.

By the block-sum hypothesis, the total number of vacancies in the $2^{d-1} - 1$ non-$\mathbf{0}$ lines of $B_{\mathbf{i}}$ satisfies
$$\sum_{\mathbf{y} \in B_{\mathbf{i}} \setminus \{\mathbf{y}_{\mathbf{0}}\}} (N - k_{\mathbf{y}}) = (2^{d-1} - 1) N - \sum_{\mathbf{y} \in B_{\mathbf{i}}} k_{\mathbf{y}} + k_{\mathbf{0}} \ge (2^{d-1} - 1) N - \Bigl(2^{d-1} - \frac{1}{2}\Bigr) N + k_{\mathbf{0}} = k_{\mathbf{0}} - \frac{N}{2} = b = |Q|.$$

Now iterate over $x_0 \in Q$ one by one:
1. Pick any non-$\mathbf{0}$ line $\mathbf{v}_r \in B_{\mathbf{i}} \setminus \{\mathbf{y}_{\mathbf{0}}\}$ with current particle count $k(\mathbf{v}_r) < N$ (guaranteed to exist since total remaining vacancies in $B_{\mathbf{i}} \setminus \{\mathbf{y}_{\mathbf{0}}\}$ is at least the number of remaining elements of $Q$).
2. Write $\mathbf{v}_r - \mathbf{y}_{\mathbf{0}} = \sum_{j=1}^r \mathbf{e}_{m_j}$ with $2 \le m_1 < \dots < m_r \le d$ ($1 \le r \le d-1$), and define the monotone hypercube path $\mathbf{v}_0 := \mathbf{y}_{\mathbf{0}}$, $\mathbf{v}_j := \mathbf{v}_{j-1} + \mathbf{e}_{m_j}$ ($1 \le j \le r$), together with the $r$ facilitator lines $\mathbf{f}_j := \mathbf{v}_{j-1} - \mathbf{e}_{m_j}$ ($1 \le j \le r$).
3. **Disjointness and admissibility of lines:**
   - The lines $\mathbf{v}_0, \dots, \mathbf{v}_r \in B_{\mathbf{i}}$ are pairwise distinct (strictly increasing Hamming weight in $\{0, 1\}^{d-1}$).
   - For each $j \in \{1, \dots, r\}$, $(\mathbf{v}_{j-1})_{m_j} = 2i_{m_j}$, so $(\mathbf{f}_j)_{m_j} = 2i_{m_j} - 1 \pmod N$. Because $N \ge 4$ is even, $2i_{m_j} - 1 \notin \{2i_{m_j}, 2i_{m_j} + 1\} \pmod N$, so $\mathbf{f}_j \notin B_{\mathbf{i}}$.
   - For $j \ne j'$, $(\mathbf{f}_j)_{m_j} = 2i_{m_j} - 1 \notin \{2i_{m_j}, 2i_{m_j}+1\}$ whereas $(\mathbf{f}_{j'})_{m_j} \in \{2i_{m_j}, 2i_{m_j}+1\}$, so $\mathbf{f}_1, \dots, \mathbf{f}_r$ are pairwise distinct.
   - Because $(\mathbf{f}_j)_{m_j} \equiv 1 \pmod 2$, no $\mathbf{f}_j$ is the $\mathbf{0}$-line of any block $B_{\mathbf{i}'}$. By the loop invariant, every $\mathbf{f}_j$ has count in $(N/2, N]$ and no adjacent vacancies.
4. Independently apply $\pm \mathbf{e}_1$ rearrangements on the pairwise distinct lines $\mathbf{v}_1, \dots, \mathbf{v}_r, \mathbf{f}_1, \dots, \mathbf{f}_r$ (none of which equals $\mathbf{v}_0 = \mathbf{y}_{\mathbf{0}}$): place a vacancy at $(x_0, \mathbf{v}_r)$, a particle at $(x_0, \mathbf{v}_j)$ for $1 \le j \le r-1$, and a particle at $(x_0, \mathbf{f}_j)$ for $1 \le j \le r$.
5. Execute the $r$ legal jumps $(x_0, \mathbf{v}_{j-1}) \to (x_0, \mathbf{v}_j)$ (direction $+\mathbf{e}_{m_j}$, facilitated by $(x_0, \mathbf{f}_j) = 1$) in **reverse order** $j = r, r-1, \dots, 1$:
   - At $j = r$: $(x_0, \mathbf{v}_{r-1}) = 1$ jumps to $(x_0, \mathbf{v}_r) = 0$. Now $k(\mathbf{v}_r)$ increases by $1$ (preserving no adjacent vacancies) and $(x_0, \mathbf{v}_{r-1})$ becomes $0$.
   - At $j = r-1, \dots, 1$: $(x_0, \mathbf{v}_{j-1}) = 1$ jumps into the newly vacated $(x_0, \mathbf{v}_j) = 0$, **identically restoring** $L_{\mathbf{v}_j}$ to its pre-cascade configuration and setting $(x_0, \mathbf{v}_{j-1}) = 0$.

After all $b$ iterations over $x_0 \in Q$, the line $L_{\mathbf{y}_{\mathbf{0}}}$ has all even-$x_1$ sites vacant (so $B_{\mathbf{i}} \cap \mathbb{H}_d$ is empty), every non-$\mathbf{0}$ line of $B_{\mathbf{i}}$ has count in $(N/2, N]$ and no adjacent vacancies, and no other block's $\mathbf{0}$-line was touched. Thus the loop invariant is preserved.

After all $(N/2)^{d-1}$ blocks are processed, the terminal configuration $\xi$ satisfies $\xi \in \Lambda_N^{(d)}$. Since initially every $\mathbf{0}$-line had $k_{\mathbf{0}}(\eta) > N/2$ while having only $N/2$ odd-$x_1$ sites, $\eta$ had at least one occupied site in $\mathbb{H}_d$, so $\eta \notin \Lambda_N^{(d)}$. Because $\Lambda_N^{(d)}$ is closed under $\mathcal{L}_N$, $\xi \not\rightsquigarrow \eta$, proving $\eta \notin \Sigma_N^{\mathrm{rec}}$.

**Proof of (b) (Quantitative Transience Lower Bound).**
For every deterministic $t \ge 0$, almost surely $\{\tau_{\mathrm{tr}}^N \le t\} = \{\eta_t^N \in \Sigma_N^{\mathrm{rec}}\}$. By part (a), if $|k_{\mathbf{y}}(\eta_t^N)/N - \rho| < \gamma_{d,\rho}$ for every $\mathbf{y} \in \mathbb{T}_N^{d-1}$, then every line density lies strictly in $(1/2, 1 - 2^{-d})$, so $\eta_t^N \notin \Sigma_N^{\mathrm{rec}}$. Therefore
$$\{\tau_{\mathrm{tr}}^N \le t\} \subseteq \bigcup_{\mathbf{y} \in \mathbb{T}_N^{d-1}} \left\{\left|\frac{k_{\mathbf{y}}(\eta_t^N)}{N} - \rho\right| \ge \gamma_{d,\rho}\right\}.$$
By the graphical localization and greedy-coloring Hoeffding bound (Kim, Lee, and Seo 2026, Lemmas 5.6 and 5.7, which hold for every $d \ge 2$ and every $\rho \in (0, 1)$), for every integer $r \ge 1$ with $4r < N$ and $\delta := \exp((12 d e) t - r/2) \le \gamma_{d,\rho}/2$,
$$\mathbb{P}_{\nu_\rho}^N\!\left(\left|\frac{k_{\mathbf{y}}(\eta_t^N)}{N} - \rho\right| \ge \gamma_{d,\rho}\right) \le N \delta + 2 \exp\!\left(-\frac{\gamma_{d,\rho}^2 N}{2(4r + 1)}\right).$$
Taking a union bound over all $N^{d-1}$ lines and choosing $r_N(t) := \lceil (24 d e) t + 2(d+4) \log N \rceil$ at $t = t_N := c_{d,\rho} N / \log N$, we have $4 r_N(t_N) < N$, $\delta_N(t_N) \le N^{-(d+4)} \le \gamma_{d,\rho}/2$, and $4 r_N(t_N) + 1 \le (192 d e) c_{d,\rho} N / \log N$ for all sufficiently large even $N$. Substituting $c_{d,\rho} = \gamma_{d,\rho}^2 / ((384 e) d(d+2))$ yields
$$\mathbb{P}_{\nu_\rho}^N\!\left(\tau_{\mathrm{tr}}^N \le c_{d,\rho} \frac{N}{\log N}\right) \le N^d \cdot N^{-(d+4)} + 2 N^{d-1} \cdot N^{-(d+2)} = N^{-4} + 2 N^{-3}. \qquad \blacksquare$$

---

## 2. Theorem 2: Exact $2^d$-Cube Persistent-Occupancy Invariant, Monotone Lyapunov Functional, and Odd-$N$ Parity Obstruction

Why does the fixed-sublattice exit proof of Theorem 1 fail for odd $N$? We identify the exact structural mechanism: a deterministic $2^d$-cube persistence invariant that holds for **all** $d \ge 1$ and **all** $N \ge 3$ (even or odd).

### Theorem 2 (Persistent $2^d$-Cubes, Monotone Functional $M_0$, and Odd-$N$ Obstruction)

Fix any $d \ge 1$ and any $N \ge 3$ (even or odd). For each $\mathbf{a} \in \mathbb{T}_N^d$, define the unit $2^d$-cube $Q(\mathbf{a}) := \prod_{m=1}^d \{a_m, a_m + 1\} \subset \mathbb{T}_N^d$ and the occupied-cube event
$$\mathcal{O}_{Q(\mathbf{a})} := \left\{\eta \in \Sigma_N : \sum_{\mathbf{x} \in Q(\mathbf{a})} \eta(\mathbf{x}) \ge 1\right\}.$$
Define also the empty-cube count $M_0(\eta) := \bigl|\{\mathbf{a} \in \mathbb{T}_N^d : \eta|_{Q(\mathbf{a})} \equiv 0\}\bigr|$.

1. **Exact $2^d$-Cube Persistence:** For every $\mathbf{a} \in \mathbb{T}_N^d$, the set $\mathcal{O}_{Q(\mathbf{a})}$ is **closed** under $\mathcal{L}_N$.
2. **Deterministic Monotone Lyapunov Functional:** Along every legal sample path $(\eta_t^N)_{t \ge 0}$, $t \mapsto M_0(\eta_t^N)$ is monotonically non-increasing: $M_0(\eta_t^N) \le M_0(\eta_s^N)$ for all $t \ge s \ge 0$.
3. **Closedness and Unreachability for Odd $N$:** Let $N \ge 3$ be odd and set $\mathbb{H}_d^{\mathrm{odd}} := \{0, 2, 4, \dots, N-1\}^d$ (cardinality $((N+1)/2)^d$). Then
   $$\Lambda_N^{(d,\mathrm{odd})} := \bigl\{\eta \in \Sigma_N : \eta|_{\mathbb{H}_d^{\mathrm{odd}}} \equiv 0\bigr\}$$
   is **closed** under $\mathcal{L}_N$, yet $\{N-1, 0\}^d \subseteq \mathbb{H}_d^{\mathrm{odd}}$. Consequently, $\Lambda_N^{(d,\mathrm{odd})}$ is **strictly unreachable** from every $\eta \in \mathcal{O}_{\{N-1, 0\}^d}$ (which has probability $1 - (1 - \rho)^{2^d}$ under $\nu_\rho^N$).

### Proof of Theorem 2

**(1)** Suppose $\eta \in \mathcal{O}_{Q(\mathbf{a})}$ has exactly one particle in $Q(\mathbf{a})$, at $\mathbf{x} \in Q(\mathbf{a})$, and suppose a jump $\mathbf{x} \to \mathbf{x} + \mathbf{v}$ exits $Q(\mathbf{a})$, with $\mathbf{v} = \sigma \mathbf{e}_m$ ($\sigma \in \{\pm 1\}$). Since $x_m \in \{a_m, a_m+1\}$ and $x_m + \sigma \notin \{a_m, a_m+1\}$, we have either ($x_m = a_m + 1, \sigma = +1$) or ($x_m = a_m, \sigma = -1$). In both cases, $x_m - \sigma \in \{a_m, a_m + 1\} \setminus \{x_m\}$, while all other coordinates are unchanged; thus the facilitator $\mathbf{x} - \mathbf{v}$ lies in $Q(\mathbf{a}) \setminus \{\mathbf{x}\}$. Since $\mathbf{x}$ is the sole particle in $Q(\mathbf{a})$, $\eta(\mathbf{x} - \mathbf{v}) = 0$, so the jump is illegal. Hence no legal jump can empty $Q(\mathbf{a})$.

**(2)** By (1), the indicator $\mathbf{1}_{\{\eta|_{Q(\mathbf{a})} \equiv 0\}}$ can only transition from $1$ to $0$, never from $0$ to $1$. Summing over $\mathbf{a} \in \mathbb{T}_N^d$ yields $M_0(\eta_t^N) \le M_0(\eta_s^N)$ for all $t \ge s$.

**(3)** For odd $N \ge 3$, let $E_N := \{0, 2, 4, \dots, N-1\}$ and let $\xi \in \Lambda_N^{(d,\mathrm{odd})}$. Suppose a jump $\mathbf{x} \to \mathbf{x} + \mathbf{v} = \mathbf{z}$ enters $\mathbb{H}_d^{\mathrm{odd}} = E_N^d$, with $\mathbf{v} = \sigma \mathbf{e}_m$. For all $j \ne m$, $x_j = (\mathbf{x} - \mathbf{v})_j = z_j \in E_N$. In coordinate $m$:
- If $\sigma = +1$ and $z_m = 0$: then $x_m = N - 1 \in E_N$, so $\mathbf{x} \in E_N^d$ and $\xi(\mathbf{x}) = 0$ (no particle to jump).
- If $\sigma = +1$ and $z_m \in \{2, 4, \dots, N-1\}$: then $(\mathbf{x} - \mathbf{v})_m = z_m - 2 \in E_N$, so $\mathbf{x} - \mathbf{v} \in E_N^d$ and $\xi(\mathbf{x} - \mathbf{v}) = 0$ (no facilitator).
- If $\sigma = -1$ and $z_m = N - 1$: then $x_m = 0 \in E_N$, so $\mathbf{x} \in E_N^d$ and $\xi(\mathbf{x}) = 0$.
- If $\sigma = -1$ and $z_m \in \{0, 2, \dots, N-3\}$: then $(\mathbf{x} - \mathbf{v})_m = z_m + 2 \in E_N$, so $\mathbf{x} - \mathbf{v} \in E_N^d$ and $\xi(\mathbf{x} - \mathbf{v}) = 0$.

Hence $\Lambda_N^{(d,\mathrm{odd})}$ is closed under $\mathcal{L}_N$. Finally, since $0, N-1 \in E_N$, the $2^d$-cube $Q(N-1, \dots, N-1) = \{N-1, 0\}^d$ is a subset of $\mathbb{H}_d^{\mathrm{odd}}$, so $\Lambda_N^{(d,\mathrm{odd})} \cap \mathcal{O}_{\{N-1, 0\}^d} = \emptyset$. By (1), no configuration in $\mathcal{O}_{\{N-1, 0\}^d}$ can ever reach $\Lambda_N^{(d,\mathrm{odd})}$. Under $\nu_\rho^N$, $\nu_\rho^N(\mathcal{O}_{\{N-1,0\}^d}) = 1 - (1 - \rho)^{2^d}$. $\blacksquare$

*(Remark: Note that directionality is essential for Theorem 2; under isotropic facilitation, a perpendicular neighbor outside $Q(\mathbf{a})$ can facilitate the last particle out of $Q(\mathbf{a})$, as verified by negative control `N05`.)*

---

## 3. Theorem 3: Exact Line Characterization of Absorbing States and Sharp Maximum Absorbing Particle Number

### Theorem 3 (Exact Absorbing-State Characterization and Sharp Threshold $K_{\max}^{\mathrm{abs}}(N, d)$)

Fix any $d \ge 1$ and any $N \ge 3$.
1. **Exact Line Characterization:** A configuration $\eta \in \Sigma_N$ is absorbing ($\eta \in \Sigma_N^{\mathrm{abs}}$) **if and only if** every 1D coordinate ring of $\eta$ (along each of the $d$ coordinate axes) is either **completely full** (all $N$ sites occupied) or **particle-independent** (no two adjacent sites are both occupied).
2. **Sharp Maximum Absorbing Particle Number:** Every non-full absorbing configuration $\eta \in \Sigma_N^{\mathrm{abs}} \setminus \{\mathbf{1}\}$ contains at least $\lceil N/2 \rceil^d$ vacancies. Equivalently,
   $$K_{\max}^{\mathrm{abs}}(N, d) := \max\bigl\{|\eta| : \eta \in \Sigma_N^{\mathrm{abs}} \setminus \{\mathbf{1}\}\bigr\} = N^d - \left\lceil \frac{N}{2} \right\rceil^d = \begin{cases} (1 - 2^{-d}) N^d & (N \text{ even}), \\[4pt] N^d - \left(\dfrac{N+1}{2}\right)^d & (N \text{ odd}). \end{cases}$$
   In particular, $\Sigma_{N, K}^{\mathrm{abs}} = \emptyset$ for all $N^d - \lceil N/2 \rceil^d < K < N^d$, and the bound is sharp (attained by $\mathbf{1} - \mathbf{1}_{\mathbb{H}_d}$ for even $N$ and $\mathbf{1} - \mathbf{1}_{\mathbb{H}_d^{\mathrm{odd}}}$ for odd $N$).

### Proof of Theorem 3

**(1)** A legal jump along axis $m$ exists iff some 1D coordinate ring $L$ along axis $m$ contains three consecutive sites $(1, 1, 0)$ or $(0, 1, 1)$. On a circular binary string $L$ of length $N$, the patterns $(1, 1, 0)$ and $(0, 1, 1)$ are both absent iff either $L$ has no $0$ (completely full) or $L$ has no adjacent $(1, 1)$ (since any maximal run of $\ge 2$ ones on a non-full ring borders a zero at both ends).

**(2)** We prove by induction on $d \ge 1$ that every non-full absorbing configuration on $\mathbb{T}_N^d$ has at least $\lceil N/2 \rceil^d$ vacancies.
- *Base case ($d = 1$):* A non-full absorbing ring on $\mathbb{T}_N$ has no adjacent $1$s, hence at most $\lfloor N/2 \rfloor$ particles and at least $N - \lfloor N/2 \rfloor = \lceil N/2 \rceil$ vacancies.
- *Inductive step ($d \ge 2$):* Let $\eta \in \Sigma_N^{\mathrm{abs}} \setminus \{\mathbf{1}\}$ and pick a vacant site $\mathbf{z} = (z_1, \dots, z_d)$. The $x_d$-coordinate ring through $\mathbf{z}$ is non-full and absorbing, so by the $d = 1$ case it contains at least $\lceil N/2 \rceil$ vacant sites $(z_1, \dots, z_{d-1}, c)$ with distinct $c \in \mathbb{T}_N$. For each such $c$, the $(d-1)$-dimensional hyperplane slice $\eta|_{x_d = c}$ is a non-full absorbing configuration on $\mathbb{T}_N^{d-1}$ (since any $(d-1)$-dimensional legal jump would also be a $d$-dimensional legal jump). By the induction hypothesis, each such slice has at least $\lceil N/2 \rceil^{d-1}$ vacancies. Summing over the $\ge \lceil N/2 \rceil$ slices gives at least $\lceil N/2 \rceil^d$ vacancies.

Sharpness follows because $\mathbf{1} - \mathbf{1}_{\mathbb{H}_d}$ (even $N$) and $\mathbf{1} - \mathbf{1}_{\mathbb{H}_d^{\mathrm{odd}}}$ (odd $N$) have all coordinate rings either full or alternating with no adjacent $1$s, and have exactly $\lceil N/2 \rceil^d$ vacancies. $\blacksquare$

---

## 4. Theorem 4: Volume-Exponential Absorbing-State Entropy Bound and Exact $\rho = 2/3$ Crossover

### Theorem 4 (Exact Transfer-Matrix Formula and Volume-Exponential Decay of $\nu_\rho^N(\Sigma_N^{\mathrm{abs}})$)

Fix $d \ge 1$, $N \ge 3$, and $\rho \in (0, 1)$. Define the $2 \times 2$ transfer matrix
$$T_\rho := \begin{pmatrix} 1 - \rho & \rho \\ 1 - \rho & 0 \end{pmatrix},$$
whose Perron–Frobenius eigenvalue is
$$\lambda_+(\rho) := \frac{1 - \rho + \sqrt{(1 - \rho)(1 + 3\rho)}}{2}.$$
1. The exact Bernoulli probability that a single 1D ring $\mathbb{T}_N$ is absorbing is
   $$p_{\mathrm{abs}}^{(1)}(N, \rho) = \rho^N + \operatorname{Tr}(T_\rho^N) = \rho^N + \lambda_+(\rho)^N + \lambda_-(\rho)^N,$$
   where $\lambda_-(\rho) = \frac{1 - \rho - \sqrt{(1 - \rho)(1 + 3\rho)}}{2}$ satisfies $|\lambda_-(\rho)| < \lambda_+(\rho)$.
2. For every $\rho \in (0, 1)$, $\lambda_+(\rho) < 1$ strictly, and $\max\{\rho, \lambda_+(\rho)\}$ undergoes a sharp crossover at $\rho = 2/3$:
   $$\max\{\rho, \lambda_+(\rho)\} = \begin{cases} \lambda_+(\rho) & \text{if } \rho \in (0, 2/3], \\ \rho & \text{if } \rho \in [2/3, 1). \end{cases}$$
3. Consequently, for every $d \ge 1$, $N \ge 3$, and $\rho \in (0, 1)$,
   $$\nu_\rho^N\bigl(\Sigma_N^{\mathrm{abs}}\bigr) \le \bigl(p_{\mathrm{abs}}^{(1)}(N, \rho)\bigr)^{N^{d-1}} = \exp\bigl(-c_{\mathrm{abs}}(\rho)\, N^d + o(N^d)\bigr),$$
   with strictly positive volume-entropy rate $c_{\mathrm{abs}}(\rho) := -\log\max\{\rho, \lambda_+(\rho)\} > 0$.

### Proof of Theorem 4

**(1)** By Theorem 3(1) for $d = 1$, a ring on $\mathbb{T}_N$ is absorbing iff it is either all-$1$ (probability $\rho^N$) or has no adjacent $1$s. A binary ring with no adjacent $1$s corresponds to a closed walk of length $N$ on the 2-state graph $\{0, 1\}$ with allowed transitions $0 \to 0$ (weight $1 - \rho$), $0 \to 1$ (weight $\rho$), and $1 \to 0$ (weight $1 - \rho$), whose weighted adjacency matrix is $T_\rho$. Hence the total weight of all no-adjacent-$1$ rings is $\operatorname{Tr}(T_\rho^N) = \lambda_+(\rho)^N + \lambda_-(\rho)^N$, disjoint from the all-$1$ ring for $N \ge 3$.

**(2)** The characteristic polynomial of $T_\rho$ is $P_\rho(x) = x^2 - (1 - \rho) x - \rho(1 - \rho)$. Evaluating at $x = 1$ gives $P_\rho(1) = \rho^2 > 0$, while $P_\rho(0) = -\rho(1 - \rho) < 0$, so the unique positive root $\lambda_+(\rho)$ satisfies $0 < \lambda_+(\rho) < 1$ for every $\rho \in (0, 1)$. Evaluating at $x = \rho$ gives
$$P_\rho(\rho) = \rho^2 - (1 - \rho)\rho - \rho(1 - \rho) = \rho(3\rho - 2),$$
which is negative for $\rho < 2/3$ (so $\lambda_+(\rho) > \rho$), zero at $\rho = 2/3$ (so $\lambda_+(2/3) = 2/3$), and positive for $\rho > 2/3$ (so $\lambda_+(\rho) < \rho$).

**(3)** By Theorem 3(1), $\eta \in \Sigma_N^{\mathrm{abs}}$ implies that all $N^{d-1}$ disjoint $x_1$-lines $L_{\mathbf{y}}$ are 1D-absorbing. Under the product measure $\nu_\rho^N$, these $N^{d-1}$ lines are mutually independent, giving $\nu_\rho^N(\Sigma_N^{\mathrm{abs}}) \le (p_{\mathrm{abs}}^{(1)}(N, \rho))^{N^{d-1}}$. Since $|\lambda_-(\rho)| < \lambda_+(\rho)$, $p_{\mathrm{abs}}^{(1)}(N, \rho) \le 3\bigl(\max\{\rho, \lambda_+(\rho)\}\bigr)^N$, yielding the stated volume-exponential decay with rate $c_{\mathrm{abs}}(\rho) > 0$. $\blacksquare$

---

## 5. Theorem 5: Exact Reversibility Dichotomy — Global Reversibility at $N = 3$ vs. Non-Equilibrium Steady State (NESS) on $\Sigma_{4, 14}$

In dimension $d = 1$, every active recurrent class $\mathcal{E}_{N, K}$ ($N/2 < K < N$) is strictly reversible with uniform stationary distribution. In higher dimensions ($d \ge 2$), the directional FEP exhibits a sharp reversibility dichotomy depending on $N$:

### Theorem 5 (Exact $N = 3$ Reversibility & Zero Transience vs. $N = 4$ Non-Equilibrium Steady State)

**(a) Global Reversibility and Zero Transience at $N = 3$ (All $d \ge 1$).**
For every $d \ge 1$, on the side-length-$3$ torus $\mathbb{T}_3^d$, the directional FEP generator $\mathcal{L}_3$ is **symmetric** (reversible with respect to counting measure on every sector $\Sigma_{3, K}$). Consequently, every connected component of the transition graph is closed and irreducible, $\Sigma_3^{\mathrm{tr}} = \emptyset$, and $\tau_{\mathrm{tr}}^3 \equiv 0$ identically.

**(b) Exact Non-Equilibrium Steady State on $\Sigma_{4, 14}$ of $\mathbb{T}_4^2$.**
On $\mathbb{T}_4^2$ ($N = 4, d = 2$), the sector $\Sigma_{4, 14}$ ($K = 14$, two vacancies, $\binom{16}{2} = 120$ states) forms a **unique active recurrent class** partitioned into $5$ orbits under $\mathrm{Aut}(\mathbb{T}_4^2) = D_4 \ltimes (\mathbb{Z}/4\mathbb{Z})^2$, labeled by the unordered torus $L_1$-coordinate separation $(d_1, d_2) \in \{(0,1), (0,2), (1,1), (1,2), (2,2)\}$ of the two vacancies, of sizes $(32, 16, 32, 32, 8)$. The lumped generator is
$$Q_{14} = \begin{pmatrix} -6 & 2 & 4 & 0 & 0 \\ 0 & -4 & 0 & 4 & 0 \\ 4 & 0 & -8 & 4 & 0 \\ 0 & 2 & 4 & -8 & 2 \\ 0 & 0 & 0 & 8 & -8 \end{pmatrix},$$
and the unique stationary distribution is **strictly non-uniform** and **strictly non-reversible**:
$$\pi_{\mathrm{orb}} = \left(\frac{2}{13},\; \frac{3}{13},\; \frac{3}{13},\; \frac{4}{13},\; \frac{1}{13}\right), \qquad \pi_{\mathrm{state}} = \left(\frac{1}{208},\; \frac{3}{208},\; \frac{3}{416},\; \frac{1}{104},\; \frac{1}{104}\right).$$
In particular:
1. Distance-$2$ collinear vacancy pairs $(0, 2)$ are **exactly $3$ times more likely** than adjacent vacancy pairs $(0, 1)$ ($\pi_{\max}/\pi_{\min} = 3$).
2. Despite completely symmetric jump rates and zero external driving, the steady state sustains a **strictly positive circulating probability current**
   $$J = \frac{4}{13}$$
   around the 4-orbit cycle $(0, 1) \to (0, 2) \to (1, 2) \to (1, 1) \to (0, 1)$, while the edge $(1, 2) \leftrightarrow (2, 2)$ carries zero net current.

### Proof of Theorem 5

**(a)** On $\mathbb{T}_3^d$, $2 \equiv -1 \pmod 3$, so $\mathbf{x} + 2\mathbf{v} = \mathbf{x} - \mathbf{v}$ for every $\mathbf{x} \in \mathbb{T}_3^d$ and $\mathbf{v} \in \mathcal{V}$. If $\eta \to \xi = \eta^{\mathbf{x}, \mathbf{x}+\mathbf{v}}$ is legal, then $\eta(\mathbf{x}-\mathbf{v}) = \eta(\mathbf{x}) = 1$ and $\eta(\mathbf{x}+\mathbf{v}) = 0$. In $\xi$, we have $\xi(\mathbf{x}+2\mathbf{v}) = \xi(\mathbf{x}-\mathbf{v}) = 1$, $\xi(\mathbf{x}+\mathbf{v}) = 1$, and $\xi(\mathbf{x}) = 0$, so the reverse jump $\mathbf{x}+\mathbf{v} \to \mathbf{x}$ (direction $-\mathbf{v}$) is also legal at rate $1$. Thus $\mathcal{L}_3$ is symmetric, every connected component is a closed recurrent class, and $\Sigma_3^{\mathrm{tr}} = \emptyset$.

**(b)** Because $\mathcal{L}_4$ commutes with $\mathrm{Aut}(\mathbb{T}_4^2)$, the dynamics lumps exactly onto the 5 vacancy-separation orbits. Direct enumeration of the legal transitions from one representative of each orbit produces $Q_{14}$ above (certified by `P15` in `verify_certificate.py`). Direct matrix multiplication verifies $\pi_{\mathrm{orb}} Q_{14} = \mathbf{0}$ and $\sum_i \pi_{\mathrm{orb}}(i) = 1$:
- Column 0: $-6(2/13) + 4(3/13) = 0$.
- Column 1: $2(2/13) - 4(3/13) + 2(4/13) = 0$.
- Column 2: $4(2/13) - 8(3/13) + 4(4/13) = 0$.
- Column 3: $4(3/13) + 4(3/13) - 8(4/13) + 8(1/13) = 0$.
- Column 4: $2(4/13) - 8(1/13) = 0$.

Dividing by orbit sizes $(32, 16, 32, 32, 8)$ yields $\pi_{\mathrm{state}}$ and $\pi_{\max}/\pi_{\min} = (3/208)/(1/208) = 3$. Computing the net steady-state currents $J_{ij} = \pi_{\mathrm{orb}}(i) Q_{14}(i, j) - \pi_{\mathrm{orb}}(j) Q_{14}(j, i)$ gives
$$J_{(0,1)\to(0,2)} = \frac{4}{13} - 0 = \frac{4}{13}, \quad J_{(0,2)\to(1,2)} = \frac{12}{13} - \frac{8}{13} = \frac{4}{13}, \quad J_{(1,2)\to(1,1)} = \frac{16}{13} - \frac{12}{13} = \frac{4}{13}, \quad J_{(1,1)\to(0,1)} = \frac{12}{13} - \frac{8}{13} = \frac{4}{13},$$
and $J_{(1,2)\to(2,2)} = \frac{8}{13} - \frac{8}{13} = 0$. $\blacksquare$

---

## 6. Theorem 6: Complete Exact State-Space Decomposition and Exact Rational Expected Transience Times on $\mathbb{T}_4^2$

### Theorem 6 (Exact $\mathbb{T}_4^2$ Decomposition and Intermediate-Regime Expected Transience Times)

On $\mathbb{T}_4^2$ ($V = 16$), across all $15$ non-trivial particle-number sectors $K = 1, \dots, 15$:
1. **Exact Structural Transition at $K = 12$ ($\rho = 3/4 = 1 - 2^{-2}$):** Every sector $K \le 12$ contains at least $4$ recurrent classes (multiple recurrent classes), whereas every sector $K \in \{13, 14, 15\}$ consists of a single active recurrent class comprising all $\binom{16}{K}$ states (zero transient states, non-reversible at $K = 13, 14$).
2. **Exact Intermediate-Regime Transient Fractions ($K = 8, 9, 10, 11, 12$):**
   - $K = 8$ ($\rho = 1/2$): $12{,}848/12{,}870$ transient ($99.83\%$), $22$ absorbing states, $0$ active classes.
   - $K = 9$ ($\rho = 9/16$): $11{,}280/11{,}440$ transient ($98.60\%$), $0$ absorbing states, $16$ active classes of size $10$.
   - $K = 10$ ($\rho = 5/8$): $7{,}992/8{,}008$ transient ($99.80\%$), $16$ absorbing states, $0$ active classes.
   - $K = 11$ ($\rho = 11/16$): $4{,}320/4{,}368$ transient ($98.90\%$), $0$ absorbing states, $4$ active classes of size $12$.
   - $K = 12$ ($\rho = 3/4$): $1{,}816/1{,}820$ transient ($99.78\%$), $4$ absorbing states (translates of $\eta_{\star 1}$), $0$ active classes.
3. **Exact Rational Expected Transience Times:** Solving the $\mathrm{Aut}(\mathbb{T}_4^2)$-lumped linear system $(-\mathcal{L}_{TT})\tau = \mathbf{1}$ exactly over $\mathbb{Q}$ yields exact rational uniform-sector expectations $\mathbb{E}_{\mathrm{unif}(K)}[\tau_{\mathrm{tr}}^4] \in \mathbb{Q}$ obeying the strict ordering
   $$\mathbb{E}_{\mathrm{unif}(12)}[\tau_{\mathrm{tr}}^4] > \mathbb{E}_{\mathrm{unif}(8)}[\tau_{\mathrm{tr}}^4] > \mathbb{E}_{\mathrm{unif}(10)}[\tau_{\mathrm{tr}}^4] > \mathbb{E}_{\mathrm{unif}(11)}[\tau_{\mathrm{tr}}^4] > \mathbb{E}_{\mathrm{unif}(9)}[\tau_{\mathrm{tr}}^4],$$
   with certified rational enclosures:
   - $K = 12$: $\mathbb{E}_{\mathrm{unif}(12)}[\tau_{\mathrm{tr}}^4] \in (\frac{1168}{100}, \frac{1169}{100})$ ($\approx 11.6813$), $\max_\eta \mathbb{E}_\eta[\tau_{\mathrm{tr}}^4] \in (\frac{1221}{100}, \frac{1222}{100})$ ($\approx 12.2156$).
   - $K = 11$: $\mathbb{E}_{\mathrm{unif}(11)}[\tau_{\mathrm{tr}}^4] \in (\frac{402}{100}, \frac{403}{100})$ ($\approx 4.0286$).
   - $K = 10$: $\mathbb{E}_{\mathrm{unif}(10)}[\tau_{\mathrm{tr}}^4] \in (\frac{996}{100}, \frac{997}{100})$ ($\approx 9.9621$).
   - $K = 9$: $\mathbb{E}_{\mathrm{unif}(9)}[\tau_{\mathrm{tr}}^4] \in (\frac{330}{100}, \frac{331}{100})$ ($\approx 3.3068$).
   - $K = 8$: $\mathbb{E}_{\mathrm{unif}(8)}[\tau_{\mathrm{tr}}^4] \in (\frac{1079}{100}, \frac{1080}{100})$ ($\approx 10.7932$).

### Proof of Theorem 6

By exact Tarjan SCC decomposition of all $2^{16} = 65{,}536$ states of $\mathbb{T}_4^2$ and exact $\mathrm{Aut}(\mathbb{T}_4^2)$-lumped rational Gaussian elimination over $\mathbb{Q}$ with zero-residual certification $(-\mathcal{L}_{TT})\tau - \mathbf{1} = \mathbf{0}$ (certified in `P12`–`P14` and negative control `N10` of `verify_certificate.py`). Because $\mathrm{Aut}(\mathbb{T}_4^2)$ commutes with $\mathcal{L}_4$ and preserves $\Sigma_4^{\mathrm{rec}}$, $\mathbb{E}_\eta[\tau_{\mathrm{tr}}^4]$ is constant on every $\mathrm{Aut}(\mathbb{T}_4^2)$-orbit, so the lumped linear system is algebraically exact. $\blacksquare$

---

## 7. Theorem 7: Exact Conditional Reduction Theorem for the Kim–Lee–Seo Volume-Exponential Conjecture

Why does Theorem 1(b) stall at $t_N = c_{d,\rho} N / \log N$ rather than reaching $e^{c N^d}$? Because the graphical light-cone radius $r_N(t) = \lceil (24 d e) t + 2(d+4)\log N \rceil$ must satisfy $4 r_N(t) < N$, which algebraically forces $t < N / (96 d e)$ (negative control `N12`). Yet our Theorem 1(a) deterministic transience set
$$\mathcal{D}_N(d) := \left\{\eta \in \Sigma_N : \frac{1}{2} < \frac{k_{\mathbf{y}}(\eta)}{N} < 1 - 2^{-d} \; \text{ for all } \mathbf{y} \in \mathbb{T}_N^{d-1}\right\}$$
is completely time-independent and satisfies $\mathcal{D}_N(d) \cap \Sigma_N^{\mathrm{rec}} = \emptyset$ for every even $N \ge 4$.

### Theorem 7 (Exact Conditional Reduction Theorem)

Fix an integer $d \ge 2$ and $\rho \in (\tfrac{1}{2}, 1 - 2^{-d})$.
1. **(Even-$N$ Reduction to Long-Time Line-Density Stability):** Suppose there exists $c = c(d, \rho) > 0$ such that at time $T_N := e^{c N^d}$, the time-$T_N$ marginal law satisfies
   $$\lim_{\substack{N \to \infty \\ N \text{ even}}} \mathbb{P}_{\nu_\rho}^N\bigl(\eta_{T_N}^N \notin \mathcal{D}_N(d)\bigr) = 0.$$
   Then $\lim_{N \to \infty,\, N \text{ even}} \mathbb{P}_{\nu_\rho}^N\bigl[\tau_{\mathrm{tr}}^N > e^{c N^d}\bigr] = 1$.
2. **(Equivalent Formulation via Single-Time Marginal):** Because $\Sigma_N^{\mathrm{rec}}$ is closed under $\mathcal{L}_N$, the event $\{\tau_{\mathrm{tr}}^N \le T_N\}$ equals $\{\eta_{T_N}^N \in \Sigma_N^{\mathrm{rec}}\}$ almost surely; hence one does **not** need a path-space union bound over $t \in [0, T_N]$—only a **single-time marginal** bound $\mathbb{P}_{\nu_\rho}^N(\eta_{T_N}^N \notin \mathcal{D}_N(d)) \to 0$ (or, more generally, $\mathbb{P}_{\nu_\rho}^N(\eta_{T_N}^N \in \Sigma_N^{\mathrm{rec}}) \to 0$) at $t = e^{c N^d}$.
3. **(Exact Remaining Bottlenecks for the Full Conjecture):** Settling the full Kim–Lee–Seo conjecture (eq. (2.7) of arXiv:2609.18885v1) reduces to two precisely isolated problems:
   - *(Dynamical bottleneck — bypassing the ballistic light cone):* Replacing the finite-speed localization of Lemma 5.6 (which limits $t < N/(96 d e)$) by a long-time dynamical stability or metastability/quasi-stationary estimate keeping $\eta_{T_N}^N \in \mathcal{D}_N(d)$ (or outside $\Sigma_N^{\mathrm{rec}}$) up to $T_N = e^{c N^d}$.
   - *(Odd-$N$ parity bottleneck):* Overcoming the Theorem 2(3) ${N-1, 0}^d$ persistent-cube obstruction to construct a deterministic transience criterion for odd $N$ that does not route into a fixed translate of $\Lambda_N^{(d,\mathrm{odd})}$.

### Proof of Theorem 7

For any $t \ge 0$, closedness of $\Sigma_N^{\mathrm{rec}}$ implies $\{\tau_{\mathrm{tr}}^N \le t\} = \{\eta_t^N \in \Sigma_N^{\mathrm{rec}}\}$ almost surely. For even $N \ge 4$, Theorem 1(a) gives $\mathcal{D}_N(d) \cap \Sigma_N^{\mathrm{rec}} = \emptyset$, hence $\{\eta_{T_N}^N \in \Sigma_N^{\mathrm{rec}}\} \subseteq \{\eta_{T_N}^N \notin \mathcal{D}_N(d)\}$. Taking $\mathbb{P}_{\nu_\rho}^N$ and passing to the complement gives $\mathbb{P}_{\nu_\rho}^N(\tau_{\mathrm{tr}}^N > T_N) \ge 1 - \mathbb{P}_{\nu_\rho}^N(\eta_{T_N}^N \notin \mathcal{D}_N(d)) \to 1$. $\blacksquare$
