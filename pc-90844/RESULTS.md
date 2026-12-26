# PC-90844: Executive Summary of Results

**Problem:** Physics Commons **PC-90844** (Issue #6879) — *Do spin correlations decay exponentially in the exact two-hole ground state of the infinite-$U$ Hubbard model on the checkerboard lattice?* (Equivalent to uniform ordered pairs $(T_\uparrow, T_\downarrow)$ of edge-disjoint spanning trees of the even $L \times L$ torus $G_L$.)

**Status:** **Partial progress** — five self-contained unconditional theorems (Theorems 1–5) plus an Exact Conditional Reduction Theorem (Theorem 6). Neither the full exponential-decay Task nor the Milestone $\overline{C}(r) \to 0$ is settled unconditionally.

## Summary of Proved Theorems

1. **Theorem 1 (Quantum–Classical Equivalence, Tetrahedron Degree Law & Global Antiferromagnetic Identity):**
   - Self-contained proof of $\langle \mathbf{S}_e \cdot \mathbf{S}_f \rangle_L = \frac{3}{4}\mathbb{E}_L[s_e s_f]$, $E_0 = -8t$, and $\sum_{f \neq e} \langle \mathbf{S}_e \cdot \mathbf{S}_f \rangle_L = -\frac{3}{4}(1 - L^{-2})$.
   - Every vertex satisfies $\deg_{T_\sigma}(v) \in \{1, 2, 3\}$ and tetrahedron spin $S_v \in \{-2, -1, 0, +1, +2\}$.
   - **Exact Deterministic Identity:** $\sum_v \sum_{e \neq f \in \delta(v)} s_e s_f = -4 N_{2,2} - 8 + 2\mathbf{1}_{\mathrm{adj}(H)} \le -6$, yielding
     $$\bar{C}_L(1) = \frac{1}{3} C_L^{\parallel}(1) + \frac{2}{3} C_L^{\perp}(1) = -\frac{1}{3} p_{2,2}(L) - \frac{4 - p_{\mathrm{adj}}(L)}{6 L^2} < 0.$$

2. **Theorem 2 (Universal Cut-Perimeter Law, Slab Parseval Bound & Nematic Obstruction):**
   - For every non-empty proper $A \subsetneq V_L$: $|\sum_{e \in E(A)} s_e| \le \frac{1}{2}|\partial A| + |H \cap E(A)| - 2 \le \frac{1}{2}|\partial A|$.
   - Periodic slabs satisfy $|\sum_{e \in E(A_k)} s_e| \le L$ independently of $k$, yielding via Popoviciu + discrete Parseval:
     $$\sum_{m=1}^{L-1} \frac{S_L^{++}(2\pi m / L, 0)}{\sin^2(\pi m / L)} \le 2L^2, \qquad S_L^{++}(2\pi/L, 0) \le L^2 \sin^2(\pi/L) < \pi^2.$$
   - **Nematic Obstruction:** Explicit configurations $(T_\uparrow^0, T_\downarrow^0) \in \mathcal{P}_L$ satisfy the cut-perimeter law with $S_v = 0$ on $L^2 - 2L$ vertices yet have macroscopic nematic order $\mathcal{N}_L = (1 - L^{-1})^2 \to 1$, proving perimeter counting alone cannot establish $\overline{C}(r) \to 0$.

3. **Theorem 3 (Universal Hole-Pair Support & Two-Sided Partition-Function / Entropy Bounds):**
   - Every unordered edge pair $H = \{h_1, h_2\} \subset E_L$ has $\mathbb{P}_L(H = \{h_1, h_2\}) > 0$ (by Nash–Williams/Tutte + 4-edge-connectivity).
   - Via an explicit lexicographic Lyapunov arborescence family on $S = \{0, \dots, L-2\}^2 \setminus D$:
     $$L^2 \cdot 2^{L^2 - 3L + 3} \le Z_L \le \binom{L^2 + 1}{2} \tau_{\le 3}(G_L) < \binom{L^2 + 1}{2} \tau(G_L),$$
     yielding the exact thermodynamic entropy bracket
     $$\ln 2 \le \liminf_{L \to \infty} \frac{1}{L^2} \ln Z_L \le \limsup_{L \to \infty} \frac{1}{L^2} \ln Z_L \le \frac{4G}{\pi} \qquad (0.693 < \ln 2,\ \frac{4G}{\pi} < 1.167).$$

4. **Theorem 4 (Exact $\mathbb{Z}_2$-Homological Toroidal Duality):**
   - The homology map $h : \mathcal{Z}_1(T_\sigma^*; \mathbb{Z}_2) \to H_1(\mathbb{T}^2; \mathbb{Z}_2) \cong \mathbb{Z}_2^2$ is injective, forcing $b_1(T_\sigma^*) \in \{0, 1, 2\}$ and $c(T_\sigma^*) = b_1(T_\sigma^*) + 1 \in \{1, 2, 3\}$.
   - $T_{-\sigma}^* \cup H^* = E_L^* \setminus T_\sigma^*$ is always connected ($c = 1$) with $b_1 = 2$.

5. **Theorem 5 (Single-UST Determinantal Benchmark vs. Breakdown of Negative Correlation & Hole Repulsion):**
   - Single-UST projection $K_L = B^T L^+ B$ satisfies $\operatorname{Cov}_{\mathrm{UST}}(s_e^{(1)}, s_f^{(1)}) = -4 K_L(e, f)^2 \le 0$ for all $e \neq f$ (exact on $G_4$: $-289/2304$ at $r=1$, $-121/2304$ at $r=2$).
   - Exact rational enumeration on $K_5$ ($Z=1140$), $K_{4,4}$ ($Z=57600$), and $T_{3,3}$ ($Z=163944$) proves that the two-tree model **breaks pairwise negative correlation** ($+6/95$, $+1/60$, $+47/6831$, $+103/1863$) and exhibits **strict short-range hole-hole repulsion** ($P_{\mathrm{adj}} < P_{\mathrm{disj}}$ on all three graphs).

6. **Theorem 6 (Exact Conditional Reduction Theorem):**
   - **Milestone:** Existence of the infinite-volume limit $C^{\alpha\beta}(x)$ plus uniform $L^2$ structure-factor boundedness **(H-M)** implies $\sum_{r=1}^\infty \overline{C}(r)^2 \le \frac{9}{16} M^2 < \infty$, hence $\overline{C}(r) \to 0$.
   - **Full Task (Disproof):** Exponential decay implies holomorphic continuation of $S^{\alpha\beta}(\mathbf{q})$ to $|\operatorname{Im} q_1| + |\operatorname{Im} q_2| < \frac{1}{2\xi}$ and convergence of every radial moment $\sum_{r=1}^\infty r^{k+1} \overline{C}(r) < \infty$; any non-analyticity on $\mathbb{T}^2$ or divergence of any $k$-th moment (e.g. $k = 2$ for $r^{-4}$) disproves exponential decay.
   - **Full Task (Proof):** A uniform $L$-independent decay bound $|\mathbb{E}_L[s_e s_f]| \le A_0 e^{-\gamma d(e, f)}$ for $d(e, f) \le L/2$ implies $\overline{C}(r) \le \frac{3}{4} A_0 e^{-\gamma r}$.

## Verification Summary

| Command | Exit Code | Result |
|---|---|---|
| `python3 -I -B verify_certificate.py` | `0` | `16/16` positive checks + `12/12` negative controls passed in `28.345s` (`ALL_CHECKS_PASSED`) |
| `python3 -O -I -B verify_certificate.py` | `2` | Rejected by `-O` guard as required |
