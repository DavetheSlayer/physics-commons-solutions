# RMPR4 Research and Verification Log — PC-90844

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Problem:** Physics Commons PC-90844 (Issue #6879) — spin correlations in the exact two-hole ground state of the infinite-$U$ Hubbard model on the $L \times L$ checkerboard torus ($L \ge 4$ even), equivalent to uniform ordered pairs $(T_\uparrow, T_\downarrow)$ of edge-disjoint spanning trees of $G_L$.
- **Date:** 2026-12-25 (America/Chicago)

## Stage 1: Problem Intake and Primary Source Verification
- Read full problem statement at `/workspace/yang-mills/rmpr4/pc-90844_problem.md`.
- Directly opened and verified primary arXiv abstracts/pages for the cited papers:
  - `arXiv:2408.03372` (Glittum et al., *Nat. Phys.* 21, 1211–1216, 2025),
  - `arXiv:2507.10471` (Zhang & Glittum, *SciPost Phys.* 20, 121, 2026),
  - `arXiv:math/0404048` (Burton & Pemantle, *Ann. Probab.* 21, 1329–1371, 1993),
  - `arXiv:0803.2618` (Fendley & Jacobsen, *J. Phys. A* 41, 215001, 2008).

## Stage 2: Structural Discovery and Adversarial Self-Checks
- **Exact Tetrahedron Identity (Theorem 1):** Derived $\sum_v \sum_{e \neq f \in \delta(v)} s_e s_f = -4 N_{2,2} - 8 + 2\mathbf{1}_{\mathrm{adj}(H)} \le -6$, giving $\bar{C}_L(1) = -\frac{1}{3} p_{2,2}(L) - \frac{4 - p_{\mathrm{adj}}(L)}{6L^2} < 0$. Verified exhaustively on $K_5$, $K_{4,4}$, and $T_{3,3}$.
- **Cut-Perimeter Law, Slab Parseval Bound & Nematic Obstruction (Theorem 2):** Generalized the $2k$ box bound to arbitrary $A \subsetneq V_L$ ($|\sum_{e \in E(A)} s_e| \le \frac{1}{2}|\partial A| + |H \cap E(A)| - 2$), derived the exact slab Parseval bound $\sum_{m=1}^{L-1} S_L^{++}(2\pi m / L, 0)/\sin^2(\pi m / L) \le 2L^2$, and discovered the exact nematic obstruction $(T_\uparrow^0, T_\downarrow^0)$ with $\mathcal{N}_L = (1 - L^{-1})^2 \to 1$.
  - *Hostile-audit catch #1:* Initially expected $S_v = 0$ on all $L(L-1)$ off-diagonal vertices of $(T_\uparrow^0, T_\downarrow^0)$; exact certificate check caught that the $2(L-1)$ adjacent-diagonal vertices $(x, x+1)$ and $(x+1, x)$ have $S_v = \pm 2$ and two hole endpoints have $S_v = \pm 1$, while all $L$ diagonal vertices have $S_v = 0$, giving the exact count $L^2 - 2L$.
- **Two-Sided Entropy Bracket (Theorem 3):**
  - *Hostile-audit catch #2:* Initial swap attempts using $e_R \leftrightarrow e_D$ failed because $T_2^0$ drains upward ($e_U$), isolating $\Delta = 1$ vertices; anti-diagonal swaps failed on a fraction of subsets due to mod-$L$ cycles on the anti-diagonal.
  - Resolved by constructing the exact lexicographic Lyapunov potential $\Phi_1(x, y) = (\mathbf{1}_{x \le y}, x+y)$ on $S = \{0, \dots, L-2\}^2 \setminus D$ ($|S| = (L-1)(L-2)$), proving $Z_L \ge L^2 \cdot 2^{L^2 - 3L + 3}$ and $\ln 2 \le \liminf \frac{1}{L^2}\ln Z_L \le \limsup \frac{1}{L^2}\ln Z_L \le \frac{4G}{\pi}$.
- **Toroidal $\mathbb{Z}_2$-Duality (Theorem 4):** Proved injectivity of $h : \mathcal{Z}_1(T_\sigma^*; \mathbb{Z}_2) \to H_1(\mathbb{T}^2; \mathbb{Z}_2) \cong \mathbb{Z}_2^2$, giving $b_1(T_\sigma^*) \in \{0, 1, 2\}$ and $c(E_L^* \setminus T_\sigma^*) = 1, b_1 = 2$. Exhaustively verified on all $163,944$ configurations of $T_{3,3}$.
- **Single-UST Benchmark vs. Breakdown of Negative Correlation (Theorem 5):** Verified exact rational transfer-impedance projection $K_4$ on $G_4$ ($\operatorname{Cov}_{\mathrm{UST}}(r=1) = -289/2304$, $\operatorname{Cov}_{\mathrm{UST}}(r=2) = -121/2304$) and proved breakdown of pairwise negative correlation ($+6/95, +1/60, +47/6831, +103/1863$) plus strict short-range hole-hole repulsion on $K_5$, $K_{4,4}$, and $T_{3,3}$.
- **Exact Conditional Reduction (Theorem 6):**
  - *Hostile-audit catch #3:* Caught that uniform $L^2$ boundedness **(H-M)** alone controls every subsequential thermodynamic limit $C^{\alpha\beta}(x)$ via Fatou's lemma, and requires existence of the infinite-volume limit (not just separate $\limsup$ at each $r$) to deduce $\sum_{r=1}^\infty \overline{C}(r)^2 \le \frac{9}{16} M^2 < \infty$. Stated Theorem 6(1) with exact hypotheses.

## Stage 3: Final Certification
- Ran `python3 -I -B verify_certificate.py`: exit code `0`, `16/16` positive checks + `12/12` adversarial negative controls passed in `28.345s`, printing `ALL_CHECKS_PASSED` with zero stderr/warnings.
- Ran `python3 -O -I -B verify_certificate.py`: exit code `2` (rejected by `-O` guard).
- Captured exact stdout to `check_output.txt` and verified clean 6-file deliverable directory.
