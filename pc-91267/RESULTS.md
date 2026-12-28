# PC-91267 Results Summary (Certified Partial Progress)

## Problem
Physics Commons **PC-91267** (Issue #11387): For smooth compactly supported moving-mirror displacements $f \in C_c^\infty(\mathbb{R};\mathbb{R})$ with $p(u) = u + f(u)$, $p'(u) > 0$, does equality of two-frequency Bogoliubov intensities $I_f(\omega, \nu) = I_{\tilde{f}}(\omega, \nu)$ for all $\omega, \nu > 0$ imply equality of emitted negative energy $N_f = N_{\tilde{f}}$?

## Proved Unconditional Theorems

All five theorems below hold unconditionally against **unrestricted** admissible rivals $\tilde{f}$ (no sparsity, multiplicity, or distinct-lag assumptions on $\tilde{f}$):

1. **Theorem 1 (Known-Endpoints Unique Peeling & Convex-Hull Antipodal Vertices):**
   For any admissible 2D layer measures $W, \widetilde{W}$ with $W W^* = \widetilde{W} \widetilde{W}^* = P$ and $A < B$, equality of the extreme layer $\widetilde{H}_A = w^c H_A$ (equivalently $\widetilde{H}_B = w^c H_B$) forces exact 2D equality $\widetilde{W} = \delta_{(0, c)} * W$ for **arbitrary** $m$ and **arbitrary** multiplicities $m_A, m_B \ge 1$. Moreover, $P$ uniquely determines the difference polygon $K - K$ and the exact inverse slopes $(a(p_+(v)), a(p_-(v)))$ at every antipodal vertex pair of $\operatorname{conv}(\operatorname{supp}(W))$.

2. **Theorem 2 (Unique $x$-Endpoint Peeling — Arbitrary Repeated Extrema):**
   If at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ has distinct first and last inverse slopes $a_1 \neq a_m$ that do not recur in the interior ($a_\ell \notin \{a_1, a_m\}$ for $2 \le \ell \le m - 1$), then $\widetilde{W} = \delta_{(0, c)} * W$ (full 2D reconstruction up to $x$-translation) and $N_f = N_{\tilde{f}}$. This resolves arbitrarily many crossings even when both $\min a_\ell$ and $\max a_\ell$ repeat arbitrarily often in the interior.

3. **Theorem 3 (Complete Three-Level Uniqueness — Arbitrary Multiplicities):**
   If at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ takes at most $3$ distinct inverse-slope values ($|\{a_\ell\}| \le 3$, arbitrary multiplicities and arbitrarily many crossings), then $\pi_1 \widetilde{W} = \pi_1 W$ and $N_f = N_{\tilde{f}}$. Covers all 2-level configurations (UFD + leading $w$-coefficient obstruction $B \neq A$), all symmetric 3-level configurations ($M = (A+B)/2$), all generic asymmetric 3-level configurations ($l < h$ obstruction), and all arithmetic $1/3$--$2/3$ 3-level configurations (Descartes' rule of signs + strict concavity of $\sqrt{x}$).

4. **Theorem 4 (Complete 10-Crossing Theorem: $m \le 5$):**
   If at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ has at most $5$ crossings ($m \le 5$, i.e. at most $10$ crossings total at that velocity level — improving the proposer's $6$-crossing theorem to $10$ crossings), then $\pi_1 \widetilde{W} = \pi_1 W$ and $N_f = N_{\tilde{f}}$.

5. **Theorem 5 (1D-vs-2D Separation Barrier & UFD Factor-Degree Obstructions):**
   - **Exact 1D + origin-mass non-uniqueness witness:** On $\{1, 16, 49, 64\}$, $W_1 = 32\sqrt{1}\,\delta_1 + 8\sqrt{49}\,\delta_{49} + 1\sqrt{64}\,\delta_{64}$ ($m = 41$) and $\widetilde{W}_1 = 8\sqrt{1}\,\delta_1 + 14\sqrt{16}\,\delta_{16} + 4\sqrt{64}\,\delta_{64}$ ($\tilde{m} = 26$) match $A = 1$, $B = 64$, $m_A m_B = 32$, total mass $96$, 2D origin mass $488$, and the entire 1D autocorrelation, yet cannot lift to 2D ($l = 7 \neq 32 = h$ on slice $z^{48}$). Thus genuine 2D $w$-structure is strictly necessary.
   - **UFD factor-degree obstructions:** In $W = F \cdot G$, $\widetilde{W} = \pm \delta_{(t,s)} F^* \cdot G$, if $\deg_z(F) = 0$, or $\deg_z(G) = 0$ (via the exact $\ell^2/\ell^1$ weight-coordinate lock ratio), or $|\operatorname{supp}_z(F)| = |\operatorname{supp}_z(G)| = 2$ (via $\alpha_+ \alpha_- \gamma_+ \gamma_- = A = A + \delta$), then $\pi_1 \widetilde{W} = \pi_1 W$.

## Exact Verification Certificate
- Verifier: `verify_certificate.py` (pure Python stdlib, exact $\mathbb{Q}(\sqrt{s})$ algebraic arithmetic + outward-rounded 96-bit dyadic rational intervals, zero floating-point operations).
- Result: **1,808 theorem checks + 10 adversarial negative controls = 1,818 exact checks** passing with exit code `0` under `python3 -I -B verify_certificate.py`; fails closed with exit code `2` under `python3 -I -B -O verify_certificate.py`.

## What Remains Open
Any hypothetical counterexample to the finite conjecture $W W^* = \widetilde{W} \widetilde{W}^* \implies \pi_1 W = \pi_1 \widetilde{W}$ (and hence to PC-91267) must simultaneously satisfy at a positive-measure set of regular velocity levels:
- at least $12$ crossings per level ($m \ge 6$ in both sign classes),
- at least $4$ distinct inverse slopes ($|S(W)| \ge 4$) in both sign classes,
- at least one repeated extreme slope ($\max(m_A, m_B) \ge 2$) in both sign classes,
- recurring $x$-endpoint slopes ($a_1 = a_m$ or $\{a_1, a_m\} \cap \{a_2, \dots, a_{m-1}\} \neq \emptyset$) in both sign classes, and
- a nontrivial 2D UFD factorization $W = F \cdot G$ with $\deg_z(F) > 0$, $\deg_z(G) > 0$, and $\max(|\operatorname{supp}_z(F)|, |\operatorname{supp}_z(G)|) \ge 3$.
