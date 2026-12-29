# RMPR 4.0.0-alpha.5 Research and Verification Log — PC-91231

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91231_work/`.
- **Source policy:** `literature_enabled` (standing owner defaults).

## Chronological Trajectory

1. **Startup & Literature Intake:**
   - Verified runtime identity via `activate.py --runtime-info` and initialized RMPR project `pc91231_work`.
   - Retrieved and inspected primary sources: Grinko, Yoshida, Murao, Ozols (arXiv:2510.07100v3, Tables 1--2 and Appendix B.1), Chen (arXiv:2610.12664v1, Theorems 1--4 and Secs. S4--S5), and Odake, Yoshida, Murao (PRL 135, 230603 / arXiv:2405.07625v4, Appendix B).

2. **Route A — Differential CP / Antisymmetric Response Analysis:**
   - Formulated the exact second-call Haar-averaged antisymmetric response $a_2$ as a linear functional $\frac{1}{2}(3 - \mathrm{Tr}(W_2^\top C^{(2)}))$ over 2-slot prefix combs.
   - Reduced $C^{(2)}$ by $\mathrm{U}(3) \times \mathrm{U}(3)$ symmetry to a 4-variable LP on $A^3_{1,1} \otimes \mathbb{C}[S_2]$, obtaining exact Weingarten coefficients $(1/3, -1/3, 1/12, 1/6)$ and proving the sharp bound $a_2 \ge 2/3$ (improving OYM's $1/4$ and raising $n \ge 5.25$ to $n \ge 17/3$).
   - Proved the sharper 1-preparation-call bound $a_2 \ge 7/8$ for the $(p=1, q=5)$ branch.
   - Tested the 3-slot prefix SDP via exact $\mathrm{U}(3) \times \mathrm{U}(3)$ reduction ($A^3_{2,1} \otimes \mathbb{C}[S_3]$): found $\min(a_2 + a_3) = 2/3$ with $a_3 = 0$, identifying a sharp structural barrier for prefix-only differential bounds.

3. **Route B — Exact Symmetry-Reduced Sequential Comb SDP & Orthogonal-Projection ADMM:**
   - Derived the exact rank-one factorization of $\Omega_{n,3}$ via Young's orthogonal form intertwiners $U^{(\lambda)}$ between $B_L$ and $B_R$, and confirmed exact agreement with Grinko et al. Table 2 for $n = 1, 2, 3, 4$.
   - Derived the exact one-pass Hilbert--Schmidt orthogonal projection $P_{\mathcal{A}_{\mathrm{comb}}}$ and $P_{\mathcal{L}_{\mathrm{comb}}}$ (verified idempotent and orthogonal to $10^{-12}$), and computed exact SDP dimensions up to $n = 6$ (81 blocks, max $900 \times 900$, $3{,}819{,}625$ symmetric variables, $739{,}769$ equality constraints).
   - Extracted exact closed-form primal and $\mathbb{Q}(\sqrt{2})$ dual certificates proving $F^*_{2,3} = 11/27$, and a compact 138-nonzero integer dual table for $n = 3$ certifying $F^*_{3,3} \le 5082161/8100000 < 628/1000$.

4. **Route C — Exact Parallel Transposition Spectral Formula:**
   - Reduced parallel $n$-call transposition by diagonal $S_n$ symmetry to $F^*_{\mathrm{par}}(n, 3) = \frac{1}{9}\lambda_{\max}(M_n^\top M_n)$.
   - Computed exact characteristic polynomial for $n = 6$: $(x-2)(x-1)^2(x^2-8x+13)(x^2-4x+1)$, proving $F^*_{\mathrm{par}}(6, 3) = \frac{4+\sqrt{3}}{9} < \frac{64}{100} < 1$ and $F^*_{\mathrm{par}}(n, 3) < 1$ for all finite $n \ge 1$.

5. **Exact Pure-Python Verification & Final Hygiene Audit:**
   - Authored standalone stdlib-only `verify_certificate.py` implementing exact arithmetic in $K = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ and exact $\mathrm{LDL}^\top$.
   - Verified `python3 -I -B verify_certificate.py` exits `0` (104/104 checks passed, including 5 adversarial negative controls and AST zero-float self-audit) and `python3 -I -B -O verify_certificate.py` exits `2`.

## 2026-12-29 — Revision 2

- Reviewed the three points in the maintainer's review of issue #12179. Earlier log entries above are retained as history; where they conflict with this entry, this revision supersedes them.
- Rechecked the one-preparation-call branch. Constructed an explicit circuit in which Call 1 receives half of a maximally entangled pair and Call 2 processes the output together with the stored data. It realizes the equality comb and gives $a_2=2/3$. Withdrew the branch-specific claims $a_2\ge 7/8$ and $a_3+\dots+a_6\le 1/8$. The earlier step $Q_k^{(1)}=\alpha_k I_3$ describes the data entering Call 1 directly.
- Opened arXiv:2109.08202v3 (Quintino and Ebler), arXiv:2408.11902v3 (Yoshida et al.), and arXiv:1707.08456v1 (Mozrzymas et al.). Rewrote Theorem 3 as a consequence of these results. Verified that the box-removal and box-addition conventions give identical Gram matrices.
- Opened the earlier accepted Physics Commons submission #11824 and its pinned proof. Credited it with the impossibility of exact six-call fixed-order transposition and separated the complementary results of this package.
- Updated the verifier: removed the check supporting the withdrawn claim, added 12 checks for the correction and the two parallel conventions, and replaced integer square roots from `math` with an exact integer routine. Result: 115/115 checks passed, including 8 negative controls; `python3 -O` exits 2.
