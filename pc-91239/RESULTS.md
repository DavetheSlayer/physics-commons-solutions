# PC-91239 Results Summary (Certified Partial Progress)

## Status
**Partial progress** on Physics Commons problem **PC-91239** (Issue #11046: *Can a layered planet save a fixed density contrast when sharing a tidal impulse?*).

## Proved Unconditional Theorems

1. **Theorem 1 (Exact Moment Identities, Variance Collapse, and Spectral Concentration):**
   - Exact algebraic identities for all $m \ge 1$: $M p = \frac{1}{2} f$, $\bar{\lambda} = \frac{2 p^T K p}{p^T f} \ge \lambda_* = \frac{4}{5}$ (strict for $m \ge 2$), and $\operatorname{Var}(\mu) + (\bar{\lambda} - \lambda_*)^2 = \frac{2 r_*^T M^{-1} r_*}{p^T f}$ with $r_* = K p - \lambda_* M p \ge 0$ entrywise.
   - For any feasible sequence with $\rho_1 \le S_n + C_0$, $\operatorname{Var}(\mu) = O(n^{-5/3})$ (a full $n^{-2/3}$ sharper than the naive $O(1/n)$ bound from $\bar{\lambda}$ and $\sum w_\lambda / \lambda$).
   - For any $\eta_n \gg n^{-1/3}$ (e.g. $\eta_n = n^{-1/4}$), $\sum_{|\lambda - \lambda_*| > \eta_n} w_\lambda = O(n^{-5/3}/\eta_n^2) = o(1/n)$, forcing at least $n$ distinct eigenvalues into $[\lambda_* - \eta_n, \lambda_* + \eta_n]$ with signed sum $\sum_{j=1}^n (\lambda_j - \lambda_*) \ge -O(n^{-2/3}/\eta_n) \to 0$.

2. **Theorem 2 (Asymptotic Collapse of the First-Order Jacobi Saving Mechanism):**
   - Exact bounds on the §8 perturbation weights: $\frac{5}{6} < \beta_1 < \cdots < \beta_{n-1}$ and $0 < \beta_i - \frac{5}{6} < \frac{2}{9 s_i} \le \frac{1}{3(n-i)}$, giving the uniform $\ell^2$ bound $\sum_{i=1}^{n-1}(\beta_i - \frac{5}{6})^2 < \frac{2}{9}$ (certified $< \frac{1}{20}$ up to $n = 100$).
   - By Schur--Horn and Cauchy--Schwarz, $\sum_{i=1}^{n-1} \beta_i a_i \ge \frac{5}{6}\sum_{j=1}^n \delta_j - \frac{\sqrt{2}}{3}\sqrt{\sum_{j=1}^n \delta_j^2}$, proving that the first-order asymmetric-splitting saving mechanism collapses at rate $O(n^{-1/3}) \to 0$.

3. **Theorem 3 (Exact Two-Layer Sharpness and Finite-Ratio Cluster Obstructions):**
   - Exact proof that for $m = 2$, both $\lambda_{\min}(T) \ge 4/5$ and $\max_\lambda w_\lambda \le 1/2$ force $d_1 > d(1) = S_2 - 1$ strictly ($A_2^{(m=2)} = B_2^{(m=2)}(4/5) = S_2$), via the exact positive polynomial $P(d, r) > 0$.
   - Exact algebraic proof that for every isolated 2-layer cluster ($s \ge 0$, $d_1, d_2 > 0$, $c \in (0, 1)$), $\lambda_{\max}(T_{\mathrm{cluster}}) < h(d_1 + d_2, s)$, certified by 38 strictly positive integer monomials for $A_{11}$ and 192 strictly positive integer monomials for $\det(h(D, s)M - K)$ under $c = 1/(1+w)$.
   - Exact no-resonant-cluster obstruction: $K = \lambda_* M$ is impossible for $k \ge 3$ ($K_{13} < 0 = M_{13}$), and for $k = 2$ requires $d_1 + d_2 > \frac{10}{9} + 2\sqrt{10 s/9} > 3.22 > S_3 - S_1$ at $s = 1$.

4. **Theorem 4 (Exact Recurrence Asymptotics & Certified Constant $C_*$):**
   - Exact single-step remainder $0 < r(s) < \frac{1}{100 s^2}$ with $s^2 r(s) \to \frac{8}{1125}$, telescoping remainder $0 < R(K, n) < \frac{3}{200(S_K - 2/3)}$, and certified 112-bit rational enclosure $C_* \in [0.28597197, 0.28604682]$.

5. **Theorem 5 (Deep-Interior $O(K^{-1/5})$ Trace Sharpness & Conditional Reduction):**
   - Proves that in the deep interior $\{\rho_i \ge S_K\}$, every $O(1)$ error in the proposer's trace analysis decays as $O(K^{-1/5})$, reducing $S_n - A_n \to 0$ unconditionally to the finite-contrast eigenvalue counting inequality $N(T; \lambda) \ge \ell \implies \rho_1 \ge S_\ell(\lambda)$.

## Exact Verifier Summary
- Script: `verify_certificate.py` (pure Python stdlib, 0 float literals/references, 112-bit dyadic rational intervals + exact $\mathbb{Q}$ linear algebra + exact sparse $\mathbb{Z}[\cdot]$ polynomial arithmetic).
- Result: **1,534 exact checks passed** (including **8/8 adversarial negative controls**), exit code `0` under `python3 -I -B`, fail-closed exit code `2` under `python3 -I -B -O`, runtime ~0.7s CPU.

## What Remains Open
- Proving (or disproving) the finite-contrast eigenvalue counting inequality $N(T; \lambda) \ge \ell \implies \rho_1 \ge S_\ell(\lambda)$ for arbitrary $m \ge \ell \ge 2$ (verified numerically across all tested $m \le 5$, $\ell \le 5$, and proved here for $m = 2$ and for the $\ell = 1$ isolated 2-layer case). Closing this single finite-contrast bridge immediately yields $S_n - A_n \to 0$ by Theorem 5.
