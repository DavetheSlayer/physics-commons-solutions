# PC-91231 Technical Summary (Partial Progress)

## Status
**Partial progress** toward PC-91231 (*Can six forward calls transpose an unknown qutrit gate?*). Full unrestricted 6-call sequential feasibility remains open (its exact $\mathrm{U}(3) \times \mathrm{U}(3)$-reduced SDP has 81 PSD blocks up to $900 \times 900$, $3{,}819{,}625$ symmetric variables, and $739{,}769$ equality constraints). We establish three unconditional, machine-verified exact theorems that tighten the analytic differential lower bound, prove exact closed-form sequential fidelities and dual bounds for $n \le 3$, and prove exact 6-call parallel impossibility.

## Proved Theorems and Exact Constants

1. **Theorem 1 (Sharp Second-Call Antisymmetric Response Bound — improving Odake--Yoshida--Murao, PRL 2025):**
   - For every exact $n$-call qutrit transposition circuit, $\sum_{s=1}^n a_s = n - 4$, $a_1 = 1$, and
     $$a_2 \ge \frac{2}{3}$$
     (exact and sharp, strictly improving OYM's $a_2 \ge \frac{1}{4}$ and raising the 2-call analytic lower bound from $n \ge \frac{21}{4} = 5.25$ to $n \ge \frac{17}{3} = 5.\overline{6}$).
   - Forces the tight remaining budget $a_3 + a_4 + a_5 + a_6 \le \frac{1}{3}$ for any hypothetical 6-call circuit.
   - In the **one-preparation-call branch** $(p=1, q=5)$ singled out in PC-91231, $a_2 \ge \frac{7}{8}$ (sharp), forcing $a_3 + a_4 + a_5 + a_6 \le \frac{1}{8}$.
   - **Barrier diagnosis:** Over unconstrained 3-slot prefix combs, $\min(a_2 + a_3) = \frac{2}{3}$ (with $a_3 = 0$), showing prefix-only antisymmetric-response bounds cannot rule out $n = 6$ without coupling to the final $U^\top$ target.

2. **Theorem 2 (Exact Sequential Optima for $n = 1, 2$ and Certified Algebraic Dual Bound for $n = 3$):**
   - $F^*_{1,3} = \frac{2}{9}$ (exact primal and dual over $\mathbb{Q}$).
   - $F^*_{2,3} = \frac{11}{27}$ (**exact** closed-form primal over $\mathbb{Q}$ and exact dual over $\mathbb{Q}(\sqrt{2})$ with denominator $9$, upgrading the numerical $0.407407(3)$ of Grinko et al. [3, Table 2] to an exact theorem).
   - $F^*_{3,3} \le \frac{5082161}{8100000} < \frac{628}{1000} < 1$ (certified by a compact 138-nonzero integer table projected exactly onto $\mathcal{L}_{\mathrm{comb}}^\perp$ and verified strictly positive definite over $\mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ via exact $\mathrm{LDL}^\top$).

3. **Theorem 3 (Exact Parallel Transposition Spectral Formula and 6-Call Parallel Impossibility):**
   - $F^*_{\mathrm{par}}(n, 3) = \frac{1}{9}\lambda_{\max}(M_n^\top M_n) < 1$ for every finite $n \ge 1$.
   - For $n = 6$: $\det(x I_7 - M_6^\top M_6) = (x - 2)(x - 1)^2 (x^2 - 8x + 13)(x^2 - 4x + 1)$, so
     $$F^*_{\mathrm{par}}(6, 3) = \frac{4 + \sqrt{3}}{9} < \frac{64}{100} < 1,$$
     certified by exact rational characteristic polynomial evaluation and an explicit positive rational Collatz--Wielandt vector.

## Verification Summary
- Command: `python3 -I -B verify_certificate.py` -> **EXIT 0**, **104/104 exact checks passed** (including 5 adversarial negative controls and AST zero-float self-audit).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> **EXIT 2**.

## What Remains Open
- Deciding unrestricted sequential $n = 6$ ($F^*_{6,3} < 1$ vs. $F^*_{6,3} = 1$), either by constructing a compact certified dual certificate in $\mathcal{L}_{\mathrm{comb}}^\perp$ for the 81-block ($\le 900 \times 900$) SDP, by extending the exact closed-form orthogonal-projection ADMM solver to high precision on $n = 6$, or by a coupled differential/algebraic obstruction that combines $a_3 + a_4 + a_5 + a_6 \le \frac{1}{3}$ with the $U^\top$ target identity.
