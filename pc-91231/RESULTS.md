# PC-91231 Technical Summary (Partial Progress)

## Status
**Partial progress** toward PC-91231 (*Can six forward calls transpose an unknown qutrit gate?*). The earlier accepted submission [#11824](https://github.com/OpenRSI-Foundation/physics-commons/issues/11824) already shows that no deterministic fixed-order six-call circuit achieves exact qutrit transposition: its Theorem 1 gives $F^*_{6,3}\le 1999/2000<1$, and its Theorem 2 gives the exact minimum of seven calls. The six-call question is therefore settled by #11824.

This revision presents complementary results: a sharp second-call differential bound, exact certificates for small-$n$ sequential fidelities, and an exact evaluation of the known parallel formula for six calls. The parallel formula is a consequence of Quintino and Ebler [4], Yoshida et al. [5], and Mozrzymas et al. [6]. Reference numbers follow [proof.md](proof.md).

## Results and Exact Constants

1. **Theorem 1 (Sharp Second-Call Antisymmetric Response Bound — improving Odake--Yoshida--Murao, PRL 2025):**
   - For every exact $n$-call qutrit transposition circuit, $\sum_{s=1}^n a_s = n - 4$, $a_1 = 1$, and
     $$a_2 \ge \frac{2}{3}$$
     (sharp, improving OYM's $a_2 \ge \frac{1}{4}$ and raising their 2-call analytic lower bound from $n \ge \frac{21}{4} = 5.25$ to $n \ge \frac{17}{3} = 5.\overline{6}$).
   - Gives the conditional budget $a_3 + a_4 + a_5 + a_6 \le \frac{1}{3}$ for a hypothetical exact 6-call circuit. No such circuit exists, by #11824.
   - In the **one-preparation-call branch** $(p=1, q=5)$, the same bound $a_2\ge 2/3$ is sharp: an explicit circuit feeds Call 1 half of a maximally entangled pair, independently of the data, and attains $a_2=2/3$. The former branch-specific claims $a_2\ge 7/8$ and $a_3+\dots+a_6\le 1/8$ are withdrawn.
   - **Numerical observation:** Over unconstrained 3-slot prefix combs, a numerical SDP suggested $\min(a_2 + a_3) = \frac{2}{3}$ (with $a_3 = 0$). This observation is not certified here.

2. **Theorem 2 (Exact Sequential Optima for $n = 1, 2$ and Certified Algebraic Dual Bound for $n = 3$):**
   - $F^*_{1,3} = \frac{2}{9}$ (exact primal and dual over $\mathbb{Q}$).
   - $F^*_{2,3} = \frac{11}{27}$ (exact closed-form primal over $\mathbb{Q}$ and exact dual over $\mathbb{Q}(\sqrt{2})$ with denominator $9$, giving an exact certificate for the numerical $0.407407(3)$ of Grinko et al. [3, Table 2]).
   - $F^*_{3,3} \le \frac{5082161}{8100000} < \frac{628}{1000} < 1$ (certified by a compact 138-nonzero integer table projected exactly onto $\mathcal{L}_{\mathrm{comb}}^\perp$ and verified strictly positive definite over $\mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ via exact $\mathrm{LDL}^\top$).

3. **Theorem 3 (Parallel Transposition Spectral Formula, following [4, 5, 6], and its Evaluation at $n=6$):**
   - As a consequence of [4, Theorem 3], [5, Theorem 1 and Eq. (10)], and [6, Theorem 30], $F^*_{\mathrm{par}}(n, 3) = \frac{1}{9}\lambda_{\max}(M_n^\top M_n) < 1$ for every finite $n \ge 1$.
   - Evaluating this known formula for $n = 6$: $\det(x I_7 - M_6^\top M_6) = (x - 2)(x - 1)^2 (x^2 - 8x + 13)(x^2 - 4x + 1)$, so
     $$F^*_{\mathrm{par}}(6, 3) = \frac{4 + \sqrt{3}}{9} < \frac{64}{100} < 1,$$
     certified by exact rational characteristic polynomial evaluation and an explicit positive rational Collatz--Wielandt vector.

## What This Package Adds Relative to #11824
The proof in #11824 establishes impossibility and encloses fidelity optima. This package adds the sharp differential bound $a_2\ge 2/3$ and its preparation-call realization, exact certificates for $n=1,2,3$ sequential transposition, and the exact evaluation of the known parallel fidelity at $n=6$. Its impossibility statements for fewer calls and for parallel calls do not go beyond the impossibility result of #11824. The earlier SDP dimensions computed for the unrestricted six-call problem (81 PSD blocks up to $900\times 900$) are no longer needed to decide exact feasibility; #11824 gives a much smaller reduction.

## Verification Summary
- Command: `python3 -I -B verify_certificate.py` -> **EXIT 0**, **115/115 exact checks passed** (including 8 adversarial negative controls and AST zero-float self-audit).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> **EXIT 2**.
