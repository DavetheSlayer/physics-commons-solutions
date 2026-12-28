# PC-91219 Results Summary

**Classification:** Partial progress (unconditional structural/monotonicity/no-go theorems + improved conditional disconnection theorem + tightened $t = 7/16$ onset; full unconditional disconnection remains open and is rigorously reduced to improving $\mu < 2.6445$).

## Main Theorems Proved and Certified

1. **Theorem 1 (Thermodynamic Reduction and Monotonicity-in-$\mu$ Criterion):**
   Verified the exact reduction $a \in \mathcal{M}_t \iff t < T(g) := L(g)/L(2g)$ with $\mathcal{M}_t$ disconnected for some $t \in (0, 1/2) \iff \exists\, 0 < g_1 < g_2: T(g_1) > T(g_2)$, and proved that for every $0 < g_1 < g_2$, the numerator of $T(g_1; \nu) - T(g_2; \nu)$ is strictly decreasing in the trial connective constant $\nu$.

2. **Theorem 2 (Improved Conditional Disconnection — Pure-Python From-Scratch Certificate):**
   Using symmetry-reduced irreducible bridges of length $n \le 20$ ($1{,}051{,}501$ walks enumerated from scratch) and symmetry-reduced $h = 10$ finite-memory automata ($8{,}135$ states, $22{,}053$ edges) at $(x_1, x_2) = (27/10, 3)$:
   - $R(27/10) > 4.346111$, $R(729/100) \le 9.094131$, $R(3) \le 4.663117$, $R(9) > 10.832335$.
   - **$\mu \le 2.6428 \implies T(\log(27/10)) > 20023/49743 > T(\log 3) \implies \exists\, t \in (0, 1/2)$ with $\mathcal{M}_t$ disconnected.**
   - Improves Zhang & Cui's conditional threshold $\mu \le 2.6413$ by $+0.0015$ (closing $\sim 70\%$ of the gap to the inflection ceiling), with zero external binaries and zero precomputed tables.
   - At the fixed pulling location $t = 48/119$, certifies $2.6372 \le \mu \le 2.6389 \implies \mathcal{M}_{48/119}$ disconnected.

3. **Theorem 3A (Unconditional High-Field Monotonicity Tail):**
   Using an affine convexity-secant cell criterion (Lemma 1) and an analytic tail bound on $[\log 48, \infty)$ (Lemma 2):
   - **Elementary ($\mu \ge 1 + \sqrt{2}$):** $T(g)$ is strictly increasing on $[\log(19/2), \infty)$ (34 pure-$M/N$ cells).
   - **With Jensen ($\mu > 2.625$):** $T(g)$ is strictly increasing on $[\log 5, \infty)$ (7 cells with $N \le 20, h = 8$ plus 40 pure-$M/N$ cells), with $R(5) \le 6.7473$. Hence **for every $t \in (0, 1/2)$, no mixed-window gap can exist above $a = 6.75$**.

4. **Theorem 3B (Inflection Barrier and No-Go Theorem):**
   - **Sharp Inflection Ceiling ($\nu \ge 2.6445$):** On the 7-point dip grid $\{2, 9/4, 5/2, 27/10, 29/10, 3, 7/2\}$, $T(\log x_k; \nu) < T(\log x_{k+1}; \nu)$ strictly for every $\nu \ge 2.6445$.
   - **Continuum No-Go at Couronne's Bound ($\nu \ge 2.662343$):** $T(g; \nu)$ is strictly increasing on the entire ray $[\log(14/5), \infty)$ (79 cells with $N \le 20, h = 10/8$ plus 40 pure-$M/N$ cells plus Lemma 2).
   - **Exact Conditional Reduction:** The inflection barrier for two-point comparisons in the dip region is bracketed in **$[2.6428, 2.6445]$**. Couronne's published bound $\mu \le 2.662343$ is structurally insufficient, and any unconditional proof of $T(g_1) > T(g_2)$ on the 7-point dip grid implies a new rigorous upper bound $\mu < 2.6445$.

5. **Theorem 4 (Tightened Unconditional Onset at $t = 7/16$):**
   - Proved the elementary 4-state wall-adsorption bound $a \le e^{\kappa(a)} \le a + \frac{6}{a - 2}$ for all $a \ge 4$ (improving $a + 2$ by a factor of $\sim 20$ near $a = 60$).
   - Combined with Theorem 3A, $\mu > 2.625$ [Jensen], and $\mu \le 2.662343$ [C], proved a unique onset on $a \ge 4$ at $t = 7/16$ with **$59.3 < x_* < 64.6$** and **$61.1 < a_* < 66.6$** (tightening Zhang & Cui's $58 < a_* < 67$ by $39\%$).

## Standalone Verification

- `verify_certificate.py` uses only Python stdlib (`fractions.Fraction`, `math.isqrt`, `sys`), zero floats, zero external binaries, and zero precomputed tables.
- `python3 -I -B verify_certificate.py > check_output.txt` exits `0` in ~7.1s with all positive certificates, cross-checks, and 5/5 adversarial negative controls passing.
- `python3 -I -B -O verify_certificate.py` fails closed with exit code `2`.
