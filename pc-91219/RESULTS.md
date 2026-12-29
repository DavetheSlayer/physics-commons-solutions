# PC-91219 Results Summary

**Classification:** Partial progress (structural and monotonicity results, a restricted barrier for selected two-point comparisons, an improved conditional disconnection theorem, and a tightened $t = 7/16$ onset; the full disconnection question remains open).

## Main Results and Certificates (Revision 2)

1. **Theorem 1 (Thermodynamic Reduction and Monotonicity-in-$\mu$ Criterion):**
   Used the reduction of Zhang & Cui [ZC]: $a \in \mathcal{M}_t \iff t < T(g) := L(g)/L(2g)$ with $\mathcal{M}_t$ disconnected for some $t \in (0, 1/2) \iff \exists\, 0 < g_1 < g_2: T(g_1) > T(g_2)$, and proved that for every $0 < g_1 < g_2$, the numerator of $T(g_1; \nu) - T(g_2; \nu)$ is strictly decreasing in the trial connective constant $\nu$.

2. **Theorem 2 (Improved Conditional Disconnection — Pure-Python From-Scratch Certificate):**
   Using symmetry-reduced irreducible bridges of length $n \le 20$ ($1{,}051{,}501$ walks enumerated from scratch) and symmetry-reduced $h = 10$ finite-memory automata ($8{,}135$ states, $22{,}053$ edges) at $(x_1, x_2) = (27/10, 3)$:
   - $R(27/10) > 4.346111$, $R(729/100) \le 9.094131$, $R(3) \le 4.663117$, $R(9) > 10.832335$.
   - **$\mu \le 2.6428 \implies T(\log(27/10)) > 20023/49743 > T(\log 3) \implies \exists\, t \in (0, 1/2)$ with $\mathcal{M}_t$ disconnected.**
   - Improves Zhang & Cui's conditional threshold $\mu \le 2.6413$ by $+0.0015$ (closing $\sim 70\%$ of the gap to the seven-point grid ceiling $2.6445$), with zero external binaries and zero precomputed tables.
   - At the fixed pulling location $t = 48/119$, certifies $2.6372 \le \mu \le 2.6389 \implies \mathcal{M}_{48/119}$ disconnected.

3. **Theorem 3A (High-Field Monotonicity Tail):**
   Using an affine convexity-secant cell criterion (Lemma 1) and an analytic tail bound on $[\log 48, \infty)$ (Lemma 2):
   - **Elementary ($\mu \ge 1 + \sqrt{2}$):** $T(g)$ is strictly increasing on $[\log(19/2), \infty)$ (34 pure-$M/N$ cells).
   - **With Jensen ($\mu > 2.625$):** $T(g)$ is strictly increasing on $[\log 5, \infty)$ (7 cells with $N \le 20, h = 8$ plus 40 pure-$M/N$ cells), with $R(5) \le 6.7473$. Hence **for every $t \in (0, 1/2)$, $\mathcal{M}_t \cap [6.75, \infty)$ has no internal hole**: if $6.75 \le a_1 < a_2$ and $a_1 \in \mathcal{M}_t$, then $a_2 \in \mathcal{M}_t$. This does not exclude a hole following a member of $\mathcal{M}_t$ below $6.75$ and reaching into $[6.75, \infty)$; $\mu > 2.625$ alone is insufficient for that exclusion (see the trial counterexample at $\nu = 2.626$ in proof.md, Section 5.3).

4. **Theorem 3B (Restricted Inflection Barrier):**
   - **Seven-Point Grid Ceiling ($2.6445 \le \nu < R(2)$):** On the 7-point grid $\{2, 9/4, 5/2, 27/10, 29/10, 3, 7/2\}$, $T(\log x_k; \nu) < T(\log x_{k+1}; \nu)$ strictly.
   - **Continuum Monotonicity at Couronne's Bound ($2.662343 \le \nu < R(14/5)$):** $T(g; \nu)$ is strictly increasing on the ray $[\log(14/5), \infty)$ (79 cells with $N \le 20, h = 10/8$ plus 40 pure-$M/N$ cells plus Lemma 2).
   - **Restricted consequences:** For the single fixed pair $(27/10, 3)$, the two values of $T(\,\cdot\,; \nu)$ are equal at a unique $\nu_* \in (2.6428, 2.6445)$. Substituting Couronne's published bound $\mu \le 2.662343$ cannot certify a drop on these grid pairs or on this ray. No bracket or no-go result is claimed for other pairs in the dip region. A proof of $T(\log x_i) > T(\log x_j)$ at a pair $i<j$ from the 7-point grid implies $\mu < 2.6445$.

   Lemma 1 applies only to $e^c \le \nu' < R(e^{g_a})$ on each cell $[g_a, g_b]$, and Lemma 2 only to $12/5 \le \nu < R(48)$. The true $\mu$ satisfies all of these upper limits.

5. **Theorem 4 (Tightened Onset at $t = 7/16$):**
   - Proved the elementary 4-state wall-adsorption bound $a \le e^{\kappa(a)} \le a + \frac{6}{a - 2}$ for all $a \ge 4$ (improving $a + 2$ by a factor of $\sim 20$ near $a = 60$).
   - Combined with Theorem 3A, $\mu > 2.625$ [Jensen], and $\mu \le 2.662343$ [C], proved a unique onset on $a \ge 4$ at $t = 7/16$ with **$59.3 < x_* < 64.6$** and **$61.1 < a_* < 66.6$** (tightening Zhang & Cui's $58 < a_* < 67$ by $39\%$).

## Standalone Verification

- `verify_certificate.py` uses only Python stdlib (`fractions.Fraction`, `sys`), including its own integer square root, with zero floats, zero external binaries, and zero precomputed tables.
- `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` exits $0$ with all positive certificates, cross-checks, 5 additional Revision 2 positive checks, and 10/10 adversarial negative controls passing.
- `python3 -O verify_certificate.py` fails closed with exit code $2$.
