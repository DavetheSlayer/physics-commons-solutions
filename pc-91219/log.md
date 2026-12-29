# Research Log — PC-91219 (Tethered Polymer Mixed Pulling Window)

## 1. Intake and Problem Audit
- Loaded `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- Read `/workspace/yang-mills/rmpr4/pc-91219_problem.md` and fetched the pinned proposer repository `DelicateNorman/polymer-mixed-window` at commit `ffe7497f8349e42fae37213cae1b4dc7e219f213` (`README.md`, `proof.md`, `certify.py`, `bridges.cpp`, `bridges.txt`, `log.md`).
- Opened and verified the referenced arXiv abstracts: Bradly et al. (2019) `1905.02489v3`, Janse van Rensburg & Whittington (2016) `1608.05724v4`, Beaton (2014) `1407.1917v2`, Jensen (2004) `cond-mat/0409381v2`, Couronne (2022) `2211.16146v2` (confirming $\mu \le 2.662343$), and Q. He (2025) `2508.01993v3`.
- Audited sections 3--11 of Zhang & Cui's `proof.md`: the thermodynamic reduction $a \in \mathcal{M}_t \iff t < T(g) := L(g)/L(2g)$ and equivalence of disconnection to $\exists\, 0 < g_1 < g_2: T(g_1) > T(g_2)$ are sound.

## 2. Exploratory Landscape and Key Discovery
- Ported `bridges.cpp` to C and wrote a fast C finite-memory automaton (`H = 10` and `H = 12`) to map $R(x)$, $T(g; \mu)$, and the critical threshold $\mu^*(x_1, x_2)$ across $x \in [1.05, 10.0]$.
- **Key discovery:** On $[1.8, 4.0]$, $R(x)$ is pinned to $10^{-5}$--$10^{-6}$ by length-24 bridges and memory-12 automata. At $\mu \approx 2.63816$, $T(g)$ has only a tiny dip of amplitude $\approx 4 \times 10^{-4}$ (from $\approx 0.4036$ near $x \approx 2.15$ to $\approx 0.40323$ near $x \approx 3.35$). As $\mu$ increases, the local maximum and minimum coalesce at an inflection point around $x \approx 2.75$--$2.80$ at $\mu_{\mathrm{inflection}} \approx 2.64347$.
- This revealed a fundamental obstruction: Couronne's published upper bound $\mu \le 2.662343$ lies far above $\mu_{\mathrm{inflection}} \approx 2.64347$, so NO two-point comparison in the dip region can succeed unconditionally without improving the upper bound on $\mu$ below $2.6445$.

## 3. Dead Ends and Pivots
- **Dead end 1 (Finite-width strip transfer matrix lower bounds):** Tested vertical-strip bridge transfer matrices of widths $W = 3, 4, 5$ (12, 30, 76 states). Even at $W = 5$, horizontal confinement entropy loss gave $R(2.7) \ge 4.144$ vs. true $4.346$, far too loose.
- **Pivot 1 (Pure-Python symmetry-reduced irreducible bridges + automata):** Exploiting exact East-West reflection symmetry cut both the irreducible bridge search and the $h$-memory automaton in half. Pure Python enumerated all $1{,}051{,}501$ irreducible bridges through $N = 20$ in ~1.2s and built the $h = 10$ automaton ($8{,}135$ states, $22{,}053$ edges) in 0.03s.
- **Bug caught during hostile cross-check:** Initial symmetry-reduced $h = 10$ edge builder skipped $d = W$ from the two pure-vertical states, giving $R(3) \le 4.6459$ instead of $4.6631$. Cross-checking against the unreduced C automaton immediately caught the missing 2 edges; fixing the edge generator to test all 4 continuations from every canonical $(h-1)$-state gave an exact 12-digit match with the unreduced automaton.
- **Dead end 2 (Naive cell monotonicity check):** Replacing $P(2g)$ by $P(2g_a)$ and $P(g)$ by $P(g_b)$ on cell $[g_a, g_b]$ lost $O(g_b - g_a)$ per cell, requiring hundreds of cells.
- **Pivot 2 (Affine convexity cell test + analytic tail):** Bounding $P(2g) - P(2g_a) \ge 2 P'_+(2g_a)(g - g_a)$ and $P(g) - P(g_a) \le P'_-(g_b)(g - g_a)$ yielded an affine lower bound checked at just the two endpoints (Lemma 1), cutting the cell count by ~10x. Combined with a 5-line analytic tail bound on $[\log 48, \infty)$ (Lemma 2), this yielded both Theorem 3A (unconditional monotonicity tail on $[\log 5, \infty)$) and Theorem 3B (continuum no-go at Couronne's bound on $[\log(14/5), \infty)$).
- **Dead end 3 (Initial 3-state wall-adsorption bound):** A 3-state matrix gave $e^{\kappa(a)} \le a + 2 + O(1/a)$ because an off-wall vertex could immediately step back down. Splitting off-wall into $B_U$ (just stepped up from wall, cannot step down) and $B_H$ (other off-wall) yielded the clean 4-state closed-form bound $e^{\kappa(a)} \le a + 6/(a - 2)$ for all $a \ge 4$, tightening the $t = 7/16$ onset from $58 < a_* < 67$ to $61.1 < a_* < 66.6$.
- **Citation hygiene check:** Replaced the unverified 7-digit Jensen value `2.625622` with the conservative published lower bound `2.625` explicitly cited in Zhang & Cui section 19, re-verified all checks, and confirmed every theorem passes cleanly.

## 4. Verification Log
- `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0` (~7.1s), all positive certificates, enumerator/automaton cross-checks, and 5/5 adversarial negative controls passed.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit code `2`.
- Removed all scratch C/Python files and binaries; verified clean 6-file UTF-8 package with zero tabs and zero guillemets.

## 5. 2026-12-28 — Revision 2

- Entries 1--4 above are retained as the history of the original submission. Their exploratory statements about a general inflection barrier and the impossibility of any two-point comparison in the dip region were not proved by the certificates; Revision 2 withdraws those general claims.
- Point 1 (fixed): added the upper limits on the trial parameter `nu` to Theorem 1(4), Lemmas 1 and 2, and Theorem 3B, consistent with the definition in Theorem 1(4). Reproduced the maintainer's example at `nu = 100`, `x = 9` and `x = 12`.
- Point 2 (weakened): restricted Theorem 3B to the seven-point grid and the ray `x >= 14/5`. Retained `(2.6428, 2.6445)` only for the threshold of the single pair `(27/10, 3)`.
- Point 3 (weakened): restated Theorem 3A(2) to say that `M_t intersect [6.75, inf)` has no internal hole. Certified the maintainer's trial counterexample at `nu = 2.626`. Did not use a sharper lower bound on `mu`.
- Reopened Couronné's arXiv:2211.16146v2 (bound `mu <= 2.662343`) and sections 3, 11, 18--20 of the pinned Zhang & Cui proof.
- Replaced `math.isqrt` with an integer Newton square root. `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` exited 0; all original positive certificates, 5/5 Revision 2 positive checks, and 10/10 negative controls passed. The optimized run exited 2.
