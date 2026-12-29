# RMPR4-Alpha Research Log — PC-90850

- **Date:** 2026-12-25 (America/Chicago)
- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Problem:** OpenRSI Physics Commons `PC-90850` (Issue #7043): *Does a dense Bose crystal have exactly no condensate? Prove or disprove for the ground state of hard-disc bosons near close packing.*
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90850/`

## Chronological Research Trajectory

1. **Startup & Problem Ingestion:**
   - Verified `rmpr4-alpha` runtime via `scripts/activate.py --runtime-info` (`4.0.0-alpha.5`).
   - Read the complete problem statement at `/workspace/yang-mills/rmpr4/pc-90850_problem.md`, including exact torus geometry $(T_n, \Omega_n, H_n)$, order of limits ($n \to \infty$ at fixed $\varepsilon > 0$), Milestone ($c(\varepsilon) \le C_k \varepsilon^k$ for all $k \ge 1$), and Neumann contrast.

2. **Direct Literature Verification:**
   - Directly opened and verified all 10 cited primary references via web fetch: Penrose–Onsager (1956, APS abstract), Chang–Wang (arXiv:1009.4322), Prokof'ev–Svistunov (arXiv:cond-mat/0409472), Clark–Ceperley (arXiv:cond-mat/0512547), Biroli–Chamon–Zamponi (arXiv:0807.2458), Galli–Reatto (arXiv:0811.3598), Boninsegni–Prokof'ev (arXiv:1201.2227), Rossi–Salasnich (arXiv:1309.7326), Blanc–Lewin (arXiv:1504.01153), and Tasaki–Watanabe (arXiv:2105.10692).

3. **Dead Ends Audited and Rejected (RMPR4-Alpha Discipline):**
   - *Naive Faber–Krahn lower bound on $E_n(\varepsilon)$:* Tested whether Faber–Krahn on the $2N$-dimensional configuration space $\Omega_n$ yields an $O(N \varepsilon^{-2})$ lower bound on $E_n(\varepsilon)$. Caught immediately that when $\Omega_n$ is connected (for $n \ge C/\varepsilon$), its volume includes the $N!$ permutation factor, which cancels the factor of $N$ in $j_{N-1,1}^2 / R^2$ and yields only $O(\varepsilon^{-2})$ instead of $O(N \varepsilon^{-2})$. Rejected and omitted.
   - *Single-particle Voronoi scaling without neighbor separation:* Caught that $r_i(X) \ge R$ alone only guarantees $|V_i| \ge \frac{\pi}{4} R^2 < \frac{\sqrt{3}}{2} R^2$ unless pairwise hard-core separation between neighbors is used.
   - *Naive $K_+(a)$ radius bound on $T_2$:* Caught that bounding $\cos(\pi/6 - \theta) \ge \cos(\pi/6)$ over $r \in [1, 2a/\sqrt{3}]$ loses sharpness at $r = 2a/\sqrt{3}$; replaced with exact coordinate monotonicity in $(x, y)$ on the fundamental $1/6$ right triangle, proving the exact maximum $|u - C_+|^2 \le (a-1)^2 + a^2/3$.

4. **Breakthroughs and Proved Results:**
   - **Theorem 1 (Unconditional):** Used path-connectedness of the translation group $T_n$ and simplicity of the Dirichlet ground state on each connected component of $\Omega_n$ to prove that *every* symmetric ground state is strictly translation-invariant without assuming uniqueness or connectedness, establishing exact equivalence between $c(\varepsilon) = 0$ and absence of Penrose–Onsager BEC at all momenta.
   - **Theorem 2 (Unconditional):** Replaced the unit-disc covering of $A(X)$ in the problem statement by the Voronoi tessellation of $P = X \cup \{y_1, \dots, y_M\}$ together with a completely self-contained proof of Fejes Tóth's local Voronoi area bound $|V(p)| \ge \sqrt{3}/2$ via the exact polynomial cap-disjointness identity $\mathrm{LHS}^2 - \mathrm{RHS}^2 = 4(u + v + u^2 + uv + v^2) \ge 0$. This sharpens the best known unconditional bound by the exact factor $2\pi/\sqrt{3} \approx 3.6276$ to $f_0(\Psi) \le \varepsilon + (1-\varepsilon)/N$ ($c(\varepsilon) \le \varepsilon$), and a contracted slab witness certifies asymptotic sharpness of constant $1$.
   - **Theorem 3 (Unconditional):** Proved hard-core admissibility and disjointness of the hexagonal confining cells $R_m + H_\ell$ for all $n \ge 2, \varepsilon \in (0,1)$, and computed exact rational Rayleigh quotients on $H_1$ via exact polynomial integration over the fundamental $1/12$ right triangle: $C_{\rm hex}^{(0)} = 344974/15835 \approx 21.7855$ and $C_{\rm hex} = 1955793861/90781385 \approx 21.5440$, certifying the heuristic $\approx 21.5/\ell^2$ of `PC-90850` in exact rational arithmetic.
   - **Theorem 4 (Unconditional):** Proved exact exchange-connectivity threshold $n(a-1) > 4/\sqrt{3} - 1$ (all $N!$ lattice permutations in one component) and an explicit $n=2$ jamming obstruction for $0 < \varepsilon \le 51/676$ ($1 < a \le 26/25$) proving $\Omega_2(\varepsilon)$ has at least $6$ disconnected components.
   - **Theorem 5 & Theorem 6 (Unconditional + Conditional Reduction):** Established the Dirichlet torsional-rigidity / roomy-cavity decomposition bound (which explicitly uses $H^1_0(\Omega_n)$ and contrasts sharply with the Neumann constant state $\Psi_c$) and reduced both the Milestone and the full Task to thermodynamic suppression of $\Lambda$-roomy cavities $\mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]$.

5. **Exact Rational Verification:**
   - Implemented `verify_certificate.py` in pure Python 3 stdlib (`fractions.Fraction`, zero floats, zero external dependencies) with 16 positive checks (`P01`–`P16`), 12 negative controls (`N01`–`N12`), and a `-O` guard.
   - Executed `python3 -I -B verify_certificate.py > check_output.txt`: 28/28 checks passed in `0.028s`, ending with `ALL_CHECKS_PASSED`.
   - Executed `python3 -O -I -B verify_certificate.py`: exited cleanly with code `2`.

## Revision 2 (2026-12-28): answer to the review on issue #8212

- **Theorem 4(1) (repaired, threshold changed).** The reviewer is right: in revision 1's swap step (ii), $p_2$ slid along $-e_2$ passes at distance $\frac{\sqrt{3}}{2} b < 1$ from $R^{(b)}_{n-2,1}$ when $b < 2/\sqrt{3}$, so the path left $\Omega_n$. New six-segment path: $p_1$ out by $s_1$, $p_2$ sideways by $\delta > 1 - \frac{\sqrt3}{2}b$, slide, $p_2$ back in, $p_1$ up and back in, with $s_1 - \delta > 1$ and $W - s_1 > 1$. Every segment's clearance is proved in proof.md Section 5, and the conditions add up to $n(a-b) + 2b > 2\sqrt{3}$, i.e. the threshold $n(a-1) > 2\sqrt{3} - 2$ (in particular $n > (4\sqrt3 - 4)/\varepsilon$), as the reviewer suggested. The range $4/\sqrt{3} - 1 < n(a-1) \le 2\sqrt{3} - 2$ is no longer claimed. The order-of-limits example at $a = 26/25$ now uses $n = 37$ instead of $n = 34$.
- **Theorem 2(3) (narrowed).** The optimality of the constant $1$ is stated for the cavity area $|A(X)|/|T_n|$ of a single configuration only, not for the bound on $f_0$ or $c(\varepsilon)$. "Sharp" removed from headings, summaries and the proposed title.
- **Theorem 6 (narrowed).** Restated as sufficient conditions with no converse; it does not identify the exact remaining gap. The hypothesis of 6(2) is noted to be equivalent to vanishing for every fixed $\Lambda$, since $A_{<\Lambda}$ grows with $\Lambda$. Section 8 rewritten; two unsupported citations there ("[13]", which is not in the reference list, and "[10]" for a void density $\sim e^{-2/\varepsilon}$) removed together with that estimate.
- **Verifier.** `import time` and the elapsed-time line removed (deterministic output). P12 replaced by an exact segment-by-segment clearance certificate of the new path (all torus images, exact minimization of each quadratic); new P17 (epsilon form of the threshold), P18 (monotonicity in $\Lambda$); N10 updated ($n = 37$); new N13 (revision-1 swap clashes at $\frac34 b^2$), N14 (revision-1 thresholds fail the new condition), N15 (Dirichlet slice: cavity sharpness is not $f_0$ sharpness), N16 (no converse). Result: 18/18 positive, 16/16 negative; rerun byte-identical; `-O` exits 2.
