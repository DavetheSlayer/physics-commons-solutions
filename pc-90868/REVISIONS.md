# Revisions - `PC-90868` (issue #8018)

## Revision 2 (2026-12-28)
Reply to the review by @Schuture (comment of 2026-12-26). Each point was checked independently.

### Point 1: Theorem 4(3) false as stated - **fixed**
- Check: with all $c_k = 0$ and $R_K = W = F_0^{(2)} + \frac{5}{4}(r+u)^{-3}$, at fixed $u$ the $r^{-3}$ coefficient is $\binom{-3}{3}2^{-3} + \frac{5}{4} = -\frac{5}{4} + \frac{5}{4} = 0$, so $\lim_u [r^{-3}]R_K = 0$ holds and the extraction gives $c_0 = 0$, but $\lim_{r\to\infty} W = u^{-3}$, not $O(u^{-4})$. The maintainer is right; the old "in particular" clause of 4(3) was false.
- Change: Theorem 4(3) now assumes (ii) $R_K|_{\mathscr{I}^+} = O(u^{-4})$ and, for the news, (iii) $\partial_u R_K|_{\mathscr{I}^+} = O(u^{-5})$; parts (a)/(b)/(c) say which conclusion uses which hypothesis. (H3) of Theorem 5(3) now includes (i)--(iii) and the identification of $(\sigma^0)_{2,m}$ with the null-infinity value of $\Phi_{2,m}$; the proof of Theorem 5(3) uses (ii) to get $c_{3;2,m} = 0$. We also state that (ii) with $c_0 = 0$ already contains the $\ell = 2$ decay, so 4(3) identifies $c_0$ but does not prove the decay.
- Verifier: P16 (corrected statement with $R_K = u^{-4}(1 + u/r)^{-5}$), N13 ($W$ rejects the superseded statement), N14 ($W$ violates the new bounds).

### Point 2: conditional statements - **weakened** (claims narrowed)
- Theorem 1(b) and Theorem 2(1),(3) are stated under Sachs peeling. Theorem 3 is renamed "Conditional ..." and lists its hypotheses: peeling, settling to Kerr, a term-by-term differentiable late-time power-law expansion of the shear, and (for $\ell \ge 3$) bounded $\Psi_0^1$.
- The words "unconditional" and "reducing the entire PC-90868 threshold to the quadrupole sector" are removed from proof.md, RESULTS.md and the issue body.
- proof.md Section 7 now lists (H2), the late-time expansion, as an open gap.

### Point 3: credit to #7223 - **fixed**
- Opened #7223 via the GitHub API. Its remark "An argument for the faster rate (ours, heuristic)" contains $F_0 = (v-u)^3/(uv)^3$, $F_1 = F_0(1/u + 1/v)$, the $r^{-3}$ coefficients $-5/4$ and $0$, the link to the Newman--Penrose constants (conserved, vanishing for Kerr), and the remark that the interchange of the large-$r$ and large-$u$ expansions is unproved. Its "Frame" remark contains the BMS invariance used in Theorem 1(a).
- Opened arXiv:2612.11693 (Rostworowski), cited by #7223 for $F_0$, $F_1$: Eq. (3) gives $\mathcal{F}_0$ and $\mathcal{F}_1$ for $\ell = 2$.
- proof.md Section 8 credits these and lists our additions: the conditional $\ell \ge 3$ logarithmic obstruction, the example $W$ and the remainder bounds it forces, the general-$\ell$ formulas, Lemma 3.1, the exact checks, and the conditional corollary.

### Other changes
- Verifier: `time` import and runtime line removed so that `check_output.txt` is reproducible; counts are now 16/16 positive and 14/14 negative.
- Title proposal (to be applied by the maintainer or author, not by this revision): see the comment on #8018.

## Revision 1 (2026-12-25)
First submission.
