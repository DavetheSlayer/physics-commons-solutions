# Revisions - `PC-90868` (issue #8018)

## Revision 3 (2026-12-28)
Reply to the second review by @Schuture (comment of 2026-12-29 UTC, 2026-12-28 10:11 PM CST). Only that review is answered; Revision 2 is kept.

### Point 1: Corollary 5(3) as a reduction - **weakened** (withdrawn as a reduction)
- Check: under peeling, settling to Kerr and (H2), Theorem 3(2) gives $\Psi_0^1(u) = \Psi_0^1(u_1) + (\sum_{\ell \ge 3}\sum_m \Lambda_\ell^{\mathrm{NP}} (-1)^m \bar c_{3;\ell,m}\,{}_2Y_{\ell,-m})\ln u + O(1)$ with $\Lambda_\ell^{\mathrm{NP}} < 0$ for every $\ell \ge 3$ and $\Lambda_2^{\mathrm{NP}} = 0$; the remainder is $O(u^{-1-\delta'})$ after differentiation and hence integrable. So bounded $\Psi_0^1$ holds if and only if $c_{3;\ell,m} = 0$ for all $\ell \ge 3$. (H3), with $G_m = 0$ from Theorem 2(3), gives $c_0 = 0$ and $(\sigma^0)_{2,m} = O(u^{-4})$ by Theorem 4(3)(b), i.e. $c_{3;2,m} = 0$. The maintainer is right: the hypotheses contain the conclusion.
- We found no hypotheses shown to be weaker than the conclusion that still imply it, so the corollary is withdrawn as a reduction in the title proposal, the issue, proof.md and RESULTS.md. It is kept as Remark 5.3, explicitly labelled a reformulation, with the explanation above. Theorem 3(2) now states the equivalence (the converse direction is added to its statement and proof). proof.md Section 7 says that (H1)--(H3) are open questions, not a reduction; Section 8 no longer lists the corollary as a contribution.
- Title proposal: "a conditional quadrupole tail reduction" is dropped (see title_new.txt in the revision package and the comment on #8018).
- Verifier: P17 (equivalence on an exact grid of mode amplitudes), N16 (the $c_3$-content of the hypotheses equals the conclusion; the superseded "reduction" reading is rejected).

### Point 2: Theorem 5(2) - **fixed** (rate corrected) and **weakened** (channel claim withdrawn)
- Check: by Theorem 4(1), $F_1^{(4)}|_{\mathscr{I}^+} = u^{-6}$ is the linear $\ell = 4$ tail (news $-6u^{-7}$), and the one-power-slower $F_0^{(4)}|_{\mathscr{I}^+} = u^{-5}$ gives news $-5u^{-6}$. The old value $u^{-9}$ was wrong.
- The statement that $\ell = 2 \times \ell = 2 \to \ell = 2$ is the only quadratic channel able to threaten $u^{-4}$ is withdrawn: only the angular integrals are established, the $\ell = 4$ decay would be an assumption, and only axisymmetric even-parity quadrupole first-order data are considered. Theorem 5(2) now says this.
- Verifier: P18 ($\ell = 4$ profiles, limits and news, with the closed form $F_1^{(4)} = F_0^{(4)}(1/u + 1/v)$ checked against $\partial_u F_0^{(4)}$ coefficient by coefficient), N15 (rejects $u^{-9}$).

### Other changes
- Verifier counts: 18/18 positive and 16/16 negative.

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
