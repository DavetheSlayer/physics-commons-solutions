# PC-91189 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer's needs-changes review (@Schuture, issue #11463, 2026-12-28 UTC). Each point was re-derived independently.

### Point 1: scope of Theorem 5 (weakened)

- **Maintainer:** Theorem 5 bounds only the first Poisson proposal after $t_0$ in each component of the free set present at $t_0$ (within the class), so it does not control $T_V$ or later acceptances in residual openings of components that can hold several ellipses, and its constants grow with $t_0$.
- **Check:** Correct. $\widetilde{T}_V^{(t_0)}$ is defined through $\tau(\mathcal{O})$, the first proposal in a component after $t_0$, whether or not it is accepted. After a first acceptance a component may still contain a residual opening (an exact one-dimensional example is negative control `N17`: the residual opening survives with probability 1/2), and a proposal can also be rejected because of acceptances in neighbouring components. The constants come from the Mecke formula for $m$-tuples in $[0,t_0]$, which contributes $t_0^m/m!$, so $C_3(t_0) = O(t_0^3)$ and $C_4(t_0) = O(t_0^4)$ (`P26`, `N16`).
- **Change:** We do not have a bound covering later openings. Theorem 5 is restated as a first-proposal estimate (Section 6 of `proof.md`, new Remark 5.2), with the $t_0$-growth of the constants stated. The description of Theorem 5 as an unconditional two-scale tightness bound matching the conjecture for all pre-$t_0$ openings is withdrawn in `proof.md`, `RESULTS.md`, the issue body and the title.

### Point 2: Theorem 6 constants and hypotheses (fixed)

- **Maintainer:** with $\rho_m$ defined in (H1) as the limiting intensity in $(ds, d\xi)$, the survivor integral gives $A = \Gamma(7/5)\int\rho_3 K_3^{-2/5}$ and $B = \Gamma(4/3)\int\rho_4 K_4^{-1/3}$ without $J_3$, $J_4$; (H2) should imply the Poisson limit; extra blockers that reduce the filling rate of late-created openings need a hypothesis or proof.
- **Check:** Correct. With intensity $V\epsilon^{m-3}\rho_m\,ds\,d\xi$ and survival $\exp(-tK_m s^{p_m}\epsilon^{-q_m})$, $\int_0^\infty \exp(-tKs^p\epsilon^{-q})\,ds = \Gamma(1+1/p)(\epsilon^q/(tK))^{1/p}$, which gives exactly the maintainer's constants; the $V$-exponents vanish (`P25`). The $J_m$ factor appears only if the intensity is written in blocker coordinates; Revision 1 mixed the two conventions (`N15` shows the mixed form gives a different constant on an exact toy model). Revision 1's (H2), vanishing covariance, does not imply a Poisson limit (`N18`: zero covariance but $\Pr(N=0) = 1/4 \ne e^{-1}$).
- **Change:** Theorem 6 now states $A = \Gamma(7/5)\int_{\Omega_3}\rho_3^\infty K_3^{-2/5}$ and $B = \Gamma(4/3)\int_{\Omega_4}\rho_4^\infty K_4^{-1/3}$; Remark 6.1 gives the equivalent blocker-coordinate form with $J_m$, where Theorem 4 applies. (H1)(ii) is now stated at every small clearance scale, which is what the proof uses. (H2) is now total-variation convergence of the number of surviving openings to a Poisson law. New hypothesis (H3) states that openings of large clearance, openings created at times comparable to $t$, and openings slowed by extra blockers (including blockers accepted after the opening was created) contribute $o(1)$, and that the remaining openings fill at the bare rate. The proof is rewritten, including the identity $\{T_V \le t\} = \{N_V(t) = 0\}$ and the truncation estimate (`P29`). Finiteness now follows from $K_3 \ge 249/100$ and $K_4 \ge 4/3$, and the positivity argument from the proposers' bound is written out (`P30`).

### Point 3: headline claims (weakened)

- **Maintainer:** Theorem 5 excludes some non-global maxima of near-equilateral triples ($|e_2| < 20\epsilon$) and uses an unproved uniqueness claim and an undefined $S_\epsilon$; the Jacobian bound of Theorem 2 alone does not rule out the $\epsilon V^3$ scale or resolve all geometric obstructions without a bound on the density of blockers accepted at arbitrarily late times.
- **Check:** Correct on all three counts. The uniqueness of the local maximum for $|e_2| \ge 20\epsilon$ was asserted without proof, $S_\epsilon$ was never defined, and Danskin's theorem was applied as if the maximiser were unique. On Theorem 2: if late-time 4-tuple densities exceeded the bounded-intensity Poisson density by a factor $\epsilon^{-1}$, the $\epsilon$ Jacobian factor would be compensated and the $\epsilon V^3 = \lambda V^{20/7}$ scale would return (`N19`).
- **Change:**
  - $S_\epsilon$ is defined as the maximum of $\min_{i\le 3} g_i$ over the unique cavity of the triple (and $0$ otherwise). The $|e_2| \ge 20\epsilon$ uniqueness clause is withdrawn; class (iii) of Theorem 5 now contains only 3-contact components whose pose attains $S_\epsilon$, so non-global local maxima (near-equilateral or not) are excluded and this is said explicitly.
  - The dilation step is reproved without uniqueness: Lemma 5.1 gives the lower right Dini derivative bound $D^+_{\log r} S_\epsilon \ge 1 + S_\epsilon$ at any maximiser, using linear-programming duality (`P27`) and the support-function bound $h \ge 1/2$ (`P28`). The cavity structure along dilation rays is stated as assumption (G), which is not proved, so the 3-contact part of Theorem 5 is now conditional on (G).
  - Theorem 2(4) is retitled "the 4-blocker placement factor" and limited to openings formed from proposals at bounded intensity, with an explicit statement that it does not rule out the $\epsilon V^3$ scale for the full process. "Resolves (i)–(iv) completely and unconditionally", "resolves all local and global geometric obstructions" and "unconditional" for Theorem 5 are removed.

### Verifier

`verify_certificate.py` now has 30 positive checks and 19 negative controls (49/49 passed); new are `P25`–`P30` and `N15`–`N19`. The `time` import and the timing output are removed, so `check_output.txt` is reproducible byte for byte. `python3 -O` exits with code 2.

### Title

Proposed new title (in `title_new.txt`, not applied): "[Partial progress] PC-91189: Global finite-epsilon geometry and conditional reduction for nearly circular ellipse adsorption". It drops "pre-t0 two-scale tightness", whose description is withdrawn.

### Unresolved

- Assumption (G) (cavity structure along dilation rays) is not proved.
- No bound covers later acceptances in residual openings, openings created after $t_0$, or $T_V$ itself.
- (H1)–(H3) are not proved; in particular, no bound on the density of blockers accepted at arbitrarily late times.
- Theorems 1, 3 and 4 and the subcase estimates in the proof of Theorem 5 were not re-audited beyond what the three points required.
