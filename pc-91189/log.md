# RMPR4 Research Log — PC-91189

**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
**Problem:** Physics Commons PC-91189 (Issue #10688, *Do two different angular constraints set the last adsorption time for nearly circular ellipses?*).
**Workspace:** `/workspace/yang-mills/rmpr4/pc91189/`.

## Stage 1: Problem Intake & Source Verification
- Read `/workspace/yang-mills/rmpr4/pc-91189_problem.md`.
- Fetched and inspected the proposers' pinned repository (`DelicateNorman/elliptic-adsorption-crossover` at commit `ee7272b473a12b5e328f2e50a6a22c363a5b3c99`): `README.md`, `proof.md` (490 lines, 21 sections), `geometry.py`, `coordinates.py`, `sections.py`, and `log.md`.
- Opened and verified the primary arXiv abstracts cited in the problem statement and note: Cieśla (`arXiv:1607.06668v2`), Talbot et al. (`arXiv:cond-mat/9906428v1`), Baule (`arXiv:1611.03034v2`), and Cieśla–Pająk–Ziff (`arXiv:1606.03225v2`).

## Stage 2: Disproof Search & Dead Ends
- **Dead end 1 (Near-equilateral 3-blocker openings as a slower mechanism):** Initially checked whether an equilateral triangle of 3 blockers ($\sum w_i e^{2i\alpha_i} = 0$, vanishing $O(\epsilon)$ curvature $\kappa = 0$) could create a slower time scale and disprove (1). Immediately checked the sign: vanishing curvature enlarges the feasible angular interval, making the filling rate $R$ *larger* (faster filling), not slower.
- **Dead end 2 (Near-collinear 3-blocker openings):** Checked whether $w_3 \to 0$ (nearly antipodal $n_1, n_2$) could shrink the rate or blow up the angular-compensation shift $a(\tau)$. Found the opposite: triangle area grows like $1/w_3$ (faster filling), $J_3 \sim w_3$ shrinks (rarer), and remarkably $|q| = |a'(0)/\epsilon| < 1$ stays uniformly bounded even as $w_3 \to 0$.
- **Dead end 3 (Late-creation $\log(1/s_1)$ enhancement):** Tested whether an ellipse landing inside a small opening of clearance $s_0$ (density $1/s_0$) could create a new clearance-$s_1$ opening with $\int_{s_1}^1 ds_0/s_0 = \log(1/s_1)$ enhancement. Geometric check showed the neighboring pair's contact curve must already pass within $O(s_0)$ of the first opening, contributing a factor $O(s_0)$ that cancels $1/s_0$ identically.
- **Dead end 4 (Naive proposal-intensity bound for all $t \in (0, \infty)$):** Bounding the unconditional $m$-point accepted-particle density $\rho_{m,\epsilon}$ across all arrival times $(0, \infty)$ cannot be done by a naive proposal union bound; it requires full infinite-volume RSA stabilization and spatial mixing (which remains open even for rotating ellipses). This established the honest classification as **Partial progress** rather than `Solved`.

## Stage 3: Key Mathematical Pivots & Discoveries
1. **Exact finite-$\epsilon$ support-function identities (Theorem 1):** Discovered the exact complete-the-square identity $\frac{\epsilon^2}{4}(1+ku) - \frac{k^2}{4}u(1-u) = \frac{1}{4}(\epsilon - ku)^2 \ge 0$, proving $\max |\partial_\phi h_\phi| = \epsilon/2$ with zero $O(\epsilon^2)$ error for all $\epsilon > 0$; proved strict monotonicity of $Q(u)$ for $\partial_\phi^2 h_\phi$, exact polynomial bound for $|\partial_\phi p_\phi| \le \epsilon(1+\epsilon/2)$, and exact cancellation $(1+ku)^2 - k(ku^2+2u-1) = (1+\epsilon)^2$ for $\rho_\phi(\alpha)$.
2. **Exact block-triangular Jacobian factorization (Theorem 2):** Noticed $\partial_{\alpha_i} X_i = T_i n_i^\perp$ is purely tangential, making the $8\times 8$ Jacobian $\mathcal{D}_4$ block-triangular in the $(n_i, n_i^\perp)$ frame. Hadamard's inequality immediately gave the sharp global bound $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$, resolving the Talbot et al. $\epsilon V^3$ vs. $\epsilon^4 V^3$ discrepancy globally.
3. **Complex-variable 3-blocker identities (Theorem 3):** From the monic cubic $z_k^2 = e_1 z_k - e_2 + e_3 \bar{z}_k$, proved $\sum w_k z_k^2 = -e_2$ ($\kappa = |n_1+n_2+n_3|/2 < 1/2$), $-2i\bar{q} = e_1 - \bar{e}_3$ ($|q| \le 1/2 + \kappa < 1$), and the polynomial recurrence $z_k^n = A_n z_k + B_n \bar{z}_k + C_n$ ($M_n \le 2^{n-2}$) paired with the elementary binomial series ($r < \epsilon$) to obtain $|a'(\tau)| \le 3\epsilon$ and $|a''(\tau)| \le 12\epsilon$ uniformly over all positively spanning triples for $\epsilon \le 1/8$.
4. **Pivot from $\Phi_3$ to 6D centroid-polar dilation coarea (Theorem 5):** The 3-blocker coordinate map $\Phi_3$ has a $1/\kappa$ singularity in $\partial\theta/\partial\alpha_i$ near equilateral triangles. Pivoted to radial dilation around the centroid $\bar{X}$, where Danskin's theorem gives $r\,\partial_r S_\epsilon \ge 1 + S_\epsilon \ge 1$ globally with zero singularities, yielding $\mathrm{Vol}_6(\{0 < S_\epsilon \le s\}) \le \frac{16875\pi^2}{128} V s < 1302 V s$. Combined with the 4-blocker Area Formula, a one-line disjoint-packing bound for $s > \epsilon/16$, and a 5-blocker bound for two-sided extra-blocker cuts, this closed the unconditional pre-$t_0$ two-scale tightness upper bound.

## Stage 4: Exact Rational Verification & Hygiene
- Built `verify_certificate.py` using only `sys`, `time`, and `fractions.Fraction` (zero floats, zero third-party imports, fail-closed under `-O`).
- Ran `python3 -I -B verify_certificate.py > check_output.txt`: **24/24 positive + 14/14 negative = 38/38 PASSED** in ~10 ms.
- Verified `python3 -I -B -O verify_certificate.py` exits with code `2`.
- Removed all temporary exploration scripts and reference caches, leaving exactly the 6 clean UTF-8 deliverables.

## Revision 2 (2026-12-28): response to the maintainer's review on issue #11463

The entries above are kept as history; several statements in them (the "unconditional pre-$t_0$ two-scale tightness" claim, the Danskin step, the resolution of the $\epsilon V^3$ discrepancy, the timing figure) are superseded as described here and in `REVISIONS.md`.

- **Point 1 (Theorem 5 scope): weakened.** Re-derived that $\widetilde{T}_V^{(t_0)}$ only tracks first proposals in pre-$t_0$ components and that the constants scale as $t_0^m/m!$. No bound for residual openings was found, so Theorem 5 is restated as a first-proposal estimate and the tightness description is withdrawn.
- **Point 2 (Theorem 6): fixed.** Recomputed the survivor integral; the maintainer's constants without $J_3$, $J_4$ are correct. Strengthened (H1)(ii) to all small scales, replaced (H2) with a total-variation Poisson limit, added (H3) for late-created openings and extra blockers, and rewrote the proof.
- **Point 3 (headline claims): weakened.** Defined $S_\epsilon$ via the cavity of the triple, withdrew the unproved uniqueness clause, and replaced the Danskin step with a one-sided Dini derivative bound (Lemma 5.1) via linear-programming duality. The cavity structure along rays remains an assumption (G). Narrowed Theorem 2(4) and the summary claims.
- **Dead end:** tried to prove (G) directly; the cavity can in principle open to the exterior or split during dilation, and no argument excluding repeated entries into $\{0 < S_\epsilon \le s\}$ along a ray was found.
- **Verifier:** added `P25`–`P30` and `N15`–`N19`; removed the `time` import and timing output. `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`: 30/30 positive + 19/19 negative = 49/49 passed; a rerun is byte-identical; `python3 -O` exits with code 2.
