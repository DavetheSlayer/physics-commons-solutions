# log.md: PC-91264 RMPR trajectory

- **Runtime.** rmpr4-alpha 4.0.0-alpha.5 (manifest_sha256 daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627). Project `/workspace/yang-mills/rmpr4/pc91264_work` initialized with `init --statement ... --source-policy literature_enabled` under the standing owner defaults. No learned-bank writes; no rc5 folders touched.
- **Contract.** The exact target is the issue's question (existence, exponent and sign of the next finite-size term of $E_N$). Fallback: certified Partial progress built from exact unconditional theorems.
- **Duplicate check.** GitHub search on the physics-commons repo found no solution submission for PC-91264 or #11308.
- **Step 1 (exact identity).** Averaged $c=1$ over each sphere using the single-layer representation and Newton's shell theorem. This gives $Q_i=R_i(1-\Phi_i)$ and the lifetime identity, whose monopole part reproduces $P_N$ exactly through the mass identity $\int Q_k=a^3/3$.
- **Step 2 (ordering).** Moving planes at half-integer and integer $\lambda>0$: the reflected-left configuration contains the right one, the minimum principle gives $c(x^\lambda)\ge c(x)$, and at equal radii $Q_{i^\lambda}\le Q_i$. Nagumo invariance of the polyhedral order cone between extinction events; extinctions are handled by continuity. Conclusion: the center dies last.
- **Step 3 (dipole sign).** For $k_1=\lambda$ integer, the same comparison on the self-reflected ball $B_k$ gives $f_k(y)\ge f_k(y^\lambda)$ on the outer hemisphere, so $p_k\cdot k\ge0$. Legendre remainder $\le s^2/(1-s)$ for $l\ge2$.
- **Step 4 (bounds).** Dropped the nonpositive dipoles to get an $N$-uniform upper bound. Certified $S(1/4)$ by integer-sqrt dyadic sums ($K=200$) plus a cell-comparison tail integral. Far-field localization follows with $M\tau(M)\le8$.
- **Exploration (heuristic only).** Continuum conductor-patch model. The Abel equation for the edge history solves exactly as $L^2=N^2-(t/2\pi m_0)^2$, which reproduces the $P_N$ leading order. Scaling of the edge masses ($m\sim N^{-1/2}$, $R\sim N^{-1/6}$) suggests dipole corrections of order $N^{-5/6}$. This is recorded as a conjecture direction and not claimed; the discrete edge problem was not solved within the run.
- **Verification.** Wrote a stdlib exact verifier with blocks A (mirror combinatorics), B (remainder and Legendre bounds), C (certified constants) and 8 adversarial negative controls (all rejected). PASS with exit 0; exit 2 under -O. Hostile self-review: checked that Lemma R uses only same-plane constraints (needed for Nagumo tangency), that the $k_1=0$ dipole term vanishes without any symmetry assumption, that $R_k\le a$ follows from $Q_k>0$, and that the tail comparison needs $|x|-h>a$.
- **Status.** Partial progress, frozen.

## 2026-12-29 Revision 2

- Runtime: rmpr4-alpha 4.0.0-alpha.5 (manifest_sha256 daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627). Hostile revision of the existing package; no new project initialised.
- Opened Issue #11308 and Zhang and Cui's proof.md at commit 3453a170fff1059dce13318b0ad7ec034bf768f0. Credited the overlaps in their Sections 3–6 and 10, and their stronger convergence claim (Section 2). The steps above repeat that analysis in several places; the text now identifies the explicit finite-$N$ constants as the addition.
- Rechecked Theorem 5. Its inequality controls only the sum of the outer center terms in the larger array. Narrowed the statement and withdrew the earlier inferences about $E_N-E_M$. Recorded the maintainer's truncated simulation as theirs; did not reproduce it.
- Note on Corollary 4: its lower bound tends to $-\infty$ with $N$. This is now stated; uniform boundedness is credited to Zhang and Cui.
- Added Block D and negative controls; replaced math.isqrt with exact integer arithmetic. 5325 positive checks pass, 19/19 negative controls rejected (5344 total). Prepared for review.
