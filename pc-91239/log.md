# PC-91239 RMPR Research and Verification Log

## Startup and Runtime Binding
- Framework: `rmpr4-alpha` immutable runtime `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- Project workspace: `/workspace/yang-mills/rmpr4/pc91239_work/` (initialized via `scripts/activate.py init`, source policy `literature_enabled`).
- Problem: Physics Commons **PC-91239** (Issue #11046: *Can a layered planet save a fixed density contrast when sharing a tidal impulse?*).

## Research Trajectory

### Stage 1: Problem Intake and Proposer Baseline Audit
- Read the full issue statement and comments in `/workspace/yang-mills/rmpr4/pc-91239_problem.md` and fetched the proposer's pinned `README.md` and `proof.md` (`DelicateNorman/layered-tidal-impulse@f358b2c43eeb78ba8f07637ed99b79cd71bc9f76`).
- Identified the exact baseline: $0 \le S_n - A_n = O(1)$, $S_n - A_n > 0$ for every fixed $n \ge 3$ via first-order Jacobi perturbation (§8) and a 3-layer Arb certificate (§9, saving $> 5 \times 10^{-23}$ at $\epsilon = 10^{-20}$), and for any feasible sequence with $A \le S_n + O(1)$, $h + \mathcal{E} = O(1)$ and $b_m - 1 = O(1/n)$ (§24).

### Stage 2: Exact Moment Identities and Variance Collapse
- Derived the exact algebraic identities $M p = \frac{1}{2} f$, $\bar{\lambda} = \frac{2 p^T K p}{p^T f} \ge \lambda_* = \frac{4}{5}$ (strict for $m \ge 2$), and $\operatorname{Var}(\mu) + (\bar{\lambda} - \lambda_*)^2 = \frac{2 r_*^T M^{-1} r_*}{p^T f}$ with $r_* = K p - \lambda_* M p \ge 0$ entrywise.
- Proved that $b_m - 1 = O(1/n)$ and $h = O(1)$ force $\operatorname{Var}(\mu) = O(n^{-5/3})$ (sharper than the naive $O(1/n)$ bound by $n^{-2/3}$), which implies $\sum_{|\lambda - \lambda_*| > \eta_n} w_\lambda = o(1/n)$ for $\eta_n \gg n^{-1/3}$, forcing at least $n$ distinct eigenvalues into $[\lambda_* - \eta_n, \lambda_* + \eta_n]$ with signed sum $\sum_{j=1}^n (\lambda_j - \lambda_*) \ge -O(n^{-2/3}/\eta_n) \to 0$ (Theorem 1).

### Stage 3: Obstruction to Asymptotic First-Order Saving and Counterexample Search
- Proved the exact weight identity $\frac{1}{H_i} - \frac{5}{6} = \frac{2 - d_i^0}{6(s_i + \frac{4}{5} d_i^0 - \frac{2}{5})}$, yielding $0 < \beta_i - \frac{5}{6} < \frac{2}{9 s_i} \le \frac{1}{3(n-i)}$ and the uniform $\ell^2$ bound $\sum_{i=1}^{n-1}(\beta_i - \frac{5}{6})^2 < \frac{2}{9}$. Combining with Schur--Horn and Theorem 1 shows the proposer's §8 first-order saving mechanism collapses at rate $O(n^{-1/3}) \to 0$ (Theorem 2).
- Tested whether non-separated finite-ratio clusters at $s = O(1)$ or $m > n$ layers could produce a fixed $\delta > 0$ saving. Numerical scans for $m \le 5$, $k \le 3$, and $s \in \{0, 1, 2, 5\}$ found zero counterexamples to the sharp eigenvalue counting bound $N(T; \lambda) \ge \ell \implies \rho_1 \ge S_\ell(\lambda)$.
- Verified numerically that $\operatorname{tr} g(T)$ can strictly exceed $n \lambda_*$ at $A = S_n$ (e.g. $1.7108 > 1.6$ for $m = 2$ at $r_1 = 0.5$, and $2.4111 > 2.4$ for $m = 3$ at $c = 0.5$), explaining why $\operatorname{tr} g(T)$ alone cannot close the $O(1)$ gap.

### Stage 4: Exact Two-Layer Algebraic Proofs, Recurrence Certification, and Deep-Interior Reduction
- Derived the exact $m = 2$ equal-shares polynomial $P(d, r)$ over $\mathbb{Z}[d, r]$ and its sum-of-positives decomposition proving $P(d, r) > 0$ on $(0, d(1)] \times (0, 1)$, establishing $A_2^{(m=2)} = B_2^{(m=2)}(4/5) = S_2$ (Theorem 3a).
- Under $c = 1/(1+w)$, proved $\lambda_{\max}(T_{\mathrm{cluster}}) < h(d_1 + d_2, s)$ for all isolated 2-layer clusters ($s \ge 0$) via exact positive integer monomial expansions (38+ terms for $A_{11}$ and 192+ terms for $\det$; Theorem 3b), plus the no-resonant-cluster obstructions for $k \ge 2$ (Theorem 3c).
- Proved the exact recurrence remainder $0 < r(s) < \frac{1}{100 s^2}$ ($s^2 r(s) \to \frac{8}{1125}$), telescoping bound $0 < R(K, n) < \frac{3}{200(S_K - 2/3)}$, and certified $C_* \in [0.28597197, 0.28604682]$ in 112-bit dyadic interval arithmetic (Theorem 4).
- Audited §§14--23 of the proposer's trace analysis on the deep interior $\{\rho_i \ge S_K\}$, showing every $O(1)$ error decays as $O(K^{-1/5})$ and yielding an unconditional reduction of $S_n - A_n \to 0$ to the finite-contrast eigenvalue counting inequality $N(T; \lambda) \ge \ell \implies \rho_1 \ge S_\ell(\lambda)$ (Theorem 5).

### Stage 5: Standalone Zero-Float Verification and Final Packaging
- Built `/workspace/yang-mills/rmpr4/pc91239/verify_certificate.py` (pure Python stdlib, 0 float tokens, 112-bit outward-rounded dyadic rational intervals, exact $\mathbb{Q}$ linear algebra, exact sparse $\mathbb{Z}[\cdot]$ polynomial arithmetic, exact §25 Hankel share-cap test).
- Verified 1,534 exact checks including 8/8 adversarial negative controls (`exit 0` under `python3 -I -B`, fail-closed `exit 2` under `python3 -I -B -O`, ~0.7s CPU).
- Audited all 6 deliverable files for zero tabs, zero guillemets, zero `__pycache__`, and exact `submit-solution.yml` schema compliance.
