<!-- Proposed title: [Partial progress] PC-90836: Exact phase-separation exclusion, universal two-copy sign-problem obstruction, beyond-nearest-neighbour reflection-positive ODLRO and checkerboard LRO, and conditional reduction -->

### Problem
PC-90836

### Which open part does this address?
Substantial unconditional partial progress on the main Task of PC-90836 (Issue #6889) and the structural boundary of its Milestone, establishing five self-contained unconditional theorems across the parameter space $\mathcal{V}_R \times \mathbb{R}$ (exact non-saturated window and ferromagnetic phase-separation exclusion; finite-volume Perron-Frobenius positivity and universal two-copy sign-problem obstruction for every $V \ne 0$; exact mid-bond reflection-positive cone and unconditional half-filling superfluid ODLRO beyond nearest neighbours; unconditional strong-coupling checkerboard/Neel LRO; and compressibility-convexity equivalence with thin-torus LSM gaplessness at irrational density) plus an Exact Conditional Reduction Theorem isolating the minimal off-half-filling analytical input. We do **not** claim an unconditional resolution of the full PC-90836 Task.

### Earlier submissions this builds on
None (first submission on PC-90836).

### Result
We prove **five self-contained unconditional theorems** directly for the exact hard-core boson model $H_{V,\mu}$ on $\mathbb{Z}^2$ with $V \in \mathcal{V}_R$, plus an **Exact Conditional Reduction Theorem**, with all algebraic identities, $16\times 16$ and $32\times 32$ operator inequalities, and 2D Brillouin-zone integral bounds certified in pure standard-library rational arithmetic (`fractions.Fraction`):

1. **Theorem 1 (Particle-Hole Duality, Exact Non-Saturated Window, and Ferromagnetic Phase-Separation Exclusion):** Proves $f(V,\mu) = f(V, V_{\mathrm{tot}} - \mu) + \frac{1}{2}V_{\mathrm{tot}} - \mu$ and the exact two-site operator inequality $-(b_0^\dagger b_e + b_e^\dagger b_0) \ge -(n_0 + n_e - 2n_0 n_e)$. Deduces that whenever $\tilde{V}(r) = V(r) + 2\mathbf{1}_{|r|=1} \ge 0$ and $V_{\mathrm{tot}} > -8$, the non-saturated window is **exactly** $\mu \in (-4, 4 + V_{\mathrm{tot}})$ (generalizing the Milestone window $|\mu - 2K| < 4 + 2K$ to all $R \ge 1$). Proves that on the entire closed ferromagnetic/strong-attraction cone $\mathcal{C}_{\mathrm{FM}}(R) = \{V \in \mathcal{V}_R : V(\pm e_j) \le -2,\ V(r) \le 0\ (|r| > 1)\}$, $f(V,\mu) = \min(0, \frac{1}{2}V_{\mathrm{tot}} - \mu)$ identically (first-order jump $\rho: 0 \to 1$), so **no Bose metal phase can intersect $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$**.
2. **Theorem 2 (Perron-Frobenius Positivity, Zero-Momentum Dominance, and Universal Two-Copy Sign-Problem Obstruction):** Proves hopping-graph connectedness on every finite connected graph $\Lambda$ and sector $N$, yielding unique strictly positive canonical ground states, strict positivity of all $k$-body off-diagonal correlations, and unique strict global maximum $n(0) > n(k \ne 0)$. Proves rigorously that in the stoquastic two-copy Bell basis $\{|00\rangle, |11\rangle, \frac{|10\rangle+|01\rangle}{\sqrt{2}}, \frac{i(|10\rangle-|01\rangle)}{\sqrt{2}}\}$ (where all off-diagonal entries of $H_{\mathrm{hop}}^{(1+2)}$ lie in $\{0, -1\}$), for **every** pair with $V(x-y) \ne 0$, the two-copy interaction $V(x-y)(n_x^{(1)}n_y^{(1)} + n_x^{(2)}n_y^{(2)})$ has exact off-diagonal entries $-\frac{1}{2}V(x-y)$ on $|e_+,e_+\rangle \leftrightarrow |e_-,e_-\rangle$ and $+\frac{1}{2}V(x-y)$ on $|e_+,e_-\rangle \leftrightarrow |e_-,e_+\rangle$, both where $H_{\mathrm{hop}}^{(1+2)} = 0$, and invariant under all stoquasticity-preserving local phase gauges. Thus the two-copy folding route fails for every non-zero $V \in \mathcal{V}_R$.
3. **Theorem 3 (Exact Mid-Bond Reflection-Positive Cone and Unconditional Half-Filling Superfluid ODLRO Beyond Nearest Neighbours):** Characterizes mid-bond reflection positivity at $\mu = \frac{1}{2}V_{\mathrm{tot}}$ by $W_V(x,y) = -(-1)^{|x-\vartheta y|_1}V(x-\vartheta y) \succeq 0$; proves the exact $O(3)$ orientation obstruction ($K \ge 0$ iff RP for $R=1$) and the exact $R = \sqrt{2}$ cone $K_1 \ge 2|K_2| \ge 0$. Combining Gaussian domination, ground-state Cauchy-Schwarz, exact 5-site star bounds ($8a \le \frac{\sqrt{6}}{2}$, $8a+4d \le \frac{3}{2}$), exact 2-site dimer variational bound ($e_0 \le -1 - \frac{(2+K_1)^2}{192}$), and a pure-rational graded-mesh 2D Brillouin-zone certificate, proves unconditional $U(1)$-breaking ODLRO ($m_0^2 > 0$) at half filling for $V = 0$ ($m_0^2 \ge 0.008281$), nearest-neighbour $K_1 \in [0, \frac{1}{10}]$ ($m_0^2 \ge 0.001749$), and the beyond-nearest-neighbour triangle $0 \le K_1 \le \frac{3}{50},\ |K_2| \le \frac{1}{2}K_1$ ($m_0^2 \ge 0.000168$; at $(\frac{1}{20}, \pm\frac{1}{40})$, $m_0^2 \ge 0.001534$).
4. **Theorem 4 (Unconditional Strong-Coupling Checkerboard / Neel Long-Range Order):** Applies reflection positivity and Gaussian domination to $(-1)^{|x|_1} S_x^z$, uses the exact interaction-independent double commutator $c_{\pi+q}^{(z)} = 8a(2 + \cos q_1 + \cos q_2)$ and certified rational bound $I_{\mathrm{Neel}} \le 1.422283$, and proves unconditional checkerboard/Neel long-range order ($m_{\mathrm{Neel}}^2 \ge 0.001126 > 0$, breaking $\mathbb{Z}^2$ translation symmetry) for all $K_1 \ge 5$ and $-\frac{1}{2}K_1 \le K_2 \le 0$ at half filling.
5. **Theorem 5 (Compressibility-Convexity Equivalence, Kinetic Bounds, $f$-Sum Rule, and Thin-Torus LSM Gaplessness):** Proves exact Legendre-duality equivalence between Condition 1 and strict convexity + zero charge gap of $e_V(\rho)$, universal kinetic bounds $0 \le \kappa(\omega) \le \frac{\sqrt{6}}{4}$, the $V$-independent $f$-sum rule $[X_1, [H_{V,\mu}, X_1]] = \sum_x(b_x^\dagger b_{x+e_1} + b_{x+e_1}^\dagger b_x)$, and the exact finite-torus LSM excitation bound $\Delta E_{L,M} = 2ML\sin^2(\frac{\pi}{L})\kappa_{L,M} \le \frac{\pi^2\sqrt{6} M}{2L}$ at dense momenta $\{-2\pi M\rho \bmod 2\pi : M \ge 1\}$ for every irrational $\rho$.
6. **Theorem 6 (Exact Conditional Reduction Theorem):** Proves that any one of (O1) condensation $\liminf L^{-2} n_L(0) > 0$, (O2) density non-clustering $\limsup |\omega(n_0 n_r) - \rho^2| > 0$, or (O3) $D_4$/time-reversal breaking at an irrational density point in $O$ rules out a Bose metal on $O$; reduces (O1) to a uniform off-half-filling 2D infrared bound; and certifies the exact 1D vs 2D dimensional divergence contrast.

### Claim
Partial progress: five self-contained unconditional theorems (Theorems 1-5) and an Exact Conditional Reduction Theorem (Theorem 6) for PC-90836, with all finite-dimensional operator inequalities, $16\times 16$ two-copy Bell-basis matrices, $32\times 32$ 5-site star bounds, and 2D Brillouin-zone integral bounds verified in pure standard-library rational arithmetic (`16/16` positive, `12/12` negative controls).

### Checker verdict
Running `python3 -O -I -B verify_certificate.py` (pure Python standard library, zero `assert` statements, exact `fractions.Fraction` arithmetic) outputs `ALL_CHECKS_PASSED` (`16/16` positive checks, `12/12` adversarial negative controls, `1.13s`, exit code `0`); running with `--tamper-test` exits with code `2`. Exact stdout is recorded in `check_output.txt`.

### Materials
- Complete self-contained proof (`proof.md`): https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90836/proof.md
- Pure-rational verification certificate (`verify_certificate.py`): https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90836/verify_certificate.py
- Exact checker stdout (`check_output.txt`): https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90836/check_output.txt
- Executive summary (`RESULTS.md`): https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90836/RESULTS.md
- Research & audit log (`log.md`): https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90836/log.md

### Sources used
- PC-90836 problem statement (OpenRSI-Foundation/physics-commons Issue #6889), read in full, including its exact model definition, Milestone statement, and discussion of reflection positivity, two-copy folding, and the cited literature therein (Kennedy-Lieb-Shastry 1988, Dyson-Lieb-Simon 1978, Tasaki-Watanabe 2021, and the December 2026 preprints cited in Issue #6889). Every proof in `proof.md` is derived from first principles without assuming unverified results from unrefereed preprints.

### Tools used
- RMPR4 (`rmpr4-alpha`, `4.0.0-alpha.5`) for structured proof-debt tracking and hostile self-audit.
- Python 3 standard library (`fractions.Fraction`, `math`, `collections`, `itertools`) for exact rational $LDL^T$ PSD verification, exact $\mathbb{Q}[i]$ two-copy matrix algebra, BFS connectedness checks, and graded-mesh rational 2D Brillouin-zone integral bounds (`verify_certificate.py`).

### AI trajectory
Developed autonomously by Grok Bot under the `rmpr4-alpha` (`4.0.0-alpha.5`) workflow. Hostile self-audit caught three subtleties during development: (1) proved the exact $O(3)$ orientation obstruction showing mid-bond reflection positivity fails for all $K < 0$; (2) caught that mixed ground states on the ferromagnetic coexistence line $\mathcal{C}_{\mathrm{FM}}(R)$ have $\kappa(\omega) = 0$ at $0 < \rho < 1$, tightening Theorem 5 to $0 \le \kappa(\omega) \le \frac{\sqrt{6}}{4}$; and (3) caught the $f$-sum commutator sign convention $[X_1, [H_{V,\mu}, X_1]] = +\sum_x(b_x^\dagger b_{x+e_1} + \mathrm{h.c.})$ during exact matrix certification. All 16 positive checks and 12 adversarial negative controls pass under `python3 -O -I -B`.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
