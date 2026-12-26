# PC-90849 Research Log

- **Project:** `/workspace/yang-mills/rmpr4/pc90849`
- **Problem:** PC-90849 (OpenRSI Physics Commons Issue #7038) — Sign-problem-free 2D electron-Ising-nematic lattice model.
- **Workflow:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).

## Chronological Research Trajectory

1. **Startup & Literature Verification:** Initialized RMPR `4.0.0-alpha.5` project at `/workspace/yang-mills/rmpr4/pc90849` and opened/verified primary arXiv records directly: `arXiv:1511.03282` (Schattner-Lederer-Kivelson-Berg 2016), `arXiv:1612.01542` (Lederer-Schattner-Berg-Kivelson 2017), `arXiv:2503.07747` (Zhang-Bultinck 2025), `arXiv:1804.01988` (Berg-Lederer-Schattner-Trebst 2019), `arXiv:1403.3694` (Metlitski-Mross-Sachdev-Senthil 2015), `arXiv:2302.11262` (Grossman-Berg 2023), `arXiv:1110.5858` (Kanazawa-Wettig-Yamamoto 2011), `arXiv:2509.19780` (Goto-Koma-Yoshida 2026), `arXiv:2004.13220` (Abanov-Chubukov 2020), `arXiv:2601.21047` (Kukreja-Willerton-Lee 2026), `arXiv:2311.03455` (Guo 2023), plus Lieb (1989) and Yang (1962).
2. **Spin-Reflection Positivity & Lie-Algebraic Discovery (Theorem 1):**
   - Tested the naive trace inequality $|\mathrm{Tr}(A^\dagger B)| \le \mathrm{Tr}(|A||B|)$ and found an explicit $2 \times 2$ counterexample ($A = \mathrm{diag}(1,0)$, $B = [[3,4],[0,0]]$ giving $3 > 9/5$, retained as negative control N03).
   - Proved the exact polar-factor Cauchy-Schwarz bound $|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A||B|)\mathrm{Tr}(|A^\dagger||B^\dagger|)} \le \frac{1}{2}(\mathrm{Tr}(|A||B|) + \mathrm{Tr}(|A^\dagger||B^\dagger|))$, yielding $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$.
   - Exploratory exact commutant computation on $C_4$ ($V=4$) and the $2 \times 3$ grid ($V=6$) revealed `commutant_dim = 1` for all $k \ne V/2$ and `commutant_dim = 2` at exact half-filling $k = V/2$. Identified the exact algebraic mechanism: $\mathrm{Lie}\{S_b : b \in B_L\} = \mathfrak{so}(L^2/2, L^2/2)$, whose exterior powers $\bigwedge^k \mathbb{C}^{L^2}$ are irreducible for $k \ne L^2/2$ and split under the Hodge star $\star_\Sigma$ at $k = L^2/2$. Confirmed exact ground-state degeneracy on $C_4$ at $k=2$ and strict uniqueness + $W(\boldsymbol{\tau}) \succ 0$ + $S_{\mathrm{tot}} = 0$ for all $k \ne L^2/2$.
3. **Exact Boundary Regimes & Sum Rules (Theorems 2--4):**
   - Proved unconditional $h = 0$ vanishing $S_L(t, \alpha, 0, \mu) = \langle N_\uparrow \rangle_L / L^4 \le L^{-2} \to 0$ using only idempotency $P_{\boldsymbol{\tau}}^2 = P_{\boldsymbol{\tau}}$ of free-fermion ground-state projectors.
   - Proved the exact bond operator identity $K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$ and the exact second-order Schrieffer-Wolff effective Hamiltonian $H_{\mathrm{eff}}^{(2)}$ at large $h$.
   - Computed the exact double commutator $[P, [H_L, P^\dagger]] = 2t \sum_b (1 + \alpha \tau_b^z) K_b - 2\mu(L^2 - N)$, yielding the explicit Task $\implies$ Milestone 1 bound $\chi_L \ge (S_L L^2 + 1 - \bar n_L)^2 / (8t(1+|\alpha|) + 2|\mu|)$ and the exact Yang $SU(2)$ pseudospin upper bound $S \le 1/4$.
   - Proved the quantitative Jensen-Parseval quasiparticle Fermi-arc exclusion theorem and the elementary rational cold-spot convergence bound $\le 16 c_\Sigma^{-3/4} \Lambda^{1/4}$.
4. **Pure-Rational Finite-Cluster Certification & Conditional Reduction (Theorems 5--6):**
   - Built `verify_certificate.py` in pure Python 3 standard library (`fractions.Fraction`, `itertools`, `sys`, `time`; zero floats, zero `math` imports, `-O` guard exiting with code `2`).
   - Certified on the full $36 \times 36$ Hilbert space of the $3$-site L-shaped vertex cluster at $(t, \alpha, h) = (1, 1/2, 1)$ via exact rational Sylvester $LDL^T$ inertia and Davis-Kahan bounds: unique ground state $E_0 \in (-5.36003, -5.36002]$, gap $> 0.86$, strict positive definiteness $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$ for all four $\boldsymbol{\tau}$, and strict pairing enhancement $S_3(1, 1/2, 1) > 0.115016 > 1/9 = S_3(1, 1/2, 0)$.
   - Verified `16/16` positive checks and `12/12` negative controls in `0.1170s` (`ALL_CHECKS_PASSED`), and removed all temporary `_scratch/` files.
