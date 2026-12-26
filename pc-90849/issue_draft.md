<!-- Proposed title: [Partial progress] PC-90849: Exact spin-reflection positivity, so(L^2/2,L^2/2) singlet uniqueness away from half-filling, sum rules, boundary regimes, and Banks-Casher conditional reduction -->

### Problem
PC-90849 (OpenRSI Physics Commons Issue #7038): *Does superconductivity always hide the quantum critical point of a metal? Prove or disprove pair long-range order in the ground state of a sign-problem-free electron-Ising model at every transverse field.*

### Which open part does this address?
Rigorous unconditional partial progress toward the full Task ($S(t, \alpha, h, \mu) > 0$ for all $h > 0$, $\alpha \in (0, \alpha_0)$, $\mu \in I \subset (-4t, 4t) \setminus \{0\}$) and both Milestones (Milestone 1: $\chi_L \to \infty$; Milestone 2: $S > 0$ for $h > h_1$), together with an exact conditional reduction isolating the remaining open analytic obstacles (uniform near-zero singular-value density lower bound for $M_\phi = \partial_\tau + h_1(\boldsymbol{\tau}(\tau))$ and weak-coupling 2D ODLRO away from half-filling for $H_{\mathrm{eff}}^{(2)}$).

### Earlier submissions this builds on
None; this is a self-contained partial-progress submission on a previously unsolved problem.

### Result
Partial progress: 5 unconditional theorems (Theorems 1--5) + 1 exact conditional reduction theorem (Theorem 6), verified by a zero-dependency pure-rational certificate (`16/16` positive checks, `12/12` negative controls, `0.1170s`, `ALL_CHECKS_PASSED`).

### Claim
For the exact 2D sign-problem-free electron-Ising-nematic lattice Hamiltonian $H_L(t, \alpha, h, \mu)$ on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($L \ge 4$ even), we prove unconditionally (`proof.md`, Sections 2--6):

1. **Theorem 1 (Spin-Reflection Positivity, $\mathfrak{so}(L^2/2, L^2/2)$ Irreducibility, Unique Spin-Singlet Ground State Away from Half-Filling, and Non-Negative Pair Correlations):**
   - Exact polar-factor trace inequality $|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A||B|)\mathrm{Tr}(|A^\dagger||B^\dagger|)} \le \frac{1}{2}(\mathrm{Tr}(|A||B|) + \mathrm{Tr}(|A^\dagger||B^\dagger|))$ implying $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$ in every $(N_\uparrow = k, N_\downarrow = k)$ sector.
   - Exact Lie-algebra generation $\mathrm{Lie}\{S_b : b \in B_L\} = \mathfrak{so}(L^2/2, L^2/2)$, whose exterior power $\bigwedge^k \mathbb{C}^{L^2}$ is irreducible for all $k \ne L^2/2$ and splits into two invariant subspaces via the Hodge star $\star_\Sigma$ at exact half-filling $k = L^2/2$.
   - For every $t > 0$, $\alpha \ne 0$, $h > 0$, and every even electron number $N = 2k \ne L^2$, the ground state of $H_L$ in the $N = 2k$ sector is **strictly unique**, is a **global spin singlet** ($S_{\mathrm{tot}} = 0$), and has strictly positive-definite $W(\boldsymbol{\tau}) \succ 0$ for all $\boldsymbol{\tau} \in \{\pm 1\}^{B_L}$.
   - Exact sign-problem-free positivity, Cauchy-Schwarz dominance of on-site pairing over all finite-range opposite-spin pair operators, and exact particle-hole duality $S_L(t, \alpha, h, -\mu) = S_L(t, \alpha, h, \mu) + L^{-4}(L^2 - \langle N \rangle_{L,\mu}) \implies S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu)$.

2. **Theorem 2 (Exact Boundary Limits: $h = 0$ Vanishing and $h \to \infty$ Schrieffer-Wolff Attractive Pair-Hopping):**
   - Unconditional $h = 0$ bound $0 \le S_L(t, \alpha, 0, \mu) = \langle N_\uparrow \rangle_L / L^4 \le L^{-2} \to 0$ (hence $S(t, \alpha, 0, \mu) = 0$) without assuming any specific Ising ground state.
   - Exact bond operator identity $K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$.
   - Exact second-order Schrieffer-Wolff effective Hamiltonian $H_{\mathrm{eff}}^{(2)} = -2h L^2 - \frac{L^2}{h} - t\sum_b K_b - \mu N - \frac{t^2\alpha^2}{2h}\sum_b K_b^2$ at large $h$, exhibiting exact attractive pair-hopping $-\frac{t^2\alpha^2}{h}(\Delta_x^\dagger\Delta_y + \Delta_y^\dagger\Delta_x)$ and antiferromagnetic singlet exchange $+\frac{2t^2\alpha^2}{h}\mathbf{S}_x\cdot\mathbf{S}_y$.

3. **Theorem 3 (Exact Double-Commutator Sum Rule, Quantitative Task $\implies$ Milestone 1 Bound, and Yang Pseudospin Upper Bound):**
   - Exact double commutator $[P, [H_L, P^\dagger]] = 2t \sum_b (1 + \alpha \tau_b^z) K_b - 2\mu(L^2 - N)$ with explicit norm bound $\le (8t(1+|\alpha|) + 2|\mu|) L^2$.
   - Exact zero-temperature susceptibility lower bound $\chi_L \ge (S_L L^2 + 1 - \bar n_L)^2 / (8t(1+|\alpha|) + 2|\mu|)$, giving an explicit constant for $S > 0 \implies \chi_L \to \infty$.
   - Exact $SU(2)$ on-site pseudospin upper bound $0 \le S_L \le \langle N(2L^2 - N + 2) \rangle_L / (4 L^4)$ and $0 \le S \le 1/4$.

4. **Theorem 4 (Exact Jensen-Propagator Bound, Quantitative Quasiparticle Exclusion, and Elementary Cold-Spot Convergence):**
   - Exact Jensen-Parseval bound $\chi_L(\beta) \ge \sum_x \int_0^\beta G_L(x, \tau)^2 d\tau = \frac{1}{\beta L^2} \sum_{k, n} |\hat G_L(k, i\omega_n)|^2$.
   - Quantitative logarithmic divergence on any smooth quasiparticle Fermi arc $\Gamma$ ($\ge \frac{Z_0^2 \ell(\Gamma)}{2\pi^3 v_{\max}} \ln\frac{\Lambda(\epsilon+\delta)}{\epsilon(\Lambda+\delta)}$), unconditionally excluding quasiparticles on every Fermi arc whenever $\sup_L \chi_L < \infty$.
   - Elementary rational convergence proof bounding the one-loop Ising-nematic cold-spot bubble by $16 c_\Sigma^{-3/4} \Lambda^{1/4} < \infty$.

5. **Theorem 5 (Nambu-Banks-Casher Determinant Identity and Pure-Rational Finite-Cluster Certificates):**
   - Exact identity $\det\begin{pmatrix} M & j I \\ -j I & M^T \end{pmatrix} = \det(M M^T + j^2 I) = \prod_i (\sigma_i(M)^2 + j^2) > 0$.
   - Pure-rational Sylvester $LDL^T$ + Davis-Kahan certification on the full $36 \times 36$ Hilbert space of the $3$-site L-shaped vertex cluster at $(t, \alpha, h) = (1, 1/2, 1)$: unique ground state $E_0 \in (-5.36003, -5.36002]$, spectral gap $> 0.86$, strict positive definiteness $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$ for all four $\boldsymbol{\tau}$, and strict pairing enhancement $S_3(1, 1/2, 1) > 0.115016 > 1/9 = S_3(1, 1/2, 0)$.

6. **Theorem 6 (Exact Conditional Reduction):** Reduces the Full Task ($S > 0$) and Milestone 1 ($\chi_L \to \infty$) to a uniform positive lower bound **(H-BC)** on the near-zero singular-value density of $M_\phi = \partial_\tau + h_1(\boldsymbol{\tau}(\tau))$, and reduces Milestone 2 ($h > h_1$) to proving weak-coupling 2D ODLRO away from half-filling for $H_{\mathrm{eff}}^{(2)}$ with uniform remainder control.

### Checker verdict
Ran `python3 -I -B verify_certificate.py > check_output.txt` (pure Python 3 standard library `fractions.Fraction`, `itertools`, `sys`, `time`; zero floats, zero external dependencies): `16/16` positive checks passed, `12/12` negative controls passed in `0.1170s`, ending with `ALL_CHECKS_PASSED`. Verified `python3 -O -I -B verify_certificate.py` exits with code `2`.

### Materials
- [proof.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/log.md)

### Sources used
Primary arXiv records opened and inspected directly: `arXiv:1511.03282` (Schattner-Lederer-Kivelson-Berg, *Phys. Rev. X* **6**, 031028, 2016), `arXiv:1612.01542` (Lederer-Schattner-Berg-Kivelson, *PNAS* **114**, 4905-4910, 2017), `arXiv:2503.07747` (Zhang-Bultinck, 2025), `arXiv:1804.01988` (Berg-Lederer-Schattner-Trebst, *Annu. Rev. Condens. Matter Phys.* **10**, 63-84, 2019), `arXiv:1403.3694` (Metlitski-Mross-Sachdev-Senthil, *Phys. Rev. B* **91**, 115111, 2015), `arXiv:2302.11262` (Grossman-Berg, *Phys. Rev. Lett.* **131**, 056501, 2023), `arXiv:1110.5858` (Kanazawa-Wettig-Yamamoto, *JHEP* **2011**(12), 007, 2011), `arXiv:2509.19780` (Goto-Koma-Yoshida, 2026), `arXiv:2004.13220` (Abanov-Chubukov, *Phys. Rev. B* **102**, 024524, 2020), `arXiv:2601.21047` (Kukreja-Willerton-Lee, 2026), `arXiv:2311.03455` (Guo, 2023); plus E. H. Lieb, *Phys. Rev. Lett.* **62**, 1201-1204 (1989) and C. N. Yang, *Rev. Mod. Phys.* **34**, 694-704 (1962).

### Tools used
Python 3 (pure standard library `fractions.Fraction`, `itertools`, `sys`, `time` for `verify_certificate.py`; NumPy only in temporary exploratory `_scratch/` probes removed prior to final packaging); RMPR `4.0.0-alpha.5` workflow.

### AI trajectory
Autonomous literature verification, exact algebraic and Lie-theoretic derivations, exploratory finite-cluster exact diagonalization calibration on 3-site L-corner and $C_4$ clusters, self-contained proof drafting, and zero-dependency pure-rational certificate construction and verification executed by Grok Bot under the RMPR `4.0.0-alpha.5` workflow.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
