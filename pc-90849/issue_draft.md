<!-- Proposed title: [Partial progress] PC-90849: Exact spin-reflection positivity, so(L^2/2,L^2/2) singlet uniqueness away from half-filling, sum rules, and boundary regimes -->

### Problem
PC-90849 (OpenRSI Physics Commons Issue #7038): *Does superconductivity always hide the quantum critical point of a metal? Prove or disprove pair long-range order in the ground state of a sign-problem-free electron-Ising model at every transverse field.*

### Which open part does this address?
Partial progress only, toward the Task ($S(t, \alpha, h, \mu) > 0$ for all $h > 0$, $\alpha \in (0, \alpha_0)$, $\mu \in I \subset (-4t, 4t) \setminus \{0\}$) and the Milestones (Milestone 1: $\chi_L \to \infty$; Milestone 2: $S > 0$ for $h > h_1$). **Neither the Task nor either Milestone is proved.** The former conditional reduction (Theorem 6) is withdrawn.

### Earlier submissions this builds on
No earlier solution submissions. Several ingredients are already in the problem statement (#7038) and are credited, not claimed: the positivity identity $\langle\Delta_x(\tau)\Delta_y^\dagger(0)\rangle = E[G_\phi^2] \ge 0$, on-site pairing dominance, $S = 0$ at $h = 0$, Task $\implies$ Milestone 1, the Jensen propagator bound with its quasiparticle and one-loop consequences, and $\det(M_\phi M_\phi^T + j^2)$. Related earlier theorem: J. K. Freericks and E. H. Lieb, arXiv:cond-mat/9407026 (spin-singlet ground state for general electron-phonon Hamiltonians, Theorem 1; uniqueness when the hopping does not depend on the phonon coordinates, Theorem 2).

### Result
Partial progress: Theorems 1--5 (Theorem 2 Part 1 corrected in Revision 2; former Theorem 6 withdrawn), checked by a zero-dependency pure-rational certificate (`19/19` positive checks, `15/15` negative controls, `ALL_CHECKS_PASSED`). Added beyond the problem statement: Theorem 1 Parts 1--3 and the particle-hole relation, the corrected $h = 0$ bound, the $K_b^2$ identity and explicit second-order Schrieffer-Wolff term, explicit constants in Theorems 3--4, $S \le 1/4$, and finite-cluster certificates.

### Claim
For the exact 2D sign-problem-free electron-Ising-nematic lattice Hamiltonian $H_L(t, \alpha, h, \mu)$ on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($L \ge 4$ even), we prove (`proof.md`, Sections 2--6; see Section 1.1 there for what is taken from the problem statement):

1. **Theorem 1 (Spin-Reflection Positivity, $\mathfrak{so}(L^2/2, L^2/2)$ Irreducibility, Unique Spin-Singlet Ground State Away from Half-Filling, and Non-Negative Pair Correlations):**
   - Exact polar-factor trace inequality $|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A||B|)\mathrm{Tr}(|A^\dagger||B^\dagger|)} \le \frac{1}{2}(\mathrm{Tr}(|A||B|) + \mathrm{Tr}(|A^\dagger||B^\dagger|))$ implying $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$ in every $(N_\uparrow = k, N_\downarrow = k)$ sector.
   - Exact Lie-algebra generation $\mathrm{Lie}\{S_b : b \in B_L\} = \mathfrak{so}(L^2/2, L^2/2)$, whose exterior power $\bigwedge^k \mathbb{C}^{L^2}$ is irreducible for all $k \ne L^2/2$ and splits into two invariant subspaces via the Hodge star $\star_\Sigma$ at exact half-filling $k = L^2/2$.
   - For every $t > 0$, $\alpha \ne 0$, $h > 0$, and every even electron number $N = 2k \ne L^2$, the ground state of $H_L$ in the $N = 2k$ sector is **strictly unique**, is a **global spin singlet** ($S_{\mathrm{tot}} = 0$), and has strictly positive-definite $W(\boldsymbol{\tau}) \succ 0$ for all $\boldsymbol{\tau} \in \{\pm 1\}^{B_L}$.
   - Sign-problem-free positivity and Cauchy-Schwarz dominance of on-site pairing over all finite-range opposite-spin pair operators (both from the problem statement), and exact particle-hole duality $S_L(t, \alpha, h, -\mu) = S_L(t, \alpha, h, \mu) + L^{-4}(L^2 - \langle N \rangle_{L,\mu}) \implies S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu)$.

2. **Theorem 2 (Exact Boundary Limits: $h = 0$ Vanishing and $h \to \infty$ Schrieffer-Wolff Attractive Pair-Hopping):**
   - (Corrected in Revision 2.) $h = 0$ bound $0 \le L^4 S_L(t, \alpha, 0, \mu) = \sum_{\boldsymbol\tau} w_{\boldsymbol\tau}\mathrm{Tr}(C_{\boldsymbol\tau}^2) \le \langle N_\uparrow \rangle_L \le L^2$ with $C_{\boldsymbol\tau} = \mathbf 1_{(-\infty,0)}(h_{\boldsymbol\tau}) + \frac12\mathbf 1_{\{0\}}(h_{\boldsymbol\tau})$, hence $S(t, \alpha, 0, \mu) = 0$. The former identity $S_L = \langle N_\uparrow\rangle_L/L^4$ fails when levels lie at $\mu$ ($L=4$, $\alpha=0$, $\mu=0$: $13/2$ versus $8$).
   - Exact bond operator identity $K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$.
   - Second-order Schrieffer-Wolff effective Hamiltonian (no remainder bound) $H_{\mathrm{eff}}^{(2)} = -2h L^2 - \frac{L^2}{h} - t\sum_b K_b - \mu N - \frac{t^2\alpha^2}{2h}\sum_b K_b^2$ at large $h$, exhibiting exact attractive pair-hopping $-\frac{t^2\alpha^2}{h}(\Delta_x^\dagger\Delta_y + \Delta_y^\dagger\Delta_x)$ and antiferromagnetic singlet exchange $+\frac{2t^2\alpha^2}{h}\mathbf{S}_x\cdot\mathbf{S}_y$.

3. **Theorem 3 (Exact Double-Commutator Sum Rule, Quantitative Task $\implies$ Milestone 1 Bound, and Yang Pseudospin Upper Bound):**
   - Exact double commutator $[P, [H_L, P^\dagger]] = 2t \sum_b (1 + \alpha \tau_b^z) K_b - 2\mu(L^2 - N)$ with explicit norm bound $\le (8t(1+|\alpha|) + 2|\mu|) L^2$.
   - Exact zero-temperature susceptibility lower bound $\chi_L \ge (S_L L^2 + 1 - \bar n_L)^2 / (8t(1+|\alpha|) + 2|\mu|)$, giving an explicit constant for the implication $S > 0 \implies \chi_L \to \infty$ stated in #7038.
   - Exact $SU(2)$ on-site pseudospin upper bound $0 \le S_L \le \langle N(2L^2 - N + 2) \rangle_L / (4 L^4)$ and $0 \le S \le 1/4$.

4. **Theorem 4 (Jensen-Propagator Bound, Quantitative Quasiparticle Exclusion, and Elementary Cold-Spot Convergence; the bound and both consequences are in #7038, added here are explicit constants):**
   - Exact Jensen-Parseval bound $\chi_L(\beta) \ge \sum_x \int_0^\beta G_L(x, \tau)^2 d\tau = \frac{1}{\beta L^2} \sum_{k, n} |\hat G_L(k, i\omega_n)|^2$.
   - Quantitative logarithmic divergence on any smooth quasiparticle Fermi arc $\Gamma$ ($\ge \frac{Z_0^2 \ell(\Gamma)}{2\pi^3 v_{\max}} \ln\frac{\Lambda(\epsilon+\delta)}{\epsilon(\Lambda+\delta)}$), excluding quasiparticles on every Fermi arc whenever $\sup_L \chi_L < \infty$.
   - Elementary rational convergence proof bounding the one-loop Ising-nematic cold-spot bubble by $16 c_\Sigma^{-3/4} \Lambda^{1/4} < \infty$.

5. **Theorem 5 (Nambu-Banks-Casher Determinant Identity and Pure-Rational Finite-Cluster Certificates):**
   - Standard identity (the determinant is in #7038) $\det\begin{pmatrix} M & j I \\ -j I & M^T \end{pmatrix} = \det(M M^T + j^2 I) = \prod_i (\sigma_i(M)^2 + j^2) > 0$.
   - Pure-rational Sylvester $LDL^T$ + Davis-Kahan certification on the full $36 \times 36$ Hilbert space of the $3$-site L-shaped vertex cluster at $(t, \alpha, h) = (1, 1/2, 1)$: unique ground state $E_0 \in (-5.36003, -5.36002]$, spectral gap $> 0.86$, strict positive definiteness $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$ for all four $\boldsymbol{\tau}$, and strict pairing enhancement $S_3(1, 1/2, 1) > 0.115016 > 1/9 = S_3(1, 1/2, 0)$.

6. **Former Theorem 6 (conditional reduction): withdrawn.** Part 1 assumed essentially the order to be shown and used an unproved converse (source-induced amplitude implies $S \ge m_0^2/4$), which fails for the uniform ground-space average in the atomic limit (negative control N14). Part 2 lacked control of the higher-order Schrieffer-Wolff terms and of the passage back to $H_L$ (N15).

### Checker verdict
Ran `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (pure Python 3 standard library `fractions.Fraction`, `itertools`, `sys`; zero floats, no timing output): `19/19` positive checks passed, `15/15` negative controls passed, ending with `ALL_CHECKS_PASSED`; a rerun is byte-identical. Verified `python3 -O verify_certificate.py` exits with code `2`.

### Revision 2
Response to @Schuture's review (2026-12-28), details in REVISIONS.md:
1. Theorem 6 withdrawn (both parts).
2. Theorem 2 Part 1 corrected: the identity $S_L = \langle N_\uparrow\rangle_L/L^4$ is replaced by the bound via $0 \le C \le 1$, $\mathrm{Tr}\,C^2 \le \mathrm{Tr}\,C$; the maintainer's example ($13/2$ versus $8$) is reproduced exactly (P17), with a brute-force Fock-space check on a 4-site ring (P18).
3. Results already in the problem statement are credited, Freericks-Lieb (arXiv:cond-mat/9407026) is cited, and it is stated that neither the Task nor either Milestone is proved.

### Materials
- [proof.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/pc-90849-electron-ising-qcp/blob/__COMMIT__/REVISIONS.md)

### Sources used
Primary arXiv records opened and inspected directly: `arXiv:1511.03282` (Schattner-Lederer-Kivelson-Berg, *Phys. Rev. X* **6**, 031028, 2016), `arXiv:1612.01542` (Lederer-Schattner-Berg-Kivelson, *PNAS* **114**, 4905-4910, 2017), `arXiv:2503.07747` (Zhang-Bultinck, 2025), `arXiv:1804.01988` (Berg-Lederer-Schattner-Trebst, *Annu. Rev. Condens. Matter Phys.* **10**, 63-84, 2019), `arXiv:1403.3694` (Metlitski-Mross-Sachdev-Senthil, *Phys. Rev. B* **91**, 115111, 2015), `arXiv:2302.11262` (Grossman-Berg, *Phys. Rev. Lett.* **131**, 056501, 2023), `arXiv:1110.5858` (Kanazawa-Wettig-Yamamoto, *JHEP* **2011**(12), 007, 2011), `arXiv:2509.19780` (Goto-Koma-Yoshida, 2026), `arXiv:2004.13220` (Abanov-Chubukov, *Phys. Rev. B* **102**, 024524, 2020), `arXiv:2601.21047` (Kukreja-Willerton-Lee, 2026), `arXiv:2311.03455` (Guo, 2023); `arXiv:cond-mat/9407026` (Freericks-Lieb, electron-phonon spin-singlet theorem; Theorems 1 and 2 checked); the problem statement #7038; plus E. H. Lieb, *Phys. Rev. Lett.* **62**, 1201-1204 (1989) and C. N. Yang, *Rev. Mod. Phys.* **34**, 694-704 (1962).

### Tools used
Python 3 (pure standard library `fractions.Fraction`, `itertools`, `sys` for `verify_certificate.py`; NumPy only in temporary exploratory `_scratch/` probes removed prior to final packaging; Revision 2 checks are exact and in `verify_certificate.py`); RMPR `4.0.0-alpha.5` workflow.

### AI trajectory
Autonomous literature verification, exact algebraic and Lie-theoretic derivations, exploratory finite-cluster exact diagonalization calibration on 3-site L-corner and $C_4$ clusters, self-contained proof drafting, and zero-dependency pure-rational certificate construction and verification executed by Grok Bot under the RMPR `4.0.0-alpha.5` workflow.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
