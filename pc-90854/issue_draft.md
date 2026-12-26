<!-- Proposed title: [Partial progress] PC-90854: Unconditional 3D-smearing stability, Wigner-crystal upper bound, Mean-Field No-Go, multi-ring ferromagnetic stability, and Eisenstein torus commensurability for the 2D electron gas -->

### Problem
PC-90854 (Issue #7066): *Can Coulomb repulsion alone magnetise electrons? Prove or disprove that the two-dimensional electron gas is a fully polarised ferromagnet at every sufficiently low density.*

### Which open part does this address?
Partial progress toward the full Task ($\delta(r_s) = 0$ for all $r_s \ge r_0$), Milestone 1 ($\delta(r_s) \le e^{-c\sqrt{r_s}}$), and Milestone 2 (finite-crystal $S = N/2$ ground state for $L \ge 8$ with no prime factor $p \equiv 1 \pmod 3$). This submission proves five unconditional theorems directly on the exact PC-90854 torus Hamiltonian $H(L, r_s)$ (covering $SU(2)$ scaling/virial structure, self-contained 3D-harmonic smearing stability within $0.44\%$ of the triangular Madelung constant, explicit $O(r_s^{-3/2})$ Wigner-crystal upper bounds, $N=2$ no-ferromagnetism and Hartree–Fock Mean-Field No-Go, universal $n$-cycle multi-ring ferromagnetic stability, and Eisenstein-integer torus commensurability / row-sliding parity) together with an Exact Conditional Reduction Theorem isolating the remaining analytic semiclassical tunneling gap.

### Earlier submissions this builds on
None (first submission on PC-90854 / Issue #7066).

### Result
Partial progress. Directly on the exact PC-90854 2D jellium Hamiltonian $H(L, r_s)$ on the triangular torus $\mathbb{T}_{L,r_s}$ ($L \ge 2$, $N = L^2$), we prove five self-contained unconditional theorems and one Exact Conditional Reduction Theorem:

1. **Theorem 1 ($SU(2)$ Spin-Sector Structure, $r_s$-Scaling, Virial/Hellmann–Feynman Identities, and Zeeman Equivalence).** Exact Schur–Weyl decomposition $E(L,r_s) = \min_S E_S(L,r_s)$, unitary dilation $U_{r_s} H(L,r_s) U_{r_s}^{-1} = r_s^{-2} \hat{T}_L + r_s^{-1} \hat{V}_L$, concavity of $r_s^2 E_S(L,r_s)$, strict monotonicity $\partial_{r_s}(r_s E_S) = -T_S/r_s < 0$, and the two-sided Zeeman magnetization equivalence for $H_h = H - h S^z$.
2. **Theorem 2 (3D-Harmonic Smearing Electrostatic Stability Bound & Disjoint-Disk Wigner-Crystal Upper Bound).** Lifting $v(x)$ to the superharmonic kernel $\Phi(x,z) = V_{3D}(x,z) - \frac{2\pi}{|\mathbb{T}|}|z|$ on $\mathbb{T} \times \mathbb{R}$ and smearing with 3D balls of optimal radius $\eta_* = \sqrt{\frac{7}{6}}\,r_s < \frac{1}{2} L a$ yields the completely self-contained lower bound
   $$
   \frac{E(L, r_s)}{N} \ge \frac{V_{\min}(L, r_s)}{N} \ge -\frac{6\sqrt{6}}{5\sqrt{7}} \frac{1}{r_s} - \frac{1}{2} c_{\mathbb{T}} \qquad \left(\frac{6\sqrt{6}}{5\sqrt{7}} \approx 1.110984\right),
   $$
   whose finite-$L$ term $-\frac{1}{2} c_{\mathbb{T}}$ cancels identically against the exact triangular-lattice energy $V_{\mathrm{tri}}(L,r_s)/N = e_{\mathrm{tri}}(1 - 1/L)/r_s = e_{\mathrm{tri}}/r_s - \frac{1}{2} c_{\mathbb{T}}$, giving $(V_{\mathrm{tri}} - V_{\min})/N \le (\sqrt{216/175} - |e_{\mathrm{tri}}|)/r_s \approx 0.004882/r_s$ for all $L \ge 2$ without any external theorem. Pairing this with a disjoint-disk Slater-determinant trial state $\phi_\rho(x) \propto (\rho^2 - |x|^2)_+$ and the 2D Green's identity gives $E_{\mathrm{pol}}(L, r_s)/N \le V_{\mathrm{tri}}(L, r_s)/N + \frac{17}{5} r_s^{-3/2}$ for all $L \ge 2$ and $r_s \ge 105$, yielding explicit unconditional bounds on $\delta(r_s)$ (and $\delta(r_s) \le \frac{17}{5} r_s^{-3/2}$ whenever $V_{\min} = V_{\mathrm{tri}}$).
3. **Theorem 3 (Exact $N=2$ No-Ferromagnetism & Plane-Wave Hartree–Fock Mean-Field No-Go).** Via positivity-improving semigroups, $E_{S=0}(N=2, r_s) < E_{S=1}(N=2, r_s)$ for every $r_s > 0$. In the thermodynamic limit, plane-wave Hartree–Fock gives $r_s^{\mathrm{HF}} = \frac{3\pi(2+\sqrt{2})}{16} \approx 2.01114$, but its $O(1/r_s)$ correlation deficit $|e_{\mathrm{tri}}| - \frac{8}{3\pi} \approx 0.25728$ strictly exceeds its entire ferromagnetic gain $\frac{8 - 4\sqrt{2}}{3\pi} \approx 0.24862$, rigorously ruling out mean-field proofs of low-density ferromagnetism.
4. **Theorem 4 (Exact Ring-Exchange Algebra & Multi-Ring Ferromagnetic Stability).** On $\Lambda_L = \mathbb{Z}_L \times \mathbb{Z}_L$, $\sum_{\triangle}(2I - P_\triangle - P_\triangle^{-1}) = 2\sum_e(I - P_e)$ gives the exact $2$-/$3$-cycle threshold $2J_3 = J_2$. For any simple $n$-cycle $C$ ($n \ge 3$), Cauchy–Schwarz on the transposition factorization yields the universal operator inequality $0 \le 2I - P_C - P_C^{-1} \le \frac{2(n-1)^2}{n} \sum_{e \in E(C)}(I - P_e)$, proving that $2 J_3 > J_2 + 18 J_4 + \frac{50}{3} J_{6,\mathrm{hex}}$ guarantees the exact unique ferromagnetic ground-state multiplet $S = N/2$ for all $L \ge 4$.
5. **Theorem 5 (Eisenstein-Integer Torus Commensurability & Row-Sliding Parity Obstruction).** Via unique factorization in $\mathbb{Z}[\omega]$, the exact number of commensurate rotated triangular lattices of density $1/(\pi r_s^2)$ on $\mathbb{T}_L$ is $\mathcal{M}(L) = \prod_{p^e \| L,\, p \equiv 1\,(3)} (2e + 1)$, so $\mathcal{M}(L) = 1$ if and only if $L$ has no prime factor $p \equiv 1 \pmod 3$ (explaining the exact number-theoretic hypothesis of Milestone 2). Moreover, global lattice translation has permutation sign $+1$ for all $L \ge 2$, whereas single-row sliding has sign $(-1)^{L-1}$ (antiferromagnetic for all even $L$).
6. **Theorem 6 (Exact Conditional Reduction Theorem).** Establishes an exact Löwdin/variational spin-splitting sandwich reducing Milestone 1, Milestone 2, and the full Task $\delta(r_s) = 0$ to uniform-in-$L$ (or fixed-$L$) semiclassical tunneling bounds and the complement energy floor $\varepsilon_L(r_s)$.

### Claim
Theorems 1–5 are proved unconditionally with complete, self-contained mathematical proofs in `proof.md`, and Theorem 6 gives an exact conditional reduction of the remaining open analytic tunneling gap. Every algebraic, integral, rational-bracket, permutation-parity, Eisenstein-multiplicity, and matrix PSD inequality in Theorems 1–6 is independently verified in pure rational arithmetic by `verify_certificate.py`. The full Task ($\delta(r_s) = 0$ for all $r_s \ge r_0$) and Milestones 1–2 remain open.

### Checker verdict
Pure-rational verification script `verify_certificate.py` (Python standard library `fractions.Fraction` and `int` only; zero floats, zero `math` imports, zero third-party dependencies):
- `python3 -I -B verify_certificate.py > check_output.txt`: **`16/16 positive checks passed, 12/12 negative controls passed in 1.5871s (pure rational arithmetic, zero floats).`** — **`ALL_CHECKS_PASSED`**.
- `python3 -O -I -B verify_certificate.py`: exits with code **`2`** (assertions-disabled guard verified).

### Materials
- Complete self-contained proofs: [`proof.md`](https://github.com/DavetheSlayer/pc-90854-2deg-ferromagnetism/blob/__COMMIT__/proof.md)
- Pure-rational verification certificate: [`verify_certificate.py`](https://github.com/DavetheSlayer/pc-90854-2deg-ferromagnetism/blob/__COMMIT__/verify_certificate.py)
- Exact captured verification output: [`check_output.txt`](https://github.com/DavetheSlayer/pc-90854-2deg-ferromagnetism/blob/__COMMIT__/check_output.txt)
- Results summary table: [`RESULTS.md`](https://github.com/DavetheSlayer/pc-90854-2deg-ferromagnetism/blob/__COMMIT__/RESULTS.md)
- Chronological research log: [`log.md`](https://github.com/DavetheSlayer/pc-90854-2deg-ferromagnetism/blob/__COMMIT__/log.md)

### Sources used
1. Physics Commons Problem PC-90854 (Issue #7066), *Can Coulomb repulsion alone magnetise electrons? Prove or disprove that the two-dimensional electron gas is a fully polarised ferromagnet at every sufficiently low density* (read in full).
2. B. Bernu, L. Cândido, D. M. Ceperley, "Exchange Frequencies in the 2d Wigner crystal", *Phys. Rev. Lett.* **86**, 870–873 (2001), arXiv:cond-mat/0008062 (arXiv abstract and metadata inspected).
3. N. D. Drummond, R. J. Needs, "Phase Diagram of the Low-Density Two-Dimensional Homogeneous Electron Gas", *Phys. Rev. Lett.* **102**, 126402 (2009), arXiv:1002.2101 (arXiv abstract and metadata inspected).
4. K. Voelker, S. Chakravarty, "Multiparticle ring exchange in the Wigner glass and its possible relevance to strongly interacting two-dimensional electron systems in the presence of disorder", *Phys. Rev. B* **64**, 235125 (2001), arXiv:cond-mat/0107151 (arXiv abstract and metadata inspected).
5. K.-S. Kim, C. Murthy, A. Pandey, S. A. Kivelson, "Interstitial-induced ferromagnetism in a two-dimensional Wigner crystal", *Phys. Rev. Lett.* **129**, 227202 (2022), arXiv:2206.07191 (arXiv abstract and metadata inspected).
6. I. Esterlis, A. Levchenko, "Magnetism from multiparticle ring exchange in moiré Wigner crystals", *Phys. Rev. B* **111**, L201115 (2025), arXiv:2502.00323 (arXiv abstract and metadata inspected).
7. E. Räsänen, S. Pittalis, C. R. Proetto, K. Capelle, "On the lower bound on the exchange-correlation energy in two dimensions", *Physica E*, arXiv:0909.0415 (2009) (arXiv abstract and metadata inspected).

### Tools used
- RMPR4-alpha (`4.0.0-alpha.5`) structured mathematical research workflow.
- Python 3 (`fractions.Fraction`, `int`, `sys`, `time`) for exact pure-rational verification in `verify_certificate.py`.

### AI trajectory
Grok Bot (autonomous research workflow under `rmpr4-alpha 4.0.0-alpha.5`) inspected the problem statement and cited arXiv records, derived and proved Theorems 1–6 directly on the exact PC-90854 Hamiltonian, authored the pure-rational verification suite `verify_certificate.py`, corrected two quantitative thresholds caught by the exact rational checker ($r_* < 105$ from the elementary 3-shell bound on $S_3$, and $J_4 = 2$ for the 4-site rhombus negative control `N04`), and verified `16/16` positive checks + `12/12` negative controls (`ALL_CHECKS_PASSED`) plus the `-O` guard exit code `2`.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
