<!-- Proposed title: [Partial progress] PC-90846: Dual Pekar scaling of alpha_c(kappa), universal action bounds S ~ alpha^-4, subcritical T=infinity phase, supercritical dressed-vacuum bounds, phonon kinematics, and exact conditional reduction -->

### Problem
PC-90846 (`#6884`): How long does an electron stay free before it traps itself? Prove or disprove the tunnelling law $\varepsilon \log T(\varepsilon) \to 2S(\alpha, \kappa)$ for a lattice electron on $\mathbb{Z}^3$ coupled to slow dispersive optical phonons.

### Which open part does this address?
Unconditional partial progress directly on the exact infinite-lattice Lee--Low--Pines Hamiltonian $H_\varepsilon$, survival lifetime $T(\varepsilon)$, adiabatic potential $U(q)$, critical coupling $\alpha_c(\kappa)$, and tunnelling action $S(\alpha, \kappa)$ of PC-90846 across all $\kappa > 0$ and $\alpha > 0$, together with an exact conditional reduction of the full Task. The full Task ($\lim_{\varepsilon\to 0^+}\varepsilon\log T(\varepsilon) = 2S(\alpha,\kappa)$) and Milestones 1--2 remain open.

### Earlier submissions this builds on
None (first submission on PC-90846).

### Result
Partial progress (five unconditional self-contained theorems plus an Exact Conditional Reduction Theorem, backed by a pure-rational Python verification certificate).

### Claim
For the exact PC-90846 model on $\mathbb{Z}^3$ with dispersive optical branch $\omega(p) = (1 + 2\kappa\sum_{j=1}^3(1-\cos p_j))^{1/2}$, Lee--Low--Pines zero-momentum Hamiltonian $H_\varepsilon$, survival lifetime $T(\varepsilon)$, adiabatic potential $U(q)$, critical coupling $\alpha_c(\kappa)$, and tunnelling action $S(\alpha,\kappa)$, we prove:

1. **Theorem 1 (Dual Pekar Variational Principle, Exact Discrete 3D Loomis--Whitney Sobolev Constants, and Sharp Scaling of $\alpha_c(\kappa)$):** Exact dual identity $\inf_{q\in\ell^2} U(q) = \inf_{\|\psi\|=1}(\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi\rangle - \frac{\alpha^2}{2}\langle |\psi|^2, D^{-1}|\psi|^2\rangle)$ and $\alpha_c(\kappa)^2 = \inf_{\|\psi\|=1} \frac{2\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi\rangle}{\langle |\psi|^2, D^{-1}|\psi|^2\rangle}$; self-contained proofs of $\|\psi\|_{\ell^3}^4 \le \frac13\|\psi\|_{\ell^2}^2\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi\rangle$ and $\|\psi\|_{\ell^6}^2 \le \frac43\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi\rangle$; exact two-sided asymptotic law $6\max(1, \frac{29}{10}\sqrt{\kappa}) < \alpha_c(\kappa)^2 < 250(1+\sqrt{\kappa})$ (hence $\alpha_c(\kappa) \asymp (1+\kappa)^{1/4}$ uniformly on $[0,\infty)$); monotonicity and continuity of $\kappa \mapsto \alpha_c(\kappa)$; and exact rational Neumann-series certification via the 7-site state $\psi_{1/10}$ that $\alpha_c(0.005)^2/2 \le 5.6262 < 6$ and $\alpha_c(0.05)^2/2 \le 7.0095 < 8$, certifying $\inf U < 0$ at all three numerical benchmark points in `#6884`.
2. **Theorem 2 (Non-Negativity Reduction, Universal Action Lower Bound, Closed-Form Ray Upper Bound, and Large-$\alpha$ Scaling):** Rigorous proof of $U(|q|) \le U(q)$, restriction of $S(\alpha,\kappa)$ to $q \ge 0$, and monotonicity in $\alpha$ and $\kappa$; exact Gagliardo--Nirenberg bound $\inf\operatorname{spec} h(q) + 6 \ge -\frac14\alpha^4\|q\|_{\ell^2}^4$, barrier height $B(\alpha,\kappa) \ge \frac{1}{4\alpha^4}$, and universal action lower bound $S(\alpha,\kappa) \ge \frac{2}{3\alpha^4}$ for all $\kappa \ge 0, \alpha > \alpha_c(\kappa)$; exact closed-form convex-secant ray upper bound $S(\alpha,\kappa) \le \|q_1\|_{\ell^2}\sqrt{2a}\frac{t_0(4t_1-t_0)}{6}$; and matching large-$\alpha$ discrete-lattice scaling $\frac{2}{3\alpha^4} \le S(\alpha,\kappa) < \frac{19000}{\alpha^4}$ for all $\alpha^2 \ge \frac{4000}{81}\max(1,\sqrt{20\kappa})$.
3. **Theorem 3 (Exact Fock-Space Operator Inequalities, Subcritical Spectral Gap, and Unconditional $T(\varepsilon) = \infty$ Phase):** Pure-rational enclosure $\frac16 < G_3(0) \le 0.385499 < \frac25$; exact Fock-space quadratic-form inequality $\langle \psi, (H_\varepsilon+6)\psi\rangle \ge -\frac{\alpha^2 G_3(\kappa)}{2}\varepsilon\|\psi_0\|^2 + \sum_{n\ge 1}(n - \frac{\alpha^2 G_3(0)}{2}(n+1))\varepsilon\|\psi_n\|^2$; existence of a unique simple isolated ground state $\Phi_\varepsilon$ with spectral gap $\ge (1 - \alpha^2 G_3(0))\varepsilon$ and overlap $|\langle \Omega, \Phi_\varepsilon\rangle|^2 \ge \frac{1 - \alpha^2 G_3(0)}{1 - \frac12\alpha^2 G_3(0)}$ whenever $\alpha^2 G_3(0) < 1$; and unconditional infinite lifetime $T(\varepsilon) = \infty$ for all $\varepsilon > 0$ whenever $\alpha^2 G_3(0) \le \frac14$ (survival $\ge \frac{25}{49} > \frac12$), and for all sufficiently small $\varepsilon > 0$ whenever $\alpha^2 G_3(0) < 1$.
4. **Theorem 4 (Supercritical Quantum Lifetime Lower Bounds via Dressed Quasimodes):** Exact vacuum variance $\operatorname{Var}_\Omega(H_\varepsilon) = \frac{\alpha^2 I_1(\kappa)}{2}\varepsilon$ yielding $T(\varepsilon) \ge \frac{\pi}{4\alpha\sqrt{I_1(\kappa)/2}}\varepsilon^{-1/2}$; self-consistent 1-phonon dressed vacuum $\Psi_1$ yielding $T(\varepsilon) = \Omega(\varepsilon^{-3/4})$; 2-phonon dressed vacuum $\Psi_2$ yielding $T(\varepsilon) \ge \frac{1}{3\alpha^3\varepsilon}$ for all $0 < \varepsilon \le (\frac{3}{20\alpha})^4$ (all $\alpha > 0, \kappa \ge 0$); and exact diagnosis of the $O(1)$ 1-phonon self-energy obstruction in bare Rayleigh--Schrödinger iteration.
5. **Theorem 5 (Exact 3D Phonon Kinematics, Multi-Phonon Band-Overlap Threshold, and Resonant-Breather Failure Theorem):** Exact 3D maximum group velocity $v_{\max}(\kappa) = \frac{\sqrt{1+12\kappa}-1}{2\sqrt{3}} > v_{\mathrm{axis}}(\kappa) = \frac{\sqrt{1+4\kappa}-1}{2}$ attained along the body diagonals; exact multi-phonon band-merging threshold $m_*(\kappa) = \lceil(\sqrt{1+12\kappa}-1)^{-1}\rceil$ ($m_*(0.005) = 34$, $m_*(0.05) = 4$); and an exact quantitative two-level resonant-tunnelling failure theorem proving $T \le \frac{\pi}{2V}$ at near-resonance $|E_0 - E_1| \le V$ with leakage $r_0 + r_1 \le \frac{1}{20}V$, rigorously confirming failure of $\varepsilon\log T \to 2S$ whenever a slow-decaying breather with $S_b < 2S$ resonates.
6. **Theorem 6 (Exact Conditional Reduction Theorem):** Self-contained Feshbach--Schur / Lorentzian $L^1$-comparison proof that **(Input A: sharp Agmon--WKB interior barrier quasimode with boundary coupling $\sigma_\varepsilon = e^{-(S+o(1))/\varepsilon}$)** plus **(Input B: polynomial non-resonant exterior limiting-absorption bound and radiative spectral-density lower bound $\Gamma_0 \ge c\varepsilon^M\sigma_\varepsilon^2$)** unconditionally imply $\lim_{\varepsilon\to 0^+}\varepsilon\log T(\varepsilon) = 2S(\alpha,\kappa)$.

### Checker verdict
`python3 -I -B verify_certificate.py` passed all **16/16 positive checks** and **12/12 adversarial negative controls** (`ALL_CHECKS_PASSED`) in `0.1189s` using pure Python 3 `fractions.Fraction` and integer arithmetic (zero floats, zero `math` imports); `python3 -O -I -B verify_certificate.py` exits with code `2`.

### Materials
- Complete rigorous proof: https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90846/proof.md
- Pure-rational verifier: https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90846/verify_certificate.py
- Verifier output: https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90846/check_output.txt
- Results summary: https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90846/RESULTS.md
- Research log: https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90846/log.md

### Sources used
- PC-90846 problem statement (`#6884`, https://github.com/OpenRSI-Foundation/physics-commons/issues/6884). All proofs in `proof.md` and all computations in `verify_certificate.py` are completely self-contained from first principles without relying on unverified external theorems.

### Tools used
Python 3 (`fractions.Fraction` and exact integer arithmetic only, `-I -B` isolated mode) for the pure-rational verification certificate (`verify_certificate.py`); `rmpr4-alpha` (`4.0.0-alpha.5`) workflow for structured proof development, hostile verification, and audit.

### AI trajectory
Developed under the `rmpr4-alpha` (`4.0.0-alpha.5`) mathematical research workflow with Grok Bot: analyzed the exact Lee--Low--Pines Fock-space Hamiltonian and adiabatic potential, derived the discrete 3D Loomis--Whitney Sobolev constants and dual Pekar scaling $\alpha_c(\kappa) \asymp (1+\kappa)^{1/4}$, proved the universal lower bound $S(\alpha,\kappa) \ge \frac{2}{3\alpha^4}$ and matching large-$\alpha$ tent upper bound, derived the Fock-space subcritical spectral gap ($T(\varepsilon) = \infty$) and 1-/2-phonon supercritical dressed-vacuum lifetime bounds while catching and refining the exact $\kappa$-dependent $G_3(\kappa)$ ground-state bound during hostile audit, proved the exact 3D phonon group velocity and resonant-breather failure theorem, proved the Feshbach--Schur conditional reduction, and verified all 16 positive checks and 12 negative controls in pure rational arithmetic.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
