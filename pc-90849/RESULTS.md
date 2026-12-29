# PC-90849 Results Summary

**Problem:** PC-90849 (OpenRSI Physics Commons Issue #7038) — *Does superconductivity always hide the quantum critical point of a metal? Prove or disprove pair long-range order in the ground state of a sign-problem-free electron-Ising model at every transverse field.*

**Status (Revision 2, 2026-12-28):** Partial progress only. **Neither the Task nor either Milestone is proved.** Five theorems (several of them explicit-constant refinements of facts already in the problem statement #7038, see `proof.md` Section 1.1), the former Theorem 6 is **withdrawn**, Theorem 2 Part 1 is **corrected**, plus a pure-rational verification certificate (`19/19` positive checks, `15/15` negative controls, `ALL_CHECKS_PASSED`, `-O` exit code `2`). Point-by-point record: `REVISIONS.md`.

**Credit.** Already in the problem statement (#7038), not claimed as new: the positivity identity $\langle \Delta_x(\tau)\Delta_y^\dagger(0)\rangle = E[G_\phi^2] \ge 0$, on-site pairing dominance, $S = 0$ at $h = 0$, Task $\implies$ Milestone 1, the Jensen propagator bound with its quasiparticle and one-loop consequences, and $\det(M_\phi M_\phi^T + j^2)$. Added here: Theorem 1 Parts 1--3 and the particle-hole relation, the corrected $h=0$ bound, the $K_b^2$ identity and explicit second-order Schrieffer-Wolff term, explicit constants in Theorems 3--4, the bound $S \le 1/4$, and the finite-cluster certificates. Related earlier theorem: Freericks and Lieb, arXiv:cond-mat/9407026 (spin-singlet ground states of electron-phonon Hamiltonians, Theorem 1; uniqueness when the hopping does not depend on the phonon coordinates, Theorem 2).

## Theorems (`proof.md`)

1. **Theorem 1 (Spin-Reflection Positivity, $\mathfrak{so}(L^2/2, L^2/2)$ Irreducibility, Unique Spin-Singlet Ground State Away from Half-Filling, and Non-Negative Pair Correlations):**
   - Proves the exact polar-factor trace inequality $|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A||B|)\mathrm{Tr}(|A^\dagger||B^\dagger|)} \le \frac{1}{2}(\mathrm{Tr}(|A||B|) + \mathrm{Tr}(|A^\dagger||B^\dagger|))$ and $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$. 
   - Proves $\mathrm{Lie}\{S_b : b \in B_L\} = \mathfrak{so}(L^2/2, L^2/2)$ on $\Lambda_L$ ($L \ge 4$ even), which acts irreducibly on $\bigwedge^k \mathbb{C}^{L^2}$ for all $k \ne L^2/2$ and splits via the Hodge star $\star_\Sigma$ at half-filling $k = L^2/2$.
   - Deduces that for every $t > 0$, $\alpha \ne 0$, $h > 0$, and every even $N = 2k \ne L^2$, the ground state of $H_L$ is **strictly unique**, is a **global spin singlet** ($S_{\mathrm{tot}} = 0$), and satisfies $W(\boldsymbol{\tau}) \succ 0$ for all $\boldsymbol{\tau} \in \{\pm 1\}^{B_L}$.
   - Restates the sign-problem-free positivity and on-site pair dominance from the problem statement (#7038), and adds the exact particle-hole duality $S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu)$.

2. **Theorem 2 (Exact Boundary Limits: $h = 0$ Vanishing and $h \to \infty$ Schrieffer-Wolff Attractive Pair-Hopping):**
   - (Corrected in Revision 2.) Proves $0 \le L^4 S_L(t, \alpha, 0, \mu) = \sum_{\boldsymbol\tau} w_{\boldsymbol\tau} \mathrm{Tr}(C_{\boldsymbol\tau}^2) \le \langle N_\uparrow \rangle_L \le L^2$, with $C_{\boldsymbol\tau} = \mathbf 1_{(-\infty,0)}(h_{\boldsymbol\tau}) + \frac12 \mathbf 1_{\{0\}}(h_{\boldsymbol\tau})$, hence $S(t,\alpha,0,\mu) = 0$. The former identity $S_L = \langle N_\uparrow\rangle_L/L^4$ is false when levels lie at $\mu$ ($L = 4$, $\alpha = 0$, $\mu = 0$: $13/2$ versus $8$).
   - Proves the exact bond operator identity $K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$.
   - Derives the second-order Schrieffer-Wolff effective Hamiltonian (no remainder bound) $H_{\mathrm{eff}}^{(2)}$ at large $h$, exhibiting exact attractive pair-hopping $-\frac{t^2\alpha^2}{h}(\Delta_x^\dagger\Delta_y + \Delta_y^\dagger\Delta_x)$ and antiferromagnetic singlet exchange $+\frac{2t^2\alpha^2}{h}\mathbf{S}_x\cdot\mathbf{S}_y$.

3. **Theorem 3 (Exact Double-Commutator Sum Rule, Quantitative Task $\implies$ Milestone 1 Bound, and Yang Pseudospin Upper Bound):**
   - Computes $[P, [H_L, P^\dagger]] = 2t \sum_b (1 + \alpha \tau_b^z) K_b - 2\mu(L^2 - N)$ with norm $\le (8t(1+|\alpha|) + 2|\mu|) L^2$.
   - Proves $\chi_L \ge (S_L L^2 + 1 - \bar n_L)^2 / (8t(1+|\alpha|) + 2|\mu|)$, giving an explicit constant for the Task $\implies$ Milestone 1 implication stated in #7038.
   - Proves the exact $SU(2)$ pseudospin upper bound $S_L \le \frac{\langle N(2L^2 - N + 2)\rangle_L}{4L^4}$ and $S \le 1/4$.

4. **Theorem 4 (Jensen-Propagator Bound, Quantitative Quasiparticle Exclusion, and Cold-Spot Convergence; the bound and both consequences are in #7038, added here are explicit constants):**
   - Proves $\chi_L(\beta) \ge \sum_x \int_0^\beta G_L(x,\tau)^2 d\tau = \frac{1}{\beta L^2}\sum_{k,n} |\hat G_L(k, i\omega_n)|^2$.
   - Proves quantitatively that any smooth quasiparticle Fermi arc forces logarithmic divergence, so $\sup_L \chi_L < \infty$ excludes quasiparticles on every Fermi arc.
   - Proves by elementary rational calculus that the one-loop Ising-nematic cold-spot bubble is bounded by $16 c_\Sigma^{-3/4} \Lambda^{1/4} < \infty$.

5. **Theorem 5 (Nambu-Banks-Casher Determinant Identity and Pure-Rational Finite-Cluster Certificates):**
   - Records (standard; the determinant $\det(M_\phi M_\phi^T + j^2)$ is in #7038) $\det\begin{pmatrix} M & j I \\ -j I & M^T \end{pmatrix} = \det(M M^T + j^2 I) = \prod_i (\sigma_i(M)^2 + j^2) > 0$.
   - Certifies purely over $\mathbb{Q}$ on the full $36 \times 36$ Hilbert space of the $3$-site L-shaped vertex cluster at $(t, \alpha, h) = (1, 1/2, 1)$: unique ground state $E_0 \in (-5.36003, -5.36002]$, spectral gap $> 0.86$, strict positive definiteness $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$ for all four $\boldsymbol{\tau}$, and strict pairing enhancement $S_3(1, 1/2, 1) > 0.115016 > 1/9 = S_3(1, 1/2, 0)$.

## Withdrawn (`proof.md`, Section 7)

- **Former Theorem 6** (conditional reduction of the Task and Milestone 1 to (H-BC), and of Milestone 2 to the second-order effective model) is withdrawn. Part 1 assumed essentially the order to be shown and used an unproved converse (source-induced amplitude implies $S \ge m_0^2/4$); the atomic limit gives a counterexample to that inference for the uniform ground-space average (N14). Part 2 lacked control of the higher-order Schrieffer-Wolff terms and of the passage from the effective model back to $H_L$ (N15).

## Verification

- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (standard library only: `fractions`, `itertools`, `sys`; exact rational arithmetic; no timing output).
- Verdict: `19/19` positive checks passed, `15/15` negative controls passed, ending with `ALL_CHECKS_PASSED`. New in Revision 2: P17--P19 (corrected Theorem 2 Part 1, including the maintainer's $L=4$ example and a brute-force Fock-space check on a 4-site ring), N13--N15 (superseded identity and withdrawn Theorem 6).
- Guard check: `python3 -O verify_certificate.py` exits with code `2`.
