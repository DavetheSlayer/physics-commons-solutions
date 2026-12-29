# PC-90849 Revision 2 (2026-12-28): point-by-point record

Response to the review by @Schuture on OpenRSI-Foundation/physics-commons#8200. **Neither the Task nor Milestone 1 nor Milestone 2 is proved in this submission.**

## Point 1: Theorem 6 (conditional reduction): withdrawn

- **Part 1.** Hypothesis (H-BC) asks that the source-induced pair amplitude stay positive as $j \to 0$ after $L \to \infty$. That is essentially the superconducting order the Task asks for, so the "reduction" did not reduce anything. The step "$m_0 > 0 \implies S \ge m_0^2/4$" was attributed to a Griffiths/Bogoliubov inequality, but the standard results go the other way (long-range order implies symmetry breaking). The converse was not proved, and at this level of generality it is false for the uniform ground-space average used in the Task: in the atomic limit $H = \sum_x[-U n_{x\uparrow}n_{x\downarrow} + \frac U2 n_x]$ the sourced ground state is the product of $(|0\rangle + |{\uparrow\downarrow}\rangle)/\sqrt2$, so $m = 1$ for every $j > 0$ and every volume $V$, while the symmetric ground space has dimension $2^V$ and $S_V = 1/(2V) \to 0$. Negative control **N14** checks this exactly for $V = 3$ (unique sourced ground state at $j = 1/2$ by $LDL^T$ inertia, $m = 1$, $S_3 = 1/6 < 1/4$).
- **Part 2.** The second-order Schrieffer-Wolff model is only a heuristic for Milestone 2: there is no control of higher-order terms uniformly in $L$, and no proof that order in the effective model implies order in $H_L$. Negative control **N15** shows the remainder is nonzero already on one bond ($-9/4$ versus $-\sqrt5$ at $h = 2$, coupling $1$).
- **Change:** `proof.md` Section 7 now records the withdrawal and the reasons; RESULTS.md, the issue text and the title no longer claim a conditional reduction.

## Point 2: Theorem 2 Part 1: corrected

- **The maintainer is right.** When single-particle levels lie at $\mu$, the uniform ground-space average mixes Slater determinants, the one-body matrix is not idempotent, and $S_L = \langle N_\uparrow\rangle_L/L^4$ fails.
- **Exact reproduction (P17):** on the $L = 4$ torus at $\alpha = 0$, $\mu = 0$, $t = 1$, the single-particle spectrum is $\{-4^{(1)}, -2^{(4)}, 0^{(6)}, 2^{(4)}, 4^{(1)}\}$ (exact spectral projectors by Lagrange interpolation, minimal polynomial checked). With $C = P_{<0} + \frac12 P_0$: $L^4 S_L = \mathrm{Tr}\, C^2 = 5 + 6/4 = 13/2$ and $\langle N_\uparrow\rangle = \mathrm{Tr}\, C = 8$. As a second route, the average of the 64 Slater one-body projectors built from an explicit orthogonal integer basis of the 6 zero modes equals $C$.
- **Brute force (P18):** in the full 256-dimensional Fock space of a 4-site ring at $\mu = 0$, the ground space has dimension 16 (exact $LDL^T$ inertia in every $(N_\uparrow, N_\downarrow)$ sector), and the uniform average gives $\sum_{x,y}\langle\Delta_x^\dagger\Delta_y\rangle = 3/2$ versus $\langle N_\uparrow\rangle = 2$, matching $\mathrm{Tr}\,C^2$ and $\mathrm{Tr}\,C$.
- **Corrected statement (P19):** $0 \le L^4 S_L(t,\alpha,0,\mu) = \sum_{\boldsymbol\tau\in T_*} w_{\boldsymbol\tau}\,\mathrm{Tr}(C_{\boldsymbol\tau}^2) \le \langle N_\uparrow\rangle_L \le L^2$ with $C_{\boldsymbol\tau} = \mathbf 1_{(-\infty,0)}(h_{\boldsymbol\tau}) + \frac12\mathbf 1_{\{0\}}(h_{\boldsymbol\tau})$, $0 \le C_{\boldsymbol\tau} \le 1$, $C_{\boldsymbol\tau} - C_{\boldsymbol\tau}^2 = \frac14 \mathbf 1_{\{0\}}(h_{\boldsymbol\tau})$; equality iff no level lies at $\mu$. Hence $S(t,\alpha,0,\mu) = 0$ still holds. **N13** rejects the old identity on both examples.
- The finite-cluster baseline $S_3(1,1/2,0) = 1/9$ of Theorem 5 is unaffected (fixed sector $N_\uparrow = N_\downarrow = 1$, nondegenerate single-particle ground level).

## Point 3: attribution and narrowing: fixed

- Read the PC-90849 statement (#7038) via `_work/gh.py`. Now credited there, in `proof.md` Section 1.1, RESULTS.md and the issue: the positivity identity $\langle\Delta_x(\tau)\Delta_y^\dagger(0)\rangle = E[G_\phi^2] \ge 0$, on-site pairing dominance (with the statement's pointer to Zhang-Bultinck), $S = 0$ at $h = 0$, Task $\implies$ Milestone 1, the Jensen propagator bound with its quasiparticle and one-loop consequences, $\det(M_\phi M_\phi^T + j^2)$, and the $\alpha^2/h$ attraction at large $h$.
- **What is added:** Theorem 1 Parts 1--3 (polar-factor trace inequality, $\mathfrak{so}(L^2/2, L^2/2)$ generation and irreducibility, uniqueness and singlet property away from half-filling for $h > 0$, $\alpha \ne 0$), the particle-hole relation, the corrected $h = 0$ bound, the $K_b^2$ identity and explicit second-order term, the explicit constants in Theorems 3--4, the bound $S \le 1/4$, and the finite-cluster certificates.
- **Freericks and Lieb, arXiv:cond-mat/9407026** (opened): their Theorem 1 gives a spin-singlet ground state for a general electron-phonon Hamiltonian with an even number of electrons, allowing phonon-dependent hopping (e.g. SSH); their Theorem 2 gives uniqueness under conditions (i)--(iv), which include phonon-independent hopping. Both use spin-reflection positivity (Lieb, PRL 62, 1201 (1989)). Our Theorem 1 Part 3 is of the same type; it adds uniqueness for pseudospin-dependent hopping, only away from half-filling, for $h > 0$ and $\alpha \ne 0$.
- Plain statement added everywhere: **neither the Task nor either Milestone is proved.** "Unconditional", "rigorous" and "conditional reduction" wording removed.

## Verifier

`verify_certificate.py`: standard library only, exact `Fraction`/`int` arithmetic, no timing output (the `time` import was removed). `19/19` positive checks and `15/15` negative controls pass; normal run exits 0; `python3 -O` exits 2; `check_output.txt` regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and a rerun is byte-identical.

## Files

[proof.md](proof.md), [RESULTS.md](RESULTS.md), [log.md](log.md), [verify_certificate.py](verify_certificate.py), [check_output.txt](check_output.txt), [issue_draft.md](issue_draft.md).
