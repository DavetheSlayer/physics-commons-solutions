# PC-91197: Revisions

## Revision 2 (2026-12-28)

Answer to the needs-changes review by @Schuture on issue #11329 (comment of 2026-12-28). Each point was re-derived independently.

### Point 1: credit for the Hopf zero-mode family, and for $E_* < I_2 \le 2E_*$

**Verdict: fixed.**

- We opened Adam, Muratori and Nash, arXiv:hep-th/0001164v1. Their Eq. (53) is $\vec A^{(l)} = (3+2l)\vec N/(1+r^2)$ and Eqs. (52), (55)–(57) give $l+1$ explicit square-integrable zero modes $\Psi_{n,l}$, $n = 0, \dots, l$. Under stereographic projection our $A_k = (k+\tfrac32)(\cos^2\eta\,d\xi_1 + \sin^2\eta\,d\xi_2)$ is this potential with $l = k$. We also opened Erdős and Solovej, arXiv:math-ph/0001036: Theorem 39 gives the kernel dimension on $S^3$ and Remark 40 notes that every natural number occurs.
- Theorem 1(3) is now titled "Known Hopf Multiplicity Family" and credited to [5, Eqs. (52)–(57)] and [9, Theorem 39 and Remark 40] in `proof.md`, `RESULTS.md` and the issue body. Only the toroidal reduction, the no-go statement Theorem 1(2), the toroidal form of the modes and the certificates are listed as ours.
- $E_* < I_2 \le 2E_*$ is credited to Section 2 of the problem note (proved there in Sections 6–14 and 18). Our Theorem 4(2) is kept only as a re-derivation and says so.
- Not raised by the maintainer but credited for the same reason: the equality case of our Theorem 2(2) (constant spherical potential length $3/2$ allows at most one zero mode) is in substance Section 5 of the problem note, and $I_{11} = 3\pi^2/4$ in Theorem 3 is the pairing $\langle Jg, g\rangle$ of its Section 8; the half-turn and rotation-character setup of Theorem 3 follows its Sections 6–8.
- New certificate `P21` checks $\vec A^{(l)} = \tfrac{2l+3}{3}A_{\mathrm{LY}}$ and $\vec B^{(l)} = \nabla \times \vec A^{(l)}$ for $l \le 3$, and that the $l = 1$ mode of [5, Eq. (52)] solves the Dirac equation, in exact arithmetic.

### Point 2: the upper bound $I_N \le N E_*$ for $N \ge 3$ and $I_N = \Theta(N)$

**Verdict: weakened (claim restricted to $N \le 2$; $I_N = \Theta(N)$ withdrawn).**

- We agree that the one-sentence sketch does not show how the couplings among $N \ge 3$ localized modes are removed. The problem note's construction separates two modes using two rotation characters and a half-turn; with three or more copies this symmetry no longer decouples them, and independent tunings $\lambda_j$ are not available because the constraint concerns one field. We have no proof for $N \ge 3$.
- Theorem 4 now states $I_N \le N E_*$ only for $N \le 2$ ($N = 1$: Loss–Yau; $N = 2$: problem note Sections 2 and 6–14). For all $N$ the only upper bound we have is the known Hopf family with $k = N - 1$: $I_N \le ((2N+1)/3)^{3/2} E_*$. Since $(2N+1)^3 - 27N^2 = N^2(8N - 15) + 6N + 1 > 0$ for $N \ge 2$, this is worse than $N E_*$ and superlinear, so the claim $I_N = \Theta(N)$ is withdrawn. What remains is $c N \le I_N \le C N^{3/2}$, with the linear lower bound from the Lieb CLR argument.
- New certificate `P22`; new negative controls `N15` ($I_3 \le 3E_*$ does not follow from the Hopf family: $(7/3)^3 = 343/27 > 9$) and `N18` ($((2N+1)/3)^3/N^2 > 100$ at $N = 338$).

### Point 3: non-binding and exclusion statements

**Verdict: weakened (relabelled as first-order and numerical evidence).**

- Theorem 3 is retitled "Conformal Two-Center Interaction Integral and First-Order Evidence (Not a Proof) of Non-Binding". The exact integrals $I_{11}$, $I_{12}(d)/I_{11} = -(1+d^2)^{-2}$ and the overlap asymptotic for the untuned field $A_\mu$ are kept. The text now states that no exact two-mode field (for any tuning of the superposed field) is constructed and that the higher-order coupling correction is not bounded against the $d^{-3}$ overlap term. Negative control `N16` records that a correction of size $-4E_*\mu^{-3}$, not excluded by anything in the package, would reverse the sign at $\mu = 1000$.
- The statement that every swap-symmetric $T^2$-invariant deformation of Dunne–Min costs at least $(5/3)^{3/2}E_*$ is relabelled as numerical evidence from a Nelder–Mead search over degree-4 potentials, in `proof.md` Section 6 and `RESULTS.md`. The "Open Obstruction" paragraph no longer says general $T^2$-invariant or two-center families are ruled out.

### Additional corrections found in this pass (not raised by the maintainer)

- **Theorem 3(2) majorant.** The Revision 1 dominated-convergence majorant $C(|x|^{-2}(1+|x|)^{-2} + |x|^{-4}(1+|x|)^{-2})$ is not integrable at $0$ (`N17`). It is replaced by $C\min(r^{-2}, r^{-4})$, using $||v-w|^{3/2} - |v|^{3/2} - |w|^{3/2}| \le (3/\sqrt2 + 1)\max(|v|,|w|)^{1/2}\min(|v|,|w|)$ and the uniform bounds $|\mu^2 B_1| \le 12\min(\mu^4, r^{-4})$, $|\mu^2 B_2| \le 12$ (`P23`). The asymptotic itself is unchanged.
- **Theorem 5.** Relabelled from "Exact Conditional Reduction Theorem" to a reformulation: the equivalences follow from the definition of $I_2$, the problem note's $I_2 \le 2E_*$ and conformal invariance, and the test is the one in Section 19 of the problem note (`P24` checks the arithmetic).
- **Wording.** "Unconditional", "Exact Conditional Reduction" and "Sharp" (for the $L^\infty$ gap) are removed where they no longer fit.
- **Verifier.** `verify_certificate.py` no longer imports `time` or prints a runtime, so `check_output.txt` is byte-reproducible.

### Verifier

`verify_certificate.py`: 24/24 positive certificates and 18/18 negative controls (42/42). Normal run exits 0, a rerun matches `check_output.txt` byte for byte, and `python3 -O verify_certificate.py` exits 2. New: `P21`–`P24`, `N15`–`N18`.

### Unresolved

- Whether $I_N \le N E_*$ holds for $N \ge 3$, and whether $I_N$ grows linearly.
- Non-binding for two-center fields: an exact two-mode construction with a bound on the higher-order coupling correction is missing.
- The Dunne–Min deformation statement is numerical only.
