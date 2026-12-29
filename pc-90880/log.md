# Research & Verification Log — PC-90880 (Issue #7305)

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc90880/`

## Chronology

1. **Problem intake:** Read `/workspace/yang-mills/rmpr4/pc-90880_problem.md` in full, including exact definitions of $\mathcal{A}$, gapped ground state $\omega$, open cones $\Lambda$, cone superselection criterion, $p'(\omega)$, Milestones 1–3 ($E_{\rm unif}(\omega)$), prior results (`#6843`, `#6868`, [1]–[19]), and open gaps.
2. **RMPR initialization:** Initialized `rmpr4-alpha` project at `/workspace/yang-mills/rmpr4/pc90880/`.
3. **Theorem discovery & adversarial self-audit:**
   - Derived Theorem 1 (finite-complement disjointness, UHF Haar-averaging cone-tail lower bound $\ge 1$, point-SOT second-countability criterion). Audited and rejected an invalid naive norm-separability claim (since uniform-norm $\operatorname{Hom}(\mathcal{A}_\Lambda, \mathcal{C})$ is not separable), replacing it with the exact point-SOT second-countability theorem.
   - Derived Theorem 2 (exact trace-1 Hermitian volumetric packing bound $(1 + 4(1 - r^{-1})/\delta)^{r^2 - 1}$ and Holevo–Fano bound addressing missing step (1) of `PC-90880`).
   - Derived Theorem 3 (exact half-plane exhaustion of $H_{e, L}$ by lattice-centered balls $B_{|x(t)|-L}(x(t))$, automatic wide-cone superselection criterion for $\theta \in (\pi, 2\pi)$ via factoriality + Bratteli–Robinson [19, Cor. 2.6.11] + properly infinite commutants, exact 4-quadrant FDQC Milestone 3 resolution, and `#6843` divergence for $N > 3$). Audited lattice-rounding error and eliminated it by setting $r(t) = |x(t)| - L$.
   - Derived Theorem 4 (Jones–Naaijkens refinement $p' \le \lfloor(\mathcal{D}^2 + p_{\rm ab})/2\rfloor$, Burnside commuting-triple identity for $D(G)$, and sharp universal non-abelian gap $p'(D(G)) \le \frac{11}{32}|G|^2$ with exact iff characterization $[G : Z(G)] = 4$).
   - Derived Theorem 5 (inductive Factorization Lemma for pure tensor-product cuts, Pure-Cut Triviality Theorem $p'(\omega) = 1$ for all 2D decoupled chains including `#6843` and all 3D decoupled-layer stacks including the 3D toric-code stack). Audited and replaced an approximate finite-rank projection step with the exact 6-line type-I factor splitting proof.
4. **Exact pure-rational verification:**
   - Built `verify_certificate.py` (pure `fractions.Fraction`, zero floats, zero `math`, refuses `-O` with exit code `2`).
   - Caught and fixed the 4-element vs. 8-element signed Pauli group unitary averaging in `T1.4` (requiring closure under $-I$ for exact vanishing on disjoint reps).
   - Ran `python3 -I -B verify_certificate.py > check_output.txt`: `ALL_CHECKS_PASSED` (**55 positive checks + 10/10 negative controls**, `0.0097s`).
   - Verified `python3 -O -I -B verify_certificate.py` exits with code `2`.
5. **Deliverables finalized:** Wrote `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md`. (Revision 2 note: the attribution and several claims were later corrected; see below and `REVISIONS.md`.)

## Revision 2 (2026-12-28, America/Chicago)

- Read the review by @Schuture on issue #7981 (2026-12-26) and checked each point independently (rmpr4-alpha `4.0.0-alpha.5`, hostile verification and repair pass; audit notes kept outside the package).
- Point 1 confirmed: the per-pair hypothesis of Theorem 2 is vacuous. Theorem 2 restated with one fixed representative per sector; missing-step-(1) and threshold claims withdrawn.
- Point 2 confirmed: proper infiniteness does not follow from containing all matrix algebras (hyperfinite II$_1$). Theorem 3(2) weakened to quasi-equivalence (unitary equivalence only under properly infinite commutants); Theorem 3(4) hypothesis corrected to non-quasi-equivalence.
- Point 3 confirmed by opening arXiv:2605.17171 (Thm 4.5, Cor 5.12), arXiv:2102.07707 (Thm 4.5, Cor 4.8) and #7305 (*Known cases*). Theorem 3(3), Theorem 4(2)-(3) and Theorem 5's splitting argument reattributed; overclaiming wording removed.
- Verifier updated (T2.4, T2.5, T3.6, N11, N12; timing removed): 58 positive checks + 12/12 negative controls, byte-identical rerun, `-O` exits 2. Point-by-point summary in `REVISIONS.md`.
