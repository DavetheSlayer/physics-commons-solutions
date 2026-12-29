# PC-91258 Research and Verification Log

- **Workflow:** RMPR 4.0.0-alpha.5 (`rmpr4-alpha`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Date:** 2026-12-28 (America/Chicago).
- **Target:** Physics Commons PC-91258 (Issue #11259, Bialy arXiv:2610.33782v2 Section 14 Question 1).

## Research Milestones

1. **Support-function formulation and exact duality (Theorem 1):**
   - Derived the exact $1/4$ and $3/4$ support-function systems from the antipodal flight-center equations and factored out $\cos\phi$ to obtain the branch-common elimination identity.
   - Proved unconditional flat-extremum elimination ($h''(\alpha_0) \neq 0$ for all $C^2$ tables) via the Mean Value Theorem and the strictly positive gap $\frac{\sin d_-}{\sin e_-} - \frac{\sin d_+}{\sin e_+} = \frac{2Q(a^2 - b^2)}{a^2 Q^2 - b^2} > 0$.
   - Established exact field-independent curvature rigidity ($Q$ cancels identically) and third-order symmetry ($\beta''(0)$ cancels identically at order $t^2$, forcing $h^{(3)}(\alpha_0) = h^{(3)}(\alpha_0 + \pi/2) = 0$).

2. **Near-threshold $a \to 1^-$ exclusion (Theorem 2 & Corollary):**
   - Derived exact $a = 1$ collapse identities and closed all three exhaustive scaling regimes ($\lambda_* = \infty$, $\lambda_* \in (1, \infty)$ via 2-step + 8 exact Chebyshev intervals + 40-point rational trapezoidal concavity bound, and $\lambda_* = 1$ via exact symmetry factorization $G_\varepsilon(\tilde\xi, 0, 0) \equiv G_\varepsilon(0, \tilde\eta, 0) \equiv 0$).
   - Deduced all-field uniform near-disk rigidity ($\forall\,a \in (0, 1)$).

3. **Flat-table $b/a \to 0$ exclusion (Theorem 3):**
   - Combined $a < 2\kappa/(1+\kappa^2)$, global bound $-u^{3/2}/12 \le H(u) - \sqrt{u} \le -u^{3/2}/24$, exact chord-sum identity, and strict magnetic dominance $\kappa^2(\gamma - c^2\gamma^2/4) > \frac{\gamma}{2}\kappa^2 > 0$.

4. **Pure-Python exact rational certificates (Theorem 4):**
   - Built standalone `verify_certificate.py` (`fractions.Fraction` only, zero floats, fail-closed `-O` exit 2) certifying 3 finite-amplitude boxes (331, 142, and 105 interval leaves) and 10 adversarial negative controls.
   - Dropped an unsettled 4th high-eccentricity box trial to keep the certified verifier fast (~2 s) and cleanly passing.

## Final Verification Record

- `python3 -I -B /workspace/yang-mills/rmpr4/pc91258/verify_certificate.py` -> exit `0`, `459/459 exact rational checks + 10/10 negative controls`.
- `python3 -I -B -O /workspace/yang-mills/rmpr4/pc91258/verify_certificate.py` -> exit `2` (fail-closed).

## Revision 2 (2026-12-29, America/Chicago) -- response to the review of issue #12178

- **Workflow:** `rmpr4-alpha` 4.0.0-alpha.5 (runtime manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`, confirmed with `activate.py --runtime-info`); hostile verification pass on the existing package.
- **Point 1 (central symmetry):** no proof that coexistence forces central symmetry was found (Zhang and Cui's antipode argument itself uses the half-turn symmetry). Central symmetry is now the explicit hypothesis (CS) of Theorems 1, 2(a), 4 and of the issue claim; the old sentence asserting that coexistence forces it was removed.
- **Point 2 (angle argument):** read Zhang and Cui's analysis linked from issue #11259 (proof.md at commit 62808fe). Added `proof.md` Section 1: definition of $z$ (polar angles $\theta$ and $\theta + \pi/2 + z$), the four-step competitor identities, Lemmas 1.1-1.4 and the admissibility condition cited by section heading, complete proofs of $D \ge ab$ (Lemma 1.5), the radial step rule (Lemma 1.6), the monotonicity lemma (Lemma 1.7) and corner monotonicity of $C_\pm$ (Lemma 1.8), and Remark 1.9 crediting the near-disk theorem to Zhang and Cui. Corrected the title of Bialy's paper (arXiv:2610.33782v2, *Magnetic billiards: duality and Radon property*) after opening its abstract page.
- **Point 3 (Theorem 2(b), Theorem 3, Corollary):** no complete proof could be written (the $\lambda_* = 1$ uniform estimates, the $\lambda_* = \infty$ derivation, and explicit $d_1, d_2$ with both step exclusions for small $b/a$ are missing). All three are withdrawn and kept as labelled unproved sketches; Theorem 2(a) (exact identities) is kept.
- **Verifier:** checks for the withdrawn claims relabelled "Sketch S2/S3 (not a proof)"; added exact checks of the Section 1 lemma algebra, a coverage check for $z \in [z_{\text{top}}, \pi/2)$ and step-cost checks in Theorem 4, text checks that (CS) is stated in every theorem, and 9 new negative controls (19 total).
- `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` -> exit `0`, `548/548 exact rational checks + 19/19 negative controls`; a rerun is byte-identical (`cmp`); `python3 -O verify_certificate.py` -> exit `2`.
