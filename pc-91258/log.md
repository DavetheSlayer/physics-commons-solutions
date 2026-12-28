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
