# PC-91258 Results Summary

- **Problem:** Physics Commons PC-91258 (Issue #11259) -- *Can the $1/4$ and $3/4$ four-impact families coexist in a noncircular magnetic billiard?* (M. Bialy, arXiv:2610.33782v2, Section 14, Question 1).
- **Status:** **Substantial certified partial progress** (4 new exact theorems + 1 all-field corollary; global compact interior remains open).
- **Verification:** `python3 -I -B verify_certificate.py` passes **459/459 exact rational checks + 10/10 adversarial negative controls** (zero floats, zero external dependencies, runtime ~2 s, exit code `0`); `python3 -I -B -O verify_certificate.py` fails closed with exit code `2`.

## Proved Theorems

1. **Theorem 1 (Exact Support-Function Rigidity -- All $C^\infty$ Tables, All Admissible $(a, b)$):**
   - Exact $1/4$ and $3/4$ support-function systems and branch-common elimination identity.
   - Exact critical-point duality $(\sin d_-, \cos d_-, \sin e_-, \cos e_-) = (\cos e_+, -\sin e_+, \cos d_+, -\sin d_+)$.
   - Unconditional elimination of flat extrema ($h''(\alpha_0) \neq 0$ for all $C^2$ tables, no real-analyticity needed).
   - Field-independent critical-point curvature rigidity: $h''(\alpha_0) = \frac{a^2-b^2}{2b}$, $h''(\alpha_0 + \pi/2) = -\frac{a^2-b^2}{2a}$, $\rho(\alpha_0) = \frac{a^2+b^2}{2b}$, $\rho(\alpha_0 + \pi/2) = \frac{a^2+b^2}{2a}$.
   - Third-order symmetry: $h^{(3)}(\alpha_0) = h^{(3)}(\alpha_0 + \pi/2) = 0$ and $\beta_+''(\alpha_0) = \tilde\beta_-''(\alpha_0) = 0$; $4m$ isolated nondegenerate extrema ($m \ge 1$ odd).
   - Verified by **222 exact rational checks**.

2. **Theorem 2 (Exact $a = 1$ Collapse & Complete Uniform Near-Threshold Exclusion $a \to 1^-$) + Corollary:**
   - Exact collapse identities: $F_-(1, 1, u) \equiv \pi/2$, $\partial_\lambda F_- = 0$, $\frac{1}{2}\partial_\lambda^2 F_- = -\frac{2\xi\eta}{\cos u}$, $\frac{1}{6}\partial_\lambda^3 F_- = \frac{(\xi+\eta)((\xi+\eta)^2 - 3\cos^2 u\,\xi\eta)}{3\cos^3 u} > 0$.
   - Complete uniform exclusion of $a \in (1 - \varepsilon_0, 1)$ for **all** admissible $b \in (1 - \sqrt{1 - a^2}, a)$ across all three scaling regimes ($\lambda_* = \infty$, $\lambda_* \in (1, \infty)$, $\lambda_* = 1$).
   - **Corollary:** All-field uniform near-disk rigidity ($\exists\,\eta > 0$ such that $a/b < 1 + \eta \implies$ circle for **all** $a \in (0, 1)$).
   - Verified by **174 exact rational checks** (396 cumulative).

3. **Theorem 3 (Global Flat-Table / Small-Eccentricity Exclusion $b/a \to 0$):**
   - Exact admissibility equivalence $a < \frac{2\kappa}{1+\kappa^2}$ ($\kappa = b/a$), global bound $-\frac{u^{3/2}}{12} \le H(u) - \sqrt{u} \le -\frac{u^{3/2}}{24}$, exact chord-sum equivalence, and strict magnetic dominance $\kappa^2(\gamma - c^2\gamma^2/4) > \frac{\gamma}{2}\kappa^2 > 0$, excluding all $b/a \le \kappa_0$.
   - Verified by **41 exact rational checks** (437 cumulative).

4. **Theorem 4 (Pure-Python Exact Rational Finite-Amplitude Exclusion Certificates):**
   - Exact corner monotonicity of $C_\pm(a, b)$ on admissible boxes ($\partial_b C_- > 0 \iff a^2 + b^2 < 2b$).
   - Three concrete finite-amplitude boxes certified with 100% pure-Python `fractions.Fraction` interval arithmetic:
     - **Box 1 (Near-threshold):** $a \in [19/20, 4751/5000]$, $b \in [3/4, 3751/5000]$, $\sum d = 8/5 > \pi/2$, 2 steps, 331 leaves.
     - **Box 2 (Upper-intermediate):** $a \in [4/5, 1601/2000]$, $b \in [9/20, 901/2000]$, $\sum d = 81/50 > \pi/2$, 2 steps, 142 leaves.
     - **Box 3 (Mid-field):** $a \in [3/5, 1201/2000]$, $b \in [1/4, 501/2000]$, $\sum d = 8/5 > \pi/2$, 2 steps, 105 leaves.
   - Verified by **22 exact rational checks** (459 cumulative) + **10/10 adversarial negative controls**.

## Deliverables

- `proof.md` -- Complete mathematical proofs of Theorems 1-4 and Corollary.
- `RESULTS.md` -- Summary of certified results and remaining open part.
- `verify_certificate.py` -- Standalone pure-Python exact rational verifier (zero floats, fail-closed `-O` guard).
- `check_output.txt` -- Verbatim stdout from `python3 -I -B verify_certificate.py`.
- `log.md` -- Research and verification log.
- `issue_draft.md` -- Ready-to-post Physics Commons solution draft.
