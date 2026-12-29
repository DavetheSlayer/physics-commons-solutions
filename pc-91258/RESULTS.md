# PC-91258 Results Summary

- **Problem:** Physics Commons PC-91258 (Issue #11259) -- *Can the $1/4$ and $3/4$ four-impact families coexist in a noncircular magnetic billiard?* (M. Bialy, arXiv:2610.33782v2, Section 14, Question 1), in the centrally symmetric setting of the PC-91258 statement.
- **Standing hypothesis:** every result below assumes that the table is **centrally symmetric** (hypothesis (CS), part of the PC-91258 statement). We do not prove that coexistence forces central symmetry.
- **Status:** Partial progress: 2 theorems (Theorem 1, Theorem 4) and one exact identity statement (Theorem 2(a)). The former Theorem 2(b) (near-threshold exclusion $a \to 1^-$), the former Theorem 3 (flat-table exclusion $b/a \to 0$) and the former all-field Corollary are **withdrawn** (Revision 2, 2026-12-29) and kept in `proof.md` only as labelled unproved sketches. The global question remains open.
- **Credit:** the angle argument (antipodal itinerary, envelope inequalities and contacts, perpendicular pairing, the constants $C_\pm$, $D \ge ab$, the radial step rule and the monotonicity lemma) and the near-disk theorem for $a \le a_0 < 1$ are due to X. Zhang and Z. Cui (analysis linked from issue #11259, [proof.md at 62808fe](https://github.com/DelicateNorman/opposite-magnetic-fours/blob/62808fe93499d533763b2603ecbd2ea0f34c9a86/proof.md)). `proof.md` Section 1 cites each ingredient by section heading and gives complete proofs of $D \ge ab$, the step rule and the monotonicity lemma.
- **Verification:** `python3 -I -B verify_certificate.py` exits `0` with **548/548 exact rational checks + 19/19 negative controls** (zero floats, stdlib only); `python3 -I -B -O verify_certificate.py` exits `2` (fail-closed). The verifier also reads `proof.md` and `RESULTS.md` to check that the hypothesis (CS) is stated and that the withdrawn claims are not stated as theorems.

## Results (all under hypothesis (CS))

1. **Theorem 1 (exact support-function curvature rigidity):**
   - Exact $1/4$ and $3/4$ support-function systems (from Zhang and Cui's flight-centre relations) and the branch-common elimination identity.
   - Exact critical-point duality $(\sin d_-, \cos d_-, \sin e_-, \cos e_-) = (\cos e_+, -\sin e_+, \cos d_+, -\sin d_+)$.
   - Elimination of flat extrema ($h''(\alpha_0) \neq 0$ for every $C^2$ table of the class; no real-analyticity assumption).
   - Field-independent critical-point curvature: $h''(\alpha_0) = \frac{a^2-b^2}{2b}$, $h''(\alpha_0 + \pi/2) = -\frac{a^2-b^2}{2a}$, $\rho(\alpha_0) = \frac{a^2+b^2}{2b}$, $\rho(\alpha_0 + \pi/2) = \frac{a^2+b^2}{2a}$.
   - Third-order symmetry: $h^{(3)}(\alpha_0) = h^{(3)}(\alpha_0 + \pi/2) = 0$, $\beta_+''(\alpha_0) = \tilde\beta_-''(\alpha_0) = 0$; $4m$ isolated nondegenerate extrema ($m \ge 1$ odd).

2. **Theorem 2(a) (exact collapse identities at $a = 1$):** $F_-(1, 1, u) \equiv \pi/2$, $\partial_\lambda F_- = 0$, $\frac{1}{2}\partial_\lambda^2 F_- = -\frac{2\xi\eta}{\cos u}$, $\frac{1}{6}\partial_\lambda^3 F_- = \frac{(\xi+\eta)((\xi+\eta)^2 - 3\cos^2 u\,\xi\eta)}{3\cos^3 u} > 0$. These are identities for the function $F_-$; they do not by themselves exclude any table.

3. **Theorem 4 (pure-Python exact rational finite-amplitude certificates):** using Zhang and Cui's angle test with two steps, no noncircular coexisting centrally symmetric table has
   - **Box 1:** $a \in [19/20, 4751/5000]$, $b \in [3/4, 3751/5000]$ ($\sum d = 8/5 > \pi/2$, 331 leaves);
   - **Box 2:** $a \in [4/5, 1601/2000]$, $b \in [9/20, 901/2000]$ ($\sum d = 81/50 > \pi/2$, 142 leaves);
   - **Box 3:** $a \in [3/5, 1201/2000]$, $b \in [1/4, 501/2000]$ ($\sum d = 8/5 > \pi/2$, 105 leaves).

## Withdrawn (Revision 2) -- unproved sketches only

- Former Theorem 2(b): uniform exclusion of $a \in (1 - \varepsilon_0, 1)$. Missing: the derivation for $\lambda_* = \infty$, the limiting inequality and Chebyshev reduction for $\lambda_* \in (1, \infty)$, and the uniform estimates and limit inequality for $\lambda_* = 1$.
- Former Corollary: all-field uniform near-disk rigidity. Depends on the former Theorem 2(b). The near-disk theorem for $a \le a_0 < 1$ is Zhang and Cui's, with constants that are not uniform as $a_0 \to 1$.
- Former Theorem 3: exclusion of $b/a \le \kappa_0$. Missing: explicit step costs $d_1, d_2$ and both step exclusions for all small $b/a$.

## Deliverables

- `proof.md` -- angle argument (Section 1), proofs of Theorems 1, 2(a) and 4, withdrawn sketches (Sections 4-5).
- `RESULTS.md` -- this summary.
- `REVISIONS.md` -- point-by-point record of Revision 2.
- `verify_certificate.py` -- standalone exact rational verifier (fail-closed `-O` guard).
- `check_output.txt` -- verbatim stdout of `GOMAXPROCS=1 python3 verify_certificate.py`.
- `log.md` -- research and verification log.
