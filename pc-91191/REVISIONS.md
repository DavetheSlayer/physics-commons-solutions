# PC-91191 Revisions

## Revision 2 (2026-12-28)

Response to Schuture's review of OpenRSI-Foundation/physics-commons issue #11504.

### 1. Section 4.1 bound, Theorem 3 part 3, and Theorem 4 — weakened
- **Verdict:** the maintainer is correct. The former larger exclusion region is withdrawn; this revision does not prove it.
- With $P = P_2^{\mathbb R}$ and $x = \beta^2$, combining Theorems 1 and 2 gives
  $$\Phi - \frac12 P \le \frac12 P(1-x)^2 + (1-x-\gamma^2)x + \frac{32}{25}\gamma^2 x + \frac15 x^2 - \frac12 P,$$
  which equals
  $$x\left[(1-P)\alpha^2 + \frac{7}{25}\gamma^2 - \left(\frac12 P - \frac15\right)x\right].$$
  The right-hand side exceeds the previously displayed expression by $(1-P)x^2$.
- Theorem 3 part 3 now requires $\left(\frac12 P_2^{\mathrm{lb}} - \frac15\right)\beta^2 > (1-P_2^{\mathrm{lb}})\alpha^2 + \frac7{25}\gamma^2$. Theorem 4's remaining corner uses the same coefficient with $P_2^{\mathbb R}$. Updated proof.md Sections 1, 4.1 and 4.3, RESULTS.md, and the issue claim.
- At the reviewer's point $\gamma^2 = \frac15\alpha^2$, $\beta^2 = \frac{823}{5000}$, the former hypothesis holds, but the combined estimates evaluated at $P_2^{\mathrm{lb}}$ exceed $\frac12 P_2^{\mathrm{lb}}$ by $\frac{452741353}{5000000000000}$. This point is no longer claimed as excluded by Theorem 3 part 3. It is not asserted that an actual pulse there beats the real optimum.
- Theorem 3 parts 1, 2 and 4 are unchanged, as is the example $\gamma^2 \le \frac15\alpha^2$ with $\beta^2 \ge \frac15$.
- Checks: corrected `P13`; negative controls `N15` (former bound) and `N16` (former exclusion and corner).

### 2. Theorem 5 part 3, Hessian kernel — weakened
- **Verdict:** the maintainer is correct. The claim of an exact 2-dimensional constant-phase kernel at every real pair is withdrawn.
- Real-imaginary decoupling still holds at every real pair. The two constant-phase directions lie in the imaginary Hessian kernel at real critical points, and span that kernel if the imaginary Hessian is negative definite on their orthogonal complement.
- At every real pair with $A_N = 0$, the imaginary Hessian quadratic form is $2\ell(d)^2$, so its rank is at most 1 and its kernel is infinite-dimensional. An explicit $N = 2$ pair is $P(v) = 3v - 4v^2$, $Q(v) = 1$ in the proposers' Section 29 notation.
- Additional correction found during this revision: at noncritical real pairs, constant-phase directions need not even lie in the Hessian kernel.
- Updated proof.md Sections 1 and 5.2, RESULTS.md, and the issue claim.
- Checks: `P22` (description corrected), `P23`–`P25`; negative controls `N17` and `N18`.

### Verifier hygiene
- Removed timing output and the imports of `time` and `math`. The revised verifier runs 43 checks: 25 positive certificates and 18 negative controls. Previous entries in log.md are retained as history.
