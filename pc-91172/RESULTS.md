# PC-91172 Results Summary

**Problem:** Physics Commons PC-91172 (Issue #10585) -- *What is the sharp relative helicity bound for bipolar power-law force-free coronae?*
**Status:** **Partial progress** (known virial identities, a surface-dependent helicity bound without radial convexity, a linear spectral analysis of self-similar profiles, and a sharpened radially convex bound; the non-optimality statement formerly numbered Theorem 3(3) is **not fully proved**). Algebraic and rational inequalities are checked by a zero-float pure-Python exact rational verifier.

## Theorems, Heuristic Statement, and Exact Constants

1. **Theorem 1 (Known Global Virial, Radial-Momentum, and Exterior-Shell Energy Identities):**
   These are known consequences of the virial theorem and Aly's generalized virial equation, Eq. (23) of Zhang, Flyer and Low (2006, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1)), with $f = 1$, $1/r$ and $r$; the weighted energy formula is their Eq. (25). No novelty is claimed for Theorem 1.
   For every admissible solution $A$ ($m \ge 3$, $c > 0$, no radial convexity $A_{rr} \ge 0$ or separation assumed) and every $R \ge 1$:
   - Shell Virial ($\alpha = 1$): $E_+(R) = S(R)/R - R(B_r(R) + B_c(R))$.
   - Radial Momentum ($\alpha = 0$): $2 \int_R^\infty \int_0^1 (A_x^2/r^3)\,dx\,dr = S(R)/R^2 - (B_r(R) + B_c(R))$.
   - Boundary-Free Identity: $E_+(R) = 2R \int_R^\infty \int_0^1 (A_x^2/r^3)\,dx\,dr$, yielding the **Bound on Exterior Tangential Energy** $\int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \int_R^{2R} \int_0^1 \frac{A_x^2}{r^2}\,dx\,dr$. This limits the exterior tangential energy and does not exclude detached tori.
   - Strict Monotonicity and Weighted Energy ($\alpha = 2$): $\frac{d}{dR}(R E_+(R)) = -2R(B_r(R) + B_c(R)) < 0$ and $\int_R^\infty \int_0^1 r \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \frac{1}{2} R E_+(R) \le \frac{1}{2}(S(1) - B_r(1) - B_c(1))$.

2. **Theorem 2 ($c$-Independent Relative Helicity Upper Bound Without Radial Convexity):**
   Following the general approach of Zhang, Flyer and Low (2006), whose Eq. (35) gives the earlier fixed-boundary bound from their weighted energy formula and Cauchy-Schwarz, and combining Theorem 1 with a weighted Nehari inequality (multiplier $r A / D$, closing the $T \to \infty$ boundary term via $T Q'(T) - Q(T) = T^2 \frac{d}{dT}(Q(T)/T)$ and $Q(T) = O(\log T)$) and the sharp Hardy-Poincare inequality $\int_0^1 f'^2\,dx \ge 2 \int_0^1 (f^2/D)\,dx$:
   $$
   h = \frac{H}{F_p^2} \le \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi} \int_0^1 A_x(1, x)^2\,dx
   $$
   for all admissible equilibria with $m \ge 3$ and $c > 0$, on all branches (including non-convex and interior-maximum equilibria). In the present notation, Eq. (35) of Zhang, Flyer and Low (2006) gives $h \le \frac{m+1}{\pi} E_+(1) - \frac{2c}{\pi} c_0 < \frac{m+1}{\pi} S(1)$, which also yields a $c$-independent bound. Theorem 2 gives a smaller bound in terms of $S(1)$ alone, by the factor $\sqrt{2(m+1)}$, and applies to general admissible bipolar surface profiles. For the dipole profile $A(1, x) = 1 - x^2$ ($S = 4/3$) at $m = 3$, Theorem 2 gives $h < 0.6003$, compared with $h < 16/(3\pi) < 1.6977$ from the earlier bound reduced to $S(1)$.

3. **Theorem 3 (Autonomous Reduction and Complex-Conjugate Spiral Instability):**
   Under $A(r, x) = r^{-p} U(\log r, x)$ ($p = 1/(m-1)$):
   - Principal eigenvalue of $-\mathcal{L}_m$: $\mu_1 \le -\frac{2(2m - 1)(m - 2)}{m - 1} \le -5 < 0$ for all $m \ge 3$.
   - Universal complex-conjugate spiral discriminant: $\Delta_1 = (2p + 1)^2 + 4\mu_1 \le \frac{(m + 1)^2 - 8(m - 1)(2m - 1)(m - 2)}{(m - 1)^2} \le -16 < 0$ for all $m \ge 3$, with $\operatorname{Re}(\sigma_1^\pm) = \frac{m+1}{2(m-1)} > 0$.
   - **Heuristic statement 3.3 (not fully proved):** For a nondegenerate ground-state self-similar profile $P_m$ ($\mu_2 > 0$), the formal linearized calculation for localized perturbations $\eta_\delta = P_m - g_\delta$ gives $\lim_{\delta \to 0^+} \frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2 h_{\mathrm{ss}}(m) > 0$. Existence of the perturbed family and invertibility of the linearization including the unknown $c$ are not proved, so non-optimality of $A_{\mathrm{ss}}$ at fixed $m$ is not established.

4. **Theorem 4 (Sharpened Radially-Convex Uniform Bound):**
   For all radially convex ($A_{rr} \ge 0$) admissible solutions and all $m \ge 3$: $h \le \frac{1}{2} + \frac{22}{m}$ (exact rational certificate gives $C_{\mathrm{conv}} \le 21.8245 < 22$, sharpening Zhang-Cui's $35/m$ by 37%).

## Exact Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int` and `fractions.Fraction`, zero floats, no third-party imports).
- `GOMAXPROCS=1 python3 verify_certificate.py`: exit code `0`, **679/679** positive checks passed, **22/22** negative controls passed.
- `python3 -I -B -O verify_certificate.py`: exit code `2` (fail-closed guard).
- The verifier also checks attribution and scope wording in `proof.md`, `RESULTS.md` and `issue_draft.md`; these textual checks do not prove mathematical statements.

## Remaining Open Questions

1. **Rigorous certification of $C_* > 1/2$:** Exploratory finite-difference heteroclinic solutions (Section 6 of `proof.md`, not claimed as a proved theorem) reach $h \approx 0.5226$ at $m = 8, \phi(x) = 1 - x^{10}$ (grid-converged) and $h \approx 0.5479$ at $m = 10, \phi(x) = 1 - x^{40}$, strongly suggesting $C_* > 1/2$. A rigorous existence and enclosure proof remains open.
2. **Finiteness and exact value of $C_*$:** Determining whether $C_*$ is finite or infinite without assuming $A_{rr} \ge 0$ or bounding $S(1) = \int_0^1 A_x(1, x)^2\,dx$ remains open.
3. **Existence near self-similar profiles:** The existence step of heuristic statement 3.3 (former Theorem 3(3)), including the behavior at the poles and the invertibility of the linearization with unknown $c$, remains unproved.
