# PC-91172 Results Summary

**Problem:** Physics Commons PC-91172 (Issue #10585) -- *What is the sharp relative helicity bound for bipolar power-law force-free coronae?*
**Status:** Certified **Partial progress** (four novel exact theorems advancing the unrestricted non-convex problem and sharpening the radially convex bound, backed by a zero-float pure-Python exact rational verifier).

## Proved Theorems and Exact Constants

1. **Theorem 1 (Unrestricted Global Virial, Radial-Momentum, and Exterior-Shell Energy Identities):**
   For every admissible solution $A$ ($m \ge 3$, $c > 0$, no radial convexity $A_{rr} \ge 0$ or separation assumed) and every $R \ge 1$:
   - Shell Virial ($\alpha = 1$): $E_+(R) = S(R)/R - R(B_r(R) + B_c(R))$.
   - Radial Momentum ($\alpha = 0$): $2 \int_R^\infty \int_0^1 (A_x^2/r^3)\,dx\,dr = S(R)/R^2 - (B_r(R) + B_c(R))$.
   - Boundary-Free Identity: $E_+(R) = 2R \int_R^\infty \int_0^1 (A_x^2/r^3)\,dx\,dr$, yielding the **No Isolated Detached-Torus Obstruction** $\int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \int_R^{2R} \int_0^1 \frac{A_x^2}{r^2}\,dx\,dr$.
   - Strict Monotonicity and Weighted Energy ($\alpha = 2$): $\frac{d}{dR}(R E_+(R)) = -2R(B_r(R) + B_c(R)) < 0$ and $\int_R^\infty \int_0^1 r \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \frac{1}{2} R E_+(R) \le \frac{1}{2}(S(1) - B_r(1) - B_c(1))$.

2. **Theorem 2 (Unconditional $c$-Independent Relative Helicity Upper Bound Without Radial Convexity):**
   Combining Theorem 1 with a new weighted Nehari inequality (multiplier $r A / D$, closing the $T \to \infty$ boundary term via $T Q'(T) - Q(T) = T^2 \frac{d}{dT}(Q(T)/T)$ and $Q(T) = O(\log T)$) and the sharp Hardy-Poincare inequality $\int_0^1 f'^2\,dx \ge 2 \int_0^1 (f^2/D)\,dx$:
   $$
   h = \frac{H}{F_p^2} \le \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi} \int_0^1 A_x(1, x)^2\,dx
   $$
   uniformly over all $m \ge 3$, all $c > 0$, all bipolar surface profiles, and all branches (including non-convex and interior-maximum equilibria). For the dipole profile $A(1, x) = 1 - x^2$ ($S = 4/3$) at $m = 3$, this certifies $h < 0.6003$ unconditionally across all branches.

3. **Theorem 3 (Autonomous Reduction, Universal Complex-Conjugate Spiral Instability, and Non-Optimality of Self-Similar Equilibria):**
   Under $A(r, x) = r^{-p} U(\log r, x)$ ($p = 1/(m-1)$):
   - Principal eigenvalue of $-\mathcal{L}_m$: $\mu_1 \le -\frac{2(2m - 1)(m - 2)}{m - 1} \le -5 < 0$ for all $m \ge 3$.
   - Universal complex-conjugate spiral discriminant: $\Delta_1 = (2p + 1)^2 + 4\mu_1 \le \frac{(m + 1)^2 - 8(m - 1)(2m - 1)(m - 2)}{(m - 1)^2} \le -16 < 0$ for all $m \ge 3$, with $\operatorname{Re}(\sigma_1^\pm) = \frac{m+1}{2(m-1)} > 0$.
   - For every nondegenerate ground-state self-similar profile $P_m$ ($\mu_2 > 0$), localized perturbations $\eta_\delta = P_m - g_\delta$ satisfy $\lim_{\delta \to 0^+} \frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2 h_{\mathrm{ss}}(m) > 0$, proving $A_{\mathrm{ss}}$ is never a local maximizer of $h$ at fixed $m$ (even within $A_{rr} > 0$).

4. **Theorem 4 (Sharpened Radially-Convex Uniform Bound):**
   For all radially convex ($A_{rr} \ge 0$) admissible solutions and all $m \ge 3$: $h \le \frac{1}{2} + \frac{22}{m}$ (exact rational certificate gives $C_{\mathrm{conv}} \le 21.8245 < 22$, sharpening Zhang-Cui's $35/m$ by 37%).

## Exact Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int` and `fractions.Fraction`, zero floats, no third-party imports).
- `python3 -I -B verify_certificate.py`: exit code `0`, **605/605** positive exact rational checks passed, **8/8** adversarial negative controls passed.
- `python3 -I -B -O verify_certificate.py`: exit code `2` (fail-closed guard).

## Remaining Open Questions

1. **Rigorous certification of $C_* > 1/2$:** Exploratory finite-difference heteroclinic solutions (Section 6 of `proof.md`, not claimed as a proved theorem) reach $h \approx 0.5226$ at $m = 8, \phi(x) = 1 - x^{10}$ (grid-converged) and $h \approx 0.5479$ at $m = 10, \phi(x) = 1 - x^{40}$, strongly suggesting $C_* > 1/2$. A rigorous existence and enclosure proof remains open.
2. **Finiteness and exact value of $C_*$:** Determining whether $C_*$ is finite or infinite without assuming $A_{rr} \ge 0$ or bounding $S(1) = \int_0^1 A_x(1, x)^2\,dx$ remains open.
