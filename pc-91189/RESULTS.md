# PC-91189 Results Summary

**Problem:** [PC-91189 (Issue #10688)](https://github.com/OpenRSI-Foundation/physics-commons/issues/10688) — *Do two different angular constraints set the last adsorption time for nearly circular ellipses?*
**Classification:** **Partial progress** (unconditional global finite-$\epsilon$ geometry, sharp Jacobian factorizations, universal rate lower bounds, resolution of the Talbot et al. $\epsilon V^3$ discrepancy, global integrability of the full-process intensity densities, unconditional two-scale tightness upper bound for all pre-$t_0$ openings, and an Exact Conditional Reduction Theorem).

## Main Proved Theorems

1. **Theorem 1 (Exact Global Finite-$\epsilon$ Support-Function Bounds, all $\epsilon > 0$):**
   - $\max |\partial_\phi h_\phi(\alpha)| = \epsilon/2$ **exactly** (zero $O(\epsilon^2)$ error, via the complete-the-square identity $\frac{\epsilon^2}{4}(1+ku) - \frac{k^2}{4}u(1-u) = \frac{1}{4}(\epsilon - ku)^2 \ge 0$).
   - $-\frac{\epsilon(2+\epsilon)}{2(1+\epsilon)} \le \partial_\phi^2 h_\phi(\alpha) \le \frac{\epsilon(2+\epsilon)}{2}$ (exact, via strict monotonicity of $Q(u) = (ku^2+2u-1)/(1+ku)^{3/2}$).
   - $\max |\partial_\phi p_\phi(\alpha)| = \epsilon(1+\epsilon/2)$ (exact, attained at $\alpha - \phi = \pi/2$).
   - $\rho_\phi(\alpha) = \frac{(1+\epsilon)^2}{2(1+k\cos^2(\alpha-\phi))^{3/2}} \in [\frac{1}{2(1+\epsilon)}, \frac{(1+\epsilon)^2}{2}]$ (exact).

2. **Theorem 2 (Exact Jacobian Factorizations & Resolution of the $\epsilon V^3$ Paradox):**
   - Exact finite-$\epsilon$ block-triangular factorization $\mathcal{D}_4 = (\prod_{i=1}^4 T_i)\,|\det[n_i^T, 1, \partial_\theta h_\theta(\alpha_i)]|$ and sharp global bound $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$ (sharp at the orthogonal 4-contact configuration where $J_4 = 4$, vs. proposers' reference $J_4 = 2304/625 = 3.6864$).
   - Exact finite-$\epsilon$ 3-blocker factorization via the matrix determinant lemma, with $J_3 \le 3\sqrt{3}/2$.
   - Resolves the Talbot et al. $\epsilon V^3$ vs. $\epsilon^4 V^3$ discrepancy: no 4-blocker geometry can bypass the universal $\epsilon$ Jacobian factor.

3. **Theorem 3 (KKT Classification, Complex-Variable Identities & Universal Rate Lower Bounds):**
   - Every feasible opening's maximum-clearance pose has $|I_0| \in \{3,4\}$ minimal active blockers (never $1$ or $2$).
   - Universal double-cone bound $R(\mathcal{O}) \ge \frac{4}{3} s^3/\epsilon$ ($0 < s \le \pi\epsilon/4$) and $R(\mathcal{O}) \ge \frac{\pi}{3} s^2$ ($s > \pi\epsilon/4$) for every opening of any blocker count; hence $K_4 \ge 4/3$ globally.
   - Exact complex-variable identities for every positively spanning triple $z_k = e^{i\alpha_k}$: $\sum w_k z_k^2 = -e_2 \implies \kappa = \frac{1}{2}|n_1+n_2+n_3| < \frac{1}{2}$; $-2i\bar{q} = e_1 - \bar{e}_3 \implies |q| \le \frac{1}{2}+\kappa < 1$; uniform finite-$\epsilon$ shift bounds $|a'(\tau)| \le 3\epsilon$, $|a''(\tau)| \le 12\epsilon$ ($\epsilon \le 1/8$); universal 3-blocker rate lower bound $K_3 \ge \frac{16\sqrt{6}}{5\pi} > \frac{249}{100}$ (and $K_3(4/5) < 4.185 < 5.740 < K_3(2/5)$ on the isosceles family).

4. **Theorem 4 (Global Boundedness & Integrability):**
   - $J_3 K_3^{-2/5} < 2$ globally on $\Omega_3$ and $J_4 K_4^{-1/3} \le 48^{1/3} < 37/10$ globally on $\Omega_4$, vanishing continuously at all degenerate boundaries.

5. **Theorem 5 (Unconditional Two-Scale Tightness for All Pre-$t_0$ Openings):**
   - Proves $\limsup_{V\to\infty} \Pr(\widetilde{T}_V^{(t_0)} > z V^{17/7}) \le C_3(t_0)\lambda^{1/5} z^{-2/5} + C_4(t_0)\lambda^{4/3} z^{-1/3}$ for every fixed $t_0 > 0$, without window or guard restrictions, via exact 6D centroid-polar dilation coarea ($\mathrm{Vol}_6(\{0 < S_\epsilon \le s\}) \le \frac{16875\pi^2}{128} V s < 1302 V s$), the 4-blocker Area Formula, disjoint-packing for $s > \epsilon/16$ ($O(V^{9/7} e^{-c V^{15/7}})$), and a 5-blocker bound for two-sided extra-blocker cuts ($O(V^{-6/7})$).

6. **Theorem 6 (Exact Conditional Reduction Theorem):**
   - Reduces the full conjecture (1) to (H1) uniform late-time contact-intensity convergence and (H2) spatial decorrelation, with $0 < a \le A < \infty$ and $0 < b \le B < \infty$ unconditionally guaranteed once $\rho_3^\infty, \rho_4^\infty \in L^\infty$.

## Verification Summary

- Verifier: `verify_certificate.py` (standalone pure-Python `int` and `fractions.Fraction`, zero floats, zero third-party imports, fail-closed under `-O` with exit code 2).
- Result: **24/24 positive certificates + 14/14 adversarial negative controls = 38/38 PASSED** in **10.13 ms** (`python3 -I -B verify_certificate.py > check_output.txt`).
