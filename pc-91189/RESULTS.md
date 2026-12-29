# PC-91189 Results Summary

**Problem:** [PC-91189 (Issue #10688)](https://github.com/OpenRSI-Foundation/physics-commons/issues/10688) — *Do two different angular constraints set the last adsorption time for nearly circular ellipses?*
**Classification:** **Partial progress** (finite-$\epsilon$ geometry, exact Jacobian factorizations, rate lower bounds, global boundedness of the geometric weights, a pre-$t_0$ first-proposal estimate whose 3-contact part uses assumption (G), and a conditional reduction to (H1)–(H3)).

**Revision 2 (2026-12-28):** revised after the maintainer's review on issue #11463; see `REVISIONS.md`. Theorem 5 is now a first-proposal estimate, the Theorem 6 constants are corrected, and the headline claims are narrowed.

## Main Results

1. **Theorem 1 (Exact Global Finite-$\epsilon$ Support-Function Bounds, all $\epsilon > 0$):**
   - $\max |\partial_\phi h_\phi(\alpha)| = \epsilon/2$ **exactly** (zero $O(\epsilon^2)$ error, via the complete-the-square identity $\frac{\epsilon^2}{4}(1+ku) - \frac{k^2}{4}u(1-u) = \frac{1}{4}(\epsilon - ku)^2 \ge 0$).
   - $-\frac{\epsilon(2+\epsilon)}{2(1+\epsilon)} \le \partial_\phi^2 h_\phi(\alpha) \le \frac{\epsilon(2+\epsilon)}{2}$ (exact, via strict monotonicity of $Q(u) = (ku^2+2u-1)/(1+ku)^{3/2}$).
   - $\max |\partial_\phi p_\phi(\alpha)| = \epsilon(1+\epsilon/2)$ (exact, attained at $\alpha - \phi = \pi/2$).
   - $\rho_\phi(\alpha) = \frac{(1+\epsilon)^2}{2(1+k\cos^2(\alpha-\phi))^{3/2}} \in [\frac{1}{2(1+\epsilon)}, \frac{(1+\epsilon)^2}{2}]$ (exact).

2. **Theorem 2 (Exact Jacobian Factorizations and the 4-Blocker Placement Factor):**
   - Exact finite-$\epsilon$ block-triangular factorization $\mathcal{D}_4 = (\prod_{i=1}^4 T_i)\,|\det[n_i^T, 1, \partial_\theta h_\theta(\alpha_i)]|$ and sharp global bound $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$ (sharp at the orthogonal 4-contact configuration where $J_4 = 4$, vs. proposers' reference $J_4 = 2304/625 = 3.6864$).
   - Exact finite-$\epsilon$ 3-blocker factorization via the matrix determinant lemma, with $J_3 \le 3\sqrt{3}/2$.
   - No 4-blocker geometry can bypass the $\epsilon$ placement-Jacobian factor, so for openings formed from proposals at bounded intensity the characteristic time is $\epsilon^4V^3$, not $\epsilon V^3$. This alone does not rule out the $\epsilon V^3$ scale for the full process, since the density of blockers accepted at arbitrarily late times is not bounded here (Revision 2 narrowing).

3. **Theorem 3 (KKT Classification, Complex-Variable Identities & Universal Rate Lower Bounds):**
   - Every feasible opening's maximum-clearance pose has $|I_0| \in \{3,4\}$ minimal active blockers (never $1$ or $2$).
   - Universal double-cone bound $R(\mathcal{O}) \ge \frac{4}{3} s^3/\epsilon$ ($0 < s \le \pi\epsilon/4$) and $R(\mathcal{O}) \ge \frac{\pi}{3} s^2$ ($s > \pi\epsilon/4$) for every opening of any blocker count; hence $K_4 \ge 4/3$ globally.
   - Exact complex-variable identities for every positively spanning triple $z_k = e^{i\alpha_k}$: $\sum w_k z_k^2 = -e_2 \implies \kappa = \frac{1}{2}|n_1+n_2+n_3| < \frac{1}{2}$; $-2i\bar{q} = e_1 - \bar{e}_3 \implies |q| \le \frac{1}{2}+\kappa < 1$; uniform finite-$\epsilon$ shift bounds $|a'(\tau)| \le 3\epsilon$, $|a''(\tau)| \le 12\epsilon$ ($\epsilon \le 1/8$); universal 3-blocker rate lower bound $K_3 \ge \frac{16\sqrt{6}}{5\pi} > \frac{249}{100}$ (and $K_3(4/5) < 4.185 < 5.740 < K_3(2/5)$ on the isosceles family).

4. **Theorem 4 (Global Boundedness & Integrability):**
   - $J_3 K_3^{-2/5} < 2$ globally on $\Omega_3$ and $J_4 K_4^{-1/3} \le 48^{1/3} < 37/10$ globally on $\Omega_4$, vanishing continuously at all degenerate boundaries.

5. **Theorem 5 (Pre-$t_0$ First-Proposal Estimate; Revision 2):**
   - For fixed $t_0 > 0$, $\limsup_{V\to\infty} \Pr(\widetilde{T}_V^{(t_0)} > z V^{17/7}) \le C_3(t_0)\lambda^{1/5} z^{-2/5} + C_4(t_0)\lambda^{4/3} z^{-1/3}$, where $\widetilde{T}_V^{(t_0)}$ is the latest first-proposal time after $t_0$ over the components of the free set at time $t_0$ in the class $\mathcal{C}_{t_0}$ (large clearance; 4-contact; 3-contact whose pose attains the cavity clearance $S_\epsilon$, now defined). $C_3(t_0) = O(t_0^3)$ and $C_4(t_0) = O(t_0^4)$.
   - Proved for the large-clearance, 4-contact and two-extra-blocker parts; the 3-contact part uses assumption (G) on the dilation profile of $S_\epsilon$, together with Lemma 5.1, a one-sided derivative bound that needs no uniqueness of the maximiser.
   - It does not control $T_V$, residual openings after a component's first acceptance, components outside $\mathcal{C}_{t_0}$, or openings created after $t_0$. The earlier description as a two-scale tightness bound for all pre-$t_0$ openings is withdrawn, as is the unproved uniqueness claim for $|e_2| \ge 20\epsilon$.

6. **Theorem 6 (Conditional Reduction; corrected in Revision 2):**
   - Under (H1) contact-intensity convergence at all small clearance scales, (H2) a Poisson limit for the number of surviving openings, and (H3) a survival-kernel hypothesis for late-created openings and extra blockers, conjecture (1) holds with $A = \Gamma(7/5)\int_{\Omega_3} \rho_3^\infty K_3^{-2/5}$ and $B = \Gamma(4/3)\int_{\Omega_4} \rho_4^\infty K_4^{-1/3}$ (the Revision 1 factors $J_3$, $J_4$ are removed). These are finite when $\rho_m^\infty \in L^\infty$, and $A \ge a$, $B \ge b$ by the proposers' bound.

## Verification Summary

- Verifier: `verify_certificate.py` (standalone pure-Python `int` and `fractions.Fraction`, no floats, no third-party imports, no timing output; exits with code 2 under `-O`).
- Result: **30/30 positive checks + 19/19 negative controls = 49/49 PASSED** (`GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`; a rerun is byte-identical).
- The probabilistic steps of Theorems 5 and 6 and assumption (G) are not machine-checked.
