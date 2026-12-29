# PC-90843 Results Summary

**Problem:** Physics Commons **PC-90843** (Issue #6873) — *Can collapsing gravitational waves with smooth data radiate all but an arbitrarily small fraction of their mass and still form a black hole?*
**Claim Status:** **Partial progress** (Theorems 1-6 and a conditional reduction and dichotomy theorem, Theorem 7). Does **not** claim a resolution of the Task or of Milestones 1-2. Revision 2 (2026-12-28) withdraws two claims and adds attributions; see `REVISIONS.md`.

## Main Theorems Proved (`proof.md`)

1. **Theorem 1 (Explicit Ingoing Kerr–Schild Exterior Geometry & Exterior Outer-Untrappedness):**
   On $\{|x| \ge 1\}$ for every $D \in \mathcal{D}(B)$ ($M \in (0, \tfrac{1}{10}]$, $|a| \le M$), proves exact quantitative bounds $r/R > \tfrac{99}{100}$, $r - 2M > \tfrac{79}{100}$, $|\nabla r|_\delta \in [1, \tfrac{101}{100})$, $|\ell - \hat{x}|_\delta < \tfrac{101}{1000}$, $|\nabla H|_\delta \le \tfrac{104}{99}M/R^2$, $|D_e\ell|_\delta \le \tfrac{10000}{9801 R}|e|_\delta$ ($e \perp \hat{x}$), and the uniform exterior outer-expansion lower bound $R\,\theta_+(S_R) > \tfrac{7}{10} > 0$ (exact floor $> \tfrac{734}{1000}$). **Corollary:** Every closed outer-trapped surface on $\Sigma_0$ is strictly confined to $\{|x| < 1\}$.
2. **Theorem 2 (Initial-Slice Circumradius, Area, and Hawking-Mass Floors & Small-Data Exclusion):**
   Using only $B_0, B_1$ (no $B_2$ needed), proves:
   - Circumradius floor $\rho(\Sigma) \ge \rho_{\min}^{\mathbb{Q}}(B_0, B_1) = \frac{2}{\Lambda_+ B_0(16\Lambda_+ B_0^2 B_1 + 6 B_0^2)} > 0$ for every closed outer-trapped surface on $\Sigma_0$;
   - Explicit small-data threshold $\max(\|g-\delta\|_{C^0(B_1)}, \|\partial g\|_{C^0(B_1)}, \|k\|_{C^0(B_1)}) \le \tfrac{1}{20}$ excludes all closed outer-trapped surfaces on $\Sigma_0$;
   - Mean-curvature bound $|H_g| < -\operatorname{tr}_\Sigma k \le 6 B_0^2$ and elementary Cartesian monotonicity area floor $\operatorname{Area}_g(\Sigma) \ge A_{\min}(B_0, B_1) = \pi R_0^2 e^{-\Lambda_* R_0} > 0$ ($R_0 = \frac{1}{4\mu_1}$, $\Lambda_* = \frac{44}{3}\mu_1 + \frac{15}{2} B_0^2$) for every closed future-trapped surface on $\Sigma_0$;
   - Hawking-mass floor $m_H(\Sigma) > \sqrt{A_{\min}(B_0, B_1)/(16\pi)} > 0$.
3. **Theorem 3 (Sequential Compactness of $\overline{\mathcal{D}}(B)$ & Uniform Mass Gap $m_0(B) > 0$):**
   Proves $C^\infty(\mathbb{R}^3)$ sequential compactness of $\overline{\mathcal{D}}(B) = \mathcal{D}(B) \cup \mathcal{D}_0(B)$, linear-in-$M$ weighted exterior decay as $M \to 0$, Minkowski rigidity on $\mathcal{D}_0(B)$ (Witten 1981), and the uniform positive mass floor $M(D) \ge m_0(B) > 0$ for all $D \in \mathcal{D}_{\mathrm{trap}}(B)$ via Christodoulou–Klainerman (1993) and Penrose (1965). Part 3 (and the compactness/rigidity steps used for it) is a written-out version of the remark "The mass cannot go to zero" in the PC-90843 statement (issue #6873), not a new result.
4. **Theorem 4 (Bondi Energy, Recoil, and Sharp Angular Radiation Cap Inequalities):**
   Proves $0 \le E_{\mathrm{rad}}(D) \le M$, $|\vec{P}_B(u)| \le \min(m(u), M - m(u))$, $M_B(u)^2 \ge M(2m(u) - M)$ for $m(u) > M/2$, simultaneous vanishing $m(u), M_B(u), |\vec{P}_B(u)| \le \varepsilon M$ when $E_{\mathrm{rad}}(u) \ge (1 - \varepsilon)M$, and the sharp cap bound $E(C_\theta(e)) \le \frac{1 + \varepsilon}{1 + \cos\theta} M$ (saturated by antipodal twin beams).
5. **Theorem 5 (Horizon Shielding for Partial Null Infinities):**
   Proves via domain of dependence and the vacuum Raychaudhuri focal-length barrier ($s_* \le 2/\theta_0 < \infty$) that every closed future-trapped surface $\Sigma \subset \mathcal{M}(D)$ satisfies $\Sigma \cap J^-(\mathcal{I}) = \emptyset$ for every partial null infinity $\mathcal{I}$.
6. **Theorem 6 (Hölder / $C^{1,\alpha}$ Zoom-In Scaling Estimates; Revision 2: no obstruction claimed):**
   Proves zoom-in decay $\|\tilde{g}_s - \delta\|_{C^{1,\alpha}(B_1)} \le C s^{1+\alpha}$, $\|\tilde{k}_s\|_{C^0(B_1)} \le C s$, and, for a thin pulse of width $s$, the amplitude bound $|k| \le B s^\alpha$ and the integral bound $s\int_0^s |k|^2\, dr \le B^2 s^{2+2\alpha} \le B^2 s^2$. Revision 2: the integral bound tends to $0$ also at $\alpha = 0$, so it gives no contrast with $\alpha = 0$; only the amplitude bound stops decaying at $\alpha = 0$. No link to trapped-surface formation is proved and no obstruction is claimed.
7. **Theorem 7 (Exact Conditional Reduction & Counterexample Dichotomy):**
   - **Part A:** Reduces the affirmative bound $E_{\mathrm{rad}}(D) \le (1 - \delta(B))M$ (with explicit $\delta(B) = \frac{5\sqrt{A_*(B)}}{2\sqrt{\pi}} \in (0, 1]$) to two analytical inputs: **(H1)** a uniform dynamical horizon-area floor $\operatorname{Area}(\mathcal{A}_u) \ge A_*(B)$ and **(H2)** the Bondi–Penrose inequality $M_B(u) \ge \sqrt{\operatorname{Area}(\mathcal{A}_u)/(16\pi)}$. For the initial-trapped subclass, Revision 1 claimed that Theorem 2 supplies **(H1)** under Hawking area monotonicity; Revision 2 **withdraws** this (the step $\operatorname{Area}(\mathcal{A}_u) \ge \operatorname{Area}_g(\Sigma)$ is not Hawking's area theorem, and an enclosing surface can have smaller area), so (H1) remains open there too.
   - **Part B:** Establishes six necessary properties of any disproof sequence $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ with $E_{\mathrm{rad}}(D_n)/M_n \to 1$. Parts B(1)-(2) are a written-out version of the remark "What a counterexample looks like" in the PC-90843 statement, not new results. Revision 2: B(6) now states only that under (H2) the horizon areas tend to $0$; the conclusion that the sequence eventually leaves the initial-trapped subclass is withdrawn.

## Exact Rational Verification (`verify_certificate.py` / `check_output.txt`)

- **Command:** `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- **Dependencies:** Python 3 standard library only (`fractions.Fraction`, `sys`; integer square root by integer Newton iteration); no external packages, no floating-point arithmetic, no timing output.
- **Results:** **17/17** positive exact rational certificates + **14/14** adversarial negative controls (**31/31 total**) passed (`ALL_CHECKS_PASSED`, exit code 0).
- **Optimization guard:** `python3 -O verify_certificate.py` exits with code **2** (`__debug__` guard).
- **Revision 2 checks:** `POS-15` (Theorem 6 restated), `POS-17` (Theorem 7B(6) under (H2)), `NEG-13` (rejects the Revision 1 "contrast with alpha = 0"), `NEG-14` (rejects "enclosing cut has at least the enclosed area").
