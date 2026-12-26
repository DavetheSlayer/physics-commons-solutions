# PC-90843 Results Summary

**Problem:** Physics Commons **PC-90843** (Issue #6873) — *Can collapsing gravitational waves with smooth data radiate all but an arbitrarily small fraction of their mass and still form a black hole?*
**Claim Status:** Rigorous **Partial progress** (six unconditional theorems + Exact Conditional Reduction and Dichotomy Theorem). Does **not** claim an unconditional resolution of the full Task or Milestones 1–2.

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
   Proves $C^\infty(\mathbb{R}^3)$ sequential compactness of $\overline{\mathcal{D}}(B) = \mathcal{D}(B) \cup \mathcal{D}_0(B)$, linear-in-$M$ weighted exterior decay as $M \to 0$, Minkowski rigidity on $\mathcal{D}_0(B)$ (Witten 1981), and the uniform positive mass floor $M(D) \ge m_0(B) > 0$ for all $D \in \mathcal{D}_{\mathrm{trap}}(B)$ via Christodoulou–Klainerman (1993) and Penrose (1965).
4. **Theorem 4 (Bondi Energy, Recoil, and Sharp Angular Radiation Cap Inequalities):**
   Proves $0 \le E_{\mathrm{rad}}(D) \le M$, $|\vec{P}_B(u)| \le \min(m(u), M - m(u))$, $M_B(u)^2 \ge M(2m(u) - M)$ for $m(u) > M/2$, simultaneous vanishing $m(u), M_B(u), |\vec{P}_B(u)| \le \varepsilon M$ when $E_{\mathrm{rad}}(u) \ge (1 - \varepsilon)M$, and the sharp cap bound $E(C_\theta(e)) \le \frac{1 + \varepsilon}{1 + \cos\theta} M$ (saturated by antipodal twin beams).
5. **Theorem 5 (Unconditional Horizon Shielding for Partial Null Infinities):**
   Proves via domain of dependence and the vacuum Raychaudhuri focal-length barrier ($s_* \le 2/\theta_0 < \infty$) that every closed future-trapped surface $\Sigma \subset \mathcal{M}(D)$ satisfies $\Sigma \cap J^-(\mathcal{I}) = \emptyset$ for every partial null infinity $\mathcal{I}$.
6. **Theorem 6 (Subcritical Hölder / $C^{1,\alpha}$ Zoom-In Scaling Obstruction):**
   Proves exact vacuum zoom-in decay $\|\tilde{g}_s - \delta\|_{C^{1,\alpha}(B_1)} \le C s^{1+\alpha}$, $\|\tilde{k}_s\|_{C^0(B_1)} \le C s$, and thin-pulse focusing integral $s\int_0^s |k|^2\, dr \le B^2 s^{2+2\alpha} \to 0$ for $\alpha \in (0, 1)$, contrasting with $\alpha = 0$.
7. **Theorem 7 (Exact Conditional Reduction & Counterexample Dichotomy):**
   - **Part A:** Reduces the affirmative bound $E_{\mathrm{rad}}(D) \le (1 - \delta(B))M$ (with explicit $\delta(B) = \frac{5\sqrt{A_*(B)}}{2\sqrt{\pi}} \in (0, 1]$) to two minimal analytical inputs: **(H1)** a uniform dynamical horizon-area floor $\operatorname{Area}(\mathcal{A}_u) \ge A_*(B)$ and **(H2)** the Bondi–Penrose inequality $M_B(u) \ge \sqrt{\operatorname{Area}(\mathcal{A}_u)/(16\pi)}$. For the initial-trapped subclass $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$, Theorem 2 already supplies **(H1)** assuming Hawking area monotonicity.
   - **Part B:** Establishes six simultaneous necessary structural properties of any disproof sequence $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ with $E_{\mathrm{rad}}(D_n)/M_n \to 1$.

## Exact Rational Verification (`verify_certificate.py` / `check_output.txt`)

- **Command:** `python3 -I -B verify_certificate.py`
- **Dependencies:** Pure Python 3 standard library (`fractions.Fraction`, `math.isqrt`, `sys`, `time`); zero external packages, zero floating-point arithmetic in any pass/fail check.
- **Results:** **16/16** positive exact rational certificates + **12/12** adversarial negative controls (**28/28 total**) passed in **42.713 ms** (`ALL_CHECKS_PASSED`, exit code 0).
- **Optimization guard:** `python3 -O -I -B verify_certificate.py` exits with code **2** (`__debug__` guard verified).
