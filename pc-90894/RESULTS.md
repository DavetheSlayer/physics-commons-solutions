# PC-90894 Results Summary

**Problem:** Bareket's conjecture for planar simply connected domains above $\beta_c$ and convex domains in all dimensions (Physics Commons PC-90894 / Issue #7740; Krejčiřík 2026, Open Problem 3).  
**Classification:** **Partial progress**

---

## Proved Unconditional Theorems

1. **Theorem 1 -- All-Coupling Strict Local Maximality & Spectral Gap of the Ball ($d \ge 2$, all $\beta > 0$):**
   - Exact closed-form second shape derivative for every spherical harmonic mode $\ell \ge 1$:
     $$S_\ell(d, k) = -\frac{\beta}{2}(\ell - 1)(\ell + d - 1) + A(d, k)\beta - \frac{A(d, k)^2}{D_\ell(d, k) - \beta}, \qquad S_1(d, k) \equiv 0.$$
   - Unconditional Riccati ODE bounds $0 < A(d, k) < \frac{d-1}{2}$ ($d \ge 3$) and $0 < A(2, k) < \frac{4}{3}$ ($d = 2$), plus one-line variational positivity $D_\ell(d, k) > \beta$, yielding uniform strict local maximality for **all** $\beta > 0$ and **all** $d \ge 2$:
     - $S_\ell(d, k) < -\beta < 0$ for all $d \ge 3, \ell \ge 2, \beta > 0$;
     - $S_\ell(2, k) < -\beta/6 < 0$ for all $\ell \ge 2, \beta > 0$.
   - Universal elementary Riccati enclosures for $\beta_{B,d}(k)$ giving $k^2 < \beta^2 + d\beta$ for all $d \ge 2, \beta > 0$.

2. **Theorem 2 -- Exact Higher-Dimensional Parallel-Coordinates Threshold $\beta_{\mathrm{dist}}(d)$ & Unconditional Sharp 3D Convex Bareket Theorem:**
   - Exact global Riccati perturbation law $\frac{d}{dz} R_k^{(d)}(z) = \frac{1}{d R_2^{d-1}} Q_d(k, z)$ for the mixed Robin-Neumann spherical shell $A_{R_1, R_2}$ in all $d \ge 2$, with endpoint derivative $q_d(k)/d$.
   - In $d = 3$, elementary closed form $q_3(k) = 1 - (k^2 + k^4)/\sinh^2 k$, unique positive root $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, and $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$.
   - Unconditional zero-gap proof of $Q_3(k, z) < 0$ for all $z > 0$ and all $k \in (0, k_{\mathrm{dist}}(3)]$, establishing $\lambda_1^\alpha(\Omega) \le \lambda_1^\alpha(B_1)$ for **all** bounded convex $\Omega \subset \mathbb{R}^3$ of volume $|B_1|$ and **all** $\alpha \in [-\beta_{\mathrm{dist}}(3), 0)$ (upgrading Gavitone-Krejčiřík-Paoli's non-explicit existential $\alpha_0(3)$ to the exact sharp limit of parallel coordinates).
   - Sharpness: for every $d \ge 2$ and every $\beta > \beta_{\mathrm{dist}}(d)$, $\mu_1^{-\beta}(A_{R_1, R_2}) > \lambda_1^{-\beta}(B_1)$ for sufficiently small $R_1 > 0$.
   - Certified rational enclosures:
     - $d = 2$: $k_{\mathrm{dist}}(2) \in (2.2621424, 2.2621426)$, $\beta_{\mathrm{dist}}(2) \in (1.6659600, 1.6659603)$;
     - $d = 3$: $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$;
     - $d = 4$: $k_{\mathrm{dist}}(4) \in (3.3564752, 3.3564754)$, $\beta_{\mathrm{dist}}(4) \in (2.0282197, 2.0282200)$;
     - $d = 5$: $k_{\mathrm{dist}}(5) \in (3.8151992, 3.8151994)$, $\beta_{\mathrm{dist}}(5) \in (2.1636161, 2.1636164)$.

3. **Theorem 3 -- Unconditional All-Coupling Global Inequalities ($d \ge 2$, all $\beta > 0$):**
   - **(a) All rectangular boxes:** $\lambda_1^{-\beta}(Q) \le \lambda_1^{-\beta}(Q_{\mathrm{cube}}) < \lambda_1^{-\beta}(B_1)$ for every $Q = \prod_{i=1}^d (0, L_i)$ with $|Q| = |B_1|$, every $d \ge 2$, and every $\beta > 0$.
   - **(b) Large-perimeter cutoffs:** Universal constant-trial cutoff $P_{\mathrm{const}}(d, \beta) = k^2/(d\beta)$ for all Lipschitz domains, and strictly sharper constant-curvature Riccati shell cutoff $P_{\mathrm{shell}}(d, \beta)$ for all convex domains.
   - **(c) Star-shaped / convex strong-coupling optimality:** 3-line Minkowski identity proof that $H_{\max}(\partial\Omega) \ge |\partial\Omega|/(d|\Omega|) \ge 1$ for all $C^2$ star-shaped domains, implying $\lambda_1^{-\beta}(\Omega) < \lambda_1^{-\beta}(B_1)$ for all sufficiently large $\beta$ whenever $\Omega \neq B_1$.

4. **Theorem 4 -- Exact 3D Full-Robin Shell Crossing $\beta_c(3)$ & Dimensional Drop $\beta_c(3) < \beta_c(2)$:**
   - Certified exact rational witness at $k = 49547/10000$, $a = 1532/10000$ proving the 3D full-Robin spherical shell beats $B_1$ at $\beta < 3.9553$ (with strictly positive, strictly increasing ground state from $1/a - \beta > 0$), establishing the strict dimensional drop $\beta_c(3) < 3.9553 < 4.1115 < \beta_c(2)$.

5. **Theorem 5 -- Exact Conditional Reduction:**
   - Isolates any hypothetical counterexample to Open Problem 3(a) or 3(b) to the compact intermediate isoperimetric window $1 < |\partial\Omega|/|\partial B_1| < P_{\mathrm{shell}}(d, \beta)$ (bounded away from $B_1$ locally by Theorem 1) at $\beta > \beta_c(2)$ (for 3a) or $\beta > \beta_{\mathrm{dist}}(3)$ (for 3b in $d = 3$), and identifies the exact curvature-weighted parallel-coordinates defect $\mathcal{D}_{\mathrm{curv}}(\Omega, \beta)$ required to close the remaining gap.

---

## Verification Status

- Script: `verify_certificate.py` (pure Python 3 stdlib, `int`/`fractions.Fraction` exact interval arithmetic, zero floating-point arithmetic in any check).
- Normal run (`python3 -I -B verify_certificate.py`): **36/36 checks PASSED (22 positive certificates + 14 adversarial negative controls)** in **0.549s**.
- Optimized mode guard (`python3 -I -B -O verify_certificate.py`): **exits with code 2** (fail closed).
