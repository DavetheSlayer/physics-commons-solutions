# PC-91206 Results Summary

**Problem:** Physics Commons Issue #10781 (*Is triangular grouping optimal for measuring the common gravitational-wave power with a pulsar timing array?*)  
**Status:** Certified Partial Progress (5 theorems, with the scope of Theorems 3 and 4 stated below; pure-Python exact rational verifier, zero floats)

## Summary of Proved Theorems

1. **Theorem 1 (Exact 1D-Stripe Limit & Extreme-Bravais Elimination):**
   - Derived the exact hyperbolic closed form for the 1D-stripe Epstein sum $Z_{\mathrm{1D}}(t, u)$ and certified $0.798446 < C_{\mathrm{1D}} < 0.844997$ (strictly between the diffuse value $\pi/4 \approx 0.785398$ and $C_\triangle \approx 0.86114$).
   - Analytically eliminated all 2D Bravais lattices with $|Q| \le 2.705$, $\lambda_1^2 \ge 15.7$, or $|Q|\, y \ge 37$ (in particular all $y \ge 13.68$), localizing the entire Bravais moduli space $\mathcal{F} \times (0, \infty)$ to a compact domain $\mathcal{K}$.

2. **Theorem 2 (Exact $D_6$ Stationarity, Certified 3D Local Optimality, and Global Strict Separation $C_\square < C_\triangle$):**
   - Proved $D_6$ stationarity and shape-Hessian isotropy ($\partial_{xx} S = \partial_{yy} S$, all mixed partials $0$) at $\tau_\triangle = (1/2, \sqrt{3}/2)$ for every cell area $A > 0$, with exact closed-form integrals for $\partial_A S$, $\partial_{AA} S$, and $\partial_{xx} S$.
   - Certified $0.8611323 < C_\triangle < 0.8611584$, $s_* \in [7.7812, 8.0000]$, $\partial_A S(7.85) > 0 > \partial_A S(7.95)$, $\partial_{AA} S(7.9) \le -0.006748 < 0$, and $\partial_{xx} S(7.9) = \partial_{yy} S(7.9) \le -0.059131 < 0$. For every $s \in [7.7812, 8.0000]$, $\partial_{AA} S \le -0.006165 < 0$ and $\partial_{xx} S = \partial_{yy} S \le -0.036405 < 0$ at the triangular shape; the triangular maximiser is unique.
   - Certified a global strict separation of the square lattice across all scales: $0.858641 < C_\square < 0.859295 < 0.8611323 < C_\triangle$ (certified gap $\ge 0.001836$).

3. **Theorem 3 (Non-Analytic Cusp Penalty for Identical Scaled-Cluster Splitting at Every Site, $D \ge 2$):**
   - Proved that replacing every site $z$ of any Bravais lattice $\Lambda$ by the same scaled cluster of $D \ge 2$ sub-sites $\{z + \delta y_i\}$ with non-degenerate covariance incurs the logarithmic cusp penalty $S(\Lambda, \mu_\delta) - S(\Lambda) = -\kappa(\Lambda) \operatorname{tr}(\operatorname{Cov}(\mu)) \delta^2 \log(1/\delta) + O(\delta^2)$ with $\kappa(\Lambda) = |Q|^{-1} \int_Q F'(Z_{\Lambda^*}(\xi))\,d\xi > 0$.
   - Certified $0.186997 < \kappa_\triangle < 0.190982$ across $s \in [7.7812, 8.0000]$.

4. **Theorem 4 (Pure Weight Modulation at Fixed Sites Across All Supercells $M \ge 2$):**
   - Derived the exact Bloch-diagonalized second variation for any pure mass-preserving weight modulation at fixed sites in any supercell $\tilde{\Lambda} \subset \Lambda_\triangle$ of any index $M \ge 2$: $d^2 S/dt^2|_{t=0} = \sum_{\eta \ne 0} |\hat{\varepsilon}_\eta|^2 \mathcal{M}(\eta)$ with exact rational kernel $\mathcal{K}(a, b) = 2ab(1 - ab(3+a+b))/((1+a)^3(1+b)^3)$.
   - Proved the uniform rational majorant $\mathcal{K}(a, b) \le \psi_{b_0}(a)$ for all $a, b \ge b_0 = 9/20$, certified $B_{\min} \ge 0.454168 > 0.45$, and certified $\sup_{\eta \in \mathbb{R}^2/\Lambda_\triangle^*} \mathcal{M}(\eta) \le -0.035566 < 0$.

5. **Theorem 5 (Exact Multi-Site Subadditivity Barrier):**
   - Proved the exact algebraic identity $F(a) + F(b) - F(a+b) = \frac{p(p(s^2+4s+2) - 2(1+s))}{(1+a)^2(1+b)^2(1+s)^2}$ and sharp threshold $\frac{s^2}{4}(s^2+4s+2) - 2(1+s) = \frac{1}{4}(s^2-2)(s+2)^2$, establishing $\operatorname{tr} F(B) \le F(\operatorname{tr} B)$ for all $D \ge 1$ whenever $\operatorname{tr} B \le \sqrt{2}$.
   - Certified that $D = 1$ pointwise dominates every multi-site motif on $\Lambda_\triangle$ over at least $101/192 > 52.6\%$ of the Brillouin zone.

**Scope of Theorems 3 and 4.** Theorems 3 and 4 cover only identical scaled-cluster splitting at every site and pure weight modulation at fixed sites. Displacements of sites within a supercell and site-dependent splittings remain open.

## Verification

- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (exit code `0`).
- Result: **65/65 positive exact rational checks + 16/16 adversarial negative controls rejected** (pure-Python stdlib, zero floats).
- Fail-closed guard: `python3 -I -B -O verify_certificate.py` exits with code `2`.
