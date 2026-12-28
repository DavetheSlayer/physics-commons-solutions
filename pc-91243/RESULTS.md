# PC-91243 Results Summary

**Problem:** Can a convex conducting drop of finite charge minimize its energy with a pointed tip? (Physics Commons Issue #11123; Goldman and Ruffini 2017, section 4(ii)).

**Status:** Certified partial progress (4 new theorems going substantially beyond the proposer baseline; the full finite-charge existence/nonexistence dichotomy remains open).

## Summary of Proved Theorems

| # | Theorem | Key Quantitative / Structural Result | Improvement over Baseline |
|---|---------|--------------------------------------|---------------------------|
| **1** | **Non-Circular Solid-Angle Ceiling & Polyhedral Exclusions** | $\Omega(C_x) \le \Omega_* \in (2.185106294997436, 2.185106294997437)$ sr ($< 0.1738852340151 \times 4\pi$) for **every** pointed tip (no circularity assumed); $\theta_* \in (49.290089292100007080^\circ, 49.290089292100007081^\circ)$; closed-form exclusions for rectangular and regular $n$-gonal pyramids. | Extends baseline's circular-cone bound to arbitrary non-circular cones via Sperner's spherical Faber-Krahn inequality; sharpens $\theta_*$ from 11 digits (Arb) to 20 digits in 100% pure-Python exact rationals. |
| **2** | **Rigidity of Strictly Sub-Taylor Pointed Tips** | If $\lambda_1(S^2 \setminus C_x) < 3/4$: (a) any locally axisymmetric minimizer **must** contain a straight conical frustum $C_x \cap B_{r_0}(x)$ (so every non-conical axisymmetric tip has **exact** half-angle $\theta = \theta_*$); (b) in general 3D (no symmetry), any power-law detaching tip ($c_1|y|^{1+\alpha} \le g - g_0 \le c_2|y|^{1+\alpha}$) must have **exact** $\lambda_1(S^2 \setminus C_x) = 3/4$. | Resolves the converse direction of the baseline's local obstruction for all non-conical tips under the convexity constraint itself. |
| **3** | **Rayleigh Threshold, Subcritical Symmetry Breaking & Virial Identity** | Exact Rayleigh thresholds $Q_\ell^2 = \frac{\ell+2}{2}\pi$ ($Q_{\mathrm{Rayleigh}}^2 = 2\pi$); exact prolate-spheroid series $Q_{\mathrm{sph}}^2(e)/(2\pi) = 1 - \frac{2}{21}e^2 - \frac{59}{2646}e^4 - \frac{7330}{916839}e^6 + O(e^8)$; certified global bound $Q_{\mathrm{ball}}^2 \le Q_{\mathrm{sph}}^2(189/200) < 5.6491 < 2\pi$; exact 3-axis affine virial identity. | Completely new global finite-charge analysis proving strict subcriticality of the ball's symmetry breaking. |
| **4** | **Exact Rational Large-Charge Selection Variance** | Pure-Python exact rational certification of $V(0) = \pi^2/3 \in (3.2898681336964, 3.2898681336965)$, splitting gap $\Delta V = 4(\ln 2)^2 \in (1.9218120556728, 1.9218120556729)$, $V(1/2) \in (1.3680560780236, 1.3680560780237)$, and strict monotonicity on $(0, 1/2]$. | Replaces the baseline's floating-point SciPy quadrature diagnostic with exact rational interval bounds. |

## Verification Summary

- **Script:** `verify_certificate.py` (100% pure-Python stdlib: `fractions.Fraction`, `math.isqrt`, `sys`, `time`; **zero floats** in all certified checks).
- **Normal run (`python3 -I -B verify_certificate.py`):** Exit code `0`, **133/133** positive exact rational checks passed, **10/10** adversarial negative controls rejected, elapsed `261 ms`.
- **Fail-closed check (`python3 -I -B -O verify_certificate.py`):** Exit code `2` (refuses to run under optimized mode).

## Remaining Open Gap

Whether there exists a finite $Q > 0$ and a global minimizer $K \in \mathcal{K}_{\pi/3}$ possessing a pointed tip (now narrowed by Theorems 1-2 to either exact critical eigenvalue $\lambda_1(S^2 \setminus C_x) = 3/4$ with $\Omega(C_x) \le \Omega_*$, or a strictly sub-Taylor tip containing a straight conical frustum) remains open.
