# Results Summary — PC-91241

**Verdict:** Partial progress (5 rigorously proved theorems, 100% certified by standalone pure-Python exact rational verifier `verify_certificate.py`; the fully unrestricted question $\liminf_{R\to\infty} R^2(\Gamma_\infty - \Gamma(R)) > 0$ remains open).

## Proved Theorems

1. **Theorem 1 (Pure-Rational Constant Enclosures):** Independent, zero-dependency exact `Fraction` enclosures (replacing `python-flint`):
   - $c^2 \in [34568598686037/10^{13},\; 34568598686038/10^{13}]$
   - $\alpha = \Gamma_\infty \in (0.6284810424520,\; 0.6284810424522)$
   - $\kappa = (c^2 - a^2 - b^2)/2 \in (0.4784299343018,\; 0.4784299343019]$
   - Grid penalty coefficient $\frac{\alpha\kappa}{3} \in (0.1002280479,\; 0.1002280480)$

2. **Theorem 2 (Exact $SL(2,\mathbb{R})$ / Hyperbolic-Geometry Equivalence):** For every stack and every $y > 0$, $U(iy)$ is unitarily equivalent to $\mathcal{M}(y) = \operatorname{diag}(e^{-t_m y}, e^{t_m y}) O(-\phi_{m-1}) \cdots O(-\phi_1) \operatorname{diag}(e^{-t_1 y}, e^{t_1 y}) \in SL(2,\mathbb{R})$, and $2(y U_0 - \log\|U(iy)\|_2)$ equals the exact hyperbolic triangle-inequality deficit in $\mathbb{H}^2$ of the $m$-segment polygonal path with edge lengths $2 t_j y$ and exterior turning angles $2\phi_j$.

3. **Theorem 3 (Exact 3-Plate Two-Scale Obstruction Families):** Two closed-form 3-plate families proving that naive pointwise two-scale comparison $\Delta(iY) \ge c\,\Delta(iy)$ fails unconditionally if either restriction is dropped:
   - *Thin-plate bridge* $t = (L, \epsilon, L)$, $\phi = (\pi/4, \pi/4)$ ($|\cos\phi_j| = 1/\sqrt{2}$): $\frac{1}{2}\operatorname{tr}(\mathcal{M}^T\mathcal{M}) = \cosh(4Ly)\sinh^2(\epsilon y) + \cosh^2(\epsilon y)$, giving $\Delta(iY)/\Delta(iy) \to \frac{\log 2}{2Ly} \to 0$.
   - *Near-orthogonal destructive interference* $t = (L, t_2, L)$, $\tan\phi = e^{t_2 y}$ ($t_j \ge t_2 > 0$): $\mathcal{M}_{22}(y) = 0$ identically, $\frac{1}{2}\operatorname{tr}(\mathcal{M}^T\mathcal{M}) = 1 + 2 e^{-4Ly}\sinh^2(t_2 y)$, giving $\Delta(iY)/\Delta(iy) \le \frac{2t_2}{2L+t_2} + o(1) \to 0$.

4. **Theorem 4 (Main Result — Cluster-Bridging Inverse-Square Lower Bound):** Directly resolves the thin-intervening-plate obstruction of PC-91241 §15. For any $\eta \in (0,1)$, $\mu \in (0,1]$, and $R \ge R_0(\eta,\mu)$, every stack with $m \le RT$, $\sum t_j \le T$, thin-cluster thicknesses $\tau_p \le \beta_{\eta,\mu}/R$ (arbitrary number of arbitrarily thin plates at arbitrary angles, no $o(1/R^2)$ cap on total thin thickness), and thick-to-thick angle separation $|\cos(\theta_{j_{p+1}} - \theta_{j_p})| \ge \mu$ satisfies
   $$
   \limsup_{T\to\infty} \sup_{\text{admissible}} \frac{-\log E}{T} \le \alpha - \frac{c_{\eta,\mu}}{R^2}
   $$
   with 100% explicit computable rational constants ($C_4 = 35$, $y_0 = 8$, $Y_0 = 16$, Harnack constant $80$, $2\times 2$ contraction factor $15/64$, $\delta_0 = \mu/32$, $q_0 = \mu^2/128$, $M = \lceil 11520/\mu \rceil$, $\beta_{\eta,\mu} = \frac{\mu}{40 MK}$).

5. **Theorem 5 (Exact Finite-Budget Unequal-Thickness Improvement):** At $m = 3, T = 3$ ($R = 1$), every equal-thickness stack satisfies $E_{\mathrm{equal}}(3,3) > 4/10 = 0.4000$, while the explicit Pythagorean stack $t = (3/4, 3/2, 3/4)$, $e^{2i\phi} = \frac{259 + 660i}{709}$ achieves $E_{\mathrm{unequal}} < 366/1000 = 0.366$ on the entire continuous band $[1/2, 3/2]$ ($> 8.6\%$ amplitude reduction, $> 16.4\%$ power reduction).

## Verification Summary

- Command: `python3 -I -B verify_certificate.py`
- Runtime: `524 ms` (pure Python stdlib `int`/`Fraction`, zero floats, zero external packages)
- Checks: `5/5` theorems + `6/6` adversarial negative controls PASSED
- Fail-closed `-O` check: `python3 -I -B -O verify_certificate.py` exits with code `2`
