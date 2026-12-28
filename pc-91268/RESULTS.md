# PC-91268 Results Summary

**Problem:** PC-91268 (Issue #11392) — *How rare is an early last collision in a sticky gas with long-range velocity correlations?*
**Status:** Certified **Partial progress** (four unconditional theorems; first explicit certified two-sided constants on $\liminf$ and $\limsup$; exact identification of both competing mechanisms and candidate limiting constant $\Lambda^*$).

## Main Certified Constants

All numerical enclosures below are certified in pure-Python stdlib zero-float 96-bit dyadic rational interval arithmetic (`verify_certificate.py`, 221 exact theorem checks + 7 runtime negative controls + 1 `-O` fail-closed guard):

| Quantity | Exact Formula | Certified 96-bit Enclosure |
| :--- | :--- | :--- |
| fGn($3/4$) spectral floor $f_{\min}$ | $\dfrac{3\sqrt{2}}{4\pi^3}$ | $[0.0342079180, 0.0342079181]$ |
| Exact fGn($H$) ordering rate ($H = 3/4$) | $\dfrac{3}{2} - H = \dfrac{3}{4}$ | Exact rational $3/4$ |
| Isolated unit parabolic-arch energy $E_{\mathrm{iso}}$ | $\dfrac{4}{5\pi}$ | $[0.2546479089, 0.2546479090]$ |
| Periodic unit parabolic-arch energy $E_{\mathrm{per}}$ | $\dfrac{4}{3\pi^2}\,\zeta\!\left(\dfrac{3}{2}\right)$ | $[0.3529186165, 0.3529186166]$ |
| Cross-term amplification $E_{\mathrm{per}} / E_{\mathrm{iso}}$ | $\dfrac{5}{3\pi}\,\zeta\!\left(\dfrac{3}{2}\right)$ | $[1.3859081665, 1.3859081666]$ |
| Midpoint contrast variance $\operatorname{Var}(C_{[0,1]})$ | $\dfrac{\sqrt{2} - 1}{4}$ | $[0.1035533905, 0.1035533906]$ |
| **Upper bound on $\limsup$** ($\Lambda^* = \alpha^*$) | $\left(\dfrac{5\,\zeta(3/2)}{3\pi^2}\right)^{2/5}$ | $[0.7208316255, 0.7208316256]$ |
| **Lower bound on $\liminf$** ($c_{\mathrm{low}}$) | $\left(\dfrac{9}{50}\right)^{3/5}\left(\dfrac{\sqrt{2}+1}{80}\right)^{2/5}$ | $[0.0881125525, 0.0881125526]$ |
| Remaining upper/lower ratio $\Lambda^* / c_{\mathrm{low}}$ | — | $[8.1808051742, 8.1808051743]$ |
| $N=8$ bridge barrier witness $Z_8^{\mathrm{br}}(X_{\mathrm{wit}})$ | $w_{\mathrm{br}}^\top X_{\mathrm{wit}}$ on $[0, 3/8, 4/8, 5/8, 1]$ | $[-1.9312828673, -1.9312828672]$ |

## Summary of Proved Unconditional Theorems

1. **Theorem 1 (Exact Stationary fGn Ordering Asymptotic):** For all $H \in (1/2, 1)$, $\lim_{m \to \infty} (-\log \Pr(\Delta_1 \le \cdots \le \Delta_m)) / (m \log m) = \frac{3}{2} - H$ ($= 3/4$ for $H = 3/4$), with explicit uniform spectral floor $f_{3/4}(\theta) \ge \frac{3\sqrt{2}}{4\pi^3}$.
2. **Theorem 2 (Exact Parabolic-Arch Energies & Structural Laws):** Exact Gagliardo identity $\|J g\|_{\mathcal{H}_{3/4}}^2 = \frac{1}{3\pi} \iint |g(x)-g(y)|^2 |x-y|^{-3/2}\,dx\,dy$; exact $E_{\mathrm{iso}} = \frac{4}{5\pi}$ and $E_{\mathrm{per}} = \frac{4}{3\pi^2}\zeta(3/2)$; strict cross-term positivity $\langle J g_{I_a}, J g_{I_b} \rangle = \frac{5}{2\pi}\iint h_{I_a}(x) h_{I_b}(y)|x-y|^{-7/2}\,dx\,dy > 0$; unconditional refinement monotonicity $\|J g_{\Pi'}\|^2 \le \|J g_{\Pi}\|^2$ via the exact single-split formula $\frac{12}{5} - G(c) > 4c(1-c) > 0$; and unique global optimality of $h_{\mathrm{per}}$ for the fractional periodic obstacle problem.
3. **Theorem 3 (Sharp Upper Bound on $\limsup$):** $\limsup_{s \to \infty} (-\log p(s)) / (s^{4/5}(\log s)^{3/5}) \le \Lambda^* = (\frac{5\zeta(3/2)}{3\pi^2})^{2/5} \approx 0.720832$, achieved via a quadratic Cameron-Martin shift $\gamma = m^{1/2}$, localized bump planting at radius $\delta d$, Anderson + Shao small-ball control $\Pr(\|Y\|_\infty \le d^{3/4}) \ge \exp(-C m)$, cell-by-cell oscillation concentration eliminating the $\sqrt{\log m}$ factor in $s|Z|$, and refinement monotonicity.
4. **Theorem 4 (Explicit Lower Bound on $\liminf$, Negative Covariance & Bridge Barrier):** Strict negativity $\operatorname{Cov}(C_{I_1}, C_{I_2}) < 0$ for all disjoint (including touching) intervals eliminates bin-skipping and dyadic-scale losses in the long-face bound; sequential chain-rule conditioning on spacing-2 bumps eliminates pairing loss in the short-face bound; together they yield $\liminf_{s \to \infty} (-\log p(s)) / (s^{4/5}(\log s)^{3/5}) \ge c_{\mathrm{low}} \approx 0.088113$. Finally, an explicit $N=8$ bridge witness certifies $Z_8^{\mathrm{br}} < -1 < 0$, ruling out the naive pointwise $Z^{\mathrm{br}} \ge 0$ approach.

## What Remains Open

Closing the remaining factor of $8.18\times$ between $c_{\mathrm{low}} \approx 0.088113$ and $\Lambda^* \approx 0.720832$ (and proving existence of the limit) requires:
1. Replacing the single-midpoint contrast $C_I$ (which captures $\frac{\sqrt{2}+1}{32} \approx 0.07544$ vs. $\frac{1}{2}E_{\mathrm{per}} \approx 0.17646$) by a full multi-point or continuum parabolic-arch test over random partitions while controlling the negative $Z^{\mathrm{br}}$ fluctuations exposed by Theorem 4(3).
2. Closing the factor-of-2 spacing loss in the short-face bump bound (from $\frac{3}{8}(1-\theta)$ to $\frac{3}{4}(1-\theta)$) and proving a sharp joint large-deviation lower bound coupling both short and long faces simultaneously without a binary $\theta$ split.
