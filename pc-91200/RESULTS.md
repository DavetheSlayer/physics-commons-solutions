# PC-91200 Results Summary

**Problem:** Is the sharp area coefficient for the screening response of a conducting plate $\Delta'(\kappa) \ge \frac{32}{3\pi^2}\delta$?
**Status:** **Partial progress** (five new unconditional theorems + Exact Conditional Reduction Theorem; zero counterexamples found across broad convex-plate scans).

## Proved Unconditional Theorems

1. **Theorem 1 (Signed-Distance Coarea Lower Bound & Universal Capacitance Gap):**
   - Self-contained 3-line proof of the inner-parallel-set perimeter inequality $P(K_{-t}) \le 2\pi(1-t)$ from Cauchy's width formula and Steiner's formula.
   - Exact closed-form vertical disk energy density at $\kappa = 0$:
     $$\phi_0(r) = \frac{8}{\pi^2}\int_0^\infty \frac{dt}{(1+t^2)^{3/2}\sqrt{1+t^2-r^2}} = \frac{2}{\pi}\sum_{m=0}^\infty a_m r^{2m}, \qquad a_m = 2\,\frac{\binom{2m}{m}}{4^m}\,\frac{\binom{2m+2}{m+1}}{4^{m+1}} > 0.$$
   - Exact 1D completing-the-square lower bound $\phi_\kappa(r) \ge 2\kappa$ for all $\kappa > 0$.
   - **Universal capacitance gap** for every compact convex plate $K$ of perimeter $2\pi$ and every $\kappa \ge 0$:
     $$\Delta(\kappa) = C_\kappa(B) - C_\kappa(K) \ge \max\!\left(\frac{2}{\pi}\left(1 + \frac{3}{16}\frac{\delta}{\pi}\right),\, 2\kappa\right)\delta.$$

2. **Theorem 2 (Explicit Universal Zero-Screening Bound & Sharp Thin-Plate Resolution):**
   - **Universal explicit bound for all convex plates $K$ of perimeter $2\pi$:**
     $$D_0(K) \ge \frac{8}{\pi^2}\left(1 + \frac{23}{2048}\frac{\delta}{\pi}\right) > \frac{8}{\pi^2} = \frac{3}{4}\cdot\frac{32}{3\pi^2} \in (0.81056,\, 0.81057),$$
     closing **75.0%** of the sharp constant with zero unspecified constants.
   - **Full sharp conjecture proved unconditionally for all thin convex plates** $|K|/\pi \le \frac{3}{25}$ ($\delta \ge \frac{22}{25}\pi$) via a 6-subinterval monotonicity cover of the 3D Steiner parallel-surface upper bound $C_0^{\mathrm{par}}(|K|)$.

3. **Theorem 3 (Exact $C^2$ Small-$\kappa$ Expansion & Unconditional Positive Screening Slope for All Ellipses):**
   - Eliminates the $O(\kappa|\log\kappa|)$ remainder in [1]: $C_\kappa'(K) = \frac{c_0^2}{4\pi} + \frac{c_0^2}{4\pi}(\frac{c_0}{2\pi} - m_1(K))\kappa + O_K(\kappa^2)$.
   - Exact disk chord moments: $m_1(B) = \frac{\pi}{3}$, $m_2(B) = \frac{4}{3}$, $C_B''(0^+) = \frac{64}{\pi^2} - \frac{16}{3} \in (1.15, 1.16)$.
   - **Exact invariance** $m_1(E) = \frac{\pi}{3}$ for every ellipse $E$ of perimeter $2\pi$, proving $\Delta''(0^+) = f(8) - f(c_0(E)) > 0$ unconditionally for every nondisk ellipse, with exact near-disk limit $\lim_{t\to 0}\Delta''(0^+)/\delta = \frac{64}{\pi^3} - \frac{32}{9\pi} \in (0.93, 0.94) > 0$.

4. **Theorem 4 (Borell Horizontal-Slice Deficit & $\kappa^2$-Concavity):**
   - Slice-by-slice isoperimetric deficit lower bound $\Delta'(\kappa) \ge 4\kappa\int_0^1 t\int_{-\infty}^\infty (\frac{P(S_{t,z})^2}{4\pi} - |S_{t,z}|_2)\,dz\,dt \ge 0$.
   - Concavity of $C_{\sqrt{s}}(K)$ in $s = \kappa^2$ yielding $C_\kappa'(K) \le \frac{2}{\kappa}(C_\kappa(K) - C_0(K))$ and non-increasing $C_\kappa'(K)/\kappa$.

5. **Theorem 5 (Exact Conditional Reduction Theorem):**
   - Full PC-91200 reduces cleanly to **(H1)** $C_0(K)^2 \le \frac{64}{3}(1 + \frac{2|K|}{\pi})$ on $|K|/\pi \in (\frac{3}{25}, 1)$ and **(H2)** $\Delta'(\kappa) \ge \Delta'(0^+)$ for all $\kappa > 0$.

## Certified Rational Enclosures & Verification

- `verify_certificate.py`: **20/20 positive certificates + 14/14 adversarial negative controls = 34/34 passed** in ~11 ms, 100% pure `int`/`fractions.Fraction` (zero floating-point checks), fail-closed on `python3 -O` (exit code 2).
- Key rational enclosures:
  - $\frac{32}{3\pi^2} \in (\frac{108075}{100000}, \frac{108076}{100000})$, $\frac{8}{\pi^2} \in (\frac{81056}{100000}, \frac{81057}{100000})$.
  - $C_B''(0^+) = \frac{64}{\pi^2} - \frac{16}{3} \in (\frac{115}{100}, \frac{116}{100})$.
  - $\lim_{t\to 0}\frac{\Delta''(0^+)}{\delta} = \frac{64}{\pi^3} - \frac{32}{9\pi} \in (\frac{93}{100}, \frac{94}{100})$.
