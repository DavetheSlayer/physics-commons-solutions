# Results Summary: Complete Disproof of PC-91247

## Verdict

**Disproof** of PC-91247 (Issue #11157: *Can kites and isosceles triangles maximize added rotational inertia at prescribed translational added masses?*).

No: there exist compact convex centrally symmetric hexagons (chamfered rhombi) $K_{\delta,\varepsilon}$ with nonempty interior that strictly beat **every** isosceles triangle and **every** convex kite matching their principal translational added masses $(m_+, m_-)$.

## Proved Theorems and Exact Certified Constants

1. **Universal High-Anisotropy Bound (Lemma 2.1 & Lemma 3.1):**
   Every compact convex section $K$ satisfies $\sum_{n \ge 2} (n-1)^3 |b_n|^2 \le 1$ (6-line Parseval proof) and, rotated so $h = b_2 \in (0, 1)$ with $\delta = 1 - h$ and $E_3 = \sum_{n \ge 3}(n-1)|b_n|^2$,
   $$
   \frac{R(K) - \tfrac{1}{2}}{\sqrt{1 - r(K)}} \le \frac{4 h^2 \operatorname{Re} b_4}{H^{3/2}\sqrt{\delta^2 + E_3}} + \frac{20}{H^{3/2}}\sqrt{\delta^2 + E_3}.
   $$

2. **Exact Rhombus Limit and Uniform Upper Bound on All Kites & Isosceles Triangles (Theorem 2):**
   For every sequence $P_k$ of convex kites or isosceles triangles with $r(P_k) \to 1^-$ (covering all three exhaustive regimes: $h \to 1^-$ with $\cos\phi \in [0, 1/\sqrt{2}]$, $h \to 1^-$ with $\cos\phi \ge 1/\sqrt{2}$, and $h \to -1^+$),
   $$
   \limsup_{k \to \infty} \frac{R(P_k) - \tfrac{1}{2}}{\sqrt{1 - r(P_k)}} \le \max_{c \in [0, 71/100]} C_{80}(c) < \sqrt{0.160335} \approx 0.40041853,
   $$
   certified by a gapless 16-leaf 128-bit dyadic rational interval tiling of $[0, 71/100]$ (with $C_{80}(0)^2 \in [0.1603175085, 0.1603175086]$). Thin rhombi achieve the exact closed-form limit
   $$
   \frac{1}{3\sqrt{\ln 2}} \approx 0.40037415176, \qquad \left(\frac{1}{3\sqrt{\ln 2}}\right)^2 = \frac{1}{9\ln 2} \approx 0.1602994490.
   $$

3. **Counterexample Family — Chamfered Rhombi (Theorem 1 & Main Theorem):**
   For $c_0 = \cos(2\varepsilon) = \frac{999}{1000}$ ($\varepsilon \approx 0.022364$ rad) and $\delta \in (0, 1/2)$, the centrally symmetric convex hexagon $K_{\delta,\varepsilon}$ with exterior Schwarz-Christoffel derivative $D_{\delta,\varepsilon}(z) = (1 - z^2)^{1-\delta}(1 + 2 c_0 z^2 + z^4)^{\delta/2}$ satisfies
   $$
   \lim_{\delta \to 0^+} \frac{R(K_{\delta,\varepsilon}) - \tfrac{1}{2}}{\sqrt{1 - r(K_{\delta,\varepsilon})}} = C_{\mathrm{hex}}(999/1000),
   $$
   with certified enclosure
   $$
   C_{\mathrm{hex}}(999/1000)^2 \in [0.1603519508,\; 0.1603520318] > 0.160351 > 0.160335.
   $$
   Hence for all sufficiently small $\delta > 0$, $K_{\delta,\varepsilon}$ strictly beats every isosceles triangle and convex kite with the same $(m_+, m_-)$. Numerically at finite anisotropy, the separation already appears for $r \gtrsim 0.969$ (e.g., at $r \approx 0.99821$, a chamfered rhombus beats the optimal rhombus by $+1.25 \times 10^{-6}$ in $R$, while non-rhombus kites fall below the rhombus).

## Verification Summary

- Command: `python3 -I -B verify_certificate.py`
- Result: **12/12 exact checks + 6/6 adversarial negative controls PASSED** in ~35 ms (exit code `0`).
- Fail-closed guard: `python3 -I -B -O verify_certificate.py` exits with code `2`.
- Pure Python stdlib only (`fractions`, `sys`, `time`); exact integers, exact `Fraction`, and 128-bit outward-rounded dyadic rational intervals.
