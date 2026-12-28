# Results Summary — PC-91284 (Issue #11430)

## Verdict: Certified Partial Progress

We establish four unconditional theorems that strictly sharpen the universal Barlow deficit lower bound, expand the proved deficit plateau by nearly an order of magnitude, cut the asymptotic bulk reversal upper bound's cubic constant by nearly $5\times$, and localize all stacking reversals globally across the entire crystal.

## Summary of Proved Improvements

| Quantity | Prior Best Known (Zhang-Cui, Issue #11430) | New Proved Result (This Submission) | Improvement |
|---|---|---|---|
| Universal Barlow deficit bound $D - 6\sqrt[3]{2}\,n^{2/3}$ | $\ge -\dfrac{107}{48} - o(1) \approx -2.2292$ | $\ge -\dfrac{3}{2} - o(1) = -1.5000$ | $+\dfrac{35}{48} \approx +0.7292$ |
| Slack budget at exact size $n_r$ | $\dfrac{11}{12} + o(1) \approx 0.9167$ | $\dfrac{3}{16} + o(1) = 0.1875$ | $4.89\times$ smaller |
| Deficit plateau width ($\min D = d_r$ on $[n_r - \delta r, n_r]$) | $0 \le \delta < \dfrac{1}{24} \approx 0.0417$ | $0 \le \delta < \dfrac{13}{32} = 0.40625$ | $\dfrac{39}{4} = 9.75\times$ wider |
| Asymptotic upper bound on $F(n_r) / r^{1/3}$ | $11^{1/3} + o(1) \approx 2.2240$ | $\left(\dfrac{9}{4}\right)^{1/3} + o(1) \approx 1.3104$ | Cubic constant $11 \to \dfrac{9}{4}$ ($4.89\times$) |
| Window bound on $M_r(\delta) / r^{1/3}$ | $(6\delta)^{1/3}$ to $(11 + 24\delta)^{1/3}$ ($\delta < 1/24$) | $(6\delta)^{1/3}$ to $\left(\dfrac{9}{4} + 24\delta\right)^{1/3}$ ($\delta < 13/32$) | Valid on $9.75\times$ wider window |
| Reversal localization | Internal reversals within $O(\sqrt{r})$ of median | **All** reversals (bulk + outer) within $O(\sqrt{r})$ of median $s=0$ or top/bottom surface $|s|=3/2$ | Global exclusion on $[\varepsilon, 3/2 - \varepsilon]$ |

## Key New Mathematical Ingredients

1. **Exact Triangular-Lattice Euler Identity (Theorem 1):** For every finite subset $S \subset L$ (arbitrary holes and disconnected components), $N_1^{\downarrow} - N_2^{\uparrow} = N_1^{\uparrow} - N_2^{\downarrow} = 3\chi(S)$. Coupling this with $A(-u) = B(u)$ and the sign-consistency of $b(s)$ yields the unconditional midpoint planar bound $W_i \ge 2 h(z_i)\sqrt{m_i - 1/4} + (b(v) - b(u))/2$ for every non-reversal layer in a single affine branch with $0 \notin (u, v)$, regardless of $\chi(S)$.
2. **Exact Outer-Branch Reversal Identity (Theorem 2):** At any reversal layer in $[1/2, 3/2]$ (or $[-3/2, -1/2]$), the averaged weights match $c(A(s_*), B(s_*))$ with $c = (7/2 - |z_i|)/3$, $s_* = -\ell/(4c) \in [-3/8, 0]$, exact signed-term matching $c b(s_*) = (b(v) - b(u))/2$, and exact nonnegative excess $c^2 a(s_*) - a(z_i) = \frac{1}{4}(3/2 - |z_i| - \ell/2)(3/2 - |z_i| + \ell/2) \ge 0$.
3. **Exact Piecewise-Quadratic Midpoint Quadrature (Theorem 3):** Because $a'' \equiv -2$ on $[-1/2, 1/2]$ and $a'' \equiv +1$ on $[-3/2, -1/2] \cup [1/2, 3/2]$, the midpoint quadrature errors are exact ($-\ell^2/12$ and $+\ell^2/24$), yielding $\frac{1}{6} + \frac{7}{12} + \frac{3}{4} = \frac{3}{2}$ without any integral approximation.
4. **Generalized Asymmetric Box-Slice Formula & Explicit Certificates (Theorem 4):** Exact closed forms for $|B_s|$, $P = M+3$, and $Q = (M+3)/2$ for arbitrary boxes $[0, M_1] \times [0, M_2] \times [0, M_3]$, plus verified integer-coordinate certificates for $T_r$, $T_r^{\mathrm{twin}}$ ($r=2,4,6$) and $K=2$ 3-reversal clusters at $n_r - 4$ ($r=4,6$).

## Exact Verification Receipt

- Script: `verify_certificate.py` (pure Python stdlib, zero floating-point literals or references, 128-bit outward-rounded dyadic rational intervals via `math.isqrt` and `fractions.Fraction`).
- `python3 -I -B verify_certificate.py`: exit code `0`, **780 exact checks PASSED** and **8/8 adversarial negative controls PASSED**.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit code `2`.

## What Remains Open

The exact question of whether $F(n_r) = 1$ for all sufficiently large even $r$ remains open. Our analysis clarifies the precise obstruction: any purely layerwise continuum/quadrature bound leaves an $O(1/r)$ reversal cost for $O(1)$ reversals at distance $O(1/r)$ from the mass median $s = 0$, whereas the remaining $\frac{3}{16}$ slack at $n_r$ sits at the two $\{111\}/\{100\}$ transition kinks $s = \pm 1/2$ (and $T_r$ itself already accounts for the full $\frac{3}{16}$ through kink alignment, non-uniform $q_i$, and planar slack). Resolving $F(n_r) = 1$ will require discrete geometric rigidity forcing every maximizer at $n_r$ into the fixed-cap box-slice family (or an explicit non-box-slice construction achieving $(n_r, d_r)$ with $\ge 2$ internal reversals).
