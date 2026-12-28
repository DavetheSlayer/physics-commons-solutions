# PC-91202 Executive Summary (RESULTS)

**Problem:** Is the cubic term in minimum Newton drag for a shallow convex body $-\frac{41\pi}{150}$? (Physics Commons PC-91202, Issue #10770)  
**Classification:** **Partial progress**

---

## Main Proved Theorems

| # | Result | Exact Statement | Status |
|---|---|---|---|
| **Thm 1** | **Exact Legendre Duality** | Bijection between smooth admissible periodic cells $w(x, t)$ ($1+w_{xx}>0$) and $L$-periodic dual potentials $V(y, t)$ with $V(y,0)=0$, $V_t \ge 0$, and $G(y, t) = \frac{1}{2}y^2 - V(y, t)$ jointly convex in $(y, t)$, transforming $\mathcal{J}[w] = \int_0^1 \langle 2w - w_t^2(1+w_{xx})\rangle\,dt$ into the pure quadratic functional $\mathcal{K}[V] = \int_0^1 \langle 2V + V_y^2 - V_t^2\rangle\,dt$. | **Proved unconditionally** |
| **Thm 2** | **Orthogonal Decomposition & Pointwise Slack** | $\mathcal{K}[V] = \frac{1}{3} - \int_0^1 (\bar{v} - (1-t))^2\,dt + \int_0^1 (\langle V_y^2\rangle - \sigma^2)\,dt$ and pointwise $V_y^2 \le 2(V - t V_t)$ (tight on Regions A & B of $G_{\mathrm{prop}}$; exact energy budget $\frac{1}{3} - \frac{32}{1875} + \frac{48}{125} - \frac{96}{625} = \frac{41}{75}$). | **Proved unconditionally** |
| **Thm 3** | **One-Sided Periodic Gagliardo-Nirenberg** | For all $L$-periodic $f \in C^2$ with $f'' \le 1$: (a) unconditionally $\langle f'^2\rangle \le \sqrt{15}\,\sqrt{\operatorname{Var}(f)}$ (6-line Bochner proof); (b) for even unimodal $f$, sharp $\langle f'^2\rangle \le \sqrt{5}\,\sqrt{\operatorname{Var}(f)}$ (attained by $f(y) = \frac{1}{2}y^2 - \frac{1}{6}l^2$). | **Proved unconditionally** |
| **Thm 4** | **New Universal Upper Bound** | $\frac{41}{75} \le \Gamma \le \frac{1206964}{1583631} < \frac{61}{80} = 0.7625 < \frac{8}{9}$, strictly improving the best known universal bound $\frac{8}{9}$ by $\frac{91}{720} \approx 0.1264$ ($36.9\%$ of the gap to $\frac{41}{75}$). Equivalently, $-\frac{61\pi}{160} \le c_3 \le -\frac{41\pi}{150}$. | **Proved unconditionally** |
| **Thm 5** | **Even-Unimodal Bound & Conditional Reduction** | Unconditionally for all even unimodal cells (including arbitrary rank-2 strictly convex dual regions): $\Gamma_{\mathrm{even\text{-}unimodal}} \le \frac{48863}{80000} = 0.6107875 < \frac{11}{18} < \frac{5}{8}$ ($81.3\%$ of the gap closed). Conditional on $\langle f f'^2\rangle \le 2\langle f^2\rangle$, this bound becomes universal. Conversely, an explicit continuous-time rational 1D witness scores $\frac{1478233}{2500000} > \frac{41}{75}$, certifying that 1D moment bounds alone cannot reach $\frac{41}{75}$. | **Proved unconditionally** |

---

## Exact Rational Enclosures

- **Universal saving coefficient $\Gamma$:** $\frac{41}{75} \le \Gamma \le \frac{1206964}{1583631} < \frac{61}{80}$ (vs. prior $\frac{41}{75} \le \Gamma \le \frac{8}{9}$).
- **Physical cubic Newton drag coefficient $c_3 = -\frac{\pi}{2}\Gamma$:** $-\frac{61\pi}{160} \le c_3 \le -\frac{41\pi}{150}$ (vs. prior $-\frac{4\pi}{9} \le c_3 \le -\frac{41\pi}{150}$).
- **Even unimodal cells $\Gamma_{\mathrm{even\text{-}unimodal}}$:** $\frac{41}{75} \le \Gamma_{\mathrm{even\text{-}unimodal}} \le \frac{48863}{80000} < \frac{11}{18}$.

---

## Open Obstructions

1. **Universal sharp constant $C = 5$:** Proving $\langle f f'^2\rangle \le 2\langle f^2\rangle$ for *all* (not necessarily even unimodal) zero-mean $L$-periodic $f$ with $f'' \le 1$ would immediately improve the unconditional universal bound from $\frac{61}{80}$ to $\frac{48863}{80000} < 0.6108$.
2. **Genuine 2D Monge-Ampere coupling:** Closing the remaining gap from $\approx 0.6068$ down to $\frac{41}{75} = 0.5466\ldots$ is provably impossible within the 1D $(\bar{v}, \sigma, z)$ moment relaxation (certificate `P14`) and requires using $\det(\nabla^2 G) = (1 - V_{yy})(-V_{tt}) - V_{yt}^2 \ge 0$ beyond its spatial average.

---

## Verification Status

- Verifier: `verify_certificate.py` (standalone pure Python 3 stdlib `int`/`fractions.Fraction`, zero floating-point operations).
- `python3 -I -B verify_certificate.py`: **34/34 passed** (**20/20** positive certificates + **14/14** adversarial negative controls rejected), exit code `0`.
- `python3 -I -B -O verify_certificate.py`: **fail-closed**, exit code `2`.
