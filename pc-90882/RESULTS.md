# Results Summary — PC-90882 (Bretherton's Law for Monotone Bubbles)

**Problem:** Physics Commons `PC-90882` (issue `#7307`)  
**Repository:** https://github.com/DavetheSlayer/pc-90882-bretherton-bubbles  
**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Verification:** `ALL_CHECKS_PASSED` — **12 exact positive checks + 10/10 negative controls** in `0.7986s` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math`, `-O` exits `2`).

## Proved Theorems

| Theorem | Core Rigorous Result | Key Certified Constants / Inequalities |
| :--- | :--- | :--- |
| **Theorem 1** | Exact axisymmetric geometric first integral $-r\sin\theta = \int_0^s K r r'\,d\tau$, mandatory factor-of-2 curvature-drop average $\frac{2}{1-h_\infty} = 2K(\infty)$ for every monotone profile, universal total capillary force $-2\pi(1-h_\infty)$, exact free-boundary Stokes flux / slab momentum / viscous-dissipation identities, and direct PDE proof of static ($\mathrm{Ca}=0$) non-existence without Delaunay's classification. | $Q_{\mathrm{vol}} = -\pi(1 - R^2)$, Poiseuille dissipation $= 8\pi\mathrm{Ca} R^4$, static contradiction $0 = -\pi R < 0$ ($R = 1 - h_\infty$). |
| **Theorem 2** | Exact exponential series $H(x) = 1 + \sum_{n=1}^\infty c_n e^{nx}$ for $H''' = (H-1)/H^3$, elementary real-variable algebraic majorant proving absolute convergence on $(-\infty, \ln z_*)$, global strict monotonicity ($H > 1, H', H'', H''', Q' > 0$), uniqueness up to translation, and exact far-field asymptotic expansion. | $f_{\max} = f(3/2) = 4/27$, $c_2 = -3/7$, $c_3 = 30/91$, $W_* = 1/8$, $z_* = 295/4096 > 1/14$, $|c_n| \le \frac{1}{8} z_*^{-n}$. |
| **Theorem 3** | Certified pure-rational enclosures of $\kappa$, $2\kappa$, $Q_\infty = \kappa\beta$, and $\beta$ via degree-26 series at $e^{x_0}=1/32$, 296-step degree-6 interval Taylor integration ($L=70$), and exact perfect-square tail bounds. | $\kappa \in (\frac{643029}{10^6}, \frac{643052}{10^6})$, $2\kappa \in (\frac{1286058}{10^6}, \frac{1286104}{10^6})$, $Q_\infty \in (\frac{186438}{10^5}, \frac{186481}{10^5})$, $\beta \in (\frac{289927}{10^5}, \frac{290003}{10^5})$. |
| **Theorem 4** | Global-convexity domain and inflection obstruction for convex neck solutions $H_2(\cdot; M, a)$ (Beyond Item 2), exact two-sided jump and ratio bounds, and rigorous proof of the sub-unit ($0 < M \le 1/4$) negative-jump phenomenon $A_+ - A_- < 0$. | Convexity for $Ma \ge 9/4$ ($\lambda = 1/3$); necessary $(Ma)^{3/2} \ge \frac{\pi}{2\sqrt{2}}(1-M^{-1})$; $A_+ - A_- < 0$ for $0 < M \le 1/4$, $a > (4/M^3)^{2/3}$. |
| **Theorem 5** | Forward-invariant cone $\mathcal{K}_6 = \{Q \ge 4,\; Q/A \ge 6\}$ giving global existence of infinite convex-neck chains via Poincaré–Miranda, plus rigorous proof of the Beyond Item 2 asymptotic laws for $Q_N$ and $A_N$. | $\lim_{N\to\infty} Q_N / N^{2/3} = (3\pi/\sqrt{2})^{2/3}$; $\lim_{N\to\infty} A_N / N^{1/3} = c_\alpha \in (0, \infty)$ exists ($O(j^{-19/15})$ telescoping convergence). |

## Open Parts (Not Claimed)

- **Main Task (E-mono) & (L-mono)**, **Milestone 1**, **Milestone 2**, **Beyond Item 1**, and the PDE construction and uniqueness/small-$j$ parts of **Beyond Item 2** remain **OPEN**.
