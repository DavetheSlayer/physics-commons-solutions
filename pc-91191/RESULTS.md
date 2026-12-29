# PC-91191 Results Summary

- **Problem:** [PC-91191](https://github.com/OpenRSI-Foundation/physics-commons/issues/10719) (*Can temporal phase modulation improve optimal single-mode stimulated photon addition?*)
- **Classification:** **Partial progress**
- **Verification:** `43/43` checks passed (`25/25` positive certificates + `18/18` adversarial negative controls), pure-Python `int`/`fractions.Fraction` (zero floats), fail-closed under `python3 -I -B -O verify_certificate.py` (exit code `2`).

## Proved Theorems

1. **Exact Elimination of $w'$ and Barta Quartic Bound at $N = 2$ (Theorem 1):**
   In the proposers' $v = e^{-r} \in [0, 1]$ reduction with $Y = u + i w$, $u(v) = T v + \eta(v)$ ($\eta, w \in H_0^1(0,1)$), $\alpha^2 = T^2 + \gamma^2$, $\beta^2 = \|w'\|_2^2$, exact integration by parts eliminates $w'$ completely:
   $$\Phi[u + i w] = \Phi_{\mathrm{real}}[u] + T^2 \beta^2 + \mathcal B(T, \eta, w) + I_4(w),$$
   with $\mathcal B(T, \eta, w) = \int_0^1 \frac{w^2}{v}[-2 T^2(2-v) + 4 T(\eta - \eta') + 2\frac{\eta^2}{v}]\,dv$ and certified Barta bound $I_4(w) = \int_0^1 \frac{w^4}{v^2}\,dv \le \frac{1}{5}\beta^4$ via $\phi_0(v) = v(1-v)(1 - \frac{3}{2}v + \frac{6}{5}v^2 - \frac{2}{5}v^3)$. For $T = 0$, $J_2[Y] \le \frac{2}{5} < \frac{99657}{100000} < P_2^{\mathbb R}$.

2. **Parameter-Free 1D Picone Spectral Bound on $\mathcal B$ (Theorem 2):**
   Pointwise AM-GM plus the universal envelope $\frac{w(v)^2}{\beta^2 v} \le 1 - v$ yields $\mathcal B(T, \eta, w) \le \beta^2 Q_0(\eta)$. An elementary 2-line bound gives $Q_0(\eta) \le \frac{47}{30}\gamma^2$; an explicit degree-7 rational Picone polynomial certified by exact 1D Bernstein coefficients sharpens this to **$Q_0(\eta) \le \frac{32}{25}\gamma^2$** ($C = 1.28$, within $2.4\%$ of the exact 1D top eigenvalue $\approx 1.2498$).

3. **Sub-Regime Exclusions at $N = 2$ (Theorem 3):**
   Every complex output pulse with $\beta > 0$ satisfies $J_2[Y] < P_2^{\mathbb R}$ strictly whenever:
   - $T = 0$ ($J_2[Y] \le \frac{2}{5}$), OR
   - $\beta^2 \ge \frac{49}{100}$ (in particular every pulse with $\beta^2 \ge \frac{1}{2}$), OR
   - $\left(\frac{1}{2} P_2^{\mathrm{lb}} - \frac{1}{5}\right)\beta^2 > (1 - P_2^{\mathrm{lb}})\alpha^2 + \frac{7}{25}\gamma^2$ (e.g., $\gamma^2 \le \frac{1}{5}\alpha^2$ and $\beta^2 \ge \frac{1}{5}$), OR
   - $\gamma^2 \le \frac{1}{25}\alpha^2$ ($T \ge \frac{\sqrt{24}}{5}\alpha$), for **every** $\beta \in [0, 1]$ (via an exact 5-term expansion proving $\Phi_{\mathrm{real}}[u] \le \frac{13589}{28125}\alpha^4 < \frac{97}{200}\alpha^4 < \frac{1}{2} P_2^{\mathrm{lb}}\alpha^4$).

4. **Global Dominance Obstruction & Conditional Reduction at $N = 2$ (Theorem 4):**
   Explicitly refuted the naive pointwise dominance $\Phi[u + i w] \le \Phi_{\mathrm{real}}[u/\alpha]$ at $u(v) = \alpha v$ using $w_0(v) = v^2(1-v)^2(1-2v)$ (Control `N07`), showing that $P_2^{\mathbb C} = P_2^{\mathbb R}$ follows if $J_2[Y] \le P_2^{\mathbb R}$ holds on the single interior corner $0 < \beta^2 < \frac{49}{100}$, $\gamma^2 > \frac{1}{25}\alpha^2$, and $(\frac{1}{2} P_2^{\mathbb R} - \frac{1}{5})\beta^2 \le (1 - P_2^{\mathbb R})\alpha^2 + \frac{7}{25}\gamma^2$.

5. **One-Sided Takagi Phase Rigidity at $N = 2, 3$ and All-$N$ Decoupling (Theorem 5):**
   Proved $\sup_{f \in \mathbb C} |A_3(f, h)|^2 = \sup_{f \in \mathbb R} |A_3(f, h)|^2$ for every real target mode $h$ at $N = 3$, and $\sup_{h \in \mathbb C} |A_2(f, h)|^2 = \sup_{h \in \mathbb R} |A_2(f, h)|^2$ for every real input mode $f$ at $N = 2$, plus all-$N$ real-imaginary Hessian decoupling at every real pair. At real critical points, the two constant-phase directions lie in the imaginary Hessian kernel; that kernel equals their span if the imaginary Hessian is negative definite on their orthogonal complement in the imaginary tangent space. When $A_N(f_*, h_*) = 0$, the imaginary Hessian block is positive semidefinite of rank at most $1$, with an infinite-dimensional kernel (for example, $N = 2$, $P(v) = 3v - 4v^2$, $Q(v) = 1$).
