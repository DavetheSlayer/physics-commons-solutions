# Research Log — PC-91202 (rmpr4-alpha 4.0.0-alpha.5)

**Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).  
**Target:** Prove or disprove $R(M) = \pi - \pi M + \frac{\pi}{2} M^2 - \frac{41\pi}{150} M^3 + o(M^3)$ as $M \downarrow 0$, reduced by Zhang-Cui [6] to $\Gamma = \sup_{L, w} \mathcal{J}[w] = \frac{41}{75}$ vs. $\Gamma > \frac{41}{75}$.

---

## Chronological Pivots, Dead Ends, and Hostile Audit Checks

1. **Primary source intake & reduction check.** Opened PC-91202 problem statement, Zhang-Cui's `README.md`, `proof.md`, `cell.py`, and all five cited arXiv papers (2511.01041v1, 1908.01042, 2511.09177v1, 2003.06682v2, 2009.12128v2). Verified the exact reduction to $\mathcal{J}[w] = \int_0^1 \langle 2w - w_t^2(1 + w_{xx}) \rangle\,dt$ with prior enclosure $\frac{41}{75} \le \Gamma \le \frac{8}{9}$.

2. **Key structural pivot — Exact Legendre Duality (Theorem 1).** Observed that the auxiliary change of variables $y = x + w_x$, $V = w + w_x^2/2$ used only for an $L^2$ moment estimate in [6, Section 6] is in fact an exact partial Legendre transform $G(y, t) = F^*(y, t) = \frac{1}{2} y^2 - V(y, t)$ that turns the entire nonlinear cubic measure-valued variational problem into maximizing the pure quadratic functional $\mathcal{K}[V] = \int_0^1 \langle 2V + V_y^2 - V_t^2 \rangle\,dt$ over $L$-periodic $V$ with $V(y,0)=0$, $V_t \ge 0$, and $G$ jointly convex in $(y, t)$. Symbolically verified $\mathcal{K}[V_\tau] = \frac{1}{3} + \tau^2 - \frac{5}{6}\tau^3$ and discovered the one-line dual form $G_{\mathrm{prop}}(y, t) = \psi_l(y + \sqrt{3}\, t) - (1 + 2\tau) t + \frac{1}{2}(t - \tau)_+^2$.

3. **Counterexample search in dual coordinates (Refuted dead end for disproof).** Tested three unconstrained dual-space optimizers:
   - Hinge-integral convex family $G(y, t) = \int_0^l (y - s + a(s) t + b(s) t^2)_+\,ds + q(t)$ ($b \ge 0$, $q'' \ge 0$): all starts converged back to $G_{\mathrm{prop}}$ ($\le 0.54664 < 41/75$).
   - Universal even Legendre-envelope L-BFGS-B ($N_x = 41, M = 20$ and $N_x = 81, M = 40$, exact analytical gradients): all runs from perturbed $G_{\mathrm{prop}}$ and random periods $l \in [0.5, 5.0]$ stayed below $41/75$ (best $0.54658$).
   - Asymmetric (non-even) periodic Legendre-envelope perturbations on 1-period and 2-period domains: 180 random perturbations produced zero gain over $G_{\mathrm{prop}}$.

4. **Analytical upper-bound pivot — Orthogonal decomposition & one-sided Gagliardo-Nirenberg.**
   - Proved $\mathcal{K}[V] = \frac{1}{3} - \int_0^1 (\bar{v} - (1-t))^2\,dt + \int_0^1 (\langle V_y^2\rangle - \sigma^2)\,dt$ and pointwise $V_y^2 \le 2(V - t V_t)$.
   - **Refuted dead end 1:** Tested whether $\langle u^2 \rangle \ge \frac{6}{5} \langle u \rangle^2$ for $u \ge 0, \min u = 0, u'' \ge -1$ could yield a 2-line proof of $\langle f'^2 \rangle^2 \le 5 \operatorname{Var}(f)$; numerical witness audit refuted $\langle u^2 \rangle \ge \frac{6}{5} \langle u \rangle^2$ (counterexample down to $1.043$).
   - **Refuted dead end 2:** Tested whether the symmetrized 3-point kernel of $2\langle f^2 \rangle - \langle f f'^2 \rangle$ is pointwise nonnegative; numerical check found negative values ($-0.00205$ at $(0.325, 0.65)$).
   - **Refuted dead end 3:** Tested whether the $3\times 3$ unweighted + $2\times 2$ weighted moment SDP on $(1, w, g^2)$ alone certifies $C = 5$; refuted because $W_1$ shift invariance is not captured by those two Gram matrices alone.
   - **Successful unconditional proof ($C = 15$):** Proved $\langle f'^2 \rangle \le \sqrt{15}\, \sqrt{\operatorname{Var}(f)}$ for all $L$-periodic $f \in C^2$ with $f'' \le 1$ in six elementary lines via Taylor finite differences and Bochner positivity on $[0, 2M]^2$.
   - **Successful sharp even-unimodal proof ($C = 5$):** Proved $\langle f'^2 \rangle \le \sqrt{5}\, \sqrt{\operatorname{Var}(f)}$ for all even unimodal $L$-periodic $f$ with $f'' \le 1$ via Chebyshev comonotonicity on $(h, 2h - h'^2)$ combined with $\langle (f - c)^2(1 - f'') \rangle \ge 0$.

5. **Dual multiplier optimization & 1D obstruction audit.**
   - Combined $\langle V_y^2\rangle \le 2\int_0^t \bar{v} - 2t\bar{v}$ and $\langle V_y^2\rangle \le \sqrt{C}\int_0^t \sigma$ via step multipliers $\lambda(t) \in [0, 1]$ and exact rational integration:
     * Unconditional ($C = 15$): $\Gamma \le \frac{61}{80} = 0.7625$ (at $t_1 = 3/5, \beta = 1/2$) and $\Gamma \le \frac{1206964}{1583631} \approx 0.76215$ (at $t_1 = 4/7, \beta = 5/9$), strictly improving $\frac{8}{9}$ by $\frac{91}{720}$.
     * Even unimodal / conditional ($C = 5$): $\Gamma_{\mathrm{even\text{-}unimodal}} \le \frac{11}{18}$ and $\le \frac{48863}{80000} = 0.6107875$.
   - Certified via an explicit 20-step continuous-time feasible rational 1D witness scoring $\frac{1478233}{2500000} > \frac{41}{75}$ that 1D moment bounds alone cannot close the gap to $\frac{41}{75}$ without using 2D Monge-Ampere coupling $\det(\nabla^2 G) \ge 0$.

6. **Hostile verification.** Built standalone pure-rational `verify_certificate.py` (20 positive + 14 adversarial negative controls, zero floats, fail-closed on `-O`). Verified `34/34` pass under `python3 -I -B` and exit code `2` under `python3 -I -B -O`. Cleaned all scratch files and confirmed hygiene (exact 6 files, zero tabs, zero guillemets).
