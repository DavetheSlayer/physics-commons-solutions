# PC-91286 Results Summary

## Status
**Certified Partial Progress** on Physics Commons **PC-91286** (Issue #11453).

## Proved Theorems & Certified Bounds

| Quantity | Proposer Baseline (Zhang–Cui) | This Submission (Certified) | Improvement |
|---|---|---|---|
| Upper bound on $\mathcal{C}$ | $b_*^{-1} \in [33.71259722, 33.71259723]$ | $\mathcal{C} \le 32.28939$ (via $W_{20}$, $J_0 = 20, d = 97$) | Strict reduction by $> 1.423$ |
| Minimal 6-cell upper bound | — | $\mathcal{C} \le 33.61050$ (via $W_4 = 221222$, $J_0 = 4, d = 6$) | Strictly beats $b_*^{-1}$ with 6 cells |
| Prefix-memory constant $d$ ($\beta = 2$) | $d_* \in [0.0010969278, 0.0010969279]$ | $d(4/5, 2) \in [0.0396484650, 0.0396484651]$ | **$36.145\times$ larger** |
| Prefix-memory constant $d$ ($\beta = 4$) | — | $d(4/5, 4) \in [0.0792967224, 0.0792967225]$ | **$72.289\times$ larger** |
| Budget-dependent gap slope $d/(\Gamma \log \beta)$ | $d_* / (\Gamma \log 2)$ | $d(4/5, 2) / (\Gamma \log 2)$ | **$36.145\times$ larger** for all $C \ge 1$ |
| Hard floor of $\Psi$-averaging | — | $\inf_W J_0(W) / (-\log \bar{\Psi}(W)) \ge 2/\Gamma \in [16.98037403, 16.98037404]$ | Exact structural barrier |

### Summary of the 4 Unconditional Theorems
1. **Theorem 1 (Scaled-Block Double-Average Upper Bound):** For every finite word $W$ starting and ending in type $2$ with $J_0$ terminated jumps, $\mathcal{C} \le J_0 / (-\log \bar{\Psi}(W))$. Certifying $W_4 = 221222$, $W_{16}$, and $W_{20}$ improves the published upper bound from $33.712597\ldots$ to **$32.28939$**.
2. **Theorem 2 (Sharp Prefix-Memory Lower Bound):** Using the exact operator norm $\|D_+^{-1} \mathrm{diag}(1, 1 - \delta) D_+\|_{\mathrm{op}} \le 1 + \delta/4$ (replacing $1 + 2\delta$), exact parity-coupled first-row norm $\|e_1^T D_+\|_2 = \sqrt{5}/2$, and the Schur-optimal Gram bound with $r_j = 1 - \alpha \beta^{-j}$, we prove $e^{\Gamma J_N} G_N \ge d(\alpha, \beta) \sum_{\beta^j \le N} \beta^{-j} e^{\Gamma J_{\beta^j}}$, improving the proposer's constant $d_*$ and asymptotic budget-dependent gap by **$36.145\times$** at $\beta = 2, \alpha = 4/5$.
3. **Theorem 3 (Spherical-Function Optimality & $2/\Gamma$ Floor):** Among all bi-$SO(2)$-invariant spherical functions $\Psi_\alpha(P)$ on $SL(2, \mathbb{R})$ ($\alpha \in (0, 1)$), $\Psi_\alpha = \Psi_{1-\alpha}$ is uniquely minimized at $\alpha = 1/2$, satisfies $\Psi_{1/2}(P) = \sqrt{T}/\mathrm{AGM}(1, \sqrt{T}) \ge \sqrt{T}$, and enforces the hard floor $\inf_W J_0/(-\log \bar{\Psi}(W)) \ge 2/\Gamma \approx 16.980374$.
4. **Theorem 4 (Real-Axis $H^2$ Barrier & $J = 4$ Cancellation Law):** The explicit outer function $f_{N,\epsilon}(z) = (1 - (1 - 1/N)z)^{-(1+\epsilon)/2}$ satisfies every real-axis prefix lower bound while keeping $\|f_{N,\epsilon}\|_{H^2}^2 \le (1 + 1/\epsilon) N^\epsilon$, proving that purely real-axis $H^2$ Carleson methods cannot yield a $C$-independent gap $\mathcal{C} > 1/\Gamma$. Algebraically, $c = a + b$ ($a \ne b$) cancels the $z^{a+b}$ term in $A_4(z)$, explaining why $W_4 = 221222$ beats $\Lambda^4$.

## Verification
- Command: `python3 -I -B verify_certificate.py`
- Result: **246/246 exact checks PASSED; 6/6 adversarial negative controls PASSED** (exit code `0`, runtime ~2.4s CPU, zero floats, stdlib only).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` exits with code `2`.

## What Remains Open
The exact value of $\mathcal{C} \in [8.49018701\ldots, 32.28939]$ remains open. In particular, deciding whether $\mathcal{C} = 1/\Gamma$ or $\mathcal{C} > 1/\Gamma$ requires either (i) a non-spherical upper-bound construction that bypasses the $2/\Gamma$ floor of $\Psi$-averaging (Theorem 3), or (ii) a $C$-independent lower bound that exploits the discrete binary-jump structure of $A_J(z)$ beyond real-axis $H^2$ Carleson inequalities (Theorem 4).
