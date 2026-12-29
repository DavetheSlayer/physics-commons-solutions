# PC-91249 Results Summary

**Problem:** Physics Commons PC-91249 (Issue #11184) — *Does the coating exponent of a soft plate rise strictly from one half to two thirds?*
**Status:** **Partial** (soft-end local log-convexity, including arbitrarily close triples, universal global soft-floor lower bound, and pure-Python certified continuous rigid-end strict log-convexity on $(0, 1/16]$; remaining question reducible to proving $g'' \ge 0$ on the compact intermediate interval $[1/16, \mu_\infty]$).

## Proved Theorems

1. **Theorem 1 (Universal Global Soft-Floor & Rigid-End Analytic Lower Bounds — Purely Analytic):**
   - For **every** $\mu > 0$, $G(\mu) > \frac{4}{27}\sqrt{\mu}$ (equivalently $B_\infty(\mu) > F = \frac{4}{27}$, so the dimensionless film thickness $Y = \sqrt{S B_\infty}$ strictly exceeds the soft-limit leading power law $\sqrt{F S}$ at every reduced speed $S > 0$).
   - For **every** $\mu > 0$, $G(\mu) > \frac{\sqrt{1 + \frac{64}{729}\mu^3} - 1}{2\mu}$; at $\mu = 0$, $G(0) > (\frac{\pi}{8\sqrt{2}})^{2/3} > \frac{21}{50}$.
   - Key ingredients: exact factorization $F - f(u) = \frac{(2u-1)^2(u+4)}{27(1+u)^3}$, closed-form evaluation $I_B = \int_0^\infty \frac{f(u)}{\sqrt{1+2u}}\,du = 1 - \frac{\pi}{4} > \frac{3}{14} > \frac{4}{27}$, and certified exact rational Riemann lower bound $I_A = \int_{1/2}^\infty \frac{27u}{4(1+u)^4 - 27u}\,du > 1.0830 > 1$.

2. **Theorem 2 (Complex-Sector Holomorphy & All-Order Soft-End Derivative Asymptotics — Purely Analytic):**
   - For every $\alpha \in (0, \pi/12)$, $B_\infty(\varepsilon) = \varepsilon G(\varepsilon^{-2})$ extends holomorphically to $S(\alpha, r_0) = \{0 < |\varepsilon| \le r_0,\ |\arg \varepsilon| \le \alpha\}$ and satisfies $B_\infty(\varepsilon) = \frac{4}{27} + b_* \varepsilon^2 + o(|\varepsilon|^2)$ uniformly there ($b_* = |a_1|/9^{1/3}$).
   - **Corollary 2.1 (Cauchy Derivatives):** For every integer $k \ge 1$,
     $$
     \frac{d^k}{d\mu^k} B_\infty(\mu) = (-1)^k k!\,\frac{b_*}{\mu^{k+1}} + o(\mu^{-k-1}) \quad (\mu \to +\infty),
     $$
     so $g'(t) = \frac{1}{2} - \frac{b_*}{F}e^{-t} + o(e^{-t})$ and $g''(t) = \frac{b_*}{F}e^{-t} + o(e^{-t})$ as $t \to +\infty$.
   - **Corollary 2.2 (Soft-End Strict Log-Convexity):** There exists $\mu_\infty < \infty$ such that $g''(t) > 0$ and $0 < g'(t) < 1/2$ for all $\mu = e^t \ge \mu_\infty$. For every $\mu \ge \mu_\infty$ and $r > 1$ with $\mu/r \ge \mu_\infty$, $G(\mu)^2 < G(\mu/r)G(r\mu)$. Moreover, there exists a finite $\mu_* \ge \mu_\infty$ such that the same inequality holds for every $\mu \ge \mu_*$ and every $r > 1$. The first statement follows from strict convexity on $[\log\mu_\infty,\infty)$; the second treats $\mu/r < \mu_\infty$ separately using $\beta(\mu)=G(\mu)/((4/27)\sqrt\mu)$. Both thresholds are existential. The proposers' earlier soft-end result held for each fixed ratio; this adds arbitrarily close triples and a threshold independent of the ratio.

3. **Theorem 3 (Pure-Python Certified Continuous Rigid-End Strict Log-Convexity & Pointwise Crossover Curvature):**
   - **Continuous strict log-convexity on $(0, 1/16]$:** $g''(t) > 0$ ($\Phi(\mu) \ge 0.003707 > 0$) and $0 < g'(t) \le 0.002511 < 1/2$ certified continuously across 6 contiguous interval boxes covering $[0, 1/16]$, upgrading the proposers' existential $m_0 > 0$ to an explicit $\mu_0 = 1/16$.
   - **Certified rigid-end Taylor data (pure Python stdlib, zero floats):**
     - $G(0) \in [0.643001, 0.643088]$
     - $G'(0) \in [0.024860, 0.025013] > 0$
     - $G''(0) \in [-0.005294, -0.004870] < 0$ (new certified strict concavity of $G$ at $\mu = 0$)
     - $\Phi(0) = G(0)G'(0) \in [0.015985, 0.016086] > 0$
   - **Certified pointwise crossover curvature:**
     - $\mu = 1/8$: $G(1/8) \in [0.646073, 0.646166]$, $G'(1/8) \in [0.024236, 0.024418]$, $G''(1/8) \in [-0.005119, -0.004234] < 0$, $g''(\log(1/8)) \in [0.004541, 0.004601] > 0$.
     - $\mu = 1/4$: $G(1/4) \in [0.648904, 0.649340]$, $G'(1/4) \in [0.022841, 0.024691]$, $g''(\log(1/4)) \in [0.007434, 0.009878] > 0$.
   - **Corollary 3.1:** To prove the global conjecture, it would suffice to prove $g''(\log\mu) \ge 0$ on the compact intermediate interval $[1/16, \mu_\infty]$.

## Verification Summary

- Command: `python3 verify_certificate.py`
- Outcome: **221/221 positive checks passed + 10/10 adversarial negative controls rejected** (pure Python stdlib, zero floats in verification logic).
- Fail-closed check: `python3 -O verify_certificate.py` exits with code **2**.
