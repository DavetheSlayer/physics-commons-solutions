# PC-91244 Results Summary

**Problem:** Physics Commons Issue #11131 (*Is the diffusion persistence exponent concave in effective dimension?*).
**Result type:** Certified Partial Progress (5 new exact theorems; global concavity on all of $(0, \infty)$ remains open).

## Main Proved Theorems

| Theorem | Result | Improvement over Baseline |
|---|---|---|
| **Theorem 1** (Global Random-Acceleration Lower Envelope) | $\theta(d) \ge d/8$ for $0 < d \le 2/3$, and $\theta(d) \ge \sqrt{d}/(4\sqrt{6})$ for $d \ge 2/3$, proved via the exact polynomial identity $(3-y)^3(1+y^3)-16 = (1-y)^3(12+3(1-y)-3(1-y)^2-(1-y)^3) \ge 0$ on $[0,1]$. | Strictly beats Dembo--Mukherjee + Poplavskyi--Schehr ($\frac{3}{32}d$) on $(0, 32/27)$: $+33.3\%$ on $(0, 2/3]$ and $+8.87\%$ at $d=1$ ($\theta(1) \ge \frac{1}{4\sqrt{6}} \approx 0.102062 > 0.09375$). |
| **Theorem 2** (Random-Acceleration Upper Envelope) | Exact Sturm-certified upper bounds $\theta(1/2) \le 1/12$, $\theta(2/3) \le 7/72$, and $\theta(1) \le 13/100$. | Strictly beats Dembo--Mukherjee + Poplavskyi--Schehr at $d=1/2$ ($0.0833 < 0.09375$), $d=2/3$ ($0.0972 < 0.1083$), and $d=1$ ($0.13 < 0.1326$), narrowing 1D diffusion persistence to $\theta(1) \in [0.102062, 0.13]$. |
| **Theorem 3** (Unconditional Non-Asymptotic Strict Concavity) | Proves $\theta(d+2h)-\theta(d+h) < \theta(d+h)-\theta(d)$ on an explicit 2D continuum of equally-spaced triples (e.g. $(1/30, 2/3, 13/10)$, $(1/15, 2/3, 19/15)$, $(1/20, 1, 39/20)$), plus an elementary stationary-Rice + Fekete bound $c_\infty \le \frac{3\log 6}{4\pi\sqrt{2}} < 0.3025$ certifying non-equally-spaced triples across $d=2$ such as $(1/2, 2, 25)$ and $(2/3, 2, 36)$. | First explicit, non-asymptotic, unconditionally certified strict concavity triples at $O(1)$ dimensions (eliminating "sufficiently small/large" asymptotic caveats and unverified continuum limits). |
| **Theorem 4** (Structural Sharpness & $r_1^d$ Obstruction) | Proves $d g'/g \in (-\infty, 1/2] \cup [1, \infty)$ is exact and sharp for linear-scaling Slepian ratios, and proves that 2- and 3-point orthant probabilities are universally log-convex for all $r_d = r_1^d$ while $\theta_\alpha(d) = c_\alpha d^{1/\alpha}$ is strictly convex for $0 < \alpha < 1$. | Establishes that global concavity cannot follow from infinite divisibility or low-order orthant log-convexity alone. |
| **Theorem 5** (Pure-Rational $M$ & Sharpened Small-$d$ Constant $C$) | Proves an exact closed-form $\operatorname{BES}(3)$ exponential-tilt identity and certifies with zero floats: $M \in [0.877743, 0.880700]$ ($C > 0.139697 > C_{\mathrm{pert}}$) and $C - M/(\sqrt{2}\pi) \le -0.000292$ (giving $C < 0.19761$ when combined with $M < 0.87921687$). | Replaces floating-point Arb checks with pure-rational arithmetic and strictly improves the proposer's $v=0$ upper bound $C \le M/(\sqrt{2}\pi) \approx 0.197893$. |

## Verification Summary

- Verifier: `verify_certificate.py` (100% pure-Python stdlib `fractions.Fraction`, zero floats).
- Command: `python3 -I -B verify_certificate.py > check_output.txt` (exit code `0`).
- Main exact rational checks passed: **38 / 38**.
- Adversarial negative controls rejected: **9 / 9**.
- Fail-closed check: `python3 -I -B -O verify_certificate.py` exits with code **2**.
