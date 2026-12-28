# PC-91256 Results Summary

## Status: Substantial Certified Partial Progress

We do **not** resolve the full global equality $\inf_{\mathcal{C}} \Lambda = \inf_{\text{linear}} \Lambda$. We prove five self-contained theorems that sharpen the universal causal compactness bound to within $0.00038$ of the linear maximum, lift the universal causal tidal floor by nearly $4\times$ (from $0.15649$ to $0.594$), localize any hypothetical counterexample to an ultra-narrow high-field window, globally eliminate all $c_s^2 \le 1/2$ equations of state, and derive the exact 4D autonomous Pontryagin adjoint sensitivity formula.

## Summary of Proved Bounds and Theorems

| Result | Exact Certified Statement | Comparison to Prior Benchmark |
|---|---|---|
| **Theorem 1** (3D Causality–Compactness Bound) | $a(r) < \frac{13401}{10000} = 1.3401$, $\;u(r) < \frac{13401}{36802} \approx 0.36413782$ for all stars in $\mathcal{C}$ | Improves proposer's Lemma 1 ($a < 9/5 = 1.8$, $u < 9/23 \approx 0.391304$), closing $> 98.6\%$ of the gap to $C_{\max}^{\text{lin}} \approx 0.363760$ |
| **Theorem 2** (Universal Causal Tidal Floor) | $\Lambda > \frac{297}{500} = 0.594$ for every star in $\mathcal{C}$, hence $\inf_{\mathcal{C}} \Lambda \ge 0.594$ | $> 3.79\times$ the proposer's Theorem 1 floor ($\frac{243340}{1554957} \approx 0.156493$); narrows bracket from $(0.15649, 1.11336)$ to $(0.594, 1.11336)$ |
| **Theorem 3** (Counterexample Localization) | $a \le \frac{109}{100} \implies \Lambda > \frac{57}{50} = 1.14 > 1.11336$; $a \le 1 \implies \Lambda > \frac{3}{2}$; $a \le \frac{1}{2} \implies \Lambda > 18$ | Any hypothetical counterexample beating $\inf_{\text{linear}} \Lambda$ must reach $a_{\max} \in (1.09, 1.3401)$ |
| **Theorem 4** ($c_s^2 \le 1/2$ Elimination) | Every star in $\mathcal{C}$ with $d\rho/dp \ge 2$ (arbitrary jumps, no stability cut) satisfies $a < 1$, $u < \frac{1}{3}$, $\Lambda > \frac{3}{2} > 1.11336$ | Eliminates all EOSs with $c_s^2 \le 1/2$ globally; any counterexample must contain a $c_s^2 > 1/2$ region |
| **Theorem 5** (4D Adjoint Identity) | $\delta\Lambda = \int_{-\infty}^{t_R} \lambda_b(t)\,\sigma(t)\,a(t)(1 + b(t))\,dt + \sum_j \lambda_b(t_j)\,\Delta b_j$ | Exact first-variation formula in the 4D autonomous $(a, b, X, Y)$ system |

## Verification Summary

- **Verifier:** `verify_certificate.py` (standalone Python 3 stdlib only: `fractions.Fraction`, `int`, `math.comb`; zero floats in verification logic).
- **Result:** `python3 -I -B verify_certificate.py` exits with code `0`, passing **11 main exact rational checks + 6/6 adversarial negative controls** in **3.042 s** (captured verbatim in `check_output.txt`).
- **Fail-closed check:** `python3 -I -B -O verify_certificate.py` exits with code `2`.
