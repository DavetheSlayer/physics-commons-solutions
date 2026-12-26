# PC-90898 Executive Results Summary

**Problem:** Physics Commons PC-90898 ([Issue #7729](https://github.com/OpenRSI-Foundation/physics-commons/issues/7729)) — *Does the higher-dimensional facilitated exclusion process exhibit volume-exponential transience time throughout the intermediate density regime $(1/2, 1 - 2^{-d})$?* (Kim, Lee, and Seo 2026, [arXiv:2609.18885v1](https://arxiv.org/abs/2609.18885), Remark 2.6, eq. (2.7)).

**Verdict:** Rigorous **Partial progress** — 6 unconditional theorems + 1 Exact Conditional Reduction Theorem, backed by `18/18` exact rational/integer positive certificates and `12/12` adversarial negative controls in `verify_certificate.py` (pure Python 3 stdlib, zero floating-point arithmetic in pass/fail logic).

## Summary of Certified Theorems

| # | Theorem | Key Result | Certificates |
|---|---|---|---|
| **1** | **Full-$(1/2, 1-2^{-d})$ Transience Lower Bound** | **Closes the $[3/4, 1-2^{-d})$ gap in Kim–Lee–Seo (2026) Theorem 2.5 for all $d \ge 3$ (even $N$).** Via the full even sublattice $\mathbb{H}_d$ and a $2^{d-1}$-hypercube reverse-cascade, proves $\mathbb{P}_{\nu_\rho}^N(\tau_{\mathrm{tr}}^N \le c_{d,\rho} N/\log N) \le N^{-4} + 2N^{-3}$ for **every** $d \ge 2$ and **every** $\rho \in (1/2, 1-2^{-d})$, with $\gamma_{d,\rho} = \frac{1}{2}\min\{\rho - \frac{1}{2}, 1 - 2^{-d} - \rho\}$ and $c_{d,\rho} = \gamma_{d,\rho}^2 / ((384 e) d(d+2))$. | `P01`–`P04`, `P17`, `N01`–`N03` |
| **2** | **Persistent $2^d$-Cube Invariant & Odd-$N$ Obstruction** | Every occupied unit $2^d$-cube $Q(\mathbf{a})$ remains occupied forever under $\mathcal{L}_N$ (all $d \ge 1$, all $N \ge 3$); the empty-cube count $M_0(\eta_t^N)$ is a deterministic monotone non-increasing Lyapunov functional. For odd $N$, $\Lambda_N^{(d,\mathrm{odd})}$ is closed but contains $\{N-1,0\}^d$, making it strictly unreachable from $\mathcal{O}_{\{N-1,0\}^d}$ (probability $1 - (1-\rho)^{2^d}$). | `P04`–`P06`, `N04`–`N05` |
| **3** | **Exact Absorbing-State Characterization & Sharp $K_{\max}^{\mathrm{abs}}$** | $\eta \in \Sigma_N^{\mathrm{abs}}$ iff every 1D coordinate ring along all $d$ axes is either full or particle-independent. Sharp maximum absorbing particle number: $K_{\max}^{\mathrm{abs}}(N, d) = N^d - \lceil N/2 \rceil^d$ for all $d \ge 1, N \ge 3$. | `P07`–`P08`, `N06`–`N07` |
| **4** | **Volume-Exponential Absorbing-State Entropy Bound** | Exact 1D transfer-matrix identity $p_{\mathrm{abs}}^{(1)}(N, \rho) = \rho^N + \operatorname{Tr}(T_\rho^N)$, exact crossover at $\rho = 2/3$, and volume-exponential decay $\nu_\rho^N(\Sigma_N^{\mathrm{abs}}) \le (p_{\mathrm{abs}}^{(1)}(N,\rho))^{N^{d-1}} = e^{-c_{\mathrm{abs}}(\rho) N^d + o(N^d)}$ with $c_{\mathrm{abs}}(\rho) > 0$ for all $\rho \in (0, 1)$. | `P09`–`P10` |
| **5** | **Reversibility Dichotomy: $N=3$ vs. $N=4$ NESS** | At $N = 3$ (all $d \ge 1$), $\mathcal{L}_3$ is globally symmetric and $\tau_{\mathrm{tr}}^3 \equiv 0$. On $\mathbb{T}_4^2$ at $K = 14$ (unique active recurrent class of 120 states), the exact rational stationary measure is $\pi_{\mathrm{orb}} = (\frac{2}{13}, \frac{3}{13}, \frac{3}{13}, \frac{4}{13}, \frac{1}{13})$, with $\pi_{\max}/\pi_{\min} = 3$ and circulating probability current $J = \frac{4}{13}$ despite zero external driving. | `P11`, `P15`–`P16`, `N08`–`N09`, `N11` |
| **6** | **Complete $\mathbb{T}_4^2$ Decomposition & Exact $\mathbb{Q}$ Transience Times** | Complete Tarjan SCC decomposition of all $65{,}536$ states of $\mathbb{T}_4^2$ ($K = 1..15$) confirming the sharp transition at $K = 12$ ($\rho = 3/4$), and exact $\mathbb{Q}$ expected transience times for $K = 8..12$: $\mathbb{E}_{12} \approx 11.6813 > \mathbb{E}_8 \approx 10.7932 > \mathbb{E}_{10} \approx 9.9621 > \mathbb{E}_{11} \approx 4.0286 > \mathbb{E}_9 \approx 3.3068$. | `P12`–`P14`, `N10` |
| **7** | **Exact Conditional Reduction Theorem** | Proves that for even $N$, the Kim–Lee–Seo conjecture reduces to a **single-time marginal** bound $\mathbb{P}_{\nu_\rho}^N(\eta_{T_N}^N \notin \mathcal{D}_N(d)) \to 0$ at $T_N = e^{c N^d}$, isolating the ballistic light-cone barrier ($t < N/(96 d e)$) and the odd-$N$ $\{N-1,0\}^d$ obstruction as the exact remaining hurdles. | `P18`, `N12` |

## Verification Status

- Command: `python3 -I -B verify_certificate.py`
- Result: **18/18 positive certificates PASSED**, **12/12 adversarial negative controls PASSED** (exit code `0`, verbatim log in `check_output.txt`).
- Guard check: `python3 -I -B -O verify_certificate.py` exits with code `2` as required.
