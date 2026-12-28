# Results Summary - PC-91254 (Issue #11226)

## Verdict

**Partial progress** (unconditional, machine-checked). We advance beyond the proposers' baseline analysis by replacing their non-constructive asymptotic and compactness arguments with explicit global spectral bounds, an exact zero-remainder antisymmetric bound, a certified two-sided rational enclosure of the half-line boundary constant $B$, and **effective global root-trapping** showing that every zero of $\Delta(L) = \ell_e(L) - \ell_s(L)$ on $(0, \infty)$ lies in the explicit compact interval $(3/2,\; 1800)$.

## Proved Theorems and Certified Constants

1. **Theorem 1 (Exact Fourier symbol & explicit global spectral lower bounds):**
   - Exact closed form: $1 - P(\xi) = \frac{1}{8}\int_0^{2\pi} b(1 - (1 + b|\xi|)e^{-b|\xi|})\,d\phi$ ($b = 2\sin(\phi/2)$).
   - Elementary rational bound: $1 - P(\xi) \ge \frac{a\xi^2}{1 + \frac{4}{3}|\xi| + 2\xi^2} \ge \frac{a\xi^2}{(1 + \varepsilon) + c_\varepsilon\xi^2}$ ($c_\varepsilon = 2 + \frac{4}{9\varepsilon}$) for all $\xi \in \mathbb{R}$, $\varepsilon > 0$.
   - Explicit lower bound on every eigenvalue of $A = I - K$ on $L^2(0, L)$ for all $L > 0$, $k \ge 1$:
     $$\mu_k(L) \ge \frac{a\omega_k^2}{(1+\varepsilon) + c_\varepsilon\omega_k^2}, \qquad \omega_k \ge \frac{k\pi}{L + 2\sqrt{c_\varepsilon/(1+\varepsilon)}}.$$
     This replaces the proposers' non-constructive compactness proof of the spectral gap.

2. **Theorem 2 (Exact global antisymmetric bound):**
   - For all $L > 0$, $\|-G_l + G_r\|_{\mathcal{E}^*(0,L)}^2 < 2B$ and $L^2 E_L > \mathcal{E}(f) - 2B$ with zero remainder, proved via strict positivity of the odd-sector kernel $p(x-y) - p(L-x-y)$ on $(0, L/2)^2$.

3. **Theorem 3 (Certified two-sided enclosure of the half-line constant $B$):**
   - Using a 65-mode constant-tail Galerkin primal trial ($R = 32, h = 1/2$) and a disjoint-support cellwise + weighted-average tail dual residual bound:
     $$B \in [0.95735209,\; 0.99257524], \qquad 2(B_{\mathrm{hi}} - B_{\mathrm{lo}}) \in [0.07044627,\; 0.07044628].$$

4. **Theorem 4 (Closed-form ramp energy, non-asymptotic sine-ramp gap, and 12-digit limit $C_\infty$):**
   - Exact formula $\mathcal{E}(f) = \frac{4}{3}L - \operatorname{arsinh}(L/2) - \frac{36 L^4 + 400 L^2}{24(L^4 + 12 L^2 + L\sqrt{L^2+4}(L^2 + 10))}$ and $\mathcal{E}(f) \ge \frac{4}{3}L - \log L - \frac{3}{4} - \frac{13}{12 L^2}$ for $L \ge 1$.
   - Exact non-asymptotic lower bound $(\mathcal{E}(f) - \frac{2}{3}L) - \mathcal{E}(v) > a C_\infty - \frac{8\pi^2}{15 L}$ for all $L > 0$ (using $\int_0^\infty (\frac{1}{2} - s^2 g(s))\,ds = \frac{16}{15}$).
   - Certified 12-digit rational enclosure: $C_\infty \in [0.195553710003,\; 0.195553710004]$.

5. **Theorem 5 (Effective global root-trapping):**
   - **Long-tube exclusion:** $\Delta(L) > 0$ for all $L \ge 1800$ (certified Rayleigh margin $[0.00609130, 0.00609131] > 0$ at $L = 1800$, monotone decreasing error for $L \ge 1800$). Replaces the proposers' non-effective $L \to \infty$ limit with an explicit finite upper threshold.
   - **Short-tube exclusion:** $\Delta(L) < 0$ for all $0 < L \le 3/2$ (6x larger than the proposers' $1/4$; max row-sum upper bound $[0.98133076, 0.98133077] < 1$ across 8 rational subintervals).
   - **Compact root enclosure:** Every zero of $\Delta(L)$ on $(0, \infty)$ lies strictly in $(3/2,\; 1800)$.

## Verification Summary

- Verifier: `verify_certificate.py` (standalone pure Python, stdlib-only, 96-bit outward-rounded dyadic rational intervals, zero binary64 literals or operations, runtime ~0.8 s).
- `python3 -I -B verify_certificate.py`: exit `0`, **41/41** exact checks passed, **6/6** adversarial negative controls rejected.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit `2`.

## What Remains Open

The global crossing-count question is now reduced from $(0, \infty)$ to the explicit compact interval $(3/2,\; 1800)$, with the proposers' fixed-length certificates already establishing a sign change in $(86, 87)$. Completing the uniqueness proof requires certifying $\Delta(L) < 0$ on $(3/2, L_-]$, $\Delta(L) > 0$ on $[L_+, 1800)$ (e.g., via monotonicity bridging $\ell_e(L_2) < \ell_s(L_1)$ / $\ell_e(L_1) > \ell_s(L_2)$ using higher-order $P_1$ or spectral discretizations), and $\Delta'(L) > 0$ on a narrow bracket $[L_-, L_+] \subset (86, 87)$ around the crossing.
