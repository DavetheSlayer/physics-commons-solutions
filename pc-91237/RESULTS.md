# PC-91237 Results Summary (Certified Partial Progress)

## Problem
**PC-91237** (Issue #11024): *Can scintillation-minimizing telescope pupils have arbitrarily many unused annuli?*
For Borel probability measures $\mu$ on $D_L = \{x \in \mathbb{R}^2 : |x| \le L\}$, minimize $E(\mu) = \int_{\mathbb{R}^2} |\xi|^{-11/3}\sin^2(|\xi|^2)|\widehat{\mu}(\xi)|^2\,d\xi$. Let $S_L \subset [0, L]$ be the closed radial support of the unique rotationally invariant minimizer $\mu_L$, and let $N(L)$ count maximal open gaps $(a, b)$ of width $b - a \ge 1/2$ with $a, b \in S_L$ and $(a, b) \cap S_L = \varnothing$. Determine whether $\sup_{L > 0} N(L) = \infty$.

## Unconditional Proved Theorems (Zero-Float Certified)

1. **Theorem 1 (Exact Kummer Kernel, Global Lipschitz Constant, and RKHS/Duality Criteria):**
   - Exact closed-form Kummer ${}_1F_1$ representations of $K(d)$ and $\Delta K(d)$ for all $d > 0$, with $K(0) \in [4.83864256, 4.83864257]$.
   - Exact global Lipschitz constant $L_K = 3\pi\sqrt{3}\,2^{-7/3}\Gamma(2/3) \in [4.38616457, 4.38616458] < 439/100$, giving $|V_\mu(r_1) - V_\mu(r_2)| < \frac{439}{100}|r_1 - r_2|$ for every probability measure $\mu$ on $\mathbb{R}^2$.
   - Exact RKHS gap-exclusion bound $V_{\mu_L}(r) - E(\mu_L) \ge V_{\tilde{\mu}}(r) - E(\tilde{\mu}) - \sqrt{G(r,r)\,\delta}$ and Cauchy--Schwarz intervening-mass duality bound $\inf_{\operatorname{supp}(\nu) \subset F} E(\mu) \ge (\inf_F V_\sigma)^2 / E(\sigma)$.

2. **Theorem 2 (Explicit Certified Small-Pupil Rim-Only Regime):**
   - $\Delta K(d) \le -0.014303 < 0$ for all $d \in (0, 21/10]$, with the first zero of $\Delta K(d)$ bracketed in $[2.12, 2.13]$.
   - By the superharmonic minimum principle, for every $0 < L \le 21/20 = 1.05$, the unique minimizer is purely the outer rim $\mu_L = \sigma_L$, so $S_L = \{L\}$ and $N(L) = 0$.

3. **Theorem 3 (Explicit Certified Negative-Covariance Tail and Universal Gap-Width Bound):**
   - Via the Tricomi $U$-function connection formula, three-term recurrence, and rotated-Laplace integral representation with elementary $|(1 \pm i u)^{-\alpha-N}| \le 1$ Taylor remainder bound, $d^{7/3} K(d) \le -0.126224 < 0$ for all $d \ge 23$ (with exact leading algebraic constant $C_0 = \frac{50}{81} C_2 \in [2.16873526, 2.16873527]$).
   - Consequently, for every $L > 0$, every open gap $(a, b) \subset [0, L] \setminus S_L$ has width strictly less than $W_{\max} = 46$.

4. **Theorem 4 (Spectral Zero-Mode Energy Scaling and Kernel Sign-Change Profile):**
   - Every truncated radial zero-mode $\phi_{m, L}(x) = J_0(\sqrt{m\pi}|x|)\mathbf{1}_{|x|\le L}$ ($m \ge 1$) has $E(\phi_{m, L}) = O_m(1)$ uniformly in $L$ despite $\|\phi_{m,L}\|_{L^2}^2 = \Theta_m(L)$, explaining the excitation of interior oscillations of wavelength $\approx 2\sqrt{\pi}$.
   - Exact zero-float certification of the non-monotone kernel sign profile on $[0, 23]$: first zero in $[2.93, 2.94]$, strict negativity on $[3, 5.5]$ (90 Lipschitz cells), and certified second positive lobe $K(6.4) \in [0.087193, 0.087194] > 0$.

## Verification Summary
- Verifier: `verify_certificate.py` (pure Python stdlib, zero floating-point literals or references, 96-bit outward-rounded dyadic rational interval arithmetic).
- `python3 -I -B verify_certificate.py`: exit `0`, **141/141** exact checks passed, **6/6** adversarial negative controls passed, runtime `< 0.2s`.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit `2`.

## What Remains Open
- Whether $\sup_{L > 0} N(L) = \infty$ remains open. Numerical primal-dual interior-point experiments on radial grids up to $L = 45$ strongly suggest that $N(L)$ grows with $L$ (with 3 candidate gaps at $L = 13$, 5 at $L = 15$, and 6 at $L = 20$), driven by the spectral zero-modes of Theorem 4, but turning that into an unconditional continuum proof for arbitrarily many gaps (ruling out narrow-comb supports of spacing $< 1/2$ as $L \to \infty$) remains open.
