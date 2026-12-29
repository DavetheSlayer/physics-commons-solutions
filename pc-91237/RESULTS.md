# PC-91237 Results Summary (Certified Partial Progress)

## Problem
**PC-91237** (Issue #11024): *Can scintillation-minimizing telescope pupils have arbitrarily many unused annuli?*
For Borel probability measures $\mu$ on $D_L = \{x \in \mathbb{R}^2 : |x| \le L\}$, minimize $E(\mu) = \int_{\mathbb{R}^2} |\xi|^{-11/3}\sin^2(|\xi|^2)|\widehat{\mu}(\xi)|^2\,d\xi$. Let $S_L \subset [0, L]$ be the closed radial support of the unique rotationally invariant minimizer $\mu_L$, and let $N(L)$ count maximal open gaps $(a, b)$ of width $b - a \ge 1/2$ with $a, b \in S_L$ and $(a, b) \cap S_L = \varnothing$. Determine whether $\sup_{L > 0} N(L) = \infty$.

## Theorems (Zero-Float Certified)

1. **Theorem 1 (Kummer Kernel, Global Lipschitz Bound, and RKHS/Duality Criteria):**
   - Closed-form Kummer ${}_1F_1$ representation of $K(d)$, due to [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md) (section 4), and, by differentiation, of $\Delta K(d)$ for all $d > 0$, with $K(0) \in [4.83864256, 4.83864257]$.
   - Global Lipschitz upper bound $L_K = 3\pi\sqrt{3}\,2^{-5/3}\Gamma(2/3) \in [6.96260226, 6.96260227] < 697/100$, giving $|V_\mu(r_1) - V_\mu(r_2)| \le \frac{697}{100}|r_1 - r_2|$ for every probability measure $\mu$ on $\mathbb{R}^2$. This corrects the previous value, which used $2^{-7/3}$.
   - RKHS gap-exclusion bound, based on the norm-based criterion of [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 8: $V_{\mu_L}(r) - E(\mu_L) \ge V_{\tilde{\mu}}(r) - E(\tilde{\mu}) - \sqrt{G(r,r)\,\delta}$ and Cauchy--Schwarz intervening-mass duality bound $\inf_{\operatorname{supp}(\nu) \subset F} E(\mu) \ge (\inf_F V_\sigma)^2 / E(\sigma)$.

2. **Theorem 2 (Explicit Certified Small-Pupil Rim-Only Regime):**
   - $\Delta K(d) \le -0.014303 < 0$ for all $d \in (0, 21/10]$, and $\Delta K(d) < 0$ on $[2.10, 2.12]$; hence the first positive zero of $\Delta K(d)$ is in $[2.12, 2.13]$.
   - By the superharmonic minimum principle, as in [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 7, for every $0 < L \le 21/20 = 1.05$, the unique minimizer is purely the outer rim $\mu_L = \sigma_L$, so $S_L = \{L\}$ and $N(L) = 0$. This improves the proposers' explicit threshold $L \le 1/1000$.

3. **Theorem 3 (Explicit Certified Negative-Covariance Tail and Universal Gap-Width Bound):**
   - Via the Tricomi $U$-function connection formula, three-term recurrence, and rotated-Laplace integral representation with elementary $|(1 \pm i u)^{-\alpha-N}| \le 1$ Taylor remainder bound, $d^{7/3} K(d) \le -0.126224 < 0$ for all $d \ge 23$ (with exact leading algebraic constant $C_0 = \frac{50}{81} C_2 \in [2.16873526, 2.16873527]$).
   - Consequently, for every $L > 0$, every open gap $(a, b) \subset [0, L] \setminus S_L$ has width strictly less than $W_{\max} = 46$. The existence of some uniform bound on individual gap widths was already proved in [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 7.

4. **Theorem 4 (Spectral Zero-Mode Energy Scaling and Kernel Sign-Change Profile):**
   - Every truncated radial zero-mode $\phi_{m, L}(x) = J_0(\sqrt{m\pi}|x|)\mathbf{1}_{|x|\le L}$ ($m \ge 1$) has $E(\phi_{m, L}) = O_m(1)$ uniformly in $L$ despite $\|\phi_{m,L}\|_{L^2}^2 = \Theta_m(L)$, explaining the excitation of interior oscillations of wavelength $\approx 2\sqrt{\pi}$.
   - Exact zero-float certification of the non-monotone kernel sign profile on $[0, 23]$: $K(d)>0$ on $[0, 2.93]$ and first zero in $[2.93, 2.94]$, strict negativity on $[3, 5.5]$ (142 Lipschitz cells), and certified second positive lobe $K(6.4) \in [0.087193, 0.087194] > 0$.

## Verification Summary
- Verifier: `verify_certificate.py` (pure Python stdlib, zero floating-point literals or references, 96-bit outward-rounded dyadic rational interval arithmetic).
- `python3 -I -B verify_certificate.py`: exit `0`, **209/209** exact checks passed, **14/14** adversarial negative controls passed.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit `2`.

## Gap-Count Question
- The earlier accepted submission [#11758](https://github.com/OpenRSI-Foundation/physics-commons/issues/11758) (Y. Sultan Abylkairov), accepted with the status AI-checked, proves that $\sup_{L > 0} N(L) < \infty$. This package neither proves nor uses that result, and we have not independently reproduced its proof.
- Our preliminary numerical primal-dual interior-point experiments on radial grids up to $L = 45$ produced candidate gaps (3 at $L = 13$, 5 at $L = 15$, and 6 at $L = 20$). These are uncertified finite-range observations and do not establish that $N(L)$ is unbounded. The proposers note in Issue #11024 that numerical radial grids can also create false holes.
