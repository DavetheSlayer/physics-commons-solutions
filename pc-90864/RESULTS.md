# PC-90864 Results Summary

**Problem:** [PC-90864 · Does a clean superfluid–insulator transition have a finite resistance?](https://github.com/OpenRSI-Foundation/physics-commons/issues/7209) (`#7209`)
**Claim:** Partial result (Theorems 1–5 proved in full in `proof.md`)

## Proved Theorems

1. **Theorem 1 (Spectral Representation, Kubo–Mori Decomposition, Exact Second Moment $M_2 \le 4U$, & Universal Envelopes):**
   - Exact Stieltjes representation $\sigma_{L,\eta}(T) = \frac{\Upsilon_L(T) + D_L(T)}{\eta} + \int_{(0,\infty)} \frac{\eta}{\omega^2+\eta^2}\, d\mu_{L,T}(\omega) = \frac{\Upsilon_L(T)}{\eta} + \sigma^{\mathrm{auto}}_{L,\eta}(T)$ with exact f-sum rule $\lim_{\eta\to\infty}\eta\sigma_{L,\eta}(T) = k_{L,T} := L^{-2}\langle K \rangle_{L,T} \in (0, 1]$.
   - Exact second-moment commutator identity $M_2(L,U,T) = \int \omega^2\, d\mu_{L,T} = L^{-2}\langle [J, [H, J]] \rangle_{L,T} = \frac{U}{L^2}\sum_x \langle (\cos(\theta_x - \theta_{x-e_1}) - \cos(\theta_{x+e_1} - \theta_x))^2 \rangle_{L,T} \le 4U$.
   - Non-perturbative universal two-sided conductivity envelope $\frac{\eta k_{L,T}^2}{4U + \eta^2 k_{L,T}} \le \sigma_{L,\eta}(T) \le \frac{k_{L,T}}{\eta} \le \frac{1}{\eta}$ for all $L \ge 3, U > 0, T > 0, \eta > 0$, plus $T=0$ dimer bound $k_{L,0} \ge \frac{L-1}{L}\frac{U}{8U^2+4}$ and $T>0$ Ginibre 2-site bound $k_{L,T} > 0$ uniformly in $L$.

2. **Theorem 2 (Reflection Positivity, Infrared Bound, Superfluid Phase Existence, & Certified Lower Bounds on $U_c$ and Milestone 2's $U_c(N)$):**
   - Bond reflection positivity and Gaussian domination on even $\Lambda_L$ ($L \ge 4$), exact double commutator $c_p = U/2$, and ground-state Cauchy–Schwarz infrared bound $\langle \hat{c}_p \hat{c}_{-p} \rangle_{L,0} \le \frac{\sqrt{U}}{4\sqrt{2 - \cos p_1 - \cos p_2}}$.
   - Proves $m^2(U) \ge 1 - \frac{I_2}{2}\sqrt{U}$ and computer-certified rational bounds $I_2 \le \frac{9334}{10000} < \frac{94}{100}$, $U_c \ge \frac{4}{I_2^2} \ge 4.592 > \frac{9}{2}$.
   - Extends directly to Milestone 2's $O(N)$ rotor model: $U_c(N) \ge \frac{8}{N(N-1)I_2^2} > \frac{9}{N(N-1)} > 0$ for every $N \ge 2$.

3. **Theorem 3 (Lieb–Rivasseau Correlation Inequality, Uniform Exponential Decay, $U$-Monotonicity, & Sharp Upper Bound $U_c \le 8$):**
   - Trotter–Villain–Bessel ferromagnetic cosine representation proves $U$-monotonicity of $\langle \cos(\theta_x - \theta_y) \rangle_{L,T}$ and $m^2(U)$ via Ginibre's inequality.
   - Exact single-site susceptibility bound $\int_0^\beta G_{\text{1-site}}(\tau)\, d\tau \le \min(1/T, 4/(U Z_1(1/T)))$ combined with Lieb–Rivasseau's correlation inequality and degree-1 leaf integration yields uniform exponential decay $\sup_\tau \langle \cos(\theta_x(\tau) - \theta_y(0)) \rangle_{L,T} \le r(U, T)^{d_L(x,y)}$ with $r(U, T) = \min(2/T, 8/(U Z_1(1/T))) < 1$ for all $U > 8$ (all $T \ge 0$) and all $T > 2$ (all $U > 0$).
   - Proves $m^2(U) = 0$ for all $U > 8$, establishing the rigorous two-sided critical-point bracket $\frac{9}{2} < 4.592 \le 4/I_2^2 \le U_c \le 8$ (bracketing Monte Carlo $U_c \approx 5.735$ [1, Appendix A]).

4. **Theorem 4 (Discrete Symmetries, Absence of Mazur Obstruction, Closed-Form Milestone 1 Energy Current $J_E$, & Pollock–Ceperley Winding-Number Stiffness):**
   - Proves $\langle J(-i\lambda) O \rangle_{L,T} = 0$ for every $\mathcal{C}$-even ($H, T_{e_\mu}, J_E$) or $\mathcal{R}_1$-even ($Q$) operator.
   - Derives the exact closed-form Milestone 1 energy current $J_E = -\frac{U}{4}\sum_x \{n_x + n_{x+e_1}, \sin(\theta_{x+e_1} - \theta_x)\}$ and nonnegative Stieltjes representation of $\kappa_{L,\eta}(T)$.
   - Proves single-seam gauge equivalence and the Pollock–Ceperley winding-number stiffness identity $\Upsilon_L(T) = \frac{1}{\beta}\langle W_1^2 \rangle_{\mathrm{wl}} \ge 0$ and $Z_L(\varphi) \le Z_L(0)$.

5. **Theorem 5 (Non-Metallicity Criteria, Free-Energy Concavity, Virial Identity, & Ground-State Brackets):**
   - Proves superfluid ($\Upsilon_\infty^-(U,T) > 0$) and gapped-$T=0$ ($\Upsilon_L(0)\to 0, \Delta > 0$) non-metallicity criteria, concavity of $f_L(U, T)$ in $U$ with $\partial_U f_L = \frac{1}{2}\langle n_x^2 \rangle_{L,T}$, and exact $L$-uniform ground-state brackets $-2 \le e_0(L, U) \le -\frac{L-1}{L}\frac{U}{4U^2+2}$ and $\langle n_x^2 \rangle_{L,0} \le 4/U$.

## Verification

- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: `ALL_CHECKS_PASSED` (**67 exact positive checks + 10/10 negative controls** in `0.2030s`, pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math`).
- Optimized-mode guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.

## Open Caveats

- The main Task (proving or disproving that $U = U_c$ is *metallic*) and Milestones 1–2 remain open.
