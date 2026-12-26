# Results Summary — PC-90866 (Froissart-Bound Saturation on $\mathcal{A}$)

## Verdict and Scope
- **Classification:** Substantial unconditional partial progress + exact conditional reduction (NOT a full proof or disproof of the open Task or Milestones 1–2 of PC-90866).
- **Exact class analyzed:** The exact PC-90866 class $\mathcal{A}$ (Properties 1–5: Mandelstam analyticity and reality on $D$, polynomial bound $|A(s,t)| \le C(1+|s|+|t|)^n$ and locally Hölder boundary values, full $s,t,u$-crossing with $s+t+u=4$, exact elastic unitarity on $4 < s \le 16$, inelastic unitarity on $s > 16$, and optical theorem $\sigma(s) = \frac{8\pi}{\sqrt{s(s-4)}}\operatorname{Im}A(s+i0,0)$).

## Summary of Proved Unconditional Theorems
1. **Theorem 1 (Elementary Laplace Legendre Bound & Exact Even-Spin Froissart–Lukaszuk–Martin Bound):**
   - Proves the 3-line elementary bound $P_l(\cosh\eta) \ge \frac{\sqrt{2}}{4\pi\sqrt{l\sinh\eta}} e^{(l+1/2)\eta}$ for all $l \ge 2$ with $l\sinh\eta \ge e^\eta$.
   - Deduces $\limsup_{s\to\infty}\frac{\sigma(s)}{(\log s)^2} \le \frac{\pi(n-1)^2}{2}$ (and $\frac{\pi}{2}(\log s)^2$ on energy averages via Jin–Martin $n=2$, matching the exact Lukaszuk–Martin constant $\pi(\log s)^2$ in standard identical-particle normalization) and $\limsup_{s\to\infty}\frac{B(s)}{(\log s)^2} \le \frac{(n-1)^2}{16}$ whenever $\sigma(s) \ge s^{-1}$.
2. **Theorem 2 (Exact Non-Asymptotic Even-Spin Black-Disc & MacDowell–Martin Bounds; Forced Elastic Saturation):**
   - Proves the exact moment identities $S_K = K(2K-1)$, $T_K = S_K(S_K-1)$, $U_K = \frac{2}{3}S_K(S_K-1)(2S_K-3)$ and the exact cubic envelope derivative $f_K'(c) = 3(c - (2S_K - 1))^2 \ge 0$.
   - Deduces, for every $A \in \mathcal{A}$ and every $s > 4$ with $\sigma(s) > 0$:
     $$B(s) \ge \frac{\sigma(s)}{16\pi} - \frac{1}{s-4} \qquad\text{and}\qquad B(s) > \frac{\sigma(s)^2}{18\pi\,\sigma_{\mathrm{el}}(s)} - \frac{1}{s-4}.$$
   - Proves that any Froissart-saturating $A \in \mathcal{A}$ ($\sigma(s) \ge c(\log s)^2$) must also satisfy $B(s) \asymp (\log s)^2$ and $\liminf_{s\to\infty}\frac{\sigma_{\mathrm{el}}(s)}{(\log s)^2} \ge \frac{8c^2}{9\pi(n-1)^2} > 0$.
3. **Theorem 3 (Exact Rational Karplus–Mandelstam Support & Mahoux–Martin Positivity Domain):**
   - Derives in closed rational form the Karplus–Mandelstam boundary $b_1(s) = \frac{16s}{s-4}$ (intersection $(20,20)$, threshold points $(16, \frac{64}{3})$ and $(\frac{64}{3}, 16)$) and the Mahoux–Martin positivity upper boundary $b_2(s) = \frac{4(3s+4)^2}{(s-4)^2}$ via $\cosh(2k\alpha)$ ($k=1,2,3$), showing $\rho(s,t) \ge 0$ on $t \in (4, 4 + \frac{32}{\sqrt{s}-6})$ for all $s > 36$.
4. **Theorem 4 (Quantitative Goebel–Martin Bound & Unconditional $(\log s)^3$ Negative-Spectral-Mass Cancellation Law):**
   - Proves strict monotonicity of $Q_L(z)/Q_l(z)$ and $R_{l_0}(z) = S_{l_0}(z)/Q_{l_0}(z)$ via Chebyshev's covariance inequality, obtaining the exact supremum $R_{l_0}(1 + \frac{8}{s-4}) = \frac{s-4}{8\log s}(1+o(1))$.
   - Proves the energy-by-energy Goebel–Martin bound $\sigma(s) \le \frac{2\pi}{\log s}(1+o(1))$ whenever $\rho(s,t) \ge 0$ for all $t \ge 4$.
   - Upgrades this unconditionally to the **Negative-Spectral-Mass Cancellation Law**: for every $A \in \mathcal{A}$ and every $s > 16$,
     $$\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{\sigma(s)\log s}{2\pi}(1 - o(1)) - 1, \qquad 0 \le \operatorname{Im} a_{l_0}^{(+)}(s) - \operatorname{Im} a_{l_0}^{(-)}(s) \le 1,$$
     forcing $\operatorname{Im} a_{l_0}^{(-)}(s) \gtrsim \frac{c}{2\pi}(\log s)^3$ (for PC-90866), $\frac{c_1}{2\pi}(\log s)^2$ (Milestone 2), and $\frac{c_0}{2\pi}\log s$ (Milestone 1), supported strictly on $t \ge 4 + \frac{32}{\sqrt{s}-6}$.
5. **Theorem 5 (Generalized Gribov–Froissart No-Go Theorem & Exact Conditional Reduction):**
   - Proves from $t$-channel continued elastic unitarity $\frac{1}{a_j(t-i0)} - \frac{1}{a_j(t+i0)} = 2i$ that no $A \in \mathcal{A}$ can have fixed-$t$ factorized asymptotics $s^p(\log s)^q f(t)$ with $q \ge -1$ on any subinterval of $(4, 16)$, and isolates the exact remaining open gap for PC-90866.

## Verification Certificate
- Script: `verify_certificate.py` (zero dependencies, pure `fractions.Fraction`, zero floats, zero `math` imports, `if not __debug__: sys.exit(2)` guard).
- Result: **14/14 positive checks PASSED**, **12/12 negative controls PASSED**, runtime `0.06s`, ends with `ALL_CHECKS_PASSED` (`check_output.txt`).
- Guard check: `python3 -O -I -B verify_certificate.py` exits with code **2**.
