# Results Summary — PC-90866 (Froissart-Bound Saturation on $\mathcal{A}$)

## Verdict and Scope
- **Classification:** Partial progress + a list of necessary conditions (NOT a full proof or disproof of the open Task or Milestones 1–2 of PC-90866). Several ingredients are known results; see "Known vs new" below.
- **Revision 2 (2026-12-28):** Theorem 3 and Theorem 4(2) restricted to the strips covered by elastic unitarity, Mandelstam prefactor corrected to $\frac{2}{\pi\sqrt{s(s-4)}}$, Theorem 1(2) corrected, known results credited, Theorem 5 conclusion limited. See `REVISIONS.md`.
- **Revision 3 (2026-12-28):** the closed rational boundary curves of Theorem 3 are credited to Martin–Roy (arXiv:1710.07140, Eqs. (15)–(16)) and no longer listed as new; Theorem 5 restricted to $p > -1$; the description of Kupsch's Lemma 1 (Sec. 6.2) corrected. See `REVISIONS.md`.
- **Exact class analyzed:** The exact PC-90866 class $\mathcal{A}$ (Properties 1–5: Mandelstam analyticity and reality on $D$, polynomial bound $|A(s,t)| \le C(1+|s|+|t|)^n$ and locally Hölder boundary values, full $s,t,u$-crossing with $s+t+u=4$, exact elastic unitarity on $4 < s \le 16$, inelastic unitarity on $s > 16$, and optical theorem $\sigma(s) = \frac{8\pi}{\sqrt{s(s-4)}}\operatorname{Im}A(s+i0,0)$).

## Known vs new
- Theorem 1(1): the Froissart bound is classical (Kupsch [arXiv:0801.4871], Sec. 3.1, Eq. (16)); new here is only the self-contained even-spin derivation with the explicit constant.
- Theorem 2: black-disc and MacDowell–Martin type bounds are classical; new is the exact finite-$s$ even-spin form and proof.
- Theorem 3: known, including the closed rational boundary curves. The support boundary is classical (Martin–Roy [arXiv:1710.07140], Eq. (13)); the positivity domain is Eqs. (15) and (16) of Martin–Roy (Mahoux–Martin domain), given there in exactly the form $\frac{16t}{t-4} \le s \le 4\left(\frac{3t+4}{t-4}\right)^2$ ($4 \le t \le 16$) and its mirror. New here are only the strip restrictions (Revision 2) and the exact rational certificates; the closed rational form via $\cosh(2k\alpha)$ is not new (withdrawn as new in Revision 3).
- Theorem 4(1): Kupsch's Eq. (18) (Sec. 3.2), due to Goebel and Martin, up to our explicit constant $2\pi/\log s$. Theorem 4(2)–(3) (no positivity assumption) are, to our knowledge, not stated in these sources.
- Theorem 5: given by Kupsch, Sec. 3.3 (Gribov's theorem, any $p \in \mathbb{R}$, $q \ge -1$; no contradiction for $q < -1$). We give a self-contained proof only, and only for $p > -1$ (Revision 3).

## Summary of Proved Theorems
1. **Theorem 1 (Elementary Laplace Legendre Bound & Exact Even-Spin Froissart–Lukaszuk–Martin Bound):**
   - Proves the 3-line elementary bound $P_l(\cosh\eta) \ge \frac{\sqrt{2}}{4\pi\sqrt{l\sinh\eta}} e^{(l+1/2)\eta}$ for all $l \ge 2$ with $l\sinh\eta \ge e^\eta$.
   - Deduces $\limsup_{s\to\infty}\frac{\sigma(s)}{(\log s)^2} \le \frac{\pi(n-1)^2}{2}$ (and $\frac{\pi}{2}(\log s)^2$ on energy averages via Jin–Martin $n=2$, matching the exact Lukaszuk–Martin constant $\pi(\log s)^2$ in standard identical-particle normalization) and $\limsup_{s\to\infty}\frac{B(s)}{(\log s)^2} \le \frac{n^2}{16}$ whenever $\sigma(s) \ge s^{-1}$, and $\le \frac{(n-1)^2}{16}$ whenever $\sigma(s) \ge s^{-\delta}$ eventually for every $\delta > 0$ (corrected in Revision 2).
2. **Theorem 2 (Exact Non-Asymptotic Even-Spin Black-Disc & MacDowell–Martin Bounds; Forced Elastic Saturation):**
   - Proves the exact moment identities $S_K = K(2K-1)$, $T_K = S_K(S_K-1)$, $U_K = \frac{2}{3}S_K(S_K-1)(2S_K-3)$ and the exact cubic envelope derivative $f_K'(c) = 3(c - (2S_K - 1))^2 \ge 0$.
   - Deduces, for every $A \in \mathcal{A}$ and every $s > 4$ with $\sigma(s) > 0$:
     $$B(s) \ge \frac{\sigma(s)}{16\pi} - \frac{1}{s-4} \qquad\text{and}\qquad B(s) > \frac{\sigma(s)^2}{18\pi\,\sigma_{\mathrm{el}}(s)} - \frac{1}{s-4}.$$
   - Proves that any Froissart-saturating $A \in \mathcal{A}$ ($\sigma(s) \ge c(\log s)^2$) must also satisfy $B(s) \asymp (\log s)^2$ and $\liminf_{s\to\infty}\frac{\sigma_{\mathrm{el}}(s)}{(\log s)^2} \ge \frac{8c^2}{9\pi(n-1)^2} > 0$.
3. **Theorem 3 (Exact Rational Karplus–Mandelstam Support & Mahoux–Martin Positivity Domain; restricted in Revision 2; known: Martin–Roy Eqs. (13), (15), (16)):**
   - Mandelstam equation with prefactor $\frac{2}{\pi\sqrt{s(s-4)}}$ on $4 < s \le 16$. Closed rational forms $b_1(s) = \frac{16s}{s-4}$ (threshold points $(16, \frac{64}{3})$, $(\frac{64}{3}, 16)$) and $b_2(s) = \frac{4(3s+4)^2}{(s-4)^2}$ via $\cosh(2k\alpha)$ ($k=1,2,3$). These curves are known in this form (Martin–Roy, arXiv:1710.07140, Eqs. (15) and (16)); we re-derive and certify them only.
   - $\rho = 0$ is proved only where $s \le 16$ or $t \le 16$ (below the corresponding branch); nothing is claimed at points such as $(17,17)$.
   - For $s > 36$: $\rho(s,t) \ge 0$ on $t \in (4, \min(t_*(s), 16))$ with $t_*(s) = 4 + \frac{32}{\sqrt{s}-6}$; this is $(4, t_*(s))$ only for $s \ge \frac{676}{9}$. This is Eq. (15) of Martin–Roy (arXiv:1710.07140).
4. **Theorem 4 (Quantitative Goebel–Martin Bound & $(\log s)^3$ Negative-Spectral-Mass Cancellation Law):**
   - Proves strict monotonicity of $Q_L(z)/Q_l(z)$ and $R_{l_0}(z) = S_{l_0}(z)/Q_{l_0}(z)$ via Chebyshev's covariance inequality, obtaining the exact supremum $R_{l_0}(1 + \frac{8}{s-4}) = \frac{s-4}{8\log s}(1+o(1))$.
   - Proves (known up to the constant: Kupsch Eq. (18)) the energy-by-energy Goebel–Martin bound $\sigma(s) \le \frac{2\pi}{\log s}(1+o(1))$ whenever $\rho(s,t) \ge 0$ for all $t \ge 4$.
   - Without a positivity assumption, the **Negative-Spectral-Mass Cancellation Law**: for every $A \in \mathcal{A}$ and every $s > 16$,
     $$\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{\sigma(s)\log s}{2\pi}(1 - o(1)) - 1, \qquad 0 \le \operatorname{Im} a_{l_0}^{(+)}(s) - \operatorname{Im} a_{l_0}^{(-)}(s) \le 1,$$
     forcing $\operatorname{Im} a_{l_0}^{(-)}(s) \gtrsim \frac{c}{2\pi}(\log s)^3$ (for PC-90866), $\frac{c_1}{2\pi}(\log s)^2$ (Milestone 2), and $\frac{c_0}{2\pi}\log s$ (Milestone 1), supported on $t \ge \min(t_*(s), 16)$ for $s > 36$ (on $t \ge t_*(s)$ only when $s \ge \frac{676}{9}$).
5. **Theorem 5 (Gribov–Froissart No-Go Theorem, known: Kupsch Sec. 3.3; and necessary conditions):**
   - Self-contained proof, from $t$-channel continued elastic unitarity $\frac{1}{a_j(t-i0)} - \frac{1}{a_j(t+i0)} = 2i$ that no $A \in \mathcal{A}$ can have fixed-$t$ factorized asymptotics $s^p(\log s)^q f(t)$ with $p > -1$ and $q \ge -1$ on any subinterval of $(4, 16)$. Restricted to $p > -1$ in Revision 3: the proof uses $C_p(t) > 0$, which fails for $p \le -1$ (negative for $-3/2 < p < -1$, zero at $p = -3/2$, undefined at negative integers).
   - Necessary conditions: Kupsch's Lemma 1 (Sec. 6.2) only prevents use of his Sec. 5.2 method; $\operatorname{Im} a_l(s) > 0$ holds for $l \ge \Lambda(s)$, $s > 20$, and positivity for $l < \Lambda(s)$ at higher energies is open (corrected in Revision 3). This excludes only these factorized forms; $q < -1$ gives no contradiction (Kupsch), and Froissart saturation by other asymptotic forms is not excluded.

## Verification Certificate
- Script: `verify_certificate.py` (zero dependencies, pure `fractions.Fraction`, zero floats, zero `math` imports, `if not __debug__: sys.exit(2)` guard).
- Result: **20/20 positive checks PASSED**, **17/17 negative controls PASSED**, ends with `ALL_CHECKS_PASSED` (`check_output.txt`, deterministic, no timing output). Revision 2 added P15–P18 and N13–N15; Revision 3 added P19–P20 and N16–N17.
- Guard check: `python3 -O -I -B verify_certificate.py` exits with code **2**.
