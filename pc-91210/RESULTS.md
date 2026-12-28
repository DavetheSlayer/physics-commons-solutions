# PC-91210 Results Summary

**Status:** Partial progress (four new rigorous theorems, 100% pure-Python exact verification, zero floats).

## Proved Theorems

1. **Theorem 1 (Self-Contained Non-Binding Lower Bound):**
   For every $1 \le t \le s < \infty$ with $\mu_R(t, s) = \frac{2(t+s)}{t+s+2ts} \le \frac{13 - \sqrt{88}}{108} \approx 0.03351082$ (verified in exact rational arithmetic via $432\mu_R^2 - 104\mu_R + 3 \ge 0$, $\mu_R < 1/12$; in particular whenever $2ts \ge 59(t+s)$, including **all $t \ge 59$ and all $s \ge t$**), we prove $H(t, s) \ge T(t, s)$ on the entire internal form domain $H^1(\mathbb{R}^9)$, so $E(t, s) = T(t, s)$ (no bound state). The proof is completely self-contained and avoids Lieb-Simon monotonicity via $P_0 W P_0 = 0$, $g(u) \le \frac{3}{4u^2}$, and kinetic-energy splitting.

2. **Theorem 2 (Expanded Antidiagonal Binding Region $t + s \le 18/5$):**
   Using two charge-conjugation-symmetric ($\mathbb{Z}_2$) correlated Gaussian witnesses ($24$ rational SPD seeds each) and an exact convex quadratic $b$-interval criterion, we certify strict binding $E(t, s) < T(t, s)$ for **all $1 \le t \le s$ with $t + s \le \frac{18}{5} = 3.60$**. This breaks both the proposers' $t + s \le \frac{14}{5} = 2.80$ bound and the theoretical ceiling ($\approx 2.855$) of full $S_2 \times S_2 \times \mathbb{Z}_2$ symmetry, and rigorously proves $t_{\mathrm{diag}} \ge \frac{9}{5} = 1.80$.

3. **Theorem 3 (Unconditional Infinite-Strip Binding for $1 \le t \le 6/5$, All $s \ge t$):**
   We prove strict binding $E(t, s) < T(t, s)$ on the entire unbounded 2D strip $\{(t, s) : 1 \le t \le \frac{6}{5},\, t \le s < \infty\}$, resolving PC-91210 unconditionally there. The certificate combines:
   - a 16-Gaussian rational 3-body trimer witness at $t_0 = \frac{6}{5}$ certifying $E_3(\frac{6}{5}) < -\frac{63}{250} < -\frac{1}{4}$ and $M_2 < 92$;
   - an elementary product-state monopole-tail bound proving binding for all $s \in [32, \infty)$ at $t_0 = \frac{6}{5}$;
   - seven 24-Gaussian rational 4-body witnesses covering $s \in [\frac{12}{5}, 32]$ at $t_0 = \frac{6}{5}$ via exact convex quadratic $s$-intervals;
   - the One-Cut Theorem at fixed $t + s$ together with Theorem 2.

4. **Theorem 4 (Exact Feynman-Hellmann Kinetic Criterion, Global Transport Lemma, and Reduction):**
   Proves $\partial_s^\pm (E(t, s) - T(t, s)) = \frac{1}{2}(\langle p_4^2 \rangle - (t+s)^{-2})$ for bound states, the exact transport criterion $\langle p_4^2 \rangle \ge \frac{1}{(t+s_1)(t+s_2)} \implies E(t, s_1) < T(t, s_1)$, and reduces the open PC-91210 question to the residual window $\frac{6}{5} < t < 59$ with $t + s > \frac{18}{5}$ and $2ts < 59(t+s)$.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int`/`Fraction`/`math.isqrt`, zero floats, zero external dependencies, $2^{-128}$ outward-rounded integer intervals, $\pi$ certified via Machin's formula).
- Command: `python3 -I -B verify_certificate.py` -> **27 positive checks + 10 adversarial negative controls passed in 0.38s**.
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> exits with **exit code 2**.
- Independent 50-digit `mpmath` cross-check confirmed `D2` at $b = 18/5$ ($E_{\mathrm{opt}} = -0.38894982 < T(18/5) = -0.38888889$) and `T_120` ($E_3 = -0.25202921 < -0.252$, $M_2 = 91.2301 < 92$).
