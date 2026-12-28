# PC-91190 Results Summary

**Problem:** Can two ideal dipole kicks orient a quantum rotor more strongly than the best classical pair? (Prove or disprove $Q = C$.)  
**Classification:** **Partial progress** (unconditional resolution of the one-kick problem, exact two-kick symmetry and revival-time laws, sharp uniform $t$-RMS ceiling, exact minimum spectral cutoff, unconditional infinite-dimensional small-impulse no-go bound, pure-rational classical and quantum witnesses, and Exact Conditional Reduction Theorem).

## Proved Theorems

| Theorem | Main Statement | Certified Rational Bounds / Identities |
|---|---|---|
| **Theorem 1** | Exact one-kick reduction $Q_1(A, t) = \cos(t/2)\, C_1(2A\sin(t/2))$, strict sub-classicality $|Q_1(A,t)| < C_1$ for all finite $(A,t)$, exact stationary $O(h^2)$ coefficient, and full two-kick boundary resolution | $\frac{749}{1000} < C_1 < \frac{3}{4}$; $\kappa_1(b_1^*) = -\frac{1}{8}C_1 < -\frac{93}{1000}$; $|F_Q| < \frac{3}{4}$ on $\{A=0\}\cup\{B=0\}\cup\{s=0\}\cup\{t=0\}$ |
| **Theorem 2** | Exact $2\pi$-periodicity in $s, t$; $\mathbb{Z}_2\times\mathbb{Z}_2$ symmetries; half-revival corner vanishing; $s=\pi$ anti-unitary parity $P(U_\pi K_A 1) = \overline{U_\pi K_A 1}$; sharp $t$-RMS ceiling | $F_Q(A,B,s,t) = 0$ on $(s,t) \in \{0,\pi\}^2$; $\sup_{\|\chi\|=1}\frac{1}{2\pi}\int_0^{2\pi} \langle U_t\chi, Z U_t\chi\rangle^2 dt = \frac{1}{6}$ (attained at $\frac{\phi_0+\phi_1}{\sqrt{2}}$); Markov $\mu(\{|F_Q|\ge\frac{9}{10}\})/(2\pi) \le \frac{50}{243}$ |
| **Theorem 3** | Exact minimum Legendre spectral cutoff ($J = 8$ vs $J = 9$) and unconditional infinite-dimensional small-impulse no-go theorem for all $s, t \ge 0$ | $\frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000} < C < \frac{9739}{10000} < x_{\max}(10)$; for all $|A|+|B| \le \frac{7}{2}$ and all $s,t\ge 0$, $|F_Q(A,B,s,t)| < \frac{9719}{10000} < C$ |
| **Theorem 4** | Self-contained pure-rational classical lower anchors (zero floats) | $C > \frac{9725}{10000}$ (enclosed in $[0.972578, 0.972748]$); $C_{\mathrm{diag}} > \frac{9717}{10000}$ (enclosed in $[0.971782, 0.971948]$) |
| **Theorem 5** | Certified pure-rational infinite-dimensional two-kick quantum witness (with exact Bessel, Taylor, and telescoping $L^2$-spill remainder $< 10^{-7}$) | $F_Q(1, 10, \frac{8}{5}, \frac{13}{100}) \in [0.95859318, 0.95859329] > \frac{9585}{10000}$ ($\|\psi_{\mathrm{approx}}\|^2 \in [0.99999999, 1.00000001]$) |
| **Theorem 6** | Exact Conditional Reduction Theorem | $Q = C \iff \sup_{\Omega_{\mathrm{red}}} |F_Q| \le C$ on $\Omega_{\mathrm{red}} = \{(A,B,s,t) \in (0,\infty)\times(\mathbb{R}\setminus\{0\})\times(0,\pi)\times(0,2\pi) : |A|+|B| > \frac{7}{2}\}$ |

## Exact Certified Hierarchy

$$
\frac{749}{1000} < C_1 < \frac{3}{4} < \frac{9585}{10000} < F_Q\!\left(1, 10, \frac{8}{5}, \frac{13}{100}\right) < \frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000} < \frac{9719}{10000} < \frac{9725}{10000} < C < \frac{9739}{10000} < x_{\max}(10).
$$

## Open Obstructions

A full proof of $Q = C$ requires a uniform, non-asymptotic, infinite-dimensional upper bound $|F_Q(A, B, s, t)| \le C$ on $\Omega_{\mathrm{red}}$, covering: (i) rigorous negative-sign certification of the $O(h^2)$ semiclassical correction near $(a^*, b^*, c^*)$ with an $O(h^4)$ remainder, (ii) uniform $L^\infty$-in-$t$ control across all large-$(A, B)$ non-semiclassical and fractional-revival timings, and (iii) compact intermediate-impulse enclosure for $\frac{7}{2} < |A| + |B| \le R_1$.

## Verification Status

- Command: `python3 -I -B verify_certificate.py`
- Result: **20/20 positive certificates + 14/14 adversarial negative controls = 34/34 PASSED** (zero floating-point arithmetic, pure Python 3 stdlib `int`/`Fraction`, runtime ~1.30s).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` exits with code `2`.
