# PC-90904 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer's needs-changes review on issue #11320 (Schuture, 2026-12-28).

### Point 1: Theorem 2(2) is off by a factor of 2. Verdict: fixed.

- **Check.** With $\chi_L(q) = \frac{1}{V}\int_0^\beta \langle M_q(\tau) M_{-q}\rangle d\tau$ and $M_Q = \frac{1}{2}\sum_{p,\sigma}\sigma c^\dagger_{p+Q,\sigma}c_{p,\sigma}$, Wick and nesting give $\langle M(\tau)M\rangle = \frac{1}{2}\sum_p e^{-2\tau\varepsilon}(1-f)^2$. With $x = e^{\beta\varepsilon}$, the time integral is $\frac{1-x^{-2}}{2\varepsilon}\frac{x^2}{(1+x)^2} = \frac{\tanh(\beta\varepsilon/2)}{2\varepsilon}$. Hence $\chi_L(Q;\beta,0) = \frac{1}{4V}\sum_p \tanh(\beta\varepsilon_p/2)/\varepsilon_p$, which tends to $\beta/8 = \beta\langle(S_0^3)^2\rangle_{\beta=0}$ as $\beta \to 0$. The old $\frac{1}{2V}$ gives $\beta/4$ and is wrong.
- **Changes.**
  - Theorem 2(2) statement and proof: $\chi_L$, $\chi_\infty = \frac{1}{4}\int\rho_3\tanh(\beta\varepsilon/2)/\varepsilon$, and the lower bound $\frac{1}{4}\cdot 2\cdot\frac{1}{250}\cdot\frac{3}{4}\ln(\beta/4) = \frac{3}{2000}\ln(\beta/4)$ (was $\frac{3}{1000}$).
  - Verifier: `P13` now certifies $\frac{3}{2000}$. `N09` uses the $\frac{1}{4V}$ normalization and still passes. New `P23` checks the time-integral identity, the Duhamel bound $\chi \le \beta S(Q)$ on $\Lambda_4$ at $\beta = 1/10, 1, 2, 5$, and $|\chi/\beta - 1/8| < 1/100$ at $\beta = 1/100$. New `N15` shows that the old $\frac{1}{2V}$ formula violates $\chi \le \beta S(Q)$ at $\beta = 1/10$.
  - `P18`/`P19` (Falk-Bruch obstruction) already used the correct Lindhard normalization $\frac{1}{2V}\sum_p (1 - f_p - f_{p+k})/(\varepsilon_p + \varepsilon_{p+k})$, which equals $\frac{1}{4V}\sum\tanh/\varepsilon$ at $k = 0$. Corollary 6.2(3) is unchanged.
- **Not changed.** The old constant $\frac{3}{1000}$ is not refuted (the true $\chi_\infty$ grows faster); the derivation simply supports only $\frac{3}{2000}$.

### Point 2: Corollary 6.2(2) and check P20 assume $-e_{\mathrm{kin}} \le 3/U$, which is false at large $U$. Verdict: weakened (claim withdrawn).

- **Check.** Agreed. $\langle H_U\rangle \ge -UV/4$ means that $-e_{\mathrm{kin}}$ is at least the energy gain per site, and a product of $2\times2\times2$-cube states already gains more than $3/U$.
- **New rigorous result (Proposition 6.3).**
  - Take any spin state $\phi$ on the cube with $e_H = \langle\sum \mathbf{S}_x\cdot\mathbf{S}_y\rangle$, set $n = 4(3 - e_H)$, and let $v = \phi - U^{-1}T\phi$. The Rayleigh quotient is exactly $-2U - (n/U)/(1+n/U^2)$, using $\langle T\rangle = \langle T^3\rangle = 0$, the $H_U$ eigenvalues $-2U$ and $-U$, and $\|T\phi\|^2 = n$ (Schrieffer-Wolff).
  - Tile $\Lambda_L$ by cubes. The Gibbs variational inequality, entropy $\le V\ln 4$ and $\langle H_U\rangle \ge -UV/4$ give $-e_{\mathrm{kin}}(\beta,U) \ge g(U) - \ln 4/\beta$ with $g(U) = n/(8U(1+n/U^2))$, for every even $L \ge 4$.
  - The explicit rational $\phi$ (ten steps of $12 - 4\sum\mathbf{S}\cdot\mathbf{S}$ on the symmetrized Neel state) has $e_H < -481/100$, so $Ug(U) > 3$ for all $U \ge 11$. The values are $Ug(U) \approx 3.11, 3.63, 3.86$ at $U = 11, 20, 50$, matching the maintainer's $\approx 3.8/U$.
- **Withdrawn.** The claim that Theorem 6 closes at $A = U/8$, that is, that the reduction is "consistent with strong-coupling Heisenberg scaling", is removed from proof.md, RESULTS.md and the issue body.
- **Remark 6.4 (non-rigorous).** The maintainer's second-order estimate $-e_{\mathrm{kin}} \gtrsim 12/U$ gives $\Gamma \ge I_3/(1-2d_*) \ge I_3 \approx 1.16 > 1$ at $A = U/8$. We state that Theorem 6 is not shown to close there and that we expect it does not. This is labelled perturbative: we have no certified lower bound on $I_3$, and our scratch midpoint-grid estimate $I_3 \approx 1.157$ is not part of the certificate.
- **Verifier.**
  - `P20` is rewritten to check only the $\beta_0$ formula of Theorem 6 for hypothetical inputs.
  - New `P24` checks Proposition 6.3 exactly in the 8-site Fock space at $U = 11, 20, 50$, including $n = 4(3 - e_H)$ and $\langle\phi|T^3|\phi\rangle = 0$.
  - New `N16` shows that the withdrawn hypothesis fails at $U = 20$, $\beta \ge 50$, and that the old $\Gamma \le 63/80$ estimate is not obtainable once $-e_{\mathrm{kin}} \ge g(20)$ is used.

### Other changes

- Verifier hygiene: removed the `time` import and the timing output (`check_output.txt` is now reproducible byte for byte); replaced `math.isqrt` with an exact integer Newton square root; counts are now 24/24 positive and 16/16 negative.
- Softened "five completely unconditional theorems" to "five unconditional theorems" and "every algebraic identity ... is machine-checked" to the finite-system checks actually performed.
