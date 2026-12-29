# Summary of Results for PC-91259 (Revision 2)

**Result type:** Partial progress (rigorous PDE theorems, exact harmonic-analysis bounds, explicit uniform constants, exact 2-mode dividing-streamline geometry, properties of an unproven boundary-layer model, and pure-rational verification).

## Proved Theorems and Exact Constants

1. **Theorem 1 (Exact Symmetrized Variational Principle & Universal High-Mode Truncation):**
   - Exact variational representation: $4\pi J(P, B) = \min \{\int_\Omega (|\nabla\theta|^2 + |q|^2)\,dV : \theta|_{r=1}=1,\; \nabla\cdot q = P u\cdot\nabla\theta\}$, uniquely attained at $\theta = (T+T^*)/2 \in [0, 1]$, $q = \nabla((T-T^*)/2)$.
   - Exact $L^2(\Omega)$ orthogonality: $\|u\|_{L^2(\Omega)}^2 = \sum_{n \ge 2\text{ even}} \frac{16\pi}{(2n-3)(2n+1)} \frac{B_n^2}{\lambda_n} \le \frac{16\pi}{5}$.
   - Universal $L^2$-Lipschitz bound: $|\sqrt{J(P, B)} - \sqrt{J(P, \tilde{B})}| \le \frac{P}{2\sqrt{\pi}} \|u - \tilde{u}\|_{L^2(\Omega)}$.
   - Universal mode-truncation bound: $|\sqrt{J(P, B)} - \sqrt{J(P, B_{\le N})}| \le \frac{2P}{\sqrt{(2N+1)(2N+5)}}$ for all even $N \ge 2$, $P > 0$, and admissible $B$. Hence all modes $n > N(P)$ with $N(P)/P^{3/4} \to \infty$ contribute uniformly $o(\sqrt{P})$ to $M(P)$.

2. **Theorem 2 ($\mathbb{R}^5$ Zonal Harmonic Sign-Preservation & Sharp All-Mode $L^1$ Wall-Slip Bound):**
   - $H_5(r, \mu) = -\psi / (r^2(r^2-1)(1-\mu^2))$ is exterior harmonic in $\mathbb{R}^5$ and odd in $\mu$, ruling out interior closed eddies for all non-trivial one-way slips ($F(\mu) \ge 0$ on $[0, 1]$).
   - Exact wall-slip Gram kernel positivity: $\mathcal{K}(\mu, \nu) = 6(1-\mu^2)(1-\nu^2) \int_0^1 s^2 P_{\mathbb{R}^5}^{\mathrm{odd}}(s^2; \mu, \nu)\,ds > 0$ on $(0, 1)^2$.
   - Sharp $L^1$ wall-slip bound: $\int_0^1 |\zeta(\mu)|\,d\mu \le K$ for **every** admissible $B$ (allowing arbitrary sign changes), with strict inequality whenever $\zeta$ changes sign on $(0, 1)$.

3. **Theorem 3 (Explicit Far-Field Bound & Explicit Uniform $\sqrt{P}$ Ceiling):**
   - Exact spherical Laplacian identity: $\Delta\psi_n = \frac{B_n}{\lambda_n}[(6(n-1)r^{-n} - 2n r^{-n-2}) w P_n' - 2\lambda_n(r^{-n}-r^{-n-2})\mu P_n]$.
   - Certified far-field majorants on $r \ge 2$: $|\psi_{\mathrm{hi}}| \le \frac{103}{100} r^{-2}$, $|\partial_\mu\psi_{\mathrm{hi}}| \le \frac{24}{5} r^{-2}$, $|\partial_r\psi_{\mathrm{hi}}| \le \frac{23}{10} r^{-3}$, $|\Delta\psi_{\mathrm{hi}}| \le 30 r^{-4}$.
   - Explicit far-field bound for all $P \ge 2$ and all admissible $B$: $J(P, B) \le \frac{57}{10} P^{1/3} + \frac{4}{3\sqrt{3}} P |B_2|$.
   - Explicit uniform ceiling: $\limsup_{P\to\infty} M(P)/\sqrt{P} \le 2\sqrt{910} < 60.34 < 61$ (with $\epsilon = P^{-1/8}$).

4. **Theorem 4 (Exact 2-Mode Dividing-Streamline Geometry & Properties of an Unproven Boundary-Layer Model):**
   - Exact closed-form rational formulas in $s = r_{\max} > 1$ for $A_{\mathrm{open}}/B_2$, $A_{\mathrm{eddy}}/B_2$, and $A_{\mathrm{div}}/B_2$ on both polar-eddy and equatorial-eddy branches.
   - For the unproven boundary-layer model functional $C_{\mathrm{var}}$, certified global interval bounds on $s \in [1, \infty)$: $\sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{pol}}(s) < 0.8945 < C_{2,4} < C_*$ and $\sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{eq}}(s) < 0.7020 < C_{2,4} < C_*$.
   - Limiting value of the unproven $\widehat{T}|_{\Gamma_{\mathrm{div}}} = 1$ boundary-layer model: as $s \to \infty$ ($B_2 \to 0^+$ on the polar-eddy branch), $A_{\mathrm{open}} + A_{\mathrm{div}} \to \frac{13\sqrt{5}}{28} > 1.038 > K$ and $C_{\mathrm{T1}} := \frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{open}} + A_{\mathrm{div}}} \to \frac{2}{\sqrt{\pi}}\sqrt{\frac{13\sqrt{5}}{28}} > 1.149 > C_*$.

   - Neither of the two preceding model calculations is derived from the exterior PDE. Neither gives a bound on $J(P, B)$. The earlier conclusion that any sharp all-mode upper bound must retain the closed-eddy thermal balance is withdrawn.

5. **Proposition 5 (Pure-Rational Exact Brackets):**
   - $0.91453891 < C_* < 0.91453892$ and $0.90277066 < C_{2,4} < 0.90277067$.

The adaptive cutoff construction underlying Theorem 3(4), and the existence of some uniform $\sqrt{P}$ ceiling, come from the baseline analysis of Xinglang Zhang and Zhiqing Cui. Theorem 3(3)-(4) add explicit constants.

## Verification Summary

- Standalone verifier: `verify_certificate.py` (Python stdlib only: `fractions`, `sys`; integer Newton iteration for square roots; no floating-point arithmetic or timing output).
- Normal run (`GOMAXPROCS=1 python3 verify_certificate.py`): exit code `0`, **186/186** exact checks passed (177 positive checks, including 8 new Revision 2 checks, and 9 negative controls, including 3 new ones).
- Optimized run (`python3 -O verify_certificate.py`): fails closed with exit code `2`.

See `REVISIONS.md` for the record of Revision 2.
