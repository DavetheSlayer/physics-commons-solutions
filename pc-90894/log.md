# RMPR 4.0.0-alpha.5 Research Log -- PC-90894

**Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).  
**Target:** Physics Commons PC-90894 -- Bareket's conjecture for planar simply connected domains above $\beta_c$ and convex domains in all dimensions (Krejčiřík 2026, Open Problem 3).

## 1. Literature Verification & Contract Locking
- Opened and verified all primary sources directly: Krejčiřík (arXiv:2609.28602v1), Dai-Sun-Zhang (arXiv:2612.09325v1), Gavitone-Krejčiřík-Paoli (arXiv:2606.24341v1), Freitas-Krejčiřík (Adv. Math. 2015 / arXiv:1403.6666), Ferone-Nitsch-Trombetti (C. R. Math. 2016), Antunes-Freitas-Krejčiřík (Adv. Calc. Var. 2017 / arXiv:1605.08161), Bucur-Ferone-Nitsch-Trombetti (2019 / arXiv:1810.06108), and Bareket (SIAM J. Math. Anal. 1977).
- Rejected guessed arXiv IDs immediately upon opening them; confirmed every citation against Crossref and arXiv abstracts/HTML.

## 2. Pivots and Refuted Dead Ends
- **Dead end 1 (Monotonicity of $k \mapsto R_k^{(d)}(z)/\beta_{B,d}(k)$):** Tested numerically before attempting a proof; refuted in $d = 2$ at $k = 6, z = 0.01$ where the ratio decreases back toward $1$. Pivoted to direct analysis of the exact global Riccati derivative $Q_d(k, z)$.
- **Dead end 2 (Volume-preserving fixed trial function for $R_k^{(d)}(z)$ at large $z$):** The fixed radial profile $u(s) = \phi(s^{1/d})/\phi(1)$ gives an upper bound that grows like $z^{1 - 1/d}$ as $z \to \infty$, so it cannot prove $R_k^{(d)}(z) < \beta_{B,d}(k)$ globally. Pivoted in $d = 3$ to the exact elementary algebraic identity $Q_3(k, z) < 0 \iff P(u, t) > 0$, which proved $Q_3(k, z) < 0$ for all $z > 0$ and all $k \in (0, k_{\mathrm{dist}}(3)]$ with zero gaps.
- **Dead end 3 (Uniform bound $A(d, k) < (d-1)/2$ in $d = 2$):** Numerical and certified checks (`NEG-08`) showed $A(2, 2) \approx 0.657 > 1/2 = (d-1)/2$, refuting the naive extension of the $d \ge 3$ bound to $d = 2$. Pivoted to a two-regime ODE + continued-fraction proof establishing $A(2, k) < 4/3 < 3/2$ for all $k > 0$, closing Theorem 1 unconditionally in $d = 2$ as well.
- **Dead end 4 (Uniform bound $\psi_d(x) > d$ in $d = 2$):** Certified check (`NEG-12`) showed $\psi_2(1) < 2$. Pivoted to a monotone split on $[0, 9/5]$ certified over 18 rational subintervals (`POS-14`), proving $\psi_2(x) > 1.78 > \sqrt{\pi}$ and closing Theorem 3(1) in $d = 2$.
- **Dead end 5 (Naive interval evaluation of $g(u)$ on $[1/20, 1/4]$):** Dependency overestimation caused a false negative on $[0.05, 0.06]$. Replaced with exact Mean Value Theorem centered form using certified $g'(u)$ intervals (`POS-08`), passing all 20 subintervals cleanly.

## 3. Hostile Audit Checks
- Verified `verify_certificate.py` uses strictly `int` and `fractions.Fraction` (zero floating-point operations in any check).
- Verified fail-closed `-O` guard exits with status code 2.
- Verified 22 positive certificates and 14 non-tautological adversarial negative controls (36/36 PASS in 0.549s).
- Verified zero tabs, zero guillemets, exact 6 deliverables in `/workspace/yang-mills/rmpr4/pc90894/`.
