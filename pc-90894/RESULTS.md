# PC-90894 Results Summary

**Problem:** Bareket's conjecture for planar simply connected domains above $\beta_c$ and convex domains in all dimensions (Physics Commons PC-90894 / Issue #7740; Krejčiřík 2026, Open Problem 3).  
**Classification:** **Partial progress** (Revision 2, 2026-12-28; see [REVISIONS.md](REVISIONS.md)).

---

## Results and attribution

1. **Theorem 1 -- Second shape variation of the ball ($d \ge 2$, all $\beta > 0$):**
   - Closed-form second shape derivative for every spherical harmonic mode $\ell \ge 1$:
     $$S_\ell(d, k) = -\frac{\beta}{2}(\ell - 1)(\ell + d - 1) + A(d, k)\beta - \frac{A(d, k)^2}{D_\ell(d, k) - \beta}, \qquad S_1(d, k) \equiv 0.$$
   - Riccati ODE bounds $0 < A(d, k) < \frac{d-1}{2}$ ($d \ge 3$) and $0 < A(2, k) < \frac{4}{3}$ ($d = 2$), plus $D_\ell(d, k) > \beta$, giving explicit negativity of the second variation:
     - $S_\ell(d, k) < -\beta < 0$ for all $d \ge 3, \ell \ge 2, \beta > 0$;
     - $S_\ell(2, k) < -\beta/6 < 0$ for all $\ell \ge 2, \beta > 0$.
   - This is a second-order statement only; without a uniform remainder estimate it does not by itself prove strict local maximality. Local maximality of the ball for every negative Robin parameter in every dimension, in a stronger neighbourhood sense, is Ferone-Nitsch-Trombetti (arXiv:1307.3788, Theorem 1.1 and Corollary 1.1). Our addition is the closed form and the explicit bounds.
   - Elementary Riccati enclosures for $\beta_{B,d}(k)$ giving $k^2 < \beta^2 + d\beta$ for all $d \ge 2, \beta > 0$.

2. **Theorem 2 -- Parallel-coordinates threshold and explicit 3D convex Bareket theorem:**
   - Global Riccati perturbation law $\frac{d}{dz} R_k^{(d)}(z) = \frac{1}{d R_2^{d-1}} Q_d(k, z)$ for the mixed Robin-Neumann spherical shell $A_{R_1, R_2}$ in all $d \ge 2$, with endpoint derivative $q_d(k)/d$.
   - In $d = 3$: $q_3(k) = 1 - (k^2 + k^4)/\sinh^2 k$, unique positive root $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$.
   - Proof of $Q_3(k, z) < 0$ for all $z > 0$ and all $k \in (0, k_{\mathrm{dist}}(3)]$, giving $\lambda_1^\alpha(\Omega) \le \lambda_1^\alpha(B_1)$ for all bounded convex $\Omega \subset \mathbb{R}^3$ of volume $|B_1|$ and all $\alpha \in [-\beta_{\mathrm{dist}}(3), 0)$ (an explicit value for Gavitone-Krejčiřík-Paoli's non-explicit $\alpha_0(3)$, and the limit of their parallel-coordinates method).
   - Failure of the shell comparison: wherever $q_d(k) > 0$, $\mu_1^{-\beta}(A_{R_1, R_2}) > \lambda_1^{-\beta}(B_1)$ for all sufficiently small $R_1 > 0$. In $d = 3$ this holds for every $\beta > \beta_{\mathrm{dist}}(3)$. For $d = 2, 4, 5$, root uniqueness and positivity of $q_d$ above the root are **not** proved, so failure is claimed only at those $k$ where $q_d(k) > 0$ is known (for example the certified points in NEG-02..04).
   - Certified sign changes of $q_d$ (enclosures of a root, with the corresponding $\beta$):
     - $d = 2$: $k_{\mathrm{dist}}(2) \in (2.2621424, 2.2621426)$, $\beta_{\mathrm{dist}}(2) \in (1.6659600, 1.6659603)$;
     - $d = 3$: $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$ (unique root);
     - $d = 4$: $k_{\mathrm{dist}}(4) \in (3.3564752, 3.3564754)$, $\beta_{\mathrm{dist}}(4) \in (2.0282197, 2.0282200)$;
     - $d = 5$: $k_{\mathrm{dist}}(5) \in (3.8151992, 3.8151994)$, $\beta_{\mathrm{dist}}(5) \in (2.1636161, 2.1636164)$.

3. **Theorem 3 -- Three classes ($d \ge 2$, all $\beta > 0$):**
   - **(a) Rectangular boxes:** $\lambda_1^{-\beta}(Q) \le \lambda_1^{-\beta}(Q_{\mathrm{cube}}) < \lambda_1^{-\beta}(B_1)$ for every $Q = \prod_{i=1}^d (0, L_i)$ with $|Q| = |B_1|$. The first inequality is Laugesen (arXiv:1905.07658, Theorem 3.1(ii)); our addition is the second inequality (cube strictly below ball).
   - **(b) Large-perimeter cutoffs:** constant-trial cutoff $P_{\mathrm{const}}(d, \beta) = k^2/(d\beta)$ for all Lipschitz domains, and an explicit, smaller shell-refined cutoff $P_{\mathrm{shell}}(d, \beta)$ for convex domains (via Gavitone-Krejčiřík-Paoli, Lemma 1).
   - **(c) Star-shaped domains at strong coupling:** due to Pankrashkin-Popoff (arXiv:1407.3087): Theorem 2 ($H_{\max} \ge 1$ at volume $|B_1|$ for $C^2$ star-shaped domains, same Minkowski-formula proof), Theorem 1 (strong-coupling asymptotics, $C^3$ domains) and Corollary 3 (strict inequality for large $\beta$ for $C^3$ star-shaped $\Omega \ne B_1$). We add nothing here.

4. **Theorem 4 -- 3D full-Robin shell crossing: certified bound $\beta_c(3) < 3.9553$:**
   - Certified rational witness at $k = 49547/10000$, $a = 1532/10000$: the 3D full-Robin spherical shell beats $B_1$ at a $\beta < 3.9553$, so $\beta_c(3) < 3.9553 < 4.1115 < \beta_c(2)$ (the last inequality is quoted from Dai-Sun-Zhang).
   - The crossing value was already reported numerically: Freitas-Laugesen (arXiv:1810.07461, Section 1) give $\alpha_3^* \approx -6.3757$ for unit volume, which rescales to $\beta \approx 3.9552$ for volume $|B_1|$ (POS-23); the planar value $\alpha_2^* \approx -7.2875$ rescales to $\approx 4.1115$ (POS-24). Only the certified bound and the elementary functional $F_3$ are new.

5. **Proposition 5 -- Excluded regions (replaces the old Theorem 5):**
   - Collects the regions where no counterexample can lie: $\beta \le \beta_c(2)$ for 3(a), $\beta \le \beta_{\mathrm{dist}}(3)$ for 3(b) in $d = 3$, the Ferone-Nitsch-Trombetti neighbourhood of the ball, perimeter ratio $\ge P_{\mathrm{const}}$ (or $\ge P_{\mathrm{shell}}$ for convex domains), boxes, and large $\beta$ for $C^3$ star-shaped domains.
   - **Withdrawn:** the old "exact conditional reduction" ("if and only if" with a curvature-weighted deficit). It restated the conjecture (the ground state itself is such a trial function), and its deficit inequality was not proved.

---

## Verification Status

- Script: `verify_certificate.py` (Python 3 stdlib only: `sys` and `fractions.Fraction`; exact `int`/`Fraction` interval arithmetic, no floating-point arithmetic, no `math`/`time`/`random` imports, no timing output).
- Normal run (`GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`): **40/40 checks pass (24 positive certificates + 16 adversarial negative controls)**, exit code 0; a rerun is byte-identical to `check_output.txt`.
- Optimized mode guard (`python3 -O verify_certificate.py`): **exits with code 2** (fail closed).
- Revision 2 additions: POS-23, POS-24 (rescaled published transition values), NEG-15 (uniformly negative second variation without remainder control does not give a local maximum), NEG-16 (the old Theorem 5 trial-function branch is met by the eigenfunction itself).
