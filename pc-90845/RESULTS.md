# PC-90845 Results Summary (Revision 3)

**Problem:** Physics Commons PC-90845 (Issue #6882) -- *Two distant electron layers: prove or disprove that their attraction is $-\kappa\sqrt{n}\,d^{-5/2}$ at every density*.

**Status:** Partial progress (Revision 3, 2026-12-28; Revision 3 corrects Theorem 5(1) for layer ground states with nonzero total momentum). Five theorems (Theorems 1--5) are proved for the exact many-body bilayer 2D jellium Hamiltonian $H_N(d)$ at every density $n > 0$, under the hypotheses stated in each theorem. The former Theorem 6 (a claimed conditional reduction of Milestones 1 and 2) is withdrawn. The full Task and Milestones 1--3 remain open. See `REVISIONS.md` for the point-by-point changes.

## Main Theorems Proved

1. **Theorem 1 (Exact Hypergeometric Series, Certified Rational Bracket, and Plasmon Integral Equivalence for $\kappa$):**
   - Exact positive-term series: $\kappa = \frac{3}{32}\sum_{m=1}^\infty c_m m^{-5/2}$ with $c_m = -\binom{1/2}{2m} = \frac{(4m)!}{2^{4m}(4m-1)((2m)!)^2} > 0$, recovering the single-displacement constant $\kappa_1 = \frac{3}{32}c_1 = \frac{3}{256} = 0.01171875$ at $m=1$.
   - Exact polynomial monotonicity proof that $b_m = c_m m^{3/2}$ is strictly decreasing ($64(2m+1)^2 m^3 - (16m^2-1)^2(m+1) = 96m^3 + 32m^2 - m - 1 \ge 126 > 0$), yielding the closed-form tail bound $\le \frac{c_{M+1}(M+1)^{3/2}}{32 M^3}$.
   - Certified pure-rational bracket ($M=250$):
     $$
     \frac{12562285}{10^9} < \kappa < \frac{12562286}{10^9}, \qquad 0.9328 < \frac{3/256}{\kappa} < 0.9329.
     $$
   - Exact equivalence with the 2D plasmon zero-point energy integral and finite-torus Riemann-sum convergence $\frac{1}{2\ell^2}\sum_{q\neq 0}(\omega_+(q)+\omega_-(q)-2\omega_q) \to -\kappa\sqrt{n}\,d^{-5/2}$ as $\ell \to \infty$.

2. **Theorem 2 (Exact Superharmonic 3D-Ball Onsager Stability and Uniform Kinetic-Energy Control):**
   - Using the globally superharmonic shifted 3D periodic Green's function $\widetilde{G}_\ell(x,z) = G_\ell(x,z) - \frac{2\pi}{\ell^2}|z|$, the exact 3D ball $z$-marginal expectation $\mathbb{E}[|z_1 - z_2|] = \frac{18}{35}R$, and the certified Jacobi-theta Madelung bound $h_\ell(0,0)\ell < -\frac{88}{23} < 0$:
     $$
     \frac{E_N}{N} \ge -C_{\mathrm{stab}}\sqrt{n} \quad (N \ge 6), \qquad \frac{E_N(d)}{N} \ge -2 C_{\mathrm{stab}}\sqrt{n} \quad \left(N \ge 6,\, d \ge \sqrt{\frac{14}{3\pi n}}\right),
     $$
     with $C_{\mathrm{stab}} = \frac{6\sqrt{6\pi}}{5\sqrt{7}} \in (1.9691, 1.9692)$ (within $0.44\%$ of the exact 2D triangular Wigner crystal Madelung constant $1.96051\ldots$) and zero interlayer smearing error for $R \le d/2$.
   - Uniform upper bounds on the ground-state kinetic energy $\langle T \rangle/N$ and the non-negative smeared electrostatic field energy $\langle \mathcal{E}_{R_{\mathrm{opt}}} \rangle/N$ at every density $n > 0$.

3. **Theorem 3 (Non-Positivity, Strict Finite-Volume Attraction, and Density-Distance Rescaling):**
   - Momentum-eigenstate product state $\Psi_0 = \psi_0^{(x)} \otimes \psi_0^{(y)}$ gives $\langle \Psi_0, W_{N,d}\Psi_0 \rangle = 0$ identically, $e^-(d) \le e^+(d) \le 0$, and $\langle \Psi_d, W_{N,d}\Psi_d \rangle \le E_N(d) - 2E_N \le 0$.
   - Single-mode variational bound proving strict attraction $E_N(d) < 2E_N$ for every $N \ge 1$, $n > 0$, $d > 0$:
     $$
     E_N(d) - 2E_N \le -\frac{a^2}{b + 2(a^2/b)\,N^2 S_N(q)^2} < 0.
     $$
   - Exact unitary rescaling $U_n H_N(d;n) U_n^\dagger = n[T_{\tilde{x}} + T_{\tilde{y}} + n^{-1/2}(V_{\tilde{x}} + V_{\tilde{y}} + W_{\sqrt{n}\,d})]$ with $(U_n\Psi)(\tilde{x},\tilde{y}) = n^{-N}\Psi(n^{-1/2}\tilde{x}, n^{-1/2}\tilde{y})$ (direction corrected in Revision 2), so the target law reads $-\kappa\, n^{7/4}\tilde{d}^{-5/2}$ with $\tilde{d} = \sqrt{n}\,d$. Revision 2 removes the underived comparison with second-order perturbation theory.

4. **Theorem 4 (Exact Single-Layer and Coupled-Bilayer Spectral Sum Rules):**
   - Exact f-sum rules $m_1(q) = m_1^+(q;d) = m_1^-(q;d) = |q|^2/2$.
   - Exact mode-energy bounds $(\ell^2 P_q)(\ell^2 Q_q) \ge \omega_q^2/16$, $\ell^2(P_q + Q_q) \ge \omega_q/2$, and for the coupled bilayer modes $\rho_q^\pm$:
     $$
     (\ell^2 P_q^\pm(d))(\ell^2 Q_q^\pm(d)) \ge \frac{\omega_\pm(q)^2}{16}, \qquad \ell^2\left(P_q^\pm(d) + Q_q^\pm(d)\right) \ge \frac{\omega_\pm(q)}{2},
     $$
     with equality iff the mode excites an exact single-pole eigenstate at $\omega_q$ (resp. $\omega_\pm(q)$).
   - Exact third-moment sum rules $m_3(q)$ and $m_3^\pm(q;d)$ extracting $\frac{1}{2}\omega_q^2 |q|^2$ and $\frac{1}{2}\omega_\pm(q)^2 |q|^2$. Revision 2 corrects the single-layer remainder to $R_N^{\mathrm{int}}(q) = -\frac{|q|^4\hat{v}(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k\neq 0}B_v(q,k)(S_N(k)-1)$ (no factor $S_N(q)$ in the diagonal term; the $k = \pm q$ terms are kept in the sum) and writes the bilayer remainder out in full; both are checked by exact direct evaluation (P12, P17). Cauchy-Schwarz bounds $m_2 \le \frac{|q|}{\sqrt{2}}\sqrt{m_3}$ and $S_N(q) \ge \frac{|q|^3}{2\sqrt{2\,m_3(q)}}$.

5. **Theorem 5 (Exact Unitary Displacement and Collective-Mode Squeezing Functionals):**
   - One-layer unitary displacement $U(t) = e^{itG}$ has strictly extensive $f'(0)/\ell^2$. **Corrected in Revision 3:** the exact $H_0$-curvature is $f''_0(0) = \frac{2}{\ell^4}\sum_{q\neq 0}\alpha_q^2[M_3^{(x)}(q)M_0^{(y)}(q) + M_2^{(x)}(q)M_1^{(y)}(-q)]$ in terms of the unsymmetrised moments $M_k(q) = \langle\rho_q\psi_0,(H_N - E_N)^k\rho_q\psi_0\rangle$. The symmetric formula $f''_0(0) = n^2\sum_q\alpha_q^2(2m_3 S_N + |q|^2 m_2)$ holds under the hypothesis (S) that the layer ground state is inversion symmetric ($P\psi_0 = c\,\psi_0$, automatic if it is non-degenerate, and forcing $K = 0$), or exactly for the inversion-averaged layer state $\frac{1}{2}(|\psi_0\rangle\langle\psi_0| + |P\psi_0\rangle\langle P\psi_0|)$ in each layer. It can fail for a pure ground state with total momentum $K \neq 0$ (maintainer's free-fermion example: $22$ versus $24$).
   - In those cases the unconstrained quadratic minimum satisfies $\le -\frac{1}{8\ell^2}\sum_{q\neq 0} \frac{\omega_q e^{-2|q|d}}{(1+\delta_q)^{3/2}}$ without needing any upper bound on $S_N(q)$, approaching $-\frac{3}{256}\sqrt{n}\,d^{-5/2}$ as $\delta_q \to 0$. For a pure product state without (S) only the weaker bound $\le -\frac{1}{12\ell^2}\sum_{q\neq 0} \frac{\omega_q e^{-2|q|d}}{(1+\delta_q)^{3/2}}$ is proved, approaching $-\frac{1}{128}\sqrt{n}\,d^{-5/2}$.
   - Harmonic collective-mode squeezing $e^{2\theta_q^\pm} = (1 \pm e^{-|q|d})^{-1/2}$ collapses the quadratic energy identically to $(P_q + Q_q)[\sqrt{1+e^{-|q|d}} + \sqrt{1-e^{-|q|d}} - 2] \le \frac{\omega_q}{2\ell^2}[\sqrt{1+e^{-|q|d}} + \sqrt{1-e^{-|q|d}} - 2] \to -\kappa\sqrt{n}\,d^{-5/2}$ using only the f-sum rule. These are statements about quadratic functionals, not bounds on $E_N(d) - 2E_N$.

6. **Former Theorem 6 (withdrawn in Revision 2):** Its hypotheses (U), (L1), (L2) were stated for an arbitrary unitary with remainders defined by subtraction. Choosing $U\Psi_0 = \Psi_d$ (or $U^\dagger\Psi_d = \Psi_0$) turns each hypothesis back into essentially the inequality to be proved, so no reduction is claimed.

## Verification Summary

- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result: **21/21 positive certificates passed, 19/19 negative controls rejected** (`ALL_CHECKS_PASSED`, exit code `0`); a rerun is byte-identical.
- Guard check: `python3 -O verify_certificate.py` exits with code `2`.
- The verifier uses only `sys` and `fractions.Fraction` (exact integer/rational arithmetic, no floats, no timing output).
- Exact captured output: `check_output.txt`.
