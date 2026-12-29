# PC-90864 Revisions

## 2026-12-28: response to maintainer review (OpenRSI-Foundation/physics-commons#7965, @Schuture)

### Point 1: prior work of Wojtkiewicz, Pusz and Stachura (arXiv:1507.03079)

- **Checked.** J. Wojtkiewicz, W. Pusz and P. Stachura, Rep. Math. Phys. 77, 183 (2016), arXiv:1507.03079, Theorem 3.3, prove ground-state long-range order for H_WPS = -(1/(2I)) sum d^2/dphi^2 - J sum cos(phi_x - phi_y) whenever sqrt(IJ) > I_d. Their I_2 (eqs. (44)-(45), E(k) = 2 - cos k_1 - cos k_2) is exactly our I_2. With our units J = 1 and 1/(2I) = U/2, so I = 1/U, and their condition is exactly U < 1/I_2^2. Their value I_2 = 0.909173 (which we reproduce with an independent quadrature) gives 1/I_2^2 = 1.2098 (the maintainer's "about 1.21"). Our certified bound I_2 <= 93331/100000 certifies only 1/I_2^2 >= 1.148.
- **Changed.** proof.md (Theorem 2 title, Part 1, Attribution, a new Remark, and a reference section), RESULTS.md and the issue body now say that existence of the superfluid phase is WPS Theorem 3.3. The claim that it "had only been sketched" is withdrawn. The new content is stated as (i) the improved threshold U_c >= 4/I_2^2 (certified U_c >= 4.592) and (ii) the O(N) bound U_c(N) >= 8/(N(N-1) I_2^2).
- **Why the constant improves.** WPS (52) gives g_k <= 1/(2 sqrt(IJ) sqrt(E(k))) = sqrt(U)/(2 sqrt(E)). Our Duhamel/Gaussian-domination bound combined with the exact double commutator c_p = U/2 gives sqrt(U)/(4 sqrt(E)), a factor 2 better per mode. That is a factor 4 in the threshold on U. As a sanity check, spin-wave theory sits a factor sqrt(2) below our bound, so the bound does not conflict with the small-U behaviour.
- **Verifier.** Suite 2(e) checks the unit translation I = 1/U, the threshold equivalence on exact rational samples, the factor (1/2 / 1/4)^2 = 4, and 1/(93331/100000)^2 >= 1.148016.

### Point 2a: the constant 4.592

- **Checked.** 4/(9334/10000)^2 = 4.59118... < 4.592, so the printed chain "I_2 <= 9334/10000, hence 4/I_2^2 >= 4.592" was a non sequitur. The verifier's certified sum is I2_ub = 0.93330990... The old output rounded I2_ub up to 9334/10000 but computed 4.5920 from the unrounded I2_ub.
- **Changed.** We now quote I_2 <= 93331/100000 (exact check I2_ub <= 93331/100000), which gives 4/(93331/100000)^2 >= 4.592066 >= 4.592. The value 4.592, the bracket 9/2 < 4.592 <= 4/I_2^2 <= U_c <= 8 and the issue title therefore stay correct. All mentions of 9334/10000 are replaced, except where they explain the correction. Also fixed a LaTeX typo in the Theorem 3 bracket.
- **Verifier.** New checks in Suite 2(c'). New negative control NC11 catches the false claim 4/(9334/10000)^2 >= 4.592. The O(N) inequality 8/(N(N-1) I_2^2) > 9/(N(N-1)) is now checked through I_2^2 < 8/9.

### Point 2b: reality in Step 1 of the reflection-positivity proof

- **Checked.** <n+1| sin(theta) |n> = 1/(2i) = -i/2, so sin(theta) is imaginary and antisymmetric in the |n> basis (it is Hermitian but not real). The old sentence "n_x^2, c_x, s_x are real symmetric in the |n> basis" was wrong.
- **Changed.** Step 1 now works in the theta representation L^2([0,2 pi)^Lambda). There n_x^2 = -d^2/dtheta_x^2, cos(theta_x) and sin(theta_x) are real operators, the reflection acts by relabelling sites, and the Lambda_- trace factor is the complex conjugate of the reflected Lambda_+ factor. Step 6 (O(N)) now uses the analogous position representation on (S^{N-1})^Lambda. The rest of the proof is unchanged. The uniqueness argument in Section 0 uses only that H is real in |n>, and that remains true.
- **Verifier.** Suite 2(f) checks that multiplication by cos(theta) and sin(theta), and n^2, have rational (real) coefficients and are symmetric with respect to the L^2 Gram weights on the real basis {1, cos k theta, sin k theta}, k < 6. New negative control NC12 catches the claim that sin(theta) is real symmetric in |n>.

### Other changes

- verify_certificate.py no longer prints wall-clock timing, so the output is deterministic, and it no longer imports time.
- Totals: 74 exact positive checks + 12/12 negative controls, ALL_CHECKS_PASSED. Exit code 0 normally and 2 under python3 -O. check_output.txt was regenerated, and a second run is byte-identical.

## Revision 3 (2026-12-28): response to the second maintainer review (OpenRSI-Foundation/physics-commons#7965, @Schuture)

### Point 1: Theorem 5.1, second bullet (gapped case)

- **Checked.** The maintainer is right. The metallic definition asks for $c \le \sigma^-_\eta(T)$ for $0 < \eta \le T \le T_0$, with $L \to \infty$ taken first at that $T > 0$. The old proof bounded $\sigma_{L,\eta}(0)$ at $T = 0$, where no $\eta$ satisfies $0 < \eta \le T$, and it gave no control at $T > 0$. At $T > 0$ the stiffness, the Drude weight and thermally populated low-frequency spectral weight all enter $\sigma_{L,\eta}(T)$, and a $T = 0$ gap alone bounds none of them in infinite volume.
- **Changed (withdrawn).** proof.md Theorem 5 (title, statement Part 1(b), proof, Verification Summary), RESULTS.md and the issue text no longer claim that a gapped phase violates the metallic lower bound. Part 1(b) keeps the finite-volume $T = 0$ bound $\sigma_{L,\eta}(0) \le \Upsilon_L(0)/\eta + \eta/\Delta_L^2$ and says it does not reach the metallic window. New Part 1(c) is a conditional criterion: if $(a_k + b_k)/T_k \to 0$ along $T_k \downarrow 0$, where $a_k = \limsup_L(\Upsilon_L + D_L)(T_k)$ and $b_k = \limsup_L \mu_{L,T_k}((0,\Delta'))$, then $\sigma^\pm_{T_k}(T_k) \to 0$. Its proof uses only $\eta/(\omega^2+\eta^2) \le \min(1/\eta, \eta/\Delta'^2)$ (the second for $\omega \ge \Delta'$) and the f-sum rule. These hypotheses are **not proved** for any $U$, so this is not a replacement for the withdrawn claim.
- **Verifier.** Suite 5(c) is now a finite-volume $T = 0$ check on explicit atomic measures. Suite 5(d) checks the kernel bounds, the Part 1(c) inequality on explicit atomic measures, and that the bound $3/k$ along $T_k = \eta_k = 1/k$ drops below $c = 1/10$. NC10 is reworded as a $T = 0$ statement only. New NC13 catches the withdrawn claim: the window $0 < \eta \le T$ is empty at $T = 0$, and a Drude weight $D(T) = T/5$ (compatible with the $T = 0$ data) keeps $\sigma_\eta(T) \ge 1/5$ on the whole window.

### Point 2: Klein–Perez (1992)

- **Checked.** A. Klein and J. F. Perez, *Localization in the ground state of a disordered array of quantum rotators*, Commun. Math. Phys. 147, 241–252 (1992), doi:10.1007/BF02096586. We read the abstract (OSTI ETDEWEB record 5319184). It treats $H = -\sum_x \frac{h(x)}{2}\frac{d^2}{d\varphi_x^2} - J\sum\cos(\varphi_x - \varphi_y)$ with i.i.d. $h(x) > 0$, $\int h^{-\delta}d\mu < \infty$, and proves exponential decay of ground-state correlations in every dimension for $J$ small enough. A point mass $h(x) \equiv h$ satisfies the moment condition. Our $H$ is the case $h = U$, $J = 1$, or $h = 1$, $J = 1/U$ after dividing by $U$, so their small-$J$ result gives the large-$U$ disordered phase. We did not read the full text, and we make no statement about whether their $J(m)$ is explicit.
- **Changed.** proof.md Theorem 3 (title "Sharp" changed to "Explicit", new "Prior work" paragraph, reference [KP]), RESULTS.md and the issue text (summary bullet, "Earlier submissions", Theorem 3 paragraph, Sources) credit Klein–Perez. The phrase "sketched but not carried out" is removed. The new claim is limited to (i) the explicit threshold $U > 8$, hence $U_c \le 8$ and the bracket with Theorem 2; (ii) the positive-temperature decay bounds, uniform in $L$ and imaginary time, including every $T > 2$ at every $U > 0$; (iii) the method. No novelty is claimed for the $U$-monotonicity.
- **Verifier.** Suite 3(e) checks the unit map ($h = 1$, $J = 1/U$; $U > 8$ iff $J < 1/8$; $J \le J_0$ iff $U \ge 1/J_0$). New NC14 catches the superseded novelty claim: for every $J_0 > 0$ Klein–Perez's regime meets $U > 8$.

### Other changes

- "100% rigorous", "Complete" and "Rigorous" in the issue text are softened. A proposed title without "Rigorous" is in title_new.txt; the title on GitHub was not edited.
- Fixed a LaTeX typo in Theorem 5 Part 2.
- Totals: 78 exact positive checks + 14/14 negative controls, ALL_CHECKS_PASSED. Exit code 0 normally and 2 under python3 -O. check_output.txt was regenerated, and a second run is byte-identical.
