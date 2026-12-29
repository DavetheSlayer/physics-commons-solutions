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
