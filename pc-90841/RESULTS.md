# PC-90841 Results Summary

**Problem:** [PC-90841 (Issue #6413)](https://github.com/OpenRSI-Foundation/physics-commons/issues/6413) - Is there a two-dimensional Heisenberg spin liquid with one spin-1/2 per unit cell?

**Outcome:** Rigorous **Partial progress** (6 unconditional theorems + 1 Exact Conditional Reduction Theorem; neither the full Task nor the Milestone is claimed to be solved).

## Summary of Proved Theorems

1. **Theorem 1 (Convex-Spectral Geometry, Luttinger-Tisza Obstruction, and Universal Quantum-Fluctuation Energy Lowering):**
   - Establishes the exact Bochner-measure sandwich `e_LT(J) <= e_0(J) <= e_cl(J)`.
   - Proves unconditionally that for every `J` in `J(Lambda, R)` with non-ferromagnetic classical minimizer `k* != 0`, `e_0(J) <= e_cl(J) - delta_QF(J, v_0) < e_cl(J)` via an explicit periodic dimer-tilted spiral state (giving exact rational bounds `e_0^sq(0) <= -13/24` and `e_0^tri(0) <= -129/320`).
   - Proves the strict Luttinger-Tisza obstruction `min_k J_hat(k) < -J(v)` for every `J(v) > 0`, showing Luttinger-Tisza alone can never certify a dimer-product ground state in `J(Lambda, R)`.
2. **Theorem 2 (Exact Ferromagnetic Saturation Cone and Unconditional No-Go for Both Task and Milestone):**
   - Proves via self-contained GNS swap-group connectedness and UHF pure-state clustering that any `J` admitting a generating positive-semidefinite cluster decomposition with kernel `Sym^{|K|}(C^2)` satisfies `e_0(J) = (1/8) J_hat(0)`, `omega(S_x . S_y) = 1/4` for all `x != y` in every periodic ground state, and admits **neither a spin liquid (Task) nor a Milestone quantum paramagnet**.
   - Explicitly certifies this no-go for all purely ferromagnetic `J <= 0` (arbitrary finite range, both lattices) and for frustrated mixed-sign `J_1-J_2` with `J_1 < 0` and `J_2 < (1/4)|J_1|` on both the square lattice (2x2 plaquette) and the triangular lattice (4-site rhombus), compared against the exact 1-magnon instability boundaries `J_2/|J_1| = 1/2` (square) and `1/3` (triangular).
3. **Theorem 3 (Generalized Dimer-Projector Obstruction and Complete Algebraic Classification of Periodic Dimer-Product Eigenstates):**
   - Proves that a cluster `K` (`|K| >= 3`) containing `floor(|K|/2)` dimers of a periodic matching in every translate must be a 1D odd-length arithmetic progression, ruling out all `R`-invariant clusters on both lattices.
   - Proves the exact eigenstate criterion `Delta_J(d, d') = 0` for all distinct dimers `d, d'`, the exact columnar-dimer Fourier identity `J_hat(pi, k_y) = J_hat(k_x, pi) = -J(1, 0)`, and via exact rational Gaussian elimination over `Q` exhibits the **unique** `R`-invariant range-`<= 3` columnar-dimer eigenstate witness `J_col` (5-shell separable Majumdar-Ghosh product: `J(1,0)=1, J(1,1)=1, J(2,0)=1/2, J(2,1)=1/2, J(2,2)=1/4`), proving unconditionally via Theorem 1 that `omega_col` is strictly NOT a ground state (`e_0(J_col) <= -129/320 < -3/8 = e(omega_col)`).
4. **Theorem 4 (Certified Exact Rational Energy Brackets for Frustrated `J_1-J_2` Benchmarks, including Beyond(b) `J_2/J_1 = 1/8`):**
   - **Triangular `J_1-J_2` (Beyond(b) `r = 1/8`):** Proves the exact 7-site star Majumdar-Ghosh-rim identity at `a = 3/8` (`e_0^tri(1/8) >= -19/32 = -0.59375`), sharpens it via exact rational LDL^T at `a = 39/100` to `e_0^tri(1/8) >= -117/200 = -0.585`, and pairs it with the exact SU(2)-singlet 4-site rhombus tiling upper bound `e_0^tri(r) <= -7/16 + r/16`, yielding `-117/200 <= e_0^tri(1/8) <= -55/128` (plus certified brackets at `r = 0, 1/4, 1/2`).
   - **Square `J_1-J_2`:** Proves the exact closed-form 5-site cross Casimir lower bound `e_0^sq(r) >= min(-3/4 + r/2, -1/2 - r/2, -r)` and 2x2 plaquette SU(2)-singlet upper bound `e_0^sq(r) <= -1/2 + r/8`, yielding `-3/4 <= e_0^sq(1/2) <= -7/16` and `-3/4 <= e_0^sq(0) <= -13/24`.
5. **Theorem 5 (Structure-Factor Vanishing, Weak-* Torus Limits, and Singleton-Extremality vs. Purity):**
   - Proves every spin liquid has zero Bragg atomic mass `mu_{omega, A}^{conn}({k}) = 0` for all `A in A_loc` and `k in T^2`, proves weak-* cluster points of symmetric finite-torus ground states always satisfy Conditions 1 and 2, and proves that extremality inside `G_TI^{SU(2)}(J)` does NOT imply purity on `A` (witnessed by the ferromagnetic singleton `omega_{SU(2)}`).
6. **Theorem 6 (Exact Finite-Torus Lieb-Schultz-Mattis Twist-State Bound for Every `J in J(Lambda, R)`):**
   - Proves self-containedly that on any `(L_x even, L_y odd)` torus, `T_x U_T T_x^{-1} = -U_T` on `S^3_tot = 0`, `<psi_0 | U_T | psi_0> = 0`, and `<psi_0 | U_T^dagger H_{J,T} U_T | psi_0> - E_0(T) <= (pi^2 / 2) (L_y / L_x) sum_{v != 0} |J(v)| v_x^2` with zero boundary-wrapping error.
7. **Theorem 7 (Exact Conditional Reduction Theorem):**
   - Isolates the exact minimal remaining analytical inputs for a positive Task resolution (irreducibility of a weak-* torus limit `pi_omega(A)' = C I`), for the Milestone (a periodic pure SU(2)-invariant state matched by a finite-cluster PSD certificate), and for a negative Task resolution (nontrivial commutant / nonzero Bragg mass for all `J` outside the settled ferromagnetic cone).

## Verification Summary

- **Command:** `python3 -I -B verify_certificate.py`
- **Dependencies:** Pure Python 3 standard library (`fractions.Fraction`, `sys`, `time`); zero floating-point arithmetic in any pass/fail check.
- **Positive certificates passed:** `16/16` (`P01`-`P16`)
- **Adversarial negative controls passed:** `12/12` (`N01`-`N12`)
- **Total checks passed:** `28/28`
- **Elapsed time:** `0.223s`
- **`-O` guard check:** `python3 -O verify_certificate.py` exits with code `2`.
- **Verdict:** `ALL_CHECKS_PASSED` (exit code `0`).
