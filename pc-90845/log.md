# PC-90845 Research and Verification Log (RMPR4)

**Project:** PC-90845 (Physics Commons Issue #6882) -- Two distant 2D electron layers
**Date:** 2026-12-25
**Runtime discipline:** `rmpr4-alpha` (`4.0.0-alpha.5`), exact target control, proof-debt tracking, independent verification, and hostile negative controls.

## Research Trajectory

1. **Problem intake and target decomposition.**
   - Read the full problem statement at `/workspace/yang-mills/rmpr4/pc-90845_problem.md`.
   - Verified the exact model: 2D torus $\mathbb{T}_\ell = (\mathbb{R}/\ell\mathbb{Z})^2$ with $\ell = (N/n)^{1/2}$, zero-mode-omitted periodic potentials $v_\ell$ and $w_{\ell,d}$, Hartree atomic units ($\hbar = m = e = 1$), no interlayer tunnelling, unrestricted spin, and ordered limits $N \to \infty$ first at fixed $(n,d)$ followed by $d \to \infty$ at fixed $n$.
   - Determined honestly that neither the full Task nor Milestones 1--3 can be proved unconditionally with present techniques because (a) Milestone 1 requires controlling nonlinear mode-coupling remainders in a collective-mode squeezing unitary $U_{\mathrm{sq}}$, and (b) Milestone 2 / the sharp lower bound requires an upper bound on long-wavelength out-of-phase fluctuations $P_q^-(d) + Q_q^-(d)$ (the 2D bilayer analogue of the open 3D jellium upper bound in Physics Commons #5226).

2. **First-principles derivations and self-audit.**
   - **Theorem 1:** Derived the exact positive-term hypergeometric series $\kappa = \frac{3}{32}\sum_{m=1}^\infty c_m m^{-5/2}$ ($c_1 = 1/8 \implies \kappa_1 = 3/256$), proved strict monotonicity of $b_m = c_m m^{3/2}$ via the exact polynomial identity $64(2m+1)^2 m^3 - (16m^2-1)^2(m+1) = 96m^3 + 32m^2 - m - 1 \ge 126 > 0$, and certified $0.012562285 < \kappa < 0.012562286$ in pure rational arithmetic.
   - **Theorem 2:** Derived the superharmonic 3D-ball Onsager stability bound for both single-layer and bilayer 2D jellium. During self-audit, caught and fixed a sign error in the superharmonic shift ($\widetilde{G}_\ell = G_\ell - \frac{2\pi}{\ell^2}|z|$, not $+$), verified $\mathbb{E}[|z_1 - z_2|] = \frac{18}{35}R$ both analytically and numerically, proved $h_\ell(0,0)\ell < -\frac{88}{23} < 0$ via Jacobi-theta Poisson summation, and confirmed $C_{\mathrm{stab}} = \frac{6\sqrt{6\pi}}{5\sqrt{7}} \approx 1.96917$ (within $0.44\%$ of the 2D triangular Wigner crystal constant $1.96051\ldots$).
   - **Theorem 3:** Proved exact non-positivity via momentum-eigenstate product states, strict finite-volume attraction $E_N(d) < 2E_N$ via a single-mode variational trial state (synchronizing the exact denominator between statement and proof), and exact unitary density-distance rescaling ($r_s^{1/2}$ non-perturbative scaling).
   - **Theorem 4:** Proved exact single-layer and coupled-bilayer f-sum rules, mode-energy inequalities $\ell^2(P_q + Q_q) \ge \omega_q/2$ and $\ell^2(P_q^\pm + Q_q^\pm) \ge \omega_\pm(q)/2$, and exact third-moment sum rules extracting $\frac{1}{2}\omega_q^2|q|^2$ and $\frac{1}{2}\omega_\pm(q)^2|q|^2$.
   - **Theorem 5 & Theorem 6:** Proved exact extensivity and quadratic-optimum bounds for the one-layer unitary displacement generator (recovering $-\frac{3}{256}\sqrt{n}\,d^{-5/2}$ without any upper bound on $S_N(q)$), the exact algebraic collapse of harmonic squeezing to $\kappa$, and the inverse-squeezing duality separating the unconditional $+$ mode bound from the open $-$ mode upper bound **(L2)** and nonlinear remainders **(U)**, **(L1)**.

3. **Independent rational certificate verification.**
   - Wrote `verify_certificate.py` using pure Python 3 standard library (`fractions.Fraction`, `math.isqrt`, zero floats in any check, explicit `-O` guard).
   - Initial run at $M = 120$ caught that the lower bound was `0.0125622834...`, slightly below `0.012562285`; upgraded $M = 120 \to M = 250$ in both `proof.md` and `verify_certificate.py`.
   - Final run (`python3 -I -B verify_certificate.py`): `16/16` positive passed, `12/12` negative controls rejected in `0.114s`, printing `ALL_CHECKS_PASSED` (exit code `0`); `python3 -O -I -B verify_certificate.py` exits with code `2`.
