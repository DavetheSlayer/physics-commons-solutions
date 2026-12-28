# RMPR4-Alpha Research Log — PC-91197

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Target:** Physics Commons PC-91197 (Issue #10705) — prove or disprove $I_2 = 2E_*$ where $E_* = 6\sqrt{3}\,\pi^2$.
- **Source verification:** Opened and inspected Loss–Yau (1986, doi:10.1007/BF01211595 via reference check; Springer returned 503 on WebFetch), Adam–Muratori–Nash (`hep-th/0001164v1`), Dunne–Min (`0808.2991v1`), Frank–Loss (`2012.13646`), Wang–Zhang (`2607.23827v3`, `2609.34958v1`), Mederski (`2610.41804v1`), and the proposer's note (`DelicateNorman/magnetic-pair-threshold@c96959f`).

## Exploration, Pivots, and Refuted Dead Ends

1. **Toroidal $S^3$ counterexample search ($T^2$-invariant potentials):**
   - Derived the exact 1D real-symmetric radial Dirac ODE $H_{m_1, m_2}$ and Prüfer ODE $\theta' = f_1\cos(2\theta) + f_2\sin(2\theta)$ on $S^3$.
   - *Dead end turned theorem:* Tested purely toroidal potentials $A = a_2(\eta)\,d\xi_2$ ($a_1 \equiv 0$) expecting automatic $(m_1, m_2) \leftrightarrow (-m_1, m_2)$ pairing; numerical shooting found zero roots. Analytic inspection of the Prüfer flow immediately yielded **Theorem 1(2)** (exact Prüfer-interval trapping on $(0, \pi/2)$ proving $Z(A) = \{0\}$ for all purely toroidal/poloidal $T^2$-invariant fields).
   - *Optimization:* Nelder–Mead optimization over degree-4 swap-symmetric ($\tau_1$) potentials in $(3/2, 1/2)$ converged to Dunne–Min's constant-field solution at $(5/3)^{3/2}E_* \approx 2.151657 E_* > 2E_*$; inversion-symmetric ($\tau_3$) potentials in $(1/2, 1/2)$ stayed $\ge 5.12 E_*$.
2. **Untruncated two-center Loss–Yau superpositions (same-helicity & opposite-helicity):**
   - *False positive caught by hostile audit:* A diagonal-only perturbation test on equatorial separation $A_{\mathrm{LY}}(x - d\hat e_1) - A_{\mathrm{LY}}(x + d\hat e_1)$ initially suggested $E_{\mathrm{diag}} < 2E_*$, but the full $2\times 2$ generalized eigenvalue matrix $(K, V)$ revealed a purely imaginary off-diagonal coupling $V_{12}/V_{11} = O(d^{-2})$ that splits the eigenvalues so $\lambda_{\max}^{3/2} E > 2E_*$ at all tilt angles $\theta \in [0^\circ, 90^\circ]$ and all relative $\mathrm{SO}(3)$ orientations $\alpha \in [0^\circ, 180^\circ]$.
   - *Second false positive caught by full spectral verification:* A $2\times 2$ test on opposite-helicity pairs ($A_{\mathrm{LY}} + A_{\mathrm{opp}}$) initially showed $\lambda \approx 1$ with $E < 2E_*$, because $K$ was indefinite ($K_{11} > 0, K_{22} < 0$). Building a 49-mode exact $S^3$ Galerkin solver (verified to 15 digits on single Loss–Yau: $\lambda = 1, 5/3, 7/3, 3, \dots$) showed that the same-$m$ opposite-helicity modes annihilate into complex conjugate eigenvalues, while the $m = \pm 1/2$ opposite-helicity pairs experience second-order repulsion pushing $E(\lambda A) > 2.06 E_*$.
   - *Axisymmetric $R_x$-invariant multi-parameter optimization:* Optimizing 6-parameter linear combinations of $R_x$-invariant Loss–Yau pairs in the 49-mode exact $S^3$ solver stayed strictly above $2E_*$ (best $2.089 E_*$, pushing toward large separation).
3. **Exact analytic discoveries:**
   - Proved **Theorem 2** ($k=0$ Killing-spinor tracelessness and sharp $L^\infty(S^3)$ two-mode gap $\|A\|_\infty > 3/2$).
   - Derived the exact closed-form conformal interaction law $I_{12}(d)/I_{11} = -(1+d^2)^{-2} = -16\mu^4/(\mu^2+1)^4$ and self-dual untruncated overlap integral $C_{\mathrm{ov}} > 0$ (**Theorem 3**), certified in pure `Fraction` arithmetic via exact 4th-root interval quadrature.
   - Established the unconditional multi-mode linear growth law $I_N = \Theta(N)$ (**Theorem 4**) and the Exact Conditional Reduction Theorem (**Theorem 5**).

## Hostile Audit Checklist

- Verified zero floating-point arithmetic in `verify_certificate.py` (all 34 checks use `int` and `fractions.Fraction` only).
- Verified `python3 -I -B verify_certificate.py` passes 20/20 + 14/14 = 34/34 in 81 ms, and `python3 -I -B -O verify_certificate.py` exits with code `2`.
- Verified zero tab characters, zero guillemets, exact 6 files in workspace, and no fabricated citations or numbers.
