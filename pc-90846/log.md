# PC-90846 RMPR4 Research & Verification Log

- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Target:** Physics Commons PC-90846 (`#6884`), infinite-lattice electron--phonon self-trapping lifetime $T(\varepsilon)$ and tunnelling action $S(\alpha,\kappa)$.

## Stage 1 — Problem Audit & Target Selection
- Read the full problem statement `/workspace/yang-mills/rmpr4/pc-90846_problem.md`.
- Assessed the full Task ($\lim_{\varepsilon\to 0^+} \varepsilon\log T(\varepsilon) = 2S(\alpha,\kappa)$) and Milestones 1--2: both remain genuinely open due to (a) infinite-dimensional non-adiabatic semiclassical Agmon--WKB tunneling from a continuous-spectrum start ($q=0$) and (b) irreversible radiative decay of nonlinear quantum breathers over exponentially long times.
- Selected a high-impact partial-progress target: 5 unconditional first-principles theorems on the exact PC-90846 model + an Exact Conditional Reduction Theorem.

## Stage 2 — Derivations & Hostile Self-Audit
- **Rejected naïve shortcut 1:** Dropping $\frac12\sum \pi_x^2 - E_{\mathrm{zp}}$ separately in position space fails because $-E_{\mathrm{zp}}$ is negative and volume-divergent; kept exact Lee--Low--Pines Fock-space operator $H_\varepsilon + 6 = \varepsilon d\Gamma(\omega) + \mathcal{E}(P) - \alpha q_0$.
- **Rejected naïve shortcut 2:** Bare Rayleigh--Schrödinger perturbation theory in $H_0^{-1} a(g_\varepsilon)$ hits an $O(1)$ contraction ratio $\Sigma_1(0)/(H_0(0) - e_2) \sim \frac{\frac12\alpha^2 G_3(0)}{1 + \frac12\alpha^2 G_3(0)}$ in $\mathcal{F}^{(1)}$ at 3rd order; proved exact 1-phonon ($\Omega(\varepsilon^{-3/4})$) and 2-phonon ($\ge \frac{1}{3\alpha^3\varepsilon}$) self-consistent dressed-vacuum bounds instead and documented the obstruction explicitly (Theorem 4).
- **Hostile audit catch on Theorem 3 Part 3:** For $\kappa > 0$, the exact $n=0$ shift-resolvent integral is $G_3(\kappa) = \int \frac{dp}{(2\pi)^3 \omega(p)\mathcal{E}(p)} < G_3(0)$, not $G_3(0)$. Refined Theorem 3 to use $G_3(\kappa)$ on $\psi_0$, making $0 \le e_2 - (E_0(\varepsilon) + 6) = O(\varepsilon^{3/2})$ exact for every $\kappa \ge 0$.
- **Hostile audit catch on Theorem 6:** Shrunk the Lorentzian comparison window to $W'_\varepsilon = \min(W_\varepsilon, \varepsilon^{2M+1})$ so that $|\Gamma(\lambda) - \Gamma_0|/\Gamma_0 \le \frac{2C}{c}\varepsilon \to 0$ holds uniformly without extra assumptions.
- **Exact discrete 3D Loomis--Whitney constants:** Derived $\|\psi\|_3^4 \le \frac13\|\psi\|_2^2\langle \psi,(-\Delta)\psi\rangle$ and $\|\psi\|_6^2 \le \frac43\langle \psi,(-\Delta)\psi\rangle$ in 6 lines, yielding both $\alpha_c(\kappa) \asymp (1+\kappa)^{1/4}$ (via Hausdorff--Young + 3D product tents) and $S(\alpha,\kappa) \asymp \alpha^{-4}$ as $\alpha \to \infty$ (via Young's inequality + convex-secant ray bound).

## Stage 3 — Pure-Rational Certificate & Synchronization
- Built `verify_certificate.py` using pure Python 3 `fractions.Fraction` and integer arithmetic (zero floats, zero `math` imports, explicit `-O` guard exiting with code `2`).
- Ran `python3 -I -B verify_certificate.py`: **16/16 positive checks** and **12/12 adversarial negative controls** passed (`ALL_CHECKS_PASSED`) in `0.1189s`.
- Ran `python3 -O -I -B verify_certificate.py`: exited with code `2` as required.
- Synchronized `check_output.txt`, `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md`.
