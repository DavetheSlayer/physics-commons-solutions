# Research and Verification Log — PC-90872

## Session Metadata
- **Problem:** PC-90872 (Physics Commons issue #7235): *Can planar spins that look mostly ahead order in two dimensions? Prove or disprove long-range order of the nonreciprocal XY model at low temperature.*
- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Workflow:** RMPR 4.0.0-alpha.5 (`/home/box/agent-data/workflows/rmpr4-alpha`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90872/`

## Chronological Log

1. **Intake & RMPR 4 Initialization:**
   - Loaded `rmpr4-alpha` skill, confirmed executing runtime `4.0.0-alpha.5` via `activate.py --runtime-info`, initialized and activated project at `/workspace/yang-mills/rmpr4/pc90872/`.
   - Read full problem statement `/workspace/yang-mills/rmpr4/pc-90872_problem.md` (135 lines), recording the exact SDE on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with $b_x(\theta) = \sum_{\mathbf{a}\in E}[1 + A\,\mathbf{a}\cdot\mathbf{p}(\theta_x)]\sin(\theta_{x+\mathbf{a}} - \theta_x)$, $A \in (0, 1]$, $T > 0$, order parameter $Q_L(A, T)$, Main Task, and Milestones 1 and 2.

2. **Exact Algebraic & Structural Discovery:**
   - Derived full $\Lambda_L \rtimes D_4$ equivariance (including orientation-reversing reflections with $\det(h) = -1$ matching $d(h\cdot\theta) = (\det h)\,d\theta$) and exact global spin-inversion conjugation $\theta \mapsto \theta + \pi\mathbf{1}$ sending $(A, T) \mapsto (-A, T)$, proving $Q_L$ and $\Sigma_L$ are even in $A$.
   - Derived exact nearest-neighbor 2-form curl $\omega_{x, x+\mathbf{a}} = A[\mathbf{a}\cdot(\mathbf{p}(\theta_x) + \mathbf{p}(\theta_{x+\mathbf{a}}))]\cos(\theta_{x+\mathbf{a}} - \theta_x)$, proving non-existence of any potential and strict positivity of $\Sigma_L(A, T) = \frac{1}{T}\mathbb{E}_{\mu_L}[\|b\|_2^2] + \mathbb{E}_{\mu_L}[\nabla\cdot b] > 0$.
   - Discovered the exact Fourier eigenfunction identity $\partial_{\theta_x} b_x = -\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - \theta_x) - A\sum_{\mathbf{a}\in E}\cos(\theta_{x+\mathbf{a}} - 2\theta_x + \alpha_{\mathbf{a}})$ (Laplacian eigenvalues $-2$ and $-5$), yielding the closed-form $L^2(m)$ Hodge decomposition $b = \nabla v_1 + b_\perp$ with $\|b_\perp\|_{L^2(m)}^2 = \frac{3}{5}A^2 L^2$ and exact high-$T$ extensive entropy-production limit $\lim_{T\to\infty}\frac{T}{L^2}\Sigma_L(A, T) = \frac{3}{5}A^2$.
   - Constructed a self-contained smooth-cutoff reflection coupling in the chordal metric $f(r) = \sin(r/2)$ (using $C^\infty$ smoothing $g_\varepsilon(\Delta) = \sqrt{\varepsilon^2 + \sin^2(\Delta/2)}$ to avoid local-time singularities at both $0$ and $\pi$), obtaining exact threshold $T_0(A) = 8 + (4 + 2\sqrt{2})A$ (rational $T_0^{\mathrm{rat}}(A) = 8 + \frac{41}{6}A$), exponential decay of correlations via the exact non-reversible carré-du-champ covariance identity, and $Q_L(A, T) \le \frac{2T}{\gamma(A, T)L^2} \to 0$.
   - Computed exact linearized drift $\mathcal{K}_\varphi = D b(\varphi\mathbf{1})$, proved normality $\mathcal{K}_\varphi\mathcal{K}_\varphi^T = \mathcal{K}_\varphi^T\mathcal{K}_\varphi$ with symmetric part $\Delta_{\Lambda_L}$, proved exact $(A, \varphi)$-blindness of both finite-volume ($G_3(0) = 2/9$, $G_4(0) = 103/384$, $G_5(0) = 38/125$, $G_6(0) = 3359/10080$) and $\mathbb{Z}^2$ finite-time Gaussian spin waves ($\lim_{T\to 0^+}|\mathbb{E}[e^{i\phi_0(e^{c/T})}]| = e^{-c/(8\pi)} < 1$), isolating the exact leading transverse Burgers quadratic nonlinearity $b_x^{(2)}(\phi)$.
   - Analyzed exact $T = 0$ ODE: proved unconditional half-circle global consensus for all $A \in (0, 1]$ including $A = 1$ via strong connectivity of the 3-direction positive-weight graph on $\Lambda_L$; proved exact winding-state destruction for $k \notin \{0, \pi\}^2$; discovered the exact $A = 1$ backward-cloaked non-Ising stripe wall $0^p \pi^q (\pi/2)$ with exact drift $\pm(1 - A)$ at $x_1 = 0, L-2$ and exact $L = 3$ 1D Jacobian eigenvalues $\{0, 2, 4\}$.
   - Proved the exact discrete Green-function edge bound $|G_L(y) - G_L(y + \mathbf{a})| \le \frac{1 - L^{-2}}{4} < \frac{1}{4}$ in 3 lines via the discrete maximum principle, yielding a self-contained McBryan–Spencer Mermin–Wagner bound at $A = 0$ plus the exact non-equilibrium XY energy-balance identity.

3. **Pure-Rational Verification & Bug Catch:**
   - Wrote standalone `verify_certificate.py` using only `fractions.Fraction`, `sys`, and `time` (zero floats, zero `math` imports) with top-level `-O` guard (exit code 2).
   - First run caught an accidental palindrome symmetry in the witness matrix for `P13_T0_mean_angle_nonconservation` (row 2 was the reverse of row 0, causing horizontal nonreciprocal sums to cancel identically); replaced with a non-palindromic oriented stripe in $[0, \pi/2)$.
   - Re-ran `python3 -I -B verify_certificate.py > check_output.txt`: **18/18** positive checks and **12/12** negative controls passed in ~235 ms (`ALL_CHECKS_PASSED`, exit code 0). Verified `python3 -O -I -B verify_certificate.py` exits with code 2.

4. **Write-Up & Hygiene:**
   - Authored `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md`.
   - Removed `_scratch/` and verified zero tabs and zero stripped LaTeX backslashes across all markdown files.
