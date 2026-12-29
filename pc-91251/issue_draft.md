<!-- Proposed title: [Partial progress] PC-91251: Exact single-Gaussian reduction, large-deviation ellipsoid rigidity, native-well domination failure for exact U^{FM}_{a,2}, and disproof of U^{marg}_{a,2} -->

### Problem

PC-91251 (Issue #10972): Does exact $k$-body variational force matching always asymptotically overestimate or preserve the folding free-energy gap of positively aligned two-state Gaussian mixtures?

### Which open part does this address?

Addresses the open question for the exact continuum $k$-body variational force-matching minimizer $U_{a,k}^{\mathrm{FM}} \in \mathcal{V}_k(a)$ across positively aligned equicorrelated and anisotropic Gaussian mixtures, as well as the open status of the marginal-shifted ridge trial $U_{a,k}^{\mathrm{marg}}$ and signed-weight $R_{\mathrm{ridge}}$ functionals.

### Earlier submissions this builds on

Builds directly on the problem statement and baseline results in Physics Commons Issue #10972.

### Result

Partial progress

### Claim

We establish four exact theorems with a standalone pure-Python exact rational certificate verifier (`286/286` positive checks and `17/17` adversarial negative controls, zero floats):

1. **Theorem 1 (Exact Latent-Variable Single-Gaussian & Even-Odd Decomposition — all $N, k, p, a, \mathbf{m}, \Sigma$).** We prove the exact tower identity $\mathbb{E}_{\mu_a}[\tanh(a\mathbf{q}^\top X + h/2) \mid X_S = x_S] = \tanh(a\mathbf{r}_S^\top x_S + h/2)$ ($\mathbf{r}_S = \Sigma_{SS}^{-1}\mathbf{m}_S$), eliminate the nonlinear $\tanh$ target to show $\arg\min_{U \in \mathcal{V}_k(a)} \mathcal{L}_{\mathrm{FM}}(U; \mu_a) = \arg\min \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}})$ under a single Gaussian $X_+ \sim \mathcal{N}(+a\mathbf{m}, \Sigma)$ with sharp odd-gradient bound $\mathbb{E}_+[\|\nabla v_{\mathrm{odd}}(X_+)\|_2^2] \le \mathcal{J}_a/(4p(1-p))$, and derive the exact even-odd half-space gap formula $\Delta G_{\mathrm{fold}}(U) = \ln(\mathbb{E}_{\nu_a}[e^{+v_{\mathrm{odd}}}]/\mathbb{E}_{\nu_a}[e^{-v_{\mathrm{odd}}}])$ and its $p \to (1/2)^-$ projection limit.
2. **Theorem 2 (Exact Large-Deviation Rate, Full-Ellipse Rigidity, and Unconditional Native-Well Domination Failure for Exact $U_{a,2}^{\mathrm{FM}}$).** For every equicorrelated $(N, k, \rho)$ ($N \ge 3, 2 \le k \le N - 1, \rho \in (-\frac{1}{N-1}, 1), \mathbf{m} = \mathbf{1}_N$), we prove the exact large-deviation exponent $\lim_{a\to\infty}(-a^{-2}\ln\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a)) = c_{\mathrm{ridge}}(k, \rho) = \frac{k}{2(1+(k-1)\rho)}$; the lower bound on the loss uses rigidity on the projections $\pi_S(\Omega_{\pm}^{\eta'})$ (Revision 2). For $k = 2$, we prove full-ellipse rigidity $\tilde{v}_a^{\mathrm{FM}}(y_1, y_2) \to \mp\frac{q_0}{N-1}(y_1 + y_2)$ on $E_{\pm}$ and exponential pointwise constancy of $v_{a,\mathrm{odd}}^{\mathrm{FM}}$ on compacts of $E_+$, yielding an **unconditional proof** that the exact minimizer $U_{a,2}^{\mathrm{FM}}$ has strictly lower energy by $\delta a^2$ at an explicit boundary mixed-sign point $a\mathbf{y}_t \in \partial A$ than at both native wells $\pm a\mathbf{1}_N$ for $N = 3$ ($\rho = -\frac{19}{40}$), $N = 4$ ($\rho \in \{-\frac{3}{10}, -\frac{7}{24}, -\frac{5}{16}\}$, where additionally $|U_{a,2}^{\mathrm{FM}}(+a\mathbf{y}_t) - U_{a,2}^{\mathrm{FM}}(-a\mathbf{y}_t)| = O(e^{-c' a^2}) \to 0$), and $N = 5$ ($\rho = -\frac{11}{48}$).
3. **Theorem 3 (Exact Disproof of $U_{a,2}^{\mathrm{marg}}$ under $q_i m_i > 0$).** We prove $\lim_{a\to\infty}\Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{marg}})/\Delta G_{\mathrm{fold}} = 0$ at $N = 4, k = 2, \rho = -\frac{1}{4}, \mathbf{m} = \mathbf{1}_4$ (and $-\frac{12383}{208100} < 0$ at perturbed $\mathbf{m} = (\frac{21}{20}, 1, 1, 1)^\top$), and exact strict sign-inversion $-\frac{606968890053}{1038087544820} \approx -0.5847 < 0$ at $N = 3, k = 2$ for $\Sigma = [[2,-1,-1],[-1,2,-1],[-1,-1,3]]$, $\mathbf{m} = (1, 2, \frac{1}{20})^\top$.
4. **Theorem 4 (Exact Signed- vs. Nonnegative-Weight Dichotomy for $R_{\mathrm{ridge}}$).** We prove $R_{\mathrm{ridge}} > 1$ strictly for all nonnegative $c_S \ge 0$, and at $N = 4, k = 2$ prove $\inf_c R_{\mathrm{ridge}} = -\infty$ iff the three matching sums are not all equal (certified on tridiagonal $\Sigma_{ij} = \mathbf{1}_{i=j} + \frac{1}{4}\mathbf{1}_{|i-j|=1}$ with explicit signed weight giving $R_{\mathrm{ridge}} = -\frac{775}{399} < -1$).

We also identify the exact remaining open obstruction to closing the full negative answer at $N = 4, k = 2, \rho \in (-\frac{1}{3}, -\frac{1}{5})$: energy-only bounds $\mathcal{L}_{\mathrm{FM}} \asymp e^{-c_{\mathrm{ridge}} a^2}$ cannot control $v_a^{\mathrm{FM}}$ outside $E_+ \cup E_-$, so pointwise elliptic comparison for the nonlocal coupled 2D g-YBG obstacle PDE is needed.

### Checker verdict

`python3 -I -B verify_certificate.py` exited with code `0`: `286/286` positive exact rational checks passed and `17/17` adversarial negative controls rejected (pure Python `int`/`fractions.Fraction`, zero floats). `python3 -I -B -O verify_certificate.py` failed closed with exit code `2`.

### Revision 2

The maintainer correctly observed that the previous lower-bound step of Theorem 2(1) applied the cube lemma to a full-dimensional cube that the enlarged ellipsoids do not contain. That step is replaced by a rigidity lemma on the projections $\pi_S(\Omega_{\pm}^{\eta'})$ for every $2 \le k \le N-1$, so the exact rate remains proved for all such $k$, and the upper bound on the loss is unchanged. See [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/proof.md) and [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/REVISIONS.md).

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91251/REVISIONS.md)

### Sources used

- Physics Commons Issue #10972 (PC-91251): https://github.com/OpenRSI-Foundation/physics-commons/issues/10972 (opened and read in full).

### Tools used

- Python 3 standard library (`fractions.Fraction`, `int`) for `verify_certificate.py`.
- `numpy` and `scipy` in exploratory scratch scripts (`pc91251_work/`) for smooth-basis single-Gaussian 4D variational diagnostics (not used in any certified check).
- RMPR `4.0.0-alpha.5` workflow runtime.

### AI trajectory

Autonomous RMPR 4.0.0-alpha.5 research session: derived the exact latent-variable single-Gaussian and even-odd reduction, used smooth-basis variational probes to localize the $N = 4, k = 2$ equicorrelated zero-gap collapse mechanism, proved the exact large-deviation exponent and full-ellipse rigidity for equicorrelated $k$-body force matching, constructed exact rational witnesses for native-well domination failure of exact $U_{a,2}^{\mathrm{FM}}$ and disproof of $U_{a,2}^{\mathrm{marg}}$ and signed-weight $R_{\mathrm{ridge}}$, and verified all rational claims with a zero-float stdlib certificate checker.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
