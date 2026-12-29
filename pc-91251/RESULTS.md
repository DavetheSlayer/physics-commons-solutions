# Results Summary: PC-91251 (Exact k-Body Variational Force Matching)

**Status:** Certified partial progress (four exact theorems, 286/286 pure-Python exact rational checks + 17/17 adversarial negative controls, zero floats; structural and numerical localization of a negative answer at $N = 4, k = 2$, equicorrelated $\rho \in (-\frac{1}{3}, -\frac{1}{5})$).

## Proved Theorems

1. **Theorem 1 (Exact Latent-Variable Single-Gaussian & Even-Odd Decomposition — all $N, k, p, a, \mathbf{m}, \Sigma$).**
   - Exact non-asymptotic tower identity $\mathbb{E}_{\mu_a}[\tanh(a\mathbf{q}^\top X + h/2) \mid X_S = x_S] = \tanh(a\mathbf{r}_S^\top x_S + h/2)$ ($\mathbf{r}_S = \Sigma_{SS}^{-1}\mathbf{m}_S$) and $\mathbb{E}_+[\mathbf{q}^\top X \mid X_S = x_S] = \mathbf{r}_S^\top x_S + a(\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S)$ with $\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S \ge 0$.
   - Eliminated the nonlinear $\tanh$ target completely: $\arg\min_{U \in \mathcal{V}_k(a)} \mathcal{L}_{\mathrm{FM}}(U; \mu_a) = \arg\min \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}})$ under a single Gaussian $X_+ \sim \mathcal{N}(+a\mathbf{m}, \Sigma)$, with sharp unconditional bound $\mathbb{E}_+[\|\nabla v_{\mathrm{odd}}(X_+)\|_2^2] \le \mathcal{J}_a / (4p(1-p))$.
   - Exact half-space gap identity $\Delta G_{\mathrm{fold}}(U) = \ln(\mathbb{E}_{\nu_a}[e^{+v_{\mathrm{odd}}}]/\mathbb{E}_{\nu_a}[e^{-v_{\mathrm{odd}}}])$ and $p \to (1/2)^-$ projection formula $\mathbb{E}_{\nu_a^{(0)}}[\tilde{\psi}_a]$.

2. **Theorem 2 (Exact Large-Deviation Rate, Full-Ellipse Rigidity, and Unconditional Native-Well Domination Failure for Exact $U_{a,2}^{\mathrm{FM}}$).**
   - Exact large-deviation exponent for every equicorrelated $(N, k, \rho)$ ($N \ge 3, 2 \le k \le N - 1, \rho \in (-\frac{1}{N-1}, 1)$): $\lim_{a\to\infty}(-a^{-2}\ln\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a)) = c_{\mathrm{ridge}}(k, \rho) = \frac{k}{2(1 + (k-1)\rho)}$. Revision 2 replaces the lower-bound step for every $2 \le k \le N-1$ by a rigidity argument on the projections of the enlarged ellipsoids; the upper bound for every such $k$ is unchanged.
   - For $k = 2$, full-ellipse rigidity $\tilde{v}_a^{\mathrm{FM}}(y_1, y_2) \to \mp\frac{q_0}{N-1}(y_1 + y_2)$ uniformly on compacts of $E_{\pm}$ and exponential pointwise constancy of $v_{a,\mathrm{odd}}^{\mathrm{FM}}(a y_1, a y_2)$ on compacts of $E_+$.
   - Unconditional proof that the exact minimizer $U_{a,2}^{\mathrm{FM}}$ has strictly lower energy by $\delta a^2$ at an explicit boundary mixed-sign point $a\mathbf{y}_t \in \partial A$ than at both native wells $\pm a\mathbf{1}_N$ at $N = 3$ ($\rho = -\frac{19}{40}, t = \frac{4}{5}$), $N = 4$ ($\rho \in \{-\frac{3}{10}, -\frac{7}{24}, -\frac{5}{16}\}$, where additionally $|U_{a,2}^{\mathrm{FM}}(+a\mathbf{y}_t) - U_{a,2}^{\mathrm{FM}}(-a\mathbf{y}_t)| = O(e^{-c' a^2}) \to 0$), and $N = 5$ ($\rho = -\frac{11}{48}, t = \frac{9}{20}$).

3. **Theorem 3 (Exact Disproof of the Marginal-Shifted Ridge Trial $U_{a,2}^{\mathrm{marg}}$ under $q_i m_i > 0$).**
   - $N = 4, k = 2, \rho = -\frac{1}{4}, \mathbf{m} = \mathbf{1}_4$: exact limiting half-space gap ratio $= 0 < 1$ (8 dominant wells at $\pm a(5, -\frac{5}{3}, -\frac{5}{3}, -\frac{5}{3})^\top$, energy $-\frac{40}{3}a^2 < -8a^2$). Perturbed $\mathbf{m} = (\frac{21}{20}, 1, 1, 1)^\top$ gives unique interior dominant well in $A$ with strictly negative ratio $-\frac{12383}{208100}$.
   - $N = 3, k = 2$, $\Sigma = [[2,-1,-1],[-1,2,-1],[-1,-1,3]]$, $\mathbf{m} = (1, 2, \frac{1}{20})^\top$: strictly positive alignment ($q_i m_i > 0$) and strictly negative limiting half-space gap ratio $-\frac{606968890053}{1038087544820} \approx -0.5847 < 0$.

4. **Theorem 4 (Exact Signed- vs. Nonnegative-Weight Dichotomy for $R_{\mathrm{ridge}}$).**
   - Strict $R_{\mathrm{ridge}} > 1$ for all nonnegative $c_S \ge 0$ (vector Titu's lemma).
   - Generic $\inf_c R_{\mathrm{ridge}} = -\infty$ at $N = 4, k = 2$ iff the three matching sums are not all equal; certified on tridiagonal $\Sigma_{ij} = \mathbf{1}_{i=j} + \frac{1}{4}\mathbf{1}_{|i-j|=1}$ with explicit signed weight giving $R_{\mathrm{ridge}} = -\frac{775}{399} < -1$.

## Verification

- Script: verify_certificate.py (pure Python stdlib fractions.Fraction / int, zero floats, fails closed with exit code 2 under -O).
- Output (check_output.txt): 286/286 positive exact rational checks passed, 17/17 adversarial negative controls rejected.

## Remaining Open Gap

Closing the full Yes/No question at our $N = 4, k = 2$ equicorrelated candidate ($\rho \in (-\frac{1}{3}, -\frac{1}{5})$) reduces to controlling the nonlocal coupled $2$D g-YBG obstacle PDE for $v_a^{\mathrm{FM}}$ outside $E_+ \cup E_-$, where energy-only bounds $\mathcal{L}_{\mathrm{FM}} = O(a^2 e^{-c_{\mathrm{ridge}} a^2})$ are provably blind.
