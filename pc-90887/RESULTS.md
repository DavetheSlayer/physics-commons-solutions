# PC-90887 Results Summary

**Problem:** Is the pair-density operator $T_\Psi = S''_\Psi - 1$ compact on $L^2(\mathbb{R}^3)$ for every exact $N$-electron molecular Coulombic ground state? (Physics Commons Issue #7726)

**Classification:** `Partial progress` — **Complete unconditional resolution for all $N = 2$ neutral molecules (and positive two-electron ions $\sum_{A=1}^M Z_A > 1$)**, universal symmetric Agmon $\mathcal{H}^2$-decay and weighted $L^p$ ($1 \le p \le 3$) pair-density regularity for all $N \ge 2$, an **Exact Conditional Reduction Theorem** isolating the sharp remaining analytic obstructions for $N \ge 3$, a smooth $\mathcal{H}^\infty$ version (with $\rho_\Psi > 0$ a.e.) of the non-compactness example of Cancès et al. [CDGLLOT26, App. D] for non-ground-state wave functions, and a pointwise pair-density bound for Chandrasekhar radially correlated singlets with an exact characterization of when its constant is attained.

**Revision 2 (2026-12-28):** Theorem 6's sharpness claim is restricted (not true for every singlet) and Theorem 5 is repaired so that $\rho_\Psi > 0$ a.e. holds; see `REVISIONS.md`.

---

## Proved Theorems

1. **Theorem 1 (Spectral Structure, Perron-Frobenius Deflation, and Exact Slater-Determinant Bounds):**
   - For every normalized $\Psi \in \mathcal{H}$ with $\rho_\Psi > 0$ a.e., $-1 \le T_\Psi \le N - 1$ (equivalently $0 \le S''_\Psi \le N$), $v_0 = N^{-1/2}\sqrt{\rho_\Psi}$ is an exact normalized eigenfunction with eigenvalue $N - 1 = \|T_\Psi\|_{L^2\to L^2}$, and $T_\Psi = (N-1)|v_0\rangle\langle v_0| + T_\Psi^\perp$ obeys the exact Pythagorean Hilbert-Schmidt identity $\|T_\Psi\|_{\mathrm{HS}}^2 = (N-1)^2 + \|T_\Psi^\perp\|_{\mathrm{HS}}^2$.
   - For every single collinear Slater determinant with $(N_\uparrow, N_\downarrow)$ spin-orbitals ($N = N_\uparrow + N_\downarrow$), $0 \le k_{\Psi_{\mathrm{SD}}} \le \sqrt{\rho \otimes \rho}$, $\|T_{\Psi_{\mathrm{SD}}}\|_{\mathrm{HS}}^2 \le N^2$, and $\operatorname{rank}(T_{\Psi_{\mathrm{SD}}}) \le N_\uparrow^2 + N_\downarrow^2$ (for closed-shell $N = 2m$, $\operatorname{rank}(T_{\Psi_{\mathrm{SD}}}) \le m^2$, strictly improving the general $K^2 = 4m^2$ bound of Cancès et al. Theorem 3).
2. **Theorem 2 (Universal Symmetric Agmon $\mathcal{H}^2$-Decay and Weighted $L^p$ Pair-Density Regularity for All $N \ge 2$):**
   - For every $N \ge 2$ molecular Coulombic ground state with $\sum_{A=1}^M Z_A > N - 1$ (in particular every neutral molecule), $I_1 = E_0^{\mathrm{ferm}}(N-1) - E_0^{\mathrm{ferm}}(N) > 0$, $\kappa_1 = \sqrt{2 I_1}$, and every $\alpha \in (0, \kappa_1)$:
     $$e^{\alpha\sqrt{1 + \sum_{i=1}^N |\mathbf{r}_i|^2}}\Psi \in \mathcal{H}^2, \qquad e^{\sqrt{2}\alpha(|\mathbf{r}| + |\mathbf{r}'|)}\rho_{2,\Psi}(\mathbf{r},\mathbf{r}') \in L^p(\mathbb{R}^6) \quad \forall p \in [1, 3].$$
   - Unconditionally, for every measurable $\Omega \subset \mathbb{R}^3$ with $\operatorname{ess\,inf}_\Omega \rho_\Psi > 0$, $\mathbf{1}_\Omega T_\Psi \mathbf{1}_\Omega$ is Hilbert-Schmidt.
3. **Theorem 3 (Unconditional Resolution for All $N = 2$ Neutral Molecules and Positive Ions):**
   - For every $N = 2$ molecular Coulombic ground state with $\sum_{A=1}^M Z_A > 1$ (including $\mathrm{He}$, $\mathrm{H}_2$, and all clamped-nuclei neutral 2-electron molecules), $\rho_\Psi > 0$ everywhere on $\mathbb{R}^3$ and satisfies the self-contained Dirichlet-projection / Yukawa-barrier lower bound $\rho_\Psi(\mathbf{r}) \ge c_\varepsilon (1 + |\mathbf{r}|)^{-2} e^{-2(\kappa_1 + \varepsilon)|\mathbf{r}|}$ for every $\varepsilon > 0$.
   - Choosing $\alpha = \frac{4}{5}\kappa_1$ and $\varepsilon = \frac{1}{10}\kappa_1$ satisfies $(\kappa_1 + \varepsilon)^2 = \frac{121}{100}\kappa_1^2 < \frac{128}{100}\kappa_1^2 = 2\alpha^2$ (margin $> \frac{3}{100}\kappa_1$), proving unconditionally that $T_\Psi = S''_\Psi - 1$ is **Hilbert-Schmidt**, hence **compact**, on $L^2(\mathbb{R}^3)$, with $\sigma_{\mathrm{ess}}(S''_\Psi) = \{1\}$, $\ker(S''_\Psi) = \{0\}$, and strictly positive spectral gap $g_S = \min\sigma(S''_\Psi) > 0$.
4. **Theorem 4 (Exact Conditional Reduction Theorem for $N \ge 3$):**
   - For $N \ge 3$, $T_\Psi$ is Hilbert-Schmidt (hence compact) if either (a) $\rho_\Psi(\mathbf{r}) \ge c(1+|\mathbf{r}|)^{-m} e^{-2\beta|\mathbf{r}|}$ a.e. for some $\beta < \sqrt{2}\kappa_1$ (a factor of $\sqrt{2}$ headroom beyond the ionization rate $\kappa_1$), or (b) $e^{-2\sqrt{2}\alpha|\mathbf{r}|}\rho_\Psi^{-1} \in L^r(\mathbb{R}^3)$ for some $\alpha \in (0, \kappa_1)$ and $r \in [3, \infty]$ (tolerating isolated zeros of $\rho_\Psi$ of order $|\mathbf{r}-\mathbf{r}_0|^{2\gamma}$ with $\gamma < 1/2$).
   - Whenever $\rho_\Psi > 0$ everywhere on $\mathbb{R}^3$, $T_\Psi$ is compact if and only if $\lim_{R\to\infty}\|\mathbf{1}_{B_R^c} T_\Psi\|_{L^2\to L^2} = 0$.
5. **Theorem 5 (Smooth $\mathcal{H}^\infty$ Non-Compactness Example with $\rho_\Psi > 0$ a.e.; repaired in Revision 2):**
   - For every $N \ge 2$ and every positive nonincreasing profile $w$, there is $\Psi \in \bigcap_{k\ge 0}\mathcal{H}^k$ with $\rho_\Psi \in C^\infty(\mathbb{R}^3)$, $\rho_\Psi > 0$ a.e. and $\rho_\Psi \le C w(|\mathbf{r}|)$ such that $T_\Psi$ is not compact. The cubes tile $\mathbb{R}^3$ and the orbitals are smooth, positive on the two halves (or $N$ slabs) of each cube and flat on their boundaries (the maintainer's suggested repair).
   - This is a smooth version of [CDGLLOT26, App. D], whose orbitals are indicator functions ($\Psi \notin \mathcal{H}^1$). The tiling, the insensitivity to the weights $p_n$, the $2\times 2$ block (their eq. (313)) and the extension to general $N$ are theirs; only the smoothness is new. The Revision 1 construction (compact bumps in non-tiling cubes) had $\rho_\Psi = 0$ on open sets and is withdrawn.
6. **Theorem 6 (Pointwise Bound for Chandrasekhar Radially Correlated Singlets; sharpness restricted in Revision 2):**
   - (a) The exact identity $(1+2su+u^2)(1+2sv+v^2)-(u+v)^2 = (1-uv)^2 + 2s(u+v)(1+uv) + 4s^2 uv \ge 0$ gives $\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) \le (1 + s^2)\rho_\Psi(\mathbf{r}_1)\rho_\Psi(\mathbf{r}_2)$ and $\|T_\Psi\|_{\mathrm{HS}}^2 \le 4(1 + s^2)^2$, with $s \in (0,1]$.
   - (b) $1+s^2$ is the supremum of the ratio if and only if $\phi_2/\phi_1$ has essential infimum $0$ and essential supremum $\infty$ (e.g. equal-width Gaussians with different centres, which give every $s \in (0,1)$). For identical orbitals ($s=1$) the ratio is identically $1/2$.
   - (c) For the $1s$ pair ($\alpha > \beta$) the exact supremum is $(1+s^2)/(1+2sm+m^2)$ with $m = (\beta/\alpha)^{3/2}$, strictly below $1+s^2$.
   - The Revision 1 claim that the bound is sharp for every such singlet is withdrawn.

---

## Remaining Open Obstructions for $N \ge 3$

By Theorem 4, proving compactness of $T_\Psi$ for neutral molecular Coulombic ground states with $N \ge 3$ reduces to two sharp analytic questions:
1. **(O1) Local positivity / zero-order control:** Ruling out zeros of $\rho_\Psi$ of order $\ge 1$ on compact sets (related to the Fournais-Hoffmann-Ostenhof-Sørensen strict positivity conjecture).
2. **(O2) Asymptotic density lower bound or tail-norm decay:** Proving either an a.e. lower bound $\rho_\Psi(\mathbf{r}) \ge c(1+|\mathbf{r}|)^{-m} e^{-2\beta|\mathbf{r}|}$ with $\beta < \sqrt{2}\kappa_1$, or directly $\lim_{R\to\infty}\|\mathbf{1}_{B_R^c} T_\Psi\|_{L^2\to L^2} = 0$.

---

## Verification Status

- Script: `verify_certificate.py` (pure Python 3 stdlib `int`/`fractions.Fraction`, zero floating-point arithmetic, fail-closed exit code `2` under `-O`).
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result (Revision 2): **25/25 positive certificates passed; 17/17 adversarial negative controls passed; TOTAL 42/42**. New: P21-P23 (Theorem 6(b)-(c)), P24-P25 (repaired Theorem 5), N15-N16 (reject the withdrawn sharpness claim), N17 (rejects the Revision 1 Theorem 5 density, which vanishes on a set of positive measure).
- Fail-closed check: `python3 -O verify_certificate.py` exits with code `2`.
