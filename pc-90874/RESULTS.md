# Results Summary — `PC-90874` (5D $SU(2)$ Lattice Gauge Theory)

**Result type:** Rigorous partial result (Theorems 1–5 proved unconditionally for the exact 3-parameter action on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^5$, all even $L \ge 4$).

| Theorem | Main Rigorous Result | Key Certified Constants / Identities |
|---|---|---|
| **Theorem 1** | Certified 3-parameter strong-coupling confinement & analyticity region $\mathcal{P}_{\mathrm{KP}} \subset \mathrm{int}(\mathcal{C})$ (covering $\beta_a < 0, \beta_2 < 0$) | $28|\beta_f| + \frac{56}{3}|\beta_a| + 90|\beta_2| < \frac{1}{64}$; $m(\beta) \ge \frac{1}{8}$ with $K_r = 3(\frac{65}{64})^{10(r-1)r^4} e^{10(r-1)r^4/32} \le 3e^{15(r-1)r^4/32}$; $|\langle W_{R\times T}\rangle_{L,\beta}| \le \frac{11}{10} e^{-\frac{1}{16}RT}$ uniformly in even $L \ge 4$ |
| **Theorem 2** | Exact $\beta_f \mapsto -\beta_f$ checkerboard involution, $\mathbb{Z}_2$ hyperplane vanishing on $\{\beta_f = 0\}$, and 32-sublattice decoupling | $p(-\beta_f,\beta_a,\beta_2) = p(\beta_f,\beta_a,\beta_2) + 20\beta_f$; $\{\beta_f = 0\} \cap \mathcal{D} = \emptyset$; $|p_L(0,0,\beta_2) - p_{L/2}(\beta_2,0,0)| \le \frac{160|\beta_2|}{L} \implies p(0,0,\beta_2) = p(\beta_2,0,0)$ |
| **Theorem 3** | Exact reflection-positivity domain | Site-RP holds on the **entire** half-space $\{\beta_2 \ge 0\}$ (including all $\beta_a < 0, \beta_f < 0$) and fails for all $\beta_2 < 0$ at $\beta_f=\beta_a=0$; link-RP (crossing-link temporal gauge) fails at every $\beta$ with $\beta_2 \ne 0$ (explicit two-configuration test, all even $L \ge 4$) and on $\{\beta_f < 0, \beta_2 = 0\} \cup \{\beta_f = 0, \beta_a < 0, \beta_2 = 0\}$ |
| **Theorem 4** | Exact $U = I$ Hessian stability boundary, exact staggered abelian ground state $U^{(\theta_*)}$, and non-perturbative kinematic pinning as $\beta_a \to -\infty$ | Linear stability for all even $L \ge 4$ iff $\beta_f + \frac{8}{3}\beta_a \ge 0$ and $4/g^2 \ge 0$; at $(2,0,-\frac{11}{50})$, unstable for all even $L \ge 6$ and $e_{\mathrm{ab}}(\cos\theta=\frac{9}{10}) = -\frac{4429}{62500} < 0$; $\langle(x_p - \frac{3\beta_f}{8|\beta_a|})^2\rangle_{L,\beta} \le \frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|}$ |
| **Theorem 5** | Global Lipschitz gradient box and structural constraints on any ball $O$ solving `PC-90874` | $\partial p(\beta) \subseteq [-20,0] \times [-\frac{40}{3},0] \times [-20,0]$; $p \in C^1(O)$; Milestone 2 non-differentiability at $\beta_f^*$ excludes all four points $(\pm\beta_f^*,0,0), (0,0,\pm\beta_f^*)$ from $O$ |

## Verification

- **Verifier:** `verify_certificate.py` (pure Python 3 stdlib, `fractions.Fraction` only, zero floats, zero `math`).
- **Normal run (`python3 -I -B verify_certificate.py`):** **97 positive checks passed, 14 negative controls passed** (`ALL_CHECKS_PASSED`; output is deterministic and `check_output.txt` is byte-reproducible).
- **Optimized-mode refusal (`python3 -O -I -B verify_certificate.py`):** exits with code `2`.

## Revision 2026-12-28

Revised in response to the maintainer review on issue #7959; see `REVISIONS.md`. Theorem 3(3) for $\beta_2 \ne 0$ now has an explicit proof (the earlier non-invariance argument was wrong); Theorem 1 Step 6 uses a corrected polymer expansion, giving the larger constant $K_r$ above with the same rate $\frac{1}{8}$; the same correction in Step 5 changes the area-law rate from $\frac{3}{32}$ to $\frac{1}{16}$.
