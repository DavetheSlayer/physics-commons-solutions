# Work Log — `PC-90874` (5D $SU(2)$ Lattice Gauge Theory)

- **Date:** 2026-12-25
- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project path:** `/workspace/yang-mills/rmpr4/pc90874`.

## Chronological Log

1. **Problem intake:** Read `/workspace/yang-mills/rmpr4/pc-90874_problem.md` in full, noting exact definitions of $S_{L,\beta}(U)$, $p(\beta)$, $\mathcal{C}$, $\mathcal{D}$, $m(\beta)$, Milestones 1–2, and prior baselines [1–21].
2. **RMPR 4 initialization:** Initialized and activated `/workspace/yang-mills/rmpr4/pc90874` under `4.0.0-alpha.5` (`source_policy: literature_enabled`).
3. **Derivation of Theorem 1 (Strong-coupling Kotecký–Preiss region):**
   - Computed exact 5D face-link incidence ($8$ $1\times 1$ plaquettes + $16$ $2\times 2$ squares $= 24$ faces/link) and exact diameter-perimeter identity $\mathrm{diam}(f) = \frac{1}{2}|\partial f|$.
   - Proved link-weighted Kotecký–Preiss condition via rooted BFS spanning trees with $\alpha = \frac{1}{64}, \delta = \frac{1}{16}$, certifying $\mathcal{P}_{\mathrm{KP}} = \{28|\beta_f| + \frac{56}{3}|\beta_a| + 90|\beta_2| < \frac{1}{64}\} \subset \mathrm{int}(\mathcal{C})$ with $m(\beta) \ge \frac{1}{8}$ and $|\langle W_{R\times T}\rangle| \le \frac{11}{10} e^{-\frac{3}{32}RT}$ via $\mathbb{Z}_2$ homology and $R+T \le RT+1$.
4. **Derivation of Theorem 2 (Symmetries & 32-sublattice decoupling):**
   - Proved exact finite-$L$ checkerboard involution $p_L(-\beta_f,\beta_a,\beta_2) = p_L(\beta_f,\beta_a,\beta_2) + 20\beta_f$ and hyperplane flip $\tau_{(x,\mu)} = -1$ on $\{\mu=1, x_2=0\}$ showing $\{\beta_f=0\} \cap \mathcal{D} = \emptyset$.
   - Proved exact independence of all 32 open-boundary sublattices via Fubini + left-invariance of Haar measure on composite links $V_k = U_k U_{k+1}$, giving $|p_L(0,0,\beta_2) - p_{L/2}(\beta_2,0,0)| \le \frac{160|\beta_2|}{L}$ and $p(0,0,\beta_2) = p(\beta_2,0,0)$.
5. **Derivation of Theorem 3 (Exact RP domain):**
   - Proved site-RP holds on the full half-space $\{\beta_2 \ge 0\}$ (arbitrary $\beta_f, \beta_a \in \mathbb{R}$) via absence of crossing $1\times 1$ plaquettes and Peter–Weyl positivity of $\tilde{c}_j(\beta_2) = 2I_{2j+1}(\beta_2)/\beta_2 > 0$.
   - Proved sharp failure of site-RP for all $\beta_2 < 0$ at $(0,0,\beta_2)$ using strict monotonicity of $\beta_2 \mapsto \langle \frac{1}{2}\mathrm{Tr}\,U_q\rangle_{L,(0,0,\beta_2)}$, and failure of link-RP for $\beta_2 \ne 0$ and on $\{\beta_f < 0, \beta_2 = 0\} \cup \{\beta_f = 0, \beta_a < 0, \beta_2 = 0\}$.
6. **Derivation of Theorem 4 (Classical stability & non-perturbative pinning):**
   - Computed exact Fourier Hessian kernel $\omega_{\mu\nu}(k;\beta) = \beta_f + \frac{8}{3}\beta_a + 16\beta_2\cos^2(k_\mu/2)\cos^2(k_\nu/2)$, establishing linear stability iff $\beta_f + \frac{8}{3}\beta_a \ge 0$ and $4/g^2 \ge 0$, instability threshold $L \ge 6$ at $(2,0,-0.22)$, and exact rational witness $e_{\mathrm{ab}}(\cos\theta=\frac{9}{10}) = -\frac{4429}{62500} < 0$.
   - Constructed exact period-2 staggered abelian flux $U^{(\theta_*)}$ with $x_p = \cos\theta_*$ and $U_q = I$ everywhere on $\Lambda_L$, proving exact classical minimality on $\{\beta_a < 0, |\beta_f| \le \frac{8}{3}|\beta_a|, \beta_2 \ge 0\}$ and a uniform Gibbs-variational pinning bound $\langle(x_p - \frac{3\beta_f}{8|\beta_a|})^2\rangle_{L,\beta} \le \frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|}$.
7. **Derivation of Theorem 5 & Exact-Rational Certification:**
   - Built `verify_certificate.py` (68 positive checks + 10 negative controls, zero floats). First test caught a test point `(1/5000, -1/4000, -1/15000)` that lay slightly outside $\mathcal{P}_{\mathrm{KP}}$ (`0.01627 > 0.015625`); replaced with interior point `(1/6000, -1/5000, -1/20000)`. All 68 positive checks and 10 negative controls pass in `0.096s`; `-O` exits with code `2`.

## 2026-12-28: Revision answering the maintainer review (issue #7959)

- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`): a hostile verification and repair pass. The per-point audit is kept with the working copy.
- **Point 1 (Theorem 3(3), $\beta_2 \ne 0$):** confirmed that the old argument was wrong ($\theta_{\mathrm{link}}$ maps the crossing square $x_1 \in \{0,1,2\}$ to the crossing square $x_1 \in \{-1,0,1\}$). Made the temporal-gauge link-RP convention explicit. Proved failure for every $\beta$ with $\beta_2 \ne 0$ and every even $L \ge 4$ with a two-configuration kernel test that varies the layer-1 link $a$ and the $1 \to 2$ link $b$. Closed form $Q = \frac{4u}{1+u^2}[-\sigma\beta_2 - u\beta_2 - u\beta_f - \frac{8}{3}\frac{u\beta_a}{1+u^2}]$, checked by exact face enumeration for $L = 4, 6, 8$.
- **Point 2 (Theorem 1, Step 6):** confirmed both omissions: the ratios must exclude polymers touching $E(B_i)$, and the overlapping or cross-touching pairs were missing. Rewrote Step 6 as $\langle f;g\rangle = T_C + T_{\mathrm{good}} + T_{\mathrm{bad}}$ and bounded each term. New $K_r = 3(65/64)^{10(r-1)r^4} e^{10(r-1)r^4/32} \le 3e^{15(r-1)r^4/32}$; the rate $\frac{1}{8}$ is unchanged. The identity is checked exactly on a toy polymer model.
- **Self-found (Step 5):** the same ratio omission occurred in the area-law step. Corrected bound $|\langle W_{R\times T}\rangle| \le \frac{11}{10}e^{-RT/16}$ (was $e^{-3RT/32}$).
- **Verifier:** 97 positive checks and 14 negative controls. The output is deterministic (no timing). `check_output.txt` was regenerated and is byte-identical on rerun; `python3 -O` exits 2. See `REVISIONS.md`.
