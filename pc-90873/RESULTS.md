# Results Summary — Physics Commons PC-90873 (Issue #7236)

**Problem:** `PC-90873` (*Do smooth magnetic surfaces survive a generic change of shape?*)  
**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Status:** Partial progress, revised after review (revision 2; 5 self-contained theorems, finite identities certified in exact rational arithmetic; Main Task, Milestone 1, and nonlinear Milestone 2 remain **OPEN**).

## Proved Theorems

1. **Theorem 1 (Flux-Surface Cohomology, Arnold–Hamada Identities, Dual Closed-Orbit Constancy, and Dense Boozer Pfirsch–Schlüter Obstructions):**
   - Proves $[B, J] = 0$ and the exact constant-area-form identity $\omega_c(B, J) = -P'(c) > 0$ on every interior torus $T_c$ for any $(B, p) \in \mathcal{A}(\Omega)$.
   - Proves the exact flux–current period determinant identity $-P'(c) V'(c) = \chi'(c) I_t'(c) - \Phi'(c) I_p'(c) > 0$ and the exact Boozer energy identity $\int_{T_c} |B|^2 \omega_c = 2\pi \Phi'(c)(G(c) + \iota(c)I(c)) > 0$.
   - Proves dual closed-orbit constancy of both $\oint_\gamma \frac{d\ell}{|B|}$ and $\oint_\gamma |B|\, d\ell = \oint_\gamma B^\flat$ on every rational surface $T_c$, yielding the universal Cauchy–Schwarz length bound $L(\gamma)^2 \le (\oint_\gamma |B|\,d\ell)(\oint_\gamma d\ell/|B|) = \operatorname{const}(c)$.
   - Proves the exact Boozer Pfirsch–Schlüter Fourier identity $\frac{\Phi'(c)}{2\pi}(m\iota(c) - n)\hat{\sigma}_{m,-n}(c) = -P'(c)(m G(c) + n I(c))\widehat{(1/|B|^2)}_{m,-n}(c)$, forcing $\widehat{(1/|B|^2)}_{m,-n}(c_*) = 0$ on a dense set of rational surfaces $Q_{\rm rat} \subset (0, 1)$ and quantitative $1/|m\iota(c) - n|$ blow-up otherwise.

2. **Theorem 2 (Cylindrical Newcomb–Suydam Rigidity & Infinite-Codimension Nowhere-Dense Linearized Boundary Obstruction — Unified $C^2$ Liouville–Energy Proof):**
   - Derives the exact self-adjoint cylindrical Newcomb–Suydam ODE $(f_+ \xi')' - g_+ \xi = 0$ with $D_S(r_*) = \frac{-2 p_0'(r_*)}{r_* B_z(r_*)^2 (\iota_0'(r_*)/\iota_0(r_*))^2} > 0$ at every resonant radius $r_* \in (0, a)$ of a mode with $m \neq 0$, $n \neq 0$ (the case $n = 0$, possible when $\iota_0$ vanishes inside, is excluded: there the rigid sideways shift is a smooth non-zero solution).
   - Gives an analyticity-free, unified $C^2$ Liouville–energy proof (via $Z(x) = e^{x/2}\sqrt{1+h_1(x)}\,\xi(r_* + e^{-x})$ and the monotone energy $e^{-C_2 e^{-x}}((Z')^2 + (\frac{3}{4}+D_S)Z^2)$) showing $\xi_{m,n} \equiv 0$ for **all** $D_S > 0$ (both Suydam-stable $0 < D_S \le \frac{1}{4}$ and Suydam-unstable $D_S > \frac{1}{4}$).
   - Deduces that admissible linearized boundary perturbations lie in a closed, infinite-codimension, nowhere-dense subspace of $C^\infty(\mathbb{T}^2)$ (illuminating the linearized mechanism behind Milestone 2).

3. **Theorem 3 (Explicit Real-Analytic Axisymmetric Solov'ev Witness Family in $\mathcal{A}(\Omega)$ with Exact Shear Trichotomy):**
   - Certifies the 5-parameter polynomial flux family $\Psi(R, Z) = \frac{a_1}{8}(R^2 - R_0^2)^2 + \frac{a_2}{2}R_0^2 Z^2$ on $\Omega_\delta = \{\Psi \le \delta\} \in \mathcal{D}$ with exact linear volume $V(c) = \frac{4\pi^2 c}{R_0\sqrt{a_1 a_2}}$ and exact closed-form rotational transform $\iota(c)^2 = \frac{a_1 a_2 R_0^2(R_0^4 - 8c/a_1)}{F_0^2 - 2 a_2 R_0^2 c}$.
   - Establishes the exact global shear trichotomy: $(B, p) \in \mathcal{A}(\Omega_\delta) \iff a_1 a_2 R_0^6 \neq 4 F_0^2$ (negative / positive / identically zero $\iota \equiv 2$ shear).
   - Pure-rational benchmark $(R_0, a_1, a_2, F_0, \delta) = (2, 1, 4, \frac{29}{2}, \frac{7}{8})$: $|B|^2 > \frac{729}{28}$, $\iota(0) = \frac{32}{29}$, $\iota(\frac{7}{8}) = \frac{8}{9}$, exact $\iota = 1$ rational surface at $c_* = \frac{61}{128}$.

4. **Theorem 4 (Fréchet-Topology Analyticity ($\mathbf{\Sigma}^1_1$), Baire-Property Dichotomy, and $C^3$-Bounded Slice Compactness & Hamada Persistence):**
   - Proves $\mathcal{E}$ and every $\mathcal{E}(P_0, \iota_0)$ are continuous projections of $G_\delta$ sets in Polish Fréchet products, hence analytic and endowed with the property of Baire (meagre vs. locally comeagre dichotomy).
   - Decomposes $\mathcal{E} = \bigcup_{M, j, r, s} \mathcal{E}_{M, j, r, s}$ (separate integer $j$ for the pressure interval $[1/j, 1-1/j]$) into countably many $C^3$-bounded slices with $C^2$-precompact witness fibers and proves persistence of Hamada closed-orbit constancy and $\widehat{(1/|B|^2)}_{m,-n}(c_*) = 0$ on rational surfaces with $c_* \in (1/j, 1-1/j)$ of every $C^2$ limit of the slice $\mathcal{E}_{M, j, r, s}$ (not on every interior rational surface of each limit).

5. **Theorem 5 (Exact Shafranov Virial Identity, Quantitative $|B|^2$ Lower Bounds, and Sharpness of Conditions (3) and (4)):**
   - Proves the exact Shafranov virial identity $\int_{\Omega_c}(3(p - P(c)) + \frac{1}{2}|B|^2)\, dV = \frac{1}{2}\int_{T_c} |B|^2 (x\cdot n)\, dS$ and its quantitative $\max_{T_c} |B|^2$ lower bound (certified identically on all 3 Solov'ev branches).
   - Proves exact sharpness of Condition (3) ($P' = 0$ collapses both Pfirsch–Schlüter and Suydam obstructions) and Condition (4) (constant Diophantine $\iota_0$ gives $Q_{\rm rat} = \emptyset$ and explicit Boozer-Sobolev solvability $\|u\|_{H^s} \le \frac{2\pi}{\gamma|\Phi'(c)|}\|\mathcal{J}_B f\|_{H^{s+\tau}}$, certified for $\iota_0 = \frac{\sqrt{5}-1}{2}$ via $|m^2 - mn - n^2| \ge 1$).

## Exact Verification

- **Script:** `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math` imports).
- **Command:** `python3 -I -B verify_certificate.py > check_output.txt`
- **Result:** `ALL_CHECKS_PASSED` (**31 exact positive checks + 12/12 negative controls**; `python3 -O -I -B verify_certificate.py` exits with code `2`).

## Open Targets

- **Main Task:** Prove or disprove that $\mathcal{E}$ is meagre in $\mathcal{D}$ in the $C^\infty$ topology.
- **Milestone 1:** Prove that $\mathcal{E}(P_0, \iota_0)$ is meagre in $\mathcal{D}$ for every fixed admissible pair $(P_0, \iota_0)$.
- **Milestone 2:** Prove that no axisymmetric equilibrium domain $\Omega_0$ lies in $\operatorname{int}(\mathcal{E})$ in $\mathcal{D}$, without assuming smooth or Lipschitz branch dependence.

## Revision 2 (answering maintainer review on physics-commons #7985)

- Theorem 2(3)-(4): the resonant set now requires $n \neq 0$. With $n = 0$ (possible when $\iota_0$ vanishes inside) the rigid sideways shift is a smooth non-zero solution, so the first version was false there; the infinite-codimension conclusion is unchanged for the remaining modes.
- Theorem 4(2)-(3): slices $\mathcal{E}_{M, j, r, s}$ with a separate integer $j$ for the pressure interval; persistence is proved for rational surfaces with $c_* \in (1/j, 1-1/j)$.
- See `REVISIONS.md`.
