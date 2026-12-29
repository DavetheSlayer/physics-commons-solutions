# Results Summary — `PC-90853` (Can a Glass Be a Stable Phase of Matter?)

**Problem:** Physics Commons `PC-90853` (issue `#7060`: *Can a glass be a stable phase of matter?*).  
**Status:** Rigorous partial progress (5 self-contained theorems, revised 2026-12-28 after review, for general translation-invariant finite-range interactions on $S^{\mathbb{Z}^3}$ and for the benchmark 3D $\mathbb{F}_2$-polynomial model $H$; Main Task, Milestone 1, and Milestone 2 remain **OPEN**).

## Proved Theorems

1. **Theorem 1 (Exact Extremal-Decomposition Characterization, Countable-Extremal / Periodic-Orbit No-Go, and Dobrushin Exclusion Ball):**
   - Exact freezing identity $q_f(\mu) = \operatorname{Var}_{\rho_\mu}(\nu \mapsto \nu(f))$ and asymptotic correlation identity $\lim_{|x|\to\infty}(\mu(f\,\tau_x h) - \int \nu(f)\nu(\tau_x h)\,d\rho_\mu(\nu)) = 0$.
   - $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$ is a glass state (G1)–(G3) **if and only if** $(\operatorname{ex}\mathcal{G}(\Phi), \rho_\mu, \tau)$ is **strongly mixing and non-atomic** (the step (G2) $\Rightarrow$ mixing of $\rho_\mu$ was repaired 2026-12-28: $(\Omega, \mu, \tau)$ is mixing by density of local observables, and $\rho_\mu$ is its equivariant factor under $\omega \mapsto \nu_\omega$).
   - **No-Go Obstructions:** If $\operatorname{ex}\mathcal{G}(\Phi)$ is finite or countable, $\Phi$ has **no glass state**; in any glass state, $\rho_\mu(\mathcal{P}_{\mathrm{per}}) = 0$ (zero weight on extremal states with any nonzero period), and $\operatorname{supp}(\rho_\mu)$ is uncountable and perfect.
   - **Universal Birkhoff Balance:** For every local $g$ and $\rho_\mu$-a.e. $\nu$, $\lim_{L\to\infty} |\Lambda_L|^{-1}\sum_{x\in\Lambda_L} \nu(\tau_x g) = \mu(g)$.
   - **Dobrushin Glass-Free Ball:** $\alpha(\Phi) < 1$ excludes glass states in the explicit open ball $\|\Psi\| < \frac{1-\alpha(\Phi)}{M_r - 1}$; for $\beta H$, $\alpha(\beta H) \le 2\tanh(3\beta) + 12\tanh(\beta) < 1$ for all $0 \le \beta \le \frac{1}{18}$.

2. **Theorem 2 (Exact $\mathbb{F}_2$-Algebra, Syzygy-Coprimality, Sharp Defect Isoperimetry, and Haar Mixing of $H$):**
   - $f^* = 1 + x^{-1} + z^{-1}$ and $g^* = 1 + y^{-1} + z^{-1} + z^{-2}$ are irreducible and coprime in the UFD $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, with integral-domain quotient $R/(f^*, g^*) \cong \mathbb{F}_2[z^{\pm 1}, (1+z)^{-1}, (1+z+z^2)^{-1}]$.
   - Every finite syzygy pair $g^* u = f^* v$ has a unique finite $E \in R$ with $(u, v) = (f^* E, g^* E)$ and $E \subset \operatorname{conv}(u) + [0, 1]^3$.
   - **Sharp Isoperimetry:** For every nonempty finite $E \subset \mathbb{Z}^3$, $|f^* E| \ge 3|Y(E)|$, $|g^* E| \ge 3|X(E)|$, and $|f^* E| + |g^* E| \ge 7$, with equality **if and only if** $|E| = 1$ (min 2-spin cost $= 8$, attained at $\{r, r+\hat z\}$).
   - **Haar Mixing:** $z, 1+z, 1+z+z^2$ are three pairwise-distinct irreducibles in $\mathbb{F}_2[z]$, so $(K, \rho_{\mathrm{Haar}}, \tau)$ is strongly mixing and non-atomic, with $\int_K (-1)^{\eta_0}\,d\rho_{\mathrm{Haar}}(\eta) = 0$ (even though all-minus is not in $K$).

3. **Theorem 3 (Exact Syzygy-Contour Polymer Bijection, Explicit Kotecký–Preiss Cluster Expansion, and Certified Glass Phase of $\beta H$):**
   - Exact syzygy-connectivity graph $G_{\mathrm{syz}}$ has degrees $\deg_u = 20$, $\deg_v = 16$ ($\Delta_{\mathrm{syz}} = 20$, max $\ell_\infty$ step $= 2$), giving an exact bijection between spin configurations in any rectangular box $\Lambda$ (with $+1$ boundary) and compatible contour families $\Gamma$ via $E = \triangle_{\gamma \in \Gamma} E(\gamma)$.
   - **Certified Kotecký–Preiss Convergence ($\beta \ge 3$):** With $a = d = \frac{1}{4}$, $\rho \le \frac{1}{3}$ and $\mathrm{KP}_{\mathrm{LHS}} \le \frac{7}{38880} < \frac{1}{4}$.
   - **Certified Magnetization, Exponential Decay & Glass State ($\beta \ge 3$):** $m_*(\beta) = \mu_+(\beta)(\sigma_0) \ge \frac{1238799}{1250000} > \frac{99}{100}$, $|\log \frac{\mu_+(\sigma_A\sigma_B)}{\mu_+(\sigma_A)\mu_+(\sigma_B)}| \le 4|A| \cdot \frac{25529}{116640} e^{-\frac{1}{8}\operatorname{dist}_\infty(A,B)}$ ; $\mu_+(\beta)$ is extremal by Ginibre domination (Theorem 4(a) at $h = 0$; revised 2026-12-28, the decay bound alone does not imply extremality), and $\mu_{\mathrm{glass}}(\beta) = \int_K \mu_\eta(\beta)\,d\rho_{\mathrm{Haar}}(\eta)$ satisfies (G1)–(G3) with $q_{\sigma_0} = m_*(\beta)^2 \ge \frac{1534622962401}{1562500000000} > \frac{9801}{10000}$.

4. **Theorem 4 (Magnetic-Field Destabilization of $\beta H - h \sum_r \sigma_r$):**
   - Self-contained proof of Ginibre's inequality $|\mu(\sigma_A)| \le \mu_+(\beta, h)(\sigma_A)$ (avoiding FKG, which fails for the 3-spin term, `NC05`). Classical: Ginibre (1970); recorded for ferromagnetic abelian systems in Miękisz (1984, Section 2.3). Proved independently of Theorem 3(c)3, which uses it.
   - **Arbitrarily Small $h > 0$ ($\beta \ge 3$):** Every $\mu \in \mathcal{G}_{\mathrm{ti}}(\beta H - h\sum_r \sigma_r)$ satisfies the exact variational pinning $m_*(\beta) \le \mu(\sigma_0) \le m_+(\beta, h) \le 1$, hence $q_{\sigma_0}(\mu) \le 1 - m_*(\beta)^2 \le \frac{27877037599}{1562500000000} < \frac{1}{50}$, and $\mu_{\mathrm{glass}}(\beta)$ has a strict pressure deficit $\ge h m_*(\beta) > 0$.
   - **High-Field Uniqueness:** For every $\beta \ge 0$ and $h \ge 7\beta + \frac{4}{3}$, $\alpha(\beta, h) < 14 e^{-8/3} < 1$, proving unique Gibbs state (no glass state).

5. **Theorem 5 (General Positive-Temperature Variational Face Selection & Freezing-Collapse Theorem):**
   - For any finite-range $\Phi, \Psi$ on $S^{\mathbb{Z}^3}$ and every $\lambda > 0$, every $\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda\Psi)$ satisfies $\mu_\lambda(-A_\Psi) \ge M_\Psi^+(\Phi)$, so all weak-$*$ limit points as $\lambda \downarrow 0$ lie in the exposed face $\mathcal{F}_\Psi(\Phi)$.
   - **Exact Upper Semicontinuity & Freezing Collapse:** $\limsup_{\lambda\downarrow 0} \sup_{\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi+\lambda\Psi)} q_f(\mu_\lambda) \le \sup_{\nu \in \mathcal{F}_\Psi(\Phi)} q_f(\nu)$. Whenever $\mathcal{F}_\Psi(\Phi)$ consists of extremal states, $q_f(\mu_\lambda) \to 0$ uniformly for every local $f$.
   - **Necessary Condition for Uniformly Frozen Glass Stability:** Every finite-range exposed face $\mathcal{F}_\Psi(\Phi)$ must contain a non-extremal Gibbs state with $q_f \ge q_0 > 0$.

## Relation to Prior Theory and What Is New

$H$ is a ferromagnetic abelian lattice system, so its qualitative low-temperature theory is classical: J. Slawny, *Commun. Math. Phys.* **46**, 75–97 (1976); W. Holsztyński and J. Slawny, *Commun. Math. Phys.* **66**, 147–166 (1979); J. Bricmont, J. L. Lebowitz and C.-E. Pfister, *J. Stat. Phys.* **24**, 269–277 (1981); C.-E. Pfister, *Commun. Math. Phys.* **86**, 375–390 (1982); J. Miękisz, Ph.D. thesis, Virginia Tech (1984), http://hdl.handle.net/10919/53530.

- **Classical (not claimed as new):** the gcd/Peierls criterion behind the qualitative part of Theorem 3; extremality and mixing of $\mu_+$ and the Ginibre domination of Theorem 4(a); symmetry averages of $\mu_+$ as the translation-invariant states (of which $\mu_{\mathrm{glass}}$ is an instance); the general facts behind Theorem 1; and Theorem 5(a) (tangent functionals; Israel 1979).
- **New (to our knowledge):** the explicit constants for $H$ (contour geometry, sharp isoperimetry, Kotecký–Preiss margin for all $\beta \ge 3$, $m_*$, $q_{\sigma_0}$, decay rate, Dobrushin and high-field thresholds, field pinning bound) and Theorem 5(b)–(c).

## Verification

- Script: `verify_certificate.py` (pure Python 3 stdlib: `fractions.Fraction`, `sys`; zero floats, zero `math`, refuses `-O` with exit code `2`; deterministic output, no timing).
- Result: `ALL_CHECKS_PASSED` — **17 positive checks + 11/11 negative controls** (recorded byte-exactly in `check_output.txt`). New in the 2026-12-28 revision: `P17` (exact finite-volume Ginibre domination for the actual $H$, used for extremality of $\mu_+$) and `NC11` (pairwise decay does not control events uniformly).

See `REVISIONS.md` for the point-by-point response to the review of issue #7966.
