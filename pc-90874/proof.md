# Exact Strong-Coupling Confinement, Reflection-Positivity Domain, Sublattice Decoupling, and Classical/Kinematic Pinning in 5D $SU(2)$ Lattice Gauge Theory (`PC-90874`)

**Problem:** Physics Commons `PC-90874` (*Does $SU(2)$ lattice gauge theory in five dimensions have a continuous transition between confinement and the Coulomb phase? Prove or disprove it in a three-parameter family*).  
**Status:** Rigorous partial result (Theorems 1–5 proved unconditionally for the exact 3-parameter action on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^5$ for all even $L \ge 4$; all rational/combinatorial certificates verified in `verify_certificate.py` with zero floats).

---

## 0. Model, Conventions, and Scope

Let $L \ge 4$ be even and $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^5$. Each oriented nearest-neighbour link $\ell = (x, x + \hat{\mu})$ ($\mu \in \{1, 2, 3, 4, 5\}$) carries $U_\ell \in SU(2)$ with $U_{-\ell} = U_\ell^{-1}$. Write $\mathrm{Tr}$ for the trace in the 2-dimensional fundamental representation, $x(U) := \tfrac{1}{2}\mathrm{Tr}\,U \in [-1, 1]$, and $\mathrm{Tr}_a(U) := (\mathrm{Tr}\,U)^2 - 1$ for the 3-dimensional adjoint trace, so that
$$\frac{1}{3}\mathrm{Tr}_a(U) = \frac{4x(U)^2 - 1}{3} \in \left[-\frac{1}{3}, 1\right].$$
For $\beta = (\beta_f, \beta_a, \beta_2) \in \mathbb{R}^3$, the exact `PC-90874` action is
$$S_{L,\beta}(U) = \sum_{p \in \mathcal{P}_1} \left[\beta_f\bigl(1 - \tfrac{1}{2}\mathrm{Tr}\,U_p\bigr) + \beta_a\bigl(1 - \tfrac{1}{3}\mathrm{Tr}_a U_p\bigr)\right] + \beta_2 \sum_{q \in \mathcal{P}_2} \bigl(1 - \tfrac{1}{2}\mathrm{Tr}\,U_q\bigr),$$
where $\mathcal{P}_1$ is the set of $10L^5$ unoriented $1\times 1$ squares and $\mathcal{P}_2$ is the set of $10L^5$ unoriented planar $2\times 2$ squares on $\Lambda_L$, each taken once. Let $\langle \cdot \rangle_{L,\beta}$ be the expectation with weight $Z_{L,\beta}^{-1} e^{-S_{L,\beta}(U)}$ against the product of normalised Haar measures $\prod_\ell dU_\ell$ over the $5L^5$ unoriented links, $p_L(\beta) := L^{-5}\log Z_{L,\beta}$, and $p(\beta) := \lim_{L\to\infty,\, L\text{ even}} p_L(\beta)$. Let $\mathcal{C}, \mathcal{D} \subset \mathbb{R}^3$ be the confining and deconfined sets defined in `PC-90874`, and $m(\beta) \in (0, \infty]$ the mass gap on $\mathcal{C}$.

### Attribution of Prior Results vs. New Results

- **Known background (cited in `PC-90874`):** Osterwalder–Seiler [8] established strong-coupling convergence and area law for $1\times 1$ plaquette actions; Florio–Lopes–Matos–Penedones [1] and Kawai–Nio–Okamoto [2] simulated the $\beta_2 = 0$ and $\beta_a = 0$ planes and noted the shrinking latent heat as $\beta_a \to -\infty$ and the negative bare coupling near $(\beta_f, \beta_2) \approx (2, -0.22)$; the `PC-90874` problem statement noted qualitatively the $\beta_f \mapsto -\beta_f$ symmetry, the $\beta_f = 0$ hyperplane flip, the infinite-volume 32-sublattice structure at $\beta_f = \beta_a = 0$, the kinematic pinning $x_p \approx 3\beta_f/(8|\beta_a|)$, and that $U = I$ is not a classical minimum when $4/g^2 < 0$.
- **New rigorous contributions proved here:**
  1. **Theorem 1:** Explicit, exact-rational-certified 3-parameter strong-coupling polyhedron $\mathcal{P}_{\mathrm{KP}} \subset \mathrm{int}(\mathcal{C})$ (covering negative $\beta_a < 0$ and $\beta_2 < 0$) with self-contained Kotecký–Preiss proof of real-analyticity of $p(\beta)$, uniform mass gap $m(\beta) \ge \frac{1}{8}$, and uniform area law $|\langle W_{R\times T}\rangle_{L,\beta}| \le \frac{11}{10} e^{-\frac{3}{32}RT}$ for all even $L \ge 4$ and $1 \le R, T \le L/2$.
  2. **Theorem 2:** Exact finite-$L$ proofs of the checkerboard involution $p(-\beta_f, \beta_a, \beta_2) = p(\beta_f, \beta_a, \beta_2) + 20\beta_f$, the hyperplane center-symmetry vanishing $\langle W_{R\times T}\rangle_{L,(0,\beta_a,\beta_2)} = 0$ whenever $R$ or $T$ is odd ($\{\beta_f = 0\} \cap \mathcal{D} = \emptyset$), and the exact thermodynamic pressure identity $p(0, 0, \beta_2) = p(\beta_2, 0, 0)$ with explicit $O(L^{-1})$ finite-size rate $\frac{160|\beta_2|}{L}$.
  3. **Theorem 3:** Exact determination of the site-reflection-positivity domain: site-RP holds on the entire half-space $\{\beta_2 \ge 0\}$ (including all $\beta_a < 0$ and $\beta_f < 0$), and fails for every $\beta_2 < 0$ on the line $\beta_f = \beta_a = 0$ (for every even $L \ge 4$); link-RP fails whenever $\beta_2 \ne 0$ (geometric non-invariance of crossing $2\times 2$ squares) and on $\{\beta_f < 0, \beta_2 = 0\} \cup \{\beta_f = 0, \beta_a < 0, \beta_2 = 0\}$.
  4. **Theorem 4:** (A) Exact lattice Hessian dispersion kernel at $U = I$, proving $U = I$ is linearly stable for all even $L \ge 4$ if and only if both $\beta_f + \frac{8}{3}\beta_a \ge 0$ and $4/g^2 = \beta_f + \frac{8}{3}\beta_a + 16\beta_2 \ge 0$, with exact instability threshold $L \ge 6$ and rational negative-action witness $e_{\mathrm{ab}} = -\frac{4429}{62500} < 0$ at $(2, 0, -0.22)$; (B) Explicit period-2 staggered abelian flux $U^{(\theta_*)}$ achieving exact global classical minimum on $\{\beta_a < 0, |\beta_f| \le \frac{8}{3}|\beta_a|, \beta_2 \ge 0\}$ and a Gibbs-variational proof of the uniform non-perturbative kinematic pinning bound $\langle (x_p - \frac{3\beta_f}{8|\beta_a|})^2\rangle_{L,\beta} \le \frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|}$ for all even $L \ge 4$, $\beta_a \le -1$, $|\beta_f| \le \frac{8}{3}|\beta_a|$, $\beta_2 \in \mathbb{R}$.
  5. **Theorem 5:** Exact global Lipschitz gradient box $[-20, 0] \times [-\frac{40}{3}, 0] \times [-20, 0]$ for $p(\beta)$ and synthesis of structural constraints on any open ball $O \subset \mathbb{R}^3$ satisfying Conditions 1–3 of `PC-90874`.

---

## 1. Theorem 1: Certified 3-Parameter Strong-Coupling Analyticity, Mass Gap, and Area Law

### Statement

**Theorem 1.** *Let $\mathcal{P}_{\mathrm{KP}} \subset \mathbb{R}^3$ be the open weighted $\ell_1$-polyhedron*
$$\mathcal{P}_{\mathrm{KP}} := \left\{ (\beta_f, \beta_a, \beta_2) \in \mathbb{R}^3 \;:\; 28|\beta_f| + \frac{56}{3}|\beta_a| + 90|\beta_2| < \frac{1}{64} \right\}.$$
*Then $\mathcal{P}_{\mathrm{KP}} \subset \mathrm{int}(\mathcal{C})$. Specifically, for every $\beta \in \mathcal{P}_{\mathrm{KP}}$:*
1. *(Analyticity)* $p(\beta)$ *is real-analytic on $\mathcal{P}_{\mathrm{KP}}$.*
2. *(Uniform area law)* *For every even $L \ge 4$ and all integers $1 \le R, T \le L/2$,*
   $$\bigl|\langle W_{R\times T}\rangle_{L,\beta}\bigr| \le \frac{11}{10}\, e^{-\frac{3}{32} R T}.$$
3. *(Uniform mass gap)* *For every even $L \ge 4$, every integer $2 \le r \le L/2$, all cubes $B_1, B_2 \subset \Lambda_L$ of side $r$, and all bounded measurable functions $f$ of links in $B_1$ and $g$ of links in $B_2$,*
   $$\bigl|\langle f; g\rangle_{L,\beta}\bigr| \le 2\left(\frac{65}{64}\right)^{10(r-1)r^4} \|f\|_\infty \|g\|_\infty\, e^{-\frac{1}{8}\, d(B_1, B_2)}.$$
   *In particular, $m(\beta) \ge \frac{1}{8}$ on all of $\mathcal{P}_{\mathrm{KP}}$.*

### Proof

**Step 1 (Zero-mean Mayer expansion and fluctuation bounds).**  
For $p \in \mathcal{P}_1$ and $q \in \mathcal{P}_2$, set
$$h_1(U) := \beta_f \cdot \tfrac{1}{2}\mathrm{Tr}\,U + \beta_a \cdot \tfrac{1}{3}\mathrm{Tr}_a U, \qquad h_2(U) := \beta_2 \cdot \tfrac{1}{2}\mathrm{Tr}\,U,$$
$$c_0(\beta_f, \beta_a) := \int_{SU(2)} e^{h_1(U)}\,dU, \qquad \tilde{c}_0(\beta_2) := \int_{SU(2)} e^{h_2(U)}\,dU.$$
Define the normalised zero-mean fluctuations
$$\rho_p(U_p) := \frac{e^{h_1(U_p)}}{c_0(\beta_f, \beta_a)} - 1, \qquad \rho_q(U_q) := \frac{e^{h_2(U_q)}}{\tilde{c}_0(\beta_2)} - 1.$$
By Peter–Weyl orthogonality, $\int_{SU(2)} \tfrac{1}{2}\mathrm{Tr}\,U\,dU = 0$ and $\int_{SU(2)} \tfrac{1}{3}\mathrm{Tr}_a U\,dU = 0$, so $\int \rho_p(U)\,dU = \int \rho_q(U)\,dU = 0$. Since $x(U) \in [-1, 1]$ and $\tfrac{1}{3}\mathrm{Tr}_a(U) = \frac{4x^2-1}{3} \in [-\tfrac{1}{3}, 1]$, the oscillations $\Delta_i := \max h_i - \min h_i$ satisfy
$$\Delta_1 \le 2|\beta_f| + \frac{4}{3}|\beta_a|, \qquad \Delta_2 = 2|\beta_2|.$$
For any bounded measurable $h$ with oscillation $\le \Delta$, $e^{\min h} \le \mathbb{E}[e^h] \le e^{\max h}$ implies $e^{-\Delta} \le e^h / \mathbb{E}[e^h] \le e^\Delta$, whence
$$\|\rho_p\|_\infty \le e^{\Delta_1} - 1 =: \varepsilon_1, \qquad \|\rho_q\|_\infty \le e^{\Delta_2} - 1 =: \varepsilon_2.$$
Factoring out the non-zero prefactor $e^{-10L^5(\beta_f+\beta_a+\beta_2)} c_0^{10L^5} \tilde{c}_0^{10L^5}$ (which is real-analytic and strictly positive on all of $\mathbb{R}^3$), the normalised partition function is
$$\widetilde{Z}_{L,\beta} = \int \prod_{f \in \mathcal{F}} \bigl(1 + \rho_f(U_f)\bigr)\prod_\ell dU_\ell, \qquad \mathcal{F} := \mathcal{P}_1 \sqcup \mathcal{P}_2.$$

**Step 2 (Polymer representation and 5D incidence counts).**  
For $f \in \mathcal{F}$, let $\partial f$ be its boundary link set ($|\partial p| = 4$ for $p \in \mathcal{P}_1$, $|\partial q| = 8$ for $q \in \mathcal{P}_2$). Two faces $f, f' \in \mathcal{F}$ are adjacent if $\partial f \cap \partial f' \ne \emptyset$. In $d = 5$ dimensions, each link $\ell$ lies in $2(d-1) = 8$ plaquettes of $\mathcal{P}_1$ and $2(d-1) \cdot 2 = 16$ squares of $\mathcal{P}_2$ (double-counting check: $10L^5 \cdot 4 / (5L^5) = 8$ and $10L^5 \cdot 8 / (5L^5) = 16$), for a total incidence of $24$ faces per link.

Expanding $\prod_{f \in \mathcal{F}}(1 + \rho_f) = \sum_{X \subseteq \mathcal{F}} \prod_{f \in X} \rho_f$ and decomposing each $X$ into link-connected components (polymers) $\gamma_1, \dots, \gamma_k \in \Gamma$, disjointness of $\partial\gamma_i$ yields exact factorisation:
$$\widetilde{Z}_{L,\beta} = \sum_{\{\gamma_1,\dots,\gamma_k\}\text{ compatible}} \prod_{i=1}^k z(\gamma_i), \qquad z(\gamma) := \int \prod_{f \in \gamma} \rho_f(U_f) \prod_{\ell \in \partial\gamma} dU_\ell,$$
where $\gamma \not\sim \gamma'$ iff $\partial\gamma \cap \partial\gamma' \ne \emptyset$. Clearly $|z(\gamma)| \le \prod_{f \in \gamma} \|\rho_f\|_\infty \le \varepsilon_1^{|\gamma \cap \mathcal{P}_1|} \varepsilon_2^{|\gamma \cap \mathcal{P}_2|}$.

**Step 3 (Link-weighted Kotecký–Preiss verification via rooted trees).**  
Fix $\alpha := \frac{1}{64}$ and $\delta := \frac{1}{16}$. For each polymer $\gamma \in \Gamma$, define additive weights
$$a(\gamma) := \alpha \sum_{f \in \gamma} |\partial f|, \qquad d(\gamma) := \delta \sum_{f \in \gamma} |\partial f|.$$
Set $w_1 := \varepsilon_1 e^{4(3\alpha+\delta)}$ and $w_2 := \varepsilon_2 e^{8(3\alpha+\delta)}$, and define recursively $T_1^{(0)} = T_2^{(0)} = 0$ and
$$T_1^{(n+1)} := w_1 \Bigl((1 + T_1^{(n)})^8 (1 + T_2^{(n)})^{16}\Bigr)^4, \qquad T_2^{(n+1)} := w_2 \Bigl((1 + T_1^{(n)})^8 (1 + T_2^{(n)})^{16}\Bigr)^8.$$
We claim that if
$$8 w_1 e^{4\alpha} + 16 w_2 e^{8\alpha} = 8\varepsilon_1 e^{4(4\alpha+\delta)} + 16\varepsilon_2 e^{8(4\alpha+\delta)} \le \alpha, \tag{KP}$$
then $8 T_1^{(n)} + 16 T_2^{(n)} \le \alpha$ for all $n \ge 0$. Indeed, by induction, $1 + x \le e^x$ gives $(1+T_1^{(n)})^8 (1+T_2^{(n)})^{16} \le e^{8T_1^{(n)} + 16T_2^{(n)}} \le e^\alpha$, hence $T_1^{(n+1)} \le w_1 e^{4\alpha}$ and $T_2^{(n+1)} \le w_2 e^{8\alpha}$, so $8T_1^{(n+1)} + 16T_2^{(n+1)} \le \alpha$. By monotone convergence, the limits $T_i = \lim_n T_i^{(n)}$ satisfy $8T_1 + 16T_2 \le \alpha$.

Fix a total order on $\mathcal{F}$. Mapping each finite link-connected $\gamma \ni f_0$ to its breadth-first spanning tree rooted at $f_0$ is injective, and at each link $\ell \in \partial f$ of a node $f$, at most one copy of each of the $8$ incident $1\times 1$ faces and $16$ incident $2\times 2$ faces can appear as a child. Hence
$$\sum_{\gamma \ni f_0} \left(\prod_{f \in \gamma} \|\rho_f\|_\infty\right) e^{3a(\gamma) + d(\gamma)} \le T_{\mathrm{type}(f_0)},$$
and summing over all $f_0$ containing a fixed link $\ell$ gives
$$\sum_{f_0 \ni \ell} \sum_{\gamma \ni f_0} \left(\prod_{f \in \gamma} \|\rho_f\|_\infty\right) e^{3a(\gamma) + d(\gamma)} \le 8T_1 + 16T_2 \le \alpha. \tag{1}$$
Since every $\gamma \not\sim \gamma_0$ contains some $f_0$ sharing a link $\ell \in \partial\gamma_0$, and $|\partial\gamma_0| \le \sum_{f \in \gamma_0} |\partial f|$, summing (1) over $\ell \in \partial\gamma_0$ yields the Kotecký–Preiss criterion (even with $3a(\gamma) + d(\gamma) \ge a(\gamma) + d(\gamma)$):
$$\sum_{\gamma \not\sim \gamma_0} |z(\gamma)| e^{a(\gamma) + d(\gamma)} \le \alpha |\partial\gamma_0| \le a(\gamma_0). \tag{2}$$

**Step 4 (Exact rational certification of (KP) on $\mathcal{P}_{\mathrm{KP}}$).**  
For $x \in [0, 1]$, $\sum_{k \ge 5} \frac{x^k}{k!} \le \frac{x^5}{120} \sum_{j=0}^\infty \frac{1}{6^j} = \frac{x^5}{100}$, so
$$e^x \le \operatorname{exp\_ub}(x) := 1 + x + \frac{x^2}{2} + \frac{x^3}{6} + \frac{x^4}{24} + \frac{x^5}{100}.$$
With $\alpha = \frac{1}{64}$ and $\delta = \frac{1}{16}$, we have $4(4\alpha+\delta) = \frac{1}{2}$ and $8(4\alpha+\delta) = 1$, so
$$8 e^{1/2} \le 8\,\operatorname{exp\_ub}\!\left(\tfrac{1}{2}\right) = \frac{1319}{100}, \qquad 16 e \le 16\,\operatorname{exp\_ub}(1) = \frac{3262}{75}.$$
For any $\beta \in \mathcal{P}_{\mathrm{KP}}$, we have $14\Delta_1 + 45\Delta_2 \le 28|\beta_f| + \frac{56}{3}|\beta_a| + 90|\beta_2| < \frac{1}{64}$, so $\Delta_1 < \frac{1}{896} < \frac{1}{100}$ and $\Delta_2 < \frac{1}{2880} < \frac{1}{100}$. On $[0, \frac{1}{100}]$, $(\operatorname{exp\_ub}(x)-1)/x < \frac{101}{100}$, and exact rational arithmetic (`verify_certificate.py`) verifies
$$\frac{1319}{100}\cdot\frac{101}{100} = \frac{133219}{10000} < 14, \qquad \frac{3262}{75}\cdot\frac{101}{100} = \frac{164731}{3750} < 45.$$
Therefore $8\varepsilon_1 e^{1/2} + 16\varepsilon_2 e < 14\Delta_1 + 45\Delta_2 < \frac{1}{64} = \alpha$, proving (KP) uniformly on $\mathcal{P}_{\mathrm{KP}}$ (and by continuity on a complex polydisc neighbourhood of every $\beta \in \mathcal{P}_{\mathrm{KP}}$, giving real-analyticity of $p(\beta)$ via uniform convergence of the cluster expansion of $L^{-5}\log \widetilde{Z}_{L,\beta}$ as $L \to \infty$ by Kotecký–Preiss [1986]).

**Step 5 (Uniform area law via $\mathbb{Z}_2$ homology).**  
Let $\gamma_{R\times T}$ be a planar $R\times T$ rectangle ($1 \le R, T \le L/2$) in the $(1, 2)$-plane. Expanding $\prod_{f \in \mathcal{F}}(1 + \rho_f) = \sum_X \prod_{f \in X} \rho_f$ in the numerator of $\langle W_{R\times T}\rangle_{L,\beta}$, let $X_{\mathrm{loop}}$ be the union of all link-connected components of $X$ sharing at least one link with $\gamma_{R\times T}$. Factorising the complementary integral over polymers disjoint from $N(X_{\mathrm{loop}}) := \{\gamma : \gamma \not\sim X_{\mathrm{loop}}\}$ gives
$$\langle W_{R\times T}\rangle_{L,\beta} = \sum_{X_{\mathrm{loop}}} \left(\int \tfrac{1}{2}\mathrm{Tr}(U_{\gamma_{R\times T}}) \prod_{f \in X_{\mathrm{loop}}} \rho_f\, dU\right) \frac{\widetilde{Z}(\Gamma \setminus N(X_{\mathrm{loop}}))}{\widetilde{Z}(\Gamma)}.$$
Under the Haar-preserving change of variables $U_\ell \mapsto \sigma_\ell U_\ell$ ($\sigma_\ell \in \{\pm 1\}$), decompose each $\rho_f = \rho_f^+ + \rho_f^-$ into its even and odd parts under $U_f \mapsto -U_f$. A term with odd-face subset $Y \subseteq X_{\mathrm{loop}}$ integrates to zero unless $\prod_{\ell \in \gamma_{R\times T}} \sigma_\ell \prod_{f \in Y} \prod_{\ell \in \partial f} \sigma_\ell = 1$ for all $\sigma : E(\Lambda_L) \to \{\pm 1\}$, i.e., $\partial Y = \gamma_{R\times T}$ as a $\mathbb{Z}_2$ 1-chain. Projecting onto the $(1, 2)$-torus $(\mathbb{Z}/L\mathbb{Z})^2$, the projected mod-2 sum of squares in $Y$ must cover either the interior of the $R\times T$ rectangle (area $RT$) or its complement (area $L^2 - RT \ge 3RT$ since $R, T \le L/2$). Each $p \in \mathcal{P}_1$ covers at most $1$ elementary square and each $q \in \mathcal{P}_2$ covers at most $4$ elementary squares, so every non-vanishing $X_{\mathrm{loop}}$ satisfies
$$|X_{\mathrm{loop}} \cap \mathcal{P}_1| + 4|X_{\mathrm{loop}} \cap \mathcal{P}_2| \ge RT \implies \sum_{f \in X_{\mathrm{loop}}} |\partial f| = 4|X_{\mathrm{loop}} \cap \mathcal{P}_1| + 8|X_{\mathrm{loop}} \cap \mathcal{P}_2| \ge 2RT.$$
Hence $d(X_{\mathrm{loop}}) \ge 2\delta RT$. By the Kotecký–Preiss pinning theorem (Kotecký–Preiss 1986, Theorem 1; Friedli–Velenik, Theorem 5.4), $|\log(\widetilde{Z}(\Gamma \setminus N(X_{\mathrm{loop}})) / \widetilde{Z}(\Gamma))| \le a(X_{\mathrm{loop}})$, so the partition-function ratio has modulus $\le e^{a(X_{\mathrm{loop}})}$. Since $|\tfrac{1}{2}\mathrm{Tr}\,U_{\gamma_{R\times T}}| \le 1$ and each component of $X_{\mathrm{loop}}$ touches at least one of the $2(R+T)$ links of $\gamma_{R\times T}$, (1) yields
$$\bigl|\langle W_{R\times T}\rangle_{L,\beta}\bigr| \le e^{-2\delta RT} \prod_{\ell \in \gamma_{R\times T}} (1 + \alpha) \le e^{2\alpha(R+T) - 2\delta RT}.$$
For all $R, T \ge 1$, $(R-1)(T-1) \ge 0 \implies R + T \le RT + 1$, so
$$\bigl|\langle W_{R\times T}\rangle_{L,\beta}\bigr| \le e^{2\alpha} e^{-2(\delta - \alpha) RT} \le \operatorname{exp\_ub}\!\left(\tfrac{1}{32}\right) e^{-\frac{3}{32}RT} < \frac{11}{10}\, e^{-\frac{3}{32}RT}.$$

**Step 6 (Uniform exponential decay of cube-cube correlations).**  
Let $B_1, B_2$ be cubes of side $r$ ($2 \le r \le L/2$) with $d(B_1, B_2) \ge 1$ (if $d(B_1, B_2) = 0$ the bound is trivial since $|\langle f; g\rangle| \le 2\|f\|_\infty\|g\|_\infty$). Each cube has $|E(B_i)| = 5(r-1)r^4$ links, and $E(B_1) \cap E(B_2) = \emptyset$. Normalise $\|f\|_\infty = \|g\|_\infty = 1$. Expanding $\langle fg\rangle - \langle f\rangle\langle g\rangle$ in polymers touching $E(B_1)$ and $E(B_2)$ yields two classes of terms:
- *Case 1 (Disconnected $X_1, X_2$):* $X_1$ touches $E(B_1)$, $X_2$ touches $E(B_2)$, and no component touches both. The coefficient is
  $$\frac{\widetilde{Z}(\Gamma \setminus N(X_1 \cup X_2))}{\widetilde{Z}(\Gamma)} - \frac{\widetilde{Z}(\Gamma \setminus N(X_1))}{\widetilde{Z}(\Gamma)} \frac{\widetilde{Z}(\Gamma \setminus N(X_2))}{\widetilde{Z}(\Gamma)} = \frac{\widetilde{Z}(\Gamma \setminus N(X_1))}{\widetilde{Z}(\Gamma)} \frac{\widetilde{Z}(\Gamma \setminus N(X_2))}{\widetilde{Z}(\Gamma)} \bigl(e^{\Delta(X_1, X_2)} - 1\bigr),$$
  where $\Delta(X_1, X_2) = \sum_{I:\, \operatorname{supp}(I)\cap N(X_1)\ne\emptyset,\, \operatorname{supp}(I)\cap N(X_2)\ne\emptyset} \phi^T(I) \prod_{\gamma \in I} z(\gamma)$. Every face $f \in \mathcal{F}$ satisfies the exact diameter-perimeter identity $\mathrm{diam}(f) = \frac{1}{2}|\partial f|$ ($\mathrm{diam}(p)=2$, $\mathrm{diam}(q)=4$), so every cluster $I$ connecting $N(X_1)$ to $N(X_2)$ satisfies $\sum_{\gamma \in I} d(\gamma) \ge 2\delta\, d(\partial X_1, \partial X_2)$. By Kotecký–Preiss pinning, $|\Delta(X_1, X_2)| \le a(X_1) e^{-2\delta\, d(\partial X_1, \partial X_2)}$, and $|e^\Delta - 1| \le |\Delta| e^{|\Delta|} \le a(X_1) e^{a(X_1)} e^{-2\delta\, d(\partial X_1, \partial X_2)}$. Using $a(X_1) e^{2a(X_1)} \le e^{3a(X_1)}$ and the triangle inequality $2\delta\, d(B_1, B_2) \le d(X_1) + 2\delta\, d(\partial X_1, \partial X_2) + d(X_2)$, summing over $X_1, X_2$ via (1) gives a bound of $e^{-2\delta\, d(B_1, B_2)} (1+\alpha)^{|E(B_1)|+|E(B_2)|}$.
- *Case 2 (Connected component $\gamma_{12}$ touching both $E(B_1)$ and $E(B_2)$):* Here $d(\gamma_{12}) \ge 2\delta\, d(B_1, B_2)$, so summing via (1) again gives at most $e^{-2\delta\, d(B_1, B_2)} (1+\alpha)^{|E(B_1)|+|E(B_2)|}$.

Adding Cases 1 and 2 yields $|\langle f; g\rangle_{L,\beta}| \le 2(1+\alpha)^{10(r-1)r^4} \|f\|_\infty\|g\|_\infty e^{-2\delta\, d(B_1, B_2)}$ with $\alpha = \frac{1}{64}$ and $2\delta = \frac{1}{8}$. $\square$

---

## 2. Theorem 2: Exact Symmetries, $\{\beta_f = 0\}$ Exclusion, and 32-Sublattice Decoupling

### Statement

**Theorem 2.** *For every even $L \ge 4$ and all $\beta = (\beta_f, \beta_a, \beta_2) \in \mathbb{R}^3$:*
1. *(Exact checkerboard involution)* *Under the link-sign transformation $U_{(x, \mu)} \mapsto \sigma_{(x, \mu)} U_{(x, \mu)}$ with $\sigma_{(x, \mu)} := (-1)^{\sum_{\lambda < \mu} x_\lambda}$,*
   $$p_L(-\beta_f, \beta_a, \beta_2) = p_L(\beta_f, \beta_a, \beta_2) + 20\beta_f, \qquad \langle W_{R\times T}\rangle_{L, (-\beta_f, \beta_a, \beta_2)} = (-1)^{RT} \langle W_{R\times T}\rangle_{L, (\beta_f, \beta_a, \beta_2)}.$$
   *Consequently $p(-\beta_f, \beta_a, \beta_2) = p(\beta_f, \beta_a, \beta_2) + 20\beta_f$, both $\mathcal{C}$ and $\mathcal{D}$ are invariant under $\beta_f \mapsto -\beta_f$, and $m(-\beta_f, \beta_a, \beta_2) = m(\beta_f, \beta_a, \beta_2)$.*
2. *(Exact $\mathbb{Z}_2$ center symmetry on $\{\beta_f = 0\}$)* *For all $(\beta_a, \beta_2) \in \mathbb{R}^2$ and all $1 \le R, T \le L/2$,*
   $$\langle W_{R\times T}\rangle_{L, (0, \beta_a, \beta_2)} = 0 \qquad \text{whenever } R \text{ is odd or } T \text{ is odd}.$$
   *In particular, $\{\beta_f = 0\} \cap \mathcal{D} = \emptyset$.*
3. *(Exact 32-sublattice decoupling and pressure identity)* *For every even $L = 2M \ge 4$ and every $\beta_2 \in \mathbb{R}$,*
   $$\Bigl|p_L(0, 0, \beta_2) - p_M(\beta_2, 0, 0)\Bigr| \le \frac{160|\beta_2|}{L}.$$
   *Taking $L \to \infty$ along multiples of $4$ yields the exact thermodynamic identity*
   $$p(0, 0, \beta_2) = p(\beta_2, 0, 0) \qquad \forall \beta_2 \in \mathbb{R}.$$

### Proof

**(1)** Because $L$ is even, $(-1)^{x_\lambda}$ is well-defined on $\mathbb{Z}/L\mathbb{Z}$. For any $1\times 1$ plaquette $p = (x; \mu, \nu)$ with $\mu < \nu$, the links $(x, \mu)$ and $(x+\hat{\nu}, \mu)$ have identical coordinates $x_\lambda$ for all $\lambda < \mu$ (product $+1$), while $(x, \nu)$ and $(x+\hat{\mu}, \nu)$ differ by $1$ in $x_\mu$ (product $-1$). Hence $U_p \mapsto -U_p$ on every $p \in \mathcal{P}_1$. Every $2\times 2$ square $q$ encloses $4$ elementary plaquettes, so $U_q \mapsto (-1)^4 U_q = U_q$, and $\mathrm{Tr}_a(-U_p) = \mathrm{Tr}_a(U_p)$. Thus
$$(-\beta_f)\bigl(1 - \tfrac{1}{2}\mathrm{Tr}(-U_p)\bigr) = \beta_f\bigl(1 - \tfrac{1}{2}\mathrm{Tr}\,U_p\bigr) - 2\beta_f,$$
and summing over $10L^5$ plaquettes gives $S_{L,(-\beta_f,\beta_a,\beta_2)}(\sigma U) = S_{L,(\beta_f,\beta_a,\beta_2)}(U) - 20 L^5 \beta_f$. Haar-measure invariance gives $p_L(-\beta_f, \beta_a, \beta_2) = p_L(\beta_f, \beta_a, \beta_2) + 20\beta_f$. An $R\times T$ rectangle encloses $RT$ plaquettes, so $W_{R\times T} \mapsto (-1)^{RT} W_{R\times T}$, while every gauge-invariant function $f$ supported in a cube $B$ maps to a gauge-invariant function $\tilde{f}(U) := f(\sigma U)$ supported in the same cube $B$ with $\|\tilde{f}\|_\infty = \|f\|_\infty$, preserving $\mathcal{C}$, $\mathcal{D}$, and $m(\beta)$.

**(2)** Fix a rectangle $\gamma_{R\times T}$ in the $(1, 2)$-plane with $0 \le x_1 \le R$, $0 \le x_2 \le T$ ($1 \le R, T \le L/2$). Define the hyperplane sign flip $\tau_{(x, \mu)} := -1$ if $\mu = 1$ and $x_2 = 0$, and $+1$ otherwise. Every $1\times 1$ adjoint term $\mathrm{Tr}_a(U_p)$ is invariant under all link signs. Every $2\times 2$ square $q$ in the $(1, 2)$-plane either has $2$ boundary links in direction $1$ on $\{x_2 = 0\}$ (product $(-1)^2 = +1$) or $0$ such links; every $2\times 2$ square in a $(1, \lambda)$-plane ($\lambda \ge 3$) has either $4$ or $0$ links on $\{x_2 = 0\}$ (product $+1$); all other $2\times 2$ squares contain no direction-$1$ links. Thus $S_{L,(0,\beta_a,\beta_2)}(\tau U) = S_{L,(0,\beta_a,\beta_2)}(U)$. Meanwhile, since $1 \le T \le L/2 < L$, the bottom edge $\{x_2 = 0\}$ of $\gamma_{R\times T}$ carries $R$ flipped links while the top edge $\{x_2 = T\}$ carries $0$, so $W_{R\times T}(\tau U) = (-1)^R W_{R\times T}(U)$. Hence $\langle W_{R\times T}\rangle_{L,(0,\beta_a,\beta_2)} = 0$ for odd $R$, and by symmetry for odd $T$. Since $\mathcal{D}$ requires $|\langle W_{R\times T}\rangle| \ge K^{-1}e^{-K(R+T)} > 0$ for all $R_0 \le R, T \le L/2$ (including odd $R$), $\{\beta_f = 0\} \cap \mathcal{D} = \emptyset$.

**(3)** Let $L = 2M$ ($M \ge 2$) and identify $\Lambda_L$ with $\{0, \dots, 2M-1\}^5$. Call a $2\times 2$ square $q = (x; \mu, \nu)$ ($\mu < \nu$) *interior* if $0 \le x_\mu \le 2M - 3$ and $0 \le x_\nu \le 2M - 3$. For each coset $a \in \{0, 1\}^5$ (32 cosets), there are exactly $M - 1$ allowed values of $x_\mu \equiv a_\mu \pmod 2$ in $\{0, \dots, 2M-3\}$, $M - 1$ allowed values of $x_\nu \equiv a_\nu \pmod 2$, and $M$ allowed values for each of the 3 remaining coordinates, giving $10(M-1)^2 M^3$ interior squares per coset—combinatorially isomorphic to the open-boundary $M^5$ hypercube $\{0, \dots, M-1\}^5$. The number of dropped (boundary-wrapping) $2\times 2$ squares is
$$N_{\mathrm{drop}}(L) = 10 L^5 - 320 (M-1)^2 M^3 = 40 L^4 - 40 L^3 < 40 L^4.$$
Along each coordinate line of length $2M$, the interior squares use only the $2M - 2$ composite links $V_k := U_k U_{k+1}$ ($0 \le k \le 2M - 3$), never touching $U_{2M-1}$. Conditioned on $U_0$, the map $(U_1, \dots, U_{2M-2}) \mapsto (V_0, \dots, V_{2M-3})$ has unique inverse $U_1 = U_0^{-1}V_0, \dots, U_{2M-2} = U_{2M-3}^{-1}V_{2M-3}$, so by Fubini's theorem and left-invariance of Haar measure, $(V_0, \dots, V_{2M-3})$ are mutually independent Haar-distributed $SU(2)$ variables. In particular, the even-indexed and odd-indexed composite links are independent, so the 32 cosets decouple *exactly* into 32 independent copies of the open-boundary Wilson model $Z_{M, (\beta_2, 0, 0)}^{\mathrm{open}}$ on $\{0, \dots, M-1\}^5$:
$$Z_{L, (0, 0, \beta_2)}^{\mathrm{int}} = \Bigl(Z_{M, (\beta_2, 0, 0)}^{\mathrm{open}}\Bigr)^{32}.$$
Since $0 \le 1 - \tfrac{1}{2}\mathrm{Tr}\,U_q \le 2$, dropping $N_{\mathrm{drop}}(L)$ squares changes $\log Z$ by at most $2|\beta_2| N_{\mathrm{drop}}(L) < 80|\beta_2| L^4$, while comparing $Z_{M,(\beta_2,0,0)}$ to $Z_{M,(\beta_2,0,0)}^{\mathrm{open}}$ drops $10(M^5 - (M-1)^2 M^3) < 20 M^4$ plaquettes, changing $\log Z$ by at most $40|\beta_2| M^4$. Dividing by $L^5 = 32 M^5$ gives
$$\Bigl|p_L(0, 0, \beta_2) - p_M(\beta_2, 0, 0)\Bigr| \le \frac{80|\beta_2|}{L} + \frac{40|\beta_2|}{M} = \frac{160|\beta_2|}{L}.$$
Taking $L = 4k \to \infty$ (so $M = 2k$ is even) yields $p(0, 0, \beta_2) = p(\beta_2, 0, 0)$. $\square$

---

## 3. Theorem 3: Exact Reflection-Positivity Domain

Let $\Pi_{\mathrm{site}} := \{x \in \Lambda_L : x_1 \in \{0, L/2\}\}$ with site reflection $\theta_{\mathrm{site}}(x_1, x_\perp) := (-x_1 \bmod L, x_\perp)$, splitting $\Lambda_L$ into $\Lambda_+ = \{0 \le x_1 \le L/2\}$ and $\Lambda_- = \{L/2 \le x_1 \le L\}$. Let $\Theta F(U) := \overline{F(\theta_{\mathrm{site}} U)}$ on functions $F$ of links in $\Lambda_+$. Similarly, let $\theta_{\mathrm{link}}(x_1, x_\perp) := (1 - x_1 \bmod L, x_\perp)$ be reflection through the link hyperplane $\Pi_{\mathrm{link}}$ midway between $x_1 = 0, 1$ and $x_1 = L/2, L/2+1$.

### Statement

**Theorem 3.** *For every even $L \ge 4$:*
1. *(Exact site-RP half-space)* *For every $(\beta_f, \beta_a, \beta_2) \in \mathbb{R}^3$ with $\beta_2 \ge 0$ (with no sign restriction on $\beta_f$ or $\beta_a$), the measure $\langle \cdot \rangle_{L,\beta}$ is reflection-positive through $\Pi_{\mathrm{site}}$: $\langle F \cdot \Theta F\rangle_{L,\beta} \ge 0$ for every bounded measurable function $F$ of links in $\Lambda_+$. In particular, for all $\beta$ with $\beta_2 \ge 0$, every planar even-sided Wilson loop satisfies $\langle W_{2R \times T}\rangle_{L,\beta} \ge 0$ ($1 \le R \le L/4$, $1 \le T \le L/2$).* 
2. *(Sharp failure of site-RP for $\beta_2 < 0$)* *For every $\beta_2 < 0$, site-reflection positivity fails at $(0, 0, \beta_2)$ for every even $L \ge 4$.*
3. *(Failure of link-RP)* *Link-reflection positivity fails whenever $\beta_2 \ne 0$ (crossing $2\times 2$ squares are not $\theta_{\mathrm{link}}$-invariant), and on the plane $\beta_2 = 0$ it fails on the entire open half-plane $\{\beta_f < 0, \beta_2 = 0\}$ and on the entire negative ray $\{\beta_f = 0, \beta_a < 0, \beta_2 = 0\}$.*

### Proof

**(1)** Every $1\times 1$ plaquette $p \in \mathcal{P}_1$ has vertices with $x_1 \in \{a, a+1\}$, so it lies entirely in $\Lambda_+$, entirely in $\Lambda_-$, or entirely inside $\Pi_{\mathrm{site}}$; **zero** $1\times 1$ plaquettes cross $\Pi_{\mathrm{site}}$. Hence, for arbitrary $(\beta_f, \beta_a) \in \mathbb{R}^2$, the $1\times 1$ Boltzmann factor factorises as $A_+(U)\, \Theta A_+(U)$ with $A_+$ real and supported in $\Lambda_+$ (splitting weights in $\Pi_{\mathrm{site}}$ via $e^{-s_p} = e^{-s_p/2}\Theta(e^{-s_p/2})$).

For $2\times 2$ squares $q \in \mathcal{P}_2$, any $q$ not crossing $\Pi_{\mathrm{site}}$ is absorbed into $A_+\,\Theta A_+$ for any $\beta_2 \in \mathbb{R}$. A $2\times 2$ square $q$ crosses $\Pi_{\mathrm{site}}$ iff its $x_1$-coordinates are $\{-1, 0, 1\}$ or $\{L/2-1, L/2, L/2+1\}$, which is **exactly $\theta_{\mathrm{site}}$-invariant**. Its boundary decomposes into two 4-link halves $\gamma_+ \subset \Lambda_+$ and $\theta_{\mathrm{site}}(\gamma_+) \subset \Lambda_-$ (with no link lying in $\Pi_{\mathrm{site}}$), so $U_q = U_{\gamma_+}\, (\theta_{\mathrm{site}} U_{\gamma_+})^\dagger$. By the Peter–Weyl expansion of $e^{\beta_2 \frac{1}{2}\mathrm{Tr}\,U}$ on $SU(2)$,
$$e^{\beta_2 \frac{1}{2}\mathrm{Tr}\,U_q} = \sum_{j \in \frac{1}{2}\mathbb{Z}_{\ge 0}} d_j\, \tilde{c}_j(\beta_2) \sum_{a,b=1}^{d_j} D^j_{ab}(U_{\gamma_+})\, \Theta\!\left(D^j_{ab}(U_{\gamma_+})\right), \qquad \tilde{c}_j(\beta_2) = \frac{2 I_{2j+1}(\beta_2)}{\beta_2}.$$
For $\beta_2 > 0$, every modified Bessel function $I_{2j+1}(\beta_2) = \sum_{m=0}^\infty \frac{(\beta_2/2)^{2j+1+2m}}{m!(2j+1+m)!}$ is strictly positive, so $\tilde{c}_j(\beta_2) > 0$ for all $j$ (and $\tilde{c}_j(0) = \delta_{j,0} \ge 0$). Expanding the product over all crossing squares $q$ expresses $e^{-S_{L,\beta}}$ as a convergent non-negative linear combination of terms $G_\alpha \cdot \Theta G_\alpha$ with $G_\alpha$ supported in $\Lambda_+$. Integrating over links in $\Lambda_+$ and $\Lambda_-$ (conditioned on links in $\Pi_{\mathrm{site}}$) yields $\langle F \cdot \Theta F\rangle_{L,\beta} = Z_{L,\beta}^{-1} \sum_\alpha c_\alpha \int_{\Pi_{\mathrm{site}}} \bigl|\int_{\Lambda_+ \setminus \Pi_{\mathrm{site}}} F G_\alpha\bigr|^2 \ge 0$. Applying this to the half-rectangle $\gamma_+$ of a $2R \times T$ loop crossing $\Pi_{\mathrm{site}}$ gives $\langle W_{2R\times T}\rangle_{L,\beta} = \frac{1}{2}\sum_{a,b=1}^2 \langle D^{1/2}_{ab}(U_{\gamma_+})\, \Theta D^{1/2}_{ab}(U_{\gamma_+})\rangle_{L,\beta} \ge 0$.

**(2)** Fix $\beta = (0, 0, \beta_2)$ with $\beta_2 < 0$, and let $q_0$ be a $2\times 2$ square crossing $\Pi_{\mathrm{site}}$. By the same identity, site-RP would force $\langle \tfrac{1}{2}\mathrm{Tr}\,U_{q_0}\rangle_{L,(0,0,\beta_2)} \ge 0$. However, $\langle \tfrac{1}{2}\mathrm{Tr}\,U_{q_0}\rangle_{L,(0,0,0)} = 0$, and
$$\frac{d}{d\beta_2} \left\langle \tfrac{1}{2}\mathrm{Tr}\,U_{q_0}\right\rangle_{L,(0,0,\beta_2)} = \frac{1}{10L^5} \operatorname{Var}_{L,(0,0,\beta_2)}\!\left(\sum_{q \in \mathcal{P}_2} \tfrac{1}{2}\mathrm{Tr}\,U_q\right) > 0 \qquad \forall \beta_2 \in \mathbb{R},$$
since $\sum_q \tfrac{1}{2}\mathrm{Tr}\,U_q$ is non-constant on $SU(2)^{5L^5}$. Hence $\langle \tfrac{1}{2}\mathrm{Tr}\,U_{q_0}\rangle_{L,(0,0,\beta_2)} < 0$ for every $\beta_2 < 0$, violating site-RP.

**(3)** Under $\theta_{\mathrm{link}}(x_1) = 1 - x_1 \pmod L$, the crossing $2\times 2$ square with $x_1 \in \{0, 1, 2\}$ maps to $\{1, 0, -1 \bmod L\} \ne \{0, 1, 2\}$, so the $2\times 2$ crossing action is not $\theta_{\mathrm{link}}$-symmetric. On $\{\beta_2 = 0\}$, link-RP in temporal gauge would force $\langle \tfrac{1}{2}\mathrm{Tr}\,U_p\rangle \ge 0$ and $\langle \tfrac{1}{3}\mathrm{Tr}_a U_p\rangle \ge 0$ on crossing plaquettes. Yet $\beta_f \mapsto \langle \tfrac{1}{2}\mathrm{Tr}\,U_p\rangle_{L,(\beta_f,\beta_a,0)}$ is strictly increasing and vanishes at $\beta_f = 0$ (Theorem 2(1)), so it is strictly negative for all $\beta_f < 0, \beta_a \in \mathbb{R}$; similarly $\beta_a \mapsto \langle \tfrac{1}{3}\mathrm{Tr}_a U_p\rangle_{L,(0,\beta_a,0)}$ is strictly increasing and vanishes at $\beta_a = 0$, so it is strictly negative for all $\beta_a < 0$. $\square$

---

## 4. Theorem 4: Exact Classical Stability Boundary, Staggered Abelian Ground State, and Non-Perturbative Kinematic Pinning

### Statement

**Theorem 4.**
1. *(Exact linear-stability boundary of $U = I$)* *For every even $L \ge 4$, the Hessian of $S_{L,\beta}$ at $U = I$ (setting $U_{(x,\mu)} = \exp(i t \sum_{a=1}^3 A_\mu^a(x)\sigma_a/2)$) is diagonal in momentum $k \in \frac{2\pi}{L}(\mathbb{Z}/L\mathbb{Z})^5$:*
   $$\left.\frac{d^2}{dt^2} S_{L,\beta}(e^{itA})\right|_{t=0} = \frac{1}{4L^5} \sum_k \sum_{\mu < \nu} \sum_{a=1}^3 \omega_{\mu\nu}(k; \beta)\, \bigl|\widehat{F}_{\mu\nu}^a(k)\bigr|^2,$$
   *where $\omega_{\mu\nu}(k; \beta) = \beta_f + \frac{8}{3}\beta_a + 16\beta_2 \cos^2(k_\mu/2)\cos^2(k_\nu/2)$. Consequently, $U = I$ has a positive semidefinite Hessian for all even $L \ge 4$ if and only if*
   $$\beta_f + \frac{8}{3}\beta_a \ge 0 \qquad \text{and} \qquad \frac{4}{g^2} = \beta_f + \frac{8}{3}\beta_a + 16\beta_2 \ge 0.$$
   *In particular, at the candidate point $(\beta_f, \beta_a, \beta_2) = (2, 0, -\frac{11}{50})$ of [1], $U = I$ is linearly stable at $L = 4$ ($\omega = \frac{6}{25} > 0$) and linearly unstable for every even $L \ge 6$ ($\omega \le -\frac{16}{25} < 0$), and the constant abelian flux with $\cos\theta = \frac{9}{10}$ achieves strictly negative action density $e_{\mathrm{ab}} = -\frac{4429}{62500} < 0$.*
2. *(Exact staggered abelian ground state and non-perturbative kinematic pinning)* *For every even $L \ge 4$ and every $\theta_* \in [0, \pi]$, the periodic abelian configuration*
   $$U^{(\theta_*)}_{(x, \mu)} := \exp\!\left(i\, \frac{\theta_*}{2} \left(\sum_{\lambda < \mu} (-1)^{x_\lambda}\right)\sigma_3\right) \in SU(2)$$
   *satisfies $\tfrac{1}{2}\mathrm{Tr}\,U^{(\theta_*)}_p = \cos\theta_*$ on every $p \in \mathcal{P}_1$ and $U^{(\theta_*)}_q = I$ on every $q \in \mathcal{P}_2$. Consequently:*
   - *(Exact classical minimum)* *On the wedge $\beta_a < 0$, $|\beta_f| \le \frac{8}{3}|\beta_a|$, $\beta_2 \ge 0$, taking $\cos\theta_* = x_* := \frac{3\beta_f}{8|\beta_a|} \in [-1, 1]$ achieves the exact global minimum of $S_{L,\beta}$ on $\Lambda_L$, with minimum action per site $10(\beta_f + \frac{4}{3}\beta_a - \frac{3\beta_f^2}{16|\beta_a|})$.*
   - *(Uniform non-perturbative pinning & latent-heat bound)* *For every even $L \ge 4$, every $\beta_a \le -1$, every $\beta_f \in \mathbb{R}$ with $|\beta_f| \le \frac{8}{3}|\beta_a|$, and every $\beta_2 \in \mathbb{R}$,*
     $$\left\langle \left(\tfrac{1}{2}\mathrm{Tr}\,U_p - \frac{3\beta_f}{8|\beta_a|}\right)^2 \right\rangle_{L,\beta} \le \frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|}.$$
     *In particular, any jump in the fundamental plaquette expectation $\langle \tfrac{1}{2}\mathrm{Tr}\,U_p\rangle$ across a first-order transition in this region is bounded above by $2\sqrt{\frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|}} \to 0$ as $\beta_a \to -\infty$ (quantitatively proving the kinematic latent-heat suppression noted in [1, 2]).*

### Proof

**(1)** Expanding $U_p = \exp(i t F_{\mu\nu} \cdot \sigma/2 + O(t^2))$ gives $1 - \tfrac{1}{2}\mathrm{Tr}\,U_p = \frac{t^2}{8}|F_{\mu\nu}|^2 + O(t^3)$ and $1 - \tfrac{1}{3}\mathrm{Tr}_a U_p = \frac{t^2}{3}|F_{\mu\nu}|^2 + O(t^3)$. For a $2\times 2$ square $q$, linearised Stokes's theorem gives $F_{\mu\nu}^{(2)}(x) = \sum_{a,b \in \{0,1\}} F_{\mu\nu}(x + a\hat{\mu} + b\hat{\nu})$, whose Fourier transform is $(1 + e^{ik_\mu})(1 + e^{ik_\nu})\widehat{F}_{\mu\nu}(k)$, with squared modulus $16\cos^2(k_\mu/2)\cos^2(k_\nu/2)$. Parseval's identity yields the stated Hessian. Since $\cos^2(k_\mu/2)\cos^2(k_\nu/2) \in [0, 1]$, positivity of both $\beta_f + \frac{8}{3}\beta_a$ and $\beta_f + \frac{8}{3}\beta_a + 16\beta_2$ is sufficient. Necessity follows by testing $k = (\pi, 0, 0, 0, 0)$ (present for all even $L \ge 4$, where $\cos^2(\pi/2) = 0$ and $\widehat{F}_{12}(k) \ne 0$ for $A_2(x) = (-1)^{x_1}$), giving $\omega = \beta_f + \frac{8}{3}\beta_a$, and $k = (\frac{2\pi}{L}, 0, 0, 0, 0)$ with $A_2(x) = \cos(\frac{2\pi x_1}{L})$, giving $\omega = \beta_f + \frac{8}{3}\beta_a + 16\beta_2 \cos^2(\frac{\pi}{L}) \to 4/g^2$ as $L \to \infty$. At $(2, 0, -\frac{11}{50})$, $\omega = 2 - \frac{88}{25}\cos^2(\frac{\pi}{L})$, which equals $\frac{6}{25} > 0$ at $L = 4$ and $-\frac{16}{25} < 0$ at $L = 6$ (and decreases monotonically for all even $L \ge 6$). At $\cos\theta = \frac{9}{10}$, $\cos 2\theta = \frac{31}{50}$, $\cos 4\theta = -\frac{289}{1250}$, and $e_{\mathrm{ab}} = 2(1 - \frac{9}{10}) - \frac{11}{50}(1 + \frac{289}{1250}) = -\frac{4429}{62500} < 0$.

**(2)** Since $L$ is even, $U^{(\theta_*)}$ is $L$-periodic and abelian. For any $1\times 1$ plaquette $p = (x; \mu, \nu)$ ($\mu < \nu$), the phase around $\partial p$ is $\frac{\theta_*}{2}\bigl((-1)^{x_\mu+1} - (-1)^{x_\mu}\bigr) = -(-1)^{x_\mu}\theta_* = \pm\theta_*$, so $\tfrac{1}{2}\mathrm{Tr}\,U^{(\theta_*)}_p = \cos\theta_*$. For any $2\times 2$ square $q = (x; \mu, \nu)$, the sum of the 4 enclosed plaquette phases is $-\theta_*\bigl((-1)^{x_\mu} + (-1)^{x_\mu+1} + (-1)^{x_\mu} + (-1)^{x_\mu+1}\bigr) = 0$, so $U^{(\theta_*)}_q = I$.

For $\beta_a < 0$ and $x_* = \frac{3\beta_f}{8|\beta_a|} \in [-1, 1]$, completing the square gives the exact identity
$$\beta_f(1 - x_p) + \beta_a\left(1 - \frac{4x_p^2-1}{3}\right) = \frac{4|\beta_a|}{3}(x_p - x_*)^2 + \beta_f + \frac{4}{3}\beta_a - \frac{3\beta_f^2}{16|\beta_a|}. \tag{3}$$
When $\beta_2 \ge 0$, every $p$-term is minimised at $x_p = x_*$ and every $q$-term at $U_q = I$, both achieved simultaneously by $U^{(\theta_*)}$.

For the non-perturbative pinning bound (valid for arbitrary $\beta_2 \in \mathbb{R}$ and $\beta_a \le -1$), let $\mu$ be the Gibbs measure and $\nu_0$ the product Haar measure. Since $D_{\mathrm{KL}}(\mu \| \nu_0) = -\mathbb{E}_\mu[S_{L,\beta}] - \log Z_{L,\beta} \ge 0$, we have $\mathbb{E}_\mu[S_{L,\beta}] \le -\log Z_{L,\beta}$. On the other hand, for any measurable event $A$ with $\nu_0(A) > 0$, $Z_{L,\beta} \ge \nu_0(A)\exp(-\sup_{U \in A} S_{L,\beta}(U))$, so
$$\mathbb{E}_\mu[S_{L,\beta}] \le \sup_{U \in A} S_{L,\beta}(U) + \log\frac{1}{\nu_0(A)}. \tag{4}$$
Take $A := \prod_\ell B_\delta(U^{(\theta_*)}_\ell)$ where $B_\delta(U_0) := \{U_0 g : g = \cos\phi\, I + i\sin\phi\,(n\cdot\sigma),\; \phi \in [0, \delta]\}$ with $\delta := |\beta_a|^{-1/2} \le 1 < \frac{\pi}{2}$. For $g \in B_\delta(I)$, $\|g - I\|_{\mathrm{op}} = 2\sin(\phi/2) \le \phi \le \delta$, so by telescoping along the $4$ links of $p$, $\|U_p - U^{(\theta_*)}_p\|_{\mathrm{op}} \le 4\delta$ and hence $|x_p - x_*| \le 4\delta$, i.e., $(x_p - x_*)^2 \le 16\delta^2$ on $A$. Using $\sin\phi \ge \frac{2}{\pi}\phi$ on $[0, \pi/2]$ and $\pi < \frac{22}{7}$ ($\frac{3\pi^3}{8} < \frac{3993}{343} < 12$), the single-link Haar volume satisfies
$$V(\delta) = \frac{2}{\pi}\int_0^\delta \sin^2\phi\,d\phi \ge \frac{8}{3\pi^3}\delta^3 > \frac{\delta^3}{12},$$
so $\log(1/\nu_0(A)) = 5L^5 \log(1/V(\delta)) < 5L^5 \log(12/\delta^3) = 5L^5(\log 12 + \frac{3}{2}\log|\beta_a|)$. Substituting (3) into (4), cancelling the constant $10L^5(\beta_f + \frac{4}{3}\beta_a - \frac{3\beta_f^2}{16|\beta_a|})$, using $|\sup_{U\in A} \sum_q (1 - x_q) - \mathbb{E}_\mu[\sum_q (1-x_q)]| \le 20 L^5$, and dividing by $10 L^5 \cdot \frac{4|\beta_a|}{3}$ gives
$$\left\langle (x_p - x_*)^2 \right\rangle_{L,\beta} \le \frac{16}{|\beta_a|} + \frac{3|\beta_2|}{2|\beta_a|} + \frac{3}{8|\beta_a|}\left(\log 12 + \frac{3}{2}\log|\beta_a|\right) \le \frac{18 + \frac{9}{16}\log|\beta_a| + \frac{3}{2}|\beta_2|}{|\beta_a|},$$
where $\log 12 < 3$ (since $e^3 > (\frac{5}{2})^3 = \frac{125}{8} > 12$) and $16 + \frac{9}{8} = \frac{137}{8} < 18$. By Cauchy–Schwarz, $|\langle x_p\rangle_{L,\beta} - x_*| \le \sqrt{\langle (x_p - x_*)^2\rangle_{L,\beta}}$, giving the stated latent-heat upper bound uniformly in $L$. $\square$

---

## 5. Theorem 5: Global Convexity, Lipschitz Gradient Box, and Structural Constraints on `PC-90874`

### Statement

**Theorem 5.** *The thermodynamic pressure $p : \mathbb{R}^3 \to \mathbb{R}$ is finite, convex, and globally Lipschitz with every subgradient $v = (v_f, v_a, v_2) \in \partial p(\beta)$ lying in the exact box*
$$[-20, 0] \times \left[-\frac{40}{3}, 0\right] \times [-20, 0].$$
*Moreover, any nonempty open ball $O \subset \mathbb{R}^3$ satisfying Conditions 1–3 of `PC-90874` must satisfy:*
1. *$p \in C^1(O)$ and $\nabla p_L \to \nabla p$ uniformly on compact subsets of $O$;*
2. *$O$ is not contained in $\mathcal{P}_{\mathrm{KP}}$ (and $O \cap \mathcal{D}$ is disjoint from $\mathcal{P}_{\mathrm{KP}} \cup \{\beta_f = 0\}$);*
3. *The reflected ball $\widetilde{O} = \{(-\beta_f, \beta_a, \beta_2) : \beta \in O\}$ also satisfies Conditions 1–3;*
4. *If Milestone 2 of `PC-90874` holds ($\beta_f \mapsto p(\beta_f, 0, 0)$ is non-differentiable at some $\beta_f^* > 0$), then $p$ is non-differentiable at all four points $(\pm\beta_f^*, 0, 0)$ and $(0, 0, \pm\beta_f^*)$, so none of them can lie in $O$.*

### Proof

For every even $L \ge 4$, $\nabla p_L(\beta) = \bigl(-10\langle 1 - x_p\rangle_{L,\beta},\; -10\langle 1 - \tfrac{1}{3}\mathrm{Tr}_a U_p\rangle_{L,\beta},\; -10\langle 1 - x_q\rangle_{L,\beta}\bigr)$. Since $1 - x_p \in [0, 2]$, $1 - \tfrac{1}{3}\mathrm{Tr}_a U_p \in [0, \tfrac{4}{3}]$, and $1 - x_q \in [0, 2]$, every finite-volume gradient lies in $[-20, 0] \times [-\frac{40}{3}, 0] \times [-20, 0]$; passing to the convex limit $p = \lim_L p_L$ preserves the subgradient box.

(1) Follows from Rockafellar's theorem (a finite convex function differentiable on an open set $O$ is automatically $C^1(O)$, and gradients of convex functions $p_L \to p$ converge uniformly on compact subsets of $O$).  
(2) Immediate from Theorem 1 ($\mathcal{P}_{\mathrm{KP}} \subset \mathrm{int}(\mathcal{C})$ and $\mathcal{C} \cap \mathcal{D} = \emptyset$) and Theorem 2(2) ($\{\beta_f = 0\} \cap \mathcal{D} = \emptyset$).  
(3) Immediate from Theorem 2(1).  
(4) By Theorem 2(1) and Theorem 2(3), $p(-\beta_f, 0, 0) = p(\beta_f, 0, 0) + 20\beta_f$ and $p(0, 0, \beta_2) = p(\beta_2, 0, 0)$, so non-differentiability along the $\beta_f$-axis at $\beta_f^*$ transfers identically to $(-\beta_f^*, 0, 0)$ and to $(0, 0, \pm\beta_f^*)$ along the $\beta_2$-axis. $\square$
