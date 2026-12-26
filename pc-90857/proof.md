# PC-90857: Exact Gauge-Field Structure, Uniform-in-Volume Exponential Vortex Suppression, Spectral Representation, High-Temperature Separation, and Conditional Reduction for the 2D RP³ vs. O(4) Lattice Sigma Models

## 1. Setup and Exact Definitions

Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with $L \ge 4$ even. Write $V = \Lambda_L$ ($|V| = L^2$) for the vertex set, $E$ ($|E| = 2L^2$) for the set of unoriented nearest-neighbour bonds (each counted once), and $\mathcal{P}$ ($|\mathcal{P}| = L^2$) for the set of elementary $1 \times 1$ plaquettes. Each site $x \in V$ carries a unit vector $S_x \in S^3 \subset \mathbb{R}^4$ with normalized $O(4)$-invariant Haar probability measure $dS_x$ ($\int_{S^3} dS_x = 1$).

For $\beta > 0$, the two exact probability measures of `PC-90857` on $(S^3)^V$ are
$$d\mu^{\mathrm{O}}_{\beta,L}(S) = \frac{1}{Z^{\mathrm{O}}_{\beta,L}} \prod_{\langle xy \rangle \in E} e^{\beta S_x \cdot S_y} \prod_{x \in V} dS_x, \qquad d\mu^{\mathrm{RP}}_{\beta,L}(S) = \frac{1}{Z^{\mathrm{RP}}_{\beta,L}} \prod_{\langle xy \rangle \in E} \cosh(\beta S_x \cdot S_y) \prod_{x \in V} dS_x,$$
with partition functions
$$Z^{\mathrm{O}}_{\beta,L} = \int_{(S^3)^V} \prod_{\langle xy \rangle \in E} e^{\beta S_x \cdot S_y} \prod_{x \in V} dS_x, \qquad Z^{\mathrm{RP}}_{\beta,L} = \int_{(S^3)^V} \prod_{\langle xy \rangle \in E} \cosh(\beta S_x \cdot S_y) \prod_{x \in V} dS_x.$$
Define the traceless symmetric tensor field $Q_x^{ab} := S_x^a S_x^b - \frac{1}{4}\delta^{ab}$ ($a,b \in \{1,2,3,4\}$), so that
$$\operatorname{Tr}(Q_x Q_y) = (S_x \cdot S_y)^2 - \frac{1}{4}, \qquad \operatorname{Tr}(Q_x^2) = \frac{3}{4}.$$
For $\# \in \{\mathrm{O}, \mathrm{RP}\}$, write
$$G^{\#}_{\beta,L}(x) := \langle \operatorname{Tr}(Q_0 Q_x) \rangle^{\#}_{\beta,L}, \qquad F^{\#}_{\beta,L}(k) := \sum_{x \in \Lambda_L} e^{i k \cdot x} G^{\#}_{\beta,L}(x),$$
and for $p = (2\pi/L, 0)$, define the second-moment tensor correlation length
$$\xi^{\#}_{\beta,L} := \frac{1}{2\sin(\pi/L)} \left(\frac{F^{\#}_{\beta,L}(0)}{F^{\#}_{\beta,L}(p)} - 1\right)^{1/2}.$$

The open Task of `PC-90857` asks whether for every $\varepsilon > 0$ there exists $\beta_0$ such that for every $\beta \ge \beta_0$ there exists $L_0(\beta)$ with $|\xi^{\mathrm{RP}}_{\beta,L} / \xi^{\mathrm{O}}_{\beta,L} - 1| < \varepsilon$ for all even $L \ge L_0(\beta)$.

We establish five unconditional theorems directly on these exact lattice measures, followed by an exact conditional reduction isolating the single remaining scale-$\xi$ $\mathbb{Z}_2$-vortex obstruction.

---

## 2. Theorem 1: Exact $\mathbb{Z}_2$ Gauge-Field Representation and Flat-Sector Cohomology

**Theorem 1.** Let $\Sigma := \{\pm 1\}^E$ be the space of $\mathbb{Z}_2$ bond variables $\sigma = (\sigma_e)_{e \in E}$. For each $\sigma \in \Sigma$, define the quenched-sign partition function and expectation
$$Z_{\beta,L}(\sigma) := \int_{(S^3)^V} \prod_{e = \langle xy\rangle \in E} e^{\beta \sigma_e S_x \cdot S_y} \prod_{x \in V} dS_x, \qquad \langle \mathcal{O} \rangle_{\beta,L;\sigma} := \frac{1}{Z_{\beta,L}(\sigma)} \int_{(S^3)^V} \mathcal{O}(S) \prod_{e = \langle xy\rangle \in E} e^{\beta \sigma_e S_x \cdot S_y} \prod_{x \in V} dS_x.$$
Let $w_P(\sigma) := \prod_{e \in \partial P} \sigma_e \in \{\pm 1\}$ be the holonomy of $\sigma$ around plaquette $P \in \mathcal{P}$, and let $\Sigma_{\mathrm{flat}} := \{\sigma \in \Sigma : w_P(\sigma) = +1\text{ for all } P \in \mathcal{P}\}$. Then for every $\beta > 0$ and every even $L \ge 4$:
1. **Exact annealed representation:**
   $$Z^{\mathrm{RP}}_{\beta,L} = 2^{-2L^2} \sum_{\sigma \in \Sigma} Z_{\beta,L}(\sigma),$$
   and for every bounded measurable observable $\mathcal{O}(S)$ (in particular $\operatorname{Tr}(Q_0 Q_x)$),
   $$\langle \mathcal{O} \rangle^{\mathrm{RP}}_{\beta,L} = \sum_{\sigma \in \Sigma} W_{\beta,L}(\sigma)\, \langle \mathcal{O} \rangle_{\beta,L;\sigma}, \qquad W_{\beta,L}(\sigma) := \frac{Z_{\beta,L}(\sigma)}{\sum_{\sigma' \in \Sigma} Z_{\beta,L}(\sigma')}.$$
2. **Exact cohomology of the flat sector:** The flat set $\Sigma_{\mathrm{flat}}$ has cardinality $|\Sigma_{\mathrm{flat}}| = 2^{L^2 + 1}$ and partitions into precisely $4$ local-gauge equivalence classes $\Sigma_{h_1 h_2}$ ($h_1, h_2 \in \{\pm 1\}$), each of cardinality $2^{L^2 - 1}$, indexed by the two non-contractible loop holonomies
   $$h_1(\sigma) := \prod_{x_1 = 0}^{L-1} \sigma_{\langle (x_1, 0), (x_1+1, 0) \rangle}, \qquad h_2(\sigma) := \prod_{x_2 = 0}^{L-1} \sigma_{\langle (0, x_2), (0, x_2+1) \rangle}.$$
3. **Exact $O(4)$ equivalence on $\Sigma_{++}$:** Every $\sigma \in \Sigma_{++}$ is of the form $\sigma_{\langle xy\rangle} = \eta_x \eta_y$ for some $\eta \in \{\pm 1\}^V$, and satisfies $Z_{\beta,L}(\sigma) = Z^{\mathrm{O}}_{\beta,L}$ as well as $\langle \mathcal{O} \rangle_{\beta,L;\sigma} = \langle \mathcal{O} \rangle^{\mathrm{O}}_{\beta,L}$ for every local-sign-invariant observable $\mathcal{O}$ (in particular $G_{\beta,L;\sigma}(x) = G^{\mathrm{O}}_{\beta,L}(x)$ and $\xi_{\beta,L;\sigma} = \xi^{\mathrm{O}}_{\beta,L}$). For $(h_1, h_2) \ne (+,+)$, every $\sigma \in \Sigma_{h_1 h_2}$ has $Z_{\beta,L}(\sigma) = Z^{\mathrm{O},(h_1,h_2)}_{\beta,L}$, the $O(4)$ partition function with antiperiodic boundary condition in each direction $j$ with $h_j = -1$.

### Proof of Theorem 1

**Part 1.** Since $\cosh(\beta S_x \cdot S_y) = \frac{1}{2} \sum_{\sigma_e \in \{\pm 1\}} e^{\beta \sigma_e S_x \cdot S_y}$ on each of the $|E| = 2L^2$ bonds, expanding the product over $e \in E$ gives
$$\prod_{e = \langle xy\rangle \in E} \cosh(\beta S_x \cdot S_y) = 2^{-2L^2} \sum_{\sigma \in \Sigma} \prod_{e = \langle xy\rangle \in E} e^{\beta \sigma_e S_x \cdot S_y}.$$
Integrating against $\prod_{x \in V} dS_x$ (finite sum, positive integrands) yields $Z^{\mathrm{RP}}_{\beta,L} = 2^{-2L^2} \sum_{\sigma \in \Sigma} Z_{\beta,L}(\sigma)$. Multiplying by $\mathcal{O}(S)$ before integrating and dividing by $Z^{\mathrm{RP}}_{\beta,L}$ yields $\langle \mathcal{O} \rangle^{\mathrm{RP}}_{\beta,L} = \sum_{\sigma \in \Sigma} W_{\beta,L}(\sigma) \langle \mathcal{O} \rangle_{\beta,L;\sigma}$.

**Part 2.** View $\{\pm 1\}^V$, $\Sigma = \{\pm 1\}^E$, and $\{\pm 1\}^{\mathcal{P}}$ as finite Abelian groups (vector spaces over $\mathbb{F}_2$) with group homomorphisms
$$d_0 : \{\pm 1\}^V \to \Sigma, \quad (d_0 \eta)_{\langle xy\rangle} = \eta_x \eta_y, \qquad d_1 : \Sigma \to \{\pm 1\}^{\mathcal{P}}, \quad (d_1 \sigma)_P = \prod_{e \in \partial P} \sigma_e.$$
Clearly $d_1 \circ d_0 = 1$, because every vertex of a plaquette $P$ appears in exactly two edges of $\partial P$. Since $\Lambda_L$ is connected, $\eta \in \ker(d_0)$ iff $\eta_x$ is constant on $V$, so $|\ker(d_0)| = 2$ and $|\operatorname{im}(d_0)| = 2^{|V|}/2 = 2^{L^2 - 1}$.

For $d_1$, every bond $e \in E$ lies in the boundary of precisely two plaquettes, so $\prod_{P \in \mathcal{P}} (d_1 \sigma)_P = \prod_{e \in E} \sigma_e^2 = +1$. Thus $\operatorname{im}(d_1) \subseteq \mathcal{T}_0 := \{\tau \in \{\pm 1\}^{\mathcal{P}} : \prod_P \tau_P = +1\}$, where $|\mathcal{T}_0| = 2^{L^2 - 1}$. Conversely, let $T^*$ be a spanning tree of the dual graph $\Lambda_L^*$ (whose vertices are $\mathcal{P}$ and whose edges are dual to $E$), rooted at a plaquette $P_0$. Given any $\tau \in \mathcal{T}_0$, set $\sigma_e = +1$ for all bonds $e$ not dual to $T^*$, and inductively from the leaves of $T^*$ toward $P_0$, choose $\sigma_{e^*(P)} \in \{\pm 1\}$ on the unique parent dual-edge of each non-root plaquette $P$ so that $(d_1 \sigma)_P = \tau_P$. Then at the root $P_0$, $(d_1 \sigma)_{P_0} = \prod_{P \ne P_0} (d_1 \sigma)_P = \prod_{P \ne P_0} \tau_P = \tau_{P_0}$. Hence $\operatorname{im}(d_1) = \mathcal{T}_0$ has cardinality $2^{L^2 - 1}$, and therefore
$$|\Sigma_{\mathrm{flat}}| = |\ker(d_1)| = \frac{|\Sigma|}{|\operatorname{im}(d_1)|} = \frac{2^{2L^2}}{2^{L^2 - 1}} = 2^{L^2 + 1}.$$
Consequently, the quotient group $\Sigma_{\mathrm{flat}} / \operatorname{im}(d_0)$ has cardinality $2^{L^2 + 1} / 2^{L^2 - 1} = 4$. The homomorphism $H : \Sigma_{\mathrm{flat}} \to \{\pm 1\}^2$, $H(\sigma) = (h_1(\sigma), h_2(\sigma))$, vanishes on $\operatorname{im}(d_0)$ (each vertex on a closed loop appears twice) and is surjective: flipping $\sigma_e = -1$ on the single vertical column of horizontal bonds $\{\langle (L-1, x_2), (0, x_2) \rangle : x_2 \in \mathbb{Z}/L\mathbb{Z}\}$ defines a flat configuration $\sigma^{(-,+)}$ with $H(\sigma^{(-,+)}) = (-1, +1)$, and analogously $\sigma^{(+,-)}$ has $H(\sigma^{(+,-)}) = (+1, -1)$ while $\sigma^{(-,-)} = \sigma^{(-,+)} \sigma^{(+,-)}$ has $H(\sigma^{(-,-)}) = (-1, -1)$. Thus $H$ induces an isomorphism $\Sigma_{\mathrm{flat}} / \operatorname{im}(d_0) \cong \{\pm 1\}^2$, partitioning $\Sigma_{\mathrm{flat}}$ into $4$ cosets $\Sigma_{h_1 h_2} = \sigma^{(h_1, h_2)} \cdot \operatorname{im}(d_0)$, each of size $|\operatorname{im}(d_0)| = 2^{L^2 - 1}$.

**Part 3.** If $\sigma \in \Sigma_{h_1 h_2}$, then $\sigma_{\langle xy\rangle} = \sigma^{(h_1, h_2)}_{\langle xy\rangle} \eta_x \eta_y$ for some $\eta \in \{\pm 1\}^V$. Performing the measure-preserving change of variables $S_x \mapsto \eta_x S_x$ (the uniform measure $dS_x$ on $S^3$ is antipodally invariant) transforms $\sigma_{\langle xy\rangle} S_x \cdot S_y$ into $\sigma^{(h_1, h_2)}_{\langle xy\rangle} S_x \cdot S_y$ while leaving every local-sign-invariant observable $\mathcal{O}(S)$ (such as $\operatorname{Tr}(Q_0 Q_x) = (S_0 \cdot S_x)^2 - \frac{1}{4}$) invariant. For $(h_1, h_2) = (+, +)$, $\sigma^{(+,+)} \equiv +1$, giving $Z_{\beta,L}(\sigma) = Z^{\mathrm{O}}_{\beta,L}$ and $\langle \mathcal{O} \rangle_{\beta,L;\sigma} = \langle \mathcal{O} \rangle^{\mathrm{O}}_{\beta,L}$. For $(h_1, h_2) \ne (+, +)$, $\sigma^{(h_1, h_2)}$ flips the sign of bonds across the seam(s) where $h_j = -1$, which is the $O(4)$ model with antiperiodic boundary condition(s). $\square$

---

## 3. Theorem 2: Exact Diamagnetic Partition-Function Bound and Uniform-in-$L$ Exponential Vortex Suppression

Define the exact `PC-90857` frustrated-plaquette (spin-vortex) event on plaquette $P \in \mathcal{P}$:
$$A_P := \left\{ S \in (S^3)^V : \prod_{e = \langle xy\rangle \in \partial P} \operatorname{sgn}(S_x \cdot S_y) = -1 \right\}$$
(well-defined $\mu^{\mathrm{RP}}_{\beta,L}$-almost everywhere, since $\{S_x \cdot S_y = 0\}$ has Haar measure $0$ for each bond $e$), and the gauge-vortex event $B_P := \{\sigma \in \Sigma : w_P(\sigma) = -1\}$. Let $\rho^{\mathrm{spin}}_{\beta,L} := \mu^{\mathrm{RP}}_{\beta,L}(A_{P_0})$ and $\rho^{\mathrm{gauge}}_{\beta,L} := W_{\beta,L}(B_{P_0})$ (independent of $P_0 \in \mathcal{P}$ by translation invariance).

**Theorem 2.** Let $L \ge 4$ be even and $\beta > 0$.
1. **Exact diamagnetic partition-function inequality:** For every $\sigma \in \Sigma$,
   $$0 < Z_{\beta,L}(\sigma) \le Z^{\mathrm{O}}_{\beta,L},$$
   and consequently
   $$2^{-L^2 - 1} Z^{\mathrm{O}}_{\beta,L} \le Z^{\mathrm{RP}}_{\beta,L} \le Z^{\mathrm{O}}_{\beta,L}, \qquad f^{\mathrm{O}}_{\beta,L} \le f^{\mathrm{RP}}_{\beta,L} \le f^{\mathrm{O}}_{\beta,L} + \left(1 + \frac{1}{L^2}\right)\log 2,$$
   where $f^{\#}_{\beta,L} := -\frac{1}{L^2} \log Z^{\#}_{\beta,L}$.
2. **Sharp spherical geodesic frustration bound:** For any four unit vectors $S_1, S_2, S_3, S_4 \in S^3$ and any $\sigma_1, \sigma_2, \sigma_3, \sigma_4 \in \{\pm 1\}$:
   - if $\prod_{i=1}^4 \operatorname{sgn}(S_i \cdot S_{i+1}) = -1$ (with $S_5 := S_1$), then $\sum_{i=1}^4 |S_i \cdot S_{i+1}| \le 2\sqrt{2}$;
   - if $\prod_{i=1}^4 \sigma_i = -1$, then $\sum_{i=1}^4 \sigma_i (S_i \cdot S_{i+1}) \le 2\sqrt{2}$.
   Both bounds are sharp, attained by four coplanar unit vectors spaced by $\pi/4$.
3. **Uniform-in-$L$ exponential suppression of spin vortices and gauge vortices:** For every $\beta > \frac{3}{8}$, every even $L \ge 4$, and every non-empty subset $B \subseteq \mathcal{P}$ of plaquettes,
   $$\mu^{\mathrm{RP}}_{\beta,L}\!\left(\bigcap_{P \in B} A_P\right) \le \left(C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}\right)^{|B|}, \qquad W_{\beta,L}\!\left(\bigcap_{P \in B} B_P\right) \le \left(\frac{2^{1/L^2}}{2} C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}\right)^{|B|},$$
   where $C_1 := 3\pi \left(\frac{8e}{3}\right)^{3/2}$. In particular, taking $|B| = 1$,
   $$\rho^{\mathrm{spin}}_{\beta,L} \le C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}, \qquad \rho^{\mathrm{gauge}}_{\beta,L} \le \frac{2^{1/L^2}}{2} C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}$$
   uniformly for all even $L \ge 4$ and all $\beta > 3/8$.

### Proof of Theorem 2

**Part 1 (Bond-bisecting reflection positivity and maximizer argument).**
Strict positivity $Z_{\beta,L}(\sigma) > 0$ is immediate because the integrand is strictly positive everywhere. Let $\Pi$ be any bond-bisecting reflection plane of $\Lambda_L$ (for instance, cutting the $2L$ horizontal bonds between $x_1 = 0$ and $x_1 = 1$, and between $x_1 = L/2$ and $x_1 = L/2 + 1$; since $L$ is even, the reflection $\theta_\Pi$ is an involution of $\Lambda_L$). Partition $V = V_+ \sqcup V_-$ with $\theta_\Pi(V_+) = V_-$, and $E = E_+ \sqcup E_- \sqcup E_\Pi$, where $E_\pm$ consists of bonds inside $V_\pm$ and $E_\Pi = \{\langle x, \theta_\Pi x\rangle : x \in \partial V_+\}$ consists of the $2L$ bonds crossing $\Pi$.

Write $F_\pm(S_{V_\pm}) := \prod_{e = \langle xy\rangle \in E_\pm} e^{\beta \sigma_e S_x \cdot S_y}$. Expand the crossing factor as an absolutely convergent power series:
$$\prod_{e = \langle x, \theta_\Pi x\rangle \in E_\Pi} e^{\beta \sigma_e S_x \cdot S_{\theta_\Pi x}} = \sum_{\alpha} c_\alpha(\sigma_\Pi)\, \Phi_\alpha(S_{V_+})\, \Phi_\alpha(S_{V_-}),$$
where $\alpha = ((n_e)_{e \in E_\Pi}, (i_{e,1}, \dots, i_{e,n_e})_{e \in E_\Pi})$ runs over $n_e \in \mathbb{Z}_{\ge 0}$ and $i_{e,r} \in \{1,2,3,4\}$,
$$\Phi_\alpha(S_{V_+}) := \prod_{e \in E_\Pi} \prod_{r=1}^{n_e} S_{x(e)}^{i_{e,r}}, \qquad \Phi_\alpha(S_{V_-}) := \prod_{e \in E_\Pi} \prod_{r=1}^{n_e} S_{\theta_\Pi x(e)}^{i_{e,r}}, \qquad c_\alpha(\sigma_\Pi) := \prod_{e \in E_\Pi} \frac{(\beta \sigma_e)^{n_e}}{n_e!}.$$
Since $|\Phi_\alpha| \le 1$ and $\sum_\alpha |c_\alpha(\sigma_\Pi)| = \prod_{e \in E_\Pi} \sum_{n=0}^\infty \frac{(4\beta)^n}{n!} = e^{4\beta |E_\Pi|} < \infty$, Fubini's theorem permits exchanging sum and integration over $(S^3)^V$. Moreover, $|c_\alpha(\sigma_\Pi)| = c_\alpha(+\mathbf{1}_\Pi) > 0$. Setting $I_\pm(\alpha) := \int_{(S^3)^{V_\pm}} F_\pm(S_{V_\pm}) \Phi_\alpha(S_{V_\pm})\, dS_{V_\pm}$ and applying Cauchy–Schwarz:
$$Z_{\beta,L}(\sigma) = \sum_\alpha c_\alpha(\sigma_\Pi)\, I_+(\alpha)\, I_-(\alpha) \le \sum_\alpha c_\alpha(+\mathbf{1}_\Pi)\, |I_+(\alpha)|\, |I_-(\alpha)|$$
$$\le \left(\sum_\alpha c_\alpha(+\mathbf{1}_\Pi)\, I_+(\alpha)^2\right)^{1/2} \left(\sum_\alpha c_\alpha(+\mathbf{1}_\Pi)\, I_-(\alpha)^2\right)^{1/2} = Z_{\beta,L}(\sigma^{(+)})^{1/2}\, Z_{\beta,L}(\sigma^{(-)})^{1/2},$$
where $\sigma^{(+)}$ agrees with $\sigma$ on $E_+$, with $+1$ on $E_\Pi$, and with $\theta_\Pi(\sigma|_{E_+})$ on $E_-$, and symmetrically for $\sigma^{(-)}$.

Since $\Sigma$ is finite, choose $\sigma^* \in \arg\max_{\sigma \in \Sigma} Z_{\beta,L}(\sigma)$ maximizing the number $N_+(\sigma) := |\{e \in E : \sigma_e = +1\}|$ of positive bonds. Suppose for contradiction that $\sigma^* \ne +\mathbf{1}$, so there exists $e_0 \in E$ with $\sigma^*_{e_0} = -1$. Choose the bond-bisecting plane $\Pi$ cutting $e_0$. The inequality $Z_{\beta,L}(\sigma^*) \le Z_{\beta,L}(\sigma^{*(+)})^{1/2} Z_{\beta,L}(\sigma^{*(-)})^{1/2}$ forces both $\sigma^{*(+)}$ and $\sigma^{*(-)}$ to also maximize $Z_{\beta,L}$. Counting positive bonds,
$$N_+(\sigma^{*(+)}) + N_+(\sigma^{*(-)}) = 2 N_+(\sigma^*|_{E \setminus E_\Pi}) + 2|E_\Pi| = 2 N_+(\sigma^*) + 2|\{e \in E_\Pi : \sigma^*_e = -1\}| \ge 2 N_+(\sigma^*) + 2,$$
so at least one of $\sigma^{*(+)}, \sigma^{*(-)}$ has strictly more than $N_+(\sigma^*)$ positive bonds, contradicting the choice of $\sigma^*$. Therefore $\sigma^* = +\mathbf{1}$, proving $Z_{\beta,L}(\sigma) \le Z^{\mathrm{O}}_{\beta,L}$ for all $\sigma \in \Sigma$.

From Theorem 1, $Z^{\mathrm{RP}}_{\beta,L} = 2^{-2L^2} \sum_{\sigma \in \Sigma} Z_{\beta,L}(\sigma) \le 2^{-2L^2} \cdot 2^{2L^2} Z^{\mathrm{O}}_{\beta,L} = Z^{\mathrm{O}}_{\beta,L}$, and retaining only the $2^{L^2 - 1}$ configurations in $\Sigma_{++}$ gives $Z^{\mathrm{RP}}_{\beta,L} \ge 2^{-2L^2} \cdot 2^{L^2 - 1} Z^{\mathrm{O}}_{\beta,L} = 2^{-L^2 - 1} Z^{\mathrm{O}}_{\beta,L}$. Taking $-\frac{1}{L^2}\log$ yields the free-energy bounds.

**Part 2 (Spherical geodesic frustration bound).**
For the second claim, let $\prod_{i=1}^4 \sigma_i = -1$, and define $\tilde S_1 := S_1$, $\tilde S_2 := \sigma_1 S_2$, $\tilde S_3 := \sigma_1 \sigma_2 S_3$, $\tilde S_4 := \sigma_1 \sigma_2 \sigma_3 S_4$. Then $\sigma_i (S_i \cdot S_{i+1}) = \tilde S_i \cdot \tilde S_{i+1}$ for $i = 1, 2, 3$, while $\sigma_4 (S_4 \cdot S_1) = (\sigma_1\sigma_2\sigma_3\sigma_4)(\tilde S_4 \cdot \tilde S_1) = -\tilde S_4 \cdot \tilde S_1 = \tilde S_4 \cdot (-\tilde S_1)$. Let $\phi_1, \phi_2, \phi_3, \phi_4 \in [0, \pi]$ be the geodesic distances on $S^3$ between $(\tilde S_1, \tilde S_2)$, $(\tilde S_2, \tilde S_3)$, $(\tilde S_3, \tilde S_4)$, and $(\tilde S_4, -\tilde S_1)$ respectively, so $\sigma_i (S_i \cdot S_{i+1}) = \cos \phi_i$ for $i=1,2,3,4$. Since the geodesic distance on $S^3$ between $\tilde S_1$ and $-\tilde S_1$ is $\pi$, the spherical triangle inequality gives $\phi_1 + \phi_2 + \phi_3 + \phi_4 \ge \pi$.

Let $k := |\{i : \phi_i > \pi/2\}|$:
- If $k = 0$: all $\phi_i \in [0, \pi/2]$, where $\cos$ is concave and decreasing. By Jensen's inequality,
  $$\sum_{i=1}^4 \cos\phi_i \le 4\cos\!\left(\frac{\phi_1+\phi_2+\phi_3+\phi_4}{4}\right) \le 4\cos\!\left(\frac{\pi}{4}\right) = 2\sqrt{2}.$$
- If $k \ge 2$: at least two terms have $\cos\phi_i < 0$ and the remaining at most two terms have $\cos\phi_i \le 1$, so $\sum_{i=1}^4 \cos\phi_i < 2 < 2\sqrt{2}$.
- If $k = 1$: without loss of generality $\phi_4 \in (\pi/2, \pi]$ and $\phi_1, \phi_2, \phi_3 \in [0, \pi/2]$ with $\phi_1 + \phi_2 + \phi_3 \ge \pi - \phi_4$. By concavity and monotonicity of $\cos$ on $[0, \pi/2]$,
  $$\sum_{i=1}^4 \cos\phi_i \le g(\phi_4) := \cos\phi_4 + 3\cos\!\left(\frac{\pi - \phi_4}{3}\right).$$
  For $t \in [\pi/2, \pi]$, we have $0 \le \frac{\pi - t}{3} \le \pi - t \le \frac{\pi}{2}$, so $g'(t) = -\sin t + \sin\!\left(\frac{\pi-t}{3}\right) = -\sin(\pi - t) + \sin\!\left(\frac{\pi-t}{3}\right) \le 0$. Hence $g(\phi_4) \le g(\pi/2) = \frac{3\sqrt{3}}{2} < 2\sqrt{2}$.

This proves the second claim. The first claim is the special case $\sigma_i := \operatorname{sgn}(S_i \cdot S_{i+1})$, since $\sigma_i(S_i \cdot S_{i+1}) = |S_i \cdot S_{i+1}|$. Sharpness is attained by $S_j = (\cos((j-1)\pi/4), \sin((j-1)\pi/4), 0, 0)$ ($j = 1, 2, 3, 4$) with $\sigma = (+1, +1, +1, -1)$.

**Part 3 (Self-contained chessboard estimate and spherical-cap lower bound on $Z^{\mathrm{RP}}_{\beta,L}$).**
*Step 3a (Site-line reflection positivity and chessboard estimate).* Let $\Pi$ be any site-line reflection plane of $\Lambda_L$ (e.g. $\{x_1 = 0\} \cup \{x_1 = L/2\}$). Because $L$ is even, $\theta_\Pi$ reflects the half-torus $V_+$ onto $V_-$ across $\partial = V_+ \cap V_-$, no bond crosses $\Pi$, and every plaquette $P \in \mathcal{P}$ lies wholly in $V_+$ or wholly in $V_-$. Splitting each bond weight $w(e) = w(e)^{1/2} w(e)^{1/2}$ for $e \subset \partial$, the measure $\mu^{\mathrm{RP}}_{\beta,L}$ (and equally the joint $(S, \sigma)$ measure $\nu_{\beta,L}(S, \sigma) \propto \prod_{e \in E} e^{\beta \sigma_e S_x \cdot S_y}$) satisfies: for any non-negative bounded measurable functions $F_+$ (supported on $V_+$) and $F_-$ (supported on $V_-$), conditioning on the boundary spins $S_\partial$ (and boundary $\sigma_e$ for $e \subset \partial$ in the joint measure) and applying $L^2$ Cauchy–Schwarz gives
$$\langle F_+ F_- \rangle \le \langle F_+ \theta_\Pi(F_+) \rangle^{1/2}\, \langle F_- \theta_\Pi(F_-) \rangle^{1/2}.$$
We deduce the chessboard inequality for any family $(f_P)_{P \in \mathcal{P}}$ of non-negative bounded measurable functions supported on plaquettes $P$:
$$\left\langle \prod_{P \in \mathcal{P}} f_P \right\rangle \le \prod_{P \in \mathcal{P}} \|f_P\|_{\mathrm{cb}}, \qquad \|f_P\|_{\mathrm{cb}} := \left\langle \prod_{P' \in \mathcal{P}} \theta_{P'}(f_P) \right\rangle^{1/L^2},$$
where $\theta_{P'}$ maps $P$ onto $P'$ by site-line reflections. By replacing $f_P$ with $f_P + \epsilon$ and letting $\epsilon \downarrow 0$, we may assume $\|f_P\|_{\mathrm{cb}} > 0$ for all $P$, and by homogeneity we may normalize $\|f_P\|_{\mathrm{cb}} = 1$ for all $P$. Consider the finite set of all assignments $\mathbf{h} = (h_P)_{P \in \mathcal{P}}$ formed by placing reflected copies of $\{f_P\}$ on $\mathcal{P}$, and let $M^* := \max_{\mathbf{h}} \langle \prod_P h_P \rangle$.

First, treat each column of $L$ plaquettes as a single unit along the ring $\mathbb{Z}/L\mathbb{Z}$, and choose a maximizer $\mathbf{h}^*$ maximizing the length $k \in \{1, \dots, L\}$ of the longest contiguous run of reflected copies of a single column-profile. If $k < L$: (i) when $k \le L/2$, reflect across a site-line at one boundary of the run so the run lies inside one half of width $L/2$; by reflection positivity, both reflected configurations achieve $M^*$, and the one reflecting the half containing the run has a contiguous run of length $2k > k$, contradiction; (ii) when $L/2 < k < L$, choose a site-line cutting off a half of width $L/2$ wholly contained inside the run; reflecting that uniform half yields a maximizer with $k = L$, contradiction. Hence some maximizer has all $L$ columns identical (up to reflections). Repeating the identical 1D argument along the vertical ring $\mathbb{Z}/L\mathbb{Z}$ produces a maximizer in which all $L^2$ plaquettes carry reflected copies of a single $f_{P_0}$, so $M^* \le \max_{P_0} \|f_{P_0}\|_{\mathrm{cb}}^{L^2} = 1$.

Applying the chessboard inequality with $f_P = \mathbf{1}_{A_P}$ for $P \in B$ and $f_P = 1$ for $P \notin B$ (using $\|1\|_{\mathrm{cb}} = 1$) gives
$$\mu^{\mathrm{RP}}_{\beta,L}\!\left(\bigcap_{P \in B} A_P\right) \le \left(\mu^{\mathrm{RP}}_{\beta,L}\!\left(\bigcap_{P \in \mathcal{P}} A_P\right)\right)^{|B|/L^2}, \qquad W_{\beta,L}\!\left(\bigcap_{P \in B} B_P\right) \le \left(W_{\beta,L}\!\left(\bigcap_{P \in \mathcal{P}} B_P\right)\right)^{|B|/L^2}.$$

*Step 3b (Upper bound on the all-frustrated numerator).*
On $\Omega_{\mathrm{spin}} := \bigcap_{P \in \mathcal{P}} A_P$, every plaquette $P$ satisfies $\sum_{e \in \partial P} |S_x \cdot S_y| \le 2\sqrt{2}$ by Part 2. Since every bond $e \in E$ belongs to exactly $2$ plaquettes,
$$2 \sum_{e \in E} |S_x \cdot S_y| = \sum_{P \in \mathcal{P}} \sum_{e \in \partial P} |S_x \cdot S_y| \le 2\sqrt{2}\, L^2 \implies \sum_{e \in E} |S_x \cdot S_y| \le \sqrt{2}\, L^2.$$
Using $\cosh(\beta u) \le e^{\beta |u|}$ and $\int_{(S^3)^V} dS = 1$:
$$Z^{\mathrm{RP}}_{\beta,L}(\Omega_{\mathrm{spin}}) := \int_{\Omega_{\mathrm{spin}}} \prod_{e \in E} \cosh(\beta S_x \cdot S_y)\, dS \le e^{\sqrt{2}\,\beta L^2}.$$

For the gauge-vortex event $\Omega_{\mathrm{gauge}} := \bigcap_{P \in \mathcal{P}} B_P = \{\sigma \in \Sigma : d_1 \sigma = -\mathbf{1}\}$, since $L$ is even, $L^2$ is even, so $\prod_{P \in \mathcal{P}} (-1) = +1$ and $-\mathbf{1} \in \operatorname{im}(d_1)$; hence $|\Omega_{\mathrm{gauge}}| = |\ker(d_1)| = 2^{L^2 + 1}$. For every $\sigma \in \Omega_{\mathrm{gauge}}$ and every $S \in (S^3)^V$, Part 2 gives $\sum_{e \in \partial P} \sigma_e (S_x \cdot S_y) \le 2\sqrt{2}$ on every plaquette $P$, so summing over $P \in \mathcal{P}$ yields $\sum_{e \in E} \sigma_e (S_x \cdot S_y) \le \sqrt{2}\, L^2$ and $Z_{\beta,L}(\sigma) \le e^{\sqrt{2}\,\beta L^2}$. Therefore
$$2^{-2L^2} \sum_{\sigma \in \Omega_{\mathrm{gauge}}} Z_{\beta,L}(\sigma) \le 2^{-2L^2} \cdot 2^{L^2 + 1} e^{\sqrt{2}\,\beta L^2} = 2^{-L^2 + 1} e^{\sqrt{2}\,\beta L^2}.$$

*Step 3c (Lower bound on $Z^{\mathrm{RP}}_{\beta,L}$).*
For any $\delta \in (0, 1)$, let $\alpha_0 := \arcsin(\delta) \in (0, \pi/2)$ and define the spherical cap $C_\delta := \{S \in S^3 : S^1 \ge \cos\alpha_0\}$. Because $C_\delta \cap (-C_\delta) = \emptyset$, the union $\bigsqcup_{\eta \in \{\pm 1\}^V} \prod_{x \in V} (\eta_x C_\delta)$ is disjoint and has total Haar measure $(2\operatorname{vol}(C_\delta))^{L^2}$. In geodesic angle $\alpha \in [0, \pi]$ from $e_1 = (1,0,0,0)$, the normalized Haar measure on $S^3$ has density $\frac{2}{\pi}\sin^2\alpha\, d\alpha$; since $0 \le \cos\alpha \le 1$ on $[0, \pi/2]$,
$$\operatorname{vol}(C_\delta) = \frac{2}{\pi} \int_0^{\alpha_0} \sin^2\alpha\, d\alpha \ge \frac{2}{\pi} \int_0^{\alpha_0} \sin^2\alpha \cos\alpha\, d\alpha = \frac{2}{3\pi} \sin^3\alpha_0 = \frac{2}{3\pi}\delta^3.$$
For any $S_x \in \eta_x C_\delta$ and $S_y \in \eta_y C_\delta$, the geodesic angle between $\eta_x S_x$ and $\eta_y S_y$ is at most $2\alpha_0$, so $|S_x \cdot S_y| \ge \cos(2\alpha_0) = 1 - 2\delta^2$ and $\cosh(\beta S_x \cdot S_y) \ge \frac{1}{2} e^{\beta(1 - 2\delta^2)}$. Hence
$$Z^{\mathrm{RP}}_{\beta,L} \ge (2\operatorname{vol}(C_\delta))^{L^2} \left(\frac{1}{2} e^{\beta(1 - 2\delta^2)}\right)^{2L^2} = \left(\frac{1}{2}\operatorname{vol}(C_\delta)\, e^{2\beta(1 - 2\delta^2)}\right)^{L^2} \ge \left(\frac{\delta^3}{3\pi}\, e^{2\beta(1 - 2\delta^2)}\right)^{L^2}.$$
For any $\beta > 3/8$, choose $\delta := \sqrt{\frac{3}{8\beta}} \in (0, 1)$, so $4\beta\delta^2 = \frac{3}{2}$ and $\frac{3\pi}{\delta^3} e^{4\beta\delta^2} = 3\pi \left(\frac{8e}{3}\right)^{3/2} \beta^{3/2} = C_1 \beta^{3/2}$. Dividing the numerators of Step 3b by this lower bound on $Z^{\mathrm{RP}}_{\beta,L}$ and taking the $1/L^2$-th root yields
$$\left(\mu^{\mathrm{RP}}_{\beta,L}(\Omega_{\mathrm{spin}})\right)^{1/L^2} \le C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}, \qquad \left(W_{\beta,L}(\Omega_{\mathrm{gauge}})\right)^{1/L^2} \le \frac{2^{1/L^2}}{2} C_1\, \beta^{3/2}\, e^{-(2 - \sqrt{2})\beta}.$$
Raising to the $|B|$-th power completes the proof of Theorem 2. $\square$

---

## 4. Theorem 3: Exact Transfer-Matrix Spectral Representation and Strict Positivity of $\xi^{\#}_{\beta,L}$

Slice $\Lambda_L$ into $L$ columns $\underline{S}_t = (S_{(t, x_2)})_{x_2 \in \mathbb{Z}/L\mathbb{Z}} \in (S^3)^L$ ($t \in \mathbb{Z}/L\mathbb{Z}$). On $\mathcal{H}_L := L^2((S^3)^L, \prod_{x_2} dS_{x_2})$, define the transfer operator $T^{\#}_{\beta,L}$ ($\# \in \{\mathrm{O}, \mathrm{RP}\}$) by
$$(T^{\#}_{\beta,L} \psi)(\underline{S}) := \int_{(S^3)^L} V^{\#}(\underline{S})^{1/2}\, K^{\#}(\underline{S}, \underline{S}')\, V^{\#}(\underline{S}')^{1/2}\, \psi(\underline{S}')\, d\underline{S}',$$
where $V^{\#}(\underline{S}) := \prod_{x_2=0}^{L-1} w^{\#}(S_{x_2} \cdot S_{x_2+1})$, $K^{\#}(\underline{S}, \underline{S}') := \prod_{x_2=0}^{L-1} w^{\#}(S_{x_2} \cdot S'_{x_2})$, with $w^{\mathrm{O}}(u) = e^{\beta u}$ and $w^{\mathrm{RP}}(u) = \cosh(\beta u)$. Define the local site-flip operators $(U_j \psi)(\underline{S}) := \psi(S_0, \dots, -S_j, \dots, S_{L-1})$ ($j \in \mathbb{Z}/L\mathbb{Z}$), and let $\mathcal{H}_L^{\mathrm{even}} := \{\psi \in \mathcal{H}_L : U_j \psi = \psi\ \forall j\}$.

**Theorem 3.** For every $\beta > 0$, every even $L \ge 4$, and both $\# \in \{\mathrm{O}, \mathrm{RP}\}$:
1. **Spectral structure and $\mathbb{Z}_2$-sector extinction:** $T^{\#}_{\beta,L}$ is self-adjoint, Hilbert–Schmidt (hence compact), and positive semidefinite, with eigenvalues $\lambda_0^{\#} > \lambda_1^{\#} \ge \lambda_2^{\#} \ge \cdots \ge 0$ and orthonormal eigenfunctions $\{\psi_\alpha^{\#}\}_{\alpha \ge 0}$. The leading eigenvalue $\lambda_0^{\#} > 0$ is simple with a strictly positive $O(4)$-invariant eigenfunction $\Omega_0^{\#} = \psi_0^{\#}$. Moreover, $T^{\mathrm{O}}_{\beta,L}$ is strictly positive-definite (injective) on $\mathcal{H}_L$, whereas $T^{\mathrm{RP}}_{\beta,L}$ commutes with every $U_j$, is strictly positive-definite on $\mathcal{H}_L^{\mathrm{even}}$, and **annihilates** $(\mathcal{H}_L^{\mathrm{even}})^\perp$ identically: $T^{\mathrm{RP}}_{\beta,L} \psi = 0$ whenever $U_j \psi = -\psi$ for at least one $j$.
2. **Exact symmetrized Fourier-spectral identity:** Let $\widehat{Q}^{ab}(\underline{S}) := \sum_{x_2=0}^{L-1} Q_{x_2}^{ab}$ and $c^{\#}_{\alpha\gamma} := \sum_{a,b=1}^4 |\langle \psi_\alpha^{\#}, \widehat{Q}^{ab} \psi_\gamma^{\#} \rangle|^2 \ge 0$. Then $c^{\#}_{00} = 0$, $Z^{\#}_{\beta,L} = \sum_{\alpha \ge 0} (\lambda_\alpha^{\#})^L$, and for every $k_1 \in \frac{2\pi}{L}\mathbb{Z}$,
   $$F^{\#}_{\beta,L}(k_1, 0) = \frac{1}{L Z^{\#}_{\beta,L}} \left( \sum_{\alpha \ne \gamma} c^{\#}_{\alpha\gamma}\, \widetilde{S}_L(\lambda_\alpha^{\#}, \lambda_\gamma^{\#}; k_1) + \delta_{k_1, 0}\, L \sum_{\alpha \ge 1} c^{\#}_{\alpha\alpha} (\lambda_\alpha^{\#})^L \right),$$
   where for any $a, b \ge 0$ with $a \ne b$,
   $$\widetilde{S}_L(a, b; k_1) := \frac{1}{2}\sum_{t=0}^{L-1} e^{i k_1 t} (a^t b^{L-t} + b^t a^{L-t}) = \frac{(b^L - a^L)(b^2 - a^2)}{2\big((b - a)^2 + 4ab\sin^2(k_1/2)\big)} > 0.$$
3. **Strict positivity and exact second-moment spectral formula:** Setting $w^{\#}_{\alpha\gamma}(p) := c^{\#}_{\alpha\gamma}\, \widetilde{S}_L(\lambda_\alpha^{\#}, \lambda_\gamma^{\#}; 2\pi/L) \ge 0$ and $m^{\#}_{\alpha\gamma} := |\log(\lambda_\alpha^{\#}/\lambda_\gamma^{\#})| \in (0, \infty]$ (with $\frac{1}{4\sinh^2(\infty)} := 0$), we have $F^{\#}_{\beta,L}(0) > F^{\#}_{\beta,L}(p) > 0$, $\xi^{\#}_{\beta,L} \in (0, \infty)$, and the exact representation
   $$(\xi^{\#}_{\beta,L})^2 = \frac{\displaystyle \sum_{\alpha \ne \gamma} w^{\#}_{\alpha\gamma}(p)\, \frac{1}{4\sinh^2(m^{\#}_{\alpha\gamma}/2)} + \frac{L}{4\sin^2(\pi/L)} \sum_{\alpha \ge 1} c^{\#}_{\alpha\alpha} (\lambda_\alpha^{\#})^L}{\displaystyle \sum_{\alpha \ne \gamma} w^{\#}_{\alpha\gamma}(p)}.$$

### Proof of Theorem 3

**Part 1.** The integral kernel of $T^{\#}_{\beta,L}$ is continuous and strictly positive on the compact manifold $(S^3)^L \times (S^3)^L$, hence square-integrable (Hilbert–Schmidt, thus compact) and symmetric (self-adjoint). By the Perron–Frobenius / Jentzsch theorem for compact integral operators with strictly positive continuous kernels, the spectral radius $\lambda_0^{\#} > 0$ is a simple eigenvalue with a strictly positive continuous eigenfunction $\Omega_0^{\#}$, and $|\lambda_\alpha^{\#}| < \lambda_0^{\#}$ for all $\alpha \ge 1$.

By Theorem 4 (proved independently in Section 5 below using only elementary integration on $S^3$), the single-site integral operator $(K_1^{\#} f)(S) := \int_{S^3} w^{\#}(S \cdot S') f(S')\, dS'$ is diagonal in the $SO(4)$ spherical-harmonic decomposition $L^2(S^3) = \bigoplus_{n=0}^\infty \mathcal{H}_n(S^3)$ with eigenvalues $c_0(\beta) r_n(\beta) > 0$ for all $n \ge 0$ in $O(4)$, and $c_0(\beta) r_{2m}(\beta) > 0$ for even $n = 2m$ and $0$ for odd $n = 2m+1$ in $\mathbb{RP}^3$. Since $K^{\#} = (K_1^{\#})^{\otimes L}$ on $\mathcal{H}_L = L^2(S^3)^{\otimes L}$, $K^{\mathrm{O}}$ is positive-definite (injective) on all of $\mathcal{H}_L$, while $K^{\mathrm{RP}}$ is positive-definite on $\mathcal{H}_L^{\mathrm{even}} = (\bigoplus_{m \ge 0} \mathcal{H}_{2m}(S^3))^{\otimes L}$ and vanishes identically on $(\mathcal{H}_L^{\mathrm{even}})^\perp$. Since $V^{\#}(\underline{S})^{1/2} > 0$ is strictly positive (and $U_j$-invariant for $\# = \mathrm{RP}$), $T^{\#}_{\beta,L} = V^{\# 1/2} K^{\#} V^{\# 1/2}$ inherits the exact same positivity, injectivity, and $\mathbb{Z}_2$-sector extinction properties.

**Part 2.** By $O(4)$ invariance of $\Omega_0^{\#}$ and tracelessness of $Q_x$, $\langle \Omega_0^{\#}, \widehat{Q}^{ab} \Omega_0^{\#} \rangle = 0$, so $c^{\#}_{00} = 0$. The standard transfer-matrix trace representation gives $Z^{\#}_{\beta,L} = \operatorname{Tr}((T^{\#}_{\beta,L})^L) = \sum_\alpha (\lambda_\alpha^{\#})^L$ and, for $t \in \{0, 1, \dots, L-1\}$,
$$C^{\#}_{\beta,L}(t) := \sum_{x_2=0}^{L-1} G^{\#}_{\beta,L}(t, x_2) = \frac{1}{L Z^{\#}_{\beta,L}} \sum_{a,b=1}^4 \operatorname{Tr}\!\left(\widehat{Q}^{ab} (T^{\#}_{\beta,L})^t \widehat{Q}^{ab} (T^{\#}_{\beta,L})^{L-t}\right) = \frac{1}{L Z^{\#}_{\beta,L}} \sum_{\alpha, \gamma} c^{\#}_{\alpha\gamma} (\lambda_\alpha^{\#})^t (\lambda_\gamma^{\#})^{L-t}.$$
Summing against $e^{i k_1 t}$ for $k_1 \in \frac{2\pi}{L}\mathbb{Z}$ (so $e^{i k_1 L} = 1$):
- For $\alpha = \gamma$: $\sum_{t=0}^{L-1} e^{i k_1 t} (\lambda_\alpha^{\#})^L = \delta_{k_1, 0} L (\lambda_\alpha^{\#})^L$.
- For $\alpha \ne \gamma$ with $a = \lambda_\alpha^{\#} \ge 0$ and $b = \lambda_\gamma^{\#} \ge 0$ ($a \ne b$): since $c^{\#}_{\alpha\gamma} = c^{\#}_{\gamma\alpha}$, symmetrizing $(a, b) \leftrightarrow (b, a)$ gives
  $$\widetilde{S}_L(a, b; k_1) = \frac{1}{2}\left(\frac{b(b^L - a^L)}{b - e^{i k_1} a} + \frac{a(a^L - b^L)}{a - e^{i k_1} b}\right) = \frac{b^L - a^L}{2} \cdot \frac{b(a - e^{i k_1}b) - a(b - e^{i k_1}a)}{(b - e^{i k_1}a)(a - e^{i k_1}b)} = \frac{(b^L - a^L)(b^2 - a^2)}{2(a^2 + b^2 - 2ab\cos k_1)}.$$
  (Note that $a = 0$ or $b = 0$ is verified directly: if $a = 0, b > 0$, then $\frac{1}{2}(b^L + 0) = \frac{1}{2} b^L$, matching $\frac{b^L \cdot b^2}{2 b^2}$.) Since $a^2 + b^2 - 2ab\cos k_1 = (b - a)^2 + 4ab\sin^2(k_1/2) > 0$ and $(b^L - a^L)(b^2 - a^2) > 0$ whenever $a \ne b$ are non-negative, we have $\widetilde{S}_L(a, b; k_1) > 0$.

**Part 3.** For $a, b \ge 0$ with $a \ne b$ and $k_1 = p_1 = 2\pi/L$,
$$\widetilde{S}_L(a, b; 0) - \widetilde{S}_L(a, b; p_1) = \widetilde{S}_L(a, b; p_1) \cdot \frac{4ab\sin^2(\pi/L)}{(b - a)^2},$$
and whenever $a, b > 0$, $\frac{ab}{(b-a)^2} = \frac{1}{((b/a)^{1/2} - (a/b)^{1/2})^2} = \frac{1}{4\sinh^2(\frac{1}{2}|\log(b/a)|)}$ (while if $a = 0$ or $b = 0$, both sides equal $0$). Substituting into $(\xi^{\#}_{\beta,L})^2 = \frac{1}{4\sin^2(\pi/L)} \frac{F^{\#}_{\beta,L}(0) - F^{\#}_{\beta,L}(p)}{F^{\#}_{\beta,L}(p)}$ gives the exact spectral identity.

To verify strict positivity:
- By Parseval's identity and $c^{\#}_{00} = 0$, $\sum_{\gamma \ge 1} c^{\#}_{0\gamma} = \sum_{a,b} \|\widehat{Q}^{ab} \Omega_0^{\#}\|^2 > 0$ (since $\Omega_0^{\#} > 0$ everywhere and $\widehat{Q}^{ab} \not\equiv 0$). Since $\lambda_0^{\#} > \lambda_\gamma^{\#} \ge 0$, every nonzero $c^{\#}_{0\gamma}$ contributes strictly positively to $F^{\#}_{\beta,L}(p)$, so $F^{\#}_{\beta,L}(p) > 0$.
- Because $\Omega_0^{\mathrm{RP}}$ is unique and positive while $T^{\mathrm{RP}}_{\beta,L}$ commutes with $U_j$, we have $\Omega_0^{\mathrm{RP}} \in \mathcal{H}_L^{\mathrm{even}}$, and since $\widehat{Q}^{ab}$ is $U_j$-invariant, $\widehat{Q}^{ab} \Omega_0^{\mathrm{RP}} \in \mathcal{H}_L^{\mathrm{even}} \setminus \{0\}$. By Part 1, $T^{\#}_{\beta,L}$ is strictly positive-definite on $\mathcal{H}_L^{\mathrm{even}}$ (and on $\mathcal{H}_L$ for $O(4)$), so
  $$\sum_{\gamma \ge 1} c^{\#}_{0\gamma} \lambda_\gamma^{\#} = \sum_{a,b=1}^4 \langle \widehat{Q}^{ab} \Omega_0^{\#}, T^{\#}_{\beta,L} \widehat{Q}^{ab} \Omega_0^{\#} \rangle > 0.$$
  Hence there exists $\gamma \ge 1$ with $c^{\#}_{0\gamma} > 0$ and $\lambda_\gamma^{\#} > 0$, making $w^{\#}_{0\gamma}(p) \cdot \frac{1}{4\sinh^2(m^{\#}_{0\gamma}/2)} > 0$. Thus $F^{\#}_{\beta,L}(0) > F^{\#}_{\beta,L}(p) > 0$ and $\xi^{\#}_{\beta,L} \in (0, \infty)$. $\square$

---

## 5. Theorem 4: Exact $SO(4)$ Gegenbauer Character Expansion, 1D Equivalence, and Exact High-Temperature Separation

Let $U_n(\cos\theta) := \frac{\sin((n+1)\theta)}{\sin\theta}$ ($n \ge 0$) be the Chebyshev polynomials of the second kind (Gegenbauer polynomials $C_n^{(1)}$), and let $I_m(\beta) = \sum_{j=0}^\infty \frac{(\beta/2)^{m+2j}}{j!(m+j)!}$ be the modified Bessel functions of the first kind. Set
$$c_0(\beta) := \frac{2 I_1(\beta)}{\beta}, \qquad r_n(\beta) := \frac{I_{n+1}(\beta)}{I_1(\beta)} \in (0, 1) \quad (n \ge 1).$$

**Theorem 4.**
1. **Exact $SO(4)$ character expansion and odd-harmonic extinction:** For every $\beta > 0$ and $S, S' \in S^3$,
   $$e^{\beta S \cdot S'} = c_0(\beta)\left(1 + \sum_{n=1}^\infty (n+1)\, r_n(\beta)\, U_n(S \cdot S')\right),$$
   $$\cosh(\beta S \cdot S') = c_0(\beta)\left(1 + \sum_{m=1}^\infty (2m+1)\, r_{2m}(\beta)\, U_{2m}(S \cdot S')\right),$$
   converging uniformly on $S^3 \times S^3$. Moreover, the `PC-90857` observable is exact degree-$2$ harmonic: $\operatorname{Tr}(Q_x Q_y) = \frac{1}{4} U_2(S_x \cdot S_y)$, and the convolution identity holds for all $n, m \ge 0$ and $S_1, S_3 \in S^3$:
   $$\int_{S^3} U_n(S_1 \cdot S_2)\, U_m(S_2 \cdot S_3)\, dS_2 = \frac{\delta_{nm}}{n+1}\, U_n(S_1 \cdot S_3).$$
2. **Exact tree and 1D equivalence:** On any finite tree $T$, $G^{\mathrm{RP}}_{\beta,T}(x,y) = G^{\mathrm{O}}_{\beta,T}(x,y) = \frac{3}{4} r_2(\beta)^{\mathrm{dist}_T(x,y)}$ identically for all $\beta > 0$. On the 1D ring $\mathbb{Z}/L\mathbb{Z}$ ($L \ge 4$ even), $\lim_{L \to \infty} G^{\mathrm{RP}}_{\beta,L,1\mathrm{D}}(x) = \lim_{L \to \infty} G^{\mathrm{O}}_{\beta,L,1\mathrm{D}}(x) = \frac{3}{4} r_2(\beta)^{|x|}$ for every $\beta > 0$.
3. **Exact 2D high-temperature expansion and strict separation at $O(\beta^4)$:** On $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ for every even $L \ge 6$, as $\beta \to 0^+$:
   - The correlation difference $G^{\mathrm{O}}_{\beta,L}(x) - G^{\mathrm{RP}}_{\beta,L}(x)$ is given by
     $$G^{\mathrm{O}}_{\beta,L}(x) - G^{\mathrm{RP}}_{\beta,L}(x) = \begin{cases} \frac{1}{128}\beta^4 + O(\beta^6), & x \in \{(\pm 1, 0), (0, \pm 1)\}, \\ \frac{1}{256}\beta^4 + O(\beta^6), & x \in \{(\pm 1, \pm 1)\}, \\ O(\beta^6), & \text{all other } x \in \Lambda_L \setminus \{0\}, \end{cases}$$
     and vanishes identically at $x = 0$.
   - The second-moment correlation lengths satisfy
     $$(\xi^{\mathrm{O}}_{\beta,L})^2 = \frac{\beta^2}{24} + O(\beta^4), \qquad (\xi^{\mathrm{RP}}_{\beta,L})^2 = \frac{\beta^2}{24} + O(\beta^4),$$
     $$(\xi^{\mathrm{O}}_{\beta,L})^2 - (\xi^{\mathrm{RP}}_{\beta,L})^2 = \frac{\beta^4}{48} + O(\beta^6), \qquad \frac{\xi^{\mathrm{RP}}_{\beta,L}}{\xi^{\mathrm{O}}_{\beta,L}} = 1 - \frac{1}{4}\beta^2 + O(\beta^4).$$
   In particular, for every even $L \ge 6$ there exists $\beta_*(L) > 0$ such that $0 < \xi^{\mathrm{RP}}_{\beta,L} < \xi^{\mathrm{O}}_{\beta,L}$ strictly for all $\beta \in (0, \beta_*(L))$.

### Proof of Theorem 4

**Part 1.** In geodesic angle $\theta \in [0, \pi]$ from a fixed pole on $S^3$, $dS$ has density $\frac{2}{\pi}\sin^2\theta\, d\theta$. Thus
$$\int_{S^3} U_n(S \cdot S') U_m(S \cdot S')\, dS' = \frac{2}{\pi} \int_0^\pi \sin((n+1)\theta) \sin((m+1)\theta)\, d\theta = \delta_{nm}.$$
The expansion coefficient of $e^{\beta u}$ is
$$c_n^{\mathrm{O}}(\beta) = \frac{2}{\pi} \int_0^\pi e^{\beta \cos\theta} \sin((n+1)\theta)\sin\theta\, d\theta = \frac{1}{\pi}\int_0^\pi e^{\beta\cos\theta}(\cos(n\theta) - \cos((n+2)\theta))\, d\theta = I_n(\beta) - I_{n+2}(\beta) = \frac{2(n+1)}{\beta} I_{n+1}(\beta) = (n+1) c_0(\beta) r_n(\beta),$$
using the Bessel identity $I_n(\beta) - I_{n+2}(\beta) = \frac{2(n+1)}{\beta} I_{n+1}(\beta)$. Uniform convergence follows from $|U_n(u)| \le n+1$ and $I_{n+1}(\beta) \le \frac{(\beta/2)^{n+1}}{(n+1)!} e^{\beta}$. Since $U_n(-u) = (-1)^n U_n(u)$, averaging $e^{\beta u}$ and $e^{-\beta u}$ kills all odd $n$ and leaves all even $n$ unchanged, proving the $\cosh(\beta S \cdot S')$ expansion.

For $\operatorname{Tr}(Q_x Q_y)$, $U_2(u) = 4u^2 - 1 = 4(u^2 - \frac{1}{4}) = 4\operatorname{Tr}(Q_x Q_y)$.

For the convolution identity: the zonal harmonic $S_2 \mapsto U_n(S_1 \cdot S_2)$ belongs to the irreducible $SO(4)$-module $\mathcal{H}_n(S^3)$ of degree-$n$ harmonic polynomials on $S^3$, whose dimension is $d_n = (n+1)^2$. By $SO(4)$ invariance and Schur's lemma, the integral operator $f \mapsto \int_{S^3} U_n(S_1 \cdot S_2) f(S_2)\, dS_2$ acts as $0$ on $\mathcal{H}_m(S^3)$ for $m \ne n$ and as a scalar $\mu_n$ on $\mathcal{H}_n(S^3)$. Evaluating at $S_3 = S_1$ gives $\mu_n U_n(1) = \int_{S^3} U_n(S_1 \cdot S_2)^2\, dS_2 = 1$, and since $U_n(1) = n+1$, we get $\mu_n = \frac{1}{n+1}$.

**Part 2.** On any finite tree $T$, every $\mathbb{Z}_2$ bond configuration $\sigma \in \{\pm 1\}^{E(T)}$ is gauge-equivalent to $+\mathbf{1}$, so $G^{\mathrm{RP}}_{\beta,T} = G^{\mathrm{O}}_{\beta,T}$. Integrating leaves successively using the convolution identity $\int (n+1) r_n U_n(S_1 \cdot S_2) dS_2 = \delta_{n,0}$ leaves only the unique path from $x$ to $y$ carrying $n=2$ on every edge, giving $\frac{1}{4} \cdot 3 r_2(\beta)^{\mathrm{dist}_T(x,y)} = \frac{3}{4} r_2(\beta)^{\mathrm{dist}_T(x,y)}$. On the 1D ring $\mathbb{Z}/L\mathbb{Z}$, $Z^{\mathrm{O}}_{\beta,L,1\mathrm{D}} = c_0(\beta)^L \sum_{n \ge 0} (n+1)^2 r_n(\beta)^L$ and $Z^{\mathrm{RP}}_{\beta,L,1\mathrm{D}} = c_0(\beta)^L \sum_{m \ge 0} (2m+1)^2 r_{2m}(\beta)^L$; since $0 < r_n(\beta) < 1$ for all $n \ge 1$, the $n=0$ term dominates as $L \to \infty$, yielding $\lim_{L \to \infty} G^{\#}_{\beta,L,1\mathrm{D}}(x) = \frac{3}{4} r_2(\beta)^{|x|}$ for both models.

**Part 3.** Factor out $c_0(\beta)^{|E|}$ from both numerator and denominator and expand $\prod_{e \in E} (1 + \sum_{n_e \ge 1} (n_e + 1) r_{n_e}(\beta) U_{n_e}(e))$ over bond-index assignments $\underline{n} = (n_e)_{e \in E}$. Since $r_n(\beta) = \frac{\beta^n}{2^n (n+1)!}(1 + O(\beta^2))$, each assignment $\underline{n}$ has weight $O(\beta^{\sum_e n_e})$.

Because $U_2(S_0 \cdot S_x)$ is even under $S_v \mapsto -S_v$ at every vertex $v \in V$, an assignment $\underline{n}$ integrates to zero unless the subgraph $E_{\mathrm{odd}}(\underline{n}) := \{e \in E : n_e \text{ odd}\}$ has even degree at every vertex (is Eulerian). For even $L \ge 6$, the shortest cycles of $\Lambda_L$ are precisely the elementary plaquettes $\partial P$ (length $4$). Therefore, any assignment $\underline{n}$ containing at least one odd $n_e$ (the only assignments differing between $O(4)$ and $\mathbb{RP}^3$) satisfies $\sum_{e \in E} n_e \ge |E_{\mathrm{odd}}(\underline{n})| \ge 4$, with equality $\sum_{e \in E} n_e = 4$ if and only if $E_{\mathrm{odd}}(\underline{n}) = \partial P$ for a single plaquette $P \in \mathcal{P}$ with $n_e = 1$ on $\partial P$ and $n_e = 0$ elsewhere.

For a single plaquette $P = (v_0, v_1, v_2, v_3)$ with $n_e = 1$ on all four edges, using $r_1(\beta) = \frac{\beta}{4} + O(\beta^3)$ and the convolution identity $\int_{S^3} (2r_1 U_1(S_a \cdot S_b))(2r_1 U_1(S_b \cdot S_c))\, dS_b = 2 r_1^2 U_1(S_a \cdot S_c)$:
- Integrating out two vertices opposite to any edge $(v_0, v_1)$ of $P$ leaves $(2 r_1 U_1(S_{v_0} \cdot S_{v_1})) (2 r_1^3 U_1(S_{v_0} \cdot S_{v_1})) = 4 r_1^4 U_1(S_{v_0} \cdot S_{v_1})^2 = 4 r_1^4 (U_0 + U_2(S_{v_0} \cdot S_{v_1}))$.
- Integrating out the two opposite corners $v_1, v_3$ relative to the diagonal $(v_0, v_2)$ leaves $(2 r_1^2 U_1(S_{v_0} \cdot S_{v_2}))^2 = 4 r_1^4 (U_0 + U_2(S_{v_0} \cdot S_{v_2}))$.

Hence each plaquette $P$ contributes $4 r_1(\beta)^4 = \frac{\beta^4}{64} + O(\beta^6)$ to $Z^{\mathrm{O}}/c_0^{|E|} - Z^{\mathrm{RP}}/c_0^{|E|}$, and contributes $\frac{1}{4} \cdot 4 r_1(\beta)^4 = r_1(\beta)^4 = \frac{\beta^4}{256} + O(\beta^6)$ to the unnormalized $\operatorname{Tr}(Q_0 Q_x)$ numerator whenever $0, x \in P$ (and $0$ otherwise). Because $G^{\#}_{\beta,L}(x) = O(\beta^2)$ for all $x \ne 0$, the denominator difference $O(\beta^4)$ only shifts $G^{\mathrm{O}}(x) - G^{\mathrm{RP}}(x)$ at $O(\beta^6)$. Counting plaquettes containing both $0$ and $x$ (2 plaquettes for each nearest neighbour $x \in \{(\pm 1,0),(0,\pm 1)\}$, 1 plaquette for each diagonal neighbour $x \in \{(\pm 1,\pm 1)\}$, and 0 otherwise) yields the exact $O(\beta^4)$ table for $G^{\mathrm{O}}_{\beta,L}(x) - G^{\mathrm{RP}}_{\beta,L}(x)$.

Finally, at $O(\beta^2)$ both models receive only the single-bond $n=2$ term $G^{\#}_{\beta,L}(e) = \frac{3}{4} r_2(\beta) + O(\beta^4) = \frac{\beta^2}{32} + O(\beta^4)$ on the 4 nearest neighbours, with $G^{\#}_{\beta,L}(0) = \frac{3}{4}$ and $G^{\#}_{\beta,L}(x) = O(\beta^4)$ for $\|x\|_1 \ge 2$. Thus
$$F^{\#}_{\beta,L}(p) = \frac{3}{4} + O(\beta^2), \qquad F^{\#}_{\beta,L}(0) - F^{\#}_{\beta,L}(p) = 2(1 - \cos(2\pi/L)) \cdot \frac{\beta^2}{32} + O(\beta^4) = 4\sin^2(\pi/L) \cdot \frac{\beta^2}{32} + O(\beta^4),$$
giving $(\xi^{\#}_{\beta,L})^2 = \frac{1/32}{3/4}\beta^2 + O(\beta^4) = \frac{\beta^2}{24} + O(\beta^4)$. For the difference $\delta G(x) := G^{\mathrm{O}}(x) - G^{\mathrm{RP}}(x)$, since $F^{\mathrm{O}}(p) - F^{\mathrm{RP}}(p) = O(\beta^4)$ while $F^{\mathrm{O}}(0) - F^{\mathrm{O}}(p) = O(\beta^2)$, the denominator difference enters only at $O(\beta^6)$, while
$$\big(F^{\mathrm{O}}(0) - F^{\mathrm{O}}(p)\big) - \big(F^{\mathrm{RP}}(0) - F^{\mathrm{RP}}(p)\big) = \sum_{x \in \Lambda_L} (1 - \cos(2\pi x_1 / L))\, \delta G(x)$$
$$= 2\sin^2(\pi/L)\left(2 \cdot \frac{1}{128} + 4 \cdot \frac{1}{256}\right)\beta^4 + O(\beta^6) = 4\sin^2(\pi/L) \cdot \frac{\beta^4}{64} + O(\beta^6).$$
Dividing by $4\sin^2(\pi/L) \cdot \frac{3}{4}$ gives $(\xi^{\mathrm{O}}_{\beta,L})^2 - (\xi^{\mathrm{RP}}_{\beta,L})^2 = \frac{\beta^4}{48} + O(\beta^6)$, and dividing by $(\xi^{\mathrm{O}}_{\beta,L})^2 = \frac{\beta^2}{24} + O(\beta^4)$ gives $(\xi^{\mathrm{RP}}_{\beta,L} / \xi^{\mathrm{O}}_{\beta,L})^2 = 1 - \frac{1}{2}\beta^2 + O(\beta^4)$, hence $\xi^{\mathrm{RP}}_{\beta,L} / \xi^{\mathrm{O}}_{\beta,L} = 1 - \frac{1}{4}\beta^2 + O(\beta^4)$. $\square$

*(Remark on $L = 4$: For $L = 4$, wrap-around cycles of length $4$ add $1$ extra 4-cycle to each of $(\pm 1, 0)$ and $1$ to $(2, 0)$, shifting the $O(\beta^4)$ coefficient of $(\xi^{\mathrm{O}}_{\beta,4})^2 - (\xi^{\mathrm{RP}}_{\beta,4})^2$ while preserving strict positivity.)*

---

## 6. Theorem 5: Exact Local Vortex-Free Radon–Nikodym Equivalence and Constrained-Model Theorem

Let $B \subset \mathbb{Z}^2$ be any finite simply-connected lattice domain (e.g., an $R \times R$ square box with free boundary conditions), with bond set $E(B)$ and plaquette set $\mathcal{P}(B)$. Define the spin-vortex-free event and the all-positive-bond event:
$$\mathcal{E}_{\mathrm{vf}}(B) := \left\{S \in (S^3)^B : S_x \cdot S_y \ne 0\ \forall \langle xy\rangle \in E(B),\ \prod_{e \in \partial P} \operatorname{sgn}(S_x \cdot S_y) = +1\ \forall P \in \mathcal{P}(B)\right\},$$
$$\mathcal{E}_+(B) := \left\{S \in (S^3)^B : S_x \cdot S_y > 0\ \forall \langle xy\rangle \in E(B)\right\}.$$

**Theorem 5.**
1. **Exact conditional Radon–Nikodym identity:** For every $\beta > 0$ and every local-sign-invariant bounded measurable observable $\mathcal{O}$ on $(S^3)^B$,
   $$\mathbb{E}^{\mathrm{RP}}_{\beta,B}\!\left[\mathcal{O}(S) \mid \mathcal{E}_{\mathrm{vf}}(B)\right] = \frac{\mathbb{E}^{\mathrm{O}}_{\beta,B}\!\left[\mathcal{O}(\tilde S)\, R_B(\tilde S) \mid \mathcal{E}_+(B)\right]}{\mathbb{E}^{\mathrm{O}}_{\beta,B}\!\left[R_B(\tilde S) \mid \mathcal{E}_+(B)\right]}, \qquad R_B(\tilde S) := \prod_{e = \langle xy\rangle \in E(B)} \left(1 + e^{-2\beta \tilde S_x \cdot \tilde S_y}\right).$$
2. **Exact constrained-model equivalence:** For any threshold $c \in (1/\sqrt{2}, 1)$, define the constrained domains $\mathcal{C}^{\mathrm{RP}}_c(B) := \{S : |S_x \cdot S_y| \ge c\ \forall e \in E(B)\}$ and $\mathcal{C}^{\mathrm{O}}_c(B) := \{S : S_x \cdot S_y \ge c\ \forall e \in E(B)\}$. Then $\mathcal{C}^{\mathrm{RP}}_c(B) \subseteq \mathcal{E}_{\mathrm{vf}}(B)$ deterministically, and:
   - for the bond weight $e^{\beta |S_x \cdot S_y|}$ vs. $e^{\beta S_x \cdot S_y}$, every local-sign-invariant expectation is **identically equal**: $\mathbb{E}^{\mathrm{RP}, |\cdot|}_{\beta,B}[\mathcal{O} \mid \mathcal{C}^{\mathrm{RP}}_c(B)] = \mathbb{E}^{\mathrm{O}}_{\beta,B}[\mathcal{O} \mid \mathcal{C}^{\mathrm{O}}_c(B)]$;
   - for the exact `PC-90857` weight $\cosh(\beta S_x \cdot S_y)$, the Radon–Nikodym factor satisfies $1 \le R_B(\tilde S) \le (1 + e^{-2\beta c})^{|E(B)|}$ pointwise on $\mathcal{C}^{\mathrm{O}}_c(B)$.

### Proof of Theorem 5

**Part 1.** For any $S \in \mathcal{E}_{\mathrm{vf}}(B)$, define $\sigma_e(S) := \operatorname{sgn}(S_x \cdot S_y) \in \{\pm 1\}$ on each $e \in E(B)$. By definition of $\mathcal{E}_{\mathrm{vf}}(B)$, $\prod_{e \in \partial P} \sigma_e(S) = +1$ for every plaquette $P \in \mathcal{P}(B)$. Because $B$ is simply connected, discrete cohomology $H^1(B; \mathbb{Z}_2) = 0$ implies that there exist exactly two sign assignments $\eta, -\eta \in \{\pm 1\}^B$ such that $\sigma_{\langle xy\rangle}(S) = \eta_x \eta_y$ for all $\langle xy\rangle \in E(B)$. Hence the map $(\eta, \tilde S) \mapsto (\eta_x \tilde S_x)_{x \in B}$ from $(\{\pm 1\}^B / \{\pm 1\}) \times \mathcal{E}_+(B)$ onto $\mathcal{E}_{\mathrm{vf}}(B)$ is a measure-preserving bijection (up to the $2^{|B|-1}$-to-$1$ constant factor). On $\mathcal{E}_+(B)$, $|S_x \cdot S_y| = \tilde S_x \cdot \tilde S_y > 0$, so
$$\prod_{e \in E(B)} \cosh(\beta S_x \cdot S_y) = 2^{-|E(B)|} \prod_{e \in E(B)} e^{\beta \tilde S_x \cdot \tilde S_y}\, \left(1 + e^{-2\beta \tilde S_x \cdot \tilde S_y}\right) = 2^{-|E(B)|} R_B(\tilde S) \prod_{e \in E(B)} e^{\beta \tilde S_x \cdot \tilde S_y}.$$
Integrating against $\mathcal{O}(S) = \mathcal{O}(\tilde S)$ and dividing by the corresponding integral with $\mathcal{O} \equiv 1$ cancels $2^{|B|-1} \cdot 2^{-|E(B)|}$ and yields Part 1.

**Part 2.** If $S \in \mathcal{C}^{\mathrm{RP}}_c(B)$ with $c > 1/\sqrt{2}$, then on every plaquette $P \in \mathcal{P}(B)$, $\sum_{e \in \partial P} |S_x \cdot S_y| \ge 4c > 2\sqrt{2}$. By Theorem 2 Part 2, no plaquette can be frustrated, so $\mathcal{C}^{\mathrm{RP}}_c(B) \subseteq \mathcal{E}_{\mathrm{vf}}(B)$. Replacing $\cosh(\beta u)$ by $e^{\beta |u|}$ removes the factor $R_B(\tilde S)$, giving exact identity of all local-sign-invariant expectations; with $\cosh(\beta u)$, $\tilde S_x \cdot \tilde S_y \ge c$ immediately yields $1 \le R_B(\tilde S) \le (1 + e^{-2\beta c})^{|E(B)|}$. $\square$

---

## 7. Theorem 6: Exact Second-Moment Ratio Identity and Conditional Reduction of `PC-90857`

Define the correlation-function difference $\delta_{\beta,L}(x) := G^{\mathrm{RP}}_{\beta,L}(x) - G^{\mathrm{O}}_{\beta,L}(x)$ and the two normalized Fourier-moment discrepancy functionals:
$$\eta^{(0)}_{\beta,L} := \frac{\sum_{x \in \Lambda_L} \cos(p \cdot x)\, \delta_{\beta,L}(x)}{F^{\mathrm{O}}_{\beta,L}(p)}, \qquad \eta^{(2)}_{\beta,L} := \frac{\sum_{x \in \Lambda_L} (1 - \cos(p \cdot x))\, \delta_{\beta,L}(x)}{F^{\mathrm{O}}_{\beta,L}(0) - F^{\mathrm{O}}_{\beta,L}(p)}.$$

**Theorem 6 (Exact Conditional Reduction).**
1. **Exact algebraic ratio identity:** For every $\beta > 0$ and every even $L \ge 4$, $1 + \eta^{(0)}_{\beta,L} > 0$, $1 + \eta^{(2)}_{\beta,L} > 0$, and
   $$\left(\frac{\xi^{\mathrm{RP}}_{\beta,L}}{\xi^{\mathrm{O}}_{\beta,L}}\right)^2 = \frac{1 + \eta^{(2)}_{\beta,L}}{1 + \eta^{(0)}_{\beta,L}}, \qquad \left(\frac{\xi^{\mathrm{RP}}_{\beta,L}}{\xi^{\mathrm{O}}_{\beta,L}}\right)^2 - 1 = \frac{\eta^{(2)}_{\beta,L} - \eta^{(0)}_{\beta,L}}{1 + \eta^{(0)}_{\beta,L}}.$$
   Moreover, by Theorem 1,
   $$\delta_{\beta,L}(x) = \sum_{\sigma \in \Sigma \setminus \Sigma_{++}} W_{\beta,L}(\sigma)\, \big(G_{\beta,L;\sigma}(x) - G^{\mathrm{O}}_{\beta,L}(x)\big).$$
2. **Exact reduction of the `PC-90857` Task:** The `PC-90857` Task holds if and only if
   $$\lim_{\beta \to \infty} \limsup_{\substack{L \to \infty \\ L\text{ even}}} \left|\frac{\eta^{(2)}_{\beta,L} - \eta^{(0)}_{\beta,L}}{1 + \eta^{(0)}_{\beta,L}}\right| = 0.$$
   In particular, the Task holds if both $\limsup_{L \to \infty} |\eta^{(0)}_{\beta,L}| \to 0$ and $\limsup_{L \to \infty} |\eta^{(2)}_{\beta,L}| \to 0$ as $\beta \to \infty$, and the Milestone ($0 < c \le \xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L} \le C$) holds if and only if $(1 + \eta^{(2)}_{\beta,L})/(1 + \eta^{(0)}_{\beta,L})$ stays uniformly bounded above and away from $0$ for large $\beta$ and large even $L$.
3. **Exact isolation of the remaining scale-$\xi$ obstruction:** Theorem 2 proves unconditionally that the single-plaquette vortex density decays exponentially in $\beta$ uniformly in $L$ with rate at least $2 - \sqrt{2} \approx 0.5858$. Because the expected $O(4)$ correlation area scales as $(\xi^{\mathrm{O}}_\beta)^2 \sim c\, \beta^{-1} e^{2\pi\beta}$ and $2 - \sqrt{2} < 2\pi$, the single-plaquette chessboard bound alone does not force a correlation-scale box of side $\xi^{\mathrm{O}}_\beta$ to be vortex-free; resolving the Task reduces precisely to controlling the effect of $\mathbb{Z}_2$-vortex configurations in $\Sigma \setminus \Sigma_{++}$ on the two moment ratios $\eta^{(0)}_{\beta,L}$ and $\eta^{(2)}_{\beta,L}$ at length scales $r \sim \xi^{\mathrm{O}}_\beta$.

### Proof of Theorem 6

By Theorem 3, $F^{\mathrm{O}}_{\beta,L}(p) > 0$, $F^{\mathrm{RP}}_{\beta,L}(p) > 0$, $F^{\mathrm{O}}_{\beta,L}(0) - F^{\mathrm{O}}_{\beta,L}(p) > 0$, and $F^{\mathrm{RP}}_{\beta,L}(0) - F^{\mathrm{RP}}_{\beta,L}(p) > 0$. By reflection symmetry $x \mapsto -x$ of $\Lambda_L$, $G^{\#}_{\beta,L}(-x) = G^{\#}_{\beta,L}(x)$, so $F^{\#}_{\beta,L}(p) = \sum_{x \in \Lambda_L} \cos(p \cdot x) G^{\#}_{\beta,L}(x)$ and $F^{\#}_{\beta,L}(0) - F^{\#}_{\beta,L}(p) = \sum_{x \in \Lambda_L} (1 - \cos(p \cdot x)) G^{\#}_{\beta,L}(x)$. Hence
$$F^{\mathrm{RP}}_{\beta,L}(p) = F^{\mathrm{O}}_{\beta,L}(p)(1 + \eta^{(0)}_{\beta,L}), \qquad F^{\mathrm{RP}}_{\beta,L}(0) - F^{\mathrm{RP}}_{\beta,L}(p) = \big(F^{\mathrm{O}}_{\beta,L}(0) - F^{\mathrm{O}}_{\beta,L}(p)\big)(1 + \eta^{(2)}_{\beta,L}),$$
so $1 + \eta^{(0)}_{\beta,L} > 0$, $1 + \eta^{(2)}_{\beta,L} > 0$, and dividing $(\xi^{\mathrm{RP}}_{\beta,L})^2$ by $(\xi^{\mathrm{O}}_{\beta,L})^2$ cancels the factor $\frac{1}{4\sin^2(\pi/L)}$ and gives $(\xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L})^2 = (1 + \eta^{(2)}_{\beta,L})/(1 + \eta^{(0)}_{\beta,L})$. The gauge-field formula for $\delta_{\beta,L}(x)$ follows from Theorem 1 Parts 1 and 3, since $G_{\beta,L;\sigma}(x) - G^{\mathrm{O}}_{\beta,L}(x) = 0$ identically for all $\sigma \in \Sigma_{++}$.

For Part 2, for any $r > 0$, $|r - 1| = |r^2 - 1| / (r + 1) \le |r^2 - 1|$ and $|r^2 - 1| = |r - 1|(r + 1)$, so $r \to 1$ if and only if $r^2 - 1 \to 0$. Applying this to $r = \xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L}$ proves Part 2. Part 3 is the direct comparison of the proved rate $2 - \sqrt{2} < 2\pi$ with the correlation-area exponent. $\square$
