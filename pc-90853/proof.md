# Rigorous Structural, Cluster-Expansion, and Perturbation-Selection Theorems for Translation-Invariant Glass Phases on $\mathbb{Z}^3$ (`PC-90853`)

**Problem:** Physics Commons `PC-90853` (issue `#7060`: *Can a glass be a stable phase of matter?*).  
**Scope & Honesty Statement:** This document establishes five self-contained theorems advancing `PC-90853`—both for general translation-invariant, finite-range interactions $\Phi$ on $S^{\mathbb{Z}^3}$ without quenched disorder and for the benchmark 3D $\mathbb{F}_2$-polynomial model $H$ introduced in the problem statement. The **Main Task** (existence or non-existence of a finite-range interaction on $\mathbb{Z}^3$ with a stable glass phase under all small finite-range perturbations), **Milestone 1** (unique translation-invariant ground-state measure on $\mathbb{Z}^3$ with strong mixing (G2) and non-trivial support), and **Milestone 2** (unique translation-invariant Gibbs state on $\mathbb{Z}^3$ that is a glass state) remain **OPEN** and are not claimed here. Much of the qualitative structure for $H$ is an instance of the classical theory of ferromagnetic abelian lattice systems (Slawny 1976; Holsztyński–Slawny 1979; Bricmont–Lebowitz–Pfister 1981; Pfister 1982; Miękisz 1984); the section *Relation to prior theory and what is new* at the end states precisely which parts are classical and which are claimed as new (revision of 2026-12-28).

---

## 0. Exact Setting and Notation (`PC-90853`)

Let $S$ be a finite single-spin state space on $\mathbb{Z}^3$, with configuration space $\Omega = S^{\mathbb{Z}^3}$ endowed with the product topology and Borel $\sigma$-algebra $\mathcal{F}$. Let $\tau_x : \Omega \to \Omega$ denote translation by $x \in \mathbb{Z}^3$, $(\tau_x \omega)_y = \omega_{y+x}$, and $(\tau_x f)(\omega) = f(\tau_x \omega)$. For $R \in \mathbb{Z}_{\ge 0}$, let $\Lambda_R = [-R, R]^3 \cap \mathbb{Z}^3$ be the cube of side $2R+1$ around the origin, let $\mathcal{F}_R = \sigma(\omega_y : y \notin \Lambda_R)$ be the external $\sigma$-algebra outside $\Lambda_R$, and let $\mathcal{T} = \bigcap_{R \ge 0} \mathcal{F}_R$ be the tail $\sigma$-algebra.

A translation-invariant, finite-range interaction $\Phi = (\Phi_X)_{X \Subset \mathbb{Z}^3}$ assigns to each finite $X \subset \mathbb{Z}^3$ a real-valued function $\Phi_X : S^X \to \mathbb{R}$ (finite values, no hard constraints, no quenched disorder) with $\Phi_{X+x} = \Phi_X \circ \tau_x$ and $\Phi_X \equiv 0$ whenever $\operatorname{diam}(X) > r$ for some finite range $r$. Its norm is
$$\|\Phi\| := \sum_{X \ni 0} \sup_{\omega \in \Omega} |\Phi_X(\omega)| < \infty,$$
and its per-site energy observable is $A_\Phi := \sum_{X \ni 0} |X|^{-1} \Phi_X$. Let $\mathcal{G}(\Phi)$ denote the Choquet simplex of DLR Gibbs states of $\Phi$ with finite-volume specifications $\gamma_\Lambda^\Phi(\cdot \mid \eta)$, let $\operatorname{ex}\mathcal{G}(\Phi)$ be its set of extreme points, and let $\mathcal{G}_{\mathrm{ti}}(\Phi)$ be the set of translation-invariant Gibbs states of $\Phi$.

A Gibbs state $\mu \in \mathcal{G}(\Phi)$ is a **glass state** if:
- **(G1)** $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$ (translation invariance);
- **(G2)** $\mu(f \, \tau_x h) \to \mu(f)\mu(h)$ as $|x| \to \infty$ for all local observables $f, h$ (strong mixing / no static order);
- **(G3)** for some local observable $f$,
  $$q_f(\mu) := \lim_{R\to\infty} \operatorname{Var}_\mu\bigl(\mathbb{E}_\mu[f \mid \mathcal{F}_R]\bigr) > 0.$$

The **benchmark model** in `PC-90853` has $S = \{-1, +1\}$ and Hamiltonian
$$H = -\sum_{r \in \mathbb{Z}^3} \bigl(\sigma_r \sigma_{r+\hat x} \sigma_{r+\hat z} + \sigma_r \sigma_{r+\hat y} \sigma_{r+\hat z} \sigma_{r+2\hat z}\bigr),$$
with interaction $\Phi = \beta H$ ($\beta > 0$) and magnetic-field perturbation $\Phi(\beta, h) = \beta H - h \sum_{r \in \mathbb{Z}^3} \sigma_r$.

---

## Theorem 1 (Exact Extremal-Decomposition Characterization, Countable-Extremal / Periodic-Orbit No-Go, and Dobrushin Glass-Exclusion Ball)

Let $S$ be any finite set and $\Phi$ any translation-invariant, finite-range interaction on $\mathbb{Z}^3$. For any $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$, let
$$\mu = \int_{\operatorname{ex}\mathcal{G}(\Phi)} \nu \, d\rho_\mu(\nu)$$
be its unique extremal (Dynkin–Föllmer–Preston) Gibbs decomposition, where $\rho_\mu$ is a $\mathbb{Z}^3$-invariant Borel probability measure on $\operatorname{ex}\mathcal{G}(\Phi)$. For any local observable $f$, define the continuous affine functional $F_f : \operatorname{ex}\mathcal{G}(\Phi) \to \mathbb{R}$ by $F_f(\nu) := \nu(f)$.

**(a) Exact dynamical characterization and freezing identity.**
For every local observable $f$,
$$q_f(\mu) = \operatorname{Var}_\mu\bigl(\mathbb{E}_\mu[f \mid \mathcal{T}]\bigr) = \operatorname{Var}_{\rho_\mu}(F_f),$$
and for every pair of local observables $f, h$,
$$\lim_{|x|\to\infty} \left(\mu(f \, \tau_x h) - \int_{\operatorname{ex}\mathcal{G}(\Phi)} F_f(\nu)\, F_h(\tau_x^{-1}\nu)\, d\rho_\mu(\nu)\right) = 0.$$
Consequently, $\mu$ is a glass state (G1)–(G3) **if and only if** the $\mathbb{Z}^3$-dynamical system $(\operatorname{ex}\mathcal{G}(\Phi), \rho_\mu, \tau)$ is **strongly mixing and non-atomic** (equivalently, strongly mixing and not a Dirac point mass).

**(b) Countable-extremal and periodic-orbit obstructions.**
In any glass state $\mu$ of $\Phi$:
1. Every singleton $\{\nu\} \subset \operatorname{ex}\mathcal{G}(\Phi)$ satisfies $\rho_\mu(\{\nu\}) = 0$; in particular, $\operatorname{supp}(\rho_\mu)$ is uncountable and has no isolated points. Thus, if $\operatorname{ex}\mathcal{G}(\Phi)$ is finite or countable, $\Phi$ admits **no glass state**.
2. Let $\mathcal{P}_{\mathrm{per}} := \{\nu \in \operatorname{ex}\mathcal{G}(\Phi) : \exists\, a \in \mathbb{Z}^3 \setminus \{0\} \text{ with } \tau_a \nu = \nu\}$ be the Borel set of extremal Gibbs states with a nonzero period. Then $\rho_\mu(\mathcal{P}_{\mathrm{per}}) = 0$.

**(c) Universal Birkhoff balance across extremal components.**
If $\mu$ is a glass state of $\Phi$, then for every local observable $g$ and $\rho_\mu$-almost every $\nu \in \operatorname{ex}\mathcal{G}(\Phi)$,
$$\lim_{L\to\infty} \frac{1}{|\Lambda_L|} \sum_{x \in \Lambda_L} \nu(\tau_x g) = \mu(g).$$

**(d) Explicit Dobrushin glass-exclusion ball.**
Define the Dobrushin interdependence bound
$$\alpha(\Phi) := \sum_{y \in \mathbb{Z}^3 \setminus \{0\}} \tanh\!\left(\sum_{X \supset \{0, y\}} \sup_{\omega} |\Phi_X(\omega)|\right).$$
If $\alpha(\Phi) < 1$, then $\mathcal{G}(\Phi)$ is a singleton $\{\mu\}$, which is extremal ($q_f(\mu) = 0$ for all local $f$), and $\Phi + \Psi$ admits **no glass state** for every translation-invariant perturbation $\Psi$ of range $\le r$ with $\|\Psi\| < \frac{1 - \alpha(\Phi)}{M_r - 1}$, where $M_r := \max\{|X| : \operatorname{diam}(X) \le r\}$. For the benchmark model $\Phi = \beta H$, the origin has exactly $14$ interacting neighbors ($2$ at $(0,0,\pm 1)$ of multiplicity $3$ and $12$ of multiplicity $1$; total incidence $18$), so
$$\alpha(\beta H) \le 2\tanh(3\beta) + 12\tanh(\beta) < 18\beta,$$
certifying that $\beta H$ has a unique Gibbs state and **no glass state** for every $0 \le \beta \le \frac{1}{18}$ (at $\beta = \frac{1}{18}$, $\alpha(\beta H) \le \frac{386974934}{388283893} < 1$).

### Proof of Theorem 1

**(a)** Since $\mathcal{F}_{R+1} \subset \mathcal{F}_R$ is a decreasing filtration with $\bigcap_{R \ge 0} \mathcal{F}_R = \mathcal{T}$, backward martingale convergence in $L^2(\mu)$ yields $\mathbb{E}_\mu[f \mid \mathcal{F}_R] \to \mathbb{E}_\mu[f \mid \mathcal{T}]$ in $L^2(\mu)$ as $R \to \infty$, hence
$$q_f(\mu) = \lim_{R\to\infty} \operatorname{Var}_\mu(\mathbb{E}_\mu[f \mid \mathcal{F}_R]) = \operatorname{Var}_\mu(\mathbb{E}_\mu[f \mid \mathcal{T}]).$$
By the extremal Gibbs decomposition (Georgii, *Gibbs Measures and Phase Transitions*, Theorem 7.26), there is a tail-measurable map $\omega \mapsto \nu_\omega \in \operatorname{ex}\mathcal{G}(\Phi)$ with pushforward $\rho_\mu$ such that $\mathbb{E}_\mu[f \mid \mathcal{T}](\omega) = \nu_\omega(f) = F_f(\nu_\omega)$ $\mu$-a.s. Therefore $q_f(\mu) = \operatorname{Var}_{\rho_\mu}(F_f)$.

Next, fix local observables $f, h$, say with $f$ supported in $\Lambda_{r_0}$ and $h$ supported in $\Lambda_{r_1}$. For any $\nu \in \operatorname{ex}\mathcal{G}(\Phi)$ and any $x \in \mathbb{Z}^3$ with $\|x\|_\infty > r_0 + r_1$, the shifted observable $\tau_x h$ is $\mathcal{F}_{\|x\|_\infty - r_1 - 1}$-measurable. Conditioning on $\mathcal{F}_{R_x}$ with $R_x := \|x\|_\infty - r_1 - 1$ gives
$$\bigl|\nu(f \, \tau_x h) - \nu(f)\nu(\tau_x h)\bigr| = \bigl|\nu\bigl((\mathbb{E}_\nu[f \mid \mathcal{F}_{R_x}] - \nu(f))\, \tau_x h\bigr)\bigr| \le \|h\|_\infty \, \nu\bigl(|\mathbb{E}_\nu[f \mid \mathcal{F}_{R_x}] - \nu(f)|\bigr).$$
Because $\nu$ is extremal, $\mathcal{T}$ is $\nu$-trivial (Georgii, Theorem 7.7), so $\mathbb{E}_\nu[f \mid \mathcal{F}_{R_x}] \to \nu(f)$ in $L^1(\nu)$ as $|x| \to \infty$. Moreover, $|\nu(f\,\tau_x h) - \nu(f)\nu(\tau_x h)| \le 2\|f\|_\infty\|h\|_\infty$ uniformly in $\nu$ and $x$. Integrating against $\rho_\mu$ and applying the Dominated Convergence Theorem yields
$$\lim_{|x|\to\infty} \left(\mu(f\,\tau_x h) - \int_{\operatorname{ex}\mathcal{G}(\Phi)} \nu(f)\nu(\tau_x h)\,d\rho_\mu(\nu)\right) = 0,$$
and by definition $\nu(\tau_x h) = (\tau_x^{-1}\nu)(h) = F_h(\tau_x^{-1}\nu)$. Thus (G2) holds if and only if
$$\lim_{|x|\to\infty} \int F_f(\nu)\, F_h(\tau_x^{-1}\nu)\, d\rho_\mu(\nu) = \left(\int F_f\,d\rho_\mu\right)\left(\int F_h\,d\rho_\mu\right)$$
for all local $f, h$.

*(G2) implies strong mixing of $\rho_\mu$ (repaired 2026-12-28).* Checking the displayed limit only for the functionals $F_f$ is not enough: the algebra they generate also contains products $F_{f_1}F_{f_2}$, whose correlations are not controlled by the display. We argue on $\Omega$ instead. Local observables are dense in $L^2(\mu)$ (cylinder events generate $\mathcal{F}$), and $G \mapsto G \circ \tau_x$ is an isometry of $L^2(\mu)$ because $\mu$ is translation invariant. Given $G_1, G_2 \in L^2(\mu)$ and $\varepsilon > 0$, pick local $f, h$ with $\|G_1 - f\|_2, \|G_2 - h\|_2 \le \varepsilon$; then $|\mu(G_1\, G_2 \circ \tau_x) - \mu(f\, \tau_x h)| \le \varepsilon(\|G_2\|_2 + \|f\|_2)$ and $|\mu(G_1)\mu(G_2) - \mu(f)\mu(h)| \le \varepsilon(\|G_2\|_2 + \|f\|_2)$, so (G2) gives $\mu(G_1\, G_2 \circ \tau_x) \to \mu(G_1)\mu(G_2)$: the system $(\Omega, \mu, \tau)$ is strongly mixing. Next, let $\pi(\omega) := \nu_\omega$. Since $\mathcal{T}$ is translation invariant and $\mu$ is translation invariant, $\mathbb{E}_\mu[g \mid \mathcal{T}] \circ \tau_x = \mathbb{E}_\mu[g \circ \tau_x \mid \mathcal{T}]$ $\mu$-a.s. for every local $g$; applying this to a countable convergence-determining family of local $g$ gives $\pi(\tau_x \omega) = \tau_x^{-1}\pi(\omega)$ for $\mu$-a.e. $\omega$ and all $x$ (with the convention $(\tau_x^{-1}\nu)(g) = \nu(\tau_x g)$ used above). Thus $\pi$ is an equivariant factor map from $(\Omega, \mu, \tau)$ onto $(\operatorname{ex}\mathcal{G}(\Phi), \rho_\mu, \tau^{-1})$, and for Borel $B, C \subset \operatorname{ex}\mathcal{G}(\Phi)$,
$$\rho_\mu(B \cap \tau_x C) = \mu\bigl(\pi^{-1}B \cap \tau_x^{-1}\pi^{-1}C\bigr) \xrightarrow{|x|\to\infty} \mu(\pi^{-1}B)\,\mu(\pi^{-1}C) = \rho_\mu(B)\,\rho_\mu(C).$$
Since $|x| \to \infty$ is symmetric under $x \mapsto -x$, this is strong mixing of $(\operatorname{ex}\mathcal{G}(\Phi), \rho_\mu, \tau)$. Conversely, if $\rho_\mu$ is strongly mixing, then $\int F_f\,(F_h \circ \tau_x^{-1})\,d\rho_\mu \to \int F_f\,d\rho_\mu \int F_h\,d\rho_\mu$ because $F_f, F_h \in L^2(\rho_\mu)$, and the display gives (G2). Hence (G2) holds if and only if $(\operatorname{ex}\mathcal{G}(\Phi), \rho_\mu, \tau)$ is strongly mixing. Finally, (G3) holds if and only if $F_f$ is non-constant $\rho_\mu$-a.s. for some local $f$, i.e., $\rho_\mu$ is not a Dirac point mass; for a strongly mixing measure, non-Dirac is equivalent to non-atomic by part (b) below.

**(b)** Suppose $\rho_\mu(\{\nu_0\}) = p > 0$ for some $\nu_0 \in \operatorname{ex}\mathcal{G}(\Phi)$. Apply strong mixing to $A = \{\nu_0\}$: $\rho_\mu(A \cap \tau_x A) \to p^2$ as $|x| \to \infty$. Since $A$ is a singleton, $\rho_\mu(A \cap \tau_x A)$ takes only the values $0$ and $p$. Thus either $p^2 = 0$ (contradicting $p > 0$) or $p^2 = p$, forcing $p = 1$, i.e., $\rho_\mu = \delta_{\nu_0}$, which contradicts (G3). Hence $\rho_\mu$ has no atoms, so $\operatorname{supp}(\rho_\mu)$ is uncountable and perfect; if $\operatorname{ex}\mathcal{G}(\Phi)$ is countable, no non-atomic probability measure exists on it.

For periodic extremal states, write $\mathcal{P}_{\mathrm{per}} = \bigcup_{a \in \mathbb{Z}^3 \setminus \{0\}} \mathcal{P}_a$, where $\mathcal{P}_a = \{\nu \in \operatorname{ex}\mathcal{G}(\Phi) : \tau_a \nu = \nu\}$. For each fixed $a \neq 0$, $\mathcal{P}_a$ is $\tau_{na}$-invariant for every $n \in \mathbb{Z}$. Taking $x = na$ with $n \to \infty$ in strong mixing of $\rho_\mu$ gives
$$\rho_\mu(\mathcal{P}_a) = \rho_\mu(\mathcal{P}_a \cap \tau_{na}\mathcal{P}_a) \xrightarrow{n\to\infty} \rho_\mu(\mathcal{P}_a)^2,$$
so $\rho_\mu(\mathcal{P}_a) \in \{0, 1\}$. If $\rho_\mu(\mathcal{P}_a) = 1$, then for every local $f$, $F_f \circ \tau_{na} = F_f$ $\rho_\mu$-a.s. for all $n \ge 1$, so strong mixing along $x = na$ gives $\int F_f^2\,d\rho_\mu = (\int F_f\,d\rho_\mu)^2$, i.e., $q_f(\mu) = \operatorname{Var}_{\rho_\mu}(F_f) = 0$ for all local $f$, contradicting (G3). Therefore $\rho_\mu(\mathcal{P}_a) = 0$ for every $a \neq 0$, and countable additivity yields $\rho_\mu(\mathcal{P}_{\mathrm{per}}) = 0$.

**(c)** Strong mixing (G2) implies $\mathbb{Z}^3$-ergodicity of $\mu$. By the multidimensional Birkhoff ergodic theorem, for every local observable $g$,
$$S_L(g)(\omega) := \frac{1}{|\Lambda_L|} \sum_{x \in \Lambda_L} (\tau_x g)(\omega) \xrightarrow{L\to\infty} \mu(g) \quad \mu\text{-a.s.}$$
Taking the conditional expectation given $\mathcal{T}$ (using boundedness $|S_L(g)| \le \|g\|_\infty$ and Dominated Convergence for conditional expectations),
$$\frac{1}{|\Lambda_L|} \sum_{x \in \Lambda_L} \nu_\omega(\tau_x g) = \mathbb{E}_\mu[S_L(g) \mid \mathcal{T}](\omega) \xrightarrow{L\to\infty} \mu(g) \quad \mu\text{-a.s.},$$
which is equivalent to $\lim_{L\to\infty} |\Lambda_L|^{-1} \sum_{x \in \Lambda_L} \nu(\tau_x g) = \mu(g)$ for $\rho_\mu$-a.e. $\nu \in \operatorname{ex}\mathcal{G}(\Phi)$.

**(d)** For two probability distributions $p, q$ on $S$ with $q_s \propto p_s e^{a_s}$ and $\operatorname{osc}(a) := \max_s a_s - \min_s a_s \le \Delta$, we claim $\|p - q\|_{\mathrm{TV}} \le \tanh(\Delta/4)$. Indeed, shifting $a_s$ by a constant we may assume $|a_s| \le \Delta/2$. Let $A = \{s : q_s > p_s\}$ and $t = p(A) \in (0, 1)$. Then
$$\|p - q\|_{\mathrm{TV}} = q(A) - p(A) \le \frac{t e^{\Delta/2}}{t e^{\Delta/2} + (1-t) e^{-\Delta/2}} - t,$$
whose maximum over $t \in [0, 1]$ is attained at $t = (1 + e^{\Delta/2})^{-1}$, giving $1 - 2(1 + e^{\Delta/2})^{-1} = \tanh(\Delta/4)$.

For the single-site specification $\gamma_{\{0\}}^\Phi(\cdot \mid \eta)$, changing $\eta_y \to \eta'_y$ at a single site $y \neq 0$ changes the single-site Hamiltonian $H_0(\sigma_0 \mid \eta) = \sum_{X \ni 0} \Phi_X(\sigma_0, \eta_{X\setminus\{0\}})$ by $a(\sigma_0) = \sum_{X \supset \{0, y\}} (\Phi_X(\sigma_0, \eta) - \Phi_X(\sigma_0, \eta'))$, which has $|a(\sigma_0)| \le 2 \sum_{X \supset \{0,y\}} \sup|\Phi_X|$ and hence $\operatorname{osc}(a) \le 4 \sum_{X \supset \{0,y\}} \sup|\Phi_X|$. Thus the Dobrushin matrix satisfies
$$C_{0, y}(\Phi) \le \tanh\!\left(\sum_{X \supset \{0,y\}} \sup|\Phi_X|\right), \qquad \sum_{y \neq 0} C_{0, y}(\Phi) \le \alpha(\Phi).$$
By Dobrushin's uniqueness theorem (Dobrushin 1968; Georgii, Theorem 8.7), $\alpha(\Phi) < 1$ implies $|\mathcal{G}(\Phi)| = 1$. Since $\tanh(u + v) \le \tanh(u) + v$ for $u, v \ge 0$, any perturbation $\Psi$ of range $\le r$ satisfies
$$\alpha(\Phi + \Psi) \le \alpha(\Phi) + \sum_{y \neq 0} \sum_{X \supset \{0,y\}} \sup|\Psi_X| = \alpha(\Phi) + \sum_{X \ni 0} (|X| - 1)\sup|\Psi_X| \le \alpha(\Phi) + (M_r - 1)\|\Psi\| < 1$$
whenever $\|\Psi\| < \frac{1-\alpha(\Phi)}{M_r - 1}$. For $\Phi = \beta H$, the $3$ $f$-terms containing $0$ (each of size $3$) and $4$ $g$-terms containing $0$ (each of size $4$) connect $0$ to exactly $14$ neighbors: $(0,0,\pm 1)$ appear in $3$ terms each (one $f$-term and two $g$-terms), while the other $12$ neighbors appear in $1$ term each. Thus $\alpha(\beta H) \le 2\tanh(3\beta) + 12\tanh(\beta) < 18\beta \le 1$ for all $0 \le \beta \le \frac{1}{18}$. $\square$

---

## Theorem 2 (Exact $\mathbb{F}_2$-Polynomial Structure, Syzygy-Coprimality, Sharp Defect Isoperimetry, and Haar Mixing of the Benchmark Model $H$)

Consider the `PC-90853` benchmark model $H = -\sum_{r \in \mathbb{Z}^3}(\sigma_r \sigma_{r+\hat x}\sigma_{r+\hat z} + \sigma_r \sigma_{r+\hat y}\sigma_{r+\hat z}\sigma_{r+2\hat z})$. Identify a spin configuration $\sigma \in \{-1, +1\}^{\mathbb{Z}^3}$ with $\eta \in \mathbb{F}_2^{\mathbb{Z}^3}$ via $\sigma_r = (-1)^{\eta_r}$. For any finite flipped-spin set $E \subset \mathbb{Z}^3$, identify $E$ with the Laurent polynomial $E(x,y,z) = \sum_{(i,j,k) \in E} x^i y^j z^k \in R := \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$. The violated $f$-terms and $g$-terms are $u = f^* E$ and $v = g^* E$, where
$$f^* = 1 + x^{-1} + z^{-1}, \qquad g^* = 1 + y^{-1} + z^{-1} + z^{-2} \in R.$$

**(a) Exact UFD coprimality, quotient domain, and Newton-polytope localization.**
In the unique factorization domain $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$:
1. $f^*$ and $g^*$ are **irreducible and coprime**;
2. The quotient ring is the integral domain
   $$R / (f^*, g^*) \cong \mathbb{F}_2\bigl[z^{\pm 1},\, (1+z)^{-1},\, (1+z+z^2)^{-1}\bigr] \subset \mathbb{F}_2(z);$$
3. For any finite $u, v \in R$ obeying the local syzygy $g^* u = f^* v$, there exists a **unique** finite $E \in R$ such that $u = f^* E$ and $v = g^* E$; moreover, every point $p \in E$ lies in the shifted convex hull $\operatorname{conv}(u) + [0, 1]^3$ (in particular, $\min_{q \in u} q_\alpha \le p_\alpha \le \max_{q \in u} q_\alpha + 1$ for each coordinate $\alpha \in \{1, 2, 3\}$).

**(b) Sharp global defect isoperimetric bound.**
For every nonempty finite set $E \subset \mathbb{Z}^3$, let $X(E) = \{i : \exists j,k,\, (i,j,k) \in E\}$ and $Y(E) = \{j : \exists i,k,\, (i,j,k) \in E\}$. Then
$$|f^* E| \ge 3|Y(E)|, \qquad |g^* E| \ge 3|X(E)|, \qquad |f^* E| + |g^* E| \ge 7,$$
with equality $|f^* E| + |g^* E| = 7$ **if and only if** $|E| = 1$. Every two-spin flip $|E| = 2$ satisfies $|f^* E| + |g^* E| \ge 8$, with equality attained at $E = \{r, r + \hat z\}$.

**(c) Exact ground-state group and strong mixing of Haar measure.**
Let $K := \{\eta \in \mathbb{F}_2^{\mathbb{Z}^3} : f\eta = 0 \text{ and } g\eta = 0\}$ (where $f = 1 + x + z$, $g = 1 + y + z + z^2$) be the compact abelian group of ground configurations of $H$, with normalized Haar measure $\rho_{\mathrm{Haar}}$. Then:
1. By Pontryagin duality, $\widehat{K} \cong R/(f, g) \cong \mathbb{F}_2[z^{\pm 1}, (1+z)^{-1}, (1+z+z^2)^{-1}]$ is countably infinite, so $K$ is uncountable and has no isolated points; in particular, $\chi_0 = 1 \in \widehat{K}$ is nontrivial, so $\int_K (-1)^{\eta_0}\, d\rho_{\mathrm{Haar}}(\eta) = 0$ (even though the all-minus configuration $\eta \equiv 1$ is **not** in $K$).
2. Under translation $\tau_{(a,b,c)}$ on $K$, the dual action on $\widehat{K}$ is multiplication by $(1+z)^a (1+z+z^2)^b z^c$. Since $z$, $1+z$, and $1+z+z^2$ are three pairwise-distinct irreducible polynomials in the UFD $\mathbb{F}_2[z]$, no nonzero $(a,b,c) \in \mathbb{Z}^3 \setminus \{0\}$ fixes any nonzero character $\chi \in \widehat{K} \setminus \{0\}$. Therefore $(K, \rho_{\mathrm{Haar}}, \tau)$ is **strongly mixing**.

### Proof of Theorem 2

**(a)** Because $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ is a localization of the UFD $\mathbb{F}_2[x, y, z]$, $R$ is a UFD. Write $f^* = x^{-1} + (1 + z^{-1})$: it has degree $1$ in $x^{-1}$ with leading coefficient $1$ (a unit in $\mathbb{F}_2[y^{\pm 1}, z^{\pm 1}]$), hence $f^*$ is irreducible in $R$. Similarly $g^* = y^{-1} + (1 + z^{-1} + z^{-2})$ has degree $1$ in $y^{-1}$ with leading coefficient $1$, hence $g^*$ is irreducible in $R$. Since $f^*$ depends on $x^{-1}$ and not $y^{-1}$ whereas $g^*$ depends on $y^{-1}$ and not $x^{-1}$, they are not associates, hence are coprime in the UFD $R$.

In $R/(f^*, g^*)$, the relations $x^{-1} = 1 + z^{-1} = z^{-1}(1+z)$ and $y^{-1} = 1 + z^{-1} + z^{-2} = z^{-2}(1 + z + z^2)$ express $x, x^{-1}, y, y^{-1}$ uniquely in terms of $z^{\pm 1}$, $(1+z)^{-1}$, and $(1+z+z^2)^{-1}$. Hence the evaluation homomorphism $R \to \mathbb{F}_2[z^{\pm 1}, (1+z)^{-1}, (1+z+z^2)^{-1}]$ has kernel $(f^*, g^*)$ and is surjective, proving the isomorphism; since the target is a subring of the field $\mathbb{F}_2(z)$, $R/(f^*, g^*)$ is an integral domain.

If $u, v \in R$ satisfy $g^* u = f^* v$, then $f^* \mid g^* u$ in the UFD $R$. By coprimality of $f^*$ and $g^*$, $f^* \mid u$, so $u = f^* E$ for a unique $E \in R$ (uniqueness because $R$ is a domain), and canceling $f^*$ gives $v = g^* E$. By Ostrowski's theorem on Newton polytopes (in any integral domain, the Newton polytope of a product is the Minkowski sum of the Newton polytopes of its factors),
$$\operatorname{Newt}(u) = \operatorname{Newt}(E) + \operatorname{conv}\{(0,0,0), (-1,0,0), (0,0,-1)\}.$$
Since $(0,0,0) \in \operatorname{Newt}(f^*)$ and $-\operatorname{Newt}(f^*) \subset [0, 1]^3$, every $p \in E \subset \operatorname{Newt}(E)$ satisfies $p \in \operatorname{Newt}(u) + [0, 1]^3 = \operatorname{conv}(u) + [0, 1]^3$.

**(b)** Because $f^* = 1 + x^{-1} + z^{-1}$ does not shift $y$, $u = f^* E$ decomposes into disjoint $y$-slices $u_j = f^* E_j$. For each $j \in Y(E)$, $E_j \neq \emptyset$ has a nonempty Newton polygon $\operatorname{Newt}(E_j) \subset \mathbb{R}^2$, and $\operatorname{Newt}(u_j) = \operatorname{Newt}(E_j) + \Delta_f$ where $\Delta_f = \operatorname{conv}\{(0,0), (-1,0), (0,-1)\}$. Let $M = \max_{(i,k) \in E_j} (i+k)$, $i_0 = \min_{(i,k) \in E_j} i$, and $k_0 = \min_{(i,k) \in E_j} k$. In $\operatorname{Newt}(u_j)$:
- the unique maximum of $i + k$ on $\Delta_f$ is $(0,0)$, giving a vertex $(i_1, k_1) \in u_j$ with $i_1 + k_1 = M$, $i_1 \ge i_0$, $k_1 \ge k_0$;
- the unique minimum of $i$ on $\Delta_f$ is $(-1,0)$, giving a vertex $(i_2, k_2) \in u_j$ with $i_2 = i_0 - 1 < i_0$ and $k_2 \ge k_0$;
- the unique minimum of $k$ on $\Delta_f$ is $(0,-1)$, giving a vertex $(i_3, k_3) \in u_j$ with $k_3 = k_0 - 1 < k_0$.

Comparing coordinates shows $(i_1, k_1), (i_2, k_2), (i_3, k_3)$ are pairwise distinct ($i_2 < i_1$, $k_3 < k_1$, and $k_3 < k_2$). Hence $|u_j| \ge 3$ for every $j \in Y(E)$, so $|u| \ge 3|Y(E)|$.

By the identical argument on each $x$-slice $E_i$ ($i \in X(E)$), $\Delta_g = \operatorname{conv}\{(0,0), (-1,0), (0,-2)\}$ has unique maximum of $j + k$ at $(0,0)$, unique minimum of $j$ at $(-1,0)$, and unique minimum of $k$ at $(0,-2)$, yielding $3$ pairwise-distinct vertices in $v_i = g^* E_i$. Hence $|v| \ge 3|X(E)|$.

For the global minimum $|u| + |v| \ge 7$:
- If $|X(E)| \ge 2$ or $|Y(E)| \ge 2$, then $|u| + |v| \ge 3|Y(E)| + 3|X(E)| \ge 9 > 7$.
- If $|X(E)| = |Y(E)| = 1$, then $E = \{(i_0, j_0)\} \times S_z$ with $m := |S_z| = |E| \ge 1$. Writing $P(z) = \sum_{k \in S_z} z^k \in \mathbb{F}_2[z^{\pm 1}]$,
  $$f^* E = x^{i_0 - 1} y^{j_0} P(z) + x^{i_0} y^{j_0} (1 + z^{-1}) P(z), \qquad g^* E = x^{i_0} y^{j_0 - 1} P(z) + x^{i_0} y^{j_0} (1 + z^{-1} + z^{-2}) P(z).$$
  The two $x$-layers of $f^* E$ are disjoint, as are the two $y$-layers of $g^* E$. For any nonzero $P(z)$, $(1+z^{-1})P(z)$ has at least $2$ nonzero terms (its highest and lowest $z$-degrees differ by at least $1$), and $(1+z^{-1}+z^{-2})P(z)$ has at least $2$ nonzero terms (and exactly $3$ when $m = 1$). Therefore:
  - When $m = 1$: $|u| = 1 + 2 = 3$ and $|v| = 1 + 3 = 4$, so $|u| + |v| = 7$.
  - When $m \ge 2$: $|u| \ge m + 2$ and $|v| \ge m + 2$, so $|u| + |v| \ge 2m + 4 \ge 8 > 7$.
  Equality $|u| + |v| = 8$ for $m = 2$ is attained at $E = \{r, r+\hat z\}$ where $(1+z^{-1})(1+z) = z^{-1} + z$ ($2$ terms) and $(1+z^{-1}+z^{-2})(1+z) = z^{-2} + z$ ($2$ terms), giving $|u| = 4$, $|v| = 4$, $|u| + |v| = 8$.

**(c)** By Pontryagin duality for algebraic $\mathbb{Z}^3$-actions (Schmidt, *Dynamical Systems of Algebraic Origin*, Ch. II), the character group of $K = \ker(f) \cap \ker(g) \subset \mathbb{F}_2^{\mathbb{Z}^3}$ is $\widehat{K} \cong R/(f, g) \cong \mathbb{F}_2[z^{\pm 1}, (1+z)^{-1}, (1+z+z^2)^{-1}]$ (symmetric to part (a) under $(x,y,z) \mapsto (x^{-1}, y^{-1}, z^{-1})$). Since $\widehat{K}$ is countably infinite, $K$ is a compact metrizable group with no isolated points, hence uncountable. Because $1 \neq 0$ in $R/(f, g)$, the spin character $\eta \mapsto (-1)^{\eta_0}$ is nontrivial, so $\int_K (-1)^{\eta_0}\,d\rho_{\mathrm{Haar}}(\eta) = 0$. (Note that $\eta \equiv 1$ satisfies $f(1) = 1 + 1 + 1 = 1 \neq 0$ in $\mathbb{F}_2$, so all-minus is not in $K$.)

In $\mathbb{F}_2[z]$, $z$ and $1+z$ are degree-$1$ irreducibles, and $1+z+z^2$ has no root in $\mathbb{F}_2$ ($1+0+0 = 1$, $1+1+1 = 1$), hence is irreducible of degree $2$. By unique factorization in $\mathbb{F}_2[z]$, for any $(a,b,c) \in \mathbb{Z}^3 \setminus \{(0,0,0)\}$,
$$(1+z)^a (1+z+z^2)^b z^c \neq 1 \quad \text{in } \mathbb{F}_2(z).$$
Because $R/(f, g)$ is an integral domain, for every nonzero character $\chi \in \widehat{K} \setminus \{0\}$ and every $(a,b,c) \neq (0,0,0)$, $\tau_{(a,b,c)} \chi = (1+z)^a(1+z+z^2)^b z^c \chi \neq \chi$. Thus every nontrivial character has trivial stabilizer in $\mathbb{Z}^3$: for any $\chi_1, \chi_2 \in \widehat{K} \setminus \{0\}$, $\tau_x \chi_1 = \chi_2$ holds for at most one $x \in \mathbb{Z}^3$. Consequently, $\int_K \chi_1 \cdot (\chi_2 \circ \tau_x)\,d\rho_{\mathrm{Haar}} = 0$ for all sufficiently large $|x|$, and by density of finite linear combinations of characters in $L^2(\rho_{\mathrm{Haar}})$, $(K, \rho_{\mathrm{Haar}}, \tau)$ is strongly mixing. $\square$

---

## Theorem 3 (Exact Syzygy-Contour Polymer Bijection, Explicit Kotecký–Preiss Cluster Expansion, and Certified Low-Temperature Glass Phase of $\beta H$)

Define the **defect lattice** $V_{\mathrm{def}} := \mathbb{Z}^3 \times \{u, v\}$ and the **syzygy-connectivity graph** $G_{\mathrm{syz}} = (V_{\mathrm{def}}, E_{\mathrm{syz}})$, where two distinct defect vertices $d_1, d_2 \in V_{\mathrm{def}}$ are adjacent if and only if there exists $r \in \mathbb{Z}^3$ such that both $d_1$ and $d_2$ appear in the local syzygy equation
$$\sum_{a \in S_g} u(r - a) = \sum_{b \in S_f} v(r - b) \pmod 2,$$
where $S_f = \{(0,0,0), (-1,0,0), (0,0,-1)\}$ and $S_g = \{(0,0,0), (0,-1,0), (0,0,-1), (0,0,-2)\}$. A **contour** $\gamma = (u_\gamma, v_\gamma)$ is a nonempty finite connected subset of $G_{\mathrm{syz}}$ satisfying $g^* u_\gamma = f^* v_\gamma$, with size $|\gamma| := |u_\gamma| + |v_\gamma| \ge 7$ and unique spin-flip set $E(\gamma) \subset \mathbb{Z}^3$. Two contours $\gamma_1, \gamma_2$ are **compatible** ($\gamma_1 \sim \gamma_2$) if their defect sets are disjoint and have no edge between them in $G_{\mathrm{syz}}$.

**(a) Exact polymer bijection and $G_{\mathrm{syz}}$ geometry.**
1. Every $u$-vertex of $G_{\mathrm{syz}}$ has exact degree $20$ ($10$ $u$-neighbors and $10$ $v$-neighbors); every $v$-vertex has exact degree $16$ ($10$ $u$-neighbors and $6$ $v$-neighbors); thus $\Delta_{\mathrm{syz}} = 20$. Every edge of $G_{\mathrm{syz}}$ has $\ell_\infty$ step at most $2$.
2. For every finite rectangular box $\Lambda = \prod_{\alpha=1}^3 [a_\alpha, b_\alpha] \cap \mathbb{Z}^3$, the map $E \mapsto \Gamma(E)$ decomposing $D(E) = (f^* E \times \{u\}) \sqcup (g^* E \times \{v\})$ into $G_{\mathrm{syz}}$-connected components is a **bijection** between spin configurations in $\Lambda$ (with $+1$ boundary condition outside $\Lambda$) and finite pairwise-compatible collections $\Gamma = \{\gamma_1, \dots, \gamma_k\}$ of contours with $E(\gamma_j) \subset \Lambda$, with exact inverse $E = \triangle_{j=1}^k E(\gamma_j)$ (symmetric difference) and exact Boltzmann weight
   $$e^{-\beta(H_{\Lambda,+}(\sigma) - H_{\Lambda,+}(+))} = \prod_{\gamma \in \Gamma} w(\gamma), \qquad w(\gamma) := e^{-2\beta|\gamma|}.$$

**(b) Explicit Kotecký–Preiss convergence for all $\beta \ge 3$.**
For every $\beta \ge 3$, with $a = \frac{1}{4}$ and $d = \frac{1}{4}$ ($a + d = \frac{1}{2}$), the Kotecký–Preiss condition holds with exact rational margin: for every contour $\gamma^*$,
$$\sum_{\gamma \not\sim \gamma^*} |w(\gamma)|\, e^{(a + d)|\gamma|} \le |\gamma^*| \cdot \frac{21}{80} \cdot \frac{(1/3)^7}{1 - 1/3} = \frac{7}{38880} |\gamma^*| < \frac{1}{4} |\gamma^*| = a|\gamma^*|.$$

**(c) Certified spontaneous magnetization and exponential decay of correlations.**
For every $\beta \ge 3$:
1. The $+$-boundary finite-volume Gibbs measures $\mu_{\Lambda, +}(\beta)$ converge weakly as $\Lambda \uparrow \mathbb{Z}^3$ to a translation-invariant Gibbs state $\mu_+(\beta) \in \mathcal{G}_{\mathrm{ti}}(\beta H)$ with spontaneous magnetization
   $$m_*(\beta) := \mu_+(\beta)(\sigma_0) \ge 1 - 2 \cdot \frac{11201}{2500000} = \frac{1238799}{1250000} > \frac{99}{100}.$$
2. For all finite $A, B \subset \mathbb{Z}^3$, the truncated correlation decays exponentially:
   $$\left|\log \frac{\mu_+(\beta)(\sigma_A \sigma_B)}{\mu_+(\beta)(\sigma_A)\mu_+(\beta)(\sigma_B)}\right| \le 4|A| \cdot \frac{25529}{116640} \cdot e^{-\frac{1}{8}\operatorname{dist}_\infty(A, B)} < |A| \, e^{-\frac{1}{8}\operatorname{dist}_\infty(A, B)}.$$
3. $\mu_+(\beta)$ is an **extremal** Gibbs state of $\beta H$. (Revised 2026-12-28: this is now derived from Ginibre domination, Theorem 4(a) at $h = 0$, whose proof does not use this item; the decay bound in item 2 is no longer used for extremality.)

**(d) Certified glass state of $\beta H$.**
For every $\beta \ge 3$ and every $\eta \in K$, the spin-flipped measure $\mu_\eta(\beta) := \eta \cdot \mu_+(\beta)$ (defined by $\mu_\eta(\beta)(\sigma_A) = (-1)^{\sum_{r \in A} \eta_r} \mu_+(\beta)(\sigma_A)$) is an extremal Gibbs state of $\beta H$. The Haar average
$$\mu_{\mathrm{glass}}(\beta) := \int_K \mu_\eta(\beta)\, d\rho_{\mathrm{Haar}}(\eta)$$
is a **glass state** of $\beta H$ satisfying (G1), (G2), and (G3), with exact freezing parameter
$$q_{\sigma_0}(\mu_{\mathrm{glass}}(\beta)) = m_*(\beta)^2 \ge \left(\frac{1238799}{1250000}\right)^2 = \frac{1534622962401}{1562500000000} > \frac{9801}{10000}.$$

### Proof of Theorem 3

**(a)** Direct enumeration of the syzygy neighborhoods of $(0,0,0,u)$ (which appears in the syzygy at $r \in S_g$, $|S_g| = 4$) and $(0,0,0,v)$ (which appears at $r \in S_f$, $|S_f| = 3$) gives exact degrees $20$ and $16$ and max $\ell_\infty$ edge length $2$ (verified exhaustively in `verify_certificate.py`, check `P05`).

For the bijection: given $E \subset \Lambda$, let $D(E) = (f^* E \times \{u\}) \sqcup (g^* E \times \{v\})$ and decompose $D(E) = \bigsqcup_{j=1}^k \gamma_j$ into $G_{\mathrm{syz}}$-connected components. At every site $r \in \mathbb{Z}^3$, all defect vertices entering the syzygy at $r$ form a clique in $G_{\mathrm{syz}}$, hence intersect at most one component $\gamma_j = (u_j, v_j)$. Therefore each $\gamma_j$ obeys $g^* u_j = f^* v_j$ individually. By Theorem 2(a), each $\gamma_j$ has a unique finite $E(\gamma_j) \in R$ with $(f^* E(\gamma_j), g^* E(\gamma_j)) = (u_j, v_j)$. Setting $E' = \sum_{j=1}^k E(\gamma_j) \pmod 2$ gives $f^* E' = \sum_j u_j = u = f^* E$, hence $E' = E$ since $R$ is an integral domain. Moreover, for any rectangular box $\Lambda = \prod_{\alpha=1}^3 [a_\alpha, b_\alpha] \cap \mathbb{Z}^3$:
- From $u_j = f^* E(\gamma_j)$ with $\operatorname{Newt}(f^*) \subset [-1, 0] \times \{0\} \times [-1, 0]$, $\min_x E(\gamma_j) = \min_x u_j + 1 \ge \min_x u + 1 = \min_x E \ge a_1$, $\max_x E(\gamma_j) = \max_x u_j \le \max_x u = \max_x E \le b_1$, and similarly $a_3 \le \min_z E(\gamma_j) \le \max_z E(\gamma_j) \le b_3$;
- From $v_j = g^* E(\gamma_j)$ with $\operatorname{Newt}(g^*) \subset \{0\} \times [-1, 0] \times [-2, 0]$, $\min_y E(\gamma_j) = \min_y v_j + 1 \ge \min_y v + 1 = \min_y E \ge a_2$ and $\max_y E(\gamma_j) = \max_y v_j \le \max_y v = \max_y E \le b_2$.
Thus $E(\gamma_j) \subset \Lambda$ automatically for every $j$. Conversely, given any compatible family $\{\gamma_1, \dots, \gamma_k\}$ with $E(\gamma_j) \subset \Lambda$, setting $E = \triangle_{j=1}^k E(\gamma_j) \subset \Lambda$ yields $f^* E = \bigsqcup_j u_j$ and $g^* E = \bigsqcup_j v_j$ (disjoint union since compatible contours have disjoint, non-adjacent defect sets), whose $G_{\mathrm{syz}}$-connected components are precisely $\gamma_1, \dots, \gamma_k$, and whose energy above the all-$+$ state is $2\beta(|u| + |v|) = 2\beta \sum_{j=1}^k |\gamma_j|$.

**(b)** By the elementary depth-first-search spanning-tree bound, in any graph of maximum degree $\Delta$, the number of connected vertex subsets of size $n$ containing a fixed vertex $d_0$ is at most $C_{n-1} \Delta^{n-1} \le (4\Delta)^{n-1}$ (a DFS traversal of a rooted spanning tree has $2(n-1)$ steps: $n-1$ forward choices from $\le \Delta$ neighbors and $n-1$ backtracks, encoded by a Dyck path of length $2(n-1)$ of which there are $C_{n-1} < 4^{n-1}$). Here $4\Delta_{\mathrm{syz}} = 80$. A contour $\gamma$ is incompatible with $\gamma^*$ iff $\gamma$ intersects the closed neighborhood $N_{\mathrm{closed}}(\gamma^*) = \bigcup_{d \in \gamma^*} N_{\mathrm{closed}}(d)$, which has size at most $(\Delta_{\mathrm{syz}} + 1)|\gamma^*| = 21|\gamma^*|$. By Theorem 2(b), every contour has $|\gamma| \ge 7$. For $\beta \ge 3$ and $a + d = \frac{1}{2}$, we have $2\beta - (a+d) \ge \frac{11}{2}$, and the exact Taylor partial sum gives $e^{11/2} > 240$ (check `P08`), so $\rho := 80 e^{a + d - 2\beta} \le \frac{80}{240} = \frac{1}{3}$. Therefore
$$\sum_{\gamma \not\sim \gamma^*} |w(\gamma)|\, e^{(a+d)|\gamma|} \le 21|\gamma^*| \sum_{n \ge 7} 80^{n-1} e^{(a+d-2\beta)n} \le |\gamma^*| \cdot \frac{21}{80} \cdot \frac{(1/3)^7}{1 - 1/3} = \frac{7}{38880}|\gamma^*| < \frac{1}{4}|\gamma^*|.$$

**(c)** For the magnetization bound, if $\sigma_0 = -1$ ($0 \in E = \triangle_{\gamma \in \Gamma} E(\gamma)$), then at least one $\gamma \in \Gamma$ satisfies $0 \in E(\gamma)$. Since all weights $w(\gamma) > 0$ are positive, removing $\gamma$ from any compatible $\Gamma \ni \gamma$ gives a compatible $\Gamma \setminus \{\gamma\}$, so $\mu_{\Lambda,+}(\gamma \in \Gamma) \le w(\gamma) = e^{-2\beta|\gamma|}$. For any contour $\gamma$ of size $n$ with $0 \in E(\gamma)$, Theorem 2(a) gives $0 \in \operatorname{conv}(u_\gamma) + [0,1]^3$, so there exists $w \in \operatorname{conv}(u_\gamma)$ with $\|w\|_\infty \le 1$. Since $\gamma$ is connected in $G_{\mathrm{syz}}$ with max $\ell_\infty$ step $2$, $\operatorname{diam}_\infty(u_\gamma) \le 2(n-1)$, so every $q \in u_\gamma$ satisfies $\|q\|_\infty \le 2(n-1) + 1 = 2n - 1$. There are $(4n-1)^3$ lattice points in $[-(2n-1), 2n-1]^3$, and for each choice of root $(q, u) \in \gamma$ at most $80^{n-1}$ connected subsets of size $n$. At $\beta \ge 3$, $e^6 > 400$ (check `P08`), so $80 e^{-2\beta} \le \frac{80}{400} = \frac{1}{5}$, yielding
$$\mu_{\Lambda,+}(\sigma_0 = -1) \le \frac{1}{80} \sum_{n \ge 7} (4n - 1)^3 \left(\frac{1}{5}\right)^n = \frac{11201}{2500000}$$
(exact rational closed form, check `P10`), hence $\mu_{\Lambda,+}(\sigma_0) = 1 - 2\mu_{\Lambda,+}(\sigma_0 = -1) \ge \frac{1238799}{1250000} > \frac{99}{100}$ uniformly in $\Lambda$.

For correlations, note that for any finite $A \subset \Lambda$, $\sigma_A = \prod_{\gamma \in \Gamma} (-1)^{|A \cap E(\gamma)|}$, so
$$\langle \sigma_A \rangle_{\Lambda, +} = \frac{Z_{\Lambda, +}^{(A)}}{Z_{\Lambda, +}},$$
where $Z_{\Lambda, +}^{(A)}$ is the polymer partition function with modified weights $w_A(\gamma) := (-1)^{|A \cap E(\gamma)|} w(\gamma)$. Crucially, $|w_A(\gamma)| = |w(\gamma)| = e^{-2\beta|\gamma|}$, so the Kotecký–Preiss condition of part (b) holds identically for $w, w_A, w_B, w_{A\triangle B}$. Thus the cluster expansion converges absolutely uniformly in $\Lambda$:
$$\log \langle \sigma_A \rangle_{\Lambda, +} = \sum_X \phi^T(X)(w_A^X - w^X), \qquad \log \frac{\langle \sigma_A \sigma_B \rangle_{\Lambda, +}}{\langle \sigma_A \rangle_{\Lambda, +} \langle \sigma_B \rangle_{\Lambda, +}} = \sum_X \phi^T(X)(w_{A\triangle B}^X - w_A^X - w_B^X + w^X).$$
Absolute convergence implies $\lim_{\Lambda \uparrow \mathbb{Z}^3} \langle \sigma_A \rangle_{\Lambda, +} = \mu_+(\beta)(\sigma_A)$ exists for every finite $A$, defining a translation-invariant Gibbs state $\mu_+(\beta)$.

In the second sum, $w_{A\triangle B}^X - w_A^X - w_B^X + w^X = 0$ unless the connected cluster $X$ contains both a contour $\gamma_{i_1}$ with $A \cap E(\gamma_{i_1}) \neq \emptyset$ and a contour $\gamma_{i_s}$ with $B \cap E(\gamma_{i_s}) \neq \emptyset$. Along a shortest path $\gamma_{i_1}, \dots, \gamma_{i_s}$ in the incompatibility graph of $X$ from $a_0 \in A \cap E(\gamma_{i_1})$ to $b_0 \in B \cap E(\gamma_{i_s})$, using $\|p - q\|_\infty \le 2|\gamma| - 1$ for $p \in E(\gamma), q \in D(\gamma)$, $\operatorname{diam}_\infty(D(\gamma)) \le 2|\gamma| - 2$, and step $\le 2$ between incompatible contours:
- if $s = 1$, $\|a_0 - b_0\|_\infty \le 2|\gamma_{i_1}| - 1 \le 2\|X\|$;
- if $s \ge 2$, the triangle inequality telescopes exactly:
  $$\|a_0 - b_0\|_\infty \le (2|\gamma_{i_1}| - 1) + 2 + \sum_{t=2}^{s-1}\bigl((2|\gamma_{i_t}| - 2) + 2\bigr) + (2|\gamma_{i_s}| - 1) = 2 \sum_{t=1}^s |\gamma_{i_t}| \le 2\|X\|.$$
Hence $\|X\| \ge \frac{1}{2}\operatorname{dist}_\infty(A, B)$ for every surviving cluster $X$. By Kotecký–Preiss (1986, Theorem 1; Friedli–Velenik, Theorem 5.4), for every fixed contour $\gamma_0$,
$$\sum_{X \ni \gamma_0} |\phi^T(X)|\, |w^X|\, e^{d\|X\|} \le |w(\gamma_0)|\, e^{(a+d)|\gamma_0|} = e^{-(2\beta - 1/2)|\gamma_0|}.$$
Since $|w_{A\triangle B}^X - w_A^X - w_B^X + w^X| \le 4|w^X|$ and $e^{-d\|X\|} \le e^{-\frac{1}{8}\operatorname{dist}_\infty(A,B)}$, summing over $a_0 \in A$ and all $\gamma_0$ with $a_0 \in E(\gamma_0)$ (using $80 e^{-(2\beta - 1/2)} \le \frac{1}{3}$) yields
$$\left|\log \frac{\langle \sigma_A \sigma_B \rangle_{\Lambda, +}}{\langle \sigma_A \rangle_{\Lambda, +} \langle \sigma_B \rangle_{\Lambda, +}}\right| \le 4|A| \left(\frac{1}{80} \sum_{n \ge 7} (4n-1)^3 \left(\frac{1}{3}\right)^n\right) e^{-\frac{1}{8}\operatorname{dist}_\infty(A,B)} = 4|A| \cdot \frac{25529}{116640} e^{-\frac{1}{8}\operatorname{dist}_\infty(A,B)}$$
(check `P11`). Passing to $\Lambda \uparrow \mathbb{Z}^3$ gives the stated bound.

*Extremality of $\mu_+(\beta)$ (item 3; repaired 2026-12-28).* The earlier version inferred extremality from the decay bound of item 2 via the short-range-correlation criterion (Georgii, Proposition 7.9). That criterion needs, for each cylinder event $A$, a bound on $|\mu(A \cap B) - \mu(A)\mu(B)|$ that is uniform over **all** events $B$ outside a large box; decay of $\mu_+(\sigma_A\sigma_B)$ for each finite $B$ does not give this, because the Walsh expansion of an event's indicator can have unbounded $\ell^1$ norm (see check `NC11`). We replace that step by the following argument. By Theorem 4(a) at $h = 0$, every $\nu \in \mathcal{G}(\beta H)$ satisfies $\nu(\sigma_A) \le |\nu(\sigma_A)| \le \mu_+(\beta)(\sigma_A)$ for every finite $A \subset \mathbb{Z}^3$, where $\mu_+(\beta, 0)$ of Theorem 4 is the same measure as $\mu_+(\beta)$ here (both are the limit of the $+$-boundary box measures; Theorem 4(a) shows by GKS-II monotonicity that this limit exists along every increasing sequence of boxes). Suppose $\mu_+(\beta) = t\,\nu_1 + (1-t)\,\nu_2$ with $\nu_1, \nu_2 \in \mathcal{G}(\beta H)$ and $0 < t < 1$. For each finite $A$, $\mu_+(\sigma_A) = t\,\nu_1(\sigma_A) + (1-t)\,\nu_2(\sigma_A)$ with both $\nu_i(\sigma_A) \le \mu_+(\sigma_A)$, so $\nu_1(\sigma_A) = \nu_2(\sigma_A) = \mu_+(\sigma_A)$. For $\{-1,+1\}$-valued spins the functions $\sigma_A$ ($A$ finite) span the local observables (every function of the spins in a finite set $\Lambda$ is a linear combination of $\sigma_A$, $A \subset \Lambda$), and local observables are dense in $C(\Omega)$; hence $\nu_1 = \nu_2 = \mu_+(\beta)$, i.e. $\mu_+(\beta) \in \operatorname{ex}\mathcal{G}(\beta H)$. Equivalently, in the extremal decomposition $\mu_+ = \int \nu\,d\rho(\nu)$, $\int (\mu_+(\sigma_A) - \nu(\sigma_A))\,d\rho = 0$ with a nonnegative integrand forces $\nu(\sigma_A) = \mu_+(\sigma_A)$ for $\rho$-a.e. $\nu$, simultaneously for the countably many finite $A$, so $\rho = \delta_{\mu_+}$. *No circularity:* the proof of Theorem 4(a) uses only finite-volume Ginibre and GKS-II inequalities and the DLR equation; the only input it takes from Theorem 3 is the magnetization bound of item 1 (for the separate statement $m_+(\beta, h) \ge m_*(\beta)$), never item 3. Check `P17` verifies the finite-volume domination $|\langle\sigma_A\rangle_{\Lambda,\eta}| \le \langle\sigma_A\rangle_{\Lambda,+}$ exactly for the actual $H$ on a $2\times2\times2$ box, for all $256$ sets $A$ and several boundary conditions $\eta$. This is the argument recorded for ferromagnetic abelian systems in Miękisz (1984, Section 2.3); we do not claim it as new.

**(d)** Every $\eta \in K$ is an exact spin-flip symmetry of $H$, so, since $\mu_+(\beta)$ is extremal by part (c)3 and the spin flip by $\eta$ is an affine bijection of $\mathcal{G}(\beta H)$, $\mu_\eta(\beta) = \eta \cdot \mu_+(\beta) \in \operatorname{ex}\mathcal{G}(\beta H)$ with $\mu_\eta(\beta)(\sigma_r) = (-1)^{\eta_r} m_*(\beta)$. Because $m_*(\beta) > 0$, the map $\eta \mapsto \mu_\eta(\beta)$ is a continuous $\mathbb{Z}^3$-equivariant embedding of $(K, \rho_{\mathrm{Haar}}, \tau)$ into $(\operatorname{ex}\mathcal{G}(\beta H), \tau)$. By Theorem 2(c), $(K, \rho_{\mathrm{Haar}}, \tau)$ is strongly mixing and non-atomic; by Theorem 1(a), $\mu_{\mathrm{glass}}(\beta) = \int_K \mu_\eta(\beta)\,d\rho_{\mathrm{Haar}}(\eta)$ is a glass state (G1)–(G3). Finally, $\mu_{\mathrm{glass}}(\beta)(\sigma_0) = m_*(\beta) \int_K (-1)^{\eta_0}\,d\rho_{\mathrm{Haar}}(\eta) = 0$ by Theorem 2(c), so
$$q_{\sigma_0}(\mu_{\mathrm{glass}}(\beta)) = \operatorname{Var}_{\rho_{\mathrm{Haar}}}\bigl(\eta \mapsto (-1)^{\eta_0} m_*(\beta)\bigr) = m_*(\beta)^2 \ge \frac{1534622962401}{1562500000000} > \frac{9801}{10000}. \quad \square$$

---

## Theorem 4 (Magnetic-Field Destabilization of $\beta H - h \sum_r \sigma_r$: Exact Ginibre Dominance, Arbitrarily-Small-$h$ Variational Pinning, and High-Field Uniqueness)

Consider the perturbed benchmark interaction $\Phi(\beta, h) := \beta H - h \sum_{r \in \mathbb{Z}^3} \sigma_r$ with $\beta \ge 0$ and $h > 0$. (Note: as verified in `NC05`, the 3-spin term of $H$ **violates** the FKG lattice condition; the proofs below use only Ginibre's inequality, GKS-I/II, the variational principle, and Dobrushin uniqueness.)

**(a) Exact Ginibre–Griffiths dominance.**
For every $\beta \ge 0$, $h \ge 0$, every Gibbs state $\mu \in \mathcal{G}(\Phi(\beta, h))$, and every finite $A \subset \mathbb{Z}^3$,
$$|\mu(\sigma_A)| \le \mu_+(\beta, h)(\sigma_A),$$
where $\mu_+(\beta, h) = \lim_{\Lambda \uparrow \mathbb{Z}^3} \mu_{\Lambda, +}(\beta, h)$ is the $+$-boundary Gibbs state. Moreover, $m_+(\beta, h) := \mu_+(\beta, h)(\sigma_0)$ is nondecreasing in both $\beta$ and $h$, so $m_+(\beta, h) \ge m_*(\beta) > \frac{99}{100}$ for all $\beta \ge 3$ and $h \ge 0$.

**(b) Exact variational pinning for arbitrarily small $h > 0$ at $\beta \ge 3$.**
For **every** $\beta \ge 3$ and **every** $h > 0$ (arbitrarily small), the pressure satisfies $p(\beta, h) \ge p(\beta, 0) + h\, m_*(\beta)$, so the Haar-averaged glass state $\mu_{\mathrm{glass}}(\beta)$ suffers a strict variational deficit of at least $h\, m_*(\beta) > 0$. Moreover, **every** translation-invariant Gibbs state $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi(\beta, h))$ satisfies
$$m_*(\beta) \le \mu(\sigma_0) \le m_+(\beta, h) \le 1, \qquad q_{\sigma_0}(\mu) \le 1 - m_*(\beta)^2 \le \frac{27877037599}{1562500000000} < \frac{1}{50}.$$

**(c) Exact high-field Dobrushin uniqueness.**
For **every** $\beta \ge 0$ and every $h \ge 7\beta + \frac{4}{3}$, the Dobrushin interdependence sum of $\Phi(\beta, h)$ satisfies
$$\alpha(\beta, h) < 14 \, e^{-2(h - 7\beta)} \le 14 \, e^{-8/3} < 1,$$
proving that $\Phi(\beta, h)$ has a **unique** (extremal) Gibbs state and hence **no glass state**.

### Proof of Theorem 4

**(a)** In any finite box $\Lambda$ with arbitrary boundary condition $\eta \in \{-1, +1\}^{\Lambda^c}$, $\Phi(\beta, h)$ induces a ferromagnetic bulk Hamiltonian with boundary couplings $K_A$ satisfying $|K_A| \le J_A$ relative to the $+$-boundary Hamiltonian $H_1 = -\sum_A J_A \sigma_A$ ($J_A \ge 0$). To prove Ginibre's inequality $|\langle \sigma_A \rangle_{H_2}| \le \langle \sigma_A \rangle_{H_1}$, write
$$Z_1 Z_2 \bigl(\langle \sigma_A \rangle_{H_1} \pm \langle \sigma_A \rangle_{H_2}\bigr) = \sum_{\sigma, \tau \in \{\pm 1\}^\Lambda} (\sigma_A \pm \tau_A) \exp\!\left(\sum_B \frac{J_B + K_B}{2}(\sigma_B + \tau_B) + \sum_B \frac{J_B - K_B}{2}(\sigma_B - \tau_B)\right).$$
Since $|K_B| \le J_B$, all coefficients $\frac{J_B \pm K_B}{2}$ are nonnegative. Expanding the exponential into monomials $\prod_{k=1}^m (\sigma_{B_k} + \epsilon_k \tau_{B_k})$ ($\epsilon_k \in \{+1, -1\}$), swapping $\sigma \leftrightarrow \tau$ shows that every term with an odd total number of minus signs (including the sign in $\sigma_A \pm \tau_A$) vanishes identically. For every term with an even number of minus signs, substituting $\sigma_r = \tau_r \rho_r$ ($\rho_r \in \{\pm 1\}$) gives
$$\sum_{\rho, \tau} \tau_A \prod_{k=1}^m \tau_{B_k} \cdot (\rho_A \pm 1) \prod_{k=1}^m (\rho_{B_k} + \epsilon_k) = 2^{|\Lambda|} \mathbf{1}_{A \triangle B_1 \triangle \cdots \triangle B_m = \emptyset} \sum_\rho \prod_{\text{plus}} (1 + \rho_C) \prod_{\text{minus}} (1 - \rho_C) \ge 0,$$
because the even number of minus signs converts every $(\rho_C - 1)$ into $-(1 - \rho_C)$ with total sign $+1$, and $1 \pm \rho_C \ge 0$ pointwise. Hence $|\langle \sigma_A \rangle_{\Lambda, \eta}| \le \langle \sigma_A \rangle_{\Lambda, +}$. By GKS-II, $\langle \sigma_A \rangle_{\Lambda, +}$ decreases with $\Lambda$ and increases with $\beta, h$, so $\mu_+(\beta, h)$ exists, $m_+(\beta, h)$ is nondecreasing in $(\beta, h)$, and integrating over $\eta$ against any $\mu \in \mathcal{G}(\Phi(\beta, h))$ via DLR gives $|\mu(\sigma_A)| \le \mu_+(\beta, h)(\sigma_A)$. This argument uses no part of Theorem 3 (only the final inequality $m_+(\beta, h) \ge m_*(\beta)$ quotes the magnetization bound of Theorem 3(c)1), so Theorem 3(c)3 may use it at $h = 0$ without circularity. Ginibre's inequality is classical (Ginibre 1970), and the domination $|\mu(\sigma_A)| \le \mu_+(\sigma_A)$ for ferromagnetic abelian systems is recorded in Miękisz (1984, Section 2.3); the proof is included only to make the package self-contained.

**(b)** By the variational principle for finite-range translation-invariant interactions on $S^{\mathbb{Z}^3}$ (Ruelle; Georgii, Theorem 15.39), every $\nu \in \mathcal{P}_{\mathrm{ti}}(\Omega)$ satisfies $s(\nu) - e_\Phi(\nu) \le p(\Phi)$ with equality iff $\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$. For any $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi(\beta, h))$ ($h > 0$):
- evaluating at $h = 0$ gives $s(\mu) - \beta e_H(\mu) \le p(\beta, 0)$;
- evaluating $\mu_+(\beta, 0) \in \mathcal{G}_{\mathrm{ti}}(\beta H)$ at $(\beta, h)$ gives
  $$p(\beta, h) \ge s(\mu_+(\beta, 0)) - \beta e_H(\mu_+(\beta, 0)) + h\, \mu_+(\beta, 0)(\sigma_0) = p(\beta, 0) + h\, m_*(\beta);$$
- since $\mu \in \mathcal{G}_{\mathrm{ti}}(\Phi(\beta, h))$,
  $$p(\beta, 0) + h\, m_*(\beta) \le p(\beta, h) = s(\mu) - \beta e_H(\mu) + h\, \mu(\sigma_0) \le p(\beta, 0) + h\, \mu(\sigma_0).$$
Canceling $p(\beta, 0)$ and dividing by $h > 0$ yields $\mu(\sigma_0) \ge m_*(\beta)$. Combining with part (a) gives $m_*(\beta) \le \mu(\sigma_0) \le m_+(\beta, h) \le 1$, and therefore
$$q_{\sigma_0}(\mu) \le \operatorname{Var}_\mu(\sigma_0) = 1 - \mu(\sigma_0)^2 \le 1 - m_*(\beta)^2 \le \frac{27877037599}{1562500000000} < \frac{1}{50}$$
(check `P13`).

**(c)** At site $0$, the local field under $\Phi(\beta, h)$ given $\eta$ is $h_{\mathrm{loc}}(\eta) = h + \beta \sum_{X \ni 0} \eta_{X\setminus\{0\}}$. Since $0$ lies in exactly $3$ $f$-terms and $4$ $g$-terms ($7$ terms total), $h_{\mathrm{loc}}(\eta) \ge h - 7\beta$ for every $\eta$. Changing $\eta_y \to \eta'_y$ at a neighbor $y$ of $0$ changes $h_{\mathrm{loc}}$ by at most $2 c_{0, y} \beta$ ($c_{0, y} \in \{1, 3\}$). For $h > 7\beta$, the function $t \mapsto (1 + e^{-2t})^{-1}$ is increasing and concave on $[0, \infty)$, so for every neighbor $y$ of $0$,
$$C_{0, y}(\beta, h) \le \frac{1}{1 + e^{-2(h - 7\beta + 2c_{0,y}\beta)}} - \frac{1}{1 + e^{-2(h - 7\beta)}} = \frac{e^{-2(h-7\beta)}(1 - e^{-4c_{0,y}\beta})}{(1 + e^{-2(h-7\beta)})(1 + e^{-2(h-7\beta+2c_{0,y}\beta)})} < e^{-2(h-7\beta)}.$$
Summing over the $14$ neighbors of $0$ gives $\alpha(\beta, h) < 14 e^{-2(h - 7\beta)}$. For $h \ge 7\beta + \frac{4}{3}$, $2(h - 7\beta) \ge \frac{8}{3}$, and the exact Taylor partial sum certifies $e^{8/3} > 14$ (check `P14`), so $\alpha(\beta, h) < 1$ and Dobrushin's uniqueness theorem yields $|\mathcal{G}(\Phi(\beta, h))| = 1$. $\square$

---

## Theorem 5 (General Positive-Temperature Variational Face Selection, Upper Semicontinuity of Freezing $q_f$, and Stability Obstructions on $\mathbb{Z}^3$)

Let $S$ be any finite set, and let $\Phi, \Psi$ be any two translation-invariant, finite-range interactions on $\mathbb{Z}^3$ (of ranges $\le r_\Phi, r_\Psi$ and per-site energies $A_\Phi, A_\Psi$). Define the maximal directional expectation and the **exposed face** of $\mathcal{G}_{\mathrm{ti}}(\Phi)$ in direction $\Psi$:
$$M_\Psi^+(\Phi) := \sup_{\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)} \nu(-A_\Psi), \qquad \mathcal{F}_\Psi(\Phi) := \bigl\{\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi) : \nu(-A_\Psi) = M_\Psi^+(\Phi)\bigr\}.$$

**(a) Exact positive-temperature variational face selection.**
For every $\lambda > 0$ and every $\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda\Psi)$,
$$\mu_\lambda(-A_\Psi) \ge M_\Psi^+(\Phi).$$
Consequently, every weak-$*$ limit point of $\{\mu_\lambda\}_{\lambda > 0}$ as $\lambda \downarrow 0$ belongs to the exposed face $\mathcal{F}_\Psi(\Phi)$.

**(b) Exact upper semicontinuity of $q_f$ and freezing-collapse theorem.**
For every local observable $f$,
$$\limsup_{\lambda \downarrow 0} \sup_{\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda\Psi)} q_f(\mu_\lambda) \le \sup_{\nu \in \mathcal{F}_\Psi(\Phi)} q_f(\nu).$$
In particular, if the exposed face $\mathcal{F}_\Psi(\Phi)$ consists exclusively of extremal Gibbs states (for example, if $\mathcal{F}_\Psi(\Phi) = \{\nu^*\}$ is a singleton), then for **every** local observable $f$,
$$\lim_{\lambda \downarrow 0} \sup_{\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda\Psi)} q_f(\mu_\lambda) = 0.$$

**(c) Necessary face-non-extremality condition for uniformly frozen glass stability.**
Say that $\Phi$ has a *uniformly frozen stable glass phase* if there exist a local observable $f$, a threshold $q_0 > 0$, and for every $r \ge 0$ a radius $\varepsilon_r > 0$ such that every $\Phi + \Psi$ ($\operatorname{range}(\Psi) \le r$, $\|\Psi\| \le \varepsilon_r$) admits a glass state $\mu_\Psi$ with $q_f(\mu_\Psi) \ge q_0$. Then a **necessary condition** is that for **every** translation-invariant finite-range perturbation $\Psi$, the exposed face $\mathcal{F}_\Psi(\Phi)$ contains a non-extremal Gibbs state $\nu$ with $q_f(\nu) \ge q_0$ (in particular, $\mathcal{G}_{\mathrm{ti}}(\Phi)$ can have no finite-range exposed extremal point).

### Proof of Theorem 5

**(a)** Identical to the variational argument of Theorem 4(b): for any $\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$ and any $\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda\Psi)$ ($\lambda > 0$),
$$p(\Phi) + \lambda \nu(-A_\Psi) = s(\nu) - e_\Phi(\nu) + \lambda \nu(-A_\Psi) \le p(\Phi + \lambda\Psi) = s(\mu_\lambda) - e_\Phi(\mu_\lambda) + \lambda \mu_\lambda(-A_\Psi) \le p(\Phi) + \lambda \mu_\lambda(-A_\Psi).$$
Taking the supremum over $\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$ and dividing by $\lambda > 0$ gives $\mu_\lambda(-A_\Psi) \ge M_\Psi^+(\Phi)$. Let $\mu_{\lambda_k} \to \nu$ weak-$*$ along a sequence $\lambda_k \downarrow 0$. Since finite-volume DLR kernels $\gamma_\Lambda^{\Phi + \lambda\Psi}(g \mid \cdot)$ are continuous local functions converging uniformly to $\gamma_\Lambda^\Phi(g \mid \cdot)$ as $\lambda \downarrow 0$, $\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$. Since $A_\Psi$ is a continuous local observable, $\nu(-A_\Psi) = \lim_k \mu_{\lambda_k}(-A_\Psi) \ge M_\Psi^+(\Phi)$, and since $\nu \in \mathcal{G}_{\mathrm{ti}}(\Phi)$ we also have $\nu(-A_\Psi) \le M_\Psi^+(\Phi)$. Thus $\nu \in \mathcal{F}_\Psi(\Phi)$.

**(b)** Fix a local observable $f$, and choose sequences $\lambda_k \downarrow 0$ and $\mu_k \in \mathcal{G}_{\mathrm{ti}}(\Phi + \lambda_k \Psi)$ attaining the $\limsup$ on the left-hand side. By compactness of $\mathcal{P}_{\mathrm{ti}}(\Omega)$ in the weak-$*$ topology, passing to a subsequence we may assume $\mu_k \to \nu$ weak-$*$; by part (a), $\nu \in \mathcal{F}_\Psi(\Phi)$.

For each fixed $R \ge 1$, let $g_{R, \lambda}(\omega) := \gamma_{\Lambda_R}^{\Phi + \lambda\Psi}(f \mid \omega)$. Because $\Phi$ and $\Psi$ have finite ranges $\le r_0 := \max(r_\Phi, r_\Psi)$, $g_{R, \lambda}$ depends only on the finitely many spins in the boundary collar $\partial_{r_0}\Lambda_R := \{y \notin \Lambda_R : \operatorname{dist}(y, \Lambda_R) \le r_0\}$, so $g_{R, \lambda}$ is continuous and $g_{R, \lambda_k} \to g_{R, 0}$ uniformly on $\Omega$ as $k \to \infty$. By the DLR equation, $\mathbb{E}_{\mu_k}[f \mid \mathcal{F}_R] = g_{R, \lambda_k}$ $\mu_k$-a.s., and $\mathbb{E}_\nu[f \mid \mathcal{F}_R] = g_{R, 0}$ $\nu$-a.s. Because $q_f(\mu_k) = \inf_{R \ge 1} \operatorname{Var}_{\mu_k}(g_{R, \lambda_k})$, for every fixed $R \ge 1$:
$$\limsup_{k\to\infty} q_f(\mu_k) \le \lim_{k\to\infty} \operatorname{Var}_{\mu_k}(g_{R, \lambda_k}) = \operatorname{Var}_\nu(g_{R, 0}) = \operatorname{Var}_\nu(\mathbb{E}_\nu[f \mid \mathcal{F}_R]).$$
Taking the infimum over $R \ge 1$ yields
$$\limsup_{k\to\infty} q_f(\mu_k) \le \inf_{R \ge 1} \operatorname{Var}_\nu(\mathbb{E}_\nu[f \mid \mathcal{F}_R]) = q_f(\nu) \le \sup_{\tilde\nu \in \mathcal{F}_\Psi(\Phi)} q_f(\tilde\nu).$$
If every $\nu \in \mathcal{F}_\Psi(\Phi)$ is extremal, then $q_f(\nu) = 0$ for every $\nu \in \mathcal{F}_\Psi(\Phi)$ and every local $f$, so the limit vanishes.

**(c)** Immediate from part (b): if $\Phi$ has a uniformly frozen stable glass phase with observable $f$ and threshold $q_0 > 0$, then for any finite-range $\Psi$ and all sufficiently small $\lambda > 0$ we have $\sup_{\mu_\lambda \in \mathcal{G}_{\mathrm{ti}}(\Phi+\lambda\Psi)} q_f(\mu_\lambda) \ge q_0$, so by part (b) and upper semicontinuity of $\nu \mapsto q_f(\nu) = \inf_R \operatorname{Var}_\nu(g_{R,0})$ on the compact set $\mathcal{F}_\Psi(\Phi)$, there exists $\nu \in \mathcal{F}_\Psi(\Phi)$ with $q_f(\nu) \ge q_0 > 0$. $\square$

---

## Relation to Literature & Attribution

### Relation to prior theory and what is new (added 2026-12-28)

The benchmark $H$ is a ferromagnetic abelian lattice system in the sense of Slawny: $\{-1,+1\}$ spins with ferromagnetic multi-spin couplings $-\sigma_A$. The following earlier works already contain the qualitative theory used here:

- J. Slawny, "Ferromagnetic spin systems at low temperatures", *Commun. Math. Phys.* **46**, 75–97 (1976), doi:10.1007/BF01610501.
- W. Holsztyński and J. Slawny, "Phase transitions in ferromagnetic spin systems at low temperatures", *Commun. Math. Phys.* **66**, 147–166 (1979), doi:10.1007/BF01197332.
- J. Bricmont, J. L. Lebowitz and C.-E. Pfister, "Periodic Gibbs states of ferromagnetic spin systems", *J. Stat. Phys.* **24**, 269–277 (1981), doi:10.1007/BF01007648.
- C.-E. Pfister, "Translation invariant equilibrium states of ferromagnetic abelian lattice systems", *Commun. Math. Phys.* **86**, 375–390 (1982), doi:10.1007/BF01212175.
- J. Miękisz, *Equilibrium States of Ferromagnetic Abelian Lattice Systems*, Ph.D. thesis, Virginia Polytechnic Institute and State University (1984), advisor J. Slawny, http://hdl.handle.net/10919/53530.

The bibliographic data above were checked against the publisher and repository records. We could not read the scanned text of the thesis; the description of its Section 2.3 and introduction below follows the reviewer's summary.

**Classical, not claimed as new:**
- the algebraic (greatest-common-divisor) criterion for the Peierls argument and the existence of low-temperature phase transitions in this class (Holsztyński–Slawny 1979; introduction of Miękisz 1984), which is the qualitative core of Theorem 3;
- extremality and mixing of the plus state, and the domination $|\mu(\sigma_A)| \le \mu_+(\sigma_A)$ for every Gibbs state (Ginibre 1970; Miękisz 1984, Section 2.3), i.e. Theorem 4(a) and the extremality in Theorem 3(c)3;
- the description of translation-invariant and periodic Gibbs states as symmetry averages of the plus state where the pressure is differentiable (Slawny 1976; Bricmont–Lebowitz–Pfister 1981; Pfister 1982; Miękisz 1984, Section 2.3). The state $\mu_{\mathrm{glass}}(\beta)$ of Theorem 3(d) is such a symmetry average, over the ground-state group $K$; its mixing via the algebraic $\mathbb{Z}^3$-action on $K$ was sketched in the `PC-90853` problem statement;
- the general facts assembled in Theorem 1 (extremal decomposition, tail triviality, Dobrushin uniqueness; Georgii, Chapters 7, 8 and 14), which we offer as a convenient reformulation of (G1)–(G3), not as a new theorem;
- the face-selection statement of Theorem 5(a), which is a form of the classical fact that limits of equilibrium states of $\Phi + \lambda\Psi$ as $\lambda \downarrow 0$ are tangent functionals attaining the one-sided derivative of the pressure (R. B. Israel, *Convexity in the Theory of Lattice Gases*, Princeton Univ. Press, 1979; Georgii, Chapter 16).

**Claimed as new (to our knowledge):**
- the explicit constants for $H$: the exact contour geometry ($\Delta_{\mathrm{syz}} = 20$, step $2$), the sharp defect isoperimetry (minimum costs $7$ and $8$), the Kotecký–Preiss margin at every $\beta \ge 3$, $m_*(\beta) \ge \frac{1238799}{1250000}$, $q_{\sigma_0} \ge \frac{1534622962401}{1562500000000}$, the decay rate $\frac{1}{8}$, the high-temperature bound $\beta \le \frac{1}{18}$, the field pinning bound $q_{\sigma_0} < \frac{1}{50}$ for all $h > 0$ at $\beta \ge 3$, and the high-field threshold $h \ge 7\beta + \frac{4}{3}$, all certified in exact arithmetic;
- Theorem 5(b)–(c): upper semicontinuity of the freezing parameter $q_f$ along vanishing perturbations and the resulting necessary condition (every exposed face must contain a non-extremal state with $q_f \ge q_0$) for a uniformly frozen stable glass phase.

- **Problem formulation & benchmark model:** `PC-90853` (Y. Ma, issue `#7060`, Dec 2026) formalized (G1)–(G3), stability, the heat-bath arrest equivalence, and sketched the 3D $\mathbb{F}_2$-polynomial benchmark model $H$, leaving explicit low-temperature cluster-expansion constants and the positive-temperature magnetic-field behavior unproved. Theorems 2–4 supply complete proofs with explicit rational constants; their qualitative content is largely classical (see above).
- **Classical foundations used:** R. L. Dobrushin (1968), uniqueness condition; R. B. Griffiths / D. G. Kelly & S. Sherman (1967–1968) and J. Ginibre (1970), GKS and Ginibre correlation inequalities; R. Kotecký & D. Preiss (1986), cluster expansion; H.-O. Georgii, *Gibbs Measures and Phase Transitions* (2nd ed., 2011), extremal decomposition, short-range correlations, and the variational principle; K. Schmidt, *Dynamical Systems of Algebraic Origin* (1995), Pontryagin duality for algebraic $\mathbb{Z}^d$-actions; S. Friedli & Y. Velenik, *Statistical Mechanics of Lattice Systems* (2017), Ch. 5.
- **Cited `PC-90853` references:** S. Sasa [1, 12] (2012), D. Ruelle [2] (1982), C. Radin [3] (1991), J. Miȩkisz [4] (2026), J. Miȩkisz & S. Taati [5] (2026), A. C. D. van Enter, J. Miȩkisz & M. Zahradník [6] (1998), A. C. D. van Enter & J. Miȩkisz [8] (2020), S. Mozes [9] (1992), I. Bondarenko, R. Grigorchuk & A. Vdovina [10] (2026), D. Berend & C. Radin [11] (1993).
- **What remains OPEN:** The Main Task (existence or non-existence of a finite-range interaction on $\mathbb{Z}^3$ with a stable glass phase), Milestone 1 (unique strongly mixing non-trivial ground-state measure on $\mathbb{Z}^3$), and Milestone 2 (unique translation-invariant Gibbs state that is a glass state).
