# Partial Progress on PC-90850: Kinematic Condensate Bound $c(\varepsilon) \le \varepsilon$, Exact Hexagonal Dirichlet Energy, Configuration-Space Thresholds, and Torsional-Rigidity Reduction

**Target problem:** OpenRSI Physics Commons `PC-90850` (Issue #7043): *Does a dense Bose crystal have exactly no condensate? Prove or disprove for the ground state of hard-disc bosons near close packing.*

**Scope and status:** This manuscript proves five theorems (Theorems 1–5) directly on the exact hard-disc Bose gas model $(T_n, \Omega_n, H_n, f_0, c_n(\varepsilon), c(\varepsilon))$ of `PC-90850`, with no assumption of crystalline order, absence of vacancies, uniqueness of the ground state, or connectedness of $\Omega_n$, together with a **conditional result** (Theorem 6) that gives *sufficient* conditions for the Milestone ($c(\varepsilon) = O(\varepsilon^k)$ for all $k \ge 1$) and for the full Task ($c(\varepsilon) = 0$ on $(0, \varepsilon_0)$). Theorem 6 has no converse, so it does not identify the exact remaining gap. The algebraic identities, rational polynomial Rayleigh quotients, geometric bounds, the path clearances of Theorem 4(1), and the negative controls are checked in exact rational arithmetic by `verify_certificate.py` (no floating-point arithmetic, 18 positive checks, 16 negative controls).

**Revision 2 (2026-12-28).** In answer to the review on issue #8212: (i) the edge transposition in the proof of Theorem 4(1) is repaired (revision 1's step (ii) left $\Omega_n$, see Section 5), and the threshold becomes $n(a-1) > 2\sqrt{3} - 2$ (previously $4/\sqrt{3} - 1$); every segment of the new path is checked with exact rational arithmetic (`P12`); (ii) the sharpness claim of Theorem 2(3) is limited to the cavity-area bound (1) of a single configuration, not the bound on $f_0$ or $c(\varepsilon)$; (iii) Theorem 6 is restated as a sufficient condition with no converse. See `REVISIONS.md`.

---

## 1. Exact Model Definition

We adopt the exact model and conventions of `PC-90850` (units $\hbar = 2m = 1$, hard discs of diameter $1$).

- Let $e_1 = (1, 0)$ and $e_2 = (\tfrac{1}{2}, \tfrac{\sqrt{3}}{2})$ be the unit triangular lattice basis vectors, with $|e_1| = |e_2| = 1$, $e_1 \cdot e_2 = \tfrac{1}{2}$, and fundamental cell area $|e_1 \wedge e_2| = \tfrac{\sqrt{3}}{2}$. The close-packing density of unit-diameter discs in $\mathbb{R}^2$ is $\rho_{\rm cp} = 2/\sqrt{3}$ [2].
- For $0 < \varepsilon < 1$ and an integer $n \ge 2$, define
  $$a = (1 - \varepsilon)^{-1/2}, \qquad \ell = a - 1 > 0, \qquad N = n^2, \qquad T_n = \mathbb{R}^2 / \Lambda_n,$$
  where $\Lambda_n = na\mathbb{Z}e_1 + na\mathbb{Z}e_2$. Then $|T_n| = \tfrac{\sqrt{3}}{2} n^2 a^2 = \frac{N}{(1-\varepsilon)\rho_{\rm cp}}$ and the particle density is $N/|T_n| = (1-\varepsilon)\rho_{\rm cp}$.
- Let $d(x, y) = \inf_{v \in \Lambda_n} |x - y + v|$ be the flat torus distance on $T_n$, and define the open configuration space
  $$\Omega_n = \Omega_n(\varepsilon) = \{(x_1, \dots, x_N) \in T_n^N : d(x_i, x_j) > 1 \text{ for all } 1 \le i < j \le N\}.$$
- Let $H_n = -\sum_{j=1}^N \Delta_{x_j}$ be the Friedrichs (Dirichlet) Laplacian on $L^2_{\rm sym}(\Omega_n)$ with form domain $H^1_{0,\rm sym}(\Omega_n)$. Because $\Omega_n$ is a bounded open subset of the compact manifold $T_n^N$, $H^1_0(\Omega_n) \hookrightarrow L^2(\Omega_n)$ is compact by Rellich–Kondrachov, so $H_n$ has compact resolvent and purely discrete spectrum with finite multiplicities. Let $E_n(\varepsilon) = \inf \sigma(H_n)$ and $e_n(\varepsilon) = E_n(\varepsilon)/N$.
- Extending any normalized $\Psi \in L^2_{\rm sym}(\Omega_n)$ by zero to $T_n^N$, define its one-body density matrix (1-RDM)
  $$\gamma^{(1)}_\Psi(x, y) = N \int_{T_n^{N-1}} \Psi(x, X)\overline{\Psi(y, X)}\,dX, \qquad \operatorname{Tr}\gamma^{(1)}_\Psi = N,$$
  and for each reciprocal lattice vector $k \in \Lambda_n^* = \{k \in \mathbb{R}^2 : k \cdot v \in 2\pi\mathbb{Z}\ \forall v \in \Lambda_n\}$, define the momentum-$k$ occupation fraction
  $$f_k(\Psi) = \frac{1}{|T_n|} \int_{T_n^{N-1}} \left|\int_{T_n} e^{-i k \cdot x} \Psi(x, X)\,dx\right|^2 dX = \frac{1}{N}\langle \phi_k, \gamma^{(1)}_\Psi \phi_k \rangle \in [0, 1],$$
  where $\phi_k(x) = |T_n|^{-1/2} e^{i k \cdot x}$. In particular, $f_0(\Psi)$ is the zero-momentum condensate fraction. Set
  $$c_n(\varepsilon) = \sup\{f_0(\Psi) : \Psi \text{ normalized ground state of } H_n\}, \qquad c(\varepsilon) = \limsup_{n \to \infty} c_n(\varepsilon).$$
- For any $X = (x_2, \dots, x_N) \in T_n^{N-1}$ with $d(x_i, x_j) > 1$ ($2 \le i < j \le N$), define the available single-particle cavity set
  $$A(X) = \{x \in T_n : d(x, x_j) > 1 \text{ for all } j = 2, \dots, N\}.$$

---

## 2. Theorem 1 (Proved): Translation Invariance, Momentum-Domination, and Penrose–Onsager Equivalence

**Theorem 1.** *For every integer $n \ge 2$ and every $\varepsilon \in (0, 1)$, without assuming connectedness of $\Omega_n$ or uniqueness of the ground state:*
1. *(Spectral decomposition)* *Let $\{\mathcal{C}\}$ be the connected components of $\Omega_n$, and let $\lambda_1(\mathcal{C}) = \inf \sigma(-\Delta_{\mathcal{C}})$ be the Dirichlet principal eigenvalue on $\mathcal{C}$. Then $E_n(\varepsilon) = \min_{\mathcal{C}} \lambda_1(\mathcal{C})$, attained on finitely many connected components.*
2. *(Unconditional translation invariance and positivity)* *Every normalized symmetric ground state $\Psi \in H^1_{0,\rm sym}(\Omega_n)$ of $H_n$ is strictly invariant under simultaneous torus translations: $(T_u \Psi)(x_1, \dots, x_N) := \Psi(x_1 + u, \dots, x_N + u) = \Psi(x_1, \dots, x_N)$ for all $u \in T_n$. Moreover, $|\Psi|$ is also a normalized symmetric ground state of $H_n$.*
3. *(Penrose–Onsager equivalence)* *For every normalized symmetric ground state $\Psi$ of $H_n$, the 1-RDM $\gamma^{(1)}_\Psi$ commutes with translations, is diagonalized by the plane-wave basis $\{\phi_k\}_{k \in \Lambda_n^*}$ with eigenvalues $\{N f_k(\Psi)\}_{k \in \Lambda_n^*}$, and satisfies*
   $$\frac{\lambda_{\max}(\gamma^{(1)}_\Psi)}{N} = \max_{k \in \Lambda_n^*} f_k(\Psi) \le f_0(|\Psi|) \le c_n(\varepsilon).$$
   *Consequently, $c(\varepsilon) = 0$ is unconditionally equivalent to the absence of Penrose–Onsager Bose–Einstein condensation [1] at every momentum and in every ground state.*

**Proof.**
*(1)* Let $\lambda_1^* = \inf_{\mathcal{C}} \lambda_1(\mathcal{C})$. If infinitely many distinct connected components $\mathcal{C}_m$ satisfied $\lambda_1(\mathcal{C}_m) \le \lambda_1^* + 1$, then their normalized Dirichlet ground states $\phi_{\mathcal{C}_m} \in H^1_0(\Omega_n)$ (extended by zero) would form an infinite orthonormal sequence in $L^2(\Omega_n)$ with uniformly bounded $H^1_0(\Omega_n)$ norm, contradicting the compactness of $H^1_0(\Omega_n) \hookrightarrow L^2(\Omega_n)$. Hence only finitely many components have $\lambda_1(\mathcal{C}) \le \lambda_1^* + 1$, so the minimum $\lambda_1^* = \min_{\mathcal{C}} \lambda_1(\mathcal{C})$ is attained on a non-empty finite set $\mathcal{M}$ of components.

For any $\Psi \in H^1_{0,\rm sym}(\Omega_n)$, decomposing the Dirichlet integral over connected components gives $\langle \Psi, H_n \Psi \rangle = \sum_{\mathcal{C}} \int_{\mathcal{C}} |\nabla \Psi|^2 \ge \lambda_1^* \|\Psi\|_2^2$, so $E_n(\varepsilon) \ge \lambda_1^*$. Conversely, pick $\mathcal{C}_0 \in \mathcal{M}$. By the strong maximum principle / positivity-improving heat semigroup on any connected open subset of $T_n^N$, $\lambda_1(\mathcal{C}_0)$ is simple and its unique normalized positive eigenfunction $\phi_{\mathcal{C}_0}$ is strictly positive on $\mathcal{C}_0$. Because $S_N$ acts by isometries on $\Omega_n$, every component $\mathcal{C}$ in the $S_N$-orbit $\mathcal{O}(\mathcal{C}_0)$ has $\lambda_1(\mathcal{C}) = \lambda_1^*$ and unique normalized positive ground state $\phi_{\mathcal{C}} > 0$ (related to $\phi_{\mathcal{C}_0}$ by permutation). Thus $\Phi = |\mathcal{O}(\mathcal{C}_0)|^{-1/2} \sum_{\mathcal{C} \in \mathcal{O}(\mathcal{C}_0)} \phi_{\mathcal{C}} \in H^1_{0,\rm sym}(\Omega_n)$ is normalized and satisfies $H_n \Phi = \lambda_1^* \Phi$, proving $E_n(\varepsilon) = \lambda_1^*$.

*(2)* Let $\Psi \in H^1_{0,\rm sym}(\Omega_n)$ be any normalized ground state of $H_n$. Then $\int_{\mathcal{C}} |\nabla \Psi|^2 = \lambda_1^* \int_{\mathcal{C}} |\Psi|^2$ for every component $\mathcal{C}$. Therefore $\Psi|_{\mathcal{C}} \equiv 0$ whenever $\mathcal{C} \notin \mathcal{M}$, and $\Psi|_{\mathcal{C}} = c_{\mathcal{C}} \phi_{\mathcal{C}}$ ($c_{\mathcal{C}} \in \mathbb{C}$) whenever $\mathcal{C} \in \mathcal{M}$ by simplicity of $\lambda_1(\mathcal{C})$. Now fix any $u \in T_n$. Because $T_n$ is path-connected, there is a continuous path $t \mapsto u(t)$ in $T_n$ from $0$ to $u$; for any $(x_1, \dots, x_N) \in \mathcal{C}$, the path $t \mapsto (x_1 + u(t), \dots, x_N + u(t))$ preserves all pairwise torus distances and therefore lies entirely inside $\mathcal{C}$. Hence $T_u(\mathcal{C}) = \mathcal{C}$ for every connected component $\mathcal{C}$ and every $u \in T_n$. Since $T_u$ is an isometry commuting with $-\Delta_{\mathcal{C}}$, $T_u \phi_{\mathcal{C}}$ is also a normalized positive ground state on $\mathcal{C}$, so uniqueness forces $T_u \phi_{\mathcal{C}} = \phi_{\mathcal{C}}$. Consequently, $T_u \Psi = \Psi$ on every component $\mathcal{C}$ and thus on all of $\Omega_n$. Furthermore, since $\phi_{\mathcal{C}} > 0$ on $\mathcal{C}$ and $|c_{\sigma(\mathcal{C})}| = |c_{\mathcal{C}}|$ by symmetry of $\Psi$, the function $|\Psi| = \sum_{\mathcal{C} \in \mathcal{M}} |c_{\mathcal{C}}| \phi_{\mathcal{C}}$ lies in $H^1_{0,\rm sym}(\Omega_n)$ and satisfies $H_n |\Psi| = \lambda_1^* |\Psi|$ and $\||\Psi|\|_2 = 1$.

*(3)* By (2), $\Psi(x+u, X+u) = \Psi(x, X)$ for all $u \in T_n$. Changing integration variable $X \mapsto X - u$ in the definition of $\gamma^{(1)}_\Psi$ yields $\gamma^{(1)}_\Psi(x+u, y+u) = \gamma^{(1)}_\Psi(x, y)$ for all $u \in T_n$. A bounded positive trace-class convolution operator on $L^2(T_n)$ is diagonal in the orthonormal Fourier basis $\{\phi_k\}_{k \in \Lambda_n^*}$ with eigenvalues $\langle \phi_k, \gamma^{(1)}_\Psi \phi_k \rangle = N f_k(\Psi)$. Therefore $\lambda_{\max}(\gamma^{(1)}_\Psi)/N = \max_{k \in \Lambda_n^*} f_k(\Psi)$. Finally, by the triangle inequality,
$$f_k(\Psi) = \frac{1}{|T_n|} \int_{T_n^{N-1}} \left|\int_{T_n} e^{-i k \cdot x} \Psi(x, X)\,dx\right|^2 dX \le \frac{1}{|T_n|} \int_{T_n^{N-1}} \left(\int_{T_n} |\Psi(x, X)|\,dx\right)^2 dX = f_0(|\Psi|) \le c_n(\varepsilon),$$
since $|\Psi|$ is a normalized ground state by (2). $\square$

---

## 3. Theorem 2 (Proved): Kinematic Packing Bound $c(\varepsilon) \le \varepsilon$

The problem statement of `PC-90850` establishes the kinematic bound $f_0(\Psi) \le \frac{2\pi}{\sqrt{3}}(\varepsilon + \frac{1-\varepsilon}{N}) \approx 3.6276\,\varepsilon + O(1/N)$ by covering $A(X)$ with unit-radius discs. We improve the constant from $\frac{2\pi}{\sqrt{3}}$ to $1$ via a self-contained local Voronoi cap-truncation proof. The constant $1$ is optimal for the cavity-area inequality (1) below (Theorem 2(3)); we do **not** show that the resulting bound on $f_0$ or on $c(\varepsilon)$ is sharp, and the conjecture of `PC-90850` is that $c(\varepsilon) = 0$.

**Lemma 2.1 (Self-contained Fejes Tóth local Voronoi area bound).** *Let $\widetilde{P} \subset \mathbb{R}^2$ be any $1$-separated set ($|p - q| \ge 1$ for all distinct $p, q \in \widetilde{P}$). Then for every $p \in \widetilde{P}$, its Euclidean Voronoi cell $\widetilde{V}(p) = \{x \in \mathbb{R}^2 : |x - p| \le |x - q|\ \forall q \in \widetilde{P}\}$ satisfies*
$$|\widetilde{V}(p)| \ge \frac{\sqrt{3}}{2}.$$

**Proof.** Translate so that $p = 0 \in \widetilde{P}$, and set $R = 1/\sqrt{3}$. Let $W = \widetilde{V}(0) \cap B(0, R) \subset \widetilde{V}(0)$, so $|\widetilde{V}(0)| \ge |W|$. For each $q \in \widetilde{P} \setminus \{0\}$, the Voronoi half-space constraint is $x \cdot q \le |q|^2/2$, whose boundary line lies at distance $|q|/2 \ge 1/2$ from $0$. Define the circular cap $C(q) = \{x \in B(0, R) : x \cdot q > |q|^2/2\}$. Then $C(q) \neq \emptyset$ if and only if $r := |q| \in [1, 2/\sqrt{3})$, in which case $C(q)$ subtends central angle $2\alpha(r)$ on $\partial B(0, R)$ with
$$\cos \alpha(r) = \frac{r/2}{R} = \frac{\sqrt{3}}{2}\,r \in \left[\frac{\sqrt{3}}{2}, 1\right), \qquad \alpha(r) \in \left(0, \frac{\pi}{6}\right].$$

*Claim: For any two distinct $q_1, q_2 \in \widetilde{P} \setminus \{0\}$ with $r_1 = |q_1|, r_2 = |q_2| \in [1, 2/\sqrt{3})$, the open caps $C(q_1)$ and $C(q_2)$ are disjoint (equivalently, the angle $\theta \in [0, \pi]$ between $q_1$ and $q_2$ satisfies $\theta \ge \alpha(r_1) + \alpha(r_2)$).*

To prove the claim, write $x = r_1^2 = 1 + u$ and $y = r_2^2 = 1 + v$ with $u, v \in [0, \tfrac{1}{3})$. Since $|q_1 - q_2| \ge 1$, the law of cosines gives $\cos\theta \le \frac{x + y - 1}{2\sqrt{xy}}$. Meanwhile,
$$\cos(\alpha(r_1) + \alpha(r_2)) = \frac{3}{4}\sqrt{xy} - \sqrt{1 - \frac{3}{4}x}\sqrt{1 - \frac{3}{4}y}.$$
Because $\alpha(r_1) + \alpha(r_2) \le \pi/3 < \pi$ and $\cos$ is strictly decreasing on $[0, \pi]$, $\theta \ge \alpha(r_1) + \alpha(r_2)$ follows from $\cos\theta \le \cos(\alpha(r_1) + \alpha(r_2))$, which upon multiplying by $4\sqrt{xy} > 0$ is equivalent to
$$3xy - 2(x + y - 1) \ge \sqrt{xy(4 - 3x)(4 - 3y)}.$$
In terms of $u, v \in [0, \tfrac{1}{3})$, the left-hand side is $\mathrm{LHS}(u, v) = 1 + u + v + 3uv \ge 1 > 0$, while the square of the right-hand side is $\mathrm{RHS}^2(u, v) = (1 + u)(1 + v)(1 - 3u)(1 - 3v)$. Direct polynomial expansion yields the exact identity (certified in `verify_certificate.py`, check `P03`):
$$\mathrm{LHS}(u, v)^2 - \mathrm{RHS}^2(u, v) = 4(u + v + u^2 + uv + v^2) \ge 0,$$
with equality if and only if $u = v = 0$. This proves the claim.

Since the caps $\{C(q_i)\}_{i=1}^m$ are pairwise disjoint inside $B(0, R)$, their central angles satisfy $\sum_{i=1}^m 2\alpha_i \le 2\pi$, i.e., $\sum_{i=1}^m \alpha_i \le \pi$. The area of a cap of half-angle $\alpha \in (0, \pi/6]$ in $B(0, R)$ is $|C(\alpha)| = R^2(\alpha - \tfrac{1}{2}\sin(2\alpha))$. The ratio $|C(\alpha)|/\alpha = R^2(1 - \frac{\sin(2\alpha)}{2\alpha})$ is strictly increasing on $(0, \pi/6]$ because $\frac{d}{dt}(1 - \frac{\sin t}{t}) = \frac{\sin t - t\cos t}{t^2} > 0$ for $t \in (0, \pi/3]$ (check `P04`). Hence $|C(\alpha_i)| \le \frac{\alpha_i}{\pi/6} |C(\pi/6)|$, and summing over $i$ gives
$$\sum_{i=1}^m |C(q_i)| \le \frac{\sum_{i=1}^m \alpha_i}{\pi/6} |C(\pi/6)| \le 6\,|C(\pi/6)|.$$
Therefore
$$|\widetilde{V}(0)| \ge |W| = |B(0, 1/\sqrt{3})| - \sum_{i=1}^m |C(q_i)| \ge |B(0, 1/\sqrt{3})| - 6\,|C(\pi/6)| = \frac{\sqrt{3}}{2},$$
since removing $6$ congruent caps of half-angle $\pi/6$ from $B(0, 1/\sqrt{3})$ leaves the regular hexagon of circumradius $1/\sqrt{3}$ and inradius $1/2$, whose area is $6 \cdot \frac{1}{2} \cdot \frac{1}{2} \cdot \frac{1}{\sqrt{3}} = \frac{\sqrt{3}}{2}$. $\square$

**Theorem 2 (Kinematic Packing Bound).** *For every integer $n \ge 2$, every $\varepsilon \in (0, 1)$, every valid $(N-1)$-particle configuration $X = (x_2, \dots, x_N) \in T_n^{N-1}$ with $d(x_i, x_j) > 1$ ($i < j$), and every normalized symmetric $\Psi \in L^2_{\rm sym}(\Omega_n)$:*
1. *(Pointwise cavity bound)*
   $$\frac{|A(X)|}{|T_n|} \le \varepsilon + \frac{1 - \varepsilon}{N}.$$
2. *(Kinematic condensate bound)*
   $$f_0(\Psi) \le \varepsilon + \frac{1 - \varepsilon}{N}, \qquad \text{and hence} \qquad c(\varepsilon) \le \varepsilon.$$
3. *(The constant $1$ is optimal in the cavity-area bound (1))* *For every fixed $\varepsilon \in (0, 1)$ and all $n > (a-1)^{-1}$, there exists a valid $(N-1)$-particle configuration $X_n^*$ (a contracted close-packed triangular slab) satisfying*
   $$\frac{|A(X_n^*)|}{|T_n|} \ge 1 - (1 - \varepsilon)\left(1 + \frac{4}{\sqrt{3}\,n}\right)^2 = \varepsilon - O\!\left(\frac{1}{n}\right) \xrightarrow{n \to \infty} \varepsilon.$$
   *This concerns the cavity area $|A(X)|/|T_n|$ of a single configuration only. It does not show that the condensate bound (2) on $f_0(\Psi)$, or the bound $c(\varepsilon) \le \varepsilon$, is sharp: equality in the Cauchy–Schwarz step of (2) would need $\Psi(\cdot, X)$ constant on $A(X)$, which the Dirichlet condition excludes, and a ground state need not concentrate on configurations like $X_n^*$ (negative control `N15`).*

**Proof.**
*(1)* Choose a maximal $1$-separated subset $\{y_1, \dots, y_M\} \subset A(X)$ (possibly $M = 0$ if $A(X) = \emptyset$), and set $P = \{x_2, \dots, x_N, y_1, \dots, y_M\} \subset T_n$. Then all pairwise torus distances in $P$ are $\ge 1$. Because the shortest non-zero lattice vector of $\Lambda_n$ has length $na \ge 2a > 2$, the periodic lift $\widetilde{P} = \pi^{-1}(P) \subset \mathbb{R}^2$ is $1$-separated, and each torus Voronoi cell $V(p)$ ($p \in P$) lifts isometrically to the Euclidean Voronoi cell $\widetilde{V}(\tilde{p})$ of any lift $\tilde{p} \in \pi^{-1}(p)$.

For every $x \in A(X)$, we have $d(x, x_j) > 1$ for all $j = 2, \dots, N$, while by maximality of $\{y_1, \dots, y_M\}$ there exists $r \in \{1, \dots, M\}$ with $d(x, y_r) < 1$. Hence $\min_r d(x, y_r) < 1 < \min_j d(x, x_j)$, which implies $x \in \bigcup_{r=1}^M V(y_r)$. Thus $A(X) \subset \bigcup_{r=1}^M V(y_r)$. Applying Lemma 2.1 to every $x_j$ ($j = 2, \dots, N$) yields $|V(x_j)| \ge \frac{\sqrt{3}}{2}$, and therefore
$$|A(X)| \le \sum_{r=1}^M |V(y_r)| = |T_n| - \sum_{j=2}^N |V(x_j)| \le |T_n| - (N - 1)\frac{\sqrt{3}}{2}.$$
Dividing by $|T_n| = \frac{\sqrt{3}}{2(1-\varepsilon)} N$ gives
$$\frac{|A(X)|}{|T_n|} \le 1 - \frac{N-1}{N}(1-\varepsilon) = \varepsilon + \frac{1-\varepsilon}{N}.$$

*(2)* Since $\Psi(x, X) = 0$ for $x \notin A(X)$, Cauchy–Schwarz gives
$$f_0(\Psi) = \frac{1}{|T_n|} \int_{T_n^{N-1}} \left|\int_{A(X)} \Psi(x, X)\,dx\right|^2 dX \le \int_{T_n^{N-1}} \frac{|A(X)|}{|T_n|} \left(\int_{A(X)} |\Psi(x, X)|^2\,dx\right) dX \le \varepsilon + \frac{1-\varepsilon}{N}.$$
Taking $\sup$ over ground states and $\limsup_{n \to \infty}$ gives $c(\varepsilon) \le \varepsilon$.

*(3)* For $n > (a-1)^{-1}$, set $b = 1 + \frac{1}{n} \in (1, a)$ and place $N-1$ discs at $x_{j,k} = b(j e_1 + k e_2)$ for $(j, k) \in \{0, \dots, n-1\}^2 \setminus \{(n-1, n-1)\}$ inside the fundamental parallelogram $P_n = [0, na)e_1 + [0, na)e_2$. By the contraction-clearance lemma proved in Theorem 4(a) below, all pairwise torus distances among these $N-1$ discs are strictly $> 1$. Any point $x = s e_1 + t e_2 \in P_n$ outside the thickened parallelogram $\{s, t \in [-\frac{2}{\sqrt{3}}, (n-1)b + \frac{2}{\sqrt{3}}] \pmod{na}\}$ has perpendicular distance $> \frac{\sqrt{3}}{2} \cdot \frac{2}{\sqrt{3}} = 1$ from all lines $s = jb$ or $t = kb$, and hence lies in $A(X_n^*)$. The complement of the thickened parallelogram in $P_n$ has area at least
$$|T_n| - \frac{\sqrt{3}}{2}\left((n-1)b + \frac{4}{\sqrt{3}}\right)^2.$$
Since $(n-1)b = (n-1)(1 + 1/n) = n - 1/n < n$, dividing by $|T_n| = \frac{\sqrt{3}}{2} n^2 a^2$ and using $a^{-2} = 1 - \varepsilon$ gives
$$\frac{|A(X_n^*)|}{|T_n|} \ge 1 - (1 - \varepsilon)\left(1 + \frac{4}{\sqrt{3}\,n}\right)^2 = \varepsilon - O\!\left(\frac{1}{n}\right). \qquad \square$$

---

## 4. Theorem 3 (Proved): Exact Hexagonal-Cell Variational Upper Bound on $e_n(\varepsilon)$

Let $\hat{e}_1 = (1, 0) = e_1$, $\hat{e}_2 = (\tfrac{1}{2}, \tfrac{\sqrt{3}}{2}) = e_2$, and $\hat{e}_3 = (-\tfrac{1}{2}, \tfrac{\sqrt{3}}{2}) = e_2 - e_1$. For any $\ell > 0$, define the open regular hexagon of inradius $\ell/2$ (and circumradius $\ell/\sqrt{3}$):
$$H_\ell = \left\{u \in \mathbb{R}^2 : |u \cdot \hat{e}_j| < \frac{\ell}{2} \text{ for } j = 1, 2, 3\right\}.$$

**Theorem 3 (Exact Hexagonal Energy Upper Bound).** *For every integer $n \ge 2$ and every $\varepsilon \in (0, 1)$, let $\ell = a - 1 = (1-\varepsilon)^{-1/2} - 1$. Then:*
1. *(Cell confinement and disjointness)* *Let $\mathcal{L}_a = \{a(j e_1 + k e_2) \bmod \Lambda_n : 0 \le j, k \le n-1\}$ be the $N$-site triangular lattice on $T_n$. The $N$ open cells $\{R_m + H_\ell\}_{m=1}^N$ embed injectively and pairwise disjointly into $T_n$, and whenever $x_m \in R_m + H_\ell$ for every $m = 1, \dots, N$, we have $d(x_m, x_{m'}) > 1$ for all $m \neq m'$.*
2. *(Exact rational Dirichlet energy bound)* *The ground-state energy per particle $e_n(\varepsilon) = E_n(\varepsilon)/N$ satisfies*
   $$e_n(\varepsilon) \le \frac{C_{\rm hex}}{(a - 1)^2} < \frac{4 C_{\rm hex}}{\varepsilon^2},$$
   *where*
   $$C_{\rm hex} = \frac{1955793861}{90781385} \approx 21.543997$$
   *is the exact rational Rayleigh quotient of the $D_6$-symmetric polynomial trial function $\phi_1(x, y) = (1 + x^2 + y^2)\prod_{j=1}^3 (\tfrac{1}{4} - (u \cdot \hat{e}_j)^2) \in H^1_0(H_1)$ on the unit-inradius-$1/2$ hexagon $H_1$. (The simpler degree-$6$ factor $\phi_0 = \prod_{j=1}^3 (\tfrac{1}{4} - (u \cdot \hat{e}_j)^2)$ already yields $C_{\rm hex}^{(0)} = \frac{344974}{15835} \approx 21.785538$, both strictly improving on the inscribed-disc bound $4 j_{0,1}^2 \approx 23.13274$ and its rational polynomial certificate $C_{\rm disc} = \frac{1180}{51} \approx 23.137255$.)*

**Proof.**
*(1)* For any $u, v \in H_\ell$, $|u| < \ell/\sqrt{3}$ so $|u - v| < 2\ell/\sqrt{3}$. Any non-zero lattice vector $w = na(k_1 e_1 + k_2 e_2) \in \Lambda_n \setminus \{0\}$ has $|w| \ge na \ge 2a > 2(a-1)/\sqrt{3} = 2\ell/\sqrt{3}$, so the projection $\pi : H_\ell \to T_n$ is injective. Now take distinct $R_m, R_{m'} \in \mathcal{L}_a$ and any lift $w = R_m - R_{m'} + v_0 = a(p e_1 + q e_2)$ with $(p, q) \in \mathbb{Z}^2 \setminus \{(0,0)\}$:
- If $p^2 + pq + q^2 = 1$ (nearest neighbors), then $p e_1 + q e_2 = \pm \hat{e}_j$ for some $j \in \{1, 2, 3\}$. By Cauchy–Schwarz along $\pm \hat{e}_j$,
  $$|w + u - v| \ge (w + u - v) \cdot (\pm \hat{e}_j) = a \pm u \cdot \hat{e}_j \mp v \cdot \hat{e}_j > a - \frac{\ell}{2} - \frac{\ell}{2} = a - \ell = 1.$$
- If $p^2 + pq + q^2 \ge 3$ (non-nearest neighbors), then $|w| \ge \sqrt{3}\,a$, and by the triangle inequality,
  $$|w + u - v| \ge |w| - |u - v| > \sqrt{3}\,a - \frac{2(a-1)}{\sqrt{3}} = \frac{a + 2}{\sqrt{3}} > \sqrt{3} > 1.$$
In particular, $|w + u - v| > 1 > 0$ implies both hard-core admissibility $(x_1, \dots, x_N) \in \Omega_n$ and pairwise disjointness of the cells $R_m + H_\ell$.

*(2)* Let $\phi_1(u) = (1 + |u|^2) \prod_{j=1}^3 (\tfrac{1}{4} - (u \cdot \hat{e}_j)^2)$ on $H_1$. Then $\phi_1 \in C^\infty(\overline{H_1})$ vanishes identically on $\partial H_1$, hence $\phi_1 \in H^1_0(H_1)$. By $D_6$ symmetry, $H_1$ partitions into $12$ congruent copies of the right triangle $T = \{(x, y) : 0 \le x \le \tfrac{1}{2},\ 0 \le y \le x/\sqrt{3}\}$, and both $\phi_1^2$ and $|\nabla \phi_1|^2$ are polynomials in $(x, y^2)$ (even in $y$). Integrating each monomial $x^a y^{2m}$ over $T$ gives
$$\int_0^{1/2} \int_0^{x/\sqrt{3}} x^a y^{2m}\,dy\,dx = \frac{1}{\sqrt{3}} \cdot \frac{1}{(2m+1)(a+2m+2) 3^m 2^{a+2m+2}}.$$
The common factor $1/\sqrt{3}$ cancels in the Rayleigh quotient, yielding the exact rational values (certified in `verify_certificate.py`, checks `P08`–`P09`):
$$R[\phi_0] = \frac{\int_T |\nabla \phi_0|^2}{\int_T \phi_0^2} = \frac{344974}{15835}, \qquad C_{\rm hex} = R[\phi_1] = \frac{\int_T |\nabla \phi_1|^2}{\int_T \phi_1^2} = \frac{1955793861}{90781385}.$$
Rescaling $\varphi_\ell(u) = \ell^{-1} \|\phi_1\|_{L^2(H_1)}^{-1} \phi_1(u/\ell) \in H^1_0(H_\ell)$ gives $\|\varphi_\ell\|_2 = 1$ and $\|\nabla \varphi_\ell\|_2^2 = C_{\rm hex}/\ell^2$. Because the $N!$ permuted product states $\Phi_\sigma(x_1, \dots, x_N) = \prod_{m=1}^N \varphi_\ell(x_{\sigma(m)} - R_m)$ have pairwise disjoint supports inside $\Omega_n$ by (1), the symmetric trial function $\Psi_{\rm trial} = (N!)^{-1/2} \sum_{\sigma \in S_N} \Phi_\sigma \in H^1_{0,\rm sym}(\Omega_n)$ is normalized and has exact energy $N C_{\rm hex}/\ell^2$. By the Rayleigh–Ritz variational principle, $e_n(\varepsilon) \le C_{\rm hex}/(a-1)^2$. Finally, for every $\varepsilon \in (0, 1)$,
$$(1 - \varepsilon)\left(1 + \frac{\varepsilon}{2}\right)^2 = 1 - \frac{3}{4}\varepsilon^2 - \frac{1}{4}\varepsilon^3 < 1 \implies a = (1-\varepsilon)^{-1/2} > 1 + \frac{\varepsilon}{2} \implies a - 1 > \frac{\varepsilon}{2},$$
giving $C_{\rm hex}/(a-1)^2 < 4 C_{\rm hex}/\varepsilon^2$ (check `P10`). $\square$

---

## 5. Theorem 4 (Proved): Configuration-Space Exchange Connectivity vs. Small-$n$ Jamming

The problem statement observes that the order of limits ($n \to \infty$ at fixed $\varepsilon > 0$ first) is critical because small boxes jam while large boxes allow particle exchange. We establish explicit quantitative thresholds for both regimes.

**Theorem 4 (Connectivity and Jamming Thresholds).**
1. *(Large-$n$ exchange connectivity)* *For any integer $n \ge 2$ and $\varepsilon \in (0, 1)$ satisfying*
   $$n(a - 1) > 2\sqrt{3} - 2 \qquad \left(\text{in particular, whenever } n > \frac{4\sqrt{3} - 4}{\varepsilon}\right),$$
   *all $N!$ permutations of the triangular lattice $\mathcal{L}_a$ lie in a single connected component of $\Omega_n(\varepsilon)$.* *(Revision 2: revision 1 stated the weaker threshold $n(a-1) > 4/\sqrt{3} - 1$, but its proof was wrong, see below. For $4/\sqrt{3} - 1 < n(a-1) \le 2\sqrt{3} - 2$ we make no claim.)*
2. *(Small-$n$ jamming for $n = 2$, $N = 4$)* *For $n = 2$ and every $\varepsilon \in (0, \tfrac{51}{676}]$ (equivalently $1 < a \le \tfrac{26}{25}$), the configuration space $\Omega_2(\varepsilon)$ is strictly disconnected and has at least $6$ distinct connected components: no continuous path in $\Omega_2(\varepsilon)$ connects the triangular lattice configuration $(0, M_1, M_2, M_3)$ (where $M_1 = a e_1$, $M_2 = a e_2$, $M_3 = a(e_1+e_2)$) to $(0, M_{\sigma(1)}, M_{\sigma(2)}, M_{\sigma(3)})$ for any $\sigma \in S_3 \setminus \{\mathrm{id}\}$.*

**Proof.**
*(1)* Since $n(a-b) + 2b \to n(a-1) + 2 > 2\sqrt{3}$ as $b \to 1^+$, we can choose $b \in (1, \min(a, 2/\sqrt{3}))$ with
$$n(a - b) + 2b > 2\sqrt{3}. \qquad (4.1)$$
Set $g := na - (n-1)b = n(a-b) + b > b$ and $W := \frac{\sqrt{3}}{2} g$. Then (4.1) reads $W + \frac{\sqrt{3}}{2} b > 3$. (Revision 1 asked only for $W > 2$; that is not enough, see Step 2.)

*Step 1 (Contraction path).* For $t \in [b, a]$, set $R_{j,k}^{(t)} = t(j e_1 + k e_2) \in P_n$ ($0 \le j, k \le n-1$). Intra-parallelogram distances are $t|(j-j')e_1 + (k-k')e_2| \ge t \ge b > 1$. For any non-zero torus shift $(m_1, m_2) \in \mathbb{Z}^2 \setminus \{(0,0)\}$, write the shifted difference as $u_1 e_1 + u_2 e_2$ with $u_1 = t(j-j') + na m_1$ and $u_2 = t(k-k') + na m_2$, whose squared length is $u_1^2 + u_1 u_2 + u_2^2$.
- If $m_1 \neq 0$ and $m_2 = 0$ (by symmetry assume $m_1 \ge 1$), then $u_1 \ge na - t(n-1) = t + n(a-t) \ge a$ and $u_2 = s t$ ($s \in \mathbb{Z}$). If $s \ge 0$, $u_1^2 + u_1 u_2 + u_2^2 \ge u_1^2 \ge a^2 > 1$. If $s = -1$, $u_1^2 - u_1 t + t^2 = (u_1 - t)^2 + u_1 t \ge u_1 t \ge ab > 1$. If $s \le -2$, $u_1^2 + u_1 u_2 + u_2^2 = (u_1 + \frac{1}{2}u_2)^2 + \frac{3}{4}u_2^2 \ge \frac{3}{4}(4t^2) = 3t^2 > 3 > 1$. The case $m_1 = 0, m_2 \neq 0$ is identical.
- If $m_1 \neq 0$ and $m_2 \neq 0$, then $|u_1| \ge a$ and $|u_2| \ge a$, so $u_1^2 + u_1 u_2 + u_2^2 \ge (|u_1| - |u_2|)^2 + |u_1||u_2| \ge a^2 > 1$.

Thus $t \mapsto (R_{j,k}^{(t)})$ stays strictly inside $\Omega_n(\varepsilon)$ for all $t \in [b, a]$ (check `P11`).

*Step 2 (Edge transposition; repaired in revision 2).* Work at $t = b$. Revision 1 moved $p_1$ out of the column and then slid $p_2$ along $-e_2$ inside the column. That slide is not valid near close packing: halfway down, $p_2$ is at distance $\frac{\sqrt{3}}{2} b$ from the fixed disc at $R^{(b)}_{n-2,1} = (n-2)b\,e_1 + b\,e_2$, and $\frac{\sqrt{3}}{2} b < 1$ for $b < 2/\sqrt{3}$ (negative control `N13`). The path below moves $p_2$ sideways first.

*Coordinates.* Let $\hat{n}_1 = (\tfrac{\sqrt{3}}{2}, -\tfrac{1}{2})$, the unit vector orthogonal to $e_2$ with $\hat n_1 \cdot e_1 = \frac{\sqrt{3}}{2}$. For a point $x$ write $w = (x - R^{(b)}_{n-1,0}) \cdot \hat{n}_1$ and $v = (x - R^{(b)}_{n-1,0}) \cdot e_2$; these are orthonormal coordinates, so $|x - y|^2 = (\Delta w)^2 + (\Delta v)^2$. A point $s e_1 + t e_2$ has $w$-coordinate $\frac{\sqrt{3}}{2}(s - (n-1)b)$, and a torus shift $m_1 na\,e_1 + m_2 na\,e_2$ changes $w$ by $\frac{\sqrt{3}}{2} m_1 na$. Hence every image of every disc of $R^{(b)}$ has $w \in \{\frac{\sqrt{3}}{2}((j - (n-1))b + m_1 na)\}$, and:
- (F1) the images with $w = 0$ are exactly the column $j = n-1$ ($m_1 = 0$), at $v \in \{kb + m_2 na\}$; relative to the moving pair $p_1 = R^{(b)}_{n-1,0}$ ($v = 0$) and $p_2 = R^{(b)}_{n-1,1}$ ($v = b$), the other ones have $v = kb$ ($2 \le k \le n-1$) or $v \le (n-1)b - na = -g$ or $v \ge na > 2b$;
- (F2) all other images have $w \le -\frac{\sqrt{3}}{2} b$ (columns $j \le n-2$ with $m_1 = 0$, and all $m_1 \le -1$) or $w \ge W$ (all $m_1 \ge 1$);
- (F3) the images with $w = -\frac{\sqrt{3}}{2} b$ are the column $j = n-2$ (for $n = 2$ this is column $0$), at $v \in \{-\frac{b}{2} + kb + m_2 na\}$; the only such $v$ in $(-\frac{b}{2}, \frac{3b}{2})$ is $v = \frac{b}{2}$. All images with $w < -\frac{\sqrt{3}}{2} b$ have $w \le -\sqrt{3}\,b$ or $w \le -\frac{\sqrt{3}}{2} na$, hence are at distance $> 1$ from every point with $w \ge 0$.

*Parameters.* Choose $\delta, s_1$ with
$$\delta > \max\!\left(0,\ 1 - \tfrac{\sqrt{3}}{2} b\right), \qquad s_1 - \delta > 1, \qquad W - s_1 > 1. \qquad (4.2)$$
This is possible: since $b < 2/\sqrt{3}$, take $\delta = 1 - \frac{\sqrt{3}}{2} b + \eta$ and $s_1 = \delta + 1 + \eta$ with $\eta > 0$; then $W - s_1 = W + \frac{\sqrt{3}}{2} b - 2 - 2\eta$, which is $> 1$ for small $\eta$ by (4.1).

*Path.* In $(w, v)$ coordinates, with all other discs fixed:
1. move $p_1$ from $(0, 0)$ to $(s_1, 0)$;
2. move $p_2$ from $(0, b)$ to $(\delta, b)$ (sideways first);
3. slide $p_2$ from $(\delta, b)$ to $(\delta, 0)$ (along $-e_2$);
4. move $p_2$ from $(\delta, 0)$ to $(0, 0)$;
5. move $p_1$ from $(s_1, 0)$ to $(s_1, b)$;
6. move $p_1$ from $(s_1, b)$ to $(0, b)$.

At the end $p_1$ and $p_2$ have exchanged sites. During the whole path the moving disc has $0 \le w \le s_1$ and $0 \le v \le b$. Clearances (each strictly $> 1$):
- *Images with $w \ge W$* (F2): distance $\ge W - s_1 > 1$ in every segment.
- *Images with $w < -\frac{\sqrt{3}}{2} b$*: distance $> 1$ by (F3).
- *Column $n-2$* (F3): in segments 1, 2, 4 and 6 the moving disc has $v \in \{0, b\}$, at $v$-distance $\ge \frac{b}{2}$ from every image of column $n-2$, and $w \ge 0$, so the squared distance is $\ge \frac{3}{4}b^2 + \frac{1}{4}b^2 = b^2 > 1$. In segment 3 (this is the repaired step) $w = \delta$, so the distance is $\ge \delta + \frac{\sqrt{3}}{2} b > 1$. In segment 5, $w = s_1 > 1$.
- *Fixed discs of column $n-1$* (F1): their $v$ lies outside $(-g, 2b)$ with $g > b$, so for $0 \le v \le b$ the $v$-distance alone is $\ge b > 1$.
- *The other moving disc.* Segment 1: $p_2$ sits at $(0, b)$, and $p_1$ is at $v = 0$, distance $\ge b$. Segment 2: $p_1$ sits at $(s_1, 0)$ and $p_2$ is at $v = b$, distance $\ge b$. Segments 3–4: $p_1$ sits at $(s_1, 0)$ and $p_2$ has $w \le \delta$, distance $\ge s_1 - \delta > 1$. Segment 5: $p_2$ sits at $(0, 0)$ and $p_1$ has $w = s_1 > 1$. Segment 6: $p_2$ sits at $(0, 0)$ and $p_1$ is at $v = b$, distance $\ge b$. Images of the other moving disc with $m_1 \neq 0$ or $m_2 \neq 0$ fall under (F1)/(F2) in the same way ($v$-distance $\ge na - b > b$ or $w$-distance $\ge W - s_1$).

So the path stays in $\Omega_n(\varepsilon)$. Adding the three conditions in (4.2) gives $\frac{\sqrt{3}}{2}(g + b) > 3$, i.e. exactly (4.1); as $b \to 1^+$ this is the threshold $n(a - 1) > 2\sqrt{3} - 2$, which is the condition suggested in the review. Check `P12` builds this path for $(n, a) = (2, \tfrac74), (3, \tfrac{149}{100}), (5, \tfrac{13}{10}), (10, \tfrac{23}{20}), (37, \tfrac{26}{25})$ with $b = \tfrac{10001}{10000}$ and rational $\delta, s_1$ satisfying (4.2), and computes the exact minimum distance between the moving disc and every image of every other disc over each segment (a quadratic in the segment parameter, minimized exactly in $\mathbb{Q}$ in the coordinates $(\sigma, v)$ with $w = \frac{\sqrt3}{2}\sigma$). Every minimum is $> 1$. `N13` runs revision 1's path in the same way and finds the clash $\frac{3}{4}b^2 < 1$; `N14` shows that revision 1's thresholds do not satisfy (4.1).

*From one swap to all permutations.* Then expand back to $t = a$ by Step 1. At $t = a$ the lattice is invariant under translation by $a e_1$ and $a e_2$, and rigid translations are paths in $\Omega_n(\varepsilon)$, so any vertical nearest-neighbor pair can be moved to the sites $(n-1, 0), (n-1, 1)$, swapped as above, and moved back. The reflection exchanging $e_1$ and $e_2$ is an isometry preserving $\Lambda_n$ and $\mathcal{L}_a$, so horizontal nearest-neighbor pairs are swapped the same way. The nearest-neighbor graph of the $n \times n$ torus grid is connected, so these transpositions generate $S_N$ and all $N!$ permutations of $\mathcal{L}_a$ lie in one connected component. The $\varepsilon$ form follows from $a - 1 > \varepsilon/2$ (check `P10`): $n > (4\sqrt3 - 4)/\varepsilon$ gives $n(a-1) > 2\sqrt3 - 2$ (check `P17`).

*(2)* Fix $n = 2$ and $1 < a \le \frac{26}{25}$ (so $0 < \varepsilon = 1 - a^{-2} \le \frac{51}{676}$). Suppose for contradiction that a continuous path $t \mapsto (x_1(t), x_2(t), x_3(t), x_4(t)) \in \Omega_2(\varepsilon)$ connects $(0, M_1, M_2, M_3)$ to $(0, M_{\sigma(1)}, M_{\sigma(2)}, M_{\sigma(3)})$ with $\sigma \neq \mathrm{id}$. Subtracting $x_1(t)$ at every $t$ (an isometry of $T_2$) fixes $x_1(t) \equiv 0$, so $x_2(t), x_3(t), x_4(t) \in T_2 \setminus \overline{B(0, 1)}$.

The four lattice points $\{0, M_1, M_2, M_3\}$ partition $T_2$ into four congruent hexagonal Voronoi cells $V_{\mathcal{L}}(0), V_{\mathcal{L}}(M_1), V_{\mathcal{L}}(M_2), V_{\mathcal{L}}(M_3)$ of circumradius $a/\sqrt{3} < 1$. Hence $T_2 \setminus \overline{B(0, 1)} \subset V_{\mathcal{L}}(M_1) \cup V_{\mathcal{L}}(M_2) \cup V_{\mathcal{L}}(M_3)$. Since $x_2(0), x_3(0), x_4(0)$ start at $M_1, M_2, M_3$ and end at a distinct permutation, there is a first time $t_* \in (0, 1)$ at which some particle reaches the boundary between two cells; by $D_6$ and permutation symmetry we may assume $x_2 := x_2(t_*) \in V_{\mathcal{L}}(M_1) \cap V_{\mathcal{L}}(M_2)$ and $d(x_2, 0) > 1$.

The edge $V_{\mathcal{L}}(M_1) \cap V_{\mathcal{L}}(M_2)$ consists of two antipodal segments (related by $x \mapsto -x$): $\{s(e_1 + e_2) : \frac{a}{3} \le s \le \frac{2a}{3}\}$ ending at the circumcenter $C_+ = \frac{2a}{3}(e_1 + e_2)$ of $\triangle_+ = \triangle(0, 2a e_1, 2a e_2)$, and its negative ending at $C_- = \frac{4a}{3}(e_1 + e_2)$ of $\triangle_- = \triangle(2a e_1, 2a e_2, 2a(e_1+e_2))$. Without loss of generality $x_2 = s(e_1 + e_2)$ with $\sqrt{3}\,s = d(x_2, 0) > 1$ and $s \le \frac{2a}{3}$, so
$$d(x_2, C_+) = \frac{2a}{\sqrt{3}} - \sqrt{3}\,s < \frac{2a}{\sqrt{3}} - 1, \qquad d(x_2, M_k) \le d(x_2, C_+) + d(C_+, M_k) < \sqrt{3}\,a - 1 \quad (k = 1, 2, 3).$$

Now let $K_\pm(a) = \triangle_\pm \setminus \overline{B(0, 1)}$ (in torus distance).
- *Step A ($B(x_2, 1)$ covers all of $K_+(a)$):* Partitioning $\triangle_+$ into $6$ congruent right triangles around $C_+ = (a, a/\sqrt{3})$ and restricting by symmetry to $0 \le x \le a$, $0 \le y \le x/\sqrt{3}$ with $x^2 + y^2 > 1$, the squared distance $(a-x)^2 + (a/\sqrt{3}-y)^2$ is strictly decreasing in both $x$ and $y$, so its supremum is attained on the arc $r = 1$, $0 \le \theta \le \pi/6$, where $2ax + \frac{2a}{\sqrt{3}}y = \frac{4a}{\sqrt{3}}\cos(\frac{\pi}{6} - \theta)$ is minimized at $\theta = 0$ ($u = (1,0)$). Hence $d(u, C_+) \le \sqrt{(a-1)^2 + a^2/3}$ for all $u \in K_+(a)$. For $a \le \frac{26}{25}$ (check `P13` with exact rational brackets for $\sqrt{3}$),
  $$d(u, x_2) \le d(u, C_+) + d(C_+, x_2) < \sqrt{(a-1)^2 + \frac{a^2}{3}} + \frac{2a}{\sqrt{3}} - 1 < \frac{61}{100} + \frac{2(26/25)}{1.73205} - 1 < 1.$$
  Thus $x_3(t_*), x_4(t_*) \notin K_+(a)$, so both must lie in $K_-(a)$.
- *Step B ($K_-(a) \setminus B(x_2, 1) \subset B(C_-, 1/2)$):* Let $u \in K_-(a)$ satisfy $d(u, C_-) \ge 1/2$. By $D_3$ symmetry of $\triangle_-$, assume $u$ lies in the Voronoi cell $V_{\mathcal{L}}(M_1)$ (so $d(u, M_1) \le a/\sqrt{3}$). Shift coordinates so $M_1 = (0, 0)$, the vertices of $\triangle_-$ adjacent to $M_1$ are $(\pm a, 0)$, $C_- = (0, a/\sqrt{3})$, and $x \ge 0, y \ge 0$. From $(a-x)^2 + y^2 > 1$ and $x^2 + y^2 \le a^2/3$, we get $2ax < a^2 - 1 + x^2 + y^2 \le \frac{4}{3}a^2 - 1$, so $x < x_1 := \frac{4a^2 - 3}{6a} \le \frac{829}{3900} < \frac{1}{2}$ for $a \le \frac{26}{25}$. From $x^2 + (a/\sqrt{3} - y)^2 \ge \frac{1}{4}$ and $y \le a/\sqrt{3}$, we obtain
  $$y \le \frac{a}{\sqrt{3}} - \sqrt{\frac{1}{4} - x_1^2} < \frac{26/25}{1.73205} - \frac{45}{100} < \frac{151}{1000}.$$
  Substituting this upper bound on $y$ back into $(a-x)^2 > 1 - y^2$ gives $a - x > \frac{988}{1000}$, hence $x < a - \frac{988}{1000} \le \frac{13}{250}$. Therefore $d(u, M_1) = \sqrt{x^2 + y^2} < \frac{16}{100}$, and by the triangle inequality (check `P14`):
  $$d(u, x_2) \le d(u, M_1) + d(M_1, x_2) < \frac{16}{100} + (\sqrt{3}\,a - 1) < \frac{16}{100} + 1.73206 \cdot \frac{26}{25} - 1 < 1.$$
  Hence every $u \in K_-(a) \setminus B(x_2, 1)$ satisfies $d(u, C_-) < 1/2$.

Consequently, both $x_3(t_*)$ and $x_4(t_*)$ must lie in $B(C_-, 1/2)$, forcing $d(x_3(t_*), x_4(t_*)) \le d(x_3(t_*), C_-) + d(C_-, x_4(t_*)) < 1/2 + 1/2 = 1$, a contradiction. Therefore all $3! = 6$ permutations of $(M_1, M_2, M_3)$ relative to $x_1 = 0$ lie in distinct connected components of $\Omega_2(\varepsilon)$. $\square$

---

## 6. Theorem 5 (Proved): Dirichlet Torsional-Rigidity / Roomy-Cavity Decomposition and Neumann Contrast

For any open subset $U \subset T_n$, let $\lambda_1(U) = \inf\{\int_U |\nabla v|^2 / \int_U v^2 : v \in H^1_0(U) \setminus \{0\}\}$ be its Dirichlet principal eigenvalue (with $\lambda_1(\emptyset) = +\infty$) and let $T(U)$ be its torsional rigidity:
$$T(U) := \sup_{v \in H^1_0(U) \setminus \{0\}} \frac{\left(\int_U v\,dx\right)^2}{\int_U |\nabla v|^2\,dx}.$$
By Cauchy–Schwarz, $\left(\int_U v\,dx\right)^2 \le |U| \int_U v^2\,dx \le \frac{|U|}{\lambda_1(U)} \int_U |\nabla v|^2\,dx$ for every $v \in H^1_0(U)$, so
$$T(U) \le \frac{|U|}{\lambda_1(U)}$$
holds unconditionally on every open subset $U \subset T_n$ (with no topological or embedding assumptions).

Given a valid $(N-1)$-particle configuration $X$ and any threshold $\Lambda > 0$, decompose $A(X) = \bigsqcup_\alpha A_\alpha(X)$ into its connected components and partition them into:
- the **tight pockets** $A_{\ge \Lambda}(X) := \bigsqcup_{\lambda_1(A_\alpha(X)) \ge \Lambda} A_\alpha(X)$, and
- the **$\Lambda$-roomy pockets** $A_{< \Lambda}(X) := \bigsqcup_{\lambda_1(A_\alpha(X)) < \Lambda} A_\alpha(X)$.

**Theorem 5 (Dirichlet Torsional-Rigidity Decomposition & Neumann Contrast).** *For every $n \ge 2$, $\varepsilon \in (0, 1)$, and $\Lambda > 0$:*
1. *(General Dirichlet states)* *For every normalized $\Psi \in H^1_{0,\rm sym}(\Omega_n)$ with energy per particle $e(\Psi) = \frac{1}{N}\langle \Psi, H_n \Psi \rangle$,*
   $$\sqrt{f_0(\Psi)} \le \sqrt{\left(\varepsilon + \frac{1 - \varepsilon}{N}\right)\frac{e(\Psi)}{\Lambda}} + \sqrt{\mathbb{E}_{|\Psi|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right]}.$$
2. *(Explicit $n$-uniform ground-state bound)* *For every normalized ground state $\Psi_n$ of $H_n$,*
   $$\sqrt{f_0(\Psi_n)} \le \sqrt{\frac{4 C_{\rm hex}}{\Lambda \varepsilon}\left(1 + \frac{1 - \varepsilon}{N \varepsilon}\right)} + \sqrt{\mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right]},$$
   *with $C_{\rm hex} = \frac{1955793861}{90781385} \approx 21.5440$ from Theorem 3.*
3. *(Neumann contrast)* *The Dirichlet boundary condition $\Psi \in H^1_0(\Omega_n)$ in (1) is indispensable: for the constant Neumann ground state $\Psi_c = |\Omega_n|^{-1/2} \mathbf{1}_{\Omega_n} \in H^1_{\rm sym}(\Omega_n) \setminus H^1_0(\Omega_n)$ (which has Neumann energy $e_{\rm Neu}(\Psi_c) = 0$), Jensen's inequality gives $f_0(\Psi_c) \ge Z_N / (|T_n| Z_{N-1})$ (where $Z_k$ is the $k$-particle hard-disc configuration volume on $T_n$), which remains strictly positive as $n \to \infty$ for every $\varepsilon \in (0, 1)$.*

**Proof.**
*(1)* For almost every $X \in T_n^{N-1}$, the slice $x \mapsto \Psi(x, X)$ belongs to $H^1_0(A(X))$, and hence its restrictions to $A_{\ge \Lambda}(X)$ and $A_{<\Lambda}(X)$ belong to $H^1_0(A_{\ge \Lambda}(X))$ and $H^1_0(A_{<\Lambda}(X))$, respectively. Writing
$$\int_{A(X)} \Psi(x, X)\,dx = \int_{A_{\ge \Lambda}(X)} \Psi(x, X)\,dx + \int_{A_{<\Lambda}(X)} \Psi(x, X)\,dx,$$
Minkowski's inequality in $L^2(T_n^{N-1}, |T_n|^{-1}\,dX)$ gives $\sqrt{f_0(\Psi)} \le I_1^{1/2} + I_2^{1/2}$, where
$$I_1 = \frac{1}{|T_n|} \int_{T_n^{N-1}} \left|\int_{A_{\ge \Lambda}(X)} \Psi(x, X)\,dx\right|^2 dX, \qquad I_2 = \frac{1}{|T_n|} \int_{T_n^{N-1}} \left|\int_{A_{<\Lambda}(X)} \Psi(x, X)\,dx\right|^2 dX.$$
On $A_{\ge \Lambda}(X)$, we have $\lambda_1(A_{\ge \Lambda}(X)) = \inf_{\alpha : \lambda_1(A_\alpha) \ge \Lambda} \lambda_1(A_\alpha(X)) \ge \Lambda$, so $T(A_{\ge \Lambda}(X)) \le |A_{\ge \Lambda}(X)|/\Lambda \le |A(X)|/\Lambda$. Therefore, by Theorem 2(1) and symmetry of $\Psi$,
$$I_1 \le \int_{T_n^{N-1}} \frac{|A(X)|}{|T_n|\,\Lambda} \left(\int_{A(X)} |\nabla_x \Psi(x, X)|^2\,dx\right) dX \le \left(\varepsilon + \frac{1-\varepsilon}{N}\right)\frac{1}{\Lambda} \int_{\Omega_n} |\nabla_{x_1} \Psi|^2 = \left(\varepsilon + \frac{1-\varepsilon}{N}\right)\frac{e(\Psi)}{\Lambda}.$$
On $A_{<\Lambda}(X)$, Cauchy–Schwarz gives
$$I_2 \le \int_{T_n^{N-1}} \frac{|A_{<\Lambda}(X)|}{|T_n|} \left(\int_{A(X)} |\Psi(x, X)|^2\,dx\right) dX = \mathbb{E}_{|\Psi|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right].$$
Combining $I_1^{1/2} + I_2^{1/2}$ proves (1).

*(2)* Substitute $e(\Psi_n) = e_n(\varepsilon) \le 4 C_{\rm hex}/\varepsilon^2$ from Theorem 3(2) into (1) (check `P15`):
$$\left(\varepsilon + \frac{1-\varepsilon}{N}\right)\frac{4 C_{\rm hex}}{\Lambda \varepsilon^2} = \frac{4 C_{\rm hex}}{\Lambda \varepsilon}\left(1 + \frac{1-\varepsilon}{N\varepsilon}\right).$$

*(3)* For $\Psi_c = Z_N^{-1/2} \mathbf{1}_{\Omega_n}$, we have $\int_{T_n} \Psi_c(x, X)\,dx = Z_N^{-1/2} |A(X)|$ for valid $X \in \Omega_{n, N-1}$ (where $|\Omega_{n, N-1}| = Z_{N-1}$). By Jensen's inequality on the probability measure $Z_{N-1}^{-1}\,dX$ on $\Omega_{n, N-1}$,
$$f_0(\Psi_c) = \frac{Z_{N-1}}{|T_n|\,Z_N} \int_{\Omega_{n, N-1}} |A(X)|^2 \frac{dX}{Z_{N-1}} \ge \frac{Z_{N-1}}{|T_n|\,Z_N} \left(\int_{\Omega_{n, N-1}} |A(X)| \frac{dX}{Z_{N-1}}\right)^2 = \frac{Z_N}{|T_n|\,Z_{N-1}},$$
using $\int_{\Omega_{n, N-1}} |A(X)|\,dX = Z_N$. (Check `N01` on the exact 1D hard-rod analogue.) $\square$

---

## 7. Theorem 6 (Conditional): Sufficient Conditions for the Milestone and Full Task

**Theorem 6 (Conditional sufficient conditions).** *Let $C_{\rm hex} = \frac{1955793861}{90781385}$ be the exact constant of Theorem 3.*
1. *(Sufficient condition for the Milestone)* *Fix an integer $k \ge 1$. Suppose there exist $\varepsilon_k > 0$ and $B_k > 0$ such that for $\Lambda_k(\varepsilon) := \varepsilon^{-(k+1)}$ and every $\varepsilon \in (0, \varepsilon_k)$,*
   $$\limsup_{n \to \infty} \sup_{\Psi_n \text{ g.s.}} \mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda_k(\varepsilon)}(X)|}{|T_n|}\right] \le B_k\,\varepsilon^k.$$
   *Then $c(\varepsilon) \le \left(\sqrt{4 C_{\rm hex}} + \sqrt{B_k}\right)^2 \varepsilon^k$ for all $\varepsilon \in (0, \varepsilon_k)$. In particular, if this roomy-cavity suppression holds for every $k \ge 1$, the Milestone of `PC-90850` holds.* *(This is a sufficient condition only.)*
2. *(Sufficient condition for the Full Task)* *Fix $\varepsilon \in (0, 1)$. Suppose the thermodynamic-limit ground states satisfy the vanishing roomy-cavity density condition*
   $$\lim_{\Lambda \to \infty} \limsup_{n \to \infty} \sup_{\Psi_n \text{ g.s.}} \mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right] = 0.$$
   *Then $c(\varepsilon) = 0$ identically (and hence, by Theorem 1(3), there is no Penrose–Onsager Bose–Einstein condensate at any momentum in any ground state). If this holds for all $\varepsilon \in (0, \varepsilon_0)$, then the full Task of `PC-90850` is solved affirmatively.*

**Proof.**
*(1)* Fix $\varepsilon \in (0, \varepsilon_k)$ and set $\Lambda = \Lambda_k(\varepsilon) = \varepsilon^{-(k+1)}$ in Theorem 5(2). Taking $\sup$ over normalized ground states $\Psi_n$ and then $\limsup_{n \to \infty}$ (so $(1-\varepsilon)/(N\varepsilon) \to 0$) yields
$$\sqrt{c(\varepsilon)} \le \sqrt{\frac{4 C_{\rm hex}}{\varepsilon^{-(k+1)} \cdot \varepsilon}} + \sqrt{B_k\,\varepsilon^k} = \left(\sqrt{4 C_{\rm hex}} + \sqrt{B_k}\right) \varepsilon^{k/2}.$$
Squaring both sides gives $c(\varepsilon) \le (\sqrt{4 C_{\rm hex}} + \sqrt{B_k})^2 \varepsilon^k$ (check `P16`).

*(2)* Fix $\varepsilon \in (0, 1)$ and any $\Lambda > 0$. Taking $\sup$ over ground states and $\limsup_{n \to \infty}$ in Theorem 5(2) gives
$$\sqrt{c(\varepsilon)} \le \sqrt{\frac{4 C_{\rm hex}}{\Lambda \varepsilon}} + \limsup_{n \to \infty} \sup_{\Psi_n \text{ g.s.}} \sqrt{\mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right]}.$$
Letting $\Lambda \to \infty$ drives the first term to $0$ (since $4 C_{\rm hex}/\varepsilon$ is finite and independent of $\Lambda$) and the second term to $0$ by hypothesis, forcing $c(\varepsilon) = 0$. $\square$

**Remarks (revision 2).**
- *Form of the hypothesis in (2).* Since $|A_{<\Lambda}(X)|$ is nondecreasing in $\Lambda$ for each $X$, the function $F(\Lambda) := \limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]$ is nondecreasing, so $\lim_{\Lambda \to \infty} F(\Lambda) = 0$ holds if and only if $F(\Lambda) = 0$ for every fixed $\Lambda > 0$. The hypothesis of (2) therefore requires the expected density of $\Lambda$-roomy cavities to vanish in the large-$n$ limit for *every* fixed $\Lambda$, which is a strong requirement since $A_{<\Lambda}(X)$ grows with $\Lambda$ (check `P18`).
- *No converse.* Theorem 6 gives sufficient conditions only. We do not prove that $c(\varepsilon) = 0$ (or $c(\varepsilon) = O(\varepsilon^k)$) implies the corresponding roomy-cavity hypothesis, and the underlying inequality of Theorem 5 is one-sided: a slice that vanishes on average over a roomy pocket contributes nothing to $f_0$ (negative control `N16`). So Theorem 6 does not identify the exact remaining gap; a proof of the Task could go through other routes.

---

## 8. An Open Sufficient Condition

Theorems 1–5 give kinematic, geometric, spectral-symmetry, variational-energy, configuration-space and Dirichlet torsional-rigidity statements on the exact model of `PC-90850`. Theorem 6 shows that the following would suffice; it is not known to be necessary.

> **Open sufficient condition (thermodynamic roomy-cavity suppression):** Prove (or refute) that for fixed small $\varepsilon \in (0, \varepsilon_0)$ and every fixed $\Lambda > 0$,
> $$\limsup_{n \to \infty} \sup_{\Psi_n \text{ g.s.}} \mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right] = 0$$
> (or, for the Milestone, that this quantity is $\le B_k \varepsilon^k$ at $\Lambda = \varepsilon^{-(k+1)}$).

Physically, a $\Lambda$-roomy pocket $A_\alpha(X)$ with $\lambda_1(A_\alpha) < \Lambda$ corresponds to a vacancy or multi-particle void large enough to accommodate a low-kinetic-energy disc; compressing the remaining $N-1$ discs to open such voids should cost bulk Dirichlet energy of order $\varepsilon^{-3}$ per void (as discussed heuristically in `PC-90850` and in [4, 6]), whereas a classical hard-disc solid (Neumann ground state $\Psi_c$) retains a small positive density of such voids. A rigorous thermodynamic lower bound on the energy cost of opening a positive density of $\Lambda$-roomy cavities, without assuming crystalline order or a spectral gap, would settle this condition; whether the Task can be solved without it is also open.

---

## References (All Directly Opened and Verified)

1. O. Penrose and L. Onsager, "Bose-Einstein condensation and liquid helium", *Phys. Rev.* **104**, 576–584 (1956), doi:10.1103/PhysRev.104.576.
2. H.-C. Chang and L.-C. Wang, "A simple proof of Thue's theorem on circle packing", arXiv:1009.4322 (2010).
3. B. K. Clark and D. M. Ceperley, "Off-diagonal long-range order in solid 4He", *Phys. Rev. Lett.* **96**, 105302 (2006), arXiv:cond-mat/0512547.
4. N. Prokof'ev and B. Svistunov, "On the supersolid state of matter", *Phys. Rev. Lett.* **94**, 155302 (2005), arXiv:cond-mat/0409472.
5. D. E. Galli and L. Reatto, "Solid 4He and the supersolid phase: from theoretical speculation to the discovery of a new state of matter?", *J. Phys. Soc. Jpn.* **77**, 111010 (2008), arXiv:0811.3598.
6. M. Boninsegni and N. V. Prokof'ev, "Colloquium: Supersolids: What and where are they?", *Rev. Mod. Phys.* **84**, 759–776 (2012), arXiv:1201.2227.
7. G. Biroli, C. Chamon, and F. Zamponi, "Theory of the superglass phase", *Phys. Rev. B* **78**, 224306 (2008), arXiv:0807.2458.
8. M. Rossi and L. Salasnich, "Path-integral ground-state and superfluid hydrodynamics of a bosonic gas of hard spheres", *Phys. Rev. A* **88**, 053617 (2013), arXiv:1309.7326.
9. X. Blanc and M. Lewin, "The crystallization conjecture: a review", *EMS Surv. Math. Sci.* **2**, 255–306 (2015), arXiv:1504.01153.
10. H. Tasaki and H. Watanabe, "Off-diagonal long-range order implies vanishing charge gap", *Phys. Rev. B* **104**, L180501 (2021), arXiv:2105.10692.
