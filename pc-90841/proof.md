# PC-90841: Exact Spectral, No-Go, Dimer-Obstruction, Energy-Bracket, and Conditional Reduction Theorems for Two-Dimensional Spin-1/2 Heisenberg Models with One Spin per Primitive Cell

**Status:** Rigorous Partial Progress (6 Unconditional Theorems + 1 Exact Conditional Reduction Theorem; neither the full Task nor the Milestone is claimed to be solved).

---

## 1. Exact Model Definitions and Conventions

We adopt the exact mathematical setting of Physics Commons problem **PC-90841** (Issue #6413).

1. **Lattice and point-group rotation.** Let $\Lambda = \mathbb{Z}^2$ and let $R \in \mathrm{GL}_2(\mathbb{Z})$ be one of the two primitive lattice rotations:
   - **Square lattice:** $R(x, y) = (-y, x)$ (order $4$, with $R^2 = -I$).
   - **Triangular lattice:** $R(x, y) = (-y, x + y)$ (order $6$, with $R^3 = -I$), corresponding to lattice vectors $x a_1 + y a_2$ with $|a_1| = |a_2|$ at angle $60^\circ$ and squared Euclidean length $d_\triangle^2(x, y) = x^2 + xy + y^2$.

2. **Spin-$1/2$ quasi-local algebra.** At each site $x \in \Lambda$ sits a spin-$1/2$ Hilbert space $\mathcal{H}_x = \mathbb{C}^2$ with spin operators $\mathbf{S}_x = (S_x^1, S_x^2, S_x^3)$ satisfying $[S_x^a, S_x^b] = i \epsilon_{abc} S_x^c$ and $\mathbf{S}_x^2 = \frac{3}{4} I$. For every finite subset $F \subset \Lambda$, $\mathcal{A}_F = \bigotimes_{x \in F} M_2(\mathbb{C})$, the local algebra is $\mathcal{A}_{\mathrm{loc}} = \bigcup_{F \text{ finite}} \mathcal{A}_F$, and the quasi-local UHF $C^*$-algebra is $\mathcal{A} = \overline{\mathcal{A}_{\mathrm{loc}}}^{\|\cdot\|}$. Translation by $x \in \Lambda$ is denoted $\tau_x \in \mathrm{Aut}(\mathcal{A})$, and global spin rotation by $g \in \mathrm{SU}(2)$ is denoted $\alpha_g \in \mathrm{Aut}(\mathcal{A})$.

3. **Admissible isotropic exchange class $\mathcal{J}(\Lambda, R)$.** An *isotropic exchange* is a function $J : \Lambda \setminus \{0\} \to \mathbb{R}$ with:
   - finite support $\mathrm{supp}(J) = \{v \in \Lambda \setminus \{0\} : J(v) \neq 0\}$,
   - rotation invariance $J(Rv) = J(v)$ for all $v \neq 0$ (which implies $J(-v) = J(v)$ since $-I \in \langle R \rangle$),
   - group generation $\langle \mathrm{supp}(J) \rangle = \Lambda$ (so the Cayley graph $(\Lambda, \mathrm{supp}(J))$ is connected).

   The formal Hamiltonian is
   $$H_J = \frac{1}{2} \sum_{x \in \Lambda} \sum_{v \neq 0} J(v)\, \mathbf{S}_x \cdot \mathbf{S}_{x+v}.$$
   Its Fourier symbol is the real-valued even trigonometric polynomial
   $$\hat{J}(k) = \sum_{v \neq 0} J(v) \cos(k \cdot v), \qquad k \in \mathbb{T}^2 = [-\pi, \pi]^2,$$
   which satisfies $\hat{J}(R^{-T} k) = \hat{J}(k)$, $\hat{J}(-k) = \hat{J}(k)$, and $\int_{\mathbb{T}^2} \hat{J}(k) \, \frac{d^2 k}{(2\pi)^2} = 0$.

4. **States, ground states, spin liquids, and Milestone quantum paramagnets.**
   - $\mathcal{S}(\mathcal{A})$ denotes the weak-$*$ compact convex set of states on $\mathcal{A}$; $\mathcal{S}_{\mathrm{TI}}(\mathcal{A})$ is the subset of $\Lambda$-translation-invariant states; $\mathcal{S}_{\mathrm{TI}}^{\mathrm{SU}(2)}(\mathcal{A})$ is the subset of translation- and $\mathrm{SU}(2)$-invariant states.
   - For $\omega \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$, the energy per site is
     $$e_J(\omega) = \frac{1}{2} \sum_{v \neq 0} J(v)\, \omega(\mathbf{S}_0 \cdot \mathbf{S}_v), \qquad e_0(J) := \min_{\omega \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})} e_J(\omega).$$
     By Bratteli-Kishimoto-Robinson [1], $\mathcal{G}_{\mathrm{TI}}(J) := \{\omega \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A}) : e_J(\omega) = e_0(J)\}$ is the set of translation-invariant ground states of $H_J$.
   - A **spin liquid** of $H_J$ (the **Task**) is a state $\omega \in \mathcal{S}(\mathcal{A})$ that is: (1) translation-invariant with $e_J(\omega) = e_0(J)$; (2) $\mathrm{SU}(2)$-invariant; (3) **pure** (an extreme point of $\mathcal{S}(\mathcal{A})$).
   - A **quantum paramagnet** of $H_J$ (the **Milestone**) is a pure, $\mathrm{SU}(2)$-invariant state $\omega \in \mathcal{S}(\mathcal{A})$ invariant under some finite-index subgroup $\Lambda' \subset \Lambda$ whose $\Lambda/\Lambda'$-average $\bar{\omega} = \frac{1}{[\Lambda : \Lambda']} \sum_{[y] \in \Lambda/\Lambda'} \omega \circ \tau_y$ satisfies $e_J(\bar{\omega}) = e_0(J)$.

5. **Singlet projector and swap operator.** For distinct $x, y \in \Lambda$:
   $$P_{\mathrm{sing}}(x, y) := \frac{1}{4} I - \mathbf{S}_x \cdot \mathbf{S}_y, \qquad F_{x, y} := I - 2 P_{\mathrm{sing}}(x, y) = 2 \mathbf{S}_x \cdot \mathbf{S}_y + \frac{1}{2} I.$$
   $P_{\mathrm{sing}}(x, y)$ is the orthogonal projector onto the two-site singlet $|s\rangle_{x,y} = \frac{1}{\sqrt{2}}(|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle)$, and $F_{x,y}$ is the unitary swap operator ($F_{x,y}^2 = I$, $F_{x,y} |\alpha\rangle_x |\beta\rangle_y = |\beta\rangle_x |\alpha\rangle_y$).

---

## 2. Theorem 1: Exact Convex-Spectral Geometry, Luttinger-Tisza Bounds, and Universal Quantum-Fluctuation Energy Lowering

**Theorem 1.** *Let $(\Lambda, R)$ be the square or triangular lattice and let $J \in \mathcal{J}(\Lambda, R)$. Define*
$$e_{\mathrm{LT}}(J) := \frac{3}{8} \min_{k \in \mathbb{T}^2} \hat{J}(k), \qquad e_{\mathrm{cl}}(J) := \frac{1}{8} \min_{k \in \mathbb{T}^2} \hat{J}(k).$$
*Then:*
1. *(Exact Bochner-Luttinger-Tisza Sandwich).* *Every $\omega \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$ determines a unique positive Borel measure $\mu_\omega$ on $\mathbb{T}^2$ of total mass $\mu_\omega(\mathbb{T}^2) = \frac{3}{4}$ such that $\omega(\mathbf{S}_0 \cdot \mathbf{S}_v) = \int_{\mathbb{T}^2} e^{i k \cdot v} \, d\mu_\omega(k)$ for all $v \in \Lambda$, and*
   $$e_{\mathrm{LT}}(J) \;\le\; e_0(J) \;\le\; e_{\mathrm{cl}}(J).$$
2. *(Universal Strict Quantum-Fluctuation Lowering).* *Let $k^* \in \arg\min_{k \in \mathbb{T}^2} \hat{J}(k)$. Whenever $k^* \not\equiv 0 \pmod{2\pi\mathbb{Z}^2}$, there exists $v_0 \in \mathrm{supp}(J)$ with $\theta_0 := k^* \cdot v_0 \not\equiv 0 \pmod{2\pi}$, and for every such $v_0$, setting*
   $$A := e_{\mathrm{cl}}(J) - \frac{1}{8} J(v_0) \cos\theta_0, \qquad B := \frac{1}{8} |J(v_0)| (1 - \cos\theta_0) > 0,$$
   *we have the unconditional strict energy lowering*
   $$e_0(J) \;\le\; e_{\mathrm{cl}}(J) - \delta_{\mathrm{QF}}(J, v_0) \;<\; e_{\mathrm{cl}}(J),$$
   *where*
   $$\delta_{\mathrm{QF}}(J, v_0) := \begin{cases} A + B, & A \ge 0, \\ B - |A|, & A < 0 \text{ and } B > 2|A|, \\ \dfrac{B^2}{4|A|}, & A < 0 \text{ and } B \le 2|A|. \end{cases}$$
   *In particular, $e_0^{\square}(J_1=1, J_2=0) \le -\frac{13}{24}$ and $e_0^{\triangle}(J_1=1, J_2=0) \le -\frac{129}{320}$.*
3. *(Strict Luttinger-Tisza Obstruction to Dimer-Product Certification).* *For every $J \in \mathcal{J}(\Lambda, R)$ and every $v \in \mathrm{supp}(J)$ with $J(v) > 0$, we have $\min_{k \in \mathbb{T}^2} \hat{J}(k) < -J(v)$ strictly. Consequently, for any periodic dimer covering $M$ using bonds in the $R$-orbit $O_v$,*
   $$e_{\mathrm{LT}}(J) \;<\; -\frac{3}{8} J(v) = e_J(\omega_M),$$
   *so the Luttinger-Tisza bound can never certify a dimer-product ground state in $\mathcal{J}(\Lambda, R)$.*

### Proof of Theorem 1

**Part 1.** For any finitely supported function $c : \Lambda \to \mathbb{C}$ and $\omega \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$, set $Q_a = \sum_{x \in \Lambda} c(x) S_x^a$ ($a \in \{1, 2, 3\}$). By positivity of $\omega$ and translation invariance,
$$0 \le \sum_{a=1}^3 \omega(Q_a^* Q_a) = \sum_{x, y \in \Lambda} \overline{c(x)} c(y)\, \omega(\mathbf{S}_0 \cdot \mathbf{S}_{y-x}).$$
Thus $C_\omega(v) := \omega(\mathbf{S}_0 \cdot \mathbf{S}_v)$ is a positive-definite function on the discrete abelian group $\Lambda = \mathbb{Z}^2$ with $C_\omega(0) = \omega(\mathbf{S}_0^2) = \frac{3}{4}$. By Bochner's theorem on $\mathbb{Z}^2$, there exists a unique positive Borel measure $\mu_\omega$ on $\mathbb{T}^2$ with $\mu_\omega(\mathbb{T}^2) = C_\omega(0) = \frac{3}{4}$ and $C_\omega(v) = \int_{\mathbb{T}^2} e^{i k \cdot v}\, d\mu_\omega(k)$. Since $J(-v) = J(v)$,
$$e_J(\omega) = \frac{1}{2} \sum_{v \neq 0} J(v) \int_{\mathbb{T}^2} \cos(k \cdot v)\, d\mu_\omega(k) = \frac{1}{2} \int_{\mathbb{T}^2} \hat{J}(k)\, d\mu_\omega(k) \ge \frac{1}{2} \cdot \frac{3}{4} \min_{k \in \mathbb{T}^2} \hat{J}(k) = e_{\mathrm{LT}}(J).$$
For the upper bound, let $k^* \in \arg\min \hat{J}$ and define the planar-spiral product state $\omega_{k^*} = \bigotimes_{x \in \Lambda} |\mathbf{n}_x\rangle\langle\mathbf{n}_x|$ where $\mathbf{n}_x = (\cos(k^* \cdot x), \sin(k^* \cdot x), 0)$ and $(\mathbf{n}_x \cdot \mathbf{S}_x)|\mathbf{n}_x\rangle = \frac{1}{2}|\mathbf{n}_x\rangle$. For every $x \in \Lambda$ and $v \neq 0$, $\omega_{k^*}(\mathbf{S}_x \cdot \mathbf{S}_{x+v}) = \frac{1}{4} \mathbf{n}_x \cdot \mathbf{n}_{x+v} = \frac{1}{4} \cos(k^* \cdot v)$, which is independent of $x$. Any weak-$*$ cluster point $\bar{\omega}_{k^*}$ of the Cesaro averages $\frac{1}{|F_L|} \sum_{x \in F_L} \omega_{k^*} \circ \tau_x$ lies in $\mathcal{S}_{\mathrm{TI}}(\mathcal{A})$ and satisfies $e_J(\bar{\omega}_{k^*}) = \frac{1}{8} \hat{J}(k^*) = e_{\mathrm{cl}}(J)$, proving $e_0(J) \le e_{\mathrm{cl}}(J)$.

**Part 2.** Suppose $k^* \not\equiv 0 \pmod{2\pi\mathbb{Z}^2}$. Since $\langle \mathrm{supp}(J) \rangle = \Lambda$, there exists $v_0 \in \mathrm{supp}(J)$ with $\theta_0 = k^* \cdot v_0 \not\equiv 0 \pmod{2\pi}$, so $1 - \cos\theta_0 > 0$. Write $v_0 = g u_0$ where $g = \gcd(v_{0,x}, v_{0,y}) \ge 1$ and $u_0 \in \mathbb{Z}^2$ is primitive; extend $u_0$ to a $\mathbb{Z}$-basis $\{u_0, u_1\}$ of $\mathbb{Z}^2$. Writing each $x \in \mathbb{Z}^2$ uniquely as $x = (2qg + r) u_0 + s u_1$ ($q, s \in \mathbb{Z}$, $0 \le r < 2g$) and pairing $(2qg + r)u_0 + s u_1$ with $(2qg + r + g)u_0 + s u_1$ for $0 \le r < g$ partitions $\Lambda$ into a $\Lambda'$-periodic perfect matching $M$ of disjoint bonds $d = \{x, x + v_0\}$, where $\Lambda' = (2g\mathbb{Z})u_0 \oplus \mathbb{Z}u_1$ has finite index $2g$ in $\Lambda$.

At each site $y \in \Lambda$, rotate the local spin axes around the $z$-axis by angle $k^* \cdot y$ so that $\mathbf{n}_y$ is the local $+x$-axis, with $S_y^{x,\mathrm{loc}} |\pm\rangle_y = \pm \frac{1}{2}|\pm\rangle_y$, $S_y^{y,\mathrm{loc}} |\pm\rangle_y = \mp \frac{i}{2}|\mp\rangle_y$, and $S_y^{z,\mathrm{loc}} |\pm\rangle_y = \frac{1}{2}|\mp\rangle_y$. For $\varepsilon \in [0, \pi/4]$ and $\sigma = \mathrm{sgn}(J(v_0)) \in \{\pm 1\}$, define on each dimer $d = \{x, x+v_0\} \in M$ the entangled state
$$|\phi_\varepsilon\rangle_d := \cos\varepsilon\, |{+}{+}\rangle_d - \sigma \sin\varepsilon\, |{-}{-}\rangle_d,$$
and set $\omega_\varepsilon := \bigotimes_{d \in M} |\phi_\varepsilon\rangle\langle\phi_\varepsilon|_d$. Direct algebraic evaluation (independently certified in `P03`) gives:
- For every site $y \in d$: $\omega_\varepsilon(S_y^{x,\mathrm{loc}}) = \frac{1}{2}(\cos^2\varepsilon - \sin^2\varepsilon) = \frac{1}{2}\cos(2\varepsilon)$ and $\omega_\varepsilon(S_y^{y,\mathrm{loc}}) = \omega_\varepsilon(S_y^{z,\mathrm{loc}}) = 0$. Hence for any $y, y'$ in *distinct* dimers $d \neq d'$:
  $$\omega_\varepsilon(\mathbf{S}_y \cdot \mathbf{S}_{y'}) = \frac{1}{4}\cos^2(2\varepsilon) \cos(k^* \cdot (y' - y)).$$
- For an *intra-dimer* pair $d = \{x, x+v_0\}$:
  $$\omega_\varepsilon(\mathbf{S}_x \cdot \mathbf{S}_{x+v_0}) = \frac{1}{4}\cos\theta_0 - \sigma \sin(2\varepsilon)\, \frac{1 - \cos\theta_0}{4},$$
  because $\langle {-}{-} | S_x^{y,\mathrm{loc}} S_{x+v_0}^{y,\mathrm{loc}} | {+}{+} \rangle = (-\frac{i}{2})^2 = -\frac{1}{4}$, $\langle {-}{-} | S_x^{z,\mathrm{loc}} S_{x+v_0}^{z,\mathrm{loc}} | {+}{+} \rangle = (+\frac{1}{2})^2 = +\frac{1}{4}$, and the $\sin\theta_0$ cross terms vanish identically.

Let $\bar{\omega}_\varepsilon \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$ be the $\Lambda/\Lambda'$-average of $\omega_\varepsilon$. For $v \notin \{\pm v_0\}$, every directed bond $(x, x+v)$ is inter-dimer; for $v \in \{\pm v_0\}$, exactly half of all directed bonds $(x, x \pm v_0)$ are intra-dimer and half are inter-dimer. Putting $t := \sin(2\varepsilon) \in [0, 1]$ (so $\cos^2(2\varepsilon) = 1 - t^2$), we obtain the exact identity
$$e_J(\bar{\omega}_\varepsilon) = (1 - t^2) e_{\mathrm{cl}}(J) + \frac{1}{2} J(v_0)\left[\frac{1}{4} t^2 \cos\theta_0 - \sigma t\, \frac{1 - \cos\theta_0}{4}\right] = e_{\mathrm{cl}}(J) - A t^2 - B t.$$
Minimizing $-A t^2 - B t$ over $t \in [0, 1]$ yields $\delta_{\mathrm{QF}}(J, v_0) > 0$ in all three cases. Substituting $(e_{\mathrm{cl}}, J(v_0), \cos\theta_0) = (-\frac{1}{2}, 1, -1)$ for the square nearest-neighbor antiferromagnet gives $A = -\frac{3}{8}$, $B = \frac{1}{4}$, $t_* = \frac{1}{3}$, $\delta_{\mathrm{QF}} = \frac{1}{24}$, hence $e_0^{\square}(0) \le -\frac{13}{24}$; substituting $(-\frac{3}{8}, 1, -\frac{1}{2})$ for the triangular nearest-neighbor antiferromagnet gives $A = -\frac{5}{16}$, $B = \frac{3}{16}$, $t_* = \frac{3}{10}$, $\delta_{\mathrm{QF}} = \frac{9}{320}$, hence $e_0^{\triangle}(0) \le -\frac{129}{320}$.

**Part 3.** Let $M := -\min_{k \in \mathbb{T}^2} \hat{J}(k) > 0$ (strictly positive since $\int \hat{J} = 0$ and $\hat{J} \not\equiv 0$). Then $f(k) := \hat{J}(k) + M \ge 0$ is a continuous nonnegative trigonometric polynomial on $\mathbb{T}^2$ with $\int_{\mathbb{T}^2} f(k) \frac{d^2k}{(2\pi)^2} = M$. For any $v \in \mathrm{supp}(J)$ with $J(v) > 0$,
$$J(v) = \int_{\mathbb{T}^2} f(k) \cos(k \cdot v) \, \frac{d^2k}{(2\pi)^2} \le \int_{\mathbb{T}^2} f(k) \, \frac{d^2k}{(2\pi)^2} = M.$$
Equality would require $f(k)(1 - \cos(k \cdot v)) = 0$ everywhere on $\mathbb{T}^2$, so $f$ would vanish off the measure-zero set $\{k : k \cdot v \in 2\pi\mathbb{Z}\}$; by continuity of $f$, this forces $f \equiv 0$, contradicting $M > 0$. Hence $J(v) < M = -\min_k \hat{J}(k)$, so $e_{\mathrm{LT}}(J) = -\frac{3}{8} M < -\frac{3}{8} J(v) = e_J(\omega_M)$. $\square$

---

## 3. Theorem 2: Exact Ferromagnetic Saturation Cone and Unconditional No-Go for Both the Task and Milestone

**Lemma 2.1 (UHF Factor/Pure-State Clustering).** *Every factor state (in particular, every pure state) $\omega$ on the quasi-local UHF algebra $\mathcal{A} = \bigotimes_{x \in \Lambda} M_2(\mathbb{C})$ satisfies uniform quasi-local tail clustering: for every $A \in \mathcal{A}_{\mathrm{loc}}$,*
$$\lim_{F \uparrow \Lambda} \sup_{B \in \mathcal{A}_{\Lambda \setminus F},\, \|B\| \le 1} \bigl|\omega(AB) - \omega(A)\omega(B)\bigr| = 0.$$
*In particular, for every $A, B \in \mathcal{A}_{\mathrm{loc}}$, $\lim_{|x| \to \infty} \bigl(\omega(A \tau_x(B)) - \omega(A)\omega(\tau_x(B))\bigr) = 0$.*

*Proof.* Let $(\mathcal{H}_\omega, \pi_\omega, \Omega_\omega)$ be the GNS representation of $\omega$. Since $\omega$ is a factor state, $\pi_\omega(\mathcal{A})'' \cap \pi_\omega(\mathcal{A})' = \mathbb{C} I$. Suppose for contradiction that for some $A \in \mathcal{A}_{\mathrm{loc}}$ and $\varepsilon > 0$, there exist finite sets $F_n \uparrow \Lambda$ and operators $B_n \in \mathcal{A}_{\Lambda \setminus F_n}$ with $\|B_n\| \le 1$ and $|\omega(A B_n) - \omega(A)\omega(B_n)| \ge \varepsilon$. By weak-operator compactness of the unit ball of $\mathcal{B}(\mathcal{H}_\omega)$, pass to a subnet $\pi_\omega(B_\alpha) \to T \in \pi_\omega(\mathcal{A})''$ in the weak operator topology. For every $C \in \mathcal{A}_{\mathrm{loc}}$, eventually $\mathrm{supp}(C) \subset F_\alpha$, so $[\pi_\omega(C), \pi_\omega(B_\alpha)] = 0$; taking the WOT limit gives $[\pi_\omega(C), T] = 0$ for all $C \in \mathcal{A}_{\mathrm{loc}}$, hence $T \in \pi_\omega(\mathcal{A})'' \cap \pi_\omega(\mathcal{A})' = \mathbb{C} I$. Thus $T = \lambda I$ with $\lambda = \langle \Omega_\omega, T \Omega_\omega \rangle = \lim_\alpha \omega(B_\alpha)$, yielding $\lim_\alpha \omega(A B_\alpha) = \omega(A) \lim_\alpha \omega(B_\alpha)$, contradicting $|\omega(A B_\alpha) - \omega(A)\omega(B_\alpha)| \ge \varepsilon$. $\square$

**Theorem 2 (Exact Ferromagnetic Saturation Cone and No-Go).** *Let $J \in \mathcal{J}(\Lambda, R)$ and $e_{\mathrm{FM}}(J) := \frac{1}{8} \hat{J}(0) = \frac{1}{8} \sum_{v \neq 0} J(v)$. Suppose there exist finitely many finite clusters $\{K_\alpha\}_{\alpha=1}^m$ in $\Lambda$ and positive-semidefinite $\mathrm{SU}(2)$-invariant operators $h_\alpha \in \mathcal{A}_{K_\alpha}$ such that:*
1. *$H_J - N e_{\mathrm{FM}}(J) = \sum_{x \in \Lambda} \sum_{\alpha=1}^m \tau_x(h_\alpha)$ as an exact identity of finite-range bond sums;*
2. *$\ker(h_\alpha) = \mathrm{Sym}^{|K_\alpha|}(\mathbb{C}^2)$ (the maximal-spin subspace $S_{\mathrm{tot}} = |K_\alpha|/2$) for each $\alpha$;*
3. *the edge set $E := \{u - v : u, v \in K_\alpha,\, u \neq v,\, 1 \le \alpha \le m\}$ generates $\Lambda$ as a group.*

*Then:*
- *(a) $e_0(J) = e_{\mathrm{FM}}(J) = \frac{1}{8} \hat{J}(0)$.*
- *(b) For every finite-index subgroup $\Lambda' \subset \Lambda$ and every $\Lambda'$-periodic state $\omega$ whose $\Lambda/\Lambda'$-average $\bar{\omega}$ satisfies $e_J(\bar{\omega}) = e_0(J)$, we have $\omega(\mathbf{S}_x \cdot \mathbf{S}_y) = \frac{1}{4}$ for ALL $x \neq y$ in $\Lambda$.*
- *(c) $H_J$ admits **neither a spin liquid (Task) nor a quantum paramagnet (Milestone)**.*

*In particular, conclusions (a)-(c) hold unconditionally for:*
- **(i) All purely ferromagnetic exchanges** $J(v) \le 0$ for all $v \neq 0$ (arbitrary finite range, both square and triangular lattices);
- **(ii) Frustrated square $J_1$-$J_2$ exchanges** with $J_1 < 0$ and $J_2 < \frac{1}{4}|J_1|$ (via the $2 \times 2$ plaquette);
- **(iii) Frustrated triangular $J_1$-$J_2$ exchanges** with $J_1 < 0$ and $J_2 < \frac{1}{4}|J_1|$ (via the 4-site rhombus).

*Moreover, the exact one-magnon spin-wave instability boundaries for $J_1 < 0, J_2 > 0$ are $J_2/|J_1| = \frac{1}{2}$ (square) and $J_2/|J_1| = \frac{1}{3}$ (triangular).*

### Proof of Theorem 2

**General Criterion (a)-(c).** By hypothesis (1), for any $\eta \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$, $e_J(\eta) - e_{\mathrm{FM}}(J) = \sum_\alpha \eta(h_\alpha) \ge 0$ since $h_\alpha \ge 0$. The polarized product state $\omega_\uparrow = \bigotimes_{x \in \Lambda} |{\uparrow}\rangle\langle{\uparrow}|_x$ has $e_J(\omega_\uparrow) = e_{\mathrm{FM}}(J)$, proving (a).

Now let $\omega$ be any $\Lambda'$-periodic state with $e_J(\bar{\omega}) = e_0(J) = e_{\mathrm{FM}}(J)$. Then
$$0 = e_J(\bar{\omega}) - e_{\mathrm{FM}}(J) = \frac{1}{[\Lambda : \Lambda']} \sum_{[y] \in \Lambda/\Lambda'} \sum_{\alpha=1}^m \omega(\tau_y(h_\alpha)).$$
Since each $\tau_y(h_\alpha) \ge 0$ and $\omega$ is positive, $\omega(\tau_y(h_\alpha)) = 0$ for all $y \in \Lambda$ and all $\alpha$. On the finite-dimensional space $\mathcal{H}_{K_\alpha}$, hypothesis (2) implies that $h_\alpha$ has a strictly positive smallest nonzero eigenvalue $c_\alpha > 0$ on $(\mathrm{Sym}^{|K_\alpha|}(\mathbb{C}^2))^\perp$, while for every $u, v \in K_\alpha$ the singlet projector $P_{\mathrm{sing}}(u, v)$ vanishes on $\mathrm{Sym}^{|K_\alpha|}(\mathbb{C}^2)$ and satisfies $P_{\mathrm{sing}}(u, v) \le I$. Therefore
$$0 \le P_{\mathrm{sing}}(u, v) \le \frac{1}{c_\alpha} h_\alpha \qquad (\forall u, v \in K_\alpha).$$
Translating by $y$ gives $\omega(P_{\mathrm{sing}}(y+u, y+v)) = 0$, so in the GNS representation $(\mathcal{H}_\omega, \pi_\omega, \Omega_\omega)$ we have $\pi_\omega(P_{\mathrm{sing}}(y+u, y+v)) \Omega_\omega = 0$, hence $\pi_\omega(F_{y+u, y+v}) \Omega_\omega = \Omega_\omega$ for every edge $(x_1, x_2)$ with $x_2 - x_1 \in E$.

By hypothesis (3), the Cayley graph $(\Lambda, E)$ is connected. For any $x, y \in \Lambda$, choose a path $x = x_0, x_1, \dots, x_r = y$ with $x_j - x_{j-1} \in E$. By induction on $r$, using the swap-group identity $F_{x_0, x_r} = F_{x_0, x_{r-1}} F_{x_{r-1}, x_r} F_{x_0, x_{r-1}}$ (certified in `P06`), we obtain $\pi_\omega(F_{x, y}) \Omega_\omega = \Omega_\omega$, hence $\omega(P_{\mathrm{sing}}(x, y)) = 0$ and $\omega(\mathbf{S}_x \cdot \mathbf{S}_y) = \frac{1}{4}$ for all $x \neq y \in \Lambda$, proving (b).

Finally, suppose for contradiction that $\omega$ is a Milestone quantum paramagnet (pure, $\mathrm{SU}(2)$-invariant, $\Lambda'$-periodic, with $e_J(\bar{\omega}) = e_0(J)$). By $\mathrm{SU}(2)$-invariance, $\omega(\mathbf{S}_x) = 0$ for all $x \in \Lambda$. Since $\Lambda'$ has finite index in $\Lambda$, $\Lambda'$ is infinite; picking $x_n \in \Lambda'$ with $|x_n| \to \infty$, Lemma 2.1 gives $\lim_{n \to \infty} \omega(\mathbf{S}_0 \cdot \mathbf{S}_{x_n}) = \omega(\mathbf{S}_0) \cdot \omega(\mathbf{S}_0) = 0$, contradicting (b). Since every spin liquid is a Milestone quantum paramagnet with $\Lambda' = \Lambda$, (c) follows.

**Explicit Regions (i)-(iii).**
- **(i) Purely ferromagnetic $J \le 0$:** $H_J - N e_{\mathrm{FM}}(J) = \frac{1}{2} \sum_x \sum_{v \in \mathrm{supp}(J)} (-J(v)) P_{\mathrm{sing}}(x, x+v)$, with $h_v = \frac{1}{2}(-J(v)) P_{\mathrm{sing}}(0, v) \ge 0$ and $\ker(h_v) = \mathrm{Sym}^2(\mathbb{C}^2)$.
- **(ii) Frustrated square $J_1$-$J_2$ ($J_1 = -1$, $J_2 = r \in [0, \frac{1}{4})$):** On the $2 \times 2$ plaquette $K_\square = \{0, 1, 2, 3\}$, $H_J - N e_{\mathrm{FM}}(J) = \sum_{x \in \Lambda} \tau_x(h_\square(r))$ with
  $$h_\square(r) = \frac{1}{2}(P_{01} + P_{12} + P_{23} + P_{30}) - r(P_{02} + P_{13}).$$
  Writing $P_{\mathrm{nn}} + P_{\mathrm{nnn}} = 3 - \frac{1}{2} \mathbf{S}_{\mathrm{tot}}^2$ and $P_{\mathrm{nnn}} = 2 - \frac{1}{2}(\mathbf{S}_{02}^2 + \mathbf{S}_{13}^2)$, the commuting Casimirs $(\mathbf{S}_{\mathrm{tot}}^2, \mathbf{S}_{02}^2, \mathbf{S}_{13}^2)$ give the exact spectrum: $0$ on $(2,1,1)$; $1$ on $(1,1,1)$; $\frac{1}{2} - r$ on $(1,1,0)$ and $(1,0,1)$; $\frac{3}{2}$ on $(0,1,1)$; and $\frac{1}{2} - 2r$ on $(0,0,0)$. All non-quintet eigenvalues are strictly positive for $r < \frac{1}{4}$ (`P04`, `N01`, `N03`).
- **(iii) Frustrated triangular $J_1$-$J_2$ ($J_1 = -1$, $J_2 = r \in [0, \frac{1}{4})$):** Summing over the 3 orientations of 4-site rhombi $K_{\diamond, \alpha}$ gives $H_J - N e_{\mathrm{FM}}(J) = \sum_x \sum_{\alpha=1}^3 \tau_x(h_{\diamond, \alpha}(r))$ with
  $$h_\diamond(r) = \frac{1}{4}(P_{01} + P_{12} + P_{23} + P_{30}) - r P_{13}.$$
  The commuting Casimirs $(\mathbf{S}_{\mathrm{tot}}^2, \mathbf{S}_{02}^2, \mathbf{S}_{13}^2)$ give exact eigenvalues: $0$ on $(2,1,1)$; $\frac{1}{2}$ on $(1,1,1)$; $\frac{1}{4}$ on $(1,0,1)$; $\frac{3}{4}$ on $(0,1,1)$; and $\frac{1}{4} - r$ on $(1,1,0)$ and $(0,0,0)$. All non-quintet eigenvalues are strictly positive for $r < \frac{1}{4}$ (`P05`, `N02`).

**One-magnon boundaries.** On the square lattice, $\hat{J}(k) - \hat{J}(0) = (1 - 2r)(k_x^2 + k_y^2) + O(|k|^4)$ becomes negative for $r > \frac{1}{2}$. On the triangular lattice, $\sum_{v \in O_{\mathrm{NNN}}} (k \cdot v)^2 = 3 \sum_{v \in O_{\mathrm{NN}}} (k \cdot v)^2$ identically (`P07`), so the small-$k$ stiffness is proportional to $1 - 3r$, becoming negative for $r > \frac{1}{3}$. $\square$

---

## 4. Theorem 3: Exact Generalized Dimer-Projector Obstruction and Complete Algebraic Classification of Periodic Dimer-Product Eigenstates

**Theorem 3.** *Let $(\Lambda, R)$ be the square or triangular lattice.*
1. *(Exact Dimer-Projector Obstruction).* *Let $K \subset \Lambda$ be a finite cluster with $|K| \ge 3$ and let $M$ be a periodic perfect dimer covering of $\Lambda$. If every translate $x + K$ contains at least $\lfloor |K|/2 \rfloor$ dimers of $M$, then $|K|$ is odd, every dimer of $M$ is parallel to a single nonzero vector $a \in \Lambda$, and $K$ is an arithmetic progression $\{x_0 + j a : 0 \le j < |K|\}$ of step $a$. In particular, no $R$-invariant cluster $K$ ($|K| \ge 2$) on either lattice admits such a dimer covering.*
2. *(Exact Dimer-Product Eigenstate Criterion).* *For any periodic perfect matching $M$ of $\Lambda$, let $\omega_M = \bigotimes_{d \in M} |s\rangle\langle s|_d$ be the dimer-product state. Then $\omega_M$ is an exact eigenstate of $H_J$ (i.e., $\omega_M([H_J, A]) = 0$ for all $A \in \mathcal{A}_{\mathrm{loc}}$) if and only if for every pair of distinct dimers $d = \{u, v\}, d' = \{u', v'\} \in M$,*
   $$\Delta_J(d, d') := J(u' - u) - J(v' - u) - J(u' - v) + J(v' - v) = 0.$$
3. *(Columnar-Dimer Fourier Identity and Unique Range-$\le 3$ Witness).* *On the square lattice, let $M_{\mathrm{col}} = \{\{(2k, y), (2k+1, y)\} : k, y \in \mathbb{Z}\}$ be the columnar dimer covering. For every $J \in \mathcal{J}(\Lambda, R)$ admitting $\omega_{\mathrm{col}}$ as an exact eigenstate:*
   - *$\hat{J}(\pi, k_y) = \hat{J}(k_x, \pi) = -J(1, 0)$ identically for all $k_x, k_y \in \mathbb{T}$;*
   - *Among all $R$-invariant exchanges with $\ell_\infty$-range $\le 3$, the subspace of models admitting $\omega_{\mathrm{col}}$ as an exact eigenstate is **1-dimensional**, uniquely spanned by the 5-shell separable Majumdar-Ghosh product*
     $$J_{\mathrm{col}}(v_x, v_y) = \frac{1}{4} c(v_x) c(v_y) \quad ((v_x, v_y) \neq (0,0)), \qquad c(0) = 2,\; c(\pm 1) = 2,\; c(\pm 2) = 1,\; c(n) = 0 \; (|n| \ge 3),$$
     *i.e., $J(1,0) = 1$, $J(1,1) = 1$, $J(2,0) = \frac{1}{2}$, $J(2,1) = \frac{1}{2}$, $J(2,2) = \frac{1}{4}$;*
   - *Unconditionally, $\omega_{\mathrm{col}}$ is **strictly NOT a ground state** of $H_{J_{\mathrm{col}}}$:*
     $$e_0(J_{\mathrm{col}}) \;\le\; -\frac{129}{320} \;<\; -\frac{3}{8} = e_{\mathrm{cl}}(J_{\mathrm{col}}) = e_{J_{\mathrm{col}}}(\omega_{\mathrm{col}}).$$

### Proof of Theorem 3

**Part 1.** Let $\Lambda' \subset \Lambda$ be a finite-index periodicity lattice of $M$, with $N' = [\Lambda : \Lambda']$ even. There are $N'/2$ dimers per fundamental domain of $\Lambda'$, and each dimer $d = \{y, y+v\}$ lies in $r_K(v) := \#\{x \in K : x + v \in K\}$ translates $z + K$ modulo $\Lambda'$. Double-counting pairs $(d, z \bmod \Lambda')$ with $d \subset z + K$ gives $N' \lfloor |K|/2 \rfloor \le \sum_{d \in M/\Lambda'} r_K(v_d)$, so the average of $r_K(v_d)$ is at least $2 \lfloor |K|/2 \rfloor$. Decomposing $K$ into maximal $v$-chains (arithmetic progressions of step $v$) shows $r_K(v) = |K| - (\text{number of } v\text{-chains}) \le |K| - 1$, with equality iff $K$ is a single arithmetic progression of step $v$. Since $2 \lfloor |K|/2 \rfloor \le |K| - 1$ forces $|K|$ odd and $r_K(v_d) = |K| - 1$ for every $d$, $K$ is an arithmetic progression of step $a$ and every dimer is parallel to $a$. No $R$-invariant finite cluster $K$ ($|K| \ge 2$) is a 1D arithmetic progression (`P08`, `N09`).

**Part 2.** Writing $\mathbf{S}_u = \frac{1}{2}(\mathbf{S}_d^+ + \mathbf{S}_d^-)$ and $\mathbf{S}_v = \frac{1}{2}(\mathbf{S}_d^+ - \mathbf{S}_d^-)$ with $\mathbf{S}_d^\pm = \mathbf{S}_u \pm \mathbf{S}_v$, since $\mathbf{S}_d^+ |s\rangle_d = 0$ and $\mathbf{S}_{d'}^+ |s\rangle_{d'} = 0$, we have
$$H_{d, d'} |s\rangle_d |s\rangle_{d'} = \frac{1}{4} \Delta_J(d, d')\, (\mathbf{S}_d^- \cdot \mathbf{S}_{d'}^-) |s\rangle_d |s\rangle_{d'},$$
with $\|H_{d,d'} |s\rangle_d |s\rangle_{d'}\|^2 = \frac{3}{16} \Delta_J(d, d')^2$ (`P09`). Distinct pairs $\{d, d'\}$ generate mutually orthogonal triplet-triplet excitations above $\omega_M$, so $\omega_M$ is an exact eigenstate iff $\Delta_J(d, d') = 0$ for all $d \neq d'$.

**Part 3.** For $M_{\mathrm{col}}$, $\Delta_J = 0$ is $2 J(2m, \Delta y) - J(2m-1, \Delta y) - J(2m+1, \Delta y) = 0$ for all $(m, \Delta y) \neq (0, 0)$. Summing over $m \in \mathbb{Z}$ for $\Delta y \neq 0$ gives $\sum_n (-1)^n J(n, \Delta y) = 0$, and summing over $m \neq 0$ for $\Delta y = 0$ gives $\sum_{n \neq 0} (-1)^n J(n, 0) = -J(1, 0)$; hence $\hat{J}(\pi, k_y) = \hat{J}(k_x, \pi) = -J(1, 0)$. Exact rational Gaussian elimination over $\mathbb{Q}$ (`P10`) proves the nullspace for $R_{\max} \in \{2, 3\}$ is 1-dimensional and spanned by $J_{\mathrm{col}}$. For $J_{\mathrm{col}}$, $\hat{c}(k) = 4\cos k(\cos k + 1)$ gives $\hat{c}(0) = 8$, $\hat{c}(2\pi/3) = -1$, so $\hat{J}_{\mathrm{col}}(0, 2\pi/3) = -3$ and $e_{\mathrm{cl}}(J_{\mathrm{col}}) = -\frac{3}{8} = e_{J_{\mathrm{col}}}(\omega_{\mathrm{col}})$. Applying Theorem 1(2) at $k^* = (0, 2\pi/3)$ along $v_0 = (0, 1)$ yields $e_0(J_{\mathrm{col}}) \le -\frac{129}{320} < -\frac{3}{8}$ (`P10`, `N08`). $\square$

---

## 5. Theorem 4: Certified Exact Rational Energy Brackets for the Frustrated Triangular and Square $J_1$-$J_2$ Benchmarks

**Theorem 4.** *Normalize $J_1 = 1$ and write $r = J_2 / J_1 \ge 0$.*

**(a) Triangular-lattice $J_1$-$J_2$ model (including the Beyond(b) benchmark $r = \frac{1}{8}$):**
1. *For any $a \in \mathbb{R}$, the 7-site star Hamiltonian $H_{\mathrm{star}}(a, \frac{1}{2}-a, \frac{r}{2}) = a \sum_{i=1}^6 \mathbf{S}_0 \cdot \mathbf{S}_i + (\frac{1}{2} - a) \sum_{i=1}^6 \mathbf{S}_i \cdot \mathbf{S}_{i+1} + \frac{r}{2} \sum_{i=1}^6 \mathbf{S}_i \cdot \mathbf{S}_{i+2}$ satisfies $H_{J_1, J_2}^{\triangle} = \sum_{x \in \Lambda} \tau_x(H_{\mathrm{star}})$, hence $e_0^{\triangle}(r) \ge \lambda_{\min}(H_{\mathrm{star}}(a, \frac{1}{2}-a, \frac{r}{2}))$.*
2. *At the Beyond(b) benchmark $r = \frac{1}{8}$ and $a = \frac{3}{8}$, the rim interaction is identically $\frac{1}{16}$ times the 6-site Majumdar-Ghosh ring:*
   $$\frac{1}{8} H_{\mathrm{rim}} + \frac{1}{16} H_{\mathrm{ch}} = \frac{1}{32} \sum_{i=1}^6 (\mathbf{S}_i + \mathbf{S}_{i+1} + \mathbf{S}_{i+2})^2 - \frac{27}{64} I,$$
   *giving the exact closed-form lower bound $e_0^{\triangle}(\frac{1}{8}) \ge -\frac{19}{32} = -0.59375$; optimizing to $a = \frac{39}{100}$ via exact rational LDL$^T$ sharpens this to $e_0^{\triangle}(\frac{1}{8}) \ge -\frac{117}{200} = -0.585$.*
3. *Tiling $\Lambda$ by disjoint 4-site rhombi in the exact $\mathrm{SU}(2)$-singlet $(S_{\mathrm{tot}} = 0, S_{03} = S_{12} = 1)$ gives the exact $\mathrm{SU}(2)$-invariant upper bound $e_0^{\triangle}(r) \le -\frac{7}{16} + \frac{r}{16}$ for all $r \ge 0$. In particular, we obtain the certified exact rational brackets:*
   $$-\frac{117}{200} \le e_0^{\triangle}\!\left(\frac{1}{8}\right) \le -\frac{55}{128}, \qquad -\frac{16}{25} \le e_0^{\triangle}(0) \le -\frac{7}{16}, \qquad -\frac{5}{8} \le e_0^{\triangle}\!\left(\frac{1}{4}\right) \le -\frac{27}{64}, \qquad -\frac{3}{4} \le e_0^{\triangle}\!\left(\frac{1}{2}\right) \le -\frac{13}{32}.$$

**(b) Square-lattice $J_1$-$J_2$ model (including the maximally frustrated point $r = \frac{1}{2}$):**
1. *Decomposing $H_{J_1, J_2}^{\square} = \sum_{x \in \Lambda} \tau_x(H_{\mathrm{cross}}(r))$ into 5-site crosses $H_{\mathrm{cross}}(r) = \frac{1}{2} \mathbf{S}_0 \cdot \mathbf{S}_{\mathrm{rim}} + \frac{r}{2} \sum_{i=1}^4 \mathbf{S}_i \cdot \mathbf{S}_{i+1}$ yields the exact closed-form Casimir lower bound for all $r \ge 0$:*
   $$e_0^{\square}(r) \;\ge\; \min\!\left(-\frac{3}{4} + \frac{r}{2},\; -\frac{1}{2} - \frac{r}{2},\; -r\right) = \begin{cases} -\frac{3}{4} + \frac{r}{2}, & 0 \le r \le \frac{1}{4}, \\ -\frac{1}{2} - \frac{r}{2}, & \frac{1}{4} \le r \le 1, \\ -r, & r \ge 1. \end{cases}$$
2. *Tiling $\Lambda$ by disjoint $2 \times 2$ plaquettes in the exact $\mathrm{SU}(2)$-singlet $(S_{\mathrm{tot}} = 0, S_{02} = S_{13} = 1)$ gives $e_0^{\square}(r) \le -\frac{1}{2} + \frac{r}{8}$ for all $r \ge 0$. In particular, at $r = \frac{1}{2}$, $-\frac{3}{4} \le e_0^{\square}(\frac{1}{2}) \le -\frac{7}{16}$, and at $r = 0$, $-\frac{3}{4} \le e_0^{\square}(0) \le -\frac{13}{24}$ (combining with Theorem 1).*

### Proof of Theorem 4

**Part (a).** Under translations of the 7-site star, each NN bond appears twice as a radial edge and twice as a rim edge, and each NNN bond appears twice as a chord $(i, i+2)$; thus $2a + 2(\frac{1}{2}-a) = 1$ and $2(\frac{r}{2}) = r$, giving $H_{J_1, J_2}^{\triangle} = \sum_x \tau_x(H_{\mathrm{star}})$. Since $H_{\mathrm{star}}$ is $\mathrm{SU}(2)$-invariant on $7$ spins-$1/2$, every irreducible $\mathrm{SU}(2)$ representation in $(\mathbb{C}^2)^{\otimes 7}$ has half-odd-integer spin $S \in \{\frac{1}{2}, \frac{3}{2}, \frac{5}{2}, \frac{7}{2}\}$ and contains a nonzero weight vector with $S^z_{\mathrm{tot}} = +\frac{1}{2}$. By Schur's lemma, $H_{\mathrm{star}} - e_{\mathrm{lb}} I_{128} \ge 0$ iff its restriction to the 35-dimensional $S^z_{\mathrm{tot}} = +\frac{1}{2}$ sector is PSD. Exact rational pivoted LDL$^T$ factorization (`P11`, `P12`, `N04`-`N06`) certifies all four lower bounds. For the upper bound, disjoint 4-site rhombi $\{(0,0), (1,0), (0,1), (1,1)\}$ tile $\Lambda$ via $2\mathbb{Z} \times 2\mathbb{Z}$; in a product of $\mathrm{SU}(2)$-singlets on disjoint clusters, inter-cluster correlations vanish ($\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle = 0$), and $H_\diamond = \frac{1}{2}(\mathbf{S}_{\mathrm{tot}}^2 - 3) + (r - 1) \mathbf{S}_0 \cdot \mathbf{S}_3$ evaluates on $(S_{\mathrm{tot}} = 0, S_{03} = S_{12} = 1)$ to $-\frac{7}{4} + \frac{r}{4}$, giving $-\frac{7}{16} + \frac{r}{16}$ per site (`P13`, `N12`).

**Part (b).** Under translations of the 5-site cross, each NN bond appears twice radially and each NNN bond twice on the rim, so $H_{J_1, J_2}^{\square} = \sum_x \tau_x(H_{\mathrm{cross}}(r))$. The commuting Casimirs $(\mathbf{S}_{\mathrm{tot}}^2, \mathbf{S}_{\mathrm{rim}}^2, \mathbf{S}_{13}^2, \mathbf{S}_{24}^2)$ give exact sector minima $-r$ for $(0,1,1)$, $0$ for $(0,0,0)$, $-\frac{1}{2} - \frac{r}{2}$ for $(1,1,1)$, $-\frac{1}{2}$ for $(1,1,0)$ and $(1,0,1)$, and $-\frac{3}{4} + \frac{r}{2}$ for $(2,1,1)$ (`P14`, `N07`). The $2 \times 2$ plaquette singlet $(S_{\mathrm{tot}} = 0, S_{02} = S_{13} = 1)$ has exact energy $-2 + \frac{r}{2}$, giving $-\frac{1}{2} + \frac{r}{8}$ per site (`P14`). $\square$

---

## 6. Theorem 5: Exact Structure-Factor Vanishing, Weak-$*$ Torus Limits, and the Singleton-Extremality vs. Purity Obstruction

**Theorem 5.** *Let $J \in \mathcal{J}(\Lambda, R)$.*
1. *(Zero Atomic Mass / Absence of Bragg Peaks).* *If $\omega$ is a spin liquid of $H_J$, then for every local observable $A \in \mathcal{A}_{\mathrm{loc}}$ (including $A = S_0^a$, bond operators $\mathbf{S}_0 \cdot \mathbf{S}_v$, and chiralities $\mathbf{S}_0 \cdot (\mathbf{S}_u \times \mathbf{S}_v)$), the connected Bochner measure $\mu_{\omega, A}^{\mathrm{conn}}$ of $v \mapsto \omega((A - \omega(A))^* \tau_v(A - \omega(A)))$ has **zero atomic part** on $\mathbb{T}^2$: for every $k \in \mathbb{T}^2$,*
   $$\mu_{\omega, A}^{\mathrm{conn}}(\{k\}) = \lim_{L \to \infty} \frac{1}{L^4} \omega\!\left(\left|\sum_{x \in [0, L)^2} e^{-i k \cdot x} \bigl(\tau_x(A) - \omega(A)\bigr)\right|^2\right) = 0.$$
   *In particular, the spin structure factor satisfies $\mu_\omega(\{k\}) = 0$ for all $k \in \mathbb{T}^2$.*
2. *(Unconditional Finite-Torus Weak-$*$ Existence of Symmetric Ground States).* *Let $T_n = \Lambda / \Lambda_n$ be any sequence of finite tori with even $|T_n|$ and $\mathrm{inrad}(\Lambda_n) \to \infty$, and let $\rho_n$ be any $\mathrm{SU}(2)$- and translation-invariant finite-volume ground state of $H_{J, T_n}$. Every weak-$*$ cluster point $\omega$ of $\{\rho_n\}$ belongs to $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ (satisfies Conditions 1 and 2 of a spin liquid).*
3. *(Exact Purity Criterion and Singleton-Extremality Obstruction).* *A state $\omega \in \mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ is a spin liquid (Condition 3: pure on $\mathcal{A}$) **if and only if** its GNS representation $\pi_\omega$ is irreducible ($\pi_\omega(\mathcal{A})' = \mathbb{C} I$), which strictly implies the factor / tail-clustering property $\pi_\omega(\mathcal{A})'' \cap \pi_\omega(\mathcal{A})' = \mathbb{C} I$. By contrast, extremality of $\omega$ within $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ is **necessary but NOT sufficient**: for every $J$ in the ferromagnetic cone of Theorem 2, $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J) = \{\omega_{\mathrm{SU}(2)}\}$ is a singleton (trivially extreme in $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$), yet $\omega_{\mathrm{SU}(2)}$ is strictly mixed on $\mathcal{A}$ (`P15`).*

### Proof of Theorem 5

**Part 1.** Set $\tilde{A} = A - \omega(A)$. By Lemma 2.1, $\lim_{|v| \to \infty} \omega(\tilde{A}^* \tau_v(\tilde{A})) = 0$. For any $\varepsilon > 0$ choose $R < \infty$ with $|\omega(\tilde{A}^* \tau_v(\tilde{A}))| < \varepsilon$ for $|v| > R$; since the number of pairs $(x, y) \in [0, L)^2 \times [0, L)^2$ with $|x - y| \le R$ is $O(R^2 L^2) = o(L^4)$, the Wiener-Bochner limit $\mu_{\omega, A}^{\mathrm{conn}}(\{k\})$ vanishes identically.

**Part 2.** Since $\mathrm{inrad}(\Lambda_n) \to \infty$, extending $\rho_n$ outside a fundamental domain $F_n$ of $\Lambda_n$ by the tracial state produces states on $\mathcal{A}$ whose weak-$*$ cluster points $\omega$ (existing by Banach-Alaoglu compactness) are translation- and $\mathrm{SU}(2)$-invariant. For any $\eta \in \mathcal{S}_{\mathrm{TI}}(\mathcal{A})$, $e_{J, T_n}(\eta|_{F_n}) = e_J(\eta) + O(\mathrm{diam}(\mathrm{supp}(J)) |\partial F_n| / |F_n|)$; minimality of $\rho_n$ yields $e_J(\omega) \le e_J(\eta)$, so $e_J(\omega) = e_0(J)$.

**Part 3.** Purity on $\mathcal{A}$ is equivalent to irreducibility of $\pi_\omega$ ($\pi_\omega(\mathcal{A})' = \mathbb{C} I$), which implies trivial center $\pi_\omega(\mathcal{A})'' \cap \pi_\omega(\mathcal{A})' = \mathbb{C} I$ (and hence Lemma 2.1). In the ferromagnetic cone of Theorem 2, every ground state is supported on $\mathrm{Sym}^{|F|}(\mathbb{C}^2)$ on every finite $F \subset \Lambda$; since $\mathrm{Sym}^{|F|}(\mathbb{C}^2)$ is $\mathrm{SU}(2)$-irreducible of dimension $|F|+1$, Schur's lemma forces the unique $\mathrm{SU}(2)$-invariant ground-state marginal $\rho_F = \frac{1}{|F|+1} P_{\mathrm{Sym}^{|F|}}$. Thus $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J) = \{\omega_{\mathrm{SU}(2)}\}$ is a singleton, yet $\mathrm{Tr}(\rho_F^2) = \frac{1}{|F|+1} < 1$ (`P15`) and $\omega_{\mathrm{SU}(2)}$ fails clustering by Theorem 2(b). $\square$

---

## 7. Theorem 6: Exact Finite-Torus Lieb-Schultz-Mattis Twist-State Bound for Every $J \in \mathcal{J}(\Lambda, R)$

**Theorem 6.** *Let $J \in \mathcal{J}(\Lambda, R)$ and let $T = (\mathbb{Z}/L_x\mathbb{Z}) \times (\mathbb{Z}/L_y\mathbb{Z})$ be a finite torus with $L_x$ even and $L_y$ odd. Define the unitary spin-twist operator*
$$U_T := \exp\!\left(i \frac{2\pi}{L_x} \sum_{(x, y) \in T} x\, S^3_{(x, y)}\right).$$
*Then for every $\mathrm{SU}(2)$-invariant and $T_x$-translation-invariant eigenstate $|\psi_0\rangle$ of $H_{J, T}$ with energy $E_0(T)$:*
1. *(Exact Anticommutation and Orthogonality).* *On the $S^3_{\mathrm{tot}} = 0$ subspace, $T_x U_T T_x^{-1} = (-1)^{L_y} U_T = -U_T$, hence $\langle \psi_0 | U_T | \psi_0 \rangle = 0$ identically.*
2. *(Exact Variational Energy-Excess Bound).*
   $$\langle \psi_0 | U_T^\dagger H_{J, T} U_T | \psi_0 \rangle - E_0(T) \;\le\; \frac{\pi^2}{2}\, \frac{L_y}{L_x} \sum_{v \neq 0} |J(v)|\, v_x^2.$$
   *Consequently, along any sequence of tori with $L_y$ odd and $L_x / L_y \to \infty$, the finite-volume spectral gap above a unique symmetric ground state vanishes as $O(L_y / L_x)$.*

### Proof of Theorem 6

**Part 1.** Shifting $(x, y) \mapsto (x + 1 \bmod L_x, y)$ gives
$$T_x U_T T_x^{-1} = U_T \exp\!\left(-i \frac{2\pi}{L_x} S^3_{\mathrm{tot}}\right) \exp\!\left(i 2\pi \sum_{y=0}^{L_y-1} S^3_{(0, y)}\right).$$
On $S^3_{\mathrm{tot}} = 0$ with $L_y$ odd, $\sum_{y=0}^{L_y-1} S^3_{(0, y)} \in \mathbb{Z} + \frac{1}{2}$, so $\exp(i 2\pi \sum_y S^3_{(0,y)}) = -I$ and $T_x U_T T_x^{-1} = -U_T$ (`P16`; fails for even $L_y$ in `N10`). For any $T_x$-eigenstate $|\psi_0\rangle$, $\langle \psi_0 | U_T | \psi_0 \rangle = \langle \psi_0 | T_x^\dagger U_T T_x | \psi_0 \rangle = -\langle \psi_0 | U_T | \psi_0 \rangle$, forcing $\langle \psi_0 | U_T | \psi_0 \rangle = 0$.

**Part 2.** For every $z = (x, y) \in T$ and $v = (v_x, v_y) \in \mathrm{supp}(J)$, let $z' = (x + v_x \bmod L_x, y + v_y \bmod L_y)$. Since $(x + v_x \bmod L_x) - x = v_x + m L_x$ ($m \in \mathbb{Z}$) and $S^3_{z'} - S^3_z \in \{-1, 0, 1\}$, the twist angle on bond $(z, z')$ is **exact** ($\phi_v = \frac{2\pi v_x}{L_x} \pmod{2\pi}$) with zero boundary error:
$$U_T^\dagger (\mathbf{S}_z \cdot \mathbf{S}_{z'}) U_T - \mathbf{S}_z \cdot \mathbf{S}_{z'} = (\cos\phi_v - 1)(S_z^1 S_{z'}^1 + S_z^2 S_{z'}^2) + \sin\phi_v\, (S_z^1 S_{z'}^2 - S_z^2 S_{z'}^1).$$
By $\mathrm{SU}(2)$-invariance of $|\psi_0\rangle$, a $\pi$-rotation about the $1$-axis forces $\langle \psi_0 | S_z^1 S_{z'}^2 - S_z^2 S_{z'}^1 | \psi_0 \rangle = 0$, and full $\mathrm{SU}(2)$-invariance gives $\langle \psi_0 | S_z^1 S_{z'}^1 + S_z^2 S_{z'}^2 | \psi_0 \rangle = \frac{2}{3} \langle \psi_0 | \mathbf{S}_z \cdot \mathbf{S}_{z'} | \psi_0 \rangle$. Using $0 \le 1 - \cos\phi_v \le \frac{2\pi^2 v_x^2}{L_x^2}$ and $|\langle \psi_0 | \mathbf{S}_z \cdot \mathbf{S}_{z'} | \psi_0 \rangle| \le \frac{3}{4}$ and summing over all $L_x L_y$ sites gives
$$\langle \psi_0 | U_T^\dagger H_{J, T} U_T | \psi_0 \rangle - E_0(T) \le \frac{1}{2} (L_x L_y) \sum_{v \neq 0} |J(v)| \cdot \frac{2\pi^2 v_x^2}{L_x^2} \cdot \frac{2}{3} \cdot \frac{3}{4} = \frac{\pi^2}{2}\, \frac{L_y}{L_x} \sum_{v \neq 0} |J(v)|\, v_x^2.$$
Exact rational verification on the $2 \times 3$ torus and $4 \times 1$ ring is carried out in `P16`. $\square$

---

## 8. Theorem 7: Exact Conditional Reduction Theorem for PC-90841 (Task and Milestone)

**Theorem 7 (Exact Conditional Reduction).** *Let $(\Lambda, R)$ be the square or triangular lattice and $J \in \mathcal{J}(\Lambda, R)$.*

1. *(Exact Reduction for a Positive Resolution of the Task - Spin Liquid).* *By Theorem 5(2), $\mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ is always nonempty. A spin liquid of $H_J$ exists **if and only if** there exists $\omega \in \mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ whose GNS representation $\pi_\omega$ is irreducible ($\pi_\omega(\mathcal{A})' = \mathbb{C} I$). Equivalently, $\omega$ must satisfy both:*
   - *(i) (Factor / Tail-Clustering): $\pi_\omega(\mathcal{A})'' \cap \pi_\omega(\mathcal{A})' = \mathbb{C} I$ (ruling out all Bragg peaks $\mu_{\omega, A}^{\mathrm{conn}}(\{k\}) = 0$ by Theorem 5(1)), and*
   - *(ii) (Type I / Pure-State Condition): $\pi_\omega(\mathcal{A})'' = \mathcal{B}(\mathcal{H}_\omega)$ (ruling out non-type-I factor mixtures).*
   *By Theorem 2, any such $J$ must lie outside the ferromagnetic saturation cone ($J \le 0$, or $J_1 < 0, J_2 < \frac{1}{4}|J_1|$ on either lattice); by Theorem 6, any gapped spin liquid must exhibit finite-torus topological ground-state degeneracy on $(L_x \text{ even}, L_y \text{ odd})$ tori.*

2. *(Exact Reduction for the Milestone - Quantum Paramagnet).* *A Milestone quantum paramagnet exists for $H_J$ **if and only if** there exist a finite-index subgroup $\Lambda' \subset \Lambda$ and a pure, $\mathrm{SU}(2)$-invariant, $\Lambda'$-periodic state $\omega$ whose $\Lambda/\Lambda'$-average $\bar{\omega}$ satisfies $e_J(\bar{\omega}) = e_0(J)$. A **sufficient** finite-certificate condition is an explicit periodic pure $\mathrm{SU}(2)$-invariant state $\omega$ matched by a finite-cluster PSD decomposition $H_J - N e_J(\bar{\omega}) = \sum_{x, \alpha} \tau_x(h_\alpha)$ ($h_\alpha \ge 0$). By Theorems 1(3) and 3, neither a single-cluster $R$-invariant dimer projector nor a Luttinger-Tisza bound can furnish such a certificate for a dimer-product state.*

3. *(Exact Reduction for a Negative Resolution of the Task - Universal Symmetry Breaking).* *The Task has a negative answer **if and only if** for both lattices and every $J \in \mathcal{J}(\Lambda, R)$ outside the settled ferromagnetic cone of Theorem 2, every $\omega \in \mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ has nontrivial commutant $\pi_\omega(\mathcal{A})' \neq \mathbb{C} I$; a sufficient condition for a given $J$ is that every $\omega \in \mathcal{G}_{\mathrm{TI}}^{\mathrm{SU}(2)}(J)$ exhibits a nonzero Bragg atomic mass $\mu_{\omega, A}^{\mathrm{conn}}(\{k\}) > 0$ for some $A \in \mathcal{A}_{\mathrm{loc}}$ and $k \in \mathbb{T}^2$ (Theorem 5(1)).*

### Proof of Theorem 7
Every equivalence and implication follows directly from Theorems 1-6, Lemma 2.1, and the definitions in Section 1. $\square$

---

## 9. Computational Verification Map

All algebraic identities, exact rational pivoted LDL$^T$ positive-semidefiniteness certificates, exact rational Gaussian elimination over $\mathbb{Q}$, exact $\mathrm{SU}(2)$-singlet variational upper bounds, and exact finite-torus LSM identities are independently verified in `verify_certificate.py` (pure Python 3 standard library, `fractions.Fraction` only, zero floating-point arithmetic in any pass/fail check, with a `__debug__` guard exiting with code 2 under `python3 -O`). Running `python3 -I -B verify_certificate.py` passes **16/16 positive certificates (`P01`-`P16`)** and **12/12 adversarial negative controls (`N01`-`N12`)** (**28/28 total**) in `0.223s` and prints `ALL_CHECKS_PASSED`.

---

## 10. References

Only references present in the PC-90841 problem statement are cited:
1. O. Bratteli, A. Kishimoto, D. W. Robinson, "Ground states of quantum spin systems", *Commun. Math. Phys.* **64**, 41-48 (1978), doi:10.1007/BF01940760.
2. C. K. Majumdar, D. K. Ghosh, "On Next-Nearest-Neighbor Interaction in Linear Chain. I", *J. Math. Phys.* **10**, 1388-1398 (1969), doi:10.1063/1.1664978.
3. P. W. Anderson, "Resonating valence bonds: A new kind of insulator?", *Mater. Res. Bull.* **8**, 153-160 (1973), doi:10.1016/0025-5408(73)90167-0.
4. M. B. Hastings, "Lieb-Schultz-Mattis in higher dimensions", *Phys. Rev. B* **69**, 104431 (2004), doi:10.1103/PhysRevB.69.104431.
