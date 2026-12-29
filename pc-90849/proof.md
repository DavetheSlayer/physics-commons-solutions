# PC-90849: Structural, Spectral, and Boundary-Limit Results for the Sign-Problem-Free 2D Electron-Ising-Nematic Model (Partial Progress)

## 1. Model Definition and Standing Notation

Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ be the two-dimensional square torus of even side length $L \ge 4$, with $|\Lambda_L| = L^2$ sites and bipartition $\Lambda_L = A \sqcup B$ defined by $\epsilon_x = (-1)^{x_1 + x_2}$ ($|A| = |B| = m := L^2/2$). Let $B_L = B_L^x \sqcup B_L^y$ be the set of $2L^2$ nearest-neighbour bonds ($|B_L^x| = |B_L^y| = L^2$).

On each site $x \in \Lambda_L$ live spin-$1/2$ fermions $c_{x\sigma}, c_{x\sigma}^\dagger$ ($\sigma \in \{\uparrow, \downarrow\}$) satisfying the canonical anticommutation relations $\{c_{x\sigma}, c_{y\sigma'}^\dagger\} = \delta_{xy}\delta_{\sigma\sigma'}$, with $n_{x\sigma} = c_{x\sigma}^\dagger c_{x\sigma}$, $n_x = n_{x\uparrow} + n_{x\downarrow}$, and $N = \sum_{x \in \Lambda_L} n_x$. On each bond $b \in B_L$ lives a pseudospin-$1/2$ with Pauli matrices $\tau_b^x, \tau_b^y, \tau_b^z$. For $b = \{x, y\} \in B_L$, define
$$K_{b,\sigma} = c_{x\sigma}^\dagger c_{y\sigma} + c_{y\sigma}^\dagger c_{x\sigma}, \qquad K_b = K_{b,\uparrow} + K_{b,\downarrow}.$$
The lattice Hamiltonian is
$$H_L(t, \alpha, h, \mu) = -t \sum_{b \in B_L} (1 + \alpha \tau_b^z) K_b + \sum_{\langle b, b' \rangle} \tau_b^z \tau_{b'}^z - h \sum_{b \in B_L} \tau_b^x - \mu \sum_{x \in \Lambda_L, \sigma} n_{x\sigma},$$
where $\langle b, b' \rangle$ runs over all $4L^2$ unordered pairs of perpendicular bonds sharing a site, $t > 0$, $\alpha \in \mathbb{R}$, $h \ge 0$, and $\mu \in \mathbb{R}$.

Define the on-site spin-singlet pair operators and observables:
$$\Delta_x = c_{x\downarrow} c_{x\uparrow}, \qquad \Delta_x^\dagger = c_{x\uparrow}^\dagger c_{x\downarrow}^\dagger, \qquad P = \sum_{x \in \Lambda_L} \Delta_x, \qquad P^\dagger = \sum_{x \in \Lambda_L} \Delta_x^\dagger,$$
$$S_L(t, \alpha, h, \mu) = \frac{1}{L^4} \sum_{x, y \in \Lambda_L} \langle \Delta_x^\dagger \Delta_y \rangle_L = \frac{1}{L^4} \langle P^\dagger P \rangle_L, \qquad S = \liminf_{L \to \infty,\ L\ \text{even}} S_L,$$
$$\chi_L(\beta) = \frac{1}{L^2} \int_0^\beta \langle P(\tau) P^\dagger(0) \rangle_{\beta, L}\, d\tau, \qquad \chi_L = \lim_{\beta \to \infty} \chi_L(\beta),$$
where $\langle \cdot \rangle_{\beta, L} = \mathrm{Tr}(\cdot\, e^{-\beta H_L}) / Z_L(\beta)$ and $\langle \cdot \rangle_L = \lim_{\beta \to \infty} \langle \cdot \rangle_{\beta, L}$ is the uniform average over the ground space of $H_L$ at fixed $L$.

**Status (Revision 2, 2026-12-28).** Neither the Task nor Milestone 1 nor Milestone 2 is proved here. Theorems 1--5 are partial results; several of them are refinements, with explicit constants, of facts already stated in the problem statement (Section 1.1). The former Theorem 6 ("conditional reduction") is **withdrawn** (Section 7), and Theorem 2 Part 1 has been **corrected** (the former identity $S_L(t,\alpha,0,\mu) = \langle N_\uparrow \rangle_L / L^4$ is false when single-particle levels lie at $\mu$; only the upper bound, and hence $S = 0$ at $h = 0$, survives). See REVISIONS.md for the point-by-point record.

### 1.1 Relation to the problem statement (#7038) and to earlier work

The following ingredients are **already in the PC-90849 problem statement** (OpenRSI-Foundation/physics-commons#7038) and are not claimed as new here:
- the sign-problem-free positivity identity $\langle \Delta_x(\tau) \Delta_y^\dagger(0) \rangle = E[G_\phi(x\tau; y0)^2] \ge 0$ and the Cauchy-Schwarz dominance of on-site pairing over all finite-range opposite-spin pair operators (statement, "Why on-site pairs are enough"; the general form is attributed there to Zhang-Bultinck, arXiv:2503.07747);
- $S = 0$ at $h = 0$, where the pseudospins are frozen and the electrons are free (statement, end of "Task");
- Task $\implies$ Milestone 1 via the $O(L^2)$ norm of $[P, [H_L, P^\dagger]]$ and the Cauchy-Schwarz inequality for spectral weights (statement, Milestone 1);
- the Jensen bound $\chi_L \ge \liminf_\beta \sum_x \int_0^\beta G(x,\tau)^2 d\tau$, its divergence when quasiparticles exist on an arc of a Fermi curve, and its finiteness for the one-loop critical propagator with four cold spots (statement, "What a disproof would mean");
- the Nambu determinant $\det(M_\phi M_\phi^T + j^2)$ under a pairing source and the Banks-Casher-type reading of the pair amplitude (statement, "Where a proof has to get its force"), and the attraction of order $\alpha^2/h$ as $h \to \infty$ (statement, "Task").

**What is added here:** (i) Theorem 1 Parts 1--3: the polar-factor trace inequality, the identification $\mathrm{Lie}\{S_b\} = \mathfrak{so}(L^2/2, L^2/2)$ with irreducibility of $\bigwedge^k$ for $k \ne L^2/2$, and from these uniqueness of the ground state in each sector $N = 2k \ne L^2$ (for $h > 0$, $\alpha \ne 0$), with $W(\boldsymbol\tau) \succ 0$ and total spin $0$; (ii) the particle-hole relation of Theorem 1 Part 4; (iii) the corrected $h = 0$ bound of Theorem 2 Part 1 (via the one-body matrix $C$), the operator identity for $K_b^2$, and the explicit second-order Schrieffer-Wolff term of Theorem 2 Part 3; (iv) the explicit double commutator and constant $8t(1+|\alpha|) + 2|\mu|$ in Theorem 3 Parts 1--2, and the pseudospin bound $S \le 1/4$ (Theorem 3 Part 3, using Yang's on-site pseudospin algebra, C. N. Yang, Rev. Mod. Phys. 34, 694 (1962)); (v) the explicit constants in Theorem 4 Parts 2--3; (vi) the finite-cluster rational certificates of Theorem 5 Parts 2--3. Theorem 5 Part 1 is a standard block-determinant identity recorded for completeness.

**Related earlier theorem.** J. K. Freericks and E. H. Lieb, "The ground state of a general electron-phonon Hamiltonian is a spin singlet", arXiv:cond-mat/9407026, prove by spin-reflection positivity (the method of E. H. Lieb, Phys. Rev. Lett. 62, 1201 (1989)) that electron-phonon Hamiltonians with an even number of electrons have a spin-singlet ground state (their Theorem 1, which allows hopping that depends on the phonon coordinates, e.g. the SSH model), and that the ground state is unique under their conditions (i)--(iv), which include hopping independent of the phonon coordinates (their Theorem 2). Theorem 1 Part 3 below is of the same type; what it adds is uniqueness for the present model, where the hopping does depend on the pseudospins, obtained from the irreducibility of Theorem 1 Part 2 and valid only away from half-filling ($N \ne L^2$), for $h > 0$ and $\alpha \ne 0$.

---

## 2. Theorem 1: Exact Spin-Reflection Positivity, $\mathfrak{so}(L^2/2, L^2/2)$ Irreducibility, Unique Spin-Singlet Ground State Away from Half-Filling, and Non-Negative Pair Correlations

**Theorem 1.** Let $L \ge 4$ be even, $t > 0$, $\alpha \in \mathbb{R}$, $h \ge 0$, and $\mu \in \mathbb{R}$.

1. **(Polar-factor trace inequality and spin-reflection energy bound.)** For any complex $d \times d$ matrices $A, B$, with $|X| := (X^\dagger X)^{1/2}$ and $|X^\dagger| := (X X^\dagger)^{1/2}$,
   $$|\mathrm{Tr}(A^\dagger B)| \le \sqrt{\mathrm{Tr}(|A|\,|B|)\,\mathrm{Tr}(|A^\dagger|\,|B^\dagger|)} \le \frac{1}{2}\Big(\mathrm{Tr}(|A|\,|B|) + \mathrm{Tr}(|A^\dagger|\,|B^\dagger|)\Big).$$
   In any fixed even-electron sector $N_\uparrow = N_\downarrow = k$ ($0 \le k \le L^2$), representing $|\Psi\rangle = \sum_{\boldsymbol{\tau} \in \{\pm 1\}^{B_L}} \sum_{\alpha, \gamma} W_{\alpha\gamma}(\boldsymbol{\tau}) |\alpha\rangle_\uparrow |\gamma\rangle_\downarrow |\boldsymbol{\tau}\rangle$ by a family of $d_k \times d_k$ matrices $W(\boldsymbol{\tau})$ ($d_k = \binom{L^2}{k}$), the energy functional $\mathcal{E}[W] := \langle \Psi | H_L | \Psi \rangle$ satisfies, for all $h \ge 0$,
   $$\mathcal{E}[W] \ge \frac{1}{2}\big(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|]\big), \qquad \||W|\|^2 = \||W^\dagger|\|^2 = \|W\|^2.$$
   Consequently, the ground-state energy in $(N_\uparrow = k, N_\downarrow = k)$ is attained by a family of positive-semidefinite real symmetric matrices $W(\boldsymbol{\tau}) \succeq 0$.

2. **(Exact $\mathfrak{so}(L^2/2, L^2/2)$ Lie-algebra generation and half-filling Hodge-star splitting.)** The real Lie algebra generated by the single-particle bond hopping matrices $\{S_b = E_{xy} + E_{yx} : b = \{x, y\} \in B_L\}$ on $\mathbb{R}^{L^2}$ equals
   $$\mathfrak{g}_L := \mathrm{Lie}\{S_b : b \in B_L\} = \{X \in \mathfrak{gl}(L^2, \mathbb{R}) : X^T \Sigma + \Sigma X = 0\} \cong \mathfrak{so}(L^2/2, L^2/2),$$
   where $\Sigma = \mathrm{diag}(\epsilon_x)$. Its induced second-quantized representation $\mathrm{d}\Gamma(\mathfrak{g}_L)$ on $\bigwedge^k \mathbb{C}^{L^2}$ is **irreducible** for every $k \in \{0, 1, \dots, L^2\} \setminus \{L^2/2\}$. At exact half-filling $k = L^2/2$, the Hodge star $\star_\Sigma$ commutes with every $\mathrm{d}\Gamma(S_b)$ and splits $\bigwedge^{L^2/2} \mathbb{C}^{L^2} = \mathcal{V}_+ \oplus \mathcal{V}_-$ into two invariant subspaces (commutant dimension $2$).

3. **(Unique spin-singlet ground state away from half-filling.)** Assume $h > 0$ and $\alpha \ne 0$. Then for every even electron number $N = 2k$ with $k \ne L^2/2$, the ground state $|\Psi_0\rangle$ of $H_L$ in the full $N = 2k$ sector is **strictly unique**, is a **global spin singlet** ($S_{\mathrm{tot}} = 0$), has **strictly positive-definite** real symmetric matrices $W(\boldsymbol{\tau}) \succ 0$ for every $\boldsymbol{\tau} \in \{\pm 1\}^{B_L}$, and has strictly positive overlap $\sum_{\boldsymbol{\tau}} \mathrm{Tr}(W(\boldsymbol{\tau})) > 0$ with the on-site paired state $\sum_{\alpha} |\alpha\rangle_\uparrow |\alpha\rangle_\downarrow$.

4. **(Sign-problem-free positivity, on-site pair dominance, and particle-hole duality.)** For all $\beta > 0$, $h > 0$, $\alpha \in \mathbb{R}$, $\mu \in \mathbb{R}$:
   - $Z_L(\beta) = \lim_{M\to\infty} \sum_{\phi} W_B(\phi) [\det(I + \mathcal{B}_\phi)]^2 > 0$ with $W_B(\phi) > 0$ and real single-spin propagator $G_\phi$;
   - $\langle \Delta_x(\tau) \Delta_y^\dagger(0) \rangle_{\beta, L} = E[G_\phi(x\tau; y0)^2] \ge 0$ for all $x, y \in \Lambda_L$ and $\tau \in [0, \beta]$;
   - for any finite-range opposite-spin pair operator $P_x = \sum_{u,v} a_{uv} c_{x+u\downarrow} c_{x+v\uparrow}$,
     $$\sum_{x, y \in \Lambda_L} |\langle P_x P_y^\dagger \rangle_L| \le \Big(\sum_{u,v} |a_{uv}|\Big)^2 \sum_{x, y \in \Lambda_L} \langle \Delta_x \Delta_y^\dagger \rangle_L;$$
   - under the bipartite particle-hole map $\mathcal{C}_{\mathrm{ph}}(c_{x\sigma}) = \epsilon_x c_{x\sigma}^\dagger$, $\mathcal{C}_{\mathrm{ph}} H_L(t, \alpha, h, \mu) \mathcal{C}_{\mathrm{ph}}^{-1} = H_L(t, \alpha, h, -\mu) - 2\mu L^2$, yielding
     $$S_L(t, \alpha, h, -\mu) = S_L(t, \alpha, h, \mu) + \frac{L^2 - \langle N \rangle_{L, \mu}}{L^4}, \qquad S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu).$$

### Proof of Theorem 1

**Part 1.** Write the polar decompositions $A = U |A| = |A^\dagger|^{1/2} U |A|^{1/2}$ and $B = V |B| = |B^\dagger|^{1/2} V |B|^{1/2}$ with $U, V$ unitary. Using cyclicity of trace,
$$\mathrm{Tr}(A^\dagger B) = \mathrm{Tr}\Big(\big(|B|^{1/2} |A|^{1/2} U^\dagger\big)\big(|A^\dagger|^{1/2} |B^\dagger|^{1/2} V\big)\Big).$$
Applying the Cauchy-Schwarz inequality $|\mathrm{Tr}(X^\dagger Y)| \le \|X\|_2 \|Y\|_2$ with $X^\dagger = |B|^{1/2} |A|^{1/2} U^\dagger$ and $Y = |A^\dagger|^{1/2} |B^\dagger|^{1/2} V$ gives
$$\|X\|_2^2 = \mathrm{Tr}(U |A|^{1/2} |B| |A|^{1/2} U^\dagger) = \mathrm{Tr}(|A|\,|B|), \qquad \|Y\|_2^2 = \mathrm{Tr}(V^\dagger |B^\dagger|^{1/2} |A^\dagger| |B^\dagger|^{1/2} V) = \mathrm{Tr}(|A^\dagger|\,|B^\dagger|),$$
which yields the stated trace inequality (and AM-GM gives the second inequality). (Note: the naive bound $|\mathrm{Tr}(A^\dagger B)| \le \mathrm{Tr}(|A|\,|B|)$ is false in general, as certified by negative control N03.)

In the $(N_\uparrow = k, N_\downarrow = k)$ sector, let $H_k(\boldsymbol{\tau})$ be the real symmetric $k$-fermion matrix of $-t \sum_b (1 + \alpha \tau_b^z) K_{b,\uparrow} - \mu k$ and $E_{\mathrm{Ising}}(\boldsymbol{\tau}) = \sum_{\langle b,b'\rangle} \tau_b^z \tau_{b'}^z$. Because $H_k(\boldsymbol{\tau})^T = H_k(\boldsymbol{\tau})$, we have
$$\mathcal{E}[W] = \sum_{\boldsymbol{\tau}} \mathrm{Tr}\Big(H_k(\boldsymbol{\tau})\big(W(\boldsymbol{\tau}) W(\boldsymbol{\tau})^\dagger + W(\boldsymbol{\tau})^\dagger W(\boldsymbol{\tau})\big)\Big) + \sum_{\boldsymbol{\tau}} E_{\mathrm{Ising}}(\boldsymbol{\tau}) \mathrm{Tr}(W^\dagger W) - h \sum_{\boldsymbol{\tau} \sim \boldsymbol{\tau}'} \mathrm{Tr}(W(\boldsymbol{\tau})^\dagger W(\boldsymbol{\tau}')).$$
Since $|W(\boldsymbol{\tau})|^2 = W^\dagger W$ and $|W(\boldsymbol{\tau})^\dagger|^2 = W W^\dagger$, the first two sums equal $\frac{1}{2}$ of the corresponding sums for $|W|$ plus $|W^\dagger|$. Since $h \ge 0$, applying the trace inequality to each $-h\,\mathrm{Re}\,\mathrm{Tr}(W(\boldsymbol{\tau})^\dagger W(\boldsymbol{\tau}'))$ term yields $\mathcal{E}[W] \ge \frac{1}{2}(\mathcal{E}[|W|] + \mathcal{E}[|W^\dagger|])$. Because $H_L$ is real symmetric in the occupation basis, any minimizer can be taken real symmetric and positive semidefinite.

**Part 2.** Every bond $b = \{x, y\}$ connects $x \in A$ to $y \in B$, so $S_{xy} = E_{xy} + E_{yx}$ satisfies $S_{xy}^T = S_{xy}$ and $\Sigma S_{xy} = -S_{xy} \Sigma$, hence $S_{xy} \in \mathfrak{so}(\Sigma) \cong \mathfrak{so}(m, m)$ ($m = L^2/2$). For adjacent bonds $\{x, y\}, \{x, z\}$ ($x \in A$; $y, z \in B$ distinct), $[S_{xy}, S_{xz}] = E_{yz} - E_{zy} =: A_{yz} \in \mathfrak{so}(B)$; similarly $[S_{xy}, S_{wy}] = A_{xw} \in \mathfrak{so}(A)$. Because $\Lambda_L$ ($L \ge 4$ even) is connected and bipartite, the distance-$2$ graphs on $A$ and on $B$ are connected, so repeated commutators $[A_{uv}, A_{vw}] = A_{uw}$ generate all of $\mathfrak{so}(A) \oplus \mathfrak{so}(B)$. Then for any $x \in A, y \in B$, starting from any bond $\{x_0, y_0\} \in B_L$, commuting $S_{x_0 y_0}$ with $A_{x x_0} \in \mathfrak{so}(A)$ and $A_{y y_0} \in \mathfrak{so}(B)$ produces $[A_{x x_0}, S_{x_0 y_0}] = S_{x y_0}$ and $[A_{y y_0}, S_{x y_0}] = S_{xy}$. Thus $\mathfrak{g}_L$ contains $\mathfrak{so}(A) \oplus \mathfrak{so}(B)$ and all $S_{xy}$ ($x \in A, y \in B$), giving $\dim \mathfrak{g}_L = 2\binom{m}{2} + m^2 = \binom{2m}{2} = \dim \mathfrak{so}(m, m)$, so $\mathfrak{g}_L = \mathfrak{so}(\Sigma)$.

Over $\mathbb{C}$, rescaling $e_y \mapsto i e_y$ ($y \in B$) maps $\Sigma$ to $I_{2m}$ and $(\mathfrak{g}_L)_\mathbb{C}$ to $\mathfrak{so}(2m, \mathbb{C})$. By standard representation theory of $\mathfrak{so}(2m, \mathbb{C})$, the exterior power $\bigwedge^k \mathbb{C}^{2m}$ is an irreducible representation for every $k \ne m$, whereas at $k = m$ it decomposes as $\mathcal{V}_+ \oplus \mathcal{V}_-$ into the $\pm 1$ eigenspaces of the Hodge star $\star_\Sigma$.

**Part 3.** Let $W(\boldsymbol{\tau}) \succeq 0$ be any non-zero ground state in $(N_\uparrow = k, N_\downarrow = k)$ with energy $E_0$:
$$H_k(\boldsymbol{\tau}) W(\boldsymbol{\tau}) + W(\boldsymbol{\tau}) H_k(\boldsymbol{\tau}) + E_{\mathrm{Ising}}(\boldsymbol{\tau}) W(\boldsymbol{\tau}) - h \sum_{\boldsymbol{\tau}' \sim \boldsymbol{\tau}} W(\boldsymbol{\tau}') = E_0 W(\boldsymbol{\tau}).$$
For any $v \in \ker W(\boldsymbol{\tau})$, taking $\langle v | \cdot | v \rangle$ annihilates every term except $-h \sum_{\boldsymbol{\tau}' \sim \boldsymbol{\tau}} \langle v | W(\boldsymbol{\tau}') | v \rangle = 0$. Since $h > 0$ and $W(\boldsymbol{\tau}') \succeq 0$, we get $v \in \ker W(\boldsymbol{\tau}')$ for all neighbours $\boldsymbol{\tau}' \sim \boldsymbol{\tau}$, and by connectivity of the hypercube $\{\pm 1\}^{B_L}$, $v \in K := \bigcap_{\boldsymbol{\tau}} \ker W(\boldsymbol{\tau})$. Applying the eigenvalue equation to $v \in K$ gives $W(\boldsymbol{\tau}) H_k(\boldsymbol{\tau}) v = 0$ for all $\boldsymbol{\tau}$, so $K$ is invariant under every $H_k(\boldsymbol{\tau})$. Since $\alpha \ne 0$, differencing two configurations that flip only bond $b$ yields $H_k(\boldsymbol{\tau}^{(b+)}) - H_k(\boldsymbol{\tau}^{(b-)}) = -2t\alpha\,\mathrm{d}\Gamma(S_b)$, so $K$ is invariant under $\mathrm{d}\Gamma(\mathfrak{g}_L)$. For $k \ne L^2/2$, Part 2 implies $K = \{0\}$ (as $W \not\equiv 0$), hence $W(\boldsymbol{\tau}) \succ 0$ for every $\boldsymbol{\tau}$.

If there were two linearly independent ground states in $(N_\uparrow = k, N_\downarrow = k)$, we could take an orthogonal pair; applying Part 1 to any real ground state $W$ decomposes $W = W_+ - W_-$ with $W_\pm \succeq 0$ orthogonal, and by $\mathcal{E}[W] \ge \mathcal{E}[|W|]$ both $W_+$ and $W_-$ would be ground states, contradicting strict positivity $W_\pm \succ 0$ unless one vanishes. Hence the ground state $|\Psi_0\rangle$ in $(N_\uparrow = k, N_\downarrow = k)$ is unique, has $\sum_{\boldsymbol{\tau}} \mathrm{Tr}(W(\boldsymbol{\tau})) > 0$ (strictly positive overlap with the $S_{\mathrm{tot}} = 0$ state $\sum_\alpha |\alpha\rangle_\uparrow |\alpha\rangle_\downarrow$), and therefore has $S_{\mathrm{tot}} = 0$. Finally, by $SU(2)_{\mathrm{spin}}$ invariance, any $N = 2k$ ground state with $S_{\mathrm{tot}} \ge 1$ would have an $S^z = 0$ partner in $(N_\uparrow = k, N_\downarrow = k)$, contradicting uniqueness.

**Part 4.** In the Lie-Trotter expansion $e^{-\beta H_L} = \lim_{M\to\infty} (e^{-\frac{\beta}{M} H_{\mathrm{diag}}} e^{\frac{\beta h}{M} \sum_b \tau_b^x})^M$, every bosonic matrix element $\langle \boldsymbol{\tau}' | e^{\frac{\beta h}{M} \sum_b \tau_b^x} | \boldsymbol{\tau} \rangle > 0$ for $h > 0$, and for each history $\phi$ the two spins experience identical real symmetric hoppings, so the fermion trace is $[\det(I + \mathcal{B}_\phi)]^2 \ge 0$ and Wick's theorem gives $\langle \Delta_x(\tau) \Delta_y^\dagger(0) \rangle_{\beta, L} = E[G_\phi(x\tau; y0)^2] \ge 0$. For $P_x = \sum_{u,v} a_{uv} c_{x+u\downarrow} c_{x+v\uparrow}$, $\langle P_x P_y^\dagger \rangle = \sum_{u,v,u',v'} a_{uv} \bar a_{u'v'} E[G_\phi(x+u, y+u') G_\phi(x+v, y+v')]$; applying Cauchy-Schwarz in $(x, y, \phi)$ and translation invariance gives $\sum_{x,y} |\langle P_x P_y^\dagger \rangle| \le (\sum_{u,v} |a_{uv}|)^2 \sum_{x,y} E[G_\phi(x, y)^2]$.

For particle-hole duality, $\mathcal{C}_{\mathrm{ph}}(c_{x\sigma}^\dagger c_{y\sigma}) = \epsilon_x \epsilon_y c_{x\sigma} c_{y\sigma}^\dagger = (-1)(-c_{y\sigma}^\dagger c_{x\sigma}) = +c_{y\sigma}^\dagger c_{x\sigma}$, so $\mathcal{C}_{\mathrm{ph}} K_b \mathcal{C}_{\mathrm{ph}}^{-1} = K_b$, while $\mathcal{C}_{\mathrm{ph}} n_{x\sigma} \mathcal{C}_{\mathrm{ph}}^{-1} = 1 - n_{x\sigma}$ and $\mathcal{C}_{\mathrm{ph}} \Delta_x \mathcal{C}_{\mathrm{ph}}^{-1} = -\Delta_x^\dagger$. Using $[\Delta_x, \Delta_y^\dagger] = \delta_{xy}(1 - n_x)$ gives $S_L(t, \alpha, h, -\mu) = S_L(t, \alpha, h, \mu) + L^{-4}(L^2 - \langle N \rangle_{L, \mu})$, and taking $\liminf_{L\to\infty}$ yields $S(t, \alpha, h, -\mu) = S(t, \alpha, h, \mu)$. $\square$

---

## 3. Theorem 2: Exact Boundary Limits ($h = 0$ Vanishing and $h \to \infty$ Schrieffer-Wolff Attractive Pair-Hopping)

**Theorem 2.**

1. **($h = 0$ vanishing; corrected in Revision 2.)** For every $L \ge 4$ even, $t > 0$, $\alpha \in \mathbb{R}$, and $\mu \in \mathbb{R}$,
   $0 \le L^4 S_L(t, \alpha, 0, \mu) = \sum_{\boldsymbol{\tau} \in T_*} w_{\boldsymbol{\tau}}\, \mathrm{Tr}(C_{\boldsymbol{\tau}}^2) \le \sum_{\boldsymbol{\tau} \in T_*} w_{\boldsymbol{\tau}}\, \mathrm{Tr}(C_{\boldsymbol{\tau}}) = \langle N_\uparrow \rangle_L \le L^2, \qquad \text{hence} \qquad S(t, \alpha, 0, \mu) = 0,$
   where $T_*$ is the set of pseudospin configurations in the ground space, $w_{\boldsymbol{\tau}} \ge 0$ are their weights in the uniform ground-space average ($\sum w_{\boldsymbol\tau} = 1$), $h_{\boldsymbol\tau}$ is the single-particle matrix of $-t\sum_b(1+\alpha\tau_b^z)S_b - \mu$, and $C_{\boldsymbol{\tau}} = \mathbf{1}_{(-\infty,0)}(h_{\boldsymbol\tau}) + \frac12 \mathbf{1}_{\{0\}}(h_{\boldsymbol\tau})$, so that $0 \le C_{\boldsymbol\tau} \le 1$. The middle inequality is an equality if and only if no single-particle level lies at $\mu$ for any $\boldsymbol\tau \in T_*$. **The former identity $S_L(t,\alpha,0,\mu) = \langle N_\uparrow \rangle_L / L^4$ is false in general:** for $L = 4$, $\alpha = 0$, $\mu = 0$ (six single-particle levels at $\mu$) one has $L^4 S_L = 13/2$ while $\langle N_\uparrow \rangle_L = 8$ (check P17; the same mechanism is confirmed by brute force in the full Fock space of a 4-site ring, $3/2$ versus $2$, check P18; negative control N13).

2. **(Exact bond-hopping square identity.)** On any bond $b = \{x, y\} \in B_L$,
   $$K_b^2 = (n_x + n_y) + 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 4\,\mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y,$$
   where $\mathbf{S}_x = \frac{1}{2} \sum_{\sigma, \sigma'} c_{x\sigma}^\dagger \boldsymbol{\sigma}_{\sigma\sigma'} c_{x\sigma'}$.

3. **(Exact second-order Schrieffer-Wolff effective Hamiltonian at large $h$.)** For $h \gg \max(1, t|\alpha|)$, projecting onto the polarized pseudospin manifold $|\mathbf{+}\rangle = \bigotimes_{b \in B_L} |+_b\rangle$ ($\tau_b^x |+_b\rangle = +|+_b\rangle$, unperturbed energy $-2h L^2$) via the exact second-order Schrieffer-Wolff transformation gives
   $$H_{\mathrm{eff}}^{(2)} = -2h L^2 - \frac{L^2}{h} - t \sum_{b \in B_L} K_b - \mu \sum_{x, \sigma} n_{x\sigma} - \frac{t^2 \alpha^2}{2h} \sum_{b \in B_L} K_b^2,$$
   which contains exact attractive pair-hopping $-\frac{t^2 \alpha^2}{h}(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x)$ and antiferromagnetic singlet exchange $+\frac{2t^2 \alpha^2}{h} \mathbf{S}_x \cdot \mathbf{S}_y$ on every bond. Only the second-order term is computed; no bound on the higher-order remainder is claimed, and nothing is claimed about order in $H_L$ (the attraction of order $\alpha^2/h$ is already noted in the problem statement).

### Proof of Theorem 2

**Part 1.** At $h = 0$, $[\tau_b^z, H_L] = 0$ for every $b \in B_L$, so $H_L = \sum_{\boldsymbol\tau} |\boldsymbol\tau\rangle\langle\boldsymbol\tau| \otimes \big(E_{\mathrm{Ising}}(\boldsymbol\tau) + \mathrm{d}\Gamma_\uparrow(h_{\boldsymbol\tau}) + \mathrm{d}\Gamma_\downarrow(h_{\boldsymbol\tau})\big)$ with the same real symmetric $h_{\boldsymbol\tau}$ for both spins. The ground space is $\mathcal{G} = \bigoplus_{\boldsymbol\tau \in T_*} |\boldsymbol\tau\rangle \otimes \mathcal{G}_{\boldsymbol\tau}$, where $T_*$ minimizes $E_{\mathrm{Ising}}(\boldsymbol\tau) + 2\sum_i \min(\varepsilon_i(\boldsymbol\tau), 0)$ and $\mathcal{G}_{\boldsymbol\tau} = \mathcal{G}_{\boldsymbol\tau,\uparrow} \otimes \mathcal{G}_{\boldsymbol\tau,\downarrow}$; for each spin, $\mathcal{G}_{\boldsymbol\tau,\sigma}$ consists of the states in which all levels below $0$ are filled, all levels above $0$ are empty, and the levels at $0$ (the kernel of $h_{\boldsymbol\tau}$) are filled arbitrarily. The uniform ground-space average is $\langle \cdot \rangle_L = \sum_{\boldsymbol\tau \in T_*} w_{\boldsymbol\tau} \langle \cdot \rangle_{\boldsymbol\tau}$ with $w_{\boldsymbol\tau} = \dim \mathcal{G}_{\boldsymbol\tau} / \dim \mathcal{G}$, and $\langle \cdot \rangle_{\boldsymbol\tau}$ the normalized trace over $\mathcal{G}_{\boldsymbol\tau}$. The normalized trace over $\mathcal{G}_{\boldsymbol\tau,\sigma}$ is the gauge-invariant quasi-free state with one-body matrix $C_{\boldsymbol\tau}(x,y) = \langle c_{y\sigma}^\dagger c_{x\sigma} \rangle_{\boldsymbol\tau} = \big(\mathbf{1}_{(-\infty,0)}(h_{\boldsymbol\tau}) + \tfrac12 \mathbf{1}_{\{0\}}(h_{\boldsymbol\tau})\big)(x,y)$ (filled sea times the tracial state on the levels at $0$), and $\langle\cdot\rangle_{\boldsymbol\tau}$ is the product of the two spin states. Since $c_{x\uparrow}^\dagger c_{x\downarrow}^\dagger c_{y\downarrow} c_{y\uparrow} = c_{x\uparrow}^\dagger c_{y\uparrow}\, c_{x\downarrow}^\dagger c_{y\downarrow}$ and the spins are independent,
$\sum_{x, y \in \Lambda_L} \langle \Delta_x^\dagger \Delta_y \rangle_{\boldsymbol{\tau}} = \sum_{x, y} C_{\boldsymbol{\tau}}(x, y)^2 = \mathrm{Tr}(C_{\boldsymbol{\tau}}^2) \le \mathrm{Tr}(C_{\boldsymbol{\tau}}) = \langle N_\uparrow \rangle_{\boldsymbol\tau} \le L^2,$
because $0 \le C_{\boldsymbol\tau} \le 1$ implies $C_{\boldsymbol\tau}^2 \le C_{\boldsymbol\tau}$, with $C_{\boldsymbol\tau} - C_{\boldsymbol\tau}^2 = \frac14 \mathbf{1}_{\{0\}}(h_{\boldsymbol\tau})$. Averaging over $\boldsymbol\tau \in T_*$ gives the stated bound, so $S_L(t, \alpha, 0, \mu) \le L^{-2} \to 0$. (The original proof treated each ground state as a single Slater determinant with an idempotent $P_{\boldsymbol\tau}$; this is wrong when levels lie at $\mu$, because the uniform ground-space average then mixes Slater determinants and $C_{\boldsymbol\tau}$ is not idempotent. Example: $L = 4$, $\alpha = 0$, $\mu = 0$, where $h_{\boldsymbol\tau}$ has 5 levels below $0$ and 6 at $0$, so $\mathrm{Tr}\, C = 5 + 3 = 8$ and $\mathrm{Tr}\, C^2 = 5 + 6/4 = 13/2$.)

**Part 2.** Direct expansion of $K_b^2 = K_{b,\uparrow}^2 + K_{b,\downarrow}^2 + 2 K_{b,\uparrow} K_{b,\downarrow}$:
- $K_{b,\sigma}^2 = n_{x\sigma}(1 - n_{y\sigma}) + n_{y\sigma}(1 - n_{x\sigma}) = n_{x\sigma} + n_{y\sigma} - 2 n_{x\sigma} n_{y\sigma}$;
- $2 K_{b,\uparrow} K_{b,\downarrow} = 2(\Delta_x^\dagger \Delta_y + \Delta_y^\dagger \Delta_x) - 2(S_x^+ S_y^- + S_x^- S_y^+)$, using $c_{x\uparrow}^\dagger c_{y\uparrow} c_{x\downarrow}^\dagger c_{y\downarrow} = +\Delta_x^\dagger \Delta_y$ and $c_{x\uparrow}^\dagger c_{y\uparrow} c_{y\downarrow}^\dagger c_{x\downarrow} = -S_x^+ S_y^-$.
Combining $-2(n_{x\uparrow} n_{y\uparrow} + n_{x\downarrow} n_{y\downarrow}) = -(n_{x\uparrow} - n_{x\downarrow})(n_{y\uparrow} - n_{y\downarrow}) - (n_{x\uparrow} + n_{x\downarrow})(n_{y\uparrow} + n_{y\downarrow}) = -4 S_x^z S_y^z - n_x n_y$ with $-2(S_x^+ S_y^- + S_x^- S_y^+)$ gives $-4 \mathbf{S}_x \cdot \mathbf{S}_y - n_x n_y$. (Verified identically on the full $16$-dimensional $2$-site Fock space in check P01.)

**Part 3.** Write $H_L = H_0 + V$ with $H_0 = -h \sum_{b} \tau_b^x$ and $V = -t \sum_b K_b - \mu N - t\alpha \sum_b \tau_b^z K_b + \sum_{\langle b,b'\rangle} \tau_b^z \tau_{b'}^z$. On $|\mathbf{+}\rangle$, $\tau_b^z |\mathbf{+}\rangle = |-_b\rangle$ creates a single flipped bond with exact excitation energy $\Delta E_1 = 2h$, while $\tau_b^z \tau_{b'}^z |\mathbf{+}\rangle = |-_b, -_{b'}\rangle$ creates two flipped bonds with $\Delta E_2 = 4h$. Since the single-flip and double-flip subspaces are orthogonal, the second-order Schrieffer-Wolff term $-\mathcal{P}_0 V (H_0 - E_0)^{-1} (1 - \mathcal{P}_0) V \mathcal{P}_0$ equals
$$-\frac{t^2 \alpha^2}{2h} \sum_{b \in B_L} K_b^2 - \frac{4L^2}{4h} = -\frac{t^2 \alpha^2}{2h} \sum_{b \in B_L} K_b^2 - \frac{L^2}{h}.$$
Substituting Part 2 displays the exact attractive pair-hopping and antiferromagnetic exchange couplings. $\square$

---

## 4. Theorem 3: Exact Double-Commutator Sum Rule, Quantitative Task $\implies$ Milestone 1 Bound, and Yang Pseudospin Upper Bound

**Theorem 3.** For every $L \ge 4$ even, $t > 0$, $\alpha \in \mathbb{R}$, $h \ge 0$, and $\mu \in \mathbb{R}$:

1. **(Exact double commutator and norm bound.)** With $P = \sum_{x \in \Lambda_L} \Delta_x$ and $D_b^\dagger := c_{x\uparrow}^\dagger c_{y\downarrow}^\dagger + c_{y\uparrow}^\dagger c_{x\downarrow}^\dagger$ for $b = \{x, y\}$,
   $$[K_b, P^\dagger] = 2 D_b^\dagger, \qquad [P, [K_b, P^\dagger]] = -2 K_b,$$
   $$[P, [H_L, P^\dagger]] = 2t \sum_{b \in B_L} (1 + \alpha \tau_b^z) K_b - 2\mu (L^2 - N),$$
   $$\big\|[P, [H_L, P^\dagger]]\big\| \le \big(8t(1 + |\alpha|) + 2|\mu|\big) L^2 =: C_0(t, \alpha, \mu)\, L^2.$$

2. **(Spectral-weight lower bound with explicit constant: Task $\implies$ Milestone 1.)** The implication itself, via the $O(L^2)$ double commutator and Cauchy-Schwarz for spectral weights, is in the problem statement (Milestone 1); added here is the explicit constant. Let $\bar n_L := \langle N \rangle_L / L^2 \in [0, 2]$. Then
   $$\chi_L \ge \frac{\big(S_L L^2 + 1 - \bar n_L\big)^2}{8t(1 + |\alpha|) + 2|\mu|}.$$
   In particular, if $S = \liminf_{L\to\infty} S_L > 0$, then $\chi_L \ge \frac{S^2}{8t(1 + |\alpha|) + 2|\mu|} L^4 - O(L^2) \to \infty$.

3. **(Exact Yang on-site pseudospin upper bound.)** The operators $J^+ = P^\dagger$, $J^- = P$, $J^z = \frac{1}{2}(N - L^2)$ satisfy the exact $SU(2)$ algebra $[J^z, J^\pm] = \pm J^\pm$, $[J^+, J^-] = 2 J^z$, with total pseudospin $J \le L^2/2$, yielding
   $$0 \le S_L(t, \alpha, h, \mu) \le \frac{\langle N(2L^2 - N + 2) \rangle_L}{4 L^4} \le \frac{1}{4}\left(1 + \frac{1}{L^2}\right)^2, \qquad 0 \le S(t, \alpha, h, \mu) \le \frac{1}{4}.$$

### Proof of Theorem 3

**Part 1.** Since $P^\dagger$ commutes with all $\tau_b^x, \tau_b^z$ and satisfies $[-\mu N, P^\dagger] = -2\mu P^\dagger$, we only compute $[K_b, P^\dagger]$ on $b = \{x, y\}$:
$$[c_{x\uparrow}^\dagger c_{y\uparrow}, c_{y\uparrow}^\dagger c_{y\downarrow}^\dagger] = c_{x\uparrow}^\dagger c_{y\downarrow}^\dagger, \qquad [c_{x\downarrow}^\dagger c_{y\downarrow}, c_{y\uparrow}^\dagger c_{y\downarrow}^\dagger] = c_{y\uparrow}^\dagger c_{x\downarrow}^\dagger,$$
and symmetrizing $x \leftrightarrow y$ gives $[K_b, P^\dagger] = 2 D_b^\dagger$. Next, $[c_{x\downarrow} c_{x\uparrow}, c_{x\uparrow}^\dagger c_{y\downarrow}^\dagger] = -c_{y\downarrow}^\dagger c_{x\downarrow}$ and $[c_{y\downarrow} c_{y\uparrow}, c_{x\uparrow}^\dagger c_{y\downarrow}^\dagger] = -c_{x\uparrow}^\dagger c_{y\uparrow}$; summing all four terms gives $[P, D_b^\dagger] = -K_b$, hence $[P, [K_b, P^\dagger]] = -2 K_b$. Using $[P, P^\dagger] = L^2 - N$ gives the stated formula for $[P, [H_L, P^\dagger]]$. Since $\|K_b\| = 2$, $|B_L| = 2L^2$, $|1 + \alpha \tau_b^z| \le 1 + |\alpha|$, and $\|L^2 - N\| = L^2$, the triangle inequality yields $\|[P, [H_L, P^\dagger]]\| \le (8t(1 + |\alpha|) + 2|\mu|) L^2$.

**Part 2.** Let $\{|n\rangle, E_n\}$ be an eigenbasis of $H_L$ with ground energy $E_0$. For any ground state $|0\rangle$, if $\sum_{E_n = E_0} |\langle n | P^\dagger | 0 \rangle|^2 > 0$ then $\chi_L = +\infty$ and the inequality holds trivially. Otherwise,
$$\chi_L = \frac{1}{L^2} \sum_{E_n > E_0} \frac{|\langle n | P^\dagger | 0 \rangle|^2}{E_n - E_0}, \qquad m_0 := \langle 0 | P P^\dagger | 0 \rangle = \sum_{E_n > E_0} |\langle n | P^\dagger | 0 \rangle|^2 = L^4 S_L + \langle L^2 - N \rangle_L,$$
and
$$m_1 := \langle 0 | P (H_L - E_0) P^\dagger | 0 \rangle = \sum_{E_n > E_0} (E_n - E_0) |\langle n | P^\dagger | 0 \rangle|^2 \le \langle 0 | [P, [H_L, P^\dagger]] | 0 \rangle \le C_0(t, \alpha, \mu)\, L^2,$$
where the first inequality holds because $\langle 0 | P^\dagger (H_L - E_0) P | 0 \rangle \ge 0$. Applying Cauchy-Schwarz $m_0^2 \le (L^2 \chi_L)\, m_1$ and averaging over the ground space (using convexity of $x \mapsto x^2$) gives $\chi_L \ge m_0^2 / (C_0 L^4) = (S_L L^2 + 1 - \bar n_L)^2 / C_0$.

**Part 3.** At each site $x$, $(\Delta_x^\dagger, \Delta_x, \frac{1}{2}(n_x - 1))$ forms a local $SU(2)$ with spin $j_x = 1/2$ on $\{|0\rangle, |\uparrow\downarrow\rangle\}$ and $j_x = 0$ on $\{|\uparrow\rangle, |\downarrow\rangle\}$. Thus the total pseudospin $J \le L^2/2$, and on any fixed-$N$ sector,
$$P^\dagger P = J^+ J^- = \mathbf{J}^2 - (J^z)^2 + J^z \le \frac{L^2}{2}\Big(\frac{L^2}{2} + 1\Big) - \frac{(N - L^2)^2}{4} + \frac{N - L^2}{2} = \frac{N(2L^2 - N + 2)}{4}.$$
Maximizing $N(2L^2 - N + 2)$ over $N \in [0, 2L^2]$ at $N = L^2 + 1$ gives $(L^2 + 1)^2 / 4$, so $S_L \le \frac{1}{4}(1 + 1/L^2)^2$ (and on even-$N$ sectors the maximum at $N = L^2$ is $\frac{1}{4}(1 + 2/L^2)$), hence $S \le 1/4$. $\square$

---

## 5. Theorem 4: Exact Jensen-Propagator Bound, Quantitative Quasiparticle Exclusion, and Elementary Cold-Spot Convergence

**Theorem 4.**

1. **(Jensen-Parseval lower bound.)** For every $L \ge 4$ even and $\beta > 0$, letting $G_L(x, \tau) := E[G_\phi(x\tau; 00)]$ be the true single-spin Matsubara Green's function and $\hat G_L(k, i\omega_n)$ its Fourier transform ($k \in \Lambda_L^*$, $\omega_n = (2n+1)\pi/\beta$),
   $$\chi_L(\beta) \ge \sum_{x \in \Lambda_L} \int_0^\beta G_L(x, \tau)^2\, d\tau = \frac{1}{\beta L^2} \sum_{k \in \Lambda_L^*} \sum_{n \in \mathbb{Z}} |\hat G_L(k, i\omega_n)|^2.$$

2. **(Quantitative quasiparticle Fermi-arc exclusion.)** Suppose the thermodynamic-limit propagator satisfies $|\hat G(k, i\omega)| \ge Z_0 / (|\omega| + |e(k)|)$ on a tubular neighbourhood $U_\delta = \{k : |e(k)| < \delta\}$ of a smooth Fermi arc $\Gamma$ of length $\ell(\Gamma) > 0$ with $0 < v_{\min} \le |\nabla e(k)| \le v_{\max}$ and $Z_0 > 0$. Then for every $0 < \epsilon < \Lambda$,
   $$\int_\epsilon^\Lambda \frac{d\omega}{\pi} \int_{U_\delta} \frac{d^2 k}{(2\pi)^2} |\hat G(k, i\omega)|^2 \ge \frac{Z_0^2 \ell(\Gamma)}{2\pi^3 v_{\max}} \ln\!\left(\frac{\Lambda(\epsilon + \delta)}{\epsilon(\Lambda + \delta)}\right) \xrightarrow{\epsilon \to 0^+} +\infty.$$
   Consequently, if $\sup_L \chi_L < \infty$, no quasiparticle Fermi arc can survive in the ground state.

3. **(Elementary rational convergence of the one-loop cold-spot bubble.)** For the one-loop Ising-nematic critical propagator bound $|\hat G_{\mathrm{crit}}(k, i\omega)| \le (|\omega| + c_\Sigma |\theta|^{4/3} |\omega|^{2/3} + |e(k)|)^{-1}$ near a zone-diagonal cold spot $\theta = 0$ ($c_\Sigma > 0$),
   $$\int_0^\Lambda d\omega \int_0^{\theta_0} d\theta \int_0^\delta \frac{de}{(\omega + c_\Sigma \theta^{4/3} \omega^{2/3} + e)^2} \le 16\, c_\Sigma^{-3/4} \Lambda^{1/4} < \infty.$$
   Thus the Jensen-propagator inequality alone remains finite at the one-loop critical point and cannot decide Milestone 1.

### Proof of Theorem 4

**Part 1.** By Theorem 1 Part 4, translation invariance on $\Lambda_L$, and Jensen's inequality $E[G_\phi(x\tau; 00)^2] \ge (E[G_\phi(x\tau; 00)])^2 = G_L(x, \tau)^2$,
$$\chi_L(\beta) = \frac{1}{L^2} \sum_{x, y} \int_0^\beta E[G_\phi(x\tau; y0)^2]\, d\tau = \sum_{x \in \Lambda_L} \int_0^\beta E[G_\phi(x\tau; 00)^2]\, d\tau \ge \sum_{x \in \Lambda_L} \int_0^\beta G_L(x, \tau)^2\, d\tau.$$
Parseval's identity on $\Lambda_L \times [0, \beta)$ gives the exact Fourier sum.

**Part 2.** Changing to arc-length and energy coordinates $(s, e)$ on $U_\delta$ with Jacobian $d^2 k = |\nabla e|^{-1} ds\, de \ge v_{\max}^{-1} ds\, de$, and using the exact integral $\int_{-\delta}^{\delta} (\omega + |e|)^{-2} de = 2\big(\frac{1}{\omega} - \frac{1}{\omega + \delta}\big)$,
$$\int_\epsilon^\Lambda \frac{d\omega}{\pi} \int_{U_\delta} \frac{d^2 k}{(2\pi)^2} \frac{Z_0^2}{(\omega + |e(k)|)^2} \ge \frac{Z_0^2 \ell(\Gamma)}{4\pi^3 v_{\max}} \cdot 2 \int_\epsilon^\Lambda \left(\frac{1}{\omega} - \frac{1}{\omega + \delta}\right) d\omega = \frac{Z_0^2 \ell(\Gamma)}{2\pi^3 v_{\max}} \ln\!\left(\frac{\Lambda(\epsilon + \delta)}{\epsilon(\Lambda + \delta)}\right).$$

**Part 3.** Integrating over $e \in [0, \delta]$ gives $\int_0^\delta (\omega + c_\Sigma \theta^{4/3} \omega^{2/3} + e)^{-2} de \le (\omega + c_\Sigma \theta^{4/3} \omega^{2/3})^{-1}$. Substituting $\theta = c_\Sigma^{-3/4} \omega^{1/4} u$ yields
$$\int_0^{\theta_0} \frac{d\theta}{\omega + c_\Sigma \theta^{4/3} \omega^{2/3}} \le c_\Sigma^{-3/4} \omega^{-3/4} \int_0^\infty \frac{du}{1 + u^{4/3}} \le 4\, c_\Sigma^{-3/4} \omega^{-3/4},$$
where $\int_0^\infty (1 + u^{4/3})^{-1} du \le \int_0^1 1\, du + \int_1^\infty u^{-4/3}\, du = 1 + 3 = 4$. Finally, $\int_0^\Lambda 4 c_\Sigma^{-3/4} \omega^{-3/4} d\omega = 16 c_\Sigma^{-3/4} \Lambda^{1/4} < \infty$. $\square$

---

## 6. Theorem 5: Exact Nambu-Banks-Casher Determinant Identity and Pure-Rational Finite-Cluster Certificates

**Theorem 5.**

1. **(Exact Nambu-Banks-Casher determinant identity.)** For every real $m \times m$ matrix $M$ and every real pairing source $j > 0$, the $2m \times 2m$ Nambu matrix $\mathcal{M}(j) := \begin{pmatrix} M & j I_m \\ -j I_m & M^T \end{pmatrix}$ satisfies
   $$\det \mathcal{M}(j) = \det(M M^T + j^2 I_m) = \prod_{i=1}^m \big(\sigma_i(M)^2 + j^2\big) > 0, \qquad \frac{\partial}{\partial j} \ln \det \mathcal{M}(j) = \sum_{i=1}^m \frac{2j}{\sigma_i(M)^2 + j^2},$$
   where $\sigma_1(M), \dots, \sigma_m(M) \ge 0$ are the singular values of $M$.

2. **(Pure-rational exact certificate on the 3-site L-shaped vertex cluster.)** Consider the minimal local vertex of $\Lambda_L$: $V = 3$ sites $\{0, 1, 2\}$, $2$ perpendicular bonds $b_0 = \{0, 1\}, b_1 = \{1, 2\}$ with Ising coupling $+\tau_{b_0}^z \tau_{b_1}^z$, in the $36$-dimensional sector $(N_\uparrow = 1, N_\downarrow = 1)$ at $(t, \alpha, h) = (1, 1/2, 1)$. Then, certified purely over $\mathbb{Q}$ by exact Sylvester $LDL^T$ inertia and Davis-Kahan perturbation bounds (`verify_certificate.py`, checks P12--P16):
   - the ground state $|\psi_0\rangle$ is strictly unique with energy $E_0 \in (-5.36003, -5.36002]$ and spectral gap $E_1 - E_0 > 0.86$ (exact $36 \times 36$ inertia $(1, 0, 35)$ at $E_1^{\mathrm{lo}} = -9/2$);
   - every $3 \times 3$ spin-reflection matrix $W_{\psi_0}(\boldsymbol{\tau})$ ($\boldsymbol{\tau} \in \{\pm 1\}^2$) is strictly positive definite ($W_{\psi_0}(\boldsymbol{\tau}) \succ 0$);
   - the pair order parameter satisfies $S_3(1, 1/2, 1) > 0.115016 > \frac{115}{1000} > \frac{1}{9} = S_3(1, 1/2, 0)$, i.e. strict pairing enhancement above the $h = 0$ free-fermion baseline on this cluster (the baseline $1/9$ is computed in the fixed sector $N_\uparrow = N_\downarrow = 1$, where the single-particle ground level of each minimizing $\boldsymbol\tau$ is nondegenerate, so the corrected Theorem 2 Part 1 holds there with equality).

3. **(Pure-rational $\mathfrak{so}(m, m)$ commutant certification.)** Exact sparse Gaussian elimination over $\mathbb{Q}$ confirms `commutant_dim = 1` on $V = 3$ ($k = 1, 2$) and on the $4$-site ring $C_4$ away from half-filling ($k = 1, 3$), and `commutant_dim = 2` at half-filling ($C_4, k = 2$), matching the Hodge-star $\star_\Sigma$ splitting of Theorem 1 Part 2.

### Proof of Theorem 5

**Part 1.** Since $M^T$ and $j I_m$ commute, the Schur-complement determinant formula gives $\det\begin{pmatrix} M & j I_m \\ -j I_m & M^T \end{pmatrix} = \det(M M^T - (j I_m)(-j I_m)) = \det(M M^T + j^2 I_m)$. Diagonalizing the real symmetric positive-semidefinite matrix $M M^T$ with eigenvalues $\sigma_i(M)^2$ yields $\prod_{i=1}^m (\sigma_i(M)^2 + j^2) > 0$, and differentiating $\ln \det \mathcal{M}(j)$ with respect to $j$ gives $\sum_{i=1}^m \frac{2j}{\sigma_i(M)^2 + j^2}$.

**Parts 2--3.** Construct the exact rational $36 \times 36$ matrix $H_{36}$ and the explicit rational trial vector $v_{36} \in \mathbb{Q}^{36}$ in `verify_certificate.py`. Exact rational arithmetic verifies:
- Rayleigh quotient $E_{\mathrm{hi}} = \frac{v_{36}^T H_{36} v_{36}}{\|v_{36}\|^2} < -5.36002$ and residual norm squared $r^2 = \frac{\|H_{36} v_{36} - E_{\mathrm{hi}} v_{36}\|^2}{\|v_{36}\|^2} < 10^{-10}$;
- exact Sylvester $LDL^T$ inertia of $H_{36} - (-5.36003) I_{36}$ is $(0, 0, 36)$, proving $E_0 > -5.36003$;
- exact Sylvester $LDL^T$ inertia of $H_{36} - (-9/2) I_{36}$ is $(1, 0, 35)$, proving $E_1 > -9/2$ and hence uniqueness and spectral gap $E_1 - E_0 > E_1^{\mathrm{lo}} - E_{\mathrm{hi}} > 0.86$;
- by the Davis-Kahan inequality $\sin^2 \theta \le r^2 / (E_1^{\mathrm{lo}} - E_{\mathrm{hi}})^2 \le (10^{-5})^2$, so $\sin\theta \le 10^{-5}$;
- since $\|\hat S\| = \|P^\dagger P\|/9 = 1/3$ on $(N_\uparrow = 1, N_\downarrow = 1)$, $S_3 \ge S_{\mathrm{trial}} - \frac{2}{3} \cdot 10^{-5} > 0.115016 > 1/9$;
- since $\|\psi_0 - \hat v_{36}\| \le \sqrt{2}\sin\theta < 2 \cdot 10^{-5}$, exact $LDL^T$ on $W_{v_{36}}(\boldsymbol{\tau}) - (2 \cdot 10^{-5}\,\|v_{36}\|_{\mathrm{ub}}) I_3$ gives inertia $(0, 0, 3)$ for all four $\boldsymbol{\tau}$, certifying $W_{\psi_0}(\boldsymbol{\tau}) \succ 0$. $\square$

---

## 7. Former Theorem 6: Withdrawn (Revision 2)

The former Theorem 6 ("exact conditional reduction") is **withdrawn in full**. It is not a theorem and is not used anywhere else in this document.

- **Former Part 1** assumed (H-BC), i.e. that the source-induced pair amplitude $\rho_0 = \liminf_{j\to0^+} \liminf_L \lim_\beta \frac1\pi m_L(\beta, j)$ stays positive, and deduced $S \ge m_0^2/4$ by citing a "Griffiths/Bogoliubov" inequality. Hypothesis (H-BC) is essentially the superconducting order that the Task asks for, and the standard results go the other way (long-range order in the symmetric ground state implies symmetry breaking). The converse, from a positive source-induced amplitude to $S > 0$ for the uniform ground-space average used in the Task, was not proved and is false at this level of generality: in the atomic limit $H = \sum_x [-U n_{x\uparrow} n_{x\downarrow} + \frac U2 n_x]$ the sourced amplitude is $m = 1$ for every $j > 0$ and every volume $V$, while the symmetric ground-space average gives $S_V = 1/(2V) \to 0$ (negative control N14, exact for $V = 3$). Any argument of this type would need its own proof, which we do not have.
- **Former Part 2** called the large-$h$ second-order Schrieffer-Wolff model $H_{\mathrm{eff}}^{(2)}$ a reduction of Milestone 2. It is not: without control of the higher-order terms uniformly in $L$, and without a proof that order in the effective model implies order in $H_L$, it is only a heuristic. Even on a single bond the second-order energy differs from the exact one (negative control N15).

The identity $\det \mathcal{M}(j) = \det(M M^T + j^2)$ (Theorem 5 Part 1) and the explicit second-order term (Theorem 2 Part 3) remain as stated; neither is claimed to reduce the Task or a Milestone to anything.

### What Remains Open

**Neither the Task nor Milestone 1 nor Milestone 2 is proved here.** No lower bound on $S$ (or on $\chi_L$) is obtained for any $h > 0$ in the thermodynamic limit. The results above are partial: exact structural facts at finite $L$ (Theorem 1), the $h = 0$ boundary case and the explicit second-order large-$h$ term (Theorem 2), explicit-constant versions of implications already in the problem statement (Theorems 3--4), and finite-cluster certificates (Theorem 5). A lower bound on the density of small singular values of $M_\phi$, or a proof of pair order for a weakly attractive translation-invariant 2D model away from half-filling with control of the Schrieffer-Wolff remainder and of the passage back to $H_L$, would still be needed, as the problem statement already says.
