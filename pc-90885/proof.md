# Structural Positivity, Global Non-Separation, and Exact Local Obstructions for Molecular Coulombic Ground-State One-Electron Densities (PC-90885)

**Problem:** Physics Commons PC-90885 (Issue #7724) — *Is the ground-state one-electron density of every neutral Coulombic molecule strictly positive everywhere in $\mathbb{R}^3$?*

**Result status:** **Partial progress** (5 unconditional theorems + 1 Exact Conditional Reduction Theorem, backed by 20 exact rational/integer positive certificates and 14 adversarial negative controls in `verify_certificate.py`).

---

## 1. Setup and Exact Problem Contract

Work in atomic units ($\hbar = m_e = e = 1$) in $\mathbb{R}^3$ with spin-$1/2$ electrons. Let $N \ge 2$ and $M \ge 1$ be integers, let $\mathbf{R}_1, \dots, \mathbf{R}_M \in \mathbb{R}^3$ be pairwise distinct clamped nuclear positions, and let $Z_1, \dots, Z_M > 0$ satisfy neutrality $\sum_{A=1}^M Z_A = N$. On the antisymmetric $N$-electron Hilbert space
$$\mathcal{H} = \bigwedge^N L^2(\mathbb{R}^3 \times \{\uparrow, \downarrow\}; \mathbb{C}),$$
consider the self-adjoint non-relativistic molecular Coulomb Hamiltonian
$$H = \sum_{i=1}^N \left(-\frac{1}{2}\Delta_{\mathbf{r}_i} + V_{\mathrm{nuc}}(\mathbf{r}_i)\right) + \sum_{1 \le i < j \le N} \frac{1}{|\mathbf{r}_i - \mathbf{r}_j|}, \qquad V_{\mathrm{nuc}}(\mathbf{r}) := -\sum_{A=1}^M \frac{Z_A}{|\mathbf{r} - \mathbf{R}_A|},$$
with operator domain $\mathcal{H}^2 = \{\Psi \in \mathcal{H} : \sum_{j=1}^N \sum_{\vec{\sigma}} \int_{\mathbb{R}^{3N}} |\nabla_{\mathbf{r}_j}^2 \Psi|^2 < \infty\}$ and form domain $\mathcal{H}^1$. By Zhislin's theorem (Zhislin 1960), $E_0 := \inf \sigma(H)$ is a discrete eigenvalue strictly below the essential spectrum threshold $\inf \sigma_{\mathrm{ess}}(H)$.

For any normalized ground-state eigenfunction $\Psi \in \mathcal{H}^2$ ($H\Psi = E_0\Psi$, $\|\Psi\|_{\mathcal{H}} = 1$), its spin-summed one-electron density is
$$\rho_\Psi(\mathbf{r}) := N \sum_{\sigma_1, \dots, \sigma_N \in \{\uparrow,\downarrow\}} \int_{\mathbb{R}^{3(N-1)}} |\Psi(\mathbf{r}, \sigma_1, \mathbf{r}_2, \sigma_2, \dots, \mathbf{r}_N, \sigma_N)|^2 \, d\mathbf{r}_2 \cdots d\mathbf{r}_N.$$
We collect the established regularity facts used below:
- **Continuity and Lipschitz regularity:** $\Psi$ is continuous on $\mathbb{R}^{3N}$ (Kato 1957), and since $E_0 < \inf\sigma_{\mathrm{ess}}(H)$, both $\Psi$ and $\nabla \Psi$ decay exponentially in $\mathbb{R}^{3N}$ (Fournais–Hoffmann-Ostenhof–Hoffmann-Ostenhof–Østergaard Sørensen 2008, Eq. (1.7)–(1.8)); in particular $\rho_\Psi \in H^2(\mathbb{R}^3) \hookrightarrow C(\mathbb{R}^3)$ is bounded and Lipschitz continuous (Kato 1957; Hoffmann-Ostenhof & Hoffmann-Ostenhof 1977; Cancès–Duez–van Gog–Lauritsen–Lewin–Oldenburg–Toulouse 2026, Theorem 2).
- **Real-analyticity away from nuclei:** $\rho_\Psi$ is real-analytic on the open connected set $\Omega := \mathbb{R}^3 \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$ (Fournais–Hoffmann-Ostenhof–Hoffmann-Ostenhof–Østergaard Sørensen 2004, Theorem 1.1 and Remark 1.2).
- **Many-body unique continuation:** If $\Phi \in \mathcal{H}^2$ solves $H\Phi = E\Phi$ and vanishes identically on a non-empty open subset of $\mathbb{R}^{3N}$, then $\Phi \equiv 0$ (Garrigue 2018, 2020; Reed–Simon Vol. IV, Theorem XIII.57).

Define the zero locus
$$\mathcal{Z}_\Psi := \{\mathbf{r} \in \mathbb{R}^3 : \rho_\Psi(\mathbf{r}) = 0\}.$$
Because $\Psi$ is continuous and $|\Psi|^2 \ge 0$, $\mathbf{r}_0 \in \mathcal{Z}_\Psi$ holds if and only if $\Psi(\mathbf{r}_0, \sigma_1, \mathbf{r}_2, \sigma_2, \dots, \mathbf{r}_N, \sigma_N) = 0$ for all $(\mathbf{r}_2, \dots, \mathbf{r}_N) \in \mathbb{R}^{3(N-1)}$ and all $(\sigma_1, \dots, \sigma_N) \in \{\uparrow, \downarrow\}^N$.

---

## 2. Theorem 1: Unconditional Global Positivity for All Neutral Two-Electron Molecules ($N = 2$, All $M \ge 1$)

**Theorem 1.** *Let $N = 2$, $M \ge 1$, $\mathbf{R}_1, \dots, \mathbf{R}_M \in \mathbb{R}^3$ pairwise distinct, and $Z_1, \dots, Z_M > 0$ with $\sum_{A=1}^M Z_A = 2$. Then the ground-state eigenspace of $H$ on $\mathcal{H}$ is one-dimensional; every normalized ground state $\Psi \in \mathcal{H}^2$ is a pure spin-singlet*
$$\Psi(\mathbf{r}_1, \sigma_1, \mathbf{r}_2, \sigma_2) = e^{i\theta} \psi_0(\mathbf{r}_1, \mathbf{r}_2) \, \frac{\delta_{\sigma_1,\uparrow}\delta_{\sigma_2,\downarrow} - \delta_{\sigma_1,\downarrow}\delta_{\sigma_2,\uparrow}}{\sqrt{2}},$$
*where $\psi_0 \in H^2(\mathbb{R}^6) \cap C(\mathbb{R}^6)$ is symmetric ($\psi_0(\mathbf{r}_2, \mathbf{r}_1) = \psi_0(\mathbf{r}_1, \mathbf{r}_2)$) and satisfies $\psi_0(\mathbf{r}_1, \mathbf{r}_2) > 0$ at every point $(\mathbf{r}_1, \mathbf{r}_2) \in \mathbb{R}^6$. Consequently,*
$$\rho_\Psi(\mathbf{r}) = 2 \int_{\mathbb{R}^3} |\psi_0(\mathbf{r}, \mathbf{r}_2)|^2 \, d\mathbf{r}_2 > 0 \qquad \text{for every } \mathbf{r} \in \mathbb{R}^3.$$

*Proof.*
1. **Spin-spatial decomposition.** Because $H$ is spin-independent, $\mathcal{H} = \bigwedge^2(L^2(\mathbb{R}^3) \otimes \mathbb{C}^2)$ decomposes into $H$-invariant orthogonal sectors:
   $$\mathcal{H} = \big(L^2_{\mathrm{sym}}(\mathbb{R}^6) \otimes \bigwedge^2 \mathbb{C}^2\big) \oplus \big(L^2_{\mathrm{anti}}(\mathbb{R}^6) \otimes \mathrm{Sym}^2 \mathbb{C}^2\big)$$
   (verified combinatorially in certificate `P08`). Hence $\inf \sigma(H|_{\mathcal{H}}) \ge \inf \sigma(H|_{L^2(\mathbb{R}^6)}) =: E_0^{\mathrm{abs}}$.
2. **Positivity-improving semigroup and Perron–Frobenius uniqueness.** On $L^2(\mathbb{R}^6)$, the Coulomb potential
   $$V(\mathbf{r}_1, \mathbf{r}_2) = -\sum_{A=1}^M Z_A \left(\frac{1}{|\mathbf{r}_1 - \mathbf{R}_A|} + \frac{1}{|\mathbf{r}_2 - \mathbf{R}_A|}\right) + \frac{1}{|\mathbf{r}_1 - \mathbf{r}_2|}$$
   belongs to the Kato class $K_6$ (in fact, each pairwise $1/|\mathbf{u}|$ term on $\mathbb{R}^3$ lies in $L^2(\mathbb{R}^3) + L^\infty(\mathbb{R}^3)$ and is $-\Delta$-bounded with relative bound $0$). By Zhislin's theorem (1960), $E_0^{\mathrm{abs}}$ is a discrete eigenvalue below $\inf\sigma_{\mathrm{ess}}(H|_{L^2(\mathbb{R}^6)})$. By Reed–Simon Vol. IV, Theorems XIII.44 and XIII.45, $e^{-tH}$ is positivity-improving on $L^2(\mathbb{R}^6)$ for every $t > 0$, so $E_0^{\mathrm{abs}}$ is a simple eigenvalue with a unique (up to phase) normalized eigenfunction $\psi_0 \in H^2(\mathbb{R}^6)$ satisfying $\psi_0 > 0$ almost everywhere on $\mathbb{R}^6$.
3. **Symmetry forces the spin-singlet.** Since $H$ commutes with the coordinate swap $(\mathcal{P}_{12} f)(\mathbf{r}_1, \mathbf{r}_2) = f(\mathbf{r}_2, \mathbf{r}_1)$ and $E_0^{\mathrm{abs}}$ is simple, $\mathcal{P}_{12}\psi_0 = \pm \psi_0$. Because $\psi_0 > 0$ a.e., we must have $\mathcal{P}_{12}\psi_0 = +\psi_0$ (whereas an antisymmetric spatial factor vanishes on the diagonal $\mathbf{r}_1 = \mathbf{r}_2$, negative control `N06`). Therefore $\psi_0 \otimes \chi_{\mathrm{sing}} \in \mathcal{H}^2$ achieves $E_0^{\mathrm{abs}}$, forcing $E_0 = E_0^{\mathrm{abs}}$ and uniqueness of the fermionic ground state up to global phase.
4. **Pointwise everywhere positivity via Kato-class Harnack inequality.** By Kato (1957), $\psi_0$ is continuous on $\mathbb{R}^6$. Since $\psi_0 \ge 0$, $\psi_0 \not\equiv 0$, and $(-\frac{1}{2}\Delta + V - E_0)\psi_0 = 0$ on $\mathbb{R}^6$ with $V - E_0 \in K_6^{\mathrm{loc}}(\mathbb{R}^6)$, the Aizenman–Simon Harnack inequality (Aizenman & Simon 1982, Theorem 5.1) implies $\psi_0(\mathbf{r}_1, \mathbf{r}_2) > 0$ at *every* $(\mathbf{r}_1, \mathbf{r}_2) \in \mathbb{R}^6$. Integrating $|\psi_0(\mathbf{r}, \mathbf{r}_2)|^2 > 0$ over $\mathbf{r}_2 \in \mathbb{R}^3$ yields $\rho_\Psi(\mathbf{r}) > 0$ for every $\mathbf{r} \in \mathbb{R}^3$. $\square$

---

## 3. Theorem 2: Unconditional Molecular Nuclear-Density Lower Bound (All $N \ge 2$, All $M \ge 1$)

We extend the atomic origin bound of Fournais et al. (2008, Remark 1.3(i)) to *all* neutral molecules in atomic units, and replace formal regularization of $V_{\mathrm{nuc}}$ by an exact finite-difference Newton-shell argument.

**Theorem 2.** *For every neutral molecular Coulomb system $(N, M, \{Z_A\}, \{\mathbf{R}_A\})$ ($N \ge 2$, $M \ge 1$) and every normalized ground-state eigenfunction $\Psi \in \mathcal{H}^2$ of $H$, let*
$$P := \left\| \sum_{j=1}^N \nabla_{\mathbf{r}_j} \Psi \right\|_{\mathcal{H}}.$$
*Then $P > 0$ and*
$$\sum_{A=1}^M Z_A \, \rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N} > 0.$$
*In particular:*
1. *No ground-state density can vanish simultaneously at all nuclei; at least one nucleus $\mathbf{R}_A$ satisfies $\rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N^2} > 0$.*
2. *For any molecule and ground state whose density takes equal values at all nuclei (in particular, any non-degenerate ground state of a homonuclear molecule whose point symmetry group acts transitively on $\{\mathbf{R}_1, \dots, \mathbf{R}_M\}$), one has $\rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N^2} > 0$ at every nucleus $\mathbf{R}_A$.*
3. *For every neutral atom ($M = 1, Z_1 = N$), $\rho_\Psi(\mathbf{R}_1) \ge \frac{P^4}{3\pi N^2} > 0$.*

*Proof.*
Let $\mathbf{D} = (D_1, D_2, D_3)$ with $D_k := \sum_{j=1}^N \partial_{r_{j,k}}$, and $\mathbf{X} = (X_1, X_2, X_3)$ with $X_k := \sum_{j=1}^N r_{j,k}$. For any $\mathbf{a} \in \mathbb{R}^3$, let $(\tau_{\mathbf{a}} \Psi)(\mathbf{r}_1, \sigma_1, \dots, \mathbf{r}_N, \sigma_N) := \Psi(\mathbf{r}_1 + \mathbf{a}, \sigma_1, \dots, \mathbf{r}_N + \mathbf{a}, \sigma_N)$. For $h > 0$, $\omega \in S^2$, and $\alpha \in \mathbb{R}$, define the trial state
$$G_{h,\omega}^{(\alpha)} := \frac{\tau_{h\omega}\Psi - \Psi}{h} + \alpha (\omega \cdot \mathbf{X}) \Psi.$$
Because $\tau_{h\omega}$ and multiplication by $\omega \cdot \mathbf{X}$ commute with all electron permutations and spin labels, and because $\Psi, \nabla\Psi$ decay exponentially (so $\mathbf{X}\Psi \in \mathcal{H}^1$), we have $G_{h,\omega}^{(\alpha)} \in \mathcal{H}^1$. By the ground-state variational principle $H - E_0 \ge 0$ on $\mathcal{H}^1$, averaging over $\omega \in S^2$ gives
$$R_h(\alpha) := \frac{3}{4\pi} \int_{S^2} \left\langle G_{h,\omega}^{(\alpha)}, (H - E_0) G_{h,\omega}^{(\alpha)} \right\rangle d\omega = A_h + 2\alpha B_h + \alpha^2 C \ge 0 \qquad \forall \alpha \in \mathbb{R}.$$

We evaluate the three terms exactly as $h \downarrow 0$:
1. **Translation term $A_h$.** Since $H\Psi = E_0\Psi$,
   $$\langle \tau_{h\omega}\Psi - \Psi, (H - E_0)(\tau_{h\omega}\Psi - \Psi) \rangle = \langle \tau_{h\omega}\Psi, (H - E_0)\tau_{h\omega}\Psi \rangle = \langle \Psi, (\tau_{-h\omega} H \tau_{h\omega} - H)\Psi \rangle.$$
   Both the kinetic energy $-\frac{1}{2}\sum_j \Delta_{\mathbf{r}_j}$ and the interelectronic repulsion $\sum_{i<j} |\mathbf{r}_i - \mathbf{r}_j|^{-1}$ are strictly invariant under simultaneous translation $\tau_{h\omega}$. Only $V_{\mathrm{nuc}}$ shifts:
   $$\langle \Psi, (\tau_{-h\omega} H \tau_{h\omega} - H)\Psi \rangle = \int_{\mathbb{R}^3} \rho_\Psi(\mathbf{r}) \big(V_{\mathrm{nuc}}(\mathbf{r} - h\omega) - V_{\mathrm{nuc}}(\mathbf{r})\big) \, d\mathbf{r}.$$
   Averaging over $\omega \in S^2$ via Newton's shell theorem, $\frac{1}{4\pi}\int_{S^2} |\mathbf{u} - h\omega|^{-1} \, d\omega = \max(|\mathbf{u}|, h)^{-1}$, yields
   $$\frac{1}{4\pi}\int_{S^2} \left(-\frac{1}{|\mathbf{u} - h\omega|} + \frac{1}{|\mathbf{u}|}\right) d\omega = \left(\frac{1}{|\mathbf{u}|} - \frac{1}{h}\right) \mathbf{1}_{|\mathbf{u}| < h} \ge 0.$$
   Hence
   $$A_h = \sum_{A=1}^M Z_A \int_{|\mathbf{r} - \mathbf{R}_A| < h} \rho_\Psi(\mathbf{r}) \, K_h(|\mathbf{r} - \mathbf{R}_A|) \, d\mathbf{r}, \qquad K_h(r) := \frac{3}{h^2}\left(\frac{1}{r} - \frac{1}{h}\right)\mathbf{1}_{r < h} \ge 0.$$
   By exact radial integration (certificate `P01`),
   $$\int_{\mathbb{R}^3} K_h(|\mathbf{u}|) \, d\mathbf{u} = 4\pi \cdot \frac{3}{h^2} \int_0^h \left(r - \frac{r^2}{h}\right) dr = \frac{12\pi}{h^2}\left(\frac{h^2}{2} - \frac{h^2}{3}\right) = 2\pi.$$
   Since $K_h \ge 0$ is supported on $B(0, h)$ and $\rho_\Psi$ is continuous at every $\mathbf{R}_A$, we obtain
   $$\lim_{h \downarrow 0} A_h = 2\pi \sum_{A=1}^M Z_A \, \rho_\Psi(\mathbf{R}_A).$$
2. **Cross term $B_h$.** Using $(H - E_0)(X_k \Psi) = [H, X_k]\Psi = [-\frac{1}{2}\Delta, X_k]\Psi = -D_k \Psi$ (note the atomic-units factor $-1$, contrasted with $-2$ for $-\Delta$ in negative control `N02`),
   $$B_h = \operatorname{Re} \frac{3}{4\pi} \int_{S^2} \left\langle \frac{\tau_{h\omega}\Psi - \Psi}{h}, -(\omega \cdot \mathbf{D})\Psi \right\rangle d\omega.$$
   Because $\Psi \in \mathcal{H}^1$, $\frac{\tau_{h\omega}\Psi - \Psi}{h} \to (\omega \cdot \mathbf{D})\Psi$ in $L^2(\mathbb{R}^{3N})$ as $h \downarrow 0$ uniformly in $\omega \in S^2$. Using $\frac{3}{4\pi}\int_{S^2} \omega_k \omega_\ell \, d\omega = \delta_{k\ell}$,
   $$\lim_{h \downarrow 0} B_h = -\sum_{k=1}^3 \|D_k \Psi\|_{\mathcal{H}}^2 = -P^2.$$
3. **Boost term $C$.** Similarly, using $(H - E_0)(X_k \Psi) = -D_k \Psi$ and taking the real part,
   $$C = \sum_{k=1}^3 \langle X_k \Psi, -D_k \Psi \rangle = -\frac{1}{2} \sum_{k=1}^3 \sum_{\vec{\sigma}} \int_{\mathbb{R}^{3N}} X_k \, D_k(|\Psi|^2) \, d\mathbf{r} = \frac{1}{2} \sum_{k=1}^3 (D_k X_k) \|\Psi\|_{\mathcal{H}}^2 = \frac{3}{2} N.$$

Taking $h \downarrow 0$ gives the exact quadratic inequality
$$R(\alpha) := 2\pi \sum_{A=1}^M Z_A \, \rho_\Psi(\mathbf{R}_A) - 2\alpha P^2 + \frac{3}{2}\alpha^2 N \ge 0 \qquad \forall \alpha \in \mathbb{R}.$$
Minimizing at $\alpha^* = \frac{2 P^2}{3N}$ (certificate `P02`) yields
$$2\pi \sum_{A=1}^M Z_A \, \rho_\Psi(\mathbf{R}_A) \ge \frac{2 P^4}{3N} \iff \sum_{A=1}^M Z_A \, \rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N}.$$
Finally, $P = 0$ would mean $\sum_{j=1}^N \mathbf{p}_j \widehat{\Psi}(\mathbf{p}_1, \dots, \mathbf{p}_N) = 0$ a.e. in Fourier space, forcing $\widehat{\Psi} = 0$ a.e. since $\{\sum_{j=1}^N \mathbf{p}_j = \mathbf{0}\}$ has Lebesgue measure zero in $\mathbb{R}^{3N}$, contradicting $\|\Psi\|_{\mathcal{H}} = 1$. Thus $P > 0$. Statements (1)–(3) follow immediately from $\sum_{A=1}^M Z_A = N$ (certificates `P03`–`P07`). $\square$

*Remark.* The ground-state hypothesis $H - E_0 \ge 0$ is strictly necessary: for the excited non-interacting $2p_x \wedge 2p_y \wedge 2p_z$ state ($N=3, Z=3$), $\rho(0) = 0$ while $P^2 = \frac{3}{4}Z^2 > 0$, violating Theorem 2 (negative control `N14`).

---

## 4. Theorem 3: Global Topological Non-Separation Theorem for $\mathcal{Z}_\Psi$ (All $N \ge 2$, All $M \ge 1$)

We generalize the spherical-shell contradiction of Fournais et al. (2008, Theorem 1.2) from spheres centered at an atomic nucleus to *every* separating subset of $\mathbb{R}^3$ in *every* neutral molecule.

**Theorem 3.** *For every neutral molecular Coulomb system $(N, M, \{Z_A\}, \{\mathbf{R}_A\})$ and every normalized ground-state eigenfunction $\Psi \in \mathcal{H}^2$ of $H$:*
1. *The positivity set $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ is connected (and path-connected).*
2. *Consequently, $\mathcal{Z}_\Psi$ cannot contain $\partial U$ for any non-empty proper open subset $U \subsetneq \mathbb{R}^3$; in particular, $\mathcal{Z}_\Psi$ contains no hyperplane, no sphere $S(\mathbf{c}, r)$ ($\mathbf{c} \in \mathbb{R}^3, r > 0$), no closed topological surface, and no infinite cylinder.*
3. *For every center $\mathbf{c} \in \mathbb{R}^3$ and every radius $r > 0$, the spherically averaged molecular density around $\mathbf{c}$ satisfies*
   $$\widetilde{\rho}_{\Psi,\mathbf{c}}(r) := \frac{1}{4\pi} \int_{S^2} \rho_\Psi(\mathbf{c} + r\omega) \, d\omega > 0.$$
4. *For any real-analytic 2-manifold $S \subset \mathbb{R}^3$ that separates $\mathbb{R}^3$ and for which $S \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$ is connected (e.g., any plane, sphere, ellipsoid, paraboloid, or hyperboloid sheet), $\mathcal{Z}_\Psi$ cannot contain even a non-empty relatively open patch of $S$.*

*Proof.*
Suppose for contradiction that $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ is disconnected: $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi = U_1 \sqcup U_2$ with $U_1, U_2 \subset \mathbb{R}^3$ non-empty, disjoint, and open. Then $\partial U_1 \subset \mathcal{Z}_\Psi$. Define the Cartesian product open set
$$\mathbf{\Omega}_1 := U_1^N = \{(\mathbf{r}_1, \dots, \mathbf{r}_N) \in \mathbb{R}^{3N} : \mathbf{r}_j \in U_1 \text{ for all } j = 1, \dots, N\}.$$
Crucially:
- $\mathbf{\Omega}_1$ is non-empty and open, and $U_2^N \subset \mathbb{R}^{3N} \setminus \overline{\mathbf{\Omega}_1}$ is non-empty and open.
- $\mathbf{\Omega}_1$ is **invariant under all permutations** $\mathfrak{S}_N$ of the $N$ electron coordinates (certificate `P09`; contrast with non-symmetric products $U_1 \times U_2$ in negative control `N07`).
- Its boundary satisfies $\partial \mathbf{\Omega}_1 \subset \bigcup_{j=1}^N \{\mathbf{r}_j \in \partial U_1\} \subset \bigcup_{j=1}^N \{\mathbf{r}_j \in \mathcal{Z}_\Psi\}$, so $\Psi$ vanishes identically on $\partial \mathbf{\Omega}_1$ across all spin channels.

**$H^1$ truncation lemma.** Define $\widetilde{\Psi}_1 := \mathbf{1}_{\mathbf{\Omega}_1} \Psi$. We claim $\widetilde{\Psi}_1 \in \mathcal{H}^1$ with weak gradient $\nabla \widetilde{\Psi}_1 = \mathbf{1}_{\mathbf{\Omega}_1} \nabla \Psi$ a.e., without any boundary smoothness assumption on $\partial U_1$. Indeed, for each spin component $f \in H^1(\mathbb{R}^{3N}) \cap C(\mathbb{R}^{3N})$ (treated separately for $\operatorname{Re} f$ and $\operatorname{Im} f$) and $\varepsilon > 0$, define $f_\varepsilon := \operatorname{sign}(f)\max(|f| - \varepsilon, 0) \in H^1(\mathbb{R}^{3N}) \cap C(\mathbb{R}^{3N})$. Since $f$ is continuous and $f|_{\partial \mathbf{\Omega}_1} = 0$, the support of $\mathbf{1}_{\mathbf{\Omega}_1} f_\varepsilon$ is contained in $\{x \in \mathbf{\Omega}_1 : |f(x)| \ge \varepsilon\}$, which stays at strictly positive distance from $\partial \mathbf{\Omega}_1$ on every compact subset of $\mathbb{R}^{3N}$. Hence $\mathbf{1}_{\mathbf{\Omega}_1} f_\varepsilon \in H^1(\mathbb{R}^{3N})$ with weak gradient $\mathbf{1}_{\mathbf{\Omega}_1 \cap \{|f| > \varepsilon\}} \nabla f$. Letting $\varepsilon \downarrow 0$, dominated convergence yields $\mathbf{1}_{\mathbf{\Omega}_1} f_\varepsilon \to \mathbf{1}_{\mathbf{\Omega}_1} f$ in $H^1(\mathbb{R}^{3N})$ with gradient $\mathbf{1}_{\mathbf{\Omega}_1} \nabla f$. Since $\mathbf{\Omega}_1$ is $\mathfrak{S}_N$-invariant, $\widetilde{\Psi}_1$ inherits the exact fermionic antisymmetry of $\Psi$, so $\widetilde{\Psi}_1 \in \mathcal{H}^1$.

**Variational contradiction.** Testing the weak eigenfunction equation $H\Psi = E_0\Psi$ against $\widetilde{\Psi}_1 \in \mathcal{H}^1$ gives
$$\langle \widetilde{\Psi}_1, (H - E_0) \widetilde{\Psi}_1 \rangle = \int_{\mathbf{\Omega}_1} \left(\frac{1}{2}|\nabla \Psi|^2 + (V - E_0)|\Psi|^2\right) d\mathbf{r} = \langle \widetilde{\Psi}_1, (H - E_0)\Psi \rangle = 0.$$
Because $H - E_0 \ge 0$ on $\mathcal{H}^1$, Cauchy–Schwarz for the positive semidefinite form $(H - E_0)$ implies $(H - E_0)\widetilde{\Psi}_1 = 0$ in the distributional sense, hence $\widetilde{\Psi}_1 \in \mathcal{H}^2$ and $H\widetilde{\Psi}_1 = E_0\widetilde{\Psi}_1$. Since $\widetilde{\Psi}_1 \equiv 0$ on the non-empty open set $U_2^N$, many-body unique continuation (Garrigue 2018, 2020; Reed–Simon Vol. IV, Theorem XIII.57) forces $\widetilde{\Psi}_1 \equiv 0$ on $\mathbb{R}^{3N}$. Therefore $\Psi \equiv 0$ on the non-empty open set $U_1^N$, which by unique continuation again forces $\Psi \equiv 0$, contradicting $\|\Psi\|_{\mathcal{H}} = 1$.

This proves (1). Statements (2) and (3) follow immediately because any sphere $S(\mathbf{c}, r)$, hyperplane, closed surface, or infinite cylinder disconnects $\mathbb{R}^3$. For (4), if $\rho_\Psi$ vanishes on a non-empty relatively open patch $W \subset S \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$, then real-analyticity of $\rho_\Psi$ on $\Omega = \mathbb{R}^3 \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$ (Fournais et al. 2004, Theorem 1.1) and connectedness of $S \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$ force $\rho_\Psi \equiv 0$ on $S \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$, hence on all of $S$ by continuity, contradicting (2). $\square$

---

## 5. Theorem 4: Symmetry-Induced Positivity and Non-Interacting Classification

**Theorem 4.**
1. *(Spherically symmetric atomic ground states).* Let $M = 1$ (neutral atom) and let $\Psi \in \mathcal{H}^2$ be a ground state whose density is $SO(3)$-invariant ($\rho_\Psi(\mathbf{r}) = \widetilde{\rho}_\Psi(|\mathbf{r}|)$, e.g. every closed-shell / $L=0$ ground state). Then $\rho_\Psi(\mathbf{r}) > 0$ for every $\mathbf{r} \in \mathbb{R}^3$.
2. *(Axially symmetric linear molecules).* For any neutral linear molecule with an $SO(2)$-invariant ground-state density $\rho_\Psi$ around the molecular axis, $\mathcal{Z}_\Psi$ cannot contain any plane perpendicular to the axis, any cylinder around the axis, or any closed surface; any off-nuclear zero must lie on isolated points on the axis or isolated coaxial circles/points.
3. *(Non-interacting / single-Slater-determinant ground states vs. excited states).* For any non-interacting $N$-electron ground state $\Psi = \varphi_1 \wedge \cdots \wedge \varphi_N$ of $H_0 = \sum_{j=1}^N (-\frac{1}{2}\Delta_{\mathbf{r}_j} + v(\mathbf{r}_j))$ with $v \in K_3^{\mathrm{loc}}(\mathbb{R}^3)$ (in particular $v = V_{\mathrm{nuc}}$ or any Kato-class Kohn–Sham potential) having discrete lowest eigenvalue $\varepsilon_1$, the lowest orbital $\varphi_1$ is strictly positive everywhere on $\mathbb{R}^3$ (Reed–Simon XIII.44 + Aizenman–Simon Theorem 5.1), so $\rho_\Psi(\mathbf{r}) = \sum_{a=1}^N |\varphi_a(\mathbf{r})|^2 \ge |\varphi_1(\mathbf{r})|^2 > 0$ for all $\mathbf{r} \in \mathbb{R}^3$ (certificate `P17`). Conversely, excited Slater determinants omitting $\varphi_1$ can vanish on nodal lines ($2p_x \wedge 2p_y$, $\operatorname{rank}=2$) or at isolated points ($2p_x \wedge 2p_y \wedge 2p_z$, $\operatorname{rank}=3$) (certificate `P16`, negative control `N10`).

*Proof.* (1) Combine Theorem 2(3) ($\rho_\Psi(\mathbf{R}_1) > 0$) with Theorem 3(3) ($\rho_\Psi(\mathbf{R}_1 + r\omega) = \widetilde{\rho}_{\Psi,\mathbf{R}_1}(r) > 0$ for all $r > 0$). (2) Immediate from Theorem 3(2) and $SO(2)$-invariance. (3) The one-body ground state $\varphi_1$ of $-\frac{1}{2}\Delta + v$ is unique and strictly positive everywhere by Perron–Frobenius and Aizenman–Simon Harnack; any $N$-electron ground-state Slater determinant must occupy $\varphi_1$ (at least once in spin), yielding $\rho_\Psi \ge |\varphi_1|^2 > 0$. $\square$

---

## 6. Theorem 5: Exact Local Harmonic-Polynomial and Pauli-Potential Obstruction at Any Off-Nuclear Zero

**Theorem 5.** *Suppose $\rho_\Psi(\mathbf{r}_0) = 0$ at an off-nuclear point $\mathbf{r}_0 \in \Omega = \mathbb{R}^3 \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$. Then:*
1. *(Finite even vanishing order and harmonicity).* There exists a unique finite integer $k \ge 1$ such that the leading Taylor term of $\Psi(\mathbf{r}_0 + \mathbf{h}, \sigma_1; \hat{\mathbf{r}}, \hat{\sigma})$ in $\mathbf{h} \in \mathbb{R}^3$ (for $\hat{\mathbf{r}} = (\mathbf{r}_2, \dots, \mathbf{r}_N)$ outside the Coulomb singular set) is a nonzero homogeneous **harmonic** polynomial $P_k(\mathbf{h}; \sigma_1, \hat{\mathbf{r}}, \hat{\sigma})$ of degree $k$ ($\Delta_{\mathbf{h}} P_k \equiv 0$, and also $\Delta_{\mathbf{h}} P_{k+1} \equiv 0$), and
   $$\rho_\Psi(\mathbf{r}_0 + \mathbf{h}) = Q_{2k}(\mathbf{h}) + O(|\mathbf{h}|^{2k+1}), \qquad Q_{2k}(\mathbf{h}) := N \sum_{\vec{\sigma}} \int_{\mathbb{R}^{3(N-1)}} |P_k(\mathbf{h}; \sigma_1, \hat{\mathbf{r}}, \hat{\sigma})|^2 \, d\hat{\mathbf{r}} \not\equiv 0.$$
2. *(Strict subharmonicity and exact spherical-average Laplacian identity).* $Q_{2k}$ is a positive semidefinite Hermitian form on the $(2k+1)$-dimensional space $\mathcal{H}_k(\mathbb{R}^3)$ of degree-$k$ solid spherical harmonics, satisfies
   $$\Delta_{\mathbf{h}} Q_{2k}(\mathbf{h}) = 2N \sum_{\vec{\sigma}} \int_{\mathbb{R}^{3(N-1)}} |\nabla_{\mathbf{h}} P_k|^2 \, d\hat{\mathbf{r}} \ge 0,$$
   and obeys the exact spherical-average identity
   $$\frac{1}{4\pi} \int_{S^2} \Delta Q_{2k}(\omega) \, d\omega = 2k(2k+1) \cdot \frac{1}{4\pi} \int_{S^2} Q_{2k}(\omega) \, d\omega > 0.$$
3. *(Exact Hoffmann-Ostenhof effective Schrödinger equation and Pauli kinetic-potential blow-up).* Writing $\Psi(\mathbf{r}, \sigma_1; \hat{\mathbf{r}}, \hat{\sigma}) = \sqrt{\rho_\Psi(\mathbf{r})/N} \, \Phi(\mathbf{r}, \sigma_1; \hat{\mathbf{r}}, \hat{\sigma})$ with $\|\Phi(\mathbf{r}, \cdot)\|_{\hat{\mathbf{r}}} = 1$ on $\{\rho_\Psi > 0\}$, $\sqrt{\rho_\Psi}$ satisfies
   $$-\frac{1}{2}\Delta\sqrt{\rho_\Psi} + \big(V_{\mathrm{nuc}} + v_P + E_{\mathrm{cond}} + W_{\mathrm{ee}}\big)\sqrt{\rho_\Psi} = 0 \qquad \text{on } \{\rho_\Psi > 0\},$$
   where $v_P(\mathbf{r}) := \frac{1}{2}\|\nabla_{\mathbf{r}}\Phi\|_{\hat{\mathbf{r}}}^2 \ge 0$ is the Pauli/geometric kinetic potential, $E_{\mathrm{cond}}(\mathbf{r}) := \langle\Phi, (H_{N-1} - E_0)\Phi\rangle_{\hat{\mathbf{r}}} \ge E_0^{(N-1)} - E_0 =: I_0 > 0$, and $W_{\mathrm{ee}}(\mathbf{r}) := \langle\Phi, \sum_{j=2}^N |\mathbf{r} - \mathbf{r}_j|^{-1}\Phi\rangle_{\hat{\mathbf{r}}} > 0$.
   At $\mathbf{r}_0$, the leading homogeneous part of $v_P$ is
   $$v_P^{(0)}(\mathbf{h}) = \frac{\Delta Q_{2k}(\mathbf{h})}{4 Q_{2k}(\mathbf{h})} - \frac{|\nabla Q_{2k}(\mathbf{h})|^2}{8 Q_{2k}(\mathbf{h})^2}.$$
   In particular:
   - For any isotropic degree-$k$ zero ($Q_{2k}(\mathbf{h}) = c |\mathbf{h}|^{2k}$), $v_P^{(0)}(\mathbf{h}) = \frac{k(k+1)}{2|\mathbf{h}|^2}$ (exact 3D centrifugal barrier, certificate `P13`).
   - For $k = 1$ in principal axes where $Q_2(\mathbf{h}) = c_1 h_1^2 + c_2 h_2^2 + c_3 h_3^2$ ($c_i \ge 0$),
     $$v_P^{(0)}(\mathbf{h}) = \frac{c_1(c_2+c_3)h_1^2 + c_2(c_1+c_3)h_2^2 + c_3(c_1+c_2)h_3^2}{2(c_1 h_1^2 + c_2 h_2^2 + c_3 h_3^2)^2}.$$
     Hence if $\operatorname{rank}(Q_2) = 3$ (isolated zero, $0 < c_{\min} \le c_i \le c_{\max}$), $v_P^{(0)}(\mathbf{h}) \ge \frac{c_{\min}^2}{c_{\max}^2 |\mathbf{h}|^2}$ (certificate `P20`), and if $\operatorname{rank}(Q_2) = 2$ (nodal line, $c_1, c_2 > 0, c_3 = 0$), $v_P^{(0)}(\mathbf{h}) \ge \frac{c_1 c_2}{2\max(c_1, c_2)^2 (h_1^2 + h_2^2)}$; in both cases $v_P \notin L^{3/2}_{\mathrm{loc}}(\mathbb{R}^3)$ (certificate `P15`). If $\operatorname{rank}(Q_2) = 1$, $v_P^{(0)} \equiv 0$ (negative control `N09`).

*Proof.*
1. Away from the Coulomb singular set $\Sigma$, $V$ is real-analytic, so $\Psi$ is real-analytic in all $3N$ variables. Expanding $\Psi(\mathbf{r}_0 + \mathbf{h}, \sigma_1; \hat{\mathbf{r}}, \hat{\sigma}) = \sum_{m \ge k} P_m(\mathbf{h}; \sigma_1, \hat{\mathbf{r}}, \hat{\sigma})$ with $k \ge 1$ minimal (finite by real-analyticity of $\rho_\Psi$ on $\Omega$ and $\int \rho_\Psi = N > 0$), the Schrödinger equation $(-\frac{1}{2}\Delta_{\mathbf{h}} + H_{N-1}(\hat{\mathbf{r}}) + V_{\mathrm{nuc}}(\mathbf{r}_0+\mathbf{h}) + \sum_{j=2}^N |\mathbf{r}_0 + \mathbf{h} - \mathbf{r}_j|^{-1} - E_0)\Psi = 0$ has leading homogeneous terms $-\frac{1}{2}\Delta_{\mathbf{h}} P_k$ (degree $k-2$) and $-\frac{1}{2}\Delta_{\mathbf{h}} P_{k+1}$ (degree $k-1$), while all potential and $H_{N-1}$ terms have degree $\ge k$. Hence $\Delta_{\mathbf{h}} P_k = 0$ and $\Delta_{\mathbf{h}} P_{k+1} = 0$ identically in $\mathbf{h} \in \mathbb{R}^3$.
2. For any harmonic $P_k$, $\Delta(|P_k|^2) = 2|\nabla P_k|^2 + P_k \Delta\overline{P_k} + \overline{P_k}\Delta P_k = 2|\nabla P_k|^2 \ge 0$ (certificates `P10`, `P11`; fails for non-harmonic $P$, negative control `N01`). Integrating on $S^2$ using $\omega \cdot \nabla P_k = k P_k$ and $-\Delta_{S^2} P_k = k(k+1) P_k$ gives $\int_{S^2} |\nabla P_k|^2 = k(2k+1)\int_{S^2} |P_k|^2$, whence $\int_{S^2} \Delta Q_{2k} = 2k(2k+1) \int_{S^2} Q_{2k}$ (certificate `P11`; fails for inhomogeneous polynomials, negative control `N12`).
3. On $\{\rho_\Psi > 0\}$, differentiating $\|\Phi(\mathbf{r}, \cdot)\|_{\hat{\mathbf{r}}}^2 = 1$ gives $\operatorname{Re}\langle\Phi, \nabla_{\mathbf{r}}\Phi\rangle_{\hat{\mathbf{r}}} = 0$, so $\|\nabla_{\mathbf{r}}\Psi\|_{\hat{\mathbf{r}}}^2 = \frac{1}{N}|\nabla\sqrt{\rho_\Psi}|^2 + \frac{\rho_\Psi}{N}\|\nabla_{\mathbf{r}}\Phi\|_{\hat{\mathbf{r}}}^2$. Taking the inner product of $H\Psi = E_0\Psi$ with $\Psi$ over $(\hat{\mathbf{r}}, \vec{\sigma})$, using $\operatorname{Re}(\bar{\Psi}\Delta\Psi) = \frac{1}{2}\Delta(|\Psi|^2) - |\nabla\Psi|^2$ and the identity $-\frac{1}{4}\Delta\rho + \frac{1}{2}|\nabla\sqrt{\rho}|^2 = -\frac{1}{2}\sqrt{\rho}\Delta\sqrt{\rho}$ (certificate `P14`), and dividing by $\frac{1}{N}\sqrt{\rho_\Psi}$ yields the exact effective equation (cf. Hoffmann-Ostenhof & Hoffmann-Ostenhof 1977). Since $\|\nabla_{\mathbf{r}}\Psi\|_{\hat{\mathbf{r}}}^2 = \frac{1}{2N}\Delta Q_{2k} + O(|\mathbf{h}|^{2k-1})$ and $|\nabla\sqrt{\rho_\Psi}|^2 = \frac{|\nabla Q_{2k}|^2}{4 Q_{2k}} + O(|\mathbf{h}|^{2k-1})$, solving for $v_P = \frac{1}{2}\|\nabla\Phi\|_{\hat{\mathbf{r}}}^2$ gives $v_P^{(0)}(\mathbf{h}) = \frac{\Delta Q_{2k}}{4 Q_{2k}} - \frac{|\nabla Q_{2k}|^2}{8 Q_{2k}^2}$. The explicit $k=1$ and isotropic formulas are exact polynomial identities (certificates `P12`, `P13`, `P20`), and the $L^{3/2}_{\mathrm{loc}}$ non-integrability follows from $\int_0^1 (r^{-2})^{3/2} r^2 dr = \int_0^1 r^{-1} dr = \infty$ and $\int_0^1 (r_\perp^{-2})^{3/2} r_\perp dr_\perp = \int_0^1 r_\perp^{-2} dr_\perp = \infty$ (certificate `P15`, negative control `N13`). $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem

**Theorem 6 (Exact Conditional Reduction Theorem).** *Let $(N, M, \{Z_A\}, \{\mathbf{R}_A\})$ be a neutral molecular Coulomb system and $\Psi \in \mathcal{H}^2$ a normalized ground state of $H$.*
1. *(Kato-class / $L^{3/2+\varepsilon}_{\mathrm{loc}}$ reduction).* If the effective potential $W_\Psi := V_{\mathrm{nuc}} + v_P + E_{\mathrm{cond}} + W_{\mathrm{ee}}$ lies in the local Kato class $K_3^{\mathrm{loc}}(\mathbb{R}^3)$ (in particular, if $v_P + E_{\mathrm{cond}} \in L^p_{\mathrm{loc}}(\mathbb{R}^3)$ for some $p > 3/2$) and $\sqrt{\rho_\Psi}$ satisfies $(-\frac{1}{2}\Delta + W_\Psi)\sqrt{\rho_\Psi} = 0$ weakly on $\mathbb{R}^3$, then $\rho_\Psi(\mathbf{r}) > 0$ for every $\mathbf{r} \in \mathbb{R}^3$.
2. *(Sharp residual obstruction dichotomy).* By Theorems 1, 2, 3, and 5, any counterexample $(\Psi, \mathbf{r}_0)$ to PC-90885 must have $N \ge 3$ and must lie in one of exactly two residual regimes:
   - **Regime I (Heteronuclear nuclear zero, $M \ge 2$):** $\mathbf{r}_0 = \mathbf{R}_A$ is a nuclear site where $\rho_\Psi(\mathbf{R}_A) = 0$, while at least one other nucleus $\mathbf{R}_B$ ($B \neq A$) satisfies $\rho_\Psi(\mathbf{R}_B) \ge \frac{P^4}{3\pi N^2} > 0$.
   - **Regime II (Non-separating off-nuclear zero):** $\mathbf{r}_0 \in \Omega = \mathbb{R}^3 \setminus \{\mathbf{R}_1, \dots, \mathbf{R}_M\}$ lies in a real-analytic zero locus $\mathcal{Z}_\Psi \cap \Omega$ whose complement $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ is connected, with local leading form $Q_{2k} \not\equiv 0$ ($k \ge 1$) a sum of squares of degree-$k$ harmonic polynomials; for every codimension-$\ge 2$ zero with $k = 1$, $v_P \notin L^{3/2}_{\mathrm{loc}}(\mathbb{R}^3)$ (matching the Kohn–Sham $L^{3/2} + L^\infty$ $v$-representability breakdown of Cancès et al. 2026, Theorem 2).

*Proof.* (1) Immediate from the Aizenman–Simon Harnack inequality (Aizenman & Simon 1982, Theorem 5.1) applied to the non-negative continuous function $\sqrt{\rho_\Psi} \not\equiv 0$. (2) Direct synthesis of Theorems 1, 2, 3, and 5. $\square$

---

## 8. Exact Rational Verification Summary

All algebraic, harmonic-polynomial, Newton-shell, Slater-determinant, and $L^{3/2}$ integrability identities in Theorems 1–6 are independently verified in `verify_certificate.py` using pure Python 3 stdlib `int` and `fractions.Fraction` (zero floating-point arithmetic, fail-closed on `-O`): **20/20 positive certificates** (`P01`–`P20`) and **14/14 adversarial negative controls** (`N01`–`N14`) pass (34/34 total, 100%; see `check_output.txt`).

---

## 9. References (All Opened and Verified)

1. É. Cancès, T. Duez, J. van Gog, A. B. Lauritsen, M. Lewin, J. Oldenburg, and J. Toulouse, *Variational and geometric time-dependent density-functional theory of electronic systems*, arXiv:2611.21431v1 (Nov 16, 2026), https://arxiv.org/abs/2611.21431.
2. S. Fournais, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, and T. Østergaard Sørensen, *Positivity of the spherically averaged atomic one-electron density*, Math. Z. **259** (2008), 123–130 (preprint: *Positivity and lower bounds to the decay of the atomic one-electron density*, arXiv:math-ph/0608022), https://arxiv.org/abs/math-ph/0608022, https://doi.org/10.1007/s00209-007-0215-3.
3. S. Fournais, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, and T. Østergaard Sørensen, *Analyticity of the density of electronic wavefunctions*, Ark. Mat. **42** (2004), 87–106 (arXiv:math-ph/0211075), https://arxiv.org/abs/math-ph/0211075, https://doi.org/10.1007/BF02432911.
4. S. Fournais, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, and T. Østergaard Sørensen, *Non-isotropic cusp conditions and regularity of the electron density of molecules at the nuclei*, arXiv:math-ph/0603019 (2006), https://arxiv.org/abs/math-ph/0603019.
5. L. Garrigue, *Unique continuation for many-body Schrödinger operators and the Hohenberg-Kohn theorem*, Math. Phys. Anal. Geom. **21** (2018), 27 (arXiv:1804.07564), https://arxiv.org/abs/1804.07564.
6. L. Garrigue, *Unique Continuation for Many-Body Schrödinger Operators and the Hohenberg-Kohn Theorem. II: The Pauli Hamiltonian*, Doc. Math. **25** (2020), 869–898, https://doi.org/10.4171/DM/765.
7. M. Aizenman and B. Simon, *Brownian motion and Harnack inequality for Schrödinger operators*, Comm. Pure Appl. Math. **35** (1982), 209–273, https://doi.org/10.1002/cpa.3160350206.
8. T. Kato, *On the eigenfunctions of many-particle systems in quantum mechanics*, Comm. Pure Appl. Math. **10** (1957), 151–177, https://doi.org/10.1002/cpa.3160100201.
9. M. Hoffmann-Ostenhof and T. Hoffmann-Ostenhof, *"Schrödinger inequalities" and asymptotic behavior of the electron density of atoms and molecules*, Phys. Rev. A **16** (1977), 1782–1785, https://doi.org/10.1103/PhysRevA.16.1782.
10. M. Reed and B. Simon, *Methods of Modern Mathematical Physics, Vol. IV: Analysis of Operators*, Academic Press (1978), Theorems XIII.44, XIII.45, and XIII.57.
11. G. M. Zhislin, *A study of the spectrum of the Schrödinger operator for a system of several particles*, Trudy Moskov. Mat. Obshch. **9** (1960), 81–120.
