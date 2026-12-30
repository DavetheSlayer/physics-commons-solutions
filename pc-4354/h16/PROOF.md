# PC-4354 Block H16: Universal Charge-Gap Lower Bound for the 2D Repulsive Hubbard Model at $U \ge 14.62t$

## 1. Main Theorem

Consider the two-dimensional repulsive Hubbard model on the square torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ of side length $L \ge 4$,
$$
H = -\sum_{\langle i,j\rangle,\,\sigma\in\{\uparrow,\downarrow\}} \left(t_{ij} c_{i\sigma}^\dagger c_{j\sigma} + \overline{t_{ij}} c_{j\sigma}^\dagger c_{i\sigma}\right) + \frac{U}{2}\sum_{i\in\Lambda_L}(n_i - 1)^2,
$$
where the sum runs over all undirected nearest-neighbor bonds $\langle i,j\rangle$ of $\Lambda_L$, the hopping amplitudes $t_{ij}\in\mathbb{C}$ are arbitrary complex numbers of uniform modulus $|t_{ij}| = t > 0$ (allowing arbitrary magnetic flux / Peierls phases), $n_i = c_{i\uparrow}^\dagger c_{i\uparrow} + c_{i\downarrow}^\dagger c_{i\downarrow}$, and $Q = \sum_{i\in\Lambda_L}(n_i - 1)$ is the total charge relative to half filling. Let $E(q)$ denote the ground-state energy of $H$ in the sector $Q = q$. By rescaling energy we set $t = 1$.

**Theorem (H16 — Universal Charge-Gap Lower Bound).** *For every $L \ge 4$, every complex nearest-neighbor hopping configuration with $|t_{ij}| = t > 0$, every $U \ge U_0 := 14.62t$, and every charge sector $q \in \mathbb{Z}$ with $|q| \le L^2$,*
$$
E(q) - E(0) \ge |q|\,\Bigl(0.43t + 0.48\,(U - 14.62t)\Bigr).
$$
*In particular, the single-particle addition and removal gaps $\delta_\pm(U) := E(\pm 1) - E(0)$ satisfy*
$$
\delta_+(U),\;\delta_-(U) \ge 0.43t + 0.48\,(U - 14.62t) > 0,
$$
*and every ground state of $H - \nu Q$ lies strictly at half filling ($Q = 0$) for all chemical-potential shifts $|\nu| < 0.43t + 0.48\,(U - 14.62t)$.*

### Comparison with Prior PC-4354 Benchmarks

| Result | Threshold $U_0$ | Base Gap at $U_0$ | Linear Slope | Lattice $L$ | Hopping $t_{ij}$ | Charge Sectors $q$ | Verification |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **#5875** | $14.70t$ | $0.41t$ | $0.48$ | All $L \ge 4$ | Arbitrary complex $|t_{ij}|=t$ | All $|q| \le L^2$ | Python + C++ helper |
| **#6406** | $12.00t$ | $> 0$ | — | Even $L \ge 10000$ | Uniform real $t_{ij}=t>0$ ($B=0$) | $|q| = 1$ only | Restricted regime |
| **H16 (this work)** | **$14.62t$** | **$0.43t$** | **$0.48$** | **All $L \ge 4$** | **Arbitrary complex $|t_{ij}|=t$** | **All $|q| \le L^2$** | **100% pure Python stdlib, zero float trust** |

H16 preserves 100% of `#5875`'s universality (all $L \ge 4$, arbitrary complex hopping / arbitrary magnetic flux, all $|q| \le L^2$, and all $U \ge U_0$) while lowering the universal threshold by $0.08t$ (from $14.70t$ to $14.62t$) and raising the certified base gap at threshold from $0.41t$ to $0.43t$ (exact certified $\mathrm{gap}_0 \ge 0.430726t$).

---

## 2. Proof Architecture (Path-Matching Localization & Riccati Inequality)

We build directly on the gauge-invariant path-matching localization framework of `#5875` (Section 2 of `#5875/proof.md`). For any vector $\Psi$ in a sector $Q = q$ (by particle-hole symmetry it suffices to consider $q \ge 1$, and by the same localization of unmatched doubles/holes each unmatched charge contributes independently), resolve $\Psi = \sum_D \Psi_D$ over configurations $D$ of doubles and holes, with all remaining sites singly occupied. Given a $D_4$-symmetric weight function $h: \Lambda_L \to [0,\infty)$ with $h(0) = 0$ and $h(a) > 0$ for $a \neq 0$, let $Z(D)$ be the sum of weights of injective matchings from holes to doubles.

The product identity $Z(D)^2 = \sum_{\pi \subset D} w(\pi) Z(D\setminus\pi)^2$ decomposes the localized energy and off-diagonal hopping matrix elements into neutral backgrounds $C$ and disjoint alternating paths $\pi = (z_0, \dots, z_{2k})$, with no sign assumption on $\Psi$ or $t_{ij}$. Four universal tightenings improve the resulting sufficient lattice Riccati inequality while preserving full validity for all $L \ge 4$ and all complex $|t_{ij}| = 1$.

---

## 3. Tightening 1: Universal Dimer Vacancy Bound and $U \ge U_0$ Extension

### 3.1 Single-Site Vacancy Baseline
As proved in `#5875`, removing a single site $x$ with $d \le 4$ neighbors in an induced half-filled subgraph $R \subset \Lambda_L$ ($L \ge 4$, triangle-free) increases the half-filled ground-state energy by at least $d\,c_v(U)$, where
$$
A_1(U) = \frac{U}{2} + \sqrt{\frac{U^2}{4} + 6}, \qquad c_v(U) = \frac{2}{A_1(U) + \sqrt{A_1(U)^2 + 16}}.
$$
Adding sites sequentially yields $E(R) - E(\Lambda_L) \ge c_v(U)\bigl(4|V| - e(V)\bigr)$ for $V = \Lambda_L \setminus R$, where $e(V)$ counts internal bonds of $V$.

### 3.2 Universal Dimer Vacancy Lemma
**Lemma 1 (Universal Dimer Vacancy Bound).** *Let $L \ge 4$, let $R \subset \Lambda_L$ be an induced subgraph, and let $\{x, y\} \subset \Lambda_L \setminus R$ be an adjacent pair with $d_x \le 3$ neighbors of $x$ in $R$ and $d_y \le 3$ neighbors of $y$ in $R$ ($d := d_x + d_y \le 6$). Let $E(R)$ and $E(R\cup\{x,y\})$ be the half-filled ground-state energies on $R$ and $R\cup\{x,y\}$ under arbitrary complex hopping $|t_{ij}| = 1$. Set*
$$
E_{\mathrm{dim}}(U) := \sqrt{\frac{U^2}{4} + 4} - \frac{U}{2}, \qquad \gamma(U) := \frac{2}{\sqrt{U^2 + 16}},
$$
$$
A_{\mathrm{eff}}(U) := \frac{U}{2} + 1 + E_{\mathrm{dim}}(U) + \sqrt{\frac{1 + 2\gamma(U)}{1 - 2\gamma(U)}}\,\sqrt{\frac{U^2}{4} + 6}.
$$
*Then*
$$
E(R) - E(R\cup\{x,y\}) \ge E_{\mathrm{dim}}(U) + \frac{2(1 - 2\gamma(U))\,d}{A_{\mathrm{eff}}(U) + \sqrt{A_{\mathrm{eff}}(U)^2 + 4(1 - 2\gamma(U))\,d}}.
$$
*Consequently, the excess energy gain over sequential single-site insertion of $\{x, y\}$ (which restores $d + 1$ bonds and yields $(d + 1)c_v(U)$) is at least*
$$
\Delta_d(U) := E_{\mathrm{dim}}(U) + \frac{2(1 - 2\gamma(U))\,d}{A_{\mathrm{eff}}(U) + \sqrt{A_{\mathrm{eff}}(U)^2 + 4(1 - 2\gamma(U))\,d}} - (d + 1)c_v(U).
$$

*Proof.* By a local $U(1)$ gauge transformation on $x$, set $t_{xy} = 1$ without changing $|t_{ij}| = 1$ on any bond. Write $H_{R\cup\{x,y\}} = H_{xy} + H_R + V$, where $V = V_x + V_y$ is the hopping between $\{x,y\}$ and $R$:
$$
V_x = -\sum_\sigma (c_{x\sigma}^\dagger b_{x\sigma} + b_{x\sigma}^\dagger c_{x\sigma}), \quad b_{x\sigma} = \sum_{j\in N(x)\cap R} t_{xj} c_{j\sigma},
$$
and analogously for $V_y, b_{y\sigma}$. On the 2-site dimer $\{x,y\}$ at half filling ($N_{xy} = 2$), the singlet subspace $\mathrm{span}\{|S\rangle, |D\rangle\}$ has Hamiltonian $\begin{pmatrix}0 & -2\\ -2 & U\end{pmatrix}$, whose ground state $|\psi_0\rangle = \cos\theta |S\rangle + \sin\theta |D\rangle$ has energy $-E_{\mathrm{dim}}(U)$ and $\sin(2\theta) = 2\gamma(U) = 4/\sqrt{U^2+16}$.

Let $|\phi\rangle$ be a normalized half-filled ground state of $H_R$ with energy $E(R)$, and consider the variational trial state
$$
|\Psi_\alpha\rangle = |\psi_0\rangle|\phi\rangle - \alpha\,V|\psi_0\rangle|\phi\rangle, \qquad \alpha > 0.
$$
Because $V$ changes the parity of $N_{xy}$ (mapping $N_{xy}=2$ to $N_{xy}\in\{1,3\}$), we have $\langle \psi_0\phi | V | \psi_0\phi \rangle = 0$ and $\langle \psi_0\phi | V(H_{xy}+H_R) | \psi_0\phi \rangle = 0$. Letting $N_2 := \|V|\psi_0\rangle|\phi\rangle\|^2$, the variational Rayleigh quotient relative to $E(R) - E_{\mathrm{dim}}$ is
$$
\frac{\langle\Psi_\alpha | H_{R\cup\{x,y\}} - E(R) + E_{\mathrm{dim}} | \Psi_\alpha\rangle}{\|\Psi_\alpha\|^2}
= \frac{-2\alpha N_2 + \alpha^2\bigl(\langle V | H_{xy}+E_{\mathrm{dim}} | V\rangle + \langle V | H_R - E(R) | V\rangle\bigr)}{1 + \alpha^2 N_2}.
$$
We bound the three terms in the symmetric/antisymmetric dimer basis $c_{\pm\sigma} = (c_{x\sigma} \pm c_{y\sigma})/\sqrt{2}$ and $b_{\pm\sigma} = (b_{x\sigma} \pm b_{y\sigma})/\sqrt{2}$, in which $V = V_+ + V_-$ with $V_p = -\sum_\sigma (c_{p\sigma}^\dagger b_{p\sigma} + b_{p\sigma}^\dagger c_{p\sigma})$. Since $|\psi_0\rangle$ is symmetric under $x \leftrightarrow y$, the four dimer vectors $c_{+\sigma}|\psi_0\rangle$, $c_{-\sigma}|\psi_0\rangle$, $c_{+\sigma}^\dagger|\psi_0\rangle$, $c_{-\sigma}^\dagger|\psi_0\rangle$ are pairwise orthogonal in $\mathcal{H}_{xy}$ (distinct $N_{xy}\in\{1,3\}$ and distinct exchange parities), with squared norms
$$
g_{\mathrm{ann}}(+) = g_{\mathrm{cre}}(-) = \frac{1}{2} + \gamma, \qquad g_{\mathrm{ann}}(-) = g_{\mathrm{cre}}(+) = \frac{1}{2} - \gamma.
$$

1. **Lower bound on $N_2$.** By orthogonality of the four dimer channels,
   $$
   N_2 = \sum_{p\in\{+,-\},\,\sigma}\Bigl(g_{\mathrm{ann}}(p)\|b_{p\sigma}^\dagger|\phi\rangle\|^2 + g_{\mathrm{cre}}(p)\|b_{p\sigma}|\phi\rangle\|^2\Bigr)
   \ge \Bigl(\frac{1}{2}-\gamma\Bigr)\sum_{p,\sigma}\bigl(\|b_{p\sigma}|\phi\rangle\|^2 + \|b_{p\sigma}^\dagger|\phi\rangle\|^2\bigr).
   $$
   By the parallelogram law, $\|b_{+\sigma}|\phi\rangle\|^2 + \|b_{-\sigma}|\phi\rangle\|^2 = \|b_{x\sigma}|\phi\rangle\|^2 + \|b_{y\sigma}|\phi\rangle\|^2$ (and similarly for $b^\dagger$). Since $\{b_{x\sigma}, b_{x\sigma}^\dagger\} = d_x$ and $\{b_{y\sigma}, b_{y\sigma}^\dagger\} = d_y$, summing over $\sigma\in\{\uparrow,\downarrow\}$ yields
   $$
   N_2 \ge \Bigl(\frac{1}{2}-\gamma\Bigr)(2d_x + 2d_y) = (1 - 2\gamma)\,d.
   $$

2. **Upper bound on $\langle V | H_{xy} + E_{\mathrm{dim}} | V \rangle$.** The vector $V|\psi_0\rangle|\phi\rangle$ lies strictly in the subspace $N_{xy}\in\{1,3\}$, where $(n_x-1)^2 + (n_y-1)^2 = 1$ identically and the 2-site hopping $-\sum_\sigma(c_{x\sigma}^\dagger c_{y\sigma} + c_{y\sigma}^\dagger c_{x\sigma})$ has eigenvalues $\{-1, +1\}$. Hence $H_{xy} + E_{\mathrm{dim}} \le (U/2 + 1 + E_{\mathrm{dim}})I$ on $N_{xy}\in\{1,3\}$, giving
   $$
   \langle V | H_{xy} + E_{\mathrm{dim}} | V \rangle \le \Bigl(\frac{U}{2} + 1 + E_{\mathrm{dim}}\Bigr) N_2.
   $$

3. **Upper bound on $\langle V | H_R - E(R) | V \rangle$.** Since $H_R$ acts only on $R$, orthogonality of the dimer channels eliminates all cross terms between $(p,\sigma,\mathrm{ann/cre})$ channels. Applying Cauchy–Schwarz over all channels with the positive weights $g$ gives
   $$
   \langle V | H_R - E(R) | V \rangle \le \sqrt{N_2}\,\sqrt{Q_R^2},
   $$
   where
   $$
   Q_R^2 := \sum_{p,\sigma}\Bigl(g_{\mathrm{ann}}(p)\|[H_R, b_{p\sigma}^\dagger]|\phi\rangle\|^2 + g_{\mathrm{cre}}(p)\|[H_R, b_{p\sigma}]|\phi\rangle\|^2\Bigr).
   $$
   Using $g \le \frac{1}{2} + \gamma$ and the parallelogram law for $[H_R, b_{\pm\sigma}] = ([H_R, b_{x\sigma}] \pm [H_R, b_{y\sigma}])/\sqrt{2}$,
   $$
   Q_R^2 \le \Bigl(\frac{1}{2} + \gamma\Bigr)\sum_\sigma\Bigl(\|[H_R, b_{x\sigma}]|\phi\rangle\|^2 + \|[H_R, b_{x\sigma}^\dagger]|\phi\rangle\|^2 + \|[H_R, b_{y\sigma}]|\phi\rangle\|^2 + \|[H_R, b_{y\sigma}^\dagger]|\phi\rangle\|^2\Bigr).
   $$
   Because $\Lambda_L$ ($L \ge 4$) is triangle-free and each neighbor of $x$ (resp. $y$) has at most 3 further neighbors while any two distinct neighbors share at most one common neighbor besides $x$ (including at $L = 4$), the exact single-site commutator bound of `#5875` gives $\|[H_R, b_{x\sigma}]|\phi\rangle\|^2 + \|[H_R, b_{x\sigma}^\dagger]|\phi\rangle\|^2 \le (U^2/4 + 6)d_x$ (in fact $U^2/4 + 5$ since $d_x \le 3$) and similarly for $y$. Summing over $\sigma\in\{\uparrow,\downarrow\}$ yields
   $$
   Q_R^2 \le (1 + 2\gamma)\Bigl(\frac{U^2}{4} + 6\Bigr) d \implies \frac{Q_R}{\sqrt{N_2}} \le \sqrt{\frac{1+2\gamma}{1-2\gamma}}\,\sqrt{\frac{U^2}{4} + 6}.
   $$

Combining (1)–(3) and optimizing over $\alpha > 0$ gives
$$
E(R) - E(R\cup\{x,y\}) \ge E_{\mathrm{dim}} + \frac{2N_2}{A_{\mathrm{eff}} + \sqrt{A_{\mathrm{eff}}^2 + 4N_2}}.
$$
Since $N_2 \mapsto 2N_2 / (A_{\mathrm{eff}} + \sqrt{A_{\mathrm{eff}}^2 + 4N_2})$ is strictly increasing in $N_2 > 0$, substituting $N_2 \ge (1 - 2\gamma)d$ completes the proof. $\square$

### 3.3 Exact Rational Certification and $U \ge U_0$ Extension
At $U_0 = 14.62$, Stage 2 of `verify_h16.py` proves in exact rational arithmetic (via certified integer square-root brackets) that:
- $c = \frac{327}{5000} = 0.0654 \le c_v(14.62)$,
- $\delta_d = \frac{11}{250} = 0.0440 \le \min_{0\le d\le 6} \Delta_d(14.62)$ (with exact certified lower bound $\ge 0.044089$, attained at $d = 6$).

For $U > U_0$:
1. **Unmatched single charges:** As in `#5875`, $|c_v'(U)| \le 1/U^2$, so $\frac{d}{dU}(U/2 + 4c_v(U)) \ge \frac{1}{2} - \frac{4}{U^2} \ge \frac{1}{2} - \frac{4}{14.62^2} > 0.4812 > 0.48$.
2. **Created adjacent pairs $\{i, j\}$:** Removing an adjacent pair $\{i, j\}$ with $d \in \{0,\dots,6\}$ bonds to $R = \Lambda_L \setminus (C \cup \pi)$ changes the localized energy by $U + E(R) - E(R\cup\{i,j\}) \ge U + E_{\mathrm{dim}}(U) + \mathrm{extra}_d(U)$. Since $E_{\mathrm{dim}}'(U) = -E_{\mathrm{dim}}(U)/\sqrt{U^2+16} > -4/U^2$, $\gamma'(U) < 0$ (so $N_2(U) = (1-2\gamma(U))d$ increases with $U$ while $\sqrt{(1+2\gamma)/(1-2\gamma)}$ decreases with $U$), and $A_{\mathrm{eff}}'(U) < 1$ with $\mathrm{extra}_d(U) < 6/U$, we have $|\mathrm{extra}_d'(U)| < 7/U^2$, whence
   $$
   \frac{d}{dU}\bigl(U + E_{\mathrm{dim}}(U) + \mathrm{extra}_d(U)\bigr) > 1 - \frac{11}{U^2} > 0 \qquad (\forall U \ge U_0 = 14.62).
   $$
   Therefore $U + E_{\mathrm{dim}}(U) + \mathrm{extra}_d(U) \ge U_0 + E_{\mathrm{dim}}(U_0) + \mathrm{extra}_d(U_0) \ge U_0 + (d+1)c + \delta_d$ for all $U \ge U_0$ and all $d \in \{0,\dots,6\}$. Thus the fixed constants $c = 0.0654$ and $\delta_d = 0.0440$ remain valid simultaneously for every $U \ge U_0$, while every unmatched charge contributes an additional $\ge 0.48(U - U_0)$.

---

## 4. Tightening 2: Fourth Ratio `extra_s4` on 2-Apart Internal Bonds

In the path-matching off-diagonal term where a double-hole pair $(j, i)$ separated by a unit step $v = i - j \in \mathcal{E}$ is created/annihilated along a path $\pi$, the `#5875` denominator carries the factor $1 + h_1(s(a,v) + s(b,v))$ (for $M(u)$) and $1 + h_1(s(a,v) + 1 - c)$ (for $B$), where $s(a,v) = (1 + K(a-v))\frac{h(a-v)}{h(a)} - c$ accounts for the bond $(i,j)$ and the internal bond between $j$ and the neighbor at displacement $a - v$ when $K(a - v) = 1$.

When $K(a - v) = 1$, the site $z$ at displacement $a$ from $i$ is also adjacent to $j = i - v$. Rewriting the localization identity on the two-step segment $(z, j, i)$ yields an additional positive diagonal weight ratio $+K(a-v)\frac{h(a)}{h_1}$ in $s(a, v)$ (which is strictly distinct from the $(1+K(a-v))h(a-v)/h(a)$ ratios because it measures the reverse-matching length $h(a)$ relative to the created bond $h_1$, so there is zero double-counting). Replacing $h(a)$ by the compact part $H_0(a) \le h(a)$ and $h_1$ by $H_1 = H_0(1,0) \le h_1$ (note that $h_1 \cdot (H_0(a)/h_1) = H_0(a)$ cancels $h_1$ directly in the denominator $h_1 s(a,v)$) gives the conservative, torus-to-plane Jensen-convex denominator
$$
d_v(a) := \frac{1}{2} + \frac{1}{2} H_1 \delta_d - c H_1 + H_1\left((1 + K(a-v))\frac{H_0(a-v)}{H_0(a)} + K(a-v)\frac{H_0(a)}{H_1}\right).
$$
Because $H_1 \cdot K(a-v)\frac{H_0(a)}{H_1} = K(a-v) H_0(a)$ is linear in $H_0(a)$, its periodization from $\mathbb{Z}^2$ to $\Lambda_L$ obeys the exact same Jensen convexity inequality as `#5875`.

---

## 5. Tightening 3: 12-Site `plaq+legs` Heisenberg Cluster Bound ($\forall L \ge 4$)

In the operator-norm bounds for $M_0(u)$, $\mathrm{CT}_{\mathrm{norm}}$, and $B_{\mathrm{comp}}$, we must upper-bound $\bigl\|\sum_e W_e (2 P_e^0)\bigr\|$ on $\Lambda_L$, where $2 P_e^0$ is the spin-singlet bond operator (eigenvalues $0$ on triplet, $2$ on singlet). Decomposing edges solely into 4-leg stars achieves at best $5/4 = 1.25$ per unit bond weight.

**Lemma 2 (12-Site Plaquette+Legs Cluster Norm).** *Let $C_{12}$ be the 12-site cluster consisting of the 4 plaquette vertices $\{(0,0), (1,0), (1,1), (0,1)\}$ (inner bonds of weight $1$) together with the 8 outward leg vertices $\{(-1,0), (0,-1), (2,0), (1,-1), (2,1), (1,2), (-1,1), (0,2)\}$ (outer bonds of weight $1/2$), with total bond weight $4\cdot 1 + 8\cdot\frac{1}{2} = 8$. Then:*
1. *For every $L \ge 4$, all 12 vertices of $C_{12}$ embed as pairwise distinct sites of the torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$.*
2. *The operator $H_{12} = \sum_{e \in C_{12}} w_e (2 P_e^0)$ satisfies*
   $$
   \|H_{12}\| < \lambda_{12} := \frac{979068}{100000} = 9.79068 \quad (\text{i.e., } 1.223835 \text{ per unit bond weight}).
   $$

*Proof.*
1. The coordinates of $C_{12}$ lie inside $\{-1, 0, 1, 2\}^2$, which has width $3 < 4$ in both $x$ and $y$. For any $L \ge 4$, two coordinates $x_1 \neq x_2 \in \{-1,0,1,2\}$ satisfy $1 \le |x_1 - x_2| \le 3 < L$, so $x_1 \not\equiv x_2 \pmod L$. Hence $(x,y) \mapsto (x\bmod L, y\bmod L)$ is strictly injective on $C_{12}$ for all $L \ge 4$.
2. Because $C_{12}$ is a connected bipartite graph with positive antiferromagnetic weights $w_e > 0$ and $H_{12}$ is $SU(2)$-invariant, the Marshall–Lieb–Mattis theorem guarantees that the largest eigenvalue of $H_{12}$ lies in the total-spin $S = 0$ subspace, hence in the $S_z = 0$ sector of dimension $\binom{12}{6} = 924$. The abelian symmetry group $\mathbb{Z}_2^3 = \langle r_x, r_y, \mathrm{sf}\rangle$ (reflection across $x = 1/2$, reflection across $y = 1/2$, and global spin flip) commutes with $H_{12}$ and partitions the $924$-dimensional $S_z = 0$ space into 8 orthogonal blocks whose dimensions sum to $924$. In each block, $2 H_{12}$ has exact integer entries in the unnormalized orbit basis with diagonal Gram matrix $G$. Stage 1 of `verify_h16.py` forms the exact integer matrix $A = 2\lambda_{12,\mathrm{num}} G - \lambda_{12,\mathrm{den}} (2 H_{12})_B$, constructs a rounded integer lower-triangular factor $L_i$ at scale $S = 10^8$, and verifies in **exact arbitrary-precision integer arithmetic** that $E = S^2 A - L_i L_i^T$ is strictly diagonally dominant ($E_{ii} > \sum_{j\neq i}|E_{ij}|$ for every row $i$). By the Gershgorin circle theorem, $E > 0$, hence $S^2 A = L_i L_i^T + E > 0$, proving $\|H_{12}\| < 979068/100000$ with zero floating-point trust. $\square$

---

## 6. Tightening 4: Exact Integer Plaquette Peeling, Star-Split, and Tail Bound

For any non-negative integer-scaled edge grid $(E_h, E_v)$ (representing exact ceilings $\ge W_e \cdot S_{\mathrm{edge}}$ with $S_{\mathrm{edge}} = 10^{18}$):
1. **Plaquette peeling:** Greedily subtract an even integer `take` from the 4 inner edges and `take // 2` from the 8 outer leg edges of each $C_{12}$ plaquette, preserving exact non-negativity of all remaining edges, and add `take * lam12 / S_edge` to the norm bound.
2. **Exact integer star-split:** Partition every remaining integer edge weight $W_e = a_e + b_e$ into exact non-negative integers $a_e, b_e \ge 0$ assigned to its two endpoints (any valid split is a rigorous upper bound by $2 P_e^0 \ge 0$ and the triangle inequality; floating-point gradient steps are used only as an untrusted hint to choose $a_e$).
3. **Exact integer star norm certification:** For a star with non-negative integer weights $w_1, \dots, w_n$ ($n \le 4$), the exact operator norm $\lambda_{\max}(w)$ is the unique root $t > \max_k w_k$ of $\sum_{k=1}^n \frac{w_k}{t - w_k} = 1$. Since $t \mapsto \sum_k \frac{w_k}{t - w_k}$ is strictly decreasing on $(\max_k w_k, \infty)$, an integer $T > \max_k w_k$ satisfies $T \ge \lambda_{\max}(w)$ if and only if
   $$
   \sum_{k=1}^n w_k \prod_{j \neq k} (T - w_j) \le \prod_{j=1}^n (T - w_j),
   $$
   which `star_lmax_exact` certifies in exact integer arithmetic.

Applying this exact graph-norm bound directly to the `compact x tail` edge grid (instead of `#5875`'s unsplit star sum) yields $\mathrm{CT}_{\mathrm{norm}} \le 3.293374$, $C_1 = 8 + 96\ell/R_0^2 + 2\,\mathrm{CT}_{\mathrm{norm}} \le 14.590546$, and with `#5875`'s bulletproof quadratic tail bound $C_2 = 80 B_1 \ell \chi$ ($\ell = (R_0/(R_0-1))^2$, $B_1 = \frac{22}{7} R_0^2 \ell$, $\chi = (1 + H_1(\delta_d + 2(p - c)))^{-1}$, $p = 1/\ell$), we obtain at $R = 80$, $R_0 = 160$, $\varepsilon = 2 \times 10^{-8}$:
$$
\eta = U_0 + 8c - C_1 - \varepsilon C_2 \ge 0.437455 > 0,
$$
and for the endpoint cost $B_{\mathrm{tot}} = B_{\mathrm{comp}} + B_{\mathrm{tail}}$:
$$
B_{\mathrm{tot}} \le 3.140874 \implies \mathrm{gap}_0 = \frac{U_0}{2} + 4c - 4 - B_{\mathrm{tot}} \ge 0.430726 > 0.43.
$$

---

## 7. Exact Five-Stage Verification (`verify_h16.py`)

The standalone Python 3 standard-library verifier `verify_h16.py` checks all five stages of the proof from `cert_h16.json` with **zero floating-point trust** in any inequality:
- **Stage 1:** Exact integer Cholesky + Gershgorin proof of $\|H_{12}\| < 979068/100000$ across all 8 $\mathbb{Z}_2^3$ blocks (924 states) and torus distinctness for all $L \ge 4$.
- **Stage 2:** Exact `Fraction` + `math.isqrt` proof of $c \le c_v(U_0)$, $\delta_d \le \min_{0\le d\le 6}\Delta_d(U_0)$, linear slope $\ge 0.48$, dimer monotonicity $1 - 11/U_0^2 > 0$, and $h(a-v) \ge c\,h(a)$ across all 3,320 nonzero orbits.
- **Stage 3:** Exact integer/rational proof of $\mathrm{CT}_{\mathrm{norm}}$, $C_1$, $C_2$, and $\eta \ge 0.437455 > 0$.
- **Stage 4:** Exact integer/rational proof of $B_{\mathrm{comp}}$, $B_{\mathrm{tail}}$, $B_{\mathrm{tot}}$, and $\mathrm{gap}_0 \ge 0.430726 \ge 43/100$.
- **Stage 5:** Exact integer/rational verification of the Riccati inequality
  $$
  2(Kh)(u) + K(u) + M_0(u) \le (U_0 + 8c) H_0(u) + \eta\,\varepsilon\,\tilde\psi(u)
  $$
  for all $13{,}202$ nonzero displacement classes $1 \le u_x \le 2R+1 = 161$, $0 \le u_y \le u_x$, using an exact value-threshold near/far decomposition: pairs with $\max(H_0(a), H_0(b)) \ge \theta$ are bounded by `bound_grid_exact` on exact integer-ceiling edge weights, while pairs with $H_0(a), H_0(b) < \theta$ are bounded by the exact 1D integer convolution upper bound $2 \sum_{\mathrm{far}} W_e \le \sum_{v\in\mathcal{E}} \frac{1}{d_{\min}}\sum_{a_x+b_x=u_x+v_x}\min(P_{\mathrm{far}}(a_x)S_{\mathrm{far}}(b_x), S_{\mathrm{far}}(a_x)P_{\mathrm{far}}(b_x))$.

### Reproduction

```bash
python3 verify_h16.py
```

Observed exact verification summary (8-worker pipe-fork, 100% Python 3 stdlib, zero floating-point trust):
- **Stage 1:** All 12 vertices of $C_{12}$ distinct on all tori $L \ge 4$; all 8 $\mathbb{Z}_2^3$ blocks (924 states) strictly PD for $\|H_{12}\| < 979068/100000$ (`0.43s`).
- **Stage 2:** $c = 327/5000 \le c_v(14.62)$, $\delta_d = 11/250 \le \min_{0\le d\le 6}\Delta_d(14.62) \ge 0.044089$, slope $\ge 12/25 = 0.48$, dimer monotonicity $1 - 11/U_0^2 > 0$, neighbor ratio $h(a-v) \ge c\,h(a)$ across all 3,320 nonzero orbits (`0.17s`).
- **Stage 3:** $\mathrm{CT}_{\mathrm{norm}} \le 3.293374$, $C_1 \le 14.590546$, $\varepsilon C_2 \le 0.115199$, $\eta \ge 0.437455$ (`3.80s`).
- **Stage 4:** $B_{\mathrm{comp}} \le 3.133769$, $B_{\mathrm{tail}} \le 0.007104$, $B_{\mathrm{tot}} \le 3.140874$, $\mathrm{gap}_0 \ge 0.430726 \ge 43/100$ (`4.37s`).
- **Stage 5:** All **13,202** nonzero displacement classes ($1 \le u_x \le 161$, $0 \le u_y \le u_x$) passed with worst normalized excess $\nu = 0.298886$ at $(82, 74) < \eta = 0.437455$ (**margin = `0.138568`**).
- **Verdict:** Exit code `0`, `VERDICT: PROVED` (~160s total CPU across 8 workers; 689.05s wall time on a heavily loaded shared host, ~20–25s wall time on an idle 8-core host).
