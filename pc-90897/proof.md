# PC-90897: Exact Algebraic, Spectral, Stiffness-Twist, and Non-Stoquasticity Theorems for the Square-Lattice Spin-1/2 Antiferromagnet with Ring Exchange

**Target problem:** Physics Commons [PC-90897](https://github.com/OpenRSI-Foundation/physics-commons/issues/7785) (*How much does the ring exchange of La$_2$CuO$_4$ reduce the spin-wave velocity and the spin stiffness of the square-lattice antiferromagnet?*).

**Status:** Rigorous **Partial progress**. We prove five unconditional mathematical-physics theorems (Theorems 1–5) and an Exact Conditional Reduction Theorem (Theorem 6), all accompanied by an independent pure-stdlib exact rational certificate verifier (`verify_certificate.py`: 18/18 positive certificates and 12/12 adversarial negative controls, zero floating-point pass/fail checks). We do **not** claim an unconditional 2% thermodynamic-limit determination of $c$, $\rho_s$, or $m$ at coupling sets A, B, or C.

---

## 0. Model and Benchmark Coupling Sets

Let $\Lambda = \mathbb{Z}^2$ be the infinite square lattice with spacing $a = 1$, with spin-$1/2$ operators $\mathbf{S}_i = (S_i^x, S_i^y, S_i^z)$ at each site $i \in \Lambda$ ($\mathbf{S}_i^2 = S(S+1) = 3/4$). The PC-90897 Hamiltonian is
$$H = J \sum_{\langle ij \rangle} \mathbf{S}_i \cdot \mathbf{S}_j + J' \sum_{\langle ij \rangle_2} \mathbf{S}_i \cdot \mathbf{S}_j + J'' \sum_{\langle ij \rangle_3} \mathbf{S}_i \cdot \mathbf{S}_j + J_c \sum_{\square} \mathcal{R}_\square,$$
where the first three sums run once over each unordered pair at Euclidean distance $1$, $\sqrt{2}$, and $2$, respectively, and the fourth sum runs once over each elementary $2 \times 2$ square plaquette $\square = (1, 2, 3, 4)$ with corners ordered clockwise:
$$\mathcal{R}_\square = (\mathbf{S}_1 \cdot \mathbf{S}_2)(\mathbf{S}_3 \cdot \mathbf{S}_4) + (\mathbf{S}_1 \cdot \mathbf{S}_4)(\mathbf{S}_2 \cdot \mathbf{S}_3) - (\mathbf{S}_1 \cdot \mathbf{S}_3)(\mathbf{S}_2 \cdot \mathbf{S}_4).$$
With $J = 1$, the nearest-neighbour benchmark (NN) and the three target coupling sets are exact rationals:

| Set | $J$ | $J'$ | $J''$ | $J_c$ |
|---|---:|---:|---:|---:|
| NN | $1$ | $0$ | $0$ | $0$ |
| A | $1$ | $11/1000$ | $11/1000$ | $22/100$ |
| B | $1$ | $21/1000$ | $21/1000$ | $42/100$ |
| C | $1$ | $1/10$ | $4/100$ | $41/100$ |

---

## Theorem 1 (Exact Cyclic-Permutation Decomposition, Plaquette Spectrum, and Classical Néel Stability)

### Statement
Let $\mathcal{H}_\square = (\mathbb{C}^2)^{\otimes 4}$ be the 16-dimensional Hilbert space of one elementary plaquette $\square = (1, 2, 3, 4)$, let $P_{1234}$ be the clockwise cyclic permutation $P_{1234} |s_1 s_2 s_3 s_4\rangle = |s_4 s_1 s_2 s_3\rangle$, and let
$$E_\square = \mathbf{S}_1\cdot\mathbf{S}_2 + \mathbf{S}_2\cdot\mathbf{S}_3 + \mathbf{S}_3\cdot\mathbf{S}_4 + \mathbf{S}_4\cdot\mathbf{S}_1, \qquad D_\square = \mathbf{S}_1\cdot\mathbf{S}_3 + \mathbf{S}_2\cdot\mathbf{S}_4.$$

1. **(Exact $S=1/2$ Operator Identity)** On $\mathcal{H}_\square$,
   $$P_{1234} + P_{1234}^{-1} = \frac{1}{4} I + E_\square + D_\square + 4\,\mathcal{R}_\square,$$
   equivalently $\mathcal{R}_\square = \frac{1}{4}(P_{1234} + P_{1234}^{-1}) - \frac{1}{16}I - \frac{1}{4}(E_\square + D_\square)$.
2. **(Exact Simultaneous Plaquette Spectrum)** The four operators $E_\square$, $D_\square$, $\mathcal{R}_\square$, and $P_{1234} + P_{1234}^{-1}$ commute pairwise and are simultaneously diagonalized by the coupled-spin basis $|S_{\mathrm{tot}}, M; (S_{13}, S_{24})\rangle$, with exact rational eigenvalues:

   | Sector $(S_{\mathrm{tot}}, (S_{13}, S_{24}))$ | Degeneracy | $E_\square$ | $D_\square$ | $\mathcal{R}_\square$ | $P_{1234}+P_{1234}^{-1}$ |
   |---|---:|---:|---:|---:|---:|
   | $(0, (0,0))$ | $1$ | $0$ | $-3/2$ | $-3/16$ | $-2$ |
   | $(0, (1,1))$ | $1$ | $-2$ | $1/2$ | $13/16$ | $+2$ |
   | $(1, (1,1))$ | $3$ | $-1$ | $1/2$ | $-7/16$ | $-2$ |
   | $(1, (1,0))$ | $3$ | $0$ | $-1/2$ | $1/16$ | $0$ |
   | $(1, (0,1))$ | $3$ | $0$ | $-1/2$ | $1/16$ | $0$ |
   | $(2, (1,1))$ | $5$ | $+1$ | $1/2$ | $1/16$ | $+2$ |

3. **(Classical Planar-Twist Invariance of $\mathcal{R}_\square$ and Exact Classical Constants)** For classical spins of length $S = 1/2$:
   - The classical Néel energy per site is $e_{\mathrm{cl}}(\text{Néel}) = -\frac{1}{2}(J - J' - J'') + \frac{1}{16}J_c$, strictly below the columnar stripe energy $e_{\mathrm{cl}}(\text{stripe}) = -\frac{1}{2}J' + \frac{1}{2}J'' + \frac{1}{16}J_c$ (gap $\frac{1}{2}(J - 2J') > 0$) and the ferromagnetic energy $e_{\mathrm{cl}}(\text{FM}) = \frac{1}{2}(J + J' + J'') + \frac{1}{16}J_c$ (gap $J > 0$) whenever $J > 2J'$.
   - Under a uniform planar spin twist $\mathbf{S}_{(x,y)} = (-1)^{x+y} S(\cos(\theta x)\hat{\mathbf{e}}_z + \sin(\theta x)\hat{\mathbf{e}}_x)$ of arbitrary angle $\theta \in \mathbb{R}$,
     $$\mathcal{R}_\square(\theta) = (-S^2 \cos\theta)^2 + (-S^2)^2 - (S^2 \cos\theta)^2 \equiv S^4 = \frac{1}{16}$$
     is **identically independent of $\theta$**. Consequently, the classical spin stiffness is **completely independent of $J_c$**:
     $$\rho_{s,\mathrm{cl}} = \frac{1}{4} D, \qquad D := J - 2J' - 4J''.$$
   - Under a uniform transverse canting angle $\phi$ toward $\hat{\mathbf{e}}_x$, $\mathcal{R}_\square(\phi) = S^4(2\cos^2(2\phi) - 1) = S^4\cos(4\phi) = S^4(1 - 8\phi^2 + O(\phi^4))$, giving the exact classical transverse susceptibility and classical spin-wave velocity squared:
     $$\chi_{\perp,\mathrm{cl}}^{-1} = 8 b_0, \qquad b_0 := J - \frac{1}{2}J_c, \qquad c_{\mathrm{cl}}^2 = \frac{\rho_{s,\mathrm{cl}}}{\chi_{\perp,\mathrm{cl}}} = 2 b_0 D.$$
   - Local classical Néel stability holds if and only if $b_0 > 0$ ($J_c < 2J$) and $D > 0$ ($2J' + 4J'' < J$). All four benchmark sets NN, A, B, C lie strictly inside this domain:
     - **NN:** $b_0 = 1$, $D = 1$, $\rho_{s,\mathrm{cl}} = 1/4$, $c_{\mathrm{cl}}^2 = 2$, $e_{\mathrm{cl}} = -1/2$.
     - **Set A:** $b_0 = 89/100$, $D = 467/500$, $\rho_{s,\mathrm{cl}} = 467/2000$, $c_{\mathrm{cl}}^2 = 41563/25000$, $e_{\mathrm{cl}} = -1901/4000$.
     - **Set B:** $b_0 = 79/100$, $D = 437/500$, $\rho_{s,\mathrm{cl}} = 437/2000$, $c_{\mathrm{cl}}^2 = 34523/25000$, $e_{\mathrm{cl}} = -1811/4000$.
     - **Set C:** $b_0 = 159/200$, $D = 16/25$, $\rho_{s,\mathrm{cl}} = 4/25$, $c_{\mathrm{cl}}^2 = 636/625$, $e_{\mathrm{cl}} = -647/1600$.

### Proof
For (1), using $P_{ij} = \frac{1}{2} + 2\mathbf{S}_i\cdot\mathbf{S}_j$ on spin-$1/2$ sites and $P_{1234} = P_{12} P_{23} P_{34}$, expanding the product and symmetrizing with $P_{1234}^{-1} = P_{34} P_{23} P_{12}$ cancels all odd triple-spin terms $(\mathbf{S}_a \times \mathbf{S}_b)\cdot\mathbf{S}_c$, leaving $\frac{1}{4}I + \sum_{a<b}\mathbf{S}_a\cdot\mathbf{S}_b + 4\mathcal{R}_\square$. The exact $16 \times 16$ matrix identity over $\mathbb{Q}$ is verified in `P01`.

For (2), note that $E_\square + D_\square = \frac{1}{2}(\mathbf{S}_{\mathrm{tot}}^2 - 3)$ and $D_\square = \frac{1}{2}(\mathbf{S}_{13}^2 + \mathbf{S}_{24}^2 - 3)$, so $E_\square$ and $D_\square$ are diagonal in the coupled basis $|S_{\mathrm{tot}}, M; (S_{13}, S_{24})\rangle$. Under $P_{1234}$, the diagonal pairs $(1,3)$ and $(2,4)$ are exchanged, and the clockwise 4-cycle squares to swapping $(1\leftrightarrow 3)$ and $(2\leftrightarrow 4)$, whose eigenvalue on $(S_{13}, S_{24})$ is $(-1)^{1-S_{13}}(-1)^{1-S_{24}}$. In the six sectors of total dimension $1+1+3+3+3+5 = 16$, exact action on explicit orthogonal integer representatives verifies every eigenvalue and trace (`P02`).

For (3), in the Néel state $\mathbf{S}_r = (-1)^{x+y} S\hat{\mathbf{e}}_z$, each site has 2 NN bonds ($-S^2$), 2 NNN bonds ($+S^2$), 2 NNNN bonds ($+S^2$), and 1 plaquette ($\mathcal{R}_\square = S^4$), giving $e_{\mathrm{cl}}(\text{Néel}) = -\frac{1}{2}(J - J' - J'') + \frac{1}{16}J_c$. In the columnar stripe state $\mathbf{S}_r = (-1)^x S\hat{\mathbf{e}}_z$, horizontal and vertical NN bonds cancel, diagonal NNN bonds are $-S^2$, distance-2 NNNN bonds are $+S^2$, and $\mathcal{R}_\square = (-S^2)^2 + (S^2)^2 - (-S^2)^2 = S^4$, giving $e_{\mathrm{cl}}(\text{stripe}) - e_{\mathrm{cl}}(\text{Néel}) = \frac{1}{2}(J - 2J')$. Under the planar twist along $x$, horizontal edges $(1,2)$ and $(3,4)$ carry $\Delta x = \pm 1$ (dot product $-S^2\cos\theta$), vertical edges $(2,3)$ and $(4,1)$ carry $\Delta x = 0$ (dot product $-S^2$), and diagonals $(1,3)$ and $(2,4)$ carry $\Delta x = \pm 1$ (dot product $+S^2\cos\theta$), so $\mathcal{R}_\square(\theta) = S^4(\cos^2\theta + 1 - \cos^2\theta) \equiv S^4$. Differentiating the bilinear energy twice at $\theta = 0$ gives $\rho_{s,\mathrm{cl}} = S^2(J - 2J' - 4J'') = \frac{1}{4}D$. Under uniform canting by $\phi$, every NN bond is $-S^2\cos(2\phi)$ while NNN and NNNN bonds remain $+S^2$, so $\mathcal{R}_\square(\phi) = S^4(2\cos^2(2\phi) - 1) = S^4\cos(4\phi)$, giving $e(\phi) - e(0) = 4S^2(J - 2S^2 J_c)\phi^2 - h S\phi + O(\phi^4)$ and $\chi_{\perp,\mathrm{cl}}^{-1} = 8(J - \frac{1}{2}J_c) = 8b_0$. Verified in `P03`–`P04`. $\square$

*Physical significance:* At the classical and linear spin-wave level, pure ring exchange $J_c > 0$ reduces the spin-wave velocity $c$ **solely** by enhancing the transverse susceptibility $\chi_{\perp,\mathrm{cl}}$ (softening the canting stiffness $b_0 = J - J_c/2$), while leaving the bare spin stiffness $\rho_{s,\mathrm{cl}} = \frac{1}{4}D$ completely unchanged. Any modification of $\rho_s$ by $J_c$ is purely a quantum effect (quantified in Theorem 4).

---

## Theorem 2 (Exact LSWT Dispersion, Zone-Boundary Ratio, and Necessary & Sufficient Global Brillouin-Zone Stability)

### Statement
At $S = 1/2$, with $b_0 = J - \frac{1}{2}J_c$, $d_2 = J' - \frac{1}{4}J_c$, and $D = J - 2J' - 4J'' = b_0 - 2d_2 - 4J''$, the linear spin-wave (Holstein–Primakoff / Bogoliubov) dispersion on the Brillouin zone $\mathbf{k} = (k_x, k_y) \in [-\pi, \pi]^2$ is
$$\omega_{\mathbf{k}} = 2\sqrt{a_{\mathbf{k}}^2 - b_{\mathbf{k}}^2}, \qquad a_{\mathbf{k}} = b_0 - d_2(1 - \gamma_{2,\mathbf{k}}) - J''(1 - \gamma_{3,\mathbf{k}}), \qquad b_{\mathbf{k}} = b_0 \gamma_{1,\mathbf{k}},$$
where $\gamma_{1,\mathbf{k}} = \frac{1}{2}(\cos k_x + \cos k_y)$, $\gamma_{2,\mathbf{k}} = \cos k_x \cos k_y$, $\gamma_{3,\mathbf{k}} = \frac{1}{2}(\cos 2k_x + \cos 2k_y)$.

1. **(Exact Zone-Boundary Dispersion Ratio)** At the two La$_2$CuO$_4$ zone-boundary momenta $(0,\pi)$ and $(\pi/2,\pi/2)$, $b_{\mathbf{k}} = 0$ and
   $$\omega_{(0,\pi)} = 2(J - 2J'), \qquad \omega_{(\pi/2,\pi/2)} = 2\Big(J - J' - 2J'' - \frac{1}{4}J_c\Big),$$
   $$\omega_{(0,\pi)} - \omega_{(\pi/2,\pi/2)} = \frac{1}{2}J_c + 4J'' - 2J', \qquad \frac{\omega_{(0,\pi)}}{\omega_{(\pi/2,\pi/2)}} = \frac{J - 2J'}{J - J' - 2J'' - \frac{1}{4}J_c}.$$
   In particular, $\omega_{(0,\pi)}$ is **independent of $J_c$ and $J''$**, and the exact rational zone-boundary ratios are:
   - **NN:** $1$, **Set A:** $163/152 \approx 1.072368$, **Set B:** $479/416 \approx 1.151442$, **Set C:** $320/287 \approx 1.114983$.
2. **(Necessary and Sufficient Global Brillouin-Zone Stability)** For any $J'' \ge 0$, we have $\omega_{\mathbf{k}}^2 > 0$ for all $\mathbf{k} \in [-\pi,\pi]^2 \setminus \{(0,0), (\pi,\pi)\}$ **if and only if** $b_0 > 0$ and $D > 0$. Moreover, with $u = 1 - \cos k_x \in [0,2]$, $v = 1 - \cos k_y \in [0,2]$, and $s = u + v \in [0,4]$,
   $$\omega_{\mathbf{k}}^2 \ge \min(D, b_0)^2\, s(4 - s) \qquad \forall\, \mathbf{k} \in [-\pi, \pi]^2,$$
   with equality if and only if $\mathbf{k} \in \{(0,0), (\pi,\pi)\}$.
3. **(Exact LSWT Ratios & Rescaled Linear Estimates)** The exact LSWT velocity and stiffness ratios to NN are $c_{\mathrm{LSWT}}/c_{\mathrm{LSWT}}(\text{NN}) = \sqrt{b_0 D}$ and $\rho_{s,\mathrm{LSWT}}/\rho_{s,\mathrm{LSWT}}(\text{NN}) = D$. Scaling by the QMC NN values $c_{\mathrm{NN}} = 3317/2000 = 1.6585$ and $\rho_{s,\mathrm{NN}} = 113/625 = 0.1808$ yields exact rational $\rho_{s,\mathrm{lin}} = \rho_{s,\mathrm{NN}} D$ and exact $10^{-11}$-certified enclosures for $c_{\mathrm{lin}} = c_{\mathrm{NN}}\sqrt{b_0 D}$, including the exact Set A separation from the decision threshold $59/40 = 1.475$:
   $$c_{\mathrm{lin}}(A)^2 - \left(\frac{59}{40}\right)^2 = \frac{22171450307}{200000000000} > 0 \implies c_{\mathrm{lin}}(A) \in [1.51211160669, 1.51211160670] > 1.475.$$

### Proof
Part (1) follows by direct evaluation of $\gamma_1, \gamma_2, \gamma_3$ at $(0,\pi)$ ($0, -1, +1$) and $(\pi/2,\pi/2)$ ($0, 0, -1$), noting $b_0 - 2d_2 = (J - \frac{1}{2}J_c) - 2(J' - \frac{1}{4}J_c) = J - 2J'$ (`P05`).

For (2), substitute $\cos k_x = 1 - u$, $\cos k_y = 1 - v$, $s = u + v \in [0, 4]$, $p = uv \in [0, s^2/4]$. Then $1 - \gamma_1 = s/2$, $1 - \gamma_2 = s - p$, and $1 - \gamma_3 = \sin^2 k_x + \sin^2 k_y = u(2-u) + v(2-v) = 2s - (u^2 + v^2) = 2s - s^2 + 2p$. Hence
$$a_{\mathbf{k}} - b_{\mathbf{k}} = \Big(\frac{b_0}{2} - d_2 - 2J''\Big) s + J'' s^2 + (d_2 - 2J'') p = \frac{D}{2} s + J'' s^2 + (d_2 - 2J'') p.$$
- **Necessity:** Expanding around $\mathbf{k} = 0$ gives $a_{\mathbf{k}} - b_{\mathbf{k}} = \frac{1}{4}D|\mathbf{k}|^2 + O(|\mathbf{k}|^4)$ and $a_{\mathbf{k}} + b_{\mathbf{k}} = 2b_0 + O(|\mathbf{k}|^2)$, so $a_{\mathbf{k}} > |b_{\mathbf{k}}|$ near $0$ requires $b_0 > 0$ and $D > 0$.
- **Sufficiency ($J'' \ge 0$):**
  - If $d_2 - 2J'' \le 0$ (which holds for NN, A, B, C), using $p \le s^2/4$ and $b_0 - D = 2d_2 + 4J''$ yields the exact convex combination
    $$a_{\mathbf{k}} - b_{\mathbf{k}} \ge \frac{D}{2} s + \frac{d_2 + 2J''}{4} s^2 = s\left[\frac{D}{2}\left(1 - \frac{s}{4}\right) + \frac{b_0}{2}\cdot\frac{s}{4}\right] \ge \min\!\Big(\frac{D}{2}, \frac{b_0}{2}\Big) s.$$
  - If $d_2 - 2J'' > 0$, using $p \ge 0$ and $J'' \ge 0$ yields $a_{\mathbf{k}} - b_{\mathbf{k}} \ge \frac{D}{2} s \ge \min(\frac{D}{2}, \frac{b_0}{2}) s$.
  - Shifting $\mathbf{k} \mapsto \mathbf{k} + (\pi,\pi)$ maps $(u,v) \mapsto (2-u, 2-v)$, $s \mapsto 4-s$, $a_{\mathbf{k}} \mapsto a_{\mathbf{k}}$, and $b_{\mathbf{k}} \mapsto -b_{\mathbf{k}}$, so $a_{\mathbf{k}} + b_{\mathbf{k}} = a_{\mathbf{k}+(\pi,\pi)} - b_{\mathbf{k}+(\pi,\pi)} \ge \min(\frac{D}{2}, \frac{b_0}{2})(4 - s)$. Multiplying gives $\omega_{\mathbf{k}}^2 = 4(a_{\mathbf{k}} - b_{\mathbf{k}})(a_{\mathbf{k}} + b_{\mathbf{k}}) \ge \min(D, b_0)^2 s(4 - s)$, vanishing only at $s \in \{0, 4\}$. Verified in `P06`.

Part (3) follows by exact integer square-root enclosures (`math.isqrt`, `P07`). $\square$

---

## Theorem 3 (Exact Plaquette Singlet–Triplet Crossing, Optimized Anderson Lower Bounds, and Variational Upper Bounds on $e_0$)

### Statement
Let $e_0 = \lim_{N\to\infty} E_0(N)/N$ be the infinite-lattice ground-state energy per site of $H$.

1. **(Exact Single-Plaquette Anderson Singlet–Triplet Crossing)** For the elementary Anderson plaquette operator $h_\square = \frac{J}{2} E_\square + J' D_\square + J_c \mathcal{R}_\square$,
   $$E_{S=0,(1,1)}(h_\square) - E_{S=1,(1,1)}(h_\square) = -\frac{1}{2}J + \frac{5}{4} J_c,$$
   which vanishes **if and only if** $J_c = \frac{2}{5} J = 0.40\,J$. Consequently, the Anderson plaquette ground state is the Néel singlet $(0, (1,1))$ at NN and **Set A** ($J_c = 0.22 < 0.40$), whereas it crosses into the **triplet** sector $(1, (1,1))$ at **Set B** ($J_c = 0.42 > 0.40$, lower by $1/40\,J$) and **Set C** ($J_c = 0.41 > 0.40$, lower by $1/80\,J$).
2. **(Exact $\alpha$-Split Anderson Lower Bound)** For every $\alpha \in [0, 1]$, the infinite-lattice Hamiltonian admits the exact bond-conserving decomposition
   $$H = \sum_{\square} h_\square(\alpha) + \sum_{\ell \in \mathcal{L}_3} h_{\mathrm{line}}(\alpha),$$
   where $\mathcal{L}_3$ is the set of all horizontal and vertical 3-site open chains (2 per site), $h_\square(\alpha) = \frac{(1-\alpha)J}{2} E_\square + J' D_\square + J_c \mathcal{R}_\square$, and $h_{\mathrm{line}}(\alpha) = \frac{\alpha J}{2}(\mathbf{S}_1\cdot\mathbf{S}_2 + \mathbf{S}_2\cdot\mathbf{S}_3) + J'' \mathbf{S}_1\cdot\mathbf{S}_3$. Evaluating at the exact 3-site-chain crossing point $\alpha^* = 2J''/J$ yields the unconditional thermodynamic-limit lower bounds:
   $$e_0 \ge e_{\mathrm{LB}}(\alpha^*) = \lambda_{\min}\big(h_\square(\alpha^*)\big) - \frac{3}{2} J'',$$
   strictly improving the naive bound $\lambda_{\min}(h_\square(0)) - \frac{3}{2}J''$ whenever $J'' > 0$:
   - **NN:** $e_0 \ge -1$,
   - **Set A** ($\alpha^* = 11/500$): $e_0 \ge -3241/4000 = -0.810250$,
   - **Set B** ($\alpha^* = 21/500$): $e_0 \ge -547/800 = -0.683750$,
   - **Set C** ($\alpha^* = 2/25$): $e_0 \ge -1039/1600 = -0.649375$.
3. **(Exact Variational Upper Bounds)** Three explicit product trial states yield exact rational upper bounds on $e_0$:
   - **Product Néel state:** $e_0 \le e_{\mathrm{cl}}(\text{Néel}) = -\frac{1}{2}(J - J' - J'') + \frac{1}{16} J_c$.
   - **Tiled $2 \times 2$ plaquette-singlet $|0,(1,1)\rangle$ state:** $e_0 \le -\frac{1}{2}J + \frac{1}{8}J' + \frac{21}{64}J_c$.
   - **Staggered (brick-wall) dimer state:** $e_0 \le -\frac{3}{8}J = -0.375\,J$ (with $\langle \mathcal{R}_\square \rangle = 0$ identically on every plaquette, completely independent of $J', J'', J_c$).

### Proof
Part (1) follows directly from Theorem 1(2) (`P08`). For (2), each site contributes 1 plaquette (4 edges weighted $(1-\alpha)J/2$, total $2(1-\alpha)J$; 2 diagonals weighted $J'$; 1 $\mathcal{R}_\square$ weighted $J_c$) and 2 three-site chains (1 horizontal, 1 vertical, each carrying 2 NN bonds weighted $\alpha J/2$, total $2\alpha J$, and 1 distance-2 bond weighted $J''$, total $2J''$). Thus the sum reproduces $H$ identically. On the 8-dimensional 3-site chain, $h_{\mathrm{line}}(a, b)$ has exact eigenvalues $\{-\frac{3}{4}b,\, -a + \frac{1}{4}b,\, \frac{1}{2}a + \frac{1}{4}b\}$ (degeneracies $2, 2, 4$, verified on $8\times 8$ matrices in `P09`). At $a = b$ (i.e. $\alpha^* = 2J''/J$), the two $S=1/2$ levels meet at $-\frac{3}{4}J''$, so $2\lambda_{\min}(h_{\mathrm{line}}(\alpha^*)) = -\frac{3}{2}J''$ while $\lambda_{\min}(h_\square(\alpha^*))$ increases by $\alpha^* J = 2J''$ (singlet sector) or $\frac{1}{2}\alpha^* J = J''$ (triplet sector) over $\alpha = 0$ (`P10`).

For (3), in the tiled $2\times 2$ singlet state (1 tile per 4 sites), inter-tile 2-spin expectations vanish by $SU(2)$ invariance. On each of the 2 straddling plaquettes per 4 sites (with edge $(1,2)$ in tile $A$ and edge $(3,4)$ in tile $B$), $\langle \mathbf{S}_1\cdot\mathbf{S}_2 \rangle_A = \langle \mathbf{S}_3\cdot\mathbf{S}_4 \rangle_B = -1/2$, while by $SU(2)$ isotropy $\langle S_1^\mu S_2^\nu \rangle_A = \frac{1}{3}\delta_{\mu\nu}(-1/2)$, so $\langle (\mathbf{S}_1\cdot\mathbf{S}_4)(\mathbf{S}_2\cdot\mathbf{S}_3) \rangle = \langle (\mathbf{S}_1\cdot\mathbf{S}_3)(\mathbf{S}_2\cdot\mathbf{S}_4) \rangle = 1/12$ cancel identically, leaving $\langle \mathcal{R}_{\mathrm{straddle}} \rangle = (-1/2)^2 = +1/4$; on the 1 corner plaquette touching 4 distinct tiles, $\langle \mathcal{R}_{\mathrm{corner}} \rangle = 0$. Summing $(-2J + \frac{1}{2}J' + \frac{13}{16}J_c + 2\cdot\frac{1}{4}J_c)/4$ gives $-\frac{1}{2}J + \frac{1}{8}J' + \frac{21}{64}J_c$. In the staggered-dimer state (horizontal dimers $(2k,y)-(2k+1,y)$ for even $y$ and $(2k+1,y)-(2k+2,y)$ for odd $y$), every elementary plaquette contains at most one dimer edge and its remaining two corners belong to two distinct dimers, forcing $\langle \mathcal{R}_\square \rangle = 0$ everywhere and $e = -\frac{3}{8}J$ (`P11`). $\square$

---

## Theorem 4 (Exact Kohn–Helicity Twist Identity, Exact Spectrum of $\mathcal{R}_\square''(0)$, Quantum Stiffness Reduction, and Unconditional Diamagnetic Upper Bounds)

### Statement
Let $U(\theta) = \exp\!\big(i\theta \sum_r x_r S_r^y\big) = \exp(\theta G_x)$ be the uniform $U(1)$ spin-twist along $x$ (with real antisymmetric generator $G_x = \sum_r x_r (i S_r^y)$), and expand $H(\theta) = U(\theta)^\dagger H U(\theta) = H + \theta \hat{J}_x + \frac{1}{2}\theta^2 \hat{T}_x + O(\theta^3)$, where $\hat{J}_x = [H, G_x]$ and $\hat{T}_x = [[H, G_x], G_x]$.

1. **(Exact Kohn–Helicity Identity and Diamagnetic Upper Bound)** In the ground state $|\Psi_0\rangle$ of $H$ (on any finite periodic cluster and in the thermodynamic limit),
   $$\rho_s = \frac{1}{N} \langle \Psi_0 | \hat{T}_x | \Psi_0 \rangle - \chi_J(0), \qquad \chi_J(0) = \frac{2}{N} \sum_{n \neq 0} \frac{|\langle \Psi_n | \hat{J}_x | \Psi_0 \rangle|^2}{E_n - E_0} \ge 0,$$
   and hence unconditionally
   $$\rho_s \le \frac{1}{N} \langle \Psi_0 | \hat{T}_x | \Psi_0 \rangle.$$
2. **(Exact Local Twist Operator and Minimal Polynomial of $\mathcal{R}_\square''(0)$)** For each plaquette $\square = (1,2,3,4)$ with $x$-coordinates $(0,1,1,0)$, the vertical edges commute with $G_x$ and $\mathcal{R}_\square''(0) = [[\mathcal{R}_\square, G_x], G_x]$ obeys the exact Leibniz identity
   $$\mathcal{R}_\square''(0) = \big(B_{12}'' B_{34} + 2 B_{12}' B_{34}' + B_{12} B_{34}''\big) - \big(B_{13}'' B_{24} + 2 B_{13}' B_{24}' + B_{13} B_{24}''\big),$$
   where $B_{ij} = \mathbf{S}_i\cdot\mathbf{S}_j$, $B_{ij}' = [B_{ij}, G_x]$, $B_{ij}'' = [[B_{ij}, G_x], G_x]$. On $\mathcal{H}_\square$, $\mathcal{R}_\square''(0)$ satisfies the exact degree-5 minimal polynomial
   $$\mathcal{R}_\square''(0)\Big(\big(\mathcal{R}_\square''(0)\big)^2 - \frac{1}{16} I\Big)\Big(\big(\mathcal{R}_\square''(0)\big)^2 - \frac{1}{8} I\Big) = 0,$$
   with $\operatorname{Tr}(\mathcal{R}_\square''(0)) = 0$, $\operatorname{Tr}((\mathcal{R}_\square''(0))^2) = \frac{1}{2}$, and $\operatorname{Tr}((\mathcal{R}_\square''(0))^4) = \frac{3}{64}$. Therefore its exact 16-dimensional spectrum is
   $$\sigma\big(\mathcal{R}_\square''(0)\big) = \left\{-\frac{1}{2\sqrt{2}},\, -\frac{1}{4},\, 0,\, +\frac{1}{4},\, +\frac{1}{2\sqrt{2}}\right\}$$
   with exact multiplicities $(1, 2, 10, 2, 1)$ and exact operator norm $\|\mathcal{R}_\square''(0)\|_{\mathrm{op}} = \frac{1}{2\sqrt{2}}$.
3. **(Exact Quantum Stiffness Reduction Mechanism)** In the quantum Néel state $|0101\rangle$, $\langle \mathcal{R}_\square''(0) \rangle_{\text{Néel}} = 0$ (matching the classical invariance of Theorem 1(3)), whereas in the plaquette Néel-singlet ground state $|0,(1,1)\rangle$,
   $$\langle \mathcal{R}_\square''(0) \rangle_{S=0,(1,1)} = -\frac{1}{4} < 0.$$
   Moreover, in any $C_4$- and $SU(2)$-invariant (singlet) ground state,
   $$\rho_s \le -\frac{1}{3} J \langle E_\square \rangle - \frac{2}{3} J' \langle D_\square \rangle - \frac{4}{3} J'' \langle \text{NNNN}_\square \rangle + J_c \langle \mathcal{R}_\square''(0) \rangle.$$
4. **(Unconditional State-Independent Diamagnetic Upper Bounds)** Combining the exact local diamagnetic operator $\hat{t}_{x,\square} = \frac{1}{2}J\,E_\square''(0) + J' D_\square''(0) + J_c \mathcal{R}_\square''(0)$ with $\|\text{NNNN}_x''(0)\|_{\mathrm{op}} = 2$ yields unconditional exact rational upper bounds on $\rho_s$ for every ground state:
   - **NN:** $\rho_s \le 1/2 = 0.500$,
   - **Set A:** $\rho_s \le 577/1000 = 0.577$,
   - **Set B:** $\rho_s \le 647/1000 = 0.647$,
   - **Set C:** $\rho_s \le 273/400 = 0.6825$.

### Proof
Part (1) is standard second-order Rayleigh–Schrödinger perturbation theory applied to $H(\theta) = H + \theta \hat{J}_x + \frac{1}{2}\theta^2 \hat{T}_x + O(\theta^3)$: $E_0(\theta) = E_0 + \frac{1}{2}\theta^2\big(\langle \hat{T}_x \rangle - 2\sum_{n\neq 0} |\langle n|\hat{J}_x|0\rangle|^2/(E_n - E_0)\big) + O(\theta^4)$ (since $\langle \hat{J}_x \rangle = 0$ by time-reversal/reflection symmetry). Since $E_n > E_0$, $\chi_J(0) \ge 0$.

For (2)–(4), $G_x$ is real antisymmetric, $[S_{23}, G_x] = [S_{41}, G_x] = 0$, and the Leibniz rule, minimal polynomial, traces, multiplicity system ($2a(1/8) + 2b(1/16) = 1/2$, $2a(1/64) + 2b(1/256) = 3/64 \implies a=1, b=2, m_0=10$), expectation values, $SU(2)$-singlet relations, and exact Gershgorin upper bounds are verified directly on the $16\times 16$ rational matrices in `P12`–`P15`. $\square$

---

## Theorem 5 (Exact Marshall Sign-Rule Breakdown and Gauge-Invariant Non-Stoquasticity Obstruction)

### Statement
Let $U_M = \prod_{i \in B} (2 S_i^z)$ be the Marshall–Peierls bipartite sublattice rotation on sublattice $B = \{2, 4\}$ of an elementary plaquette (extended to sublattice $B = \{(x,y) : x+y \text{ odd}\}$ on any periodic $L_x \times L_y$ square lattice with $L_x, L_y \ge 2$ even).

1. **(Marshall Sign-Rule Breakdown)** Under $U_M$, the nearest-neighbour edge operator $U_M^\dagger E_\square U_M$ is strictly stoquastic (all off-diagonal entries in the $S^z$ computational basis are $\le 0$). In contrast, **every** nonzero off-diagonal entry of $U_M^\dagger \mathcal{R}_\square U_M$ in the 6-dimensional $S^z = 0$ sector is **strictly positive**: specifically, 2 entries of $+1/2$ (the Néel $\leftrightarrow$ anti-Néel double flip $|0101\rangle \leftrightarrow |1010\rangle$) and 24 single-flip entries of $+1/8$.
2. **(Gauge-Invariant Non-Stoquasticity Obstruction)** Consider the 3-cycle of $S^z = 0$ configurations on a single plaquette $(a, b, c) = (|0011\rangle, |0101\rangle, |1010\rangle)$ (extended by freezing all other spins on any periodic square lattice $L_x \times L_y$ with $L_x, L_y \ge 2$). For any Hamiltonian $H(J, J', J'', J_c)$ with $J_c > 0$ and $J \neq \frac{1}{4}J_c$, the off-diagonal transition product around this 3-cycle is strictly positive:
   $$M_{ab} M_{bc} M_{ca} = \Big(-\frac{1}{2}J + \frac{1}{8}J_c\Big)^2 \Big(+\frac{1}{2}J_c\Big) > 0.$$
   Because $M_{ab} M_{bc} M_{ca}$ is strictly invariant under **every** diagonal unitary gauge transformation $D = \operatorname{diag}(e^{i\phi_s})$ in the $S^z$ basis, while any stoquastic matrix (all off-diagonal entries $\le 0$) must satisfy $M_{ab} M_{bc} M_{ca} \le 0$ on every 3-cycle, **no diagonal unitary transformation in the $S^z$ basis can eliminate the quantum Monte Carlo sign problem for any $J_c > 0$ ($J \neq \frac{1}{4}J_c$)**, including Sets A, B, C and pure ring exchange ($J' = J'' = 0, J_c > 0$). A second frustrated 3-cycle $(|0011\rangle, |0101\rangle, |0110\rangle)$ has $M_{ab} M_{bd} M_{da} = (-\frac{1}{2}J + \frac{1}{8}J_c)^2(\frac{1}{2}J' + \frac{1}{8}J_c) > 0$ whenever $4J' + J_c > 0$.

### Proof
Direct $16 \times 16$ computation in the Marshall basis (`P16`, `P17`). On a larger periodic lattice, the distance-2 term $J''$ only couples pairs at Euclidean distance 2, which never connect two states differing only on a single $2\times 2$ plaquette; hence the 3-cycle matrix elements $M_{ab}, M_{bc}, M_{ca}$ on $(|0011\rangle, |0101\rangle, |1010\rangle)$ tensor any fixed exterior spin configuration are identically $(-\frac{1}{2}J + \frac{1}{8}J_c, +\frac{1}{2}J_c, -\frac{1}{2}J + \frac{1}{8}J_c)$. Under any diagonal unitary $D$, $(D^\dagger M D)_{ab}(D^\dagger M D)_{bc}(D^\dagger M D)_{ca} = e^{i(-\phi_a+\phi_b-\phi_b+\phi_c-\phi_c+\phi_a)} M_{ab}M_{bc}M_{ca} = M_{ab}M_{bc}M_{ca} > 0$, contradicting stoquasticity (which requires $(-M_{ab})(-M_{bc})(-M_{ca}) \ge 0$, i.e. $M_{ab}M_{bc}M_{ca} \le 0$). Exhaustive verification over all $2^6 = 64$ real sign gauges on the $S^z=0$ block at Set A is confirmed in `N12`. $\square$

---

## Theorem 6 (Exact Conditional Reduction Theorem for PC-90897)

### Statement
Let $(J, J', J'', J_c)$ be any of the benchmark sets A, B, or C (all certified inside the classical and global Brillouin-zone LSWT Néel stability domain by Theorems 1–2).

- **(A) Hydrodynamic Error-Propagation Reduction:** If a sign-problem-immune numerical or analytical method certifies thermodynamic-limit values $\rho_s \in [\hat{\rho}_s(1 - \delta_\rho), \hat{\rho}_s(1 + \delta_\rho)]$ and $\chi_\perp \in [\hat{\chi}_\perp(1 - \delta_\chi), \hat{\chi}_\perp(1 + \delta_\chi)]$ with $\delta_\rho, \delta_\chi \le 1\%$, then the hydrodynamic relation $c = \sqrt{\rho_s / \chi_\perp}$ certifies $c$ to **strictly better than 2%** ($\frac{99}{101} > 0.98^2$ and $\frac{101}{99} < 1.02^2$). At Set A, the decision $c \gtrless 1.475\,Ja$ is settled unconditionally as soon as the certified interval for $c(A)$ excludes $59/40 = 1.475$ (margins $> 2.4\%$ from both $c_{\mathrm{lin}}(A) = 1.5121$ and $c_{\mathrm{sc}}(A) = 1.4391$).
- **(B) Correlation-and-Susceptibility Reduction of $\rho_s$:** By Theorem 4(1)–(3), certifying $\rho_s$ to 2% reduces strictly to certifying (i) the finite-range ground-state local expectation value $\frac{1}{N}\langle \hat{T}_x \rangle$ (involving only NN, NNN, NNNN 2-spin correlators and the 4-spin plaquette twist expectation $\langle \mathcal{R}_\square''(0) \rangle$) and (ii) the static zero-momentum current-current susceptibility $\chi_J(0) \ge 0$ in the thermodynamic limit.
- **(C) Methodological Barrier and Validation Protocol:** By Theorem 5, standard $S^z$-basis QMC has an unremovable diagonal-gauge sign problem at Sets A, B, and C. Therefore, completing PC-90897 to 2% requires a sign-problem-immune method (such as iPEPS, cylinder DMRG, coupled-cluster, high-order Ising series expansion, or symmetry-reduced large-cluster ED with controlled finite-size scaling) validated against: (i) the exact $N = 16, 18, 20$ cluster energies to $10^{-5}$, (ii) the QMC NN benchmarks ($\rho_s = 0.1808J$, $c = 1.6585Ja$, $m = 0.3074$) within the claimed error budget, and (iii) agreement between the direct magnon-slope $c$ and $\sqrt{\rho_s / \chi_\perp}$.

### Proof
Direct rational inequalities verified in `P18`, combined with Theorems 1, 2, 4, and 5. $\square$
