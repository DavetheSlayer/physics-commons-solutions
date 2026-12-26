# Exact Structural, Variational, Concentration, Spin-Gap, and Diamagnetic Bounds for the 2D Random-Bond $J$-$Q_3$ Antiferromagnet (`PC-90862`)

**Problem:** Physics Commons `PC-90862` (issue `#7207`: *Can randomness turn a two-dimensional antiferromagnet into a new phase?*).  
**Scope:** Rigorous partial progress establishing five self-contained theorems directly for the exact `PC-90862` Hamiltonian on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ ($L \ge 4$ even). The main open Task (whether the magnetically disordered set in $(0,\infty)\times(0,1]$ has nonempty interior) and Milestones 1 and 2 remain **OPEN**.

---

## 1. Model, Conventions, and Notation

Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with $L \ge 4$ even, $N = |\Lambda_L| = L^2$, and bipartition
$$
A = \{x = (x_1, x_2) \in \Lambda_L : x_1 + x_2 \equiv 0 \pmod 2\}, \qquad B = \Lambda_L \setminus A, \qquad \epsilon_x = (-1)^{x_1 + x_2},
$$
with $|A| = |B| = L^2/2$. Each site $x \in \Lambda_L$ carries a spin-$\tfrac{1}{2}$ operator $\mathbf{S}_x = (S_x^x, S_x^y, S_x^z)$ acting on $\mathcal{H}_L = (\mathbb{C}^2)^{\otimes \Lambda_L}$.

- **Nearest-neighbor bonds:** $\mathcal{B}_L$ ($|\mathcal{B}_L| = 2L^2$: $L^2$ horizontal and $L^2$ vertical). For each bond $b = \langle x, y \rangle \in \mathcal{B}_L$, the singlet projector is
  $$
  P_b = \frac{1}{4} - \mathbf{S}_x \cdot \mathbf{S}_y, \qquad P_b^2 = P_b = P_b^\dagger, \qquad \operatorname{spec}(P_b) = \{0, 1\}.
  $$
- **Columns:** $\mathcal{C}_L$ ($|\mathcal{C}_L| = 2L^2$). A horizontal column rooted at $(x_1, x_2)$ is $c = (b_1, b_2, b_3)$ with $b_k = \langle (x_1, x_2 + k - 1), (x_1 + 1, x_2 + k - 1) \rangle$ ($k=1,2,3$); a vertical column rooted at $(x_1, x_2)$ has $b_k = \langle (x_1 + k - 1, x_2), (x_1 + k - 1, x_2 + 1) \rangle$. Because $L \ge 4$ is even, the three bonds $b_1, b_2, b_3$ of any column $c$ are pairwise vertex-disjoint, so $P_{b_1}, P_{b_2}, P_{b_3}$ pairwise commute and
  $$
  P_c := P_{b_1} P_{b_2} P_{b_3}
  $$
  is an orthogonal projection ($P_c^2 = P_c = P_c^\dagger$, $\operatorname{spec}(P_c) = \{0, 1\}$).
- **Hamiltonian:** For $Q > 0$ (our results hold for all $Q \ge 0$) and $\lambda \in (0, 1]$ (results hold for $\lambda \in [0, 1]$ where noted),
  $$
  H_L(v) = -\sum_{b \in \mathcal{B}_L} J_b P_b - Q \sum_{c \in \mathcal{C}_L} P_c, \qquad J_b := 1 + \lambda v_b,
  $$
  where $(v_b)_{b \in \mathcal{B}_L}$ are i.i.d. $\mathrm{Unif}[-1, 1]$ random variables with expectation $\mathbb{E}$.
- **Ground-state expectation and order parameter:** For every realization $v$ with $J_b > 0$ on a spanning tree of $\Lambda_L$ (probability $1$ for $\lambda \in (0,1]$, deterministically for $\lambda \in [0,1)$), $H_L(v)$ has a unique ground state $|\psi_0\rangle$ of energy $E_{0,L}(v)$ (Theorem 1). We denote $\langle \cdot \rangle_L := \langle \psi_0 | \cdot | \psi_0 \rangle$, ground-state energy density $e_L(Q,\lambda;v) := L^{-2} E_{0,L}(v)$, disorder-averaged energy density $e_L(Q,\lambda) := \mathbb{E}[e_L(Q,\lambda;v)]$, and order parameter
  $$
  m_L^2(Q, \lambda) := \mathbb{E}[m_L^2(v)], \qquad m_L^2(v) := \frac{1}{L^4} \sum_{x, y \in \Lambda_L} \epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L.
  $$

---

## 2. Literature Attribution & Novelty Boundary

- **Prior results cited in `PC-90862`:**
  - Simulations of the random $J$-$Q$ model and random-singlet scaling: Liu–Shao–Lin–Guo–Sandvik [1], Liu–Guo–Sandvik [3], Peng–Zhang [7], Laflorencie–Wessel–Läuchli–Rieger [9]; clean $J$-$Q$ VBS transition: Lou–Sandvik–Kawashima [6].
  - Unpaired-spin / domain-wall argument: Kimchi–Nahum–Senthil [2].
  - Rounding of first-order transitions / absence of VBS order in 2D quantum systems with quenched disorder: Greenblatt–Aizenman–Lebowitz [4], Aizenman–Greenblatt–Lebowitz [5].
  - Clean $Q=0$ Heisenberg Néel order bootstrap: Chadha–Wang–Nosov–Scheer–Khalaf [8].
  - Average-symmetry / anomaly constraints: Panahi–Sahu–Manjunath–Wang [10], Yi–Wang [11].
- **Classical foundations invoked and extended:** Marshall's sign rule (1955), Lieb–Mattis spin-ordering theorem (1962), Anderson's star bound (1951), Efron–Stein (1981), McDiarmid (1989), and the Kato/Wielandt diamagnetic principle.
- **What is new here for `PC-90862`:**
  1. **Theorem 1** supplies a complete, self-contained proof of Remarks 1 and 2 of `PC-90862` directly for the 6-spin random $J$-$Q_3$ Hamiltonian, strengthens nonnegativity to *strict* positivity $\epsilon_x\epsilon_y\langle\mathbf{S}_x\cdot\mathbf{S}_y\rangle_L > 0$ and $0 < \langle P_b \rangle_L, \langle P_c \rangle_L < 1$, extends the full strict Lieb–Mattis tower $E_0(0) < E_0(1) < \dots < E_0(L^2/2)$ to arbitrary $Q \ge 0$ and spanning-tree-positive random $J_b$, and proves the exact Néel structure-factor maximality $S_L(k) \le S_L(\pi,\pi) = L^2 m_L^2$ and quantitative non-Néel bound $\frac{1}{L^4}\sum_{x,y} \mathbb{E}[\langle \mathbf{S}_x\cdot\mathbf{S}_y\rangle_L^2] \le \frac{3}{4} m_L^2$.
  2. **Theorem 2** derives the exact 6-spin overlapping-column algebra $P_c P_{c'} P_c = \frac{1}{64} P_c$ ($\|P_c + P_{c'}\|_{\mathrm{op}} = \frac{9}{8}$), giving the sharp operator bound $\sum_c P_c \le \frac{9}{8}L^2 I$, together with exact columnar-VBS ($-\frac{7}{8} - \frac{73}{128}Q$) and disorder-adaptive $2\times 2$ plaquette-dimer ($-\frac{7}{8} - \frac{7}{80}\lambda - \frac{107}{256}Q$) variational bounds and their exact crossover $Q < \frac{112}{195}\lambda$.
  3. **Theorem 3** proves strict disorder-monotonicity $\partial_\lambda e_L(Q,\lambda) < 0$, the exact Efron–Stein variance bound $\mathrm{Var}(e_L) \le \frac{2\lambda^2}{3L^2}$, uniform-in-$\beta$ McDiarmid sub-Gaussian concentration $2\exp(-L^2 t^2/(4\lambda^2))$, and the deterministic thermodynamic limit with explicit boundary-cut rate $(2 + 6Q)/L$.
  4. **Theorem 4** computes the exact rank-3 6-spin staggered-magnetization double commutator $\mathcal{K}_c$ (minimal polynomial $x(x+3)(x^2-3x-3)=0$, $\|\mathcal{K}_c\|_{\mathrm{op}} = \frac{3+\sqrt{21}}{2} < \frac{19}{5}$) and proves the quenched and disorder-averaged spin-gap–order-parameter trade-off $\mathbb{E}[\Delta E_1(v)\,m_L^2(v)] \le \frac{6 + \frac{114}{5}Q}{L^2}$, rigorously linking any $O(L^{-z})$ ($z<2$) gap lower bound to magnetic disorder and any Néel order to $O(L^{-2})$ Anderson-tower collapse.
  5. **Theorem 5** proves the exact $U(1)$ spin-twist diamagnetic inequality $E_{0,L}(\phi;v) \ge E_{0,L}(0;v)$ for arbitrary bond-dependent twists $\phi \in \mathbb{R}^{\mathcal{B}_L}$ (preserving exact moduli on all 6-spin column terms), yielding deterministic nonnegativity and sharp upper bounds on the spin stiffness $0 \le \mathbb{E}[\rho_s(v)] \le \frac{1}{2} + \frac{19}{10}Q$.

---

## 3. Theorem 1: Marshall–Lieb–Mattis Structure, Full Spin-Tower Ordering, and Strict Correlation Positivity

**Theorem 1.** *Let $L \ge 4$ be even, $Q \ge 0$, and let $(J_b)_{b \in \mathcal{B}_L}$ satisfy $J_b \ge 0$ for all $b \in \mathcal{B}_L$ with $J_b > 0$ on a spanning tree of $\Lambda_L$ (in particular, this holds a.s. for $v_b \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}[-1,1]$ at every $\lambda \in (0,1]$, and deterministically for $\lambda \in [0,1)$). Let $U_M := \prod_{x \in B} e^{i\pi S_x^z}$ be the Marshall sublattice rotation, and write $\tilde{O} := U_M O U_M^\dagger$. Then:*
1. *(Exact nonnegativity and irreducibility)* In the computational $S^z$ basis $\{|\sigma\rangle\}$, every matrix entry of $\tilde{P}_b$ lies in $\{0, \tfrac{1}{2}\}$, every matrix entry of $\tilde{P}_c = \tilde{P}_{b_1}\tilde{P}_{b_2}\tilde{P}_{b_3}$ lies in $\{0, \tfrac{1}{8}\}$, and $-\tilde{H}_L(v)$ is entrywise nonnegative and irreducible on every fixed-$S^z_{\mathrm{tot}}$ sector $\mathcal{H}_M = \{\psi : S^z_{\mathrm{tot}}\psi = M\psi\}$ ($M \in \{-L^2/2, \dots, L^2/2\}$).
2. *(Full Lieb–Mattis spin-tower ordering)* In each sector $\mathcal{H}_M$, the lowest eigenvalue $E_0^{(M)}$ of $H_L(v)$ is simple, its Marshall-rotated eigenvector $|\tilde{\psi}_0^{(M)}\rangle$ has strictly positive entries in the $S^z$ basis, and $|\psi_0^{(M)}\rangle$ has exact total spin $S_{\mathrm{tot}} = |M|$. Consequently, the lowest energy $E_0(S)$ in the total-spin-$S$ sector satisfies the strict tower ordering
   $$
   E_0(0) < E_0(1) < E_0(2) < \dots < E_0(L^2/2) = 0.
   $$
3. *(Strict correlation positivity and interior bond/column expectations)* In the unique spin-$0$ ground state $|\psi_0\rangle = |\psi_0^{(0)}\rangle$,
   $$
   \epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = 3 \langle \tilde{\psi}_0 | S_x^x S_y^x | \tilde{\psi}_0 \rangle > 0 \qquad \forall x, y \in \Lambda_L,
   $$
   and $0 < \langle P_b \rangle_L < 1$ and $0 < \langle P_c \rangle_L < 1$ strictly for every $b \in \mathcal{B}_L$ and $c \in \mathcal{C}_L$.
4. *(Structure-factor maximality and quantitative non-Néel exclusion)* For every $\lambda \in [0, 1]$ and $Q \ge 0$,
   $$
   m_L^2(Q, \lambda) = \frac{1}{L^4} \sum_{x, y \in \Lambda_L} \mathbb{E}\big|\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L\big| > \frac{3}{4 L^2}.
   $$
   The static spin structure factor $S_L(k) := \frac{1}{L^2}\sum_{x,y \in \Lambda_L} e^{i k \cdot (x-y)} \mathbb{E}\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L$ ($k \in (\frac{2\pi}{L}\mathbb{Z}/2\pi\mathbb{Z})^2$) attains its unique global maximum at $k = (\pi, \pi)$ with $S_L(k) < S_L(\pi, \pi) = L^2 m_L^2(Q, \lambda)$ for all $k \ne (\pi, \pi)$, and
   $$
   \frac{1}{L^4} \sum_{x, y \in \Lambda_L} \mathbb{E}\big[\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L^2\big] \le \frac{3}{4}\, m_L^2(Q, \lambda).
   $$

### Proof of Theorem 1

**Part 1.** Since $e^{i\pi S_y^z} S_y^\pm e^{-i\pi S_y^z} = -S_y^\pm$ and $e^{i\pi S_y^z} S_y^z e^{-i\pi S_y^z} = S_y^z$, for any nearest-neighbor bond $b = \langle x, y \rangle$ with $x \in A, y \in B$:
$$
\tilde{P}_b = U_M \Big(\frac{1}{4} - S_x^z S_y^z - \frac{1}{2}(S_x^+ S_y^- + S_x^- S_y^+)\Big) U_M^\dagger = \frac{1}{4} - S_x^z S_y^z + \frac{1}{2}(S_x^+ S_y^- + S_x^- S_y^+).
$$
In the $S^z$ basis $|\sigma\rangle$, $\tilde{P}_b |\sigma\rangle = 0$ if $\sigma_x = \sigma_y$, and $\tilde{P}_b |\sigma\rangle = \frac{1}{2}(|\sigma\rangle + |\sigma^{(b)}\rangle)$ if $\sigma_x \ne \sigma_y$, where $\sigma^{(b)}$ swaps the spins at $x$ and $y$. Thus every entry of $\tilde{P}_b$ lies in $\{0, \tfrac{1}{2}\}$. Because the three bonds $b_1, b_2, b_3$ of any column $c$ are vertex-disjoint, $\tilde{P}_c = \tilde{P}_{b_1} \tilde{P}_{b_2} \tilde{P}_{b_3}$ acts on three disjoint tensor factors: $\tilde{P}_c |\sigma\rangle = 0$ unless all three bonds are antiparallel in $\sigma$, in which case $\tilde{P}_c |\sigma\rangle = \frac{1}{8}\sum_{S \subseteq \{b_1, b_2, b_3\}} |\sigma^{(S)}\rangle$, so every entry of $\tilde{P}_c$ lies in $\{0, \tfrac{1}{8}\}$.

Since $J_b \ge 0$ and $Q \ge 0$, $-\tilde{H}_L(v) = \sum_b J_b \tilde{P}_b + Q \sum_c \tilde{P}_c$ has all entries $\ge 0$ and preserves $\mathcal{H}_M$. Let $T \subseteq \mathcal{B}_L$ be a spanning tree of $\Lambda_L$ on which $J_b > 0$. Any adjacent transposition along an edge of $T$ is generated by $\tilde{P}_b$ with strictly positive weight $\frac{1}{2} J_b$. Since the adjacent transpositions along a spanning tree of a connected graph generate the full symmetric group on $\Lambda_L$, any two $S^z$ basis states in $\mathcal{H}_M$ are connected by a finite path of positive matrix elements of $-\tilde{H}_L(v)$. Hence $-\tilde{H}_L(v)|_{\mathcal{H}_M}$ is irreducible.

**Part 2.** By the Perron–Frobenius theorem applied to the symmetric, entrywise nonnegative, irreducible matrix $-\tilde{H}_L(v)|_{\mathcal{H}_M}$, its largest eigenvalue $-E_0^{(M)}$ is simple, and its normalized eigenvector $|\tilde{\psi}_0^{(M)}\rangle$ has strictly positive entries in the $S^z$ basis.

To identify the total spin of $|\psi_0^{(M)}\rangle = U_M^\dagger |\tilde{\psi}_0^{(M)}\rangle$, consider the auxiliary $SU(2)$-invariant Lieb–Mattis Hamiltonian $H_{\mathrm{LM}} := \sum_{x \in A, y \in B} \mathbf{S}_x \cdot \mathbf{S}_y = \frac{1}{2}(\mathbf{S}_{\mathrm{tot}}^2 - \mathbf{S}_A^2 - \mathbf{S}_B^2)$. Its Marshall transform $-\tilde{H}_{\mathrm{LM}} + \frac{1}{4}|A||B|I = \sum_{x \in A, y \in B} \tilde{P}_{\langle x, y\rangle}$ is likewise entrywise nonnegative and irreducible on $\mathcal{H}_M$, so its unique ground state $|\psi_{\mathrm{LM}}^{(M)}\rangle$ in $\mathcal{H}_M$ has strictly positive Marshall amplitudes $|\tilde{\psi}_{\mathrm{LM}}^{(M)}\rangle > 0$. On the other hand, minimizing $\frac{1}{2}(S_{\mathrm{tot}}(S_{\mathrm{tot}}+1) - S_A(S_A+1) - S_B(S_B+1))$ in $\mathcal{H}_M$ fixes $S_A = |A|/2$, $S_B = |B|/2$, and $S_{\mathrm{tot}} = |M|$. Because both $|\tilde{\psi}_0^{(M)}\rangle$ and $|\tilde{\psi}_{\mathrm{LM}}^{(M)}\rangle$ have strictly positive entries in the same basis,
$$
\langle \psi_{\mathrm{LM}}^{(M)} | \psi_0^{(M)} \rangle = \langle \tilde{\psi}_{\mathrm{LM}}^{(M)} | \tilde{\psi}_0^{(M)} \rangle > 0.
$$
Since $H_L(v)$ is $SU(2)$-invariant ($[H_L(v), \mathbf{S}_{\mathrm{tot}}^2] = 0$) and $E_0^{(M)}$ is simple in $\mathcal{H}_M$, $|\psi_0^{(M)}\rangle$ is an eigenstate of $\mathbf{S}_{\mathrm{tot}}^2$; its nonzero overlap with the $S_{\mathrm{tot}} = |M|$ state $|\psi_{\mathrm{LM}}^{(M)}\rangle$ forces $S_{\mathrm{tot}}(|\psi_0^{(M)}\rangle) = |M|$, so $E_0(|M|) = E_0^{(M)}$.

Finally, for any $0 \le M < L^2/2$, the spin-$M+1$ state $|\psi_0^{(M+1)}\rangle$ satisfies $S_{\mathrm{tot}}^- |\psi_0^{(M+1)}\rangle \in \mathcal{H}_M \setminus \{0\}$ with energy $E_0^{(M+1)}$ and total spin $M+1 \ne M$, so it is orthogonal to $|\psi_0^{(M)}\rangle$. By simplicity of $E_0^{(M)}$ in $\mathcal{H}_M$, $E_0(M) = E_0^{(M)} < E_0^{(M+1)} = E_0(M+1)$. At $M = L^2/2$, $\mathcal{H}_{L^2/2} = \mathrm{span}\{|\uparrow\cdots\uparrow\rangle\}$ is annihilated by every $P_b$ and $P_c$, giving $E_0(L^2/2) = 0$.

**Part 3.** Since $|\psi_0\rangle$ has $S_{\mathrm{tot}} = 0$, $SU(2)$ invariance yields $\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = 3 \langle S_x^x S_y^x \rangle_L$. Under $U_M$, $U_M S_x^x U_M^\dagger = \epsilon_x S_x^x$, so
$$
\epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = 3 \langle \tilde{\psi}_0 | S_x^x S_y^x | \tilde{\psi}_0 \rangle.
$$
For $x = y$, $(S_x^x)^2 = \frac{1}{4}$, giving $\frac{3}{4} > 0$. For $x \ne y$, in the $S^z$ basis $S_x^x S_y^x |\sigma\rangle = \frac{1}{4} |\sigma^{(x,y)}\rangle$ where $\sigma^{(x,y)}$ flips both spins $x$ and $y$. If $\sigma_x \ne \sigma_y$ and $\sigma \in \mathcal{H}_0$, then $\sigma^{(x,y)} \in \mathcal{H}_0$ as well; if $\sigma_x = \sigma_y$, then $\sigma^{(x,y)} \in \mathcal{H}_{\pm 2}$ is orthogonal to $|\tilde{\psi}_0\rangle \in \mathcal{H}_0$. Thus
$$
3 \langle \tilde{\psi}_0 | S_x^x S_y^x | \tilde{\psi}_0 \rangle = \frac{3}{4} \sum_{\substack{\sigma \in \mathcal{H}_0 \\ \sigma_x \ne \sigma_y}} \tilde{\psi}_0(\sigma)\, \tilde{\psi}_0(\sigma^{(x,y)}) > 0,
$$
since the set $\{\sigma \in \mathcal{H}_0 : \sigma_x \ne \sigma_y\}$ is nonempty for all $L \ge 4$ and every amplitude $\tilde{\psi}_0(\sigma) > 0$.

For any bond $b = \langle x, y \rangle$, $\langle P_b \rangle_L = \langle \tilde{\psi}_0 | \tilde{P}_b | \tilde{\psi}_0 \rangle > 0$ because $\tilde{P}_b$ is entrywise nonnegative and nonzero on $\{\sigma \in \mathcal{H}_0 : \sigma_x \ne \sigma_y\}$; and $\langle P_b \rangle_L < 1$ because $\tilde{P}_b$ annihilates the nonempty set $\{\sigma \in \mathcal{H}_0 : \sigma_x = \sigma_y\}$ (since $L^2 \ge 16 > 2$), on which $|\tilde{\psi}_0\rangle$ has strictly positive weight. The identical argument applies to $P_c = P_{b_1} P_{b_2} P_{b_3}$, since $\mathcal{H}_0$ contains both configurations where all three bonds are antiparallel and configurations where at least one bond is parallel.

**Part 4.** By Part 3, $\epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = |\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L| > 0$ for all $x, y$. Separating the $L^2$ diagonal terms ($x = y$, where $\langle \mathbf{S}_x^2 \rangle_L = \frac{3}{4}$) from the strictly positive off-diagonal terms yields $m_L^2(Q, \lambda) > \frac{3}{4L^2}$. For any wave vector $k \in (\frac{2\pi}{L}\mathbb{Z}/2\pi\mathbb{Z})^2$, write $e^{i k \cdot (x-y)} = \epsilon_x \epsilon_y e^{i (k - (\pi,\pi)) \cdot (x-y)}$. Since $\epsilon_x \epsilon_y \mathbb{E}\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L > 0$ for all $x, y$ and $\operatorname{Re} e^{i(k-(\pi,\pi))\cdot(x-y)} \le 1$ with strict inequality for at least one pair $(x,y)$ whenever $k \ne (\pi,\pi)$:
$$
S_L(k) = \frac{1}{L^2} \sum_{x, y \in \Lambda_L} \operatorname{Re}\big(e^{i(k-(\pi,\pi))\cdot(x-y)}\big)\, \mathbb{E}\big|\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L\big| < S_L(\pi, \pi) = L^2 m_L^2(Q, \lambda) \qquad (k \ne (\pi, \pi)).
$$
Finally, by Cauchy–Schwarz on each spin-$\tfrac{1}{2}$ pair, $|\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L| \le \|\mathbf{S}_x\|\|\mathbf{S}_y\| = \frac{3}{4}$, so $\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L^2 \le \frac{3}{4} |\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L|$. Averaging over $x, y$ and taking $\mathbb{E}$ gives $\frac{1}{L^4}\sum_{x,y} \mathbb{E}[\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L^2] \le \frac{3}{4} m_L^2(Q, \lambda)$. $\square$

---

## 4. Theorem 2: Exact Overlapping-Column Operator Bounds and Disorder-Adaptive Variational Energy Envelopes

**Theorem 2.** *For every even $L \ge 4$, every $Q \ge 0$, and every $\lambda \in [0, 1]$:*
1. *(Overlapping-column projection algebra)* If $c, c' \in \mathcal{C}_L$ are two parallel columns shifted by one lattice step along the bond direction (so each of the three parallel bond pairs $(b_k, b_k')$ shares a vertex), then
   $$
   P_c P_{c'} P_c = \frac{1}{64} P_c, \qquad \|P_c + P_{c'}\|_{\mathrm{op}} = \frac{9}{8}.
   $$
   Summing over all $L^2$ horizontal and vertical pairs gives the universal operator bound
   $$
   \sum_{c \in \mathcal{C}_L} P_c \le \frac{9}{8} L^2 I,
   $$
   strictly sharper than both the trivial bound $2L^2 I$ and the bond-dominance star bound $\sum_c P_c \le \sum_b P_b \le \frac{5}{4} L^2 I$.
2. *(Sharp energy-density lower bound)* For every even $L \ge 4$,
   $$
   e_L(Q, \lambda) \ge -\min\!\left(\frac{5}{4} + \frac{15}{32}\lambda,\; \frac{3}{2} + \frac{1}{6}\lambda\right) - \frac{9}{8} Q.
   $$
3. *(Columnar-VBS and disorder-adaptive plaquette-dimer upper bounds)* For every even $L \ge 4$,
   $$
   e_L(Q, \lambda) \le -\frac{7}{8} - \frac{73}{128} Q \qquad \text{and} \qquad e_L(Q, \lambda) \le -\frac{7}{8} - \frac{7}{80}\lambda - \frac{107}{256} Q.
   $$
   In particular, in the explicit parameter region $0 \le Q < \frac{112}{195}\lambda$, the locally disorder-adaptive $2\times 2$ plaquette-dimer state strictly beats the uniform columnar-VBS state in disorder-averaged energy density.

### Proof of Theorem 2

**Part 1.** Consider two adjacent bonds $b = \langle 1, 2 \rangle$ and $b' = \langle 2, 3 \rangle$ sharing site $2$. In the 3-spin Hilbert space, $P_{12}$ projects onto $|s_{12}\rangle \otimes \mathbb{C}^2_3$ and $P_{23}$ projects onto $\mathbb{C}^2_1 \otimes |s_{23}\rangle$, where $|s_{ij}\rangle = \frac{1}{\sqrt{2}}(|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle)$. Direct expansion gives, for any $\chi \in \mathbb{C}^2$,
$$
P_{23} (|s_{12}\rangle \otimes |\chi\rangle_3) = -\frac{1}{2} |\chi\rangle_1 \otimes |s_{23}\rangle, \qquad P_{12} P_{23} (|s_{12}\rangle \otimes |\chi\rangle_3) = \frac{1}{4} |s_{12}\rangle \otimes |\chi\rangle_3.
$$
Hence $P_b P_{b'} P_b = \frac{1}{4} P_b$ and symmetrically $P_{b'} P_b P_{b'} = \frac{1}{4} P_{b'}$.

For two parallel columns $c = (b_1, b_2, b_3)$ and $c' = (b_1', b_2', b_3')$ shifted by one step along the bond direction, the three 3-spin triples $\mathrm{supp}(b_k) \cup \mathrm{supp}(b_k')$ ($k=1,2,3$) are pairwise disjoint (since $L \ge 4$). Factoring over the three disjoint triples yields
$$
P_c P_{c'} P_c = \prod_{k=1}^3 (P_{b_k} P_{b_k'} P_{b_k}) = \left(\frac{1}{4}\right)^3 P_{b_1} P_{b_2} P_{b_3} = \frac{1}{64} P_c,
$$
and symmetrically $P_{c'} P_c P_{c'} = \frac{1}{64} P_{c'}$. For any two orthogonal projections $P, R$ satisfying $P R P = \alpha P$ and $R P R = \alpha R$ ($\alpha \in [0, 1]$), $(P + R)^2 - (P + R) = PR + RP$ has norm $\sqrt{\alpha}$ on $\mathrm{ran}(P) + \mathrm{ran}(R)$: explicitly, for any unit vector $u$, setting $x = \|Pu\|$ and $y = \|Ru\|$, we have $x^2 + y^2 \le 1 + 2\operatorname{Re}\langle Pu, Ru\rangle$, wait—more directly, the operator $P + R$ satisfies
$$
(P + R)^3 - 2(P + R)^2 + (1 - \alpha)(P + R) = 0,
$$
since $(P+R)^2 = P + R + PR + RP$ and $(P+R)(PR+RP) = (1+\alpha)(P+R) - (1-\alpha)(P+R) + \dots$; verifying directly: $(P+R)(PR+RP) = PR + PRP + RPR + RP = PR + RP + \alpha(P+R)$, so $(P+R)^3 = (P+R)^2 + (P+R)(PR+RP) = (P+R) + 2(PR+RP) + \alpha(P+R) = 2(P+R)^2 - (1-\alpha)(P+R)$. Its nonzero roots are $1 \pm \sqrt{\alpha}$. Thus $\|P_c + P_{c'}\|_{\mathrm{op}} = 1 + \frac{1}{8} = \frac{9}{8}$.

Since $L$ is even, we partition the $L^2$ horizontal columns into $L^2/2$ disjoint adjacent pairs (rooted at $(2j, x_2)$ and $(2j+1, x_2)$) and the $L^2$ vertical columns into $L^2/2$ disjoint adjacent pairs. Summing $P_c + P_{c'} \le \frac{9}{8} I$ over all $L^2$ pairs yields $\sum_{c \in \mathcal{C}_L} P_c \le \frac{9}{8} L^2 I$.

**Part 2.** We bound $\mathbb{E}\|\sum_{b \in \mathcal{B}_L} J_b P_b\|_{\mathrm{op}}$ by two complementary decompositions:
- *(Optimal star split)* At any site $x$ with 4 incident bonds $b_1, \dots, b_4$, setting $\mathbf{S}_{\mathrm{nb}} := \sum_{i=1}^4 \mathbf{S}_{y_i}$ (total spin $\le 2$), Anderson's star bound gives
  $$
  \sum_{i=1}^4 P_{b_i} = 1 - \mathbf{S}_x \cdot \mathbf{S}_{\mathrm{nb}} = 1 - \frac{1}{2}\Big((\mathbf{S}_x + \mathbf{S}_{\mathrm{nb}})^2 - \frac{3}{4} - \mathbf{S}_{\mathrm{nb}}^2\Big) \le 1 + \frac{3}{2} = \frac{5}{2} I,
  $$
  attained at $S_{\mathrm{nb}} = 2$, $S_{\mathrm{tot}} = \frac{3}{2}$. Summing over all $L^2$ sites (each bond counted twice) gives $\sum_{b \in \mathcal{B}_L} P_b \le \frac{5}{4} L^2 I$. For any $\alpha \in [1-\lambda, 1+\lambda]$, write $J_b = \alpha + (J_b - \alpha) \le \alpha + (J_b - \alpha)^+$. Since $0 \le P_b \le I$,
  $$
  \sum_{b \in \mathcal{B}_L} J_b P_b \le \frac{5}{4} \alpha L^2 I + \sum_{b \in \mathcal{B}_L} (J_b - \alpha)^+ I.
  $$
  For $\lambda > 0$ and $v_b \sim \mathrm{Unif}[-1,1]$, $\mathbb{E}[(1 + \lambda v_b - \alpha)^+] = \frac{(1 + \lambda - \alpha)^2}{4\lambda}$. Minimizing $\frac{5}{4}\alpha + \frac{(1+\lambda-\alpha)^2}{2\lambda}$ gives $\alpha = 1 - \frac{\lambda}{4} \in [1-\lambda, 1+\lambda]$ and value $\frac{5}{4} + \frac{15}{32}\lambda$ (which also holds at $\lambda = 0$).
- *(Edge-pair bound)* For any two bonds $b_1, b_2$ sharing a vertex and $J_1, J_2 \ge 0$, the exact operator norm of $J_1 P_{b_1} + J_2 P_{b_2}$ (using $P_{b_1} P_{b_2} P_{b_1} = \frac{1}{4} P_{b_1}$) is
  $$
  \|J_1 P_{b_1} + J_2 P_{b_2}\|_{\mathrm{op}} = \frac{J_1 + J_2 + \sqrt{J_1^2 - J_1 J_2 + J_2^2}}{2} \le \frac{J_1 + J_2 + \max(J_1, J_2)}{2} = \frac{3}{4}(J_1 + J_2) + \frac{1}{4}|J_1 - J_2|,
  $$
  since for $J_1 \ge J_2 \ge 0$, $J_1^2 - J_1 J_2 + J_2^2 = J_1^2 - J_2(J_1 - J_2) \le J_1^2$. Partition $\mathcal{B}_L$ into $L^2$ disjoint adjacent bond pairs (two pairs per site $x \in A$). Since $\mathbb{E}[J_1 + J_2] = 2$ and $\mathbb{E}[|J_1 - J_2|] = \lambda \mathbb{E}[|v_1 - v_2|] = \frac{2}{3}\lambda$, summing over all $L^2$ pairs gives $\frac{1}{L^2}\mathbb{E}\|\sum_b J_b P_b\|_{\mathrm{op}} \le \frac{3}{2} + \frac{1}{6}\lambda$.

Combining the tighter of the two $J$-bounds with Part 1 ($Q \sum_c P_c \le \frac{9}{8} Q L^2 I$) yields Part 2.

**Part 3.**
- *(Columnar-VBS trial state)* Let $|\Phi_{\mathrm{col}}\rangle = \bigotimes_{b \in M_{\mathrm{col}}} |s_b\rangle$, where $M_{\mathrm{col}}$ is the set of $L^2/2$ horizontal bonds with $x_1$ even. For $b \in M_{\mathrm{col}}$, $\langle P_b \rangle = 1$; for $b \notin M_{\mathrm{col}}$, its two endpoints lie in distinct singlets, so $\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle = 0$ and $\langle P_b \rangle = \frac{1}{4}$. For the columns:
  - $L^2/2$ horizontal columns with $x_1$ even: all 3 bonds belong to $M_{\mathrm{col}}$, so $\langle P_c \rangle = 1$.
  - $L^2/2$ horizontal columns with $x_1$ odd: the 3 bonds lie on 3 disjoint rows, each connecting two distinct singlets, so $\langle P_c \rangle = (\frac{1}{4})^3 = \frac{1}{64}$.
  - $L^2$ vertical columns: any 3 consecutive $x_1$-columns contain one even–odd pair (forming two horizontal singlets $(1,2)$ and $(3,4)$ on rows $y, y+1$, for which $\langle s_{12} s_{34} | P_{13} P_{24} | s_{12} s_{34} \rangle = |\langle s_{12} s_{34} | s_{13} s_{24} \rangle|^2 = \frac{1}{4}$) and one unpaired vertical bond (contributing $\frac{1}{4}$ independently), so $\langle P_c \rangle = \frac{1}{16}$.
  Summing gives $\frac{1}{L^2} \langle \Phi_{\mathrm{col}} | \sum_c P_c | \Phi_{\mathrm{col}} \rangle = \frac{1}{2} + \frac{1}{128} + \frac{1}{16} = \frac{73}{128}$, and $\frac{1}{L^2}\mathbb{E}\langle \Phi_{\mathrm{col}} | \sum_b J_b P_b | \Phi_{\mathrm{col}} \rangle = \frac{1}{2} + \frac{3}{2}\cdot\frac{1}{4} = \frac{7}{8}$.
- *(Disorder-adaptive $2\times 2$ plaquette-dimer trial state)* Since $L \ge 4$ is even, partition $\Lambda_L$ into $L^2/4$ disjoint $2\times 2$ plaquettes $p$. On each plaquette $p$, let $S_h(p) = v_{h_1} + v_{h_2}$ and $S_v(p) = v_{v_1} + v_{v_2}$ be the sums of the two horizontal and two vertical internal bond variables. Choose the two horizontal singlets on $p$ if $S_h(p) \ge S_v(p)$ and the two vertical singlets otherwise, forming $|\Phi_{\mathrm{adapt}}(v)\rangle$.
  - On each plaquette $p$, the 4 internal bonds contribute
    $$
    -\Big(2 + \lambda \max(S_h, S_v) + \frac{1}{4}(2 + \lambda \min(S_h, S_v))\Big) = -\frac{5}{2} - \frac{5}{8}\lambda(S_h + S_v) - \frac{3}{8}\lambda |S_h - S_v|,
    $$
    while the inter-plaquette bonds have mean $v_b = 0$ and $\langle P_b \rangle = \frac{1}{4}$, contributing $-1$ per plaquette on average. By symmetry $S_h - S_v = v_1 + v_2 - v_3 - v_4 \stackrel{d}{=} 2(U_1 + U_2 + U_3 + U_4 - 2)$ with $U_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}[0,1]$. Using the exact Irwin–Hall ($n=4$) density $f_4(s) = s^3/6$ on $[0,1]$ and $(-3s^3 + 12s^2 - 12s + 4)/6$ on $[1,2]$,
    $$
    \mathbb{E}[|v_1 + v_2 - v_3 - v_4|] = 4 \int_0^2 (2 - s) f_4(s)\,ds = 4\left(\frac{1}{20} + \frac{11}{60}\right) = \frac{14}{15}.
    $$
    Dividing by $4$ sites per plaquette gives the exact $J$-term density $-\frac{7}{8} - \frac{3\lambda}{32}\cdot\frac{14}{15} = -\frac{7}{8} - \frac{7}{80}\lambda$.
  - Because the H/V choices on distinct plaquettes are independent fair coins (prob. $\frac{1}{2}$ each), we evaluate $\mathbb{E}\langle \Phi_{\mathrm{adapt}}(v) | P_c | \Phi_{\mathrm{adapt}}(v) \rangle$ for any horizontal column $c = (b_1, b_2, b_3)$ (vertical is identical by symmetry):
    - *Intra-plaquette ($x_1$ even, $L^2/2$ columns):* $c$ intersects two vertically stacked plaquettes $P_1, P_2$ (two bonds in one, one bond in the other). In each plaquette, H gives $1$ and V gives $\frac{1}{4}$, so $\mathbb{E}\langle P_c \rangle = (\frac{1 + 1/4}{2})^2 = \frac{25}{64}$.
    - *Inter-plaquette ($x_1$ odd, $L^2/2$ columns):* the two bonds in the shared pair of adjacent plaquettes $(L_1, R_1)$ give $\frac{1}{4}$ if both $L_1 = R_1 = V$ (prob. $\frac{1}{4}$) and $\frac{1}{16}$ otherwise (prob. $\frac{3}{4}$), averaging to $\frac{7}{64}$; the third bond independently connects two distinct singlets and gives $\frac{1}{4}$, so $\mathbb{E}\langle P_c \rangle = \frac{7}{256}$.
    Summing over all $2L^2$ columns gives $\frac{1}{L^2}\mathbb{E}\langle \sum_c P_c \rangle = \frac{25}{64} + \frac{7}{256} = \frac{107}{256}$.
  - Comparing $-\frac{7}{8} - \frac{7}{80}\lambda - \frac{107}{256}Q < -\frac{7}{8} - \frac{73}{128}Q$ yields $\frac{39}{256}Q < \frac{7}{80}\lambda \iff Q < \frac{112}{195}\lambda$. $\square$

---

## 5. Theorem 3: Strict Disorder-Monotonicity, Efron–Stein Variance, Sub-Gaussian Self-Averaging, and Thermodynamic Limit

**Theorem 3.** *For every even $L \ge 4$, $Q \ge 0$, and $\lambda \in (0, 1]$:*
1. *(Joint concavity and strict disorder-monotonicity)* $E_{0,L}(v; Q)$ is jointly concave in $(v, Q) \in [-1,1]^{\mathcal{B}_L} \times [0,\infty)$. The disorder-averaged energy density $e_L(Q, \lambda)$ is concave and strictly decreasing in $\lambda \in [0, 1]$, with exact derivative
   $$
   \frac{\partial e_L(Q, \lambda)}{\partial \lambda} = -2\,\mathbb{E}\big[v_{b_0}\langle P_{b_0} \rangle_L\big] < 0 \qquad \forall \lambda \in (0, 1].
   $$
2. *(Exact Efron–Stein variance and McDiarmid sub-Gaussian concentration)*
   $$
   \mathrm{Var}\big(e_L(Q, \lambda; v)\big) \le \frac{2\lambda^2}{3 L^2}, \qquad \mathbb{P}\Big(\big|e_L(Q, \lambda; v) - e_L(Q, \lambda)\big| \ge t\Big) \le 2\exp\!\left(-\frac{L^2 t^2}{4\lambda^2}\right) \quad \forall t > 0.
   $$
   The identical variance and sub-Gaussian tail bounds hold for the finite-temperature free energy density $f_{L,\beta}(v) := -(\beta L^2)^{-1}\ln\operatorname{Tr}(e^{-\beta H_L(v)})$ uniformly in $\beta > 0$.
3. *(Deterministic thermodynamic limit and explicit boundary-cut rate)* The limit $e(Q, \lambda) := \lim_{L \to \infty,\, L\text{ even}} e_L(Q, \lambda)$ exists and coincides with the open-boundary limit $\inf_{M \ge 1} e_M^{\mathrm{open}}(Q, \lambda)$, satisfying
   $$
   0 \le e_L^{\mathrm{open}}(Q, \lambda) - e_L(Q, \lambda) \le \frac{2 + 6Q}{L} - \frac{4Q}{L^2}, \qquad e_L(Q, \lambda) \ge e(Q, \lambda) - \frac{2 + 6Q}{L}.
   $$
   Moreover, $e_L(Q, \lambda; v) \to e(Q, \lambda)$ almost surely along all even $L \to \infty$.

### Proof of Theorem 3

**Part 1.** Since $H_L(v; Q)$ is affine in $(v, Q)$, $E_{0,L}(v; Q) = \inf_{\|\psi\|=1} \langle \psi | H_L(v; Q) | \psi \rangle$ is the pointwise infimum of affine functions, hence jointly concave. Because $v \stackrel{d}{=} -v$, $e_L(Q, \lambda) = \mathbb{E}[e_L(Q, 1; \lambda v)]$ is concave and even in $\lambda \in [-1, 1]$, hence non-increasing on $[0, 1]$. For $\lambda \in (0, 1]$ and a.e. $v$ (so $J_b > 0$ for all $b$), Theorem 1 ensures the ground state $|\psi_0\rangle$ is simple, so Hellmann–Feynman gives $\partial_\lambda e_L(Q,\lambda;v) = -\frac{1}{L^2}\sum_b v_b \langle P_b \rangle_L$, and by lattice symmetry $\partial_\lambda e_L(Q,\lambda) = -2\mathbb{E}[v_{b_0}\langle P_{b_0}\rangle_L]$. Fixing $v_{\setminus b_0}$ with all other $J_b > 0$, as a function of $s = v_{b_0} \in (-1, 1)$, second-order perturbation theory gives
$$
\frac{\partial}{\partial s} \langle P_{b_0} \rangle_L(s) = 2\lambda \sum_{n \ge 1} \frac{|\langle \psi_n | P_{b_0} | \psi_0 \rangle|^2}{E_n - E_0} > 0,
$$
where strict positivity holds because $\sum_{n \ge 1} |\langle \psi_n | P_{b_0} | \psi_0 \rangle|^2 = \langle P_{b_0}^2 \rangle_L - \langle P_{b_0} \rangle_L^2 = \langle P_{b_0} \rangle_L (1 - \langle P_{b_0} \rangle_L) > 0$ by Theorem 1(3). Thus $s \mapsto \langle P_{b_0} \rangle_L(s)$ is strictly increasing on $(-1, 1)$. Since $v_{b_0}$ is symmetric with mean $0$, pairing $s > 0$ with $-s < 0$ yields $\mathbb{E}_{v_{b_0}}[v_{b_0}\langle P_{b_0}\rangle_L] = \frac{1}{2}\int_0^1 s\big(\langle P_{b_0}\rangle_L(s) - \langle P_{b_0}\rangle_L(-s)\big)\,ds > 0$, and taking $\mathbb{E}_{v_{\setminus b_0}}$ gives $\partial_\lambda e_L(Q,\lambda) < 0$.

**Part 2.** Changing a single bond variable from $v_b$ to $v_b' \in [-1, 1]$ changes $H_L$ by $-\lambda(v_b' - v_b) P_b$. Since $0 \le P_b \le I$, Weyl's inequality (and the Bogoliubov/Peierls variational bound for $F_{L,\beta}$) gives
$$
\big|e_L(v) - e_L(v^{(b)})\big| \le \frac{\lambda}{L^2} |v_b - v_b'| \le \frac{2\lambda}{L^2}, \qquad \big|f_{L,\beta}(v) - f_{L,\beta}(v^{(b)})\big| \le \frac{\lambda}{L^2} |v_b - v_b'| \le \frac{2\lambda}{L^2}.
$$
By the Efron–Stein inequality over the $2L^2$ independent variables $(v_b)$, using $\mathbb{E}[(v_b - v_b')^2] = 2\mathrm{Var}(v_b) = \frac{2}{3}$,
$$
\mathrm{Var}(e_L(v)) \le \frac{1}{2} \sum_{b \in \mathcal{B}_L} \mathbb{E}\big[(e_L(v) - e_L(v^{(b)}))^2\big] \le \frac{1}{2} \cdot 2L^2 \cdot \frac{\lambda^2}{L^4} \cdot \frac{2}{3} = \frac{2\lambda^2}{3 L^2}.
$$
By McDiarmid's bounded-differences inequality with $\sum_{b \in \mathcal{B}_L} c_b^2 = 2L^2 (2\lambda/L^2)^2 = 8\lambda^2/L^2$,
$$
\mathbb{P}\big(|e_L(v) - e_L| \ge t\big) \le 2\exp\!\left(-\frac{2 t^2}{8\lambda^2 / L^2}\right) = 2\exp\!\left(-\frac{L^2 t^2}{4\lambda^2}\right),
$$
and the identical calculation applies to $f_{L,\beta}(v)$ uniformly in $\beta > 0$.

**Part 3.** Let $H_{\mathrm{open}, M_1 \times M_2}(v)$ denote the restriction of $H$ to the open box $\{0, \dots, M_1-1\} \times \{0, \dots, M_2-1\}$, retaining only bonds and columns whose support lies entirely in the box. Because every dropped term $-J_b P_b \le 0$ and $-Q P_c \le 0$ is negative semidefinite, partitioning any rectangle into two sub-rectangles $R_1, R_2$ gives $H_{\mathrm{open}, R} \le H_{\mathrm{open}, R_1} + H_{\mathrm{open}, R_2}$. Taking ground-state energies and $\mathbb{E}$ yields exact 2D subadditivity of $a(M_1, M_2) := \mathbb{E}[E_0(H_{\mathrm{open}, M_1 \times M_2}(v))]$, which is bounded below by $-C M_1 M_2$ (Theorem 2). By the 2D Fekete subadditive lemma, $e(Q, \lambda) := \lim_{M \to \infty} M^{-2} a(M, M) = \inf_{M \ge 1} M^{-2} a(M, M)$ exists.

On the torus $\Lambda_L$ ($L \ge 4$ even), $H_{\mathrm{open}, L}(v) - H_L(v)$ consists of exactly $2L$ wrap-around bonds ($L$ at $x_1 = L-1$, $L$ at $x_2 = L-1$) and $6L - 4$ wrap-around columns ($L + 2(L-1) = 3L - 2$ horizontal and $3L - 2$ vertical). Since $0 \le P_b, P_c \le I$, $0 \le H_{\mathrm{open}, L}(v) - H_L(v) \le (\sum_{b \text{ wrap}} J_b + (6L-4)Q)I$. Taking ground-state energies and $\mathbb{E}$ (with $\mathbb{E}[J_b] = 1$) gives $0 \le e_L^{\mathrm{open}} - e_L \le \frac{2 + 6Q}{L} - \frac{4Q}{L^2}$, so $e_L \to e(Q,\lambda)$ and $e_L \ge e_L^{\mathrm{open}} - \frac{2+6Q}{L} \ge e(Q,\lambda) - \frac{2+6Q}{L}$. Finally, since $\sum_{L \ge 4 \text{ even}} 2\exp(-L^2 t^2/(4\lambda^2)) < \infty$ for every $t > 0$, Borel–Cantelli gives $e_L(Q,\lambda;v) \to e(Q,\lambda)$ almost surely. $\square$

---

## 6. Theorem 4: Exact Spin-Gap–Order-Parameter Trade-Off Inequality

**Theorem 4.** *Let $L \ge 4$ be even, $Q \ge 0$, $\lambda \in [0, 1]$, and let $v$ be any realization with $J_b > 0$ on a spanning tree of $\Lambda_L$. Let $\Delta E_1(v) := E_0(1; v) - E_0(0; v) > 0$ be the spin-$1$ excitation gap above the unique spin-$0$ ground state $|\psi_0\rangle$, and let $N^z := \sum_{x \in \Lambda_L} \epsilon_x S_x^z$ be the staggered magnetization operator. Then:*
1. *(Exact double-commutator identity and 6-spin spectrum)*
   $$
   \frac{1}{2} \langle \psi_0 | [N^z, [H_L(v), N^z]] | \psi_0 \rangle = \frac{4}{3} \sum_{b \in \mathcal{B}_L} J_b \left(\langle P_b \rangle_L - \frac{1}{4}\right) + Q \sum_{c \in \mathcal{C}_L} \langle \psi_0 | \mathcal{K}_c | \psi_0 \rangle,
   $$
   where $\mathcal{K}_c := \frac{1}{2}[N^z, [-P_c, N^z]]$ is a Hermitian rank-$3$ operator with exact minimal polynomial $x(x + 3)(x^2 - 3x - 3) = 0$, exact nonzero eigenvalues $\{-3,\, \frac{3 - \sqrt{21}}{2},\, \frac{3 + \sqrt{21}}{2}\}$ (each simple), and sharp rational operator bound $\|\mathcal{K}_c\|_{\mathrm{op}} = \frac{3 + \sqrt{21}}{2} < \frac{19}{5}$.
2. *(Quenched and disorder-averaged trade-off)*
   $$
   \Delta E_1(v)\, m_L^2(v) \le \frac{3}{L^2}\!\left(\frac{1}{L^2} \sum_{b \in \mathcal{B}_L} J_b + \frac{38}{5} Q\right), \qquad \mathbb{E}\big[\Delta E_1(v)\, m_L^2(v)\big] \le \frac{6 + \frac{114}{5} Q}{L^2}.
   $$
3. *(Corollaries)*
   - *(Anderson-tower gap collapse)* For any $c > 0$, $\mathbb{E}\big[\Delta E_1(v)\,\mathbf{1}_{\{m_L^2(v) \ge c\}}\big] \le \frac{6 + \frac{114}{5}Q}{c L^2}$.
   - *(Gap lower bound implies magnetic disorder)* If $\Delta E_1(v) \ge \gamma L^{-z}$ a.s. for some constants $\gamma > 0$ and $z < 2$ (in particular, if the system has a uniform spin gap $z = 0$), then $m_L^2(Q, \lambda) \le \frac{6 + \frac{114}{5}Q}{\gamma} L^{z - 2} \to 0$, so $(Q, \lambda)$ is magnetically disordered.

### Proof of Theorem 4

Since $|\psi_0\rangle$ has $S_{\mathrm{tot}} = 0$ and $N^z$ is a spin-$1$ (vector) operator, $N^z |\psi_0\rangle$ lies purely in the $S_{\mathrm{tot}} = 1$ sector (hence is orthogonal to $|\psi_0\rangle$). Its norm squared is, by $SU(2)$ invariance,
$$
\|N^z |\psi_0\rangle\|^2 = \langle \psi_0 | (N^z)^2 | \psi_0 \rangle = \frac{1}{3} \sum_{x, y \in \Lambda_L} \epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = \frac{1}{3} L^4 m_L^2(v) > 0.
$$
By the variational principle in the $S_{\mathrm{tot}} = 1$ sector and the exact identity $\langle \psi_0 | N^z (H_L - E_0) N^z | \psi_0 \rangle = \frac{1}{2}\langle \psi_0 | [N^z, [H_L, N^z]] | \psi_0 \rangle$,
$$
\Delta E_1(v) \le \frac{\frac{1}{2}\langle \psi_0 | [N^z, [H_L(v), N^z]] | \psi_0 \rangle}{\frac{1}{3} L^4 m_L^2(v)}.
$$

We evaluate the double commutator term by term. For any bond $b = \langle x, y \rangle$ ($x \in A, y \in B$), $N_b^z := S_x^z - S_y^z$ satisfies $[N_b^z, P_b] = -(S_x^+ S_y^- - S_x^- S_y^+)$ and
$$
\frac{1}{2}[N^z, [-P_b, N^z]] = \frac{1}{2}[N_b^z, [N_b^z, P_b]] = -2(S_x^x S_y^x + S_x^y S_y^y).
$$
By $SU(2)$ invariance of $|\psi_0\rangle$, $\langle S_x^x S_y^x + S_x^y S_y^y \rangle_L = \frac{2}{3}\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = -\frac{2}{3}(\langle P_b \rangle_L - \frac{1}{4})$, so the $J$-term contributes $\frac{4}{3}\sum_b J_b (\langle P_b \rangle_L - \frac{1}{4}) \le \sum_b J_b$.

For a 6-spin column $c = (b_1, b_2, b_3)$, let $N_c^z = N_{b_1}^z + N_{b_2}^z + N_{b_3}^z$, where $N_{b_k}^z = \epsilon_{x_k} S_{x_k}^z + \epsilon_{y_k} S_{y_k}^z$. On each bond $b_k$, in the singlet–triplet basis $\{|s\rangle, |t_0\rangle, |t_+\rangle, |t_-\rangle\}$, $N_{b_k}^z |s\rangle = |t_0\rangle$, $N_{b_k}^z |t_0\rangle = |s\rangle$, and $N_{b_k}^z |t_\pm\rangle = 0$. Writing $P_c = |sss\rangle\langle sss|$, we have
$$
N_c^z |sss\rangle = |t_0 s s\rangle + |s t_0 s\rangle + |s s t_0\rangle =: \sqrt{3}\,|e_2\rangle, \qquad (N_c^z)^2 |sss\rangle = 3|sss\rangle + 2\sqrt{3}\,|e_3\rangle,
$$
where $|e_1\rangle = |sss\rangle$, $|e_2\rangle = \frac{1}{\sqrt{3}}(|t_0 s s\rangle + |s t_0 s\rangle + |s s t_0\rangle)$, and $|e_3\rangle = \frac{1}{\sqrt{3}}(|t_0 t_0 s\rangle + |t_0 s t_0\rangle + |s t_0 t_0\rangle)$ are orthonormal. Therefore $\mathcal{K}_c = \frac{1}{2}[N_c^z, [N_c^z, P_c]] = \frac{1}{2}((N_c^z)^2 P_c + P_c (N_c^z)^2 - 2 N_c^z P_c N_c^z)$ vanishes on $\mathrm{span}\{|e_1\rangle, |e_2\rangle, |e_3\rangle\}^\perp$ and has the exact $3 \times 3$ matrix
$$
\mathcal{K}_c\big|_{\mathrm{span}\{|e_1\rangle, |e_2\rangle, |e_3\rangle\}} = \begin{pmatrix} 3 & 0 & \sqrt{3} \\ 0 & -3 & 0 \\ \sqrt{3} & 0 & 0 \end{pmatrix},
$$
whose characteristic polynomial is $(\mu + 3)(\mu^2 - 3\mu - 3)$, giving the exact nonzero eigenvalues $\{-3,\, \frac{3 - \sqrt{21}}{2},\, \frac{3 + \sqrt{21}}{2}\}$. Since $21 < (\frac{23}{5})^2 = \frac{529}{25}$, we have $\frac{3 + \sqrt{21}}{2} < \frac{19}{5}$.

Summing over all $|\mathcal{C}_L| = 2L^2$ columns gives $\frac{1}{2}\langle \psi_0 | [N^z, [H_L(v), N^z]] | \psi_0 \rangle \le \sum_b J_b + \frac{38}{5} Q L^2$, which directly yields Part 2 (using $\mathbb{E}[\sum_b J_b] = 2L^2$) and Part 3. $\square$

---

## 7. Theorem 5: Exact $U(1)$ Spin-Twist Diamagnetic Inequality and Two-Sided Spin-Stiffness Bounds

For any vector of bond-twist angles $\phi = (\phi_b)_{b \in \mathcal{B}_L} \in \mathbb{R}^{\mathcal{B}_L}$, define the $U(1)$-twisted bond projector on $b = \langle x, y \rangle$ ($x \in A, y \in B$) by
$$
P_b(\phi_b) := \frac{1}{4} - S_x^z S_y^z - \frac{1}{2}\big(e^{i\phi_b} S_x^+ S_y^- + e^{-i\phi_b} S_x^- S_y^+\big),
$$
the twisted column projector $P_c(\phi) := P_{b_1}(\phi_{b_1}) P_{b_2}(\phi_{b_2}) P_{b_3}(\phi_{b_3})$, and the twisted Hamiltonian $H_L(\phi; v) := -\sum_b J_b P_b(\phi_b) - Q \sum_c P_c(\phi)$ with ground-state energy $E_{0,L}(\phi; v)$. For a uniform twist $\phi_{\mathrm{unif}}(\vartheta)$ setting $\phi_b = \vartheta$ on all horizontal bonds (oriented left-to-right) and $\phi_b = 0$ on all vertical bonds, the spin stiffness (helicity modulus) is
$$
\rho_s(v) := \left.\frac{1}{L^2}\frac{\partial^2 E_{0,L}(\phi_{\mathrm{unif}}(\vartheta); v)}{\partial \vartheta^2}\right|_{\vartheta = 0}.
$$

**Theorem 5.** *For every even $L \ge 4$, $Q \ge 0$, $\lambda \in [0, 1]$, and every realization $v$ with $J_b > 0$ on a spanning tree of $\Lambda_L$:*
1. *(Exact $U(1)$ diamagnetic inequality)* For every bond-twist configuration $\phi \in \mathbb{R}^{\mathcal{B}_L}$,
   $$
   E_{0,L}(\phi; v) \ge E_{0,L}(0; v).
   $$
2. *(Deterministic nonnegativity and sharp upper bound on spin stiffness)*
   $$
   0 \le \rho_s(v) \le \frac{2}{3 L^2} \sum_{b \text{ horiz}} J_b \left(\langle P_b \rangle_L - \frac{1}{4}\right) + \frac{3 + \sqrt{21}}{4} Q \le \frac{1}{2 L^2} \sum_{b \text{ horiz}} J_b + \frac{19}{10} Q,
   $$
   and taking the disorder expectation yields
   $$
   0 \le \mathbb{E}[\rho_s(v)] \le \frac{1}{2} + \frac{3 + \sqrt{21}}{4} Q < \frac{1}{2} + \frac{19}{10} Q.
   $$

### Proof of Theorem 5

**Part 1.** Under the Marshall unitary $U_M$, the twisted bond projector $\tilde{P}_b(\phi_b) = U_M P_b(\phi_b) U_M^\dagger$ has diagonal entry $\frac{1}{2}$ and off-diagonal entries $\frac{1}{2} e^{\pm i\phi_b}$ whenever $\sigma_x \ne \sigma_y$ (and $0$ otherwise), so $|(\tilde{P}_b(\phi_b))_{\sigma', \sigma}| = (\tilde{P}_b(0))_{\sigma', \sigma}$ for every basis pair $(\sigma', \sigma)$. Because the three bonds $b_1, b_2, b_3$ of any column $c$ are vertex-disjoint, each matrix entry of $\tilde{P}_c(\phi) = \tilde{P}_{b_1}(\phi_{b_1})\tilde{P}_{b_2}(\phi_{b_2})\tilde{P}_{b_3}(\phi_{b_3})$ is a single product (with no summation over intermediate states) of one entry from each factor; hence
$$
\big|\big(\tilde{P}_c(\phi)\big)_{\sigma', \sigma}\big| = \big(\tilde{P}_c(0)\big)_{\sigma', \sigma} \qquad \forall \sigma', \sigma.
$$
Since $J_b \ge 0$ and $Q \ge 0$, the triangle inequality gives $|(-\tilde{H}_L(\phi; v))_{\sigma', \sigma}| \le (-\tilde{H}_L(0; v))_{\sigma', \sigma}$ entrywise. For any normalized state $|\psi\rangle$, letting $|\psi_+\rangle$ have entries $|\psi(\sigma)|$ (so $\||\psi_+\rangle\| = 1$),
$$
\langle \psi | (-\tilde{H}_L(\phi; v)) | \psi \rangle \le \sum_{\sigma', \sigma} |\psi(\sigma')|\, \big|(-\tilde{H}_L(\phi; v))_{\sigma', \sigma}\big|\, |\psi(\sigma)| \le \langle \psi_+ | (-\tilde{H}_L(0; v)) | \psi_+ \rangle \le -E_{0,L}(0; v).
$$
Taking the supremum over normalized $|\psi\rangle$ yields $-E_{0,L}(\phi; v) \le -E_{0,L}(0; v)$, i.e., $E_{0,L}(\phi; v) \ge E_{0,L}(0; v)$.

**Part 2.** Since $E_{0,L}(0; v)$ is simple (Theorem 1), $\vartheta \mapsto E_{0,L}(\phi_{\mathrm{unif}}(\vartheta); v)$ is smooth near $\vartheta = 0$ and attains a global minimum at $\vartheta = 0$ by Part 1, so $\rho_s(v) \ge 0$ deterministically. By second-order perturbation theory,
$$
\rho_s(v) = \frac{1}{L^2} \langle \psi_0 | H_L''(0) | \psi_0 \rangle - \frac{2}{L^2} \sum_{n \ge 1} \frac{|\langle \psi_n | H_L'(0) | \psi_0 \rangle|^2}{E_n - E_0} \le \frac{1}{L^2} \langle \psi_0 | H_L''(0) | \psi_0 \rangle,
$$
where $H_L''(0) = -\sum_{b \text{ horiz}} J_b P_b''(0) - Q \sum_{c \text{ horiz}} P_c''(0)$. For each horizontal bond $b = \langle x_L, x_R \rangle$, $P_b(\vartheta) = e^{-\frac{i\vartheta}{2} G_b} P_b e^{\frac{i\vartheta}{2} G_b}$ with $G_b := S_{x_L}^z - S_{x_R}^z$, so $-P_b''(0) = -(S_{x_L}^x S_{x_R}^x + S_{x_L}^y S_{x_R}^y)$ has expectation $\frac{2}{3}(\langle P_b \rangle_L - \frac{1}{4}) \le \frac{1}{2}$ in $|\psi_0\rangle$. For each of the $L^2$ horizontal columns $c = (b_1, b_2, b_3)$, $P_c(\vartheta) = e^{-\frac{i\vartheta}{2} G_c} P_c e^{\frac{i\vartheta}{2} G_c}$ with $G_c := G_{b_1} + G_{b_2} + G_{b_3}$, so $-P_c''(0) = \frac{1}{4}[G_c, [G_c, P_c]]$. Because $G_{b_k} = \pm N_{b_k}^z$ and swapping the two endpoints of any bond $b_k$ is a unitary that flips $N_{b_k}^z \mapsto -N_{b_k}^z$ while leaving $P_{b_k}$ invariant, $-P_c''(0)$ is unitarily equivalent to $\frac{1}{2}\mathcal{K}_c$. By Theorem 4(1), $\|-P_c''(0)\|_{\mathrm{op}} = \frac{3 + \sqrt{21}}{4} < \frac{19}{10}$. Summing over the $L^2$ horizontal bonds and $L^2$ horizontal columns and taking $\mathbb{E}$ (with $\mathbb{E}[\sum_{b \text{ horiz}} J_b] = L^2$) completes the proof. $\square$

---

## 8. Exact Rational Verification Summary

The standalone script `verify_certificate.py` (pure Python 3 standard library: `fractions.Fraction`, `sys`, `time`; zero floats, zero `math`; refuses `-O` with exit code `2`) certifies all five theorems via **20 exact positive checks** and **10 negative controls (NC1–NC10)** in `0.656s` (recorded verbatim in `check_output.txt`), including exact rational Sylvester-inertia eigenvalue brackets on the 6-site ($2\times 3$) random-bond $J$-$Q_3$ ladder, exact $64\times 64$ minimal-polynomial checks for $\mathcal{K}_c$ and $-P_c''(0)$, exact $4\times 4$ valence-bond enumerations for $\frac{73}{128}$ and $\frac{107}{256}$, and exact $40\times 40$ real-symmetric diamagnetic verification at $\phi_0 = \arctan(4/3)$.

## 9. Explicitly Open Targets

- **Main Task (OPEN):** Prove or disprove whether the set of magnetically disordered points $(Q, \lambda) \in (0, \infty) \times (0, 1]$ with $\lim_{L \to \infty} m_L^2(Q, \lambda) = 0$ has nonempty interior.
- **Milestone 1 (OPEN):** Prove that at $\lambda = 0$ there exists $Q > 0$ with $m_L^2(Q, 0) \to 0$.
- **Milestone 2 (OPEN):** Prove or disprove whether for every $(Q, \lambda) \in (0, \infty) \times (0, 1]$ exponential decay $\mathbb{E}|\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L| \le C e^{-|x-y|/\xi}$ is impossible.
