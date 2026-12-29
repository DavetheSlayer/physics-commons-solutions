# Certified Partial Progress on PC-91270 (Issue #11397)

**Problem.** Let $\mathcal{H} = (\mathbb{C}^2)^{\otimes 3} \cong \mathbb{C}^8$, and let $\mathcal{H}_0 \subset \mathrm{Herm}(\mathbb{C}^8)$ be the 63-dimensional real inner-product space of traceless Hermitian operators equipped with the Hilbert-Schmidt inner product $\langle A, B \rangle = \mathrm{Tr}(AB)$. Decompose $\mathcal{H}_0 = \mathcal{S} \oplus \mathcal{T}$ orthogonally as
$$\mathcal{S} = \mathcal{S}_1 \oplus \mathcal{S}_2 = \mathcal{S}_1 \oplus \mathcal{S}_{12} \oplus \mathcal{S}_{13} \oplus \mathcal{S}_{23}, \qquad \dim\mathcal{S}_1 = 9,\ \dim\mathcal{S}_{ij} = 9,\ \dim\mathcal{S} = 36,\ \dim\mathcal{T} = 27,$$
where $\mathcal{S}_1$, $\mathcal{S}_{ij}$, and $\mathcal{T}$ are the real spans of the Pauli strings of weight 1, weight 2 supported on qubits $\{i,j\}$, and weight 3, respectively. Let $\Pi_1, \Pi_2, \Pi_{ij}, \Pi_{\mathcal{S}}, \Pi_3$ (and $P_{\mathcal{S}}, P_{\mathcal{S}_2}, P_{\mathcal{S}_{ij}}, P_{\mathcal{T}}$) denote the corresponding orthogonal projectors.

A **measurement setting** is an orthonormal basis $B = \{\phi_1, \dots, \phi_8\}$ of $\mathbb{C}^8$. Its traceless measurement subspace is the 7-dimensional real subspace
$$\mathcal{A}^0(B) := \mathrm{span}_{\mathbb{R}}\{ Q_a : a = 1, \dots, 8 \} \subset \mathcal{H}_0, \qquad Q_a := |\phi_a\rangle\langle\phi_a| - \tfrac{1}{8}I_8,$$
with orthogonal projector $\Pi_{\mathcal{A}^0(B)}$. A list of $M$ settings $B_1, \dots, B_M$ is **sufficient** to determine all two-qubit marginals $(\rho_{12}, \rho_{13}, \rho_{23})$ of every 3-qubit state $\rho$ if and only if
$$\mathcal{S} \subseteq V := \sum_{i=1}^M \mathcal{A}^0(B_i).$$
We set $W := P_{\mathcal{T}}(V) = \sum_{i=1}^M P_{\mathcal{T}}(\mathcal{A}^0(B_i)) \subseteq \mathcal{T}$ and $d(B) := \dim P_{\mathcal{T}}(\mathcal{A}^0(B)) = 7 - \dim(\mathcal{A}^0(B) \cap \mathcal{S})$.

---

## Theorem 1 (Universal Pauli-Weight Identities, Exact $\alpha = 6$, and $d(B)=1$ Rigidity)

For any pure 3-qubit state $|\phi\rangle \in \mathbb{C}^8$, write $c_P = \langle\phi|P|\phi\rangle$ for each 3-qubit Pauli string $P \in \{I,X,Y,Z\}^{\otimes 3}$, and define the Pauli weight sums
$$w_1^{(j)}(|\phi\rangle) := \sum_{\alpha \in \{X,Y,Z\}} \langle\phi|\sigma_\alpha^{(j)}|\phi\rangle^2, \qquad w_2^{(ij)}(|\phi\rangle) := \sum_{\alpha,\beta \in \{X,Y,Z\}} \langle\phi|\sigma_\alpha^{(i)}\sigma_\beta^{(j)}|\phi\rangle^2,$$
$$w_k(|\phi\rangle) := \sum_{|P|=k} c_P^2 \quad (k=0,1,2,3).$$

1. **(Pure-state identities.)** For every pure state $|\phi\rangle \in \mathbb{C}^8$ and every permutation $(i,j,k)$ of $(1,2,3)$:
   $$w_2^{(ij)}(|\phi\rangle) = 1 + 2 w_1^{(k)}(|\phi\rangle) - w_1^{(i)}(|\phi\rangle) - w_1^{(j)}(|\phi\rangle) \in [0, 3],$$
   $$w_2(|\phi\rangle) = 3, \qquad w_1(|\phi\rangle) + w_3(|\phi\rangle) = 4, \qquad 1 \le w_3(|\phi\rangle) \le 4,$$
   with $w_3(|\phi\rangle) = 1 \iff w_1(|\phi\rangle) = 3 \iff |\phi\rangle$ is a product state $|u\rangle \otimes |v\rangle \otimes |w\rangle$.

2. **(Orthonormal-basis trace identities.)** For every orthonormal basis $B = \{\phi_1, \dots, \phi_8\}$ of $\mathbb{C}^8$ (entangled or not):
   $$\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_2) = 3, \qquad \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_1) + \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) = 4, \qquad 1 \le \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) \le 4.$$

3. **(Exact $\alpha = 6$ and $d(B)=1$ rigidity.)** For every orthonormal basis $B$ of $\mathbb{C}^8$,
   $$d(B) = \dim P_{\mathcal{T}}(\mathcal{A}^0(B)) \ge \lceil \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) \rceil \ge 1.$$
   Consequently, the maximum number $\alpha$ of linearly independent pairwise commuting traceless operators in $\mathcal{S}$ (appearing in Theorem 1 of Huang, Yang, and Zhou, arXiv:2610.36525) is **exactly $\alpha = 6$**. Moreover,
   $$d(B) = 1 \iff \dim(\mathcal{A}^0(B) \cap \mathcal{S}) = 6 \iff B \text{ is a local unitary product basis } (U_1 \otimes U_2 \otimes U_3)\{|000\rangle, \dots, |111\rangle\}.$$

### Proof of Theorem 1

**(1)** Let $\rho = |\phi\rangle\langle\phi|$. Because $\rho$ is pure, its Schmidt decomposition across the bipartition $k \mid ij$ implies that the reduced density matrices $\rho_k$ and $\rho_{ij}$ have identical nonzero spectra, hence equal purities: $\mathrm{Tr}(\rho_k^2) = \mathrm{Tr}(\rho_{ij}^2)$. Expanding both in the Pauli basis gives
$$\mathrm{Tr}(\rho_k^2) = \frac{1 + w_1^{(k)}}{2}, \qquad \mathrm{Tr}(\rho_{ij}^2) = \frac{1 + w_1^{(i)} + w_1^{(j)} + w_2^{(ij)}}{4}.$$
Equating these yields $2 + 2 w_1^{(k)} = 1 + w_1^{(i)} + w_1^{(j)} + w_2^{(ij)}$, i.e., $w_2^{(ij)} = 1 + 2w_1^{(k)} - w_1^{(i)} - w_1^{(j)}$. Since $0 \le w_1^{(m)} \le 1$ and $w_2^{(ij)} \ge 0$, we have $w_2^{(ij)} \in [0, 3]$. Summing over the three pairs $\{1,2\}, \{1,3\}, \{2,3\}$ cancels all $w_1^{(m)}$ terms and gives $w_2 = 3$. Since $1 = \mathrm{Tr}(\rho^2) = \frac{1}{8}(w_0 + w_1 + w_2 + w_3)$ with $w_0 = 1$ and $w_2 = 3$, we obtain $w_1 + w_3 = 4$. Since $w_1 = \sum_{m=1}^3 w_1^{(m)} \in [0, 3]$, it follows that $1 \le w_3 \le 4$, with $w_3 = 1 \iff w_1 = 3 \iff w_1^{(1)} = w_1^{(2)} = w_1^{(3)} = 1 \iff$ all three single-qubit marginals are pure $\iff |\phi\rangle$ is a product state.

**(2)** For any $H \in \mathcal{A}^0(B)$, $H$ is diagonal in $B$ with $\mathrm{Tr}(H) = 0$, so
$$\sum_{a=1}^8 \langle Q_a, H \rangle Q_a = \sum_{a=1}^8 \langle\phi_a|H|\phi_a\rangle |\phi_a\rangle\langle\phi_a| - \frac{\mathrm{Tr}(H)}{8} I_8 = H.$$
For $H \perp \mathcal{A}^0(B)$, $\langle Q_a, H \rangle = 0$ for all $a$. Thus $\{Q_a\}_{a=1}^8$ is a Parseval frame for $\mathcal{A}^0(B)$: $\Pi_{\mathcal{A}^0(B)} = \sum_{a=1}^8 |Q_a\rangle\langle Q_a|$. For any orthogonal subspace $U \subseteq \mathcal{H}_0$ spanned by a subset of the orthonormal Pauli operators $\{P/\sqrt{8}\}$,
$$\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)} \Pi_U) = \sum_{a=1}^8 \|\Pi_U(Q_a)\|_F^2 = \frac{1}{8} \sum_{a=1}^8 \sum_{P \in U} \langle\phi_a|P|\phi_a\rangle^2.$$
Applying Part (1) to each $|\phi_a\rangle$ and averaging over $a = 1, \dots, 8$ gives $\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_2) = 3$, $\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_1) + \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) = 4$, and $1 \le \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) \le 4$.

**(3)** The positive semidefinite operator $K := \Pi_{\mathcal{A}^0(B)} \Pi_3 \Pi_{\mathcal{A}^0(B)}$ has $\mathrm{rank}(K) = d(B)$ and $\|K\|_{\mathrm{op}} \le 1$, so $d(B) \ge \mathrm{Tr}(K) = \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) \ge 1$. If seven linearly independent pairwise commuting traceless Hermitian operators existed in $\mathcal{S}$, they would be simultaneously diagonalizable in an orthonormal basis $B$ of $\mathbb{C}^8$, yielding $\mathcal{A}^0(B) \subseteq \mathcal{S}$ and hence $d(B) = 0$, a contradiction. Since $\{ZII, IZI, IIZ, ZZI, ZIZ, IZZ\} \subset \mathcal{S}$ are six linearly independent commuting operators, $\alpha = 6$ exactly.

Finally, suppose $d(B) = 1$. Then $1 \le \mathrm{Tr}(K) \le d(B) = 1$, forcing $\mathrm{Tr}(K) = 1$ and hence $w_3(|\phi_a\rangle) = 1$ for every $a = 1, \dots, 8$. By Part (1), every $|\phi_a\rangle$ is a product state with unit Bloch vectors $(\vec{r}_{a,1}, \vec{r}_{a,2}, \vec{r}_{a,3}) \in (S^2)^3$. Its weight-3 projection is the nonzero pure tensor
$$P_{\mathcal{T}}(Q_a) = \frac{1}{8}(\vec{r}_{a,1}\cdot\vec{\sigma}) \otimes (\vec{r}_{a,2}\cdot\vec{\sigma}) \otimes (\vec{r}_{a,3}\cdot\vec{\sigma}).$$
Since all eight nonzero pure tensors lie in the 1-dimensional space $P_{\mathcal{T}}(\mathcal{A}^0(B))$, they are mutually proportional: there exist unit vectors $\vec{e}_1, \vec{e}_2, \vec{e}_3 \in S^2$ such that $\vec{r}_{a,1}\otimes\vec{r}_{a,2}\otimes\vec{r}_{a,3} = \pm \vec{e}_1\otimes\vec{e}_2\otimes\vec{e}_3$ for every $a$. By uniqueness of rank-1 tensor factorization up to scalars and unit norm $\|\vec{r}_{a,j}\| = \|\vec{e}_j\| = 1$, we have $\vec{r}_{a,j} \in \{+\vec{e}_j, -\vec{e}_j\}$ for all $a, j$. Thus $B$ is the local unitary product basis with Bloch axes $(\vec{e}_1, \vec{e}_2, \vec{e}_3)$. Conversely, any local unitary product basis clearly has $d(B) = 1$. $\square$

---

## Theorem 2 (Exact Stabilizer Minimum $M_{\min}^{\mathrm{stab}} = 9$ and Complete Product-Vector Basis Impossibility $M_{\min}^{\mathrm{prod}} = 7$)

### Lemma 2.1 (Pure-Tensor Contraction Lemma)
Let $\{T_k\}_{k=1}^N \subset \mathbb{R}^3 \otimes \mathbb{R}^3 \otimes \mathbb{R}^3$ be tensors factoring across the bipartition $1 \mid 23$ as $T_k = \vec{a}_k \otimes C_k$ with $\vec{a}_k \in \mathbb{R}^3 \setminus \{0\}$ and $C_k \in \mathbb{R}^3 \otimes \mathbb{R}^3$. Then
$$\dim \mathrm{span}_{\mathbb{R}}\{T_1, \dots, T_N\} \ge \dim \mathrm{span}_{\mathbb{R}}\{C_1, \dots, C_N\}.$$
Analogous inequalities hold for factorizations across $2 \mid 13$ and $3 \mid 12$.

*Proof.* Set $r := \dim\mathrm{span}_{\mathbb{R}}\{C_1, \dots, C_N\}$ and choose indices $k_1, \dots, k_r$ such that $C_{k_1}, \dots, C_{k_r}$ are linearly independent. Suppose $\sum_{m=1}^r \lambda_m (\vec{a}_{k_m} \otimes C_{k_m}) = 0$ for scalars $\lambda_m \in \mathbb{R}$. For every linear functional $\ell \in (\mathbb{R}^3)^*$, applying $\ell \otimes \mathrm{id} \otimes \mathrm{id}$ yields
$$\sum_{m=1}^r (\lambda_m \ell(\vec{a}_{k_m})) C_{k_m} = 0.$$
Linear independence of $\{C_{k_m}\}$ forces $\lambda_m \ell(\vec{a}_{k_m}) = 0$ for all $m$ and all $\ell \in (\mathbb{R}^3)^*$. Because each $\vec{a}_{k_m} \neq 0$, there exists $\ell$ with $\ell(\vec{a}_{k_m}) \neq 0$, whence $\lambda_m = 0$ for all $m$. Thus $\{T_{k_m}\}_{m=1}^r$ are linearly independent. $\square$

### Statement of Theorem 2
1. **(Stabilizer and LU-stabilizer bases.)** Let $B_1, \dots, B_M$ be arbitrary local-unitary-equivalent stabilizer bases, i.e., $B_i = (U_{i,1} \otimes U_{i,2} \otimes U_{i,3}) B_{\mathrm{stab}, i}$. Then every $B_i$ satisfies $\dim P_{\mathcal{S}_2}(\mathcal{A}^0(B_i)) = 3$. Consequently, $M$ such bases satisfy $\dim P_{\mathcal{S}_2}(V) \le 3M$, so sufficiency requires $M \ge 9$. Since nine local Pauli product bases suffice, $M_{\min}^{\mathrm{stab}} = 9$. For $M = 6$, $\dim(V \cap \mathcal{S}) \le 27$, which is sharp (attained by $\{XXX, YYY, ZZZ, XYZ, YZX, ZXY\}$).

2. **(All product-vector bases.)** Let $B_1, \dots, B_M$ be **any** $M$ orthonormal bases of $\mathbb{C}^8$ consisting entirely of product states $|u_{ia}\rangle \otimes |v_{ia}\rangle \otimes |w_{ia}\rangle$ (covering all local product bases, all feed-forward schemes of arbitrary depth, and all non-tree complete product bases). Setting $r := \max(\dim P_{\mathcal{S}_{12}}(V), \dim P_{\mathcal{S}_{13}}(V), \dim P_{\mathcal{S}_{23}}(V))$, we have
   $$\dim(W) \ge r, \qquad \dim(V \cap \mathcal{S}) \le \min(9 + 3r,\ 7M - r).$$
   For $M = 6$,
   $$\dim(V \cap \mathcal{S}) \le \max_{r \in \{0,\dots,9\}} \min(9 + 3r,\ 42 - r) = 33 < 36,$$
   an unconditional deficit of at least 3 dimensions. Together with the proposer's 7-basis feed-forward construction (certified over $\mathbb{Q}$), this proves $M_{\min}^{\mathrm{prod}} = 7$.

### Proof of Theorem 2
**(1)** Because local unitaries $U_1 \otimes U_2 \otimes U_3$ preserve each weight subspace $\mathcal{S}_1, \mathcal{S}_2, \mathcal{T}$, it suffices to consider Pauli stabilizer bases. Each 3-qubit stabilizer basis corresponds to a Lagrangian subspace $L \subset \mathbb{F}_2^6$ of 7 non-identity commuting Pauli strings, so $\mathcal{A}^0(B) = \mathrm{span}_{\mathbb{R}}(L)$. For any basis vector $|\phi_a\rangle$ of $B$, $\langle\phi_a|P|\phi_a\rangle \in \{\pm 1\}$ for $P \in L$ and $0$ otherwise. By Theorem 1(1), $3 = w_2(|\phi_a\rangle) = |\{P \in L : |P| = 2\}|$, so every stabilizer basis contains **exactly 3** weight-2 Pauli strings. (Exhaustive enumeration of all 135 Lagrangian subspaces of $\mathbb{F}_2^6$ confirms $(w_1, w_2, w_3) \in \{(0,3,4), (1,3,3), (3,3,1)\}$ with exact counts $54, 54, 27$.) Therefore $\dim P_{\mathcal{S}_2}(\mathcal{A}^0(B_i)) = 3$, giving $\dim P_{\mathcal{S}_2}(V) \le 3M$; since $\dim\mathcal{S}_2 = 27$, sufficiency requires $M \ge 9$. For $M = 6$, $\dim(V \cap \mathcal{S}) \le \dim\mathcal{S}_1 + \dim P_{\mathcal{S}_2}(V) \le 9 + 18 = 27$, attained by the six local Pauli bases $\{XXX, YYY, ZZZ, XYZ, YZX, ZXY\}$.

**(2)** Each product basis vector $|\phi_{ia}\rangle$ has unit Bloch vectors $(\vec{a}_{ia}, \vec{b}_{ia}, \vec{c}_{ia}) \in (S^2)^3$, with $P_{\mathcal{S}_{12}}(Q_{ia}) \propto \vec{a}_{ia}\otimes\vec{b}_{ia}$, $P_{\mathcal{S}_{13}}(Q_{ia}) \propto \vec{a}_{ia}\otimes\vec{c}_{ia}$, $P_{\mathcal{S}_{23}}(Q_{ia}) \propto \vec{b}_{ia}\otimes\vec{c}_{ia}$, and $P_{\mathcal{T}}(Q_{ia}) \propto \vec{a}_{ia}\otimes\vec{b}_{ia}\otimes\vec{c}_{ia}$. Applying Lemma 2.1 across all three cuts yields $\dim(W) \ge \dim P_{\mathcal{S}_{ij}}(V)$ for every pair $\{i,j\}$, hence $\dim(W) \ge r$. On the one hand, $V \cap \mathcal{S} \subseteq P_{\mathcal{S}}(V) \subseteq \mathcal{S}_1 \oplus P_{\mathcal{S}_{12}}(V) \oplus P_{\mathcal{S}_{13}}(V) \oplus P_{\mathcal{S}_{23}}(V)$, so $\dim(V \cap \mathcal{S}) \le 9 + 3r$. On the other hand, by rank-nullity for $P_{\mathcal{T}}|_V : V \to W$, $\dim(V \cap \mathcal{S}) = \dim(V) - \dim(W) \le 7M - r$. For $M = 6$, for $r \le 8$ we have $9 + 3r \le 33$, and for $r = 9$ we have $42 - r = 33$; thus $\dim(V \cap \mathcal{S}) \le 33 < 36$. $\square$

*Remark (Complete product-basis combinatorial census).* Unlike 2-qubit product bases, not every complete 3-qubit orthonormal product basis is a feed-forward tree. Modeling the three qubit orthogonality graphs on $K_8$ via partitions of $\{0,1\}^2$ (Bell$(4) = 15$, $15^3 = 3375$ triples), exact enumeration in `verify_certificate.py` yields **186** valid complete product-basis covers: **178** feed-forward tree covers and **8** non-tree (domino) covers (explicitly realized over $\mathbb{Q}$ with $d(B) = 4, \mathrm{rank}(P_{\mathcal{S}_2}) = 6$). Theorem 2 rules out all 186 types uniformly because Lemma 2.1 depends only on the product structure of individual basis vectors.

---

## Theorem 3 (Fixed-Cut Biseparable and Hybrid Product / Stabilizer / Entangled Impossibility)

Let $B_1, \dots, B_6$ be six orthonormal bases of $\mathbb{C}^8$, and $V = \sum_{i=1}^6 \mathcal{A}^0(B_i)$.

1. **(Fixed-cut biseparable bases.)** If every vector $|\phi_{ia}\rangle$ is biseparable across a common bipartition (say $1 \mid 23$, allowing arbitrary 2-qubit entanglement on qubits $\{2,3\}$), then
   $$\dim(V \cap \mathcal{S}) \le \max_{r_{23} \in \{0,\dots,9\}} \min(27 + r_{23},\ 42 - r_{23}) = 34 < 36.$$

2. **(Five product-vector bases + one arbitrary entangled basis.)** If $B_1, \dots, B_5$ are product-vector bases and $B_6$ is **any** orthonormal basis of $\mathbb{C}^8$ (arbitrarily entangled across all three qubits), then
   $$\dim(V \cap \mathcal{S}) \le \max_{r \in \{0,\dots,9\}} \min(16 + 3r,\ 42 - r) = 35 < 36.$$

3. **(Decoupled-basis budget.)** Call a basis $B$ **$\mathcal{S}/\mathcal{T}$-decoupled** if $\mathcal{A}^0(B) = (\mathcal{A}^0(B) \cap \mathcal{S}) \oplus (\mathcal{A}^0(B) \cap \mathcal{T})$. Every LU-equivalent stabilizer basis is $\mathcal{S}/\mathcal{T}$-decoupled, with $d(B) = 3$ (Bell-type) or $d(B) = 4$ (GHZ-type) when entangled. If $B_1, \dots, B_p$ are **arbitrary** (possibly genuinely entangled) bases and $B_{p+1}, \dots, B_6$ are $q = 6 - p$ $\mathcal{S}/\mathcal{T}$-decoupled bases, then
   $$\dim(V \cap \mathcal{S}) \le 7p + \sum_{j=p+1}^6 (7 - d(B_j)) = 42 - \sum_{j=p+1}^6 d(B_j).$$
   In particular, $\mathcal{S} \not\subseteq V$ whenever:
   - $q \ge 3$ bases are entangled LU-stabilizer bases and the other $6-q$ are arbitrary entangled bases ($\dim(V \cap \mathcal{S}) \le 42 - 3q \le 33$); or
   - $q = 2$ bases are GHZ-type LU-stabilizer bases and the other $4$ are arbitrary entangled bases ($\dim(V \cap \mathcal{S}) \le 34$).

   The first bound, $42 - 3q$, holds more generally whenever the $q$ decoupled bases satisfy $d(B_j) \ge 3$. It does **not** hold for general entangled $\mathcal{S}/\mathcal{T}$-decoupled bases (see the counterexample in the proof below). Every entangled basis is not a local unitary product basis, so it has $d(B) \ge 2$ by Theorem 1(3). Hence any 6-basis scheme with $q$ general entangled $\mathcal{S}/\mathcal{T}$-decoupled bases and $6-q$ arbitrary bases satisfies only
   $$\dim(V \cap \mathcal{S}) \le 42 - 2q,$$
   which gives $\dim(V \cap \mathcal{S}) \le 34 < 36$ for $q \ge 4$, but for $q = 3$ gives only the trivial bound $36$.

4. **(Complete product + LU-stabilizer hybrid impossibility.)** If each of $B_1, \dots, B_6$ is either a product-vector basis or an LU-equivalent stabilizer basis, then $\dim(V \cap \mathcal{S}) \le 35 < 36$.

### Proof of Theorem 3

**(1)** Every state $|\phi_{ia}\rangle = |u_{ia}\rangle_1 \otimes |\psi_{ia}\rangle_{23}$ has $P_{\mathcal{T}}(Q_{ia}) \propto \vec{a}_{ia} \otimes C_{ia}^{(23)}$ with $\vec{a}_{ia} \in S^2$ and $P_{\mathcal{S}_{23}}(Q_{ia}) \propto C_{ia}^{(23)}$. By Lemma 2.1, $\dim(W) \ge r_{23} := \dim P_{\mathcal{S}_{23}}(V)$, so $\dim(V \cap \mathcal{S}) = \dim(V) - \dim(W) \le 42 - r_{23}$. Meanwhile, $V \cap \mathcal{S} \subseteq \mathcal{S}_1 \oplus \mathcal{S}_{12} \oplus \mathcal{S}_{13} \oplus P_{\mathcal{S}_{23}}(V)$, giving $\dim(V \cap \mathcal{S}) \le 27 + r_{23}$. Optimizing over $r_{23} \in \{0, \dots, 9\}$ gives $\dim(V \cap \mathcal{S}) \le 34$ (attained at $r_{23} \in \{7, 8\}$).

**(2)** Let $V_{\mathrm{prod}} = \sum_{i=1}^5 \mathcal{A}^0(B_i)$ and $r = \max_{j<k} \dim P_{\mathcal{S}_{jk}}(V_{\mathrm{prod}})$. By Lemma 2.1, $\dim(W) \ge \dim P_{\mathcal{T}}(V_{\mathrm{prod}}) \ge r$, so $\dim(V \cap \mathcal{S}) \le 42 - r$. Meanwhile, $\dim P_{\mathcal{S}_2}(\mathcal{A}^0(B_6)) \le \dim\mathcal{A}^0(B_6) = 7$, so $\dim P_{\mathcal{S}_2}(V) \le 3r + 7$ and hence $\dim(V \cap \mathcal{S}) \le 9 + (3r + 7) = 16 + 3r$. For $r \le 6$, $16 + 3r \le 34$; for $r \ge 7$, $42 - r \le 35$. Thus $\dim(V \cap \mathcal{S}) \le 35 < 36$.

**(3)** Write $U_1 = \sum_{i=1}^p \mathcal{A}^0(B_i)$ and $U_2 = \sum_{j=p+1}^6 \mathcal{A}^0(B_j) = S_2 \oplus T_2$, where $S_2 = \sum_{j=p+1}^6 (\mathcal{A}^0(B_j) \cap \mathcal{S})$ and $T_2 = \sum_{j=p+1}^6 (\mathcal{A}^0(B_j) \cap \mathcal{T})$. Every $x \in (U_1 + U_2) \cap \mathcal{S}$ satisfies $x = P_{\mathcal{S}}(x) \in P_{\mathcal{S}}(U_1) + S_2$, whence
$$\dim(V \cap \mathcal{S}) \le \dim P_{\mathcal{S}}(U_1) + \dim(S_2) \le 7p + \sum_{j=p+1}^6 (7 - d(B_j)) = 42 - \sum_{j=p+1}^6 d(B_j).$$
Substituting $d(B_j) \ge 3$ for entangled LU-stabilizer bases and $d(B_j) = 4$ for GHZ-type bases gives the stated bounds.

The same substitution with $d(B_j) \ge 2$ gives the bound $42 - 2q$ for general entangled decoupled bases.

**Counterexample to the unrestricted $42 - 3q$ bound.** Let $B_*$ be the orthonormal basis given in the review,
$$B_* = \left\{|00\rangle,\ |11\rangle,\ \tfrac{|01\rangle+|10\rangle}{\sqrt{2}},\ \tfrac{|01\rangle-|10\rangle}{\sqrt{2}}\right\} \otimes \{|0\rangle,\ |1\rangle\},$$
which is entangled across qubits 1 and 2. The projectors onto the two-qubit vectors satisfy
$$|00\rangle\langle 00| - |11\rangle\langle 11| = \tfrac12 (ZI + IZ), \qquad |00\rangle\langle 00| + |11\rangle\langle 11| = \tfrac12 (II + ZZ),$$
$$\tfrac12\left(|01\rangle + |10\rangle\right)\left(\langle 01| + \langle 10|\right) - \tfrac12\left(|01\rangle - |10\rangle\right)\left(\langle 01| - \langle 10|\right) = \tfrac12 (XX + YY),$$
and the sum of the last two projectors is $\tfrac12(II-ZZ)$. The operators diagonal in $\{|0\rangle,|1\rangle\}$ are $\mathrm{span}\{I,Z\}$. Therefore
$$\mathcal{A}^0(B_*) \cap \mathcal{S} = \mathrm{span}_{\mathbb{R}}\{ZII+IZI,\ ZZI,\ XXI+YYI,\ IIZ,\ ZIZ+IZZ\},$$
$$\mathcal{A}^0(B_*) \cap \mathcal{T} = \mathrm{span}_{\mathbb{R}}\{ZZZ,\ XXZ+YYZ\}.$$
These seven operators are linearly independent, and together they span the space of real traceless operators diagonal in $B_*$, namely $\mathcal{A}^0(B_*)$. Thus $B_*$ is $\mathcal{S}/\mathcal{T}$-decoupled with $d(B_*) = 2 < 3$.

Local rotations and permutations of the qubits preserve every weight subspace and therefore preserve decoupledness and $d(B)$. The following six rotated and relabelled copies have the indicated bases of $\mathcal{A}^0 \cap \mathcal{S}$ and $\mathcal{A}^0 \cap \mathcal{T}$:

| Copy | Basis of $\mathcal{A}^0 \cap \mathcal{S}$ | Basis of $\mathcal{A}^0 \cap \mathcal{T}$ |
| --- | --- | --- |
| 1 | $\mathrm{IYI} + \mathrm{ZII},\ \mathrm{ZYI},\ \mathrm{XZI} + \mathrm{YXI},\ \mathrm{IIX},\ \mathrm{IYX} + \mathrm{ZIX}$ | $\mathrm{ZYX},\ \mathrm{XZX} + \mathrm{YXX}$ |
| 2 | $\mathrm{IIX} + \mathrm{XII},\ \mathrm{XIX},\ \mathrm{YIY} + \mathrm{ZIZ},\ \mathrm{IZI},\ \mathrm{IZX} + \mathrm{XZI}$ | $\mathrm{XZX},\ \mathrm{YZY} + \mathrm{ZZZ}$ |
| 3 | $\mathrm{IIY} + \mathrm{IYI},\ \mathrm{IYY},\ \mathrm{IXX} + \mathrm{IZZ},\ \mathrm{YII},\ \mathrm{YIY} + \mathrm{YYI}$ | $\mathrm{YYY},\ \mathrm{YXX} + \mathrm{YZZ}$ |
| 4 | $\mathrm{IIZ} + \mathrm{YII},\ \mathrm{YIZ},\ \mathrm{XIY} + \mathrm{ZIX},\ \mathrm{IXI},\ \mathrm{IXZ} + \mathrm{YXI}$ | $\mathrm{YXZ},\ \mathrm{XXY} + \mathrm{ZXX}$ |
| 5 | $\mathrm{IIY} + \mathrm{ZII},\ \mathrm{ZIY},\ \mathrm{XIZ} + \mathrm{YIX},\ \mathrm{IXI},\ \mathrm{IXY} + \mathrm{ZXI}$ | $\mathrm{ZXY},\ \mathrm{XXZ} + \mathrm{YXX}$ |
| 6 | $\mathrm{IZI} + \mathrm{ZII},\ \mathrm{ZZI},\ \mathrm{XXI} + \mathrm{YYI},\ \mathrm{IIY},\ \mathrm{IZY} + \mathrm{ZIY}$ | $\mathrm{ZZY},\ \mathrm{XXY} + \mathrm{YYY}$ |

Each row is obtained from $B_*$ by a permutation of the three qubits and a cyclic permutation of the Pauli axes $(X,Y,Z)$ on each qubit; such a cyclic permutation is a proper rotation and is implemented by a single-qubit unitary. Exact Gaussian elimination over $\mathbb{Q}$ (verifier Section 7) gives, for the sum $V$ of these six subspaces,
$$\dim(V) = 39, \qquad \dim P_{\mathcal{T}}(V) = 12, \qquad \dim(V \cap \mathcal{S}) = 39 - 12 = 27 > 24 = 42 - 3\cdot 6.$$
This agrees with the valid general bound $42 - 2\cdot 6 = 30$. This particular family still does not span $\mathcal{S}$.

**(4)** Move any local-unitary product basis (stabilizer with $d = 1$) into the product-vector group, leaving $p$ product-vector bases and $q = 6 - p$ entangled LU-stabilizer bases. For $q \ge 3$ ($p \in \{0,1,2,3\}$), Part (3) gives $\dim(V \cap \mathcal{S}) \le 42 - 3q \le 33$. For $p = 6$ ($q = 0$), Theorem 2(2) gives $\le 33$. For $p = 5$ ($q = 1$), Part (2) gives $\le 35$ (sharpening to $\max_r \min(12+3r, 42-r) = 34$). For $p = 4$ ($q = 2$), since each LU-stabilizer basis has $\dim P_{\mathcal{S}_2}(\mathcal{A}^0(B_j)) = 3$, the two stabilizer bases contribute at most $6$ to $\mathcal{S}_2$, so $\dim(V \cap \mathcal{S}) \le \max_r \min(9 + 6 + 3r, 42 - r) = 35 < 36$. $\square$

---

## Theorem 4 (Universal Spectral Overlap, Frame-Conditioning, and 3-Body Compression Obstructions for General Entangled 6-Basis Schemes)

Suppose $B_1, \dots, B_6$ are **any** six orthonormal bases of $\mathbb{C}^8$ (arbitrarily entangled) satisfying $\mathcal{S} \subseteq V = \sum_{i=1}^6 \mathcal{A}^0(B_i)$. Let $W = P_{\mathcal{T}}(V)$, $\Delta := 42 - \dim(V) \ge 0$, and let $M := \sum_{i=1}^6 \Pi_{\mathcal{A}^0(B_i)}$ be the frame operator on $V$. Then:

1. **(3-body compression law.)** $\dim(W) + \Delta = 6$; in particular $\dim(W) \le 6$, and all 48 basis vectors $|\phi_{ia}\rangle$ must lie in the common real quadratic variety $\mathcal{X}_W = \{|\phi\rangle \in \mathbb{CP}^7 : P_{\mathcal{T}}(|\phi\rangle\langle\phi|) \in W\}$ cut out by $27 - \dim(W) \ge 21$ real quadratic equations in $\mathbb{CP}^7$ ($\dim_{\mathbb{R}}\mathbb{CP}^7 = 14$). These equations need not be independent as constraints on $\mathbb{CP}^7$; the number of equations is not a statement about the codimension of $\mathcal{X}_W$.

2. **(Mandatory subspace overlap.)**
   $$\lambda_{\min}(\Pi_2 M \Pi_2) \le \frac{2}{3}, \qquad \lambda_{\max}(M) \ge \frac{24}{9 + \dim(W)} \ge \frac{8}{5},$$
   and the maximum pairwise subspace overlap $\delta := \max_{1 \le i < j \le 6} \|\Pi_{\mathcal{A}^0(B_i)} \Pi_{\mathcal{A}^0(B_j)}\|_{\mathrm{op}}$ MUST satisfy
   $$\delta \ge \frac{3}{25} = 0.12.$$
   In particular, no six mutually unbiased bases ($\delta = 0$) and no six weakly overlapping bases ($\delta < 3/25$) can span $\mathcal{S}$.

3. **(Mandatory reconstruction-norm floor.)** For any unbiased linear reconstruction $P = \sum_{i=1}^6 \sum_{a=1}^8 c_{ia}(P) |\phi_{ia}\rangle\langle\phi_{ia}|$ of the 36 orthonormal Pauli basis elements $P \in \mathcal{S}$ ($\|P\|_F = 1$), the Frobenius norm squared of the coefficient matrix $X = (c_{ia}(P))$ satisfies
   $$\|X\|_F^2 \ge \mathrm{Tr}(\Pi_{\mathcal{S}} M^+ \Pi_{\mathcal{S}}) = \mathrm{Tr}(\Pi_1 M^+ \Pi_1) + \mathrm{Tr}(\Pi_2 M^+ \Pi_2) \ge \frac{9}{2} + \frac{81}{2} = 45.$$

### Proof of Theorem 4

**(1)** Since $\mathcal{S} \subseteq V$, $V \cap \mathcal{S} = \mathcal{S}$ has dimension 36. Rank-nullity for $P_{\mathcal{T}}|_V : V \to W$ gives $36 = \dim(V) - \dim(W) = (42 - \Delta) - \dim(W)$, i.e., $\dim(W) + \Delta = 6$.

For every basis vector, $|\phi_{ia}\rangle\langle\phi_{ia}| - \tfrac18 I_8 \in V$, so $P_{\mathcal{T}}(|\phi_{ia}\rangle\langle\phi_{ia}|) \in W$. If $L_1, \dots, L_{27-\dim W}$ is a basis of the orthogonal complement of $W$ in $\mathcal{T}$, then in homogeneous coordinates $z \in \mathbb{C}^8 \setminus \{0\}$ the set $\mathcal{X}_W$ is the common zero set of the real homogeneous quadratic polynomials $\langle z|L_k|z\rangle$. The functionals $L_k$ are linearly independent on $\mathcal{T}$, but this does not imply that the resulting equations impose independent conditions on projective space. No codimension is claimed: a nonempty subset of $\mathbb{CP}^7$ has real dimension at least $0$, so its codimension cannot exceed $14$, and codimension $21$ is impossible.

For an explicit example of redundant equations, let $W_0 = \mathrm{span}_{\mathbb{R}}\{XXX, YYY, ZZZ, XXY, XYX, YXX\} \subset \mathcal{T}$. (This is an illustrative 6-dimensional subspace, not asserted to arise from a sufficient six-basis scheme.) The 21 remaining weight-3 Pauli strings define equations that all eight computational-basis vectors satisfy. At $|000\rangle$, the differentials of these 21 equations have rank only 13 (verifier Section 7).

**(2)** By Theorem 1(2), $\mathrm{Tr}(M \Pi_2) = \sum_{i=1}^6 3 = 18$, so the 27 eigenvalues of $\Pi_2 M \Pi_2$ on $\mathcal{S}_2$ have average $18/27 = 2/3$, giving $\lambda_{\min}(\Pi_2 M \Pi_2) \le 2/3$. Since $\mathrm{range}(M) = V = \mathcal{S}_1 \oplus \mathcal{S}_2 \oplus W$ and $\mathrm{Tr}(M) = 6 \times 7 = 42$, the trace on $\mathcal{S}_1 \oplus W$ (dimension $9 + \dim(W) \le 15$) is $\mathrm{Tr}(M(\Pi_1 + \Pi_W)) = 42 - 18 = 24$, whence $\lambda_{\max}(M) \ge 24 / (9 + \dim(W)) \ge 24/15 = 8/5$.

Now choose orthonormal bases $E_i \in \mathbb{R}^{63 \times 7}$ of $\mathcal{A}^0(B_i)$ and set $E = [E_1, \dots, E_6] \in \mathbb{R}^{63 \times 42}$. Then $M = E E^\top$ shares its nonzero eigenvalues with the block Gram matrix $G = E^\top E$, whose diagonal blocks are $I_7$ and whose off-diagonal blocks satisfy $\|E_i^\top E_j\|_{\mathrm{op}} = \|\Pi_{\mathcal{A}^0(B_i)}\Pi_{\mathcal{A}^0(B_j)}\|_{\mathrm{op}} \le \delta$. For any unit vector $v = (v_1, \dots, v_6) \in \mathbb{R}^{42}$ ($\sum_{i=1}^6 \|v_i\|^2 = 1$), Cauchy-Schwarz gives
$$v^\top G v = 1 + \sum_{i \neq j} v_i^\top (E_i^\top E_j) v_j \le 1 + \delta \left(\Big(\sum_{i=1}^6 \|v_i\|\Big)^2 - 1\right) \le 1 + 5\delta.$$
Hence $1 + 5\delta \ge \lambda_{\max}(M) \ge 8/5$, i.e., $\delta \ge 3/25$.

**(3)** Shifting $c_{ia}(P) \mapsto c_{ia}(P) - \bar{c}_i(P)$ (where $\bar{c}_i(P) = \frac{1}{8}\sum_a c_{ia}(P)$) preserves $\sum_{i,a} c_{ia}(P) Q_{ia} = P$ (since $P$ is traceless and $\sum_a |\phi_{ia}\rangle\langle\phi_{ia}| = I_8$) while strictly decreasing $\sum_{i,a} c_{ia}(P)^2$ unless $\bar{c}_i(P) = 0$. The linear map $L: c \mapsto \sum_{i,a} c_{ia} Q_{ia}$ satisfies $L L^\top = \sum_{i=1}^6 \sum_{a=1}^8 |Q_{ia}\rangle\langle Q_{ia}| = M$, so the minimum-norm solution to $Lc = P$ has $\|c\|_2^2 = \langle P, M^+ P \rangle$. Summing over an orthonormal basis of $\mathcal{S} = \mathcal{S}_1 \oplus \mathcal{S}_2$ gives $\min \|X\|_F^2 = \mathrm{Tr}(\Pi_1 M^+ \Pi_1) + \mathrm{Tr}(\Pi_2 M^+ \Pi_2)$.

Because $M|_V \succ 0$ and $\mathcal{S}_1, \mathcal{S}_2 \subseteq V$, the Schur-complement inequality gives $\Pi_k M^+ \Pi_k \succeq (\Pi_k M \Pi_k)^{-1}$ on $\mathcal{S}_k$ ($k=1,2$). By Cauchy-Schwarz on the eigenvalues of $\Pi_k M \Pi_k$, $\mathrm{Tr}((\Pi_k M \Pi_k)^{-1}) \ge (\dim\mathcal{S}_k)^2 / \mathrm{Tr}(\Pi_k M \Pi_k)$. Since $\mathrm{Tr}(\Pi_2 M \Pi_2) = 18$ and $\mathrm{Tr}(\Pi_1 M \Pi_1) = 24 - \sum_{i=1}^6 \mathrm{Tr}(\Pi_{\mathcal{A}^0(B_i)}\Pi_3) \le 24 - 6 = 18$ (by Theorem 1(2)), we obtain
$$\|X\|_F^2 \ge \frac{9^2}{18} + \frac{27^2}{18} = \frac{9}{2} + \frac{81}{2} = 45. \qquad \square$$

---

## Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Result | Verifier Section | Exact Checks |
| --- | --- | --- |
| 3-qubit Pauli decomposition ($\dim\mathcal{S}_1=9, \mathcal{S}_2=27, \mathcal{T}=27$) | Section 1 | Exact $\mathbb{Q}(i)$ orthogonality and dimensions |
| Theorem 1 (pure-state and basis weight identities, $\alpha=6$, $d=1$ rigidity) | Section 2 | 8 pure states (product, biseparable, GHZ, W, generic), 5 basis families (local, FF, domino, entangled $d=2$, Householder), 6-commuting-Pauli witness |
| Theorem 2 ($M_{\min}^{\mathrm{stab}}=9$, $M_{\min}^{\mathrm{prod}}=7$, ceiling $33$) | Section 3 | Exhaustive 135 Lagrangian census $(54,54,27)$, 6-stabilizer sharpness ($27$), 9-Pauli sufficiency, exhaustive $3375$ $K_8$ product covers ($186 = 178 + 8$), exact $\mathbb{Q}$ verification of proposer's 7-basis FF scheme and 6-basis subset ($30$) |
| Theorem 3 (fixed-cut biseparable $\le 34$, $5+1 \le 35$, LU-stabilizer or decoupled (d >= 3) $\le 33$, hybrid $\le 35$) | Section 4 | Exact discrete maxima, exhaustive $p=0..6$ hybrid ceiling table, explicit 9-dim Contraction Lemma witness over $\mathbb{Q}$ |
| Theorem 4 ($\delta \ge 3/25$, $\|X\|_F^2 \ge 45$, 6-MUB and 7-basis exact norm) | Section 5 | Exact rational constants, explicit 6-MUB subset ($\delta=0$, $\dim\le 27$), exact Gauss-Jordan evaluation $\|X_{\mathrm{FF},7}\|_F^2 = 9 + 75 = 84$ |
| Revision 2: general decoupled counterexample and dependent equations in Theorem 4(1) | Section 7 | Review basis and six rotated, relabelled copies constructed exactly; $\dim(V)=39$, $\dim(W)=12$, $\dim(V \cap \mathcal{S})=27$; differential rank $13$ of $21$ equations at one point |
| Original adversarial negative controls | Section 6 | 15 negative controls (mixed states, non-orthonormal set, entangled $d=2$, GHZ contraction escape, all 7 single-basis drops of the 7-basis scheme, 6-MUB failure, non-tree cover existence, corrupted 7-basis scheme) |
