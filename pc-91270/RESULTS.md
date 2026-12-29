# PC-91270 Technical Summary (Certified Partial Progress)

## Target Problem
**PC-91270 (Issue #11397):** *Can six measurement bases reveal every two-qubit marginal of three qubits?*
Equivalently, do there exist six orthonormal bases $B_1, \dots, B_6$ of $\mathbb{C}^8$ (possibly entangled across all three qubits) whose 48 rank-1 projectors span the 36-dimensional real subspace $\mathcal{S}$ of 1-body and 2-body Pauli strings? Known bracket: $6 \le M_{\min} \le 7$.

## Theorems

1. **Theorem 1 (Universal Pauli-Weight Identities, Exact $\alpha = 6$, and $d(B)=1$ Rigidity):**
   - For every pure 3-qubit state $|\phi\rangle \in \mathbb{C}^8$: $w_2^{(ij)} = 1 + 2w_1^{(k)} - w_1^{(i)} - w_1^{(j)} \in [0,3]$, $w_2 = 3$, $w_1 + w_3 = 4$, and $1 \le w_3 \le 4$ ($w_3 = 1 \iff$ product state).
   - For every orthonormal basis $B$ of $\mathbb{C}^8$: $\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_2) = 3$, $\mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_1) + \mathrm{Tr}(\Pi_{\mathcal{A}^0(B)}\Pi_3) = 4$, and $d(B) := \dim P_{\mathcal{T}}(\mathcal{A}^0(B)) \ge 1$.
   - **Exact $\alpha = 6$:** The maximum number of linearly independent commuting traceless operators in $\mathcal{S}$ (Huang-Yang-Zhou Theorem 1) is **exactly 6** (ruling out 7).
   - **Exact $d(B) = 1$ Rigidity:** $d(B) = 1 \iff \dim(\mathcal{A}^0(B) \cap \mathcal{S}) = 6 \iff B$ is a local unitary product basis $U_1 \otimes U_2 \otimes U_3$. (Sharp: an explicit entangled basis achieves $d(B) = 2$.)

2. **Theorem 2 (Exact Stabilizer Minimum $M_{\min}^{\mathrm{stab}} = 9$ and Complete Product-Vector Impossibility $M_{\min}^{\mathrm{prod}} = 7$):**
   - Every local-unitary-equivalent stabilizer basis has $\dim P_{\mathcal{S}_2}(\mathcal{A}^0) = 3$ (verified across all 135 Lagrangian subspaces of $\mathbb{F}_2^6$: 54 with $(0,3,4)$, 54 with $(1,3,3)$, 27 with $(3,3,1)$), proving $M_{\min}^{\mathrm{stab}} = 9$ and the sharp 6-basis ceiling $\dim(V \cap \mathcal{S}) \le 27$.
   - Via the **Pure-Tensor Contraction Lemma**, **no six product-vector bases** — covering all local product bases, all arbitrary-depth feed-forward schemes, and all non-tree complete product bases (all 186 $K_8$ orthogonality covers classified: 178 tree, 8 non-tree domino) — can span $\mathcal{S}$:
     $$\dim(V \cap \mathcal{S}) \le \max_{r \in \{0,\dots,9\}} \min(9 + 3r,\ 42 - r) = 33 < 36 \quad (\text{deficit } \ge 3).$$
     Combined with the proposer's 7-basis feed-forward construction (verified in exact $\mathbb{Q}$ arithmetic, exact minimum-norm reconstruction $\|X\|_F^2 = 9 + 75 = 84$), this establishes $M_{\min}^{\mathrm{prod}} = 7$.

3. **Theorem 3 (Fixed-Cut Biseparable and Hybrid Product / LU-Stabilizer / Entangled Impossibility):**
   - **Fixed-cut biseparable bases** (arbitrary 2-qubit entanglement on a fixed pair): $\dim(V \cap \mathcal{S}) \le 34 < 36$.
   - **5 product-vector bases + 1 arbitrary genuinely entangled basis:** $\dim(V \cap \mathcal{S}) \le 35 < 36$.
   - **Decoupled-basis budget:** Any 6-basis scheme containing $q \ge 3$ entangled LU-stabilizer bases (or, more generally, $\mathcal{S}/\mathcal{T}$-decoupled bases with $d(B) \ge 3$) plus $6-q$ **arbitrary** entangled bases satisfies $\dim(V \cap \mathcal{S}) \le 42 - 3q \le 33 < 36$; any scheme with 2 GHZ-type LU-stabilizer bases plus 4 arbitrary entangled bases satisfies $\dim(V \cap \mathcal{S}) \le 34 < 36$.
   - **General decoupled bases:** Any 6-basis scheme with $q$ arbitrary entangled $\mathcal{S}/\mathcal{T}$-decoupled bases and $6-q$ arbitrary bases satisfies only $\dim(V \cap \mathcal{S}) \le 42 - 2q$, which excludes sufficiency for $q \ge 4$ ($\le 34 < 36$); for $q = 3$ this bound does not exclude sufficiency. The bound $42 - 3q$ does not extend to all entangled decoupled bases: the review's basis $\{|00\rangle, |11\rangle, (|01\rangle+|10\rangle)/\sqrt{2}, (|01\rangle-|10\rangle)/\sqrt{2}\} \otimes \{|0\rangle, |1\rangle\}$ is decoupled with $d(B) = 2$, and six rotated and relabelled copies give $\dim(V \cap \mathcal{S}) = 27 > 24$ (see the counterexample in the proof of Theorem 3(3)).
   - **Complete product + LU-stabilizer hybrid impossibility:** Any 6-basis scheme composed of $p$ product-vector bases and $6-p$ LU-stabilizer bases ($p \in \{0,\dots,6\}$) satisfies $\dim(V \cap \mathcal{S}) \le 35 < 36$ (exact ceiling table: $p=0..6 \mapsto 24, 27, 30, 33, 35, 34, 33$).

4. **Theorem 4 (Universal Spectral Overlap, Frame-Conditioning, and 3-Body Compression Obstructions for General Entangled 6-Basis Schemes):**
   - Any sufficient 6-basis scheme (arbitrarily entangled) must satisfy $\dim(W) + \Delta = 6$ (all 48 vectors lie in a common real set $\mathcal{X}_W \subset \mathbb{CP}^7$ cut out by $27 - \dim(W) \ge 21$ real quadratic equations, which need not be independent; no codimension is claimed), $\lambda_{\min}(\Pi_2 M \Pi_2) \le 2/3$, $\lambda_{\max}(M) \ge 8/5$, pairwise subspace overlap $\delta := \max_{i \neq j}\|\Pi_{\mathcal{A}^0(B_i)}\Pi_{\mathcal{A}^0(B_j)}\|_{\mathrm{op}} \ge 3/25$ (ruling out all 6-MUB and weakly overlapping families), and minimum-norm reconstruction $\|X\|_F^2 \ge 45$ ($\ge 9/2$ on $\mathcal{S}_1$, $\ge 81/2$ on $\mathcal{S}_2$).

## Verification Summary
- Standalone pure-Python stdlib verifier `verify_certificate.py` (exact $\mathbb{Q}$ and $\mathbb{Q}(i)$ arithmetic; zero floating-point literals or references; fail-closed exit code `2` under `-O`): **1,874 exact theorem checks + 19 adversarial negative controls = 1,893 checks PASSED**.

## What Remains Open
The full general-entangled case — ruling out (or constructing) six non-stabilizer, non-product bases with at least two genuinely entangled (or mixed-cut biseparable) bases whose 3-body projections compress to $\dim(W) \le 6$ with $\dim(V) = 36 + \dim(W)$ and overlap $\delta \ge 3/25$ — remains open. Notably, numerical optimization reproduces the proposer's observation that $\mathrm{dist}(\mathcal{S}, V) \to 0$ can be approached only as basis subspaces collide ($\sigma_{42} \to 0$, $\|X\|_F \to \infty$), indicating that any full impossibility proof must separate genuine 6-tuples in $(U(8)/U(1)^8)^6$ from degenerate limiting points in $\mathrm{Gr}(42, 63)$.

Also open after Revision 2: whether six bases can span $\mathcal{S}$ when three of them are general entangled $\mathcal{S}/\mathcal{T}$-decoupled bases with $d(B) = 2$ and the other three are arbitrary entangled bases, unless another part of Theorem 3 applies.
