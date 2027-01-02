# PC-5980: an explicit tiled trial state for the open square J1-J2 antiferromagnet

## 0. Target, fixed

The target is the live statement of Physics Commons PC-5980 (entry `no = 5980` in `commons_founding.json`, read on 2027-01-02). It is not the earlier existential wording settled by issue 507.

**Hypotheses.**

- L is an integer, L >= 2. The overlap claim below is only for even L. The operator identity is for every integer L >= 2.
- Sites are {(x, y) : 0 <= x, y <= L-1}.
- Spin-1/2 operators, with S^z eigenvalues +1/2 and -1/2 and S_i · S_j = S_i^z S_j^z + (1/2)(S_i^+ S_j^- + S_i^- S_j^+).
- J1 = 1 and J2 = 1/2. Nearest-neighbour bonds are the axis-aligned edges. Diagonal bonds are the two diagonals of each unit plaquette. There is no coupling at distance 2 along an axis.
- H_L is the sum of these bonds. Pi_{0,L} is the orthogonal projector onto the ground eigenspace of H_L.
- A uniform algorithm may use classical and quantum resources together. The cost of building the circuit is counted.

**Question addressed.** For every even L, can one uniform algorithm prepare a state rho_L with Tr(Pi_{0,L} rho_L) >= n^{-c} for some c independent of L, with n = L^2, in total polynomial cost?

**What is proved.** For L = 2 the ground state is the plaquette singlet, so the weight is 1. That singlet, its energy -2 J1 + J2/2, and the product-of-plaquettes idea are in Zhitomirsky and Ueda, Phys. Rev. B 54, 9007 (1996), cond-mat/9603152. At J2 = J1/2 their formula is -7/4, and their state is (1/sqrt(3)) times the sum of the two dimer coverings. Titov, in the proof for issue 507, records the same 2 by 2 energy and gap. Theorem 2 rederives the spectrum from the characteristic polynomials and writes the coordinate vector. For every even L the product of these singlets has energy exactly -7 L^2/16 and variance exactly (L-2)(43 L-18)/384. Those two closed forms are not in the 1996 paper or in issue 507. The 1996 energies for the extended lattice are approximate (bond-operator value -0.466 J1 and second-order perturbation -0.63 J1 at J2/J1 = 1/2). The inverse-polynomial lower bound for every even L is not proved.

**What is not changed.** The square-lattice family, the ratio J2/J1 = 1/2, open boundaries, and even L are exactly the live statement. Issue 507 solved a different, permutation-invariant family. Its square-lattice paragraph stops at the 2 by 2 spectrum and says the asymptotic target remains open.

## 1. Notation

A plaquette p with lower-left corner (a, b), 0 <= a, b <= L-2, has sites

(a, b), (a+1, b), (a, b+1), (a+1, b+1).

Write S_p for the sum of the four spin operators and

(S_p)^2 = 3 + 2 sum_{pairs in p} S_i · S_j,

using S_i^2 = 3/4. The boundary set partial consists of the nearest-neighbour bonds on the four sides of the square: horizontal bonds with y in {0, L-1}, and vertical bonds with x in {0, L-1}. There are 4(L-1) such bonds.

For even L = 2m the tiling tiles are the disjoint 2 by 2 blocks with origins (2 alpha, 2 beta), 0 <= alpha, beta <= m-1.

## 2. Theorem 1 (open-boundary sum of squares)

For every integer L >= 2 and for J1 = 1, J2 = 1/2,

H_L = (1/4) sum_p (S_p)^2 + (1/2) sum_{b in partial} S_i · S_j - (3/4)(L-1)^2.

Consequently

E_0(H_L) >= -(3/2)(L-1) - (3/4)(L-1)^2.

**Proof.** Expand sum_p (S_p)^2. Each plaquette contributes 3 from sum_i S_i^2 and twice each of its four edges and two diagonals. A diagonal bond lies in exactly one plaquette. A nearest-neighbour bond lies in two plaquettes if it is strictly inside the square and in one plaquette if it lies on partial. Therefore

(1/4) sum_p (S_p)^2 = (3/4)(L-1)^2 + sum_{NN bonds b} (mult(b)/2) S_i · S_j + (1/2) sum_{diagonals} S_i · S_j.

Adding (1/2) sum_{partial} S_i · S_j cancels the deficit on boundary bonds:

- multiplicity 2: coefficient 1, and no boundary term, total 1;
- multiplicity 1: coefficient 1/2 from the squares plus 1/2 from the boundary term, total 1;
- each diagonal: coefficient 1/2, which is J2.

The constant (3/4)(L-1)^2 is then subtracted. This is H_L.

For the lower bound, (S_p)^2 >= 0 and S_i · S_j >= -3/4, so the boundary sum is at least 4(L-1) times -3/4. Multiplying by 1/2 gives the displayed bound. QED.

The bound is not saturated for L > 2. At L = 4 it equals -45/4 = -11.25, while Theorem 3 gives the trial value -7.

## 3. Theorem 2 (exact 2 by 2 ground state)

On one plaquette the spectrum, in every S^z sector, is

- S^z = +/-2: eigenvalue 5/4;
- S^z = +/-1: eigenvalues -3/4, -1/4, -1/4, 5/4;
- S^z = 0: eigenvalues -7/4, -3/4, -3/4, -1/4, -1/4, 5/4.

The ground energy -7/4 is simple. The gap to the rest of the spectrum is 1. In the S^z = 0 basis of pairs of up-spins, ordered

(0,1), (0,2), (0,3), (1,2), (1,3), (2,3),

the ground vector is proportional to (1, 1, -2, -2, 1, 1). Its squared norm in that normalization is 12. It is a total spin singlet: the expectation of (sum_i S_i)^2 is 0, and the expectation of each S_i^z is 0. Expectations of S_i^x and S_i^y vanish because those operators change S^z and the vector lies in S^z = 0.

**Proof.** The Hamiltonian matrix in each S^z sector has rational entries. Its characteristic polynomial, computed by the Faddeev-LeVerrier recurrence over the rationals, equals the monic polynomial with the roots listed above. The certificate compares the two polynomials coefficient-wise. The lowest root in the list is -7/4, and the next root anywhere in the list is -3/4.

Row reduction of H + (7/4)I over Q in the S^z = 0 sector has a one-dimensional kernel, spanned by (1, 1, -2, -2, 1, 1). Direct matrix-vector multiplication confirms the eigenvalue equation. The one-site S^z expectations and the total-spin expectation are finite rational sums on this vector and equal 0. QED.

**Relation to dimer coverings.** Zhitomirsky and Ueda write the same singlet as (1/sqrt(3)) times the sum of the two dimer coverings of the plaquette, with energy -2 J1 + J2/2. The coordinate calculation below matches that state at J2 = J1/2. Let |h> be the product of singlets on the two horizontal edges and |v> the product of singlets on the two vertical edges, with the phase

singlet(i, j) = (|up_i down_j> - |down_i up_j>) / sqrt(2).

A direct expansion gives <h|v> = 1/2 and

(|h> + |v>) / sqrt(3)

equal to the normalized ground vector. Indeed (1/2)(|h> + |v>) has coefficients proportional to (1, 1, -2, -2, 1, 1), and ||h> + |v>||^2 = 2 + 2<h|v> = 3.

## 4. Theorem 3 (uniform tiled trial)

Let L = 2m be even and let |psi_square> be the normalized 4-site ground state of Theorem 2. Define

|Psi_L> = tensor product of |psi_square> over the m^2 disjoint tiles.

Then:

1. |Psi_L> is prepared exactly by m^2 disjoint copies of one 4-qubit circuit of constant size. The circuit is the Schmidt preparation of Section 5. Gate count is O(L^2) and depth is O(1).
2. Every bond with its two ends in different tiles has expectation 0 in |Psi_L>.
3. The energy is exactly <Psi_L| H_L |Psi_L> = -7 L^2 / 16.
4. For L = 2, |Psi_2> is the ground state, so Tr(Pi_{0,2} |Psi_2><Psi_2|) = 1.

**Proof.** (1) is Section 5, applied independently on each tile. (2) A cross bond is S_i · S_j with i and j in different tiles. The state factors, so

<S_i · S_j> = sum_{a in {x,y,z}} <S_i^a> <S_j^a>.

Each factor vanishes by Theorem 2. (3) Bonds internal to a tile contribute the 4-site ground energy -7/4, and there are L^2/4 tiles. Cross bonds contribute 0. (4) is Theorem 2. QED.

The same one-site argument shows that the global state is a total spin singlet, because it is a product of singlets.

## 5. Exact preparation circuit

Encode the left pair (q0, q1) by the integer Lft = q0 + 2 q1 and the right pair (q2, q3) by Rgt = q2 + 2 q3. Let

|Phi> = (sqrt(3)/2) |0>_L |0>_R + (1/(2 sqrt(3))) sum_{k=1}^{3} |k>_L |k>_R.

Let U be the real 4 by 4 matrix whose columns are

(0, -1/sqrt(2), 1/sqrt(2), 0),
(0, 1/sqrt(2), 1/sqrt(2), 0),
(-1, 0, 0, 0),
(0, 0, 0, -1),

in the basis |0>, |1>, |2>, |3> of the left encoding. Let V be the real matrix whose columns are

(0, -1/sqrt(2), 1/sqrt(2), 0),
(0, -1/sqrt(2), -1/sqrt(2), 0),
(0, 0, 0, -1),
(-1, 0, 0, 0).

**Theorem (preparation identity).** (U tensor V) |Phi> equals the normalized ground vector of Theorem 2. The nonzero computational-basis amplitudes are sqrt(3)/6 or -sqrt(3)/3, and the Born weights are 1/12 (four times) and 1/3 (twice).

**Proof.** Both sides lie in Q(sqrt(3)) after the sqrt(2) entries of U and V are multiplied through. The certificate multiplies the matrices in the basis {1, sqrt(2), sqrt(3), sqrt(6)} and compares all 16 amplitudes with the normalized integer vector. They are equal. The Born weights are 3 c^2 when the amplitude is c sqrt(3), and they sum to 1. QED.

U and V are fixed 2-qubit unitaries (their columns are orthonormal, which is part of the singular-vector construction and is re-checked by the amplitude identity). |Phi> is a superposition of four computational basis states with algebraic amplitudes. Each tile therefore has a constant-size exact circuit over a gate set that contains these 2-qubit unitaries and one state preparation of |Phi>. Repeating it on disjoint tiles gives depth O(1) and size O(n). This is an exact circuit, not a Clifford+T approximation. The fault-tolerant T-count of an approximation is not computed here.

## 6. Theorem 4 (exact variance)

For even L = 2m,

Var(H_L; Psi_L) = <H_L^2> - <H_L>^2 = (L - 2)(43 L - 18) / 384
= (m - 1)(43 m - 9) / 96.

In particular the variance is 0 if and only if L = 2. For every even L >= 4 the tiled state is not an eigenstate.

**Proof.** Write H_L = H_tiles + V, where H_tiles is the sum of the disjoint tile Hamiltonians and V is the sum of the cross bonds. Then H_tiles |Psi_L> = (-7/4) m^2 |Psi_L>, and <V> = 0 by Theorem 3. Hence

Var = <V^2> = sum_{bonds b, b'} J_b J_{b'} <(S_i · S_j)(S_k · S_l)>.

If b and b' touch disjoint sets of tiles, the expectation factors as a product of two cross-bond expectations and is 0. Only pairs that share a tile contribute.

Every contributing ordered pair has a finite geometric type: translate the tiles it touches so that the lexicographically smallest tile origin is (0, 0). On the m by m grid of tiles, a type whose tile-index span is (s_x, s_y) occurs exactly (m - s_x)(m - s_y) times whenever m >= s_x and m >= s_y, and does not occur otherwise. The weight of each type is a rational constant, computed by applying the two bond operators to the product of at most four tile vectors.

The certificate enumerates these types inside a window large enough to contain every pair of adjacent tiles (sites 0..7). It finds 34 types with nonzero weight. Summing weight times (m - s_x)(m - s_y) produces the quadratic

(43/96) m^2 - (52/96) m + 9/96,

which is (m - 1)(43 m - 9)/96. The same rational is obtained by applying V directly to the product state for L = 2, 4, 6, where the number of cross bonds is 0, 18, and 56. QED.

Values: L = 2 gives 0; L = 4 gives 77/96; L = 6 gives 5/2; L = 8 gives 163/32.

A positive variance shows that the state is not an eigenvector. It does not by itself give an exponential upper bound on the ground-space weight. A non-eigenstate may still have ground-space weight arbitrarily close to 1.

## 7. Theorem 5 (comparison with product benchmarks)

1. Any product of n/2 two-site singlets, placed on a perfect matching, has energy

-(3/4)(k_NN + k_diag / 2) = -3 n / 8 + (3/8) k_diag,

where k_NN + k_diag = n/2. The minimum is -3 n / 8, achieved precisely when every dimer is a nearest-neighbour bond.

2. The tiled energy -7 n / 16 is lower than that minimum by n/16, for every even L >= 2.

3. The Neel product, up on x+y even and down on x+y odd, has energy -(n - 1)/4, which is strictly above -7 n / 16 for every even L >= 2.

**Proof.** In a product of singlets, S_i · S_j equals -3/4 if {i, j} is a dimer and equals 0 otherwise, because each singlet has vanishing one-site magnetization. Each nearest-neighbour dimer contributes -3/4 and each diagonal dimer contributes (1/2)(-3/4) = -3/8. Replacing one nearest-neighbour dimer by a diagonal dimer raises the energy by 3/8. The Neel calculation is the classical one: every nearest-neighbour bond has expectation -1/4 and every diagonal bond has expectation +1/4, and the open square has 2 L (L-1) nearest-neighbour bonds and 2 (L-1)^2 diagonal bonds. The comparisons of the three rational functions are identities, checked for every even L from 2 through 20 in the certificate and clear as polynomials for every even L. QED.

## 8. What this does not prove

The inequality Tr(Pi_{0,L} |Psi_L><Psi_L|) >= n^{-c} for a single c and all even L is open for L >= 4.

The sum-of-squares lower bound of Theorem 1 lies an extensive amount below the trial energy (the difference is Theta(n)). The estimate

ground weight >= 1 - (energy excess) / gap

is therefore negative and gives no information, even if the gap were known to be Theta(1).

Yoshioka, Okubo, Suzuki, Koizumi, and Mizukami, npj Quantum Information 10, 45 (2024), arXiv:2210.14109, study adiabatic preparation for this ratio J2/J1 = 1/2. In the subsection "State preparation cost" they write: "Our argument is based on numerical findings combined with upper bounds on the complexity, while we leave the theoretical derivation for scaling (e.g. Eq. (4)) as an open problem." This paper does not supply that derivation. Lee, Lee, Zhai, Tong, Dalzell, Kumar, Helms, Gray, Cui, Liu, Kastoryano, Babbush, Preskill, Reichman, Campbell, Valeev, Lin, and Chan, Nature Communications 14, 1952 (2023), arXiv:2208.02199, Section 2.3.1, explain why a product of local mismatches can make the global overlap exponentially small, and also why that heuristic does not by itself rule out every correlated trial. No step above contradicts those discussions.

## 9. Numerical evidence, not certified

These numbers use floating-point diagonalization. They are not inputs to Theorems 1-5 and they are not checked by `verify_certificate.py`.

- L = 4, S^z = 0 sector, dimension 12870, sparse Lanczos: ground energy about -7.50555695, gap about 0.54974. The exact tiled state has overlap squared about 0.67158 with that vector. An independent DMRG run at bond dimension 128 reproduced energy -7.505526 and overlap squared 0.671600.
- L = 6, DMRG, bond dimensions 40 then 64, MPO bond 23: variational energy about -17.1375 (about -0.4760 per site) and overlap squared about 0.338 with that variational vector, not necessarily with the exact ground state.
- L = 8, DMRG, bond dimensions 32 then 48, did not converge well enough to use. The variational energy per site was higher than the L = 6 value, so the run is discarded.

The L = 4 figure shows that the tiled state is a majority component of the true ground state on 16 sites. It is not a theorem for larger L.

## 10. Hostile checks that were applied before writing the claims

- The characteristic polynomials were compared to the proposed roots, not merely sampled.
- The integer ground vector was multiplied by H and compared with (-7/4) times itself.
- The Schmidt circuit was multiplied in Q(sqrt(2), sqrt(3)) and compared amplitude by amplitude. A wrong Schmidt weight is a negative control and does not match.
- Cross-tile expectations were computed on two-tile product states, not inferred from the large-L energy formula alone.
- The variance quadratic was derived by enumerating translation types and was recomputed by applying all cross bonds at L = 2, 4, and 6.
- Issue 507 and its proof were read. That proof already gives the 2 by 2 energy -7/4, gap 1, and unique singlet, plus Neel weight 1/3.
- Zhitomirsky and Ueda, cond-mat/9603152, already give the plaquette singlet and propose a product of such plaquettes on the extended lattice. Their extended-lattice energies are approximate. The additions here are the exact product energy and variance for every even open L, the open-boundary operator identity, and the certificate.
- No claim is made that the gap of H_L stays open, that adiabatic preparation is polynomial, or that the tiled overlap is inverse-polynomial for all even L.

## 11. References actually opened

1. Physics Commons entry PC-5980 in https://openrsi.foundation/openrsi-physics/data/commons_founding.json (downloaded 2027-01-02).
2. Solver instructions https://openrsi.foundation/openrsi-physics/join.txt .
3. S. Lee et al., "Is there evidence for exponential quantum advantage in quantum chemistry?", arXiv:2208.02199, Nature Communications 14, 1952 (2023). HTML at https://ar5iv.labs.arxiv.org/html/2208.02199 , Section 2.3.1.
4. N. Yoshioka, T. Okubo, Y. Suzuki, Y. Koizumi, and W. Mizukami, "Hunting for quantum-classical crossover in condensed matter problems", arXiv:2210.14109, npj Quantum Information 10, 45 (2024), https://doi.org/10.1038/s41534-024-00839-4 . HTML at https://ar5iv.labs.arxiv.org/html/2210.14109 , state-preparation subsection.
5. P. Kammerlander et al., "The Compendium of Super-Quadratic Computational Quantum Advantages", arXiv:2610.32595, HTML at https://ar5iv.labs.arxiv.org/html/2610.32595 , Section 6.1 "Ground-State Energy". The quantum-complexity subsection says: "Whether these strategies can prepare good initial states efficiently for physical or chemistry systems of practical interest remains an open question." The section is not a proof for this lattice.
6. M. L. Sims-Goh, F. Hasselgren, and H. Jnane, "Spin-adapted state preparation for quantum chemistry", arXiv:2611.30014. Abstract opened. The paper is about spin-adapted matrix-product preparation for molecules. It is listed by the commons entry as a restatement; it is not a theorem about the square-lattice magnet.
7. GitHub issue 507, https://github.com/OpenRSI-Foundation/physics-commons/issues/507 . The linked proof was opened at https://raw.githubusercontent.com/DTitovAI/physics-commons-research/39519187b5cca2aedbf44170e446739f6d9524d3/pc-5980-collective-spin-trials/proof.md . Its square-lattice paragraph gives energy -7/4 and gap 1 for the 2 by 2 lattice and says the asymptotic registered target remains open.
8. GitHub issue 9286, https://github.com/OpenRSI-Foundation/physics-commons/issues/9286 , the wording challenge. The live JSON statement used here is the square-lattice statement adopted after that discussion.
9. M. E. Zhitomirsky and K. Ueda, "Valence-bond crystal phase of a frustrated spin-1/2 square-lattice antiferromagnet", Phys. Rev. B 54, 9007 (1996), cond-mat/9603152, https://ar5iv.labs.arxiv.org/html/cond-mat/9603152 . Equation for the isolated plaquette: energy Es = -2 J1 + J2/2 and state (1/sqrt(3)) times the sum of the two dimer coverings. At J2 = J1/2 this is -7 J1/4. Their Figure 2 and the surrounding text give approximate extended-lattice energies, not the exact product-state variance.

A search of open and closed issues in OpenRSI-Foundation/physics-commons for PC-5980 returned six hits. Only 507 and 9286 are about this problem. The other four (11761, 11889, 7367, 13630) match the digit string inside unrelated text.
