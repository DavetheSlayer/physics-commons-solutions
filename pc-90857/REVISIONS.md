# PC-90857 Revision 2 (2026-12-28): point-by-point record

Response to the review by @Schuture on OpenRSI-Foundation/physics-commons#8152.

## Point 1: Theorem 3 spectral formula with degenerate eigenvalues (verdict: fixed)

**Maintainer's point.** Pairs of distinct eigenstates with equal eigenvalues, which the O(4) symmetry produces, have nonzero matrix elements, and their contribution to F(0) was missing from the numerator. The sum over alpha = gamma should run over all pairs with equal eigenvalues (excluding the ground state), the other sums over unequal eigenvalues only, and the verification should include a degenerate case.

**Check.** Correct. In the Fourier sum over t, a pair (alpha, gamma) gives (lambda_alpha)^t (lambda_gamma)^(L-t). If lambda_alpha = lambda_gamma this equals lambda^L for every t, whether or not alpha = gamma, so its Fourier sum is delta_{k,0} L lambda^L. The first version treated only alpha = gamma that way and put the pairs alpha != gamma with equal eigenvalues into the S_tilde sum, where the closed form is undefined (0/0 at k = 0). Their contribution to F(0), and hence to F(0) - F(p) and the numerator of the xi^2 formula, was lost. The alpha = gamma-only sum also depends on the choice of eigenbasis inside a degenerate eigenspace. F(p) and the denominator were not affected.

**Change.** In Theorem 3 Parts 2 and 3 (proof.md, Section 4), the delta_{k,0} term and the second numerator term of the xi^2 formula now run over all ordered pairs (alpha, gamma) != (0,0) with lambda_alpha = lambda_gamma, and the S_tilde and w terms run over pairs with unequal eigenvalues only. The proof bullets were corrected to match. New Remark 3.1 explains why degeneracy is generic, shows the corrected sum is basis-independent (it equals lambda^L times the sum of ||P_lambda Q^ab P_lambda||_HS^2), and notes that it is the continuous extension of the unequal-pair term as b -> a. The strict-positivity argument uses only pairs (0, gamma) with lambda_0 simple, so it is unchanged. Theorems 4 and 6 do not use the formula.

**Verification.**
- P16: an exact degenerate model, the periodic chain of spins in the 8 states +-e_a of S^3 (symmetry group: the hyperoctahedral subgroup of O(4)), with bond weights w(1), w(0), w(-1) = (3, 1, 1/3) and RP-type weights (5/3, 1, 5/3). Its eigenvalues are 7/6 (simple), 1/3 or 0 (four-fold) and 1/6 (three-fold). For L = 4 and 6, F(0), F(p) and xi^2 are computed directly (transfer-matrix traces, plus a brute-force sum over all 8^4 configurations for L = 4) and agree exactly with the corrected formula in two different orthonormal eigenbases. Eigenvectors, orthonormality and Z = sum lambda^L are checked exactly.
- N13: the superseded formula is wrong on this model for every case checked. For weights (3, 1, 1/3), L = 4: the direct values are F(0) = 1299/1234 and xi^2 = 145/576; the superseded formula gives F(0) = 648/617 and xi^2 = 1/4 (natural basis), or 5408/5553 and 95/486 (rotated basis).
- N14: the superseded formula changes under a rotation of the degenerate eigenbasis, while the corrected one does not.
- The example is a toy model with a finite subgroup of O(4), not the O(4) model itself. The identity being checked is linear algebra that holds for any positive semidefinite transfer matrix.

## Point 2: credit to Hasenbusch for the constrained-model equivalence (verdict: fixed)

**Maintainer's point.** The constrained-model equivalence of Theorem 5 (c > cos(pi/4) on lattices with contractible loops) is due to M. Hasenbusch (arXiv:hep-lat/9507008). It should be presented as known, saying precisely what, if anything, the version adds.

**Check.** I opened arXiv:hep-lat/9507008 (M. Hasenbusch, "O(N) and RP^{N-1} Models in Two Dimensions", Phys. Rev. D 53, 3445 (1996)). Section 2, eqs. (3)-(8), defines the constraint O(N) model (weight 1 if s_x.s_y > C on all nearest-neighbour pairs) and the constraint RP^{N-1} model (|s_x.s_y| > C). It proves that for C > cos(pi/4), on a lattice where all closed paths are contractible (for example open boundary conditions), every RP-allowed sign class contains exactly 2 O(N)-allowed configurations, so the partition functions agree up to 2^{V-1}. It also discusses periodic lattices (C > cos(pi/L), or fluctuating periodic/antiperiodic boundary conditions) and attributes the idea to Caselle and Gliozzi (its ref. [6]). This is exactly Theorem 5 Part 2, so the maintainer is right.

**Change.** proof.md Section 6 has a new attribution paragraph and Part 2 is labelled "known: Hasenbusch [H95, Sec. 2]". A new paragraph, "What this version adds to [H95], and nothing more", lists:
- (a) the N = 4 specialization with the non-strict constraint, which makes no difference for c > 1/sqrt(2);
- (b) the weighted form (e^{beta|u|} vs e^{beta u}, or any weight depending only on |u|), a direct corollary of the same class count;
- (c) a written proof of the plaquette step, which [H95] states in one sentence, via the sharp 2 sqrt(2) bound of Theorem 2 Part 2;
- (d) Part 1 (the reweighting factor R_B on the vortex-free event for the actual cosh weight) and the bound on R_B.

All of these are routine consequences of the same gauge-fixing argument, and no new method is claimed. A reference list was added. The claim (issue body), RESULTS.md and README.md were changed to match.

**Verification.**
- P17: the class count of [H95] is checked exactly on 2x2 and 2x3 open boxes with c = 4/5 (6 spin states, including bonds with |u| = 0 and 3/5 that the constraint excludes). Every RP-allowed class has exactly 2 O-allowed members, Z^RP_c = 2^(V-1) Z^O_c, and the weighted expectations of Tr(Q_0 Q_x) agree.
- N15: at c = 3/5 < cos(pi/4), a frustrated plaquette with all |S_i.S_{i+1}| >= 3/5 is RP-allowed but has no O-allowed sign choice, so the threshold cannot be lowered to 3/5.

## Other changes

- The verifier no longer prints its run time, so check_output.txt is reproducible byte for byte. It now has 17 positive checks and 15 negative controls (P01-P15 and N01-N12 are unchanged; the P07 description now says its test spectrum is non-degenerate).
- "Unconditional", "complete, self-contained" and "5 unconditional theorems" were removed or reworded where the attribution or the statement changed.
- No claim was withdrawn. The issue title is unchanged, because it does not mention the corrected formula or the constrained-model equivalence.
