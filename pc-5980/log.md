# Research log, PC-5980

Times are UTC on 2027-01-02.

## 19:20

Read join.txt and the live commons_founding.json entry no 5980. The target is the open even-sided square, J2 = J1/2, inverse-polynomial ground-space weight, polynomial cost. Verification mode on the card is lean; this submission is a written partial result with an exact Python certificate, not a Lean proof of the full statement.

## 19:25

Searched OpenRSI-Foundation/physics-commons issues for PC-5980. Six hits. Only 507 and 9286 are this problem. Issue 507 (Titov, accepted, grade C) solves permutation-invariant collective spins and says the square-lattice statement remains open. Issue 9286 challenged the older existential wording. The live JSON is the square-lattice statement, so that is the target. The other four hits are unrelated digit matches.

Opened the raw proof attached to issue 507. It already records the 2 by 2 energy -7/4, gap 1, unique singlet, and Neel weight 1/3, and stops there for the square lattice.

## 19:30

Opened arXiv:2208.02199 (Lee et al., Section 2.3.1), arXiv:2210.14109 (Yoshioka et al., state-preparation subsection), arXiv:2610.32595 (compendium Section 6.1), and the abstract of arXiv:2611.30014. Yoshioka et al. leave the theoretical ASP scaling open. Compendium Section 6.1 says efficient preparation of good initial states for practical systems remains an open question. Neither paper proves the square-lattice overlap bound.

## 19:35

Derived the open-boundary identity

H = (1/4) sum_p (S_p)^2 + (1/2) sum of boundary edges - (3/4)(L-1)^2.

The lower bound it gives is extensive and too weak for an overlap estimate.

## 19:40

Exact rational diagonalization of the 4-site Hamiltonian in every S^z sector. Characteristic polynomials match the roots -7/4 (simple), then -3/4. Ground vector (1, 1, -2, -2, 1, 1) in the pair basis. It equals (|h> + |v>) / sqrt(3). This confirms Titov's 2 by 2 spectrum and adds the coordinate form.

## 19:45

Product of these singlets on the disjoint 2 by 2 tiling. Cross bonds have expectation 0 because each tile is a singlet, so the energy is -7 L^2/16 for every even L. That beats every dimer product (-3 L^2/8) by L^2/16 and beats the Neel product.

Schmidt preparation: explicit U, V and |Phi> multiply to the ground vector in Q(sqrt(2), sqrt(3)).

## 19:48

Exact variance of the tiled state. Brute force over cross bonds: L = 2 gives 0, L = 4 gives 77/96, L = 6 gives 5/2, L = 8 gives 163/32. Second differences are constant, suggesting (L-2)(43 L - 18)/384. Replaced the fit by an enumeration of 34 translation classes. The class sum is that quadratic for every m, and it matches the brute force at L = 2, 4, 6.

Dead end: variance Theta(n) plus the weak sum-of-squares bound does not imply an inverse-polynomial ground-space weight. A positive variance only shows the state is not an eigenvector for L >= 4.

## 19:50

L = 4 float Lanczos in the S^z = 0 sector (dimension 12870): energy about -7.50555695, gap about 0.55, tiled overlap squared about 0.6716. DMRG at bond dimension 128 matched the overlap to three digits. L = 6 DMRG (bond dimension 64) gave variational overlap squared about 0.34 against its own vector. L = 8 DMRG at bond dimension 48 was discarded: the variational energy per site was worse than L = 6, so the overlap is not evidence about the true ground state.

Route not taken to a theorem: adiabatic continuation from the tile Hamiltonian. The cross bonds are the same size as the internal bonds, and no gap lower bound along that path was proved. A complexity separation was not available either. This one-parameter family is not a QMA-complete encoding; the compendium states the worst-case preparation problem is hard and leaves typical physical instances open.

## 19:53

Wrote the certificate. Negative controls: the all-ones vector, the dimer energy -3/2 as a fake eigenvalue, a wrong variance numerator, a fake cross-bond expectation -3/4, saturation of the sum-of-squares bound, a wrong Schmidt weight, equality of Neel and tiled energies, and a two-dimensional kernel. All of those claims fail, as required.

## 19:56

Literature pass from the parallel reading confirmed the overlap question is still open and named Zhitomirsky and Ueda, Phys. Rev. B 54, 9007 (1996), cond-mat/9603152. I opened that HTML. Their isolated-plaquette singlet is (1/sqrt(3)) times the sum of the two dimer coverings, with energy -2 J1 + J2/2. They also propose a plaquette product on the extended lattice and quote approximate energies -0.466 J1 and -0.63 J1 at J2/J1 = 1/2. The exact product energy -7/16 per site and the variance formula are not in that paper. The write-up was corrected to credit them before any claim that the tiling idea is new.

## Decision

Partial result worth submitting: uniform trial, exact energy, exact variance, L = 2 settled by an explicit vector, general overlap bound left open. Not a solution of PC-5980.
