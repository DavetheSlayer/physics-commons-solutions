# PC-5980 results

Partial progress on the open square-lattice spin-1/2 J1-J2 antiferromagnet at J2 = J1/2. The inverse-polynomial overlap question for every even side length stays open.

## Proved

1. Open-boundary sum of squares. For every integer L >= 2,
   H = (1/4) sum of plaquette spin squares + (1/2) sum of the four boundary edges - (3/4)(L-1)^2.
   The resulting lower bound is -(3/2)(L-1) - (3/4)(L-1)^2.
2. The 2 by 2 plaquette singlet, energy -2 J1 + J2/2, is in Zhitomirsky and Ueda, Phys. Rev. B 54, 9007 (1996). At J2 = J1/2 that energy is -7/4. Titov (issue 507) records the same 2 by 2 energy and gap. The coordinate vector is written out here, and its weight on the 2 by 2 ground space is 1. The product-of-plaquettes idea is also in that 1996 paper. What is new is the exact energy -7 L^2/16 and the exact variance for every even open L.
3. For every even L, the product of these plaquette ground states on the disjoint 2 by 2 tiling is prepared by a constant-depth circuit of size O(L^2). Its energy is exactly -7 L^2/16. Cross-tile bonds have expectation 0.
4. The energy variance of that state is exactly (L-2)(43 L - 18)/384. It is an eigenstate if and only if L = 2.
5. The same energy is lower than every product of two-site singlets by L^2/16, and lower than the Neel product energy -(L^2-1)/4.

## Evidence only (floating point, not used by the certificate)

On the 4 by 4 lattice, full S^z = 0 Lanczos and a separate DMRG run both give ground-space weight about 0.672 for the tiled state, and ground energy about -7.5056. A 6 by 6 DMRG vector (bond dimension 64) has weight about 0.338 against the tiled state; that is overlap with a variational vector, not a certified ground-state overlap. An 8 by 8 run was discarded because the variational energy per site moved the wrong way relative to the 6 by 6 run.

## Open

Whether some uniform polynomial-cost state, this one or another, has ground-space weight at least n^{-c} for a constant c and every even L. The extensive gap between the sum-of-squares lower bound and the tiled energy blocks the elementary overlap estimate. Adiabatic scaling for this model is left open by Yoshioka et al., arXiv:2210.14109, and is not settled here.

## Certificate

`python3 -I -B verify_certificate.py` prints `positive_passed 71`, `negative_passed 8`, and `ALL_CHECKS_PASSED`. `python3 -O` exits 2.
