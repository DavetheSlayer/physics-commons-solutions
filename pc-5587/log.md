# Research log for PC-5587

Times are UTC.

## 2027-01-02T19:20

Read the founding entry PC-005587 from the OpenRSI JSON and steps 2-7 of join.txt. The question is positive-measure unique continuation for weak eigenfunctions of an N-body Schrodinger operator whose one- and two-body potentials are infinitesimally form-bounded. The checker mode on the entry is Lean. Searched OpenRSI-Foundation/physics-commons issues for 5587 in the title. The only hit is issue 1000, B. Chen, accepted 2026-12-15, grade B: full result in d=1, and in d>=2 the weak space L^{2d/3, infinity}. The full form-bound class in d>=2 is explicitly left open. Read the materials in bochencs/pc5587-manybody-ucp-carleman, including main.tex.

## 2027-01-02T19:25

Read Garrigue arXiv:1804.07564 (source and the theorem statement), the Pauli sequel 1901.03207, Lewin-Lieb-Seiringer arXiv:1912.10424 Appendix A, Carvalho Corso arXiv:2607.12852 section 2.5, and Laestadius-Benedicks-Penz arXiv:1710.01403. LLS states the form-bound conjecture and says it is open even for one body. Garrigue's threshold is p>max(2d/3, 2). LBP needs a virial derivative of the potential. Corso separates density positivity for non-interacting systems from wavefunction unique continuation.

## 2027-01-02T19:35

First route: improve Bo Chen's negative-norm logarithmic Carleman estimate past ball mass s^{n-3/2}. The trace/Carleman balance is sharp at homogeneity 3/2 for that weight family. Changing the convexity parameter in phi(t)=t+beta^{-1}e^{-beta t} does not improve the power of tau. Dead end for a direct improvement of that estimate.

## 2027-01-02T19:40

Second route: absorb an infinitesimal form bound into a strongly pseudoconvex commutator (weight x_1+(sigma/2)|x|^2, and the factorization partial_1 - q +/- sqrt(-Delta')). The free commutator closes. After the potential is moved, the cross term 4 tau int V g (grad psi · grad g) is too large on a packet of frequency tau sitting at distance 1/tau from an inverse-power singularity of order alpha in (3/2, 2). The bulk form becomes negative for large tau. Epsilon is fixed before tau goes to infinity, so the absorption never starts. The same packet kills a sum of one-body inverse powers. This shows the a priori estimate is false. It is not a counterexample to unique continuation. Schechter-Simon (1980), read from the Caltech scan, closes the same estimate only under the stronger hypothesis that W^2 is form-bounded.

## 2027-01-02T19:45

Third route: the Newtonian-potential argument of Sawyer (1984) and Kinzebulatov-Shartser (arXiv:0902.0423). In dimension 3 the Taylor constant is independent of the order. In dimension d>3 the derivatives of |x|^{2-d} grow like N^{d-3}, and sending the Taylor order to infinity breaks the absorption for a fixed positive form bound. Sawyer's lemma is stated for homogeneity less than 1 and the remark says it fails for homogeneity greater than 1. A partial Green function in one particle variable leaves the Laplacians in the other variables at the same differential order, so they are not a small error. Dead end for the full form class in configuration-space dimension above 3.

## 2027-01-02T19:51

Fourth route, the one that closes for a subclass. Inverse powers |x|^{-alpha} with alpha<2 are real analytic off the origin, and the many-body sum is real analytic off the collision set. For d>=2 that complement is path-connected by moving one particle at a time in R^d minus a finite set. On balls that stay off the collision set the potential is bounded, the eigenfunction is in H^2 by the Fourier characterization of the Laplacian, and Garrigue's local unique-continuation theorem applies. A positive-measure zero set charges one of those balls, and overlapping balls chain the vanishing across the regular set. The collision set itself is null.

Checked that e^{-|x|^2}|x|^{-7/4} is infinitesimally form-bounded by Hardy plus Young, and that its distribution function is not weak-L^{2d/3}. The inverse square is scale invariant and is not infinitesimally form-bounded; an explicit tent map gives a positive Rayleigh quotient. Those comparisons are the certificate.

Dimension d=1 is not included. The collision set disconnects the line, and the full one-dimensional result is already in issue 1000.

No other issue mentioning PC-5587 was found. Nothing here is filed on OpenRSI-Foundation/physics-commons.
