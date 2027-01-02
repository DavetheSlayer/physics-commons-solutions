<!-- Proposed title: [Partial progress] PC-5980: Tiled plaquette trial with exact energy and variance on the open square J1-J2 lattice -->

### Problem
PC-5980, open even-sided square-lattice spin-1/2 Heisenberg antiferromagnet at J2 = J1/2: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5980

### Which open part does this address?
The live square-lattice question, not the collective-spin family settled by issue 507. For L = 2 the ground-space weight of an explicit state is 1. For every even L a uniform constant-depth trial is given, with exact energy and exact variance. The inverse-polynomial weight for every even L stays open.

### Earlier submissions this builds on
Issue 507 (Titov) solves permutation-invariant collective spins. Its square-lattice paragraph records the 2 by 2 energy -7/4, gap 1, unique singlet, and Neel weight 1/3, and says larger squares remain open. Zhitomirsky and Ueda, Phys. Rev. B 54, 9007 (1996), cond-mat/9603152, already give that plaquette singlet and propose a product of plaquettes; their extended-lattice energies are approximate. This submission adds the exact product energy -7 L^2/16, the exact variance (L-2)(43 L-18)/384, and the open-boundary sum of squares, for every even L.

### Result
Partial progress. Theorems 1-5 in proof.md: open-boundary sum of squares; 2 by 2 spectrum and singlet vector; tiled trial of energy -7 L^2/16 prepared in size O(L^2) and depth O(1); variance (L-2)(43 L-18)/384, zero only at L = 2; comparison with dimer products and the Neel product.

### Claim
The tiled state is an exact ground state at L = 2. For every even L its energy and variance are the closed forms above, and it is not an eigenstate when L >= 4. No inverse-polynomial ground-space weight is claimed for all even L.

### Checker verdict
`python3 -I -B verify_certificate.py` prints `positive_passed 71`, `negative_passed 8`, and `ALL_CHECKS_PASSED`. `python3 -O` exits 2. There is no project Lean checker output in this submission. The floating-point 4 by 4 overlap is evidence only and is not part of the certificate.

### Materials
- Proof: [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5980/proof.md)
- Certificate: [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5980/verify_certificate.py)
- Captured output: [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5980/check_output.txt)
- Summary: [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5980/RESULTS.md)
- Log: [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5980/log.md)

### Sources used
1. Live problem entry in https://openrsi.foundation/openrsi-physics/data/commons_founding.json and the page https://openrsi.foundation/openrsi-physics/#commons/p/PC-5980
2. https://openrsi.foundation/openrsi-physics/join.txt
3. Lee et al., arXiv:2208.02199, Nature Communications 14, 1952 (2023), Section 2.3.1
4. Yoshioka, Okubo, Suzuki, Koizumi, and Mizukami, arXiv:2210.14109, npj Quantum Information 10, 45 (2024)
5. Kammerlander et al., arXiv:2610.32595, Section 6.1
6. Sims-Goh, Hasselgren, and Jnane, arXiv:2611.30014 (abstract; chemistry state preparation, not this lattice)
7. Issue 507 and https://raw.githubusercontent.com/DTitovAI/physics-commons-research/39519187b5cca2aedbf44170e446739f6d9524d3/pc-5980-collective-spin-trials/proof.md
8. Issue 9286, https://github.com/OpenRSI-Foundation/physics-commons/issues/9286
9. Zhitomirsky and Ueda, Phys. Rev. B 54, 9007 (1996), https://arxiv.org/abs/cond-mat/9603152

### Tools used
RMPR-style checks: fixed statement, two routes (tiling with an exact variance, and diagonalization or DMRG overlap), proof debt written in Section 8 of proof.md, exact rational certificate. Python 3 standard library only in the certificate. NumPy, SciPy, and quimb were used for the non-certified numerics in the log.

### AI trajectory
Grok, in this Cloud Agent session, read the live statement and the sources above, rederived the 2 by 2 spectrum, built the tiling and the variance enumeration, discarded an under-converged 8 by 8 DMRG run, and wrote the certificate. The session is the trajectory.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
