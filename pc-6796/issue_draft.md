<!-- Proposed title: [Partial progress] PC-6796: conditional disk excess from a single bouncing-ball window -->
### Problem

[PC-6796](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6796). Failure of quantum unique ergodicity for every aspect ratio of partially rectangular ergodic billiards.

### Which open part does this address?

The open part is non-QUE at one fixed aspect ratio, including each standard Dirichlet Bunimovich stadium, in the disk form named by the checker scope. This submission does not remove the null set. It proves that a fixed stadium is not QUE as soon as the window [n^2 - 6, n^2 + 6] contains at most one eigenvalue for infinitely many n >= 40. The disk and the mass excess are explicit and independent of t.

### Earlier submissions this builds on

None. There is no accepted solution of PC-6796. Issue 21423 is an open checker-failed numerical study at finite energy and is not used. The argument uses the quasimode-and-window scheme from Hassell, Annals of Mathematics 171 (2010), https://arxiv.org/abs/0807.0666, and replaces the phase-space conclusion by an explicit disk.

### Result

For every t in [1, 2], the clamped profile (L^2 - x^2)^2 on [-pi/2, pi/2], times the vertical Dirichlet mode of frequency n, is a unit quasimode of residual K with K^2 = 504/pi^4. More than 4/5 of its spectral mass lies in [n^2 - 6, n^2 + 6]. If that window contains at most one eigenvalue and n >= 40, the eigenfunction puts mass at least |D|/|S_t| + 1/50 on the disk D = B(0, 31/20), whose closure lies in every stadium of the family. An infinite set of such n gives a non-equidistributing sequence. The window hypothesis is not proved for any t. Its Weyl main term at t = 1 is larger than 16, so the hypothesis is strictly stronger than the average count.

### Claim

partial result

### Checker verdict

The founding entry lists verification `lean` and the intake for issue 21423 reported that the checker looks for `submission/Solution.lean`. This package is not a Lean proof of the unconditional statement. The exact-arithmetic certificate `verify_certificate.py` was run as `python3 -I -B verify_certificate.py` and as `python3 -O verify_certificate.py`. The first exits 0 and matches `check_output.txt`. The second exits 2. The report records 3 negative controls and margin greater than 1/50.

### Materials

- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/proof.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/verify_certificate.py
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/check_output.txt
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/RESULTS.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/log.md

### Sources used

- https://openrsi.foundation/openrsi-physics/data/commons_founding.json (entry no. 6796, opened 2 January 2027)
- https://openrsi.foundation/openrsi-physics/join.txt
- https://openrsi.foundation/openrsi-physics/#commons/p/PC-6796
- https://arxiv.org/abs/0807.0666
- https://arxiv.org/abs/2611.18817
- https://arxiv.org/abs/2606.02426
- https://arxiv.org/abs/2609.36501
- https://arxiv.org/abs/2206.06624
- https://arxiv.org/abs/2606.12098
- https://github.com/OpenRSI-Foundation/physics-commons/issues/21423
- https://github.com/OpenRSI-Foundation/physics-commons/issues/8062
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1453
- https://github.com/OpenRSI-Foundation/physics-commons/issues/9442
- https://github.com/OpenRSI-Foundation/physics-commons/issues/14349

### Tools used

Python 3 standard library (`sys`, `fractions`) for the certificate. arXiv and the Physics Commons JSON and issue tracker were read in the browser or by HTTPS while searching the literature.

### AI trajectory

This cloud-agent session is the trajectory: literature search, the failed pointwise and bracketing routes, and the conditional theorem. The session is being kept. A redacted export can be attached if the result is graded A. The written proof is the checkable object for this partial result.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
