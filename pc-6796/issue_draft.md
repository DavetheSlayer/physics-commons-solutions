<!-- Proposed title: [Partial progress] PC-6796: Weyl-compatible phase-space excess from a bounded bouncing-ball window -->
### Problem

[PC-6796](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6796). Failure of quantum unique ergodicity for every aspect ratio of partially rectangular ergodic billiards.

### Which open part does this address?

Non-QUE at one fixed aspect ratio. The result is conditional. It does not remove the null set and it does not name a t for which the hypothesis is known. A previous disk bound that allowed only one eigenvalue in a window of main term above 16 has been replaced, because that hypothesis is not credible.

### Earlier submissions this builds on

None for PC-6796. The logic that a bounded window count produces positive overlap with a bouncing-ball quasimode is the one in the introduction of Hassell, Annals of Mathematics 171 (2010), https://arxiv.org/abs/0807.0666. The new points are an explicit profile, an allowed multiplicity proved to sit at or above the Weyl main term, and a checked gap over the Liouville mass of an explicit phase-space set.

### Result

For every t in [1, 2], the profile (L^2 - x^2)^2 on [-pi/2, pi/2] gives a quasimode centered at n^2 + 12/pi^2 with residual squared 360/pi^4. The Weyl main term of the window of half-width 4 about that center is 4 pi + pi^2/2 < 18 at t = 2, and smaller for smaller t. If the window contains at most 18 eigenvalues and n >= 50000, some eigenfunction has mass in the set of horizontal frequencies at most n/500, inside |y| <= pi/2 - 1/1000, strictly above the normalized Liouville mass of |xi| <= 1/500. The gap is more than five times that mass. Infinitely many such n imply that the fixed stadium is not quantum uniquely ergodic. The same overlap is strictly below the area fraction of the rectangle, so it does not force a physical excess. The count hypothesis is not proved.

### Claim

partial result

### Checker verdict

Verification on the founding entry is `lean`, and the checker looks for `submission/Solution.lean`. This package is not that file. `python3 -I -B verify_certificate.py` exits 0 and matches `check_output.txt`. `python3 -O verify_certificate.py` exits 2. The report records 3 negative controls and a positive margin.

### Materials

- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/proof.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/verify_certificate.py
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/check_output.txt
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/RESULTS.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-6796/log.md

### Sources used

- https://openrsi.foundation/openrsi-physics/data/commons_founding.json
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
- https://github.com/OpenRSI-Foundation/physics-commons/issues/9442
- https://github.com/OpenRSI-Foundation/physics-commons/issues/14349

### Tools used

Python 3 standard library (`sys`, `fractions`).

### AI trajectory

The same cloud-agent session as the withdrawn disk draft. The log records why multiplicity 1 was vacuous and why a physical pigeonhole cannot reach the Weyl main term.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
