# Research log for PC-6796

Times are UTC on 2 January 2027.

## 19:20. Statement and rules

Fetched `commons_founding.json` and read the entry with `"no": 6796`. The statement is the almost-everywhere theorem of Hassell and Hillairet, and the question is whether non-QUE holds for every t in [1, 2], including each fixed Dirichlet Bunimovich stadium. Verification mode is `lean`. The checker scope asks for nonuniform limiting mass on an interior disk, for every standard planar Dirichlet stadium with t in [1, 2].

Read `join.txt`, steps 2 through 7. Submissions are issues, not pull requests, on OpenRSI-Foundation/physics-commons. This package is prepared for the maintainer to audit. No issue was filed.

## 19:25. Sources opened

- https://arxiv.org/abs/0807.0666 and the HTML full text. Theorem 1 is almost every t. The proof splits Z_1, where the boundary flux liminf vanishes and every such t is non-QUE, from Z_2, where the count is controlled only after integrating in t.
- https://arxiv.org/abs/2611.18817, Section 1.2. Han writes that every stadium remains open. Theorem 1.6 turns phase-space failure into some interior disk, without locating the disk.
- https://arxiv.org/abs/2606.02426, Li and Liu, physical-space scarring for almost every t.
- https://arxiv.org/abs/2609.36501, Li and Zworski, concentration in the rectangle for almost every elliptical stretch.
- https://arxiv.org/abs/2206.06624, boundary regularity at the straight-circular junction. Still almost every t.
- https://arxiv.org/abs/2606.12098, Nonnenmacher's survey. Restates Hassell's measure statement.
- https://annals.math.princeton.edu/wp-content/uploads/annals-v171-n1-p17-p.pdf, the Annals text of Hassell.

## 19:35. Duplicate search

GitHub search on OpenRSI-Foundation/physics-commons for PC-6796 returned:

- Issue 21423, open, label checker-failed. Finite-energy method-of-fundamental-solutions data at t = 1, up to vertical frequency 32. The intake report says `missing submission/Solution.lean`. Not an asymptotic theorem. Not used as an input.
- Issue 8062, closed, challenge upheld, about mislabeled settled entries. Metadata only.
- Issue 1453, closed, a Lean `ContDiff` bug that mentions the PC-6796 formalization among others.

Accepted nearby results, not solutions of PC-6796:

- Issue 9442, PC-7256, rectangle mass tending to 1 for almost every length.
- Issue 14349, PC-6797, averaged window counts and a logarithmic Hausdorff gauge for the exceptional set of the count. The writeup says the constant is existential and that the gauge does not give dimension strictly below 1. A single prescribed t remains open.

`commons_contributions.json` has no accepted solution with problem PC-6796.

arXiv queries through this date, including Diophantine conditions paired with the stadium, produced no theorem for one named aspect ratio.

## 19:50. Route A, pointwise window bound

Tried to upgrade the channel Green-function bound from an integral in t to a bound at every t.

On the real length axis, the weight D_m = A times the L^2 norm of the unit-end solution is only of order A, not of order p_m. Summing O(n) channels recovers only the trivial O(n) count.

Off the axis, at height about 1/p_m, Im G_m is O(1/p_m). Harmonic measure on intervals gives int_I Im G_m <= C(|I|/p_m + 1/p_m^2). The sum of 1/p_m^2 is of size (log n)/n. Eigenvalue branches move at speed O(n^2), so a window of fixed width is stable only on t-intervals of length O(1/n^2). The additive error is larger than that scale. A maximal inequality therefore does not give C_t(n, a) = O(a).

The same scale clash blocks Hausdorff dimension strictly below 1. A tower-sparse subsequence can absorb (log n)/n into a logarithmic gauge, which is already the shape of the PC-6797 argument for the stadium, and that argument explicitly does not give dimension below 1. Reproducing it would not be new, and the constants there are not effective.

## 20:05. Route B, bracketing and Bessel zeros

Dirichlet-Neumann bracketing across the junctions loses order n because the Neumann rectangle contains every vertical frequency q^2, q = 1, ..., n. That comparison cannot prove a uniform bound on C_t(n, 6).

A McMahon count of Bessel zeros suggests that a half-disk has only a small number of eigenvalues in a short window, but even a proved O(1) bound for the half-disk would not pass to the coupled stadium through a spectral-shift estimate of size equal to the number of open channels.

## 20:15. Route C, adiabatic quasimodes

The separated ansatz with height h(x) has longitudinal ground energy of order n^{1/2} if the junction potential is the harmonic approximation s^2/R^2. The x-derivatives of the transverse profile are large in the cap. Burq-Zworski already exclude o(1) residuals for profiles supported in a strict subrectangle. A smaller residual, if proved, would still sit in a window that may contain many chaotic eigenvalues of mean spacing 1. It would not by itself produce one eigenfunction with a uniform disk excess. This route was not completed to a rate good enough to be useful, and it is not claimed.

## 20:30. Route kept: conditional disk criterion

The quasimode that can be written in closed form is the clamped polynomial (L^2 - x^2)^2 on the full vertical side. Its residual is exactly 504/pi^4 under the square. A window of half-width 6 captures more than 4/5 of its mass at every t.

The disk B(0, 31/20) lies inside every S_t. Most of the quasimode mass lies in that disk, with an explicit 1/n oscillation error. If the window contains at most one eigenvalue, Cauchy-Schwarz on the disk upgrades the overlap to a mass lower bound. The worst case of the resulting function of the interior mass is still at least 1/50 above the area fraction |D|/|S_t|, for every n >= 40.

Wider windows or multiplicities M >= 2 were tested while choosing constants. For M >= 2 and half-width at most 10, the overlap does not clear the mass of the quasimode outside the disk. The stated hypothesis is the strongest clean condition for which the disk excess is positive. It is also much stronger than the Weyl main term, which is larger than 16 at t = 1, and it is not proved for any t.

## 20:45. First certificate, later withdrawn

A conditional disk excess was certified under the hypothesis that [n^2 - 6, n^2 + 6] contains at most one eigenvalue. The Weyl main term of that window is larger than 16. The maintainer correctly called the reduction vacuous.

## 19:52. Why the disk cannot be saved by raising the multiplicity

The centered residual on the full vertical side is R with R^2 = 360/pi^4, about 1.92. Any window that captures a positive fraction of the quasimode has half-width larger than R, and the Weyl main term is then several eigenvalues (about 17.5 at t = 2 for half-width 4). The best squared overlap is at most the window mass divided by that main term, which is below 1/18. The rectangle occupies a fraction 4/(4+pi) of S_1, about 0.56. An eigenfunction that carries only the overlap on the quasimode and the rest of its mass in the caps has rectangle mass equal to the squared overlap, below the equidistributed value. The estimate is sharp. A smaller disk either fails to contain enough of the quasimode, or has area fraction still larger than the overlap. This rules out the physical pigeonhole at a Weyl-sized multiplicity. It is now Theorem 5 and a check in the certificate.

## 19:56. Phase-space replacement

Liouville measure of the set where the horizontal momentum is at most delta can be made smaller than any fixed positive overlap, by taking delta small, while the quasimode's horizontal momentum is O(1) and the semiclassical tail is O(1/n) by Chebyshev. With delta = 1/500, a boundary strip of height 1/1000, multiplicity 18, and n >= 50000, the elementary lower bound exceeds the Liouville proportion by more than a factor five. Multiplicity 18 is strictly above 4 pi + pi^2/2, the main term at t = 2. The hypothesis is still open, but it is no longer below the main term.

A growing multiplicity, even n to a small positive power, sends the overlap to 0 and closes the gap. That version is not claimed.

## 20:00. Certificate rewritten

`verify_certificate.py` was replaced. `python3 -I -B` matches `check_output.txt` on a second run. `python3 -O` exits 2. Negative controls: false residual numerator 359, a claim that the main term is below 10, and angular width 1/2.

## Dead ends not claimed

- Non-QUE for every t, or for t = 1 with no hypothesis.
- An effective almost-everywhere mass with a numerical m(epsilon) independent of unproved quantum-ergodicity rates. Hassell's c(epsilon) is not effective, and making the PC-6797 channel estimate numerical requires effective observability constants that the semiclassical appendix does not supply.
- Finite-energy enclosures of stadium eigenvalues. Issue 21423 already reports floating-point data of that kind and did not pass the Lean checker. No such data are used here.
