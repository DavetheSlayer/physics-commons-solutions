# Research log, PC-1610

Times are UTC on 2 January 2027.

## 19:43. Statement and prior work

Read the PC-1610 record in `commons_founding.json` and steps 2-7 of `join.txt`. The target is the exact constant \(\Lambda_2\), or a reduced characterization that determines it. The registered checker is a radial-shell, antipodal-quantile lower bound. The Hugging Face package `OpenPhysics-Bench/physics-commons-tasks`, folder `tasks/PC-001610`, lists `tests/verifier/check.py`, but reading the file is blocked: the dataset is gated for this account. The checker scope in the founding record is a radial shell witness, which this note does not submit.

Issues read before choosing a route: #196 (Chen, 1,024-shell, \(\Lambda_2/A_3\geq 1.7013605406392474\)), #201 (Titov, nonincreasing radial densities are strictly suboptimal, plus \(1.70136270526712\)), #4292 (Titov, finite algebraic approximation with an explicit error), #6131 (Chen, accepted 1,024-shell endpoint \(1.701362708213535\)), #531 (Hernandez, open, 65,536 shells at \(1.7013638542824576\), described there as the radial-antipodal ceiling), #7677 (metadata challenge), #20081 (review of #6131, confirmed). Also read Seidl, Vuckovic and Gori-Giorgi, arXiv:1508.01715, including Appendix A; Rosenzweig, arXiv:2608.17155; Yang's Zenodo manuscript for the upper bound \(C_2<1.430145\); and Palsson, arXiv:2612.12980.

## 19:55. Routes that do not raise the lower bound

Separated uniform balls, paired across the two centers, give the exact quotient \(3/5\cdot(4\pi/3)^{1/3}\approx 0.967\), far below the radial ceiling near \(1.25656\).

A volume-preserving linear image multiplies both the Hartree term and the pushed antipodal cost by \(\int_{S^2}|L\omega|^{-1}\,d\sigma\). For axisymmetric \(L=\mathrm{diag}(\lambda,\lambda,\lambda^{-2})\) that factor is strictly less than 1 on both sides of \(\lambda=1\). The pushed plan therefore gets worse. This does not control the true optimal plan of the image, so it was not promoted to a theorem.

Product modulation \(\rho(r)(1+\varepsilon P_2)\) keeps the antipodal plan optimal, because \(P_2\) is even and the radius law is unchanged. On power-law quantiles \(r(t)=t^\alpha\) the exact quotient is maximized at \(\varepsilon=0\). A dipole factor \(1+\varepsilon\cos\theta\), paired by the antimonotone latitude map with opposite azimuth, raises a diffuse profile slightly and lowers the better profiles. It never passed the best radial value in that family.

The radial Euler-Lagrange iteration from Titov's `generate.py` converges to a profile with \(Q/A_3\approx 1.701365\). The density increases only on \(r\in[0,0.003]\) and only by a fraction of a percent, which matches #201's central slope and #531's statement that more shells do not move the radial ceiling. Partner-symmetric \(P_2\) windows on that profile have a negative second variation in floating point (margin about 0.46 for the full profile). That numerical sign is not certified.

## 20:05. Adopted route

The uniform ball has closed Hartree and multipole formulas. The antipodal plan stays optimal for every even product modulation, so the comparison \(Q(\varepsilon)<Q(0)\) reduces to \(\varepsilon^2 H_L<(A(\varepsilon)-1)(H-W)\), with no optimization and no floating-point bound in the final argument.

For every degree \(L\geq 2\), \(W\leq 1\) is already enough to make the second derivative strictly negative. The identity \((a+b)^3=1+3ab(a+b)\) gives \(W\leq 1\). For finite \(P_2\) amplitudes the constant \(W\leq 1\) is too loose. An 80-panel cube-root bound gives \(W<27/40\). On \((0,2/5]\) the Lagrange remainder then reduces to one integer comparison, \(25\cdot 575^3>49\cdot 432^3\). On \([2/5,2]\) convexity of \(u\mapsto(1+\varepsilon P_2(u))^{4/3}\) makes the midpoint average a lower bound, and 32 steps of width \(1/20\) cover the interval once \(A\) is known to be nondecreasing.

Odd harmonics were dropped: the antipodal map does not preserve an odd direction law, so the pair cost is no longer invariant.

## 20:14. Certificate

`verify_certificate.py` uses only `sys` and `fractions`. A full run exits 0 with `passed=81 negative_controls=5 failed=0`. A second run is byte-identical. `python3 -O` exits 2. Negative controls: the degree-\(1\) test fails, a 4-panel pair bound misses \(27/40\), replacing \(432\) by \(500\) breaks the Taylor integer test, a zero angular bound does not prove decrease at amplitude 1, and a cube root one unit too large fails its cube test.

## Dead ends kept out of the claim

No new numerical record. No upper bound below \(1.430145\). No certified stability statement for the near-optimal radial profile, only for the uniform ball. No theorem about radius-angle correlations.
