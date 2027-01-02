# Research log for PC-5599

Times are UTC on 2027-01-02.

## 19:20. Statement and rules

Fetched `commons_founding.json` after the HTML fetch returned HTTP 500. Entry `no = 5599` is "Periodic-orbit components in semiclassical measures on negatively curved manifolds", status `partially_resolved`, verification `lean`. The question is whether a semiclassical measure of Laplace eigenfunctions on a closed manifold of strictly negative curvature can charge a periodic geodesic.

Read `join.txt` steps 2 through 7. Accepted results live in `commons_contributions.json`. A text search of that file hits the digits 5599 inside other records; none of those records has problem id `PC-5599`. The records index has no `PC-5599` entry.

## 19:22. Duplicate search

GitHub search for the exact phrase `PC-5599` in `OpenRSI-Foundation/physics-commons` returns two issues.

- Issue 21419, open, by xiaohuang-6, filed 2027-01-02: total periodic weight at most `1/2` in constant curvature, with equality if and only if the complement is Liouville; variable-curvature ceilings; a genus-2 family whose entropy ceiling tends to `1`. The intake comment says the checker failed because `submission/Solution.lean` is missing. The proof was read at commit `3dc68ef3b17fa739006bb8bd1d985d7413a453c3` of `xiaohuang-6/pc-mega1000-archive`.
- Issue 14545, closed, challenge upheld: the old settled-text had wrongly extended the constant-curvature cap `w <= 1/2` to variable-curvature surfaces.

No folder `pc-5599` exists in this repository. The work below does not repeat the genus-2 family or claim priority for the total-weight cap `1/2`.

## 19:25. Literature route

Opened, as HTML or LaTeX source:

- Nonnenmacher, arXiv:2606.12098, Theorems 4 and 5 and the cat-map discussion in Section 5.6. Theorem 4 is the entropy bound `(d - 1)/2` in constant curvature `-1`, and Riviere's half-integral bound on surfaces. Theorem 5 is full support on surfaces. Section 5.6 records that quantized cat maps do attain entropy equal to half the Liouville value, by a convex combination of Liouville measure and periodic orbits.
- Dyatlov, arXiv:2109.09053, Theorem 3 and Conjecture 4.3. The survey says explicitly that a convex combination of Liouville measure and a closed geodesic has full support, so full support does not kill a positive weight. Conjecture 4.3 asks for a strict inequality `h > (d - 1)/2` on hyperbolic manifolds.
- Riviere, arXiv:0809.0230, Theorem 1.2 and equation (4). Equality in Ruelle's inequality is stated to hold if and only if the measure is Liouville, for an Anosov flow, with attribution to Ledrappier-Young 1985. That 1985 article was not opened.
- Anantharaman-Koch-Nonnenmacher, arXiv:0704.1564, the main entropy theorem and the Ruelle display.

An arXiv API query for semiclassical entropy and geodesic flow returned those papers and did not surface a theorem that the directed weight is at most `1/4`.

Dead end: re-proving or numerically sharpening the genus-2 ceiling. Issue 21419 already does that, and the checker failure there was the missing Lean file, not a gap in the ceiling. Another dead end: citing Lindenstrauss's arithmetic QUE as if it were a new partial solution. It answers a genuine special case, but it is a 2006 theorem and does not touch the general metric in the problem.

## 19:31. Two routes to a directed-orbit bound

Route 1. The time-1 map of a periodic orbit is a circle rotation. Rotations are rigid, and rigidity forces metric entropy zero for every finite partition. Kolmogorov-Sinai entropy then splits off the periodic pair. In constant curvature the entropy lower bound `(d - 1)/2` and Ruelle's upper bound `d - 1` force the pair to carry mass at most `1/2`.

Route 2, surfaces only. The same splitting applied to Riviere's integral lower bound, plus a Riccati maximum principle, gives a pinching form of the ceiling.

The two routes meet in constant curvature. Both give a pair bound of `1/2`. They become a per-orbit bound of `1/4` only after a separate fact: a unit-speed orbit never meets its reversal, because a return with opposite velocity would force the geodesic velocity to vanish halfway along, and real eigenfunctions (and simple eigenvalues) have reversal-symmetric semiclassical measures. A first attempt used only interval partitions to show that rotations have entropy zero. That does not cover an arbitrary measurable partition. The argument was replaced by a rigidity argument that estimates conditional entropy on the disagreement set. That is the proof in `proof.md`.

The factor `1/4` was checked against the direction of the entropy inequality. The cap needs an upper bound on the entropy of `mu` in terms of the complement. The opposite direction would not limit the weight.

## 19:40. Certificate

`verify_certificate.py` uses `sys` and `fractions` only. It checks the constant-curvature rearrangement, the surface pinching identities on a fixed list of rational pairs, saturation to exact equality, `SL(2)` trace reversal, and the expanding eigenvalues `2` and `5` of two explicit monodromy matrices. Negative controls reject weights above the cap, matrices outside `SL(2)`, and a wrong eigenvalue. Running `python3 -O` exits with status 2.

## 19:45. What was not proved

No construction of eigenfunctions with `w > 0`, and no proof that `w = 0`. The equality case in dimension greater than 2 is left at equality in Ruelle's inequality, without an identification with Liouville measure. Complex superpositions inside a multiple eigenvalue are excluded from the `1/4` theorem on purpose.
