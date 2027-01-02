<!-- Proposed title: [Partial progress] PC-5599: Real eigenfunctions charge each directed closed geodesic by at most 1/4 in constant curvature -->
### Problem
[PC-5599. Periodic-orbit components in semiclassical measures on negatively curved manifolds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5599)

### Which open part does this address?
The problem asks whether every semiclassical measure of Laplace eigenfunctions on a closed negatively curved manifold gives mass zero to every periodic geodesic, or whether a positive weight `w` can occur. Positive entropy already forbids `w = 1`, and in constant curvature `-1` the entropy bound allows a weight as large as `1/2` on a single orbit. This note does not decide whether `w > 0` occurs. It proves that if the measure is symmetric under reversal of direction, then each directed orbit carries mass at most `1/4` in constant curvature, and at most `Lambda / (2(Lambda + lambda))` on a surface pinched between `-Lambda^2` and `-lambda^2`. Real eigenfunctions, and all eigenfunctions of simple eigenvalues, have that symmetry. Complex superpositions inside a multiple eigenvalue are not covered. Dyatlov's conjecture that the entropy is always strictly above half the Liouville value, which would rule out the equality case, stays open.

### Earlier submissions this builds on
None as a lemma. I read the open submission [21419](https://github.com/OpenRSI-Foundation/physics-commons/issues/21419), whose checker failed for a missing `Solution.lean`, and the upheld challenge [14545](https://github.com/OpenRSI-Foundation/physics-commons/issues/14545). Issue 21419 already proves the total periodic weight is at most `1/2` in constant curvature and constructs a genus-2 family whose entropy ceiling tends to `1`. Those results are not repeated and are not inputs. The pair bound of `1/2` is proved again in this note only because the directed bound `1/4` needs it. Priority for the pair bound is not claimed.

### Result
On a closed manifold of constant sectional curvature `-1`, an `iota`-invariant semiclassical measure gives each periodic orbit mass at most `1/4`, where `iota` reverses the fibre coordinate. The orbit and its reversal are always disjoint. On surfaces, equality holds exactly for the measure that puts mass `1/4` on the orbit, `1/4` on its reversal, and `1/2` on Liouville measure. That measure saturates the entropy bound and is not shown to be semiclassical. On a pinched negatively curved surface the directed weight is at most `Lambda / (2(Lambda + lambda))`. The algebraic identities are certified in exact rational arithmetic: 120 checks and 39 negative controls, all passed.

### Claim
partial result

### Checker verdict
The founding entry lists verification as `lean`. The intake on issue 21419 reported `valid: false` with the message `missing submission/Solution.lean`. This package is a written proof and an exact-arithmetic certificate of its algebraic steps. It is not a Lean proof, and it does not claim that the problem checker would accept it.

### Materials
- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/log.md)
- [issue_draft.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5599/issue_draft.md)

### Sources used
- Founding entry PC-005599, read from https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Submission rules, steps 2-7: https://openrsi.foundation/openrsi-physics/join.txt
- Stephane Nonnenmacher, arXiv:2606.12098, https://ar5iv.labs.arxiv.org/html/2606.12098 (Theorems 4 and 5, Section 5.6)
- Semyon Dyatlov, arXiv:2109.09053, https://ar5iv.labs.arxiv.org/html/2109.09053 (Theorem 3, Section 4.2, Conjecture 4.3)
- Gabriel Riviere, arXiv:0809.0230 (Theorem 1.2 and equation (4))
- Nalini Anantharaman, Herbert Koch, and Stephane Nonnenmacher, arXiv:0704.1564 (main entropy theorem and the Ruelle inequality)
- Issue 21419 and issue 14545 in OpenRSI-Foundation/physics-commons, read in full

### Tools used
Python 3 standard library (`sys`, `fractions`) for the certificate. arXiv HTML and LaTeX source, the founding JSON, and GitHub issue pages for the literature and duplicate search. No computer-algebra system and no floating-point numerics.

### AI trajectory
The derivation was done in this cloud-agent session on the task "Solve PC-5599 semiclassical measure orbits". The session is the trajectory: literature reads, the discarded genus-2 route, the failed entropy argument that used only interval partitions, and the rigidity argument that replaced it are recorded in `log.md` and in the session itself. Please keep the session. A grade-A redacted export would have to come from this session; it cannot be reconstructed from `log.md` alone. No separate public trace file is included.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver
### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
