# Research log, PC-225

Times are UTC on 2027-01-02.

## 19:58 Target and sources

Read join.txt, the founding entry no = 225, and the Delphi mirror of the problem page. The authoritative question is the negativity of the forward coefficient c_2(0) with gravitons and light loops. The checker scope is narrower: the tree-level Regge moment model at epsilon = 0.01 and alpha' M_s^2 = 2, three even energy moments, the slope moment, and the order-18 crossing inequality.

Accepted records in commons_contributions.json:

- Issue 470, Han, grade B, checker score -104626, continuous optimum enclosed at about -104625.6118372029, unique four-atom measure. Repository youn34756-ship-it/PC-000225.
- Issue 1384, Asagiri, grade C. The contributions record describes a pre-floor rational improvement that does not change the integer, plus a sharpness cell for the same model. The GitHub API returned 404 for issue 1384 itself. A search hit the review title of issue 1432, "Unique runner-up before flooring and differentiability on the Regge contact faces."
- Issue 3915, same integer -104626, labeled not accepted.
- Issue 21863, open review confirming 470 inside the three-moment model and stating that light loops remain outside it.

Cloned Han's repository. The model is E[y^2] = 1/4, E[y^4] = 1/6, E[y^6] = 1/8, E[G] = 2, E[N_18/y^22] <= 0, objective 1/50 + E[K], y in [1/100, 1], even spins. The README states there is no L4 branch in the checker and that the integer -104626 is optimal for that relaxation.

Conclusion of this pass: a larger lower bound inside the three-moment relaxation would be false. The official task files on Hugging Face are gated for this account, so the checker binary was not downloaded. That does not matter for the relaxation: Han's dual already matches a primal.

## 20:05 Papers

Read Noumi-Tokuda, arXiv:2212.08001, HTML rendering, through sections 2, 4, 5, and 6.3. Equation (4.17) fixes every forward moment <y^{2n+2}> = f/(2n+4), n >= 0. Equation (5.21) is the benchmark -1003700 at the registered parameters. Section 6.3, equation (6.10), is the weakened loop scaling M at least on the order of min(m_th, m_th^2 sqrt(alpha')), and the text leaves a sharper loop analysis open.

Read Caron-Huot and Tokuda, arXiv:2406.07606. In their string-inspired loop the 1/m^2 pieces cancel, and section 5 says a general unitarity bound on the finite remainder is still open. Restating that cancellation is not a new bound.

Read the abstract of Dong, arXiv:2610.19149, via the paper record and the founding list. It is an infrared-finite wall smearing with a quoted factor 4.53, not this FESR moment problem.

## 20:12 Route A, dead: beat -104626 inside three moments

The published enclosure sits strictly below -104625.6118372028664490805067342394157732246294. Any certified lower bound strictly above that number is false for the three-moment feasible set. Stopped.

## 20:14 Route B, tried and not filed: light loops

The weakening in (6.10) comes from allowing an arbitrary positive spectrum down to m_th. Partial-wave unitarity and an explicit one-loop cut could in principle restore a heavy-scale bound. Caron-Huot and Tokuda already show the cancellation mechanism in one completion and say the general finite remainder is open. A model-specific restatement would not beat a record. A general proof did not come out in a form that was both unconditional and stronger than (6.10). Not filed.

## 20:16 Route C, the one that is filed

The registered moments are (4.17) at n = 0, 1, 2 with f = 1. The same line at n = 3 is E[y^8] = 1/10. Han's approximate four-atom masses give E[y^8] about 0.09823, not 1/10, so the three-moment minimizer is infeasible once the next identity is restored. That numerical check used the published approximate atoms and is only a guide.

A discretized linear program with the extra equality produced a primal value near -98025 on a coarse grid, against a reproduced three-moment value near -104626. Adding y^10 as well moved the coarse primal near -74055, and adding y^12 near -70812. Those coarser numbers are upper bounds on minima of restricted grids, not theorems.

The y^8-and-y^10 dual search stalled: a spin-180 energy near 0.69 kept a residual near -3e9 because columns with a huge crossing kernel were filtered. That candidate was abandoned. The filed theorem uses only the one new equality E[y^8] = 1/10.

## 20:22 Dual search and a failed candidate

A dual linear program for the y^8 moment, forced residual margin 5, looked nonnegative on a 1001-point energy scan and gave a bound near -98094. Frozen at denominator 10^8, exact evaluation of the cleared polynomial at spin 144 was negative (residual about -0.91 near y = 0.7965). The valley sat between scan nodes. Discarded.

Rebuilt the dual on a 4001-point scan with margin 30. After three cuts the sampled minimum was 30.0000 at spin 142, and the bound was about -98115.965. Weights were rounded to denominator 10^10.

## 20:27 Exact certificate

verify_certificate.py checks, in fractions only:

- two constructions of N_18 agree, leading coefficient 2, constant term 0;
- the kernel expansion agrees with the accepted dual-checker recurrence on four samples;
- Bernstein degree 30 on [1/100, 1], depth at most 18, for even spins 0 through 360 (181 spins, 275 leaves);
- an X^18 tail bound from spin 362 on;
- B = -29434789509769229/300000000000, floor -98116, strictly above -104626 and above the quoted three-moment enclosure end;
- six wrong inputs rejected (doubled l3, negated beta, zero beta on the tail test, wrong y^8 right-hand side, l0 shifted by one million, and the claim that B equals -104626).

`python3 -I -B verify_certificate.py` exits 0. A second run was byte-identical. `python3 -I -B -O` exits 2.

Depth 10 was not enough for spin 144 even after the good dual, because the Bernstein form stays negative on intervals that are still too wide. Depth 18 closes those leaves. The polynomial values on the hard spins stay near the margin 30, so the depth is a proof artifact, not a sign change.

## Decision

File the n = 3 theorem as partial progress. Do not claim a checker-score improvement, a light-loop theorem, or optimality under H1-H6.
