# RMPR Research and Verification Log -- PC-91248

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91248_work/`
- **Deliverable package:** `/workspace/yang-mills/rmpr4/pc91248/`
- **Date:** Monday, Dec 28, 2026 (America/Chicago, UTC-6)

## Research Trajectory

1. **Problem intake and baseline audit.** Read Issue #11177 (`pc-91248_problem.md`) and the proposer's pinned 25-page analysis (`DelicateNorman/thirteen-ice-climates@aec0730`). Confirmed the proposer proved $m \le 4$ margins globally (Theorem 1) and $\ge 13$ climates for $0 < d \le 10^{-6}$ plus asymptotic $= 13$ as $d \downarrow 0$ at $(\sin\beta = 4/5, c = 1/2, h = 3/4)$ (Theorem 2), leaving open whether $> 13$ climates can coexist anywhere in $(\beta, c, h, d)$.
2. **Coordinate reduction and exact spectral/power-series discovery.** Rewriting the problem in $x = \sin\phi \in [-1, 1]$ revealed the exact Legendre / Associated-Legendre eigenbases for $\mathcal{L}_0$ and $\mathcal{L}_1$ (identical eigenvalues $1 + d^2 n(n+1)$ for $n \ge 1$), the exact positive-coefficient power series $l(x) = \sum_{k=0}^\infty c_k ((1+x)/2)^k$ with $c_{k+1} = \frac{k(k+1)+d^{-2}}{(k+1)^2} c_k$ and Wronskian $W_0 = 2 d^2 l(0) l'(0)$, and the M-matrix property of $M$ (yielding strict monotonicity of branches in $h$ and ruling out symmetry-breaking pitchfork bifurcations from even climates).
3. **Exact obliquity trichotomy.** Derived $S''(0) = \frac{8}{\pi^2}(K(s^2) - 2 E(s^2))$ and the all-positive-coefficient series for $K(m) - 2 E(m)$, certifying the second critical obliquity $m_2 = s_2^2 \in [82611476/10^8, 82611477/10^8]$ ($\beta_2 \approx 65.3550^\circ$).
4. **Exploratory scans on exact orbital $S(\phi)$ vs. synthetic forcings.**
   - Finite-volume Green's-matrix scans of 1-margin `01` (882 tuples of $(d, \beta, c)$) and 2-margin `101` / `010` (100 tuples) for the exact orbital $S(\phi)$ found zero violations of the 13-climate slot counts (after identifying and fixing a discrete pole-cell omission artifact in the exploratory 2-margin grid script).
   - Analysis of the 1-margin derivative $F'(a) = R_a(a) - (1-c) S(a)(G_0(a,a) - G_1(a,a))$ showed that the kernel $K(a, y) = G_1(a, y)[c + (1-c)\mathbf{1}_{y>a}]$ is NOT totally positive and that a low-slope shelf in $S$ can split a single increasing interval of $S$ into two increasing intervals of $U_a(a)$.
   - Constructed an explicit degree-6 even positive polynomial $S(x)$ with strictly positive derivative on $(0, 1]$ (only 2 monotone intervals $(-, +)$) and discovered 7 strictly stable climates at $(d, c, h) = (1/5, 1/20, 543/5000)$, with automatic global phase consistency via $c S_{\max} < h < S_{\min}$.
5. **Universal large-diffusion and weak-contrast rigidity.** Proved the uniform flux-integral slope bound $|U'(x)| \le \frac{S_{\max} - c S_{\min}}{d^2}$ and combined it with $Q[1] > 0$ for universal large-$d$ rigidity (Theorem 3), and with the maximum-principle variation-diminishing property of $U_1$ and Gale--Nikaido univalence for explicit weak-contrast uniqueness (Theorem 4).
6. **Zero-float exact verification and hygiene audit.** Implemented `verify_certificate.py` using 112-bit outward-rounded dyadic rational interval arithmetic and exact `fractions.Fraction` polynomial algebra (stdlib-only, zero floats, AST-verified). Passed `180` exact checks + `9` adversarial negative controls (`189` total) in `0.838s` under `python3 -I -B` (exit `0`) and failed closed with exit `2` under `python3 -I -B -O`.

## 2026-12-29 — Revision 2

Reviewed both points in the review by @Schuture on issue #12253. Runtime: RMPR 4.0.0-alpha.5; existing package, no new project initialised.

1. **Theorem 4(2), fixed.** Re-derived the weak-contrast estimates. They hold for every stationary solution and preserve the sign of $U_1-h$ outside and at the endpoints of the intervals $I_j$. Each $I_j$ therefore contains exactly one margin. Only the phase pattern of $U_1$ is possible, and injectivity gives at most one stationary solution. Updated `proof.md` and `RESULTS.md`.
2. **Theorem 5, weakened.** The seven climates rule out a general bound of at most five and the claim of one strictly stable climate per phase pattern. They do not exceed thirteen. Withdrew the stronger conclusion and the word "sharp" from the current text; earlier wording in this log is history.
3. **Verification.** Ran `GOMAXPROCS=1 python3 verify_certificate.py`: 234 exact checks and 16 negative controls passed (250 total); a rerun was byte-identical, and `python3 -O verify_certificate.py` exited 2. Removed the `math` and `time` imports and all timing output.
