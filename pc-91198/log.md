# RMPR 4.0.0-alpha.5 Research Log — PC-91198

## Session Metadata
- **Problem:** PC-91198 (*What is the leading bending cost of a nearly shortest Möbius band?*), Issue #10714.
- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Baseline (Zhang & Cui, pinned commit `6f5f9697`):** $41.37 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) < 141.225$.

## Literature Verification
- Opened and verified all 5 primary references plus the proposers' repository (`README.md`, `proof.md`):
  - Schwartz [1] (`arXiv:2308.12641v12`, *Ann. of Math.* 2025), Schwartz [2] (`arXiv:2412.00572v1`), Brown--Schwartz [3] (`arXiv:2310.10000v1`), Kirby--Fried [4] (`arXiv:1307.3540v1`), Moore--Healey [5] (`arXiv:1509.00147v2`).

## Pivots, Refuted Dead Ends, and Hostile Audit Checks

1. **Pivot 1 (Removing the horizontal-panel height-ratio bottleneck):**
   - *Diagnosis:* The proposers' horizontal-panel construction forced $r = 2M_P/M_Q$ and $w_i + w_{i+1} < 2\delta/3$, limiting uniform cylindrical turns to $15\pi^2 \approx 148.04$ and optimized 2-profile turns to $141.224$ (even exact Euler--Lagrange pendulum profiles only reach $140.921$ under horizontal panels).
   - *Breakthrough:* Tilting the three flat panels by $O(\delta)$ allows three nearly equal widths $(w, w, (1+\varepsilon)w)$ with strict affine separation $z_2 < z_0 < z_1$ (minimum gap $h M_\Phi\varepsilon w$), immediately dropping the cylindrical upper bound to $12\pi^2 \approx 118.435$.
   - *Refuted dead end (singular Jacobian):* Initial 3D root-finding with fixed $m = (\ell, -\ell, \ell)$ and free $(L_0, L_1, L_2)$ failed because shifting $L_0 = L_1 = L_2$ equally is a null mode (pure triangle rescaling, $\det = 0$; recorded as negative control `N08`). Fixing $L_0 = m + g_0 w$ and freeing $m$ yielded an invertible $6 \times 6$ Jacobian with exact constant determinant $\det J = 27/8$ (`P03`).
   - *Bug caught during exploration:* Using global signs $(+1, +1, -1)$ in the local Darboux frame inverted Turn 1's vertical direction because $N$ flips sign after Turn 0. Correcting to local signs $\eta = (+1, -1, -1)$ produced exact 3D closure ($|\text{res}| < 5 \times 10^{-16}$) and strict panel ordering $z_2 < z_0 < z_1$ everywhere.

2. **Pivot 2 (Conical / varying-slope developable turns via exact Darboux ODE):**
   - *Breakthrough:* Introducing an odd ruling-slope derivative $\sigma_i(t) = \operatorname{sgn}_i\zeta(t)$ ($|\zeta| < 1$) inside each turn shrinks the required excess length per turn from $w$ to $(1 - K_{\Phi,\zeta})w$ where $K_{\Phi,\zeta} = \int_0^1 \zeta(t)\cos\Phi(t)\,dt$.
   - *Hostile audit catch (CRITICAL):* Testing constant $z = 0.80$ gave $\delta E \approx 81.1$ with machine-precision closure, **but** our hostile 3D point-cloud check discovered that Turn 2 **pierced right through Panel 0** ($z_k$ changed sign across 244 projected points; recorded as negative control `N04`)! Refuted the naive $z = 0.80$ claim immediately.
   - *Exact symbolic diagnosis:* Symbolic $O(w)$ expansion of Turn 2's Panel-0 transverse coordinate $y_0(t, y)$ revealed the exact universal clearance law $\max(dy_0/h) = -(1 - 3K)/2 - (1-K)\varepsilon/2$, proving strict Turn 2 vs Panel 0 disjointness if and only if $K_{\Phi,\zeta} < 1/3$ (`P08`, `N03`, `N04`).
   - *Separating Hyperplane Theorem:* Further hostile check of Turn $i$ vs Turn $i+1$ near the shared tight vertex proved that the exact same condition $K < 1/3$ makes the hyperplane $s_i = m/2 + \frac{1}{2}g_i w$ strictly separate Turn $i$ from Turn $i+1$ by distance $g_i w > 0$ (`P09`, `N05`).
   - *Optimal smooth closed-form profile:* Choosing $\Phi_0(t) = \pi t$ and $\zeta_c(t) = c\cos(\pi t)$ ($c \uparrow 2/3$, already $C^\infty$ at $t = 1/2$) gives $K = c/2 < 1/3$ and exact rational hypergeometric series $C_{\cos}(2/3) = 8\pi^2 \sum_{k=0}^\infty \frac{\binom{2k}{k}}{(2k+1)9^k} < 86.4255$ (`P12`), within $0.84$ of the constrained $K \le 1/3$ variational optimum $\approx 85.59$.

3. **Pivot 3 (Pure-rational lower bound sharpening):**
   - *Refuted dead end:* Initial 128-cell `Fraction` loop took 4.3 s and only reached $40.05$; initial `int` loop used $1 + z_0$ instead of exact $1 + z_1$ and truncated Taylor series for $G(z)$ near $z = 1$, stalling at $41.33$.
   - *Fix:* Switching to exact $(1 - z_{j+1})\mathrm{hi} + (1 + z_{j+1})\mathrm{lo}$ on $[z_j, z_{j+1}]$ and dyadic range reduction for $G(z) = \frac{1}{2z}(m\ln 2 + 2\operatorname{atanh} u)$ ($u \in [0, 1/3)$) certified $\liminf \delta B(\delta) > 41.581734$ in `~1.2 s` with zero floats (`P18`).

## Final Audit
- All 6 deliverables checked for zero tabs, zero guillemets, exact file count, exact `submit-solution.yml` formatting, `36/36` verifier pass, and `-O` exit code `2`.

## Revision 2 (2026-12-28)

Response to the maintainer's needs-changes review on issue #11395 (Schuture, 2026-12-28). Entries above are kept as history; where they conflict with this entry, this entry supersedes them.

- **Point 1 (K < 1/3 as an exact barrier): weakened.** Re-derived the Step 5 estimate of Theorem 2 with g0 kept free: the bound is (3K-1)/2 + (3K+1)eps/2 - g0, which reduces to (9) at g0 = (1+K)eps and becomes negative for any K once g0 is large enough. So the Pivot 2 statement above ("if and only if K < 1/3") is wrong: Theorem 2 is only a sufficient condition for the choice g0 = (1+K)eps. A positive Step 5 bound only means the argument does not apply; it is not a piercing. The z = 0.80 point-cloud observation (K = 1.6/pi, about 0.51) stays a single numerical observation. Theorem 2 is restated, Remark 2.1 is added, and N03-N05 are reworded (no piercing claimed). New checks P23, P24, P25 and N15.
- **Point 2 (85.59 as the embedded 3-turn conical infimum): weakened (withdrawn).** The value 85.59 was the infimum of 12 pi^2 (1-K) J under K <= 1/3, a restriction that is not shown to be necessary. The maintainer's K = 3/8 cosine band (eps = 1/100, g0 = (1+K)eps) has cost formula in (84.925767, 84.925768), certified in P26. The former Theorem 6 (barrier, 85.59 infimum, conditional reduction, Route A / Route B) is withdrawn; the Pivot 2 remark "within 0.84 of the constrained K <= 1/3 variational optimum" no longer has a role. New control N16.
- **Unchanged:** the main enclosure 41.5817 < liminf <= limsup < 86.4255 (Theorems 3-5) does not use the withdrawn statements.
- **Verifier:** removed the `math` and `time` imports (local exact `isqrt` and `comb`), removed the timing output, and added P23-P26 and N15-N16. 42/42 checks pass (26 positive, 16 negative); `python3 -O` exits 2; `check_output.txt` regenerated and byte-identical on rerun.
- **Open:** whether the K = 3/8 band (or any K >= 1/3 band) is embedded for all small w; this would improve the upper bound but is not claimed.
