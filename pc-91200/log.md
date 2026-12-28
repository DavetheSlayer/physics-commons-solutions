# RMPR4-Alpha Research Log — PC-91200

## Startup Receipt
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Workspace:** `/workspace/yang-mills/rmpr4/pc91200/`
- **Target:** PC-91200 (Physics Commons Issue #10754) — prove or disprove $\Delta'(\kappa) \ge \frac{32}{3\pi^2}\delta$ for every compact convex plate $K \subset \mathbb{R}^2$ of perimeter $2\pi$ and every $\kappa > 0$.
- **Sources opened and verified:** PC-91200 problem statement, Zhang–Cui `README.md` / `proof.md` / `probe.py` (commit `b7a1bac0`), Borell (1984) via NUMDAM DOI `10.24033/asens.1480`, Alvarez–Tellez (2010) `arXiv:1006.1873v1`, Muratov–Novaga–Ruffini (2018) `arXiv:1607.04920`, Wang–Liu (2026) `arXiv:2612.16692v1`.

## Exploration & Refuted Dead Ends
1. **Counterexample hunt across convex shapes:**
   - Re-ran spectral ellipse evaluation across $t \in [0.01, 0.95]$ and $\kappa \in [0, 5]$: every ellipse strictly exceeds $32/(3\pi^2) \approx 1.08076$ and increases monotonically with $\kappa$ toward $2$.
   - *Dead end / calibration catch 1:* Initial Cartesian grid BEM showed spurious negative $D_\kappa$ on small-$\delta$ shapes (`CutDisk`, `Stadium L=0.2`), immediately caught by the unit-disk calibration ($+0.084$ staircase bias). Replaced with boundary-fitted polar panel BEM with exact analytical near-field rectangle potentials (`Disk C_0 = 7.9988` at $24\times 72$).
   - Scanned regular $m$-gons ($m=3,4,5,6,8$), superellipses ($p \in [1.3, 8]$), stadiums ($L \in [0.2, 3]$), lenses, cut disks, Reuleaux triangle, and 46 random convex support functions: zero counterexamples. Stadiums ($L \approx 1.2$–$1.5$) achieve lower $D_0 \approx 1.108$ than ellipses of equal $\delta \approx 0.75$ ($D_0 \approx 1.117$), yet remain well above $1.08076$.
2. **Dead end / hostile catch 2 (Pointwise supersolution):** Tested whether the signed-distance pullback $v(X, z) = u_{\kappa,B}(1+s_K(X), z)$ is a pointwise supersolution of $(-\Delta+\kappa^2)v=0$. Refuted algebraically: $(-\Delta+\kappa^2)v = (\frac{1}{1+s_K} - \Delta_X s_K)\partial_r u_{\kappa,B}$ becomes negative on flat rim segments where $\Delta_X s_K = 0$ (certified in `N10`). Pivoted to using $v$ as an energy competitor in the Dirichlet principle, which cancels the exterior integral identically via Steiner's formula!
3. **Dead end / hostile catch 3 (3D Steiner threshold):** Initially tested $A/\pi \le 1/8$ for the 3D Steiner parallel-surface proof of $D_0 > 32/(3\pi^2)$; exact computation showed $D_0^{\mathrm{par}}(\pi/8) \approx 1.08050 < 1.08076$ (certified in `N02`). Tightened rigorously to $A/\pi \le 3/25$ via a 6-subinterval monotonicity cover (`P09`).
4. **Dead end / hostile catch 4 (Modal $m_1$ relaxation):** Checked whether $m_1(T_t(B))$ could be computed at $O(t^2)$ for higher modes $n \ge 2$ without charge relaxation; caught that $O(t^2)$ relaxation of $\nu_0$ affects $m_1$ at $O(t^2)$ for $n \ge 2$, whereas for $n = 1$ (ellipses) relaxation is identically zero for all $t \in [0, 1)$, giving the exact universal identity $m_1(E) = \pi/3$.

## Key Pivots & Proved Breakthroughs
- **Pivot 1 (Signed-distance pullback + Bathtub Principle):** Exact oblate-spheroidal Jacobian cancellation produced $\phi_0(r) = \frac{2}{\pi}\sum a_m r^{2m}$, and the $M=1$ Bathtub Principle turned $D_0 \ge \frac{8}{\pi^2}(1 - \frac{\delta}{8\pi})$ into the strict universal bound $D_0(K) \ge \frac{8}{\pi^2}(1 + \frac{23}{2048}\frac{\delta}{\pi}) > \frac{8}{\pi^2}$ (75% of the sharp target) with a self-contained 3-line proof of $P(K_{-t}) \le 2\pi(1-t)$.
- **Pivot 2 (1D completing-the-square):** Proved $\phi_\kappa(r) \ge 2\kappa$ for all $\kappa > 0$, yielding the universal capacitance gap $\Delta(\kappa) \ge \max(\frac{2}{\pi}(1+\frac{3\delta}{16\pi}), 2\kappa)\delta$.
- **Pivot 3 (Exact $C^2$ small-$\kappa$ expansion):** Exploited constancy of the $O(\kappa)$ Yukawa kernel shift to prove $\nu_\kappa = \nu_0 + O(\kappa^2)$, exact disk chord moment $m_1(B) = \pi/3$, exact invariance $m_1(E) = \pi/3$ across all ellipses, and $\Delta''(0^+) > 0$ for every nondisk ellipse.

## Hostile Verification & Hygiene Audit
- Built `verify_certificate.py` with 100% pure `int`/`fractions.Fraction` interval arithmetic (Machin $\pi$, `math.isqrt` square roots, power-of-2 range-reduced `ln_ratio_interval`).
- Passed 20/20 positive certificates + 14/14 adversarial negative controls (34/34 in ~11 ms); `python3 -I -B -O` exits with code 2.
- All scratch exploration scripts and `__pycache__` removed; verified zero tabs, zero guillemets, and exact 6 deliverables.
