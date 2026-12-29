# RMPR4 Research Log — PC-91201

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Date:** Monday, Dec 28, 2026 (America/Chicago)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91201/`

## Trajectory, Dead Ends, Pivots, and Verification

1. **Problem intake & pinned-materials inspection:**
   - Loaded `/workspace/yang-mills/rmpr4/pc-91201_problem.md` (Physics Commons Issue #10755, PC-91201).
   - Attempted GitHub REST API lookup (rate-limited with HTTP 403); pivoted immediately to `raw.githubusercontent.com` at the pinned commit `35ba6cb340425d0404836c41a37ef50f5707c20d` of `wjw12/openrsi-plaquette-dipole-200k`, fetching `model.json`, `small_0.15_1.json`, `impurity.py`, `response.py`, `small.py`, `zero_0.15.txt`, `zero_0.26.txt`, `README.md`, and `log.md`, plus Physics Commons Issue #7674 (accepted PC-90832 solution), Crossref metadata for PRB 90, 235105 (Hafermann et al. 2014), and arXiv API metadata for `0709.0019`, `0909.1625`, `1311.6819`, `1811.08343`, and `cond-mat/0211165`.

2. **Hardware feasibility assessment & strategic pivot:**
   - Checked host resources: 8 CPU cores, 15 GiB total RAM, 3.0 GiB available RAM (shared box).
   - Full 16-orbital thermal Lanczos ED at 200 K requires sectors up to $(9,9)$ ($1.31 \times 10^8$ states, $\sim 1.05\text{ GB}$ per raw double-precision vector before symmetry reduction) and hundreds of thermal states plus $G_K$ at all momenta across $N \in \{17..21\}$. This is infeasible on 3.0 GiB available RAM.
   - Pivoted honestly to **unconditional rigorous mathematical Partial progress**: exact symmetry/selection-rule reductions, closed-form momentum-block dimensions, exact $U=0$ and $V=0$ limiting solutions, exact non-perturbative $f$-sum rules and high-frequency vertex-correction theorem, exact Stieltjes-measure inequalities and static lower bounds, and an Exact Conditional Reduction Theorem.

3. **Discovery & verification of the non-perturbative $f$-sum-rule vertex-correction identity:**
   - Derived $[[P, H], P] = -\frac{1}{4} H_{\mathrm{hyb}}$ and $[[P', H], P'] = \frac{9}{8}\sum (e_{K+Q,l}-e_{Kl}) n_{Kl\sigma} + \sum (\frac{3}{4}V_{K+Q,l}-\frac{13}{16}V_{Kl})(d^\dagger_{K\sigma} b_{Kl\sigma} + \mathrm{h.c.})$, both strictly independent of $U$ because $[P, H_U] = [P', H_U] = 0$.
   - Derived $M_1(B) - M_1(P) = U (\langle N_d \rangle^2 / 16 - \sum_{i=0}^3 \langle n_{i\uparrow} n_{i\downarrow} \rangle) = -U \sum_i \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})$.
   - **Dead end / bug caught during numerical check:** Initial 8-orbital dense ED script (`_test_sumrules.py`) hit memory pressure on the $4900 \times 4900$ $(4,4)$ sector; pivoted to a 6-orbital interacting ED test (`_quick_test.py`). Initial run showed a discrepancy in `M1_B_direct` caused by a Python bitwise `~` bug (`~((masks >> i) & 1)` evaluating truthy for both 0 and 1). Fixed to `((masks >> i) & 1) == 0`, after which `M1_P` matched to `5.55e-17` and `M1_B` matched to `2.67e-15`.

4. **Discovery of closed-form $\mathbb{Z}_2 \times \mathbb{Z}_2$ character formula & Stieltjes bounds:**
   - Noticed from exact combinatorial enumeration that odd-$n$ sectors split equally across all 4 momenta while even-even sectors have an exact excess $\binom{8}{n_\uparrow/2}\binom{8}{n_\downarrow/2}$ in $K=(0,0)$ ($3{,}136 = 56^2$ for $(10,10)$, $4{,}900 = 70^2$ for $(8,8)$). Proved the general formula for all $L$ via the $\mathbb{Z}_2 \times \mathbb{Z}_2$ character generating function $(1 - z^2)^{2(L+1)}$.
   - Proved concavity of both $1/F(s)$ and $s F(s)$ for Stieltjes transforms $F \in \{D, D', B\}$, yielding $\frac{5}{32} F_1 + \frac{27}{32} F_3 \le F_2 \le \frac{8 F_1 F_3}{5 F_3 + 3 F_1}$ and sharp static lower bound $F_0 \ge \frac{3 F_1 F_2}{4 F_2 - F_1}$.

5. **Pure-rational certificate construction & audit:**
   - Built `verify_certificate.py` using only standard-library `int`, `fractions.Fraction`, `math.comb`, `sys`, and `time.perf_counter_ns` (zero floating-point numbers or assertions anywhere).
   - Fixed one literal-newline escaping typo and one over-tight rounding digit on `0.26_200K_B` static lower bound (`35461/100000` $\to$ `35454/100000` against exact `0.3545487...`), and upgraded `N08` to an explicit rational-eigenvalue $U=0$ comparison of $D_1^{(0)}$ vs $D'^{(0)}_1$.
   - Final run: `python3 -I -B verify_certificate.py` passed **36/36 checks** (22 positive + 14 adversarial negative controls) in **167.2 ms**; `python3 -I -B -O verify_certificate.py` failed closed with exit code **2**.
   - Cleaned up all scratch scripts (`_test_sumrules.py`, `_quick_test.py`, `_explore_pc91201.py`) and `__pycache__`.

## 2026-12-28 — Revision 2

- Reviewed the three points raised by the maintainer on Issue #11507 and re-derived each with exact arithmetic; all three were valid.
- Corrected Corollary 1.1 and the summaries to use the signed momentum difference; the $(8,10)$ sector has a deficit of $3{,}920$ states at momentum $(0,0)$.
- Compared the six numerical static lower bounds with the 100 K frequency values in the problem statement (Issue #10755) and the pinned files `zero_0.15.txt` and `zero_0.26.txt`. The existing monotonicity bounds are larger in all six cases. Withdrew the six extrapolated bounds as results.
- Added the previously missing $64 \times 64$ many-body check of $[[P',H],P']$.
- Rechecked Issue #7674: it reports numerical sector-weight estimates. Restated $\eta \le 10^{-4}$ as an unproved assumption and added the resulting $D_1$ and $R_1$ errors beside the $B_1$ figure.
- Removed timing and the `math` and `time` imports from `verify_certificate.py`. Regenerated `check_output.txt`: 44/44 checks passed (26 positive + 18 negative controls); optimized mode exits with code 2. See `REVISIONS.md`.
