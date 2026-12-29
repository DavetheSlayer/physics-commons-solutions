# Research Log: PC-91246

## 1. RMPR 4.0.0-alpha.5 Startup Receipt
- **Runtime:** `rmpr4-alpha` version `4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`.
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91246_work` (deliverables in `/workspace/yang-mills/rmpr4/pc91246`).
- **Source policy:** `literature_enabled` (trusted owner defaults); `rmpr.public-strategies` available (17 cards); TheoremSearch standing policy active (not invoked; direct derivation succeeded).
- **Opened materials:** `/workspace/yang-mills/rmpr4/pc-91246_problem.md` (Issue #11147) and the proposer repository `DelicateNorman/flashing-ratchet-resonance` at commit `b745916a45cb8220228d1ee2c61c942a67aa082b` (`README.md`, `proof.md`, `witness.py`, `blocks.py`, `limits.py`).

## 2. Exploratory Analysis and Counterexample Search
- Derived the reflection symmetry $V_1(a - x) = 1 - V_1(x)$, proving $J(f; a, -H) = -J(f; a, H)$ and hence that the weak-potential expansion starts at $O(H^3)$: $J(f; a, H) = H^3 J_3(f; a) + H^5 J_5(f; a) + \cdots$.
- Derived both the exact real-space integral representation $J_3 = \frac{1}{8}\int_0^1 V_1'(-2 V_1 g_t + g_t^2)\,dx$ and the exact Fourier triple-sum identity, and cross-checked against the exact 7x7 matching system at $H = 10^{-2}$ (relative agreement to $O(H^2) \sim 10^{-5}$).
- Scanned 130 $(a, H)$ pairs ($a \in [10^{-3}, 0.499]$, $H \in [10^{-2}, 5000]$) plus a transition sweep at $a = 10^{-3}$, $H \in [0.1, 10^6]$ where the optimal rate moves from $f_* \sim 15/(4a)$ to $f_* \sim 4/a^2$. Found zero anomalies ($J' < 0$ followed by $J' > 0$).
- Tested log-concavity in $\log f$: found that $J_3(e^u; a)$ and $J_\infty(e^u; a)$ are strictly log-concave in $\log f$, whereas exact $J(e^u; a, H)$ at large $H$ ($H = 20, 100$) is not globally log-concave because of the crossover on the right tail from exponential decay $e^{-a\sqrt{f}}$ to algebraic decay $c_\infty / f$.

## 3. Exact Closed-Form Discovery and Proof Construction
- Evaluated the exact branch integrals for $J_3(2s^2; a)$ in closed form, obtaining $J_3(2s^2; a) = \frac{\Delta_1(s)}{16 D(s)} + \frac{\Delta_2(s)}{64 D(s)^2}$ with the exact differential link $\Delta_2(s) = 2\Delta_1(s) + s\Delta_1'(s)$.
- Discovered the weak-potential peak scaling as $a \downarrow 0$: $J_3(2\sigma^2/a; a) = \frac{1}{32} - \sqrt{a}(\frac{\sigma}{24} + \frac{5}{64\sigma}) + O(a)$, giving $f_*(a) = \frac{15}{4a} + O(a^{-1/2})$ and $J_3(f_*(a); a) = \frac{1}{32} - \sqrt{5a/384} + O(a)$.
- Discovered that $-H_1(w)$, $2 A_1(w)^2 B_1(w)^2 + H_1(w)$, and $-H_2(w)$ all have strictly positive Taylor coefficients for every nonzero even degree, yielding exact integer-certifiable proofs of $-2 < (\log g_1(e^v))'' < 0$ and $(\log g_2(e^v))'' < 0$.
- Combined a self-contained 1D monotone-transport proof of strict log-concavity of $\Delta_1(e^u), \Delta_2(e^u)$ with the exact differential inequalities $\beta' > \beta(1 - \beta)$ and $\beta' > (1 - \beta)(3\beta - 1)$ for $D(e^u)$ and an exhaustive 4-case critical-point curvature bound (certified in pure `fractions.Fraction`) to prove strict unimodality of $J_3(f; a)$ for all $a \in (0, 1/2)$.
- Proved global strict two-sided unimodality of the exact current $J(f; a, H)$ on all of $(0, \infty)$ for $0 < H < H_0(a)$ by combining the global-in-$f$ $L^2(\mathbb{T})$ Neumann series (controlling $(0, f_1]$ and $[f_1, f_2]$) with complex-sector Cauchy estimates on $t^2 J(t^2/2; a, H)$ (controlling $[f_2, \infty)$ uniformly in $f^2 \partial_f R_5$).

## 4. Verification and Bug Catch
- Implemented `verify_certificate.py` in 100% pure-Python stdlib (`fractions.Fraction`, `int`, zero floats) with fail-closed `-O` guard (exit code `2`).
- First run caught two issues: (1) for $2n \le 10$, the $E^0$ polynomial term contributes to $-H_1$ so the $k \ge 1$ closed form applies for $n \ge 6$ while $n = 0..10$ are checked directly on the full Laurent polynomial; (2) a hand-computation typo in the small-$z$ coefficient of $\psi_2(z)$ ($-2/15$ instead of $-4/45$) was caught immediately by the slow-switching exact rational check `c_slow == Fraction(1, 720)` and corrected.
- Final verification: `python3 -I -B verify_certificate.py` exited `0` with 12/12 main exact rational check suites passed and 6/6 adversarial negative controls rejected; `python3 -I -B -O verify_certificate.py` exited `2`.

## 5. 2026-12-28 — Revision 2

Response to the review by @Schuture on issue #12148. Runtime: RMPR 4.0.0-alpha.5, manifest_sha256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`; no new project was initialised.

- Point 1: rederived the near-symmetric limit of Theorem 3. The previous value was half the correct value. The corrected limit is $\frac{g_1(z)}{4 h(z)} + \frac{g_2(z)}{16 h(z)^2}$, and Section 4 of `proof.md` now writes out the substitution.
- Point 2: opened Rozenbaum et al. (2016), Phys. Rev. E 94, 052140, and Rozenbaum et al. (2023), J. Chin. Chem. Soc. 70, 209–218 (archived copy of the Belarusian State University repository PDF). Verified that (1.2) is equivalent to Eqs. (21)–(22) of 2016 and Eqs. (12)–(13) of 2023, and that the low-frequency slope is already given in both. These sources had not been cited in the original submission. Sections 1–4 above are retained as the historical record; their wording about discovering the closed form or the peak scaling does not claim priority. The added Section 2.4 of `proof.md` records the comparison, and priority claims in the current statements were removed.
- Added 14 exact Revision 2 checks and 8 negative controls to `verify_certificate.py`, including a comparison of the current `proof.md` and `RESULTS.md` against superseded wording. Current results: 12/12 main check suites, 14/14 Revision 2 checks and 14/14 negative controls; `python3 -O` exits 2.
