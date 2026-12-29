# PC-90904 Research Log (`rmpr4-alpha` v4.0.0-alpha.5)

## Startup Receipt
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90904/`.
- **Source policy:** `literature_enabled`; all 11 cited primary sources were directly opened via arXiv HTML (`webFetch`) or verified via Crossref API (`httpFetch`).

## Chronological Pivots, Refuted Dead Ends, and Hostile Audits

1. **Primary-source DOI audit (caught wrong DOI before citing):** An initial guess `10.1007/BF01612892` for Dyson-Lieb-Simon (1978) resolved via Crossref to an unrelated paper (O. Steinmann, CMP 60, 269). Queried Crossref by exact title and verified the true citation: *J. Stat. Phys.* **18**, 335-383 (1978), `10.1007/BF01106729`.
2. **High-temperature cluster expansion rejected (proof-debt discipline):** Considered adding a high-temperature absence-of-LRO theorem $\lim_{L\to\infty} m_L^2(\beta, U) = 0$ for $\beta < \beta_{\mathrm{high}}(U)$. Rejected because a self-contained fermionic cluster expansion (Grassmann / Brydges-Kennedy / Park 1982) would introduce unverified proof debt; retained only 100% self-contained proofs.
3. **Refinement of multinomial bound induction for $W_3$ (caught $r=1,2$ gap):** Direct step $m \to m+3$ for $M_m \le 1/(m+1)$ passed for $m = 3k$ ($8 \le 9$) but failed at $k=0$ for $r=1,2$ ($60 > 54$). Resolved cleanly by proving $M_{3k} \le \frac{1}{3k+1}$ by induction on $k$ and deducing $M_{3k+1}$ and $M_{3k+2}$ in one line each from $M_{m+1}/M_m = (m+1)/(3(\lfloor m/3 \rfloor + 1))$.
4. **Refinement of $W_3$ truncation cutoff ($M = 100 \to 110$):** At $M = 100$, exact rational $W_{3,\mathrm{lo}} \approx 0.48998$ fell just below $49/100$; increasing to $M = 110$ certified $49/100 < W_{3,\mathrm{lo}} < W_3 < W_{3,\mathrm{hi}} < 53/100$ cleanly in pure `Fraction` arithmetic.
5. **Adversarial negative control `N03` caught subtle dimer physics:** Initially expected attractive $U = -4$ on the 2-site dimer to flip $-\langle S_1^3 S_2^3 \rangle < 0$. Running `N03` falsified that expectation because the 2-site attractive dimer still has a spin-singlet ground state with a small $|s_-\rangle$ admixture; the true violated repulsive inequalities at $U = -4$ are $d_2 > 1/4$, local moment $\langle(S_0^3)^2\rangle < 1/8$, and $m_2^2 < 1/8$ (plus Kubo-Kishi violation in `N04`). Corrected `N03` accordingly.
6. **Final verification & hygiene audit:** Verified `36/36` certificates (`22/22` positive + `14/14` negative, zero floats) under `python3 -I -B`, fail-closed exit code `2` under `python3 -I -B -O`, exact 6 files, zero tabs, zero guillemets.

## 2026-12-28: Revision 2 (maintainer review on issue #11320)

1. **Point 1 (Theorem 2(2) normalization):** Re-derived the Wick time integral; confirmed the factor-2 error ($\frac{1}{2V} \to \frac{1}{4V}$; high-temperature limit $\beta/8$). Corrected $\chi_L$, $\chi_\infty$ and the lower bound ($\frac{3}{1000} \to \frac{3}{2000}$). Found that `N09` had used the wrong normalization while `P18`/`P19` used the correct Lindhard form, so the Falk-Bruch obstruction is unaffected. Added `P23` and `N15`.
2. **Point 2 (Corollary 6.2(2)):** Confirmed that the hypothesis $-e_{\mathrm{kin}} \le 3/U$ fails at strong coupling. Withdrew the strong-coupling closure claim. Turned the maintainer's cube example into a rigorous bound (Proposition 6.3): an integer power iteration gives a rational cube spin state with $e_H \approx -4.8178$ (the exact cube ground-state value is about $-4.8201$, from a scratch run not in the certificate), hence $Ug(U) > 3$ for $U \ge 11$. Attempts to improve the factor 2 between the energy gain and $-e_{\mathrm{kin}}$ by concavity in the hopping strength gave only marginal gains, so the second-order estimate stays a non-rigorous remark (Remark 6.4). Added `P24` and `N16`; `P20` now checks conditional arithmetic only.
3. **Hygiene:** Removed `time`/`math` imports and timing output. The verifier now passes 24/24 positive and 16/16 negative checks; `python3 -O` exits 2.
