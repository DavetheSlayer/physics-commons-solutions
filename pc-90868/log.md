# Research and Verification Log — `PC-90868`

## 1. Environment & RMPR Runtime Startup
- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90868/`
- **RMPR Runtime:** `rmpr4-alpha` executing immutable version `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), initialized via `scripts/activate.py --project /workspace/yang-mills/rmpr4/pc90868 init`.
- **Source policy:** `literature_enabled`; TheoremSearch standing policy active; learned bank unavailable (`LEARNED_BANK_LAYOUT_UNAVAILABLE`); no writes outside `/workspace/yang-mills/rmpr4/pc90868/`.

## 2. Literature Intake (All Opened & Verified)
Opened and inspected primary arXiv texts directly:
- Ma & Zhang, arXiv:2111.04489 (Sharp decay for Teukolsky equation in Kerr spacetimes)
- Gajic & Kehrberger, arXiv:2202.04093 (Asymptotic charges, failure of peeling, and late-time tails)
- Frauendiener, Goodenbour & Stevens, arXiv:2301.05268 (Newman--Penrose constants in non-stationary spacetimes)
- Bäckdahl, arXiv:0905.3292 (Relating the Newman--Penrose constants to Geroch--Hansen multipole moments)
- Wu & Shang, arXiv:gr-qc/0612109 (Newman--Penrose constants of stationary algebraically special spacetimes)
- Grant & Nichols, arXiv:2109.03832 (Persistent gravitational wave observables and subleading Weyl invariants)
- Dain & Valiente-Kroon, arXiv:gr-qc/0105109 (Conserved NP constants in Brill--Lindquist black hole collisions)
- Ling, Shah & Wong, arXiv:2503.19967 (Dynamical nonlinear tails in Schwarzschild black hole ringdown)
- Kehagias & Riotto, arXiv:2504.06224 (Nonlinear tails of gravitational waves in Schwarzschild ringdown)
- Millet, arXiv:2302.06946 (Optimal decay for Teukolsky equation on full subextremal Kerr)

## 3. Exact Mathematical Derivations & Self-Corrections Caught by Rational Verification
1. **Newman--Penrose $\partial_u \Psi_0^1$ total-divergence reduction:** Derived directly from the $1/r$ asymptotic expansion of the vacuum NP Bianchi identities (B1), (B2), and (B5) in NP normalization $\eth_{\mathrm{NP}} = \frac{1}{\sqrt{2}}\eth$ ($[\eth'_{\mathrm{NP}}, \eth_{\mathrm{NP}}] = s$), verifying exact integer coefficients $\Psi_1^1 = -\eth'_{\mathrm{NP}}\Psi_0^0$, $\Psi_2^1 = -\eth'_{\mathrm{NP}}\Psi_1^0$, and $\partial_u \Psi_0^1 = -\eth'_{\mathrm{NP}}(\eth_{\mathrm{NP}}\Psi_0^0 + 4\sigma^0\Psi_1^0)$.
2. **3D Bäckdahl--Geroch--Hansen tensor coefficient caught by verifier (P04):** Initial draft used $2\,\mathrm{STF}(C_a C_b) - M Q_{ab}$ by conflating the axisymmetric formula $2 C_z^2 - M Q_{zz}$ with the full 3D tensor. Exact rational translation check P04 immediately failed and identified the exact 3D STF coefficient $\alpha = 3$: $I_{ab} = 3\,\mathrm{STF}(C_a C_b) - M Q_{ab}$, which reduces in axisymmetry ($C_x = C_y = 0$) to $3(\frac{2}{3} C_z^2) - M Q_{zz} = 2 C_z^2 - M Q_{zz}$ and is strictly translation-invariant over $\mathbb{Q}[i]$ across all 6 components.
3. **Nonlinear logarithmic obstruction for $\ell \ge 3$ at $p = 3$ (Theorem 3):** Checking dimensional homogeneity of the nonlinear Bondi--Sachs Bianchi cascade for $\sigma^0 = c_p u^{-p}$ established that all nonlinear terms are strictly subleading for $p > 2$ and that $\partial_u \Psi_0^1$ develops a critical $u^{-1}$ ($\ln u$) divergence at $p = 3$ with exact rational eigenvalue $\Lambda_\ell^{\mathrm{NP}} = -\frac{1}{16}\frac{(\ell+3)!}{(\ell-3)!}$ ($0$ at $\ell = 2$; $-45, -315, -1260$ at $\ell = 3, 4, 5$).
4. **Wave-zone $F_k^{(\ell)}$ hierarchy and $O(r^{-5})$-sourced counterexample (Theorem 4):** Proved $F_1^{(\ell)} = -\frac{1}{\ell+1}\partial_t F_0^{(\ell)}$ commutes with $\mathcal{L}_\ell$ and kills $[r^{-(\ell+1)}] F_k^{(\ell)}$ identically for all $k \ge 1$. Constructed the exact smooth counterexample $W(u, r) = F_0^{(2)}(u, r) + \frac{5}{4}(r+u)^{-3}$ proving that an $O(r^{-5})$ wave-zone source can cancel $[r^{-3}]W = 0$ while maintaining $\lim_{r\to\infty} W = u^{-3}$ (news $\sim -3 u^{-4}$).
5. **Exact Gaunt integrals caught by verifier (P15):** Exact rational polynomial integration of $(1 - x^2)^2 P_\ell(x)$ over $[-1, 1]$ corrected initial hand estimate $-32/21, 32/35$ to the exact values $-32/105$ ($\ell = 2$) and $+16/315$ ($\ell = 4$), with exact vanishing at $\ell = 3$.

## 4. Final Verifier Execution
- `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0`, `15/15` positive checks, `12/12` negative controls, `ALL_CHECKS_PASSED`, runtime `33.14 ms`.
- `python3 -O -I -B verify_certificate.py`: exit code `2` (verified).

## 5. Revision 2 (2026-12-28, America/Chicago)
Maintainer review (@Schuture, issue #8018) raised three points; each was checked independently. Startup: `rmpr4-alpha` 4.0.0-alpha.5, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627` (via `scripts/activate.py --runtime-info`); hostile verification pass, no new project initialised.
1. **Theorem 4(3) counterexample confirmed.** With all $c_k = 0$ and $R_K = W$: $[r^{-3}]W = -5/4 + 5/4 = 0$ for every $u$, so the old hypothesis holds and $c_0 = 0$, but $\lim_{r\to\infty} W = u^{-3}$. Fixed by adding remainder bounds (ii) $R_K|_{\mathscr{I}^+} = O(u^{-4})$ and (iii) $\partial_u R_K|_{\mathscr{I}^+} = O(u^{-5})$ to Theorem 4(3), to (H3), and to the proof of Theorem 5(3). Verifier: P16, N13, N14 added.
2. **Conditional statements.** Theorem 1(b) and Theorem 2(1),(3) assume peeling; Theorem 3 assumes the term-by-term differentiable expansion and, for $\ell \ge 3$, bounded $\Psi_0^1$. "Unconditional" and "reducing the entire threshold to the quadrupole sector" were withdrawn in proof.md, RESULTS.md and the issue body; (H2) is listed as an open gap.
3. **Credit.** Opened #7223 (read through the GitHub API) and arXiv:2612.11693 (Eq. (3): $\mathcal{F}_0$, $\mathcal{F}_1$ for $\ell = 2$). Credit and a list of additions are in proof.md, Section 8.
4. **Verifier hygiene.** Removed the `time` import and the runtime line so that `check_output.txt` is reproducible byte for byte. Earlier runtime figures in Sections 1--4 are historical.

## 6. Revision 3 (2026-12-28, America/Chicago)
Second maintainer review (@Schuture, issue #8018, 2026-12-29T04:11Z = 2026-12-28 10:11 PM CST), two points; only this review is answered and the Revision 2 text is kept. Startup: `rmpr4-alpha` 4.0.0-alpha.5, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627` (via `scripts/activate.py --runtime-info`); hostile verification pass, no new project initialised.
1. **Corollary 5(3) is not a reduction.** Re-derived: under peeling, Kerr settling and (H2), Theorem 3(2) gives bounded $\Psi_0^1$ iff $c_{3;\ell,m} = 0$ for all $\ell \ge 3$ ($\Lambda_\ell^{\mathrm{NP}} < 0$ for $\ell \ge 3$, $\Lambda_2^{\mathrm{NP}} = 0$, integrable remainder); (H3) with $G_m = 0$ gives $c_{3;2,m} = 0$ through Theorem 4(3)(b). Withdrawn as a reduction, kept as Remark 5.3 (a reformulation); Theorem 3(2) now states the equivalence; title proposal drops the reduction. Verifier: P17, N16.
2. **Theorem 5(2).** The $\ell = 4$ rate is corrected to news of order $u^{-6}$ for a tail one power slower than the linear $\ell = 4$ tail $u^{-6}$ (Theorem 4(1)); the "only quadratic channel" claim is withdrawn. Verifier: P18, N15.
3. Verifier: 18/18 positive checks, 16/16 negative controls, exit 0, rerun byte-identical, `python3 -O` exits 2.
