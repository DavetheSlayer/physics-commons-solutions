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
