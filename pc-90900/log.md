# Research and Hostile Self-Audit Log — PC-90900

**Workflow runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest sha256: `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)  
**Date:** 2026-12-25 (UTC-6)  
**Target:** Physics Commons PC-90900 (https://github.com/OpenRSI-Foundation/physics-commons/issues/7732) — 2D approximate quantum Hammersley–Clifford conjecture in global trace norm.

## 1. Problem Audit and Primary Literature Verification
- Read the complete problem statement and intake revisions in `/workspace/yang-mills/rmpr4/pc-90900_problem.md`.
- Verified 10 primary arXiv sources live via WebFetch:
  1. arXiv:2612.29166 (Nishikawa & Kuwahara, Dec 2026) — forward direction (Gibbs => global Markov at all temperatures in all dimensions).
  2. arXiv:1609.06636 (Kato & Brandão, CMP 370, 2019) — 1D approximate quantum Markov chains are thermal (tree telescoping via Lieb's triple-matrix inequality).
  3. arXiv:0708.1337 (Leifer & Poulin, Ann. Phys. 323, 2008) — quantum graphical models and exact Markov networks.
  4. arXiv:1206.0755 (Brown & Poulin, 2012) — exact quantum Markov networks and commuting Hamiltonians on triangle-free graphs.
  5. arXiv:1410.0664 (Fawzi & Renner, CMP 340, 2015) — approximate Markov chains and CMI recovery.
  6. arXiv:1507.00303 (Sutter, Tomamichel, Harrow, IEEE TIT 2016) — pinched/rotated Petz recovery map.
  7. arXiv:1509.07127 (Junge, Renner, Sutter, Wilde, Winter, AHP 2018) — universal rotated Petz recovery bound $-2\log F(\rho_{ABC}, \mathcal{R}_{B\to BC}^{\mathrm{rot}}(\rho_{AB})) \le \mathcal{I}_\rho(A:C|B)$.
  8. arXiv:quant-ph/0304007 (Hayden, Jozsa, Petz, Winter, CMP 246, 2004) — exact structure theorem for $\mathcal{I}_\rho(A:C|B) = 0$.
  9. arXiv:2404.07251 (Sang & Hsieh, PRL 134, 070403, 2025) — stability of mixed-state quantum phases via finite Markov length.
  10. arXiv:0706.4094 (Hastings, PRB 76, 201102(R), 2007) — quantum belief propagation.

## 2. Mathematical Constructions and Exact Rational Design
- **Non-commuting exact-Markov witness (Theorem 1):** Solved the Diophantine system $9 a_3^2 = 7 a_2^2 + 16 a_4^2$ and $D^2 = a_1^2 + a_2^2 + a_3^2 + a_4^2$ to obtain the minimal exact rational-square witness $D=77, a=(40, 36, 48, 27)$ with $\rho_B = \operatorname{diag}(9/25, 16/25)$, allowing exact rational matrix verification of BOTH $\mathcal{R}_{B\to BC}^{\mathrm{Petz}}(\rho_{AB}) = \rho_{ABC}$ AND symbolic $\Phi_\rho(ABC) = 0$ in the $\mathbb{Q}$-linearly independent prime-logarithm basis $\{\log p : p \in \{2,3,5,7,11\}\}$, with zero floating-point approximation.
- **Spectral-ratio blow-up family (Theorem 3):** Designed the 3-qubit classical family $\rho(\eta)$ with $p_\eta(1,0,1) = \eta^3$, $p_\eta(1,0,0) = p_\eta(0,0,1) = \eta$, giving exact rational chi-squared upper bound $\mathcal{I}_{\rho(\eta)} \le \chi^2(p_\eta \| q_\eta) = 2\eta^2 + O(\eta^3) \le 3\eta^2$ while $\|\Phi_{\rho(\eta)}(ABC)\| > \log(2/\eta)$, certifying $\|\Phi\|^2/\mathcal{I} \to +\infty$ in pure `Fraction` arithmetic.
- **2D Cycle Partition-Function Obstruction (Theorem 5):** Constructed the exact 4-cycle pair-correlated family $p_\alpha$ proving $Z_{\mathrm{tree}}(P_4) = 1$ identically vs. $Z_{\mathrm{cycle}}(C_4) = 1 + \alpha^4 > 1$ (e.g., $626/625$ at $\alpha = 1/5$), pinpointing why Kato–Brandão's 1D Lieb-inequality induction fails on 2D plaquettes.

## 3. Hostile Self-Audit and Corrections Made During Verification
- **Bug caught and fixed in P08 (2x2 toric code logical loops):** In the initial draft of `verify_certificate.py`, the logical Z-loops `wz1` and `wz2` were accidentally assigned dual-loop edge sets (`{h(0,0), h(0,1)}` instead of primal horizontal loop `{h(0,0), h(1,0)}`), causing `gf2_rank(full_stabs) != 8`. The verifier caught this immediately. Fixed `wz1 = {h(0,0), h(1,0)}` and `wz2 = {v(0,0), v(0,1)}`, aligned the non-contractible torus strip cut `A, B, C` accordingly, and added an explicit pairwise symplectic commutation check across all 10 generators (8 stabilizers + 2 logical Z-loops).
- **Zero-float check:** Audited every single assertion in P01–P18 and N01–N12; confirmed 100% pure `int` and `fractions.Fraction` arithmetic in all pass/fail checks (`time.perf_counter()` is used solely for post-verification wall-clock reporting).
- **`-O` guard check:** Verified `python3 -I -B -O verify_certificate.py` exits with status code `2`.
- **Honest scope check:** Explicitly classified as **Partial progress**; no claim is made of proving or disproving the full PC-90900 conjecture. The exact remaining gap is isolated in Hypothesis $(\mathrm{H}_{\mathrm{2D}})$ of Theorem 6.
