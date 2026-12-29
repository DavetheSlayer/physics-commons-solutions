# Research Log — PC-90855 (2D Resistive MHD Fast Energy Loss)

## 2026-12-25 (America/Chicago)

1. **RMPR4-alpha Initialization**
   - Loaded `rmpr4-alpha` skill and verified runtime identity: `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
   - Initialized project in `/workspace/yang-mills/rmpr4/pc90855` via `activate.py --project /workspace/yang-mills/rmpr4/pc90855 init`.
   - Read complete problem statement `/workspace/yang-mills/rmpr4/pc-90855_problem.md`.

2. **Literature & Reference Inspection**
   - Directly inspected bibliographic records / abstracts for all cited sources:
     - Sermange & Temam (1983), *Commun. Pure Appl. Math.* **36**, 635–664 (OpenAlex DOI `10.1002/cpa.3160360506`).
     - Sulem, Frisch, Pouquet, Meneguzzi (1985), *J. Plasma Phys.* **33**, 191–198 (Crossref DOI `10.1017/S0022377800002439`).
     - Loureiro & Uzdensky (2016), `arXiv:1507.07756` (arXiv abstract).
     - Hosking & Schekochihin (2021), `arXiv:2012.01393` (arXiv abstract).
     - García Morillo & Alexakis (2025), `arXiv:2406.08951` (arXiv abstract).
     - Ciampa & Lucà (2025), `arXiv:2510.06801` (arXiv abstract).
     - Masmoudi & Zhao (2026), `arXiv:2612.10426` (arXiv abstract).

3. **Mathematical Derivations & Sign Audits**
   - Derived exact Elsässer energy and cross-helicity laws and proved elementary periodic 2D Ladyzhenskaya inequality with $C_L = 7/9$ (using $\pi > 3$, $\sqrt{2} < 3/2$).
   - Proved Dual Unconditional Magnetic-Energy Floor; computed exact Orszag--Tang ceiling $7/12 \approx 0.5833$ (matching the problem statement's finite-$\eta$ numerical table $0.624 \to 0.593$ approaching $7/12$ from above) and constructed $N=5$ peaked-$a_0$ witness ($31329/112 > 12100/49 > 25\pi^2$) strictly beating Remark 3's Poincaré floor.
   - Derived proportional single-shell cellular Taylor--MHD exact solutions $u = \alpha b$ ($\alpha \in \mathbb{R}$, $-\Delta a_0 = \Lambda a_0$); audited and verified the exact $+\frac{\Lambda}{2}a_0^2$ sign in the pressure potential via symbolic Fourier convolution.
   - Derived exact $H^1$ identity $\frac{d}{dt}H + \eta K = -\int Q(z^-, z^+) j\,dx$, global $H^1$ inequality with $C_1 = 1/3$, elementary lattice-sum bound $S_4 \le 359/48 < 8 \implies \|f\|_{L^\infty} \le \frac{1}{2}\|\Delta f\|_{L^2}$, and uniform-in-$\eta$ $\dot{H}^3$ bound with $C_3 = 15$ (proving Milestone 3 unconditionally on $[0, T_3)$).
   - Derived the Simultaneous Four-Field Strain-Rate Logarithmic Blow-Up Barrier ($S^u, S^b, S^+, S^-$) with exact threshold coefficient $1 - \varepsilon$ in front of $\ln(1/\eta)$.
   - Derived exact cosine-subspace single-triad conservation laws and explicit rational stretching witness ($\dot{H} = 450/7 > 0$).

4. **Pure-Rational Verification**
   - Authored `verify_certificate.py` with 16 positive checks, 12 negative controls, zero floats, and `-O` guard.
   - Fixed escape sequence in Neg 08 string literal so stderr is completely empty on normal run.
   - Captured `check_output.txt`: `16/16` positive checks passed, `12/12` negative controls passed (`0.0014s`), `ALL_CHECKS_PASSED`; `python3 -O -I -B verify_certificate.py` exited with code `2`.

## 2026-12-28 Revision 2 (maintainer review on issue #8138)
- Point 1: verified the counterexample (cellular datum $a_0 = \cos x_1\cos x_2$, $u_0 = 2b_0$: $\sigma_\eta = 2e^{-2\eta t}$, strain integral $\sim 2\eta^{-\varepsilon}$, heat loss $O(\eta^{1-\varepsilon})$). Theorem 6 withdrawn, "exact conditional reduction" and "necessary and sufficient" wording removed. New checks P17, Neg 14.
- Point 2: added `proof.md` Section 0.1 crediting Remarks 1--3 of #7071; Theorem 3(3) no longer claims Milestone 3; "unconditional" labels removed from summaries.
- Point 3: corrected the dissipation coefficient in Theorem 3(3) from $2\eta$ to $\eta$ (statement and proof). New checks P18, Neg 13.
- Verifier: removed wall-clock timing (and `import time`); 18 positive checks, 14/14 negative controls. Earlier entries above are kept as history.

## 2026-12-28 Revision 3 (second maintainer review on issue #8138, Schuture, 2026-12-29 UTC)
- Point 1 (credit): opened #7071 via the GitHub API. Remark 3 with $f(s) = |s|^p$ gives exactly the constant of Theorem 1(2); its $f(s) = s^2$ case with Poincaré gives the $\|a_0\|^2$ floor of Theorem 1(3) at every finite $\eta$; the "Best known result" contains $E(t) \le E(0)e^{-2\eta t}$, i.e. the lower bound of Theorem 1(1). Opened Cao--Wu, arXiv:0901.2908 (v1): Eqs. (16)--(17) are the vorticity and current equations (with anisotropic dissipation), and their source term equals ours with the opposite sign convention on the left. Credited all three in `proof.md` (Section 0.1, Theorems 1 and 3), `README.md`, `RESULTS.md` and the issue text; removed "explicit finite-$\eta$ form of the ceilings" from the list of new items and the remaining "unconditional"/"exact" labels on Theorem 1.
- Verifier: new P19 (Remark 3 constants against Theorem 1(1)--(3)), P20 (Cao--Wu Eq. (17) source term against ours on all basis pairs), Neg 15--17. Now 20 positive checks, 17/17 negative controls; `python3 -O` exits 2.
