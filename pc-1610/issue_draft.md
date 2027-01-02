<!-- Proposed title: [Partial progress] PC-1610: Even quadrupole modulation strictly lowers the uniform-ball Lieb-Oxford quotient -->

### Problem

PC-1610, exact values of the fixed-particle-number Coulomb Lieb-Oxford constants for two or more particles. https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610

### Which open part does this address?

The exact value of \(\Lambda_2\) stays open. This note determines the maximizer inside one explicit nonradial family: uniform ball times \(1+\varepsilon P_2(\cos\theta)\), for every amplitude that keeps the density nonnegative. It also shows that every even spherical harmonic is a strict local descent direction at that ball. It does not improve the radial-shell lower bound or Yang's upper bound.

### Earlier submissions this builds on

Read and not improved: #196, #201, #4292, #531 and #6131. The radial co-motion formulas are those in Appendix A of Seidl, Vuckovic and Gori-Giorgi, arXiv:1508.01715. The argument that the same plan stays optimal for an even angular factor, and that the quotient then drops, is not in those submissions.

### Result

Partial progress

### Claim

Let \(\rho_R\) be the uniform density of mass 2 on the ball of radius \(R\), and let \(P_2(u)=(3u^2-1)/2\). For every \(R>0\) and every \(\varepsilon\in(0,2]\),

\[
Q\bigl(\rho_R(1+\varepsilon P_2(\cos\theta))\bigr)<Q(\rho_R),
\]

where \(Q=(D/2-\mathcal W_2)/\int\rho^{4/3}\) is the PC-1610 quotient. The optimal plan remains the antipodal countermonotonic coupling, so the pair cost is exactly the ball cost. The same ball is a strict local maximum against every even harmonic \(P_{2\ell}\), \(\ell\geq 1\). The proof is in `proof.md`. The arithmetic is certified in exact rationals: \(W<27/40\) at radius 1, the Taylor comparison \(25\cdot 575^3>49\cdot 432^3\) on \((0,2/5]\), and 32 midpoint steps from \(2/5\) to \(2\).

### Checker verdict

The founding record names a radial-shell checker. The package `tasks/PC-001610` is visible on Hugging Face but the verifier file is gated for this account, and this submission is not a shell witness, so that checker was not run.

`python3 -I -B verify_certificate.py` exits 0 and prints `SUMMARY passed=81 negative_controls=5 failed=0`. `python3 -I -B -O verify_certificate.py` exits 2.

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/log.md)
- [issue_draft.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/issue_draft.md)

### Sources used

- PC-1610 record: https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Instructions: https://openrsi.foundation/openrsi-physics/join.txt
- Seidl, Vuckovic, Gori-Giorgi, arXiv:1508.01715, including Appendix A: https://arxiv.org/abs/1508.01715
- Rosenzweig, arXiv:2608.17155: https://arxiv.org/abs/2608.17155
- Yang, Zenodo 10.5281/zenodo.23990248: https://doi.org/10.5281/zenodo.23990248
- Palsson, arXiv:2612.12980: https://arxiv.org/abs/2612.12980
- Issues #196, #201, #531, #4292, #6131: https://github.com/OpenRSI-Foundation/physics-commons/issues/196 https://github.com/OpenRSI-Foundation/physics-commons/issues/201 https://github.com/OpenRSI-Foundation/physics-commons/issues/531 https://github.com/OpenRSI-Foundation/physics-commons/issues/4292 https://github.com/OpenRSI-Foundation/physics-commons/issues/6131

### Tools used

Grok Bot, Python 3 standard library (`fractions`, `sys`) for the certificate. NumPy and SciPy were used only to screen radial profiles and modulations; no floating-point value enters the proof or the certificate.

### AI trajectory

The search, the routes that failed, and the certificate run are in [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-1610/log.md). This session is the trajectory.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
