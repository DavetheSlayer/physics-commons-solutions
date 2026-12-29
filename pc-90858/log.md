# Research & Verification Log — PC-90858 (3D Noncompact Staggered Lattice $\mathrm{QED}_3$)

- **Workflow runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc90858`.
- **Date:** 2026-12-25 (CST).

## Chronological Trajectory

1. **Problem intake & RMPR initialization:**
   - Read `/workspace/yang-mills/rmpr4/pc-90858_problem.md` in full (155 lines): exact staggered Dirac operator $D_\theta$ on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$ ($L \ge 4$ even), noncompact curvature action $S_G(\theta) = \frac{1}{2}\sum_{x,\mu<\nu}\Theta_{\mu\nu}(x)^2$, orthogonal-complement Lebesgue measure on $(\ker d_1)^\perp$ plus uniform holonomy $h \in [0, 2\pi)^3$, chiral condensate $\Sigma_{N,L}(\beta,m)$, Task, Milestones 1–3, and all 26 literature references.
   - Initialized `rmpr4-alpha` (`4.0.0-alpha.5`) project at `/workspace/yang-mills/rmpr4/pc90858`.
2. **Spectral invariants & fourth-moment plaquette discovery (Theorem 1):**
   - Proved $\operatorname{Tr}(-D_\theta^2) = \frac{3}{2}V$ identically and $\|D_\theta\|_{\mathrm{op}} \le 3$ (sharp at uniform $\pi$-flux curvature).
   - Exploratory check on $L = 4$ and $L = 6$ revealed the exact fourth-moment Wilson-plaquette identity $\operatorname{Tr}((-D_\theta^2)^2) = \frac{33}{8}V - \frac{1}{2}\sum_{x,\mu<\nu}\cos\Theta_{\mu\nu}(x)$ for all even $L \ge 6$, plus the exact $L = 4$ straight 4-step Polyakov-loop correction $+\frac{1}{8}\sum_{x,\mu}\cos\Phi_\mu(x)$ (initially noticed as a discrepancy on $L = 4$ before isolating the $L = 4$ winding walks).
   - Derived universal deterministic Jensen envelopes $\frac{m}{m^2+3/2} \le \Sigma_{N,L}(\beta,m) \le \frac{1}{m}$ and exact $O(m)$ finite-volume vanishing for all real $N \ge 1$.
3. **Link-reflection positivity & 3D staggered Lieb flux-phase maximum (Theorem 2):**
   - Initial reflection test with single-cut gauge fixing failed 15/30 random trials on $L = 4$; diagnosed that BOTH cuts ($z = L/2 - 1$ and $z = L - 1$) form a disjoint forest for $L \ge 4$ and can be gauge-fixed simultaneously.
   - Discovered the exact $L \bmod 4$ cut-phase rule ($\mathrm{cut}_1 = 0$ for $4 \mid L$, $\mathrm{cut}_1 = \pi$ for $L \equiv 2 \pmod 4$) making $\tilde B = -\varepsilon_+ B = \frac{1}{2}P_{\partial\Lambda_+} \ge 0$ positive semidefinite for every even $L \ge 4$, and the exact reflection rule $\theta'_3(L-2-z) = \pi - \theta_3(z)$ yielding $C_+ = A_+$ and antiperiodic holonomy $h_3 \equiv \pi \pmod{2\pi}$.
   - Completed the 3-line exterior-power Cauchy–Schwarz proof of $\det(m+D_\theta) \le \sqrt{\det(m+D_{\theta_+})\det(m+D_{\theta_-})}$ and the iterated reflection proof of the sharp global maximum $\det(m+D_\theta) \le \det(m+D_{\pi/L})$ (with $\det(m+D_{\pi/4}) = (m^2 + 3/2)^{32}$ at $L = 4$).
4. **Hodge decomposition & Virial Schwinger–Dyson identity (Theorem 3):**
   - Established $\dim(\ker d_1)^\perp = 2(V-1)$, $\lambda_{\max}(d_1^* d_1) = 12$, and the exact rescaling $\theta^\perp = \beta^{-1/2}\phi^\perp$ yielding $\beta\langle S_G(\theta^\perp)\rangle = (V-1) + \frac{N}{2}\langle\operatorname{Tr}((m+D_\theta)^{-1}\mathcal{J}_\theta)\rangle$ and joint convexity of $f_{N,L}(\beta,m)$ in $(\beta, N)$.
5. **Strong-coupling exponential convergence to the monomer–dimer gas (Theorem 4):**
   - Proved the sharp closed-loop transverse norm bound $\|P_{(\ker d_1)^\perp} n\|_2^2 \ge 15/4$ ($L = 4$) and $\ge 4$ ($L \ge 6$ even), giving $\mathbb{E}_{\mu_{\beta,L}}[e^{i\langle n, \theta\rangle}] \le e^{-c_L/\beta}$ ($c_4 = 5/32$, $c_L = 1/6$ for $L \ge 6$), and proved $|Z_{1,L}/Z_{0,L} - P_{\mathrm{MD},L}(m)| \le (m+3)^V e^{-c_L/\beta}$.
6. **Free-field holonomy tiling & Watson-integral asymptotics (Theorem 5):**
   - Proved the exact quenched free-field holonomy-tiling identity $\Sigma_{0,L}(\infty,m) = \Sigma_{\mathrm{free}}(m)$ (zero finite-volume error for all even $L \ge 4$) and small-mass expansion $\Sigma_{\mathrm{free}}(m) = \frac{2}{3}I_{\mathrm{SC}} m - \frac{2}{\pi}m^2 + O(m^3)$.
7. **Exact standalone verification (`verify_certificate.py`):**
   - Built pure-Python-3-stdlib exact `Fraction`/`Q(i)` verifier (refuses `-O` with exit code `2`).
   - Verified 72 exact positive checks + 10/10 negative controls in `3.5624s` (`ALL_CHECKS_PASSED`, saved in `check_output.txt`).
   - Removed all temporary exploratory scripts and recorded `proof.md` in `rmpr4-alpha`.

## 2026-12-28 Revision 2 (maintainer review, physics-commons #7961)

- Independently checked the three points raised by @Schuture; all three are correct.
- Theorem 3(3): removed the factor $N$ from $N\,\partial_\beta\Sigma_{N,L}$; added the one-line derivation from the normalised expectation. Verifier: exact toy-ensemble check of $\partial_\beta\langle O\rangle = -\operatorname{Cov}(O,S_G)$ at $N = 0, 1, 2$ and negative control NC11 for the superseded form.
- Theorem 4(1): restricted the Gaussian value to zero winding flux and added the $\Phi(n) \neq 0$ case (expectation $0$). Verifier: slice fluxes, $\sum_x n_\mu = L\Phi_\mu$, exact holonomy averages for the $L = 4$ winding loop ($0$) and the plaquette ($1$), negative control NC12.
- Theorem 5(2): corrected the prefactor to $\sqrt{6}/(32\pi^3)$. Verifier: certified rational enclosures (Machin $\pi$, atanh logarithms, Stirling with signed remainder, Taylor exponential, outward rounding) of both Gamma-product closed forms, negative control NC13.
- Removed wall-clock timing and float conversions from the verifier output; regenerated `check_output.txt` (byte-identical on rerun; `python3 -O` exits 2): 101 exact positive checks + 13/13 negative controls.

## 2026-12-28 Revision 3 (second maintainer review, physics-commons #7961)

- Independently checked the single point raised by @Schuture; it is correct.
- Theorem 2(2), proof: corrected the cut-plaquette count from $2L^2$ to $4L^2$ (two cuts, $2L^2$ each): $K(\theta^*_\pm) = 2k_\pm + 4L^2$, $k_{\mathrm{cut}} \le 4L^2 - 1$, strict inequality restored; spelled out the plaquette classes. Statement of Theorem 2 unchanged.
- Verifier: new helper `plaquette_counts`, Suite 2.5 (26 exact checks on $L = 4, 6$, including the reviewer's single-link example with $k_{\mathrm{cut}} = 4L^2 - 1$) and negative control NC14 for the superseded count.
- Removed "100% rigorous" from `proof.md`, `RESULTS.md` and the issue body.
- Regenerated `check_output.txt` (byte-identical on rerun; `python3 -O` exits 2): 127 exact positive checks + 14/14 negative controls.
