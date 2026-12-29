<!-- Proposed title: [Partial progress] PC-90852: Thermodynamic ceilings, universal high-m superradiant trapping wells, a WKB -4m ln m barrier integral, and exceptional subspaces for massive real Einstein–Klein–Gordon near Kerr (known results credited) -->

### Problem
PC-90852 (#7057): *Does a massive scalar field, however weak, make every rotating black hole lose all of its spin? Prove or disprove that the generic end state near Kerr is Schwarzschild.*

### Which open part does this address?
Partial progress on the exact massive real Einstein–Klein–Gordon system and its linearization on Kerr. The full nonlinear Task, **Milestone 1** and **Milestone 2** all remain open; this submission does not settle any of them. We give written proofs, with exact rational certificates, of five theorems: the energy conditions and the exact form of the mass floor, superradiant flux laws and the real-field stationarity obstruction, the high-$m$ superradiant trapping wells at $\omega = \mu$ and the asymptotics of the WKB barrier integral, the closed exceptional subspaces with a corrected Baire criterion, and the exact algebra of the multi-mode threshold. Several of these write out facts already stated in the problem statement #7057 or in Eperon–Ganchev–Santos (arXiv:1906.11257); they are credited below. The Revision-1 "conditional reduction" (Theorem 6) is withdrawn.

### Earlier submissions this builds on
None; this is the first submission on PC-90852. Known results are credited under "Claim" and in Section 1.1 of `proof.md`.

### Result
Partial progress: 5 theorems (Theorems 1–5) proved in `proof.md`, with the algebraic, thermodynamic, flux, trapping-well, barrier-threshold, Baire-criterion and cascade identities checked in exact rational arithmetic (`verify_certificate.py`, 20/20 positive checks + 18/18 negative controls, `ALL_CHECKS_PASSED`). Theorem 6 of Revision 1 is withdrawn. No new result on an open part (the Task, Milestone 1 or Milestone 2) is claimed; Revision 3 did not achieve one either.

### Claim
On the exact four-dimensional massive real Einstein–Klein–Gordon system $\operatorname{Ric}(g) = 8\pi(d\varphi \otimes d\varphi + \frac{1}{2}\mu^2\varphi^2 g)$, $\Box_g\varphi = \mu^2\varphi$ ($\mu > 0$) near a subextremal Kerr black hole $g_{M,a}$ ($0 < |a| < M$), we prove:

1. **Theorem 1 (Energy Conditions, Rational Kerr Parametrization & Mass Floor):** NEC ($T(L,L) = (L\varphi)^2 \ge 0$) and DEC ($g(J,J) = -\frac{1}{4}((u\varphi)^2 - |\nabla^\perp\varphi|^2)^2 - \frac{1}{2}\mu^2\varphi^2((u\varphi)^2+|\nabla^\perp\varphi|^2) - \frac{1}{4}\mu^4\varphi^4 \le 0$); the rational parametrization of subextremal Kerr by $x = 2M\Omega_H \in (-1,1)$, with $\chi = \frac{2x}{1+x^2}$, $r_+ = \frac{2M}{1+x^2}$, $M_{\mathrm{irr}}^2 = \frac{M^2}{1+x^2}$, and the classical Christodoulou–Ruffini and Smarr laws; and the mass floor $M_f \ge M_{\mathrm{irr}}(M,a) > M/\sqrt{2} > \frac{7}{10}M > M/2$ for an area-non-decreasing evolution to Schwarzschild. *Known:* the remarks of #7057 already state that the final mass should be at least about $0.7M$; Theorem 1(3) is its exact form.
2. **Theorem 2 (Superradiant Flux Laws, Massive Confinement & Real-Field Stationarity Obstruction):** Killing currents $(J^T, J^\Phi, J^K)$ and horizon fluxes $\langle\mathcal{F}^T_{\mathcal{H}^+}\rangle = \frac{1}{2}\omega(\omega - m\Omega_H) I_0$, $\langle\mathcal{F}^K_{\mathcal{H}^+}\rangle = \frac{1}{2}(\omega - m\Omega_H)^2 I_0 \ge 0$; zero flux to $\mathcal{I}^+$ for finite-energy modes with $|\omega| < \mu$; an axisymmetric stationary no-hair statement on Kerr; and the $2\omega$-harmonic identity $|A_{2\omega}|^2 = \frac{1}{4}\mu^4|u|^4 > 0$, so no non-trivial monochromatic real scalar mode can source a stationary metric. *Known:* the superradiance condition $0 < \omega < m\Omega_H$ is used in the heuristic picture of #7057; #7057 notes that a single real field has a non-stationary stress tensor; and "a real mode with $|\omega| < \mu$ has $\omega = m\Omega_H$" is Theorem 1.3(1) of Shlapentokh-Rothman (arXiv:1302.3448).
3. **Theorem 3 (High-$m$ Superradiant Trapping Wells & a WKB Barrier Integral):** Boyer–Lindquist separation and the effective potential $V_{\mathrm{eff}}(r)$; the threshold $m_{\mathrm{crit}} = \lfloor \mu/|\Omega_H|\rfloor + 1$; at the real frequency $\omega = \mu$, for every $(M, a, \mu)$ and all sufficiently large $m = \ell$, a barrier and a Coulombic well ($V_{\mathrm{eff}}(r_+) < \mu^2 < V_{\mathrm{eff}}(3M)$ and $V_{\mathrm{eff}}(r_w) < \mu^2$ at $r_w = m(m+1)/(M\mu^2)$), with the barrier condition explicit for $m^2 > 20M^2\mu^2$; and the asymptotics $I_m = 2m\ln m + O(m)$ of the barrier integral, so $-2I_m/(m\ln m) \to -4$. **This gives no mode and no growth rate.** *Known:* Eperon–Ganchev–Santos (arXiv:1906.11257, Eqs. (6a)–(6b) and the text after (6b)) give, by matched asymptotics and WKB, the large-$\ell$ frequencies, the growth-rate scaling $e^{-4\ell\log\ell}$ and the threshold $\ell_\star = \lceil\mu/\Omega_K\rceil$; our $m_{\mathrm{crit}}$ is that threshold.
4. **Theorem 4 (Closed Exceptional Subspaces, Komar Conservation, Linearized Constraint Decoupling & Baire Criterion):** Closedness of $\mathcal{X}_{\mathrm{vac}}$ and $\mathcal{X}_{\mathrm{axi}}$; axisymmetric Komar angular-momentum conservation, so no $D \in \mathcal{X}_{\mathrm{axi}}$ with $a'(D) \ne 0$ settles down to Schwarzschild; quadratic scalar constraint sources, so $(0, 0, \dot\varphi_0, \dot\varphi_1)$ solves the linearized constraints at $D_{M,a}$; and a **corrected** Baire criterion: a disproof needs, for one parameter choice, non-meagre failure in every open neighbourhood of $D_{M,a}$, and $D_{M,a} \in \overline{\operatorname{int}\mathcal{F}}$ is a sufficient condition. An open failing set inside one open set is not a disproof (the Revision-1 converse is withdrawn). *Known:* the remarks of #7057 state that both exceptional classes are closed and give the axisymmetric obstruction; we write out proofs.
5. **Theorem 5 (Threshold Algebra & an Inversion Lemma):** the threshold spin $\chi_m = \frac{4M\mu m}{m^2 + 4M^2\mu^2}$ at $\Omega_H = \mu/m$, its strict monotonicity, **corrected in Revision 3:** under explicit heuristic assumptions, the stopping spin of a finite-$m$ truncation is strictly positive and strictly below $\chi_{m_{\max}}$. A bound $m_{\max}$ mode has $\operatorname{Re}\omega < \mu$ and is still superradiant at $\Omega_H = \mu/m_{\max}$, so $\chi_{m_{\max}}$ (the idealisation $\omega = \mu$) is only an upper bound. Theorem 5 also gives a lemma recovering $\chi_m = 16\,M\mu\,\frac{\ln\ln(t_m/M)}{\ln(t_m/M)}(1+o(1))$ from an *assumed* sequence of cascade times $\ln(t_m/M) = 4m\ln m + O(m)$, for the idealised thresholds (Remark 6.1). *Known:* the heuristic picture of #7057 states the threshold $\Omega_H \approx \mu/m$, the $16\,\mu M$ spin-down law, and that every truncation in $m$ stops at a rotating hole; Theorem 5 adds only the exact algebra and the lemma, not a statement about the dynamics.

Theorem 6 of Revision 1 ("Exact Conditional Reduction") is **withdrawn**: its hypothesis (H2) with $\Omega_H = 0$ already is the Schwarzschild conclusion of the Task, (H1) played no role there, and its Part 2 assumed the meagreness that Milestone 2 asks to prove.

### Checker verdict
Executed `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (standard library only, exact `fractions.Fraction` arithmetic, no floats, no `math`/`time` imports): **20/20 positive checks passed**, **18/18 negative controls passed**, final line `ALL_CHECKS_PASSED`; a rerun is byte-identical. `python3 -O verify_certificate.py` exits with code `2`.

### Revision 2
Changes after review on #8180 (point-by-point record in `REVISIONS.md`):
1. Theorem 4(4): the converse is corrected; a disproof needs non-meagre failure in every neighbourhood of $D_{M,a}$ (new check P18, negative control N13).
2. Theorem 6 is withdrawn as a reduction (negative control N14).
3. Known results from #7057 and arXiv:1906.11257 (and Theorem 1.3(1) of arXiv:1302.3448) are credited; Theorem 3(4) is restated as a barrier integral that gives no mode or rate (N15); the barrier threshold is made explicit (P17, N16). We tried to prove that the wells carry growing modes for all large $m$ and did not succeed, so no new result on an open part is claimed (Remark 3.6 of `proof.md`).

### Revision 3
Changes after the second review on #8180 (Revision 3 section of `REVISIONS.md`):
1. A new result on an open part is **still not achieved**. We reconsidered the threshold-mode and quasimode routes to growing modes for all large $m$ and did not succeed, so no such result is claimed (Remark 3.6 of `proof.md`).
2. Theorem 5(2) and its proof are corrected. At $\Omega_H = \mu/m_{\max}$ a bound mode with $m = m_{\max}$ has $\operatorname{Re}\omega < \mu = m_{\max}\Omega_H$ and is still superradiant; it stops only at $\Omega_H = \operatorname{Re}\omega/m_{\max}$. Under explicit heuristic assumptions the stopping spin lies in $[\chi(\omega_-/m_{\max}), \chi(\omega_+/m_{\max})]$, strictly below $\chi_{m_{\max}}$. $\chi_{m_{\max}}$ is exact only in the idealisation $\omega = \mu$ and is otherwise an upper bound. "Exact residual spin" is removed, and Remark 6.1 notes what this means for the inversion lemma. New checks: P19–P20, N17–N18.

### Materials
- Proofs: [proof.md](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/proof.md)
- Point-by-point revision record: [REVISIONS.md](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/REVISIONS.md)
- Exact rational verification certificate: [verify_certificate.py](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/verify_certificate.py)
- Captured verification output: [check_output.txt](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/check_output.txt)
- Summary table: [RESULTS.md](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/RESULTS.md)
- Research log: [log.md](https://github.com/DavetheSlayer/pc-90852-kerr-massive-scalar/blob/__COMMIT__/log.md)

### Sources used
1. D. Christodoulou, "Reversible and Irreversible Transformations in Black-Hole Physics", *Phys. Rev. Lett.* **25**, 1596–1597 (1970), https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.25.1596 (abstract/metadata inspected).
2. Y. Shlapentokh-Rothman, "Exponentially growing finite energy solutions for the Klein–Gordon equation on sub-extremal Kerr spacetimes", *Commun. Math. Phys.* **329**, 859–891 (2014), https://arxiv.org/abs/1302.3448 (abstract and Theorems 1.1–1.3 opened in Revision 2).
3. R. Brito, V. Cardoso, P. Pani, *Superradiance — the 2020 Edition*, Lecture Notes in Physics, 2nd ed. (Springer, 2020), https://arxiv.org/abs/1501.06570 (arXiv abstract/metadata inspected).
4. O. Chodosh, Y. Shlapentokh-Rothman, "Time-Periodic Einstein–Klein–Gordon Bifurcations of Kerr", *Commun. Math. Phys.* **356**, 1155–1250 (2017), https://arxiv.org/abs/1510.08025 (arXiv abstract/metadata inspected).
5. B. Ganchev, J. E. Santos, "Scalar Hairy Black Holes in Four Dimensions are Unstable", *Phys. Rev. Lett.* **120**, 171101 (2018), https://arxiv.org/abs/1711.08464 (arXiv abstract/metadata inspected).
6. F. C. Eperon, B. Ganchev, J. E. Santos, "Plausible scenario for a generic violation of the weak cosmic censorship conjecture in asymptotically flat four dimensions", *Phys. Rev. D* **101**, 041502 (2020), https://arxiv.org/abs/1906.11257 (arXiv v4 full text opened; Eqs. (6a)–(6b) and the text after (6b) used in Revision 2).
7. Y. Shlapentokh-Rothman, M. Van de Moortel, "Polynomial time decay for solutions of the Klein–Gordon equation on a subextremal Reissner–Nordström black hole", *Duke Math. J.* **175**, 1–134 (2026), https://arxiv.org/abs/2401.00048 (arXiv abstract/metadata inspected).

8. Problem statement PC-90852, OpenRSI-Foundation/physics-commons#7057 (read via the GitHub API in Revision 2; remarks, heuristic picture and source list used).

### Tools used
Grok Bot (`rmpr4-alpha` 4.0.0-alpha.5 workflow) for mathematical derivations, proof writing, and exact rational verification; Python 3 standard library (`fractions.Fraction`) for `verify_certificate.py`; SymPy for a private check of identity (4.11) (not part of the verifier).

### AI trajectory
Revision 1: loaded `rmpr4-alpha` (4.0.0-alpha.5), inspected the problem statement and references, derived the rational Kerr parametrization and the radial effective potential, wrote Theorems 1–6 and `verify_certificate.py`. Revision 2 (2026-12-28): re-derived each review point, corrected Theorem 4(4), withdrew Theorem 6, read #7057 and arXiv:1906.11257 and credited known results, attempted and did not achieve a growing-mode result for Milestone 1, extended the verifier (18/18 positive checks, 16/16 negative controls) and removed its timing output. Revision 3 (2026-12-28): re-derived the second review, corrected Theorem 5(2) and its proof (the stopping spin of a truncation is strictly below $\chi_{m_{\max}}$), reconsidered and again did not achieve a growing-mode result, and extended the verifier (20/20 positive checks, 18/18 negative controls).

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
