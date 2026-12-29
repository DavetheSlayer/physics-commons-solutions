# PC-91255 RMPR 4.0.0-alpha.5 Research & Verification Log

- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc91255_work/`.
- **Deliverable package:** `/workspace/yang-mills/rmpr4/pc91255/` (6 files, zero `__pycache__`, zero tabs, zero guillemets).

## Research Trajectory

1. **Problem intake & literature check:** Read PC-91255 (Issue #11229, Miura's Conjecture 6.1, arXiv:2610.32320v2) and inspected the proposers' supporting analysis (Theorems A & B: necessity of three contact struts and clamped vertical second variation).
2. **First-variation & virial structure:** Derived the exact curvature-derivative jump $[k'] = 1 - h/R^2 = F_0/2 > 0$ at both joins $s_1, s_2$, global first variation $\delta\mathcal{J}(\Gamma)[X] = -F_0(X_x(s_1) - X_x(s_2))$, and exact virial identity $B(\Gamma) = \lambda L$.
3. **Unclamped vertical spectrum exploration & analytic reductions:**
   - Removed the proposers' clamping $z = z' = 0$ at $P_0$. Discovered the 3-line exact analytic reduction $f = \tilde{f} + \alpha Y$ in the even unclamped sector.
   - Derived the exact closed-form Schur complement $K_{\mathrm{slope}} = (u_T' + u_H') + 2\mu(p_T' + p_H') - \mu^2(\int_0^{c_T} p_T + \int_0^{c_H} p_H)$ (with exact multiplier $\mu = k_0/x_R$) for the odd unclamped sector, certifying $K_{\mathrm{slope}} > 1.79 > 0$.
   - Constructed an explicit 3-cosine admissible odd witness $f_*$ proving index $= 1$ when the $P_0$ height tie is dropped.
4. **Full in-plane spectrum & clasp geometric stiffness:**
   - Parameterized unit-speed planar variations by tangent angle $\theta + \varepsilon\eta$, deriving $Q_{\mathrm{plane}}(\eta) = \int_0^L ((\eta')^2 + \frac{\lambda - k^2}{2}\eta^2)\,ds$ with exact closed-form zero-energy solution $A_{\mathrm{plane}} k \equiv 0$.
   - Proved even in-plane stability purely analytically via boundary stiffness $F_0/(2k_0) > 0$ and the index-1 null-vector lemma on $\mathbf{1}$.
   - Certified strict positive definiteness of the entire odd in-plane sector (even unconstrained) via Picard-verified ODE enclosures of $g_T, g_H$.
   - Derived the exact clasp geometric stiffness $+\frac{1}{4} F_0 k_0 (\Delta y)^2$ for sliding $P_0$ along $y$, and verified its exact cancellation with $Q_{\mathrm{plane}}(k + k_0) = -F_0 k_0$.
5. **Topological obstruction & compressive force mechanism:**
   - Proved that any $C^1$-close $4_1$ knot must have opposite crossing signs at $P_L, P_R$ (same-sign reduces via Reidemeister II to the plat closure of a 2-strand braid $\sigma_1^{2n}$, always the unknot).
   - Proved the exact clasp-force pairing $\langle w, u_{\mathrm{rel}} \rangle_Q = 4 k_0 w_T'(\ell_T) > 0$ explaining why the alternating $4_1$ clasp generates strictly compressive forces at $P_L, P_R$.
   - Combined $f_{H,\mathrm{even}}(\tau) = \sin(4\tau/3)$ with $4 u_{\mathrm{rel}}$ to prove the exact no-uniform-neighborhood theorem ($\rho_j \to 0$).
6. **Exact verification:** Built standalone pure-Python 112-bit dyadic rational-interval verifier `verify_certificate.py` (zero floats, zero third-party imports). Verified `39/39` exact checks and `8/8` adversarial negative controls (`exit 0` under `python3 -I -B`, fail-closed `exit 2` under `python3 -I -B -O`).

## 2026-12-28 — Revision 2

Addressed the maintainer review in issue #12172.

1. **Theorem 3(2), fixed.** Confirmed the counterexample $\eta_*=1+k/(2k_0)$ to the previous sliding form outside its rotation gauge. Derived the full second-order contact expansion (Lemma 3.1) and added the terms $+\frac{F_0}{2}(\eta(s_1)+\eta(s_2))\Delta y-\frac{F_0}{4k_0}(\eta(s_1)-\eta(s_2))^2$. Reproved the theorem on all of $\mathcal V_{\mathrm{slide}}$: even sector by reduction to $\mathcal V_0$, odd sector by a constrained Schur complement with $K_{\mathrm{odd}}\in[1.02655062,1.02659029]$. Also corrected the odd in-plane continuity notation at Join 1.
2. **Theorem 4(2), weakened.** Retained the pairing identity and relabelled the compressive-force conclusion as a heuristic interpretation.
3. **Attribution, fixed.** Credited the earlier accepted submission #12070 and added Section 8 of proof.md listing overlaps and complementary additions. Updated the statements about the open nonlinear problem.
4. Replaced the verifier's use of `math.isqrt` by an integer Newton implementation. The verifier now passes 53/53 exact checks and 15/15 negative controls. Historical entries above describe the original submission.

## 2026-12-29 — Revision 3

Addressed the maintainer's second review in issue #12172, building on Revision 2.

1. **Theorem 5 crossing gap, fixed.** Re-derived $\Delta_{\mathrm{even}}=\int_{c_H}^{\ell_H}\sin(4\tau/3)\,ds>0$ from $z_T=0$ and $z_H(\ell_H)=0$. Corrected the sign in the verifier and the enclosures: $\Delta_{\mathrm{even}}\in[2.893411,2.894458]$, $\Delta_R\in[6.827111,6.828694]$ and $\Delta_L\in[-1.040828,-1.039244]$. The $c=1$ negative control now tests $\Delta_L$. Added an alternative reconstruction of the heart height.
2. **Attribution, fixed.** Read Miura, arXiv:2610.32320v2, Sections 3, 4 and 6 and Appendix B.1, and the pinned proof of #12070. Credited Theorem 4(1) to Miura, Proposition 3.3 (proof, Step 3); Theorem 5's conclusion $\rho_j\to0$ to Miura, Lemma 4.1 and Proposition 4.2; and Theorem 3(1) to #12070, Section 5 and Proposition 7.2. Wrote out the derivations from these sources and removed these results from the lists of additions.
3. Corrected nine cross-references from proof.md to verifier checks.
4. The verifier now passes 56/56 exact checks and 20/20 negative controls. Historical entries above describe earlier versions; in particular, the original conclusions about attribution are superseded by Revisions 2 and 3.
