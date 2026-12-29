# PC-90848 Research Log

**Date:** 2026-12-25
**Problem:** Physics Commons `PC-90848` (Issue `#6891`) — *Quantum chaos on the complete graph: prove or disprove that the spectrum of a single large graph with Kirchhoff vertex conditions has GOE level statistics.*
**Workflow:** RMPR `4.0.0-alpha.5` (`rmpr4-alpha`).

## Chronological Log

1. **Problem intake & literature verification:**
   - Read the complete problem specification in `/workspace/yang-mills/rmpr4/pc-90848_problem.md`.
   - Directly opened and verified primary literature sources on arXiv and Springer/journal records: Kottos & Smilansky (1999, `arXiv:chao-dyn/9812005`), Barra & Gaspard (2000, `arXiv:quant-ph/0011099`, *J. Stat. Phys.* **101**), Tanner (2001, `arXiv:nlin/0104014`), Berkolaiko, Schanz & Whitney (2003, `arXiv:nlin/0205014`), Gnutzmann & Altland (2004, `arXiv:nlin/0402029`; 2005, `arXiv:nlin/0508009`), Gnutzmann & Smilansky (2006, `arXiv:nlin/0605028`), Pluhař & Weidenmüller (2014, `arXiv:1312.2349`; 2015, `arXiv:1407.1148`), Dietz et al. (2017, `arXiv:1704.05049`), and Berkolaiko & Keating (1999, *J. Phys. A* **32**).

2. **Exact operator & determinant factorization (Theorem 1):**
   - Formulated $S = \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J$ on the $2B$-dimensional directed-bond space.
   - Proved $S^T S = S S^T = I_{2B}$, $(JS)^T = JS$, $J S J = S^T$, and $\mathcal{T} W(\theta) \mathcal{T}^{-1} = W(\theta)^{-1}$ with $\mathcal{T} = J\mathcal{K}$, $\mathcal{T}^2 = +I_{2B}$.
   - Derived the 5-line Weinstein–Aronszajn (Matrix Determinant Lemma) proof of $\det(I_{2B} - D(z) S) = v^{-V} \prod_e (1 - z_e^2) \det \tilde{\Lambda}(z)$ over $\mathbb{Q}(z_1,\dots,z_B)$, verified symbolically and over $\mathbb{Q}$ for $V = 4, 5, 6$.

3. **Exact Markov spectrum & low-$V$ discovery (Theorem 2):**
   - Decomposed $M = (1 - \frac{4}{v}) J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T$ on $\mathcal{V}_0^+ \oplus \mathcal{V}_0^- \oplus \operatorname{span}(\mathbf{1}) \oplus \mathcal{W}_\perp$.
   - Computational probe caught two exact low-$V$ structural anomalies: at $V = 4$ ($v = 3$), $D(3) = -23/81 < 0$ produces non-real complex-conjugate eigenvalues $\lambda_{\pm}^{(2)} = -\frac{2}{9} \pm i\frac{\sqrt{23}}{9}$ with $|\lambda_{\pm}^{(2)}| = 1/\sqrt{3}$; at $V = 5$ ($v = 4$), $M$ collapses to a uniform-scattering rank-5 operator with eigenvalues $1^{(1)}, (-1/4)^{(4)}, 0^{(15)}$.
   - Proved the exact polynomial identity $(1 - \frac{2}{v} - \frac{2}{v^2})^2 - D(v) = \frac{8}{v^3}$, yielding the sharp two-sided rational gap inequality $\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3}$ for all $V \ge 5$ (equality iff $V = 5$), and proving $B^2 \Delta(V)^2 / (2B - 1) \to 1$.

4. **Weyl law, torus equidistribution, form factor, and vertex flow (Theorems 3–5):**
   - Proved the uniform Weyl remainder bound $|N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a)| < 2B$ and Barra–Gaspard torus representation for $\Phi_{V,\ell}(f)$ with continuity across $[1,2]^B$.
   - Computed $K_V(1..4)$ in exact closed rational form; full directed-walk enumeration on $K_4$ and $K_5$ matched all formulas identically ($K_4(4) = 4354/6561$, $K_5(4) = 37/128$).
   - Derived the exact single-bond total weight $W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4Vv(v-1)(v^2-2v+2)} \sim \frac{1}{4V}$ (our exact rational checker caught an initial omitted factor of $v$ in the denominator during drafting and confirmed the corrected identity up to $V = 256$).
   - Proved exponential convergence $O(V^2 \tau e^{-2V\tau})$ of $K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) \to 2\tau$ for all $\tau > 0$.
   - Proved strict negative-definiteness $\Lambda'(k) \prec 0$, exact Cauchy diagonal laws $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$, exact tail $\frac{2}{\pi}\arcsin(1/t)$ with rational bracket, and exact hyperbolic coupling $\Lambda_{ij}^2 - \cot^2\theta_{ij} = 1$.

5. **Exact Conditional Reduction & Certification (Theorem 6):**
   - Proved equivalence of the full `PC-90848` Task with **(A1)** + **(A2)** and reduced the Milestone to **(M1)** given Theorems 2–4.
   - Built and ran `verify_certificate.py` in pure rational arithmetic: `16/16` positive checks, `12/12` negative controls, `0.3207s`, `ALL_CHECKS_PASSED`, `-O` guard exit code `2`.

## Revision 2 (2026-12-28)

Review by @Schuture on issue #8270 (two points). Workflow: rmpr4-alpha runtime 4.0.0-alpha.5 (manifest daafd06f...), hostile verification pass on the existing package.

1. **Point 1 (Theorem 6(2), corrected).** Re-derived from the spectrum of $M$ (Theorem 2): $\sum_n n(\operatorname{Tr}M^n - 1)/(2B^2) = D(V)$ in closed form, $D(V) \to 1/16$, carried by the $V(V-3)/2$-fold eigenvalue $1 - 4/v$ at $n$ of order $V$. Added Theorem 4(4) with proof and explicit error bounds for test functions. The old (M1) is replaced by (M1') (full form factor, speed stability, test-function extension), its off-diagonal form carries $-\hat{h}(0)/16$, and the short-time condition is derived from positivity of $K_V$. Theorem 6(2) is restated with (M1'); the old statement is withdrawn.
2. **Point 2 (Remark after Theorem 4, withdrawn and corrected).** Read the problem statement #6891 through the API. Prefactor corrected to $2/\pi^2$. Float scratch script `_revision/scratch_numvar.py` reproduces the single-bond values 1.27 (V=32), 0.71, 0.37, 0.19 (V=256) for L=10 against table excesses 1.56, 1.22, 0.86, 0.51; the "quantitative explanation" claim is withdrawn in proof.md, RESULTS.md, the issue body and issue_draft.md.
3. **Credit.** The spectrum of $M$, the gap scaling and the failure of the Gnutzmann–Altland / Pluhař–Weidenmüller conditions are stated in the problem statement; this is now credited next to Theorem 2.
4. **Verifier.** Added P17–P19 and N13–N15; removed the `time` import and the timing line. Result: 19/19 positive, 15/15 negative, `ALL_CHECKS_PASSED`; `python3 -O` exits 2; rerun byte-identical.
