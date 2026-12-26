# PC-90891 Results Summary

**Problem:** PC-90891 ([OpenRSI-Foundation/physics-commons#7731](https://github.com/OpenRSI-Foundation/physics-commons/issues/7731)) — *Optimal low-temperature scaling of the Davies generator spectral gap for the 2D non-Abelian Kitaev quantum double model*.
**Status:** Rigorous **Partial progress** (6 unconditional theorems + 1 Exact Conditional Reduction Theorem, backed by 18/18 exact rational/integer positive certificates and 12/12 adversarial negative controls in `verify_certificate.py`).

## Summary of Proved Theorems and Exact Certificates

| Theorem | Result | Exact Certified Values / Bounds | Certificates |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | Exact local $A_s, B_p$ algebra, Burnside commuting-triple $\mathrm{GSD}(G) = |\mathrm{Irr}(\mathcal{D}(G))|$, and **sharp torus gap dichotomy** $\Delta(H_N) = 1$ (non-Abelian) vs. $\Delta(H_N) = 2$ (Abelian) | $\mathrm{GSD}$: $\mathbb{Z}_2(4), \mathbb{Z}_3(9), S_3(8), D_4(22), A_4(14)$; $(d_{\mathrm{1p}}, d_{\mathrm{1s}})$: $\mathbb{Z}_2, \mathbb{Z}_3(0,0)$; $S_3(3,10)$; $D_4(6,18)$; $A_4(8,34)$ | P01-P04, N01-N03 |
| **Theorem 2** | **Electric-magnetic non-factorization obstruction** $\mathcal{R}_N(G) = 1 \iff G$ Abelian; strict monotonicity $1 < \mathcal{R}_2 < \mathcal{R}_3 < \mathcal{R}_\infty = \mathrm{GSD}/(|Z|k)$ for non-Abelian $G$; single-edge shift-star conjugation obstruction | $\mathcal{R}_2(S_3)=3456/1393 \to 8/3$; $\mathcal{R}_\infty(D_4)=11/5$; $\mathcal{R}_\infty(A_4)=7/2$; non-commuting fractions $1/2, 3/8, 2/3$ | P05-P06, N04-N05 |
| **Theorem 3** | **Unconditional Arrhenius upper bound** $\limsup_{\beta\to\infty} e^{2\beta} \inf_{N\ge 2} \operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta}) \le C_{\mathrm{pur}}(G,2) < \infty$ (and matching $O(e^{-2\beta})$ bound for $\mathcal{L}_{N,\beta}$), forcing **$C_G \ge 2$** | $d_{\mathrm{2p,adj}}$: $\mathbb{Z}_2(4), \mathbb{Z}_3(18), S_3(35), D_4(142), A_4(148)$; $C_{\mathrm{pur}}(S_3,2;\chi_{\mathrm{sgn}}) = 140/3$, $C_{\mathrm{pur}}(S_3,2;\chi_E) = 8960/111$, $C_{\mathrm{pur}}(D_4,2;\chi_{\mathrm{1D}}) = 781/14$ | P07-P10, N06-N08 |
| **Theorem 4** | **Self-contained single-exponential local Glauber-Davies lower bound** and global comparison for all finite $G$, $N \ge 2$, $\beta \ge 0$ | $\operatorname{gap}(\mathcal{D}_{x,\beta}) \ge \frac{|G|^2 e^{-4\beta}}{9(1+e^{4\beta})} \ge \frac{|G|^2}{18} e^{-8\beta}$; $\operatorname{gap}(\mathcal{L}_{N,\beta}) \ge \frac{|G|^2 e^{-4\beta}}{9(1+e^{4\beta})} \operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta})$ | P11-P13, N09 |
| **Theorem 5** | **Exact closed-form rational upper bound on $\Lambda_1$** for $\mathcal{D}(S_3)$ vs. $\operatorname{gap}=1$ for $\mathbb{Z}_2$; exact rational quantification of arXiv:2505.08991 Corollary 45 exponent chasm | $\operatorname{gap}(\mathbf{H}_{\Lambda_1,\beta}) \le \frac{(2q+3q^2)(8+13q+15q^2)}{7+17q+30q^2+\frac{45}{2}q^3+\frac{27}{2}q^4} \sim \frac{16}{7}e^{-\beta}$ (exact asymptotic coeff. $\approx 2.25442$); Cor. 45 $E_{45}(1,6) > 3.95 \times 10^{12}$ | P14-P16, N10-N11 |
| **Theorem 6** | **Simply-connected open-patch factorization** $Z_R(\beta) = |G|^{|E|-|R_{\mathrm{int}}|-|P|}(e^\beta+|G|-1)^{|R_{\mathrm{int}}|+|P|}$ proving non-factorization and $\Delta E=1$ defects are purely topological ($\pi_1(T^2)$) | 6-edge $S_3$ patch: $\mathcal{R}_{\mathrm{open}}(S_3) = 1$, $Z_{\mathrm{open}} = 6^4(e^\beta + 5)^2$ | P17, N12 |
| **Theorem 7** | **Exact Conditional Reduction Theorem** isolating minimal spatial-mixing overlap $\varepsilon(\ell(\beta), \beta) \le 1/4$ at $\ell(\beta) = O(\beta)$ (milestone $\Omega(e^{-C_G \beta^2})$) + Arrhenius block gap (full $\Omega(e^{-C_G \beta})$) | Dyadic product $\prod_{k \ge 0}(1 - 2^{-k-2}) > 1/2$ | P18 |

## Verification Summary
- Command: `python3 -I -B verify_certificate.py`
- Verdict: `18/18` positive certificates passed, `12/12` adversarial negative controls rejected in `12537.109 ms` (pure Python 3 stdlib, exact `Fraction` / integer arithmetic, zero floats in pass/fail checks).
- Optimization guard: `python3 -I -B -O verify_certificate.py` exits with code `2`.
