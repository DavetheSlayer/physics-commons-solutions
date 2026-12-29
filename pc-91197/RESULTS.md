# PC-91197: Executive Summary of Results (Revision 2, 2026-12-28)

**Problem:** Can two independent magnetic Dirac zero modes cost less than two separated single modes? ($I_2 = 2E_*$ vs. $I_2 < 2E_*$, where $E_* = 6\sqrt{3}\,\pi^2$.)
**Classification:** **Partial progress.** The question $I_2 = 2E_*$ is not decided. Point-by-point changes for the maintainer's review are in `REVISIONS.md`.
**Verification:** `verify_certificate.py` passes **42/42** checks (**24/24** positive certificates + **18/18** adversarial negative controls) in pure Python `int`/`Fraction` arithmetic (no floats; exits with code 2 under `-O`).

## What Changed in Revision 2

- **Credit:** the Hopf multi-mode family $(3+2l)\vec N/(1+r^2)$ with $l+1$ zero modes is due to Adam–Muratori–Nash (hep-th/0001164, Eqs. (52)–(57)); see also Erdős–Solovej (math-ph/0001036, Theorem 39 and Remark 40). The gap $E_* < I_2 \le 2E_*$ and the two-mode pair construction are due to the problem note (Sections 2, 6–14 and 18). The equality case of Theorem 2(2) is in substance Section 5 of the problem note, and $I_{11} = 3\pi^2/4$ is its Section 8 pairing.
- **Withdrawn:** $I_N \le N E_*$ for $N \ge 3$ and $I_N = \Theta(N)$.
- **Relabelled:** the two-center non-binding statement (Theorem 3) is first-order evidence only; the statement about swap-symmetric $T^2$-invariant deformations of Dunne–Min is numerical evidence only; Theorem 5 is a reformulation, not a reduction.
- **Corrected:** the dominated-convergence majorant in Theorem 3(2); the verifier no longer imports `time` or prints a runtime.

## Summary of Results

| Result | Status | Main Content | Certified Checks |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | (1)–(2) proved here; (3) known [AMN; ES] | $T^2$-invariant $S^3$ Dirac reduction to a 1D real-symmetric ODE and Prüfer equation; **purely toroidal/poloidal no-go** ($a_1 \equiv 0$ or $a_2 \equiv 0 \implies Z(A) = \{0\}$); the known Hopf family (Adam–Muratori–Nash) written in toroidal coordinates, $\dim_{\mathbb{C}} Z(A_k) \ge k+1$, $E(A_k) = ((2k+3)/3)^{3/2} E_*$. | `P08`, `P09`, `P10`, `P21`, `N02`, `N03`, `N06` |
| **Theorem 2** | Proved; equality case in substance from problem note Sec. 5 | $k=0$ Killing-spinor tracelessness $\operatorname{Tr}_{\mathcal{K}_+}(P_{\mathcal{K}_+}(\sigma\cdot A)P_{\mathcal{K}_+}) = 0$; $\dim_{\mathbb{C}} Z(A) \ge 2 \implies \|A\|_{L^\infty(S^3)} > \tfrac{3}{2}$. | `P11`, `P12`, `N07`, `N08` |
| **Theorem 3** | Exact integrals; **first-order evidence only** for non-binding | For $R_x$-symmetric Loss–Yau pairs: $I_{11} = \tfrac{3\pi^2}{4}$ (problem note Sec. 8), $I_{12}(d)/I_{11} = -(1+d^2)^{-2} = -16\mu^4/(\mu^2+1)^4$, first-order coupling value $\lambda_{\mathrm{1st}}(d) > 1$; magnetic cost of the untuned field $E(B_1 - B_2) = 2E_* + C_{\mathrm{ov}}\mu^{-3} + o(\mu^{-3})$ with $C_{\mathrm{ov}}/E_* \in (2.071, 3.571)$. No exact two-mode field is constructed and higher-order coupling corrections are not bounded. | `P13`–`P17`, `P23`, `N09`, `N10`, `N11`, `N14`, `N16`, `N17` |
| **Theorem 4** | Lower bounds proved; upper bound linear only for $N \le 2$ | $\max(\tfrac{\sqrt{2}}{2}E_*, N/(2 L_{0,3}^{\mathrm{Lieb}})) \le I_N \le ((2N+1)/3)^{3/2} E_*$; $I_N \le N E_*$ for $N \le 2$ (Loss–Yau; problem note Secs. 2, 6–14). $I_N = \Theta(N)$ is **withdrawn**. Conditional on Wang–Zhang, $E_* < I_2 \le 2E_*$ (problem note Secs. 2, 18). | `P02`, `P03`, `P18`, `P19`, `P22`, `N05`, `N12`, `N13`, `N15`, `N18` |
| **Theorem 5** | Reformulation (not a reduction) | $I_2 = 2E_*$ iff no admissible two-mode field on $S^3$ costs less than $12\sqrt{3}\,\pi^2$ (the test of problem note Sec. 19), with $(2E_*)^{2/3} = 3(4\pi^2)^{2/3}$. | `P01`, `P04`–`P07`, `P20`, `P24`, `N01`, `N04` |

## Certified Rational Enclosures

- $\pi \in (3.1415926535,\ 3.1415926536)$ (Machin alternating series, width $< 10^{-18}$).
- $E_* = 6\sqrt{3}\,\pi^2 \in (102.566,\ 102.568)$, $2E_* = 12\sqrt{3}\,\pi^2 \in (205.132,\ 205.136)$.
- Dunne–Min two-mode ratio $(5/3)^{3/2} \in (2.15165,\ 2.15166) > 2$ (exact square $125/27 > 4$).
- Overlap constant of the untuned field $A_\mu$: $C_{\mathrm{ov}}/E_* \in (2071/1000,\ 3571/1000)$ (strictly positive; high-order quadrature $\approx 2.8215$). This is not a two-mode cost.
- Frank–Loss one-mode bound $(2 S_3)^{3/2} = \tfrac{\sqrt{2}}{2}E_* \in (72,\ 73)$; Lieb CLR slope $1/(2 L_{0,3}^{\mathrm{Lieb}}) > 4.325$ per zero mode (lower bound only).
- Hopf-family upper bound exceeds $N E_*$ for every $N \ge 2$: $(2N+1)^3 - 27N^2 = N^2(8N-15) + 6N + 1 > 0$.

## Open Obstruction

Whether $I_2 = 2E_*$ or $I_2 < 2E_*$ remains open. Proving $I_2 = 2E_*$ would need, for example, a conformal second-eigenvalue Dirac–curl inequality on $S^3$ beyond Wang–Zhang's single-mode argument, or a spinorial CLR bound with constant $2 L_{0,3}^{\mathrm{spin}} \le 1/E_* \approx 0.00975$. Disproving it needs one admissible field with two certified zero modes and $E(A) < 12\sqrt{3}\,\pi^2$. Our proved exclusions cover only purely toroidal/poloidal $T^2$-invariant fields and fields with $\|A\|_{L^\infty(S^3)} \le 3/2$; general $T^2$-invariant fields and two-center fields are **not** excluded (for them we have only numerical and first-order evidence). For $N \ge 3$ even the order of growth of $I_N$ between $N$ and $N^{3/2}$ is open here.
