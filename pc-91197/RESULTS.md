# PC-91197: Executive Summary of Results

**Problem:** Can two independent magnetic Dirac zero modes cost less than two separated single modes? ($I_2 = 2E_*$ vs. $I_2 < 2E_*$, where $E_* = 6\sqrt{3}\,\pi^2$.)
**Classification:** **Partial progress** (5 unconditional structural theorems + Exact Conditional Reduction Theorem).
**Verification:** `verify_certificate.py` passes **34/34** checks (**20/20** positive certificates + **14/14** adversarial negative controls) in pure Python `int`/`Fraction` arithmetic (0 floats, 81 ms runtime, exits with code 2 under `-O`).

## Summary of Proved Theorems

| Theorem | Status | Main Content | Certified Checks |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | Unconditional | Exact $T^2$-invariant $S^3$ Dirac reduction to 1D real-symmetric ODE & Prüfer equation; **Purely Toroidal/Poloidal No-Go Theorem** ($a_1 \equiv 0$ or $a_2 \equiv 0 \implies Z(A) = \{0\}$); explicit closed-form Hopf family $\chi_{k,j}$ ($0 \le j \le k$) with $\dim_{\mathbb{C}} Z(A_k) \ge k+1$ and $E(A_k) = ((2k+3)/3)^{3/2} E_*$. | `P08`, `P09`, `P10`, `N02`, `N03`, `N06` |
| **Theorem 2** | Unconditional | **Conformal $k=0$ Killing-Spinor Tracelessness Obstruction** ($\operatorname{Tr}_{\mathcal{K}_+}(P_{\mathcal{K}_+}(\sigma\cdot A)P_{\mathcal{K}_+}) = 0$) and **Sharp $L^\infty(S^3)$ Two-Mode Gap**: $\dim_{\mathbb{C}} Z(A) \ge 2 \implies \|A\|_{L^\infty(S^3)} > \tfrac{3}{2}$, while $\|A\|_{L^\infty(S^3)} = \tfrac{3}{2}$ forces $\dim_{\mathbb{C}} Z(A) \le 1$. | `P11`, `P12`, `N07`, `N08` |
| **Theorem 3** | Unconditional | **Exact Conformal Two-Center Interaction Law** for untruncated $R_x$-symmetric Loss–Yau pairs ($z$-separated $d$ and concentric $\mu$ with $d = (\mu - \mu^{-1})/2$): $I_{11} = \tfrac{3\pi^2}{4}$, $I_{12}(d)/I_{11} = -(1+d^2)^{-2} = -16\mu^4/(\mu^2+1)^4 < 0$, repulsive coupling $\lambda_{\mathrm{1st}}(d) > 1$, and **Exact Untruncated Overlap Asymptotic** $E(B_1 - B_2) = 2E_* + C_{\mathrm{ov}}\mu^{-3} + o(\mu^{-3})$ with certified $C_{\mathrm{ov}}/E_* \in (2.071, 3.571) > 0$. | `P13`, `P14`, `P15`, `P16`, `P17`, `N09`, `N10`, `N11`, `N14` |
| **Theorem 4** | Unconditional (+ conditional sharp $N=1$) | **Multi-Mode Linear Growth Law** $\max(\tfrac{\sqrt{2}}{2}E_*, N/(2 L_{0,3}^{\mathrm{Lieb}})) \le I_N \le N E_*$ for all $N \ge 1$; exact Dunne–Min comparison $(5/3)^3 = 125/27 > 4$; conditional on Wang–Zhang [2,3], $E_* < I_2 \le 2E_*$. | `P02`, `P03`, `P18`, `P19`, `N05`, `N12`, `N13` |
| **Theorem 5** | Exact Conditional Reduction | Reduces $I_2 = 2E_*$ to the sharp two-mode conformal Dirac–curl inequality on $S^3$ ($\inf_{\dim Z(A) \ge 2} E(A) \ge 12\sqrt{3}\,\pi^2$) and isolates why single-mode conformal-metric proofs do not automatically lift to $N=2$. | `P01`, `P04`–`P07`, `P20`, `N01`, `N04` |

## Certified Rational Enclosures

- $\pi \in (3.1415926535,\ 3.1415926536)$ (Machin alternating series, width $< 10^{-18}$).
- $E_* = 6\sqrt{3}\,\pi^2 \in (102.566,\ 102.568)$, $2E_* = 12\sqrt{3}\,\pi^2 \in (205.132,\ 205.136)$.
- Dunne–Min two-mode ratio $(5/3)^{3/2} \in (2.15165,\ 2.15166) > 2$ (exact square $125/27 > 4$).
- Untruncated overlap repulsion constant $C_{\mathrm{ov}}/E_* \in (2071/1000,\ 3571/1000) \subset (2.0,\ 3.6)$ (strictly positive; high-order quadrature $\approx 2.8215$).
- Frank–Loss one-mode bound $(2 S_3)^{3/2} = \tfrac{\sqrt{2}}{2}E_* \in (72,\ 73)$; Lieb CLR slope $1/(2 L_{0,3}^{\mathrm{Lieb}}) > 4.325$ per zero mode.

## Open Obstruction

Deciding whether $I_2 = 2E_*$ or $I_2 < 2E_*$ remains open: proving $I_2 = 2E_*$ requires either a conformal second-eigenvalue Dirac–curl inequality on $S^3$ beyond Wang–Zhang's single-mode conformal metric $\tilde g = |\psi|^2 g$, or a sharp spinorial CLR bound with constant $2 L_{0,3}^{\mathrm{spin}} \le 1/E_* \approx 0.00975$; disproving $I_2 = 2E_*$ requires an unsplit smooth/critical field $A$ on $S^3$ with $\dim_{\mathbb{C}} Z(A) \ge 2$ and $E(A) < 12\sqrt{3}\,\pi^2$ outside all $T^2$-invariant, $L^\infty \le 3/2$, and asymptotic two-center Loss–Yau families ruled out here.
