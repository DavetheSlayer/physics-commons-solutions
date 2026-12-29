# PC-91252 Results Summary

**Problem:** PC-91252 (Physics Commons issue #11214) — *Do two angular spectra of internal gravity modes determine a monotone buoyancy profile?*  
**Result type:** Partial progress (four new self-contained theorems directly advancing the proposer's open gaps; full global injectivity on all of $C^\infty$ remains open).

## Proved Theorems & Exact Constants

1. **Theorem 1 (Higher-Order Exact WKB/KdV Bulk and Boundary Invariants):**
   Extends the $k \to +\infty$ expansion of $\log(2k D_a(-k^2))$ through $O(k^{-4})$ via the exact Riccati total-derivative identity $R_2 + \frac{1}{2}(R_1/\sqrt{\rho})' = 0$, yielding four new global spectral invariants for every $\rho \in \mathcal{A}$:
   - $I_{1,0}(\rho) = \frac{1}{8}\big(\frac{\rho'(1)}{\rho(1)^{3/2}} - \frac{\rho'(0)}{\rho(0)^{3/2}}\big) + \frac{1}{32}\int_0^1 \frac{(\rho')^2}{\rho^{5/2}}\,dx$ ($O(k^{-1}), A^0$),
   - $B_{2,0}(\rho) = -\sum_{x\in\{0,1\}} \frac{4\rho(x)\rho''(x) - 5\rho'(x)^2}{64\rho(x)^3}$ ($O(k^{-2}), A^0$),
   - $I_{3,1}(\rho) = -\frac{3}{16}\big(\frac{\rho'(1)}{\rho(1)^{5/2}} - \frac{\rho'(0)}{\rho(0)^{5/2}}\big) - \frac{5}{64}\int_0^1 \frac{(\rho')^2}{\rho^{7/2}}\,dx - \frac{17}{16}\int_0^1 \frac{dx}{\rho^{3/2}}$ ($O(k^{-3}), A^1$; exact coefficient $-\frac{a_1^2+a_2^2}{8} = -\frac{17}{16}$),
   - $B_{4,1}(\rho) = \sum_{x\in\{0,1\}} \frac{8\rho(x)\rho''(x) - 15\rho'(x)^2}{64\rho(x)^4}$ ($O(k^{-4}), A^1$).
   - **Corollaries 1A--1B:** Corollary 1A gives an explicit pair of distinct strictly decreasing smooth profiles, defined by a smooth change of parameter, sharing $\rho(0), \rho(1), T, J, I_{1,0}$ and separated by $B_{2,0}$ ($B_{2,0}=\pm\frac{8064}{3125}$). Corollary 1B establishes unconditional global uniqueness for all real-coefficient cubic polynomials (no algebraic-coefficient restriction).

2. **Theorem 2 (Universal Liouville Asymptotics & Linearized Kernel Constraints at Every $\rho_0 \in \mathcal{A}$):**
   At every $\rho_0 \in \mathcal{A}$, proves $u_{1,n}^2 = \frac{1}{T}(1 - \cos(2\omega_n s)) + O(\omega_n^{-1})$ and $\frac{\omega_n}{4}(u_{2,n}^2 - u_{1,n}^2) = -\frac{1}{T} W(s)\sin(2\omega_n s) + O(\omega_n^{-1})$ with strictly negative convex weight $W(s) = \int_0^s w - \frac{s}{T}\int_0^T w < 0$ on $(0, T)$; proves exact endpoint vanishing $h(0) = h(1) = 0$ for every $h \in \ker D\Phi(\rho_0) \cap C^2[0,1]$ from the $k^{-2}, k^{-4}$ resolvent boundary expansion ($\det = w(T) - w(0) > 0$); and establishes coupled Appell--Lenard invariance $\mathcal{L}_{V_\ell} F \in \{u_{\ell,n}^2\}^\perp$.

3. **Theorem 3 (Exact Legendre Spectrum, Universal Spectral Gap, and Quantitative Linear $L^2$-Stability of $\mathcal{T}_b$):**
   - Exact eigenbasis of $\mathcal{S}_{b_{\mathrm{lin}}} = I - w_0^{-1/2} K_{b_{\mathrm{lin}}} w_0^{-1/2}$: $C_k(x) = P'_{2k-1}(1-2x)$ with exact eigenvalues $\lambda_k = 1 - \frac{1}{k(2k-1)}$ ($k \ge 1$), simple kernel $\lambda_1 = 0$, and sharp spectral gap $\lambda_2 = \frac{5}{6}$.
   - Universal spectral gap $\langle C, \mathcal{T}_b C \rangle \ge \frac{5}{6}\eta \int_0^{1/2} x(1-x)(C - \bar C)^2\,dx$ for all $b$ with $-\bar\eta \le b' \le -\eta < 0$.
   - Explicit linear $L^2$-stability for $C(0) = 0$: $\|C\|_{L^2(0, 1/2)} \le \frac{1}{\eta}\big(|E'(0)| + (4 + 9R + 5R^2)\|E'\|_{L^2(0, 1/2)}\big)$ ($R = \bar\eta/\eta$), plus elementary cubic sup-norm stability $\|\mathcal{T}_b C\|_\infty \ge \frac{\eta}{8\|C'\|_\infty^2}\|C\|_\infty^3$.

4. **Theorem 4 (Fixed-Pair Nonlinear Uniqueness & Quantitative Stability Near Any Uniform State):**
   Uses the exact imaginary-$k$ ($k = i n \pi$) Fourier identity $\hat e_n = (-1)^n \cdot 16(n\pi)^3 I_n^{(2)}(b_o, h_o)$ and Theorem 3 to prove true nonlinear uniqueness for **one fixed pair** $(\rho, \sigma)$ near any uniform state $c > 0$ inside any Sobolev-ratio cone $\|h\|_{C^2} \le \Lambda(\|h_e\|_{L^2} + \|H_o\|_{L^2})$ (automatically covering all real-coefficient polynomials of any fixed degree $d \ge 1$), eliminating both the analytic-family/path assumption and the algebraic-coefficient restriction, with explicit rational contraction factor $\Lambda \Theta < 1$ ($\Theta = O((\varepsilon M)^{1/9})$).

## Verification Summary

- Verifier: `verify_certificate.py` (100% pure-Python stdlib `fractions.Fraction`/`int`, zero floats in verification logic).
- `python3 -I -B verify_certificate.py`: **165/165 main exact checks passed**, **13/13 adversarial negative controls rejected as required**, exit code `0`.
- `python3 -I -B -O verify_certificate.py`: fails closed with exit code `2`.

Revision 2 (2026-12-28) corrects the sign in Theorem 2, equation (11), and replaces the separation example in Corollary 1A. See [REVISIONS.md](REVISIONS.md).
