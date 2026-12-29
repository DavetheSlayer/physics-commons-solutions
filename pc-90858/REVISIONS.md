# PC-90858 revisions

## Revision 2 (2026-12-28), answering the review by @Schuture on OpenRSI-Foundation/physics-commons #7961

All three points were checked independently and are correct. Nothing else in the theorems changed.

1. **Theorem 3(3), covariance identity (fixed).** With $O = V^{-1}\operatorname{Tr}(m+D_\theta)^{-1}$, which does not depend on $\beta$, differentiating the normalised expectation gives $\partial_\beta\Sigma_{N,L} = -\operatorname{Cov}(O, S_G)$ for every $N \ge 0$. The submitted display $N\,\partial_\beta\Sigma_{N,L} = -\operatorname{Cov}(O, S_G)$ came from the mixed partial $\partial_\beta\partial_m f_{N,L}$, where the factor $N$ appears on both sides; it was kept only on the left, so it is correct only at $N = 1$. The proof of (3) now contains the derivation. The verifier checks the identity exactly on a finite toy ensemble at $N = 0, 1, 2$ (Suite 3.5) and NC11 shows the superseded form fails at $N = 0$ and $N = 2$.

2. **Theorem 4(1), characters with nonzero winding flux (fixed).** For divergence-free $n$, $\langle n, h/L\rangle = \Phi(n)\cdot h$ with the integer slice flux $\Phi(n)$, so the holonomy average is $\mathbf{1}[\Phi(n) = 0]$ and the expectation equals $\exp(-\frac{1}{2\beta}\langle n, (d_1^*d_1)^+ n\rangle)\mathbf{1}[\Phi(n) = 0]$. The case split is now $n = 0$ / $\Phi(n) \neq 0$ (value $0$; contains $H^1\setminus\{0\}$ and the straight $L = 4$ winding loop) / $\Phi(n) = 0$, $n \neq 0$ (Gaussian value). The upper bound $e^{-c_L/\beta}$ for all $n \neq 0$ and Theorem 4(2) are unchanged. Added remark: flux-zero chains have $\|n\|_2^2 \ge 4$, so nonvanishing characters decay at rate at least $1/6$ for every even $L \ge 4$. The verifier checks slice fluxes, $\sum_x n_\mu(x) = L\Phi_\mu$, and the exact holonomy averages (Suite 4.1b); NC12 records the superseded value.

3. **Theorem 5(2), Watson closed form (fixed).** $I_{\mathrm{SC}} = \frac{\sqrt{6}}{32\pi^3}\Gamma(\tfrac{1}{24})\Gamma(\tfrac{5}{24})\Gamma(\tfrac{7}{24})\Gamma(\tfrac{11}{24}) \approx 1.516386$; the printed prefactor $\sqrt{6}/(96\pi^3)$ is the closed form of $W_{\mathrm{SC}} = I_{\mathrm{SC}}/3 \approx 0.505462$. The verifier now encloses both Gamma-product expressions in rational intervals of width below $10^{-9}$ (Suite 5.3; NC13 for the superseded prefactor).

Verifier housekeeping: wall-clock timing and float conversions removed, so `check_output.txt` is byte-reproducible. Result: 101 exact positive checks + 13/13 negative controls, `ALL_CHECKS_PASSED`; `python3 -O` exits with code 2.
