# PC-90855 Results Summary

**Problem:** Physics Commons `PC-90855` (Issue `#7071`) — *Is energy loss fast in two-dimensional resistive magnetohydrodynamics?*
**Status:** Partial progress (Theorems 1--5 on the exact 2D resistive MHD system on $\mathbb{T}^2$ with $\nu = \eta > 0$; Theorem 6 of the first version withdrawn in revision 2). Full Task, Milestones 1--3 remain open.

**Credit (revision 2):** the Orszag--Tang ceiling $7/12$ is the floor $\frac{1}{2}\|a_0\|^2$ of Remark 3 of #7071; the cases $b_0 = 0$ and $u_0 = \pm b_0$ of Theorem 2 are Remark 2; short-time no-loss follows from Remark 1 with local existence of smooth ideal solutions, so Theorem 3(3) adds an explicit time $T_3$ and bounds, not Milestone 3. See `proof.md` Section 0.1.

## Proved Theorems

| Result | Status | Core Statement |
|---|---|---|
| **Theorem 1** | Proved | Exact Elsässer energy/cross-helicity laws ($|H_c(T)-H_c(0)| \le D_\eta(T)$), elementary periodic 2D Ladyzhenskaya inequality ($C_L = 7/9$), and **Dual Unconditional Magnetic-Energy Floor** giving $\limsup_{\eta \to 0^+} D_\eta(\eta^{-\varepsilon}) \le E(0) - \frac{1}{2}\max(\|a_0\|^2, \frac{9}{7}\|a_0\|_{L^4}^4/\|a_0\|^2)$. Recovers the Orszag--Tang ceiling $7/12$ (Remark 3's floor) and $N=5$ peaked-$a_0$ witness strictly beating Remark 3's Poincaré floor. |
| **Theorem 2** | Proved | Complete $O(\eta T)$ no-fast-dissipation theorem on **four closed invariant subspaces**: pure-Elsässer ($u_0 = \pm b_0$), hydrodynamic ($b_0 = 0$), 1D directional shear, and **proportional single-shell cellular eigenmodes (Taylor--MHD)** $u_0 = \alpha b_0$ ($\alpha \in \mathbb{R}$ arbitrary, $-\Delta a_0 = \Lambda a_0$) with exact pressure $p(x,t) = (1-\alpha^2)e^{-2\eta\Lambda t}(\frac{1}{2}|b_0|^2 + \frac{\Lambda}{2}a_0^2 - \text{mean})$. |
| **Theorem 3** | Proved | Exact $H^1$ identity $\frac{d}{dt}H + \eta K = -\int Q(z^-, z^+)j\,dx$, global $H^1$ inequality $\frac{d}{dt}H + \frac{\eta}{2}K \le \frac{1}{3\eta}H^2$ (global monotonicity for $H(0) \le 3\eta^2$), elementary $\dot{H}^2 \hookrightarrow L^\infty$ bound ($\|f\|_{L^\infty} \le \frac{1}{2}\|\Delta f\|_{L^2}$), and **uniform-in-$\eta$ $\dot{H}^3$ bound** $\frac{d}{dt}Z + \eta(\|\Delta^2 u\|^2 + \|\Delta^2 b\|^2) \le 15 Z^{3/2}$, giving explicit no-loss bounds on $[0, T_3)$ with $T_3 = 2/(15 Z(0)^{1/2}) > 0$ (not Milestone 3, which needs all finite $T$). |
| **Theorem 4** | Proved | **Simultaneous Four-Field Strain-Rate Logarithmic Blow-Up Barrier:** $D_\eta(T) \le 2\eta T H(0)\exp(\int_0^T \sigma_\eta(s)\,ds)$ where $\sigma_\eta = \min(2\sqrt{2}\|S^u\|_{L^\infty}, \sqrt{2}\|S^b\|_{L^\infty}, (1+\frac{1}{\sqrt{2}})\|S^+\|_{L^\infty}, (1+\frac{1}{\sqrt{2}})\|S^-\|_{L^\infty})$. Fast dissipation requires $\liminf_{\eta\to 0^+} \frac{1}{\ln(1/\eta)}\int_0^{\eta^{-\varepsilon}} \sigma_\eta \ge 1 - \varepsilon$ for all four fields simultaneously. |
| **Theorem 5** | Proved | Exact cosine-subspace invariance and single-triad conservation ($\dot{E} = \dot{H}_c = \dot{H}_a = 0$), algebraic separation from 2D Navier--Stokes via explicit rational triad $p=(1,0), q=(1,2), r=(-2,-2)$ with $\dot{H} = 450/7 > 0$, pointwise saturation $Q^2 = 4|S^u|^2|S^b|^2 = 16$, non-existence of equilateral lattice triads, and exact Orszag--Tang $Z_{\mathrm{OT}}(0) = 73\pi^2$. |
| **Theorem 6** | Withdrawn (revision 2) | The claimed conditional reduction is false: the cellular datum $a_0 = \cos x_1\cos x_2$, $u_0 = 2b_0$ has $\sigma_\eta = 2e^{-2\eta t}$, satisfies the logarithmic condition, and has vanishing heat loss. Only the necessary condition of Theorem 4(1) remains. |

## Verification Verdict

- Script: `verify_certificate.py` (zero external dependencies, pure `fractions.Fraction` / integer arithmetic, zero floats).
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: **18/18 positive checks passed, 14/14 negative controls passed, `ALL_CHECKS_PASSED`** (revision 2).
- `-O` guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.
- Revision record: `REVISIONS.md`.
