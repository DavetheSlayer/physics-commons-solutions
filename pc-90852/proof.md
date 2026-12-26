# Partial Progress on PC-90852: Exact Thermodynamic Ceilings, Superradiant Trapping Wells, WKB Barrier Opacity, Exceptional Subspaces, and Conditional Reduction for the Massive Real Einstein–Klein–Gordon System near Kerr

## 1. Problem Setting and Summary of Results

In geometric units $G = c = 1$ with fixed scalar mass $\mu > 0$, we study the four-dimensional Einstein–Klein–Gordon system for a Lorentzian metric $g$ and a **real** scalar field $\varphi$:
$$\operatorname{Ric}(g) = 8\pi \left( d\varphi \otimes d\varphi + \frac{1}{2}\mu^2 \varphi^2 g \right), \qquad \Box_g \varphi = \mu^2 \varphi. \tag{1.1}$$
For subextremal Kerr parameters $0 < |a| < M$, let $r_\pm = M \pm \sqrt{M^2 - a^2}$, horizon angular velocity $\Omega_H = \frac{a}{2 M r_+}$, surface gravity $\kappa = \frac{r_+ - r_-}{4 M r_+}$, and horizon area $A(M,a) = 8\pi M r_+$. In Cartesian Kerr–Schild coordinates $(t, x, y, z)$ regular across the future event horizon $\mathcal{H}^+$, the Kerr metric is
$$g_{M,a} = \eta + \frac{2 M r^3}{r^4 + a^2 z^2}\, l \otimes l, \qquad l = dt + \frac{(rx + ay)\,dx + (ry - ax)\,dy}{r^2 + a^2} + \frac{z}{r}\,dz, \tag{1.2}$$
where $\eta = -dt^2 + dx^2 + dy^2 + dz^2$ and $r > 0$ satisfies $(x^2+y^2)/(r^2+a^2) + z^2/r^2 = 1$.

The open **Task** of PC-90852 asks whether, for every $\mu > 0$ and every admissible choice of $(M, a, r_0, R, \Lambda)$, the Kerr vacuum initial data $D_{M,a} \in \mathcal{X}$ admits an open neighbourhood $\mathcal{U} \subset \mathcal{X}$ such that all $D \in \mathcal{U}$ outside a meagre set settle down to a Schwarzschild metric $g_{M_f, 0}$ with $M_f > M/2$. **Milestone 1** asks for linear exponentially growing modes for every $(M, a, \mu)$ and all sufficiently large $m$ with growth-rate scaling $\lim_{m\to\infty} \frac{\ln(M\gamma_m)}{m\ln m} = -4$; **Milestone 2** asks whether data settling down to a rotating Kerr metric $g_{M_f, a_f}$ ($0 < |a_f| < M_f$) form a meagre set near $D_{M,a}$.

The full nonlinear Task remains open. In this manuscript we establish **five completely unconditional, self-contained mathematical theorems** directly on the exact Einstein–Klein–Gordon / Kerr–Klein–Gordon system (1.1)–(1.2), together with an **Exact Conditional Reduction Theorem** isolating the precise remaining spectral and nonlinear backreaction gaps:

1. **Theorem 1 (Stress-Energy Conditions, Stereographic Rational Kerr Parametrization, and Hawking–Christodoulou Spin-Down Ceiling):** Exact pointwise proof of the Dominant Energy Condition (DEC) and Null Energy Condition (NEC) for (1.1), exact rational stereographic parametrization of all subextremal Kerr holes by $x = 2 M \Omega_H \in (-1, 1)$, exact Christodoulou–Ruffini and Smarr identities, and the sharp thermodynamic spin-down mass floor $M_f \ge M_{\mathrm{irr}}(M,a) = M/\sqrt{1+x^2} > M/\sqrt{2} > M/2$ (rigorously justifying the problem's $M_f > M/2$ threshold).
2. **Theorem 2 (Exact Superradiant Flux Laws, Massive Confinement at $\mathcal{I}^+$, Axisymmetric No-Hair, and Real-vs.-Complex Stationary Obstruction):** Exact divergence-free Killing currents $(J^T, J^\Phi, J^K)$, exact horizon flux identities proving extraction iff $0 < \omega < m\Omega_H$, identically zero flux to $\mathcal{I}^+$ for $|\omega| < \mu$, a Bekenstein-type axisymmetric stationary no-hair theorem on exact Kerr valid across the ergoregion, and the exact $2\omega$-harmonic identity $|A_{2\omega}|^2 = \frac{1}{4}\mu^4 |u|^4 > 0$ proving that no non-trivial monochromatic real scalar mode can source a stationary metric.
3. **Theorem 3 (Exact Radial Effective Potential, Universal High-$m$ Superradiant Window, Two-Turning-Point Trapping Wells, and Exact WKB Barrier Opacity $-4m\ln m$):** Exact Boyer–Lindquist separation and tortoise-coordinate effective potential $V_{\mathrm{eff}}(r)$, universal threshold $m_{\mathrm{crit}} = \lfloor \mu/|\Omega_H| \rfloor + 1$, unconditional proof of a two-turning-point superradiant trapping well ($V_{\mathrm{eff}}(r_+) < \mu^2 < V_{\mathrm{eff}}(3M)$ and $V_{\mathrm{eff}}(r_w) < \mu^2$ at $r_w = \Lambda_{\ell m}/(M\mu^2)$) for every $(M, a, \mu)$ and all sufficiently large $m = \ell$, and rigorous proof of the exact WKB barrier opacity limit $\lim_{m\to\infty} \frac{-2 I_m}{m\ln m} = -4$ (matching Milestone 1's exponent $-4$).
4. **Theorem 4 (Closed Exceptional Subspaces $\mathcal{X}_{\mathrm{vac}}$ and $\mathcal{X}_{\mathrm{axi}}$, Komar Conservation, Linearized Constraint Decoupling, and Baire-Category Obstruction):** Exact proof that the vacuum locus $\mathcal{X}_{\mathrm{vac}}$ and axisymmetric locus $\mathcal{X}_{\mathrm{axi}}$ are closed in $\mathcal{X}$, that Komar angular-momentum conservation forbids spin-down to Schwarzschild on $\mathcal{X}_{\mathrm{axi}} \cap \{a' \ne 0\}$, that scalar constraint sources vanish to first order at $D_{M,a}$ yielding an infinite-dimensional tangent space of non-axisymmetric linearized constraint solutions $(0, 0, \dot\varphi_0, \dot\varphi_1)$, and the exact Baire-category criterion governing proof vs. disproof of the Task.
5. **Theorem 5 (Exact Multi-Mode Cascade Threshold Inversion and Late-Time Spin-Down Envelope):** Exact algebraic threshold spin $\chi_m = \frac{4M\mu m}{m^2 + 4M^2\mu^2}$ at $\Omega_H = \mu/m$, strict monotonicity $\chi_{m+1} < \chi_m$, impossibility of complete spin-down under any finite-$m$ truncation, and rigorous derivation of the asymptotic envelope $\chi(t_m) = 16\,M\mu\,\frac{\ln\ln(t_m/M)}{\ln(t_m/M)}(1 + o(1))$ for any $m^{-4m}$ cascade.
6. **Theorem 6 (Exact Conditional Reduction Theorem):** Reduction of the full PC-90852 Task and Milestone 2 to two explicit open hypotheses **(H1)** (spectral realization of the $-4m\ln m$ trapped modes) and **(H2)** (nonlinear global regularity, future-complete horizon, and horizon-area exhaustion $\Omega_H(t) \to 0$).

All algebraic identities, thermodynamic bounds, superradiant windows, two-turning-point trapping-well certificates, and negative controls are independently verified in pure rational arithmetic (`fractions.Fraction`, zero floats) by `verify_certificate.py` (`16/16` positive checks and `12/12` negative controls, `ALL_CHECKS_PASSED`).

---

## 2. Theorem 1: Stress-Energy Conditions, Stereographic Rational Kerr Parametrization, and Hawking–Christodoulou Spin-Down Ceiling

**Theorem 1.** *Let $(g, \varphi)$ be a $C^2$ solution of the Einstein–Klein–Gordon system (1.1) with $\mu > 0$, and let $g_{M,a}$ be any subextremal Kerr black hole ($0 \le |a| < M$, dimensionless spin $\chi = a/M \in (-1, 1)$).*

1. *(Exact Stress-Energy Tensor and Energy Conditions.)* Equation (1.1) is equivalent to the Einstein equation $G_{\alpha\beta}(g) = 8\pi T_{\alpha\beta}[\varphi]$ with divergence-free stress-energy tensor
   $$T_{\alpha\beta}[\varphi] = \nabla_\alpha \varphi \nabla_\beta \varphi - \frac{1}{2} g_{\alpha\beta}\left( g^{\gamma\delta}\nabla_\gamma\varphi\nabla_\delta\varphi + \mu^2\varphi^2 \right), \qquad \nabla^\alpha T_{\alpha\beta}[\varphi] = 0. \tag{2.1}$$
   At every spacetime point $p$:
   - **(NEC)** For every null vector $L \in T_p\mathcal{M}$, $T(L, L) = (L\varphi)^2 \ge 0$, with equality if and only if $L\varphi = 0$.
   - **(DEC)** For every future-directed unit timelike vector $u \in T_p\mathcal{M}$ ($g(u,u) = -1$), the local energy density $E_u = T(u,u) = \frac{1}{2}\bigl((u\varphi)^2 + |\nabla^\perp\varphi|^2 + \mu^2\varphi^2\bigr) \ge 0$ and the energy-momentum flux vector $J^\alpha = -T^\alpha{}_\beta u^\beta$ is future-directed causal, obeying the exact identity
     $$g(J, J) = -\frac{1}{4}\bigl((u\varphi)^2 - |\nabla^\perp\varphi|^2\bigr)^2 - \frac{1}{2}\mu^2\varphi^2\bigl((u\varphi)^2 + |\nabla^\perp\varphi|^2\bigr) - \frac{1}{4}\mu^4\varphi^4 \le 0. \tag{2.2}$$

2. *(Exact Stereographic Rational Parametrization of Subextremal Kerr.)* Define the dimensionless horizon frequency parameter $x := 2 M \Omega_H = \frac{\chi}{1 + \sqrt{1-\chi^2}} \in (-1, 1)$. Then the map $x \mapsto \chi(x) = \frac{2x}{1+x^2}$ is a strictly increasing smooth bijection $(-1, 1) \to (-1, 1)$ under which every Kerr horizon and thermodynamic invariant is an exact rational function of $(M, x)$:
   $$\chi = \frac{2x}{1+x^2}, \quad \sqrt{1-\chi^2} = \frac{1-x^2}{1+x^2}, \quad r_+ = \frac{2M}{1+x^2}, \quad r_- = \frac{2Mx^2}{1+x^2}, \tag{2.3}$$
   $$\Omega_H = \frac{x}{2M}, \quad \kappa = \frac{1-x^2}{4M} > 0, \quad \frac{A}{4\pi} = 2 M r_+ = \frac{4M^2}{1+x^2}, \quad M_{\mathrm{irr}}^2 := \frac{A}{16\pi} = \frac{M^2}{1+x^2}. \tag{2.4}$$
   These satisfy the exact Christodoulou–Ruffini mass formula, Smarr identity, and first law:
   $$M^2 = M_{\mathrm{irr}}^2 + \frac{J^2}{4 M_{\mathrm{irr}}^2}, \qquad M = \frac{\kappa}{4\pi} A + 2\Omega_H J, \qquad dM = \frac{\kappa}{8\pi}\,dA + \Omega_H\,dJ, \tag{2.5}$$
   where $J = a M = \frac{2 M^2 x}{1+x^2}$.

3. *(Sharp Hawking–Christodoulou Spin-Down Ceiling.)* Suppose a subextremal Kerr black hole $(M, a)$ evolves to a final Kerr hole $(M_f, a_f)$ with non-decreasing horizon area $A(M_f, a_f) \ge A(M, a)$ and non-increasing mass $M_f \le M$. Then:
   - If $a_f = 0$ (Schwarzschild end state), the final mass obeys the sharp two-sided bound
     $$\frac{M}{\sqrt{2}} < \frac{M}{\sqrt{1+x^2}} = M_{\mathrm{irr}}(M, a) \le M_f \le M, \tag{2.6}$$
     and in particular $M_f > \frac{M}{\sqrt{2}} > \frac{7}{10}M > \frac{M}{2}$ for every $|a| < M$, with supremum extractable rotational energy fraction $\sup_{|a|<M} \frac{M - M_{\mathrm{irr}}}{M} = 1 - \frac{1}{\sqrt{2}}$.
   - Along any smooth area-non-decreasing evolution $(M(s), J(s))$ with $\frac{dA}{ds} \ge 0$, we have $\frac{dM}{ds} \ge \Omega_H \frac{dJ}{ds}$. For Schwarzschild ($a = 0$, $\Omega_H = 0$), this forces $\frac{dM}{ds} \ge 0$, so no energy can be extracted from a Schwarzschild black hole.

**Proof.**
*Part 1.* Taking the trace of $\operatorname{Ric}(g) = 8\pi(d\varphi \otimes d\varphi + \frac{1}{2}\mu^2\varphi^2 g)$ in dimension $4$ yields the scalar curvature $R(g) = 8\pi(|d\varphi|_g^2 + 2\mu^2\varphi^2)$, where $|d\varphi|_g^2 := g^{\gamma\delta}\nabla_\gamma\varphi\nabla_\delta\varphi$. Therefore the Einstein tensor is
$$G_{\alpha\beta}(g) = R_{\alpha\beta} - \frac{1}{2} R g_{\alpha\beta} = 8\pi\left(\nabla_\alpha\varphi\nabla_\beta\varphi - \frac{1}{2}g_{\alpha\beta}(|d\varphi|_g^2 + \mu^2\varphi^2)\right) = 8\pi T_{\alpha\beta}[\varphi].$$
Conversely, taking the trace of $G_{\alpha\beta} = 8\pi T_{\alpha\beta}$ gives $-R = -8\pi(|d\varphi|_g^2 + 2\mu^2\varphi^2)$, recovering (1.1). Computing the divergence using $\nabla_\alpha\nabla_\beta\varphi = \nabla_\beta\nabla_\alpha\varphi$ gives
$$\nabla^\alpha T_{\alpha\beta}[\varphi] = (\Box_g\varphi)\nabla_\beta\varphi + (\nabla^\alpha\varphi)(\nabla_\alpha\nabla_\beta\varphi) - (\nabla^\gamma\varphi)(\nabla_\beta\nabla_\gamma\varphi) - \mu^2\varphi\nabla_\beta\varphi = (\Box_g\varphi - \mu^2\varphi)\nabla_\beta\varphi = 0.$$
For any null vector $L$ ($g(L,L) = 0$), $T(L,L) = (L\varphi)^2 - 0 = (L\varphi)^2 \ge 0$, proving NEC.

For DEC, fix a point $p$ and choose a $g$-orthonormal frame $(e_0, e_1, e_2, e_3)$ with $e_0 = u$ future-directed timelike ($g(e_0,e_0) = -1$) and $e_i$ spacelike ($g(e_i,e_j) = \delta_{ij}$). Set $\alpha := u\varphi$, $v_i := e_i\varphi$, $|v|^2 := \sum_{i=1}^3 v_i^2 = |\nabla^\perp\varphi|^2$, and $m^2 := \mu^2\varphi^2 \ge 0$. Then $|d\varphi|_g^2 = -\alpha^2 + |v|^2$, so the frame components of $J^\alpha = -T^\alpha{}_\beta u^\beta$ are:
$$J^0 = -T^0{}_0 = T_{00} = \alpha^2 + \frac{1}{2}(-\alpha^2 + |v|^2 + m^2) = \frac{1}{2}(\alpha^2 + |v|^2 + m^2) \ge 0,$$
$$J^i = -T^i{}_0 = -T_{i0} = -\alpha v_i \qquad (i = 1, 2, 3).$$
Hence $J$ is future-directed ($J^0 = -g(J, u) \ge 0$) and its squared norm satisfies
$$g(J, J) = -(J^0)^2 + \sum_{i=1}^3 (J^i)^2 = -\frac{1}{4}(\alpha^2 + |v|^2 + m^2)^2 + \alpha^2 |v|^2 = -\frac{1}{4}(\alpha^2 - |v|^2)^2 - \frac{1}{2}m^2(\alpha^2 + |v|^2) - \frac{1}{4}m^4 \le 0.$$
This proves (2.2) and DEC pointwise everywhere on $\mathcal{M}$ (including inside any ergoregion).

*Part 2.* For $\chi \in (-1, 1)$, let $x = \frac{\chi}{1 + \sqrt{1-\chi^2}}$. Since $\sqrt{1-\chi^2} > 0$, we have $|x| < |\chi| < 1$. Solving $x\sqrt{1-\chi^2} = \chi - x$ by squaring gives $x^2(1-\chi^2) = \chi^2 - 2x\chi + x^2$, hence $\chi^2(1+x^2) = 2x\chi$. Since $\chi = 0 \iff x = 0$, this yields $\chi = \frac{2x}{1+x^2}$ for all $x \in (-1, 1)$, with derivative $\frac{d\chi}{dx} = \frac{2(1-x^2)}{(1+x^2)^2} > 0$. Then
$$1 - \chi^2 = 1 - \frac{4x^2}{(1+x^2)^2} = \left(\frac{1-x^2}{1+x^2}\right)^2,$$
and since $1-x^2 > 0$, $\sqrt{1-\chi^2} = \frac{1-x^2}{1+x^2}$. Substituting into $r_\pm = M(1 \pm \sqrt{1-\chi^2})$ gives $r_+ = \frac{2M}{1+x^2}$ and $r_- = \frac{2Mx^2}{1+x^2}$, whence
$$\Omega_H = \frac{a}{2 M r_+} = \frac{M\cdot 2x/(1+x^2)}{2M \cdot 2M/(1+x^2)} = \frac{x}{2M}, \qquad \kappa = \frac{r_+ - r_-}{4 M r_+} = \frac{2M(1-x^2)/(1+x^2)}{8 M^2/(1+x^2)} = \frac{1-x^2}{4M} > 0.$$
Similarly, $A/(4\pi) = 2 M r_+ = \frac{4M^2}{1+x^2}$ and $M_{\mathrm{irr}}^2 = \frac{A}{16\pi} = \frac{M^2}{1+x^2}$. With $J = a M = \frac{2 M^2 x}{1+x^2}$:
$$M_{\mathrm{irr}}^2 + \frac{J^2}{4 M_{\mathrm{irr}}^2} = \frac{M^2}{1+x^2} + \frac{4 M^4 x^2 / (1+x^2)^2}{4 M^2 / (1+x^2)} = \frac{M^2(1 + x^2)}{1+x^2} = M^2,$$
and the Smarr identity follows by direct substitution:
$$\frac{\kappa}{4\pi} A + 2\Omega_H J = \frac{1-x^2}{4M} \cdot \frac{4M^2}{1+x^2} + 2\cdot\frac{x}{2M}\cdot\frac{2M^2 x}{1+x^2} = \frac{M(1-x^2) + 2 M x^2}{1+x^2} = M.$$
Differentiating $M^2 = M_{\mathrm{irr}}^2 + \frac{J^2}{4 M_{\mathrm{irr}}^2}$ gives
$$2 M\, dM = \left(1 - \frac{J^2}{4 M_{\mathrm{irr}}^4}\right) d(M_{\mathrm{irr}}^2) + \frac{J}{2 M_{\mathrm{irr}}^2}\,dJ.$$
Using $\frac{J}{4 M M_{\mathrm{irr}}^2} = \frac{2 M^2 x / (1+x^2)}{4 M^3 / (1+x^2)} = \frac{x}{2M} = \Omega_H$, $1 - \frac{J^2}{4 M_{\mathrm{irr}}^4} = 1 - x^2 = 4 M \kappa$, and $d(M_{\mathrm{irr}}^2) = \frac{dA}{16\pi}$ yields
$$dM = \frac{4 M \kappa}{2 M} \frac{dA}{16\pi} + \Omega_H\,dJ = \frac{\kappa}{8\pi}\,dA + \Omega_H\,dJ.$$

*Part 3.* For Schwarzschild ($a_f = 0$, $x_f = 0$), $A(M_f, 0) = 16\pi M_f^2$. Thus $A(M_f, 0) \ge A(M, a) = 16\pi M_{\mathrm{irr}}(M, a)^2$ gives $M_f \ge M_{\mathrm{irr}}(M, a) = \frac{M}{\sqrt{1+x^2}}$. Because $|x| < 1$ strictly for every subextremal Kerr black hole, $1 + x^2 < 2$, hence $M_f \ge M_{\mathrm{irr}}(M, a) > \frac{M}{\sqrt{2}} > \frac{7}{10}M > \frac{M}{2}$. Along any smooth evolution with $\frac{dA}{ds} \ge 0$, the first law gives $\frac{dM}{ds} - \Omega_H \frac{dJ}{ds} = \frac{\kappa}{8\pi}\frac{dA}{ds} \ge 0$ since $\kappa > 0$. Setting $a = 0$ ($\Omega_H = 0$) gives $\frac{dM}{ds} \ge 0$. $\square$

---

## 3. Theorem 2: Exact Superradiant Flux Laws, Massive Confinement at $\mathcal{I}^+$, Axisymmetric No-Hair, and Real-vs.-Complex Stationary Obstruction

On the subextremal Kerr exterior $\mathcal{M}_{\mathrm{ext}} = \{r > r_+\}$ in Boyer–Lindquist coordinates $(t, r, \theta, \phi)$ (with $\Sigma_{\mathrm{BL}} = r^2 + a^2\cos^2\theta$ and $\Delta = r^2 - 2Mr + a^2$), the vector fields $T = \partial_t$ and $\Phi = \partial_\phi$ are commuting Killing fields, and $K := T + \Omega_H \Phi$ is the future-directed null Killing generator of the future event horizon $\mathcal{H}^+$.

**Theorem 2.** *Let $\varphi$ be a smooth solution of the massive Klein–Gordon equation $\Box_{g_{M,a}}\varphi = \mu^2\varphi$ ($\mu > 0$) on a subextremal Kerr exterior ($|a| < M$).*

1. *(Exact Killing Currents and Horizon Flux Identities.)* The energy, angular-momentum, and horizon-generator currents
   $$J^T_\alpha := -T_{\alpha\beta}T^\beta, \qquad J^\Phi_\alpha := T_{\alpha\beta}\Phi^\beta, \qquad J^K_\alpha := -T_{\alpha\beta}K^\beta = J^T_\alpha - \Omega_H J^\Phi_\alpha \tag{3.1}$$
   are identically divergence-free: $\nabla^\alpha J^T_\alpha = \nabla^\alpha J^\Phi_\alpha = \nabla^\alpha J^K_\alpha = 0$. On $\mathcal{H}^+$, the $K$-energy flux density into the horizon is pointwise non-negative: $T(K, K)|_{\mathcal{H}^+} = (K\varphi)^2|_{\mathcal{H}^+} \ge 0$. For a monochromatic real mode $\varphi(t, r, \theta, \phi) = \operatorname{Re}\bigl(e^{-i\omega t + i m \phi} u(r, \theta)\bigr)$ with $\omega \in \mathbb{R} \setminus \{0\}$, $m \in \mathbb{Z}$, smooth across $\mathcal{H}^+$, the time-averaged (over one period $2\pi/|\omega|$) fluxes into $\mathcal{H}^+$ per unit Kerr–Schild time $t$ are exact:
   $$\langle \mathcal{F}^T_{\mathcal{H}^+} \rangle = \frac{1}{2}\omega(\omega - m\Omega_H) I_0, \quad \langle \mathcal{F}^\Phi_{\mathcal{H}^+} \rangle = \frac{1}{2} m(\omega - m\Omega_H) I_0, \quad \langle \mathcal{F}^K_{\mathcal{H}^+} \rangle = \frac{1}{2}(\omega - m\Omega_H)^2 I_0 \ge 0, \tag{3.2}$$
   where $I_0 := \int_{S^2} |u(r_+, \theta)|^2 (r_+^2 + a^2)\sin\theta\,d\theta\,d\phi \ge 0$. Consequently, net energy extraction ($\langle \mathcal{F}^T_{\mathcal{H}^+}\rangle < 0$) occurs **if and only if** $I_0 > 0$ and $0 < \omega < m\Omega_H$ (for $m\Omega_H > 0$, or symmetrically $m\Omega_H < \omega < 0$ for $m\Omega_H < 0$).

2. *(Exact Massive Confinement at $\mathcal{I}^+$.)* For any separated finite-energy mode with real frequency $|\omega| < \mu$, the $L^2$-normalizable radial solution decays exponentially as $r^* \to +\infty$ with rate $\kappa_\infty = \sqrt{\mu^2 - \omega^2} > 0$, so the energy and angular-momentum fluxes to future null infinity $\mathcal{I}^+$ vanish identically: $\mathcal{F}^T_{\mathcal{I}^+} = \mathcal{F}^\Phi_{\mathcal{I}^+} = 0$. Therefore, any non-trivial real-frequency finite-energy mode with $|\omega| < \mu$ obeys $(\omega - m\Omega_H) u|_{\mathcal{H}^+} \equiv 0$, forcing $\omega = m\Omega_H$ (the marginal cloud threshold).

3. *(Axisymmetric Stationary No-Hair on Exact Kerr.)* Let $\varphi \in C^2(\{r \ge r_+\})$ be a stationary axisymmetric ($T\varphi = 0$, $\Phi\varphi = 0$) solution of $\Box_{g_{M,a}}\varphi = \mu^2\varphi$ ($\mu > 0$) on any subextremal Kerr black hole ($|a| < M$) that is regular at $r = r_+$ and satisfies $\lim_{r\to\infty} r^2 |\varphi(r,\theta)\partial_r\varphi(r,\theta)| = 0$. Then $\varphi \equiv 0$ everywhere on $\{r \ge r_+\}$.

4. *(Exact Real-vs.-Complex Stationary Metric Obstruction.)* For a complex scalar mode $\psi = e^{-i\omega t + im\phi} u(r,\theta)$ ($\omega \ne 0$), the stress-energy tensor $T_{\alpha\beta}[\psi]$ is strictly $T$- and $\Phi$-invariant. By contrast, for a **real** scalar mode $\varphi = \operatorname{Re}\bigl(e^{-i\omega t + im\phi} u(r,\theta)\bigr)$ with $\omega \ne 0$, the mass-potential term $\mu^2\varphi^2$ decomposes as
   $$\mu^2\varphi^2 = \frac{1}{2}\mu^2 |u|^2 + \frac{1}{2}\mu^2 \operatorname{Re}\bigl(e^{-2i\omega t + 2im\phi} u^2\bigr), \tag{3.3}$$
   whose $2\omega$-oscillatory harmonic has exact squared amplitude $|A_{2\omega}|^2 = \frac{1}{4}\mu^4 |u|^4 > 0$ at every point where $u(r,\theta) \ne 0$. Hence $\mathcal{L}_T T_{\alpha\beta}[\varphi] \not\equiv 0$, and **no non-trivial monochromatic real scalar mode can source a stationary Einstein–Klein–Gordon spacetime**.

**Proof.**
*Part 1.* For any Killing vector field $X$ ($\nabla_\alpha X_\beta + \nabla_\beta X_\alpha = 0$), symmetry of $T_{\alpha\beta}$ and $\nabla^\alpha T_{\alpha\beta} = 0$ give $\nabla^\alpha(T_{\alpha\beta} X^\beta) = (\nabla^\alpha T_{\alpha\beta}) X^\beta + \frac{1}{2} T^{\alpha\beta}(\nabla_\alpha X_\beta + \nabla_\beta X_\alpha) = 0$. Applying this to $X = T, \Phi, K$ proves $\nabla^\alpha J^T_\alpha = \nabla^\alpha J^\Phi_\alpha = \nabla^\alpha J^K_\alpha = 0$. On $\mathcal{H}^+$, $K$ is future-directed null and normal to $\mathcal{H}^+$, so by NEC (Theorem 1), $T(K,K)|_{\mathcal{H}^+} = (K\varphi)^2|_{\mathcal{H}^+} \ge 0$. In horizon-regular ingoing Kerr coordinates $(v, r, \theta, \tilde\phi)$ where $T = \partial_v$, $\Phi = \partial_{\tilde\phi}$, and $K = \partial_v + \Omega_H \partial_{\tilde\phi}$, the induced horizon volume form on $\mathcal{H}^+$ is $(r_+^2 + a^2)\sin\theta\,dv\,d\theta\,d\tilde\phi$, and the inward flux densities of $T$-energy and $\Phi$-angular momentum across $\mathcal{H}^+$ are $T(K, T) = (K\varphi)(T\varphi)$ and $-T(K, \Phi) = -(K\varphi)(\Phi\varphi)$ (since $g(K, T) = g(K, \Phi) = 0$ on $\mathcal{H}^+$). Writing $u(r_+,\theta) = A + iB$ and $\Theta = m\tilde\phi - \omega v$, we have $\varphi|_{\mathcal{H}^+} = A\cos\Theta - B\sin\Theta$, whence
$$T\varphi|_{\mathcal{H}^+} = \omega(A\sin\Theta + B\cos\Theta), \quad \Phi\varphi|_{\mathcal{H}^+} = -m(A\sin\Theta + B\cos\Theta), \quad K\varphi|_{\mathcal{H}^+} = (\omega - m\Omega_H)(A\sin\Theta + B\cos\Theta).$$
Averaging $(A\sin\Theta + B\cos\Theta)^2$ over one period $2\pi/|\omega|$ in $v$ gives $\frac{1}{2}(A^2 + B^2) = \frac{1}{2}|u(r_+,\theta)|^2$. Integrating over $S^2$ yields (3.2) immediately.

*Part 2.* For a separated mode $e^{-i\omega t + im\phi} S(\theta) R(r)$ with $|\omega| < \mu$, the tortoise-coordinate radial equation (derived in Section 4) has $V_{\mathrm{eff}}(r) = \mu^2 - \frac{2M\mu^2}{r} + O(r^{-2})$ as $r \to \infty$. Thus $u''(r^*) - (\kappa_\infty^2 - \frac{2M\mu^2}{r^*} + O((r^*)^{-2})) u(r^*) = 0$ with $\kappa_\infty = \sqrt{\mu^2 - \omega^2} > 0$. By standard asymptotic ODE theory (Levinson's theorem), the two linearly independent branches behave as $(r^*)^{\pm M\mu^2/\kappa_\infty} e^{\mp \kappa_\infty r^*}$. Finite energy excludes the exponentially growing branch, so $u(r^*)$ and $u'(r^*)$ decay exponentially as $r^* \to \infty$. Hence the boundary flux integral $\lim_{r\to\infty} \int_{S^2_r} J^K_\alpha N^\alpha\,dS = 0$. Applying the divergence theorem to $J^K$ over one period $[0, 2\pi/|\omega|] \times \{r \ge r_+\}$ (where the top and bottom constant-$t$ hypersurface integrals cancel by time-periodicity) gives $\langle \mathcal{F}^K_{\mathcal{H}^+}\rangle = 0$. By (3.2), $(\omega - m\Omega_H)^2 I_0 = 0$. If $I_0 = 0$, then $u|_{\mathcal{H}^+} \equiv 0$, which forces the horizon-regular radial solution $R(r)$ to vanish identically by Frobenius unique continuation at the regular singular point $r = r_+$. Thus any non-trivial bound mode must satisfy $\omega = m\Omega_H$.

*Part 3.* In Boyer–Lindquist coordinates, $\sqrt{-g} = \Sigma_{\mathrm{BL}}\sin\theta$, $g^{rr} = \Delta/\Sigma_{\mathrm{BL}}$, and $g^{\theta\theta} = 1/\Sigma_{\mathrm{BL}}$. When $T\varphi = \partial_t\varphi = 0$ and $\Phi\varphi = \partial_\phi\varphi = 0$, the Klein–Gordon equation $\frac{1}{\sqrt{-g}}\partial_\alpha(\sqrt{-g}g^{\alpha\beta}\partial_\beta\varphi) = \mu^2\varphi$ reduces identically to
$$\partial_r(\Delta\sin\theta\,\partial_r\varphi) + \partial_\theta(\sin\theta\,\partial_\theta\varphi) = \mu^2\Sigma_{\mathrm{BL}}\sin\theta\,\varphi.$$
Multiplying by $\varphi$ and rearranging via the product rule yields
$$\partial_r(\Delta\sin\theta\,\varphi\partial_r\varphi) + \partial_\theta(\sin\theta\,\varphi\partial_\theta\varphi) = \sin\theta\left(\Delta(\partial_r\varphi)^2 + (\partial_\theta\varphi)^2 + \mu^2\Sigma_{\mathrm{BL}}\varphi^2\right).$$
Integrating over $[r_+, R_1] \times [0, \pi]$: the $\theta$-boundary terms vanish because $\sin 0 = \sin\pi = 0$ and $\varphi$ is smooth on $S^2$; the inner radial boundary term at $r = r_+$ vanishes identically because $\Delta(r_+) = 0$ and $\varphi, \partial_r\varphi$ are bounded at $r = r_+$; and the outer radial boundary term $\Delta(R_1)\int_0^\pi \varphi\partial_r\varphi\sin\theta\,d\theta \to 0$ as $R_1 \to \infty$ by hypothesis. Therefore
$$\int_{r_+}^{\infty}\int_0^\pi \sin\theta\left(\Delta(\partial_r\varphi)^2 + (\partial_\theta\varphi)^2 + \mu^2\Sigma_{\mathrm{BL}}\varphi^2\right) d\theta\,dr = 0.$$
Since $\Delta > 0$ on $(r_+, \infty)$, $\Sigma_{\mathrm{BL}} > 0$, and $\mu > 0$, every term in the integrand is non-negative, forcing $\varphi \equiv 0$ on $\{r \ge r_+\}$.

*Part 4.* Write $u = A + iB$ and $\Theta = m\phi - \omega t$, so $\varphi = A\cos\Theta - B\sin\Theta$. Using $\cos^2\Theta = \frac{1+\cos 2\Theta}{2}$, $\sin^2\Theta = \frac{1-\cos 2\Theta}{2}$, and $2\sin\Theta\cos\Theta = \sin 2\Theta$:
$$\varphi^2 = \frac{1}{2}(A^2 + B^2) + \frac{1}{2}(A^2 - B^2)\cos(2\Theta) - AB\sin(2\Theta) = \frac{1}{2}|u|^2 + \frac{1}{2}\operatorname{Re}\bigl(e^{-2i\omega t + 2im\phi} u^2\bigr).$$
Multiplying by $\mu^2$, the $2\omega$-harmonic has cosine and sine coefficients $c_2 = \frac{1}{2}\mu^2(A^2 - B^2)$ and $s_2 = -\mu^2 AB$, whose squared amplitude is
$$|A_{2\omega}|^2 = c_2^2 + s_2^2 = \frac{1}{4}\mu^4\bigl((A^2 - B^2)^2 + 4A^2 B^2\bigr) = \frac{1}{4}\mu^4(A^2 + B^2)^2 = \frac{1}{4}\mu^4 |u|^4.$$
If $u(r,\theta) \ne 0$ and $\omega \ne 0$, then $|A_{2\omega}|^2 > 0$. If the metric $g$ were stationary ($\mathcal{L}_T g = 0$), then $\mathcal{L}_T G(g) = 0$ would force $\mathcal{L}_T T[\varphi] = 0$, hence $\mathcal{L}_T R_{\alpha\beta}(g) = 8\pi \mathcal{L}_T(d\varphi \otimes d\varphi + \frac{1}{2}\mu^2\varphi^2 g) = 0$. In particular, for any vector $V$ orthogonal to $d\varphi$ (which exists at every point since $T_p\mathcal{M}$ has dimension $4$), $R(V, V) = 4\pi\mu^2\varphi^2 g(V, V)$ has a non-vanishing $2\omega$ harmonic whenever $g(V,V) \ne 0$ and $u(p) \ne 0$. Hence $\mathcal{L}_T T_{\alpha\beta}[\varphi] \not\equiv 0$ and no non-trivial monochromatic real scalar mode can source a stationary Einstein–Klein–Gordon spacetime. $\square$

---

## 4. Theorem 3: Exact Radial Effective Potential, Universal High-$m$ Superradiant Window, Two-Turning-Point Trapping Wells, and Exact WKB Barrier Opacity $-4m\ln m$

In Boyer–Lindquist coordinates $(t, r, \theta, \phi)$, substituting $\varphi(t, r, \theta, \phi) = e^{-i\omega t + im\phi} S_{\ell m}(\theta) R(r)$ into $\Sigma_{\mathrm{BL}}(\Box_{g_{M,a}}\varphi - \mu^2\varphi) = 0$ separates exactly into an angular Sturm–Liouville problem and a radial ODE:
$$-\frac{1}{\sin\theta}\frac{d}{d\theta}\left(\sin\theta\frac{dS}{d\theta}\right) + \left(\frac{m^2}{\sin^2\theta} + a^2(\mu^2 - \omega^2)\cos^2\theta\right) S = \Lambda_{\ell m}(\omega) S, \tag{4.1}$$
$$\frac{d}{dr}\left(\Delta\frac{dR}{dr}\right) + \left(\frac{((r^2+a^2)\omega - am)^2}{\Delta} - \mu^2 r^2 - \Lambda_{\ell m}(\omega) - a^2\omega^2 + 2am\omega\right) R = 0. \tag{4.2}$$
Passing to the tortoise coordinate $\frac{dr^*}{dr} = \frac{r^2+a^2}{\Delta}$ ($r^* \in (-\infty, +\infty)$ for $r \in (r_+, \infty)$) and rescaled amplitude $u(r) := \sqrt{r^2+a^2}\,R(r)$ transforms (4.2) into the exact Schrödinger form
$$\frac{d^2 u}{dr^{*2}} + \bigl(\omega^2 - V_{\mathrm{eff}}(r; \omega, m, \ell)\bigr) u = 0, \tag{4.3}$$
with **exact effective potential**
$$V_{\mathrm{eff}}(r) = \omega^2 - \left(\omega - \frac{am}{r^2+a^2}\right)^2 + \frac{\Delta}{(r^2+a^2)^2}\bigl(\mu^2 r^2 + \Lambda_{\ell m}(\omega) + a^2\omega^2 - 2am\omega\bigr) + \frac{\Delta\bigl(2Mr^3 + a^2 r^2 - 4Ma^2 r + a^4\bigr)}{(r^2+a^2)^4}. \tag{4.4}$$

**Theorem 3.** *Fix any subextremal Kerr parameters $M > 0$, $0 < |a| < M$, and any scalar mass $\mu > 0$. Without loss of generality assume $a > 0$ (the case $a < 0$ is identical under $m \mapsto -m$).*

1. *(Exact Angular Eigenvalue Sandwich and Separation Identities.)* For every real $\omega$ with $|\omega| \le \mu$ and every $\ell \ge |m|$, the angular separation constant satisfies
   $$\ell(\ell+1) \le \Lambda_{\ell m}(\omega) \le \ell(\ell+1) + a^2(\mu^2 - \omega^2), \tag{4.5}$$
   with exact equality $\Lambda_{\ell m}(\pm\mu) = \ell(\ell+1)$ at $\omega = \pm\mu$. The radial-to-tortoise transformation (4.3)–(4.4) is exact for all $r > r_+$, with $V_{\mathrm{eff}}(r_+) = \omega^2 - (\omega - m\Omega_H)^2$ and
   $$V_{\mathrm{eff}}(r) = \mu^2 - \frac{2M\mu^2}{r} + \frac{\Lambda_{\ell m}(\omega) + a^2(\omega^2 - \mu^2)}{r^2} + O(r^{-3}) \qquad (r \to +\infty). \tag{4.6}$$

2. *(Universal High-$m$ Superradiant Window.)* Define the critical azimuthal threshold
   $$m_{\mathrm{crit}}(M, a, \mu) := \left\lfloor \frac{\mu}{\Omega_H} \right\rfloor + 1 = \left\lfloor \frac{2 M r_+ \mu}{a} \right\rfloor + 1 \ge 1. \tag{4.7}$$
   Then for **every** integer $m \ge m_{\mathrm{crit}}(M, a, \mu)$, the superradiant bound-state window satisfies $(0, \min(\mu, m\Omega_H)) = (0, \mu)$, so $\omega = \mu$ lies strictly inside $(0, m\Omega_H)$ and $V_{\mathrm{eff}}(r_+; \mu, m, \ell) = \mu^2 - (m\Omega_H - \mu)^2 < \mu^2$.

3. *(Unconditional Existence of a Two-Turning-Point Superradiant Trapping Well for Every $(M, a, \mu)$.)* Set $\ell = m$ and $\omega = \mu$ (so $\Lambda_{mm}(\mu) = m(m+1)$). There exists an explicit finite threshold $m_1(M, a, \mu) \ge m_{\mathrm{crit}}(M, a, \mu)$ such that for **every** $m \ge m_1(M, a, \mu)$:
   - At the horizon: $V_{\mathrm{eff}}(r_+) < \mu^2$;
   - At the barrier radius $r_b = 3M > r_+$: $V_{\mathrm{eff}}(3M) > \mu^2$;
   - At the Coulombic well radius $r_w := \frac{m(m+1)}{M\mu^2} > 3M$: $V_{\mathrm{eff}}(r_w) < \mu^2$;
   - At infinity: $\lim_{r\to\infty} V_{\mathrm{eff}}(r) = \mu^2$ from below.
   Consequently, $V_{\mathrm{eff}}(r) - \mu^2$ has at least two turning points $r_1 \in (r_+, 3M)$ and $r_2 \in (3M, r_w)$ enclosing a classical potential barrier $V_{\mathrm{eff}} > \mu^2$ on $(r_1, r_2)$ and an infinite-volume Coulombic trapping well $V_{\mathrm{eff}} < \mu^2$ on $(r_2, \infty)$.

4. *(Exact WKB Barrier Opacity Law Matching Milestone 1.)* For $\ell = m$ and $\omega = \mu$, let $r_1(m) < r_2(m)$ be the two turning points of $V_{\mathrm{eff}}(r) = \mu^2$ bracketing the barrier ($V_{\mathrm{eff}} > \mu^2$ on $(r_1(m), r_2(m))$), and define the WKB barrier phase integral
   $$I_m := \int_{r_1(m)}^{r_2(m)} \sqrt{V_{\mathrm{eff}}(r; \mu, m, m) - \mu^2}\,\frac{r^2 + a^2}{\Delta}\,dr. \tag{4.8}$$
   Then as $m \to \infty$ (with $M, a, \mu$ fixed):
   $$r_1(m) = 2M + O(m^{-1}), \qquad r_2(m) = \frac{m^2}{2 M \mu^2}\bigl(1 + O(m^{-1})\bigr), \qquad I_m = 2 m \ln m + O(m), \tag{4.9}$$
   and consequently the WKB tunneling opacity exponent satisfies the exact universal limit
   $$\lim_{m \to \infty} \frac{-2 I_m}{m \ln m} = -4. \tag{4.10}$$

**Proof.**
*Part 1.* In Boyer–Lindquist coordinates,
$$\Sigma_{\mathrm{BL}}(\Box_g\varphi - \mu^2\varphi) = \partial_r(\Delta\partial_r\varphi) + \frac{1}{\sin\theta}\partial_\theta(\sin\theta\partial_\theta\varphi) - \left(\frac{(r^2+a^2)^2}{\Delta} - a^2\sin^2\theta\right)\partial_t^2\varphi - \frac{4Mar}{\Delta}\partial_t\partial_\phi\varphi + \left(\frac{1}{\sin^2\theta} - \frac{a^2}{\Delta}\right)\partial_\phi^2\varphi - \mu^2(r^2 + a^2\cos^2\theta)\varphi.$$
Substituting $\partial_t \mapsto -i\omega$, $\partial_\phi \mapsto im$, using the exact algebraic identity
$$((r^2+a^2)\omega - am)^2 + 2am\omega\Delta = (r^2+a^2)^2\omega^2 - 4Marm\omega + a^2m^2,$$
and writing $a^2\omega^2\sin^2\theta - \mu^2 a^2\cos^2\theta = a^2\omega^2 - a^2(\mu^2 - \omega^2)\cos^2\theta$ separates the equation cleanly into (4.1) and (4.2). For $|\omega| \le \mu$, the perturbation $a^2(\mu^2 - \omega^2)\cos^2\theta$ lies pointwise in $[0, a^2(\mu^2 - \omega^2)]$. Since the unperturbed spherical-harmonic operator ($a=0$ or $|\omega|=\mu$) has eigenvalues $\ell(\ell+1)$ ($\ell \ge |m|$), the Rayleigh–Ritz min-max theorem yields (4.5) with exact equality at $\omega = \pm\mu$.

For the tortoise reduction, let $g(r) = (r^2+a^2)^{1/2}$ so $u = g R$ and $\frac{d}{dr^*} = \frac{\Delta}{g^2}\frac{d}{dr}$. Direct differentiation gives
$$\frac{d^2 u}{dr^{*2}} = \frac{\Delta}{g^2}\frac{d}{dr}\left(\frac{\Delta}{g}R' + \frac{\Delta g'}{g^2}R\right) = \frac{\Delta}{g^3}(\Delta R')' + \frac{\Delta}{g^3}\frac{d}{dr}\left(\frac{\Delta g'}{g^2}\right) u,$$
where the two $R'$ cross terms $-\frac{g'}{g^2}(\Delta R')$ and $+\frac{\Delta g'}{g^2}R'$ cancel identically. Computing the geometric potential term with $g' = r/g$ gives
$$\frac{\Delta}{g^3}\frac{d}{dr}\left(\frac{r\Delta}{(r^2+a^2)^{3/2}}\right) = \frac{\Delta\bigl((r^2+a^2)(3r^2 - 4Mr + a^2) - 3r^2\Delta\bigr)}{(r^2+a^2)^4} = \frac{\Delta\bigl(2Mr^3 + a^2 r^2 - 4Ma^2 r + a^4\bigr)}{(r^2+a^2)^4}.$$
Substituting $(\Delta R')' = -Q R$ from (4.2) yields (4.3)–(4.4). Evaluating at $r = r_+$ ($\Delta = 0$, $\frac{a}{r_+^2+a^2} = \frac{a}{2Mr_+} = \Omega_H$) gives $V_{\mathrm{eff}}(r_+) = \omega^2 - (\omega - m\Omega_H)^2$. Expanding as $r \to \infty$ using $\frac{\Delta r^2}{(r^2+a^2)^2} = 1 - \frac{2M}{r} - \frac{a^2}{r^2} + O(r^{-3})$ yields (4.6).

*Part 2.* By definition of floor, $m_{\mathrm{crit}} = \lfloor \mu/\Omega_H \rfloor + 1 > \mu/\Omega_H$, so for every $m \ge m_{\mathrm{crit}}$, $m\Omega_H > \mu > 0$, hence $\min(\mu, m\Omega_H) = \mu$ and $V_{\mathrm{eff}}(r_+; \mu, m, \ell) = \mu^2 - (m\Omega_H - \mu)^2 < \mu^2$.

*Part 3.* Fix $\ell = m$ and $\omega = \mu$, so $\Lambda_{mm}(\mu) = m(m+1)$. Rewrite (4.4) at $\omega = \mu$ using the exact identity $\Delta - a^2 = r(r - 2M)$ as
$$V_{\mathrm{eff}}(r) - \mu^2 = \frac{m^2 r(r - 2M)}{(r^2+a^2)^2} + \frac{m\bigl(\Delta + 4Ma\mu r\bigr)}{(r^2+a^2)^2} + \left(\frac{\Delta\mu^2(r^2 + a^2)}{(r^2+a^2)^2} - \mu^2\right) + V_{\mathrm{geom}}(r), \tag{4.11}$$
where $V_{\mathrm{geom}}(r) = \frac{\Delta(2Mr^3 + a^2 r^2 - 4Ma^2 r + a^4)}{(r^2+a^2)^4}$. At the barrier radius $r_b = 3M > 2M > r_+$, the leading $m^2$ coefficient is $\frac{3M^2}{(9M^2+a^2)^2} > 0$, the $O(m)$ term is strictly positive (since $\Delta(3M) = 3M^2 + a^2 > 0$ and $4Ma\mu(3M) > 0$), and the $O(1)$ term is independent of $m$. Thus there is an explicit $m_b(M,a,\mu)$ such that $V_{\mathrm{eff}}(3M) - \mu^2 > 0$ for all $m \ge m_b$.

Next, evaluate (4.11) at the Coulombic well radius $r_w = \frac{m(m+1)}{M\mu^2}$. For $m$ large enough that $r_w > 3M$, we have $r_w = \Theta(m^2)$. In (4.11), $\frac{\Delta\mu^2}{r^2+a^2} - \mu^2 = -\frac{2M\mu^2 r}{r^2+a^2} = -\frac{2M\mu^2}{r} + O(r^{-3})$, $\frac{m^2 r(r-2M) + m\Delta}{(r^2+a^2)^2} = \frac{m(m+1)}{r^2} + O(m^2/r^3)$, $\frac{4Ma\mu m r}{(r^2+a^2)^2} = O(m/r^3)$, and $V_{\mathrm{geom}}(r) = O(r^{-3})$. At $r = r_w = \frac{m(m+1)}{M\mu^2}$, the leading two terms equal
$$\frac{m(m+1)}{r_w^2} - \frac{2M\mu^2}{r_w} = -\frac{M^2\mu^4}{m(m+1)} = -\Theta(m^{-2}),$$
which strictly dominates the $O(m^{-4})$ remainder for all $m \ge m_w(M,a,\mu)$. Setting $m_1 = \max(m_{\mathrm{crit}}, m_b, m_w)$ proves $V_{\mathrm{eff}}(r_+) < \mu^2 < V_{\mathrm{eff}}(3M)$ and $V_{\mathrm{eff}}(r_w) < \mu^2$ for all $m \ge m_1$. By the intermediate value theorem, turning points $r_1 \in (r_+, 3M)$ and $r_2 \in (3M, r_w)$ exist.

*Part 4.* From (4.11), for any fixed $\varepsilon > 0$:
- On $[r_+, 2M - \varepsilon]$, $\frac{r(r-2M)}{(r^2+a^2)^2} \le -c_\varepsilon < 0$, so $V_{\mathrm{eff}}(r) - \mu^2 < 0$ for all sufficiently large $m$.
- On $[2M + \varepsilon, 3M]$, $\frac{r(r-2M)}{(r^2+a^2)^2} \ge c'_\varepsilon > 0$, so $V_{\mathrm{eff}}(r) - \mu^2 > 0$ for all sufficiently large $m$.
Setting $r = 2M + \delta$ in (4.11) shows that the inner turning point satisfies $m^2(2M)\delta + O(m) = 0$, hence $r_1(m) = 2M + O(m^{-1})$. For the outer turning point $r_2(m) \to \infty$, setting $r = \frac{m^2}{2M\mu^2}(1 + \eta)$ in (4.6) gives
$$V_{\mathrm{eff}}(r) - \mu^2 = \frac{4M^2\mu^4}{m^2(1+\eta)^2}\bigl(-\eta + O(m^{-1})\bigr),$$
so $r_2(m) = \frac{m^2}{2M\mu^2}(1 + O(m^{-1}))$.

Now split $I_m$ in (4.8) at $r_0^* := 4M$:
1. On $[r_1(m), 4M]$: since $r_1(m) = 2M + O(m^{-1}) > r_+$ is uniformly bounded away from $r_+$, $\frac{r^2+a^2}{\Delta}$ is uniformly bounded on $[r_1(m), 4M]$ and $\sqrt{V_{\mathrm{eff}}(r) - \mu^2} = O(m)$, so $\int_{r_1(m)}^{4M} \sqrt{V_{\mathrm{eff}} - \mu^2}\,\frac{r^2+a^2}{\Delta}\,dr = O(m)$.
2. On $[4M, r_2(m)]$: using (4.11) and $\frac{r^2+a^2}{\Delta} = 1 + O(M/r)$, we have uniformly on $[4M, r_2(m)]$
   $$\sqrt{V_{\mathrm{eff}}(r) - \mu^2}\,\frac{r^2+a^2}{\Delta} = \frac{m}{r}\sqrt{1 - \frac{r}{r_2(m)}}\bigl(1 + O(M/r + m^{-1})\bigr).$$
   Substituting $r = r_2(m) s$ ($s \in [4M/r_2(m), 1]$) and evaluating the elementary integral
   $$\int_\delta^1 \frac{\sqrt{1-s}}{s}\,ds = \ln\left(\frac{1}{\delta}\right) + 2\ln 2 - 2 + O(\delta)$$
   with $\delta = \frac{4M}{r_2(m)} = \frac{8 M^2 \mu^2}{m^2}(1 + O(m^{-1}))$ yields
   $$I_m = m\ln\left(\frac{m^2}{8M^2\mu^2}\right) + O(m) = 2 m \ln m + O(m).$$
Dividing $-2 I_m$ by $m\ln m$ and taking $m \to \infty$ proves (4.10). $\square$

---

## 5. Theorem 4: Closed Exceptional Subspaces in $\mathcal{X}$, Komar Conservation, Linearized Constraint Decoupling, and Baire-Category Obstruction

Let $\mathcal{X}$ be the completely metrizable space of smooth admissible initial data $D = (h, k, \varphi_0, \varphi_1)$ on $\Sigma = \{r \ge r_0\}$ with $(\varphi_0, \varphi_1) = (0, 0)$ on $\{|x| \ge R\}$ and $(h, k)$ coinciding with $P^* g_{M', a'}$ on $\{|x| \ge R\}$ for some $(M', a', P) \in \Lambda$, equipped with the Fréchet topology of uniform convergence of all derivatives on compact subsets of $\Sigma$.

**Theorem 4.** *Define the vacuum subspace $\mathcal{X}_{\mathrm{vac}} := \{D \in \mathcal{X} : \varphi_0 \equiv 0,\; \varphi_1 \equiv 0\}$ and the axisymmetric subspace $\mathcal{X}_{\mathrm{axi}} := \{D \in \mathcal{X} : \mathcal{L}_{\Phi_P} h = 0,\; \mathcal{L}_{\Phi_P} k = 0,\; \Phi_P \varphi_0 = 0,\; \Phi_P \varphi_1 = 0\}$, where $\Phi_P$ is the axial rotational Killing field of the exterior Kerr end $P^* g_{M', a'}$ on $\{|x| \ge R\}$.*

1. *(Closedness.)* Both $\mathcal{X}_{\mathrm{vac}}$ and $\mathcal{X}_{\mathrm{axi}}$ are closed subsets of $\mathcal{X}$.
2. *(Exact Axisymmetric Komar Angular-Momentum Conservation.)* For every $D \in \mathcal{X}_{\mathrm{axi}}$ with exterior Kerr spin $a'(D) \ne 0$, the maximal globally hyperbolic development $(\mathcal{M}(D), g, \varphi)$ remains axisymmetric ($\mathcal{L}_{\Phi_P} g = 0$, $\Phi_P \varphi = 0$), the scalar angular-momentum flux density across every spacelike hypersurface orthogonal to $\Phi_P$ vanishes identically ($T(\Phi_P, n) = (\Phi_P\varphi)(n\varphi) = 0$), and the Komar angular momentum $J_{\mathrm{Komar}}(S) := \frac{1}{16\pi}\int_S \star d\Phi_P^\flat$ is conserved across every pair of homologous axisymmetric 2-spheres $S_1, S_2 \subset \mathcal{M}(D)$ enclosing the black hole, equalling $J(D) = a'(D) M'(D) \ne 0$. Consequently, **no** $D \in \mathcal{X}_{\mathrm{axi}}$ with $a'(D) \ne 0$ can settle down to any Schwarzschild metric $g_{M_f, 0}$.
3. *(Exact Linearized Constraint Decoupling at $D_{M,a}$.)* On $\Sigma$, the Einstein–Klein–Gordon constraint equations are
   $$R(h) + (\operatorname{tr}_h k)^2 - |k|_h^2 = 8\pi\bigl(\varphi_1^2 + |d\varphi_0|_h^2 + \mu^2\varphi_0^2\bigr), \qquad \operatorname{div}_h\bigl(k - (\operatorname{tr}_h k)h\bigr) = 8\pi\varphi_1\,d\varphi_0. \tag{5.1}$$
   Because both right-hand sides are purely quadratic in $(\varphi_0, \varphi_1)$, the linearized constraint equations at any vacuum datum $D = (h, k, 0, 0) \in \mathcal{X}_{\mathrm{vac}}$ (in particular at $D_{M,a}$) decouple completely from the scalar perturbation: for **every** smooth compactly supported pair $(\dot\varphi_0, \dot\varphi_1) \in C^\infty_c(\{r_+ < r < R\})$ (including arbitrary non-axisymmetric modes), the tangent vector $(\dot h, \dot k, \dot\varphi_0, \dot\varphi_1) = (0, 0, \dot\varphi_0, \dot\varphi_1)$ solves the linearized Einstein–Klein–Gordon constraint equations identically.
4. *(Baire-Category Obstruction.)* Because $\mathcal{X}$ is completely metrizable, every non-empty open subset $\mathcal{U} \subset \mathcal{X}$ is a Baire space (no non-empty open subset is meagre). Therefore:
   - No closed nowhere-dense subset of $\mathcal{U}$ (in particular, neither $\mathcal{X}_{\mathrm{vac}} \cap \mathcal{U}$ nor $\mathcal{X}_{\mathrm{axi}} \cap \mathcal{U}$, whenever they have empty interior in $\mathcal{U}$) can disprove the Task.
   - Conversely, if there exists a non-empty open set $\mathcal{V} \subset \mathcal{U}$ whose data all fail to settle down to any Schwarzschild metric, then the failure set is non-meagre in $\mathcal{U}$ and the Task is FALSE.

**Proof.**
*Part 1.* If $D_n = (h_n, k_n, \varphi_{0,n}, \varphi_{1,n}) \to D = (h, k, \varphi_0, \varphi_1)$ in $\mathcal{X}$, then $\varphi_{0,n} \to \varphi_0$ and $\varphi_{1,n} \to \varphi_1$ uniformly on compact subsets of $\Sigma$; thus $\varphi_{0,n} \equiv 0, \varphi_{1,n} \equiv 0$ implies $\varphi_0 \equiv 0, \varphi_1 \equiv 0$, so $\mathcal{X}_{\mathrm{vac}}$ is closed. For $\mathcal{X}_{\mathrm{axi}}$, because $(M'_n, a'_n, P_n)$ lies in the compact set $\Lambda$ and the Kerr metric $P^* g_{M', a'}$ on $\{|x| \ge R\}$ determines $(M', a', P)$ continuously (up to axial rotations commuting with $\Phi_P$), the smooth vector fields $\Phi_{P_n}$ converge smoothly on compact subsets of $\Sigma$ to $\Phi_P$. Uniform convergence of all derivatives of $(h_n, k_n, \varphi_{0,n}, \varphi_{1,n})$ on compact sets therefore preserves $\mathcal{L}_{\Phi_P} h = 0$, $\mathcal{L}_{\Phi_P} k = 0$, $\Phi_P \varphi_0 = 0$, and $\Phi_P \varphi_1 = 0$, so $\mathcal{X}_{\mathrm{axi}}$ is closed.

*Part 2.* By uniqueness of the maximal globally hyperbolic development for the Einstein–Klein–Gordon system, an isometric $S^1$-symmetry of the initial data propagates to a global axial Killing field $\Phi_P$ on $\mathcal{M}(D)$ with $\Phi_P\varphi = 0$. For any Killing field $\Phi_P$, the identity $\nabla^\alpha \nabla_\alpha \Phi_P^\beta = -R^\beta{}_\alpha \Phi_P^\alpha$ implies via Stokes's theorem that on any compact 3-dimensional hypersurface $\Omega$ with boundary $\partial\Omega = S_2 - S_1$,
$$J_{\mathrm{Komar}}(S_2) - J_{\mathrm{Komar}}(S_1) = \frac{1}{8\pi}\int_\Omega R_{\alpha\beta}\Phi_P^\alpha n^\beta\,dV_\Omega = \int_\Omega \left((\Phi_P\varphi)(n\varphi) + \frac{1}{2}\mu^2\varphi^2 g(\Phi_P, n)\right) dV_\Omega.$$
Choosing $\Omega$ to be an axisymmetric hypersurface tangent to $\Phi_P$ (so $g(\Phi_P, n) = 0$ everywhere on $\Omega$), $\Phi_P\varphi = 0$ makes the integrand vanish identically, so $J_{\mathrm{Komar}}(S_2) = J_{\mathrm{Komar}}(S_1) = a'(D) M'(D) \ne 0$ for every axisymmetric 2-sphere $S_2$ homologous to a large Kerr sphere $S_1 \subset \{|x| \ge R\}$. On the other hand, if $D$ settled down to a Schwarzschild metric $g_{M_f, 0}$ with $C^2$ uniform convergence on bounded regions $\{r_+ - \delta < r < \rho\}$, then evaluating $J_{\mathrm{Komar}}$ on a sequence of late-time 2-spheres $S_t$ in the settling-down region would yield $\lim_{t\to\infty} J_{\mathrm{Komar}}(S_t) = J_{\mathrm{Komar}}^{\mathrm{Schw}} = 0$, contradicting $J_{\mathrm{Komar}}(S_t) = a'(D) M'(D) \ne 0$.

*Part 3.* Replacing $(\varphi_0, \varphi_1)$ by $(\varepsilon\dot\varphi_0, \varepsilon\dot\varphi_1)$ in (5.1) multiplies both right-hand sides by $\varepsilon^2$, so $\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0}\bigl[8\pi\varepsilon^2(\dot\varphi_1^2 + |d\dot\varphi_0|_h^2 + \mu^2\dot\varphi_0^2)\bigr] = 0$ and $\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0}\bigl[8\pi\varepsilon^2\dot\varphi_1\,d\dot\varphi_0\bigr] = 0$. Since $(h, k)$ already satisfies the vacuum constraints, $(\dot h, \dot k) = (0, 0)$ trivially solves the linearized left-hand sides.

*Part 4.* Immediate from the Baire Category Theorem on the completely metrizable space $\mathcal{X}$: any open subset $\mathcal{U}$ of a completely metrizable space is completely metrizable, hence a Baire space in which no non-empty open subset $\mathcal{V} \subset \mathcal{U}$ is meagre. $\square$

---

## 6. Theorem 5: Exact Multi-Mode Cascade Threshold Inversion and Late-Time Spin-Down Envelope

**Theorem 5.** *Fix $M > 0$ and $\mu > 0$.*

1. *(Exact Algebraic Threshold Inversion.)* For every integer $m > 2 M \mu$, the unique subextremal Kerr dimensionless spin $\chi_m \in (0, 1)$ at which the superradiant threshold $\Omega_H(M, a_m) = \mu/m$ is reached is given exactly by the rational formula
   $$\chi_m = \frac{4 M \mu m}{m^2 + 4 M^2 \mu^2}, \qquad x_m = 2 M \Omega_H = \frac{2 M \mu}{m} \in (0, 1). \tag{6.1}$$
   The sequence $(\chi_m)_{m > 2M\mu}$ is strictly decreasing ($\chi_{m+1} < \chi_m$), satisfies $0 < \chi_m < \frac{4M\mu}{m}$ with exact deficit $\frac{4M\mu}{m} - \chi_m = \frac{16 M^3 \mu^3}{m(m^2 + 4M^2\mu^2)}$, and converges to $0$ as $m \to \infty$.

2. *(Finite-Mode Truncation Obstruction.)* Any model or truncation that retains only azimuthal modes $1 \le m \le m_{\max}$ ceases superradiant extraction once $\Omega_H$ drops to $\mu/m_{\max}$, leaving a strictly positive residual spin $\chi \ge \chi_{m_{\max}} > 0$. Complete spin-down to Schwarzschild ($\chi = 0$) requires an infinite sequence of modes $m \to \infty$.

3. *(Rigorous Asymptotics of the $m^{-4m}$ Cascade Envelope.)* Let $(t_m)_{m \ge m_0}$ be any sequence of cascade times satisfying $\ln(t_m / M) = 4 m \ln m + O(m)$ as $m \to \infty$ (corresponding to growth rates $\gamma_m = M^{-1} e^{-4m\ln m + O(m)}$ from Theorem 3 / Milestone 1). Then as $m \to \infty$,
   $$m = \frac{\ln(t_m / M)}{4 \ln\ln(t_m / M)}\bigl(1 + o(1)\bigr), \qquad \chi_m = 16\,M\mu\,\frac{\ln\ln(t_m / M)}{\ln(t_m / M)}\bigl(1 + o(1)\bigr). \tag{6.2}$$

**Proof.**
*Part 1.* By Theorem 1(2), $\Omega_H = \frac{x}{2M}$, so $\Omega_H = \frac{\mu}{m}$ is equivalent to $x_m = \frac{2M\mu}{m}$. Since $m > 2M\mu$, $x_m \in (0, 1)$, and substituting into $\chi = \frac{2x}{1+x^2}$ yields (6.1). Strict monotonicity follows from $\frac{d\chi}{dx} = \frac{2(1-x^2)}{(1+x^2)^2} > 0$ and $x_{m+1} < x_m$. Direct subtraction gives $\frac{4M\mu}{m} - \chi_m = \frac{16M^3\mu^3}{m(m^2 + 4M^2\mu^2)} > 0$.

*Part 2.* For any mode $m \le m_{\max}$, once $\Omega_H \le \mu/m_{\max} \le \mu/m$, every bound frequency $\omega \in (\mu - \varepsilon, \mu)$ satisfies $\omega > m\Omega_H$ (for $\varepsilon$ small) or $\omega \ge m\Omega_H$ at the threshold, so no bound mode with $m \le m_{\max}$ can extract energy below $\chi_{m_{\max}} > 0$.

*Part 3.* Set $L_m := \ln(t_m / M) = 4 m \ln m + O(m)$. Taking logarithms gives
$$\ln L_m = \ln(4) + \ln m + \ln\ln m + O\left(\frac{1}{\ln m}\right) = (\ln m)\left(1 + \frac{\ln\ln m + O(1)}{\ln m}\right).$$
Therefore $\ln m = (\ln L_m)(1 + o(1))$, and substituting into $4 m \ln m = L_m(1 + O(1/\ln m))$ gives
$$m = \frac{L_m}{4 \ln m}\bigl(1 + O(1/\ln m)\bigr) = \frac{L_m}{4 \ln L_m}\bigl(1 + o(1)\bigr).$$
Substituting this into $\chi_m = \frac{4M\mu}{m}(1 + O(m^{-2}))$ yields
$$\chi_m = 4M\mu \cdot \frac{4\ln L_m}{L_m}\bigl(1 + o(1)\bigr) = 16\,M\mu\,\frac{\ln\ln(t_m/M)}{\ln(t_m/M)}\bigl(1 + o(1)\bigr). \quad \square$$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for PC-90852

To isolate the exact remaining open mathematical gap between our unconditional Theorems 1–5 and the full PC-90852 Task (plus Milestones 1–2), we state two explicit open hypotheses:

- **Hypothesis (H1) [Linear Spectral Realization of Milestone 1]:** For every $M > 0$, $0 < |a| < M$, and $\mu > 0$, there exists $m_0$ such that for every integer $m \ge m_0$ (with $\operatorname{sgn}(m) = \operatorname{sgn}(a)$), the two-turning-point trapping well of Theorem 3 supports a genuine smooth finite-energy exponentially growing mode $e^{-i\omega_m t + im\phi} u_m(r,\theta)$ ($\operatorname{Im}\omega_m > 0$) whose supremum growth rate $\gamma_m$ matches the rigorous WKB barrier opacity of Theorem 3(4): $\lim_{m\to\infty} \frac{\ln(M\gamma_m)}{m\ln m} = -4$.
- **Hypothesis (H2) [Nonlinear Global Regularity and Horizon-Area Exhaustion]:** For every $(M, a, \mu, r_0, R, \Lambda)$, there exists an open neighbourhood $\mathcal{U} \subset \mathcal{X}$ of $D_{M,a}$ and a meagre set $\mathcal{E} \subset \mathcal{U}$ (containing $(\mathcal{X}_{\mathrm{vac}} \cup \mathcal{X}_{\mathrm{axi}}) \cap \mathcal{U}$) such that for every $D \in \mathcal{U} \setminus \mathcal{E}$, the development $\mathcal{M}(D)$ settles down to some subextremal Kerr metric $g_{M_f, a_f}$ with future-complete event horizon obeying Hawking's area law $A(M_f, a_f) \ge A(M'(D), a'(D)) - \varepsilon(\mathcal{U})$, mass bound $M_f \le M'(D) + \varepsilon(\mathcal{U})$, and asymptotic exhaustion of the superradiant spin budget ($\Omega_H(M_f, a_f) = 0$).

**Theorem 6 (Exact Conditional Reduction).**
1. *(Reduction of the Full Task.)* Suppose **(H2)** holds with $\mathcal{U}$ chosen sufficiently small that $\varepsilon(\mathcal{U})$ preserves $M_{\mathrm{irr}}(M'(D), a'(D)) - \varepsilon(\mathcal{U}) > M/2$ (which is automatic for small $\mathcal{U}$ by Theorem 1(3), since $M_{\mathrm{irr}}(M, a) > \frac{M}{\sqrt{2}} > \frac{7}{10}M > \frac{M}{2}$). Then every $D \in \mathcal{U} \setminus \mathcal{E}$ settles down to a Schwarzschild metric $g_{M_f, 0}$ with $M_f > M/2$, proving the full **Task** of PC-90852.
2. *(Dichotomy for Milestone 2.)* Suppose **(H1)** holds, and suppose further that any subextremal rotating Kerr metric $g_{M_f, a_f}$ ($0 < |a_f| < M_f$) possessing a linear exponentially growing mode of finite energy is nonlinearly unstable in the sense that the set of data in $\mathcal{U}$ settling down to any rotating Kerr metric $g_{M_f, a_f}$ ($0 < |a_f| < M_f$) is meagre. Then **Milestone 2** holds, reducing the full PC-90852 Task strictly to the dichotomy between global regular settling down to Schwarzschild (**Task = TRUE**) and generic non-settling / gravitational-wave-stalled or singular dynamics (**Task = FALSE**, as conjectured in Eperon–Ganchev–Santos [6]).

**Proof.**
*Part 1.* Under **(H2)**, $\Omega_H(M_f, a_f) = 0$ forces $a_f = 0$ by Theorem 1(2) ($\Omega_H = x_f / (2M_f) = 0 \iff x_f = 0 \iff a_f = 0$). Thus $g_{M_f, a_f} = g_{M_f, 0}$ is Schwarzschild. By Theorem 1(3), $M_{\mathrm{irr}}(M, a) = \frac{M}{\sqrt{1+x^2}} > \frac{M}{\sqrt{2}} > \frac{7}{10}M$. Choosing $\mathcal{U}$ small enough that $M_{\mathrm{irr}}(M'(D), a'(D)) - \varepsilon(\mathcal{U}) > \frac{1}{2}M$ yields $M_f > M/2$, fulfilling every requirement of the PC-90852 settling-down definition for all $D \in \mathcal{U} \setminus \mathcal{E}$.

*Part 2.* Under **(H1)** and the stated nonlinear instability transfer, the set $\mathcal{S}_{\mathrm{rot}} \subset \mathcal{U}$ of data settling down to a rotating Kerr metric $g_{M_f, a_f}$ ($0 < |a_f| < M_f$) is meagre, which is precisely **Milestone 2**. Since $\mathcal{U}$ is partitioned into $\mathcal{S}_{\mathrm{Schw}}$, $\mathcal{S}_{\mathrm{rot}}$, and $\mathcal{S}_{\mathrm{non}}$ (data that do not settle down to any subextremal Kerr metric), and $\mathcal{S}_{\mathrm{rot}}$ is meagre, the complement $\mathcal{U} \setminus \mathcal{S}_{\mathrm{Schw}} = \mathcal{S}_{\mathrm{rot}} \cup \mathcal{S}_{\mathrm{non}}$ is meagre if and only if $\mathcal{S}_{\mathrm{non}}$ is meagre. $\square$

---

## 8. Exact Pure-Rational Verification Certificate

The standalone zero-dependency Python script `verify_certificate.py` verifies all algebraic identities, thermodynamic bounds, horizon flux laws, real-vs.-complex harmonic amplitudes, Boyer–Lindquist separation identities, universal superradiant thresholds, two-turning-point trapping-well certificates across six $(M, a, \mu)$ regimes, WKB turning-point bracketing, linearized constraint decoupling, axisymmetric Komar conservation, and multi-mode cascade inversions in pure rational arithmetic (`fractions.Fraction`, zero floats, zero `math` imports). Running `python3 -I -B verify_certificate.py` passes **16/16 positive checks** and **12/12 negative controls** (`ALL_CHECKS_PASSED`), and running with `-O` (`python3 -O -I -B verify_certificate.py`) exits cleanly with status code `2`.
