# Proofs for PC-90855 (revision 3): Structural Dissipation Ceilings, Invariant Subspaces, Uniform Short-Time Regularity, and Four-Field Strain Barriers in 2D Resistive MHD

## 0. Setup and Exact PDE System

Let $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ with Lebesgue measure $dx$, $L^2(\mathbb{T}^2)$ inner product $\langle f, g \rangle = \int_{\mathbb{T}^2} f \cdot g \, dx$, and norm $\|f\| = \|f\|_{L^2(\mathbb{T}^2)}$. For $\eta > 0$, consider the unforced two-dimensional incompressible resistive magnetohydrodynamic (MHD) system with equal viscosity and resistivity ($\nu = \eta > 0$):
$$
\partial_t u + (u \cdot \nabla) u - (b \cdot \nabla) b + \nabla p = \eta \Delta u, \qquad
\partial_t b + (u \cdot \nabla) b - (b \cdot \nabla) u = \eta \Delta b, \qquad
\nabla \cdot u = \nabla \cdot b = 0,
$$
with initial data $(u_0, b_0) \in \mathcal{D}$ (real, $C^\infty(\mathbb{T}^2)$, divergence-free, zero spatial mean, independent of $\eta$). By Sermange and Temam (1983), for every $\eta > 0$ and $(u_0, b_0) \in \mathcal{D}$ there exists a unique global smooth solution $(u^\eta, b^\eta)$ on $[0, \infty) \times \mathbb{T}^2$ with zero spatial mean for all $t \ge 0$.

Define:
- Scalar vorticity $\omega = \partial_1 u_2 - \partial_2 u_1$ and current density $j = \partial_1 b_2 - \partial_2 b_1$.
- Zero-mean streamfunction $\psi$ and magnetic potential $a$ via $u = \nabla^\perp \psi = (\partial_2 \psi, -\partial_1 \psi)$ and $b = \nabla^\perp a = (\partial_2 a, -\partial_1 a)$, so that $\omega = -\Delta \psi$ and $j = -\Delta a$.
- Elsässer variables $z^\pm = u \pm b$ and Elsässer vorticities $\omega^\pm = \nabla^\perp \cdot z^\pm = \omega \pm j$.
- Symmetric rate-of-strain tensors $S(v)_{ij} = \frac{1}{2}(\partial_i v_j + \partial_j v_i)$ for $v \in \{u, b, z^+, z^-\}$; since $\nabla \cdot v = 0$, $S_{22} = -S_{11}$ and the Frobenius norm satisfies $|S(v)|^2 = 2(S_{11}^2 + S_{12}^2)$.
- Total energy $E(t) = \frac{1}{2}(\|u(t)\|^2 + \|b(t)\|^2)$, Elsässer energies $E^\pm(t) = \frac{1}{2}\|z^\pm(t)\|^2$, cross-helicity $H_c(t) = \langle u(t), b(t) \rangle$, mean-square magnetic potential $H_a(t) = \frac{1}{2}\|a(t)\|^2$, enstrophy-plus-current-density $H(t) = \frac{1}{2}(\|\omega(t)\|^2 + \|j(t)\|^2)$, second-order dissipation $K(t) = \|\nabla \omega(t)\|^2 + \|\nabla j(t)\|^2$, and $\dot{H}^3$ energy $Z(t) = \frac{1}{2}(\|\nabla \Delta u(t)\|^2 + \|\nabla \Delta b(t)\|^2)$.
- Cumulative heat loss up to time $T \ge 0$:
$$
D_\eta(T) := E(0) - E^\eta(T) = \eta \int_0^T \left(\|\omega^\eta(t)\|^2 + \|j^\eta(t)\|^2\right) dt = 2\eta \int_0^T H^\eta(t) \, dt.
$$

For every zero-mean $f \in C^\infty(\mathbb{T}^2)$ with Fourier series $f(x) = \sum_{k \in \mathbb{Z}^2 \setminus \{0\}} \hat{f}(k) e^{i k \cdot x}$, Plancherel's identity gives $\|f\|^2 = 4\pi^2 \sum_{k \ne 0} |\hat{f}(k)|^2$ and $\|\nabla f\|^2 = 4\pi^2 \sum_{k \ne 0} |k|^2 |\hat{f}(k)|^2 \ge \|f\|^2$ (Poincaré inequality on $\mathbb{T}^2$, since $|k|^2 \ge 1$ for all $k \in \mathbb{Z}^2 \setminus \{0\}$). For any zero-mean divergence-free vector field $v$, $\|\nabla v\|^2 = \|\nabla^\perp \cdot v\|^2$ and $\|S(v)\|^2 = \frac{1}{2}\|\nabla v\|^2$ (since $\int_{\mathbb{T}^2} (\partial_1 v_1 \partial_2 v_2 - \partial_1 v_2 \partial_2 v_1) \, dx = 0$ by integration by parts).

---

## Lemma 1 (Elementary Periodic 2D Ladyzhenskaya Inequality with Explicit Constant $C_L = 7/9$)

**Statement.** For every real-valued zero-mean $f \in H^1(\mathbb{T}^2)$,
$$
\|f\|_{L^4(\mathbb{T}^2)}^4 \le \frac{7}{9} \|f\|_{L^2(\mathbb{T}^2)}^2 \|\nabla f\|_{L^2(\mathbb{T}^2)}^2.
$$

**Proof.** By density it suffices to take $f \in C^\infty(\mathbb{T}^2)$ with $\int_{\mathbb{T}^2} f = 0$. Fix $x_1 \in [0, 2\pi]$ and set $g(x_2) = f(x_1, x_2)$. Choose $y_2 \in [0, 2\pi]$ minimizing $g^2$, so $g(y_2)^2 \le \frac{1}{2\pi}\int_0^{2\pi} g(s)^2 \, ds$. For any $x_2 \in [0, 2\pi]$, the two complementary arcs $\gamma_+, \gamma_-$ of $\mathbb{T}$ connecting $y_2$ to $x_2$ satisfy
$$
g(x_2)^2 - g(y_2)^2 = \int_{\gamma_+} 2 g(s) g'(s) \, ds = -\int_{\gamma_-} 2 g(s) g'(s) \, ds.
$$
Averaging the magnitudes of these two identities yields
$$
g(x_2)^2 \le g(y_2)^2 + \int_0^{2\pi} |g(s) g'(s)| \, ds \le \frac{1}{2\pi}\int_0^{2\pi} f(x_1, s)^2 \, ds + \int_0^{2\pi} |f(x_1, s)\partial_2 f(x_1, s)| \, ds.
$$
Taking the maximum over $x_2$, integrating over $x_1 \in [0, 2\pi]$, and applying Cauchy--Schwarz in $L^2(\mathbb{T}^2)$ gives
$$
\int_0^{2\pi} \max_{x_2} f(x_1, x_2)^2 \, dx_1 \le \frac{1}{2\pi}\|f\|^2 + \|f\|\|\partial_2 f\|.
$$
Symmetrically,
$$
\int_0^{2\pi} \max_{x_1} f(x_1, x_2)^2 \, dx_2 \le \frac{1}{2\pi}\|f\|^2 + \|f\|\|\partial_1 f\|.
$$
Therefore,
$$
\|f\|_{L^4}^4 = \int_{\mathbb{T}^2} f(x_1, x_2)^4 \, dx_1 dx_2 \le \left(\int_0^{2\pi} \max_{x_2} f^2 \, dx_1\right)\left(\int_0^{2\pi} \max_{x_1} f^2 \, dx_2\right)
\le \|f\|^2 \left(\frac{1}{2\pi}\|f\| + \|\partial_2 f\|\right)\left(\frac{1}{2\pi}\|f\| + \|\partial_1 f\|\right).
$$
Since $\|f\| \le \|\nabla f\|$ (Poincaré), $\|\partial_1 f\|\|\partial_2 f\| \le \frac{1}{2}\|\nabla f\|^2$, and $\|\partial_1 f\| + \|\partial_2 f\| \le \sqrt{2}\|\nabla f\|$, expanding the product gives
$$
\|f\|_{L^4}^4 \le \left(\frac{1}{4\pi^2} + \frac{\sqrt{2}}{2\pi} + \frac{1}{2}\right)\|f\|^2 \|\nabla f\|^2.
$$
Using the elementary bounds $\pi > 3$ and $\sqrt{2} < 3/2$, we obtain
$$
\frac{1}{4\pi^2} + \frac{\sqrt{2}}{2\pi} + \frac{1}{2} < \frac{1}{36} + \frac{3}{12} + \frac{1}{2} = \frac{28}{36} = \frac{7}{9}. \qquad \square
$$


## 0.1 Relation to the Remarks of the problem statement #7071 and to earlier work (revisions 2 and 3)

Several headline statements below restate or follow from the Remarks of the problem statement (issue #7071):
- the Orszag--Tang ceiling $7/12$ of Theorem 1(4) is exactly the magnetic floor $\frac{1}{2}\|a_0\|^2$ of **Remark 3** ($E_{\mathrm{OT}}(0) = 3\pi^2$, $\frac{1}{2}\|a_0\|^2 = \frac{5}{4}\pi^2$); for this datum the Ladyzhenskaya term of Theorem 1(3) does not improve it (negative control Neg 03);
- the cases $b_0 = 0$ and $u_0 = \pm b_0$ of Theorem 2(1)--(2) are **Remark 2**;
- short-time no-loss already follows from **Remark 1** together with local existence of smooth solutions of ideal 2D MHD. Theorem 3(3) adds an explicit $\eta$-independent time $T_3 = 2/(15 Z(0)^{1/2})$ and quantitative bounds on $[0, T_3)$; it does not prove Milestone 3, which requires every finite $T$.

Revision 3 completes this credit:
- the lower bound $D_\eta(T) \ge E(0)(1 - e^{-2\eta T})$ of Theorem 1(1) is the **Best known result** of #7071 ($E(t) \le E(0)e^{-2\eta t}$ by the Poincaré inequality);
- the $L^p$ estimate of Theorem 1(2) is **Remark 3** of #7071 with $f(s) = |s|^p$, with the same constant $2p(p-1)\|a_0\|_{L^\infty}^{p-2}E(0)\eta T$ (since $f''(s) = p(p-1)|s|^{p-2}$); writing the loss as an exact integral is the same computation;
- the $\|a_0\|^2$ term of the ceiling in Theorem 1(3), including its explicit finite-$\eta$ form $\|a_0\|^2 - 4\eta T E(0)$, follows from Remark 3 (with $f(s) = s^2$) and the Poincaré inequality; the finite-$\eta$ form of the Ladyzhenskaya term uses Remark 3 with $f(s) = s^4$;
- the vorticity and current-density equations behind the $H^1$ identity of Theorem 3(1) are classical; see for example C. Cao and J. Wu, arXiv:0901.2908, Eqs. (16)--(17) (stated there with anisotropic dissipation on $\mathbb{R}^2$; the nonlinear terms are the same), where the same $L^2$ computation follows. Our only addition in Theorem 3(1) is writing the source term as the strain determinant $Q(z^-, z^+)$ in Elsässer form, which Theorem 4 uses.

What goes beyond the Remarks and the cited work: the Ladyzhenskaya term of Theorem 1(3) (Lemma 1 with the explicit constant $C_L = 7/9$, combined with Remark 3 for $f(s) = s^4$), which is strictly better than Remark 3's floor on the $N = 5$ witness of Theorem 1(4); the invariant subspaces (3) and (4) of Theorem 2 with their exact solutions; the strain-determinant form of Theorem 3(1), the inequalities of Theorem 3(2) and the explicit horizon $T_3$; the strain-rate barrier of Theorem 4; and the algebraic certificates of Theorem 5. Theorem 6 of the first version is withdrawn (Section "Theorem 6").

---

## Theorem 1 (Exact Elsässer--Casimir Dissipation Architecture and Dual Dissipation Ceilings)

**Statement.** For every $(u_0, b_0) \in \mathcal{D}$, every $\eta > 0$, and every $T \ge 0$:

1. *(Elsässer energy and cross-helicity laws)* The Elsässer energies $E^\pm(t)$ are individually non-increasing with
   $$
   D_\eta^\pm(T) := E^\pm(0) - E^\pm(T) = \eta \int_0^T \|\omega^\pm(t)\|^2 \, dt \ge 0, \qquad D_\eta(T) = \frac{1}{2}\left(D_\eta^+(T) + D_\eta^-(T)\right),
   $$
   the cross-helicity change obeys $|H_c(T) - H_c(0)| \le D_\eta(T)$, and the total heat loss satisfies the universal Poincaré lower bound (this bound is the Best known result of #7071)
   $$
   D_\eta(T) \ge E(0)\left(1 - e^{-2\eta T}\right).
   $$
2. *($L^p$ magnetic-potential dissipation; Remark 3 of #7071 with $f(s) = |s|^p$, same constant)* For every $p \in [2, \infty)$, $\|a(t)\|_{L^\infty} \le \|a_0\|_{L^\infty}$ and
   $$
   0 \le \|a_0\|_{L^p}^p - \|a(T)\|_{L^p}^p = p(p-1)\eta \int_0^T \int_{\mathbb{T}^2} |a|^{p-2} |b|^2 \, dx \, dt \le 2p(p-1)\|a_0\|_{L^\infty}^{p-2} E(0) \eta T.
   $$
3. *(Dual dissipation ceiling; the first entry follows from Remark 3 of #7071 and Poincaré, the second adds Lemma 1)* If $a_0 \not\equiv 0$, then for every $T \ge 0$ and $\eta > 0$,
   $$
   D_\eta(T) \le E(0) - \frac{1}{2}\max\!\left(\|a_0\|^2 - 4\eta T E(0), \; \frac{9}{7}\frac{\|a_0\|_{L^4}^4 - 24\|a_0\|_{L^\infty}^2 E(0)\eta T}{\|a_0\|^2}, \; 0\right).
   $$
   In particular, for every $\varepsilon \in (0, 1)$,
   $$
   \limsup_{\eta \to 0^+} D_\eta(\eta^{-\varepsilon}) \le E(0) - \frac{1}{2}\max\!\left(\|a_0\|^2, \; \frac{9}{7}\frac{\|a_0\|_{L^4}^4}{\|a_0\|^2}\right).
   $$
4. *(Orszag--Tang exact ceiling and strict improvement over Poincaré)*
   - For the Orszag--Tang vortex $a_0 = -\cos x_1 + \frac{1}{2}\cos(2x_2)$, $\psi_0 = \sin x_1 \sin x_2$ (Beyond (a) of PC-90855), $E_{\mathrm{OT}}(0) = 3\pi^2$, $\|a_0\|^2 = \frac{5}{2}\pi^2$, $H_{c,\mathrm{OT}}(0) = 0$, $H_{\mathrm{OT}}(0) = 7\pi^2$, and for every $\varepsilon \in (0, 1)$,
     $$
     \limsup_{\eta \to 0^+} \frac{D_\eta(\eta^{-\varepsilon})}{E_{\mathrm{OT}}(0)} \le \frac{7}{12}.
     $$
   - For the peaked zero-mean potential $a_0(x_1, x_2) = \sum_{m=1}^5 \sum_{n=1}^5 \cos(m x_1)\cos(n x_2)$, the Ladyzhenskaya floor equals $\frac{31329}{112} > \frac{12100}{49} > 25\pi^2 = \|a_0\|^2$, strictly improving the Poincaré magnetic-energy floor of Remark 3.

**Proof.**
*(1)* Adding and subtracting the $u$- and $b$-equations with $\nu = \eta$ gives
$$
\partial_t z^\pm + (z^\mp \cdot \nabla) z^\pm + \nabla p = \eta \Delta z^\pm, \qquad \nabla \cdot z^\pm = 0.
$$
Taking the $L^2$ inner product with $z^\pm$, both the transport term $\langle (z^\mp \cdot \nabla) z^\pm, z^\pm \rangle = 0$ and the pressure term $\langle \nabla p, z^\pm \rangle = 0$ vanish by incompressibility, leaving
$$
\frac{d}{dt} E^\pm(t) = -\eta \|\nabla z^\pm(t)\|^2 = -\eta \|\omega^\pm(t)\|^2 \le 0.
$$
Integrating on $[0, T]$ gives $D_\eta^\pm(T) \ge 0$. Since $E(t) = \frac{1}{2}(E^+(t) + E^-(t))$ and $H_c(t) = \frac{1}{2}(E^+(t) - E^-(t))$, we get $D_\eta(T) = \frac{1}{2}(D_\eta^+(T) + D_\eta^-(T))$ and
$$
|H_c(T) - H_c(0)| = \frac{1}{2}|D_\eta^-(T) - D_\eta^+(T)| \le \frac{1}{2}(D_\eta^+(T) + D_\eta^-(T)) = D_\eta(T).
$$
By the Poincaré inequality, $\|\omega\|^2 + \|j\|^2 = \|\nabla u\|^2 + \|\nabla b\|^2 \ge \|u\|^2 + \|b\|^2 = 2E(t)$, so $\frac{d}{dt}E(t) \le -2\eta E(t)$, giving $E(T) \le E(0)e^{-2\eta T}$ and $D_\eta(T) \ge E(0)(1 - e^{-2\eta T})$.

*(2)* Because $b = \nabla^\perp a$, the induction equation $\partial_t b + \nabla^\perp(u \cdot \nabla a) = \eta \Delta b$ integrates (with zero spatial mean) to the exact advection-diffusion equation
$$
\partial_t a + u \cdot \nabla a = \eta \Delta a.
$$
By the parabolic maximum principle, $\|a(t)\|_{L^\infty} \le \|a_0\|_{L^\infty}$ for all $t \ge 0$. Multiplying by $p |a|^{p-2} a$ ($p \ge 2$) and integrating over $\mathbb{T}^2$ (the advection term $\int u \cdot \nabla(|a|^p) \, dx = 0$ vanishes since $\nabla \cdot u = 0$) yields
$$
\frac{d}{dt}\|a(t)\|_{L^p}^p = -p(p-1)\eta \int_{\mathbb{T}^2} |a|^{p-2} |\nabla a|^2 \, dx = -p(p-1)\eta \int_{\mathbb{T}^2} |a|^{p-2} |b|^2 \, dx \le 0.
$$
Integrating on $[0, T]$ and using $|a(x,t)|^{p-2} \le \|a_0\|_{L^\infty}^{p-2}$ and $\|b(t)\|^2 \le 2E(t) \le 2E(0)$ yields part (2).

*(3)* Since $E(T) \ge \frac{1}{2}\|b(T)\|^2 = \frac{1}{2}\|\nabla a(T)\|^2$, we bound $\|\nabla a(T)\|^2$ from below in two ways:
- By Poincaré and part (2) with $p = 2$: $\|\nabla a(T)\|^2 \ge \|a(T)\|^2 \ge \|a_0\|^2 - 4\eta T E(0)$.
- By Lemma 1, monotonicity $\|a(T)\|^2 \le \|a_0\|^2$, and part (2) with $p = 4$ ($2p(p-1) = 24$):
  $$
  \|\nabla a(T)\|^2 \ge \frac{9}{7}\frac{\|a(T)\|_{L^4}^4}{\|a(T)\|^2} \ge \frac{9}{7}\frac{\|a_0\|_{L^4}^4 - 24\|a_0\|_{L^\infty}^2 E(0)\eta T}{\|a_0\|^2}.
  $$
Taking the maximum with $0$ and subtracting from $E(0)$ yields the dual ceiling. Setting $T = \eta^{-\varepsilon}$ ($0 < \varepsilon < 1$) sends $\eta T = \eta^{1-\varepsilon} \to 0$, giving the $\limsup$ bound.

*(4)* For Orszag--Tang, exact Fourier Parseval sums give $\frac{1}{4\pi^2}\|a_0\|^2 = \frac{1}{2} + \frac{1}{8} = \frac{5}{8}$, $\frac{1}{4\pi^2}\|b_0\|^2 = \frac{1}{2} + \frac{4}{8} = 1$, $\frac{1}{4\pi^2}\|u_0\|^2 = \frac{1}{2}$, so $E_{\mathrm{OT}}(0) = 3\pi^2$, $\|a_0\|^2 = \frac{5}{2}\pi^2$, and $1 - \frac{\frac{1}{2}\|a_0\|^2}{E_{\mathrm{OT}}(0)} = 1 - \frac{5/4}{3} = \frac{7}{12}$. For $a_0(x_1, x_2) = \sum_{m=1}^5 \sum_{n=1}^5 \cos(m x_1)\cos(n x_2)$, exact convolution in Fourier space gives $\frac{1}{4\pi^2}\|a_0\|^2 = \frac{25}{4}$ and $\frac{1}{4\pi^2}\|a_0\|_{L^4}^4 = \frac{87025}{64}$. Hence $\frac{9}{7}\frac{\|a_0\|_{L^4}^4}{\|a_0\|^2} = \frac{31329}{112}$, whereas $\pi < \frac{22}{7}$ gives $\|a_0\|^2 = 25\pi^2 < \frac{12100}{49}$, and $31329 \cdot 49 = 1535121 > 1355200 = 12100 \cdot 112$. $\square$

---

## Theorem 2 (Four Exact Closed Invariant Subspaces — Complete Absence of Fast Energy Loss)

**Statement.** The following four subsets of $\mathcal{D}$ are closed invariant subspaces of the 2D resistive MHD system for every $\eta > 0$, and on every one of them the heat loss satisfies $D_\eta(T) \le C(u_0, b_0)\,\eta T$, so $\lim_{\eta \to 0^+} D_\eta(\eta^{-\varepsilon}) = 0$ for every $\varepsilon \in (0, 1)$ (ruling out both the Task and Milestone 1):

1. *(Pure-Elsässer / Alfvénic subspace)* $u_0 = \sigma b_0$ with $\sigma \in \{+1, -1\}$: the exact solution is $u(t) = \sigma b(t) = e^{\eta t \Delta} u_0$, $p \equiv 0$, with $D_\eta(T) \le \eta T(\|\omega_0\|^2 + \|j_0\|^2)$.
2. *(Hydrodynamic subspace)* $b_0 \equiv 0$: $b(t) \equiv 0$ for all $t \ge 0$, $\|\omega(t)\| \le \|\omega_0\|$, and $D_\eta(T) \le \eta T \|\omega_0\|^2$.
3. *(1D directional-shear subspace)* $(u_0, b_0)$ depending only on $k_0 \cdot x$ for a nonzero lattice vector $k_0 \in \mathbb{Z}^2 \setminus \{0\}$: the exact solution is $u(t) = e^{\eta t \Delta} u_0$, $b(t) = e^{\eta t \Delta} b_0$, $p \equiv 0$, with $D_\eta(T) \le \eta T(\|\omega_0\|^2 + \|j_0\|^2)$.
4. *(Proportional single-shell cellular eigenmode / Taylor--MHD subspace)* $u_0 = \alpha b_0$ for ANY real constant $\alpha \in \mathbb{R}$, with $-\Delta a_0 = \Lambda a_0$ for a single Laplacian eigenvalue $\Lambda = m^2 + n^2 \in \mathbb{Z}_{>0}$: the exact global nonlinear solution is
   $$
   u(x, t) = \alpha e^{-\eta \Lambda t} b_0(x), \qquad b(x, t) = e^{-\eta \Lambda t} b_0(x),
   $$
   with exact pressure
   $$
   p(x, t) = (1 - \alpha^2) e^{-2\eta \Lambda t} \left(\frac{1}{2}|b_0(x)|^2 + \frac{\Lambda}{2} a_0(x)^2 - \frac{1}{4\pi^2}\int_{\mathbb{T}^2} \left(\frac{1}{2}|b_0|^2 + \frac{\Lambda}{2} a_0^2\right) dx\right),
   $$
   and exact heat loss
   $$
   D_\eta(T) = E(0)\left(1 - e^{-2\eta \Lambda T}\right) \le 2 \Lambda E(0) \eta T.
   $$

**Proof.**
*(1)* If $u_0 = \sigma b_0$ ($\sigma = \pm 1$), then $z_0^{-\sigma} = 0$, so $z^{-\sigma}(t) \equiv 0$ by Theorem 1(1). Thus $\partial_t z^\sigma + \nabla p = \eta \Delta z^\sigma$ with $\nabla \cdot z^\sigma = 0$, whence $\Delta p = 0$, $p \equiv 0$, and $z^\sigma(t) = e^{\eta t \Delta} z_0^\sigma$. Since $\|\omega^\sigma(t)\| \le \|\omega_0^\sigma\|$, $D_\eta(T) = \frac{1}{2}\eta \int_0^T \|\omega^\sigma(t)\|^2 dt \le \eta T(\|\omega_0\|^2 + \|j_0\|^2)$.

*(2)* If $b_0 \equiv 0$, uniqueness gives $b(t) \equiv 0$, reducing to 2D Navier--Stokes $\partial_t \omega + (u \cdot \nabla)\omega = \eta \Delta \omega$, so $\frac{d}{dt}\|\omega\|^2 = -2\eta \|\nabla \omega\|^2 \le 0$, $\|\omega(t)\| \le \|\omega_0\|$, and $D_\eta(T) \le \eta T \|\omega_0\|^2$.

*(3)* If $u_0(x) = U_0(k_0 \cdot x) v$ and $b_0(x) = B_0(k_0 \cdot x) w$ with zero mean and $\nabla \cdot u_0 = \nabla \cdot b_0 = 0$, then $k_0 \cdot v = k_0 \cdot w = 0$, so both fields are parallel to $k_0^\perp$. For any two fields $f, g$ depending only on $k_0 \cdot x$ and parallel to $k_0^\perp$, $(f \cdot \nabla) g = (f \cdot k_0) g' = 0$ identically. Hence the heat-equation evolutions $u(t) = e^{\eta t \Delta} u_0$, $b(t) = e^{\eta t \Delta} b_0$, $p \equiv 0$ solve the full MHD system exactly, and $\|\omega(t)\|^2 + \|j(t)\|^2 \le \|\omega_0\|^2 + \|j_0\|^2$.

*(4)* Let $b_0 = (\partial_2 a_0, -\partial_1 a_0)$ with $j_0 = -\Delta a_0 = \Lambda a_0$. Direct differentiation gives the exact 2D vector identity
$$
((b_0 \cdot \nabla) b_0)_1 = \partial_1\!\left(\frac{1}{2}|b_0|^2\right) - b_{0,2}(\partial_1 b_{0,2} - \partial_2 b_{0,1}) = \partial_1\!\left(\frac{1}{2}|b_0|^2\right) + j_0 \partial_1 a_0,
$$
$$
((b_0 \cdot \nabla) b_0)_2 = \partial_2\!\left(\frac{1}{2}|b_0|^2\right) + b_{0,1}(\partial_1 b_{0,2} - \partial_2 b_{0,1}) = \partial_2\!\left(\frac{1}{2}|b_0|^2\right) + j_0 \partial_2 a_0.
$$
Since $j_0 = \Lambda a_0$, $j_0 \nabla a_0 = \nabla\left(\frac{\Lambda}{2} a_0^2\right)$, so $(b_0 \cdot \nabla) b_0 = \nabla\left(\frac{1}{2}|b_0|^2 + \frac{\Lambda}{2} a_0^2\right)$. Substituting $u = \alpha e^{-\eta\Lambda t} b_0$ and $b = e^{-\eta\Lambda t} b_0$:
- $\partial_t b - \eta \Delta b = (-\eta\Lambda + \eta\Lambda) b = 0$ and $(u \cdot \nabla) b - (b \cdot \nabla) u = \alpha e^{-2\eta\Lambda t}[(b_0 \cdot \nabla)b_0 - (b_0 \cdot \nabla)b_0] = 0$.
- $\partial_t u - \eta \Delta u = 0$ and $(u \cdot \nabla) u - (b \cdot \nabla) b + \nabla p = (\alpha^2 - 1)e^{-2\eta\Lambda t}(b_0 \cdot \nabla)b_0 + \nabla p = 0$ identically.
By uniqueness of smooth solutions, this is the unique solution, and $E(T) = e^{-2\eta\Lambda T} E(0)$, giving $D_\eta(T) = E(0)(1 - e^{-2\eta\Lambda T}) \le 2\Lambda E(0)\eta T$. $\square$

*Remark.* Subspace (4) includes genuine 2D X-point cellular magnetic topologies such as $a_0 = \cos x_1 \cos x_2$ ($\Lambda = 2$) with arbitrary kinetic-to-magnetic ratio $\alpha^2 \in [0, \infty)$, proving that 2D X-point geometry and non-equipartition ($\alpha \ne \pm 1$) alone do not trigger fast dissipation.

---

## Lemma 2 (Elementary Periodic 2D $\dot{H}^2 \hookrightarrow L^\infty$ Bound)

**Statement.** For every real-valued zero-mean $f \in H^2(\mathbb{T}^2)$,
$$
\|f\|_{L^\infty(\mathbb{T}^2)} \le \frac{1}{2}\|\Delta f\|_{L^2(\mathbb{T}^2)}.
$$

**Proof.** Let $S_4 := \sum_{k \in \mathbb{Z}^2 \setminus \{0\}} |k|^{-4}$. Split $\mathbb{Z}^2 \setminus \{0\}$ into the four coordinate half-axes and the four open quadrants:
- Axes: $4 \sum_{n=1}^\infty n^{-4} \le 4\left(1 + \frac{1}{16} + \int_2^\infty x^{-4}\,dx\right) = 4\left(1 + \frac{1}{16} + \frac{1}{24}\right) = \frac{53}{12}$.
- Quadrants: using $(m^2 + n^2)^2 \ge 4 m^2 n^2$,
  $$
  4 \sum_{m=1}^\infty \sum_{n=1}^\infty \frac{1}{(m^2 + n^2)^2} \le \left(\sum_{m=1}^\infty \frac{1}{m^2}\right)^2 \le \left(1 + \frac{1}{4} + \int_2^\infty \frac{dx}{x^2}\right)^2 = \left(\frac{7}{4}\right)^2 = \frac{49}{16}.
  $$
Thus $S_4 \le \frac{53}{12} + \frac{49}{16} = \frac{359}{48} < 8$. By Cauchy--Schwarz on the Fourier series $f(x) = \sum_{k \ne 0} \hat{f}(k) e^{i k \cdot x}$,
$$
\|f\|_{L^\infty} \le \sum_{k \ne 0} |\hat{f}(k)| \le \sqrt{S_4} \left(\sum_{k \ne 0} |k|^4 |\hat{f}(k)|^2\right)^{1/2} = \frac{\sqrt{S_4}}{2\pi} \|\Delta f\|_{L^2}.
$$
Since $S_4 < 8$ and $\pi > 3$, $\frac{S_4}{4\pi^2} < \frac{8}{36} = \frac{2}{9} < \frac{1}{4}$, hence $\frac{\sqrt{S_4}}{2\pi} < \frac{1}{2}$. $\square$

---

## Theorem 3 (Exact Enstrophy--Current-Density Identity, Global Small-Data Monotonicity, and Uniform-in-$\eta$ $\dot{H}^3$ Short-Time No-Loss Theorem)

**Statement.** For every $(u_0, b_0) \in \mathcal{D}$ and every $\eta > 0$:

1. *($H^1$ identity from the classical vorticity--current equations, Cao--Wu arXiv:0901.2908 Eqs. (16)--(17); new here is only the strain-determinant form of the source)* Define the strain-determinant bilinear form
   $$
   Q(z^-, z^+) := 2\left(S_{11}^- S_{12}^+ - S_{12}^- S_{11}^+\right) = 4\left(S_{11}^u S_{12}^b - S_{12}^u S_{11}^b\right).
   $$
   Then $H(t) = \frac{1}{2}(\|\omega(t)\|^2 + \|j(t)\|^2)$ satisfies the exact identity
   $$
   \frac{d}{dt} H(t) + \eta K(t) = -\int_{\mathbb{T}^2} Q(z^-, z^+) j \, dx.
   $$
2. *(Global $H^1$ differential inequality and small-data monotonicity)* For all $t \ge 0$,
   $$
   \frac{d}{dt} H(t) + \frac{\eta}{2} K(t) \le \frac{1}{3\eta} H(t)^2.
   $$
   Consequently:
   - $H(t) \le H(0)\exp\!\left(\frac{1}{6\eta^2} D_\eta(t)\right) \le H(0)\exp\!\left(\frac{E(0)}{6\eta^2}\right)$ for all $t \ge 0$;
   - whenever $H(0) \le 3\eta^2$, $H(t)$ is non-increasing for all $t \ge 0$ and $D_\eta(T) \le 2\eta T H(0)$ for all $T \ge 0$.
3. *(Uniform-in-$\eta$ $\dot{H}^3$ bound and explicit short-time no-loss bounds)* The $\dot{H}^3$ energy $Z(t) = \frac{1}{2}(\|\nabla \Delta u(t)\|^2 + \|\nabla \Delta b(t)\|^2)$ satisfies
   $$
   \frac{d}{dt} Z(t) + \eta\left(\|\Delta^2 u(t)\|^2 + \|\Delta^2 b(t)\|^2\right) \le 15 Z(t)^{3/2} \qquad \forall t \ge 0, \ \forall \eta > 0.
   $$
   Define the $\eta$-independent smoothness horizon $T_3 := \frac{2}{15 Z(0)^{1/2}} > 0$ (for $Z(0) > 0$). Then for every $\eta > 0$ and every $T \in [0, T_3)$,
   $$
   Z(T) \le \frac{Z(0)}{(1 - T/T_3)^2}, \qquad D_\eta(T) \le \frac{2\eta T Z(0)}{1 - T/T_3} \xrightarrow{\eta \to 0^+} 0.
   $$
   In particular, no energy is lost in the limit on the explicit $\eta$-independent interval $[0, T_3)$ for every $(u_0, b_0) \in \mathcal{D}$ (short-time no-loss itself already follows from Remark 1 of #7071 and local existence of smooth ideal solutions; Milestone 3, which needs every finite $T$, is not proved), and the $\delta$-dissipation time $\tau_\eta(\delta) := \inf\{T \ge 0 : D_\eta(T) \ge \delta\}$ satisfies
   $$
   \tau_\eta(\delta) \ge \frac{\delta T_3}{\delta + 2\eta Z(0) T_3}, \qquad \liminf_{\eta \to 0^+} \tau_\eta(\delta) \ge T_3 = \frac{2}{15 Z(0)^{1/2}} > 0.
   $$

**Proof.**
*(1)* The two equations below are the classical vorticity and current-density equations (Cao--Wu, arXiv:0901.2908, Eqs. (16)--(17), with $\nu\omega_{yy}$, $\eta j_{xx}$ there replaced by $\eta\Delta\omega$, $\eta\Delta j$; verifier P20 checks that the source terms agree). For completeness: taking $\nabla^\perp \cdot = \partial_1(\cdot)_2 - \partial_2(\cdot)_1$ of the $u$- and $b$-equations and using $\partial_2 u_2 = -\partial_1 u_1$, $\partial_2 b_2 = -\partial_1 b_1$:
- In the vorticity equation, $\nabla^\perp \cdot ((u \cdot \nabla)u) = (u \cdot \nabla)\omega$ and $\nabla^\perp \cdot ((b \cdot \nabla)b) = (b \cdot \nabla)j$, so
  $$
  \partial_t \omega + (u \cdot \nabla)\omega - (b \cdot \nabla)j = \eta \Delta \omega.
  $$
- In the current-density equation,
  $$
  \nabla^\perp \cdot ((u \cdot \nabla)b) = (u \cdot \nabla)j + \partial_1 u_1(\partial_1 b_2 + \partial_2 b_1) - (\partial_1 u_2 + \partial_2 u_1)\partial_1 b_1 = (u \cdot \nabla)j + 2(S_{11}^u S_{12}^b - S_{12}^u S_{11}^b),
  $$
  and symmetrically $\nabla^\perp \cdot (-(b \cdot \nabla)u) = -(b \cdot \nabla)\omega + 2(S_{11}^u S_{12}^b - S_{12}^u S_{11}^b)$, so
  $$
  \partial_t j + (u \cdot \nabla)j - (b \cdot \nabla)\omega + 4(S_{11}^u S_{12}^b - S_{12}^u S_{11}^b) = \eta \Delta j.
  $$
Substituting $S^\pm = S^u \pm S^b$ verifies $2(S_{11}^- S_{12}^+ - S_{12}^- S_{11}^+) = 4(S_{11}^u S_{12}^b - S_{12}^u S_{11}^b) = Q(z^-, z^+)$. Taking $L^2$ inner products of the $\omega$-equation with $\omega$ and the $j$-equation with $j$ and adding, the advection terms $\langle (u\cdot\nabla)\omega, \omega\rangle = \langle (u\cdot\nabla)j, j\rangle = 0$ vanish and the coupling terms cancel identically:
$$
\langle (b \cdot \nabla) j, \omega \rangle + \langle (b \cdot \nabla)\omega, j \rangle = \int_{\mathbb{T}^2} b \cdot \nabla(\omega j) \, dx = 0,
$$
leaving $\frac{d}{dt} H + \eta K = -\int_{\mathbb{T}^2} Q(z^-, z^+) j \, dx$.

*(2)* Since $|S(v)|^2 = 2(S_{11}^2 + S_{12}^2)$, Cauchy--Schwarz gives $|Q(z^-, z^+)| \le 2 |S^u| |S^b|$. By Hölder's inequality,
$$
\left|\int_{\mathbb{T}^2} Q(z^-, z^+) j \, dx\right| \le 2 \|S^u\|_{L^4} \|S^b\|_{L^4} \|j\|_{L^2}.
$$
Using Minkowski's inequality in $L^2(\mathbb{T}^2)$ and Lemma 1 on the zero-mean scalars $S_{11}^u, S_{12}^u$:
$$
\|S^u\|_{L^4}^2 = \|2((S_{11}^u)^2 + (S_{12}^u)^2)\|_{L^2} \le 2\left(\|S_{11}^u\|_{L^4}^2 + \|S_{12}^u\|_{L^4}^2\right)
\le 2\sqrt{C_L}\left(\|S_{11}^u\|\|\nabla S_{11}^u\| + \|S_{12}^u\|\|\nabla S_{12}^u\|\right)
$$
$$
\le 2\sqrt{C_L}\left(\|S_{11}^u\|^2 + \|S_{12}^u\|^2\right)^{1/2}\left(\|\nabla S_{11}^u\|^2 + \|\nabla S_{12}^u\|^2\right)^{1/2}
= \sqrt{C_L}\|S^u\|\|\nabla S^u\| = \frac{\sqrt{C_L}}{2}\|\omega\|\|\nabla \omega\|.
$$
Symmetrically, $\|S^b\|_{L^4}^2 \le \frac{\sqrt{C_L}}{2}\|j\|\|\nabla j\|$. Thus
$$
2\|S^u\|_{L^4}\|S^b\|_{L^4}\|j\| \le \sqrt{C_L}\|\omega\|^{1/2}\|j\|^{3/2}\|\nabla\omega\|^{1/2}\|\nabla j\|^{1/2}
\le \sqrt{\frac{C_L}{2}}\|\omega\|^{1/2}\|j\|^{3/2} K^{1/2}
\le \frac{\eta}{2} K + \frac{C_L}{4\eta}\|\omega\|\|j\|^3.
$$
Maximizing $x^{1/2} y^{3/2}$ on $x + y = 2H$ ($x, y \ge 0$) gives $x = \frac{1}{2}H, y = \frac{3}{2}H$, so $\|\omega\|\|j\|^3 \le \frac{3\sqrt{3}}{4} H^2$. With $C_L = \frac{7}{9}$ and $\sqrt{3} < \frac{7}{4}$, $\frac{3\sqrt{3} C_L}{16} = \frac{7\sqrt{3}}{48} < \frac{49}{192} < \frac{1}{3}$, yielding $\frac{d}{dt} H + \frac{\eta}{2} K \le \frac{1}{3\eta} H^2$. Gronwall's inequality with $\int_0^t H(s)\,ds = \frac{1}{2\eta}D_\eta(t)$ gives the exponential bound. Since $K \ge 2H$ by Poincaré, $\frac{d}{dt}H \le (\frac{1}{3\eta}H - \eta)H$, so $H(0) \le 3\eta^2$ implies $H(t) \le H(0)$ for all $t \ge 0$.

*(3)* Set $Z^\pm(t) = \frac{1}{2}\|z^\pm(t)\|_{\dot{H}^3}^2 = \frac{1}{2}\sum_{i,j,\ell \in \{1,2\}} \|\partial_i\partial_j\partial_\ell z^\pm\|^2$, so $Z(t) = \frac{1}{2}(Z^+(t) + Z^-(t))$. Apply $\partial_i\partial_j\partial_\ell$ to $\partial_t z^\pm + (z^\mp \cdot \nabla)z^\pm + \nabla p = \eta \Delta z^\pm$, take the $L^2$ inner product with $\partial_i\partial_j\partial_\ell z^\pm$, and sum over $(i,j,\ell) \in \{1,2\}^3$. Both the pressure term and the top-order transport term $\langle (z^\mp \cdot \nabla)\partial_i\partial_j\partial_\ell z^\pm, \partial_i\partial_j\partial_\ell z^\pm\rangle = 0$ vanish identically. The remaining seven Leibniz terms per $(i,j,\ell)$ group into:
- Three $(1, 3)$-terms $\sum_{i,j,\ell,m} \int (\partial_i z_m^\mp)(\partial_m\partial_j\partial_\ell z^\pm) \cdot (\partial_i\partial_j\partial_\ell z^\pm)\,dx$: by Frobenius Cauchy--Schwarz at each $x$ and Lemma 2 applied to each scalar $\partial_i z_m^\mp$,
  $$
  \sup_x \left(\sum_{i,m} |\partial_i z_m^\mp(x)|^2\right)^{1/2} \le \left(\sum_{i,m} \|\partial_i z_m^\mp\|_{L^\infty}^2\right)^{1/2} \le \frac{1}{2}\|z^\mp\|_{\dot{H}^3},
  $$
  so the three $(1, 3)$-terms contribute at most $\frac{3}{2}\|z^\mp\|_{\dot{H}^3}\|z^\pm\|_{\dot{H}^3}^2$.
- One $(3, 1)$-term $\sum_{i,j,\ell,m} \int (\partial_i\partial_j\partial_\ell z_m^\mp)(\partial_m z^\pm)\cdot(\partial_i\partial_j\partial_\ell z^\pm)\,dx$: by the same bound on $\nabla z^\pm$, at most $\frac{1}{2}\|z^\mp\|_{\dot{H}^3}\|z^\pm\|_{\dot{H}^3}^2$.
- Three $(2, 2)$-terms $\sum_{i,j,\ell,m} \int (\partial_i\partial_j z_m^\mp)(\partial_m\partial_\ell z^\pm)\cdot(\partial_i\partial_j\partial_\ell z^\pm)\,dx$: by Hölder ($L^4 \times L^4 \times L^2$), each is at most $\|\nabla^2 z^\mp\|_{L^4}\|\nabla^2 z^\pm\|_{L^4}\|z^\pm\|_{\dot{H}^3}$. Applying Minkowski's inequality in $L^2$ and Lemma 1 to the 8 scalar components of $\nabla^2 v$, and using $\|\nabla^2 v\|_{L^2} \le \|\nabla^3 v\|_{L^2} = \|v\|_{\dot{H}^3}$ (Poincaré), yields $\|\nabla^2 v\|_{L^4} \le C_L^{1/4}\|v\|_{\dot{H}^3}$. Hence the three $(2, 2)$-terms contribute at most $3\sqrt{C_L}\|z^\mp\|_{\dot{H}^3}\|z^\pm\|_{\dot{H}^3}^2 = \sqrt{7}\|z^\mp\|_{\dot{H}^3}\|z^\pm\|_{\dot{H}^3}^2$.

Summing and using $2 + \sqrt{7} < 5$ gives
$$
\frac{d}{dt} Z^\pm + \eta \|\Delta^2 z^\pm\|^2 \le 5 \|z^\mp\|_{\dot{H}^3}\|z^\pm\|_{\dot{H}^3}^2.
$$
Averaging $+$ and $-$ with $a = \|z^+\|_{\dot{H}^3}$, $b' = \|z^-\|_{\dot{H}^3}$ ($a^2 + b'^2 = 4Z$):
$$
\frac{1}{2}\left(a b'^2 + b' a^2\right) = \frac{1}{2} a b'(a + b') \le \frac{1}{2}\cdot \frac{a^2+b'^2}{2}\cdot \sqrt{2(a^2+b'^2)} = 2\sqrt{2} Z^{3/2},
$$
so, since $Z = \frac{1}{2}(Z^+ + Z^-)$ and $\frac{1}{2}(\|\Delta^2 z^+\|^2 + \|\Delta^2 z^-\|^2) = \|\Delta^2 u\|^2 + \|\Delta^2 b\|^2$, $\frac{d}{dt}Z + \eta(\|\Delta^2 u\|^2 + \|\Delta^2 b\|^2) \le 10\sqrt{2} Z^{3/2} < 15 Z^{3/2}$ (since $\sqrt{2} < 3/2$; revision 2: the first version wrote $2\eta$ here, which is false, e.g. for $u = b = 0.001(\sin x_2, 0)$, $\eta = 1$; the later bounds never used this term). Integrating $\frac{d}{dt}(Z^{-1/2}) \ge -\frac{15}{2}$ gives $Z(t)^{-1/2} \ge Z(0)^{-1/2} - \frac{15}{2}t = Z(0)^{-1/2}(1 - t/T_3)$ for $t \in [0, T_3)$. Since $H(t) \le Z(t)$ by Poincaré,
$$
D_\eta(T) = 2\eta \int_0^T H(t)\,dt \le 2\eta Z(0) \int_0^T \frac{dt}{(1 - t/T_3)^2} = \frac{2\eta T Z(0)}{1 - T/T_3}.
$$
Setting the right-hand side $\ge \delta$ yields the lower bound on $\tau_\eta(\delta)$. $\square$

---

## Theorem 4 (Simultaneous Four-Field Strain-Rate Logarithmic Blow-Up Barrier)

**Statement.** Define the four-field strain-rate intensity
$$
\sigma_\eta(t) := \min\!\left(2\sqrt{2}\|S^{u^\eta}(t)\|_{L^\infty}, \; \sqrt{2}\|S^{b^\eta}(t)\|_{L^\infty}, \; \left(1 + \frac{1}{\sqrt{2}}\right)\|S^{z^{+,\eta}}(t)\|_{L^\infty}, \; \left(1 + \frac{1}{\sqrt{2}}\right)\|S^{z^{-,\eta}}(t)\|_{L^\infty}\right).
$$
Then for every $(u_0, b_0) \in \mathcal{D}$, every $\eta > 0$, and every $T \ge 0$:
$$
H(t) \le H(0)\exp\!\left(\int_0^t \sigma_\eta(s)\,ds\right), \qquad D_\eta(T) \le 2\eta T H(0)\exp\!\left(\int_0^T \sigma_\eta(s)\,ds\right).
$$
Consequently:
1. *(Simultaneous logarithmic blow-up necessity)* If $\liminf_{\eta \to 0^+} D_\eta(\eta^{-\varepsilon}) \ge \delta > 0$ for some $\varepsilon \in (0, 1)$, then ALL FOUR strain fields $S^u, S^b, S^+, S^-$ must simultaneously satisfy
   $$
   \liminf_{\eta \to 0^+} \frac{1}{\ln(1/\eta)} \int_0^{\eta^{-\varepsilon}} \sigma_\eta(s)\,ds \ge 1 - \varepsilon.
   $$
2. *(Sub-threshold no-loss sufficiency)* If along a sequence $\eta_k \to 0^+$ there exist $\varepsilon \in (0, 1)$, $\gamma > 0$, and $C < \infty$ such that $\int_0^{\eta_k^{-\varepsilon}} \sigma_{\eta_k}(s)\,ds \le (1 - \varepsilon - \gamma)\ln(1/\eta_k) + C$, then $D_{\eta_k}(\eta_k^{-\varepsilon}) \le 2 H(0) e^C \eta_k^\gamma \to 0$.

**Proof.** From Theorem 3(1), $\frac{d}{dt} H(t) \le \left|\int_{\mathbb{T}^2} Q(z^-, z^+) j \, dx\right|$. We bound the right-hand side in four ways using $|Q(z^-, z^+)| \le 2|S^u||S^b|$, $|Q(z^-, z^+)| \le |S^-||S^+|$, and $\|S(v)\|_{L^2} = \frac{1}{\sqrt{2}}\|\nabla^\perp \cdot v\|_{L^2}$:
1. $\le 2\|S^u\|_{L^\infty}\|S^b\|_{L^2}\|j\|_{L^2} = \sqrt{2}\|S^u\|_{L^\infty}\|j\|^2 \le 2\sqrt{2}\|S^u\|_{L^\infty} H(t)$.
2. $\le 2\|S^b\|_{L^\infty}\|S^u\|_{L^2}\|j\|_{L^2} = \sqrt{2}\|S^b\|_{L^\infty}\|\omega\|\|j\| \le \sqrt{2}\|S^b\|_{L^\infty} H(t)$ (since $2\|\omega\|\|j\| \le \|\omega\|^2 + \|j\|^2 = 2H$).
3. $\le \|S^-\|_{L^\infty}\|S^+\|_{L^2}\|j\|_{L^2} = \frac{1}{\sqrt{2}}\|S^-\|_{L^\infty}\|\omega^+\|\|j\| \le \frac{1}{\sqrt{2}}\|S^-\|_{L^\infty}(\|\omega\| + \|j\|)\|j\|$.
   By the exact algebraic identity $2(x^2 + y^2)^2 - [2(x+y)y - (x^2+y^2)]^2 = (x^2 + 2xy - y^2)^2 \ge 0$, we have $(x+y)y \le \frac{1 + \sqrt{2}}{2}(x^2 + y^2) = (1 + \sqrt{2})H$ for $x = \|\omega\|, y = \|j\|$, hence $\frac{1}{\sqrt{2}}(\|\omega\| + \|j\|)\|j\| \le \left(1 + \frac{1}{\sqrt{2}}\right) H(t)$.
4. Symmetrically, swapping $S^+$ and $S^-$ gives $\le \left(1 + \frac{1}{\sqrt{2}}\right)\|S^+\|_{L^\infty} H(t)$.

Taking the minimum of all four upper bounds gives $\frac{d}{dt} H(t) \le \sigma_\eta(t) H(t)$. Gronwall's inequality gives $H(t) \le H(0)\exp(\int_0^t \sigma_\eta(s)\,ds)$, and integrating $D_\eta(T) = 2\eta \int_0^T H(t)\,dt$ yields $D_\eta(T) \le 2\eta T H(0)\exp(\int_0^T \sigma_\eta(s)\,ds)$. Substituting $T = \eta^{-\varepsilon}$ and taking logarithms immediately yields (1) and (2). $\square$

---

## Theorem 5 (Exact Spectral-Triad Conservation-Stretching Algebra and Pure-Rational Sharpness Certificates)

**Statement.**
1. *(Exact cosine-subspace invariance and single-triad conservation)* The even-potential subspace $\psi(-x) = \psi(x)$, $a(-x) = a(x)$ (equivalently, real cosine expansions $\psi(x,t) = \sum_{k \in \mathcal{S}_+} 2 c_k(t)\cos(k \cdot x)$, $a(x,t) = \sum_{k \in \mathcal{S}_+} 2 d_k(t)\cos(k \cdot x)$) is an exact invariant subspace of 2D resistive MHD on $\mathbb{T}^2$. For any single Fourier triad $\{p, q, r\} \subset \mathbb{Z}^2 \setminus \{0\}$ with $p + q + r = 0$ and $W := p \times q = q \times r = r \times p$, the inviscid Galerkin dynamics
   $$
   \dot{c}_p = -\frac{W(|r|^2 - |q|^2)}{|p|^2}(c_q c_r - d_q d_r), \qquad \dot{d}_p = -W(c_q d_r - c_r d_q)
   $$
   (and cyclic permutations of $p, q, r$) identically conserve total energy ($\dot{E} = 0$), cross-helicity ($\dot{H}_c = 0$), and mean-square magnetic potential ($\dot{H}_a = 0$).
2. *(Exact algebraic separation between 2D Navier--Stokes and 2D MHD)* In pure hydrodynamics ($d_p = d_q = d_r = 0$), $\dot{H} = 0$ identically for every triad. In 2D MHD, on the non-isosceles triad $p = (1, 0)$, $q = (1, 2)$, $r = (-2, -2)$ ($|p|^2 = 1, |q|^2 = 5, |r|^2 = 8, W = 2$) with rational amplitudes $c = (\frac{1}{2}, -\frac{3}{5}, \frac{2}{7})$ and $d = (\frac{3}{4}, \frac{1}{3}, -\frac{5}{6})$, the triad satisfies $\dot{E} = \dot{H}_c = \dot{H}_a = 0$ and strictly positive enstrophy-current-density production
   $$
   \dot{H} = \frac{450}{7} > 0.
   $$
3. *(Exact sharpness certificates)*
   - The pointwise strain-determinant bound $|Q(z^-, z^+)| \le 2|S^u||S^b|$ is saturated at $(S_{11}^u, S_{12}^u) = (1, 0)$, $(S_{11}^b, S_{12}^b) = (0, 1)$, where $Q^2 = 4|S^u|^2|S^b|^2 = 16$.
   - No equilateral/single-shell triad $p + q + r = 0$ with $|p|^2 = |q|^2 = |r|^2 = L > 0$ exists in $\mathbb{Z}^2 \setminus \{0\}$ (since $(2(p \times q))^2 = 3 L^2$ has no nonzero integer solution).
   - For the Orszag--Tang datum, exact rational Fourier evaluation gives $Z_{\mathrm{OT}}(0) = 73\pi^2$, yielding the explicit $\eta$-independent smoothness horizon $T_{3,\mathrm{OT}} = \frac{2}{15\pi\sqrt{73}} > 0$.

**Proof.**
*(1)* Under $x \mapsto -x$, if $\psi(-x) = \psi(x)$ and $a(-x) = a(x)$, then $u(-x) = -u(x)$, $b(-x) = -b(x)$, $\omega(-x) = \omega(x)$, $j(-x) = j(x)$, and every advection term $(u \cdot \nabla)\omega$, $(b \cdot \nabla)j$, $(u \cdot \nabla)a$ is even, preserving the cosine subspace. For a single triad $p + q + r = 0$ with $c_{-k} = c_k$, $d_{-k} = d_k$, the Fourier convolution gives the stated ODEs. Computing:
- $\frac{1}{2}\dot{E} = \sum_{\text{cyc}} |p|^2(c_p \dot{c}_p + d_p \dot{d}_p) = -W \sum_{\text{cyc}} (|r|^2 - |q|^2) c_p c_q c_r + W \sum_{\text{cyc}} [|r|^2 c_p d_q d_r - |q|^2 c_p d_q d_r - |p|^2 d_p c_q d_r + |p|^2 d_p c_r d_q] = 0$ by cyclic relabeling.
- $\frac{1}{2}\dot{H}_c = \sum_{\text{cyc}} |p|^2(\dot{c}_p d_p + c_p \dot{d}_p) = -W \sum_{\text{cyc}} [(|r|^2 - |q|^2)(c_q c_r d_p - d_p d_q d_r) + |p|^2(c_p c_q d_r - c_p c_r d_q)] = 0$ by cyclic cancellation.
- $\frac{1}{2}\dot{H}_a = \sum_{\text{cyc}} d_p \dot{d}_p = -W \sum_{\text{cyc}} (c_q d_p d_r - c_r d_p d_q) = 0$.

*(2)* When $d = 0$, $\frac{1}{2}\dot{H} = -W c_p c_q c_r \sum_{\text{cyc}} |p|^2(|r|^2 - |q|^2) = 0$ identically. For the stated rational MHD vector, direct rational arithmetic (certified by `verify_certificate.py`) yields $\dot{E} = \dot{H}_c = \dot{H}_a = 0$ and $\dot{H} = \frac{450}{7} > 0$.

*(3)* Direct substitution gives $Q = 4(1 \cdot 1 - 0 \cdot 0) = 4$ and $4|S^u|^2|S^b|^2 = 4 \cdot 2 \cdot 2 = 16 = Q^2$. If $p + q + r = 0$ with $|p|^2 = |q|^2 = |r|^2 = L > 0$, then $2 p \cdot q = |p+q|^2 - |p|^2 - |q|^2 = -L$, so $4(p \times q)^2 = 4|p|^2|q|^2 - (2 p \cdot q)^2 = 3 L^2$, impossible in $\mathbb{Z}_{>0}$ because $v_3(3 L^2)$ is odd while $v_3(4(p\times q)^2)$ is even. Finally, for Orszag--Tang, $\|\nabla\Delta u_0\|^2 = 4\pi^2 \cdot 4 = 16\pi^2$ and $\|\nabla\Delta b_0\|^2 = 4\pi^2 \cdot \frac{65}{2} = 130\pi^2$, so $Z_{\mathrm{OT}}(0) = \frac{1}{2}(16\pi^2 + 130\pi^2) = 73\pi^2$. $\square$

---

## Theorem 6 (withdrawn in revision 2)

The first version stated an "exact conditional reduction" of the Task with "necessary and sufficient" criteria. It is **withdrawn**. Counterexample (from the review): for $a_0 = \cos x_1 \cos x_2$ and $u_0 = 2 b_0$, covered by Theorem 2(4) with $\Lambda = 2$, the solution is $u = 2 e^{-2\eta t} b_0$, $b = e^{-2\eta t} b_0$. Here $S^{b_0}_{11} = \sin x_1 \sin x_2$, $S^{b_0}_{12} = 0$, so $\|S^{b_0}\|_{L^\infty} = \sqrt{2}$ and the four weights in $\sigma_\eta$ are $8$, $2$, $3 + 3\sqrt{2}$ and $1 + \sqrt{2}$ times $e^{-2\eta t}$; hence $\sigma_\eta(t) = 2 e^{-2\eta t}$ and $\int_0^{\eta^{-\varepsilon}} \sigma_\eta = (1 - e^{-2\eta^{1-\varepsilon}})/\eta \sim 2\eta^{-\varepsilon}$, which grows faster than $\ln(1/\eta)$. So the hypothesis of the old part (3) fails for every $\varepsilon \in (0,1)$ (it was required for every datum), and the logarithmic condition of the old part (1) holds although $D_\eta(\eta^{-\varepsilon}) \le 4E(0)\eta^{1-\varepsilon} \to 0$. The condition of Theorem 4(1) therefore remains a necessary condition only, and no sufficient criterion is claimed. The identity $D_\eta(T) = 2\eta\int_0^T H^\eta(t)\,dt$ (Section 0) is unchanged. Checks: Rev2 positive check P17 and negative control Neg 14.
