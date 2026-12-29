# Sharper Bending-Cost Bounds for Nearly Shortest Smooth Möbius Bands (PC-91198)

## 1. Problem Statement and Main Results

For $\delta > 0$, let $L = \sqrt{3} + \delta$ and equip the unit-width flat Möbius band
$$
M_L = ([0, L] \times [-1/2, 1/2]) / \big((0, y) \sim (L, -y)\big)
$$
with its flat Euclidean metric and smooth Möbius identification. Let $\mathcal{E}(M_L)$ denote the class of all $C^\infty$ isometric embeddings $F: M_L \hookrightarrow \mathbb{R}^3$, smooth up to the boundary and through the seam, with no self-contact. Define the total squared bending energy and its infimum by
$$
E(F) = \int_{M_L} |\mathrm{II}_F|^2\,dA, \qquad B(\delta) = \inf_{F \in \mathcal{E}(M_{\sqrt{3}+\delta})} E(F),
$$
where $|\mathrm{II}_F|^2 = \kappa_1^2 + \kappa_2^2$ is the squared Hilbert--Schmidt norm of the second fundamental form (equal to the squared nonzero principal curvature since $K = \kappa_1\kappa_2 = 0$).

Physics Commons problem **PC-91198** asks whether $\lim_{\delta\downarrow 0} \delta B(\delta)$ exists and, if so, what its value is. Schwartz [1, 2] proved the sharp length threshold $L > \sqrt{3}$ (resolving the Halpern--Weaver conjecture), convergence to an equilateral triangular folded Möbius band of side $2\ell := 2/\sqrt{3}$, and quantitative $O(\sqrt{\delta})$ Hausdorff bounds. The proposers (Zhang and Cui [6]) established the inverse-excess scaling law with the baseline enclosure
$$
41.37 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) < 141.225.
$$

In this paper we substantially sharpen both sides of this enclosure, cutting the uncertainty interval width by more than $55\%$ (from $99.855$ down to $< 44.844$), and give a sufficient embeddedness criterion for a 3-turn conical family. (Revision 2: the earlier claim that this criterion is an exact embedded/immersed barrier, and the conditional reduction built on it, are withdrawn; see Remark 2.1, Section 7 and REVISIONS.md.)

**Main Theorem (Unconditional Bilateral Enclosure).** *We have*
$$
41.5817 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) \le C_{\cos}(2/3) := 8\pi^2 \sum_{k=0}^\infty \frac{\binom{2k}{k}}{(2k+1)\,9^k} < 86.4255.
$$
*More specifically:*
1. *(Tilted-Panel Cylindrical Upper Bound, Theorem 3)* Tilting the three flat panels by angle $O(\delta)$ removes the horizontal height-ratio bottleneck ($r = 2M_P/M_Q$) of [6] and yields $\limsup_{\delta\downarrow 0} \delta B(\delta) \le 12\pi^2 \in (118.43525281, 118.43525282)$.
2. *(Conical Varying-Slope Upper Bound, Theorem 4)* Replacing cylindrical turns ($m' \equiv 0$) by smooth conical developable turns ($\sigma = m'/2 \ne 0$) integrated via the exact skew-symmetric Darboux ODE lowers the upper bound to $C_{\cos}(2/3) \in (86.425479449, 86.425479450)$ (and gives the elementary closed-form benchmark $12\pi(\pi-1)\ln 3 \in (88.697716, 88.697717)$ at constant $|\sigma| = 1/2$).
3. *(Sufficient Global Embeddedness Criterion, Theorem 2)* Within the 3-turn tilted-panel conical family, exact 3D closure holds via an Implicit Function Theorem with constant rational $6 \times 6$ Jacobian determinant $\det J = 27/8$, and, for the choice $g_0 = (1+K)\varepsilon$, global embeddedness (non-self-intersection) holds whenever the turn-coupling functional satisfies $K_{\Phi,\zeta} := \int_0^1 \zeta(t)\cos\Phi(t)\,dt < 1/3$, which is sufficient for both Turn-vs-Non-Adjacent-Panel clearance and separating hyperplanes between all distinct turns. This is a sufficient condition only; it is not claimed to be necessary (Remark 2.1).
4. *(Pure-Rational Lower Bound, Theorem 5)* Using Schwartz's T-pattern, a 2,880-bin non-uniform rational partition of $[0, 1)$, dyadic range reduction for $G(z) = \operatorname{atanh}(z)/z$, and exact alternating Taylor bounds for $\cos$ on 1,024 cells of $[0, \pi/2]$, we certify $\liminf_{\delta\downarrow 0} \delta B(\delta) > 41.5817$ in pure integer/rational arithmetic (zero floating-point operations).
5. *(Withdrawn in Revision 2)* The former Theorem 6 (the claim that $K < 1/3$ is the exact embedded/immersed barrier, the value $\approx 85.59$ as the embedded 3-turn conical infimum, the conditional reduction and the Route A / Route B dichotomy) is withdrawn; see Section 7. The main enclosure above does not depend on it.

Because the exact existence and value of $\lim_{\delta\downarrow 0} \delta B(\delta)$ remain open within $(41.5817, 86.4255)$, we classify this contribution honestly as **Partial progress**.

---

## 2. Exact Darboux-Frame Parameterization of Developable Strips

Let $\ell := 1/\sqrt{3}$ and $h := \sqrt{3}/2$, so $3\ell^2 = 1$, $4h^2 = 3$, and $1 + \ell^2 = 4/3 = 4\ell^2$.

**Proposition 1 (Exact Developable Isometry and Bending Integral).** *Let $s \in [0, L]$, let $m: [0, L] \to \mathbb{R}$ be $C^\infty$ with $|m'(s)| < 2$ everywhere, and let $\kappa: [0, L] \to \mathbb{R}$ be $C^\infty$. Let $(T(s), U(s), N(s)) \in SO(3)$ solve the skew-symmetric Darboux ODE*
$$
T'(s) = \kappa(s) N(s), \qquad U'(s) = -m(s)\kappa(s) N(s), \qquad N'(s) = -\kappa(s) T(s) + m(s)\kappa(s) U(s),
\tag{1}
$$
*and let $\gamma'(s) = T(s)$. Define $W(s) := m(s)T(s) + U(s)$ and parameterize the strip via $x = s + y m(s)$ ($y \in [-1/2, 1/2]$):*
$$
F(s + y m(s), y) := \gamma(s) + y W(s).
\tag{2}
$$
*Then $F$ is an exact $C^\infty$ isometric immersion of the flat strip with $F_x = T(s)$, $F_y = U(s)$, $W'(s) = m'(s)T(s)$, and exact bending energy*
$$
E(F) = \int_0^L (1 + m(s)^2)^2 \kappa(s)^2\, G\!\left(\frac{|m'(s)|}{2}\right) ds, \qquad G(z) := \frac{\operatorname{atanh} z}{z} = \sum_{k=0}^\infty \frac{z^{2k}}{2k+1}.
\tag{3}
$$

*Proof.* The coefficient matrix of (1) is skew-symmetric, so $(T(s), U(s), N(s))$ remains orthonormal for all $s$. Since $|m'(s)| < 2$, the coordinate change $(s, y) \mapsto (x, y) = (s + y m(s), y)$ has Jacobian $J(s, y) = 1 + y m'(s) = 1 + 2y\sigma(s) > 0$ on $[-1/2, 1/2]$ (where $\sigma := m'/2$), hence is a global $C^\infty$ diffeomorphism. Differentiating (2) using $U' = -m T'$ gives
$$
\partial_s F = T + y(m' T + m T' + U') = (1 + y m') T, \qquad \partial_y F = m T + U.
$$
Since $dx = (1 + y m')\,ds + m\,dy$, we have $dF = T\,dx + U\,dy$, so $F_x = T$, $F_y = U$, and $F$ is an exact isometry. Moreover $W' = m' T + m T' + U' = m' T$. Differentiating $F_x = T(s)$ and $F_y = U(s)$ with respect to $(x, y)$ via $\partial_x s = (1 + 2y\sigma)^{-1}$ and $\partial_y s = -m(1 + 2y\sigma)^{-1}$ gives
$$
F_{xx} = \frac{\kappa}{1 + 2y\sigma} N, \qquad F_{xy} = -m F_{xx}, \qquad F_{yy} = m^2 F_{xx}.
$$
Hence $|\mathrm{II}_F|^2 = |F_{xx}|^2 + 2|F_{xy}|^2 + |F_{yy}|^2 = (1 + m^2)^2 \kappa^2 (1 + 2y\sigma)^{-2}$. Multiplying by the area element $dA = (1 + 2y\sigma)\,ds\,dy$ and integrating $y$ over $[-1/2, 1/2]$ yields
$$
\int_{-1/2}^{1/2} \frac{dy}{1 + 2y\sigma} = \frac{1}{2\sigma}\ln\frac{1 + \sigma}{1 - \sigma} = G(|\sigma|),
$$
proving (3). $\square$

---

## 3. Exact 3D Möbius Closure via the Implicit Function Theorem

We construct a 3-turn, 3-flat-panel developable Möbius band by alternating three curved turn intervals of widths $(w_0, w_1, w_2) = (w, w, (1+\varepsilon)w)$ (with $\varepsilon \in (0, 1)$) and three flat panels ($\kappa \equiv 0$, $m' \equiv 0$) of centerline lengths $(L_0, L_1, L_2)$.

Fix any admissible turn profile pair $(\Phi, \zeta)$ satisfying:
- $\Phi: [0, 1] \to [0, \pi]$ is $C^\infty$, strictly increasing on $(0, 1)$, flat to all orders at $t = 0, 1$ ($\Phi^{(k)}(0) = \Phi^{(k)}(1) = 0$ for all $k \ge 1$), and symmetric: $\Phi(1 - t) = \pi - \Phi(t)$.
- $\zeta: [0, 1] \to (-1, 1)$ is $C^\infty$, flat to all orders at $t = 0, 1$, odd about $t = 1/2$: $\zeta(1 - t) = -\zeta(t)$, with $\zeta(t) \ge 0$ on $[0, 1/2]$ and $\|\zeta\|_\infty < 1$.

Define the three profile invariants
$$
M_\Phi := \int_0^1 \sin\Phi(t)\,dt > 0, \qquad K_{\Phi,\zeta} := \int_0^1 \zeta(t)\cos\Phi(t)\,dt = 2\int_0^{1/2} \zeta(t)\cos\Phi(t)\,dt \ge 0,
$$
$$
J_{\Phi,\zeta} := \int_0^1 \left(\frac{\Phi'(t)}{\pi}\right)^2 G(|\zeta(t)|)\,dt.
$$
Set $Z(t) := \int_0^t \zeta(u)\,du$. Because $\zeta$ is odd about $1/2$, $Z$ is even ($Z(1-t) = Z(t)$) and $Z(0) = Z(1) = 0$.

For each turn $i \in \{0, 1, 2\}$, let $\lambda_i := (1, 1, 1+\varepsilon)_i$, $\operatorname{sgn}_i := (+1, -1, +1)_i$, and $\eta_i := (+1, -1, -1)_i$ (the alternating local normal signs produce global vertical shifts $(+e_z, +e_z, -e_z)$ because $N$ flips sign at each $\pi$-turn). On Turn $i$ (width $w_i = \lambda_i w$, parameterized by $t \in [0, 1]$, $s = w_i t$), set:
$$
m_i(t) := \operatorname{sgn}_i \big(m_0 + 2\lambda_i w\, Z(t)\big), \qquad \kappa_i(t) := \eta_i \frac{\Theta_i \Phi'(t)}{\pi w_i \sqrt{1 + m_i(t)^2}},
$$
where $m_0 = \ell + w\,\delta m$, $\Theta_i = \pi + w\,a_i$, and the flat panels have centerline lengths $L_i = m_0 + w\,g_i = \ell + w(\delta m + g_i)$. Because $\Phi'$ and $\zeta$ are flat to all orders at $t = 0, 1$, $m_i(0) = m_i(1) = \operatorname{sgn}_i m_0$, and $\kappa_i$ is flat to all orders at both ends of each turn, so the turns and flat panels glue $C^\infty$-smoothly (and through the Möbius seam).

Start at $\gamma(0) = 0$ with the standard frame $R(0) = [T(0), U(0), N(0)] = I_3$. Exact $C^\infty$ Möbius closure requires
$$
\gamma(L) = 0, \qquad T(L) = e_1, \qquad U(L) = -e_2, \qquad N(L) = -e_3.
\tag{4}
$$
Since $R(L) \in SO(3)$ automatically, (4) is a system of 6 smooth scalar equations (3 rotational + 3 translational) in the 6 unknowns $X := (a_0, a_1, a_2, g_1, g_2, \delta m)$ for fixed parameters $(w, \varepsilon, g_0)$.

**Theorem 1 (Exact First-Order 3D Closure and IFT Existence).** *For any admissible $(\Phi, \zeta)$ and any fixed $\varepsilon \in (0, 1)$, $g_0 > 0$:*
1. *At $w = 0$, the exact $O(1)$ frame and centerline close to the equilateral triangle with $R^{(0)}(L) = \operatorname{diag}(1, -1, -1)$ and $\gamma^{(0)}(L) = 0$.*
2. *Writing $R(L) = (I + w[\delta\theta]_\times) R^{(0)}(L) + O(w^2)$ and $\gamma(L) = w\,\delta\gamma + O(w^2)$, the exact $O(w)$ closure equations $(\delta\theta, \delta\gamma) = 0$ are linear in $X = (a_0, a_1, a_2, g_1, g_2, \delta m)$ and depend on $(\Phi, \zeta)$ ONLY through $(M_\Phi, K_{\Phi,\zeta})$:*
$$
\begin{aligned}
-\tfrac{1}{2}a_0 + a_1 + \tfrac{1}{2}a_2 &= 0, \\
-\tfrac{\sqrt{3}}{2}(a_0 + a_2) &= 0, \\
-\tfrac{9}{2}\delta m - \tfrac{9 + 3\varepsilon}{2}K &= 0, \\
-\tfrac{3}{4}\delta m - \tfrac{1}{2}g_1 + g_2 - \tfrac{3}{4}K + \tfrac{1}{4}\varepsilon - \tfrac{1}{2}g_0 &= 0, \\
\sqrt{3}\big(-\tfrac{3}{4}\delta m - \tfrac{1}{2}g_1 - \tfrac{3 + 2\varepsilon}{4}K - \tfrac{1}{4}\varepsilon + \tfrac{1}{2}g_0\big) &= 0, \\
-\tfrac{1}{2}a_1 + \tfrac{1}{2}a_2 + \tfrac{\sqrt{3}}{2}M_\Phi(1 - \varepsilon) &= 0.
\end{aligned}
\tag{5}
$$
3. *The $6 \times 6$ Jacobian $J = \partial(\delta\theta, \delta\gamma)/\partial X$ has constant nonzero rational determinant*
$$
\det J = \frac{27}{8} \neq 0.
\tag{6}
$$
4. *By the Implicit Function Theorem, there exists $w_0 > 0$ such that for all $w \in (0, w_0)$ there is a unique smooth exact solution $X(w) = X^{(0)} + O(w)$ to (4), with*
$$
a_0^{(0)} = a_1^{(0)} = -a_2^{(0)} = \frac{\sqrt{3}}{2}M_\Phi(1 - \varepsilon), \qquad
\delta m^{(0)} = -K\!\left(1 + \frac{\varepsilon}{3}\right), \qquad
g_1^{(0)} = g_2^{(0)} = g_0 - \frac{1 + K}{2}\varepsilon,
\tag{7}
$$
*and exact excess length*
$$
\delta(w) := L(w) - \sqrt{3} = w\big(3(1 - K) + 3g_0 - 2K\varepsilon\big) + O(w^2).
\tag{8}
$$

*Proof.* In the body frame $(T, U, N)$, the Darboux ODE (1) has angular velocity vector
$$
\omega_{\text{body}}(t) = (-m_i(t)\kappa_i(t) w_i,\; -\kappa_i(t) w_i,\; 0) = -\eta_i \frac{\Theta_i \Phi'(t)}{\pi} \frac{(m_i(t), 1, 0)}{\sqrt{1 + m_i(t)^2}}.
$$
At $w = 0$, $m_i = \operatorname{sgn}_i \ell$ and $1 + \ell^2 = 4/3$, so the derivative of the unit body axis $(m, 1, 0)/\sqrt{1+m^2}$ with respect to $m$ is $(1, -m, 0)/(1+m^2)^{3/2} = \frac{3}{4} n_{\text{body}}$, where $n_{\text{body}} = (1, -\operatorname{sgn}_i\ell, 0)/(2\ell)$. Writing $m_i(t) = \operatorname{sgn}_i(\ell + w\,\delta m_i(t))$ with $\delta m_i(t) = \delta m + 2\lambda_i Z(t)$, the $O(w)$ perturbation of $\omega_{\text{body}}(t)$ is
$$
\delta\omega_{\text{body}}(t) = -\eta_i w \left[ \frac{a_i}{\pi}\Phi'(t)\,a_{\text{body}} + \frac{3}{4}\operatorname{sgn}_i \delta m_i(t)\Phi'(t)\,n_{\text{body}} \right].
$$
Transforming to the space frame via $R^{(0)}(t) a_{\text{body}} = a_i$ and $R^{(0)}(t) n_{\text{body}} = \cos\Phi(t)\,n_i + \eta_i\sin\Phi(t)\,N_i$ and applying Duhamel's formula gives the exact $O(w)$ space-frame rotation vector across Turn $i$:
$$
\delta\theta_i = -\eta_i w \int_0^1 \left[ \frac{a_i}{\pi}\Phi'(t)\,a_i + \frac{3}{4}\operatorname{sgn}_i\delta m_i(t)\Phi'(t)\big(\cos\Phi(t)\,n_i + \eta_i\sin\Phi(t)\,N_i\big) \right] dt.
$$
By symmetry ($\Phi(1-t) = \pi - \Phi(t)$, $Z(1-t) = Z(t)$), $\int_0^1 \Phi'\,dt = \pi$ and $\int_0^1 \delta m_i(t)\Phi'(t)\cos\Phi(t)\,dt = 0$. For the $\sin\Phi$ integral, $\int_0^1 \Phi'\sin\Phi\,dt = 2$, and integration by parts with $Z(0) = Z(1) = 0$ yields
$$
\int_0^1 Z(t)\Phi'(t)\sin\Phi(t)\,dt = \big[-Z(t)\cos\Phi(t)\big]_0^1 + \int_0^1 \zeta(t)\cos\Phi(t)\,dt = K_{\Phi,\zeta}.
$$
Hence $\delta\theta_i = w\big(-\eta_i a_i a_i - \frac{3}{2}\operatorname{sgn}_i(\delta m + \lambda_i K) N_i\big)$. Similarly, the $O(w)$ centerline shift across Turn $i$ is $\lambda_i w\big(\frac{\operatorname{sgn}_i}{2} a_i + \eta_i h M_\Phi N_i\big)$ because $\int_0^1 \cos\Phi\,dt = 0$, and across Panel $i$ is $w\big((\delta m + g_i) T_{i+1}^{(0)} + \ell\,\delta\theta_{\text{cum},i} \times T_{i+1}^{(0)}\big)$. Composing the three turns and three panels (verified symbolically and by pure-rational arithmetic in verify_certificate.py, certificates P03--P05) yields (5), $\det J = 27/8$, and the unique solution (7). Summing $L = \sum w_i + \sum L_i = \sqrt{3} + w(3 + \varepsilon + 3\delta m + g_0 + g_1 + g_2) + O(w^2)$ yields (8). Since the closure map is $C^\infty$ in $(X, w)$ and $\det J \ne 0$, the Implicit Function Theorem gives the unique smooth branch $X(w)$ for all $w \in (0, w_0)$. $\square$

---

## 4. A Sufficient Global Embeddedness Criterion ($K_{\Phi,\zeta} < 1/3$, $g_0 = (1+K)\varepsilon$)

**Theorem 2 (Strict $C^\infty$ Embeddedness: a Sufficient Condition).** *Let $(\Phi, \zeta)$ be admissible with $K_{\Phi,\zeta} < 1/3$. Fix $\varepsilon \in (0, 1)$ and set $g_0 := (1 + K)\varepsilon$. Then there exists $w_1 \in (0, w_0]$ such that for every $w \in (0, w_1)$, the exact closed Möbius band $F: M_{\sqrt{3}+\delta(w)} \to \mathbb{R}^3$ of Theorem 1 is a strict $C^\infty$ embedding (globally injective, including on the boundary $|y| = 1/2$ and seam).*

*Proof.* Since $M_L$ is compact, it suffices to verify global injectivity across all pairs of regions (three flat panels and three turns) for all sufficiently small $w > 0$.

1. **Strip disjointness.** By (7), $g_0 = (1+K)\varepsilon > 0$ and $g_1 = g_2 = \frac{1+K}{2}\varepsilon > 0$. Between Turn $i$ (right ruling slope $\operatorname{sgn}_i m_0$) and Turn $i+1$ (left ruling slope $-\operatorname{sgn}_i m_0$, accounting for the seam flip $y \mapsto -y$), the minimum strip separation over $y \in [-1/2, 1/2]$ is $L_i - m_0 = w g_i + O(w^2) > 0$. Thus the six parameter zones are strictly disjoint except along their common join rulings (certificate P06).

2. **Panel--Panel separation.** Solving the $O(w)$ plane equations $(X - \gamma_i)\cdot N_i = 0$ for the heights $z_i(x, y)$ of Panels $0, 1, 2$ over the limiting equilateral triangle $\triangle$ with vertices $V_0 = (\frac{\sqrt{3}}{6}, \frac{1}{2})$, $V_1 = (-\frac{\sqrt{3}}{6}, -\frac{1}{2})$, $V_2 = (-\frac{\sqrt{3}}{2}, \frac{1}{2})$ yields exact affine functions (certificate P07):
   - $z_2(x, y) = 0 + O(w^2)$,
   - $z_0(x, y) = w\,h M_\Phi\Big(1 + \frac{1-\varepsilon}{2}(\sqrt{3}x - y)\Big) + O(w^2)$,
   - $z_1(x, y) = w\,h M_\Phi\Big(\frac{3+\varepsilon}{2} + \frac{1-\varepsilon}{2}(\sqrt{3}x + y)\Big) + O(w^2)$.
   Evaluating at the three vertices gives $(z_0 - z_2)/(w h M_\Phi) = (1, 1, \varepsilon)$ and $(z_1 - z_0)/(w h M_\Phi) = (1, \varepsilon, 1)$. By convexity of $\triangle$, $z_2(x, y) < z_0(x, y) < z_1(x, y)$ everywhere on $\triangle$ with minimum separation $w h M_\Phi \varepsilon + O(w^2) > 0$. Each flat panel is itself an affine isometry, hence injective.

3. **Turn self-injectivity.** On Turn $i$, $F(s, y) = \gamma(s) + y W(s)$ with $|\sigma_i| \le \|\zeta\|_\infty < 1$. Along the axial direction $a_i$, $F(s, y)\cdot a_i = 2\ell y + \frac{\operatorname{sgn}_i}{2} s + O(w s)$. Hence $F(s_1, y_1) = F(s_2, y_2)$ forces $|y_1 - y_2| \le \frac{\sqrt{3}}{4}|s_1 - s_2| + O(w|s_1 - s_2|)$. Since $W'(s) = 2\sigma_i(s) T(s)$, we have $|W(s)\cdot n_i| = O(w)$ and $|W(s)\cdot N_i| = O(w)$. Meanwhile, for fixed $y$,
   $$
   \partial_s(F\cdot n_i) = (1 + 2y\sigma_i) h\cos\Phi + O(w), \qquad \partial_s(F\cdot N_i) = (1 + 2y\sigma_i)\eta_i h\sin\Phi + O(w).
   $$
   Because $1 + 2y\sigma_i \ge 1 - \|\zeta\|_\infty > 0$, on $[0, t_{1/4}]$ ($\Phi \le \pi/4$) the $n_i$-component has derivative $\ge c_1 > 0$; on $[t_{3/4}, 1]$ ($\Phi \ge 3\pi/4$) it has derivative $\le -c_1 < 0$; and on $[t_{1/4}, t_{3/4}]$ the $N_i$-component has derivative of strict sign $\eta_i$ and magnitude $\ge c_1 > 0$. Since $|y_1 - y_2|(|W\cdot n_i| + |W\cdot N_i|) = O(w|s_1 - s_2|) \ll c_1|s_1 - s_2|$, no two distinct points in the same subinterval can collide; and for $s_1 \in [0, t_{1/4}]$ and $s_2 \in [t_{3/4}, 1]$, $(F(s_2, y_1) - F(s_1, y_1))\cdot(\eta_i N_i) = \Omega(w)$ dominates $(y_2 - y_1)(W(s_2)\cdot N_i) = O(w^2)$. Thus every Turn $i$ is globally injective.

4. **Turn vs Adjacent Panels.** Relative to Panel $i-1$ (unit normal $N_{i-1}$), at $t = 0$ we have $T_i(0)\cdot N_{i-1} = 0$ and $\frac{d}{dt}(T_i(t)\cdot N_{i-1}) = \kappa_i(t)(N_i(t)\cdot N_{i-1})$ has strict sign $\eta_i$ for $t \in (0, 1/2)$, while for $t \in [1/2, 1)$ we have $\eta_i T_i(t)\cdot N_{i-1} = h\sin\Phi(t) + O(w) > 0$. Since $1 + 2y\sigma_i > 0$, every interior point $t \in (0, 1)$ of Turn $i$ satisfies $\eta_i (F_i(t, y) - F_i(0, y))\cdot N_{i-1} > 0$, so Turn $i$ lies strictly on one side of Panel $i-1$ (and by the identical argument at $t = 1$, strictly on one side of Panel $i$).

5. **Turn vs Non-Adjacent Panel.** Consider Turn 2 relative to Panel 0 (which occupies $y_0 = (X - \gamma_0)\cdot U_0 \in [-1/2, 1/2]$). At $O(1)$, Turn 2 lies on $y_0 = -1/2$ with $W_2^{(0)}\cdot U_0 = 0$ and $n_2\cdot U_0 = -1$. Expanding $y_0(t, y) = -1/2 + w\,dy_0(t, y) + O(w^2)$ along Turn 2 via $W_2'(s) = 2\sigma_2(s)T_2(s)$ and Theorem 1 yields (certificate P08):
   $$
   \frac{dy_0(t, y)}{h} = \left(K(1+\varepsilon) + \frac{\varepsilon}{2} - g_0 - \frac{1}{2}\right) - (1+\varepsilon)\int_0^t \cos\Phi(u)\,du + y(1+\varepsilon)\!\left(K - 2\int_0^t \zeta(u)\cos\Phi(u)\,du\right).
   $$
   Because $\int_0^t \cos\Phi\,du \ge 0$ and $\zeta\cos\Phi \ge 0$ on $[0, 1]$ with total integral $K$, we have $|K - 2\int_0^t \zeta\cos\Phi\,du| \le K$. Substituting $|y| \le 1/2$ and $g_0 = (1+K)\varepsilon$ gives, uniformly for all $(t, y) \in [0, 1] \times [-1/2, 1/2]$,
   $$
   \frac{dy_0(t, y)}{h} \le -\frac{1 - 3K}{2} - \frac{1 - K}{2}\varepsilon < 0 \qquad (\text{since } K < 1/3).
   \tag{9}
   $$
   Thus Turn 2 projects strictly outside Panel 0 ($y_0 < -1/2$). By cyclic symmetry, Turn 0 projects strictly outside Panel 1 and Turn 1 strictly outside Panel 2.

6. **Turn vs Turn Separating Hyperplanes.** Consider Turn $i$ (exiting into Panel $i$ at $t = 1$) and Turn $i+1$ (entering from Panel $i$ at $t = 0$) in Panel $i$'s longitudinal coordinate $s_i = (X - \gamma_i)\cdot T_i$. Along Panel $i$, the tight vertex lies at $y_i = \pm 1/2$ where Turn $i$ ends at $s_i = m_0/2$ and Turn $i+1$ begins at $s_i = L_i - m_0/2 = m_0/2 + w g_i$. Along Turn $i$, $T_i^{(0)}(t)\cdot T_i = \frac{1}{4} - \frac{3}{4}\cos\Phi(t)$, which changes sign once from negative to positive, so the maximum of $s_i$ over $t \in [0, 1]$ is achieved at $t = 0$ or $t = 1$. Computing the endpoint difference at the tight boundary gives (certificate P09):
   $$
   s_i(1) - s_i(0) = w_i \int_0^1 (1 + \zeta(t))\!\left(\frac{1}{4} - \frac{3}{4}\cos\Phi(t)\right) dt + O(w^2) = w_i \frac{1 - 3K}{4} + O(w^2) > 0,
   $$
   so $s_i \le m_0/2$ on all of Turn $i$. Symmetrically, on Turn $i+1$, $T_{i+1}^{(0)}(t)\cdot T_i = \frac{1}{4} + \frac{3}{4}\cos\Phi(t)$, and
   $$
   s_i(1) - s_i(0) = w_{i+1} \int_0^1 (1 - \zeta(t))\!\left(\frac{1}{4} + \frac{3}{4}\cos\Phi(t)\right) dt + O(w^2) = w_{i+1}\frac{1 - 3K}{4} + O(w^2) > 0,
   $$
   so $s_i \ge m_0/2 + w g_i$ on all of Turn $i+1$. Hence the hyperplane $s_i = m_0/2 + \frac{1}{2}w g_i$ strictly separates Turn $i$ from Turn $i+1$ by distance $w g_i > 0$.

This exhausts all pairs of regions and proves $F$ is a strict $C^\infty$ embedding. $\square$

**Remark 2.1 (Scope of Theorem 2; added in Revision 2).** Theorem 2 is a sufficient condition for the particular choice $g_0 = (1+K)\varepsilon$. It is not a characterisation, and $K < 1/3$ is not claimed to be necessary for embeddedness.
1. *$g_0$ is free.* In Theorem 1, $g_0 > 0$ is a free parameter. Keeping $g_0$ free in Step 5, the same estimates ($\int_0^t \cos\Phi \ge 0$, $|K - 2\int_0^t \zeta\cos\Phi| \le K$, $|y| \le 1/2$) give
   $$
   \frac{dy_0(t, y)}{h} \le \frac{3K - 1}{2} + \frac{(3K + 1)\varepsilon}{2} - g_0,
   $$
   which reduces to (9) at $g_0 = (1+K)\varepsilon$ (certificate P23). For any $K$, choosing $g_0 > \frac{3K-1}{2} + \frac{(3K+1)\varepsilon}{2}$ makes this bound negative (certificate P24; for $K = 3/8$ and $\varepsilon = 1/100$ the threshold is $117/1600$). So $K < 1/3$ is not a barrier for Step 5. We have not checked whether the remaining steps (in particular Step 6, which as written uses $1 - 3K > 0$) can be completed for $K \ge 1/3$ with such $g_0$, so no embeddedness statement for $K \ge 1/3$ is claimed.
2. *A failed bound is not a piercing.* A positive Step 5 bound (as for $K \ge 1/3$ at $g_0 = (1+K)\varepsilon$; controls N03--N05) only means that the argument does not apply. It does not show that Turn 2 pierces Panel 0: entering the strip $y_0 > -1/2$ of Panel 0 is not by itself an intersection, since an intersection also needs the two surfaces to meet in the direction normal to Panel 0, which Step 5 does not examine. The maintainer's floating-point reconstruction of the band $\Phi = \pi t$, $\zeta = \frac{3}{4}\cos(\pi t)$ ($K = 3/8$), $\varepsilon = 0.01$, $g_0 = (1+K)\varepsilon$ found no self-intersection at $w = 0.005$ and $w = 0.001$. We have not proved this. (Our own exploratory point-cloud audit found piercing for the much larger constant profile $|\zeta| = 0.8$, $K = 1.6/\pi \approx 0.51$; see log.md. That is a single numerical observation, not a threshold.)
3. *Enlarging $g_0$ alone does not help the cosine family.* At $g_0 = \frac{3K-1}{2} + \frac{(3K+1)\varepsilon}{2}$, (8) gives $\delta/w = \frac{3(1+K)}{2} + \frac{(5K+3)\varepsilon}{2} + O(w)$, so the $\varepsilon \downarrow 0$ cost of this route is $6\pi^2(1+K)J_{\Phi,\zeta}$. It equals $12\pi^2(1-K)J_{\Phi,\zeta}$ at $K = 1/3$ and is larger for $K > 1/3$. For the cosine profiles $\zeta_c$ with $c > 2/3$, both $1 + c/2$ and $J(\Phi_0, \zeta_c)$ increase with $c$ (the series has positive coefficients), so this route does not beat $C_{\cos}(2/3)$ (certificate P25 checks $c = 3/4$).

---

## 5. Improved Upper Bounds: $12\pi^2$ (Cylindrical) and $C_{\cos}(2/3) < 86.426$ (Conical)

By Proposition 1 and Theorem 1, the exact bending energy of the embedded band of Theorem 2 satisfies
$$
E(F) = \sum_{i=0}^2 \frac{4}{3 w_i} \int_0^1 (\Phi'(t))^2 G(|\zeta(t)|)\,dt \cdot (1 + O(w)) = \frac{4\pi^2}{3 w}\left(2 + \frac{1}{1+\varepsilon}\right) J_{\Phi,\zeta}\,(1 + O(w)).
$$
Multiplying by $\delta(w) = w\big(3(1-K) + (3+K)\varepsilon\big) + O(w^2)$ (with $g_0 = (1+K)\varepsilon$) and taking $w \downarrow 0$ and then $\varepsilon \downarrow 0$ yields the master upper bound for every admissible $(\Phi, \zeta)$ with $K_{\Phi,\zeta} < 1/3$:
$$
\limsup_{\delta\downarrow 0} \delta B(\delta) \le 12\pi^2 (1 - K_{\Phi,\zeta})\, J_{\Phi,\zeta}.
\tag{10}
$$

**Smoothing Lemma.** *Let $\Phi_0(t) = \pi t$ and let $\zeta_0: [0, 1] \to (-1, 1)$ be any bounded piecewise-continuous odd function ($\zeta_0(1-t) = -\zeta_0(t)$, $\zeta_0 \ge 0$ on $[0, 1/2]$, $\|\zeta_0\|_\infty < 1$) with $K(\Phi_0, \zeta_0) < 1/3$. Define the $C^\infty$ flat-at-endpoints bump $\chi_\eta(t) := \exp(-\eta/(t(1-t)))$ on $(0, 1)$ (extended by $0$ at $0, 1$), set $\Phi_\eta'(t) := c_\eta \chi_\eta(t)$ with $c_\eta = \pi / \int_0^1 \chi_\eta$, and let $\zeta_\eta$ be a $C^\infty$ odd mollification of $\chi_\eta \zeta_0$ with $\|\zeta_\eta\|_\infty \le \|\zeta_0\|_\infty$. Then $(\Phi_\eta, \zeta_\eta)$ is admissible for all $\eta > 0$, and as $\eta \downarrow 0$,*
$$
K_{\Phi_\eta, \zeta_\eta} \to K(\Phi_0, \zeta_0), \qquad J_{\Phi_\eta, \zeta_\eta} \to \int_0^1 G(|\zeta_0(t)|)\,dt.
$$
*Proof.* On $(0, 1)$, $0 < \chi_\eta(t) \uparrow 1$ pointwise as $\eta \downarrow 0$, so $c_\eta \to \pi$ and $\Phi_\eta \to \Phi_0$ uniformly. Since $\|\zeta_\eta\|_\infty \le \|\zeta_0\|_\infty < 1$, $G(|\zeta_\eta|)$ is uniformly bounded by $G(\|\zeta_0\|_\infty) < \infty$ and converges almost everywhere to $G(|\zeta_0|)$. Dominated convergence gives both limits. $\square$

**Theorem 3 (Tilted-Panel Cylindrical Upper Bound).** *Taking $\zeta_0 \equiv 0$ ($K = 0 < 1/3$, $J = 1$) in (10) and the Smoothing Lemma gives*
$$
\limsup_{\delta\downarrow 0} \delta B(\delta) \le 12\pi^2 \in (118.43525281,\; 118.43525282) < 118.436.
$$
*Proof.* Immediate from (10) and pure-rational Machin $\pi$ bounds (certificates P01, P10). $\square$

**Theorem 4 (Conical Cosine-Turn Upper Bound).** *For $c \in (0, 2/3)$, taking $\Phi_0(t) = \pi t$ and $\zeta_c(t) = c\cos(\pi t)$ (already $C^\infty$ at $t = 1/2$) gives $K(\Phi_0, \zeta_c) = 2c\int_0^{1/2}\cos^2(\pi t)\,dt = c/2 < 1/3$ and*
$$
J(\Phi_0, \zeta_c) = \int_0^1 G(c|\cos(\pi t)|)\,dt = \frac{2}{\pi}\int_0^{\pi/2} \sum_{k=0}^\infty \frac{c^{2k}\cos^{2k}\phi}{2k+1}\,d\phi = \sum_{k=0}^\infty \frac{\binom{2k}{k}}{(2k+1)\,4^k} c^{2k}
$$
*by Tonelli's theorem and the Wallis integral $\frac{2}{\pi}\int_0^{\pi/2}\cos^{2k}\phi\,d\phi = \binom{2k}{k}/4^k$. Letting $c \uparrow 2/3$ in (10) gives*
$$
\limsup_{\delta\downarrow 0} \delta B(\delta) \le C_{\cos}(2/3) := 8\pi^2 \sum_{k=0}^\infty \frac{\binom{2k}{k}}{(2k+1)\,9^k} \in (86.425479449,\; 86.425479450) < 86.426.
\tag{11}
$$
*Similarly, taking constant $\zeta_0(t) = \frac{1}{2}\operatorname{sgn}(\frac{1}{2}-t)$ gives $K = 1/\pi < 1/3$, $G(1/2) = \ln 3$, and the elementary closed-form bound*
$$
\limsup_{\delta\downarrow 0} \delta B(\delta) \le 12\pi(\pi - 1)\ln 3 \in (88.697716,\; 88.697717) < 88.70.
$$
*Proof.* For $c = 2/3$, $c^2/4 = 1/9$, and since $\binom{2k}{k}/4^k \le 1$, the tail $\sum_{k \ge K_{\text{tail}}} \frac{\binom{2k}{k}}{(2k+1)9^k}$ is strictly bounded above by $\frac{1}{2K_{\text{tail}}+1}\sum_{k \ge K_{\text{tail}}}(4/9)^k = \frac{9}{5(2K_{\text{tail}}+1)}(4/9)^{K_{\text{tail}}}$. Pure-rational evaluation at $K_{\text{tail}} = 35$ (certificates P11--P13) certifies both enclosures. $\square$

---

## 6. Pure-Rational Certified Lower Bound $> 41.5817$

We now certify a sharpened lower bound using pure integer/rational arithmetic (zero floats). Following Schwartz [1, Proposition 2.2, Lemma 1.3, Section 2.3] and the weighted-deficit reduction of [6, Sections 3--10]:

1. Any smooth isometric embedding $F \in \mathcal{E}(M_{\sqrt{3}+\delta})$ admits a continuous ruling foliation $x = s + y m(s)$ ($m(s+L) = -m(s)$, $m$ is $2$-Lipschitz) and a perpendicular T-pattern of two disjoint rulings. Cutting at the first ruling ($t = m(0)$) gives upper chord $|XY| = \sqrt{1+t^2}$ and lower chords $|YZ| + |ZX| \ge \sqrt{5+t^2}$.
2. The convex functions $H(t) = \sqrt{1+t^2} + t$ and $D(t) = \sqrt{5+t^2} - t$ satisfy $H'(\ell) = 3/2$, $D'(\ell) = -3/4$, hence $H'(\ell) + 2D'(\ell) = 0$ and $H(t) + 2D(t) \ge H(\ell) + 2D(\ell) = 3\sqrt{3}$ (certificate P14). Thus the nonnegative deficits $h = L - t - |XY|$ and $d = L + t - |YZ| - |ZX|$ satisfy
   $$
   \int_0^L V\,ds = h + 2d \le 3L - H(t) - 2D(t) \le 3\delta, \qquad V := (1+\sigma)A + (1-\sigma)B,
   $$
   with $A = 1 - T\cdot p$ and $B = 2(1 - T\cdot q(s))$.
3. As $\delta \downarrow 0$, the limiting boundary lengths $(u(s), v(s))$ satisfy $|W|^2 - 1 - m^2 = 3u(v - 2\ell) = 0$ (certificate P15), forcing three tangent transitions at $s = 0, \ell, 2\ell$ with $1 + m^2 \to 4/3$ and projection radius $H_0 = \sqrt{3}/2$.
4. For any finite partition $0 = z_0 < z_1 < \dots < z_M = 1$ of $[0, 1]$, define
   $$
   R_{\mathcal{P}}(A, B) := \min_{0 \le j < M} G(z_j)\big[(1 - z_{j+1})\max(A, B) + (1 + z_{j+1})\min(A, B)\big].
   \tag{12}
   $$
   *Justification of (12):* On $[z_j, z_{j+1}]$, $G(z) \ge G(z_j)$ (since $G$ is increasing), and for $\mathrm{hi} = \max(A, B) \ge \mathrm{lo} = \min(A, B)$, the affine function $z \mapsto (1-z)\mathrm{hi} + (1+z)\mathrm{lo} = (\mathrm{hi}+\mathrm{lo}) - (\mathrm{hi}-\mathrm{lo})z$ is nonincreasing in $z$, hence achieves its exact minimum on $[z_j, z_{j+1}]$ at $z = z_{j+1}$. Therefore $G(|\sigma|) V \ge R_{\mathcal{P}}(A, B)$ for all $|\sigma| < 1$.
5. Applying Cauchy--Schwarz between (3) and $\int_0^L V\,ds \le 3\delta$ and passing to $\delta \downarrow 0$ yields
   $$
   \liminf_{\delta\downarrow 0} \delta B(\delta) \ge \frac{4}{9}\left[\int_0^\pi \big(f_{\mathcal{P}}(v) + 2 g_{\mathcal{P}}(v)\big)\,dv\right]^2,
   \tag{13}
   $$
   where $f_{\mathcal{P}}(v) = \sqrt{R_{\mathcal{P}}(\frac{3}{2}, \frac{3}{2}(1-|\cos v|))}$ and $g_{\mathcal{P}}(v) = \sqrt{R_{\mathcal{P}}(\frac{3}{4}(1+\cos v), \frac{3}{2}(1-\cos v))}$.

**Theorem 5 (Pure-Rational Certified Lower Bound).** *Using the 2,880-bin non-uniform rational partition $\mathcal{P}$ (step $1/2048$ on $[0, 15/16]$, $1/8192$ on $[15/16, 127/128]$, $1/65536$ on $[127/128, 1]$), dyadic range reduction for $G(z) = \frac{1}{2z}(m\ln 2 + 2\operatorname{atanh} u)$ ($u \in [0, 1/3)$), and exact alternating Taylor bounds for $\cos$ on $N = 1024$ cells of $[0, \pi/2]$ (using $f(\pi-v) = f(v)$ and $\cos(\pi-v) = -\cos v$), pure integer/rational arithmetic (certificates P17--P18) certifies*
$$
\liminf_{\delta\downarrow 0} \delta B(\delta) > 41.581734 > 41.58.
$$
*Remark.* Numerically, the exact continuum limit $M \to \infty$ of (13) is $\approx 41.679166$, so our pure-rational certificate captures $99.77\%$ of the entire local T-pattern ceiling while improving the proposers' $41.37$ ball-arithmetic bound by $> 0.21$.

---

## 7. Withdrawn in Revision 2: Former Theorem 6 (Conditional Reduction and Immersed-vs-Embedded Barrier)

Revision 1 stated a Theorem 6 claiming that $K_{\Phi,\zeta} < 1/3$ is the exact barrier between embedded and immersed 3-turn conical bands; that $C_{\text{emb,3-turn}} \approx 85.5867$ is the embedded 3-turn conical infimum (against $\approx 55.34$ without the constraint, with Turn 2 piercing Panel 0); a conditional lower bound $\liminf_{\delta\downarrow 0} \delta B(\delta) \ge 85.5867$ for 3-turn flat-panel asymptotics obeying $K \le 1/3 + o(1)$; and a Route A / Route B dichotomy. All of this is withdrawn:
- Theorem 2 is only a sufficient condition for the choice $g_0 = (1+K)\varepsilon$ (Remark 2.1). So $K < 1/3$ is not shown to be an exact barrier, and the reading of $K > 1/3$ as "immersed, with Turn 2 piercing Panel 0" is not established.
- The value $\approx 85.59$ was the infimum of $12\pi^2(1-K)J_{\Phi,\zeta}$ under the restriction $K \le 1/3$, which is not shown to be necessary for embeddedness. For the maintainer's band $\Phi_0 = \pi t$, $\zeta = \frac{3}{4}\cos(\pi t)$ ($K = 3/8$) with $\varepsilon = 1/100$ and $g_0 = (1+K)\varepsilon$, the limiting cost formula $\frac{4\pi^2}{3}\big(2 + \frac{1}{1+\varepsilon}\big)\big(3(1-K) + (3+K)\varepsilon\big)J$ lies in $(84.925767, 84.925768)$ (certificate P26), below $85.59$. The maintainer reports this band embedded at $w = 0.005$ and $w = 0.001$, and about $85.2$ for a smoothed, flat-ended version at $w = 0.001$.
- The conditional reduction and the Route A / Route B dichotomy relied on these statements and are withdrawn with them (controls N15, N16 reject the two withdrawn statements).

The main enclosure $41.5817 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) < 86.4255$ (Theorems 3--5) does not use the former Theorem 6.

**Open (not claimed).** If the $K = 3/8$ cosine band were proved embedded for all small $w$ and every small $\varepsilon > 0$ (with $g_0 = (1+K)\varepsilon$), then (10) would extend to it and give $\limsup_{\delta\downarrow 0} \delta B(\delta) \le 12\pi^2 \cdot \frac{5}{8}\, J(\Phi_0, \zeta_{3/4}) \in (83.700372, 83.700373)$ (certificate P26). We do not prove this. Whether the 3-turn conical family has any genuine embeddedness threshold in $K$ is open.

---

## 8. Verification and Sources

All 26 positive certificates (P01--P26) and 16 negative controls (N01--N16) are independently verified in verify_certificate.py using only Python 3 standard-library exact int and fractions.Fraction arithmetic (zero floats, failing closed with exit code 2 under python3 -O).

### References

[1] R. E. Schwartz, *The optimal paper Moebius band*, Annals of Mathematics **201** (2025), no. 1, DOI: 10.4007/annals.2025.201.1.5; author preprint arXiv:2308.12641v12 (https://arxiv.org/abs/2308.12641v12).
[2] R. E. Schwartz, *On Nearly Optimal Paper Moebius Bands*, arXiv:2412.00572v1 (https://arxiv.org/abs/2412.00572v1).
[3] B. E. Brown and R. E. Schwartz, *The Crisscross and the Cup: Two Short 3-Twist Paper Moebius Bands*, arXiv:2310.10000v1 (https://arxiv.org/abs/2310.10000v1).
[4] N. O. Kirby and E. Fried, *Gamma-limit of a model for the elastic energy of an inextensible ribbon*, arXiv:1307.3540v1 (https://arxiv.org/abs/1307.3540v1).
[5] A. Moore and T. J. Healey, *Computation of Unconstrained Elastic Equilibria of Complete Möbius Bands and their Stability*, Nonlinearity, arXiv:1509.00147v2 (https://arxiv.org/abs/1509.00147v2).
[6] X. Zhang and Z. Cui, *Bending a nearly shortest Möbius band*, Physics Commons PC-91198 (Issue #10714) and pinned materials at https://github.com/DelicateNorman/short-mobius-bending/tree/6f5f96976f3732bca04a4854d95cd27ded0f4839.
