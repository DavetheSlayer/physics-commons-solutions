# Certified Partial Progress on PC-91255: Unclamped Vertical, In-Plane, and Topological Stability of the Teardrop–Heart Elastic Figure-Eight Knot

## 1. Setup and Notation

We consider Miura's Conjecture 6.1 (Physics Commons **PC-91255**, Issue #11229): whether there exist thicknesses $r_j \downarrow 0$ and $H^2$-local minimizers $\gamma_j$ of the bending energy
$$
B(\gamma) = \int_0^1 |\gamma''(s)|^2\,ds
$$
among unit-speed $H^2(\mathbb{R}/\mathbb{Z}, \mathbb{R}^3)$ embeddings of figure-eight knot type $4_1$ with thickness $\Delta[\gamma_j] \ge r_j$, converging strongly in $H^2$ (after rigid motions) to the normalized planar teardrop–heart curve $\gamma_{TH}^*(s) = \Gamma(Ls)/L$, with local $H^2$-neighborhoods allowed to shrink with $j$.

Following Miura (2026, Section 3), we work at the unnormalized scale of $\Gamma$ (total arclength $L$, dilated thickness $\delta_j = L r_j$). Because dilation by $L$ multiplies $B$ by $L^{-1}$ and preserves both strong $H^2$-convergence and local minimality, all variational statements are equivalent at scale $L$.

Write $d_\alpha(t) = \sqrt{1 - \alpha\sin^2 t}$ and $b(m) = \pi - \arcsin(1/\sqrt{2m})$. Let $m \in (2/3, 1)$ and $h \in (0, 1)$ be the unique roots of
$$
F_m(m) := \int_0^{b(m)} \frac{1 - 2m\sin^2 t}{d_m(t)}\,dt = 0, \qquad
F_h(h) := \int_{-\pi/4}^{5\pi/4} \frac{\cos(2t)}{d_h(t)}\,dt = 0.
$$
Set
$$
\lambda = 4m - 2, \qquad k_0 = \sqrt{\lambda}, \qquad R = \sqrt{\frac{2 - h}{2m - 1}}, \qquad b = b(m), \qquad F_0 = 2\left(1 - \frac{h}{R^2}\right).
$$
The planar teardrop arc $T : [-b, b] \to \mathbb{R}^2$ and heart arc $H : [-\pi/4, 5\pi/4] \to \mathbb{R}^2$ (embedded in $\mathbb{R}^2 \times \{0\} \subset \mathbb{R}^3$) are
$$
T(u) = \left(\int_0^u \frac{1 - 2m\sin^2 t}{d_m(t)}\,dt,\; -2\sqrt{m}\cos u - k_0\right), \qquad -b \le u \le b,
$$
$$
H(u) = R \int_{-\pi/4}^u \frac{(\cos(2t), -\sin(2t))}{d_h(t)}\,dt, \qquad -\pi/4 \le u \le 5\pi/4.
$$
Concatenating $T$ then $H$ with both parameters increasing produces the closed unit-speed curve $\Gamma : \mathbb{R}/L\mathbb{Z} \to \mathbb{R}^2 \times \{0\}$ of total length $L = 2(\ell_T + \ell_H)$, where $\ell_T = \int_0^b d_m(t)^{-1}\,dt$ and $\ell_H = \int_{-\pi/4}^{\pi/2} R\,d_h(t)^{-1}\,dt$ are the half-arc lengths.

Let $s_1$ denote Join 1 ($T(b) = H(-\pi/4) = P_0 = (0,0)$ with unit tangent $\tau(s_1) = (0, +1)$) and $s_2$ denote Join 2 ($H(5\pi/4) = T(-b) = P_0 = (0,0)$ with unit tangent $\tau(s_2) = (0, -1)$). Beside the tangential double point $P_0$, $\Gamma$ has exactly two transverse double points $P_R = (x_R, y_R)$ ($x_R > 0$) and $P_L = (-x_R, y_R)$, symmetric across the $y$-axis. On the right half of each arc (oriented from midpoint $s = 0$ to Join 1 at $s = \ell$, so $u \in [0, b]$ on $T$ and $\tau = \pi/2 - u \in [0, 3\pi/4]$ on $H$), let $c_T \in (0, \ell_T)$ and $c_H \in (0, \ell_H)$ be the arclengths of $P_R$.

All numerical enclosures below are certified by the standalone pure-Python exact dyadic rational-interval verifier `verify_certificate.py` (112-bit integer arithmetic, zero floats, zero third-party imports, Picard-verified Taylor ODE integration, and Taylor-Lagrange quadrature).

### Relation to the earlier submission #12070

The earlier accepted submission [#12070](https://github.com/OpenRSI-Foundation/physics-commons/issues/12070) by Y. Sultan Abylkairov ([proof.md at the pinned commit](https://github.com/sultan11th/physics-commons-research/blob/6a793690a4b1716741e8a3d3e287445bd843d80e/pc-91255/proof.md)) already treats the vertical and in-plane second variations with free slopes at $P_0$ (Propositions 7.1 and 7.2), the corrected in-plane contact form (Lemma 4.1 and Section 5), and the coupling between the tilt at $P_0$ and the crossing gaps (equation (6.2) and Lemma 6.1). Its coercivity bounds are stronger than the semidefiniteness statements below, and it proves existence of local minimizers for every sufficiently small thickness. Priority for these overlapping results belongs to #12070. Section 8 states precisely which results of this package overlap and which go beyond that submission and [Miura (arXiv:2610.32320v2)](https://arxiv.org/abs/2610.32320v2). Miura's Proposition 3.3 classifies nearby knots, and his Lemma 4.1 and Proposition 4.2 give lower-energy spatial competitors.

---

## 2. Theorem 1 (Exact Geometry, Force Balance, and Virial Identity)

**Theorem 1.**
1. *Certified parameters.* The unique roots $m \in (2/3, 1)$, $h \in (0, 1)$, the crossing parameters $(u_T^*, u_H^*) \in (0, b) \times (\pi/4, \pi/2)$, and the derived geometric constants satisfy the rigorous enclosures:
   - $m \in [0.73118302,\, 0.73118303]$, $h \in [0.84362724,\, 0.84362726]$,
   - $L \in [16.51830118,\, 16.51830651]$, $B(\Gamma) \in [15.2750042,\, 15.2750074]$,
   - $F_0 = 2(1 - h/R^2) \in [1.32536525,\, 1.32536532] > 1.325$,
   - $u_H^* \in [1.444812,\, 1.444814]$, $P_R = (x_R, y_R)$ with $x_R \in [0.4916619,\, 0.4918304]$ and $y_R \in [-1.3064024,\, -1.3063869]$,
   - $c_T \in [1.739294,\, 1.739699]$, $c_H \in [0.496802,\, 0.497057]$.
2. *Elastica equation, $C^2$ regularity, and exact curvature-derivative jump.* With left unit normal $\nu = (-\tau_y, \tau_x)$, the signed curvatures are $k_T(u) = 2\sqrt{m}\cos u$ and $k_H(u) = -2 d_h(u)/R$. Both arcs satisfy the free-elastica Euler–Lagrange equation
   $$
   2 k'' + k^3 - \lambda k = 0
   $$
   with the same multiplier $\lambda = 4m - 2$ and constant internal force vectors $F = (k^2 - \lambda)\tau + 2k'\nu$:
   $$
   F_T = (2, 0), \qquad F_H = \left(\frac{2h}{R^2},\, 0\right).
   $$
   At both joins $s_1$ and $s_2$, $\Gamma$ is $C^2$ with $k_T(\pm b) = k_H(-\pi/4) = k_H(5\pi/4) = -k_0$, while $k'$ has the exact jump discontinuity
   $$
   [k']_{s_1} = k_H'(-\pi/4) - k_T'(b) = -\frac{h}{R^2} - (-1) = 1 - \frac{h}{R^2} = \frac{F_0}{2} > 0,
   $$
   and identically $[k']_{s_2} = k_T'(-b) - k_H'(5\pi/4) = 1 - h/R^2 = F_0/2 > 0$.
3. *Global first variation and exact virial identity.* For $\mathcal{J}(\gamma) = B(\gamma) + \lambda\,\mathrm{Length}(\gamma)$ and every $X \in H^2(\mathbb{R}/L\mathbb{Z}, \mathbb{R}^3)$,
   $$
   \delta \mathcal{J}(\Gamma)[X] = -F_0\big(X_x(s_1) - X_x(s_2)\big).
   $$
   In particular, testing $X = \Gamma$ (infinitesimal dilation) yields the exact virial identity
   $$
   B(\Gamma) = \lambda L.
   $$

**Proof.**
1. Direct differentiation gives $|T'(u)| = d_m(u)^{-1}$ and $|H'(u)| = R\,d_h(u)^{-1}$, with unit tangents
   $$
   \tau_T(u) = \big(1 - 2m\sin^2 u,\; 2\sqrt{m}\sin u\,d_m(u)\big), \qquad
   \tau_H(u) = \big(\cos(2u),\; -\sin(2u)\big).
   $$
   Differentiating in arclength ($\partial_s = d_m \partial_u$ on $T$ and $\partial_s = (d_h/R)\partial_u$ on $H$) yields $k_T = 2\sqrt{m}\cos u$ and $k_H = -2 d_h(u)/R$. A second differentiation gives:
   - On $T$: $k_T' = -2\sqrt{m}\sin u\,d_m(u)$ and $k_T'' = -2\sqrt{m}\cos u\,(1 - 2m\sin^2 u) = (2m - 1)k_T - \frac{1}{2}k_T^3$, so $2k_T'' + k_T^3 - \lambda k_T = 0$ since $\lambda = 4m - 2$.
   - On $H$: $k_H' = (h/R^2)\sin(2u)$ and $k_H'' = (2h/R^3) d_h(u)\cos(2u) = \frac{2-h}{R^2} k_H - \frac{1}{2} k_H^3$. Since $R^2 = (2-h)/(2m-1)$, we have $2(2-h)/R^2 = 4m - 2 = \lambda$, so $2k_H'' + k_H^3 - \lambda k_H = 0$.
   Consequently $F' = (2k'' + k^3 - \lambda k)\nu = 0$ on each arc. Evaluating at the midpoints $T(0)$ ($\tau=(1,0)$, $k=2\sqrt{m}$, $k'=0$) and $H(\pi/2)$ ($\tau=(-1,0)$, $k=-2\sqrt{1-h}/R$, $k'=0$) gives $F_T = (4m - (4m-2), 0) = (2, 0)$ and $F_H = (-(4(1-h)/R^2 - (4m-2)), 0) = (2h/R^2, 0)$.
2. At $u = \pm b$, $\sin b = 1/\sqrt{2m}$, $\cos b = -\sqrt{1 - 1/(2m)}$, and $d_m(b) = 1/\sqrt{2}$, so $k_T(\pm b) = -\sqrt{4m - 2} = -k_0$ and $k_T'(\pm b) = \mp 1$. At $u = -\pi/4, 5\pi/4$, $d_h = \sqrt{1 - h/2}$, so $k_H = -2\sqrt{(1-h/2)/R^2} = -\sqrt{4m-2} = -k_0$, and $k_H'(-\pi/4) = -h/R^2$, $k_H'(5\pi/4) = +h/R^2$. Thus $[k'] = 1 - h/R^2 = F_0/2 > 0$ at both joins.
3. On each smooth arc $I \in \{T, H\}$, integration by parts gives
   $$
   \delta \mathcal{J}_I(\Gamma)[X] = \int_I \big(2\Gamma'' \cdot X'' + (\lambda - 3k^2)\tau \cdot X'\big)\,ds = \big[2\Gamma'' \cdot X' - F_I \cdot X\big]_{\partial I}.
   $$
   Summing over $T$ and $H$ for $X \in H^2(\mathbb{R}/L\mathbb{Z}, \mathbb{R}^3)$, the $2\Gamma'' \cdot X'$ terms cancel at both joins because $\Gamma$ is $C^2$ and $X \in C^1$, leaving
   $$
   \delta \mathcal{J}(\Gamma)[X] = -(F_T - F_H) \cdot \big(X(s_1) - X(s_2)\big) = -F_0\big(X_x(s_1) - X_x(s_2)\big).
   $$
   Taking $X = \Gamma$, scaling gives $\delta \mathcal{J}(\Gamma)[\Gamma] = -B(\Gamma) + \lambda L$, while the right-hand side vanishes because $\Gamma(s_1) = \Gamma(s_2) = (0, 0)$. Hence $B(\Gamma) = \lambda L$.
4. The root enclosures for $m, h$ follow from strict Intermediate Value Theorem sign changes of $F_m$ and $F_h$; the crossing enclosure follows from the 1D reduction $y_T(u_T) = y_H(u_H) \iff u_T = \arccos((-k_0 - y_H(u_H))/(2\sqrt{m}))$ and a strict IVT sign change of $G(u_H) = x_T(u_T(u_H)) - x_H(u_H)$ (`verify_certificate.py`, Checks 01–18). $\square$

---

## 3. Theorem 2 (Classification of the Unclamped Vertical Second Variation)

For any periodic vertical variation $z \in H^2(\mathbb{R}/L\mathbb{Z})$, the rescaled affine variation $\tilde{\gamma}_\varepsilon = \frac{L}{\mathrm{Length}(\Gamma + \varepsilon z e_3)}(\Gamma + \varepsilon z e_3)$ has exact total length $L$ and exact second variation of bending energy (using Theorem 1's virial identity $B(\Gamma)/L = \lambda$):
$$
\frac{1}{2}\frac{d^2}{d\varepsilon^2}\Big|_{\varepsilon=0} B(\tilde{\gamma}_\varepsilon) = Q(z) := \int_0^L \Big((z'')^2 + V(z')^2\Big)\,ds, \qquad V = \frac{\lambda - 3k^2}{2}.
$$
In contrast to the proposer's Theorem B, which imposed clamping $z = z' = 0$ at both joins $s_1, s_2$, and consistently with the earlier coercivity bound of #12070 (Proposition 7.1), we classify $Q$ on the **full unclamped periodic space** $H^2(\mathbb{R}/L\mathbb{Z})$, requiring only $C^1$ continuity across $s_1$ and $s_2$ together with the scalar contact height equalities.

**Theorem 2.** *Decompose $H^2(\mathbb{R}/L\mathbb{Z}) = H^2_{\mathrm{even}} \oplus H^2_{\mathrm{odd}}$ under reflection across the $y$-axis (which is $Q$-orthogonal). Denote by $f_T = z_T'$ on $[0, \ell_T]$ and $f_H = z_H'$ on $[0, \ell_H]$ the slopes on the right half-arcs (oriented from midpoint $s = 0$ to Join 1 at $s = \ell$), so $C^1$ continuity across Join 1 is $f_T(\ell_T) + f_H(\ell_H) = 0$.*

1. **Even unclamped sector** ($f_T(0) = f_H(0) = 0$, $f_T(\ell_T) + f_H(\ell_H) = 0$; $z(s_1) = z(s_2)$ holds automatically):
   - Without the crossing tie $z_T(c_T) = z_H(c_H)$, $Q$ has negative index $1$ and kernel $\operatorname{span}\{1, y\}$ (vertical translation and rigid $x$-axis rotation).
   - With the crossing tie $z_T(c_T) = z_H(c_H)$ (equivalently $z_T(-c_T) = z_H(-c_H)$), $Q$ is **positive semidefinite** (negative index $0$) with kernel **exactly** $\operatorname{span}\{1, y\}$.
2. **Odd unclamped sector** ($z_T(0) = z_H(0) = 0$, $z_T(\ell_T) = z_H(\ell_H)$, $f_T(\ell_T) + f_H(\ell_H) = 0$):
   - With the $P_0$ height tie $z(s_1) = z(s_2) = 0$ ($\int_0^{\ell_T} f_T = \int_0^{\ell_H} f_H = 0$) and the crossing tie $z_T(c_T) = z_H(c_H)$ ($\int_0^{c_T} f_T = \int_0^{c_H} f_H$), and **unclamped** slope $\alpha = f_T(\ell_T) = -f_H(\ell_H) \in \mathbb{R}$, $Q$ is **positive semidefinite** (negative index $0$) with kernel **exactly** $\operatorname{span}\{x\}$ (rigid $y$-axis rotation). Specifically, the exact slope stiffness for $\alpha = 1$ satisfies
     $$
     K_{\mathrm{slope}} \in [1.7901983,\, 1.9560946] > 0 \qquad (2K_{\mathrm{slope}} \in [3.5803967,\, 3.9121891]).
     $$
   - **Without** the $P_0$ height tie ($z(s_1) = -z(s_2)$ free), even with the crossing tie $z_T(c_T) = z_H(c_H)$ imposed, $Q$ has negative index **exactly $1$**.
3. **Full unclamped $H^2(\mathbb{R}/L\mathbb{Z})$ classification.** With all three scalar contact height equalities ($z(s_1) = z(s_2)$, $z_T(c_T) = z_H(c_H)$, $z_T(-c_T) = z_H(-c_H)$) and **unclamped** slopes at $P_0$, $Q$ is **positive semidefinite** with kernel **exactly** the 3-dimensional space of infinitesimal rigid vertical motions $\operatorname{span}\{1, x, y\}$.

**Proof.**
Let $A_{\mathrm{vert}} = -\partial_s^2 + V$ on each right half-arc. Notice that $A_{\mathrm{vert}} \tau = -\frac{1}{2} F$, so $Y = dy/ds = \tau_y$ satisfies $A_{\mathrm{vert}} Y = 0$ on both half-arcs, with $Y_T(0) = 0, Y_T(\ell_T) = +1$ (no interior zeros on $(0, \ell_T)$) and $Y_H(0) = 0, Y_H(\ell_H) = -1$ (one simple interior zero at $u = 0$).

*Part 1 (Even unclamped sector — exact analytic reduction to clamped).*
Because $Y_T(\ell_T) = +1$ and $Y_H(\ell_H) = -1$, the rigid $x$-axis rotation slope $Y = (Y_T, Y_H)$ satisfies $Y_T(\ell_T) + Y_H(\ell_H) = 0$. Given any even unclamped $f = (f_T, f_H)$ with $f_T(0) = f_H(0) = 0$ and $f_T(\ell_T) = -f_H(\ell_H) = \alpha$, decompose $f = \tilde{f} + \alpha Y$. Then $\tilde{f}$ is **clamped**: $\tilde{f}_T(0) = \tilde{f}_T(\ell_T) = \tilde{f}_H(0) = \tilde{f}_H(\ell_H) = 0$. Integrating by parts using $A_{\mathrm{vert}} Y = 0$ and $Y_T'(\ell_T) = k_T(\ell_T) N_{T,y}(\ell_T) = 0$, $Y_H'(\ell_H) = 0$:
$$
\langle \tilde{f}, Y \rangle_Q = 2\big[\tilde{f}_T Y_T'\big]_0^{\ell_T} + 2\big[\tilde{f}_H Y_H'\big]_0^{\ell_H} = 0, \qquad
Q(Y) = 2\big[Y_T Y_T'\big]_0^{\ell_T} + 2\big[Y_H Y_H'\big]_0^{\ell_H} = 0.
$$
Hence $Q(f) = Q(\tilde{f})$ identically. Moreover, $\int_{c_T}^{\ell_T} Y_T\,ds = -y_R = \int_{c_H}^{\ell_H} Y_H\,ds$, so $\tilde{f}$ and $f$ have the exact same crossing height jump. By Sturm oscillation for $D_T, D_H$ (Dirichlet–Dirichlet $A_{\mathrm{vert}}$), $D_T$ has index $0$ and $D_H$ has index $1$, both invertible. The crossing-jump representer $w = (D_T^{-1}\mathbf{1}_{[c_T,\ell_T]}, -D_H^{-1}\mathbf{1}_{[c_H,\ell_H]})$ has squared norm $S_T + S_H$, where our pure-rational ODE certificate gives $S_T + S_H \in [-2.1598828, -2.1305880] < -2 < 0$ (`verify_certificate.py`, Check 21). Thus the form-orthogonal hyperplane (crossing tie) is strictly positive definite on clamped $\tilde{f}$, proving Part 1.

*Part 2 (Odd unclamped sector — exact Schur complement $K_{\mathrm{slope}} > 0$).*
Let $Z_T, Z_H$ solve $A_{\mathrm{vert}} Z = 0$ with $Z(0) = 1, Z'(0) = 0$. Our ODE certificate gives $Z_T(\ell_T) \in [-4.4701266, -4.4701141] < 0$ and $Z_H(\ell_H) \in [-0.6429957, -0.6429526] < 0$ (Checks 19–20). By Sturm oscillation (each has an odd number of interior zeros, at most $1$ on $T$ and at most $2$ on $H$ since adding $f(\ell)=0$ reduces index by at most $1$), both Neumann–Dirichlet operators are invertible with index $1$. On the clamped odd subspace ($\alpha = 0$) with $\int_0^{\ell_T} f_T = \int_0^{\ell_H} f_H = 0$, the exact horizontal tangent components $X_T = dx_T/ds$ and $X_H = dx_H/ds$ satisfy $A_{\mathrm{vert}} X_T = -1$, $A_{\mathrm{vert}} X_H = h/R^2$, $X'(0) = 0$, $X(\ell) = 0$, $\int_0^\ell X = 0$, and $q(X_T) = q(X_H) = 0$. By the index-1 null-vector lemma on each half-arc, the clamped odd form with $P_0$ tie is positive semidefinite with kernel $\operatorname{span}\{(X_T, 0), (0, X_H)\}$; imposing the crossing tie forces equal coefficients, leaving kernel $\operatorname{span}\{(X_T, X_H)\}$.

Now unclamp $\alpha = f_T(\ell_T) = -f_H(\ell_H) \in \mathbb{R}$, adding one dimension to a positive-semidefinite space. The unclamped form is positive semidefinite with the same kernel $\operatorname{span}\{(X_T, X_H)\}$ if and only if the single scalar minimum
$$
K_{\mathrm{slope}} := \min\left\{ q_T(f_T) + q_H(f_H) : \int_0^{\ell_T} f_T = \int_0^{\ell_H} f_H = 0,\; \int_0^{c_T} f_T = \int_0^{c_H} f_H,\; f_T(\ell_T) = 1,\; f_H(\ell_H) = -1 \right\}
$$
is strictly positive. Its Euler–Lagrange equations are $A_{\mathrm{vert}} f_T = c_1 + \mu\mathbf{1}_{[0,c_T]}$ and $A_{\mathrm{vert}} f_H = c_2 - \mu\mathbf{1}_{[0,c_H]}$ with $f'(0) = 0$, $f_T(\ell_T) = 1$, $f_H(\ell_H) = -1$. Pairing with $X_T$ (noting $X_T'(\ell_T) = k_T(\ell_T)N_{T,x}(\ell_T) = +k_0$ and $\int_0^{c_T} X_T = x_R$) gives
$$
k_0 = \langle f_T, X_T \rangle_{q_T} = \mu x_R \implies \mu = \frac{k_0}{x_R} \quad \text{exactly!}
$$
Let $u_T = Z_T/Z_T(\ell_T)$, $u_H = Z_H/Z_H(\ell_H)$ (so $A_{\mathrm{vert}} u = 0$, $u'(0) = 0$, $u(\ell) = 1$) and let $p_T, p_H$ solve $A_{\mathrm{vert}} p = \mathbf{1}_{[0,c]}$ with $p'(0) = 0, p(\ell) = 0$. By Green's identities against $X_T, X_H$ (verified in Checks 22–25), $\int_0^{\ell_T} u_T = k_0$, $\int_0^{\ell_T} p_T = -x_R$, $\int_0^{\ell_H} u_H = -(R^2/h)k_0$, and $\int_0^{\ell_H} p_H = (R^2/h)x_R$, so $f_T = u_T + \mu p_T - c_1 X_T$ and $f_H = -u_H - \mu p_H + c_2(R^2/h)X_H$ automatically satisfy $\int_0^{\ell} f = 0$. Using Green's identity $\int_0^c u = -p'(\ell)$ and solving for $c_1 + c_2(R^2/h)$ from the crossing tie yields the exact closed-form Schur complement
$$
K_{\mathrm{slope}} = \big(u_T'(\ell_T) + u_H'(\ell_H)\big) + 2\mu\big(p_T'(\ell_T) + p_H'(\ell_H)\big) - \mu^2\left(\int_0^{c_T} p_T + \int_0^{c_H} p_H\right).
$$
Our pure-rational ODE certificate gives $K_{\mathrm{slope}} \in [1.7901983, 1.9560946] > 1.79 > 0$ (Check 26), proving positive semidefiniteness and exact kernel $\operatorname{span}\{x\}$.

Finally, dropping the single scalar constraint $z(s_1) = 0$ can increase the negative index by at most $1$. The explicit admissible odd witness $f_T^*(u) = a_0 + a_1\cos u + \frac{1}{2}\cos(2u)$, $f_H^*(\tau) = b_0 + \cos\tau + \cos(2\tau)$ (with $(a_0, a_1, b_0)$ uniquely determined by the invertible $3\times 3$ interval linear system enforcing $f_T^*(\ell_T) + f_H^*(\ell_H) = 0$, $z_T^*(\ell_T) = z_H^*(\ell_H)$, and $z_T^*(c_T) = z_H^*(c_H)$) satisfies $z^*(s_1) = -z^*(s_2) \in [1.539986, 1.542679] \ne 0$ and $Q(f^*) \in [-3.627802, -3.603063] < -1 < 0$ (Checks 27–28). Hence the negative index without the $P_0$ height tie is **exactly $1$**.

Part 3 follows immediately by summing the orthogonal even and odd sectors. $\square$

---

## 4. Theorem 3 (In-Plane Second Variation and Corrected Clasp Geometric Stiffness)

Parameterize unit-speed planar perturbations of $\Gamma$ by tangent angle $\theta_\varepsilon(s) = \theta(s) + \varepsilon \eta(s)$ with $\eta \in H^1(\mathbb{R}/L\mathbb{Z})$. Then $\gamma_\varepsilon'(s) = (\cos\theta_\varepsilon, \sin\theta_\varepsilon)$ is unit-speed for all $\varepsilon$, with curvature $k_\varepsilon = k + \varepsilon \eta'$ and exact bending energy $B(\gamma_\varepsilon) = B(\Gamma) + 2\varepsilon\int k\eta'\,ds + \varepsilon^2\int(\eta')^2\,ds$. Introducing the constant-force Lagrangian
$$
\mathcal{L}(\gamma) = B(\gamma) + F_T \cdot \int_T \gamma'\,ds + F_H \cdot \int_H \gamma'\,ds,
$$
integration by parts using $F_I \cdot \nu = 2k'$ shows $\delta \mathcal{L}(\Gamma)[\eta] = 0$ identically for all $\eta \in H^1(\mathbb{R}/L\mathbb{Z})$, and the exact second variation is
$$
\frac{1}{2}\frac{d^2}{d\varepsilon^2}\Big|_{\varepsilon=0} \mathcal{L}(\gamma_\varepsilon) = Q_{\mathrm{plane}}(\eta) := \int_0^L \left((\eta')^2 + \frac{\lambda - k^2}{2}\eta^2\right)\,ds.
$$

**Theorem 3.**
1. **Fixed-$P_0$ in-plane stability (corollary of #12070).** On the subspace $\mathcal{V}_0 = \{\eta \in H^1(\mathbb{R}/L\mathbb{Z}) : \int_T \eta\,\nu\,ds = 0,\; \int_H \eta\,\nu\,ds = 0\}$ (both arcs closed at $P_0$), $Q_{\mathrm{plane}}$ is **positive semidefinite** with kernel **exactly** $\operatorname{span}\{1\}$ (rigid planar rotation). This follows from #12070, Lemma 4.1, Section 5 and Proposition 7.2, as shown after the alternative proof below.
2. **Sliding-$P_0$ clasp geometric stiffness.** On the larger subspace $\mathcal{V}_{\mathrm{slide}} = \{\eta \in H^1(\mathbb{R}/L\mathbb{Z}) : \int_T \eta\,\nu_x\,ds = 0,\; \int_H \eta\,\nu_x\,ds = 0,\; \int_{T+H} \eta\,\nu_y\,ds = 0\}$ (total curve closed, $X_x(s_1) = X_x(s_2)$, relative vertical slide $\Delta y(\eta) := X_y(s_1) - X_y(s_2) = \int_T \eta\,\nu_y\,ds$ free), define
   $$
   Q_{\mathrm{plane}}^{\mathrm{total}}(\eta) := Q_{\mathrm{plane}}(\eta) + \frac{1}{4} F_0 k_0 (\Delta y(\eta))^2 + \frac{F_0}{2}\big(\eta(s_1)+\eta(s_2)\big)\Delta y(\eta) - \frac{F_0}{4k_0}\big(\eta(s_1)-\eta(s_2)\big)^2 .
   $$
   Then $Q_{\mathrm{plane}}^{\mathrm{total}}$ is **positive semidefinite** on all of $\mathcal{V}_{\mathrm{slide}}$ with kernel **exactly** $\operatorname{span}\{1, k\}$ (rigid planar rotation and infinitesimal reparametrization). No rotation gauge is required. This is the contact-corrected form of #12070, Section 5, where Proposition 7.2 proves the stronger coercivity bound $0.15$ modulo the symmetries.

Part 1 concerns the uncorrected form $Q_{\mathrm{plane}}$. Part 2 also applies to the corrected form on $\mathcal{V}_0 \subset \mathcal{V}_{\mathrm{slide}}$, where its kernel is $\operatorname{span}\{1\}$.

**Lemma 3.1 (second-order contact expansion).** *Let $\gamma_\varepsilon$ be a family of closed unit-speed planar curves of length $L$ with*
$$
\theta_\varepsilon(s)=\theta(s)+\varepsilon\eta(s)+\frac{\varepsilon^2}{2}\zeta(s),
$$
*where $\eta\in\mathcal{V}_{\mathrm{slide}}$ and $\eta,\zeta$ are $C^2$ on each closed arc $T,H$. Let $p_i(\varepsilon)=\gamma_\varepsilon(s_i)$ and write the two strands near $P_0$ as graphs $x_1(y),x_2(y)$ over the $y$-axis. For fixed sufficiently small $y_0>0$ and small $\varepsilon$, let $m(\varepsilon)$ be the local minimum of $x_1-x_2$ on $|y-p_{2,y}|\le y_0$. Then*
$$
B(\gamma_\varepsilon)-B(\Gamma)+F_0\,m(\varepsilon)=\varepsilon^2 Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)+o(\varepsilon^2).
$$
*In particular, if the strands maintain planar tangential contact to second order, $m(\varepsilon)=o(\varepsilon^2)$, the coefficient of $\varepsilon^2$ in $B(\gamma_\varepsilon)-B(\Gamma)$ is $Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)$. The form extends by continuity to all of $\mathcal{V}_{\mathrm{slide}}$.*

**Proof of Lemma 3.1.** For every closed curve,
$$
\mathcal{L}(\gamma)=B(\gamma)+(F_T-F_H)\cdot(p_1-p_2)=B(\gamma)+F_0(p_1-p_2)_x .
$$
Since $p_1=p_2$ at $\Gamma$ and $\delta\mathcal{L}(\Gamma)=0$, the second-order angle term $\zeta$ does not contribute, and
$$
B(\gamma_\varepsilon)-B(\Gamma)=\varepsilon^2Q_{\mathrm{plane}}(\eta)-F_0(p_1-p_2)_x+o(\varepsilon^2).
$$
As a graph over $y$, a strand has $dx/dy=\cot\theta$ and $d^2x/dy^2=-\kappa/\sin^3\theta$. At both joins $\cot\theta_\varepsilon(s_i)=-\varepsilon\eta(s_i)+O(\varepsilon^2)$. At $\varepsilon=0$, $-\kappa/\sin^3\theta$ equals $+k_0$ at $s_1$ and $-k_0$ at $s_2$, and it changes by $O(\varepsilon)$. Put $\eta_i=\eta(s_i)$ and
$$
Y=y-\frac{p_{1,y}+p_{2,y}}{2}.
$$
For $Y=O(\varepsilon)$, Taylor expansion gives $\Delta_y^{\mathrm{exact}}:=p_{1,y}-p_{2,y}=\varepsilon\Delta y(\eta)+O(\varepsilon^2)$ and
$$
x_1-x_2=(p_1-p_2)_x+k_0Y^2-\varepsilon(\eta_1-\eta_2)Y+\frac{\varepsilon^2}{2}(\eta_1+\eta_2)\Delta y(\eta)+\frac{k_0}{4}\varepsilon^2(\Delta y(\eta))^2+o(\varepsilon^2).
$$
Completing the square yields
$$
x_1-x_2=(p_1-p_2)_x+k_0(Y-Y_\varepsilon)^2+\varepsilon^2\left[\frac{k_0}{4}(\Delta y)^2+\frac12(\eta_1+\eta_2)\Delta y-\frac{(\eta_1-\eta_2)^2}{4k_0}\right]+o(\varepsilon^2),
$$
where $Y_\varepsilon=\varepsilon(\eta_1-\eta_2)/(2k_0)$ and $\Delta y=\Delta y(\eta)$. To pass to the minimum, note that $x_1-x_2$ is strictly convex in $Y$ near $P_0$ for small $\varepsilon$, with second derivative at least $k_0/2$, and its $Y$-derivative at $Y=0$ is $O(\varepsilon)$. Thus its minimizer is $O(\varepsilon)$, which justifies inserting the expansion. Rearranging and subtracting $F_0(p_1-p_2)_x$ proves the lemma (Checks 43–44). $\square$

**Proof of Theorem 3.**
Let $A_{\mathrm{plane}} = -\partial_s^2 + \frac{\lambda - k^2}{2}$. The elastica equation $2k'' + k^3 - \lambda k = 0$ is **identically** $A_{\mathrm{plane}} k = 0$ on both $T$ and $H$. Decompose $\eta$ into even ($\eta(-s) = \eta(s)$) and odd ($\eta(-s) = -\eta(s)$) parts on each half-arc; this is $Q_{\mathrm{plane}}$-orthogonal and separates the closure constraints cleanly.

*Even in-plane sector (closed-form analytic proof).*
Here $\eta_T'(0) = \eta_H'(0) = 0$, continuity at both joins is $\eta_T(\ell_T) = \eta_H(\ell_H)$, the $\nu_x = -\tau_y$ integrals vanish automatically, and the two constraints of $\mathcal{V}_0$ are $\int_0^{\ell_T} \eta_T \tau_{T,x}\,ds = 0$ and $\int_0^{\ell_H} \eta_H \tau_{H,x}\,ds = 0$.
- On $T$: $k_T(u) = 2\sqrt{m}\cos u$ solves $A_{\mathrm{plane}} k_T = 0$ with $k_T'(0) = 0$, has **exactly one** interior zero ($u = \pi/2 \in (0, b)$), and ends at $k_T(b) = -k_0 < 0$. By Sturm oscillation, the Neumann–Dirichlet operator on $[0, \ell_T]$ has index $1$ and nullity $0$.
- On $H$: $k_H(u) = -2d_h(u)/R < 0$ solves $A_{\mathrm{plane}} k_H = 0$ with $k_H'(0) = 0$ and **zero** zeros on $[0, \ell_H]$. By Sturm oscillation, the Neumann–Dirichlet operator on $[0, \ell_H]$ is strictly positive definite (index $0$, nullity $0$).
- Coupled join stiffness at $\eta_T(\ell_T) = \eta_H(\ell_H) = 1$:
  $$
  \frac{k_T'(\ell_T)}{k_T(\ell_T)} + \frac{k_H'(\ell_H)}{k_H(\ell_H)} = \frac{-1}{-k_0} + \frac{+h/R^2}{-k_0} = \frac{1 - h/R^2}{k_0} = \frac{F_0}{2k_0} > 0
  $$
  (certified in $[0.68912438, 0.68912443]$, Check 29). Since the boundary stiffness is strictly positive, unclamping $\eta_T(\ell_T) = \eta_H(\ell_H)$ adds no negative or zero eigenvalues: on the coupled even space $\mathcal{E}$, $Q_{\mathrm{plane}}$ has **index $1$ and nullity $0$**.
- Now observe that $A_{\mathrm{plane}}(1) = \frac{\lambda - k^2}{2} = -\frac{1}{2} F_x \tau_x$, i.e. $-\tau_{T,x}$ on $T$ and $-(h/R^2)\tau_{H,x}$ on $H$. Hence for every $\eta \in \mathcal{E} \cap \mathcal{V}_0$,
  $$
  \langle \eta, \mathbf{1} \rangle_{Q_{\mathrm{plane}}} = -2\int_0^{\ell_T} \eta_T \tau_{T,x}\,ds - \frac{2h}{R^2}\int_0^{\ell_H} \eta_H \tau_{H,x}\,ds = 0,
  $$
  while $Q_{\mathrm{plane}}(\mathbf{1}) = \lambda L - B(\Gamma) = 0$. By the index-1 null-vector lemma, $Q_{\mathrm{plane}} \ge 0$ on $\mathcal{E} \cap \mathcal{V}_0$ with kernel **exactly** $\operatorname{span}\{\mathbf{1}\}$.

*Odd in-plane sector of $Q_{\mathrm{plane}}$ (strictly positive definite even unconstrained).*
Here $\eta_T(0) = \eta_H(0) = 0$ and continuity at Join 1, where both right half-arcs end, is $\eta_T(\ell_T) = \eta_H(\ell_H)$; the values at Join 2 are the negatives. Let $g_T, g_H$ solve $A_{\mathrm{plane}} g = 0$ with $g(0) = 0, g'(0) = 1$. Our pure-rational Picard-verified ODE certificate establishes $g_T > 0$ on $(0, \ell_T]$, $g_H > 0$ on $(0, \ell_H]$ (so both Dirichlet–Dirichlet operators have index $0$), verifies the exact Wronskians $W(k_T, g_T) = 2\sqrt{m}$ and $W(k_H, g_H) = -2\sqrt{1-h}/R$, and certifies the coupled boundary stiffness
$$
\frac{g_T'(\ell_T)}{g_T(\ell_T)} + \frac{g_H'(\ell_H)}{g_H(\ell_H)} \in [0.33834163,\, 0.33834777] > 0.338 > 0
$$
(Checks 30–34). Hence $Q_{\mathrm{plane}}$ is **strictly positive definite** on the entire coupled odd in-plane space (even before imposing the $\nu_x$ closure constraints). This completes the alternative proof of Part 1. Part 1 also follows directly from #12070:

*Derivation of Part 1 from #12070.* Let $\eta\in\mathcal V_0$. Then $\Delta y(\eta)=0$, and the definition of the corrected form in Part 2, which is the form $Q_{\mathrm{in}}$ of #12070, Lemma 4.1 and Section 5, gives
$$
Q_{\mathrm{plane}}(\eta)=Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)+\frac{F_0}{4k_0}\big(\eta(s_1)-\eta(s_2)\big)^2
$$
(Check 56). The added term is nonnegative because $F_0>0$ and $k_0>0$. Thus $\eta\in\mathcal V_{\mathrm{slide}}$, and the functions $\mathbf 1$ and $k$ lie in $\mathcal V_{\mathrm{slide}}$. Since $k$ is not constant, $\mathbf 1$ and $k$ are linearly independent in $L^2$, so there are unique constants $A,B$ for which $\varphi=\eta-A\mathbf 1-Bk$ satisfies $\int_0^L\varphi\,ds=\int_0^L k\varphi\,ds=0$. Thus $\varphi$ lies in the space $\mathcal X_{\mathrm{in}}$ of #12070, Section 5 (where $\nu_x=-\tau_y$ and $\nu_y=\tau_x$). By the symmetry identities in the proof of Part 2 below, which use only integration by parts and do not use Part 1, and by Proposition 7.2 of #12070,
$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)=Q_{\mathrm{plane}}^{\mathrm{total}}(\varphi)\ge 0.15\,\|\varphi\|_{L^2}^2\ge 0.
$$
Hence $Q_{\mathrm{plane}}(\eta)\ge0$. If equality holds, then $\varphi=0$, so $\eta=A\mathbf 1+Bk$; since $\Delta y(\eta)=2B=0$, we get $B=0$. Conversely, $\mathbf 1\in\mathcal V_0$ and $Q_{\mathrm{plane}}(\mathbf 1)=0$. Therefore the kernel is $\operatorname{span}\{\mathbf 1\}$.

*Part 2 (Sliding-$P_0$ clasp stiffness — corrected form).*
First, the earlier form, which retained only $\frac14 F_0k_0(\Delta y)^2$, is not positive semidefinite on $\mathcal{V}_{\mathrm{slide}}$. Both $\mathbf 1$ and $k$ lie in $\mathcal{V}_{\mathrm{slide}}$: for $\mathbf 1$ this follows because each arc has endpoints with the same coordinates, and for $k$ because $\tau'=k\nu$, so $\int_T k\nu\,ds=(0,2)$ and $\int_H k\nu\,ds=(0,-2)$. Hence
$$
\eta_*=\mathbf 1+\frac{k}{2k_0}\in\mathcal{V}_{\mathrm{slide}},\qquad \Delta y(\eta_*)=\frac1{k_0}.
$$
The integration-by-parts identities below give $Q_{\mathrm{plane}}(k)=F_0k_0$, $\langle k,\mathbf 1\rangle=-F_0$ and $Q_{\mathrm{plane}}(\mathbf 1)=0$, and therefore
$$
Q_{\mathrm{plane}}(\eta_*)+\frac14F_0k_0(\Delta y(\eta_*))^2=-\frac{3F_0}{4k_0}+\frac{F_0}{4k_0}=-\frac{F_0}{2k_0}\in[-0.68912905,-0.68911964]<0
$$
(Check 41). The old pairing of $k$ with $\mathbf 1$ is $-F_0\ne0$, so $k$ is not in the old kernel. The earlier positive-semidefiniteness statement was written only in the gauge $\eta(s_1)+\eta(s_2)=0$, which excludes $\eta_*$; however, the earlier claim about the kernel on all of $\mathcal{V}_{\mathrm{slide}}$ is false, and even within that gauge the old form omits the tilt term of Lemma 3.1 in the odd sector.

*Symmetries of the corrected form.* For every $\eta\in H^1(\mathbb{R}/L\mathbb{Z})$, integration by parts with $A_{\mathrm{plane}}k=0$ gives
$$
\langle\eta,k\rangle_{Q_{\mathrm{plane}}}=-[k']_{s_1}\eta(s_1)-[k']_{s_2}\eta(s_2)=-\frac{F_0}{2}\big(\eta(s_1)+\eta(s_2)\big).
$$
For $\eta\in\mathcal{V}_{\mathrm{slide}}$, using $A_{\mathrm{plane}}\mathbf 1=-\frac12F_x\tau_x$ and $\int_H\eta\tau_x\,ds=-\Delta y(\eta)$,
$$
\langle\eta,\mathbf 1\rangle_{Q_{\mathrm{plane}}}=-\frac{F_0}{2}\Delta y(\eta).
$$
Write $\langle\cdot,\cdot\rangle_{\mathrm{total}}$ for the symmetric bilinear form of $Q_{\mathrm{plane}}^{\mathrm{total}}$. Since $k(s_1)=k(s_2)=-k_0$ and $\Delta y(k)=2$,
$$
\langle\eta,k\rangle_{\mathrm{total}}
=-\frac{F_0}{2}\big(\eta(s_1)+\eta(s_2)\big)+\frac{F_0k_0}{2}\Delta y(\eta)
+\frac{F_0}{2}\big(\eta(s_1)+\eta(s_2)\big)-\frac{F_0k_0}{2}\Delta y(\eta)=0,
$$
$$
\langle\eta,\mathbf 1\rangle_{\mathrm{total}}=-\frac{F_0}{2}\Delta y(\eta)+\frac{F_0}{2}\Delta y(\eta)=0
$$
(Check 45).

*Separation into sectors.* For even $\eta$, $\eta(s_1)=\eta(s_2)$; for odd $\eta$, $\eta(s_2)=-\eta(s_1)$ and $\Delta y(\eta)=0$. The correction terms therefore have no mixed even–odd products (Check 46). If $\eta$ is odd and $\alpha=\eta(s_1)$, then
$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)=Q_{\mathrm{plane}}(\eta)-\frac{F_0}{k_0}\alpha^2.
$$

*Even sector.* Let $\eta\in\mathcal{V}_{\mathrm{slide}}$ be even and set $\tilde\eta=\eta-\frac{\Delta y(\eta)}{2}k$. Then $\Delta y(\tilde\eta)=0$, and the total vertical closure gives $\int_H\tilde\eta\,\nu_y\,ds=0$. Thus $\tilde\eta\in\mathcal{V}_0$. By the symmetry identities,
$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)=Q_{\mathrm{plane}}^{\mathrm{total}}(\tilde\eta)=Q_{\mathrm{plane}}(\tilde\eta)\ge0,
$$
using Part 1. Equality holds if and only if $\tilde\eta\in\operatorname{span}\{\mathbf 1\}$, that is, $\eta\in\operatorname{span}\{\mathbf 1,k\}$.

*Odd sector, with the closure constraints.* The corrected odd form is **not** positive on the unconstrained odd space. Define $\xi$ on both right half-arcs by $\xi_I=g_I/g_I(\ell_I)$ and extend it oddly. Then $\xi(s_1)=1$, and
$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\xi)=2\left(\frac{g_T'(\ell_T)}{g_T(\ell_T)}+\frac{g_H'(\ell_H)}{g_H(\ell_H)}\right)-\frac{F_0}{k_0}
\in[-0.70156558,-0.70155322]<0
$$
(Check 52). The factor 2 accounts for the symmetric left half-arcs. We now impose the two horizontal closure constraints $\int_0^{\ell_I}\eta_I\tau_{I,y}\,ds=0$, $I\in\{T,H\}$.

On each right half-arc let $q_I$ be the restriction of the planar quadratic form, so $Q_{\mathrm{plane}}=2(q_T+q_H)$, and write primes for derivatives in the half-arc direction. Here $\tau_{I,y}$ denotes the actual global component of $\tau$; on $H$ this differs in sign from the half-arc slope $Y_H$ of Theorem 2. Define
$$
\psi_I=\frac{2\tau_{I,y}-x_Ik_I}{\lambda},\qquad u_I=\frac{g_I}{g_I(\ell_I)},\qquad \beta_I=u_I'(\ell_I).
$$
In the global orientation, $\tau_x'=-k\tau_y$ and $\tau_y'=k\tau_x$, whence
$$
\frac{d}{ds}(2\tau_y-xk)=k\tau_x-xk',\qquad
\frac{d^2}{ds^2}(2\tau_y-xk)=-k^2\tau_y-xk''.
$$
Using $2k''+k^3-\lambda k=0$ gives $A_{\mathrm{plane}}\psi_I=\tau_{I,y}$. Reversing direction on $H$ does not change the second derivative. At both midpoints and at Join 1, $x=0$. At the midpoints $\tau_y=0$, and at Join 1 both strands have $\tau_y=1$ and $\tau_x=0$. Consequently
$$
\psi_I(0)=0,\qquad \psi_I(\ell_I)=\frac2\lambda,\qquad \psi_I'(\ell_I)=0.
$$
Set $p_I=\psi_I-\frac2\lambda u_I$, so $p_I(0)=p_I(\ell_I)=0$ and $A_{\mathrm{plane}}p_I=\tau_{I,y}$. Define
$$
J_I:=\int_0^{\ell_I}\psi_I\tau_{I,y}\,ds=\frac1\lambda\int_0^{\ell_I}(2-3\tau_{I,x}^2)\,ds.
$$
The second equality follows from $\frac{d}{ds}(x\tau_x)=\tau_x^2-xk\tau_y$ in the global orientation, since $x=0$ at both endpoints (on $H$ the reversed integral only changes the overall sign of this vanishing boundary term). Green's identities give
$$
q_I(u_I,u_I)=\beta_I,\qquad q_I(p_I,u_I)=0,\qquad q_I(\psi_I,\psi_I)=J_I,
$$
$$
\int_0^{\ell_I}u_I\tau_{I,y}\,ds=-p_I'(\ell_I)=\frac{2\beta_I}{\lambda},\qquad
P_I:=\int_0^{\ell_I}p_I\tau_{I,y}\,ds=q_I(p_I,p_I)=J_I-\frac{4\beta_I}{\lambda^2}>0.
$$
The last sign holds because $p_I\not\equiv0$ vanishes at both endpoints and the Dirichlet–Dirichlet operator has index 0; it is also certified in Checks 47 and 49.

Let
$$
w_I=u_I+\mu_Ip_I,\qquad \mu_I=-\frac{2\beta_I}{\lambda P_I}.
$$
Then $w_I(0)=0$, $w_I(\ell_I)=1$, $\int_0^{\ell_I}w_I\tau_{I,y}\,ds=0$, and
$$
q_I(w_I,w_I)=\beta_I+\mu_I^2P_I=\frac{\beta_IJ_I}{P_I}
$$
(Checks 48 and 50). Extend $w$ oddly to the whole curve.

Now take any odd $\eta\in\mathcal{V}_{\mathrm{slide}}$, put $\alpha=\eta(s_1)$ and $\zeta=\eta-\alpha w$. Then $\zeta_I(0)=\zeta_I(\ell_I)=0$ and $\int_0^{\ell_I}\zeta_I\tau_{I,y}\,ds=0$, so
$$
q_I(\zeta_I,w_I)=\zeta_I(\ell_I)w_I'(\ell_I)+\mu_I\int_0^{\ell_I}\zeta_I\tau_{I,y}\,ds=0.
$$
Therefore
$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)=Q_{\mathrm{plane}}(\zeta)+\alpha^2K_{\mathrm{odd}},\qquad
K_{\mathrm{odd}}=2\sum_{I\in\{T,H\}}\frac{\beta_IJ_I}{P_I}-\frac{F_0}{k_0}
\in[1.02655062,\,1.02659029]>0
$$
by Check 51. By Part 1, $Q_{\mathrm{plane}}(\zeta)>0$ for $\zeta\ne0$. Hence the corrected form is strictly positive definite on the odd part of $\mathcal{V}_{\mathrm{slide}}$. Summing the two sectors proves Part 2.

Finally, if $a\mathbf 1+bk\in\mathcal{V}_0$, then $2b=\Delta y(a\mathbf 1+bk)=0$, so the corrected kernel on $\mathcal{V}_0$ is $\operatorname{span}\{\mathbf 1\}$. $\square$

---

## 5. Theorem 4 (Topological Forced Opposite-Crossing Sign and a Vertical Clasp Pairing Identity)

**Theorem 4.**
1. **Topological forced crossing structure (due to Miura).** There exists $\eta_0 > 0$ such that for every $C^1$-embedded figure-eight knot $\gamma : \mathbb{R}/L\mathbb{Z} \to \mathbb{R}^3$ with $\|\gamma - \Gamma\|_{C^1} < \eta_0$:
   - Inside a small ball $B_\rho(P_0)$, the two strands near $s_1$ and $s_2$ are $C^1$-graphs over the $y$-axis forming an even 2-strand braid $\sigma_1^{2n}$, and their $xy$-projection must contain at least one crossing with Strand 1 over Strand 2 and at least one crossing with Strand 1 under Strand 2.
   - At the two transverse crossings $P_R$ and $P_L$, the over/under crossing signs must be **opposite**: either ($T$ over $H$ at $P_R$ and $H$ over $T$ at $P_L$) or ($H$ over $T$ at $P_R$ and $T$ over $H$ at $P_L$).
   This part follows from Miura (arXiv:2610.32320v2), Proposition 3.3. In Step 3 of its proof, Miura shows that if the same constituent arc passes over at both $P_L$ and $P_R$, the knot is the unknot; hence for a figure-eight knot the crossing signs at $P_L$ and $P_R$ are opposite. The statement near $P_0$ also follows from Steps 2 and 3 of that proof, combined with the observation included in the proof below. The diagram argument given here is an alternative proof of the same statements.
2. **Vertical pairing identity, with a heuristic contact-force interpretation.** Let $u_{\mathrm{rel}} \in H^2(\mathbb{R}/L\mathbb{Z})$ be the odd clamped relative-rotation mode $u_{\mathrm{rel}}|_T = x_T$, $u_{\mathrm{rel}}|_H = -x_H$, which satisfies $Q(u_{\mathrm{rel}}) = 0$, $u_{\mathrm{rel}}(s_i) = u_{\mathrm{rel}}'(s_i) = 0$ ($i = 1, 2$), and simultaneously opens both transverse crossings when $T$ is over $H$ at $P_R$ ($\Delta_R(u_{\mathrm{rel}}) = +2x_R > 0$, $\Delta_L(u_{\mathrm{rel}}) = -2x_R < 0$). Then for **every** odd $w \in H^2_{\mathrm{odd}}(\mathbb{R}/L\mathbb{Z})$ with $w(s_1) = w(s_2) = 0$,
   $$
   \langle w, u_{\mathrm{rel}} \rangle_Q = 4 k_0\, w_T'(\ell_T).
   $$
   Consequently, if an admissible profile satisfies $w_T'(\ell_T)>0$, then $\frac{d}{dt}\big|_{t=0}Q(w+t\,u_{\mathrm{rel}})=8k_0w_T'(\ell_T)>0$.

   *Heuristic interpretation.* Suppose there were a limiting odd outer profile of alternating clasp equilibria with $T$ over $H$ at $P_R$, and suppose this profile had $w_T'(\ell_T)>0$. The identity would then suggest that opening the transverse crossings costs energy, consistently with compressive contact forces at $P_R$ and $P_L$. This package establishes neither such an equilibrium, nor a limiting profile $w$ with $w_T'(\ell_T)>0$, nor contact multipliers. Thus the identity alone does not prove that the contact forces are compressive. The hypotheses are symmetric under $w\mapsto -w$, which reverses the sign of the pairing (Check 53).

   This identity follows from the earlier coupling identity of #12070, equation (6.2): with $\chi=\tau_x$ on $T$ and $\chi=0$ on $H$, that equation states $\mathcal B(\omega,\chi)=k_0\,c(\omega)$ for slopes $\omega$ integrating to zero over each arc, where $c(\omega)=\omega(s_1)+\omega(s_2)$. The slope of $u_{\mathrm{rel}}$ is $2\chi-\tau_x$, and $\tau_x$ pairs to zero with such slopes. For odd $w$ as above, the corresponding sum of slopes is $2w_T'(\ell_T)$.

**Proof.**
1. For sufficiently small $\eta_0$, outside small balls around $P_0, P_L, P_R$ the $xy$-projection of $\gamma$ is embedded, with exactly one transverse crossing in each of the $P_L, P_R$ balls, while inside $B_\rho(P_0)$ both strands have tangents close to $(0, \pm 1, 0)$ and hence are $C^1$-graphs over the $y$-axis (a 2-strand braid $\sigma_1^{k}$; $k$ is even because Join 1 connects bottom-right to top-right and Join 2 connects top-left to bottom-left).
   - If Strand 1 were strictly above (or strictly below) Strand 2 at every $(x,y)$-crossing inside $B_\rho(P_0)$, a vertical isotopy (Reidemeister II moves) would remove all crossings inside $B_\rho(P_0)$, leaving a 2-crossing diagram of the unknot, contradicting $[\gamma] = 4_1$.
   - If $T$ were over $H$ at both $P_R$ and $P_L$ (or under $H$ at both), the subarc of $T$ between $P_L$ and $P_R$ (passing through $T(0)$) would have no other crossings and lie strictly above (or below) $H$ at both endpoints. A single Reidemeister II move would remove both $P_L$ and $P_R$, reducing $\gamma$ to the plat closure of the 2-strand braid $\sigma_1^{2n}$ (bottom endpoints joined by an unlinked arc $T$, top endpoints joined by an unlinked arc $H$). Rotating the top cap $H$ by $-2n\pi$ around the $y$-axis untwists $\sigma_1^{2n}$ to $\sigma_1^0$, yielding the unknot — again contradicting $[\gamma] = 4_1$.
   *Relation of the statement near $P_0$ to Miura.* The even number of crossings and the representation as graphs over $y$ are in Miura, Proposition 3.3, proof, Step 2. After a small perturbation to a regular projection, as there, let $D(y)=(x_1-x_2,z_1-z_2)(y)$. Near the two ends of the local diagram, $x_1-x_2>0$ and $D$ is close to the positive horizontal axis, because strand 1 is $x=+k_0y^2/2+\cdots$ and strand 2 is $x=-k_0y^2/2+\cdots$. If Strand 1 were over Strand 2 at every local projected crossing, $D$ would avoid the ray $\{x=0,\,z<0\}$; if Strand 1 were always under, $D$ would avoid $\{x=0,\,z>0\}$. In either case the continuous change of argument of $D$ would be less than $\pi$ in absolute value, and close to zero. The total signed number $q$ of half-twists in Miura (3.26) would then vanish. By his Step 3, $q=0$ gives the unknot, contradicting $[\gamma]=4_1$.
2. For any odd $w \in H^2_{\mathrm{odd}}$ with $w(0) = w(\ell) = 0 on each half-arc and $C^1$ continuity $w_H'(\ell_H) = -w_T'(\ell_T)$ at Join 1, integrate by parts using $A_{\mathrm{vert}} X_T = -1$, $A_{\mathrm{vert}} X_H = h/R^2$, $X_T''(0) = X_H''(0) = 0$, and $X_T'(\ell_T) = X_H'(\ell_H) = +k_0$:
   $$
   \int_0^{\ell_T} (w_T'' X_T' + V_T w_T' X_T)\,ds = \big[w_T' X_T'\big]_0^{\ell_T} + \int_0^{\ell_T} w_T'(-1)\,ds = k_0 w_T'(\ell_T) - 0 = +k_0 w_T'(\ell_T),
   $$
   $$
   \int_0^{\ell_H} (w_H'' X_H' + V_H w_H' X_H)\,ds = \big[w_H' X_H'\big]_0^{\ell_H} + \int_0^{\ell_H} w_H'\left(\frac{h}{R^2}\right)\,ds = +k_0 w_H'(\ell_H) = -k_0 w_T'(\ell_T).
   $$
   Doubling for both half-arcs and subtracting gives $\langle w, u_{\mathrm{rel}} \rangle_Q = 2(k_0 w_T'(\ell_T)) - 2(-k_0 w_T'(\ell_T)) = 4 k_0 w_T'(\ell_T)$ (verified independently by direct quadrature in Checks 36–37). $\square$

---

## 6. Theorem 5 (Explicit Competitor and No-Uniform-Neighborhood Obstruction)

**Theorem 5.** *There exists an explicit clamped vertical variation $z_{\mathrm{open}} \in H^2(\mathbb{R}/L\mathbb{Z})$ with $z_{\mathrm{open}} = z_{\mathrm{open}}' = 0$ at $s_1, s_2$ such that $Q(z_{\mathrm{open}}) < -3.89 < 0$, $\Delta_R(z_{\mathrm{open}}) > 1$, and $\Delta_L(z_{\mathrm{open}}) < -1$. Consequently, for every fixed $\rho > 0$ and all sufficiently small thicknesses $r > 0$, there exists an admissible unit-speed $4_1$ embedding $\tilde{\gamma}$ of thickness $\ge r$ with $\|\tilde{\gamma} - \gamma_{TH}^*\|_{H^2} < \rho$ and $B(\tilde{\gamma}) < B(\gamma_{TH}^*) - c_0 \rho^2$ (for a universal constant $c_0 > 0$). In particular, any sequence of $H^2$-local minimizers $\gamma_j \to \gamma_{TH}^*$ strongly in $H^2$ at thicknesses $r_j \downarrow 0$ must have local minimality radii $\rho_j \to 0$.*

The conclusion $\rho_j\to0$ follows from Miura (arXiv:2610.32320v2), Lemma 4.1 and Proposition 4.2, by letting the rotation angle of the teardrop tend to zero, as detailed at the end of this section. This package adds the explicit clamped witness and its certified enclosures.


**Proof.**
Define the clamped even vertical profile $z_{\mathrm{even}}$ via $f_T \equiv 0$ on $[0, \ell_T]$ and $f_H(\tau) = \sin(4\tau/3)$ on $[0, 3\pi/4]$ (so $f_H(0) = f_H(3\pi/4) = 0$ identically), with $z_{\mathrm{even}}=0$ at the joins. Since $z_{T,\mathrm{even}}\equiv 0$, $z_{H,\mathrm{even}}(\ell_H)=0$ and $f_H(\tau)=\sin(4\tau/3)\ge 0$,
$$
z_{H,\mathrm{even}}(c_H)=-\int_{c_H}^{\ell_H} f_H\,ds<0, \qquad
\Delta_{\mathrm{even}}=z_{T,\mathrm{even}}(c_T)-z_{H,\mathrm{even}}(c_H)=\int_{c_H}^{\ell_H} f_H\,ds>0.
$$
Our pure-rational quadrature certifies
$$
Q(z_{\mathrm{even}}) \in [-3.8913275,\, -3.8913222] < -3.89 < 0, \qquad
\Delta_{\mathrm{even}} = z_{T,\mathrm{even}}(c_T) - z_{H,\mathrm{even}}(c_H) \in [2.893411,\, 2.894458] > 0
$$
(Checks 38 and 54). Now set $z_{\mathrm{open}} := z_{\mathrm{even}} + 4\, u_{\mathrm{rel}}$. Because $Q(u_{\mathrm{rel}}) = 0$ and $z_{\mathrm{even}} \perp_Q u_{\mathrm{rel}}$ (even vs. odd), we have $Q(z_{\mathrm{open}}) = Q(z_{\mathrm{even}}) < -3.89 < 0$, while
$$
\Delta_R(z_{\mathrm{open}}) = \Delta_{\mathrm{even}} + 8 x_R \in [6.827111,\, 6.828694] > 1, \qquad
\Delta_L(z_{\mathrm{open}}) = \Delta_{\mathrm{even}} - 8 x_R \in [-1.040828,\, -1.039244] < -1
$$
(Check 39). With the smaller coefficient $c=1$, both gaps would be positive, by Check 55. Since $z_{\mathrm{open}}$ and $z_{\mathrm{open}}'$ vanish at both joins $s_1, s_2$, by standard $H^2$ cutoff approximation we may replace $z_{\mathrm{open}}$ by a smooth $\tilde{z}$ that vanishes identically on a small neighborhood $U_0$ of $\{s_1, s_2\}$ while preserving $Q(\tilde{z}) < -3.8$, $\Delta_R(\tilde{z}) > 1$, and $\Delta_L(\tilde{z}) < -1$.

For small $\varepsilon > 0$, the rescaled curve $\Gamma_\varepsilon = \frac{L}{\mathrm{Length}(\Gamma + \varepsilon\tilde{z}e_3)}(\Gamma + \varepsilon\tilde{z}e_3)$ is identical to $\Gamma$ (up to scaling $1 - O(\varepsilon^2)$) on $U_0$, separates $T$ over $H$ by $> \varepsilon$ at $P_R$ and $H$ over $T$ by $> \varepsilon$ at $P_L$, and satisfies $B(\Gamma_\varepsilon) = B(\Gamma) + \varepsilon^2 Q(\tilde{z}) + O(\varepsilon^3) < B(\Gamma) - 3\varepsilon^2$. Resolving the single tangential double point $P_0$ inside $U_0$ by an alternating 2-crossing clasp of thickness $r \ll \varepsilon^2$ (perturbing $B$ by $o_r(1)$ and $H^2$-distance by $o_r(1)$ as $r \downarrow 0$ with $\varepsilon$ fixed) produces a unit-speed $4_1$ embedding $\tilde{\gamma}_{r,\varepsilon}$ of thickness $\ge r$ with $\|\tilde{\gamma}_{r,\varepsilon} - \Gamma\|_{H^2} = O(\varepsilon) + o_r(1) < \rho$ and $B(\tilde{\gamma}_{r,\varepsilon}) < B(\Gamma) - c_0 \rho^2$ for all sufficiently small $r$.

Finally, if $\gamma_j \to \gamma_{TH}^*$ strongly in $H^2$ were local minimizers in a uniform ball of radius $\rho_0 > 0$, then $B(\gamma_j) \to B(\gamma_{TH}^*)$, so for large $j$ the competitor $\tilde{\gamma}_{r_j,\varepsilon}$ (with $\varepsilon$ chosen so $\|\tilde{\gamma}_{r_j,\varepsilon} - \gamma_{TH}^*\|_{H^2} < \rho_0/2$) would lie inside the $\rho_0$-ball around $\gamma_j$ and have strictly lower bending energy than $\gamma_j$, contradiction. Hence $\rho_j \to 0$. $\square$

*Derivation of the shrinking of the radii from Miura.* Normalize notation to Miura's unit-length parametrization. For $\theta\in(0,\pi)$, Miura's curve $\gamma_{TH,\theta}$ in (4.1) rotates the teardrop about the common tangent at $P_0$. It has the same length and energy as $\gamma_{TH}$, and $\gamma_{TH,\theta}\to\gamma_{TH}$ strongly in $H^2$ as $\theta\downarrow0$. Fix $\rho>0$ and choose $\theta\in(0,\pi)$ with $\gamma_{TH,\theta}$ sufficiently close to $\gamma_{TH}$. Miura's Lemma 4.1 gives a regular curve $\Psi$, arbitrarily $H^2$-close to $\gamma_{TH,\theta}$, agreeing with it near $P_0$, and having strictly smaller normalized bending energy. The figure-eight knot is $K_2$ in Miura's notation (his Section 1.2). By his Proposition 4.2 with $n=2$, there are smooth figure-eight embeddings arbitrarily $H^2$-close to $\Psi$. Normalizing one of them (Miura, Section 2.2) gives a unit-speed figure-eight knot $\eta\in\mathcal C(4_1)$ with $\|\eta-\gamma_{TH}^*\|_{H^2}<\rho$ and $B(\eta)<B(\gamma_{TH}^*)$. Its thickness is positive (Miura, Appendix B.1), so $\eta$ is admissible for every sufficiently small thickness $r>0$.

Now let $\gamma_j\to\gamma_{TH}^*$ strongly in $H^2$ be local minimizers at thicknesses $r_j\downarrow0$. If some subsequence had local minimality radii bounded below by a fixed $\rho_0>0$, choose $\eta$ as above with $\rho=\rho_0/2$. For large $j$ along the subsequence, $\eta$ would be admissible, lie within distance $\rho_0$ of $\gamma_j$, and have $B(\eta)<B(\gamma_j)$, because $B(\gamma_j)\to B(\gamma_{TH}^*)$. This contradicts local minimality. Thus $\rho_j\to0$.

---

## 7. Scope and Remaining Questions in This Package

Theorems 1–5 record the stated vertical and in-plane quadratic forms under their respective closure and contact conditions, the necessary crossing signs, the vertical pairing identity of Theorem 4(2), and the shrinking of local minimality neighborhoods. Several of these results are due to Miura or to #12070; Section 8 gives the attribution. This package itself does not construct a nonlinear finite-thickness clasp. The existence of local minimizers for every sufficiently small thickness was established earlier in the accepted submission #12070; the nonlinear questions left open by that submission include an explicit range of thicknesses, uniqueness of the local minimizer, and the exact contact set.

## 8. Comparison with Miura (arXiv:2610.32320v2) and #12070

| Result here | Relation to earlier work |
| --- | --- |
| Theorem 1 | The curve, constant forces and first variation are described in Miura, Section 3, in the analysis of Zhang and Cui, and in #12070, Section 1 and Lemma 3.2. The virial identity $B(\Gamma)=\lambda L$ is also given by Miura, equation (3.12). This package gives its own rational-interval enclosures; no priority is claimed for the underlying geometry. |
| Theorem 2, with all contact ties | Overlaps #12070, Proposition 7.1, which proves coercivity of the vertical form with free slopes at $P_0$. This package gives an alternative proof by reduction to the clamped problem and the explicit Schur complement $K_{\mathrm{slope}}$. |
| Theorem 3(1) | A corollary of #12070, Proposition 7.2 and Section 5. On $\mathcal V_0$, $\Delta y=0$ and $Q_{\mathrm{plane}}(\eta)=Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)+F_0\big(\eta(s_1)-\eta(s_2)\big)^2/(4k_0)$, where the last term is nonnegative. After removing the symmetries $\mathbf 1$ and $k$, the coercivity of #12070 gives positive semidefiniteness and the kernel $\operatorname{span}\{\mathbf 1\}$ (Check 56). The separate sector analysis here is an alternative proof. |
| Theorem 3(2) | The corrected in-plane form and its coercivity, with free slopes and sliding at $P_0$, appear earlier in #12070, Lemma 4.1, Section 5 and Proposition 7.2. This package gives an alternative proof: the even sector reduces to the fixed-$P_0$ problem, and the constrained odd sector reduces to the scalar $K_{\mathrm{odd}}$. |
| Theorem 4(1) | Due to Miura, Proposition 3.3. Step 3 of its proof shows that the same overpass at both $P_L$ and $P_R$ gives the unknot, so a figure-eight knot has opposite crossing signs there. Steps 2 and 3, together with the argument recorded in Section 5, also give both crossing signs near $P_0$. Lemma 4.2 of #12070 proves the converse direction, that curves in its chosen class are figure-eight knots. |
| Theorem 4(2) | A reformulation, for odd profiles, of the tilt–crossing coupling in #12070, equation (6.2). |
| Theorem 5, conclusion $\rho_j\to0$ | Follows from Miura, Lemma 4.1 and Proposition 4.2, by letting the teardrop rotation angle tend to $0$. Miura's Section 6 already allows the neighborhoods of local minimality to shrink. |

Relative to Miura and #12070, this package adds the following:

- **Indices when a vertical contact condition is removed (Theorem 2).** The even vertical form has negative index 1 and kernel $\operatorname{span}\{1,y\}$ without the crossing tie, and the odd vertical form has negative index exactly 1 without the $P_0$ height tie but with the crossing tie, shown by an explicit witness.
- **Explicit negative witness for lower-energy competitors (Theorem 5).** The closed-form clamped variation $z_{\mathrm{open}}=z_{\mathrm{even}}+4u_{\mathrm{rel}}$, with $f_{H,\mathrm{even}}(\tau)=\sin(4\tau/3)$, has certified $Q(z_{\mathrm{open}})\in[-3.8913275,-3.8913222]< -3.89$, $\Delta_R\in[6.827111,6.828694]>1$ and $\Delta_L\in[-1.040828,-1.039244]<-1$. It gives a vertical direction whose second derivative of the energy is bounded away from zero, whereas Miura's existence argument uses the instability criterion of Miura and Yoshizawa. As recorded in #12070, Section 9, Zhang and Cui had earlier observed a negative direction when opening one crossing with fixed slopes at $P_0$. Only this explicit witness, which opens both crossings in opposite senses, and its quantitative bounds are presented as additions; the conclusion $\rho_j\to0$ is not.

The remaining certified quantities are alternative calculations for results already covered above.
