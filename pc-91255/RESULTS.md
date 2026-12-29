# PC-91255 Certified Partial Progress — Results Summary

**Problem:** Physics Commons **PC-91255** (Issue #11229, Miura's Conjecture 6.1): *Can locally stable elastic figure-eight knots converge to the teardrop–heart?*  
**Result type:** Certified Partial Progress.  
**Verifier:** `verify_certificate.py` — standalone pure-Python stdlib (`int`, `fractions.Fraction`, zero floats, zero third-party imports; fails closed with exit code `2` under `python3 -I -B -O`).  
**Verification count:** **56/56** exact checks PASSED, **20/20** adversarial negative controls PASSED.

**Prior work (Revision 2):** The earlier accepted submission [#12070](https://github.com/OpenRSI-Foundation/physics-commons/issues/12070) (Y. Sultan Abylkairov) already established coercivity of the vertical and in-plane second variations with free slopes at $P_0$, the corrected in-plane contact form, and the coupling between the tilt at $P_0$ and the crossing gaps, as well as existence of local minimizers for small thickness. Overlapping results below have priority in #12070. [Miura (arXiv:2610.32320v2)](https://arxiv.org/abs/2610.32320v2), Proposition 3.3 (proof, Step 3), gives the opposite crossing signs at $P_L$ and $P_R$, and his Lemma 4.1 and Proposition 4.2 imply that local minimality radii must shrink to zero. Theorem 3(1) is a corollary of #12070, Section 5 and Proposition 7.2.

**Additions (Revision 3):** Relative to Miura and #12070, this package adds (i) the negative indices when a vertical contact condition is removed (Theorem 2) and (ii) the explicit clamped negative witness $z_{\mathrm{open}}$ of Theorem 5 and its certified quantitative bounds, including a quadratic energy decrease $Q(z_{\mathrm{open}})<-3.89$ while opening both transverse crossings in opposite senses. The other results are prior results, for which this package gives alternative proofs or its own certificates; see proof.md, Section 8.

## Proved Theorems

1. **Theorem 1 (Exact Geometry, Force Balance, and Virial Identity):**
   - Certified 112-bit dyadic rational enclosures of $m, h, L, B(\Gamma), F_0, (u_T^*, u_H^*), P_R = (x_R, y_R), c_T, c_H$ via strict 1D Intermediate Value Theorem sign changes.
   - Exact global first variation $\delta \mathcal{J}(\Gamma)[X] = -F_0(X_x(s_1) - X_x(s_2))$ with $F_0 = 2(1 - h/R^2) > 1.325$, curvature-derivative jump $[k'] = F_0/2$ at both joins, and exact virial identity $B(\Gamma) = \lambda L$.

2. **Theorem 2 (Classification of the *Unclamped* Vertical Second Variation on $H^2(\mathbb{R}/L\mathbb{Z})$):**
   - Removes the clamping $z = z' = 0$ at $P_0$ from the proposer's Theorem B, as was also done earlier in #12070, Proposition 7.1.
   - **Even unclamped sector:** Exact analytic reduction $f = \tilde{f} + \alpha Y$ plus certified $S_T + S_H \in [-2.1598828, -2.1305880] < -2$ proves index $0$ and exact kernel $\operatorname{span}\{1, y\}$ with the crossing tie (index $1$ without).
   - **Odd unclamped sector:** Exact Schur-complement stiffness $K_{\mathrm{slope}} \in [1.7901983, 1.9560946] > 0$ proves index $0$ and exact kernel $\operatorname{span}\{x\}$ with the $P_0$ and crossing ties and **unclamped** slope at $P_0$.
   - **Dropping the $P_0$ height tie:** Explicit admissible witness $f_*$ with $Q(f_*) \in [-3.627802, -3.603063] < 0$ proves negative index **exactly $1$** when $z(s_1) = -z(s_2)$ is free.
   - **Combined:** With all three scalar contact height equalities and unclamped slopes at $P_0$, $Q$ is positive semidefinite with exact 3D rigid kernel $\operatorname{span}\{1, x, y\}$.

3. **Theorem 3 (*In-Plane* Second Variation and Corrected Clasp Geometric Stiffness):**
   - **Fixed-$P_0$ (corollary of #12070):** On $\mathcal{V}_0$, $Q_{\mathrm{plane}}(\eta) = \int_0^L ((\eta')^2 + \frac{\lambda - k^2}{2}\eta^2)\,ds \ge 0$ with exact 1D kernel $\operatorname{span}\{1\}$ (since $\Delta y=0$ on $\mathcal V_0$, $Q_{\mathrm{plane}}=Q_{\mathrm{plane}}^{\mathrm{total}}+F_0(\eta(s_1)-\eta(s_2))^2/(4k_0)$ with $F_0,k_0>0$, and #12070, Proposition 7.2, applies to the corrected form; the alternative proof here is a closed-form analytic proof for the even sector using $A_{\mathrm{plane}} k \equiv 0$ and boundary stiffness $F_0/(2k_0) \in [0.68912438, 0.68912443] > 0$; Picard-verified ODE certificate for strict positivity of the odd sector with stiffness $\in [0.33834163, 0.33834777] > 0$).
   - **Sliding-$P_0$:** The corrected form, agreeing with #12070, Section 5, is $Q_{\mathrm{plane}}^{\mathrm{total}} = Q_{\mathrm{plane}} + \frac14 F_0 k_0 (\Delta y)^2 + \frac{F_0}{2}(\eta(s_1)+\eta(s_2))\Delta y - \frac{F_0}{4k_0}(\eta(s_1)-\eta(s_2))^2$. It satisfies $Q_{\mathrm{plane}}^{\mathrm{total}} \ge 0$ on all of $\mathcal V_{\mathrm{slide}}$ with exact kernel $\operatorname{span}\{1,k\}$. The even sector reduces to the fixed-$P_0$ problem; the odd sector uses the horizontal closure constraints and gives $K_{\mathrm{odd}} \in [1.02655062,\,1.02659029] > 0$. The previous form without the last two terms is negative at $\eta_* = 1+k/(2k_0)$, with value $-F_0/(2k_0)$.

4. **Theorem 4 (Topological Forced Opposite-Crossing Sign and Vertical Pairing Identity):**
   - Every $C^1$-close $4_1$ embedding must have opposite over/under crossing signs at $P_L$ and $P_R$ (and opposite crossings inside the $P_0$ clasp). This follows from Miura, Proposition 3.3; the opposite signs at $P_L$ and $P_R$ follow from Step 3 of its proof, and the condition at $P_0$ from Steps 2 and 3 together with the argument in Section 5 of proof.md. Same-sign crossings at $P_L, P_R$ reduce to the plat closure of a 2-strand braid $\sigma_1^{2n}$, which is always the unknot.
   - Exact identity $\langle w, u_{\mathrm{rel}} \rangle_Q = 4 k_0 w_T'(\ell_T)$ for all odd $w \in H^2$ with $w(P_0) = 0$, following from the coupling identity #12070, equation (6.2). Interpreting this as compressive contact forces at $P_L$ and $P_R$ is heuristic: no equilibrium, contact multipliers, or limiting profile with $w_T'(\ell_T)>0$ is established here.

5. **Theorem 5 (Exact No-Uniform-Neighborhood Obstruction):**
   - Explicit clamped witness $z_{\mathrm{open}} = z_{\mathrm{even}} + 4 u_{\mathrm{rel}}$ with $f_{H,\mathrm{even}}(\tau) = \sin(4\tau/3)$ gives $Q(z_{\mathrm{open}}) \in [-3.8913275, -3.8913222] < 0$ while strictly opening both $P_R$ ($\Delta_R \in [6.827111,\,6.828694] > 1$) and $P_L$ ($\Delta_L \in [-1.040828,\,-1.039244] < -1$). Consequently, any sequence of $H^2$-local minimizers $\gamma_j \to \gamma_{TH}^*$ must have shrinking local minimality radii $\rho_j \to 0$; this conclusion also follows from Miura, Lemma 4.1 and Proposition 4.2, as the teardrop rotation angle tends to zero.

## Certified Exact Constants

| Quantity | Certified Pure-Rational Enclosure |
| --- | --- |
| $m$ | $[0.731183019,\, 0.731183031]$ |
| $h$ | $[0.843627239,\, 0.843627261]$ |
| $L$ | $[16.51830118,\, 16.51830651]$ |
| $B(\Gamma) = \lambda L$ | $[15.2750042,\, 15.2750074]$ |
| $F_0 = 2(1 - h/R^2)$ | $[1.32536525,\, 1.32536532]$ |
| $x_R, y_R$ | $[0.4916619,\, 0.4918304],\; [-1.3064024,\, -1.3063869]$ |
| $S_T + S_H$ | $[-2.1598828,\, -2.1305880] < -2$ |
| $K_{\mathrm{slope}}$ (half-arc) | $[1.7901983,\, 1.9560946] > 0$ |
| Even in-plane stiffness $F_0/(2k_0)$ | $[0.68912438,\, 0.68912443] > 0$ |
| Odd in-plane stiffness $g_T'/g_T + g_H'/g_H$ | $[0.33834163,\, 0.33834777] > 0$ |
| Corrected constrained odd in-plane stiffness $K_{\mathrm{odd}}$ | $[1.02655062,\,1.02659029] > 0$ |
| Corrected odd in-plane form at unconstrained witness $\xi$ | $[-0.70156558,\,-0.70155322] < 0$ |
| Superseded sliding form at $\eta_* = 1+k/(2k_0)$ | $[-0.68912905,\,-0.68911964] = -F_0/(2k_0) < 0$ |
| Clasp pairing $\langle w, u_{\mathrm{rel}} \rangle_Q$ ($w_T'(\ell_T)=1$) | $[3.8465038,\, 3.8465355] = 4k_0 > 0$ |
| Odd $P_0$-separation witness $Q(f_*)$ | $[-3.627802,\, -3.603063] < 0$ |
| Opening witness $\Delta_{\mathrm{even}}$ | $[2.893411,\, 2.894458] > 0$ |
| Opening witness $\Delta_R$, $\Delta_L$ | $[6.827111,\, 6.828694] > 1$, $[-1.040828,\, -1.039244] < -1$ |
| Opening witness $Q(z_{\mathrm{open}})$ | $[-3.8913275,\, -3.8913222] < 0$ |

## Scope and Remaining Questions

This package does not construct a nonlinear finite-thickness elastic clasp or prove compressivity of contact forces. Existence of local minimizers for every sufficiently small thickness was established in the earlier accepted submission #12070. That submission leaves open an explicit range of thicknesses, uniqueness of the local minimizer, and the exact contact set.
