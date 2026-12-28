# PC-91255 Certified Partial Progress — Results Summary

**Problem:** Physics Commons **PC-91255** (Issue #11229, Miura's Conjecture 6.1): *Can locally stable elastic figure-eight knots converge to the teardrop–heart?*  
**Result type:** Certified Partial Progress.  
**Verifier:** `verify_certificate.py` — standalone pure-Python stdlib (`int`, `fractions.Fraction`, `math.isqrt`, zero floats, zero third-party imports; fails closed with exit code `2` under `python3 -I -B -O`).  
**Verification count:** **39/39** exact checks PASSED, **8/8** adversarial negative controls PASSED.

## Proved Theorems

1. **Theorem 1 (Exact Geometry, Force Balance, and Virial Identity):**
   - Certified 112-bit dyadic rational enclosures of $m, h, L, B(\Gamma), F_0, (u_T^*, u_H^*), P_R = (x_R, y_R), c_T, c_H$ via strict 1D Intermediate Value Theorem sign changes.
   - Exact global first variation $\delta \mathcal{J}(\Gamma)[X] = -F_0(X_x(s_1) - X_x(s_2))$ with $F_0 = 2(1 - h/R^2) > 1.325$, curvature-derivative jump $[k'] = F_0/2$ at both joins, and exact virial identity $B(\Gamma) = \lambda L$.

2. **Theorem 2 (Complete Classification of the *Unclamped* Vertical Second Variation on $H^2(\mathbb{R}/L\mathbb{Z})$):**
   - Removes the artificial clamping $z = z' = 0$ at $P_0$ from the proposer's Theorem B.
   - **Even unclamped sector:** Exact analytic reduction $f = \tilde{f} + \alpha Y$ plus certified $S_T + S_H \in [-2.1598828, -2.1305880] < -2$ proves index $0$ and exact kernel $\operatorname{span}\{1, y\}$ with the crossing tie (index $1$ without).
   - **Odd unclamped sector:** Exact Schur-complement stiffness $K_{\mathrm{slope}} \in [1.7901983, 1.9560946] > 0$ proves index $0$ and exact kernel $\operatorname{span}\{x\}$ with the $P_0$ and crossing ties and **unclamped** slope at $P_0$.
   - **Dropping the $P_0$ height tie:** Explicit admissible witness $f_*$ with $Q(f_*) \in [-3.627802, -3.603063] < 0$ proves negative index **exactly $1$** when $z(s_1) = -z(s_2)$ is free.
   - **Combined:** With all three scalar contact height equalities and unclamped slopes at $P_0$, $Q$ is positive semidefinite with exact 3D rigid kernel $\operatorname{span}\{1, x, y\}$.

3. **Theorem 3 (Complete *In-Plane* Second Variation and Exact Clasp Geometric Stiffness):**
   - **Fixed-$P_0$:** On $\mathcal{V}_0$, $Q_{\mathrm{plane}}(\eta) = \int_0^L ((\eta')^2 + \frac{\lambda - k^2}{2}\eta^2)\,ds \ge 0$ with exact 1D kernel $\operatorname{span}\{1\}$ (100% closed-form analytic proof for the even sector using $A_{\mathrm{plane}} k \equiv 0$ and boundary stiffness $F_0/(2k_0) \in [0.68912438, 0.68912443] > 0$; Picard-verified ODE certificate for strict positivity of the odd sector with stiffness $\in [0.33834163, 0.33834777] > 0$).
   - **Sliding-$P_0$:** Including the exact clasp-force geometric stiffness $+\frac{1}{4} F_0 k_0 (\Delta y)^2$, $Q_{\mathrm{plane}}^{\mathrm{total}} \ge 0$ with exact 2D symmetry kernel $\operatorname{span}\{1, k\}$ (certified via exact cancellation $Q_{\mathrm{plane}}(k + k_0) + F_0 k_0 = 0$).

4. **Theorem 4 (Topological Forced Opposite-Crossing Sign and Clasp-Induced Compressive Force Identity):**
   - Every $C^1$-close $4_1$ embedding must have opposite over/under crossing signs at $P_L$ and $P_R$ (and opposite crossings inside the $P_0$ clasp); same-sign crossings at $P_L, P_R$ reduce to the plat closure of a 2-strand braid $\sigma_1^{2n}$, which is always the unknot.
   - Exact identity $\langle w, u_{\mathrm{rel}} \rangle_Q = 4 k_0 w_T'(\ell_T)$ for all odd $w \in H^2$ with $w(P_0) = 0$, proving that the alternating $4_1$ clasp ($w_T'(\ell_T) > 0$) generates strictly compressive contact forces at $P_L$ and $P_R$.

5. **Theorem 5 (Exact No-Uniform-Neighborhood Obstruction):**
   - Explicit clamped witness $z_{\mathrm{open}} = z_{\mathrm{even}} + 4 u_{\mathrm{rel}}$ with $f_{H,\mathrm{even}}(\tau) = \sin(4\tau/3)$ gives $Q(z_{\mathrm{open}}) \in [-3.8913275, -3.8913222] < 0$ while strictly opening both $P_R$ ($\Delta_R > 1$) and $P_L$ ($\Delta_L < -1$), proving that any sequence of $H^2$-local minimizers $\gamma_j \to \gamma_{TH}^*$ must have shrinking local minimality radii $\rho_j \to 0$.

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
| Clasp pairing $\langle w, u_{\mathrm{rel}} \rangle_Q$ ($w_T'(\ell_T)=1$) | $[3.8465038,\, 3.8465355] = 4k_0 > 0$ |
| Odd $P_0$-separation witness $Q(f_*)$ | $[-3.627802,\, -3.603063] < 0$ |
| Opening witness $Q(z_{\mathrm{open}})$ | $[-3.8913275,\, -3.8913222] < 0$ |

## Remaining Open Question

Constructing (or ruling out) an exact nonlinear 3D elastic clasp equilibrium at $P_0$ of thickness $r_j \downarrow 0$ matched to the $O(r_j^{1/2})$ outer odd elastica profile, and establishing (or refuting) full nonlinear $H^2$-local minimality in a shrinking neighborhood of radius $\rho_j = O(r_j^{1/2})$.
