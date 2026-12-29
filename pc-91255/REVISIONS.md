# Revisions for PC-91255

## Revision 2 — 2026-12-28

Response to the maintainer review in [issue #12172](https://github.com/OpenRSI-Foundation/physics-commons/issues/12172#issuecomment-8176969120).

### 1. Theorem 3(2): sliding in-plane form — fixed

The previous form retained only $\frac14 F_0 k_0 (\Delta y)^2$. For $\eta_*=1+k/(2k_0)\in\mathcal V_{\mathrm{slide}}$ it equals $-F_0/(2k_0)<0$, and $k$ is not in its kernel. This $\eta_*$ lies outside the rotation gauge used for the previous positivity statement, but the previous statement about the kernel on all of $\mathcal V_{\mathrm{slide}}$ was false, and the previous form also omitted the tilt-dependent term in the odd sector.

New Lemma 3.1 in proof.md derives the second-order contact expansion and gives

$$
Q_{\mathrm{plane}}^{\mathrm{total}}(\eta)=Q_{\mathrm{plane}}(\eta)+\frac14F_0k_0(\Delta y)^2+\frac{F_0}{2}\big(\eta(s_1)+\eta(s_2)\big)\Delta y-\frac{F_0}{4k_0}\big(\eta(s_1)-\eta(s_2)\big)^2.
$$

The even sector reduces to Theorem 3(1). The odd sector is negative without the horizontal closure constraints, with value in $[-0.70156558,-0.70155322]$ at an explicit witness. With those constraints, its minimum for unit endpoint value is $K_{\mathrm{odd}}\in[1.02655062,1.02659029]>0$. Thus the corrected form is positive semidefinite on all of $\mathcal V_{\mathrm{slide}}$, with kernel exactly $\operatorname{span}\{1,k\}$. The wording claiming priority for a complete classification was removed.

Also corrected a notation slip: for odd in-plane functions, continuity where both right half-arcs meet at Join 1 is $\eta_T(\ell_T)=\eta_H(\ell_H)$. The boundary stiffness, which depends on squares, is unchanged.

### 2. Theorem 4(2): pairing identity — weakened

The identity $\langle w,u_{\mathrm{rel}}\rangle_Q=4k_0w_T'(\ell_T)$ is retained. The assertion that it proves strictly compressive contact forces is withdrawn. It is now described as an identity with a heuristic interpretation, because no equilibrium, contact multipliers, or limiting profile with positive slope is established.

### 3. Earlier submission #12070 — fixed

Added citations to #12070 by Y. Sultan Abylkairov throughout proof.md, RESULTS.md and the issue description. New Section 8 of proof.md compares each result and lists the complementary contributions. The description of the nonlinear problem as open has been corrected to reflect the existence result of #12070.

### Verification

53/53 exact checks and 15/15 negative controls pass. The integer square root is now computed without importing `math`.
