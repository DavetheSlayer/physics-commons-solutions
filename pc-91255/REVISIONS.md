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

## Revision 3 — 2026-12-29

Response to the maintainer's second review in [issue #12172](https://github.com/OpenRSI-Foundation/physics-commons/issues/12172#issuecomment-8185484726).

### 1. Theorem 5: sign of the even-part crossing gap — fixed

For the clamped even witness, $z_T\equiv 0$, $z_H(\ell_H)=0$ and $f_H(\tau)=\sin(4\tau/3)\ge0$. Therefore $z_H(c_H)=-\int_{c_H}^{\ell_H}f_H\,ds$ and
$$
\Delta_{\mathrm{even}}=z_T(c_T)-z_H(c_H)=\int_{c_H}^{\ell_H}f_H\,ds\in[2.893411,\,2.894458].
$$
The previous verifier used the opposite sign. The corrected gaps are $\Delta_R=\Delta_{\mathrm{even}}+8x_R\in[6.827111,\,6.828694]>1$ and $\Delta_L=\Delta_{\mathrm{even}}-8x_R\in[-1.040828,\,-1.039244]<-1$. Checks 38 and 39, proof.md, RESULTS.md and check_output.txt were corrected. For $c=1$ both gaps are positive, and negative control 08 now tests $\Delta_L$. The conclusions of Theorem 5 are unchanged.

### 2. Attribution of Theorems 3(1), 4(1) and 5 — fixed

- Theorem 4(1): the opposite crossing signs at $P_L$ and $P_R$ follow from [Miura (arXiv:2610.32320v2)](https://arxiv.org/abs/2610.32320v2), Proposition 3.3, proof, Step 3. The condition near $P_0$ also follows from Steps 2 and 3 of that proof, as explained in Section 5 of proof.md.
- Theorem 5: the conclusion $\rho_j\to0$ follows from Miura, Lemma 4.1 and Proposition 4.2, by letting the teardrop rotation angle tend to zero. This derivation was added to Section 6.
- Theorem 3(1): this is a corollary of #12070, Section 5 and Proposition 7.2, because on $\mathcal V_0$ one has $\Delta y=0$ and $Q_{\mathrm{plane}}=Q_{\mathrm{plane}}^{\mathrm{total}}+F_0(\eta(s_1)-\eta(s_2))^2/(4k_0)$. This derivation was added to Section 4.

These three results were removed from the list of additions in proof.md Section 8, RESULTS.md and the issue description. The additions now listed are the negative indices when a vertical contact condition is removed (Theorem 2) and the explicit certified witness of Theorem 5.

### Additional correction

Nine cross-references in proof.md pointed to the wrong verifier checks. They now refer to the checks that verify the cited statements in check_output.txt.

### Verification

56/56 exact checks and 20/20 negative controls pass.
