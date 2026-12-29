# PC-91253 — Revision 2 (2026-12-28)

Response to @Schuture's review: https://github.com/OpenRSI-Foundation/physics-commons/issues/12136#issuecomment-8176102200

## Point 1 — Theorem 4(1): fixed; unweighted particular claim withdrawn

- **Prefactor.** The polar Jacobian is $\frac1M(1+h/(mr))\,dh\,d\theta$. The prefactor is now $R^2/M$. The previous prefactor $R^2/m$ was larger by $1/r=8$. As $R\to\infty$, $R^2/M\to1/4$, agreeing with Proposition 5 of the problem analysis, whereas $R^2/m\to2$.
- **Argument.** Setting $Y=c_{i_1}-U=(r+h/m)n_\theta$ gives $c_{i_j}-U=c_{v_j}+(r+h/m)n_\theta$. The previous minus sign is corrected.
- **Weights.** For $\psi_j=\mathbf 1_{[-2,2]^2}$, the exact overlap count is
  $$
  W_R^{(1)}=R^{-2}\prod_{a=1}^2\max\left(0,\ 4R+1-\max_jv_{j,a}+\min_jv_{j,a}\right),\qquad v_1=0.
  $$
  The claim that this case gives a plain $(k-1)$-point correlation is withdrawn. The weighted formula remains.
- **Consequence for crossing angles.** The corrected angles are $\arg(d_v)\pm\arccos(-|d_v|/(2r))$, a rotation by $\pi$ of the previously defined set. The proof gives an explicit localization bound of order $1/m$. The undefined $\mathbb E_{\mathrm{Palm}}$ notation is removed, and the revised identity retains the exact Jacobian factor $1+h/(mr)$.

## Point 2 — Theorem 4(2): weakened

- The general statement for angular-dependent profiles is withdrawn. The maintainer's counterexample is explained in a remark: for $\phi$ supported at angles in $(\pi/2,\pi)$, the Fourier coefficients at the resonant frequencies decay rapidly.
- The revised theorem assumes a fixed real smooth profile $\phi$, independent of $\theta$, with $\int\phi\ne0$, and states explicitly that each $\psi_j$ is supported in $[-1/(4k),1/(4k)]^2$ and has positive integral.
- Definitions of the Fourier coefficients and $D_R^{(j)}$ are now explicit. The set of all resonant frequencies includes some of size $O(R)$; the lower scale $|\xi|\asymp R^2$ is claimed only for the selected subset.
- Steps (b)–(f) prove the Fourier asymptotics and, by averaging over linear progressions of resonant frequencies, obtain a positive proportion of tuples for which every factor, including $\xi_1=-(\xi_2+\cdots+\xi_k)$, satisfies $|\widehat\Phi_R(\xi_j)|\ge cR^{-3}$. The lower bound $\Omega(R^{k-2})$ is retained under the restricted hypotheses.
- Only the sum of absolute values is claimed to diverge; no conclusion about the signed Fourier sum is made.

Theorems 1–3 are unchanged. The verifier now has 3,821 main checks and 18 negative controls.
