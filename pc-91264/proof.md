# PC-91264 (Issue #11308): structure theorems and explicit bounds for the evaporating square array

**Status: Partial progress.** The finite-size exponent question stays open. The results below hold under the standing hypothesis (H) for every $N\ge1$ and every $0<a<1/2$. Certified constants are given for $a=1/4$. The theorem-to-check map is in Section 7. Revision 2 (2026-12-29) adds attribution and narrows Theorem 5; see REVISIONS.md.

## Relation to the analysis of Zhang and Cui

This package builds on the earlier analysis of Xinglang Zhang and Zhiqing Cui linked from Issue #11308, [Zhang and Cui, proof.md at commit 3453a170](https://github.com/DelicateNorman/evaporating-square-array/blob/3453a170fff1059dce13318b0ad7ec034bf768f0/proof.md) (cited below as ZC). Most of the structure results here repeat it:

| Result here | Relation to ZC |
|---|---|
| Section 0, (F1), (F2); Theorem 1 | Overlaps ZC Sections 3 and 6: positive single-layer measures, integrated mass, and the mean-value relation between $Q_i$ and the exterior field. |
| Lemma R and Theorem 2 | Repeats the reflection ordering and the conclusion that the center dies last, ZC Section 4. |
| Theorem 3, exact sum | Repeats the exact sum for $E_N$ from the central potential, ZC Section 5. An explicit remainder constant is added here. |
| Theorem 3, sign | Repeats the outward dipole moments, ZC Section 6. |
| Corollary 4, boundedness | ZC Section 10 shows that $E_N$ is bounded (through its dipole estimates). ZC Section 2 states the stronger result $E_N\to C(a)<0$, derived in ZC Sections 11–22 and 26. That limit is not proved or used here. |
| Corollary 4 and Theorem 5, explicit constants | Added here: the explicit remainder $\lvert\rho_k\rvert\le Q_kR_k^2/(\lvert k\rvert^2(\lvert k\rvert-R_k))$, the explicit upper bound for every $N$, including $E_N<0.0035668779<1/280$ at $a=1/4$, an explicit lower bound for each fixed $N$, and the explicit upper bound on the outer center terms. |

The explicit bounds in ZC Sections 27–29 concern the limiting constant $C(a)$; the constants added here are for each finite $N$. The lower bound of Corollary 4 depends on $N$ and tends to $-\infty$ as $N\to\infty$, so Corollary 4 alone does not give a uniform lower bound. Uniform boundedness from below is credited to ZC. Section 6 is a heuristic and is not claimed.

## 0. Setting, notation and standing hypothesis

Sites $i\in I_N=\{-N,\dots,N\}^2$, centers $X_i=(i_1,i_2,0)$, reflected full balls $B_i=B(X_i,R_i(t))$, $R_i(0)=a$, $0<a<1/2$, so balls are disjoint (pitch $1>2a$). At each time $c$ is the capacitary potential of the surviving balls: $\Delta c=0$ outside, $c=1$ on $\partial B_i$, $c\to0$ at infinity. Write $f_i=-\partial_\nu c$ on $\partial B_i$ ($\nu$ the outward normal of the ball, i.e. pointing into the gas) and
$$Q_i=\frac1{4\pi}\int_{\partial B_i}f_i\,dS,\qquad \frac{d}{dt}\frac{R_i^3}{3}=-Q_i .$$
A ball is removed when its radius reaches $0$; $\tau_i$ is its extinction time and $T_N=\max_i\tau_i$. We write $R_i(t)=0$ for $t\ge\tau_i$. Put $m_0=a^3/3$, $P_N=a^2/2+m_0\sum_{j\in I_N\setminus\{0\}}|j|^{-1}$ and $E_N=T_N-P_N$.

**Standing hypothesis (H)** (presupposed by the problem statement itself): the evolution has a solution with continuous radii, and between consecutive extinction events the surviving radii solve the ODE system with a vector field that is locally Lipschitz in the surviving radii on $\{0<R_i<1/2\}$. (The capacitary fluxes of disjoint balls depend real-analytically on the radii, so this is the standard classical solution. We assume nothing else: no symmetry, no uniqueness of $T_N$ beyond its definition.)

Elementary facts. (F1) $0<c<1$ outside the balls (maximum principle), hence $f_i>0$ (Hopf) and $Q_i>0$, so every $R_i$ is strictly decreasing and $R_i(t)\le a$. (F2) Green's third identity in the exterior domain, using $c=O(|x|^{-1})$, $\nabla c=O(|x|^{-2})$ and the fact that the double-layer potential of the constant density $1$ on a sphere vanishes outside it, gives
$$c(x)=\sum_k u_k(x),\qquad u_k(x)=\frac1{4\pi}\int_{\partial B_k}\frac{f_k(y)}{|x-y|}\,dS_y ,$$
with each $u_k>0$ harmonic off $\partial B_k$.

## 1. Theorem 1 (exact lifetime identity)

(Mean-value identities of this kind are in ZC Sections 3 and 6.)

For every drop $i$ and $0<t<\tau_i$, put $\Phi_i(t)=\sum_{k\ne i}u_k(X_i,t)$, summing over surviving $k$. Then
$$Q_i=R_i\,(1-\Phi_i),\qquad 0\le\Phi_i<1,\qquad \frac{d}{dt}\frac{R_i^2}{2}=-(1-\Phi_i),$$
and therefore, exactly,
$$\tau_i=\frac{a^2}{2}+\int_0^{\tau_i}\Phi_i(t)\,dt .$$

*Proof.* Average $c=1$ over $\partial B_i$. For $k\ne i$, $u_k$ is harmonic on a neighbourhood of $\overline{B_i}$, so its mean over $\partial B_i$ is $u_k(X_i)$ (mean-value property). For $k=i$, Newton's shell theorem says the mean of $|x-y|^{-1}$ over $x\in\partial B_i$ is $1/R_i$ for every $y\in\partial B_i$, so the mean of $u_i$ is $Q_i/R_i$. Hence $1=Q_i/R_i+\Phi_i$. Positivity of $u_k$ and $Q_i$ gives $0\le\Phi_i<1$. Finally $R_i^2\dot R_i=-Q_i$ gives $R_i\dot R_i=-(1-\Phi_i)$; integrate from $0$ to $\tau_i$. $\square$

For a single drop ($N=0$) this gives $T_0=a^2/2=P_0$, so $E_0=0$.

## 2. Lemma R (reflection comparison) and Theorem 2 (ordering; the center dies last)

The reflection ordering is due to Zhang and Cui (ZC Section 4); the argument below repeats it, including the invariance of the order cone.

For $\lambda$ with $2\lambda\in\mathbb Z_{>0}$ let $\Pi_\lambda=\{x_1=\lambda\}$, $x^\lambda=(2\lambda-x_1,x_2,x_3)$ and $i^\lambda=(2\lambda-i_1,i_2)$. If $i_1>\lambda$ and $|i_1|\le N$ then $-N<i^\lambda_1<\lambda$ and $|i^\lambda_1|<|i_1|$ (Block A of the verifier checks this for all $N\le12$; in general $i_1>\lambda>0$ gives $-i_1<2\lambda-i_1<i_1$).

**Lemma R.** Fix $t$ and $\lambda$ as above, and suppose $R_{i^\lambda}(t)\ge R_i(t)$ for every site with $i_1>\lambda$. Let $D=\{x_1>\lambda\}\setminus\bigcup_j\overline{B^\lambda_j}$, where $B^\lambda_j$ runs over the reflections of all balls whose centers satisfy $j_1\le\lambda$. Then $c(x^\lambda)\ge c(x)$ on $D$. Consequently:
(a) if $i_1>\lambda$ and $R_{i^\lambda}=R_i>0$, then $Q_{i^\lambda}\le Q_i$;
(b) if $\lambda$ is an integer and $k_1=\lambda$, then $f_k(y)\ge f_k(y^\lambda)$ for all $y\in\partial B_k$ with $y_1>\lambda$.

*Proof.* Every ball $B_i$ with $i_1>\lambda$ is concentric with, and no larger than, the reflected ball $B_{i^\lambda}^\lambda$, so $D$ lies outside all actual balls; balls centered on $\Pi_\lambda$ are their own reflections. Thus $w(x)=c(x^\lambda)-c(x)$ is harmonic in $D$ and tends to $0$ at infinity. On $\partial D\cap\Pi_\lambda$, $w=0$. On the reflected spheres, $c(x^\lambda)=1\ge c(x)$ by (F1). By the minimum principle, $w\ge0$ on $D$. For (a): $\partial B_i=\partial B^\lambda_{i^\lambda}$, where $c=c(\cdot^\lambda)=1$, and $w\ge0$ just outside, so $f_{i^\lambda}(x^\lambda)\le f_i(x)$ for all $x\in\partial B_i$. Integrate to get $Q_{i^\lambda}\le Q_i$. Part (b) is the same comparison on the right hemisphere of the self-reflected ball $B_k$. $\square$

**Theorem 2.** For all $t$, $R_i(t)$ is nonincreasing in $|i_1|$ at fixed $i_2$ and in $|i_2|$ at fixed $i_1$. Hence $R_0(t)=\max_iR_i(t)$, $\tau_k\le\tau_0$ for all $k$, and $T_N=\tau_0$.

*Proof.* Let $\mathcal K$ be the closed polyhedral cone of radius vectors satisfying $R_{i^\lambda}\ge R_i$ for all admissible $(\lambda,i)$, together with the analogous constraints for the three other directions $-e_1,\pm e_2$. At $t=0$ all radii are equal, so the vector lies in $\mathcal K$. On each interval between extinction events, (H) gives a locally Lipschitz ODE. At a point of $\mathcal K$ where one constraint is active ($R_{i^\lambda}=R_i>0$), Lemma R(a), which uses only constraints of the same plane, gives $\dot R_{i^\lambda}=-Q_{i^\lambda}/R^2\ge-Q_i/R^2=\dot R_i$. So the vector field lies in the Bouligand tangent cone of $\mathcal K$, and Nagumo's invariance theorem keeps the solution in $\mathcal K$. Constraints with $R_i=0<R_{i^\lambda}$ are inactive. If $i^\lambda$ dies at time $s$, continuity gives $\lim_{t\uparrow s}R_i\le\lim R_{i^\lambda}=0$, so $\tau_i\le s$. Thus the ordering passes every event. Monotonicity in $|i_1|$ follows by taking $\lambda=(i_1+i_1')/2$ for $|i_1'|<i_1$. The chain $R_{(i_1,i_2)}\le R_{(0,i_2)}\le R_{(0,0)}$ shows the center has the largest radius and dies last. $\square$

(Zhang and Cui proved this ordering in ZC Section 4. No novelty is claimed for this section.)

## 3. Theorem 3 (exact multipole representation of $E_N$; outward dipoles)

The exact sum for $E_N$ from the potential at the center is ZC Section 5, and the outward sign of the dipole moments is ZC Section 6 (ZC write $p_i$ for the time-integrated moment and $p_i(t)$ for the instantaneous one used here). These are repeated here. The addition is the explicit bound on $\rho_k$: ZC Section 5 records the remainder as $O_a(|j|^{-3})$.

Define the in-plane dipole moment $p_k(t)=\frac1{4\pi}\int_{\partial B_k}f_k(y)\,(y-X_k)\,dS_y$. Then, exactly,
$$E_N=\sum_{k\in I_N\setminus\{0\}}\int_0^{\tau_k}\Big(-\frac{p_k\cdot k}{|k|^3}+\rho_k\Big)dt,\qquad |\rho_k|\le\frac{Q_kR_k^2}{|k|^2(|k|-R_k)} ,$$
and **$p_k(t)\cdot k\ge0$ for every $k$ and $t$**: every drop's flux is tilted away from the center, so every dipole contribution to $E_N$ is $\le0$.

*Proof.* By Theorems 1 and 2, $T_N=\tau_0=a^2/2+\int_0^{\tau_0}\sum_k u_k(0,t)\,dt$, with $u_k(0,\cdot)=0$ after $\tau_k\le\tau_0$. For $y=k+R_k\omega\in\partial B_k$, write $s=R_k/|k|\le a<1$ and $\cos\gamma=-\omega\cdot k/|k|$. The Legendre generating function gives $|y|^{-1}=|k|^{-1}\sum_{l\ge0}s^lP_l(\cos\gamma)$, uniformly convergent. The $l=0$ term contributes $Q_k/|k|$, and $\int_0^{\tau_k}Q_k\,dt=a^3/3$ (all mass leaves), which reproduces $P_N-a^2/2$. The $l=1$ term contributes $(R_k/|k|^2)\frac1{4\pi}\int f_k(-\omega\cdot k/|k|)\,dS=-p_k\cdot k/|k|^3$. Since $|P_l|\le1$ and $f_k>0$, the rest satisfies $|\rho_k|\le Q_k|k|^{-1}\sum_{l\ge2}s^l=Q_ks^2/(|k|(1-s))$ (Block B checks $|G-1-sx|\le s^2/(1-s)$ exactly on a grid). For the sign: $p_k\cdot k=k_1p_{k,1}+k_2p_{k,2}$. If $k_1>0$, apply Lemma R(b) with $\lambda=k_1$; its hypothesis holds by Theorem 2, since $|i^\lambda_1|<|i_1|$. This gives $p_{k,1}=\frac1{4\pi}\int_{y_1>k_1}(f_k(y)-f_k(y^\lambda))(y_1-k_1)\,dS\ge0$. If $k_1<0$, the mirror argument in direction $-e_1$ gives $p_{k,1}\le0$. If $k_1=0$ the term vanishes. The same holds for $e_2$. $\square$

## 4. Corollary 4 ($N$-uniform explicit upper bound and explicit lower bound for each $N$)

Let $f_a(r)=r^{-2}(r-a)^{-1}$ and $S(a)=\sum_{k\in\mathbb Z^2\setminus\{0\}}f_a(|k|)$. For every $N\ge1$,
$$-\frac{a^4}{3}\sum_{k\in I_N\setminus\{0\}}|k|^{-2}-\frac{a^5}{3}S(a)\ \le\ E_N\ \le\ \frac{a^5}{3}\sum_{k\in I_N\setminus\{0\}}f_a(|k|)\ <\ \frac{a^5}{3}S(a).$$
For $a=1/4$: $10.9258490993\le\sum_{0<|k|_\infty\le200}f_{1/4}(|k|)\le10.9258490994$ and the tail is $\le0.0315993674$. So $S(1/4)<10.971$, and
$$E_N<0.0035668779<1/280\qquad\text{for every }N .$$
*Proof.* Upper bound: drop the nonpositive dipole terms, and use $R_k\le a$ and $\int Q_k\,dt=a^3/3$. Lower bound: $|p_k|\le R_kQ_k\le aQ_k$. The certified constants are in Block C. $\square$

The lower bound above is explicit but not uniform in $N$: $\sum_{k\in I_N\setminus\{0\}}|k|^{-2}$ grows like $\log N$ (Block D). The boundedness of $E_N$ itself was shown by Zhang and Cui in ZC Section 10. ZC Section 2 further states, and ZC Sections 11–22 and 26 argue, that $E_N\to C(a)<0$. We neither re-prove nor claim that convergence result.

## 5. Theorem 5 (upper bound on the outer center terms)

For $1\le M<N$ write $D_k^{(N)}=\int_0^{\tau_k^{(N)}}(-p_k\cdot k/|k|^3+\rho_k)\,dt$ for the center term of drop $k$ in the array $I_N$; the superscript records that the history of the drop depends on the array. Then, uniformly in $N>M$,
$$\sum_{k\in I_N\setminus I_M}D_k^{(N)}\ \le\ \frac{a^5}{3}\,\tau(M),\qquad \tau(M)=\frac{2\pi(1+h/s_0)}{s_0-a},\ \ s_0=M+\tfrac12-h,\ \ h=\tfrac{\sqrt2}{2},$$
and for $a=1/4$, the sum is at most $8a^5/(3M)$ for all $M\ge10$, since $M\tau(M)\le8$.

*Proof.* By Theorem 3, $D_k^{(N)}\le\int\rho_k\le\frac{a^5}{3}f_a(|k|)$. For $x$ in the unit cell of $k$, $|x|-h\le|k|$, and for $k\notin I_M$, $|x|-h\ge s_0>a$. Since $f_a$ is decreasing, $\sum_{k\notin I_M}f_a(|k|)\le\int_{|x|\ge M+1/2}f_a(|x|-h)\,dx=2\pi\int_{s_0}^\infty(s+h)f_a(s)\,ds\le2\pi(1+h/s_0)\frac1a\log\frac{s_0}{s_0-a}\le\tau(M)$. Both factors of $M\tau(M)$ decrease in $M$: for the second, $s_0-a=M-(h-\tfrac12+a)$ with $h-\tfrac12+a>0$, and $M/(M-c)$ decreases for $M>c>0$. The certified value at $M=10$, with $h\le7072/10000$ and $\pi<355/113$, is in Block C, which also checks $M=10,\dots,60$. $\square$

**Scope of Theorem 5.** This bounds only the sum of the center terms of the drops outside $I_M$ in the larger array. It does not by itself give a bound on $E_N-E_M$. By Theorem 3,
$$E_N-E_M=\sum_{k\in I_M\setminus\{0\}}\Big(D_k^{(N)}-D_k^{(M)}\Big)+\sum_{k\in I_N\setminus I_M}D_k^{(N)},$$
and consequently
$$E_N-E_M\le\sum_{k\in I_M\setminus\{0\}}\Big(D_k^{(N)}-D_k^{(M)}\Big)+\frac{a^5}{3}\tau(M).$$
The outer drops change the histories of the inner drops. Already at $t=0$, when both arrays have radius $a$ everywhere, the potentials satisfy $c^{(N)}>c^{(M)}$ in the exterior of the larger array: their difference is harmonic there, vanishes at infinity, equals $0$ on the inner balls and equals $1-c^{(M)}>0$ on the outer balls. By the strong maximum principle and the Hopf lemma, at $t=0$ every inner drop has $Q_k^{(N)}<Q_k^{(M)}$. The evolution therefore differs from the start, which is consistent with a nonzero inner difference above; the sign and size of that difference are not controlled here.

The earlier sentences claiming that distant drops raise $E_N$ by at most $8a^5/(3M)$ and that any slower far-field effect enters only through the nonpositive dipole channel are withdrawn. The maintainer reports that, in a truncated charge-plus-dipole simulation, $E_4>E_1$ while the direct terms of the added drops sum to a negative number. We cite that as the maintainer's numerical observation; it is not reproduced here. Block D checks the decomposition and shows, with algebraic data satisfying the decomposition, that neither withdrawn conclusion follows from Theorem 5. No bound on $E_N-E_M$ that tends to zero as $M$ grows is proved in this package.

## 6. Heuristic outlook (NOT claimed; recorded for future work)

In the bulk, $\Phi_i\approx1$ (strong shielding), so the surviving patch behaves like a conducting plate at potential $1$. For a disk patch of radius $L$ the flux density is $\sigma=1/(\pi^2\sqrt{L^2-r^2})$. The edge history $t(L)$ is then fixed by the Abel equation $\int_r^N w(L)\,dL/\sqrt{L^2-r^2}=\pi^2m_0$, with exact solution $w=|dt/dL|=2\pi m_0L/\sqrt{N^2-L^2}$, i.e. $L(t)^2=N^2-(t/2\pi m_0)^2$. This gives a lifetime of about $2\pi m_0N$, consistent with $P_N$. The model predicts that drops are crossed by the moving edge when only $m\sim m_0N^{-1/2}$ (for $r\sim N$) of their mass remains, so $R\sim N^{-1/6}$. In-plane fields at the edge are then of order $\nabla(Q/R)\sim N^{-1/3}$. These outward dipoles (sign fixed by Theorem 3, after ZC Section 6) suggest a negative finite-size term of order $N^{-5/6}$, which would dominate the $O(1/N)$ quadrupole tail. We do not claim this exponent: the discrete moving-edge cell problem and the square-patch collapse were not solved.

## 7. Theorem-to-check map

| Item | Verifier block |
|---|---|
| Lemma R / Theorem 2 / Theorem 3 sign: mirror sites stay in the array and are strictly closer; disjointness $2a<1$ | A (234 checks) |
| Theorem 3 remainder $\lvert G-1-sx\rvert\le s^2/(1-s)$; $\lvert P_l\rvert\le1$; shell mean value | B (4773 checks) |
| Corollary 4 constants $S(1/4)$, $U(1/4)<1/280$; Theorem 5 $M\tau(M)\le8$; $E_0=0$; bracket for $\pi$ | C (108 checks) |
| Difference decomposition of $E_N-E_M$; growth of the dipole sum in Corollary 4; attribution wording | D (210 checks) |
| Adversarial negative controls | 19/19 rejected |

The analytic steps (Green representation, maximum principle, Nagumo invariance, Legendre expansion) are given in the text above. The verifier checks the finite and numeric ingredients exactly.
