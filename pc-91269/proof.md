# PC-91269 (Issue #11396): the ball and the clamped-plate frequency under positive tension, uniform near-optimality in dimensions 2 and 3

**Status: Partial progress.** The full inequality $\Gamma(\Omega,\tau)\ge\Gamma(B_R,\tau)$ for every open $\Omega$ of finite volume and every $\tau>0$ (with sign-changing first modes allowed) is **not** proved here. In dimensions $n=2,3$ we prove that it holds up to a universal factor $c_2=9/10$, $c_3=91/100$, uniformly in $\Omega$ and $\tau$. We also prove that the comparison is asymptotically exact at both ends of the tension range, and that every domain with $\lambda(\Omega)>\lambda(B_R)$ satisfies the exact inequality for all sufficiently large tension, with certified explicit thresholds.

## 0. Setting and notation

Let $n\ge2$ and let $\Omega\subset\mathbb R^n$ be open with $0<|\Omega|<\infty$. Let $B_R$ be the ball with $|B_R|=|\Omega|$. For $\tau\ge0$,
$$\Gamma(\Omega,\tau)=\inf_{0\ne u\in H^2_0(\Omega)}\frac{\int_\Omega (\Delta u)^2+\tau|\nabla u|^2}{\int_\Omega u^2},\qquad \Lambda(\Omega):=\Gamma(\Omega,0),\qquad \lambda(\Omega)=\inf_{0\ne u\in H^1_0(\Omega)}\frac{\int|\nabla u|^2}{\int u^2}.$$
Here $H^k_0(\Omega)$ is the $H^k$-closure of $C^\infty_c(\Omega)$. We write $\nu=n/2-1$, $\lambda_n=\lambda(B_1)$, $\Lambda_n=\Lambda(B_1)$, and $s=\tau R^2$ (dimensionless tension).

**Scaling.** If $u_t(x)=u(x/t)$, then $\int(\Delta u_t)^2=t^{n-4}\int(\Delta u)^2$, $\int|\nabla u_t|^2=t^{n-2}\int|\nabla u|^2$ and $\int u_t^2=t^n\int u^2$, so
$$\Gamma(B_R,\tau)=R^{-4}\,\Gamma(B_1,\tau R^2),\qquad \lambda(B_R)=\lambda_n R^{-2},\qquad \Lambda(B_R)=\Lambda_n R^{-4}. \tag{0.1}$$

## 1. Literature inputs (used as black boxes)

* **(F1) Faber–Krahn.** $\lambda(\Omega)\ge\lambda(B_R)$ for open sets of finite measure, as recalled in Freitas–Leylekian [FL, Section 1]. Also $\lambda_n=j_{\nu,1}^2$; in particular $\lambda_3=\pi^2$.
* **(F2) Rayleigh's conjecture for the clamped plate**, proved for $n=2$ by Nadirashvili [N95] and for $n=3$ by Ashbaugh–Benguria [AB95] (see also [FL, p. 3]): $\Lambda(\Omega)\ge\Lambda(B_R)$. These papers treat bounded domains. The finite-volume case follows by exhaustion: every $\varphi\in C^\infty_c(\Omega)$ is supported in the bounded open set $\Omega'=\Omega\cap B_\rho$ for some large $\rho$, and $|\Omega'|\le|\Omega|$. Since $r\mapsto\Lambda(B_r)=\Lambda_n r^{-4}$ is decreasing, the Rayleigh quotient of $\varphi$ is at least $\Lambda(\Omega')\ge\Lambda(B_R)$.
* **(F3) The ball value** [AB95], [FL, Appendix A]: $\Lambda_n=k_\nu^4$, where $k_\nu$ is the first positive zero of $J_\nu I_{\nu+1}+I_\nu J_{\nu+1}$. For $n=2$ ($\nu=0$), $k_0=\gamma_0\approx3.19622$. For $n=3$, the half-integer Bessel functions are elementary and give
$$J_{1/2}I_{3/2}+I_{1/2}J_{3/2}=\frac{2}{\pi x}\big(\sin x\cosh x-\cos x\sinh x\big),$$
so $k_{1/2}$ is the first positive zero of $g(x)=\sin x\cosh x-\cos x\sinh x$. To check this, use $J_{1/2}=\sqrt{2/(\pi x)}\sin x$, $J_{3/2}=\sqrt{2/(\pi x)}(\sin x/x-\cos x)$, $I_{1/2}=\sqrt{2/(\pi x)}\sinh x$ and $I_{3/2}=\sqrt{2/(\pi x)}(\cosh x-\sinh x/x)$; the $\sin x\sinh x/x$ terms cancel.
* **(F4)** [FL, Lemma 3.1] $\tau\mapsto\Gamma(\Omega,\tau)$ is concave and increasing, and $\Gamma(\Omega,\tau)\sim\lambda(\Omega)\tau$ as $\tau\to+\infty$. We also give a self-contained proof of the upper half of this limit for the ball (Lemma 5.1).

No other external result is used. Every numerical constant below is certified by `verify_certificate.py` in exact rational arithmetic.

## 2. Theorem 1 (additive lower bound)

**Theorem 1.** Let $n\in\{2,3\}$. For every $\Omega$ as above and every $\tau\ge0$,
$$\Gamma(\Omega,\tau)\;\ge\;\Lambda(\Omega)+\tau\lambda(\Omega)\;\ge\;R^{-4}\big(\Lambda_n+\tau R^2\lambda_n\big).$$

*Proof.* Take $0\neq u\in H^2_0(\Omega)$. Then $u\in H^1_0(\Omega)$, so $\int(\Delta u)^2\ge\Lambda(\Omega)\int u^2$ and $\int|\nabla u|^2\ge\lambda(\Omega)\int u^2$. Add the two bounds, take the infimum over $u$, and apply (F1), (F2) and (0.1). $\square$

The first inequality is the lower line of [FL, Figure 1]. What is new here is that we pair it, uniformly in $\tau$, with certified upper bounds on the ball (Sections 3–4).

## 3. Certified ball constants (checks C1–C4)

**Lemma 2 (tail bound).** Let $h(z)=\sum_{m\ge0}c_mz^m$ with $|c_m|\le M_m$, where $M_{m+1}/M_m$ is nonincreasing in $m$, and let $Z>0$ satisfy $M_{N+2}Z\le M_{N+1}/2$. Then for $0\le z\le Z$ we have $|\sum_{m>N}c_mz^m|\le 2M_{N+1}Z^{N+1}$. If $P_N=\sum_{m\le N}c_mz^m$ and $0\le a\le b$, then $P_N(z)\ge\sum_{c_m>0}c_ma^m+\sum_{c_m<0}c_mb^m$ on $[a,b]$.

*Proof.* The tail is dominated by a geometric series with ratio at most $1/2$. The bound for $P_N$ holds term by term because $z^m$ is increasing on $[0,\infty)$. $\square$

The checker proves $h>0$ on $[0,Z]$ by adaptive bisection of $[0,Z]$. On each piece it verifies (exactly) that the Lemma 2 lower bound for $P_N$ exceeds the tail bound $2M_{N+1}Z^{N+1}$. The three series and majorants are:

1. $J_0(x)=\sum(-1)^m y^m/(m!)^2$ with $y=x^2/4$; here $M_m=1/(m!)^2$, with ratio $1/(m+1)^2$.
2. $J_0I_1+I_0J_1 = w\sum_m e_m w^{2m}$ with $w=x/2$ and $e_m=\sum_{i+j=m}\frac{(-1)^i+(-1)^j}{i!^2\,j!\,(j+1)!}$. This is a Cauchy product of the standard series. Odd $e_m$ vanish (checked for $m<16$, and true in general because $i,j$ then have opposite parity). Writing $h(z)=\sum_pe_{2p}z^p$ with $z=w^4$, we use $M_p=2\cdot16^p/((2p)!)^2$, which follows from $\sum_{i+j=2p}\frac1{(i!j!)^2}=\binom{4p}{2p}/((2p)!)^2\le16^p/((2p)!)^2$. Its ratio $16/((2p+1)(2p+2))^2$ is decreasing.
3. $g(x)=x^3h(x^4)$ with $h(y)=\sum_m(-1)^m2^{2m+2}y^m/(4m+3)!$. The checker re-derives the first 64 coefficients of $g$ independently, as a Cauchy product of the sin, cos, sinh and cosh series. Here $M_m=|c_m|$, with ratio $16/((4m+4)(4m+5)(4m+6)(4m+7))$.

**Lemma 3 (certified constants).**
* (C1) Machin's formula $\pi=16\arctan\frac15-4\arctan\frac1{239}$, with alternating-series enclosures, gives $3.14159<\pi<3.14160$. Hence $\lambda_3>\underline\lambda_3:=(314159/100000)^2>9.869587$.
* (C2) $J_0>0$ on $[0,2.404]$, so $j_{0,1}>2.404$ and $\lambda_2>\underline\lambda_2:=(2404/1000)^2>5.779216$.
* (C3) $J_0I_1+I_0J_1>0$ on $(0,3.196]$, so $k_0>3.196$ and $\Lambda_2>\underline\Lambda_2:=(3196/1000)^4>104.334294$.
* (C4) $g>0$ on $(0,3.926]$, so $k_{1/2}>3.926$ and $\Lambda_3>\underline\Lambda_3:=(3926/1000)^4>237.575242$.

*Proof.* Each case is a Lemma 2 certificate, combined with (F1)/(F3) for the identification of $\lambda_n$ and $\Lambda_n$. $\square$

## 4. Ball upper envelope and the uniform ratio (checks C5–C6)

**Lemma 4 (radial trial functions).** Let $p(r)=(1-r^2)^2P(r^2)$ with $P$ a real polynomial, and put $u(x)=p(|x|)$ on $B_1\subset\mathbb R^n$. Then $u\in C^\infty(\overline{B_1})$, with $u=\partial_\nu u=0$ on $\partial B_1$. Extended by zero, $u$ is $C^{1,1}$ with compact support, so $u\in H^2(\mathbb R^n)$ with support in $\overline{B_1}$. The functions $u((1+\varepsilon)x)$ have compact support in $B_1$; mollifying them gives elements of $C^\infty_c(B_1)$ converging to $u$ in $H^2$. Hence $u\in H^2_0(B_1)$, and for every $s\ge0$,
$$\Gamma(B_1,s)\le A[p]+sB[p],\qquad A[p]=\frac{\int_0^1(p''+\frac{n-1}rp')^2r^{n-1}dr}{\int_0^1p^2r^{n-1}dr},\quad B[p]=\frac{\int_0^1p'^2r^{n-1}dr}{\int_0^1p^2r^{n-1}dr}.$$
All three integrals are exact rationals, since $\int_0^1r^{k+n-1}dr=1/(k+n)$.

The checker uses the basis $\phi_i=(1-r^2)^2r^{2i}$, $0\le i\le7$, and builds the exact Gram matrices. On the grid $0<2^{-4}<\dots<2^{20}$ (quarter-octave steps, 98 points) it generates for each piece a trial vector $c^{(k)}$ deterministically: 14 steps of exact inverse iteration, with dyadic rounding to $2^{-40}$. Correctness does not depend on how $c^{(k)}$ was found. For each trial the checker verifies, exactly:
(a) $p_k(1)=p_k'(1)=0$;
(b) $A_k,B_k$ computed from the Gram matrices agree with a direct recomputation from the polynomial $p_k$;
(c) $A_k>\underline\Lambda_n$ and $B_k>\underline\lambda_n$, as Rayleigh–Ritz consistency requires.

Each piece $[t_i,t_{i+1}]$ is assigned one trial, and the last piece is $[2^{20},\infty)$.

**Theorem 2 (uniform near-optimality of the ball).** For every open $\Omega$ of finite positive volume and every $\tau>0$,
$$\Gamma(\Omega,\tau)\ge\tfrac{9}{10}\,\Gamma(B_R,\tau)\quad(n=2),\qquad \Gamma(\Omega,\tau)\ge\tfrac{91}{100}\,\Gamma(B_R,\tau)\quad(n=3).$$
The certified constants are in fact $0.900450\ldots$ (the minimum over the certificate, attained at $s=64$) and $0.914644\ldots$ (at $s\approx90.50$).

*Proof.* By (0.1) and Theorem 1, $\Gamma(\Omega,\tau)/\Gamma(B_R,\tau)\ge(\underline\Lambda_n+s\underline\lambda_n)/\Gamma(B_1,s)$ with $s=\tau R^2$. On a piece $[t_i,t_{i+1}]$ with trial $k$, Lemma 4 gives $\Gamma(B_1,s)\le A_k+sB_k$. The ratio $\rho(s)=(\underline\Lambda_n+s\underline\lambda_n)/(A_k+sB_k)$ of two affine functions with positive denominator is monotone in $s$. So its minimum over the piece is attained at an endpoint, and the checker verifies $\rho\ge c_n$ there (check C5/C6). On $[2^{20},\infty)$, $\rho$ is monotone between $\rho(2^{20})$ and $\lim_{s\to\infty}\rho=\underline\lambda_n/B_k$, and both are verified to be $\ge c_n$. $\square$

*Remark (limit of the additive method).* Floating-point Galerkin computations (exploration only, not certified) give $\Gamma(B_1,63.1)\approx520.77$ for $n=2$. That would make $(\Lambda_2+s\lambda_2)/\Gamma(B_1,s)\approx0.9011$ there, and similarly $\approx0.9148$ for $n=3$. So Theorem 1 alone cannot give the full inequality, and the constants in Theorem 2 are within about $10^{-3}$ of what this method can give. Negative controls N6/N7 confirm that the claims $c_2=0.902$ and $c_3=0.916$ are rejected.

## 5. Asymptotic exactness and large-tension rigidity (checks C7–C8)

**Lemma 5.1.** For every open $\Omega$ of finite measure, $\limsup_{\tau\to\infty}\Gamma(\Omega,\tau)/\tau\le\lambda(\Omega)$.

*Proof.* Given $\varepsilon>0$, pick $v\in C^\infty_c(\Omega)$ with $\int|\nabla v|^2<(\lambda(\Omega)+\varepsilon)\int v^2$, which is possible by density in $H^1_0$. Then $\Gamma(\Omega,\tau)/\tau\le\int(\Delta v)^2/(\tau\int v^2)+\lambda(\Omega)+\varepsilon$. $\square$

**Theorem 3 (asymptotic exactness).** Let $n\in\{2,3\}$ and $m_n(s):=\inf_\Omega\Gamma(\Omega,\tau)/\Gamma(B_R,\tau)$, with the infimum over all admissible $\Omega$ and $\tau=s/R^2$. Then $c_n\le m_n(s)\le1$ for all $s>0$, and $m_n(s)\to1$ both as $s\to0^+$ and as $s\to\infty$.

*Proof.* $m_n\le1$ by taking $\Omega=B_R$. By Theorem 1, $m_n(s)\ge(\Lambda_n+s\lambda_n)/\Gamma(B_1,s)$. As $s\to0$, $\Gamma(B_1,s)\le\Lambda_n+s\mu$ for $\mu=B[u_0]$, where $u_0$ is a first clamped eigenfunction (it is a test function; see also [FL, Lemma 3.1(2)]); so the ratio tends to $1$. As $s\to\infty$, Lemma 5.1 gives $\Gamma(B_1,s)\le s\lambda_n+o(s)$, so the ratio tends to $1$. $\square$

**Theorem 4 (large tension: every non-ball domain eventually satisfies the inequality).** Let $n\in\{2,3\}$ and suppose $\lambda(\Omega)>\lambda(B_R)$. Then there is $s_\Omega<\infty$ such that $\Gamma(\Omega,\tau)\ge\Gamma(B_R,\tau)$ for all $\tau R^2\ge s_\Omega$.

Quantitatively, for the certified thresholds $q_n(s_0)$ below: if $\lambda(\Omega)R^2\ge q_n(s_0)$, then $\Gamma(\Omega,\tau)\ge\Gamma(B_R,\tau)$ for all $\tau R^2\ge s_0$.

| $s_0$ | $q_2(s_0)$ | $q_2/\underline\lambda_2$ | $q_3(s_0)$ | $q_3/\underline\lambda_3$ |
|---|---|---|---|---|
| $1$ | 6.947443 | 1.20214 | 11.648537 | 1.18024 |
| $2^4$ | 6.805516 | 1.17758 | 11.385524 | 1.15359 |
| $2^8$ | 6.323338 | 1.09415 | 10.739117 | 1.08810 |
| $2^{12}$ | 5.952781 | 1.03003 | 10.154111 | 1.02882 |
| $2^{16}$ | 5.857175 | 1.01348 | 9.990857 | 1.01228 |
| $2^{20}$ | 5.848351 | 1.01196 | 9.975249 | 1.01070 |

(The decimals are truncations of exact rationals; the exact rationals are compared.)

*Proof.* Rescale to $R=1$. By Theorem 1, $\Gamma(\Omega,\tau)\ge\Lambda_n+s\lambda(\Omega)$. For the qualitative statement, $\Gamma(B_1,s)\le s\lambda_n+o(s)$ (Lemma 5.1), while $s(\lambda(\Omega)-\lambda_n)$ grows linearly. For the table, set $q_n(s_0)=\max_k\sup_{s\in I_k,\,s\ge s_0}\big(B_k+(A_k-\underline\Lambda_n)/s\big)$ over the pieces $I_k$ meeting $[s_0,\infty)$. Since $A_k>\underline\Lambda_n$, each function in the max is decreasing in $s$, so the supremum is attained at the left end of $I_k\cap[s_0,\infty)$, and this is exactly what the checker evaluates. If $\lambda(\Omega)\ge q_n(s_0)$ and $s\in I_k$ with $s\ge s_0$, then $\Lambda_n+s\lambda(\Omega)\ge\underline\Lambda_n+s\big(B_k+(A_k-\underline\Lambda_n)/s\big)=A_k+sB_k\ge\Gamma(B_1,s)$. $\square$

*Comparison.* [FL, Corollary 3.3] gives the inequality for all $\tau\ge0$ when $\lambda(\Omega)R^2>6.92801$ for $n=2$. Theorem 4 trades the tension range for the threshold. For $s_0\ge16$ the certified threshold $6.8055$ is already below $6.928$, and as $s_0\to\infty$ any threshold above $\lambda_2$ suffices; the certificate reaches $1.012\,\lambda_2$ at $s_0=2^{20}$. **Corollary (planar convex sets).** By Makai's inequality $\lambda(\Omega)\ge\pi^2|\partial\Omega|^2/(16|\Omega|^2)$ (as used in [FL, Corollary 3.5]) and $R^2=|\Omega|/\pi$, every planar convex $\Omega$ with $\pi|\partial\Omega|^2/(16|\Omega|)\ge q_2(s_0)$ satisfies the inequality for all $\tau R^2\ge s_0$.

*Remark.* Theorem 4 does not cover domains with $\lambda(\Omega)=\lambda(B_R)$, that is, balls up to sets of zero capacity. For these, $H^2_0$ may be strictly smaller than $H^2_0(B_R)$, which only increases $\Gamma$, but we do not treat them.

## 6. What remains open

The exact inequality for all $\Omega$ and all $\tau>0$ with sign-changing first modes. For a fixed non-ball $\Omega$ with $\lambda(\Omega)>\lambda(B_R)$, Theorem 4 leaves only a bounded tension window $(0,s_\Omega)$, and Theorem 2 bounds the possible violation by a factor of $10\%$ ($n=2$) or $9\%$ ($n=3$). Dimensions $n\ge4$: Theorems 1–4 hold verbatim, with the corresponding ball constants, in any dimension where (F2) is established. We certify no constants there.

## 7. Theorem-to-check map

| Statement | Checker section |
|---|---|
| $3.14159<\pi<3.14160$ | C1 |
| $j_{0,1}>2.404$ | C2 |
| $k_0>3.196$ (n=2 clamped root) | C3 + series structure checks (odd coefficients vanish, alternating signs, majorant) |
| $k_{1/2}>3.926$ (n=3 clamped root) | C4 + independent Cauchy-product coefficient checks (64) |
| Lemma 4 trial validity and exact quotients | inside C5/C6 (boundary test, Gram vs direct recomputation, Rayleigh–Ritz consistency) |
| Theorem 2, $c_2=9/10$, $c_3=91/100$ | C5, C6 |
| Theorem 4 table | C7, C8 |
| Negative controls | N1–N10 (false root bounds, false $\pi$ bound, unclamped trial, overclaimed constants, threshold equal to $\lambda(B)$, tampered Gram entry) |

## References

* [FL] P. Freitas, R. Leylekian, *Extremal problems for clamped plates under tension*, arXiv:2507.07040v1 (2025); J. Math. Pures Appl. (2026), doi:10.1016/j.matpur.2026.103867. We used Theorem A, Lemma 3.1, Corollaries 3.3–3.5, Appendix A and Remark 5.2.
* [N95] N. S. Nadirashvili, *Rayleigh's conjecture on the principal frequency of the clamped plate*, Arch. Rational Mech. Anal. 129 (1995) 1–10, doi:10.1007/BF00375124.
* [AB95] M. S. Ashbaugh, R. D. Benguria, *On Rayleigh's conjecture for the clamped plate and its generalization to three dimensions*, Duke Math. J. 78 (1995) 1–17, doi:10.1215/S0012-7094-95-07801-6.
* Physics Commons Issue #11396 (problem statement, proposers X. Zhang and Z. Cui).
