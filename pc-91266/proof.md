# PC-91266: a sharper lower bound for the total-hopping penalty near an ideal Chern band

**Problem.** Physics Commons PC-91266 (Issue #11327). This file is self-contained apart from (i) the reduction to a limiting plane datum stated in the problem's "Results for review", which is the proposers' analysis and uses Rupflin and Woodward's Theorem 1.1, and (ii) two cited facts about $J_0$ from the DLMF. Both are stated explicitly below.

**Status: Partial progress.** We prove
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)\ \ge\ \frac{a^2}{12\pi}=\frac{C_0}{6}=0.0824230982\ldots
$$
under the same reduction the proposers use. This improves their lower endpoint $2a^2/(9\pi^3)=0.0222698\ldots$ by the exact factor $3\pi^2/8=3.7011\ldots$. We also prove that $a^2/(12\pi)$ is the largest constant that any disjoint-block linear sampling functional of this type can give (Theorem 5). The existence and value of the limit remain open, and so does the upper side.

## 0. Notation and the inputs we use

Put $a=\operatorname{arcosh}3=\log(3+2\sqrt2)$ and $C_0=a^2/(2\pi)$. The functions $J_0$ and $J_1$ are the Bessel functions. For an even integer $N\ge2$ and $0<s\le\pi$ put
$$
 r_N(s)=\frac{|\sin(Ns/2)|}{\cos(s/2)\sqrt s},\qquad S_N=\sup_{0<s\le\pi}r_N(s),\qquad \Psi_N=\frac{N^2}{S_N^2}.
$$
At $s=\pi$, $r_N$ is defined by continuity; its value there is $N/\sqrt\pi$. Note that $|\sum_{j=0}^{N-1}(-1)^je^{ijs}|=|\sin(Ns/2)|/\cos(s/2)$ for even $N$.

**Input R (reduction; problem statement and proposers' Sections 3 to 9, relying on Rupflin and Woodward, Theorem 1.1).** Fix $M>0$ with $L(M)<\infty$. Then there exist $b\in(0,\infty)$ with $L(M)\ge b^2/(2\pi)$, an entire even function $S$, and a real scalar measure $\gamma_3$ on the closed unit disk $\{|\xi|\le1\}$ with total variation $\|\gamma_3\|\le M$, such that:

1. $1\le S(t)\le2$ for real $t$, and $f:=3-2S$ satisfies $|f(t)|\le e^{|\Im t|}$ on $\mathbb C$ and $f(ib)=3$;
2. for real $t$, $H(t):=S(t)\dfrac{b^2-t^2}{b^2+t^2}=\displaystyle\int_{|\xi|\le1}J_0(t|\xi|)\,d\gamma_3(\xi)$.

Here $S$ is the angular average of $|F(te)|$ for the limiting plane field $F=\int e^{iu\cdot\xi}d\gamma(\xi)$, and $\gamma_3$ is the third component of $\gamma$. These are exactly the objects of the proposers' Sections 6, 7 and 9. Their lower bound $2a^2/(9\pi^3)$ uses only Input R, and so does ours. Our results therefore have the same status as the proposers' "results for review": they are unconditional statements about every datum satisfying Input R, and they transfer to the lattice problem through R.

**Input D1 (DLMF 10.17.3 and 10.17(iii), $\nu=0$, $x>0$).** With $\omega=x-\pi/4$,
$J_0(x)=\sqrt{2/(\pi x)}\,(P\cos\omega-Q\sin\omega)$, where $|P-1|\le |a_2(0)|x^{-2}=\tfrac{9}{128}x^{-2}$ and $|Q|\le|a_1(0)|x^{-1}+|a_3(0)|x^{-3}=\tfrac18x^{-1}+\tfrac{75}{1024}x^{-3}$. Here $a_k$ comes from (10.17.1). The remainder rule of 10.17(iii) applies with $\ell=1$, because $\ell\ge\max(\nu/2-1/4,1)$ and $\ell\ge\max(\nu/2-3/4,1)$. Consequently, for $x\ge1$,
$$
\Bigl|J_0(x)-\sqrt{\tfrac{2}{\pi x}}\cos\omega\Bigr|\le\sqrt{\tfrac{2}{\pi}}\;\tfrac{275}{1024}\;x^{-3/2}\le\tfrac13\sqrt{\tfrac2\pi}\,x^{-3/2}.\tag{0.1}
$$

**Input D2 (DLMF 10.14.1).** $|J_1(x)|\le2^{-1/2}$ for real $x$.

## 1. The interpolation identity (proposers' Section 8, re-derived)

**Lemma 1.** Let $f$ be entire and even, with $|f|\le1$ on $\mathbb R$ and $|f(t)|\le e^{|\Im t|}$. Then for $b>0$
$$
 \cosh b-f(ib)=b\sinh b\Bigl(\frac{1-f(0)}{b^2}+2\sum_{k\ge1}\frac{1-(-1)^kf(k\pi)}{b^2+k^2\pi^2}\Bigr).
$$

*Proof.* Integrate $g(z)=f(z)/((z^2+b^2)\sin z)$ over the squares with vertical sides $\Re z=\pm(n+\tfrac12)\pi$ and horizontal sides $\Im z=\pm(n+\tfrac12)\pi$. On these contours $|\sin z|\ge c\,e^{|\Im z|}$ with $c>0$ independent of $n$. So $|g|=O(n^{-2})$ there, and the contour integrals tend to $0$. Summing the residues gives $\sum_{k\in\mathbb Z}(-1)^kf(k\pi)/(b^2+k^2\pi^2)+2\,\mathrm{Res}_{ib}=0$, with $\mathrm{Res}_{z=ib}\,g=f(ib)/(2ib\sin(ib))=-f(ib)/(2b\sinh b)$. Hence $f(ib)=b\sinh b\sum_k(-1)^kf(k\pi)/(b^2+k^2\pi^2)$. Applying the same identity to $f=\cos$, which gives $\cosh b$, and subtracting proves the claim. $\square$

With Input R, $f(ib)=3$. Put $D_k=1-(-1)^kf(k\pi)\in[0,2]$. Every summand is nonnegative, so $b\ge a$. If moreover $b\le2$, then, since $b\sinh b$ is increasing,
$$
\cosh b-3\ \ge\ 2a\sinh a\sum_{k\ge1}\frac{D_k}{4+k^2\pi^2}.\tag{1.1}
$$

## 2. Block inequality

**Lemma 2.** Under Input R with $b\le2$, for every integer $K\ge1$ and even $N$,
$$
\sum_{j=K}^{K+N-1}D_j\ \ge\ N-2M\sup_{0\le\rho\le1}\Bigl|\sum_{j=0}^{N-1}(-1)^jJ_0((K+j)\pi\rho)\Bigr|-\frac{32N}{\pi^2K^2}.
$$

*Proof.* From $H=S(b^2-t^2)/(b^2+t^2)$ and $f=3-2S$ we get $f(t)=3+2H(t)-c(t)$ with $c(t)=4b^2S(t)/(b^2+t^2)\in[0,32/t^2]$, using $S\le2$ and $b\le2$. Hence
$\sum_{j}(1-D_j)=\sum_j(-1)^jf(j\pi)=3\sum_j(-1)^j+2\int P\,d\gamma_3-\sum_j(-1)^jc(j\pi)$, where $P(\xi)=\sum_j(-1)^jJ_0(j\pi|\xi|)$ and the sums run over $j=K,\dots,K+N-1$. The first term vanishes because $N$ is even. The second is at most $2M\sup_\rho|P|$. The third is at most $\sum_j32/(\pi^2j^2)\le32N/(\pi^2K^2)$. Finally, re-indexing $j\mapsto j-K$ only changes the overall sign of the alternating sum. $\square$

## 3. The sharp asymptotic block bound

**Lemma 3.** Let $N\ge2$ be even, $K\ge N^4$ and $0\le\rho\le1$. Then
$$
\Bigl|\sum_{j=0}^{N-1}(-1)^jJ_0((K+j)\pi\rho)\Bigr|\ \le\ \sqrt{\frac{2}{\pi K}}\,S_N+E_N(K),\qquad E_N(K)=\sqrt{\tfrac2\pi}\Bigl(\tfrac13N^4K^{-3/4}+\tfrac14N^3K^{-5/4}\Bigr).
$$

*Proof.* Write $s=\pi\rho\in[0,\pi]$ and $x_j=(K+j)s$. If $s=0$ the sum is $\sum(-1)^j=0$.

*Small $s$: $0<s\le\sigma:=N^{-2}K^{-1/2}$.* Since $\sum_j(-1)^j=0$, the sum equals $\sum_j(-1)^j(J_0(x_j)-J_0(x_0))$. By D2, $|J_0'|=|J_1|\le2^{-1/2}$, so its modulus is at most $\sum_j js\,2^{-1/2}\le\tfrac{N^2}{2}\sigma\,2^{-1/2}=\tfrac{1}{2\sqrt2}K^{-1/2}$. On the other hand $S_N\ge r_N(\pi^-)=N/\sqrt\pi\ge2/\sqrt\pi$, so $\sqrt{2/(\pi K)}S_N\ge\tfrac{2\sqrt2}{\pi}K^{-1/2}>\tfrac{1}{2\sqrt2}K^{-1/2}$.

*Large $s$: $s\ge\sigma$.* Then $x_j\ge x_0=Ks\ge K^{1/2}N^{-2}\ge1$. By (0.1), replacing every $J_0(x_j)$ by $\sqrt{2/(\pi x_j)}\cos(x_j-\pi/4)$ costs at most $N\cdot\tfrac13\sqrt{2/\pi}\,x_0^{-3/2}\le\tfrac13\sqrt{2/\pi}\,N^4K^{-3/4}$ in total. Replacing $x_j^{-1/2}$ by $x_0^{-1/2}$ costs at most $\sqrt{2/\pi}\sum_j\tfrac{js}{2x_0^{3/2}}=\sqrt{2/\pi}\sum_j\tfrac{j}{2K^{3/2}s^{1/2}}\le\tfrac14\sqrt{2/\pi}\,N^3K^{-5/4}$, using $s^{-1/2}\le NK^{1/4}$. What remains is
$$
\sqrt{\tfrac{2}{\pi x_0}}\,\Re\Bigl(e^{i(x_0-\pi/4)}\sum_{j=0}^{N-1}(-1)^je^{ijs}\Bigr),
$$
whose modulus is at most $\sqrt{2/(\pi Ks)}\;|\sin(Ns/2)|/\cos(s/2)=\sqrt{2/(\pi K)}\,r_N(s)\le\sqrt{2/(\pi K)}\,S_N$. $\square$

The same proof works for any real weights $\beta_0,\dots,\beta_{N-1}$ with $\sum_j(-1)^j\beta_j=0$. One replaces $S_N$ by $S(\beta)=\sup_{0<s\le\pi}|\sum_j\beta_j(-1)^je^{ijs}|/\sqrt s$, and the error by $E_N(K)\max_j|\beta_j|$.

*Comparison.* For $N=2$, Lemma 3 says that $\sup_\rho|J_0(K\pi\rho)-J_0((K+1)\pi\rho)|\le(\sqrt{2/\pi}\,g_*+o(1))K^{-1/2}$, where $g_*^2=S_2^2=\max_{0<s\le\pi}4\sin^2(s/2)/s=8u_*/(1+4u_*^2)$ and $u_*=1.1655611\ldots$ is the root of $\tan u=2u$ in $(0,\pi/2)$. Then $(\sqrt{2/\pi}\,g_*)^2=0.92260\ldots$, against the value $3$ used by the proposers (their $\sqrt{3/k}$).

## 4. Main theorem

**Theorem 1 (finite-$N$ bound).** Let $N\ge2$ be even. Under Input R,
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)\ \ge\ \frac{a^2\,\Psi_N}{12\pi^2}.
$$

*Proof.* Fix $0<\epsilon<1<T$. Let $M$ be large and take a datum from Input R; if $L(M)=\infty$ there is nothing to prove. If $b>2$, then $L(M)\ge 2/\pi>C_0+1/M$ for large $M$, and the claim holds for that $M$. So assume $a\le b\le2$.

Let $K_i=K_0+iN$ with $K_0=\lceil\epsilon M^2\rceil$, for $0\le i\le I$ where $I$ is the largest index with $K_I\le TM^2$. For large $M$ we have $K_0\ge N^4$. Lemmas 2 and 3 give, with $t_i=K_i/M^2\in[\epsilon,T]$,
$$
\sum_{j=K_i}^{K_i+N-1}D_j\ \ge\ \Bigl(N-2\sqrt{\tfrac2\pi}\,S_N\,t_i^{-1/2}-\eta_M\Bigr)_+ ,\qquad
\eta_M=2M\,E_N(\epsilon M^2)+\frac{32N}{\pi^2\epsilon^2M^4}=O_{N,\epsilon}(M^{-1/2}).
$$
Each weight in a block satisfies $1/(4+k^2\pi^2)\ge1/(4+(K_i+N)^2\pi^2)$. The blocks are disjoint and $D_k\ge0$, so by (1.1)
$$
\cosh b-3\ \ge\ B(M):=2a\sinh a\sum_{i=0}^{I}\frac{(N-2\sqrt{2/\pi}\,S_Nt_i^{-1/2}-\eta_M)_+}{4+(K_i+N)^2\pi^2}.
$$
The quantity $B(M)$ depends only on $M,N,\epsilon,T$. Uniformly for $t_i\in[\epsilon,T]$, $M^4/(4+(K_i+N)^2\pi^2)=(\pi^2t_i^2)^{-1}(1+o(1))$. The points $t_i$ have spacing $N/M^2$, so $M^2B(M)$ is a Riemann sum:
$$
\liminf_{M\to\infty}M^2B(M)\ \ge\ \frac{2a\sinh a}{N\pi^2}\int_\epsilon^T\Bigl(N-2\sqrt{\tfrac2\pi}S_N\,t^{-1/2}\Bigr)_+\frac{dt}{t^2}.
$$
For $A,C>0$ and $t_0=(2C/A)^2$ one has $\int_{t_0}^\infty(A-2Ct^{-1/2})t^{-2}dt=A^3/(12C^2)$. Letting $\epsilon\to0$ and $T\to\infty$ (the integrand vanishes for $t<t_0$) gives
$$
\liminf M^2B(M)\ \ge\ \frac{2a\sinh a}{N\pi^2}\cdot\frac{N^3}{12\cdot(2/\pi)S_N^2}=\frac{a\sinh a}{12\pi}\Psi_N .
$$
Finally, $b\ge\operatorname{arcosh}(3+B)$. Since $\operatorname{arcosh}'$ is decreasing, $\operatorname{arcosh}(3+B)-a\ge B/\sqrt{(3+B)^2-1}$. Therefore
$$
M^2(L(M)-C_0)\ \ge\ \frac{M^2(b^2-a^2)}{2\pi}\ \ge\ \frac{a}{\pi}\,M^2(b-a)\ \ge\ \frac a\pi\cdot\frac{M^2B(M)}{\sqrt{(3+B(M))^2-1}},
$$
and $B(M)\to0$, so the liminf is at least $\frac a\pi\cdot\frac{a\sinh a\,\Psi_N/(12\pi)}{\sinh a}=\frac{a^2\Psi_N}{12\pi^2}$. $\square$

**Theorem 2 (block suprema).** For every even $N\ge20$,
$$
\pi-N^{-1/2}\ \le\ \Psi_N\ \le\ \pi .
$$

*Proof.* The upper bound holds because $S_N\ge r_N(\pi^-)=N/\sqrt\pi$. For the lower bound, write $s=\pi-\varepsilon$. For even $N$, $|\sin(Ns/2)|=|\sin(N\varepsilon/2)|$ and $\cos(s/2)=\sin(\varepsilon/2)$. Let $\eta=N^{-1/2}\le\pi/2$.

- (I) $\varepsilon\le\eta$. Using $|\sin(N\theta)|\le N|\sin\theta|$, $r_N(s)^2\le N^2/s\le N^2/(\pi-\eta)$.
- (II) $\eta\le\varepsilon\le\pi/2$. Here $\sin(\varepsilon/2)\ge\varepsilon/\pi$ and $s\ge\pi/2$, so $r_N^2\le\pi^2/(\varepsilon^2\cdot\pi/2)=2\pi/\varepsilon^2\le2\pi N$.
- (III) $s\le\pi/2$. Here $\cos(s/2)\ge2^{-1/2}$, so $r_N^2\le2\min(1,Ns/2)^2/s\le N$.

For $N\ge20>2\pi^2$ we have $N^2/(\pi-\eta)\ge N^2/\pi\ge2\pi N\ge N$. Hence $S_N^2\le N^2/(\pi-N^{-1/2})$. $\square$

**Theorem 3 (main result).** Under Input R,
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)\ \ge\ \frac{a^2}{12\pi}=\frac{C_0}{6}=0.08242309\ldots
$$

*Proof.* Combine Theorems 1 and 2 and let $N\to\infty$ through even integers. $\square$

The ratio to the proposers' endpoint is $\dfrac{a^2/(12\pi)}{2a^2/(9\pi^3)}=\dfrac{3\pi^2}{8}=3.7011\ldots$.

**Theorem 4 (certified finite-$N$ constants).** The exact checker certifies the upper bounds $S_N^2\le T_N$ in the table below, together with witnesses showing that each $T_N$ is within $0.1\%$ of the true supremum. This gives the stated lower bounds for $\Psi_N$ and for the constant in Theorem 1:

| $N$ | certified $S_N^2\le$ | $\Psi_N\ge$ | $a^2\Psi_N/(12\pi^2)\ge$ |
|---|---|---|---|
| 2 | 1.4495 | 2.75957 | 0.072400 |
| 4 | 5.2030 | 3.07514 | 0.080679 |
| 8 | 20.4755 | 3.12568 | 0.082005 |
| 16 | 81.6010 | 3.13721 | 0.082308 |
| 32 | 326.1100 | 3.14004 | 0.082382 |

For $N=2$ the exact value is $\Psi_2=4/g_*^2=(1+4u_*^2)/(2u_*)=2.76010\ldots$. With $N=2$ the constant is $a^2(1+4u_*^2)/(24\pi^2u_*)=0.07240\ldots$; this is the proposers' pairing argument with the sharp $J_0$ increment and already gives $3.25\times$ their constant.

## 5. Barrier for block functionals

Let $\beta=(\beta_0,\dots,\beta_{N-1})$ with $0\le\beta_j\le1=\max\beta_j$ and $\sum_j(-1)^j\beta_j=0$. The argument of Section 4 with weights $\beta$ is as follows. Use $\sum_jw_jD_j\ge w_{K+N}\sum_j\beta_jD_j$ on each block, the weighted versions of Lemmas 2 and 3, and the same Riemann sum. It gives
$$
\liminf M^2(L(M)-C_0)\ \ge\ \frac{a^2\Psi(\beta)}{12\pi^2},\qquad \Psi(\beta)=\frac{(\sum_j\beta_j)^3}{N\,S(\beta)^2}.
$$

**Theorem 5 (barrier).** $\Psi(\beta)\le\pi\sum_j\beta_j/N\le\pi$ for every such $\beta$. Hence no disjoint-block linear functional of this form, whatever its weights or length, can give a constant above $a^2/(12\pi)=C_0/6$. The weights $\beta\equiv1$ with $N\to\infty$ attain this value (Theorem 2).

*Proof.* At $s=\pi$, $|\sum_j\beta_j(-1)^je^{ij\pi}|=\sum_j\beta_j$, so $S(\beta)\ge\sum_j\beta_j/\sqrt\pi$. $\square$

*Remark (Lemma 3 is asymptotically sharp, so the barrier is a property of the method and not of our estimates).* Take $\rho=1-\theta/(\pi K)$ with $\theta\in[0,2\pi]$, so $s=\pi-\theta/K$. The Hankel phase $x_0-\pi/4$ then sweeps a full period, while $|\sum_j\beta_j(-1)^je^{ijs}|/\sqrt s\to\sum\beta_j/\sqrt\pi$. Thus $\sup_\rho|\sum_j\beta_j(-1)^jJ_0((K+j)\pi\rho)|\ge(1-o(1))\sqrt{2/(\pi K)}\,\sum\beta_j/\sqrt\pi$. The extremal frequencies sit on the boundary circle $|\xi|=1$ of the allowed disk. Going beyond $C_0/6$ needs information that sampling the third component at the nodes $k\pi$ does not carry, such as the joint vector constraint or the coupling between different blocks.

## 6. What remains open

- Existence of $\lim M^2(L(M)-C_0)$ and its value. Our bound shows that the sharp constant $\kappa$, if it exists, satisfies $\kappa\ge C_0/6$, conditional on Input R.
- An explicit upper constant. The proposers prove only $\limsup<\infty$.
- An independent verification of Input R, which is the external stability step.

## 7. Theorem-to-check mapping

| Statement | Checker section |
|---|---|
| $\pi$, $a=\operatorname{arcosh}3$, $C_0$, $C_0/6$, the proposers' constant, ratio $3\pi^2/8$ | [A1]–[A6] |
| Theorem 4: $S_N^2\le T_N$ for $N=2,4,8,16,32$, witnesses, $\Psi_N$, constants; consistency with Theorem 2 at $N=32$ | [C2]–[C32] |
| Pair constant: root $u_*$ of $\tan u=2u$, $g_*^2$, $\Psi_2$, comparison with $\sqrt3$ | [D1]–[D4], [E3] |
| Input D1 coefficients $a_1,a_2,a_3$ and $275/1024\le1/3$; the integral $A^3/(12C^2)$; the threshold $20>2\pi^2$ of Theorem 2 | [E1], [E2], [E4] |
| Sanity check of Input D1 at $x=4,6,10,15,20$ (exact power series for $J_0$); not a proof step | [F] |
| Adversarial negative controls | [N1]–[N10] |

The checker uses exact rational arithmetic with outward-rounded dyadic enclosures for $\pi$, $\sin$, $\cos$, $\exp$ and square roots. The suprema in Theorem 4 are certified by adaptive bisection of $(0,\pi]$. Each piece $[s_1,s_2]$ uses the bound $r_N^2\le\min\{N^2/s_1,\ (|\sin(Ns_1/2)|+N(s_2-s_1)/2)^2/(\sin^2((\pi-s_2)/2)\,s_1)\}$, with $\sin x\ge x-x^3/6+x^5/120-x^7/5040$ on $[0,2]$. The end pieces are $(0,s_0]$, bounded by $|\sin y|\le|y|$, and $[\pi_{\rm lo},\pi]$, bounded by the Dirichlet bound $r_N^2\le N^2/s$.

## References

- Physics Commons Issue #11327 and the proposers' analysis: X. Zhang, Z. Cui, *The cost of approaching an ideal Chern band*, proof.md at commit 0bb7f2f (github.com/DelicateNorman/chern-hopping-budget), Sections 3 to 11.
- M. Rupflin, S. Woodward, *A sharp quantitative stability result near infinitely concentrated minimisers*, arXiv:2603.25361v1, Theorem 1.1 (used only through Input R).
- NIST Digital Library of Mathematical Functions, Sections 10.14 (eq. 10.14.1) and 10.17 (eqs. 10.17.1, 10.17.3 and Section 10.17(iii)).
