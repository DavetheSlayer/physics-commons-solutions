# PC-91266: a sharper lower bound for the total-hopping penalty near an ideal Chern band

**Problem.** Physics Commons PC-91266 (Issue #11327). This file is self-contained apart from (i) the reduction to a limiting plane datum stated in the problem's "Results for review", which is the proposers' analysis and uses Rupflin and Woodward's Theorem 1.1, and (ii) two cited facts about $J_0$ from the DLMF. Both are stated explicitly below.

**Status: Partial progress.** We prove
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)\ \ge\ \frac{a^2}{6\pi}=\frac{C_0}{3}=0.1648461965\ldots
$$
under the same reduction the proposers use (Theorem 6). This follows the whole-tail approach suggested in the review of this submission. It is twice the constant $C_0/6$ and improves the proposers' lower endpoint $2a^2/(9\pi^3)=0.0222698\ldots$ by the exact factor $3\pi^2/4=7.4022\ldots$.

Sections 1 to 5 retain the earlier block argument, which gives $C_0/6=a^2/(12\pi)=0.0824230982\ldots$, improving the proposers' endpoint by $3\pi^2/8=3.7011\ldots$. We prove that $C_0/6$ is the largest constant obtained when the samples are divided into disjoint blocks whose length is fixed as $M$ grows and each block is bounded by a separate supremum (Theorem 5). This barrier does not apply to a single supremum over a whole tail. The existence and value of the limit remain open, and so does the upper side.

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

**Input D2 (DLMF 10.14.1, both clauses).** For real $x$, $|J_\nu(x)|\le 1$ when $\nu\ge 0$, and $|J_\nu(x)|\le 2^{-1/2}$ when $\nu\ge 1$. In particular $|J_0(x)|\le 1$ and $|J_1(x)|\le 2^{-1/2}$. The second clause is the one used for the block estimates; the first is needed in Lemma 7(a).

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

## 5. Barrier for fixed-length block functionals

Let $\beta=(\beta_0,\dots,\beta_{N-1})$ with $0\le\beta_j\le1=\max\beta_j$ and $\sum_j(-1)^j\beta_j=0$. Here $N$ and $\beta$ are fixed independently of $M$, and the supremum over $\rho$ is taken separately for each block. The argument of Section 4 with weights $\beta$ is as follows. Use $\sum_jw_jD_j\ge w_{K+N}\sum_j\beta_jD_j$ on each block, the weighted versions of Lemmas 2 and 3, and the same Riemann sum. It gives
$$
\liminf M^2(L(M)-C_0)\ \ge\ \frac{a^2\Psi(\beta)}{12\pi^2},\qquad \Psi(\beta)=\frac{(\sum_j\beta_j)^3}{N\,S(\beta)^2}.
$$

**Theorem 5 (barrier for fixed-length blocks).** $\Psi(\beta)\le\pi\sum_j\beta_j/N\le\pi$ for every such $\beta$. Hence no disjoint-block linear functional of this form, with $N$ and $\beta$ fixed as $M\to\infty$ and with each block bounded separately, can give a constant above $a^2/(12\pi)=C_0/6$. The weights $\beta\equiv1$ with $N\to\infty$ attain this value (Theorem 2).

*Proof.* At $s=\pi$, $|\sum_j\beta_j(-1)^je^{ij\pi}|=\sum_j\beta_j$, so $S(\beta)\ge\sum_j\beta_j/\sqrt\pi$. $\square$

*Remark (Lemma 3 is asymptotically sharp for each fixed block).* Take $\rho=1-\theta/(\pi K)$ with $\theta\in[0,2\pi]$, so $s=\pi-\theta/K$. The Hankel phase $x_0-\pi/4$ then sweeps a full period, while $|\sum_j\beta_j(-1)^je^{ijs}|/\sqrt s\to\sum\beta_j/\sqrt\pi$. Thus $\sup_\rho|\sum_j\beta_j(-1)^jJ_0((K+j)\pi\rho)|\ge(1-o(1))\sqrt{2/(\pi K)}\,\sum\beta_j/\sqrt\pi$. The extremal frequencies sit on the boundary circle $|\xi|=1$ of the allowed disk. The phase shift that aligns a fixed block changes across a tail whose length grows with $M$. Consequently, the same third-component samples at the nodes $k\pi$, taken together over a whole tail with a single supremum over $\rho$, give a larger constant, as shown in Section 5.1. The earlier closing statement, that going beyond $C_0/6$ would require other information, is withdrawn.

### 5.1. A single supremum over the whole weighted tail

Define, for real $\theta$,
$$
\chi(\theta)=\cos\theta-\sin\theta=\Re\bigl((1+i)e^{i\theta}\bigr),
$$
so $|\chi|\le\sqrt2$, and every derivative of $\chi$ has the same bound. Set
$$
\mathcal I(x)=\int_1^\infty v^{-5/2}\chi(xv)\,dv,\qquad x\ge0.
$$

**Lemma 6.** For every $x\ge0$, $|\mathcal I(x)|\le 2/3$, with equality at $x=0$.

*Proof.* $\mathcal I(0)=\int_1^\infty v^{-5/2}\,dv=2/3$. If $\psi>0$ is continuously differentiable and decreases to $0$, integration by parts gives, for $x>0$,
$$
\left|\int_1^\infty\psi(v)e^{ixv}\,dv\right|
=\left|-\frac{\psi(1)e^{ix}}{ix}-\frac1{ix}\int_1^\infty\psi'(v)e^{ixv}\,dv\right|
\le\frac{2\psi(1)}x.
$$
Taking $\psi(v)=v^{-5/2}$ and multiplying by $1+i$ yields $|\mathcal I(x)|\le2\sqrt2/x$. Differentiation under the integral is justified by the integrable bound $\sqrt2\,v^{-3/2}$, and since $\sin\theta+\cos\theta=\Im((1+i)e^{i\theta})$, the same argument with $\psi(v)=v^{-3/2}$ gives
$$
|\mathcal I'(x)|\le\min\left(2\sqrt2,\frac{2\sqrt2}{x}\right)\qquad(x>0).
$$

*Small frequencies: $0<x\le1/16$.* Put $V=1/x\ge16$. For $\theta\ge0$, $1-\chi(\theta)\ge\sin\theta\ge\theta-\theta^3/6$. On $[1,V]$ use this inequality, and on $[V,\infty)$ use $1-\chi\ge1-\sqrt2$. Thus
$$
\begin{aligned}
\frac23-\mathcal I(x)
&\ge\int_1^V v^{-5/2}\left(xv-\frac{x^3v^3}{6}\right)dv
-(\sqrt2-1)\int_V^\infty v^{-5/2}\,dv\\
&\ge2x\bigl(1-V^{-1/2}\bigr)-\frac{x^3}{9}V^{3/2}
-(\sqrt2-1)\frac23x^{3/2}\\
&\ge x-\left(\frac19+\frac13\right)x^{3/2}
\ge x-\frac x9>0.
\end{aligned}
$$
For the opposite sign, use $-\chi(\theta)\le-1+\theta+\theta^2/2$ for $\theta\ge0$ on $[1,4]$, and $-\chi\le\sqrt2$ on $[4,\infty)$. Since $\int_1^4v^{-3/2}\,dv=1$, $\int_1^4v^{-1/2}\,dv=2$ and $\int_4^\infty v^{-5/2}\,dv=1/12$,
$$
-\mathcal I(x)\le-\frac7{12}+x+x^2+\frac{\sqrt2}{12}
<-\frac7{12}+\frac1{16}+\frac1{256}+\frac18<0.
$$

*Large frequencies: $x\ge17/4$.* $|\mathcal I(x)|\le8\sqrt2/17\le2/3$, because $(12\sqrt2)^2=288<289=17^2$.

*Middle frequencies: $1/16\le x\le17/4$.* The exact checker encloses $\mathcal I$ as follows. Partition $[1,64]$ into 40 cells whose endpoints are squares of rationals, and expand $\chi(xv)$ on each cell in a cubic Taylor polynomial about the midpoint $c$ of the cell. The moments $\int v^{-5/2}(v-c)^m\,dv$, $0\le m\le4$, are rational. The remainder is bounded using $|\chi^{(4)}|\le\sqrt2<3/2$. The integral over $[64,\infty)$ has modulus at most $\sqrt2\,(2/3)\,64^{-3/2}$. Trigonometric values are enclosed by the same rational routines used elsewhere in the checker. This gives a rational enclosure for each evaluated $x$. Enclosures at the midpoints of 20 intervals partitioning $[1/16,17/4]$, extended by the bound on $|\mathcal I'|$ above, show $|\mathcal I(x)|<2/3$ throughout. $\square$

**Lemma 7 (uniform tail kernel).** Fix $\tau=4/\pi^2$ and $T>\tau$, and put $U=\pi^2T>4$. For large $M\ge2$, let $K=\lceil\tau M^2\rceil$ and let $E$ be the largest integer $E\le\lfloor TM^2\rfloor$ for which $E-K$ is even. Put $\mathcal K_M=\{K,\dots,E-1\}$ and $w_k=1/(4+k^2\pi^2)$. Then $E>K$ for large $M$, and
$$
\limsup_{M\to\infty}\ M^3\sup_{0\le s\le\pi}
\left|\sum_{k\in\mathcal K_M}w_k(-1)^kJ_0(ks)\right|
\le\frac1{12}+\frac{2\sqrt2}{3}U^{-3/2}.
$$

*Proof.* Write $P_M(s)$ for $M^3$ times the sum inside the supremum, and set $\sigma=M^{-5/4}$. All sums below run over $k\in\mathcal K_M$. For large $M$, $\tau M^2\le k\le(T+1)M^2$, $w_k\le1/(k^2\pi^2)$, and $\sum_kw_k=O_\tau(M^{-2})$.

*(a) $0\le s\le\sigma$.* The index set $\mathcal K_M$ contains $E-K$ integers, an even number, so the sum pairs as $(K,K+1)$, $(K+2,K+3)$, ..., $(E-2,E-1)$. The $k$-th pair, with $k=K+2j$, contributes
$$
(-1)^k\bigl(w_k J_0(ks)-w_{k+1}J_0((k+1)s)\bigr).
$$
By Input D2, $|J_0|\le 1$ and $|J_1|\le 2^{-1/2}$. Since $J_0'=-J_1$, the mean value theorem gives $|J_0(ks)-J_0((k+1)s)|\le s/\sqrt2\le s$. The weights are strictly decreasing for $k\ge 0$:
$$
w_k-w_{k+1}=\frac{\pi^2(2k+1)}{(4+k^2\pi^2)\bigl(4+(k+1)^2\pi^2\bigr)}>0.
$$
Hence
\begin{align*}
\bigl|w_k J_0(ks)-w_{k+1}J_0((k+1)s)\bigr|
&=\bigl|(w_k-w_{k+1})J_0(ks)+w_{k+1}\bigl(J_0(ks)-J_0((k+1)s)\bigr)\bigr|\\
&\le(w_k-w_{k+1})\,|J_0(ks)|+w_{k+1}s\\
&\le(w_k-w_{k+1})+w_{k+1}s.
\end{align*}
Summing the differences of weights over the pairs only drops terms of the full telescope, and every dropped step $w_{m}-w_{m+1}$ is nonnegative, so
$$
\sum_{j\ge 0}\bigl(w_{K+2j}-w_{K+2j+1}\bigr)\le\sum_{m=K}^{E-2}(w_m-w_{m+1})=w_K-w_{E-1}\le w_K.
$$
The second pieces are at most $s\sum_{k\in\mathcal K_M}w_k$. Therefore
$$
\Bigl|\sum_{k\in\mathcal K_M}(-1)^kw_k J_0(ks)\Bigr|\le w_K+s\sum_{k\in\mathcal K_M}w_k.
$$

The estimate written in the previous version does not give this decay. The bound $|J_0(ks)-1|\le ks\le(T+1)M^2\sigma$, multiplied by $\sum_k w_k$, uses $\sum_k w_k=O_\tau(M^{-2})$ and produces only
$$
\Bigl|\sum_k w_k\bigl(J_0(ks)-1\bigr)\Bigr|\le(T+1)M^2\sigma\sum_k w_k=O_{\tau,T}(\sigma).
$$
After multiplication by $M^3$ this is $O_{\tau,T}(M^3\sigma)=O_{\tau,T}(M^{7/4})$, which tends to infinity, not the $O(M\sigma)$ claimed before. That smaller expression would follow from pulling $|J_0(ks)-1|$ out of the alternating sum as $(\sup|J_0-1|)\,|\sum_k(-1)^kw_k|$, and that comparison is false.

For the paired bound, $K=\lceil\tau M^2\rceil\ge\tau M^2$. For $M\ge 2$ one has $\tau M^2\ge 16/\pi^2>1$, so $K\ge 2$. Also $w_k\le 1/(\pi^2 k^2)$, and $k^{-2}\le(k-1)^{-1}-k^{-1}$, so $\sum_{k\ge K}k^{-2}\le 1/(K-1)$. Since $K-1\ge K/2$,
$$
\sum_{k\in\mathcal K_M}w_k\le\frac{1}{\pi^2(K-1)}\le\frac{2}{\pi^2 K}\le\frac{2}{\pi^2\tau M^2}=\frac{1}{2M^2},
$$
and $w_K\le 1/(\pi^2 K^2)\le 1/(\pi^2\tau^2 M^4)=\pi^2/(16M^4)$. With $s\le\sigma=M^{-5/4}$,
$$
|P_M(s)|\le M^3 w_K+M^3 s\sum_k w_k\le\frac{\pi^2}{16M}+\frac12 M^{-1/4}=O(M^{-1/4}).
$$
Case (a) therefore tends to $0$, uniformly in $s$. The constant in the limsup of Lemma 7 is read from case (c) and is unchanged, so the constant $C_0/3$ of Theorem 6 is unchanged.

Now let $\sigma\le s\le\pi$. Then $ks\ge\tau M^{3/4}\ge1$ for large $M$. By (0.1), replacing every $J_0(ks)$ by $\sqrt{2/(\pi ks)}\cos(ks-\pi/4)$ changes $P_M(s)$ by at most
$$
O_\tau\left(M\,(M^2\sigma)^{-3/2}\right)=O_\tau(M^{-1/8})\longrightarrow0,
$$
uniformly in $s$.

*(b) $\sigma\le s\le\pi-M^{-1}$.* The remaining main term is
$$
M^3\sqrt{\frac2{\pi s}}\ \Re\left(e^{-i\pi/4}\sum_k a_kq^k\right),
\qquad a_k=w_kk^{-1/2},\qquad q=-e^{is}.
$$
Here $|1-q|=2\cos(s/2)>0$, so every partial sum of $q^k$ has modulus at most $1/\cos(s/2)$. The coefficients $a_k$ are positive and decreasing. Summation by parts therefore bounds $|\sum_ka_kq^k|$ by $a_K/\cos(s/2)$, and $M^3a_K=O_\tau(M^{-2})$. If $s\le\pi/2$, then $\cos(s/2)\ge2^{-1/2}$ and $s^{-1/2}\le M^{5/8}$, giving $O_\tau(M^{-11/8})$. If $\pi/2\le s\le\pi-M^{-1}$, then
$$
\cos(s/2)=\sin\frac{\pi-s}{2}\ge\frac{\pi-s}{\pi}\ge\frac1{\pi M},
$$
giving $O_\tau(M^{-1})$.

*(c) $\pi-M^{-1}\le s\le\pi$.* Put
$$
\lambda=\frac{M^2(\pi-s)}{\pi^2}\in[0,M/\pi^2],\qquad
u_k=\frac{\pi^2k}{M^2},\qquad h=\frac{\pi^2}{M^2}.
$$
Since $(-1)^k\cos(ks-\pi/4)=\cos(k(\pi-s)+\pi/4)=\chi(\lambda u_k)/\sqrt2$, the main term equals
$$
\sqrt{\frac\pi s}\ \sum_k
\frac{h}{u_k^2+4\pi^2/M^4}\,
u_k^{-1/2}\,\chi(\lambda u_k).
$$
Replacing the denominator by $u_k^2$ changes this by $O_{\tau,T}(M^{-4})$. Let $\Phi_\lambda(u)=u^{-5/2}\chi(\lambda u)$. For $u\ge2$,
$$
|\Phi_\lambda'(u)|\le\sqrt2\left(\frac52u^{-7/2}+\lambda u^{-5/2}\right)=O(1+M).
$$
On each grid interval $[u_k,u_{k+1}]$, the difference between $\Phi_\lambda(u)$ and $\Phi_\lambda(u_k)$ is $O((1+M)h)=O(M^{-1})$. The endpoints $u_K$ and $u_E$ differ from $4$ and $U$ by $O(M^{-2})$. Thus the sum with denominator $u_k^2$ converges to $\int_4^U\Phi_\lambda(u)\,du$, uniformly for $\lambda$ in this range. Also $\sqrt{\pi/s}\to1$ uniformly here. Substituting $u=4v$ and applying Lemma 6,
$$
\left|\int_4^U u^{-5/2}\chi(\lambda u)\,du\right|
\le\left|\frac18\mathcal I(4\lambda)\right|
+\sqrt2\int_U^\infty u^{-5/2}\,du
\le\frac1{12}+\frac{2\sqrt2}{3}U^{-3/2}.
$$
Combining (a), (b) and (c) proves the lemma. $\square$

**Theorem 6 (whole-tail bound).** Under Input R,
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)\ \ge\ \frac{a^2}{6\pi}=\frac{C_0}{3}=0.1648461965\ldots.
$$

*Proof.* Fix $T>\tau=4/\pi^2$ and use the notation of Lemma 7. If $L(M)=\infty$ or $b>2$, the argument is the same as in Theorem 1. Let $a\le b\le2$. As in Lemma 2, $f(t)=3+2H(t)-c(t)$ with $0\le c(t)\le32/t^2$, so
$$
\sum_{k\in\mathcal K_M}w_kD_k
=\sum_kw_k-3\sum_k(-1)^kw_k
-2\int\sum_kw_k(-1)^kJ_0(k\pi|\xi|)\,d\gamma_3(\xi)
+\sum_kw_k(-1)^kc(k\pi).
$$
The alternating sum is at most $w_K$ in modulus, hence contributes $O_\tau(M^{-2})$ after multiplication by $M^2$. The correction contributes
$$
M^2\sum_{k\ge K}w_k\frac{32}{k^2\pi^2}
\le M^2\frac{32}{\pi^4}\sum_{k\ge K}k^{-4}=O_\tau(M^{-4}).
$$
The weighted Riemann sum gives $M^2\sum_kw_k\to\int_4^Uu^{-2}\,du=1/4-1/U$. By Lemma 7 and $\|\gamma_3\|\le M$, there is therefore a sequence $\eta_M\to0$, depending only on $M$ and $T$, such that every such datum satisfies
$$
M^2\sum_{k\in\mathcal K_M}w_kD_k\ge L_U-\eta_M,
\qquad
L_U=\frac14-\frac1U-2\left(\frac1{12}+\frac{2\sqrt2}{3}U^{-3/2}\right).
$$
Choose $U$ large enough that $L_U>0$. By (1.1) and $D_k\ge0$,
$$
\cosh b-3\ge B_M:=2a\sinh a\ M^{-2}\bigl(L_U-\eta_M\bigr)_+.
$$
Now $B_M\to0$. The conversion at the end of the proof of Theorem 1 gives
$$
\liminf_{M\to\infty}M^2\bigl(L(M)-C_0\bigr)
\ge\frac{a}{\pi\sinh a}\,2a\sinh a\,L_U
=\frac{2a^2}{\pi}L_U.
$$
Letting $T\to\infty$ gives $L_U\to1/4-1/6=1/12$, and hence the constant $a^2/(6\pi)=C_0/3$. $\square$

*Remark.* The constant $C_0/3$ is obtained only from the third-component samples at $k\pi$, without the vector constraint. The gain over separate blocks comes from the fixed Hankel phase: at $\rho=1$, $(-1)^k\cos(k\pi-\pi/4)=2^{-1/2}$, so the leading term of the tail kernel there is reduced by the factor $2^{-1/2}$ compared with the sum of the absolute amplitudes used for separate short blocks. At this endpoint, for general $c=\pi^2\tau>0$ and $z=c^{-1/2}$, the normalized value is $z^2-(4/3)z^3$. The identity
$$
\frac1{12}-\left(z^2-\frac43z^3\right)
=\left(z-\frac12\right)^2\left(\frac43z+\frac13\right)
$$
shows that $c=4$ maximizes this endpoint value. We do not claim that $C_0/3$ is optimal for the whole-tail method with other weights, or for the underlying problem.

## 6. What remains open

- Existence of $\lim M^2(L(M)-C_0)$ and its value. Our bound shows that the sharp constant $\kappa$, if it exists, satisfies $\kappa\ge C_0/3$, conditional on Input R.
- Whether other weights improve the constant $C_0/3$ of Theorem 6; the barrier of Theorem 5 applies only to fixed-length blocks bounded separately.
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
| Lemma 6: bound on the whole-tail integral; Theorem 6: constant $C_0/3$, ratio to the proposers' constant, choice of cutoff, finite checks of weighted sums | [H1]–[H8] |
| Lemma 7(a): telescoping comparison, paired weight drops, the pairing inequality, and the orders $M^{7/4}$ and $M^{-1/4}$ at $M=16$ | [H9] |
| Adversarial negative controls | [N1]–[N17] |

The checker uses exact rational arithmetic with outward-rounded dyadic enclosures for $\pi$, $\sin$, $\cos$, $\exp$ and square roots. The suprema in Theorem 4 are certified by adaptive bisection of $(0,\pi]$. Each piece $[s_1,s_2]$ uses the bound $r_N^2\le\min\{N^2/s_1,\ (|\sin(Ns_1/2)|+N(s_2-s_1)/2)^2/(\sin^2((\pi-s_2)/2)\,s_1)\}$, with $\sin x\ge x-x^3/6+x^5/120-x^7/5040$ on $[0,2]$. The end pieces are $(0,s_0]$, bounded by $|\sin y|\le|y|$, and $[\pi_{\rm lo},\pi]$, bounded by the Dirichlet bound $r_N^2\le N^2/s$.

## References

- Physics Commons Issue #11327 and the proposers' analysis: X. Zhang, Z. Cui, *The cost of approaching an ideal Chern band*, proof.md at commit 0bb7f2f (github.com/DelicateNorman/chern-hopping-budget), Sections 3 to 11.
- M. Rupflin, S. Woodward, *A sharp quantitative stability result near infinitely concentrated minimisers*, arXiv:2603.25361v1, Theorem 1.1 (used only through Input R).
- NIST Digital Library of Mathematical Functions, Sections 10.14 (eq. 10.14.1) and 10.17 (eqs. 10.17.1, 10.17.3 and Section 10.17(iii)).
