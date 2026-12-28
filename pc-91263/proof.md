# PC-91263 (Issue #11300): spectral and conservation-law constraints on unequal-mass equally spaced choreographies

**Status: Partial progress.** This note does not decide Chenciner's question. It proves four exact, unconditional theorems that every counterexample has to satisfy, in every size $n$ and in every Euclidean dimension $d\ge 2$, unless a theorem says otherwise. Theorem 3 is an exact characterization: it shows precisely how far the "strictly extreme body" sign argument reaches.

## 0. Setting and notation

Fix $n\ge 2$, $T>0$, $d\ge 2$ and a $C^2$ map $p:\mathbb R\to\mathbb R^d$ of period $T$. Put $x_i(t)=p(t+iT/n)$, with indices read mod $n$. This is consistent because $p$ is $T$-periodic. Assume $x_i(t)\ne x_j(t)$ for $i\ne j$, and write $r_{ij}=|x_i-x_j|$. For $a\in\mathbb R^n$ define
$$F_i[a](t)=\sum_{j\ne i}a_j\,\frac{x_j(t)-x_i(t)}{r_{ij}(t)^3}.$$
$F_i[a]$ is linear in $a$. Let $\omega=e^{2\pi \mathrm i/n}$ and $\chi_k(j)=\omega^{kj}$. For $f:\mathbb Z_n\to\mathbb C$ write $\hat f(k)=\sum_j f_j\omega^{-jk}$, and call $\{k:\hat f(k)\ne 0\}$ its spectrum. Let $\sigma$ be the cyclic shift $(\sigma a)_j=a_{j+1}$. Put $\rho_s(\tau)=|p(\tau+sT/n)-p(\tau)|$ for $1\le s\le n-1$ and $V(\tau)=\sum_{s=1}^{n-1}\rho_s(\tau)^{-1}$. Then $r_{i,i+s}(t)=\rho_s(t+iT/n)$ and $V_i(t):=\sum_{j\ne i}r_{ij}^{-1}=V(t+iT/n)$.

A **counterexample** is such data together with positive masses $m$, not all equal, satisfying $\ddot x_i=F_i[m]$ for all $i$ and $t$, with $G=1$.

**Lemma 0 (strict extreme body).** At every instant $t$ there are an index $i$ and a unit vector $e$ such that $\langle x_j-x_i,e\rangle<0$ for every $j\ne i$.
*Proof.* The finitely many distinct points have only finitely many directions $e$ for which $\max_j\langle x_j,e\rangle$ is attained twice. Take any other $e$ and let $i$ be the unique maximizer. $\square$

## 1. The admissible mass space

**Theorem 1.** Fix a counterexample and let $A=\{a\in\mathbb R^n:\ \ddot x_i\equiv F_i[a]\ \forall i\}$ and $D=A-A$.
1. $A$ is a $\sigma$-invariant affine subspace containing $m$ and $\bar m\mathbf 1$, where $\bar m=\frac1n\sum m_j$.
2. $D$ is a nonzero $\sigma$-invariant linear subspace of $\{\delta:\sum_j\delta_j=0\}$, and $F_i[\delta]\equiv 0$ for every $\delta\in D$ and every $i$.
3. Its spectrum $S=\bigcup_{\delta\in D}\mathrm{spec}(\delta)$ satisfies $S=-S$, $0\notin S$ and $S\ne\emptyset$. Also $D=\mathrm{span}_{\mathbb R}\{\mathrm{Re}\,\chi_k,\mathrm{Im}\,\chi_k: k\in S\}$.

*Proof.* (1) $A$ is affine because $F_i[a]$ is affine in $a$. Now take $a\in A$. Use $x_j(t)=x_{j-1}(t+T/n)$ and set $t'=t+T/n$. The equation for body $i+1$ at time $t$ reads $\ddot x_i(t')=\sum_{j'}a_{j'+1}(x_{j'}-x_i)(t')/r_{ij'}(t')^3=F_i[\sigma a](t')$. As $t$ ranges over $\mathbb R$ so does $t'$, so $\sigma a\in A$. Hence $\frac1n\sum_k\sigma^k m=\bar m\mathbf 1\in A$.
(2) $D$ is linear and $\sigma$-invariant. It contains $m-\bar m\mathbf 1\ne 0$, because $m$ is not constant. For $a,a'\in A$, $F_i[a-a']=\ddot x_i-\ddot x_i=0$. If $\delta\in D$, then $\frac1n\sum_k\sigma^k\delta=\bar\delta\mathbf 1\in D$, so $F_i[\bar\delta\mathbf 1]\equiv 0$. At a strict extreme body (Lemma 0), $\langle F_i[\mathbf 1],e\rangle=\sum_{j\ne i}\langle x_j-x_i,e\rangle r_{ij}^{-3}<0$, which forces $\bar\delta=0$.
(3) $D_{\mathbb C}=D\otimes\mathbb C$ is $\sigma$-invariant. $\sigma$ is diagonalized by the characters, which have distinct eigenvalues $\omega^k$, so $D_{\mathbb C}=\bigoplus_{k\in S}\mathbb C\chi_k$. Because $D_{\mathbb C}$ is closed under conjugation and $\overline{\chi_k}=\chi_{-k}$, we get $S=-S$, and the real points are as stated. $0\notin S$ comes from (2), and $S\ne\emptyset$ because $D\ne 0$. $\square$

In particular, for each $k\in S$ the **mode identity** $\sum_{j\ne i}\omega^{k(j-i)}(x_j-x_i)r_{ij}^{-3}\equiv 0$ holds for all $i$. This is the known observation of Chenciner and of Bang, Chenciner and Simó that the motion is also an equal-mass solution, made exact here.

## 2. Pointwise isotropy

**Theorem 2.** For all $\delta,\delta'\in D$ and all $t$, $\sum_{i<j}(\delta_i\delta'_j+\delta_j\delta'_i)\,r_{ij}(t)^{-1}=0$. Consequently, for every $k\in S$ and every $t$:
$$\sum_{i<j}\cos\tfrac{2\pi k(j-i)}{n}\,\frac1{r_{ij}(t)}=0,\qquad \sum_{i<j}\frac{\omega^{k(i+j)}}{r_{ij}(t)}=0.$$
Equivalently, $C_k(\tau)=\sum_{s=1}^{n-1}\cos\frac{2\pi ks}{n}\,\rho_s(\tau)^{-1}$ has zero Fourier coefficients at every multiple of $n$, so in particular its time mean vanishes. Likewise $R_k(\tau)=\sum_{s=1}^{n-1}\omega^{ks}\rho_s(\tau)^{-1}$ has zero Fourier coefficients at every $m\equiv-2k \pmod n$.

*Proof.* For any symmetric weights $w_{ij}$ there is the algebraic identity $\sum_i\delta_i\langle x_i,\sum_{j\ne i}\delta_j(x_j-x_i)w_{ij}\rangle=-\sum_{i<j}\delta_i\delta_j r_{ij}^2w_{ij}$: pair $(i,j)$ with $(j,i)$. This is checked exactly in [D] of the verifier. Take $w_{ij}=r_{ij}^{-3}$. The inner sum is $F_i[\delta]\equiv 0$, so the quadratic form $Q_t(\delta)=\sum_{i<j}\delta_i\delta_j/r_{ij}$ vanishes on $D$, and polarization gives the bilinear statement. Now take $\delta=\mathrm{Re}(e^{\mathrm i\varphi}\chi_k)\in D$ and $\theta_j=2\pi kj/n$. Then $\delta_i\delta_j=\frac12[\cos(\theta_i-\theta_j)+\cos(\theta_i+\theta_j+2\varphi)]$, and since $Q_t(\delta)=0$ for every $\varphi$, both displayed sums vanish. For the choreography form, write $j=i+s$. The ordered double sum gives $\sum_i C_k(t+iT/n)\equiv 0$ and $\sum_i\omega^{2ki}R_k(t+iT/n)\equiv0$. The $m$-th Fourier coefficient of $\sum_i\omega^{ci}g(t+iT/n)$ is $\hat g_m\sum_i\omega^{(c+m)i}=n[\,n\mid c+m\,]\hat g_m$; these character sums are checked exactly in [E]. $\square$

Theorem 2 is in the spirit of Celli (2003), who bounds the ratio of the smallest to the largest mutual distance. We state it in exact pointwise and bilinear form because Theorem 4 uses it.

## 3. Spectral obstruction from a strictly extreme body (exact characterization)

For a prime $p\mid n$ let $H_p=\{0,\frac np,\dots,(p-1)\frac np\}\le\mathbb Z_n$ and $\delta_p=\mathbf 1_{H_p\setminus\{0\}}-(p-1)e_0$.

**Lemma 3.1.** $\hat\delta_p(k)=0$ if $p\mid k$, and $\hat\delta_p(k)=-p$ if $p\nmid k$.
*Proof.* $\sum_{j\in H_p}\omega^{-jk}$ is the sum of $\omega^{-(n/p)tk}$ over $t\in\mathbb Z_p$, which is $p$ if $p\mid k$ and $0$ otherwise. Subtract $1+(p-1)=p$. This is verified exactly in $\mathbb Z[x]/\Phi_n$ for all $n\le40$ and all $k$ in [A]. $\square$

**Theorem 3.** (a) In every counterexample, for every prime $p\mid n$ there is a frequency $k\in\{1,\dots,n-1\}$ with $p\nmid k$ and $k\notin S$.
(b) (Sharpness.) Let $C_0=\{\delta:\delta_j\ge 0\ \forall j\ne 0\}$. For a $\sigma$-invariant $D$ with spectrum $S$ ($0\notin S$, $S=-S$), $D\cap C_0\ne\{0\}$ holds if and only if some prime $p\mid n$ has $\{k: p\nmid k\}\subseteq S$. So (a) is exactly what the single-strictly-extreme-body linear sign argument can give.

*Proof.* (a) Suppose $\{k:p\nmid k\}\subseteq S$. By Lemma 3.1 and Theorem 1(3), $\delta_p\in D$, and so is $\delta^{(i)}=\sigma^{-i}\delta_p$, with $\delta^{(i)}_j=\delta_p(j-i)$. At any instant choose $i,e$ as in Lemma 0. Then $0=\langle F_i[\delta^{(i)}],e\rangle=\sum_{j\in i+(H_p\setminus\{0\})}\langle x_j-x_i,e\rangle r_{ij}^{-3}<0$, a contradiction, since the index set is nonempty because $p\ge2$.
(b) "If": $\delta_p\in D\cap C_0$. "Only if": let $0\ne\delta\in D\cap C_0$ and $h_j=\delta_j\ge0$ for $j\ne0$. Since $\sum\delta=0$, $\delta_0=-\sum_{j\ne0}h_j$, and some $h_{j_0}>0$. For $k\notin S\cup\{0\}$ we have $\hat\delta(k)=0$. Taking real parts gives $\sum_{j\ne0}h_j(1-\cos\frac{2\pi jk}n)=0$, so $h_j=0$ unless $n\mid jk$. Hence $n\mid j_0k$ for every $k\in K:=\{1,\dots,n-1\}\setminus S$. Put $q=n/\gcd(n,j_0)>1$. Then $n\mid j_0k\iff q\mid k$, so any prime $p\mid q$ divides every element of $K$, which is the claim. The equivalence is cross-checked in [B] by brute force over all $S$ for $n\le20$, and by an independent exhaustive 0/1 cone search with exact cyclotomic spectra for $n\le12$. $\square$

**Corollaries** (exact census in [C]).
- $n=2,3$: no counterexample in any dimension. This recovers known results.
- $n=4$: $S=\{2\}$, so the mass deviation is alternating, $m=(a,b,a,b)$.
- $n=5$: $S$ is a single class, $\{1,4\}$ or $\{2,3\}$.
- $n=6$: $S\in\{\{1,5\},\{2,4\},\{3\},\{2,3,4\}\}$. The other three classes are excluded.
- $n=q$ prime: $S$ cannot be all of $\mathbb Z_q\setminus\{0\}$. Exactly $2^{(q-1)/2}-2$ of the $2^{(q-1)/2}-1$ spectral classes survive.
- For all $n$, a mass deviation with full spectrum (every $\hat\mu(k)\ne0$) is impossible. More generally, it is impossible for $\hat\mu$ to be nonzero at every frequency prime to some prime factor $p$ of $n$.
- Surviving / total spectral classes: $n=8$: 11/15, $n=12$: 53/63, $n=30$: 32606/32767.

## 4. Conservation-law Fourier gaps

**Theorem 4.** In every counterexample, for every $k\in S$ and every integer $m\equiv\pm k\pmod n$, the $m$-th Fourier coefficient (period $T$) vanishes for each of:
$$p,\qquad L=p\wedge\dot p,\qquad h=\tfrac12|\dot p|^2-\bar m V,\qquad w=\langle p,\ddot p\rangle+\bar m V .$$
This holds in any dimension, with $\wedge$ the bivector, which in the plane is the scalar cross product.

*Proof.* Fix $k\in S$. Then $a(s)=\bar m\mathbf 1+s\delta\in A$ for all real $s$ and all $\delta\in D$, in particular for $\delta=\mathrm{Re}(e^{\mathrm i\varphi}\chi_k)$. For any $a\in A$ the following hold by symmetric pairing. All are checked exactly with symbolic symmetric weights in [D].
(i) $\sum_ia_i\ddot x_i=\sum_ia_iF_i[a]=0$;
(ii) $\frac{d}{dt}\sum_ia_ix_i\wedge\dot x_i=\sum_ia_ix_i\wedge F_i[a]=0$;
(iii) $\frac d{dt}\big(\frac12\sum_ia_i|\dot x_i|^2-\sum_{i<j}a_ia_jr_{ij}^{-1}\big)=0$;
(iv) $\sum_ia_i\langle x_i,\ddot x_i\rangle=-\sum_{i<j}a_ia_jr_{ij}^{-1}$.
Take the coefficient of $s$ in each.
(i) gives $\sum_i\delta_i\ddot x_i\equiv0$, so $\sum_i\delta_ix_i$ is affine in $t$ and bounded, hence constant.
(ii) gives $\sum_i\delta_i L(t+iT/n)$ constant.
(iii) gives $\sum_i\delta_i h(t+iT/n)$ constant, using $\sum_{i<j}(\delta_i+\delta_j)r_{ij}^{-1}=\sum_i\delta_iV_i$.
(iv) gives $\sum_i\delta_iw(t+iT/n)\equiv0$.
Since $\varphi$ is arbitrary, each relation also holds with $\delta=\chi_k$. For a continuous $T$-periodic $g$, the $m$-th coefficient of $\sum_i\omega^{ki}g(t+iT/n)$ is $n[\,n\mid k+m\,]\hat g_m$ ([E]). A constant has no coefficient at $m\ne0$, and $m\equiv-k\not\equiv0$, so $\hat g_m=0$ for all $m\equiv-k$. Finally $-k\in S$ gives the same for $m\equiv k$. The $s^2$ coefficients of (iii) and (iv) reproduce Theorem 2. $\square$

The statement for $p$ is Chenciner's known Fourier-gap observation. The gaps for $L$, $h$ and $w$, together with Theorem 2's $C_k,R_k$ gaps, extend it to quantities that can be read off a candidate orbit. Any certified equal-mass choreography whose $p$, $L$, $h$, $w$, $C_k$ or $R_k$ has a nonzero coefficient in the forbidden residue classes, for every $k$ allowed by Theorem 3, cannot carry unequal masses.

## 5. Theorem-to-check map

| Statement | Verifier section |
|---|---|
| Lemma 3.1 (spectrum of $\delta_p$), $n=2..40$, all $p\mid n$, all $k$ | [A] (exact in $\mathbb Z[x]/\Phi_n$) |
| Theorem 3(b) characterization, all $S$, $n\le20$; independent 0/1 cone search $n\le12$ | [B] |
| Corollaries / census $n\le30$, prime formula $2^{(q-1)/2}-2$ | [C] |
| Symmetric-pairing identities (i)-(iv) and isotropy polarization (Thms 1, 2, 4) | [D] (exact rationals, symbolic weights, $d=2,3$) |
| Character sums $\sum_i\omega^{(l+m)i}=n[n\mid l+m]$ (Thms 2, 4) | [E] |
| Lemma 0 / Theorem 3(a) sign pattern on exact random configurations | [F] |
| 10 adversarial negative controls | [N] |

## 6. What remains open

The question itself remains open. Theorem 3 leaves surviving spectra for every $n\ge4$: for example the alternating mode at $n=4$, single classes at $n=5$, and four classes at $n=6$. Closing those needs input beyond the linear sign argument at one extreme body. The literature (Celli 2003; Tibboel 2020) reports exclusion for $n\le5$ in the plane, and the proposers' unreviewed analysis claims $n\le7$; we neither reprove nor rely on those.
