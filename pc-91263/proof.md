# PC-91263 (Issue #11300): spectral and conservation-law constraints on unequal-mass equally spaced choreographies

**Status: Partial progress.** This note does not decide Chenciner's question. The spectral constraints in Theorems 1 and 3 are known results of Chenciner, or immediate corollaries of them, as detailed below. The quadratic relation $\sum_{i<j}\mu_i\mu_j/r_{ij}=0$ for $\mu=m-\bar m\mathbf 1$ is due to Celli, as detailed under Theorem 2. What this note adds is the polarised form of that relation on the whole space $D$, the cosine and phase identities, and the Fourier gaps of $C_k$, $R_k$, $L=p\wedge\dot p$, $h$ and $w$. These are necessary conditions for an unequal-mass choreography in every $n$ and every Euclidean dimension $d\ge 2$. The gap for $p$ itself is Chenciner's.

References for the revision:
- [Ch] A. Chenciner, *Are there perverse choreographies?*, https://perso.imcce.fr/alain-chenciner/choreos_perverses.2001.pdf. Theorems 1, 3(a) and the no-full-spectrum statement are attributed to this paper.
- [Ti] P. Tibboel, *Equal masses results for choreographies n-body problems*, arXiv:2003.10694v4.
- [Ce] M. Celli, *Sur les distances mutuelles d'une chorégraphie à masses distinctes*, C. R. Acad. Sci. Paris, Ser. I **337** (2003), 715-720, https://doi.org/10.1016/j.crma.2003.10.014. Read from the Numdam pdf. The abridged English version on p. 716, Lemma 1.2 and Lemma 2.1 are the parts used below. Lemma 1.3 of that note is a different identity, $\sum_{i<j}\mu_i\mu_j\|q_j-q_i\|^2=0$, and is not the relation credited here.

## 0. Setting and notation

Fix $n\ge 2$, $T>0$, $d\ge 2$ and a $C^2$ map $p:\mathbb R\to\mathbb R^d$ of period $T$. Put $x_i(t)=p(t+iT/n)$, with indices read mod $n$. This is consistent because $p$ is $T$-periodic. Assume $x_i(t)\ne x_j(t)$ for $i\ne j$, and write $r_{ij}=|x_i-x_j|$. For $a\in\mathbb R^n$ define
$$F_i[a](t)=\sum_{j\ne i}a_j\,\frac{x_j(t)-x_i(t)}{r_{ij}(t)^3}.$$
$F_i[a]$ is linear in $a$. Let $\omega=e^{2\pi \mathrm i/n}$ and $\chi_k(j)=\omega^{kj}$. For $f:\mathbb Z_n\to\mathbb C$ write $\hat f(k)=\sum_j f_j\omega^{-jk}$, and call $\{k:\hat f(k)\ne 0\}$ its spectrum. Let $\sigma$ be the cyclic shift $(\sigma a)_j=a_{j+1}$. Put $\rho_s(\tau)=|p(\tau+sT/n)-p(\tau)|$ for $1\le s\le n-1$ and $V(\tau)=\sum_{s=1}^{n-1}\rho_s(\tau)^{-1}$. Then $r_{i,i+s}(t)=\rho_s(t+iT/n)$ and $V_i(t):=\sum_{j\ne i}r_{ij}^{-1}=V(t+iT/n)$.

A **counterexample** is such data together with positive masses $m$, not all equal, satisfying $\ddot x_i=F_i[m]$ for all $i$ and $t$, with $G=1$.

**Lemma 0 (strict extreme body).** At every instant $t$ there are an index $i$ and a unit vector $e$ such that $\langle x_j-x_i,e\rangle<0$ for every $j\ne i$.
*Proof.* The finitely many distinct points have only finitely many directions $e$ for which $\max_j\langle x_j,e\rangle$ is attained twice. Take any other $e$ and let $i$ be the unique maximizer. $\square$

## 1. The admissible mass space

In the plane, [Ch, Proposition 1] gives the equal-mass solution with the arithmetic mean, and [Ch, Proposition 2] describes the admissible masses through a decomposition into subspaces invariant under the cyclic shift. The statement below records that description in character coordinates, for all real mass vectors rather than only positive ones, and in dimension $d$; see also [Ti, Lemma 2.1 and Remark 2.2]. The derivation is retained only to keep this note self-contained.

**Theorem 1 (known; Chenciner [Ch], Propositions 1-2).** Fix a counterexample and let $A=\{a\in\mathbb R^n:\ \ddot x_i\equiv F_i[a]\ \forall i\}$ and $D=A-A$.
1. $A$ is a $\sigma$-invariant affine subspace containing $m$ and $\bar m\mathbf 1$, where $\bar m=\frac1n\sum m_j$.
2. $D$ is a nonzero $\sigma$-invariant linear subspace of $\{\delta:\sum_j\delta_j=0\}$, and $F_i[\delta]\equiv 0$ for every $\delta\in D$ and every $i$.
3. Its spectrum $S=\bigcup_{\delta\in D}\mathrm{spec}(\delta)$ satisfies $S=-S$, $0\notin S$ and $S\ne\emptyset$. Also $D=\mathrm{span}_{\mathbb R}\{\mathrm{Re}\,\chi_k,\mathrm{Im}\,\chi_k: k\in S\}$.

*Proof.* (1) $A$ is affine because $F_i[a]$ is affine in $a$. Now take $a\in A$. Use $x_j(t)=x_{j-1}(t+T/n)$ and set $t'=t+T/n$. The equation for body $i+1$ at time $t$ reads $\ddot x_i(t')=\sum_{j'}a_{j'+1}(x_{j'}-x_i)(t')/r_{ij'}(t')^3=F_i[\sigma a](t')$. As $t$ ranges over $\mathbb R$ so does $t'$, so $\sigma a\in A$. Hence $\frac1n\sum_k\sigma^k m=\bar m\mathbf 1\in A$.
(2) $D$ is linear and $\sigma$-invariant. It contains $m-\bar m\mathbf 1\ne 0$, because $m$ is not constant. For $a,a'\in A$, $F_i[a-a']=\ddot x_i-\ddot x_i=0$. If $\delta\in D$, then $\frac1n\sum_k\sigma^k\delta=\bar\delta\mathbf 1\in D$, so $F_i[\bar\delta\mathbf 1]\equiv 0$. At a strict extreme body (Lemma 0), $\langle F_i[\mathbf 1],e\rangle=\sum_{j\ne i}\langle x_j-x_i,e\rangle r_{ij}^{-3}<0$, which forces $\bar\delta=0$.
(3) $D_{\mathbb C}=D\otimes\mathbb C$ is $\sigma$-invariant. $\sigma$ is diagonalized by the characters, which have distinct eigenvalues $\omega^k$, so $D_{\mathbb C}=\bigoplus_{k\in S}\mathbb C\chi_k$. Because $D_{\mathbb C}$ is closed under conjugation and $\overline{\chi_k}=\chi_{-k}$, we get $S=-S$, and the real points are as stated. $0\notin S$ comes from (2), and $S\ne\emptyset$ because $D\ne 0$. $\square$

In particular, for each $k\in S$ the **mode identity** $\sum_{j\ne i}\omega^{k(j-i)}(x_j-x_i)r_{ij}^{-3}\equiv 0$ holds for all $i$. This is known from the shift-invariant decomposition in [Ch, Proposition 2] and [Ch, equation (*)]. The fact that the motion is also an equal-mass solution is due to Chenciner [Ch, Proposition 1]; see also Bang, Chenciner and Simó.

## 2. Pointwise isotropy

**Theorem 2.** For all $\delta,\delta'\in D$ and all $t$, $\sum_{i<j}(\delta_i\delta'_j+\delta_j\delta'_i)\,r_{ij}(t)^{-1}=0$. Consequently, for every $k\in S$ and every $t$:
$$\sum_{i<j}\cos\tfrac{2\pi k(j-i)}{n}\,\frac1{r_{ij}(t)}=0,\qquad \sum_{i<j}\frac{\omega^{k(i+j)}}{r_{ij}(t)}=0.$$
Equivalently, $C_k(\tau)=\sum_{s=1}^{n-1}\cos\frac{2\pi ks}{n}\,\rho_s(\tau)^{-1}$ has zero Fourier coefficients at every multiple of $n$, so in particular its time mean vanishes. Likewise $R_k(\tau)=\sum_{s=1}^{n-1}\omega^{ks}\rho_s(\tau)^{-1}$ has zero Fourier coefficients at every $m\equiv-2k \pmod n$.

*Proof.* For any symmetric weights $w_{ij}$ there is the algebraic identity $\sum_i\delta_i\langle x_i,\sum_{j\ne i}\delta_j(x_j-x_i)w_{ij}\rangle=-\sum_{i<j}\delta_i\delta_j r_{ij}^2w_{ij}$: pair $(i,j)$ with $(j,i)$. This is checked exactly in [D] of the verifier. Take $w_{ij}=r_{ij}^{-3}$. The inner sum is $F_i[\delta]\equiv 0$, so the quadratic form $Q_t(\delta)=\sum_{i<j}\delta_i\delta_j/r_{ij}$ vanishes on $D$, and polarization gives the bilinear statement. Now take $\delta=\mathrm{Re}(e^{\mathrm i\varphi}\chi_k)\in D$ and $\theta_j=2\pi kj/n$. Then $\delta_i\delta_j=\frac12[\cos(\theta_i-\theta_j)+\cos(\theta_i+\theta_j+2\varphi)]$, and since $Q_t(\delta)=0$ for every $\varphi$, both displayed sums vanish. For the choreography form, write $j=i+s$. The ordered double sum gives $\sum_i C_k(t+iT/n)\equiv 0$ and $\sum_i\omega^{2ki}R_k(t+iT/n)\equiv0$. The $m$-th Fourier coefficient of $\sum_i\omega^{ci}g(t+iT/n)$ is $\hat g_m\sum_i\omega^{(c+m)i}=n[\,n\mid c+m\,]\hat g_m$; these character sums are checked exactly in [E]. $\square$

**Credit (Celli).** The quadratic relation for the single vector $\mu_i=m_i-\bar m$ is due to Celli [Ce]. The abridged English version on p. 716 states that, in a choreography, the configuration is at every instant an absolute equilibrium for the masses $\mu_i=m_i-m$, and that such an equilibrium satisfies $\sum_{1\le i<j\le N}\mu_i\mu_j/\|q_j-q_i\|^\alpha=0$. Lemma 1.2 is that absolute equilibrium. Lemma 2.1 states that a zero-multiplier central configuration for masses of sum zero satisfies $\sum_{1\le i<j\le N}m_im_j/\|q_j-q_i\|^\alpha=-\lambda\cdot F$, where $F$ is the common value of the forces; the abridged version applies this to the equilibrium, where the right-hand side vanishes. For the Newtonian exponent $\alpha=1$ the identity is $\sum_{i<j}\mu_i\mu_j/r_{ij}=0$. The distance-ratio bound in [Ce, Theorem 0.1] is a consequence of this identity. The earlier sentence in this note, which credited Celli only with a bound on the ratio of mutual distances, is withdrawn.

**What Theorem 2 adds to [Ce].** Celli's identity is $Q_t(\mu)=0$ for this one vector $\mu$. Theorem 2 adds three statements, which are the ones used below.
1. The polarised form $\sum_{i<j}(\delta_i\delta'_j+\delta_j\delta'_i)/r_{ij}=0$ for every pair $\delta,\delta'\in D$, not only for $\delta=\delta'=\mu$. Vanishing of the quadratic form on the line $\mathbb R\mu$ does not imply vanishing on a larger space $D$.
2. The cosine and phase identities $\sum_{i<j}\cos(2\pi k(j-i)/n)/r_{ij}=0$ and $\sum_{i<j}\omega^{k(i+j)}/r_{ij}=0$, for every $k\in S$ and every $t$.
3. The Fourier gaps of $C_k$ and $R_k$: every multiple of $n$ is a zero of the Fourier series of $C_k$, and every frequency $m\equiv-2k\pmod n$ is a zero of the Fourier series of $R_k$.

## 3. Known spectral obstruction by collision, and the reach of the extreme-body argument

For a prime $p\mid n$ let $H_p=\{0,\frac np,\dots,(p-1)\frac np\}\le\mathbb Z_n$ and $\delta_p=\mathbf 1_{H_p\setminus\{0\}}-(p-1)e_0$.

**Lemma 3.1.** $\hat\delta_p(k)=0$ if $p\mid k$, and $\hat\delta_p(k)=-p$ if $p\nmid k$.
*Proof.* $\sum_{j\in H_p}\omega^{-jk}$ is the sum of $\omega^{-(n/p)tk}$ over $t\in\mathbb Z_p$, which is $p$ if $p\mid k$ and $0$ otherwise. Subtract $1+(p-1)=p$. This is verified exactly in $\mathbb Z[x]/\Phi_n$ for all $n\le40$ and all $k$ in [A]. $\square$

**Theorem 3.** (a) (Known; immediate corollary of [Ch, Proposition 2], by the collision argument used there.) In every counterexample, for every prime $p\mid n$ there is a frequency $k\in\{1,\dots,n-1\}$ with $p\nmid k$ and $k\notin S$.
(b) (Reach of one argument.) Let $C_0=\{\delta:\delta_j\ge 0\ \forall j\ne 0\}$. For a $\sigma$-invariant $D$ with spectrum $S$ ($0\notin S$, $S=-S$), $D\cap C_0\ne\{0\}$ holds if and only if some prime $p\mid n$ has $\{k: p\nmid k\}\subseteq S$. So the single-strictly-extreme-body linear sign argument reaches (a) and nothing beyond it. This part only measures that argument; it gives no additional exclusion.

*Proof.* (a) Suppose $\{k:p\nmid k}\subseteq S$. By Lemma 3.1 and Theorem 1(3), $\delta_p\in D$. For any $a\in A$, Newton's third law gives $\sum_ia_i\ddot x_i=\sum_ia_iF_i[a]=\sum_{i<j}a_ia_j\big((x_j-x_i)+(x_i-x_j)\big)r_{ij}^{-3}=0$. Thus $\sum_ia_ix_i$ is affine in $t$ and periodic, hence constant. Taking $a=m$ and $a=m+\delta_p$, we find that $z(t)=\sum_j(\delta_p)_j\,p(t+jT/n)$ is constant (in the plane this is the position part of [Ch, equation (*)]). Averaging $z$ over the $n$ time shifts $rT/n$ gives $0$, because $\sum_j(\delta_p)_j=0$. Hence $z\equiv0$, that is,
$$p\,p(t)=\sum_{r=0}^{p-1}p\Big(t+\frac{rT}{p}\Big).$$
The right-hand side is unchanged when $t$ is replaced by $t+T/p$, so $p$ has period $T/p$. In Fourier terms: Theorem 4's known gap for $p$ says that $\hat p_m=0$ whenever $p\nmid m$, which is the same statement. Therefore $x_{i+n/p}(t)=p(t+iT/n+T/p)=x_i(t)$, a collision. This contradicts the assumption that the bodies are distinct. $\square$
(The earlier version used the extreme-body sign argument for (a). That argument is valid but unnecessary: Chenciner already excludes collisions on the subspace carrying the motion, in the proof of [Ch, Proposition 2], at the start of the proof of [Ch, Proposition 3], and in [Ch, Remark 2].)

*Proof of (b).* "If": $\delta_p\in D\cap C_0$. "Only if": let $0\ne\delta\in D\cap C_0$ and $h_j=\delta_j\ge0$ for $j\ne0$. Since $\sum\delta=0$, $\delta_0=-\sum_{j\ne0}h_j$, and some $h_{j_0}>0$. For $k\notin S\cup\{0\}$ we have $\hat\delta(k)=0$. Taking real parts gives $\sum_{j\ne0}h_j(1-\cos\frac{2\pi jk}n)=0$, so $h_j=0$ unless $n\mid jk$. Hence $n\mid j_0k$ for every $k\in K:=\{1,\dots,n-1\}\setminus S$. Put $q=n/\gcd(n,j_0)>1$. Then $n\mid j_0k\iff q\mid k$, so any prime $p\mid q$ divides every element of $K$, which is the claim. The equivalence is cross-checked in [B] by brute force over all $S$ for $n\le20$, and by an independent exhaustive 0/1 cone search with exact cyclotomic spectra for $n\le12$. $\square$

**Corollaries** (exact census in [C]).
- For all $n$, a mass deviation with full spectrum (every $\hat\mu(k)\ne0$) is impossible. More generally, it is impossible for $\hat\mu$ to be nonzero at every frequency prime to some prime factor $p$ of $n$. This is known: it is immediate from [Ch, Proposition 2] and the collision argument above, since $\mathrm{spec}(\mu)\subseteq S$.
- $n=2,3$: no counterexample in any dimension. This recovers known results.
- $n=q$ prime: $S$ cannot be all of $\mathbb Z_q\setminus\{0\}$. Exactly $2^{(q-1)/2}-2$ of the $2^{(q-1)/2}-1$ spectral classes pass the test of Theorem 3(a). Passing that test is only a necessary condition and does not mean that such a choreography exists.
- Spectral classes passing the test of Theorem 3(a) / total spectral classes: $n=8$: 11/15, $n=12$: 53/63, $n=30$: 32606/32767.

**Previous small-$n$ lists, withdrawn as results (superseded).** The previous version listed, from Theorem 3(a) alone: $n=4$, $S=\{2\}$; $n=5$, $S=\{1,4\}$ or $\{2,3\}$; $n=6$, $S\in\{\{1,5\},\{2,4\},\{3\},\{2,3,4\}\}$. These lists are not claimed as results. Earlier work is stronger:
- [Ch, Proposition 3]: there is no planar perverse choreography for $n\le 5$. [Ch, Proposition 4]: for six bodies in the plane, only $m_1=m_3=m_5\ne m_2=m_4=m_6$ remains possible, that is, $S=\{3\}$.
- [Ti, Theorem 1.2]: let $d_{\mathrm{sp}}$ be the dimension spanned by the point masses at almost every time, as in [Ti, Remark 1.1]. If $d_{\mathrm{sp}}=n-1$, or $d_{\mathrm{sp}}=n-2$, or $n$ is odd and $d_{\mathrm{sp}}=n-3$, all masses are equal; if $n$ is even and $d_{\mathrm{sp}}=n-3$, the odd-labelled masses are equal and the even-labelled masses are equal. Thus masses are equal for $n=4$ when $d_{\mathrm{sp}}\in\{2,3\}$ (and alternating when $d_{\mathrm{sp}}=1$), equal for $n=5$ when $d_{\mathrm{sp}}\in\{2,3,4\}$, and for $n=6$ equal when $d_{\mathrm{sp}}\in\{4,5\}$ and alternating when $d_{\mathrm{sp}}=3$.

The superseded lists remain visible only as the historical census output of [C], which counts spectra that the condition of Theorem 3(a) alone does not exclude.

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

The statement for $p$ is Chenciner's known Fourier-gap observation ([Ch, equation (*) and Proposition 2]). The quadratic relation for $\mu=m-\bar m\mathbf 1$ is Celli's [Ce]. Beyond [Ch], [Ti] and [Ce], this note offers the polarised form on $D$, the cosine and phase identities, the Fourier gaps of $C_k$ and $R_k$, and the gaps for $L$, $h$ and $w$. They extend the known gap to quantities that can be read off a candidate orbit. They follow by taking first variations of the standard conservation laws and the Lagrange-Jacobi identity along the known family of admissible masses. Any certified equal-mass choreography whose $p$, $L$, $h$, $w$, $C_k$ or $R_k$ has a nonzero coefficient in the forbidden residue classes, for every $k$ allowed by Theorem 3, cannot carry unequal masses.

## 5. Theorem-to-check map

| Statement | Verifier section |
|---|---|
| Lemma 3.1 (spectrum of $\delta_p$), $n=2..40$, all $p\mid n$, all $k$ | [A] (exact in $\mathbb Z[x]/\Phi_n$) |
| Theorem 3(b) characterization, all $S$, $n\le20$; independent 0/1 cone search $n\le12$ | [B] |
| Census of spectra passing Theorem 3(a), $n\le30$, prime formula $2^{(q-1)/2}-2$ (small-$n$ lists superseded) | [C] |
| Symmetric-pairing identities (i)-(iv) and isotropy polarization (Thms 1, 2, 4) | [D] (exact rationals, symbolic weights, $d=2,3$) |
| Character sums $\sum_i\omega^{(l+m)i}=n[n\mid l+m]$ (Thms 2, 4) | [E] |
| Lemma 0 / sign pattern on exact random configurations | [F] |
| Collision derivation of Theorem 3(a); scope of the cited results for $n=4,5,6$ | [G] |
| Celli quadratic relation on one vector, failure on a second sum-zero vector, polarisation, cosine product at $n=6$, Lemma 1.3 versus $1/r$ | [R3] |
| 20 adversarial negative controls | [N] |

## 6. What remains open

The question itself remains open in general. By [Ch, Propositions 3-4] there is no planar unequal-mass choreography for $n\le5$, and for $n=6$ in the plane only $S=\{3\}$ can occur; [Ti, Theorem 1.2] covers the higher-dimensional cases listed in Section 3. Theorem 3 alone is weaker than these results. The relation $\sum_{i<j}\mu_i\mu_j/r_{ij}=0$ for $\mu=m-\bar m\mathbf 1$ is cited from [Ce] and is not offered as new. The polarised form, the cosine and phase identities, and the Fourier gaps give only necessary conditions. The proposers' unreviewed analysis claims exclusion for $n\le7$; we neither reprove nor rely on that analysis. We cite the exclusion results of [Ch] and [Ti], and Celli's identity, without reproving them.
