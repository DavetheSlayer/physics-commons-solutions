# RESULTS: PC-91266 (Issue #11327), Partial progress

**Question.** Does $\lim_{M\to\infty}M^2(L(M)-C_0)$ exist, and what is it? Here $a=\operatorname{arcosh}3$ and $C_0=a^2/(2\pi)$.

**Main result (Theorem 6).** Under the same reduction the proposers use (Input R: the limiting plane datum, via Rupflin and Woodward, Theorem 1.1),
$$
\liminf_{M\to\infty}M^2(L(M)-C_0)\ \ge\ \frac{a^2}{6\pi}=\frac{C_0}{3}=0.1648461965\ldots
$$
The proposers' endpoint is $2a^2/(9\pi^3)=0.0222698\ldots$; the improvement factor is exactly $3\pi^2/4=7.4022\ldots$. Revision 2 follows the whole-tail approach suggested by the maintainer: start at $k\ge\tau M^2$ with $\tau=4/\pi^2$, use the weights $1/(4+k^2\pi^2)$, and take one supremum over $\rho$.

**Earlier block result (Theorem 3).** Under the same input, disjoint blocks give $\liminf\ge a^2/(12\pi)=C_0/6=0.0824230982\ldots$, which is $3\pi^2/8=3.7011\ldots$ times the proposers' endpoint.

**Ingredients.**

1. *Sharp block bound (Lemma 3).* This uses the DLMF 10.17(iii) Hankel remainder bounds and $|J_1|\le2^{-1/2}$. For even $N$ and $K\ge N^4$, $\sup_{0\le\rho\le1}|\sum_{j<N}(-1)^jJ_0((K+j)\pi\rho)|\le\sqrt{2/(\pi K)}\,S_N+E_N(K)$, where $S_N^2=\sup_{0<s\le\pi}\sin^2(Ns/2)/(\cos^2(s/2)s)$ and $E_N(K)=O_N(K^{-3/4})$ is explicit.
2. *Block inequality (Lemma 2) and interpolation identity (Lemma 1).* Together they give Theorem 1: $\liminf\ge a^2\Psi_N/(12\pi^2)$ with $\Psi_N=N^2/S_N^2$.
3. *Theorem 2.* $\pi-N^{-1/2}\le\Psi_N\le\pi$ for even $N\ge20$.
4. *Barrier (Theorem 5).* For every block functional with weights $0\le\beta\le1$, $\Psi(\beta)\le\pi$. So $C_0/6$ is the best constant obtainable by this method with disjoint blocks of length fixed as $M$ grows, each bounded separately. Lemma 3 is asymptotically sharp for each such block, and the extremal frequencies sit on the circle $|\xi|=1$.
5. *Whole tail (Lemmas 6 and 7, Theorem 6).* The same third-component samples at $k\pi$ give $C_0/3$ when a single supremum is taken over the whole weighted tail. Lemma 6 bounds the limiting integral by $2/3$ in absolute value, partly by an exact interval certificate.

**Certified constants (Theorem 4).**

| $N$ | $S_N^2\le$ | $\Psi_N\ge$ | constant $\ge$ |
|---|---|---|---|
| 2 | 1.4495 | 2.75957 | 0.072400 |
| 4 | 5.2030 | 3.07514 | 0.080679 |
| 8 | 20.4755 | 3.12568 | 0.082005 |
| 16 | 81.6010 | 3.13721 | 0.082308 |
| 32 | 326.1100 | 3.14004 | 0.082382 |

Pair case: $u_*\in[1.165561,1.165562]$ solves $\tan u=2u$, $g_*^2=8u_*/(1+4u_*^2)\in[1.4492220,1.4492228]$, and $\Psi_2=(1+4u_*^2)/(2u_*)$. The sharp squared increment constant is $(2/\pi)g_*^2<0.9228$, against the proposers' $3$.

**Verifier.** `python3 -I -B verify_certificate.py`: 345 exact checks, including 17 adversarial negative controls. Exit 0. Exit 2 under `-O`. Standard library only (`fractions`, `sys`), no floats. The correction of Lemma 7(a) is certified in [H9], [N16] and [N17]. The constant $C_0/3$ is unchanged.

**Open.**

- Whether the limit exists, and its value; we know only that it is at least $C_0/3$, conditional on R.
- An explicit upper constant.
- An independent check of Input R.
- Whether other weights or additional information improve the whole-tail constant $C_0/3$.
