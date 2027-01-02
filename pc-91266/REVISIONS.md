# REVISIONS: PC-91266 (Issue #12395)

## 2026-12-29 Revision 2

1. **Fixed.** The closing claim of the Section 5 remark in proof.md said that going beyond $C_0/6$ needs information that the third-component samples at $k\pi$ do not carry. This claim is withdrawn. Theorem 5 and all corresponding summaries now state the barrier only for disjoint blocks whose length is fixed as $M$ grows, with each block bounded separately.

   Following the maintainer's suggestion, the new Section 5.1 proves more than the requested restriction. With $\tau=4/\pi^2$ and the weights $1/(4+k^2\pi^2)$, a single supremum over $\rho$ gives, under Input R,
   $$
   \liminf_{M\to\infty}M^2(L(M)-C_0)\ge\frac{a^2}{6\pi}=\frac{C_0}{3}
   $$
   (Theorem 6). This confirms the maintainer's numerical estimate. The proof uses a finite upper cutoff $T M^2$ and then lets $T\to\infty$. Lemma 6 bounds the limiting integral uniformly in frequency, and Lemma 7 justifies the limit uniformly on $0\le\rho\le1$. Theorem 3 and the other block statements are retained as earlier results.

The verifier now has 295 exact checks, including 15 negative controls (previously 126, including 10).

## 2026-01-02 Revision 3

1. **Fixed.** The proof of case (a) of Lemma 7 ($0\le s\le\sigma$) used $|J_0(ks)-1|\le ks\le(T+1)M^2\sigma$ together with $\sum w_k=O(M^{-2})$. After multiplication by $M^3$ that estimate is $O(M^3\sigma)=O(M^{7/4})$, which does not tend to $0$. The written $O(M\sigma)$ would require pulling $|J_0(ks)-1|$ out of the alternating sum, and that comparison is false.
2. **Replacement.** Consecutive terms satisfy $|w_k J_0(ks)-w_{k+1}J_0((k+1)s)|\le(w_k-w_{k+1})+w_{k+1}s$, using $|J_0|\le 1$ and $|J_0'|=|J_1|\le 2^{-1/2}$ from DLMF 10.14.1 (both clauses; the page was opened). Pairing and the decrease of $w_k$ give $|P_M(s)|\le\pi^2/(16M)+\tfrac12 M^{-1/4}$. Case (a) still tends to $0$. The limsup constant of Lemma 7 is read from case (c), and $C_0/3$ is unchanged. No title change.

The verifier now has 345 exact checks, including 17 negative controls (previously 295, including 15).
