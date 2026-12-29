# REVISIONS: PC-91266 (Issue #12395)

## 2026-12-29 Revision 2

1. **Fixed.** The closing claim of the Section 5 remark in proof.md said that going beyond $C_0/6$ needs information that the third-component samples at $k\pi$ do not carry. This claim is withdrawn. Theorem 5 and all corresponding summaries now state the barrier only for disjoint blocks whose length is fixed as $M$ grows, with each block bounded separately.

   Following the maintainer's suggestion, the new Section 5.1 proves more than the requested restriction. With $\tau=4/\pi^2$ and the weights $1/(4+k^2\pi^2)$, a single supremum over $\rho$ gives, under Input R,
   $$
   \liminf_{M\to\infty}M^2(L(M)-C_0)\ge\frac{a^2}{6\pi}=\frac{C_0}{3}
   $$
   (Theorem 6). This confirms the maintainer's numerical estimate. The proof uses a finite upper cutoff $T M^2$ and then lets $T\to\infty$. Lemma 6 bounds the limiting integral uniformly in frequency, and Lemma 7 justifies the limit uniformly on $0\le\rho\le1$. Theorem 3 and the other block statements are retained as earlier results.

The verifier now has 295 exact checks, including 15 negative controls (previously 126, including 10).
