# Revisions: PC-91257

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12127.

### Point 1: Theorem 4(3), back-substitution (weakened)

- Theorem 4(3) assumed a strictly upper-triangular matrix $M$ with stated entry bounds without deriving such a matrix from the perturbed moment system of Theorem 4(2). Part (3) is now stated as a conditional lemma for an abstract matrix satisfying those assumptions.
- The claim that the perturbed system's back-substitution has sub-exponential amplification is withdrawn from the summary, Section 5, Section 6, \`RESULTS.md\` and the issue body. Constructing such a matrix for part (2) is listed as open in Section 6.
- The intermediate inequality $B_n \le C'(e/(2n^2))^{2n}$ was false for every constant $C'$: the ratio of the left side to $(e/(2n^2))^{2n}$ at least doubles at each step for $n \ge 6$. It is replaced by $B_n \le \frac{6}{5n^2(2n+1)}(e/n^2)^{2n} \le (e/n^2)^{2n}$.
- With $t=(C_0K)^{1/3}$, the terms $n>t$ are now split into $t<n\le 2t$, where the total logarithmic contribution is at most $(t+1)\log 2$, and $n>2t$, where $u_n<64^{-n}$ and the total is at most $1/63$. The conditional conclusion $\exp(O(K^{2/3}))$ is unchanged.

### Point 2: Theorem 3(1), Chebyshev coefficient bound (fixed)

- $p$ has degree up to $2K-3$, but the previous proof expanded it only up to $T_K$. The previous bound $|c_n|\le 2K(eK/j)^j$, $j=2n-3$, is false for $p=T_{57}$ with $K=30$ at $n=7$: the absolute value of the coefficient of $z^{11}$ is $491145707520$. This $T_{57}$ also satisfies the weighted coefficient constraint of Theorem 3.
- The expansion now runs over all odd degrees up to $2K-3$, of which there are $K-1$. Cauchy's estimate at $\rho=j/(2K)$ gives $|c_n|\le 2K(2eK/j)^j$.
- For high-order terms, $|z|\le \frac1{12}K^{-2/3}\le \frac1{12}\frac{j}{K}$, so $|c_n||z|^j\le 2K(e/6)^j\le 2K\cdot 2^{-j}$. The factor $\frac16$ used at this step in the previous proof was not sharp; retaining $\frac1{12}$ compensates for the factor 2. Thus $\theta(K)$ and both parts of Theorem 3 are unchanged.

### Other changes

- The verifier now imports only \`sys\` and \`fractions\` and prints no timing. \`check_output.txt\` was regenerated: 830 positive checks and 14/14 negative controls (844 total).
- Earlier entries in \`log.md\` are retained as a historical record.
