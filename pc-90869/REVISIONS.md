# Revision 2 of PC-90869 (answer to the review on issue #8012)

## Point 1: factor 2 in Theorem 1 (fixed)
The maintainer is right. For $(m,n) = (kN, \ell N) \ne 0$, $|q| = \sqrt{2\pi}M\sqrt{k^2+\ell^2}$, $|q|^2/2 = \pi M^2(k^2+\ell^2)$ and $L^2 = 2\pi M^2$, so the term $\frac{1}{2L^2}\frac{2\pi}{|q|}e^{-|q|^2/2}\hat N_e^2$ equals $\frac{1}{2\sqrt{2\pi}M^3}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}}\hat N_e^2$. The first version dropped the factor $\frac12$ of $H_{\mathrm{int}}$. Corrected:
- $c_M = \frac{1}{2\sqrt{2\pi}M^3}\sum_{(k,\ell)\ne0}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}}$ (Theorem 1(2));
- $E_M(N/2+1;v) - E_M(N/2-1;v) = 2Nc_M = \frac{1}{\sqrt{2\pi}M}\sum(\cdots) \le \frac{9}{\sqrt{2\pi}M}e^{-\pi M^2} < \frac{4}{M}e^{-\pi M^2}$ (Theorem 1(4)).

At $M = 2$ this gives $2Nc_2 = 8c_0 \in (2.78, 2.79)\times10^{-6}$, consistent with $c_0 \approx 3.5\times10^{-7}$ in Theorem 5 (which used the correct weight). The operator identities (PH identity with $c_M(N^2 - 2N\hat N_e)$, Theorem 2) are unchanged, since they are stated in terms of $c_M$.

Verifier: P15 (prefactor and exponent bookkeeping, formal in $2\pi$, $M = 2,\dots,10$), P16 (rational interval certificate at $M = 2$ for $2Nc_2$ and $c_0$, and $9/\sqrt{2\pi} < 4$), N13 (the old prefactor is twice the true one and gives $> 5.56\times10^{-6}$ at $M = 2$).

## Point 2: credit to the problem statement #7224 (fixed)
`proof.md` now has Section 1.1, and the issue text and `RESULTS.md` say the same: Remark 5 of #7224 states the orders $v^M$ and $v^{M/2}$ of Theorem 3(3) and the even degeneracy at $v = 0$; Remark 6 states the $v \to -v$ symmetry and the particle–hole relation up to a correction vanishing faster than any power of $1/M$; Remark 3 states the free-band value $D = 4v/\pi^2$ of Theorem 4. We present our proofs of these as alternative write-ups and list what we add: exact operator identities (folded representation with the explicit $c_M$, so the PH correction is exactly $2Nc_M$; structure-factor sum rule), the Kato-projection formulation in Theorem 3(3), the finite-$M$ closed form and zero-shell count of the free band and its $O(v/M)$ uniformity estimate, and Theorems 2, 3(1)–(2) and 5, which are not in the remarks.

## Other changes
- Wording: "five unconditional theorems", "lock down" and "complete self-contained rigorous proof" replaced by plainer statements.
- Verifier: wall-clock timing removed (deterministic output); 16 positive checks, 13/13 negative controls; `python3 -O` still exits 2.

# Revision 3 of PC-90869 (answer to the round-2 review on issue #8012, 2026-12-29)

## Point 1: single levels of a centre-of-mass doublet in Theorem 3(3) (fixed; curvature part narrowed)
The maintainer is right: the degree bound ($v^k$ coefficient of degree $\le k$) was shown only for the multiplet trace $\Sigma_*$, and $4\pi/M$-periodicity of a single level restricts which harmonics occur, not the order in $v$ at which they first appear ($v\cos(M\theta/2)$ is $4\pi/M$-periodic). That argument is withdrawn. We followed the suggested route (`proof.md`, Theorem 3(3)(a)–(c) and its proof):
- (a) $T_* = \mathrm{Tr}(P_* H^2) = E_+^2 + E_-^2$ has $v^k$ coefficients of degree $\le k$ and is $2\pi/M$-periodic, so the squared splitting $\mathcal{S}_* = (E_+ - E_-)^2 = 2T_* - \Sigma_*^2$ has $\theta$-independent coefficients $s_k$ for $k \le M - 1$, with uniform (Cauchy and Bernstein) bounds on the remainder and its $\theta$-derivatives.
- (b) Square root, two cases. If some $s_k \ne 0$ with $k < M$, the first such $j$ is even with $s_j > 0$ (since $\mathcal{S}_* \ge 0$ for $v$ of both signs), the levels are split, and every $\theta$-derivative of a level is $O(|v|^{M - j/2})$ with $M - j/2 \ge M/2 + 1$. Otherwise $0 \le \mathcal{S}_* \le C|v|^M$ and each level varies with $\theta$ by $O(|v|^{M/2})$. So each level depends on $\theta$ only from order $v^{M/2}$, uniformly in $\theta$.
- (c) Single-level Kohn curvature at $\theta = 0$: $O(|v|^{M/2})$ in the first case, and in the second case when $s_M(0) > 0$. When $s_k = 0$ for $k < M$ and $s_M(0) = 0$ (for example a doublet that stays degenerate at $\theta = 0$, as in Theorem 5), we no longer claim a curvature order: $\mathcal{S} = v^M(2 - 2\cos M\theta) + v^{M+2}$ has every property used, but $\partial_\theta^2\sqrt{\mathcal{S}}|_{\theta=0} = M^2|v|^{M/2-1}$.

The orders remain credited to Remark 5 of #7224, and the squared-splitting route to the maintainer. Theorem 5's remark now says that its $O(v)$ curvature is computed directly, since it is the degenerate case.

Verifier: P17 (the identity $(E_+ - E_-)^2 = 2\,\mathrm{Tr}A^2 - (\mathrm{Tr}A)^2$ for Hermitian $2\times2$ matrices, exponent bookkeeping, odd leading order excluded); P18 (exact Kato series on four $\mathbb{Z}_M$ ring models with the same flux periodicity, $M = 4, 6$, orders up to $M + 1$: the coefficients of $\Sigma_*$, $T_*$ and $\mathcal{S}_*$ have harmonics in $M\mathbb{Z}$ of degree $\le k$ and are constant below $v^M$; one split case with $j = 2$, and one case with $\mathcal{S}_* = O(v^M)$, $s_M(0) > 0$ and $s_M''(0) \ne 0$, where a single level depends on $\theta$ exactly from order $v^{M/2}$); N14 (periodicity alone allows $\theta$-dependence at order $v$); N15 (the degenerate-case example above). Totals: 18 positive checks, 15/15 negative controls; `python3 -O` exits 2.

Unchanged: the multiplet statement ($\Sigma_*$ constant in $\theta$ below $v^M$) and Theorems 1, 2, 3(1)–(2), 4, 5. The issue title is unchanged, since it does not mention single-level curvature.
