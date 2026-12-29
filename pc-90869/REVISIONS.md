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
