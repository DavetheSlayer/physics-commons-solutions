# Results Summary: PC-91238

## Status
**Partial progress**, building on the supporting analysis of Zhang and Cui (PC-91238: global sign classification and unique zero of $L(K)$ on $[4, \infty)$, plus reduction of the uniform strict ordering threshold from $K \ge 54$ down to $K \ge 17$).

## Theorems

1. **Theorem 1 (Global Sign Classification and Unique Zero of $L(K)$ on $[4, \infty)$):**
   - $L(K) = -2\mathcal{D}(K)$ is $C^1$ on $[4, \infty)$ with $L'(K) \ge 0.06041508 > 0$ on $[4, 4.1]$ (35 certified subintervals).
   - $L(4.07703007124) \in [-8.52 \times 10^{-13}, -8.51 \times 10^{-13}] < 0 < [7.56 \times 10^{-13}, 7.57 \times 10^{-13}] \ni L(4.07703007125)$ (160-bit exact dyadic intervals, $J = 42$).
   - $L(K) \ge 0.00220607 > 0$ on $[4.1, 17]$ (76 certified subintervals via exact Mean Value Theorem), and $L(K) > 0$ on $[17, \infty)$ by Theorems 2 and 3.
   - **Conclusion:** $L(K)$ has a **unique zero** $K_* \in (4.07703007124, 4.07703007125)$ in $[4, \infty)$, and $L(K) \ge 0 \iff K \ge K_*$.

2. **Theorem 2 (Sharpened Purely Analytic Strong-Pinning Ordering for $K \ge 34$):**
   - Tightened analytic disk $|z| \le 1/12$ ($|\log| \le 0.424869$), sharpened cubic bound ($-12\tau^2\delta$ vs $-14\tau^2\delta$), exact quartic $[z^4]\log P_0$ formula verified on all 21 admissible 6-edge words (bulk Farey slope $\ge \frac{1}{2}\tau^4 > 779.2727$, identical $\tau^4$ endpoint cancellation, net adverse $[z^4] \le 326.1230\,\delta$ vs proposers' $63,198\,\delta$).
   - Certifies pointwise $\Xi_r - \Xi_p > 0$ (adverse sum $\le 35.875998 < \tau^2$, margin $\ge 3.602420 > 0$) and hence $W_{p/q}(K) < W_{r/q}(K)$ for all coprime $0 < p < r < q/2$ and all **$K \ge 34$** (down from $K \ge 54$).

3. **Theorem 3 (Uniform Strict Ordering for All $K \ge 17$):**
   - Using the $R_{\max}$ Green-decay discrete maximum principle on radius-$2$ Farey slopes (21 admissible 6-edge words) and the bilinear Mixed-Derivative Superposition Lemma (uniform over all $d = \ell q \ge 5$), certifies pointwise $\Xi_r - \Xi_p \ge 0.000468 > 0$ across all 76 subintervals covering $[17, 34]$.
   - Combined with Theorem 2, proves $W_{p/q}(K) < W_{r/q}(K)$ for all coprime $0 < p < r < q/2$ and all **$K \ge 17$**, eliminating **74.1%** of the open coupling gap $[K_*, 54)$.

## Verification Summary
- Verifier: `verify_certificate.py` (pure Python stdlib `int`/`Fraction`, zero floats, zero external dependencies).
- Command: `python3 verify_certificate.py` -> exit code `0`, **193 positive certificates + 10/10 adversarial negative controls** passed (recorded verbatim in `check_output.txt`).
- Revision 2 corrected the closed form of the Theorem 3 tail and reduced the certified minimum margin from 0.000471 to 0.000468; see `REVISIONS.md`.
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> exit code `2`.

## What Remains Open
- Uniform strict ordering $W_{p/q}(K) < W_{r/q}(K)$ for $K \in [K_*, 17)$, including at the unique zero $K = K_*$.
