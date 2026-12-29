# Revisions: PC-91238

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12091.

### Point 1: closed form of the Theorem 3 tail (fixed)

- The written definition of the tail, $\sum_{k=s+1}^{\infty} 2(k+1)(k+2)(R_{\max}^{2k} + C_f R_{\max}^k)$, was unchanged. Its closed-form evaluation in `sum_k1k2_rk` was too small.
- Shifting the index by $k = s_0 + j$ gives $(k+1)(k+2) = (s_0+1)(s_0+2) + (2s_0+3)j + j^2$. The coefficient $c_2$ is the sum $\sum_{j \ge 0} j^2 r^j = r(1+r)/(1-r)^3$. The old value $2r^2/(1-r)^3 = \sum_{j \ge 0} j(j-1)r^j$ missed $r/(1-r)^2$.
- `c2` is now `r_iv * (one + r_iv) / omr3`, as the maintainer requested. `sum_k1k2_rk` was moved to module level so that the new checks can call it directly.
- All 76 subintervals of $[17, 34]$ still have a positive margin. The minimum occurs on $[20, 81/4]$ and the certified lower bound decreased from 0.000471 to 0.000468. The previous minimum margin is withdrawn.
- Theorems 1 and 3 retain their conclusions and ranges with the corrected bound. Theorem 2 is unaffected. The title is unchanged.
- The verifier checks the corrected formula against an independent exact expression and direct partial sums. NC9 rejects the old formula and NC10 rejects the old minimum margin.

### Other changes

- The verifier now imports only `sys` and `fractions`: `math.gcd` and `math.isqrt` were replaced by integer implementations, and timing was removed to make the output deterministic.
- `check_output.txt` was regenerated: 193 positive certificates and 10/10 negative controls.
