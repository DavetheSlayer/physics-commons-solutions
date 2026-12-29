# Revisions — PC-91242 (issue #11994)

## Revision 2 — 2026-12-28

Response to the maintainer review [on #11994](https://github.com/OpenRSI-Foundation/physics-commons/issues/11994#issuecomment-8175254646). Both disputed claims were incorrect. The corrected estimates preserve all previously stated uniqueness regions.

### 1. Theorem 3: coefficient $g_3$ — fixed

The former statement $g_3 = (p+L)R^2$ omitted the velocities $(-v, 0, +1)$ on the three left-hand particles nearest the origin, ordered from the origin outward. If particle 1 reaches the stationary particle 2 before particle 3 does, particle 3 reaches the origin. Thus
$$
g_3 = (p+L)R^2 + pRLq, \qquad q = \Pr(d_2/v < d_3),
$$
and $(p+L)R^2 \le g_3 \le (p+L)R^2+pRL$. The proof and Check Group 3 now use $\overline{A}_3 = R + 3[(p+L)R^2+pRL]$ and retain $r_3^{\mathrm{lo}} = R+(p+L)R^2$ as a lower bound on $g_1+g_3$ in $C_{\mathrm{eff}}$. All 480 cells still pass, which also repairs the part of Theorem 4A on $[23/25,1)$ that relies on Theorem 3.

| Region | Previous reported max $B/(\lambda+1)$ | Corrected max $B/(\lambda+1)$ |
|---|---|---|
| $\lambda \in [23/25, 1)$, $v \ge 4/5$ | 0.954946 | 0.965331 |
| $\lambda \in [9/10, 1)$, $v \ge 11/10$ | 0.944372 | 0.957367 |
| $\lambda \in [19/20, 1)$, $v \ge 3/5$ | 0.746371 | 0.751443 |

Checks: R1–R4, NC9, NC10.

### 2. Theorem 4, Stage 2: bound on $H(1)$ — fixed

The bound $\sum_i g_i w_{i,j} \le \overline{w}_j$ does not imply $H(1) \le r(l-S_{\neg H})$. At $(\lambda,v,p)=(4/5,1/2,427/1000)$, with $J_0=41$ and the deficits rounded down as in the verifier, the regression check certifies
$$
0.08347323 \le H(1) \le 0.08367515,
\qquad
r(l-S_{\neg H}) \le 0.08333485.
$$
This uses prefixes through index 121, the product constraint $p(1+r)(1+l)\le 1$, and $l = Y/(1-Y)$. The certified bounds give $l<1$ and $r<1$; then $r = R/p - H(1)$, because $X(1)=R+p(rl-H(1))=r/(1+r)$ and $p(1+r)(1+l)=1$.

The exclusion of $l \ge r$ now uses the maintainer's bound
$$
H(1)\le r\left(l-\sum_{j\le J_0} f_j\max\left(0,1-\frac{\overline{w}_j}{\rho}\right)\right),
$$
where $\rho$ is the certified prefix lower bound on $r$. The contraction already used $H(1)\le l-S_{\neg H}$ in the verifier; that inequality is valid because $\sum_i g_i w_{i,j}\le 1$, and the proof now states it separately. All 2,264 Theorem 4 cells still pass, and the reported Theorem 4 ratios are unchanged.

Checks: R5–R7, NC11.

### Additional verifier changes

- Removed the `math` and `time` imports and the timing line; integer square roots and binomial coefficients are computed with integer arithmetic.
- Rounded the upper endpoints of the three nonexact printed 4C decimal root brackets upward, so that the printed brackets contain the certified intervals. The other bracket was already exact to five decimals.
