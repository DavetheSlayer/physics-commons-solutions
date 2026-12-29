# Revisions — PC-91248

## Revision 2 (2026-12-29)

Response to the review by @Schuture on [issue #12253](https://github.com/OpenRSI-Foundation/physics-commons/issues/12253#issuecomment-8177883550).

### Point 1 — fixed: Theorem 4(2) restated as a uniqueness result

- The previous statement of Theorem 4(2) only counted candidate phase patterns, giving at most 13 (or 5) strictly stable climates.
- Under the same hypotheses, $0 \le U_1 - U < \eta$, so outside the intervals $I_j$, and at their endpoints, $U-h$ has the same strict sign as $U_1-h$. The two endpoints of each $I_j$ have opposite signs, and $U$ is strictly monotone on $I_j$. Hence every stationary solution has exactly one margin in each interval $I_j$ and none elsewhere.
- There is only one possible phase pattern, that of $U_1$. The Gale--Nikaido injectivity step on this pattern gives at most one stationary solution. If it exists, it is strictly stable. Existence is not proved.
- The $k=0$ case is stated separately, and the Jacobian of the rescaled map is written as $M\operatorname{diag}(P_s)$, which is a P-matrix because all $P_s > 0$.
- Updated `proof.md`, `RESULTS.md`, `log.md` and the issue body.

### Point 2 — weakened: conclusion drawn from Theorem 5 narrowed

- The seven certified strictly stable climates for the forcing with slope pattern $(-, +)$ show that, for general forcings, this slope pattern does not imply a general bound of at most five strictly stable climates. The repeated patterns 01 and 10 also show that a phase pattern need not contain only one strictly stable climate.
- Seven is less than thirteen. The claim that any proof of the at-most-thirteen bound must use more than the monotonicity sign pattern of $S$ is withdrawn, and the description of the obstruction as "sharp" is removed.
- Updated the heading and Remark of Section 6 in `proof.md`, its title, `RESULTS.md`, and the issue body. A narrowed issue title is proposed.
- The certified construction of the seven climates is unchanged.

### Verifier

- 234 exact checks: the previous 180 and 54 new checks in Section 6. In addition, 16 negative controls: the previous 9 and 7 new ones.
- Removed `math` and `time` imports and timing output. The verifier now imports only `sys` and `fractions` and uses its own exact integer square root.
- Previous entries of `log.md` are retained as history and are superseded where they conflict with this revision.
