# Revisions: PC-91249

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12144.

### Point 1: scope of Corollary 2.2 (fixed)

- The reviewer is correct. Strict convexity of $g$ on $[\log\mu_\infty,\infty)$ controls a triple only when all three points lie in that interval, that is, only when $\mu/r \ge \mu_\infty$. The original statements in `proof.md`, `RESULTS.md` and the issue body omitted this condition.
- Corollary 2.2 now states two results. (a) The inequality holds for $\mu \ge \mu_\infty$ and $r > 1$ whenever $\mu/r \ge \mu_\infty$. (b) There exists a finite $\mu_* \ge \mu_\infty$ such that the inequality holds for every $\mu \ge \mu_*$ and every $r > 1$.
- Part (b) follows the reviewer's suggestion. With $\beta(\mu)=G(\mu)/((4/27)\sqrt\mu)$, the midpoint ratio is $\beta(\mu/r)\beta(r\mu)/\beta(\mu)^2$. Compactness and the limit at zero give $m>1$ with $\beta\ge m$ on $(0,\mu_\infty]$. Since $\beta(\mu)\to 1$, choose $\mu_*$ so that $\beta(\mu)^2<m$ for $\mu\ge\mu_*$. Then every crossing triple satisfies $\beta(\mu/r)\beta(r\mu)>m>\beta(\mu)^2$.
- The proof includes an abstract continuous countermodel showing why local convexity alone is insufficient. It is not a counterexample for the physical function $G$.
- The earlier fixed-ratio soft-end result of the proposers is credited. Wording about the remaining open part was clarified: it is sufficient to prove $g''\ge 0$ on $[1/16,\mu_\infty]$.
- Both $\mu_\infty$ and $\mu_*$ remain existential. For centers in $[\mu_\infty,\mu_*)$, nothing is claimed here about triples with $\mu/r<\mu_\infty$.

### Other changes

- The verifier imports only `sys` and `fractions`; `math.isqrt` was replaced by an integer square root, and timing output was removed.
- `check_output.txt` was regenerated: 221 positive checks (183 previous and 38 new) and 10/10 negative controls. NC9 rejects the superseded unrestricted inference at the same threshold; NC10 shows that the bare bound $\beta>1$ is insufficient for crossing triples.
