# PC-91203 Revisions

## Revision 2 (2026-12-28)

Response to the needs-changes review by @Schuture on issue #11334 (2026-12-28).

### Point 1: sharpness of the annulus bound $4r - 2\sqrt{2}R$ -- withdrawn (claim weakened)

- **Maintainer:** the octagon vertex $(\sqrt{2}R - r, r)$ has squared norm $R^2 + (R - \sqrt{2}r)^2$, so it lies outside $B(0, R)$ for $R < \sqrt{2}r$; at $R = r$ the only admissible body is the disk, with mobility about $1.507r$ against the bound of about $1.172r$.
- **Check:** correct. $(\sqrt{2}R - r)^2 + r^2 = 2R^2 - 2\sqrt{2}Rr + 2r^2 = R^2 + (R - \sqrt{2}r)^2$. With $c = \sqrt{2}R$ this is $c^2/2 + (c - 2r)^2/2 > R^2$ for $c \ne 2r$, checked exactly for the four octagons of the old certificate (N15). At $R = r$: disk mobility $r(4 - 2\sqrt{2}\ln(\sqrt{2}+1)) \in (1.507r, 1.508r)$, bound $(4 - 2\sqrt{2})r \in (1.171r, 1.172r)$ (N16).
- **Change:** the sharpness and attainment claim is withdrawn in proof.md (Theorem 4(3) and new Remark 4.1), RESULTS.md, log.md, the issue text and the verifier (old P17 removed). The inequality $\oint_{\partial D} \mu\, d\ell \ge 4r - 2\sqrt{2}R$ is kept. The $V(T)$ enclosure $43/100 < V(T) < 241/100$ uses only the inequality and is unchanged. No claim is made about the optimal constant.

### Point 2: the monotone first-quadrant arc in the proof of Theorem 4(3) -- fixed

- **Maintainer:** the arc from $(0, b)$ to $(a, 0)$ need not be monotone for a general convex body (its topmost point can have $x > 0$); run the estimate between the topmost and rightmost points, or restrict to square-symmetric bodies.
- **Check:** correct. The rational octagon with vertices $(5/13, 12/13), (4/5, 3/5), (12/13, -5/13), (3/5, -4/5)$ and their negatives lies in an annulus with $R < \sqrt{2}r$, and its clockwise boundary crosses the positive $y$-axis on an edge with $dy > 0$ (N17).
- **Change:** we took the maintainer's first suggestion. The estimate now runs on the clockwise arc from a topmost point $T$ to the next rightmost point $E$. On that arc the outward normal stays in the closed first quadrant, so $dx \ge 0$, $dy \le 0$ and the slope $|dy|/|dx|$ is non-decreasing; the split-point estimate gives $\int \mu\, d\ell \ge \frac{1}{2}(y_T + x_E) - \frac{1}{2}(x_0 + y_0) \ge r - R/\sqrt{2}$, using $y_T, x_E \ge r$ (from $B(0, r) \subseteq D$) and $x_0 + y_0 \le \sqrt{2}R$. The other three arcs follow by rotation by $-\pi/2$, which preserves $\mu$ and the annulus. The statement holds for general convex bodies, not only square-symmetric ones, and the constant is unchanged.

### Verifier

- P17 (replaced): the inequality on 65 strictly convex rational polygons with exact rational inner/outer radii (65 with a positive bound, 18 with an off-axis topmost vertex).
- P21 (new): every step of the repaired argument on 260 arcs (four per polygon), and the four arcs sum exactly to the full mobility.
- N15, N16, N17 (new): reject the old equality octagon, attainment at $R = r$, and the old monotone-arc step.
- Totals: 21/21 positive certificates, 17/17 negative controls (38/38). Normal run exits 0; `python3 -O` exits 2; `check_output.txt` regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and reproduced byte for byte.

### Not changed

Theorems 1--3 and 5, and Theorem 4(1), (2), (4)--(6), were not under review and were not re-audited in this revision.
