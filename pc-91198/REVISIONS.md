# PC-91198 Revision Record

## Revision 2 (2026-12-28)

Answers the needs-changes review by @Schuture on issue #11395 (2026-12-28). The main enclosure $41.5817 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) < 86.4255$ is unchanged and does not use any withdrawn statement.

### Point 1: $K < 1/3$ as the exact barrier between embedded and immersed 3-turn conical bands

**Verdict: weakened (claim withdrawn; Theorem 2 restated as a sufficient condition).**

- The maintainer is right. Theorem 2 proves embeddedness only for the choice $g_0 = (1+K)\varepsilon$, and $g_0$ is a free parameter of Theorem 1.
- Re-derivation: keeping $g_0$ free, the Step 5 estimate gives $dy_0/h \le \frac{3K-1}{2} + \frac{(3K+1)\varepsilon}{2} - g_0$. This reduces to (9) at $g_0 = (1+K)\varepsilon$, and it is negative for any $K$ once $g_0 > \frac{3K-1}{2} + \frac{(3K+1)\varepsilon}{2}$, exactly as the maintainer states (certificates P23, P24; for $K = 3/8$, $\varepsilon = 1/100$ the threshold is $117/1600$).
- A positive Step 5 bound only means the argument does not apply; it does not show that Turn 2 pierces Panel 0. We have not reproduced the maintainer's floating-point reconstruction, but nothing in our proof contradicts it.
- Changes:
  - Claim (issue body item 2 and the "Which open part" line): "exact global embeddedness criterion" and "exact geometric barrier" are replaced by "sufficient embeddedness criterion for $g_0 = (1+K)\varepsilon$".
  - Theorem 2 is titled "a Sufficient Condition", and new Remark 2.1 records the free-$g_0$ bound, says a failed bound is not a piercing, and shows that enlarging $g_0$ alone does not improve the cosine family (its $\varepsilon \downarrow 0$ cost is $6\pi^2(1+K)J$, certificate P25).
  - Former Theorem 6 is withdrawn (proof.md Section 7).
  - Control N04 no longer says "pierces Panel 0". N03--N05 now only record that the Theorem 2 argument does not cover $K \ge 1/3$. New control N15 rejects the withdrawn "exact barrier" statement.
  - Open obstruction 3 in RESULTS.md is rewritten: embeddedness for $K \ge 1/3$ is open.

### Point 2: about 85.59 as the embedded 3-turn conical infimum, the conditional reduction and Route A / Route B

**Verdict: weakened (all three withdrawn).**

- The value $\approx 85.59$ was the infimum of $12\pi^2(1-K)J_{\Phi,\zeta}$ under $K \le 1/3$, a restriction that Point 1 shows is not established as necessary.
- For the maintainer's band ($\Phi = \pi t$, $\zeta = \frac34\cos(\pi t)$, $K = 3/8$, $\varepsilon = 1/100$, $g_0 = (1+K)\varepsilon$) we certify the limiting cost formula $\frac{4\pi^2}{3}(2 + \frac{1}{1+\varepsilon})(3(1-K) + (3+K)\varepsilon)J \in (84.925767, 84.925768)$, matching the maintainer's $\approx 84.93$ (certificate P26). New control N16 rejects the withdrawn 85.59 statement.
- Removed: the 85.59 statement, Theorem 6 (both parts, including the $\approx 55.34$ "immersed" ceiling, which relied on the same piercing reading), the conditional reduction, and the Route A / Route B dichotomy, from the claim, proof.md Sections 1 and 7, RESULTS.md and the issue body.
- Not claimed: if the $K = 3/8$ band were proved embedded for all small $w$ and $\varepsilon$, the upper bound would drop to $12\pi^2 \cdot \frac58 J(3/4) \in (83.700372, 83.700373)$. This is listed as open.

### Other changes

- Verifier: the `math` and `time` imports are removed (local exact integer `isqrt` and `comb`), and the timing output is removed. All earlier certified values are unchanged. New checks P23--P26 and N15--N16: 42/42 pass (26 positive, 16 negative). `python3 -O` exits 2.
- The issue body's checker verdict no longer quotes a runtime.
- Title: unchanged. It names only the enclosure, which still stands.

### Files

- [`proof.md`](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91198/proof.md): Section 1 items 3 and 5, Section 4 (Theorem 2 title, Remark 2.1), Section 7 (withdrawal), Section 8 counts.
- [`RESULTS.md`](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91198/RESULTS.md): Revision 2 note, Theorem 2 and Theorem 6 rows, open obstruction 3, verification counts.
- [`verify_certificate.py`](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91198/verify_certificate.py) and [`check_output.txt`](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91198/check_output.txt).
- [`log.md`](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91198/log.md): dated Revision 2 entry.
