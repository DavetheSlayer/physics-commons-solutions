# PC-91247 Results Summary

**Verdict:** **Disproved**: the answer to PC-91247 (proposal #11157) is No, for every anisotropy in some interval $(r_0, 1)$.

*Filing note (Revision 2, 2026-12-28):* first filed in issue #12113 under the wrong number PC-91040 (a different problem, #9296); corrected to PC-91247. The mathematics is unchanged. See REVISIONS.md.

## Main Results Proved

1. **Proposition 1 (Centrally symmetric convex hexagon family $H_{h,s}$):**
   For $h, s \in (0, 1)$, $w_{h,s}(z) = z^2 \frac{h + s(1+h)z^2 + z^4}{1 + s(1+h)z^2 + h z^4}$ has exact exterior derivative
   $$D_{h,s}(z) = (1 - z^2)^{\alpha}(1 + q z^2 + z^4)^{\gamma}, \qquad q = 1 - h + s(1+h),$$
   defining a non-degenerate centrally symmetric convex hexagon with $L = 0$.

2. **Lemma 1 (Universal high-anisotropy energy bounds):**
   For every compact convex section $K$ normalized with real $h = b_2 \in (-1, 1)$ and $\eta = H(1-r) = (1-|h|)^2 + d_{\ge 3}$,
   $$S - \frac{1}{2}H^2 \le 4 h^2 \operatorname{Re}(b_4) + 12\eta,$$
   with matching lower bound $S - \frac{1}{2}H^2 \ge 4 h^2 b_4 - 6\eta$ for centrally symmetric real sections.

3. **Theorem 1 (Exact $r \to 1^-$ asymptotics of $H_{h,s}$ and the rhombus):**
   By uniform power-series majorization and dominated convergence,
   $$\lim_{h \to 1^-} \frac{R(H_{h,s}) - 1/2}{\sqrt{1 - r(H_{h,s})}} = \Lambda(s) = \frac{\frac{s}{3}\sqrt{2}}{\sqrt{I(s)}},$$
   with exact rhombus constant $I(1) = 2\ln 2$, $\Lambda(1) = \frac{1}{3\sqrt{\ln 2}} \approx 0.40037414$, and exact rational hexagon certificate at $s = 1249/1250$:
   $$\Lambda\!\left(\frac{1249}{1250}\right)^2 \ge 0.1603514688\ldots > \frac{16035}{100000}.$$

4. **Theorem 2 (Universal high-anisotropy upper bound on all kites and isosceles triangles $\mathcal{F}$):**
   For every sequence $P_k \in \mathcal{F}$ with $r(P_k) \to 1^-$,
   $$\limsup_{k \to \infty} \left(\frac{R(P_k) - 1/2}{\sqrt{1 - r(P_k)}}\right)_+^2 < \frac{16034}{100000}.$$
   - Case 2 ($h_k \to -1^+$): closed by exact $t$-independence of the even limit modes ($\Lambda^2 \le \frac{2/9}{\Phi_{64}(0)} < 0.160328 < 0.16034$).
   - Case 1 ($h_k \to +1^-$): closed on $t_* > 1/\sqrt{2}$ by $\tilde{b}_4 < 0$, on $t_* \in [1/8, 1/\sqrt{2}]$ by a 2-term concave quadratic ($N=4$), and on $t_* \in [0, 1/8]$ by a single-interval degree-62 exact Bernstein certificate ($N=64$, all 63 coefficients $> 0.0001066$).

5. **Theorem 3 (Disproof of PC-91247):**
   There exists $r_0 \in (0, 1)$ such that for every $r \in (r_0, 1)$, $H_{h(r), 1249/1250}$ strictly beats every matching convex kite and isosceles triangle.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int` / `fractions.Fraction`, zero floats, zero external dependencies).
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` -- **7/7 main checks + 8/8 adversarial negative controls PASS**, exit code 0. Check 7 and NC7-NC8 are bookkeeping checks for the problem number (they reject the superseded label PC-91040). No timing is printed; a rerun is byte-identical to `check_output.txt`.
- Fail-closed check: `python3 -O verify_certificate.py` exits with code **2**.
- Scope: the verifier checks the exact rational identities and inequalities used in proof.md; the analytic steps (limits, majorization, dominated convergence) are argued in proof.md.

## Relation to #12276

Issue #12276 (package `pc-91247/`) answers the same question with essentially the same construction: centrally symmetric convex hexagons obtained by splitting the obtuse vertices of thin rhombi, with exterior derivative of the same form $(1 - z^2)^{a}(1 + q z^2 + z^4)^{(1-a)/2}$. This submission uses $s = 1249/1250$ ($q \to 2s$) with a Chebyshev-series and degree-62 Bernstein certificate. #12276 uses $c_0 = 999/1000$ ($q = 2c_0$) with a 16-leaf dyadic interval tiling. Both issues remain open as two clearly cross-referenced proofs of the same disproof; see proof.md, Section 10.
