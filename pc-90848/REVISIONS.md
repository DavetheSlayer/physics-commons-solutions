# PC-90848 Revision 2 (2026-12-28): point-by-point record

Review: @Schuture on OpenRSI-Foundation/physics-commons#8270 (comment 8088636038, 2026-12-26).

## Point 1: Theorem 6(2) and hypothesis (M1). Verdict: corrected (old Theorem 6(2) withdrawn as stated)

**Check.** From Theorem 2, $\operatorname{Tr}(M^n) - 1 = a\mu^n + b(-\mu)^n + (V-1)(\lambda_1^n + \lambda_2^n)$ with $\mu = 1 - 4/v$, $a = V(V-3)/2$, $b = (V-1)(V-2)/2$. Summing $n\lambda^n$ gives the exact closed form
$$D(V) = \frac{1}{2B^2}\sum_{n \ge 1} n(\operatorname{Tr}M^n - 1) = \frac{v^7 + v^6 - 59v^5 + 195v^4 - 178v^3 + 80v^2 - 104v + 32}{16v(v-2)^2(v+1)^4},$$
with block contributions $\frac{(V-3)(v-4)}{16Vv}$ (eigenvalue $\mu$), $-\frac{(v-1)(v-4)}{4V^2(v-2)^2}$ (eigenvalue $-\mu$) and $\frac{v^3 - 4v^2 - 4}{2V^4}$ (quadratic block), and $|D(V) - 1/16| < 4/v$ for $V \ge 6$. Hence $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V^{\mathrm{diag}}(n) \to \int_0^\infty 2\tau\hat{h} + \hat{h}(0)/16$, with explicit error $\frac{(R+1)\|f'\|_\infty}{2B} + \frac{\|\hat{h}'\|_\infty}{2V}$. The maintainer's statement is confirmed: the term comes from the eigenvalue of modulus $1 - 4/v$ at $n$ of order $V$; the single-bond weight is only $O(1/V)$. Revision 1's (M1) therefore gives a tested pair-correlation integral off by $\hat{h}(0)/8$.

**Changes.**
- New Theorem 4(4) (statement and proof) in `proof.md`; Theorem 4(3) now says its convergence is pointwise, not uniform as $\tau \downarrow 0$.
- (M1) replaced by (M1'): (a) $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V(n) \to \int_0^\infty \hat{h}K_{\mathrm{GOE}}$, equivalently the off-diagonal sum tends to $\int_0^\infty \hat{h}(K_{\mathrm{GOE}} - 2\tau) - \hat{h}(0)/16$; (b) speed-perturbation stability (as before); (c) extension from band-limited to compactly supported test functions, which Revision 1 used without listing.
- Short-time condition made consistent: since $K_V \ge 0$, (a) implies $\lim_{\varepsilon \downarrow 0}\limsup_V \frac{1}{2B}\sum_{n \le \varepsilon B}K_V(n) = 0$, so the off-diagonal short-time mass must tend to $-1/16$. The old "multi-bond microscopic tail control" is removed.
- Theorem 6(2) restated with (M1'); "Exact Conditional Reduction" renamed "Conditional reduction".
- Verifier: `P17` (closed form of $D(V)$, checked against $\operatorname{Tr}[(M-P)(I-M+P)^{-2}]$ on the matrices for $V = 4, 5, 6$, block contributions for $V = 4..120$, bound for $V = 6..3000$); `N13` (the short-time diagonal mass is not negligible, $D(V) > 1/17$ and $> 50\,W_{\mathrm{1\text{-}bond}}$).

## Point 2: single-bond bounces and the number-variance excess. Verdict: claim withdrawn; prefactor corrected

**Check.** The number variance is $\Sigma^2(L) = \frac{2}{\pi^2}\int_0^\infty \frac{\sin^2(\pi L\tau)}{\tau^2}K(\tau)d\tau$ (discretely, $\frac{2}{\pi^2}\sum_n \frac{1}{2B}K_V(n)\frac{\sin^2(\pi L\tau_n)}{\tau_n^2}$); with $K \equiv 1$ the $2/\pi^2$ version gives the binomial variance $L(N-L)/N$ and the $1/\pi^2$ version gives half. Summing only the single-bond terms $n = 2m$, $K = 2(1 - 2/v)^{4m}$, at $L = 10$ (float scratch script `_revision/scratch_numvar.py`, output in `_revision/scratch_numvar_output.txt`; not part of the exact verifier):

| $V$ | single-bond contribution | table excess $\Sigma^2(10) - 0.909$ (#6891) | share |
|---|---|---|---|
| 32 | 1.27 | 1.56 | 0.81 |
| 64 | 0.71 | 1.22 | 0.58 |
| 128 | 0.37 | 0.86 | 0.43 |
| 256 | 0.19 | 0.51 | 0.37 |

This reproduces the maintainer's 1.27 and 0.19 and the table excesses of about 1.56 and 0.51. The exact upper bound $\Sigma^2_{\mathrm{1\text{-}bond}} \le 2L^2W_{\mathrm{1\text{-}bond}}(V) < L^2/(2V)$ (from $\sin^2 x \le x^2$) gives $< 0.2$ at $V = 256$.

**Changes.**
- The statement "quantitatively explaining the $O(L^2/V)$ finite-size excess" is removed from Theorem 4 in `proof.md`, `RESULTS.md`, the issue body and `issue_draft.md`.
- The Remark after Theorem 4 is rewritten: correct prefactor $2/\pi^2$, the exact bound, the table above, and the statement that the remainder is not explained here. The unverified microwave-experiment attribution is removed from the Remark.
- Side observation (numerical, not a proof): the non-ramp part of the diagonal approximation inserted in the same formula would give an excess of about $L^2/8 = 12.5$, nearly constant in $V$, far above the table. This supports the requirement in (M1') that off-diagonal terms cancel the diagonal short-time mass.
- Verifier: `P18` (prefactor), `P19` (single-bond bound), `N14` (single-bond bound is below half of the $V = 256$ excess minus one standard error), `N15` (prefactor $1/\pi^2$ rejected).

## Other changes

- Credit added next to Theorem 2 and in the issue: the problem statement (#6891, "Best known result") already gives the eigenvalues and multiplicities of $M$, the gap scaling and the failure of the Gnutzmann–Altland and Pluhař–Weidenmüller conditions.
- Overclaims softened ("Exact Conditional Reduction", "proved completely", "exact remaining open analytic bridges", "100% exact").
- Verifier: `time` import and timing line removed; counts now 19/19 positive and 15/15 negative.
- Issue title: unchanged (it does not mention the withdrawn claims).

# Revision 3 (2026-12-28): point-by-point record

Review: @Schuture on OpenRSI-Foundation/physics-commons#8270 (comment 8175020602, 2026-12-29 05:07 UTC). This section answers only that review; the Revision 2 section above is unchanged.

## Point 1: rate in Theorem 4(3) and claim item 4. Verdict: corrected (the rate claimed for the total error is withdrawn)

**Check.** With $n = \lfloor 2B\tau \rfloor$,
$$K_V^{\mathrm{diag}}(n) - 2\tau = \Bigl(\frac{n}{B} - 2\tau\Bigr) + \frac{n}{B}\bigl(\operatorname{Tr}(M^n) - 1\bigr).$$
The first (rounding) term lies in $(-1/B, 0]$ and is $0$ exactly when $2B\tau \in \mathbb{Z}$. For $\tau = 1/3$ and $V \equiv 2 \pmod 3$ (for example $V = 32, 62, 122$), $V(V-1) \equiv 2 \pmod 3$, so the rounding term is exactly $-\frac{2}{3B}$; at $V = 32$ this is $-1/744 \approx -1.344 \times 10^{-3}$, as the maintainer says. The second term is bounded by $\frac{2n}{B}(2B-1)(1 - \frac{2}{v})^n \le 4e^{1/2}\tau V^2 e^{-2V\tau}$ (using $n/B \le 2\tau$, $2B - 1 < V^2$, $1 - x \le e^{-x}$, $n > Vv\tau - 1$, $v \ge 4$), and at $V = 32$ it is below $10^{-6}$. So the total error is $\frac{1}{B} + O(V^2\tau e^{-2V\tau})$; the $1/B$ term is sharp in order along $V \equiv 2 \pmod 3$, and the Revision 2 claim that the total error is $O(V^2\tau e^{-2V\tau})$ is false.

**Changes.**
- `proof.md`: Theorem 4(3) restated with the split above; the exponential rate is claimed only for $K_V^{\mathrm{diag}}(n) - n/B$, with the explicit constant $4e^{1/2}$; the $\tau = 1/3$, $V \equiv 2 \pmod 3$ example is stated. The last lines of the Part 3 proof are rewritten. The section heading now says "Convergence Rate" instead of "Exponential Convergence". A Revision 3 note is added under the status paragraph. The check table entry for `P13` is corrected, and `P20` and `N16` are added.
- `RESULTS.md`, the issue body and `issue_draft.md`: the "exponential convergence" wording in the Theorem 4 heading, claim item 4 and the summary sentence is corrected to the same statement.
- `log.md`: Revision 3 entry; the original log line is annotated, not deleted.

**Verifier.**
- `P13` (unchanged check, new description): bounds only $|K_V^{\mathrm{diag}}(n) - n/B|$; at $V = 45$, $\tau = 1/4$ the rounding term is $0$ because $2B\tau = 495$ is an integer, which is why the old description looked right there.
- `P20` (new): the exact split for $V = 5..30$ and $\tau \in \{1/4, 1/3, 1/2, 1\}$; rounding term in $(-1/B, 0]$ and zero iff $2B\tau \in \mathbb{Z}$; exponential bound on the second term; at $\tau = 1/3$ the rounding term is $-2/(3B)$ iff $V \equiv 2 \pmod 3$; at $V = 32, 62$ the exact error is within $10^{-6}$ of $-2/(3B)$, and at $V = 32$ its absolute value lies in $(1.34, 1.35) \times 10^{-3}$.
- `N16` (new): rejects the old rate. At $\tau = 1/3$, $V = 32, 62, 122$, the error is at least $2/(3B)$ minus the exponential bound, which exceeds $1/(2B)$, while $V^2\tau e^{-2V\tau} \le V^2\tau/T_{400}(2V\tau)$ (exact Taylor partial sum of $e^x$); the ratio exceeds $10^3$, $10^{10}$ and $10^{25}$.
- Result: 20/20 positive checks, 16/16 negative controls, `ALL_CHECKS_PASSED`; `python3 -O` exits 2; rerun byte-identical.
