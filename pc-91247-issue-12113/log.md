# Research Log -- PC-91247

## Stage 1: Problem Intake and Source Audit
- Read the full PC-91247 problem statement (#11157) and fetched the proposers' repository (Zhang and Cui, commit `ab65adb1`): `README.md`, `proof.md`, and `kite.py`.
- Confirmed exact normalizations: exterior map $f(\zeta) = \zeta F(1/\zeta)$, $D(z) = 1 - \sum_{n \ge 2}(n-1)b_n z^n$, convexity via $w = (P-1)/(P+1)$ with $|w| < 1$ and $-z D' = w(2D - z D')$, observables $r = 2|h|/H$ and $R = (S - \text{loss})/H^2$.
- Verified the proposers' reference values numerically: equilateral triangle $R \approx 0.2350846$, and kite witness $(h=-0.38795, t=0.54)$ at $r \approx 0.625025, R \approx 0.314117$.

## Stage 2: Exploratory Search and Initial Dead Ends
- Mapped the kite + isosceles triangle upper envelope across $r \in (0, 1)$: three phases emerged -- isosceles triangles ($r \lesssim 0.60$), strict kites ($0.60 \lesssim r \lesssim 0.68$), and rhombi ($r \gtrsim 0.68$, peaking at $R \approx 0.5310$ near $r \approx 0.978$ before decreasing to $1/2$ as $r \to 1^-$).
- Tested scalene triangles, rectangles ($w = z^2(h - z^2)/(1 - h z^2)$), parallelograms, general Schur-parameter polygons ($k = 4, 5, 6$), and chiral 4-gon perturbations. None of the coarse random/local searches beat the kite + isosceles envelope.
- Computed the Herglotz-measure KKT influence function $\Psi(\theta)$ for optimal isosceles triangles, kites, and rhombi across $r \in [0.1, 0.95]$; at moderate $r$ every check satisfied $\Psi(\theta) \le 0$ to machine precision, initially suggesting the conjecture might be true.
- Tested coarse tip/side truncations of slender rhombi (`eps = 0.05, 0.15, 0.30`): all gave negative differences, because `0.05` turned out to overshoot the optimal bevel angle.

## Stage 3: Pivot to Exact $r \to 1^-$ Asymptotic Analysis (Breakthrough)
- Analyzed the slender limit $\delta = 1 - |h| \to 0^+$ via $w(z) = z^2 \frac{h + g(z)}{1 + h g(z)} = z^2 - \delta z^2 Q(z) + O(\delta^2)$, where $Q(z) = (1 - g)/(1 + g)$ is a Caratheodory function.
- Derived the exact closed-form rhombus asymptotic constant: $I(1) = 2\ln 2$ and $\lim_{r \to 1^-} (R_{\text{rhomb}} - 1/2)/\sqrt{1-r} = 1/(3\sqrt{\ln 2}) \approx 0.40037414$.
- Noticed that smearing the measure $\nu$ of $Q$ around $\pm i$ by a small angle $a$ drops the numerator by $O(a^2)$ but drops $I(\cos 2a)$ by $O(a^2 \ln(1/a))$! Testing $a = 0.001 \dots 0.030$ immediately revealed $\Lambda(\cos(0.04)) \approx 0.400440 > 0.400374$, beating the rhombus!
- Inverted $Q$ to find the exact geometric realization: a centrally symmetric convex hexagon $H_{h, s}$ with $w_{h,s}(z) = z^2 \frac{h + s(1+h)z^2 + z^4}{1 + s(1+h)z^2 + h z^4}$ and exact product derivative $D_{h,s}(z) = (1 - z^2)^\alpha (1 + q z^2 + z^4)^\gamma$.
- Confirmed finite-$r$ convergence at $h_0 = 0.95$ ($r \approx 0.99821$) across $N = 200, 400, 800, 1600$: the gap $R_{\text{hex}} - R_{\text{rhomb}}$ converged monotonically upward to $+1.135 \times 10^{-6}$.

## Stage 4: Rigorous Proof Construction and Exact Rational Verification
- Proved Lemma 1 (universal explicit upper and lower bounds on $S - H^2/2$ for all convex bodies, with explicit rational constants 12 and 6 via telescoping $\sum_{k \ge 2} k^{-3} < 1/4$).
- Proved Theorem 1 using a 2-line power-series majorization $0 \le [u^k](F_\gamma - 1) \le [u^k]((1-u)^{-4\gamma} - 1)$ to justify Dominated Convergence rigorously, plus exact closed-form Chebyshev formula for $I(s)$ and telescoping tail bound $1/((1+s)^2(M-1)^2)$.
- Proved Theorem 2 for the entire comparison family $\mathcal{F}$ as $r \to 1^-$: Case 2 ($h \to -1^+$) closed in 5 lines because the even limit modes are identically independent of $t$; Case 1 ($h \to +1^-$) closed via $t_* > 1/\sqrt{2}$ ($\tilde{b}_4 < 0$), a 2-term concave quadratic on $[1/8, 1/\sqrt{2}]$, and a single-interval degree-62 exact Bernstein certificate on $[0, 1/8]$ (initial naive monomial interval arithmetic suffered Chebyshev cancellation, resolved cleanly by switching to the exact Mobius/Bernstein transform).
- Built standalone pure-Python verifier `verify_certificate.py` (`int`/`Fraction`, zero floats, fail-closed `-O` exit code 2, 6 main checks + 6 adversarial negative controls). All checks passed.

## 2026-12-28: Revision 2 (renumbering from PC-91040 to PC-91247)
- Review on #12113 (Schuture, Dec 28, 2026, 11:49 PM CST): the submission was filed under PC-91040, but the question it answers is proposal #11157, accepted as PC-91247. PC-91040 is a different problem (#9296, three-dimensional added mass and Stokes pressure drag).
- Corrected the problem number in proof.md, RESULTS.md, this log (title and Stage 1 entry), the verifier's messages and its saved output, and the issue title and fields. The corrected package is in the new folder `pc-91247-issue-12113/`, because `pc-91247/` already holds the package of #12276. The original files in `pc-91040/` are kept unchanged as history, with a short pointer note `pc-91040/MOVED.md`.
- Verifier: removed the `time` import and the run-time line so that the output is byte-identical on rerun (the earlier entry's timing was removed for the same reason). Added Check 7 and negative controls NC7-NC8, which record the problem number and reject the superseded label PC-91040. Result: 7/7 main checks and 8/8 negative controls pass, exit 0; `python3 -O` exits 2. The mathematical checks 1-6 and NC1-NC6 are unchanged.
- Softened wording: removed "unconditional" and "completely resolves", and stated that $r_0$ is not explicit.
- Added a cross-reference to #12276, which presents essentially the same construction under PC-91247 (proof.md, Section 10). Both issues stay open as cross-referenced proofs. The proof is unchanged.
