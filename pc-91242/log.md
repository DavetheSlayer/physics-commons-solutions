# Research Log — PC-91242 (Asymmetric Ballistic Annihilation Fixed-Point Uniqueness)

## 1. Initial Literature & Proposer Analysis
- Read full PC-91242 problem statement (#11094), Junge-Lyu (2022) [arXiv:1811.08378], and Zhang-Cui's supporting analysis (`proof.md` at commit `63cf6860`).
- Noted that Zhang-Cui already established continuity of $F$, existence of a root in $[1/4, 1/2)$, the exact sign equivalence with $2p(1+\min(r,l)) - 1$, and the classification $p = F(p) \iff \max(X(1), Y(1)) = 1/2$ for $p \ge 1/4$.
- Identified the core obstruction: in asymmetric ballistic annihilation, $l(p)$ is not monotone in $p$ (verified numerically at $\lambda = 0.8, v = 0.01, s = 1$, where $l(p)$ increases in the fluctuation phase before decreasing in fixation), and no monotone coupling in $p$ is known.

## 2. Exploratory Sweeps & Counterexample Search
- Ran Gamma($s$) sweeps across $(\lambda, v, s)$: observed $\max(dF/dp) \le 0.053 \ll 1$ everywhere, and observed that $\alpha(p)$ can decrease in fluctuation and turn around in fixation.
- Ran event-driven Monte Carlo simulations for exotic non-Gamma gap laws (bimodal $q \in \{0.5, 0.9\}$ with $M = 10^6$, heavy-tailed Pareto$(0.2)$, log-uniform $2^{U[0, 30]}$ at $\lambda = 1/2, v = 512$): $F(p)$ remained nearly flat ($|\Delta F| < 0.007$ across $p \in [0.24, 0.36]$), strongly supporting uniqueness rather than a counterexample.

## 3. Mathematical Breakthroughs
- **Universal Lipschitz bound:** Proved $|F'(\alpha)| \le 3/8$ for all $\lambda \in (0, 1)$ (and $\le 1/4$ at $\lambda = 1/2$).
- **Exact Secant Identity:** At any two $r = 1$ roots $p_1 < p_2$, substituting $p l = 1/2 - p$ into $X(1) = 1/2$ gave $p_1 H(1; p_1) - p_2 H(1; p_2) = (\lambda + 1)(p_2 - p_1)$.
- **Zero-regularity-debt integral bound:** Differentiating word-by-word on $n = i + j$ sites gave $\frac{d}{dp}[p h_{i,j}(p)] \ge h_{i,j}(p) - \frac{p}{1-p}(i+j) h_{i,j}(p)$, yielding $p_1 H(1; p_1) - p_2 H(1; p_2) \le \int_{p_1}^{p_2} (\frac{p}{1-p} H'(1; p) - H_{M_0}(p)) \, dp$ purely from FTC on finite polynomials and monotone limits.
- **Self-consistent $f'(1)$-$H'(1)$ bootstrap:** Differentiating $f(z) = z[f(z)^2 + Y(z)(1-f(z)^2)]$ gave $f'(1) = \frac{l(1+l)}{1-l} + (1+l)^2 p H'(1)$.
- **Poisson-Markov bound:** For all integer $s \ge 1$, $i \cdot w_{i,j}(v, s) = i \Pr(N(Y_j/v) \ge s i) \le j/v$, giving $(i+j) w_{i,j}(v, s) \le (1 + 1/v) j$ with zero asymptotics.

## 4. Audit Sentinels Caught & Fixed
1. **A priori finiteness sentinel in the $f'(1)$-$H'(1)$ bootstrap:** Solving $f'(1) \le \frac{l(1+l)}{1-l} + C (1+l)^2 p f'(1)$ directly at $z = 1$ would be circular if $f'(1) = \infty$. Fixed by proving the strict inequality $f'(z) < \frac{l(1+l)}{z(1-l)} + (1+l)^2 p H'(z)$ at $z \in (0, 1)$ (where $f'(z), H'(z) < \infty$ automatically), solving the finite linear inequality for $H'(z)$, and taking $z \uparrow 1^-$ by Monotone Convergence.
2. **Endpoint identity at $p = \lambda/(1+\lambda)$:** Initial attempt to rule out $l = 1$ via $L + p(1 - l_0) < 1/2$ hit exact equality $1/2$ identically at $p = \lambda/(1+\lambda)$ for all $\lambda$. Fixed by ruling out $l \ge r$ using $2 p H(1) \ge (R - L) + p r l$ and $H(1) \le r(l - S_M)$, then using $p(1+l)^2 < 1 \implies l < p^{-1/2} - 1$ as the initial cap for the convex contraction $\phi(h)$.
3. **Interval wrapping fixes:** Replaced `iv_sub(R_iv, L_iv)` with `(2*lam - 1)*(1 - p)` to eliminate wrapping at $\lambda = 1/2$; tightened $p$-cell widths in Theorem 4A and 4C (and split $v \in [50, \infty)$ into 5 subbands in 4B) so interval wrapping in $D_m = R f_{m-1} - p \sum f H$ stays small.
4. **Contiguity sentinel for Stage 1 / Stage 2 cells in Theorem 4:** Added explicit machine assertions enforcing monotonic phase order `FLUCT -> UNIQ -> FIXAT` across every $p$-partition in Check Group 4.

## 5. Final Verification
- Built standalone zero-float 80-bit integer dyadic interval verifier `verify_certificate.py`.
- Verified `python3 -I -B verify_certificate.py` exits `0` (~5.3 s) with all 4,511 positive checks/cells and 8/8 negative controls passing, and `python3 -I -B -O verify_certificate.py` exits `2`.
- Removed all temporary exploratory scripts, leaving only the clean 6-file deliverable.

## 6. 2026-12-28 — Revision 2
- Addressed both points of the maintainer review on #11994; see `REVISIONS.md`. Earlier entries above are retained as history.
- Withdrew the claim that $g_3 = (p+L)R^2$ independently of the gap law and $v$. Added the term $pRLq$ and used $g_3 \le (p+L)R^2+pRL$ in Theorem 3. Corrected Theorem 3 ratio bounds: 0.965331, 0.957367, and 0.751443.
- Withdrew the Theorem 4 inequality $H(1) \le r(l-S_{\neg H})$ after confirming the counterexample at $(4/5, 1/2, 427/1000)$. The exclusion now uses $S_{\mathrm{excl}}$; the contraction uses the valid bound $H(1) \le l-S_{\neg H}$.
- Removed `math` and `time` from the verifier and made the printed upper endpoints of root brackets round upward.
- All 4,511 original checks and cells, 7 added Revision 2 checks, and 11/11 negative controls passed. The stated uniqueness regions are unchanged.
