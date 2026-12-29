# PC-91249 Research Log

## 1. Initialization and Problem Analysis
- Initialized RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`) in scratch workspace `/workspace/yang-mills/rmpr4/pc91249-scratch/rmpr_project`.
- Read the full problem statement (`/workspace/yang-mills/rmpr4/pc-91249_problem.md`) and inspected the proposers' pinned repository `DelicateNorman/soft-dip-coating` (`README.md`, `proof.md`, commit `8baf5bdfec534fe37ece16742bb963569dcfb334`).
- Identified the exact open frontiers left by the proposers: (i) no global lower bound $G(\mu) > \frac{4}{27}\sqrt{\mu}$ was proved; (ii) at the soft end $\mu \to \infty$, the proposers' $B_\infty = F + b_*/\mu + o(1/\mu)$ asymptotic only controlled fixed-ratio secants and did not establish $g''(t) > 0$ on any half-line $[\mu_\infty, \infty)$; (iii) at the rigid end, $g''(t) > 0$ was only known on $(0, m_0)$ for an unspecified $m_0 > 0$, with `python-flint` checks limited to $G'(0)$ and 3 discrete triples.

## 2. Numerical Exploration
- Ran adaptive DOP853 (small $\mu$) and Radau with analytic Jacobian in $(w, v)$ coordinates (large $\mu$) across $t = \log \mu \in [-6, 12]$.
- Observed $g''(t) > 0$ smoothly everywhere, peaking near $\mu \approx 20$ ($g'' \approx 0.116$) and decaying as $(b_*/F)e^{-t}$ for large $t$. Also checked $\partial_\mu q(u;\mu)$ and $\partial_t^2 \log q(u; e^t)$ at fixed $u$: both stay strictly positive across all tested $u$, though $\partial_\mu q(u;\mu)$ is non-monotone in $u$ (peaking near $u \approx 1$ and dropping ~30-40% to $u = \infty$), explaining why naive first-zero comparison on $\dot{q}$ alone fails.
- Tested complex-sector integration along rays $\varepsilon = r e^{i\theta}$ ($\theta = 0^\circ, 5^\circ$); confirmed smooth complex continuation and observed $(B_\infty - F - b_*\varepsilon^2)/(\varepsilon^3 \log(1/r)) \to 4/3$, matching the formal cubic-fold perturbation coefficient $c_3 F / a^2 = 4/3$ (giving $+\frac{2}{3}\frac{\log\mu}{\mu^{3/2}}$).

## 3. Analytic Proof Development and Adversarial Fixes
- **Theorem 1 (Global Soft-Floor):** Derived the exact factorization $F - f(u) = (2u-1)^2(u+4)/(27(1+u)^3)$. Split by $\eta = \mu^{-3/2} \le F$ vs. $\eta > F$: for $\eta \le F$, $F - B(1/2) < \eta$ while $B_\infty - B(1/2) > \eta I_A$ with $I_A = \int_{1/2}^\infty \frac{27u}{4(1+u)^4 - 27u}\,du > 1.0830 > 1$ (strictly decreasing integrand); for $\eta > F$, $B_\infty > I_B = \int_0^\infty \frac{f(u)}{\sqrt{1+2u}}\,du = 1 - \frac{\pi}{4} > \frac{3}{14} > \frac{4}{27}$.
- **Theorem 2 (Complex-Sector Holomorphy + Cauchy Derivatives):** Designed a 4-stage analytic continuation on $S(\alpha, r_0)$ for $\alpha \in (0, \pi/12)$. Adversarial audit caught two subtleties and fixed both cleanly:
  1. Coupling $(e_w, e_v)$ near $u = 0$ would risk growth if estimated via Grönwall; using the exact first integral $P^2 - B^2 = 2\eta\int_0^u B$ immediately bounds $|e_v| = O(|\eta|)$, cancelling $1/|\eta|$ in the $e_w$ Lyapunov inequality.
  2. On $[-A, y_M]$, naive Grönwall over $[-A, 0]$ would blow up with $A$; exploiting $Z(y) \le -c_0 < 0$ on $(-\infty, 0]$ gives contraction on $[-A, 0]$, so Grönwall only acts on $[0, y_M]$ (independent of $A$).
  3. On the outgoing bath $t \ge 1$, the first integral bounds $|\arg P(t)| < 2\alpha$ and $\cos(2\alpha) F > \frac{866}{1000}\cdot\frac{4}{27} > \frac{12}{125} = f(3/2)$, keeping $\Re(P - f(u)) \ge 1/50 > 0$ globally.

## 4. Pure-Python Exact Rational Verifier Development (Dead Ends & Pivots)
- **Dead end 1 (`fractions.Fraction` interval arithmetic):** Initial prototype took 1.87 s for a single point $\mu = 0$ and 14.3 s for $[0, 1/100]$ due to per-operation `gcd` overhead. **Pivot:** Switched to exact fixed-scale integer intervals (`BITS = 60`, outward rounding via exact integer shifts and floor division, zero floats) — 25x speedup (~70 ms per point).
- **Dead end 2 (Naive interval stepping on parameter boxes):** Naive interval propagation of $(p, q, \dot{p}, \dot{q}, \ddot{p}, \ddot{q})$ blew up `Phi` on $[0, 1/100]$. **Pivot:** Added 4-line centered-form parameter tightening at every step using Taylor's theorem in $\mu$ around midpoint $\mu_c$ — eliminated wrapping in $(p, q, \dot{p}, \dot{q})$ and certified $[0, 1/16]$ continuously across 6 boxes.
- **Dead end 3 (Crude `F_all` start-series majorant):** Bounding $|f_n|$ globally from $n = 2$ forced tiny $u_0$, amplifying singular-point wrapping near $u = 0$. **Pivot:** Used computed base coefficients $d_2, \dots, d_N$ directly and applied the Cauchy-Nagumo tail bound $F_{\rm tail}$ only for $n \ge N+1$ with $N = 24$, allowing $u_0 = 1/48$ (and $1/64$ at $\mu = 1/4$) with start-series tail $< 10^{-8}$.

## 5. Final Verification Runs
- `python3 -I -B verify_certificate.py`: **183 positive checks + 8/8 adversarial negative controls rejected** in **2.812 s** (exit code `0`, zero floats).
- `python3 -I -B -O verify_certificate.py`: fail-closed exit code **2**.

## Revision 2 (2026-12-28)
- Addressed the review by @Schuture on issue #12144. The previous Corollary 2.2 incorrectly inferred the geometric midpoint inequality for every $r > 1$ from convexity on $[\log\mu_\infty,\infty)$ alone; for large $r$, $\mu/r < \mu_\infty$.
- Restricted that inference to $\mu/r \ge \mu_\infty$ and added a separate argument, following the reviewer's suggestion, for a larger threshold $\mu_*$ that covers every $r > 1$. See `REVISIONS.md`.
- Removed the timing output and replaced `math.isqrt` with an integer implementation. `GOMAXPROCS=1 python3 verify_certificate.py`: 221 positive checks + 10/10 negative controls rejected (exit code 0); `python3 -O verify_certificate.py` exits with code 2. The entries above are kept as the history of the original submission.
