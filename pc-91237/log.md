# RMPR 4.0.0-alpha.5 Research and Verification Log -- PC-91237

## Session Metadata
- Problem: Physics Commons PC-91237 (Issue #11024: *Can scintillation-minimizing telescope pupils have arbitrarily many unused annuli?*)
- Runtime: `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- Working directory: `/workspace/yang-mills/rmpr4/pc91237_work/`
- Deliverable directory: `/workspace/yang-mills/rmpr4/pc91237/`

## Trajectory

1. **Initialization and Problem Intake:**
   - Read full statement and comments of Issue #11024 (`pc-91237_problem.md`) and inspected the proposer's pinned repository overview (`README.md` and section structure of `proof.md`).
   - Initialized and activated RMPR 4.0.0-alpha.5 project in `/workspace/yang-mills/rmpr4/pc91237_work/`.

2. **Exact Kernel Derivation and Asymptotics:**
   - Derived the closed-form Kummer representation $K(d) = A_0 \operatorname{Re}[e^{-5\pi i/12} {}_1F_1(-5/6; 1; -i d^2/8)] - C_2 d^{5/3}$ and its 2D radial Laplacian $\Delta K(d)$ in terms of ${}_1F_1(1/6; 1; -i d^2/8)$ and $-\frac{25}{9} C_2 d^{-1/3}$.
   - Cross-checked both formulas against numerical quadrature and finite differences in `mpmath`.
   - Derived the exact global Lipschitz bound $|K'(d)| \le L_K = 3\pi\sqrt{3}\,2^{-7/3}\Gamma(2/3) \approx 4.38616 < 439/100$.

3. **Numerical Exploration of Multi-Gap Structure and Spectral Zero-Mode Mechanism:**
   - Built a primal-dual interior-point radial QP solver for $\min \frac{1}{2} y^T G y - \mathbf{1}^T y$ subject to $y \ge 0$ (achieving discrete KKT deficits $\sim 10^{-16}$).
   - Observed the gap count growing with $L$: 2 gaps at $L = 7.5$, 3 gaps at $L = 12.5$ and $L = 13.0$, 5 gaps at $L = 15.0$, 6 gaps at $L = 20.0$, and further growth up to $L = 45$.
   - Identified the physical/mathematical mechanism behind interior oscillations: the spectral weight $w(\xi) = |\xi|^{-11/3}\sin^2(|\xi|^2)$ vanishes quadratically on the circles $|\xi| = \sqrt{m\pi}$, so truncated radial Bessel zero-modes $\phi_{m, L}(x) = J_0(\sqrt{m\pi}|x|)\mathbf{1}_{|x|\le L}$ have $E(\phi_{m,L}) = O_m(1)$ uniformly in $L$ despite $L^2$ norm squared $\Theta_m(L)$.

4. **Rigorous Unconditional Bounds and Analytic Tail Proof:**
   - Derived an elementary, zero-float-certifiable permanent negativity proof for $K(d) < 0$ on $[23, \infty)$ via the Tricomi $U$-function connection formula (DLMF 13.2.42), three-term recurrence (DLMF 13.3.7), and rotated-Laplace integral representation ($t = \pm i u$) with the elementary bound $|(1 \pm i u)^{-\alpha-N}| \le 1$.
   - Verified exact algebraic cancellation of $m=0$ with $-C_2 d^{5/3}$, vanishing of $m=1, 3$, exact $m=2$ coefficient $-25/2592$ yielding $C_0 = \frac{50}{81} C_2$, and strict negativity of the monotone-in-$d$ upper bound on $d^{7/3} K(d)$ at $d = 23$, proving $W_{\max} = 46$.
   - Proved the explicit small-pupil rim-only regime $0 < L \le 21/20 = 1.05$ via strict superharmonicity $\Delta K(d) < 0$ on $(0, 21/10]$ and the minimum principle.

5. **Zero-Float Verification and Hygiene Audit:**
   - Implemented `verify_certificate.py` in pure Python stdlib using 96-bit outward-rounded dyadic rational interval arithmetic and exact `fractions.Fraction` arithmetic.
   - Caught and fixed an interval-wrapping amplification in the ${}_1F_1$ series evaluator by switching to recursive term updates `term = term * x * fac`.
   - Verified `python3 -I -B verify_certificate.py` exits `0` in `< 0.2s` with `141/141` exact checks and `6/6` adversarial negative controls passing, and `python3 -I -B -O verify_certificate.py` exits `2`.

## 2026-12-29 Revision 2

- Reviewed the three points in the maintainer review of issue #12302. Earlier log entries are retained as history; where they conflict with this entry, this entry supersedes them.
- Point 1: recomputed the integral in Theorem 1(2): $L_K = 3\pi\sqrt{3}\,2^{-5/3}\Gamma(2/3) \in [6.96260226, 6.96260227] < 697/100$. The previous factor $2^{-7/3}$ was incorrect. Reproduced the failure of the former cells $[5.10, 5.15]$ and $[5.15, 5.20]$ and rebuilt the Theorem 4(2) cover with 142 cells.
- Point 2: certified $K'<0$ on $(0, 2.93]$ using the derivative series, and $\Delta K<0$ on $[2.10, 2.12]$ by direct intervals, proving both first-zero claims.
- Point 3: opened the proposers' pinned proof, sections 3--8, and issue #11758 with its comments. Corrected priority wording, added credits, and cited #11758 on the finiteness of $\sup_{L>0} N(L)$.
- Ran the updated verifier: 209/209 exact checks and 14/14 negative controls passed. Details are in `REVISIONS.md`.
