# RMPR Research and Verification Log -- PC-91250

## Startup Receipt (RMPR 4.0.0-alpha.5)
- **Executing runtime:** `4.0.0-alpha.5`
- **Manifest SHA-256:** `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`
- **Project path:** `/workspace/yang-mills/rmpr4/pc91250_work`
- **Source policy:** `literature_enabled` (standing owner defaults)
- **Packs / Banks:** `rmpr.public-strategies` AVAILABLE (17 strategy cards); `owner.learned` UNAVAILABLE (`/workspace/rmpr/learned-bank/.rmpr_work/evidence` layout absent; untouched)
- **TheoremSearch:** enabled and permitted under standing policy (not probed at startup; direct analytical derivation proved decisive)

## Research Trajectory

1. **Initial Structural Analysis and Numerical Discovery:**
   - Reformulated $V(z) = z - \sum_j d_j / (z - b_j)$ via its arrow-matrix eigenvalue representation (zeros $c_k$, weights $\alpha_k = v_{k,0}^2 = 1/V'(c_k)$) and logarithmic potential $G'(z) = 1/V(z)$ with $\log R_i = \operatorname{Re} G(b_i)$.
   - Computed exact implicit-differentiation Jacobian $M_{ij} = \partial \log R_i / \partial \log d_j$ across $n = 3, 4, 5, 6, 8, 10, 12, 16, 32$. Observed $\rho(3M) < 3/4 < 1$ and $\lambda_{\max}(\operatorname{sym}(D^{1/2} M D^{-1/2})) < 1/4$ across all tested simplex points.
   - Discovered the 3-line proof of universal strict spectral bound $V'(c_k) > 2$ ($0 < \alpha_k < 1/2$) by adding Cauchy-Schwarz $c_k^2 \le V'(c_k) - 1$ and the $V^2$ identity $2 - c_k^2 < V'(c_k) - 1$.

2. **Breakthrough on All-$n$ Strict Ordering (Theorem 2):**
   - Wrote $\log R_{i+1} - \log R_i = \int_0^\infty \frac{1}{u}(V'(x_i(u))^{-1} - V'(x_i(-u))^{-1})\, du$ via the inverse $x_i(u)$ of $V$ on $(b_i, b_{i+1})$.
   - Tested pointwise sign of $V'(x_i(u)) - V'(x_i(-u))$ and discovered it is strictly positive for every $u > 0$.
   - Derived the exact identity $d_i(V'(x_+) - V'(x_-)) = (x_-^2 - x_+^2) + \sum_j d_j(d_i - d_j)((x_+ - b_j)^{-2} - (x_- - b_j)^{-2})$.
   - Partitioned $\{1, \dots, n\}$ into outer mirror pairs $\{j, n+1-j\}$ ($j \le i$) and inner indices ($i+1 \le j \le n-i$). Proved $h_b(x) = (x-b)^{-2} + (x+b)^{-2} = 2(x^2+b^2)/(b^2-x^2)^2$ is strictly increasing in $x^2 \in [0, b^2)$, making every outer-pair and inner-index term $\ge 0$ for any $d \in \mathcal{C}_n$. This yielded a complete, elementary proof of U-cone invariance and strict ordering $R_1 > \cdots > R_{\lceil n/2\rceil}$ for all $n \ge 3$ and all $p > 0$.

3. **Breakthrough on Pure-Algebra Universal A Priori Lower Bound (Theorem 1, Part 5):**
   - Proved the exact vertical-line integral $-\log R_i = \int_0^\infty (-\operatorname{Im}(1/V(b_i + iy)) - y/(1+y^2))\, dy$ and total fixed-point weight bound $S \le n((3 - 1/n)/2)^{3/2}$ via Jensen ($R_j^2 \le b_j^2 + 1$) and Holder.
   - Combined Cauchy-Schwarz on $\operatorname{Re} V(b_i + iy)$ with the real part of $V(b_i + iy)^2$ and Young's inequality ($\eta = (2Y^2 + \delta)/2$) to obtain the closed-form bound $c(Y, \delta) = 1 + (2 - 2\delta)/(2 + 4Y^2 + \frac{3}{2}\delta) > 3/2$ and exact closed-form partial-fraction integral bound.
   - Sharpened $S_{\mathrm{ub}}$ for $n = 3$ via $b_M^2 \le ((1 - d_M)^2 + 5\delta)/(1 - \delta)$, lifting the pure-algebra lower bound from $d_i > 1/16384$ to $d_i > 1/2048$.

4. **Symmetric $n = 3$ Global Uniqueness and Local Full-Simplex Contraction (Theorem 3):**
   - Derived exact closed-form biquadratic formulas for $n = 3$ on the symmetric slice $d = (t, 1-2t, t)$.
   - Prototyped a full 2D quadtree for non-symmetric $n = 3$ global uniqueness (which excluded all regions with 0 unresolved boxes, but took ~40s total in pure Python). To stay strictly under the 15-second verifier runtime target while keeping every claim 100% certified, froze Theorem 3 as: (a) complete global uniqueness on the symmetric slice $t \in (0, 1/2)$ (568 1D intervals + Theorem 1 a priori bound) and (b) certified full-simplex 2D Hilbert-metric contraction $\|3M\|_{\mathrm{osc}} \le 0.888274 < 1$ on $B^*$ ($16 \times 16 = 256$ cells).

5. **Final Verification and Hygiene Audit:**
   - Built standalone pure-Python 80-bit outward-rounded dyadic rational interval verifier `verify_certificate.py` (zero floats, zero third-party imports).
   - Verified `python3 -I -B verify_certificate.py` exits `0` in `~1.0s` with `1271/1271` exact checks and `8/8` negative controls passing, and `python3 -I -B -O verify_certificate.py` fails closed with exit `2`.
   - Verified zero floats, zero tabs, zero guillemets, and exact 6-file package cleanliness.
