# Results Summary -- PC-91250 (Issue #11204)

**Status:** Certified **Partial progress** on PC-91250 (*Does tip flux select a unique self-similar fan of Laplacian fingers with the longest at the edges?*).

## Proved Unconditional Theorems

1. **Theorem 1 (Universal Spectral, Moment, Integral, and A Priori Compactness Bounds for All $n \ge 2$ and All $d \in \Delta_n^\circ$):**
   - Exact algebraic and moment identities: $V(z)^2 = z^2 - 2 + \sum_j d_j^2 / (z - b_j)^2$, $\sum d_i b_i = 0$, $\sum d_i b_i^2 = \frac{1}{2}(1 - \sum d_i^2)$, $\sum \alpha_k = 1$, $\sum \alpha_k c_k = 0$, $\sum \alpha_k c_k^2 = 1$.
   - Universal strict bounds: $|b_i| < \max(|c_0|, |c_n|) < \sqrt{2}$, $V'(c_k) > 2$ (hence $0 < \alpha_k < \frac{1}{2}$ strictly for all $k$), separation $|b_i - c_k| \ge \max(d_i/\sqrt{2}, \sqrt{\alpha_k d_i})$, and Jensen bound $R_i^2 \le b_i^2 + 1$.
   - Exact vertical-line integral identity $-\log R_i = \int_0^\infty (-\operatorname{Im}(1/V(b_i + i y)) - y/(1+y^2))\, dy$ and total tip-flux bound $S = \sum_j R_j^3 \le n((3 - 1/n)/2)^{3/2}$ ($S \le 8/\sqrt{3}$ for $n = 3$).
   - Pure-algebra universal a priori lower bound on $d_i$ for every fixed point and every $n \ge 2$ (and every exponent $p \in (0, 4)$), yielding $d_i > \frac{1}{16384}$ universally and $d_i > \frac{1}{2048}$ via the sharpened $n = 3$ maximum-weight pole bound.

2. **Theorem 2 (Exact U-Cone Invariance and Strict Edge-to-Center Ordering for ALL $n \ge 3$ and ALL $p \in (0, 4)$):**
   - For **every** $n \ge 3$ and **every** symmetric U-shaped weight vector $d \in \mathcal{C}_n$ ($d_j = d_{n+1-j}$, $d_1 \ge d_2 \ge \cdots \ge d_{\lceil n/2\rceil}$), the inverse $x_i(u) \in (b_i, b_{i+1})$ of $V(x) = u$ satisfies the pointwise dominance inequality
     $$
     d_i\big(V'(x_i(u)) - V'(x_i(-u))\big) \ge x_i(-u)^2 - x_i(u)^2 > 0 \qquad \forall u > 0, \; 1 \le i < \lceil n/2\rceil,
     $$
     which integrates via $\log R_{i+1} - \log R_i = \int_0^\infty \frac{1}{u}(V'(x_i(u))^{-1} - V'(x_i(-u))^{-1})\, du < 0$ to prove **strict ordering $R_1 > R_2 > \cdots > R_{\lceil n/2\rceil}$ for all $n \ge 3$**.
   - **Corollary 2A:** Strict ordering at uniform weights $d_j = 1/n$ for all $n \ge 3$ (5-line exact identity $V'(x_+) - V'(x_-) = n(x_-^2 - x_+^2) > 0$).
   - **Corollary 2B:** Existence of a symmetric strictly U-ordered solution for every $n \ge 3$ and every $p \in (0, 4)$.

3. **Theorem 3 (Exact Closed-Form Biquadratic Reduction, Certified Global Uniqueness on the Symmetric Slice for $n = 3$, and Local Full-Simplex Contraction):**
   - Exact closed-form biquadratic formulas for $b, c_\pm, \alpha_\pm, R_1, R_2$ on the symmetric slice $d = (t, 1-2t, t)$.
   - Certified **global uniqueness** of the symmetric $n = 3$ solution on the entire open interval $t \in (0, 1/2)$:
     - $t^* = d_1^* = d_3^* \in [0.341734697400, 0.341734697401]$,
     - $d_2^* \in [0.316530605198, 0.316530605199]$,
     - $b^* \in [0.698138921632, 0.698138921633]$,
     - $c_-^* \in [0.334938052356, 0.334938052357]$, $c_+^* \in [1.172695380302, 1.172695380303]$,
     - $\alpha_-^* \in [0.148537315408, 0.148537315409]$, $\alpha_+^* \in [0.351462684591, 0.351462684592]$,
     - $R_1^* = R_3^* \in [0.829090934463, 0.829090934464] > R_2^* \in [0.808185480294, 0.808185480295]$.
   - Certified full-simplex (non-symmetric) Hilbert-metric contraction $\|3 M(d)\|_{\mathrm{osc}} \le 0.888274 < 1$ on $B^* = [t^* - 2^{-8}, t^* + 2^{-8}] \times [d_2^* - 2^{-8}, d_2^* + 2^{-8}]$.

## Verification Summary

- Standalone pure-Python stdlib verifier `verify_certificate.py` (zero floats, zero third-party imports, 80-bit outward-rounded dyadic rational intervals):
  - `python3 -I -B verify_certificate.py`: exit `0` in `~1.0s` wall (`0.42s` user), **`1271/1271` exact checks passed**, **`8/8` adversarial negative controls passed**.
  - `python3 -I -B -O verify_certificate.py`: fail-closed with exit `2`.

## What Remains Open

- **Global uniqueness on the full non-symmetric open simplex $\Delta_n^\circ$** for $n \ge 3$ (excluding any possible asymmetric fixed point or second symmetric fixed point for $n \ge 4$). Numerical exploration across hundreds of extreme simplex points for $n = 3, 4, 5, 6, 8, 12$ strongly suggests the universal quadratic-form bound $\sum_i \delta d_i \, \delta(\log R_i) < \frac{1}{4} \sum_i (\delta d_i)^2 / d_i$ everywhere on $\Delta_n^\circ$, which via Brouwer degree would imply global uniqueness for all $n \ge 3$; proving that inequality analytically remains open.
