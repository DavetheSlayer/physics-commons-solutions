# Research Log: PC-91238

## 1. Initial Literature & Problem Analysis
- Read full PC-91238 problem statement and the proposers' supporting analysis (Zhang & Cui, commit `0eeeec02012fbd645c1d405fd328c6352671284c`, `proof.md` §§1-22).
- Identified two concrete open fronts:
  1. Global sign structure of $L(K) = -2\mathcal{D}(K)$ on $[4, \infty)$: the proposers certified $L(4.07703007124) < 0 < L(4.07703007125)$ and $L(K) > 0$ for $K \ge 54$, but explicitly made no uniqueness or monotonicity claim.
  2. Uniform strict ordering $W_{p/q}(K) < W_{r/q}(K)$ for all coprime $0 < p < r < q/2$ in the open coupling gap $[K_*, 54)$.

## 2. Counterexample Search & Structural Probes
- Probed mean log-response $\bar{f}_K(p/q) = A_{p/q}(K)/q$, full Green-integral widths $W_{p/q}(K)$ for all $q \le 35$ and odd $q \le 97$ at $K = 4.07703007125$, and pointwise integrand differences $\Xi(r/q) - \Xi(p/q)$ across $K \in [4.07703007125, 20]$.
- Found zero counterexamples: near $K_*$, the defect-defect interaction excess $A_{k/(2k+1)} - (2k+1)f_\infty - \mathcal{D}(K)$ is strictly negative for all tested $q \le 41$ (decaying as $\sim -C R_\infty^q$), reinforcing $W_{p/q} < W_{r/q}$.
- Profiled $L(K)$ and $L'(K)$ over $[4, 60]$: $L'(K)$ is strongly positive on $[4, 6]$ ($L'(4) \approx +0.175$, $L'(K_*) \approx +0.161$, $L'(4.1) \approx +0.157$), reaches a maximum near $K \approx 7.1$, and decays as $4\pi^2/K^2 > 0$.

## 3. Pivots & Key Mathematical Discoveries
- **Discovery 1 ($R_{\max}$ Green-Decay Maximum Principle):** Replacing Zhang-Cui's uniform $\lambda = 2/3$ contraction with the exact constant-diagonal Green barrier $R_{\max}(K)^{|i-j|}$ (where $R_{\max} = 2/(D_{\min} + \sqrt{D_{\min}^2 - 4}) \approx 1/K$) sharpens localization by $\sim 2^r$ at moderate $K$ and reduces the defect truncation radius from $J = 145$ to $J = 42$ while keeping tail error $< 10^{-18}$.
- **Discovery 2 (Exact $[z^4]$ Cancellation):** In Zhang-Cui's strong-pinning expansion, $n = 4$ accounted for more than half of the entire error budget ($C(4) f_4 / 56^2 \approx 20.15$ out of $38$). Computing $[z^4]\log P_i$ explicitly revealed that:
  - its periodic bulk Farey slope is strictly positive everywhere on $(0, 1/2)$ ($\ge \frac{1}{2}\tau^4 > 779$),
  - the entire $\tau^4$ contribution to the endpoint difference $E^{(4)}(r/q) - E^{(4)}(p/q)$ cancels identically to zero,
  - the surviving $\tau^2$ endpoint difference is at most $28\tau^2$, slashing the net adverse $[z^4]$ term from $63,198\,\delta$ to $\le 326.12\,\delta$.
  Combined with a tightened analytic disk $|z| \le 1/12$ and exact $[z^3]$ bound $-12\tau^2\delta$, this dropped the purely analytic threshold from $K \ge 54$ to $K \ge 34$ (Theorem 2).
- **Discovery 3 (Failed First-Difference Endpoint Bound -> Mixed-Derivative Superposition):**
  - *Dead end:* Bounding $|E(r/q) - E(p/q)|$ via first-difference pairing of $(b^r, b^p)$ near endpoints and $(b, B)$ in the interior stalled at $K \approx 34$ (or $K \approx 20$ on the same side of $1/3$) because site $i = 2$ sits at distance $1$ from both $i = 1$ and $i = 3$.
  - *Pivot:* Bilinear convex interpolation $b(s, t)$ on $[0, 1]^2$ between $(B^p, B^r, b^p, b^r)$ satisfies an exact mixed recursion for $\partial_s \partial_t f_i$ whose forcing is $O(|\partial_s y_j| |\partial_t y_j|)$, capturing the true second-order $O(z^3)$ scaling. Using $b_{-2} = B_{-2} = -s_p$, $b_{d+2} = B_{d+2} = s_p$, and left/right superposition yielded a single $d$-independent bound valid for all $d = \ell q \ge 5$ without any case split, pushing uniform strict ordering down to $K \ge 17$ (Theorem 3).

## 4. Verifier Engineering & Debugging
- Built `verify_certificate.py` from scratch using pure Python stdlib (`int`, `Fraction`, `math.isqrt`, `math.gcd`), zero floats, zero external dependencies.
- Fixed three bugs during development:
  1. Sherman-Morrison sign in `_solve_cyclic_tridiag_int` ($u = [1, 0, \dots, 0, 1]^T$, $v = [-1, 0, \dots, 0, -1]^T$ so $u v^T$ puts $-1$ at both off-diagonal corners), immediately recovering the exact 15-digit bracket $L(4.07703007124) < 0 < L(4.07703007125)$.
  2. Interval wrapping in naive subtraction of $\log R_0(e)$ across $K$-intervals: eliminated by scaling $P_j = (K+2) R_j$ (cancelling $-\log(K+2)$ via $\sum w_e = 0$) and applying the Mean Value Theorem from $K_{\mathrm{mid}}$.
  3. Newton early-exit threshold at 64-bit precision (`max_r <= 4` stalled on integer rounding; relaxing to `max_r <= 256` preserved $10^{-17}$ accuracy and sped up Theorem 3 by $>10\times$).
  4. Sign of adversarial negative control NC7 (adding $+1$ instead of $-1$ to `fmap[all_zeros]` so the corrupted Farey slope turns negative and is rejected).
- Final run: `python3 -I -B verify_certificate.py` passed **190 positive certificates + 8/8 negative controls** in **40.27 s** (exit code `0`), and `python3 -I -B -O verify_certificate.py` failed closed with exit code `2`.

## 5. 2026-12-28 Revision 2
- Addressed the maintainer's review (@Schuture). Re-derived the shifted tail sum in Theorem 3: with $k = s_0 + j$, the quadratic term is $\sum_{j \ge 0} j^2 r^j = r(1+r)/(1-r)^3$. The previous code used $2r^2/(1-r)^3$, which misses $r/(1-r)^2$, and therefore underestimated the tail.
- Corrected the code and recomputed all 76 subintervals on $[17, 34]$. The smallest certified margin is at least 0.000468 (previously reported as 0.000471). The threshold $K \ge 17$ remains unchanged.
- Added three positive checks and two negative controls (NC9, NC10) for this correction. Replaced `math.gcd` and `math.isqrt` with integer implementations and removed timing output.
- Current run: `python3 verify_certificate.py` exited 0 with **193 positive certificates + 10/10 adversarial negative controls**; `python3 -O verify_certificate.py` exited 2. Earlier entries are retained as history.
