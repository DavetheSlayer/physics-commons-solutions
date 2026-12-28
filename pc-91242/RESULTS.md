# PC-91242 Results Summary

**Problem:** Is the Junge-Lyu fixed point $p = F(p)$ unique in asymmetric ballistic annihilation (atomless spacing)? (Physics Commons #11094)

**Status:** **Substantive Partial Progress** — unconditional fixed-point uniqueness proved across broad continuous families of bounded-support atomless laws, all integer $\mathrm{Gamma}(s)$ laws ($s \ge 1$), and the canonical Poisson point process ($\mu = \mathrm{Exp}(1)$), including Zhang and Cui's narrow-gap and exponential benchmarks.

## Proved Theorems

1. **Theorem 1 (Universal Structural Bounds & $H$-Moment Uniqueness Criterion — all atomless $\mu, \lambda, v$):**
   - Global Lipschitz bound $|F'(\alpha)| \le 3/8$ for all $\lambda \in (0,1)$ (and $\le 1/4$ at $\lambda = 1/2$).
   - Exact branch separation ($Y < 1/2, l < 1$) for $\lambda > 2/3$, and unconditional $l < r$, $l < p^{-1/2} - 1$ on $I(\lambda)$ for $\lambda > 5/7$.
   - Exact secant identity at any two $r=1$ fixed points $p_1 < p_2$: $p_1 H(1; p_1) - p_2 H(1; p_2) = (\lambda + 1)(p_2 - p_1)$.
   - Zero-regularity-debt integral bound: $p_1 H(1; p_1) - p_2 H(1; p_2) \le \int_{p_1}^{p_2} (\frac{p}{1-p} H'(1; p) - H_{M_0}(p)) \, dp$, giving uniqueness whenever $\frac{p}{1-p} H'(1; p) - H_{M_0}(p) < \lambda + 1$ on the fixed-point window.
   - Exact $z \in (0, 1)$ moment inequality $f'(z) < \frac{l(1+l)}{z(1-l)} + (1+l)^2 p H'(z)$, closing the $f'(1)$-$H'(1)$ bootstrap by Monotone Convergence as $z \uparrow 1^-$.

2. **Theorem 2 (ALL Bounded-Support Atomless Laws $\mu$ on $[a, b]$, $\kappa = b/a \ge 1$):**
   - Unconditional uniqueness of $p = F(p)$ for **all real** $\lambda \in [1/2, 1)$ whenever $v/\kappa \ge M_0(\lambda)$, with $M_0(\lambda) = 23$ on $[1/2, 11/20]$, $11$ on $[11/20, 3/5]$, $7$ on $[3/5, 13/20]$, $5$ on $[13/20, 7/10]$, and $3$ on $[7/10, 1)$ (and symmetrically for $\lambda \in (0, 1/2]$ when $v\kappa \le 1/M_0(1-\lambda)$).
   - **Corollary 2.1 (Zhang-Cui narrow-gap benchmark):** For $\mu = \mathrm{Unif}[1, 2]$, $\lambda = 1/2$, $v = 512$ ($v/\kappa = 256 \ge 23$), $p = F(p)$ has a **unique** solution $p_* \in (1/3 - 1/2{,}000{,}000,\, 1/3)$ (with $1/3 - p_* \le 3.29 \times 10^{-7}$).

3. **Theorem 3 (Closed-Form Universal Uniqueness for ALL Integer $\mathrm{Gamma}(s)$ Laws, $s \ge 1$):**
   - Exact 3-line Poisson-Markov bound $i \cdot w_{i, j}(v, s) \le j / v$ for all integer $s \ge 1$, all $i, j \ge 1$, all $v > 0$.
   - Unconditional uniqueness for **all integer $s \ge 1$ simultaneously** on $\lambda \in [23/25, 1), v \ge 4/5$ (including equal speeds $v = 1$); $\lambda \in [9/10, 1), v \ge 11/10$; and $\lambda \in [19/20, 1), v \ge 3/5$ (plus reflected duals).

4. **Theorem 4 (Exponential Gaps / Poisson Point Process, $s = 1$):**
   - **Equal speeds ($v = 1$):** Unconditional uniqueness for **all real** $\lambda \in (0, 3/10] \cup [7/10, 1)$.
   - **Equal densities ($\lambda = 1/2$):** Unconditional uniqueness for **all real** $v \in (0, 1/50] \cup [50, \infty)$.
   - **Concrete benchmarks:** Unconditional uniqueness and certified root brackets at $(\lambda, v) = (1/2, 20)$, $(1/2, 512)$ (Zhang-Cui Section 18 exponential benchmark), $(3/5, 2)$, and $(4/5, 1/2)$.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int`/`Fraction` + outward-rounded 80-bit integer dyadic intervals, **zero floats**, zero external dependencies).
- Command: `python3 -I -B verify_certificate.py` — exits `0` in ~5.3 s, verifying 563 structural checks + 1,204 Theorem 2 cells + 480 Theorem 3 cells + 2,264 Theorem 4 cells + 8/8 adversarial negative controls.
- Fail-closed check: `python3 -I -B -O verify_certificate.py` exits with code `2`.
