# Results Summary: PC-91215

**Status:** Partial progress (four rigorous analytical and certified theorems; global equality $M(T) = H(T)$ for all $T > 7/5$ remains open).

## Proved Results

1. **Theorem 1 (Explicit Short-Period Equality & Exact $T^6$ Asymptotics):**
   - For all $0 < T \le 7/5 = 1.40$, $M(T) = H(T)$, and the global maximizer in $\mathcal A_T$ is unique up to time translation, half-period antisymmetric ($q(t + T/2) = -q(t)$), and (when aligned with $\cos(2\pi t/T)$) even ($q(-t) = q(t)$).
   - Exact next-order expansion:
     $$M(T) = H(T) = \frac{T^2}{2\pi} - \frac{25}{512\pi^5} T^6 + O(T^{10}) \qquad (T \downarrow 0).$$
   - Replaces the proposers' non-explicit existential endpoint $T_0 > 0$ (§8 of commit `0cd523b6`) with the certified explicit interval $(0, 7/5]$ via the exact Dirichlet simplex bound $c_k = \sqrt{3 \cdot 2^k / ((3k)!\,k!)}$ and the exact algebraic objective $F(p) = \sinh^2(L(q))/\delta^2$.

2. **Theorem 2 (Exact Riccati Sign-Invariance Reduction):**
   - In the growing Floquet Riccati variables $r_+ = u_+'/u_+ = x + i y$ ($x > 0$), $x = X[y^2]$ is uniquely determined by $y^2$ via $x' + x^2 = y^2$, and both $L(q) = \int_0^T X[y^2]\,dt$ and $\int_0^T q^2\,dt = \int_0^T ((y')^2 + 6 x^2 y^2 - 2 y^4)\,dt$ depend only on $y^2$ and $|y'|$.
   - Isolates the exact geometric obstruction to a global proof of $M(T) = H(T)$ (unequal zero-spacing, unequal $x$ at zeros of $y$, or unequal half-period budgets).

3. **Theorem 3 (Sharp Certified Two-Sided Bounds on the Asymptotic Reversal Cost $2\sigma$):**
   $$\frac{223}{400} = 0.5575 \le 2\sigma \le \frac{1411}{2500} = 0.5644.$$
   - Narrows the proposers' interval $(0, \log 2] \approx (0, 0.69315]$ by $100\times$ (width $0.0069$).
   - **Lower bound ($2\sigma \ge 223/400$):** Pure-rational Hamilton-Jacobi subsolution on $u^2 + v^2 + 2w^2 = 2, u \ge 0$ (degree-5 polynomial $\Phi$ + facially reduced $30 \times 30$ rational SOS Gram matrices $R_0, R_1$ with common denominator $4{,}000{,}000$), verified in 100% exact Python `Fraction` arithmetic (193 exact polynomial identities + exact rational $LDL^T$ strict positive definiteness).
   - **Upper bound ($2\sigma \le 1411/2500$):** Explicit 64-segment rational antisymmetric transition profile on $[-4, 4]$, certified in 120-bit outward-rounded dyadic interval arithmetic ($2\sigma \le 0.56401519$).

4. **Theorem 4 (Strict Finite-Period Undershoot and Non-Monotonicity of $D(T) = T/\sqrt 2 - H(T)$):**
   - At $T = 8$, an explicit 128-cell rational half-period antisymmetric, quarter-period palindromic drive $q_8 \in \mathcal A_8$ (exact mean $0$, exact mean square $6{,}399{,}429{,}514 / 6{,}400{,}000{,}000 < 1$) achieves
     $$D(8) \le \frac{8}{\sqrt 2} - L(q_8) \in [0.55698218, 0.55698219] < \frac{223}{400} \le 2\sigma.$$
   - Proves rigorously that $H(8) > 8/\sqrt 2 - 2\sigma$ and that $D(T)$ is non-monotone on $(0, \infty)$.

## Verification

- Standalone verifier: `verify_certificate.py` (pure Python stdlib only, zero external dependencies).
- Normal run: `python3 -I -B verify_certificate.py` exits `0` in ~0.43s, passing all 4 theorem checks and all 6 adversarial negative controls.
- Fail-closed run: `python3 -I -B -O verify_certificate.py` exits `2`.
- Exact stdout captured in `check_output.txt`.
