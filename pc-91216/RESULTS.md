# PC-91216 Results Summary

**Classification:** Partial progress (the universal conjecture for all $\ell \ge 0, k \ge 1, a > 0$ remains open).

## Results

1. **Theorem 1 ($\mathfrak{su}(1,1)$ Hamiltonian, Zero Casimir, Slope-Energy & Virial Identities):**
   - Passing to $h_n = n^{-1/2} g_n$ transforms $(D(b) - s C)g = 0$ into the linear self-adjoint eigenvalue problem $M(s) h = -b h$, $M(s) = K_0^2 + \ell K_0 - s K_1$, in the Bargmann $j=1$ discrete-series representation of $\mathfrak{su}(1,1)$ with identically zero Casimir $K_0^2 - K_1^2 - K_2^2 = 0$.
   - The shifted operator $\widetilde{H}(s) = (K_0 - \frac{s-\ell}{2})^2 + s(K_0 - K_1)$ is strictly positive definite with simple eigenvalues $E_{\ell,k}(s) = (\frac{s-\ell}{2})^2 - B_{\ell,k}(s) > 0$.
   - With $\Delta_{\ell,k}(s) = E_{\ell,k}(s) - (k - \frac{1}{2}) s$ and $A_{\ell,k} = (k - \frac{1}{2})^2 + \ell(k - \frac{1}{2})$, we prove the exact slope-energy identity
     $$\frac{1}{S_{\ell,k}'(b)} = \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)} - \Delta_{\ell,k}'(s_k)$$
     and exact virial identities $\langle K_0 K_1 + K_1 K_0 \rangle + \ell \langle K_1 \rangle = s \langle K_0 \rangle$ and $\Delta_{\ell,k}'(s) = \frac{(\langle X^2 \rangle - s \langle L \rangle) + \Delta_{\ell,k}(s) + \ell(k - \frac{1}{2} - \langle L \rangle) - \langle X L + L X \rangle}{s - \ell}$.
   - Compact 2nd-order perturbation of $\widehat{H} = \frac{2}{s}\widetilde{H}(s) = H_0 + \varepsilon H_1 + \varepsilon^2 H_2 + O(\varepsilon^3)$ reproduces $E_j^{(2)} = -\frac{j(j+1)}{2} - \frac{\ell(2j+1)}{4}$ and $c_m = m^2 + m + \frac{1}{2} + \ell(m + \frac{1}{2})$.

2. **Theorem 2 (Global Strict Concavity of the Ground Branch):**
   - For all $\ell \ge 0$ and all $b > 0$, $B_{\ell,1}''(s) > 0$ and hence $S_{\ell,1}''(b) < 0$. Thus $S_{\ell,1}'(b)$ is strictly decreasing on $[0, \infty)$, with $0 < S_{\ell,1}'(b) < S_{\ell,1}'(0)$ and $2\sqrt{b} + \ell < S_{\ell,1}(b) < j_{\ell,1} + S_{\ell,1}'(0) b$.

3. **Theorem 3 (Exact High-Frequency $b = 0$ Bessel Slope Formula):**
   - For all $\ell \ge 0$ and $k \ge 1$, $S_{\ell,k}'(0) = \frac{2}{j_{\ell,k} J_{\ell+1}(j_{\ell,k})^2} \sum_{n=1}^\infty \frac{J_{n+\ell}(j_{\ell,k})^2}{n}$, with an exact Graf integral representation. For $\ell \ge 1$, Sonin--Pólya proves the denominator $\frac{1}{2} j_{\ell,k} J_{\ell+1}(j_{\ell,k})^2$ is strictly increasing in $k$.

4. **Theorem 4 (Self-Consistent Quadratic Bootstrap & Pure-Python Rational Certification):**
   - Gives a quadratic-error, eigenvector-weighted bootstrap cell bound on $[b_0 - r, b_0 + r]$ using $Q = W - \alpha C$ whose cell width $r$ is scale-invariant as $b$ grows.
   - Certified in 100% pure Python (`int`/`fractions.Fraction`, zero floats, zero NumPy/SciPy) across **502 full-half-line cells** (Revision 2; the former 610-cell run used an incorrect norm and is superseded):
     - $b = 0$ for all **25 pairs** $0 \le \ell \le 4, 1 \le k \le 5$ (min margin $\ge 0.028010$),
     - $b \in [0, 4]$ ($0 < a \le 4$) for all **12 core pairs** $0 \le \ell \le 3, 1 \le k \le 3$ ($4\times$ expansion in $b$ over prior `[0, 1]`; 229 cells),
     - $b \in [0, 25]$ ($0 < a \le 10$) for the **fundamental pair** $(0, 1)$ ($25\times$ expansion in $b$ over prior `[0, 1]`; 200 cells: 32 on $[0, 4]$ and 168 on $[4, 25]$),
     - $b \in [0, 2]$ ($0 < a \le 2\sqrt{2}$) for five higher-index pairs $(0,4), (0,5), (4,1), (4,2), (5,1)$ (80 cells).

5. **Theorem 5 (Exact Conditional Reduction):**
   - Reduces the full conjecture for all $(\ell, k, b)$ to the shifted $\mathfrak{su}(1,1)$ energy inequality $\sqrt{b + A_{\ell,k+1} + \Delta_{\ell,k+1}(s_{k+1})} - \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)} > \Delta_{\ell,k+1}'(s_{k+1}) - \Delta_{\ell,k}'(s_k)$.

## Verification Summary

- `GOMAXPROCS=1 python3 verify_certificate.py`: **PASS** (exit code 0, 502 certified cells, 100 $\mathfrak{su}(1,1)$ integer checks, 90 perturbation checks, exact $N=4$ reversal check, 4 virial checks, 4/4 adversarial negative controls, and 4/4 additional positive revision checks plus 4/4 additional revision negative controls).
- `GOMAXPROCS=1 python3 -O verify_certificate.py`: **FAIL-CLOSED** (exit code 2).
- The verifier output is deterministic and contains no run time. Printed margins are rounded downward.

### Certified cells and margins (Revision 2)

Each margin is a certified lower bound for $S_{\ell,k}'(b) - S_{\ell,k+1}'(b)$. The former values are superseded.

| Pair $(\ell, k)$ | Range of $b$ | Former cells | Revision 2 cells | Former reported margin | Revision 2 margin lower bound |
| --- | --- | ---: | ---: | ---: | ---: |
| 25 pairs, $0 \le \ell \le 4$, $1 \le k \le 5$ | $b = 0$ | 25 | 25 | 0.028010 | 0.028010 |
| (0, 1) | [0, 4] | 34 | 32 | 0.019459 | 0.025315 |
| (0, 2) | [0, 4] | 33 | 32 | 0.006229 | 0.014667 |
| (0, 3) | [0, 4] | 34 | 32 | 0.000155 | 0.003224 |
| (1, 1) | [0, 4] | 16 | 16 | 0.004855 | 0.036091 |
| (1, 2) | [0, 4] | 17 | 17 | 0.013198 | 0.017743 |
| (1, 3) | [0, 4] | 19 | 18 | 0.001452 | 0.004313 |
| (2, 1) | [0, 4] | 15 | 10 | 0.005032 | 0.000320 |
| (2, 2) | [0, 4] | 16 | 16 | 0.006879 | 0.018742 |
| (2, 3) | [0, 4] | 17 | 16 | 0.002899 | 0.004909 |
| (3, 1) | [0, 4] | 13 | 8 | 0.006868 | 0.006806 |
| (3, 2) | [0, 4] | 16 | 16 | 0.004721 | 0.019878 |
| (3, 3) | [0, 4] | 17 | 16 | 0.002282 | 0.005531 |
| (0, 1) | [4, 25] | 263 | 168 | 0.0000029 | 0.0012298 |
| (0, 4) | [0, 2] | 25 | 32 | 0.000023 | 0.026613 |
| (0, 5) | [0, 2] | 32 | 32 | 0.017076 | 0.017075 |
| (4, 1) | [0, 2] | 5 | 4 | 0.001740 | 0.024905 |
| (4, 2) | [0, 2] | 8 | 8 | 0.021667 | 0.028532 |
| (5, 1) | [0, 2] | 5 | 4 | 0.000316 | 0.031010 |
| Total | | 610 | 502 | | |

## What Remains Open

- A uniform proof of $S_{\ell,k}'(0) > S_{\ell,k+1}'(0)$ for all $\ell \ge 0, k \ge 1$ (high-frequency limit).
- An effective low-frequency threshold $b_*(\ell, k)$ small enough to close the entire half-line $b \in (0, \infty)$ for $(\ell, k) = (0, 1)$ and general $(\ell, k)$.
- A universal proof of $\frac{d}{da}(s_{\ell,k+1}(a) - s_{\ell,k}(a)) < 0$ for all $\ell \ge 0, k \ge 1, a > 0$.
