# PC-91257 Results Summary

**Problem:** Physics Commons PC-91257 (Issue `#11253`) — *How well do circular atomic transition energies resolve a nuclear charge profile at fixed rms radius?*
**Result type:** Partial progress (analytic advances, with certified numerical constants, on the asymptotic upper bound and obstruction structure; the full global conjecture $\omega(\varepsilon) \le C / N$ over all $\mu,\nu \in \mathcal{P}$ remains open).

## Proved Theorems and Exact Certified Constants

1. **Theorem 1 (Weighted $L^1$ Regularity, Near-Sharp Outer Resolution, and Core Localization):**
   - Proves the weighted total-variation bound $\int_0^1 z^{-(1-\epsilon)} d|g''|(z) \le C_0 \epsilon^{-5} e^{10/\epsilon^2}$ for all $\epsilon \in (0, 1/2]$, weighted Jackson recovery on $[b, 1]$ ($b \asymp N^{-2/3}$), and an explicit weighted uniform inverse estimate at weight $a = 2$ with certified rational parameters $r_0 = 1/13$, $a_* = 68$, $\eta = 1/100$, $\lambda = 6500$ (contraction factor $< 1/2$ uniformly for all $\epsilon \in (0, 1)$).
   - Yields the weighted outer potential bound $\int_b^1 r^{1+\epsilon} |H(r)|\,dr \le C_1 \epsilon^{-5} e^{10/\epsilon^2} K^{-2}$.
   - Decoupling the finite-difference step $\delta$ from $b$ and optimizing $\epsilon \asymp (\log N)^{-1/3}$ proves the **near-sharp outer transport bound** on $[b, 1]$:
     $$
     \int_b^1 |\mu([0,r]) - \nu([0,r])|\,dr \le C \frac{\exp\big(c(\log N)^{2/3}\big)}{N},
     $$
     and the **sharp $O(1/N)$ bound** $\int_{r_0}^1 |\mu([0,r]) - \nu([0,r])|\,dr \le C r_0^{-1/2} N^{-1} + C r_0^{-2} N^{-2}$ on every fixed outer shell $[r_0, 1]$.
   - Strictly localizes the entire $N^{-2/3}$ vs. $N^{-1}$ open gap to the shrinking core $[0, b]$ ($b \asymp N^{-2/3}$).

2. **Theorem 2 (Exact $n=1$ Core Integral Bound and Core-Sign-Definite Resolution):**
   - Proves the uniform Sturm-comparison lower bound $w_{\mu,1}(r) \ge 5/18$ (sharper: $191/675 > 0.2829$) for all $\mu \in \mathcal{P}$ and $r \in [0, 1]$, via the exact zero-energy Coulomb comparison solution $w_{\mathrm{low}}(r) = \sum_{k=0}^\infty (-2r)^k / (k!(k+1)!)$.
   - Combines Theorem 1 with the exact $n=1$ eigenvalue identity to prove $|\int_0^b r w_{\mu,1} w_{\nu,1} H(r)\,dr| \le C_3 \epsilon^{-5} e^{10/\epsilon^2} K^{-2 + \frac{2}{3}\epsilon}$ (beating the trivial $O(b^2) = O(K^{-4/3})$ core scale by $K^{2/3 - o(1)}$).
   - Implies the **near-sharp global bound** $W(\mu,\nu) \le C \exp(c(\log N)^{2/3}) / N$ whenever $H = r(V_\mu - V_\nu)$ does not change sign on $(0, b)$.

3. **Theorem 3 (Point-Coulomb Substitution Barrier):**
   - Proves elementarily (via $|z \pm \sqrt{z^2-1}| \le 1 + \rho + \rho^2/2 \le e^\rho$, Cauchy's estimate $|c_n| \le 2K(2eK/j)^j$, and $B_n \ge 6/(5 n^2(2n+1)n^{4n})$) that every odd polynomial $p(z) = \sum_{n=2}^K c_n z^{2n-3}$ with $\|p\|_{[-1,1]} \le 1$ and $\sum |c_n| B_n \le 1$ satisfies $|p(z)| \le \theta(K) = 590 K^{-2/3} + \frac{8}{3} K \cdot 2^{-(2\lfloor K^{1/3}\rfloor - 1)}$ on $|z| \le \frac{1}{12} K^{-2/3}$, with $\theta(36^3) < 1/2$.
   - Deduces via Hahn–Banach a signed measure $\eta$ on $[0, 1]$ with $\|\eta\|_{\mathrm{TV}} \le 1$, $|\int_0^1 z^{2n-3}\,d\eta(z)| \le B_n$ for all $2 \le n \le K$, and $\eta(\{z_0\}) > 1/3$ at any $z_0 \in (0, \frac{1}{12} K^{-2/3}]$.

4. **Theorem 4 (Exact $\delta_n$-Series Expansion and Conditional Back-Substitution):**
   - Proves the exact entire power-series expansion $w_\mu(r; -1/n^2 + \delta) = \sum_{k=0}^\infty (-\delta)^k w_{\mu,n}^{(k)}(r)$ with exact Gronwall bound $\|P_r^{\mu,(k)}\|_a \le \frac{r^{2k}}{2^k k! \prod_{j=1}^k (a+2j-1)} e^{C_a r}$.
   - Gives the perturbed moment system. A conditional lemma proves that back-substitution $(I + M)^{-T}$ has strictly sub-exponential amplification $\exp(O(K^{2/3}))$ **if** $M$ is strictly upper triangular with the entry bounds assumed in Theorem 4(3). It is not proved that the perturbed moment system admits such a matrix; the previous claim about the perturbed system's back-substitution is withdrawn.

## Exact Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib only: `sys` and `fractions.Fraction`, using `int` and exact rationals; **zero floats** anywhere).
- Result: **830 positive checks passed + 14/14 adversarial negative controls rejected = 844 total checks** (`GOMAXPROCS=1 python3 verify_certificate.py`, exit code `0`).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` exits with code `2`.
