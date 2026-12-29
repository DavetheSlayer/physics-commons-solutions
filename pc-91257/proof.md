# Partial Resolution of PC-91257: Near-Sharp Outer Resolution, Core Localization, Exact $n=1$ Core Control, Point-Coulomb Substitution Barrier, and Conditional Back-Substitution

## 1. Setup, Notation, and Scope

Let
$$
\mathcal{P} = \left\{\mu \text{ Borel probability measure on } [0,1] : \int_0^1 s^2\,d\mu(s) = \frac{3}{5}\right\}.
$$
For $\mu \in \mathcal{P}$, the radial Coulomb potential is
$$
V_\mu(r) = -2 \int_0^1 \frac{d\mu(s)}{\max(r, s)} \qquad (r > 0),
$$
satisfying $-2/r \le V_\mu(r) \le 0$ on $(0,\infty)$ and $V_\mu(r) = -2/r$ for $r \ge 1$. For each integer $n \ge 1$, let $E_n(\mu)$ be the lowest eigenvalue of the Friedrichs extension of
$$
H_{\mu,n} = -\partial_r^2 + \frac{n(n-1)}{r^2} + V_\mu(r)
$$
on $L^2(0,\infty;dr)$, and let $d_n(\mu) = E_{n+1}(\mu) - E_n(\mu)$. For $\mu,\nu \in \mathcal{P}$, set
$$
\sigma = \mu - \nu, \qquad h = V_\mu - V_\nu, \qquad H(r) = r h(r), \qquad F(r) = r^2 H(r),
$$
extended by $0$ on $(1,\infty)$, and define
$$
W(\mu,\nu) = \int_0^1 |\mu([0,r]) - \nu([0,r])|\,dr, \qquad D(\mu,\nu) = \sup_{n \ge 1} |d_n(\mu) - d_n(\nu)|.
$$
For $\varepsilon \in (0, 1/e^2)$, set $L = \log(1/\varepsilon)$ and $N = L / \log L$, and let $\omega(\varepsilon) = \sup\{W(\mu,\nu) : \mu,\nu \in \mathcal{P},\ D(\mu,\nu) \le \varepsilon\}$.

Following Zhang and Cui (2026, pinned commit `5fe6d76e`), recall the point-Coulomb ground state $u_{0,n}(r) = r^n e^{-r/n}$ with norm squared $I_n = \int_0^\infty r^{2n} e^{-2r/n}\,dr = (2n)! (n/2)^{2n+1}$, the energy-shift majorant
$$
\delta_n(\mu) := E_n(\mu) + \frac{1}{n^2} \in [0, B_n], \qquad B_n := \frac{3}{5 n(2n+1) I_n} = \exp(-4n\log n + O(n)),
$$
and the exact core identities on $(0,1]$:
$$
H(r) = -2\int_0^1 \min(1, r/s)\,d\sigma(s), \qquad r H'(r) - H(r) = 2\sigma([0,r]), \qquad H'' = \frac{2}{r}\sigma,
$$
with $H(1) = 0$, $|H| \le 4$, $\int_0^1 |H'|\,dr \le 4$, $|r H'(r)| \le 6$, and $\int_{[0,1]} r\,d|H''|(r) \le 4$ (including the outer jump of $H'$ at $r=1$).

For each $n \ge 1$, let $u_{\mu,n}(r) = r^n w_{\mu,n}(r)$ be the regular solution of $H_{\mu,n} u = E_n(\mu) u$ normalized by $w_{\mu,n}(0) = 1$, and let $w^0_{\mu,n}(r) = w_\mu(r; -1/n^2)$ be the regular factor at the point-Coulomb energy $-1/n^2$. By the multiplicative convolution family $P_r^\mu$ on $(0,1]$ satisfying
$$
P_r^\mu = \delta_1 + \int_0^r dt \int_0^1 du\, \delta_u * \big[t V_\mu(tu)\delta_1 + t J\big] * P_{tu}^\mu, \qquad dJ(y) = 4\log(1/y)\,\frac{dy}{y},
$$
where $\|P\|_a = \int_0^1 y^a\,d|P|(y)$ ($a > 0$), $\|J\|_a = 4/a^2$, and
$$
C_a := \int_0^1 u^a \left(\frac{2}{u} + \frac{4}{a^2}\right) du = \frac{2}{a} + \frac{4}{a^2(a+1)},
$$
we have $\|P_r^\mu\|_a \le e^{C_a r}$, $\|P_r^\mu - \delta_1\|_a \le e^{C_a r} - 1$, and $\int_0^1 y^{2n}\,dP_r^\mu(y) = w^0_{\mu,n}(r)$. Setting $A_r = P_r^\mu * P_r^\nu = \delta_1 + R_r$, the signed measure $T = g(z)\,dz$ defined by
$$
\int f(z)\,dT(z) = \int_0^1 F(r)\,dr \int_0^1 y^3 f(ry)\,dA_r(y)
$$
satisfies $\int_0^1 z^{2n-3} g(z)\,dz = \int_0^1 r^{2n} h(r) w^0_{\mu,n}(r) w^0_{\nu,n}(r)\,dr$ for all $n \ge 2$.

### Summary of Scope (Partial Progress)

Zhang and Cui established $c/N \le \omega(\varepsilon) \le C'/N^{2/3}$ for small $\varepsilon > 0$. The full global conjecture $\omega(\varepsilon) \le C/N$ over all $\mu,\nu \in \mathcal{P}$ remains open. Here we give four theorems that address the outer-region bottleneck, localize the entire gap to a shrinking core $[0, b]$ ($b \asymp N^{-2/3}$), extract the exact $n=1$ core constraint to achieve near-sharp $O(\exp(c(\log N)^{2/3})/N)$ resolution for core-sign-definite pairs, prove an exact barrier theorem showing why the $E_n \mapsto -1/n^2$ substitution cannot break $b \asymp N^{-2/3}$, and establish the exact $\delta_n$-series and the perturbed moment system, together with a conditional sub-exponential $\exp(O(K^{2/3}))$ back-substitution bound for matrices assumed to be strictly upper triangular with prescribed entry bounds. We do not show that the perturbed moment system admits such a matrix.

---

## 2. Theorem 1: Weighted $L^1$ Regularity and Near-Sharp Outer Resolution

**Theorem 1 (Weighted Outer Recovery and Core Localization).**
*There exist absolute constants $C, c, c_1, \varepsilon_0 > 0$ such that for every $\varepsilon \in (0, \varepsilon_0)$ and every pair $\mu,\nu \in \mathcal{P}$ with $D(\mu,\nu) \le \varepsilon$, setting $K = \lfloor N/16 \rfloor$, $m = \lceil A K^{1/3} \rceil$ (with $A$ the fixed constant of the proposer's energy-substitution block), and $b = 8/d \asymp m/K \asymp N^{-2/3}$:*

1. *(Weighted outer potential bound)* *For every $\epsilon \in (0, 1/2]$,*
   $$
   \int_b^1 r^{1+\epsilon} |H(r)|\,dr \le C_1 \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-2},
   $$
   *where $C_1$ is an absolute constant independent of $\mu,\nu,\varepsilon,\epsilon$.*
2. *(Near-sharp outer transport bound on $[b, 1]$)*
   $$
   \int_b^1 |\mu([0,r]) - \nu([0,r])|\,dr \le C \frac{\exp\big(c (\log N)^{2/3}\big)}{N}.
   $$
3. *(Sharp $O(1/N)$ transport bound on every fixed outer shell $[r_0, 1]$)* *For every $r_0 \in [b, 1)$,*
   $$
   \int_{r_0}^1 |\mu([0,r]) - \nu([0,r])|\,dr \le \frac{C}{r_0^{1/2} N} + \frac{C}{r_0^2 N^2}.
   $$

### Proof of Theorem 1

We establish three lemmas and combine them.

#### Lemma 1.1 (Weighted Total Variation of $T''$ at Weight $z^{-(1-\epsilon)}$)
*For every $\epsilon \in (0, 1/2]$,*
$$
\int_0^1 \frac{d|g''|(z)}{z^{1-\epsilon}} \le C_0 \frac{e^{10/\epsilon^2}}{\epsilon^5}
$$
*for an absolute constant $C_0$.*

*Proof.* For $f \in C_c^\infty(0, \infty)$, using $y^3 f''(ry) = y\,\partial_r^2 f(ry)$ and integrating twice by parts in $r$ (with boundary terms at $r=0$ vanishing since $|F(r)| \le 4 r^2$, $|F'(r)| \le 14 r$, and including the outer jump of $F'$ at $r=1$ with $A_1$), we have
$$
\int_0^1 f''(z) g(z)\,dz = \int_0^1 \left(\int_0^1 y f(ry)\,dA_r(y)\right) dF'(r) + \int_0^1 \left(\int_0^1 y f(ry)\,d\big(2 F'(r) A_r' + F(r) A_r''\big)(y)\right) dr.
$$
Suppose $|f(z)| \le z^{-(1-\epsilon)}$ on $(0,1]$. Then at $z = ry$,
$$
y |f(ry)| \le y (ry)^{-(1-\epsilon)} = r^{-(1-\epsilon)} y^\epsilon.
$$
Thus
$$
\int_0^1 \frac{d|g''|(z)}{z^{1-\epsilon}} \le \int_0^1 r^{-(1-\epsilon)} \|A_r\|_\epsilon\,d|F'|(r) + 2\int_0^1 r^{-(1-\epsilon)} |F'(r)| \|A_r'\|_\epsilon\,dr + \int_0^1 r^{-(1-\epsilon)} |F(r)| \|A_r''\|_\epsilon\,dr.
$$
We bound each factor explicitly for $\epsilon \in (0, 1/2]$:
- First, $C_\epsilon = \frac{2}{\epsilon} + \frac{4}{\epsilon^2(\epsilon+1)} \le \frac{5}{\epsilon^2}$, so $\|P_r\|_\epsilon \le e^{C_\epsilon} \le e^{5/\epsilon^2}$ and $\|A_r\|_\epsilon \le e^{2 C_\epsilon} \le e^{10/\epsilon^2}$.
- Differentiating $P_r$ in $r$ yields
  $$
  P_r' = \int_0^1 \delta_u * \big[r V(ru)\delta_1 + r J\big] * P_{ru}\,du,
  $$
  whence $\|P_r'\|_\epsilon \le \int_0^1 u^\epsilon (2/u + 4/\epsilon^2) e^{C_\epsilon}\,du = C_\epsilon e^{C_\epsilon}$. Differentiating once more and using $|\partial_r(r V(ru))| = |V(ru) + ru V'(ru)| \le 4/(ru)$ a.e. gives
  $$
  r \|P_r''\|_\epsilon \le \left(\frac{4}{\epsilon} + \frac{4}{\epsilon^2}\right) e^{C_\epsilon} + \left(\frac{2}{\epsilon+1} + \frac{4}{\epsilon^2(\epsilon+2)}\right) C_\epsilon e^{C_\epsilon} \le \frac{C'}{\epsilon^4} e^{C_\epsilon}.
  $$
  By submultiplicativity of $\|\cdot\|_\epsilon$ under multiplicative convolution, $\|A_r'\|_\epsilon \le 2 C_\epsilon e^{2 C_\epsilon}$ and $r\|A_r''\|_\epsilon \le \frac{C''}{\epsilon^4} e^{2 C_\epsilon}$.
- For $F(r) = r^2 H(r)$: $|F(r)| \le 4 r^2$, $|F'(r)| = |2rH + r^2 H'| \le 14 r$ (using $|H| \le 4$ and $|rH'| \le |rH'-H| + |H| \le 6$), and $dF'(r) = (2H + 4rH' + r^2 H'')\,dr$ plus the outer jump $|F'(1^-)| = |H'(1^-)| = 2|\sigma([0,1^-])| \le 2$. Hence
  $$
  \int_0^1 r^{-(1-\epsilon)} d|F'|(r) \le 8\int_0^1 r^{-(1-\epsilon)}\,dr + 4\int_0^1 r^\epsilon |H'|\,dr + \int_0^1 r^{1+\epsilon} d|H''|(r) + 2 \le \frac{8}{\epsilon} + 16 + 4 + 2 = \frac{8}{\epsilon} + 22.
  $$
- Similarly, $r^{-(1-\epsilon)} |F'(r)| \le 14 r^\epsilon \le 14$ and $r^{-(1-\epsilon)} |F(r)| \le 4 r^{1+\epsilon} \le 4 r$.

Combining the three terms yields $\int_0^1 z^{-(1-\epsilon)} d|g''|(z) \le C_0 \epsilon^{-5} e^{10/\epsilon^2}$. $\square$

#### Lemma 1.2 (Weighted Jackson Approximation on $[b, 1]$)
*Let $G(\theta) = g_{\mathrm{odd}}(\cos\theta)|\sin\theta|$ and let $J_K(t) = a_K (\sin(qt/2)/\sin(t/2))^{10}$ ($q = \lfloor K/10 \rfloor$) be the even degree-$\le K/2$ Jackson kernel with $\int_{-\pi}^\pi J_K(t)\,dt = 1$. Then for every $\epsilon \in (0, 1/2]$ and $b \asymp K^{-2/3}$,*
$$
\int_b^1 \frac{|g(z)|}{z^{1-\epsilon}}\,dz \le C_2 \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-2}.
$$

*Proof.* Change variables $z = \cos\theta$ on $(0, \pi/2)$: $\int_b^1 |g(z)| z^{-(1-\epsilon)}\,dz = \int_{0}^{\arccos b} |G(\theta)| (\cos\theta)^{-(1-\epsilon)}\,d\theta$. Write $G = (G - J_K * G) + J_K * (G - G_P) + J_K * G_P$, where $G_P(\theta) = G(\theta) P(\cos\theta)$ is the proposer's filtered function.
- By the proposer's polynomial-filter bound, $\|J_K * G_P\|_\infty \le C K e^{-c m}$ and on $|\cos\theta| \ge b$, $|J_K * (G - G_P)(\theta)| \le C (4^{-m} + (K/d)^{-9}) \le C K^{-3}$ (since $K/d \asymp K^{1/3}$). Multiplying by $\int_b^1 z^{-(1-\epsilon)}\,dz \le 1/\epsilon$ gives $O(\epsilon^{-1} K^{-3}) \ll K^{-2}$.
- For $G - J_K * G$, split the convolution integral at $|t| = b/2$:
  - For $|t| > b/2$: since $|G| \le C$ and $J_K(t) \le C K (1 + K|t|)^{-10}$, we have $\int_{|t| > b/2} J_K(t)\,dt \le C (K b)^{-9} \asymp K^{-3}$, contributing $O(\epsilon^{-1} K^{-3})$.
  - For $|t| \le b/2$: by evenness of $J_K$,
    $$
    \int_{|t| \le b/2} J_K(t)\,dt \int_{|\cos\theta| \ge b} \frac{|G(\theta+t) + G(\theta-t) - 2G(\theta)|}{2 |\cos\theta|^{1-\epsilon}}\,d\theta.
    $$
    For $|\cos\theta| \ge b$ and $|u| \le |t| \le b/2$, we have $|\cos(\theta+u) - \cos\theta| \le |u| \le b/2 \le \frac{1}{2}|\cos\theta|$, hence $|\cos(\theta+u)| \ge \frac{1}{2}|\cos\theta|$ and $|\cos\theta|^{-(1-\epsilon)} \le 2 |\cos(\theta+u)|^{-(1-\epsilon)}$. Representing the centered second difference via the triangular kernel $G(\theta+t) + G(\theta-t) - 2G(\theta) = \int_{-|t|}^{|t|} (|t|-|u|)\,dG''(\theta+u)$ and applying Fubini gives
    $$
    \int_{|\cos\theta| \ge b} \frac{|G(\theta+t) + G(\theta-t) - 2G(\theta)|}{2 |\cos\theta|^{1-\epsilon}}\,d\theta \le t^2 \int_{-\pi}^\pi \frac{d|G''|(\phi)}{|\cos\phi|^{1-\epsilon}}.
    $$
    On $(0, \pi/2)$, $G''(\phi) = g''(z)\sin^3\phi - 3 g'(z)\sin\phi\cos\phi - g(z)\sin\phi$ ($z = \cos\phi$). At $\phi = \pi/2$ ($z=0$), since $g_{\mathrm{odd}}$ is odd and $g(0)=0$, the left and right limits of $G'(\phi)$ both equal $-g'(0^+)$, so $G'$ has **no jump** at $\phi = \pi/2$. At $\phi = 0, \pi$, $|\cos\phi| = 1$, so the jump of $G'$ there has bounded weight $1$. Using $d\phi = dz/\sin\phi$ and $|g(z)| \le \|g'\|_\infty z$, we obtain
    $$
    \int_{-\pi}^\pi \frac{d|G''|(\phi)}{|\cos\phi|^{1-\epsilon}} \le 4\int_0^1 \frac{d|g''|(z)}{z^{1-\epsilon}} + C\|g'\|_\infty \le C' \frac{e^{10/\epsilon^2}}{\epsilon^5}.
    $$
    Since $\int_{-\pi}^\pi t^2 J_K(t)\,dt \le C K^{-2}$, Lemma 1.2 follows. $\square$

#### Lemma 1.3 (Explicit Weighted Uniform Inverse Estimate at Weight $a=2$)
*With $\lambda = 6500$, for every $b \in (0, 1)$ and every $\epsilon \in (0, 1)$,*
$$
\sup_{0 < r \le 1} \int_0^1 y^{2+\epsilon} e^{-\lambda r(1-y)}\,d|R_r|(y) < \frac{1}{2},
$$
*and consequently*
$$
\int_b^1 r^{1+\epsilon} |H(r)|\,dr \le 2 e^{6500} \int_b^1 \frac{|g(z)|}{z^{1-\epsilon}}\,dz.
$$

*Proof.* Since $y^{2+\epsilon} \le y^2$ on $(0, 1]$, it suffices to bound $\int_0^1 y^2 e^{-\lambda r(1-y)}\,d|R_r|(y) < 1/2$. Recall $\|R_r\|_a \le e^{2 C_a r} - 1$.
- Take $r_0 = 1/13$. At $a = 2$, $C_2 = 4/3$, so for $r \le r_0$, $\|R_r\|_2 \le e^{8/39} - 1 < 1/4 < 1/2$.
- For $r \ge r_0 = 1/13$, take $a_* = 68$ and $\eta = 1/100$. Then:
  - $e^{2 C_{68}} - 1 < 1/16$ and $(1 - \eta)^{66} = (99/100)^{66} > 1/2$, so the portion $y \ge 1 - \eta$ contributes at most $(1-\eta)^{-66} (e^{2 C_{68}} - 1) < 1/8$.
  - On $y < 1 - \eta$, $r(1-y) \ge r_0 \eta = 1/1300$. With $\lambda = 6500$, $\lambda r_0 \eta = 5$, and $e^{-5}(e^{8/3} - 1) < 1/8$.
  Thus the total is $< 1/4 < 1/2$. (All four inequalities are certified in exact rational arithmetic by `verify_certificate.py`.)

Testing $T = F\,dr + \mathrm{Rem}$ against $f(z) = \mathbf{1}_{[b,1]}(z) z^{-(1-\epsilon)} e^{\lambda z}$ and noting that $ry \ge b \implies r \ge b$ and $y^3 (ry)^{-(1-\epsilon)} e^{\lambda ry} = r^{-(1-\epsilon)} e^{\lambda r} y^{2+\epsilon} e^{-\lambda r(1-y)}$, the triangle inequality yields
$$
\int_b^1 r^{-(1-\epsilon)} e^{\lambda r} |F(r)|\,dr \le 2 \int_b^1 z^{-(1-\epsilon)} e^{\lambda z} |g(z)|\,dz,
$$
and since $r^{-(1-\epsilon)} |F(r)| = r^{1+\epsilon} |H(r)|$ and $1 \le e^{\lambda z} \le e^{\lambda}$, Lemma 1.3 follows. $\square$

#### Completion of Proof of Theorem 1
Part (1) follows immediately from Lemmas 1.2 and 1.3.

For Part (2), use $2\sigma([0,r]) = r H'(r) - H(r)$ a.e. on $[b, 1]$. First,
$$
\int_b^1 |H(r)|\,dr \le b^{-(1+\epsilon)} \int_b^1 r^{1+\epsilon} |H(r)|\,dr \le C_1' \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-2 + \frac{2}{3}(1+\epsilon)} = C_1' \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-4/3 + \frac{2}{3}\epsilon}.
$$
Second, apply forward differencing with an **independent** step size $\delta \in (0, 1)$ (extending $H \equiv 0$ on $(1,\infty)$): for a.e. $r \ge b$,
$$
|H'(r)| \le \delta^{-1}\big(|H(r+\delta)| + |H(r)|\big) + |H''|([r, r+\delta]).
$$
Multiplying by $r$ and integrating over $[b, 1]$ (using $r \le r^{1+\epsilon} b^{-\epsilon}$ and $r \le (r+\delta)^{1+\epsilon} b^{-\epsilon}$):
$$
\int_b^1 r|H'(r)|\,dr \le \frac{2}{\delta b^\epsilon} \int_b^1 r^{1+\epsilon} |H(r)|\,dr + \delta \int_{[b,1]} s\,d|H''|(s)
\le C_1' \frac{e^{10/\epsilon^2}}{\epsilon^5} \frac{K^{-2}}{\delta b^\epsilon} + 4\delta.
$$
Optimizing $\delta = K^{-1} b^{-\epsilon/2} \asymp K^{-1 + \epsilon/3}$ gives
$$
\int_b^1 |\sigma([0,r])|\,dr \le C'' \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-1 + \epsilon/3}.
$$
Finally, choosing $\epsilon = (30 / \log K)^{1/3}$ (valid for all sufficiently large $K$, i.e. $\varepsilon < \varepsilon_0$) balances $10/\epsilon^2$ and $(\epsilon/3)\log K$ at $O((\log K)^{2/3})$, yielding Part (2) since $K \asymp N$.

For Part (3), apply the exact same decoupled step-size interpolation on $[r_0, 1]$ directly to the unweighted bound $\int_{r_0}^1 r^2 |H(r)|\,dr \le C K^{-2}$:
$$
\int_{r_0}^1 |H(r)|\,dr \le C r_0^{-2} K^{-2}, \qquad
\int_{r_0}^1 r|H'(r)|\,dr \le \frac{2}{\delta r_0} \int_{r_0}^1 r^2 |H(r)|\,dr + 4\delta \le C r_0^{-1/2} K^{-1}
$$
by choosing $\delta = K^{-1} r_0^{-1/2}$. Since $K \asymp N$, Part (3) follows. $\square$

---

## 3. Theorem 2: Exact $n=1$ Core Integral Bound and Core-Sign-Definite Resolution

**Lemma 2.1 (Uniform Sturm Comparison Lower Bound for $w_{\mu,1}$).**
*For every $\mu \in \mathcal{P}$ and every $r \in [0, 1]$,*
$$
w_{\mu,1}(r) \ge \frac{5}{18} \qquad \left(\text{and in fact } w_{\mu,1}(r) \ge \frac{191}{675} > 0.2829\right).
$$

*Proof.* The ground state $u_{\mu,1}(r) = r w_{\mu,1}(r)$ is positive on $(0,\infty)$ and solves
$$
u_{\mu,1}'' = \big(V_\mu(r) - E_1(\mu)\big) u_{\mu,1}, \qquad u_{\mu,1}(0) = 0,\ u_{\mu,1}'(0) = 1.
$$
Since $V_\mu(r) \ge -2/r$ and $E_1(\mu) \le -1 + B_1 = -1 + 4/5 = -1/5 < 0$, we have $V_\mu(r) - E_1(\mu) > -2/r$ on $(0, 1]$. Let $u_{\mathrm{low}}(r) = r w_{\mathrm{low}}(r)$ be the regular solution of $u_{\mathrm{low}}'' = -\frac{2}{r} u_{\mathrm{low}}$ with $u_{\mathrm{low}}(0)=0$, $u_{\mathrm{low}}'(0)=1$, given explicitly by the power series
$$
w_{\mathrm{low}}(r) = \sum_{k=0}^\infty \frac{(-2r)^k}{k!(k+1)!} = 1 - r + \frac{r^2}{3} - \frac{r^3}{18} + \frac{r^4}{180} - \frac{r^5}{2700} + \cdots
$$
For $r \in [0, 1]$ and $k \ge 1$, the term magnitude ratio is $\frac{2r}{(k+1)(k+2)} \le \frac{1}{3} < 1$, so the series is alternating with strictly decreasing magnitudes from $k=1$ onward. Hence for all $r \in [0, 1]$,
$$
w_{\mathrm{low}}(r) \ge p_3(r) := 1 - r + \frac{r^2}{3} - \frac{r^3}{18}.
$$
Since $p_3'(r) = -1 + \frac{2}{3} r - \frac{1}{6} r^2 = -\frac{(r-2)^2 + 2}{6} \le -\frac{1}{3} < 0$ on $[0, 1]$, $p_3$ is strictly decreasing on $[0, 1]$, so $w_{\mathrm{low}}(r) \ge p_3(1) = \frac{5}{18} > 0$ (and similarly $p_5(r) \ge p_5(1) = \frac{191}{675}$). In particular $u_{\mathrm{low}}(r) > 0$ on $(0, 1]$.

By the Wronskian identity on $(0, 1]$,
$$
\big(u_{\mu,1}' u_{\mathrm{low}} - u_{\mu,1} u_{\mathrm{low}}'\big)' = \left(V_\mu(r) - E_1(\mu) + \frac{2}{r}\right) u_{\mu,1}(r) u_{\mathrm{low}}(r) \ge 0,
$$
and the Wronskian vanishes at $r = 0$. Therefore $(u_{\mu,1}/u_{\mathrm{low}})' \ge 0$ on $(0, 1]$, whence
$$
w_{\mu,1}(r) \ge w_{\mathrm{low}}(r) \ge \frac{5}{18} \qquad \text{for all } r \in [0, 1]. \qquad \square
$$

**Theorem 2 (Exact $n=1$ Core Bound and Core-Sign-Definite Resolution).**
*Under the hypotheses of Theorem 1:*
1. *(Exact $n=1$ core integral bound)* *For every $\epsilon \in (0, 1/2]$,*
   $$
   \left|\int_0^b r w_{\mu,1}(r) w_{\nu,1}(r) H(r)\,dr\right| \le C_3 \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-2 + \frac{2}{3}\epsilon}.
   $$
2. *(Near-sharp global resolution for core-sign-definite pairs)* *If $H(r)$ does not change sign on $(0, b)$ (i.e., $H \ge 0$ on $(0, b)$ or $H \le 0$ on $(0, b)$), then*
   $$
   W(\mu, \nu) \le C \frac{\exp\big(c (\log N)^{2/3}\big)}{N}.
   $$

*Proof.*
(1) From the exact $n=1$ eigenvalue identity $\int_0^1 r^2 h(r) w_{\mu,1}(r) w_{\nu,1}(r)\,dr = (\Delta E_1)\langle u_{\mu,1}, u_{\nu,1}\rangle$, with $|\Delta E_1| \le 2 M \varepsilon$ and $\langle u_{\mu,1}, u_{\nu,1}\rangle \le C$, splitting $[0,1] = [0,b] \cup [b,1]$ gives
$$
\left|\int_0^b r w_{\mu,1} w_{\nu,1} H(r)\,dr\right|
\le \int_b^1 r w_{\mu,1} w_{\nu,1} |H(r)|\,dr + C M \varepsilon
\le \frac{C'}{b^\epsilon} \int_b^1 r^{1+\epsilon} |H(r)|\,dr + C M \varepsilon.
$$
Applying Theorem 1(1) and $b^{-\epsilon} \asymp K^{\frac{2}{3}\epsilon}$ yields Part (1).

(2) If $H$ has constant sign on $(0, b)$, then by Lemma 2.1, $w_{\mu,1}(r) w_{\nu,1}(r) \ge (5/18)^2 = 25/324$, so Part (1) implies
$$
\int_0^b r |H(r)|\,dr \le \frac{324}{25} C_3 \frac{e^{10/\epsilon^2}}{\epsilon^5} K^{-2 + \frac{2}{3}\epsilon}.
$$
Combining with Theorem 1(1) on $[b, 1]$ (where $r \le b^{-\epsilon} r^{1+\epsilon}$) gives $\int_0^1 r |H(r)|\,dr \le C_4 \epsilon^{-5} e^{10/\epsilon^2} K^{-2 + \frac{2}{3}\epsilon}$. Now for any $\delta \in (0, 1)$:
- On $[0, \delta]$: $\int_0^\delta |\sigma([0,r])|\,dr \le \delta$.
- On $[\delta, 1]$: $\int_\delta^1 |H(r)|\,dr \le \delta^{-1} \int_0^1 r|H(r)|\,dr$, and by forward differencing with step $\delta$,
  $$
  \int_\delta^1 r|H'(r)|\,dr \le \frac{2}{\delta} \int_0^1 r|H(r)|\,dr + \delta \int_{[0,1]} s\,d|H''|(s) \le \frac{2}{\delta} \int_0^1 r|H(r)|\,dr + 4\delta.
  $$
Choosing $\delta = K^{-1 + \frac{1}{3}\epsilon}$ and then $\epsilon = (30/\log K)^{1/3}$ yields $W(\mu,\nu) \le C \exp(c(\log N)^{2/3}) / N$. $\square$

---

## 4. Theorem 3: Exact Barrier for the Point-Coulomb Energy Substitution

Why does the proposer's $E_n \mapsto -1/n^2$ substitution stall at $b \asymp K^{-2/3}$? The following elementary theorem proves that the $K^{-2/3}$ blind spot is **mathematically sharp** for any linear polynomial test using only the substituted moment bounds $|\int_0^1 z^{2n-3} g(z)\,dz| \le C B_n + e^{-3L/4}$ ($2 \le n \le K$).

**Theorem 3 (Point-Coulomb Substitution Barrier).**
1. *(Primal polynomial barrier)* *For every integer $K \ge 8$ and every odd polynomial $p(z) = \sum_{n=2}^K c_n z^{2n-3}$ satisfying $\|p\|_{L^\infty[-1,1]} \le 1$ and $\sum_{n=2}^K |c_n| B_n \le 1$, we have, for all $|z| \le \frac{1}{12} K^{-2/3}$,*
   $$
   |p(z)| \le \theta(K) := 590 K^{-2/3} + \frac{8}{3} K \cdot 2^{-(2\lfloor K^{1/3}\rfloor - 1)}.
   $$
   *In particular, $\theta(K) < 1/2$ for all $K \ge 36^3 = 46656$ and $\theta(K) = O(K^{-2/3}) \to 0$.*
2. *(Dual measure witness)* *For every $K \ge 46656$ and every $z_0 \in (0, \frac{1}{12} K^{-2/3}]$, there exists a signed Borel measure $\eta$ on $[0, 1]$ satisfying*
   $$
   \|\eta\|_{\mathrm{TV}} \le 1, \qquad \left|\int_0^1 z^{2n-3}\,d\eta(z)\right| \le B_n \quad (2 \le n \le K), \qquad \eta(\{z_0\}) \ge \frac{1 - \theta(K)}{1 + \theta(K)} > \frac{1}{3}.
   $$

### Proof of Theorem 3

(1) Let $m = \lfloor K^{1/3} \rfloor \ge 2$ and $|z| \le \frac{1}{12} K^{-2/3}$. Split $p(z) = \sum_{n=2}^m c_n z^{2n-3} + \sum_{n=m+1}^K c_n z^{2n-3}$.

*Low-order sum ($2 \le n \le m$):* Since $(2n)! \le (2n)^{2n}$, we have $I_n = (2n)!(n/2)^{2n+1} \le \frac{n}{2} n^{4n}$, hence
$$
B_n = \frac{3}{5 n(2n+1) I_n} \ge \frac{6}{5 n^2 (2n+1) n^{4n}}.
$$
From $\sum_{n=2}^K |c_n| B_n \le 1$, each $|c_n| \le 1/B_n \le \frac{5}{6} n^2 (2n+1) n^{4n}$. For $2 \le n \le m$, we have $n^2 |z| \le m^2 \cdot \frac{1}{12} K^{-2/3} \le \frac{1}{12}$, so
$$
|c_n| |z|^{2n-3} \le \frac{5}{6} (2n+1) n^{10} |z| (n^2 |z|)^{2n-4} \le \frac{5}{6} (2n+1) n^{10} 12^{-(2n-4)} \cdot \frac{1}{12} K^{-2/3}.
$$
Summing over $n \ge 2$ (certified in exact rational arithmetic in `verify_certificate.py`) yields $\sum_{n=2}^m |c_n| |z|^{2n-3} < 590 K^{-2/3}$.

*High-order sum ($m+1 \le n \le K$):* The polynomial $p$ is odd and has degree at most $2K-3$. Expand it as $p(z) = \sum_{k=1}^{2K-3} a_k T_k(z)$ in Chebyshev polynomials $T_k(z) = \frac{1}{2}((z+\sqrt{z^2-1})^k + (z-\sqrt{z^2-1})^k)$. By parity, $a_k = 0$ for every even $k$, so at most the $K-1$ odd indices $k = 1, 3, \dots, 2K-3$ occur. By cosine orthogonality, $|a_k| \le 2$. For any $\rho > 0$ and $|z| = \rho$,
$$
|z \pm \sqrt{z^2 - 1}| \le \rho + \sqrt{1 + \rho^2} \le 1 + \rho + \frac{\rho^2}{2} \le e^\rho,
$$
so $\max_{|z|=\rho} |T_k(z)| \le e^{k\rho} \le e^{2K\rho}$ for $k \le 2K-3$, and $\max_{|z|=\rho} |p(z)| \le 2 K e^{2K\rho}$. By Cauchy's integral formula at $\rho = j/(2K)$ ($j = 2n-3$),
$$
|c_n| \le \rho^{-j} \, 2K e^{2K\rho} = 2 K \left(\frac{2 e K}{j}\right)^j.
$$
For $K \ge 8$ and $m = \lfloor K^{1/3} \rfloor$, we have $2m - 1 \ge K^{1/3}$ (verified directly for $8 \le K \le 26$ and algebraically via $2m - 1 > 2 K^{1/3} - 3 \ge K^{1/3}$ for $K \ge 27$). Thus for every $j = 2n - 3 \ge 2m - 1$ and $|z| \le \frac{1}{12} K^{-2/3} = \frac{1}{12} \frac{K^{1/3}}{K} \le \frac{1}{12} \frac{j}{K}$, the product of the two factors satisfies $\frac{2eK}{j}|z| \le \frac{2e}{12} = \frac{e}{6}$, hence
$$
|c_n| |z|^j \le 2 K \left(\frac{e}{6}\right)^j \le 2 K \cdot 2^{-j}
$$
since $e < 68/25 < 3$. Summing over odd $j \ge 2m - 1$ gives $\sum_{n=m+1}^K |c_n| |z|^{2n-3} \le \frac{8}{3} K \cdot 2^{-(2m-1)}$. Adding both sums proves Part (1).

(2) Consider the subspace $V = \operatorname{span}\{z^{2n-3} : 2 \le n \le K\} \subset C([0,1])$ equipped with the norm $\|p\|_* := \max\{\|p\|_{L^\infty[0,1]},\ \sum_{n=2}^K |c_n| B_n\}$ (noting that $\|p\|_{L^\infty[-1,1]} = \|p\|_{L^\infty[0,1]}$ for odd polynomials). By Part (1), the linear functional $\ell(p) = p(z_0)$ has dual norm $\|\ell\|_* \le \theta(K)$. Embedding $V \hookrightarrow C([0,1]) \oplus_\infty \ell^1(\{2,\dots,K\}; B_n)$ via $p \mapsto (p, (c_n))$ and applying the Hahn–Banach theorem gives a signed Borel measure $\nu$ on $[0,1]$ and scalars $(\beta_n)_{n=2}^K$ with $\|\nu\|_{\mathrm{TV}} + \max_n |\beta_n|/B_n \le \theta(K)$ such that
$$
p(z_0) = \int_0^1 p(z)\,d\nu(z) + \sum_{n=2}^K \beta_n c_n \qquad \forall p \in V.
$$
Setting $\eta := \frac{1}{1+\theta(K)}(\delta_{z_0} - \nu)$ gives $\|\eta\|_{\mathrm{TV}} \le 1$, $|\int_0^1 z^{2n-3}\,d\eta(z)| = \frac{|\beta_n|}{1+\theta(K)} \le \frac{\theta(K)}{1+\theta(K)} B_n \le B_n$, and $\eta(\{z_0\}) \ge \frac{1-\theta(K)}{1+\theta(K)}$. $\square$

---

## 5. Theorem 4: Exact $\delta_n$-Series Expansion and Conditional Back-Substitution

Theorem 3 shows that breaking $N^{-2/3}$ requires working with the **exact** energy-dependent basis $w_\mu(r; E_n(\mu)) w_\nu(r; E_n(\nu))$ rather than dropping $\delta_n(\mu) = E_n(\mu) + 1/n^2$ as unstructured noise. Parts (1) and (2) give the analytic expansion and the perturbed moment system in this basis. Part (3) is a separate conditional lemma about abstract triangular matrices.

**Theorem 4 (Exact $\delta_n$-Series, Perturbed Moment System, and Conditional Upper-Triangular Back-Substitution).**
1. *(Exact power series in $\delta_n$)* *For every $\mu \in \mathcal{P}$, define recursively the multiplicative-convolution measure families $P_r^{\mu,(k)}$ on $(0, 1]$ ($k \ge 0$) by $P_r^{\mu,(0)} = P_r^\mu$ and, for $k \ge 1$,*
   $$
   P_r^{\mu,(k)} = \int_0^r dt \int_0^1 du\, t\, \delta_u * P_{tu}^{\mu,(k-1)} + \int_0^r dt \int_0^1 du\, \delta_u * \big[t V_\mu(tu)\delta_1 + t J\big] * P_{tu}^{\mu,(k)}.
   $$
   *Then for every $a > 0$, $r \in [0, 1]$, and $k \ge 0$,*
   $$
   \|P_r^{\mu,(k)}\|_a \le \frac{r^{2k}}{2^k k! \prod_{j=1}^k (a + 2j - 1)} e^{C_a r} \le \frac{r^{2k}}{(a+1)^k 2^k k!} e^{C_a r},
   $$
   *and the $2n$-th moments $w_{\mu,n}^{(k)}(r) := \int_0^1 y^{2n}\,dP_r^{\mu,(k)}(y)$ give the entire convergent series*
   $$
   w_\mu(r; -1/n^2 + \delta) = \sum_{k=0}^\infty (-\delta)^k w_{\mu,n}^{(k)}(r) \qquad (\forall \delta \in \mathbb{C},\ r \in [0, 1]).
   $$
2. *(Perturbed moment system)* *Setting $A_r^{(k)} = \sum_{i+j=k} P_r^{\mu,(i)} * P_r^{\nu,(j)}$, defining $\mathcal{T}_k F$ by $\int f(z)\,d(\mathcal{T}_k F)(z) = \int_0^1 F(r)\,dr \int_0^1 y^3 f(ry)\,dA_r^{(k)}(y)$, and $\mathcal{S}_k = \mathcal{T}_k \mathcal{T}_0^{-1}$, the exact eigenvalue identity becomes, for all $2 \le n \le K$,*
   $$
   \int_0^1 \big(z^{2n-3} + \psi_n(z)\big) g_0(z)\,dz = \eta_n, \qquad |\eta_n| \le 2 M \varepsilon e^{4n\log n + Cn} + C M \varepsilon,
   $$
   *where $\psi_n(z) = \sum_{k=1}^\infty (-\delta_n(\mu))^k (\mathcal{S}_k^* z^{2n-3})(z)$.*
3. *(Conditional lemma: sub-exponential upper-triangular back-substitution)* *Let $K \ge 2$ and $m_1$ be integers and let $C_1, C_2 \ge 0$. Suppose $M = (M_{n,j})_{2 \le n,j \le K}$ is a strictly upper-triangular matrix ($M_{n,j} = 0$ for $j \le n$ and for $n > m_1$) satisfying $|M_{n,j}| \le C_1 B_n (C_2 K / j)^{2j}$ for $2 \le n \le m_1$ and $j > n$. Then for every vector $c = (c_n)_{n=2}^K$ with $|c_n| \le (C_2 K / n)^{2n}$, the back-substituted vector $\tilde{c} = (I + M)^{-T} c$ satisfies*
   $$
   |\tilde{c}_j| \le \exp\big(C_3 K^{2/3}\big) \left(\frac{C_2 K}{j}\right)^{2j} \qquad (2 \le j \le K),
   $$
   *where $C_3$ depends only on $C_1, C_2$. Thus, under these assumptions on $M$, the amplification $\exp(O(K^{2/3}))$ is strictly sub-exponential in $K$.*

*Part (3) is not derived from part (2). We do not construct a matrix $M$ satisfying these hypotheses for the perturbed functions $z^{2n-3}+\psi_n(z)$ of part (2), and we make no claim that solving the perturbed moment system of part (2) has sub-exponential amplification.*

### Proof of Theorem 4

(1) We prove the weighted-norm bound by induction on $k$. The base case $k = 0$ is $\|P_r^{\mu,(0)}\|_a \le e^{C_a r}$. Assuming the bound for $k - 1$, let $M_k(r) = \sup_{0 \le t \le r} \|P_t^{\mu,(k)}\|_a$. From the defining integral equation,
$$
M_k(r) \le \int_0^r t\,dt \int_0^1 u^a \frac{(tu)^{2k-2}}{2^{k-1}(k-1)! \prod_{j=1}^{k-1}(a+2j-1)} e^{C_a t}\,du + C_a \int_0^r M_k(t)\,dt.
$$
Evaluating $\int_0^1 u^{a+2k-2}\,du = (a+2k-1)^{-1}$ gives $M_k(r) \le \int_0^r A_k t^{2k-1} e^{C_a t}\,dt + C_a \int_0^r M_k(t)\,dt$ with $A_k = \big[2^{k-1}(k-1)!\prod_{j=1}^k(a+2j-1)\big]^{-1}$. By Gronwall's inequality,
$$
M_k(r) \le e^{C_a r} \int_0^r e^{-C_a t} \big(A_k t^{2k-1} e^{C_a t}\big)\,dt = A_k \frac{r^{2k}}{2k} e^{C_a r} = \frac{r^{2k}}{2^k k! \prod_{j=1}^k (a+2j-1)} e^{C_a r}.
$$
Taking $2n$-th moments and setting $s = tu$ verifies that $\sum_{k=0}^\infty (-\delta)^k w_{\mu,n}^{(k)}(r)$ satisfies the Volterra integral equation for $w_\mu(r; -1/n^2 + \delta)$; uniqueness of the Volterra solution yields the identity.

(2) Replacing $E_n(\nu)$ by $E_n(\mu)$ in $w_\nu(r; E_n(\nu))$ incurs an error of at most $C|E_n(\mu) - E_n(\nu)| \le 2 C M \varepsilon$ (not $B_n$). Substituting the product series into $\int_0^1 r^{2n} h w_{\mu,n} w_{\nu,n}\,dr = (\Delta E_n)\langle u_{\mu,n}, u_{\nu,n}\rangle$ and writing $F = \mathcal{T}_0^{-1} g_0$ (valid on $L^1([0,1], e^{\lambda r} dr)$ by Lemma 1.3 at $b \to 0^+$) yields Part (2).

(3) Since $M$ is strictly upper triangular and supported on rows $n \le m_1$, $(I + M)^{-T} c = \sum_{r=0}^{m_1} (-M^T)^r c$. Expanding along strictly increasing chains $2 \le n_1 < n_2 < \cdots < n_r < j$ (with $n_i \le m_1$ for all $i$):
$$
|c_{n_1}| \prod_{i=1}^{r-1} |M_{n_i, n_{i+1}}| \cdot |M_{n_r, j}|
\le C_1^r \left(\frac{C_2 K}{j}\right)^{2j} \prod_{i=1}^r \left[B_{n_i} \left(\frac{C_2 K}{n_i}\right)^{2 n_i}\right].
$$
We first bound $B_n$. Since $\exp(2n) = \sum_{k \ge 0} (2n)^k/k! \ge (2n)^{2n}/(2n)!$, we have $(2n)! \ge (2n/e)^{2n}$, and therefore
$$
I_n = (2n)! \left(\frac n2\right)^{2n+1} \ge \frac n2 \left(\frac{n^2}{e}\right)^{2n},
\qquad
B_n \le \frac{6}{5n^2(2n+1)}\left(\frac{e}{n^2}\right)^{2n} \le \left(\frac{e}{n^2}\right)^{2n}.
$$
Set $C_0 := \max\left(1,\ 3\max(1,C_1)\,C_2\right) \ge 1$. Since $\max(1,C_1)^{2n} \ge C_1$ and $e<3$, each factor satisfies
$$
C_1 B_n \left(\frac{C_2 K}{n}\right)^{2n}
\le C_1 \left(\frac{e C_2 K}{n^3}\right)^{2n}
\le \left(\frac{C_0 K}{n^3}\right)^{2n}.
$$
(The earlier bound $B_n \le C'(e/(2n^2))^{2n}$ is false for every constant $C'$; a proof is recorded at the end of this section.) Summing over all subsets $\{n_1, \dots, n_r\} \subset \{2, \dots, \min(m_1,K)\}$ and writing $u_n := (C_0 K/n^3)^{2n}$, we obtain
$$
|\tilde{c}_j| \le \left(\frac{C_2 K}{j}\right)^{2j} \prod_{n=2}^{K} \left(1 + u_n\right).
$$
Let $t := (C_0 K)^{1/3} \ge 1$, so that $u_n = (t/n)^{6n}$. We split the logarithm of the product into three ranges.

*Range $n \le t$.* Setting $x = n/t \in (0,1]$, we have $\log u_n = 2n\log(C_0K/n^3) = 6t\, x\log(1/x) \le \frac{6}{e}t$. Since $1+u_n \le 2\max(1,u_n)$,
$$
\log(1+u_n) \le \log 2 + \frac{6}{e}t.
$$
There are at most $t$ such integers, so their total contribution is at most $t\log 2 + \frac{6}{e}t^2$.

*Range $t < n \le 2t$.* Here $0 < u_n < 1$, so $\log(1+u_n) < \log 2$. There are at most $t+1$ such integers, because $\lfloor 2t\rfloor - \lfloor t\rfloor < 2t - (t-1) = t+1$. Their total contribution is at most $(t+1)\log 2$.

*Range $n > 2t$.* Here $t/n < 1/2$, so $u_n < 2^{-6n} = 64^{-n}$. Since $\log(1+u_n) \le u_n$,
$$
\sum_{2t < n \le K} \log(1+u_n) \le \sum_{n \ge 1} 64^{-n} = \frac{1}{63}.
$$

Combining the three ranges and using $t \ge 1$,
$$
\log \prod_{n=2}^{K}(1+u_n)
\le \frac{6}{e}t^2 + (2t+1)\log 2 + \frac{1}{63}
< 6t^2 = 6\,C_0^{2/3} K^{2/3}.
$$
Hence the claim holds with $C_3 = 6\,C_0^{2/3}$. $\square$

*Remark (the superseded bound for $B_n$).* Define $R_n := B_n \big/ \bigl(e/(2n^2)\bigr)^{2n}$ for $n \ge 1$. Directly from the definition,
$$
\frac{B_{n+1}}{B_n} = \frac{2n}{(2n+3)(n+1)^4}\left(\frac{n}{n+1}\right)^{2n+1},
$$
and $\bigl[(2(n+1)^2/e)^{2n+2}\bigr]\big/\bigl[(2n^2/e)^{2n}\bigr] = 4(n+1)^4 e^{-2}\bigl((n+1)/n\bigr)^{4n}$, so
$$
\frac{R_{n+1}}{R_n} = \frac{8n}{e^2(2n+3)}\left(1+\frac1n\right)^{2n-1}.
$$
Since $1-x \le e^{-x}$ with $x=1/(n+1)$, we have $(1+1/n)^{n+1}\ge e$, and therefore
$$
\frac{R_{n+1}}{R_n} \ge \frac{8n}{2n+3}\left(\frac{n}{n+1}\right)^3.
$$
The right-hand side is increasing in $n$ and equals $3456/1715 > 2$ at $n=6$. Thus $R_n \ge 2^{n-6}R_6 \to \infty$, and no constant $C'$ satisfies $B_n \le C'(e/(2n^2))^{2n}$ for all $n$.

---

## 6. What Remains Open

The global conjecture $\omega(\varepsilon) \le C / N$ over all $\mu,\nu \in \mathcal{P}$ remains open, and is localized by Theorems 1–3:
1. By Theorem 1, the outer transport distance on $[b, 1]$ ($b \asymp N^{-2/3}$) is already $O(\exp(c(\log N)^{2/3}) / N)$, and on every fixed $[r_0, 1]$ it is $O(1/N)$.
2. By Theorem 2, any violation of the near-sharp rate must have $H(r)$ changing sign inside the shrinking core $(0, b)$.
3. By Theorem 3, the point-Coulomb substitution $E_n \mapsto -1/n^2$ cannot resolve $(0, b)$ below $c_0 K^{-2/3}$.
4. Theorem 4(1)–(2) gives the exact series and the perturbed moment system. It remains open whether this system can be reduced to a triangular matrix satisfying the hypotheses of the conditional lemma in Theorem 4(3), or admits sub-exponential amplification $\exp(O(K^{2/3}))$ by another argument. For arbitrary measures with shells, controlling the $C^{2,1}$ regularity of $\psi_n$ at shell kinks without polynomial-approximation loss also remains open.
