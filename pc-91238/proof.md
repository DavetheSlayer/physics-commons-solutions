# Partial Progress on PC-91238: Global Sign Classification of $L(K)$ and Uniform Strict Ordering of Frenkel-Kontorova Locking Widths for All $K \ge 17$

## 1. Problem Setup and Summary of Results

We study Physics Commons problem **PC-91238** (#11038), posed by Xinglang Zhang and Zhiqing Cui: for the sinusoidal Frenkel-Kontorova (FK) chain with substrate period $1$, spring stiffness $1$, $\tau = 2\pi$, and coupling $K \ge 4$, the minimum mean energy per atom at reduced rational winding $\rho = p/q \in (0, 1/2)$ is
$$
\beta_K(p/q) = \min_{x_{i+q} = x_i + p} \frac{1}{q} \sum_{i=0}^{q-1} \left[\frac{1}{2}(x_{i+1} - x_i)^2 + \frac{K}{4\pi^2}(1 - \cos(2\pi x_i))\right].
$$
Extending $\beta_K$ continuously to $(0, 1/2)$, its positive tensile-stress locking width is
$$
W_{p/q}(K) = \beta'_{K,+}(p/q) - \beta'_{K,-}(p/q),
$$
and the single-defect half-winding test functional is
$$
L(K) = \liminf_{m \to \infty} \log \frac{W_{3m/(6m+1)}(K)}{W_{(3m-1)/(6m+1)}(K)}.
$$
Zhang and Cui (supporting analysis at commit `0eeeec02012fbd645c1d405fd328c6352671284c`, §§3-18) established:
1. The exact positive response representation
   $$
   W_{p/q}(K) = \sum_{\ell \ge 1} d \int_0^1 \int_0^1 I_d(u, v) \, du \, dv, \qquad I_d = V_0 V_d G_{0d}, \qquad d = \ell q,
   $$
   where $V_i = K \cos(\tau y_i)$, $D_i = 2 + V_i$, $G = H^{-1}$ with $(Hw)_i = D_i w_i - w_{i-1} - w_{i+1}$, and $G_{0d} = \left(\prod_{i=0}^{d-1} R_i\right) / (D_d - R_{d-1} - S_{d+1})$ for the half-line continued fractions $R_i = (D_i - R_{i-1})^{-1}$, $S_i = (D_i - S_{i+1})^{-1}$.
2. The liminf is a true limit $L(K) = -2\mathcal{D}(K)$, where $\mathcal{D}(K) = \sum_{i \in \mathbb{Z}} (f_i(b^*) - f_\infty)$ is the excess log-response ($f_i = \log R_i$) of a single double-zero defect $b^*_0 = 0$, $b^*_i = (-1)^{i+1}$ ($i > 0$), $b^*_{-i} = -b^*_i$ in the alternating chain $b^\infty_i = (-1)^i$.
3. $L(4.07703007124) < 0 < L(4.07703007125)$ (so $L$ has at least one zero in that interval, with no uniqueness or monotonicity claimed), and uniform strict ordering $W_{p/q}(K) < W_{r/q}(K)$ for all coprime pairs $0 < p < r < q/2$ at $K \ge 54$.

Building on these results of Zhang and Cui, we present three theorems, backed by a standalone, zero-float, pure-stdlib exact rational and dyadic-interval verifier (`verify_certificate.py`, 193 positive certificates + 10/10 adversarial negative controls):

- **Theorem 1 (Global Sign Classification and Unique Zero of $L(K)$ on $[4, \infty)$).** The function $L(K) = -2\mathcal{D}(K)$ is continuously differentiable on $[4, \infty)$, strictly increasing on $[4, 4.1]$ with $L'(K) \ge 0.06041508 > 0$, strictly positive on $[4.1, \infty)$, and has a **unique zero**
  $$
  K_* \in (4.07703007124, \, 4.07703007125)
  $$
  in $[4, \infty)$. Consequently, for all $K \ge 4$,
  $$
  L(K) \ge 0 \iff K \ge K_*.
  $$
- **Theorem 2 (Sharpened Purely Analytic Strong-Pinning Ordering for $K \ge 34$).** For every real $K \ge 34$ and every integer triple $0 < p < r < q/2$ with $\gcd(p, q) = \gcd(r, q) = 1$, we have $\Xi(r/q; \ell, u, v) > \Xi(p/q; \ell, u, v)$ pointwise for all $\ell \ge 1$ and $(u, v) \in [0, 1]^2$, and hence $W_{p/q}(K) < W_{r/q}(K)$. This sharpens the purely analytic strong-pinning threshold from $K \ge 54$ to $K \ge 34$ via exact quartic-order ($[z^4]$) cancellation and a tightened analytic disk $|z| \le 1/12$.
- **Theorem 3 (Uniform Strict Ordering for All $K \ge 17$).** Combining an $R_{\max}$ Green-decay discrete maximum principle on radius-$s$ Farey slopes with a bilinear Mixed-Derivative Superposition Lemma for endpoint corrections valid uniformly for all $d = \ell q \ge 5$, we prove $\Xi(r/q; \ell, u, v) > \Xi(p/q; \ell, u, v)$ pointwise for all $K \in [17, 34]$. Using the corrected tail formula and combining with Theorem 2, this gives
  $$
  W_{p/q}(K) < W_{r/q}(K)
  $$
  for all coprime $0 < p < r < q/2$ and all **$K \ge 17$**, eliminating **74.1%** of the open coupling gap $[K_*, 54)$ (from length $49.92$ down to $[K_*, 17)$ of length $12.92$).

**What remains open.** The implication $L(K) \ge 0 \implies W_{p/q}(K) < W_{r/q}(K)$ remains open on the finite interval $K \in [K_*, 17)$, including at the unique zero $K = K_*$.

---

## 2. Preliminaries: Invariant Box and $R_{\max}$ Green-Decay Maximum Principle

Throughout, an *admissible edge sequence* is a real sequence $e = (e_i)_{i \in \mathbb{Z}}$ with $e_i \ge 0$ and $e_i + e_{i+1} \le 1$ for all $i$, with second differences $b_i = e_i - e_{i-1} \in [-1, 1]$. For $K \ge 4$, Zhang-Cui (§§4-5) proved that the stationarity equation
$$
F(y_i) - y_{i-1} - y_{i+1} = b_i, \qquad F(t) = 2t + \frac{K}{\tau}\sin(\tau t),
$$
admits a unique bounded solution in the invariant box $|y_i| \le y_{\max}(K) := \frac{1.2}{K + 2} \le \frac{1}{5}$.

### Lemma 2.1 ($R_{\max}$ Green-Decay Maximum Principle)
Fix $K \ge K_a \ge 4$, and set
$$
y_{\max} = \frac{6}{5(K_a + 2)}, \qquad D_{\min} = 2 + K_a \cos(\tau y_{\max}) > 3, \qquad R_{\max} = \frac{2}{D_{\min} + \sqrt{D_{\min}^2 - 4}} \in (0, 2/5).
$$
Let $H$ be the Jacobi operator $(Hw)_i = D_i w_i - w_{i-1} - w_{i+1}$ with $D_i \ge D_{\min}$ for all $i$, and let $H_{\min}$ be the constant-coefficient operator with diagonal $D_{\min}$. Then:
1. $0 < (H^{-1})_{ij} \le (H_{\min}^{-1})_{ij} = G_0 R_{\max}^{|i-j|}$ for all $i, j \in \mathbb{Z}$, where $G_0 = (D_{\min}^2 - 4)^{-1/2}$.
2. If $y$ and $\tilde{y}$ are box solutions for two admissible words $b, \tilde{b}$ that agree on an interval $[L+1, R-1]$ (with $L < R$), then for every $j \in [L+1, R-1]$,
   $$
   |y_j - \tilde{y}_j| \le (2 y_{\max}) \left(R_{\max}^{j - L} + R_{\max}^{R - j}\right).
   $$
   If instead $y$ solves the open-boundary equation on $[L+1, R-1]$ with $y_L = y_R = 0$ while $\tilde{y}$ is any box solution agreeing in $b$ on $[L+1, R-1]$, the factor $2 y_{\max}$ improves to $y_{\max}$.
3. For any two admissible words agreeing on $[i - r, i + r]$ ($r \ge 0$) and $K \in [K_a, K_b]$, the log-responses $f_i = \log R_i$ satisfy
   $$
   |f_i(b) - f_i(\tilde{b})| \le C_{\mathrm{loc}} R_{\max}^{r+1}, \qquad C_{\mathrm{loc}} := 2 y_{\max} R_{\max} K_b \tau \sin(\tau y_{\max}) \left(\frac{1}{1 - R_{\max}^3} + \frac{1}{1 - R_{\max}} + \frac{R_{\max}}{1 - R_{\max}^2}\right).
   $$

**Proof.**
(1) Write $H = D - S - S^{-1}$. Since $D_i \ge D_{\min} > 2$, the diagonal Neumann series $H^{-1} = \sum_{m \ge 0} D^{-1} ((S + S^{-1}) D^{-1})^m$ converges entrywise with nonnegative terms, each dominated by replacing $D_i$ with $D_{\min}$. The identity $(H_{\min}^{-1})_{ij} = G_0 R_{\max}^{|i-j|}$ holds because $R_{\max} + R_{\max}^{-1} = D_{\min}$ and $R_{\max}^{-1} - R_{\max} = \sqrt{D_{\min}^2 - 4} = G_0^{-1}$.

(2) By the mean value theorem, $F(y_j) - F(\tilde{y}_j) = \bar{D}_j (y_j - \tilde{y}_j)$ with $\bar{D}_j = 2 + K \cos(\tau \xi_j) \ge D_{\min}$. Thus $\bar{D}_j (y_j - \tilde{y}_j) - (y_{j-1} - \tilde{y}_{j-1}) - (y_{j+1} - \tilde{y}_{j+1}) = 0$ on $[L+1, R-1]$. The barrier $u_j = M (R_{\max}^{j-L} + R_{\max}^{R-j})$ satisfies $D_{\min} u_j - u_{j-1} - u_{j+1} = 0$ and $u_L, u_R \ge M$. Taking $M = 2 y_{\max}$ (or $M = y_{\max}$ when $y_L = y_R = 0$), the discrete maximum principle on $[L, R]$ gives $|y_j - \tilde{y}_j| \le u_j$.

(3) Since $D_j = 2 + K \cos(\tau y_j)$ and $|\sin(\tau \xi)| \le \sin(\tau y_{\max})$ on $[-y_{\max}, y_{\max}] \subset [-\frac{1}{4}, \frac{1}{4}]$, we have $|D_j - \tilde{D}_j| \le K_b \tau \sin(\tau y_{\max}) |y_j - \tilde{y}_j|$. For $f_j = -\log(D_j - R_{j-1})$, the mean value theorem on $R_{j-1} \in [0, R_{\max}]$ and $D_j - R_{j-1} \ge D_{\min} - R_{\max} = R_{\max}^{-1}$ yields
$$
|f_j - \tilde{f}_j| \le R_{\max} |D_j - \tilde{D}_j| + R_{\max}^2 |f_{j-1} - \tilde{f}_{j-1}|.
$$
Unrolling from $j = i$ to $-\infty$ gives $|f_i - \tilde{f}_i| \le \sum_{m \ge 0} R_{\max}^{2m + 1} |D_{i-m} - \tilde{D}_{i-m}|$. Splitting $0 \le m \le r$ (using (2) with $L = i - r - 1$, $R = i + r + 1$, so $R_{\max}^{2m}(R_{\max}^{r+1+m} + R_{\max}^{r+1-m}) = R_{\max}^{r+1+3m} + R_{\max}^{r+1+m}$) and $m \ge r+1$ (using $|y_{i-m} - \tilde{y}_{i-m}| \le 2 y_{\max}$) yields the stated bound. $\square$

*Remark.* Lemma 2.1 improves the decay rate from Zhang-Cui's uniform $\lambda = 2/3$ to $R_{\max}(K) \approx 1/K$ (e.g., $R_{\max}(4) \approx 0.348$, $R_{\max}(17) \approx 0.057$).

---

## 3. Proof of Theorem 1 (Global Sign Classification and Unique Zero of $L(K)$)

### Step 1: Differentiability and Implicit Derivative Formula
Fix $K \in [K_a, K_b] \subset [4, \infty)$. For any admissible word $b$, the stationarity map $\mathcal{F}(y, K)_i = F_K(y_i) - y_{i-1} - y_{i+1} - b_i$ is $C^\infty$ on $\ell^\infty(\mathbb{Z}) \times [4, \infty)$ with invertible Jacobian $\partial_y \mathcal{F} = H$ ($\|H^{-1}\|_{\infty \to \infty} \le (D_{\min} - 2)^{-1}$). By the implicit function theorem, $y(K)$ is $C^1$ in $K$ with
$$
(H \, \partial_K y)_i = -\frac{\sin(\tau y_i)}{\tau}, \qquad \partial_K D_i = \cos(\tau y_i) - K \tau \sin(\tau y_i) \, \partial_K y_i,
$$
and the half-line log-response satisfies the contracting linear recursion
$$
\partial_K f_i = -R_i \, \partial_K D_i + R_i R_{i-1} \, \partial_K f_{i-1}, \qquad |\partial_K f_i| \le M_{df} := \frac{R_{\max} M_{dD}}{1 - R_{\max}^2},
$$
where $M_{dy} = \frac{\sin(\tau y_{\max})/\tau}{D_{\min} - 2}$ and $M_{dD} = 1 + K_b \tau \sin(\tau y_{\max}) M_{dy}$.

For the alternating chain $b^\infty_i = (-1)^i$, $y_i = (-1)^i y_*$ solves $4 y_* + \frac{K}{\tau}\sin(\tau y_*) = 1$, giving
$$
\partial_K y_* = -\frac{\sin(\tau y_*)/\tau}{4 + K \cos(\tau y_*)}, \qquad \partial_K D_\infty = \cos(\tau y_*) - K \tau \sin(\tau y_*) \partial_K y_*, \qquad \partial_K f_\infty = -\frac{\partial_K D_\infty}{\sqrt{D_\infty^2 - 4}}.
$$

### Step 2: Exponential Localization of $\partial_K f_i$
If two admissible words $b, \tilde{b}$ agree on $[i - r, i + r]$ ($r \ge 1$), subtracting the equations for $\partial_K y$ and $\partial_K \tilde{y}$ gives
$$
H(b)(\partial_K y - \partial_K \tilde{y})_j = -(D_j - \tilde{D}_j) \partial_K \tilde{y}_j - \frac{\sin(\tau y_j) - \sin(\tau \tilde{y}_j)}{\tau},
$$
so $|H(b)(\partial_K y - \partial_K \tilde{y})_j| \le M_{dD} |y_j - \tilde{y}_j|$. Applying Lemma 2.1(1)-(2) yields, for all $u = k - i \in [-r, r]$,
$$
|\partial_K y_k - \partial_K \tilde{y}_k| \le C_{dy}(r) \left(R_{\max}^{r+1-u} + R_{\max}^{r+1+u}\right),
$$
with $C_{dy}(r) := 2 y_{\max} G_0 M_{dD} \left(2r + 1 + \frac{1}{1 - R_{\max}} + \frac{R_{\max}^2}{1 - R_{\max}^2}\right)$. Substituting this and Lemma 2.1(3) into the recursion for $\partial_K f_i - \partial_K \tilde{f}_i$ yields an explicit bound $|\partial_K f_i - \partial_K \tilde{f}_i| \le (A + B r) R_{\max}^{r+1} + E R_{\max}^{2r}$ with closed-form constants $A, B, E$ (implemented verbatim in `enclose_L_prime` in `verify_certificate.py`). Hence $\sum_{i \in \mathbb{Z}} (\partial_K f_i(b^*) - \partial_K f_\infty)$ converges uniformly on compact $K$-intervals, proving $L \in C^1([4, \infty))$ and $L'(K) = -2 \sum_{i \in \mathbb{Z}} (\partial_K f_i(b^*) - \partial_K f_\infty)$.

### Step 3: Certified Interval Enclosures
Using the $(4J+1)$-periodic defect word on $[-2J, 2J]$ summed over $[-J, J]$ together with the exact residual-contraction theorem ($\max_i |y_i - y_i^{\mathrm{trial}}| \le \max_i |r_i| / (D_{\min} - 2)$, and analogously for $\partial_K y$) and the closed-form tail, periodic-substitution, and initial-condition ($R_{-2J-1} = 0$, $\partial_K f_{-2J-1} = 0$) bounds, `verify_certificate.py` certifies in exact dyadic integer interval arithmetic:
1. **Sign-change bracket** (160-bit precision, $J = 42$):
   $$
   L(4.07703007124) \in [-8.52 \times 10^{-13}, -8.51 \times 10^{-13}] < 0 < [7.56 \times 10^{-13}, 7.57 \times 10^{-13}] \ni L(4.07703007125).
   $$
2. **Strict monotonicity on $[4, 4.1]$** (35 subintervals of width $1/350$, $J = 15$, 80-bit precision):
   $$
   L'(K) \ge 0.06041508 > 0 \qquad \forall K \in [4, 4.1].
   $$
   Therefore $L$ has a **unique zero** $K_* \in (4.07703007124, 4.07703007125)$ on $[4, 4.1]$, with $L(K) < 0$ on $[4, K_*)$ and $L(K) > 0$ on $(K_*, 4.1]$.
3. **Strict positivity on $[4.1, 17]$** (76 subintervals via exact Mean Value Theorem $L(K) \ge L(K_m) - (\sup_I |L'|) \cdot \frac{|I|}{2}$):
   $$
   L(K) \ge 0.00220607 > 0 \qquad \forall K \in [4.1, 17].
   $$
4. **Strict positivity on $[17, \infty)$**: By Theorems 2 and 3 below, for every $K \ge 17$ there is a constant $c_K > 0$ (independent of $m, \ell, u, v$) such that $\Xi(3m/(6m+1); \ell, u, v) - \Xi((3m-1)/(6m+1); \ell, u, v) \ge c_K \ell \ge c_K$, whence $\log(W_{3m/(6m+1)}(K) / W_{(3m-1)/(6m+1)}(K)) \ge c_K$ for all $m \ge 1$, and taking $m \to \infty$ gives $L(K) \ge c_K > 0$.

This completes the proof of Theorem 1. $\square$

---

## 4. Proof of Theorem 2 (Purely Analytic Strong-Pinning Ordering for $K \ge 34$)

Following Zhang-Cui (§13), set $z = 1/(K+2)$, $A_i = z D_i = 1 + (1 - 2z)(\cos(\tau y_i) - 1)$, $P_i = R_i/z$, $Q_i = S_i/z$, $T_d = (A_d - z^2(P_{d-1} + Q_{d+1}))^{-1}$, and
$$
\Xi(p/q; \ell, u, v) = \log\!\left(\frac{I_d}{K^2 z^{d+1}}\right) = \sum_{i=0}^{d-1} \log P_i + \log T_d + \log\cos(\tau y_0) + \log\cos(\tau y_d).
$$
Fix $0 < p < r < q/2$ with $\gcd(p, q) = \gcd(r, q) = 1$ (hence $q \ge 5$), $\ell \ge 1$, $d = \ell q \ge 5$, $\delta = \ell(r - p) \ge 1$, and $(u, v) \in [0, 1]^2$. We sharpen Zhang-Cui (§§14-18) in four exact ways:

### Step 1: Tightened Analytic Disk $|z| \le 1/12$
On $|z| \le r_c = 1/12$ and $\|y\|_\infty \le \rho_y = 23/200 = 0.115$, with $s = \tau \rho_y < 0.76$, exact rational arithmetic in `verify_certificate.py` certifies:
- $r_c(1 + 2\rho_y) + (1 + 2 r_c)(\sinh(s)/\tau - \rho_y) \le \rho_y$ and Lipschitz constant $2 r_c + (1 + 2 r_c)(\cosh(s) - 1) < 1$,
- on $|P|, |Q| \le R_P = 2$, the reciprocal denominator deviates from $1$ by at most $\mathrm{dev}_P = (1 + 2 r_c)(\cosh(s) - 1) + 2 r_c^2 R_P < 1/2$ with $2 r_c^2 R_P^2 < 1$,
- every individual log is bounded in modulus on $|z| \le 1/12$ by $-\log(1 - \mathrm{dev}_P) \le 0.424869 < 0.45$.
By Cauchy's inequality, every order-$n$ log coefficient has modulus at most $0.424869 \cdot 12^n$.

### Step 2: Exact $[z^2]$ and Sharpened $[z^3]$ Comparison
By Zhang-Cui (§15-16), $[z^2](\Xi_r - \Xi_p) = \tau^2 \delta$, and the cubic difference is
$$
[z^3](\Xi_r - \Xi_p) = \tau^2 \left[-4\delta - 2\ell\big((3r-q)_+ - (3p-q)_+\big) + 2u(B_2^{(r)} - B_2^{(p)}) + 2v(B_{d-2}^{(r)} - B_{d-2}^{(p)})\right].
$$
For any $0 < p/q < 1/2$ (with $q \ge 5$), direct evaluation of $n_k^- = \lceil kp/q \rceil - 1$ for $k \in \{-3, -2, -1, 0, 1, 2, 3\}$ gives
$$
B_{-2} = -s_p, \quad B_{-1} = 0, \quad B_0 = 1, \quad B_1 = -1, \quad B_2 = s_p, \qquad s_p := \mathbf{1}_{3p > q} \in \{0, 1\},
$$
and by periodicity/reflection $B_{d-2} = -s_p$, $B_{d-1} = 0$, $B_d = 1$, $B_{d+1} = -1$, $B_{d+2} = s_p$. Hence $2u(B_2^{(r)} - B_2^{(p)}) + 2v(B_{d-2}^{(r)} - B_{d-2}^{(p)}) = 2(u - v)(s_r - s_p) \in [-2, 2]$. Since $(3r-q)_+ - (3p-q)_+ \le 3(r-p)$, we obtain the exact pointwise lower bound
$$
[z^3](\Xi_r - \Xi_p) \ge -12 \tau^2 \delta
$$
(improving Zhang-Cui's $-14\tau^2 \delta$).

### Step 3: Exact $[z^4]$ Formula, Positive Bulk Slope, and Identical $\tau^4$ Endpoint Cancellation
Expanding $y_i = z b_i + z^2 (b_{i-1} + b_{i+1}) + z^3 (b_{i-2} + 2 b_i + b_{i+2} + \frac{\tau^2}{6} b_i^3) + O(z^4)$ in $\log P_i = -\log(A_i - z^2 P_{i-1})$ gives the exact identity (verified symbolically in `verify_certificate.py` on all 21 admissible 6-edge words):
$$
[z^4] \log P_i = \frac{3}{2} + \frac{\tau^2}{2} Q_i(b) + \frac{\tau^4}{4} b_i^4,
$$
where
$$
Q_i(b) = b_{i-1}^2 + 5 b_i^2 + (b_{i-1} + b_{i+1})^2 + 2 b_i (b_{i-2} + b_{i+2}) - 4 b_i (b_{i-1} + b_{i+1}).
$$
1. **Periodic bulk $[z^4] (A_{r/q} - A_{p/q})$.** The phase average $\mathbb{E}_\theta[[z^4]\log P_0(B(\rho, \theta))]$ is piecewise affine on $(0, 1/2)$ with breakpoints only at Farey fractions of denominator $\le 6$: $0, 1/6, 1/5, 1/4, 1/3, 2/5, 1/2$. Exact rational evaluation on all 6 Farey intervals certifies:
   - on $(0, 1/4)$: slope $= 12\tau^2 + \frac{1}{2}\tau^4$,
   - on $(1/4, 1/3)$: slope $= \frac{1}{2}\tau^4$,
   - on $(1/3, 1/2)$: slope $= 48\tau^2 + \frac{1}{2}\tau^4$.
   Thus the quartic periodic bulk difference is **strictly positive**:
   $$
   \ell \cdot [z^4](A_{r/q} - A_{p/q}) \ge \frac{1}{2}\tau^4 \delta > 779.2727 \, \delta.
   $$
2. **Endpoint $[z^4](E(r/q) - E(p/q))$.** Direct evaluation of $n_k$ near $k = 0$ and $k = d$ shows that for ALL $0 < p/q < 1/2$ and ALL $d \ge 5$:
   $$
   b_{-2} = -s_p, \quad b_{-1} = u, \quad b_0 = 1 - 2u, \quad b_1 = u - 1, \quad b_2 = s_p,
   $$
   $$
   b_{d-2} = -s_p, \quad b_{d-1} = v, \quad b_d = 1 - 2v, \quad b_{d+1} = -v, \quad b_{d+2} = s_p.
   $$
   - **Constant terms** cancel identically.
   - **$\tau^4$ terms cancel identically**: $[z^4]\log T_d$ has $+\frac{\tau^4}{4} b_d^4$, while $[z^4]\log\cos(\tau y_0) = -\frac{\tau^2}{2}((b_{-1}+b_1)^2 + 2 b_0(b_{-2}+2b_0+b_2)) - \frac{\tau^4}{4} b_0^4$ (and similarly at $d$), cancelling the $i = 0$ and $i = d$ quartic terms. For $i \in [2, d-2]$, $b_i = B_i$; for $i \in \{1, d-1\}$, $b_i$ and $B_i$ are independent of $p/q$. Thus the entire $\tau^4$ contribution to $E^{(4)}(r/q) - E^{(4)}(p/q)$ is **zero**!
   - **$\tau^2$ terms**: At $i = 0$, the $((b_{-1}+b_1)^2 + 2 b_0(b_{-2}+2b_0+b_2))$ term cancels identically between $\log P_0(b)$ and $\log\cos(\tau y_0)$, and in $Q_0(B)$ we have $B_{-2} + B_2 = -s_p + s_p = 0$, leaving zero dependence on $p/q$. The same exact cancellation holds at $i = d$ between $\log T_d(b)$ and $\log\cos(\tau y_d)$. For $4 \le i \le d - 4$, $Q_i(b) = Q_i(B)$. Only $i \in \{1, 2, 3, d-3, d-2, d-1\}$ can depend on $p/q$:
     - At $i = 1$: the $p/q$-dependent part of $Q_1(b) - Q_1(B)$ is $-8 u s_p + 2 u b_3$ (total variation $\le 12$, contributing $\le 6\tau^2$).
     - At $i = 2$: the $p/q$-dependent part of $Q_2(b) - Q_2(B)$ is $2 u b_3 - 8 u s_p$ (variation $\le 12$, contributing $\le 6\tau^2$).
     - At $i = 3$: the $p/q$-dependent part of $Q_3(b) - Q_3(B)$ is $2 u b_3$ (variation $\le 4$, contributing $\le 2\tau^2$).
     - By exact symmetry, $i = d-1, d-2, d-3$ contribute at most $(6 + 6 + 2)\tau^2 = 14\tau^2$ (for $d = 5$, sites $2 = d-3$ and $3 = d-2$ overlap, and the sum of the same terms still satisfies the total bound $28\tau^2$).
   Hence $|[z^4](E(r/q) - E(p/q))| \le 28 \tau^2$, and the net adverse $[z^4]$ contribution is at most $(28\tau^2 - \frac{1}{2}\tau^4)\delta \le 326.1230\,\delta$ (nearly $200\times$ sharper than Zhang-Cui's $63,198\,\delta$).

### Step 4: Closing the Series Bound at $K \ge 34$
For $5 \le n \le 12$, we use the exact rational scalar majorant $f_n$ (with $\tau^2 \le 39.4785$) and $C(n) = 2n(n-1) + 8n + 6$; for $n \ge 13$, we use the Cauchy bound $0.424869 \cdot 12^n$ (whose consecutive ratio at $z \le 1/36$ is $< 1/2$). At $K \ge 34$ ($z \le 1/36$), `verify_certificate.py` certifies in exact `Fraction` arithmetic:
$$
\frac{\Xi_r - \Xi_p}{\delta z^2} \ge \tau^2 - 35.875998 \ge 3.602420 > 0.
$$
Integrating $\exp(\Xi)$ over $(u, v) \in [0, 1]^2$ and summing over $\ell \ge 1$ proves $W_{r/q}(K) > W_{p/q}(K)$ for all $K \ge 34$. $\square$

---

## 5. Proof of Theorem 3 (Uniform Strict Ordering on $[17, 34]$, hence All $K \ge 17$)

Decompose $\Xi(p/q; \ell, u, v) = \ell A_{p/q}(K) + E(p/q; \ell, u, v)$, where $A_{p/q}(K) = \sum_{i=0}^{q-1} f_i(B^{(p/q)})$ is the periodic bulk sum and
$$
E(p/q; \ell, u, v) = \sum_{i=0}^{d-1} \big(f_i(b) - f_i(B)\big) + \log T_d(b) + \log\cos(\tau y_0(b)) + \log\cos(\tau y_d(b)) - \text{(const)}.
$$

### Step 1: Bulk Lower Bound via Local Telescoping and Exact Farey Slopes
Fix a compact interval $I = [K_a, K_b] \subset [17, 34]$ and window radius $s \ge 2$ (specifically $s = 2$, which has only $F_8 = 21$ admissible 6-edge words). For each $k \ge 1$, let $f_0^{(k)}(e_{-k-1}, \dots, e_k)$ be the log-response at site $0$ obtained by solving the open-boundary equation on $[-k, k]$ ($y_{\pm(k+1)} = 0$) and sweeping $R$ from $R_{-k-1} = 0$. Write $f_0 = f_0^{(s)} + \sum_{k=s+1}^\infty \Delta_k f_0$ with $\Delta_k f_0 = f_0^{(k)} - f_0^{(k-1)}$.

1. **Exact Farey slope of $f_0^{(s)}$.** The phase average $\bar{f}_K^{(s)}(\rho) = \int_0^1 f_0^{(s)}(e(\rho, \theta)) \, d\theta$ is continuous piecewise affine on $(0, 1/2)$ with breakpoints only at Farey fractions of denominator $\le 2s + 2$. On each Farey interval, its exact slope is $\sum_e w_e f_0^{(s)}(e; K)$ with rational weights satisfying $\sum_e w_e = 0$. Writing $P_j = (K+2) R_j$ so $f_0^{(s)}(e; K) = \log P_0^{(s)}(e; K) - \log(K+2)$, the $-\log(K+2)$ term cancels identically. Applying the Mean Value Theorem from the midpoint $K_m$ of $I$ with the uniform bound $|\partial_K \log P_0^{(s)}(e; K)| \le M_{\partial \log P}(I)$ gives a certified lower bound $\underline{m}_I^{(s)}$ on $\inf_{K \in I, \rho \in (0, 1/2)} \frac{d}{d\rho} \bar{f}_K^{(s)}(\rho)$.
2. **Bulk derivative tail via Lemma 2.1.** Since $y^{(k-1)}_{\pm k} = 0$ and $|y^{(k)}_{\pm k}| \le y_{\max}$, Lemma 2.1(2) gives $|y^{(k)}_j - y^{(k-1)}_j| \le y_{\max}(R_{\max}^{k-j} + R_{\max}^{k+j})$ for $|j| \le k-1$, and unrolling the log-response recursion (plus the initial $R_{-k}^{(k-1)} = 0$ discrepancy bounded by $R_{\max}^{2k}$) yields
   $$
   \|\Delta_k f_0\|_\infty \le R_{\max}^{2k} + C_f R_{\max}^k, \qquad C_f := R_{\max} K_b \tau \sin(\tau y_{\max}) y_{\max} \left(\frac{1}{1 - R_{\max}^3} + \frac{1}{1 - R_{\max}}\right).
   $$
   Since $\Delta_k f_0$ depends only on $n_{-k-1}, \dots, n_{k+1}$, the phase-coupling union bound (§16) gives
   $$
   \left|\frac{d}{d\rho}\big(\bar{f}_K(\rho) - \bar{f}_K^{(s)}(\rho)\big)\right| \le \overline{\mathrm{tail}}_I^{(s)} := \sum_{k=s+1}^\infty 2(k+1)(k+2) \left(R_{\max}^{2k} + C_f R_{\max}^k\right),
   $$
   evaluated in closed form as follows. For an integer $s_0 \ge 0$ and $0 \le r < 1$, set $k = s_0 + j$. Then
   $$
   (s_0 + j + 1)(s_0 + j + 2) = (s_0 + 1)(s_0 + 2) + (2 s_0 + 3) j + j^2.
   $$
   Differentiating $\sum_{j \ge 0} r^j = 1/(1-r)$ gives $\sum_{j \ge 0} j r^j = r/(1-r)^2$ and $\sum_{j \ge 0} j^2 r^j = r(1+r)/(1-r)^3$, hence
   $$
   \sum_{k=s_0}^{\infty} (k+1)(k+2) r^k = r^{s_0}\left[\frac{(s_0+1)(s_0+2)}{1-r} + \frac{(2 s_0+3) r}{(1-r)^2} + \frac{r(1+r)}{(1-r)^3}\right].
   $$
   The verifier applies this identity with $s_0 = s+1$ to both $r = R_{\max}^2$ and $r = R_{\max}$. The previous version used $2r^2/(1-r)^3$ as the last term; that term sums only $j(j-1)r^j$, so the previous closed form fell short by $r^{s_0+1}/(1-r)^2$. Multiplying by $d = \ell q$ gives, with zero period loss,
   $$
   \ell \big(A_{r/q}(K) - A_{p/q}(K)\big) \ge \delta \left(\underline{m}_I^{(s)} - \overline{\mathrm{tail}}_I^{(s)}\right).
   $$

### Step 2: Uniform Endpoint Bound via Mixed-Derivative Superposition
### Lemma 5.1 (Mixed-Derivative Superposition Lemma)
Consider the bilinear convex interpolation on $(s, t) \in [0, 1]^2$:
$$
b(s, t) = (1-s)(1-t) B^{(p)} + (1-s)t B^{(r)} + s(1-t) b^{(p)} + s t b^{(r)}.
$$
Because the admissible edge set $\{e_i \ge 0, \, e_i + e_{i+1} \le 1\}$ is convex, $b(s, t)$ is admissible for all $(s, t) \in [0, 1]^2$, and its unique box solution $y(s, t)$ is $C^2$ in $(s, t)$. Moreover, for every coprime pair $0 < p < r < q/2$ and every $\ell \ge 1$ ($d = \ell q \ge 5$):
1. **Exact support of $\partial_s b$, $\partial_t b$, $\partial_s \partial_t b$:** From the explicit values of $b_k$ and $B_k$ in §4 Step 3,
   - $|\partial_s b_j| \le \partial_s b_L(j) + \partial_s b_L(d - j)$, where $\partial_s b_L(j) = 2$ for $j \le -3$ or $j = 0$, $0$ for $j = -2$ or $j \ge 2$, and $1$ for $j \in \{-1, 1\}$.
   - $|\partial_t b_j| \le \min(\partial_t b_L(j), \, \partial_t b_L(d - j))$, where $\partial_t b_L(j) = 0$ for $|j| \le 1$, $1$ for $|j| = 2$, and $2$ for $|j| \ge 3$.
   - $|\partial_s \partial_t b_j| \le \partial_{st} b_L(j) + \partial_{st} b_L(d - j)$, where $\partial_{st} b_L(j) = 4$ for $j \le -3$ and $0$ for $j \ge -2$ (because $b_{-2} = B_{-2} = -s_p$ and $b_{d+2} = B_{d+2} = s_p$).
2. **Exact mixed recursions:** Differentiating $F(y_j) - y_{j-1} - y_{j+1} = b_j$ and $f_i = -\log(D_i - R_{i-1})$ gives
   $$
   H(\partial_s y) = \partial_s b, \qquad H(\partial_t y) = \partial_t b, \qquad H(\partial_s \partial_t y)_j = \partial_s \partial_t b_j + K \tau \sin(\tau y_j) (\partial_s y_j)(\partial_t y_j),
   $$
   $$
   \partial_s \partial_t D_j = -K \tau^2 \cos(\tau y_j)(\partial_s y_j)(\partial_t y_j) - K \tau \sin(\tau y_j)(\partial_s \partial_t y_j),
   $$
   $$
   \partial_s \partial_t f_i - R_i R_{i-1} \partial_s \partial_t f_{i-1} = (\partial_s f_i)(\partial_t f_i) + R_i R_{i-1} (\partial_s f_{i-1})(\partial_t f_{i-1}) - R_i \partial_s \partial_t D_i.
   $$
3. **Superposition independent of $d \ge 5$:** By positivity and linearity of $H^{-1} \le H_{\min}^{-1}$ and of the $R_{\max}^2$-contraction recursion, we have $|\partial_s y_j| \le \partial_s y_L(j) + \partial_s y_R(j)$ and $|\partial_t y_j| \le \min(\partial_t y_L(j), \partial_t y_R(j))$, whence $|\partial_s y_j| |\partial_t y_j| \le \partial_s y_L(j) \partial_t y_L(j) + \partial_s y_R(j) \partial_t y_R(j)$, and identically for $|\partial_s f_i| |\partial_t f_i|$. Consequently,
   $$
   \sum_{i=0}^{d-1} |\partial_s \partial_t f_i| \le \sum_{i=0}^\infty \partial_{st} f_L(i) + \sum_{j=-\infty}^{-1} \partial_{st} f_R(j),
   $$
   completely independent of $d \ge 5$! Adding the three boundary log differences $|\log\cos(\tau y_0(b^r)) - \log\cos(\tau y_0(b^p))| \le \tau \tan(\tau y_{\max}) \partial_t y_L(0)$ (and the same at $d$) and $|\log T_d(b^r) - \log T_d(b^p)| \le (\partial_t D_R(0) + 2 R_{\max} \partial_t f_R(-1)) / (D_{\min} - 2 R_{\max})$ yields a single closed-form upper bound $\overline{\Delta E}_I$ (with exact geometric tails beyond $[-W, W]$, $W = 16$).

### Step 3: Interval Certification on $[17, 34]$
`verify_certificate.py` partitions $[17, 34]$ into 76 exact rational subintervals (all with $s = 2$, $W = 16$, 64-bit dyadic intervals) and certifies on every subinterval that
$$
\underline{m}_I^{(2)} - \overline{\mathrm{tail}}_I^{(2)} - \overline{\Delta E}_I \ge 0.000468 > 0.
$$
Since $\delta = \ell(r - p) \ge 1$, this implies
$$
\Xi(r/q; \ell, u, v) - \Xi(p/q; \ell, u, v) \ge \delta (\underline{m}_I^{(2)} - \overline{\mathrm{tail}}_I^{(2)}) - \overline{\Delta E}_I \ge 0.000468 > 0
$$
pointwise for all $\ell \ge 1$, all $(u, v) \in [0, 1]^2$, and all $K \in [17, 34]$. Integrating $\exp(\Xi)$ over $[0, 1]^2$ and summing over $\ell \ge 1$ proves $W_{p/q}(K) < W_{r/q}(K)$ for all $K \in [17, 34]$. Combined with Theorem 2 ($K \ge 34$), uniform strict ordering holds for all **$K \ge 17$**. $\square$
