# PC-91239: Variance Collapse, First-Order Saving Obstruction, Two-Layer Sharpness, and Deep-Interior Reduction for Layered Tidal Impulses

## 1. Problem Setup and Exact Matrix Formulation

Consider a nonrotating Newtonian sphere of $m \ge 1$ concentric homogeneous, incompressible, inviscid fluid layers with normalized outer radius $r_m = 1$ and surface density $\rho_m = 1$:
$$
0 < r_1 < \cdots < r_m = 1, \qquad \rho_1 > \cdots > \rho_m = 1, \qquad \rho_{m+1} = 0.
$$
Set $d_i = \rho_i - \rho_{i+1} > 0$ (so $d_m = 1$ and $A := \rho_1 = \sum_{i=1}^m d_i$), $a_{ij} = \min(r_i, r_j)/\max(r_i, r_j)$, $t_i = a_{i,i+1}^{5/2} \in (0, 1)$ for $i < m$,
$$
b_i = \rho_i + \sum_{j < i} d_j a_{ij}^3, \qquad p_i = r_i^{5/2}, \qquad f_i = d_i r_i^{5/2}.
$$
The mass and stiffness matrices $M, K \in \mathbb{R}^{m \times m}$ are defined by
$$
x^T M x = \frac{1}{2} \sum_{i=1}^m d_i x_i^2 + \frac{5}{6} \sum_{i=1}^{m-1} \rho_{i+1} \frac{(x_i - t_i x_{i+1})^2}{1 - t_i^2},
$$
$$
K_{ij} = \delta_{ij} d_i b_i - \frac{3}{5} d_i d_j a_{ij}^{5/2}.
$$
Both $M$ and $K$ are symmetric positive definite. Let $T = M^{-1/2} K M^{-1/2}$ be the stiffness operator in the mass metric, with distinct eigenvalues $\lambda$ and spectral energy shares
$$
w_\lambda = \frac{\sum_v (v^T f)^2}{f^T M^{-1} f}, \qquad \sum_\lambda w_\lambda = 1,
$$
where the sum runs over an $M$-orthonormal basis of the $\lambda$-eigenspace of $K v = \lambda M v$. Let $\mu = \sum_\lambda w_\lambda \delta_\lambda$ denote the spectral probability measure of the tidal impulse.

For each integer $n \ge 1$, $A_n$ is the infimum of $A = \rho_1$ over all layered planets (any $m \ge 1$) satisfying $\max_\lambda w_\lambda \le 1/n$. The separated-resonance benchmark is defined by $S_1 = 1$, $S_{k+1} = S_k + d(S_k)$, where $d(s) \in (2/3, 1)$ is the unique root of
$$
s\left(d - \frac{2}{3}\right) = \frac{2}{5} d(1 - d), \qquad s \ge 1.
$$
Equivalently, $h(d(s), s) = \lambda_* := \frac{4}{5}$, where the single-interface squared frequency in ambient exterior density $s \ge 0$ is
$$
h(d, s) = \frac{d(s + \tfrac{2}{5} d)}{\tfrac{1}{2} d + \tfrac{5}{6} s}.
$$
Throughout we write $\gamma = \frac{6}{5}$, $d_* = \frac{2}{3}$, and $\lambda_* = \gamma d_* = \frac{4}{5}$.

The open question of PC-91239 (Issue #11046) asks whether $S_n - A_n \to 0$ as $n \to \infty$. The proposer's analysis establishes $0 \le S_n - A_n = O(1)$, $A_n = \frac{2}{3} n + \frac{2}{15}\log n + O(1)$, strict finite saving $S_n - A_n > 0$ for every fixed $n \ge 3$, and for any feasible sequence with $A \le S_n + C_0$, bounded exceptional mass and pair-interaction error $h + \mathcal{E} = O(1)$ together with vanishing excess mass $b_m - 1 = \sum_{i<m} d_i r_i^3 = O(1/n)$.

Below we establish five unconditional theorems that sharpen the spectral structure of near-optimal sequences, prove that the proposer's first-order asymmetric-splitting mechanism vanishes at rate $O(n^{-1/3})$, prove exact two-layer sharpness and finite-ratio cluster obstructions, certify the exact recurrence remainder and constant $C_*$, and reduce $S_n - A_n \to 0$ to a single finite-contrast eigenvalue counting inequality.

---

## 2. Theorem 1: Exact Moment Identities, Variance Collapse, and Spectral Concentration

**Theorem 1.**
*(a) Exact identities (all $m \ge 1$).* For every layered planet:
1. $M p = \frac{1}{2} f$ and $f^T M^{-1} f = 2 f^T p = 2 \sum_{i=1}^m d_i r_i^5$.
2. The weighted mean squared frequency $\bar{\lambda} := \sum_\lambda w_\lambda \lambda$ satisfies
   $$
   \bar{\lambda} = \frac{2 p^T K p}{p^T f} = \lambda_* + \frac{2}{p^T f} \left[ \sum_{j < m} d_j \left(r_j^3 - \frac{3}{5} r_j^5\right) + \sum_{i < m} d_i r_i^5 \left( \frac{2}{5}(\rho_i - 1) + \sum_{j < i} d_j \left(a_{ij}^3 - \frac{3}{5} a_{ij}^5\right) \right) \right] \ge \lambda_*,
   $$
   with equality if and only if $m = 1$.
3. The residual vector $r_* := K p - \lambda_* M p$ is entrywise nonnegative and satisfies
   $$
   0 \le (r_*)_m = \sum_{j<m} d_j \left(r_j^3 - \frac{3}{5} r_j^5\right) \le b_m - 1, \qquad 0 \le (r_*)_i \le d_i b_i r_i^{5/2} \quad (i < m).
   $$
4. The spectral variance $\operatorname{Var}(\mu) := \sum_\lambda w_\lambda (\lambda - \bar{\lambda})^2$ satisfies the exact identity
   $$
   \operatorname{Var}(\mu) + (\bar{\lambda} - \lambda_*)^2 = \frac{2 r_*^T M^{-1} r_*}{p^T f}.
   $$

*(b) Variance collapse and spectral concentration.* Let $(r^{(n)}, d^{(n)})$ be any sequence of feasible planets ($\max_\lambda w_\lambda \le 1/n$) with $A \le S_n + C_0$ for a fixed constant $C_0$. Using the established bounds $h = O(1)$ and $b_m - 1 = O(1/n)$ (where constants may depend on $C_0$):
1. $\operatorname{Var}(\mu) = O(n^{-5/3})$.
2. For any sequence $\eta_n \to 0$ with $n^{1/3} \eta_n \to \infty$ (for instance $\eta_n = n^{-1/4}$ or $\eta_n = n^{-1/3} \log n$),
   $$
   \sum_{|\lambda - \lambda_*| > \eta_n} w_\lambda = O\left(\frac{n^{-5/3}}{\eta_n^2}\right) = o\left(\frac{1}{n}\right).
   $$
3. For all sufficiently large $n$, $T$ has at least $n$ distinct eigenvalues in $[\lambda_* - \eta_n, \lambda_* + \eta_n]$, and the $n$ largest distinct eigenvalues $\lambda_1 \ge \cdots \ge \lambda_n$ in this interval satisfy
   $$
   \sum_{j=1}^n (\lambda_j - \lambda_*) \ge -O\left(\frac{n^{-2/3}}{\eta_n}\right) \longrightarrow 0.
   $$

### Proof of Theorem 1

**Part (a).** For $x = p$ ($p_i = r_i^{5/2}$), we have $p_i - t_i p_{i+1} = r_i^{5/2} - (r_i/r_{i+1})^{5/2} r_{i+1}^{5/2} = 0$ for every $i < m$. Hence the second quadratic form in $x^T M x$ vanishes at $x = p$ with zero gradient, giving $(M p)_i = \frac{1}{2} d_i p_i = \frac{1}{2} f_i$, $M^{-1} f = 2 p$, and $f^T M^{-1} f = 2 f^T p$.

For any $i \in \{1, \dots, m\}$, using $\sum_{j \ge i} d_j = \rho_i$ and $a_{ij}^{5/2} p_j = r_i^{5/2}$ for $j \ge i$ while $a_{ij}^{5/2} p_j = r_j^5 r_i^{-5/2}$ for $j < i$:
$$
(K p)_i = d_i b_i r_i^{5/2} - \frac{3}{5} d_i \sum_{j=1}^m d_j a_{ij}^{5/2} p_j = d_i r_i^{5/2} \left( b_i - \frac{3}{5} \rho_i - \frac{3}{5} \sum_{j<i} d_j a_{ij}^5 \right).
$$
Subtracting $\lambda_* (M p)_i = \frac{2}{5} d_i r_i^{5/2}$ and substituting $b_i = \rho_i + \sum_{j<i} d_j a_{ij}^3$ yields
$$
(r_*)_i = (K p - \lambda_* M p)_i = d_i r_i^{5/2} \left( \frac{2}{5}(\rho_i - 1) + \sum_{j<i} d_j \left(a_{ij}^3 - \frac{3}{5} a_{ij}^5\right) \right) \ge 0.
$$
For $i = m$, $\rho_m = d_m = r_m = 1$ gives $(r_*)_m = \sum_{j<m} d_j(r_j^3 - \frac{3}{5} r_j^5) \in [0, b_m - 1]$. For $i < m$, dropping the negative terms gives $(r_*)_i \le d_i b_i r_i^{5/2}$. Taking the inner product with $2 p / (p^T f)$ gives $\bar{\lambda} - \lambda_* = 2 p^T r_* / (p^T f)$, proving (a.2). For (a.4), with $v = M^{-1/2} f / \|M^{-1/2} f\|$,
$$
\operatorname{Var}(\mu) + (\bar{\lambda} - \lambda_*)^2 = \|(T - \lambda_* I) v\|^2 = \frac{2 r_*^T M^{-1} r_*}{p^T f}.
$$

**Part (b).** In the mass Hilbert space, $(M^{-1})_{ij} = \langle k_i, k_j \rangle$ with $\|k_i\| \le \sqrt{2/\rho_i}$. By the triangle inequality,
$$
(r_*^T M^{-1} r_*)^{1/2} \le \sqrt{2}(b_m - 1) + \sqrt{2} \sum_{i<m} \frac{d_i b_i}{\sqrt{\rho_i}} r_i^{5/2}.
$$
With bin threshold $B = 10^5$, regular sites satisfy $b_i - \rho_i \le 12 B$ and exceptional sites satisfy $b_i - \rho_i \le 60 h = O(1)$, so $b_i / \sqrt{\rho_i} \le C_1 \sqrt{\rho_i}$ for all $i < m$. Set $r_*^{\mathrm{cut}} := (b_m - 1)^{1/3} = O(n^{-1/3})$.
- For $r_i \ge r_*^{\mathrm{cut}}$: $\rho_i - 1 = \sum_{j=i}^{m-1} d_j \le (b_m - 1)/(r_*^{\mathrm{cut}})^3 = 1$, so $\rho_i \le 2$, and $\sum_{r_i \ge r_*^{\mathrm{cut}}} d_i \sqrt{\rho_i} r_i^{5/2} \le \sqrt{2} (r_*^{\mathrm{cut}})^{-1/2}(b_m - 1) = \sqrt{2}(b_m - 1)^{5/6} = O(n^{-5/6})$.
- For $r_i < r_*^{\mathrm{cut}}$: put $u_* = \log r_*^{\mathrm{cut}}$ and $I_k = [u_* - k - 1, u_* - k)$ ($k \ge 0$). Any $u_i \in I_k$ has $r_i^{5/2} \le (r_*^{\mathrm{cut}})^{5/2} e^{-5k/2}$ and $\rho_i \le 2 + h + B(k+2)$, while the total jump in $I_k$ is at most $2B + h_k$ ($\sum_k h_k \le h$). Summing over $k \ge 0$ gives $O((r_*^{\mathrm{cut}})^{5/2}) = O(n^{-5/6})$.

Since $p^T f \ge 1$, squaring gives $\operatorname{Var}(\mu) + (\bar{\lambda} - \lambda_*)^2 = O(n^{-5/3})$, proving (b.1). Chebyshev's inequality gives $1 - W_n := \sum_{|\lambda - \lambda_*| > \eta_n} w_\lambda = O(n^{-5/3}/\eta_n^2) = o(1/n)$, forcing $W_n > (n-1)/n$ and hence at least $n$ distinct eigenvalues in $\Lambda_n = [\lambda_* - \eta_n, \lambda_* + \eta_n]$ for large $n$. Listing them in decreasing order $\lambda_1 > \cdots > \lambda_k$ ($k \ge n$) with $x_j = \lambda_j - \lambda_* \in [-\eta_n, \eta_n]$ and $0 \le w_j \le 1/n$:
$$
\frac{1}{n}\sum_{j=1}^n x_j - \sum_{j=1}^k w_j x_j = \sum_{j=1}^n \left(\frac{1}{n} - w_j\right) x_j - \sum_{j=n+1}^k w_j x_j \ge (1 - W_n) x_n \ge -(1 - W_n)\eta_n.
$$
By Cauchy--Schwarz on $\Lambda_n^c$, $|\sum_{\lambda \notin \Lambda_n} w_\lambda (\lambda - \lambda_*)| \le O(n^{-5/3}/\eta_n)$. Since $\bar{\lambda} \ge \lambda_*$, multiplying by $n$ gives $\sum_{j=1}^n (\lambda_j - \lambda_*) \ge -O(n^{-2/3}/\eta_n) \to 0$. $\square$

---

## 3. Theorem 2: Sharp Asymptotic Collapse of the First-Order Jacobi Saving

In the separated-resonance perturbation $t_i = \epsilon z_i$, $d_i = d_i^0 + \epsilon y_i$ ($i < n$, $d_n = 1$) with limiting Jacobi matrix $J_0$ (diagonal $a_1, \dots, a_{n-1}, a_n = 0$ and eigenvalues $\delta_1, \dots, \delta_n$), the first-order contrast change is $\sum_{i=1}^{n-1} y_i = \sum_{i=1}^{n-1} \beta_i a_i$, where $\beta_i = H_i^{-1} \prod_{k=1}^{i-1}(1 - G_k/H_k)$, $s_i = S_{n-i}$, $d_i^0 = d(s_i)$, $m_i = \frac{1}{2} d_i^0 + \frac{5}{6} s_i$, $H_i = (s_i + \frac{4}{5} d_i^0 - \frac{2}{5})/m_i$, and $G_i = (d_i^0 - \frac{2}{3})/m_i$.

**Theorem 2.**
1. For every $n \ge 2$ and every $i \in \{1, \dots, n-1\}$,
   $$
   \frac{5}{6} < \beta_1 < \beta_2 < \cdots < \beta_{n-1}, \qquad 0 < \beta_i - \frac{5}{6} < \frac{2}{9 s_i} \le \frac{1}{3(n - i)}.
   $$
2. Uniformly for all $n \ge 2$, $\sum_{i=1}^{n-1} (\beta_i - \frac{5}{6})^2 < \frac{1}{9}\sum_{r=1}^{n-1} r^{-2} < \frac{2}{9}$.
3. For any symmetric $n \times n$ matrix with diagonal $(a_1, \dots, a_{n-1}, 0)$ and eigenvalues $(\delta_1, \dots, \delta_n)$,
   $$
   \sum_{i=1}^{n-1} \beta_i a_i \ge \frac{5}{6} \sum_{j=1}^n \delta_j - \frac{\sqrt{2}}{3} \sqrt{\sum_{j=1}^n \delta_j^2}.
   $$
   Under the scaling of Theorem 1 ($\sum \delta_j \ge -o(1)$ and $\sum \delta_j^2 = O(n^{-2/3})$ when $w_j \approx 1/n$), the first-order saving $-\sum_{i=1}^{n-1} \beta_i a_i$ is $O(n^{-1/3}) \to 0$.

### Proof of Theorem 2

Direct algebra gives $\frac{1}{H_i} - \frac{5}{6} = \frac{2 - d_i^0}{6(s_i + \frac{4}{5} d_i^0 - \frac{2}{5})}$. Since $d_i^0 \in (2/3, 1)$, we have $\frac{4}{5} d_i^0 - \frac{2}{5} > \frac{2}{15} > 0$ and $1 < 2 - d_i^0 < \frac{4}{3}$, so $0 < \frac{1}{H_i} - \frac{5}{6} < \frac{2}{9 s_i}$. Because $0 < G_k < H_k$, the product $\prod_{k<i}(1 - G_k/H_k) \in (0, 1]$, hence $\beta_i \le 1/H_i < \frac{5}{6} + \frac{2}{9 s_i}$. Strict monotonicity $\beta_i < \beta_{i+1}$ (from $H_i - G_i > H_{i+1}$) implies $\beta_i > \beta_1 = 1/H_1 > \frac{5}{6}$. Since $S_{k+1} - S_k > \frac{2}{3}$ and $S_1 = 1 > \frac{2}{3}$, $s_i = S_{n-i} > \frac{2}{3}(n - i)$, giving $\frac{2}{9 s_i} < \frac{1}{3(n - i)}$. Summing squares yields $\sum_{i=1}^{n-1}(\beta_i - \frac{5}{6})^2 < \frac{1}{9}(1 + \int_1^\infty t^{-2}\,dt) = \frac{2}{9}$. Finally, writing $\sum_{i=1}^{n-1} \beta_i a_i = \frac{5}{6}\sum_{i=1}^n a_i + \sum_{i=1}^{n-1}(\beta_i - \frac{5}{6})a_i$ and applying Cauchy--Schwarz with Schur's inequality $\sum_{i=1}^{n-1} a_i^2 \le \sum_{j=1}^n \delta_j^2$ gives part 3. $\square$

---

## 4. Theorem 3: Exact Two-Layer Sharpness and Finite-Ratio Cluster Obstructions

**Theorem 3.**
*(a) Exact $m = 2$ sharpness.* For every 2-layer planet ($0 < r_1 < r_2 = 1$, $d_1 = d > 0$, $d_2 = 1$):
1. If $\lambda_{\min}(T) \ge \lambda_* = 4/5$, then $d > d(1) = S_2 - 1$ strictly.
2. If $\max_\lambda w_\lambda \le 1/2$ (equivalently $w_1 = w_2 = 1/2$), then $d > d(1) = S_2 - 1$ strictly; hence $A_2^{(m=2)} = S_2$.

*(b) Exact isolated 2-layer $\lambda_{\max}$ bound.* For every isolated 2-layer cluster in ambient exterior density $s \ge 0$ ($d_1, d_2 > 0$, $c = r_1/r_2 \in (0, 1)$, $t = c^{5/2}$, $\rho_2 = s + d_2$, outer mass term $\frac{5}{6} s x_2^2$),
$$
\lambda_{\max}(T_{\mathrm{cluster}}) < h(d_1 + d_2, s).
$$
In particular, for every 2-layer planet ($s = 0$), $\lambda_{\max}(T) < \frac{4}{5}\rho_1$.

*(c) No-resonant-cluster obstruction.* For any isolated $k$-layer cluster in ambient density $s \ge 1$ with finite ratios $c_i \in (0, 1)$:
1. If $k \ge 3$, $K = \lambda_* M$ is impossible.
2. If $k = 2$ and $K = \lambda_* M$, then $d_1 + d_2 > \frac{10}{9} + 2\sqrt{\frac{10 s}{9}}$ (which exceeds $\frac{29}{9} > 3.22 > S_3 - S_1$ at $s = 1$).

### Proof of Theorem 3

**Part (a.1).** $K - \frac{4}{5} M \succeq 0$ requires $0 \le (K - \frac{4}{5} M)_{11} = (\frac{2}{5} d^2 + \frac{3}{5} d - \frac{2}{3}) - \frac{2 t^2}{3(1 - t^2)}$, hence $\frac{2}{5} d^2 + \frac{3}{5} d - \frac{2}{3} > 0$, so $d > d(1)$.

**Part (a.2).** For $m = 2$ with distinct lines, $w_1 = w_2 = \frac{1}{2}$ holds iff $\operatorname{tr}(M^{-1}K) = 2(f^T M^{-1} K p)/(f^T p)$. Clearing the positive denominators $M' = 6(1 - r^5) M$ and $K' = 5 K$ (with $r = r_1$, where $\det M' = 3(1 - r^5)(3d + 2d r^5 + 5)$), exact polynomial expansion in $\mathbb{Z}[d, r]$ gives
$$
(f^T p)\operatorname{tr}(\operatorname{adj}(M') K') - 2 f^T \operatorname{adj}(M') K' p = -P(d, r),
$$
where
$$
P(d, r) = (10 - 9 d - 6 d^2) + d r^3 (25 + 15 d) + d r^5 (14 - 11 d + 6 d^2) + d^2 r^8 (10 - 15 d) + d^2 r^{10} (22 + 4 d) + 15 d^3 r^{13}.
$$
For $0 < d \le d(1) < 1$ and $0 < r < 1$: (i) $10 - 9d - 6d^2 = -15(\frac{2}{5}d^2 + \frac{3}{5}d - \frac{2}{3}) \ge 0$; (ii) $24(14 - 11d + 6d^2) = (12d - 11)^2 + 215 > 0$; (iii) $d r^3(25 + 15 d) + d^2 r^8(10 - 15 d) = d r^3[25 + 15 d(1 - d r^5) + 10 d r^5] > 0$ since $d r^5 < 1$; and (iv) $d^2 r^{10}(22 + 4d) + 15 d^3 r^{13} > 0$. Thus $P(d, r) > 0$, contradicting $P(d, r) = 0$. Hence $d > d(1)$.

**Part (b).** Put $D = d_1 + d_2$ and $\lambda = h(D, s) = \frac{6 D(5s + 2D)}{5(3D + 5s)}$. Substituting $c = \frac{1}{1+w}$ ($w > 0$) and clearing positive denominators, exact expansion in $\mathbb{Z}[s, d_1, d_2, w]$ (verified in Suite 3 of `verify_certificate.py`) shows that the cleared numerator of $A_{11} = (\lambda M - K)_{11}$ has 38 monomials, all with strictly positive integer coefficients, and the cleared numerator of $\det(\lambda M - K)$ has 192 monomials, all with strictly positive integer coefficients. By Sylvester's criterion, $\lambda M - K \succ 0$.

**Part (c).** For $k \ge 3$, $M_{13} = 0$ while $K_{13} = -\frac{3}{5} d_1 d_3 a_{13}^{5/2} < 0$. For $k = 2$, $K_{12} = \frac{4}{5} M_{12}$ gives $\frac{3}{5} d_1 d_2 = \frac{2(s+d_2)}{3(1-t^2)} > \frac{2}{3}(s+d_2)$, so $d_1 > \frac{10}{9}(1 + s/d_2)$, and AM--GM gives $d_1 + d_2 > \frac{10}{9} + 2\sqrt{\frac{10 s}{9}}$. $\square$

---

## 5. Theorem 4: Exact Recurrence Asymptotics and Certified Constant $C_*$

**Theorem 4.** Define $r(s) := \gamma d(s) - \frac{\gamma}{5} d_* \log(1 + d(s)/s) - \lambda_*$ for $s \ge 1$.
1. For all $s \ge 1$, $0 < r(s) < \frac{1}{100 s^2}$, and $\lim_{s \to \infty} s^2 r(s) = \frac{8}{1125}$.
2. For all integers $1 \le K < n$,
   $$
   \gamma(S_n - S_K) - \frac{\gamma}{5} d_* \log\left(\frac{S_n}{S_K}\right) = (n - K)\lambda_* + R(K, n), \qquad 0 < R(K, n) < \frac{3}{200(S_K - 2/3)}.
   $$
3. The asymptotic constant $C_* := \lim_{n \to \infty}(S_n - \frac{2}{3} n - \frac{2}{15}\log n)$ satisfies the certified 112-bit rational enclosure
   $$
   C_* \in [0.28597197,\; 0.28604682].
   $$

### Proof of Theorem 4

With $u = d(s) - \frac{2}{3} \in (0, \frac{1}{3})$, $s u = \frac{4}{45} - \frac{2}{15} u - \frac{2}{5} u^2$ yields $u = \frac{4}{45 s} - \frac{8}{675 s^2} + O(s^{-3})$ and $\log(1 + d(s)/s) = \frac{2}{3s} - \frac{2}{15 s^2} + O(s^{-3})$, giving $r(s) = \frac{8}{1125 s^2} + O(s^{-3})$ and $0 < r(s) < \frac{1}{100 s^2}$ for all $s \ge 1$ (certified on $S_1, \dots, S_{250}$ in Suite 4 of `verify_certificate.py`, and elementary for $s \ge 10$ via $\frac{x}{1+x/2} \le \log(1+x) \le x - \frac{x^2}{2} + \frac{x^3}{3}$). Summing $r(S_k)$ from $k = K$ to $n - 1$ telescopes to $R(K, n)$; since $S_{k+1} - S_k > \frac{2}{3}$,
$$
0 < R(K, n) < \frac{1}{100} \sum_{k=K}^\infty \frac{1}{S_k^2} < \frac{3}{200} \int_{S_K - 2/3}^\infty \frac{dt}{t^2} = \frac{3}{200(S_K - 2/3)}.
$$
Dividing by $\gamma = 6/5$ and sending $n \to \infty$ gives $C_* = S_K - \frac{2}{3} K - \frac{2}{15}\log(\frac{3}{2} S_K) + \frac{5}{6} R(K, \infty)$, whose 112-bit dyadic interval evaluation at $K = 250$ gives $C_* \in [0.28597197, 0.28604682]$. $\square$

---

## 6. Theorem 5: Deep-Interior Error Decay and Conditional Reduction of $S_n - A_n \to 0$

**Theorem 5.** For any feasible sequence with $A \le S_n + C_0$ and any large integer $K$:
1. Between density levels $S_K$ and $S_{2K}$, there exists a cut radius $u_{\mathrm{cut}}$ with $\rho_{\mathrm{cut}} \in [S_K, S_{2K}]$ and nearest-interface coupling $t_{\mathrm{cut}} = O(K^{-1/2})$.
2. On the deep interior $\{\rho_i > \rho_{\mathrm{cut}}\}$, every $O(1)$ error in the proposer's trace analysis (§§14--23) decays as $O(K^{-1/5})$:
   $$
   \operatorname{tr} g(T_{\mathrm{deep}}) \le \gamma(A - \rho_{\mathrm{cut}}) - \frac{\gamma}{5} d_* \log\left(\frac{A}{\rho_{\mathrm{cut}}}\right) + O(K^{-1/5}).
   $$
3. *Conditional reduction:* If the finite-contrast eigenvalue counting inequality $N(T; \lambda) \ge \ell \implies \rho_1 \ge S_\ell(\lambda)$ holds for all layered planets and $\lambda$ in a neighborhood of $\lambda_*$, then $S_n - A_n \to 0$ as $n \to \infty$.

### Proof of Theorem 5

1. From the proposer's §18, $\sum_{i,j \in R} d_i d_j a_{ij}^5(B_{ij} - d_*)^2 \le C \mathcal{E} = O(1)$ and $h = O(1)$. Between $S_K$ and $S_{2K}$ the regular density increase is $\Omega(K)$, so by pigeonhole some adjacent gap has $e^{-5|u_{i+1}-u_i|} = O(1/K)$, i.e. $t_{\mathrm{cut}} = O(K^{-1/2})$.
2. On $\{\rho_i \ge \rho_{\mathrm{cut}} \ge S_K\}$: $\sum d_i/\rho_i^2 \le 1/S_K$ gives $\|T_{R,\mathrm{deep}} - L_{\mathrm{deep}} L_{\mathrm{deep}}^*\|_2 = O(S_K^{-1/2})$ and §18--§19 errors $O(S_K^{-1})$; exceptional sites satisfy $\sum_{i \in E_{\mathrm{deep}}} d_i/\rho_i \le h_{\mathrm{deep}}/S_K$, so §14 and §19 exceptional errors are $O(h_{\mathrm{deep}}/\sqrt{S_K})$ and absorbed by $-(\gamma - 0.4)h_{\mathrm{deep}}$ for large $K$; in §20, $\sum (d_i/\rho_i)|B_{ii} - d_*| \le O(S_K^{-1/2}\sqrt{\mathcal{E}_{\mathrm{deep}}})$; in §22, $\sum_{\sigma_I \ge S_K} U/\sigma_I^{6/5} = O(S_K^{-1/5})$ gives $P_{\mathrm{deep}} \le C S_K^{-1/6}\mathcal{E}_{\mathrm{deep}}^{1/6} \le \frac{c'}{4}\mathcal{E}_{\mathrm{deep}} + C' S_K^{-1/5}$ by Young's inequality; and in §23, the Riemann-sum error is at most $B/S_K = O(S_K^{-1})$.
3. Fix $K$ large and let $n \to \infty$. By Theorem 1(b), $T$ has at least $n$ eigenvalues in $[\lambda_* - n^{-1/4}, \lambda_* + n^{-1/4}]$ with sum $\ge n \lambda_* - O(n^{-5/12})$. Decoupling at $u_{\mathrm{cut}}$, let $\ell = O(K)$ be the number of active eigenvalues on the outer part. Since $\ell = O(K)$ is fixed as $n \to \infty$, the finite-contrast counting hypothesis yields $\rho_{\mathrm{cut}} \ge S_\ell(\lambda_* - n^{-1/4}) = S_\ell - o_n(1)$. The remaining $n - \ell$ active eigenvalues on the deep interior give $\operatorname{tr} g(T_{\mathrm{deep}}) \ge (n - \ell)\lambda_* - o_n(1) - O(K^{-1/2})$. Comparing part 2 with Theorem 4(2) yields $\gamma(A - S_n) - \frac{\gamma}{5} d_* \log(A/S_n) \ge -o_n(1) - O(K^{-1/5})$. Taking $\liminf_{n \to \infty}$ and then $K \to \infty$ gives $S_n - A_n \to 0$. $\square$

---

## 7. Theorem-to-Check Mapping

| Theorem / Claim | Verification in `verify_certificate.py` |
|---|---|
| Theorem 1(a) ($Mp = f/2$, exact $\bar{\lambda} > \lambda_*$, residual bounds, variance identity, $(M^{-1})_{ii} \le 2/\rho_i$, top-$n$ lemma) | Suite 1 (7 exact rational planets over $\mathbb{Q}$ + top-$n$ dominance lemma) |
| Theorem 2 (exact identity for $1/H_i - 5/6$, strict monotonicity $\beta_i < \beta_{i+1}$, $0 < \beta_i - 5/6 < 2/(9 s_i) \le 1/(3(n-i))$, $\ell^2$ bound $< 1/20 < 2/9$) | Suite 2 (exact symbolic identity + 112-bit dyadic intervals for $n \in \{2,3,5,10,25,50,100\}$) |
| Theorem 3(a) ($m=2$ equal-shares polynomial $P(d,r) > 0$, SOS & positive grouping) | Suite 3a (exact $\mathbb{Z}[d,r]$ polynomial factorization & SOS identities) |
| Theorem 3(b) (isolated 2-layer $\lambda_{\max} < h(d_1+d_2, s)$ for all $s \ge 0$) | Suite 3b (exact $\mathbb{Z}[s, d_1, d_2, w]$ expansion: 38+ terms for $A_{11}$, 192+ terms for $\det$) |
| Theorem 3(c) ($k=2$ resonant cluster lower bound $> 3.22 > S_3 - S_1$) | Suite 3c (112-bit interval comparison) |
| Theorem 4 ($0 < r(S_k) < 1/(100 S_k^2)$, telescoping $R(50, 250)$, certified $C_* \in [0.28597197, 0.28604682]$) | Suite 4 (112-bit dyadic interval recursion & exact series `iv_log` for $K = 250$) |
| Fail-closed & adversarial checks (perturbed $M$, flipped gravity, infeasible $m=2$ Hankel rejection, over-tightened bounds) | Suite 5 (8/8 adversarial negative controls + `-O` exit-code-2 guard) |
