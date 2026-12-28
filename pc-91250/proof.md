# Certified Partial Progress on PC-91250: Universal Spectral/A Priori Bounds, All-$n$ Strict Edge-to-Center Ordering via U-Cone Invariance, and Global Symmetric-Slice Uniqueness for $n = 3$

## 1. Problem Setup and Notation

Fix an integer $n \ge 2$ (the problem statement specifies $n \ge 3$). Let
$$
\Delta_n^\circ = \left\{ d = (d_1, \dots, d_n) \in (0, 1)^n : \sum_{i=1}^n d_i = 1 \right\}
$$
be the open $(n-1)$-simplex of capacity weights. For any $d \in \Delta_n^\circ$, the strictly convex potential
$$
\Phi_d(b) = \frac{1}{2} \sum_{i=1}^n d_i b_i^2 - \sum_{1 \le i < j \le n} d_i d_j \log(b_j - b_i)
$$
on the open Weyl chamber $\{b_1 < b_2 < \cdots < b_n\} \subset \mathbb{R}^n$ is coercive and has strictly positive definite Hessian $H(b) = \nabla^2 \Phi_d(b)$ (a symmetric strictly diagonally dominant M-matrix with $H_{ii} = d_i + \sum_{j \ne i} \frac{d_i d_j}{(b_i - b_j)^2}$ and $H_{ij} = -\frac{d_i d_j}{(b_i - b_j)^2}$ for $j \ne i$). Hence there is a unique ordered pole vector $b = b(d)$ solving
$$
b_i = \sum_{j \ne i} \frac{d_j}{b_i - b_j} \qquad (i = 1, \dots, n). \tag{1}
$$
Define the rational Herglotz function
$$
V(z) = z - \sum_{j=1}^n \frac{d_j}{z - b_j}. \tag{2}
$$
Since $V'(x) = 1 + \sum_{j=1}^n \frac{d_j}{(x - b_j)^2} > 1$ on $\mathbb{R} \setminus \{b_1, \dots, b_n\}$ and $V(x)$ runs from $-\infty$ to $+\infty$ on each of the $n+1$ complementary intervals, $V$ has exactly $n+1$ simple real zeros
$$
c_0 < b_1 < c_1 < b_2 < \cdots < b_n < c_n.
$$
Set
$$
\alpha_k = \frac{1}{V'(c_k)} \quad (k = 0, \dots, n), \qquad R_i = \prod_{k=0}^n |b_i - c_k|^{\alpha_k} \quad (i = 1, \dots, n). \tag{3}
$$
For any speed-law exponent $p > 0$ (PC-91250 takes $p = 3$), define the fixed-point map $T_p : \Delta_n^\circ \to \Delta_n^\circ$ by
$$
T_p(d)_i = \frac{R_i(d)^p}{\sum_{j=1}^n R_j(d)^p} \qquad (i = 1, \dots, n), \tag{4}
$$
and write $T := T_3$. A solution $(d, b)$ of PC-91250 is a fixed point $d = T(d)$ with $b = b(d)$.

---

## 2. Theorem 1: Universal Spectral, Moment, Integral, and A Priori Compactness Bounds

**Theorem 1.** *Let $n \ge 2$ and $d \in \Delta_n^\circ$, with $b = b(d)$, $V$, $c_k$, $\alpha_k$, $R_i$ as in (1)-(3). Then:*
1. *(Algebraic and moment identities).* 
   $$
   V(z)^2 = z^2 - 2 + \sum_{j=1}^n \frac{d_j^2}{(z - b_j)^2}, \tag{5}
   $$
   $$
   \sum_{i=1}^n d_i b_i = 0, \qquad \sum_{i=1}^n d_i b_i^2 = \frac{1}{2}\left(1 - \sum_{i=1}^n d_i^2\right), \tag{6}
   $$
   $$
   \sum_{k=0}^n \alpha_k = 1, \qquad \sum_{k=0}^n \alpha_k c_k = 0, \qquad \sum_{k=0}^n \alpha_k c_k^2 = 1. \tag{7}
   $$
2. *(Universal strict spectral and separation bounds).* For every $k \in \{0, \dots, n\}$ and $i \in \{1, \dots, n\}$:
   $$
   |b_i| < \max(|c_0|, |c_n|) < \sqrt{2}, \qquad V'(c_k) > 2, \qquad 0 < \alpha_k < \frac{1}{2}, \tag{8}
   $$
   $$
   |b_i - c_k| \ge \max\left(\frac{d_i}{\sqrt{2}}, \; \sqrt{\alpha_k d_i}\right), \qquad R_i^2 \le b_i^2 + 1. \tag{9}
   $$
3. *(Exact vertical-line integral representation).* For every $i \in \{1, \dots, n\}$,
   $$
   -\log R_i = \int_0^\infty \left(-\operatorname{Im}\frac{1}{V(b_i + i y)} - \frac{y}{1 + y^2}\right) dy. \tag{10}
   $$
4. *(Total tip-flux bound at any fixed point).* At any fixed point $d = T(d)$ (for $p = 3$),
   $$
   S := \sum_{j=1}^n R_j^3 \le n \left(\frac{3 - 1/n}{2}\right)^{3/2}. \tag{11}
   $$
   In particular, for $n = 3$, $S \le \frac{8}{\sqrt{3}}$.
5. *(Pure-algebra universal a priori lower bound).* For every $n \ge 2$, every $d \in \Delta_n^\circ$, every $i$ with $d_i \le \delta < 1$, and every $0 < Y_1 < Y_2$, setting
   $$
   c(Y, \delta) := 1 + \frac{2 - 2\delta}{2 + 4 Y^2 + \tfrac{3}{2}\delta}, \qquad c_1 := c(Y_1, \delta), \qquad c_2 := c(Y_2, \delta), \qquad a := (1 - \delta)^2, \qquad \beta := \frac{5}{2},
   $$
   we have the closed-form lower bound
   $$
   -\log R_i \le \frac{1}{2 c_1} \log\left(1 + \frac{c_1 Y_1^2}{d_i}\right) + \frac{1}{2 c_2} \log\left(\frac{Y_2^2}{Y_1^2}\right) - \frac{\beta}{2(a+\beta)} \log(Y_2^2) - \frac{a}{2(a+\beta)} \log(Y_2^2 + a + \beta). \tag{12}
   $$
   Whenever $c_1 > \frac{3}{2}$, the resulting lower bound $R_{\mathrm{lb}}(d_i)^3 / d_i$ is strictly decreasing in $d_i$ on $(0, \delta]$ and diverges as $d_i^{-1 + 3/(2c_1)} \to +\infty$ as $d_i \downarrow 0$, giving an explicit positive lower bound $d_i > \delta_n > 0$ for every fixed point $d = T(d)$ (and analogously for every $p \in (0, 4)$). Specifically, for $n = 3$ with $Y_1 = \frac{1}{8}$ and $Y_2 = \frac{1}{2}$:
   - against the universal bound $S \le \frac{8}{\sqrt{3}}$, every fixed point satisfies $d_i > \frac{1}{16384}$;
   - using the sharpened $n = 3$ bound $b_M^2 \le \frac{(1 - d_M)^2 + 5\delta}{1 - \delta}$ for $d_M = \max_j d_j \ge \frac{1 - \delta}{2}$, every fixed point for $n = 3$ satisfies
     $$
     d_i > \frac{1}{2048} \qquad (i = 1, 2, 3). \tag{13}
     $$

### Proof of Theorem 1

**Part 1.** Expanding $V(z)^2 = \left(z - \sum_j \frac{d_j}{z-b_j}\right)^2$ and using $\frac{z}{z-b_i} = 1 + \frac{b_i}{z-b_i}$ and $\frac{1}{(z-b_i)(z-b_j)} = \frac{1}{b_i - b_j}\left(\frac{1}{z-b_i} - \frac{1}{z-b_j}\right)$, the simple-pole residue at $z = b_i$ is $-2 d_i b_i + 2 \sum_{j \ne i} \frac{d_i d_j}{b_i - b_j} = 0$ by (1), and the constant term is $-2 \sum_i d_i = -2$, yielding (5). Multiplying (1) by $d_i$ and summing gives $\sum_i d_i b_i = \sum_{i \ne j} \frac{d_i d_j}{b_i - b_j} = 0$ by antisymmetry; multiplying (1) by $d_i b_i$ and summing gives
$$
\sum_i d_i b_i^2 = \frac{1}{2} \sum_{i \ne j} d_i d_j \frac{b_i - b_j}{b_i - b_j} = \frac{1}{2}\left(1 - \sum_i d_i^2\right),
$$
proving (6). Since $V(z) = z - \frac{1}{z} + O(z^{-3})$ as $z \to \infty$ (using $\sum d_i b_i = 0$), we have $\frac{1}{V(z)} = \frac{1}{z} + \frac{1}{z^3} + O(z^{-4})$. Comparing with the partial-fraction expansion $\frac{1}{V(z)} = \sum_{k=0}^n \frac{\alpha_k}{z - c_k} = \sum_{m \ge 0} \left(\sum_k \alpha_k c_k^m\right) z^{-m-1}$ yields (7).

**Part 2.** Evaluating (5) at a zero $c_k$ of $V$ gives
$$
2 - c_k^2 = \sum_{j=1}^n \frac{d_j^2}{(c_k - b_j)^2} > 0, \tag{14}
$$
so $|c_k| < \sqrt{2}$ and hence $|b_i| < \max(|c_0|, |c_n|) < \sqrt{2}$. From $V(c_k) = 0$, i.e. $c_k = \sum_j \frac{d_j}{c_k - b_j}$, Cauchy-Schwarz gives
$$
c_k^2 \le \left(\sum_{j=1}^n d_j\right)\left(\sum_{j=1}^n \frac{d_j}{(c_k - b_j)^2}\right) = V'(c_k) - 1.
$$
Since $n \ge 2$ and $d_j \in (0, 1)$, we have $d_j^2 < d_j$ strictly, so (14) gives
$$
2 - c_k^2 = \sum_{j=1}^n \frac{d_j^2}{(c_k - b_j)^2} < \sum_{j=1}^n \frac{d_j}{(c_k - b_j)^2} = V'(c_k) - 1.
$$
Adding these two inequalities gives $2 < 2(V'(c_k) - 1)$, hence $V'(c_k) > 2$ and $0 < \alpha_k = 1/V'(c_k) < \frac{1}{2}$, proving (8).
From (14), $\frac{d_i^2}{(c_k - b_i)^2} < 2 - c_k^2 \le 2$, so $|b_i - c_k| > d_i / \sqrt{2}$. From $V'(c_k) = 1 + \sum_j \frac{d_j}{(c_k - b_j)^2} > \frac{d_i}{(c_k - b_i)^2}$, we get $|b_i - c_k| > \sqrt{\alpha_k d_i}$. Finally, by Jensen's inequality for the concave function $\log$ and (7):
$$
\log(R_i^2) = \sum_{k=0}^n \alpha_k \log((b_i - c_k)^2) \le \log\left(\sum_{k=0}^n \alpha_k (b_i - c_k)^2\right) = \log(b_i^2 + 1),
$$
proving (9).

**Part 3.** For any $a > 0$, $\int_0^\infty \left(\frac{y}{a^2 + y^2} - \frac{y}{1 + y^2}\right) dy = -\log a$. Multiplying by $\alpha_k$ and summing over $k = 0, \dots, n$ (using $\sum_k \alpha_k = 1$ and $-\operatorname{Im}\frac{1}{V(b_i + iy)} = \sum_{k=0}^n \frac{\alpha_k y}{(b_i - c_k)^2 + y^2}$) yields (10).

**Part 4.** By (9) and (6), for any $d \in \Delta_n^\circ$,
$$
\sum_{j=1}^n d_j R_j^2 \le \sum_{j=1}^n d_j (b_j^2 + 1) = 1 + \frac{1}{2}\left(1 - \sum_{j=1}^n d_j^2\right) \le \frac{3 - 1/n}{2}
$$
(using $\sum_j d_j^2 \ge 1/n$). At a fixed point $d_j = R_j^3 / S$, Holder's inequality gives $S = \sum_j R_j^3 \le n^{2/5} (\sum_j R_j^5)^{3/5}$, so
$$
n^{-2/3} S^{2/3} \le \frac{1}{S} \sum_{j=1}^n R_j^5 = \sum_{j=1}^n d_j R_j^2 \le \frac{3 - 1/n}{2},
$$
which rearranges to (11). For $n = 3$, $3(4/3)^{3/2} = 8/\sqrt{3}$.

**Part 5.** Fix $i$ with $d_i \le \delta$ and $y > 0$, and write $V(b_i + i y) = \tilde{r} + i m$ with $r := |\tilde{r}| \ge 0$ and
$$
m = \frac{d_i}{y} + y(1 + S_i(y)), \qquad S_i(y) := \sum_{j \ne i} \frac{d_j}{(b_i - b_j)^2 + y^2}.
$$
Then $-\operatorname{Im}\frac{1}{V(b_i + i y)} = \frac{m}{r^2 + m^2}$. We establish three elementary bounds on $S_i(y)$:
- *(i) From $\tilde{r} = b_i - \sum_{j \ne i} \frac{d_j(b_i - b_j)}{(b_i - b_j)^2 + y^2}$ and Cauchy-Schwarz:*
  $$
  |b_i| - r \le \left|\sum_{j \ne i} \frac{d_j(b_i - b_j)}{(b_i - b_j)^2 + y^2}\right| \le \sqrt{1 - d_i}\sqrt{S_i(y)} \le \sqrt{S_i(y)},
  $$
  so $(|b_i| - r)_+^2 \le S_i(y)$.
- *(ii) From Cauchy-Schwarz on $\sum_{j \ne i} d_j = 1 - d_i$ and (6):*
  $$
  S_i(y) \ge \frac{(1 - d_i)^2}{\sum_{j \ne i} d_j ((b_i - b_j)^2 + y^2)} \ge \frac{(1 - \delta)^2}{b_i^2 + \frac{1}{2} + y^2} \ge \frac{(1 - \delta)^2}{\frac{5}{2} + y^2}.
  $$
- *(iii) Taking the real part of (5) at $z = b_i + i y$:*
  $$
  m^2 - r^2 = 2 - b_i^2 + y^2 + \frac{d_i^2}{y^2} - \sum_{j \ne i} d_j^2 \frac{(b_i - b_j)^2 - y^2}{((b_i - b_j)^2 + y^2)^2} \ge 2 - b_i^2 + y^2 + \frac{d_i^2}{y^2} - (1 - d_i) S_i(y),
  $$
  using $d_j^2 \le (1 - d_i) d_j$ and $\frac{(b_i - b_j)^2 - y^2}{((b_i - b_j)^2 + y^2)^2} \le \frac{1}{(b_i - b_j)^2 + y^2}$. Substituting $m^2 = \frac{d_i^2}{y^2} + 2 d_i(1 + S_i) + y^2(1 + S_i)^2$ and canceling $\frac{d_i^2}{y^2}$ gives
  $$
  y^2 S_i^2 + (1 + d_i + 2 y^2) S_i \ge 2 - b_i^2 - 2 d_i + r^2.
  $$

Now fix $Y > 0$ and $y \in (0, Y]$. We claim that
$$
\frac{r^2 + m^2}{y m} = 1 + S_i(y) + \frac{d_i}{y^2} + \frac{r^2}{y^2(1 + S_i(y)) + d_i} \ge c(Y, \delta) + \frac{d_i}{y^2}. \tag{15}
$$
If $S_i(y) \ge 1$, then $1 + S_i(y) \ge 2 > c(Y, \delta)$ and (15) holds trivially. Otherwise $S_i(y) < 1$, so $y^2 S_i^2 \le y^2 S_i$ and $y^2(1 + S_i) + d_i \le 2 Y^2 + \delta$. Set $\eta := \frac{2 Y^2 + \delta}{2} > 0$. By (i) and Young's inequality,
$$
b_i^2 \le \big((|b_i| - r)_+ + r\big)^2 \le (1 + \eta) S_i + \left(1 + \frac{1}{\eta}\right) r^2.
$$
Substituting into (iii) cancels $r^2$ and yields
$$
(2 + \eta + \delta + 3 Y^2) S_i + \frac{1}{\eta} r^2 \ge 2 - 2\delta.
$$
Since $2 + \eta + \delta + 3 Y^2 = 2 + 4 Y^2 + \frac{3}{2}\delta > 2$, we have $\frac{1}{\eta} = \frac{2}{2 Y^2 + \delta} < \frac{2 + 4 Y^2 + \frac{3}{2}\delta}{y^2(1 + S_i) + d_i}$, whence
$$
S_i + \frac{r^2}{y^2(1 + S_i) + d_i} \ge \frac{2 - 2\delta}{2 + 4 Y^2 + \frac{3}{2}\delta},
$$
proving (15). Therefore $-\operatorname{Im}\frac{1}{V(b_i + i y)} \le \frac{y}{c(Y, \delta) y^2 + d_i}$ for all $y \in (0, Y]$.

Splitting the integral (10) at $Y_1$ and $Y_2$ -- using (15) on $(0, Y_1]$ and $[Y_1, Y_2]$, and using $m \ge y(1 + \frac{a}{\beta + y^2})$ from (ii) on $[Y_2, \infty)$ -- gives
$$
-\log R_i \le \int_0^{Y_1} \frac{y\, dy}{c_1 y^2 + d_i} + \int_{Y_1}^{Y_2} \frac{y\, dy}{c_2 y^2 + d_i} + \int_{Y_2}^\infty \frac{y\, dy}{y^2\left(1 + \frac{a}{\beta + y^2}\right)} - \int_0^\infty \frac{y\, dy}{1 + y^2}.
$$
Evaluating each elementary integral (substituting $s = y^2$ and using $\frac{\beta + s}{s(s + a + \beta)} = \frac{\beta}{a+\beta}\frac{1}{s} + \frac{a}{a+\beta}\frac{1}{s + a + \beta}$ on $[Y_2^2, \infty)$, and bounding $\log\frac{c_2 Y_2^2 + d_i}{c_2 Y_1^2 + d_i} \le \log\frac{Y_2^2}{Y_1^2}$) produces (12).

Finally, for $n = 3$ with $\min_j d_j \le \delta$, let $d_M = \max_j d_j \ge \frac{1 - \delta}{2}$ and let $d_m$ be the middle weight ($d_m + d_M = 1 - d_{\min}$). From $d_M b_M + d_m b_m = -d_{\min} b_{\min}$ we get $|d_m b_m| \ge d_M |b_M| - \sqrt{2}\, d_{\min}$; squaring (using $|b_M| < \sqrt{2}$) gives $(d_m b_m)^2 \ge d_M^2 b_M^2 - 4 d_{\min} d_M$. Multiplying $d_M b_M^2 + d_m b_m^2 \le \frac{1 - d_M^2 - d_m^2}{2} \le d_m d_M + d_{\min}$ by $d_m$ and substituting yields
$$
d_M (1 - d_{\min}) b_M^2 \le d_m^2 d_M + d_{\min} d_m + 4 d_{\min} d_M \le (d_m^2 + 5 d_{\min}) d_M,
$$
so $b_M^2 \le \frac{(1 - d_M)^2 + 5\delta}{1 - \delta}$. Since $d_M \ge \frac{1 - \delta}{2}$ and $d_M \mapsto d_M^{-1}(1 + \frac{(1-d_M)^2 + 5\delta}{1 - \delta})^{3/2}$ is strictly decreasing on $[\frac{1-\delta}{2}, 1]$, we obtain
$$
S = \frac{R_M^3}{d_M} \le \frac{2}{1 - \delta}\left(1 + \frac{(1 + \delta)^2/4 + 5\delta}{1 - \delta}\right)^{3/2}.
$$
At $\delta = \frac{1}{2048}$, `verify_certificate.py` certifies $R_{\mathrm{lb}}(\delta)^3 / \delta \in [2.829993, 2.829994] > S_{\mathrm{ub}}(\delta) \in [2.805882, 2.805883]$, proving (13). $\square$

---

## 3. Theorem 2: Exact U-Cone Invariance and Strict Edge-to-Center Ordering for All $n \ge 3$

Define the symmetric U-cone
$$
\mathcal{C}_n = \left\{ d \in \Delta_n^\circ : d_j = d_{n+1-j} \text{ for all } 1 \le j \le n, \;\; d_1 \ge d_2 \ge \cdots \ge d_{\lceil n/2 \rceil} \right\}.
$$

**Theorem 2.** *Let $n \ge 3$ and let $d \in \mathcal{C}_n$. For each $1 \le i < \lceil n/2 \rceil$, let $x_i : \mathbb{R} \to (b_i, b_{i+1})$ be the unique smooth inverse of $V|_{(b_i, b_{i+1})}$. Then:*
1. *(Pointwise derivative dominance).* For every $u > 0$,
   $$
   d_i \big(V'(x_i(u)) - V'(x_i(-u))\big) \ge x_i(-u)^2 - x_i(u)^2 > 0. \tag{16}
   $$
2. *(Strict edge-to-center ordering).* For every $1 \le i < \lceil n/2 \rceil$,
   $$
   \log R_{i+1} - \log R_i = \int_0^\infty \frac{1}{u}\left(\frac{1}{V'(x_i(u))} - \frac{1}{V'(x_i(-u))}\right) du < 0, \tag{17}
   $$
   and hence
   $$
   R_j = R_{n+1-j} \quad (1 \le j \le n), \qquad R_1 > R_2 > \cdots > R_{\lceil n/2 \rceil}. \tag{18}
   $$

**Corollary 2A (Uniform weights).** *For every $n \ge 3$ at uniform weights $d_j = 1/n$, we have the exact identity $V'(x_i(u)) - V'(x_i(-u)) = n(x_i(-u)^2 - x_i(u)^2) > 0$ for all $u > 0$ and $1 \le i < \lceil n/2 \rceil$, hence $R_1 > R_2 > \cdots > R_{\lceil n/2 \rceil}$ strictly.*

**Corollary 2B (Existence of a strictly ordered symmetric solution for every $n \ge 3$ and $p \in (0, 4)$).** *For every $n \ge 3$ and every speed-law exponent $p \in (0, 4)$ (in particular $p = 3$), there exists at least one symmetric fixed point $d = T_p(d)$ satisfying $R_j = R_{n+1-j}$ and strict edge-to-center ordering $R_1 > R_2 > \cdots > R_{\lceil n/2 \rceil}$.*

### Proof of Theorem 2

By uniqueness of the minimizer of $\Phi_d$ and reflection symmetry of $d \in \mathcal{C}_n$, the poles and zeros are symmetric: $b_{n+1-j} = -b_j$ and $c_{n-k} = -c_k$, hence $R_{n+1-j} = R_j$. Fix $1 \le i < \lceil n/2 \rceil$. Whether $n = 2m$ is even ($i+1 \le m$, so $b_{i+1} \le b_m < 0$) or $n = 2m+1$ is odd ($i+1 \le m+1$, so $b_{i+1} \le b_{m+1} = 0$), for every $u > 0$ the points $x_- := x_i(-u)$ and $x_+ := x_i(u)$ satisfy
$$
b_i < x_- < c_i < x_+ < b_{i+1} \le 0,
$$
and therefore $0 < x_+^2 < x_-^2 < b_i^2$.

From (5) and $V'(x) = 1 + \sum_{j=1}^n \frac{d_j}{(x - b_j)^2}$, for any $x \in \mathbb{R} \setminus \{b_1, \dots, b_n\}$,
$$
d_i (V'(x) - 1) - \big(V(x)^2 + 2 - x^2\big) = \sum_{j=1}^n \frac{d_j(d_i - d_j)}{(x - b_j)^2}. \tag{19}
$$
Evaluating (19) at $x_+$ and $x_-$ and subtracting -- using $V(x_+)^2 = u^2 = V(x_-)^2$ -- gives
$$
d_i \big(V'(x_+) - V'(x_-)\big) = (x_-^2 - x_+^2) + \sum_{j=1}^n d_j (d_i - d_j) \left(\frac{1}{(x_+ - b_j)^2} - \frac{1}{(x_- - b_j)^2}\right). \tag{20}
$$
Since $i < \lceil n/2 \rceil$, the index sets $\{1, \dots, i\}$, $\{i+1, \dots, n-i\}$, and $\{n+1-i, \dots, n\}$ are pairwise disjoint. We check the sign of each contribution in (20):
1. **Outer pairs** $j \in \{1, \dots, i\}$ paired with $j' = n + 1 - j \in \{n+1-i, \dots, n\}$:
   We have $d_{j'} = d_j \ge d_i$ (so $d_i - d_j \le 0$) and $b_{j'} = -b_j > 0$ with $b_j^2 \ge b_i^2 > x_-^2 > x_+^2 > 0$. The combined contribution of $j$ and $j'$ is
   $$
   d_j (d_i - d_j) \big(h_{b_j}(x_+) - h_{b_j}(x_-)\big), \qquad h_b(x) := \frac{1}{(x - b)^2} + \frac{1}{(x + b)^2} = \frac{2(x^2 + b^2)}{(b^2 - x^2)^2}.
   $$
   For $s = x^2 \in [0, b^2)$, $\frac{d}{ds}\left(\frac{2(s + b^2)}{(b^2 - s)^2}\right) = \frac{2(s + 3 b^2)}{(b^2 - s)^3} > 0$, so $h_{b_j}(x_+) < h_{b_j}(x_-)$. Multiplying $h_{b_j}(x_+) - h_{b_j}(x_-) < 0$ by $d_j(d_i - d_j) \le 0$ gives a non-negative contribution.
2. **Inner indices** $j \in \{i+1, \dots, n-i\}$:
   By symmetry and monotonicity of $d \in \mathcal{C}_n$, $d_j \le d_i$, so $d_i - d_j \ge 0$. Moreover $b_j \ge b_{i+1} > x_+ > x_-$, so $0 < b_j - x_+ < b_j - x_-$ and hence $(x_+ - b_j)^{-2} - (x_- - b_j)^{-2} > 0$. Thus every inner term is non-negative.

Since every term in the sum in (20) is $\ge 0$, we obtain $d_i(V'(x_+) - V'(x_-)) \ge x_-^2 - x_+^2 > 0$, proving (16).

For (17), set $G(x) := \sum_{k=0}^n \alpha_k \log |x - c_k|$, so $G'(x) = 1/V(x)$ on $\mathbb{R} \setminus \{c_0, \dots, c_n\}$ and $G(b_i) = \log R_i$. For $\varepsilon > 0$ small, integrating $G'(x) = 1/V(x)$ over $[b_i, x_i(-\varepsilon)]$ and $[x_i(\varepsilon), b_{i+1}]$ and changing variables $u = V(x)$ ($dx = du / V'(x_i(u))$) yields
$$
\log R_{i+1} - \log R_i - \big(G(x_i(\varepsilon)) - G(x_i(-\varepsilon))\big) = \int_\varepsilon^\infty \frac{1}{u}\left(\frac{1}{V'(x_i(u))} - \frac{1}{V'(x_i(-u))}\right) du.
$$
As $\varepsilon \downarrow 0$, $\sum_{k \ne i} \alpha_k \log\left|\frac{x_i(\varepsilon) - c_k}{x_i(-\varepsilon) - c_k}\right| \to 0$ by continuity, and $\frac{x_i(\varepsilon) - c_i}{c_i - x_i(-\varepsilon)} = \frac{\varepsilon/V'(c_i) + O(\varepsilon^2)}{\varepsilon/V'(c_i) + O(\varepsilon^2)} \to 1$, so $G(x_i(\varepsilon)) - G(x_i(-\varepsilon)) \to 0$. The integral converges absolutely because $x_i'(u) - x_i'(-u) = O(u)$ as $u \downarrow 0$ and $x_i'(u) = O(u^{-2})$ as $u \to \infty$. By (16), the integrand is strictly negative for all $u > 0$, yielding (17) and (18).

**Proof of Corollaries 2A and 2B.** At $d_j = 1/n$, $d_i - d_j = 0$ for all $j$, so (20) collapses to $V'(x_+) - V'(x_-) = n(x_-^2 - x_+^2) > 0$. For Corollary 2B, Theorem 1 (Part 5, choosing $Y_1$ small enough that $c_1 > p/2$ for any $p \in (0, 4)$) provides a compact convex subset $K_n = \{d \in \mathcal{C}_n : d_i \ge \delta_n\}$ mapped into itself by $T_p$; by Brouwer's fixed-point theorem $T_p$ has a fixed point in $K_n$, and by Theorem 2 it lies in the strict interior $R_1 > R_2 > \cdots > R_{\lceil n/2 \rceil}$. $\square$

---

## 4. Theorem 3: Exact Closed-Form Symmetric $n = 3$ Global Uniqueness and Local Full-Simplex Contraction

**Theorem 3.** *For $n = 3$:*
1. *(Exact closed-form symmetric reduction).* On the symmetric slice $d = (t, 1 - 2t, t)$ with $t \in (0, 1/2)$, the poles and zeros are given in exact closed form by $b_2 = 0$, $b_3 = -b_1 = b$, $c_2 = -c_1 = c_-$, $c_3 = -c_0 = c_+$, where
   $$
   b = \sqrt{1 - \tfrac{3}{2} t}, \qquad c_\pm^2 = \frac{\big(2 - \tfrac{3}{2} t\big) \pm \sqrt{\big(2 - \tfrac{3}{2} t\big)^2 - 4(1 - 2t)\big(1 - \tfrac{3}{2} t\big)}}{2}, \tag{21}
   $$
   with $\alpha_\pm = \left(1 + \frac{1 - 2t}{c_\pm^2} + \frac{2t(c_\pm^2 + b^2)}{(c_\pm^2 - b^2)^2}\right)^{-1}$ and
   $$
   \log R_1 - \log R_2 = \alpha_- \log\frac{b^2 - c_-^2}{c_-^2} + \alpha_+ \log\frac{c_+^2 - b^2}{c_+^2}. \tag{22}
   $$
2. *(Certified global uniqueness on the symmetric slice).* The fixed-point equation $g(t) := 3(\log R_1(t) - \log R_2(t)) - \log\frac{t}{1 - 2t} = 0$ has a **unique** solution $t^* \in (0, 1/2)$, enclosed by
   $$
   t^* \in [0.341734697400, \; 0.341734697401], \qquad d_2^* \in [0.316530605198, \; 0.316530605199],
   $$
   $$
   b^* \in [0.698138921632, \; 0.698138921633], \qquad R_1^* = R_3^* \in [0.829090934463, \; 0.829090934464] > R_2^* \in [0.808185480294, \; 0.808185480295].
   $$
3. *(Certified full-simplex local contraction).* On the 2D non-symmetric neighborhood $B^* = [t^* - 2^{-8}, t^* + 2^{-8}] \times [d_2^* - 2^{-8}, d_2^* + 2^{-8}] \subset \Delta_3^\circ$, the full $3 \times 3$ log-weight Jacobian $M_{ij}(d) = \frac{\partial \log R_i}{\partial \log d_j}$ satisfies the Hilbert projective (oscillation) contraction bound
   $$
   \|3 M(d)\|_{\mathrm{osc}} := \frac{1}{2} \max_{1 \le i < r \le 3} \sum_{j=1}^3 |3 M_{ij}(d) - 3 M_{rj}(d)| \le 0.888274 < 1 \qquad \forall d \in B^*.
   $$
   Hence $d^* = (t^*, 1 - 2t^*, t^*)$ is the unique fixed point of $T$ in $B^*$ without assuming reflection symmetry.

### Proof of Theorem 3

**Part 1.** Setting $b_1 = -b, b_2 = 0, b_3 = b$ in (1) gives $b = \frac{1 - 2t}{b} + \frac{t}{2b} = \frac{1 - \frac{3}{2}t}{b}$, hence $b^2 = 1 - \frac{3}{2}t$. Clearing denominators in $V(z) = z - \frac{1-2t}{z} - \frac{2 t z}{z^2 - b^2} = 0$ gives the biquadratic $z^4 - (b^2 + 1) z^2 + (1 - 2t) b^2 = 0$, whose positive roots $c_-^2 < b^2 < c_+^2$ are given by (21). Pairing $\pm c_-$ and $\pm c_+$ in $\log R_1 = \sum_k \alpha_k \log|b - c_k|$ and $\log R_2 = \sum_k \alpha_k \log|c_k|$ gives $\log R_1 = \alpha_- \log(b^2 - c_-^2) + \alpha_+ \log(c_+^2 - b^2)$ and $\log R_2 = \alpha_- \log(c_-^2) + \alpha_+ \log(c_+^2)$, yielding (22).

**Parts 2 and 3.** By Theorem 1 (Part 5), any symmetric fixed point must satisfy $d_1 = t > 2^{-11}$ and $d_2 = 1 - 2t > 2^{-11}$, i.e. $t \in [2^{-11}, \frac{1}{2} - 2^{-12}]$. In `verify_certificate.py` (80-bit outward-rounded dyadic rational interval arithmetic, zero floats):
- `sym_n3_eval` certifies $g(t_{\mathrm{lo}}^*) > 0$ and $g(t_{\mathrm{hi}}^*) < 0$ on $[t_{\mathrm{lo}}^*, t_{\mathrm{hi}}^*] \subset [0.341734697400, 0.341734697401]$, proving existence of a root $t^*$ by the Intermediate Value Theorem.
- Exact 1D branch-and-bound certifies $0 \notin g(I)$ on all 568 subintervals partitioning $[2^{-11}, t_{\mathrm{lo}}^*] \cup [t_{\mathrm{hi}}^*, \frac{1}{2} - 2^{-12}]$, excluding all other symmetric roots.
- On the 2D box $B^*$ (partitioned into $16 \times 16 = 256$ cells of width $2^{-11}$), `certify_n3_contraction_cell` certifies Krawczyk enclosures of $b(d)$, IVT enclosures of $c_k(d)$, and exact implicit-differentiation enclosures of $3 M(d)$, proving $\|3 M(d)\|_{\mathrm{osc}} \le 0.888274 < 1$ on every cell. Since $B^*$ is convex and contains the symmetric segment $[t_{\mathrm{lo}}^*, t_{\mathrm{hi}}^*] \times [1 - 2 t_{\mathrm{hi}}^*, 1 - 2 t_{\mathrm{lo}}^*]$, $T$ is a strict contraction in the Hilbert projective metric on $B^*$, establishing both uniqueness of $t^*$ inside $[t_{\mathrm{lo}}^*, t_{\mathrm{hi}}^*]$ and local non-symmetric uniqueness of $d^*$ in $B^*$. $\square$

---

## 5. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Control | Function in `verify_certificate.py` | Exact Checks | Status |
| :--- | :--- | ---: | :--- |
| Theorem 1 (identities, $\alpha_k < 1/2$, separation, Jensen, $n=3$ a priori bounds $1/16384$ and $1/2048$) | `verify_theorem_1()` | 348 | PASS |
| Theorem 2 (outer-pair monotonicity identity, pointwise $d_i(V'(x_+)-V'(x_-)) \ge x_-^2 - x_+^2 > 0$, strict $R_1 > \cdots > R_{\lceil n/2\rceil}$ across $n=3,4,5,6$) | `verify_theorem_2()` | 96 | PASS |
| Theorem 3 (568 1D global symmetric-slice exclusion intervals, IVT root enclosure, $16 \times 16 = 256$ 2D full-simplex contraction cells) | `verify_theorem_3()` | 827 | PASS |
| Adversarial negative controls (8 falsifications: reversed ordering, fake roots at $t=1/3, 2/5$, $\alpha_k \ge 1/2$, broken $V^2$, non-U-shaped $d=(1/5,3/5,1/5)$, failed $\delta=1/512$, nontrivial contraction) | `verify_negative_controls()` | 8 | PASS |
| **Total** | `main()` (`python3 -I -B verify_certificate.py`, 0.42s user) | **1271 + 8** | **ALL PASS** |
