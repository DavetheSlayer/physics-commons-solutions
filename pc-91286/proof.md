# Certified Partial Progress on PC-91286: Improved Upper Bound, 36x Sharper Prefix-Memory Lower Bound, and Structural Barriers for Growing Harmonic Thermal Insulators

**Problem:** Physics Commons PC-91286 (Issue #11453, *Can a growing harmonic thermal insulator approach the log-transmission bound on material changes?*)  
**Status:** Certified Partial Progress (4 unconditional theorems; all numerical constants and algebraic identities verified by `verify_certificate.py` in pure-Python stdlib exact integer / 96-bit outward-rounded dyadic rational interval arithmetic, zero floating-point operations).

---

## 1. Setup and Exact Definitions

Let $(a_i)_{i \ge 1} \in \{1, 2\}^{\mathbb{N}}$ be an infinite binary word. For each $0 < \theta < \pi$ and $a \in \{1, 2\}$, define the $SL(2, \mathbb{R})$ cell transfer matrix
$$
M_a(\theta) = \begin{pmatrix} \cos\theta & a^{-1}\sin\theta \\ -a\sin\theta & \cos\theta \end{pmatrix},
\qquad P_N(\theta) = M_{a_N}(\theta) \cdots M_{a_1}(\theta),
$$
the power transmission
$$
T_N(\theta) = \frac{4}{2 + \|P_N(\theta)\|_F^2} \in (0, 1],
$$
and the normalized classical thermal conductance and unweighted phase mean
$$
G_N = \frac{1}{2} \int_0^\pi T_N(\theta) \cos(\theta/2)\, d\theta,
\qquad U_N = \frac{1}{\pi} \int_0^\pi T_N(\theta)\, d\theta.
$$
By the symmetry $M_a(\pi - \theta) = -K M_a(\theta) K$ with $K = \mathrm{diag}(1, -1)$, we have $T_N(\pi - \theta) = T_N(\theta)$, whence
$$
\frac{\pi}{4} U_N \le G_N \le \frac{\pi \sqrt{2}}{4} U_N.
\tag{1.1}
$$
Let $J_N$ count unequal adjacent pairs in $(1, a_1, \dots, a_N, 1)$, including both contacts with the type-1 leads. Define
$$
\Gamma := \log\!\left(\frac{9}{8}\right),
\qquad \mathcal{C} := \inf_{(a_i) : \sup_{N \ge 1} N G_N < \infty} \limsup_{N \to \infty} \frac{J_N}{\log N}.
$$
Setting $S_a = \mathrm{diag}(\sqrt{a}, 1/\sqrt{a})$ and $R(\theta) = M_1(\theta)$, we have $M_a(\theta) = S_a^{-1} R(\theta) S_a$. In the unitary lead-wave basis with columns $(1, \pm i)^t / \sqrt{2}$, each impedance jump $D = \mathrm{diag}(\sqrt{2}, 1/\sqrt{2})$ or $D^{-1}$ becomes
$$
D_{\pm} = g \begin{pmatrix} 1 & \pm \rho \\ \pm \rho & 1 \end{pmatrix},
\qquad g = \frac{3}{\sqrt{8}}, \quad \rho = \frac{1}{3}, \quad g^2 = \frac{9}{8} = e^\Gamma, \quad 1 - \rho^2 = \frac{8}{9} = e^{-\Gamma}.
$$
For a terminated prefix of length $N$ with $J = J_N$ jumps at $0 \le t_1 < \dots < t_J \le N$ and run lengths $\ell_i = t_i - t_{i-1}$ ($t_0 = 0$), the disk-variable ($z = e^{-2i\theta}$) recurrence $A_0 = 1, B_0 = 0$,
$$
A_i(z) = A_{i-1}(z) - \rho z^{\ell_i} B_{i-1}(z),
\qquad B_i(z) = \rho A_{i-1}(z) - z^{\ell_i} B_{i-1}(z),
\tag{1.2}
$$
produces polynomials $A_J, B_J$ with $A_J(0) = 1$, $A_J$ zero-free on $\overline{\mathbb{D}}$, $|A_J(z)|^2 - |B_J(z)|^2 = (1 - \rho^2)^J = e^{-\Gamma J}$ on $|z| = 1$, and
$$
T_N(\theta) = e^{-\Gamma J_N} |f_N(e^{-2i\theta})|^2,
\qquad f_N(z) := \frac{1}{A_J(z)} \in H^2(\mathbb{D}),
\qquad \|f_N\|_{H^2}^2 = e^{\Gamma J_N} U_N.
\tag{1.3}
$$

The proposer's baseline (Zhang and Cui, 2026) established:
- $\Gamma^{-1} = 8.49018701\ldots \le \mathcal{C} \le b_*^{-1} = 33.71259722\ldots$, where $b_* = -\log \Lambda$ and $\Lambda = \Psi(D) \in (0.9707731117, 0.9707731118)$;
- the prefix-memory inequality $e^{\Gamma J_N} G_N \ge d_* \sum_{1 \le 2^j \le N} 2^{-j} e^{\Gamma J_{2^j}}$ with $d_* = \frac{\pi}{9 e^4 (3 + 2\sqrt{2})} \in (0.0010969278, 0.0010969279)$.

We prove four unconditional theorems that strictly improve both sides of these bounds and characterize the exact mathematical barriers of both proof methods.

---

## 2. Theorem 1: Scaled-Block Double-Average Upper Bound

For any $P \in SL(2, \mathbb{R})$ and $e_u = (\cos u, \sin u)^t$, define
$$
\Psi(P) := \frac{1}{\pi} \int_0^\pi \|P e_u\|^{-1}\, du,
\qquad \mathcal{F}(P) := \frac{1}{\pi} \int_0^\pi \Psi(P(\theta))\, d\theta.
$$
As proved in Section 4 (Theorem 3), $\Psi(P) = \sqrt{T(P)} / \mathrm{AGM}(1, \sqrt{T(P)}) \in (0, 1]$, and $\frac{1}{4} T(P) \le s(P)^{-2} \le \Psi(P)^2 \le \Psi(P) \le 1$.

**Theorem 1 (Scaled-Block Double-Average Upper Bound).** *Let $W \in \{1, 2\}^n$ be any finite word starting and ending in material $2$, with $J_0 \ge 2$ terminated jumps in $(1, W, 1)$ (so $J_0$ is even). Define*
$$
\bar{\Psi}(W) := \frac{1}{\pi} \int_0^\pi \Psi(M_W(\theta))\, d\theta < 1.
$$
*Then for every $0 < b < -\log \bar{\Psi}(W)$, there exists an infinite word $(a_i)_{i \ge 1} \in \{1, 2\}^{\mathbb{N}}$ with $\sup_{N \ge 1} N G_N < \infty$ and $J_N = \frac{J_0}{b} \log N + O_{W, b}(1)$ for all $N \ge 1$. Consequently,*
$$
\mathcal{C} \le \frac{J_0}{-\log \bar{\Psi}(W)}.
\tag{2.1}
$$
*In particular, certifying three explicit finite words yields the unconditional strict improvements over $b_*^{-1} \in (33.71259722, 33.71259723)$:*
1. *$W_4 = 221222$ ($J_0 = 4$, length $6$, internal runs $[2, 1, 3]$): $\bar{\Psi}(W_4) \in [0.8871254, 0.8877986] < \Lambda^4$, giving $\mathcal{C} \le 33.61050$.*
2. *$W_{16}$ ($J_0 = 16$, length $69$, internal runs $[6, 7, 5, 1, 4, 3, 2, 7, 8, 6, 2, 5, 5, 3, 5]$): $\bar{\Psi}(W_{16}) \in [0.6095642, 0.6124855]$, giving $\mathcal{C} \le 32.63774$.*
3. *$W_{20}$ ($J_0 = 20$, length $97$, internal runs $[6, 7, 5, 1, 4, 3, 2, 7, 8, 10, 5, 5, 3, 5, 1, 8, 9, 5, 3]$): $\bar{\Psi}(W_{20}) \in [0.5360188, 0.5382681]$, giving*
$$
\mathcal{C} \le 32.28939 < 33.71259722 < b_*^{-1}.
\tag{2.2}
$$

### Proof of Theorem 1

**Step 1 (Cell replication and transfer matrix scaling).** For any integer $k \ge 1$, let $W_{[k]} \in \{1, 2\}^{kn}$ be obtained by replacing each cell of $W$ by $k$ identical consecutive cells. Since $M_a(\theta)^k = S_a^{-1} R(\theta)^k S_a = S_a^{-1} R(k\theta) S_a = M_a(k\theta)$, we have the exact identity
$$
M_{W_{[k]}}(\theta) = M_W(k\theta).
$$
Moreover, cell replication preserves every internal run boundary and both endpoint types (both $2$), so $(1, W_{[k]}, 1)$ still has exactly $J_0$ jumps.

**Step 2 (Double-average contraction lemma).** Let $h_W(\phi, v) := \|M_W(\phi) e_v\|^{-1}$. Because $M_a(\phi + \pi) = -M_a(\phi)$ implies $M_W(\phi + \pi) = (-1)^n M_W(\phi)$ and $e_{v+\pi} = -e_v$, $h_W$ is continuous and $(\pi, \pi)$-biperiodic on $\mathbb{R}^2$, with mean
$$
\frac{1}{\pi^2} \int_0^\pi \int_0^\pi h_W(\phi, v)\, d\phi\, dv = \frac{1}{\pi} \int_0^\pi \Psi(M_W(\phi))\, d\phi = \bar{\Psi}(W).
$$
Fix $\varepsilon > 0$. By two-dimensional Fejér approximation, there exist $H \in \mathbb{N}$ and a trigonometric polynomial
$$
q(\phi, v) = \bar{\Psi}(W) + \sum_{\substack{|m_1|, |m_2| \le H \\ (m_1, m_2) \ne (0, 0)}} c_{m_1, m_2} e^{2i(m_1 \phi + m_2 v)}
$$
such that $|h_W(\phi, v) - q(\phi, v)| \le \varepsilon / 4$ uniformly on $\mathbb{R}^2$. For any integer $L \ge 1$ and any $\theta \in (0, \pi)$, averaging $q(k\theta, v - \ell\theta)$ over $(k, \ell) \in \{L, \dots, 2L-1\}^2$ gives
$$
\frac{1}{L^2} \sum_{k=L}^{2L-1} \sum_{\ell=L}^{2L-1} e^{2i m_1 k\theta + 2i m_2 (v - \ell\theta)}
= e^{2i m_2 v} \left(\frac{1}{L} \sum_{k=L}^{2L-1} e^{2i m_1 k\theta}\right) \left(\frac{1}{L} \sum_{\ell=L}^{2L-1} e^{-2i m_2 \ell\theta}\right).
$$
For every $(m_1, m_2) \ne (0, 0)$, at least one of $|m_1|, |m_2|$ lies in $\{1, \dots, H\}$; call it $m$. Since $\left|\frac{1}{L}\sum_{r=L}^{2L-1} e^{2i m r \theta}\right| \le \min\{1, (L|\sin(m\theta)|)^{-1}\}$ and the other factor has modulus at most $1$, the modulus of the product is at most $\min\{1, (L|\sin(m\theta)|)^{-1}\}$.

Set $K := \frac{4}{\varepsilon} \sum_{(m_1, m_2) \ne (0, 0)} |c_{m_1, m_2}| + 1$ and define the exceptional set
$$
E_L := \bigcup_{m=1}^H \left\{\theta \in (0, \pi) : |\sin(m\theta)| < \frac{K}{L}\right\}.
$$
For each $m \ge 1$, the periodicity of $|\sin(m\theta)|$ and the inequality $|\sin u| \ge \frac{2}{\pi} \min(u, \pi - u)$ on $[0, \pi]$ give
$$
\frac{1}{\pi} \left|\left\{\theta \in (0, \pi) : |\sin(m\theta)| < \frac{K}{L}\right\}\right| \le \frac{K}{L},
$$
so $\frac{1}{\pi} |E_L| \le \frac{HK}{L} =: \frac{C_{W, \varepsilon}}{L}$. For every $\theta \in (0, \pi) \setminus E_L$ and every $v \in \mathbb{R}$,
$$
\frac{1}{L^2} \sum_{k=L}^{2L-1} \sum_{\ell=L}^{2L-1} h_W(k\theta, v - \ell\theta)
\le \bar{\Psi}(W) + \frac{\varepsilon}{2} + \frac{1}{K} \sum_{(m_1, m_2) \ne (0,0)} |c_{m_1, m_2}|
\le \bar{\Psi}(W) + \varepsilon.
$$
Now let $P(\theta)$ be any continuous $SL(2, \mathbb{R})$-valued function on $[0, \pi]$. Writing $P(\theta) e_u = \|P(\theta) e_u\| e_{v(\theta, u)}$, we have $R(\ell\theta) P(\theta) e_u = \|P(\theta) e_u\| e_{v(\theta, u) - \ell\theta}$, so
$$
\|M_W(k\theta) R(\ell\theta) P(\theta) e_u\|^{-1} = \|P(\theta) e_u\|^{-1} h_W(k\theta, v(\theta, u) - \ell\theta).
$$
Integrating over $u \in [0, \pi]$ and $\theta \in [0, \pi]$, using the bound above off $E_L$ and the universal bound $\Psi \le 1$ on $E_L$, gives
$$
\frac{1}{L^2} \sum_{k=L}^{2L-1} \sum_{\ell=L}^{2L-1} \mathcal{F}(M_{W_{[k]}} R(\ell\theta) P) \le (\bar{\Psi}(W) + \varepsilon) \mathcal{F}(P) + \frac{C_{W, \varepsilon}}{L}.
$$
Choosing a minimizer $(k, \ell) \in \{L, \dots, 2L-1\}^2$ yields a deterministic pair satisfying
$$
\mathcal{F}(M_{W_{[k]}} R(\ell\theta) P) \le (\bar{\Psi}(W) + \varepsilon) \mathcal{F}(P) + \frac{C_{W, \varepsilon}}{L}.
\tag{2.3}
$$

**Step 3 (Infinite word construction and control of all partial cuts).** Fix $0 < b < -\log \bar{\Psi}(W)$ and choose $\varepsilon > 0$ so that $\lambda := \bar{\Psi}(W) + \varepsilon < e^{-b}$. Start with $P^{(0)}(\theta) = I$. At stage $j \ge 1$, set $L_j := \lceil e^{bj} \rceil$, choose $(k_j, \ell_j) \in \{L_j, \dots, 2L_j - 1\}^2$ via (2.3), append $\ell_j$ cells of material $1$ followed by $W_{[k_j]}$, and set
$$
P^{(j)}(\theta) := M_W(k_j \theta) R(\ell_j \theta) P^{(j-1)}(\theta).
$$
Iterating (2.3) yields
$$
\mathcal{F}(P^{(j)}) \le \lambda^j + C_{W, \varepsilon} \sum_{i=1}^j \lambda^{j-i} e^{-bi} \le \left(1 + \frac{C_{W, \varepsilon}}{1 - \lambda e^b}\right) e^{-bj} = O_{W, b}(e^{-bj}).
$$
Now consider any prefix length $N \ge 1$ that cuts stage $j$ after $r$ cells ($1 \le r \le \ell_j + n k_j$). The transfer matrix of the prefix of length $N$ has the form $P_N(\theta) = Q(\theta) P^{(j-1)}(\theta)$, where $Q(\theta)$ is the product of the partial suffix inside stage $j$. Since stage $j$ contains at most $J_0$ material changes, $Q(\theta)$ is a product of rotations and at most $J_0$ impedance matrices $D^{\pm 1}$ (each of operator norm $\sqrt{2}$). Thus $\|Q(\theta)^{-1}\|_{\mathrm{op}} = \|Q(\theta)\|_{\mathrm{op}} \le 2^{J_0/2}$, so $\|Q(\theta) P^{(j-1)}(\theta) e_u\| \ge 2^{-J_0/2} \|P^{(j-1)}(\theta) e_u\|$ for all $u, \theta$, whence
$$
\mathcal{F}(P_N) \le 2^{J_0/2} \mathcal{F}(P^{(j-1)}) = O_{W, b}(e^{-bj}).
$$
By (1.1) and $T_N \le 4 \Psi(P_N)$, this gives $G_N = O_{W, b}(e^{-bj})$. Since stage $i$ has length $\ell_i + n k_i \in [(n+1) e^{bi}, 2(n+1)(e^{bi} + 1)]$, summing over $i = 1, \dots, j$ yields $N \asymp_{W, b} e^{bj}$, so $\sup_{N \ge 1} N G_N < \infty$. Finally, because each complete stage starts with $\ell_i \ge 1$ cells of type $1$ and ends with $W_{[k_i]}$ (starting and ending in type $2$), the terminated jump count after $j$ complete stages is exactly $j J_0$, and for any cut inside stage $j$ we have $(j-1) J_0 \le J_N \le j J_0$. Therefore $J_N = \frac{J_0}{b} \log N + O_{W, b}(1)$. Letting $b \uparrow -\log \bar{\Psi}(W)$ proves (2.1).

**Step 4 (Rigorous quadrature certification of $W_4, W_{16}, W_{20}$).** For a word with $J_0$ even jumps and internal runs $(\ell_2, \dots, \ell_{J_0})$ of sum $d = n$, let $p(z) = 3^{J_0} A_{J_0}(z) \in \mathbb{Z}[z]$ and $q(z) = 3^{J_0} B_{J_0}(z) \in \mathbb{Z}[z]$. On $z = e^{i\phi}$,
$$
Q(\phi) := |p(e^{i\phi})|^2 = c_0 + 2 \sum_{k=1}^d c_k \cos(k\phi), \qquad c_k = \sum_{j=0}^{d-k} p_j p_{j+k} \in \mathbb{Z},
$$
and $T_W(\phi) = 8^{J_0} / Q(\phi)$. Partition $[0, \pi]$ into $M$ equal subintervals $I_m = [\phi_m - h, \phi_m + h]$ with $h = \pi / (2M)$. By Taylor's theorem at $\phi_m$,
$$
Q(\phi) \ge Q(\phi_m) - h |Q'(\phi_m)| - \frac{h^2}{2} M_2, \qquad M_2 := 2 \sum_{k=1}^d k^2 |c_k| \ge \sup_{\xi} |Q''(\xi)|.
$$
Whenever this lower bound $Q_{\mathrm{lo}, m}$ exceeds $8^{J_0}$, monotonicity of $T \mapsto \Psi(T)$ (Theorem 3) and the exact AGM inequality $b_6 \le \mathrm{AGM}(1, t)$ give a certified upper bound $\sup_{\phi \in I_m} \Psi(T_W(\phi)) \le t_{\mathrm{hi}} / b_{6, \mathrm{lo}}$ where $t_{\mathrm{hi}} \ge \sqrt{8^{J_0} / Q_{\mathrm{lo}, m}}$; otherwise we use the universal cap $\Psi \le 1$. Executing this in 96-bit outward-rounded dyadic interval arithmetic (`verify_certificate.py`) certifies the enclosures in (1)–(3) and (2.2). $\square$

---

## 3. Theorem 2: Sharp Prefix-Memory Lower Bound (36.1x Improvement)

**Theorem 2 (Sharp Prefix-Memory Inequality).** *For every infinite word $(a_i)_{i \ge 1} \in \{1, 2\}^{\mathbb{N}}$, every $N \ge 1$, every $\alpha \in (0, 1]$, and every integer base $\beta \ge 2$,*
$$
e^{\Gamma J_N} G_N \ge d(\alpha, \beta) \sum_{\substack{j \ge 0 \\ \beta^j \le N}} \beta^{-j} e^{\Gamma J_{\beta^j}},
\tag{3.1}
$$
*where*
$$
d(\alpha, \beta) := \frac{8\pi}{45} \cdot \frac{\alpha (1 - \alpha/2) e^{-\alpha/2}}{S(\beta)},
\qquad S(\beta) := \frac{1}{2} + 2 \sum_{h=1}^\infty \frac{1}{\beta^{h/2} + \beta^{-h/2}}.
\tag{3.2}
$$
*In particular, if $N G_N \le C$ for all $N \ge 1$ (with $C \ge 1$ and $d(\alpha, \beta) < C$), then*
$$
\liminf_{N \to \infty} \frac{J_N}{\log N} \ge \frac{1}{\Gamma} \left(1 + \frac{\log(1 / (1 - d(\alpha, \beta)/C))}{\log \beta}\right).
\tag{3.3}
$$
*For $\beta = 2$ and $\alpha = 4/5$, we obtain the certified enclosure*
$$
d(4/5, 2) \in [0.0396484650, 0.0396484651],
$$
*which exceeds the proposer's constant $d_* \in [0.0010969278, 0.0010969279]$ by a certified factor in $[36.1450, 36.1451]$ (and at $\beta = 4, \alpha = 4/5$, $d(4/5, 4) \in [0.0792967224, 0.0792967225]$, a factor in $[72.2898, 72.2899]$).*

### Proof of Theorem 2

**Step 1 (Exact operator norm of conjugated run-damping matrices).** Fix $1 \le m \le N$ and let $q = q_m \in \{J_m - 1, J_m\}$ be the number of jumps at positions $t < m$, with run lengths $\ell_1, \dots, \ell_q$ satisfying $\sum_{i=1}^q \ell_i \le m - 1 < m$. Set $r := 1 - \alpha / m \in [0, 1)$ (taking $r^0 = 1$). As in Section 5 of Zhang–Cui, $g^q A_q(r)$ is the first component of
$$
D_q Z_q \cdots D_1 Z_1 e_1 = H_q \left(\prod_{i=q}^{1} H_{i-1}^{-1} Z_i H_{i-1}\right) e_1,
$$
where $Z_i = \mathrm{diag}(1, r^{\ell_i})$, $D_1 = D_+ = \frac{3}{\sqrt{8}}\begin{pmatrix} 1 & 1/3 \\ 1/3 & 1 \end{pmatrix}$ (since the left lead is material $1$, the first jump is always $1 \to 2$), $D_i$ alternates between $D_+$ and $D_- = D_+^{-1}$, and $H_i = D_i \cdots D_1$ alternates between $I$ (for $i$ even) and $D_+$ (for $i$ odd).

- For every **odd** $i$, $i - 1$ is even so $H_{i-1} = I$, whence $\|H_{i-1}^{-1} Z_i H_{i-1}\|_{\mathrm{op}} = \|Z_i\|_{\mathrm{op}} = 1$.
- For every **even** $i$, $i - 1$ is odd so $H_{i-1} = D_+$. Let $\delta := 1 - r^{\ell_i} \in [0, 1]$ and $M(\delta) := D_+^{-1} \mathrm{diag}(1, 1 - \delta) D_+$. Direct multiplication yields
$$
M(\delta) = \frac{1}{8} \begin{pmatrix} 8 + \delta & 3\delta \\ -3\delta & 8 - 9\delta \end{pmatrix},
\qquad \det M(\delta) = 1 - \delta,
\qquad \|M(\delta)\|_F^2 = 2(1 - \delta) + \frac{25}{16}\delta^2.
$$
Its singular values $s_{\max} \ge s_{\min} \ge 0$ satisfy $s_{\max} + s_{\min} = \sqrt{\|M(\delta)\|_F^2 + 2\det M(\delta)} = \sqrt{4 - 4\delta + \frac{25}{16}\delta^2}$ and $s_{\max} - s_{\min} = \sqrt{\|M(\delta)\|_F^2 - 2\det M(\delta)} = \frac{5}{4}\delta$, so
$$
\|M(\delta)\|_{\mathrm{op}} = s_{\max} = \frac{1}{2}\sqrt{4 - 4\delta + \frac{25}{16}\delta^2} + \frac{5}{8}\delta.
$$
We claim $\|M(\delta)\|_{\mathrm{op}} \le 1 + \frac{1}{4}\delta$ for all $\delta \in [0, 1]$. Indeed, since $2 - \frac{3}{4}\delta > 0$ on $[0, 1]$,
$$
\frac{1}{2}\sqrt{4 - 4\delta + \frac{25}{16}\delta^2} \le 1 - \frac{3}{8}\delta
\iff 4 - 4\delta + \frac{25}{16}\delta^2 \le 4 - 3\delta + \frac{9}{16}\delta^2
\iff \delta^2 \le \delta,
$$
which holds identically on $[0, 1]$.

By Bernoulli's inequality, $\delta_i = 1 - (1 - \alpha/m)^{\ell_i} \le \alpha \ell_i / m$. Therefore,
$$
\prod_{i=1}^q \|H_{i-1}^{-1} Z_i H_{i-1}\|_{\mathrm{op}}
\le \prod_{\substack{1 \le i \le q \\ i \text{ even}}} \left(1 + \frac{\alpha \ell_i}{4m}\right)
\le \exp\!\left(\frac{\alpha}{4m} \sum_{i \text{ even}} \ell_i\right)
\le e^{\alpha / 4}.
$$

**Step 2 (Exact first-row norm of $H_q$ and parity coupling with $J_m - q_m$).** Since $g^q A_q(r) = e_1^T H_q v$ with $\|v\|_2 \le e^{\alpha / 4}$, we have $g^q A_q(r) \le \|e_1^T H_q\|_2 e^{\alpha / 4}$.
- If $q$ is even, the $m$-th cell is material $1$, so $J_m = q$ and $H_q = I$, giving $g^{J_m} A_q(r) \le e^{\alpha / 4}$.
- If $q$ is odd, the $m$-th cell is material $2$, so $J_m = q + 1$ and $H_q = D_+$, whose first row is $\frac{3}{\sqrt{8}}(1, 1/3)$ with Euclidean norm $\sqrt{\frac{9}{8} \cdot \frac{10}{9}} = \frac{\sqrt{5}}{2}$. Thus
$$
g^{J_m} A_q(r) = g \cdot g^q A_q(r) \le \frac{3}{\sqrt{8}} \cdot \frac{\sqrt{5}}{2} e^{\alpha / 4} = \sqrt{\frac{45}{32}} e^{\alpha / 4}.
$$
Since $A_i(r)$ is positive and nonincreasing in $i$ on $[0, 1)$, we have $f_N(r) = 1/A_{J_N}(r) \ge 1/A_q(r)$, hence in both cases
$$
|f_N(1 - \alpha / m)|^2 \ge \frac{32}{45} e^{-\alpha / 2} e^{\Gamma J_m}.
\tag{3.4}
$$

**Step 3 (Sharp Gram-matrix Schur bound).** For $j \ge 0$ with $\beta^j \le N$, set $x_j := \alpha \beta^{-j} \in (0, \alpha]$, $r_j := 1 - x_j \in [1 - \alpha, 1)$, and $w_j := \sqrt{x_j}(1, r_j, r_j^2, \dots) \in \ell^2(\mathbb{Z}_{\ge 0})$. The Gram matrix entries are
$$
G_{jk} = \langle w_j, w_k \rangle = \frac{\sqrt{x_j x_k}}{1 - r_j r_k} = \frac{\sqrt{x_j x_k}}{x_j + x_k - x_j x_k}.
$$
Because $x_j, x_k \in (0, \alpha]$, we have $x_j(\alpha - x_k) + x_k(\alpha - x_j) \ge 0$, i.e. $x_j x_k \le \frac{\alpha}{2}(x_j + x_k)$, so
$$
x_j + x_k - x_j x_k \ge (1 - \alpha/2)(x_j + x_k),
$$
and consequently
$$
0 < G_{jk} \le \frac{1}{1 - \alpha/2} \cdot \frac{\sqrt{x_j x_k}}{x_j + x_k} = \frac{1}{1 - \alpha/2} \cdot \frac{1}{\beta^{|j-k|/2} + \beta^{-|j-k|/2}}.
$$
By Schur's test, the operator norm of every finite Gram matrix $(G_{jk})_{0 \le j, k \le K}$ is at most $\frac{S(\beta)}{1 - \alpha/2}$, where $S(\beta) = \frac{1}{2} + 2 \sum_{h=1}^\infty (\beta^{h/2} + \beta^{-h/2})^{-1}$. By Parseval's identity and (1.3),
$$
\sum_{j=0}^K \alpha \beta^{-j} |f_N(r_j)|^2 \le \frac{S(\beta)}{1 - \alpha/2} \|f_N\|_{H^2}^2 = \frac{S(\beta)}{1 - \alpha/2} e^{\Gamma J_N} U_N.
$$
Combining this with (3.4) (at $m = \beta^j$) and $U_N \le \frac{4}{\pi} G_N$ from (1.1) yields (3.1)–(3.2).

**Step 4 (Deduction of (3.3)).** If $N G_N \le C$ for all $N \ge 1$, set $b_j := \beta^{-j} e^{\Gamma J_{\beta^j}}$, $S_j := \sum_{k=0}^j b_k$, and $\eta := d(\alpha, \beta) / C \in (0, 1)$. Evaluating (3.1) at $N = \beta^j$ gives $b_j \ge \eta S_j$, so $S_j \ge S_{j-1} / (1 - \eta)$ and $b_j \ge \eta S_0 (1 - \eta)^{-j}$. Since $J_N$ is nondecreasing in $N$, taking $\beta^j \le N < \beta^{j+1}$ gives (3.3). $\square$

---

## 4. Theorem 3: Spherical-Function Optimality and the $2/\Gamma$ Floor

For $\alpha \in (0, 1)$ and $P \in SL(2, \mathbb{R})$ with singular values $s \ge s^{-1} > 0$, define the zonal spherical functional
$$
\Psi_\alpha(P) := \frac{1}{\pi} \int_0^\pi \|P e_u\|^{-2\alpha}\, du = \frac{1}{\pi} \int_0^\pi (s^2 \cos^2 u + s^{-2} \sin^2 u)^{-\alpha}\, du.
$$

**Theorem 3 (Spherical-Function Optimality and $2/\Gamma$ Floor).**
1. *Exact reflection symmetry:* For all $P \in SL(2, \mathbb{R})$ and $\alpha \in (0, 1)$, $\Psi_\alpha(P) = \Psi_{1 - \alpha}(P)$.
2. *Unique optimality at $\alpha = 1/2$:* For all $P \in SL(2, \mathbb{R})$ and $\alpha \in (0, 1)$, $\Psi_\alpha(P) \ge \Psi_{1/2}(P)$, with strict inequality whenever $s(P) > 1$ and $\alpha \ne 1/2$.
3. *Exact AGM representation and monotonicity:* In terms of $T = T(P) = \frac{4}{(s + s^{-1})^2} \in (0, 1]$,
$$
\Psi_{1/2}(P) = \frac{1}{\mathrm{AGM}(s, s^{-1})} = \frac{\sqrt{T}}{\mathrm{AGM}(1, \sqrt{T})} \ge \sqrt{T},
\tag{4.1}
$$
*with equality iff $T = 1$, and $T \mapsto \Psi_{1/2}(T)$ is strictly increasing on $(0, 1]$.*
4. *Hard floor for scaled-block $\Psi$-averaging:* For every finite word $W$ with $J_0 \ge 1$ terminated jumps,
$$
\bar{\Psi}(W) \ge e^{-\frac{\Gamma}{2} J_0},
\qquad \text{hence} \qquad \inf_{W} \frac{J_0(W)}{-\log \bar{\Psi}(W)} \ge \frac{2}{\Gamma} \in [16.98037403, 16.98037404].
\tag{4.2}
$$

### Proof of Theorem 3

1. On $(-\pi/2, \pi/2)$, substitute $\tan u = s^2 \tan v$. Then $\sec^2 u\, du = s^2 \sec^2 v\, dv$ and
$$
s^2 \cos^2 u + s^{-2} \sin^2 u = \frac{s^2 + s^{-2} \tan^2 u}{1 + \tan^2 u} = \frac{s^2 \sec^2 v}{1 + s^4 \tan^2 v} = \frac{1}{s^{-2} \cos^2 v + s^2 \sin^2 v}.
$$
Hence $(s^2 \cos^2 u + s^{-2} \sin^2 u)^{-1} du = \frac{\cos^2 u}{s^2 \cos^2 v} \cdot s^2 \frac{\sec^2 v}{\sec^2 u} dv = dv$, so
$$
\Psi_\alpha(P) = \frac{1}{\pi} \int_{-\pi/2}^{\pi/2} (s^2 \cos^2 u + s^{-2} \sin^2 u)^{1 - \alpha} (s^2 \cos^2 u + s^{-2} \sin^2 u)^{-1} du
= \frac{1}{\pi} \int_{-\pi/2}^{\pi/2} (s^{-2} \cos^2 v + s^2 \sin^2 v)^{\alpha - 1}\, dv = \Psi_{1-\alpha}(P).
$$
2. By Hölder's inequality, $\alpha \mapsto \log \Psi_\alpha(P)$ is convex on $(0, 1)$ (strictly convex when $s > 1$, since $\|P e_u\|$ is nonconstant). Symmetry around $\alpha = 1/2$ implies $\Psi_{1/2}(P) \le \Psi_\alpha(P)$ for all $\alpha \in (0, 1)$, with strict inequality for $s > 1, \alpha \ne 1/2$.
3. By Gauss's AGM identity, $\frac{1}{\pi} \int_0^\pi (a^2 \cos^2 u + b^2 \sin^2 u)^{-1/2}\, du = \frac{1}{\mathrm{AGM}(a, b)}$ for all $a, b > 0$. Taking $a = s, b = s^{-1}$ and using one AGM step $\mathrm{AGM}(s, s^{-1}) = \mathrm{AGM}(\frac{s + s^{-1}}{2}, 1) = \frac{1}{\sqrt{T}} \mathrm{AGM}(1, \sqrt{T})$ yields the equalities in (4.1). Since $\mathrm{AGM}(1, \sqrt{T}) \le 1$ (with equality iff $T = 1$), we obtain $\Psi_{1/2}(P) \ge \sqrt{T}$. Moreover, $\Psi_{1/2}(T) = 1 / \mathrm{AGM}(1/\sqrt{T}, 1)$ is strictly increasing in $T \in (0, 1]$ because $1/\sqrt{T}$ is strictly decreasing in $T$ and $\mathrm{AGM}(x, 1)$ is strictly increasing in $x > 0$.
4. Integrating (4.1) over $\theta \in [0, \pi]$ and applying Jensen's inequality with $\frac{1}{\pi}\int_0^\pi \log T_W(\theta)\, d\theta = -\Gamma J_0$ gives
$$
\bar{\Psi}(W) \ge \frac{1}{\pi} \int_0^\pi \sqrt{T_W(\theta)}\, d\theta \ge \exp\!\left(\frac{1}{2\pi} \int_0^\pi \log T_W(\theta)\, d\theta\right) = e^{-\frac{\Gamma}{2} J_0},
$$
which is (4.2). $\square$

---

## 5. Theorem 4: Real-Axis $H^2$ Barrier and $J = 4$ Cancellation Mechanism

**Theorem 4 (Real-Axis $H^2$ Barrier & $J = 4$ Cancellation Law).**
*(a) (Real-axis $H^2$ barrier) For every $\epsilon \in (0, 1)$ and every integer $N \ge 2$, the outer function*
$$
f_{N, \epsilon}(z) := \left(1 - \left(1 - \frac{1}{N}\right) z\right)^{-(1+\epsilon)/2} \in H^2(\mathbb{D})
$$
*is zero-free on $\overline{\mathbb{D}}$, satisfies $f_{N, \epsilon}(0) = 1$, satisfies the prefix real-axis lower bounds*
$$
f_{N, \epsilon}\!\left(1 - \frac{1}{m}\right) \ge 2^{-(1+\epsilon)/2} m^{(1+\epsilon)/2} \qquad \text{for every } 1 \le m \le N,
\tag{5.1}
$$
*and has Hardy norm squared*
$$
\|f_{N, \epsilon}\|_{H^2}^2 \le \left(1 + \frac{1}{\epsilon}\right) N^\epsilon.
\tag{5.2}
$$
*Consequently, no lower-bound argument using solely $f_N \in H^2(\mathbb{D})$, $f_N(0) = 1$, and real-axis prefix bounds $|f_N(1 - 1/m)| \ge c e^{\frac{\Gamma}{2} J_m}$ can produce a $C$-independent lower bound $\mathcal{C} > 1/\Gamma$.*

*(b) (Exact $J = 4$ cancellation law) For any $4$-jump word with internal runs $(a, b, c) \in \mathbb{N}^3$,*
$$
A_4(z) = 1 - \rho^2 (z^a + z^b + z^c) + \rho^2 (z^{a+b} + z^{b+c} - z^{a+b+c}) + \rho^4 z^{a+c}.
$$
*When $c = a + b$ with $a \ne b$ (minimal witness $W_4 = 221222$, $(a, b, c) = (2, 1, 3)$), the terms $+\rho^2 z^{a+b}$ and $-\rho^2 z^c$ cancel identically, reducing $\|A_4 - 1\|_{L^2}^2$ from the generic distinct-sum value $6\rho^4 + \rho^8 = 487/6561$ to $4\rho^4 + \rho^8 = 325/6561$, explaining why $W_4$ strictly beats the independent-phase rate $\Lambda^4$.*

### Proof of Theorem 4

*(a)* Set $r := 1 - 1/N \in [1/2, 1)$ and $\gamma := (1 - \epsilon)/2 \in (0, 1/2)$. For $1 \le m \le N$,
$$
1 - r\left(1 - \frac{1}{m}\right) = \frac{1}{m} + \frac{1}{N} - \frac{1}{mN} \le \frac{2}{m},
$$
so $f_{N,\epsilon}(1 - 1/m) \ge (m/2)^{(1+\epsilon)/2}$, proving (5.1). For the Taylor coefficients $c_k = \binom{\frac{1+\epsilon}{2} + k - 1}{k} r^k$, we have for every $j \ge 1$,
$$
1 - \frac{\gamma}{j} \le \left(1 + \frac{1}{j}\right)^{-\gamma} = \left(\frac{j}{j+1}\right)^\gamma,
$$
by convexity of $t \mapsto (1 + t)^{-\gamma}$ on $[0, \infty)$ (its tangent line at $t = 0$ is $1 - \gamma t$). Multiplying over $j = 1, \dots, k$ gives $\binom{\frac{1+\epsilon}{2} + k - 1}{k} \le (k+1)^{-\gamma}$, so $c_k^2 \le (k+1)^{\epsilon - 1} r^{2k}$. Splitting the sum at $k = N$:
$$
\sum_{k=0}^{N-1} (k+1)^{\epsilon - 1} r^{2k} \le 1 + \int_1^N x^{\epsilon - 1}\, dx = 1 + \frac{N^\epsilon - 1}{\epsilon} \le \frac{N^\epsilon}{\epsilon},
$$
and since $1 - r^2 = \frac{2}{N} - \frac{1}{N^2} \ge \frac{1}{N}$ and $(k+1)^{\epsilon - 1} \le N^{\epsilon - 1}$ for $k \ge N$,
$$
\sum_{k=N}^\infty (k+1)^{\epsilon - 1} r^{2k} \le N^{\epsilon - 1} \frac{r^{2N}}{1 - r^2} \le N^\epsilon.
$$
Adding the two parts yields (5.2). If a sequence had $e^{\Gamma J_m} = \Theta(m^{1+\epsilon})$, then $f_{N, \epsilon}$ would satisfy all real-axis prefix inequalities while giving $U_N = e^{-\Gamma J_N} \|f_{N, \epsilon}\|_{H^2}^2 = O(\epsilon^{-1} N^{-1})$, so $N G_N \le C(\epsilon) < \infty$ with $C(\epsilon) = O(1/\epsilon)$.

*(b)* Iterating (1.2) from $A_1 = 1, B_1 = \rho$ through shifts $a, b, c$ gives $A_2 = 1 - \rho^2 z^a$, $B_2 = \rho(1 - z^a)$, $A_3 = 1 - \rho^2 z^a - \rho^2 z^b + \rho^2 z^{a+b}$, $B_3 = \rho - \rho^3 z^a - \rho z^b + \rho z^{a+b}$, and $A_4 = A_3 - \rho z^c B_3$, yielding the stated polynomial. When $c = a + b$ and $a \ne b$, the surviving nonconstant exponents are $\{a, b, a+c, b+c, a+b+c\}$, which are pairwise distinct since $a, b > 0$ and $a \ne b$; their squared coefficients sum to $4\rho^4 + \rho^8 = 325/6561$. When all seven nonconstant exponents are distinct (e.g. $(1, 2, 4)$), the sum is $6\rho^4 + \rho^8 = 487/6561$. $\square$

---

## 6. Theorem-to-Check Mapping (`verify_certificate.py`)

| Result | Exact Checks in `verify_certificate.py` | Status |
|---|---|---|
| Baseline constants | $1/\Gamma$, $2/\Gamma$, $\Lambda$, $1/b_*$, $d_*$ verified in 96-bit dyadic intervals | PASS (4/4) |
| Theorem 1 ($W_4, W_{16}, W_{20}$) | Exact Laurent identity $\|p\|^2 - \|q\|^2 = 8^J$, $q(1)=0$, $p(1)^2=8^J$, outward quadrature $\bar{\Psi}(W)$ and $C_{\mathrm{ub}}(W) < b_*^{-1}$ | PASS (7/7) |
| Theorem 2 ($d(\alpha, \beta)$) | Rational verification of $M(\delta)$ norm identity ($101$ points), $\|e_1^T D_+\|_2^2 = 5/4$, $S(2)$, $d(4/5, 2) > 36 d_*$, $d(4/5, 4) > 72 d_*$ | PASS (108/108) |
| Theorem 3 ($\Psi \ge \sqrt{T}$) | Strict inequality $\Psi(T) > \sqrt{T}$ on $19$ grid points plus $\Psi(1)=1$ and $2/\Gamma$ enclosure | PASS (21/21) |
| Theorem 4 ($H^2$ & $J=4$) | Rational binomial bound $(1 - 1/(4j))^4 \le j/(j+1)$ for $j = 1, \dots, 100$ and exact $J=4$ norms $325/6561 < 487/6561$ | PASS (106/106) |
| Adversarial negative controls | 6 falsified bounds/identities (NC1–NC6) explicitly rejected | PASS (6/6) |
