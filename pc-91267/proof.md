# PC-91267: Unconditional Two-Frequency Bogoliubov Intensity Uniqueness Theorems for Moving-Mirror Negative Energy

## 1. Problem Setup and Reduction to 2D Finite Autocorrelations

Consider a real massless scalar field in $1+1$ Minkowski space with vacuum input, a Dirichlet mirror on the timelike worldline
$$
v = p(u) = u + f(u), \qquad f \in C_c^\infty(\mathbb{R};\mathbb{R}), \qquad p'(u) = 1 + g(u) > 0, \qquad g := f'.
$$
For outgoing and incoming frequency magnitudes $\omega, \nu > 0$, the two-frequency Bogoliubov production intensity is
$$
I_f(\omega, \nu) = \frac{\omega}{4\pi^2\nu}\left|\int_{\mathbb{R}} e^{-i(\omega+\nu)u}(e^{-i\nu f(u)} - 1)\,du\right|^2.
$$
The rightward renormalized energy flux and its total negative part are
$$
F_f(u) = -\frac{1}{24\pi}\left(\frac{p'''}{p'} - \frac{3(p'')^2}{2(p')^2}\right), \qquad
N_f = \int_{\mathbb{R}} \max(0, -F_f(u))\,du.
$$

### 1.1 Exact Reduction Chain (Zhang--Cui)

Let $f, \tilde{f} \in C_c^\infty(\mathbb{R};\mathbb{R})$ with $1 + f' > 0$, $1 + \tilde{f}' > 0$, and $I_f(\omega,\nu) = I_{\tilde{f}}(\omega,\nu)$ for all $\omega, \nu > 0$. By the analytic-continuation and stationary-phase reduction established in the problem analysis (Zhang and Cui, Issue #11387, pp. 6--14):

1. **Analytic continuation:** $D_f(s, k) := \int_{\mathbb{R}} e^{isu}(e^{ikf(u)}-1)\,du$ is entire in $(s, k) \in \mathbb{C}^2$. Equality of $I_f = I_{\tilde{f}}$ on $(0, \infty)^2$ fixes $|D_f(-ky, k)|^2 = |D_{\tilde{f}}(-ky, k)|^2$ for all $k > 0$ and $y \neq 0$.
2. **Stationary phase and action collisions:** At almost every occupied common regular value $y \neq 0$ of $g = f'$ and $\tilde{g} = \tilde{f}'$, the crossings $u_j(y)$ of $g = y$ are finite in number, alternate in sign $\sigma_j = \operatorname{sgn} g'(u_j)$, and have positive inverse slopes $a_j = 1/|g'(u_j)|$. Introducing the two finite positive atomic measures on $\mathbb{R}_{>0} \times \mathbb{R}$,
   $$
   U = \sum_{\sigma_j = +1} \sqrt{a_j}\,\delta_{(a_j, u_j)}, \qquad
   V = \sum_{\sigma_j = -1} \sqrt{a_j}\,\delta_{(a_j, -u_j)},
   $$
   the data uniquely fix $R = U U^* + V V^*$ and $C = U V$ (where multiplication denotes convolution of finite atomic measures and $W^*(a, x) := W(-a, -x)$). Since $\mathbb{R}[\mathbb{R}^2]$ has no zero divisors, $(P' - P)(P' - Q) = 0$ uniquely determines the unordered pair $\{P, Q\} = \{U U^*, V V^*\}$.
3. **Reduction to a single sign class:** Let $\pi_1$ denote projection onto the first coordinate. If for at least one of $W \in \{U, V\}$, the autocorrelation $P = W W^*$ uniquely determines $\pi_1 W$ against every admissible rival $\widetilde{W}$, then $(\pi_1 U)(\pi_1 V) = \pi_1 C$ uniquely determines the other projected measure by cancellation, hence fixes the combined multiset of inverse slopes $\{a_j(y)\}$ at almost every regular level $y \neq 0$.
4. **From inverse-slope histograms to $N_f$:** By coincidence of smooth branches on common regular neighborhoods, equality of the multisets $\{a_j(y)\}$ a.e. implies equality of $\{(a_j(y), a_j'(y))\}$ a.e. Since
   $$
   F_f(u_j(y)) = \frac{1}{24\pi}\left(\frac{a_j'}{a_j^3(1+y)} + \frac{3}{2 a_j^2(1+y)^2}\right)
   $$
   and $F_f = 0$ a.e. on $\{g' = 0\}$, change of variables yields
   $$
   N_f = \frac{1}{24\pi}\int_{-1}^{\infty} \sum_j \left[-\frac{a_j'}{a_j^2(1+y)} - \frac{3}{2 a_j(1+y)^2}\right]_+ dy = N_{\tilde{f}}.
   $$

### 1.2 Admissible 2D Layer Measures and Algebraic Notation

**Definition 1.1 (Admissible 2D Layer Measure).** A finite positive atomic measure on $\mathbb{R}_{>0} \times \mathbb{R}$ is *admissible* if it has the form
$$
W = \sum_{\ell=1}^m \sqrt{a_\ell}\,\delta_{(a_\ell, x_\ell)}, \qquad a_\ell > 0, \qquad x_1 < x_2 < \dots < x_m \text{ strictly distinct}.
$$
We write its $z$-slice decomposition in the group algebra $\mathbb{C}[\mathbb{R}^2]$ (writing $z^a w^x$ for $\delta_{(a, x)}$) as
$$
W(z, w) = \sum_{a \in S(W)} \sqrt{a}\, z^a H_a(w), \qquad H_a(w) = \sum_{x \in S_a} w^x,
$$
where $S(W) \subset \mathbb{R}_{>0}$ is the finite set of distinct inverse slopes, $m_a := |S_a| \ge 1$ is the multiplicity of $a$, and the sets $S_a \subset \mathbb{R}$ are pairwise disjoint. Each $H_a(w)$ is a nonzero $0$--$1$ exponential polynomial.

Let $A := \min S(W)$, $B := \max S(W)$, and $D := B - A \ge 0$. For $P = W W^*$:
- The unique lexicographically greatest atom of $P$ is $(D, x_{\max}(B) - x_{\min}(A))$ with weight $\sqrt{AB}$. Hence $D = B - A$ and $AB$ (and therefore both $A$ and $B$) are uniquely determined by $P$.
- The top $z$-slice is $P_D(w) = \sqrt{AB}\, H_B(w) H_A(w^{-1})$, whose total mass fixes $m_A m_B$.
- The origin mass is $P(0, 0) = \sum_{\ell=1}^m a_\ell = \sum_a m_a a$, and the total mass is $P(1, 1) = (\sum_{\ell=1}^m \sqrt{a_\ell})^2$.
- For any finite set of exponents in $\mathbb{R}^2$, the additive subgroup $\Gamma \subset \mathbb{R}^2$ they generate is finitely generated and torsion-free, hence $\Gamma \cong \mathbb{Z}^r$, so $\mathbb{C}[\Gamma]$ is a Unique Factorization Domain (UFD) with involution $(\sum c_{a,x} z^a w^x)^* := \sum \overline{c_{a,x}} z^{-a} w^{-x}$.

---

## 2. Theorem 1: Known-Endpoints Unique Peeling and Convex-Hull Antipodal Vertices

**Theorem 1 (Known-Endpoints Unique Peeling).** *Let $W, \widetilde{W}$ be admissible 2D layer measures with $W W^* = \widetilde{W} \widetilde{W}^* = P$ and $A < B$. If $\widetilde{H}_A(w) = w^c H_A(w)$ for some $c \in \mathbb{R}$ (equivalently, $\widetilde{H}_B(w) = w^c H_B(w)$), then $\widetilde{W} = \delta_{(0, c)} * W$. In particular, every admissible realization of $P$ is uniquely and deterministically determined by its $0$--$1$ endpoint factorization $P_D(w)/\sqrt{AB} = H_B(w) H_A(w^{-1})$.*

**Proof.** First note the equivalence: if $\widetilde{H}_A(w) = w^c H_A(w)$, then $H_B H_A^* = P_D/\sqrt{AB} = \widetilde{H}_B \widetilde{H}_A^* = w^{-c} \widetilde{H}_B H_A^*$; canceling $H_A^* \neq 0$ in the integral domain $\mathbb{C}[\Gamma_w]$ yields $\widetilde{H}_B = w^c H_B$. Translating $\widetilde{W}$ by $(0, -c)$, we may assume $H_A = \widetilde{H}_A$ and $H_B = \widetilde{H}_B$.

Initialize the recovered submeasure $T := \sqrt{A} z^A H_A(w) + \sqrt{B} z^B H_B(w)$, and write $W = T + U$, $\widetilde{W} = T + \widetilde{U}$, where $U, \widetilde{U}$ are admissible measures supported strictly in $(A, B) \times \mathbb{R}$ and disjoint from $T$. The residual is
$$
R := P - T T^* = T U^* + U T^* + U U^* = T \widetilde{U}^* + \widetilde{U} T^* + \widetilde{U} \widetilde{U}^*.
$$
If $R = 0$, then $R(0, 0) = \sum_{u \in U} a_u = 0$ forces $U = \widetilde{U} = 0$, so $W = \widetilde{W}$.

Otherwise $R \neq 0$. Let $d := \max \{ \Delta a : (\Delta a, \Delta x) \in \operatorname{supp}(R) \}$. Since every atom in $U$ has $a \in (A, B)$ and every previously recovered interior atom of $T$ also lies in $(A, B)$, any pair $(u, v)$ with $u \in U$ and $v \in U \cup (T \setminus (T_A \cup T_B))$ satisfies
$$
|a(u) - a(v)| < \max(a(u) - A, B - a(u)) \le d.
$$
Hence only pairs involving an extreme layer $H_A$ or $H_B$ contribute to the slice $z^d$ of $R$:
$$
R_d(w) = l\, U_{A+d}(w) H_A(w^{-1}) + h\, H_B(w) U_{B-d}(w^{-1})
       = l\, \widetilde{U}_{A+d}(w) H_A(w^{-1}) + h\, H_B(w) \widetilde{U}_{B-d}(w^{-1}),
$$
where $l := \sqrt{A(A+d)}$ and $h := \sqrt{B(B-d)}$. Since $0 < d < D = B - A$,
$$
h^2 - l^2 = B(B - d) - A(A + d) = (A + B)(B - A - d) > 0,
$$
so $0 < l < h < l + h$ are three pairwise distinct positive numbers.

Let $x^* := \max \operatorname{supp}_w(R_d)$ be the largest $w$-exponent in $R_d$, with coefficient $c^* := R_d(x^*) > 0$. Because $U_{A+d}, H_A, H_B, U_{B-d}$ are $0$--$1$ polynomials:
- If $U_{A+d} \neq 0$, the unique largest $w$-term of $l U_{A+d}(w) H_A(w^{-1})$ occurs at $\max \operatorname{supp}(U_{A+d}) - \min \operatorname{supp}(H_A)$ with coefficient exactly $l$.
- If $U_{B-d} \neq 0$, the unique largest $w$-term of $h H_B(w) U_{B-d}(w^{-1})$ occurs at $\max \operatorname{supp}(H_B) - \min \operatorname{supp}(U_{B-d})$ with coefficient exactly $h$.

Therefore $c^* \in \{l, h, l + h\}$, and the same applies to $\widetilde{U}$:
- If $c^* = l$, both $U$ and $\widetilde{U}$ must contain $p_1 := (A + d, x^* + \min \operatorname{supp}(H_A))$.
- If $c^* = h$, both $U$ and $\widetilde{U}$ must contain $p_2 := (B - d, \max \operatorname{supp}(H_B) - x^*)$.
- If $c^* = l + h$, both $U$ and $\widetilde{U}$ must contain both $p_1$ and $p_2$ (a single point if $p_1 = p_2$).

Adjoining the identified point(s) to $T$ strictly decreases $|U| = |W| - |T|$. By finiteness, the process terminates in at most $m$ steps with $R = 0$, proving $\widetilde{W} = W$. $\blacksquare$

**Corollary 1.1 (Convex-Hull Antipodal Vertex Reconstruction).** *Let $K := \operatorname{conv}(\operatorname{supp}(W))$ and $\widetilde{K} := \operatorname{conv}(\operatorname{supp}(\widetilde{W}))$. Then $K - K = \widetilde{K} - \widetilde{K}$, and for every direction $v \in S^1$ not orthogonal to an edge of $K - K$, the unique maximizer $p_+(v)$ and minimizer $p_-(v)$ of $\langle v, \cdot \rangle$ on $K$ satisfy $a(\tilde{p}_+(v)) = a(p_+(v))$ and $a(\tilde{p}_-(v)) = a(p_-(v))$.*

**Proof.** Strict positivity of weights implies $\operatorname{supp}(P) = \operatorname{supp}(W) - \operatorname{supp}(W)$, so $K - K = \operatorname{conv}(\operatorname{supp}(P)) = \widetilde{K} - \widetilde{K}$. For a generic direction $v$, the unique maximizer of $\langle v, \cdot \rangle$ on $\operatorname{supp}(P)$ is $p_+(v) - p_-(v) = \tilde{p}_+(v) - \tilde{p}_-(v)$ with first coordinate $d(v) = a_+ - a_-$ and weight $w(v) = \sqrt{a_+ a_-}$. Solving $a_+ - a_- = d(v)$ and $a_+ a_- = w(v)^2$ over $\mathbb{R}_{>0}$ yields
$$
a_+ = \frac{d(v) + \sqrt{d(v)^2 + 4 w(v)^2}}{2}, \qquad a_- = \frac{-d(v) + \sqrt{d(v)^2 + 4 w(v)^2}}{2},
$$
uniquely fixing both antipodal inverse slopes. $\blacksquare$

---

## 3. Theorem 2: Unique $x$-Endpoint Peeling (Arbitrary Repeated Extrema)

**Theorem 2 (Unique $x$-Endpoint Peeling).** *Let $W = \sum_{\ell=1}^m \sqrt{a_\ell}\,\delta_{(a_\ell, x_\ell)}$ ($x_1 < x_2 < \dots < x_m$) satisfy*
$$
a_1 \neq a_m \qquad \text{and} \qquad a_\ell \notin \{a_1, a_m\} \quad \text{for all } 2 \le \ell \le m - 1.
$$
*Then for every admissible rival $\widetilde{W}$ with $\widetilde{W} \widetilde{W}^* = W W^*$, there exists $c \in \mathbb{R}$ such that $\widetilde{W} = \delta_{(0, c)} * W$. Consequently, if at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ satisfies this condition, then $I_f = I_{\tilde{f}}$ implies $N_f = N_{\tilde{f}}$.*

*(Remark: Theorem 2 imposes no restriction on $m$, no restriction on $m_A$ or $m_B$, and allows arbitrarily repeated global minimum and maximum inverse slopes in the interior, making it orthogonal to the proposer's simple-extrema theorem.)*

**Proof.** Because all $x_\ell$ in $W$ and all $\tilde{x}_\ell$ in $\widetilde{W}$ are strictly distinct, $P = W W^*$ has a unique atom with maximum second coordinate $L := x_m - x_1 = \tilde{x}_{\tilde{m}} - \tilde{x}_1 > 0$, namely $(a_m - a_1, L)$ with weight $\sqrt{a_m a_1}$. By Corollary 1.1 with $v = (0, 1)$, both $a_1$ and $a_m$ are uniquely determined by $P$ for any rival $\widetilde{W}$.

Translate both $W$ and $\widetilde{W}$ so that their leftmost and rightmost atoms lie at $x = 0$ and $x = L$, and initialize $T := \sqrt{a_1}\,\delta_{(a_1, 0)} + \sqrt{a_m}\,\delta_{(a_m, L)}$. Write $W = T + U$ and $\widetilde{W} = T + \widetilde{U}$ with $U, \widetilde{U}$ supported in $\mathbb{R}_{>0} \times (0, L)$ and disjoint from $T$.

At each step, if $R := P - T T^* = 0$, then $U = \widetilde{U} = 0$ and $W = \widetilde{W}$. Otherwise let $X := \max\{ \Delta x : (\Delta a, \Delta x) \in \operatorname{supp}(R) \} \in (0, L)$. For any $u \in U$ and any interior point $v \in U \cup (T \setminus \{(a_1, 0), (a_m, L)\})$, both $x(u), x(v) \in (0, L)$, so
$$
|x(u) - x(v)| < \max(x(u), L - x(u)) \le X.
$$
Thus every atom $(d, X) \in \operatorname{supp}(R)$ comes exclusively from pairing an unknown point at $x = X$ with $(a_1, 0)$, or an unknown point at $x = L - X$ with $(a_m, L)$. By distinctness of $x$-coordinates, there is at most one point $(a_+, X)$ at $x = X$ and at most one point $(a_-, L - X)$ at $x = L - X$.

By hypothesis on $W$, every interior point of $W$ has $a_\ell \notin \{a_1, a_m\}$. Hence neither $a_+ - a_1$ nor $a_m - a_-$ can equal $a_m - a_1$, so $R$ has no atom at $(a_m - a_1, X)$. For every atom $(d, X) \in \operatorname{supp}(R)$, we therefore have $d \neq a_m - a_1$. The candidate weights $w_1(d) := \sqrt{a_1(a_1 + d)}$ (when $a_1 + d > 0$) and $w_2(d) := \sqrt{a_m(a_m - d)}$ (when $a_m - d > 0$) satisfy
$$
w_1(d)^2 - w_2(d)^2 = a_1(a_1 + d) - a_m(a_m - d) = (a_1 + a_m)\big(d - (a_m - a_1)\big) \neq 0,
$$
so $w_1(d)$, $w_2(d)$, and $w_1(d) + w_2(d)$ are pairwise distinct positive numbers. Hence each atom $(d, X)$ of $R$ uniquely forces both $U$ and $\widetilde{U}$ to contain $(a_1 + d, X)$ (if $R(d, X) \in \{w_1, w_1 + w_2\}$) and/or $(a_m - d, L - X)$ (if $R(d, X) \in \{w_2, w_1 + w_2\}$). If $X = L/2$ and $a_+ = a_- = (a_1 + a_m)/2$, then $d = (a_m - a_1)/2 \neq a_m - a_1$ (as $a_1 \neq a_m$), $R(d, L/2) = w_1 + w_2$, and the single point $((a_1+a_m)/2, L/2)$ is inserted once. Adjoining the forced point(s) to $T$ and iterating terminates in at most $m$ steps with $\widetilde{W} = W$. $\blacksquare$

---

## 4. Theorem 3: Complete Three-Level Uniqueness (Arbitrary Multiplicities)

**Theorem 3 (Complete Three-Level Uniqueness).** *Let $W$ be an admissible 2D layer measure taking at most three distinct inverse-slope values ($|S(W)| \le 3$, with completely arbitrary multiplicities and arbitrarily many crossings). Then for every unrestricted admissible rival $\widetilde{W}$ with $\widetilde{W} \widetilde{W}^* = W W^* = P$, we have $\pi_1 \widetilde{W} = \pi_1 W$. Consequently, if at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ takes at most three distinct inverse-slope values, then $I_f = I_{\tilde{f}}$ implies $N_f = N_{\tilde{f}}$.*

**Proof.** If $|S(W)| = 1$ ($A = B$), $P(0, 0) = m A$ fixes $m$ (proposer's Case 2). We treat the remaining cases: $|S(W)| = 2$ and $|S(W)| = 3$.

### Case 3a: Two Levels ($S(W) = \{A, B\}$, $A < B$)
Here $P$ has no nonzero atoms with first coordinate $d \in (0, D)$. Any rival $\widetilde{W}$ with an interior level $c \in (A, B)$ would produce a nonzero atom at $d = \max(c - A, B - c) \in (0, D)$, impossible. Thus $S(\widetilde{W}) = \{A, B\}$.

In the UFD $\mathbb{C}[\Gamma_w]$, $P_D/\sqrt{AB}$ gives $H_B H_A^* = \widetilde{H}_B \widetilde{H}_A^*$. Hence there exist $U, V, X, Y \in \mathbb{C}[\Gamma_w]$ such that
$$
H_B = U V, \qquad H_A^* = X Y, \qquad \widetilde{H}_B = U X, \qquad \widetilde{H}_A^* = V Y.
$$
Substituting into the $z^0$-slice identity $P_0 = A H_A H_A^* + B H_B H_B^* = A \widetilde{H}_A \widetilde{H}_A^* + B \widetilde{H}_B \widetilde{H}_B^*$ gives
$$
(X X^* - V V^*)(A Y Y^* - B U U^*) = 0.
$$
Since $\mathbb{C}[\Gamma_w]$ is an integral domain:
- If $X X^* = V V^*$, then $H_A H_A^* = (X X^*)(Y Y^*) = (V V^*)(Y Y^*) = \widetilde{H}_A \widetilde{H}_A^*$. Taking the constant term $[w^0]$ yields $m_A = \tilde{m}_A$, and $m_A m_B = \tilde{m}_A \tilde{m}_B$ yields $m_B = \tilde{m}_B$.
- If $A Y Y^* = B U U^*$, then multiplying by $V V^*$ gives $B H_B H_B^* = A \widetilde{H}_A \widetilde{H}_A^*$. Since $H_B$ and $\widetilde{H}_A$ are nonzero $0$--$1$ polynomials, the largest $w$-exponent of $B H_B H_B^*$ has coefficient $B \cdot 1 = B$, whereas the largest $w$-exponent of $A \widetilde{H}_A \widetilde{H}_A^*$ has coefficient $A \cdot 1 = A$, contradicting $A < B$.

### Case 3b: Symmetric Three Levels ($S(W) = \{A, M, B\}$, $M = (A + B)/2$)
Here $P$ has nonzero $z$-slices only at $d \in \{0, D/2, D\}$. Any level $c \in (A, B) \setminus \{M\}$ of $\widetilde{W}$ would satisfy $\max(c - A, B - c) \in (D/2, D)$, impossible. Hence $S(\widetilde{W}) \subseteq \{A, M, B\}$.

Normalize $A = 1$, $B = r^2$ ($r > 1$), so $M = (1 + r^2)/2$, and write the 1D projections as $W_1(z) = c_0 + c_1 z + c_2 z^2$ and $\widetilde{W}_1(z) = \tilde{c}_0 + \tilde{c}_1 z + \tilde{c}_2 z^2$ with $c_0 = m_A$, $c_1 = m_M \sqrt{M}$, $c_2 = m_B r > 0$. Since $W_1(z) W_1(z^{-1}) = \widetilde{W}_1(z) \widetilde{W}_1(z^{-1})$ and all coefficients are nonnegative, $\widetilde{W}_1$ is obtained from $W_1$ by reflecting a subset of roots $z_0 \mapsto 1/\bar{z}_0$:
- **Full reversal** ($\tilde{c}_0 = c_2, \tilde{c}_1 = c_1, \tilde{c}_2 = c_0$): the origin-mass difference $\Delta_{\text{origin}} := P(0,0) - \widetilde{P}(0,0) = \sum (c_j - \tilde{c}_j)\sqrt{a_j}$ is
  $$
  \Delta_{\text{origin}} = (c_0 - c_2)(1 - r) = 0 \implies c_0 = c_2 \implies \widetilde{W}_1 = W_1.
  $$
- **Single real-root reflection** ($W_1(z) = k(z + p)(z + q)$ with $k, p, q > 0$, $\widetilde{W}_1(z) = k(z + p)(qz + 1)$): direct expansion gives
  $$
  \Delta_{\text{origin}} = -k(q - 1)\left[p\left(\sqrt{\frac{1+r^2}{2}} - 1\right) + \left(r - \sqrt{\frac{1+r^2}{2}}\right)\right].
  $$
  Since $1 < \sqrt{(1+r^2)/2} < r$ for all $r > 1$, the bracket is strictly positive. Hence $\Delta_{\text{origin}} = 0$ forces $q = 1$, i.e. $\widetilde{W}_1 = W_1$.

### Case 3c: Generic Asymmetric Three Levels ($S(W) = \{A, C, B\}$, $C \notin \{A + D/3, A + D/2, A + 2D/3\}$)
Let $d_1 := \max(C - A, B - C) > D/2$ and $d_2 := D - d_1 < D/2$. The nonzero $z$-slices of $P$ are $\{0, d_2, d_1, D\}$. For any interior level $c \in (A, B)$ of $\widetilde{W}$, $\max(c - A, B - c) \ge D/2 > d_2$, so $\max(c - A, B - c) = d_1$, forcing $c \in \{C, A + B - C\}$.

If $\widetilde{W}$ contained both $C$ and $A + B - C$, then $\widetilde{P}$ would have a nonzero atom at lag $d_1 - d_2 \in (0, d_1)$. Since $C \notin \{A + D/3, A + 2D/3\}$, we have $d_1 \neq 2 d_2$, so $d_1 - d_2 \notin \{0, d_2, d_1, D\}$, a contradiction. Thus $\widetilde{W}$ uses at most one of $\{C, A + B - C\}$:
- If $S(\widetilde{W}) = \{A, C, B\}$: the 1D autocorrelation gives $c_0 c_2 = \tilde{c}_0 \tilde{c}_2$, $c_0 c_1 = \tilde{c}_0 \tilde{c}_1$, and $c_1 c_2 = \tilde{c}_1 \tilde{c}_2$, hence $c_1^2 = (c_0 c_1)(c_1 c_2)/(c_0 c_2) = \tilde{c}_1^2 \implies \tilde{c}_j = c_j$.
- If $S(\widetilde{W}) = \{A, A + B - C, B\}$: on slice $z^{d_1}$, one side is $l H_{A+d_1} H_A^*$ (leading $w$-coefficient $l = \sqrt{A(A+d_1)}$) and the other is $h \widetilde{H}_B \widetilde{H}_{B-d_1}^*$ (leading $w$-coefficient $h = \sqrt{B(B-d_1)}$). Since $h^2 - l^2 = (A+B)(D - d_1) > 0$, $l < h$, contradiction.

### Case 3d: Arithmetic $1/3$--$2/3$ Three Levels ($C \in \{A + D/3, A + 2D/3\}$)
Normalize $A = 1$, $h := D/3 > 0$, so the grid is $a_j = 1 + j h$ ($j = 0, 1, 2, 3$) with $s_j := \sqrt{1 + j h}$. By strict concavity of $\sqrt{x}$,
$$
\Delta_1 := s_1 - s_0 > \Delta_2 := s_2 - s_1 > \Delta_3 := s_3 - s_2 > 0.
$$
As in Case 3c, $S(\widetilde{W}) \subseteq \{a_0, a_1, a_2, a_3\}$.

**Subcase B1 ($S(W) = \{a_0, a_2, a_3\}$, i.e. $c_1 = 0$):**
$W_1(z) = c_0 + c_2 z^2 + c_3 z^3$ has $c_0, c_2, c_3 > 0$. By Descartes' rule of signs, $W_1(z)$ has no positive roots and $W_1(-x) = c_0 + c_2 x^2 - c_3 x^3$ has exactly one sign change, hence $W_1(z)$ has exactly one negative real root $-r$ ($r > 0$) and one complex conjugate pair. Writing $W_1(z) = k(z + r)(z^2 - tz + rt)$ (with $0 < t < r$ so $c_2 = k(r-t) > 0$), the four autocorrelation-preserving realizations of $W_1(z)$ are:
1. **$W_1$ itself** (trivial).
2. **Full reversal** $\widetilde{W}_1(z) = z^3 W_1(z^{-1})$: supported on $\{a_0, a_1, a_3\}$, so on slice $z^{2h}$, $P_{2h}$ has leading $w$-coefficient $l = \sqrt{a_0 a_2}$ on $W$ and $h' = \sqrt{a_3 a_1} > l$ on $\widetilde{W}$, impossible in 2D.
3. **Real-root reflection** $\widetilde{W}_1(z) = k(rz + 1)(z^2 - tz + rt) = k(rt + t(r^2-1)z + (1-rt)z^2 + rz^3)$: nonnegativity of $\tilde{c}_1, \tilde{c}_2$ forces $r > 1$ and $0 < t \le 1/r$. Exact expansion yields
   $$
   \frac{\Delta_{\text{origin}}}{k(r - 1)} = t(\Delta_2 - r \Delta_1) - \Delta_3 < 0,
   $$
   since $\Delta_2 < \Delta_1 < r \Delta_1$ and $\Delta_3 > 0$. Contradiction.
4. **Complex-pair reflection** $\widetilde{W}_1(z) = k(z + r)(rt z^2 - tz + 1) = k(r + (1-rt)z + t(r^2-1)z^2 + rt z^3)$: again nonnegativity forces $r > 1$ and $0 < t \le 1/r$. Exact expansion factors as
   $$
   \frac{\Delta_{\text{origin}}}{k} = (1 - rt)\big(r(s_2 - s_0) + (s_3 - s_1)\big) \ge 0,
   $$
   vanishing iff $rt = 1$, in which case $\widetilde{W}_1(z) = k(r + 0\cdot z + (r - 1/r)z^2 + z^3) = W_1(z)$.

**Subcase B2 ($S(W) = \{a_0, a_1, a_3\}$, i.e. $c_2 = 0$):**
By Descartes' rule of signs on $W_2(-x) = c_0 - c_1 x - c_3 x^3$, $W_2(z) = k(rz + 1)(rt z^2 - tz + 1)$ ($0 < t < r$) again has exactly one negative real root and one complex conjugate pair. Full reversal is killed in 2D by $l < h'$ on slice $z^{2h}$, while the two nontrivial reflections require $r > 1$, $0 < t \le 1/r$ and yield:
- **Real-root reflection:**
  $$
  \frac{\Delta_{\text{origin}}}{k(r - 1)} = t(r \Delta_3 - \Delta_2) + \Delta_1 > 0,
  $$
  because if $r\Delta_3 \ge \Delta_2$ both terms are positive, and if $r\Delta_3 < \Delta_2$ the minimum on $(0, 1/r]$ is attained at $t = 1/r$, giving $\Delta_3 + (\Delta_1 - \Delta_2/r) > \Delta_3 + (\Delta_1 - \Delta_2) > 0$.
- **Complex-pair reflection:**
  $$
  \frac{\Delta_{\text{origin}}}{k} = -(1 - rt)\big(r(s_3 - s_1) + (s_2 - s_0)\big) \le 0,
  $$
  vanishing iff $rt = 1$, where $\widetilde{W}_2 = W_2$.

In all cases $\pi_1 \widetilde{W} = \pi_1 W$. $\blacksquare$

---

## 5. Theorem 4: Complete 10-Crossing Theorem ($m \le 5$)

**Theorem 4 (10-Crossing Uniqueness).** *Let $W$ be an admissible 2D layer measure with $m \le 5$ atoms (corresponding to at most $10$ crossings of the velocity level $y$). Then for every unrestricted admissible rival $\widetilde{W}$ with $\widetilde{W} \widetilde{W}^* = W W^*$, we have $\pi_1 \widetilde{W} = \pi_1 W$. Consequently, if at almost every occupied regular level $y \neq 0$, at least one sign class of $f$ has at most $5$ crossings, then $I_f = I_{\tilde{f}}$ implies $N_f = N_{\tilde{f}}$.*

**Proof.** If $m_A = m_B = 1$, proposer's Case 3 (or Theorem 1) gives $\widetilde{W} = W$ up to $x$-shift. If $|S(W)| \le 3$, Theorem 3 gives $\pi_1 \widetilde{W} = \pi_1 W$. Since every $m \le 4$ configuration satisfies either $m_A = m_B = 1$ or $|S(W)| \le 3$, all $m \le 4$ cases are immediately resolved.

For $m = 5$, the only remaining case has $|S(W)| = 4$ (say $A < c_1 < c_2 < B$) and $\max(m_A, m_B) \ge 2$, which forces $(m_A, m_{c_1}, m_{c_2}, m_B) \in \{(2, 1, 1, 1), (1, 1, 1, 2)\}$. In either case $P_D(w)/\sqrt{AB}$ has $m_A m_B = 2$ atoms, say $w^z(1 + w^s)$ ($s > 0$). By Theorem 1, the only rival endpoint choice that does not force $\widetilde{W} = W$ is the swapped pair $(\tilde{m}_A, \tilde{m}_B) = (m_B, m_A)$. Let $d := \max(c_2 - A, B - c_1) \in (0, D)$, $l := \sqrt{A(A+d)} < h := \sqrt{B(B-d)}$.

### Pattern I: $(m_A, m_{c_1}, m_{c_2}, m_B) = (2, 1, 1, 1)$ vs. swapped $(\tilde{m}_A, \tilde{m}_B) = (1, 2)$
Normalize $H_A = 1 + w^s$, $H_B = w^z$, so $\widetilde{H}_A = 1$, $\widetilde{H}_B = w^{z-s}(1 + w^s)$, with interior points $(c_1, x_1), (c_2, x_2)$ in $W$.
1. **$c_2 - A > B - c_1$:** $P_d = l w^{x_2}(1 + w^{-s})$ has two atoms, both of weight $l < h$. In $\widetilde{P}_d = l \widetilde{U}_{c_2} + h \widetilde{H}_B \widetilde{U}_{B-d}^*$, no atom can have weight $\ge h$, so $\widetilde{U}_{B-d} = 0$ and $\widetilde{U}_{c_2} = w^{x_2}(1 + w^{-s})$ (2 points at $c_2$). Then $\widetilde{P}(0, 0) \ge A + 2 c_2 + 2 B > 2 A + c_1 + c_2 + B = P(0, 0)$, contradiction.
2. **$B - c_1 > c_2 - A$:** $P_d = h w^{z - x_1}$ is a single atom of weight $h$. If $\widetilde{U}_{B-d} \neq 0$, then $h \widetilde{H}_B \widetilde{U}_{B-d}^*$ has $\ge 2$ atoms (since $\widetilde{H}_B$ has 2 terms), impossible; if $\widetilde{U}_{B-d} = 0$, every atom of $l \widetilde{U}_{A+d}$ has weight $l < h$, impossible.
3. **$c_2 - A = B - c_1$:** $P_d = l w^{x_2}(1 + w^{-s}) + h w^{z - x_1}$ has at most one atom of weight $\ge h$. Hence $\widetilde{U}_{B-d} = 0$ (else $h \widetilde{H}_B \widetilde{U}_{B-d}^*$ produces $\ge 2$ atoms of weight $\ge h$). Then $\widetilde{P}_d = l \widetilde{U}_{c_2}$ has all atoms of weight $l$, contradicting the atom at $w^{z - x_1}$ of weight $h$ or $l + h$.

### Pattern II: $(m_A, m_{c_1}, m_{c_2}, m_B) = (1, 1, 1, 2)$ vs. swapped $(\tilde{m}_A, \tilde{m}_B) = (2, 1)$
Normalize $H_A = 1$, $H_B = w^z(1 + w^s)$, so $\widetilde{H}_A = 1 + w^s$, $\widetilde{H}_B = w^{z+s}$.
1. **$c_2 - A > B - c_1$:** $P_d = l w^{x_2}$ is a single atom of weight $l < h$. Thus $\widetilde{U}_{B-d} = 0$, and $l \widetilde{U}_{c_2}(1 + w^{-s})$ has $\ge 2$ atoms if $\widetilde{U}_{c_2} \neq 0$, impossible.
2. **$B - c_1 > c_2 - A$:** $P_d = h w^{z - x_1}(1 + w^s)$ has two atoms of weight $h$. If $\widetilde{U}_{A+d} \neq 0$, then since $l < h < l + h$, $l \widetilde{U}_{A+d} \widetilde{H}_A^*$ must be disjoint from $h \widetilde{H}_B \widetilde{U}_{c_1}^*$, yet its leading $w$-atom has weight $l < h$, impossible. Hence $\widetilde{U}_{A+d} = 0$ and $\widetilde{U}_{c_1} = w^{x_1}(1 + w^s)$.
   Now examine slice $z^{c_1 - A}$ of $T_1 T_1^*$ where $T_1 = \widetilde{H}_A + \widetilde{U}_{c_1} + \widetilde{H}_B \subseteq \widetilde{W}$. Since $\widetilde{U}_{c_1} \widetilde{H}_A^* = w^{x_1}(w^{-s} + 2 + w^s)$, $T_1 T_1^*$ has three atoms at $\{x_1 - s, x_1, x_1 + s\}$ on slice $z^{c_1 - A}$. In $W$, $B - c_1 > c_2 - A > c_1 - A$, and we cannot have both $B - c_2 = c_1 - A$ and $c_2 - c_1 = c_1 - A$ (that would imply $B - c_1 = 2(c_1 - A) = c_2 - A$, contradicting $B - c_1 > c_2 - A$). Thus:
   - If neither $B - c_2$ nor $c_2 - c_1$ equals $c_1 - A$, $P_{c_1 - A}$ has 1 atom ($< 3$).
   - If $c_2 - c_1 = c_1 - A$, $P_{c_1 - A}$ has at most 2 atoms ($< 3$).
   - If $B - c_2 = c_1 - A$, $\operatorname{supp}(P_{c_1 - A}) \subseteq \{x_1, z - x_2, z + s - x_2\}$. Since $\{z - x_2, z + s - x_2\}$ has gap $s$ while $\{x_1 - s, x_1 + s\}$ has gap $2s$, $\operatorname{supp}(P_{c_1 - A})$ cannot contain both $x_1 - s$ and $x_1 + s$.
   In every case $R = P - T_1 T_1^*$ has a strictly negative atom on slice $z^{c_1 - A}$, contradiction.
3. **$c_2 - A = B - c_1$:** Total mass on slice $z^d$ gives $l + 2 h = 2 l \tilde{m}_{c_2} + h \tilde{m}_{c_1}$.
   - $\tilde{m}_{c_2} = 0 \implies \tilde{m}_{c_1} \ge 3 \implies l + 2h \ge 3h \implies l \ge h$, contradiction.
   - $\tilde{m}_{c_1} \ge 2, \tilde{m}_{c_2} \ge 1 \implies 2 l \tilde{m}_{c_2} + h \tilde{m}_{c_1} \ge 2l + 2h > l + 2h$, contradiction.
   - $\tilde{m}_{c_1} = 1 \implies h = (2\tilde{m}_{c_2} - 1) l \ge 3 l$ (as $h > l$). Subtracting the single atom of weight $h$ from $h \widetilde{H}_B \widetilde{U}_{c_1}^*$ leaves at least one atom of weight $\ge h \ge 3l$ in $l \widetilde{U}_{c_2}(1 + w^{-s})$. However, because $\widetilde{U}_{c_2}$ is a $0$--$1$ polynomial and $1 + w^{-s}$ has only 2 terms, every atom of $l \widetilde{U}_{c_2}(1 + w^{-s})$ has weight in $\{l, 2l\}$, contradiction.
   - $\tilde{m}_{c_1} = 0 \implies h = (\tilde{m}_{c_2} - 1/2) l$, a half-integer multiple of $l$. Thus neither $h$ nor $l + h$ lies in $\{l, 2l\}$, contradicting $P_d = l \widetilde{U}_{c_2}(1 + w^{-s})$.

Hence $\pi_1 \widetilde{W} = \pi_1 W$ in all cases. $\blacksquare$

---

## 6. Theorem 5: 1D-vs-2D Separation Barrier and UFD Factor-Degree Obstructions

**Theorem 5 (1D Barrier and UFD Factor-Degree Obstructions).**
*(a) (Exact 1D + Origin-Mass Non-Uniqueness Witness.) The two distinct 1D positive atomic measures on $\{1, 16, 49, 64\}$,*
$$
W_1 = 32\sqrt{1}\,\delta_1 + 8\sqrt{49}\,\delta_{49} + 1\sqrt{64}\,\delta_{64} \quad (m = 41), \qquad
\widetilde{W}_1 = 8\sqrt{1}\,\delta_1 + 14\sqrt{16}\,\delta_{16} + 4\sqrt{64}\,\delta_{64} \quad (\tilde{m} = 26),
$$
*have identical extremes $A = 1, B = 64$, identical $m_A m_B = 32$, identical total mass $96$, identical 2D origin mass $\sum m_a a = \sum \tilde{m}_a a = 488$, and identical 1D autocorrelation $W_1 W_1^* = \widetilde{W}_1 \widetilde{W}_1^*$, yet cannot be lifted to any 2D admissible pair $W, \widetilde{W}$ with $W W^* = \widetilde{W} \widetilde{W}^*$.*

*(b) (UFD Factor-Degree Obstructions.) Let $W, \widetilde{W}$ be admissible 2D measures with $W W^* = \widetilde{W} \widetilde{W}^*$, and write their UFD factorization in $\mathbb{C}[\Gamma]$ as $W = F \cdot G$, $\widetilde{W} = \epsilon \delta_{(t, s)} F^* \cdot G$ ($\epsilon \in \{\pm 1\}$). Then:*
1. *If $\deg_z(F) = 0$ or $\deg_z(G) = 0$, then $\pi_1 \widetilde{W} = \pi_1 W$.*
2. *If $|\operatorname{supp}_z(F)| = 2$ and $|\operatorname{supp}_z(G)| = 2$, then $\pi_1 \widetilde{W} = \pi_1 W$.*

**Proof.**
*(a)* Direct arithmetic gives $W_1 = 32\delta_1 + 56\delta_{49} + 8\delta_{64}$ and $\widetilde{W}_1 = 8\delta_1 + 56\delta_{16} + 32\delta_{64} = \delta_{65} * W_1^*$, so $W_1 W_1^* = \widetilde{W}_1 \widetilde{W}_1^*$. Also $32(1)+8(49)+1(64) = 488 = 8(1)+14(16)+4(64)$. Non-liftability to 2D follows from Theorem 3c: on slice $z^{48}$, the leading $w$-coefficient is $l = \sqrt{1 \cdot 49} = 7$ vs. $h = \sqrt{64 \cdot 16} = 32$.

*(b)(1)* If $\deg_z(F) = 0$, then $\pi_1 W = F(1) \pi_1 G$ and $\pi_1 \widetilde{W} = \epsilon \delta_t \overline{F(1)} \pi_1 G$; matching $A = \min \operatorname{supp}(\pi_1 W)$ and total mass gives $t = 0$ and $\pi_1 \widetilde{W} = \pi_1 W$.

If $\deg_z(G) = 0$, normalize $F, G$ by a unit-modulus scalar so $G(1) > 0$. For each $a \in S(W)$, $\sqrt{a}\, H_a(w) = F_a(w) G(w)$ and $\sqrt{t - a}\, \widetilde{H}_{t-a}(w) = \epsilon w^s F_a^*(w) G(w)$. Evaluating at $w = 1$ gives $F_a(1) = \sqrt{a} m_a / G(1) > 0$, hence $\epsilon = +1$ and $\sqrt{t - a}\,\tilde{m}_{t-a} = \sqrt{a}\,m_a$. On the unit torus $\mathbb{T}^r$, $|F_a^*(e^{i\theta})| = |\overline{F_a(e^{i\theta})}| = |F_a(e^{i\theta})|$ pointwise, so Parseval gives
$$
a m_a = \|\sqrt{a} H_a\|_{\ell^2}^2 = \|F_a G\|_{\ell^2}^2 = \|F_a^* G\|_{\ell^2}^2 = \|\sqrt{t - a} \widetilde{H}_{t-a}\|_{\ell^2}^2 = (t - a) \tilde{m}_{t-a}.
$$
Dividing $a m_a = (t - a) \tilde{m}_{t-a}$ by $\sqrt{a} m_a = \sqrt{t - a} \tilde{m}_{t-a} > 0$ forces $\sqrt{a} = \sqrt{t - a}$, hence $a = t/2$ for all $a \in S(W)$, so $A = B$ and $\pi_1 \widetilde{W} = \pi_1 W$.

*(b)(2)* Write $F = z^{p_0} F_0 + z^{p_1} F_1$ ($\delta := p_1 - p_0 > 0$) and $G = z^{q_0} G_0 + z^{q_1} G_1$ ($\gamma := q_1 - q_0 > 0$). If $\delta = \gamma$, then $|S(W)| \le 3$ and Theorem 3b applies. If $\delta \neq \gamma$, all four sums $\{p_0 + q_0, p_0 + q_1, p_1 + q_0, p_1 + q_1\}$ are distinct, so at $A = p_0 + q_0$ and $A + \delta = p_1 + q_0$ there are no collisions:
$$
\sqrt{A} H_A = F_0 G_0, \quad \sqrt{A} \widetilde{H}_A = \epsilon w^s F_1^* G_0, \qquad
\sqrt{A+\delta} H_{A+\delta} = F_1 G_0, \quad \sqrt{A+\delta} \widetilde{H}_{A+\delta} = \epsilon w^s F_0^* G_0.
$$
Let $\alpha_\pm, \beta_\pm, \gamma_\pm$ denote the moduli of the leading ($+$) and trailing ($-$) $w$-coefficients of $F_0, F_1, G_0$ respectively. Since every $H_a, \widetilde{H}_a$ is a $0$--$1$ polynomial, all its leading and trailing $w$-coefficients equal $1$. Comparing leading and trailing coefficients at $A$ gives $\alpha_+ \gamma_+ = \alpha_- \gamma_- = \sqrt{A} \implies \alpha_+ \alpha_- \gamma_+ \gamma_- = A$; comparing them at $A + \delta$ gives $\alpha_- \gamma_+ = \alpha_+ \gamma_- = \sqrt{A + \delta} \implies \alpha_+ \alpha_- \gamma_+ \gamma_- = A + \delta$. Thus $A = A + \delta$, contradicting $\delta > 0$. $\blacksquare$

---

## 7. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Component | Exact Checks in `verify_certificate.py` | Count |
|---|---|---:|
| Theorem 1 (Known-Endpoints Peeling + Convex-Hull Vertices) | Suite 1: 10 exact $\mathbb{Q}(\sqrt{s})$ peeling reconstructions ($m = 5..12$, repeated $A, B$, collisions) + 8 exact antipodal vertex recoveries | 18 |
| Theorem 2 (Unique $x$-Endpoint Peeling) | Suite 2: 6 exact $\mathbb{Q}(\sqrt{s})$ $x$-peeling reconstructions with repeated interior $A, B$ and midpoint $X = L/2$ | 6 |
| Theorem 3 (Complete Three-Level Uniqueness) | Suite 3: 5 two-level checks + 35 symmetric 3-level 96-bit interval checks + 4 asymmetric checks + 420 arithmetic $1/3$--$2/3$ 96-bit concavity checks | 464 |
| Theorem 4 (Complete 10-Crossing Theorem, $m \le 5$) | Suite 4: 24 exact true-vs-swapped peeling checks across all 6 subcases of $(2,1,1,1)$ & $(1,1,1,2)$ + 1,280 exhaustive exact 2D census checks ($m=4,5$) | 1,304 |
| Theorem 5 (1D-vs-2D Barrier & UFD Obstructions) | Suite 5: 8 exact checks on the $\{1, 16, 49, 64\}$ witness ($m=41$ vs $\tilde{m}=26$, origin mass $488$, $7 \neq 32$) + 8 exact $\ell^2/\ell^1$ and 2-slice UFD checks | 16 |
| Adversarial Negative Controls | Suite 6: 10 exact negative controls (corrupted endpoints, corrupted weight, repeated/equal $x$-endpoint slopes, duplicate $x$, non-positive $a$, perturbed 1D witness, $rt=1$ vs $rt<1$ bifurcation, Bloom homometric pair) | 10 |
| **Total** | **`python3 -I -B verify_certificate.py` (exit 0; `-O` fails closed with exit 2)** | **1,818** |
