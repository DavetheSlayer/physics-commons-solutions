# Partial Progress on PC-91182: Degree-Triangle Selection Rules, All-Order Irreducibility for $n \in \{2, 3\}$, and Sharpened 2-Adic Obstructions for Inertial-Wave Triads in a Rotating Ball

## 1. Setup and Conventions

Let $B = \{x \in \mathbb{R}^3 : |x| < 1\}$ be the open unit ball with rotation axis $e_z = (0, 0, 1)$, twice the rotation rate normalized to $1$, and time dependence $e^{i\lambda t}$. A nonzero-frequency polynomial inertial mode is a complex Cartesian polynomial pair $(U, p)$ with $U \not\equiv 0$ and real frequency $\lambda \in (-1, 1) \setminus \{0\}$ satisfying
$$
i\lambda U + e_z \times U = -\nabla p, \qquad \nabla\cdot U = 0 \quad (x \in B), \qquad x \cdot U(x) = 0 \quad (|x| = 1). \tag{1}
$$
For three modes $(U_1, U_2, U_3)$, the normalized bilinear Euler coupling (without complex conjugation) is
$$
\mathcal{C}(U_1, U_2, U_3) = \frac{1}{|B|} \int_B U_3 \cdot \big[(U_1 \cdot \nabla) U_2 + (U_2 \cdot \nabla) U_1\big]\,dx. \tag{2}
$$
An **active triad** consists of three modes satisfying (1) with $\lambda_1 + \lambda_2 + \lambda_3 = 0$ and $\mathcal{C}(U_1, U_2, U_3) \ne 0$.

Following the proposer's reduction (Zhang and Cui, PC-91182, Sections 3--5), decomposing by azimuthal order $m \in \mathbb{Z}$ and spatial inversion parity $(-1)^\ell$, permuting labels, and conjugating the entire triple if necessary reduces any frequency-matched triple with nonzero coupling to pure components satisfying
$$
m_1, m_2 \ge 0, \qquad m_3 = m_1 + m_2, \qquad \lambda_1 + \lambda_2 = \lambda_3, \qquad \ell_1 + \ell_2 + \ell_3 \equiv 0 \pmod{2}, \tag{3}
$$
where $\ell_k \ge 2$ is the exact top homogeneous degree of the pressure $p_k$. For $m_k > 0$, set $n_k = \ell_k - m_k \ge 1$ (the meridional/Jacobi degree). Since $m_3 = m_1 + m_2$, the inversion parity condition $\ell_1 + \ell_2 + \ell_3 \equiv 0 \pmod{2}$ is equivalent to $n_1 + n_2 + n_3 \equiv 0 \pmod{2}$ when all three orders are positive, and to $\ell_1 + n_2 + n_3 \equiv 0 \pmod{2}$ when $m_1 = 0$.

The admissible frequencies of a pure-$(\ell, m)$ mode are the nonzero real roots of:
- for $m = 0$: $P_\ell'(x) / x^{(\ell-1) \bmod 2} \propto P_{\ell-1}^{(1,1)}(x) / x^{(\ell-1)\bmod 2}$ ($\ell \ge 3$);
- for $1 \le m < \ell$ ($n = \ell - m \ge 1$):
$$
B_{\ell, m}(x) = m Q(x) + (x - 1) Q'(x) \propto P_n^{(m-1, m+1)}(x), \tag{4}
$$
where $Q(x)$ is the monic $m$-th derivative of the Legendre polynomial $P_\ell(x)$, with exact coefficients
$$
[x^{n - 2j}] Q(x) = (-1)^j \binom{n}{2j} \frac{(2j - 1)!!}{(2\ell - 1)(2\ell - 3) \cdots (2\ell - 2j + 1)}, \qquad 0 \le j \le \lfloor n/2 \rfloor. \tag{5}
$$
In particular, the leading two coefficients of $B_{\ell, m}(x)$ are $\ell$ and $-n$, so the mean of its $n$ roots is $1/\ell$.

---

## 2. Theorem 1: Orthogonal Degree-Increment Decomposition and Strict Degree Triangle Inequality

For each integer $d \ge 0$, define the finite-dimensional space of divergence-free tangent polynomial vector fields of degree at most $d$:
$$
\mathcal{V}_d = \big\{ U \in \mathbb{C}[x,y,z]^3 : \deg(U) \le d,\ \nabla\cdot U = 0 \text{ in } B,\ x \cdot U = 0 \text{ on } \partial B \big\},
$$
equipped with the Hermitian inner product $\langle U, V \rangle = \frac{1}{|B|} \int_B U \cdot \overline{V}\,dx$. Set $\mathcal{V}_{-1} = \{0\}$ and define the orthogonal degree increments $\mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$. Note that $\mathcal{V}_0 = \{0\}$ (a constant vector field tangent to $S^2$ vanishes identically), so $\mathcal{W}_0 = \{0\}$.

### Lemma 1.1 (Polynomial Helmholtz--Leray Projection)
*Attribution.* The preservation of polynomial degree by the projection is known: Backus and Rieutord, arXiv:1606.02114v2, Sec. IV, Eq. (41); Ivers, Jackson and Winch, J. Fluid Mech. 766 (2015), doi:10.1017/jfm.2015.27, Theorem 6.2.

For every polynomial vector field $F \in \mathbb{C}[x,y,z]^3$ with $\deg(F) \le d$, there exists a polynomial $\phi \in \mathbb{C}[x,y,z]$ with $\deg(\phi) \le d + 1$ such that $\mathbb{P}(F) := F - \nabla\phi \in \mathcal{V}_d$.

**Proof.** We seek $\phi$ with $\deg(\phi) \le d + 1$ solving the Neumann problem $\Delta\phi = \nabla\cdot F$ in $B$ and $x\cdot\nabla\phi = x\cdot F$ on $|x| = 1$.

1. *Interior Poisson step:* The polynomial $\nabla\cdot F$ has degree at most $d - 1$. By the classical Almansi/Fischer decomposition of homogeneous polynomials, $\nabla\cdot F$ is a finite sum of terms $r^{2k} H_j(x)$ where $r^2 = x^2 + y^2 + z^2$, $H_j$ is a homogeneous harmonic polynomial of degree $j$, and $2k + j \le d - 1$. Using the identity
$$
\Delta(r^{2k+2} H_j) = 2(k + 1)(2k + 2j + 3) r^{2k} H_j,
$$
we set $\phi_0$ to be the corresponding sum of $\frac{r^{2k+2} H_j}{2(k+1)(2k+2j+3)}$. Then $\Delta\phi_0 = \nabla\cdot F$ in $B$ and $\deg(\phi_0) \le d + 1$.

2. *Boundary Neumann step:* Put $F_1 = F - \nabla\phi_0$, so $\deg(F_1) \le d$ and $\nabla\cdot F_1 = 0$ in $B$. The boundary trace $g = (x\cdot F_1)|_{S^2}$ is the restriction to $S^2$ of a polynomial of degree at most $d + 1$, and by the divergence theorem $\int_{S^2} g\,dS = \int_B \nabla\cdot F_1\,dx = 0$. Expanding $g$ in spherical harmonics gives $g = \sum_{j=1}^{d+1} H_j|_{S^2}$ with no $j = 0$ term. Setting $\phi_1(x) = \sum_{j=1}^{d+1} \frac{1}{j} H_j(x)$ yields a harmonic polynomial of degree at most $d + 1$ satisfying $(x\cdot\nabla\phi_1)|_{S^2} = \sum_{j=1}^{d+1} H_j|_{S^2} = g$ by Euler's homogeneous function theorem.

With $\phi = \phi_0 + \phi_1$, we have $\deg(\phi) \le d + 1$, $\nabla\cdot(F - \nabla\phi) = 0$ in $B$, and $x\cdot(F - \nabla\phi) = 0$ on $|x| = 1$, hence $\mathbb{P}(F) = F - \nabla\phi \in \mathcal{V}_d$. $\square$

### Theorem 1 (Orthogonal Decomposition and Strict Degree Triangle Inequality)
Let $T(U) = \mathbb{P}(e_z \times U)$ be the Coriolis operator on $L^2_\sigma(B)$.
1. **(Known result.)** For every $d \ge 1$, $T$ preserves both $\mathcal{V}_d$ and $\mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$, and commutes with azimuthal rotations and spatial inversion. Consequently, every polynomial inertial mode $(U, p, \lambda)$ decomposes uniquely as a finite orthogonal sum $U = \sum_{d \ge 1} U^{(d)}$ with $U^{(d)} \in \mathcal{W}_d$, where each nonzero $U^{(d)}$ is itself a polynomial inertial mode of the same frequency $\lambda$, exact velocity degree $d$, and exact pressure degree $\ell = d + 1$.

   This part is a known result: the invariance of the polynomial degree spaces under the projected Coriolis operator, and of their orthogonal increments, is due to Backus and Rieutord (arXiv:1606.02114v2, Sec. IV, Eqs. (35)--(41)); the invariance in the sphere was also proved by Ivers, Jackson and Winch (J. Fluid Mech. 766 (2015), [doi:10.1017/jfm.2015.27](https://doi.org/10.1017/jfm.2015.27), Theorems 6.3 and 6.4). The proof of part 1 is retained only to make the argument readable in the present notation.
2. For any three pure components $U_k \in \mathcal{W}_{\ell_k - 1}$ ($k = 1, 2, 3$), if $\mathcal{C}(U_1, U_2, U_3) \ne 0$ then the pressure degrees must satisfy the strict triangle inequalities
$$
\ell_1 \le \ell_2 + \ell_3 - 2, \qquad \ell_2 \le \ell_1 + \ell_3 - 2, \qquad \ell_3 \le \ell_1 + \ell_2 - 2. \tag{6}
$$
3. In the normalized azimuthal convention $m_1, m_2 \ge 0$, $m_3 = m_1 + m_2$, $n_k = \ell_k - m_k$, the third inequality in (6) eliminates the azimuthal orders identically and yields the meridional-index bound
$$
n_3 \le n_1 + n_2 - 2 \qquad (m_1, m_2 > 0), \tag{7}
$$
while for one axisymmetric mode ($m_1 = 0$, $m_2 = m_3 = m > 0$) the first two inequalities yield $|n_2 - n_3| \le \ell_1 - 2$.

**Proof.**
1. By Lemma 1.1, $T(\mathcal{V}_d) \subseteq \mathcal{V}_d$ since $\deg(e_z \times U) \le d$. For $U, V \in \mathcal{V}_d$, integration by parts against $\nabla q$ gives
$$
\langle T U, V \rangle = \frac{1}{|B|} \int_B (e_z \times U) \cdot \overline{V}\,dx = -\frac{1}{|B|} \int_B U \cdot \overline{(e_z \times V)}\,dx = -\langle U, T V \rangle,
$$
so $T$ is skew-Hermitian and hence preserves $\mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$. Since (1) is equivalent to $T U = -i\lambda U$, each orthogonal component $U^{(d)}$ satisfies (1) with the same $\lambda$. For any nonzero $U \in \mathcal{W}_d$ with zero-mean pressure $p$, $\deg(\nabla p) = \deg(i\lambda U + e_z \times U) \le d$, so $\deg(p) \le d + 1$. Conversely, because the $3 \times 3$ matrix $M_\lambda V = i\lambda V + e_z \times V$ has determinant $i\lambda(1 - \lambda^2) \ne 0$ for $\lambda \in (-1, 1) \setminus \{0\}$, $\deg(p) \le d$ would imply $\deg(U) = \deg(-M_\lambda^{-1}\nabla p) \le d - 1$, contradicting $U \in \mathcal{W}_d \setminus \{0\}$. Thus $\deg(p) = d + 1 = \ell$.

2. Notice that $\mathcal{V}_d$ is closed under complex conjugation: $V \in \mathcal{V}_d \iff \overline{V} \in \mathcal{V}_d$. Therefore $U_k \in \mathcal{W}_{\ell_k - 1}$ implies $\int_B U_k \cdot V\,dx = 0$ (bilinearly) for every $V \in \mathcal{V}_{\ell_k - 2}$. By Lemma 1.1 and integration by parts ($\int_B U_k \cdot \nabla\phi\,dx = 0$), it follows that
$$
\int_B U_k \cdot F\,dx = \int_B U_k \cdot \mathbb{P}(F)\,dx = 0 \qquad \text{for every polynomial vector field } F \text{ with } \deg(F) \le \ell_k - 2. \tag{8}
$$
Now let $F_{12} = (U_1 \cdot \nabla) U_2 + (U_2 \cdot \nabla) U_1$. Since $\deg(U_1) = \ell_1 - 1$ and $\deg(U_2) = \ell_2 - 1$, we have $\deg(F_{12}) \le \ell_1 + \ell_2 - 3$. If $\ell_3 \ge \ell_1 + \ell_2 - 1$, then $\deg(F_{12}) \le \ell_3 - 2$, so (8) gives $\mathcal{C}(U_1, U_2, U_3) = 0$.

For $\ell_1$, rewrite the two terms of $|B|\,\mathcal{C}(U_1, U_2, U_3)$ as
$$
\int_B U_3 \cdot (U_1 \cdot \nabla) U_2\,dx = \int_B U_1 \cdot \big[(\nabla U_2)^T U_3\big]\,dx,
$$
where $[(\nabla U_2)^T U_3]_j = \sum_{r=1}^3 U_{3,r} \partial_j U_{2,r}$, and (integrating by parts using $\nabla\cdot U_2 = 0$ and $x\cdot U_2 = 0$ on $\partial B$)
$$
\int_B U_3 \cdot (U_2 \cdot \nabla) U_1\,dx = -\int_B U_1 \cdot (U_2 \cdot \nabla) U_3\,dx.
$$
Both $(\nabla U_2)^T U_3$ and $(U_2 \cdot \nabla) U_3$ are polynomial vector fields of degree at most $(\ell_2 - 2) + (\ell_3 - 1) = \ell_2 + \ell_3 - 3$. Thus if $\ell_1 \ge \ell_2 + \ell_3 - 1$, then (8) yields $\mathcal{C}(U_1, U_2, U_3) = 0$. By symmetry of $\mathcal{C}(U_1, U_2, U_3)$ in $(U_1, U_2)$, $\ell_2 \ge \ell_1 + \ell_3 - 1$ also forces $\mathcal{C}(U_1, U_2, U_3) = 0$.

3. Substituting $\ell_k = m_k + n_k$ and $m_3 = m_1 + m_2$ into $\ell_3 \le \ell_1 + \ell_2 - 2$ cancels $m_1 + m_2$ and gives $n_3 \le n_1 + n_2 - 2$. For $m_1 = 0, m_2 = m_3 = m$, the inequalities $\ell_2 \le \ell_1 + \ell_3 - 2$ and $\ell_3 \le \ell_1 + \ell_2 - 2$ cancel $m$ and give $|n_2 - n_3| \le \ell_1 - 2$. $\square$

**Attribution and scope.** Part 1 is the known decomposition cited above. The inequality $\ell_3 \le \ell_1 + \ell_2 - 2$ also follows from the vanishing of advective integrals stated by Ivers, Jackson and Winch (2015), Sec. 7, Eq. (7.3). Building on this known decomposition, the present package writes out the other two degree inequalities by integration by parts and rewrites the three inequalities in terms of meridional indices (Theorem 1, parts 2--3), for use in the triad exclusions. In that conversion, the velocity degree of $U_k$ is $\ell_k - 1$, and the spaces $\mathcal{W}_d$ are closed under complex conjugation, which relates the conjugated inner product of Ivers, Jackson and Winch to the bilinear coupling (2).

**Remark.** Theorem 1 immediately shows that the proposer's unique low-degree frequency match $(\ell_1, \ell_2, \ell_3) = (6, 6, 15)$ ($1/6 + 1/6 = 1/3$) has $\mathcal{C} = 0$ *independently of inversion parity*, since $15 > 6 + 6 - 2 = 10$. Moreover, for any fixed pair of modes $(U_1, U_2)$, only finitely many third pressure degrees $\ell_3 \le \ell_1 + \ell_2 - 2$ can couple, without any arithmetic hypothesis.

---

## 3. Theorem 2: Exact Planetary-Pair Euler Vanishing

For $m \ge 1$, the planetary (Rossby) mode ($n = 1$, $\ell = m + 1$, $\lambda = 1/(m+1)$) has pressure $p_m = \frac{1}{m+1} w^m z$ and velocity
$$
U_m(x) = w^{m-1} V(x), \qquad w = x + iy, \qquad V(x) = (-iz, z, iw).
$$

### Theorem 2 (Exact Planetary-Pair Euler Vanishing)
Let $U_1 = w^{m_1 - 1} V$ and $U_2 = w^{m_2 - 1} V$ be any two planetary modes of positive azimuthal orders $m_1, m_2 \ge 1$, and let $U_3$ be any smooth divergence-free vector field on $\overline{B}$ with $x \cdot U_3 = 0$ on $\partial B$. Then pointwise in $B$:
$$
(U_1 \cdot \nabla) U_2 = (U_2 \cdot \nabla) U_1 = \frac{1}{m_1 + m_2} \nabla\big(w^{m_1 + m_2}\big), \qquad U_2 \cdot (U_3 \cdot \nabla) U_1 = -\frac{m_1}{m_1 + m_2} U_3 \cdot \nabla\big(w^{m_1 + m_2}\big). \tag{9}
$$
Consequently, all three bilinear Euler couplings $\mathcal{C}(U_1, U_2, U_3)$, $\mathcal{C}(U_1, U_3, U_2)$, and $\mathcal{C}(U_2, U_3, U_1)$ vanish identically. In particular, no active triad can contain two planetary modes of the same azimuthal sign.

**Proof.** Direct calculation gives $V \cdot \nabla w = (-iz)(1) + (z)(i) + (iw)(0) = 0$, $V \cdot V = -z^2 + z^2 - w^2 = -w^2$, and
$$
(V \cdot \nabla) V = (iw)\partial_z(-iz, z, iw) + (-iz)\partial_x(0, 0, iw) + z\partial_y(0, 0, iw) = (w, iw, 0) = w\nabla w.
$$
Hence
$$
(U_1 \cdot \nabla) U_2 = w^{m_1 - 1} (V \cdot \nabla)(w^{m_2 - 1} V) = w^{m_1 + m_2 - 2} (V \cdot \nabla) V = w^{m_1 + m_2 - 1} \nabla w = \frac{1}{m_1 + m_2} \nabla(w^{m_1 + m_2}),
$$
which is symmetric in $(m_1, m_2)$. Similarly,
$$
\begin{aligned}
U_2 \cdot (U_3 \cdot \nabla) U_1 &= w^{m_2 - 1} V \cdot \Big[(m_1 - 1) w^{m_1 - 2} (U_3 \cdot \nabla w) V + w^{m_1 - 1} (U_3 \cdot \nabla) V\Big] \\
&= (m_1 - 1) w^{m_1 + m_2 - 3} (U_3 \cdot \nabla w)(-w^2) + \frac{1}{2} w^{m_1 + m_2 - 2} (U_3 \cdot \nabla)(V \cdot V) \\
&= -(m_1 - 1) w^{m_1 + m_2 - 1} (U_3 \cdot \nabla w) - w^{m_1 + m_2 - 1} (U_3 \cdot \nabla w) \\
&= -m_1 w^{m_1 + m_2 - 1} (U_3 \cdot \nabla w) = -\frac{m_1}{m_1 + m_2} U_3 \cdot \nabla(w^{m_1 + m_2}).
\end{aligned}
$$
Since $\nabla\cdot U_3 = 0$ in $B$ and $x\cdot U_3 = 0$ on $\partial B$, integrating both identities in (9) against $U_3$ gives $\int_B U_3 \cdot (U_1 \cdot \nabla) U_2\,dx = 0$, $\int_B U_3 \cdot (U_2 \cdot \nabla) U_1\,dx = 0$, $\int_B U_2 \cdot (U_3 \cdot \nabla) U_1\,dx = 0$, and $\int_B U_1 \cdot (U_3 \cdot \nabla) U_2\,dx = 0$. Therefore $\mathcal{C}(U_1, U_2, U_3) = 0$, and by integration by parts
$$
\mathcal{C}(U_1, U_3, U_2) = \frac{1}{|B|} \int_B \big[-U_3 \cdot (U_1 \cdot \nabla) U_2 + U_2 \cdot (U_3 \cdot \nabla) U_1\big]\,dx = 0,
$$
and similarly $\mathcal{C}(U_2, U_3, U_1) = 0$. $\square$

---

## 4. Theorem 3: Unconditional All-$m$ Irreducibility of $n = 2$ Blocks

### Theorem 3 (Irreducibility of $P_2^{(m-1, m+1)}(x)$ for All $m \ge 1$)
For every integer $m \ge 1$ ($\ell = m + 2 \ge 3$), the quadratic frequency polynomial $B_{\ell, \ell - 2}(x) \propto P_2^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$.

**Proof.** From (4)--(5), $Q(x) = x^2 - \frac{1}{2\ell - 1}$ and
$$
B_{\ell, \ell - 2}(x) = \ell x^2 - 2x - \frac{\ell - 2}{2\ell - 1}.
$$
Its discriminant is
$$
\Delta = 4 + \frac{4\ell(\ell - 2)}{2\ell - 1} = \frac{4(\ell^2 - 1)}{2\ell - 1}.
$$
Thus $B_{\ell, \ell - 2}(x)$ is reducible over $\mathbb{Q}$ if and only if $(\ell^2 - 1)(2\ell - 1) = y^2$ for some integer $y$. Multiplying by $4$ and setting $x = 2(\ell - 1)$, $\tilde{y} = 2y$ gives the elliptic curve
$$
E : \tilde{y}^2 = x^3 + 5x^2 + 4x = x(x + 1)(x + 4),
$$
with discriminant $\Delta_E = 16 \cdot 4^2 \cdot (5^2 - 16) = 2304 = 2^8 \cdot 3^2$.

We perform a complete 2-isogeny descent via $\phi : E \to E'$ where the dual 2-isogenous curve is
$$
E' : Y^2 = X^3 - 10X^2 + 9X = X(X - 1)(X - 9).
$$
By the standard 2-isogeny rank formula (Silverman, *The Arithmetic of Elliptic Curves*, Ch. X, Prop. 4.9),
$$
2^{\operatorname{rank} E(\mathbb{Q})} = \frac{|\operatorname{im}(\alpha_E)| \cdot |\operatorname{im}(\alpha_{E'})|}{4},
$$
where $\alpha_E : E(\mathbb{Q}) \to \mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ has image contained in $\langle -1, 2 \rangle$ (since $b = 4$), and $\alpha_{E'} : E'(\mathbb{Q}) \to \mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ has image contained in $\langle -1, 3 \rangle$ (since $B = 9$).

1. Clearly $|\operatorname{im}(\alpha_E)| \le |\langle -1, 2 \rangle| = 4$ (and in fact equals $4$, attained by $\mathcal{O}, (-1, 0), (2, 6), (-2, 2)$).
2. A class $D \in \{1, -1, 3, -3\}$ lies in $\operatorname{im}(\alpha_{E'})$ only if the homogeneous space
$$
C'_D : W^2 = D U^4 - 10 U^2 V^2 + \frac{9}{D} V^4
$$
has a nontrivial primitive integer solution $(U, V, W)$ with $\gcd(U, V) = 1$.
   - For $D = -1$: $-U^4 - 10 U^2 V^2 - 9 V^4 < 0$ for all $(U, V) \in \mathbb{R}^2 \setminus \{(0,0)\}$; no real solution.
   - For $D = -3$: $-3 U^4 - 10 U^2 V^2 - 3 V^4 < 0$ for all $(U, V) \in \mathbb{R}^2 \setminus \{(0,0)\}$; no real solution.
   - For $D = 3$: $W^2 = 3 U^4 - 10 U^2 V^2 + 3 V^4$. If $3 \nmid U$ and $3 \nmid V$, then $U^2 \equiv V^2 \equiv 1 \pmod{3}$, so the right-hand side is $\equiv -10 \equiv 2 \pmod{3}$, a non-square modulo $3$. If $3 \mid U$ (so $3 \nmid V$), then $3 U^4 - 10 U^2 V^2 + 3 V^4 \equiv 3 V^4 \equiv 3 \pmod{9}$, which has 3-adic valuation $1$ and cannot be a square. By symmetry, $3 \mid V$ is also impossible. Thus $C'_3$ has no 3-adic solution.

Hence $\operatorname{im}(\alpha_{E'}) = \{1\}$, $|\operatorname{im}(\alpha_{E'})| = 1$, and $2^{\operatorname{rank} E(\mathbb{Q})} \le 4 \cdot 1 / 4 = 1$, proving $\operatorname{rank} E(\mathbb{Q}) = 0$.

Therefore $E(\mathbb{Q}) = E(\mathbb{Q})_{\mathrm{tors}}$. Since $p = 5 \nmid \Delta_E$ is a prime of good reduction, reduction modulo $5$ is injective on $E(\mathbb{Q})_{\mathrm{tors}}$. Direct count gives $|E(\mathbb{F}_5)| = 8$ (also $|E(\mathbb{F}_7)| = |E(\mathbb{F}_{11})| = 8$), so $|E(\mathbb{Q})| \le 8$. We already have $8$ distinct rational points on $E$:
$$
\mathcal{O},\ (0, 0),\ (-1, 0),\ (-4, 0),\ (2, \pm 6),\ (-2, \pm 2),
$$
corresponding to $\ell \in \{1, 1/2, -1, 2, 0\}$. Hence there is no rational (and in particular no integer) solution with $\ell \ge 3$, proving $B_{\ell, \ell - 2}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$. $\square$

---

## 5. Theorem 4: Unconditional All-$m$ Irreducibility of $n = 3$ Blocks

### Theorem 4 (Irreducibility of $P_3^{(m-1, m+1)}(x)$ for All $m \ge 1$)
For every integer $m \ge 1$ ($\ell = m + 3 \ge 4$), the cubic frequency polynomial $B_{\ell, \ell - 3}(x) \propto P_3^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$.

**Proof.** From (4)--(5), $Q(x) = x^3 - \frac{3}{2\ell - 1} x$, and clearing the denominator $2\ell - 1$ gives the integer polynomial
$$
F_3(\ell, x) = (2\ell - 1) B_{\ell, \ell - 3}(x) = \ell(2\ell - 1) x^3 - 3(2\ell - 1) x^2 - 3(\ell - 2) x + 3.
$$
Since $F_3$ is cubic in $x$, it is reducible over $\mathbb{Q}$ if and only if it has a rational root $x = p/q$ with $q \ge 1$ and $\gcd(|p|, q) = 1$. By the Rational Root Theorem, $p \mid 3$, so $p \in \{1, -1, 3, -3\}$.

Substituting $x = p/q$ into $q^3 F_3(\ell, p/q) = 0$ and collecting in $\ell$ gives the quadratic equation $A \ell^2 + B \ell + C = 0$ with
$$
A = 2 p^3, \qquad B = -(p^3 + 6 p^2 q + 3 p q^2), \qquad C = 3 q (p + q)^2.
$$
For an integer solution $\ell$, the discriminant $D_p(q) = B^2 - 4 A C$ must be a perfect square. For each $p \in \{1, -1, 3, -3\}$, we sandwich $D_p(q)$ (or $D_p(q)/81$ when $|p| = 3$) strictly between consecutive integer squares for all $q \ge q_0(p)$ (Runge's method):

1. **$p = 1$:** $D_1(q) = 9q^4 + 12q^3 - 6q^2 - 12q + 1$.
   - $(3q^2 + 2q - 1)^2 - D_1(q) = 4q^2 + 8q > 0$ for all $q \ge 1$;
   - $D_1(q) - (3q^2 + 2q - 2)^2 = 2q^2 - 4q - 3 > 0$ for all $q \ge 3$.
2. **$p = -1$:** $D_{-1}(q) = 9q^4 - 12q^3 - 6q^2 + 12q + 1$.
   - $(3q^2 - 2q - 1)^2 - D_{-1}(q) = 4q^2 - 8q > 0$ for all $q \ge 3$;
   - $D_{-1}(q) - (3q^2 - 2q - 2)^2 = 2q^2 + 4q - 3 > 0$ for all $q \ge 1$.
3. **$p = 3$:** $D_3(q)/81 = q^4 + 4q^3 - 6q^2 - 36q + 9$.
   - $(q^2 + 2q - 5)^2 - D_3(q)/81 = 16q + 16 > 0$ for all $q \ge 1$;
   - $D_3(q)/81 - (q^2 + 2q - 6)^2 = 2q^2 - 12q - 27 > 0$ for all $q \ge 8$.
4. **$p = -3$:** $D_{-3}(q)/81 = q^4 - 4q^3 - 6q^2 + 36q + 9$.
   - $(q^2 - 2q - 4)^2 - D_{-3}(q)/81 = 2q^2 - 20q + 7 > 0$ for all $q \ge 10$;
   - $D_{-3}(q)/81 - (q^2 - 2q - 5)^2 = 16q - 16 > 0$ for all $q \ge 2$.

Thus no rational root exists with $q \ge 10$. Exhaustive exact evaluation of all pairs $(p, q)$ with $p \in \{1, -1, 3, -3\}$, $1 \le q \le 9$, and $\gcd(|p|, q) = 1$ produces only the integer $\ell$ solutions
$$
(\ell, x) \in \{(3, 1),\ (2, 1),\ (2, -1/2),\ (0, -1),\ (-1, -1)\},
$$
all of which have $\ell \le 3$. Hence $F_3(\ell, x)$ has no rational root for $\ell \ge 4$, so $B_{\ell, \ell - 3}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$. $\square$

**Remark (General Odd-$n$ Numerator Bound).** The same clearing of denominators shows that for *every* odd $n = 2k + 1$, the constant term of $(2\ell - 1)(2\ell - 3)\cdots(2\ell - n + 2) B_{\ell, \ell - n}(x)$ is $(-1)^{k+1} n!!$, independent of $\ell$. Consequently, any rational root $p/q$ in lowest terms of $P_n^{(m-1, m+1)}(x)$ for odd $n$ must satisfy $p \mid n!!$ (e.g. $p \mid 15$ for $n = 5$, satisfied by the known split $x = 1/3$ at $(\ell, m) = (15, 10)$).

---

## 6. Theorem 5: Unconditional All-Order Exclusion of Low-Meridional-Index Triads

### Theorem 5 (Unconditional Exclusion for Low Meridional Indices)
In the normalized convention (3), without relying on any external irreducibility preprint, no active triad exists for arbitrary unbounded azimuthal orders $m_1, m_2 \ge 0$ in either of the following regimes:
1. **Three positive orders** ($m_1, m_2 > 0$) with $(n_1, n_2) \in \{(1,1), (1,2), (2,1), (1,3), (3,1), (2,2), (2,3), (3,2)\}$ and *arbitrary* $n_3 \ge 1$.
2. **One axisymmetric mode** ($m_1 = 0$, $m_2 = m_3 = m > 0$) with $(n_2, n_3) \in \{(1,1), (1,2), (2,1), (1,3), (3,1), (2,3), (3,2)\}$ and *arbitrary* axisymmetric degree $\ell_1 \ge 3$.

**Proof.**
1. By Theorem 1, $n_3 \le n_1 + n_2 - 2$. For $(n_1, n_2) = (1, 1)$ this gives $n_3 \le 0$, impossible (and independently ruled out by Theorem 2). For the remaining seven pairs, $1 \le n_3 \le n_1 + n_2 - 2 \le 3$, so all three blocks have $n_k \in \{1, 2, 3\}$. By Theorems 3 and 4 (and linearity for $n = 1$), all three blocks $B_{\ell_k, m_k}$ are irreducible over $\mathbb{Q}$. Averaging $\lambda_1 + \lambda_2 = \lambda_3$ over a common Galois splitting field yields the root-mean identity
$$
\frac{1}{\ell_1} + \frac{1}{\ell_2} = \frac{1}{\ell_3},
$$
which forces $\ell_1 > \ell_3$ and $\ell_2 > \ell_3$. Since $m_3 = m_1 + m_2$ with $m_1, m_2 \ge 1$, this implies
$$
n_1 = (\ell_1 - \ell_3) + m_2 + n_3 \ge 1 + 1 + n_3 = n_3 + 2 \ge 3,
$$
and symmetrically $n_2 \ge n_3 + 2 \ge 3$. Thus $\min(n_1, n_2) \ge 3$, contradicting $\min(n_1, n_2) \le 2$ for all seven pairs.

2. Let $m_1 = 0$ and $m_2 = m_3 = m \ge 1$. By Theorems 3 and 4, $B_{\ell_2, m}$ and $B_{\ell_3, m}$ are irreducible over $\mathbb{Q}$ of degrees $n_2, n_3$. Every nonzero root of the axisymmetric polynomial $P_{\ell_1}'(x) / x^{(\ell_1 - 1)\bmod 2}$ is ordinary at $2$ ($\equiv 1 \pmod{\mathfrak{p}}$ at any place $\mathfrak{p} \mid 2$), so the 2-adic degree inequality gives $1/n_2 + 1/n_3 \ge 1$ (see also Theorem 6 below).
   - For $(n_2, n_3) \in \{(2, 3), (3, 2)\}$, $1/2 + 1/3 = 5/6 < 1$, impossible.
   - For $(n_2, n_3) = (1, 1)$, $\lambda_2 = \lambda_3 = 1/(m+1)$, giving $\lambda_1 = 0$ (geostrophic, excluded).
   - For $(n_2, n_3) \in \{(1, 2), (2, 1), (1, 3), (3, 1)\}$, one frequency is $r = 1/(m+1) \in \mathbb{Q}$ and the other is an irrational root $\mu$ of an irreducible polynomial of degree $d \in \{2, 3\}$ having at most one exceptional root at $\mathfrak{p} \mid 2$, hence at least $d - 1 \ge 1$ ordinary conjugates $\sigma(\mu) \equiv 1 \pmod{\mathfrak{p}}$. At any such conjugate $\sigma$, $\sigma(\lambda_1) = \pm(\sigma(\mu) - r)$ either has $v_{\mathfrak{p}}(\sigma(\lambda_1)) = v_{\mathfrak{p}}(r) < 0$ (when $m + 1$ is even) or satisfies $\sigma(\lambda_1) \equiv \pm(1 - 1) = 0 \pmod{\mathfrak{p}}$ (when $m + 1$ is odd). In both cases $\sigma(\lambda_1)$ is not ordinary at $2$, contradicting that all conjugates of $\lambda_1$ are ordinary at $2$. $\square$

---

## 7. Theorem 6: 2-Adic Newton Polygon Classification and Sharpened Markov Bound

### Theorem 6 (2-Adic Newton Polygon and Sharpened Markov Bound)
Let $1 \le m < \ell$ with $n = \ell - m \ge 1$, and fix a place $\mathfrak{p} \mid 2$ in a finite Galois splitting field $K/\mathbb{Q}$ with valuation $v_2$ normalized by $v_2(2) = 1$.

1. **(2-adic classification of $B_{\ell, m}$, refining Zhang--Cui.)** The classification starts from the modulo-2 reduction in Zhang--Cui Eq. (6). Every block $B_{\ell, m}(x)$ falls into exactly one of three disjoint classes:
   - **Zero-exception class $\mathcal{Z}_0$:** either ($n$ odd and $m$ even) or ($n$ even and $v_2(m) < v_2(n)$). All $n$ roots are ordinary at $2$ ($v_2(\lambda) = 0$ and $\lambda \equiv 1 \pmod{\mathfrak{p}}$). Both subcases are already contained in Zhang--Cui Eq. (6).
   - **Pole-type class $\mathcal{Z}_\infty$:** $v_2(m) = v_2(n)$. There are $n - 1$ ordinary roots and a unique 2-adic pole $\lambda_{\mathrm{exc}}$ with exact valuation
     $$
     v_2(\lambda_{\mathrm{exc}}) = v_2(n) - v_2(\ell) \le -1.
     $$
   - **Zero-type class $\mathcal{Z}_{\mathrm{zero}}$:** $n$ even and $v_2(m) > v_2(n) \ge 1$. There are $n - 1$ ordinary roots and a unique 2-adic zero $\lambda_{\mathrm{exc}}$ with exact valuation
     $$
     v_2(\lambda_{\mathrm{exc}}) = v_2(m) - v_2(n) \ge 1.
     $$

2. **(Sharpened 2-adic Markov bound).** Let $\lambda_1 + \lambda_2 = \lambda_3$ be any frequency match with minimal polynomials $f_1, f_2, f_3$ over $\mathbb{Q}$ of degrees $d_1, d_2, d_3$. Let $E_\infty \subseteq \{1, 2, 3\}$ be the set of indices whose $f_k$ contains a 2-adic pole, and $E_0 \subseteq \{1, 2, 3\}$ the set of indices whose $f_k$ contains a 2-adic zero (so $E_\infty \cap E_0 = \emptyset$). Then:
   - **(No single-pole triple)** $|E_\infty| \ne 1$;
   - **(Two-pole valuation locking)** if $|E_\infty| = 2$, say $E_\infty = \{i, j\}$, then $d_i = d_j$ and $v_2(n_i) - v_2(\ell_i) = v_2(n_j) - v_2(\ell_j)$;
   - **(Sharpened Markov inequality)**
     $$
     \frac{1}{2} \sum_{i \in E_\infty} \frac{1}{d_i} + \sum_{j \in E_0} \frac{1}{d_j} \ge 1. \tag{10}
     $$

3. **(Consequences for irrational triads).** Suppose $d_1, d_2, d_3 \ge 2$ (so by Zhang--Cui Section 8, the sorted degree triple is one of $(2,2,2), (2,2,4), (2,4,4), (3,3,3)$). Then:
   - No irrational triad can have $E_0 = \emptyset$ (in particular, all-pole irrational triads are impossible);
   - For $(3, 3, 3)$ and $(2, 4, 4)$, necessarily $E_\infty = \emptyset$ and $|E_0| = 3$ (all three blocks lie in $\mathcal{Z}_{\mathrm{zero}}$);
   - For $(2, 2, 4)$, necessarily $E_\infty = \emptyset$ and $|E_0| \ge 2$;
   - For $(2, 2, 2)$, either $E_\infty = \emptyset$ ($|E_0| \ge 2$) or $|E_\infty| = 2, |E_0| = 1$ with equality in (10) and equal pole valuations.

**Proof.**
1. By (5), $Q(x) \in \mathbb{Z}_{(2)}[x]$ is monic with $Q(x) \equiv x^{n \bmod 2} (x + 1)^{n - (n \bmod 2)} \pmod{2}$, and $Q'(x)/n \in \mathbb{Z}_{(2)}[x]$ is monic of degree $n - 1$. Put $g = \min(v_2(m), v_2(n))$, $m' = m/2^g$, $n' = n/2^g$. Reducing $2^{-g} B_{\ell, m}(x) = m' Q(x) + n'(x - 1)(Q'(x)/n)$ modulo $2$ gives the reduction of Zhang--Cui Eq. (6):
$$
2^{-g} B_{\ell, m}(x) \equiv (x + 1)^{n - 1} \begin{cases} (m' + n')x + 1, & n \text{ odd}, \\ (m' + n')x + m', & n \text{ even} \end{cases} \pmod{2}.
$$
- If $n$ is odd and $m$ is even ($g = 0$, $m'$ even, $n'$ odd), the linear factor is $x + 1$, giving $(x + 1)^n \pmod{2}$ (all $n$ roots ordinary).
- If $n$ is even and $v_2(m) < v_2(n)$ ($m'$ odd, $n'$ even), the linear factor is again $x + 1$, giving $(x + 1)^n \pmod{2}$ (all $n$ roots ordinary; see Zhang--Cui Eq. (6): for even $n$, $(m' + n')x + m' \equiv x + 1 \pmod{2}$ in this case, so this class is already covered there).
- If $v_2(m) = v_2(n)$ ($m', n'$ both odd), $m' + n'$ is even, so the reduction is $(x + 1)^{n-1} \pmod{2}$ of degree $n - 1$. In $B_{\ell, m}(x)$, the leading coefficient is $\ell = m + n$ with $v_2(\ell) > v_2(n)$, while $[x^{n-1}] B_{\ell, m} = -n$ has $v_2(-n) = v_2(n)$. Thus the final segment of the 2-adic Newton polygon has width $1$ and slope $v_2(\ell) - v_2(n) \ge 1$, giving a unique root with $v_2(\lambda_{\mathrm{exc}}) = v_2(n) - v_2(\ell) \le -1$.
- If $n$ is even and $v_2(m) > v_2(n) \ge 1$ ($m'$ even, $n'$ odd), the reduction is $x(x + 1)^{n-1} \pmod{2}$. Since $Q$ is even, $Q(0)$ is a 2-adic unit (all factors in (5) for $j = n/2$ are odd), $Q'(0) = 0$, and $v_2(Q''(0)) = v_2(n)$. Hence $v_2(B_{\ell, m}(0)) = v_2(m Q(0)) = v_2(m)$ and $v_2([x^1] B_{\ell, m}) = v_2(-Q''(0)) = v_2(n) < v_2(m)$. The first segment of the 2-adic Newton polygon therefore has width $1$ and slope $v_2(n) - v_2(m) \le -1$, giving a unique root with $v_2(\lambda_{\mathrm{exc}}) = v_2(m) - v_2(n) \ge 1$.

2. Let $G = \operatorname{Gal}(K/\mathbb{Q})$. For each $\sigma \in G$, define $I_k^\infty(\sigma) = \mathbf{1}[v_2(\sigma(\lambda_k)) < 0]$ and $I_k^0(\sigma) = \mathbf{1}[v_2(\sigma(\lambda_k)) > 0]$. Because $\sigma(\lambda_1) + \sigma(\lambda_2) = \sigma(\lambda_3)$:
   - By the ultrametric triangle inequality, $\sum_{k=1}^3 I_k^\infty(\sigma)$ cannot equal $1$ (a single pole cannot cancel two 2-adic integers). In particular, if $E_\infty = \{i\}$ were a singleton, choosing $\sigma$ sending $\lambda_i$ to its pole gives a contradiction; thus $|E_\infty| \ne 1$.
   - If $E_\infty = \{i, j\}$, then $I_i^\infty(\sigma) = 1 \iff I_j^\infty(\sigma) = 1$ for all $\sigma \in G$, so averaging over $G$ gives $1/d_i = 1/d_j$ ($d_i = d_j$), and the two poles must cancel at leading valuation, forcing $v_2(n_i) - v_2(\ell_i) = v_2(n_j) - v_2(\ell_j)$.
   - Moreover, $\sum_{k=1}^3 I_k^\infty(\sigma) = \sum_{k=1}^3 I_k^0(\sigma) = 0$ is impossible since $1 + 1 \not\equiv 1 \pmod{\mathfrak{p}}$.
   Therefore, for every $\sigma \in G$, either $\sum_{i \in E_\infty} I_i^\infty(\sigma) \ge 2$ or $\sum_{j \in E_0} I_j^0(\sigma) \ge 1$. In both cases,
   $$
   \frac{1}{2} \sum_{i \in E_\infty} I_i^\infty(\sigma) + \sum_{j \in E_0} I_j^0(\sigma) \ge 1.
   $$
   Averaging over $\sigma \in G$ (where $\mathbb{E}[I_i^\infty] = 1/d_i$ for $i \in E_\infty$ and $\mathbb{E}[I_j^0] = 1/d_j$ for $j \in E_0$) yields (10).

3. Direct substitution into (10) with $|E_\infty| \ne 1$:
   - If $E_0 = \emptyset$ and $d_1, d_2, d_3 \ge 2$, the left-hand side of (10) is at most $\frac{1}{2}(1/2 + 1/2 + 1/2) = 3/4 < 1$.
   - For $(3, 3, 3)$, any pole gives at most $\frac{1}{2}(1/3 + 1/3) + 1/3 = 2/3 < 1$.
   - For $(2, 4, 4)$, any two poles give at most $\frac{1}{2}(1/2 + 1/4) + 1/4 = 5/8 < 1$.
   - For $(2, 2, 4)$, any two poles give at most $\frac{1}{2}(1/2 + 1/2) + 1/4 = 3/4 < 1$ (if the $d=4$ is zero) or $\frac{1}{2}(1/2 + 1/4) + 1/2 = 7/8 < 1$ (if a $d=2$ is zero).
   - For $(2, 2, 2)$, three poles give $3/4 < 1$; two poles and one zero give $\frac{1}{2}(1/2 + 1/2) + 1/2 = 1$ (tight). $\square$

**Comparison with Zhang--Cui.** Zhang--Cui Eq. (6) gives the four possible reductions above. Relative to that equation, Theorem 6 separates the exceptional roots into poles and zeros, computes their exact valuations from the Newton polygon, and uses this distinction to obtain the weighted bound (10) in place of Zhang--Cui Eq. (7).

---

## 8. Computational Certification

Every tested algebraic identity, mode equation, Euler coupling integral, elliptic-curve point count, local 2-isogeny obstruction, Runge shifted-polynomial positivity certificate, finite $n = 3$ root check, 2-adic Newton polygon classification through $\ell \le 50$ ($1,225$ blocks), and Markov-bound case enumeration is checked in exact rational/integer arithmetic (zero floating-point operations) by `verify_certificate.py` (114 exact checks, 0 failures, and 16/16 Revision 2 negative controls rejected, fail-closed under `python3 -I -B -O` with exit code `2`).

The 114 checks are the previous 95 plus 19 Revision 2 checks: six check the attribution in the current text of `proof.md`, `RESULTS.md` and `issue_draft.md`, and thirteen are exact computations. See `REVISIONS.md`.

## References

- G. Backus and M. Rieutord, *Completeness of Inertial Modes of an Incompressible Inviscid Fluid in a Corotating Ellipsoid*, [arXiv:1606.02114v2](https://arxiv.org/abs/1606.02114v2), Sec. IV, Eqs. (35)--(41).
- D. J. Ivers, A. Jackson and D. Winch, *Enumeration, orthogonality and completeness of the incompressible Coriolis modes in a sphere*, J. Fluid Mech. 766 (2015), 468--498, [doi:10.1017/jfm.2015.27](https://doi.org/10.1017/jfm.2015.27), Theorems 6.2--6.4 and Sec. 7, Eq. (7.3).
- X. Zhang and Z. Cui, *Exact three-wave resonance in a rotating ball*, [pinned note](https://github.com/DelicateNorman/inertial-wave-triads/blob/edae42e97b676734a0289e169ffebf11de9b9e5d/proof.md), Secs. 6--7, Eqs. (6)--(7).
