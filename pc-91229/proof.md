# PC-91229: Exact M = 1, 2, 3 Thresholds, Single-Shell Lower Bound, Linear S^1 Completeness, and Small-M Chiral-Frame Upper Bounds for SO(3) ACE/MACE

**Problem:** Physics Commons **PC-91229** (Issue #10981): *Does linear spherical-harmonic cutoff $\ell_{\max} = O(M)$ suffice for complete chiral $\mathrm{SO}(3)$ ACE/MACE separation of $M$-neighbor environments at correlation order $\nu_{\max} = M$?*

**Result status:** **Partial progress** (Revision 3). The general problem PC-91229 is settled at the level of asymptotic order by earlier submissions: the accepted submission [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096) proves $M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 17M$ for every $M \ge 1$ at correlation order $M$, and the earlier submission [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075) reports the upper bound $36M$. Thus $\ell_{\max}^{\mathrm{crit}}(M) = \Theta(M)$.

This package gives the following additional results, which do not appear in the [proof of #12096](https://github.com/polioyster-ux/PC-91229/tree/06648b3bfe97317a2b248b20a32429dfbbdc14cd):

- **Theorem 3:** cutoff $\ell_{\max} = M$ suffices on $S^1$ under $\mathrm{SO}(2) \times S_M$ and on single-shell coplanar environments with nonzero dipole moment under $\mathrm{SO}(3) \times S_M$.
- **Theorem 1:** the exact values for $M = 1, 2, 3$, in particular $\ell_{\max}^{\mathrm{crit}}(3) = 4$, and the upper bound $6$ for $\mathrm{O}(3)$ separation on a single shell at $M = 4$. The exact value of $\ell_{\max}^{\mathrm{crit}}(4)$ is not determined here.
- **Theorem 2:** the lower bound $\ell_{\max}^{\mathrm{crit}}(M) \ge M - 1$ already on a single shell, and a multi-degree constraint on the monomials of the invariants.
- **Theorem 5:** an exact counterexample to naive multilinear separation for general permutation groups.
- **Theorem 4:** a two-vector chiral-frame bound $\lfloor (8M^2 - 19M + 10)/2 \rfloor$, which is smaller than $17M$ at $M = 4, 5, 6$ ($31$, $57$, $92$ versus $68$, $85$, $102$) and weaker for every $M \ge 7$. At $M = 3$, Theorem 1 already gives the exact value $4$.

The collision-annihilating factor used in Theorem 2(2) is the same as the factor $D(x)$ used in #12096, which is credited for the general linear bound. The standalone zero-float exact verifier `verify_certificate.py` checks finite instances and algebraic identities: 15,814 theorem checks + 40 adversarial negative controls = 15,854 exact checks. The verifier does not replace the written proofs.

---

## 1. Setup and Exact Shell-Resolved Multipole Reformulation

Fix a cutoff radius $\rho > 0$ and an integer $M \ge 1$. Let $B_\rho^*(0) := \{u \in \mathbb{R}^3 : 0 < \|u\| < \rho\}$ and
$$\mathcal{E}_{\rho, M} := \bigl\{U = (u_1, \dots, u_M) \in (B_\rho^*(0))^M : u_j \neq u_k \text{ for all } j \neq k\bigr\},$$
acted on by $G_M := \mathrm{SO}(3) \times S_M$ via $(R, \sigma) \cdot U := (R u_{\sigma^{-1}(1)}, \dots, R u_{\sigma^{-1}(M)})$. Write $U \cong_{\mathrm{SO}(3)} V$ if $V \in G_M \cdot U$. Let $\mathcal{A}_{\rho, M}(\nu_{\max}, \ell_{\max})$ denote the single-center $\mathrm{SO}(3)$-equivariant ACE/MACE scalar family (with all $\mathrm{SO}(3)$ couplings retained and factor-dependent channel-mixing weights $w_{k\tilde{k}\xi}$), and let $\ell_{\max}^{\mathrm{crit}}(M)$ be the minimum integer $\ell_{\max} \ge 0$ such that $\mathcal{A}_{\rho, M}(M, \ell_{\max})$ is $(G_M, \mathcal{E}_{\rho, M})$-complete.

As established in the problem statement, completeness is independent of $\rho > 0$, environments with distinct radial multisets are separated at $(\nu, \ell) = (1, 0)$, and for a fixed radial multiset decomposing into $s$ shells of sizes $M = M_1 + \dots + M_s$ ($M_a \ge 1$) with unit-vector configurations $\widehat{U} = (\widehat{U}_1, \dots, \widehat{U}_s) \in \prod_{a=1}^s (S^2)^{M_a}_{\mathrm{dist}}$ and shell permutation group $S_{\mathbf{M}} := \prod_{a=1}^s S_{M_a}$, the family $\mathcal{A}_{\rho, M}(M, L)$ spans precisely the real $\mathrm{SO}(3)$-invariant polynomials of degree at most $M$ in the shell-resolved multipoles
$$\mu_{a, \ell, m}(\widehat{U}) := \sum_{\hat{u} \in \widehat{U}_a} Y_\ell^m(\hat{u}) \qquad (1 \le a \le s,\; 0 \le \ell \le L,\; -\ell \le m \le \ell).$$
Equivalently, by $\mathrm{SO}(3)$ complete reducibility and Haar averaging, $\mathcal{A}_{\rho, M}(M, L)$ on fixed shells $(M_1, \dots, M_s)$ spans all functionals of the form
$$F(\widehat{W}) = \sum_{\nu=1}^M \sum_{a_1, \dots, a_\nu} \sum_{\hat{w}_1 \in \widehat{W}_{a_1}, \dots, \hat{w}_\nu \in \widehat{W}_{a_\nu}} \Psi_{a_1, \dots, a_\nu}(\hat{w}_1, \dots, \hat{w}_\nu),$$
where each $\Psi_{a_1, \dots, a_\nu} : (S^2)^\nu \to \mathbb{R}$ is an $\mathrm{SO}(3)$-invariant polynomial of **separate degree at most $L$ in each variable $\hat{w}_\xi$**.

---

## 2. Theorem 1: Exact Small-$M$ Classification ($M = 1, 2, 3$) and $M = 4$ Multilinear Matrix Separation

**Theorem 1.**
1. $\ell_{\max}^{\mathrm{crit}}(1) = 0$ and $\ell_{\max}^{\mathrm{crit}}(2) = 1$.
2. For $M = 3$, $\ell_{\max}^{\mathrm{crit}}(3) = 4$ exactly. Specifically, for every single-shell triple $U = \{\hat{u}_1, \hat{u}_2, \hat{u}_3\} \subset S^2$ with pairwise dot products $d_{ij} = \hat{u}_i \cdot \hat{u}_j$, the unique minimal surviving odd-parity $\nu = 3$ invariant at $\ell_{\max} = 4$,
   $$I_{234}(U) := \varepsilon_{ijk} (T^{(2)}_{\mathrm{tf}})_{ia} (T^{(3)}_{\mathrm{tf}})_{jbc} (T^{(4)}_{\mathrm{tf}})_{kabc},$$
   where $T^{(\ell)}_{\mathrm{tf}} = \sum_{r=1}^3 (\hat{u}_r^{\otimes \ell})_{\mathrm{tf}}$ is the summed traceless symmetric $\ell$-tensor, satisfies the exact polynomial identity
   $$I_{234}(\hat{u}_1, \hat{u}_2, \hat{u}_3) = -\det(\hat{u}_1, \hat{u}_2, \hat{u}_3)\,(d_{12} - d_{13})(d_{12} - d_{23})(d_{13} - d_{23}).$$
   Hence $I_{234}(U) \neq 0$ if and only if $U$ is chiral under $\mathrm{SO}(3) \times S_3$.
3. For $M = 4$, the 10 simple-graph multilinear $S_4$-invariant polynomials $P_H(A) := \sum_{\sigma \in S_4} \prod_{\{i, j\} \in E(H)} A_{\sigma(i), \sigma(j)}$ ($\emptyset \neq H \subseteq K_4$) unconditionally separate all $S_4$-orbits of $4 \times 4$ real symmetric zero-diagonal matrices. Consequently, via Theorem 2(2) below, $\mathcal{A}_{\rho, 4}(4, 6)$ separates all $\mathrm{O}(3) \times S_4$-orbits of single-shell 4-neighbor environments (with separate degree $\le 3$ from $D_{\mathrm{shells}}$ plus $\le 3$ from $P_H$). This is only an upper bound for single-shell $\mathrm{O}(3)$ separation; it does not determine the chiral threshold $\ell_{\max}^{\mathrm{crit}}(4)$.

**Proof.**
*Part 1.* For $M = 1$, $\mathrm{SO}(3)$ acts transitively on each sphere, so $\|u_1\|$ separates all orbits at $\ell_{\max} = 0$. For $M = 2$, the $\mathrm{SO}(3)$-orbit is determined by the radii and $\hat{u}_1 \cdot \hat{u}_2$, recovered from $\mu_{1,1} \cdot \mu_{2,1}$ (two shells) or $\|\mu_{1,1}\|^2 = 2 + 2 \hat{u}_1 \cdot \hat{u}_2$ (single shell) at $\ell_{\max} = 1$; since antipodal vs. non-antipodal pairs have identical $\ell = 0$ multipoles, $\ell_{\max}^{\mathrm{crit}}(2) = 1$.

*Part 2.* For $M = 3$, there are three shell partitions:
- $(1, 1, 1)$: each $\hat{u}_a = \mu_{a, 1}$ is individually recovered at $\ell = 1$; pairwise inner products $\mu_{a,1} \cdot \mu_{b,1}$ ($\nu = 2$) and $\det(\mu_{1,1}, \mu_{2,1}, \mu_{3,1})$ ($\nu = 3$) separate all $\mathrm{SO}(3)$-orbits at $\ell_{\max} = 1$.
- $(2, 1)$: let $\widehat{U}_1 = \{\hat{u}_1, \hat{u}_2\}$ and $\widehat{U}_2 = \{v\}$, and write $\mu_{1,1} = \hat{u}_1 + \hat{u}_2$ and $T^{(2)}(\widehat{U}_1) = \hat{u}_1\hat{u}_1^T + \hat{u}_2\hat{u}_2^T$. Since $|\hat{u}_1| = |\hat{u}_2|$, one has $(\hat{u}_2 - \hat{u}_1)\cdot(\hat{u}_1 + \hat{u}_2) = 0$, so the perpendicular-bisector plane of the segment joining $\hat{u}_1$ and $\hat{u}_2$ is the plane through the origin orthogonal to $\hat{u}_2 - \hat{u}_1$. Reflection through that plane swaps $\hat{u}_1$ and $\hat{u}_2$, and it fixes $v$ if and only if $(\hat{u}_2 - \hat{u}_1)\cdot v = 0$, that is $\hat{u}_1\cdot v = \hat{u}_2\cdot v$. The same equality is the condition for reflection through the plane spanned by $v$ and $\hat{u}_1 + \hat{u}_2$ to swap $\hat{u}_1$ and $\hat{u}_2$: that plane has normal parallel to $v \times (\hat{u}_1 + \hat{u}_2)$, and $\hat{u}_1 - \hat{u}_2$ is parallel to the normal only when it is orthogonal to both generators, of which the orthogonality to $\hat{u}_1 + \hat{u}_2$ is automatic. Thus a $(2, 1)$ configuration is not achiral in general.

  The vectors $\hat{u}_1 = (1, 0, 0)$, $\hat{u}_2 = (3/5, 4/5, 0)$ and $v = (2/7, 3/7, 6/7)$ are a unit example with $\hat{u}_1\cdot v = 2/7 \neq 18/35 = \hat{u}_2\cdot v$ and $\det(\hat{u}_1, \hat{u}_2, v) = 24/35 \neq 0$. Replacing $v$ by $(2/7, 3/7, -6/7)$ preserves $\hat{u}_1\cdot\hat{u}_2$, $s_1 = \hat{u}_1\cdot v + \hat{u}_2\cdot v$ and $s_2 = (\hat{u}_1\cdot v)^2 + (\hat{u}_2\cdot v)^2$, and it changes the sign of the determinant. The ordered dot pattern $(2/7, 18/35)$ is distinct from $(18/35, 2/7)$. A proper rotation preserves both the ordered dots and the determinant, and the label swap exchanges the dot pattern and changes the sign of the determinant, so neither element of $S_2$ carries the configuration to this mirror image. The configuration is chiral. Its mirror image agrees with it on $\hat{u}_1\cdot\hat{u}_2$, on $s_1$ and on $s_2$.

  The $\mathrm{SO}(3)\times S_2$-orbit is determined by $\hat{u}_1\cdot\hat{u}_2$ (from $\|\mu_{1,1}\|^2 = 2 + 2\hat{u}_1\cdot\hat{u}_2$), by $s_1 = \mu_{1,1}\cdot v$ ($\nu = 2$, $\ell = 1$), by $s_2 = v^T T^{(2)}_{\mathrm{tf}}(\widehat{U}_1)v + 2/3$ ($\nu = 3$, $\ell = 2$), and by
  $$\chi(\widehat{U}_1, v) := \det\bigl(\mu_{1,1},\, T^{(2)}(\widehat{U}_1)\, v,\, v\bigr).$$
  Multilinearity gives $\det(\mu_{1,1}, T^{(2)} v, v) = (\hat{u}_1\cdot v)\det(\hat{u}_2, \hat{u}_1, v) + (\hat{u}_2\cdot v)\det(\hat{u}_1, \hat{u}_2, v)$, hence the identity
  $$\chi(\widehat{U}_1, v) = \bigl((\hat{u}_2 - \hat{u}_1)\cdot v\bigr)\,\det(\hat{u}_1, \hat{u}_2, v).$$
  The same value is obtained if $T^{(2)}$ is replaced by its traceless part, because $\det(\mu_{1,1}, v, v) = 0$. Equivalently, $\chi$ is the sum of $\Psi(x, y, v) = \det\bigl(x,\, (y\cdot v)\, y,\, v\bigr)$ over $x, y \in \widehat{U}_1$. The summand has separate degree $1$ in $x$ and separate degree $2$ in $y$ and in $v$, and the diagonal terms $x = y$ vanish, so $\chi \in \mathcal{A}_{\rho, 3}(3, 2)$: correlation order $3$ and cutoff $2$. Swapping $\hat{u}_1$ and $\hat{u}_2$ preserves $\chi$, and a proper rotation preserves $\chi$.

  The numbers $s_1$ and $s_2$ determine the multiset $\{\hat{u}_1\cdot v,\, \hat{u}_2\cdot v\}$. If the two dots differ, the sign of $\chi$ is the orientation once the larger dot is assigned to one label, and the label swap does not change the orbit. If the two dots agree and $\hat{u}_1 + \hat{u}_2 \neq 0$, rotation by $\pi$ about $\hat{u}_1 + \hat{u}_2$ swaps $\hat{u}_1$ and $\hat{u}_2$ and reverses the normal to their plane, so the two signs of the out-of-plane component are one $\mathrm{SO}(3)\times S_2$-orbit; here $\chi = 0$. If $\hat{u}_1 = -\hat{u}_2$, then $\det(\hat{u}_1, \hat{u}_2, v) = 0$ and rotation about $\hat{u}_1$ acts transitively on each latitude, so again one orbit and $\chi = 0$. If the determinant vanishes for any other reason, the three vectors lie in a plane through the origin and reflection through that plane fixes them. Thus $\chi = 0$ exactly for the achiral configurations, the four invariants separate the $\mathrm{SO}(3)\times S_2$-orbits, and $\ell_{\max} = 2$ still suffices for the partition $(2, 1)$. The lower bound $\ell_{\max}^{\mathrm{crit}}(3) \ge 4$ is read from the single-shell partition $(3)$ below, so $\ell_{\max}^{\mathrm{crit}}(3) = 4$ is unchanged.
- $(3)$: for a single shell of 3 distinct unit vectors, $\|\mu_\ell\|^2 = \frac{2\ell+1}{4\pi}(3 + 2\sum_{i<j} P_\ell(d_{ij}))$ for $\ell = 1, 2, 3$ recovers the power sums $S_1, S_2, S_3$ of $\{d_{12}, d_{13}, d_{23}\}$, which by Newton's identities uniquely determine the multiset $\{d_{12}, d_{13}, d_{23}\}$ and hence the $\mathrm{O}(3) \times S_3$-orbit at $\nu = 2, \ell_{\max} = 3$. For chirality, the only odd-sum triangle-valid triples $0 \le \ell_1 \le \ell_2 \le \ell_3 \le 3$ are $(1,1,1), (1,2,2), (1,3,3), (2,2,3), (3,3,3)$; each repeats a degree and has Wigner $3j$ exchange phase $(-1)^{\ell_1 + \ell_2 + \ell_3} = -1$, so every single-shell $\nu \le 3, \ell_{\max} \le 3$ odd invariant vanishes identically, forcing $\ell_{\max}^{\mathrm{crit}}(3) \ge 4$. At $\ell_{\max} = 4$, $(2, 3, 4)$ is the unique distinct odd-sum triangle-valid triple. By $\mathrm{SO}(3) \times S_3$ invariance and odd reflection parity, $I_{234}(\hat{u}_1, \hat{u}_2, \hat{u}_3)$ is a homogeneous degree-9 polynomial divisible by $\det(\hat{u}_1, \hat{u}_2, \hat{u}_3)$ (degree 3) and by the antisymmetric Vandermonde factor $(d_{12} - d_{13})(d_{12} - d_{23})(d_{13} - d_{23})$ (degree 6, since $I_{234}$ vanishes whenever two pairwise distances coincide, as the configuration then admits a reflection plane). Degree matching ($3 + 6 = 9$) forces $I_{234} = c \det(\hat{u}_1, \hat{u}_2, \hat{u}_3)(d_{12} - d_{13})(d_{12} - d_{23})(d_{13} - d_{23})$ for a universal constant $c \in \mathbb{Q}$; exact rational evaluation on Pythagorean unit triples gives $c = -1$. Since a 3-point shell is chiral if and only if $\det(\hat{u}_1, \hat{u}_2, \hat{u}_3) \neq 0$ and $d_{12}, d_{13}, d_{23}$ are pairwise distinct, $I_{234}$ separates every chiral triple from its mirror image. Thus $\ell_{\max}^{\mathrm{crit}}(3) = 4$.

*Part 3.* Label the 6 off-diagonal entries of a $4 \times 4$ real symmetric matrix $A$ as $(a, b, c, d, e, f) = (A_{01}, A_{02}, A_{03}, A_{12}, A_{13}, A_{23})$, whose 3 opposite-edge pairs on $K_4$ are $\{a, f\}, \{b, e\}, \{c, d\}$. For every $\lambda \in \mathbb{R}$, $P_H(A - \lambda J) = \sum_{H' \subseteq H} (-\lambda)^{|E(H)| - |E(H')|} P_{H'}(A)$ is determined by $\{P_{H'}(A)\}$. Direct expansion gives the exact identities
$$P_{2K_2}(A) = 8(af + be + cd), \qquad P_{C_4}(A) = 8(afbe + afcd + becd), \qquad P_{K_4}(A) = 24(afbecd).$$
Applying these to $A - \lambda J$ for all $\lambda \in \mathbb{R}$ uniquely determines the multiset of monic quadratic polynomials $\{(a - \lambda)(f - \lambda), (b - \lambda)(e - \lambda), (c - \lambda)(d - \lambda)\}$, and hence the unordered triple of unordered opposite-edge pairs $\{\{a, f\}, \{b, e\}, \{c, d\}\}$. Up to $S_4$ isomorphism, there are at most two ways to assign 3 opposite-edge pairs to $K_4$, related by swapping $a \leftrightarrow f$ (which exchanges the 4 triangles $K_3$ with the 4 stars $K_{1,3}$). Direct expansion yields the exact identity
$$P_{K_3}(A) - P_{K_{1,3}}(A) = 6\bigl((abd + ace + bcf + def) - (abc + ade + bdf + cef)\bigr) = -6(a - f)(b - e)(c - d).$$
If $a = f$ or $b = e$ or $c = d$, the two assignments are $S_4$-isomorphic; otherwise $(a - f)(b - e)(c - d) \neq 0$ and $P_{K_3} - P_{K_{1,3}}$ separates them. $\square$

---

## 3. Theorem 2: Single-Shell Linear Lower Bound, Bijection-Isolation Reduction, and Multi-Degree Constraint

**Theorem 2.**
1. *(Single-shell lower bound.)* For every integer $M \ge 2$ and every $\rho > 0$, there exist two non-$\mathrm{O}(3) \times S_M$-equivalent **single-shell** environments $U(0), U(\pi/(M-1)) \in \mathcal{E}_{\rho, M}$ (all $M$ points on the same sphere of radius $\frac{1}{2}\rho$) such that $E(U(0)) = E(U(\pi/(M-1)))$ for every $E \in \mathcal{A}_{\rho, M}(\nu_{\max}, M - 2)$ and every $\nu_{\max} \ge 1$ (even $\nu_{\max} = \infty$). In particular, $\ell_{\max}^{\mathrm{crit}}(M) \ge M - 1$ already on a single shell $s = 1$. The numerical lower bound $M - 1$ is the one from the proposal #10981, whose example, also used in #12096, places the points on two different radii.
2. *(Bijection-isolation reduction.)* For any shell decomposition $M = M_1 + \dots + M_s$ and any $\mathrm{SO}(3)$-invariant polynomial $\Phi(x_1, \dots, x_M)$ of separate degree at most $d$ in each $x_i$, define the shell collision-annihilating factor
   $$D_{\mathrm{shells}}(x_1, \dots, x_M) := \prod_{a=1}^s \prod_{\substack{i < j \\ i, j \in \mathrm{shell}\,a}} (1 - x_i \cdot x_j),$$
   which is $\mathrm{SO}(3)$-invariant of separate degree $M_a - 1 \le M - 1$ in each $x_i$. Then $F_\Phi(\widehat{W}) := \sum_{\hat{w}_1 \in \widehat{W}_{a_1}, \dots, \hat{w}_M \in \widehat{W}_{a_M}} D_{\mathrm{shells}}(\hat{w}_1, \dots, \hat{w}_M) \Phi(\hat{w}_1, \dots, \hat{w}_M)$ belongs to $\mathcal{A}_{\rho, M}(M, (M - 1) + d)$ and satisfies
   $$F_\Phi(\widehat{W}) = c(\widehat{W}) \sum_{\sigma \in S_{\mathbf{M}}} \Phi(\sigma \cdot \widehat{W}), \qquad c(\widehat{W}) := \prod_{a=1}^s \prod_{\{\hat{w}, \hat{w}'\} \subset \widehat{W}_a} (1 - \hat{w} \cdot \hat{w}') > 0.$$
   Hence $\ell_{\max}^{\mathrm{crit}}(M) \le (M - 1) + d_{\mathrm{sep}}(M)$, where $d_{\mathrm{sep}}(M)$ is the separate-degree separation threshold for $\mathrm{SO}(3) \times S_{\mathbf{M}}$ on $\prod_a (S^2)^{M_a}_{\mathrm{dist}}$.
3. *(Exact multi-degree constraint.)* Every monomial $m(\hat{w}_1, \dots, \hat{w}_M)$ with degrees $(d_1, \dots, d_M)$ appearing in the expansion of any $F \in \mathcal{A}_{\rho, M}(M, L)$ satisfies
   $$\sum_{j=1}^M \left\lceil \frac{d_j}{L} \right\rceil \le M.$$
   In particular, any monomial touching all $M$ points ($d_j \ge 1$ for all $j$) satisfies $d_j \le L$ for every $j$.

**Proof.**
*Part 1.* Set $q := M - 1 \ge 1$, place $\hat{u}_1 := (\frac{3}{5}, 0, \frac{4}{5}) \in S^2$, and place a regular $q$-gon ring at latitude $z_0 = \frac{3}{5}$, radius $r_0 = \frac{4}{5}$ on the **same** unit sphere $S^2$:
$$\hat{u}_{j+1}(\beta) := \left(\frac{4}{5}\cos\left(\frac{2\pi j}{q} + \beta\right),\; \frac{4}{5}\sin\left(\frac{2\pi j}{q} + \beta\right),\; \frac{3}{5}\right) \qquad (j = 0, \dots, q - 1).$$
Since $z_1 = \frac{4}{5} \neq \frac{3}{5} = z_0$, all $M$ unit vectors are pairwise distinct for every $\beta$. Comparing $\beta = 0$ and $\beta = \pi/q$, the minimum squared distance from $\hat{u}_1$ to the ring is $2 - 2(\frac{12}{25} + \frac{12}{25}\max_j \cos(\frac{2\pi j}{q} + \beta))$, which rises strictly from $\frac{2}{25}$ at $\beta = 0$ to $\frac{2}{25} + \frac{24}{25}(1 - \cos(\pi/q)) > \frac{2}{25}$ at $\beta = \pi/q$, while all ring-ring pairwise distances are invariant under $\beta$; thus $U(0) \not\cong_{\mathrm{O}(3)} U(\pi/q)$. Yet for every $0 \le \ell \le q - 1 = M - 2$ and every $m \in \{-\ell, \dots, \ell\}$ with $m \neq 0$, the ring character sum $\sum_{j=0}^{q-1} e^{i m (2\pi j / q + \beta)} = 0$, while the $m = 0$ term and $\hat{u}_1$ are independent of $\beta$. Thus $\mu_{\ell, m}(U(0)) = \mu_{\ell, m}(U(\pi/q))$ for all $\ell \le M - 2$.

*Part 2.* (The same collision factor is used in the earlier submission [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096).) Since $D_{\mathrm{shells}}(\hat{w}_1, \dots, \hat{w}_M) = 0$ whenever $\hat{w}_i = \hat{w}_j$ for two slots $i \neq j$ in the same shell, only bijections $(\hat{w}_1, \dots, \hat{w}_M) = \sigma \cdot \widehat{W}$ ($\sigma \in S_{\mathbf{M}}$) survive in the sum, and $D_{\mathrm{shells}}(\sigma \cdot \widehat{W}) = c(\widehat{W}) > 0$ is independent of $\sigma$. Taking $\Phi \equiv 1$ already recovers $c(\widehat{W}) |S_{\mathbf{M}}|$ at $\ell_{\max} = M - 1$, so any separating $S_{\mathbf{M}}$-invariant $\sum_\sigma \Phi(\sigma \cdot \widehat{W})$ of separate degree $d$ separates $\widehat{U}, \widehat{V}$ at $\ell_{\max} = (M - 1) + d$.

*Part 3.* Every term in $\prod_{\xi=1}^\nu (\sum_{j} Y_{\ell_\xi}^{m_\xi}(\hat{w}_j))$ with $\nu \le M$ and $\ell_\xi \le L$ picks each point $\hat{w}_j$ some multiplicity $k_j \ge 0$ with $\sum_{j=1}^M k_j = \nu \le M$, yielding degree $d_j \le k_j L$, whence $\lceil d_j / L \rceil \le k_j$ and $\sum_{j=1}^M \lceil d_j / L \rceil \le M$. $\square$

---

## 4. Theorem 3: Linear-Cutoff Completeness ($\ell_{\max} = M$) on $S^1$ and Dipole-Nonzero Coplanar Environments

**Theorem 3.**
1. *(Rank-2 vs. rank-3 separation.)* Any coplanar environment ($\mathrm{rank}(U) \le 2$) is separated from every non-coplanar environment ($\mathrm{rank}(V) = 3$) already in $\mathcal{A}_{\rho, M}(3, 2)$ via $\det(\sum_{j=1}^M \hat{u}_j \hat{u}_j^T) = \frac{1}{6} \sum_{i,j,k} \det(\hat{u}_i, \hat{u}_j, \hat{u}_k)^2$.
2. *(Exact $\mathrm{SO}(2)$ linear completeness on $S^1$.)* For every integer $M \ge 1$, the $\mathrm{SO}(2)$-invariant polynomials of degree at most $M$ in the Fourier power sums $\{p_m(Z) := \sum_{j=1}^M z_j^m : -M \le m \le M\}$ separate all $\mathrm{SO}(2) \times S_M$-orbits of $M$-element subsets $Z \subset S^1$.
3. *(Unconditional $\mathrm{SO}(3)$ linear completeness on dipole-nonzero single-shell coplanar environments.)* For every $M \ge 1$, $\mathcal{A}_{\rho, M}(M, M)$ separates all $\mathrm{SO}(3) \times S_M$-orbits of single-shell coplanar environments with nonzero dipole moment $\mu_1(\widehat{U}) \neq 0$.

**Proof.**
*Part 1.* The $3 \times 3$ positive semidefinite matrix $G(\widehat{U}) := \sum_{j=1}^M \hat{u}_j \hat{u}_j^T = T^{(2)}_{\mathrm{tf}}(\widehat{U}) + \frac{M}{3} I_3$ is linear in $\mu_{2}$ and $\mu_0$, so $\det G(\widehat{U})$ is an $\mathrm{SO}(3)$-invariant polynomial of degree 3 in $\{\mu_0, \mu_2\}$, hence lies in $\mathcal{A}_{\rho, M}(3, 2)$, and vanishes if and only if $\mathrm{rank}(\widehat{U}) \le 2$.

*Part 2.* Let $Z, W \subset S^1$ be $M$-element subsets agreeing on all $\mathrm{SO}(2)$-invariant polynomials of degree $\le M$ in $\{p_m : |m| \le M\}$. For every $1 \le m \le M$, $|p_m(Z)|^2 = p_m p_{-m}$ (degree 2) agrees, so $S_M := \{m \in \{1, \dots, M\} : p_m(Z) \neq 0\}$ is identical for $Z$ and $W$, and $p_m(W) = e^{i\theta_m} p_m(Z)$ for $m \in S_M$. If $S_M = \{M\}$, both are regular $M$-gons and hence $\mathrm{SO}(2)$-equivalent. Otherwise, letting $g = \gcd(S_M)$, both $Z$ and $W$ are invariant under rotation by $2\pi/g$; replacing $z \mapsto z^g$ reduces $M$ to $M/g$ without decreasing $\nu_{\max} = M \ge M/g$, so assume $\gcd(S_M) = 1$ and $M \ge 3$.

Let $a := \min S_M$. Since $|z_j| = 1$, the characteristic polynomial $P_Z(z) = \prod_{j=1}^M (z - z_j) = \sum_{k=0}^M (-1)^k e_k z^{M-k}$ is self-inversive: $e_{M-k} = e_M \overline{e_k}$ for all $0 \le k \le M$, with $|e_M| = 1$. From $p_1 = \dots = p_{a-1} = 0$, Newton's identities give $e_1 = \dots = e_{a-1} = 0$ and $e_a = (-1)^{a-1} p_a / a \neq 0$. By self-inversiveness, $e_{M-a+1} = \dots = e_{M-1} = 0$ and $e_{M-a} = e_M \overline{e_a} \neq 0$, which forces $a \le \lfloor M/2 \rfloor$.

We claim that $T := S_M \cap \{a, a+1, \dots, M - a\}$ satisfies $\gcd(T) = 1$. Indeed, let $g' := \gcd(T) \ge 1$, and suppose $g' > 1$. Since $\gcd(S_M) = 1$, there exists a smallest $b \in S_M$ with $g' \nmid b$, and necessarily $b > M - a$. If $M - a < b \le M - 1$, then $e_b = 0$, and in Newton's identity $p_b = \sum_{j=1}^{b-1} (-1)^{j-1} e_j p_{b-j}$ every term vanishes: if $g' \mid j$ then $g' \nmid (b - j)$ with $b - j < b$ so $p_{b-j} = 0$, while if $g' \nmid j$ then every monomial in $e_j$ has index-sum $j$ and must contain some $p_r$ with $g' \nmid r, r \le j < b$, so $e_j = 0$; hence $p_b = 0$, contradiction. If $b = M$ (so $g' \nmid M$), then $g' \mid a$ implies $g' \nmid (M - a)$, yet $e_{M-a} \neq 0$ forces some $p_r \neq 0$ with $g' \nmid r$ and $r \le M - a$, contradicting $g' = \gcd(T)$. Thus $\gcd(T) = 1$.

Now rotate $W$ by $\mathrm{SO}(2)$ so that $p_a(W) = p_a(Z)$ ($\theta_a = 0$). For every $b \in T \setminus \{a\}$, we have $a + b \le M$, so the degree-$(a+b) \le M$ invariant $p_a^b p_{-b}^a$ agrees on $Z$ and $W$, forcing $a \theta_b \equiv 0 \pmod{2\pi}$, i.e. $\theta_b \in \frac{2\pi}{a}\mathbb{Z}$. Choose a minimal divisor chain $a = g_0 > g_1 > \dots > g_r = 1$ with $g_j = \gcd(g_{j-1}, b_j)$ ($b_j \in T$) and quotients $d_j := g_{j-1}/g_j \ge 2$ ($\prod_{j=1}^r d_j = a$). Every $c \in T$ satisfies $c + \sum_{j=1}^r y_j b_j \equiv 0 \pmod{a}$ for some integers $|y_j| \le \lfloor d_j / 2 \rfloor$. Because $d_j \ge 2$ implies $\sum_{j=1}^r d_j \le \prod_{j=1}^r d_j = a$ by induction, we have $\sum_{j=1}^r |y_j| \le \frac{a}{2}$. Setting $x := -(c + \sum_{j=1}^r y_j b_j)/a$ gives $x a + \sum_{j=1}^r y_j b_j + c = 0$ with $\ell_1$-norm
$$|x| + \sum_{j=1}^r |y_j| + 1 \le \frac{(a/2)(M - a) + (M - a)}{a} + \frac{a}{2} + 1 = \frac{M}{2} + \frac{M}{a} \le M$$
(for $a \ge 2$; for $a = 1$, $\theta_b \in 2\pi\mathbb{Z}$ already). Thus the degree-$\le M$ monomial $p_a^x (\prod_{j=1}^r p_{b_j}^{y_j}) p_c$ agrees on $Z$ and $W$.

**Lemma 3.1 (common rotation).** Let $a \ge 2$ and let $a = g_0 > g_1 > \dots > g_r = 1$ be a chain as above. After the normalization $\theta_a \equiv 0 \pmod{2\pi}$, there exists a unique $k \in \mathbb{Z}/a\mathbb{Z}$ such that
$$\theta_{b_j} \equiv \frac{2\pi k b_j}{a} \pmod{2\pi} \qquad \text{for all } j = 1, \dots, r.$$

*Proof of Lemma 3.1.* Write $\theta_m \equiv 2\pi t_m/a \pmod{2\pi}$ with $t_m \in \mathbb{Z}/a\mathbb{Z}$ for $m \in T$, so $t_a = 0$. For integers $u_m$, $m \in T$, satisfying $\sum_m m u_m = 0$ and $\sum_m |u_m| \le M$, the monomial
$$\Phi_u := \prod_{m \in T,\, u_m > 0} p_m^{u_m} \prod_{m \in T,\, u_m < 0} p_{-m}^{-u_m}$$
is $\mathrm{SO}(2)$-invariant. Since $p_{-m} = \overline{p_m}$ and all $p_m$, $m \in T$, are nonzero,
$$\frac{\Phi_u(W)}{\Phi_u(Z)} = \exp\Bigl(i \sum_m u_m \theta_m\Bigr) = 1, \qquad\text{hence}\qquad \sum_m u_m t_m \equiv 0 \pmod a.$$
Combining factors with the same index can only lower the degree, so it is enough to bound the sum of absolute values before combining them.

First, induction gives $g_n = \gcd(a, b_1, \dots, b_n)$. We show that every integer $h$ divisible by $g_n$, for $0 \le n \le r$, can be written
$$h \equiv \sum_{i=1}^n y_i b_i \pmod a, \qquad y_i \in \mathbb{Z}, \quad |y_i| \le \left\lfloor \frac{d_i}{2} \right\rfloor.$$
For $n = 0$ this says that $a$ divides $h$. Assume it for $n - 1$. Since $g_n = \gcd(g_{n-1}, b_n)$, the integers $b_n/g_n$ and $d_n = g_{n-1}/g_n$ are coprime. Hence $y_n (b_n/g_n) \equiv h/g_n \pmod{d_n}$ has a solution, and the $d_n$ consecutive integers
$$-\left\lfloor\frac{d_n - 1}{2}\right\rfloor, \dots, \left\lfloor\frac{d_n}{2}\right\rfloor$$
contain a representative with $|y_n| \le \lfloor d_n/2 \rfloor$. Then $g_{n-1}$ divides $h - y_n b_n$, and the inductive hypothesis applies to this difference. Taking $n = r$ and $h = -c$ also supplies the coefficients $y_j$ used above for every $c \in T$.

Now fix $1 \le j \le r$. Since $d_j b_j = g_{j-1}(b_j/g_j)$, the integer $d_j b_j$ is divisible by $g_{j-1}$. Applying the representation with $n = j - 1$ gives integers $z_{j,i}$ and $x_j$ with
$$d_j b_j = \sum_{i=1}^{j-1} z_{j,i} b_i + x_j a, \qquad |z_{j,i}| \le \left\lfloor \frac{d_i}{2} \right\rfloor.$$
Let $S_j := d_j + \sum_{i<j} |z_{j,i}|$. For any integers $d_1, \dots, d_q \ge 2$, $\sum_{i=1}^q d_i \le \prod_{i=1}^q d_i$: this holds for $q = 1$, and if $P \ge 2$ is the preceding product and $d \ge 2$, then $Pd - (P+d) = (P-1)(d-1) - 1 \ge 0$. Therefore
$$S_j \le \sum_{i=1}^j d_i \le \prod_{i=1}^j d_i = \frac{a}{g_j} \le a.$$
Each $b_i$ lies in $T$, so $0 < b_i \le M - a$. Thus $a|x_j| \le S_j(M-a)$, and the degree of the corresponding monomial
$$\Phi^{(j)} := p_{b_j}^{d_j} \prod_{i<j} p_{b_i}^{-z_{j,i}}\, p_a^{-x_j},$$
where negative powers denote positive powers of the conjugate frequency, satisfies
$$S_j + |x_j| \le S_j + \frac{S_j(M-a)}{a} = \frac{S_j M}{a} \le M.$$
Consequently, for every $j = 1, \dots, r$,
$$d_j t_{b_j} \equiv \sum_{i<j} z_{j,i} t_{b_i} \pmod a.$$

We now construct $k$ by induction along the chain. For $j = 1$, $d_1 t_{b_1} = a q$ for some integer $q$. Since $a = d_1 g_1$, $t_{b_1} = g_1 q$. As $g_1 = \gcd(a, b_1)$, there is $k_1$ with $k_1 b_1 \equiv t_{b_1} \pmod a$.

Suppose $j \ge 2$ and $k_{j-1} b_i \equiv t_{b_i} \pmod a$ for all $i < j$, and set $\Delta_j := t_{b_j} - k_{j-1} b_j$. The relation for $j$ gives
$$d_j \Delta_j \equiv \sum_{i<j} z_{j,i} t_{b_i} - k_{j-1} d_j b_j \equiv k_{j-1}\Bigl(\sum_{i<j} z_{j,i} b_i - d_j b_j\Bigr) \equiv 0 \pmod a.$$
Put $q_j := a/g_{j-1}$. For every integer $s$, changing $k_{j-1}$ to $k_{j-1} + q_j s$ preserves all earlier congruences, because $g_{j-1}$ divides $b_i$ for $i < j$. It remains to solve $q_j b_j s \equiv \Delta_j \pmod a$. This linear congruence is solvable if and only if $\gcd(q_j b_j, a)$ divides $\Delta_j$. Since $a = q_j g_{j-1}$,
$$\gcd(q_j b_j, a) = q_j \gcd(b_j, g_{j-1}) = q_j g_j = \frac{a}{d_j},$$
and $d_j \Delta_j \equiv 0 \pmod a$ means precisely that $a/d_j$ divides $\Delta_j$. Thus such an $s$ exists. After $r$ steps we obtain the required $k$.

For uniqueness, if $k$ and $k'$ both work, then $k - k'$ multiplied by every $b_j$ is $0$ modulo $a$. Since $\gcd(a, b_1, \dots, b_r) = 1$, a linear combination gives $k \equiv k' \pmod a$. $\square$

Continue with the proof of Theorem 3(2). For $a \ge 2$, apply Lemma 3.1 and multiply every point of $W$ by $e^{-2\pi i k/a}$. This multiplies $p_m(W)$ by $e^{-2\pi i km/a}$. Since $a k \equiv 0 \pmod a$, it preserves $\theta_a \equiv 0$, and it makes $\theta_{b_j} \equiv 0 \pmod{2\pi}$ simultaneously for all $j$. The relation $xa + \sum_j y_j b_j + c = 0$ and the corresponding invariant monomial above then give $\theta_c \equiv 0 \pmod{2\pi}$ for every $c \in T$. For $a = 1$ the same conclusion already follows from $\theta_c \in 2\pi\mathbb{Z}$. Hence $p_m(W) = p_m(Z)$ for all $m \le M - a$. Finally, for $M - a < m < M$, $e_m = 0$ expresses $p_m$ via Newton's identity purely in terms of $\{p_r : r \le M - a\}$; and $e_M = e_{M-a} / \overline{e_a}$ determines $e_M$ and hence $p_M$. Thus $p_m(W) = p_m(Z)$ for all $1 \le m \le M$, so $W = Z$.

*Part 3.* On a single coplanar shell $S^1 \subset S^2$, $\mathrm{SO}(3)$ induces $\mathrm{O}(2)$ on $S^1$, whose degree-$\le M$ invariants are generated by $\operatorname{Re}(f)$ over $\mathrm{SO}(2)$-invariant monomials $f$ of degree $\le M$. When $\mu_1(\widehat{U}) \neq 0$, we have $a = 1$, so $T = S_M \cap \{1, \dots, M - 1\}$. Rotating so $p_1(Z) = p_1(W) > 0$, for every $b \in T \setminus \{1\}$ the monomial $p_1^b p_{-b}$ has degree $b + 1 \le M$, forcing $\theta_b(W) \equiv \pm \theta_b(Z) \pmod{2\pi}$. For any two $1 < b < c \le M - 1$, the monomial $p_1^{c-b} p_b p_{-c}$ has degree $(c - b) + 2 \le M - 1 < M$, so $\cos(\theta_b(W) - \theta_c(W)) = \cos(\theta_b(Z) - \theta_c(Z))$ locks all signs simultaneously to a single global $\varepsilon \in \{+1, -1\}$. Conjugating $W$ if $\varepsilon = -1$ gives $p_m(W) = p_m(Z)$ for all $m \le M - 1$; since $e_1 = p_1 \neq 0$, self-inversiveness $e_M = e_{M-1} / \overline{e_1}$ determines $e_M$ and hence $p_M(W) = p_M(Z)$, so $W \in \mathrm{O}(2) \cdot Z$. $\square$

---

## 5. Theorem 4: $r = 2$ Chiral-Frame Quadratic Upper Bound, Smaller than $17M$ at $M = 4, 5, 6$

**Theorem 4.** For every integer $M \ge 3$ and every $\rho > 0$,
$$\ell_{\max}^{\mathrm{crit}}(M) \le \left\lfloor \frac{8 M^2 - 19 M + 10}{2} \right\rfloor = 4 M^2 - \left\lceil \frac{19 M}{2} \right\rceil + 5.$$
Let $Q(M) := \lfloor (8 M^2 - 19 M + 10)/2 \rfloor$ denote this upper bound. Compared with the bound $17M$ of the earlier accepted submission [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096), the values are

| $M$ | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|
| $Q(M)$ | 31 | 57 | 92 | 134 | 185 |
| $17M$ | 68 | 85 | 102 | 119 | 136 |

Thus Theorem 4 gives a smaller upper bound only at $M = 4, 5, 6$ among $M \ge 4$. For $M = 3$, $Q(3) = 12$ is not needed, since Theorem 1 gives $\ell_{\max}^{\mathrm{crit}}(3) = 4$ exactly. For every $M \ge 7$, Theorem 4 is weaker than #12096: writing $M = 7 + n$ with $n \ge 0$,
$$8M^2 - 19M + 10 - 34M = 8n^2 + 59n + 31 > 0,$$
and dividing by $2$ and using that $17M$ is an integer gives $Q(M) > 17M$. The earlier submission [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075) also reports a linear bound, $36M$. No claim is made that $Q(M)$ is attained by $\ell_{\max}^{\mathrm{crit}}(M)$. Credit for establishing the linear order of the general threshold belongs to these earlier submissions.

**Proof.** Fix a shell decomposition $M = M_1 + \dots + M_s$ and two configurations $\widehat{U}, \widehat{V} \in \prod_{a=1}^s (S^2)^{M_a}_{\mathrm{dist}}$ with $\widehat{U} \not\cong_{\mathrm{SO}(3)} \widehat{V}$, and let $A = \widehat{U}^T \widehat{U}$ and $B = \widehat{V}^T \widehat{V}$ be their $M \times M$ unit-diagonal Gram matrices ($A_{ii} = B_{ii} = 1$).
1. *Rank reduction.* If $\mathrm{rank}(A) \neq \mathrm{rank}(B)$, $\operatorname{tr}(C^k)$ for $k \le 3$ separates them at total degree $\le 6$ in $X$ ($\ell_{\max} \le 3$). If $\mathrm{rank}(A) = \mathrm{rank}(B) = 1$, all points are $\pm \hat{n}$ and each shell has size $\le 2$; $\ell_{\max} = 1$ suffices. So assume $\mathrm{rank}(A) = \mathrm{rank}(B) = r \in \{2, 3\}$.
2. *Same-row-multiset reduction.* For each vertex $i$ in shell $a$, define its shell-resolved off-diagonal power-sum vector $\mathrm{pw}_i(C) := (\sum_{j \in \mathrm{shell}\,b,\, j \neq i} C_{ij}^k)_{1 \le b \le s,\, 1 \le k \le M_b - \delta_{ab}}$, whose components have degree at most $\max_b (M_b - \delta_{ab}) \le M - 1$ in $C$. If the multiset of $\mathrm{pw}_i(A)$ ($i \in \mathrm{shell}\,a$) differs from that of $B$ for some shell $a$, a separating linear functional $\pi$ yields $\sum_{i \in \mathrm{shell}\,a} (\pi(\mathrm{pw}_i(C)))^k$ ($k \le M_a \le M$) separating $A$ and $B$ at total degree $\le 2 M(M - 1)$ in $X$, hence $\ell_{\max} \le M(M - 1) \le \lfloor (8M^2 - 19M + 10)/2 \rfloor$ for all $M \ge 3$.
3. *Chiral $r = 2$ frame indicator.* Assume now that $A$ and $B$ share the exact same multiset of shell-resolved off-diagonal row-multisets in every shell $a$, so $N_a := \{\mathrm{pw}_i(A) : i \in \mathrm{shell}\,a\} = \{\mathrm{pw}_i(B) : i \in \mathrm{shell}\,a\}$ satisfies $|N_a| \le M_a \le M$ (halving Hordan et al. Lemma 21's $2M$). Choose two linearly independent unit vectors $\hat{u}_1, \hat{u}_2$ of $\widehat{U}$ (possible since $r \ge 2$), relabeled within their shells $a_1, a_2$ as indices $1, 2$. For $i \in \{1, 2\}$, let $\delta_i(C) := L_i(\pi(\mathrm{pw}_i(C)))$ be the Lagrange row indicator of degree $\le (|N_{a_i}| - 1)(M - 1) \le (M - 1)^2$ in $C$. For each of the $2M - 3$ off-diagonal entries $(i, j)$ with $i \in \{1, 2\}, i < j \le M$, the shell-$b(j)$ off-diagonal entries in row $i$ of $A$ take at most $M_{b(j)} - \delta_{a_i, b(j)} \le M - 1$ distinct values, so the univariate Lagrange polynomial $\ell_{ij}(C_{ij})$ has degree $\le M - 2$ in $C$. Whenever $(\tau \cdot C)_{12} = A_{12}, (\tau \cdot C)_{1j} = A_{1j}, (\tau \cdot C)_{2j} = A_{2j}$, the triple determinant $\det((\tau \cdot Z)_1, (\tau \cdot Z)_2, (\tau \cdot Z)_j)$ satisfies $\det^2 = \det \mathrm{Gram}(\hat{u}_1, \hat{u}_2, \hat{u}_j) = \Delta_j^2$, so it takes values in $\{+\Delta_j, -\Delta_j\}$. For each $j \ge 3$ with $\Delta_j := \det(\hat{u}_1, \hat{u}_2, \hat{u}_j) \neq 0$, set $\kappa_j(t) := \frac{1}{2}(1 + t/\Delta_j)$ (and $\kappa_j \equiv 1$ if $\Delta_j = 0$), and define
   $$p(Z) := \sum_{\tau \in S_{\mathbf{M}}} \delta_1(\tau \cdot Z^T Z)\,\delta_2(\tau \cdot Z^T Z) \left(\prod_{\substack{i \in \{1, 2\} \\ i < j \le M}} \ell_{ij}((\tau \cdot Z^T Z)_{ij})\right) \left(\prod_{j=3}^M \kappa_j\bigl(\det((\tau \cdot Z)_1, (\tau \cdot Z)_2, (\tau \cdot Z)_j)\bigr)\right).$$
   For $Z \in \{\widehat{U}, \widehat{V}\}$ and $\tau \in S_{\mathbf{M}}$, each summand lies in $\{0, 1\}$ and equals $1$ iff $\tau \cdot Z \in \mathrm{SO}(3) \cdot \widehat{U}$, giving $p(\widehat{U}) = |\mathrm{Stab}_{\mathrm{SO}(3) \times S_{\mathbf{M}}}(\widehat{U})| \ge 1 > 0 = p(\widehat{V})$.
4. *Degree accounting and multi-shell Lemma 26.* The total degree of $p(Z)$ in $Z$ is at most
   $$D_{\mathrm{frame}}(M) = 2 \cdot 2(M - 1)^2 + 2(2M - 3)(M - 2) + 3(M - 2) = 8 M^2 - 19 M + 10.$$
   Applying Hordan et al. (2026, Lemma 26) independently to each shell $a \in \{1, \dots, s\}$ reduces the number of single-particle power-sum factors in shell $a$ to at most $M_a$ without increasing total degree, yielding at most $\sum_{a=1}^s M_a = M = \nu_{\max}$ factors. By the $\mathrm{SO}(3)$ triangle inequality $2\ell_\xi \le \sum_\eta \ell_\eta \le D_{\mathrm{frame}}(M)$, every Clebsch-Gordan path uses $\ell_\xi \le \lfloor D_{\mathrm{frame}}(M) / 2 \rfloor = 4M^2 - \lceil 19M/2 \rceil + 5$. $\square$

---

## 6. Theorem 5: Exact $\mathbb{Q}(\sqrt{5})$ Counterexample to Naive Multilinear Separation

**Theorem 5.** While the multilinear invariants $\{P_H : H \subseteq K_M\}$ separate all $S_M$-orbits for $M \le 4$ (Theorem 1(3)), multilinear invariants do **not** universally separate orbits of set-orbit-closed permutation groups $G \le S_K$ on $\mathbb{R}^K$. Explicitly, for the dihedral group $D_5 \le S_5$ acting on $\mathbb{R}^5$, the two vectors in $\mathbb{Q}(\sqrt{5})^5$
$$a := (0,\, 1,\, 2,\, 3 - \sqrt{5},\, -1 + \sqrt{5}), \qquad b := (0,\, 2,\, -1 + \sqrt{5},\, 1,\, 3 - \sqrt{5})$$
have 5 pairwise distinct entries, lie in distinct $D_5$-orbits, and satisfy $P_S(a) := \sum_{g \in D_5} \prod_{i \in S} a_{g(i)} = P_S(b)$ for **every** subset $S \subseteq \{0, 1, 2, 3, 4\}$ (equivalently, $F_a(t) = F_b(t)$ identically in $\mathbb{R}[t_0, \dots, t_4]$). By contrast, the degree-2-per-variable invariant $\sum_{g \in D_5} x_{g(0)}^2 x_{g(1)}^2$ strictly separates $a$ and $b$.

**Proof.** The 5 entries of $a$ are pairwise distinct since $\sqrt{5} \notin \mathbb{Q}$ and $(3 - \sqrt{5}) - (-1 + \sqrt{5}) = 4 - 2\sqrt{5} \neq 0$. Under $D_5$, the 2-element neighbors of $0$ in $a$ are $\{1, -1 + \sqrt{5}\}$, whereas in $b$ they are $\{2, 3 - \sqrt{5}\}$, so $b \notin D_5 \cdot a$. Since $b$ is the star-permutation $(a_0, a_2, a_4, a_1, a_3)$ of $a$, the elementary symmetric polynomials $e_1, \dots, e_5$ agree automatically, and the only two non-symmetric multilinear $D_5$-invariants are $A_2(x) = \sum_{i=0}^4 x_i x_{i+1}$ (vs. $B_2(x) = \sum x_i x_{i+2} = A_2(b)$) and $A_3(x) = \sum_{i=0}^4 x_i x_{i+1} x_{i+2}$ (vs. $B_3(x) = \sum x_i x_{i+1} x_{i+3} = A_3(b)$). Setting $x = 3 - \sqrt{5}, y = -1 + \sqrt{5}$ gives $x + y = 2$ and $xy = -8 + 4\sqrt{5} = 2(y - x)$, whence
$$A_2(a) = 2 + 2x + xy = 2 + 2y = x + 3y = B_2(a) = A_2(b),$$
$$A_3(a) = 2x + 2xy = 2y + xy = B_3(a) = A_3(b).$$
Therefore $P_S(a) = P_S(b)$ for all 32 subsets $S \subseteq \{0, 1, 2, 3, 4\}$. $\square$

---

## 7. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Result | Exact Checks in `verify_certificate.py` | Count |
|---|---|---:|
| Theorem 1 ($M=3$ exact $\ell_{\max}^{\mathrm{crit}}(3)=4$, $I_{234}$ identity, $M=4$ multilinear separation) | 5 odd-sum triples $\le 3$, unique $(2,3,4)$, exact $I_{234} = -\det \cdot \mathrm{Vand}(d)$ on 4 Pythagorean triples + $\mathrm{SO}(3)$ & $S_3$ invariance, exact $P_{2K_2}, P_{C_4}, P_{K_4}, P_{K_3}-P_{K_{1,3}}$ identities, exhaustive 66 $S_4$-orbits over $\{-1,0,1\}^6$ | 61 |
| Theorem 2 (Single-shell $\ell_{\max}^{\mathrm{crit}}(M) \ge M-1$, multi-degree constraint) | Exact cyclotomic vanishing in $\mathbb{Z}[x]/(x^q-1)$ for $M=2..20, 1\le m<q$, exact rational single-shell witness on $S^2$ | 174 |
| Theorem 3 (Linear $\ell_{\max} = M$ on $S^1$ / coplanar environments) | Divisor-chain Bezout $\ell_1$-norm bound $\le M$ ($M=4..30$), $\mathrm{O}(2)$ sign-locking bound $\le M-1$ ($M=4..30$), exact rational rank-2 vs. rank-3 $\det G$ test | 14,864 |
| Theorem 4 ($r=2$ chiral-frame bound $\lfloor(8M^2-19M+10)/2\rfloor$) | Exact degree identity & numerical comparison with the earlier quadratic expression $9M^2-9M+4$ for $M=3..100$, benchmarks $M=20,40,80$, exact rational $\det^2 = \det\mathrm{Gram}$ and $\kappa_j$ checks | 206 |
| Theorem 5 (Exact $\mathbb{Q}(\sqrt{5})$ $D_5$ multilinear counterexample) | Exact $\mathbb{Q}(\sqrt{5})$ verification of distinctness, distinct $D_5$-orbits, and $P_S(a) = P_S(b)$ for all 32 subsets | 35 |
| Revision 2 (Lemma 3.1 and comparison of Theorem 4 with $17M$) | Centred chain relations and degree $\le M$, unique common $k$ for compatible phases, comparison of $\lfloor(8M^2-19M+10)/2\rfloor$ with $17M$ | 432 |
| Revision 3 (shell $(2,1)$ orientation) | Maintainer example, identity $\chi=((u_2-u_1)\cdot v)\det(u_1,u_2,v)$ on 6 triples, separate degrees, mirror and $\mathrm{SO}(3)\times S_2$ separation | 42 |
| Adversarial Negative Controls (NC1-NC8, Revision 2, Revision 3) | Previous controls, plus the example is not achiral, the old invariants do not separate it from its mirror, and $\chi$ does | 40 |
| **Total** | **`python3 -I -B verify_certificate.py` (exit 0; `-O` exit 2)** | **15,854** |
